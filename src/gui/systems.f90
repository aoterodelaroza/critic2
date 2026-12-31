! Copyright (c) 2019-2022 Alberto Otero de la Roza <aoterodelaroza@gmail.com>,
! Ángel Martín Pendás <angel@fluor.quimica.uniovi.es> and Víctor Luaña
! <victor@fluor.quimica.uniovi.es>.
!
! critic2 is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or (at
! your option) any later version.
!
! critic2 is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with this program.  If not, see <http://www.gnu.org/licenses/>.

! This module handles the systems and system configurations.
module systems
  use iso_c_binding
  use scenes, only: scene, scene_objstate, scene_camera
  use display, only: scene_display
  use dynamics, only: mdrun
  use systemmod, only: system, field_ref
  use sigmahole, only: sigmahole_results, sigmahole_options
  use crystalseedmod, only: crystalseed
  use global, only: bondfactor_def, bonddelta_def
  use types, only: thread_info
  use param, only: maxzat0, atmcov0, mlen
  implicit none

  private

  ! Number of initialization threads. Do not raise it above 1 when
  ! compiling with gfortran (checked with versions 6 to 14). gfortran
  ! keeps the length of the result of every call to a function that
  ! returns character(len=:), allocatable (string, getword, quoteword,
  ! ...) in a hidden static variable (slen.N) of the calling
  ! routine, so two threads running the same line overwrite each
  ! other's length: wrong strings, wrong-size allocations and heap
  ! corruption. Every reader and struct_new are full of these calls,
  ! so two workers loading systems at the same time corrupt each
  ! other (this was the source of the crashes and strange errors
  ! that made the GUI go back to a single thread in 2023). A
  ! ThreadSanitizer run with 4 threads reported these as races on
  ! global 'slen.N' variables, and an OpenMP test program returned
  ! about 10% wrong strings with 8 threads. With one worker, the only
  ! collisions left are with the main thread, which mostly runs GUI
  ! code; a helper that both use (e.g. lgetword, formula_string) can
  ! still collide, but rarely.
  integer, parameter, public :: nthread = 1

  ! Wall time (seconds) a batch of interactive-dynamics steps may take in
  ! one frame before the rest of the batch is dropped, so that the
  ! interface stays responsive whatever the step count and the system size.
  real*8, parameter, public :: md_frame_budget = 0.1d0
  type(c_ptr), target, allocatable, public :: thread(:)
  type(thread_info), target, allocatable, public :: thread_ti(:)
  ! thread(i) holds a created thread that has not been joined yet
  logical :: thread_joinable(nthread) = .false.
  ! a launch was requested while the threads were running; the main
  ! loop retries it every frame until it happens
  logical, public :: init_launch_pending = .false.

  ! system status (from lower to higher initialization level)
  integer, parameter, public :: sys_group = -1 ! a collapsed-group header, not a system
  integer, parameter, public :: sys_empty = 0 ! not in use
  integer, parameter, public :: sys_loaded_not_init = 1 ! the seed is available, waiting for initialization
  integer, parameter, public :: sys_initializing = 2 ! the system is initializing
  integer, parameter, public :: sys_ready = 3 ! the data is ready, the main thread is building the scene (finish_loaded_systems)
  integer, parameter, public :: sys_init = 4 ! the system is initialized

  ! list of changes to the system (post_event). Each change implies
  ! others, as a tree: geometry -> rebond, cplist; rebond -> buildlists;
  ! cplist -> buildlists; buildlists -> render.
  integer, parameter, public :: lastchange_render = 0     ! system needs a new render
  integer, parameter, public :: lastchange_buildlists = 1 ! system needs building new lists
  integer, parameter, public :: lastchange_rebond = 2     ! system has been rebonded
  integer, parameter, public :: lastchange_geometry = 3   ! system geometry has changed
  integer, parameter, public :: lastchange_cplist = 4     ! the CP list of a field may have changed

  ! atom measurement anchor stamps are n * stamp_base + hash (anchor_stamp)
  integer*8, parameter :: stamp_base = 4294967296_8 ! 2**32

  ! geometry lists
  integer, parameter, public :: atlisttype_species = 1   ! chemical species (nspc)
  integer, parameter, public :: atlisttype_nneq = 2      ! non-equivalent atoms (fractional)
  integer, parameter, public :: atlisttype_ncel_frac = 3 ! cell atoms (fractional)
  integer, parameter, public :: atlisttype_ncel_bohr = 4 ! cell atoms (Cartesian, bohr, shifted if molecule)
  integer, parameter, public :: atlisttype_ncel_ang = 5  ! cell atoms (Cartesian, angstrom, shifted if molecule)
  integer, parameter, public :: atlisttype_nmol = 6      ! molecules
  integer, parameter, public :: atlisttype_NUM = 6 ! the number of atom list types

  ! undo/redo history of geometry states
  integer, parameter, public :: undo_maxdepth = 50 ! maximum number of states kept in the history
  integer, parameter, public :: undo_lablen = 64 ! length of the labels of the states (what made them)
  character(len=*), parameter :: undo_label_geometry = "Change geometry" ! label of a geometry change with none
  real*8, parameter :: undo_coalesce_time = 0.5d0 ! captures closer in time than this (s) are merged (drags)

  ! cell transformation modes (for transform_cell)
  integer, parameter, public :: celltransform_standard = 1 ! standardized conventional cell
  integer, parameter, public :: celltransform_primitive = 2 ! standardized primitive cell (if smaller)
  integer, parameter, public :: celltransform_primstd = 3 ! standardized primitive cell (forced)
  integer, parameter, public :: celltransform_niggli = 4 ! Niggli-reduced primitive cell
  integer, parameter, public :: celltransform_delaunay = 5 ! Delaunay-reduced primitive cell

  !> A critical point used as a measurement anchor, identified by its
  !> content (field, CP type, and position) rather than by its index in
  !> the CP list, which changes when the CPs are searched again or the
  !> list is rebuilt. A measurement anchor idx(1:4) with idx(1) = -k
  !> refers to entry k of sysc%cpanc; idx(2:4) is the lattice vector.
  type cp_anchor_entry
     integer :: ifield = -1 ! field (slot; re-found by fkey if the slot changes)
     character(len=mlen) :: fkey = "" ! field identity: its file, or its name if it has none
     integer :: typ = 0 ! CP type (rank-signature: -3, -1, 1, 3)
     real*8 :: x(3) = 0d0 ! fractional position of the CP (in-cell image)
     ! cache: the index in the complete CP list (cpcel) and the lattice
     ! vector from cpcel(icel)%x to x, valid while the system's
     ! timelastchange_cplist is keytime
     integer :: icel = 0
     integer :: loff(3) = 0
     real*8 :: keytime = -1d0
  end type cp_anchor_entry

  !> The special k-points of a crystal (crystal%special_kpoints,
  !> HPKOT), calculated once per geometry revision for the
  !> reciprocal-space objects that draw them (update_skpoints).
  type skpoints_cache
     integer :: rev = -1 ! geometry revision they were calculated for (-1 = never)
     character(len=3) :: ext = "" ! extended Bravais lattice (e.g. cF2)
     integer :: spgnum = 0 ! space group number
     logical :: issuper = .false. ! the crystal is a supercell of the primitive cell the points refer to
     character(len=:), allocatable :: errmsg ! why there are no points (empty = there are)
     character(len=8), allocatable :: lbl(:) ! point labels (HPKOT notation)
     real*8, allocatable :: xk(:,:) ! point coordinates (reciprocal crystallographic, no 2*pi)
     integer, allocatable :: ipath(:,:) ! suggested band path (pairs of point indices)
     real*8, allocatable :: xkeq(:,:) ! symmetry-equivalent images of the points in the first BZ
     integer, allocatable :: ieq(:) ! the point each image belongs to
  end type skpoints_cache

  !> A field of a scene file, waiting to be made again in the new
  !> system (scene_pending).
  type scene_field
     integer :: id = -1 ! slot of the field in the saved system, also taken in the new one
     character(len=:), allocatable :: name ! name of the field
     character(len=:), allocatable :: load ! LOAD command (none for field 0), with the files it reads now
     character(len=:), allocatable :: options ! options set after the field was made
     character(len=:), allocatable :: warn ! files that changed since the scene was saved
     character(len=:), allocatable :: cpfile ! checkpoint with its critical points (none = only the nuclei)
  end type scene_field

  ! what the regions of the results of the atomic properties are
  ! (atprop_results%ireg)
  integer, parameter, public :: atprop_reg_basins = 0 ! the basins of the attractors of the reference field
  integer, parameter, public :: atprop_reg_atoms = 1 ! the atoms, whatever the reference field is
  integer, parameter, public :: atprop_reg_iso = 2 ! the regions inside the isosurfaces of the reference field
  ! where the electrons of the neutral atom of a species come from
  ! (atprop_sysdata%zsrc)
  integer, parameter, public :: atprop_zsrc_default = 0 ! the pseudopotential charge of the field, or the atomic number
  integer, parameter, public :: atprop_zsrc_edited = 1 ! the user
  integer, parameter, public :: atprop_zsrc_file = 2 ! a file
  character(len=*), parameter, public :: atprop_charge_name = "Charge" ! the charge, among the properties of the atoms

  !> The surface of a basin found by bisection: the rays from its
  !> attractor to the surface.
  type atprop_surface
     real*8, allocatable :: ray(:,:) ! (4,nray) the direction of each ray (a unit vector, cell-frame Cartesian) and
                                     ! its length (bohr), to the surface or to where the field falls below a value
     integer, allocatable :: tri(:,:) ! (3,nf) the triangles of the surface: the rays at the corners of each one,
                                      ! numbered over the rays that found the surface (positive length) in their
                                      ! order, counterclockwise seen from outside; made from the rays when a
                                      ! region is first triangulated (atprop_region_mesh), with no triangles
                                      ! (nf = 0) if they could not be made
  end type atprop_surface
  public :: atprop_surface

  !> The values of a field or an expression at the vertices of the
  !> mesh of a region (atprop_region_values), kept for the next time
  !> it is drawn.
  type atprop_values
     integer*8 :: key = -1 ! what they are the values of (field_values_key): the data of the field, or for an
                           ! expression the generation of the fields of the system; -1 = none
     character(len=:), allocatable :: expr ! the expression ("" for a field; allocated when there is a key)
     character(len=:), allocatable :: err ! why the expression has no values (then val and ok are not allocated;
                                          ! "" if it has; allocated when there is a key)
     real*8, allocatable :: val(:) ! the value at each vertex of the mesh of the region (atprop_region_mesh)
     logical, allocatable :: ok(:) ! whether the vertex has a value (it is in the domain of the field, or the
                                   ! expression can be evaluated there)
  end type atprop_values
  public :: atprop_values

  !> The multipoles of a property integrated in the regions of the
  !> results of the atomic properties of a system.
  type atprop_mpoles
     character(len=10) :: name = "" ! the name of the property
     integer :: lmax = -1 ! the highest l
     real*8, allocatable :: q(:,:) ! ((lmax+1)**2,nattr) the multipoles of each region about its position, with the real
                                   ! solid harmonics, in atomic units, in the order of int_multipole_label (integration)
  end type atprop_mpoles
  public :: atprop_mpoles

  !> The overlap populations (bond orders) of a property between the
  !> regions of the results of the atomic properties of a system: the
  !> integral of its field times the Hirshfeld weights of the two
  !> atoms of each pair. A pair is there once, and only if its
  !> overlap is not negligible.
  type atprop_overlap
     character(len=10) :: name = "" ! the name of the property
     integer :: npair = 0 ! the number of pairs
     integer, allocatable :: ia(:), ja(:) ! (npair) the two regions of each pair (the first is not after the second)
     integer, allocatable :: lvec(:,:) ! (3,npair) the lattice vector of the second (the first is in the main cell)
     real*8, allocatable :: dist(:) ! (npair) the distance between them (bohr)
     real*8, allocatable :: ov(:) ! (npair) the overlap population
  end type atprop_overlap
  public :: atprop_overlap

  !> The results of a calculation of the atomic properties of a system
  !> (the atomic properties window): the regions (the attractors of
  !> the reference field, the atoms or its isosurface regions) and the
  !> properties integrated in them, as the table of the window shows
  !> them, and the text of the JSON file of the calculation. They are
  !> those of the geometry of revision rev.
  type atprop_results
     logical :: done = .false. ! there are results
     integer :: rev = -1 ! the revision of the geometry of the system they are for (sysconf%rev_geometry)
     character(len=:), allocatable :: method ! the name of the method
     integer :: ireg = atprop_reg_basins ! what the regions are (atprop_reg_*)
     logical :: partial = .false. ! the regions are those of some of the atoms, by choice: no total to check
     character(len=:), allocatable :: fname ! the reference field ("id: name")
     logical :: iso_higher = .true. ! isosurface regions: where the reference field is higher (or lower) than the value
     real*8 :: iso_value = 0d0 ! isosurface regions: the value
     integer :: nattr = 0 ! number of regions
     real*8, allocatable :: x(:,:) ! their positions (cryst. coords.)
     integer, allocatable :: icp(:) ! their entries in the complete CP list of the field (0 = none)
     integer, allocatable :: iz(:) ! their atomic numbers (0 = not an atom)
     integer, allocatable :: is(:) ! their species (0 = not an atom)
     character(len=10), allocatable :: name(:) ! their names
     integer :: nprop = 0 ! number of properties integrated
     character(len=10), allocatable :: pname(:) ! their names
     integer, allocatable :: pitype(:) ! their kinds (itype_*, systemmod)
     real*8, allocatable :: zdef(:,:) ! electrons of the neutral atom the window gives (species,property)
     logical, allocatable :: zdefpsp(:,:) ! whether they are pseudopotential charges
     logical, allocatable :: zdefguess(:,:) ! whether they are atomic numbers for lack of anything else (zval_default)
     real*8, allocatable :: val(:,:) ! their values (region,property)
     type(atprop_mpoles), allocatable :: mp(:) ! the multipoles of the properties that are multipoles (not allocated = none)
     type(atprop_overlap), allocatable :: ov(:) ! the overlap populations of the properties that are (not allocated = none)
     character(len=:), allocatable :: notes ! the properties that were not integrated, and why
     character(len=:), allocatable :: warn ! what the calculation could not do, which the results depend on (one per line)
     character(len=:), allocatable :: json ! the text of the JSON file of the calculation (not kept in a scene file)
     ! the regions on the grid (the methods that give each grid point to one region: all but Hirshfeld)
     type(field_ref) :: regref ! the grid field with the number of the region of each grid point (0 = none)
     type(field_ref), allocatable :: basref(:) ! the grid field of each region that is drawn from the grid: one inside it,
                                               ! zero outside
     ! the regions as surfaces (the bisection: no grid). The attractors that are equivalent by symmetry share one
     type(atprop_surface), allocatable :: srf(:) ! the surface of each attractor that was integrated
     integer, allocatable :: isrf(:) ! (nattr) the surface of each region: an entry of srf (0 = none)
     real*8, allocatable :: srfrot(:,:) ! (9,nattr) the rotation (Cartesian, a 3x3 matrix by columns) that takes the
                                        ! rays of the surface to those of the region
     type(atprop_values), allocatable :: vc(:) ! (nattr) the values of the last field or expression that colored the
                                               ! surface of each region (made when one is first colored; not saved)
  end type atprop_results
  public :: atprop_results

  !> The atomic properties of a system: the results of the last
  !> calculation and the charges, which are the electrons of the
  !> neutral atom of each species in the density that is integrated
  !> less the electrons integrated.
  type atprop_sysdata
     type(atprop_results) :: r ! the results of the last calculation
     real*8, allocatable :: zval(:) ! the electrons of the neutral atom of each species
     integer, allocatable :: zsrc(:) ! where each value comes from (atprop_zsrc_*)
     integer, allocatable :: zspc(:) ! the atomic number of the species it was set for
     character(len=10) :: qname = "" ! the name of the property that is the number of electrons (empty = chosen by the window)
     integer :: rev = 0 ! changes when the results or the charges do (atprop_touch; never repeated)
  end type atprop_sysdata
  public :: atprop_sysdata

  !> The sigma-holes of an atom of a system, as the Sigma-Holes
  !> window calculated them: the system has one of these for each
  !> atom they were calculated for (sysconf%sighole), the window lists
  !> them and the sigma-hole surface objects draw them. They are
  !> those of the geometry they were calculated with (rev) and of
  !> their field: sighole_find does not give the ones of another.
  !> The atom with the sigma-holes is the one of the options (opts%ix,
  !> cell atom).
  type sighole_entry
     type(sigmahole_results), allocatable :: res(:) ! the results, one for each atom bonded they were calculated for
     type(sigmahole_options) :: opts ! the options (but for the atom bonded, which each of the results has)
     type(field_ref) :: fref ! the field
     integer :: rev = -1 ! the revision of the geometry of the system they are for (sysconf%rev_geometry)
     character(len=:), allocatable :: title ! what they are of
     ! the surface that was examined, as a mesh of triangles (not
     ! allocated if it has none): vertices (Cartesian, bohr, as the
     ! atoms of the cell), unit normals at them, vertices of each
     ! triangle (from one), and electrostatic potential at the
     ! vertices (a.u.)
     real*8, allocatable :: xv(:,:), xn(:,:), val(:)
     integer, allocatable :: idx(:,:)
  end type sighole_entry
  public :: sighole_entry

  !> What a scene file sets in the system it creates. The system
  !> settings are set when the system is added (add_systems_from_seeds,
  !> before the initialization thread can see it); the rest needs the
  !> built system, and is set in its scene by scene_file_apply, run by
  !> the initialization thread. Each part is in the file if allocated
  !> (the reals: if not negative).
  type scene_pending
     character(len=:), allocatable :: file ! the scene file (absolute path)
     ! system settings
     logical :: renamed = .false. ! the system was renamed (keeps the name of the seed)
     real*8 :: symeps = -1d0 ! symmetry tolerance
     real*8 :: bondfactor = -1d0 ! bond factor
     real*8 :: bonddelta = -1d0 ! bond delta
     real*8, allocatable :: atmcov(:) ! covalent radii (0:maxzat0)
     logical, allocatable :: bondallowed(:,:) ! per-element-pair bond mask
     ! fields, in the order they were made, and the reference field
     type(scene_field), allocatable :: fields(:)
     integer :: iref = -1
     ! the objects: the "objects" array of the file, as JSON text (read
     ! when the system is built), and the kinds added to the scene
     character(len=:), allocatable :: objects
     logical, allocatable :: autoadded(:)
     ! the atomic properties (results not stamped with the revision)
     type(atprop_sysdata) :: atprop
     ! scene settings
     type(scene_display), allocatable :: disp ! the Display (masks not stamped)
     real(c_float), allocatable :: bgcolor(:) ! background color
     type(scene_camera), allocatable :: cam ! the camera
     ! the reciprocal-space scene: objects, kinds added, background, camera
     character(len=:), allocatable :: kobjects
     logical, allocatable :: kautoadded(:)
     real(c_float), allocatable :: kbgcolor(:)
     type(scene_camera), allocatable :: kcam
  end type scene_pending

  ! system configuration type
  type :: sysconf
     ! system ID and properties
     integer :: id ! ID for this system
     integer :: status = sys_empty ! current status
     integer*8 :: uid = 0 ! unique identifier of the system in this slot (global new_uid; new for each load)
     logical :: hidden = .false. ! whether it is hidden in the tree view (filter)
     logical :: showfields = .false. ! whether to show the fields in the tree view
     logical :: tselected = .false. ! whether it is selected in the tree (multi-selection)
     type(crystalseed) :: seed ! generating seed
     integer :: idseed ! for systems read from a multi-seed file, the numerical id of the seed
     logical :: has_field = .false. ! true if the seed has a field
     logical :: has_vib = .false. ! true if the seed has vibrational data
     integer :: collapse ! 0 if independent, -1 if master-collapsed, -2 if master-extended, <n> if dependent on n
     character(len=:), allocatable :: group_label ! group header: what it holds, as the caller wrote it (e.g. "dimers", "NVT MD run, 300 K")
     character(len=:), allocatable :: group_parent ! group header: name of the system it was made from
     type(c_ptr) :: thread_lock = c_null_ptr ! the lock for initialization of this system
     logical :: loaded = .false. ! an initialization thread loaded the data; the main thread finishes it (finish_loaded_systems)
     ! system name
     character(len=:), allocatable :: fullname ! full-path name
     logical :: renamed = .false. ! true if the system has been renamed
     ! scene
     type(scene) :: sc ! scene for the system in the main view
     type(scene) :: sck ! reciprocal-space scene for the main view (crystals; initialized on first use)
     type(scene_pending), allocatable :: scenefile ! scene file settings waiting for the system to be built
     character(len=:), allocatable :: scenesrc ! the scene file the system was read from (absolute path)
     ! interactive molecular dynamics (one run per system, driven each frame)
     logical :: md_run = .false. ! whether the MD/relaxation loop advances this system
     integer :: md_backend = -1 ! requested MD energy backend (-1 = resolve with ff_backend_default on first use)
     character(len=:), allocatable :: md_eamfile ! requested EAM potential file (full path); empty = the catalogue default
     integer :: md_nstep_frame = 1 ! MD steps taken per rendered frame
     real*8 :: md_time = 0d0 ! time of the last MD init/step (geometry-staleness guard)
     type(mdrun) :: md ! MD / relaxation state
     ! bonding
     real*8 :: atmcov(0:maxzat0) = atmcov0 ! covalent radii for bonding
     real*8 :: bondfactor = bondfactor_def ! bond factor for bonding calculation
     real*8 :: bonddelta = bonddelta_def ! bond delta for metal bonding calculation
     logical, allocatable :: bondallowed(:,:) ! per-element-pair bond mask (by Z), (maxzat0,maxzat0); unallocated = all allowed
     real*8 :: symeps = 1d-2 ! tolerance used to determine symmetry
     ! highlights
     real(c_float), allocatable :: highlight_rgba(:,:) ! highlight colors
     real(c_float), allocatable :: highlight_rgba_transient(:,:) ! transient highlight colors, displayed (committed at the end of each frame)
     real(c_float), allocatable :: highlight_rgba_transient_acc(:,:) ! transient highlight colors, accumulated during the frame
     real(c_float) :: highlight_border = 0._c_float ! outline of the highlight spheres (<= 0: no outline, the fill color)
     ! time
     real*8 :: timelastchange_geometry = 0d0   ! time system last changed geometry
     real*8 :: timelastchange_rebond = 0d0     ! time system last was rebonded
     real*8 :: timelastchange_cplist = 0d0     ! time a CP list of the system's fields last may have changed
     ! revisions of the geometry and the bonding (never repeated, but an
     ! undo goes back to the revision of the state it restores); a style
     ! made for another revision is made again
     integer :: rev_geometry = 0
     integer :: rev_rebond = 0
     real*8 :: timelastchange_buildlists = 0d0 ! time system last required a list rebuild
     real*8 :: timelastchange_render = 0d0     ! time system last required a render
     ! critical points used as measurement anchors (see cp_anchor_entry)
     integer :: ncpanc = 0
     type(cp_anchor_entry), allocatable :: cpanc(:)
     ! special k-points (see skpoints_cache)
     type(skpoints_cache) :: skp
     ! atomic properties: the last results and the charges (see atprop_sysdata)
     type(atprop_sysdata) :: atprop
     ! sigma-holes of the atoms they were calculated for (see sighole_entry)
     type(sighole_entry), allocatable :: sighole(:)
     ! hashes of the species of the first 0..ncel cell atoms, for the atom
     ! measurement anchors (anchor_stamp), cached for the geometry of
     ! timelastchange_geometry
     integer*8, allocatable :: atsig(:)
     real*8 :: atsig_time = -1d0
     ! undo/redo history of geometry and object states (see systems@proc.f90)
     type(crystalseed), allocatable :: undo_seed(:) ! ring buffer of saved structural states (size undo_maxdepth)
     type(scene_objstate), allocatable :: undo_obj(:) ! the objects of the main scene in each state (same slots)
     logical, allocatable :: undo_isobj(:) ! the state comes from an object edit (no seed; same geometry as the previous)
     integer, allocatable :: undo_rev(:,:) ! the geometry and bonding revisions of each state (2,undo_maxdepth)
     character(len=undo_lablen), allocatable :: undo_label(:) ! what made each state (the Undo/Redo menu items)
     real*8, allocatable :: undo_shift(:,:) ! translation of the main scene that came with each state (3,undo_maxdepth; see view_shift)
     type(scene_objstate) :: undo_objpre ! the objects before the object edit in progress (the current state takes them)
     logical :: undo_dirty = .false. ! the user changed the objects, and the change is not in the history yet
     integer(c_int) :: undo_dirty_id = 0 ! active widget (ImGui ID) when they were changed (0 = none)
     character(len=undo_lablen) :: undo_dirty_label = "" ! what changed them
     integer :: undo_n = 0      ! number of states currently in the history
     integer :: undo_icur = 0   ! logical index of the current state in the history (1:undo_n)
     integer :: undo_ibase = 1  ! physical slot of logical state 1 (base of the ring buffer)
     real*8 :: undo_lasttime = -1d30 ! time of the last capture (used to coalesce drags)
   contains
     ! time events
     procedure :: post_event
     procedure :: rebond ! recompute bonds/connectivity, then signal the scene
     ! special k-points
     procedure :: update_skpoints ! calculate the special k-points if the geometry changed
     procedure :: md_start ! start/resume the MD or relaxation run
     procedure :: md_resolve_eamfile
     procedure :: md_stop ! stop the run and rebuild the moved structure
     procedure :: md_advance ! advance the run by one step if active
     procedure :: md_reset ! put the atoms back where the run started
     procedure :: md_set_mode ! change the run mode
     ! highlights
     procedure :: highlight_atoms
     procedure :: highlight_clear
     procedure :: highlight_transient_commit
     procedure :: highlight_all
     procedure :: highlight_invert
     procedure :: highlighted_atom_list
     procedure :: edit_highlighted_atoms
     procedure :: edit_highlighted_species
     procedure :: new_system_from_highlighted
     procedure :: copy_highlighted
     procedure :: cut_highlighted
     ! atlisttype tools
     procedure :: attype_combo_simple
     procedure :: attype_number
     procedure :: attype_species
     procedure :: set_attype_species
     procedure :: attype_name
     procedure :: set_attype_name
     procedure :: set_attype_occupancy
     procedure :: attype_occupancy
     procedure :: attype_mixed
     procedure :: attype_coordinates
     procedure :: attype_coordinates_decimals
     procedure :: attype_coordinates_units
     procedure :: attype_celatom_mask
     procedure :: attype_celatom_to_id
     procedure :: attype_rows_whole
     procedure :: attype_rows
     procedure :: attype_celatom_ids
     procedure :: attype_celatom_type
     procedure :: attype_type_id_to_id
     procedure :: attype_add_atom
     procedure :: attype_reorder
     procedure :: attype_swap_atoms
     procedure :: swap_molecules
     ! editing
     procedure :: set_atom_position
     procedure :: set_molecule_position
     procedure :: set_molecule_rotation
     procedure :: set_atomic_number
     procedure :: add_species
     procedure :: remove_bond
     procedure :: set_bond_order
     procedure :: add_bond
     procedure :: change_valence
     procedure :: remove_atom_hydrogens
     procedure :: trim_branch
     procedure :: create_bond
     procedure :: add_atoms_fragment
     procedure :: replace_atoms_fragment
     procedure :: reread_geometry_from_file
     procedure :: move_cell
     procedure :: transform_cell
     procedure :: transform_cell_matrix
     procedure :: set_vacuum
     procedure :: shift_origin
     procedure :: molecule_to_crystal
     procedure :: cell_periods
     procedure :: cell_repeat
     procedure :: cell_nice_list
     procedure :: cell_nice_count
     procedure :: recalc_symmetry
     procedure :: clear_symmetry
     procedure :: reduce_symmetry
     procedure :: refine_symmetry
     procedure :: wholemols_op
     procedure :: spg_analysis
     ! undo/redo
     procedure :: undo_reset
     procedure :: undo_capture
     procedure :: view_shift
     procedure :: undo_note_objects
     procedure :: undo_frame_begin
     procedure :: undo_frame_end
     procedure :: undo
     procedure :: redo
     procedure :: can_undo
     procedure :: can_redo
     procedure :: undo_labels
  end type sysconf

  !> A reference to a system (slot in sysc/sys) and the unique
  !> identifier of the system that was in the slot when the reference
  !> was set: it resolves to the slot only while that same system is
  !> there, not after it is closed and another one loaded into the
  !> slot. The methods of field_ref (systemmod) and rep_ref (scenes),
  !> plus is; get and ok take the least status the system must have
  !> (instead of the container: the systems are module data), and
  !> "none" is slot 0 (as rep_ref; field_ref has -1).
  type sys_ref
     integer :: id = 0 ! slot of the system (0 = none)
     integer*8 :: uid = 0 ! unique identifier of that system (0 = none)
   contains
     procedure :: set => sys_ref_set ! point to the system in a slot
     procedure :: get => sys_ref_get ! its slot, if still there with at least a status; else 0
     procedure :: ok => sys_ref_ok ! still there, with at least a status
     procedure :: is => sys_ref_is ! it is the system now in a given slot (with at least a status)
     procedure :: same => sys_ref_same ! both point to the same system
  end type sys_ref
  public :: sys_ref

  ! system arrays
  integer, public :: nsys = 0
  type(system), allocatable, target, public :: sys(:)
  type(sysconf), allocatable, target, public :: sysc(:)

  ! preference: read the virtual orbitals whenever a wavefunction file
  ! (fchk, molden) is loaded as a field
  logical, parameter, public :: always_read_virtuals_def = .false.
  logical, public :: always_read_virtuals = always_read_virtuals_def

  ! System clipboard
  type, public :: sysclipboard
     logical :: isfilled = .false. ! whether there is anything to paste
     logical :: haslattice = .false. ! whether the copied atoms came with a lattice
     type(crystalseed) :: seed ! the copied atoms
     character(len=:), allocatable :: label ! empirical formula, e.g. "(H2O)6"
     ! fragment addition anchors (see dat/lib/fragment.dat)
     integer :: ianchor = 0 ! anchor atom, as an index into seed (0 = empty clipboard)
     integer :: iattach = 0 ! placeholder atom, as an index into seed (0 = none)
     real*8 :: xdir(3) = (/1d0,0d0,0d0/) ! attachment direction (unit, Cartesian bohr)
  end type sysclipboard
  type(sysclipboard), public :: sysclip

  public :: launch_initialization_thread
  public :: kill_initialization_thread
  public :: are_threads_running
  public :: finish_loaded_systems
  public :: system_shorten_names
  public :: is_group_header
  public :: group_master
  public :: group_is_scf
  public :: group_nmembers
  public :: add_group_master
  public :: add_systems_from_seeds
  public :: add_systems_from_name
  public :: remove_system
  public :: remove_systems
  public :: reread_system_from_file
  public :: can_write_system
  public :: write_system
  public :: duplicate_system
  public :: add_system_empty_molecule
  public :: regenerate_system_pointers
  public :: ok_system
  public :: main_scene
  public :: load_grid_field
  public :: replace_grid_field
  public :: field_cost
  public :: cp_anchor_make
  public :: cp_anchor_add
  public :: cp_anchor_resolve
  public :: anchor_xfrac
  public :: anchor_stamp
  public :: reload_field_with_virtuals
  public :: scene_file_save
  public :: scene_file_load
  public :: scene_file_apply
  public :: sighole_find
  public :: sighole_store
  public :: sighole_clear
  public :: atprop_touch
  public :: atprop_current
  public :: atprop_charge_column
  public :: atprop_region_charge
  public :: atprop_charges_unset
  public :: atprop_names
  public :: atprop_atom_values
  public :: atprop_region_word
  public :: atprop_basin_name
  public :: atprop_store_regions
  public :: atprop_store_surfaces
  public :: atprop_basin_fields
  public :: atprop_region_mesh
  public :: atprop_mesh_regions
  public :: atprop_region_values
  public :: atprop_region_at
  public :: atprop_region_is
  public :: scene_file_load_fields
  public :: paste_clipboard
  public :: clipboard_clear
  public :: field_values_at
  public :: field_values_key

  !xx! Interfaces
  interface
     ! sys_ref
     module subroutine sys_ref_set(sr,id)
       class(sys_ref), intent(inout) :: sr
       integer, intent(in) :: id
     end subroutine sys_ref_set
     module function sys_ref_get(sr,level) result(id)
       class(sys_ref), intent(in) :: sr
       integer, intent(in) :: level
       integer :: id
     end function sys_ref_get
     module function sys_ref_ok(sr,level) result(ok)
       class(sys_ref), intent(in) :: sr
       integer, intent(in) :: level
       logical :: ok
     end function sys_ref_ok
     module function sys_ref_is(sr,id,level) result(is)
       class(sys_ref), intent(in) :: sr
       integer, intent(in) :: id
       integer, intent(in), optional :: level
       logical :: is
     end function sys_ref_is
     module function sys_ref_same(sr,other) result(same)
       class(sys_ref), intent(in) :: sr
       type(sys_ref), intent(in) :: other
       logical :: same
     end function sys_ref_same
     module subroutine launch_initialization_thread()
     end subroutine launch_initialization_thread
     module subroutine kill_initialization_thread()
     end subroutine kill_initialization_thread
     module function are_threads_running()
       logical :: are_threads_running
     end function are_threads_running
     module subroutine finish_loaded_systems()
     end subroutine finish_loaded_systems
     module subroutine system_shorten_names()
     end subroutine system_shorten_names
     ! Add nseed new systems from the crystal seeds. collapse groups them
     ! under a tree parent; iafield/iavib attach a field/vibration file;
     ! forceidx forces the first system ID; idlist returns the assigned
     ! IDs; noselect leaves the tree/view selection unchanged.
     module function is_group_header(i)
       integer, intent(in) :: i
       logical :: is_group_header
     end function is_group_header
     module function group_master(i)
       integer, intent(in) :: i
       integer :: group_master
     end function group_master
     module function group_is_scf(i)
       integer, intent(in) :: i
       logical :: group_is_scf
     end function group_is_scf
     module function group_nmembers(i)
       integer, intent(in) :: i
       integer :: group_nmembers
     end function group_nmembers
     module subroutine grow_system_list()
     end subroutine grow_system_list
     module subroutine add_group_master(label,parentname,idx)
       character(len=*), intent(in) :: label, parentname
       integer, intent(out) :: idx
     end subroutine add_group_master
     module subroutine add_systems_from_seeds(nseed,seed,collapse,iafield,iavib,forceidx,idlist,&
        noselect,imaster,scenefile)
       integer, intent(in) :: nseed
       type(crystalseed), allocatable, intent(in) :: seed(:)
       logical, intent(in), optional :: collapse
       integer, intent(in), optional :: iafield, iavib
       integer, intent(in), optional :: forceidx
       integer, allocatable, intent(out), optional :: idlist(:)
       logical, intent(in), optional :: noselect
       integer, intent(in), optional :: imaster
       type(scene_pending), intent(in), optional :: scenefile
     end subroutine add_systems_from_seeds
     module subroutine add_systems_from_name(name,mol,isformat,readlastonly,rborder,molcubic,&
        forceidx)
       character(len=*), intent(in) :: name
       integer, intent(in) :: mol
       integer, intent(in) :: isformat
       logical, intent(in) :: readlastonly
       real*8, intent(in) :: rborder
       logical, intent(in) :: molcubic
       integer, intent(in), optional :: forceidx
     end subroutine add_systems_from_name
     module subroutine remove_system(idx,kill_dependents_if_extended)
       integer, intent(in) :: idx
       logical, intent(in), optional :: kill_dependents_if_extended
     end subroutine remove_system
     module subroutine remove_systems(idx)
       integer, intent(in) :: idx(:)
     end subroutine remove_systems
     module subroutine reread_system_from_file(idx)
       integer, intent(in) :: idx
     end subroutine reread_system_from_file
     module subroutine duplicate_system(idx)
       integer, intent(in) :: idx
     end subroutine duplicate_system
     module subroutine add_system_empty_molecule()
     end subroutine add_system_empty_molecule
     module function can_write_system(idx)
       integer, intent(in) :: idx
       logical :: can_write_system
     end function can_write_system
     module subroutine write_system(idx)
       integer, intent(in) :: idx
     end subroutine write_system
     module subroutine regenerate_system_pointers()
     end subroutine regenerate_system_pointers
     module function cp_anchor_make(isys,ifield,icel,lvec) result(idx)
       integer, intent(in) :: isys, ifield, icel
       integer, intent(in) :: lvec(3)
       integer :: idx(4)
     end function cp_anchor_make
     module function cp_anchor_add(isys,ifield,typ,x,icel) result(k)
       integer, intent(in) :: isys, ifield, typ
       real*8, intent(in) :: x(3)
       integer, intent(in), optional :: icel
       integer :: k
     end function cp_anchor_add
     module function cp_anchor_resolve(isys,i1,ifield,icel,loff) result(ok)
       integer, intent(in) :: isys, i1
       integer, intent(out) :: ifield, icel, loff(3)
       logical :: ok
     end function cp_anchor_resolve
     module function anchor_xfrac(isys,idx,xf,stamp) result(ok)
       integer, intent(in) :: isys
       integer, intent(in) :: idx(4)
       real*8, intent(out) :: xf(3)
       integer*8, intent(in), optional :: stamp
       logical :: ok
     end function anchor_xfrac
     module function anchor_stamp(isys,idx) result(stamp)
       integer, intent(in) :: isys
       integer, intent(in) :: idx(4)
       integer*8 :: stamp
     end function anchor_stamp
     module function ok_system(isys,level,uid)
       integer, intent(in) :: isys, level
       integer*8, intent(in), optional :: uid
       logical :: ok_system
     end function ok_system
     module function main_scene(isys,kspace) result(sc)
       integer, intent(in) :: isys
       logical, intent(in) :: kspace
       type(scene), pointer :: sc
     end function main_scene
     module subroutine update_skpoints(sysc)
       class(sysconf), intent(inout) :: sysc
     end subroutine update_skpoints
     module function load_grid_field(isys,name,g,x0,x2cl) result(id)
       integer, intent(in) :: isys
       character(len=*), intent(in) :: name
       real*8, intent(in) :: g(:,:,:)
       real*8, intent(in) :: x0(3), x2cl(3,3)
       integer :: id
     end function load_grid_field
     module function replace_grid_field(isys,id,g) result(ok)
       integer, intent(in) :: isys, id
       real*8, allocatable, intent(inout) :: g(:,:,:)
       logical :: ok
     end function replace_grid_field
     module function field_cost(isys,ifield,measure,request) result(secs)
       use types, only: field_evaluation_avail
       integer, intent(in) :: isys, ifield
       logical, intent(in) :: measure
       type(field_evaluation_avail), intent(in) :: request
       real*8 :: secs
     end function field_cost
     module subroutine scene_file_save(isys,file,errmsg)
       integer, intent(in) :: isys
       character*(*), intent(in) :: file
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine scene_file_save
     module subroutine scene_file_load(file,errmsg)
       character*(*), intent(in) :: file
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine scene_file_load
     module subroutine scene_file_read(file,seed,pend,errmsg)
       character*(*), intent(in) :: file
       type(crystalseed), allocatable, intent(inout) :: seed(:)
       type(scene_pending), intent(out) :: pend
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine scene_file_read
     module subroutine scene_file_load_fields(isys,ti)
       integer, intent(in) :: isys
       type(thread_info), intent(in), optional :: ti
     end subroutine scene_file_load_fields
     module subroutine scene_file_apply(isys)
       integer, intent(in) :: isys
     end subroutine scene_file_apply
     module subroutine atprop_touch(isys)
       integer, intent(in) :: isys
     end subroutine atprop_touch
     module function atprop_current(isys) result(ok)
       integer, intent(in) :: isys
       logical :: ok
     end function atprop_current
     module function atprop_charge_column(isys) result(jq)
       integer, intent(in) :: isys
       integer :: jq
     end function atprop_charge_column
     module function atprop_region_charge(isys,i,jq) result(q)
       integer, intent(in) :: isys, i, jq
       real*8 :: q
     end function atprop_region_charge
     module function atprop_charges_unset(isys,jq) result(unset)
       integer, intent(in) :: isys, jq
       logical :: unset
     end function atprop_charges_unset
     module subroutine atprop_names(isys,names)
       integer, intent(in) :: isys
       character(len=10), allocatable, intent(inout) :: names(:)
     end subroutine atprop_names
     module subroutine atprop_atom_values(isys,name,val,has)
       integer, intent(in) :: isys
       character(len=*), intent(in) :: name
       real*8, allocatable, intent(inout) :: val(:)
       logical, allocatable, intent(inout) :: has(:)
     end subroutine atprop_atom_values
     module function atprop_region_word(isys) result(word)
       integer, intent(in) :: isys
       character(len=:), allocatable :: word
     end function atprop_region_word
     module function atprop_basin_name(isys,i) result(name)
       integer, intent(in) :: isys, i
       character(len=:), allocatable :: name
     end function atprop_basin_name
     module subroutine atprop_store_regions(isys,bas,oldref)
       use types, only: basindat
       integer, intent(in) :: isys
       type(basindat), intent(in) :: bas
       type(field_ref), intent(in) :: oldref
     end subroutine atprop_store_regions
     module subroutine atprop_store_surfaces(isys,bas0,srf,bas)
       use surface, only: minisurf
       use types, only: basindat
       integer, intent(in) :: isys
       type(basindat), intent(in) :: bas0, bas
       type(minisurf), intent(in) :: srf(:)
     end subroutine atprop_store_surfaces
     module subroutine atprop_basin_fields(isys,list,errmsg)
       integer, intent(in) :: isys
       integer, intent(in) :: list(:)
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine atprop_basin_fields
     module subroutine atprop_region_mesh(isys,i,x,nrm,idx,errmsg)
       integer, intent(in) :: isys, i
       real*8, allocatable, intent(out) :: x(:,:), nrm(:,:)
       integer, allocatable, intent(out) :: idx(:,:)
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine atprop_region_mesh
     module subroutine atprop_mesh_regions(isys,list)
       integer, intent(in) :: isys
       integer, allocatable, intent(out) :: list(:)
     end subroutine atprop_mesh_regions
     module subroutine atprop_region_values(isys,i,id,x,val,ok,expr,errmsg)
       integer, intent(in) :: isys, i, id
       real*8, intent(in) :: x(:,:)
       real*8, allocatable, intent(out) :: val(:)
       logical, allocatable, intent(out) :: ok(:)
       character(len=*), intent(in), optional :: expr
       character(len=:), allocatable, intent(out), optional :: errmsg
     end subroutine atprop_region_values
     module function atprop_region_at(isys,x) result(i)
       integer, intent(in) :: isys
       real*8, intent(in) :: x(3)
       integer :: i
     end function atprop_region_at
     module function atprop_region_is(isys,i,x) result(ok)
       integer, intent(in) :: isys, i
       real*8, intent(in) :: x(3)
       logical :: ok
     end function atprop_region_is
     module function atprop_region_field_ok(isys,id,nat) result(ok)
       integer, intent(in) :: isys, id, nat
       logical :: ok
     end function atprop_region_field_ok
     module function atprop_basin_field_ok(isys,id) result(ok)
       integer, intent(in) :: isys, id
       logical :: ok
     end function atprop_basin_field_ok
     module subroutine reload_field_with_virtuals(isys,ifield,errmsg)
       integer, intent(in) :: isys
       integer, intent(in) :: ifield
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine reload_field_with_virtuals
     module subroutine post_event(sysc,level,keepfields,nocapture,keepsel,label)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: level
       logical, intent(in), optional :: keepfields
       logical, intent(in), optional :: nocapture
       logical, intent(in), optional :: keepsel
       character(len=*), intent(in), optional :: label
     end subroutine post_event
     module subroutine rebond(sysc)
       class(sysconf), intent(inout) :: sysc
     end subroutine rebond
     module subroutine md_start(sysc,mode,errmsg)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: mode
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine md_start
     module subroutine md_resolve_eamfile(sysc)
       class(sysconf), intent(inout) :: sysc
     end subroutine md_resolve_eamfile
     module subroutine md_advance(sysc,errmsg)
       class(sysconf), intent(inout) :: sysc
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine md_advance
     module subroutine md_reset(sysc)
       class(sysconf), intent(inout) :: sysc
     end subroutine md_reset
     module subroutine md_set_mode(sysc,mode)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: mode
     end subroutine md_set_mode
     module subroutine md_stop(sysc,errmsg)
       class(sysconf), intent(inout) :: sysc
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine md_stop
     module subroutine highlight_atoms(sysc,transient,idx,type,rgba)
       class(sysconf), intent(inout) :: sysc
       logical, intent(in) :: transient
       integer, intent(in) :: idx(:)
       integer, intent(in) :: type
       real(c_float), intent(in) :: rgba(:,:)
     end subroutine highlight_atoms
     module subroutine highlight_clear(sysc,transient,idx,type)
       class(sysconf), intent(inout) :: sysc
       logical, intent(in) :: transient
       integer, intent(in), optional :: idx(:)
       integer, intent(in), optional :: type
     end subroutine highlight_clear
     module subroutine highlight_transient_commit(sysc)
       class(sysconf), intent(inout) :: sysc
     end subroutine highlight_transient_commit
     module subroutine highlight_all(sysc)
       class(sysconf), intent(inout) :: sysc
     end subroutine highlight_all
     module subroutine highlight_invert(sysc)
       class(sysconf), intent(inout) :: sysc
     end subroutine highlight_invert
     module subroutine highlighted_atom_list(sysc,nat,iat)
       class(sysconf), intent(in) :: sysc
       integer, intent(out) :: nat
       integer, allocatable, intent(inout) :: iat(:)
     end subroutine highlighted_atom_list
     module subroutine new_system_from_highlighted(sysc,forcemolecule)
       class(sysconf), intent(inout) :: sysc
       logical, intent(in), optional :: forcemolecule
     end subroutine new_system_from_highlighted
     module subroutine copy_highlighted(sysc)
       class(sysconf), intent(inout) :: sysc
     end subroutine copy_highlighted
     module subroutine cut_highlighted(sysc,errmsg)
       class(sysconf), intent(inout) :: sysc
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine cut_highlighted
     module subroutine paste_clipboard(molecule)
       logical, intent(in) :: molecule
     end subroutine paste_clipboard
     module subroutine clipboard_clear()
     end subroutine clipboard_clear
     module subroutine field_values_at(isys,id,x,val,ok,errmsg,expr)
       integer, intent(in) :: isys, id
       real*8, intent(in) :: x(:,:)
       real*8, allocatable, intent(out) :: val(:)
       logical, allocatable, intent(out) :: ok(:)
       character(len=:), allocatable, intent(out) :: errmsg
       character(len=*), intent(in), optional :: expr
     end subroutine field_values_at
     module function field_values_key(isys,id,isexpr) result(key)
       integer, intent(in) :: isys, id
       logical, intent(in) :: isexpr
       integer*8 :: key
     end function field_values_key
     module subroutine edit_highlighted_atoms(sysc,remove,merge,duplicate,errmsg)
       class(sysconf), intent(inout) :: sysc
       logical, intent(in), optional :: remove, merge, duplicate
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine edit_highlighted_atoms
     module subroutine edit_highlighted_species(sysc,selected,remove,merge,duplicate,errmsg)
       class(sysconf), intent(inout) :: sysc
       logical, intent(in) :: selected(:)
       logical, intent(in), optional :: remove, merge, duplicate
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine edit_highlighted_species
     module function attype_combo_simple(sysc,label,type,allowed,units,sameline)
       class(sysconf), intent(inout) :: sysc
       character(len=*), intent(in) :: label
       integer, intent(inout) :: type
       integer, intent(in) :: allowed(:)
       logical, intent(in), optional :: units, sameline
       logical :: attype_combo_simple
     end function attype_combo_simple
     module function attype_number(sysc,type)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: type
       integer :: attype_number
     end function attype_number
     module function attype_species(sysc,type,id)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: type
       integer, intent(in) :: id
       integer :: attype_species
     end function attype_species
     module subroutine set_attype_species(sysc,type,id,is,copybonding,errmsg)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: type
       integer, intent(in) :: id
       integer, intent(in) :: is
       logical, intent(in), optional :: copybonding
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine set_attype_species
     module function attype_name(sysc,type,id)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: type
       integer, intent(in) :: id
       character(len=:), allocatable :: attype_name
     end function attype_name
     module subroutine set_attype_name(sysc,type,id,str)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: type
       integer, intent(in) :: id
       character(len=*), intent(in) :: str
     end subroutine set_attype_name
     module subroutine set_attype_occupancy(sysc,type,id,occ)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: type
       integer, intent(in) :: id
       real*8, intent(in) :: occ
     end subroutine set_attype_occupancy
     module function attype_occupancy(sysc,type,id)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: type
       integer, intent(in) :: id
       real*8 :: attype_occupancy
     end function attype_occupancy
     module function attype_mixed(sysc,type,id)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: type
       integer, intent(in) :: id
       character(len=:), allocatable :: attype_mixed
     end function attype_mixed
     module function attype_coordinates(sysc,type,id)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: type
       integer, intent(in) :: id
       real*8 :: attype_coordinates(3)
     end function attype_coordinates
     module function attype_coordinates_decimals(sysc,type)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: type
       integer :: attype_coordinates_decimals
     end function attype_coordinates_decimals
     module function attype_coordinates_units(sysc,type)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: type
       character(len=:), allocatable :: attype_coordinates_units
     end function attype_coordinates_units
     module subroutine attype_celatom_mask(sysc,type,ids,mask,imask)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: type
       integer, intent(in) :: ids(:)
       logical, allocatable, intent(inout), optional :: mask(:)
       integer, allocatable, intent(inout), optional :: imask(:)
     end subroutine attype_celatom_mask
     module function attype_celatom_to_id(sysc,type,id)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: type
       integer, intent(in) :: id
       integer :: attype_celatom_to_id
     end function attype_celatom_to_id
     module function attype_rows_whole(sysc,type,iat) result(ok)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: type
       integer, intent(in) :: iat(:)
       logical :: ok
     end function attype_rows_whole
     module function attype_rows(sysc,type,iat) result(irow)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: type
       integer, intent(in) :: iat(:)
       integer, allocatable :: irow(:)
     end function attype_rows
     module function attype_celatom_ids(sysc,type) result(id)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: type
       integer, allocatable :: id(:)
     end function attype_celatom_ids
     module function attype_celatom_type(sysc) result(type)
       class(sysconf), intent(inout) :: sysc
       integer :: type
     end function attype_celatom_type
     module function attype_type_id_to_id(sysc,typein,id,typeout)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: typein
       integer, intent(in) :: id
       integer, intent(in) :: typeout
       integer :: attype_type_id_to_id
     end function attype_type_id_to_id
     module subroutine attype_add_atom(sysc,type,is,x,errmsg)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: type
       integer, intent(in) :: is
       real*8, intent(in) :: x(3)
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine attype_add_atom
     module subroutine attype_reorder(sysc,type,iord,errmsg)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: type
       integer, intent(in) :: iord(:)
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine attype_reorder
     module subroutine attype_swap_atoms(sysc,type,i1,i2,errmsg)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: type
       integer, intent(in) :: i1, i2
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine attype_swap_atoms
     module subroutine swap_molecules(sysc,i1,i2,errmsg)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: i1, i2
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine swap_molecules
     module subroutine set_atom_position(sysc,type,id,x,forcewyc,copybonding,errmsg)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: type
       integer, intent(in) :: id
       real*8, intent(in) :: x(3)
       logical, intent(in) :: forcewyc
       logical, intent(in), optional :: copybonding
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine set_atom_position
     module subroutine set_molecule_position(sysc,type,id,x,copybonding,errmsg)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: type
       integer, intent(in) :: id
       real*8, intent(in) :: x(3)
       logical, intent(in), optional :: copybonding
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine set_molecule_position
     module subroutine set_molecule_rotation(sysc,id,euler,copybonding,errmsg)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: id
       real*8, intent(in) :: euler(3)
       logical, intent(in), optional :: copybonding
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine set_molecule_rotation
     module subroutine set_atomic_number(sysc,type,id,iz,setatomnames,copybonding)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: type
       integer, intent(in) :: id
       integer, intent(in) :: iz
       logical, intent(in), optional :: setatomnames
       logical, intent(in), optional :: copybonding
     end subroutine set_atomic_number
     module subroutine add_species(sysc,iz)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: iz
     end subroutine add_species
     module subroutine remove_bond(sysc,iat1,iat2,lvec)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: iat1, iat2
       integer, intent(in) :: lvec(3)
     end subroutine remove_bond
     module subroutine set_bond_order(sysc,iat1,iat2,lvec,order)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: iat1, iat2
       integer, intent(in) :: lvec(3)
       integer, intent(in) :: order
     end subroutine set_bond_order
     module subroutine add_bond(sysc,iat1,iat2,lvec,order)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: iat1, iat2
       integer, intent(in) :: lvec(3)
       integer, intent(in) :: order
     end subroutine add_bond
     module subroutine change_valence(sysc,icel,mode,errmsg)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: icel, mode
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine change_valence
     module subroutine remove_atom_hydrogens(sysc,icel)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: icel
     end subroutine remove_atom_hydrogens
     module subroutine trim_branch(sysc,icel)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: icel
     end subroutine trim_branch
     module subroutine create_bond(sysc,idx1,idx2,removeh,errmsg)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: idx1(4), idx2(4)
       logical, intent(in) :: removeh
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine create_bond
     module subroutine add_atoms_fragment(sysc,nat,zat,x,newbonds,newbondx,errmsg)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: nat
       integer, intent(in) :: zat(nat)
       real*8, intent(in) :: x(3,nat)
       integer, intent(in), optional :: newbonds(:,:)
       real*8, intent(in), optional :: newbondx(:,:)
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine add_atoms_fragment
     module subroutine replace_atoms_fragment(sysc,ndel,idel,nadd,zat,x,nstar0,newbonds,newbondx,errmsg)
       use types, only: neighstar
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: ndel
       integer, intent(in) :: idel(ndel)
       integer, intent(in) :: nadd
       integer, intent(in) :: zat(nadd)
       real*8, intent(in) :: x(3,nadd)
       type(neighstar), intent(in), optional :: nstar0(nadd)
       integer, intent(in), optional :: newbonds(:,:)
       real*8, intent(in), optional :: newbondx(:,:)
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine replace_atoms_fragment
     module subroutine reread_geometry_from_file(sysc,errmsg)
       class(sysconf), intent(inout) :: sysc
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine reread_geometry_from_file
     module subroutine move_cell(sysc,aa,bb,forcewyc,copybonding,errmsg)
       class(sysconf), intent(inout) :: sysc
       real*8, intent(in) :: aa(3), bb(3)
       logical, intent(in) :: forcewyc
       logical, intent(in), optional :: copybonding
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine move_cell
     module subroutine transform_cell(sysc,mode,refine,errmsg,keepcell)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: mode
       logical, intent(in) :: refine
       character(len=:), allocatable, intent(inout) :: errmsg
       logical, intent(in), optional :: keepcell
     end subroutine transform_cell
     module subroutine transform_cell_matrix(sysc,x0,t0,doinv,errmsg,label)
       class(sysconf), intent(inout) :: sysc
       real*8, intent(in) :: x0(3,3), t0(3)
       logical, intent(in) :: doinv
       character(len=:), allocatable, intent(inout) :: errmsg
       character(len=*), intent(in), optional :: label
     end subroutine transform_cell_matrix
     module subroutine set_vacuum(sysc,iaxis,vac,ipos,orthogonal,keepmol,docut,cut,copybonding,errmsg,changed)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: iaxis
       real*8, intent(in) :: vac
       integer, intent(in) :: ipos
       logical, intent(in) :: orthogonal, keepmol, docut
       real*8, intent(in) :: cut
       logical, intent(in) :: copybonding
       character(len=:), allocatable, intent(inout) :: errmsg
       logical, intent(out) :: changed
     end subroutine set_vacuum
     module subroutine shift_origin(sysc,itype,id,errmsg)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: itype
       integer, intent(in) :: id
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine shift_origin
     module subroutine molecule_to_crystal(sysc,errmsg)
       class(sysconf), intent(inout) :: sysc
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine molecule_to_crystal
     module function cell_periods(sysc) result(nper)
       class(sysconf), intent(in) :: sysc
       integer :: nper(3)
     end function cell_periods
     module subroutine cell_repeat(sysc,iaxis,n,errmsg)
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: iaxis
       integer, intent(in) :: n
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine cell_repeat
     module subroutine cell_nice_list(sysc,inice,doreach,mindisp,nc,ic0,cand,ibest,errmsg)
       use crystalmod, only: nice_cell
       class(sysconf), intent(inout) :: sysc
       integer, intent(in) :: inice
       logical, intent(in) :: doreach, mindisp
       integer, allocatable, intent(out) :: nc(:), ic0(:), ibest(:)
       type(nice_cell), allocatable, intent(out) :: cand(:)
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine cell_nice_list
     module subroutine cell_nice_count(sysc,cand,errmsg)
       use crystalmod, only: nice_cell
       class(sysconf), intent(inout) :: sysc
       type(nice_cell), intent(inout) :: cand(:)
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine cell_nice_count
     module subroutine recalc_symmetry(sysc,errmsg)
       class(sysconf), intent(inout) :: sysc
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine recalc_symmetry
     module subroutine clear_symmetry(sysc)
       class(sysconf), intent(inout) :: sysc
     end subroutine clear_symmetry
     module subroutine reduce_symmetry(sysc,del,errmsg)
       class(sysconf), intent(inout) :: sysc
       logical, intent(in) :: del(:)
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine reduce_symmetry
     module subroutine refine_symmetry(sysc,errmsg)
       class(sysconf), intent(inout) :: sysc
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine refine_symmetry
     module subroutine wholemols_op(sysc,errmsg)
       class(sysconf), intent(inout) :: sysc
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine wholemols_op
     module subroutine spg_analysis(sysc,eps,sym,num)
       class(sysconf), intent(inout) :: sysc
       real*8, allocatable, intent(inout) :: eps(:)
       character(len=11), allocatable, intent(inout) :: sym(:)
       integer, allocatable, intent(inout) :: num(:)
     end subroutine spg_analysis
     module subroutine undo_reset(sysc)
       class(sysconf), intent(inout) :: sysc
     end subroutine undo_reset
     module subroutine undo_capture(sysc,time,label)
       class(sysconf), intent(inout) :: sysc
       real*8, intent(in) :: time
       character(len=*), intent(in) :: label
     end subroutine undo_capture
     module subroutine view_shift(sysc,shift)
       class(sysconf), intent(inout) :: sysc
       real*8, intent(in) :: shift(3)
     end subroutine view_shift
     module subroutine undo_note_objects(sysc,label,gesture)
       class(sysconf), intent(inout) :: sysc
       character(len=*), intent(in) :: label
       logical, intent(in), optional :: gesture
     end subroutine undo_note_objects
     module subroutine undo_labels(sysc,lundo,lredo)
       class(sysconf), intent(in) :: sysc
       character(len=:), allocatable, intent(out) :: lundo, lredo
     end subroutine undo_labels
     module subroutine undo_frame_begin(sysc,busy)
       class(sysconf), intent(inout) :: sysc
       logical, intent(in) :: busy
     end subroutine undo_frame_begin
     module subroutine undo_frame_end(sysc,busy)
       class(sysconf), intent(inout) :: sysc
       logical, intent(in) :: busy
     end subroutine undo_frame_end
     module subroutine undo(sysc,errmsg)
       class(sysconf), intent(inout) :: sysc
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine undo
     module subroutine redo(sysc,errmsg)
       class(sysconf), intent(inout) :: sysc
       character(len=:), allocatable, intent(inout) :: errmsg
     end subroutine redo
     module function can_undo(sysc)
       class(sysconf), intent(in) :: sysc
       logical :: can_undo
     end function can_undo
     module function can_redo(sysc)
       class(sysconf), intent(in) :: sysc
       logical :: can_redo
     end function can_redo
     !xx! sighole submodule !xx!
     module function sighole_find(isys,ix) result(ie)
       integer, intent(in) :: isys, ix
       integer :: ie
     end function sighole_find
     module subroutine sighole_store(isys,res,opts,title)
       integer, intent(in) :: isys
       type(sigmahole_results), allocatable, intent(inout) :: res(:)
       type(sigmahole_options), intent(in) :: opts
       character(len=*), intent(in) :: title
     end subroutine sighole_store
     module subroutine sighole_clear(isys)
       integer, intent(in) :: isys
     end subroutine sighole_clear
  end interface

end module systems
