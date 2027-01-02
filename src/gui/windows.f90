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

! The class to handle ImGui windows.
module windows
  use crystalmod, only: nice_cell, vacpos_center, struct_comparison, xrpd_lambda_def, xrpd_fpol_def,&
     xrpd_alpha_def, xrpd_sigma_def, xrpd_th2ini_def, xrpd_th2end_def, crystal,&
     xrpd_max_elong_def_quick, xrpd_max_ang_def_quick, xrpd_peaklist
  use systemmod, only: field_ref, propty_item, propid_NUM
  use iso_c_binding
  use representations, only: representation, planar_shape, rep_shape, text_item, measurement_item,&
     rep_axes, reptype_planar, reptype_shapes, reptype_text, reptype_measure, reptype_axes,&
     reptype_atoms, rep_gpaths, gpaths_rad_def, plane_def, relief_def, iso_level_ptsang
  use scenes, only: scene, rep_ref
  use systems, only: sys_ref
  use nci, only: nci_options, nci_result
  use stm, only: stm_frame
  use fragmentmod, only: fragment
  use interfaces_cimgui, only: ImVec2
  use utils, only: iw_section, iw_plotcurve, iw_cmap_hot, iw_cmap_rdbu
  use global, only: rborder_def
  use meshmod, only: mesh_level_small, mesh_level_good
  use hirshfeld, only: hirsh_tol_def, hirsh_maxit_def
  use crystalseedmod, only: crystalseed
  use types, only: pointpropable, vstring
  use param, only: isformat_r_unknown, eye, mlen,&
     isformat_w_xyz, isformat_w_gjf, isformat_w_cml, isformat_w_obj,&
     isformat_w_ply, isformat_w_off, isformat_w_gaussian_periodic, isformat_w_qein,&
     isformat_w_aimsin, isformat_w_vasp, isformat_w_abinit, isformat_w_elk,&
     isformat_w_tessel, isformat_w_critic, isformat_w_cif, isformat_w_crystal,&
     isformat_w_shelx, isformat_w_octave, isformat_w_dcpdb, isformat_w_gulp,&
     isformat_w_lammps, isformat_w_siesta_fdf, isformat_w_siesta_struct,&
     isformat_w_dftbp_hsd, isformat_w_dftbp_gen, isformat_w_pyscf,&
     isformat_w_tinkerfrac, isformat_w_pdb, isformat_w_castepcell, isformat_w_alamode,&
     isformat_w_unknown, isformat_w_max, bohrtoa
  implicit none

  private

  ! reasons a button is disabled that are the same in several windows
  ! (why in iw_tooltip)
  character(len=*), parameter :: why_nosys = "the system of this window is not available"
  character(len=*), parameter :: why_picking = "a pick is in progress (click in the view)"
  character(len=*), parameter :: why_nosel = "no atoms are selected in the view"
  character(len=*), parameter :: why_noreal = "the view is not showing the system in real space"
  character(len=*), parameter :: why_dialog = "a file dialog of this window is open"
  character(len=*), parameter :: why_noscene = "there is no system in the view"
  character(len=*), parameter :: why_nocrys = "the system is not a crystal"
  character(len=*), parameter :: why_nomol = "the system is not a molecule"
  character(len=*), parameter :: why_mdrun = "the dynamics is running"
  character(len=*), parameter :: why_noview = "this window has no view to work on"
  character(len=*), parameter :: why_loading = "the system is still being loaded"
  character(len=*), parameter :: why_loadingall = "the systems are still being loaded"
  character(len=*), parameter :: why_group = "this entry is a group, not a system"
  character(len=*), parameter :: why_nosystems = "no systems are loaded"
  character(len=*), parameter :: why_novolume = "the region has no volume"
  character(len=*), parameter :: why_noplot = "the plot is not drawn (open the Plot section)"
  character(len=*), parameter :: why_nofile = "no file is chosen"
  public :: why_noscene, why_nocrys, why_nomol, why_loadingall, why_nosystems

  ! shared style of the transient region-box preview (extract window and
  ! isosurface editor): color, opacity of the faces, and edge thickness
  real(c_float), parameter :: region_rgb(3) = (/0.35_c_float,0.75_c_float,1.0_c_float/)
  real(c_float), parameter :: region_alpha = 0.12_c_float
  real*8, parameter :: region_edgerad = 0.06d0 / bohrtoa
  ! region mode of the cube window beyond the iso_region_* ones: the
  ! nodes of a grid field (region_form)
  integer, parameter :: region_native = -1

  ! outcomes of a forced view pick (view_pick_result)
  integer, parameter :: ipick_pending = 0 ! the pick has not finished yet
  integer, parameter :: ipick_lost = 1 ! taken over, view moved to another system, or stale geometry
  integer, parameter :: ipick_cancelled = 2 ! finished without delivering a point
  integer, parameter :: ipick_point = 3 ! finished; the picked point was delivered

  ! the buffer for the output console
  character(kind=c_char,len=:), allocatable, target :: outputb
  integer(c_size_t) :: lob = 0
  integer(c_size_t), parameter :: maxlob = 2000000
  real*8 :: timelast_output_written = 0d0 ! time the output was last written

  ! the buffer for the input console
  character(kind=c_char,len=:), allocatable, target :: inputb
  integer(c_size_t), parameter :: maxlib = 40000

  ! last directory used by the save windows (okfile_default/okfile_save_dir)
  character(len=:), allocatable :: okfile_lastdir

  ! structure write formats, shared by the windows that write structure
  ! files (saveas, save_multiple).
  ! format names, indexed by the isformat_w constants
  character(len=32), parameter :: fmtnames(isformat_w_max) = (/&
     "xyz file (.xyz)                 ",& ! isformat_w_xyz
     "Gaussian input (.gjf)           ",& ! isformat_w_gjf
     "CML file (.cml)                 ",& ! isformat_w_cml
     "Wavefront obj (.obj)            ",& ! isformat_w_obj
     "PLY file (.ply)                 ",& ! isformat_w_ply
     "OFF file (.off)                 ",& ! isformat_w_off
     "Gaussian input, periodic (.gau) ",& ! isformat_w_gaussian_periodic
     "Quantum ESPRESSO input (.pwi)   ",& ! isformat_w_qein
     "FHIaims input (.in)             ",& ! isformat_w_aimsin
     "VASP POSCAR (.POSCAR)           ",& ! isformat_w_vasp
     "abinit input (.abin)            ",& ! isformat_w_abinit
     "elk GEOMETRY.OUT (.elk)         ",& ! isformat_w_elk
     "tessel input (.tess)            ",& ! isformat_w_tessel
     "critic2 input (.cri)            ",& ! isformat_w_critic
     "CIF file (.cif)                 ",& ! isformat_w_cif
     "CRYSTAL input (.d12)            ",& ! isformat_w_crystal
     "SHELX res (.res)                ",& ! isformat_w_shelx
     "escher/octave (.m)              ",& ! isformat_w_octave
     "dcp database (.db)              ",& ! isformat_w_dcpdb
     "GULP input (.gin)               ",& ! isformat_w_gulp
     "LAMMPS data (.lammps)           ",& ! isformat_w_lammps
     "SIESTA fdf (.fdf)               ",& ! isformat_w_siesta_fdf
     "SIESTA STRUCT_IN (.struct_in)   ",& ! isformat_w_siesta_struct
     "DFTB+ hsd (.hsd)                ",& ! isformat_w_dftbp_hsd
     "DFTB+ gen (.gen)                ",& ! isformat_w_dftbp_gen
     "pyscf script (.pyscf)           ",& ! isformat_w_pyscf
     "TINKER frac (.frac)             ",& ! isformat_w_tinkerfrac
     "pdb file (.pdb)                 ",& ! isformat_w_pdb
     "CASTEP cell (.cell)             ",& ! isformat_w_castepcell
     "alamode input (.alm.in)         "/) ! isformat_w_alamode

  ! canonical extension for each format, indexed by the isformat_w constants
  character(len=9), parameter :: fmtext(isformat_w_max) = (/&
     "xyz      ","gjf      ","cml      ","obj      ","ply      ",&
     "off      ","gau      ","pwi      ","in       ","POSCAR   ",&
     "abin     ","elk      ","tess     ","cri      ","cif      ",&
     "d12      ","res      ","m        ","db       ","gin      ",&
     "lammps   ","fdf      ","struct_in","hsd      ","gen      ",&
     "pyscf    ","frac     ","pdb      ","cell     ","alm.in   "/)

  ! order of the formats in the combo
  integer, parameter :: fmtperm(isformat_w_max) = (/isformat_w_aimsin,isformat_w_cif,&
     isformat_w_qein,isformat_w_vasp,isformat_w_castepcell,isformat_w_shelx,&
     isformat_w_crystal,isformat_w_abinit,isformat_w_elk,isformat_w_gjf,&
     isformat_w_gaussian_periodic,isformat_w_xyz,isformat_w_cml,isformat_w_alamode,&
     isformat_w_critic,isformat_w_octave,isformat_w_dcpdb,isformat_w_gulp,&
     isformat_w_lammps,isformat_w_siesta_fdf,isformat_w_siesta_struct,&
     isformat_w_dftbp_hsd,isformat_w_dftbp_gen,isformat_w_pyscf,isformat_w_tinkerfrac,&
     isformat_w_tessel,isformat_w_pdb,isformat_w_obj,isformat_w_ply,isformat_w_off/)

  ! options for the format combos, built once on first use by
  ! build_write_format_combo. The first entry is "Auto-detect"; the format
  ! entries proper start at write_format_combostr(icombo_fmt1:), in fmtperm order.
  character(kind=c_char,len=:), allocatable, target :: write_format_combostr
  integer :: icombo_fmt1 = 1

  ! view modes (positive = normal, user-selectable; negative = forced).
  integer, parameter, public :: vm_objedit = -13 ! object editing (w%annot, armed in the annotation row or an object editor)
  integer, parameter, public :: vm_pick_bond = -12 ! forced by a window awaiting a bond pick
  integer, parameter, public :: vm_builder_bondorder = -11 ! forced by builder: cycle the bond order (persistent)
  integer, parameter, public :: vm_builder_bondremove = -10 ! forced by builder: remove bonds (persistent)
  integer, parameter, public :: vm_builder_bondh = -9 ! forced by builder: create bonds, dropping a hydrogen (persistent)
  integer, parameter, public :: vm_builder_bond = -8 ! forced by builder: create bonds (persistent)
  integer, parameter, public :: vm_builder_trim = -7 ! forced by builder: trim branches (persistent)
  integer, parameter, public :: vm_builder_addfragment = -6 ! forced by builder: add fragments (persistent)
  integer, parameter, public :: vm_builder_addatom = -5 ! forced by builder: add atoms (persistent)
  integer, parameter, public :: vm_builder_remove = -4 ! forced by builder: remove atoms (persistent)
  integer, parameter, public :: vm_builder_valence = -3 ! forced by builder: change valence (persistent)
  integer, parameter, public :: vm_mdinteract = -2 ! forced during interactive dynamics
  integer, parameter, public :: vm_pick_atom = -1 ! forced by a window awaiting an atom pick
  integer, parameter, public :: vm_navigate  = 0
  integer, parameter, public :: vm_select    = 1
  integer, parameter, public :: vm_movemol   = 2
  integer, parameter, public :: vm_moveatom  = 3
  integer, parameter, public :: vm_NUM = 3 ! highest user-selectable mode (combo)
  integer, parameter, public :: vm_builder_lo = vm_builder_bondorder ! lower bound of the builder-mode range
  integer, parameter, public :: vm_builder_hi = vm_builder_valence ! upper bound of the builder-mode range
  integer, parameter, public :: vm_lo = vm_objedit ! lowest mode id (the vmnames lower bound)

  ! Longest message in the view bar, next to the mode combo (characters):
  ! the mode hints and the prompts of the windows that force a mode are
  ! written to fit; anything longer (an error, a fragment name) is cut
  ! short there, with the full text in a tooltip. The default view leaves
  ! room for about 59 characters.
  integer, parameter, public :: vmbar_maxlen = 50

  ! The tool selected in the builder toolbar (window%builder_tool), which
  ! chooses what the contextual panel shows. A tool that arms a pick mode
  ! is identified by its vm_builder_* constant (negative); it_edit is the
  ! distance/angle/dihedral editor, which is driven by the selection
  ! instead; it_none is no tool. The constants above it_edit are the
  ! cell tools that have a panel and no view mode of their own
  ! (it_repeat repeats the cell, it_pickcell makes a cell of lattice
  ! vectors picked in the view, it_lattice has the lattice parameters,
  ! it_orient makes a cell along a plane or a direction, it_vacuum sets
  ! the vacuum along an axis):
  ! the panel stays on display until it is closed, while the system is
  ! a crystal. They all sit above the view modes so that the two sets
  ! of constants never collide.
  integer, parameter, public :: it_none = 0
  integer, parameter, public :: it_edit = vm_NUM + 1
  integer, parameter, public :: it_repeat = vm_NUM + 2
  integer, parameter, public :: it_pickcell = vm_NUM + 3
  integer, parameter, public :: it_lattice = vm_NUM + 4
  integer, parameter, public :: it_orient = vm_NUM + 5
  integer, parameter, public :: it_vacuum = vm_NUM + 6

  ! highest n-mer order the extract window can be asked for
  integer, parameter, public :: nmer_max = 10

  ! tabs of the geometry window that another window can ask it to show
  ! (w%geometry_seltab); only the ones with an external entry point
  integer, parameter, public :: geomtab_none = 0
  integer, parameter, public :: geomtab_atoms = 1
  integer, parameter, public :: geomtab_cell = 2
  integer, parameter, public :: geomtab_bonds = 3
  integer, parameter, public :: geomtab_symmetry = 4
  ! the sections of the geometry window: cell tab, bonds tab, symmetry tab
  integer, parameter :: geomsec_latpar = 1 ! lattice parameters
  integer, parameter :: geomsec_celltr = 2 ! standard cells
  integer, parameter :: geomsec_super = 3 ! supercell
  integer, parameter :: geomsec_sublat = 4 ! sublattices of the selected size
  integer, parameter :: geomsec_bondops = 5 ! bond operations
  integer, parameter :: geomsec_sysbonds = 6 ! system bonds
  integer, parameter :: geomsec_bondcalc = 7 ! bond calculation
  integer, parameter :: geomsec_symgroup = 8 ! point group or space group
  integer, parameter :: geomsec_symops = 9 ! symmetry operations
  integer, parameter :: geomsec_symcen = 10 ! centering vectors
  integer, parameter :: geomsec_symanal = 11 ! space group analysis
  integer, parameter :: geomsec_origin = 12 ! origin
  integer, parameter :: geomsec_vacuum = 13 ! vacuum
  integer, parameter :: geometry_nsec = 13
  ! where the cell is cut to set the vacuum, in the cell form of the
  ! geometry window and of the builder (a cut that is not at the
  ! largest gap is prepared with its settings and made with Apply)
  integer, parameter :: vaccut_gap = 1 ! at the largest gap
  integer, parameter :: vaccut_position = 2 ! at a given position
  integer, parameter :: vaccut_atom = 3 ! at an atom picked in the view
  ! how the supercell transformation of the geometry window is given
  integer(c_int), parameter :: cellmode_simple = 0 ! integer multiples of a/b/c
  integer(c_int), parameter :: cellmode_matrix = 1 ! lattice vectors typed or picked
  integer(c_int), parameter :: cellmode_search = 2 ! chosen from the supercell search
  integer(c_int), parameter :: cellmode_orient = 3 ! an axis along a direction or perpendicular to a plane
  ! values of window%geometry_lvpick_row while an atom is being picked
  ! (the lattice vectors are rows 1 to 3: lvpick_origin and up is an
  ! atom), in the cell form of the geometry window and of the builder
  integer, parameter :: lvpick_origin = 4 ! the atom at the new origin
  integer, parameter :: lvpick_vaccut = 5 ! the atom at the cut of the vacuum
  ! criteria of the supercell search (the options of its combo)
  integer, parameter :: cellcrit_nice = 1 ! largest inscribed sphere (NEWCELL NICE)
  integer, parameter :: cellcrit_reach = 2 ! longest shortest lattice vector (NEWCELL REACH)

  character(len=17), parameter, public :: vmnames(vm_lo:vm_NUM) = (/&
     "Edit Object      ",& ! vm_objedit (the combo shows the object type instead)
     "Pick Bonds       ",& ! vm_pick_bond
     "Bond Order       ",& ! vm_builder_bondorder
     "Remove Bonds     ",& ! vm_builder_bondremove
     "Create Bonds (-H)",& ! vm_builder_bondh
     "Create Bonds     ",& ! vm_builder_bond
     "Trim Branches    ",& ! vm_builder_trim
     "Add Fragments    ",& ! vm_builder_addfragment
     "Add Atoms        ",& ! vm_builder_addatom
     "Remove Atoms     ",& ! vm_builder_remove
     "Change Valence   ",& ! vm_builder_valence
     "Interact (MD)    ",& ! vm_mdinteract
     "Pick Atoms       ",& ! vm_pick_atom
     "Navigate         ",& ! vm_navigate
     "Select           ",& ! vm_select
     "Move Molecules   ",& ! vm_movemol
     "Move Atoms       "&  ! vm_moveatom
     /)

  ! A staged atom pick for the operations that need two atoms chosen one
  ! after the other (create bond, geometry add-bond). Holds the first pick
  ! and the time it was staged (or the pick session was armed), so a
  ! geometry change in between invalidates the stored cell-atom index.
  type pairpick
     integer :: idx(4) = 0 ! staged atom (cell index + lattice vector; 0 = none)
     real*8 :: time = 0d0 ! time the atom was staged or the pick was armed
   contains
     procedure :: arm => pairpick_arm ! stamp the time without staging an atom
     procedure :: stage => pairpick_stage ! store the atom and stamp the time
     procedure :: clear => pairpick_clear ! forget the staged atom and the time
     procedure :: is_staged => pairpick_is_staged ! an atom is staged
     procedure :: is_stale => pairpick_is_stale ! the geometry changed since the stamp
     procedure :: same => pairpick_same ! the staged atom equals this pick
  end type pairpick

  ! The critical points window: one seed of the AUTO search. typ is the
  ! AUTO seed kind (cpseed_*, numbered as the entries of the kind
  ! combo). Positions are fractional for crystals and Cartesian Å for
  ! molecules (the frame of the input coordinates, as AUTO reads them);
  ! distances are in Å. The parameters a kind does not use are ignored.
  integer, parameter :: cpseed_ws = 0
  integer, parameter :: cpseed_pair = 1
  integer, parameter :: cpseed_triplet = 2
  integer, parameter :: cpseed_line = 3
  integer, parameter :: cpseed_sphere = 4
  integer, parameter :: cpseed_oh = 5
  integer, parameter :: cpseed_point = 6
  integer, parameter :: cpseed_mesh = 7
  ! The critical points window: kinds of blocking job
  integer, parameter :: cpjob_search = 0 ! AUTO with the Search tab's options
  integer, parameter :: cpjob_add = 1 ! AUTO from one point, appending to the list
  integer, parameter :: cpjob_delete = 2 ! delete the CPs in pending_del, rebuild the graph
  integer, parameter :: cpjob_export = 3 ! write the CPs to a file (CPREPORT)
  integer, parameter :: cpjob_estimate = 4 ! time a sample of the searches from the seeds
  ! The critical points window: targets of a pick in the view
  integer, parameter :: cppick_add = 1 ! the point to add a CP from (a bond or a point)
  integer, parameter :: cppick_x0 = 2 ! the first position of a seed (center, start, position)
  integer, parameter :: cppick_x1 = 3 ! the end of a LINE seed
  integer, parameter :: cppick_clipx0 = 4 ! the first CLIP corner, or the CLIP sphere center
  integer, parameter :: cppick_clipx1 = 5 ! the second CLIP corner
  ! The trace gradient paths window: targets of a pick in the view
  integer, parameter :: gppick_cp = 1 ! a seed CP, added to the selection
  integer, parameter :: gppick_point = 2 ! a point, traced up and down
  ! The trace gradient paths window: kinds of blocking job
  integer, parameter :: gpjob_trace = 0 ! trace the paths of the selected CPs
  integer, parameter :: gpjob_estimate = 1 ! time a sample of that trace
  integer, parameter :: gpjob_point = 2 ! single shot: the paths up and down from pending_x
  ! The levels of an atomic mesh (meshmod), in the order of the
  ! mesh_level_* parameters: the entries of a combo that starts at one
  character(len=*), parameter :: meshlevel_names = "Small" // c_null_char // "Normal" // c_null_char //&
     "Good" // c_null_char // "Very good" // c_null_char // "Amazing" // c_null_char
  type cp_seed_ui
     integer :: typ = cpseed_ws ! seed kind
     integer(c_int) :: depth = 1 ! WS/OH subdivision level (0-7)
     integer(c_int) :: npts = 5 ! number of points (PAIR, LINE)
     integer(c_int) :: nr = 3 ! radial points (OH, SPHERE)
     integer(c_int) :: ntheta = 5 ! polar points (SPHERE)
     integer(c_int) :: nphi = 5 ! azimuthal points (SPHERE)
     real*8 :: x0(3) = 0d0 ! center/start (WS, OH, SPHERE, LINE, POINT)
     real*8 :: x1(3) = 0d0 ! end (LINE)
     real*8 :: rad = 0d0 ! radius, Å (WS: <= 0 = the whole cell; OH, SPHERE: required)
     real*8 :: dist = 15d0 * bohrtoa ! maximum pair distance (PAIR, TRIPLET), Å
     integer :: mlevel = mesh_level_small ! level of the mesh (MESH)
  end type cp_seed_ui
  public :: cp_seed_ui

  !> Writing a table of a window as text (table_write_begin and
  !> table_write_end; the tables are identified by an integer chosen by
  !> the window): the table captured in this frame and where it goes;
  !> the text file the window's tables are written to, the table whose
  !> write to it is pending (set by the save dialog), and the table
  !> that opened that dialog.
  type table_write_state
     integer :: table = 0
     integer :: dest = 0
     character(len=:), allocatable :: file
     integer :: pending = 0
     integer :: dialog = 0
  end type table_write_state
  public :: table_write_state

  !> Display settings of a column of the results table of the
  !> critical points window: a built-in column, or a point property
  !> (kept by property name)
  type cp_ppcol
     character*10 :: name = "" ! the point property (blank for built-in columns)
     logical :: show = .true. ! show the column
     logical :: expo = .true. ! exponential notation (or fixed point)
     integer(c_int) :: ndec = 5 ! number of decimal places
  end type cp_ppcol

  !> Per-window state of the critical points window (Tools > Critical
  !> Points): the AUTO form (field, seeds, options), the pending
  !> blocking job, and the results table. The seeds are reset
  !> to AUTO's defaults for the system when the window moves to another
  !> system.
  type cp_state
     type(sys_ref) :: sys ! system the form is set up for
     type(field_ref) :: fref ! field to search
     type(field_ref) :: req ! request: open on this field (uid 0 = none)
     type(cp_seed_ui), allocatable :: seed(:) ! the seeds
     ! advanced options: used only if the corresponding use_ is set
     logical :: use_gradeps = .false., use_cpeps = .false., use_nuceps = .false.
     logical :: use_nucepsh = .false., use_epsdegen = .false.
     character(len=32) :: gradeps = "1e-12" ! gradient norm of a CP (as typed)
     real*8 :: cpeps = 1d-2 * bohrtoa ! minimum distance between CPs (Å)
     real*8 :: nuceps = 0.1d0 * bohrtoa ! minimum distance to a nucleus (Å)
     real*8 :: nucepsh = 0.2d0 * bohrtoa ! same, hydrogen (Å)
     character(len=32) :: epsdegen = "1e-8" ! Hessian eigenvalue for a degenerate CP (as typed)
     character(len=1024) :: discard = "" ! DISCARD expression (empty = none)
     logical :: showseeds = .false. ! preview the seeds of the form in the view
     real(c_float) :: seedh = 0._c_float ! height of the content of the seed list in the last frame
     integer(c_int) :: iclip = 0 ! CLIP: 0 = none, 1 = cube, 2 = sphere
     real*8 :: clipx0(3) = 0d0 ! cube corner / sphere center (as seed positions)
     real*8 :: clipx1(3) = 1d0 ! cube corner
     real*8 :: cliprad = 5d0 ! sphere radius (Å)
     logical :: discard_existing = .false. ! start from the nuclei only
     logical :: nochk = .false. ! do not write the checkpoint
     ! the sections: Search tab (seeds; run, more = advanced options),
     ! Results tab (point properties, closed to begin with; the
     ! critical points), Export tab (file; options)
     type(iw_section) :: secseeds, secrun, secresults, secfile, secoptions
     type(iw_section) :: secprops = iw_section(open=.false.)
     ! blocking job (gui_main%pending_block_window), run by the main
     ! loop after the frame with its overlay
     integer :: pending_view = 0 ! view the job was requested in
     integer :: pending_kind = cpjob_search ! kind of job (cpjob_*)
     character(len=:), allocatable :: pending_line ! AUTO options of the job (search, add)
     ! seed preview: the seeds (Cartesian, absolute frame, bohr) of the AUTO
     ! options seedline, for system seedsys and field data seedcuid at geometry time seedtime
     real*8, allocatable :: seedx(:,:)
     character(len=:), allocatable :: seedline
     integer :: seedsys = 0
     integer*8 :: seedcuid = 0 ! data of the field (its cuid) the seeds are for
     real*8 :: seedtime = -1d0
     logical :: seednew = .false. ! seedx changed since the preview was last built
     ! estimated time of the search from seedx (text; deallocated when the seeds go stale)
     character(len=:), allocatable :: estimate
     ! export (the file is w%okfile): the format (index into the format
     ! combo of the Export tab, 0 = auto-detect), the gradient paths
     ! (GRAPH), the k-point length, Cartesian coordinates (FHIaims), the
     ! unit cell (3D models), and the pdb file and its strong-bond
     ! density threshold (VMD)
     integer :: expformat = 0
     logical :: expgraph = .false.
     real(c_float) :: exprk = 50._c_float
     logical :: expcartesian = .false.
     logical :: expdocell = .true.
     logical :: exppdb = .false.
     real(c_float) :: expstrong = 0.1_c_float
     ! the symmetry-unique CPs selected in the results table (for
     ! deletion; size ncp, reset when the CP list changes; the
     ! shift-click anchor is w%lastselected), and a pending pick in the
     ! view: the point of the single-shot search, or a position of the
     ! form
     logical, allocatable :: sel(:)
     integer :: picking = 0 ! the target of a pending pick in the view (cppick_*, 0 = none)
     integer :: pickseed = 0 ! seed whose position is picked (cppick_x0, cppick_x1)
     integer :: pickview = 0 ! view the pick was armed on
     type(pairpick) :: pick
     ! results
     logical, allocatable :: pending_del(:) ! the symmetry-unique CPs the delete job removes
     integer :: tablecell = 0 ! results table: symmetry-unique CPs (0) or cell CPs (1)
     ! results table: the settings of the built-in columns, by column
     ! id (the ic_* of draw_results_tab; the type defaults, except as
     ! given; the notation and decimals apply to the numeric ones only);
     ! the settings of the point property columns, parallel to
     ! sys%propp (rebuilt by pp_sync, keeping them by property name);
     ! and a counter that changes the table's ImGui ID when a column
     ! other than the last is removed or replaced (ImGui keeps column
     ! state by position)
     type(cp_ppcol) :: bcol(0:20) = (/cp_ppcol(),cp_ppcol(),& ! delete, CP
        cp_ppcol(),cp_ppcol(),cp_ppcol(),cp_ppcol(),& ! x, y, z, Wyc
        cp_ppcol(ndec=3),cp_ppcol(show=.false.,ndec=3),& ! field, valence field
        cp_ppcol(show=.false.,ndec=3),cp_ppcol(show=.false.,ndec=3),& ! gradient, valence gradient
        cp_ppcol(ndec=3),cp_ppcol(show=.false.,ndec=3),& ! Laplacian, valence Laplacian
        cp_ppcol(show=.false.),cp_ppcol(show=.false.),cp_ppcol(show=.false.),& ! Hessian eigenvalues
        cp_ppcol(show=.false.,expo=.false.,ndec=4),cp_ppcol(),& ! ellipticity, endpoints
        cp_ppcol(show=.false.,expo=.false.,ndec=4),& ! path length
        cp_ppcol(show=.false.,expo=.false.,ndec=4),cp_ppcol(show=.false.,expo=.false.,ndec=4),& ! distances
        cp_ppcol(show=.false.,expo=.false.,ndec=2)/) ! angle
     type(cp_ppcol), allocatable :: ppcol(:)
     integer :: tablegen = 0
     logical :: sortdirty = .true.
     ! the point properties (sys%propp) at the symmetry-unique CPs: value
     ! and status (ncp,npropp; 0 = not evaluated, 1 = evaluated, -1 =
     ! could not be evaluated), for the list of point properties ppfor
     ! (unallocated = none yet; reset with the other table caches)
     real*8, allocatable :: ppval(:,:)
     integer, allocatable :: ppstat(:,:)
     type(pointpropable), allocatable :: ppfor(:)
     ! the form to add a point property: kind (0 = expression, then the
     ! keywords of POINTPROP), name, expression, and what is wrong
     ! with the expression (checked as it is typed)
     integer :: ppkind = 0
     character(len=10) :: ppname = ""
     character(len=1024) :: ppexpr = ""
     character(len=1024) :: ppexprerr = ""
     integer :: ihover(2) = 0 ! CP under the mouse in the table, drawn highlighted (as rep_cps%ihover)
     integer :: hoverview = 0 ! view whose critical points object has ihover
     integer*8 :: hoverview_uid = 0 ! ... and its uid (another window may take the slot)
     ! results table caches, valid for field tfield while the system's
     ! timelastchange_cplist is ttime
     integer :: tfield = -1
     real*8 :: ttime = -1d0
     character*1, allocatable :: wyc(:) ! Wyckoff letter of each symmetry-unique CP (crystals)
  end type cp_state
  public :: cp_state

  !> Per-window state of the trace gradient paths window (Tools > Trace
  !> Gradient Paths): the form (field, the selected seed CPs and the
  !> options, the style of the next groups of paths), a pending pick in
  !> the view, and the pending trace. The paths go to a gradient paths
  !> object of the view.
  type gpaths_state
     type(sys_ref) :: sys ! system the form is set up for
     type(field_ref) :: fref ! field whose gradient paths are traced
     ! the seed cell CPs selected in the table (size ncpcel; the
     ! shift-click anchor is w%lastselected), unselected when the field
     ! or its CP list changes: made for field selfref, when the system's
     ! timelastchange_cplist was seltime
     logical, allocatable :: sel(:)
     type(field_ref) :: selfref
     real*8 :: seltime = -1d0
     ! the options of each kind of seed CP: NCP (and nuclei) and CCP,
     ! a sphere of paths (number of azimuthal and polar angles); BCP,
     ! the paths in the plane (number, and starting angles,
     ! flux_method_*); RCP, the ring paths and the paths in the plane
     ! (none if npts_r = 0)
     integer(c_int) :: ntheta_n = 8
     integer(c_int) :: nphi_n = 5
     integer(c_int) :: npts_b = 24
     integer(c_int) :: method_b = 0
     logical :: ringpath = .true.
     integer(c_int) :: npts_r = 24
     integer(c_int) :: method_r = 0
     integer(c_int) :: ntheta_c = 8
     integer(c_int) :: nphi_c = 5
     logical :: sym = .true. ! crystals: trace the symmetry-unique CPs and carry the paths to all their copies
     type(iw_section) :: secseeds, secpaths ! the sections: the seeds, and the paths
     real(c_float) :: rgb(3) = (/0.85_c_float,0.45_c_float,0.10_c_float/) ! color of the next group
     real(c_float) :: rad = gpaths_rad_def ! radius of the next group (bohr)
     ! pending pick in the view (gppick_*, 0 = none): a seed CP, added
     ! to the selection; or a point, traced up and down (single shot)
     integer :: picking = 0
     integer :: pickview = 0
     type(pairpick) :: pick
     ! pending blocking job (gpjob_*; gui_main%pending_block_window),
     ! for view pending_view; the single-shot point (crystallographic)
     integer :: pending_kind = gpjob_trace
     integer :: pending_view = 0
     real*8 :: pending_x(3) = 0d0
     ! the last cost estimate (text), for the selection and options in
     ! estkey (deallocated when they change)
     character(len=:), allocatable :: estimate
     integer*8, allocatable :: estkey(:)
     ! the seed CP under the mouse in the table, highlighted in the
     ! critical points object of the view (as rep_cps%ihover)
     integer :: ihover(2) = 0
     integer :: hoverview = 0
     integer*8 :: hoverview_uid = 0
  end type gpaths_state
  public :: gpaths_state

  !> Settings of a property calculated by the point properties window:
  !> whether it is calculated and shown, and the notation and decimal
  !> places of its numbers. Point properties are kept by name.
  type point_col
     character*10 :: name = "" ! the point property (blank for the others)
     logical :: show = .true. ! calculate and show the property
     logical :: expo = .true. ! exponential notation (or fixed point)
     integer(c_int) :: ndec = 5 ! number of decimal places
  end type point_col

  !> Per-window state of the point properties window (Tools > Point
  !> Properties, the POINT keyword): the form (field, position, options),
  !> a pending pick in the view, and the report of the properties at the
  !> point, calculated again when key (what it was made from) changes.
  !> The position is fractional for crystals and Cartesian Å for
  !> molecules (the frame of the POINT coordinates).
  type point_state
     type(sys_ref) :: sys ! system the form is set up for
     type(field_ref) :: fref ! field whose properties are calculated
     real*8 :: x(3) = 0d0 ! the point
     ! the properties calculated at the point: the built-in ones (by
     ! propid_*; propid_field = the other fields, ALL) and the point
     ! properties of the system (by name)
     type(point_col) :: col(propid_NUM)
     type(point_col), allocatable :: ppcol(:)
     type(point_col) :: ppdef ! the settings a new point property starts with
     ! the form to add a point property: kind (0 = expression, then the
     ! keywords of POINTPROP), name, expression, and what is wrong
     ! with the expression (checked as it is typed)
     integer :: ppkind = 0
     character(len=10) :: ppname = ""
     character(len=1024) :: ppexpr = ""
     character(len=1024) :: ppexprerr = ""
     ! the sections: the point, the point properties of the system
     ! (closed to begin with), and the report
     type(iw_section) :: secpoint, secreport
     type(iw_section) :: secprops = iw_section(open=.false.)
     ! pending pick in the view
     logical :: picking = .false.
     integer :: pickview = 0
     type(pairpick) :: pick
     ! the report: the entries for the field and the error that stopped
     ! them; for the inputs in key and x
     type(propty_item), allocatable :: item(:)
     integer :: nitem = 0
     real(c_float) :: wcol(3) = 0._c_float ! widest number in each value column of the table
     character(len=:), allocatable :: errmsg
     integer*8, allocatable :: key(:)
     real*8 :: keyx(3) = 0d0
     real*8 :: keytime = -1d0
     character(len=:), allocatable :: keyexpr
  end type point_state
  public :: point_state

  !> One curve of the line profile window (Tools > Line Profile, the
  !> LINE keyword): a field and the quantity plotted (the LINE
  !> property: 0 = f, 1-3 = gradient components, 4 = gradient norm,
  !> 5-10 = Hessian components, 11 = Laplacian), or an arithmetic
  !> expression; its color; and its values at the points of the line,
  !> calculated again when key (what they were made from) changes.
  type line_curve
     integer :: uid = 0 ! identifier in the window (for the plot, which keeps per-curve state)
     logical :: show = .true. ! drawn in the plot
     logical :: intable = .true. ! a column in the table of values
     logical :: isexpr = .false. ! an expression (or a field)
     type(field_ref) :: fref ! the field
     integer :: nti = 0 ! the quantity of the field (LINE property)
     character(len=1024) :: expr = "" ! the expression
     character(len=1024) :: exprerr = "" ! what is wrong with it (checked as it is typed)
     real(c_float) :: rgb(3) = 0._c_float ! color
     real(c_double), allocatable :: y(:) ! the values at the points
     character(len=:), allocatable :: errmsg ! the error that stopped the calculation
     integer*8, allocatable :: key(:)
     character(len=:), allocatable :: keyexpr
  end type line_curve
  public :: line_curve

  !> Per-window state of the line profile window: the endpoints, the
  !> number of points, the curves, a pending pick in the view, and the
  !> line itself (distances of the points and the atoms and critical
  !> points on it), calculated again when the endpoints, the number of
  !> points, or the geometry change. The endpoints are fractional for
  !> crystals and Cartesian Å for molecules (the frame of the LINE
  !> coordinates).
  type line_state
     type(sys_ref) :: sys ! system the form is set up for
     real*8 :: xa(3) = 0d0 ! first endpoint
     real*8 :: xb(3) = 0d0 ! second endpoint
     integer(c_int) :: npts = 201 ! number of points
     type(line_curve), allocatable :: curve(:) ! the curves (ncurve)
     integer :: ncurve = 0
     integer :: ncolor = 0 ! curves added so far, for the color and identifier of the next one
     integer :: yscale = 0 ! the value axis: 0 = linear, 1 = symmetric log, 2 = log
     real(c_double) :: dcur = -1d0 ! the cursor in the plot (distance; < 0 = the middle of the line)
     ! the sections: the line, the curves, the plot, and the table of
     ! values (closed to begin with)
     type(iw_section) :: secline, seccurves, secplot
     type(iw_section) :: secdata = iw_section(open=.false.)
     ! pending pick in the view: the endpoint (1 = A, 2 = B)
     logical :: picking = .false.
     integer :: pickend = 1
     integer :: pickview = 0
     type(pairpick) :: pick
     ! the line: the distance of each point from A, and the atoms and
     ! critical points on it (distance and label); for the inputs below
     real(c_double), allocatable :: d(:)
     integer :: nmark = 0
     real*8, allocatable :: dmark(:)
     character(len=12), allocatable :: lmark(:)
     integer*8 :: gen = 0 ! counts the lines calculated, for the keys of the curves
     integer*8 :: keysys = 0
     real*8 :: keyxa(3) = 0d0
     real*8 :: keyxb(3) = 0d0
     integer :: keynpts = 0
     real*8 :: keytime = -1d0
     real*8 :: keytimecp = -1d0
     integer*8 :: keyref = -1
  end type line_state
  public :: line_state

  !> Per-window state of the editor of a plane map object
  !> (draw_editrep_slice, slicemap_state): the plot of the map, made
  !> from the values of the object (the contour lines and their
  !> values, the texture, and the labels of the atoms and critical
  !> points near the plane, each made again when what it depends on
  !> changed), the options of the labels, and the table of values.
  ! number of places along a contour line where its value can go
  integer, parameter :: plane_ncand = 12
  ! the sections of the plane form (plane_def_form) with a More/Less
  ! toggle, and their number
  integer, parameter :: plane_sec_plane = 1
  integer, parameter :: plane_sec_property = 2
  integer, parameter :: plane_sec_colors = 3
  integer, parameter :: plane_sec_contours = 4
  integer, parameter :: plane_nsec = 4
  ! the other sections of the editor of a plane map object, after
  ! those of the form, and their number in all
  integer, parameter :: slicesec_style = plane_nsec + 1
  integer, parameter :: slicesec_map = plane_nsec + 2
  integer, parameter :: slicesec_values = plane_nsec + 3
  integer, parameter :: slicesec_n = plane_nsec + 3

  ! the sections of the isosurface object editor, in order
  integer, parameter :: isosec_property = 1
  integer, parameter :: isosec_region = 2
  integer, parameter :: isosec_grid = 3
  integer, parameter :: isosec_isos = 4
  integer, parameter :: isosec_cmap = 5

  ! the most sections an object editor (editrep window) draws
  integer, parameter :: editrep_nsec = 5

  type slicemap_state
     ! the labels of the atoms and critical points near the plane
     logical :: showlabels = .true.
     logical :: showcps = .true. ! the critical points too (or only the atoms)
     real(c_float) :: rgblabel(3) = (/1._c_float,1._c_float,1._c_float/) ! their color
     real(c_float) :: lscale = 1._c_float ! their size (relative to the interface font)
     integer :: ltext = 1 ! the text of the atoms (0 = species name, 1 = atomic symbol, 2 = atom name)
     real*8 :: hmax = 0.1d0 ! largest distance to the plane (Å)
     logical :: showdist = .false. ! the labels show the signed distance to the plane too
     ! the region last plotted, to fit the axes again when it changes:
     ! its origin from the origin of the plot, and its two sides
     ! (cell-frame Cartesian bohr)
     real*8 :: region(3,3) = 0d0
     ! the contour lines, in plot coordinates (n,2: u then v; NaN
     ! between lines), and the lines of the object they were made from
     ! (gencont)
     real(c_double), allocatable :: cpos(:,:), cneg(:,:)
     integer :: ncpos = 0, ncneg = 0
     ! their value labels (Values), one per line, longest line first:
     ! the places along the line where it can go (plot coordinates, at
     ! the middle of plane_ncand equal pieces of the line) and the
     ! direction of the line there, its length (plot units), its level,
     ! where it is in cpos (icval(1) = 1) or cneg (2), first row and
     ! number of points, and the index of the level (icval(4))
     logical :: showcval = .false.
     real(c_float) :: vscale = 1._c_float ! their size (relative to the interface font)
     integer :: ncval = 0
     real*8, allocatable :: xcval(:,:,:), tcval(:,:,:), lcval(:), zcval(:)
     integer, allocatable :: icval(:,:)
     integer*8 :: gencont = 0
     ! the texture of the map, the range of its colors, and the colors
     ! of the object it was made from (gentex)
     integer(c_int) :: tex = 0
     real*8 :: tmin = 0d0, tmax = 1d0
     integer*8 :: gentex = 0
     ! the labels: positions in plot coordinates and text
     integer :: nmark = 0
     real*8, allocatable :: xmark(:,:)
     character(len=24), allocatable :: lmark(:)
     logical :: marksmany = .false. ! the region is too large to look for them
     integer*8, allocatable :: keymark(:)
     ! the map as last drawn in the window: size of the plot and
     ! color bar, and limits of the axes (xmin, xmax, ymin, ymax)
     real(c_float) :: szmap(2) = 0._c_float
     real*8 :: lims(4) = (/0d0,1d0,0d0,1d0/)
     ! the exported image: pixels per pixel of the map in the window
     real(c_float) :: imgscale = 4._c_float
  end type slicemap_state
  public :: slicemap_state

  !> Per-window state of the cube window (Tools > Calculate Grid, the
  !> CUBE keyword): the quantity, the wavefunction of a QE field, the
  !> region and the grid on it, and a pending pick of a region point.
  ! the sections of the cube window
  integer, parameter :: cube_sec_property = 1
  integer, parameter :: cube_sec_wfn = 2
  integer, parameter :: cube_sec_region = 3
  integer, parameter :: cube_sec_grid = 4
  integer, parameter :: cube_nsec = 4

  ! the grid of a region is given as the number of points or as their spacing
  integer, parameter :: igrid_npts = 0
  integer, parameter :: igrid_spacing = 1

  type cube_state
     type(sys_ref) :: sys ! system the form is set up for
     type(iw_section) :: sec(cube_nsec) ! the sections: open, showing more
     ! the quantity: a field and its property (nti, as in LINE and
     ! PLANE), or an arithmetic expression
     logical :: isexpr = .false.
     type(field_ref) :: fref
     integer :: nti = 0
     character(len=1024) :: expr = ""
     character(len=1024) :: exprerr = "" ! what is wrong with it (checked as it is typed)
     ! the wavefunction of a QE grid field (cubepsi_*; none = the field
     ! itself): band, k-point, spin, lattice translation, and part
     ! (cubepart_*)
     integer :: ipsi = 0
     integer :: ibnd = 1
     integer :: ik = 1
     integer :: ispin = 1
     integer :: inr(3) = 0
     integer :: ipart = 0
     ! the region (iso_region_* or region_native) and its coordinates
     ! (as in iso_region_to_box)
     integer :: iregion = 0
     real*8 :: rgn_x(3,0:3) = 0d0
     ! the grid on a region: given as the number of points or as
     ! their spacing (Å)
     integer :: igrid = igrid_spacing
     integer :: nn(3) = 40
     real*8 :: spacing = 0.1d0
     ! the measured cost of an expression (s per point; negative =
     ! unknown) and what it was measured for (unallocated = not
     ! tried); a field's cost is kept on the field
     real*8 :: costest = -1d0
     integer*8, allocatable :: costkey(:)
     ! the native grid: the shift of its nodes, and the supercell
     integer :: ishift(3) = 0
     logical :: dosuper = .false.
     integer :: nsuper(3) = 1
     logical :: header = .false. ! write only the header of the file
     ! pending pick in the view: the region row, the mode it was armed in
     logical :: picking = .false.
     integer :: pickrow = 0
     integer :: pickmode = 0
     integer :: pickview = 0
     type(pairpick) :: pick
     ! a field asked for from the tree (Calculate Grid; uid 0 = none):
     ! the window takes it on its own grid, and then opens its file
     ! dialog if reqwrite (Write Grid to File)
     type(field_ref) :: req
     logical :: reqwrite = .false.
     ! the job requested (run_cube): load the grid as a field of the
     ! system (or write it to the file chosen in the dialog), its
     ! system, field (-1 = the expression), and grid (points; origin
     ! and steps, cell-frame Cartesian bohr, for a region)
     logical :: jload = .false.
     integer :: jsys = 0
     integer :: jfield = -1
     integer :: jnn(3) = 0
     real*8 :: jx0(3) = 0d0
     real*8 :: jxd(3,3) = 0d0
  end type cube_state
  public :: cube_state

  !> Per-window state of the STM image window (Tools > Simulated
  !> Experiments > STM Image, the STM keyword): the field, the mode
  !> and the face of the slab, how the image is drawn, the image
  !> itself with the mode and the frame it was calculated for, and
  !> the pending job. The texture, the size and the axes of the plot
  !> are in the smap of the window.
  ! the sections of the STM image window
  integer, parameter :: stm_sec_field = 1
  integer, parameter :: stm_sec_mode = 2
  integer, parameter :: stm_sec_image = 3
  integer, parameter :: stm_sec_line = 4
  integer, parameter :: stm_nsec = 4

  type stm_state
     type(sys_ref) :: sys ! system the form is set up for
     type(iw_section) :: sec(stm_nsec) ! the sections: open, showing more
     type(field_ref) :: fref ! the field (the local density of states)
     ! the mode: constant current (0; the image is the height where
     ! the field takes the value rcur) or constant height (1; the
     ! image is the field on the plane at hei over the surface, bohr)
     integer :: imode = 0
     real*8 :: rcur = 1d-3
     real*8 :: hei = 1d0
     integer :: iface = 0 ! the face of the slab: 0 = upper, 1 = lower
     ! constant current: the heights are measured from the last atom
     ! of the face, or from this coordinate along the vacuum axis
     ! (cryst.)
     logical :: autotop = .true.
     real*8 :: rtop = 0d0
     ! the points along the in-plane axes: the nodes of a grid field
     ! (or 51), or these
     logical :: autonp = .true.
     integer(c_int) :: np(2) = 51
     ! how the image is drawn: the cells along the in-plane axes, the
     ! colormap, and a fixed range of values for the colors
     integer(c_int) :: nx(2) = 1
     integer :: icmap = iw_cmap_hot
     logical :: crange = .false.
     real*8 :: cmin = 0d0, cmax = 1d0
     ! the image (ff, from stm_map), its mode (constant current or
     ! not) and the frame it was calculated for, the points where the
     ! constant-current value was not found (NaN in ff), the range of
     ! the other values, and what the image depends on
     real*8, allocatable :: ff(:,:)
     logical :: iscur = .true.
     type(stm_frame) :: fr
     integer :: nfail = 0
     real*8 :: fmin = 0d0, fmax = 1d0
     integer*8 :: key(15) = 0
     ! what the texture was made from (unallocated: a new image), and
     ! the region last plotted (the corners of the image in plot
     ! coordinates), to fit the axes again when it changes
     integer*8, allocatable :: keytex(:)
     real*8 :: region(2,4) = 0d0
     ! the atoms of the face over the image: whether they are drawn,
     ! how far under the last atom of the face they go (bohr), and
     ! the radius of their circles (times the covalent radius)
     logical :: atoms = .false.
     real*8 :: adepth = 1.5d0 / bohrtoa
     real(c_float) :: ascale = 0.4_c_float
     ! the line scan: whether there is one, its ends (coordinates
     ! along the two in-plane axes, cryst.) and its number of points
     logical :: line = .false.
     real*8 :: lx0(2) = 0d0
     real*8 :: lx1(2) = 1d0
     integer(c_int) :: lnn = 201
     ! the points where the constant-current value of the profile was
     ! not found (NaN in it), what the profile depends on, its curve
     ! against the distance along the line (Å; the values in y are
     ! the profile from stm_line, allocated when there is one), the
     ! range of its values for the plot, and whether the plot fits its
     ! axes to the curve again
     integer :: lnfail = 0
     integer*8 :: lkey(20) = 0
     logical :: liscur = .true. ! the profile is of heights (constant current), not of values of the field
     logical :: lcheap = .true. ! the profile is one that the draw routine can make (it did not need Calculate)
     type(iw_plotcurve) :: lpc(1)
     real*8 :: lyfit(2) = (/0d0,1d0/)
     logical :: lrefit = .true.
     ! the system and the field of the job requested (run_stm)
     integer :: jsys = 0
     integer :: jfield = -1
     ! the file of the picture of the image (Save Image), and whether
     ! the dialog has just chosen it
     character(kind=c_char,len=:), allocatable :: pngfile
     logical :: pngset = .false.
     ! whether the profile was out of date in the last frame (the
     ! note of the last files is removed when it becomes so)
     logical :: lstale0 = .false.
     ! whether the line is being moved with the mouse (its profile
     ! waits for the release of the button)
     logical :: ldrag = .false.
     ! what waited for Calculate in the last frame, for the note at the
     ! top of the window (0 = nothing, 1 = the image, 2 = the profile)
     integer :: inote = 0
     ! whether the axes of the plot are still to be fitted to the
     ! region (the plot was not drawn when the region changed)
     logical :: refit = .false.
  end type stm_state
  public :: stm_state

  !> Per-window state of the sigma-holes window (Tools > Bonding Analysis
  !> > Sigma-Holes, the SIGMAHOLE keyword): the atom that has the
  !> sigma-holes and the atom it is bonded to, the isosurface of the
  !> electron density on which the electrostatic potential is
  !> examined, a pending pick in the view, the display settings of
  !> the surface, and the pending job. The results are sigma-holes
  !> of the system (sighole_entry in systems).
  type sigmahole_state
     type(sys_ref) :: sys ! system the form is set up for
     type(iw_section) :: secatoms ! the atoms section
     type(iw_section) :: secsurf ! the surface section
     type(iw_section) :: secdisp ! the display section
     type(iw_section) :: secres ! the section of the results
     integer :: ix = 0 ! the atom with the sigma-holes (cell atom; 0 = none yet)
     integer :: ib = 0 ! the atom bonded to it, opposite to the sigma-holes (cell atom; 0 = none yet)
     logical :: allbonds = .true. ! instead of it, all the atoms bonded to the atom, if they are several
     real*8 :: isoval = 1d-3 ! electron density of the isosurface (a.u.)
     real*8 :: maxang = 90d0 ! the surface up to this angle from the continuation of the bond (degrees)
     integer(c_int) :: npts(2) = 101 ! points around the bond axis and along the angle from it
     integer :: iunit = 0 ! units of the magnitude in the table (shunit_*)
     ! the surface of the sigma-holes of the atom in the view, colored
     ! by the potential: the settings of its object in the view (a
     ! sigma-hole surface), if it has one, and of the object made for
     ! the atom if it does not
     logical :: showsurf = .true. ! whether a calculation shows the surface (the user's choice, for every atom)
     real*8 :: surfalpha = 0.75d0 ! opacity (1 = opaque)
     integer :: icmap = iw_cmap_rdbu ! colormap (index into iw_cmap_name)
     real*8 :: maprange(2) = 0d0 ! potential at the two ends of the colormap (a.u.)
     logical :: maprange_auto = .true. ! the range is that of the results, symmetric about zero
     logical :: newres = .false. ! a calculation ended: the object of the atom is made or shown, if showsurf
     ! pending pick of the atom in the view
     logical :: picking = .false.
     integer :: pickview = 0
     type(pairpick) :: pick
     ! the system of the job requested (run_sigmahole), and the atoms
     ! bonded it is for (cell atoms)
     integer :: jsys = 0
     integer, allocatable :: jib(:)
  end type sigmahole_state
  public :: sigmahole_state

  ! Grid spacing the crystal voids window starts from (Å)
  real*8, parameter, public :: voids_spacing_def = 0.15d0
  ! range of that window's grid spacing control (Å)
  real*8, parameter, public :: voids_spacing_max = 1d0

  !> Per-window state of the crystal voids window. Each tab keeps the
  !> form it was last run with and the results of that run; the results
  !> are dropped when the window moves to another system (reported by
  !> w%anchor) or the geometry of the current one changes underneath them.
  type voids_state
     type(sys_ref) :: sys ! system the dataset refers to (none = id 0)
     real*8 :: timelast = 0d0 ! geometry-change time of the system when they were calculated
     ! isosurface tab: the form
     real*8 :: iso_isoval = 0.01d0 ! promolecular density isovalue (a.u.)
     real*8 :: iso_spacing = voids_spacing_def ! target spacing of the sampling grid (Å)
     logical :: iso_spacing_auto = .true. ! whether the spacing is default or set by the user
     logical :: iso_show = .true. ! whether a calculation shows the isosurface in the anchor view (the user's choice)
     type(rep_ref) :: isoref ! the object of the anchor view that draws the isosurface (made by this window)
     logical :: iso_new = .false. ! a calculation ended: the object is made or shown, if iso_show
     logical :: iso_f_dirty = .false. ! the density on the grid is newer than the object's copy
     real*8, allocatable :: iso_f(:,:,:) ! the promolecular density on that grid
     integer, allocatable :: iso_lbl(:,:,:) ! the void each point of that grid belongs to (0 = none)
     integer :: iso_hover = 0 ! void whose row the mouse is on (0 = none), rearmed every frame
     real(c_float) :: widthreq = 0._c_float ! window width already asked for, so it is asked once
     type(iw_section) :: iso_secform, iso_secres ! sections of the isosurface tab (form, results)
     type(iw_section) :: pol_secform, pol_secres ! sections of the polyhedra tab (form, results)
     type(iw_section) :: pck_secform, pck_secres ! sections of the packing tab (form, results)
     logical :: iso_lbl_dirty = .false. ! the labels are newer than the isosurface's copy
     real*8 :: iso_secs = -1d0 ! measured cost of one grid point, seconds (< 0 = could not be measured)
     integer :: iso_secs_ncel = -1 ! number of atoms iso_secs was measured for (-1 = not measured yet)
     ! isosurface tab: the results
     logical :: iso_done = .false. ! whether there are results to show
     integer :: iso_nvoid = 0 ! number of disjoint voids
     real*8 :: iso_vtot = 0d0 ! total void volume (bohr^3)
     real*8, allocatable :: iso_vol(:) ! volume of each void (bohr^3)
     real*8, allocatable :: iso_x(:,:) ! deepest point of each void (crystallographic)
     real*8, allocatable :: iso_rho(:) ! promolecular density at that point (a.u.)
     ! polyhedra tab: the form
     logical, allocatable :: pol_isc(:) ! species at the center of the polyhedra (nspc; unallocated = not set yet)
     logical, allocatable :: pol_isv(:) ! species at the vertices of the polyhedra (nspc)
     real*8 :: pol_rmin = 0d0 ! shortest center-vertex distance (Å)
     real*8 :: pol_rmax = 0d0 ! longest center-vertex distance (Å)
     logical :: pol_show = .true. ! show the polyhedra in the anchor view while this tab is open (a preview)
     character(len=:), allocatable :: pol_errmsg ! error from the last polyhedra run (empty = none)
     ! polyhedra tab: the results
     logical :: pol_done = .false. ! whether there are results to show
     integer :: pol_n = 0 ! number of polyhedra
     integer :: pol_nfew = 0 ! centers left out for enclosing no volume (< 4 vertices, or coplanar)
     real*8 :: pol_vtot = 0d0 ! volume of all the polyhedra in the cell (bohr^3)
     integer :: pol_hover = 0 ! row of the table the mouse is on (0 = none), rearmed every frame
     integer, allocatable :: pol_id(:) ! non-equivalent atom at the center
     integer, allocatable :: pol_nv(:) ! number of vertices
     real*8, allocatable :: pol_dmin(:) ! shortest vertex distance (bohr)
     real*8, allocatable :: pol_dmax(:) ! longest vertex distance (bohr)
     real*8, allocatable :: pol_vol(:) ! volume of the polyhedron (bohr^3)
     ! packing tab: the form
     integer :: pck_radii = 0 ! atomic radii (see vdrad_* in windows@voids.f90)
     real*8 :: pck_scale = 1d0 ! factor multiplying those radii
     real*8 :: pck_prec = 1d-2 ! target relative error of the Monte Carlo volume
     real*8 :: pck_secs = -1d0 ! measured cost of one sample point, seconds (< 0 = not measured)
     real*8 :: pck_pin = -1d0 ! fraction of the sample points inside the spheres (< 0 = unknown)
     integer :: pck_secs_ncel = -1 ! number of atoms pck_secs was measured for
     integer :: pck_secs_radii = -1 ! radii pck_secs was measured for
     real*8 :: pck_secs_scale = 0d0 ! radius scale pck_secs was measured for
     logical :: pck_show = .true. ! show the atomic spheres in the anchor view while this tab is open (a preview)
     real*8, allocatable :: pck_rnn2(:) ! half the nearest-neighbor distance of each non-equivalent atom (bohr)
     ! packing tab: the results
     logical :: pck_done = .false. ! whether there are results to show
     real*8 :: pck_vfill = 0d0 ! volume covered by the atomic spheres (bohr^3)
     ! blocking job (run_voids): the calculation and its inputs, taken
     ! from the form when Calculate was pressed
     integer :: pending = 0 ! voidsjob_iso or voidsjob_packing
     integer :: pending_n(3) = 0 ! isosurface: the grid
     real*8, allocatable :: pending_r(:) ! packing: radius per atom (nearest-neighbor radii) or per atomic number from 0
  end type voids_state
  integer, parameter :: voidsjob_iso = 1 ! promolecular density on a grid and its voids
  integer, parameter :: voidsjob_packing = 2 ! volume covered by the atomic spheres
  public :: voids_state

  !> Per-window state of the NCI plot window (Tools > Bonding Analysis >
  !> NCI Plot..., the NCIPLOT keyword): the density, derivatives and
  !> cutoffs (opts; its grid and fragments are filled from the form
  !> when Calculate is pressed), the staged region and grid, the
  !> fragments (selected molecules and fragments picked in the view),
  !> the result of the last calculation and the fields it was loaded
  !> as.
  ! the sections of the NCI plot window
  integer, parameter :: nci_sec_density = 1
  integer, parameter :: nci_sec_region = 2
  integer, parameter :: nci_sec_grid = 3
  integer, parameter :: nci_sec_fragments = 4
  integer, parameter :: nci_sec_plot = 5
  integer, parameter :: nci_sec_domains = 6
  integer, parameter :: nci_sec_output = 7
  integer, parameter :: nci_nsec = 7
  integer, parameter, public :: nci_level_def = 3 ! default grid level of the NCI plot (Fine)

  ! a fragment of the NCI plot made by the user from the atoms selected
  ! in the view, and whether it is used in the plot
  type nci_userfrag
     type(fragment) :: fr ! the fragment
     logical :: sel = .true. ! whether it is a fragment of the plot
  end type nci_userfrag

  ! what the NCI plot window derives from its result and the cutoffs
  ! (nci_refresh), on the heap like the result: the points that pass
  ! the fragment and void criteria, the s vs. signed density scatter
  ! (a sample of the points under the dat-file cutoffs), and the
  ! domains of the isosurface plot (connected regions of the grid
  ! under the RDG isovalue, by decreasing volume)
  type nci_derived
     logical(1), allocatable :: inter(:,:,:)
     real(c_double), allocatable :: scx(:), scy(:) ! signed density and s of each scatter point
     integer, allocatable :: scidx(:) ! index of the grid point of each scatter point (in the flattened grid)
     integer, allocatable :: scl(:) ! domain of each scatter point (0 = none)
     ! the scatter points, sorted in place into color bins: bin i is
     ! scx/scy(scbin(i-1)+1:scbin(i)), bin 0 the points outside the
     ! sign(lambda2)*rho range scb_rng, bins 1..nscbin the others over
     ! the color scale scb_cs
     integer, allocatable :: scbin(:)
     real*8 :: scb_cs(2) = 0d0
     real*8 :: scb_rng(2) = 0d0
     integer :: ndom = 0 ! number of domains
     integer, allocatable :: lbl(:,:,:) ! domain of each grid point (0 = none), until given to the isosurface
     integer, allocatable :: dom_npts(:) ! grid points of each domain
     real*8, allocatable :: dom_vol(:) ! volume of each domain (bohr^3)
     real*8, allocatable :: dom_rmin(:), dom_rmax(:) ! range of the signed density in each domain
     real*8, allocatable :: dom_q(:) ! density integrated over each domain (electrons)
     real*8 :: voltot = 0d0 ! volume of all the domains (bohr^3)
  end type nci_derived

  type nci_state
     type(sys_ref) :: sys ! system the form is set up for
     ! the state of a closed NCI plot window that had a result is left
     ! in the nc of its view (parked; window_end), and the next NCI
     ! plot window of that view takes it over (draw_nci), so it keeps
     ! working on the plot the view shows
     logical :: parked = .false.
     type(iw_section) :: sec(nci_nsec) ! the sections: open, showing more
     ! the density, the derivatives, and the cutoffs; the grid and the
     ! fragments are filled by request_job
     type(nci_options) :: opts
     type(field_ref) :: fref ! the density field (opts%ifield), checked against the system
     ! the region (iso_region_*) and its coordinates (as in iso_region_to_box)
     integer :: iregion = 0
     real*8 :: rgn_x(3,0:3) = 0d0
     ! the grid on the region, staged as in the isosurface editor
     ! (grid_level_form): a coarseness level (0 = native grid of the
     ! density, 1..iso_nlevel = named, custom; Fine by default) and the
     ! custom grid, as the number of points or a resolution
     integer :: ilevel = nci_level_def
     integer :: icustom = 0
     integer :: nptscustom(3) = 2
     real*8 :: ptsangcustom = iso_level_ptsang(nci_level_def)
     ! pending pick of a region point in the view: its row, the region
     ! mode and the view it was armed in
     logical :: picking = .false.
     integer :: pickrow = 0
     integer :: pickmode = 0
     integer :: pickview = 0
     type(pairpick) :: pick
     ! the fragments: the selected molecules of the system (nmol, or
     ! zero with one molecule; unallocated = not set yet) and the
     ! fragments made by the user
     logical, allocatable :: molsel(:)
     type(nci_userfrag), allocatable :: userfr(:)
     ! the results: the grids of the last calculation (on the heap, so
     ! that a copy of the window stack does not copy them; null = no
     ! result) and the fields they were loaded as
     type(nci_result), pointer :: res => null()
     type(nci_derived), pointer :: drv => null() ! the scatter and the domains (null = none)
     integer :: dragline = 0 ! line held in the scatter plot: 1-2 range, 3 isovalue, 4-5 color scale (0 = none)
     type(field_ref) :: fsref ! the reduced density gradient, masked by the cutoffs (nci_rdg_masked)
     type(field_ref) :: frref ! the density times the sign of the second Hessian eigenvalue
     real*8 :: timelast = 0d0 ! geometry-change time of the system when it was calculated
     ! the objects of the scene of the anchor view: the isosurface of
     ! the masked RDG colored by the signed density, and its color bar
     type(rep_ref) :: isoref
     type(rep_ref) :: cbref
     ! the output files (Write Files): complete the molecules in the xyz (MOLMOTIF)
     logical :: molmotif = .false.
     ! the region between the fragments (Show region): the promolecular
     ! grids calculated for it (on the heap like res; null = none; a
     ! Calculate on the same grid and fragments takes them over) and
     ! the grid and fragments they are for, the criterion field shown
     ! as a transient isosurface (nci_frag_region; inside if >= 0), and
     ! what that field was calculated from: the source (1 = res, 2 =
     ! pre), its generation, the fragment criterion parameters, and
     ! the nodes it is rolled by along each axis (region_roll)
     logical :: showregion = .false.
     type(nci_result), pointer :: pre => null()
     type(nci_options) :: prekey
     real*8, allocatable :: region_g(:,:,:)
     integer :: region_src = 0
     integer :: region_gen = -1
     real*8 :: region_par(2) = 0d0
     integer :: region_shift(3) = 0
     integer :: gen = 0 ! generation of the grids, increased by every calculation
     integer :: hoverdom = 0 ! domain under the mouse in the domain table in the last frame (0 = none)
     logical :: fitplot = .false. ! fit the axes of the scatter plot to the points (a new result)
     ! the image of the scatter plot (Save Plot): its file, and whether
     ! the dialog has just set it. The size and the axis limits of
     ! the plot in the window, and the scale of the image, are in the
     ! smap of the window (szmap, lims, imgscale)
     character(kind=c_char,len=:), allocatable :: pngfile
     logical :: pngset = .false.
     real*8 :: datcut(2) = 0d0 ! density and RDG cutoffs of the dat file (CUTOFFS) the result was calculated with
     ! blocking job (run_nci): the system, and whether it writes the
     ! files (root from w%okfile) or calculates only the promolecular
     ! grids of the region (options in prekey) instead of the NCI plot
     integer :: jsys = 0
     logical :: jwrite = .false.
     logical :: jpromol = .false.
  end type nci_state
  public :: nci_state

  ! A block of a help topic: a paragraph, a section heading or a
  ! bullet, parsed from the topic's file (windows@help.f90)
  integer, parameter :: hb_para = 1
  integer, parameter :: hb_heading = 2
  integer, parameter :: hb_bullet = 3
  type help_block
     integer :: kind = 0 ! hb_para, hb_heading, hb_bullet
     character(len=:), allocatable :: text
  end type help_block
  public :: help_block

  ! A help topic: the header of its file (title, manual link,
  ! citations) and its body as blocks
  type help_topic
     logical :: found = .false. ! the file was read
     character(len=:), allocatable :: file ! the file (for the message when it is missing)
     character(len=:), allocatable :: title ! title: (the window title)
     character(len=:), allocatable :: manual ! manual: (page/#anchor of the manual, or empty)
     integer, allocatable :: icite(:) ! cite: (citation ids, citations module)
     type(help_block), allocatable :: block(:) ! the body
  end type help_topic
  public :: help_topic

  ! The help window: the topics (loaded once, kept while the window
  ! is closed) and the selected one
  type help_state
     integer :: itopic = 1 ! the selected topic (index in the topic list)
     logical :: scrolltop = .false. ! scroll the body to the top on the next frame
     type(help_topic), allocatable :: tp(:) ! the parsed topics
     type(iw_section) :: sec_refs ! the References section
  end type help_state
  public :: help_state

  !> State of the cell form (the cell tab of the geometry window and
  !> the cell tools of the builder, cellform_* in windows@geometry.f90): the
  !> cell transformation being prepared, given in one of four ways
  !> (simple repetition, lattice vectors, a sublattice chosen from the
  !> supercell search, or an orientation), the results of the search,
  !> and the vacuum being set.
  type cellform_state
     logical :: refine = .false. ! standard cells: idealize the atomic positions (REFINE)
     integer(c_int) :: mode = cellmode_simple ! how the supercell is given (cellmode_*)
     integer(c_int) :: nrep(3) = 1_c_int ! simple: a/b/c multiples
     integer(c_int) :: intmat(3,3) = reshape((/1,0,0, 0,1,0, 0,0,1/),(/3,3/)) ! matrix: integer part of the lattice vectors (columns)
     integer :: cen(3) = 1 ! matrix: centering vector added to each lattice vector (1 = none)
     real*8 :: origin(3) = 0d0 ! matrix: origin shift
     logical :: inverse = .false. ! matrix: use the inverse of the matrix (INV)
     integer :: crit = cellcrit_reach ! search: criterion (cellcrit_*)
     logical :: mindisp = .false. ! search: fewest phonon displacements first (MINDISP)
     integer(c_int) :: nmax = 16_c_int ! search: maximum supercell size
     ! search results (unallocated = none): every distinct sublattice, the
     ! nc(n) of size n being cand(ic0(n)+1:ic0(n)+nc(n)); ibest(n) is the
     ! one chosen for size n (index in cand, 0 = none)
     integer, allocatable :: nc(:), ic0(:), ibest(:)
     type(nice_cell), allocatable :: cand(:)
     integer :: isel = 0 ! search: selected sublattice (index in cand, 0 = none)
     integer :: nsel = 0 ! search: size of the selected sublattice (0 = none)
     logical :: orient_dir = .false. ! orient: the indices are a direction [uvw] (false = a plane (hkl))
     integer(c_int) :: orient_ivec(3) = (/0_c_int,0_c_int,1_c_int/) ! orient: indices of the plane or direction
     integer :: orient_axis = 3 ! orient: axis of the new cell out of the plane or along the direction (1-3)
     logical :: orient_prim = .false. ! orient: primitive cell (plane: the axis goes to the next plane, not perpendicular)
     ! vacuum: the current values are kept until the axis, the cut or
     ! the geometry change
     integer :: vac_axis = 0 ! vacuum: axis (1-3; 0 = not chosen yet)
     real*8 :: vac_new = 0d0 ! vacuum: requested vacuum (bohr)
     integer :: vac_pos = vacpos_center ! vacuum: position of the slab in the new cell (vacpos_*)
     logical :: vac_ortho = .false. ! vacuum: make the axis perpendicular to the other two
     logical :: vac_keepmol = .false. ! vacuum: keep the molecules whole (on at the start in a molecular crystal)
     integer :: vac_cutmode = vaccut_gap ! vacuum: where the cell is cut (vaccut_*)
     real*8 :: vac_cut = 0d0 ! vacuum: fractional coordinate of the cut along the axis
     integer :: vac_cutatom = 0 ! vacuum: atom of the cut, while it is at an atom and the geometry is the one it was picked in (cell index; 0 = none)
     logical :: vac_cutpicked = .false. ! vacuum: the atom of the cut was picked, and the form has not placed the cut there yet
     real*8 :: vac_cur = 0d0 ! vacuum: current vacuum at the cut (bohr)
     real*8 :: vac_hini = 0d0 ! vacuum: height of the cell over the other two axes at the start (bohr; Reset goes back to it)
     real*8 :: vac_thick = 0d0 ! vacuum: thickness of the slab along the axis (bohr)
     real*8 :: vac_ubot = 0d0 ! vacuum: fractional coordinate of the lowest atom of the slab along the axis
     real*8 :: vac_time = -1d0 ! vacuum: time the current values were calculated (< 0 = not yet)
     real*8 :: vac_m(3,3) = 0d0 ! vacuum: lattice vectors (columns) the current values and the cut refer to
  end type cellform_state
  public :: cellform_state

  !> Per-window state of the k-point grid window (KPOINTS). The table of
  !> rklength ranges is not kept: it is cheap, and calculated every frame.
  type kpoints_state
     real*8 :: rk = 40d0 ! rklength (bohr)
     real*8 :: rkmax = 100d0 ! the table goes up to this rklength (bohr)
     type(iw_section) :: secgrid, secranges ! the sections of the window
  end type kpoints_state
  public :: kpoints_state

  ! the sections of the atomic properties window
  integer, parameter, public :: atprop_sec_recipe = 1 ! the recipe for the files of a program
  integer, parameter, public :: atprop_sec_field = 2 ! the reference field
  integer, parameter, public :: atprop_sec_props = 3 ! the integrable properties
  integer, parameter, public :: atprop_sec_method = 4 ! the integration method and its options
  integer, parameter, public :: atprop_sec_charges = 5 ! the valence electrons of the species
  integer, parameter, public :: atprop_sec_results = 6 ! the table of integrated properties
  integer, parameter, public :: atprop_nsec = 6
  integer, parameter, public :: atprop_nslot = 4 ! the most files a recipe takes

  !> Per-window state of the atomic properties window: the form and
  !> the form that adds a property to the list of integrable properties
  !> of the system. The results of the last calculation and the
  !> charges are kept with the system (sysconf%atprop, systems).
  type atprop_state
     type(sys_ref) :: sys ! system the form is set up for
     type(iw_section) :: sec(atprop_nsec) ! the sections: open, showing more
     integer :: irecipe = 0 ! the recipe, which sets the reference field and the properties (irecipe_*, windows@atprop; 0 = none)
     type(vstring) :: rfile(atprop_nslot) ! the files of the recipe (empty = no file)
     integer :: imethod = 0 ! the method (imethod_*, windows@atprop; the entry of the combo of the window, from zero)
     logical :: nnm = .false. ! look for attractors that are not atoms (non-nuclear maxima)
     real*8 :: ratom = 1d0 ! with nnm, a maximum closer than this to an atom is the atom (bohr)
     character(len=1024) :: discard = "" ! with nnm, the maxima where this expression is not zero are dropped
     real*8 :: hirsh_tol = hirsh_tol_def ! Hirshfeld-I: the iteration ends when no population changes by more than this (electrons)
     integer(c_int) :: hirsh_maxit = hirsh_maxit_def ! Hirshfeld-I: the most iterations
     integer :: hirsh_mlevel = mesh_level_good ! Hirshfeld on a mesh: the level of the mesh (mesh_level_*, meshmod)
     logical :: iso_higher = .true. ! isosurface regions: where the reference field is higher (or lower) than the value
     real*8 :: iso_value = 0d0 ! isosurface regions: the value
     character(len=1024) :: iso_discard = "" ! isosurface regions: the points where this expression is not zero are left out
     integer :: bis_irays = 3 ! bisection: the rays per atom (the entry of the combo of the window, from zero)
     logical :: bis_gauleg = .false. ! bisection: a Gauss-Legendre grid of rays instead
     integer(c_int) :: bis_ntheta = 30 ! bisection: its nodes in the polar angle
     integer(c_int) :: bis_nphi = 30 ! bisection: its nodes in the azimuthal angle (at the equator)
     logical :: bis_selected = .false. ! bisection: only the atoms selected in the view
     ! the form that adds a property: its kind (the entry of the combo
     ! of the window, from zero; the last is an expression), field,
     ! name, the highest l of its multipoles and its expression (and
     ! the error in it)
     integer :: pkind = 0
     type(field_ref) :: pfref
     character(len=10) :: pname = ""
     integer(c_int) :: plmax = 2_c_int
     character(len=mlen) :: pexpr = "" ! (an integrable property keeps mlen characters)
     character(len=1024) :: pexprerr = ""
     integer :: jsys = 0 ! the system of the job requested (run_atprop)
     character(len=10) :: viewprop = "Charge" ! the property shown on the atoms of the view (systems, atprop_names)
     integer :: imp = 1 ! the property whose multipoles the table of the results shows (an entry of the multipoles of the results)
     ! the table of overlap populations of the results: the property
     ! (an entry of the overlaps of the results), the smallest overlap
     ! shown, whether the overlap of an atom with itself is, and the
     ! pairs shown, in the order of the table (sortcid and sortdir
     ! of the window; a cache, made when it is not allocated or is
     ! not for the atomic properties of revision ovrev)
     integer :: iov = 1
     real*8 :: ovmin = 1d-2
     logical :: ovself = .false.
     integer, allocatable :: ovidx(:)
     integer :: ovrev = -1
  end type atprop_state
  public :: atprop_state

  !> A pattern of the powder diffraction window, as it was taken for
  !> a comparison of the compare structures window.
  type compare_pattern
     integer :: id = 0 ! its id in the powder diffraction window
     integer*8 :: uidwin = 0 ! that window (its uid)
     character(len=:), allocatable :: name ! its name
     type(xrpd_peaklist) :: pk ! its list of peaks, with its wavelength
     real*8, allocatable :: x(:), y(:) ! a profile: its angles (degrees, at that wavelength) and its intensities less the background (no points: a list of peaks)
  end type compare_pattern
  public :: compare_pattern

  !> The second crystal of a pair on the first one, for the overlay
  !> of the compare structures window: how the two were matched
  !> (compare_crystal_pair in crystalmod).
  type compare_xmatch
     integer :: key(2) = 0 ! the pair it was made for, as positions in the comparison (0 = none)
     logical :: ok = .false. ! the two crystals were matched
     logical :: cancelled = .false. ! the matching was cancelled (a job of its own: it was slow)
     logical :: mirror = .false. ! the second crystal is on the first as its mirror image
     integer :: nsuper = 0 ! the cells have the same atoms (0), a cell of the first has this many of the second (>0) or the opposite (<0)
     real*8 :: rms = 0d0 ! root mean square of the distances between matched atoms (bohr)
     real*8 :: dmax = 0d0 ! the largest of them (bohr)
     real*8 :: rot(3,3) = 0d0 ! the map that takes the second crystal onto the first and its lattice
     real*8 :: trans(3) = 0d0 ! onto the lattice of the first: x' = rot x + trans (bohr, Cartesian)
     integer, allocatable :: pairs(:,:) ! (1,i): atom of the second crystal that matches atom i of the cell of the first (0 = none); (2:4,i): the lattice vector of its image
     real*8, allocatable :: dev(:) ! distance between the two (bohr)
     character(len=:), allocatable :: msg ! why the crystals were not matched
  end type compare_xmatch
  public :: compare_xmatch

  !> Per-window state of the compare structures window (COMPARE): the
  !> form, the systems of the calculation that is about to run, and
  !> the results of the last one, which do not follow the systems
  !> afterwards.
  type compare_state
     ! the form
     integer(c_int) :: kind = 0 ! the systems that are listed and compared (0=the crystals, 1=the molecules)
     logical :: kindauto = .true. ! the kind is the most numerous one (the user has not chosen it)
     logical, allocatable :: sel(:,:) ! (table,slot): the system is chosen in the Compare (1) or Against (2) table
     integer*8, allocatable :: seluid(:) ! the system each slot had when its row of sel was set
     logical :: selauto = .true. ! the two tables follow the selection of the tree (the user has not changed them)
     integer :: selanchor(2) = 0 ! the slot last clicked in each table (a shift-click selects from it)
     ! the patterns of the powder diffraction window chosen in the
     ! Against table (read from a file: lists of peaks, and profiles
     ! that have been fitted)
     integer, allocatable :: selpat(:) ! the patterns, by their id in that window
     integer*8 :: selpatwin = 0 ! the window they belong to (its uid)
     logical :: unique = .false. ! find the unique structures of the Compare table (the Against table is not used)
     integer(c_int) :: icrys = 0 ! method for crystals, as a position in its combo
     logical :: icrysauto = .true. ! the method for crystals is the default one (the user has not chosen it)
     integer(c_int) :: imol = 0 ! method for molecules, as a position in its combo
     real*8 :: reps(3) = (/0.05d0,0.1d0,0.1d0/) ! unique: the threshold, for differences from 0 to 1, distances (Å), angles (°)
     logical :: noh = .false. ! remove the hydrogens before comparing
     real*8 :: th2(2) = (/xrpd_th2ini_def,xrpd_th2end_def/) ! 2*theta range of the powder patterns (degrees)
     real*8 :: lambda = xrpd_lambda_def ! wavelength of the radiation (Å)
     real*8 :: fpol = xrpd_fpol_def ! polarization of the radiation
     real*8 :: sigma = xrpd_sigma_def ! width of the diffraction peaks (degrees)
     real*8 :: alpha = xrpd_alpha_def ! width of the triangle in gpwdf (degrees)
     real*8 :: rend = 25d0 * bohrtoa ! end of the radial distribution functions (Å)
     real*8 :: rsigma = 0.05d0 * bohrtoa ! width of their peaks (Å)
     integer(c_int) :: amdnorm = 0 ! norm for the AMD vectors (0=infinity, 1=one, 2=two)
     integer(c_int) :: vcsearch = 0 ! variable cell: the search for the cell (0=global quick, 1=global safe, 2=local)
     real*8 :: vcelong = 100d0 * xrpd_max_elong_def_quick ! largest change of its cell lengths (percent)
     real*8 :: vcang = xrpd_max_ang_def_quick ! largest change of its cell angles (degrees)
     type(iw_section) :: secsys, secmethod, secres, secpair ! the sections of the window
     ! blocking job (run_compare): the systems and the method, taken
     ! when Calculate is pressed
     type(sys_ref), allocatable :: pending(:) ! systems to compare: those chosen in either table
     logical, allocatable :: pending_a(:), pending_b(:) ! whether each is in the Compare and in the Against table
     type(compare_pattern), allocatable :: pending_pat(:) ! patterns to compare them with, as they were (not allocated: none)
     logical :: pending_unique = .false. ! find the unique structures among them
     logical :: pending_ismol = .false. ! compare them as molecules
     integer :: pending_method = 0 ! method (icompare_*)
     integer :: pending_kind = 0 ! the job: the comparison or the matching of a pair of molecules (cmpjob_*)
     real*8 :: pending_cost = 0d0 ! the time the built-in model gives for the job (s; 0 = none), to correct it
     ! the plots that can be saved as an image (iplot_* in windows@compare:
     ! the heat map, the plot of the pair section): their size in the last
     ! frame (pixels; with the color bar) and the limits of their axes
     ! (xmin, xmax, ymin, ymax), and the one the file dialog (okfile) is for
     real(c_float) :: plotsize(2,2) = 0._c_float
     real*8 :: plotlims(4,2) = 0d0
     integer :: pngplot = 0
     ! results of the last comparison
     logical :: done = .false. ! there are results
     integer :: op = 0 ! what they are (iop_* in windows@compare: every pair, the pairs with one structure, unique structures)
     integer, allocatable :: irow(:), icol(:) ! structures in the rows (Compare table) and columns (Against) of the matrix
     real*8 :: opeps = 0d0 ! unique structures: the threshold they were found with, as the window shows it
     type(struct_comparison) :: cmp ! the comparison: method used, differences (diff, bohr)
     integer, allocatable :: id(:) ! the system each one came from, or minus the id of its pattern (powder diffraction window)
     type(vstring), allocatable :: name(:) ! and its name at the time
     type(sys_ref), allocatable :: sref(:) ! the systems themselves, to find them in the view (a pattern has none)
     integer, allocatable :: rev(:) ! geometry revision of each system when it was compared (sysconf%rev_geometry)
     type(compare_pattern), allocatable :: pat(:) ! the patterns, which are the first structures, as they were compared (not allocated: none)
     type(crystal), allocatable :: mol(:) ! the molecules as they were compared (rms of the atomic positions only)
     integer :: nmsg = 0 ! number of warnings from the comparison
     type(vstring), allocatable :: msg(:) ! the warnings
     integer :: gen = 0 ! counter of the comparisons made in the window
     ! the differences between more than two structures: a table or a
     ! heat map, a texture with one texel per pair of structures
     integer(c_int) :: resview = 0 ! the matrix: what is shown (iview_* in windows@compare: table or heat map)
     integer(c_int) :: hmtex = 0 ! the texture of the heat map (0 = none)
     integer :: hmgen = 0 ! the comparison (gen) it was made from
     real*8 :: hmmax = 1d0 ! the difference at the top of its color scale, as the window shows it
     integer :: hmfit = 0 ! frames left in which the axes of its plot are set to show all of it
     real(c_float) :: hmarea(2) = 0._c_float ! size of its plot in the last frame (pixels; 0 = not known)
     real*8 :: hmview(4) = 0d0 ! the plot when last set to all of it: center across, limits down, units per pixel
     real(c_float) :: hmclick(2) = -1e30_c_float ! where the mouse button went down on it (far away = nowhere)
     ! the variable-cell comparison: structure 1 is the reference, 2 the
     ! crystal that was deformed and 3 the same crystal in the deformed
     ! cell (cmp compares the three with the powder patterns)
     logical :: isvc = .false. ! the results are those of a variable-cell comparison
     real*8 :: vcdiff = 0d0 ! the difference found by the search
     real*8 :: vccell(6,2) = 0d0 ! cell lengths (bohr) and angles (degrees): original, deformed
     real*8 :: vclim(2) = 0d0 ! limits of the search: relative change of the lengths, change of the angles (degrees)
     type(crystalseed) :: vcseed ! the crystal in the deformed cell, with all its atoms
     type(sys_ref) :: vcsref ! the last system made from it (Create System), for its diffraction pattern
     ! the unique and repeated structures found by the comparison
     ! (cmp%irepeat), as COMPARE REDUCE (a cache: made again if grporder
     ! is not allocated, or for another comparison)
     integer :: grpgen = 0 ! the comparison (gen) the groups were made from
     integer :: nunique = 0 ! number of unique structures
     integer, allocatable :: nrepeat(:) ! number of repeats of each structure
     integer, allocatable :: grporder(:) ! the structures, each unique one followed by its repeats
     ! the differences from one structure (one against several), sorted (a
     ! cache: made again for another comparison)
     integer :: iref = 1 ! the reference, as a position in the comparison
     integer :: refgen = 0 ! the comparison (gen) the order was made for
     logical :: reftop = .false. ! scroll the table to the top (a new comparison)
     integer, allocatable :: reforder(:) ! the structures, from the closest to the reference to the farthest
     ! the pair of structures in the Pair section
     integer :: pair(2) = 0 ! the two structures, as positions in the comparison (0 = none chosen)
     integer :: pairkey(2) = 0 ! the pair the curves or the fit of the molecules were made for
     logical :: pairfit = .false. ! set the axes of the plot to show the curves
     logical :: pairscroll = .false. ! bring the row of the pair into view in the table
     type(iw_plotcurve), allocatable :: pc(:) ! their curves (a cache: made again if not allocated)
     ! the pair of molecules, for the rms of the atomic positions: the
     ! second is moved onto the first (a cache: made again if moldev is
     ! not allocated)
     logical :: overlay = .true. ! draw the second molecule (or crystal) on the first one in the view
     logical :: keepguest = .false. ! the overlay becomes an object of the view at the end of the frame
     logical :: movenew = .false. ! the new system is the second molecule moved onto the first
     logical :: molok = .false. ! the atoms of the two molecules were matched
     logical :: molcancel = .false. ! the matching was cancelled (a job of its own: it was slow)
     integer, allocatable :: molperm(:) ! atom of the second molecule that matches each atom of the first
     real*8, allocatable :: molx(:,:) ! atoms of the second molecule, moved onto the first (bohr)
     real*8, allocatable :: moldev(:) ! distance from each atom of the first to its match (bohr)
     real*8 :: molrot(3,3) = 0d0 ! rotation and translation that move the second molecule onto the
     real*8 :: moltrans(3) = 0d0 ! first: x' = molrot x + moltrans (bohr, coordinates of the molecules)
     ! the pair of crystals: the second is drawn on the first (overlay),
     ! in the lattice of the first (a cache: made again for another pair)
     type(compare_xmatch) :: xm ! how the two were matched
     integer(c_int) :: pairview = 0 ! what the pair section shows for them (0 = the plot, 1 = the matched atoms)
  end type compare_state
  public :: compare_state

  ! the kinds of pattern of the powder diffraction window: calculated
  ! from a system, a profile read from a file (angle and intensity),
  ! and a list of peaks read from a file
  integer, parameter, public :: pwkind_calc = 0
  integer, parameter, public :: pwkind_xy = 1
  integer, parameter, public :: pwkind_peaks = 2

  !> The background of a profile of the powder diffraction window
  !> (the BACKGROUND of the XRPD keyword): how it is calculated and
  !> drawn and, once it has been calculated, the background.
  type powder_background
     integer(c_int) :: nknot = 20 ! number of knots of its spline
     logical :: counts = .true. ! the intensities are counts, if positive: the deviation of a point is their square root
     real*8 :: noise = 0d0 ! not counts: the deviation of all the points (0 = estimated from the profile)
     character(len=:), allocatable :: reffile ! the file with the profile of a reference (amorphous phase); empty: none
     logical :: fitscale = .true. ! the scale factor of the reference is fitted
     real*8 :: scale = 1d0 ! the scale factor of the reference: given, or the one fitted
     logical :: drawbg = .true. ! draw the background
     logical :: drawsub = .false. ! draw the profile minus the background
     ! the result
     real*8, allocatable :: y(:) ! the background at the points of the profile (not allocated: not calculated)
     real*8 :: sigma = 0d0 ! the deviation used (negative: the square root of the intensities)
  end type powder_background
  public :: powder_background

  !> The fit of a profile of the powder diffraction window (the FIT
  !> and REFIT of the XRPD keyword): how it is made and drawn and,
  !> once it has been made, the fitted profile. Its peaks are the
  !> list of peaks of the pattern (pk0).
  type powder_fit
     logical :: autothr = .true. ! the threshold for the detection of the peaks is the median of the intensities
     real*8 :: thr = 0d0 ! not automatic: a maximum above this intensity is a peak
     integer(c_int) :: nadj = 2 ! points on either side of a maximum that have to be lower than it
     real*8 :: fwhmmax = 0.6d0 ! maximum width of a peak (degrees at the reference wavelength)
     logical :: dropbroad = .false. ! the peaks with the maximum width are left out of the list
     logical :: draw = .true. ! draw the fitted profile
     ! the result
     real*8, allocatable :: y(:) ! the fitted profile at the first points of the profile, those used in the fit (not allocated: no fit)
     real*8 :: rms = 0d0 ! the root mean square of the fit
     integer :: nbroad = 0 ! number of peaks with the maximum width
     real*8 :: fbroad = 0d0 ! fraction of the area in them
  end type powder_fit
  public :: powder_fit

  !> A pattern of the powder diffraction window: the system it is
  !> calculated from or the data read from its file, how it is drawn,
  !> and its reflections.
  type powder_pattern
     integer :: id = 0 ! its number in the window (for the names of its widgets and its color)
     integer :: kind = pwkind_calc ! where it comes from (pwkind_*)
     type(sys_ref) :: sref ! calculated: the system the pattern is calculated from
     character(len=:), allocatable :: name ! the name of the system when the curves were made, or of the file
     ! a pattern from a file: the data as read, at the wavelength it
     ! was measured with
     character(len=:), allocatable :: file ! the file
     real*8, allocatable :: x0(:), y0(:) ! profile: angles (degrees) and intensities
     type(powder_background) :: bg ! profile: its background
     type(powder_fit) :: fit ! profile: its fit
     type(xrpd_peaklist) :: pk0 ! list of peaks, or the peaks fitted to a profile
     logical :: show = .true. ! draw it in the plot
     real(c_float) :: rgb(3) = 1._c_float ! color of its curve
     real*8 :: sigma = xrpd_sigma_def ! width of its peaks (degrees)
     logical :: profile = .true. ! draw the profile (a peak at each reflection)
     logical :: sticks = .false. ! draw a stick at each reflection
     real*8 :: scale = 1d0 ! factor on its intensities (the highest point of the pattern is 100)
     real*8 :: offset = 0d0 ! added to its intensities
     ! its radiation and its 2*theta range (a new pattern starts from
     ! the global options of the window)
     real*8 :: lambda0 = xrpd_lambda_def ! the wavelength (Å; that it was measured with, for a pattern from a file)
     real*8 :: fpol0 = xrpd_fpol_def ! the polarization (calculated patterns only)
     real*8 :: th20(2) = (/5d0,90d0/) ! the 2*theta range (degrees)
     ! the reflections: made again when the system or the radiation
     ! change, or when they do not cover the 2*theta range. Those of
     ! a list of peaks are the peaks; a profile has, once it has
     ! been fitted, its peaks
     logical :: done = .false. ! they have been calculated
     logical :: cancelled = .false. ! the calculation was cancelled: there are none
     real*8 :: tgeom = -1d0 ! the geometry of the system they are for (timelastchange_geometry)
     real*8 :: lambda = 0d0 ! the wavelength they are for (Å; for a pattern from a file, its lambda0)
     real*8 :: fpol = 0d0 ! the polarization they are for
     real*8 :: th2(2) = 0d0 ! the 2*theta range they cover (degrees)
     real*8, allocatable :: th2p(:) ! their angles (degrees)
     real*8, allocatable :: ip(:) ! their intensities
     real*8, allocatable :: hp(:) ! the height of the peak of each, before the pattern is scaled
     integer, allocatable :: hvecp(:,:) ! their indices (one of those at each angle; calculated patterns only)
     character(len=:), allocatable :: errmsg ! why they could not be calculated
     ! how it is in the curves of the plot (make_curves): a reflection
     ! of height hp goes from ybase to ybase + yfac * hp
     real*8 :: ybase = 0d0 ! its baseline
     real*8 :: yfac = 0d0 ! height of a reflection to height in the plot (zero: not in the plot)
  end type powder_pattern
  public :: powder_pattern

  !> The pattern of a system that the compare structures window asked
  !> the powder diffraction window for (powder_show_system), to see
  !> it with the reference it was compared with. It is added once the
  !> system is loaded.
  type powder_request
     type(sys_ref) :: sref ! the system (none: nothing asked)
     type(sys_ref) :: ref ! the reference, if it is a system: its pattern is added too
     integer :: idpat = 0 ! the reference, if it is a pattern of this window: its id (0: it is not)
     ! the radiation and the 2*theta range of the comparison, for the
     ! pattern if its reference is not in the window, and for the
     ! pattern of a reference that is added
     real*8 :: lambda = xrpd_lambda_def ! wavelength (Å)
     real*8 :: fpol = xrpd_fpol_def ! polarization
     real*8 :: th2(2) = (/5d0,90d0/) ! 2*theta range (degrees)
  end type powder_request
  public :: powder_request

  !> A reflection of a pattern of the powder diffraction window, for
  !> the link between the table of reflections and the plot.
  type powder_reflection
     integer :: id = 0 ! its pattern (id; 0: no reflection)
     integer :: k = 0 ! its place in the reflections of the pattern
     real*8 :: th2 = 0d0 ! its angle (degrees): if the pattern has another there, it is gone
  end type powder_reflection
  public :: powder_reflection

  !> The powder diffraction window (the POWDER keyword): the patterns
  !> (calculated from systems or read from files), each with its
  !> radiation, and the plot.
  type powder_state
     logical :: init = .false. ! the first patterns have been taken from the tree
     ! the global options: a change applies to all the patterns (the
     ! wavelength, to the calculated ones only), and a new pattern
     ! starts from them
     real*8 :: th2(2) = (/5d0,90d0/) ! 2*theta range (degrees; as the POWDER keyword)
     real*8 :: lambda = xrpd_lambda_def ! wavelength (Å)
     real*8 :: fpol = xrpd_fpol_def ! polarization
     real*8 :: sigma = xrpd_sigma_def ! width of the peaks (degrees)
     real*8 :: scale = 1d0 ! factor on the intensities
     logical :: profile = .true. ! draw the profiles
     logical :: sticks = .false. ! draw sticks at the reflections
     integer(c_int) :: npts = 10001 ! number of points of each pattern
     logical :: soft = .true. ! the patterns have the tails of the peaks outside the range
     logical :: stack = .true. ! each pattern is drawn above the one before
     integer :: npat = 0 ! number of patterns
     type(powder_pattern), allocatable :: pat(:) ! the patterns, in the order of the table
     integer :: nextid = 0 ! the last id given to a pattern
     integer :: isel = 0 ! the pattern selected in the table (0 = none)
     type(iw_section) :: secpat ! the patterns
     type(iw_section) :: secbg ! the background of the selected pattern
     type(iw_section) :: secfit ! the fit of the selected pattern
     type(iw_section) :: secplot ! the plot
     type(iw_section) :: secrefl = iw_section(open=.false.) ! the reflections of the selected pattern
     ! the link between the table of reflections and the plot
     type(powder_reflection) :: rsel ! the reflection chosen with a click, in the plot or in the table
     type(powder_reflection) :: rhov ! the reflection under the mouse in the last frame, in the plot or in the table
     type(powder_reflection) :: rpress ! the reflection the mouse button went down on in the plot
     integer :: rscroll = 0 ! bring the chosen reflection into view in the table, for this many frames (two: a table does not scroll in the frame it appears)
     integer :: dlgid = 0 ! the pattern (id) that the file dialog (reference of a background, peaks of a refit, data file) is for (0: a data file for no pattern)
     integer :: dlgsave = 0 ! what the data file that the file dialog asks for gets (pwsave_* in the powder submodule)
     logical :: askfile = .false. ! the compare structures window asked for patterns from files: open the file dialog for them
     type(powder_request) :: ask ! the compare structures window asked for the pattern of a system
     integer :: job = 0 ! what the blocking job does (pwjob_* in the powder submodule; 0: the reflections)
     integer :: jobid = 0 ! the pattern (id) that the job is for
     character(len=:), allocatable :: jobfile ! a fit: the file with the peaks it starts from (empty: the peaks are detected)
     logical :: newmsg = .false. ! the blocking job left a message: bring it into view
     ! the plot
     type(iw_plotcurve), allocatable :: pc(:) ! its curves (a cache: made again if not allocated)
     logical :: refit = .true. ! set its axes to show all the curves
     ! (its size in the last frame is w%smap%szmap, for the image)
     real*8 :: plotlims(4) = 0d0 ! the limits of its axes (xmin, xmax, ymin, ymax), for the image
  end type powder_state
  public :: powder_state

  !> The neighbour list of the atomic environments window
  !> (environ_state), calculated again when what it was made from
  !> (key*) changes (the centre: its cell atom, 0 for a point, which
  !> has its coordinates in the form in key*x): the neighbours (nat)
  !> of the centre in the main cell (their lattice vectors do not
  !> include the image's), sorted
  !> by distance and, within a shell, by non-equivalent atom: cell
  !> atom, lattice vector, shell, distance (bohr), ECoN weight, and
  !> whether it is coordinated to the centre (in the coordination
  !> set). The groups (ngroup) are the runs of neighbours in the same
  !> shell and non-equivalent atom: group i is igroup(i) to
  !> igroup(i+1)-1. Each shell has the closest ideal shapes to its
  !> coordinated neighbours in the list (none if it has no shape or
  !> no such neighbours). Also cached, each with its own key: the
  !> ECoN of the centre (per species, 0 = all; the mean weighted
  !> distance of all species, bohr, zero if there is none; and the
  !> neighbours with a weight of at least econ_wmin: cell atom,
  !> lattice vector); the coordination set of the centre by the rule
  !> of the form (ncoord atoms: cell atom, lattice vector); the
  !> radial distributions, around the centre or the mean around the
  !> atoms of the structure (rmode, as environ_state%rdfmode), one
  !> curve per species of the neighbours or per ordered pair of
  !> species: the neighbours up to rsearch, at least rmax plus four
  !> widths, whose gaussians reach into the plot (those of the centre:
  !> cell atom, lattice vector, distance in Å; and for each curve
  !> their number in bins of the distance of width rdh, in Å:
  !> rhist(bin,curve)); the weight of each curve in the total, rwtot;
  !> the grid of distances rr (Å), and on it the broadened neighbour counts rg
  !> (1/Å) and the running coordination numbers rcn, (point,0:curve),
  !> with the total in curve 0, and whether each curve has no
  !> neighbours in the plot, rempty; rrefit = fit the axes of the plot
  !> to them. mdstale: the values
  !> were kept through a dynamics run (calculate them again when it
  !> ends). The list is not among the caches released when the window
  !> stack grows (window_drop_caches): nothing can calculate it again
  !> during a dynamics run, and the plot would lose its zoom.
  type environ_list
     integer :: nat = 0
     integer, allocatable :: eid(:)
     integer, allocatable :: lvec(:,:)
     integer, allocatable :: ishell(:)
     real*8, allocatable :: dist(:)
     real*8, allocatable :: wecon(:)
     logical, allocatable :: iscoord(:)
     integer :: ngroup = 0
     integer, allocatable :: igroup(:)
     integer, allocatable :: cshape(:,:) ! closest ideal shapes (2,shell), coordination_shape
     real*8, allocatable :: cshdev(:,:) ! their angle deviations (2,shell), degrees
     integer*8 :: keysys = 0
     integer :: keyiat = 0
     real*8 :: keyx(3) = 0d0
     integer :: keymode = -1
     integer :: keyshell = 0
     integer :: keyspc = -1
     real*8 :: keydist = -1d0
     real*8 :: keytime = -1d0
     real*8, allocatable :: econ(:)
     real*8 :: dav = 0d0
     integer, allocatable :: ecid(:)
     integer, allocatable :: eclvec(:,:)
     integer*8 :: ndkeysys = 0
     integer :: ndkeyiat = 0
     real*8 :: ndkeyx(3) = 0d0
     real*8 :: ndkeytime = -1d0
     integer :: ncoord = 0
     integer, allocatable :: cid(:)
     integer, allocatable :: clvec(:,:)
     integer*8 :: ckeysys = 0
     integer :: ckeyiat = 0
     real*8 :: ckeyx(3) = 0d0
     integer :: ckeyrule = -1
     real*8 :: ckeytime = -1d0
     real*8 :: ckeybf = -1d0
     real*8, allocatable :: ckeyrcov(:)
     integer :: nrdf = 0
     integer, allocatable :: rid(:)
     integer, allocatable :: rlvec(:,:)
     real*8, allocatable :: rdist(:)
     real*8 :: rmax = 0d0
     real*8 :: rsearch = -1d0
     integer :: rmode = -1
     real*8 :: rdh = 0d0
     real*8, allocatable :: rhist(:,:)
     real*8, allocatable :: rwtot(:)
     real(c_double), allocatable :: rr(:)
     real(c_double), allocatable :: rg(:,:)
     real(c_double), allocatable :: rcn(:,:)
     logical, allocatable :: rempty(:)
     logical :: rrefit = .false.
     real*8 :: rkeysigma = -1d0
     logical :: mdstale = .false.
  end type environ_list
  public :: environ_list

  !> Per-window state of the atomic environments window (Tools >
  !> Structure Analysis > Atomic Environments; ENVIRON, ECON and COORD
  !> for one atom or point): the centre (a cell atom and the lattice
  !> vector of the image, or a point), the form, a pending pick in the
  !> view, and the list of neighbours.
  type environ_state
     type(sys_ref) :: sys ! system the form is set up for
     integer :: cmode = 0 ! the centre is: 0 = an atom (idx), 1 = a point (xpt)
     integer :: idx(4) = 0 ! the centre atom: cell atom and lattice vector of the image (0 = none yet)
     real*8 :: xpt(3) = 0d0 ! the centre point: crystallographic coordinates (a molecule: Cartesian, Å)
     integer :: upmode = 0 ! the neighbours: 0 = up to a distance, 1 = up to a number of shells
     real*8 :: updist = 5d0 ! up to this distance (Å)
     integer(c_int) :: upshell = 3 ! up to this number of shells
     integer :: ispc = 0 ! only the neighbours of this species (0 = all)
     integer :: rows = 0 ! a row of the table: 0 = a neighbour, 1 = a group (shell and atom)
     integer :: cnrule = 0 ! coordinated: 0 = bonded, 1 = covalent radii, 2 = ECoN weight
     real*8 :: rdfsigma = 0.05d0 ! width of the gaussians of the radial distribution (Å)
     integer :: rdfmode = 0 ! the radial distribution is around: 0 = the centre, 1 = all atoms (mean)
     logical :: rdfcn = .false. ! plot the running coordination numbers
     logical, allocatable :: rdfshow(:) ! the curves plotted (0 = the total; none yet if unallocated)
     type(iw_section) :: secneigh ! the neighbors section
     real(c_float) :: widthreq = 0._c_float ! window width already asked for, so it is asked once
     ! pending pick in the view
     logical :: picking = .false.
     integer :: pickview = 0
     type(pairpick) :: pick
     type(environ_list) :: ls ! the neighbours
  end type environ_state
  public :: environ_state

  !> Per-window state of the metal melting demonstration window.
  type melting_state
     ! the form
     integer(c_int) :: imetal = 0 ! metal (index into the table in windows@melting.f90, from 0)
     integer(c_int) :: igeom = 0 ! geometry (mtgeom_* in windows@melting.f90)
     integer(c_int) :: nx = 5 ! slab: conventional cells along x
     integer(c_int) :: ny = 5 ! slab: conventional cells along y
     integer(c_int) :: nlayer = 8 ! slab: number of atomic layers
     integer(c_int) :: nshell = 3 ! nanoparticle: number of shells around the central atom
     integer(c_int) :: nshellp = 3 ! two particles: number of shells around each central atom
     integer(c_int) :: itempunit = 1 ! temperature units shown (0 = kelvin, 1 = Celsius, 2 = Fahrenheit)
     ! the run (on the system this window built, isys)
     logical :: started = .false. ! whether the run has been auto-started for the system
     logical :: needalign = .false. ! align the camera to a side view once the scene is built
     integer :: imet = 1 ! metal of the system, as built (index into the table, from 1)
     integer :: igeom_built = 0 ! geometry of the system, as built (mtgeom_*)
     logical, allocatable :: frozen(:) ! the substrate atoms of the slab, from the initial geometry
     logical :: dirty = .true. ! the atom colors must be recomputed although the run is paused
     real*8 :: molten = 0d0 ! molten fraction of the free atoms, last computed
     real(c_float), allocatable :: rgba(:,:) ! atom colors, last computed (4,nat)
  end type melting_state
  public :: melting_state

  ! tools of the object editing mode (window%annot%itool), the same for
  ! all object types: no tool (the view is not in vm_objedit), select and
  ! edit the items of the objects, remove the clicked items, or draw a
  ! new item of a kind of an object type (tool objtool_kind0 + kind; for
  ! a 2D drawing, the kinds are planarkind_*)
  integer, parameter, public :: objtool_none = 0
  integer, parameter, public :: objtool_select = 1
  integer, parameter, public :: objtool_remove = 2
  integer, parameter, public :: objtool_kind0 = objtool_remove ! the last tool that draws nothing

  ! the object types edited with the mouse in the view, in the order of
  ! their groups in the annotation row. The atoms group holds the atom
  ! tools, which edit the styles of the atoms in the scene (atomtool_*)
  integer, parameter, public :: nannot = 6
  integer, parameter, public :: annot_types(nannot) = (/reptype_atoms,reptype_planar,&
     reptype_shapes,reptype_text,reptype_measure,reptype_axes/)
  ! whether the tools of each group work on objects of its type (which
  ! the select and remove tools and the edit button reach too); the atom
  ! tools edit the styles of the scene instead
  logical, parameter, public :: annot_isobj(nannot) = (/.false.,.true.,.true.,.true.,.true.,.true./)
  ! the caption of each group in the annotation row
  character(len=7), parameter, public :: annot_caption(nannot) = (/"Atoms  ","2D     ","3D     ",&
     "Text   ","Measure","Axes   "/)

  ! the atom tools (tool objtool_kind0 + atomtool_*)
  integer, parameter, public :: atomtool_paint = 1 ! paint the atoms with the paint color
  integer, parameter, public :: atomtool_enlarge = 2 ! make the atoms larger
  integer, parameter, public :: atomtool_shrink = 3 ! make the atoms smaller
  integer, parameter, public :: atomtool_hide = 4 ! hide the atoms (scene Display)
  integer, parameter, public :: atomtool_poly = 5 ! toggle the polyhedra centered on the atoms
  integer, parameter, public :: atomtool_label = 6 ! show or hide the labels of the atoms
  integer, parameter, public :: atomtool_shift = 7 ! draw the atoms a lattice vector away (crystals)
  integer, parameter, public :: atomtool_NUM = 7

  ! what the draw bind is doing in the object editing mode (vm_objedit)
  ! object editing in the view: pick radius of the handles and items, and
  ! the click/drag threshold (screen pixels)
  real*8, parameter, public :: objedit_hit_px = 6d0
  real*8, parameter, public :: objedit_drag_px = 3d0

  integer, parameter, public :: objop_none = 0
  integer, parameter, public :: objop_drag = 1 ! drawing an item by press-drag-release (e.g. an ellipse or an arrow)
  integer, parameter, public :: objop_clicks = 2 ! drawing an item one click per point (e.g. a polygon)
  integer, parameter, public :: objop_free = 3 ! drawing a freehand line (dragging)
  integer, parameter, public :: objop_handle = 4 ! dragging a handle of the selected item
  integer, parameter, public :: objop_move = 5 ! dragging the selected item

  !> 2D drawing part of the object editing state: the shape being drawn
  !> or dragged.
  type planar_edit_state
     type(planar_shape) :: sh0 ! the dragged shape as it was at the press
     type(planar_shape) :: sh ! the shape being drawn or dragged
  end type planar_edit_state
  public :: planar_edit_state

  !> 3D shapes part of the object editing state: the shape being drawn or
  !> dragged, and the depth the mouse works at.
  type shapes_edit_state
     type(rep_shape) :: sh0 ! the dragged shape as it was at the press
     type(rep_shape) :: sh ! the shape being drawn or dragged
     real(c_float) :: zdep = 0._c_float ! texture depth of the plane the drag moves on
     real*8 :: xg(3) = 0d0 ! the grabbed point at the press (absolute frame, bohr)
  end type shapes_edit_state
  public :: shapes_edit_state

  !> State of a drag of a text item in the view (vm_objedit)
  type text_edit_state
     type(text_item) :: t0 ! the dragged item as it was at the press
     type(text_item) :: t ! the item as the drag leaves it
     real(c_float) :: zdep = 0._c_float ! texture depth of the anchor at the press
     real*8 :: xg(3) = 0d0 ! the anchor at the press (absolute frame, bohr; 3D placements)
     real*8 :: shift(2) = 0d0 ! how far the drag moved the text on the screen (NDC)
  end type text_edit_state
  public :: text_edit_state

  !> State of a drag of a measurement in the view (vm_objedit): its
  !> label (objop_move) or one of its atoms (objop_handle, the slot in
  !> objedit_state%ih)
  type measure_edit_state
     type(measurement_item) :: it ! the measurement as the drag leaves it
     real(c_float) :: zdep = 0._c_float ! texture depth of the plane the label moves on
  end type measure_edit_state
  public :: measure_edit_state

  !> State of a drag of the axes in the view (vm_objedit): the axes
  !> (objop_move), an arrow tip (objop_handle, ih = 1-3) or a label
  !> (objop_handle, ih = 4-6)
  type axes_edit_state
     type(rep_axes) :: ax ! the axes as the drag leaves them
     real(c_float) :: zdep = 0._c_float ! texture depth of the dragged point at the press (in the scene)
  end type axes_edit_state
  public :: axes_edit_state

  !> Input of the object editing view mode (vm_objedit) in one frame,
  !> read by objedit_events for the handler of the object type.
  type objedit_input
     integer :: itool = 0 ! the tool of the view, w%annot%itool (objtool_*, or objtool_kind0 + a kind of the object)
     logical :: hover = .false. ! the mouse is over the view
     real*8 :: xm(2) = 0d0 ! mouse position (NDC of the render buffer)
     real(c_float) :: tex(2) = 0._c_float ! mouse position (texture pixels)
     real*8 :: pxs = 0d0 ! NDC size of a screen pixel
     logical :: constrain = .false. ! the constrain bind is held
     logical :: nosnap = .false. ! the no-snap bind is held (3D objects: no snapping to atoms)
     logical :: press = .false. ! the draw bind was pressed over the view
     logical :: down = .false. ! the draw bind is held
     logical :: dbl = .false. ! that press was a double click
     logical :: exitev = .false. ! the exit bind fired (a click, if it is a mouse button)
  end type objedit_input
  public :: objedit_input

  !> Per-view state of the object editing mode (vm_objedit): what the
  !> mouse is doing, and the item being drawn or dragged, shown as a
  !> preview over the view; it goes to the object when the operation ends.
  !> The item itself is in the component of its object type.
  type objedit_state
     integer :: op = objop_none ! what the draw bind is doing (objop_*)
     integer :: iitem = 0 ! item being dragged (objop_handle/move)
     integer :: ih = 0 ! handle being dragged (objop_handle)
     real*8 :: x0(2) = 0d0 ! position of the press (NDC of the render buffer)
     logical :: rpress = .false. ! a right click may be in progress (pressed over the view)
     logical :: rmoved = .false. ! the mouse moved past the click/drag threshold since that press
     real*8 :: xr0(2) = 0d0 ! position of that right press (NDC of the render buffer)
     logical :: cpress = .false. ! a click of a click-only tool (objtool_isclick) may be in progress
     real*8 :: xc0(2) = 0d0 ! position of that press (NDC of the render buffer)
     logical :: cempty = .false. ! the last press of the select/remove tools grabbed nothing
     logical :: moved = .false. ! the mouse moved past the click/drag threshold since the press
     type(planar_edit_state) :: planar ! 2D drawing: the shape
     type(shapes_edit_state) :: shapes ! 3D shapes: the shape
     type(text_edit_state) :: text ! text: the item
     type(measure_edit_state) :: measure ! measurements: the item
     type(axes_edit_state) :: axes ! axes
  end type objedit_state
  public :: objedit_state

  !> Per-view state of the annotation row (the tools that draw and edit
  !> the items of the objects in annot_types with the mouse) and of the
  !> object editing mode (vm_objedit), which the view owns whether the
  !> tool was armed in the row or in the toolbar of an object editor.
  type annot_state
     logical :: shown = .false. ! the row is shown under the toolbar of the view
     integer :: itool = objtool_none ! the armed tool (objtool_*, or objtool_kind0 + a kind of itype)
     integer :: itype = 0 ! object type of the armed tool (0 = select and remove, from the row)
     type(rep_ref) :: rref ! the object the tool works on (none yet: id = 0)
     logical :: newrep = .false. ! the first item drawn goes to a new object (Draw menu)
     integer :: face(nannot) = objtool_kind0 + 1 ! the tool on the button of each group (the last armed)
     real(c_float) :: paint_rgb(3) = (/1._c_float,0.55_c_float,0._c_float/) ! color of the paint atom tool
     integer(c_int) :: shift_lvec(3) = (/1,0,0/) ! lattice vector of the shift atom tool
     integer :: atype = 0 ! the atom tools act on whole groups of this type (atlisttype_species/nneq/nmol; 0 = the atoms alone)
  end type annot_state
  public :: annot_state

  !> Per-window state of the save-multiple window
  type savemult_state
     character(len=:), allocatable :: lastsig
     character(len=mlen), allocatable :: names(:) ! target file names
     integer, allocatable :: nameidx(:) ! the system each one comes from
     logical, allocatable :: nameexists(:) ! whether it is on disk already
     integer :: nnames = 0 ! number of files that will be written
     type(iw_section) :: secfiles, secopt, seclist ! the sections of the window (files, options, list)
     integer :: nloading = 0 ! systems in the list still being loaded
     integer :: nhidden = 0 ! systems held back by a collapsed group
     integer :: nexist = 0 ! how many of the files exist already
     integer :: ndup = 0 ! how many of the names are repeated
     type(sys_ref), allocatable :: ovrsys(:) ! systems with a hand-typed name
     character(len=mlen), allocatable :: ovrname(:) ! that name, as a root
     integer :: novr = 0 ! how many of them there are
     type(sys_ref) :: editsys ! system whose name is being edited (none = id 0)
     character(len=:), allocatable :: editbuf ! the name being edited
     logical :: editfocus = .false. ! the edit box still needs the focus
  end type savemult_state
  public :: savemult_state

  !> Per-window state of the load-field window
  type loadfield_state
     type(sys_ref) :: sys_last ! system the per-system widgets were last initialized for
     ! from a file
     character(len=:,kind=c_char), allocatable :: file1 ! first (main) file
     integer :: file1_format = 0
     character(len=:,kind=c_char), allocatable :: file2 ! first auxiliary file
     logical :: file2_set = .false.
     character(len=:,kind=c_char), allocatable :: file3 ! second auxiliary file
     logical :: file3_set = .false.
     ! from an expression
     character(len=:,kind=c_char), allocatable :: expr ! the expression
     integer(c_int) :: exprdom = 0_c_int ! 0=automatic, 1=ghost, 2=grid size, 3=sizeof field
     character(len=:,kind=c_char), allocatable :: exprerr ! expression validation error (empty = valid)
     integer :: exprgridn(3) = 0 ! grid size of the automatic domain for the expression (0 = ghost)
     ! promolecular / core
     integer(c_int) :: promopt = 0_c_int ! 0=analytic promolecular, 1=promolecular grid, 2=core grid
     ! grid transform
     integer(c_int) :: gtransf = 0_c_int ! 0=fft, 1=resample
     integer(c_int) :: ifftop = 10_c_int ! fft operation (0-11 = gx,gy,gz,hxx,hxy,hxz,hyy,hyz,hzz,gmod,lap,pot)
     logical :: fftry = .false. ! potential in Ry units (fft pot only)
     type(field_ref) :: sourceref ! source field for fft/resample
     ! shared grid-size widget (expression, promolecular/core, resample)
     integer(c_int) :: ngridopt = 0_c_int ! 0=explicit size, 1=same size as field
     integer(c_int) :: ngrid(3) = (/40_c_int,40_c_int,40_c_int/) ! explicit grid size
     type(field_ref) :: sizeofref ! field for the SIZEOF size
     ! common options
     character(len=:,kind=c_char), allocatable :: name ! name of the new field
     integer :: iginterp = 5 ! 0=nearest, 1=trilinear, 2=trispline, 3=tricubic, 4=smoothrho,
                             ! 5=automatic (smoothrho for all-electron densities, tricubic otherwise)
     logical :: donorm = .false. ! normalize the grid
     real(c_float) :: normval = 1._c_float ! normalization value
     ! advanced options
     integer(c_int) :: itypnuc = 0_c_int ! nuclear CP type (0-3 = -3,-1,1,3)
     logical :: docore = .false. ! activate core augmentation (with the zpsp charges)
     integer(c_int), allocatable :: zpsp(:) ! pseudopotential charges per species (-1 = unset)
     integer(c_int) :: inumana = 0_c_int ! derivatives: 0=default, 1=numerical, 2=analytical
     integer(c_int) :: iexact = 0_c_int ! sum evaluation: 0=default, 1=exact, 2=approximate
     integer(c_int) :: iwiennorm = 0_c_int ! wien2k normalization: 0=default, 1=rhonorm, 2=vnorm
     logical :: testrmt = .false. ! test muffin-tin discontinuity (wien/elk)
     logical :: readvirtual = .false. ! read virtual orbitals (fchk/molden)
     integer(c_int) :: nenv = 0_c_int ! smoothrho: number of environment points (0 = default)
     real(c_float) :: fdmax = 0._c_float ! smoothrho: max distance factor (0 = default)
     ! per-format options
     integer(c_int) :: vaspblk = 0_c_int ! vasp block (0-3 = blocks 1-4)
     integer(c_int) :: pwcspin = 0_c_int ! pwc spin (0=both, 1=up, 2=down)
     character(len=:,kind=c_char), allocatable :: pwckpt ! pwc k-point list
     character(len=:,kind=c_char), allocatable :: pwcband ! pwc band list
     logical :: pwcuserange = .false. ! pwc: use energy range
     real(c_float) :: pwcemin = -1._c_float ! pwc energy range minimum (eV)
     real(c_float) :: pwcemax = 1._c_float ! pwc energy range maximum (eV)
     integer(c_int) :: moldendialect = 0_c_int ! molden dialect (0=auto, 1=psi4, 2=orca, 3=xtb, 4=pyscf)
     ! blocking job: the LOAD options and the system to load the field into
     character(len=:), allocatable :: pending_line
     integer :: pending_isys = 0
     ! blocking job of the tree (Load Fields from Files...): the files
     ! to load one field from each with the default options (separated
     ! by null characters; allocated = this is the job) and their
     ! format (ifformat_*, 0 = detect)
     character(len=:), allocatable :: pending_files
     integer :: pending_format = 0
     ! the sections: the source (the contents of the tab), and the
     ! options (more = the advanced options)
     type(iw_section) :: secsource, secoptions
  end type loadfield_state
  public :: loadfield_state

  ! Sampling grids cached by the molecular-orbitals window, one per
  ! orbital.
  integer, parameter :: mo_cache_maxpts = 32000000 ! total-points budget (~256 MB of samples)

  ! One cached orbital
  type mo_gridcache
     real*8, allocatable :: ff(:,:,:) ! the samples (unallocated = nothing cached)
     logical :: outdomain = .false. ! some samples fell outside the field's domain
     integer :: iuse = 0 ! use stamp, for the least-recently-used eviction
  end type mo_gridcache

  !> The cache and the state it is valid for: any change to the field,
  !> the field data, the sampling grid, or the geometry invalidates all
  !> of the grids at once. The keys below describe the grids in g, and
  !> are meaningful only while g is allocated.
  type mo_cache_state
     type(mo_gridcache), allocatable :: g(:) ! one entry per MO (1:nmoall)
     type(field_ref) :: fref ! the field the grids were sampled from
     integer*8 :: cuid = -1 ! the data of that field they were sampled from (its cuid)
     real*8 :: timegeom = -1d0 ! geometry-change stamp they were sampled at
     integer :: n(3) = 0 ! dimensions of the cached grids
     integer :: iregion = -1 ! applied region mode of the cached grids
     real*8 :: rgn_x(3,0:3) = 0d0 ! applied region coordinates of the cached grids
     integer :: iuse = 0 ! use counter, incremented on every cache hit or fill
     integer*8 :: npts = 0 ! samples currently held, maintained against mo_cache_maxpts
   contains
     procedure :: sync => mo_cache_sync ! refresh, fill, and install grids for a representation
     procedure :: iscached => mo_cache_iscached ! orbital imo has a cached grid
  end type mo_cache_state
  public :: mo_cache_state

  !> The grid the MO window chose for sampling one orbital (its box and
  !> quality) and the field data and geometry that choice describes;
  !> the cost of a sample point itself is kept on the field. Grouped so
  !> that a system change resets it in one assignment: leaving part of
  !> the key behind lets a new system whose field generation and
  !> geometry stamp happen to coincide with the old one keep the grid.
  type mo_cost_state
     integer*8 :: cuid = -1 ! data of the field the grid was chosen for (its cuid)
     real*8 :: timegeom = -1d0 ! geometry stamp it was chosen at
     real*8 :: box(3,0:3) = 0d0 ! box the transient isosurface samples
     integer :: ilevel_built = -1 ! the mo_ilevel the transient grid was built for
   contains
     procedure :: matches => mo_cost_matches ! the choice still describes this system and field
  end type mo_cost_state
  public :: mo_cost_state

  !> The level list behind the MO energy-level diagram, and the state
  !> it is valid for. It is rebuilt only when the wavefunction or the
  !> energy unit change; everything that depends on the zoom is
  !> recomputed every frame from the arrays below.
  type mo_diagram_state
     integer*8 :: cuid = -1 ! data of the field it was built from (its cuid)
     integer :: ieneunit = -1 ! energy unit the energies below are in
     integer :: n = 0 ! number of levels
     integer :: nch = 0 ! spin channels (1 or 2)
     integer :: ich0(3) = 0 ! first level of channel i, plus the end marker
     integer, allocatable :: imo(:) ! packed MO index of each level
     real(c_double), allocatable :: ene(:) ! level energy, display units, sorted within a channel
     real*8, allocatable :: occ(:) ! occupation of each level
     real*8 :: homo(2) = huge(1d0) ! HOMO energy of each channel (huge = the channel has none)
     real*8 :: lumo(2) = huge(1d0) ! LUMO energy of each channel (huge = the channel has none)
     real*8 :: erange(2) = 0d0 ! lowest and highest level energy
     integer :: ipress = 0 ! level latched at the mouse press (0 = none)
     logical :: moved = .false. ! that press turned into a pan, so it must not select
     logical :: dbl = .false. ! that press was the second of a double click, so it must not select
     integer :: ifit = 1 ! pending y-range request (0 = none, 1 = frontier, 2 = all, 3 = fitr)
     real(c_double) :: fitr(2) = 0d0 ! the energy range requested by ifit = 3
     real(c_double) :: ylim(2) = 0d0 ! energy range the diagram showed on the last frame
  end type mo_diagram_state
  public :: mo_diagram_state

  ! view mode data structure for window_forced modes
  type viewmode_data
     character(len=:), allocatable :: msg ! caller-supplied prompt shown in the view bar (pick-atom mode only)
     integer :: tooltip_iz = 0 ! atomic number of the element shown at the cursor (add-atoms mode; <= 0 = none)
     character(len=:), allocatable :: tooltip_frag ! fragment name shown at the cursor (add-fragments mode)
     logical :: frag_isligand = .false. ! the fragment bonds to the clicked atom instead of replacing it (add-fragments mode)
     integer(c_int) :: idx(4) = 0 ! atom identifier under mouse position (cell index + lattice vector)
     integer(c_int) :: bidx(8) = 0 ! bond identifier under mouse position: the two atom images it
                                   ! joins, each a cell index + lattice vector (as in dl_cylinder%bidx)
     integer(c_int) :: cpidx(5) = 0 ! critical point clicked in pick-atom mode with acceptempty (as in dl_sphere%cpidx)
     integer(c_int) :: latidx(4) = 0 ! lattice point clicked in pick-atom mode with acceptempty (as in dl_sphere%latidx)
     integer(c_int) :: kpidx(2) = 0 ! special k-point clicked in pick-atom mode with acceptempty or latonly (as in dl_sphere%kpidx)
     integer :: flag = 0 ! pick bind that fired (1 = main, 2 = alternate; 0 = nothing delivered/cancelled)
     real(c_float) :: xpos(2) = 0._c_float ! texture position of the click (add-atoms and pick-atom modes)
     logical :: acceptempty = .false. ! pick-atom mode: an empty-space click delivers a position instead of aborting
     logical :: latonly = .false. ! pick-atom mode: only the lattice points can be picked (anything else aborts)
     logical :: keepempty = .false. ! pick-atom mode: a click that picks nothing is ignored instead of aborting; the exit bind on empty space ends the pick
     integer :: owner = 0 ! owner window ID
     integer*8 :: owner_uid = 0 ! uid of the owner window (its slot may be reused)
  end type viewmode_data

  ! user data for the file open dialog
  type :: dialog_userdata
     type(c_ptr) :: dptr = c_null_ptr ! the pointer for the file dialog
     integer(c_int) :: mol = -1 ! -1 = auto, 0 = crystal, 1 = molecule
     logical :: showhidden = .false._c_bool ! show hidden files
     integer(c_int) :: isformat = isformat_r_unknown ! force structure format
     logical :: readlastonly = .false._c_bool ! read only the last structure
     integer(c_int) :: purpose ! the purpose of the dialog
     logical :: molcubic = .false. ! whether to read the cell as cubic in a molecule
     real(c_float) :: rborder = real(rborder_def,c_float) ! border for the cell in a molecule
     real(c_float) :: imgscale = 4._c_float ! scale of the exported image (plane map, NCI plot, radial distribution, compare, STM image)
     real(c_float) :: szmap(2) = 0._c_float ! size of the plot in its window (plane map, NCI plot, radial distribution, compare, STM image)
  end type dialog_userdata

  ! Wrapper class to handle ImGui windows
  type window
     ! global window parameters
     logical :: isinit = .false. ! whether this window has been initialized
     logical :: permanent = .false. ! permanent = do not steal window's ID if it is closed
     logical :: firstpass = .true. ! true if this is the first draw() call
     logical :: hasbottomrow = .false. ! drew a row of buttons at its bottom (iw_setpos_bottomright) in the last frame
     logical(c_bool) :: isopen ! whether the window is open
     integer :: type ! the window type
     integer(c_int) :: id ! internal ID for this window (index from win(:))
     integer :: idparent = 0 ! internal ID (from win(:)) for the caller window
     integer*8 :: uid = 0 ! unique identifier of this window (global new_uid)
     integer*8 :: idparent_uid = 0 ! uid of the caller window, to detect its slot being reused
     integer :: itoken = 0 ! parent token for some dialogs functions
     integer :: purpose ! purpose of the window at creation (dialogs: wpurp_dialog_*; views: wpurp_view_*)
     integer(c_int) :: flags ! window flags
     character(kind=c_char,len=:), allocatable :: name ! name of the window
     character(kind=c_char,len=:), allocatable :: errmsg ! error message in the window
     character(kind=c_char,len=:), allocatable :: okmsg ! result of the last successful action
     type(c_ptr) :: ptr = c_null_ptr ! ImGuiWindow* pointer (use only after Begin())
     type(c_ptr) :: dptr = c_null_ptr ! ImGuiFileDialog* pointer for dialogs
     integer :: isys = 1 ! the system on which the window operates
     integer*8 :: isys_uid = 0 ! uid of that system: through the anchor (window_anchor), or the view's own
     type(sys_ref) :: demo_sys ! the system a demo window made (water cluster, melting)
     type(rep_ref) :: rref ! the representation on which the window operates (editrep)
     real(c_float) :: pos(2) = (/0._c_float,0._c_float/) ! the position of the window's top left corner
     logical :: isdocked = .false. ! whether the window is docked
     logical :: growtofit = .false. ! grow the window to fit its content (height-only; width-only init_window)
     real(c_float) :: needheight = 0._c_float ! window height that shows all content (grow-to-fit windows)
     real(c_float) :: heightslack = 0._c_float ! elastic height the body added beyond its minimum layout
     real(c_float) :: needwidth = 0._c_float ! one-shot: set the window to this width, then clear (see draw_mo)
     logical :: fitting = .false. ! grow the window to its content until the user resizes it (bottom-row windows that are not grow-to-fit)
     real(c_float) :: fitlast = 0._c_float ! the window height expected by fitting; a different one means the user resized the window
     integer, allocatable :: iord(:) ! table order (multiple windows)
     integer :: lastselected = 0 ! selectable, last element selected (multiple windows)
     character(len=:), allocatable :: tabselected ! which tab is selected (multiple windows)
     integer(c_int) :: sortcid = 0 ! sort the window's table by this column id (tree, geometry)
     integer(c_int) :: sortdir = 1 ! sort the window's table with this direction (tree, geometry)
     real*8 :: timelast_sort = 0d0 ! time the window's table was last sorted (tree, geometry)
     real*8 :: timelast_assign = 0d0 ! time this window was last assigned a system (tree, view, inpcon)
     real*8 :: timelast_focused = 0d0 ! time this window was last focused (close-dialog bind)
     ! tree table parameters
     integer :: forceselect = 0 ! make the tree select this system in the next pass
     integer :: tree_selanchor = 0 ! anchor row for the shift-click range in the tree multi-selection
     real*8 :: timelast_tree_update = 0d0 ! time the tree was last updated
     real*8 :: timelast_tree_resize = 0d0 ! time the tree columnes were last resized
     real*8 :: timelast_errmsg = -1d30 ! time the transient errmsg was generated
     ! view parameters
     logical :: ismain ! whether this is the main view or an alternate
     type(scene), pointer :: sc ! pointer to the view scene
     logical :: kspace = .false. ! the view shows the reciprocal-space scene of its system
     type(scene), pointer :: scother => null() ! alternate view: its scene of the other space (null until the first switch)
     integer(c_int) :: FBO ! draw framebuffer
     integer(c_int) :: FBOtex ! draw framebuffer -> texture
     integer(c_int) :: FBOdepth ! draw framebuffer -> depth buffer
     integer(c_int) :: FBOpick ! object pick framebuffer
     integer(c_int) :: FBOdepthp ! object pick framebuffer -> depth buffer
     integer(c_int) :: FBOrgba ! object pick framebuffer -> rgba buffer
     integer(c_int) :: FBOside ! side of the render texture (pixels)
     type(ImVec2) :: v_rmin, v_rmax ! view image rectangle
     logical :: forcerender = .true. ! force render of the scene
     logical :: lowresrender = .false. ! last render was at reduced (interactive) resolution
     integer :: pickmode_last = 0 ! what the last pick render included: 0 atoms, 1 bonds, 2 both, 3 lattice points
     integer :: viewmode = vm_navigate ! view mode (see vm_* above)
     logical :: viewmode_transient = .false. ! true if view mode is transient (resets every frame)
     type(viewmode_data) :: vmdata ! data associated with window_forced view modes
     type(objedit_state) :: oe ! the object being drawn or edited with the mouse (vm_objedit)
     type(annot_state) :: annot ! the annotation row and the tool of the object editing mode
     type(ImVec2) :: mousepos_lastpick ! mouse position at the last atom pick
     integer(c_int) :: mousepos_idx(5) ! identifier for the atom under mouse position
     logical :: mousepos_hover = .false. ! the mouse is over the canvas of the view (false if the view is not drawn)
     integer(c_int) :: mousepos_cp(5) = 0 ! critical point under mouse position (dl_sphere%cpidx; 0 = none)
     integer(c_int) :: mousepos_lat(4) = 0 ! lattice point under mouse position (dl_sphere%latidx; 0 = none)
     integer(c_int) :: mousepos_kp(2) = 0 ! special k-point under mouse position (dl_sphere%kpidx; 0 = none)
     integer(c_int) :: mousepos_anchor(5) = 0 ! measurement anchor under mouse position: the atom (as
                                              ! mousepos_idx) or the critical point (idx(1) < 0, see
                                              ! cp_anchor_make) with the sphere index in (5); 0 = none
     integer(c_int) :: mousepos_bidx(8) = 0 ! identifier for the bond under mouse position (bond pick modes only)
     type(ImVec2) :: mposlast ! mouse parameters ----v
     real(c_float) :: mpos0_r(3), mpos0_l(3), mpos0_m(3), cpos0_l(3), cpos0_m(3)
     real(c_float) :: oldview(4,4)
     real(c_float) :: mpos0_s
     integer :: ilock = 0 ! mouse parameters -^
     integer :: ilock_scroll_bind = 0 ! the bind holding the ilock_scroll latch (key + vertical drag)
     integer :: moveobj_icel = 0 ! cell atom in a move (molecules/atoms) drag
     integer :: moveobj_imol = 0 ! molecule in a move drag
     logical :: moveobj_isdiscrete = .false. ! whether the move fragment is discrete
     logical :: moveobj_dirty = .false. ! in-place move drag pending a rebuild (see moveobj_end_drag)
     integer :: moveobj_nsel = 0 ! move-molecules drag: number of selected atoms at the press; if any, the drag moves them
     integer, allocatable :: moveobj_isel(:) ! move-molecules drag: the selected cell atoms at the press (1:moveobj_nsel)
     integer, allocatable :: moveobj_lsel(:,:) ! move-molecules drag: lattice vectors of the compact image of those atoms (crystal%atoms_images)
     type(sys_ref) :: moveobj_sys ! system the pending in-place drag belongs to (may not be the one shown)
     logical :: selrect_active = .false. ! rubber-band selection drag in progress (vm_select)
     type(ImVec2) :: press_p0 ! press position (mouse/screen coords): click-vs-drag test and rubber-band anchor
     integer :: measure_pend = 0 ! pending press capture (0=none, 1=measure add, 2=measure delete, 3=forced-mode pick, 4=alternate pick)
     integer :: measure_pend_idx(5) = 0 ! atom captured at the press for the pending measurement/pick
     integer :: measure_pend_bidx(8) = 0 ! bond captured at the press for the pending pick
     integer :: measure_pend_cp(5) = 0 ! critical point captured at the press for the pending pick
     integer :: measure_pend_lat(4) = 0 ! lattice point captured at the press for the pending pick
     integer :: measure_pend_kp(2) = 0 ! special k-point captured at the press for the pending pick
     real*8 :: timelast_view_getpixel = 0d0 ! time the pick buffer was last queried for atom ID
     ! dialog parameters
     type(dialog_userdata), pointer :: dialog_data => null() ! for the side pane callback
     character(len=:,kind=c_char), allocatable :: dialog_filter ! file filter for one-file dialogs
     logical :: dialog_multi = .false. ! the one-file dialog takes several files (set by the caller once the window is created; they come separated by null characters)
     character(len=:,kind=c_char), allocatable :: dialog_title ! title of the save text file dialog
     ! input console parameters
     ! output console parameters
     ! new structure from library & save image
     character(kind=c_char,len=:), allocatable :: okfile ! ok file
     character(kind=c_char,len=:), allocatable :: okfilter ! ok filter
     logical :: okfile_exists = .false. ! cached result: okfile exists on disk (save windows)
     character(kind=c_char,len=:), allocatable :: okfile_lastcheck ! okfile at the last existence check
     logical :: okfile_set = .false. ! whether the library file has been set by the user
     logical :: okfile_read = .false. ! whether the structure list should be re-read from the lib
     integer(c_int) :: okfile_format = 0 ! the file format
     character(kind=c_char,len=:), allocatable :: oktext ! text file: the one the save text file dialog starts at (set by the caller), then the one it gave
     logical :: oktext_set = .false. ! the save text file dialog gave oktext: write it
     type(table_write_state) :: tw ! writing its tables as text
     ! load field parameters
     type(loadfield_state) :: lf ! the form of the load-field window
     ! scf plot and tree plot parameters
     real(c_double) :: ymin, ymax ! y-end of the plot
     integer :: plotn ! number of plot data
     real(c_double), allocatable :: plotx(:), ploty(:) ! plot data
     ! edit representation parameters
     type(representation), pointer :: rep => NULL() ! the representation on which the e.r. window operates
     real*8 :: timelast_plot_update = 0d0 ! time the plot was last updaed
     integer :: editrep_pick_item = 0 ! text/shape/measurement item waiting for a view pick (0 = idle)
     integer(c_int) :: editrep_focustext = -1 ! frame of a request for the text editor's text box to
                                              ! take the keyboard (-1 = none; it expires if not drawn)
     integer :: editrep_pick_slot = 0 ! measurement atom the pick will fill (measurement editor only)
     type(pairpick) :: editrep_pick ! stamp for the pending pick (staleness check); nothing is staged,
                                    ! every editor pick completes on one delivery
     integer :: editrep_isopick = -1 ! region coordinate row awaiting a view pick (isosurface editor; -1 = idle)
     type(iw_section) :: editrep_slicesec(slicesec_n) ! sections of the slice editor (the form, then slicesec_*)
     type(iw_section) :: editrep_sec(editrep_nsec) ! sections of the other object editors, in order of appearance
     integer :: editrep_isopick_mode = 0 ! region mode when that pick was armed (the pick cancels itself
                                         ! if the staged mode no longer matches)
     integer :: editrep_pending_n(3) = 0 ! isosurface grid to sample in the blocking job (run_editrep)
     integer :: editrep_isoline = 0 ! isosurface whose histogram line is being dragged (isosurface
                                    ! editor; 0 = none, and the line nearest the cursor takes input)
     ! export image parameters
     integer(c_int) :: nsample ! number of samples for anti-aliasing
     integer(c_int) :: jpgquality ! jpg quality
     logical :: exportview ! export viewport or whole texture
     integer(c_int) :: npixel ! number of pixels in the export buffer
     logical :: transparentbg ! transparent background
     ! save structure as parameters
     integer(c_int) :: saveas_format ! write format combo (0 = auto-detect from extension)
     real(c_float) :: saveas_rk ! rklength for the k-point grid
     type(iw_section) :: saveas_secfile, saveas_secopt ! the sections of the save as window
     type(iw_section) :: expimg_secfile, expimg_secrender, expimg_secimage ! the sections of the export image window
     type(iw_section) :: display_seccell ! the cell section of the display settings window
     logical :: saveas_nosym ! do not use symmetry in the written file
     logical :: saveas_cartesian ! write Cartesian instead of fractional coordinates
     logical :: saveas_docell ! show the unit cell in the written 3D model file
     character(len=:), allocatable :: saveas_lastcontrol ! okfile of the last _control check
     logical :: saveas_control_exists = .false. ! whether that companion file exists
     ! save multiple structures parameters
     integer(c_int) :: savemult_scope ! systems written (0=selected in the tree, 1=all in the tree)
     integer(c_int) :: savemult_format ! write format, as an index into fmtperm
     character(kind=c_char,len=:), allocatable :: savemult_pattern ! file name pattern (%n, %i, %s)
     real(c_float) :: savemult_rk ! rklength for the k-point grid
     logical :: savemult_nosym ! do not use symmetry in the written files
     logical :: savemult_cartesian ! write Cartesian instead of fractional coordinates
     logical :: savemult_docell ! show the unit cell in the written 3D model files
     integer(c_int) :: savemult_exist ! target files that exist (0=undecided, 1=overwrite, 2=skip)
     character(kind=c_char,len=:), allocatable :: savemult_lastcheck ! okfile at the last directory check
     logical :: savemult_direxists = .false. ! cached result: the output directory exists
     type(savemult_state) :: sm ! the file list this window is showing
     ! extract cluster as molecule parameters
     integer(c_int) :: extract_region = 0 ! region shape (0=sphere, 1=cube, 2=cells)
     real(c_float) :: extract_rsph = 5._c_float ! sphere radius (Å)
     real(c_float) :: extract_rcub = 5._c_float ! cube half-edge (Å)
     real(c_float) :: extract_center(3) = 0.5_c_float ! center (fractional for crystals, Å for molecules)
     integer(c_int) :: extract_nx(3) = 1_c_int ! number of unit cells along a, b, c
     logical :: extract_border = .false. ! include atoms on the border of the cells
     integer(c_int) :: extract_mode = 0 ! what comes out of the region (0=one molecule, 1=several molecules)
     integer(c_int) :: extract_nmer = 2 ! highest n-mer order generated
     logical :: extract_nmer_do(nmer_max) = .true. ! generate the n-mers of this order
     integer(c_int) :: extract_nmer_any(nmer_max) = 0 ! COM distance filter (0 = all pairs, 1 = at least one pair)
     real(c_float) :: extract_nmer_dist(nmer_max) = 1e6_c_float ! COM distance cut-off (Å), clamped to the region size
     integer(c_int) :: extract_include = 0 ! what to extract (0=atoms, 1=whole molecules touching it, 2=whole molecules centered in it)
     logical :: extract_closeafter = .true. ! close the window and focus the new system after extracting
     real(c_float) :: extract_atdens = 0._c_float ! rough atom number density of the system (bohr^-3)
     logical :: extract_picking = .false. ! a center pick in the parent view is pending
     type(pairpick) :: extract_pick ! stamp for the pending center pick (staleness check)
     type(iw_section) :: extract_secregion, extract_secmol ! the sections of the extract window
     ! rattle window parameters
     type(iw_section) :: rattle_secmethod, rattle_secdetails ! the sections of the rattle window
     type(iw_section) :: vib_secdata, vib_secanim ! the sections of the vibrations window
     type(iw_section) :: dyn_secsim, dyn_secstatus ! the sections of the dynamics window
     integer(c_int) :: rattle_mode = 0 ! how the structures are generated (0=random displacements, 1=MD)
     integer(c_int) :: rattle_nstruct = 10 ! number of rattled structures
     real(c_float) :: rattle_mag = 0.02_c_float ! displacement of every atom in a rattled structure (Å)
     integer(c_int) :: rattle_nini = 1000_c_int ! MD equilibration steps, not sampled
     integer(c_int) :: rattle_ngen = 100_c_int ! number of MD snapshots collected
     integer(c_int) :: rattle_nstride = 1_c_int ! MD steps between consecutive snapshots
     logical :: rattle_closeafter = .true. ! close the window after generating
     logical :: rattle_running = .false. ! a sampling run is in progress
     type(sys_ref) :: rattle_sys ! the system the run is on (a view switch aborts it)
     integer :: rattle_istep0 = 0 ! mdrun step counter when the run started
     integer :: rattle_ncoll = 0 ! snapshots collected so far
     integer :: rattle_nextdue = 0 ! run step at which the next snapshot is due
     real*8 :: rattle_tinit = -1d0 ! dynamics setup time (s); < 0 = not measured yet
     real*8 :: rattle_tstep = 0d0 ! wall time per dynamics step (s)
     integer :: rattle_estbackend = -1 ! force-field backend the measurement was made with
     character(len=:), allocatable :: rattle_esteamfile ! EAM potential the measurement was made with
     real*8 :: rattle_runtemp = 0d0 ! temperature this run was started at (K), for its label
     type(crystalseed), allocatable :: rattle_seed(:) ! the snapshots collected so far
     ! vibrations parameters
     integer(c_int) :: ifrequnit = 0 ! frequency unit (0 = cm-1, 1 = THz)
     integer(c_int) :: iqptunit = 0 ! qpt unit (0 = fract, 1 = Cartesian (1/bohr), 2 = Cartesian (1/ang))
     integer :: vibrations_iview = 0 ! anchor view in the previous frame (its scene holds the mode selection)
     integer*8 :: vibrations_viewuid = 0 ! ... and its uid
     ! molecular orbitals window parameters
     integer(c_int) :: mo_ieneunit = 0 ! energy unit in the MO table (0 = Hartree, 1 = eV)
     integer :: mo_selected = 0 ! selected MO (packed wavefunction index; 0 = none)
     ! blocking job (run_mo): the transient isosurface (index in the
     ! anchor view's reptrans), the grid to sample the selected orbital
     ! on, and whether that grid is new (applied when the job completes)
     integer :: mo_pending_itrep = 0
     integer :: mo_pending_n(3) = 0
     logical :: mo_pending_grid = .false.
     logical :: mo_scrolled(2) = .false. ! the MO tables have been centered on their HOMO/LUMO boundary
                                         ! (1 = the combined or alpha table, 2 = the beta table)
     integer*8 :: mo_cuid = -1 ! data of the field (its cuid) the MO table was laid out for
     integer(c_int) :: mo_ilevel = 0 ! grid quality of the MO isosurface (0 = automatic, else iso_level_*)
     type(mo_cost_state) :: mo_cost ! what sampling one orbital costs, and what that describes
     logical :: mo_msgbad = .true. ! the transient message reports a failure, not a success
     type(mo_cache_state) :: mo_cache ! per-orbital sampling grids, so an orbital is evaluated once
     type(mo_diagram_state) :: mo_diag ! level list and view state of the MO energy-level diagram
     logical :: mo_showdiag = .true. ! show the energy-level diagram beside the MO tables
     integer :: mo_scrollto = 0 ! scroll the MO table to this packed index (0 = none)
     real*8 :: mo_isoval = 0d0 ! isovalue of the +/- MO isosurface pair (a.u.)
     real(c_float) :: mo_rgb(3,2) = 0._c_float ! colors of the positive/negative lobes
     real(c_float) :: mo_alpha = 0._c_float ! opacity of the MO isosurfaces
     type(iw_section) :: mo_secorb, mo_secdisp ! the sections of the MO window (orbital, display)
     ! geometry parameters
     integer(c_int) :: geometry_atomtype = 1 ! coord type for atoms [0=spc, 1=nneq, 2=ncel(frac), 3=ncel(cart)]
     integer(c_int) :: geometry_moltype = 3 ! coord type for molecules [0=spc, 1=nneq, 2=ncel(frac), 3=ncel(cart)]
     logical :: geometry_forcewyc = .true. ! force respecting symmetry when displacing nneq
     logical :: geometry_keepbonding = .true. ! preserve bonding through atom-preserving transformations
     integer :: geometry_euler_drag_mol = 0 ! molecule whose Euler angles are being dragged (0 = none)
     real*8 :: geometry_euler_drag_val(3) = 0d0 ! unwrapped Euler angles (degrees) during an active drag
     real(c_float) :: geometry_select_rgba(4) ! highlight color
     ! species-tab rows with no atoms: their selection has nowhere to live in
     ! the per-cell-atom highlight, so the window keeps it (sized nspc)
     logical, allocatable :: geometry_spcsel(:)
     integer :: geometry_seltab = geomtab_none ! tab requested by another window, shown and cleared on the next pass
     type(iw_section) :: geometry_sec(geometry_nsec) ! the sections of the cell, bonds, and symmetry tabs
     real*8 :: geometry_input_coord(3) = 0d0 ! coordinates for the new atom in add button
     integer :: geometry_input_species = 1 ! species for the new atom in add button
     type(pairpick) :: geometry_addbond ! staged atom waiting for an add-bond pick
     ! builder parameters
     integer :: builder_tool = it_none ! tool selected in the palette, whose options the panel shows (it_* or a vm_builder_* mode)
     integer :: builder_vm = 0 ! forced mode commanded to the parent view (0 = idle, else one of the vm_builder_* modes)
     type(sys_ref) :: builder_sys ! system latched for the builder picks (none = no mode active)
     real*8 :: builder_time = 0d0 ! time of the last click-free poll (stale-click guard)
     type(pairpick) :: builder_bond ! create bonds: staged first atom
     integer :: builder_addatom_z = 6 ! add atoms: selected element (Z)
     integer :: builder_addatom_ig = 6 ! add atoms: local geometry (0-based combo index, 6 = tetrahedral)
     character(len=:), allocatable :: builder_frag_name ! add fragments: name of the selected fragment
     integer :: builder_frag_ilib = 0 ! add fragments: library index of the selected fragment (0 = none)
     integer :: builder_frag_nat = 0 ! add fragments: number of atoms in the fragment
     integer, allocatable :: builder_frag_z(:) ! add fragments: atomic numbers
     real*8, allocatable :: builder_frag_x(:,:) ! add fragments: Cartesian coordinates (bohr)
     integer :: builder_frag_ianchor = 0 ! add fragments: anchor atom (attaches to the structure)
     integer :: builder_frag_iattach = 0 ! add fragments: placeholder atom marking the attachment direction
     real*8 :: builder_frag_radius = 0d0 ! add fragments: fictitious covalent radius, bohr (ligand; <= 0 = substituent)
     logical :: edit_pending = .false. ! keybinding request to toggle an edit session
     logical :: builder_shown = .false. ! draw_builder ran this frame (false while collapsed or behind a dock tab)
     real(c_float) :: builder_panelh = 0._c_float ! content height of the tool panel, for sizing the window to it
     integer :: edit_kind = 0 ! active edit session and its number of atoms: 0 = none, 2 = distance, 3 = angle, 4 = dihedral
     type(sys_ref) :: edit_sys ! system latched for the edit session
     integer :: edit_idx(4,4) = 0 ! latched atoms (cell atom + lattice vector); for angles, column 2 is the vertex; for dihedrals, columns 2-3 are the axis
     integer :: edit_imove(4) = 0 ! per-atom move mode (0 = fixed, 1 = atom, 2 = fragment/group, 3 = dihedral half, moving the 2-3 substituents)
     logical :: edit_fragok(4) = .false. ! whether the fragment/group move option is available per atom
     integer :: edit_nfrag(4) = 0 ! number of atoms in the masked fragment of each atom
     integer, allocatable :: edit_frag(:,:) ! masked-fragment cell atoms of the latched atoms; for dihedrals, columns 2-3 hold the two halves of the severed 2-3 bond
     integer, allocatable :: edit_fraglv(:,:,:) ! lattice vector of each masked-fragment atom relative to its seed, so the group can be assembled in the latched image
     logical :: edit_dirty = .false. ! in-place moves applied but not yet committed (rebuild pending)
     real*8 :: edit_time = 0d0 ! time of the last edit-free poll (external-change guard)
     real*8 :: edit_val0 = 0d0 ! value of the measurement when the session started (bohr or radians), shown by Revert
     real*8, allocatable :: edit_r0(:,:) ! atomic positions (Cartesian, bohr) when the session started, restored by Revert
     real*8 :: edit_molx0(3) = 0d0 ! molecular cell origin (molx0) when edit_r0 was taken: a rebuild re-fits the cell and shifts the frame
     integer :: edit_idx0(4,4) = 0 ! edit_idx when the session started, restored with edit_r0
     real*8 :: edit_wheel = 0d0 ! wheel notches received from the view and not yet applied (BIND_EDIT_WHEEL)
     real*8 :: edit_wheel_time = 0d0 ! time of the last wheel step applied in place, 0 if none is pending commit
     character(len=:), allocatable :: geometry_expression ! expression for column in atoms table
     logical :: geometry_expression_ok = .false. ! is the expression ok?
     character(len=:), allocatable :: geometry_expr_error ! error for expression
     real*8 :: timelast_geometry_clearhighlights = 0d0 ! time the highlights were last cleared
     type(cellform_state) :: geometry_cell ! cell form (cell tab, cell tools of the builder): the cell transformation, the supercell search and the vacuum
     type(pairpick) :: geometry_lvpick ! cell form: session stamp of the lattice-vector pick (matrix transformation) and of the origin pick
     integer :: geometry_lvpick_row = 0 ! cell form: row of the matrix transformation being picked (1-3; lvpick_origin, lvpick_vaccut = an atom; 0 = none)
     integer :: geometry_lvpick_last = 0 ! last row of the pick: it goes on to the next rows up to this one (Pick All: 3)
     character(len=mlen), allocatable :: geometry_sym_ops(:) ! cached symmetry operations (crystallographic notation)
     character(len=mlen), allocatable :: geometry_sym_hm(:) ! cached Hermann-Mauguin symbols of the operations
     real*8, allocatable :: geometry_sym_axes(:,:) ! cached rotation axes (crystallographic coordinates)
     logical, allocatable :: geometry_sym_sel(:) ! per-operation selection flags (symmetry tab)
     integer :: geometry_sym_selgen = 0 ! generation counter, bumped when the symmetry selection changes
     real*8, allocatable :: geometry_sym_analyze_eps(:) ! tolerances from the symmetry-vs-epsilon analysis
     character(len=11), allocatable :: geometry_sym_analyze_sym(:) ! space group symbols from the analysis
     integer, allocatable :: geometry_sym_analyze_num(:) ! space group numbers from the analysis
     ! preferences parameters
     logical :: color_preferences_reset_reps = .true. ! whether changing the element colors resets current representations
     ! crystal voids parameters
     type(voids_state) :: vd ! the form and results of the crystal voids window
     ! k-point grid window
     type(kpoints_state) :: kp ! the form of the k-point grid window
     ! compare structures window
     type(compare_state) :: cs ! the form and results of the compare structures window
     ! powder diffraction window
     type(powder_state) :: pw ! the global options, the patterns and the plot
     ! atomic environments window
     type(environ_state) :: env ! the centre, form, pick, and neighbour list
     ! critical points window
     type(cp_state) :: cp ! the AUTO form, pending job, and results
     ! trace gradient paths window
     type(gpaths_state) :: gp ! the form, pick, and pending trace
     ! point properties window
     type(point_state) :: pt ! the form, pick, and the report at the point
     type(line_state) :: ln ! the endpoints, curves, pick, and values of the line profile
     type(slicemap_state) :: smap ! the plot of the map of a plane map object (editrep window); szmap, lims, imgscale: also the plots of the NCI plot, atomic environments, compare structures and powder diffraction windows; tex, tmin, tmax, szmap, lims, imgscale: the image of the STM image window
     type(cube_state) :: cu ! the quantity, region, and grid of the cube window
     type(stm_state) :: stm ! the form and the image of the STM image window
     type(sigmahole_state) :: sh ! the form and the results of the sigma-holes window
     type(atprop_state) :: ap ! the form of the atomic properties window
     type(nci_state) :: nc ! the form, fragments, and results of the NCI plot window
     ! help window
     type(help_state) :: hp ! the topics and the selected topic
     ! water cluster demonstration parameters
     integer(c_int) :: wc_nwat = 12 ! number of water molecules to generate
     integer(c_int) :: wc_placement = 3 ! initial placement of the monomers (0 = random, 1 = row, 2 = ring, 3 = flat ring)
     integer(c_int) :: wc_mode = 1 ! run mode (0 = continuous, 1 = timed)
     integer(c_int) :: wc_time = 60 ! time limit in the timed mode (s)
     logical :: wc_started = .false. ! whether the relaxation has been auto-started for the cluster (isys)
     logical :: wc_clockrun = .false. ! timed mode: whether the clock is ticking (settling included)
     logical :: wc_timeup = .false. ! timed mode: whether the player's time is over
     real*8 :: wc_clock0 = 0d0 ! timed mode: time at which the clock started (s)
     real*8 :: wc_elapsed = 0d0 ! timed mode: elapsed time shown on the clock (s)
     character(len=:), allocatable :: wc_name ! participant name, shown on the scene near the score
     ! metal melting demonstration parameters
     type(melting_state) :: mt ! the form and the run of the metal melting demonstration window
   contains
     procedure :: init => window_init ! initialize the window
     procedure :: end => window_end ! finalize the window
     procedure :: drop_caches => window_drop_caches ! release the caches the window can rebuild
     procedure :: focused => window_focused ! whether the root window is focused (even if not current)
     procedure :: parent => window_parent ! the window that created this one (0 if it is gone)
     procedure :: anchor_view => window_anchor_view ! the view window this window is anchored to
     procedure :: anchor => window_anchor ! the anchor view and the system it shows (tool windows)
     procedure :: retarget => window_retarget ! point the anchor view at a system
     procedure :: okfile_warn_overwrite ! show a warning if okfile exists (save windows)
     procedure :: table_write_begin ! start writing a table as text (after its header)
     procedure :: table_write_end ! write the table started with table_write_begin
     procedure :: table_write_cancel ! forget a pending write of a table to a file
     procedure :: draw => window_draw ! draw the window, calls one of the draw commands below
     ! tree procedures
     procedure :: draw_tree
     procedure :: remap_tree ! update the system information shown by the tree
     procedure :: sort_tree ! sort the systems in the tree
     procedure :: reassign_tree ! reassign the currently selected system in the tree
     procedure :: select_system_tree ! select a system in the tree
     ! treeplot procedures
     procedure :: draw_treeplot
     ! view procedures
     procedure :: draw_view
     procedure :: create_texture_view ! create the texture for the view
     procedure :: delete_texture_view ! delete the texture for the view
     procedure :: viewmode_set_mode ! set the viewmode based on user keypresses
     procedure :: viewmode_set_forced ! enter a window-forced pick view mode (pick an atom, builder)
     procedure :: viewmode_release_forced ! cancel the forced view mode if owned by the caller
     procedure :: viewmode_owner_is ! the view mode is owned by window idcaller (same window, not a later one in its slot)
     procedure :: demo_owns_system ! the system of a demo window is still the one it made
     procedure :: viewmode_exit_forced ! exit any forced view mode, back to navigation
     procedure :: viewmode_bar_display ! bar display for the current view mode
     procedure :: viewmode_activate_picking ! activate picking by view mode
     procedure :: viewmode_process_events ! process mouse events according to view mode
     procedure :: select_view ! select the system to show in a view
     procedure :: view_set_kspace ! show the real- or reciprocal-space scene in a view
     procedure :: add_rep_and_edit ! add a representation to the view's scene and open its editor
     procedure :: annot_set_tool ! arm a tool of the object editing mode (annotation row, editors)
     procedure :: annot_edit_object ! open the editor of the object the annotation tool works on
     procedure :: draw_cursor_overlay ! draw the overlay at the mouse cursor (mode icon + measurement)
     procedure :: mousepos_to_texpos ! mouse position to texture position
     procedure :: texpos_to_mousepos ! texture position to mouse position
     procedure :: getpixel ! get depth or color from texture position
     procedure :: view_to_texpos ! view coordinates to texture position
     procedure :: texpos_to_view ! texture position to view coordinates
     procedure :: world_to_texpos ! world coordinates to texture position
     procedure :: texpos_to_world ! texture position to world coordinates
     procedure :: export_to_image ! export current scene to an image file
     procedure :: export_to_png_simple ! export to a png file with the same name as system
     procedure :: export_image_size ! size (and origin) of the exported image in pixels
     ! dialog procedures
     procedure :: draw_dialog
     ! input console procedures
     procedure :: draw_ci
     procedure :: run_commands_ci ! run the commands in the input buffer
     procedure :: block_gui_ci ! block the GUI while the input buffer commands are run
     procedure :: get_input_details_ci ! get the system & field strings for current input
     ! output console procedures
     procedure :: update_co
     procedure :: draw_co
     ! about window
     procedure :: draw_about
     ! new structure procedures
     procedure :: draw_new_struct
     ! new structure from library procedures
     procedure :: draw_new_struct_library
     ! load field
     procedure :: draw_load_field
     procedure :: block_load_field
     procedure :: run_load_field
     ! scf plot
     procedure :: update_scfplot
     procedure :: draw_scfplot
     ! edit representation
     procedure :: update_editrep
     procedure :: draw_editrep
     procedure :: block_editrep
     procedure :: run_editrep
     procedure :: draw_editrep_atoms
     procedure :: draw_editrep_bonds
     procedure :: draw_editrep_labels
     procedure :: draw_editrep_polyhedra
     procedure :: draw_editrep_unitcell
     procedure :: draw_editrep_wscell
     procedure :: draw_editrep_latvec
     procedure :: draw_editrep_surface
     procedure :: draw_editrep_skpoints
     procedure :: draw_editrep_kpath
     procedure :: draw_editrep_axes
     procedure :: draw_editrep_symelem
     procedure :: draw_editrep_text
     procedure :: draw_editrep_measure
     procedure :: draw_editrep_shapes
     procedure :: draw_editrep_planar
     procedure :: draw_editrep_legend
     procedure :: draw_editrep_scalebar
     procedure :: draw_editrep_guest
     procedure :: draw_editrep_colorbar
     procedure :: editrep_toolbar
     procedure :: objedit_hit
     procedure :: atomtool_events
     procedure :: planar_events
     procedure :: shapes_events
     procedure :: text_events
     procedure :: measure_events
     procedure :: axes_events
     procedure :: draw_editrep_isosurface
     procedure :: draw_editrep_cps
     procedure :: draw_editrep_gpaths
     ! export image
     procedure :: draw_exportimage
     ! save structure as
     procedure :: draw_saveas
     ! save multiple structures
     procedure :: draw_save_multiple
     ! extract cluster as molecule
     procedure :: draw_extract
     procedure :: draw_rattle
     procedure :: block_rattle
     procedure :: run_rattle
     ! vibrations
     procedure :: draw_vibrations
     procedure :: draw_mo
     procedure :: block_mo
     procedure :: run_mo
     ! dynamics
     procedure :: draw_dynamics
     ! crystal voids
     procedure :: draw_voids
     procedure :: block_voids
     procedure :: run_voids
     ! help
     procedure :: draw_help
     ! k-point grid
     procedure :: draw_kpoints
     ! compare structures
     procedure :: draw_compare
     procedure :: block_compare
     procedure :: run_compare
     procedure :: compare_free_texture
     procedure :: draw_powder
     procedure :: block_powder
     procedure :: run_powder
     procedure :: draw_environ
     ! critical points
     procedure :: draw_cp
     procedure :: block_cp
     procedure :: run_cp_pending
     procedure :: clear_cp_hover
     procedure :: draw_gpaths
     procedure :: block_gpaths
     procedure :: run_gpaths
     procedure :: clear_gpaths_hover
     ! point properties
     procedure :: draw_point
     procedure :: draw_line
     procedure :: draw_cube
     procedure :: block_cube
     procedure :: run_cube
     ! STM image
     procedure :: draw_stm
     procedure :: block_stm
     procedure :: run_stm
     ! sigma-holes
     procedure :: draw_sigmahole
     procedure :: block_sigmahole
     procedure :: run_sigmahole
     ! atomic properties
     procedure :: draw_atprop
     procedure :: block_atprop
     procedure :: run_atprop
     ! NCI plot
     procedure :: draw_nci
     procedure :: block_nci
     procedure :: run_nci
     procedure :: end_nci
     procedure :: end_voids
     procedure :: draw_editrep_slice
     procedure :: plane_free_texture
     ! blocking jobs (gui_main%pending_block_window)
     procedure :: request_block => window_request_block
     procedure :: block_draw => window_block_draw
     procedure :: block_run => window_block_run
     ! selection
     procedure :: draw_display
     ! water cluster demonstration
     procedure :: draw_water_cluster
     ! metal melting demonstration
     procedure :: draw_melting
     ! geometry
     procedure :: draw_geometry
     ! preferences
     procedure :: draw_preferences
     ! builder window
     procedure :: draw_builder
     procedure :: edit_stop
     procedure :: edit_revert
  end type window
  public :: window

  ! the window stack and named windows
  integer, public :: nwin
  type(window), allocatable, target, public :: win(:)
  integer, public :: iwin_tree
  integer, public :: iwin_console_input
  integer, public :: iwin_console_output
  integer, public :: iwin_view
  integer, public :: iwin_about
  integer, public :: iwin_help = 0
  public :: windows_init
  public :: help_open
  public :: view_target_window
  public :: vm_is_forcedpick
  public :: vm_is_owned
  public :: vm_exits_on_empty
  public :: draw_ff_backend_combo
  public :: draw_ff_eam_potential
  public :: paste_clipboard_fragment

  ! window types
  integer, parameter, public :: wintype_tree = 1
  integer, parameter, public :: wintype_view = 2
  integer, parameter, public :: wintype_console_input = 3
  integer, parameter, public :: wintype_console_output = 4
  integer, parameter, public :: wintype_dialog = 5
  integer, parameter, public :: wintype_new_struct = 6
  integer, parameter, public :: wintype_new_struct_library = 7
  integer, parameter, public :: wintype_load_field = 8
  integer, parameter, public :: wintype_scfplot = 9
  integer, parameter, public :: wintype_editrep = 10
  integer, parameter, public :: wintype_exportimage = 11
  integer, parameter, public :: wintype_vibrations = 12
  integer, parameter, public :: wintype_about = 13
  integer, parameter, public :: wintype_preferences = 14
  integer, parameter, public :: wintype_treeplot = 15
  integer, parameter, public :: wintype_geometry = 16
  integer, parameter, public :: wintype_builder = 17
  integer, parameter, public :: wintype_dynamics = 18
  integer, parameter, public :: wintype_water_cluster = 19
  integer, parameter, public :: wintype_saveas = 20
  integer, parameter, public :: wintype_extract = 21
  integer, parameter, public :: wintype_rattle = 22
  integer, parameter, public :: wintype_save_multiple = 23
  integer, parameter, public :: wintype_mo = 24
  integer, parameter, public :: wintype_voids = 25
  integer, parameter, public :: wintype_display = 26
  integer, parameter, public :: wintype_melting = 27
  integer, parameter, public :: wintype_cp = 28
  integer, parameter, public :: wintype_gpaths = 29
  integer, parameter, public :: wintype_point = 30
  integer, parameter, public :: wintype_line = 31
  ! 32: unused (was the plane map window)
  integer, parameter, public :: wintype_cube = 33
  integer, parameter, public :: wintype_kpoints = 34
  integer, parameter, public :: wintype_nci = 35
  integer, parameter, public :: wintype_help = 36
  integer, parameter, public :: wintype_environ = 37
  integer, parameter, public :: wintype_compare = 38
  integer, parameter, public :: wintype_powder = 39
  integer, parameter, public :: wintype_stm = 40
  integer, parameter, public :: wintype_atprop = 41
  integer, parameter, public :: wintype_sigmahole = 42

  ! window purposes
  integer, parameter, public :: wpurp_unknown = 0
  integer, parameter, public :: wpurp_dialog_openfiles = 1
  integer, parameter, public :: wpurp_dialog_savelogfile = 2
  integer, parameter, public :: wpurp_dialog_openlibraryfile = 3
  integer, parameter, public :: wpurp_dialog_openfieldfile = 4
  integer, parameter, public :: wpurp_dialog_openonefilemodal = 5
  integer, parameter, public :: wpurp_dialog_saveimagefile = 6
  integer, parameter, public :: wpurp_dialog_openvibfile = 7
  integer, parameter, public :: wpurp_view_main = 8
  integer, parameter, public :: wpurp_view_alternate = 9
  integer, parameter, public :: wpurp_dialog_savefile = 10
  integer, parameter, public :: wpurp_dialog_selectdir = 11
  integer, parameter, public :: wpurp_dialog_savecpfile = 12
  integer, parameter, public :: wpurp_dialog_savetablefile = 13
  integer, parameter, public :: wpurp_dialog_savescenefile = 14
  integer, parameter, public :: wpurp_dialog_saveobjfile = 15
  integer, parameter, public :: wpurp_dialog_savetextfile = 16
  integer, parameter, public :: wpurp_dialog_savemapfile = 17
  integer, parameter, public :: wpurp_dialog_savegridfile = 18
  integer, parameter, public :: wpurp_dialog_savencifiles = 19
  integer, parameter, public :: wpurp_dialog_savestmfiles = 20
  integer, parameter, public :: wpurp_dialog_openfieldfiles = 21
  ! largest size of the font atlas glyphs of an image for print (pixels; ipPrintContextCreate)
  real(c_float), parameter :: print_bakemax = 128._c_float

  ! An image of a plot drawn in a print context, for the windows that
  ! export their plots (print_image_start/next/finish):
  !   call print_image_start(pj,szmap,scale)
  !   do while (print_image_next(pj))
  !      (draw the plot, for print)
  !   end do
  !   call print_image_finish(pj,file,what,errmsg[,okmsg])
  type print_job
     type(c_ptr) :: pc = c_null_ptr ! the print context
     type(c_ptr) :: dd = c_null_ptr ! draw data of its last frame
     real(c_float) :: wsz(2) = 0._c_float ! size of its window (pixels of the GUI)
     integer(c_int) :: npix(2) = 0 ! size of the image (pixels)
     integer :: frame = 0 ! frames begun
     logical :: open = .false. ! a frame is begun and not ended
  end type print_job

  ! dialog token: the EAM potential file chosen with the Browse button of
  ! draw_ff_eam_potential (any window that draws the picker may receive it)
  integer, parameter, public :: itoken_eamfile = 901

  ! column ids for the table in the tree widget
  integer(c_int), parameter, public :: ic_tree_closebutton = 0
  integer(c_int), parameter, public :: ic_tree_expandbutton = 1
  integer(c_int), parameter, public :: ic_tree_id = 2
  integer(c_int), parameter, public :: ic_tree_format = 3
  integer(c_int), parameter, public :: ic_tree_props = 4
  integer(c_int), parameter, public :: ic_tree_name = 5
  integer(c_int), parameter, public :: ic_tree_spg = 6
  integer(c_int), parameter, public :: ic_tree_v = 7
  integer(c_int), parameter, public :: ic_tree_vmol = 8
  integer(c_int), parameter, public :: ic_tree_nneq = 9
  integer(c_int), parameter, public :: ic_tree_ncel = 10
  integer(c_int), parameter, public :: ic_tree_nmol = 11
  integer(c_int), parameter, public :: ic_tree_zprime = 12
  integer(c_int), parameter, public :: ic_tree_a = 13
  integer(c_int), parameter, public :: ic_tree_b = 14
  integer(c_int), parameter, public :: ic_tree_c = 15
  integer(c_int), parameter, public :: ic_tree_alpha = 16
  integer(c_int), parameter, public :: ic_tree_beta = 17
  integer(c_int), parameter, public :: ic_tree_gamma = 18
  integer(c_int), parameter, public :: ic_tree_e = 19
  integer(c_int), parameter, public :: ic_tree_emol = 20
  integer(c_int), parameter, public :: ic_tree_p = 21
  integer(c_int), parameter, public :: ic_tree_NUMCOLUMNS = 22 ! keep up to date

  ! routines to manipulate the window stack
  public :: stack_realloc_maybe
  public :: stack_create_window
  public :: mo_cache_keep_after_reload
  public :: okfile_default
  public :: okfile_save_dir
  public :: regenerate_window_pointers
  public :: objedit_cancel_views
  public :: objedit_busy
  public :: why_if
  public :: why_sys
  public :: atoms_moving
  public :: read_output_uout
  public :: fill_input_ci

  !xx! Interfaces
  interface
     !xx! proc submodule !xx!
     module subroutine pairpick_arm(pp)
       class(pairpick), intent(inout) :: pp
     end subroutine pairpick_arm
     module subroutine pairpick_stage(pp,idx)
       class(pairpick), intent(inout) :: pp
       integer, intent(in) :: idx(4)
     end subroutine pairpick_stage
     module subroutine pairpick_clear(pp)
       class(pairpick), intent(inout) :: pp
     end subroutine pairpick_clear
     pure module function pairpick_is_staged(pp)
       class(pairpick), intent(in) :: pp
       logical :: pairpick_is_staged
     end function pairpick_is_staged
     pure module function pairpick_is_stale(pp,timelastchange)
       class(pairpick), intent(in) :: pp
       real*8, intent(in) :: timelastchange
       logical :: pairpick_is_stale
     end function pairpick_is_stale
     pure module function pairpick_same(pp,idx)
       class(pairpick), intent(in) :: pp
       integer, intent(in) :: idx(4)
       logical :: pairpick_same
     end function pairpick_same
     module subroutine mo_cache_sync(c,isys,r,forcebuild)
       class(mo_cache_state), intent(inout) :: c
       integer, intent(in) :: isys
       type(representation), intent(inout) :: r
       logical, intent(inout) :: forcebuild
     end subroutine mo_cache_sync
     pure module function mo_cache_iscached(c,imo) result(ok)
       class(mo_cache_state), intent(in) :: c
       integer, intent(in) :: imo
       logical :: ok
     end function mo_cache_iscached
     pure module function vm_is_forcedpick(mode)
       integer, intent(in) :: mode
       logical :: vm_is_forcedpick
     end function vm_is_forcedpick
     pure module function vm_is_owned(mode)
       integer, intent(in) :: mode
       logical :: vm_is_owned
     end function vm_is_owned
     pure module function vm_exits_on_empty(mode)
       integer, intent(in) :: mode
       logical :: vm_exits_on_empty
     end function vm_exits_on_empty
     module function atom_view_rgb(iview,isys,itype,iat,rgb) result(have)
       integer, intent(in) :: iview, isys, itype, iat
       real(c_float), intent(out) :: rgb(3)
       logical :: have
     end function atom_view_rgb
     module function cp_view_rgb(iview,isys,ifield,icp,rgb) result(have)
       integer, intent(in) :: iview, isys, ifield, icp
       real(c_float), intent(out) :: rgb(3)
       logical :: have
     end function cp_view_rgb
     module subroutine cp_badge(iview,isys,ifield,icp,str)
       integer, intent(in) :: iview, isys, ifield, icp
       character(len=*), intent(in) :: str
     end subroutine cp_badge
     module subroutine atom_badge(iview,isys,iat,itype,str)
       integer, intent(in) :: iview, isys, iat, itype
       character(len=*), intent(in) :: str
     end subroutine atom_badge
     module subroutine cp_atom_badge(iview,isys,ifield,icp,cell,id,lvec)
       integer, intent(in) :: iview, isys, ifield, icp
       logical, intent(in) :: cell
       character(len=*), intent(in) :: id
       integer, intent(in), optional :: lvec(3)
     end subroutine cp_atom_badge
     module function lvec_str(l) result(str)
       integer, intent(in) :: l(3)
       character(len=:), allocatable :: str
     end function lvec_str
     module function anchor_label(isys,idx,notset,species,stamp) result(s)
       integer, intent(in) :: isys
       integer(c_int), intent(in) :: idx(4)
       character(len=*), intent(in) :: notset
       logical, intent(in), optional :: species
       integer*8, intent(in), optional :: stamp
       character(len=:), allocatable :: s
     end function anchor_label
     module function draw_anchor_button(iview,isys,idx,strid,sameline,disabled,inert,lbl,stamp)&
        result(pressed)
       integer, intent(in) :: iview, isys
       integer(c_int), intent(in) :: idx(4)
       character(len=*), intent(in) :: strid
       logical, intent(in), optional :: sameline, disabled, inert
       character(len=:), allocatable, intent(out), optional :: lbl
       integer*8, intent(in), optional :: stamp
       logical :: pressed
     end function draw_anchor_button
     module function view_target_window(strict)
       logical, intent(in), optional :: strict
       integer :: view_target_window
     end function view_target_window
     module subroutine windows_init()
     end subroutine windows_init
     module subroutine stack_realloc_maybe()
     end subroutine stack_realloc_maybe
     module function stack_create_window(type,isopen,purpose,isys,irep,idparent,itoken,permanent,orraise,&
        dialog_filter,dialog_title)
       integer, intent(in) :: type
       logical, intent(in) :: isopen
       integer, intent(in), optional :: purpose
       integer, intent(in), optional :: isys
       integer, intent(in), optional :: irep
       integer, intent(in), optional :: idparent
       integer, intent(in), optional :: itoken
       logical, intent(in), optional :: permanent
       integer, intent(in), optional :: orraise
       character(len=*,kind=c_char), intent(in), optional :: dialog_filter
       character(len=*,kind=c_char), intent(in), optional :: dialog_title
       integer :: stack_create_window
     end function stack_create_window
     module subroutine okfile_warn_overwrite(w)
       class(window), intent(inout) :: w
     end subroutine okfile_warn_overwrite
     module subroutine table_write_begin(w,tid,req,clipper)
       class(window), intent(inout), target :: w
       integer, intent(in) :: tid, req
       type(c_ptr), intent(in), optional :: clipper
     end subroutine table_write_begin
     module function table_title(what,isys) result(str)
       character(len=*), intent(in) :: what
       integer, intent(in) :: isys
       character(len=:), allocatable :: str
     end function table_title
     module subroutine table_write_end(w,tid,title)
       class(window), intent(inout), target :: w
       integer, intent(in) :: tid
       character(len=*), intent(in) :: title
     end subroutine table_write_end
     module subroutine table_write_cancel(w)
       class(window), intent(inout), target :: w
     end subroutine table_write_cancel
     module function okfile_default(isys,defname,ext,uselastdir) result(file)
       integer, intent(in) :: isys
       character(len=*), intent(in) :: defname
       character(len=*), intent(in) :: ext
       logical, intent(in), optional :: uselastdir
       character(kind=c_char,len=:), allocatable :: file
     end function okfile_default
     module subroutine okfile_save_dir(file)
       character(len=*), intent(in) :: file
     end subroutine okfile_save_dir
     module subroutine build_write_format_combo()
     end subroutine build_write_format_combo
     module subroutine regenerate_window_pointers()
     end subroutine regenerate_window_pointers
     module subroutine objedit_cancel_views(isys)
       integer, intent(in) :: isys
     end subroutine objedit_cancel_views
     module function objedit_busy(isys) result(busy)
       integer, intent(in) :: isys
       logical :: busy
     end function objedit_busy
     module function why_if(cond,a,b) result(why)
       logical, intent(in) :: cond
       character(len=*), intent(in) :: a, b
       character(len=:), allocatable :: why
     end function why_if
     module function why_sys(isys,none) result(why)
       integer, intent(in) :: isys
       character(len=*), intent(in) :: none
       character(len=:), allocatable :: why
     end function why_sys
     module function view_real(iview) result(ok)
       integer, intent(in) :: iview
       logical :: ok
     end function view_real
     module function cost_measure_ok(isys) result(ok)
       integer, intent(in) :: isys
       logical :: ok
     end function cost_measure_ok
     module function field_cost_auto(isys,ifield,request) result(secs)
       use types, only: field_evaluation_avail
       integer, intent(in) :: isys, ifield
       type(field_evaluation_avail), intent(in) :: request
       real*8 :: secs
     end function field_cost_auto
     module function atoms_moving(isys) result(moving)
       integer, intent(in) :: isys
       logical :: moving
     end function atoms_moving
     module function demo_owns_system(w,level) result(ok)
       class(window), intent(in) :: w
       integer, intent(in), optional :: level
       logical :: ok
     end function demo_owns_system
     module subroutine window_init(w,type,isopen,id,purpose,isys,irep,idparent,itoken,dialog_filter,&
        dialog_title)
       class(window), intent(inout), target :: w
       integer, intent(in) :: type
       logical, intent(in) :: isopen
       integer, intent(in) :: id
       integer, intent(in), optional :: purpose
       integer, intent(in), optional :: isys
       integer, intent(in), optional :: irep
       integer, intent(in), optional :: idparent
       integer, intent(in), optional :: itoken
       character(len=*,kind=c_char), intent(in), optional :: dialog_filter
       character(len=*,kind=c_char), intent(in), optional :: dialog_title
     end subroutine window_init
     module subroutine window_end(w)
       class(window), intent(inout), target :: w
     end subroutine window_end
     module subroutine window_drop_caches(w)
       class(window), intent(inout) :: w
     end subroutine window_drop_caches
     module function window_focused(w)
       class(window), intent(inout) :: w
       logical :: window_focused
     end function window_focused
     module function window_parent(w) result(ip)
       class(window), intent(in) :: w
       integer :: ip
     end function window_parent
     module function window_anchor_view(w) result(iview)
       class(window), intent(in) :: w
       integer :: iview
     end function window_anchor_view
     module function window_anchor(w,iview,isys,changed) result(ok)
       class(window), intent(inout) :: w
       integer, intent(out) :: iview
       integer, intent(out) :: isys
       logical, intent(out) :: changed
       logical :: ok
     end function window_anchor
     module subroutine window_retarget(w,isys)
       class(window), intent(inout) :: w
       integer, intent(in) :: isys
     end subroutine window_retarget
     module subroutine window_draw(w)
       class(window), intent(inout), target :: w
     end subroutine window_draw
     module subroutine print_image_size(szmap,scale,wsz,xs,npix)
       real(c_float), intent(in) :: szmap(2), scale
       real(c_float), intent(out) :: wsz(2), xs
       integer(c_int), intent(out) :: npix(2)
     end subroutine print_image_size
     module subroutine print_image_start(pj,szmap,scale)
       type(print_job), intent(out) :: pj
       real(c_float), intent(in) :: szmap(2), scale
     end subroutine print_image_start
     module function print_image_next(pj) result(more)
       type(print_job), intent(inout) :: pj
       logical :: more
     end function print_image_next
     module subroutine print_image_finish(pj,file,what,errmsg,okmsg)
       type(print_job), intent(inout) :: pj
       character(len=*), intent(in) :: file, what
       character(len=:), allocatable, intent(inout) :: errmsg
       character(len=:), allocatable, intent(inout), optional :: okmsg
     end subroutine print_image_finish
     module function quantity_form(isys,isexpr,fref,nti,expr,exprerr,sfx,place,pts,ttshown,fieldw) result(changed)
       integer, intent(in) :: isys
       logical, intent(inout) :: isexpr
       type(field_ref), intent(inout) :: fref
       integer, intent(inout) :: nti
       character(len=*), intent(inout) :: expr, exprerr
       character(len=*), intent(in) :: sfx, place, pts
       logical, intent(inout) :: ttshown
       integer, intent(in), optional :: fieldw
       logical :: changed
     end function quantity_form
     module function quantity_combo(strid,isys,ifield,nti,ttshown,sameline) result(changed)
       character(len=*), intent(in) :: strid
       integer, intent(in) :: isys, ifield
       integer, intent(inout) :: nti
       logical, intent(inout) :: ttshown
       logical, intent(in), optional :: sameline
       logical :: changed
     end function quantity_combo
     !xx! tree submodule !xx!
     module subroutine draw_tree(w)
       class(window), intent(inout), target :: w
     end subroutine draw_tree

     module subroutine remap_tree(w)
       class(window), intent(inout) :: w
     end subroutine remap_tree
     module subroutine sort_tree(w)
       class(window), intent(inout) :: w
     end subroutine sort_tree
     module subroutine reassign_tree(w,cfilter)
       class(window), intent(inout) :: w
       type(c_ptr), intent(inout) :: cfilter
     end subroutine reassign_tree
     module subroutine select_system_tree(w,idx)
       class(window), intent(inout) :: w
       integer, intent(in) :: idx
     end subroutine select_system_tree
     module function tree_nselected()
       integer :: tree_nselected
     end function tree_nselected
     module subroutine tree_system_list(idx,onlyselected)
       integer, allocatable, intent(inout) :: idx(:)
       logical, intent(in) :: onlyselected
     end subroutine tree_system_list
     module subroutine tree_select_systems(idx)
       integer, intent(in) :: idx(:)
     end subroutine tree_select_systems
     !xx! treeplot submodule !xx!
     module subroutine draw_treeplot(w)
       class(window), intent(inout), target :: w
     end subroutine draw_treeplot
     !xx! view submodule !xx!
     module subroutine draw_view(w)
       class(window), intent(inout), target :: w
     end subroutine draw_view
     module subroutine create_texture_view(w,atex)
       class(window), intent(inout), target :: w
       integer, intent(in) :: atex
     end subroutine create_texture_view
     module subroutine delete_texture_view(w)
       class(window), intent(inout), target :: w
     end subroutine delete_texture_view
     module subroutine select_view(w,isys)
       class(window), intent(inout), target :: w
       integer, intent(in) :: isys
     end subroutine select_view
     module subroutine view_set_kspace(w,kspace)
       class(window), intent(inout), target :: w
       logical, intent(in) :: kspace
     end subroutine view_set_kspace
     module subroutine add_rep_and_edit(w,itype,flavor,ifield,irep,reuse)
       class(window), intent(inout), target :: w
       integer, intent(in) :: itype, flavor
       integer, intent(in), optional :: ifield
       integer, intent(out), optional :: irep
       logical, intent(in), optional :: reuse
     end subroutine add_rep_and_edit
     module subroutine annot_set_tool(w,itype,itool,irep)
       class(window), intent(inout), target :: w
       integer, intent(in) :: itype, itool, irep
     end subroutine annot_set_tool
     module subroutine annot_edit_object(w,focustext)
       class(window), intent(inout), target :: w
       logical, intent(in), optional :: focustext
     end subroutine annot_edit_object
     module subroutine viewmode_set_mode(w,okmods)
       class(window), intent(inout), target :: w
       logical, intent(in) :: okmods
     end subroutine viewmode_set_mode
     module subroutine viewmode_set_forced(w,mode,message,idcaller,acceptempty,latonly,kspace,keepempty)
       class(window), intent(inout), target :: w
       integer, intent(in) :: mode
       character(len=*), intent(in), optional :: message
       integer, intent(in) :: idcaller
       logical, intent(in), optional :: acceptempty
       logical, intent(in), optional :: latonly
       logical, intent(in), optional :: keepempty
       logical, intent(in), optional :: kspace
     end subroutine viewmode_set_forced
     module subroutine viewmode_exit_forced(w)
       class(window), intent(inout), target :: w
     end subroutine viewmode_exit_forced
     module function viewmode_owner_is(w,idcaller) result(ok)
       class(window), intent(in) :: w
       integer, intent(in) :: idcaller
       logical :: ok
     end function viewmode_owner_is
     module subroutine viewmode_release_forced(w,idcaller,mode)
       class(window), intent(inout), target :: w
       integer, intent(in) :: idcaller
       integer, intent(in), optional :: mode
     end subroutine viewmode_release_forced
     module subroutine viewmode_bar_display(w)
       class(window), intent(inout), target :: w
     end subroutine viewmode_bar_display
     module subroutine viewmode_text(w,mode,hint,descr,picklbl,altlbl)
       class(window), intent(in) :: w
       integer, intent(in) :: mode
       character(len=:), allocatable, intent(out) :: hint, descr, picklbl, altlbl
     end subroutine viewmode_text
     module subroutine viewmode_icon(mode,itex,fallback)
       integer, intent(in) :: mode
       integer(c_int), intent(out) :: itex
       character(len=:), allocatable, intent(out), optional :: fallback
     end subroutine viewmode_icon
     module function viewmode_activate_picking(w,hover)
       class(window), intent(inout), target :: w
       logical, intent(in) :: hover
       logical :: viewmode_activate_picking
     end function viewmode_activate_picking
     module subroutine viewmode_process_events(w,hover)
       class(window), intent(inout), target :: w
       logical, intent(in) :: hover
     end subroutine viewmode_process_events
     module subroutine draw_cursor_overlay(w,idx)
       class(window), intent(inout), target :: w
       integer(c_int), intent(in) :: idx(5)
     end subroutine draw_cursor_overlay
     module subroutine mousepos_to_texpos(w,pos)
       class(window), intent(inout), target :: w
       type(ImVec2), intent(inout) :: pos
     end subroutine mousepos_to_texpos
     module subroutine texpos_to_mousepos(w,pos)
       class(window), intent(inout), target :: w
       type(ImVec2), intent(inout) :: pos
     end subroutine texpos_to_mousepos
     module subroutine getpixel(w,pos,depth,rgba)
       class(window), intent(inout), target :: w
       type(ImVec2), intent(inout) :: pos
       real(c_float), intent(out), optional :: depth
       real(c_float), intent(out), optional :: rgba(4)
     end subroutine getpixel
     module subroutine view_to_texpos(w,pos)
       class(window), intent(inout), target :: w
       real(c_float), intent(inout) :: pos(3)
     end subroutine view_to_texpos
     module subroutine texpos_to_view(w,pos)
       class(window), intent(inout), target :: w
       real(c_float), intent(inout) :: pos(3)
     end subroutine texpos_to_view
     module subroutine world_to_texpos(w,pos)
       class(window), intent(inout), target :: w
       real(c_float), intent(inout) :: pos(3)
     end subroutine world_to_texpos
     module subroutine texpos_to_world(w,pos)
       class(window), intent(inout), target :: w
       real(c_float), intent(inout) :: pos(3)
     end subroutine texpos_to_world
     module subroutine export_to_image(w,file,fformat,nsample,npixel,transparentbg,&
        exportview,jpgquality,errmsg)
       class(window), intent(inout), target :: w
       character(kind=c_char,len=*), intent(in) :: file
       character(kind=c_char,len=*), intent(in) :: fformat
       integer(c_int), intent(in) :: nsample, jpgquality, npixel
       logical, intent(in) :: exportview, transparentbg
       character(kind=c_char,len=:), allocatable, intent(inout) :: errmsg
     end subroutine export_to_image
     module subroutine export_to_png_simple(w)
       class(window), intent(inout), target :: w
     end subroutine export_to_png_simple
     module subroutine view_click_frame(iview,xpos,x0,ok,rcam)
       integer, intent(in) :: iview
       real(c_float), intent(in) :: xpos(2)
       real*8, intent(out) :: x0(3)
       logical, intent(out) :: ok
       real*8, intent(out), optional :: rcam(3,3)
     end subroutine view_click_frame
     module subroutine view_texpos_to_winfrac(iview,xpos,winfrac)
       integer, intent(in) :: iview
       real(c_float), intent(in) :: xpos(2)
       real*8, intent(out) :: winfrac(2)
     end subroutine view_texpos_to_winfrac
     module subroutine view_pick_point(iview,isys,xc,ok)
       integer, intent(in) :: iview
       integer, intent(in) :: isys
       real*8, intent(out) :: xc(3)
       logical, intent(out) :: ok
     end subroutine view_pick_point
     module subroutine view_hover_point(iview,isys,xc,iat,ok)
       integer, intent(in) :: iview
       integer, intent(in) :: isys
       real*8, intent(out) :: xc(3)
       integer, intent(out) :: iat
       logical, intent(out) :: ok
     end subroutine view_hover_point
     module subroutine view_pick_result(iview,idcaller,isys,pick,istat,xc,cpidx,latidx,kpidx,atidx)
       integer, intent(in) :: iview
       integer, intent(in) :: idcaller
       integer, intent(in) :: isys
       type(pairpick), intent(in) :: pick
       integer, intent(out) :: istat
       real*8, intent(out) :: xc(3)
       integer, intent(out), optional :: cpidx(5)
       integer, intent(out), optional :: latidx(4)
       integer, intent(out), optional :: kpidx(2)
       integer, intent(out), optional :: atidx(4)
     end subroutine view_pick_result
     module function skp_point(isys,kpidx,x,lbl) result(ok)
       integer, intent(in) :: isys
       integer(c_int), intent(in) :: kpidx(2)
       real*8, intent(out) :: x(3)
       character(len=*), intent(out), optional :: lbl
       logical :: ok
     end function skp_point
     module subroutine view_pick_winfrac(iview,idcaller,istat,winfrac)
       integer, intent(in) :: iview
       integer, intent(in) :: idcaller
       integer, intent(out) :: istat
       real*8, intent(inout) :: winfrac(2)
     end subroutine view_pick_winfrac
     module subroutine export_image_size(w,npixel,exportview,width,height,origin)
       class(window), intent(inout), target :: w
       integer(c_int), intent(in) :: npixel
       logical, intent(in) :: exportview
       integer, intent(out) :: width, height
       integer, intent(out), optional :: origin(2)
     end subroutine export_image_size
     !xx! view_objedit submodule !xx!
     module subroutine planar_events(w,r,inp)
       class(window), intent(inout), target :: w
       type(representation), intent(inout) :: r
       type(objedit_input), intent(inout) :: inp
     end subroutine planar_events
     module subroutine shapes_events(w,r,inp)
       class(window), intent(inout), target :: w
       type(representation), intent(inout) :: r
       type(objedit_input), intent(inout) :: inp
     end subroutine shapes_events
     module subroutine text_events(w,r,inp)
       class(window), intent(inout), target :: w
       type(representation), intent(inout) :: r
       type(objedit_input), intent(inout) :: inp
     end subroutine text_events
     module subroutine measure_events(w,r,inp)
       class(window), intent(inout), target :: w
       type(representation), intent(inout) :: r
       type(objedit_input), intent(inout) :: inp
     end subroutine measure_events
     module subroutine axes_events(w,r,inp)
       class(window), intent(inout), target :: w
       type(representation), intent(inout) :: r
       type(objedit_input), intent(inout) :: inp
     end subroutine axes_events
     module subroutine atomtool_events(w,inp)
       class(window), intent(inout), target :: w
       type(objedit_input), intent(inout) :: inp
     end subroutine atomtool_events
     module function objedit_hit(w,r,inp) result(ok)
       class(window), intent(inout), target :: w
       type(representation), intent(in) :: r
       type(objedit_input), intent(in) :: inp
       logical :: ok
     end function objedit_hit
     !xx! dialog submodule !xx!
     module subroutine draw_dialog(w)
       class(window), intent(inout), target :: w
     end subroutine draw_dialog
     !xx! ci submodule !xx!
     module subroutine draw_ci(w)
       class(window), intent(inout), target :: w
     end subroutine draw_ci
     module subroutine run_commands_ci(w)
       class(window), intent(inout), target :: w
     end subroutine run_commands_ci
     module subroutine block_gui_ci(w,allsys)
       class(window), intent(inout), target :: w
       logical, intent(in) :: allsys
     end subroutine block_gui_ci
     module subroutine get_input_details_ci(w,csystem,cfield)
       class(window), intent(inout), target :: w
       character(len=:), allocatable, intent(inout) :: csystem, cfield
     end subroutine get_input_details_ci
     module subroutine fill_input_ci(str)
       character(len=*), intent(in) :: str
     end subroutine fill_input_ci
     !xx! co submodule !xx!
     module subroutine update_co(w)
       class(window), intent(inout), target :: w
     end subroutine update_co
     module subroutine draw_co(w)
       class(window), intent(inout), target :: w
     end subroutine draw_co
     module function read_output_uout(iscom,cominfo)
       logical, intent(in) :: iscom
       character*(*), intent(in), optional :: cominfo
       logical :: read_output_uout
     end function read_output_uout
     !xx! about submodule !xx!
     module subroutine draw_about(w)
       class(window), intent(inout), target :: w
     end subroutine draw_about
     !xx! preferences submodule !xx!
     module subroutine draw_preferences(w)
       class(window), intent(inout), target :: w
     end subroutine draw_preferences
     !xx! new_struct submodule !xx!
     module subroutine draw_new_struct(w)
       class(window), intent(inout), target :: w
     end subroutine draw_new_struct
     !xx! new_struct_library submodule !xx!
     module subroutine draw_new_struct_library(w)
       class(window), intent(inout), target :: w
     end subroutine draw_new_struct_library
     !xx! load_field submodule !xx!
     module subroutine draw_load_field(w)
       class(window), intent(inout), target :: w
     end subroutine draw_load_field
     module subroutine block_load_field(w)
       class(window), intent(inout), target :: w
     end subroutine block_load_field
     module subroutine run_load_field(w)
       class(window), intent(inout), target :: w
     end subroutine run_load_field
     !xx! scfplot submodule !xx!
     module subroutine update_scfplot(w)
       class(window), intent(inout), target :: w
     end subroutine update_scfplot
     module subroutine draw_scfplot(w)
       class(window), intent(inout), target :: w
     end subroutine draw_scfplot
     !xx! editrep submodule !xx!
     module function atom_table_widget(isys,itype,typechanged,ihighlight,highlight_type,shown,rgb,rad,&
        shift) result(changed)
       integer, intent(in) :: isys
       integer, intent(inout) :: itype
       logical, intent(out) :: typechanged
       integer, intent(inout) :: ihighlight
       integer, intent(inout) :: highlight_type
       logical, intent(inout), optional :: shown(:)
       real(c_float), intent(inout), optional :: rgb(:,:)
       real*8, intent(inout), optional :: rad(:)
       integer, intent(inout), optional :: shift(:,:)
       logical :: changed
     end function atom_table_widget
     module function region_form(isys,iregion,x,sec,sfx,what,ttshown,ipick,pickoff,nativeok,periodic,&
        bboxbuf) result(changed)
       integer, intent(in) :: isys
       integer, intent(inout) :: iregion
       real*8, intent(inout) :: x(3,0:3)
       type(iw_section), intent(inout) :: sec
       character(len=*), intent(in) :: sfx, what
       logical, intent(inout) :: ttshown
       integer, intent(out) :: ipick
       logical, intent(in), optional :: pickoff
       logical, intent(in), optional :: nativeok
       logical, intent(in), optional :: periodic
       real*8, intent(in), optional :: bboxbuf
       logical :: changed
     end function region_form
     module function grid_level_form(isys,ifield,iregion,box,okbox,navail,ilevel,icustom,nptscustom,&
        ptsangcustom,sec,sfx,what,ttshown,nn,capped,secs) result(changed)
       integer, intent(in) :: isys, ifield, iregion
       real*8, intent(in) :: box(3,0:3)
       logical, intent(in) :: okbox, navail
       integer, intent(inout) :: ilevel, icustom, nptscustom(3)
       real*8, intent(inout) :: ptsangcustom
       type(iw_section), intent(inout) :: sec
       character(len=*), intent(in) :: sfx, what
       logical, intent(inout) :: ttshown
       integer, intent(out) :: nn(3)
       logical, intent(out) :: capped
       real*8, intent(in) :: secs
       logical :: changed
     end function grid_level_form
     module subroutine region_show_box(iview,uid,isys,x0,v)
       integer, intent(in) :: iview
       integer*8, intent(in) :: uid
       integer, intent(in) :: isys
       real*8, intent(in) :: x0(3), v(3,3)
     end subroutine region_show_box
     module function mol_table_widget(isys,ihighlight,highlight_type,shown,tint,scale) result(changed)
       integer, intent(in) :: isys
       integer, intent(inout) :: ihighlight
       integer, intent(inout) :: highlight_type
       logical, intent(inout), optional :: shown(:)
       real(c_float), intent(inout), optional :: tint(:,:)
       real*8, intent(inout), optional :: scale(:)
       logical :: changed
     end function mol_table_widget
     module function cmass_header(isys) result(str)
       integer, intent(in) :: isys
       character(len=:), allocatable :: str
     end function cmass_header
     module function cmass_string(isys,xc) result(str)
       integer, intent(in) :: isys
       real*8, intent(in) :: xc(3)
       character(len=:), allocatable :: str
     end function cmass_string
     module subroutine update_editrep(w)
       class(window), intent(inout), target :: w
     end subroutine update_editrep
     module subroutine draw_editrep(w)
       class(window), intent(inout), target :: w
     end subroutine draw_editrep
     module subroutine block_editrep(w)
       class(window), intent(inout), target :: w
     end subroutine block_editrep
     module subroutine run_editrep(w)
       class(window), intent(inout), target :: w
     end subroutine run_editrep
     module function editrep_resolve(w) result(iview)
       class(window), intent(inout), target :: w
       integer :: iview
     end function editrep_resolve
     module function draw_editrep_atoms(w,ttshown) result(changed)
       class(window), intent(inout), target :: w
       logical, intent(inout) :: ttshown
       logical :: changed
     end function draw_editrep_atoms
     module function draw_editrep_bonds(w,ttshown) result(changed)
       class(window), intent(inout), target :: w
       logical, intent(inout) :: ttshown
       logical :: changed
     end function draw_editrep_bonds
     module function draw_editrep_labels(w,ttshown) result(changed)
       class(window), intent(inout), target :: w
       logical, intent(inout) :: ttshown
       logical :: changed
     end function draw_editrep_labels
     module function draw_editrep_polyhedra(w,ttshown) result(changed)
       class(window), intent(inout), target :: w
       logical, intent(inout) :: ttshown
       logical :: changed
     end function draw_editrep_polyhedra
     module function draw_editrep_unitcell(w,ttshown) result(changed)
       class(window), intent(inout), target :: w
       logical, intent(inout) :: ttshown
       logical :: changed
     end function draw_editrep_unitcell
     module function draw_editrep_wscell(w,ttshown) result(changed)
       class(window), intent(inout), target :: w
       logical, intent(inout) :: ttshown
       logical :: changed
     end function draw_editrep_wscell
     module function draw_editrep_latvec(w,ttshown) result(changed)
       class(window), intent(inout), target :: w
       logical, intent(inout) :: ttshown
       logical :: changed
     end function draw_editrep_latvec
     module function draw_editrep_surface(w,ttshown) result(changed)
       class(window), intent(inout), target :: w
       logical, intent(inout) :: ttshown
       logical :: changed
     end function draw_editrep_surface
     module function draw_editrep_skpoints(w,ttshown) result(changed)
       class(window), intent(inout), target :: w
       logical, intent(inout) :: ttshown
       logical :: changed
     end function draw_editrep_skpoints
     module function draw_editrep_kpath(w,ttshown) result(changed)
       class(window), intent(inout), target :: w
       logical, intent(inout) :: ttshown
       logical :: changed
     end function draw_editrep_kpath
     module function draw_editrep_axes(w,ttshown) result(changed)
       class(window), intent(inout), target :: w
       logical, intent(inout) :: ttshown
       logical :: changed
     end function draw_editrep_axes
     module function draw_editrep_symelem(w,ttshown) result(changed)
       class(window), intent(inout), target :: w
       logical, intent(inout) :: ttshown
       logical :: changed
     end function draw_editrep_symelem
     module function draw_editrep_text(w,ttshown) result(changed)
       class(window), intent(inout), target :: w
       logical, intent(inout) :: ttshown
       logical :: changed
     end function draw_editrep_text
     module function draw_editrep_measure(w,ttshown) result(changed)
       class(window), intent(inout), target :: w
       logical, intent(inout) :: ttshown
       logical :: changed
     end function draw_editrep_measure
     module function draw_editrep_shapes(w,ttshown) result(changed)
       class(window), intent(inout), target :: w
       logical, intent(inout) :: ttshown
       logical :: changed
     end function draw_editrep_shapes
     module function draw_editrep_planar(w,ttshown) result(changed)
       class(window), intent(inout), target :: w
       logical, intent(inout) :: ttshown
       logical :: changed
     end function draw_editrep_planar
     module function draw_editrep_legend(w,ttshown) result(changed)
       class(window), intent(inout), target :: w
       logical, intent(inout) :: ttshown
       logical :: changed
     end function draw_editrep_legend
     module function draw_editrep_guest(w,ttshown) result(changed)
       class(window), intent(inout), target :: w
       logical, intent(inout) :: ttshown
       logical :: changed
     end function draw_editrep_guest
     module function draw_editrep_scalebar(w,ttshown) result(changed)
       class(window), intent(inout), target :: w
       logical, intent(inout) :: ttshown
       logical :: changed
     end function draw_editrep_scalebar
     module function draw_editrep_colorbar(w,ttshown) result(changed)
       class(window), intent(inout), target :: w
       logical, intent(inout) :: ttshown
       logical :: changed
     end function draw_editrep_colorbar
     module subroutine editrep_toolbar(w,ttshown)
       class(window), intent(inout), target :: w
       logical, intent(inout) :: ttshown
     end subroutine editrep_toolbar
     module subroutine objtool_list(itype,tools,icons,falls)
       integer, intent(in) :: itype
       integer, allocatable, intent(out) :: tools(:)
       integer, allocatable, intent(out) :: icons(:)
       character(len=2), allocatable, intent(out) :: falls(:)
     end subroutine objtool_list
     module function objtool_isclick(itype,itool) result(ok)
       integer, intent(in) :: itype, itool
       logical :: ok
     end function objtool_isclick
     module function objtool_hint(itype,itool) result(str)
       integer, intent(in) :: itype, itool
       character(len=:), allocatable :: str
     end function objtool_hint
     module function objtool_prompt(itype,itool) result(str)
       integer, intent(in) :: itype, itool
       character(len=:), allocatable :: str
     end function objtool_prompt
     module function draw_editrep_cps(w,ttshown) result(changed)
       class(window), intent(inout), target :: w
       logical, intent(inout) :: ttshown
       logical :: changed
     end function draw_editrep_cps
     module function draw_editrep_gpaths(w,ttshown) result(changed)
       class(window), intent(inout), target :: w
       logical, intent(inout) :: ttshown
       logical :: changed
     end function draw_editrep_gpaths
     module function draw_editrep_isosurface(w,ttshown) result(changed)
       class(window), intent(inout), target :: w
       logical, intent(inout) :: ttshown
       logical :: changed
     end function draw_editrep_isosurface
     !xx! exportimage submodule !xx!
     module subroutine draw_exportimage(w)
       class(window), intent(inout), target :: w
     end subroutine draw_exportimage
     !xx! saveas submodule !xx!
     module subroutine draw_saveas(w)
       class(window), intent(inout), target :: w
     end subroutine draw_saveas
     !xx! save_multiple submodule !xx!
     module subroutine draw_save_multiple(w)
       class(window), intent(inout), target :: w
     end subroutine draw_save_multiple
     !xx! extract submodule !xx!
     module subroutine draw_extract(w)
       class(window), intent(inout), target :: w
     end subroutine draw_extract
     module subroutine draw_rattle(w)
       class(window), intent(inout), target :: w
     end subroutine draw_rattle
     module subroutine block_rattle(w)
       class(window), intent(inout), target :: w
     end subroutine block_rattle
     module subroutine run_rattle(w)
       class(window), intent(inout), target :: w
     end subroutine run_rattle
     !xx! voids submodule !xx!
     module subroutine draw_voids(w)
       class(window), intent(inout), target :: w
     end subroutine draw_voids
     module subroutine block_voids(w)
       class(window), intent(inout), target :: w
     end subroutine block_voids
     module subroutine run_voids(w)
       class(window), intent(inout), target :: w
     end subroutine run_voids
     !xx! help submodule !xx!
     module subroutine draw_help(w)
       class(window), intent(inout), target :: w
     end subroutine draw_help
     module subroutine help_open(key)
       character(len=*), intent(in) :: key
     end subroutine help_open
     module function window_help_topic(w) result(key)
       class(window), intent(in) :: w
       character(len=:), allocatable :: key
     end function window_help_topic
     module function help_topic_cites(key) result(ids)
       character(len=*), intent(in) :: key
       integer, allocatable :: ids(:)
     end function help_topic_cites
     !xx! kpoints submodule !xx!
     module subroutine draw_kpoints(w)
       class(window), intent(inout), target :: w
     end subroutine draw_kpoints
     !xx! compare submodule !xx!
     module subroutine draw_compare(w)
       class(window), intent(inout), target :: w
     end subroutine draw_compare
     module subroutine block_compare(w)
       class(window), intent(inout), target :: w
     end subroutine block_compare
     module subroutine run_compare(w)
       class(window), intent(inout), target :: w
     end subroutine run_compare
     module subroutine compare_free_texture(w)
       class(window), intent(inout), target :: w
     end subroutine compare_free_texture
     module subroutine compare_take_patterns(uidpw,idpat,keep)
       integer*8, intent(in) :: uidpw
       integer, intent(in) :: idpat(:)
       logical, intent(in) :: keep
     end subroutine compare_take_patterns
     !xx! powder submodule !xx!
     module subroutine draw_powder(w)
       class(window), intent(inout), target :: w
     end subroutine draw_powder
     module subroutine block_powder(w)
       class(window), intent(inout), target :: w
     end subroutine block_powder
     module subroutine run_powder(w)
       class(window), intent(inout), target :: w
     end subroutine run_powder
     module function powder_pattern_haspeaks(p) result(haspeaks)
       type(powder_pattern), intent(in) :: p
       logical :: haspeaks
     end function powder_pattern_haspeaks
     module subroutine powder_pattern_peaks(p,pk)
       type(powder_pattern), intent(in) :: p
       type(xrpd_peaklist), intent(out) :: pk
     end subroutine powder_pattern_peaks
     module subroutine powder_pattern_profile(p,x,y)
       type(powder_pattern), intent(in) :: p
       real*8, allocatable, intent(out) :: x(:), y(:)
     end subroutine powder_pattern_profile
     module subroutine powder_ask_patterns()
     end subroutine powder_ask_patterns
     module subroutine powder_show_system(sref,ref,uidpw,idpat,lambda,fpol,th2)
       type(sys_ref), intent(in) :: sref, ref
       integer*8, intent(in) :: uidpw
       integer, intent(in) :: idpat
       real*8, intent(in) :: lambda, fpol, th2(2)
     end subroutine powder_show_system
     module function powder_dialog_open() result(isopen)
       logical :: isopen
     end function powder_dialog_open
     !xx! environ submodule !xx!
     module subroutine draw_environ(w)
       class(window), intent(inout), target :: w
     end subroutine draw_environ
     module function window_request_block(w) result(ok)
       class(window), intent(inout), target :: w
       logical :: ok
     end function window_request_block
     module subroutine window_block_draw(w)
       class(window), intent(inout), target :: w
     end subroutine window_block_draw
     module subroutine window_block_run(w)
       class(window), intent(inout), target :: w
     end subroutine window_block_run
     !xx! cp submodule !xx!
     module subroutine draw_cp(w)
       class(window), intent(inout), target :: w
     end subroutine draw_cp
     module subroutine block_cp(w)
       class(window), intent(inout), target :: w
     end subroutine block_cp
     module subroutine run_cp_pending(w)
       class(window), intent(inout), target :: w
     end subroutine run_cp_pending
     module subroutine clear_cp_hover(w)
       class(window), intent(inout), target :: w
     end subroutine clear_cp_hover
     module subroutine clear_cp_data(isys,ifield)
       integer, intent(in) :: isys, ifield
     end subroutine clear_cp_data
     module function form_coords(isys,xc) result(x)
       integer, intent(in) :: isys
       real*8, intent(in) :: xc(3)
       real*8 :: x(3)
     end function form_coords
     module function form_to_cart(isys,x) result(xc)
       integer, intent(in) :: isys
       real*8, intent(in) :: x(3)
       real*8 :: xc(3)
     end function form_to_cart
     module subroutine label_candidates(isys,nc,xf,lbl,cps,short,atext)
       integer, intent(in) :: isys
       integer, intent(out) :: nc
       real*8, allocatable, intent(inout) :: xf(:,:)
       character(len=12), allocatable, intent(inout) :: lbl(:)
       logical, intent(in), optional :: cps, short
       integer, intent(in), optional :: atext
     end subroutine label_candidates
     module subroutine warn_grid_interp(isys,ifield,what)
       integer, intent(in) :: isys, ifield
       character(len=*), intent(in) :: what
     end subroutine warn_grid_interp
     module subroutine point_cols_from_cp(col,ppdef)
       type(point_col), intent(inout) :: col(:)
       type(point_col), intent(inout) :: ppdef
     end subroutine point_cols_from_cp
     module function pointprop_add_form(isys,ifield,kind,name,expr,exprerr,suffix,atwhat,ttshown,errmsg)&
        result(added)
       integer, intent(in) :: isys, ifield
       integer, intent(inout) :: kind
       character(len=*), intent(inout) :: name, expr, exprerr
       character(len=*), intent(in) :: suffix, atwhat
       logical, intent(inout) :: ttshown
       character(len=:), allocatable, intent(inout) :: errmsg
       logical :: added
     end function pointprop_add_form
     module subroutine cps_hover_set(fref,iview,ihover,cur,hoverview,hoverview_uid)
       type(field_ref), intent(in) :: fref
       integer, intent(in) :: iview
       integer, intent(in) :: ihover(2)
       integer, intent(inout) :: cur(2)
       integer, intent(inout) :: hoverview
       integer*8, intent(inout) :: hoverview_uid
     end subroutine cps_hover_set
     !xx! gpaths submodule !xx!
     module subroutine draw_gpaths(w)
       class(window), intent(inout), target :: w
     end subroutine draw_gpaths
     module subroutine block_gpaths(w)
       class(window), intent(inout), target :: w
     end subroutine block_gpaths
     module subroutine run_gpaths(w)
       class(window), intent(inout), target :: w
     end subroutine run_gpaths
     module subroutine clear_gpaths_hover(w)
       class(window), intent(inout), target :: w
     end subroutine clear_gpaths_hover
     !xx! point submodule !xx!
     module subroutine draw_point(w)
       class(window), intent(inout), target :: w
     end subroutine draw_point
     !xx! line submodule !xx!
     module subroutine draw_line(w)
       class(window), intent(inout), target :: w
     end subroutine draw_line
     !xx! editrep_plane submodule !xx!
     module subroutine plane_free_texture(w)
       class(window), intent(inout), target :: w
     end subroutine plane_free_texture
     module function draw_editrep_slice(w,ttshown) result(changed)
       class(window), intent(inout), target :: w
       logical, intent(inout) :: ttshown
       logical :: changed
     end function draw_editrep_slice
     module function plane_def_form(d,isys,ttshown,ipick,pickoff,showval,valscale,sec) result(changed)
       type(plane_def), intent(inout) :: d
       integer, intent(in) :: isys
       logical, intent(inout) :: ttshown
       integer, intent(out) :: ipick
       logical, intent(in) :: pickoff
       logical, intent(inout) :: showval
       real(c_float), intent(inout) :: valscale
       type(iw_section), intent(inout) :: sec(plane_nsec)
       logical :: changed
     end function plane_def_form
     !xx! cube submodule !xx!
     module subroutine draw_cube(w)
       class(window), intent(inout), target :: w
     end subroutine draw_cube
     module subroutine block_cube(w)
       class(window), intent(inout), target :: w
     end subroutine block_cube
     module subroutine run_cube(w)
       class(window), intent(inout), target :: w
     end subroutine run_cube
     !xx! stm submodule !xx!
     module subroutine draw_stm(w)
       class(window), intent(inout), target :: w
     end subroutine draw_stm
     module subroutine block_stm(w)
       class(window), intent(inout), target :: w
     end subroutine block_stm
     module subroutine run_stm(w)
       class(window), intent(inout), target :: w
     end subroutine run_stm
     !xx! sigmahole submodule !xx!
     module subroutine draw_sigmahole(w)
       class(window), intent(inout), target :: w
     end subroutine draw_sigmahole
     module subroutine block_sigmahole(w)
       class(window), intent(inout), target :: w
     end subroutine block_sigmahole
     module subroutine run_sigmahole(w)
       class(window), intent(inout), target :: w
     end subroutine run_sigmahole
     !xx! atprop submodule !xx!
     module subroutine draw_atprop(w)
       class(window), intent(inout), target :: w
     end subroutine draw_atprop
     module subroutine block_atprop(w)
       class(window), intent(inout), target :: w
     end subroutine block_atprop
     module subroutine run_atprop(w)
       class(window), intent(inout), target :: w
     end subroutine run_atprop
     module function iw_atprop_combo(str,isys,name,sameline,none) result(changed)
       character(len=*,kind=c_char), intent(in) :: str
       integer, intent(in) :: isys
       character(len=*), intent(inout) :: name
       logical, intent(in), optional :: sameline
       logical, intent(out), optional :: none
       logical :: changed
     end function iw_atprop_combo
     !xx! nci submodule !xx!
     module subroutine draw_nci(w)
       class(window), intent(inout), target :: w
     end subroutine draw_nci
     module subroutine block_nci(w)
       class(window), intent(inout), target :: w
     end subroutine block_nci
     module subroutine run_nci(w)
       class(window), intent(inout), target :: w
     end subroutine run_nci
     module subroutine end_nci(w)
       class(window), intent(inout), target :: w
     end subroutine end_nci
     module subroutine end_voids(w)
       class(window), intent(inout), target :: w
     end subroutine end_voids
     !xx! display submodule !xx!
     module subroutine draw_display(w)
       class(window), intent(inout), target :: w
     end subroutine draw_display
     !xx! vibrations submodule !xx!
     module subroutine draw_vibrations(w)
       class(window), intent(inout), target :: w
     end subroutine draw_vibrations
     !xx! mo submodule !xx!
     module function mo_cost_matches(c,isys,ifield)
       class(mo_cost_state), intent(in) :: c
       integer, intent(in) :: isys
       integer, intent(in) :: ifield
       logical :: mo_cost_matches
     end function mo_cost_matches
     module subroutine mo_cache_keep_after_reload(isys,ifield)
       integer, intent(in) :: isys
       integer, intent(in) :: ifield
     end subroutine mo_cache_keep_after_reload
     module subroutine draw_mo(w)
       class(window), intent(inout), target :: w
     end subroutine draw_mo
     module subroutine block_mo(w)
       class(window), intent(inout), target :: w
     end subroutine block_mo
     module subroutine run_mo(w)
       class(window), intent(inout), target :: w
     end subroutine run_mo
     !xx! dynamics submodule !xx!
     module subroutine draw_dynamics(w)
       class(window), intent(inout), target :: w
     end subroutine draw_dynamics
     !xx! water_cluster submodule !xx!
     module subroutine draw_water_cluster(w)
       class(window), intent(inout), target :: w
     end subroutine draw_water_cluster
     !xx! melting submodule !xx!
     module subroutine draw_melting(w)
       class(window), intent(inout), target :: w
     end subroutine draw_melting
     !xx! geometry submodule !xx!
     module subroutine draw_geometry(w)
       class(window), intent(inout), target :: w
     end subroutine draw_geometry
     ! the cell form, shared with the builder window
     module function cellform_latpar(w,isys,ttshown,aa,bb) result(changed)
       class(window), intent(inout), target :: w
       integer, intent(in) :: isys
       logical, intent(inout) :: ttshown
       real*8, intent(out) :: aa(3), bb(3)
       logical :: changed
     end function cellform_latpar
     module subroutine cellform_lvpick_start(w,iview,irow,ilast)
       class(window), intent(inout), target :: w
       integer, intent(in) :: iview, irow, ilast
     end subroutine cellform_lvpick_start
     module subroutine cellform_lvpick_cancel(w,iview)
       class(window), intent(inout), target :: w
       integer, intent(in) :: iview
     end subroutine cellform_lvpick_cancel
     module subroutine cellform_lvpick_poll(w,iview,isys,istat,iat)
       class(window), intent(inout), target :: w
       integer, intent(in) :: iview, isys
       integer, intent(out) :: istat, iat
     end subroutine cellform_lvpick_poll
     module subroutine cellform_reset_matrix(w)
       class(window), intent(inout), target :: w
     end subroutine cellform_reset_matrix
     module subroutine cellform_orient(w,ttshown)
       class(window), intent(inout), target :: w
       logical, intent(inout) :: ttshown
     end subroutine cellform_orient
     module subroutine cellform_reset_orient(w)
       class(window), intent(inout), target :: w
     end subroutine cellform_reset_orient
     module function cellform_vacuum(w,iview,isys,ttshown,open,more) result(apply)
       class(window), intent(inout), target :: w
       integer, intent(in) :: iview, isys
       logical, intent(inout) :: ttshown
       logical, intent(in) :: open, more
       logical :: apply
     end function cellform_vacuum
     module subroutine cellform_vacuum_apply(w,iview,isys,copybonding)
       class(window), intent(inout), target :: w
       integer, intent(in) :: iview, isys
       logical, intent(in) :: copybonding
     end subroutine cellform_vacuum_apply
     module subroutine cellform_reset_vacuum(w)
       class(window), intent(inout), target :: w
     end subroutine cellform_reset_vacuum
     module subroutine cellform_pending_cell(w,isys,m,t,isok,msg,noflip)
       class(window), intent(in) :: w
       integer, intent(in) :: isys
       real*8, intent(out) :: m(3,3), t(3)
       logical, intent(out) :: isok
       character(len=:), allocatable, intent(out) :: msg
       logical, intent(in), optional :: noflip
     end subroutine cellform_pending_cell
     module subroutine cellform_newcell_summary(isys,m,isok,msg,split)
       integer, intent(in) :: isys
       real*8, intent(in) :: m(3,3)
       logical, intent(in) :: isok
       character(len=*), intent(in) :: msg
       logical, intent(in), optional :: split
     end subroutine cellform_newcell_summary
     module subroutine cellform_newcell_preview(w,iview,isys,m,t,picked,nocell)
       class(window), intent(in) :: w
       integer, intent(in) :: iview, isys
       real*8, intent(in) :: m(3,3), t(3)
       logical, intent(in), optional :: picked(3)
       logical, intent(in), optional :: nocell
     end subroutine cellform_newcell_preview
     !xx! builder submodule !xx!
     pure module function vm_is_bondmode(mode)
       integer, intent(in) :: mode
       logical :: vm_is_bondmode
     end function vm_is_bondmode
     module subroutine bondmode_toggle(w,iview,isys,jvm)
       class(window), intent(inout), target :: w
       integer, intent(in) :: iview, isys, jvm
     end subroutine bondmode_toggle
     module subroutine bondmode_stop(w,iview,goodview)
       class(window), intent(inout), target :: w
       integer, intent(in) :: iview
       logical, intent(in) :: goodview
     end subroutine bondmode_stop
     module subroutine bondmode_poll(w,iview,goodview)
       class(window), intent(inout), target :: w
       integer, intent(in) :: iview
       logical, intent(in) :: goodview
     end subroutine bondmode_poll
     module subroutine draw_builder(w)
       class(window), intent(inout), target :: w
     end subroutine draw_builder
     module subroutine paste_clipboard_fragment(isys,iview,xpos,icel,atcenter)
       integer, intent(in) :: isys, iview, icel
       real(c_float), intent(in) :: xpos(2)
       logical, intent(in), optional :: atcenter
     end subroutine paste_clipboard_fragment
     module subroutine edit_stop(w)
       class(window), intent(inout) :: w
     end subroutine edit_stop
     module subroutine edit_revert(w)
       class(window), intent(inout) :: w
     end subroutine edit_revert
     module subroutine draw_ff_backend_combo(isys,strid,nchars,sameline)
       integer, intent(in) :: isys, nchars
       character(len=*), intent(in) :: strid
       logical, intent(in), optional :: sameline
     end subroutine draw_ff_backend_combo
     module subroutine draw_ff_eam_potential(w,isys,strid,sameline)
       class(window), intent(inout) :: w
       integer, intent(in) :: isys
       character(len=*), intent(in) :: strid
       logical, intent(in), optional :: sameline
     end subroutine draw_ff_eam_potential
     module subroutine addatom_geom_paint(ig,p0,side,dl,iz,bgrgb)
       integer, intent(in) :: ig
       type(ImVec2), intent(in) :: p0
       real(c_float), intent(in) :: side
       type(c_ptr), intent(in) :: dl
       integer, intent(in), optional :: iz
       real(c_float), intent(in), optional :: bgrgb(3)
     end subroutine addatom_geom_paint
  end interface

end module windows
