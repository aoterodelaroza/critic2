! Copyright (c) 2015-2022 Alberto Otero de la Roza <aoterodelaroza@gmail.com>,
! Ángel Martín Pendás <angel@fluor.quimica.uniovi.es> and Víctor Luaña
! <victor@fluor.quimica.uniovi.es>.
!
! critic2 is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! critic2 is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with this program.  If not, see
! <http://www.gnu.org/licenses/>.

! Structure class and routines for basic crystallography computations
module crystalmod
  use spglib, only: SpglibDataset
  use types, only: neqatom, celatom, neighstar, substituent, species, cp_type, siteocc
  use fragmentmod, only: fragment
  use molsymmod, only: point_group
  use param, only: maxzat0, mlen
  use types, only: thread_info, vstring
  implicit none

  private

  ! system periodicity
  integer, parameter, public :: iperiod_3d_crystal = 0   ! 3d periodic
  integer, parameter, public :: iperiod_3d_layered = 1   ! 3d periodic, layered
  integer, parameter, public :: iperiod_3d_chain = 2     ! 3d periodic, chain
  integer, parameter, public :: iperiod_3d_molecular = 3 ! 3d periodic, molecular
  integer, parameter, public :: iperiod_2d = 4           ! slab
  integer, parameter, public :: iperiod_1d = 5           ! chain
  integer, parameter, public :: iperiod_0d = 6           ! molecule-in-a-box
  integer, parameter, public :: iperiod_mol_single = 7   ! a single molecule
  integer, parameter, public :: iperiod_mol_cluster = 8  ! a molecular cluster
  real*8,  parameter, public :: iperiod_vacthr = 15d0    ! threshold for vacuum detection

  ! origin translations (cell_origin)
  integer, parameter, public :: origin_atom = 1 ! at an atom
  integer, parameter, public :: origin_cm = 2 ! at the center of mass
  integer, parameter, public :: origin_center = 3 ! atoms in the middle of the cell
  integer, parameter, public :: origin_inversion = 4 ! at the closest inversion center

  ! position of the slab in the cell (set_vacuum)
  integer, parameter, public :: vacpos_center = 1 ! in the middle, half of the vacuum on each side
  integer, parameter, public :: vacpos_bottom = 2 ! lowest atom on the cell face, all the vacuum above

  ! rklength scan of the table of k-point grids (get_kpoints_ranges, bohr)
  real*8, parameter, public :: kpoints_rkstep = 0.1d0 ! step
  real*8, parameter, public :: kpoints_rkmax_def = 100d0 ! default end of the scan

  ! holohedry identifier
  integer, parameter, public :: holo_unk = 0 ! unknown
  integer, parameter, public :: holo_tric = 1 ! triclinic
  integer, parameter, public :: holo_mono = 2 ! monoclinic
  integer, parameter, public :: holo_ortho = 3 ! orthorhombic
  integer, parameter, public :: holo_tetra = 4 ! tetragonal
  integer, parameter, public :: holo_trig = 5 ! trigonal
  integer, parameter, public :: holo_hex = 6 ! hexagonal
  integer, parameter, public :: holo_cub = 7 ! cubic
  character(len=12), parameter, public :: holo_string(0:7) = (/ &
     "unknown     ","triclinic   ","monoclinic  ","orthorhombic",&
     "tetragonal  ","trigonal    ","hexagonal   ","cubic       "/)

  ! Laue class identifier
  integer, parameter, public :: laue_unk = 0 ! unknown
  integer, parameter, public :: laue_1 = 1 ! -1
  integer, parameter, public :: laue_2m = 2 ! 2/m
  integer, parameter, public :: laue_mmm = 3 ! mmm
  integer, parameter, public :: laue_4m = 4 ! 4/m
  integer, parameter, public :: laue_4mmm = 5 ! 4/mmm
  integer, parameter, public :: laue_3 = 6 ! -3
  integer, parameter, public :: laue_3m = 7 ! -3m
  integer, parameter, public :: laue_6m = 8 ! 6/m
  integer, parameter, public :: laue_6mmm = 9 ! 6/mmm
  integer, parameter, public :: laue_m3 = 10 ! m-3
  integer, parameter, public :: laue_m3m = 11 ! m-3m
  character(len=12), parameter, public :: laue_string(0:11) = (/ &
     "unknown","-1     ","2/m    ","mmm    ","4/m    ","4/mmm  ",&
     "-3     ","-3m    ","6/m    ","6/mmm  ","m-3    ","m-3m   "/)

  ! string lengths of the symmetry-element symbols and direction
  integer, parameter, public :: symlen = 8
  integer, parameter, public :: dirlen = 24

  ! symmetry-element kinds (used by list_symelems)
  integer, parameter, public :: symop_kind_plane = 1 ! mirror/glide plane
  integer, parameter, public :: symop_kind_axis = 2 ! rotation/screw/rotoinversion axis
  integer, parameter, public :: symop_kind_point = 3 ! inversion center

  !> Most vertices the intersection of a plane with a parallelepiped can have
  integer, parameter, public :: elem_maxpt = 8

  !> A parallelepiped, used to clip the symmetry elements to the region they
  !> are drawn in.
  type elem_box
     real*8 :: o(3) = 0d0 ! origin of the box
     real*8 :: v(3,3) = 0d0 ! edge vectors of the box (columns)
     real*8 :: vinv(3,3) = 0d0 ! inverse of v
   contains
     procedure :: set => elem_box_set
  end type elem_box
  public :: elem_box

  !> Classification of the rotation part of a symmetry operation: everything
  !> about the operation that does not depend on its translation.
  type symop_class
     integer :: kind = 0 ! element kind (symop_kind_*; 0 = identity, no element)
     integer :: order = 0 ! rotation order of an axis (0 otherwise)
     integer :: rotnum = 0 ! order of the point operation (2 for a mirror)
     logical :: isproper = .false. ! true for a proper rotation
     character(len=symlen) :: base = "" ! Hermann-Mauguin symbol of the point operation
     real*8 :: axis(3) = 0d0 ! axis or plane normal, crystallographic coordinates
     real*8 :: dirc(3) = 0d0 ! the same, Cartesian unit vector
     real*8 :: dirf(3) = 0d0 ! planes: reciprocal-space normal; axes: direction
     real*8 :: pmat(3,3) = 0d0 ! projector on the space the rotation leaves fixed
     character(len=dirlen) :: dirlabel = "" ! [uvw] for an axis, (hkl) for a plane
     real*8 :: vsh(3) = 0d0 ! shortest lattice translation along a rotation axis (zero: unknown)
     integer :: nv = 0 ! number of lattice translations contained in a plane
     real*8, allocatable :: vlist(:,:) ! those translations (3,nv)
  end type symop_class

  !> List of geometric symmetry elements (planes, axes, inversion
  !> centers) of a structure, as returned by list_symelems.
  type symelem_list
     integer :: ntype = 0 ! number of element types
     integer, allocatable :: kind(:) ! element kind (symop_kind_*) (ntype)
     integer, allocatable :: order(:) ! rotation order, 0 if not applicable (ntype)
     real*8, allocatable :: dir(:,:) ! Cartesian unit axis direction or plane normal (3,ntype)

     character(len=symlen), allocatable :: label(:) ! HM symbol (crystals) or molecular symbol (ntype)
     character(len=dirlen), allocatable :: dirlabel(:) ! [uvw] (axes) or (hkl) (planes), "" if none (ntype)
     integer, allocatable :: nop(:) ! number of symmetry operations that generate the type (ntype)
     integer, allocatable :: iop(:,:) ! those operations (maxop,ntype)
     integer :: maxop = 0 ! first dimension of iop
     integer :: n = 0 ! number of element instances
     integer, allocatable :: itype(:) ! type of this instance (n)
     real*8, allocatable :: x(:,:) ! Cartesian point the instance passes through (3,n)
     real*8, allocatable :: tint(:,:) ! Cartesian intrinsic (glide/screw) translation (3,n)
     real*8, allocatable :: key(:,:) ! internal: position transverse to the element, for deduplication (3,n)
   contains
     procedure :: end => symelem_list_end
  end type symelem_list
  public :: symelem_list
  public :: symelem_type_mask
  public :: clip_point_box, clip_line_box, clip_plane_box
  public :: polyhedron_from_points
  public :: coordination_shape, coordination_shape_name
  public :: econ_weight

  ! ECoN: atoms with at least this weight count in the integer
  ! coordination number
  real*8, parameter, public :: econ_wmin = 0.5d0

  ! Defaults for powder X-ray diffraction routines. xrpd_lambda_def is
  ! also the reference wavelength for the pattern comparisons: the
  ! peak widths (alpha, sigma) and the default 2*theta range are
  ! angles at this wavelength.
  real*8, parameter, public :: xrpd_lambda_def = 1.5406d0
  real*8, parameter, public :: xrpd_lambda_eps = 1d-10 ! two wavelengths are the same if closer than this
  real*8, parameter, public :: xrpd_fpol_def = 0d0
  real*8, parameter, public :: xrpd_alpha_def = 0.5d0
  real*8, parameter, public :: xrpd_sigma_def = 0.05d0
  real*8, parameter, public :: xrpd_th2ini_def = 5d0
  real*8, parameter, public :: xrpd_th2end_def = 50d0
  real*8, parameter, public :: xrpd_th2margin_def = 0.5d0 ! margin around the first and last peaks of a list (degrees at xrpd_lambda_def)
  real*8, parameter, public :: xrpd_besteps_def_safe = 1d-4
  real*8, parameter, public :: xrpd_besteps_def_quick = 1d-3
  integer, parameter, public :: xrpd_maxfeval_def_safe = 10000
  integer, parameter, public :: xrpd_maxfeval_def_quick = 5000
  real*8, parameter, public :: xrpd_max_elong_def_safe = 0.15d0
  real*8, parameter, public :: xrpd_max_elong_def_quick = 0.1d0
  real*8, parameter, public :: xrpd_max_ang_def_safe = 10d0
  real*8, parameter, public :: xrpd_max_ang_def_quick = 5d0
  ! The searches of gaussian_compare (imode): none (single point),
  ! local, global
  integer, parameter, public :: xrpd_vcmode_sp = 0
  integer, parameter, public :: xrpd_vcmode_local = 1
  integer, parameter, public :: xrpd_vcmode_global = 2

  ! Second-order force constants fc2(:,:,ia,js):
  !   ia = 1..ncel over the atoms of the unit cell
  !   js = 1..fc2_nsat over the atoms in the supercell, js = (ia-1)*fc2_nlat + il
  !     with il indexing the lattice point fc2_lvec(:,il).

  !> Class for molecular or crystal vibrations
  type vibrations
     ! source file and format
     character(len=mlen) :: file ! source of vibration data
     integer :: ivformat ! format for the vibration data
     ! second-order force constants
     logical :: hasfc2 = .false. ! true if FC2 is available
     character(len=mlen) :: fc2_file = "" ! source file of the force constants
     real*8, allocatable :: fc2(:,:,:,:) ! 2nd-order FC matrix (3,3,ncel,fc2_nsat), Hartree/bohr^2
     integer :: fc2_smat(3,3) = reshape((/1,0,0,0,1,0,0,0,1/),(/3,3/)) ! supercell matrix, rows = supercell vectors
     integer :: fc2_madj(3,3) = reshape((/1,0,0,0,1,0,0,0,1/),(/3,3/)) ! adjugate of fc2_smat (fc2_madj*fc2_smat = fc2_nlat*I)
     integer :: fc2_nlat = 0 ! number of lattice points in the supercell = det(fc2_smat)
     integer :: fc2_nsat = 0 ! number of supercell atoms = ncel * fc2_nlat
     integer :: fc2_ncel = 0 ! number of cell atoms when the FC2 was read (staleness check)
     logical :: fc2_iscompact = .false. ! true if the source file was in compact (p2s) form
     integer, allocatable :: fc2_lvec(:,:) ! (3,fc2_nlat) lattice points, integer cell fractional coords
     integer, allocatable :: fc2_lkey(:,:) ! (3,fc2_nlat) residue keys of fc2_lvec modulo the supercell
     real*8, allocatable :: fc2_x(:,:) ! (3,ncel) reference atomic positions, cell fractional coords
     real*8 :: fc2_m(3,3) = 0d0 ! reference crystallographic to Cartesian matrix
     ! shortest-image vectors going from cell atoms to supercell atoms: the images of the pair (ia,js) are
     ! fc2_svec(:,k) for k in fc2_sptr(ip):fc2_sptr(ip+1)-1, with ip = (js-1)*ncel + ia.
     real*8, allocatable :: fc2_svec(:,:) ! (3,*) shortest images, cell fractional coords
     integer, allocatable :: fc2_sptr(:) ! (ncel*fc2_nsat+1) index of the first image of each pair
     ! the lattice part of each image, fc2_svec(:,k) = fc2_slat(:,k) + x(js) - x(ia), with |fc2_slat| <= fc2_slmax
     integer, allocatable :: fc2_slat(:,:) ! (3,*) integer cell fractional coords
     integer :: fc2_slmax = 0
     ! long-range dipole-dipole correction (Gonze and Lee), from the Born effective charges
     logical :: hasborn = .false. ! true if the Born charges and dielectric tensor are available
     character(len=mlen) :: born_file = "" ! source file of the Born charges
     real*8, allocatable :: born_z(:,:,:) ! (3,3,ncel) Born effective charges, z(field,displacement,atom)
     real*8 :: born_eps(3,3) = 0d0 ! high-frequency dielectric tensor
     real*8, allocatable :: born_x(:,:) ! (3,ncel) atomic positions when the Born charges were read
     real*8 :: born_m(3,3) = 0d0 ! crystallographic to Cartesian matrix when the Born charges were read
     real*8 :: born_kcut = 0d0 ! reciprocal-space cutoff of the dipole-dipole sum (bohr^-1, no 2pi)
     real*8 :: born_lambda = 0d0 ! Ewald parameter of the dipole-dipole sum (bohr^-1, no 2pi)
     complex*16, allocatable :: born_dd0(:,:,:) ! (3,3,ncel) q=0 self term of the dipole-dipole sum, Hartree/bohr^2
     ! real-space and limiting terms of the dipole-dipole sum (none with NOREAL), grouped by atom pair
     integer :: born_nr = 0 ! number of terms
     integer :: born_npair = 0 ! number of atom pairs (i,j) with terms
     integer :: born_nmax(3) = 0 ! largest |n_k| of the lattice vectors of the terms
     integer, allocatable :: born_pair(:,:) ! (2,born_npair) atoms i and j of each pair
     integer, allocatable :: born_pptr(:) ! (born_npair+1) first term of each pair
     integer, allocatable :: born_rn(:,:) ! (3,born_nr) lattice vector of each term (crystallographic)
     real*8, allocatable :: born_rval(:,:,:) ! (3,3,born_nr) term with the charges, Hartree/bohr^2
     real*8, allocatable :: fc2_dd(:,:,:,:) ! (3,3,ncel,fc2_nsat) dipole-dipole part of fc2, Hartree/bohr^2
     ! sound velocity calculations
     integer :: fc2_acoustic(3) = -1 ! acoustic branches for sound velocity calculation
     real*8 :: fc2_vs_delta = -1d0 ! delta for calculation of sound velocities (bohr-1)
     real*8 :: fc2_vs_center = -1d0 ! center for calculation of sound velocities (bohr-1)
     ! frequencies and eigenvectors (orthonormal; for displacements, divide by sqrt(m_j))
     logical :: hasvibs = .false. ! true if frequencies/eigenvectors are available
     integer :: nqpt = 0 ! number of q-points
     real*8, allocatable :: qpt(:,:) ! q-point coordinates (3,nqpt) (fractional)
     integer :: nfreq = 0 ! number of frequencies
     real*8, allocatable :: freq(:,:) ! frequencies (nfreq,nqpt) (cm-1)
     complex*16, allocatable :: vec(:,:,:,:) ! phonon eigenvector (3,nat,nfreq,nqpt)
   contains
     procedure :: end => vibrations_end !< terminate the vibrations object
     procedure :: print_summary => vibrations_print_summary !< print summary of vibs
     procedure :: print_fc2 => vibrations_print_fc2 !< print info about the FC2
     procedure :: print_freq => vibrations_print_freq !< print frequencies at a q-point
     procedure :: write_freq => vibrations_write_freq !< write the q-points and frequencies to a file
     procedure :: print_eigenvector => vibrations_print_eigenvector !< print eigvec info
     procedure :: read_file => vibrations_read_file !< read a vib file, detect the format
     procedure :: check_fc2 => vibrations_check_fc2 !< numerical sanity checks on the FC2
     procedure :: apply_acoustic => vibrations_apply_acoustic !< apply acoustic sum rules to FC2
     procedure :: read_born => vibrations_read_born !< read Born charges and dielectric tensor
     procedure :: load_dynmat => vibrations_load_dynmat !< FC2 from dynamical matrices at the commensurate q
     procedure :: clear_born => vibrations_clear_born !< remove the Born charges
     procedure :: write_fc2 => vibrations_write_fc2 !< write FC2
     procedure :: calculate_q => vibrations_calculate_q !< calculate freqs and vec for a single q
     procedure :: calculate_vs => vibrations_calculate_vs !< calculate freqs and vec for a single q
     procedure :: calculate_vs_prepare => vibrations_calculate_vs_prepare !< prepare vs calculation
     procedure :: calculate_thermo => vibrations_calculate_thermo !< calculate thermodynamic properties
     procedure :: mesh_freqs => vibrations_mesh_freqs !< frequencies on a uniform q-point mesh
     procedure :: commensurate_freqs => vibrations_commensurate_freqs !< frequencies at the commensurate q-points
     procedure :: write_dos => vibrations_write_dos !< write the phonon density of states to a file
     procedure :: write_dropped => vibrations_write_dropped !< write the modes left out of THERMO
     procedure :: trim_fc2 => vibrations_trim_fc2
     procedure :: zero_fc2 => vibrations_zero_fc2
     procedure :: phonon_rattle => vibrations_phonon_rattle
  end type vibrations
  public :: vibrations
  public :: nmer_name
  public :: supercell_matrix_from_ints
  public :: vib_calculator_from_name
  public :: vib_calculator_name

  !> Candidate atoms for the searches around a group of points that
  !> are close to each other (a run of grid points): one search of
  !> the environment finds the candidates of the whole group
  !> (near_candidates), and the list of each point is taken from them
  !> (near_from_candidates, nearest_from_candidates). The lists are
  !> the same as those of list_near_atoms, atom by atom and in the
  !> same order.
  type nearcand
     integer :: n = 0 !< number of candidates
     integer, allocatable :: id(:) !< atom in the complete list
     integer, allocatable :: lvec(:,:) !< lattice vector of the atom
     real*8, allocatable :: r(:,:) !< position of the atom in its block (Cartesian)
     real*8, allocatable :: lvx(:,:) !< translation of the block (Cartesian)
     real*8, allocatable :: d2min(:) !< square of the minimum distance for the atom
     real*8, allocatable :: d2max(:) !< square of the maximum distance for the atom
  end type nearcand
  public :: nearcand

  ! The molecular point group class.

  !> The crystal class. A crystal contains the structural information for the
  !> system, and it can be an actual crystal (%ismolecule=.false.) or a molecule
  !> (%ismolecule=.true.) embedded in a large cell. When use in combination
  !> with the system class, the crystal needs to be passed as pointer to the
  !> system, and therefore needs to be declared as TARGET.
  type crystal
     ! Initialization flags
     logical :: isinit = .false. !< has the crystal structure been initialized?
     integer :: havesym = 0 !< was the symmetry determined? (0 - nosym, 1 - full)

     ! source of the structure: the file it was read from (empty if it was
     ! not read from one) and, for library structures, the entry name
     character(len=mlen) :: file
     character(len=mlen) :: libname
     integer :: isformat

     !! Initialization level: isinit !!
     ! species list
     integer :: nspc = 0 !< Number of species
     type(species), allocatable :: spc(:) !< Species
     ! non-equivalent atoms list
     integer :: nneq = 0 !< Number of non-equivalent atoms
     type(neqatom), allocatable :: at(:) !< Non-equivalent atom array
     ! complete atoms list
     integer :: ncel = 0 !< Number of atoms in the main cell
     type(celatom), allocatable :: atcel(:) !< List of atoms in the main cell
     logical :: haveocc = .false. !< are there sites with non-trivial occupancy (occ < 1 or mixed)?
     ! cell and lattice metrics
     real*8 :: aa(3) !< cell lengths (bohr)
     real*8 :: bb(3) !< cell angles (degrees)
     real*8 :: omega !< unit cell volume
     real*8 :: gtensor(3,3) !< metric tensor (3,3)
     real*8 :: ar(3) !< reciprocal cell lengths
     real*8 :: grtensor(3,3) !< reciprocal metric tensor (3,3)
     ! crystallographic/cartesian conversion matrices and norm-2s
     real*8 :: m_x2c(3,3) !< input cell, crystallographic -> cartesian (m_x2c(:,i) are the lattice vectors)
     real*8 :: m_c2x(3,3) !< input cell, cartesian -> crystallographic
     real*8 :: m_xr2c(3,3) !< reduced cryst -> input cartesian
     real*8 :: m_c2xr(3,3) !< cartesian -> reduced cryst
     real*8 :: m_xr2x(3,3) !< reduced cryst -> input cryst
     real*8 :: m_x2xr(3,3) !< input cryst -> reduced cryst
     real*8 :: m_rx2rc(3,3) !< input cell, reciprocal cryst. -> reciprocal cartesian
     real*8 :: m_rc2rx(3,3) !< input cell, reciprocal cartesian -> reciprocal cryst.
     real*8 :: n2_x2c !< norm2 of input cell, crystallographic -> cartesian
     real*8 :: n2_c2x !< norm2 of input cell, cartesian -> crystallographic
     real*8 :: n2_xr2c !< norm2 of reduced cryst -> input cartesian
     real*8 :: n2_c2xr !< norm2 of cartesian -> reduced cryst
     real*8 :: n2_xr2x !< norm2 of reduced cryst -> input cryst
     real*8 :: n2_x2xr !< norm2 of input cryst -> reduced cryst
     ! space-group symmetry
     logical :: spgavail = .false. !< have spglib's symmetry?
     type(SpglibDataset) :: spg !< spglib's symmetry dataset
     integer :: neqv !< number of symmetry operations
     integer :: ncv  !< number of centering vectors
     real*8, allocatable :: cen(:,:) !< centering vectors
     real*8 :: rotm(3,4,48) !< symmetry operations
     ! molecular symmetry
     type(point_group) :: pg
     ! variables for molecular systems
     logical :: ismolecule = .false. !< is it a molecule?
     real*8 :: molx0(3) !< centering vector for the molecule
     real*8 :: x0file(3) !< origin of the file the structure came from; a grid read from that file is shifted by it (crystals only; molecules use molx0)
     real*8 :: molborder(3) !< molecular cell border (cryst coords)
     ! wigner-seitz cell
     integer :: ws_nv !< number of vertices
     integer :: ws_nf !< number of facets
     integer :: ws_mnfv !< maximum number of vertices per facet
     integer, allocatable :: ws_ineighx(:,:) !< WS neighbor lattice points (cryst. coords.)
     real*8, allocatable :: ws_ineighc(:,:) !< WS neighbor lattice points (Cart. coords.)
     integer, allocatable :: ws_ineighxr(:,:) !< WS neighbor lattice points (del cell, cryst.)
     integer, allocatable :: ws_nside(:) !< number of sides of WS faces
     integer, allocatable :: ws_iside(:,:) !< sides of the WS faces
     real*8, allocatable :: ws_x(:,:) !< vertices of the WS cell (cryst. coords.)
     logical :: isortho !< is the cell orthogonal?
     logical :: isortho_del !< is the reduced cell orthogonal?

     ! atomic environment of the cell
     integer :: nblock(3) ! number of environemt blocks
     integer,allocatable :: iblock0(:,:,:) ! starting atomic index for each block
     real*8 :: blockrmax ! radius of the largest sphere contained in a block
     real*8 :: blockomega ! volume of a block
     real*8 :: blockcv(3) ! cross products of the block lattice vectors

     ! asterisms
     type(neighstar), allocatable :: nstar(:) !< Neighbor stars
     integer :: nmol = 0 !< Number of molecules in the unit cell
     integer :: nmoldiscrete = 0 !< Number of those fragments that are finite (the rest extend indefinitely)
     type(fragment), allocatable :: mol(:) !< Molecular fragments
     integer :: nlvac = 0 !< Number of vacuum lattice vectors
     integer :: lvac(3,2) !< Vacuum lattice vectors
     integer :: lcon(3,2) !< Connected lattice vectors
     real*8 :: vaclength(3) !< Vacuum length in bohr along the crystallographic axes (a,b,c)
     real*8 :: vacbot(3) !< Bottom of the vacuum region in each axis
     real*8 :: vactop(3) !< Top of the vacuum region in each axis
     ! variables for 3d molecular crystals
     integer :: iperiod !< periodicity (see iperiod_* constants)
     logical :: ismol3d !< Is this a 3d molecular crystal?
     integer, allocatable :: idxmol(:) !< -1: mol is fractional, 0: sym. unique, >0 index for nneq mol.
     integer, allocatable :: idatcelmol(:,:) !< cell atom i belongs to idatcelmol(1,i) molecule; idatcelmol(2,i) is the atom ID in the molecule
     ! --> These two are equal:
     ! c%mol(idatcelmol(1,i))%at(idatcelmol(2,i))%x
     ! c%atcel(i)%x + c%mol(idatcelmol(1))%at(idatcelmol(2))%lvec
     integer, allocatable :: lvecmolc(:,:) !< (3,ncel) c%atcel(i)%x + lvecmolc(:,i) = connected placement
     ! of the molecule of cell atom i. It equals the %lvec of the fragment atoms up to a common
     ! shift for discrete molecules, but not for non-discrete ones (whose %lvec keep the core in
     ! the main cell).
     ! vibrations
     type(vibrations) :: vib !< molecular/crystal vibrations
   contains
     ! construction, destruction, initialization (proc)
     procedure :: init => struct_init !< Allocate arrays and nullify variables
     procedure :: end => struct_end !< Deallocate arrays and nullify variables
     procedure :: struct_new !< Initialize the structure from a crystal seed
     procedure :: origin_label !< Short label for where this structure came from
     procedure :: set_haveocc !< Recompute the occupancy flag (haveocc)
     procedure :: mix_string !< Format the occupant list of a mixed site
     procedure :: composition !< Occupancy-weighted atom count per species in the cell
     procedure :: formula_units !< Number of formula units Z in the cell
     procedure :: formula_string !< Format the (occupancy-weighted) empirical formula
     procedure :: calc_vacuum_lengths !< Calculate the vacuum lengths and slab limits
     procedure :: recompute_molecular_cell !< Re-fit the molecular cell to the current atoms (molecules)

     ! basic crystallographic operations (proc)
     procedure :: x2c !< Convert input cryst. -> cartesian
     procedure :: c2x !< Convert input cartesian -> cryst.
     procedure :: rx2rc !< Convert input reciprocal cryst. -> reciprocal cartesian
     procedure :: rc2rx !< Convert input reciprocal cartesian -> reciprocal cryst.
     procedure :: xr2c !< Convert reduced cryst. -> cartesian
     procedure :: c2xr !< Convert cartesian -> reduced cryst.
     procedure :: xr2x !< Convert reduced cryst. -> input cryst.
     procedure :: x2xr !< Convert input cryst. -> reduced cryst.
     procedure :: distance !< Distance between points in crystallographic coordinates
     procedure :: angle !< Angle (radians) at the vertex of three points in crystallographic coordinates
     procedure :: dihedral !< Signed dihedral (radians) of four points in crystallographic coordinates
     procedure :: distmatrix !< calculate the distance matrix (molecules only)
     procedure :: eql_distance !< Shortest distance between lattice-translated vectors
     procedure :: shortest !< Gives the lattice-translated vector with shortest length
     procedure :: are_close !< True if a vector is at a distance less than eps of another
     procedure :: are_lclose !< True if a vector is at a distance less than eps of all latice translations of another
     procedure :: nearest_atom_grid !< return the nearest atom IDs for a uniform grid of points
     procedure :: identify_spc !< Identify species in a structure from a string

     ! atomic environments and distance calculations (env)
     procedure :: build_env
     procedure :: list_near_atoms
     procedure :: near_run_length !< Number of consecutive grid points that share candidate atoms
     procedure :: near_candidates !< Candidate atoms for the points of a segment
     procedure :: near_from_candidates !< list_near_atoms for a point, from its candidates
     procedure :: nearest_from_candidates !< nearest_atom for a point, from its candidates
     procedure :: nearest_atom
     procedure :: econ_atom !< Effective coordination number (ECoN) around a point
     procedure :: get_rnn2
     procedure :: identify_atom
     procedure :: promolecular_atom
     procedure :: find_asterisms !< Find covalent connectivity
     procedure :: rebond !< Recalculate asterisms and molecular data
     procedure :: refresh_molecular_data !< Recalculate molecular fragments, equivalence, periodicity
     procedure :: list_near_lattice_points
     procedure :: nearest_lattice_point
     procedure :: in_same_molecule

     ! molecular environments and neighbors (mols)
     procedure :: identify_fragment !< Build an atomic fragment of the crystal
     procedure :: identify_fragment_from_xyz !< Build a crystal fragment from an xyz file
     procedure :: fill_molecular_fragments !< Find the molecular fragments in the crystal
     procedure :: calculate_molecular_equivalence !< Calculate symmetry relations between molecules
     procedure :: calculate_periodicity !< Calculate symmetry relations between molecules
     procedure :: listatoms_cells !< List all atoms in n cells (maybe w border)
     procedure :: listatoms_molcenter !< List the whole molecules whose center of mass is inside a region
     procedure :: listatoms_sphcub !< List all atoms in a sphere or cube
     procedure :: listmolecules !< List all molecules in the crystal
     procedure :: masked_fragment !< Connected component of an atom skipping the bonds between two atoms

     ! complex operations: ewald, promolecular, etc. (complex)
     procedure :: calculate_ewald_cutoffs !< Calculate the cutoffs for Ewald's sum
     procedure :: ewald_energy !< electrostatic energy (Ewald)
     procedure :: ewald_pot !< electrostatic potential (Ewald)
     procedure :: ewald_matrix !< periodic Ewald 1/r interaction matrix (per-atom)
     procedure :: ewald_energy_grad !< Ewald 1/r energy, forces and virial (per-atom)
     procedure :: promolecular_array3 !< calculate core and promolecular densities on a grid
     procedure :: void_domains !< Find the voids (low-field connected regions) in a grid over the cell
     procedure :: coord_polyhedron !< Calculate the coordination polyhedron around a point
     procedure :: get_pack_ratio !< Calculate the packing ratio
     procedure :: vdw_volume !< Calculate the van der waals volume
     procedure :: get_kpoints !< k-point grid for a given rklength
     procedure :: get_kpoints_ranges !< rklength ranges that give the same k-point grid
     procedure :: special_kpoints !< special k-points and band path (HPKOT)

     ! changes to the crystal/molecular structure (edit)
     procedure :: makeseed !< make a crystal seed from a crystal
     procedure :: makeseed_nudged !< make a crystal seed, displaced by a phonon
     procedure :: newcell !< Change the unit cell and rebuild the crystal
     procedure :: create_displacements !< Write the displaced supercells for a force-constant calculation
     procedure :: create_forces !< Calculate the force constants from the forces of the displaced supercells
     procedure :: disp_count !< Displacements and independent atoms CREATE_DISPLACEMENTS would generate in a supercell
     procedure :: cell_standard !< Transform the the standard cell (possibly primitive)
     procedure :: cell_niggli !< Transform to the Niggli primitive cell
     procedure :: cell_delaunay !< Transform to the Delaunay primitive cell
     procedure :: cell_nice_list !< Search for nice supercells of increasing size
     procedure :: cell_nice_select !< Choose among the nice supercells of one size
     procedure :: reorder_atoms !< reorder the atoms in the crystal/molecule
     procedure :: reorder_molecules !< reorder the molecular fragments in the crystal/molecule
     procedure :: reorder_species !< reorder the species in the crystal/molecule
     procedure :: wholemols !< Re-assign atomic types to have an asymmetric unit with whole molecules
     procedure :: edit_atom_list !< Remove/merge/duplicate a list of atoms
     procedure :: bonds_subset !< Subset and renumber the neighbor stars under an atom index map
     procedure :: substituents !< Classified list of the bonded neighbors of a cell atom
     procedure :: walk_component !< Connected component of the bond network from a seed atom
     procedure :: change_atom_species !< Change the species of atoms
     procedure :: move_atom !< Move an atom
     procedure :: move_molecule !< Move a molecular fragment (rigid translation)
     procedure :: rotate_molecule !< Rotate a molecular fragment (rigid rotation about its COM)
     procedure :: move_cell !< Move the unit cell
     procedure :: move_cell_all !< Move the unit cell, specifying all lengths and angles
     procedure :: cell_orient !< Find a cell with an axis along a direction or perpendicular to a plane
     procedure :: cell_origin !< Find an origin translation (atom, center of mass, centering, inversion)
     procedure :: vacuum_info !< Vacuum and thickness of the cell contents along an axis
     procedure :: set_vacuum !< Set the vacuum along an axis, at constant atomic positions
     procedure :: add_atom !< Add an atom
     procedure :: add_fragment !< Add several atoms at once (single rebuild)
     procedure :: replace_fragment !< Delete and add several atoms at once (single rebuild)
     procedure :: find_bond !< Neighbor-star index of the bond between two cell atoms (0 = absent)
     procedure :: remove_bond !< Remove a single bond between two cell atoms
     procedure :: set_bond_order !< Set the bond order of a single bond between two cell atoms
     procedure :: add_bond !< Add a single bond between two cell atoms
     procedure :: reduce_symmetry !< Delete symmetry operations and rebuild with the reduced subgroup
     procedure :: move_atom_inplace !< Displace one atom in place (fast, no rebuild)
     procedure :: move_molecule_inplace !< Translate a molecular fragment in place (fast, no rebuild)
     procedure :: rotate_molecule_inplace !< Rotate a molecular fragment in place, incrementally (fast, no rebuild)
     procedure :: move_atoms_inplace !< Translate a list of cell atoms in place (fast, no rebuild)
     procedure :: rotate_atoms_inplace !< Rotate a list of cell atoms at given images in place about their center of mass (fast, no rebuild)
     procedure :: atoms_images !< Lattice vectors that make a compact image of a list of cell atoms
     procedure :: atoms_center !< Center of mass of a list of cell atoms at given images
     procedure :: update_positions !< Overwrite all cell-atom positions in place (fast, no rebuild)
     procedure :: update_env_after_move !< Refresh rxc and the environment block hash after update_positions
     procedure :: rebuild_after_move !< Rebuild the crystal from the current (moved) cell positions

     ! symmetry (symmetry)
     procedure :: pointgroup !< Returns the rotations in the crystal point group
     procedure :: sitesymm !< Determine the local-symmetry group symbol for a point
     procedure :: symeqv  !< Calculate the symmetry-equivalent positions of a point
     procedure :: get_mult !< Multiplicity of a point
     procedure :: spglib_wrap !< Get the spg from the crystal geometry
     procedure :: spgtowyc !< Copy the Wyckoff positions to a crystal from an spg
     procedure :: wyckoff_sites !< Wyckoff letters of extra sites (e.g. critical points)
     procedure :: calcsym !< Calculate the symmetry operations from the crystal geometry
     procedure :: reduceatoms !< Reduce the complete cell list to the non-equivalent list given known symmetry
     procedure :: guess_spg !< Guess the symmetry operations from the structure (old guesser)
     procedure :: clearsym !< Clear symmetry info and set the crystal to P1
     procedure :: checkgroup !< Check that the space group operations are consistent
     procedure :: symop_subgroup !< Calculate largest subgroup not containing the deleted ops
     procedure :: getiws !< Calculate the IWS and its tetrahedra partition around a point
     procedure :: calcmolsym !< Calculate the molecular symmetry
     procedure :: symmetrize_molecule !< Symmetrize the atomic positions using the molecular point group

     ! powder diffraction and related calcs (powderproc)
     procedure :: powder !< Calculate the powder diffraction pattern
     procedure :: rdf !< Calculate the radial distribution function
     procedure :: amd !< Calculate the average minimum distances (Widdowson et al.)

     ! output routines (write)
     procedure :: report => struct_report !< Write lots of information about the crystal structure to uout
     procedure :: struct_report_symmetry !< Write symmmetry information
     procedure :: struct_report_symxyz !< Write sym. ops. in crystallographic notation to uout
     procedure :: list_symelems !< Report the geometric symmetry elements in a cell range
     procedure :: struct_write_json !< Write a json object containing the crystal structure info

     ! structure writers (write)
     procedure :: write_any_file
     procedure :: write_mol
     procedure :: write_3dmodel
     procedure :: write_espresso
     procedure :: write_vasp
     procedure :: write_abinit
     procedure :: write_elk
     procedure :: write_gaussian
     procedure :: write_tessel
     procedure :: write_critic
     procedure :: write_cif
     procedure :: write_d12
     procedure :: write_res
     procedure :: write_escher
     procedure :: write_db
     procedure :: write_gulp
     procedure :: write_lammps
     procedure :: write_siesta_fdf
     procedure :: write_siesta_in
     procedure :: write_dftbp_hsd
     procedure :: write_dftbp_gen
     procedure :: write_pyscf
     procedure :: write_fhi
     procedure :: write_tinkerfrac
     procedure :: write_pdb
     procedure :: write_castep_cell
     procedure :: write_alamode

     ! grid writers (write)
     procedure :: writegrid_cube
     procedure :: writegrid_vasp
     procedure :: writegrid_xsf
  end type crystal
  public :: crystal
  public :: vdw_volume_npoints

  !> A supercell candidate found by cell_nice_list
  type nice_cell
     real*8 :: r = 0d0 ! inscribed radius
     real*8 :: reach = 0d0 ! half the shortest lattice vector
     integer :: m(3,3) = 0 ! newcell transformation
     integer :: nops = 0 ! number of symmetry operations
     integer :: nindep = -1 ! number of independent atoms
     integer :: ndisp = -1 ! number of displacements
  end type nice_cell
  public :: nice_cell

  !> Class for XRPD peak information
  type xrpd_peaklist
     integer :: npeak = 0 ! number of peaks
     logical :: haveth2limits = .false. ! whether th2ini and th2end are available
     logical :: havelambda = .false. ! whether lambda is available
     logical :: havefpol = .false. ! whether fpol is available
     logical :: havehvec = .false. ! whether hvec data (hkl indices) are available
     logical :: havegradients = .false. ! whether the gradients of th2 and ip are available
     logical :: havepeakshape = .false. ! whether the fwhm and gau/lor coefs are available
     real*8 :: lambda ! wavelength of the radiation (angstrom)
     real*8 :: fpol ! polarization correction factor (0 = unpolarized, 0.95 = syncrhotron)
     real*8 :: th2ini, th2end ! initial and final reflection angles (degrees)
     real*8, allocatable :: th2(:) ! reflection angles (2*theta, degrees)
     real*8, allocatable :: ip(:) ! peak intensities
     integer, allocatable :: hvec(:,:) ! reflection indices
     real*8, allocatable :: th2g(:,:) ! gradient of th2 wrt metric tensor (degrees)
     real*8, allocatable :: ipg(:,:) ! gradient of ip wrt metric tensor
     real*8, allocatable :: fwhm(:) ! peak full width at half maximum (fwhm, degrees)
     real*8, allocatable :: cgau(:) ! Gaussian/Lorentzian peak shape coefficient
   contains
     procedure :: end => xrpd_peaklist_end
     procedure :: from_crystal => xrpd_peaks_from_crystal_powder
     procedure :: from_peaks_file => xrpd_peaks_from_peaks_file
     procedure :: from_profile_file => xrpd_peaks_from_profile_file
     procedure :: from_profile => xrpd_peaks_from_profile
     procedure :: sort => xrpd_peaks_sort
     procedure :: change_lambda => xrpd_peaks_change_lambda
     procedure :: get_range => xrpd_peaks_get_range
     procedure :: get_radiation => xrpd_peaks_get_radiation
     procedure :: restrict => xrpd_peaks_restrict
     procedure :: write => xrpd_write_to_file
     procedure :: calculate_profile => xrpd_calculate_profile
  end type xrpd_peaklist
  public :: xrpd_peaklist

  !> Cache of the geometric structure factors of a crystal: the sum
  !> of exp(2*pi*i*h*x) over the atoms of each species, for each
  !> reflection h. They depend on the crystallographic coordinates of
  !> the atoms but not on the cell, so the cache can be used to
  !> calculate the powder patterns of a crystal with different cells
  !> and the same crystallographic coordinates (see
  !> xrpd_peaklist%from_crystal).
  type xrpd_sfcache
     logical :: isinit = .false. ! whether the cache is ready to be used
     integer :: hmax(3) = 0 ! reflections in the cache: 0 <= h <= hmax(1), |k| <= hmax(2), |l| <= hmax(3)
     complex*16, allocatable :: g(:,:,:,:) ! geometric structure factors (species,h,k,l)
     logical, allocatable :: have(:,:,:) ! whether the reflection (h,k,l) has been calculated
   contains
     procedure :: init => xrpd_sfcache_init
     procedure :: end => xrpd_sfcache_end
  end type xrpd_sfcache
  public :: xrpd_sfcache

  ! Methods for the comparison of structures (struct_comparison)
  integer, parameter, public :: icompare_default = 0 ! chosen from the structures
  integer, parameter, public :: icompare_gpwdf = 1 ! crystals: Gaussian powder diffraction patterns
  integer, parameter, public :: icompare_powder = 2 ! crystals: powder diffraction patterns (de Gelder)
  integer, parameter, public :: icompare_rdf = 3 ! crystals and molecules: radial distribution functions
  integer, parameter, public :: icompare_sorted = 4 ! molecules: same atomic sequence
  integer, parameter, public :: icompare_umeyama = 5 ! molecules: Umeyama's graph matching
  integer, parameter, public :: icompare_ullmann = 6 ! molecules: Ullmann's graph matching
  integer, parameter, public :: icompare_amd = 7 ! crystals: average minimum distances
  integer, parameter, public :: icompare_emd = 8 ! crystals: powder patterns, earth mover's distance
  integer, parameter, public :: compare_ullmann_maxlist = 100000 ! Ullmann: at most this many atomic sequences for a pair
  ! Default tolerances for the match of two crystals (compare_crystal_pair)
  real*8, parameter, public :: crystal_match_ltol_def = 0.2d0 ! lengths of the lattice vectors (relative)
  real*8, parameter, public :: crystal_match_atol_def = 5d0 ! angles between the lattice vectors (degrees)
  real*8, parameter, public :: crystal_match_stol_def = 0.3d0 ! atomic positions, in units of (volume per atom)^(1/3)
  integer, parameter, public :: compare_emd_maxpeaks = 5000 ! emd: most peaks in a pattern (MAX_SIG_SIZE in emd/emd.h)

  !> Comparison of two or more structures (COMPARE keyword). The
  !> caller sets the options and then calls, in this order: setup
  !> (decide the method, remove the hydrogens, read the lists of
  !> peaks, find the radiation and range), descriptors (calculate the
  !> diffraction patterns, RDFs or AMDs of the structures) and matrix
  !> (calculate the difference between every pair of structures). The
  !> three take the same list of structures. They return a non-empty
  !> errmsg on error instead of stopping the program (except for the
  !> fatal errors in the routines they call: powder, the graph
  !> matching and the rmsd), and the messages for the user in
  !> msg(1:nmsg), in the order in which they have to be written
  !> (msgwarn says which are warnings). The options are not modified,
  !> so the same object can be used for several comparisons.
  type struct_comparison
     ! options, set by the caller
     integer :: imethod = icompare_default ! comparison method (icompare_*)
     logical :: ismol = .false. ! compare the structures as molecules
     logical :: noh = .false. ! remove the hydrogens from the structures
     logical :: savetime = .false. ! Ullmann: keep the time of each pair (tdiff)
     real*8 :: th2ini = -1d0 ! powder: initial 2*theta at lambda (degrees); < 0 for the default
     real*8 :: xend = -1d0 ! powder: final 2*theta at lambda (degrees), rdf: final distance (bohr); < 0 for the default
     logical :: th2clamp = .false. ! powder: th2ini and xend are cut to the 2*theta range that the lists of peaks cover
     real*8 :: lambda = xrpd_lambda_def ! wavelength of the radiation (angstrom)
     logical :: lambdaset = .false. ! lambda was given by the user (it overrides the wavelength in the peaks files)
     real*8 :: fpol = xrpd_fpol_def ! polarization correction factor
     logical :: fpolset = .false. ! fpol was given by the user
     real*8 :: sigma = xrpd_sigma_def ! Gaussian broadening of the peaks
     real*8 :: alpha = xrpd_alpha_def ! width of the triangle in gpwdf
     integer :: amd_norm = 0 ! norm for the amd vectors: 0 = infinity, 1, 2
     real*8 :: epsreduce = -1d0 ! if > 0, two structures closer than this are the same (REDUCE; sorted, umeyama, ullmann: rms in bohr)
     logical, allocatable :: seta(:), setb(:) ! if allocated, compare only the pairs with one structure in each (no epsreduce)
     integer :: vcmode = xrpd_vcmode_sp ! gpwdf: search (xrpd_vcmode_*) for the cell of one crystal of each pair; needs nlopt
     integer :: vc_maxfeval = xrpd_maxfeval_def_quick ! global search for the cell: stop after this many steps without improvement
     real*8 :: vc_besteps = xrpd_besteps_def_quick ! global search for the cell: relative improvement that counts
     real*8 :: vc_max_elong = xrpd_max_elong_def_quick ! search for the cell: largest relative change of the cell lengths
     real*8 :: vc_max_ang = xrpd_max_ang_def_quick ! search for the cell: largest change of the cell angles (degrees)
     ! the values of the options used in the comparison (setup)
     integer :: imethod_used = icompare_default ! comparison method
     real*8 :: th2ini_used = -1d0 ! powder: initial 2*theta at lambda_used (degrees)
     real*8 :: xend_used = -1d0 ! powder: final 2*theta at lambda_used (degrees), rdf: final distance (bohr)
     real*8 :: lambda_used = xrpd_lambda_def ! wavelength of the calculated patterns (angstrom)
     real*8 :: fpol_used = xrpd_fpol_def ! polarization correction factor of the calculated patterns
     ! the structures (setup)
     integer :: ns = 0 ! number of structures
     logical, allocatable :: ispeaks(:) ! whether the structure is a list of peaks (read from a file, or given)
     real*8, allocatable :: pklambda(:) ! the wavelength of each list of peaks (angstrom), before it is set to the reference
     logical :: pklambda_common = .false. ! the lists of peaks set lambda_used: those that have a wavelength share it
     type(vstring), allocatable :: label(:) ! label for the structure in the output
     logical :: isreflambda = .true. ! whether lambda is the reference wavelength (xrpd_lambda_def)
     real*8 :: xinir = -1d0, xendr = -1d0 ! powder: 2*theta range at the reference wavelength
     ! the functions that are compared, one per structure (descriptors)
     type(xrpd_peaklist), allocatable :: pk(:) ! gpwdf: peaks at the reference wavelength (powder, emd: only the lists read from files)
     real*8, allocatable :: t(:) ! powder, rdf: grid for the profiles (2*theta at the reference wavelength, distance)
     real*8, allocatable :: f(:,:) ! powder, rdf: profile on the grid; amd: vector; emd: intensity of the peaks
     real*8, allocatable :: fx(:,:) ! emd: 2*theta of the peaks at the reference wavelength
     integer, allocatable :: nf(:) ! emd: number of peaks
     integer, allocatable :: singleatom(:) ! rdf: atomic number of a single-atom molecule, or -1
     ! results (matrix)
     real*8, allocatable :: diff(:,:) ! difference between each pair of structures (molecules: rms in bohr)
     real*4, allocatable :: tdiff(:,:) ! if savetime, Ullmann: seconds that each pair took
     integer, allocatable :: irepeat(:) ! REDUCE: 0 if the structure is unique, or the structure it is equal to
     ! messages from the last stage
     integer :: nmsg = 0 ! number of messages
     type(vstring), allocatable :: msg(:) ! messages
     logical, allocatable :: msgwarn(:) ! whether the message is a warning
   contains
     procedure :: setup => compare_setup
     procedure :: radiation => compare_radiation
     procedure :: descriptors => compare_descriptors
     procedure :: matrix => compare_matrix
     procedure :: curve => compare_curve
  end type struct_comparison
  public :: struct_comparison

  ! other crystallography tools that are crystal-independent (symmetry)
  public :: bulk_rattle_seeds
  public :: xdebye_select
  public :: xdebye_eval
  public :: xdebye_line
  public :: search_lattice
  public :: pointgroup_info
  public :: pointgroup_symbol
  public :: xrpd_th2_change_lambda
  public :: xrpd_th2_max
  public :: xrpd_default_th2_range
  public :: xrpd_kernel_fwhm
  public :: xrpd_kernel_info
  public :: crosscorr_gaussian
  public :: vcpwdf_compare
  public :: gaussian_compare
  public :: gaussian_compare_available
  public :: compare_molecule_pair
  public :: compare_crystal_pair
  public :: compare_molecule_ullmann
  public :: molecule_leaves
  public :: david_sivia_calculate_background
  public :: xrpd_calculate_background
  public :: xrpd_processing_available
  public :: struct_detect_write_format

  ! module procedure interfaces
  interface
     !xx! crystal type
     module subroutine struct_init(c)
       class(crystal), intent(inout) :: c
     end subroutine struct_init
     pure module subroutine struct_end(c)
       class(crystal), intent(inout) :: c
     end subroutine struct_end
     module function nmer_name(isize) result(nm)
       integer, intent(in) :: isize
       character(len=:), allocatable :: nm
     end function nmer_name
     module function origin_label(c) result(str)
       class(crystal), intent(in) :: c
       character(len=:), allocatable :: str
     end function origin_label
     module subroutine struct_new(c,seed,errmsg,noenv,ti)
       use crystalseedmod, only: crystalseed
       class(crystal), intent(inout) :: c
       type(crystalseed), intent(in) :: seed
       character(len=:), allocatable, intent(out) :: errmsg
       logical, intent(in), optional :: noenv
       type(thread_info), intent(in), optional :: ti
     end subroutine struct_new
     module subroutine set_haveocc(c)
       class(crystal), intent(inout) :: c
     end subroutine set_haveocc
     module function mix_string(c,i,decimal) result(str)
       class(crystal), intent(in) :: c
       integer, intent(in) :: i
       integer, intent(in), optional :: decimal
       character(len=:), allocatable :: str
     end function mix_string
     module function formula_units(c) result(nz)
       class(crystal), intent(in) :: c
       integer :: nz
     end function formula_units
     module subroutine composition(c,nis)
       class(crystal), intent(in) :: c
       real*8, allocatable, intent(inout) :: nis(:)
     end subroutine composition
     module function formula_string(c,useparen) result(str)
       class(crystal), intent(in) :: c
       logical, intent(in) :: useparen
       character(len=:), allocatable :: str
     end function formula_string
     module subroutine calc_vacuum_lengths(c)
       class(crystal), intent(inout) :: c
     end subroutine calc_vacuum_lengths
     module subroutine recompute_molecular_cell(c)
       class(crystal), intent(inout) :: c
     end subroutine recompute_molecular_cell
     module subroutine set_cell_metrics(c,errmsg)
       class(crystal), intent(inout) :: c
       character(len=:), allocatable, intent(out), optional :: errmsg
     end subroutine set_cell_metrics
     pure module function x2c(c,xx) result(res)
       class(crystal), intent(in) :: c
       real*8, intent(in) :: xx(3)
       real*8 :: res(3)
     end function x2c
     pure module function c2x(c,xx) result(res)
       class(crystal), intent(in) :: c
       real*8, intent(in)  :: xx(3)
       real*8 :: res(3)
     end function c2x
     pure module function rx2rc(c,xx) result(res)
       class(crystal), intent(in) :: c
       real*8, intent(in) :: xx(3)
       real*8 :: res(3)
     end function rx2rc
     pure module function rc2rx(c,xx) result(res)
       class(crystal), intent(in) :: c
       real*8, intent(in)  :: xx(3)
       real*8 :: res(3)
     end function rc2rx
     pure module function xr2c(c,xx) result(res)
       class(crystal), intent(in) :: c
       real*8, intent(in)  :: xx(3)
       real*8 :: res(3)
     end function xr2c
     pure module function c2xr(c,xx) result(res)
       class(crystal), intent(in) :: c
       real*8, intent(in)  :: xx(3)
       real*8 :: res(3)
     end function c2xr
     pure module function xr2x(c,xx) result(res)
       class(crystal), intent(in) :: c
       real*8, intent(in)  :: xx(3)
       real*8 :: res(3)
     end function xr2x
     pure module function x2xr(c,xx) result(res)
       class(crystal), intent(in) :: c
       real*8, intent(in)  :: xx(3)
       real*8 :: res(3)
     end function x2xr
     pure module function distance(c,x1,x2)
       class(crystal), intent(in) :: c
       real*8, intent(in) :: x1(3)
       real*8, intent(in) :: x2(3)
       real*8 :: distance
     end function distance
     pure module function angle(c,x1,x2,x3)
       class(crystal), intent(in) :: c
       real*8, intent(in) :: x1(3)
       real*8, intent(in) :: x2(3)
       real*8, intent(in) :: x3(3)
       real*8 :: angle
     end function angle
     pure module function dihedral(c,x1,x2,x3,x4)
       class(crystal), intent(in) :: c
       real*8, intent(in) :: x1(3)
       real*8, intent(in) :: x2(3)
       real*8, intent(in) :: x3(3)
       real*8, intent(in) :: x4(3)
       real*8 :: dihedral
     end function dihedral
     pure module subroutine distmatrix(c,d,inverse,conn)
       class(crystal), intent(in) :: c
       real*8, allocatable, intent(inout) :: d(:,:)
       logical, intent(in), optional :: inverse
       logical, intent(in), optional :: conn
     end subroutine distmatrix
     pure module function eql_distance(c,x1,x2)
       class(crystal), intent(in) :: c
       real*8, intent(in) :: x1(3)
       real*8, intent(in) :: x2(3)
       real*8 :: eql_distance
     end function eql_distance
     pure module subroutine shortest(c,x,dist)
       class(crystal), intent(in) :: c
       real*8, intent(inout) :: x(3)
       real*8, intent(out) :: dist
     end subroutine shortest
     module function are_close(c,x0,x1,eps,dd)
       class(crystal), intent(in) :: c
       real*8, intent(in) :: x0(3), x1(3)
       real*8, intent(in) :: eps
       real*8, intent(out), optional :: dd
       logical :: are_close
     end function are_close
     module function are_lclose(c,x0,x1,eps,dd)
       class(crystal), intent(in) :: c
       real*8, intent(in) :: x0(3), x1(3)
       real*8, intent(in) :: eps
       real*8, intent(out), optional :: dd
       logical :: are_lclose
     end function are_lclose
     module subroutine nearest_atom_grid(c,n,idg)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: n(3)
       integer, allocatable, intent(inout) :: idg(:,:,:)
     end subroutine nearest_atom_grid
     module function identify_spc(c,str) result(res)
       use crystalseedmod, only: crystalseed
       class(crystal), intent(inout) :: c
       character*(*), intent(in) :: str
       integer :: res
     end function identify_spc
     pure module subroutine build_env(c)
       class(crystal), intent(inout) :: c
     end subroutine build_env
     module subroutine list_near_atoms(c,xp,icrd,sorted,nat,eid,dist,lvec,ishell0,up2d,&
        up2dsp,up2dcidx,up2sh,up2n,nid0,id0,iz0,ispc0,nozero)
       class(crystal), intent(inout) :: c
       real*8, intent(in) :: xp(3)
       integer, intent(in) :: icrd
       logical, intent(in) :: sorted
       integer, intent(out) :: nat
       integer, allocatable, intent(inout), optional :: eid(:)
       real*8, allocatable, intent(inout), optional :: dist(:)
       integer, allocatable, intent(inout), optional :: lvec(:,:)
       integer, allocatable, intent(inout), optional :: ishell0(:)
       real*8, intent(in), optional :: up2d
       real*8, intent(in), optional :: up2dsp(1:c%nspc,2)
       real*8, intent(in), optional :: up2dcidx(1:c%ncel)
       integer, intent(in), optional :: up2sh
       integer, intent(in), optional :: up2n
       integer, intent(in), optional :: nid0
       integer, intent(in), optional :: id0
       integer, intent(in), optional :: iz0
       integer, intent(in), optional :: ispc0
       logical, intent(in), optional :: nozero
     end subroutine list_near_atoms
     module function near_run_length(c,n1) result(nrun)
       class(crystal), intent(in) :: c
       integer, intent(in) :: n1
       integer :: nrun
     end function near_run_length
     module subroutine near_candidates(c,xa,xb,icrd,cand,up2d,up2dsp,id0)
       class(crystal), intent(in) :: c
       real*8, intent(in) :: xa(3), xb(3)
       integer, intent(in) :: icrd
       type(nearcand), intent(inout) :: cand
       real*8, intent(in), optional :: up2d
       real*8, intent(in), optional :: up2dsp(1:c%nspc,2)
       integer, intent(in), optional :: id0
     end subroutine near_candidates
     module subroutine near_from_candidates(c,cand,xp,icrd,nat,eid,dist,lvec)
       class(crystal), intent(in) :: c
       type(nearcand), intent(in) :: cand
       real*8, intent(in) :: xp(3)
       integer, intent(in) :: icrd
       integer, intent(out) :: nat
       integer, allocatable, intent(inout) :: eid(:)
       real*8, allocatable, intent(inout) :: dist(:)
       integer, allocatable, intent(inout), optional :: lvec(:,:)
     end subroutine near_from_candidates
     module subroutine nearest_from_candidates(c,cand,xp,icrd,nid,dist,tie)
       class(crystal), intent(in) :: c
       type(nearcand), intent(in) :: cand
       real*8, intent(in) :: xp(3)
       integer, intent(in) :: icrd
       integer, intent(out) :: nid
       real*8, intent(out) :: dist
       logical, intent(out) :: tie
     end subroutine nearest_from_candidates
     module subroutine nearest_atom(c,xp,icrd,nid,dist,distmax,lvec,nid0,id0,iz0,ispc0,nozero)
       class(crystal), intent(inout) :: c
       real*8, intent(in) :: xp(3)
       integer, intent(in) :: icrd
       integer, intent(out) :: nid
       real*8, intent(out) :: dist
       real*8, intent(in), optional :: distmax
       integer, intent(out), optional :: lvec(3)
       integer, intent(in), optional :: nid0
       integer, intent(in), optional :: id0
       integer, intent(in), optional :: iz0
       integer, intent(in), optional :: ispc0
       logical, intent(in), optional :: nozero
     end subroutine nearest_atom
     module subroutine econ_atom(c,x0,econ,econ1,nd,nd1,eid,dist,lvec)
       class(crystal), intent(inout) :: c
       real*8, intent(in) :: x0(3)
       real*8, intent(out) :: econ(0:c%nspc)
       real*8, intent(out) :: econ1(0:c%nspc)
       real*8, intent(out) :: nd(0:c%nspc)
       real*8, intent(out) :: nd1(0:c%nspc)
       integer, allocatable, intent(inout), optional :: eid(:)
       real*8, allocatable, intent(inout), optional :: dist(:)
       integer, allocatable, intent(inout), optional :: lvec(:,:)
     end subroutine econ_atom
     module function get_rnn2(c,ineq)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: ineq
       real*8 :: get_rnn2
     end function get_rnn2
     module function identify_atom(c,x0,icrd,lvec,dist,distmax)
       class(crystal), intent(inout) :: c
       real*8, intent(in) :: x0(3)
       integer, intent(in) :: icrd
       integer, intent(out), optional :: lvec(3)
       real*8, intent(out), optional :: dist
       real*8, intent(in), optional :: distmax
       integer :: identify_atom
     end function identify_atom
     module subroutine promolecular_atom(c,x0,icrd,f,fp,fpp,nder,zpsp,fr,frmask,ffr)
       use fragmentmod, only: fragment
       class(crystal), intent(inout) :: c
       real*8, intent(in) :: x0(3)
       integer, intent(in) :: icrd
       real*8, intent(out) :: f
       real*8, intent(out) :: fp(3)
       real*8, intent(out) :: fpp(3,3)
       integer, intent(in) :: nder
       integer, intent(in), optional :: zpsp(:)
       type(fragment), intent(in), optional :: fr
       logical, intent(in), optional :: frmask(:,:)
       real*8, intent(out), optional :: ffr(:)
     end subroutine promolecular_atom
     module subroutine find_asterisms(c,nstar,atmrad,bondfac,rij,bonddelta,allowed)
       use param, only: maxzat0
       class(crystal), intent(inout) :: c
       type(neighstar), allocatable, intent(inout) :: nstar(:)
       real*8, intent(in), optional :: atmrad(0:maxzat0)
       real*8, intent(in), optional :: bondfac
       real*8, intent(in), optional :: rij(:,:,:)
       real*8, intent(in), optional :: bonddelta
       logical, intent(in), optional :: allowed(:,:)
     end subroutine find_asterisms
     module subroutine rebond(c,atmrad,bondfac,bonddelta,allowed)
       use param, only: maxzat0
       class(crystal), intent(inout) :: c
       real*8, intent(in), optional :: atmrad(0:maxzat0)
       real*8, intent(in), optional :: bondfac
       real*8, intent(in), optional :: bonddelta
       logical, intent(in), optional :: allowed(:,:)
     end subroutine rebond
     module subroutine refresh_molecular_data(c)
       class(crystal), intent(inout) :: c
     end subroutine refresh_molecular_data
     module subroutine list_near_lattice_points(c,xp,icrd,sorted,nat,dist,lvec,x2c,ndiv,&
        up2d,up2n,nozero)
       class(crystal), intent(inout) :: c
       real*8, intent(in) :: xp(3)
       integer, intent(in) :: icrd
       logical, intent(in) :: sorted
       integer, intent(out) :: nat
       real*8, allocatable, intent(inout), optional :: dist(:)
       integer, allocatable, intent(inout), optional :: lvec(:,:)
       real*8, intent(in), optional :: x2c(3,3)
       integer, intent(in), optional :: ndiv(3)
       real*8, intent(in), optional :: up2d
       integer, intent(in), optional :: up2n
       logical, intent(in), optional :: nozero
     end subroutine list_near_lattice_points
     module subroutine nearest_lattice_point(c,xp,icrd,dist,lvec,ndiv,nozero)
       class(crystal), intent(inout) :: c
       real*8, intent(in) :: xp(3)
       integer, intent(in) :: icrd
       real*8, intent(out) :: dist
       integer, intent(out), optional :: lvec(3)
       integer, intent(in), optional :: ndiv(3)
       logical, intent(in), optional :: nozero
     end subroutine nearest_lattice_point
     module function in_same_molecule(c,i,il,j,jl)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: i, j
       integer, intent(in) :: il(3), jl(3)
       logical :: in_same_molecule
     end function in_same_molecule
     module function identify_fragment(c,nat,x0) result(fr)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: nat
       real*8, intent(in) :: x0(3,nat)
       type(fragment) :: fr
     end function identify_fragment
     module function identify_fragment_from_xyz(c,file,errmsg,ti) result(fr)
       class(crystal), intent(inout) :: c
       character*(*) :: file
       character(len=:), allocatable, intent(out) :: errmsg
       type(thread_info), intent(in), optional :: ti
       type(fragment) :: fr
     end function identify_fragment_from_xyz
     module subroutine fill_molecular_fragments(c)
       class(crystal), intent(inout) :: c
     end subroutine fill_molecular_fragments
     module subroutine calculate_molecular_equivalence(c)
       class(crystal), intent(inout) :: c
     end subroutine calculate_molecular_equivalence
     module subroutine calculate_periodicity(c)
       class(crystal), intent(inout) :: c
     end subroutine calculate_periodicity
     module function listatoms_cells(c,nx,doborder) result(fr)
       class(crystal), intent(in) :: c
       integer, intent(in) :: nx(3)
       logical, intent(in) :: doborder
       type(fragment) :: fr
     end function listatoms_cells
     module function listatoms_sphcub(c,rsph,xsph,rcub,xcub) result(fr)
       class(crystal), intent(in) :: c
       real*8, intent(in), optional :: rsph, xsph(3)
       real*8, intent(in), optional :: rcub, xcub(3)
       type(fragment) :: fr
     end function listatoms_sphcub
     module function listatoms_molcenter(c,rsph,xsph,rcub,xcub,nx,alwaysmain,fr0) result(fr)
       class(crystal), intent(in) :: c
       real*8, intent(in), optional :: rsph, xsph(3)
       real*8, intent(in), optional :: rcub, xcub(3)
       integer, intent(in), optional :: nx(3)
       logical, intent(in), optional :: alwaysmain
       type(fragment), intent(inout), allocatable, optional :: fr0(:)
       type(fragment) :: fr
     end function listatoms_molcenter
     module subroutine listmolecules(c,fri,nfrag,fr,isdiscrete)
       class(crystal), intent(inout) :: c
       type(fragment), intent(in) :: fri
       integer, intent(out) :: nfrag
       type(fragment), intent(out), allocatable :: fr(:)
       logical, intent(out), allocatable :: isdiscrete(:)
     end subroutine listmolecules
     module subroutine masked_fragment(c,i0,imask1,imask2,nat,iat,discrete,imask3,imask4,lvec)
       class(crystal), intent(in) :: c
       integer, intent(in) :: i0, imask1, imask2
       integer, intent(out) :: nat
       integer, allocatable, intent(inout) :: iat(:)
       logical, intent(out) :: discrete
       integer, intent(in), optional :: imask3, imask4
       integer, allocatable, intent(inout), optional :: lvec(:,:)
     end subroutine masked_fragment
     module subroutine calculate_ewald_cutoffs(c,qfrac,rcut,hcut,eta,qsum,lrmax,lhmax)
       class(crystal), intent(inout) :: c
       real*8, intent(in) :: qfrac(:)
       real*8, intent(out) :: rcut, hcut, eta, qsum
       integer, intent(out) :: lrmax(3), lhmax(3)
     end subroutine calculate_ewald_cutoffs
     module function ewald_energy(c,qfrac) result(ewe)
       class(crystal), intent(inout) :: c
       real*8, intent(in) :: qfrac(:)
       real*8 :: ewe
     end function ewald_energy
     module function ewald_pot(c,qat,x,rcut,hcut,eta,lrmax,lhmax) result(pot)
       class(crystal), intent(inout) :: c
       real*8, intent(in) :: qat(:)
       real*8, intent(in) :: x(3)
       real*8, intent(in) :: rcut, hcut, eta
       integer, intent(in) :: lrmax(3), lhmax(3)
       real*8 :: pot
     end function ewald_pot
     module subroutine ewald_matrix(c,aew,rcut,hcut,eta,lrmax,lhmax)
       class(crystal), intent(inout) :: c
       real*8, intent(out) :: aew(:,:)
       real*8, intent(in) :: rcut, hcut, eta
       integer, intent(in) :: lrmax(3), lhmax(3)
     end subroutine ewald_matrix
     module subroutine ewald_energy_grad(c,qat,rcut,hcut,eta,lrmax,lhmax,eene,grad,vir,dostress,&
        nbptr,nbj,nblv)
       class(crystal), intent(inout) :: c
       real*8, intent(in) :: qat(:)
       real*8, intent(in) :: rcut, hcut, eta
       integer, intent(in) :: lrmax(3), lhmax(3)
       real*8, intent(out) :: eene
       real*8, intent(inout) :: grad(:,:)
       real*8, intent(inout) :: vir(3,3)
       logical, intent(in) :: dostress
       integer, intent(in), optional :: nbptr(:), nbj(:), nblv(:,:)
     end subroutine ewald_energy_grad
     module subroutine promolecular(c,x0,icrd,f,fp,fpp,nder,zpsp,fr)
       class(crystal), intent(in) :: c
       real*8, intent(in) :: x0(3)
       integer, intent(in) :: icrd
       real*8, intent(out) :: f
       real*8, intent(out) :: fp(3)
       real*8, intent(out) :: fpp(3,3)
       integer, intent(in) :: nder
       integer, intent(in), optional :: zpsp(:)
       type(fragment), intent(in), optional :: fr
     end subroutine promolecular
     module subroutine promolecular_array3(c,f,n,zpsp,fr)
       class(crystal), intent(inout) :: c
       real*8, intent(inout), allocatable :: f(:,:,:)
       integer, intent(in) :: n(3)
       integer, intent(in), optional :: zpsp(:)
       type(fragment), intent(in), optional :: fr
     end subroutine promolecular_array3
     module subroutine void_domains(c,f,isoval,vtot,nvoid,vol,xdeep,rhodeep,errmsg,ilbl)
       class(crystal), intent(inout) :: c
       real*8, intent(in) :: f(:,:,:)
       real*8, intent(in) :: isoval
       real*8, intent(out) :: vtot
       integer, intent(out) :: nvoid
       real*8, allocatable, intent(out) :: vol(:)
       real*8, allocatable, intent(out) :: xdeep(:,:)
       real*8, allocatable, intent(out) :: rhodeep(:)
       character(len=:), allocatable, intent(out) :: errmsg
       integer, allocatable, intent(inout), optional :: ilbl(:,:,:)
     end subroutine void_domains
     module subroutine coord_polyhedron(c,x0,is0,iz0,rmin,rmax,nat,dmin,dmax,nf,vol,ier,dev,ispc)
       class(crystal), intent(inout) :: c
       real*8, intent(in) :: x0(3)
       integer, intent(in) :: is0
       integer, intent(in) :: iz0
       real*8, intent(in) :: rmin
       real*8, intent(in) :: rmax
       integer, intent(out) :: nat
       real*8, intent(out) :: dmin
       real*8, intent(out) :: dmax
       integer, intent(out) :: nf
       real*8, intent(out) :: vol
       integer, intent(out) :: ier
       real*8, intent(out), optional :: dev
       logical, intent(in), optional :: ispc(:)
     end subroutine coord_polyhedron
     elemental module function econ_weight(d,d0) result(w)
       real*8, intent(in) :: d
       real*8, intent(in) :: d0
       real*8 :: w
     end function econ_weight
     module subroutine polyhedron_from_points(xc,xv,nf,vol,ier,dev)
       real*8, intent(in) :: xc(3)
       real*8, intent(in) :: xv(:,:)
       integer, intent(out) :: nf
       real*8, intent(out) :: vol
       integer, intent(out) :: ier
       real*8, intent(out), optional :: dev
     end subroutine polyhedron_from_points
     module subroutine coordination_shape(xc,xv,ish,dev)
       real*8, intent(in) :: xc(3)
       real*8, intent(in) :: xv(:,:)
       integer, intent(out) :: ish(2)
       real*8, intent(out) :: dev(2)
     end subroutine coordination_shape
     module function coordination_shape_name(ish) result(name)
       integer, intent(in) :: ish
       character(len=:), allocatable :: name
     end function coordination_shape_name
     module function get_pack_ratio(c) result (px)
       class(crystal), intent(inout) :: c
       real*8 :: px
     end function get_pack_ratio
     module function vdw_volume(c,relerr,rtable,ratom) result(vvdw)
       use param, only: maxzat0
       class(crystal), intent(inout) :: c
       real*8, intent(in) :: relerr
       real*8, intent(in), optional :: rtable(0:maxzat0)
       real*8, intent(in), optional :: ratom(1:c%ncel)
       real*8 :: vvdw
     end function vdw_volume
     pure module function vdw_volume_npoints(p,relerr) result(n)
       real*8, intent(in) :: p, relerr
       real*8 :: n
     end function vdw_volume_npoints
     pure module subroutine get_kpoints(c,rk,nk)
       class(crystal), intent(in) :: c
       real*8, intent(in) :: rk
       integer, intent(out) :: nk(3)
     end subroutine get_kpoints
     pure module subroutine get_kpoints_ranges(c,rkmax,rk1,rk2,nk)
       class(crystal), intent(in) :: c
       real*8, intent(in) :: rkmax
       real*8, allocatable, intent(out) :: rk1(:), rk2(:)
       integer, allocatable, intent(out) :: nk(:,:)
     end subroutine get_kpoints_ranges
     module subroutine special_kpoints(c,ext,spgnum,lbl,xk,xkp,mkp,ipath,issuper,errmsg,xkeq,ieq)
       class(crystal), intent(in) :: c
       character(len=3), intent(out) :: ext
       integer, intent(out) :: spgnum
       character(len=8), allocatable, intent(out) :: lbl(:)
       real*8, allocatable, intent(out) :: xk(:,:)
       real*8, allocatable, intent(out) :: xkp(:,:)
       real*8, intent(out) :: mkp(3,3)
       integer, allocatable, intent(out) :: ipath(:,:)
       logical, intent(out) :: issuper
       character(len=:), allocatable, intent(out) :: errmsg
       real*8, allocatable, intent(out), optional :: xkeq(:,:)
       integer, allocatable, intent(out), optional :: ieq(:)
     end subroutine special_kpoints
     module subroutine bulk_rattle_seeds(c,nstruct,mag,seed,nseed)
       use crystalseedmod, only: crystalseed
       type(crystal), intent(in) :: c
       integer, intent(in) :: nstruct
       real*8, intent(in) :: mag
       type(crystalseed), allocatable, intent(inout) :: seed(:)
       integer, intent(inout) :: nseed
     end subroutine bulk_rattle_seeds
     module subroutine makeseed(c,seed,copysym,useabr,copybonding)
       use crystalseedmod, only: crystalseed
       class(crystal), intent(in) :: c
       type(crystalseed), intent(out) :: seed
       logical, intent(in) :: copysym
       integer, intent(in), optional :: useabr
       logical, intent(in), optional :: copybonding
     end subroutine makeseed
     module subroutine makeseed_nudged(c,seed,qpt,evec,amplitude,phase)
       use crystalseedmod, only: crystalseed
       class(crystal), intent(in) :: c
       type(crystalseed), intent(out) :: seed
       real*8, intent(in) :: qpt(3)
       complex*16, intent(in) :: evec(:,:)
       real*8, intent(in) :: amplitude, phase
     end subroutine makeseed_nudged
     module subroutine newcell(c,x00,t0,nnew,xnew,isnew,noenv,errmsg,copybonding,ti)
       class(crystal), intent(inout) :: c
       real*8, intent(in) :: x00(3,3)
       real*8, intent(in), optional :: t0(3)
       integer, intent(in), optional :: nnew
       real*8, intent(in), optional :: xnew(:,:)
       integer, intent(in), optional :: isnew(:)
       logical, intent(in), optional :: noenv
       character(len=:), allocatable, intent(out) :: errmsg
       logical, intent(in), optional :: copybonding
       type(thread_info), intent(in), optional :: ti
     end subroutine newcell
     module subroutine supercell_matrix_from_ints(ndim,idim,phonopy,smat,flipped,errmsg)
       integer, intent(in) :: ndim
       integer, intent(in) :: idim(:)
       logical, intent(in) :: phonopy
       integer, intent(out) :: smat(3,3)
       logical, intent(out) :: flipped
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine supercell_matrix_from_ints
     module function vib_calculator_from_name(word) result(id)
       character*(*), intent(in) :: word
       integer :: id
     end function vib_calculator_from_name
     module function vib_calculator_name(id) result(name)
       integer, intent(in) :: id
       character(len=:), allocatable :: name
     end function vib_calculator_name
     module subroutine create_displacements(c,smat0,dist,template,dataset,scfile,verbose,errmsg,ti,rklength,&
        nrandom,rseed,plusminus,axes)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: smat0(3,3)
       real*8, intent(in) :: dist
       character*(*), intent(in) :: template
       character*(*), intent(in) :: dataset
       character*(*), intent(in) :: scfile
       logical, intent(in) :: verbose
       character(len=:), allocatable, intent(out) :: errmsg
       type(thread_info), intent(in), optional :: ti
       real*8, intent(in), optional :: rklength
       integer, intent(in) :: nrandom
       integer, intent(in) :: rseed
       logical, intent(in) :: plusminus
       logical, intent(in) :: axes
     end subroutine create_displacements
     module subroutine disp_count(c,smat,ndisp,nindep,errmsg,axes)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: smat(3,3)
       integer, intent(out) :: ndisp, nindep
       character(len=:), allocatable, intent(out) :: errmsg
       logical, intent(in), optional :: axes
     end subroutine disp_count
     module subroutine create_forces(c,file,dataset,npairs,ridge,verbose,errmsg,ti)
       class(crystal), intent(inout) :: c
       character*(*), intent(in) :: file
       character*(*), intent(in) :: dataset
       integer, intent(in) :: npairs
       real*8, intent(in) :: ridge
       logical, intent(in) :: verbose
       character(len=:), allocatable, intent(out) :: errmsg
       type(thread_info), intent(in), optional :: ti
     end subroutine create_forces
     module function cell_standard(c,toprim,doforce,refine,noenv,errmsg,ti,keepcell) result(x0)
       class(crystal), intent(inout) :: c
       logical, intent(in) :: toprim
       logical, intent(in) :: doforce
       logical, intent(in) :: refine
       logical, intent(in), optional :: noenv
       character(len=:), allocatable, intent(out) :: errmsg
       type(thread_info), intent(in), optional :: ti
       logical, intent(in), optional :: keepcell
       real*8 :: x0(3,3)
     end function cell_standard
     module function cell_niggli(c,noenv,errmsg,ti) result(x0)
       class(crystal), intent(inout) :: c
       logical, intent(in), optional :: noenv
       character(len=:), allocatable, intent(out) :: errmsg
       type(thread_info), intent(in), optional :: ti
       real*8 :: x0(3,3)
     end function cell_niggli
     module function cell_delaunay(c,noenv,errmsg,ti) result(x0)
       class(crystal), intent(inout) :: c
       logical, intent(in), optional :: noenv
       character(len=:), allocatable, intent(out) :: errmsg
       type(thread_info), intent(in), optional :: ti
       real*8 :: x0(3,3)
     end function cell_delaunay
     module subroutine cell_nice_list(c,inice,nc,ic0,cand,errmsg,nmin,doreach)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: inice
       integer, allocatable, intent(out) :: nc(:), ic0(:)
       type(nice_cell), allocatable, intent(out) :: cand(:)
       character(len=:), allocatable, intent(out) :: errmsg
       integer, intent(in), optional :: nmin
       logical, intent(in), optional :: doreach
     end subroutine cell_nice_list
     module subroutine cell_nice_select(c,cand,icrit,ibest,errmsg,doreach,axes)
       class(crystal), intent(inout) :: c
       type(nice_cell), intent(inout) :: cand(:)
       integer, intent(in) :: icrit
       integer, intent(out) :: ibest
       character(len=:), allocatable, intent(out) :: errmsg
       logical, intent(in), optional :: doreach
       logical, intent(in), optional :: axes
     end subroutine cell_nice_select
     module subroutine reorder_atoms(c,iperm,isnneq,errmsg,ti)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: iperm(:)
       logical, intent(in) :: isnneq
       character(len=:), allocatable, intent(out) :: errmsg
       type(thread_info), intent(in), optional :: ti
     end subroutine reorder_atoms
     module subroutine reorder_molecules(c,iperm,errmsg,ti)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: iperm(:)
       character(len=:), allocatable, intent(out) :: errmsg
       type(thread_info), intent(in), optional :: ti
     end subroutine reorder_molecules
     module subroutine reorder_species(c,iperm,errmsg,ti)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: iperm(:)
       character(len=:), allocatable, intent(out) :: errmsg
       type(thread_info), intent(in), optional :: ti
     end subroutine reorder_species
     module subroutine wholemols(c,errmsg,ti)
       class(crystal), intent(inout) :: c
       character(len=:), allocatable, intent(out) :: errmsg
       type(thread_info), intent(in), optional :: ti
     end subroutine wholemols
     module subroutine edit_atom_list(c,nat,iat,remove,merge,duplicate,errmsg,copybonding,ti)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: nat
       integer, intent(in) :: iat(nat)
       logical, intent(in), optional :: remove, merge, duplicate
       character(len=:), allocatable, intent(out) :: errmsg
       logical, intent(in), optional :: copybonding
       type(thread_info), intent(in), optional :: ti
     end subroutine edit_atom_list
     module subroutine bonds_subset(c,imap,nstar,lshift,dropaxis)
       class(crystal), intent(in) :: c
       integer, intent(in) :: imap(:)
       type(neighstar), allocatable, intent(out) :: nstar(:)
       integer, intent(in), optional :: lshift(:,:)
       integer, intent(in), optional :: dropaxis
     end subroutine bonds_subset
     module subroutine substituents(c,icel,nsub,sub)
       class(crystal), intent(in) :: c
       integer, intent(in) :: icel
       integer, intent(out) :: nsub
       type(substituent), allocatable, intent(inout) :: sub(:)
     end subroutine substituents
     module subroutine walk_component(c,i0,lvec0,imem,nat,id,lvec,discrete,&
        skipatom,skipbond,zeroedge,nlvecper,lvecper)
       class(crystal), intent(in) :: c
       integer, intent(in) :: i0, lvec0(3)
       integer, intent(inout) :: imem(:)
       integer, intent(out) :: nat
       integer, allocatable, intent(inout) :: id(:), lvec(:,:)
       logical, intent(out) :: discrete
       logical, intent(in), optional :: skipatom(:)
       integer, intent(in), optional :: skipbond(:,:)
       logical, intent(in), optional :: zeroedge
       integer, intent(out), optional :: nlvecper
       integer, allocatable, intent(inout), optional :: lvecper(:,:)
     end subroutine walk_component
     module subroutine change_atom_species(c,nat,iat,is,copybonding,errmsg,ti)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: nat
       integer, intent(in) :: iat(nat)
       integer, intent(in) :: is
       logical, intent(in), optional :: copybonding
       character(len=:), allocatable, intent(out) :: errmsg
       type(thread_info), intent(in), optional :: ti
     end subroutine change_atom_species
     module subroutine move_atom(c,idx,x,iunit_l,isnneq,dorelative,copybonding,errmsg,ti)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: idx
       real*8, intent(in) :: x(3)
       integer, intent(in) :: iunit_l
       logical, intent(in) :: isnneq
       logical, intent(in) :: dorelative
       logical, intent(in), optional :: copybonding
       character(len=:), allocatable, intent(out) :: errmsg
       type(thread_info), intent(in), optional :: ti
     end subroutine move_atom
     module subroutine move_atom_inplace(c,icel,dx)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: icel
       real*8, intent(in) :: dx(3)
     end subroutine move_atom_inplace
     module subroutine move_molecule_inplace(c,imol,dx)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: imol
       real*8, intent(in) :: dx(3)
     end subroutine move_molecule_inplace
     module subroutine rotate_molecule_inplace(c,imol,drot)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: imol
       real*8, intent(in) :: drot(3,3)
     end subroutine rotate_molecule_inplace
     module subroutine move_atoms_inplace(c,idx,dx)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: idx(:)
       real*8, intent(in) :: dx(3)
     end subroutine move_atoms_inplace
     module subroutine rotate_atoms_inplace(c,idx,lvec,drot)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: idx(:)
       integer, intent(in) :: lvec(:,:)
       real*8, intent(in) :: drot(3,3)
     end subroutine rotate_atoms_inplace
     module subroutine atoms_images(c,idx,lvec)
       class(crystal), intent(in) :: c
       integer, intent(in) :: idx(:)
       integer, allocatable, intent(out) :: lvec(:,:)
     end subroutine atoms_images
     module function atoms_center(c,idx,lvec) result(xcm)
       class(crystal), intent(in) :: c
       integer, intent(in) :: idx(:)
       integer, intent(in) :: lvec(:,:)
       real*8 :: xcm(3)
     end function atoms_center
     module subroutine update_positions(c,rnew)
       class(crystal), intent(inout) :: c
       real*8, intent(in) :: rnew(:,:)
     end subroutine update_positions
     module subroutine add_fragment(c,nat,zat,x,copybonding,nstar0,newbonds,newbondx,errmsg,ti)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: nat
       integer, intent(in) :: zat(nat)
       real*8, intent(in) :: x(3,nat)
       logical, intent(in), optional :: copybonding
       type(neighstar), intent(in), optional :: nstar0(nat)
       integer, intent(in), optional :: newbonds(:,:)
       real*8, intent(in), optional :: newbondx(:,:)
       character(len=:), allocatable, intent(out) :: errmsg
       type(thread_info), intent(in), optional :: ti
     end subroutine add_fragment
     module subroutine replace_fragment(c,ndel,idel,nadd,zat,x,copybonding,nstar0,&
        newbonds,newbondx,errmsg,ti)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: ndel
       integer, intent(in) :: idel(ndel)
       integer, intent(in) :: nadd
       integer, intent(in) :: zat(nadd)
       real*8, intent(in) :: x(3,nadd)
       logical, intent(in), optional :: copybonding
       type(neighstar), intent(in), optional :: nstar0(nadd)
       integer, intent(in), optional :: newbonds(:,:)
       real*8, intent(in), optional :: newbondx(:,:)
       character(len=:), allocatable, intent(out) :: errmsg
       type(thread_info), intent(in), optional :: ti
     end subroutine replace_fragment
     module subroutine update_env_after_move(c)
       class(crystal), intent(inout) :: c
     end subroutine update_env_after_move
     module subroutine rebuild_after_move(c,copybonding,errmsg,ti)
       class(crystal), intent(inout) :: c
       logical, intent(in), optional :: copybonding
       character(len=:), allocatable, intent(out) :: errmsg
       type(thread_info), intent(in), optional :: ti
     end subroutine rebuild_after_move
     module subroutine move_molecule(c,imol,x,iunit_l,dorelative,copybonding,errmsg,ti)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: imol
       real*8, intent(in) :: x(3)
       integer, intent(in) :: iunit_l
       logical, intent(in) :: dorelative
       logical, intent(in), optional :: copybonding
       character(len=:), allocatable, intent(out) :: errmsg
       type(thread_info), intent(in), optional :: ti
     end subroutine move_molecule
     module subroutine rotate_molecule(c,imol,euler,quat,rmat,copybonding,errmsg,ti)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: imol
       real*8, intent(in), optional :: euler(3)
       real*8, intent(in), optional :: quat(4)
       real*8, intent(in), optional :: rmat(3,3)
       logical, intent(in), optional :: copybonding
       character(len=:), allocatable, intent(out) :: errmsg
       type(thread_info), intent(in), optional :: ti
     end subroutine rotate_molecule
     module subroutine move_cell(c,iaxis,x,iunit_l,dorelative,dofraction,copybonding,errmsg,ti)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: iaxis
       real*8, intent(in) :: x
       integer, intent(in) :: iunit_l
       logical, intent(in) :: dorelative, dofraction
       logical, intent(in), optional :: copybonding
       character(len=:), allocatable, intent(out) :: errmsg
       type(thread_info), intent(in), optional :: ti
     end subroutine move_cell
     module subroutine move_cell_all(c,aa,bb,copybonding,errmsg,ti)
       class(crystal), intent(inout) :: c
       real*8, intent(in) :: aa(3), bb(3)
       logical, intent(in), optional :: copybonding
       character(len=:), allocatable, intent(out) :: errmsg
       type(thread_info), intent(in), optional :: ti
     end subroutine move_cell_all
     module subroutine cell_orient(c,ivec,isdir,iaxis,prim,x0,errmsg)
       class(crystal), intent(in) :: c
       integer, intent(in) :: ivec(3)
       logical, intent(in) :: isdir
       integer, intent(in) :: iaxis
       logical, intent(in) :: prim
       real*8, intent(out) :: x0(3,3)
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine cell_orient
     module subroutine cell_origin(c,itype,id,t0,errmsg)
       class(crystal), intent(in) :: c
       integer, intent(in) :: itype
       integer, intent(in) :: id
       real*8, intent(out) :: t0(3)
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine cell_origin
     module subroutine vacuum_info(c,iaxis,keepmol,vac,thick,cut,cutpos,ubot,cutat)
       class(crystal), intent(in) :: c
       integer, intent(in) :: iaxis
       logical, intent(in) :: keepmol
       real*8, intent(out) :: vac, thick
       real*8, intent(in), optional :: cut
       real*8, intent(out), optional :: cutpos
       real*8, intent(out), optional :: ubot
       integer, intent(in), optional :: cutat
     end subroutine vacuum_info
     module subroutine set_vacuum(c,iaxis,vac,ipos,orthogonal,keepmol,cut,copybonding,errmsg,changed,ti)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: iaxis
       real*8, intent(in) :: vac
       integer, intent(in) :: ipos
       logical, intent(in) :: orthogonal, keepmol
       real*8, intent(in), optional :: cut
       logical, intent(in), optional :: copybonding
       character(len=:), allocatable, intent(out) :: errmsg
       logical, intent(out), optional :: changed
       type(thread_info), intent(in), optional :: ti
     end subroutine set_vacuum
     module subroutine add_atom(c,is,x,iunit_l,isnneq,copybonding,bondto,bondx,errmsg,ti)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: is
       real*8, intent(in) :: x(3)
       integer, intent(in) :: iunit_l
       logical, intent(in) :: isnneq
       logical, intent(in), optional :: copybonding
       integer, intent(in), optional :: bondto
       real*8, intent(in), optional :: bondx(3)
       character(len=:), allocatable, intent(out) :: errmsg
       type(thread_info), intent(in), optional :: ti
     end subroutine add_atom
     pure module function find_bond(c,iat1,iat2,lvec)
       class(crystal), intent(in) :: c
       integer, intent(in) :: iat1, iat2
       integer, intent(in) :: lvec(3)
       integer :: find_bond
     end function find_bond
     module subroutine remove_bond(c,iat1,iat2,lvec)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: iat1, iat2
       integer, intent(in) :: lvec(3)
     end subroutine remove_bond
     module subroutine set_bond_order(c,iat1,iat2,lvec,order)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: iat1, iat2
       integer, intent(in) :: lvec(3)
       integer, intent(in) :: order
     end subroutine set_bond_order
     module subroutine add_bond(c,iat1,iat2,lvec,order)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: iat1, iat2
       integer, intent(in) :: lvec(3)
       integer, intent(in) :: order
     end subroutine add_bond
     module subroutine pointgroup(c,leqv,rotm)
       class(crystal), intent(in) :: c
       integer, intent(out) :: leqv
       real*8, allocatable, intent(inout) :: rotm(:,:,:)
     end subroutine pointgroup
     module function pointgroup_symbol(nops,rotm) result(symb)
       integer, intent(in) :: nops
       real*8, intent(in) :: rotm(3,3,nops)
       character*3 :: symb
     end function pointgroup_symbol
     module function sitesymm(c,x0,eps0,leqv,lrotm)
       class(crystal), intent(in) :: c
       real*8, intent(in) :: x0(3)
       real*8, intent(in), optional :: eps0
       character*3 :: sitesymm
       integer, optional :: leqv
       real*8, optional :: lrotm(3,3,48)
     end function sitesymm
     module subroutine symeqv(c,xp0,mmult,vec,irotm,icenv,eps0)
       class(crystal), intent(in) :: c
       real*8, intent(in) :: xp0(3)
       integer, intent(out) :: mmult
       real*8, allocatable, intent(inout), optional :: vec(:,:)
       integer, allocatable, intent(inout), optional :: irotm(:)
       integer, allocatable, intent(inout), optional :: icenv(:)
       real*8, intent(in), optional :: eps0
     end subroutine symeqv
     module function get_mult(c,x0) result (mult)
       class(crystal), intent(in) :: c
       real*8, intent(in) :: x0(3)
       integer :: mult
     end function get_mult
     module subroutine spglib_wrap(c,spg,usenneq,errmsg,useidx,ti)
       class(crystal), intent(in) :: c
       type(SpglibDataset), intent(inout) :: spg
       logical, intent(in) :: usenneq
       character(len=:), allocatable, intent(out) :: errmsg
       logical, intent(in), optional :: useidx
       type(thread_info), intent(in), optional :: ti
     end subroutine spglib_wrap
     module subroutine spgtowyc(c,spg)
       class(crystal), intent(inout) :: c
       type(SpglibDataset), intent(inout), optional :: spg
     end subroutine spgtowyc
     module subroutine wyckoff_sites(c,nx,x,ityp,wyc)
       class(crystal), intent(in) :: c
       integer, intent(in) :: nx
       real*8, intent(in) :: x(3,nx)
       integer, intent(in) :: ityp(nx)
       character*1, intent(out) :: wyc(nx)
     end subroutine wyckoff_sites
     module subroutine calcsym(c,usenneq,errmsg,ti)
       class(crystal), intent(inout) :: c
       logical, intent(in) :: usenneq
       character(len=:), allocatable, intent(out) :: errmsg
       type(thread_info), intent(in), optional :: ti
     end subroutine calcsym
     module subroutine reduceatoms(c,name,errmsg,occ)
       class(crystal), intent(inout) :: c
       character*10, intent(in) :: name(:)
       character(len=:), allocatable, intent(out) :: errmsg
       real*8, intent(in), optional :: occ(:)
     end subroutine reduceatoms
     module subroutine guess_spg(c,level)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: level
     end subroutine guess_spg
     module subroutine clearsym(c,cel2neq)
       class(crystal), intent(inout) :: c
       logical, intent(in), optional :: cel2neq
     end subroutine clearsym
     module subroutine checkgroup(c)
       class(crystal), intent(inout) :: c
     end subroutine checkgroup
     module subroutine symop_subgroup(c,del,lkeep)
       class(crystal), intent(in) :: c
       logical, intent(in) :: del(:)
       logical, intent(out) :: lkeep(:)
     end subroutine symop_subgroup
     module subroutine reduce_symmetry(c,del,errmsg,ti)
       class(crystal), intent(inout) :: c
       logical, intent(in) :: del(:)
       character(len=:), allocatable, intent(out) :: errmsg
       type(thread_info), intent(in), optional :: ti
     end subroutine reduce_symmetry
     module subroutine getiws(c,xorigin,ntetrag,tetrag)
       class(crystal), intent(in) :: c
       real*8, intent(in) :: xorigin(3)
       integer, intent(out), optional :: ntetrag
       real*8, allocatable, intent(inout), optional :: tetrag(:,:,:)
     end subroutine getiws
     module subroutine calcmolsym(c,pg,errmsg)
       class(crystal), intent(inout) :: c
       type(point_group), intent(inout) :: pg
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine calcmolsym
     module subroutine symmetrize_molecule(c,errmsg)
       class(crystal), intent(inout) :: c
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine symmetrize_molecule
     module subroutine powder(c,mode,th2ini0,th2end0,lambda0,fpol,npts,sigma,ishard,&
        th2p,ip,hvecp,discardp,t,ih,errmsg)
       class(crystal), intent(in) :: c
       integer, intent(in) :: mode
       real*8, intent(in) :: th2ini0, th2end0
       real*8, intent(in) :: lambda0
       real*8, intent(in) :: fpol
       integer, intent(in), optional :: npts
       real*8, intent(in), optional :: sigma
       logical, intent(in), optional :: ishard
       real*8, allocatable, intent(inout), optional :: th2p(:)
       real*8, allocatable, intent(inout), optional :: ip(:)
       integer, allocatable, intent(inout), optional :: hvecp(:,:)
       real*8, intent(in), optional :: discardp
       real*8, allocatable, intent(inout), optional :: t(:)
       real*8, allocatable, intent(inout), optional :: ih(:)
       character(len=:), allocatable, intent(out), optional :: errmsg
     end subroutine powder
     module subroutine rdf(c,rini,rend,sigma,ishard,npts,t,ih,npairs0,ipairs0,ihat,intpeak)
       class(crystal), intent(inout) :: c
       real*8, intent(in) :: rini
       real*8, intent(in) :: rend
       real*8, intent(in) :: sigma
       logical, intent(in) :: ishard
       integer, intent(in) :: npts
       real*8, allocatable, intent(inout) :: t(:)
       real*8, allocatable, intent(inout) :: ih(:)
       integer, intent(in), optional :: npairs0
       integer, intent(in), optional :: ipairs0(:,:)
       real*8, allocatable, intent(inout), optional :: ihat(:,:)
       real*8, intent(in), optional :: intpeak(:)
     end subroutine rdf
     module subroutine amd(c,imax,res)
       class(crystal), intent(inout) :: c
       integer, intent(in) :: imax
       real*8, intent(out) :: res(imax)
     end subroutine amd
     module subroutine struct_report(c,lcrys,lq)
       class(crystal), intent(inout) :: c
       logical, intent(in) :: lcrys
       logical, intent(in) :: lq
     end subroutine struct_report
     module subroutine struct_report_symmetry(c)
       class(crystal), intent(in) :: c
     end subroutine struct_report_symmetry
     module subroutine struct_report_symxyz(c,strfin,hmsym,axcr)
       class(crystal), intent(in) :: c
       character(len=mlen), intent(out), optional :: strfin(c%neqv*c%ncv)
       character(len=mlen), intent(out), optional :: hmsym(c%neqv*c%ncv)
       real*8, intent(out), optional :: axcr(3,c%neqv*c%ncv)
     end subroutine struct_report_symxyz
     module subroutine list_symelems(c,ncell,border,se,iop,typesonly)
       class(crystal), intent(in) :: c
       integer, intent(in) :: ncell(3)
       logical, intent(in) :: border
       type(symelem_list), intent(inout) :: se
       integer, intent(in), optional :: iop(:)
       logical, intent(in), optional :: typesonly
     end subroutine list_symelems
     module subroutine elem_box_set(b,o,v,ok)
       class(elem_box), intent(inout) :: b
       real*8, intent(in) :: o(3)
       real*8, intent(in) :: v(3,3)
       logical, intent(out) :: ok
     end subroutine elem_box_set
     module subroutine clip_point_box(b,x0,ok,onfar)
       type(elem_box), intent(in) :: b
       real*8, intent(in) :: x0(3)
       logical, intent(out) :: ok
       logical, intent(out), optional :: onfar
     end subroutine clip_point_box
     module subroutine clip_line_box(b,x0,dir,ok,s1,s2,onfar)
       type(elem_box), intent(in) :: b
       real*8, intent(in) :: x0(3)
       real*8, intent(in) :: dir(3)
       logical, intent(out) :: ok
       real*8, intent(out) :: s1
       real*8, intent(out) :: s2
       logical, intent(out), optional :: onfar
     end subroutine clip_line_box
     module subroutine clip_plane_box(b,x0,nrm,ok,cen,npt,xpt,onfar)
       type(elem_box), intent(in) :: b
       real*8, intent(in) :: x0(3)
       real*8, intent(in) :: nrm(3)
       logical, intent(out) :: ok
       real*8, intent(out) :: cen(3)
       integer, intent(out), optional :: npt
       real*8, intent(out), optional :: xpt(3,elem_maxpt)
       logical, intent(out), optional :: onfar
     end subroutine clip_plane_box
     module subroutine symop_classify(c,rmat,cl)
       class(crystal), intent(in) :: c
       real*8, intent(in) :: rmat(3,3)
       type(symop_class), intent(inout) :: cl
     end subroutine symop_classify
     module function symop_symbol(c,cl,tint,tred) result(slabel)
       class(crystal), intent(in) :: c
       type(symop_class), intent(in) :: cl
       real*8, intent(in) :: tint(3)
       real*8, intent(out), optional :: tred(3)
       character(len=symlen) :: slabel
     end function symop_symbol
     module subroutine symelem_type_mask(se,iop,mask)
       type(symelem_list), intent(in) :: se
       integer, intent(in) :: iop(:)
       logical, intent(out) :: mask(:)
     end subroutine symelem_type_mask
     module subroutine symelem_list_end(se)
       class(symelem_list), intent(inout) :: se
     end subroutine symelem_list_end
     module subroutine struct_write_json(c,json,p)
       use json_module, only: json_value, json_core
       class(crystal), intent(inout) :: c
       type(json_core), intent(inout) :: json
       type(json_value), pointer, intent(inout) :: p
     end subroutine struct_write_json
     module subroutine write_any_file(c,file,errmsg,iwformat,rklength,nosym,cartesian,&
        docell,ti,forces,verbose,external)
       class(crystal), intent(inout) :: c
       character*(*), intent(in) :: file
       character(len=:), allocatable, intent(inout) :: errmsg
       integer, intent(in), optional :: iwformat
       real*8, intent(in), optional :: rklength
       logical, intent(in), optional :: nosym
       logical, intent(in), optional :: cartesian
       logical, intent(in), optional :: docell
       type(thread_info), intent(in), optional :: ti
       logical, intent(in), optional :: forces
       logical, intent(in), optional :: verbose
       logical, intent(in), optional :: external
     end subroutine write_any_file
     module subroutine write_mol(c,file,isformat,ix0,doborder0,onemotif0,molmotif0,&
        environ0,renv0,lnmer0,nmer0,rsph0,xsph0,rcub0,xcub0,usenames0,rklength0,&
        nosym0,cartesian0,verbose0,external0,luout,ti)
       class(crystal), intent(inout) :: c
       character*(*), intent(in) :: file
       integer, intent(in) :: isformat
       integer, intent(in), optional :: ix0(3)
       logical, intent(in), optional :: doborder0, onemotif0, molmotif0, environ0
       real*8, intent(in), optional :: renv0
       logical, intent(in), optional :: lnmer0
       integer, intent(in), optional :: nmer0
       real*8, intent(in), optional :: rsph0, xsph0(3)
       real*8, intent(in), optional :: rcub0, xcub0(3)
       logical, intent(in), optional :: usenames0
       real*8, intent(in), optional :: rklength0
       logical, intent(in), optional :: nosym0, cartesian0, verbose0, external0
       integer, intent(out), optional :: luout
       type(thread_info), intent(in), optional :: ti
     end subroutine write_mol
     module subroutine write_3dmodel(c,file,fmt,ix0,doborder0,onemotif0,molmotif0,&
        docell0,domolcell0,rsph0,xsph0,rcub0,xcub0,gr0,ti)
       use graphics, only: grhandle
       class(crystal), intent(inout) :: c
       character*(*), intent(in) :: file
       character*3, intent(in) :: fmt
       integer, intent(in), optional :: ix0(3)
       logical, intent(in), optional :: doborder0, onemotif0, molmotif0
       logical, intent(in), optional :: docell0, domolcell0
       real*8, intent(in), optional :: rsph0, xsph0(3)
       real*8, intent(in), optional :: rcub0, xcub0(3)
       type(grhandle), intent(out), optional :: gr0
       type(thread_info), intent(in), optional :: ti
     end subroutine write_3dmodel
     module subroutine write_espresso(c,file,rklength,ti,forces)
       class(crystal), intent(in) :: c
       character*(*), intent(in) :: file
       real*8, intent(in), optional :: rklength
       type(thread_info), intent(in), optional :: ti
       logical, intent(in), optional :: forces
     end subroutine write_espresso
     module subroutine write_vasp(c,file,verbose,append,ti)
       class(crystal), intent(in) :: c
       character*(*), intent(in) :: file
       logical, intent(in) :: verbose
       logical, intent(in), optional :: append
       type(thread_info), intent(in), optional :: ti
     end subroutine write_vasp
     module subroutine write_abinit(c,file,ti)
       class(crystal), intent(in) :: c
       character*(*), intent(in) :: file
       type(thread_info), intent(in), optional :: ti
     end subroutine write_abinit
     module subroutine write_elk(c,file,ti)
       class(crystal), intent(in) :: c
       character*(*), intent(in) :: file
       type(thread_info), intent(in), optional :: ti
     end subroutine write_elk
     module subroutine write_gaussian(c,file,ti)
       class(crystal), intent(in) :: c
       character*(*), intent(in) :: file
       type(thread_info), intent(in), optional :: ti
     end subroutine write_gaussian
     module subroutine write_tessel(c,file,ti)
       class(crystal), intent(in) :: c
       character*(*), intent(in) :: file
       type(thread_info), intent(in), optional :: ti
     end subroutine write_tessel
     module subroutine write_critic(c,file,ti)
       class(crystal), intent(in) :: c
       character*(*), intent(in) :: file
       type(thread_info), intent(in), optional :: ti
     end subroutine write_critic
     module subroutine write_cif(c,file,usesym0,ti)
       class(crystal), intent(in) :: c
       character*(*), intent(in) :: file
       logical, intent(in) :: usesym0
       type(thread_info), intent(in), optional :: ti
     end subroutine write_cif
     module subroutine write_d12(c,file,dosym,doexternal,ti,errmsg)
       class(crystal), intent(in) :: c
       character*(*), intent(in) :: file
       logical, intent(in) :: dosym
       logical, intent(in) :: doexternal
       type(thread_info), intent(in), optional :: ti
       character(len=:), allocatable, intent(inout), optional :: errmsg
     end subroutine write_d12
     module subroutine write_res(c,file,dosym,ti)
       class(crystal), intent(in) :: c
       character*(*), intent(in) :: file
       integer, intent(in) :: dosym
       type(thread_info), intent(in), optional :: ti
     end subroutine write_res
     module subroutine write_escher(c,file,ti)
       class(crystal), intent(in) :: c
       character*(*), intent(in) :: file
       type(thread_info), intent(in), optional :: ti
     end subroutine write_escher
     module subroutine write_db(c,file,ti)
       class(crystal), intent(in) :: c
       character*(*), intent(in) :: file
       type(thread_info), intent(in), optional :: ti
     end subroutine write_db
     module subroutine write_gulp(c,file,ti)
       class(crystal), intent(inout) :: c
       character*(*), intent(in) :: file
       type(thread_info), intent(in), optional :: ti
     end subroutine write_gulp
     module subroutine write_lammps(c,file,ti,errmsg)
       class(crystal), intent(in) :: c
       character*(*), intent(in) :: file
       type(thread_info), intent(in), optional :: ti
       character(len=:), allocatable, intent(inout), optional :: errmsg
     end subroutine write_lammps
     module subroutine write_siesta_fdf(c,file,ti)
       class(crystal), intent(in) :: c
       character*(*), intent(in) :: file
       type(thread_info), intent(in), optional :: ti
     end subroutine write_siesta_fdf
     module subroutine write_siesta_in(c,file,ti)
       class(crystal), intent(in) :: c
       character*(*), intent(in) :: file
       type(thread_info), intent(in), optional :: ti
     end subroutine write_siesta_in
     module subroutine write_dftbp_hsd(c,file,ti)
       class(crystal), intent(in) :: c
       character*(*), intent(in) :: file
       type(thread_info), intent(in), optional :: ti
     end subroutine write_dftbp_hsd
     module subroutine write_dftbp_gen(c,file,lu0,ti)
       class(crystal), intent(in) :: c
       character*(*), intent(in) :: file
       integer, intent(in), optional :: lu0
       type(thread_info), intent(in), optional :: ti
     end subroutine write_dftbp_gen
     module subroutine write_pyscf(c,file,ti)
       class(crystal), intent(in) :: c
       character*(*), intent(in) :: file
       type(thread_info), intent(in), optional :: ti
     end subroutine write_pyscf
     module subroutine write_fhi(c,file,frac,rklength,ti,errmsg)
       class(crystal), intent(in) :: c
       character*(*), intent(in) :: file
       logical, intent(in) :: frac
       real*8, intent(in), optional :: rklength
       type(thread_info), intent(in), optional :: ti
       character(len=:), allocatable, intent(inout), optional :: errmsg
     end subroutine write_fhi
     module subroutine write_tinkerfrac(c,file,ti,errmsg)
       class(crystal), intent(in) :: c
       character*(*), intent(in) :: file
       type(thread_info), intent(in), optional :: ti
       character(len=:), allocatable, intent(inout), optional :: errmsg
     end subroutine write_tinkerfrac
     module subroutine write_pdb(c,corig,file,cp,cpcel,ixzassign,pdbstrong,ti)
       class(crystal), intent(in) :: c
       class(crystal), intent(in) :: corig
       character*(*), intent(in) :: file
       type(cp_type), intent(in), optional :: cp(:)
       type(cp_type), intent(in), optional :: cpcel(:)
       integer, intent(in), optional :: ixzassign(:)
       real*8, intent(in), optional :: pdbstrong
       type(thread_info), intent(in), optional :: ti
     end subroutine write_pdb
     module subroutine write_castep_cell(c,file,rklength,ti)
       class(crystal), intent(in) :: c
       character*(*), intent(in) :: file
       real*8, intent(in), optional :: rklength
       type(thread_info), intent(in), optional :: ti
     end subroutine write_castep_cell
     module subroutine write_alamode(c,file,ti)
       class(crystal), intent(in) :: c
       character*(*), intent(in) :: file
       type(thread_info), intent(in), optional :: ti
     end subroutine write_alamode
     module subroutine writegrid_cube(c,g,file,onlyheader,binary,xd0,x00,ishift0,ti)
       class(crystal), intent(in) :: c
       real*8, intent(in), allocatable :: g(:,:,:)
       character*(*), intent(in) :: file
       logical, intent(in) :: onlyheader
       logical, intent(in) :: binary
       real*8, intent(in), optional :: xd0(3,3)
       real*8, intent(in), optional :: x00(3)
       integer, intent(in), optional :: ishift0(3)
       type(thread_info), intent(in), optional :: ti
     end subroutine writegrid_cube
     module subroutine writegrid_vasp(c,g,file,onlyheader,nov,ishift0,ti)
       class(crystal), intent(in) :: c
       real*8, intent(in), allocatable :: g(:,:,:)
       character*(*), intent(in) :: file
       logical, intent(in) :: onlyheader
       logical, intent(in) :: nov
       integer, intent(in), optional :: ishift0(3)
       type(thread_info), intent(in), optional :: ti
     end subroutine writegrid_vasp
     module subroutine writegrid_xsf(c,g,file,onlyheader,ishift0,ti)
       class(crystal), intent(in) :: c
       real*8, intent(in), allocatable :: g(:,:,:)
       character*(*), intent(in) :: file
       logical, intent(in) :: onlyheader
       integer, intent(in), optional :: ishift0(3)
       type(thread_info), intent(in), optional :: ti
     end subroutine writegrid_xsf
     !xx! vibrations type
     pure module subroutine vibrations_end(v,keepfc2,keepvibs)
       class(vibrations), intent(inout) :: v
       logical, intent(in), optional :: keepfc2
       logical, intent(in), optional :: keepvibs
     end subroutine vibrations_end
     module subroutine vibrations_read_file(v,c,file,sline,ivformat,errmsg,ti)
       class(vibrations), intent(inout) :: v
       type(crystal), intent(inout) :: c
       character*(*), intent(in) :: file, sline
       integer, intent(in) :: ivformat
       character(len=:), allocatable, intent(out) :: errmsg
       type(thread_info), intent(in), optional :: ti
     end subroutine vibrations_read_file
     module subroutine vibrations_read_born(v,c,file,ngpts,doreal,verbose,errmsg,ti)
       class(vibrations), intent(inout) :: v
       type(crystal), intent(inout) :: c
       character*(*), intent(in) :: file
       integer, intent(in) :: ngpts
       logical, intent(in) :: doreal
       logical, intent(in) :: verbose
       character(len=:), allocatable, intent(out) :: errmsg
       type(thread_info), intent(in), optional :: ti
     end subroutine vibrations_read_born
     module subroutine vibrations_load_dynmat(v,c,sline,verbose,errmsg,ti)
       class(vibrations), intent(inout) :: v
       type(crystal), intent(inout) :: c
       character*(*), intent(in) :: sline
       logical, intent(in) :: verbose
       character(len=:), allocatable, intent(out) :: errmsg
       type(thread_info), intent(in), optional :: ti
     end subroutine vibrations_load_dynmat
     pure module subroutine vibrations_clear_born(v)
       class(vibrations), intent(inout) :: v
     end subroutine vibrations_clear_born
     module subroutine vibrations_print_summary(v)
       class(vibrations), intent(inout) :: v
     end subroutine vibrations_print_summary
     module subroutine vibrations_print_fc2(v,c,disteps,fc2eps,environ)
       class(vibrations), intent(inout) :: v
       type(crystal), intent(inout) :: c
       real*8, intent(in), optional :: disteps, fc2eps
       logical, intent(in), optional :: environ
     end subroutine vibrations_print_fc2
     module subroutine vibrations_print_freq(v,c,id)
       class(vibrations), intent(inout) :: v
       type(crystal), intent(in) :: c
       integer, intent(in) :: id
     end subroutine vibrations_print_freq
     module subroutine vibrations_write_freq(v,c,file,verbose,errmsg)
       class(vibrations), intent(inout) :: v
       type(crystal), intent(in) :: c
       character*(*), intent(in) :: file
       logical, intent(in) :: verbose
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine vibrations_write_freq
     module subroutine vibrations_print_eigenvector(v,c,ifreq,idq,cartesian)
       class(vibrations), intent(inout) :: v
       type(crystal), intent(in) :: c
       integer, intent(in) :: ifreq, idq
       logical, intent(in) :: cartesian
     end subroutine vibrations_print_eigenvector
     module subroutine vibrations_check_fc2(v,c,verbose,errmsg)
       class(vibrations), intent(inout) :: v
       type(crystal), intent(inout) :: c
       logical, intent(in) :: verbose
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine vibrations_check_fc2
     module subroutine vibrations_apply_acoustic(v,c,verbose)
       class(vibrations), intent(inout) :: v
       type(crystal), intent(inout) :: c
       logical, intent(in), optional :: verbose
     end subroutine vibrations_apply_acoustic
     module subroutine vibrations_write_fc2(v,c,sline,verbose,errmsg)
       class(vibrations), intent(inout) :: v
       type(crystal), intent(inout) :: c
       character*(*), intent(in) :: sline
       logical, intent(in) :: verbose
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine vibrations_write_fc2
     module subroutine vibrations_calculate_q(v,c,q,errmsg,freqo,veco,projo)
       class(vibrations), intent(inout) :: v
       type(crystal), intent(inout) :: c
       real*8, intent(in) :: q(3)
       character(len=:), allocatable, intent(out) :: errmsg
       real*8, intent(inout), allocatable, optional :: freqo(:)
       complex*16, intent(inout), allocatable, optional :: veco(:,:)
       real*8, intent(inout), allocatable, optional :: projo(:,:)
     end subroutine vibrations_calculate_q
     module subroutine vibrations_calculate_vs(v,c,q,vs)
       class(vibrations), intent(inout) :: v
       type(crystal), intent(inout) :: c
       real*8, intent(in) :: q(3)
       real*8, intent(out) :: vs(3)
     end subroutine vibrations_calculate_vs
     module subroutine vibrations_calculate_vs_prepare(v,c,q,vs,verbose)
       class(vibrations), intent(inout) :: v
       type(crystal), intent(inout) :: c
       real*8, intent(in) :: q(3)
       real*8, intent(out) :: vs(3)
       logical, intent(in) :: verbose
     end subroutine vibrations_calculate_vs_prepare
     module subroutine vibrations_calculate_thermo(v,t,cutoff,zpe,fvib,svib,cv,nused,ntot,nimag,freqo,wq,&
        nneg,nqbad,fmin,cuteff,nlow,proj,fpart)
       class(vibrations), intent(in) :: v
       real*8, intent(in) :: t
       real*8, intent(in) :: cutoff
       real*8, intent(out) :: zpe, fvib, svib, cv
       integer, intent(out) :: nused, ntot, nimag
       real*8, intent(in), optional :: freqo(:,:)
       integer, intent(in), optional :: wq(:)
       integer, intent(out), optional :: nneg, nqbad
       real*8, intent(out), optional :: fmin, cuteff
       integer, intent(in), optional :: nlow(:)
       real*8, intent(in), optional :: proj(:,:,:)
       real*8, intent(out), optional :: fpart(3)
     end subroutine vibrations_calculate_thermo
     module subroutine xdebye_select(nt,t,fvib,natom,f0,freq,wq,verbose,npoly,nein,par,r2,dfmax,errmsg,&
        npfix,nefix)
       integer, intent(in) :: nt
       real*8, intent(in) :: t(nt), fvib(nt)
       integer, intent(in) :: natom
       real*8, intent(in) :: f0
       real*8, intent(in) :: freq(:,:)
       integer, intent(in) :: wq(:)
       logical, intent(in) :: verbose
       integer, intent(out) :: npoly, nein
       real*8, allocatable, intent(out) :: par(:)
       real*8, intent(out) :: r2, dfmax
       character(len=:), allocatable, intent(out) :: errmsg
       integer, intent(in) :: npfix, nefix
     end subroutine xdebye_select
     module subroutine xdebye_eval(t,natom,f0,npoly,nein,par,f,s,cv)
       real*8, intent(in) :: t
       integer, intent(in) :: natom
       real*8, intent(in) :: f0
       integer, intent(in) :: npoly, nein
       real*8, intent(in) :: par(:)
       real*8, intent(out) :: f, s, cv
     end subroutine xdebye_eval
     module function xdebye_line(f0,npoly,nein,par) result(line)
       real*8, intent(in) :: f0
       integer, intent(in) :: npoly, nein
       real*8, intent(in) :: par(:)
       character(len=:), allocatable :: line
     end function xdebye_line
     module subroutine vibrations_mesh_freqs(v,c,nk,qshift,freq,errmsg,wq,nirr,nopmesh,nopfc2,qpt,proj,pdim)
       class(vibrations), intent(inout) :: v
       type(crystal), intent(inout) :: c
       integer, intent(in) :: nk(3)
       real*8, intent(in) :: qshift(3)
       real*8, allocatable, intent(inout) :: freq(:,:)
       character(len=:), allocatable, intent(out) :: errmsg
       integer, allocatable, intent(out), optional :: wq(:)
       integer, intent(out), optional :: nirr
       integer, intent(out), optional :: nopmesh, nopfc2
       real*8, allocatable, intent(out), optional :: qpt(:,:)
       real*8, allocatable, intent(out), optional :: proj(:,:,:)
       integer, intent(out), optional :: pdim(3)
     end subroutine vibrations_mesh_freqs
     module subroutine vibrations_commensurate_freqs(v,c,freq,qpt,errmsg,proj,pdim)
       class(vibrations), intent(inout) :: v
       type(crystal), intent(inout) :: c
       real*8, allocatable, intent(inout) :: freq(:,:)
       real*8, allocatable, intent(inout) :: qpt(:,:)
       character(len=:), allocatable, intent(out) :: errmsg
       real*8, allocatable, intent(out), optional :: proj(:,:,:)
       integer, intent(out), optional :: pdim(3)
     end subroutine vibrations_commensurate_freqs
     module subroutine vibrations_write_dropped(v,file,cut,freq,qpt,errmsg,wq,nlow)
       class(vibrations), intent(in) :: v
       character*(*), intent(in) :: file
       real*8, intent(in) :: cut
       real*8, intent(in) :: freq(:,:)
       real*8, intent(in) :: qpt(:,:)
       character(len=:), allocatable, intent(out) :: errmsg
       integer, intent(in), optional :: wq(:)
       integer, intent(in), optional :: nlow(:)
     end subroutine vibrations_write_dropped
     module subroutine vibrations_write_dos(v,c,file,nk,qshift,sigma,npts,verbose,errmsg,freqo,wq)
       class(vibrations), intent(inout) :: v
       type(crystal), intent(in) :: c
       character*(*), intent(in) :: file
       integer, intent(in) :: nk(3)
       real*8, intent(in) :: qshift(3)
       real*8, intent(in) :: sigma
       integer, intent(in) :: npts
       logical, intent(in) :: verbose
       character(len=:), allocatable, intent(out) :: errmsg
       real*8, intent(in), optional :: freqo(:,:)
       integer, intent(in), optional :: wq(:)
     end subroutine vibrations_write_dos
     module subroutine vibrations_trim_fc2(v,c,dist,verbose)
       class(vibrations), intent(inout) :: v
       type(crystal), intent(inout) :: c
       real*8, intent(in) :: dist
       logical, intent(in), optional :: verbose
     end subroutine vibrations_trim_fc2
     module subroutine vibrations_zero_fc2(v,c,eps0,verbose)
       class(vibrations), intent(inout) :: v
       type(crystal), intent(inout) :: c
       real*8, intent(in) :: eps0
       logical, intent(in), optional :: verbose
     end subroutine vibrations_zero_fc2
     module subroutine vibrations_phonon_rattle(v,c,temp,seed)
       use crystalseedmod, only: crystalseed
       class(vibrations), intent(inout) :: v
       type(crystal), intent(inout) :: c
       real*8, intent(in) :: temp
       type(crystalseed), intent(out) :: seed
     end subroutine vibrations_phonon_rattle
     !xx! xrpd_sfcache type
     module subroutine xrpd_sfcache_init(s,nspc,th2end,lambda,amax)
       class(xrpd_sfcache), intent(inout) :: s
       integer, intent(in) :: nspc
       real*8, intent(in) :: th2end
       real*8, intent(in) :: lambda
       real*8, intent(in) :: amax(3)
     end subroutine xrpd_sfcache_init
     module subroutine xrpd_sfcache_end(s)
       class(xrpd_sfcache), intent(inout) :: s
     end subroutine xrpd_sfcache_end
     !xx! xrpd_peaklist type
     module subroutine xrpd_peaklist_end(p)
       class(xrpd_peaklist), intent(inout) :: p
     end subroutine xrpd_peaklist_end
     module subroutine xrpd_peaks_from_crystal_powder(p,c,th2ini0,th2end0,lambda0,fpol,usehvecp,calcderivs,&
        errmsg,gg,sfc)
       class(xrpd_peaklist), intent(inout) :: p
       type(crystal), intent(in) :: c
       real*8, intent(in) :: th2ini0, th2end0
       real*8, intent(in) :: lambda0
       real*8, intent(in) :: fpol
       logical, intent(in) :: usehvecp
       logical, intent(in) :: calcderivs
       character(len=:), allocatable, intent(out) :: errmsg
       real*8, intent(in), optional :: gg(3,3)
       type(xrpd_sfcache), intent(inout), optional :: sfc
     end subroutine xrpd_peaks_from_crystal_powder
     module subroutine xrpd_peaks_from_peaks_file(p,file,errmsg)
       class(xrpd_peaklist), intent(inout) :: p
       character*(*), intent(in) :: file
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine xrpd_peaks_from_peaks_file
     module subroutine xrpd_peaks_from_profile_file(p,xyfile,rms,errmsg,verbose0,&
        ymax_detect0,nadj0,pkinput,xorig,yorig,ycalc,lambda0,fwhmmax0,dropbroad0,nbroad,fbroad)
       class(xrpd_peaklist), intent(inout) :: p
       character*(*), intent(in) :: xyfile
       real*8, intent(out) :: rms
       character(len=:), allocatable, intent(out) :: errmsg
       logical, intent(in), optional :: verbose0
       real*8, intent(in), optional :: ymax_detect0
       integer, intent(in), optional :: nadj0
       type(xrpd_peaklist), intent(in), optional :: pkinput
       real*8, intent(inout), allocatable, optional :: xorig(:)
       real*8, intent(inout), allocatable, optional :: yorig(:)
       real*8, intent(inout), allocatable, optional :: ycalc(:)
       real*8, intent(in), optional :: lambda0
       real*8, intent(in), optional :: fwhmmax0
       logical, intent(in), optional :: dropbroad0
       integer, intent(out), optional :: nbroad
       real*8, intent(out), optional :: fbroad
     end subroutine xrpd_peaks_from_profile_file
     module subroutine xrpd_peaks_from_profile(p,x0,y0,rms,errmsg,verbose0,&
        ymax_detect0,nadj0,pkinput,xorig,yorig,ycalc,lambda0,fwhmmax0,dropbroad0,nbroad,fbroad)
       class(xrpd_peaklist), intent(inout) :: p
       real*8, intent(in) :: x0(:)
       real*8, intent(in) :: y0(:)
       real*8, intent(out) :: rms
       character(len=:), allocatable, intent(out) :: errmsg
       logical, intent(in), optional :: verbose0
       real*8, intent(in), optional :: ymax_detect0
       integer, intent(in), optional :: nadj0
       type(xrpd_peaklist), intent(in), optional :: pkinput
       real*8, intent(inout), allocatable, optional :: xorig(:)
       real*8, intent(inout), allocatable, optional :: yorig(:)
       real*8, intent(inout), allocatable, optional :: ycalc(:)
       real*8, intent(in), optional :: lambda0
       real*8, intent(in), optional :: fwhmmax0
       logical, intent(in), optional :: dropbroad0
       integer, intent(out), optional :: nbroad
       real*8, intent(out), optional :: fbroad
     end subroutine xrpd_peaks_from_profile
     module subroutine xrpd_peaks_sort(p)
       class(xrpd_peaklist), intent(inout) :: p
     end subroutine xrpd_peaks_sort
     module subroutine xrpd_peaks_change_lambda(p,lambda0,lambda1,ndiscard)
       class(xrpd_peaklist), intent(inout) :: p
       real*8, intent(in) :: lambda0, lambda1
       integer, intent(out), optional :: ndiscard
     end subroutine xrpd_peaks_change_lambda
     module subroutine xrpd_peaks_get_range(p,lambda,th2ini,th2end)
       class(xrpd_peaklist), intent(in) :: p
       real*8, intent(in) :: lambda
       real*8, intent(out) :: th2ini, th2end
     end subroutine xrpd_peaks_get_range
     module subroutine xrpd_peaks_get_radiation(p,lambda,fpol)
       class(xrpd_peaklist), intent(in) :: p
       real*8, intent(inout) :: lambda, fpol
     end subroutine xrpd_peaks_get_radiation
     module subroutine xrpd_peaks_restrict(p,th2ini,th2end,ndrop)
       class(xrpd_peaklist), intent(inout) :: p
       real*8, intent(in) :: th2ini, th2end
       integer, intent(out), optional :: ndrop
     end subroutine xrpd_peaks_restrict
     module subroutine xrpd_write_to_file(p,file,errmsg)
       class(xrpd_peaklist), intent(in) :: p
       character*(*), intent(in) :: file
       character(len=:), allocatable, intent(out), optional :: errmsg
     end subroutine xrpd_write_to_file
     module subroutine xrpd_calculate_profile(p,n,x,y,errmsg,th2ini,th2end)
       class(xrpd_peaklist), intent(inout) :: p
       integer, intent(in) :: n
       real*8, allocatable, intent(inout) :: x(:), y(:)
       character(len=:), allocatable, intent(out) :: errmsg
       real*8, intent(in), optional :: th2ini, th2end
     end subroutine xrpd_calculate_profile
     !xx! compare submodule !xx!
     module subroutine compare_setup(cmp,c,errmsg,peaksfile,peaks)
       class(struct_comparison), intent(inout) :: cmp
       type(crystal), intent(inout) :: c(:)
       character(len=:), allocatable, intent(out) :: errmsg
       character*(*), intent(in), optional :: peaksfile(:)
       type(xrpd_peaklist), intent(in), optional :: peaks(:)
     end subroutine compare_setup
     module subroutine compare_radiation(cmp,errmsg)
       class(struct_comparison), intent(inout) :: cmp
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine compare_radiation
     module subroutine compare_descriptors(cmp,c,errmsg,verbose)
       class(struct_comparison), intent(inout) :: cmp
       type(crystal), intent(inout) :: c(:)
       character(len=:), allocatable, intent(out) :: errmsg
       logical, intent(in), optional :: verbose
     end subroutine compare_descriptors
     module subroutine compare_matrix(cmp,c,errmsg,verbose)
       class(struct_comparison), intent(inout) :: cmp
       type(crystal), intent(in) :: c(:)
       character(len=:), allocatable, intent(out) :: errmsg
       logical, intent(in), optional :: verbose
     end subroutine compare_matrix
     module subroutine compare_curve(cmp,i,x,y,xs,ys)
       class(struct_comparison), intent(in) :: cmp
       integer, intent(in) :: i
       real*8, allocatable, intent(inout) :: x(:), y(:)
       real*8, allocatable, intent(inout) :: xs(:), ys(:)
     end subroutine compare_curve
     module subroutine compare_molecule_pair(c1,c2,imethod,rms,perm,mrot,xfit1,xfit2,ug,uh,toomany)
       type(crystal), intent(in) :: c1, c2
       integer, intent(in) :: imethod
       real*8, intent(out) :: rms
       integer, allocatable, intent(inout), optional :: perm(:)
       real*8, intent(out), optional :: mrot(3,3)
       real*8, allocatable, intent(inout), optional :: xfit1(:,:), xfit2(:,:)
       real*8, intent(in), optional :: ug(:,:), uh(:,:)
       logical, intent(out), optional :: toomany
     end subroutine compare_molecule_pair
     module subroutine compare_crystal_pair(c1,c2,ok,rms,dmax,fmat,tvec,mirror,perm,lvec,dist,errmsg,noh,&
        ltol,atol,stol,nsuper)
       type(crystal), intent(in) :: c1, c2
       logical, intent(out) :: ok
       real*8, intent(out) :: rms, dmax
       real*8, intent(out) :: fmat(3,3), tvec(3)
       logical, intent(out) :: mirror
       integer, allocatable, intent(inout), optional :: perm(:)
       integer, allocatable, intent(inout), optional :: lvec(:,:)
       real*8, allocatable, intent(inout), optional :: dist(:)
       character(len=:), allocatable, intent(out), optional :: errmsg
       logical, intent(in), optional :: noh
       real*8, intent(in), optional :: ltol, atol, stol
       integer, intent(out), optional :: nsuper
     end subroutine compare_crystal_pair
     module subroutine compare_molecule_ullmann(c1,c2,perm,rms,perminv,rmsinv,toomany)
       type(crystal), intent(in) :: c1, c2
       integer, intent(out) :: perm(:)
       real*8, intent(out) :: rms
       integer, intent(out), optional :: perminv(:)
       real*8, intent(out), optional :: rmsinv
       logical, intent(out), optional :: toomany
     end subroutine compare_molecule_ullmann
     module subroutine molecule_leaves(c,leaf,mask)
       type(crystal), intent(in) :: c
       logical, allocatable, intent(inout) :: leaf(:)
       logical, intent(in), optional :: mask(:)
     end subroutine molecule_leaves
     !xx! independent procedures
     module subroutine search_lattice(x2r,rmax,imax,jmax,kmax)
       real*8, intent(in) :: x2r(3,3), rmax
       integer, intent(out) :: imax, jmax, kmax
     end subroutine search_lattice
     module subroutine pointgroup_info(hmpg,schpg,holo,laue)
       character*(*), intent(in) :: hmpg
       character(len=3), intent(out) :: schpg
       integer, intent(out) :: holo
       integer, intent(out) :: laue
     end subroutine pointgroup_info
     elemental module subroutine xrpd_th2_change_lambda(th2,lambda0,lambda1,x,dxdth2)
       real*8, intent(in) :: th2, lambda0, lambda1
       real*8, intent(out) :: x
       real*8, intent(out), optional :: dxdth2
     end subroutine xrpd_th2_change_lambda
     pure module function xrpd_th2_max(lambda) result(th2max)
       real*8, intent(in) :: lambda
       real*8 :: th2max
     end function xrpd_th2_max
     pure module subroutine xrpd_default_th2_range(lambda,th2ini,th2end)
       real*8, intent(in) :: lambda
       real*8, intent(out) :: th2ini, th2end
     end subroutine xrpd_default_th2_range
     pure module function xrpd_kernel_fwhm(alpha,sigma) result(fwhm)
       real*8, intent(in) :: alpha, sigma
       real*8 :: fwhm
     end function xrpd_kernel_fwhm
     module subroutine xrpd_kernel_info(prefix,alpha,sigma,lambda,th2,nl,lines,p)
       character*(*), intent(in) :: prefix
       real*8, intent(in) :: alpha, sigma, lambda, th2
       integer, intent(out) :: nl
       type(vstring), intent(inout) :: lines(5)
       type(xrpd_peaklist), intent(in), optional :: p
     end subroutine xrpd_kernel_info
     module subroutine crosscorr_gaussian(p1,p2,alpha,sigma,d12,errmsg,calcderivs,d12g)
       type(xrpd_peaklist), intent(in) :: p1, p2
       real*8, intent(in) :: alpha, sigma
       real*8, intent(out) :: d12
       character(len=:), allocatable, intent(out) :: errmsg
       logical, intent(in), optional :: calcderivs
       real*8, intent(out), optional :: d12g(6)
     end subroutine crosscorr_gaussian
     module subroutine vcpwdf_compare(c1,c2,diff,errmsg,max_elong,max_ang,max_vol,&
        powdiff_thr,c2out,verbose)
       use crystalseedmod, only: crystalseed
       type(crystal), intent(in) :: c1, c2
       real*8, intent(out) :: diff
       character(len=:), allocatable, intent(out) :: errmsg
       real*8, intent(in), optional :: max_elong
       real*8, intent(in), optional :: max_ang
       real*8, intent(in), optional :: max_vol
       real*8, intent(in), optional :: powdiff_thr
       type(crystal), intent(out), optional :: c2out
       logical, intent(in), optional :: verbose
     end subroutine vcpwdf_compare
     module subroutine gaussian_compare(c1,p2,imode,diff,errmsg,seedout,verbose0,alpha0,&
        lambda0,fpol0,maxfeval0,besteps0,max_elong_def0,max_ang_def0,sigma0,noprogress0)
       use crystalseedmod, only: crystalseed
       type(crystal), intent(in) :: c1
       type(xrpd_peaklist), intent(in) :: p2
       integer, intent(in) :: imode
       real*8, intent(out) :: diff
       character(len=:), allocatable, intent(out) :: errmsg
       type(crystalseed), intent(out), optional :: seedout
       logical, intent(in), optional :: verbose0
       real*8, intent(in), optional :: alpha0
       real*8, intent(in), optional :: lambda0
       real*8, intent(in), optional :: fpol0
       integer, intent(in), optional :: maxfeval0
       real*8, intent(in), optional :: besteps0
       real*8, intent(in), optional :: max_elong_def0
       real*8, intent(in), optional :: max_ang_def0
       real*8, intent(in), optional :: sigma0
       logical, intent(in), optional :: noprogress0
     end subroutine gaussian_compare
     module function gaussian_compare_available() result(ok)
       logical :: ok
     end function gaussian_compare_available
     module function david_sivia_calculate_background(n,x,y,errmsg,nknot,yamor,scale0,scale,nocounts,noise0,sigma) result(yb)
       integer, intent(in) :: n
       real*8, intent(in) :: x(n)
       real*8, intent(in) :: y(n)
       character(len=:), allocatable, intent(out) :: errmsg
       integer, intent(in), optional :: nknot
       real*8, intent(in), optional :: yamor(n)
       real*8, intent(in), optional :: scale0
       real*8, intent(out), optional :: scale
       logical, intent(in), optional :: nocounts
       real*8, intent(in), optional :: noise0
       real*8, intent(out), optional :: sigma
       real*8 :: yb(n)
     end function david_sivia_calculate_background
     module subroutine xrpd_calculate_background(x,y,yb,errmsg,nknot,xa,ya,scale0,scale,nocounts,noise0,sigma)
       real*8, intent(in) :: x(:)
       real*8, intent(in) :: y(:)
       real*8, allocatable, intent(out) :: yb(:)
       character(len=:), allocatable, intent(out) :: errmsg
       integer, intent(in), optional :: nknot
       real*8, intent(in), optional :: xa(:)
       real*8, intent(in), optional :: ya(:)
       real*8, intent(in), optional :: scale0
       real*8, intent(out), optional :: scale
       logical, intent(in), optional :: nocounts
       real*8, intent(in), optional :: noise0
       real*8, intent(out), optional :: sigma
     end subroutine xrpd_calculate_background
     module function xrpd_processing_available() result(ok)
       logical :: ok
     end function xrpd_processing_available
     module subroutine struct_detect_write_format(file,isformat)
       character*(*), intent(in) :: file
       integer, intent(out) :: isformat
     end subroutine struct_detect_write_format
  end interface

end module crystalmod
