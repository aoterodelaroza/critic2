! Copyright (c) 2015-2022 Alberto Otero de la Roza <aoterodelaroza@gmail.com>,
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

!> User-defined types and overloaded reallocation procedures.
module types
  use param, only: mlen
  implicit none

  private
  public :: vstring
  public :: thread_info
  public :: species
  public :: basicatom
  public :: siteocc
  public :: neqatom
  public :: celatom
  public :: anyatom
  public :: cp_type
  public :: cp_gpath
  public :: molsymop
  public :: field_evaluation_avail
  public :: scalar_value
  public :: integrable
  public :: pointpropable
  public :: neighstar
  public :: nstar_subset
  public :: star_find
  public :: substituent
  public :: realloc
  public :: gpathp
  public :: farmax
  public :: ytdata
  public :: basindat
  public :: basindat_note_far
  public :: int_result
  public :: discard_cp_expr

  ! overloaded procedures
  interface realloc
     module procedure realloc_vstring
     module procedure realloc_pointpropable
     module procedure realloc_integrable
     module procedure realloc_species
     module procedure realloc_basicatom
     module procedure realloc_siteocc
     module procedure realloc_neighstar
     module procedure realloc_neqatom
     module procedure realloc_celatom
     module procedure realloc_anyatom
     module procedure realloc_molsymop
     module procedure realloc_cp
     module procedure realloc_gpathp
     module procedure realloc1l
     module procedure realloc2l
     module procedure realloc1r
     module procedure realloc2r
     module procedure realloc3r
     module procedure realloc4r
     module procedure realloc5r
     module procedure realloc1r4
     module procedure realloc2r4
     module procedure realloc1i
     module procedure realloc2i
     module procedure realloc1c
     module procedure realloc1cmplx8
     module procedure realloc2cmplx8
     module procedure realloc4cmplx8
     module procedure realloc5cmplx8
     module procedure realloc1cmplx16
     module procedure realloc2cmplx16
     module procedure realloc4cmplx16
     module procedure realloc5cmplx16
  end interface

  !> Variable-length strings
  type vstring
     character(len=:), allocatable :: s
  end type vstring

  ! thread-specific variables
  type thread_info
     integer :: id ! the ID for the thread
     integer :: lu(4) ! logical units, for opening files
     logical :: active = .false. ! whether the thread is active
  end type thread_info

  !> Atomic species
  type species
     character*(10) :: name = "" !< name
     integer :: z = 0 !< atomic number
  end type species

  !> The most basic atom possible
  type basicatom
     real*8 :: x(3)   !< coordinates (crystallographic)
     real*8 :: r(3)   !< coordinates (Cartesian)
     integer :: is = 0 !< species
  end type basicatom

  !> Occupants of a non-equivalent site: the species that share the
  !> same position, their occupancy, sorted by decreasing
  !> occupancy. Entry 1 is the representative and matches the parent
  !> neqatom.
  type :: siteocc
     integer :: nocc = 0 !< number of occupants (>= 2 for a mixed site)
     integer, allocatable :: is(:) !< species of each occupant
     real*8, allocatable :: occ(:) !< occupancy of each occupant
  end type siteocc

  !> Atom from the non-equivalent atom list (nneq)
  type :: neqatom
     real*8 :: x(3)   !< coordinates (crystallographic)
     real*8 :: r(3)   !< coordinates (Cartesian)
     integer :: is = 0 !< species
     character*10 :: name !< atom name
     integer :: mult  !< multiplicity
     character*1 :: wyc !< Wyckoff letter
     real*8 :: occ = 1d0 !< site occupancy (1 = fully occupied)
     type(siteocc), allocatable :: mix !< co-occupants of a mixed site (unallocated otherwise)
  end type neqatom

  !> Any atom in the crystal type
  type :: anyatom
     real*8 :: x(3)   !< coordinates (crystallographic)
     real*8 :: r(3)   !< coordinates (Cartesian)
     integer :: is = 0 !< species
     integer :: idx !< corresponding atom from the non-equivalent atom list
     integer :: cidx !< corresponding atom from the complete atom list
     integer :: lvec(3) !< lattice vector to the atom in the complete atom list
  end type anyatom

  !> Atom from the complete atom list
  type :: celatom
     real*8 :: x(3) !< coordinates (crystallographic, 0->1)
     real*8 :: r(3) !< coordinates (Cartesian, same position as x)
     real*8 :: rxc(3) !< coordinates (Cart., corresponding to 0->1 position in reduced cell)
     integer :: is = 0 !< species
     integer :: idx !< corresponding atom from the non-equivalent atom list
     integer :: cidx !< corresponding atom from the complete atom list
     integer :: lvec(3) !< lattice vector to the atom in the complete atom list
     integer :: ir   !< rotation matrix to the representative equivalent atom
     integer :: ic   !< translation vector to the representative equivalent atom
     integer :: inext = 0 !< next atom in the atomic environment block
     integer :: lwrap(3) = 0 !< lattice translation added to the input coordinates to bring x into 0->1
  end type celatom

  ! Field evaluation categories: these are used to ask for specific
  ! properties calculated from the scalar field. Applied in
  ! combination with the field_evaluation_avail type.
  integer, parameter, public :: fieldeval_category_f       = 1
  integer, parameter, public :: fieldeval_category_fder1   = 2
  integer, parameter, public :: fieldeval_category_fder2   = 3
  integer, parameter, public :: fieldeval_category_gkin    = 4
  integer, parameter, public :: fieldeval_category_stress  = 5
  integer, parameter, public :: fieldeval_category_spin    = 6
  integer, parameter, public :: fieldeval_category_mo      = 7
  integer, parameter, public :: fieldeval_category_mep     = 8
  integer, parameter, public :: fieldeval_category_uslater = 9
  integer, parameter, public :: fieldeval_category_xhole   = 10
  integer, parameter, public :: fieldeval_category_nheff   = 11
  integer, parameter, public :: fieldeval_category_NUM     = 11 ! equal to last entry

  ! Identifiers for MO field modifiers (positive means MO range)
  integer, parameter, public :: id_mo_homo = -1
  integer, parameter, public :: id_mo_lumo = -2
  integer, parameter, public :: id_mo_ahomo = -3
  integer, parameter, public :: id_mo_alumo = -4
  integer, parameter, public :: id_mo_bhomo = -5
  integer, parameter, public :: id_mo_blumo = -6
  integer, parameter, public :: id_mo_a = -7
  integer, parameter, public :: id_mo_b = -8
  integer, parameter, public :: id_mo_id = -9

  ! Molecular symmetry operations
  type molsymop
     real*8 :: m(3,3) ! the rotation matrix
     integer :: type ! type of operation (rotation, plane,...)
     integer :: opn ! the n in C_n^m or S_n^m
     integer :: opm ! the m in C_n^m or S_n^m
     logical :: proper ! whether this is a proper symmetry operation
     real*8 :: axis(3) ! axis for rotations/normal for planes
     character(len=:), allocatable :: sym ! symbol
  end type molsymop

  ! Identifiers for molecular symmetry operation types
  integer, parameter, public :: molsymop_identity = 1
  integer, parameter, public :: molsymop_inversion = 2
  integer, parameter, public :: molsymop_rotation = 3
  integer, parameter, public :: molsymop_plane = 4
  integer, parameter, public :: molsymop_imp_rotation = 5
  integer, parameter, public :: molsymop_unknown = 6

  !> Type to request the evaluation of properties from a scalar field,
  !> and to report which properties are availabe in an evaluation.
  type field_evaluation_avail
     logical :: avail(fieldeval_category_NUM) !< request different categories
     integer :: moini = 0 !< initial MO (0=no,-1=all,-2=occupied,>0=start of range)
     integer :: moend = 0 !< final MO (combined with moini>0, gives an MO range)
     real*8 :: xref(3) !< reference point (for, eg, xhole)
   contains
     procedure :: clear => field_evaluation_avail_clear
     procedure :: all_basic => field_evaluation_avail_all_basic
     procedure :: field_only => field_evaluation_avail_field_only
     procedure :: field_nder1 => field_evaluation_avail_field_nder1
     procedure :: field_nder2 => field_evaluation_avail_field_nder2
  end type field_evaluation_avail

  !> Result of the evaluation of a scalar field
  type scalar_value
     ! whether the evaluation is valid and what has been evaluated
     logical :: valid = .false.
     logical :: satisfied = .false.
     type(field_evaluation_avail) :: ev
     ! the field value
     real*8 :: f = 0d0 ! field
     real*8 :: fval = 0d0 ! field (valence only)
     logical :: isnuc = .false. ! is it a nuclear position?
     ! first derivatives of the field
     real*8 :: gf(3) = 0d0 ! field gradient
     real*8 :: gfmod = 0d0 ! field gradient norm
     real*8 :: gfmodval = 0d0 ! field gradient norm (valence only)
     ! second derivatives of the field
     real*8 :: hf(3,3) = 0d0 ! field Hessian
     real*8 :: del2f = 0d0 ! field Laplacian
     real*8 :: del2fval = 0d0 ! field Laplacian (valence only)
     real*8 :: hfevec(3,3) = 0d0 ! field Hessian eigenvectors
     real*8 :: hfeval(3) = 0d0 ! field Hessian eigenvalues (ascending order)
     integer :: r = 0 ! field Hessian rank
     integer :: s = 0 ! field Hessian signature
     ! kinetic energy density
     real*8 :: gkin = 0d0 ! kinetic energy density
     ! stress
     real*8 :: stress(3,3) = 0d0 ! schrodinger stress tensor
     ! virial
     real*8 :: vir = 0d0 ! electronic potential energy density, virial field
     ! spin properties (in combination with other selectors where applicable)
     logical :: spinpol = .false. ! whether this wavefuntion is spin-polarized
     real*8 :: fspin(2) ! density, spin up/dn
     real*8 :: fspinval(2) ! density, spin up/dn, valence only
     real*8 :: gfmodspin(2) ! gradient norm, spin up/dn
     real*8 :: gfmodspinval(2) ! gradient norm, spin up/dn, valence only
     real*8 :: lapspin(2) ! laplacian, spin up/dn
     real*8 :: lapspinval(2) ! laplacian, spin up/dn, valence only
     real*8 :: gkinspin(2) ! kinetic energy density, spin up/dn
     ! specialized return field (single MO values, MEP, etc.)
     real*8 :: fspc = 0d0
   contains
     procedure :: clear => scalar_value_clear
  end type scalar_value

  !> Critical point type
  type cp_type
     ! Position and type
     real*8 :: x(3) !< Position (cryst. coords.)
     real*8 :: r(3) !< Position (cart. coords.)
     integer :: typ  !< Type of CP (-3,-1,1,3)
     integer :: typind !< Same as type, but mapped to (0,1,2,3)
     integer :: mult !< Multiplicity
     character*3 :: pg !< Point group symbol
     character*(10) :: name !< Name
     logical :: isdeg !< Is it a degenerate CP?
     logical :: isnuc !< Is it a nucleus?
     logical :: isnnm !< Is it a non-nuclear attractor/repulsor?

     ! beta-sphere
     real*8 :: rbeta !< beta-sphere radius

     ! Properties at the CP
     type(scalar_value) :: s  !< scalar value - evaluation of the reference field at the CP

     ! bond CP properties (filled by AUTO for the CPs that connect nuclei)
     integer :: ipath(2) !< Associated attractors (bcp only), complete list
     integer :: ilvec(3,2) !< Lattice vector to shift the cp_(ipath) position of the actual attractor
     real*8 :: brdist(2) !< Distance to the attractors
     real*8 :: brpathlen(2) !< Bond path length to the attractors
     real*8 :: brang !< Angle between the attractors at the bond CP
     real*8 :: brvec(3) !< Hessian eigenvector along the bond path

     ! Complete list -> reduced CP list index and conversion
     integer :: idx !< Complete to non-equivalent list index
     integer :: ir !< Rotation matrix to the neq cp list
     integer :: ic !< Translation vector to the neq cp list
     integer :: lvec(3) !< Lattice vector to the neq cp list
  end type cp_type

  !> A gradient path traced from a critical point
  type cp_gpath
     integer :: n = 0 !< Number of points
     real*8, allocatable :: x(:,:) !< Points (cryst. coords.), from the CP to the end of the path
  end type cp_gpath

  !> Information about an integrable field
  type integrable
     logical :: used = .false.
     integer :: itype
     integer :: fid
     integer*8 :: fuid = 0 ! unique identifier of field fid when defined (0 = not tracked)
     character*(10) :: prop_name
     character(len=mlen) :: expr
     integer :: lmax
     real*8 :: x0(3)
     ! integration of delocalization indices
     logical :: useu = .true.   ! use the U rotation if using mlwfs
     logical :: sijchk = .true. ! read and write the sijchk file
     logical :: fachk = .true.  ! read and write the fachk file
     logical :: sijrestart = .false.  ! read and write the sij restart file
     real*8 :: wancut = 4d0     ! Wannier center distance cutoff
     logical :: di3 ! calculate the 3-body DIs
     integer :: di3_atom1 = -1 ! first atom for 3-body DI calculation
     integer :: di3_atom2(4) = (/-1,0,0,0/) ! second atom for 3-body DI calculation
     character(len=mlen) :: sijchkfile = "" ! name of sijchk file
     character(len=mlen) :: fachkfile = ""  ! name of fachk file
     ! integration of hirshfeld bond orders
     logical :: hirsh_show_self_overlaps = .true.
     real*8 :: hirsh_cutoff = 0d0
  end type integrable

  !> Information about a point-property field
  type pointpropable
     character*(10) :: name
     character*(2048) :: expr
     integer :: ispecial ! 0 = expression, 1 = stress
     integer :: nf
     integer, allocatable :: fused(:)
  end type pointpropable

  !> Neighbor star -> to analyze the connectivity in a molecular crystal
  type neighstar
     integer :: ncon = 0 !< number of neighbor for this atom
     integer, allocatable :: idcon(:) !< id (atcel) of the connected atom
     integer, allocatable :: lcon(:,:) !< lattice vector of the connected atom
     integer, allocatable :: ordcon(:) !< bond order of the connected atom (-1=aromatic/1.5,0=dashed,1=single,2=double,3=triple)
     real*8, allocatable :: aromdir(:,:) !< aromatic bonds: outward (ring-exterior) cartesian direction; (0,0,0) otherwise
     logical :: isaromatic = .false. !< .true. if this atom is in an aromatic ring
  end type neighstar

  !> A bonded neighbor of a cell atom, classified for structure editing
  type substituent
     integer :: id !< cell atom index of the neighbor
     integer :: kstar !< index of this bond in the atom's neighbor star
     integer :: z !< atomic number of the neighbor
     logical :: terminal !< the neighbor's only bonded neighbor is this atom
     real*8 :: u(3) !< unit direction from the atom to the neighbor (Cartesian)
     real*8 :: dist !< bond length (bohr)
     real*8 :: tv(3) !< lattice translation of the neighbor image (Cartesian)
  end type substituent

  !> Point along a gradient path
  type gpathp
     integer :: i
     real*8 :: x(3)
     real*8 :: r(3)
     real*8 :: f
     real*8 :: gf(3)
     real*8 :: hf(3,3)
  end type gpathp

  !> A maximum of the basin field that a grid integration gave to
  !> an atom far from it (see basindat).
  type farmax
     real*8 :: x(3) ! position (cryst. coords.)
     real*8 :: f ! value of the basin field
     real*8 :: d ! distance to the atom (bohr)
     integer :: id ! the atom, in the complete list
  end type farmax

  !> Data needed to generate the YT weights of a basin (module yt).
  type ytdata
     integer :: nn !< Number of grid points
     integer, allocatable :: nlo(:) !< Number of points with lower density
     integer, allocatable :: ibasin(:) !< Basin identifier for interior points
     integer, allocatable :: iio(:) !< Density sorting map
     integer, allocatable :: inear(:,:) !< Identifiers for neighbor points
     real*8, allocatable :: fnear(:,:) !< Flux to neighbor
  end type ytdata

  !> Basin data for grid integration
  type basindat
     ! integration input
     integer :: imtype ! integration type (imtype_*)
     logical :: atexist ! .true. if atoms are assumed to be attractors
     real*8 :: ratom ! size of the atoms in bohr
     integer :: ndrawbasin ! draw basins? -1 = none, 0 = all, num.
     character*3 :: basinfmt ! draw basin format (obj, ply, off)
     character(len=:), allocatable :: expr ! discard attractor expression
     logical :: wcube ! write weight cubes
     logical, allocatable :: docelatom(:) ! whether to integrate an atom from the complete cell
     ! hirshfeld options and reference populations
     logical :: hirsh_iter ! iterative hirshfeld (Hirshfeld-I)
     real*8 :: hirsh_tol ! convergence threshold on max|dN| (Hirshfeld-I)
     integer :: hirsh_maxit ! maximum number of iterations (Hirshfeld-I)
     real*8, allocatable :: hirsh_n(:) ! reference populations of the complete-cell atoms
     character(len=:), allocatable :: hirsh_warn ! output: warnings of the Hirshfeld-I iteration, one per line (empty = none)
     ! isosurface options
     logical :: higher ! higher/lower
     real*8 :: isov ! contour level for the isosurface integration
     ! integration grid
     integer :: n(3) ! number of grid points
     real*8, allocatable :: f(:,:,:) ! basin field
     ! integration results
     integer :: nattr ! number of attractors
     real*8, allocatable :: xattr(:,:) ! coordinates of attractors (cryst. coords.)
     integer, allocatable :: idg(:,:,:) ! attractor assignment of grid nodes (0 = none; YT: of the largest flux, at shared nodes)
     integer, allocatable :: icp(:) ! identify of the attractors in the CP list
     type(ytdata) :: yt ! YT: the data for the weights of the basins (allocated only during the calculation)
     ! the far maxima (YT, BADER without non-nuclear maxima), set by intgrid_compute
     real*8 :: rfar = huge(1d0) ! a maximum given to an atom from farther than this is a far maximum (bohr)
     integer :: nfar = 0 ! number of far maxima
     type(farmax), allocatable :: far(:) ! the far maxima, by decreasing field value
  end type basindat

  !> Integration results, type and outmode values
  integer, parameter, public :: out_none = 0
  integer, parameter, public :: out_field = 1
  integer, parameter, public :: out_mpoles = 2
  integer, parameter, public :: out_deloc = 3
  integer, parameter, public :: out_hirsh_ovpop = 4
  integer, parameter, public :: sijtype_unknown = 0
  integer, parameter, public :: sijtype_wnr = 1
  integer, parameter, public :: sijtype_psink = 2
  type int_result
     logical :: done = .false. ! whether it was integrated
     integer :: outmode = out_none ! in which part of the output does this result go?
     character*60 :: reason = "" ! reason for not integrating or delaying
     integer :: nlat(3) ! number of R vectors in DIs
     integer :: nspin ! number of spins in DIs
     real*8, allocatable :: psum(:) ! integrated atomic properties
     real*8, allocatable :: mpole(:,:) ! integrated multipoles
     ! for delocalization indices
     integer :: sijtype ! 0 = molecular, 1 = wannier, 2 = psink, -1 = unknown
     real*8, allocatable :: sij(:,:,:,:) ! Sij from molecular wavefunctions
     complex*16, allocatable :: sijc(:,:,:,:) ! Sij from wannier/psink
     integer, allocatable :: sij_wnr_imap(:,:) ! mapping for Sij translation (wannier)
     real*8, allocatable :: fa(:,:,:,:) ! Fa integrals
     real*8, allocatable :: fa3(:,:,:,:,:,:) ! three-center DIs
     real*8, allocatable :: hirsh_op(:,:,:,:,:) ! Hirshfeld overlap populations (bond orders)
  end type int_result

  !> Expressions for DISCARD in CP search
  type discard_cp_expr
     character(len=:), allocatable :: s
     logical :: typeok(4)
  end type discard_cp_expr

  interface
     module subroutine scalar_value_clear(s)
       class(scalar_value), intent(inout) :: s
     end subroutine scalar_value_clear
     pure module subroutine field_evaluation_avail_clear(s)
       class(field_evaluation_avail), intent(inout) :: s
     end subroutine field_evaluation_avail_clear
     pure module subroutine field_evaluation_avail_all_basic(s)
       class(field_evaluation_avail), intent(inout) :: s
     end subroutine field_evaluation_avail_all_basic
     pure module subroutine field_evaluation_avail_field_only(s)
       class(field_evaluation_avail), intent(inout) :: s
     end subroutine field_evaluation_avail_field_only
     pure module subroutine field_evaluation_avail_field_nder1(s)
       class(field_evaluation_avail), intent(inout) :: s
     end subroutine field_evaluation_avail_field_nder1
     pure module subroutine field_evaluation_avail_field_nder2(s)
       class(field_evaluation_avail), intent(inout) :: s
     end subroutine field_evaluation_avail_field_nder2
     pure module subroutine realloc_vstring(a,nnew)
       type(vstring), intent(inout), allocatable :: a(:)
       integer, intent(in) :: nnew
     end subroutine realloc_vstring
     pure module subroutine realloc_pointpropable(a,nnew)
       type(pointpropable), intent(inout), allocatable :: a(:)
       integer, intent(in) :: nnew
     end subroutine realloc_pointpropable
     pure module subroutine realloc_integrable(a,nnew)
       type(integrable), intent(inout), allocatable :: a(:)
       integer, intent(in) :: nnew
     end subroutine realloc_integrable
     pure module subroutine realloc_species(a,nnew)
       type(species), intent(inout), allocatable :: a(:)
       integer, intent(in) :: nnew
     end subroutine realloc_species
     pure module subroutine realloc_basicatom(a,nnew)
       type(basicatom), intent(inout), allocatable :: a(:)
       integer, intent(in) :: nnew
     end subroutine realloc_basicatom
     pure module subroutine realloc_siteocc(a,nnew)
       type(siteocc), intent(inout), allocatable :: a(:)
       integer, intent(in) :: nnew
     end subroutine realloc_siteocc
     pure module subroutine realloc_neighstar(a,nnew)
       type(neighstar), intent(inout), allocatable :: a(:)
       integer, intent(in) :: nnew
     end subroutine realloc_neighstar
     pure module subroutine realloc_neqatom(a,nnew)
       type(neqatom), intent(inout), allocatable :: a(:)
       integer, intent(in) :: nnew
     end subroutine realloc_neqatom
     pure module subroutine realloc_celatom(a,nnew)
       type(celatom), intent(inout), allocatable :: a(:)
       integer, intent(in) :: nnew
     end subroutine realloc_celatom
     pure module subroutine realloc_anyatom(a,nnew)
       type(anyatom), intent(inout), allocatable :: a(:)
       integer, intent(in) :: nnew
     end subroutine realloc_anyatom
     pure module subroutine realloc_molsymop(a,nnew)
       type(molsymop), intent(inout), allocatable :: a(:)
       integer, intent(in) :: nnew
     end subroutine realloc_molsymop
     pure module subroutine realloc_cp(a,nnew)
       type(cp_type), intent(inout), allocatable :: a(:)
       integer, intent(in) :: nnew
     end subroutine realloc_cp
     pure module subroutine realloc_gpathp(a,nnew)
       type(gpathp), intent(inout), allocatable :: a(:)
       integer, intent(in) :: nnew
     end subroutine realloc_gpathp
     pure module subroutine realloc1l(a,nnew)
       logical, intent(inout), allocatable :: a(:)
       integer, intent(in) :: nnew
     end subroutine realloc1l
     pure module subroutine realloc2l(a,n1,n2)
       logical, intent(inout), allocatable :: a(:,:)
       integer, intent(in) :: n1, n2
     end subroutine realloc2l
     pure module subroutine realloc1r(a,nnew)
       real*8, intent(inout), allocatable :: a(:)
       integer, intent(in) :: nnew
     end subroutine realloc1r
     pure module subroutine realloc2r(a,n1,n2)
       real*8, intent(inout), allocatable :: a(:,:)
       integer, intent(in) :: n1, n2
     end subroutine realloc2r
     pure module subroutine realloc3r(a,n1,n2,n3)
       real*8, intent(inout), allocatable :: a(:,:,:)
       integer, intent(in) :: n1, n2, n3
     end subroutine realloc3r
     pure module subroutine realloc4r(a,n1,n2,n3,n4)
       real*8, intent(inout), allocatable :: a(:,:,:,:)
       integer, intent(in) :: n1, n2, n3, n4
     end subroutine realloc4r
     pure module subroutine realloc5r(a,n1,n2,n3,n4,n5)
       real*8, intent(inout), allocatable :: a(:,:,:,:,:)
       integer, intent(in) :: n1, n2, n3, n4, n5
     end subroutine realloc5r
     pure module subroutine realloc1r4(a,nnew)
       real*4, intent(inout), allocatable :: a(:)
       integer, intent(in) :: nnew
     end subroutine realloc1r4
     pure module subroutine realloc2r4(a,n1,n2)
       real*4, intent(inout), allocatable :: a(:,:)
       integer, intent(in) :: n1, n2
     end subroutine realloc2r4
     pure module subroutine realloc1i(a,nnew)
       integer, intent(inout), allocatable :: a(:)
       integer, intent(in) :: nnew
     end subroutine realloc1i
     pure module subroutine realloc2i(a,n1,n2)
       integer, intent(inout), allocatable :: a(:,:)
       integer, intent(in) :: n1, n2
     end subroutine realloc2i
     pure module subroutine realloc1c(a,nnew)
       character*(*), intent(inout), allocatable :: a(:)
       integer, intent(in) :: nnew
     end subroutine realloc1c
     pure module subroutine realloc1cmplx8(a,nnew)
       complex*8, intent(inout), allocatable :: a(:)
       integer, intent(in) :: nnew
     end subroutine realloc1cmplx8
     pure module subroutine realloc2cmplx8(a,n1,n2)
       complex*8, intent(inout), allocatable :: a(:,:)
       integer, intent(in) :: n1, n2
     end subroutine realloc2cmplx8
     pure module subroutine realloc4cmplx8(a,n1,n2,n3,n4)
       complex*8, intent(inout), allocatable :: a(:,:,:,:)
       integer, intent(in) :: n1, n2, n3, n4
     end subroutine realloc4cmplx8
     pure module subroutine realloc5cmplx8(a,n1,n2,n3,n4,n5)
       complex*8, intent(inout), allocatable :: a(:,:,:,:,:)
       integer, intent(in) :: n1, n2, n3, n4, n5
     end subroutine realloc5cmplx8
     pure module subroutine realloc1cmplx16(a,nnew)
       complex*16, intent(inout), allocatable :: a(:)
       integer, intent(in) :: nnew
     end subroutine realloc1cmplx16
     pure module subroutine realloc2cmplx16(a,n1,n2)
       complex*16, intent(inout), allocatable :: a(:,:)
       integer, intent(in) :: n1, n2
     end subroutine realloc2cmplx16
     pure module subroutine realloc4cmplx16(a,n1,n2,n3,n4)
       complex*16, intent(inout), allocatable :: a(:,:,:,:)
       integer, intent(in) :: n1, n2, n3, n4
     end subroutine realloc4cmplx16
     pure module subroutine realloc5cmplx16(a,n1,n2,n3,n4,n5)
       complex*16, intent(inout), allocatable :: a(:,:,:,:,:)
       integer, intent(in) :: n1, n2, n3, n4, n5
     end subroutine realloc5cmplx16
  end interface

  interface
     module subroutine nstar_subset(nsin,imap,nsout,lshift,droppbc,dropaxis)
       type(neighstar), intent(in) :: nsin(:)
       integer, intent(in) :: imap(:)
       type(neighstar), allocatable, intent(out) :: nsout(:)
       integer, intent(in), optional :: lshift(:,:)
       logical, intent(in), optional :: droppbc
       integer, intent(in), optional :: dropaxis
     end subroutine nstar_subset
     pure module subroutine basindat_note_far(bas,x,f,d,id)
       type(basindat), intent(inout) :: bas
       real*8, intent(in) :: x(3), f, d
       integer, intent(in) :: id
     end subroutine basindat_note_far
     pure module function star_find(ns,id,lvec)
       type(neighstar), intent(in) :: ns
       integer, intent(in) :: id, lvec(3)
       integer :: star_find
     end function star_find
  end interface

end module types
