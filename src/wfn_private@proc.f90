! Copyright (c) 2007-2022 Alberto Otero de la Roza <aoterodelaroza@gmail.com>,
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

! molecular wavefunction readers and tools
submodule (wfn_private) proc
  implicit none

  !xx! private procedures
  ! subroutine atoms_in_range(f,c,xpos,nenv,eid,dist)
  ! subroutine calculate_mo_sto(f,xpos,phi,philb,imo0,imo1,nder,nenv,eid,dist)
  ! subroutine calculate_mo_gto(f,xpos,phi,rhoc,gradc,hc,philb,imo0,imo1,nder,nenv,eid,dist)
  ! subroutine calculate_edf(f,xpos,rhoc,gradc,hc,nder,nenv,eid,dist)
  ! function gnorm(type,a) result(N)
  ! function gnorm_orca(type,a) result(N)
  ! function wfx_read_integers(lu,n,errmsg) result(x)
  ! function wfx_read_reals1(lu,n,errmsg) result(x)
  ! subroutine complete_struct(f,cptr)

  ! double factorials minus one
  integer, parameter :: dfacm1(0:8) = (/1,1,1,2,3,8,15,48,105/)

  ! double factorials
  integer, parameter :: dfac(0:8) = (/1,1,2,3,8,15,48,105,384/)

  ! number of angular components for shell type
  !                                    gs fs ds ps  s  p  d   f   g
  integer, parameter :: nshlt(-4:4) = (/9, 7, 5, 3, 1, 3, 6, 10, 15/)

  ! initial and final types for cartesian (>0) and spherical (<0) shells
  integer, parameter :: jshl0(-4:4) = (/17, 10, 5, 2, 1, 2, 5,  11, 21/) ! s, p, d, f, g
  integer, parameter :: jshl1(-4:4) = (/25, 16, 9, 4, 1, 4, 10, 20, 35/) ! s, p, d, f, g

  ! named constants for the sph to car matrices below
  real*8, parameter :: s3 = sqrt(3d0)
  real*8, parameter :: s3_4 = sqrt(3d0/4d0)
  real*8, parameter :: s3_8 = sqrt(3d0/8d0)
  real*8, parameter :: s5_4 = sqrt(5d0/4d0)
  real*8, parameter :: s5_8 = sqrt(5d0/8d0)
  real*8, parameter :: s5_16 = sqrt(5d0/16d0)
  real*8, parameter :: s5_28 = sqrt(5d0/28d0)
  real*8, parameter :: s3_40 = sqrt(3d0/40d0)
  real*8, parameter :: s6_5 = sqrt(6d0/5d0)
  real*8, parameter :: s6 = sqrt(6d0)
  real*8, parameter :: s9_7 = sqrt(9d0/7d0)
  real*8, parameter :: s9_8 = sqrt(9d0/8d0)
  real*8, parameter :: s9_20 = sqrt(9d0/20d0)
  real*8, parameter :: s9_56 = sqrt(9d0/56d0)
  real*8, parameter :: s10 = sqrt(10d0)
  real*8, parameter :: s10_7 = sqrt(10d0/7d0)
  real*8, parameter :: s10_8 = sqrt(10d0/8d0)
  real*8, parameter :: s15 = sqrt(15d0)
  real*8, parameter :: s15_4 = sqrt(15d0/4d0)
  real*8, parameter :: s27_16 = sqrt(27d0/16d0)
  real*8, parameter :: s27_28 = sqrt(27d0/28d0)
  real*8, parameter :: s27_35 = sqrt(27d0/35d0)
  real*8, parameter :: s27_560 = sqrt(27d0/560d0)
  real*8, parameter :: s35_4 = sqrt(35d0/4d0)
  real*8, parameter :: s35_8 = sqrt(35d0/8d0)
  real*8, parameter :: s35_64 = sqrt(35d0/64d0)
  real*8, parameter :: s45 = sqrt(45d0)
  real*8, parameter :: s45_4 = sqrt(45d0/4d0)
  real*8, parameter :: s45_8 = sqrt(45d0/8d0)
  real*8, parameter :: s45_56 = sqrt(45d0/56d0)
  real*8, parameter :: s315_8 = sqrt(315d0/8d0)
  real*8, parameter :: s315_16 = sqrt(315d0/16d0)
  real*8, parameter :: d32 = 3d0/2d0
  real*8, parameter :: d34 = 3d0/4d0
  real*8, parameter :: d38 = 3d0/8d0

  ! -- Real solid harmonics r^l * Slm as a function of Cartesian products. --

  ! see: Schlegel and Frisch, Int. J. Quantum Chem. 54 (1995) 83,
  !      "Transformation Between Cartesian and Pure Spherical Harmonic Gaussians"
  !      https://doi.org/10.1002/qua.560540202
  ! Use table 1 and note that:
  !   Rlm = sqrt(2) * Im[r^l * Y_l^|m|] if m < 0
  !         Y_l^0 if m =0
  !         sqrt(2) * Re[r^l * Y_l^|m|] if m > 0
  ! Can also be found in Helgaker, eqs. 9.1.9 to 9.1.12

  ! dsphcar: l = 2
  !   spherical molden order: m = 0, 1, -1, 2, -2
  !   Cartesian molden order: xx, yy, zz, xy, xz, yz
  real*8 :: dsphcar(5,6) = reshape((/&
     !  0      1     -1      2     -2
     -0.5d0, 0.0d0, 0.0d0,  s3_4, 0.0d0,& ! xx
     -0.5d0, 0.0d0, 0.0d0, -s3_4, 0.0d0,& ! yy
      1.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0,& ! zz
      0.0d0, 0.0d0, 0.0d0, 0.0d0, 1.0d0,& ! xy
      0.0d0, 1.0d0, 0.0d0, 0.0d0, 0.0d0,& ! xz
      0.0d0, 0.0d0, 1.0d0, 0.0d0, 0.0d0 & ! yz
     /),shape(dsphcar))

  ! fsphcar: l = 3
  !   spherical molden order: m = 0, 1, -1, 2, -2, 3, -3
  !   Cartesian molden order: xxx, yyy, zzz, xyy, xxy, xxz, xzz, yzz, yyz, xyz
  real*8 :: fsphcar(7,10) = reshape((/&
     ! 0        1       -1         2       -2         3       -3
     0.0d0,   -s3_8,   0.0d0,    0.0d0,   0.0d0,     s5_8,   0.0d0,& ! xxx
     0.0d0,   0.0d0,   -s3_8,    0.0d0,   0.0d0,    0.0d0,   -s5_8,& ! yyy
     1.0d0,   0.0d0,   0.0d0,    0.0d0,   0.0d0,    0.0d0,   0.0d0,& ! zzz
     0.0d0,  -s3_40,   0.0d0,    0.0d0,   0.0d0,    -s9_8,   0.0d0,& ! xyy
     0.0d0,   0.0d0,  -s3_40,    0.0d0,   0.0d0,    0.0d0,    s9_8,& ! xxy
    -s9_20,   0.0d0,   0.0d0,     s3_4,   0.0d0,    0.0d0,   0.0d0,& ! xxz
     0.0d0,    s6_5,   0.0d0,    0.0d0,   0.0d0,    0.0d0,   0.0d0,& ! xzz
     0.0d0,   0.0d0,    s6_5,    0.0d0,   0.0d0,    0.0d0,   0.0d0,& ! yzz
    -s9_20,   0.0d0,   0.0d0,    -s3_4,   0.0d0,    0.0d0,   0.0d0,& ! yyz
     0.0d0,   0.0d0,   0.0d0,    0.0d0,     1d0,    0.0d0,   0.0d0 & ! xyz
     /),shape(fsphcar))

  ! gsphcar: l = 4
  !   spherical molden order: m = 0, 1, -1, 2, -2, 3, -3, 4, -4
  !   Cartesian molden order: xxxx yyyy zzzz xxxy xxxz xyyy yyyz xzzz yzzz xxyy xxzz yyzz xxyz xyyz xyzz
  real*8 :: gsphcar(9,15) = reshape((/&
  !    0       1      -1       2      -2        3      -3         4      -4
       d38,  0.0d0,  0.0d0, -s5_16,  0.0d0,   0.0d0,  0.0d0,   s35_64,  0.0d0,& ! xxxx
       d38,  0.0d0,  0.0d0,  s5_16,  0.0d0,   0.0d0,  0.0d0,   s35_64,  0.0d0,& ! yyyy
       1d0,  0.0d0,  0.0d0,  0.0d0,  0.0d0,   0.0d0,  0.0d0,    0.0d0,  0.0d0,& ! zzzz
     0.0d0,  0.0d0,  0.0d0,  0.0d0, -s5_28,   0.0d0,  0.0d0,    0.0d0,   s5_4,& ! xxxy
     0.0d0,-s45_56,  0.0d0,  0.0d0,  0.0d0,    s5_8,  0.0d0,    0.0d0,  0.0d0,& ! xxxz
     0.0d0,  0.0d0,  0.0d0,  0.0d0, -s5_28,   0.0d0,  0.0d0,    0.0d0,  -s5_4,& ! xyyy
     0.0d0,  0.0d0,-s45_56,  0.0d0,  0.0d0,   0.0d0,  -s5_8,    0.0d0,  0.0d0,& ! yyyz
     0.0d0,  s10_7,  0.0d0,  0.0d0,  0.0d0,   0.0d0,  0.0d0,    0.0d0,  0.0d0,& ! xzzz
     0.0d0,  0.0d0,  s10_7,  0.0d0,  0.0d0,   0.0d0,  0.0d0,    0.0d0,  0.0d0,& ! yzzz
   s27_560,  0.0d0,  0.0d0,  0.0d0,  0.0d0,   0.0d0,  0.0d0,  -s27_16,  0.0d0,& ! xxyy
   -s27_35,  0.0d0,  0.0d0, s27_28,  0.0d0,   0.0d0,  0.0d0,    0.0d0,  0.0d0,& ! xxzz
   -s27_35,  0.0d0,  0.0d0,-s27_28,  0.0d0,   0.0d0,  0.0d0,    0.0d0,  0.0d0,& ! yyzz
     0.0d0,  0.0d0, -s9_56,  0.0d0,  0.0d0,   0.0d0,   s9_8,    0.0d0,  0.0d0,& ! xxyz
     0.0d0, -s9_56,  0.0d0,  0.0d0,  0.0d0,   -s9_8,  0.0d0,    0.0d0,  0.0d0,& ! xyyz
     0.0d0,  0.0d0,  0.0d0,  0.0d0,   s9_7,   0.0d0,  0.0d0,    0.0d0,  0.0d0 & ! xyzz
     /),shape(gsphcar))

  ! gsphcar: l = 4
  !   spherical fchk order: m = 0, 1, -1, 2, -2, 3, -3, 4, -4
  !   Cartesian fchk order:   zzzz yzzz yyzz yyyz yyyy xzzz xyzz xyyz xyyy xxzz xxyz xxyy xxxz xxxy xxxx
  ! This is just a permutation of gsphcar where the rows are arranged in fchk's primitive order
  real*8 :: gsphcar_fchk(9,15) = reshape((/&
  !    0       1      -1       2      -2        3      -3         4      -4
       1d0,  0.0d0,  0.0d0,  0.0d0,  0.0d0,   0.0d0,  0.0d0,    0.0d0,  0.0d0,& ! zzzz
     0.0d0,  0.0d0,  s10_7,  0.0d0,  0.0d0,   0.0d0,  0.0d0,    0.0d0,  0.0d0,& ! yzzz
   -s27_35,  0.0d0,  0.0d0,-s27_28,  0.0d0,   0.0d0,  0.0d0,    0.0d0,  0.0d0,& ! yyzz
     0.0d0,  0.0d0,-s45_56,  0.0d0,  0.0d0,   0.0d0,  -s5_8,    0.0d0,  0.0d0,& ! yyyz
       d38,  0.0d0,  0.0d0,  s5_16,  0.0d0,   0.0d0,  0.0d0,   s35_64,  0.0d0,& ! yyyy
     0.0d0,  s10_7,  0.0d0,  0.0d0,  0.0d0,   0.0d0,  0.0d0,    0.0d0,  0.0d0,& ! xzzz
     0.0d0,  0.0d0,  0.0d0,  0.0d0,   s9_7,   0.0d0,  0.0d0,    0.0d0,  0.0d0,& ! xyzz
     0.0d0, -s9_56,  0.0d0,  0.0d0,  0.0d0,   -s9_8,  0.0d0,    0.0d0,  0.0d0,& ! xyyz
     0.0d0,  0.0d0,  0.0d0,  0.0d0, -s5_28,   0.0d0,  0.0d0,    0.0d0,  -s5_4,& ! xyyy
   -s27_35,  0.0d0,  0.0d0, s27_28,  0.0d0,   0.0d0,  0.0d0,    0.0d0,  0.0d0,& ! xxzz
     0.0d0,  0.0d0, -s9_56,  0.0d0,  0.0d0,   0.0d0,   s9_8,    0.0d0,  0.0d0,& ! xxyz
   s27_560,  0.0d0,  0.0d0,  0.0d0,  0.0d0,   0.0d0,  0.0d0,  -s27_16,  0.0d0,& ! xxyy
     0.0d0,-s45_56,  0.0d0,  0.0d0,  0.0d0,    s5_8,  0.0d0,    0.0d0,  0.0d0,& ! xxxz
     0.0d0,  0.0d0,  0.0d0,  0.0d0, -s5_28,   0.0d0,  0.0d0,    0.0d0,   s5_4,& ! xxxy
       d38,  0.0d0,  0.0d0, -s5_16,  0.0d0,   0.0d0,  0.0d0,   s35_64,  0.0d0 & ! xxxx
     /),shape(gsphcar))

  ! threshold for primitive exponential range
  real*8, parameter :: rprim_thres = 1d-12

  ! some offsets for libCINT, from cint_const.h
  integer, parameter :: cint_ptr_rinv_orig = 4
  integer, parameter :: cint_ptr_env_start = 20

contains

  !> Terminate the wfn arrays
  module subroutine wfn_end(f)
    use iso_c_binding, only: c_null_ptr
    class(molwfn), intent(inout) :: f

    if (allocated(f%icenter)) deallocate(f%icenter)
    if (allocated(f%icord)) deallocate(f%icord)
    if (allocated(f%iprilo)) deallocate(f%iprilo)
    if (allocated(f%iprihi)) deallocate(f%iprihi)
    if (allocated(f%itype)) deallocate(f%itype)
    if (allocated(f%lmax)) deallocate(f%lmax)
    if (allocated(f%dran)) deallocate(f%dran)
    if (allocated(f%e)) deallocate(f%e)
    if (allocated(f%occ)) deallocate(f%occ)
    if (allocated(f%ene)) deallocate(f%ene)
    if (allocated(f%cmo)) deallocate(f%cmo)
    if (allocated(f%icenter_edf)) deallocate(f%icenter_edf)
    if (allocated(f%icord_edf)) deallocate(f%icord_edf)
    if (allocated(f%iprilo_edf)) deallocate(f%iprilo_edf)
    if (allocated(f%iprihi_edf)) deallocate(f%iprihi_edf)
    if (allocated(f%itype_edf)) deallocate(f%itype_edf)
    if (allocated(f%dran_edf)) deallocate(f%dran_edf)
    if (allocated(f%e_edf)) deallocate(f%e_edf)
    if (allocated(f%c_edf)) deallocate(f%c_edf)
    if (allocated(f%cint)) deallocate(f%cint)
    if (allocated(f%spcutoff)) deallocate(f%spcutoff)
    f%cptr = c_null_ptr

  end subroutine wfn_end

  !> Read the molecular geometry from an xyz file
  module subroutine wfn_read_xyz_geometry(file,n,x,z,name,errmsg,ti)
    use tools_io, only: fopen_read, zatguess, isinteger, fclose
    use param, only: bohrtoa
    character*(*), intent(in) :: file !< Input file name
    integer, intent(out) :: n !< Number of atoms
    real*8, allocatable, intent(inout) :: x(:,:) !< Coordinates (bohr)
    integer, allocatable, intent(inout) :: z(:) !< Atomic numbers
    character*(10), allocatable, intent(inout) :: name(:) !< Atomic names
    character(len=:), allocatable, intent(out) :: errmsg
    type(thread_info), intent(in), optional :: ti

    character*4 :: atsym
    integer :: lu
    integer :: i, lp
    logical :: ok

    errmsg = ""
    ! deallocate
    if (allocated(x)) deallocate(x)
    if (allocated(z)) deallocate(z)
    if (allocated(name)) deallocate(name)

    ! read the number of atoms
    lu = fopen_read(file,errstop=.false.,ti=ti)
    if (lu < 0) then
       errmsg = "Could not open file."
       return
    end if
    errmsg = "Error reading file: " // trim(file)

    read (lu,*,err=999,end=999) n
    read (lu,*,err=999,end=999)
    allocate(x(3,n),z(n),name(n))

    do i = 1, n
       read (lu,*,err=999,end=999) atsym, x(:,i)
       z(i) = zatguess(atsym)
       if (z(i) <= 0) then
          ! maybe it's a number
          lp = 1
          ok = isinteger(z(i),atsym,lp)
          if (.not.ok) then
             errmsg = "Unknown atom: "//trim(atsym)//"."
             goto 999
          end if
       end if
       name(i) = trim(adjustl(atsym))
       x(:,i) = x(:,i) / bohrtoa
    end do

    errmsg = ""
999 continue
    call fclose(lu)

  end subroutine wfn_read_xyz_geometry

  !> Read the molecular geometry from a Gaussian input file
  module subroutine wfn_read_gjf_geometry(file,n,x,z,name,errmsg,ti)
    use tools_io, only: getline_raw, fopen_read, fclose, zatguess, isinteger
    use types, only: realloc
    use param, only: bohrtoa
    character*(*), intent(in) :: file
    integer, intent(out) :: n
    real*8, allocatable, intent(inout) :: x(:,:)
    integer, allocatable, intent(inout) :: z(:)
    character*(10), allocatable, intent(inout) :: name(:)
    character(len=:), allocatable, intent(out) :: errmsg
    type(thread_info), intent(in), optional :: ti

    character(len=:), allocatable :: line
    character*10 :: atsym
    integer :: lu, nblank
    logical :: ok, found0

    errmsg = ""
    ! deallocate
    if (allocated(x)) deallocate(x)
    if (allocated(z)) deallocate(z)
    if (allocated(name)) deallocate(name)

    ! open the file
    lu = fopen_read(file,errstop=.false.,ti=ti)
    if (lu < 0) then
       errmsg = "Could not open file."
       return
    end if
    errmsg = "Error reading file: " // trim(file)

    nblank = 0
    found0 = .false.
    do while (.true.)
       ok = getline_raw(lu,line,.false.)
       if (.not.ok) goto 999
       if (len_trim(line) == 0 .and. found0) then
          nblank = nblank + 1
       else
          found0 = .true.
       end if
       if (nblank == 2) exit
    end do

    n = 0
    allocate(x(3,100),z(100),name(100))
    ok = getline_raw(lu,line,.false.)
    if (.not.ok) goto 999
    do while (.true.)
       ok = getline_raw(lu,line,.false.)
       if (.not.ok) goto 999
       if (len_trim(line) == 0) exit

       n = n + 1
       if (n > size(x,2)) then
          call realloc(x,3,2*n)
          call realloc(z,2*n)
          call realloc(name,2*n)
       end if
       read (line,*,err=999,end=999) atsym, x(:,n)
       name(n) = trim(adjustl(atsym))
       z(n) = zatguess(atsym)
       if (z(n) < 0) then
          if (.not.isinteger(z(n),atsym)) then
             errmsg = "Unknown atomic symbol"
             goto 999
          end if
       end if
       x(:,n) = x(:,n) / bohrtoa
    end do
    call realloc(x,3,n)
    call realloc(z,n)

    errmsg = ""
999 continue
    call fclose(lu)

  end subroutine wfn_read_gjf_geometry

  !> Read the molecular geometry from a wfn file
  module subroutine wfn_read_wfn_geometry(file,n,x,z,name,errmsg,ti)
    use tools_io, only: fopen_read, zatguess, fclose
    character*(*), intent(in) :: file !< Input file name
    integer, intent(out) :: n !< Number of atoms
    real*8, allocatable, intent(inout) :: x(:,:) !< Coordinates (bohr)
    integer, allocatable, intent(inout) :: z(:) !< Atomic numbers
    character*(10), allocatable, intent(inout) :: name(:) !< Atomic names
    character(len=:), allocatable, intent(out) :: errmsg
    type(thread_info), intent(in), optional :: ti

    character*4 :: atsym, orbtyp
    integer :: lu
    integer :: i, i1, i2
    real*8 :: zreal

    errmsg = ""
    ! deallocate
    if (allocated(x)) deallocate(x)
    if (allocated(z)) deallocate(z)
    if (allocated(name)) deallocate(name)

    lu = fopen_read(file,errstop=.false.,ti=ti)
    if (lu < 0) then
       errmsg = "Could not open file."
       return
    end if
    errmsg = "Error reading file: " // trim(file)

    ! read the number of atoms
    read (lu,*,err=999,end=999)
    read (lu,101,err=999,end=999) orbtyp, i1, i2, n
    if (n <= 0) then
       errmsg = "Wrong number of atoms"
       goto 999
    end if
    allocate(x(3,n),z(n),name(n))

    ! read the geometry
    do i = 1, n
       read(lu,106,err=999,end=999) atsym, x(:,i), zreal
       z(i) = zatguess(atsym)
       if (z(i) < 0) then
          errmsg = "Unknown atom: "//trim(atsym)//"."
          goto 999
       end if
       name(i) = trim(adjustl(atsym))
    end do
101 format (4X,A4,10X,3(I5,15X))
106 format(2X,A2,20X,3F12.8,10X,F5.1)

    errmsg = ""
999 continue
    call fclose(lu)

  end subroutine wfn_read_wfn_geometry

  !> Read the molecular geometry from a wfx file
  module subroutine wfn_read_wfx_geometry(file,n,x,z,name,errmsg,ti)
    use tools_io, only: fopen_read, getline_raw, nameguess, zatguess, fclose,&
       equalsub
    character*(*), intent(in) :: file !< Input file name
    integer, intent(out) :: n !< Number of atoms
    real*8, allocatable, intent(inout) :: x(:,:) !< Coordinates (bohr)
    integer, allocatable, intent(inout) :: z(:) !< Atomic numbers
    character*(10), allocatable, intent(inout) :: name(:) !< Atomic names
    character(len=:), allocatable, intent(out) :: errmsg
    type(thread_info), intent(in), optional :: ti

    integer :: lu
    character(len=:), allocatable :: line, line2, errmsg2
    integer :: i
    logical :: atnumfound, atnamefound, coordsfound

    errmsg = ""
    errmsg2 = ""
    ! deallocate
    if (allocated(x)) deallocate(x)
    if (allocated(z)) deallocate(z)
    if (allocated(name)) deallocate(name)

    lu = fopen_read(file,errstop=.false.,ti=ti)
    if (lu < 0) then
       errmsg = "Could not open file."
       return
    end if

    errmsg = "Error reading file: " // trim(file)
    ! read the number of atoms
    n = 0
    do while (getline_raw(lu,line))
       if (equalsub(line,1,1,"<") .and. .not.equalsub(line,2,2,"/")) then
          if (trim(line) == "<Number of Nuclei>") then
             read (lu,*,err=20,end=20) n
             exit
          endif
       endif
    enddo
    if (n == 0) then
       errmsg = "Number of Nuclei tag not found."
       goto 20
    end if
    allocate(name(n),z(n),x(3,n))

    ! read the geometry, using the "atomic numbers" tag
    rewind(lu)
    atnumfound = .false.
    atnamefound = .false.
    coordsfound = .false.
    do while (getline_raw(lu,line))
       line2 = adjustl(line)
       line = line2
       if (equalsub(line,1,1,"<") .and. .not.equalsub(line,2,2,"/")) then
          if (trim(line) == "<Atomic Numbers>") then
             atnumfound = .true.
             z = wfx_read_integers(lu,n,errmsg2)
             if (len_trim(errmsg2) > 0) then
                errmsg = errmsg2
                goto 20
             end if
          else if (trim(line) == "<Nuclear Names>") then
             atnamefound = .true.
             do i = 1, n
                read (lu,*,err=20,end=20) name(i)
             end do
          elseif (trim(line) == "<Nuclear Cartesian Coordinates>") then
             coordsfound = .true.
             x = reshape(wfx_read_reals1(lu,3*n,errmsg2),shape(x))
             if (len_trim(errmsg2) > 0) then
                errmsg = errmsg2
                goto 20
             end if
          endif
       endif
    enddo
    if (.not.atnamefound .and..not.atnumfound) then
       errmsg = "Neither 'Nuclear Names' nor 'Atomic Numbers' cards were found"
       goto 20
    end if
    if (.not.coordsfound) then
       errmsg = "Atomic coordinates were not found"
       goto 20
    end if
    if (.not.atnamefound) then
       do i = 1, n
          name(i) = nameguess(z(i),.true.)
       end do
    end if
    if (.not.atnumfound) then
       do i = 1, n
          z(i) = zatguess(name(i))
       end do
    end if

    errmsg = ""
20  continue
    call fclose(lu)

  end subroutine wfn_read_wfx_geometry

  !> Read the molecular geometry from a fchk file
  module subroutine wfn_read_fchk_geometry(file,n,x,z,name,errmsg,alsovib,ti)
    use tools_io, only: fopen_read, getline_raw, isinteger, nameguess, fclose, equalsub
    character*(*), intent(in) :: file !< Input file name
    integer, intent(out) :: n !< Number of atoms
    real*8, allocatable, intent(inout) :: x(:,:) !< Coordinates (bohr)
    integer, allocatable, intent(inout) :: z(:) !< Atomic numbers
    character*(10), allocatable, intent(inout) :: name(:) !< Atomic names
    character(len=:), allocatable, intent(out) :: errmsg
    logical, intent(out), optional :: alsovib
    type(thread_info), intent(in), optional :: ti

    integer :: lu, lp, i, j, ll
    character(len=:), allocatable :: line
    logical :: ok
    real*8, allocatable :: xat(:)

    ! initialize
    errmsg = ""
    if (present(alsovib)) alsovib = .false.

    ! deallocate
    if (allocated(x)) deallocate(x)
    if (allocated(z)) deallocate(z)
    if (allocated(name)) deallocate(name)

    lu = fopen_read(file,errstop=.false.,ti=ti)
    if (lu < 0) then
       errmsg = "Could not open file."
       return
    end if
    errmsg = "Error reading file: " // trim(file)

    ! read the number of atoms
    n = 0
    do while (getline_raw(lu,line))
       ll = len(line)
       lp = 45
       if (equalsub(line,1,15,"Number of atoms")) then
          ok = isinteger(n,line,lp)
          if (.not.ok) then
             errmsg = "Could not read number of atoms."
             goto 999
          end if
          exit
       endif
    enddo
    if (n == 0) then
       errmsg = "Error reading number of atoms."
       goto 999
    end if

    ! read the geometry
    allocate(z(n),x(3,n),name(n),xat(3*n))
    rewind(lu)
    do while (getline_raw(lu,line))
       ll = len(line)
       lp = 45
       if (equalsub(line,1,29,"Current cartesian coordinates")) then
          do i = 0, (3*n-1)/5
             read(lu,'(5E16.8)',err=999,end=999) (xat(5*i+j),j=1,min(5,3*n-5*i))
          enddo
       end if
       if (equalsub(line,1,14,"Atomic numbers")) then
          do i = 0, (n-1)/6
             read(lu,'(6I12)',err=999,end=999) (z(6*i+j),j=1,min(6,n-6*i))
          enddo
       endif
       if (present(alsovib)) then
          if (equalsub(line,1,6,"Vib-E2")) then
             alsovib = .true.
          endif
       end if
    enddo
    do i = 1, n
       x(:,i) = xat((i-1)*3+1:(i-1)*3+3)
       name(i) = nameguess(z(i))
    end do

    ! clean up
    deallocate(xat)

    errmsg = ""
999 continue
    call fclose(lu)

  end subroutine wfn_read_fchk_geometry

  !> Read the molecular geometry from a molden file. See the manual
  !> for the list of molden-generating programs that have been tested.
  module subroutine wfn_read_molden_geometry(file,n,x,z,name,errmsg,ti)
    use tools_io, only: fopen_read, lower, getline_raw, lgetword, nameguess, fclose
    use param, only: bohrtoa
    character*(*), intent(in) :: file !< Input file name
    integer, intent(out) :: n !< Number of atoms
    real*8, allocatable, intent(inout) :: x(:,:) !< Coordinates (bohr)
    integer, allocatable, intent(inout) :: z(:) !< Atomic numbers
    character*(10), allocatable, intent(inout) :: name(:) !< Atomic names
    character(len=:), allocatable, intent(out) :: errmsg
    type(thread_info), intent(in), optional :: ti

    integer :: lu, lp, idum, i
    character(len=:), allocatable :: line, keyword, word1, word2
    character*(1024) :: fixword
    logical :: ok, isang

    errmsg = ""
    ! deallocate
    if (allocated(x)) deallocate(x)
    if (allocated(z)) deallocate(z)
    if (allocated(name)) deallocate(name)

    lu = fopen_read(file,errstop=.false.,ti=ti)
    if (lu < 0) then
       errmsg = "Could not open file."
       return
    end if
    errmsg = "Error reading file: " // trim(file)

    ! read the number of atoms
    n = 0
    do while(next_keyword())
       if (trim(lower(keyword)) == "atoms") then
          n = 0
          ok = getline_raw(lu,line)
          if (.not.ok) goto 999
          do while(index(lower(line),"[") == 0 .and. len(trim(line)) > 0)
             n = n + 1
             ok = getline_raw(lu,line)
             if (.not.ok) goto 999
          end do
          exit
       end if
    end do
    if (n == 0) then
       errmsg = "Error reading number of atoms."
       goto 999
    end if
    allocate(x(3,n),z(n),name(n))

    ! read the geometry
    rewind(lu)
    do while(next_keyword())
       if (trim(lower(keyword)) == "atoms") exit
    end do
    if (len_trim(keyword) == 0) then
       errmsg = "Error reading geometry."
       goto 999
    end if

    ! geometry header -> detect the units for the geometry
    lp = 1
    word1 = lgetword(line,lp)
    word2 = lgetword(line,lp)
    isang = (trim(lower(word2)) == "(angs)".or.trim(lower(word2)) == "(ang)")

    ! read the atomic numbers and positions
    do i = 1, n
       ok = getline_raw(lu,line)
       if (.not.ok) goto 999
       read(line,*,err=999,end=999) fixword, idum, z(i), x(:,i)
       if (isang) x(:,i) = x(:,i) / bohrtoa
       name(i) = nameguess(z(i))
    end do

    errmsg = ""
999 continue
    call fclose(lu)

  contains

    function next_keyword()

      integer :: istart, iend
      logical :: next_keyword

      keyword = ""
      next_keyword = .false.

      do while(.true.)
         ok = getline_raw(lu,line,.false.)
         if (.not.ok) return
         if (index(lower(line),"[") > 0) exit
      end do
      next_keyword =.true.
      istart = index(lower(line),"[") + 1
      iend = index(lower(line),"]") - 1
      keyword = line(istart:iend)
      return

    end function next_keyword

  end subroutine wfn_read_molden_geometry

  !> Read the molecular geometry from a Gaussian output file (.log).
  module subroutine wfn_read_log_geometry(file,n,x,z,name,errmsg,ti)
    use tools_io, only: fopen_read, getline_raw, fclose, nameguess
    use types, only: realloc
    use param, only: bohrtoa
    character*(*), intent(in) :: file !< Input file name
    integer, intent(out) :: n !< Number of atoms
    real*8, allocatable, intent(inout) :: x(:,:) !< Coordinates (bohr)
    integer, allocatable, intent(inout) :: z(:) !< Atomic numbers
    character*(10), allocatable, intent(inout) :: name(:) !< Atomic names
    character(len=:), allocatable, intent(out) :: errmsg
    type(thread_info), intent(in), optional :: ti

    integer :: lu, idum
    character(len=:), allocatable :: line
    logical :: ok, lastinputor

    errmsg = ""
    ! deallocate
    if (allocated(x)) deallocate(x)
    if (allocated(z)) deallocate(z)
    if (allocated(name)) deallocate(name)

    lu = fopen_read(file,errstop=.false.,ti=ti)
    if (lu < 0) then
       errmsg = "Could not open file."
       return
    end if
    errmsg = "Error reading file: " // trim(file)

    n = 0
    allocate(x(3,10),z(10),name(10))
    lastinputor = .false.
    do while (getline_raw(lu,line))
       ok = (index(line,"Input orientation:") > 0)
       if (ok) then
          lastinputor = .true.
       elseif (.not.lastinputor) then
          ok = (index(line,"Standard orientation:") > 0)
          if (ok) lastinputor = .false.
       end if

       if (ok) then
          n = 0
          ok = getline_raw(lu,line)
          ok = ok .and. getline_raw(lu,line)
          ok = ok .and. getline_raw(lu,line)
          ok = ok .and. getline_raw(lu,line)
          if (.not.ok) goto 999
          do while (.true.)
             ok = getline_raw(lu,line)
             if (.not.ok) goto 999
             if (index(line,"---------") > 0) exit
             n = n + 1
             if (n > size(z,1)) then
                call realloc(x,3,2*n)
                call realloc(z,2*n)
                call realloc(name,2*n)
             end if
             read (line,*,err=999,end=999) idum, z(n), idum, x(:,n)
             name(n) = nameguess(z(n),.true.)
          end do
       end if
    end do
    if (n == 0) then
       errmsg = "No atoms found."
       goto 999
    end if
    x = x / bohrtoa
    call realloc(x,3,n)
    call realloc(z,n)
    call realloc(name,n)

    errmsg = ""
999 continue
    call fclose(lu)

  end subroutine wfn_read_log_geometry

  !> Read the molecular geometry from a psi4 output file (.dat).
  module subroutine wfn_read_dat_geometry(file,n,x,z,name,errmsg,ti)
    use tools_io, only: fopen_read, getline_raw, fclose, zatguess
    use types, only: realloc
    use param, only: bohrtoa
    character*(*), intent(in) :: file !< Input file name
    integer, intent(out) :: n !< Number of atoms
    real*8, allocatable, intent(inout) :: x(:,:) !< Coordinates (bohr)
    integer, allocatable, intent(inout) :: z(:) !< Atomic numbers
    character*(10), allocatable, intent(inout) :: name(:) !< Atomic names
    character(len=:), allocatable, intent(out) :: errmsg
    type(thread_info), intent(in), optional :: ti

    integer :: lu, i
    character(len=:), allocatable :: line
    logical :: ok, reloc

    errmsg = ""
    ! deallocate
    if (allocated(x)) deallocate(x)
    if (allocated(z)) deallocate(z)
    if (allocated(name)) deallocate(name)

    lu = fopen_read(file,errstop=.false.,ti=ti)
    if (lu < 0) then
       errmsg = "Could not open file."
       return
    end if
    errmsg = "Error reading file: " // trim(file)

    n = 0
    allocate(x(3,10),z(10),name(10))
    do while (getline_raw(lu,line))
       reloc = .false.
       if (index(line,"==> Geometry <==") > 0) then
          ok = .true.
          do i = 1, 8
             ok = ok .and. getline_raw(lu,line)
          end do
          if (.not.ok) goto 999
          do while (.true.)
             ok = getline_raw(lu,line)
             if (.not.ok) goto 999
             if (len_trim(line) == 0) exit
             n = n + 1
             if (n > size(z,1)) then
                call realloc(x,3,2*n)
                call realloc(z,2*n)
                call realloc(name,2*n)
                reloc = .true.
             end if
             read (line,*,err=999,end=999) name(n), x(:,n)
             z(n) = zatguess(name(n))
          end do
          if (reloc) then
             call realloc(x,3,n)
             call realloc(z,n)
             call realloc(name,n)
          end if
       end if
    end do
    if (n == 0) then
       errmsg = "No atoms found."
       goto 999
    end if
    x = x / bohrtoa

    errmsg = ""
999 continue
    call fclose(lu)

  end subroutine wfn_read_dat_geometry

  !> Read the molecular geometry from a postg output file (.pgout).
  module subroutine wfn_read_pgout_geometry(file,n,x,z,name,errmsg,ti)
    use tools_io, only: fopen_read, getline_raw, fclose, zatguess, equalsub
    use types, only: realloc
    character*(*), intent(in) :: file !< Input file name
    integer, intent(out) :: n !< Number of atoms
    real*8, allocatable, intent(inout) :: x(:,:) !< Coordinates (bohr)
    integer, allocatable, intent(inout) :: z(:) !< Atomic numbers
    character*(10), allocatable, intent(inout) :: name(:) !< Atomic names
    character(len=:), allocatable, intent(out) :: errmsg
    type(thread_info), intent(in), optional :: ti

    integer :: lu, idum
    character(len=:), allocatable :: line
    logical :: ok

    errmsg = ""
    ! deallocate
    if (allocated(x)) deallocate(x)
    if (allocated(z)) deallocate(z)
    if (allocated(name)) deallocate(name)

    lu = fopen_read(file,errstop=.false.,ti=ti)
    if (lu < 0) then
       errmsg = "Could not open file."
       return
    end if
    errmsg = "Error reading file: " // trim(file)

    n = 0
    allocate(x(3,10),z(10),name(10))
    main: do while (getline_raw(lu,line))
       if (equalsub(line,1,7,"# n  At")) then
          do while (.true.)
             ok = getline_raw(lu,line)
             if (.not.ok) goto 999
             if (equalsub(line,1,1,"#")) exit main

             n = n + 1
             if (n > size(z,1)) then
                call realloc(x,3,2*n)
                call realloc(z,2*n)
                call realloc(name,2*n)
             end if
             read (line,*,err=999,end=999) idum, name(n), x(1,n), x(2,n), x(3,n)
             z(n) = zatguess(name(n))
          end do
          call realloc(x,3,n)
          call realloc(z,n)
          call realloc(name,n)
       end if
    end do main
    if (n == 0) then
       errmsg = "No atoms found."
       goto 999
    endif

    errmsg = ""
999 continue
    call fclose(lu)

  end subroutine wfn_read_pgout_geometry

  !> Read the molecular geometry from an orca output file (.out).
  module subroutine wfn_read_orca_geometry(file,n,x,z,name,errmsg,ti)
    use tools_io, only: fopen_read, getline_raw, fclose, zatguess, equalsub
    use types, only: realloc
    use param, only: bohrtoa
    character*(*), intent(in) :: file
    integer, intent(out) :: n
    real*8, allocatable, intent(inout) :: x(:,:)
    integer, allocatable, intent(inout) :: z(:)
    character*(10), allocatable, intent(inout) :: name(:)
    character(len=:), allocatable, intent(out) :: errmsg
    type(thread_info), intent(in), optional :: ti

    integer :: lu
    character(len=:), allocatable :: line
    logical :: ok

    errmsg = ""
    ! deallocate
    if (allocated(x)) deallocate(x)
    if (allocated(z)) deallocate(z)
    if (allocated(name)) deallocate(name)

    lu = fopen_read(file,errstop=.false.,ti=ti)
    if (lu < 0) then
       errmsg = "Could not open file."
       return
    end if
    errmsg = "Error reading file: " // trim(file)

    n = 0
    allocate(x(3,10),z(10),name(10))
    main: do while (getline_raw(lu,line))
       if (equalsub(line,1,33,"CARTESIAN COORDINATES (ANGSTROEM)")) then
          n = 0
          ok = getline_raw(lu,line)
          do while (.true.)
             ok = getline_raw(lu,line)
             if (.not.ok) goto 999
             if (len_trim(line) == 0) exit

             n = n + 1
             if (n > size(z,1)) then
                call realloc(x,3,2*n)
                call realloc(z,2*n)
                call realloc(name,2*n)
             end if
             read (line,*,err=999,end=999) name(n), x(1,n), x(2,n), x(3,n)
             z(n) = zatguess(name(n))
          end do
       end if
    end do main

    if (n == 0) then
       errmsg = "No atoms found."
       goto 999
    else
       call realloc(x,3,n)
       call realloc(z,n)
       call realloc(name,n)
       x = x / bohrtoa
    endif

    errmsg = ""
999 continue
    call fclose(lu)

  end subroutine wfn_read_orca_geometry

  !> Read the wavefunction from a wfn file
  module subroutine read_wfn(f,cptr,file,errmsg,ti)
    use tools_io, only: fopen_read, zatguess, fclose
    class(molwfn), intent(inout) :: f !< Output field
    type(c_ptr), intent(in) :: cptr
    character*(*), intent(in) :: file !< Input file
    character(len=:), allocatable, intent(out) :: errmsg
    type(thread_info), intent(in), optional :: ti

    integer :: luwfn, nat, iz, istat, i, j, num1, num2
    integer :: nalpha, ioc
    real*8 :: x(3), zreal, ene0, ene
    character*4 :: orbtyp
    character*2 :: dums, elem
    logical :: isfrac, found
    character*8 :: dum1

    errmsg = "Error reading file: " // trim(file)
    f%molden_type = molden_type_unknown
    f%useecp = .false.
    f%issto = .false.
    f%hasvirtual = .false.
    f%virtinfile = .false.
    f%nedf = 0

    ! read number of atoms, primitives, orbitals
    luwfn = fopen_read(file,errstop=.false.,ti=ti)
    if (luwfn < 0) goto 999
    read (luwfn,*,err=999,end=999)
    read (luwfn,101,err=999,end=999) orbtyp, f%nmoocc, f%npri, nat
    f%nmoall = f%nmoocc
    f%nalpha_virt = 0

    ! atomic positions and numbers
    do i = 1, nat
       read(luwfn,106,err=999,end=999) elem, x, zreal
       iz = zatguess(elem)
       if (iz /= nint(zreal)) f%useecp = .true.
    end do

    ! center assignments, types of primitives
    if (allocated(f%icenter)) deallocate(f%icenter)
    allocate(f%icenter(f%npri),stat=istat)
    if (istat /= 0) goto 999
    if (allocated(f%itype)) deallocate(f%itype)
    allocate(f%itype(f%npri),stat=istat)
    if (istat /= 0) goto 999
    read(luwfn,102,err=999,end=999) (f%icenter(i),i=1,f%npri)
    read(luwfn,102,err=999,end=999) (f%itype(i),i=1,f%npri)
    if (any(f%itype(1:f%npri) > 56)) then
       errmsg = "primitive type not supported"
       goto 999
    endif

    ! primitive exponents
    if (allocated(f%e)) deallocate(f%e)
    allocate(f%e(f%npri),stat=istat)
    if (istat /= 0) goto 999
    read(luwfn,103,err=999,end=999) (f%e(i),i=1,f%npri)

    ! deal with ecps
    dums=""
    do while (dums.ne."MO")
       read (luwfn,'(A2)',err=999,end=999) dums
    enddo
    backspace(luwfn)

    ! occupations and orbital coefficients
    if (allocated(f%occ)) deallocate(f%occ)
    allocate(f%occ(f%nmoocc),stat=istat)
    if (istat /= 0) goto 999
    if (allocated(f%ene)) deallocate(f%ene)
    allocate(f%ene(f%nmoocc),stat=istat)
    if (istat /= 0) goto 999
    f%hasene = .true.
    if (allocated(f%cmo)) deallocate(f%cmo)
    allocate(f%cmo(f%nmoocc,f%npri),stat=istat)
    if (istat /= 0) goto 999
    isfrac = .false.
    num1 = 0
    num2 = 0
    ene0 = -1d30
    nalpha = -1
    found = .false.
    do i = 1, f%nmoocc
       read(luwfn,104,err=999,end=999) f%occ(i), ene
       read(luwfn,105,err=999,end=999) (f%cmo(i,j),j=1,f%npri)
       f%ene(i) = ene
       ioc = nint(f%occ(i))
       if (abs(ioc-f%occ(i)) > 1d-10) then
          isfrac = .true.
       else if (ioc == 1) then
          num1 = num1 + 1
       else if (ioc == 2) then
          num2 = num2 + 1
       endif
       if (ene < ene0-1d-3) then
          nalpha = i-1
          found = .true.
       end if
       ene0 = ene
    end do
    read(luwfn,*,err=999,end=999) dum1

    ! determine the type of wavefunction
    ! 0 - restricted, 1 - unrestricted, 2 - fractional
    if (isfrac) then
       f%wfntyp = wfn_frac
       f%nalpha = 0
    else if (num1 == 0) then
       f%wfntyp = wfn_rhf
       f%nalpha = nalpha
       f%nalpha_virt = 0
    else if (num2 == 0) then
       if (.not.found) nalpha = f%nmoocc ! special case: there are no beta orbitals
       f%wfntyp = wfn_uhf
       f%nalpha = nalpha
       f%nalpha_virt = 0
    else
       ! assume rohf
       f%wfntyp = wfn_rohf
       f%nalpha = num2
       f%nalpha_virt = 0
    endif
    call fclose(luwfn)

    ! prune repeated primitives
    call prune_primitives(f)

    ! calculate the range of each primitive (in distance^2)
    call complete_struct(f,cptr)

101  format (4X,A4,10X,3(I5,15X))
102  format(20X,20I3)
103  format(10X,5E14.7)
104  format(35X,F12.7,15X,F12.6)
105  format(5(E16.8))
106  format(2X,A2,20X,3F12.8,10X,F5.1)

    errmsg = ""
    return
999 continue
    if (luwfn > 0) call fclose(luwfn)

  end subroutine read_wfn

  !> Read the wavefunction from a wfx file
  module subroutine read_wfx(f,cptr,file,errmsg,ti)
    use tools_io, only: fopen_read, getline_raw, fclose, equalsub
    use param, only: mlen
    class(molwfn), intent(inout) :: f !< Output field
    type(c_ptr), intent(in) :: cptr
    character*(*), intent(in) :: file !< Input file
    character(len=:), allocatable, intent(out) :: errmsg
    type(thread_info), intent(in), optional :: ti

    integer :: luwfn, ncore, i, num1, num2, ioc, nalpha
    character(len=:), allocatable :: line, errmsg2
    character(len=mlen) :: mline
    logical :: isfrac

    errmsg = "Error reading file: " // trim(file)
    errmsg2 = ""
    f%molden_type = molden_type_unknown
    f%useecp = .false.
    f%issto = .false.
    f%hasvirtual = .false.
    f%virtinfile = .false.
    f%nalpha_virt = 0

    ! first pass
    luwfn = fopen_read(file,errstop=.false.,ti=ti)
    if (luwfn < 0) goto 999
    f%nmoocc = 0
    ncore = 0
    f%npri = 0
    f%nedf = 0
    nalpha = 0
    do while (getline_raw(luwfn,line))
       line = adjustl(line)
       if (equalsub(line,1,1,"<") .and. .not.equalsub(line,2,2,"/")) then
          if (trim(line) == "<Number of Occupied Molecular Orbitals>") then
             read (luwfn,*,err=999,end=999) f%nmoocc
             f%nmoall = f%nmoocc
          elseif (trim(line) == "<Number of Alpha Electrons>") then
             read (luwfn,*,err=999,end=999) nalpha
          elseif (trim(line) == "<Number of Core Electrons>") then
             read (luwfn,*,err=999,end=999) ncore
          elseif (trim(line) == "<Number of Primitives>") then
             read(luwfn,*,err=999,end=999) f%npri
          elseif (trim(line) == "<Number of EDF Primitives>") then
             read(luwfn,*,err=999,end=999) f%nedf
          endif
       endif
    enddo

    if (f%nmoocc == 0) then
       errmsg = "Number of Occupied Molecular Orbitals tag not found"
       goto 999
    end if
    if (f%npri == 0) then
       errmsg = "Number of Primitives tag not found"
       goto 999
    end if
    if (ncore > 0) f%useecp = .true.

    ! allocate memory
    allocate(f%icenter(f%npri))
    allocate(f%itype(f%npri))
    allocate(f%e(f%npri))
    allocate(f%occ(f%nmoocc))
    allocate(f%ene(f%nmoocc))
    f%ene = 0d0
    f%hasene = .false.
    allocate(f%cmo(f%nmoocc,f%npri))
    if (f%nedf > 0) then
       allocate(f%icenter_edf(f%nedf))
       allocate(f%itype_edf(f%nedf))
       allocate(f%e_edf(f%nedf))
       allocate(f%c_edf(f%nedf))
    endif

    ! second pass
    rewind(luwfn)
    do while (.true.)
       read(luwfn,'(A)',end=20,err=999) mline
       line = adjustl(mline)
       if (len_trim(line) < 2) then
          cycle
       else if (equalsub(line,1,1,"<") .and. .not.equalsub(line,2,2,"/")) then
          if (trim(line) == "<Primitive Centers>") then
             f%icenter = wfx_read_integers(luwfn,f%npri,errmsg2)
          elseif (trim(line) == "<Primitive Types>") then
             f%itype = wfx_read_integers(luwfn,f%npri,errmsg2)
             if (any(f%itype(1:f%npri) > 56)) then
                errmsg = "primitive type not supported"
                goto 999
             end if
          elseif (trim(line) == "<Primitive Exponents>") then
             f%e = wfx_read_reals1(luwfn,f%npri,errmsg2)
          elseif (trim(line) == "<Molecular Orbital Occupation Numbers>") then
             f%occ = wfx_read_reals1(luwfn,f%nmoocc,errmsg2)
          elseif (trim(line) == "<Molecular Orbital Energies>") then
             f%ene = wfx_read_reals1(luwfn,f%nmoocc,errmsg2)
             f%hasene = .true. ! a read error aborts the whole load below
          elseif (trim(line) == "<Molecular Orbital Primitive Coefficients>") then
             read(luwfn,*,err=999,end=999)
             do i = 1, f%nmoocc
                read(luwfn,*,err=999,end=999)
                read(luwfn,*,err=999,end=999)
                f%cmo(i,:) = wfx_read_reals1(luwfn,f%npri,errmsg2)
             enddo
          elseif (trim(line) == "<EDF Primitive Centers>") then
             f%icenter_edf = wfx_read_integers(luwfn,f%nedf,errmsg2)
          elseif (trim(line) == "<EDF Primitive Types>") then
             f%itype_edf = wfx_read_integers(luwfn,f%nedf,errmsg2)
             if (any(f%itype_edf(1:f%nedf) > 56)) then
                errmsg = "primitive type not supported"
                goto 999
             end if
          elseif (trim(line) == "<EDF Primitive Exponents>") then
             f%e_edf = wfx_read_reals1(luwfn,f%nedf,errmsg2)
          elseif (trim(line) == "<EDF Primitive Coefficients>") then
             f%c_edf = wfx_read_reals1(luwfn,f%nedf,errmsg2)
          endif
          if (len_trim(errmsg2) > 0) then
             errmsg = errmsg2
             goto 999
          end if
       endif
    enddo
20  continue

    ! wavefunction type
    isfrac = .false.
    num1 = 0
    num2 = 0
    do i = 1, f%nmoocc
       ioc = nint(f%occ(i))
       if (abs(ioc-f%occ(i)) > 1d-10) then
          isfrac = .true.
       else if (ioc == 1) then
          num1 = num1 + 1
       else if (ioc == 2) then
          num2 = num2 + 1
       endif
    end do

    ! it is assumed that the alpha and beta electrons are in order
    if (isfrac) then
       f%wfntyp = wfn_frac
       f%nalpha = 0
    else if (num1 == 0) then
       f%wfntyp = wfn_rhf
       f%nalpha = nalpha
    else if (num2 == 0) then
       f%wfntyp = wfn_uhf
       f%nalpha = nalpha
    else
       f%wfntyp = wfn_rohf
       f%nalpha = num2
    endif

    ! done
    call fclose(luwfn)

    ! prune repeated primitives
    call prune_primitives(f)

    ! calculate the range of each primitive (in distance^2)
    call complete_struct(f,cptr)

    errmsg = ""
    return
999 continue
    if (luwfn > 0) call fclose(luwfn)

  end subroutine read_wfx

  !> Read the wavefunction from a Gaussian formatted checkpoint file (fchk)
  module subroutine read_fchk(f,cptr,file,readvirtual,errmsg,ti)
    use tools_io, only: fopen_read, getline_raw, isinteger, ferror, fclose, equalsub,&
       warning
    use iso_c_binding, only: c_f_pointer
    use crystalmod, only: crystal
    use param, only: sqpi
    class(molwfn), intent(inout) :: f !< Output field
    type(c_ptr), intent(in) :: cptr
    character*(*), intent(in) :: file !< Input file
    logical, intent(in) :: readvirtual !< Read the virtual orbitals
    character(len=:), allocatable, intent(out) :: errmsg
    type(thread_info), intent(in), optional :: ti

    character(len=:), allocatable :: line
    integer :: lp, i, j, k, nn, nm, nl, nc, ns, ncar, nsph
    integer :: luwfn, nelec, nalpha, nbassph, nbascar, nbeta, ncshel, nshel, lmax
    integer :: ityp, nmoread, namoread, nmoalla, nmoallb
    logical :: ok, doexit, ispsi4
    real*8 :: norm
    integer, allocatable :: ishlt(:), ishlpri(:), ishlat(:), itemp(:,:)
    real*8, allocatable :: exppri(:), ccontr(:), pccontr(:), motemp(:), mocoef(:,:), mosph(:,:)
    real*8, allocatable :: cnorm(:), cpri(:), rtemp(:,:), enea(:), eneb(:)
    real*8, allocatable :: motemp2(:), ene2(:), znuc(:)
    integer, allocatable :: iord(:)
    logical, allocatable :: icdup(:)
    type(crystal), pointer :: c
    integer :: off, nznuc
    real*8, external :: CINTgto_norm
    integer, external :: CINTcgto_cart, CINTcgto_spheric
    ! translation between primitive ordering fchk -> critic2
    !           1   2 3 4    5  6  7  8  9 10    11  12  13  14  15  16  17  18  19  20
    ! fchk:     s   x y z   xx yy zz xy xz yz   xxx yyy zzz xyy xxy xxz xzz yzz yyz xyz
    ! critic2:  s   x y z   xx yy zz xy xz yz   xxx yyy zzz xxy xxz yyz xyy xzz yzz xyz
    !
    !             21   22   23   24   25   26   27   28   29   30   31   32   33   34   35
    ! fchk:     zzzz yzzz yyzz yyyz yyyy xzzz xyzz xyyz xyyy xxzz xxyz xxyy xxxz xxxy xxxx
    ! critic2:  xxxx yyyy zzzz xxxy xxxz xyyy yyyz xzzz yzzz xxyy xxzz yyzz xxyz xyyz xyzz
    ! reorder the primitives within the same shell
    ! typtrans(fchk) = critic2
    integer, parameter :: typtrans(35) = (/&
       !1   2  3  4    5  6  7  8  9  10    11  12  13  14  15  16  17  18  19  20
       1,   2, 3, 4,   5, 6, 7, 8, 9, 10,   11, 12, 13, 17, 14, 15, 18, 19, 16, 20,&
       !21 22  23  24  25  26  27  28  29  30  31  32  33  34  35
       23, 29, 32, 27, 22, 28, 35, 34, 26, 31, 33, 30, 25, 24, 21&
       /)

    ! Delta for reordering the MO coefficients when interfacing with libCINT (Cartesian):
    ! cint:  s   x y z   xx xy xz yy yz zz   xxx xxy xxz xyy xyz xzz yyy yyz yzz zzz
    !        1   2 3 4    5  6  7  8  9 10    11  12  13  14  15  16  17  18  19  20
    ! fchk:  s   x y z   xx yy zz xy xz yz   xxx yyy zzz xyy xxy xxz xzz yzz yyz xyz
    !        1   2 3 4    5  8 10  6  7  9    11  17  20  14  12  13  16  19  18  15
    !        ------------------------------------------------------------------------
    ! delta: 0   0 0 0    0  2  3 -2 -2 -1     0   5   7   0  -3  -3  -1   1  -1  -5
    !
    ! cint:  xxxx xxxy xxxz xxyy xxyz xxzz xyyy xyyz xyzz xzzz yyyy yyyz yyzz yzzz zzzz
    !         21   22   23   24   25   26   27   28   29   30   31   32   33   34   35
    ! fchk:  zzzz yzzz yyzz yyyz yyyy xzzz xyzz xyyz xyyy xxzz xxyz xxyy xxxz xxxy xxxx
    !         35   34   33   32   31   30   29   28   27   26   25   24   23   22   21
    !        --------------------------------------------------------------------------
    ! delta:  14   12   10    8    6    4    2    0   -2   -4   -6   -8  -10  -12   -14
    !
    integer, parameter :: icintcar(35) = (/&
       0, 0, 0, 0, 0, 2, 3, -2, -2, -1, 0, 5, 7, 0, -3, -3, -1, 1, -1, -5,&
       14, 12, 10, 8, 6, 4, 2, 0, -2, -4, -6, -8, -10, -12, -14/)

    ! Delta for reordering the MO coefficients when interfacing with libCINT (spherical):
    ! I couldn't find the specs for the fchk and libCINT orders (beyond f-shell). These
    ! were determined by examining the diagonal of the DM in simple calculations.
    integer, parameter :: icintsph(25) = (/&
       0, 0, 0, 0, 2, 2, -1, 1, -4, 3, 3, 0, 2, -3, 1, -6, 4, 4, 1, 3, -2, 2, -5, 1, -8 /)
    !  s  <- p ->  <---   d   --->  <---       f     --->  <---          g         --->

    ! initialize
    errmsg = "Error reading file: " // trim(file)

    ! no ecps for now
    f%molden_type = molden_type_unknown
    f%useecp = .false.
    f%issto = .false.
    f%nedf = 0
    f%hasene = .false.

    ! first pass: dimensions
    luwfn = fopen_read(file,errstop=.false.,ti=ti)
    if (luwfn < 0) goto 999
    f%wfntyp = wfn_rhf

    ! first pass: dimensions
    nelec = 0
    nalpha = 0
    nbeta = 0
    nmoalla = 0
    nmoallb = 0
    ispsi4 = .false.
    do while (getline_raw(luwfn,line,.false.))
       lp = 50
       if (equalsub(line,1,17,"Generated by Psi4")) then
          ispsi4 = .true.
       elseif (equalsub(line,1,19,"Number of electrons")) then
          ok = isinteger(nelec,line,lp)
       elseif (equalsub(line,1,25,"Number of alpha electrons")) then
          ok = isinteger(nalpha,line,lp)
       elseif (equalsub(line,1,25,"Number of beta electrons")) then
          ok = isinteger(nbeta,line,lp)
       elseif (equalsub(line,1,25,"Number of basis functions")) then
          ok = isinteger(nbassph,line,lp)
       elseif (equalsub(line,1,24,"Number of beta electrons")) then
          ok = isinteger(nbeta,line,lp)
       elseif (equalsub(line,1,27,"Number of contracted shells")) then
          ok = isinteger(ncshel,line,lp)
       elseif (equalsub(line,1,26,"Number of primitive shells")) then
          ok = isinteger(nshel,line,lp)
       elseif (equalsub(line,1,24,"Highest angular momentum")) then
          ok = isinteger(lmax,line,lp)
       elseif (equalsub(line,1,22,"Alpha Orbital Energies")) then
          ok = isinteger(nmoalla,line,lp)
       elseif (equalsub(line,1,21,"Beta Orbital Energies")) then
          ok = isinteger(nmoallb,line,lp)
          f%wfntyp = wfn_uhf
       endif
    enddo

    ! ECPs not implemented yet
    if (nelec == 0) then
       errmsg = "nelec = 0 reading fchk file"
       goto 999
    end if
    if (nmoalla == 0) then
       errmsg = "nmoall = 0 reading fchk file"
       goto 999
    end if

    ! Count the number of MOs
    if (f%wfntyp == wfn_uhf) then
       f%nmoocc = nelec
       f%nalpha = nalpha
       nmoread = (nmoalla+nmoallb)
       namoread = nmoalla
    else
       if (nalpha == nbeta) then
          f%wfntyp = wfn_rhf
          f%nmoocc = nelec / 2
          f%nalpha = nelec / 2
       else
          f%wfntyp = wfn_rohf
          f%nmoocc = nalpha
          f%nalpha = nbeta
       end if
       nmoread = nmoalla
       namoread = nmoalla
    endif

    ! does the file contain virtual orbitals?
    f%virtinfile = (nmoalla + nmoallb > f%nmoocc)

    if (.not.readvirtual) then
       nmoread = f%nmoocc
       if (f%wfntyp == wfn_rohf) then
          namoread = f%nmoocc
       else
          namoread = f%nalpha
       end if
       f%hasvirtual = .false.
       f%nmoall = nmoread
       f%nalpha_virt = 0
    else
       f%nmoall = nmoread
       f%hasvirtual = (f%nmoall /= f%nmoocc)
       f%nalpha_virt = nmoalla - nalpha
    end if

    ! allocate sutff
    allocate(f%occ(f%nmoocc))
    allocate(ishlt(ncshel),ishlpri(ncshel),ishlat(ncshel))
    allocate(exppri(nshel),ccontr(nshel),pccontr(nshel))

    ! type of wavefunction -> occupations
    if (f%wfntyp == wfn_uhf) then
       f%occ = 1
    elseif (f%wfntyp == wfn_rohf) then
       f%occ(1:f%nalpha) = 2
       f%occ(f%nalpha+1:f%nmoocc) = 1
    else
       f%occ = 2
    end if

    ! rewind
    rewind(luwfn)

    ! second pass
    allocate(motemp(nbassph*nmoread))
    allocate(enea(nmoalla),eneb(nmoallb))
    enea = 0d0
    eneb = 0d0
    do while (getline_raw(luwfn,line,.false.))
       lp = 45
       if (equalsub(line,1,11,"Shell types")) then
          do i = 0, (ncshel-1)/6
             read(luwfn,'(6I12)',err=999,end=999) (ishlt(6*i+j),j=1,min(6,ncshel-6*i))
          enddo
       elseif (equalsub(line,1,15,"Nuclear charges")) then
          ! with an effective core potential, the atomic number minus
          ! the number of core electrons
          lp = 50
          ok = isinteger(nznuc,line,lp)
          if (ok .and. nznuc > 0) then
             if (allocated(znuc)) deallocate(znuc)
             allocate(znuc(nznuc))
             read(luwfn,'(5E16.8)',err=999,end=999) (znuc(i),i=1,nznuc)
          end if
       elseif (equalsub(line,1,30,"Number of primitives per shell")) then
          do i = 0, (ncshel-1)/6
             read(luwfn,'(6I12)',err=999,end=999) (ishlpri(6*i+j),j=1,min(6,ncshel-6*i))
          enddo
       elseif (equalsub(line,1,30,"Shell to atom map")) then
          do i = 0, (ncshel-1)/6
             read(luwfn,'(6I12)',err=999,end=999) (ishlat(6*i+j),j=1,min(6,ncshel-6*i))
          enddo
       elseif (equalsub(line,1,19,"Primitive exponents")) then
          do i = 0, (nshel-1)/5
             read(luwfn,'(5E16.8)',err=999,end=999) (exppri(5*i+j),j=1,min(5,nshel-5*i))
          enddo
       elseif (equalsub(line,1,24,"Contraction coefficients")) then
          do i = 0, (nshel-1)/5
             read(luwfn,'(5E16.8)',err=999,end=999) (ccontr(5*i+j),j=1,min(5,nshel-5*i))
          enddo
       elseif (equalsub(line,1,31,"P(S=P) Contraction coefficients")) then
          do i = 0, (nshel-1)/5
             read(luwfn,'(5E16.8)',err=999,end=999) (pccontr(5*i+j),j=1,min(5,nshel-5*i))
          enddo
       elseif (equalsub(line,1,22,"Alpha Orbital Energies")) then
          read(luwfn,'(5E16.8)',err=999,end=999) (enea(i),i=1,nmoalla)
       elseif (equalsub(line,1,21,"Beta Orbital Energies")) then
          read(luwfn,'(5E16.8)',err=999,end=999) (eneb(i),i=1,nmoallb)
       elseif (equalsub(line,1,21,"Alpha MO coefficients")) then
          read(luwfn,'(5E16.8)',err=999,end=999) (motemp(i),i=1,namoread*nbassph)
       elseif (equalsub(line,1,21,"Beta MO coefficients")) then
          read(luwfn,'(5E16.8)',err=999,end=999) (motemp(i),i=namoread*nbassph+1,nmoread*nbassph)
       endif
    enddo

    ! we are done with the file
    call fclose(luwfn)
    luwfn = -1

    ! store the orbital energies in the same packed MO order as the
    ! coefficient rows read above (alpha block, then beta block)
    allocate(f%ene(nmoread))
    f%ene(1:namoread) = enea(1:namoread)
    f%ene(namoread+1:nmoread) = eneb(1:nmoread-namoread)
    f%hasene = .true.
    deallocate(enea,eneb)

    ! An unrestricted fchk lists all the alpha orbitals (occupied, then
    ! virtual) followed by all the beta orbitals, but the internal
    ! ordering is occupied (alpha, then beta) followed by virtual
    ! (alpha, then beta). Reorder the coefficient rows and their
    ! energies. Without the virtuals only the occupied blocks are read,
    ! and those are already in the internal order.
    if (f%wfntyp == wfn_uhf .and. readvirtual) then
       allocate(iord(nmoread))
       do i = 1, f%nalpha ! occupied alpha
          iord(i) = i
       end do
       do i = 1, f%nmoocc - f%nalpha ! occupied beta
          iord(f%nalpha+i) = nmoalla + i
       end do
       do i = 1, f%nalpha_virt ! virtual alpha
          iord(f%nmoocc+i) = f%nalpha + i
       end do
       do i = 1, nmoread - f%nmoocc - f%nalpha_virt ! virtual beta
          iord(f%nmoocc+f%nalpha_virt+i) = nmoalla + (f%nmoocc - f%nalpha) + i
       end do

       allocate(motemp2(nbassph*nmoread),ene2(nmoread))
       do i = 1, nmoread
          motemp2((i-1)*nbassph+1:i*nbassph) = motemp((iord(i)-1)*nbassph+1:iord(i)*nbassph)
          ene2(i) = f%ene(iord(i))
       end do
       call move_alloc(motemp2,motemp)
       call move_alloc(ene2,f%ene)
       deallocate(iord)
    end if

    ! unfold sp shells next
    allocate(icdup(ncshel))
    nshel = 0
    ncshel = 0
    do i = 1, size(icdup)
       if (ishlt(i) == -1) then
          icdup(i) = .true.
          ncshel = ncshel + 2
          nshel = nshel + 2 * ishlpri(i)
       else
          icdup(i) = .false.
          ncshel = ncshel + 1
          nshel = nshel + ishlpri(i)
       endif
    end do

    ! transfer the information to the temporary sp-unfolded arrays
    allocate(itemp(ncshel,3),rtemp(nshel,2))
    nn = 0
    nm = 0
    nl = 0
    do i = 1, size(icdup)
       if (icdup(i)) then
          nn = nn + 1
          itemp(nn,1) = 0
          itemp(nn,2) = ishlpri(i)
          itemp(nn,3) = ishlat(i)
          rtemp(nl+1:nl+ishlpri(i),1) = exppri(nm+1:nm+ishlpri(i))
          rtemp(nl+1:nl+ishlpri(i),2) = ccontr(nm+1:nm+ishlpri(i))
          nl = nl + ishlpri(i)

          nn = nn + 1
          itemp(nn,1) = 1
          itemp(nn,2) = ishlpri(i)
          itemp(nn,3) = ishlat(i)
          rtemp(nl+1:nl+ishlpri(i),1) = exppri(nm+1:nm+ishlpri(i))
          rtemp(nl+1:nl+ishlpri(i),2) = pccontr(nm+1:nm+ishlpri(i))
          nl = nl + ishlpri(i)
       else
          nn = nn + 1
          itemp(nn,1) = ishlt(i)
          itemp(nn,2) = ishlpri(i)
          itemp(nn,3) = ishlat(i)
          rtemp(nl+1:nl+ishlpri(i),1) = exppri(nm+1:nm+ishlpri(i))
          rtemp(nl+1:nl+ishlpri(i),2) = ccontr(nm+1:nm+ishlpri(i))
          nl = nl + ishlpri(i)
       endif
       nm = nm + ishlpri(i)
    end do

    ! move the sp-unfolded information back and reallocate
    deallocate(ishlt,ishlpri,ishlat,exppri,ccontr,pccontr,icdup)
    allocate(ishlt(ncshel),ishlpri(ncshel),ishlat(ncshel),exppri(nshel),ccontr(nshel))
    ishlt = itemp(:,1)
    ishlpri = itemp(:,2)
    ishlat = itemp(:,3)
    exppri = rtemp(:,1)
    ccontr = rtemp(:,2)
    deallocate(itemp,rtemp)

    ! h primitives not supported, for now
    if (any(abs(ishlt) > 4)) then
       errmsg = 'h primitives not suppported in fchk (fix me!)'
       goto 999
    end if

    ! psi4 up to version 1.11 writes the Cartesian g functions in the
    ! order of the molden format (xxxx yyyy zzzz xxxy ...), not in the
    ! order of Gaussian (zzzz yzzz ...), which is the one used here
    ! (typtrans); later versions follow Gaussian. The file does not say
    ! which version wrote it.
    if (ispsi4 .and. any(ishlt == 4)) then
       call ferror('read_fchk','Cartesian g functions in a fchk file written by psi4: psi4 up to &
          &version 1.11 writes them in an order that is not the one of Gaussian, which is the one &
          &used to read this file. If the file comes from one of those versions, the density and &
          &all the properties of this field are wrong: use the molden file or pure (spherical) &
          &functions instead',warning)
    end if

    ! count the number of primitives and basis functions
    f%npri = 0
    nbascar = 0
    nbassph = 0
    do i = 1, ncshel
       ityp = ishlt(i)
       nbascar = nbascar + nshlt(abs(ityp))
       nbassph = nbassph + nshlt(ityp)
       f%npri = f%npri + nshlt(abs(ishlt(i))) * ishlpri(i)
    enddo

    ! Convert spherical basis functions to Cartesian and build the
    ! mocoef.  The spherical coeffs are used in libCINT, so keep the
    ! original coeffs around. Deallocate the temporary motemp.
    allocate(mocoef(nmoread,nbascar),mosph(nmoread,nbassph))
    nc = 0
    ns = 0
    do j = 1, ncshel
       nsph = nshlt(ishlt(j))
       ncar = nshlt(abs(ishlt(j)))
       if (nsph == ncar) then
          do i = 1, nmoread
             mocoef(i,nc+1:nc+ncar) = motemp((i-1)*nbassph+ns+1:(i-1)*nbassph+ns+nsph)
          end do
       elseif (ishlt(j) == -2) then
          do i = 1, nmoread
             mocoef(i,nc+1:nc+ncar) = matmul(motemp((i-1)*nbassph+ns+1:(i-1)*nbassph+ns+nsph),dsphcar)
          end do
       elseif (ishlt(j) == -3) then
          do i = 1, nmoread
             mocoef(i,nc+1:nc+ncar) = matmul(motemp((i-1)*nbassph+ns+1:(i-1)*nbassph+ns+nsph),fsphcar)
          end do
       elseif (ishlt(j) == -4) then
          do i = 1, nmoread
             mocoef(i,nc+1:nc+ncar) = matmul(motemp((i-1)*nbassph+ns+1:(i-1)*nbassph+ns+nsph),gsphcar_fchk)
          end do
       else
          errmsg = 'h and higher primitives not supported yet'
          goto 999
       endif
       do i = 1, nmoread
          mosph(i,ns+1:ns+nsph) = motemp((i-1)*nbassph+ns+1:(i-1)*nbassph+ns+nsph)
       end do
       ns = ns + nsph
       nc = nc + ncar
    end do
    deallocate(motemp)

    ! Assign primitive center and type, exponents, etc.
    allocate(f%icenter(f%npri))
    allocate(f%itype(f%npri))
    allocate(f%e(f%npri))
    allocate(f%cmo(nmoread,f%npri),cpri(f%npri))

    ! normalize the primitive coefficients without the angular part
    allocate(cnorm(maxval(ishlpri)))
    nm = 0
    nn = 0
    do i = 1, ncshel
       do j = jshl0(abs(ishlt(i))), jshl1(abs(ishlt(i)))
          ityp = typtrans(j)

          ! normalize primitive coefficients
          do k = 1, ishlpri(i)
             cnorm(k) = ccontr(nm+k) * gnorm(ityp,exppri(nm+k))
          end do

          ! normalize basis function
          norm = aonorm(ityp,ishlpri(i),exppri(nm+1:nm+ishlpri(i)),cnorm(1:ishlpri(i)))

          ! calculate and assign the normalized primitive coefficients
          do k = 1, ishlpri(i)
             nn = nn + 1
             cpri(nn) = cnorm(k) * norm
          end do
       end do
       nm = nm + ishlpri(i)
    end do
    deallocate(cnorm)

    ! Build the information for the libCINT interface - calculation of
    ! molecular integrals.
    doexit = .false.
    call c_f_pointer(cptr,c)
    ! For now, only for restricted wavefunctions, although the
    ! following code also works for unrestricted.
    if (f%wfntyp == wfn_rhf) then
       ! save the basis set information
       allocate(f%cint)

       ! prepare space for the doubles
       allocate(f%cint%env(cint_ptr_env_start + 4*c%ncel + 2*nshel))
       f%cint%env = 0d0

       ! atom info
       off = cint_ptr_env_start
       f%cint%natm = c%ncel
       allocate(f%cint%atm(6,f%cint%natm))
       f%cint%atm = 0
       do i = 1, c%ncel
          f%cint%atm(1,i) = c%spc(c%atcel(i)%is)%z
          f%cint%atm(2,i) = off
          f%cint%atm(3,i) = 0
          f%cint%atm(4,i) = off + 3
          f%cint%atm(5:6,i) = 0
          f%cint%env(off+1:off+3) = c%atcel(i)%r
          f%cint%env(off+4) = 0d0
          off = off + 4
       end do

       ! charges of the nuclei: those in the file or, if it does not
       ! have them, the atomic numbers
       allocate(f%cint%zeff(c%ncel))
       do i = 1, c%ncel
          f%cint%zeff(i) = c%spc(c%atcel(i)%is)%z
       end do
       if (allocated(znuc)) then
          if (size(znuc,1) == c%ncel) f%cint%zeff = znuc
       end if

       ! cartesian/primitive
       f%cint%lsph = any(ishlt(1:ncshel) < -1)
       if (f%cint%lsph .and. any(ishlt(1:ncshel) > 1)) then
          call ferror('read_fchk','libcint cannot mix cartesian and spherical primitives - skipping',warning)
          deallocate(f%cint)
          goto 99
       end if

       ! shells
       f%cint%nbas = ncshel
       allocate(f%cint%bas(8,ncshel))
       f%cint%bas = 0
       nn = 0
       f%cint%nbast = 0
       do i = 1, ncshel
          f%cint%bas(1,i) = ishlat(i)-1
          f%cint%bas(2,i) = abs(ishlt(i))
          f%cint%bas(3,i) = ishlpri(i)
          f%cint%bas(4,i) = 1
          f%cint%bas(5,i) = 0
          f%cint%bas(6,i) = off
          f%cint%bas(7,i) = off + ishlpri(i)
          do j = 1, ishlpri(i)
             nn = nn + 1
             f%cint%env(off+j) = exppri(nn)
             f%cint%env(off+ishlpri(i)+j) = ccontr(nn) * CINTgto_norm(f%cint%bas(2,i),f%cint%env(off+j))
          end do
          off = off + 2 * ishlpri(i)
       end do

       ! number of basis functions
       f%cint%nbast = 0
       do i = 1, ncshel
          if (f%cint%lsph) then
             f%cint%nbast = f%cint%nbast + CINTcgto_spheric(i-1, f%cint%bas)
          else
             f%cint%nbast = f%cint%nbast + CINTcgto_cart(i-1, f%cint%bas)
          end if
       end do

       ! molecular orbital coefficients
       allocate(f%cint%moc(f%nmoocc,nbassph))
       nc = 0
       do i = 1, ncshel
          do j = jshl0(ishlt(i)), jshl1(ishlt(i))
             nc = nc + 1

             if (ishlt(i) >= 0) then
                ! Cartesian normalization factors to agree with libCINT convention
                ityp = typtrans(j)
                if (ityp == 1) then ! s
                   norm = 1d0
                elseif (ityp >= 2 .and. ityp <= 4) then ! p
                   norm = 1d0
                elseif (ityp >= 5 .and. ityp <= 7) then ! d (xx yy zz)
                   norm = sqrt(5d0) / (2d0 * sqpi)
                elseif (ityp >= 8 .and. ityp <= 10) then ! d (xy xz yz)
                   norm = sqrt(15d0) / (2d0 * sqpi)
                elseif (ityp >= 11 .and. ityp <= 13) then ! f (xxx yyy zzz)
                   norm = sqrt(7d0) / (2d0 * sqpi)
                elseif (ityp >= 14 .and. ityp <= 19) then ! f (xyy xxy xxz xzz yzz yyz)
                   norm = sqrt(35d0) / (2d0 * sqpi)
                elseif (ityp == 20) then ! f (xyz)
                   norm = sqrt(105d0) / (2d0 * sqpi)
                elseif (ityp >= 21 .and. ityp <= 23) then ! g (xxxx yyyy zzzz)
                   norm = sqrt(9d0) / (2d0 * sqpi)
                elseif (ityp >= 24 .and. ityp <= 29) then ! g (xxxy xxxz xyyy yyyz xzzz yzzz)
                   norm = sqrt(63d0) / (2d0 * sqpi)
                elseif (ityp >= 30 .and. ityp <= 32) then ! g (xxyy xxzz yyzz)
                   norm = sqrt(105d0) / (2d0 * sqpi)
                elseif (ityp >= 33 .and. ityp <= 35) then ! g (xxyz xyyz xyzz)
                   norm = sqrt(315d0) / (2d0 * sqpi)
                else
                   errmsg = 'libcint: h primitives not suppported (fixme)'
                   doexit = .true.
                   goto 99
                end if
                f%cint%moc(:,nc+icintcar(j)) = mosph(1:f%nmoocc,nc) * norm
             else
                ! spherical normalization factors to agree with libCINT convetion
                f%cint%moc(:,nc+icintsph(j)) = mosph(1:f%nmoocc,nc)
             end if
          end do
       end do
    end if
99  continue
    deallocate(mosph)
    if (doexit) goto 999

    ! Build the wavefunction coefficients for the primitives
    nn = 0
    nm = 0
    nl = 0
    do i = 1, ncshel
       do j = jshl0(abs(ishlt(i))), jshl1(abs(ishlt(i)))
          ityp = typtrans(j)
          nl = nl + 1
          do k = 1, ishlpri(i)
             nn = nn + 1
             f%icenter(nn) = ishlat(i)
             f%itype(nn) = ityp
             f%e(nn) = exppri(nm+k)
             f%cmo(:,nn) = cpri(nn) * mocoef(:,nl)
          end do
       end do
       nm = nm + ishlpri(i)
    end do

    ! clean up
    deallocate(ishlt,ishlpri,ishlat)
    deallocate(exppri,ccontr)
    deallocate(mocoef)

    ! prune repeated primitives
    call prune_primitives(f)

    ! calculate the range of each primitive (in distance^2)
    call complete_struct(f,cptr)

    errmsg = ""
    return
999 continue
    if (luwfn > 0) call fclose(luwfn)

  end subroutine read_fchk

  !> Read the wavefunction into f from a molden file (file). If
  !> readvirtual, do not skip the virtual orbitals. molden_type: type
  !> of molden file (orca, psi4).  Uses the environment env for
  !> calculating the range of each primitive. See the manual for the
  !> list of molden-generating programs that have been tested.
  module subroutine read_molden(f,cptr,file,molden_type,readvirtual,errmsg,ti)
    use tools_io, only: fopen_read, getline_raw, lower, ferror, warning, lgetword, &
       isinteger, isreal, fclose
    use param, only: mlen
    class(molwfn), intent(inout) :: f !< Output field
    type(c_ptr), intent(in) :: cptr
    character*(*), intent(in) :: file !< Input file
    integer, intent(in) :: molden_type !< Type of molden file
    logical, intent(in) :: readvirtual !< Read the virtual orbitals
    character(len=:), allocatable, intent(out) :: errmsg
    type(thread_info), intent(in), optional :: ti

    character(len=:), allocatable :: line, keyword, word, word1
    character(len=mlen) :: mword
    logical :: kw5d, kw7f, kw5d10f
    logical :: is5d, is7f, is9g, isalpha, ok, issto, isgto, isocc, isorca, ispsi4, isxtb, ispyscf, had1
    integer :: luwfn, ityp
    integer :: i, j, k, ni, nj, nc, ns, nm, nn, nl, ncar, nsph
    integer :: nat, nelec, nalpha, nalphamo, nbetamo, ncshel, nshel, nbascar, nbassph
    integer :: idum, lp, lp2, lnmoa, lnmob, lnmo, lnmoav, lnmobv, ix, iy, iz, ir, nmf
    real*8 :: rdum, norm, enel
    integer, allocatable :: ishlt(:), ishlpri(:), ishlat(:)
    real*8, allocatable :: exppri(:), ccontr(:), motemp(:), cpri(:), mocoef(:,:), cnorm(:)

    ! Guide to the variables in this routine:
    !   issto and isgto = whether the wavefunction is given in GTOs or STOs.
    !                     Both can not be true at the same time.
    !
    !   ncshel = number of contraction shells
    !     -> ishlt(icshel) = angular momentum for this shell (s=0,p=1,d=2,dsph=-2,etc.)
    !     -> ishlpri(icshel) = number of primitives in this shell
    !     -> ishlat(icshel) = atom index where this shell is based
    !
    !   nshel = number of primitives (not counting the angular parts)
    !     -> exppri(ishel) = primitive exponent
    !     -> ccontr(ishel) = contraction coefficient for this primitive
    !
    !   m%npri = number of primitives (including angular parts)
    !
    !   nbassph = number of basis functions (spherical)
    !
    !   nbascar = number of basis functions (Cartesian)
    !
    !   lnmo = number of molecular orbitals, regardless of occupation
    !   m%nmo = number of occupied molecular orbitals
    !     -> m%occ(imo) = occupation of the molecular orbitals
    !
    !   m%nelec = number of electrons
    !   nalpha = number of alpha electrons
    !   m%wfntyp = type of wavefunction (0 = closed, 1 = open)
    !   m%charge = charge
    !   m%mult = multiplicity
    !
    ! For STOs, ncshel = nshel = m%npri = number of basis functions.
    ! The ishlt has a special meaning - the exponents for x, y, z, and r
    ! are packed with a 100 stride factor.

    ! translation between primitive ordering molden -> critic2
    !           1   2 3 4    5  6  7  8  9 10    11  12  13  14  15  16  17  18  19  20
    ! molden:   s   x y z   xx yy zz xy xz yz   xxx yyy zzz xyy xxy xxz xzz yzz yyz xyz
    ! critic2:  s   x y z   xx yy zz xy xz yz   xxx yyy zzz xxy xxz yyz xyy xzz yzz xyz
    !
    !             21   22   23   24   25   26   27   28   29   30   31   32   33   34   35
    ! molden:   xxxx yyyy zzzz xxxy xxxz xyyy yyyz xzzz yzzz xxyy xxzz yyzz xxyz xyyz xyzz
    ! critic2:  xxxx yyyy zzzz xxxy xxxz xyyy yyyz xzzz yzzz xxyy xxzz yyzz xxyz xyyz xyzz
    !
    ! h primitives and higher not supported in molden format.
    !
    !     typtrans(molden) = critic2
    integer, parameter :: typtrans(35) = (/&
       !1   2  3  4    5  6  7  8  9  10    11  12  13  14  15  16  17  18  19  20
       1,   2, 3, 4,   5, 6, 7, 8, 9, 10,   11, 12, 13, 17, 14, 15, 18, 19, 16, 20,&
       !21 22  23  24  25  26  27  28  29  30  31  32  33  34  35
       21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35&
       /)

    errmsg = "Error reading file: " // trim(file)
    ! initialize
    f%molden_type = molden_type_unknown
    f%useecp = .false.
    f%issto = .false.
    is5d = .false.
    is7f = .false.
    is9g = .false.
    kw5d = .false.
    kw7f = .false.
    kw5d10f = .false.
    nat = 0
    f%wfntyp = -1
    line = ""
    issto = .false.
    isgto = .false.
    isorca = .false.
    ispsi4 = .false.
    isxtb = .false.
    ispyscf = .false.
    f%nedf = 0
    nmf = 0

    ! open file
    luwfn = fopen_read(file,errstop=.false.,ti=ti)
    if (luwfn < 0) goto 999

    ! parse the molden file, first pass -> read dimensions prior to allocation
    do while(next_keyword())
       if (trim(keyword) == "molden format") then
          nmf = nmf + 1
          if (nmf > 1) then
             call ferror("read_molden","Several wavefunctions in the molden file. Reading the first wfn ONLY.",warning)
             exit
          end if
          ok = getline_raw(luwfn,line,.false.)
          ! psi4 writes no title or program line: [Atoms] (AU) comes next
          ! pyscf writes a "made by pyscf" line
          if (trim(adjustl(lower(line))) == "[atoms] (au)") ispsi4 = .true.
          if (index(lower(line),"made by pyscf") > 0) ispyscf = .true.
       else if (trim(keyword) == "title") then
          ! isorca = the file was written by orca_2mkl
          ! isxtb = empty title, the next keyword follows (xtb)
          ok = getline_raw(luwfn,line,.false.)
          if (index(line,"created by orca_2mkl") > 0) isorca = .true.
          if (index(adjustl(line),"[") == 1) isxtb = .true.
       else if (trim(keyword) == "atoms") then
          ! read the number of atoms
          ok = getline_raw(luwfn,line)
          if (.not.ok) goto 998
          do while(index(lower(line),"[") == 0 .and. len(trim(line)) > 0)
             nat = nat + 1
             ok = getline_raw(luwfn,line,.false.)
             if (.not.ok) exit
          end do
       elseif (trim(keyword) == "gto") then
          ! read the number of shells and primitives
          isgto = .true.
          ncshel = 0
          nshel = 0
          if (nat == 0) then
             errmsg = "gto found but no atoms"
             goto 999
          end if
          do i = 1, nat
             ok = getline_raw(luwfn,line)
             if (.not.ok) goto 998
             ok = getline_raw(luwfn,line)
             if (.not.ok) goto 998
             do while (index(line,".") /= 0)
                read (line,*,err=999,end=999) mword, idum, rdum
                ncshel = ncshel + 1
                nshel = nshel + idum
                do j = 1, idum
                   ok = getline_raw(luwfn,line)
                   if (.not.ok) goto 998
                end do
                ok = getline_raw(luwfn,line,.false.)
                if (.not.ok) exit
             end do
             if (.not.ok) exit
          end do
       elseif (trim(keyword) == "sto") then
          ! read the number of shells and primitives
          issto = .true.
          f%npri = 0
          if (nat == 0) then
             errmsg = "sto found but no atoms"
             goto 999
          end if
          do while (.true.)
             ok = getline_raw(luwfn,line)
             if (.not.ok) goto 998
             if (index(lower(line),"[") > 0) exit
             f%npri = f%npri + 1
          end do
       elseif (trim(keyword) == "mo") then
          ! read the number of MOs, number of electrons, and number of alpha electrons
          had1 = .false.
          nelec = 0
          nalpha = 0
          nalphamo = 0
          nbetamo = 0
          do while(.true.)
             ok = getline_raw(luwfn,line,.false.)
             if (.not.ok) exit
             if (index(lower(line),"[") /= 0 .or. len_trim(line) == 0) exit
             if (index(lower(line),"ene=") /= 0) then
                ! spin
                ok = getline_raw(luwfn,line)
                if (.not.ok) goto 998
                isalpha = (index(lower(line),"alpha") > 0)
                if (isalpha) then
                   nalphamo = nalphamo + 1
                else
                   nbetamo = nbetamo + 1
                end if

                ! occupation
                ok = getline_raw(luwfn,line)
                if (.not.ok) goto 998
                read (line,*,err=999,end=999) mword, rdum
                idum = nint(rdum)
                if (abs(rdum-idum) > 1d-6) then
                   errmsg = "Fractional occupations are not supported yet for molden files."
                   goto 999
                end if
                if (idum == 1 .or. idum == 2) then
                   nelec = nelec + idum
                   if (isalpha) then
                      nalpha = nalpha + 1
                   endif
                   if (idum == 1) had1 = .true.
                elseif (idum == 0) then
                   continue
                else
                   errmsg = "wrong integer occupation"
                   goto 999
                endif
             end if
          end do
          ! decide whether this is rhf, uhf, or rohf
          if (nbetamo > 0) then
             f%wfntyp = wfn_uhf
          elseif (had1) then
             f%wfntyp = wfn_rohf
             errmsg = "ROHF wavefunctions not supported yet for molden files."
             goto 999
          else
             f%wfntyp = wfn_rhf
          end if

       elseif (trim(keyword) == "5d" .or. trim(keyword) == "5d7f") then
          ! is5d/is7f = the last keyword decides; kw* = keywords found
          is5d = .true.
          is7f = .true.
          kw5d = .true.
          ok = getline_raw(luwfn,line,.false.)
       elseif (trim(keyword) == "5d10f") then
          is5d = .true.
          is7f = .false.
          kw5d10f = .true.
          ok = getline_raw(luwfn,line,.false.)
       elseif (trim(keyword) == "7f") then
          is5d = .false.
          is7f = .true.
          kw7f = .true.
          ok = getline_raw(luwfn,line,.false.)
       elseif (trim(keyword) == "9g") then
          is9g = .true.
          ok = getline_raw(luwfn,line,.false.)
       else
          ! must be a keyword I don't know about -> skip
          ok = getline_raw(luwfn,line,.false.)
       end if
       if (.not.ok) exit
    end do

    if (isgto.and.issto) then
       errmsg = "Both [GTO] and [STO] blocks are present"
       goto 999
    else if (.not.isgto.and..not.issto) then
       errmsg = "No [GTO] or [STO] blocks present"
       goto 999
    else if (isgto) then
       f%issto = .false.
    else
       f%issto = .true.
    end if

    ! assign molden type
    if (molden_type /= molden_type_unknown) then
       f%molden_type = molden_type
    elseif (f%issto) then
       f%molden_type = molden_type_adf_sto
    elseif (isorca) then
       f%molden_type = molden_type_orca
    elseif (isxtb) then
       f%molden_type = molden_type_xtb
    elseif (ispyscf) then
       f%molden_type = molden_type_pyscf
    elseif (ispsi4) then
       f%molden_type = molden_type_psi4
    else
       f%molden_type = molden_type_generic
       call ferror("read_molden","Unknown molden dialect, reading as generic molden file. &
          &If it comes from psi4, orca, xtb, or pyscf, use: LOAD file.molden {PSI4|ORCA|XTB|PYSCF}",warning)
    end if

    ! orca always uses spherical; other files read in the orca dialect
    ! follow the keywords
    if (isorca .and. f%molden_type == molden_type_orca) then
       is5d = .true.
       is7f = .true.
       is9g = .true.
    end if

    ! pyscf writes [5d], [7f], and [9g] in separate lines when all
    ! shells are spherical: the keywords add up instead of the last
    ! one deciding
    if (f%molden_type == molden_type_pyscf) then
       is5d = kw5d .or. kw5d10f
       is7f = kw5d .or. kw7f
    end if

    ! type of wavefunction -> number of MOs
    if (f%wfntyp == wfn_uhf) then
       f%nmoocc = nelec
    else
       if (mod(nelec,2) == 1) then
          errmsg = "fixme: odd nelec but closed-shell wavefunction"
          goto 999
       end if
       f%nmoocc = nelec / 2
    end if
    f%nalpha = nalpha

    ! does the file contain virtual orbitals?
    f%virtinfile = (nalphamo + nbetamo > f%nmoocc)

    if (readvirtual) then
       f%nmoall = nalphamo + nbetamo
       f%hasvirtual = (f%nmoall /= f%nmoocc)
       f%nalpha_virt = nalphamo - nalpha
    else
       f%nalpha_virt = 0
       f%nmoall = f%nmoocc
       f%hasvirtual = .false.
    end if

    ! allocate stuff
    allocate(f%occ(f%nmoall))
    f%occ = 0d0
    allocate(f%ene(f%nmoall))
    f%ene = 0d0
    f%hasene = .true.

    ! type of wavefunction -> occupations
    if (f%wfntyp == wfn_uhf) then
       f%occ(1:f%nmoocc) = 1d0
    else
       f%occ(1:f%nmoocc) = 2d0
    end if

    ! second pass
    rewind(luwfn)

    if (isgto) then
       !! GTO wavefunction !!
       allocate(ishlt(ncshel),ishlpri(ncshel),ishlat(ncshel))
       allocate(exppri(nshel),ccontr(nshel))

       ! Basis set specification
       do while (.true.)
          if (.not.getline_raw(luwfn,line)) goto 998
          if (trim(lower(line)) == "[gto]") exit
       end do
       ni = 0
       nj = 0
       do i = 1, nat
          ok = getline_raw(luwfn,line)
          if (.not.ok) goto 998
          ok = getline_raw(luwfn,line)
          if (.not.ok) goto 998
          ! atomic blocks are separated by blank lines
          do while (len_trim(line) > 0)
             ni = ni + 1

             ! header -> l, npri, ???
             lp = 1
             word = lgetword(line,lp)
             ok = ok .and. isinteger(idum,line,lp)
             if (.not.ok) then
                errmsg = "error reading gto block"
                goto 999
             end if
             ! read exponents and coefficients
             do j = 1, idum
                nj = nj + 1
                ok = getline_raw(luwfn,line)
                if (.not.ok) goto 998
                read(line,*,err=999,end=999) exppri(nj), ccontr(nj)
             end do

             ! assign atomic centers, number of primitives, and shell types.
             ishlat(ni) = i
             ishlpri(ni) = idum
             if (lower(trim(word)) == "s") then
                ishlt(ni) = 0
             else if (lower(trim(word)) == "p") then
                ishlt(ni) = 1
             else if (lower(trim(word)) == "sp") then
                errmsg = "SP shells are not supported yet for molden files."
                goto 999
             else if (lower(trim(word)) == "d") then
                if (is5d) then
                   ishlt(ni) = -2
                else
                   ishlt(ni) = 2
                end if
             else if (lower(trim(word)) == "f") then
                if (is7f) then
                   ishlt(ni) = -3
                else
                   ishlt(ni) = 3
                end if
             else if (lower(trim(word)) == "g") then
                if (is9g) then
                   ishlt(ni) = -4
                else
                   ishlt(ni) = 4
                end if
             else
                errmsg = "Shells with angular momentum higher than g are not supported yet for molden files."
                goto 999
             endif
             ok = getline_raw(luwfn,line,.false.)
             if (.not.ok) exit
          end do
       end do

       ! Count the number of primitives and basis functions
       f%npri = 0
       nbascar = 0
       nbassph = 0
       do i = 1, ncshel
          ityp = ishlt(i)
          nbascar = nbascar + nshlt(abs(ityp))
          nbassph = nbassph + nshlt(ityp)
          f%npri = f%npri + nshlt(abs(ityp)) * ishlpri(i)
       enddo
    else
       !! STO wavefunction !!
       allocate(f%itype(f%npri),f%icenter(f%npri))
       allocate(f%e(f%npri),ccontr(f%npri))

       do while (.true.)
          if (.not.getline_raw(luwfn,line)) goto 998
          if (trim(lower(line)) == "[sto]") exit
       end do

       ! Basis set specification
       f%ixmaxsto = 0
       do i = 1, f%npri
          ok = getline_raw(luwfn,line)
          if (.not.ok) goto 998
          read(line,*,err=999,end=999) f%icenter(i), ix, iy, iz, ir, f%e(i), ccontr(i)
          f%itype(i) = ix + 100 * (iy + 100 * (iz + 100 * ir))
          f%ixmaxsto(1) = max(f%ixmaxsto(1),ix)
          f%ixmaxsto(2) = max(f%ixmaxsto(2),iy)
          f%ixmaxsto(3) = max(f%ixmaxsto(3),iz)
          f%ixmaxsto(4) = max(f%ixmaxsto(4),ir)
       end do
       nbassph = f%npri ! for the allocation
    end if

    ! Allocate space to read the the molecular orbital information
    allocate(motemp(nbassph*f%nmoall))
    motemp = 0d0

    ! advance to the MO coefficients
    do while (.true.)
       if (.not.getline_raw(luwfn,line)) goto 998
       if (trim(lower(line)) == "[mo]") exit
    end do

    ! read the MO coefficients
    lnmoa = 0
    lnmob = nalpha
    lnmoav = f%nmoocc
    lnmobv = f%nmoocc + f%nalpha_virt
    enel = 0d0
    main: do while(.true.)
       ok = getline_raw(luwfn,line,.false.)
       if (.not.ok) exit main
       if (index(lower(line),"molden format") /= 0) exit

       ! the orbital energy (comes before the occupation in each MO block)
       lp = index(lower(line),"ene=")
       if (lp > 0) then
          read (line(lp+4:),*,err=999,end=999) enel
       end if

       ! is this an alpha electron?
       if (index(lower(line),"spin=") /= 0 .and. f%wfntyp /= wfn_rhf) then
          lp = 1
          isalpha = (index(lower(line),"alpha") > 0)
       end if

       ! read the orbital if it is occupied or readvirtual is true
       ! assumes that the MO coefficients come right after the "Occup" tag
       if (index(lower(line),"occup=") /= 0) then
          lp = 1
          word1 = lgetword(line,lp)
          ok = isreal(rdum,line,lp)
          if (.not.ok) then
             errmsg = "error reading mo block"
             goto 999
          end if
          idum = nint(rdum)
          isocc = (idum > 0)
          if (isocc .or. readvirtual) then
             if (isalpha.and.isocc) then
                lnmoa = lnmoa + 1
                lnmo = lnmoa
             elseif (isalpha.and..not.isocc) then
                lnmoav = lnmoav + 1
                lnmo = lnmoav
             else if (.not.isalpha.and.isocc) then
                lnmob = lnmob + 1
                lnmo = lnmob
             elseif (.not.isalpha.and..not.isocc) then
                lnmobv = lnmobv + 1
                lnmo = lnmobv
             end if
             f%ene(lnmo) = enel
             enel = 0d0 ! do not carry this energy over to a block without Ene=

             do while (.true.)
                ok = getline_raw(luwfn,line,.false.)
                if (.not.ok) exit main
                lp2 = 1
                ok = isinteger(idum,line,lp2)
                if (.not.ok) exit
                read(line,*,err=999,end=999) idum, rdum
                if (idum < 1 .or. idum > nbassph) then
                   errmsg = "MO coefficient index out of range (spherical/Cartesian shells?)"
                   goto 999
                end if
                motemp((lnmo-1)*nbassph+idum) = rdum
             end do
          end if
       end if
    end do main

    ! we are done with the file
    call fclose(luwfn)
    luwfn = -1

    ! check we read the correct number of MOs
    if (lnmoa /= nalpha) then
       errmsg = 'inconsistent number of MOs (lnmoa) in the second pass'
       goto 999
    end if
    if (lnmob /= f%nmoocc) then
       errmsg = 'inconsistent number of MOs (lnmob) in the second pass'
       goto 999
    end if
    if (lnmoav /= f%nmoocc+f%nalpha_virt) then
       errmsg = 'inconsistent number of MOs (lnmoav) in the second pass'
       goto 999
    end if
    if (lnmobv /= f%nmoall) then
       errmsg = 'inconsistent number of MOs (lnmobv) in the second pass'
       goto 999
    end if

    ! STOs: build the MO coefficients and exit
    if (issto) then
       allocate(f%cmo(f%nmoall,f%npri))

       ! STOs: just copy the molecular orbital coefficients
       do j = 1, f%npri
          do i = 1, f%nmoall
             f%cmo(i,j) = ccontr(j) * motemp((i-1)*f%npri+j)
          end do
       end do
       deallocate(motemp,ccontr)

       ! prune repeated primitives
       call prune_primitives(f)

       ! calculate the range of each primitive (in distance^2)
       call complete_struct(f,cptr)

       errmsg = ""
       return
    end if

    ! If this is an orca molden file, flip the sign of the MO coefficients in these cases:
    ! - abs(m)=3 for the f shells
    ! - abs(m)>=3 for the g shells
    if (f%molden_type == molden_type_orca) then
       ns = 0
       do j = 1, ncshel
          nsph = nshlt(ishlt(j))
          if (ishlt(j) == -3) then
             do i = 1, f%nmoall
                motemp((i-1)*nbassph+ns+6:(i-1)*nbassph+ns+7) = -motemp((i-1)*nbassph+ns+6:(i-1)*nbassph+ns+7)
             end do
          else if (ishlt(j) == -4) then
             do i = 1, f%nmoall
                motemp((i-1)*nbassph+ns+6:(i-1)*nbassph+ns+9) = -motemp((i-1)*nbassph+ns+6:(i-1)*nbassph+ns+9)
             end do
          end if
          ns = ns + nsph
       end do
    end if

    !! From this point onward, only GTO wavefunctions !!
    ! convert spherical basis functions to Cartesian and build the mocoef
    ! deallocate the temporary motemp
    allocate(mocoef(f%nmoall,nbascar))
    nc = 0
    ns = 0
    do j = 1, ncshel
       nsph = nshlt(ishlt(j))
       ncar = nshlt(abs(ishlt(j)))
       if (nsph == ncar) then
          do i = 1, f%nmoall
             mocoef(i,nc+1:nc+ncar) = motemp((i-1)*nbassph+ns+1:(i-1)*nbassph+ns+nsph)
          end do
       elseif (ishlt(j) == -2) then
          do i = 1, f%nmoall
             mocoef(i,nc+1:nc+ncar) = matmul(motemp((i-1)*nbassph+ns+1:(i-1)*nbassph+ns+nsph),dsphcar)
          end do
       elseif (ishlt(j) == -3) then
          do i = 1, f%nmoall
             mocoef(i,nc+1:nc+ncar) = matmul(motemp((i-1)*nbassph+ns+1:(i-1)*nbassph+ns+nsph),fsphcar)
          end do
       elseif (ishlt(j) == -4) then
          do i = 1, f%nmoall
             mocoef(i,nc+1:nc+ncar) = matmul(motemp((i-1)*nbassph+ns+1:(i-1)*nbassph+ns+nsph),gsphcar)
          end do
       else
          errmsg = 'h and higher primitives not supported in molden format'
          goto 999
       endif
       ns = ns + nsph
       nc = nc + ncar
    end do
    deallocate(motemp)

    ! psi4 writes the MO coefficients of Cartesian shells for functions
    ! that all carry the normalization of the x^l component in the shell
    if (f%molden_type == molden_type_psi4) then
       nc = 0
       do j = 1, ncshel
          ncar = nshlt(abs(ishlt(j)))
          if (ishlt(j) >= 2) then
             do k = 1, ncar
                ityp = typtrans(jshl0(ishlt(j))+k-1)
                mocoef(:,nc+k) = mocoef(:,nc+k) * gnorm_orca(ityp,1d0) / gnorm(ityp,1d0)
             end do
          end if
          nc = nc + ncar
       end do
    end if

    ! from this point on, only Cartesians
    ishlt = abs(ishlt)

    ! Allocate molecule arrays for primitive center, type, exponents, etc.
    allocate(f%icenter(f%npri))
    allocate(f%itype(f%npri))
    allocate(f%e(f%npri))
    allocate(f%cmo(f%nmoall,f%npri),cpri(f%npri))

    ! normalize the primitive coefficients without the angular part
    allocate(cnorm(maxval(ishlpri)))
    nm = 0
    nn = 0
    do i = 1, ncshel
       do j = jshl0(ishlt(i)), jshl1(ishlt(i))
          ityp = typtrans(j)

          ! normalize primitive coefficients
          do k = 1, ishlpri(i)
             cnorm(k) = ccontr(nm+k) * gnorm(ityp,exppri(nm+k))

             ! remove the normalization factor from the orca and xtb molden files
             if (f%molden_type == molden_type_orca .or. f%molden_type == molden_type_xtb) then
                cnorm(k) = cnorm(k) / gnorm_orca(ityp,exppri(nm+k))
             end if
          end do

          ! AO normalization factor
          norm = aonorm(ityp,ishlpri(i),exppri(nm+1:nm+ishlpri(i)),cnorm(1:ishlpri(i)))

          ! calculate and assign the normalized primitive coefficients
          do k = 1, ishlpri(i)
             nn = nn + 1
             cpri(nn) = cnorm(k) * norm
          end do
       end do
       nm = nm + ishlpri(i)
    end do
    deallocate(cnorm)

    ! build the wavefunction coefficients for the primitives
    nn = 0
    nm = 0
    nl = 0
    do i = 1, ncshel
       do j = jshl0(ishlt(i)), jshl1(ishlt(i))
          ityp = typtrans(j)
          nl = nl + 1
          do k = 1, ishlpri(i)
             nn = nn + 1
             f%icenter(nn) = ishlat(i)
             f%itype(nn) = ityp
             f%e(nn) = exppri(nm+k)
             f%cmo(:,nn) = cpri(nn) * mocoef(:,nl)
          end do
       end do
       nm = nm + ishlpri(i)
    end do

    ! clean up and exit
    deallocate(ishlt,ishlpri,ishlat)
    deallocate(exppri,ccontr)
    deallocate(mocoef,cpri)

    ! prune repeated primitives
    call prune_primitives(f)

    ! calculate the range of each primitive (in distance^2)
    call complete_struct(f,cptr)

    errmsg = ""
    return
998 continue
    errmsg = "unexpected end of file"
999 continue
    if (luwfn > 0) call fclose(luwfn)

  contains

    function next_keyword()

      integer :: istart, iend
      logical :: next_keyword

      keyword = ""
      next_keyword = .false.

      do while(.true.)
         if (index(lower(line),"[") > 0) exit
         ok = getline_raw(luwfn,line,.false.)
         if (.not.ok) return
      end do
      next_keyword =.true.
      istart = index(lower(line),"[") + 1
      iend = index(lower(line),"]") - 1
      keyword = lower(line(istart:iend))
      return

    end function next_keyword

  end subroutine read_molden

  !> Determine the density and derivatives at a given target point.
  !> xpos is in Cartesian coordiantes and assume that the molecule has
  !> been displaced to the center of a big cube. Same transformation
  !> as in load xyz/wfn/wfx. This routine is thread-safe.
  module subroutine rho2(f,xpos,nder,rho,rhoval,grad,gradval,h,hval,gkin,vir,stress,xmo)
    use iso_c_binding, only: c_f_pointer
    use crystalmod, only: crystal
    class(molwfn), intent(in) :: f !< Input field
    real*8, intent(in) :: xpos(3) !< Position in Cartesian
    integer, intent(in) :: nder  !< Number of derivatives
    real*8, intent(out) :: rho(3) !< Density (total,up,down)
    real*8, intent(out) :: rhoval(3) !< Density (total,up,down), valence only
    real*8, intent(out) :: grad(3,3) !< Gradient (total,up,down)
    real*8, intent(out) :: gradval(3,3) !< Gradient (total,up,down), valence only
    real*8, intent(out) :: h(3,3,3) !< Hessian (total,up,down)
    real*8, intent(out) :: hval(3,3,3) !< Hessian (total,up,down), valence only
    real*8, intent(out) :: gkin(3) !< G(r), kinetic energy density (total,up,down)
    real*8, intent(out) :: vir !< Virial field
    real*8, intent(out) :: stress(3,3) !< Schrodinger stress tensor
    real*8, allocatable, intent(out), optional :: xmo(:) !< Values of the MO

    integer, parameter :: imax(0:2) = (/1,4,10/)

    integer :: i, j
    integer :: imo
    real*8 :: hh(6,3), aocc, rhosum, gradsum(3), gkinsum, hsum(6)
    integer :: nenv
    integer, allocatable :: eid(:)
    real*8, allocatable :: dist(:)
    real*8, allocatable :: phi(:,:)
    real*8 :: rhoc, gradc(3), hhc(6), hhval(6,3)
    type(crystal), pointer :: c

    ! initialize and calculate the environment of the point
    rho = 0d0
    rhoval = 0d0
    grad = 0d0
    gradval = 0d0
    hh = 0d0
    h = 0d0
    hval = 0d0
    gkin = 0d0
    vir = 0d0
    stress = 0d0
    call c_f_pointer(f%cptr,c)
    call atoms_in_range(f,c,xpos,nenv,eid,dist)

    ! calculate the MO values and derivatives at the point
    allocate(phi(1:f%nmoocc,imax(nder)))
    if (f%issto) then
       call calculate_mo_sto(f,xpos,phi,1,1,f%nmoocc,nder,nenv,eid,dist)
    else
       call calculate_mo_gto(f,xpos,phi,rho(1),grad(:,1),hh(:,1),1,1,f%nmoocc,nder,nenv,eid,dist)
    end if

    ! save the MO values
    if (present(xmo)) then
       if (allocated(xmo)) then
          if (size(xmo) /= f%nmoocc) deallocate(xmo)
       end if
       if (.not.allocated(xmo)) allocate(xmo(f%nmoocc))
       xmo(1:f%nmoocc) = phi(1:f%nmoocc,1)
    end if

    ! Calculate the (valence) density, etc.
    do imo = 1, f%nmoocc
       aocc = f%occ(imo)
       rhosum = aocc * phi(imo,1) * phi(imo,1)
       rho(1) = rho(1) + rhosum
       if (f%wfntyp == wfn_uhf) then
          if (imo <= f%nalpha) then
             rho(2) = rho(2) + rhosum
          else
             rho(3) = rho(3) + rhosum
          end if
       elseif (f%wfntyp == wfn_rohf) then
          rho(2) = rho(2) + rhosum
          if (imo <= f%nalpha) &
             rho(3) = rho(3) + rhosum
       end if
       if (nder>0) then
          gradsum = 2 * aocc * phi(imo,1) * phi(imo,2:4)
          gkinsum = aocc * (phi(imo,2)*phi(imo,2) + phi(imo,3)*phi(imo,3) + phi(imo,4)*phi(imo,4))
          grad(:,1) = grad(:,1) + gradsum
          gkin(1) = gkin(1) + gkinsum
          if (f%wfntyp == wfn_uhf) then
             if (imo <= f%nalpha) then
                grad(:,2) = grad(:,2) + gradsum
                gkin(2) = gkin(2) + gkinsum
             else
                grad(:,3) = grad(:,3) + gradsum
                gkin(3) = gkin(3) + gkinsum
             end if
          elseif (f%wfntyp == wfn_rohf) then
             grad(:,2) = grad(:,2) + gradsum
             gkin(2) = gkin(2) + gkinsum
             if (imo <= f%nalpha) then
                grad(:,3) = grad(:,3) + gradsum
                gkin(3) = gkin(3) + gkinsum
             end if
          end if
       endif
       if (nder>1) then
          hsum(1:3) = 2 * aocc * (phi(imo,1)*phi(imo,5:7)+phi(imo,2:4)**2)
          hsum(4) = 2 * aocc * (phi(imo,1)*phi(imo,8)+phi(imo,2)*phi(imo,3))
          hsum(5) = 2 * aocc * (phi(imo,1)*phi(imo,9)+phi(imo,2)*phi(imo,4))
          hsum(6) = 2 * aocc * (phi(imo,1)*phi(imo,10)+phi(imo,3)*phi(imo,4))

          hh(1:3,1) = hh(1:3,1) + hsum(1:3)
          hh(4,1) = hh(4,1) + hsum(4)
          hh(5,1) = hh(5,1) + hsum(5)
          hh(6,1) = hh(6,1) + hsum(6)
          if (f%wfntyp == wfn_uhf) then
             if (imo <= f%nalpha) then
                hh(1:3,2) = hh(1:3,2) + hsum(1:3)
                hh(4,2) = hh(4,2) + hsum(4)
                hh(5,2) = hh(5,2) + hsum(5)
                hh(6,2) = hh(6,2) + hsum(6)
             else
                hh(1:3,3) = hh(1:3,3) + hsum(1:3)
                hh(4,3) = hh(4,3) + hsum(4)
                hh(5,3) = hh(5,3) + hsum(5)
                hh(6,3) = hh(6,3) + hsum(6)
             end if
          elseif (f%wfntyp == wfn_rohf) then
             hh(1:3,2) = hh(1:3,2) + hsum(1:3)
             hh(4,2) = hh(4,2) + hsum(4)
             hh(5,2) = hh(5,2) + hsum(5)
             hh(6,2) = hh(6,2) + hsum(6)
             if (imo <= f%nalpha) then
                hh(1:3,3) = hh(1:3,3) + hsum(1:3)
                hh(4,3) = hh(4,3) + hsum(4)
                hh(5,3) = hh(5,3) + hsum(5)
                hh(6,3) = hh(6,3) + hsum(6)
             end if
          end if
          stress(1,1) = stress(1,1) + aocc * (phi(imo,1) * phi(imo,5)  - phi(imo,2)*phi(imo,2))
          stress(1,2) = stress(1,2) + aocc * (phi(imo,1) * phi(imo,8)  - phi(imo,2)*phi(imo,3))
          stress(1,3) = stress(1,3) + aocc * (phi(imo,1) * phi(imo,9)  - phi(imo,2)*phi(imo,4))
          stress(2,2) = stress(2,2) + aocc * (phi(imo,1) * phi(imo,6)  - phi(imo,3)*phi(imo,3))
          stress(2,3) = stress(2,3) + aocc * (phi(imo,1) * phi(imo,10) - phi(imo,3)*phi(imo,4))
          stress(3,3) = stress(3,3) + aocc * (phi(imo,1) * phi(imo,7)  - phi(imo,4)*phi(imo,4))
       endif
    enddo
    deallocate(phi)

    ! calculate the core contribution
    if (f%nedf > 0) then
       call calculate_edf(f,xpos,rhoc,gradc,hhc,nder,nenv,eid,dist)
    else
       rhoc = 0d0
       gradc = 0d0
       hhc = 0d0
    end if

    if (f%wfntyp /= wfn_uhf .and. f%wfntyp /= wfn_rohf) then
       rhoval(1) = rho(1)
       rhoval(2) = 0.5d0 * rhoval(1)
       rhoval(3) = rhoval(2)
       rho(1) = rho(1) + rhoc
       rho(2) = 0.5d0 * rho(1)
       rho(3) = rho(2)
       if (nder>0) then
          gradval(:,1) = grad(:,1)
          gradval(:,2) = 0.5d0 * gradval(:,1)
          gradval(:,3) = gradval(:,2)
          grad(:,1) = grad(:,1) + gradc
          grad(:,2) = 0.5d0 * grad(:,1)
          grad(:,3) = grad(:,2)
          gkin(2) = gkin(1) / 2d0
          gkin(3) = gkin(2)
       end if
       if (nder>1) then
          hhval(:,1) = hh(:,1)
          hhval(:,2) = 0.5d0 * hhval(:,1)
          hhval(:,3) = hhval(:,2)
          hh(:,1) = hh(:,1) + hhc
          hh(:,2) = 0.5d0 * hh(:,1)
          hh(:,3) = hh(:,2)
       end if
    else
       rhoval = rho
       rho(1) = rho(1) + rhoc
       rho(2:3) = rho(2:3) + 0.5d0 * rhoc
       if (nder > 0) then
          gradval = grad
          grad(:,1) = grad(:,1) + gradc
          grad(:,2) = grad(:,2) + 0.5d0 * gradc
          grad(:,3) = grad(:,3) + 0.5d0 * gradc
       end if
       if (nder>1) then
          hhval = hh
          hh(:,1) = hh(:,1) + hhc
          hh(:,2) = hh(:,2) + 0.5d0 * hhc
          hh(:,3) = hh(:,3) + 0.5d0 * hhc
       end if
    end if

    ! re-order and assign output values
    stress(2,1) = stress(1,2)
    stress(3,1) = stress(1,3)
    stress(3,2) = stress(2,3)
    stress = stress * 0.5d0
    vir = stress(1,1)+stress(2,2)+stress(3,3)
    do j = 1, 3
       gkin(j) = 0.5d0 * gkin(j)
       do i = 1, 3
          h(i,i,j) = hh(i,j)
          hval(i,i,j) = hhval(i,j)
       end do
       h(1,2,j) = hh(4,j)
       h(2,1,j) = h(1,2,j)
       h(1,3,j) = hh(5,j)
       h(3,1,j) = h(1,3,j)
       h(2,3,j) = hh(6,j)
       h(3,2,j) = h(2,3,j)
       hval(1,2,j) = hhval(4,j)
       hval(2,1,j) = hval(1,2,j)
       hval(1,3,j) = hhval(5,j)
       hval(3,1,j) = hval(1,3,j)
       hval(2,3,j) = hhval(6,j)
       hval(3,2,j) = hval(2,3,j)
    end do

  end subroutine rho2

  !> Calculate the molecular electrostatic potential at point xpos (Cartesian).
  module subroutine mep(f,xpos,m,valid)
    use iso_c_binding, only: c_f_pointer
    use crystalmod, only: crystal
    class(molwfn), intent(in) :: f
    real*8, intent(in) :: xpos(3)
    real*8, intent(out) :: m
    logical, intent(out) :: valid
    integer :: i, j, is0
    integer :: nbast, ioff, di, joff, dj
    integer :: shls(4)
    real*8 :: vnuc
    real*8, allocatable :: pmn(:,:), vmn(:,:), buf1e(:,:,:), env(:)
    integer, external :: CINTcgto_cart, CINT1e_rinv_cart
    integer, external :: CINTcgto_spheric, CINT1e_rinv_sph
    type(crystal), pointer :: c

    valid = .false.
    if (.not.allocated(f%cint)) return

    ! allocate space for the integrals, initialize with the 1-dm
    call c_f_pointer(f%cptr,c)
    shls = 0
    nbast = f%cint%nbast
    allocate(vmn(nbast,nbast),pmn(nbast,nbast))
    pmn = 2d0 * matmul(transpose(f%cint%moc),f%cint%moc)
    vmn = 0d0

    ! set the target point
    allocate(env(size(f%cint%env,1)))
    env = f%cint%env
    env(cint_ptr_rinv_orig+1:cint_ptr_rinv_orig+3) = xpos

    ! calculate the electronic contribution
    ioff = 0
    do i = 1, f%cint%nbas
       if (f%cint%lsph) then
          di = CINTcgto_spheric(i-1, f%cint%bas)
       else
          di = CINTcgto_cart(i-1, f%cint%bas)
       end if
       joff = 0
       do j = 1, f%cint%nbas
          if (f%cint%lsph) then
             dj = CINTcgto_spheric(j-1, f%cint%bas)
          else
             dj = CINTcgto_cart(j-1, f%cint%bas)
          end if
          if (j >= i) then
             allocate(buf1e(di,dj,1))
             shls(1) = i-1
             shls(2) = j-1

             if (f%cint%lsph) then
                is0 = CINT1e_rinv_sph(buf1e,shls,f%cint%atm,f%cint%natm,f%cint%bas,f%cint%nbas,env)
             else
                is0 = CINT1e_rinv_cart(buf1e,shls,f%cint%atm,f%cint%natm,f%cint%bas,f%cint%nbas,env)
             end if
             vmn(ioff+1:ioff+di,joff+1:joff+dj) = buf1e(:,:,1)
             vmn(joff+1:joff+dj,ioff+1:ioff+di) = transpose(vmn(ioff+1:ioff+di,joff+1:joff+dj))
             deallocate(buf1e)
          end if
          joff = joff + dj
       end do
       ioff = ioff + di
    end do
    m = sum(pmn * vmn)

    ! calculate the nuclear contribution
    vnuc = 0d0
    do i = 1, c%ncel
       vnuc = vnuc + f%cint%zeff(i) / norm2(xpos - c%atcel(i)%r)
    end do

    ! final result
    m = vnuc - m
    valid = .true.
  end subroutine mep

  !> Calculate the Slater potential at point xpos (Cartesian).
  module subroutine uslater(f,xpos,valid,ux,nheff)
    use tools_math, only: xlnorm
    class(molwfn), intent(in) :: f
    real*8, intent(in) :: xpos(3)
    logical, intent(out) :: valid
    real*8, intent(out) :: ux
    real*8, intent(out), optional :: nheff
    integer :: i, j, is0, nder
    integer :: nbast, ioff, di, joff, dj
    integer :: shls(4)
    real*8, allocatable :: vmn(:,:), buf1e(:,:,:), env(:)
    integer, external :: CINTcgto_cart, CINT1e_rinv_cart
    integer, external :: CINTcgto_spheric, CINT1e_rinv_sph
    real*8, allocatable :: xmo(:), q(:)
    real*8 :: rho(3), rhoval(3), grad(3,3), gradval(3,3), h(3,3,3), hval(3,3,3)
    real*8 :: gkin(3), vir, stress(3,3), rhos, drhos2, laps, dsigs, quads

    valid = .false.
    if (.not.allocated(f%cint)) return

    if (present(nheff)) then
       nder = 2
    else
       nder = 0
    end if

    ! calculate the density and the MO values at the point
    call f%rho2(xpos,nder,rho,rhoval,grad,gradval,h,hval,gkin,vir,stress,xmo)

    ! calculate the q-mu = sum_i psi_i * c_{mu,i}
    nbast = f%cint%nbast
    allocate(q(nbast))
    q = matmul(xmo,f%cint%moc)

    ! allocate space for the vmn integrals
    shls = 0
    allocate(vmn(nbast,nbast))
    vmn = 0d0

    ! set the target point
    allocate(env(size(f%cint%env,1)))
    env = f%cint%env
    env(cint_ptr_rinv_orig+1:cint_ptr_rinv_orig+3) = xpos

    ! calculate the electronic contribution
    ioff = 0
    do i = 1, f%cint%nbas
       if (f%cint%lsph) then
          di = CINTcgto_spheric(i-1, f%cint%bas)
       else
          di = CINTcgto_cart(i-1, f%cint%bas)
       end if
       joff = 0
       do j = 1, f%cint%nbas
          if (f%cint%lsph) then
             dj = CINTcgto_spheric(j-1, f%cint%bas)
          else
             dj = CINTcgto_cart(j-1, f%cint%bas)
          end if
          if (j >= i) then
             allocate(buf1e(di,dj,1))
             shls(1) = i-1
             shls(2) = j-1

             if (f%cint%lsph) then
                is0 = CINT1e_rinv_sph(buf1e,shls,f%cint%atm,f%cint%natm,f%cint%bas,f%cint%nbas,env)
             else
                is0 = CINT1e_rinv_cart(buf1e,shls,f%cint%atm,f%cint%natm,f%cint%bas,f%cint%nbas,env)
             end if
             vmn(ioff+1:ioff+di,joff+1:joff+dj) = buf1e(:,:,1)
             vmn(joff+1:joff+dj,ioff+1:ioff+di) = transpose(vmn(ioff+1:ioff+di,joff+1:joff+dj))
             deallocate(buf1e)
          end if
          joff = joff + dj
       end do
       ioff = ioff + di
    end do

    ! calculate the Slater potential
    ux = -dot_product(matmul(q,vmn),q) / max(rhoval(1),1d-40)

    ! calculate the effective hole normalization
    if (present(nheff)) then
       rhos = 0.5d0 * rhoval(1)
       laps = 0.5d0 * (hval(1,1,1)+hval(2,2,1)+hval(3,3,1))
       drhos2 = 0.5d0 * norm2(gradval(:,1))
       drhos2 = drhos2 * drhos2
       dsigs = gkin(1) - 0.25d0 * drhos2 / max(rhos,1d-40)
       quads = (laps - 2d0 * dsigs) / 6d0
       ux = 2d0 * ux
       call xlnorm(rhos,quads,ux,nheff)
    end if
    valid = .true.
  end subroutine uslater

  !> Calculate the exchange hole at position xpos (Cartesian) and
  !> reference point xref (Cartesian). Return the value in xhole.
  module subroutine xhole(f,xpos,xref,xh,valid)
    class(molwfn), intent(in) :: f
    real*8, intent(in) :: xpos(3)
    real*8, intent(in) :: xref(3)
    real*8, intent(out) :: xh
    logical, intent(out) :: valid

    real*8 :: rho(3), rhoval(3), grad(3,3), gradval(3,3), h(3,3,3), hval(3,3,3)
    real*8 :: gkin(3), vir, stress(3,3), gam1
    real*8, allocatable :: xmor(:), xmop(:)
    integer :: imo

    ! only RHF supported for now
    valid = .false.
    if (f%wfntyp /= wfn_rhf) return

    ! calculate the density and the MO values at the position
    call f%rho2(xpos,0,rho,rhoval,grad,gradval,h,hval,gkin,vir,stress,xmop)

    ! calculate the density and the MO values at the reference point
    call f%rho2(xref,0,rho,rhoval,grad,gradval,h,hval,gkin,vir,stress,xmor)

    ! calculate the 1-DM (assume real orbitals)
    gam1 = 0d0
    do imo = 1, f%nmoocc
       gam1 = gam1 + xmop(imo) * xmor(imo)
    end do
    ! valence density: the 1-DM comes from the orbitals only, and the
    ! core density (EDFs) has none
    xh = - (gam1*gam1) / max(rhoval(2),1d-40)
    valid = .true.

  end subroutine xhole

  !> Calculate a particular MO values at position xpos (Cartesian) and
  !> returns it in phi. fder is the selector for the MO.
  module subroutine calculate_mo(f,xpos,phi,id_mo,idx,errmsg)
    use iso_c_binding, only: c_f_pointer
    use crystalmod, only: crystal
    use tools_io, only: lower, isinteger, string
    use types, only: id_mo_homo, id_mo_lumo, id_mo_ahomo, id_mo_alumo,&
       id_mo_bhomo, id_mo_blumo, id_mo_a, id_mo_b, id_mo_id
    class(molwfn), intent(in) :: f !< Input field
    real*8, intent(in) :: xpos(3) !< Position in Cartesian
    real*8, intent(out) :: phi !< MO value
    integer, intent(in) :: id_mo !< identifier for which MO to calculate
    integer, intent(in) :: idx !< index to go with the identifier
    character(len=:), allocatable, intent(out) :: errmsg

    integer :: imo, idum, nocc
    real*8 :: phi_(1,1), rho, grad(3), hh(6)
    integer :: nenv
    integer, allocatable :: eid(:)
    real*8, allocatable :: dist(:)
    type(crystal), pointer :: c

    errmsg = ""
    imo = 0
    if (id_mo == id_mo_homo) then
       if (f%wfntyp == wfn_rhf) then
          imo = f%nmoocc
       end if
    elseif (id_mo == id_mo_lumo) then
       if (f%wfntyp == wfn_rhf) then
          imo = f%nmoocc + 1
       end if
    elseif (id_mo == id_mo_ahomo) then
       ! the frontier of a spin channel: its last occupied orbital and
       ! the one above it (id_mo_homo/lumo above are rhf-only by design)
       idum = f%get_mo_nspin(wfn_spin_alpha,nocc)
       imo = f%get_mo_index(wfn_spin_alpha,nocc)
    elseif (id_mo == id_mo_alumo) then
       idum = f%get_mo_nspin(wfn_spin_alpha,nocc)
       imo = f%get_mo_index(wfn_spin_alpha,nocc+1)
    elseif (id_mo == id_mo_bhomo) then
       idum = f%get_mo_nspin(wfn_spin_beta,nocc)
       imo = f%get_mo_index(wfn_spin_beta,nocc)
    elseif (id_mo == id_mo_blumo) then
       idum = f%get_mo_nspin(wfn_spin_beta,nocc)
       imo = f%get_mo_index(wfn_spin_beta,nocc+1)
    elseif (id_mo == id_mo_a) then
       imo = f%get_mo_index(wfn_spin_alpha,idx)
    elseif (id_mo == id_mo_b) then
       imo = f%get_mo_index(wfn_spin_beta,idx)
    elseif (id_mo == id_mo_id) then
       ! no translation
       imo = idx
    end if
    if (imo < 1 .or. imo > f%nmoall) imo = 0
    if (imo == 0) then
       errmsg = "invalid MO index or index not supported by current wavefunction"
       return
    end if

    call c_f_pointer(f%cptr,c)
    call atoms_in_range(f,c,xpos,nenv,eid,dist)
    if (f%issto) then
       ! STO wavefunction
       call calculate_mo_sto(f,xpos,phi_,imo,imo,imo,0,nenv,eid,dist)
    else
       ! GTO wavefunction
       call calculate_mo_gto(f,xpos,phi_,rho,grad,hh,imo,imo,imo,0,nenv,eid,dist)
    end if
    phi = phi_(1,1)

  end subroutine calculate_mo

  !> Return descriptive information for the MO with packed index imo
  !> (1 to nmoall, in the internal MO ordering documented in the
  !> molwfn type): a frontier-orbital label ("HOMO-1", "LUMO", ...,
  !> relative to the orbital's own spin channel), the spin channel
  !> (0 = paired/none, 1 = alpha, 2 = beta), the occupation, and the
  !> orbital energy in Hartree (0 if hasene is false).
  module subroutine get_mo_info(f,imo,label,spin,occup,ener)
    use tools_io, only: string
    class(molwfn), intent(in) :: f
    integer, intent(in) :: imo
    character(len=:), allocatable, intent(out) :: label
    integer, intent(out), optional :: spin
    real*8, intent(out), optional :: occup
    real*8, intent(out), optional :: ener

    integer :: k, ispin
    logical :: isocc, haslabel

    label = ""
    if (present(spin)) spin = 0
    if (present(occup)) occup = 0d0
    if (present(ener)) ener = 0d0
    if (imo < 1 .or. imo > f%nmoall) return
    if (present(occup) .and. allocated(f%occ)) then
       if (imo <= size(f%occ,1)) occup = f%occ(imo)
    end if
    if (present(ener) .and. f%hasene .and. allocated(f%ene)) then
       if (imo <= size(f%ene,1)) ener = f%ene(imo)
    end if

    ! locate imo relative to the frontier of its spin channel
    ispin = 0
    k = 0
    isocc = (imo <= f%nmoocc)
    haslabel = .true.
    if (f%wfntyp == wfn_rhf) then
       if (isocc) then
          k = f%nmoocc - imo
       else
          k = imo - f%nmoocc - 1
       end if
    elseif (f%wfntyp == wfn_uhf) then
       if (imo <= f%nalpha) then
          ispin = 1
          k = f%nalpha - imo
       elseif (isocc) then
          ispin = 2
          k = f%nmoocc - imo
       elseif (imo <= f%nmoocc + f%nalpha_virt) then
          ispin = 1
          k = imo - f%nmoocc - 1
       else
          ispin = 2
          k = imo - (f%nmoocc + f%nalpha_virt) - 1
       end if
    elseif (f%wfntyp == wfn_rohf) then
       ! 1..nalpha doubly occupied, nalpha+1..nmoocc singly occupied
       ! (alpha), then the virtuals
       if (isocc) then
          if (imo > f%nalpha) ispin = 1
          k = f%nmoocc - imo
       else
          k = imo - f%nmoocc - 1
       end if
    else
       ! fractional occupations: no frontier labels
       haslabel = .false.
    end if
    if (haslabel) then
       if (isocc) then
          label = "HOMO"
          if (k > 0) label = "HOMO-" // string(k)
       else
          label = "LUMO"
          if (k > 0) label = "LUMO+" // string(k)
       end if
    end if
    if (present(spin)) spin = ispin

  end subroutine get_mo_info

  !> Number of molecular orbitals in a spin channel of wavefunction f:
  !> ispin = 1 for alpha, 2 for beta, and 0 for the whole packed list
  !> (which is also what the channels collapse to when the wavefunction
  !> is not unrestricted, since then the two channels share the same
  !> spatial orbitals). nocc returns how many of them are occupied, the
  !> position of the HOMO/LUMO gap in that channel.
  module function get_mo_nspin(f,ispin,nocc) result(n)
    class(molwfn), intent(in) :: f
    integer, intent(in) :: ispin
    integer, intent(out), optional :: nocc
    integer :: n

    integer :: nocc_

    if (f%wfntyp == wfn_uhf .and. ispin == wfn_spin_alpha) then
       n = f%nalpha + f%nalpha_virt
       nocc_ = f%nalpha
    elseif (f%wfntyp == wfn_uhf .and. ispin == wfn_spin_beta) then
       n = f%nmoall - f%nalpha - f%nalpha_virt
       nocc_ = f%nmoocc - f%nalpha
    elseif (f%wfntyp == wfn_rohf .and. ispin == wfn_spin_beta) then
       ! the beta channel occupies only the doubly occupied block
       n = f%nmoall
       nocc_ = f%nalpha
    elseif (ispin /= wfn_spin_all .and. f%wfntyp /= wfn_rhf .and. f%wfntyp /= wfn_rohf) then
       ! no spin channels to speak of (fractional occupations): keep the
       ! pair coherent, get_mo_index has no orbital to return either
       n = 0
       nocc_ = 0
    else
       n = f%nmoall
       nocc_ = f%nmoocc
    end if
    if (present(nocc)) nocc = nocc_

  end function get_mo_nspin

  !> Packed index of the idx-th molecular orbital of a spin channel of
  !> wavefunction f (ispin as in get_mo_nspin). Returns 0 if there is no
  !> such orbital. This is the mapping behind the a<n> and b<n> field
  !> modifiers, and the inverse of the ispinidx output of get_mo_info.
  pure module function get_mo_index(f,ispin,idx) result(imo)
    class(molwfn), intent(in) :: f
    integer, intent(in) :: ispin
    integer, intent(in) :: idx
    integer :: imo

    imo = 0
    if (ispin == wfn_spin_all) then
       ! the whole packed list, no translation
       imo = idx
    elseif (f%wfntyp == wfn_rhf .or. f%wfntyp == wfn_rohf) then
       ! both channels are the same set of spatial orbitals
       imo = idx
    elseif (f%wfntyp == wfn_uhf) then
       if (ispin == wfn_spin_alpha) then
          ! the upper bound matters: without it an out-of-range alpha
          ! index lands in the beta virtual block and passes the check
          ! below, silently naming the wrong orbital
          if (idx <= f%nalpha) then
             imo = idx
          elseif (idx <= f%nalpha + f%nalpha_virt) then
             imo = f%nmoocc + (idx - f%nalpha)
          end if
       elseif (ispin == wfn_spin_beta) then
          if (idx <= f%nmoocc - f%nalpha) then
             imo = f%nalpha + idx
          elseif (idx <= f%nmoall - f%nalpha - f%nalpha_virt) then
             imo = f%nalpha_virt + f%nalpha + idx
          end if
       end if
    end if
    if (imo < 1 .or. imo > f%nmoall) imo = 0

  end function get_mo_index

  !> Number of spin channels of wavefunction f that are worth presenting
  !> separately: two for an unrestricted wavefunction, whose alpha and
  !> beta orbitals are distinct sets, and one otherwise -- the channels
  !> of every other type are the same spatial orbitals differing only in
  !> occupation, so splitting them would list each orbital twice.
  pure module function get_mo_nchannels(f) result(n)
    class(molwfn), intent(in) :: f
    integer :: n

    if (f%wfntyp == wfn_uhf) then
       n = 2
    else
       n = 1
    end if

  end function get_mo_nchannels

  !> How the molecular orbital with packed index imo is written: the
  !> number within its spin channel prefixed by a or b when the
  !> wavefunction has two channels (the spelling the a<n> and b<n> field
  !> modifiers take), the packed index itself otherwise.
  module function get_mo_name(f,imo) result(str)
    use tools_io, only: string
    class(molwfn), intent(in) :: f
    integer, intent(in) :: imo
    character(len=:), allocatable :: str

    integer :: ispin, k, n, nocc

    str = string(imo)
    if (f%get_mo_nchannels() < 2) return

    ! find the channel imo belongs to and its number within it
    do ispin = wfn_spin_alpha, wfn_spin_beta
       n = f%get_mo_nspin(ispin,nocc)
       do k = 1, n
          if (f%get_mo_index(ispin,k) /= imo) cycle
          if (ispin == wfn_spin_alpha) then
             str = "a" // string(k)
          else
             str = "b" // string(k)
          end if
          return
       end do
    end do

  end function get_mo_name

  !xx! private procedures

  !> The atoms whose basis functions reach the point xpos (Cartesian),
  !> those within their cutoff (f%spcutoff): their number (nenv),
  !> their ids in the complete list (eid) and their distances to the
  !> point (dist). In a molecule this is a loop over all the atoms,
  !> which costs much less than the search in blocks and than the
  !> evaluation of the orbitals that follows.
  subroutine atoms_in_range(f,c,xpos,nenv,eid,dist)
    use crystalmod, only: crystal
    use param, only: icrd_cart
    class(molwfn), intent(in) :: f !< Input field
    type(crystal), intent(inout) :: c !< The structure of the field
    real*8, intent(in) :: xpos(3) !< Position in Cartesian
    integer, intent(out) :: nenv !< number of atoms in the environment
    integer, allocatable, intent(out) :: eid(:) !< ids for the atoms in the environment
    real*8, allocatable, intent(out) :: dist(:) !< distances for the atoms in the environment

    integer :: i
    real*8 :: d

    if (.not.c%ismolecule) then
       call c%list_near_atoms(xpos,icrd_cart,.false.,nenv,eid,dist,up2dcidx=f%spcutoff)
       return
    end if

    allocate(eid(c%ncel),dist(c%ncel))
    nenv = 0
    do i = 1, c%ncel
       d = norm2(xpos - c%atcel(i)%r)
       if (d <= f%spcutoff(i)) then
          nenv = nenv + 1
          eid(nenv) = i
          dist(nenv) = d
       end if
    end do

  end subroutine atoms_in_range

  !> Calculate the MO values at position xpos (Cartesian). STO version.
  subroutine calculate_mo_sto(f,xpos,phi,philb,imo0,imo1,nder,nenv,eid,dist)
    use iso_c_binding, only: c_f_pointer
    use crystalmod, only: crystal
    type(molwfn), intent(in) :: f !< Input field
    real*8, intent(in) :: xpos(3) !< Position in Cartesian
    real*8, intent(inout) :: phi(:,:) !< array for the final values
    integer, intent(in) :: philb !< lower bound for phi
    integer, intent(in) :: imo0 !< first MO
    integer, intent(in) :: imo1 !< last MO
    integer, intent(in) :: nder !< number of derivatives
    integer, intent(in) :: nenv !< number of atoms in the environment
    integer, intent(in) :: eid(:) !< ids for the atoms in the environment
    real*8, intent(in) :: dist(:) !< distances for the atoms in the environment

    integer :: i, j, k
    real*8 :: dx(4,-2:maxval(f%ixmaxsto))
    real*8 :: xx(4), al, ex, exc, xratio(3)
    integer :: ipri, imo, phimo, ityp, ixx(4), iat
    real*8 :: fprod(-2:0,-2:0,-2:0), f0r, f1r, f2r
    type(crystal), pointer :: c

    real*8, parameter :: stoeps = 1d-40

    ! run over atoms, then over primitives
    phi = 0d0
    call c_f_pointer(f%cptr,c)
    do i = 1, nenv
       iat = eid(i)
       xx(1:3) = xpos - c%atcel(iat)%r
       xx(4) = dist(i)
       ! calculate distances and their powers
       dx = 1d0
       dx(:,-2:-1) = 0d0
       dx(:,1) = xx
       ! positive powers
       do k = 1, 4
          do j = 2, f%ixmaxsto(k)
             dx(k,j) = dx(k,j-1) * xx(k)
          end do
       end do

       do j = f%iprilo(iat), f%iprihi(iat)
          ipri = f%icord(j)
          if (dist(i) > f%dran(ipri)) cycle
          do imo = imo0, imo1
             phimo = imo - philb + 1

             ! unpack the exponents
             ityp = f%itype(ipri)
             ixx(1) = modulo(ityp,100)
             ityp = ityp / 100
             ixx(2) = modulo(ityp,100)
             ityp = ityp / 100
             ixx(3) = modulo(ityp,100)
             ixx(4) = ityp / 100

             ! calculate the exponentials
             al = f%e(ipri)
             ex = exp(-al * dist(i))
             exc = f%cmo(imo,ipri) * ex

             ! MO value
             fprod = 0d0
             f0r = exc * dx(4,ixx(4))
             fprod(0,0,0) = dx(1,ixx(1)) * dx(2,ixx(2)) * dx(3,ixx(3))
             phi(phimo,1) = phi(phimo,1) + fprod(0,0,0) * f0r
             if (nder < 1) cycle
             fprod(-1,0,0) = dx(1,ixx(1)-1) * dx(2,ixx(2)) * dx(3,ixx(3))
             fprod(0,-1,0) = dx(1,ixx(1)) * dx(2,ixx(2)-1) * dx(3,ixx(3))
             fprod(0,0,-1) = dx(1,ixx(1)) * dx(2,ixx(2)) * dx(3,ixx(3)-1)
             f1r = (-al * dx(4,ixx(4)) + ixx(4) * dx(4,ixx(4)-1)) * exc

             xratio(:) = dx(1:3,1) / max(dx(4,1),stoeps)
             phi(phimo,2) = phi(phimo,2) + ixx(1) * fprod(-1,0,0) * f0r + xratio(1) * fprod(0,0,0) * f1r
             phi(phimo,3) = phi(phimo,3) + ixx(2) * fprod(0,-1,0) * f0r + xratio(2) * fprod(0,0,0) * f1r
             phi(phimo,4) = phi(phimo,4) + ixx(3) * fprod(0,0,-1) * f0r + xratio(3) * fprod(0,0,0) * f1r

             if (nder < 2) cycle
             f2r = (al * al * dx(4,ixx(4)) - 2d0 * al * ixx(4) * dx(4,ixx(4)-1) &
                + ixx(4) * (ixx(4)-1) * dx(4,ixx(4)-2)) * exc
             fprod(-2,0,0) = dx(1,ixx(1)-2) * dx(2,ixx(2)) * dx(3,ixx(3))
             fprod(0,-2,0) = dx(1,ixx(1)) * dx(2,ixx(2)-2) * dx(3,ixx(3))
             fprod(0,0,-2) = dx(1,ixx(1)) * dx(2,ixx(2)) * dx(3,ixx(3)-2)
             fprod(-1,-1,0) = dx(1,ixx(1)-1) * dx(2,ixx(2)-1) * dx(3,ixx(3))
             fprod(-1,0,-1) = dx(1,ixx(1)-1) * dx(2,ixx(2)) * dx(3,ixx(3)-1)
             fprod(0,-1,-1) = dx(1,ixx(1)) * dx(2,ixx(2)-1) * dx(3,ixx(3)-1)

             ! xx=5, yy=6, zz=7
             phi(phimo,5) = phi(phimo,5) + ixx(1) * (ixx(1)-1) * fprod(-2,0,0) * f0r &
                + 2d0 * ixx(1) * fprod(-1,0,0) * xratio(1) * f1r &
                + (1 - xratio(1)*xratio(1)) * fprod(0,0,0) * f1r / max(dx(4,1),stoeps) &
                + fprod(0,0,0) * xratio(1)*xratio(1) * f2r
             phi(phimo,6) = phi(phimo,6) + ixx(2) * (ixx(2)-1) * fprod(0,-2,0) * f0r &
                + 2d0 * ixx(2) * fprod(0,-1,0) * xratio(2) * f1r &
                + (1 - xratio(2)*xratio(2)) * fprod(0,0,0) * f1r / max(dx(4,1),stoeps) &
                + fprod(0,0,0) * xratio(2)*xratio(2) * f2r
             phi(phimo,7) = phi(phimo,7) + ixx(3) * (ixx(3)-1) * fprod(0,0,-2) * f0r &
                + 2d0 * ixx(3) * fprod(0,0,-1) * xratio(3) * f1r &
                + (1 - xratio(3)*xratio(3)) * fprod(0,0,0) * f1r / max(dx(4,1),stoeps) &
                + fprod(0,0,0) * xratio(3)*xratio(3) * f2r

             ! xy=8, xz=9, yz=10
             phi(phimo,8) = phi(phimo,8) + ixx(1) * ixx(2) * fprod(-1,-1,0) * f0r &
                + ixx(1) * fprod(-1,0,0) * xratio(2) * f1r &
                + ixx(2) * fprod(0,-1,0) * xratio(1) * f1r &
                + fprod(0,0,0) * xratio(1)*xratio(2) * (f2r - f1r / max(dx(4,1),stoeps))
             phi(phimo,9) = phi(phimo,9) + ixx(1) * ixx(3) * fprod(-1,0,-1) * f0r &
                + ixx(1) * fprod(-1,0,0) * xratio(3) * f1r &
                + ixx(3) * fprod(0,0,-1) * xratio(1) * f1r &
                + fprod(0,0,0) * xratio(1)*xratio(3) * (f2r - f1r / max(dx(4,1),stoeps))
             phi(phimo,10) = phi(phimo,10) + ixx(2) * ixx(3) * fprod(0,-1,-1) * f0r &
                + ixx(2) * fprod(0,-1,0) * xratio(3) * f1r &
                + ixx(3) * fprod(0,0,-1) * xratio(2) * f1r &
                + fprod(0,0,0) * xratio(2)*xratio(3) * (f2r - f1r / max(dx(4,1),stoeps))
          enddo ! imo = imo0, imo1
       end do ! j = f%iprilo(iat), f%iprihi(iat)
    end do ! i = 1, nenv

  end subroutine calculate_mo_sto

  !> Calculate the MO values at position xpos (Cartesian). GTO version.
  subroutine calculate_mo_gto(f,xpos,phi,rhoc,gradc,hc,philb,imo0,imo1,nder,nenv,eid,dist)
    use iso_c_binding, only: c_f_pointer
    use crystalmod, only: crystal
    type(molwfn), intent(in) :: f !< Input field
    real*8, intent(in) :: xpos(3) !< Position in Cartesian
    real*8, intent(inout) :: phi(:,:) !< array for the final values
    real*8, intent(out) :: rhoc
    real*8, intent(out) :: gradc(3)
    real*8, intent(out) :: hc(6)
    integer, intent(in) :: philb !< lower bound for phi
    integer, intent(in) :: imo0 !< first MO
    integer, intent(in) :: imo1 !< last MO
    integer, intent(in) :: nder !< number of derivatives
    integer, intent(in) :: nenv !< number of atoms in the environment
    integer, intent(in) :: eid(:) !< ids for the atoms in the environment
    real*8, intent(in) :: dist(:) !< distances for the atoms in the environment

    integer :: l(3)
    integer :: iat, ityp, ipri, imo, ix, phimo
    real*8 :: al, ex, xl(3,0:2,0:5), d2, xx(3)
    real*8 :: chi(10)
    integer :: i, j
    type(crystal), pointer :: c

    integer, parameter :: imax(0:2) = (/1,4,10/)
    integer, parameter :: li(3,56) = reshape((/&
       0,0,0, & ! s
       1,0,0, 0,1,0, 0,0,1, & ! p
       2,0,0, 0,2,0, 0,0,2, 1,1,0, 1,0,1, 0,1,1, & !d
       3,0,0, 0,3,0, 0,0,3, 2,1,0, 2,0,1, 0,2,1, &
       1,2,0, 1,0,2, 0,1,2, 1,1,1,& ! f
       4,0,0, 0,4,0, 0,0,4, 3,1,0, 3,0,1, 1,3,0, 0,3,1, 1,0,3,&
       0,1,3, 2,2,0, 2,0,2, 0,2,2, 2,1,1, 1,2,1, 1,1,2,& ! g
       0,0,5, 0,1,4, 0,2,3, 0,3,2, 0,4,1, 0,5,0, 1,0,4, 1,1,3,&
       1,2,2, 1,3,1, 1,4,0, 2,0,3, 2,1,2, 2,2,1, 2,3,0, 3,0,2,&
       3,1,1, 3,2,0, 4,0,1, 4,1,0, 5,0,0/),shape(li)) ! h

    ! run over atoms, then over primitives
    call c_f_pointer(f%cptr,c)
    rhoc = 0d0
    gradc = 0d0
    hc = 0d0
    phi = 0d0
    do i = 1, nenv
       iat = eid(i)
       d2 = dist(i) * dist(i)
       xx = xpos - c%atcel(iat)%r

       ! calculate the powers of xyz
       do ix = 1, 3
          xl(ix,0,0) = 1d0
          xl(ix,1,0) = 0d0
          xl(ix,2,0) = 0d0
          if (f%lmax(iat) < 1) cycle
          xl(ix,0,1) = xx(ix)
          xl(ix,1,1) = 1d0
          xl(ix,2,1) = 0d0
          if (f%lmax(iat) < 2) cycle
          xl(ix,0,2) = xl(ix,0,1) * xx(ix)
          xl(ix,1,2) = 2d0 * xl(ix,0,1)
          xl(ix,2,2) = 2d0
          if (f%lmax(iat) < 3) cycle
          xl(ix,0,3) = xl(ix,0,2) * xx(ix)
          xl(ix,1,3) = 3d0 * xl(ix,0,2)
          xl(ix,2,3) = 6d0 * xl(ix,0,1)
          if (f%lmax(iat) < 4) cycle
          xl(ix,0,4) = xl(ix,0,3) * xx(ix)
          xl(ix,1,4) = 4d0 * xl(ix,0,3)
          xl(ix,2,4) = 12d0 * xl(ix,0,2)
          if (f%lmax(iat) < 5) cycle
          xl(ix,0,5) = xl(ix,0,4) * xx(ix)
          xl(ix,1,5) = 5d0 * xl(ix,0,4)
          xl(ix,2,5) = 20d0 * xl(ix,0,3)
       end do ! ix = 1, 3

       ! valence contribution
       do j = f%iprilo(iat), f%iprihi(iat)
          ipri = f%icord(j)
          if (dist(i) > f%dran(ipri)) cycle

          ityp = f%itype(ipri)
          al = f%e(ipri)
          ex = exp(-al * d2)
          l = li(1:3,ityp)

          ! calculate the primitive contribution and its derivatives
          chi(1) = xl(1,0,l(1))*xl(2,0,l(2))*xl(3,0,l(3))*ex
          if (nder > 0) then
             chi(2) = (xl(1,1,l(1))-2*al*xx(1)**(l(1)+1)) * xl(2,0,l(2))*xl(3,0,l(3))*ex
             chi(3) = (xl(2,1,l(2))-2*al*xx(2)**(l(2)+1)) * xl(1,0,l(1))*xl(3,0,l(3))*ex
             chi(4) = (xl(3,1,l(3))-2*al*xx(3)**(l(3)+1)) * xl(1,0,l(1))*xl(2,0,l(2))*ex
             if (nder > 1) then
                chi(5) = (xl(1,2,l(1))-2*al*(2*l(1)+1)*xl(1,0,l(1)) + 4*al*al*xx(1)**(l(1)+2)) * xl(2,0,l(2))*xl(3,0,l(3))*ex
                chi(6) = (xl(2,2,l(2))-2*al*(2*l(2)+1)*xl(2,0,l(2)) + 4*al*al*xx(2)**(l(2)+2)) * xl(3,0,l(3))*xl(1,0,l(1))*ex
                chi(7) = (xl(3,2,l(3))-2*al*(2*l(3)+1)*xl(3,0,l(3)) + 4*al*al*xx(3)**(l(3)+2)) * xl(1,0,l(1))*xl(2,0,l(2))*ex
                chi(8) = (xl(1,1,l(1))-2*al*xx(1)**(l(1)+1)) * (xl(2,1,l(2))-2*al*xx(2)**(l(2)+1)) * xl(3,0,l(3))*ex
                chi(9) = (xl(1,1,l(1))-2*al*xx(1)**(l(1)+1)) * (xl(3,1,l(3))-2*al*xx(3)**(l(3)+1)) * xl(2,0,l(2))*ex
                chi(10)= (xl(3,1,l(3))-2*al*xx(3)**(l(3)+1)) * (xl(2,1,l(2))-2*al*xx(2)**(l(2)+1)) * xl(1,0,l(1))*ex
             endif
          endif

          ! accumulate in the MOs
          do ix = 1, imax(nder)
             do imo = imo0, imo1
                phimo = imo - philb + 1
                phi(phimo,ix) = phi(phimo,ix) + f%cmo(imo,ipri)*chi(ix)
             enddo
          end do ! ix = 1, imax(nder)
       end do ! j = f%iprilo(iat), f%iprihi(iat)

    end do ! i = 1, nenv

  end subroutine calculate_mo_gto

  subroutine calculate_edf(f,xpos,rhoc,gradc,hc,nder,nenv,eid,dist)
    use iso_c_binding, only: c_f_pointer
    use crystalmod, only: crystal
    type(molwfn), intent(in) :: f !< Input field
    real*8, intent(in) :: xpos(3) !< Position in Cartesian
    real*8, intent(out) :: rhoc
    real*8, intent(out) :: gradc(3)
    real*8, intent(out) :: hc(6)
    integer, intent(in) :: nder !< number of derivatives
    integer, intent(in) :: nenv !< number of atoms in the environment
    integer, intent(in) :: eid(:) !< ids for the atoms in the environment
    real*8, intent(in) :: dist(:) !< distances for the atoms in the environment

    integer :: i, j, ipri, ityp, l(3), iat, ix
    real*8 :: al, ex, exc, xl(3,0:2,0:5), d2, xx(3)
    type(crystal), pointer :: c

    integer, parameter :: li(3,56) = reshape((/&
       0,0,0, & ! s
       1,0,0, 0,1,0, 0,0,1, & ! p
       2,0,0, 0,2,0, 0,0,2, 1,1,0, 1,0,1, 0,1,1, & !d
       3,0,0, 0,3,0, 0,0,3, 2,1,0, 2,0,1, 0,2,1, &
       1,2,0, 1,0,2, 0,1,2, 1,1,1,& ! f
       4,0,0, 0,4,0, 0,0,4, 3,1,0, 3,0,1, 1,3,0, 0,3,1, 1,0,3,&
       0,1,3, 2,2,0, 2,0,2, 0,2,2, 2,1,1, 1,2,1, 1,1,2,& ! g
       0,0,5, 0,1,4, 0,2,3, 0,3,2, 0,4,1, 0,5,0, 1,0,4, 1,1,3,&
       1,2,2, 1,3,1, 1,4,0, 2,0,3, 2,1,2, 2,2,1, 2,3,0, 3,0,2,&
       3,1,1, 3,2,0, 4,0,1, 4,1,0, 5,0,0/),shape(li)) ! h

    if (f%nedf == 0) return

    call c_f_pointer(f%cptr,c)
    rhoc = 0d0
    gradc = 0d0
    hc = 0d0

    do i = 1, nenv
       iat = eid(i)
       d2 = dist(i) * dist(i)
       xx = xpos - c%atcel(iat)%r

       ! calculate the powers of xyz
       do ix = 1, 3
          xl(ix,0,0) = 1d0
          xl(ix,1,0) = 0d0
          xl(ix,2,0) = 0d0
          if (f%lmax(iat) < 1) cycle
          xl(ix,0,1) = xx(ix)
          xl(ix,1,1) = 1d0
          xl(ix,2,1) = 0d0
          if (f%lmax(iat) < 2) cycle
          xl(ix,0,2) = xl(ix,0,1) * xx(ix)
          xl(ix,1,2) = 2d0 * xl(ix,0,1)
          xl(ix,2,2) = 2d0
          if (f%lmax(iat) < 3) cycle
          xl(ix,0,3) = xl(ix,0,2) * xx(ix)
          xl(ix,1,3) = 3d0 * xl(ix,0,2)
          xl(ix,2,3) = 6d0 * xl(ix,0,1)
          if (f%lmax(iat) < 4) cycle
          xl(ix,0,4) = xl(ix,0,3) * xx(ix)
          xl(ix,1,4) = 4d0 * xl(ix,0,3)
          xl(ix,2,4) = 12d0 * xl(ix,0,2)
          if (f%lmax(iat) < 5) cycle
          xl(ix,0,5) = xl(ix,0,4) * xx(ix)
          xl(ix,1,5) = 5d0 * xl(ix,0,4)
          xl(ix,2,5) = 20d0 * xl(ix,0,3)
       end do ! ix = 1, 3

       ! core contribution
       do j = f%iprilo_edf(iat), f%iprihi_edf(iat)
          ipri = f%icord_edf(j)
          if (dist(i) > f%dran_edf(ipri)) cycle

          ityp = f%itype_edf(ipri)
          al = f%e_edf(ipri)
          ex = exp(-al * d2)
          exc = f%c_edf(ipri) * ex
          l = li(1:3,ityp)

          rhoc = rhoc + f%c_edf(ipri) * xl(1,0,l(1))*xl(2,0,l(2))*xl(3,0,l(3))*ex
          if (nder < 1) cycle
          gradc(1) = gradc(1) + (xl(1,1,l(1))-2*al*xx(1)**(l(1)+1)) * xl(2,0,l(2))*xl(3,0,l(3))*exc
          gradc(2) = gradc(2) + (xl(2,1,l(2))-2*al*xx(2)**(l(2)+1)) * xl(1,0,l(1))*xl(3,0,l(3))*exc
          gradc(3) = gradc(3) + (xl(3,1,l(3))-2*al*xx(3)**(l(3)+1)) * xl(1,0,l(1))*xl(2,0,l(2))*exc
          if (nder < 2) cycle
          hc(1) = hc(1) + (xl(1,2,l(1))-2*al*(2*l(1)+1)*xl(1,0,l(1)) + 4*al*al*xx(1)**(l(1)+2)) * xl(2,0,l(2))*xl(3,0,l(3))*exc
          hc(2) = hc(2) + (xl(2,2,l(2))-2*al*(2*l(2)+1)*xl(2,0,l(2)) + 4*al*al*xx(2)**(l(2)+2)) * xl(3,0,l(3))*xl(1,0,l(1))*exc
          hc(3) = hc(3) + (xl(3,2,l(3))-2*al*(2*l(3)+1)*xl(3,0,l(3)) + 4*al*al*xx(3)**(l(3)+2)) * xl(1,0,l(1))*xl(2,0,l(2))*exc
          hc(4) = hc(4) + (xl(1,1,l(1))-2*al*xx(1)**(l(1)+1)) * (xl(2,1,l(2))-2*al*xx(2)**(l(2)+1)) * xl(3,0,l(3))*exc
          hc(5) = hc(5) + (xl(1,1,l(1))-2*al*xx(1)**(l(1)+1)) * (xl(3,1,l(3))-2*al*xx(3)**(l(3)+1)) * xl(2,0,l(2))*exc
          hc(6) = hc(6) + (xl(3,1,l(3))-2*al*xx(3)**(l(3)+1)) * (xl(2,1,l(2))-2*al*xx(2)**(l(2)+1)) * xl(1,0,l(1))*exc
       end do ! j = f%iprilo_edf(iat), f%iprihi_edf(iat)
    end do

  end subroutine calculate_edf

  !> Calculate the normalization factor of a primitive of a given type
  !> with exponent a.
  !> [ (4a)^(i+j+k) * (2a/pi)^(3/2) / (2i-1)!! / (2j-1)!! / (2k-1)!! ]^(1/2)
  !> (Note: (2l)! = (2l-1)!! * 2^l * l!.)
  function gnorm(type,a) result(N)
    use tools_io, only: ferror, faterr
    use param, only: pi
    integer, intent(in) :: type
    real*8, intent(in) :: a
    real*8 :: N

    if (type == 1) then
       ! 1
       ! 1
       N = 2**(3d0/4d0) * a**(3d0/4d0) / pi**(3d0/4d0)
    else if (type >= 2 .and. type <= 4) then
       ! 2 3 4
       ! x y z
       N = 2**(7d0/4d0) * a**(5d0/4d0) / pi**(3d0/4d0)
    else if (type >= 5 .and. type <= 7) then
       ! 5  6  7
       ! xx yy zz
       N = 2**(11d0/4d0) * a**(7d0/4d0) / pi**(3d0/4d0) / sqrt(3d0)
    else if (type >= 8 .and. type <= 10) then
       ! 7  8  9
       ! xy xz yz
       N = 2**(11d0/4d0) * a**(7d0/4d0) / pi**(3d0/4d0)
    else if (type >= 11 .and. type <= 13) then
       ! 11  12  13
       ! xxx yyy zzz
       N = 2**(15d0/4d0) * a**(9d0/4d0) / pi**(3d0/4d0) / sqrt(15d0)
    else if (type >= 14 .and. type <= 19) then
       ! 14  15  16  17  18  19
       ! xyy xxy xxz xzz yzz yyz
       N = 2**(15d0/4d0) * a**(9d0/4d0) / pi**(3d0/4d0) / sqrt(3d0)
    else if (type == 20) then
       ! 20
       ! xyz
       N = 2**(15d0/4d0) * a**(9d0/4d0) / pi**(3d0/4d0)
    else if (type >= 21 .and. type <= 23) then
       ! 21   22   23
       ! xxxx yyyy zzzz
       N = 2**(19d0/4d0) * a**(11d0/4d0) / pi**(3d0/4d0) / sqrt(105d0)
    else if (type >= 24 .and. type <= 29) then
       ! 24   25   26   27   28   29
       ! xxxy xxxz xyyy yyyz xzzz yzzz
       N = 2**(19d0/4d0) * a**(11d0/4d0) / pi**(3d0/4d0) / sqrt(15d0)
    else if (type >= 30 .and. type <= 32) then
       ! 30   31   32
       ! xxyy xxzz yyzz
       N = 2**(19d0/4d0) * a**(11d0/4d0) / pi**(3d0/4d0) / sqrt(9d0)
    else if (type >= 33 .and. type <= 35) then
       ! 33   34   35
       ! xxyz xyyz xyzz
       N = 2**(19d0/4d0) * a**(11d0/4d0) / pi**(3d0/4d0) / sqrt(3d0)
    else
       call ferror("gnorm","fixme: primitive type not supported",faterr)
    endif

  endfunction gnorm

  !> Calculate the normalization factor of a primitive of a given
  !> angular momentum l with exponent a, orca convention. This is used
  !> to "de-normalize" the orca primitive coefficients.
  function gnorm_orca(type,a) result(N)
    use tools_io, only: ferror, faterr
    use param, only: pi
    integer, intent(in) :: type
    real*8, intent(in) :: a
    real*8 :: N

    if (type == 1) then
       N = 2**(3d0/4d0) * a**(3d0/4d0) / pi**(3d0/4d0)
    else if (type >= 2 .and. type <= 4) then
       N = 2**(7d0/4d0) * a**(5d0/4d0) / pi**(3d0/4d0)
    else if (type >= 5 .and. type <= 10) then
       N = 2**(11d0/4d0) * a**(7d0/4d0) / pi**(3d0/4d0) / sqrt(3d0)
    else if (type >= 11 .and. type <= 20) then
       N = 2**(15d0/4d0) * a**(9d0/4d0) / pi**(3d0/4d0) / sqrt(15d0)
    else if (type >= 21 .and. type <= 35) then
       N = 2**(19d0/4d0) * a**(11d0/4d0) / pi**(3d0/4d0) / sqrt(105d0)
    else
       call ferror("gnorm","fixme: primitive type not supported",faterr)
    endif

  endfunction gnorm_orca

  !> Calculate the normalization factor of an atomic orbital composed
  !> of n primitives of type type. The exponents are a and the
  !> coefficients are c.
  function aonorm(type,n,a,c)
    use tools_io, only: ferror, faterr
    use param, only: pi
    integer, intent(in) :: type, n
    real*8, intent(in) :: a(n), c(n)
    real*8 :: aonorm

    real*8 :: dfac
    integer :: l
    integer :: i, j

    if (type == 1) then
       ! 1
       ! 1
       dfac = 1d0
       l = 0
    else if (type >= 2 .and. type <= 4) then
       ! 2 3 4
       ! x y z
       dfac = 1d0
       l = 1
    else if (type >= 5 .and. type <= 7) then
       ! 5  6  7
       ! xx yy zz
       dfac = 3d0
       l = 2
    else if (type >= 8 .and. type <= 10) then
       ! 7  8  9
       ! xy xz yz
       dfac = 1d0
       l = 2
    else if (type >= 11 .and. type <= 13) then
       ! 11  12  13
       ! xxx yyy zzz
       dfac = 15d0
       l = 3
    else if (type >= 14 .and. type <= 19) then
       ! 14  15  16  17  18  19
       ! xyy xxy xxz xzz yzz yyz
       dfac = 3d0
       l = 3
    else if (type == 20) then
       ! 20
       ! xyz
       dfac = 1d0
       l = 3
    else if (type >= 21 .and. type <= 23) then
       ! 21   22   23
       ! xxxx yyyy zzzz
       dfac = 105d0
       l = 4
    else if (type >= 24 .and. type <= 29) then
       ! 24   25   26   27   28   29
       ! xxxy xxxz xyyy yyyz xzzz yzzz
       dfac = 15d0
       l = 4
    else if (type >= 30 .and. type <= 32) then
       ! 30   31   32
       ! xxyy xxzz yyzz
       dfac = 9d0
       l = 4
    else if (type >= 33 .and. type <= 35) then
       ! 33   34   35
       ! xxyz xyyz xyzz
       dfac = 3d0
       l = 4
    else
       call ferror("aonorm","fixme: primitive type not supported",faterr)
    endif

    aonorm = 0d0
    do i = 1, n
       do j = 1, n
          aonorm = aonorm + c(i) * c(j) / (a(i)+a(j))**(l+3d0/2d0)
       end do
    end do
    aonorm = aonorm * dfac * pi**(3d0/2d0) / 2**l
    aonorm = 1d0 / sqrt(aonorm)

  endfunction aonorm

  !> Read a list of n integers from a logical unit
  function wfx_read_integers(lu,n,errmsg) result(x)
    use tools_io, only: getline_raw, isinteger, ferror, faterr, equalsub
    integer, intent(in) :: lu, n
    character(len=:), allocatable, intent(out), optional :: errmsg
    integer :: x(n)

    integer :: kk, lp, idum
    character(len=:), allocatable :: line
    logical :: ok

    if (present(errmsg)) &
       errmsg = "Error reading file (wfx)"
    kk = 0
    lp = 1
    ok = getline_raw(lu,line)
    if (.not.ok) return
    do while(.true.)
       if (.not.isinteger(idum,line,lp)) then
          line = adjustl(line(lp:))
          if (equalsub(line,1,1,"<")) exit
          lp = 1
          ok = getline_raw(lu,line)
          line = adjustl(line)
          if (.not.ok .or. equalsub(line,1,1,"<")) exit
       else
          kk = kk + 1
          if (kk > n) then
             if (present(errmsg)) then
                errmsg = "Exceeded size of the array reading integers"
                return
             else
                call ferror("wfx_read_integers","Exceeded size of the array reading integers",faterr)
             end if
          end if
          x(kk) = idum
       endif
    enddo
    if (present(errmsg)) &
       errmsg = ""

  end function wfx_read_integers

  !> Read a list of n reals from a logical unit
  function wfx_read_reals1(lu,n,errmsg) result(x)
    use tools_io, only: getline_raw, isreal, ferror, faterr, equalsub
    integer, intent(in) :: lu, n
    character(len=:), allocatable, intent(out), optional :: errmsg
    real*8 :: x(n)

    integer :: kk, lp
    real*8 :: rdum
    character(len=:), allocatable :: line
    logical :: ok

    if (present(errmsg)) &
       errmsg = "Error reading file (wfx)"
    kk = 0
    lp = 1
    ok = getline_raw(lu,line)
    if (.not.ok) return
    do while(.true.)
       if (.not.isreal(rdum,line,lp)) then
          line = adjustl(line(lp:))
          if (equalsub(line,1,1,"<")) exit
          lp = 1
          ok = getline_raw(lu,line)
          line = adjustl(line)
          if (.not.ok .or. equalsub(line,1,1,"<")) exit
       else
          kk = kk + 1
          if (kk > n) then
             if (present(errmsg)) then
                errmsg = "Exceeded size of the array reading reals"
                return
             else
                call ferror("wfx_read_reals1","Exceeded size of the array reading reals",faterr)
             end if
          end if
          x(kk) = rdum
       endif
    enddo
    if (present(errmsg)) &
       errmsg = ""

  end function wfx_read_reals1

  !> Prune primitives with the same exponent and center. This routine
  !> must be used before the order mapping and range arrays are
  !> calculated (i.e. before complete_struct).
  subroutine prune_primitives(f)
    use tools, only: qcksort
    use types, only: realloc
    type(molwfn), intent(inout) :: f

    integer :: i, j
    integer, allocatable :: iord(:)
    logical, allocatable :: keep(:)

    real*8, parameter :: eps = 1d-12

    ! order by exponent
    allocate(iord(f%npri))
    do i = 1, f%npri
       iord(i) = i
    end do
    call qcksort(f%e,iord,1,f%npri)

    ! prune the list
    allocate(keep(f%npri))
    keep = .true.
    do i = 1, f%npri
       if (.not.keep(iord(i))) cycle
       do j = i+1, f%npri
          if (abs(f%e(iord(j)) - f%e(iord(i))) > eps) cycle
          if ((f%itype(iord(i)) == f%itype(iord(j))) .and. (f%icenter(iord(i)) == f%icenter(iord(j)))) then
             f%cmo(:,iord(i)) = f%cmo(:,iord(i)) + f%cmo(:,iord(j))
             keep(iord(j)) = .false.
          end if
       end do
    end do
    deallocate(iord)

    ! remap all the variables
    j = 0
    do i = 1, f%npri
       if (.not.keep(i)) cycle
       j = j + 1
       if (j /= i) then
          f%cmo(:,j) = f%cmo(:,i)
       end if
    end do
    f%npri = count(keep)
    f%e(1:f%npri) = pack(f%e,keep)
    f%icenter(1:f%npri) = pack(f%icenter,keep)
    f%itype(1:f%npri) = pack(f%itype,keep)
    call realloc(f%e,f%npri)
    call realloc(f%icenter,f%npri)
    call realloc(f%itype,f%npri)
    call realloc(f%cmo,size(f%cmo,1),f%npri)
    deallocate(keep)

  end subroutine prune_primitives

  !> Calculate the distance range of each primitive, global and
  !> per-species cutoffs, maximum L for each atom, primitive ordering
  !> mapping, and registers the environment.  If EDFs are available,
  !> it does the same thing with the core functions. This routine sets
  !> f%spcutoff, f%globalcutoff, f%dran, f%lmax, f%icord, f%iprilo,
  !> f%iprihi, f%dran_edf, f%icord_edf, f%iprilo_edf, f%irpihi_edf.
  subroutine complete_struct(f,cptr)
    use iso_c_binding, only: c_f_pointer
    use crystalmod, only: crystal
    use tools, only: qcksort
    type(molwfn), intent(inout) :: f
    type(c_ptr), intent(in) :: cptr

    type(crystal), pointer :: c
    integer :: i, iat
    integer, parameter :: limax(56) = (/&
       0,1,1,1,2,2,2,1,1,1,3,3,3,2,2,2,2,2,2,1,4,4,4,3,3,3,3,3,&
       3,2,2,2,2,2,2,5,4,3,3,4,5,4,3,2,3,4,3,2,2,3,3,3,3,4,4,5/)

    ! allocate the species cutoffs
    call c_f_pointer(cptr,c)
    if (allocated(f%spcutoff)) deallocate(f%spcutoff)
    allocate(f%spcutoff(c%ncel))
    f%spcutoff = 0d0
    f%globalcutoff = -1d0

    ! find the primitive ranges and the species and global cutoffs
    if (allocated(f%dran)) deallocate(f%dran)
    allocate(f%dran(f%npri))
    if (allocated(f%lmax)) deallocate(f%lmax)
    allocate(f%lmax(c%ncel))
    f%lmax = 0
    do i = 1, f%npri
       f%dran(i) = -log(rprim_thres) / f%e(i)
       if (f%issto) then
          f%spcutoff(f%icenter(i)) = max(f%spcutoff(f%icenter(i)),f%dran(i))
       else
          f%dran(i) = sqrt(f%dran(i))
          f%spcutoff(f%icenter(i)) = max(f%spcutoff(f%icenter(i)),f%dran(i))
          f%lmax(f%icenter(i)) = max(limax(f%itype(i)),f%lmax(f%icenter(i)))
       end if
    end do

    ! Find the ordered list of primitive centers
    if (allocated(f%icord)) deallocate(f%icord)
    allocate(f%icord(f%npri))
    do i = 1, f%npri
       f%icord(i) = i
    end do
    call qcksort(f%icenter,f%icord,1,f%npri)

    ! limits for each atom in the ordered primitive list
    if (allocated(f%iprilo)) deallocate(f%iprilo)
    if (allocated(f%iprihi)) deallocate(f%iprihi)
    allocate(f%iprilo(c%ncel),f%iprihi(c%ncel))
    f%iprilo = 0
    f%iprihi = -1
    do i = 1, f%npri
       iat = f%icenter(f%icord(i))
       if (f%iprilo(iat) == 0) f%iprilo(iat) = i
       f%iprihi(iat) = i
    end do

    ! core arrays
    if (f%nedf > 0) then
       if (allocated(f%dran_edf)) deallocate(f%dran_edf)
       allocate(f%dran_edf(f%nedf))
       do i = 1, f%nedf
          f%dran_edf(i) = sqrt(-log(rprim_thres) / f%e_edf(i))
          f%spcutoff(f%icenter_edf(i)) = max(f%spcutoff(f%icenter_edf(i)),f%dran_edf(i))
       end do

       ! Find the ordered list of primitive centers
       if (allocated(f%icord_edf)) deallocate(f%icord_edf)
       allocate(f%icord_edf(f%nedf))
       do i = 1, f%nedf
          f%icord_edf(i) = i
       end do
       call qcksort(f%icenter_edf,f%icord_edf,1,f%nedf)

       ! limits for each atom in the ordered primitive list
       if (allocated(f%iprilo_edf)) deallocate(f%iprilo_edf)
       if (allocated(f%iprihi_edf)) deallocate(f%iprihi_edf)
       allocate(f%iprilo_edf(c%ncel),f%iprihi_edf(c%ncel))
       f%iprilo_edf = 0
       f%iprihi_edf = -1
       do i = 1, f%nedf
          iat = f%icenter_edf(f%icord_edf(i))
          if (f%iprilo_edf(iat) == 0) f%iprilo_edf(iat) = i
          f%iprihi_edf(iat) = i
       end do
    end if

    ! calculate the global cutoff
    f%globalcutoff = maxval(f%spcutoff(1:c%ncel))

    ! associate the crystal structure
    f%cptr = cptr

  end subroutine complete_struct

end submodule proc
