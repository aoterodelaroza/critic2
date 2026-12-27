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

!> User-defined types and overloaded reallocation procedures.
submodule (types) proc
  implicit none

contains

  !> Clear of values and flags of a scalar value type.
  module subroutine scalar_value_clear(s)
    class(scalar_value), intent(inout) :: s

    s%valid = .false.
    s%satisfied = .false.
    s%f = 0d0
    s%fval = 0d0
    s%gf = 0d0
    s%hf = 0d0
    s%gfmod = 0d0
    s%gfmodval = 0d0
    s%del2f = 0d0
    s%del2fval = 0d0
    s%gkin = 0d0
    s%stress = 0d0
    s%vir = 0d0
    s%hfevec = 0d0
    s%hfeval = 0d0
    s%r = 0
    s%s = 0
    s%spinpol = .false.
    s%fspin = 0d0
    s%fspinval = 0d0
    s%gfmodspin = 0d0
    s%gfmodspinval = 0d0
    s%lapspin = 0d0
    s%lapspinval = 0d0
    s%gkinspin = 0d0
    s%fspc = 0d0
    s%isnuc = .false.
    call s%ev%clear()

  end subroutine scalar_value_clear

  !> Clear of values and flags of a field evaluation avail type.
  pure module subroutine field_evaluation_avail_clear(s)
    class(field_evaluation_avail), intent(inout) :: s

    s%avail = .false.
    s%moini = 0
    s%moend = 0

  end subroutine field_evaluation_avail_clear

  !> Request all basic properties (all except MO, mep, uslater, xhole).
  pure module subroutine field_evaluation_avail_all_basic(s)
    class(field_evaluation_avail), intent(inout) :: s

    s%avail = .true.
    s%avail(fieldeval_category_mo) = .false.
    s%avail(fieldeval_category_mep) = .false.
    s%avail(fieldeval_category_uslater) = .false.
    s%avail(fieldeval_category_xhole) = .false.
    s%moini = 0
    s%moend = 0

  end subroutine field_evaluation_avail_all_basic

  !> Request the field only.
  pure module subroutine field_evaluation_avail_field_only(s)
    class(field_evaluation_avail), intent(inout) :: s

    s%avail = .false.
    s%avail(fieldeval_category_f) = .true.
    s%moini = 0
    s%moend = 0

  end subroutine field_evaluation_avail_field_only

  !> Request the field and its first derivatives.
  pure module subroutine field_evaluation_avail_field_nder1(s)
    class(field_evaluation_avail), intent(inout) :: s

    s%avail = .false.
    s%avail(fieldeval_category_f) = .true.
    s%avail(fieldeval_category_fder1) = .true.
    s%moini = 0
    s%moend = 0

  end subroutine field_evaluation_avail_field_nder1

  !> Request the field and its first and second derivatives.
  pure module subroutine field_evaluation_avail_field_nder2(s)
    class(field_evaluation_avail), intent(inout) :: s

    s%avail = .false.
    s%avail(fieldeval_category_f) = .true.
    s%avail(fieldeval_category_fder1) = .true.
    s%avail(fieldeval_category_fder2) = .true.
    s%moini = 0
    s%moend = 0

  end subroutine field_evaluation_avail_field_nder2

  !> Adapt the size of an allocatable 1D type(vstring) array
  pure module subroutine realloc_vstring(a,nnew)
    type(vstring), intent(inout), allocatable :: a(:)
    integer, intent(in) :: nnew

    type(vstring), allocatable :: temp(:)
    integer :: l1, u1

    if (.not.allocated(a)) then
       allocate(a(1:nnew))
       return
    end if
    l1 = lbound(a,1)
    u1 = ubound(a,1)
    if (u1 == nnew) return
    allocate(temp(l1:nnew))

    temp(l1:min(nnew,u1)) = a(l1:min(nnew,u1))
    call move_alloc(temp,a)

  end subroutine realloc_vstring

  !> Adapt the size of an allocatable 1D type(pointpropable) array
  pure module subroutine realloc_pointpropable(a,nnew)
    type(pointpropable), intent(inout), allocatable :: a(:)
    integer, intent(in) :: nnew

    type(pointpropable), allocatable :: temp(:)
    integer :: l1, u1

    if (.not.allocated(a)) then
       allocate(a(1:nnew))
       return
    end if
    l1 = lbound(a,1)
    u1 = ubound(a,1)
    if (u1 == nnew) return
    allocate(temp(l1:nnew))

    temp(l1:min(nnew,u1)) = a(l1:min(nnew,u1))
    call move_alloc(temp,a)

  end subroutine realloc_pointpropable

  !> Adapt the size of an allocatable 1D type(integrable) array
  pure module subroutine realloc_integrable(a,nnew)
    type(integrable), intent(inout), allocatable :: a(:)
    integer, intent(in) :: nnew

    type(integrable), allocatable :: temp(:)
    integer :: l1, u1

    if (.not.allocated(a)) then
       allocate(a(1:nnew))
       return
    end if
    l1 = lbound(a,1)
    u1 = ubound(a,1)
    if (u1 == nnew) return
    allocate(temp(l1:nnew))

    temp(l1:min(nnew,u1)) = a(l1:min(nnew,u1))
    call move_alloc(temp,a)

  end subroutine realloc_integrable

  !> Adapt the size of an allocatable 1D type(species) array
  pure module subroutine realloc_species(a,nnew)
    type(species), intent(inout), allocatable :: a(:)
    integer, intent(in) :: nnew

    type(species), allocatable :: temp(:)
    integer :: nold, i

    if (.not.allocated(a)) then
       allocate(a(1:nnew))
       return
    end if
    nold = size(a)
    if (nold == nnew) return
    allocate(temp(nnew))

    temp(1:min(nnew,nold)) = a(1:min(nnew,nold))
    call move_alloc(temp,a)
    do i = nold+1,nnew
       a(i)%name = ""
       a(i)%z = 0
    end do

  end subroutine realloc_species

  !> Adapt the size of an allocatable 1D type(atom) array
  pure module subroutine realloc_basicatom(a,nnew)
    type(basicatom), intent(inout), allocatable :: a(:)
    integer, intent(in) :: nnew

    type(basicatom), allocatable :: temp(:)
    integer :: nold

    if (.not.allocated(a)) then
       allocate(a(1:nnew))
       return
    end if
    nold = size(a)
    if (nold == nnew) return
    allocate(temp(nnew))

    temp(1:min(nnew,nold)) = a(1:min(nnew,nold))
    call move_alloc(temp,a)

  end subroutine realloc_basicatom

  !> Adapt the size of an allocatable 1D type(atom) array
  pure module subroutine realloc_siteocc(a,nnew)
    type(siteocc), intent(inout), allocatable :: a(:)
    integer, intent(in) :: nnew

    type(siteocc), allocatable :: temp(:)
    integer :: nold

    if (.not.allocated(a)) then
       allocate(a(1:nnew))
       return
    end if
    nold = size(a)
    if (nold == nnew) return
    allocate(temp(nnew))

    temp(1:min(nnew,nold)) = a(1:min(nnew,nold))
    call move_alloc(temp,a)

  end subroutine realloc_siteocc

  pure module subroutine realloc_neqatom(a,nnew)
    type(neqatom), intent(inout), allocatable :: a(:)
    integer, intent(in) :: nnew

    type(neqatom), allocatable :: temp(:)
    integer :: nold

    if (.not.allocated(a)) then
       allocate(a(1:nnew))
       return
    end if
    nold = size(a)
    if (nold == nnew) return
    allocate(temp(nnew))

    temp(1:min(nnew,nold)) = a(1:min(nnew,nold))
    call move_alloc(temp,a)

  end subroutine realloc_neqatom

  !> Adapt the size of an allocatable 1D type(celatom) array
  pure module subroutine realloc_celatom(a,nnew)
    type(celatom), intent(inout), allocatable :: a(:)
    integer, intent(in) :: nnew

    type(celatom), allocatable :: temp(:)
    integer :: nold

    if (.not.allocated(a)) then
       allocate(a(1:nnew))
       return
    end if
    nold = size(a)
    if (nold == nnew) return
    allocate(temp(nnew))

    temp(1:min(nnew,nold)) = a(1:min(nnew,nold))
    call move_alloc(temp,a)

  end subroutine realloc_celatom

  !> Adapt the size of an allocatable 1D type(celatom) array
  pure module subroutine realloc_anyatom(a,nnew)
    type(anyatom), intent(inout), allocatable :: a(:)
    integer, intent(in) :: nnew

    type(anyatom), allocatable :: temp(:)
    integer :: nold

    if (.not.allocated(a)) then
       allocate(a(1:nnew))
       return
    end if
    nold = size(a)
    if (nold == nnew) return
    allocate(temp(nnew))

    temp(1:min(nnew,nold)) = a(1:min(nnew,nold))
    call move_alloc(temp,a)

  end subroutine realloc_anyatom

  !> Adapt the size of an allocatable 1D type(molsymop) array
  pure module subroutine realloc_molsymop(a,nnew)
    type(molsymop), intent(inout), allocatable :: a(:)
    integer, intent(in) :: nnew

    type(molsymop), allocatable :: temp(:)
    integer :: nold

    if (.not.allocated(a)) then
       allocate(a(1:nnew))
       return
    end if
    nold = size(a)
    if (nold == nnew) return
    allocate(temp(nnew))

    temp(1:min(nnew,nold)) = a(1:min(nnew,nold))
    call move_alloc(temp,a)

  end subroutine realloc_molsymop

  !> Adapt the size of an allocatable 1D type(atom) array
  pure module subroutine realloc_cp(a,nnew)
    type(cp_type), intent(inout), allocatable :: a(:)
    integer, intent(in) :: nnew

    type(cp_type), allocatable :: temp(:)
    integer :: nold

    if (.not.allocated(a)) then
       allocate(a(1:nnew))
       return
    end if
    nold = size(a)
    if (nold == nnew) return
    allocate(temp(nnew))

    temp(1:min(nnew,nold)) = a(1:min(nnew,nold))
    call move_alloc(temp,a)

  end subroutine realloc_cp

  !> Adapt the size of an allocatable 1D type(atom) array
  pure module subroutine realloc_gpathp(a,nnew)
    type(gpathp), intent(inout), allocatable :: a(:)
    integer, intent(in) :: nnew

    type(gpathp), allocatable :: temp(:)
    integer :: nold

    if (.not.allocated(a)) then
       allocate(a(1:nnew))
       return
    end if
    nold = size(a)
    if (nold == nnew) return
    allocate(temp(nnew))

    temp(1:min(nnew,nold)) = a(1:min(nnew,nold))
    call move_alloc(temp,a)

  end subroutine realloc_gpathp

  !> Adapt the size of an allocatable 1D logical array
  pure module subroutine realloc1l(a,nnew)
    logical, intent(inout), allocatable :: a(:) !< Input array, logical, 1D
    integer, intent(in) :: nnew !< new dimension

    logical, allocatable :: temp(:)
    integer :: l1, u1

    if (.not.allocated(a)) then
       allocate(a(1:nnew))
       return
    end if
    l1 = lbound(a,1)
    u1 = ubound(a,1)
    if (u1 == nnew) return
    allocate(temp(l1:nnew))

    temp(l1:min(nnew,u1)) = a(l1:min(nnew,u1))
    call move_alloc(temp,a)

  end subroutine realloc1l

  !> Adapt the size of an allocatable 2D logical array
  pure module subroutine realloc2l(a,n1,n2)
    logical, intent(inout), allocatable :: a(:,:) !< Input array, logical, 2D
    integer, intent(in) :: n1, n2 !< new dimension

    logical, allocatable :: temp(:,:)
    integer :: nold(2)

    if (.not.allocated(a)) then
       allocate(a(1:n1,1:n2))
       return
    end if
    nold(1) = size(a,1)
    nold(2) = size(a,2)
    if (nold(1) == n1 .and. nold(2) == n2) return
    allocate(temp(n1,n2))

    temp = .false.
    temp(1:min(n1,nold(1)),1:min(n2,nold(2))) = a(1:min(n1,nold(1)),1:min(n2,nold(2)))
    call move_alloc(temp,a)

  end subroutine realloc2l

  !> Adapt the size of an allocatable 1D real*8 array
  pure module subroutine realloc1r(a,nnew)
    real*8, intent(inout), allocatable :: a(:) !< Input array, real*8, 1D
    integer, intent(in) :: nnew !< new dimension

    real*8, allocatable :: temp(:)
    integer :: nold

    if (.not.allocated(a)) then
       allocate(a(1:nnew))
       return
    end if
    nold = size(a)
    if (nold == nnew) return
    allocate(temp(nnew))

    temp(1:min(nnew,nold)) = a(1:min(nnew,nold))
    call move_alloc(temp,a)

  end subroutine realloc1r

  !> Adapt the size of an allocatable 2D real*8 array
  pure module subroutine realloc2r(a,n1,n2)
    real*8, intent(inout), allocatable :: a(:,:) !< Input array, real*8, 2D
    integer, intent(in) :: n1, n2 !< new dimension

    real*8, allocatable :: temp(:,:)
    integer :: nold(2)

    if (.not.allocated(a)) then
       allocate(a(1:n1,1:n2))
       return
    end if
    nold(1) = size(a,1)
    nold(2) = size(a,2)
    if (nold(1) == n1 .and. nold(2) == n2) return
    allocate(temp(n1,n2))

    temp = 0d0
    temp(1:min(n1,nold(1)),1:min(n2,nold(2))) = a(1:min(n1,nold(1)),1:min(n2,nold(2)))
    call move_alloc(temp,a)

  end subroutine realloc2r

  !> Adapt the size of an allocatable 3D real*8 array
  pure module subroutine realloc3r(a,n1,n2,n3)
    real*8, intent(inout), allocatable :: a(:,:,:) !< Input array, real*8, 3D
    integer, intent(in) :: n1, n2, n3 !< new dimension

    real*8, allocatable :: temp(:,:,:)
    integer :: nold(3)

    if (.not.allocated(a)) then
       allocate(a(1:n1,1:n2,1:n3))
       return
    end if
    nold(1) = size(a,1)
    nold(2) = size(a,2)
    nold(3) = size(a,3)
    if (nold(1) == n1 .and. nold(2) == n2 .and. nold(3) == n3) return
    allocate(temp(n1,n2,n3))

    temp = 0d0
    temp(1:min(n1,nold(1)),1:min(n2,nold(2)),1:min(n3,nold(3))) = a(1:min(n1,nold(1)),1:min(n2,nold(2)),1:min(n3,nold(3)))
    call move_alloc(temp,a)

  end subroutine realloc3r

  !> Adapt the size of an allocatable 3D real*8 array
  pure module subroutine realloc4r(a,n1,n2,n3,n4)
    real*8, intent(inout), allocatable :: a(:,:,:,:) !< Input array, real*8, 3D
    integer, intent(in) :: n1, n2, n3, n4 !< new dimension

    real*8, allocatable :: temp(:,:,:,:)
    integer :: nold(4)

    if (.not.allocated(a)) then
       allocate(a(1:n1,1:n2,1:n3,1:n4))
       return
    end if
    nold(1) = size(a,1)
    nold(2) = size(a,2)
    nold(3) = size(a,3)
    nold(4) = size(a,4)
    if (nold(1) == n1 .and. nold(2) == n2 .and. nold(3) == n3 .and.&
        nold(4) == n4) return
    allocate(temp(n1,n2,n3,n4))

    temp = 0d0
    temp(1:min(n1,nold(1)),1:min(n2,nold(2)),1:min(n3,nold(3)),1:min(n4,nold(4))) = &
       a(1:min(n1,nold(1)),1:min(n2,nold(2)),1:min(n3,nold(3)),1:min(n4,nold(4)))
    call move_alloc(temp,a)

  end subroutine realloc4r

  !> Adapt the size of an allocatable 3D real*8 array
  pure module subroutine realloc5r(a,n1,n2,n3,n4,n5)
    real*8, intent(inout), allocatable :: a(:,:,:,:,:) !< Input array, real*8, 3D
    integer, intent(in) :: n1, n2, n3, n4, n5 !< new dimension

    real*8, allocatable :: temp(:,:,:,:,:)
    integer :: nold(5)

    if (.not.allocated(a)) then
       allocate(a(1:n1,1:n2,1:n3,1:n4,1:n5))
       return
    end if
    nold(1) = size(a,1)
    nold(2) = size(a,2)
    nold(3) = size(a,3)
    nold(4) = size(a,4)
    nold(5) = size(a,5)
    if (nold(1) == n1 .and. nold(2) == n2 .and. nold(3) == n3 .and.&
        nold(4) == n4 .and. nold(5) == n5) return
    allocate(temp(n1,n2,n3,n4,n5))

    temp = 0d0
    temp(1:min(n1,nold(1)),1:min(n2,nold(2)),1:min(n3,nold(3)),1:min(n4,nold(4)),1:min(n5,nold(5))) = &
       a(1:min(n1,nold(1)),1:min(n2,nold(2)),1:min(n3,nold(3)),1:min(n4,nold(4)),1:min(n5,nold(5)))
    call move_alloc(temp,a)

  end subroutine realloc5r

  !> Adapt the size of an allocatable 1D real*4 array
  pure module subroutine realloc1r4(a,nnew)
    real*4, intent(inout), allocatable :: a(:) !< Input array, real*8, 1D
    integer, intent(in) :: nnew !< new dimension

    real*4, allocatable :: temp(:)
    integer :: nold

    if (.not.allocated(a)) then
       allocate(a(1:nnew))
       return
    end if
    nold = size(a)
    if (nold == nnew) return
    allocate(temp(nnew))

    temp = 0.0
    temp(1:min(nnew,nold)) = a(1:min(nnew,nold))
    call move_alloc(temp,a)

  end subroutine realloc1r4

  !> Adapt the size of an allocatable 2D real*4 array
  pure module subroutine realloc2r4(a,n1,n2)
    real*4, intent(inout), allocatable :: a(:,:) !< Input array, real*8, 2D
    integer, intent(in) :: n1, n2 !< new dimension

    real*4, allocatable :: temp(:,:)
    integer :: nold(2)

    if (.not.allocated(a)) then
       allocate(a(1:n1,1:n2))
       return
    end if
    nold(1) = size(a,1)
    nold(2) = size(a,2)
    if (nold(1) == n1 .and. nold(2) == n2) return
    allocate(temp(n1,n2))

    temp = 0.0
    temp(1:min(n1,nold(1)),1:min(n2,nold(2))) = a(1:min(n1,nold(1)),1:min(n2,nold(2)))
    call move_alloc(temp,a)

  end subroutine realloc2r4

  !> Adapt the size of an allocatable 1D integer array
  pure module subroutine realloc1i(a,nnew)
    integer, intent(inout), allocatable :: a(:) !< Input array, integer, 1D
    integer, intent(in) :: nnew !< New dimension

    integer, allocatable :: temp(:)
    integer :: nold

    if (.not.allocated(a)) then
       allocate(a(1:nnew))
       return
    end if
    nold = size(a)
    if (nold == nnew) return
    allocate(temp(nnew))

    temp(1:min(nnew,nold)) = a(1:min(nnew,nold))
    call move_alloc(temp,a)

  end subroutine realloc1i

  !> Adapt the size of an allocatable 1D real*8 array
  pure module subroutine realloc2i(a,n1,n2)
    integer, intent(inout), allocatable :: a(:,:) !< Input array, integer, 2D
    integer, intent(in) :: n1, n2 !< new dimension

    integer, allocatable :: temp(:,:)
    integer :: nold(2)

    if (.not.allocated(a)) then
       allocate(a(1:n1,1:n2))
       return
    end if
    nold(1) = size(a,1)
    nold(2) = size(a,2)
    if (nold(1) == n1 .and. nold(2) == n2) return
    allocate(temp(n1,n2))

    temp = 0
    temp(1:min(n1,nold(1)),1:min(n2,nold(2))) = a(1:min(n1,nold(1)),1:min(n2,nold(2)))
    call move_alloc(temp,a)

  end subroutine realloc2i

  !> Adapt the size of an allocatable 1D character array
  pure module subroutine realloc1c(a,nnew)
    character*(*), intent(inout), allocatable :: a(:) !< Input array, character, 1D
    integer, intent(in) :: nnew !< New dimension

    character*(len(a)), allocatable :: temp(:)
    integer :: nold

    if (.not.allocated(a)) then
       allocate(a(1:nnew))
       return
    end if
    nold = size(a)
    if (nold == nnew) return
    allocate(temp(nnew))

    temp(1:min(nnew,nold)) = a(1:min(nnew,nold))
    call move_alloc(temp,a)

  end subroutine realloc1c

  !> Adapt the size of an allocatable 1D complex*8 array
  pure module subroutine realloc1cmplx8(a,nnew)
    complex*8, intent(inout), allocatable :: a(:) !< Input array, complex*8, 1D
    integer, intent(in) :: nnew !< new dimension

    complex*8, allocatable :: temp(:)
    integer :: nold

    if (.not.allocated(a)) then
       allocate(a(1:nnew))
       return
    end if
    nold = size(a)
    if (nold == nnew) return
    allocate(temp(nnew))

    temp = cmplx(0,kind=4)
    temp(1:min(nnew,nold)) = a(1:min(nnew,nold))
    call move_alloc(temp,a)

  end subroutine realloc1cmplx8

  !> Adapt the size of an allocatable 2D complex*8 array
  pure module subroutine realloc2cmplx8(a,n1,n2)
    complex*8, intent(inout), allocatable :: a(:,:) !< Input array, complex*8, 2D
    integer, intent(in) :: n1, n2 !< new dimension

    complex*8, allocatable :: temp(:,:)
    integer :: nold(2)

    if (.not.allocated(a)) then
       allocate(a(1:n1,1:n2))
       return
    end if
    nold(1) = size(a,1)
    nold(2) = size(a,2)
    if (nold(1) == n1 .and. nold(2) == n2) return
    allocate(temp(n1,n2))

    temp = cmplx(0,kind=4)
    temp(1:min(n1,nold(1)),1:min(n2,nold(2))) = a(1:min(n1,nold(1)),1:min(n2,nold(2)))
    call move_alloc(temp,a)

  end subroutine realloc2cmplx8

  !> Adapt the size of an allocatable 2D complex*8 array
  pure module subroutine realloc4cmplx8(a,n1,n2,n3,n4)
    complex*8, intent(inout), allocatable :: a(:,:,:,:) !< Input array, complex*8, 2D
    integer, intent(in) :: n1, n2, n3, n4 !< new dimension

    complex*8, allocatable :: temp(:,:,:,:)
    integer :: nold(4), i

    if (.not.allocated(a)) then
       allocate(a(1:n1,1:n2,1:n3,1:n4))
       return
    end if
    do i = 1, 4
       nold(i) = size(a,i)
    end do
    if (nold(1) == n1 .and. nold(2) == n2 .and. nold(3) == n3 .and.&
        nold(4) == n4) return
    allocate(temp(n1,n2,n3,n4))

    temp = cmplx(0,kind=4)
    temp(1:min(n1,nold(1)),1:min(n2,nold(2)),1:min(n3,nold(3)),1:min(n4,nold(4))) = &
       a(1:min(n1,nold(1)),1:min(n2,nold(2)),1:min(n3,nold(3)),1:min(n4,nold(4)))
    call move_alloc(temp,a)

  end subroutine realloc4cmplx8

  !> Adapt the size of an allocatable 5D complex*8 array
  pure module subroutine realloc5cmplx8(a,n1,n2,n3,n4,n5)
    complex*8, intent(inout), allocatable :: a(:,:,:,:,:) !< Input array, complex*8, 3D
    integer, intent(in) :: n1, n2, n3, n4, n5 !< new dimension

    complex*8, allocatable :: temp(:,:,:,:,:)
    integer :: nold(5)

    if (.not.allocated(a)) then
       allocate(a(1:n1,1:n2,1:n3,1:n4,1:n5))
       return
    end if
    nold(1) = size(a,1)
    nold(2) = size(a,2)
    nold(3) = size(a,3)
    nold(4) = size(a,4)
    nold(5) = size(a,5)
    if (nold(1) == n1 .and. nold(2) == n2 .and. nold(3) == n3 .and.&
        nold(4) == n4 .and. nold(5) == n5) return
    allocate(temp(n1,n2,n3,n4,n5))

    temp = cmplx(0,kind=4)
    temp(1:min(n1,nold(1)),1:min(n2,nold(2)),1:min(n3,nold(3)),1:min(n4,nold(4)),1:min(n5,nold(5))) = &
       a(1:min(n1,nold(1)),1:min(n2,nold(2)),1:min(n3,nold(3)),1:min(n4,nold(4)),1:min(n5,nold(5)))
    call move_alloc(temp,a)

  end subroutine realloc5cmplx8

  !> Adapt the size of an allocatable 1D complex*16 array
  pure module subroutine realloc1cmplx16(a,nnew)
    complex*16, intent(inout), allocatable :: a(:) !< Input array, complex*16, 1D
    integer, intent(in) :: nnew !< new dimension

    complex*16, allocatable :: temp(:)
    integer :: nold

    if (.not.allocated(a)) then
       allocate(a(1:nnew))
       return
    end if
    nold = size(a)
    if (nold == nnew) return
    allocate(temp(nnew))

    temp = cmplx(0,kind=8)
    temp(1:min(nnew,nold)) = a(1:min(nnew,nold))
    call move_alloc(temp,a)

  end subroutine realloc1cmplx16

  !> Adapt the size of an allocatable 2D complex*16 array
  pure module subroutine realloc2cmplx16(a,n1,n2)
    complex*16, intent(inout), allocatable :: a(:,:) !< Input array, complex*16, 2D
    integer, intent(in) :: n1, n2 !< new dimension

    complex*16, allocatable :: temp(:,:)
    integer :: nold(2)

    if (.not.allocated(a)) then
       allocate(a(1:n1,1:n2))
       return
    end if
    nold(1) = size(a,1)
    nold(2) = size(a,2)
    if (nold(1) == n1 .and. nold(2) == n2) return
    allocate(temp(n1,n2))

    temp = cmplx(0,kind=8)
    temp(1:min(n1,nold(1)),1:min(n2,nold(2))) = a(1:min(n1,nold(1)),1:min(n2,nold(2)))
    call move_alloc(temp,a)

  end subroutine realloc2cmplx16

  !> Adapt the size of an allocatable 2D complex*16 array
  pure module subroutine realloc4cmplx16(a,n1,n2,n3,n4)
    complex*16, intent(inout), allocatable :: a(:,:,:,:) !< Input array, complex*16, 2D
    integer, intent(in) :: n1, n2, n3, n4 !< new dimension

    complex*16, allocatable :: temp(:,:,:,:)
    integer :: nold(4), i

    if (.not.allocated(a)) then
       allocate(a(1:n1,1:n2,1:n3,1:n4))
       return
    end if
    do i = 1, 4
       nold(i) = size(a,i)
    end do
    if (nold(1) == n1 .and. nold(2) == n2 .and. nold(3) == n3 .and.&
        nold(4) == n4) return
    allocate(temp(n1,n2,n3,n4))

    temp = cmplx(0,kind=8)
    temp(1:min(n1,nold(1)),1:min(n2,nold(2)),1:min(n3,nold(3)),1:min(n4,nold(4))) = &
       a(1:min(n1,nold(1)),1:min(n2,nold(2)),1:min(n3,nold(3)),1:min(n4,nold(4)))
    call move_alloc(temp,a)

  end subroutine realloc4cmplx16

  !> Adapt the size of an allocatable 5D complex*16 array
  pure module subroutine realloc5cmplx16(a,n1,n2,n3,n4,n5)
    complex*16, intent(inout), allocatable :: a(:,:,:,:,:) !< Input array, complex*16, 3D
    integer, intent(in) :: n1, n2, n3, n4, n5 !< new dimension

    complex*16, allocatable :: temp(:,:,:,:,:)
    integer :: nold(5)

    if (.not.allocated(a)) then
       allocate(a(1:n1,1:n2,1:n3,1:n4,1:n5))
       return
    end if
    nold(1) = size(a,1)
    nold(2) = size(a,2)
    nold(3) = size(a,3)
    nold(4) = size(a,4)
    nold(5) = size(a,5)
    if (nold(1) == n1 .and. nold(2) == n2 .and. nold(3) == n3 .and.&
        nold(4) == n4 .and. nold(5) == n5) return
    allocate(temp(n1,n2,n3,n4,n5))

    temp = cmplx(0,kind=8)
    temp(1:min(n1,nold(1)),1:min(n2,nold(2)),1:min(n3,nold(3)),1:min(n4,nold(4)),1:min(n5,nold(5))) = &
       a(1:min(n1,nold(1)),1:min(n2,nold(2)),1:min(n3,nold(3)),1:min(n4,nold(4)),1:min(n5,nold(5)))
    call move_alloc(temp,a)

  end subroutine realloc5cmplx16

  !> Subset and renumber an array of neighbor stars under the atom
  !> index map imap: imap(i) is the new index of atom i, or 0 if it is
  !> dropped. The result, in nsout(1:count(imap>0)), keeps only the
  !> bonds between two kept atoms, with idcon renumbered. If
  !> lshift(3,:) is given, atom i is understood to move by the lattice
  !> vector lshift(:,i) and the bond lattice vectors are corrected
  !> accordingly. With droppbc, bonds whose (corrected) lattice vector
  !> is nonzero are dropped as well (their reciprocal entries carry the
  !> opposite vector, so the filtered stars stay symmetric). With
  !> dropaxis (1-3; any other value is ignored), only the bonds whose
  !> lattice vector is nonzero along that axis are dropped.
  module subroutine nstar_subset(nsin,imap,nsout,lshift,droppbc,dropaxis)
    type(neighstar), intent(in) :: nsin(:)
    integer, intent(in) :: imap(:)
    type(neighstar), allocatable, intent(out) :: nsout(:)
    integer, intent(in), optional :: lshift(:,:)
    logical, intent(in), optional :: droppbc
    integer, intent(in), optional :: dropaxis

    integer :: i, in, k, n, lv(3)
    logical :: dropmask(3)

    ! the axes along which a bond to another cell is dropped
    dropmask = .false.
    if (present(droppbc)) dropmask = droppbc
    if (present(dropaxis)) then
       if (dropaxis >= 1 .and. dropaxis <= 3) dropmask(dropaxis) = .true.
    end if

    allocate(nsout(count(imap(1:size(nsin,1)) > 0)))
    do i = 1, size(nsin,1)
       in = imap(i)
       if (in == 0) cycle

       ! count the surviving bonds of atom i and allocate its new star
       n = 0
       do k = 1, nsin(i)%ncon
          if (imap(nsin(i)%idcon(k)) == 0) cycle
          lv = nsin(i)%lcon(:,k)
          if (present(lshift)) lv = lv + lshift(:,i) - lshift(:,nsin(i)%idcon(k))
          if (any(dropmask .and. lv /= 0)) cycle
          n = n + 1
       end do
       nsout(in)%isaromatic = nsin(i)%isaromatic
       nsout(in)%ncon = n
       allocate(nsout(in)%idcon(n),nsout(in)%lcon(3,n),nsout(in)%ordcon(n),&
          nsout(in)%aromdir(3,n))

       ! fill them, renumbering and correcting for the atom shifts
       n = 0
       do k = 1, nsin(i)%ncon
          if (imap(nsin(i)%idcon(k)) == 0) cycle
          lv = nsin(i)%lcon(:,k)
          if (present(lshift)) lv = lv + lshift(:,i) - lshift(:,nsin(i)%idcon(k))
          if (any(dropmask .and. lv /= 0)) cycle
          n = n + 1
          nsout(in)%idcon(n) = imap(nsin(i)%idcon(k))
          nsout(in)%lcon(:,n) = lv
          nsout(in)%ordcon(n) = nsin(i)%ordcon(k)
          nsout(in)%aromdir(:,n) = nsin(i)%aromdir(:,k)
       end do
    end do

  end subroutine nstar_subset

  !> Index of the entry of neighbor star ns pointing at atom id with
  !> lattice vector lvec, or 0 if there is no such bond.
  pure module function star_find(ns,id,lvec)
    type(neighstar), intent(in) :: ns
    integer, intent(in) :: id, lvec(3)
    integer :: star_find

    integer :: k

    do k = 1, ns%ncon
       if (ns%idcon(k) == id .and. all(ns%lcon(:,k) == lvec)) then
          star_find = k
          return
       end if
    end do
    star_find = 0

  end function star_find

  !> Resize the neighbor star array to nnew entries, keeping the
  !> current contents; new entries start with no bonds.
  pure module subroutine realloc_neighstar(a,nnew)
    type(neighstar), intent(inout), allocatable :: a(:)
    integer, intent(in) :: nnew

    type(neighstar), allocatable :: temp(:)
    integer :: nold

    if (.not.allocated(a)) then
       allocate(a(1:nnew))
       return
    end if
    nold = size(a)
    if (nold == nnew) return
    allocate(temp(nnew))

    temp(1:min(nnew,nold)) = a(1:min(nnew,nold))
    call move_alloc(temp,a)

  end subroutine realloc_neighstar

  !> Add to the far maxima of the grid integration bas (bas%far) a
  !> maximum of the basin field at x (cryst. coords.), with field
  !> value f, that was given to atom id (complete list) at a
  !> distance d (bohr).
  pure module subroutine basindat_note_far(bas,x,f,d,id)
    type(basindat), intent(inout) :: bas
    real*8, intent(in) :: x(3), f, d
    integer, intent(in) :: id

    type(farmax), allocatable :: aux(:)

    if (.not.allocated(bas%far)) then
       allocate(bas%far(10))
    elseif (bas%nfar == size(bas%far,1)) then
       allocate(aux(2*bas%nfar))
       aux(1:bas%nfar) = bas%far
       call move_alloc(aux,bas%far)
    end if
    bas%nfar = bas%nfar + 1
    bas%far(bas%nfar) = farmax(x,f,d,id)

  end subroutine basindat_note_far

end submodule proc
