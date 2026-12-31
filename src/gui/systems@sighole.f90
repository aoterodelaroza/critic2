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

! The sigma-holes of the atoms of a system (sighole_entry) as data of
! the system: the Sigma-Holes window calculates and lists them, and
! the sigma-hole surface objects draw them.
submodule (systems) sighole
  implicit none

  ! the mesh of the surface of an entry has at most about this many
  ! points around each bond axis and in the polar angle
  integer, parameter :: mesh_maxpts = 500

contains

  !> The sigma-holes of atom ix (cell atom) of system isys: the
  !> position in sysc(isys)%sighole of those calculated for the
  !> geometry the system has now, if their field is still there. Zero
  !> if there are none.
  module function sighole_find(isys,ix) result(ie)
    integer, intent(in) :: isys, ix
    integer :: ie

    integer :: i

    ie = 0
    if (.not.ok_system(isys,sys_init)) return
    if (.not.allocated(sysc(isys)%sighole)) return
    do i = 1, size(sysc(isys)%sighole,1)
       if (sysc(isys)%sighole(i)%opts%ix /= ix) cycle
       if (sysc(isys)%sighole(i)%rev /= sysc(isys)%rev_geometry) cycle
       if (.not.allocated(sysc(isys)%sighole(i)%res)) cycle
       if (.not.sysc(isys)%sighole(i)%fref%ok(sys(isys))) cycle
       ie = i
       return
    end do

  end function sighole_find

  !> Make res (taken from the caller, which is left without it) the
  !> sigma-holes of the atom of the options opts (opts%ix) of system
  !> isys, calculated with them for the geometry the system has now,
  !> in place of those the atom had. title says what they are of. The
  !> mesh of the surface is made here, once. The sigma-holes of
  !> another geometry are discarded, and the objects of the system
  !> are drawn again.
  module subroutine sighole_store(isys,res,opts,title)
    use sigmahole, only: sigmahole_mesh
    integer, intent(in) :: isys
    type(sigmahole_results), allocatable, intent(inout) :: res(:)
    type(sigmahole_options), intent(in) :: opts
    character(len=*), intent(in) :: title

    type(sighole_entry), allocatable :: new(:)
    logical, allocatable :: keep(:)
    integer :: i, n

    if (.not.ok_system(isys,sys_init)) return
    if (.not.allocated(res)) return

    ! those of the other atoms for this geometry stay (moved, as the
    ! results have the potential at all the points of the grid)
    n = 0
    if (allocated(sysc(isys)%sighole)) n = size(sysc(isys)%sighole,1)
    allocate(keep(n))
    do i = 1, n
       keep(i) = (sysc(isys)%sighole(i)%opts%ix /= opts%ix .and.&
          sysc(isys)%sighole(i)%rev == sysc(isys)%rev_geometry)
    end do
    allocate(new(count(keep) + 1))
    n = 0
    do i = 1, size(keep,1)
       if (.not.keep(i)) cycle
       n = n + 1
       call entry_move(sysc(isys)%sighole(i),new(n))
    end do

    ! the new ones
    n = n + 1
    call sigmahole_mesh(res,new(n)%xv,new(n)%xn,new(n)%idx,new(n)%val,maxpts=mesh_maxpts)
    call move_alloc(res,new(n)%res)
    new(n)%opts = opts
    call new(n)%fref%set(sys(isys),opts%ifield)
    new(n)%rev = sysc(isys)%rev_geometry
    new(n)%title = title
    call move_alloc(new,sysc(isys)%sighole)
    call sysc(isys)%post_event(lastchange_buildlists)

  end subroutine sighole_store

  !> Discard the sigma-holes of system isys. The objects of the
  !> system are drawn again if it had any.
  module subroutine sighole_clear(isys)
    integer, intent(in) :: isys

    if (.not.ok_system(isys,sys_init)) return
    if (.not.allocated(sysc(isys)%sighole)) return
    deallocate(sysc(isys)%sighole)
    call sysc(isys)%post_event(lastchange_buildlists)

  end subroutine sighole_clear

  !xx! private procedures

  !> Move the sigma-holes a to b, with no copy of their arrays: a is
  !> left without them.
  subroutine entry_move(a,b)
    type(sighole_entry), intent(inout) :: a
    type(sighole_entry), intent(out) :: b

    b%opts = a%opts
    b%fref = a%fref
    b%rev = a%rev
    call move_alloc(a%res,b%res)
    call move_alloc(a%title,b%title)
    call move_alloc(a%xv,b%xv)
    call move_alloc(a%xn,b%xn)
    call move_alloc(a%val,b%val)
    call move_alloc(a%idx,b%idx)

  end subroutine entry_move

end submodule sighole
