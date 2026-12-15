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

! This module is based on the code kindly provided by Enrico Benassi,
! Scuola Normale Superiore di Pisa, Italy <ebenassi3@gmail.com>

! Calculate the STM map of the surface slab in the input using the
! Tersoff-Hamann approximation and either a constant height or a constant
! current. The reference field is assumed to be the DOS at the Fermi level
! (although the density will also give reasonable results).
module stm
  implicit none

  private

  !> Options of an STM calculation.
  type stm_options
     integer :: ifield = 0 !< the field (the local density of states)
     logical :: iscur = .true. !< constant current (true) or constant height (false)
     real*8 :: rcur = 1d-3 !< constant current: the value of the field the tip follows
     logical :: lower = .false. !< scan the lower face of the slab (the one with the vacuum below it) instead of the upper one
     logical :: autohei = .true. !< constant height: the plane is one bohr into the vacuum from the surface (rhei is not used)
     real*8 :: rhei = 0d0 !< constant height: coordinate of the plane along the vacuum axis (cryst.)
     logical :: autotop = .true. !< the heights are referred to the surface (rtop is not used)
     real*8 :: rtop = 0d0 !< coordinate along the vacuum axis the heights are referred to (cryst.)
     integer :: np(2) = -1 !< points along each in-plane axis (<= 0: those of the grid, or 51 if the field is not a grid)
     integer :: nx(2) = 1 !< number of cells written along each in-plane axis
  end type stm_options
  public :: stm_options

  !> The slab as the STM calculation sees it and the options that
  !> were left to the defaults (stm_setup).
  type stm_frame
     integer :: ix = 0 !< the vacuum axis (1, 2, 3)
     integer :: ip(2) = 0 !< the two in-plane axes
     real*8 :: axlen = 0d0 !< length of the vacuum axis (bohr)
     integer :: dir = 1 !< where the vacuum is from the surface along the axis: +1 (upper face) or -1 (lower face)
     real*8 :: rsurf = 0d0 !< the surface: coordinate of the atom of the slab next to the vacuum (cryst.)
     real*8 :: rvac = 0d0 !< coordinate of the middle of the vacuum (cryst.; from rsurf towards dir)
     real*8 :: rbot = 0d0 !< the other face of the slab: coordinate of its last atom (cryst.; from rsurf against dir)
     real*8 :: rtop = 0d0 !< coordinate the heights are referred to (cryst.; the lattice image on the slab side of rvac)
     real*8 :: rhei = 0d0 !< coordinate of the constant-height plane (cryst.)
     integer :: np(2) = 0 !< points along each in-plane axis
     logical :: isgrid = .false. !< the points are the nodes of the grid of the field
     real*8 :: e(3,2) = 0d0 !< orthonormal frame of the surface plane: e(:,1) along the first in-plane axis (Cartesian)
  end type stm_frame
  public :: stm_frame

  public :: stm_driver
  public :: stm_setup
  public :: stm_map
  public :: stm_line
  public :: stm_write_map
  public :: stm_write_gnu
  public :: stm_write_line

  interface
     module subroutine stm_driver(line)
       character*(*), intent(inout) :: line
     end subroutine stm_driver
     module subroutine stm_setup(s,opts,fr,errmsg)
       use systemmod, only: system
       type(system), intent(in) :: s
       type(stm_options), intent(in) :: opts
       type(stm_frame), intent(out) :: fr
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine stm_setup
     module subroutine stm_map(s,opts,fr,ff,nfail)
       use systemmod, only: system
       type(system), intent(inout) :: s
       type(stm_options), intent(in) :: opts
       type(stm_frame), intent(in) :: fr
       real*8, allocatable, intent(out) :: ff(:,:)
       integer, intent(out) :: nfail
     end subroutine stm_map
     module subroutine stm_line(s,opts,fr,x0,x1,nn,fl,nfail)
       use systemmod, only: system
       type(system), intent(inout) :: s
       type(stm_options), intent(in) :: opts
       type(stm_frame), intent(in) :: fr
       real*8, intent(in) :: x0(2), x1(2)
       integer, intent(in) :: nn
       real*8, allocatable, intent(out) :: fl(:)
       integer, intent(out) :: nfail
     end subroutine stm_line
     module subroutine stm_write_map(s,opts,fr,ff,file,errmsg)
       use systemmod, only: system
       type(system), intent(in) :: s
       type(stm_options), intent(in) :: opts
       type(stm_frame), intent(in) :: fr
       real*8, intent(in) :: ff(:,:)
       character*(*), intent(in) :: file
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine stm_write_map
     module subroutine stm_write_gnu(s,opts,fr,file,datname,epsname,errmsg)
       use systemmod, only: system
       type(system), intent(in) :: s
       type(stm_options), intent(in) :: opts
       type(stm_frame), intent(in) :: fr
       character*(*), intent(in) :: file, datname, epsname
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine stm_write_gnu
     module subroutine stm_write_line(s,opts,fr,x0,x1,fl,file,errmsg)
       use systemmod, only: system
       type(system), intent(in) :: s
       type(stm_options), intent(in) :: opts
       type(stm_frame), intent(in) :: fr
       real*8, intent(in) :: x0(2), x1(2)
       real*8, intent(in) :: fl(:)
       character*(*), intent(in) :: file
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine stm_write_line
  end interface

end module stm
