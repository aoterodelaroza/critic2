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

! This module contains code for the Yu and Trinkle Bader integration-on-a-grid.
! See:
!    Min Yu, Dallas Trinkle, J. Chem. Phys. 134 (2011) 064111.
! for details on the algorithm.
module yt
  use systemmod, only: system
  use types, only: ytdata
  implicit none

  private

  public :: yt_integrate
  public :: yt_isosurface
  public :: yt_weights
  public :: yt_sum_field
  public :: yt_remap
  public :: ytdata_clean

  interface
     module subroutine yt_integrate(s,bas,errmsg)
       use types, only: basindat
       type(system), intent(inout) :: s
       type(basindat), intent(inout) :: bas
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine yt_integrate
     module subroutine yt_isosurface(s,bas,errmsg)
       use types, only: basindat
       type(system), intent(inout) :: s
       type(basindat), intent(inout) :: bas
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine yt_isosurface
     module subroutine yt_weights(dat,idb,w)
       type(ytdata), intent(in) :: dat
       integer, intent(in) :: idb
       real*8, intent(inout) :: w(:,:,:)
     end subroutine yt_weights
     module subroutine yt_sum_field(dat,psum,f)
       type(ytdata), intent(in) :: dat
       real*8, intent(out) :: psum(:)
       real*8, intent(in), optional :: f(:,:,:)
     end subroutine yt_sum_field
     module subroutine yt_remap(s,bas,nattn,ilvec,iatt)
       use types, only: basindat
       type(system), intent(in) :: s
       type(basindat), intent(in) :: bas
       integer, intent(out) :: nattn
       integer, allocatable, intent(inout) :: iatt(:), ilvec(:,:)
     endsubroutine yt_remap
     module subroutine ytdata_clean(dat)
       type(ytdata), intent(inout) :: dat
     end subroutine ytdata_clean
  end interface

end module yt
