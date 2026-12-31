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

! characterization of sigma-holes
module sigmahole
  implicit none

  private

  !> Options of a sigma-hole calculation.
  type sigmahole_options
     integer :: ifield = -1 !< field, a molecular wavefunction (negative: the reference field)
     integer :: ib = 0 !< base atom, bonded to X (cell atom identifier)
     integer :: ix = 0 !< atom that has the sigma-hole, X (cell atom identifier)
     integer :: nu = 101 !< number of points in the azimuth (the last is the first again)
     integer :: nv = 101 !< number of points in the polar angle
     real*8 :: isoval = 1d-3 !< electron density of the isosurface (a.u.)
     real*8 :: maxang = 90d0 !< maximum angle from the continuation of the B-X line (degrees)
  end type sigmahole_options
  public :: sigmahole_options

  !> A sigma-hole: a maximum of the electrostatic potential (MEP) on
  !> the isosurface.
  type sigmahole_hole
     real*8 :: x(3) = 0d0 !< position (Cartesian, bohr, as the atoms of the cell)
     real*8 :: dist = 0d0 !< distance to X (bohr)
     real*8 :: ls = 0d0 !< linearity: B-X-hole angle (degrees)
     real*8 :: ms = 0d0 !< magnitude: MEP at the hole (a.u.)
     real*8 :: rs = -1d0 !< range: distance from X to the point where the MEP changes sign (bohr); negative: not defined
     real*8 :: ss = -1d0 !< size: area of the region of positive MEP around the hole (bohr^2); negative: not defined
     logical :: refined = .false. !< the position was refined; otherwise, the values are those of a grid point
     integer :: nmaxreg = 0 !< number of maxima in its region of positive MEP (0: the MEP is not positive)
     logical :: atlimit = .false. !< its region of positive MEP reaches the maximum angle
  end type sigmahole_hole
  public :: sigmahole_hole

  !> Results of a sigma-hole calculation. The rays from X are a grid
  !> in u (azimuth) and v (polar angle): the point iu,iv has u =
  !> (iu-1)/(nu-1) and v = minv + (iv-1)/(nv-1) * (1-minv), azimuth
  !> 2*pi*u and polar angle acos(2*v-1) from the third axis of the
  !> local frame, which goes from B to X.
  type sigmahole_results
     integer :: ib = 0 !< the atom bonded to X they are for (cell atom identifier)
     integer :: nu = 0 !< number of points in the azimuth (the last is the first again)
     integer :: nv = 0 !< number of points in the polar angle (the last is the zenith)
     real*8 :: minv = 0d0 !< value of v at the maximum angle
     real*8 :: x0(3) = 0d0 !< position of X (Cartesian, bohr)
     real*8 :: umat(3,3) = 0d0 !< axes of the local frame (columns)
     real*8, allocatable :: rval(:,:) !< distance from X to the isosurface (nu,nv; bohr)
     real*8, allocatable :: mval(:,:) !< MEP at the isosurface (nu,nv; a.u.)
     integer :: nhole = 0 !< number of sigma-holes
     type(sigmahole_hole), allocatable :: hole(:) !< the sigma-holes
     integer :: ndrop = 0 !< maxima of the grid discarded because the MEP increases away from them
  end type sigmahole_results
  public :: sigmahole_results

  !> Maximum number of points in the azimuth and in the polar angle.
  integer, parameter, public :: sigmahole_maxpts = 5000

  public :: sigmahole_driver
  public :: sigmahole_check
  public :: sigmahole_calc
  public :: sigmahole_write_dat
  public :: sigmahole_write_gnu
  public :: sigmahole_mesh
  public :: sigmahole_unique

  interface
     module subroutine sigmahole_driver(s,line)
       use systemmod, only: system
       type(system), intent(inout) :: s
       character*(*), intent(in) :: line
     end subroutine sigmahole_driver
     module subroutine sigmahole_check(s,opts,errmsg)
       use systemmod, only: system
       type(system), intent(in) :: s
       type(sigmahole_options), intent(in) :: opts
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine sigmahole_check
     module subroutine sigmahole_calc(s,opts,res,errmsg)
       use systemmod, only: system
       type(system), intent(inout) :: s
       type(sigmahole_options), intent(in) :: opts
       type(sigmahole_results), intent(out) :: res
       character(len=:), allocatable, intent(out) :: errmsg
     end subroutine sigmahole_calc
     module subroutine sigmahole_write_dat(res,file,errmsg,units)
       type(sigmahole_results), intent(in) :: res
       character*(*), intent(in) :: file
       character(len=:), allocatable, intent(out) :: errmsg
       integer, intent(in), optional :: units
     end subroutine sigmahole_write_dat
     module subroutine sigmahole_write_gnu(file,datname,errmsg,units)
       character*(*), intent(in) :: file, datname
       character(len=:), allocatable, intent(out) :: errmsg
       integer, intent(in), optional :: units
     end subroutine sigmahole_write_gnu
     module subroutine sigmahole_mesh(res,xv,xn,idx,val,maxpts)
       type(sigmahole_results), intent(in) :: res(:)
       real*8, allocatable, intent(out) :: xv(:,:), xn(:,:), val(:)
       integer, allocatable, intent(out) :: idx(:,:)
       integer, intent(in), optional :: maxpts
     end subroutine sigmahole_mesh
     module subroutine sigmahole_unique(res)
       type(sigmahole_results), intent(inout) :: res(:)
     end subroutine sigmahole_unique
  end interface

end module sigmahole
