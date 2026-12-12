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

! Math functions and subroutines
module tools_math
  implicit none

  private

  !xx! proc submodule !xx!
  public :: crosscorr_triangle
  public :: triangle_convolve
  public :: synthetic_powder
  public :: gaussian
  public :: gaussian_window
  public :: lorentzian
  public :: m_x2c_from_cellpar
  public :: m_c2x_from_cellpar
  public :: cellpar_from_metric
  public :: factorial
  public :: gauss_random
  public :: random_unit_vector
  public :: debye3
  public :: genrlm_real
  public :: genylm
  public :: tosphere
  public :: ylmderiv
  public :: ylmderiv_real
  public :: radial_derivs
  public :: ep
  public :: gcd
  public :: lcm
  public :: rational_approx
  public :: lattice_direction
  public :: eigherm
  public :: eigsym
  public :: eig
  public :: rsindex
  public :: cross
  public :: cross_cfloat
  public :: perpendicular
  public :: mixed
  public :: mnorm2
  public :: det3sym
  public :: det3
  public :: idet3
  public :: iadj3
  public :: mat2quat
  public :: quat2mat
  public :: mat2euler
  public :: euler2mat
  public :: axisangle2mat
  public :: matinv
  public :: matinv_cfloat
  public :: matinvsym
  public :: plane_scale_extend
  public :: plane_from_points
  public :: assign_ziso
  public :: comb
  public :: nchoosek
  public :: rmsd_walker
  public :: rotation_horn
  public :: gauleg
  public :: bhole
  public :: xlnorm
  public :: fdamp_tt
  public :: fdamp_bj
  public :: munkres
  public :: umeyama_graph_matching
  public :: umeyama_vectors
  public :: umeyama_match
  public :: ullmann_graph_matching
  public :: abort_check
  public :: invert_permutation
  public :: emd
  public :: splinefit
  public :: splineval
  public :: interp1
  !xx! lebedev submodule !xx!
  public :: good_lebedev
  public :: select_lebedev
  !xx! sobol submodule !xx!
  public :: sobol_sequence ! NOT THREAD-SAFE

  ! types of contour level choosing strategies
  integer, parameter, public :: niso_manual = 0
  integer, parameter, public :: niso_lin = 1
  integer, parameter, public :: niso_log = 2
  integer, parameter, public :: niso_atan = 3
  integer, parameter, public :: niso_bader = 4

  ! overloaded functions
  ! a function that returns whether the calculation is to stop (the
  ! abortfun argument of ullmann_graph_matching; a callback, so that
  ! tools_math does not depend on global and its abort_poll)
  abstract interface
     function abort_check() result(abort)
       logical :: abort
     end function abort_check
  end interface

  interface gcd
     module procedure gcd2
     module procedure gcdn
     module procedure gcd2_i8
     module procedure gcdn_i8
  end interface gcd
  interface lcm
     module procedure lcm2
     module procedure lcmn
     module procedure lcm2_i8
     module procedure lcmn_i8
  end interface lcm

  interface
     !xx! proc submodule
     module function crosscorr_triangle(h,f,g,l) result(dfg)
       use tools_io, only: ferror, faterr
       real*8, intent(in) :: h, l
       real*8, intent(in) :: f(:), g(:)
       real*8 :: dfg
     end function crosscorr_triangle
     module subroutine triangle_convolve(h,g,l,tg)
       real*8, intent(in) :: h, l
       real*8, intent(in) :: g(:)
       real*8, intent(out) :: tg(:)
     end subroutine triangle_convolve
     pure module subroutine synthetic_powder(th2ini,th2end,npts,sigma,th2p,ip,t,ih,fnorm)
       real*8, intent(in) :: th2ini, th2end
       integer, intent(in) :: npts
       real*8, intent(in) :: sigma
       real*8, intent(in) :: th2p(:)
       real*8, intent(in) :: ip(:)
       real*8, allocatable, intent(inout) :: t(:)
       real*8, allocatable, intent(inout) :: ih(:)
       real*8, intent(out), optional :: fnorm
     end subroutine synthetic_powder
     pure module subroutine gaussian_window(x0,sigma,xini,dx,npts,klo,khi)
       real*8, intent(in) :: x0, sigma, xini, dx
       integer, intent(in) :: npts
       integer, intent(out) :: klo, khi
     end subroutine gaussian_window
     pure module function gaussian(x,x0,gamma) result(gau)
       real*8, intent(in) :: x(:), x0, gamma
       real*8 :: gau(size(x,1))
     end function gaussian
     pure module function lorentzian(x,x0,gamma) result(lor)
       real*8, intent(in) :: x(:), x0, gamma
       real*8 :: lor(size(x,1))
     end function lorentzian
     module function m_x2c_from_cellpar(aal,bbl,ier) result(mat)
       real*8, intent(in) :: aal(3),bbl(3)
       integer, intent(out), optional :: ier
       real*8 :: mat(3,3)
     end function m_x2c_from_cellpar
     pure module function m_c2x_from_cellpar(aal,bbl) result(mat)
       real*8, intent(in) :: aal(3),bbl(3)
       real*8 :: mat(3,3)
     end function m_c2x_from_cellpar
     pure module subroutine cellpar_from_metric(g,aa,bb)
       real*8, intent(in) :: g(3,3)
       real*8, intent(out) :: aa(3)
       real*8, intent(out) :: bb(3)
     end subroutine cellpar_from_metric
     module function factorial(n) result(f)
       real*8 :: f
       integer, intent(in) :: n
     end function factorial
     module function gauss_random() result(g)
       real*8 :: g
     end function gauss_random
     module subroutine random_unit_vector(x)
       real*8, intent(out) :: x(3)
     end subroutine random_unit_vector
     module subroutine genrlm_real(lmax,r,tp,rrlm)
       integer, intent(in) :: lmax
       real*8, intent(in) :: r
       real*8, intent(in) :: tp(2)
       real*8, intent(out) :: rrlm((lmax+1)*(lmax+1))
     end subroutine genrlm_real
     module subroutine genylm(lmax,tp,ylm)
       integer, intent(in) :: lmax
       real*8, intent(in) :: tp(2)
       complex*16, intent(out) :: ylm(*)
     end subroutine genylm
     pure module subroutine tosphere(v,r,tp)
       real*8, intent(in) :: v(3)
       real*8, intent(out) :: r
       real*8, intent(out) :: tp(2)
     end subroutine tosphere
     module subroutine ylmderiv(yl,r,l,m,c,cp,cpp,nder,grad,hess)
       complex*16, dimension(:), intent(in) :: yl
       real*8, intent(in) :: r
       integer, intent(in) :: l, m
       real*8, intent(in) :: c, cp, cpp
       integer, intent(in) :: nder
       complex*16, intent(out), optional :: grad(3), hess(6)
     end subroutine ylmderiv
     module subroutine ylmderiv_real(yl,r,l,m,c,cp,cpp,nder,s,grad,hess)
       complex*16, intent(in) :: yl(:)
       real*8, intent(in) :: r
       integer, intent(in) :: l, m
       real*8, intent(in) :: c, cp, cpp
       integer, intent(in) :: nder
       real*8, intent(out) :: s(2)
       real*8, intent(out), optional :: grad(3,2), hess(6,2)
     end subroutine ylmderiv_real
     pure module subroutine radial_derivs(rlm,a,b,r0,nder,rho,rho1,rho2)
       real*8, dimension(:), intent(in) :: rlm
       integer, intent(in) :: nder
       real*8, intent(in) :: r0
       real*8, intent(in) :: a, b
       real*8, intent(out) :: rho
       real*8, intent(out), optional :: rho1, rho2
     end subroutine radial_derivs
     pure module function ep(x,i)
       integer, intent(in) :: i
       real*8, intent(in) ::  x
       real*8 :: ep
     end function ep
     pure module function gcdn(n,num)
       integer, intent(in) :: n(num)
       integer, intent(in) :: num
       integer :: gcdn
     end function gcdn
     pure module function gcd2(m,n)
       integer, intent(in) :: m, n
       integer :: gcd2
     end function gcd2
     pure module function lcmn(n,num)
       integer, intent(in) :: n(num)
       integer, intent(in) :: num
       integer :: lcmn
     end function lcmn
     pure module function lcm2(m,n)
       integer, intent(in) :: m, n
       integer :: lcm2
     end function lcm2
     pure module function gcdn_i8(n,num)
       integer*8, intent(in) :: n(num)
       integer, intent(in) :: num
       integer*8 :: gcdn_i8
     end function gcdn_i8
     pure module function gcd2_i8(m,n)
       integer*8, intent(in) :: m, n
       integer*8 :: gcd2_i8
     end function gcd2_i8
     pure module function lcmn_i8(n,num)
       integer*8, intent(in) :: n(num)
       integer, intent(in) :: num
       integer*8 :: lcmn_i8
     end function lcmn_i8
     pure module function lcm2_i8(m,n)
       integer*8, intent(in) :: m, n
       integer*8 :: lcm2_i8
     end function lcm2_i8
     pure module subroutine rational_approx(x0,q,r,eps)
       real*8, intent(in) :: x0
       integer*8, intent(out):: q, r
       real*8, intent(in) :: eps
     end subroutine rational_approx
     module function lattice_direction(x0,allowr) result (yy)
       real*8, intent(in) :: x0(3)
       logical, intent(in) :: allowr
       integer :: yy(3)
     end function lattice_direction
     module subroutine eigherm(mat,n0,eval,ier,vectors)
       integer, intent(in) :: n0
       complex*16, intent(inout) :: mat(n0,n0)
       real*8, intent(out) :: eval(n0)
       integer, intent(out), optional :: ier
       logical, intent(in), optional :: vectors
     end subroutine eigherm
     module subroutine eigsym(mat,n0,eval,ier)
       integer, intent(in) :: n0
       real*8, intent(inout) :: mat(n0,n0)
       real*8, intent(out) :: eval(n0)
       integer, intent(out), optional :: ier
     end subroutine eigsym
     module subroutine eig(mat,n0,eval,evali,ier)
       integer, intent(in) :: n0
       real*8, intent(inout) :: mat(n0,n0)
       real*8, intent(out) :: eval(n0)
       real*8, intent(out) :: evali(n0)
       integer, intent(out), optional :: ier
     end subroutine eig
     module subroutine rsindex(mat,ehess,r,s,eps)
       real*8, intent(inout)  :: mat(3,3)
       real*8, intent(out) :: ehess(3)
       integer, intent(out) :: r, s
       real*8, intent(in) :: eps
     end subroutine rsindex
     pure module function cross(v1,v2) result (vx)
       real*8, intent(in) :: v1(3)
       real*8, intent(in) :: v2(3)
       real*8 :: vx(3)
     end function cross
     pure module function perpendicular(v) result(u)
       real*8, intent(in) :: v(3)
       real*8 :: u(3)
     end function perpendicular
     pure module function cross_cfloat(v1,v2) result (vx)
       use iso_c_binding, only: c_float
       real(c_float), intent(in) :: v1(3)
       real(c_float), intent(in) :: v2(3)
       real(c_float) :: vx(3)
     end function cross_cfloat
     pure module function mixed(v1,v2,v3)
       real*8, intent(in) :: v1(3)
       real*8, intent(in) :: v2(3)
       real*8, intent(in) :: v3(3)
       real*8 :: mixed
     end function mixed
     module function norm(v)
       real*8, intent(in) :: v(3)
       real*8 :: norm
     end function norm
     module function mnorm2(a)
       real*8, intent(in) :: a(3,3)
       real*8 :: mnorm2
     end function mnorm2
     pure module function det3sym(m)
       real*8, intent(in) :: m(3,3)
       real*8 :: det3sym
     end function det3sym
     pure module function det3(m)
       real*8, intent(in) :: m(3,3)
       real*8 :: det3
     end function det3
     pure module function idet3(m)
       integer, intent(in) :: m(3,3)
       integer :: idet3
     end function idet3
     pure module function iadj3(m) result(adj)
       integer, intent(in) :: m(3,3)
       integer :: adj(3,3)
     end function iadj3
     module function mat2quat(r) result(q)
       real*8, intent(in) :: r(3,3)
       real*8 :: q(4)
     end function mat2quat
     module function quat2mat(q) result(r)
       real*8, intent(in) :: q(4)
       real*8 :: r(3,3)
     end function quat2mat
     module function mat2euler(r) result(e)
       real*8, intent(in) :: r(3,3)
       real*8 :: e(3)
     end function mat2euler
     module function euler2mat(e) result(r)
       real*8, intent(in) :: e(3)
       real*8 :: r(3,3)
     end function euler2mat
     module function axisangle2mat(axis,angle) result(mat)
       real*8, intent(in) :: axis(3), angle
       real*8 :: mat(3,3)
     end function axisangle2mat
     module subroutine matinv(m,n0,ier)
       integer, intent(in) :: n0
       real*8, intent(inout) :: m(n0,n0)
       integer, intent(out), optional :: ier
     end subroutine matinv
     module subroutine matinv_cfloat(m,n0,ier)
       use iso_c_binding, only: c_float
       integer, intent(in) :: n0
       real(c_float), intent(inout) :: m(n0,n0)
       integer, intent(out), optional :: ier
     end subroutine matinv_cfloat
     module subroutine matinvsym(m,n0,ier)
       integer, intent(in) :: n0
       real*8, intent(inout) :: m(n0,n0)
       integer, intent(out), optional :: ier
     end subroutine matinvsym
     module subroutine plane_scale_extend(x0,x1,x2,sxi,syi,zx0i,zx1i,zy0i,zy1i)
       real*8, intent(inout) :: x0(3), x1(3), x2(3)
       real*8, intent(in), optional :: sxi, syi, zx0i, zx1i, zy0i, zy1i
     end subroutine plane_scale_extend
     module subroutine plane_from_points(x,n,xcen,xnor,dev)
       integer, intent(in) :: n
       real*8, intent(in) :: x(3,n)
       real*8, intent(out) :: xcen(3)
       real*8, intent(out) :: xnor(3)
       real*8, intent(out), optional :: dev
     end subroutine plane_from_points
     pure module subroutine assign_ziso(niso_type,niso,ziso,fmin,fmax)
       integer, intent(in) :: niso_type
       integer, intent(inout) :: niso
       real*8, allocatable, intent(inout) :: ziso(:)
       real*8, intent(in) :: fmin, fmax
     end subroutine assign_ziso
     pure module subroutine comb(n, p, l, c)
       integer, intent(in) :: n, p, l
       integer, intent(out) :: c(p)
     end subroutine comb
     pure module function nchoosek(M, N)
       integer, intent(in) :: m, n
       integer :: nchoosek
     end function nchoosek
     module function rmsd_walker(x1o,x2o,mrot) result(rmsd)
       real*8, intent(in) :: x1o(:,:), x2o(:,:)
       real*8, intent(out), optional :: mrot(3,3)
       real*8 :: rmsd
     end function rmsd_walker
     module subroutine rotation_horn(x1,x2,rot,s,ier)
       real*8, intent(in) :: x1(:,:), x2(:,:)
       real*8, intent(out) :: rot(3,3)
       real*8, intent(out), optional :: s
       integer, intent(out), optional :: ier
     end subroutine rotation_horn
     pure module function debye3(x) result(d3)
       real*8, intent(in) :: x
       real*8 :: d3
     end function debye3
     pure module subroutine gauleg (x1,x2,x,w,n)
       real*8, intent(in) :: x1
       real*8, intent(in) :: x2
       real*8, dimension(n), intent(out) :: x
       real*8, dimension(n), intent(out) :: w
       integer, intent(in) :: n
     end subroutine gauleg
     module subroutine bhole(rho,quad,hnorm,b,alf,prefac)
       real*8, intent(in) :: rho
       real*8, intent(in) :: quad
       real*8, intent(in) :: hnorm
       real*8, intent(out) :: b
       real*8, intent(out) :: alf
       real*8, intent(out) :: prefac
     end subroutine bhole
     module subroutine xlnorm(rho,quad,uxpos,xlnrm)
       real*8, intent(in) :: rho, quad, uxpos
       real*8, intent(out) :: xlnrm
     end subroutine xlnorm
     pure module function fdamp_tt(r,b,n)
       real*8, intent(in) :: r, b
       integer, intent(in) :: n
       real*8 :: fdamp_tt
     end function fdamp_tt
     pure module function fdamp_bj(r,rvdw,n)
       real*8, intent(in) :: r, rvdw
       integer, intent(in) :: n
       real*8 :: fdamp_bj
     end function fdamp_bj
     pure module subroutine munkres(n,c,as,cost)
       integer, intent(in) :: n
       real*8, intent(in) :: c(n,n)
       integer, intent(out) :: as(n)
       real*8, intent(out), optional :: cost
     end subroutine munkres
     module subroutine umeyama_graph_matching(n,ag,ah,perm,izg,izh)
       integer, intent(in) :: n
       real*8, intent(inout) :: ag(n,n)
       real*8, intent(inout) :: ah(n,n)
       integer, intent(out) :: perm(n)
       integer, intent(in), optional :: izg(n), izh(n)
     end subroutine umeyama_graph_matching
     module subroutine umeyama_vectors(n,a)
       integer, intent(in) :: n
       real*8, intent(inout) :: a(n,n)
     end subroutine umeyama_vectors
     module subroutine umeyama_match(n,ug,uh,perm,izg,izh)
       integer, intent(in) :: n
       real*8, intent(in) :: ug(n,n)
       real*8, intent(in) :: uh(n,n)
       integer, intent(out) :: perm(n)
       integer, intent(in), optional :: izg(n), izh(n)
     end subroutine umeyama_match
     module subroutine ullmann_graph_matching(iz1,ncon1,idcon1,iz2,ncon2,idcon2,nlist,list,abortfun,&
        maxlist,toomany)
       integer, intent(in) :: iz1(:)
       integer, intent(in) :: ncon1(:)
       integer, intent(in) :: idcon1(:,:)
       integer, intent(in) :: iz2(:)
       integer, intent(in) :: ncon2(:)
       integer, intent(in) :: idcon2(:,:)
       integer, intent(out) :: nlist
       integer, allocatable, intent(inout) :: list(:,:)
       procedure(abort_check), optional :: abortfun
       integer, intent(in), optional :: maxlist
       logical, intent(out), optional :: toomany
     end subroutine ullmann_graph_matching
     pure module function invert_permutation(iperm) result(res)
       integer, intent(in) :: iperm(:)
       integer :: res(size(iperm,1))
     end function invert_permutation
     module function emd(n,mp,p,wp,mq,q,wq,distfun)
       integer, intent(in) :: n
       integer, intent(in) :: mp
       real*8, intent(in) :: p(n,mp)
       real*8, intent(in) :: wp(mp)
       integer, intent(in) :: mq
       real*8, intent(in) :: q(n,mq)
       real*8, intent(in) :: wq(mq)
       integer, intent(in) :: distfun
       real*8 :: emd
     end function emd
     module function splinefit(n,x,y,ibeg,iend,ypend) result(c)
       integer, intent(in) :: n
       real*8, intent(in) :: x(n)
       real*8, intent(in) :: y(n)
       integer, intent(in), optional :: ibeg
       integer, intent(in), optional :: iend
       real*8, intent(in), optional :: ypend(2)
       real*8 :: c(5,n)
     end function splinefit
     pure module function splineval(n,c,x) result (y)
       integer, intent(in) :: n
       real*8, intent(in) :: c(5,n)
       real*8, intent(in) :: x
       real*8 :: y
     end function splineval
     pure module function interp1(n,x,y,xi) result(yi)
       integer, intent(in) :: n
       real*8, intent(in) :: x(n), y(n), xi
       real*8 :: yi
     end function interp1
     !xx! lebedev submodule
     module subroutine good_lebedev(npts)
       integer, intent(inout) :: npts
     end subroutine good_lebedev
     module subroutine select_lebedev(npts,xleb,yleb,zleb,wleb)
       integer, intent(in) :: npts
       real*8, intent(out) :: xleb(:), yleb(:), zleb(:), wleb(:)
     end subroutine select_lebedev
     !xx! sobol submodule (not thread safe)
     module subroutine sobol_sequence(n,x,seed)
       integer, intent(in) :: n
       real*8, intent(out) :: x(n)
       integer*8, optional :: seed
     end subroutine sobol_sequence
  end interface

end module tools_math
