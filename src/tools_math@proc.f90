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

! Math functions and subroutines
submodule (tools_math) proc
  implicit none

  !xx! private procedures
  ! subroutine bhole_xfuncs(x,rhs,f,df)

contains

  !> Standard-normal (mean 0, variance 1) random deviate via the Box-Muller
  !> transform, using the intrinsic random_number generator. Call random_seed()
  !> beforehand if a nondeterministic sequence is required.
  module function gauss_random() result(g)
    use param, only: tpi
    real*8 :: g

    real*8 :: u(2)

    call random_number(u)
    u(1) = max(u(1),1d-300)
    g = sqrt(-2d0*log(u(1))) * cos(tpi*u(2))

  end function gauss_random

  !> Random direction uniformly distributed on the unit sphere: three
  !> standard-normal deviates, normalized (a degenerate draw is repeated).
  module subroutine random_unit_vector(x)
    real*8, intent(out) :: x(3)

    integer :: k
    real*8 :: dnorm

    do while (.true.)
       do k = 1, 3
          x(k) = gauss_random()
       end do
       dnorm = norm2(x)
       if (dnorm > 1d-10) exit
    end do
    x = x / dnorm

  end subroutine random_unit_vector

  !> Calculate the cross-correlation between two functions with
  !> triangle weight. For similarity measures between spectra, as
  !> proposed here:
  !>   de Gelder et al., J. Comput. Chem., 22 (2001) 273.
  module function crosscorr_triangle(h,f,g,l) result(dfg)
    use tools_io, only: ferror, faterr
    real*8, intent(in) :: h, l
    real*8, intent(in) :: f(:), g(:)
    real*8 :: dfg

    integer :: n, m, i
    real*8 :: w

    ! check that the lengths are equal
    n = size(f)
    if (size(g) /= n) call ferror('crosscorr_triangle','inconsistent spectra',faterr)

    ! calculate maximum displacement
    m = floor(l / h)
    if (m <= 0 .or. m >= n) &
       call ferror('crosscorr_triangle','incorrect triangle slope',faterr)

    ! calculate the cross-correlation integral
    dfg = 0d0
    do i = 0, m
       ! triangle weight
       w = max(1d0 - real(i,8) * h / l,0d0)

       ! cfg(r) = int (f(x) * g(x+r))
       dfg = dfg + sum(f(1:n-i) * g(i+1:n)) * w

       ! cfg(-r) = int (f(x) * g(x-r))
       if (i == 0) cycle
       dfg = dfg + sum(g(1:n-i) * f(i+1:n)) * w

    end do
    dfg = dfg * h**2

  end function crosscorr_triangle

  !> Convolution of the function g with the triangle weight of
  !> crosscorr_triangle, times h^2. The result (tg) is such that
  !> crosscorr_triangle(h,f,g,l) = dot_product(f,tg) for any f, up to
  !> rounding. To compare one function against many, convolve it once
  !> and use the dot product: it is 2*l/h times cheaper than
  !> crosscorr_triangle for each pair.
  module subroutine triangle_convolve(h,g,l,tg)
    use tools_io, only: ferror, faterr
    real*8, intent(in) :: h, l
    real*8, intent(in) :: g(:)
    real*8, intent(out) :: tg(:)

    integer :: n, m, x, a, b
    real*8 :: rl, s0, s1
    real*8, allocatable :: p(:), q(:)

    ! check that the lengths are equal
    n = size(g)
    if (size(tg) /= n) call ferror('triangle_convolve','inconsistent spectra',faterr)

    ! calculate maximum displacement
    rl = l / h
    m = floor(rl)
    if (m <= 0 .or. m >= n) &
       call ferror('triangle_convolve','incorrect triangle slope',faterr)

    ! tg(x) = sum_{|i|<=m} (1-|i|/rl) * g(x+i), with g = 0 outside the
    ! grid, from the prefix sums of g(k) (p) and of k*g(k) (q)
    allocate(p(0:n),q(0:n))
    p(0) = 0d0
    q(0) = 0d0
    do x = 1, n
       p(x) = p(x-1) + g(x)
       q(x) = q(x-1) + real(x,8) * g(x)
    end do
    do x = 1, n
       a = max(x-m,1)
       b = min(x+m,n)
       ! (sum of g in the window, and of |k-x|*g(k))
       s0 = p(b) - p(a-1)
       s1 = (q(b) - q(x)) - real(x,8) * (p(b) - p(x)) +&
          real(x,8) * (p(x-1) - p(a-1)) - (q(x-1) - q(a-1))
       tg(x) = s0 - s1 / rl
    end do
    tg = tg * h**2

  end subroutine triangle_convolve

  !> Calculate a synthetic powder diffraction pattern between the
  !> given initial and final 2*theta values (in degrees) with npts
  !> points. Plant Gaussian peaks with sigma width parameter at the
  !> positions and intensities given by th2p and ip. Return the
  !> pattern in t (2*theta) and ih (intensity). The powder pattern is
  !> normalized to have 100 as the highest point. If fnorm is present,
  !> return the factor of that normalization: a peak that overlaps no
  !> other is fnorm times its ip high in the pattern (zero if the
  !> pattern is flat). The highest point is that of the npts points:
  !> if they are further apart than the peaks are wide, they miss the
  !> top of the peaks and fnorm is more than it should be.
  pure module subroutine synthetic_powder(th2ini,th2end,npts,sigma,th2p,ip,t,ih,fnorm)
    real*8, intent(in) :: th2ini, th2end
    integer, intent(in) :: npts
    real*8, intent(in) :: sigma
    real*8, intent(in) :: th2p(:)
    real*8, intent(in) :: ip(:)
    real*8, allocatable, intent(inout) :: t(:)
    real*8, allocatable, intent(inout) :: ih(:)
    real*8, intent(out), optional :: fnorm

    integer :: i, klo, khi
    real*8 :: dt, hmax

    ! allocate
    if (allocated(t)) deallocate(t)
    if (allocated(ih)) deallocate(ih)
    allocate(t(npts),ih(npts))

    ! calculate the 2*theta
    do i = 1, npts
       t(i) = th2ini + real(i-1,8) / real(npts-1,8) * (th2end-th2ini)
    end do

    ! calculate the intensity
    ! (only the grid points where each peak is not negligible)
    ih = 0d0
    dt = (th2end-th2ini) / real(max(npts-1,1),8)
    do i = 1, size(th2p,1)
       call gaussian_window(th2p(i),sigma,th2ini,dt,npts,klo,khi)
       ih(klo:khi) = ih(klo:khi) + ip(i) * exp(-(t(klo:khi)-th2p(i))**2 / 2d0 / (sigma*sigma))
    end do

    ! normalize (zero if there are no peaks in the range)
    hmax = maxval(ih)
    if (hmax > 0d0) ih = ih / hmax * 100d0
    if (present(fnorm)) then
       ! (a maximum that small has no inverse)
       fnorm = 0d0
       if (hmax > 100d0 * tiny(1d0)) fnorm = 100d0 / hmax
    end if

  end subroutine synthetic_powder

  !> Range klo:khi of the points of the grid xini + (k-1)*dx (k =
  !> 1..npts) where a Gaussian centered at x0 with standard deviation
  !> sigma is above a negligible fraction (geps) of its height. All the
  !> grid if dx <= 0. The range is empty (klo > khi) if no point
  !> qualifies.
  pure module subroutine gaussian_window(x0,sigma,xini,dx,npts,klo,khi)
    real*8, intent(in) :: x0, sigma, xini, dx
    integer, intent(in) :: npts
    integer, intent(out) :: klo, khi

    real*8 :: wcut

    ! a Gaussian is added where it is above this fraction of its height
    real*8, parameter :: geps = 1d-25

    if (dx > 0d0) then
       wcut = abs(sigma) * sqrt(-2d0 * log(geps))
       klo = max(floor((x0 - wcut - xini) / dx) + 1,1)
       khi = min(ceiling((x0 + wcut - xini) / dx) + 1,npts)
    else
       klo = 1
       khi = npts
    end if

  end subroutine gaussian_window

  !> Calculate a normalized Gaussian function with center x0
  !> and FWHM gamma.
  pure module function gaussian(x,x0,gamma) result(gau)
    use param, only: pi
    real*8, intent(in) :: x(:), x0, gamma
    real*8 :: gau(size(x,1))

    real*8 :: s

    s = gamma / 2d0 / sqrt(2d0 * log(2d0))
    gau = 1d0 / (s * sqrt(2d0*pi)) * exp(-(x-x0)*(x-x0) / (2*s*s))

  end function gaussian

  !> Calculate a Lorentzian function with center x0 and FWHM gamma.
  pure module function lorentzian(x,x0,gamma) result(lor)
    use param, only: pi
    real*8, intent(in) :: x(:), x0, gamma
    real*8 :: lor(size(x,1))

    real*8 :: g2

    g2 = gamma / 2
    lor = (1d0/pi) * g2 / ((x-x0)*(x-x0) + g2*g2)

  end function lorentzian

  !> Gives a crystallographic to cartesian conversion matrix from
  !> the cell parameters using the Cholesky decomposition of the
  !> metric tensor. Input angles in degrees.
  module function m_x2c_from_cellpar(aal,bbl,ier) result(mat)
    use tools_io, only: ferror, faterr

    real*8, intent(in) :: aal(3),bbl(3)
    integer, intent(out), optional :: ier
    real*8 :: mat(3,3)

    real*8 :: deg2rad, calphl, cbetal, cgamml, HH1, HH2, HH3
    real*8 :: fac

    if (present(ier)) ier = 0
    deg2rad = atan(1d0) / 45d0
    calphl = cos(bbl(1) * deg2rad)
    cbetal = cos(bbl(2) * deg2rad)
    cgamml = cos(bbl(3) * deg2rad)
    HH1 = sqrt(max(1d0-cgamml*cgamml,0d0))
    HH2 = (calphl-cbetal*cgamml) / HH1
    fac = 1d0 - cbetal*cbetal - HH2*HH2
    if (present(ier)) ier = 0
    if (fac < 0d0) then
       if (present(ier)) then
          ier = 1
          mat = 0d0
          return
       end if
       call ferror("m_x2c_from_cellpar","invalid cell",faterr)
    end if
    HH3 = sqrt(max(1d0 - cbetal*cbetal - HH2*HH2,0d0))

    mat = 0d0
    mat(1,1) = aal(1)
    mat(1,2) = aal(2) * cgamml
    mat(1,3) = aal(3) * cbetal
    mat(2,2) = aal(2) * HH1
    mat(2,3) = aal(3) * HH2
    mat(3,3) = aal(3) * HH3

    ! ensure the lattice vectors form a right-handed system
    if (det3(mat) < 0d0) mat = -mat

  end function m_x2c_from_cellpar

  !> Gives a cartesian to crystallographic conversion matrix from
  !> the cell parameters using the Cholesky decomposition of the
  !> metric tensor.
  pure module function m_c2x_from_cellpar(aal,bbl) result(mat)
    real*8, intent(in) :: aal(3),bbl(3)
    real*8 :: mat(3,3)

    real*8 :: deg2rad, calphl, cbetal, cgamml, HH1, HH2, HH3

    deg2rad = atan(1d0) / 45d0
    calphl = cos(bbl(1) * deg2rad)
    cbetal = cos(bbl(2) * deg2rad)
    cgamml = cos(bbl(3) * deg2rad)
    HH1 = sqrt(1d0-cgamml*cgamml)
    HH2 = (calphl-cbetal*cgamml) / sqrt(1d0-cgamml*cgamml)
    HH3 = sqrt(1d0 - cbetal*cbetal - HH2*HH2)

    mat = 0d0
    mat(1,1) = 1d0 / aal(1)
    mat(1,2) = - cgamml / (aal(1) * HH1)
    mat(1,3) = (HH2 * cgamml - HH1 * cbetal) / (aal(1) * HH1 * HH3)
    mat(2,2) = 1d0 / (aal(2) * HH1)
    mat(2,3) = - HH2 / (aal(2) * HH1 * HH3)
    mat(3,3) = 1d0 / (aal(3) * HH3)

  end function m_c2x_from_cellpar

  !> Cell parameters from a metric tensor g (g(i,j) = v_i . v_j): the lengths
  !> aa = (a,b,c) and the angles bb = (alpha,beta,gamma) in degrees. This is
  !> the inverse companion of m_x2c_from_cellpar.
  pure module subroutine cellpar_from_metric(g,aa,bb)
    use param, only: pi
    real*8, intent(in) :: g(3,3)
    real*8, intent(out) :: aa(3)
    real*8, intent(out) :: bb(3)

    aa(1) = sqrt(g(1,1))
    aa(2) = sqrt(g(2,2))
    aa(3) = sqrt(g(3,3))
    bb(1) = acos(max(min(g(2,3) / (aa(2)*aa(3)),1d0),-1d0)) * 180d0 / pi
    bb(2) = acos(max(min(g(1,3) / (aa(1)*aa(3)),1d0),-1d0)) * 180d0 / pi
    bb(3) = acos(max(min(g(1,2) / (aa(1)*aa(2)),1d0),-1d0)) * 180d0 / pi

  end subroutine cellpar_from_metric

  !> Factorial of an integer (returns real)
  module function factorial(n) result(f)
    use param, only: mfact, fact
    use tools_io, only: ferror, faterr

    real*8 :: f
    integer, intent(in) :: n

    if (n < 0 .or. n > mfact) then
       call ferror('factorial','Invalid argument',faterr)
    else
       f = fact(n)
    end if

  end function factorial

  !> Generates real regular solid harmonics from the spherical
  !> harmonics (Y_lm).  The index rlm(j) with j=l(l+1)+m+1. For a
  !> given (l,m) pair, if m>0, then rlm(j) is the cosine real regular
  !> solid harmonic:
  !>    C_lm = 1/sqrt(2) * ((-1)^m * Rlm + Rl-m)
  !> and if m<0 (abs(m) in the equation), rlm(j) is the sine real
  !> regular solid harmonic:
  !>    S_lm = 1/sqrt(2) * (-(-1)^m * i * Rlm + i * Rl-m)
  !> For m = 0, C_lm = R_lm and S_lm = 0. The Rlm are the regular
  !> solid harmonics calculated from the Ylm using:
  !>    R_lm = sqrt(4pi/(2l+1)) * r^l * Y_lm
  !>
  !> The order in the output is:
  !>  rrlm(:) = (/ C00, C11, C10, S11, C22, C21, C20, S21, S22,... /)
  !> and the first few are:
  !> C00 = 1 ; C11 = x ; C10 = z ; S11 = y
  !> C22 = sqrt(3)/2*(x^2-y^2) ; C21 = sqrt(3)*x*z
  !> C20 = 1/2*(3*z^2-r^2)
  !> S21 = sqrt(3)*y*z ; S22 = sqrt(3)*x*y
  !>
  module subroutine genrlm_real(lmax,r,tp,rrlm)
    use param, only: pi, img

    integer, intent(in) :: lmax !< maximum angular momentum
    real*8, intent(in) :: r !< distance to origin
    real*8, intent(in) :: tp(2) !< (theta,phi) angles
    real*8, intent(out) :: rrlm((lmax+1)*(lmax+1)) !< array of real solid harmonics, (lmax+1)**2

    complex*16 :: rlm((lmax+1)*(lmax+1))
    integer :: l, imin, imax, m, ip, im, iphas
    real*8, parameter :: sh = 1d0/sqrt(2d0)

    call genylm(lmax,tp,rlm)
    do l = 0, lmax
       ! solid harmonics
       imin = l*l+1
       imax = (l+1)*(l+1)
       rlm(imin:imax) = rlm(imin:imax) * sqrt(4d0*pi/(2*l+1)) * r**l

       ! m = 0
       ip = imin+l
       rrlm(ip) = real(rlm(ip),8)

       ! m > 0
       do m = 1, l
          ip = imin + l + m
          im = imin + l - m
          iphas = (-1)**m
          rrlm(im) = sh * real(iphas*rlm(ip)+rlm(im),8)
          rrlm(ip) = sh * real(-iphas*img*rlm(ip)+img*rlm(im),8)
       end do
    end do

  end subroutine genrlm_real

  !> Generates a sequence of spherical harmonics, including the Condon-Shortley
  !> phase, evaluated at angles (theta,phi) for 0<l<lmax. The values
  !> are returned in a packed array ylm indexed with j=l(l+1)+m+1. The
  !> algorithm of Masters and Richards-Dinger is used, Geophys. J. Int.
  !> 135, 307 (1998). This routine is numerically stable and accurate to
  !> near machine precision for l<=50.
  module subroutine genylm(lmax,tp,ylm)

    integer, intent(in) :: lmax !< maximum angular momentum
    real*8, intent(in) :: tp(2) !< (theta,phi) coordinates
    complex*16, intent(out) :: ylm(*) !< array of spherical harmonics length=(lmax+1)**2

    ! local variables
    integer l,m,lm1,lm2
    real*8, parameter :: fourpi=12.566370614359172954d0
    real*8 sn,cs,dx,sum,t1
    ! automatic arrays
    real*8 x(0:lmax)
    complex*16 z(lmax)
    if ((lmax.lt.0).or.(lmax.gt.50)) then
       write(*,*)
       write(*,'("Error(genylm): lmax out of range : ",I8)') lmax
       write(*,*)
       stop
    end if
    ylm(1)=0.28209479177387814347d0
    if (lmax.eq.0) return
    sn=sin(tp(1))
    cs=cos(tp(1))
    ! phase factors exp(i*m*phi)
    do m=1,lmax
       t1=dble(m)*tp(2)
       z(m)=cmplx(cos(t1),sin(t1),8)
    end do
    do l=1,lmax
       if (mod(l,2).eq.0) then
          x(l)=1.d0
       else
          x(l)=-1.d0
       end if
       ! recursion loop
       dx=0.d0
       do m=l,1,-1
          t1=sqrt(dble((l+m)*(l-m+1)))
          x(m-1)=-(sn*dx+dble(2*m)*cs*x(m))/t1
          dx=sn*x(m)*t1
       end do
       ! rescale values and multiply with phase factors
       t1=sn
       sum=0.d0
       do m=1,l
          x(m)=t1*x(m)
          sum=sum+x(m)**2
          t1=t1*sn
       end do
       sum=2.d0*sum+x(0)**2
       t1=sqrt(dble(2*l+1)/(fourpi*sum))
       lm1=l*(l+1)+1
       lm2=lm1
       ylm(lm1)=t1*x(0)
       do m=1,l
          lm1=lm1+1
          lm2=lm2-1
          ylm(lm1)=t1*x(m)*z(m)
          ylm(lm2)=conjg(ylm(lm1))
          if (mod(m,2).ne.0) ylm(lm2)=-ylm(lm2)
       end do
    end do
    return
  end subroutine genylm

  !> Convert the input vector v to spherical coordinates.
  !> v = (r*sin(th)*cos(ph),r*sin(th)*sin(ph),r*cos(th))
  pure module subroutine tosphere(v,r,tp)
    use param, only: pi
    real*8, intent(in) :: v(3) !< input vector
    real*8, intent(out) :: r !< distance
    real*8, intent(out) :: tp(2) !< (theta,phi)

    real*8, parameter :: eps=1.d-14
    real*8 :: t1

    r=sqrt(v(1)**2+v(2)**2+v(3)**2)
    tp = 0d0
    if (r > eps) then
       t1=v(3)/r
       if (t1 >= 1.d0) then
          tp(1)=0.d0
       else if (t1 <= -1.d0) then
          tp(1)=pi
       else
          tp(1)=acos(t1)
       end if
       if ((abs(v(1)) > eps).or.(abs(v(2)) > eps)) then
          tp(2)=atan2(v(2),v(1))
       end if
    end if

  end subroutine tosphere

  !> Calculate the derivatives of f(r)* Ylm. yl contains the list of
  !> spherical harmonics in standard (genylm) order. r is the distance
  !> to the origin, l and m are the angular momentum numbers, c, cp,
  !> and cpp are the value of f(r) and its first and second
  !> derivative. nder = 0: skip the calculation. nder = 1: calculate
  !> gradient. nder = 2: calculate hessian. On output, grad and hess
  !> are the gradient and the hessian of f(r)*Ylm, or zero if
  !> the value of nder is not high enough and they are present.
  module subroutine ylmderiv(yl,r,l,m,c,cp,cpp,nder,grad,hess)
    use tools_io, only: ferror, faterr
    use param, only: half

    complex*16, dimension(:), intent(in) :: yl
    real*8, intent(in) :: r
    integer, intent(in) :: l, m
    real*8, intent(in) :: c, cp, cpp
    integer, intent(in) :: nder
    complex*16, intent(out), optional :: grad(3), hess(6)

    !.Obtains derivatives of f(r) Ylm. See formulas used in notes and
    ! varshalovic.
    complex*16 :: dm, d0, dp
    complex*16 :: d00, dp0, dm0, dmp, dmm, dpp
    real*8 :: lpm,lmm,lpmm1,lpmm2,lpmm3,lpmp1,lpmp2,lpmp3
    real*8 :: lpmp4,lmmm1,lmmm2,lmmm3,lmmp1,lmmp2,lmmp3,lmmp4
    integer :: mm1, mm2, mp1, mp2, lp1, lp2, lm1, lm2
    real*8  :: sqrt2, r1, r2, fcoef1, fcoef2, d1, d2, d3, c1, c2, fden1, fden2
    real*8  :: dcoef1, dcoef2, dcoef3, dden1, dden2, dden3

    integer :: elem
    logical :: good

    ! inline functions ----
    elem(l,m)=l*(l+1)+m+1
    good(l,m)=l.ge.abs(m) .and. l.ge.0
    ! ---------------------

    if (present(grad)) grad = 0d0
    if (present(hess)) hess = 0d0
    if (nder == 0) return

    !.first derivatives
    if (.not.present(grad)) then
       call ferror("ylmderiv","nder > 0 but grad not present",faterr)
    endif
    sqrt2=1d0/sqrt(2d0)
    r1=1d0/r

    fcoef1=(l+1)*r1*c+cp
    fcoef2=   -l*r1*c+cp
    fden1=0d0
    if (l.gt.0) fden1=sqrt((2*l+1d0)*(2*l-1d0))
    fden2=sqrt((2*l+1d0)*(2*l+3d0))
    c1=0d0
    if (l.gt.0) c1=fcoef1/fden1
    c2=fcoef2/fden2

    lm1=l-1
    lp1=l+1
    mm1=m-1
    mp1=m+1
    lm2=l-2
    lp2=l+2
    mm2=m-2
    mp2=m+2

    lpm=dble(l+m)
    lmm=dble(l-m)
    lpmm1=lpm-1d0
    lpmm2=lpm-2d0
    lpmm3=lpm-3d0
    lpmp1=lpm+1d0
    lpmp2=lpm+2d0
    lpmp3=lpm+3d0
    lpmp4=lpm+4d0
    lmmm1=lmm-1d0
    lmmm2=lmm-2d0
    lmmm3=lmm-3d0
    lmmp1=lmm+1d0
    lmmp2=lmm+2d0
    lmmp3=lmm+3d0
    lmmp4=lmm+4d0

    !.first derivatives
    ! follow varshalovich
    dm=(0d0,0d0)
    if (good(lm1,mm1)) dm=dm-sqrt2*sqrt(lpmm1*lpm  )*c1*yl(elem(lm1,mm1))
    if (good(lp1,mm1)) dm=dm+sqrt2*sqrt(lmmp1*lmmp2)*c2*yl(elem(lp1,mm1))

    d0=(0d0,0d0)
    if (good(lm1,m)) d0=d0+      sqrt(lpm*  lmm  )*c1*yl(elem(lm1,m  ))
    if (good(lp1,m)) d0=d0+      sqrt(lmmp1*lpmp1)*c2*yl(elem(lp1,m  ))

    dp=(0d0,0d0)
    if (good(lm1,mp1)) dp=dp-sqrt2*sqrt(lmmm1*lmm  )*c1*yl(elem(lm1,mp1))
    if (good(lp1,mp1)) dp=dp+sqrt2*sqrt(lpmp1*lpmp2)*c2*yl(elem(lp1,mp1))

    grad(1)=sqrt2*(dm-dp)
    grad(2)=(0d0,1d0)*sqrt2*(dm+dp)
    grad(3)=d0
    if (nder == 1) return
    !.End first derivatives

    !.Second derivatives
    if (.not.present(hess)) then
       call ferror("ylmderiv","nder > 1 but hess not present",faterr)
    endif
    r2=r1*r1

    dcoef1=(l*l-1)*r2*c + (2*l+1)*r1*cp +  cpp
    dcoef2=l*(l+1)*r2*c -     2d0*r1*cp -  cpp
    dcoef3=l*(l+2)*r2*c - (2*l+1)*r1*cp +  cpp

    dden1=0d0
    if (l.ge.2) dden1=sqrt((2*l-3d0)*(2*l-1d0)**2*(2*l+1d0))
    dden2=(2*l-1) * (2*l+3)
    dden3=sqrt((2*l+1d0)*(2*l+3d0)**2 *(2*l+5d0))

    d1=0d0
    if (l.ge.2) d1=dcoef1/dden1
    d2=dcoef2/dden2
    d3=dcoef3/dden3

    dm0=(0d0,0d0)
    if (good(lm2,mm1)) dm0=dm0-sqrt2*sqrt(lmm*lpm*lpmm1*lpmm2)*d1*yl(elem(lm2,mm1))
    if (good(l  ,mm1)) dm0=dm0+sqrt2*(2*m-1)*sqrt(lpm*lmmp1)*  d2*yl(elem(l  ,mm1))
    if (good(lp2,mm1)) dm0=dm0+sqrt2*sqrt(lmmp1*lpmp1*lmmp2*lmmp3)*d3*yl(elem(lp2,mm1))

    dp0=(0d0,0d0)
    if (good(lm2,mp1)) dp0=dp0-sqrt2*sqrt(lpm*lmm*lmmm1*lmmm2)*d1*yl(elem(lm2,mp1))
    if (good(l  ,mp1)) dp0=dp0-sqrt2*(2*m+1)*sqrt(lmm*lpmp1)*  d2*yl(elem(l  ,mp1))
    if (good(lp2,mp1)) dp0=dp0+sqrt2*sqrt(lpmp1*lmmp1*lpmp2*lpmp3)*d3*yl(elem(lp2,mp1))

    d00=(0d0,0d0)
    if (good(lm2,m)) d00=d00+sqrt(lmm*lmmm1*lpm*lpmm1)*d1*yl(elem(lm2,m))
    if (good(l,m)) d00=d00-(2*l*l+2*l-2*m*m-1)*d2*yl(elem(l,m))
    if (good(lp2,m)) d00=d00+sqrt(lmmp1*lmmp2*lpmp1*lpmp2)*d3*yl(elem(lp2,m))

    dmm=(0d0,0d0)
    if (good(lm2,mm2)) dmm=dmm+half*sqrt(lpm*lpmm1*lpmm2*lpmm3)*d1*yl(elem(lm2,mm2))
    if (good(l,mm2)) dmm=dmm+sqrt(lmmp1*lmmp2*lpm*lpmm1)*d2*yl(elem(l,mm2))
    if (good(lp2,mm2)) dmm=dmm+half*sqrt(lmmp1*lmmp2*lmmp3*lmmp4)*d3*yl(elem(lp2,mm2))

    dmp=(0d0,0d0)
    if (good(lm2,m)) dmp=dmp+half*sqrt(lpm*lpmm1*lmm*lmmm1)*d1*yl(elem(lm2,m))
    if (good(l,m)) dmp=dmp+(l*l+l+m*m-1)*d2*yl(elem(l,m))
    if (good(lp2,m)) dmp=dmp+half*sqrt(lmmp1*lmmp2*lpmp1*lpmp2)*d3*yl(elem(lp2,m))

    dpp=(0d0,0d0)
    if (good(lm2,mp2)) dpp=dpp+half*sqrt(lmm*lmmm1*lmmm2*lmmm3)*d1*yl(elem(lm2,mp2))
    if (good(l,mp2)) dpp=dpp+sqrt(lpmp1*lpmp2*lmm*lmmm1)*d2*yl(elem(l,mp2))
    if (good(lp2,mp2)) dpp=dpp+half*sqrt(lpmp1*lpmp2*lpmp3*lpmp4)*d3*yl(elem(lp2,mp2))

    hess(1)=          half*(dmm-dmp-dmp+dpp)
    hess(2)=(0d0,1d0)*half*(dmm        -dpp)
    hess(4)=         -half*(dmm+dmp+dmp+dpp)
    hess(6)=d00
    hess(3)=          sqrt2*(dm0-dp0)
    hess(5)=(0d0,1d0)*sqrt2*(dm0+dp0)

  end subroutine ylmderiv

  !> Real combinations of the solid harmonic f(r) Y_lm (Condon-Shortley
  !> Y_lm from genylm in yl) and their derivatives at distance r, for
  !> m >= 0, from the radial function c and its derivatives cp, cpp:
  !> for m = 0, s(1) = f Y_l0 and s(2) = 0; for m > 0, s(1) = sqrt2
  !> Re(f Y_lm) and s(2) = sqrt2 Im(f Y_lm). The real spherical
  !> harmonics S_lm and S_l,-m of the usual conventions are these up
  !> to (-1)^m signs, which the caller applies. grad(:,i) and
  !> hess(:,i) (xx,xy,xz,yy,yz,zz) are the derivatives of s(i), up to
  !> nder. One call to ylmderiv, since f Y_l,-m = (-1)^m conj(f Y_lm).
  module subroutine ylmderiv_real(yl,r,l,m,c,cp,cpp,nder,s,grad,hess)
    complex*16, intent(in) :: yl(:)
    real*8, intent(in) :: r
    integer, intent(in) :: l, m
    real*8, intent(in) :: c, cp, cpp
    integer, intent(in) :: nder
    real*8, intent(out) :: s(2)
    real*8, intent(out), optional :: grad(3,2), hess(6,2)

    complex*16 :: y, g(3), hh(6)
    real*8 :: fac

    real*8, parameter :: sqrt2 = sqrt(2d0)

    y = c * yl(l*(l+1)+m+1)
    call ylmderiv(yl,r,l,m,c,cp,cpp,nder,g,hh)
    fac = sqrt2
    if (m == 0) fac = 1d0
    s(1) = fac * real(y,8)
    s(2) = fac * aimag(y)
    if (present(grad)) then
       grad(:,1) = fac * real(g,8)
       grad(:,2) = fac * aimag(g)
    end if
    if (present(hess)) then
       hess(:,1) = fac * real(hh,8)
       hess(:,2) = fac * aimag(hh)
    end if

  end subroutine ylmderiv_real

  !> Given the value of a function (rlm) on an exponential grid defined
  !> by r_i = a * exp((i-1)*b), calculate the interpolated value (rho)
  !> and the first (rho1) and second (rho2) derivative at the
  !> distance r0. Only calculate derivatives up to nder (returns 0
  !> for the other derivatives if present).
  pure module subroutine radial_derivs(rlm,a,b,r0,nder,rho,rho1,rho2)
    real*8, dimension(:), intent(in) :: rlm
    integer, intent(in) :: nder
    real*8, intent(in) :: r0
    real*8, intent(in) :: a, b
    real*8, intent(out) :: rho
    real*8, intent(out), optional :: rho1, rho2

    ! radial grid derivation formulas
    integer, parameter :: noef(6,3) = reshape((/&
       0,  1,  2,  3,  4,  5,&
       -2, -1,  0,  1,  2,  3,&
       -5, -4, -3, -2, -1,  0/),shape(noef)) !< Node offsets for 6-point derivation formulas.
    real*8, parameter :: coef1(6,3) = reshape((/&
       -274,  600, -600,  400,  -150,  24,&
       6,  -60,  -40,  120,   -30,   4,&
       -24, 150, -400,  600,  -600, 274 /),shape(coef1)) !< Coefficients for first derivative.
    real*8, parameter :: coef2(6,3) = reshape((/&
       225, -770,  1070,  -780,   305,   -50,&
       -5,   80,  -150,    80,    -5,     0,&
       -50,  305,  -780 ,  1070,  -770,   225/),shape(coef2)) !< Coefficients for second derivative.
    real*8, parameter :: fac1=1d0/120d0 !< Prefactor for first derivative.
    real*8, parameter :: fac2=2d0/120d0 !< Prefactor for second derivative.

    integer :: ir, temp_ir
    integer :: nr
    real*8 :: r, rn, rrlm(4,0:2)
    real*8, dimension(4,4) :: x1dr12
    integer :: i, j
    integer :: ii, jj, ic
    real*8, dimension(4) :: r1, dr1
    real*8 :: prod

    rho = 0d0
    if (present(rho1)) rho1 = 0d0
    if (present(rho2)) rho2 = 0d0

    nr = size(rlm)
    rn = a * exp(real(nr-1,8) * b)
    r = max(r0,a)
    if (r >= rn) return
    ir = min(max(floor(log(r / a) / b + 1),1),nr)

    ! careful with grid limits.
    if (ir <= 2) then
       temp_ir = 2
    else if (ir >= (nr - 2)) then
       temp_ir = nr - 2
    else
       temp_ir = ir
    end if

    rrlm(:,0) = rlm(temp_ir-1:temp_ir+2)
    x1dr12 = 0d0
    do i = 1, 4
       ! calculate factors and distances
       ii = temp_ir - 2 + i
       r1(i) = a*exp((ii-1)*b)
       dr1(i) = r - r1(i)
       do j = 1, i-1
          x1dr12(i,j) = 1.d0 / (r1(i) - r1(j))
          x1dr12(j,i) = -x1dr12(i,j)
       end do
       if (nder <= 0) cycle

       ! first and second derivative coefficients
       if (ii <= 2) then
          ic = 1
       else if ( ii >= (nr-2)) then
          ic = 3
       else
          ic = 2
       end if
       rrlm(i,1:2) = 0d0
       do j = 1, 6
          jj = ii + noef(j,ic)
          rrlm(i,1) = rrlm(i,1) + coef1(j,ic) * rlm(jj)
          if (nder <= 1) cycle
          rrlm(i,2) = rrlm(i,2) + coef2(j,ic) * rlm(jj)
       end do
       rrlm(i,1) = rrlm(i,1) * fac1
       if (nder <= 1) cycle
       rrlm(i,2) = rrlm(i,2) * fac2
    end do

    ! interpolate, lagrange 3rd order, 4 nodes
    rho = 0.d0
    if (nder >= 1) rho1 = 0.d0
    if (nder >= 2) rho2 = 0.d0
    do i = 1, 4
       prod = 1.d0
       do j = 1 ,4
          if (i == j) then
             cycle
          end if
          prod = prod * dr1(j) * x1dr12(i,j)
       end do
       rho = rho + rrlm(i,0) * prod
       if (nder <= 0) cycle
       rho1 = rho1 + rrlm(i,1) * prod
       if (nder <= 1) cycle
       rho2 = rho2 + rrlm(i,2) * prod
    end do

    if (nder >= 2) rho2 = rho2 / (b * r)**2 - rho1 / b / r**2
    if (nder >= 1) rho1 = rho1 / b / r

  end subroutine radial_derivs

  !> Compute x**i assuming that the value is:
  !>   (a) x**0 = 1D0  no matter what x is.
  !>   (b) 0D0**I = 0D0  for any I<>0.
  !>   (c) X**I  otherwise.
  pure module function ep(x,i)
    integer, intent(in) :: i !< Exponent
    real*8, intent(in) ::  x !< Base
    real*8 :: ep

    if (i.eq.0) then
       ep=1d0
    else if (x.eq.0d0) then
       ep=0d0
    else
       ep=x**i
    endif
    return
  end function ep

  !> Compute the greatest common divisor of an array of num integers (n).
  pure module function gcdn(n,num)
    integer, intent(in) :: n(num)
    integer, intent(in) :: num
    integer :: gcdn

    integer :: i

    gcdn = 0
    if (num <= 0) return
    if (num == 1) then
       gcdn = n(1)
       return
    end if

    gcdn = gcd2(n(1),n(2))
    do i = 3, num
       gcdn = gcd2(gcdn,n(i))
    end do

  end function gcdn

  !> Compute greatest common divisor of two integers.
  pure module function gcd2(m,n)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer :: gcd2

    integer :: mhi, mlo, q

    gcd2 = 1
    if (m == 0) then
       gcd2 = n
       return
    elseif (n == 0) then
       gcd2 = m
       return
    end if

    mhi = max(m,n)
    mlo = min(m,n)
    do while (.true.)
       q = mod(mhi,mlo)
       if (q == 0) exit
       mhi = mlo
       mlo = q
    end do
    gcd2 = mlo

  end function gcd2

  !> Compute the least common multiple of an array of num integers (n).
  pure module function lcmn(n,num)
    integer, intent(in) :: n(num)
    integer, intent(in) :: num
    integer :: lcmn

    integer :: i

    lcmn = 0
    if (num <= 0) return
    if (num == 1) then
       lcmn = n(1)
       return
    end if

    lcmn = lcm2(n(1),n(2))
    do i = 3, num
       lcmn = lcm2(lcmn,n(i))
    end do

  end function lcmn

  !> Compute the least common multiple of two integers.
  pure module function lcm2(m,n)
    integer, intent(in) :: m, n
    integer :: lcm2

    lcm2 = m * (n / gcd2(m,n))

  end function lcm2

  !> Compute the greatest common divisor of an array of num integers (n).
  !> integer*8 version.
  pure module function gcdn_i8(n,num)
    integer*8, intent(in) :: n(num)
    integer, intent(in) :: num
    integer*8 :: gcdn_i8

    integer :: i

    gcdn_i8 = 0
    if (num <= 0) return
    if (num == 1) then
       gcdn_i8 = n(1)
       return
    end if

    gcdn_i8 = gcd2_i8(n(1),n(2))
    do i = 3, num
       gcdn_i8 = gcd2_i8(gcdn_i8,n(i))
    end do

  end function gcdn_i8

  !> Compute greatest common divisor of two integers.  integer*8
  !> version.
  pure module function gcd2_i8(m,n)
    integer*8, intent(in) :: m
    integer*8, intent(in) :: n
    integer*8 :: gcd2_i8

    integer*8 :: mhi, mlo, q

    gcd2_i8 = 1

    mhi = max(m,n)
    mlo = min(m,n)
    do while (.true.)
       q = mod(mhi,mlo)
       if (q == 0) exit
       mhi = mlo
       mlo = q
    end do
    gcd2_i8 = mlo

  end function gcd2_i8

  !> Compute the least common multiple of an array of num integers
  !> (n).  integer*8 version.
  pure module function lcmn_i8(n,num)
    integer*8, intent(in) :: n(num)
    integer, intent(in) :: num
    integer*8 :: lcmn_i8

    integer :: i

    lcmn_i8 = 0
    if (num <= 0) return
    if (num == 1) then
       lcmn_i8 = n(1)
       return
    end if

    lcmn_i8 = lcm2_i8(n(1),n(2))
    do i = 3, num
       lcmn_i8 = lcm2_i8(lcmn_i8,n(i))
    end do

  end function lcmn_i8

  !> Compute the least common multiple of two integers.  integer*8
  !> version.
  pure module function lcm2_i8(m,n)
    integer*8, intent(in) :: m, n
    integer*8 :: lcm2_i8

    lcm2_i8 = m * (n / gcd2_i8(m,n))

  end function lcm2_i8

  !> Find a rational number q/r that approximates x0 to within eps (r > 0).
  pure module subroutine rational_approx(x0,q,r,eps)
    real*8, intent(in) :: x0
    integer*8, intent(out):: q, r
    real*8, intent(in) :: eps

    real*8 :: x, diff, qr
    integer*8 :: nx, a, b, c, d

    ! convert to 0->1
    nx = floor(x0)
    x = x0 - nx

    ! set a and b and check if x0 is an integer
    a = 0
    b = 1
    diff = abs(real(a,8)/real(b,8) - x)
    if (diff < eps) then
       q = a
       r = b
       goto 999
    end if

    ! set c and d and check if x0 is an integer
    c = 1
    d = 1
    diff = abs(real(c,8)/real(d,8) - x)
    if (diff < eps) then
       q = c
       r = d
       goto 999
    end if

    ! bisect the fraction: a/b < (a+c)/(b+d) < c/d
    do while (.true.)
       q = a+c
       r = b+d

       qr = real(q,8) / real(r,8)
       diff = abs(qr - x)
       if (diff < eps) exit

       if (x > qr) then
          a = q
          b = r
       else
          c = q
          d = r
       end if
    end do

    ! recover the original value
999 continue
    q = r * nx + q

    return

  end subroutine rational_approx

  !> Find the lattice vector corresponding to the input real vector
  !> x0. If allowr is .true. yy can be either in x0 or -x0 direction,
  !> and the routine chooses the one with fewer minus signs.
  module function lattice_direction(x0,allowr) result(yy)
    real*8, intent(in) :: x0(3)
    logical, intent(in) :: allowr
    integer :: yy(3)

    integer*8 :: q(3), r(3), dl
    integer :: i, miny, nminus, nplus

    do i = 1, 3
       call rational_approx(x0(i),q(i),r(i),1d-5)
    end do
    dl = lcm(r,3)

    do i = 1, 3
       yy(i) = int(q(i) * (dl / r(i)),4)
    end do

    miny = maxval(abs(yy))
    do i = 1, 3
       if (yy(i) /= 0) then
          miny = min(miny,abs(yy(i)))
       end if
    end do
    yy = yy / miny

    if (allowr) then
       nminus = count(yy < 0)
       nplus = count(yy > 0)
       if (nminus > nplus) yy = - yy
    end if

  end function lattice_direction

  !> Find the eigenvectors and eigenvalues of a real nxn Hermitian
  !> matrix, mat. The eigenvectors are stored column-wise in mat.  The
  !> eigenvalues, in ascending order, are returned in eval. If ier is
  !> present, return the LAPACK error code in it instead of aborting
  !> when the diagonalization fails.
  module subroutine eigherm(mat,n0,eval,ier,vectors)
    use tools_io, only: ferror, faterr
    integer, intent(in) :: n0
    complex*16, intent(inout) :: mat(n0,n0)
    real*8, intent(out) :: eval(n0)
    integer, intent(out), optional :: ier
    logical, intent(in), optional :: vectors

    complex*16 :: onework(1)
    integer :: lwork, info, n
    character*1 :: jobz
    complex*16, allocatable :: work(:)
    real*8, allocatable :: rwork(:)

    ! eigenvectors are returned in mat unless vectors is .false., which
    ! is considerably cheaper when only the eigenvalues are wanted
    jobz = 'V'
    if (present(vectors)) then
       if (.not.vectors) jobz = 'N'
    end if

    if (present(ier)) ier = 0
    n = n0
    lwork = -1
    allocate(rwork(max(1,3*n-2)))
    call zheev(jobz,'U',n,mat,n,eval,onework,lwork,rwork,info)
    if (info /= 0) then
       if (present(ier)) then
          ier = info
          return
       end if
       call ferror('eigherm','Error in diagonalization',faterr)
    end if
    lwork = nint(real(onework(1),8))
    allocate(work(lwork))
    call zheev(jobz,'U',n,mat,n,eval,work,lwork,rwork,info)
    if (info /= 0) then
       if (present(ier)) then
          ier = info
          return
       end if
       call ferror('eigherm','Error in diagonalization',faterr)
    end if
    deallocate(work,rwork)

  end subroutine eigherm

  !> Find the eigenvectors and eigenvalues of a real nxn symmetric
  !> matrix, mat. The eigenvectors are stored column-wise in mat.
  !> The eigenvalues, in ascending order, are returned in eval.
  module subroutine eigsym(mat,n0,eval,ier)
    use tools_io, only: ferror, faterr
    integer, intent(in) :: n0
    real*8, intent(inout) :: mat(n0,n0)
    real*8, intent(out) :: eval(n0)
    integer, intent(out), optional :: ier

    real*8 :: onework(1)
    integer :: lwork, info, n
    real*8, allocatable :: work(:)

    if (present(ier)) ier = 0
    n = n0
    lwork = -1
    call dsyev('V','U',n,mat,n,eval,onework,lwork,info)
    if (info /= 0) then
       if (present(ier)) then
          ier = info
          return
       end if
       call ferror('eigsym','Error in diagonalization',faterr)
    end if
    lwork = nint(onework(1))
    allocate(work(lwork))
    call dsyev('V','U',n,mat,n,eval,work,lwork,info)
    if (info /= 0) then
       if (present(ier)) then
          ier = info
          return
       end if
       call ferror('eigsym','Error in diagonalization',faterr)
    end if
    deallocate(work)

  end subroutine eigsym

  !> Find the eigenvectors and eigenvalues of a real n0xn0 matrix.  The
  !> eigenvectors are stored column-wise in mat, and the real and
  !> complex parts of the eigenvalues are given in eval and evali,
  !> respectively. Complex conjugates appear adjacent. If j and j+1
  !> form a conjugate pair, the eigenvectors are:
  !>   mat(:,j) + i * mat(:,j+1)
  !>   mat(:,j) - i * mat(:,j+1)
  module subroutine eig(mat,n0,eval,evali,ier)
    use tools_io, only: ferror, faterr
    integer, intent(in) :: n0
    real*8, intent(inout) :: mat(n0,n0)
    real*8, intent(out) :: eval(n0)
    real*8, intent(out) :: evali(n0)
    integer, intent(out), optional :: ier

    real*8 :: onework(1)
    real*8, allocatable :: ares(:,:), work(:)
    integer :: lwork, info, n

    if (present(ier)) ier = 0
    n = n0
    allocate(ares(n,n))
    lwork = -1
    call dgeev('N','V',n,mat,n,eval,evali,ares,n,ares,n,onework,lwork,info)
    lwork = nint(onework(1))
    allocate(work(lwork))
    call dgeev('N','V',n,mat,n,eval,evali,ares,n,ares,n,work,lwork,info)
    if (info /= 0) then
       if (present(ier)) then
          ier = info
          return
       end if
       call ferror('eig','Error in diagonalization',faterr)
    end if
    mat = ares
    deallocate(work,ares)

  end subroutine eig

  !> Given the symmetric matrix mat, diagonalize it and calculate its
  !> rank (r) and signature (s). Return the eigenvectors in mat and
  !> the eigenvalues in ehess. Use the threshold eps to determine if an
  !> eigenvalue is zero.
  module subroutine rsindex(mat,ehess,r,s,eps)
    use tools_io, only: ferror, faterr
    real*8, intent(inout)  :: mat(3,3)
    real*8, intent(out) :: ehess(3)
    integer, intent(out) :: r, s
    real*8, intent(in) :: eps

    integer :: nhplus, nhminus, i, ier

    call eigsym(mat,3,ehess,ier)
    if (ier /= 0) &
       call ferror('rsindex','Error in diagonalization',faterr)

    nhplus = 0
    nhminus = 0
    do i = 1, 3
       if (ehess(i) > eps) nhplus = nhplus+1
       if (ehess(i) < -eps) nhminus = nhminus+1
    end do
    r = nhplus+nhminus
    s = nhplus-nhminus

  end subroutine rsindex

  !> Cross product of two 3-vectors
  pure module function cross(v1,v2) result (vx)
    real*8, intent(in) :: v1(3) !< First vector
    real*8, intent(in) :: v2(3) !< Second vector
    real*8 :: vx(3)

    vx(1) = + v1(2)*v2(3) - v1(3)*v2(2)
    vx(2) = - v1(1)*v2(3) + v1(3)*v2(1)
    vx(3) = + v1(1)*v2(2) - v1(2)*v2(1)

  end function cross

  !> Unit vector perpendicular to the nonzero vector v.
  pure module function perpendicular(v) result(u)
    real*8, intent(in) :: v(3)
    real*8 :: u(3)

    if (abs(v(1)) < 0.9d0 * norm2(v)) then
       u = cross(v,(/1d0,0d0,0d0/))
    else
       u = cross(v,(/0d0,1d0,0d0/))
    end if
    u = u / norm2(u)

  end function perpendicular

  !> Cross product of two 3-vectors, C float version
  pure module function cross_cfloat(v1,v2) result (vx)
    use iso_c_binding, only: c_float
    real(c_float), intent(in) :: v1(3) !< First vector
    real(c_float), intent(in) :: v2(3) !< Second vector
    real(c_float) :: vx(3)

    vx(1) = + v1(2)*v2(3) - v1(3)*v2(2)
    vx(2) = - v1(1)*v2(3) + v1(3)*v2(1)
    vx(3) = + v1(1)*v2(2) - v1(2)*v2(1)

  end function cross_cfloat

  !> Mixed product of three 3-vectors
  pure module function mixed(v1,v2,v3)
    real*8, intent(in) :: v1(3) !< First vector
    real*8, intent(in) :: v2(3) !< Second vector
    real*8, intent(in) :: v3(3) !< Third vector
    real*8 :: mixed

    mixed = v1(1)*v2(2)*v3(3) - v1(1)*v2(3)*v3(2) - &
            v1(2)*v2(1)*v3(3) + v1(2)*v2(3)*v3(1) + &
            v1(3)*v2(1)*v3(2) - v1(3)*v2(2)*v3(1)

  end function mixed

  !> Norm-2 of a 3x3 matrix
  module function mnorm2(a)
    use tools_io, only: ferror, faterr
    real*8, intent(in) :: a(3,3)
    real*8 :: mnorm2

    real*8 :: b(3,3), eval(3)
    integer :: ier

    b = matmul(transpose(a),a)
    call eigsym(b,3,eval,ier)
    if (ier /= 0) &
       call ferror('mnorm2','Error in diagonalization',faterr)
    mnorm2 = sqrt(maxval(eval))

  end function mnorm2

  !> Determinant of a real 3x3 symmetric matrix
  pure module function det3sym(m)
    real*8, intent(in) :: m(3,3) !< Input matrix
    real*8 :: det3sym

    det3sym = m(1,1) * m(2,2) * m(3,3) + &
       2d0 * m(1,2) * m(2,3) * m(1,3) - &
       m(1,3) * m(1,3) * m(2,2) - &
       m(2,3) * m(2,3) * m(1,1) - &
       m(1,2) * m(1,2) * m(3,3)

  end function det3sym

  !> Determinant of a real 3x3 matrix
  pure module function det3(m)
    real*8, intent(in) :: m(3,3) !< Input matrix
    real*8 :: det3

    det3 = m(1,1) * (m(2,2) * m(3,3) - m(2,3) * m(3,2)) + &
       m(1,2) * (m(2,3) * m(3,1) - m(2,1) * m(3,3)) + &
       m(1,3) * (m(2,1) * m(3,2) - m(2,2) * m(3,1))

  end function det3

  !> Determinant of a 3x3 integer matrix, in exact integer arithmetic.
  pure module function idet3(m)
    integer, intent(in) :: m(3,3) !< Input matrix
    integer :: idet3

    idet3 = m(1,1) * (m(2,2) * m(3,3) - m(2,3) * m(3,2)) + &
       m(1,2) * (m(2,3) * m(3,1) - m(2,1) * m(3,3)) + &
       m(1,3) * (m(2,1) * m(3,2) - m(2,2) * m(3,1))

  end function idet3

  !> Adjugate of a 3x3 integer matrix: m * iadj3(m) = idet3(m) * identity.
  pure module function iadj3(m) result(adj)
    integer, intent(in) :: m(3,3) !< Input matrix
    integer :: adj(3,3)

    adj(1,1) = m(2,2)*m(3,3) - m(2,3)*m(3,2)
    adj(1,2) = m(1,3)*m(3,2) - m(1,2)*m(3,3)
    adj(1,3) = m(1,2)*m(2,3) - m(1,3)*m(2,2)
    adj(2,1) = m(2,3)*m(3,1) - m(2,1)*m(3,3)
    adj(2,2) = m(1,1)*m(3,3) - m(1,3)*m(3,1)
    adj(2,3) = m(1,3)*m(2,1) - m(1,1)*m(2,3)
    adj(3,1) = m(2,1)*m(3,2) - m(2,2)*m(3,1)
    adj(3,2) = m(1,2)*m(3,1) - m(1,1)*m(3,2)
    adj(3,3) = m(1,1)*m(2,2) - m(1,2)*m(2,1)

  end function iadj3

  !> Invert an nxn double general matrix. Uses LAPACK. If ier = 0, no
  !> error; otherwise, ier contains the LAPACK error code.
  module subroutine matinv(m,n0,ier)
    integer, intent(in) :: n0
    real*8, intent(inout) :: m(n0,n0)
    integer, intent(out), optional :: ier

    integer :: lwork
    real*8 :: onework(1)
    real*8, allocatable :: work(:)
    integer :: ipiv(n0), info, n

    n = n0
    ! LU factorization
    call dgetrf(n,n,m,n,ipiv,info)
    if (info /= 0) goto 999

    ! allocate work space for inverse
    lwork = -1
    call dgetri(n,m,n,ipiv,onework,lwork,info)
    if (info /= 0) goto 999
    lwork = nint(onework(1))
    allocate(work(lwork))

    ! calculate the inverse
    call dgetri(n,m,n,ipiv,work,lwork,info)
    if (info /= 0) goto 999
    deallocate(work)
    if (present(ier)) ier = 0

    return
999 continue
    if (present(ier)) ier = info

  end subroutine matinv

  !> Invert an nxn real(c_float) general matrix. Uses LAPACK. If ier =
  !> 0, no error; otherwise, ier contains the LAPACK error code.
  module subroutine matinv_cfloat(m,n0,ier)
    use iso_c_binding, only: c_float
    integer, intent(in) :: n0
    real(c_float), intent(inout) :: m(n0,n0)
    integer, intent(out), optional :: ier

    integer :: lwork
    real(c_float) :: onework(1)
    real(c_float), allocatable :: work(:)
    integer :: ipiv(n0), info, n

    n = n0
    ! LU factorization
    call sgetrf(n,n,m,n,ipiv,info)
    if (info /= 0) goto 999

    ! allocate work space for inverse
    lwork = -1
    call sgetri(n,m,n,ipiv,onework,lwork,info)
    if (info /= 0) goto 999
    lwork = nint(onework(1))
    allocate(work(lwork))

    ! calculate the inverse
    call sgetri(n,m,n,ipiv,work,lwork,info)
    if (info /= 0) goto 999
    deallocate(work)
    if (present(ier)) ier = 0

    return
999 continue
    if (present(ier)) ier = info

  end subroutine matinv_cfloat

  !> Invert an nxn real symmetric matrix. Uses LAPACK. If ier = 0, no
  !> error; otherwise, ier contains the LAPACK error code.
  module subroutine matinvsym(m,n0,ier)
    integer, intent(in) :: n0
    real*8, intent(inout) :: m(n0,n0)
    integer, intent(out), optional :: ier

    integer :: lwork
    real*8, allocatable :: work(:)
    real*8 :: onework(1)
    integer :: ipiv(n0), n
    integer :: i, j, info

    n = n0
    ! allocate work space for LDL^T factorization
    lwork = -1
    call dsytrf('L',n,m,n,ipiv,onework,lwork,info)
    if (info /= 0) goto 999
    lwork = nint(onework(1))
    allocate(work(lwork))

    ! LDL^T factorization
    call dsytrf('L',n,m,n,ipiv,work,lwork,info)
    if (info /= 0) goto 999

    ! calculate the inverse
    call dsytri('L',n,m,n,ipiv,work,info)
    if (info /= 0) goto 999

    ! propagate to the rest of the matrix
    deallocate(work)
    do i = 1, n
       do j = i+1, n
          m(i,j) = m(j,i)
       end do
    end do
    if (present(ier)) ier = 0

    return
999 continue
    if (present(ier)) ier = info

  end subroutine matinvsym

  !> Scale or extend the plane defined by points x0, x1, x2 (Cartesian)
  !> with scale factors sxi, syi (default: 1) and extend factors
  !> zx0i, zx1i in the x direction (default: 0) and zy0i, zy1i in the
  !> y direction (default: 0).
  module subroutine plane_scale_extend(x0,x1,x2,sxi,syi,zx0i,zx1i,zy0i,zy1i)
    use tools_io, only: ferror, faterr
    use param, only: VSMALL
    real*8, intent(inout) :: x0(3), x1(3), x2(3)
    real*8, intent(in), optional :: sxi, syi, zx0i, zx1i, zy0i, zy1i

    real*8 :: sx, sy, zx0, zx1, zy0, zy1
    real*8 :: ax(3), ay(3), ax0(3), ax1(3), ay0(3), ay1(3), dx, dy

    sx = 1d0
    sy = 1d0
    zx0 = 0d0
    zx1 = 0d0
    zy0 = 0d0
    zy1 = 0d0
    if (present(sxi)) sx = sxi
    if (present(syi)) sy = syi
    if (present(zx0i)) zx0 = zx0i
    if (present(zx1i)) zx1 = zx1i
    if (present(zy0i)) zy0 = zy0i
    if (present(zy1i)) zy1 = zy1i

    ax = (x1-x0)
    ay = (x2-x0)
    dx = norm2(ax)
    dy = norm2(ay)
    if (dx < VSMALL .or. dy < VSMALL) &
       call ferror('plane_scale_extend','zero-area plane',faterr)

    ax0 = -(ax/dx) * (0.5d0 * (sx-1d0) * dx + zx0)
    ax1 =  (ax/dx) * (0.5d0 * (sx-1d0) * dx + zx1)
    ay0 = -(ay/dy) * (0.5d0 * (sy-1d0) * dy + zy0)
    ay1 =  (ay/dy) * (0.5d0 * (sy-1d0) * dy + zy1)

    x0 = x0 + ax0 + ay0
    x1 = x1 + ax1 + ay0
    x2 = x2 + ax0 + ay1

  end subroutine plane_scale_extend

  !> Best-fit plane of a set of n points x(3,n). Returns the centroid (xcen),
  !> the unit normal to the least-squares plane (xnor; the eigenvector of the
  !> point covariance matrix with the smallest eigenvalue), and optionally the
  !> maximum out-of-plane deviation (dev). The sign of xnor is arbitrary. If no
  !> plane is defined (n < 3, or all points coincident) xnor is returned as
  !> zero; for collinear points the normal is an arbitrary unit vector
  !> perpendicular to the line.
  module subroutine plane_from_points(x,n,xcen,xnor,dev)
    integer, intent(in) :: n
    real*8, intent(in) :: x(3,n)
    real*8, intent(out) :: xcen(3)
    real*8, intent(out) :: xnor(3)
    real*8, intent(out), optional :: dev

    integer :: k, ier_
    real*8 :: cov(3,3), eval(3), d(3), dd

    xcen = 0d0
    xnor = 0d0
    if (present(dev)) dev = 0d0
    if (n < 1) return

    ! centroid
    do k = 1, n
       xcen = xcen + x(:,k)
    end do
    xcen = xcen / real(n,8)
    if (n < 3) return

    ! covariance matrix of the centered points
    cov = 0d0
    do k = 1, n
       d = x(:,k) - xcen
       cov(1,1) = cov(1,1) + d(1)*d(1)
       cov(2,2) = cov(2,2) + d(2)*d(2)
       cov(3,3) = cov(3,3) + d(3)*d(3)
       cov(1,2) = cov(1,2) + d(1)*d(2)
       cov(1,3) = cov(1,3) + d(1)*d(3)
       cov(2,3) = cov(2,3) + d(2)*d(3)
    end do
    cov(2,1) = cov(1,2)
    cov(3,1) = cov(1,3)
    cov(3,2) = cov(2,3)
    if (sum(abs((/cov(1,1),cov(2,2),cov(3,3)/))) < 1d-20) return ! all points coincident

    ! the normal is the eigenvector with the smallest eigenvalue (eigsym
    ! returns ascending eigenvalues, eigenvectors in the columns)
    ! a failed diagonalization takes the same route as a degenerate point
    ! set: return the zero normal, which every caller already tests for
    call eigsym(cov,3,eval,ier_)
    if (ier_ /= 0) return
    xnor = cov(:,1)
    dd = norm2(xnor)
    if (dd < 1d-10) then
       xnor = 0d0
       return
    end if
    xnor = xnor / dd

    ! maximum out-of-plane deviation
    if (present(dev)) then
       do k = 1, n
          dev = max(dev,abs(dot_product(x(:,k)-xcen,xnor)))
       end do
    end if

  end subroutine plane_from_points

  !> This routine selects particular contour values (ziso(1:niso))
  !> based on the given selection scheme (niso_type). fmax and fmin
  !> are the maximum and minimum values of the field.
  pure module subroutine assign_ziso(niso_type,niso,ziso,fmin,fmax)
    use param, only: pi
    integer, intent(in) :: niso_type
    integer, intent(inout) :: niso
    real*8, allocatable, intent(inout) :: ziso(:)
    real*8, intent(in) :: fmin, fmax

    real*8 :: ffmin, ffmax, delta
    integer :: i
    integer :: nhalf
    real*8, parameter :: eps = 1d-12

    if (niso_type == niso_manual) then
       ! niso/ziso already given in input
    elseif (niso_type == niso_lin) then
       ! linear range
       if (allocated(ziso)) deallocate(ziso)
       allocate(ziso(niso))
       do i = 1, niso
          ziso(i) = fmin + real(i-1,8) * (fmax - fmin) / real(max(niso-1,1),8)
       end do
    elseif (niso_type == niso_log) then
       if (allocated(ziso)) deallocate(ziso)

       ! logarithmic range
       if (fmin < -eps) then
          ! negative contours
          ffmin = log(eps)
          ffmax = log(-fmin)
          nhalf = max(niso / 2,2)
          niso = 2 * nhalf + 1
          allocate(ziso(niso))
          delta = (ffmax-ffmin) / (nhalf-1)
          do i = 1, nhalf
             ziso(i) = -exp(ffmin+(nhalf-i)*delta)
          enddo

          ! zero
          ziso(nhalf+1) = 0d0

          ! positive contours
          ffmin = log(eps)
          ffmax = log(max(fmax,eps))
          delta = (ffmax-ffmin) / (nhalf-1)
          do i = 1, nhalf
             ziso(nhalf+1+i) = exp(ffmin+(i-1)*delta)
          enddo
       else
          ! positive contours
          allocate(ziso(niso))
          ffmin = log(max(fmin,eps))
          ffmax = log(max(abs(fmax),eps))
          delta = (ffmax-ffmin)/max(niso-1,1)
          do i = 1, niso
             ziso(i)=exp(ffmin+(i-1)*delta)
          enddo
       endif
    elseif (niso_type == niso_atan) then
       ! arctangent mapping
       if (allocated(ziso)) deallocate(ziso)
       allocate(ziso(niso))
       ffmin = 2d0/pi*atan(fmin)
       ffmax = 2d0/pi*atan(fmax)
       delta = (ffmax-ffmin)/max(niso-1,1)
       do i = 1, niso
          ziso(i) = tan(pi*(ffmin+(i-1)*delta)/2d0)
       enddo
    elseif (niso_type == niso_bader) then
       ! bader
       if (fmin < -eps) then
          niso = 40
       else
          niso = 20
       end if
       if (allocated(ziso)) deallocate(ziso)
       allocate(ziso(niso))
       ziso(1) = 1.d-3
       ziso(2) = 2.d-3
       ziso(3) = 4.d-3
       ziso(4) = 8.d-3
       ziso(5) = 1.d-2
       ziso(6) = 2.d-2
       ziso(7) = 4.d-2
       ziso(8) = 8.d-2
       ziso(9) = 1.d-1
       ziso(10)= 2.d-1
       ziso(11)= 4.d-1
       ziso(12)= 8.d-1
       ziso(13)= 1.d0
       ziso(14)= 2.d0
       ziso(15)= 4.d0
       ziso(16)= 8.d0
       ziso(17)= 1.d1
       ziso(18)= 2.d1
       ziso(19)= 4.d1
       ziso(20)= 8.d1
       if (fmin < -eps) then
          ziso(21:40) = ziso(1:20)
          ziso(1) = -8.d1
          ziso(2) = -4.d1
          ziso(3) = -2.d1
          ziso(4) = -1.d1
          ziso(5) = -8.d0
          ziso(6) = -4.d0
          ziso(7) = -2.d0
          ziso(8) = -1.d0
          ziso(9) = -8.d-1
          ziso(10)= -4.d-1
          ziso(11)= -2.d-1
          ziso(12)= -1.d-1
          ziso(13)= -8.d-2
          ziso(14)= -4.d-2
          ziso(15)= -2.d-2
          ziso(16)= -1.d-2
          ziso(17)= -8.d-3
          ziso(18)= -4.d-3
          ziso(19)= -2.d-3
          ziso(20)= -1.d-3
       end if
    end if

  end subroutine assign_ziso

  !> Generate the combination of n objects taken p at a time that
  !> corresponds to a given index in the lexicographic order. Buckles
  !> and Lybanon's algorithm (toms/515, B.P. Buckles and M.  Lybanon,
  !> ACM TOMS 3 (1977) 180-182).
  pure module subroutine comb(n, p, l, c)
    integer, intent(in) :: n, p, l
    integer, intent(out) :: c(p)

    ! THIS SUBROUTINE FINDS THE COMBINATION SET OF N THINGS
    ! TAKEN P AT A TIME FOR A GIVEN LEXICOGRAPHICAL INDEX.
    ! N - NUMBER OF THINGS IN THE SET
    ! P - NUMBER OF THINGS IN EACH COMBINATION
    ! L - LEXICOGRAPHICAL INDEX OF COMBINATION SOUGHT
    ! C - OUTPUT ARRAY CONTAINING THE COMBINATION SET
    ! THE FOLLOWING RELATIONSHIPS MUST EXIST AMONG THE INPUT
    ! VARIABLES.  L MUST BE GREATER THAN OR EQUAL TO 1 AND LESS
    ! THAN OR EQUAL TO THE MAXIMUM LEXICOGRAPHICAL INDEX.
    ! P MUST BE LESS THAN OR EQUAL TO N AND GREATER THAN ZERO.
    INTEGER K, R, P1, I

    ! SPECIAL CASE CODE IF P = 1
    if (p <= 1) then
       C(1) = L
       return
    endif

    ! INITIALIZE LOWER BOUND INDEX AT ZERO
    K = 0
    ! LOOP TO SELECT ELEMENTS IN ASCENDING ORDER
    P1 = P - 1
    C(1) = 0
    do I=1,P1
       ! SET LOWER BOUND ELEMENT NUMBER FOR NEXT ELEMENT VALUE
       if (I.NE.1) C(I) = C(I-1)
       ! LOOP TO CHECK VALIDITY OF EACH ELEMENT VALUE
       do while (k < l)
          C(I) = C(I) + 1
          R = nchoosek(N-C(I),P-I)
          K = K + R
       end do
       K = K - R
    end do
    C(P) = C(P1) + L - K

  end subroutine comb

  !> Returns m choose n. Same source as comb.
  pure module function nchoosek(M, N)
    integer, intent(in) :: m, n
    integer :: nchoosek

    ! ACM ALGORITHM 160 TRANSLATED TO FORTRAN.  CALCULATES THE
    ! NUMBER OF COMBINATIONS OF M THINGS TAKEN N AT A TIME.
    INTEGER P, I, N1, R
    N1 = N
    P = M - N1
    IF (N1 < P) then
       P = N1
       N1 = M - P
    end IF
    R = N1 + 1
    IF (P.EQ.0) R = 1
    IF (P >= 2) then
       do I=2,P
          R = (R*(N1+I))/I
       end DO
    end IF
    nchoosek = R
  end function nchoosek


  !> Rotate and translate the set of points x1 (3,n) to match the set
  !> of points x2 (3,n), and calculate the rmsd of the resulting
  !> positions. This routine uses Walker's algorithm based on
  !> quaternion algebra. (Walker et al., CVGIP-Imag. Understan. 54
  !> (1991) 358.)
  module function rmsd_walker(x1o,x2o,mrot) result(rmsd)
    use tools_io, only: ferror, faterr
    real*8, intent(in) :: x1o(:,:), x2o(:,:)
    real*8, intent(out), optional :: mrot(3,3)
    real*8 :: rmsd

    integer :: n, i, idx, ier
    real*8, allocatable :: x1(:,:), x2(:,:)
    real*8 :: xcm1(3), xcm2(3), c1(4,4), c2, c3(4,4), xex(4)
    real*8 :: w(4,4), q(4,4), a(4,4), eval(4), evali(4)

    n = size(x1o,2)
    if (size(x1o,1) /= 3 .or. size(x2o,1) /= 3 .or. size(x2o,2) /= n) &
       call ferror("rmsd_walker","Inconsistent number of points",faterr)
    allocate(x1(3,n),x2(3,n))

    xcm1 = sum(x1o,2) / n
    xcm2 = sum(x2o,2) / n
    do i = 1, n
       x1(:,i) = x1o(:,i) - xcm1
       x2(:,i) = x2o(:,i) - xcm2
    end do

    ! The c1, c2, and c3 quantities (eqs. 35-37)
    c1 = 0d0
    c2 = 0.5d0 * real(n,8)
    c3 = 0d0
    xex = 0d0
    do i = 1, n
       xex(1:3) = x1(:,i)
       w = wmat(xex)
       xex(1:3) = x2(:,i)
       q = qmat(xex)
       c1 = c1 - matmul(transpose(q),w)
       c3 = c3 + (w - q)
    end do

    ! the a matrix (eq. 47), diagonalization, and rotation matrix
    a = matmul(transpose(c3),c3) * c2 - c1;
    call eig(a,4,eval,evali,ier)
    if (ier /= 0) &
       call ferror('rmsd_walker','Error in diagonalization',faterr)
    idx = maxloc(eval,1)
    xex = a(:,idx)
    xex = xex / norm2(xex)
    w = wmat(xex)
    q = qmat(xex)
    q = matmul(transpose(wmat(xex)),qmat(xex))

    ! rmsd and clean up
    x1 = matmul(q(1:3,1:3),x1)
    rmsd = sqrt(sum((x1 - x2)**2) / n)
    deallocate(x1,x2)
    if (present(mrot)) mrot = q(1:3,1:3)

  contains
    ! the W and Q functions (eqs. 15 and 16)
    function wmat(x) result(w)
      real*8, intent(in) :: x(4)
      real*8 :: w(4,4)
      w(:,1) = (/  x(4), -x(3),  x(2), -x(1)/)
      w(:,2) = (/  x(3),  x(4), -x(1), -x(2)/)
      w(:,3) = (/ -x(2),  x(1),  x(4), -x(3)/)
      w(:,4) = (/  x(1),  x(2),  x(3),  x(4)/)
    end function wmat
    function qmat(x) result(q)
      real*8, intent(in) :: x(4)
      real*8 :: q(4,4)
      q(:,1) = (/  x(4),  x(3), -x(2), -x(1)/)
      q(:,2) = (/ -x(3),  x(4),  x(1), -x(2)/)
      q(:,3) = (/  x(2), -x(1),  x(4), -x(3)/)
      q(:,4) = (/  x(1),  x(2),  x(3),  x(4)/)
    end function qmat
  end function rmsd_walker

  !> Find the rotation that best aligns the paired vectors x1 -> x2
  !> about a fixed origin. rot maximizes sum_i x2(:,i)·(rot x1(:,i))
  !> using Horn's quaternion method, J. Opt. Soc. Am. A 4 (1987) 629.
  !> Unlike rmsd_walker, the centroids are not removed, so this is
  !> appropriate for fitting sets of directions. s, if present, is the
  !> largest eigenvalue of the quaternion matrix (sum_i |x1_i||x2_i|)
  !> ier, if present, is non-zero if error.
  module subroutine rotation_horn(x1,x2,rot,s,ier)
    use param, only: eye
    real*8, intent(in) :: x1(:,:), x2(:,:)
    real*8, intent(out) :: rot(3,3)
    real*8, intent(out), optional :: s
    integer, intent(out), optional :: ier

    real*8 :: sm(3,3), kk(4,4), eval(4)
    integer :: n, j, a, b, ier_

    rot = eye
    if (present(s)) s = -huge(1d0)
    if (present(ier)) ier = 0
    n = min(size(x1,2),size(x2,2))

    ! the correlation matrix and Horn's 4x4 quaternion matrix
    sm = 0d0
    do j = 1, n
       do b = 1, 3
          do a = 1, 3
             sm(a,b) = sm(a,b) + x1(a,j) * x2(b,j)
          end do
       end do
    end do
    kk(1,1) = sm(1,1) + sm(2,2) + sm(3,3)
    kk(1,2) = sm(2,3) - sm(3,2)
    kk(1,3) = sm(3,1) - sm(1,3)
    kk(1,4) = sm(1,2) - sm(2,1)
    kk(2,2) = sm(1,1) - sm(2,2) - sm(3,3)
    kk(2,3) = sm(1,2) + sm(2,1)
    kk(2,4) = sm(1,3) + sm(3,1)
    kk(3,3) = -sm(1,1) + sm(2,2) - sm(3,3)
    kk(3,4) = sm(2,3) + sm(3,2)
    kk(4,4) = -sm(1,1) - sm(2,2) + sm(3,3)
    kk(2,1) = kk(1,2)
    kk(3,1) = kk(1,3)
    kk(4,1) = kk(1,4)
    kk(3,2) = kk(2,3)
    kk(4,2) = kk(2,4)
    kk(4,3) = kk(3,4)

    ! the rotation quaternion is the top eigenvector
    call eigsym(kk,4,eval,ier_)
    if (present(ier)) ier = ier_
    if (ier_ /= 0) return
    if (present(s)) s = eval(4)
    rot = quat2mat(kk(:,4))

  end subroutine rotation_horn

  !> Third-order Debye function,
  !>   D3(x) = (3/x^3) * int_0^x t^3/(exp(t)-1) dt,
  !> with D3(0) = 1 and D3(x) -> pi^4/(5 x^3) for large x. Below x =
  !> xseries the Maclaurin series is used (the coefficients are
  !> 3*B_(2n)/((2n+3)*(2n)!) with B the Bernoulli numbers); above it,
  !> the integral is split as int_0^inf - int_x^inf, the first being
  !> pi^4/15 and the second the exponential sum
  !>   sum_k exp(-k*x) * (x^3/k + 3x^2/k^2 + 6x/k^3 + 6/k^4),
  !> which converges geometrically. Accurate to ~1e-13 relative
  !> everywhere.
  pure module function debye3(x) result(d3)
    use param, only: pi
    real*8, intent(in) :: x
    real*8 :: d3

    ! series coefficients for x^2, x^4, ..., x^18
    real*8, parameter :: cser(9) = (/&
       5.00000000000000d-02, -5.95238095238095d-04,  1.10229276895944d-05,&
      -2.25468952110276d-07,  4.81759884058484d-09, -1.05684096637437d-10,&
       2.36160164478622d-12, -5.35169166569113d-14,  1.22637000283682d-15/)
    real*8, parameter :: xseries = 1d0 ! below this, use the series
    real*8, parameter :: pi4_15 = pi**4 / 15d0 ! int_0^inf t^3/(exp(t)-1) dt
    real*8, parameter :: epsk = 1d-15 ! stop the exponential sum at this term (~1e-16 relative)
    integer, parameter :: kmax = 300 ! maximum number of terms in the sum

    integer :: i, k
    real*8 :: x2, x3, xp, ssum, term, ekx, rk

    if (x <= 0d0) then
       d3 = 1d0
    elseif (x < xseries) then
       x2 = x * x
       xp = x2
       d3 = 1d0 - 0.375d0 * x
       do i = 1, size(cser,1)
          d3 = d3 + cser(i) * xp
          xp = xp * x2
       end do
    elseif (x > 1d20) then
       ! the tail is negligible and x**3 would overflow further up
       d3 = 0d0
    else
       ! int_x^inf t^3/(exp(t)-1) dt, term by term in exp(-k*x)
       x3 = x * x * x
       ssum = 0d0
       ekx = exp(-x)
       term = 1d0
       do k = 1, kmax
          rk = 1d0 / real(k,8)
          term = term * ekx
          ssum = ssum + term * rk * (((x + 3d0*rk) * x + 6d0*rk*rk) * x + 6d0*rk**3)
          if (term * (x3 + 6d0) < epsk) exit
       end do
       d3 = 3d0 * (pi4_15 - ssum) / x3
    end if

  end function debye3

  !> Find the Gauss-Legendre nodes and weights for an interval.
  pure module subroutine gauleg(x1,x2,x,w,n)
    use param, only: pi
    real*8, intent(in) :: x1 !< Left limit of the interval
    real*8, intent(in) :: x2 !< Right limit of the interval
    real*8, dimension(n), intent(out) :: x !< Position of the nodes
    real*8, dimension(n), intent(out) :: w !< Weights
    integer, intent(in) :: n !< Number of nodes

    real*8, parameter :: eps = 3.0d-16

    integer :: m
    real*8 :: xm, xl
    real*8 :: z, p1, p2, p3, pp, z1
    integer :: i, j

    !.The roots are symmetric in the interval, so we only have to find
    ! half of them.

    m=(n+1)/2
    xm=0.5d0*(x2+x1)
    xl=0.5d0*(x2-x1)

    ! Loop over the desired roots.
    do i=1,m
       z=cos(pi*(i-.25d0)/(n+.5d0))
1      continue
       p1=1.d0
       p2=0.d0

       ! Loop up the recurrence relation to get the Legendre polynomial
       ! evaluated at z.
       do j=1,n
          p3=p2
          p2=p1
          p1=((2.d0*j-1.d0)*z*p2-(j-1.d0)*p3)/j
       end do

       !.p1 is now the desired Legendre polynomial. We next compute pp,
       ! derivative , by a standard relation involving p2, the polyn-
       ! omial of one lower order.
       pp=n*(z*p1-p2)/(z*z-1.d0)
       z1=z

       !.Newton's method.
       !
       z=z1-p1/pp
       if(abs(z-z1).gt.eps)go to 1

       !.Scale the root to the desired interval.
       x(i)=xm-xl*z

       !.and put in its symmetric counterpart.
       x(n+1-i)=xm+xl*z

       !.compute the weight.
       w(i)=2.d0*xl/((1.d0-z*z)*pp*pp)

       !.and its symmetric counterpart.
       w(n+1-i)=w(i)
    end do

  end subroutine gauleg

  !> Calculates the Becke-Roussel (BR) hole parameters. The
  !> spherically averaged exchange hole in the BR model is an
  !> exponential A*exp(-alpha * r) at a distance b from the reference
  !> point. A = prefac, alpha = alf, b = b. Input: spin density
  !> (rho), curvature of the hole (quad), and normalization (hnorm).
  !>  A.D. Becke and M.R. Roussel, Phys. Rev. A 39 (1989) 3761
  module subroutine bhole(rho,quad,hnorm,b,alf,prefac)
    use tools_io, only: ferror, faterr
    use param, only: pi, third, twothird
    real*8, intent(in) :: rho !< Density
    real*8, intent(in) :: quad !< Q-value
    real*8, intent(in) :: hnorm !< Hole normalization
    real*8, intent(out) :: b !< Hole b
    real*8, intent(out) :: alf !< Hole a
    real*8, intent(out) :: prefac !< Hole A

    real*8 :: rhs, x0, shift, x1, x, expo, f, df, quad0
    integer :: i
    real*8, parameter :: tiny = 1d-20

    quad0 = quad
    if (abs(quad) < tiny) quad0 = sign(tiny,quad)
    rhs=twothird*(pi*rho/max(hnorm,tiny))**twothird*rho/quad0
    x0=2.d0
    shift=1.d0
    if(rhs.lt.0.d0)go to 10
    if(rhs.gt.0.d0)go to 20
10  do i=1,16
       x=x0-shift
       call bhole_xfuncs(x,rhs,f,df)
       if(f.lt.0.d0)go to 88
       shift=0.1d0*shift
    enddo
    call ferror("bhole","bhole: newton algorithm failed to initialize",faterr)
20  do i=1,16
       x=x0+shift
       call bhole_xfuncs(x,rhs,f,df)
       if(f.gt.0.d0)go to 88
       shift=0.1d0*shift
    enddo
    call ferror("bhole","bhole: newton algorithm failed to initialize",faterr)
88  continue
    do i=1,100
       call bhole_xfuncs(x,rhs,f,df)
       x1=x-f/df
       if(dabs(x1-x).lt.1.d-10)go to 111
       x=x1
    enddo
    call ferror("bhole","bhole: newton algorithm failed to converge",faterr)
111 x = x1
    if (x1 < tiny) then
       expo=dexp(-tiny)
       prefac=max(tiny/expo,0d0)
       alf=(8.d0*pi*prefac/max(hnorm,tiny))**third
       b = x/alf
    else
       expo=dexp(-x)
       prefac=max(rho/expo,0d0)
       alf=(8.d0*pi*prefac/max(hnorm,tiny))**third
       b = x/alf
    end if

  end subroutine bhole

  !> Calculate the effective hole normalization using the reverse BR
  !> trick. From numol. rho = spin density; quad = qsigma; uxpos =
  !> Slater potential (spin). xlnrm = effective hole normalization.
  module subroutine xlnorm(rho,quad,uxpos,xlnrm)
    use tools_io, only: ferror, faterr
    use param, only: pi
    real*8, intent(in) :: rho, quad, uxpos
    real*8, intent(out) :: xlnrm

    real*8 :: rhs, x0, shift, x, f, df, x1, alf, a
    integer :: i
    logical :: found

    if (rho < 1.d-10) then
       xlnrm=1.D0
       return
    end if
    rhs=-4.d0*pi/3.d0*rho*rho/quad/uxpos
    x0=2.D0
    shift=1.D0
    found = .false.
    if (rhs < 0.d0) then
       do i = 1, 16
          x = x0 - shift
          call xlfuns(x,rhs,f,df)
          if (f < 0.D0) then
             found = .true.
             exit
          end if
          shift=0.1d0*shift
       end do
       if (.not.found) &
          call ferror('xlnorm','newton algorithm failed to initialize',faterr)
    else
       do i=1, 16
          x=x0+shift
          call xlfuns(x,rhs,f,df)
          if(f > 0.D0) then
             found = .true.
             exit
          endif
          shift=0.1d0*shift
       end DO
       if (.not.found) &
          call ferror('xlnorm','newton algorithm failed to initialize',faterr)
    endif
    found = .false.
    do i = 1, 100
       call xlfuns(x,rhs,f,df)
       x1=x-f/df
       if(dabs(x1-x) < 1.d-10) then
          found = .true.
          exit
       end if
       x=x1
    end do
    if (.not.found) &
       call ferror('xlnorm','newton algorithm failed to converge',faterr)
    x=x1
    alf=dsqrt(6.d0*quad*x/rho/(x-2.d0))
    a=rho*exp(x)
    xlnrm=min(8.d0*pi*a/alf**3,2.d0)

  contains
    ! RHS of the BR hole equation and derivative
    subroutine xlfuns(x,rhs,f,df)
      real*8, intent(in) :: x, rhs
      real*8, intent(out) :: f, df
      real*8 :: expo, bot
      expo=exp(x)
      bot=(x-2.d0)*(expo-1.d0-0.5d0*x)
      f = x*x/bot - rhs
      df=4.d0*x-(4.d0*x-3.d0*x*x+x**3)*expo
      df=df/bot**2
    end subroutine xlfuns
  end subroutine xlnorm

  !> Tang-Toennies damping function:
  !>  f(r) = 1 - exp(-br) * sum_k=0^n (br^k) / k!
  pure module function fdamp_tt(r,b,n)
    real*8, intent(in) :: r, b
    integer, intent(in) :: n
    real*8 :: fdamp_tt

    real*8 :: br, term
    integer :: k

    br = b * r
    fdamp_tt = 1d0
    term = 1d0
    do k = 1, n
       term = term * (br / real(k,8))
       fdamp_tt = fdamp_tt + term
    end do
    fdamp_tt = 1 - exp(-br) * fdamp_tt

  end function fdamp_tt

  ! Becke-Johnson damping function:
  !  f(r) = r^n / (r^n + rvdw^n)
  pure module function fdamp_bj(r,rvdw,n)
    real*8, intent(in) :: r, rvdw
    integer, intent(in) :: n
    real*8 :: fdamp_bj

    real*8 :: rn

    rn = r**n
    fdamp_bj = rn / (rn + rvdw**n)

  end function fdamp_bj

  !> Use the Hungarian (Munkres) algorithm to create the assignment
  !> associated with the cost matrix c that yields the minimal
  !> cost. The cost is returned as an additional argument.
  !> For every column i, as(i) gives the assigned row.
  pure module subroutine munkres(n,c,as,cost)
    integer, intent(in) :: n
    real*8, intent(in) :: c(n,n)
    integer, intent(out) :: as(n)
    real*8, intent(out), optional :: cost

    real*8, allocatable :: cwork(:,:)
    integer :: i, j, i0, j0, jk, z0, z1
    logical, allocatable :: zs(:,:), zp(:,:)
    logical, allocatable :: covercol(:), coverrow(:), primez(:,:), rowz(:)
    logical :: done
    real*8 :: xmin, xcost

    ! initialize
    if (present(cost)) cost = 0d0
    as = 0

    ! subtract the minimum of each row from each row
    allocate(cwork(n,n))
    cwork = c
    do i = 1, n
       cwork(i,:) = cwork(i,:) - minval(cwork(i,:))
    end do

    ! star zeroes in such a way that they are the only star in their
    ! row and column
    allocate(zs(n,n),zp(n,n),coverrow(n),covercol(n),primez(n,n),rowz(n))
    zs = .false.
    zp = (cwork == 0d0)
    main: do while(any(zp))
       do i = 1, n
          do j = 1, n
             if (zp(i,j)) then
                zs(i,j) = .true.
                zp(i,:) = .false.
                zp(:,j) = .false.
             end if
          end do
       end do
       exit
    end do main

    do while (.true.)
       ! Check if all the columns contain a star. If they do, we are done.
       do i = 1, n
          covercol(i) = any(zs(:,i))
       end do
       if (all(covercol)) exit
       coverrow = .false.
       primez = .false.

       do while (.true.)
          ! find uncovered zeros
          zp = .false.
          do i = 1, n
             do j = 1, n
                zp(i,j) = (.not.coverrow(i).and..not.covercol(j).and.(cwork(i,j) == 0d0))
             end do
          end do

          ! while there are uncovered zeros
          done = .false.
          do while (any(zp))
             ! find an uncovered zero
             loopi: do i = 1, n
                do j = 1, n
                   if (zp(i,j)) then
                      i0 = i
                      j0 = j
                      exit loopi
                   end if
                end do
             end do loopi

             ! prime the zero
             primez(i0,j0) = .true.

             ! if there is no star in the row containing the primed zero, we are done
             done = .not.any(zs(i0,:))
             if (done) exit

             ! cover the row and uncover the column containing the star
             coverrow(i0) = .true.
             do j = 1, n
                if (zs(i0,j)) then
                   jk = j
                   exit
                end if
             end do
             covercol(jk) = .false.
             zp(i0,:) = .false.
             do i = 1, n
                do j = 1, n
                   if (.not.coverrow(i).and.zs(i0,j)) zp(i,j) = (cwork(i,j) == 0d0)
                end do
             end do
          end do

          ! if we are done, terminate the loop
          if (done) exit

          ! get the minimum from the uncovered rows and columns
          xmin = huge(1d0)
          do i = 1, n
             do j = 1, n
                if (.not.coverrow(i).and..not.covercol(j)) then
                   xmin = min(xmin,cwork(i,j))
                end if
             end do
          end do

          ! add to the covered rows and subtract from uncovered columns
          do i = 1, n
             do j = 1, n
                if (coverrow(i)) cwork(i,j) = cwork(i,j) + xmin
                if (.not.covercol(j)) cwork(i,j) = cwork(i,j) - xmin
             end do
          end do
       end do

       ! z0 is the primed zero. z1 is the starred zero in the column
       ! of z0. The next z0 is the primed zero in the row of
       ! z1. Unstar the starred zero and star each primed zero. Repeat
       ! until having there are no more starred zeros.
       z0 = j0
       rowz = zs(:,z0)
       zs(i0,j0) = .true.
       do while (any(rowz))
          do i = 1, n
             if (rowz(i)) then
                z1 = i
                exit
             end if
          end do
          zs(z1,z0) = .false.
          do j = 1, n
             if (primez(z1,j)) then
                z0 = j
                exit
             end if
          end do
          rowz = zs(:,z0)
          zs(z1,z0) = .true.
       end do
    end do

    ! calculate the final assignment matrix and cost
    xcost = 0d0
    do i = 1, n
       do j = 1, n
          if (zs(i,j)) then
             as(j) = i
             xcost = xcost + c(i,j)
          end if
       end do
    end do
    if (present(cost)) cost = xcost

  end subroutine munkres

  ! Umeyama's weighted graph matching algorithm. Given two adjacency matrices
  ! ag and ah (for weighted graphs), calculate the permutation perm that
  ! brings the two graphs into the best matching order. Works with zero or
  ! non-zero elements in the diagonals of ag and ah. The ag and ah
  ! matrices have to be symmetric and their contents are overwritten.
  ! Node i in graph G matches node perm(i) in H. If izg and izh are
  ! given (the atomic numbers of the nodes of G and H), nodes with
  ! different numbers are paired only if there is no assignment that
  ! pairs equal numbers only. The two steps are also available
  ! separately: umeyama_vectors for each graph (the expensive part,
  ! which can be reused when a graph is matched against many others)
  ! and umeyama_match for each pair.
  ! From:
  !   Umeyama, S., "An eigendecomposition approach to weighted graph matching problems". IEEE PAMI, 10 (1988) 695-703.
  !   http://dx.doi.org/10.1109/34.6778
  module subroutine umeyama_graph_matching(n,ag,ah,perm,izg,izh)
    integer, intent(in) :: n
    real*8, intent(inout) :: ag(n,n)
    real*8, intent(inout) :: ah(n,n)
    integer, intent(out) :: perm(n)
    integer, intent(in), optional :: izg(n), izh(n)

    call umeyama_vectors(n,ag)
    call umeyama_vectors(n,ah)
    call umeyama_match(n,ag,ah,perm,izg,izh)

  end subroutine umeyama_graph_matching

  ! Replace the symmetric adjacency matrix a of a graph by the
  ! absolute values of its eigenvectors (by columns), as used in
  ! Umeyama's graph matching (umeyama_match).
  module subroutine umeyama_vectors(n,a)
    use tools_io, only: ferror, faterr
    integer, intent(in) :: n
    real*8, intent(inout) :: a(n,n)

    integer :: ier
    real*8 :: eval(n)

    call eigsym(a,n,eval,ier)
    if (ier /= 0) &
       call ferror('umeyama_vectors','Error in diagonalization',faterr)
    a = abs(a)

  end subroutine umeyama_vectors

  ! Umeyama's graph matching of graphs G and H, given the absolute
  ! values of the eigenvectors of their adjacency matrices (ug and
  ! uh, from umeyama_vectors). Node i in graph G matches node perm(i)
  ! in H. izg and izh: see umeyama_graph_matching.
  module subroutine umeyama_match(n,ug,uh,perm,izg,izh)
    integer, intent(in) :: n
    real*8, intent(in) :: ug(n,n)
    real*8, intent(in) :: uh(n,n)
    integer, intent(out) :: perm(n)
    integer, intent(in), optional :: izg(n), izh(n)

    integer :: i, j
    real*8 :: cost, penalty
    real*8, allocatable :: cmat(:,:)

    ! the cost matrix: minus the uh*ug product (we want to maximize)
    ! (row i is node i of H, column j is node j of G)
    allocate(cmat(n,n))
    cmat = -matmul(uh,transpose(ug))

    ! penalize the pairs of nodes with different atomic numbers. The
    ! entries are between -1 and 0 (the eigenvectors are normalized),
    ! so any assignment with a penalized pair costs more than any
    ! assignment without them if the penalty is above n.
    if (present(izg) .and. present(izh)) then
       penalty = real(2*n,8)
       do j = 1, n
          do i = 1, n
             if (izh(i) /= izg(j)) cmat(i,j) = cmat(i,j) + penalty
          end do
       end do
    end if

    ! use the Hungarian method to get the best assignment
    call munkres(n,cmat,perm,cost)

  end subroutine umeyama_match

  ! Ullmann's (sub)graph matching algorithm. Given two adjacency lists
  ! (iz1,ncon1,idcon1) and (iz2,ncon2,idcon2), find all possible
  ! permutations of the vertices in graph 1 that match graph 2. At
  ! present, only permutations betwen whole graphs are searched for.
  ! These graphs represent molecules and iz = list of atomic numbers,
  ! ncon = list of bonded neighbors, and idcon = identity of the
  ! bonded neighbors. iz1, ncon1, iz2, and ncon2 must all be of the
  ! same length. On output, the list matrix has number of rows equal
  ! to the length of iz1 and a number of columns equal to the number
  ! of permutations found (nlist). list(:,i) contains permutation i.
  ! If abortfun is given, it is called at each step of the search; if
  ! it returns true, the search stops and no permutations are returned
  ! (the caller tells this from no match by its own record of the stop).
  ! If maxlist is given and there are more than maxlist permutations
  ! (their number grows as a factorial in graphs with no edges or with
  ! equal fragments), the search stops, no permutations are returned
  ! and toomany, if present, is true.
  module subroutine ullmann_graph_matching(iz1,ncon1,idcon1,iz2,ncon2,idcon2,nlist,list,abortfun,&
     maxlist,toomany)
    use tools_io, only: ferror, faterr
    use types, only: realloc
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

    logical*1, allocatable :: passign(:,:)
    integer, allocatable :: as(:)
    integer :: ntot, nas
    integer :: i, j
    logical :: stopped, full

    ! consistency check
    ntot = size(iz1,1)
    if (size(ncon1,1) /= ntot .or. size(idcon1,2) /= ntot .or. &
       size(iz2,1) /= ntot .or. size(ncon2,1) /= ntot .or. size(idcon2,2) /= ntot) then
       call ferror("ullmann_graph_matching","inconsistent sizes in input",faterr)
    end if

    ! initialize
    nlist = 0
    if (allocated(list)) deallocate(list)
    allocate(list(ntot,10))

    ! initial possible candidates assigned based on atomic number
    allocate(passign(ntot,ntot))
    passign = .false.
    do i = 1, ntot
       do j = 1, ntot
          if (iz1(i) == iz2(j)) passign(i,j) = .true.
       end do
    end do

    ! run the recursive depth-first search
    nas = 0
    stopped = .false.
    full = .false.
    allocate(as(ntot))
    call ullmann_recurse(passign,nas,as)

    ! wrap up
    if (stopped) nlist = 0
    if (present(toomany)) toomany = full
    call realloc(list,ntot,nlist)

  contains
    recursive subroutine ullmann_recurse(passign,nas,as)
      logical*1, intent(inout) :: passign(:,:)
      integer, intent(in) :: nas
      integer, intent(inout) :: as(ntot)

      integer :: i
      logical*1, allocatable :: passign_(:,:)

      ! stop if asked to
      if (present(abortfun)) then
         stopped = abortfun()
         if (stopped) return
      end if

      ! update the possible assignments
      call update_passign(passign)

      ! check that the edges involving the last vertex assigned in graph
      ! 1 have an equivalent in graph 2.
      if (nas > 0) then
         do j = 1, ncon1(nas)
            ! only if idcon1(i,j) has been assigned already
            if (idcon1(j,nas) <= nas) then
               ! edge i-j in graph 1 must have edge assign(i),assign(idcon1(i,j)) in graph 2
               if (all(idcon2(1:ncon2(as(nas)),as(nas)) /= as(idcon1(j,nas)))) return
            endif
         enddo
      endif

      ! if all vertices are done, record the match and finish
      if (nas == ntot) then
         ! (one more than the caller takes: stop the search)
         if (present(maxlist)) then
            if (nlist >= maxlist) then
               full = .true.
               stopped = .true.
               return
            end if
         end if
         nlist = nlist + 1
         if (nlist > size(list,2)) then
            call realloc(list,ntot,2*nlist)
         end if
         list(:,nlist) = as(1:nas)
         return
      end if

      ! run over possible assignments
      allocate(passign_(ntot,ntot))
      do i = 1, ntot
         if (.not.passign(nas+1,i)) cycle
         as(nas+1) = i

         ! spawn a copy and update the possible assignments matrix with
         ! the information that nas+1 has only i as candidate and that i
         ! can only be a candidate to nas+1.
         passign_ = passign
         passign_(:,i) = .false.
         passign_(nas+1,:) = .false.
         passign_(nas+1,i) = .true.

         ! recurse
         call ullmann_recurse(passign_,nas+1,as)
         if (stopped) return

         ! unassign
         as(nas+1) = 0

         ! update the possible assignments matrix; eliminate the nas+1-i option.
         passign(nas+1,i) = .false.
         call update_passign(passign)
      end do

    end subroutine ullmann_recurse

    subroutine update_passign(passign)
      logical*1, intent(inout) :: passign(:,:)

      logical :: again, found
      integer :: i, j, ix, jx

      again = .true.
      do while (again)
         again = .false.

         ! run over all the edges associated with i
         do i = 1, ntot
            do ix = 1, ncon1(i)

               ! run over all the possible assignments for i
               do j = 1, ntot
                  if (.not.passign(i,j)) cycle
                  ! then over all the edges of the candidate
                  found = .false.
                  do jx = 1, ncon2(j)
                     ! check the edge in graph 2 is a possible assignment of the edge in graph 1
                     if (passign(idcon1(ix,i),idcon2(jx,j))) then
                        found = .true.
                        exit
                     end if
                  end do
                  if (.not.found) then
                     ! this is not a good candidate, kill it and repeat
                     passign(i,j) = .false.
                     again = .true.
                  end if
               end do
            end do
         end do
      end do

    end subroutine update_passign

  end subroutine ullmann_graph_matching

  !> Invert a permutation iperm(1:n). The values of iperm must all be
  !> different and between 1 and n.
  pure module function invert_permutation(iperm) result(res)
    integer, intent(in) :: iperm(:)
    integer :: res(size(iperm,1))

    integer :: i

    res = 0
    do i = 1, size(iperm,1)
       res(iperm(i)) = i
    end do

  end function invert_permutation

  !> Returns the earth mover's distance of two distribution of vectors
  !> with dimension n. There are mp vectors in distribution P.  with
  !> positions p and weights wp. There are mq vectors in distribution
  !> Q with positions q and weights wq.
  !> distfun =
  !>   0 = Euclidean distance
  !>   1 = erf(d/1.5), with d the Euclidean distance
  !> Rubner et al. "The earth mover's distance as a metric for image
  !> retrieval." Int. J. Comput. Vis. 40.2 (2000) 99-121.
  !> This is a wrapper for the C routine provded by Rubner et al. in
  !> the emd subdirectory. Returns a negative value on error: -1 if
  !> a distribution has more than 5000 vectors (MAX_SIG_SIZE in
  !> emd.h), -2 if out of memory, -3 if the algorithm fails, -4 if it
  !> does not converge (MAX_ITERATIONS + 2*(mp+mq) iterations, emd.c).
  !> FIXME: This routine is NOT thread safe (static state and the
  !> jmp_buf of its errors in emd.c): never call it in a parallel region.
  module function emd(n,mp,p,wp,mq,q,wq,distfun)
    use iso_c_binding, only: c_int, c_ptr, c_double, c_loc
    integer, intent(in) :: n
    integer, intent(in) :: mp
    real*8, intent(in) :: p(n,mp)
    real*8, intent(in) :: wp(mp)
    integer, intent(in) :: mq
    real*8, intent(in) :: q(n,mq)
    real*8, intent(in) :: wq(mq)
    integer, intent(in) :: distfun
    real*8 :: emd

    integer(c_int) :: n_, mp_, mq_, df
    real(c_double), allocatable, target :: p_(:,:), wp_(:), q_(:,:), wq_(:)

    interface
       function emdwrap(n,mp,p,wp,mq,q,wq,df) bind(c,name="emdwrap")
         import c_int, c_ptr, c_double
         integer(c_int), value :: n
         integer(c_int), value :: mp
         type(c_ptr), value :: p
         type(c_ptr), value :: wp
         integer(c_int), value :: mq
         type(c_ptr), value :: q
         type(c_ptr), value :: wq
         real(c_double) :: emdwrap
         integer(c_int), value :: df
       end function emdwrap
    end interface

    n_ = n
    mp_ = mp
    mq_ = mq
    allocate(p_(n_,mp_),wp_(mp_),q_(n_,mq_),wq_(mq_))
    p_ = p
    wp_ = wp
    q_ = q
    wq_ = wq
    df = distfun
    emd = emdwrap(n_,mp_,c_loc(p_),c_loc(wp_),mq_,c_loc(q_),c_loc(wq_),df)

  end function emd

  !> Calculate the coefficients of a cubic spline fitting n (>=2)
  !> points with abscissas x(:) and ordinates y(:). The values in x(:)
  !> must be strictly increasing. ibeg/iend are the boundary
  !> conditions at the beginning and end of the interval: 0 = no
  !> boundary condition (use not-a-knot condition - third derivatives
  !> are continuous at the boundary points); 1 = the slope at x(1/2)
  !> equals ypend(1/2); 2 = the second derivative at x(1/2) equals
  !> ypend(1/2). If not present ibeg/iend = 0. The function
  !> returns the spline coefficients for the x_i -> x_i+1 interval:
  !> f(x) = c(1,i) + c(2,i) * h + c(3,i) * h^2 + c(4,i) * h^3, with
  !> h=x-c(5,i), and c(5,i) is equal to x(i) (the factors 1/2 and 1/6
  !> of the original cubspl are folded into c(3) and c(4)). Evaluate
  !> with splineval.
  !>
  !> Adapted from John Burkdardt's cubspl subroutine, from pppack (Carl de Boor).
  !> https://people.sc.fsu.edu/~jburkardt/f_src/pppack/pppack.html
  module function splinefit(n,x,y,ibeg,iend,ypend) result(c)
    use tools_io, only: ferror, faterr
    integer, intent(in) :: n
    real*8, intent(in) :: x(n)
    real*8, intent(in) :: y(n)
    integer, intent(in), optional :: ibeg
    integer, intent(in), optional :: iend
    real*8, intent(in), optional :: ypend(2)
    real*8 :: c(5,n)

    integer :: i
    real*8 :: g, divdf1, divdf3, dtau
    integer :: ibcbeg, ibcend

    ! process input
    ibcbeg = 0
    ibcend = 0
    if (present(ibeg)) ibcbeg = ibeg
    if (present(iend)) ibcend = iend
    if (ibcbeg >= 1 .or. ibcend >= 2) then
       if (.not.present(ypend)) &
          call ferror('splinefit','ibeg/iend>=1 must have ypend present',faterr)
       if (ibcbeg >= 1) c(2,1) = ypend(1)
       if (ibcend >= 1) c(2,n) = ypend(2)
    end if

    !  C(3,*) and C(4,*) are used initially for temporary storage.
    !  Store first differences of the TAU sequence in C(3,*).
    !  Store first divided difference of data in C(4,*).
    c(1,:) = y
    c(5,:) = x
    do i = 2, n
       c(3,i) = x(i) - x(i-1)
    end do
    do i = 2, n
       c(4,i) = ( c(1,i) - c(1,i-1) ) / ( x(i) - x(i-1) )
    end do

    !  Construct the first equation from the boundary condition
    !  at the left endpoint, of the form:
    !    C(4,1) * S(1) + C(3,1) * S(2) = C(2,1)
    if ( ibcbeg == 0 ) then
       !  IBCBEG = 0: Not-a-knot
       if ( n <= 2 ) then
          c(4,1) = 1.0D+00
          c(3,1) = 1.0D+00
          c(2,1) = 2.0D+00 * c(4,2)
          goto 120
       end if

       c(4,1) = c(3,3)
       c(3,1) = c(3,2) + c(3,3)
       c(2,1) = ((c(3,2) + 2.0D+00 * c(3,1)) * c(4,2) * c(3,3) + c(3,2)**2 * c(4,3)) / c(3,1)

    else if ( ibcbeg == 1 ) then
       !  IBCBEG = 1: derivative specified.
       c(4,1) = 1.0D+00
       c(3,1) = 0.0D+00
       if ( n == 2 ) goto 120

    else
       !  Second derivative prescribed at left end.
       c(4,1) = 2.0D+00
       c(3,1) = 1.0D+00
       c(2,1) = 3.0D+00 * c(4,2) - c(3,2) / 2.0D+00 * c(2,1)

       if ( n == 2 ) goto 120
    end if

    !  If there are interior knots, generate the corresponding
    !  equations and carry out the forward pass of Gauss elimination,
    !  after which the I-th equation reads:
    !    C(4,I) * S(I) + C(3,I) * S(I+1) = C(2,I).
    do i = 2, n-1
       g = -c(3,i+1) / c(4,i-1)
       c(2,i) = g * c(2,i-1) + 3.0D+00 * ( c(3,i) * c(4,i+1) + c(3,i+1) * c(4,i) )
       c(4,i) = g * c(3,i-1) + 2.0D+00 * ( c(3,i) + c(3,i+1))
    end do

    !  Construct the last equation from the second boundary condition, of
    !  the form
    !    -G * C(4,N-1) * S(N-1) + C(4,N) * S(N) = C(2,N)
    !  If slope is prescribed at right end, one can go directly to
    !  back-substitution, since the C array happens to be set up just
    !  right for it at this point.
    if ( ibcend == 1 ) goto 160
    if ( 1 < ibcend ) goto 110

    !  Not-a-knot and 3 <= N, and either 3 < N or also not-a-knot
    !  at left end point.
    if (n /= 3 .or. ibcbeg /= 0 ) then
       g = c(3,n-1) + c(3,n)
       c(2,n) = ((c(3,n) + 2.0D+00 * g) * c(4,n) * c(3,n-1) + c(3,n)**2 * (c(1,n-1) - c(1,n-2)) / c(3,n-1)) / g
       g = - g / c(4,n-1)
       c(4,n) = c(3,n-1)
       c(4,n) = c(4,n) + g * c(3,n-1)
       c(2,n) = (g * c(2,n-1) + c(2,n)) / c(4,n)
       goto 160
    end if

    ! N = 3 and not-a-knot also at left.
    c(2,n) = 2.0D+00 * c(4,n)
    c(4,n) = 1.0D+00
    g = -1.0D+00 / c(4,n-1)
    c(4,n) = c(4,n) - c(3,n-1) / c(4,n-1)
    c(2,n) = (g * c(2,n-1) + c(2,n)) / c(4,n)
    goto 160

    ! IBCEND = 2: Second derivative prescribed at right endpoint.
110 continue

    c(2,n) = 3.0D+00 * c(4,n) + c(3,n) / 2.0D+00 * c(2,n)
    c(4,n) = 2.0D+00
    g = -1.0D+00 / c(4,n-1)
    c(4,n) = c(4,n) - c(3,n-1) / c(4,n-1)
    c(2,n) = (g * c(2,n-1) + c(2,n)) / c(4,n)
    goto 160

    !  N = 2.
120 continue

    if (ibcend == 2) then
       c(2,n) = 3.0D+00 * c(4,n) + c(3,n) / 2.0D+00 * c(2,n)
       c(4,n) = 2.0D+00
       g = -1.0D+00 / c(4,n-1)
       c(4,n) = c(4,n) - c(3,n-1) / c(4,n-1)
       c(2,n) = (g * c(2,n-1) + c(2,n)) / c(4,n)
    else if ( ibcend == 0 .and. ibcbeg /= 0 ) then
       c(2,n) = 2.0D+00 * c(4,n)
       c(4,n) = 1.0D+00
       g = -1.0D+00 / c(4,n-1)
       c(4,n) = c(4,n) - c(3,n-1) / c(4,n-1)
       c(2,n) = (g * c(2,n-1) + c(2,n)) / c(4,n)
    else if ( ibcend == 0 .and. ibcbeg == 0 ) then
       c(2,n) = c(4,n)
    end if

    ! Back solve the upper triangular system
    !   C(4,I) * S(I) + C(3,I) * S(I+1) = B(I)
    ! for the slopes C(2,I), given that S(N) is already known.
160 continue

    do i = n-1, 1, -1
       c(2,i) = (c(2,i) - c(3,i) * c(2,i+1)) / c(4,i)
    end do

    ! Generate cubic coefficients in each interval, that is, the
    ! derivatives at its left endpoint, from value and slope at its
    ! endpoints.
    do i = 2, n
       dtau = c(3,i)
       divdf1 = ( c(1,i) - c(1,i-1) ) / dtau
       divdf3 = c(2,i-1) + c(2,i) - 2.0D+00 * divdf1
       c(3,i-1) = ( divdf1 - c(2,i-1) - divdf3 ) / dtau
       c(4,i-1) = divdf3 / dtau**2
    end do

  end function splinefit

  !> Evaluate the spline determined by coefficients c (output of
  !> splinefit) with n knots at x. Return the result in y.
  pure module function splineval(n,c,x) result (y)
    integer, intent(in) :: n
    real*8, intent(in) :: c(5,n)
    real*8, intent(in) :: x
    real*8 :: y

    integer :: i
    real*8 :: h

    ! locate the bracket; use the last interval on either end if
    ! the point is outside the spline range
    do i = 1, n
       if (x < c(5,i)) exit
    end do
    if (i > 1) i = i - 1

    ! interpolate
    h = x - c(5,i)
    y = c(1,i) + h * (c(2,i) + h * (c(3,i) + h * c(4,i)))

  end function splineval

  !> Given a set of n points with coordinates x and y, interpolate
  !> linearly at xi and return the interpolated y value (yi). The
  !> x are assumed to be in increasing order.
  pure module function interp1(n,x,y,xi) result(yi)
    integer, intent(in) :: n
    real*8, intent(in) :: x(n), y(n), xi
    real*8 :: yi

    integer :: i, iopt

    if (xi < x(1)) then
       iopt = 1
    else
       do i = 2, n
          iopt = i
          if (xi < x(i)) exit
       end do
       iopt = iopt - 1
    end if
    yi = y(iopt) + (y(iopt+1) - y(iopt)) / (x(iopt+1) - x(iopt)) * (xi - x(iopt))

  end function interp1

  !xx! private procedures

  !< RHS of the BR hole equation, and derivative.
  subroutine bhole_xfuncs(x,rhs,f,df)
    real*8, intent(in) :: x !< x-value
    real*8, intent(in) :: rhs !< Right-hand side
    real*8, intent(out) :: f !< Value of the function
    real*8, intent(out) :: df !< Value of the function derivative

    real*8 :: expo23

    expo23=dexp(-2.d0/3.d0*x)
    f = x*expo23/(x-2.d0) - rhs
    df=2.d0/3.d0*(2.d0*x-x**2-3.d0)/(x-2.d0)**2*expo23

  end subroutine bhole_xfuncs

end submodule proc
