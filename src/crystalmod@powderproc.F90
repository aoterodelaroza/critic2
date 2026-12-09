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

! Routines for powder diffraction and related techniques
submodule (crystalmod) powderproc
  implicit none

  !xx! private procedures
  ! function loglike_bayes(t)
  ! subroutine nlopt_errmsg(ires,errmsg)
  ! function profile_noise(n,y) result(sigma)

contains

  !> Calculate the powder diffraction pattern of the crystal structure.
  !> Modes of operation(mode) =
  !>   0 : return a simulated diffractogram using Gaussian functions
  !>       at every peak.
  !>   1 : return the list of 2*theta vs. intensity values.
  !> Common input:
  !>   th2ini0 = initial 2*theta (in degrees).
  !>   th2end0 = final 2*theta (in degrees).
  !>   lambda0 = wavelength of the radiation (in angstrom).
  !>   fpol = polarization correction factor (0 = unpolarized, 0.95 = syncrhotron).
  !> Input, mode 0 (simulated diffractogram):
  !>   npts = number of points in the diffractoram.
  !>   sigma =  parameter for the Gaussian broadening.
  !>   ishard = if false represent the tails of the peaks outside the plot range.
  !> Output, global:
  !>   th2p = 2*theta for the located maxima (in radians, optional)
  !>   ip = itensities at the peak maxima (optional)
  !>   hvecp= reciprocal lattice vector corresponding to the peaks (optional)
  !> Output, mode 0 (simulated diffractogram):
  !>   t = 2*theta uniform grid with npts points between th2ini0 and th2end0 (degrees, optional)
  !>   ih = intensity on the 2*theta grid (optional)
  !> If errmsg is present, return a non-empty errmsg if the pattern
  !> cannot be calculated (an atom with no scattering factors, no
  !> peaks in the 2*theta range) instead of stopping with an error.
  !> In that case the calculation can also be cancelled (abort_poll
  !> in global): it returns with an errmsg and no results.
  module subroutine powder(c,mode,& ! mode
     th2ini0,th2end0,lambda0,fpol,& ! global input
     npts,sigma,ishard,& ! mode 0 input
     th2p,ip,hvecp,discardp,& ! global output
     t,ih,& ! mode 0 output
     errmsg)
    use param, only: pi, bohrtoa
    use global, only: abort_poll
    use tools_io, only: ferror, faterr
    use tools, only: qcksort
    use tools_math, only: gaussian_window
    use types, only: realloc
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

    integer :: i, j, np, hcell, h, k, l, is, idx
    real*8 :: th2ini, th2end, lambda, hvec(3), kvec(3), th, sth, th2, cth, cth2
    real*8 :: sigma2, smax, dh, sthlam, cterm, sterm, kx
    real*8 :: int, mcorr, afac
    real*8, allocatable :: ffac(:)
    real*8 :: ipmax, ihmax, tshift, dt, x
    integer :: hmax, klo, khi
    logical :: again, ok
    integer, allocatable :: io(:)

    integer, parameter :: mp = 20
    real*8, parameter :: ieps = 1d-5
    real*8, parameter :: theps = 1d-5
    real*8, parameter :: iepscont = 1d-10
    real*8, parameter :: intmax = 1d15

    ! check input consistency
    if (present(errmsg)) errmsg = ""
    if (mode == 0 .and..not.(present(npts).and.present(sigma).and.present(ishard))) &
       call ferror('struct_powder','mode=0 requires npts, sigma, and ishard',faterr)
    if (mode == 1 .and.(present(npts).or.present(sigma).or.present(ishard))) &
       call ferror('struct_powder','mode=1 incompatible with npts, sigma, and ishard',faterr)
    if (mode == 1 .and.(present(t).or.present(ih))) &
       call ferror('struct_powder','mode=1 incompatible with t and ih',faterr)
    if (mode == 1 .and..not.(present(th2p).and.present(ip))) &
       call ferror('struct_powder','mode=1 requires th2p and ip as output',faterr)
    ok = (lambda0 > 0d0 .and. th2ini0 >= 0d0 .and. th2ini0 < th2end0)
    if (ok .and. mode == 0) ok = (npts >= 2 .and. sigma > 0d0)
    if (.not.ok) then
       if (present(errmsg)) then
          errmsg = 'the wavelength and sigma must be positive, npts at least 2, and 0 <= th2ini < th2end'
          return
       end if
       call ferror('struct_powder','the wavelength and sigma must be positive, npts at least 2, &
          &and 0 <= th2ini < th2end',faterr)
    end if

    ! calculate tshift
    tshift = 0d0
    if (present(ishard)) then
       if (.not.ishard) then
          tshift = sigma * sqrt(abs(-2d0 * log(iepscont/intmax)))
          tshift = tshift * pi / 180d0
       end if
    end if

    ! prepare the grid limits
    if (present(t)) then
       if (allocated(t)) deallocate(t)
       allocate(t(npts))
       do i = 1, npts
          t(i) = th2ini0 + real(i-1,8) / real(npts-1,8) * (th2end0-th2ini0)
       end do
    end if
    if (present(ih)) then
       if (allocated(ih)) deallocate(ih)
       allocate(ih(npts))
       ih = 0d0
       dt = (th2end0-th2ini0) / real(max(npts-1,1),8)
    end if
    th2ini = th2ini0 * pi / 180d0
    th2end = th2end0 * pi / 180d0

    ! allocate for peak list
    if (present(th2p)) then
       if (allocated(th2p)) deallocate(th2p)
       allocate(th2p(mp))
    end if
    if (present(ip)) then
       if (allocated(ip)) deallocate(ip)
       allocate(ip(mp))
    end if
    if (present(hvecp)) then
       if (allocated(hvecp)) deallocate(hvecp)
       allocate(hvecp(3,mp))
    end if

    ! cell limits, convert lambda to bohr
    lambda = lambda0 / bohrtoa
    smax = sin(min(th2end+tshift,pi)/2d0)
    hmax = 2*ceiling(2*smax/lambda/minval(c%ar))
    ! broadening -> gaussian
    if (present(sigma)) sigma2 = sigma * sigma

    ! calculate the intensities
    allocate(ffac(c%nspc))
    np = 0
    hcell = 0
    again = .true.
    do while (again)
       hcell = hcell + 1
       again = (hcell <= hmax)
       do h = -hcell, hcell
          do k = -hcell, hcell
             ! (a caller that takes errors can cancel the calculation)
             if (present(errmsg)) then
                if (abort_poll()) then
                   errmsg = 'the calculation was cancelled'
                   return
                end if
             end if
             do l = -hcell, hcell
                if (abs(h)/=hcell.and.abs(k)/=hcell.and.abs(l)/=hcell) cycle

                ! reciprocal lattice vector length
                hvec = real((/h,k,l/),8)
                dh = sqrt(dot_product(hvec,matmul(c%grtensor,hvec)))

                ! the theta is not outside the spectrum range
                sth = 0.5d0 * lambda * dh
                if (abs(sth) > smax) cycle
                th = asin(sth)
                th2 = 2d0 * th
                if (th2 < th2ini-tshift .or. th2 > th2end+tshift) cycle

                ! form factors of the species (sin(theta)/lambda in 1/angstrom)
                sthlam = dh / bohrtoa / 2d0
                do is = 1, c%nspc
                   if (.not.form_factor(c%spc(is)%z,sthlam,ffac(is))) then
                      if (present(errmsg)) then
                         errmsg = 'invalid Z -> no atomic scattering factors'
                         return
                      end if
                      call ferror('struct_powder','invalid Z -> no atomic scattering factors',faterr)
                   end if
                end do

                ! calculate the raw intensity for this (hkl)
                kvec = 2 * pi * hvec
                cterm = 0d0
                sterm = 0d0
                do i = 1, c%ncel
                   kx = dot_product(kvec,c%atcel(i)%x)
                   cterm = cterm + ffac(c%atcel(i)%is) * cos(kx)
                   sterm = sterm + ffac(c%atcel(i)%is) * sin(kx)
                end do
                int = cterm**2 + sterm**2

                ! lorentz-polarization correction.
                ! this formula is compatible with Pecharsky, IuCR
                ! website, and the Fox, gdis, and dioptas implementations
                cth = cos(th)
                cth2 = cth*cth-sth*sth
                afac = (1-fpol) / (1+fpol)
                mcorr = (1 + afac * cth2 * cth2) / (1 + afac) / cth / (sth*sth)
                int = int * mcorr

                ! sum the peak
                if (int > ieps) then
                   again = .true.
                   ! use a gaussian profile, add the intensity
                   ! (only the grid points where it is not negligible)
                   if (present(ih)) then
                      x = th2 * 180d0 / pi
                      call gaussian_window(x,sigma,th2ini0,dt,npts,klo,khi)
                      ih(klo:khi) = ih(klo:khi) + int * exp(-(t(klo:khi)-x)**2 / 2d0 / sigma2)
                   end if

                   ! identify the new peak
                   if (present(th2p).and.present(ip)) then
                      if (th2 > th2ini .and. th2 < th2end) then
                         idx = 0
                         do i = 1, np
                            if (abs(th2p(i)-th2) <= theps) then
                               idx = i
                               exit
                            end if
                         end do

                         if (idx == 0) then
                            np = np + 1
                            if (np > size(th2p)) then
                               call realloc(th2p,2*np)
                               call realloc(ip,2*np)
                               if (present(hvecp)) call realloc(hvecp,3,2*np)
                            end if
                            th2p(np) = th2
                            ip(np) = int
                            if (present(hvecp)) hvecp(:,np) = (/h,k,l/)
                         else
                            ip(idx) = ip(idx) + int
                            if (present(hvecp)) hvecp(:,idx) = (/h,k,l/)
                         endif
                      end if
                   end if

                end if
             end do
          end do
       end do
    end do
    if (present(th2p)) call realloc(th2p,np)
    if (present(ip)) call realloc(ip,np)
    if (present(hvecp)) call realloc(hvecp,3,np)

    ! normalize the intensities to 100
    if (present(ip)) then
       ipmax = maxval(ip)
       if (ipmax > 1d-10) ip = ip / ipmax * 100
    end if
    if (present(ih)) then
       ihmax = maxval(ih)
       if (ihmax > 1d-10) ih = ih / ihmax * 100
    end if

    ! discard if necessary
    if (present(discardp) .and. present(ip)) then
       j = 0
       do i = 1, np
          if (ip(i) < discardp) cycle
          j = j + 1
          ip(j) = ip(i)
          if (present(th2p)) th2p(j) = th2p(i)
          if (present(hvecp)) hvecp(:,j) = hvecp(:,i)
       end do
       np = j
       call realloc(ip,np)
       if (present(th2p)) call realloc(th2p,np)
       if (present(hvecp)) call realloc(hvecp,3,np)
    end if

    ! sort the peaks
    if (present(th2p).and.present(ip)) then
       if (np == 0) then
          if (present(errmsg)) then
             errmsg = 'no peaks found in the 2theta range'
             return
          end if
          call ferror('struct_powder','no peaks found in the 2theta range',faterr)
       end if

       allocate(io(np))
       do i = 1, np
          io(i) = i
       end do
       call qcksort(th2p,io,1,np)
       th2p = th2p(io)
       ip = ip(io)
       if (present(hvecp)) hvecp = hvecp(:,io)
       deallocate(io)
    end if

  end subroutine powder

  !> Calculate the radial distribution function.  On input, npts is
  !> the number of bins from the initial (0) to the final (rend)
  !> distance and sigma is the Gaussian broadening of the peaks. If
  !> ishard=.false., represent the tails of the peaks outside the plot
  !> range.  On output, t is the distance grid, and ih is the value of
  !> the RDF. This routine is based on:
  !>   Willighagen et al., Acta Cryst. B 61 (2005) 29.
  !> except using the sqrt of the atomic numbers instead of the
  !> charges.
  !>
  !> Optionally, if npairs0/ipairs0 are given, return the RDF of only
  !> the pairs of species given in the ipairs0 array. npairs0 is the
  !> number of selected pairs.
  !>
  !> If ihat is present, return the contribution of non-equivalent
  !> atom i to the RDF in ihat(:,i) (one half of each of the pairs it
  !> is in, times its multiplicity; they add up to ih).
  !>
  !> If intpeak is present, use intpeak(i) for the intensity of a peak
  !> associated with non-equivalent atom i, instead of its atomic
  !> number.
  module subroutine rdf(c,rini,rend,sigma,ishard,npts,t,ih,npairs0,ipairs0,ihat,intpeak)
    use global, only: atomeps
    use param, only: icrd_cart
    use tools_math, only: gaussian_window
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

    integer :: i, j, k, nat, iz, jz, kz, npairs, iaux
    integer :: idx, mmult, mza, klo, khi
    real*8 :: int, sigma2, tshift, imax, h
    logical :: found
    integer, allocatable :: eid(:), ipairs(:,:)
    real*8, allocatable :: dist(:), ihaux(:)

    real*8, parameter :: ieps = 1d-10

    ! set up the chosen pairs (ipairs(1,k) <= ipairs(2,k))
    npairs = 0
    if (present(npairs0) .and. present(ipairs0)) then
       npairs = npairs0
       if (npairs > 0) then
          allocate(ipairs(size(ipairs0,1),npairs))
          ipairs = ipairs0(:,1:npairs)
          do i = 1, npairs
             if (ipairs(2,i) < ipairs(1,i)) then
                iaux = ipairs(1,i)
                ipairs(1,i) = ipairs(2,i)
                ipairs(2,i) = iaux
             end if
          end do
       end if
    end if

    ! set up the space for atomic RDFs
    if (present(ihat)) then
       if (allocated(ihat)) deallocate(ihat)
       allocate(ihat(npts,c%nneq))
       ihat = 0d0
    end if

    ! sigma2 and tshift for soft RDFs
    sigma2 = sigma * sigma
    if (.not.ishard) then
       mmult = 0
       mza = 0
       do i = 1, c%nneq
          mmult = max(c%at(i)%mult,mmult)
          mza = max(c%spc(c%at(i)%is)%z,mza)
       end do
       imax = real(mmult,8) * real(mza,8)
       tshift = sigma * sqrt(abs(-2d0 * log(ieps/imax)))
    else
       tshift = 0d0
    end if

    ! prepare the grid limits
    if (allocated(t)) deallocate(t)
    if (allocated(ih)) deallocate(ih)
    allocate(t(npts),ih(npts),ihaux(npts))
    do i = 1, npts
       t(i) = rini + real(i-1,8) / real(npts-1,8) * (rend-rini)
    end do
    ih = 0d0
    ihaux = 0d0
    h = (rend-rini) / real(max(npts-1,1),8)

    ! calculate the radial distribution function for the crystal
    ! RDF(r) = 1/2 * sum_i=1...c%nneq mult_i * sum_j=1...nat sqrt(Zi*Zj) * delta(r-rij)
    ! (divided by c%ncel * r^2 if the system is a crystal).
    ! Every pair of atoms is visited twice, once from each atom, and
    ! contributes one half each time, so the result does not depend on
    ! the symmetry of the crystal.
    !$omp parallel do private(iz,nat,j,k,kz,jz,idx,found,int,ihaux,klo,khi) &
    !$omp firstprivate(eid,dist) reduction(+:ih) schedule(dynamic)
    do i = 1, c%nneq
       ! skip if the species of this atom is not in any of the chosen pairs
       if (npairs > 0) then
          if (.not.any(ipairs(1:2,1:npairs) == c%at(i)%is)) cycle
       end if
       iz = c%spc(c%at(i)%is)%z
       call c%list_near_atoms(c%at(i)%r,icrd_cart,.true.,nat,eid,dist,up2d=rend+tshift,nozero=.true.)

       do j = 1, nat
          ! skip if at a distance lower than rini or higher than rend
          if (dist(j) < rini-tshift .or. dist(j) > rend+tshift) cycle

          ! get info for this atom from the environment
          kz = c%atcel(eid(j))%is
          jz = c%spc(kz)%z
          idx = c%atcel(eid(j))%idx

          ! only the chosen pairs of species generate a peak
          if (npairs > 0) then
             found = .false.
             do k = 1, npairs
                if (ipairs(1,k) == min(c%at(i)%is,kz) .and. ipairs(2,k) == max(c%at(i)%is,kz)) then
                   found = .true.
                   exit
                end if
             end do
             if (.not.found) cycle
          end if

          ! factor of 1/2: this pair is visited twice
          if (present(intpeak)) then
             int = 0.5d0 * sqrt(intpeak(i) * intpeak(idx)) * c%at(i)%mult
          else
             int = 0.5d0 * sqrt(real(iz * jz,8)) * c%at(i)%mult
          end if
          ! (only the grid points where the Gaussian is not negligible)
          call gaussian_window(dist(j),sigma,rini,h,npts,klo,khi)
          if (klo > khi) cycle
          ihaux(klo:khi) = int * exp(-(t(klo:khi) - dist(j))**2 / 2d0 / sigma2)
          ih(klo:khi) = ih(klo:khi) + ihaux(klo:khi)
          if (present(ihat)) &
             ihat(klo:khi,i) = ihat(klo:khi,i) + ihaux(klo:khi)
       end do
    end do
    !$omp end parallel do
    if (.not.c%ismolecule) then
       do i = 1, npts
          if (abs(t(i)) < atomeps) cycle
          ih(i) = ih(i) / t(i)**2
          if (present(ihat)) &
             ihat(i,:) = ihat(i,:) / t(i)**2
       end do
       ih = ih / c%ncel
       if (present(ihat)) &
          ihat = ihat / c%ncel
    end if

  end subroutine rdf

  !> Calcualte the average minimum distances up to imax nearest
  !> neighbors.  Return the AMD vector (1:imax) in res.
  !> Widdowson et al., "Average Minimum Distances of Periodic Point Sets-Foundational Invariants for Mapping Periodic Crystals"
  !> Match. Commun. Math. Comput. Chem., 87 (2022) 529, doi:10.46793/match.87-3.529W
  !> Reference implementation: https://github.com/dwiddo/average-minimum-distance
  module subroutine amd(c,imax,res)
    use tools_io, only: string
    use param, only: icrd_crys
    class(crystal), intent(inout) :: c
    integer, intent(in) :: imax
    real*8, intent(out) :: res(imax)

    integer :: i, jini
    integer :: nat, imax_
    real*8, allocatable :: dist(:)
    logical :: ok

    ! initialize, check input and allocate
    imax_ = imax
    if (c%ismolecule .and. imax > c%ncel-1) imax_ = c%ncel - 1
    res = 0d0

    ! calculate the amd
    jini = 1
    do i = 1, c%nneq
       ok = .false.
       call c%list_near_atoms(c%at(i)%x,icrd_crys,.true.,nat,dist=dist,up2n=imax_,nozero=.true.)
       ! (in a molecule with few atoms, the rest of the vector is zero)
       nat = min(nat,imax_)
       res(1:nat) = res(1:nat) + c%at(i)%mult * dist(1:nat)
    end do
    res = res / real(c%ncel,8)

  end subroutine amd

  !> Initialize a cache of geometric structure factors for a crystal
  !> with nspc species. The cache covers all the reflections up to
  !> 2*theta = th2end (degrees) with wavelength lambda (angstrom) in
  !> any cell whose lengths are at most amax (bohr). If the cache
  !> would be too large, it is left uninitialized, and the structure
  !> factors are calculated every time.
  module subroutine xrpd_sfcache_init(s,nspc,th2end,lambda,amax)
    use param, only: pi, bohrtoa
    class(xrpd_sfcache), intent(inout) :: s
    integer, intent(in) :: nspc
    real*8, intent(in) :: th2end
    real*8, intent(in) :: lambda
    real*8, intent(in) :: amax(3)

    real*8 :: gmax, rh(3)
    integer :: istat

    real*8, parameter :: maxsize = 1d6 ! maximum number of structure factors in the cache

    call s%end()
    if (nspc <= 0) return

    ! a reciprocal lattice vector with length up to gmax has |h_i| <= a_i * gmax;
    ! only the reflections with h >= 0 are stored
    gmax = 2d0 * sin(0.5d0 * th2end * pi / 180d0) / (lambda / bohrtoa)
    rh = gmax * amax + 1d0
    if (real(nspc,8) * (rh(1) + 1d0) * (2d0 * rh(2) + 1d0) * (2d0 * rh(3) + 1d0) > maxsize) return
    s%hmax = floor(rh)
    allocate(s%g(nspc,0:s%hmax(1),-s%hmax(2):s%hmax(2),-s%hmax(3):s%hmax(3)),&
       s%have(0:s%hmax(1),-s%hmax(2):s%hmax(2),-s%hmax(3):s%hmax(3)),stat=istat)
    if (istat /= 0) then
       call s%end()
       return
    end if
    s%have = .false.
    s%isinit = .true.

  end subroutine xrpd_sfcache_init

  !> Terminate a cache of geometric structure factors.
  module subroutine xrpd_sfcache_end(s)
    class(xrpd_sfcache), intent(inout) :: s

    s%isinit = .false.
    s%hmax = 0
    if (allocated(s%g)) deallocate(s%g)
    if (allocated(s%have)) deallocate(s%have)

  end subroutine xrpd_sfcache_end

  !> Terminate an xrpd_peaklist object.
  module subroutine xrpd_peaklist_end(p)
    class(xrpd_peaklist), intent(inout) :: p

    p%npeak = 0
    p%haveth2limits = .false.
    p%havelambda = .false.
    p%havefpol = .false.
    p%havehvec = .false.
    p%havegradients = .false.
    p%havepeakshape = .false.
    p%lambda = 0d0
    p%fpol = 0d0
    p%th2ini = 0d0
    p%th2end = 0d0
    if (allocated(p%th2)) deallocate(p%th2)
    if (allocated(p%ip)) deallocate(p%ip)
    if (allocated(p%hvec)) deallocate(p%hvec)
    if (allocated(p%th2g)) deallocate(p%th2g)
    if (allocated(p%ipg)) deallocate(p%ipg)
    if (allocated(p%fwhm)) deallocate(p%fwhm)
    if (allocated(p%cgau)) deallocate(p%cgau)

  end subroutine xrpd_peaklist_end

  !> Return the list of powder peaks between the initial (th2ini0) and
  !> final (th2end0) 2*theta (in angles), with wavelength lambda0 (in
  !> angstrom) and polarization factor fpol. If usehvecp, calculate
  !> only the reflections in p%hvec (requires p%npeaks and p%hvec). If
  !> calcderivs, calculate derivatives and set p%th2g and p%ipg. If gg
  !> is present, use gg instead of the metric tensor from c; in that
  !> case, and if not usehvecp, only one reflection of each Friedel
  !> pair is returned (h and -h have the same angle and intensity, and
  !> the intensities are relative to the highest peak, so the pattern
  !> is the same). If sfc is present and initialized, use it as the
  !> cache of the geometric structure factors of c: the reflections
  !> not in the cache are calculated and added to it. The cache must
  !> be used only with crystals that have the same atoms as c at the
  !> same crystallographic coordinates. Return non-zero errmsg on
  !> error.
  module subroutine xrpd_peaks_from_crystal_powder(p,c,th2ini0,th2end0,lambda0,fpol,usehvecp,calcderivs,&
     errmsg,gg,sfc)
    use tools_math, only: matinv
    use tools, only: qcksort
    use types, only: realloc
    use param, only: pi, bohrtoa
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

    integer :: i
    logical :: usecache
    integer, allocatable :: nspcat(:)
    real*8, allocatable :: gcos(:), gsin(:)
    real*8 :: lambda, hvec(3)
    real*8 :: int, intg(6), th2, th2g(6), th2ini, th2end, smax, imax
    integer :: hmax, hcell, h, k, l, hlim(3)
    logical :: again
    integer, allocatable :: io(:)
    real*8 :: grtensor(3,3), ar(3), gmin2, gmax2, dh2
    integer, allocatable :: hvecini(:,:)
    integer :: nhvecini

    integer, parameter :: mp = 200
    real*8, parameter :: ieps = 1d-5

    ! consistency checks
    errmsg = ""
    if (.not.(lambda0 > 0d0 .and. th2ini0 >= 0d0 .and. th2ini0 < th2end0)) then
       errmsg = 'the wavelength must be positive and 0 <= th2ini < th2end'
       return
    end if
    if (usehvecp) then
       if (.not.p%havehvec.or..not.allocated(p%hvec).or.p%npeak<=0) then
          errmsg = 'requested usehvecp without hvec information'
          return
       end if
       nhvecini = p%npeak
       hvecini = p%hvec
    end if

    ! initialize angles and radiation
    call p%end()
    p%haveth2limits = .true.
    p%th2ini = th2ini0
    p%th2end = th2end0
    th2ini = th2ini0 * pi / 180d0
    th2end = th2end0 * pi / 180d0
    p%havelambda = .true.
    p%havefpol = .true.
    p%lambda = lambda0
    p%fpol = fpol

    ! grtensor and ar
    if (present(gg)) then
       grtensor = gg
       call matinv(grtensor,3)
       do i = 1, 3
          ar(i) = sqrt(grtensor(i,i))
       end do
    else
       grtensor = c%grtensor
       ar = c%ar
    end if

    ! allocate peak list and initialize output
    p%havehvec = .true.
    p%havegradients = calcderivs
    if (usehvecp) then
       p%npeak = nhvecini
       allocate(p%th2(p%npeak),p%ip(p%npeak))
       if (calcderivs) allocate(p%th2g(6,p%npeak),p%ipg(6,p%npeak))
    else
       if (allocated(p%hvec)) deallocate(p%hvec)
       allocate(p%th2(mp),p%ip(mp),p%hvec(3,mp))
       if (calcderivs) allocate(p%th2g(6,mp),p%ipg(6,mp))
    end if

    ! number of atoms of each species and geometric structure factors
    allocate(nspcat(c%nspc),gcos(c%nspc),gsin(c%nspc))
    nspcat = 0
    do i = 1, c%ncel
       nspcat(c%atcel(i)%is) = nspcat(c%atcel(i)%is) + 1
    end do
    usecache = .false.
    if (present(sfc)) then
       if (sfc%isinit) usecache = (size(sfc%g,1) == c%nspc)
    end if

    ! metric tensor, cell limits, convert lambda to bohr
    lambda = lambda0 / bohrtoa
    smax = sin(min(th2end,pi)/2d0)
    hmax = 2*ceiling(2*smax/lambda/minval(ar))

    ! calculate the intensities
    if (.not.usehvecp .and. present(gg)) then
       ! Variable-cell evaluation: the reflections in the 2*theta
       ! range for the cell given by gg, one of each Friedel pair
       ! (the first non-zero index is positive). A reciprocal lattice
       ! vector with length up to gmax has |h_i| <= |a_i| * gmax,
       ! with a_i the lattice vectors. Screen by length before
       ! calculating the intensity (the exact test is in
       ! run_function_body).
       p%npeak = 0
       gmax2 = (2d0 * smax / lambda)**2
       gmin2 = (2d0 * sin(th2ini/2d0) / lambda)**2
       do i = 1, 3
          hlim(i) = floor(2d0 * smax / lambda * sqrt(gg(i,i))) + 1
       end do
       do h = 0, hlim(1)
          do k = -hlim(2), hlim(2)
             do l = -hlim(3), hlim(3)
                if (h == 0 .and. (k < 0 .or. (k == 0 .and. l <= 0))) cycle
                dh2 = grtensor(1,1) * h * h + grtensor(2,2) * k * k + grtensor(3,3) * l * l + &
                   2d0 * (grtensor(1,2) * h * k + grtensor(1,3) * h * l + grtensor(2,3) * k * l)
                if (dh2 > gmax2 * (1d0 + 1d-8) .or. dh2 < gmin2 * (1d0 - 1d-8)) cycle
                hvec = real((/h,k,l/),8)
                call run_function_body()
                if (len_trim(errmsg) > 0) return
                if (int > ieps) call store_peak()
             end do
          end do
       end do
    elseif (.not.usehvecp) then
       p%npeak = 0
       hcell = 0
       again = .true.
       do while (again)
          hcell = hcell + 1
          again = (hcell <= hmax)
          do h = -hcell, hcell
             do k = -hcell, hcell
                do l = -hcell, hcell
                   if (abs(h)/=hcell.and.abs(k)/=hcell.and.abs(l)/=hcell) cycle

                   ! calculate this reciprocal lattice vector
                   hvec = real((/h,k,l/),8)
                   call run_function_body()
                   if (len_trim(errmsg) > 0) return

                   ! sum the peak
                   if (int > ieps) then
                      again = .true.
                      call store_peak()
                   end if
                end do
             end do
          end do
       end do
    else
       p%hvec = hvecini
       do i = 1, p%npeak
          hvec = real(p%hvec(:,i),8)
          call run_function_body()
          if (len_trim(errmsg) > 0) return
          p%th2(i) = th2
          p%ip(i) = int
          if (calcderivs) then
             p%th2g(:,i) = th2g
             p%ipg(:,i) = intg
          end if
       end do
    end if
    if (.not.usehvecp) then
       ! shrink the arrays to the number of peaks
       call realloc(p%th2,p%npeak)
       call realloc(p%ip,p%npeak)
       call realloc(p%hvec,3,p%npeak)
       if (calcderivs) then
          call realloc(p%th2g,6,p%npeak)
          call realloc(p%ipg,6,p%npeak)
       end if
    end if

    ! sort the peaks
    allocate(io(p%npeak))
    do i = 1, p%npeak
       io(i) = i
    end do
    call qcksort(p%th2,io,1,p%npeak)
    p%th2 = p%th2(io)
    p%ip = p%ip(io)
    p%hvec = p%hvec(:,io)
    if (calcderivs) then
       p%th2g = p%th2g(:,io)
       p%ipg = p%ipg(:,io)
    end if
    deallocate(io)

    ! scale the angles
    p%th2 = p%th2 * 180d0 / pi
    if (calcderivs) p%th2g = p%th2g * 180d0 / pi

    ! normalize the intensities (highest peak is 100); if they are all
    ! zero, leave them
    imax = maxval(p%ip(1:p%npeak))
    if (imax > 0d0) then
       p%ip = p%ip / imax * 100d0
       if (calcderivs) p%ipg = p%ipg / imax * 100d0
    end if

  contains
    !> Add the current reflection (hvec, th2, int, and gradients) to
    !> the list.
    subroutine store_peak()

      p%npeak = p%npeak + 1
      if (p%npeak > size(p%th2,1)) then
         call realloc(p%th2,2*p%npeak)
         call realloc(p%ip,2*p%npeak)
         call realloc(p%hvec,3,2*p%npeak)
         if (calcderivs) then
            call realloc(p%th2g,6,2*p%npeak)
            call realloc(p%ipg,6,2*p%npeak)
         end if
      end if
      p%th2(p%npeak) = th2
      p%ip(p%npeak) = int
      p%hvec(:,p%npeak) = nint(hvec)
      if (calcderivs) then
         p%th2g(:,p%npeak) = th2g
         p%ipg(:,p%npeak) = intg
      end if

    end subroutine store_peak

    subroutine run_function_body()
      real*8 :: ffacg(6), afac, mcorr, mcorrg(6)
      real*8 :: cterm, sterm, ctermg(6), stermg(6), ffac, dffac
      real*8 :: dhv(3), dhm(6), sthlam, sthlamg(6)
      real*8 :: th, dh, sth, cth, cth2
      integer :: is

      ! initialize
      int = 0d0
      intg = 0d0
      th = 0d0
      th2 = 0d0
      th2g = 0d0

      ! plane distance and derivatives
      dh = sqrt(dot_product(hvec,matmul(grtensor,hvec)))
      if (calcderivs) then
         dhv = matmul(grtensor,hvec)
         dhm(1) = dhv(1) * dhv(1)
         dhm(2) = dhv(1) * dhv(2)
         dhm(3) = dhv(1) * dhv(3)
         dhm(4) = dhv(2) * dhv(2)
         dhm(5) = dhv(2) * dhv(3)
         dhm(6) = dhv(3) * dhv(3)
         dhm = -0.5d0 * dhm / dh
      end if

      ! the theta is not outside the spectrum range
      sth = 0.5d0 * lambda * dh
      if (abs(sth) > 1d0) return
      if (.not.usehvecp .and. abs(sth) > smax) return
      th = asin(sth)
      th2 = 2d0 * th
      if (.not.usehvecp .and. (th2 < th2ini .or. th2 > th2end)) return
      cth = cos(th)
      if (calcderivs) &
         th2g = 2d0 * sth / (cth * dh) * dhm

      ! sin(theta)/lambda in 1/angstrom (the variable of the form
      ! factors) and its derivatives
      sthlam = dh / bohrtoa / 2d0
      if (calcderivs) sthlamg = dhm / (2d0 * bohrtoa)

      ! geometric structure factors: the sum of exp(i*k*x) over the
      ! atoms of each species
      call geometric_sf()

      ! calculate the raw intensity for this (hkl): atomic form
      ! factors of the species times the geometric structure factors
      cterm = 0d0
      sterm = 0d0
      if (calcderivs) then
         ctermg = 0d0
         stermg = 0d0
      end if
      do is = 1, c%nspc
         if (nspcat(is) == 0) cycle
         if (.not.form_factor(c%spc(is)%z,sthlam,ffac,dffac)) then
            errmsg = 'invalid Z -> no atomic scattering factors'
            return
         end if
         if (calcderivs) ffacg = dffac * sthlamg

         cterm = cterm + ffac * gcos(is)
         sterm = sterm + ffac * gsin(is)
         if (calcderivs) then
            ctermg = ctermg + ffacg * gcos(is)
            stermg = stermg + ffacg * gsin(is)
         end if
      end do
      int = cterm*cterm + sterm*sterm
      if (calcderivs) &
         intg = 2d0 * (cterm * ctermg + sterm * stermg)

      ! lorentz-polarization correction.
      ! this formula is compatible with Pecharsky, IuCR
      ! website, and the Fox, gdis, and dioptas implementations
      cth2 = cth*cth-sth*sth
      afac = (1-fpol) / (1+fpol)
      mcorr = (1 + afac * cth2 * cth2) / (1 + afac) / cth / (sth*sth)
      if (calcderivs) then
         mcorrg = 0.5d0 * (- 8 * afac * cth2 / ((1+afac) * sth) - mcorr * cth / sth - mcorr * cth2 / (sth * cth)) * th2g
         intg = intg * mcorr + int * mcorrg
      end if
      int = int * mcorr

    end subroutine run_function_body

    !> Calculate the geometric structure factors of the species for
    !> the current reflection (hvec): gcos + i * gsin. They do not
    !> depend on the cell: if the cache is in use, take them from the
    !> cache or add them to it. The cache has the reflections with
    !> h >= 0; the others are calculated every time.
    subroutine geometric_sf()
      integer :: i, is, ih(3)
      real*8 :: kx
      logical :: incache

      incache = .false.
      if (usecache) then
         ih = nint(hvec)
         incache = (ih(1) >= 0 .and. all(abs(ih) <= sfc%hmax))
      end if
      if (incache) then
         if (sfc%have(ih(1),ih(2),ih(3))) then
            gcos = real(sfc%g(:,ih(1),ih(2),ih(3)),8)
            gsin = aimag(sfc%g(:,ih(1),ih(2),ih(3)))
            return
         end if
      end if

      gcos = 0d0
      gsin = 0d0
      do i = 1, c%ncel
         is = c%atcel(i)%is
         kx = 2d0 * pi * dot_product(hvec,c%atcel(i)%x)
         gcos(is) = gcos(is) + cos(kx)
         gsin(is) = gsin(is) + sin(kx)
      end do

      if (incache) then
         sfc%g(:,ih(1),ih(2),ih(3)) = cmplx(gcos,gsin,8)
         sfc%have(ih(1),ih(2),ih(3)) = .true.
      end if

    end subroutine geometric_sf

  end subroutine xrpd_peaks_from_crystal_powder

  !> Read the XRPD peaks from a peaks file. The peaks are sorted by th2
  !> on output. If error, return non-zero-length errmsg.
  module subroutine xrpd_peaks_from_peaks_file(p,file,errmsg)
    use tools_io, only: fopen_read, getline, isreal, fclose, getword, lower, isreal
    use types, only: realloc
    class(xrpd_peaklist), intent(inout) :: p
    character*(*), intent(in) :: file
    character(len=:), allocatable, intent(out) :: errmsg

    integer :: lu, lp
    character(len=:), allocatable :: line, word
    real*8 :: r1, r2
    logical :: ok
    logical :: readat(4)

    integer, parameter :: mpeak = 1000

    ! initialize output
    errmsg = ""
    call p%end()

    ! read the pattern from the peaks file
    readat = .false.
    p%havepeakshape = .true.
    allocate(p%th2(mpeak),p%ip(mpeak),p%fwhm(mpeak),p%cgau(mpeak))
    lu = fopen_read(file,errstop=.false.)
    if (lu < 0) then
       errmsg = "error opening file: " // trim(file)
       call p%end()
       return
    end if
    do while (getline(lu,line))
       if (line(1:1) == "@") then
          ! interpret special keywords (unknown keywords are ignored)
          lp = 1
          word = getword(line,lp)
          word = lower(word)
          ok = .true.
          if (word == "@th2ini") then
             ok = isreal(p%th2ini,line,lp)
             readat(1) = .true.
          elseif (word == "@th2end") then
             ok = isreal(p%th2end,line,lp)
             readat(2) = .true.
          elseif (word == "@lambda") then
             ok = isreal(p%lambda,line,lp)
             readat(3) = .true.
          elseif (word == "@fpol") then
             ok = isreal(p%fpol,line,lp)
             readat(4) = .true.
          end if
          if (.not.ok) then
             errmsg = "Error reading keyword symbol: " // word
             call fclose(lu)
             return
          end if
          cycle
       end if

       lp = 1
       ok = isreal(r1,line,lp)
       ok = ok .and. isreal(r2,line,lp)
       if (.not.ok) then
          errmsg = "invalid input in peaks file"
          call fclose(lu)
          return
       end if
       p%npeak = p%npeak + 1
       if (p%npeak > size(p%th2,1)) then
          call realloc(p%th2,2*p%npeak)
          call realloc(p%ip,2*p%npeak)
          if (p%havepeakshape) then
             call realloc(p%fwhm,2*p%npeak)
             call realloc(p%cgau,2*p%npeak)
          end if
       end if
       p%th2(p%npeak) = r1
       p%ip(p%npeak) = r2

       if (p%havepeakshape) then
          ok = isreal(r1,line,lp)
          ok = ok .and. isreal(r2,line,lp)
          ! (no peak shape if the columns are missing, or they are not a
          ! FWHM and a Gaussian fraction)
          if (ok) ok = (r1 > 0d0 .and. r2 >= 0d0 .and. r2 <= 1d0)
          if (.not.ok) then
             p%havepeakshape = .false.
             if (allocated(p%fwhm)) deallocate(p%fwhm)
             if (allocated(p%cgau)) deallocate(p%cgau)
          else
             p%fwhm(p%npeak) = r1
             p%cgau(p%npeak) = r2
          end if
       end if
    end do
    call fclose(lu)
    call realloc(p%th2,p%npeak)
    call realloc(p%ip,p%npeak)
    if (allocated(p%fwhm)) call realloc(p%fwhm,p%npeak)
    if (allocated(p%cgau)) call realloc(p%cgau,p%npeak)

    ! process at symbols
    if (readat(1) .neqv. readat(2)) then
       errmsg = "@th2ini and @th2end must be given together in peaks file: " // trim(file)
       return
    end if
    p%haveth2limits = readat(1)
    p%havelambda = readat(3)
    p%havefpol = readat(4)
    if (p%haveth2limits) then
       p%th2ini = max(p%th2ini,0d0)
       p%th2end = min(p%th2end,180d0)
       if (p%th2ini >= p%th2end) then
          errmsg = "invalid @th2ini/@th2end in peaks file: " // trim(file)
          return
       end if
    end if
    if (p%havelambda) then
       if (p%lambda <= 0d0) then
          errmsg = "invalid @lambda in peaks file: " // trim(file)
          return
       end if
    end if
    if (p%havefpol) then
       if (p%fpol < 0d0 .or. p%fpol > 1d0) then
          errmsg = "invalid @fpol in peaks file: " // trim(file)
          return
       end if
    end if

    ! sort the peaks
    call p%sort()

    ! check the angles
    if (p%npeak > 0) then
       if (p%th2(1) < 0d0 .or. p%th2(p%npeak) >= 180d0) then
          errmsg = "invalid 2*theta in peaks file (must be between 0 and 180 degrees): " // trim(file)
          return
       end if
    end if

  end subroutine xrpd_peaks_from_peaks_file

  !> Fit XRPD profile data from an xy file (xyfile) and return the
  !> peak list in p and the RMS of the fit in rms: read the file and
  !> fit the profile with xrpd_peaks_from_profile, which has the
  !> description of the optional arguments. If an error occurs,
  !> return a non-zero errmsg with the error description.
  module subroutine xrpd_peaks_from_profile_file(p,xyfile,rms,errmsg,verbose0,&
     ymax_detect0,nadj0,pkinput,xorig,yorig,ycalc,lambda0,fwhmmax0,dropbroad0,nbroad,fbroad)
    use tools_io, only: uout, file_read_xy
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

    integer :: n
    real*8, allocatable :: x(:), y(:)

    rms = huge(1d0)
    if (present(nbroad)) nbroad = 0
    if (present(fbroad)) fbroad = 0d0

    ! read the pattern
    if (present(verbose0)) then
       if (verbose0) &
          write (uout,'("+ Reading the pattern from xy file: ",A)') trim(xyfile)
    end if
    call file_read_xy(xyfile,n,x,y,errmsg)
    if (len_trim(errmsg) > 0) return

    ! fit it (file_read_xy leaves room in the arrays)
    call p%from_profile(x(1:n),y(1:n),rms,errmsg,verbose0,ymax_detect0,nadj0,pkinput,xorig,yorig,ycalc,&
       lambda0,fwhmmax0,dropbroad0,nbroad,fbroad)

  end subroutine xrpd_peaks_from_profile_file

  !> Fit the XRPD profile given by the 2*theta (x0, degrees, in
  !> increasing order) and the intensities (y0) of its points, and
  !> return the peak list in p and the RMS of the fit in rms. The
  !> profile model uses a sum of pseudo-Voigt functions. If an error
  !> occurs, return the a non-zero errmsg with the error description.
  !> The fit can be cancelled (abort_poll in global): it returns with
  !> an errmsg. It counts its progress (progress_start in global) in
  !> minimizations. Optional arguments:
  !> - verbose0: if present and true, write progress messages to stdout.
  !> - ymax_detect0: a candidate peak is added to the initial model if
  !>   the maximum is higher than ymax_detect0. If -huge(1d0), use the
  !>   default value (median of the profile intensities).
  !> - nadj0: a candidate peak is added if the maximum is surrounded by
  !>   nadj0 points on either side with smaller intensity (1 or 2). If
  !>   not positive, use the default value (2).
  !> - pkinput: use a peak list as the initial model (nadj0 and ymax_detect0
  !>   are not used if pkinput is given).
  !> - xorig/yorig: return the points of the pattern used in the fit
  !>   (the intensities are shifted to make them all non-negative).
  !> - ycalc: return the fitted pattern.
  !> - lambda0: wavelength of the pattern (angstrom). If present,
  !>   positive, and different from the reference (xrpd_lambda_def),
  !>   the pattern is fitted using the angles of the reflections at the
  !>   reference wavelength, so the widths used by the fit (fwhmmax0
  !>   and the internal defaults) mean the same for any wavelength. The
  !>   areas of the peaks are not affected, and the peak list, xorig,
  !>   yorig, ycalc, and rms are given in the angles of the pattern.
  !>   The points beyond the highest angle observable with the
  !>   reference wavelength are not used.
  !> - fwhmmax0: maximum FWHM of a peak (degrees at the reference
  !>   wavelength if lambda0 is used). If absent or not positive, use
  !>   the default (0.6).
  !> - dropbroad0: if present and true, the components whose FWHM is at
  !>   the maximum are not included in the peak list (they are part of
  !>   ycalc).
  !> - nbroad, fbroad: number of components whose FWHM is at the
  !>   maximum and fraction of the total area they carry.
  module subroutine xrpd_peaks_from_profile(p,x0,y0,rms,errmsg,verbose0,&
     ymax_detect0,nadj0,pkinput,xorig,yorig,ycalc,lambda0,fwhmmax0,dropbroad0,nbroad,fbroad)
#ifdef HAVE_NLOPT
    use global, only: abort_poll, abort_requested, progress_start, progress_step
    use param, only: pi
    use tools, only: qcksort
    use tools_io, only: uout, string
    use types, only: realloc
    use nlopt_f, only: NLOPT_LD_CCSAQ, NLOPT_LD_MMA
#endif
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

    ! bail out if NLOPT is not available
#ifndef HAVE_NLOPT
    errmsg = "xrpd_peaks_from_profile can only be used if nlopt is available"
    rms = huge(1d0)
    if (present(nbroad)) nbroad = 0
    if (present(fbroad)) fbroad = 0d0
    return
#else

    integer :: ii, i, ip, n, nprm, nprml
    integer, allocatable :: pid(:), io(:)
    real*8, allocatable :: x(:), y(:), pth2(:), phei(:), prm(:), lb(:), ub(:), yfit(:), ysum(:)
    real*8, allocatable :: yread(:), xnat(:), jac(:)
    real*8 :: fac, minx, maxx, maxy, ssq, maxa, xdif, xshift, ymean
    real*8 :: lambda, fwhm_max, fwhm_max_prefit, th2max, atot, abroad
    logical :: ok, convert, dropbroad
    logical, allocatable :: mask(:)
    integer :: npeaks, npeaks_, nb
    type(xrpd_peaklist) :: pkin
    integer*8 :: opt
    integer :: ires
    logical :: verbose
    real*8 :: ymax_detect
    integer :: nadj

    integer, parameter :: main_algorithm = NLOPT_LD_CCSAQ
    integer, parameter :: fallback_algorithm = NLOPT_LD_MMA
    real*8, parameter :: ftol_eps = 1d-8
    real*8, parameter :: xtol_eps_abs(4) = (/1d-4,1d-8,1d-8,1d-4/) ! 2th, fwhm, eta, Int
    real*8, parameter :: fwhm_max_def = 0.6d0 ! maximum peak FWHM (default)
    real*8, parameter :: fwhm_max_prefit_def = 0.1d0 ! maximum peak FWHM in prefit
    real*8, parameter :: fwhm_broad = 0.99d0 ! a component is broad if its FWHM is above this fraction of the maximum
    real*8, parameter :: fwhm_min = 1d-5 ! minimum peak FWHM
    real*8, parameter :: area_peak_filter = 1d-4
    real*8, parameter :: gamma_default = 0.1d0
    real*8, parameter :: eta_default = 0.0d0
    integer, parameter :: prefit_percentile = 4
    character(len=*), parameter :: cancelmsg = "the fit was cancelled"

    ! process input
    errmsg = ""
    rms = huge(1d0)
    verbose = .false.
    if (present(verbose0)) verbose = verbose0
    ymax_detect = -huge(1d0)
    if (present(ymax_detect0)) ymax_detect = ymax_detect0
    nadj = 2
    if (present(nadj0)) then
       if (nadj0 > 0) nadj = nadj0
    end if
    fwhm_max = fwhm_max_def
    if (present(fwhmmax0)) then
       if (fwhmmax0 > 0d0) fwhm_max = fwhmmax0
    end if
    fwhm_max_prefit = min(fwhm_max_prefit_def,fwhm_max)
    dropbroad = .false.
    if (present(dropbroad0)) dropbroad = dropbroad0
    lambda = xrpd_lambda_def
    if (present(lambda0)) then
       if (lambda0 > 0d0) lambda = lambda0
    end if
    convert = (abs(lambda - xrpd_lambda_def) >= xrpd_lambda_eps)
    if (present(nbroad)) nbroad = 0
    if (present(fbroad)) fbroad = 0d0
    if (fwhm_max <= fwhm_min) then
       errmsg = "the maximum FWHM is too small"
       return
    end if
    if (.not.present(pkinput) .and. nadj /= 1 .and. nadj /= 2) then
       errmsg = "the number of adjacent points (nadj) must be 1 or 2"
       return
    end if

    ! the pattern
    n = size(x0,1)
    if (n < 5 .or. size(y0,1) /= n) then
       errmsg = "not enough points in the pattern"
       return
    end if
    if (any(x0(2:n) < x0(1:n-1))) then
       errmsg = "the 2*theta in the pattern must be in increasing order"
       return
    end if
    x = x0
    y = y0

    ! make sure there are no negative points in the profile
    y = y - min(minval(y),0d0)

    ! if default ymax_detect, use the median of the data
    if (ymax_detect == -huge(1d0)) then
       ymean = sum(y - minval(y))/size(y,1)

       ! straightforward calculation of the median
       ysum = y
       allocate(io(n))
       do i = 1, n
          io(i) = i
       end do
       call qcksort(ysum,io,1,n)
       if (mod(n,2) == 0) then
          ymax_detect = 0.5d0 * (ysum(io(n/2)) + ysum(io(n/2+1)))
       else
          ymax_detect = ysum(io(n/2+1))
       end if
       deallocate(io,ysum)
    end if

    ! Fit the pattern using the angles of the reflections at the
    ! reference wavelength: convert the angles of the pattern (xnat)
    ! to x and scale the intensities by the jacobian (jac), to
    ! preserve the areas. Without conversion, x = xnat and jac = 1.
    if (convert) then
       th2max = xrpd_th2_max(lambda)
       mask = (x < th2max)
       if (.not.all(mask)) then
          if (verbose) &
             write (uout,'("+ Points beyond the highest 2*theta observable at the reference wavelength (",A,"), not used: ",A)') &
                string(th2max,'f',decimal=4), string(count(.not.mask))
          x = pack(x,mask)
          y = pack(y,mask)
          n = size(x,1)
       end if
       if (n < 5) then
          errmsg = "not enough points in the pattern at angles observable with the reference wavelength"
          return
       end if
    end if
    allocate(jac(n))
    xnat = x
    call xrpd_th2_change_lambda(xnat,lambda,xrpd_lambda_def,x,jac)
    y = y / jac
    if (convert .and. verbose) then
       write (uout,'("+ Fitting the pattern in the 2*theta at the reference wavelength (ang): ",A)') &
          string(xrpd_lambda_def,'f',decimal=6)
       write (uout,'("  2*theta range at the reference wavelength: ",A," ",A)') &
          string(x(1),'f',decimal=4), string(x(n),'f',decimal=4)
       write (uout,'("  The angles in the messages of the fit are at the reference wavelength, and those in")')
       write (uout,'("  the final list of peaks are at the wavelength of the pattern.")')
    end if
    yread = y
    minx = minval(x)
    maxx = maxval(x)
    maxy = maxval(y)

    if (.not.present(pkinput)) then
       ! In the fit of detected peaks, the minimum FWHM is the step
       ! of the pattern: if the maximum is not above it, the broad
       ! components cannot be told from the rest.
       if (dropbroad .and. (maxx - minx) / real(n-1,8) >= fwhm_broad * fwhm_max) then
          errmsg = "broad components cannot be dropped: the maximum FWHM is not larger than the step of the pattern"
          return
       end if

       ! auto-detect the peaks
       if (verbose) &
          write (uout,'("+ Auto-detecting the peaks")')
       npeaks = 0
       allocate(pth2(100),pid(100),phei(100))
       if (verbose) then
          write (uout,'("  Minimum intensity cutoff for peak detection: ",A)') &
             string(ymax_detect,'f',decimal=4)
       end if
       do i = 3, n-2
          if (nadj == 2) then
             ok = (y(i) * jac(i) > ymax_detect .and. y(i) > y(i-1) .and. y(i) > y(i-2) .and. y(i) > y(i+1) .and.&
                y(i) > y(i+2))
          else
             ok = (y(i) * jac(i) > ymax_detect .and. y(i) > y(i-1) .and. y(i) > y(i+1))
          end if
          if (ok) then
             npeaks = npeaks + 1
             if (npeaks > size(pth2,1)) then
                call realloc(pth2,2*npeaks)
                call realloc(pid,2*npeaks)
                call realloc(phei,2*npeaks)
             end if
             pth2(npeaks) = x(i)
             phei(npeaks) = y(i)
             pid(npeaks) = i
          end if
       end do
       call realloc(pth2,npeaks)
       call realloc(pid,npeaks)
       call realloc(phei,npeaks)
       if (verbose) &
          write (uout,'("  Peaks detected: ",A)') string(npeaks)
       if (npeaks == 0) then
          errmsg = "no peaks detected in the pattern (the intensity cutoff for peak detection may be too high)"
          return
       end if

       ! sort the peaks from highest to lowest
       allocate(io(npeaks))
       do i = 1, npeaks
          io(i) = i
       end do
       call qcksort(phei,io,1,npeaks)
       pth2 = pth2(io(npeaks:1:-1))
       phei = phei(io(npeaks:1:-1))
       pid = pid(io(npeaks:1:-1))
       deallocate(io)

       ! prepare the parameter list
       fac = eta_default * 2 * sqrt(log(2d0)) / (sqrt(pi) * gamma_default) + &
          (1-eta_default) * 2 / (pi * gamma_default)
       allocate(prm(4*npeaks),lb(4*npeaks),ub(4*npeaks))
       nprm = 0
       do i = 1, npeaks
          ! peak position (2*theta)
          nprm = nprm + 1
          prm(nprm) = pth2(i)
          if (pid(i) == 1) then
             lb(nprm) = x(1) - 1d-10
             ub(nprm) = pth2(i) + 2 * (x(pid(i)+1) - pth2(i))
          elseif (pid(i) == n) then
             lb(nprm) = pth2(i) - 2 * (pth2(i) - x(pid(i)-1))
             ub(nprm) = x(n) + 1d-10
          else
             lb(nprm) = pth2(i) - 2 * (pth2(i) - x(pid(i)-1))
             ub(nprm) = pth2(i) + 2 * (x(pid(i)+1) - pth2(i))
          end if

          ! peak FWHM (gamma)
          nprm = nprm + 1
          lb(nprm) = fwhm_min
          if (i <= npeaks/prefit_percentile) then
             ub(nprm) = fwhm_max_prefit
          else
             ub(nprm) = fwhm_max
          end if
          prm(nprm) = min(gamma_default,ub(nprm))

          ! Gaussian/Lorentz coefficient (eta)
          nprm = nprm + 1
          prm(nprm) = eta_default
          lb(nprm) = 0d0
          ub(nprm) = 1d0

          ! peak area
          nprm = nprm + 1
          prm(nprm) = phei(i) / fac
          lb(nprm) = 0d0
          ub(nprm) = (maxx-minx) * maxy
       end do

       ! pre-fit the peaks (the progress: each of them, and the fit
       ! of the whole pattern)
       if (verbose)&
          write (uout,'(/"+++ Pre-fitting peaks (this make take some time...)")')
       call progress_start(npeaks + 1,"minimizations")
       allocate(yfit(n),ysum(n))
       ysum = 0d0
       do ip = 1, npeaks
          ! number of parameters
          nprml = 4

          ! Prepare fitting data. The initial area of this peak is
          ! from the height of what is left of the pattern. If
          ! nothing is left at the peak, keep the area from the
          ! height of the pattern: with a zero area the peak does not
          ! move in the minimization and is lost.
          y = yread - ysum
          if (y(pid(ip)) > 0d0) prm(4*ip) = y(pid(ip)) / fac
          prm(4*ip) = min(prm(4*ip),ub(4*ip))

          ! run the minimization
          call minimize(nprml,prm(4*(ip-1)+1:4*ip),lb(4*(ip-1)+1:4*ip),ub(4*(ip-1)+1:4*ip),.true.,ssq,ires)
          if (abort_requested) then
             errmsg = cancelmsg
             return
          end if
          call progress_step()

          ! output message
          if (ires < 0) then
             call nlopt_errmsg(ires,errmsg)
             if (verbose) &
                write (uout,'(A)') errmsg
             return
          end if

          ! output peak
          rms = sqrt(ssq / real(n,8))
          if (verbose) then
             write (uout,'("Peak ",A,": center=",A," fwhm=",A," gaussian_ratio=",A," area=",A," rms=",A)') &
                string(ip), string(prm(4*(ip-1)+1),'f',decimal=4), string(prm(4*(ip-1)+2),'f',decimal=4),&
                string(prm(4*(ip-1)+3),'f',decimal=4), string(prm(4*(ip-1)+4),'f',decimal=4),&
                string(rms,'e',decimal=4)
          end if

          ! calculate final profile and sum it
          call ffit(ssq,4,prm(4*(ip-1)+1:4*ip),prm(4*(ip-1)+1:4*ip),0,0.)
          ysum = ysum + yfit

          ! lu = fopen_write("fit.dat")
          ! write (lu,'("## x y yfit std-resid")')
          ! do i = 1, n
          !    write (lu,'(3(A," "))') string(x(i),'f',decimal=10), string(yread(i),'f',decimal=10),&
          !       string(ysum(i),'f',decimal=10)
          ! end do
          ! call fclose(lu)
       end do
       y = yread
       rms = sqrt(sum(((ysum - yread) * jac)**2) / real(n,8))
       if (ires < 0) then
          errmsg = "FAILURE in the prefitting stage"
          return
       end if
       if (verbose) then
          write (uout,'("+ Finished pre-fitting peaks.")')
          write (uout,'("+ RMS of the fit (after prefit) = ",A)') string(rms,'f',decimal=4)
       end if

       ! prune the peaks
       maxa = maxval(prm(4:nprm:4))
       npeaks_ = 0
       do i = 1, npeaks
          if (abs(prm(4*(i-1)+4) / maxa * 100d0) > area_peak_filter) then
             npeaks_ = npeaks_ + 1
             prm(4*(npeaks_-1)+1:4*npeaks_) = prm(4*(i-1)+1:4*i)
             lb(4*(npeaks_-1)+1:4*npeaks_) = lb(4*(i-1)+1:4*i)
             ub(4*(npeaks_-1)+1:4*npeaks_) = ub(4*(i-1)+1:4*i)
          end if
       end do
       npeaks = npeaks_
       nprm = 4*npeaks
       call realloc(prm,nprm)
       call realloc(lb,nprm)
       call realloc(ub,nprm)
       if (verbose) &
          write (uout,'("+ Number of peaks after pruning: ",A/)') string(npeaks)

       ! put back the maximum FWHM for all peaks and set the minimum at
       ! one average distance between x-points
       xdif = (maxx - minx) / real(n-1,8)
       do i = 1, npeaks
          ub(4*(i-1)+2) = fwhm_max
          lb(4*(i-1)+2) = min(xdif,0.99d0*fwhm_max)
          prm(4*(i-1)+2) = min(max(prm(4*(i-1)+2),lb(4*(i-1)+2)),ub(4*(i-1)+2))
       end do
    else
       ! the input peaks, at the angles of the fit (the progress: the
       ! fit of the whole pattern)
       call progress_start(1,"minimizations")
       pkin = pkinput
       if (convert) call pkin%change_lambda(lambda,xrpd_lambda_def)
       if (pkin%npeak == 0) then
          errmsg = "no peaks in the input peak list"
          return
       end if

       ! sort the peaks from highest to lowest
       npeaks = pkin%npeak
       allocate(io(npeaks),phei(npeaks))
       do i = 1, npeaks
          io(i) = i
          phei(i) = -pkin%ip(i)
       end do
       call qcksort(phei,io,1,npeaks)
       deallocate(phei)

       ! prepare the parameter list
       fac = eta_default * 2 * sqrt(log(2d0)) / (sqrt(pi) * gamma_default) + &
          (1-eta_default) * 2 / (pi * gamma_default)
       allocate(prm(4*npeaks),lb(4*npeaks),ub(4*npeaks))
       nprm = 0
       xshift = sum(x(2:n) - x(1:n-1)) / real(n-1,8)
       do ii = 1, npeaks
          i = io(ii)
          ! peak position (2*theta)
          nprm = nprm + 1
          prm(nprm) = pkin%th2(i)
          lb(nprm) = prm(nprm) - 2*xshift
          ub(nprm) = prm(nprm) + 2*xshift

          ! peak FWHM (gamma)
          nprm = nprm + 1
          if (pkin%havepeakshape) then
             prm(nprm) = pkin%fwhm(i)
          else
             prm(nprm) = gamma_default
          end if
          lb(nprm) = fwhm_min
          ub(nprm) = fwhm_max
          prm(nprm) = min(max(prm(nprm),lb(nprm)),ub(nprm))

          ! Gaussian/Lorentz coefficient (eta)
          nprm = nprm + 1
          if (pkin%havepeakshape) then
             prm(nprm) = pkin%cgau(i)
          else
             prm(nprm) = 0d0
          end if
          lb(nprm) = 0d0
          ub(nprm) = 1d0
          prm(nprm) = min(max(prm(nprm),lb(nprm)),ub(nprm))

          ! peak area
          nprm = nprm + 1
          lb(nprm) = 0d0
          ub(nprm) = (maxx-minx) * maxy
          prm(nprm) = min(max(pkin%ip(i),lb(nprm)),ub(nprm))
       end do
       deallocate(io)
    end if

    ! fitting the whole pattern
    if (verbose) &
       write (uout,'("+++ Fitting the whole pattern")')
    call minimize(nprm,prm,lb,ub,.false.,ssq,ires)
    if (abort_requested) then
       errmsg = cancelmsg
       return
    end if
    call progress_step()

    ! output message
    if (ires < 0) then
       call nlopt_errmsg(ires,errmsg)
       if (verbose) &
          write (uout,'(A)') errmsg
       return
    end if

    ! prune the peaks again
    maxa = maxval(prm(4:nprm:4))
    npeaks_ = 0
    do i = 1, npeaks
       if (abs(prm(4*(i-1)+4) / maxa * 100d0) > area_peak_filter) then
          npeaks_ = npeaks_ + 1
          prm(4*(npeaks_-1)+1:4*npeaks_) = prm(4*(i-1)+1:4*i)
          lb(4*(npeaks_-1)+1:4*npeaks_) = lb(4*(i-1)+1:4*i)
          ub(4*(npeaks_-1)+1:4*npeaks_) = ub(4*(i-1)+1:4*i)
       end if
    end do
    npeaks = npeaks_
    nprm = 4*npeaks
    call realloc(prm,nprm)
    call realloc(lb,nprm)
    call realloc(ub,nprm)
    if (verbose) &
       write (uout,'("+ Number of peaks after final pruning: ",A)') string(npeaks)

    ! the peak list, in the angles of the fit; the components whose
    ! FWHM is at the maximum (broad) are counted and, if requested,
    ! left out
    call p%end()
    p%havepeakshape = .true.
    allocate(p%th2(npeaks))
    allocate(p%ip(npeaks))
    allocate(p%fwhm(npeaks))
    allocate(p%cgau(npeaks))
    nb = 0
    atot = 0d0
    abroad = 0d0
    p%npeak = 0
    do ip = 1, npeaks
       atot = atot + prm(4*(ip-1)+4)
       if (prm(4*(ip-1)+2) >= fwhm_broad * fwhm_max) then
          nb = nb + 1
          abroad = abroad + prm(4*(ip-1)+4)
          if (dropbroad) cycle
       end if
       p%npeak = p%npeak + 1
       p%th2(p%npeak) = prm(4*(ip-1)+1)
       p%fwhm(p%npeak) = prm(4*(ip-1)+2)
       p%cgau(p%npeak) = prm(4*(ip-1)+3)
       p%ip(p%npeak) = prm(4*(ip-1)+4)
    end do
    if (present(nbroad)) nbroad = nb
    if (present(fbroad)) fbroad = abroad / max(atot,tiny(1d0))
    if (p%npeak == 0) then
       errmsg = "no peaks left: all the components of the fit have the maximum FWHM"
       return
    end if
    call realloc(p%th2,p%npeak)
    call realloc(p%ip,p%npeak)
    call realloc(p%fwhm,p%npeak)
    call realloc(p%cgau,p%npeak)

    ! back to the angles of the pattern
    if (convert) call p%change_lambda(xrpd_lambda_def,lambda)
    p%th2ini = max(xnat(1),0d0)
    p%th2end = min(xnat(n),180d0)
    p%haveth2limits = .true.

    ! peaks to standard output
    if (verbose) then
       write (uout,'("+ Final list of peaks:")')
       maxa = maxval(p%ip(1:p%npeak))
       do ip = 1, p%npeak
          write (uout,'("Peak ",A,": center=",A," fwhm=",A," gaussian_ratio=",A," area=",A," norm_area=",A)') &
             string(ip), string(p%th2(ip),'f',decimal=4), string(p%fwhm(ip),'f',decimal=4),&
             string(p%cgau(ip),'f',decimal=4), string(p%ip(ip),'f',decimal=4),&
             string(p%ip(ip)/maxa*100d0,'f',decimal=4)
       end do
    end if

    ! calculate final profile and rms, in the intensities of the pattern
    call ffit(ssq,nprm,prm,prm,0,0.)
    rms = sqrt(sum(((yfit - yread) * jac)**2) / real(n,8))
    if (verbose) then
       write (uout,'("+ Finished fitting pattern.")')
       write (uout,'("+ RMS of the fit (final) = ",A/)') string(rms,'f',decimal=4)
    end if

    ! output the pattern
    if (present(xorig)) xorig = xnat
    if (present(yorig)) yorig = yread * jac
    if (present(ycalc)) ycalc = yfit * jac

  contains
    !> Minimize ffit over the nx parameters in xv, between the bounds
    !> xlb and xub: with the main algorithm and, if it fails, with
    !> the fallback one, from where the main one left the parameters.
    !> The minimization of one peak (prefit) stops on the change of
    !> the parameters, and that of the whole pattern, on the change
    !> of the function. Returns the function in val and the result
    !> of NLOPT in ierr (negative: failure). If the fit is cancelled,
    !> ffit_nlopt stops the minimization (opt, in the host).
    subroutine minimize(nx,xv,xlb,xub,prefit,val,ierr)
      integer, intent(in) :: nx
      real*8, intent(inout) :: xv(nx)
      real*8, intent(in) :: xlb(nx), xub(nx)
      logical, intent(in) :: prefit
      real*8, intent(out) :: val
      integer, intent(out) :: ierr

      integer :: k, algo

      do k = 1, 2
         algo = main_algorithm
         if (k == 2) algo = fallback_algorithm
         call nlo_create(opt, algo, nx)
         if (prefit) then
            call nlo_set_xtol_abs(ierr, opt, xtol_eps_abs)
         else
            call nlo_set_ftol_rel(ierr, opt, ftol_eps)
         end if
         call nlo_set_lower_bounds(ierr, opt, xlb)
         call nlo_set_upper_bounds(ierr, opt, xub)
         call nlo_set_min_objective(ierr, opt, ffit_nlopt, 0)
         call nlo_optimize(ierr, opt, xv, val)
         call nlo_destroy(opt)
         if (ierr >= 0 .or. abort_requested) exit
      end do

    end subroutine minimize

    !> The objective function of the NLOPT minimizations: ffit, and
    !> the minimization that is running (opt) is stopped if the fit
    !> has been cancelled.
    subroutine ffit_nlopt(val, nprm, prm, grad, need_gradient, f_data)
      real*8 :: val, prm(nprm), grad(nprm)
      integer :: nprm, need_gradient
      real :: f_data

      integer :: ires

      if (abort_poll()) then
         val = 0d0
         if (need_gradient /= 0) grad = 0d0
         call nlo_set_force_stop(ires, opt, -1)
         return
      end if
      call ffit(val,nprm,prm,grad,need_gradient,f_data)

    end subroutine ffit_nlopt

    !> Returns sum of the squares of the difference in val for a
    !> model with nprm parameters in the vector prm. If need_gradient
    !> is non-zero, return the gradient of the parameters in grad.
    !> f_data is ignored. Side-effect: Writes the pattern
    !> corresponding to prm in the yfit vector from the parent
    !> routine.
    subroutine ffit(val, nprm, prm, grad, need_gradient, f_data)
      use tools_math, only: gaussian, lorentzian
      use param, only: pi
      real*8 :: val, prm(nprm), grad(nprm)
      integer :: nprm, need_gradient
      real :: f_data

      integer :: i
      real*8 :: x0, gamma, eta, int, s, g2
      real*8, allocatable :: gau(:), lor(:), yfitg(:,:), ydif(:)

      if (.not.allocated(yfit)) allocate(yfit(n))
      allocate(gau(n), lor(n), yfitg(n,nprm), ydif(n))

      yfit = 0d0
      do i = 1, nprm, 4
         x0 = prm(i)
         gamma = max(prm(i+1),1d-80)
         eta = prm(i+2)
         int = prm(i+3)

         gau = gaussian(x,x0,gamma)
         lor = lorentzian(x,x0,gamma)

         yfit = yfit + int * (eta * gau + (1-eta) * lor)
         if (need_gradient /= 0) then
            g2 = gamma / 2d0
            s = g2 / sqrt(2d0 * log(2d0))

            yfitg(:,i) = int * (eta * (gau * (x-x0) / (s * s)) +&
               (1-eta) * (lor * lor * 4 * pi * (x-x0) / gamma))
            yfitg(:,i+1) = int * (eta * (-gau / gamma + gau * (x-x0)*(x-x0) / (s*s) / gamma) +&
               (1-eta) * (lor / gamma - pi * lor * lor))
            yfitg(:,i+2) = int * (gau - lor)
            yfitg(:,i+3) = eta * gau + (1-eta) * lor
         end if
      end do

      ydif = y - yfit
      val = sum(ydif * ydif)
      if (need_gradient /= 0) then
         do i = 1, nprm
            grad(i) = -2d0 * sum(ydif * yfitg(:,i))
         end do
      end if

    end subroutine ffit
#endif
  end subroutine xrpd_peaks_from_profile

  !> Sort the peaks of the list p in order of 2*theta.
  module subroutine xrpd_peaks_sort(p)
    use tools, only: qcksort
    class(xrpd_peaklist), intent(inout) :: p

    integer :: i, n
    integer, allocatable :: io(:)

    n = p%npeak
    allocate(io(n))
    do i = 1, n
       io(i) = i
    end do
    call qcksort(p%th2,io,1,n)
    p%th2(1:n) = p%th2(io)
    p%ip(1:n) = p%ip(io)
    if (allocated(p%fwhm)) p%fwhm(1:n) = p%fwhm(io)
    if (allocated(p%cgau)) p%cgau(1:n) = p%cgau(io)
    if (allocated(p%hvec)) p%hvec(:,1:n) = p%hvec(:,io)
    if (allocated(p%th2g)) p%th2g(:,1:n) = p%th2g(:,io)
    if (allocated(p%ipg)) p%ipg(:,1:n) = p%ipg(:,io)

  end subroutine xrpd_peaks_sort

  !> Change the reflection angles in the peak list p from those
  !> observed with wavelength lambda0 to those of the same reflections
  !> (same interplanar distances) with wavelength lambda1, both in
  !> angstrom. The intensities are not modified. The angle gradients,
  !> the peak widths, and the 2*theta limits are transformed
  !> accordingly, if available. The reflections that are not
  !> observable with lambda1 are removed from the list: npeak is
  !> reduced, the observable ones are kept in the same order, and the
  !> entries after them are set to 180 degrees and zero intensity.
  !> The number of reflections removed is returned in ndiscard, if
  !> present.
  module subroutine xrpd_peaks_change_lambda(p,lambda0,lambda1,ndiscard)
    class(xrpd_peaklist), intent(inout) :: p
    real*8, intent(in) :: lambda0, lambda1
    integer, intent(out), optional :: ndiscard

    integer :: i, k
    real*8 :: x, dx

    real*8, parameter :: th2max = 180d0

    ! nothing to do if the wavelengths are the same
    if (present(ndiscard)) ndiscard = 0
    if (abs(lambda0 - lambda1) < xrpd_lambda_eps) return

    ! transform the peaks; the observable ones (k) are moved to the
    ! beginning of the list (they already are if the list is sorted)
    k = 0
    do i = 1, p%npeak
       call xrpd_th2_change_lambda(p%th2(i),lambda0,lambda1,x,dx)
       if (x < 0d0) cycle
       k = k + 1
       p%th2(k) = x
       p%ip(k) = p%ip(i)
       if (p%havehvec) p%hvec(:,k) = p%hvec(:,i)
       if (p%havegradients) then
          p%th2g(:,k) = dx * p%th2g(:,i)
          p%ipg(:,k) = p%ipg(:,i)
       end if
       if (p%havepeakshape) then
          p%fwhm(k) = dx * p%fwhm(i)
          p%cgau(k) = p%cgau(i)
       end if
    end do
    do i = k+1, p%npeak
       p%th2(i) = th2max
       p%ip(i) = 0d0
       if (p%havegradients) then
          p%th2g(:,i) = 0d0
          p%ipg(:,i) = 0d0
       end if
    end do
    if (present(ndiscard)) ndiscard = p%npeak - k
    p%npeak = k

    ! transform the limits
    if (p%haveth2limits) then
       call xrpd_th2_change_lambda(p%th2ini,lambda0,lambda1,x)
       if (x < 0d0) x = th2max
       p%th2ini = x
       call xrpd_th2_change_lambda(p%th2end,lambda0,lambda1,x)
       if (x < 0d0) x = th2max
       p%th2end = x
    end if
    if (p%havelambda) p%lambda = lambda1

  end subroutine xrpd_peaks_change_lambda

  !> Return the 2*theta range (th2ini to th2end, degrees) covered by
  !> the peak list p, measured with wavelength lambda (angstrom). If
  !> the list has limits, return them. Otherwise, the range goes from
  !> the first to the last peak plus a margin of xrpd_th2margin_def
  !> degrees at the reference wavelength (xrpd_lambda_def), that is,
  !> the same margin in interplanar distance regardless of lambda. The
  !> peaks must be sorted.
  module subroutine xrpd_peaks_get_range(p,lambda,th2ini,th2end)
    class(xrpd_peaklist), intent(in) :: p
    real*8, intent(in) :: lambda
    real*8, intent(out) :: th2ini, th2end

    real*8 :: x

    th2ini = 0d0
    th2end = 0d0
    if (p%haveth2limits) then
       th2ini = p%th2ini
       th2end = p%th2end
       return
    end if
    if (p%npeak == 0) return

    ! first peak
    th2ini = -1d0
    call xrpd_th2_change_lambda(p%th2(1),lambda,xrpd_lambda_def,x)
    if (x >= 0d0) &
       call xrpd_th2_change_lambda(max(x - xrpd_th2margin_def,0d0),xrpd_lambda_def,lambda,th2ini)
    if (th2ini < 0d0) th2ini = max(p%th2(1) - xrpd_th2margin_def,0d0)

    ! last peak
    th2end = -1d0
    call xrpd_th2_change_lambda(p%th2(p%npeak),lambda,xrpd_lambda_def,x)
    if (x >= 0d0) &
       call xrpd_th2_change_lambda(min(x + xrpd_th2margin_def,180d0),xrpd_lambda_def,lambda,th2end)
    if (th2end < 0d0) th2end = min(p%th2(p%npeak) + xrpd_th2margin_def,180d0)

  end subroutine xrpd_peaks_get_range

  !> Fill in the wavelength (lambda, angstrom) and the polarization
  !> factor (fpol) of the radiation if they are negative: use the
  !> values in the peak list p or, if it has none, the defaults.
  module subroutine xrpd_peaks_get_radiation(p,lambda,fpol)
    class(xrpd_peaklist), intent(in) :: p
    real*8, intent(inout) :: lambda, fpol

    if (lambda < 0d0) then
       lambda = xrpd_lambda_def
       if (p%havelambda) lambda = p%lambda
    end if
    if (fpol < 0d0) then
       fpol = xrpd_fpol_def
       if (p%havefpol) fpol = p%fpol
    end if

  end subroutine xrpd_peaks_get_radiation

  !> Remove from the peak list p the peaks outside the 2*theta range
  !> th2ini to th2end (degrees), and set this range as the limits of
  !> the list. If ndrop is present, return the number of peaks removed.
  module subroutine xrpd_peaks_restrict(p,th2ini,th2end,ndrop)
    use types, only: realloc
    class(xrpd_peaklist), intent(inout) :: p
    real*8, intent(in) :: th2ini, th2end
    integer, intent(out), optional :: ndrop

    integer :: i, k

    k = 0
    do i = 1, p%npeak
       if (p%th2(i) < th2ini .or. p%th2(i) > th2end) cycle
       k = k + 1
       if (k == i) cycle
       p%th2(k) = p%th2(i)
       p%ip(k) = p%ip(i)
       if (p%havehvec) p%hvec(:,k) = p%hvec(:,i)
       if (p%havegradients) then
          p%th2g(:,k) = p%th2g(:,i)
          p%ipg(:,k) = p%ipg(:,i)
       end if
       if (p%havepeakshape) then
          p%fwhm(k) = p%fwhm(i)
          p%cgau(k) = p%cgau(i)
       end if
    end do
    if (present(ndrop)) ndrop = p%npeak - k

    ! shrink the arrays
    if (k < p%npeak) then
       call realloc(p%th2,k)
       call realloc(p%ip,k)
       if (p%havehvec) call realloc(p%hvec,size(p%hvec,1),k)
       if (p%havegradients) then
          call realloc(p%th2g,size(p%th2g,1),k)
          call realloc(p%ipg,size(p%ipg,1),k)
       end if
       if (p%havepeakshape) then
          call realloc(p%fwhm,k)
          call realloc(p%cgau,k)
       end if
       p%npeak = k
    end if

    ! set the limits
    p%haveth2limits = .true.
    p%th2ini = th2ini
    p%th2end = th2end

  end subroutine xrpd_peaks_restrict

  !> Write the peak list to a file. If errmsg is present, return an
  !> empty string on success and the error if the file cannot be
  !> opened; if it is not present, stop on error.
  module subroutine xrpd_write_to_file(p,file,errmsg)
    use tools_io, only: fopen_write, fclose, string
    class(xrpd_peaklist), intent(in) :: p
    character*(*), intent(in) :: file
    character(len=:), allocatable, intent(out), optional :: errmsg

    integer :: lu, ip
    character(len=:), allocatable :: str

    if (present(errmsg)) errmsg = ""
    lu = fopen_write(file,errstop=.not.present(errmsg))
    if (lu < 0) then
       if (present(errmsg)) errmsg = "error opening file: " // trim(file)
       return
    end if
    write (lu,'("## List of peaks")')
    if (p%havepeakshape) then
       write (lu,'("## 2*theta   Area   FWHM   gau/lor")')
    else
       write (lu,'("## 2*theta   Area")')
    end if
    if (p%haveth2limits) then
       write (lu,'("@th2ini ",A)') string(p%th2ini,'f',decimal=8)
       write (lu,'("@th2end ",A)') string(p%th2end,'f',decimal=8)
    end if
    if (p%havelambda) &
       write (lu,'("@lambda ",A)') string(p%lambda,'f',decimal=8)
    if (p%havefpol) &
       write (lu,'("@fpol ",A)') string(p%fpol,'f',decimal=8)
    do ip = 1, p%npeak
       str = string(p%th2(ip),'f',decimal=10) // " " // string(p%ip(ip),'f',decimal=10)
       if (p%havepeakshape) then
          str = str // " " // string(p%fwhm(ip),'f',decimal=10) // " " // string(p%cgau(ip),'f',decimal=10)
          if (p%havehvec) then
             str = str // " " // string(p%hvec(1,ip)) // " " // string(p%hvec(2,ip)) // " " // string(p%hvec(3,ip))
          end if
       end if
       write (lu,'(A)') str
    end do
    call fclose(lu)

  end subroutine xrpd_write_to_file

  !> Calculate the XRPD profile corresponding to the peak list in
  !> p. Requires having the peak shapes. The profile contains n evenly
  !> distributed points: the angles (th2, degrees) are returned in x
  !> and the intensity is returned in y. If the pattern contains
  !> no th2ini and th2end info or if the user wants to override them,
  !> use th2ini and th2end to set the profile limits. Return non-zero
  !> errmsg on error.
  module subroutine xrpd_calculate_profile(p,n,x,y,errmsg,th2ini,th2end)
    use tools_math, only: gaussian, lorentzian
    class(xrpd_peaklist), intent(inout) :: p
    integer, intent(in) :: n
    real*8, allocatable, intent(inout) :: x(:), y(:)
    character(len=:), allocatable, intent(out) :: errmsg
    real*8, intent(in), optional :: th2ini, th2end

    integer :: i
    real*8 :: xini, xend, x0, gamma, eta, int

    ! consistency checks
    errmsg = ""
    if (n < 2) then
       errmsg = "the grid must have at least two points"
       return
    end if

    ! initialize grid limits
    if (.not.(present(th2ini).and.present(th2end))) then
       if (.not.p%haveth2limits) then
          errmsg = "must have th2ini and th2end from the procedure arguments"
          return
       end if
    end if
    if (p%haveth2limits) then
       xini = p%th2ini
       xend = p%th2end
    end if
    if (present(th2ini)) xini = th2ini
    if (present(th2end)) xend = th2end

    ! initialize output arrays
    if (allocated(x)) deallocate(x)
    if (allocated(y)) deallocate(y)
    allocate(x(n))
    allocate(y(n))
    do i = 1, n
       x(i) = xini + real(i-1,8) / real(n-1,8) * (xend-xini)
    end do

    ! calculate the profile
    y = 0d0
    do i = 1, p%npeak
       x0 = p%th2(i)
       if (p%havepeakshape) then
          gamma = p%fwhm(i)
          eta = p%cgau(i)
       else
          gamma = 2d0 * sqrt(2d0 * log(2d0)) * xrpd_sigma_def
          eta = 1d0
       end if
       int = p%ip(i)
       y = y + int * (eta * gaussian(x,x0,gamma) + (1-eta) * lorentzian(x,x0,gamma))
    end do

  end subroutine xrpd_calculate_profile

  !> Convert the angle th2 (2*theta, degrees) of a reflection observed
  !> with wavelength lambda0 into the angle x (degrees) at which the
  !> same reflection (same interplanar distance) appears with
  !> wavelength lambda1. If the reflection is not observable with
  !> lambda1 (d <= lambda1/2), return x < 0. If dxdth2 is present,
  !> return the derivative of x with respect to th2.
  elemental module subroutine xrpd_th2_change_lambda(th2,lambda0,lambda1,x,dxdth2)
    use param, only: pi
    real*8, intent(in) :: th2, lambda0, lambda1
    real*8, intent(out) :: x
    real*8, intent(out), optional :: dxdth2

    real*8 :: th, sx

    ! same wavelength: the angle is not modified
    if (abs(lambda0 - lambda1) < xrpd_lambda_eps) then
       x = th2
       if (present(dxdth2)) dxdth2 = 1d0
       return
    end if

    th = 0.5d0 * th2 * pi / 180d0
    sx = lambda1 / lambda0 * sin(th)
    if (abs(sx) >= 1d0) then
       x = -1d0
       if (present(dxdth2)) dxdth2 = 0d0
       return
    end if
    x = 2d0 * asin(sx) * 180d0 / pi
    if (present(dxdth2)) dxdth2 = lambda1 / lambda0 * cos(th) / sqrt(1d0 - sx * sx)

  end subroutine xrpd_th2_change_lambda

  !> Highest angle (2*theta, degrees) with wavelength lambda (angstrom)
  !> of the reflections that are observable with the reference
  !> wavelength (xrpd_lambda_def), i.e. those with interplanar
  !> distance d > xrpd_lambda_def/2.
  pure module function xrpd_th2_max(lambda) result(th2max)
    real*8, intent(in) :: lambda
    real*8 :: th2max

    call xrpd_th2_change_lambda(180d0,xrpd_lambda_def,lambda,th2max)
    if (th2max < 0d0) th2max = 180d0

  end function xrpd_th2_max

  !> Default 2*theta range (degrees) for a powder pattern calculated
  !> with wavelength lambda (angstrom): the angles of the reflections
  !> that appear at the limits of the default range (xrpd_th2ini_def
  !> to xrpd_th2end_def) with the reference wavelength
  !> (xrpd_lambda_def). If the wavelength is too long to observe any
  !> reflection in the default range, return th2ini < 0.
  pure module subroutine xrpd_default_th2_range(lambda,th2ini,th2end)
    real*8, intent(in) :: lambda
    real*8, intent(out) :: th2ini, th2end

    call xrpd_th2_change_lambda(xrpd_th2ini_def,xrpd_lambda_def,lambda,th2ini)
    call xrpd_th2_change_lambda(xrpd_th2end_def,xrpd_lambda_def,lambda,th2end)
    if (th2end < 0d0) th2end = 180d0

  end subroutine xrpd_default_th2_range

  !> Full width at half maximum (degrees) of the kernel used by
  !> crosscorr_gaussian to compare two peaks, exp(-pi*z*(th2_1-th2_2)^2)
  !> with z = 1 / (alpha^2 + 4*pi*sigma^2).
  pure module function xrpd_kernel_fwhm(alpha,sigma) result(fwhm)
    use param, only: pi
    real*8, intent(in) :: alpha, sigma
    real*8 :: fwhm

    fwhm = 2d0 * sqrt(log(2d0) * (alpha**2 + 4d0 * pi * sigma**2) / pi)

  end function xrpd_kernel_fwhm

  !> Describe the width of the kernel used by crosscorr_gaussian to
  !> compare two peaks, for patterns measured with wavelength lambda
  !> around angle th2 (degrees). The text is returned in
  !> lines(1:nl), each line starting with prefix. If the peak list p
  !> is given and has peak shapes, compare with the median width of
  !> its peaks (angles in p measured with lambda).
  module subroutine xrpd_kernel_info(prefix,alpha,sigma,lambda,th2,nl,lines,p)
    use tools, only: qcksort
    use tools_io, only: string
    character*(*), intent(in) :: prefix
    real*8, intent(in) :: alpha, sigma, lambda, th2
    integer, intent(out) :: nl
    type(vstring), intent(inout) :: lines(5)
    type(xrpd_peaklist), intent(in), optional :: p

    real*8 :: fwhm, fwhml, fmed, xaux, dxdth2
    real*8, allocatable :: faux(:)

    real*8, parameter :: ratio_warn = 10d0

    ! the kernel width, at the reference wavelength and at lambda
    fwhm = xrpd_kernel_fwhm(alpha,sigma)
    call xrpd_th2_change_lambda(th2,lambda,xrpd_lambda_def,xaux,dxdth2)
    if (xaux < 0d0) dxdth2 = 1d0
    fwhml = fwhm / dxdth2
    nl = 1
    lines(nl)%s = prefix // "Peak comparison width (FWHM, degrees): " // string(fwhm,'f',decimal=4) //&
       " at the reference wavelength (" // string(xrpd_lambda_def,'f',decimal=4) // " ang)"
    if (abs(dxdth2 - 1d0) > 1d-10) then
       nl = nl + 1
       lines(nl)%s = prefix // "  equivalent to " // string(fwhml,'f',decimal=4) // " at lambda = " //&
          string(lambda,'f',decimal=4) // " ang and 2*theta = " // string(th2,'f',decimal=4)
    end if

    ! compare with the peaks in the pattern
    if (.not.present(p)) return
    if (.not.p%havepeakshape .or. p%npeak == 0) return
    faux = p%fwhm(1:p%npeak)
    call qcksort(faux)
    fmed = faux((p%npeak+1)/2)
    nl = nl + 1
    lines(nl)%s = prefix // "Median width of the peaks in the pattern (FWHM, degrees): " //&
       string(fmed,'f',decimal=4)
    if (fmed <= 0d0) return
    if (fwhml > ratio_warn * fmed) then
       nl = nl + 1
       lines(nl)%s = prefix // "NOTE: the comparison width is " // string(fwhml/fmed,'f',decimal=1) //&
          " times the median peak width. If the pattern"
       nl = nl + 1
       lines(nl)%s = prefix // "was not measured with this wavelength, use LAMBDA."
    end if

  end subroutine xrpd_kernel_info

  ! Calculate the Gaussian cross-correlation between the peak patterns
  ! p1 and p2 with Gaussian triangle function width alpha and
  ! Gaussian width sigma, and output the value in d12. If calcderivs
  ! is present and true, calculate the derivatives wrt the metric
  ! tensor of p1 in d12g (requires p1%havegradients). The widths are
  ! in the same units as the angles in p1 and p2: to compare patterns
  ! measured with a wavelength other than xrpd_lambda_def using the
  ! default widths, convert both with change_lambda first. Return
  ! non-zero errmsg on error.
  module subroutine crosscorr_gaussian(p1,p2,alpha,sigma,d12,errmsg,calcderivs,d12g)
    use param, only: pi
    type(xrpd_peaklist), intent(in) :: p1, p2
    real*8, intent(in) :: alpha, sigma
    real*8, intent(out) :: d12
    character(len=:), allocatable, intent(out) :: errmsg
    logical, intent(in), optional :: calcderivs
    real*8, intent(out), optional :: d12g(6)

    logical :: calcg
    real*8 :: z, zp, z2p, zsq, thdeps, expt12, thdif
    integer :: imin, i, j

    real*8, parameter :: eps_discard = 1d-10

    ! consistency checks
    errmsg = ""
    calcg = present(calcderivs)
    if (calcg) calcg = calcderivs
    if (calcg .and..not.p1%havegradients) then
       errmsg = 'calcderivs requires p1%havegradients'
       return
    end if
    if (calcg .and..not.present(d12g)) then
       errmsg = 'calcderivs requires d12g being present'
       return
    end if

    z = 1d0 / (alpha**2 + 4d0 * pi * sigma**2)
    zp = pi * z
    z2p = 2d0 * zp
    zsq = sqrt(z)

    thdeps = sqrt(abs(-log(eps_discard) / zp))
    d12 = 0d0
    imin = 1
    if (calcg) d12g = 0d0
    do j = 1, p2%npeak
       iloop: do i = imin, p1%npeak
          thdif = p1%th2(i) - p2%th2(j)
          if (abs(thdif) > thdeps) then
             if (thdif > thdeps) then
                exit iloop
             else
                imin = i+1
                cycle
             end if
          end if
          expt12 = exp(-zp * thdif * thdif)
          d12 = d12 + p1%ip(i) * p2%ip(j) * expt12
          if (calcg) d12g = d12g + p2%ip(j) * expt12 * (p1%ipg(:,i) - z2p * p1%ip(i) * thdif * p1%th2g(:,i))
       end do iloop
    end do
    d12 = d12 * zsq
    if (calcg) d12g = d12g * zsq

  end subroutine crosscorr_gaussian

  ! Compare crystals c1 and c2 allowing for deformations in the cell
  ! of c1, then return the difference score in diff. The method is described in:
  !   Mayo et al., CrystEngComm 24 (2022) 8326-8338. (doi:10.1039/D2CE01080A)
  ! If error, return non-zero errmsg. max_elong = maximum elongation
  ! of the cell lengths allowed.  max_ang = maximum deformation in the
  ! angles allowed. max_vol = maximum change in the volume
  ! allowed. powdiff_thr = stop if the diff is lower than this
  ! value. seedout = seed for the deformed c2 crystal. verbose = write
  ! messages to output.
  module subroutine vcpwdf_compare(c1,c2,diff,errmsg,max_elong,max_ang,max_vol,&
     powdiff_thr,c2out,verbose)
    use crystalmod, only: xrpd_lambda_def
    use crystalseedmod, only: crystalseed
    use global, only: iunitname0, dunit0, iunit
    use tools_math, only: triangle_convolve, matinv, m_x2c_from_cellpar, det3
    use tools_io, only: uout, string, ioj_left, ioj_right
    use param, only: eye, bohrtoa, icrd_crys, pi
    type(crystal), intent(in) :: c1, c2
    real*8, intent(out) :: diff
    character(len=:), allocatable, intent(out) :: errmsg
    real*8, intent(in), optional :: max_elong
    real*8, intent(in), optional :: max_ang
    real*8, intent(in), optional :: max_vol
    real*8, intent(in), optional :: powdiff_thr
    type(crystal), intent(out), optional :: c2out
    logical, intent(in), optional :: verbose

    integer :: i1, i2, i3
    real*8 :: x0std1(3,3), x0std2(3,3), x0del1(3,3), x0del2(3,3), xd2min(3,3)
    type(crystal) :: c2del, c1_, c2_, caux
    real*8 :: max_vol_, max_ang_, max_elong_, powdiff_thr_, dmax0, h, vtarget, cd2(3,3), aa2(3)
    real*8 :: targetaa(3), targetbb(3), xx(3), diffl, xd2(3,3)
    real*8 :: bb2(3), cc2(3), dd, mindiff
    logical :: verbose_
    integer :: i, j, n1, n2, n3, nat
    integer, allocatable :: lvec(:,:), irange(:,:)
    real*8, allocatable :: dist(:)
    character(len=:), allocatable :: abc
    real*8, allocatable :: iha1(:), iha2(:), tiha(:)
    real*8, allocatable :: t(:)
    real*8 :: tini, tend, nor, xnorm1, xnorm2
    type(crystalseed) :: seedout

    character*1, parameter :: lvecname(3) = (/"a","b","c"/)
    real*8, parameter :: eye_thr = 1d-5 ! threshold for considering a matrix transformation the identity
    real*8, parameter :: max_ang_def = 20d0    ! at most 20 degrees change in angle
    real*8, parameter :: max_elong_def = 0.3d0 ! at most 30% elongation of cell lengths
    real*8, parameter :: max_vol_def = 0.5d0 ! at most 50% change in volume
    real*8, parameter :: th2ini_def = 5d0
    real*8, parameter :: th2end_def = 50d0
    integer, parameter :: npts_def = 1001
    real*8, parameter :: fpol0 = 0d0
    real*8, parameter :: sigma0 = 0.05d0
    real*8, parameter :: eps_collinear = 1d0 - 1d-4

    ! initialize
    errmsg = ""
    powdiff_thr_ = -1d0
    if (present(powdiff_thr)) powdiff_thr_ = powdiff_thr
    verbose_ = .false.
    if (present(verbose)) verbose_ = verbose
    max_elong_ = max_elong_def
    if (present(max_elong)) max_elong_ = max_elong
    max_ang_ = max_ang_def
    if (present(max_ang)) max_ang_ = max_ang
    max_vol_ = max_vol_def
    if (present(max_vol)) max_vol_ = max_vol
    c1_ = c1
    c2_ = c2

    ! check both are molecular crystals
    if (c1_%ismolecule) then
       errmsg = 'structure 1 is a molecule'
       return
    end if
    if (c2_%ismolecule) then
       errmsg = 'structure 2 is a molecule'
       return
    end if

    ! get the Delaunay cell of both cells
    x0std1 = c1_%cell_standard(.true.,.false.,.false.,noenv=.true.,errmsg=errmsg)
    if (len_trim(errmsg) > 0) return
    x0del1 = c1_%cell_niggli(noenv=.true.,errmsg=errmsg)
    if (len_trim(errmsg) > 0) return
    if (all(abs(x0std1) < eye_thr)) x0std1 = eye
    if (all(abs(x0del1) < eye_thr)) x0del1 = eye
    x0std2 = c2_%cell_standard(.true.,.false.,.false.,noenv=.true.,errmsg=errmsg)
    if (len_trim(errmsg) > 0) return
    x0del2 = c2_%cell_niggli(noenv=.true.,errmsg=errmsg)
    if (len_trim(errmsg) > 0) return
    if (all(abs(x0std2) < eye_thr)) x0std2 = eye
    if (all(abs(x0del2) < eye_thr)) x0del2 = eye

    ! choose the largest crystal as the reference
    if (c1_%ncel >= c2_%ncel) then
       if (verbose_) then
          write (uout,'("+ Using as reference: ",A)') trim(c1_%file)
          write (uout,'("  The other crystal will be transformed to match the reference.")')
       end if
    else
       if (verbose_) then
          write (uout,'("+ Using as reference: ",A)') trim(c2_%file)
          write (uout,'("  The other crystal will be transformed to match the reference.")')
       end if
       caux = c1_
       c1_ = c2_
       c2_ = caux
    end if

    ! some output for the structures
    if (verbose_) then
       write (uout,'("+ Niggli lattice vectors (",A,")")') iunitname0(iunit)
       write (uout,'("# Structure 1 (",A,"):")') trim(c1_%file)
       do i = 1, 3
          write (uout,'("    ",A,": ",3(A," ")," length = ",A)') lvecname(i),&
             (string(c1_%m_x2c(j,i)*dunit0(iunit),'f',length=16,decimal=10,justify=5),j=1,3),&
             string(c1_%aa(i)*dunit0(iunit),'f',length=16,decimal=10,justify=5)
       end do
       write (uout,'("  Lengths (ang): ",3(A," "))') (string(c1_%aa(i)*bohrtoa,'f',length=8,decimal=5),i=1,3)
       write (uout,'("  Angles (deg): ",3(A," "))') (string(c1_%bb(i),'f',length=8,decimal=3),i=1,3)
       write (uout,'("# Structure 2 (",A,"):")') trim(c2_%file)
       do i = 1, 3
          c2_%aa(i) = norm2(c2_%m_x2c(:,i))
          write (uout,'("    ",A,": ",3(A," ")," length = ",A)') lvecname(i),&
             (string(c2_%m_x2c(j,i)*dunit0(iunit),'f',length=16,decimal=10,justify=5),j=1,3),&
             string(c2_%aa(i)*dunit0(iunit),'f',length=16,decimal=10,justify=5)
       end do
       write (uout,'("  Lengths (ang): ",3(A," "))') (string(c2_%aa(i)*bohrtoa,'f',length=8,decimal=5),i=1,3)
       write (uout,'("  Angles (deg): ",3(A," "))') (string(c2_%bb(i),'f',length=8,decimal=3),i=1,3)
       write (uout,*)
    end if

    ! build the lattice vector environment for the second crystal
    dmax0 = 0d0
    do i = 1, 3
       dmax0 = max(dmax0,norm2(c1_%m_x2c(:,i)))
    end do
    dmax0 = dmax0 * (1d0 + max_elong_ * 1.5d0)
    call c2_%list_near_lattice_points((/0d0,0d0,0d0/),icrd_crys,.true.,nat,lvec=lvec,dist=dist,&
       up2d=dmax0*1.25d0,nozero=.true.)

    ! set target cell lengths and angles
    targetaa = c1_%aa
    targetbb = c1_%bb

    ! output for the second structure and determine integer ranges
    n1 = 0
    n2 = 0
    n3 = 0
    allocate(irange(nat,3))
    if (verbose_) then
       write (uout,'("+ Candidate lattice vectors for structure 2 (referred to the Niggli basis): ")')
       write (uout,'("#Id        x        y        z       length   used-by")')
    end if
    do i = 1, nat
       xx = real(lvec(:,i),8)

       abc = ""
       if (abs(dist(i) / targetaa(1) - 1d0) < max_elong_) then
          abc = trim(abc) // "1 "
          n1 = n1 + 1
          irange(n1,1) = i
       end if
       if (abs(dist(i) / targetaa(2) - 1d0) < max_elong_) then
          abc = trim(abc) // "2 "
          n2 = n2 + 1
          irange(n2,2) = i
       end if
       if (abs(dist(i) / targetaa(3) - 1d0) < max_elong_) then
          abc = trim(abc) // "3 "
          n3 = n3 + 1
          irange(n3,3) = i
       end if
       if (len_trim(abc) > 0) abc = "(" // trim(abc) // ")"

       if (verbose_) then
          write (uout,'("  ",6(A," "))') string(i,3,ioj_left), (string(xx(j),'f',8,2,ioj_right),j=1,3), &
             string(dist(i),'f',12,6,ioj_right), abc
       end if
       if (all((dist(i) / targetaa - 1d0) > max_elong_)) exit
    end do
    if (verbose_) &
       write (uout,*)

    ! calculate the powder of structure 1 (reference)
    h = (th2end_def-th2ini_def) / real(npts_def-1,8)
    call c1_%powder(0,th2ini_def,th2end_def,xrpd_lambda_def,fpol0,npts=npts_def,sigma=sigma0,ishard=.false.,&
       t=t,ih=iha1)
    tini = iha1(1)**2
    tend = iha1(npts_def)**2
    nor = (2d0 * sum(iha1(2:npts_def-1)**2) + tini + tend) * (th2end_def - th2ini_def) / 2d0 / real(npts_def-1,8)
    iha1 = iha1 / sqrt(nor)

    ! the cross-correlation with triangle weight is the dot product
    ! with the pattern convolved with the triangle
    allocate(tiha(npts_def))
    call triangle_convolve(h,iha1,1d0,tiha)
    xnorm1 = dot_product(iha1,tiha)
    xnorm1 = sqrt(abs(xnorm1))

    ! calculate the powder of structure 2 and prepare
    c2del = c2_
    c2del%aa = targetaa
    c2del%bb = targetbb
    c2del%m_x2c = m_x2c_from_cellpar(c2del%aa,c2del%bb)
    c2del%grtensor = matmul(transpose(c2del%m_x2c),c2del%m_x2c)
    call matinv(c2del%grtensor,3)
    do i = 1, 3
       c2del%ar(i) = sqrt(c2del%grtensor(i,i))
    end do
    call c2del%powder(0,th2ini_def,th2end_def,xrpd_lambda_def,fpol0,npts=npts_def,sigma=sigma0,ishard=.false.,&
       t=t,ih=iha2)
    tini = iha2(1)**2
    tend = iha2(npts_def)**2
    nor = (2d0 * sum(iha2(2:npts_def-1)**2) + tini + tend) * (th2end_def - th2ini_def) / 2d0 / real(npts_def-1,8)
    iha2 = iha2 / sqrt(nor)
    call triangle_convolve(h,iha2,1d0,tiha)
    xnorm2 = dot_product(iha2,tiha)
    xnorm2 = sqrt(abs(xnorm2))

    ! calculate baseline powdiff
    mindiff = max(1d0 - dot_product(iha1,tiha) / xnorm1 / xnorm2,0d0)
    xd2min = eye

    ! run over all permutations
    vtarget = det3(m_x2c_from_cellpar(targetaa,targetbb))
    if (verbose_) then
       write (uout,'("+ Structural comparison of candidate structures")')
       write (uout,'("# Reference structure is 1.")')
       write (uout,'("# Structure 2 takes lattice vectors (a,b,c) from the list above.")')
       write (uout,'("# max-dlen = maximum difference in cell lengths (bohr).")')
       write (uout,'("# max-dang = maximum difference in angles (degree).")')
       write (uout,'("#a  b  c max-dlen max-dang  powdiff")')
       write (uout,'("+ INITIAL DIFF = ",A)') string(mindiff,'f',12,9)
    end if
    if (mindiff < powdiff_thr_) goto 999
    do i1 = 1, n1
       cd2(:,1) = c2_%x2c(real(lvec(:,irange(i1,1)),8))
       aa2(1) = norm2(cd2(:,1))
       do i2 = 1, n2
          if (irange(i1,1) == irange(i2,2)) cycle
          cd2(:,2) = c2_%x2c(real(lvec(:,irange(i2,2)),8))
          aa2(2) = norm2(cd2(:,2))
          do i3 = 1, n3
             if (irange(i1,1) == irange(i3,3) .or. irange(i2,2) == irange(i3,3)) cycle
             cd2(:,3) = c2_%x2c(real(lvec(:,irange(i3,3)),8))
             aa2(3) = norm2(cd2(:,3))

             ! (-v1,-v2,-v3) gives the same cell as (v1,v2,v3), and both
             ! are in the list: skip the one with negative determinant
             xd2 = matmul(c2_%m_c2x,cd2)
             dd = det3(xd2)
             if (dd < -1d-5) cycle

             ! check collinear
             cc2(1) = dot_product(cd2(:,2),cd2(:,3)) / aa2(2) / aa2(3)
             cc2(2) = dot_product(cd2(:,1),cd2(:,3)) / aa2(1) / aa2(3)
             cc2(3) = dot_product(cd2(:,1),cd2(:,2)) / aa2(1) / aa2(2)
             if (any(abs(cc2) > eps_collinear)) then
                if (verbose_) then
                   write (uout,'(99(A," "))') string(irange(i1,1),2,ioj_right), string(irange(i2,2),2,ioj_right),&
                      string(irange(i3,3),2,ioj_right),&
                      string(maxval(abs(targetaa-aa2)),'f',8,4,ioj_right), string(0d0,'f',8,3,ioj_right),&
                      "rejected because collinear lattice vectors"
                end if
                cycle
             end if

             ! check angle conditions
             bb2(1) = acos(cc2(1)) * 180d0 / pi
             bb2(2) = acos(cc2(2)) * 180d0 / pi
             bb2(3) = acos(cc2(3)) * 180d0 / pi
             if (any(abs(targetbb - bb2) > max_ang_)) then
                if (verbose_) then
                   write (uout,'(99(A," "))') string(irange(i1,1),2,ioj_right), string(irange(i2,2),2,ioj_right),&
                      string(irange(i3,3),2,ioj_right),&
                      string(maxval(abs(targetaa-aa2)),'f',8,4,ioj_right),&
                      string(maxval(abs(targetbb-bb2)),'f',8,3,ioj_right),&
                      "rejected because maximum angle exceeded"
                end if
                cycle
             end if
             ! check determinant
             if (dd < 1d-5) then
                if (verbose_) then
                   write (uout,'(99(A," "))') string(irange(i1,1),2,ioj_right), string(irange(i2,2),2,ioj_right),&
                      string(irange(i3,3),2,ioj_right),&
                      string(maxval(abs(targetaa-aa2)),'f',8,4,ioj_right),&
                      string(maxval(abs(targetbb-bb2)),'f',8,3,ioj_right),&
                      "rejected because zero determinant"
                end if
                cycle
             end if

             ! check number of atoms
             if (abs(dd - real(c1_%ncel,8)/real(c2_%ncel,8)) > 1d-5) then
                if (verbose_) then
                   write (uout,'(99(A," "))') string(irange(i1,1),2,ioj_right), string(irange(i2,2),2,ioj_right),&
                      string(irange(i3,3),2,ioj_right),&
                      string(maxval(abs(targetaa-aa2)),'f',8,4,ioj_right), string(maxval(abs(targetbb-bb2)),'f',8,3,ioj_right),&
                      "rejected because inconsistent number of atom ratio"
                end if
                cycle
             end if

             ! check the volume
             if (abs(dd*c2_%omega-vtarget) / vtarget > max_vol_) then
                if (verbose_) then
                   write (uout,'(99(A," "))') string(irange(i1,1),2,ioj_right), string(irange(i2,2),2,ioj_right),&
                      string(irange(i3,3),2,ioj_right),&
                      string(maxval(abs(targetaa-aa2)),'f',8,4,ioj_right), string(maxval(abs(targetbb-bb2)),'f',8,3,ioj_right),&
                      "rejected because maximum volume exceeded"
                end if
                cycle
             end if

             ! make the new crystal and transform the cell
             c2del = c2_
             call c2del%newcell(xd2,noenv=.true.,errmsg=errmsg)
             if (len_trim(errmsg) > 0) return
             c2del%aa = targetaa
             c2del%bb = targetbb
             c2del%m_x2c = m_x2c_from_cellpar(c2del%aa,c2del%bb)
             c2del%grtensor = matmul(transpose(c2del%m_x2c),c2del%m_x2c)
             call matinv(c2del%grtensor,3)
             do i = 1, 3
                c2del%ar(i) = sqrt(c2del%grtensor(i,i))
             end do

             ! calculate the powder of structure 2
             call c2del%powder(0,th2ini_def,th2end_def,xrpd_lambda_def,fpol0,npts=npts_def,sigma=sigma0,ishard=.false.,&
                t=t,ih=iha2)
             tini = iha2(1)**2
             tend = iha2(npts_def)**2
             nor = (2d0 * sum(iha2(2:npts_def-1)**2) + tini + tend) * (th2end_def - th2ini_def) / 2d0 / real(npts_def-1,8)
             iha2 = iha2 / sqrt(nor)
             call triangle_convolve(h,iha2,1d0,tiha)
             xnorm2 = dot_product(iha2,tiha)
             xnorm2 = sqrt(abs(xnorm2))

             ! calculate the powdiff
             diffl = max(1d0 - dot_product(iha1,tiha) / xnorm1 / xnorm2,0d0)
             if (diffl < mindiff) then
                mindiff = diffl
                xd2min = xd2
             end if

             ! write output
             if (verbose_) then
                write (uout,'(99(A," "))') string(irange(i1,1),2,ioj_right), string(irange(i2,2),2,ioj_right),&
                   string(irange(i3,3),2,ioj_right),&
                   string(maxval(abs(targetaa-aa2)),'f',8,4,ioj_right), string(maxval(abs(targetbb-bb2)),'f',8,3,ioj_right),&
                   string(diffl,'f',10,7)
             end if
             if (mindiff < powdiff_thr_) goto 999
          end do
       end do
    end do

    ! output message and diff
999 continue
    if (verbose_) then
       if (mindiff < powdiff_thr_) &
          write (uout,'("--- Last DIFF satisfies the threshold requirement for matching structures, skipping...")')
       write (uout,'("+ FINAL DIFF = ",A)') string(mindiff,'f',12,9)
       write (uout,*)
    end if
    diff = mindiff

    ! output structures
    if (present(c2out)) then
       c2out = c2_
       call c2out%newcell(xd2min,errmsg=errmsg)
       if (len_trim(errmsg) > 0) return
       call c2out%makeseed(seedout,.false.)
       seedout%useabr = 1
       seedout%aa = targetaa
       seedout%bb = targetbb
       seedout%findsym = 0
       call c2out%struct_new(seedout,errmsg)
       if (len_trim(errmsg) > 0) return
    end if

  end subroutine vcpwdf_compare

  ! Compare crystal structure c1 against XRPD pattern p2 using
  ! Gaussian PWDF (GPWDF) and variants. imode must be one of 0 (no
  ! change to c1), 1 (local minization of diff), 2 (global
  ! minimization of diff).  The difference (diff) between the two is
  ! output in diff. In the case of local or global minimization, the
  ! seed for the deformed c1 structure is returned in seedout.
  ! Optional input arguments:
  ! - verbose0 = write messages to output
  ! - alpha0 = width of the triangle Gaussian function (degrees of
  !   2*theta at the reference wavelength, xrpd_lambda_def)
  ! - sigma0 = Gaussian width of the peaks (same units as alpha0)
  ! - lambda0 = wavelength of the radiation in angstrom, for the
  !   calculated pattern and for the angles in p2
  ! - fpol0 = polarization factor
  ! - maxfeval0 = maximum number of evaluations before stopping
  ! - besteps0 = in global minimization, do not reset the eval
  !   counter if difference wrt the lowest diff is lower than this
  !   value.
  ! - max_elong_def0 = maximum cell length deformation
  ! - max_ang_def0 = maximum angle deformation (degrees)
  ! - noprogress0 = do not report the progress of the global search
  !   (progress_start and progress_set in global): for a caller that
  !   counts its own progress, or runs several searches in parallel.
  !   The search still polls for a cancel request.
  module subroutine gaussian_compare(c1,p2,imode,diff,errmsg,seedout,verbose0,alpha0,&
     lambda0,fpol0,maxfeval0,besteps0,max_elong_def0,max_ang_def0,sigma0,noprogress0)
    use crystalseedmod, only: crystalseed
#ifdef HAVE_NLOPT
    use global, only: abort_poll, progress_start, progress_set
    use tools_io, only: uout, string, ferror, warning
    use tools_math, only: m_x2c_from_cellpar, det3
    use nlopt_f, only: NLOPT_LD_SLSQP, NLOPT_G_MLSL_LDS
#endif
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

    ! bail out if NLOPT is not available
#ifndef HAVE_NLOPT
    errmsg = "gaussian_compare can only be used if nlopt is available"
    diff = 1d0
    if (present(seedout)) call seedout%end()
    return
#else

    ! local block
    integer :: i
    real*8 :: dfg22, x(6), xorig(6), vorig, grad(6), x2c(3,3), omega
    integer*8 :: opt, lopt
    integer :: ires, maxfeval
    real*8 :: lb(6), ub(6), th2ini, th2end, alpha, sigma, lambda, besteps
    real*8 :: max_elong_def, max_ang_def, fpol
    logical :: iresok
    logical :: verbose, doprogress
    type(xrpd_peaklist) :: p1, p2r
    type(xrpd_sfcache) :: sfc
    integer :: ndiscard

    ! global block
    integer :: neval
    real*8 :: bestval
    integer :: nbesteval
    real*8 :: xmin(6), vmin ! the lowest point evaluated
    real*8, parameter :: ftol_eps = 1d-5

    ! consistency checks
    errmsg = ""
    if (p2%npeak == 0) then
       errmsg = 'No peaks found in the pattern'
       return
    end if
    if (imode /= xrpd_vcmode_sp .and. imode /= xrpd_vcmode_local .and. imode /= xrpd_vcmode_global) then
       errmsg = 'Incorrect imode (must be one of 0, 1, 2)'
       return
    end if

    ! process the input options
    alpha = xrpd_alpha_def
    if (present(alpha0)) alpha = alpha0
    sigma = xrpd_sigma_def
    if (present(sigma0)) sigma = sigma0
    lambda = xrpd_lambda_def
    if (present(lambda0)) lambda = lambda0
    maxfeval = xrpd_maxfeval_def_safe
    if (present(maxfeval0)) maxfeval = maxfeval0
    besteps = xrpd_besteps_def_safe
    if (present(besteps0)) besteps = besteps0
    max_elong_def = xrpd_max_elong_def_safe
    if (present(max_elong_def0)) max_elong_def = max_elong_def0
    max_ang_def = xrpd_max_ang_def_safe
    if (present(max_ang_def0)) max_ang_def = max_ang_def0
    fpol = xrpd_fpol_def
    if (present(fpol0)) fpol = fpol0
    verbose = .true.
    if (present(verbose0)) verbose = verbose0
    doprogress = (imode == xrpd_vcmode_global)
    if (present(noprogress0)) doprogress = doprogress .and. .not.noprogress0

    ! initialize
    neval = 0
    bestval = 1.1d0
    nbesteval = 0
    vmin = huge(1d0)

    ! The 2*theta range of the comparison: the limits of the pattern
    ! or, if it has none, its first and last peaks plus a margin. The
    ! reflections that are not observable at the reference wavelength
    ! are not compared. The peaks of the pattern outside the range are
    ! removed, and they are not calculated for the crystal. The
    ! comparison needs the peaks sorted by angle.
    p2r = p2
    call p2r%sort()
    call p2r%get_range(lambda,th2ini,th2end)
    th2end = min(th2end,xrpd_th2_max(lambda))
    call p2r%restrict(th2ini,th2end,ndiscard)
    if (p2r%npeak == 0) then
       errmsg = 'No peaks in the 2*theta range of the pattern (' // string(th2ini,'f',decimal=4) //&
          ' to ' // string(th2end,'f',decimal=4) // ')'
       return
    end if
    if (ndiscard > 0 .and. verbose) then
       call ferror("gaussian_compare","discarded " // string(ndiscard) // " peaks of the pattern outside " //&
          "the 2*theta range (" // string(th2ini,'f',decimal=4) // " to " // string(th2end,'f',decimal=4) //&
          ")",warning)
    end if

    ! The comparison is done with the angles at the reference
    ! wavelength (same interplanar distances), so alpha and sigma have
    ! the same meaning regardless of lambda.
    call p2r%change_lambda(lambda,xrpd_lambda_def)
    if (p2r%npeak == 0) then
       errmsg = 'No peaks in the pattern with d > lambda_ref/2'
       return
    end if
    if (verbose) &
       write (uout,'("# step    DIFF        -- cell parameters --")')

    call p1%from_crystal(c1,th2ini,th2end,lambda,fpol,.false.,.false.,errmsg)
    if (len_trim(errmsg) > 0) return
    if (p1%npeak == 0) then
       errmsg = 'The crystal has no reflections in the 2*theta range of the pattern (is the wavelength correct?)'
       return
    end if
    call autocorr_gaussian(p2r,alpha,sigma,dfg22,.false.,grad)
    if (.not.(dfg22 > 0d0)) then
       errmsg = 'The peaks of the pattern have zero intensity'
       return
    end if

    x(1:3) = c1%aa
    x(4:6) = c1%bb
    xorig = x
    vorig = c1%omega
    if (imode /= xrpd_vcmode_sp) then
       ! (the bounds of the search keep the angles in this range, and
       ! the minimization does not start from a point outside them)
       if (any(x(4:6) < 10d0) .or. any(x(4:6) > 170d0)) then
          errmsg = 'The cell angles of the crystal must be between 10 and 170 degrees to search for its cell'
          return
       end if
       if (imode == xrpd_vcmode_global) then
          ! global minimization
          call nlo_create(lopt, NLOPT_LD_SLSQP, 6)
          call nlo_set_ftol_rel(ires, lopt, ftol_eps)

          call nlo_create(opt, NLOPT_G_MLSL_LDS, 6)
          call nlo_set_local_optimizer(ires, opt, lopt)
       elseif (imode == xrpd_vcmode_local) then
          ! local minimization
          call nlo_create(opt, NLOPT_LD_SLSQP, 6)
          call nlo_set_ftol_rel(ires, opt, ftol_eps)
       end if

       lb(1:3) = max(x(1:3) * (1 - max_elong_def),0d0)
       ub(1:3) = x(1:3) * (1 + max_elong_def)
       lb(4:6) = max(x(4:6) - max_ang_def,10d0)
       ub(4:6) = min(x(4:6) + max_ang_def,170d0)
       call nlo_set_lower_bounds(ires, opt, lb)
       call nlo_set_upper_bounds(ires, opt, ub)
       call nlo_set_min_objective(ires, opt, diff_fun, 0)

       ! The geometric structure factors of the crystal do not change
       ! with the cell: keep those of the reflections that can enter
       ! the 2*theta range in the cells allowed by the bounds.
       call sfc%init(c1%nspc,th2end,lambda,ub(1:3))

       ! run the minimization (the progress of the global search is
       ! the number of evaluations since the last improvement)
       iresok = .false.
       if (doprogress) call progress_start(maxfeval,"steps without improvement")
       call nlo_optimize(ires, opt, x, diff)

       ! final message
       if (verbose) then
          if (ires == 1) then
             write (uout,'("+ SUCCESS")')
          elseif (ires == 2) then
             write (uout,'("+ SUCCESS: maximum iterations reached")')
          elseif (ires == 3) then
             write (uout,'("+ SUCCESS: ftol_rel or ftol_abs was reached")')
          elseif (ires == 4) then
             write (uout,'("+ SUCCESS: xtol_rel or xtol_abs was reached")')
          elseif (ires == 5) then
             write (uout,'("+ SUCCESS: maxeval was reached")')
          elseif (ires == 6) then
             write (uout,'("+ SUCCESS: maxtime was reached")')
          elseif (ires == -1) then
             write (uout,'("+ FAILURE")')
          elseif (ires == -2) then
             write (uout,'("+ FAILURE: invalid arguments")')
          elseif (ires == -3) then
             write (uout,'("+ FAILURE: out of memory")')
          elseif (ires == -4) then
             write (uout,'("+ STOPPED: roundoff errors limited progress (the result is the lowest point found)")')
          elseif (ires == -5) then
             if (iresok) then
                write (uout,'("+ SUCCESS? maximum number of evaluations reached")')
             else
                write (uout,'("+ FAILURE: termination forced by user")')
             end if
          end if
       end if

       ! clean up
       if (imode == xrpd_vcmode_global) &
          call nlo_destroy(lopt)
       call nlo_destroy(opt)

       ! Roundoff errors stop SLSQP when it cannot make progress, often
       ! close to the minimum (and they also stop the global search,
       ! which ends when one local search fails). On that and on the
       ! forced stop, the result is the lowest point evaluated
       ! (nlopt's global search does not return it then).
       if (ires < 0) then
          if (ires == -4 .and. len_trim(errmsg) == 0) iresok = .true.
          if (.not.iresok) then
             if (len_trim(errmsg) == 0) errmsg = "Error during the minimization process"
             return
          end if
          if (vmin < huge(1d0)) then
             x = xmin
             diff = vmin
          end if
       end if

       ! write message to output
       if (verbose) then
          write (uout,'("+ Lattice parameters: ")')
          write (uout,'("  Initial (1): ",6(A," "))') &
             (string(xorig(i),'f',length=11,decimal=8),i=1,3), &
             (string(xorig(i),'f',length=10,decimal=6),i=4,6)
          write (uout,'("  Final (1):   ",6(A," "))') &
             (string(x(i),'f',length=11,decimal=8),i=1,3), &
             (string(x(i),'f',length=10,decimal=6),i=4,6)
          write (uout,'("  Relative length deformations:   ",3(A," "))') &
             (string(abs(xorig(i)-x(i))/xorig(i),'f',length=11,decimal=8),i=1,3)
          write (uout,'("  Angle displacements:   ",3(A," "))') &
             (string(abs(xorig(i)-x(i)),'f',length=7,decimal=4),i=4,6)

          x2c = m_x2c_from_cellpar(x(1:3),x(4:6))
          omega = det3(x2c)
          write (uout,'("  Initial volume (bohr3): ",A)') string(vorig,'f',decimal=4)
          write (uout,'("  Final volume (bohr3): ",A)') string(omega,'f',decimal=4)
          write (uout,'("  Volume deformation: ",A)') string(abs(omega-vorig)/vorig,'f',decimal=8)
       end if

       ! make final structure seed
       if (present(seedout)) then
          call c1%makeseed(seedout,.false.)
          seedout%useabr = 1
          seedout%aa = x(1:3)
          seedout%bb = x(4:6)
       end if
    else
       call diff_fun(diff,6,x,grad,0,1.)
       if (len_trim(errmsg) > 0) return
    end if

  contains
    subroutine diff_fun(val, n, x, grad, need_gradient, f_data)
      use param, only: pi, VSMALL
      use tools_io, only: string, uout, ioj_left, ioj_right
      use tools_math, only: det3sym
      real*8 :: val, x(n), grad(n)
      integer :: n, need_gradient
      real :: f_data

      real*8 :: calp, cbet, cgam, a, b, c, salp, sbet, sgam, gg(3,3)
      real*8 :: dd, ddg(6)
      real*8 :: dfg11, dfgg11(6), dfg12, dfgg12(6)
      integer :: i, ires
      logical :: calcg
      character(len=:), allocatable :: str

      ! the derivatives only if requested (not in the line searches
      ! and the samples of the global search)
      calcg = (need_gradient /= 0)

      neval = neval + 1
      a = x(1)
      b = x(2)
      c = x(3)
      calp = cos(x(4) * pi / 180d0)
      cbet = cos(x(5) * pi / 180d0)
      cgam = cos(x(6) * pi / 180d0)
      salp = sin(x(4) * pi / 180d0)
      sbet = sin(x(5) * pi / 180d0)
      sgam = sin(x(6) * pi / 180d0)
      gg(1,1) = a * a
      gg(1,2) = a * b * cgam
      gg(2,1) = gg(1,2)
      gg(1,3) = a * c * cbet
      gg(3,1) = gg(1,3)
      gg(2,2) = b * b
      gg(2,3) = b * c * calp
      gg(3,2) = gg(2,3)
      gg(3,3) = c * c

      ! not a valid metric: as different as it can be
      if (.not.(det3sym(gg) > 0d0)) then
         val = 1d0
         if (calcg) grad = 0d0
         return
      end if

      ! only recompute peak pattern for crystal 1
      call p1%from_crystal(c1,th2ini,th2end,lambda,fpol,.false.,calcg,errmsg,gg,sfc)
      if (len_trim(errmsg) > 0) goto 999
      if (p1%npeak == 0) then
         ! no reflections in the range for this cell: no overlap
         val = 1d0
         if (calcg) grad = 0d0
         return
      end if
      call p1%change_lambda(lambda,xrpd_lambda_def)
      call autocorr_gaussian(p1,alpha,sigma,dfg11,calcg,dfgg11)
      if (.not.(dfg11 > 0d0)) then
         ! the reflections of the crystal have zero intensity
         val = 1d0
         if (calcg) grad = 0d0
         return
      end if
      call crosscorr_gaussian(p1,p2r,alpha,sigma,dfg12,errmsg,calcg,dfgg12)
      if (len_trim(errmsg) > 0) goto 999

      dd = dfg12 / sqrt(dfg11 * dfg22)

      ! write output
      val = 1d0 - dd
      if (calcg) then
         ! derivatives wrt Gij (the 0.5 in the second term is missing
         ! because there are two dfgg11, one from each "1"
         ddg = -dd * (dfgg12 / max(dfg12,VSMALL) - dfgg11 / max(dfg11,VSMALL))

         ! Off-diagonal components (2,3,5) are half what they should
         ! be because we did not impose symmetric matrix
         grad(1) = a * ddg(1) + b * cgam * ddg(2) + c * cbet * ddg(3)
         grad(2) = a * cgam * ddg(2) + b * ddg(4) + c * calp * ddg(5)
         grad(3) = a * cbet * ddg(3) + b * calp * ddg(5) + c * ddg(6)
         grad(4) = - b * c * salp * ddg(5) * pi / 180d0
         grad(5) = - a * c * sbet * ddg(3) * pi / 180d0
         grad(6) = - a * b * sgam * ddg(2) * pi / 180d0
         grad = 2 * grad
      end if

      ! keep the lowest point (bestval is the lowest point that improved
      ! by besteps, for the stop of the global search)
      if (val < vmin) then
         vmin = val
         xmin = x
      end if

      ! message
      str = ""
      if (val < bestval * (1d0 - besteps)) then
         bestval = val
         nbesteval = neval
      elseif (verbose) then
         str = " | " // string(bestval,'f',12,8)  // "best for last " // string(neval - nbesteval) // " iterations"
      end if
      if (verbose) then
         write (uout,'(A," ",A," at ",7(A," "))') string(neval,8,ioj_left),&
            string(val,'f',length=12,decimal=8),&
            (string(x(i),'f',length=7,decimal=4,justify=ioj_right),i=1,3), &
            (string(x(i),'f',length=6,decimal=2,justify=ioj_right),i=4,6), &
            str
      end if

      ! force termination?
      if (imode == xrpd_vcmode_global .and. neval - nbesteval > maxfeval) then
         iresok = .true.
         call nlo_set_force_stop(ires, opt, 2)
      end if

      ! cancelled (the GUI, see abort_poll in global)
      if (imode /= xrpd_vcmode_sp) then
         if (doprogress) call progress_set(neval - nbesteval)
         if (abort_poll()) then
            errmsg = "the comparison was cancelled"
            goto 999
         end if
      end if
      return
999   continue

      ! error (errmsg is from the host): stop the minimization, if any
      val = 1d0
      iresok = .false.
      if (imode /= xrpd_vcmode_sp) call nlo_set_force_stop(ires, opt, -1)

    end subroutine diff_fun
#endif
  end subroutine gaussian_compare

  !> Whether gaussian_compare can be used: critic2 was compiled with
  !> the NLOPT library.
  module function gaussian_compare_available() result(ok)
    logical :: ok

#ifdef HAVE_NLOPT
    ok = .true.
#else
    ok = .false.
#endif

  end function gaussian_compare_available

  !> Calculate the background for a diffraction pattern with n points
  !> given by 2*theta (x) and profile intensity (y) and return it in
  !> yb(n). The x must be in increasing order. The background is
  !> estimated using robust Bayesian analysis, as proposed in David
  !> and Sivia, J. Appl. Cryst. 34 (2001) 318. nknot = number of knots
  !> in the spline (default: 20). If yamor is given (the pattern of a
  !> reference, for instance the amorphous phase, at the same x), the
  !> background is the spline plus the reference times a scale
  !> factor. The scale factor is scale0, if present and non-negative.
  !> Otherwise, it is fitted first, together with a spline with a few
  !> knots. Then, the spline with nknot knots is the background of
  !> the pattern minus the scaled reference. The scale factor used is
  !> returned in scale. The standard deviation of a point is the
  !> square root of its intensity if all the intensities are positive
  !> (counts). If they are not, or if nocounts is present and true,
  !> all points have the same deviation, the noise estimated from the
  !> pattern (minus the scaled reference, if any). If noise0 is
  !> present and positive, it is used as the deviation of all points
  !> instead. The deviation used is returned in sigma (-1 if the
  !> square root of the intensities is used). The minimizations are
  !> done in reduced units (zero mean and unit spread), in which the
  !> parameters are of the order of one regardless of the units and
  !> the offset of the patterns. The calculation can be cancelled
  !> (abort_poll in global): it returns with an errmsg. It counts its
  !> progress (progress_start in global) in minimizations.
  module function david_sivia_calculate_background(n,x,y,errmsg,nknot,yamor,scale0,scale,nocounts,noise0,sigma) result(yb)
    use tools_math, only: splinefit, splineval
#ifdef HAVE_NLOPT
    use nlopt_f, only: NLOPT_LN_PRAXIS
    use global, only: abort_poll, abort_requested, progress_start, progress_step
#endif
    integer, intent(in) :: n
    real*8, intent(in) :: x(n)
    real*8, intent(in) :: y(n)
    character(len=:), allocatable, intent(out) :: errmsg
    real*8 :: yb(n)
    integer, intent(in), optional :: nknot
    real*8, intent(in), optional :: yamor(n)
    real*8, intent(in), optional :: scale0
    real*8, intent(out), optional :: scale
    logical, intent(in), optional :: nocounts
    real*8, intent(in), optional :: noise0
    real*8, intent(out), optional :: sigma
#ifndef HAVE_NLOPT
    errmsg = "david_sivia_calculate_background can only be used if nlopt is available"
    yb = 0d0
    if (present(scale)) scale = 0d0
    if (present(sigma)) sigma = 0d0
    return
#else
    integer :: i, nk, nkfit
    real*8, allocatable :: xk(:), yk(:), c(:,:), sig(:), sigt(:), yfit(:), yref(:), yd(:)
    real*8 :: y0, q, ya0, qa, sc, snoise
    logical :: doamor, fitscale, counts, givennoise
    integer*8 :: opt ! the minimization that is running

    integer, parameter :: praxis_seed = 20261208 ! seed of the random numbers of the minimizer
    integer, parameter :: nknot0 = 20
    integer, parameter :: nknot_scale = 4 ! number of knots in the fit of the scale factor of the reference
    real*8, parameter :: ftol_eps = 1d-8
    real*8, parameter :: scale_ini = 0.5d0 ! initial scale factor (reduced units), if the reference and the pattern do not correlate
    integer, parameter :: nanneal = 6 ! number of steps in the reduction of the deviations down to their final values
    real*8, parameter :: spread_eps = 1d-12 ! a set of values is constant if its spread is below this, relative to the largest
    real*8, parameter :: noise_min = 1d-8 ! minimum and maximum for a given noise, relative to the spread of the intensities
    real*8, parameter :: noise_max = 1d2

    ! initialize
    errmsg = ""
    yb = 0d0
    if (present(scale)) scale = 0d0
    if (present(sigma)) sigma = -1d0
    nkfit = nknot0
    if (present(nknot)) nkfit = nknot
    if (nkfit < 2) then
       errmsg = "the number of knots must be at least 2"
       return
    end if
    if (n < 3) then
       errmsg = "not enough points in the pattern"
       return
    end if
    if (x(n) <= x(1)) then
       errmsg = "the 2*theta range of the pattern is zero"
       return
    end if
    allocate(sig(n),sigt(n),yfit(n))

    ! Standard deviations of the points. If the intensities are all
    ! positive, they are assumed to be counts (the deviation is the
    ! square root), unless nocounts is used. Otherwise (e.g. a
    ! normalized pattern, or one from which something has been
    ! subtracted), the noise is estimated from the pattern, or given
    ! by the user.
    givennoise = .false.
    if (present(noise0)) givennoise = (noise0 > 0d0)
    counts = (minval(y) > 0d0) .and. .not.givennoise
    if (present(nocounts)) counts = counts .and. .not.nocounts
    snoise = 0d0
    if (givennoise) then
       ! a noise very far from the spread of the intensities is not
       ! meaningful, and gives overflows in the objective function
       snoise = noise0
       call mean_spread(y,y0,q)
       if (q > 0d0 .and. (snoise < noise_min * q .or. snoise > noise_max * q)) then
          errmsg = "the noise is too small or too large for the intensities in the pattern"
          return
       end if
    end if
    if (present(sigma) .and. .not.counts) sigma = snoise

    ! the reference pattern
    doamor = present(yamor)
    fitscale = .false.
    sc = 0d0
    if (doamor) then
       fitscale = .true.
       if (present(scale0)) fitscale = (scale0 < 0d0)
       if (.not.fitscale) sc = scale0
    end if

    ! The minimizer (praxis) uses random numbers, which nlopt seeds
    ! with the time: seed them, so that the background of a pattern
    ! is always the same. (The seed is that of nlopt in this thread
    ! from now on: no other minimization in critic2 uses it.)
    call nlosr(praxis_seed)

    ! the progress: one set of minimizations, and one more for the
    ! scale factor of the reference
    call progress_start(merge(2,1,fitscale) * (nanneal + 1),"minimizations")

    ! The scale factor of the reference is fitted first, together
    ! with a spline with only a few knots. With many knots, the
    ! spline alone can follow the reference, and the scale factor is
    ! not determined.
    if (fitscale) then
       call mean_spread(yamor,ya0,qa)
       if (qa <= 0d0) then
          errmsg = "the reference pattern is constant"
          return
       end if
       call mean_spread(y,y0,q)
       if (q > 0d0) then
          yfit = (y - y0) / q
          yref = (yamor - ya0) / qa
          call set_deviations(y)
          call set_knots(min(nkfit,nknot_scale))
          allocate(yk(nk+1))
          yk = 0d0
          yk(nk+1) = sum(yfit * yref) / real(n,8)
          if (yk(nk+1) <= 0d0) yk(nk+1) = scale_ini
          call run_optimization_steps(nk+1)
          if (len_trim(errmsg) > 0) return
          sc = abs(yk(nk+1)) * q / qa
          deallocate(yk)
       end if
    end if

    ! The spline, with the reference (if any) at a fixed scale: the
    ! background of the pattern minus the scaled reference.
    call set_knots(nkfit)
    allocate(yk(nk))
    if (doamor) then
       yd = y - sc * yamor
    else
       yd = y
    end if
    call mean_spread(yd,y0,q)
    yk = 0d0
    if (q > 0d0) then
       yfit = (yd - y0) / q
       call set_deviations(yd)
       if (present(sigma) .and. .not.counts) sigma = snoise
       call run_optimization_steps(nk)
       if (len_trim(errmsg) > 0) return
    else
       ! constant: the spline is the constant
       q = 1d0
    end if

    ! output the final background pattern
    c = splinefit(nk,xk,yk)
    do i = 1, n
       yb(i) = y0 + q * splineval(nk,c,x(i))
    end do
    if (doamor) yb = yb + sc * yamor
    if (present(scale)) scale = sc

  contains
    !> Mean (vmean) and spread (vspread, the standard deviation) of
    !> the n values in v. The spread is zero if the values are the
    !> same to within rounding errors.
    subroutine mean_spread(v,vmean,vspread)
      real*8, intent(in) :: v(n)
      real*8, intent(out) :: vmean, vspread

      vmean = sum(v) / real(n,8)
      vspread = sqrt(sum((v - vmean)**2) / real(n,8))
      if (vspread <= spread_eps * maxval(abs(v))) vspread = 0d0

    end subroutine mean_spread

    !> Set nk equally spaced knots (xk) spanning the range of x.
    subroutine set_knots(nk_)
      integer, intent(in) :: nk_

      integer :: k

      nk = nk_
      if (allocated(xk)) deallocate(xk)
      allocate(xk(nk))
      do k = 1, nk
         xk(k) = x(1) + real(k - 1,8) / real(nk - 1,8) * (x(n) - x(1))
      end do

    end subroutine set_knots

    !> Deviations in reduced units (sigt) of the points of the
    !> pattern v (the pattern, or the pattern minus the scaled
    !> reference): the square root of the intensities (counts; the
    !> reference is assumed to carry much less noise than the
    !> pattern), or the noise (snoise), given or estimated from v.
    subroutine set_deviations(v)
      real*8, intent(in) :: v(n)

      if (counts) then
         sigt = sqrt(y) / q
      else
         if (.not.givennoise) snoise = profile_noise(n,v)
         sigt = snoise / q
      end if

    end subroutine set_deviations

    !> Minimize the objective function with np parameters, starting
    !> at yk, for the intensities in yfit, in steps. With deviations
    !> much smaller than the height of the peaks, the objective
    !> function has many local minima. Therefore, start with the
    !> deviations (sigt) scaled up to the spread of the intensities
    !> (or not scaled, if their mean is larger), for which the
    !> function is smooth, and reduce them in steps down to sigt,
    !> following the minimum. The initial step of each minimization
    !> is the mean deviation: the default in nlopt is the smallest
    !> non-zero parameter, and parameters close to zero are normal
    !> here. Sets errmsg on error, or if the calculation is
    !> cancelled (lsfun stops the minimization).
    subroutine run_optimization_steps(np)
      integer, intent(in) :: np

      integer :: k, nstep
      integer :: ires
      real*8 :: sbar, ym, sig0, fac, ssq

      sbar = sum(sigt) / real(n,8)
      call mean_spread(yfit,ym,sig0)
      nstep = nanneal
      if (sig0 <= sbar) then
         ! nothing to reduce: a single minimization
         sig0 = sbar
         nstep = 0
      end if
      do k = nanneal - nstep, nanneal
         fac = (sig0 / sbar)**(real(nanneal - k,8) / real(nanneal,8))
         sig = sigt * fac
         call nlo_create(opt, NLOPT_LN_PRAXIS, np)
         call nlo_set_ftol_rel(ires, opt, ftol_eps)
         call nlo_set_initial_step1(ires, opt, sbar * fac)
         call nlo_set_min_objective(ires, opt, lsfun, 0)
         call nlo_optimize(ires, opt, yk, ssq)
         call nlo_destroy(opt)
         if (abort_requested) then
            errmsg = "the calculation of the background was cancelled"
            return
         end if
         call nlopt_errmsg(ires,errmsg)
         if (len_trim(errmsg) > 0) return
         ! (a single minimization counts as all of them)
         call progress_step(merge(nanneal + 1,1,nstep == 0))
      end do

    end subroutine run_optimization_steps

    subroutine lsfun(val, nin, yin, grad, need_gradient, f_data)
      real*8 :: val, yin(nin), grad(nin)
      integer :: nin, need_gradient
      real :: f_data

      integer :: i, ires
      real*8 :: t, s, ybi

      real*8, parameter :: sqrt2 = sqrt(2d0) ! t is in units of sqrt(2)*sigma (David and Sivia, equation 12)

      ! cancelled: stop the minimization
      if (abort_poll()) then
         val = 0d0
         call nlo_set_force_stop(ires, opt, -1)
         return
      end if

      ! the scale factor of the reference, if fitted, is the last parameter
      c = splinefit(nk,xk,yin(1:nk))
      s = 0d0
      if (nin > nk) s = abs(yin(nin))
      val = 0d0
      do i = 1, n
         ybi = splineval(nk,c,x(i))
         if (nin > nk) ybi = ybi + s * yref(i)
         t = (yfit(i) - ybi) / (sqrt2 * sig(i))
         val = val - loglike_bayes(t)
      end do

    end subroutine lsfun
#endif
  end function david_sivia_calculate_background

  !> Calculate the background of a diffraction pattern, given by the
  !> 2*theta (x, in increasing order) and the intensities (y) of its
  !> points, with david_sivia_calculate_background, and return it in
  !> yb, at the same points. If xa and ya are present, they are the
  !> pattern of a reference (for instance, the amorphous phase): its
  !> 2*theta, in strictly increasing order and covering the range of
  !> the pattern, and its intensities. The reference is interpolated
  !> to the points of the pattern, and the background is then the
  !> spline plus the reference times a scale factor. nknot, scale0,
  !> scale, nocounts, noise0 and sigma are as in
  !> david_sivia_calculate_background. If there is an error, or the
  !> calculation is cancelled, return the reason in errmsg (empty if
  !> there is none); yb is then not allocated.
  module subroutine xrpd_calculate_background(x,y,yb,errmsg,nknot,xa,ya,scale0,scale,nocounts,noise0,sigma)
    use tools_math, only: interp1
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

    integer :: i, n, na
    real*8 :: xeps
    real*8, allocatable :: yamor(:)
    character(len=:), allocatable :: emsg

    ! initialize
    errmsg = ""
    if (present(scale)) scale = 0d0
    if (present(sigma)) sigma = 0d0

    ! the pattern
    n = size(x,1)
    if (n < 3 .or. size(y,1) /= n) then
       errmsg = "not enough points in the pattern"
       return
    end if
    if (any(x(2:n) < x(1:n-1))) then
       errmsg = "the 2*theta in the pattern must be in increasing order"
       return
    end if

    ! the reference, at the points of the pattern
    if (present(xa) .neqv. present(ya)) then
       errmsg = "the reference needs its 2*theta and its intensities"
       return
    end if
    if (present(xa)) then
       na = size(xa,1)
       if (na < 2 .or. size(ya,1) /= na) then
          errmsg = "not enough points in the amorphous reference"
          return
       end if
       if (any(xa(2:na) <= xa(1:na-1))) then
          errmsg = "the 2*theta in the amorphous reference must be in increasing order"
          return
       end if
       xeps = 1d-6 * (x(n) - x(1))
       if (xa(1) > x(1) + xeps .or. xa(na) < x(n) - xeps) then
          errmsg = "the amorphous reference does not cover the 2*theta range of the pattern"
          return
       end if
       allocate(yamor(n))
       do i = 1, n
          yamor(i) = interp1(na,xa,ya,x(i))
       end do
    end if

    ! the background; with a reference, scaled reference plus spline
    ! (yamor is absent if not allocated; the message goes through a
    ! local variable: gfortran loses that of an array function if it
    ! is given a dummy argument)
    yb = david_sivia_calculate_background(n,x,y,emsg,nknot=nknot,yamor=yamor,scale0=scale0,scale=scale,&
       nocounts=nocounts,noise0=noise0,sigma=sigma)
    errmsg = emsg
    if (len_trim(errmsg) > 0) deallocate(yb)

  end subroutine xrpd_calculate_background

  !> Whether the processing of XRPD patterns (the background,
  !> xrpd_calculate_background, and the fit of the peaks,
  !> xrpd_peaks_from_profile) can be used: critic2 was compiled with
  !> the NLOPT library.
  module function xrpd_processing_available() result(ok)
    logical :: ok

#ifdef HAVE_NLOPT
    ok = .true.
#else
    ok = .false.
#endif

  end function xrpd_processing_available

  !xx! private procedures


  !> X-ray atomic form factor of atomic number iz at s =
  !> sin(theta)/lambda (1/angstrom), times the Debye-Waller factor
  !> exp(-s^2) (B = 1 angstrom^2 for all atoms). Analytical fits from
  !> ITC vol. C, 3rd ed. (2004): table 6.1.1.4 for s < 2 and table
  !> 6.1.1.5 for s >= 2 (zero for H). Returns the form factor in f
  !> and its derivative with respect to s in dfds. The result is
  !> .false. if there are no scattering factors for iz.
  function form_factor(iz,s,f,dfds) result(ok)
    use param, only: cscatt, c2scatt
    integer, intent(in) :: iz
    real*8, intent(in) :: s
    real*8, intent(out) :: f
    real*8, intent(out), optional :: dfds
    logical :: ok

    real*8 :: ebs(4), f0, df0, edw

    f = 0d0
    if (present(dfds)) dfds = 0d0
    ok = (iz >= 1 .and. iz <= size(cscatt,2))
    if (.not.ok) return

    if (s < 2d0) then
       ebs = exp(-cscatt(2:8:2,iz) * s * s)
       f0 = sum(cscatt(1:7:2,iz) * ebs) + cscatt(9,iz)
       df0 = -2d0 * s * sum(cscatt(1:7:2,iz) * cscatt(2:8:2,iz) * ebs)
    elseif (iz == 1) then
       return
    else
       f0 = exp(c2scatt(1,iz) + c2scatt(2,iz) * s + c2scatt(3,iz) * s * s / 10d0 +&
          c2scatt(4,iz) * s * s * s / 100d0)
       df0 = f0 * (c2scatt(2,iz) + 2d0 * c2scatt(3,iz) * s / 10d0 +&
          3d0 * c2scatt(4,iz) * s * s / 100d0)
    end if
    edw = exp(-s * s)
    f = f0 * edw
    if (present(dfds)) dfds = (df0 - 2d0 * s * f0) * edw

  end function form_factor

  !> Gaussian self-correlation of the peak pattern p (sorted by
  !> angle): the same as crosscorr_gaussian(p,p,...), with each pair of
  !> peaks visited once. If calcg, return in d11g the derivatives with
  !> respect to the metric tensor of one of the two copies of p, as
  !> crosscorr_gaussian does (requires p%havegradients; d11g is not
  !> used if not calcg).
  subroutine autocorr_gaussian(p,alpha,sigma,d11,calcg,d11g)
    use param, only: pi
    type(xrpd_peaklist), intent(in) :: p
    real*8, intent(in) :: alpha, sigma
    real*8, intent(out) :: d11
    logical, intent(in) :: calcg
    real*8, intent(inout) :: d11g(6)

    real*8 :: zp, z2p, thdeps, expt, thdif, sumoff
    integer :: i, j

    real*8, parameter :: eps_discard = 1d-10

    zp = pi / (alpha**2 + 4d0 * pi * sigma**2)
    z2p = 2d0 * zp
    thdeps = sqrt(abs(-log(eps_discard) / zp))

    ! the diagonal, and twice the pairs i < j
    d11 = 0d0
    sumoff = 0d0
    if (calcg) d11g = 0d0
    do i = 1, p%npeak
       d11 = d11 + p%ip(i) * p%ip(i)
       if (calcg) d11g = d11g + p%ip(i) * p%ipg(:,i)
       do j = i+1, p%npeak
          thdif = p%th2(i) - p%th2(j)
          if (-thdif > thdeps) exit
          expt = exp(-zp * thdif * thdif)
          sumoff = sumoff + p%ip(i) * p%ip(j) * expt
          if (calcg) d11g = d11g + expt * (p%ip(j) * p%ipg(:,i) + p%ip(i) * p%ipg(:,j) -&
             z2p * p%ip(i) * p%ip(j) * thdif * (p%th2g(:,i) - p%th2g(:,j)))
       end do
    end do
    d11 = (d11 + 2d0 * sumoff) * sqrt(zp / pi)
    if (calcg) d11g = d11g * sqrt(zp / pi)

  end subroutine autocorr_gaussian

  !> Estimate of the standard deviation of the noise in a pattern
  !> with n points and intensities y, from the second differences of
  !> consecutive points, which cancel the smooth part of the pattern:
  !> for independent points with deviation sigma, the second
  !> difference has deviation sqrt(6)*sigma. The median of the
  !> absolute values is used, so the peaks have little effect.
  function profile_noise(n,y) result(sigma)
    use tools, only: qcksort
    integer, intent(in) :: n
    real*8, intent(in) :: y(n)
    real*8 :: sigma

    integer :: m
    real*8, allocatable :: d(:)

    real*8, parameter :: mad_to_sigma = 1.4826d0 ! median of |x| to standard deviation, normal distribution
    real*8, parameter :: sigma_floor = 1d-6 ! minimum, relative to the range of intensities

    sigma = 0d0
    m = n - 2
    if (m >= 1) then
       d = abs(y(1:m) - 2d0 * y(2:m+1) + y(3:m+2))
       call qcksort(d)
       if (mod(m,2) == 0) then
          sigma = 0.5d0 * (d(m/2) + d(m/2+1))
       else
          sigma = d(m/2+1)
       end if
       sigma = mad_to_sigma * sigma / sqrt(6d0)
    end if
    sigma = max(sigma,sigma_floor * (maxval(y) - minval(y)),tiny(1d0))

  end function profile_noise

  !> Returns the log(likelihood) of a point of a diffraction pattern
  !> for the robust estimation of its background, from David and
  !> Sivia, J. Appl. Cryst. 34 (2001) 318, equation 12: the Bragg peaks
  !> are a positive contribution A with a Jeffreys (1/A) prior, which
  !> is integrated out:
  !>   f(t) = ln( int_eps^infty exp(-(u-t)^2)/u du ) - f0
  !> with t = (y_obs - y_bckgrnd) / (sqrt(2)*sigma), u = A /
  !> (sqrt(2)*sigma), and f0 the value at t = 0 (so f(0) = 0). The
  !> integral needs a small positive lower limit; its value (eps =
  !> 4e-6) is unimportant, since the function only changes slowly with
  !> it. f falls off quadratically below the background (t < 0) and
  !> logarithmically above it. The spline was fitted (clamped, with the
  !> exact derivatives at the ends) to the integral, calculated to a
  !> relative precision of 1e-13, at knots every 0.25 between -6 and
  !> 10; it is within 2e-4 of the integral. Outside that range, the
  !> asymptotic forms: -t^2 for t < -6 (within 0.07 down to t = -10)
  !> and -ln(t) for t > 10 (within 0.006), shifted to be continuous.
  !> The knots are equally spaced, so the interval of t is found
  !> directly.
  function loglike_bayes(t)
    real*8, intent(in) :: t
    real*8 :: loglike_bayes

    integer :: i
    real*8 :: h

    integer, parameter :: nknot = 65
    real*8, parameter :: c(5,nknot) = reshape((/&
       -3.62600747244335E+01,1.20175671244624E+01,-9.98729361492920E-01,1.36812926598395E-04,-6.00000000000000E+00,&
       -3.33181013907093E+01,1.15182280961397E+01,-9.98626751797964E-01,1.54061007378914E-04,-5.75000000000000E+00,&
       -3.05009561314585E+01,1.10189436066796E+01,-9.98511206042444E-01,1.74427524939347E-04,-5.50000000000000E+00,&
       -2.78086244547361E+01,1.05197207088193E+01,-9.98380385398725E-01,1.98485395685566E-04,-5.25000000000000E+00,&
       -2.52410899502844E+01,1.00205677321316E+01,-9.98231521351926E-01,2.27140918809710E-04,-5.00000000000000E+00,&
       -2.27983339382591E+01,9.52149456037795E+00,-9.98061165662840E-01,2.61518463503307E-04,-4.75000000000000E+00,&
       -2.04803350347926E+01,9.02251301225844E+00,-9.97865026815198E-01,3.03098704648619E-04,-4.50000000000000E+00,&
       -1.82870686099867E+01,8.52363732985796E+00,-9.97637702786683E-01,3.53833086421673E-04,-4.25000000000000E+00,&
       -1.62185061053044E+01,8.02488482216832E+00,-9.97372327971853E-01,4.16329941288041E-04,-4.00000000000000E+00,&
       -1.42746141651052E+01,7.52627672004639E+00,-9.97060080515904E-01,4.94119293051654E-04,-3.75000000000000E+00,&
       -1.24553535195119E+01,7.02783932715588E+00,-9.96689491046116E-01,5.92045803614383E-04,-3.50000000000000E+00,&
       -1.07606775301976E+01,6.52960559022100E+00,-9.96245456693394E-01,7.16858709409962E-04,-3.25000000000000E+00,&
       -9.19053027276838E+00,6.03161727288232E+00,-9.95707812661344E-01,8.78114192516932E-04,-3.00000000000000E+00,&
       -7.74484397230488E+00,5.53392801296274E+00,-9.95049227016938E-01,1.08958182477181E-03,-2.75000000000000E+00,&
       -6.42353552103674E+00,5.03660769604642E+00,-9.94232040648352E-01,1.37148143596733E-03,-2.50000000000000E+00,&
       -5.22650167016822E+00,4.53974882849149E+00,-9.93203429571377E-01,1.75411786565860E-03,-2.25000000000000E+00,&
       -4.15361226930191E+00,4.04347601080561E+00,-9.91887841172147E-01,2.28392266183164E-03,-2.00000000000000E+00,&
       -3.20470057038217E+00,3.54796032571863E+00,-9.90174899175786E-01,3.03373859318867E-03,-1.75000000000000E+00,&
       -2.37954901798548E+00,3.05344170211696E+00,-9.87899595230891E-01,4.12076344727552E-03,-1.50000000000000E+00,&
       -1.67786793022931E+00,2.56026454764788E+00,-9.84809022645425E-01,5.73865234898108E-03,-1.25000000000000E+00,&
       -1.09926269078973E+00,2.06893603364060E+00,-9.80505033383686E-01,8.21637163679156E-03,-1.00000000000000E+00,&
       -6.43181866159232E-01,1.58022408663066E+00,-9.74342754656093E-01,1.21285495362429E-02,-7.50000000000000E-01,&
       -3.08832758081070E-01,1.09532681234065E+00,-9.65246342503914E-01,1.85058823552211E-02,-5.00000000000000E-01,&
       -9.50397969906009E-02,6.16173494030301E-01,-9.51366930737499E-01,2.92388258636400E-02,-2.50000000000000E-01,&
       0.00000000000000E+00,1.45972308510984E-01,-9.29437811339769E-01,4.78368252594090E-02,0.00000000000000E+00,&
       -2.08493356863113E-02,-3.09777192422761E-01,-8.93560192395213E-01,8.07529598564898E-02,2.50000000000000E-01,&
       -1.52879380818945E-01,-7.41416108647276E-01,-8.32995472502847E-01,1.39153526544980E-01,5.00000000000000E-01,&
       -3.88121351159926E-01,-1.13182255867152E+00,-7.28630327594115E-01,2.38918494601407E-01,7.50000000000000E-01,&
       -7.12883284824291E-01,-1.45134050473081E+00,-5.49441456643061E-01,3.88620540791408E-01,1.00000000000000E+00,&
       -1.10398630609732E+00,-1.65319488165395E+00,-2.57976051049508E-01,5.42410076768519E-01,1.25000000000000E+00,&
       -1.52493337225189E+00,-1.68048101778461E+00,1.48831506526881E-01,5.32685780667286E-01,1.50000000000000E+00,&
       -1.92742844221719E+00,-1.50618668064605E+00,5.48345842027342E-01,2.17857359131060E-01,1.75000000000000E+00,&
       -2.26629947601557E+00,-1.19116550479531E+00,7.11738861375634E-01,-1.65818326721144E-01,2.00000000000000E+00,&
       -2.52219808473344E+00,-8.66387010367704E-01,5.87375116334776E-01,-2.91737345020444E-01,2.25000000000000E+00,&
       -2.70664228857038E+00,-6.27400204391649E-01,3.68572107569444E-01,-2.15154560440475E-01,2.50000000000000E+00,&
       -2.84381837295209E+00,-4.83455630689516E-01,2.07206187239089E-01,-1.15487413386802E-01,2.75000000000000E+00,&
       -2.95353638475619E+00,-4.01506427079997E-01,1.20590627198988E-01,-5.51546565337020E-02,3.00000000000000E+00,&
       -3.04723786883459E+00,-3.51552611580572E-01,7.92246347987120E-02,-2.72629666581317E-02,3.25000000000000E+00,&
       -3.13060046590885E+00,-3.17052100429616E-01,5.87774098051139E-02,-1.55165038817451E-02,3.50000000000000E+00,&
       -3.20643234827659E+00,-2.90572740004886E-01,4.71400318938064E-02,-1.02988838123022E-02,3.75000000000000E+00,&
       -3.27629020134401E+00,-2.68933764772790E-01,3.94158690345803E-02,-7.57440775957363E-03,4.00000000000000E+00,&
       -3.34117850084379E+00,-2.50646031710420E-01,3.37350632149005E-02,-5.88912066822722E-03,4.25000000000000E+00,&
       -3.40182358483091E+00,-2.34882710228262E-01,2.93182227137297E-02,-4.72486539549877E-03,4.50000000000000E+00,&
       -3.45878569949017E+00,-2.21109511133053E-01,2.57745736671056E-02,-3.87073232973023E-03,4.75000000000000E+00,&
       -3.51251264661189E+00,-2.08947986611325E-01,2.28715244198079E-02,-3.22169206285494E-03,5.00000000000000E+00,&
       -3.56337051192697E+00,-1.98116291663206E-01,2.04552553726666E-02,-2.71636764304617E-03,5.25000000000000E+00,&
       -3.61166357462640E+00,-1.88397982909944E-01,1.84179796403818E-02,-2.31542543874763E-03,5.50000000000000E+00,&
       -3.65764812514884E+00,-1.79623135359518E-01,1.66814105613209E-02,-1.99229909851972E-03,5.75000000000000E+00,&
       -3.70154245050205E+00,-1.71655986159830E-01,1.51871862374308E-02,-1.72840660399665E-03,6.00000000000000E+00,&
       -3.74353425425536E+00,-1.64386469279364E-01,1.38908812844329E-02,-1.51039797319452E-03,6.25000000000000E+00,&
       -3.78378629146325E+00,-1.57724228257122E-01,1.27580828045373E-02,-1.32846889104066E-03,6.50000000000000E+00,&
       -3.82244072567867E+00,-1.51594274771923E-01,1.17617311362568E-02,-1.17528326619798E-03,6.75000000000000E+00,&
       -3.85962254997667E+00,-1.45933774816207E-01,1.08802686866086E-02,-1.04526234248681E-03,7.00000000000000E+00,&
       -3.89544230911191E+00,-1.40689627162119E-01,1.00963219297434E-02,-9.34103039989864E-04,7.25000000000000E+00,&
       -3.92999829114183E+00,-1.35816610517245E-01,9.39574464975135E-03,-8.38444128996585E-04,7.50000000000000E+00,&
       -3.96337831042005E+00,-1.31275946466556E-01,8.76691155300413E-03,-7.55630262730733E-04,7.75000000000000E+00,&
       -3.99566117178748E+00,-1.27034171364316E-01,8.20018885595664E-03,-6.83542228069101E-04,8.00000000000000E+00,&
       -4.02691788317238E+00,-1.23062241104101E-01,7.68753218490492E-03,-6.20473053468906E-04,8.25000000000000E+00,&
       -4.05721266757831E+00,-1.19334813709174E-01,7.22217739480308E-03,-5.65035847693629E-04,8.50000000000000E+00,&
       -4.08660381360354E+00,-1.15829669233215E-01,6.79840050903280E-03,-5.16096123604370E-04,8.75000000000000E+00,&
       -4.11514439488197E+00,-1.12527237001874E-01,6.41132841632958E-03,-4.72715046476502E-04,9.00000000000000E+00,&
       -4.14288288227901E+00,-1.09410206864924E-01,6.05679213147226E-03,-4.34126106957144E-04,9.25000000000000E+00,&
       -4.16986366770745E+00,-1.06463209444242E-01,5.73119755125456E-03,-3.99641608060719E-04,9.50000000000000E+00,&
       -4.19612751462168E+00,-1.03672543470126E-01,5.43146634520891E-03,-3.68861681368848E-04,9.75000000000000E+00,&
       -4.22171194730641E+00,-1.01025971862779E-01,0.00000000000000E+00,0.00000000000000E+00,1.00000000000000E+01/),&
       shape(c))
    real*8, parameter :: tlo = c(5,1), thi = c(5,nknot) ! range of the spline
    real*8, parameter :: dt = (thi - tlo) / (nknot - 1) ! spacing of the knots
    real*8, parameter :: lllo = c(1,1), llhi = c(1,nknot)

    if (t < tlo) then
       loglike_bayes = lllo - (t * t - tlo * tlo)
    elseif (t <= thi) then
       i = min(int((t - tlo) / dt) + 1,nknot - 1)
       h = t - c(5,i)
       loglike_bayes = c(1,i) + h * (c(2,i) + h * (c(3,i) + h * c(4,i)))
    else
       loglike_bayes = llhi - log(t / thi)
    end if

  end function loglike_bayes

  !> Set the error message (errmsg) from the return code of an NLOPT
  !> optimization (ires). The message is not changed if the code is
  !> not one of the failure codes.
  subroutine nlopt_errmsg(ires,errmsg)
    integer, intent(in) :: ires
    character(len=:), allocatable, intent(inout) :: errmsg

    if (ires == -1) then
       errmsg = "FAILURE"
    elseif (ires == -2) then
       errmsg = "FAILURE: invalid arguments"
    elseif (ires == -3) then
       errmsg = "FAILURE: out of memory"
    elseif (ires == -4) then
       errmsg = "FAILURE: roundoff errors limited progress"
    elseif (ires == -5) then
       errmsg = "FAILURE: termination forced by user"
    end if

  end subroutine nlopt_errmsg

end submodule powderproc
