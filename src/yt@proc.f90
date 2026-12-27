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

! This module contains code for the Yu and Trinkle Bader integration-on-a-grid.
! See:
!    Min Yu, Dallas Trinkle, J. Chem. Phys. 134 (2011) 064111.
! for details on the algorithm.
submodule (yt) proc
  implicit none

contains

  !> Do the YT integration on system s and field iref. Return the
  !> number of basins (bas%nattr), their coordinates (crystallographic
  !> coordinates, bas%xattr), the integer id that gives the basin for
  !> each grid point (bas%idg; a point shared between basins has the
  !> basin of the higher neighbor that takes the most of its flux, and
  !> a point in the basin of a discarded attractor has zero) and the
  !> logical unit of an open scratch file containing the weights
  !> (bas%luw).  If the arithmetic
  !> expression bas%expr is not empty, then apply that expression to
  !> the basin attractors. If the expression is non-zero, discard the
  !> attractor. If bas%atexist is true, then the code is aware of the
  !> presence of atoms, which are added as attractors at the beginning
  !> of the run, followed by the known non-nuclear maxima (the other
  !> critical points with the type of the nuclei). Two attractors are
  !> considered equal if they are within a distance of bas%ratom
  !> (bohr). The maxima given to an atom from farther than bas%rfar
  !> are noted in bas%far (basindat_note_far). An invalid discard
  !> expression returns a non-empty errmsg.
  module subroutine yt_integrate(s,bas,errmsg)
    use systemmod, only: system
    use global, only: abort_poll, progress_start, progress_set
    use tools_math, only: m_x2c_from_cellpar, matinv
    use tools_io, only: ferror, faterr, fopen_scratch
    use param, only: vsmall, icrd_crys
    use tools, only: qcksort
    use types, only: realloc, basindat, basindat_note_far
    type(system), intent(inout) :: s
    type(basindat), intent(inout) :: bas
    character(len=:), allocatable, intent(out) :: errmsg

    real*8, allocatable :: g(:)
    integer, allocatable :: io(:), iio(:), vec(:,:)
    integer :: i, ii, j, n(3), nn, nvec, ib(3), jb(3), jj, k, kk
    real*8 :: csum
    integer :: nhi
    integer, allocatable :: ibasin(:), ihi(:), inear(:,:), nlo(:), imax(:)
    real*8, allocatable :: chi(:), fnear(:,:), al(:)
    logical :: isias, isassigned, ok
    integer :: nid
    real*8 :: dv(3), fval, x(3), dist

    integer, parameter :: ypollstep = 4096 ! grid points between cancel checks

    errmsg = ""
    if (.not.s%isinit) &
       call ferror("yt_integrate","system not initialized",faterr)
    if (.not.allocated(s%c)) &
       call ferror("yt_integrate","system does not have crystal",faterr)

    ! Pre-allocate atoms and nnm as maxima: the atoms, which are the
    ! first in the list (attractor i is atom i), and the other
    ! critical points with the type of the nuclei.
    allocate(bas%xattr(3,s%f(s%iref)%ncpcel))
    bas%xattr = 0d0
    bas%nattr = 0
    if (bas%atexist) then
       do i = 1, s%f(s%iref)%ncpcel
          if (i > s%c%ncel .and. s%f(s%iref)%cpcel(i)%typ /= s%f(s%iref)%typnuc) cycle
          bas%nattr = bas%nattr + 1
          bas%xattr(:,bas%nattr) = s%f(s%iref)%cpcel(i)%x
       end do
    end if

    ! Copy the field onto a one-dimensional array
    do i = 1, 3
       n(i) = size(bas%f,i)
    end do
    nn = n(1)*n(2)*n(3)
    allocate(g(nn))
    g = reshape(bas%f,shape(g))

    ! sort g, from smaller to larger field value
    allocate(io(nn),iio(nn))
    do i = 1, nn
       io(i) = i
    end do
    call qcksort(g,io,1,nn)
    do i = 1, nn
       iio(io(i)) = i
    end do

    ! copy the voronoi-relevant vectors. The flux to a neighbor is
    ! the area of the facet times the gradient along the vector that
    ! joins the two points: area / distance times the difference in
    ! the field (eq. 5 of the paper)
    nvec = s%f(s%iref)%grid%nvec
    vec = s%f(s%iref)%grid%vec(:,1:nvec)
    allocate(al(nvec))
    do k = 1, nvec
       al(k) = s%f(s%iref)%grid%area(k) / norm2(matmul(s%f(s%iref)%grid%x2cg,real(vec(:,k),8)))
    end do

    ! run over grid points in order of decreasing density
    allocate(ibasin(nn),ihi(nvec),chi(nvec),inear(nvec,nn),fnear(nvec,nn),nlo(nn),imax(nn))
    ibasin = 0
    imax = 0
    ihi = 0
    chi = 0d0
    nlo = 0
    inear = 0
    fnear = 0d0
    call progress_start(nn,"grid points")
    do ii = nn, 1, -1
       ! a cancelled calculation (the GUI): the caller stops
       if (mod(nn-ii,ypollstep) == 0) then
          if (abort_poll()) return
          call progress_set(nn - ii)
       end if

       ! find the number of points with higher density
       nhi = 0
       i = io(ii)
       ib = to3(i)
       csum = 0d0
       chi = 0d0
       do k = 1, nvec
          jb = ib + vec(:,k)
          j = to1(jb)
          jj = iio(j)
          if (jj > ii) then
             nhi = nhi + 1
             ihi(nhi) = jj
             chi(nhi) = max(al(k) * (g(j) - g(i)),vsmall)
             csum = csum + chi(nhi)
          end if
       end do

       ! classify the point
       nlo(ii) = 0
       if (nhi == 0) then
          ! this is a local maximum
          dv = real(ib-1,8) / n

          ! check if it is an atom (use ratom)
          isassigned = .false.
          if (bas%atexist) then
             nid = s%c%identify_atom(dv,icrd_crys,dist=dist,distmax=bas%ratom)
             if (nid > 0) then
                ibasin(ii) = nid
                isassigned = .true.
                if (dist > bas%rfar) call basindat_note_far(bas,dv,g(i),dist,nid)
             end if
          end if
          ! check if it is a known nnm
          if (.not.isassigned .and. bas%ratom > vsmall) then
             do k = 1, bas%nattr
                if (s%c%are_lclose(dv,bas%xattr(:,k),bas%ratom)) then
                   ibasin(ii) = k
                   isassigned = .true.
                   exit
                end if
             end do
          end if
          ! well, it must be a new attractor then
          if (.not.isassigned) then
             ok = .true.
             if (len_trim(bas%expr) > 0) then
                x = s%c%x2c(dv)
                fval = s%eval(bas%expr,errmsg,x)
                if (len_trim(errmsg) > 0) then
                   errmsg = "Invalid discard expression: " // trim(errmsg)
                   return
                end if
                ok = (abs(fval) < vsmall)
             end if
             if (ok) then
                bas%nattr = bas%nattr + 1
                if (bas%nattr > size(bas%xattr,2)) call realloc(bas%xattr,3,2*bas%nattr)
                ibasin(ii) = bas%nattr
                bas%xattr(:,bas%nattr) = dv
             end if
          end if
       else
          isias = (ibasin(ihi(1)) == 0)
          do k = 1, nhi
             isias = isias .or. (ibasin(ihi(k)) /= ibasin(ihi(1)))
          end do
          if (.not.isias) then
             ! interior point
             ibasin(ii) = ibasin(ihi(1))
          else
             ! ias point, save the neighbor info for later
             ibasin(ii) = 0
             imax(ii) = imax(ihi(maxloc(chi(1:nhi),1)))
             do k = 1, nhi
                kk = ihi(k)
                nlo(kk) = nlo(kk) + 1
                inear(nlo(kk),kk) = ii
                fnear(nlo(kk),kk) = chi(k) / max(csum,vsmall)
             end do
          end if
       end if
       if (ibasin(ii) > 0) imax(ii) = ibasin(ii)
    end do

    ! clean up a little, we calculate the weights now
    deallocate(io,ihi,chi)

    ! Save the necessary information to reproduce the weights to an
    ! external file. Saving the weights directly gives files
    ! that are too large.
    bas%luw = fopen_scratch()
    write (bas%luw) bas%nattr, nn, nvec
    write (bas%luw) nlo
    write (bas%luw) ibasin
    write (bas%luw) iio
    write (bas%luw) inear
    write (bas%luw) fnear
    call flush(bas%luw)
    rewind(bas%luw)
    deallocate(inear,fnear,nlo,g,ibasin)

    ! clean up and output: the basin of each grid point (the weights
    ! are used for the integrals)
    allocate(bas%idg(n(1),n(2),n(3)))
    bas%idg = reshape(imax(iio),shape(bas%idg))
    deallocate(imax,iio)
    call realloc(bas%xattr,3,bas%nattr)

  contains
    function to3(k)
      integer :: to3(3), k
      to3(1) = modulo(k-1,n(1))+1
      to3(2) = modulo((k-1) / n(1),n(2)) + 1
      to3(3) = modulo((k-1) / (n(1)*n(2)),n(3)) + 1
    end function to3
    function to1(k)
      integer :: k(3), to1
      to1 = modulo(k(1)-1,n(1)) + n(1) * (modulo(k(2)-1,n(2)) + n(2) * (modulo(k(3)-1,n(3)))) + 1
    end function to1
  end subroutine yt_integrate

  !> Calculate the isosurface regions associated with a value higher
  !> than the contour value bas%isov. On output, return the number of
  !> regions (bas%nattr), the coordinate of the highest-function
  !> maximum inside (crystallographic coordinates, bas%xattr), and the
  !> integer id that gives the region for each grid point (bas%idg) If
  !> the arithmetic expression bas%expr is not empty, then discard the
  !> grid points where the expression is true. An invalid discard
  !> expression returns a non-empty errmsg. If the calculation is
  !> cancelled (abort_requested), return with incomplete results.
  module subroutine yt_isosurface(s,bas,errmsg)
    use global, only: abort_poll
    use types, only: basindat
    use crystalmod, only: crystal
    use tools_math, only: m_x2c_from_cellpar, matinv
    use tools_io, only: ferror, faterr
    use tools, only: qcksort
    use types, only: realloc
    use param, only: vsmall
    type(system), intent(inout) :: s
    type(basindat), intent(inout) :: bas
    character(len=:), allocatable, intent(out) :: errmsg

    real*8, allocatable :: g(:)
    integer :: nn, n(3)
    integer, allocatable :: io(:), iio(:), vec(:,:)
    integer :: i, ii, j, jj, k, ib(3), jb(3), nvec
    integer :: nhi, imin
    integer, allocatable :: ibasin(:), ihi(:)
    real*8 :: fval, x(3), dv(3)
    integer, allocatable :: imap(:), inew(:)

    ! poll for a cancel request every this many grid points
    integer, parameter :: npoll = 16384

    errmsg = ""
    if (.not.s%isinit) &
       call ferror("yt_isosurface","system not initialized",faterr)
    if (.not.allocated(s%c)) &
       call ferror("yt_isosurface","system does not have crystal",faterr)

    ! initialize
    allocate(bas%xattr(3,10),imap(10))
    bas%xattr = 0d0
    bas%nattr = 0
    imap = 0

    ! Copy the field onto a one-dimensional array
    do i = 1, 3
       n(i) = size(bas%f,i)
    end do
    nn = n(1)*n(2)*n(3)
    allocate(g(nn))
    g = reshape(bas%f,shape(g))

    ! sort g, from smaller to larger field value
    allocate(io(nn),iio(nn))
    do i = 1, nn
       io(i) = i
    end do
    call qcksort(g,io,1,nn)
    do i = 1, nn
       iio(io(i)) = i
    end do

    ! copy the voronoi-relevant vectors
    nvec = s%f(s%iref)%grid%nvec
    vec = s%f(s%iref)%grid%vec(:,1:nvec)

    ! run over grid points in order of decreasing density
    allocate(ibasin(nn),ihi(nvec))
    ibasin = 0
    ihi = 0
    do ii = nn, 1, -1
       i = io(ii)
       ib = to3(i)

       ! a cancelled calculation (the GUI)
       if (mod(ii,npoll) == 0) then
          if (abort_poll()) return
       end if

       ! skip the points lower than the contour value
       if (g(i) < bas%isov) cycle

       ! if the discard expression is present and true, cycle
       dv = real(ib-1,8) / n
       if (len_trim(bas%expr) > 0) then
          x = s%c%x2c(dv)
          fval = s%eval(bas%expr,errmsg,x)
          if (len_trim(errmsg) > 0) then
             errmsg = "Invalid discard expression: " // trim(errmsg)
             return
          end if
          if (abs(fval) > vsmall) cycle
       end if

       ! the regions of the neighbors with higher density (a discarded
       ! point is in no region)
       nhi = 0
       do k = 1, nvec
          jb = ib + vec(:,k)
          j = to1(jb)
          jj = iio(j)
          if (jj > ii) then
             if (ibasin(jj) == 0) cycle
             nhi = nhi + 1
             ihi(nhi) = iroot(ibasin(jj))
          end if
       end do

       ! classify the point
       if (nhi == 0) then
          ! this is a maximum
          bas%nattr = bas%nattr + 1
          if (bas%nattr > size(bas%xattr,2)) then
             call realloc(bas%xattr,3,2*bas%nattr)
             call realloc(imap,2*bas%nattr)
             imap(bas%nattr:) = 0
          end if
          ibasin(ii) = bas%nattr
          bas%xattr(:,bas%nattr) = dv
       else
          ! an interior point or, if the neighbors are in several
          ! regions, a contact between them: they are one region, that
          ! of the highest maximum (the lowest id)
          imin = minval(ihi(1:nhi))
          ibasin(ii) = imin
          do k = 1, nhi
             if (ihi(k) /= imin) imap(ihi(k)) = imin
          end do
       end if
    end do

    ! clean up
    deallocate(io,ihi,g)

    ! number the regions that are left from one, in the order of their
    ! maxima, and give every point the number of its region
    allocate(inew(bas%nattr))
    nn = 0
    do i = 1, bas%nattr
       if (imap(i) == 0) then
          nn = nn + 1
          inew(i) = nn
          bas%xattr(:,nn) = bas%xattr(:,i)
       else
          inew(i) = inew(iroot(i))
       end if
    end do
    do i = 1, size(ibasin,1)
       if (ibasin(i) > 0) ibasin(i) = inew(ibasin(i))
    end do
    bas%nattr = nn
    deallocate(imap,inew)

    ! clean up and output
    allocate(bas%idg(n(1),n(2),n(3)))
    bas%idg = reshape(ibasin(iio),shape(bas%idg))
    deallocate(ibasin,iio)
    call realloc(bas%xattr,3,bas%nattr)

  contains
    !> The region that region k is part of after the contacts found so
    !> far (k itself if it was not merged with another).
    function iroot(k)
      integer, intent(in) :: k
      integer :: iroot

      iroot = k
      do while (imap(iroot) /= 0)
         iroot = imap(iroot)
      end do

    end function iroot
    function to3(k)
      integer :: to3(3), k
      to3(1) = modulo(k-1,n(1))+1
      to3(2) = modulo((k-1) / n(1),n(2)) + 1
      to3(3) = modulo((k-1) / (n(1)*n(2)),n(3)) + 1
    end function to3
    function to1(k)
      integer :: k(3), to1
      to1 = modulo(k(1)-1,n(1)) + n(1) * (modulo(k(2)-1,n(2)) + n(2) * (modulo(k(3)-1,n(3)))) + 1
    end function to1

  end subroutine yt_isosurface

  !> Read or use the neighbor and fractions and generate the YT
  !> weights for the given input basin. The input for the weight has
  !> to come from a file (logical unit luw), or from the data passed
  !> in the din argument. On output, this routine gives the read
  !> data (dout) and the weights for basin idb. All arguments are
  !> optional. One of luw and din has to be given (but not both).
  !> One of dout and (w,idb) is allowed (but not both).
  module subroutine yt_weights(luw,din,idb,w,dout)
    use tools_io, only: ferror, faterr

    integer, intent(in), optional :: luw !< Logical unit for the YT checkpoint
    type(ytdata), intent(in), optional :: din !< Data for generating weights (input)
    integer, intent(in), optional :: idb !< Basin to calculate the weights for
    type(ytdata), intent(inout), optional :: dout !< Data for generating weights (output)
    real*8, intent(inout), optional :: w(:,:,:) !< Output weights for this basin

    integer :: nbasin, nn, nvec
    integer, allocatable :: nlo(:), ibasin(:), iio(:), inear(:,:)
    real*8, allocatable :: fnear(:,:), waux(:)
    logical :: opened, exist
    integer :: i, j, k

    if (present(luw) .and. present(din)) &
       call ferror('yt_weights','luw and din both present in yt_weights',faterr)
    if (.not.present(luw) .and. .not.present(din)) &
       call ferror('yt_weights','luw and din both absent in yt_weights',faterr)
    if (present(dout) .and. present(w)) &
       call ferror('yt_weights','dout and w/idb both present in yt_weights',faterr)
    if (.not.present(dout) .and. .not.present(w)) &
       call ferror('yt_weights','dout and w/idb both absent in yt_weights',faterr)

    ! read the yt checkpoint file header
    if (present(luw)) then
       inquire(luw,opened=opened,exist=exist)
       if (.not.opened.or..not.exist) &
          call ferror('yt_weights','YT checkpoint is not open',faterr)
       rewind(luw)
       read (luw) nbasin, nn, nvec

       ! allocate and rest of the yt checkpoint
       allocate(ibasin(nn),nlo(nn),inear(nvec,nn),fnear(nvec,nn),iio(nn))
       read (luw) nlo
       read (luw) ibasin
       read (luw) iio
       read (luw) inear
       read (luw) fnear
    else
       nbasin = din%nbasin
       nn = din%nn
       nvec = din%nvec
    end if

    ! write dout
    if (present(dout)) then
       if (present(luw)) then
          dout%nbasin = nbasin
          dout%nn = nn
          dout%nvec = nvec
          if (allocated(dout%nlo)) deallocate(dout%nlo)
          call move_alloc(nlo,dout%nlo)
          if (allocated(dout%ibasin)) deallocate(dout%ibasin)
          call move_alloc(ibasin,dout%ibasin)
          if (allocated(dout%iio)) deallocate(dout%iio)
          call move_alloc(iio,dout%iio)
          if (allocated(dout%inear)) deallocate(dout%inear)
          call move_alloc(inear,dout%inear)
          if (allocated(dout%fnear)) deallocate(dout%fnear)
          call move_alloc(fnear,dout%fnear)
       else
          dout = din
       end if
       return
    end if

    ! Calculate the weight for this attractor
    if (.not.present(w).or..not.present(idb)) &
       call ferror('yt_weights','one of w/idb is missing',faterr)
    if (idb < 0 .or. idb > nn) &
       call ferror('yt_weights','unknown basin',faterr)

    ! prepare the output grid
    allocate(waux(nn))

    ! recompute w for the ias points
    if (present(luw)) then
       where (ibasin == idb)
          waux = 1d0
       elsewhere
          waux = 0d0
       end where

       do j = nn, 1, -1
          if (abs(waux(j)) > 0d0) then
             do k = 1, nlo(j)
                waux(inear(k,j)) = waux(inear(k,j)) + fnear(k,j) * waux(j)
             end do
          end if
       end do

       nn = 0
       do k = lbound(w,3), ubound(w,3)
          do j = lbound(w,2), ubound(w,2)
             do i = lbound(w,1), ubound(w,1)
                nn = nn + 1
                w(i,j,k) = waux(iio(nn))
             end do
          end do
       end do
       deallocate(nlo,ibasin,iio,inear,fnear)
    else
       where (din%ibasin == idb)
          waux = 1d0
       elsewhere
          waux = 0d0
       end where

       do j = nn, 1, -1
          if (abs(waux(j)) > 0d0) then
             do k = 1, din%nlo(j)
                waux(din%inear(k,j)) = waux(din%inear(k,j)) + din%fnear(k,j) * waux(j)
             end do
          end if
       end do

       nn = 0
       do k = lbound(w,3), ubound(w,3)
          do j = lbound(w,2), ubound(w,2)
             do i = lbound(w,1), ubound(w,1)
                nn = nn + 1
                w(i,j,k) = waux(din%iio(nn))
             end do
          end do
       end do
    end if

    ! clean up
    deallocate(waux)

  end subroutine yt_weights

  !> Sum the values of the grid field f over every YT basin, with the
  !> weights of the basin: psum(i) = sum_X w_i(X) * f(X), where w_i
  !> is what yt_weights gives for basin i and dat is the data for
  !> the weights. If f is not given, psum(i) is the sum of the
  !> weights of basin i. The value at a point shared between basins
  !> is passed up to its neighbors of higher density, in the fractions
  !> that bring the weights down in yt_weights, so one pass over the
  !> grid does all the basins.
  module subroutine yt_sum_field(dat,psum,f)
    type(ytdata), intent(in) :: dat
    real*8, intent(out) :: psum(:)
    real*8, intent(in), optional :: f(:,:,:)

    real*8, allocatable :: fs(:)
    integer :: i, j, k, l

    ! the field in order of increasing density
    allocate(fs(dat%nn))
    if (present(f)) then
       l = 0
       do k = lbound(f,3), ubound(f,3)
          do j = lbound(f,2), ubound(f,2)
             do i = lbound(f,1), ubound(f,1)
                l = l + 1
                fs(dat%iio(l)) = f(i,j,k)
             end do
          end do
       end do
    else
       fs = 1d0
    end if

    ! pass the values of the shared points up (a point is done before
    ! any of its neighbors of higher density) and add those of the
    ! points in the interior of each basin
    psum = 0d0
    do j = 1, dat%nn
       do k = 1, dat%nlo(j)
          fs(j) = fs(j) + dat%fnear(k,j) * fs(dat%inear(k,j))
       end do
       i = dat%ibasin(j)
       if (i >= 1 .and. i <= size(psum,1)) psum(i) = psum(i) + fs(j)
    end do
    deallocate(fs)

  end subroutine yt_sum_field

  !> Remap the attractors from a yt calculation for DIs.
  module subroutine yt_remap(s,bas,dat,nattn,ilvec,iatt)
    use types, only: basindat, realloc
    type(system), intent(in) :: s
    type(basindat), intent(in) :: bas
    type(ytdata), intent(in) :: dat
    integer, intent(out) :: nattn
    integer, allocatable, intent(inout) :: iatt(:), ilvec(:,:)

    integer :: i, j, m1, m2, m3, p(3)
    real*8 :: x(3), xs(3), d2
    logical :: found
    real*8, allocatable :: w(:,:,:)

    if (allocated(iatt)) deallocate(iatt)
    allocate(iatt(bas%nattr))
    nattn = bas%nattr
    do i = 1, bas%nattr
       iatt(i) = i
    enddo
    if (allocated(ilvec)) deallocate(ilvec)
    allocate(ilvec(3,bas%nattr))
    ilvec = 0

    allocate(w(bas%n(1),bas%n(2),bas%n(3)))
    do i = 1, bas%nattr
       call yt_weights(din=dat,idb=i,w=w)
       do m3 = 1, bas%n(3)
          do m2 = 1, bas%n(2)
             do m1 = 1, bas%n(1)
                if (abs(w(m1,m2,m3)) < 1d-15) cycle
                p = (/m1,m2,m3/)
                x = real(p-1,8) / bas%n - bas%xattr(:,i)
                xs = x
                call s%c%shortest(xs,d2)
                p = nint(x - s%c%c2x(xs))
                if (any(p /= 0)) then
                   found = .false.
                   do j = bas%nattr+1, nattn
                      if (iatt(j) == i .and. all(p == ilvec(:,j))) then
                         found = .true.
                         exit
                      end if
                   end do
                   if (.not.found) then
                      nattn = nattn + 1
                      if (nattn > size(ilvec,2)) then
                         call realloc(ilvec,3,2*nattn)
                         call realloc(iatt,2*nattn)
                      end if
                      ilvec(:,nattn) = p
                      iatt(nattn) = i
                   end if
                end if
             end do
          end do
       end do
    end do
    deallocate(w)
    call realloc(ilvec,3,nattn)
    call realloc(iatt,nattn)

  endsubroutine yt_remap

  !> Deallocate a ytdata object
  module subroutine ytdata_clean(dat)
    type(ytdata), intent(inout) :: dat

    if (allocated(dat%nlo)) deallocate(dat%nlo)
    if (allocated(dat%ibasin)) deallocate(dat%ibasin)
    if (allocated(dat%iio)) deallocate(dat%iio)
    if (allocated(dat%inear)) deallocate(dat%inear)
    if (allocated(dat%fnear)) deallocate(dat%fnear)

  end subroutine ytdata_clean

end submodule proc
