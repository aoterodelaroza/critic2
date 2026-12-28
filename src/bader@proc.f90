! This module contains Bader integration-on-a-grid as proposed by
! Henkelman and collaborators. The code in this module has been
! adapted from the 'bader' program (version 0.28a, 07/12/12), that
! can be located at the Henkelman's group webpage:
!    http://theory.cm.utexas.edu/
!    http://theory.cm.utexas.edu/vasp/bader/
! The authors of bader are Wenjie Tang, Andri Arnaldsson, Samuel T.
! Chill, and Graeme Henkelman.
! Also, see:
!   Comput. Mater. Sci. 36, 254-360 (2006).
!   J. Comput. Chem. 28, 899-908 (2007).
!   J. Phys.: Condens. Matter 21, 084204 (2009)

! Copyright 2009
! Wenjie Tang, Andri Arnaldsson, Samuel T. Chill, and Graeme Henkelman
!
! Bader is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.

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
submodule (bader) proc
  implicit none

  !xx! private procedure
  ! subroutine refine_edge(f,irefine_edge,ref_itrs)
  ! subroutine max_neargrid(f,p)
  ! subroutine step_neargrid(f,p)
  ! subroutine step_ongrid(f,p)
  ! function rho_grad_dir(f,p) result(res)
  ! function is_max(f,p)
  ! subroutine pbc(p)
  ! function rho_val(ff,p1,p2,p3)
  ! function volnum_val(p1,p2,p3)
  ! subroutine assign_surrounding_pts(p)
  ! subroutine known_volnum_ongrid(p)
  ! function is_vol_edge(p)
  ! subroutine reassign_volnum_ongrid2(p)
  ! subroutine bader_clean()
  ! subroutine bin_init(c,ratom)
  ! subroutine bin_add(x,l)
  ! function bin_find(c,xattr,x,ratom,discard,isdisc) result(l)
  ! function bin_index(x) result(ib)

  ! private to the module, initialized at the beginning of bader_integrate
  integer, allocatable :: volnum(:,:,:) !< Bader volume identifier
  integer, allocatable :: known(:,:,:) !< Is the point known?
  integer, allocatable :: path(:,:) !< A path through the grid
  integer :: pnum !< number of points in the path
  integer :: nbasin !< number of bader maxima
  real*8, dimension(-1:1,-1:1,-1:1) :: lat_dist !< distance between neighbor grid points
  real*8, dimension(-1:1,-1:1,-1:1) :: lat_i_dist !< inverse of that
  real*8 :: lat2car(3,3) !< from integer to cartesian
  real*8 :: car2lat(3,3) !< from cartesian to integer
  integer :: n(3) !< grid dimensions
  ! The grid index (1:n) of the indices -1:n+2 under periodic boundary
  ! conditions, in each direction: the neighbors of a grid point and
  ! the points a step away from it are at most two indices away.
  integer, allocatable :: iw1(:), iw2(:), iw3(:)
  ! The attractors in bins of the unit cell, to find the attractors
  ! near a point without going over all of them.
  integer :: nbin(3) !< number of bins in each crystallographic direction
  integer, allocatable :: binhead(:,:,:) !< last attractor added to each bin (0 = none)
  integer, allocatable :: binnext(:) !< the attractor before this one in its bin (0 = none)

contains

  !> Do a grid integration using the BADER method. s is the system and
  !> iref is the id of the reference field, whose values on the grid
  !> are in bas%f. Return the number of basins (bas%nattr), their
  !> crystallographic coordinates (bas%xattr) and the basin of each
  !> grid point (bas%idg; zero for the points in the basin of a
  !> discarded attractor). If the arithmetic expression bas%expr is
  !> not empty, then apply that expression to the new attractors, and
  !> discard those where it is non-zero: the basins are calculated
  !> with all the attractors, and the discarded ones are removed at
  !> the end, so the other basins do not change. A maximum close to
  !> a discarded attractor is not the same attractor unless it is
  !> discarded as well. If bas%atexist is true, then the code
  !> is aware of the presence of atoms, which are added as attractors
  !> at the beginning of the run, followed by the known non-nuclear
  !> maxima (the other critical points with the type of the nuclei).
  !> Two attractors are considered equal if they are within a
  !> distance of bas%ratom (bohr). The maxima given to an
  !> atom from farther than bas%rfar are noted in bas%far
  !> (basindat_note_far). An invalid discard expression returns a
  !> non-empty errmsg.
  module subroutine bader_integrate(s,bas,iref,errmsg)
    use systemmod, only: system
    use global, only: abort_poll, progress_start, progress_set
    use tools_io, only: faterr, ferror
    use tools_math, only: matinv
    use arithmetic, only: eval
    use param, only: vsmall, icrd_crys
    use types, only: realloc, basindat, basindat_note_far
    type(system), intent(inout) :: s
    type(basindat), intent(inout) :: bas
    integer, intent(in) :: iref
    character(len=:), allocatable, intent(out) :: errmsg

    integer :: i, j, k, l, path_volnum, p(3)
    integer :: ptemp(3), ref_itrs, irefine_edge, nid
    real*8 :: dlat(3), dcar(3), dv(3), x(3), fval, dist
    logical :: isassigned, isdisc
    logical, allocatable :: discard(:)
    integer, allocatable :: inew(:)

    errmsg = ""
    if (.not.s%isinit) &
       call ferror("bader_integrate","system not initialized",faterr)
    if (.not.allocated(s%c)) &
       call ferror("bader_integrate","system does not have crystal",faterr)

    ! deallocate the arguments and private globals
    if (allocated(bas%idg)) deallocate(bas%idg)
    call bader_clean()

    ! Pre-allocate atoms and nnm as maxima: the atoms, which are the
    ! first in the list (attractor i is atom i), and the other
    ! critical points with the type of the nuclei.
    allocate(bas%xattr(3,s%f(iref)%ncpcel),discard(s%f(iref)%ncpcel))
    bas%xattr = 0d0
    discard = .false.
    nbasin = 0
    if (bas%atexist) then
       do i = 1, s%f(iref)%ncpcel
          if (i > s%c%ncel .and. s%f(iref)%cpcel(i)%typ /= s%f(iref)%typnuc) cycle
          nbasin = nbasin + 1
          bas%xattr(:,nbasin) = s%f(iref)%cpcel(i)%x
       end do
    end if

    ! metrics
    do i = 1, 3
       n(i) = size(bas%f,i)
       lat2car(:,i) = s%c%m_x2c(:,i) / n(i)
    end do
    car2lat = lat2car
    call matinv(car2lat,3)

    ! distance between neighboring points
    lat_i_dist = 0d0
    do i= -1, 1
       dlat(1)=real(i,8)
       do j= -1, 1
          dlat(2)=real(j,8)
          do k= -1, 1
             dlat(3)=real(k,8)
             dcar = matmul(lat2car,dlat)
             lat_dist(i,j,k) = sqrt(sum(dcar*dcar))
             if ((i == 0).and.(j == 0).and.(k == 0)) cycle
             lat_i_dist(i,j,k) = 1d0 / lat_dist(i,j,k)
          end do
       end do
    end do

    ! the attractors known at this point, in bins
    if (bas%ratom > vsmall) then
       call bin_init(s%c,bas%ratom)
       do i = 1, nbasin
          call bin_add(bas%xattr(:,i),i)
       end do
    end if

    ! periodic boundary conditions for the grid indices
    allocate(iw1(-1:n(1)+2),iw2(-1:n(2)+2),iw3(-1:n(3)+2))
    do i = -1, n(1)+2
       iw1(i) = modulo(i-1,n(1)) + 1
    end do
    do i = -1, n(2)+2
       iw2(i) = modulo(i-1,n(2)) + 1
    end do
    do i = -1, n(3)+2
       iw3(i) = modulo(i-1,n(3)) + 1
    end do

    allocate(volnum(n(1),n(2),n(3)),known(n(1),n(2),n(3)),path(3,10))
    volnum = 0
    known = 0

    call progress_start(n(1)*n(2),"lines")
    do i = 1, n(1)
       do j = 1, n(2)
          ! a cancelled calculation (the GUI): the caller stops
          if (abort_poll()) then
             call bader_clean()
             bas%nattr = 0
             return
          end if
          call progress_set((i-1)*n(2) + j-1)
          do k = 1, n(3)
             p = (/i, j, k/)
             if (volnum(i,j,k) == 0) then
                call max_neargrid(bas%f,p)
                path_volnum = volnum(p(1),p(2),p(3))

                ! maximum
                if (path_volnum == 0) then
                   dv = real(p-1,8) / n

                   ! check if it is an atom (use ratom)
                   isassigned = .false.
                   if (bas%atexist) then
                      nid = s%c%identify_atom(dv,icrd_crys,dist=dist,distmax=bas%ratom)
                      if (nid > 0) then
                         path_volnum = nid
                         isassigned = .true.
                         if (dist > bas%rfar) &
                            call basindat_note_far(bas,dv,bas%f(p(1),p(2),p(3)),dist,nid)
                      end if
                   end if
                   ! check if it is a known nnm
                   if (.not.isassigned) then
                      l = bin_find(s%c,bas%xattr,dv,bas%ratom,discard,.false.)
                      if (l > 0) then
                         path_volnum = l
                         isassigned = .true.
                      end if
                   end if
                   ! well, it must be a new attractor then; a discarded
                   ! attractor has a basin like the others until the end
                   if (.not.isassigned) then
                      isdisc = .false.
                      if (len_trim(bas%expr) > 0) then
                         x = s%c%x2c(dv)
                         fval = s%eval(bas%expr,errmsg,x)
                         if (len_trim(errmsg) > 0) then
                            errmsg = "Invalid discard expression: " // trim(errmsg)
                            call bader_clean()
                            bas%nattr = 0
                            return
                         end if
                         isdisc = .not.(abs(fval) < 1d-30)
                      end if
                      ! the discarded maxima close to each other are one
                      ! attractor, like the ones that are kept
                      l = 0
                      if (isdisc) l = bin_find(s%c,bas%xattr,dv,bas%ratom,discard,.true.)
                      if (l > 0) then
                         path_volnum = l
                      else
                         nbasin = nbasin + 1
                         if (nbasin > size(bas%xattr,2)) then
                            call realloc(bas%xattr,3,2*nbasin)
                            call realloc(discard,2*nbasin)
                         end if
                         path_volnum = nbasin
                         bas%xattr(:,nbasin) = dv
                         discard(nbasin) = isdisc
                         call bin_add(dv,nbasin)
                      end if
                   end if
                end if

                ! assign all points along the trajectory
                do l = 1, pnum
                   ptemp = path(:,l)
                   if (volnum(ptemp(1),ptemp(2),ptemp(3)) /= -1) then
                      volnum(ptemp(1),ptemp(2),ptemp(3)) = path_volnum
                   end if
                   if (known(ptemp(1),ptemp(2),ptemp(3)) /= 2) then
                      known(ptemp(1),ptemp(2),ptemp(3)) = 0
                   end if
                   call assign_surrounding_pts(ptemp)
                end do
             end if
          end do
       end do
    end do

    ! refine
    ref_itrs = 1
    irefine_edge = -1
    do while (.true.)
       call refine_edge(bas%f,irefine_edge,ref_itrs)
       ! a cancelled calculation (the GUI): the caller stops
       if (abort_poll()) then
          call bader_clean()
          bas%nattr = 0
          return
       end if
       if (irefine_edge == 0) exit
       ref_itrs = ref_itrs + 1
    end do

    ! remove the discarded attractors: their points are in no basin
    if (any(discard(1:nbasin))) then
       allocate(inew(0:nbasin))
       inew = 0
       l = 0
       do i = 1, nbasin
          if (discard(i)) cycle
          l = l + 1
          inew(i) = l
          bas%xattr(:,l) = bas%xattr(:,i)
       end do
       nbasin = l
       do k = 1, n(3)
          do j = 1, n(2)
             do i = 1, n(1)
                volnum(i,j,k) = inew(volnum(i,j,k))
             end do
          end do
       end do
       deallocate(inew)
    end if

    ! wrap up
    call realloc(bas%xattr,3,nbasin)
    call move_alloc(volnum,bas%idg)
    bas%nattr = nbasin
    call bader_clean()

  end subroutine bader_integrate

  !> Remap the attractors from a bader calculation for DIs.
  module subroutine bader_remap(s,bas,nattn,idg1,ilvec,iatt)
    use types, only: realloc, basindat
    type(system), intent(in) :: s
    type(basindat), intent(in) :: bas
    integer, intent(out) :: nattn
    integer, allocatable, intent(inout) :: iatt(:), ilvec(:,:), idg1(:,:,:)

    integer :: i, m1, m2, m3, p(3)
    real*8 :: x(3), xs(3), d2
    logical :: found

    if (allocated(iatt)) deallocate(iatt)
    allocate(iatt(bas%nattr))
    nattn = bas%nattr
    do i = 1, bas%nattr
       iatt(i) = i
    enddo
    if (allocated(ilvec)) deallocate(ilvec)
    allocate(ilvec(3,bas%nattr))
    ilvec = 0

    if (allocated(idg1)) deallocate(idg1)
    allocate(idg1(bas%n(1),bas%n(2),bas%n(3)))
    do m3 = 1, bas%n(3)
       do m2 = 1, bas%n(2)
          do m1 = 1, bas%n(1)
             idg1(m1,m2,m3) = bas%idg(m1,m2,m3)

             p = (/m1,m2,m3/)
             x = real(p-1,8) / bas%n - bas%xattr(:,bas%idg(m1,m2,m3))
             xs = x
             call s%c%shortest(xs,d2)
             p = nint(x - s%c%c2x(xs))
             if (any(p /= 0)) then
                found = .false.
                do i = bas%nattr+1, nattn
                   if (iatt(i) == bas%idg(m1,m2,m3) .and. all(p == ilvec(:,i))) then
                      found = .true.
                      idg1(m1,m2,m3) = i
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
                   idg1(m1,m2,m3) = nattn
                   iatt(nattn) = bas%idg(m1,m2,m3)
                end if
             end if
          end do
       end do
    end do
    call realloc(ilvec,3,nattn)
    call realloc(iatt,nattn)

  endsubroutine bader_remap

  !xx! private procedure

  !> One pass of the refinement of the points on the edges of the
  !> Bader volumes, number ref_itrs. Returns irefine_edge = 0 if no
  !> point changed volume. Returns early if the calculation is
  !> cancelled (abort_poll).
  subroutine refine_edge(f,irefine_edge,ref_itrs)
    use global, only: abort_poll, progress_start, progress_set
    use tools_io, only: string
    real*8, intent(in), contiguous :: f(:,:,:)
    integer, intent(inout) :: irefine_edge
    integer, intent(inout) :: ref_itrs

    integer :: p(3), pt(3)
    integer :: n1, n2, n3, path_volnum, bvolnum, i
    integer :: num_edge, num_reassign, num_check
    integer :: d1, d2, d3, nprog

    ! the progress of this pass: the search for the edge points in
    ! the first pass, then the new paths from the marked points
    nprog = 0
    if (ref_itrs == 1) nprog = n(1)
    call progress_start(nprog+n(1),"planes (refinement pass " // string(ref_itrs) // ")")

    if(ref_itrs == 1) then
       num_edge = 0
       do n1 = 1, n(1)
          if (abort_poll()) return
          call progress_set(n1-1)
          do n2 = 1, n(2)
             do n3 = 1, n(3)
                p = (/n1,n2,n3/)
                ! change for calculating the vacuum volume
                if (volnum(n1,n2,n3) == nbasin + 1) cycle
                if (is_vol_edge(p) .and. (.not.is_max(f,p))) then
                   num_edge = num_edge + 1
                   volnum(p(1),p(2),p(3)) = -volnum(p(1),p(2),p(3))
                   known(p(1),p(2),p(3)) = 0
                   call reassign_volnum_ongrid2(p)
                end if
             end do
          end do
       end do
    else
       num_check=0
       do n1 = 1, n(1)
          do n2 = 1, n(2)
             do n3 = 1, n(3)
                p = (/n1,n2,n3/)
                ! change for calculating the vacuum volume
                if (volnum(n1,n2,n3) == nbasin+1) cycle

                if(volnum(n1,n2,n3) < 0 .and. known(n1,n2,n3) /=-1) then
                   do d1 = -1,1
                      do d2 = -1,1
                         do d3 = -1,1
                            pt = p + (/d1,d2,d3/)
                            call pbc(pt)
                            ! change for calculating the vacuum volume
                            if (volnum(pt(1),pt(2),pt(3)) == nbasin+1) cycle
                            if(.not.is_max(f,pt)) then
                               if(volnum(pt(1),pt(2),pt(3)) > 0) then
                                  volnum(pt(1),pt(2),pt(3)) = -volnum(pt(1),pt(2),pt(3))
                                  known(pt(1),pt(2),pt(3)) = -1
                                  num_check=num_check+1
                               else if(volnum(pt(1),pt(2),pt(3))<0 .and. known(pt(1),pt(2),pt(3)) == 0) then
                                  known(pt(1),pt(2),pt(3)) = -2
                                  num_check = num_check + 1
                               end if
                            end if
                         end do
                      end do
                   end do
                   num_check = num_check - 1
                   if (known(pt(1),pt(2),pt(3)) /= -2) then
                      volnum(p(1),p(2),p(3)) = abs(volnum(p(1),p(2),p(3)))
                   end if
                   ! end of mark
                end if
             end do
          end do
       end do

       ! make the surrounding points unknown
       do n1 = 1, n(1)
          do n2 = 1, n(2)
             do n3 = 1, n(3)
                p = (/n1,n2,n3/)
                bvolnum = volnum(n1,n2,n3)

                if (bvolnum < 0) then
                   do d1 = -1,1
                      do d2 = -1,1
                         do d3 = -1,1
                            pt = p + (/d1,d2,d3/)
                            call pbc(pt)
                            if(known(pt(1),pt(2),pt(3)) == 2) known(pt(1),pt(2),pt(3)) = 0
                         end do
                      end do
                   end do
                end if
             end do
          end do
       end do
    end if

    num_reassign = 0
    do n1 = 1, n(1)
       if (abort_poll()) return
       call progress_set(nprog+n1-1)
       do n2 = 1, n(2)
          do n3 = 1, n(3)
             p = (/n1,n2,n3/)
             bvolnum = volnum(n1,n2,n3)
             if (bvolnum < 0) then
                call max_neargrid(f,p)
                ! The path ends at a maximum or at a known point, and
                ! neither is marked. If it stopped at a marked point
                ! anyway (a tie in the step), use the volume that
                ! point had.
                path_volnum = abs(volnum(p(1),p(2),p(3)))
                volnum(n1,n2,n3) = path_volnum
                if (abs(bvolnum) /= path_volnum) then
                   num_reassign = num_reassign + 1
                   volnum(n1,n2,n3) = -path_volnum
                end if
                do i = 1,pnum
                   pt = path(:,i)
                   if (known(pt(1),pt(2),pt(3)) /= 2) then
                      known(pt(1),pt(2),pt(3)) = 0
                   end if
                end do
             end if
          end do
       end do
    end do

    ! flag to indicate that we are done refining
    if (num_reassign==0) irefine_edge = 0

  end subroutine refine_edge

  ! max_neargrid
  ! From the point p do a maximization on the charge density grid and
  ! assign the maximum found to the volnum array.
  subroutine max_neargrid(f,p)
    use types, only: realloc
    real*8, intent(in), contiguous :: f(:,:,:)
    integer, dimension(3), intent(inout) :: p

    pnum = 1
    path(:,pnum) = p

    do while (.true.)
       call step_neargrid(f,p)

       ! if we didn't move, we're at a maximum
       if (all(p == path(:,pnum))) exit

       ! otherwise, add point to path
       pnum = pnum + 1
       if (pnum > size(path,2)) call realloc(path,3,2*pnum)
       path(:,pnum) = p

       ! quit at a known point
       if (known(p(1),p(2),p(3)) == 2) exit
    end do

  end subroutine max_neargrid

  ! step_neargrid
  ! Do a single iteration of a maximization on the charge density
  ! grid from the point (px,py,pz).
  subroutine step_neargrid(f,p)
    real*8, intent(in), contiguous :: f(:,:,:)
    integer, intent(inout) :: p(3)

    real*8, save :: dr(3)
    real*8 :: gradrl(3), coeff
    integer :: pm(3)

    if (pnum == 1) then
      dr = 0d0
    end if
    gradrl = rho_grad_dir(f,p)

    if (maxval(abs(gradrl)) < 1d-30) then
       dr = 0d0
       if (is_max(f,p)) then
          return
       else
          pm = p
          call step_ongrid(f,pm)
       end if
    else
       coeff = 1d0/maxval(abs(gradrl))
       gradrl = coeff*gradrl
       pm = p + nint(gradrl)
       dr = dr + gradrl - nint(gradrl)
       pm = pm + nint(dr)
       dr = dr - nint(dr)
    end if
    known(p(1),p(2),p(3)) = 1

    ! pm is at most two points away from p, unless the field is not
    ! finite at p
    if (any(pm < -1 .or. pm > n+2)) pm = p
    call pbc(pm)
    if (known(pm(1),pm(2),pm(3)) == 1) then
       pm=p
       call step_ongrid(f,pm)
       dr = 0d0
    end if
    p = pm

  end subroutine step_neargrid

  ! step_ongrid
  ! Do a single iteration of a maximization on the charge density
  ! grid from the point (px,py,pz).  Return a logical indicating
  ! if the current  point is a charge density maximum.
  subroutine step_ongrid(f,p)
    real*8, intent(in), contiguous :: f(:,:,:)
    integer, intent(inout) :: p(3)

    integer :: pm(3), pt(3)
    real*8 :: rho_max, rho_tmp, rho_ctr
    integer :: d1, d2, d3

    pm = p
    rho_ctr = rho_val(f,p(1),p(2),p(3))
    rho_max = rho_ctr
    do d1 = -1, 1
       do d2 = -1, 1
          do d3 = -1, 1
             pt = p+(/d1,d2,d3/)
             rho_tmp = rho_val(f,pt(1),pt(2),pt(3))
             rho_tmp = rho_ctr+(rho_tmp-rho_ctr)*lat_i_dist(d1,d2,d3)
             if (rho_tmp > rho_max) then
                rho_max = rho_tmp
                pm = pt
             end if
          end do
       end do
    end do
    call pbc(pm)
    p = pm

  end subroutine step_ongrid

  !rho_grad_dir
  ! Return the direction of the gradient in lattice vectors
  ! at the grid position p
  function rho_grad_dir(f,p) result(res)
    real*8, intent(in), contiguous :: f(:,:,:)
    integer, intent(in) :: p(3)
    real*8 :: res(3)

    integer :: p1, p2, p3
    real*8 :: rho000, rho001, rho010, rho100, rho00_1, rho_100, rho0_10
    real*8 :: rho_grad_lat(3), rho_grad_car(3)

    p1 = p(1)
    p2 = p(2)
    p3 = p(3)

    rho000 = rho_val(f,p1,p2,p3)
    rho001 = rho_val(f,p1,p2,p3+1)
    rho010 = rho_val(f,p1,p2+1,p3)
    rho100 = rho_val(f,p1+1,p2,p3)
    rho00_1 = rho_val(f,p1,p2,p3-1)
    rho_100 = rho_val(f,p1-1,p2,p3)
    rho0_10 = rho_val(f,p1,p2-1,p3)

    rho_grad_lat(1) = (rho100-rho_100)/2d0
    rho_grad_lat(2) = (rho010-rho0_10)/2d0
    rho_grad_lat(3) = (rho001-rho00_1)/2d0

    if (rho100 < rho000.and.rho_100 < rho000) rho_grad_lat(1) = 0d0
    if (rho010 < rho000.and.rho0_10 < rho000) rho_grad_lat(2) = 0d0
    if (rho001 < rho000.and.rho00_1 < rho000) rho_grad_lat(3) = 0d0

    ! convert to cartesian coordinates
    rho_grad_car = matmul(rho_grad_lat,car2lat)

    ! express this vector in direct coordinates
    res = matmul(car2lat,rho_grad_car)

  end function rho_grad_dir

  ! is_max
  ! return .true. if the grid point is a maximum of charge density
  function is_max(f,p)
    real*8, intent(in), contiguous :: f(:,:,:)
    integer, intent(in) :: p(3)
    logical :: is_max

    real*8 :: rho
    integer :: d1, d2, d3, p1, p2, p3

    is_max=.true.
    p1 = p(1)
    p2 = p(2)
    p3 = p(3)
    rho=rho_val(f,p1,p2,p3)
    do d1=-1,1
      p1=p(1)+d1
      do d2=-1,1
        p2=p(2)+d2
        do d3=-1,1
          p3=p(3)+d3
          if(rho_val(f,p1,p2,p3) > rho) then
            is_max = .false.
          end if
        end do
      end do
    end do

  end function is_max

  ! pbc
  ! Wrap the point p, at most two points away from the grid, to the
  ! periodic boundary conditions [1,n].
  subroutine pbc(p)
    integer, intent(inout) :: p(3)

    p(1) = iw1(p(1))
    p(2) = iw2(p(2))
    p(3) = iw3(p(3))

  end subroutine pbc

  ! rho_val
  ! The value of the field at the grid point (p1,p2,p3), at most
  ! two points away from the grid.
  function rho_val(ff,p1,p2,p3)
    real*8, intent(in), contiguous :: ff(:,:,:)
    integer, intent(in) :: p1, p2, p3
    real*8 :: rho_val

    rho_val = ff(iw1(p1),iw2(p2),iw3(p3))

  end function rho_val

  ! volnum_val
  ! The Bader volume of the grid point (p1,p2,p3), at most two
  ! points away from the grid.
  function volnum_val(p1,p2,p3)
    integer, intent(in) :: p1, p2, p3
    integer :: volnum_val

    volnum_val = volnum(iw1(p1),iw2(p2),iw3(p3))

  end function volnum_val

  ! assign_surrounding_pts
  ! check the surrounding points of p to see if their volnum
  ! is known
  subroutine assign_surrounding_pts(p)
    integer, intent(in) :: p(3)
    integer :: pt(3)

    pt = p + (/1,0,0/)
    call pbc(pt)
    if (known(pt(1),pt(2),pt(3)) /= 2) then
       call known_volnum_ongrid(pt)
    end if
    pt = p + (/-1,0,0/)
    call pbc(pt)
    if(known(pt(1),pt(2),pt(3)) /= 2) then
       call known_volnum_ongrid(pt)
    end if
    pt = p + (/0,1,0/)
    call pbc(pt)
    if(known(pt(1),pt(2),pt(3)) /= 2) then
       call known_volnum_ongrid(pt)
    end if
    pt = p + (/0,-1,0/)
    call pbc(pt)
    if(known(pt(1),pt(2),pt(3)) /= 2) then
       call known_volnum_ongrid(pt)
    end if
    pt = p + (/0,0,1/)
    call pbc(pt)
    if(known(pt(1),pt(2),pt(3)) /= 2) then
       call known_volnum_ongrid(pt)
    end if
    pt = p + (/0,0,-1/)
    call pbc(pt)
    if(known(pt(1),pt(2),pt(3)) /= 2) then
       call known_volnum_ongrid(pt)
    end if

  end subroutine assign_surrounding_pts

  ! known_volnum_ongrid
  ! return number of the associated bader volnum if nearest
  ! grid points are known to be associated with the same bader volnum
  subroutine known_volnum_ongrid(p)
    integer, intent(in) :: p(3)

    integer :: volnum_, p1, p2, p3

    p1 = p(1)
    p2 = p(2)
    p3 = p(3)

    volnum_ = volnum_val(p1,p2,p3)
    if(volnum_ <= 0) return

    if (volnum_val(p1,p2,p3+1) /= volnum_) return
    if (volnum_val(p1,p2,p3-1) /= volnum_) return
    if (volnum_val(p1,p2+1,p3) /= volnum_) return
    if (volnum_val(p1,p2-1,p3) /= volnum_) return
    if (volnum_val(p1+1,p2,p3) /= volnum_) return
    if (volnum_val(p1-1,p2,p3) /= volnum_) return

    known(p1,p2,p3) = 2

  end subroutine known_volnum_ongrid

  ! is_vol_edge
  ! return .true. if the grid point is on the edge of a Bader volume.
  function is_vol_edge(p)
    logical :: is_vol_edge
    integer, intent(in) :: p(3)

    integer :: d1, d2, d3, volnum_, volnbr, pt(3)

    volnum_ = volnum(p(1),p(2),p(3))
    is_vol_edge = .false.
    neighborloop: do d1 = -1,1
       do d2 = -1,1
          do d3 = -1,1
             pt = p + (/d1,d2,d3/)
             call pbc(pt)
             volnbr = volnum(pt(1),pt(2),pt(3))
             if (abs(volnbr) /= abs(volnum_)) then
                is_vol_edge = .true.
                exit neighborloop
             end if
          end do
       end do
    end do neighborloop

  end function is_vol_edge

  ! reassign_volnum_ongrid
  ! reassign the surrounding points of a edge point as unknown points
  subroutine reassign_volnum_ongrid2(p)
    integer, intent(in) :: p(3)

    integer :: d1, d2, d3, pt(3)

    do d1 = -1,1
       do d2 = -1,1
          do d3 = -1,1
             pt = p + (/d1,d2,d3/)
             call pbc(pt)
             known(pt(1),pt(2),pt(3)) = 0
          end do
       end do
    end do

  end subroutine reassign_volnum_ongrid2

  ! bader_clean
  ! Deallocate the work arrays of the submodule.
  subroutine bader_clean()

    if (allocated(volnum)) deallocate(volnum)
    if (allocated(known)) deallocate(known)
    if (allocated(path)) deallocate(path)
    if (allocated(iw1)) deallocate(iw1)
    if (allocated(iw2)) deallocate(iw2)
    if (allocated(iw3)) deallocate(iw3)
    if (allocated(binhead)) deallocate(binhead)
    if (allocated(binnext)) deallocate(binnext)

  end subroutine bader_clean

  ! bin_init
  ! Divide the unit cell of crystal c into bins along the
  ! crystallographic axes, for the search of the attractors within a
  ! distance ratom (bohr) of a point: the bins are thicker than ratom,
  ! so those attractors are in the bin of the point or in one of the
  ! bins around it.
  subroutine bin_init(c,ratom)
    use crystalmod, only: crystal
    type(crystal), intent(in) :: c
    real*8, intent(in) :: ratom

    integer, parameter :: nbinmax = 128 ! maximum number of bins in a direction

    integer :: i
    real*8 :: dplane

    do i = 1, 3
       ! distance between the planes of the cell perpendicular to axis i
       dplane = 1d0 / norm2(c%m_c2x(i,:))
       nbin(i) = max(1,floor(0.999d0 * min(dplane / ratom,real(nbinmax,8))))
    end do
    allocate(binhead(0:nbin(1)-1,0:nbin(2)-1,0:nbin(3)-1),binnext(64))
    binhead = 0

  end subroutine bin_init

  ! bin_add
  ! Add attractor number l, at crystallographic coordinates x, to
  ! its bin. Does nothing if the bins are not in use.
  subroutine bin_add(x,l)
    use types, only: realloc
    real*8, intent(in) :: x(3)
    integer, intent(in) :: l

    integer :: ib(3)

    if (.not.allocated(binhead)) return
    if (l > size(binnext,1)) call realloc(binnext,2*l)
    ib = bin_index(x)
    binnext(l) = binhead(ib(1),ib(2),ib(3))
    binhead(ib(1),ib(2),ib(3)) = l

  end subroutine bin_add

  ! bin_find
  ! The first of the attractors (the one with the lowest number) at
  ! a distance less than ratom (bohr) from the point with
  ! crystallographic coordinates x, or zero if there is none or the
  ! bins are not in use. Only the attractors whose discard flag is
  ! isdisc are considered. xattr are the crystallographic coordinates
  ! of the attractors, and c is the crystal.
  function bin_find(c,xattr,x,ratom,discard,isdisc) result(l)
    use crystalmod, only: crystal
    type(crystal), intent(in) :: c
    real*8, intent(in) :: xattr(:,:)
    real*8, intent(in) :: x(3), ratom
    logical, intent(in) :: discard(:), isdisc
    integer :: l

    integer :: ib(3), i1, i2, i3, j1, j2, j3, nd(3), m

    l = 0
    if (.not.allocated(binhead)) return
    ib = bin_index(x)
    ! the bins around: all of them if there are fewer than three
    nd = min(nbin,3)
    do i1 = 0, nd(1)-1
       j1 = modulo(ib(1) - 1 + i1,nbin(1))
       do i2 = 0, nd(2)-1
          j2 = modulo(ib(2) - 1 + i2,nbin(2))
          do i3 = 0, nd(3)-1
             j3 = modulo(ib(3) - 1 + i3,nbin(3))
             m = binhead(j1,j2,j3)
             do while (m > 0)
                if ((l == 0 .or. m < l) .and. (discard(m) .eqv. isdisc)) then
                   if (c%are_lclose(x,xattr(:,m),ratom)) l = m
                end if
                m = binnext(m)
             end do
          end do
       end do
    end do

  end function bin_find

  ! bin_index
  ! The bin (from zero) of the point with crystallographic
  ! coordinates x.
  function bin_index(x) result(ib)
    real*8, intent(in) :: x(3)
    integer :: ib(3)

    ib = min(floor((x - floor(x)) * nbin),nbin-1)

  end function bin_index

end submodule proc
