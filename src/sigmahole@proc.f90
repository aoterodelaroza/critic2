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

! sigmahole integration
submodule (sigmahole) proc
  implicit none

contains

  ! Driver for the SIGMAHOLE keyword: characterization of the
  ! sigma-holes of an atom in a molecule. s = system, line = the
  ! rest of the input line.
  module subroutine sigmahole_driver(s,line)
    use citations, only: cite_line, cite_sigmahole_2016
    use systemmod, only: system
    use fieldmod, only: type_wfn
    use global, only: iunit, iunit_bohr, dunit0, iunitname0, eval_next, fileroot
    use tools_math, only: cross
    use tools_io, only: ferror, faterr, uout, fopen_write, fclose, string, ioj_center,&
       isinteger, lgetword, equal
    use types, only: scalar_value, realloc, field_evaluation_avail
    use param, only: pi

    type(system), intent(inout) :: s
    character*(*), intent(in) :: line

    real*8, parameter :: brak_init = 1.0d0
    real*8, parameter :: brak_rat = 1.25d0
    real*8, parameter :: brak_max = 10d0
    real*8, parameter :: range_max = 50d0
    real*8, parameter :: bisect_eps = 1d-5
    ! refinement of the maxima: precision of the isosurface position
    ! (bohr), last step of the search (rad), angle below which two
    ! refined maxima are the same one (rad), and maximum number of
    ! MEP evaluations per maximum
    real*8, parameter :: refine_eps = 1d-10
    real*8, parameter :: refine_tol = 1d-4
    real*8, parameter :: refine_merge = 1d-3
    integer, parameter :: refine_maxeval = 1000
    ! corners of the two triangles of a grid cell
    integer, parameter :: cell_triangle(3,2) = reshape((/1,2,3,1,3,4/),(/3,2/))

    real*8 :: minv, xp(3), uvec(3), isoval
    real*8 :: xc(3), xx(3), u, v, th, ph, xl(3)
    real*8 :: umat(3,3), rat, rini, rfin, rmid, mep, maxang, h0(2), hv(2), hlim
    real*8 :: pc(3,4), mc(4)
    integer :: iu, iv, i, j, lu, lug, nmax, nhole, iunext, iuprev
    integer :: lp, ic, ix, nu, nv, nup, istat, idc(4), tv(3), k
    integer :: nreg, nstack, nb(2,4), iri, irj, ndrop
    real*8, allocatable :: mval(:,:), rval(:,:), ms(:), ls(:), rs(:), ss(:), ds(:), dmax(:,:)
    real*8, allocatable :: sreg(:)
    integer, allocatable :: iassign(:,:), uvmax(:,:), stack(:,:), ireg(:), nmaxreg(:)
    character*(:), allocatable :: strrs, strss, word, filename, gnuname, uname
    logical :: ok
    logical, allocatable :: keep(:), refined(:)
    type(field_evaluation_avail) :: request

    ! checks
    if (.not.s%c%ismolecule) &
       call ferror("sigmahole_driver","sigmahole only for molecules",faterr)
    if (s%f(s%iref)%type /= type_wfn) &
       call ferror("sigmahole_driver","sigmahole only for wfn fields",faterr)
    if (.not.allocated(s%f(s%iref)%wfn%cint)) &
       call ferror('sigmahole_driver','basis set data required for sigmahole calculation',faterr)

    ! parse input
    filename = trim(fileroot) // "_sigmahole.dat"
    gnuname = trim(fileroot) // "_sigmahole.gnu"

    call request%field_only()
    nu = 101
    nv = 101
    isoval = 1d-3
    maxang = 90d0
    write (uout,'("* SIGMAHOLE: characterization of molecular sigma-hole regions")')
    lp = 1
    ok = isinteger(ic,line,lp)
    ok = ok .and. isinteger(ix,line,lp)
    if (.not.ok) then
       call ferror('sigmahole_driver','Must indicate identifiers for basal and electronegative atoms',faterr,line,syntax=.true.)
       return
    end if
    do while (.true.)
       word = lgetword(line,lp)
       if (equal(word,"npts")) then
          ok = isinteger(nu,line,lp)
          ok = ok .and. isinteger(nv,line,lp)
          if (.not.ok) then
             call ferror('sigmahole_driver','Error reading NPTS in SIGMAHOLE',faterr,line,syntax=.true.)
             return
          end if
          if (nu < 4 .or. nv < 3) then
             call ferror('sigmahole_driver','NPTS in SIGMAHOLE: at least 4 u-points and 3 v-points',&
                faterr,line,syntax=.true.)
             return
          end if
       elseif (equal(word,"isoval")) then
          ok = eval_next(isoval,line,lp)
          if (.not.ok) then
             call ferror('sigmahole_driver','Error reading ISOVAL in SIGMAHOLE',faterr,line,syntax=.true.)
             return
          end if
          if (isoval <= 0d0) then
             call ferror('sigmahole_driver','ISOVAL in SIGMAHOLE must be positive',faterr,line,syntax=.true.)
             return
          end if
       elseif (equal(word,"maxang") .or. equal(word,"maxangle")) then
          ok = eval_next(maxang,line,lp)
          if (.not.ok) then
             call ferror('sigmahole_driver','Error reading MAXANG in SIGMAHOLE',faterr,line,syntax=.true.)
             return
          end if
          if (maxang <= 0d0 .or. maxang >= 180d0) then
             call ferror('sigmahole_driver','MAXANG in SIGMAHOLE must be between 0 and 180 degrees',&
                faterr,line,syntax=.true.)
             return
          end if
       elseif (len_trim(word) > 0) then
          call ferror('sigmahole_driver','Unknown extra keyword',faterr,line,syntax=.true.)
          return
       else
          exit
       end if
    end do

    ! some more checks
    if (ic < 1 .or. ic > s%c%ncel) then
       call ferror('sigmahole_driver','erroneous atomic ID for basal atom',faterr,line,syntax=.true.)
       return
    end if
    if (ix < 1 .or. ix > s%c%ncel) then
       call ferror('sigmahole_driver','erroneous atomic ID for hole-bearing atom',faterr,line,syntax=.true.)
       return
    end if
    if (ic == ix) then
       call ferror('sigmahole_driver','the basal and the hole-bearing atoms must be different',&
          faterr,line,syntax=.true.)
       return
    end if

    ! some info to the output
    write (uout,'("+ Data file: ",A)') trim(filename)
    write (uout,'("+ gnuplot file: ",A)') trim(gnuname)
    write (uout,'("  Base atom (B): ",A," (",A,")")') trim(s%c%at(ic)%name), string(ic)
    write (uout,'("  Electronegative atom (X): ",A," (",A,")")') trim(s%c%at(ix)%name), string(ix)
    write (uout,'("  Electron density isosurface (a.u.): ",A)') string(isoval,'e',decimal=4)
    write (uout,'("  Number of u-points: ",A)') string(nu)
    write (uout,'("  Number of v-points: ",A)') string(nv)
    write (uout,'("  Maximum B-X-sigma_hole angle (degrees): ",A)') string(maxang,'f',decimal=2)

    ! calculate center point and local coordinate frame
    xc = s%c%atcel(ic)%r
    xx = s%c%atcel(ix)%r
    umat(:,3) = xx - xc
    umat(:,3) = umat(:,3) / norm2(umat(:,3))
    xp = (/1d0,0d0,0d0/)
    xp = cross(xp,umat(:,3))
    if (dot_product(xp,xp) < 1d-2) then
       xp = (/0d0,1d0,0d0/)
       xp = cross(xp,umat(:,3))
    end if
    umat(:,2) = xp / norm2(xp)
    umat(:,1) = cross(umat(:,2),umat(:,3))
    umat(:,1) = umat(:,1) / norm2(umat(:,1))

    ! minimum v value
    minv = (cos(maxang * pi / 180d0) + 1d0) / 2d0

    ! the last u-point (u = 1) is the same ray as the first (u = 0): it
    ! is kept in the data file to close the surface, but there are
    ! nup different rays for each v. The solid angle is that of a grid
    ! cell, and there are nup*(nv-1) of them.
    nup = nu - 1
    write (uout,'("  Solid angle per grid cell (sphere = 4*pi): ",A)') &
       string(4 * pi * (1-minv) / real(nup*(nv-1),8),'e',decimal=4)

    allocate(mval(nu,nv),rval(nu,nv))

    ! calculate and plot
    !$omp parallel do private (u,v,ph,th,xl,uvec,xp,rmid,mep,ok,istat) schedule(dynamic)
    do iu = 1, nup
       u = real(iu-1,8) / real(nu-1,8)
       do iv = 1, nv
          ! calculate the unitary vector
          v = (real(iv-1,8) / real(nv-1,8)) * (1-minv) + minv
          ph = acos(2*v-1)
          th = 2*pi*u
          xl(1) = cos(th)*sin(ph)
          xl(2) = sin(th)*sin(ph)
          xl(3) = cos(ph)
          uvec = xl(1) * umat(:,1) + xl(2) * umat(:,2) + xl(3) * umat(:,3)

          ! the point on the isosurface
          call surface_point(uvec,bisect_eps,rmid,istat)
          if (istat == 1) &
             call ferror('sigmahole_driver','failed bracketing: lower than isovalue at first point',faterr)
          if (istat == 2) &
             call ferror('sigmahole_driver','failed bracketing: isovalue not found at rmax',faterr)
          xp = xx + rmid * uvec
          call s%f(s%iref)%wfn%mep(xp,mep,ok)
          if (.not.ok) &
             call ferror("sigmahole_driver","could not compute the MEP",faterr)

          rval(iu,iv) = rmid
          mval(iu,iv) = mep
       end do
    end do
    !$omp end parallel do
    rval(nu,:) = rval(1,:)
    mval(nu,:) = mval(1,:)

    ! write the data file
    lu = fopen_write(filename)
    write (lu,'("# u v theta phi x y z r(u,v) mep(u,v)")')
    do iu = 1, nu
       u = real(iu-1,8) / real(nu-1,8)
       do iv = 1, nv
          v = (real(iv-1,8) / real(nv-1,8)) * (1-minv) + minv
          ph = acos(2*v-1)
          th = 2*pi*u
          xl(1) = cos(th)*sin(ph)
          xl(2) = sin(th)*sin(ph)
          xl(3) = cos(ph)
          xl = xl * rval(iu,iv)

          write (lu,'(99(A," "))') string(u,'e',decimal=8), string(v,'e',decimal=8), &
             string(th,'e',decimal=8), string(ph,'e',decimal=8), &
             (string(xl(i)*dunit0(iunit),'e',decimal=8),i=1,3), &
             string(rval(iu,iv)*dunit0(iunit),'e',decimal=8), string(mval(iu,iv),'e',decimal=8)
       end do
       write (lu,*)
    end do
    call fclose(lu)

    ! write the gnuplot template file
    lug = fopen_write(gnuname)
    write (lug,'("set terminal wxt size 800,800")')
    write (lug,'("set mapping cartesian")')
    write (lug,'("")')
    write (lug,'("set style line 1 lt 1 lw 1 lc rgb ""#000000""")')
    write (lug,'("set style line 2 lt 1 lw 1 lc rgb ""#000000""")')
    write (lug,'("unset clabel")')
    write (lug,'("")')
    write (lug,'("set palette defined (-0.03 ""red"", 0 ""white"", 0.03 ""blue"")")')
    write (lug,'("")')
    write (lug,'("unset title")')
    write (lug,'("unset key")')
    write (lug,'("")')
    write (lug,'("set view equal xyz")')
    if (iunit == iunit_bohr) then
       uname = "bohr"
    else
       uname = "ang"
    end if
    write (lug,'("set xlabel ""x (",A,")""")') uname
    write (lug,'("set ylabel ""y (",A,")""")') uname
    write (lug,'("set zlabel ""z (",A,")""")') uname
    write (lug,'("set view 45")')
    write (lug,'("set pm3d depthorder # interpolate 0,0")')
    write (lug,'("set cbrange [-0.03:0.03]")')
    write (lug,'("")')
    write (lug,'("splot """,A,""" u 5:6:7:9 with pm3d")') filename
    write (lug,'("pause -1")')
    call fclose(lug)

    ! regions of positive MEP on the isosurface (only the nup different
    ! rays): iassign is -1 at the grid points where the MEP is not
    ! positive and the number of the region (1 to nreg) at the others.
    ! A region is a set of points connected through their four
    ! neighbors in the grid, which is periodic in u. The points of the
    ! last row are all the zenith and have the same MEP, so they are
    ! neighbors of each other and of all the points in the row before.
    allocate(iassign(nup,nv),stack(2,nup*nv))
    where(mval(1:nup,:) > 0d0)
       iassign = 0
    elsewhere
       iassign = -1
    end where
    nreg = 0
    do i = 1, nup
       do j = 1, nv
          if (iassign(i,j) /= 0) cycle

          ! a new region: label all the points connected to this one
          nreg = nreg + 1
          iassign(i,j) = nreg
          nstack = 1
          stack(:,1) = (/i,j/)
          do while (nstack > 0)
             iu = stack(1,nstack)
             iv = stack(2,nstack)
             nstack = nstack - 1

             ! at the first and last rows, the neighbor that does not
             ! exist is the point itself, already labeled
             nb(:,1) = (/modulo(iu-1 +1,nup)+1,iv/)
             nb(:,2) = (/modulo(iu-1 -1,nup)+1,iv/)
             nb(:,3) = (/iu,min(iv+1,nv)/)
             nb(:,4) = (/iu,max(iv-1,1)/)
             do k = 1, 4
                if (iassign(nb(1,k),nb(2,k)) == 0) then
                   iassign(nb(1,k),nb(2,k)) = nreg
                   nstack = nstack + 1
                   stack(:,nstack) = nb(:,k)
                end if
             end do
          end do
       end do
    end do
    deallocate(stack)

    ! locate maxima
    nmax = 0
    allocate(uvmax(2,10))
    if (all(mval(1,nv) > mval(:,nv-1))) then
       ! maximum at the zenith
       nmax = 1
       uvmax(1,nmax) = 1
       uvmax(2,nmax) = nv
    end if
    do iv = 2, nv-1
       do iu = 1, nup
          iunext = modulo(iu-1 +1,nup)+1
          iuprev = modulo(iu-1 -1,nup)+1

          ! a maximum is higher than its eight neighbors in the grid:
          ! with the four nearest only, a ridge that is not along u or
          ! v gives many more false maxima. Two neighbors in u with the
          ! same value (rays related by a symmetry plane) count as
          ! one maximum, the first of them.
          if (mval(iu,iv) >= mval(iunext,iv) .and. mval(iu,iv) > mval(iuprev,iv) .and.&
             all(mval(iu,iv) > mval((/iuprev,iu,iunext/),iv-1)) .and.&
             all(mval(iu,iv) > mval((/iuprev,iu,iunext/),iv+1))) then
             nmax = nmax + 1
             if (nmax > size(uvmax,2)) call realloc(uvmax,2,2*nmax)
             uvmax(1,nmax) = iu
             uvmax(2,nmax) = iv
          end if
       end do
    end do
    call realloc(uvmax,2,2*nmax)

    ! magnitude and distance: the position of each grid maximum is
    ! refined on the isosurface, so they do not depend on the grid
    allocate(ms(max(nmax,1)),ls(max(nmax,1)),rs(max(nmax,1)),ss(max(nmax,1)),ds(max(nmax,1)))
    allocate(dmax(3,max(nmax,1)),keep(max(nmax,1)),refined(max(nmax,1)))
    keep = .true.
    refined = .false.
    ndrop = 0
    do i = 1, nmax
       iu = uvmax(1,i)
       iv = uvmax(2,i)
       dmax(:,i) = grid_direction(iu,iv)
       ms(i) = mval(iu,iv)
       ds(i) = rval(iu,iv)

       ! the size of the grid cell at the maximum: the angle to its
       ! neighbors along the parallel and along the meridian. The two
       ! neighbors along the meridian are not at the same angle (near
       ! the zenith one is more than twice as far as the other): the
       ! first points of the search use the nearest, and its limit is
       ! twice the farthest. At the zenith all the neighbors are in
       ! the first ring.
       if (iv == nv) then
          h0 = vecangle(dmax(:,i),grid_direction(1,nv-1)) / sqrt(2d0)
          hlim = 2d0 * h0(1)
       else
          iunext = modulo(iu-1 +1,nup)+1
          h0(1) = vecangle(dmax(:,i),grid_direction(iunext,iv))
          hv(1) = vecangle(dmax(:,i),grid_direction(iu,iv+1))
          hv(2) = vecangle(dmax(:,i),grid_direction(iu,iv-1))
          h0(2) = minval(hv)
          hlim = 2d0 * max(h0(1),maxval(hv))
       end if

       call refine_maximum(dmax(:,i),h0,hlim,uvec,rmid,mep,istat)
       refined(i) = (istat == 0)
       if (refined(i)) then
          dmax(:,i) = uvec
          ds(i) = rmid
          ms(i) = mep
       elseif (istat == 2) then
          ! the MEP increases away from this point up to the limit of
          ! the search: it is not a maximum (a ridge that is not along
          ! u or v gives such points)
          keep(i) = .false.
          ndrop = ndrop + 1
       end if
    end do

    ! two grid maxima that refine to the same point are one sigma-hole
    do i = 2, nmax
       if (.not.refined(i)) cycle
       do j = 1, i-1
          if (.not.keep(j) .or. .not.refined(j)) cycle
          if (vecangle(dmax(:,i),dmax(:,j)) < refine_merge) then
             keep(i) = .false.

             ! the regions of the two grid points are one, that of the
             ! sigma-hole. If the grid point of the maximum that stays
             ! is not in a region, it takes the other grid point.
             iri = iassign(uvmax(1,i),uvmax(2,i))
             irj = iassign(uvmax(1,j),uvmax(2,j))
             if (irj <= 0) then
                uvmax(:,j) = uvmax(:,i)
             elseif (iri > 0 .and. iri /= irj) then
                where (iassign == iri)
                   iassign = irj
                end where
             end if
             exit
          end if
       end do
    end do

    ! range and linearity
    do i = 1, nmax
       if (.not.keep(i)) cycle
       uvec = dmax(:,i)

       ! range, bracket and bisect
       if (ms(i) > 0d0) then
          ! bracket
          rini = ds(i)
          rat = ds(i) * brak_rat
          rfin = -1d0
          do while(rat < range_max)
             xp = xx + rat * uvec
             call s%f(s%iref)%wfn%mep(xp,mep,ok)
             if (.not.ok) &
                call ferror("sigmahole_driver","could not compute the MEP",faterr)
             if (mep < 0d0) then
                rfin = rat
                exit
             else
                rini = rat
             end if
             rat = rat * brak_rat
          end do
          if (rfin < 0d0) then
             rs(i) = -1d0
          else
             ! bisect
             do while (abs(rfin-rini) > bisect_eps)
                rmid = 0.5d0 * (rini + rfin)
                xp = xx + rmid * uvec
                call s%f(s%iref)%wfn%mep(xp,mep,ok)
                if (.not.ok) &
                   call ferror("sigmahole_driver","could not compute the MEP",faterr)
                if (mep > 0d0) then
                   rini = rmid
                else
                   rfin = rmid
                end if
             end do
             rs(i) = rmid
          end if
       else
          rs(i) = -1d0
       end if

       ! linearity (umat(:,3) is the unit vector from B to X)
       ls(i) = vecangle(uvec,-umat(:,3)) * 180d0 / pi
    end do

    ! area of the regions of positive MEP. The isosurface is
    ! triangulated with the grid points, two triangles per grid cell,
    ! and the MEP is linear inside each triangle, so the edge of the
    ! region is located inside the cells. The cells next to the zenith
    ! have two corners at the same point, and one of their triangles
    ! has zero area. In the triangles of a region, a point with
    ! positive MEP that belongs to another region counts with the MEP
    ! changed of sign, so the edge passes between them.
    allocate(sreg(max(nreg,1)),nmaxreg(max(nreg,1)),ireg(max(nmax,1)))
    sreg = 0d0
    do iu = 1, nup
       iunext = modulo(iu-1 +1,nup)+1
       do iv = 1, nv-1
          idc = (/iassign(iu,iv),iassign(iunext,iv),iassign(iunext,iv+1),iassign(iu,iv+1)/)
          if (all(idc <= 0)) cycle
          pc(:,1) = rval(iu,iv) * grid_direction(iu,iv)
          pc(:,2) = rval(iunext,iv) * grid_direction(iunext,iv)
          pc(:,3) = rval(iunext,iv+1) * grid_direction(iunext,iv+1)
          pc(:,4) = rval(iu,iv+1) * grid_direction(iu,iv+1)
          mc = (/mval(iu,iv),mval(iunext,iv),mval(iunext,iv+1),mval(iu,iv+1)/)
          do j = 1, 2
             tv = cell_triangle(:,j)
             do k = 1, 3
                ! once for each region with points in the triangle
                i = idc(tv(k))
                if (i <= 0) cycle
                if (any(idc(tv(1:k-1)) == i)) cycle
                sreg(i) = sreg(i) + positive_area(pc(:,tv),merge(mc(tv),-abs(mc(tv)),idc(tv) == i))
             end do
          end do
       end do
    end do

    ! size: the area of the region where the maximum is (ireg), if
    ! there are no other maxima in it. Otherwise the region is not
    ! that of one sigma-hole, and no size is given.
    nmaxreg = 0
    ireg = -1
    do i = 1, nmax
       if (.not.keep(i)) cycle
       ireg(i) = iassign(uvmax(1,i),uvmax(2,i))
       if (ireg(i) > 0) nmaxreg(ireg(i)) = nmaxreg(ireg(i)) + 1
    end do
    ss = -1d0
    do i = 1, nmax
       if (ireg(i) <= 0) cycle
       if (nmaxreg(ireg(i)) == 1) ss(i) = sreg(ireg(i))
    end do

    ! write results
    if (ndrop > 0) &
       write (uout,'("+ Maxima of the grid discarded, the MEP increases away from them: ",A)') string(ndrop)
    write (uout,'("+ List of sigma-holes found (",A,"): ")') string(count(keep(1:nmax)))
    write (uout,'("# See Figure 7 of ",A)') cite_line(cite_sigmahole_2016)
    write (uout,'("# dist = distance between X and the sigma-hole (",A,")")') iunitname0(iunit)
    write (uout,'("# ls (linearity) = base-X-sigma_hole angle (degree)")')
    write (uout,'("# ms (magnitude) = value of the MEP at the sigma-hole (a.u.)")')
    write (uout,'("# rs (range) = distance between X and the point at which the MEP changes sign (",A,")")') iunitname0(iunit)
    write (uout,'("# ss (size) = area of the isosurface region with positive MEP around the sigma-hole (",A,"^2)")') &
       iunitname0(iunit)
    write (uout,'("# ")')
    write (uout,'("#id dist     ls       ms         rs       ss")')
    nhole = 0
    do i = 1, nmax
       if (.not.keep(i)) cycle
       nhole = nhole + 1
       if (rs(i) > 0) then
          strrs = string(rs(i)*dunit0(iunit),'f',length=9,decimal=4,justify=ioj_center)
       else
          strrs = "   n/a   "
       end if
       if (ss(i) > 0) then
          strss = string(ss(i)*dunit0(iunit)**2,'f',length=9,decimal=4,justify=ioj_center)
       else
          strss = "   n/a   "
       end if

       write (uout,'(99(A," "))') string(nhole,2), string(ds(i)*dunit0(iunit),'f',length=8,decimal=4),&
          string(ls(i),'f',length=7,decimal=2), string(ms(i),'e',decimal=4),&
          strrs, strss
       if (.not.refined(i)) &
          write (uout,'("# ",A,": the position of the maximum could not be refined, values at the grid point")') &
          string(nhole)
       if (ireg(i) > 0) then
          if (nmaxreg(ireg(i)) > 1) then
             write (uout,'("# ",A,": the region of positive MEP has ",A," maxima, no size")') &
                string(nhole), string(nmaxreg(ireg(i)))
          elseif (any(iassign(:,1) == ireg(i))) then
             write (uout,'("# ",A,": the region of positive MEP reaches the maximum angle, size of the part inside")') &
                string(nhole)
          end if
       end if
    end do
    write (uout,*)

  contains
    !> Unit vector from X to the point iu,iv of the grid.
    function grid_direction(iu,iv) result(d)
      integer, intent(in) :: iu, iv
      real*8 :: d(3)

      real*8 :: u, v, th, ph

      u = real(iu-1,8) / real(nu-1,8)
      v = (real(iv-1,8) / real(nv-1,8)) * (1-minv) + minv
      ph = acos(2*v-1)
      th = 2*pi*u
      d = cos(th)*sin(ph) * umat(:,1) + sin(th)*sin(ph) * umat(:,2) + cos(ph) * umat(:,3)

    end function grid_direction

    !> Angle between the unit vectors a and b (rad).
    function vecangle(a,b)
      real*8, intent(in) :: a(3), b(3)
      real*8 :: vecangle

      vecangle = acos(min(max(dot_product(a,b),-1d0),1d0))

    end function vecangle

    !> Area of the part of a triangle where a function is positive.
    !> p(:,i) are the vertices and m(i) the values of the function at
    !> them; the function is linear inside the triangle.
    function positive_area(p,m) result(a)
      real*8, intent(in) :: p(3,3), m(3)
      real*8 :: a

      integer :: i, j, k, npos
      real*8 :: frac

      a = 0.5d0 * norm2(cross(p(:,2)-p(:,1),p(:,3)-p(:,1)))
      npos = count(m > 0d0)
      if (npos == 3) return
      if (npos == 0) then
         a = 0d0
         return
      end if

      ! the vertex i has the sign that the other two do not have, and
      ! the zero line cuts next to it a triangle with a fraction frac
      ! of the area
      if (npos == 1) then
         i = maxloc(m,1)
      else
         i = minloc(m,1)
      end if
      j = modulo(i,3) + 1
      k = modulo(j,3) + 1
      frac = (m(i) / (m(i) - m(j))) * (m(i) / (m(i) - m(k)))
      if (npos == 1) then
         a = a * frac
      else
         a = a * (1d0 - frac)
      end if

    end function positive_area

    !> Find the point where the electron density equals the isovalue
    !> along the ray that starts at X with direction uvec (unit
    !> vector), by bracketing outwards and bisection down to eps
    !> (bohr). On output, r is the distance from X to that point.
    !> istat is 0 on success, 1 if the density is below the isovalue
    !> at the first point and 2 if it is still above at the end.
    subroutine surface_point(uvec,eps,r,istat)
      real*8, intent(in) :: uvec(3), eps
      real*8, intent(out) :: r
      integer, intent(out) :: istat

      real*8 :: rini, rfin, rat, x(3)
      type(scalar_value) :: res

      ! bracket the value
      r = 0d0
      istat = 0
      rini = brak_init
      rat = brak_init
      rfin = -1d0
      do while(rat < brak_max)
         x = xx + rat * uvec
         call s%f(s%iref)%grd(x,request,res)
         if (res%f < isoval) then
            if (rat == brak_init) then
               istat = 1
               return
            end if
            rfin = rat
            exit
         else
            rini = rat
         end if
         rat = rat * brak_rat
      end do
      if (rfin < 0d0) then
         istat = 2
         return
      end if

      ! bisect the value
      do while (abs(rfin-rini) > eps)
         r = 0.5d0 * (rini + rfin)
         x = xx + r * uvec
         call s%f(s%iref)%grd(x,request,res)
         if (res%f > isoval) then
            rini = r
         else
            rfin = r
         end if
      end do

    end subroutine surface_point

    !> MEP on the isosurface in the direction d0 + c(1) * e1 + c(2) *
    !> e2 from X (not normalized). On output, d is the unit vector, r
    !> the distance from X to the isosurface and val the MEP. If ok
    !> is false, the point could not be calculated.
    subroutine tangent_point(d0,e1,e2,c,d,r,val,ok)
      real*8, intent(in) :: d0(3), e1(3), e2(3), c(2)
      real*8, intent(out) :: d(3), r, val
      logical, intent(out) :: ok

      integer :: istat

      d = d0 + c(1) * e1 + c(2) * e2
      d = d / norm2(d)
      call surface_point(d,refine_eps,r,istat)
      ok = (istat == 0)
      if (ok) call s%f(s%iref)%wfn%mep(xx + r * d,val,ok)
      if (.not.ok) val = -huge(1d0)

    end subroutine tangent_point

    !> Refine the position of a maximum of the MEP on the isosurface.
    !> d0 is the direction from X of the grid maximum (unit vector),
    !> h0 the size of the grid cell around it, the angles to its
    !> nearest neighbors along the parallel and along the meridian
    !> (rad), and lim the limit of the search, the largest angle from
    !> d0 along either axis (rad). The search uses the nine points of
    !> a rectangle of sides 2h in the plane tangent to d0, which
    !> starts as the grid cell, so that the first points are not
    !> beyond the neighbors of the grid maximum.
    !> It goes to the maximum of the second-order model built from the
    !> nine points (finite differences) if it is inside the rectangle,
    !> or else to the best of them, and h is reduced when neither is
    !> better than the center. On output, d is the direction of the
    !> maximum (unit vector), r the distance from X to the isosurface
    !> and val the MEP at that point, defined only if istat is 0.
    !> istat is 1 if the search did not finish and 2 if it reached the
    !> limit with the MEP still increasing: d0 is not next to a
    !> maximum.
    subroutine refine_maximum(d0,h0,lim,d,r,val,istat)
      real*8, intent(in) :: d0(3), h0(2), lim
      real*8, intent(out) :: d(3), r, val
      integer, intent(out) :: istat

      real*8 :: e1(3), e2(3), c(2), cn(2), cb(2), sn(2), g(2), dn(3)
      real*8 :: h(2), fn, rn, fb, rb, fs(-1:1,-1:1)
      real*8 :: haa, hbb, hab, det
      integer :: ia, ib, neval
      logical :: okp, allok, moved, atlimit

      istat = 1

      ! axes of the tangent plane: e1 along the parallel, e2 along the meridian
      e1 = cross(umat(:,3),d0)
      if (norm2(e1) < 1d-6) e1 = umat(:,1)
      e1 = e1 - dot_product(e1,d0) * d0
      e1 = e1 / norm2(e1)
      e2 = cross(d0,e1)

      ! the starting point
      c = 0d0
      call tangent_point(d0,e1,e2,c,d,r,val,okp)
      if (.not.okp) return
      neval = 1

      h = h0
      atlimit = .false.
      do while (any(h > refine_tol) .and. neval < refine_maxeval)
         atlimit = .false.
         ! the eight points around the current one
         fb = -huge(1d0)
         cb = c
         rb = r
         allok = .true.
         do ia = -1, 1
            do ib = -1, 1
               if (ia == 0 .and. ib == 0) cycle
               cn = c + h * real((/ia,ib/),8)
               okp = all(abs(cn) <= lim)
               if (.not.okp) atlimit = .true.
               if (okp) then
                  call tangent_point(d0,e1,e2,cn,dn,rn,fn,okp)
                  neval = neval + 1
               end if
               if (okp) then
                  fs(ia,ib) = fn
                  if (fn > fb) then
                     fb = fn
                     cb = cn
                     rb = rn
                  end if
               else
                  allok = .false.
               end if
            end do
         end do

         ! the maximum of the second-order model from the nine points
         moved = .false.
         if (allok) then
            g(1) = (fs(1,0) - fs(-1,0)) / (2d0 * h(1))
            g(2) = (fs(0,1) - fs(0,-1)) / (2d0 * h(2))
            haa = (fs(1,0) - 2d0 * val + fs(-1,0)) / h(1)**2
            hbb = (fs(0,1) - 2d0 * val + fs(0,-1)) / h(2)**2
            hab = (fs(1,1) - fs(1,-1) - fs(-1,1) + fs(-1,-1)) / (4d0 * h(1) * h(2))
            det = haa * hbb - hab**2
            if (haa < 0d0 .and. det > 0d0) then
               sn(1) = -(hbb * g(1) - hab * g(2)) / det
               sn(2) = -(haa * g(2) - hab * g(1)) / det
               cn = c + sn
               if (all(abs(sn) <= h) .and. all(abs(cn) <= lim)) then
                  call tangent_point(d0,e1,e2,cn,dn,rn,fn,okp)
                  neval = neval + 1
                  if (okp .and. fn >= max(val,fb)) then
                     c = cn
                     r = rn
                     val = fn
                     h = max(0.25d0 * h,min(h,refine_tol))
                     moved = .true.
                  end if
               end if
            end if
         end if

         ! otherwise, the best of the eight points or a smaller rectangle
         ! (each side is reduced down to the tolerance, not below)
         if (.not.moved) then
            if (fb > val) then
               c = cb
               r = rb
               val = fb
            else
               h = max(0.5d0 * h,min(h,refine_tol))
            end if
         end if
      end do

      ! the search did not finish
      if (any(h > refine_tol)) return

      ! the limit cut the last set of points
      if (atlimit) then
         istat = 2
         return
      end if
      d = d0 + c(1) * e1 + c(2) * e2
      d = d / norm2(d)
      istat = 0

    end subroutine refine_maximum

  end subroutine sigmahole_driver

end submodule proc
