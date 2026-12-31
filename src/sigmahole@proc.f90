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

! characterization of sigma-holes
submodule (sigmahole) proc
  implicit none

  ! angle below which two refined maxima are the same one (rad)
  real*8, parameter :: refine_merge = 1d-3

contains

  !> Driver for the SIGMAHOLE keyword: characterization of the
  !> sigma-holes of an atom in a molecule. s = system, line = the
  !> rest of the input line.
  module subroutine sigmahole_driver(s,line)
    use citations, only: cite_line, cite_sigmahole_2016
    use systemmod, only: system
    use global, only: iunit, dunit0, iunitname0, eval_next, fileroot, abort_requested
    use tools_io, only: ferror, faterr, uout, string, ioj_center, isinteger, lgetword, equal
    use param, only: pi

    type(system), intent(inout) :: s
    character*(*), intent(in) :: line

    integer :: i, lp
    character*(:), allocatable :: strrs, strss, word, filename, gnuname, errmsg
    logical :: ok
    type(sigmahole_options) :: opts
    type(sigmahole_results) :: res

    ! parse input
    filename = trim(fileroot) // "_sigmahole.dat"
    gnuname = trim(fileroot) // "_sigmahole.gnu"

    write (uout,'("* SIGMAHOLE: characterization of molecular sigma-hole regions")')
    lp = 1
    ok = isinteger(opts%ib,line,lp)
    ok = ok .and. isinteger(opts%ix,line,lp)
    if (.not.ok) then
       call ferror('sigmahole_driver','Must indicate identifiers for basal and electronegative atoms',faterr,line,syntax=.true.)
       return
    end if
    do while (.true.)
       word = lgetword(line,lp)
       if (equal(word,"npts")) then
          ok = isinteger(opts%nu,line,lp)
          ok = ok .and. isinteger(opts%nv,line,lp)
          if (.not.ok) then
             call ferror('sigmahole_driver','Error reading NPTS in SIGMAHOLE',faterr,line,syntax=.true.)
             return
          end if
       elseif (equal(word,"isoval")) then
          ok = eval_next(opts%isoval,line,lp)
          if (.not.ok) then
             call ferror('sigmahole_driver','Error reading ISOVAL in SIGMAHOLE',faterr,line,syntax=.true.)
             return
          end if
       elseif (equal(word,"maxang") .or. equal(word,"maxangle")) then
          ok = eval_next(opts%maxang,line,lp)
          if (.not.ok) then
             call ferror('sigmahole_driver','Error reading MAXANG in SIGMAHOLE',faterr,line,syntax=.true.)
             return
          end if
       elseif (len_trim(word) > 0) then
          call ferror('sigmahole_driver','Unknown extra keyword',faterr,line,syntax=.true.)
          return
       else
          exit
       end if
    end do

    ! check the system, the field and the options
    call sigmahole_check(s,opts,errmsg)
    if (len(errmsg) > 0) then
       call ferror('sigmahole_driver',errmsg,faterr,line,syntax=.true.)
       return
    end if

    ! some info to the output
    write (uout,'("+ Data file: ",A)') trim(filename)
    write (uout,'("+ gnuplot file: ",A)') trim(gnuname)
    write (uout,'("  Base atom (B): ",A," (",A,")")') trim(s%c%at(opts%ib)%name), string(opts%ib)
    write (uout,'("  Electronegative atom (X): ",A," (",A,")")') trim(s%c%at(opts%ix)%name), string(opts%ix)
    write (uout,'("  Electron density isosurface (a.u.): ",A)') string(opts%isoval,'e',decimal=4)
    write (uout,'("  Number of u-points: ",A)') string(opts%nu)
    write (uout,'("  Number of v-points: ",A)') string(opts%nv)
    write (uout,'("  Maximum B-X-sigma_hole angle (degrees): ",A)') string(opts%maxang,'f',decimal=2)

    ! calculate
    call sigmahole_calc(s,opts,res,errmsg)
    if (len(errmsg) > 0) then
       call ferror('sigmahole_driver',errmsg,faterr,syntax=.true.)
       return
    end if
    if (abort_requested) then
       write (uout,'("+ The calculation was cancelled: no file was written."/)')
       return
    end if

    ! the solid angle is that of a grid cell: there are (nu-1)*(nv-1)
    ! of them, because the last u-point is the same ray as the first
    write (uout,'("  Solid angle per grid cell (sphere = 4*pi): ",A)') &
       string(4 * pi * (1-res%minv) / real((res%nu-1)*(res%nv-1),8),'e',decimal=4)

    ! write the data file and the gnuplot template file
    call sigmahole_write_dat(res,filename,errmsg)
    if (len(errmsg) == 0) call sigmahole_write_gnu(gnuname,filename,errmsg)
    if (len(errmsg) > 0) then
       call ferror('sigmahole_driver',errmsg,faterr,syntax=.true.)
       return
    end if

    ! write results
    if (res%ndrop > 0) &
       write (uout,'("+ Maxima of the grid discarded, the MEP increases away from them: ",A)') string(res%ndrop)
    write (uout,'("+ List of sigma-holes found (",A,"): ")') string(res%nhole)
    write (uout,'("# See Figure 7 of ",A)') cite_line(cite_sigmahole_2016)
    write (uout,'("# dist = distance between X and the sigma-hole (",A,")")') iunitname0(iunit)
    write (uout,'("# ls (linearity) = base-X-sigma_hole angle (degree)")')
    write (uout,'("# ms (magnitude) = value of the MEP at the sigma-hole (a.u.)")')
    write (uout,'("# rs (range) = distance between X and the point at which the MEP changes sign (",A,")")') iunitname0(iunit)
    write (uout,'("# ss (size) = area of the isosurface region with positive MEP around the sigma-hole (",A,"^2)")') &
       iunitname0(iunit)
    write (uout,'("# ")')
    write (uout,'("#id dist     ls       ms         rs       ss")')
    do i = 1, res%nhole
       if (res%hole(i)%rs > 0) then
          strrs = string(res%hole(i)%rs*dunit0(iunit),'f',length=9,decimal=4,justify=ioj_center)
       else
          strrs = "   n/a   "
       end if
       if (res%hole(i)%ss > 0) then
          strss = string(res%hole(i)%ss*dunit0(iunit)**2,'f',length=9,decimal=4,justify=ioj_center)
       else
          strss = "   n/a   "
       end if

       write (uout,'(99(A," "))') string(i,2), string(res%hole(i)%dist*dunit0(iunit),'f',length=8,decimal=4),&
          string(res%hole(i)%ls,'f',length=7,decimal=2), string(res%hole(i)%ms,'e',decimal=4),&
          strrs, strss
       if (.not.res%hole(i)%refined) &
          write (uout,'("# ",A,": the position of the maximum could not be refined, values at the grid point")') &
          string(i)
       if (res%hole(i)%nmaxreg > 1) then
          write (uout,'("# ",A,": the region of positive MEP has ",A," maxima, no size")') &
             string(i), string(res%hole(i)%nmaxreg)
       elseif (res%hole(i)%atlimit) then
          write (uout,'("# ",A,": the region of positive MEP reaches the maximum angle, size of the part inside")') &
             string(i)
       end if
    end do
    write (uout,*)

  end subroutine sigmahole_driver

  !> Check that the sigma-holes can be calculated in system s with
  !> the options opts. errmsg has zero length if they can and says
  !> why not otherwise.
  module subroutine sigmahole_check(s,opts,errmsg)
    use systemmod, only: system
    use fieldmod, only: type_wfn
    use tools_io, only: string
    type(system), intent(in) :: s
    type(sigmahole_options), intent(in) :: opts
    character(len=:), allocatable, intent(out) :: errmsg

    integer :: id

    errmsg = ""
    if (.not.s%isinit .or. .not.allocated(s%c)) then
       errmsg = "The system is not available"
       return
    end if
    id = opts%ifield
    if (id < 0) id = s%iref
    if (.not.s%c%ismolecule) then
       errmsg = "Sigma-holes can be calculated only in molecules"
    elseif (.not.s%goodfield(id)) then
       errmsg = "The field is not available"
    elseif (s%f(id)%type /= type_wfn) then
       errmsg = "The field is not a molecular wavefunction"
    elseif (.not.allocated(s%f(id)%wfn%cint)) then
       errmsg = "The electrostatic potential cannot be calculated with this wavefunction: it has to be&
          & closed-shell and have its basis set (e.g. a Gaussian formatted checkpoint file)"
    elseif (opts%ib < 1 .or. opts%ib > s%c%ncel) then
       errmsg = "The base atom is not an atom of the molecule"
    elseif (opts%ix < 1 .or. opts%ix > s%c%ncel) then
       errmsg = "The atom with the sigma-hole is not an atom of the molecule"
    elseif (opts%ib == opts%ix) then
       errmsg = "The base atom and the atom with the sigma-hole must be different"
    elseif (opts%nu < 4 .or. opts%nv < 3) then
       errmsg = "At least 4 points in the azimuth and 3 in the polar angle are required"
    elseif (opts%nu > sigmahole_maxpts .or. opts%nv > sigmahole_maxpts) then
       errmsg = "At most " // string(sigmahole_maxpts) // " points in the azimuth and in the polar angle"
    elseif (opts%isoval <= 0d0) then
       errmsg = "The electron density of the isosurface must be positive"
    elseif (opts%maxang <= 0d0 .or. opts%maxang >= 180d0) then
       errmsg = "The maximum angle must be between 0 and 180 degrees"
    end if

  end subroutine sigmahole_check

  !> Calculate the sigma-holes of atom X in system s (a molecule) with
  !> the options opts. Rays from X are traced over the cap of the
  !> sphere around the continuation of the B-X line; on each, the
  !> point of the electron density isosurface is found and the
  !> electrostatic potential (MEP) calculated there. The sigma-holes
  !> are the maxima of the MEP on the isosurface. If the calculation
  !> could not be done, errmsg says why; otherwise it has zero length.
  !> If the calculation is cancelled (abort_requested), res has no
  !> results and errmsg has zero length.
  module subroutine sigmahole_calc(s,opts,res,errmsg)
    use systemmod, only: system
    use global, only: abort_poll, progress_start, progress_step
    use tools_math, only: cross
    use tools_io, only: string
    use types, only: scalar_value, realloc, field_evaluation_avail
    use param, only: pi

    type(system), intent(inout) :: s
    type(sigmahole_options), intent(in) :: opts
    type(sigmahole_results), intent(out) :: res
    character(len=:), allocatable, intent(out) :: errmsg

    real*8, parameter :: brak_init = 1.0d0
    real*8, parameter :: brak_rat = 1.25d0
    real*8, parameter :: brak_max = 10d0
    real*8, parameter :: range_max = 50d0
    real*8, parameter :: bisect_eps = 1d-5
    ! refinement of the maxima: precision of the isosurface position
    ! (bohr), last step of the search (rad), and maximum number of
    ! MEP evaluations per maximum
    real*8, parameter :: refine_eps = 1d-10
    real*8, parameter :: refine_tol = 1d-4
    integer, parameter :: refine_maxeval = 1000
    ! corners of the two triangles of a grid cell
    integer, parameter :: cell_triangle(3,2) = reshape((/1,2,3,1,3,4/),(/3,2/))
    character(len=*), parameter :: errmsg_mep = "The electrostatic potential could not be calculated"

    real*8 :: minv, xp(3), uvec(3), isoval
    real*8 :: xc(3), xx(3)
    real*8 :: umat(3,3), rat, rini, rfin, rmid, mep, h0(2), hv(2), hlim
    real*8 :: pc(3,4), mc(4)
    integer :: iu, iv, i, j, nmax, iunext, iuprev
    integer :: id, nu, nv, nup, istat, ierr, idc(4), tv(3), k
    integer :: nreg, nstack, nb(2,4), iri, irj, ndrop
    real*8, allocatable :: mval(:,:), rval(:,:), ms(:), ls(:), rs(:), ss(:), ds(:), dmax(:,:)
    real*8, allocatable :: sreg(:)
    integer, allocatable :: iassign(:,:), uvmax(:,:), stack(:,:), ireg(:), nmaxreg(:)
    logical :: ok, failed, skip
    logical, allocatable :: keep(:), refined(:)
    type(field_evaluation_avail) :: request

    ! checks
    call sigmahole_check(s,opts,errmsg)
    if (len(errmsg) > 0) return
    id = opts%ifield
    if (id < 0) id = s%iref
    nu = opts%nu
    nv = opts%nv
    isoval = opts%isoval
    call request%field_only()

    ! calculate center point and local coordinate frame
    xc = s%c%atcel(opts%ib)%r
    xx = s%c%atcel(opts%ix)%r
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
    minv = (cos(opts%maxang * pi / 180d0) + 1d0) / 2d0

    ! the last u-point (u = 1) is the same ray as the first (u = 0): it
    ! is kept in the results to close the surface, but there are nup
    ! different rays for each v
    nup = nu - 1

    allocate(mval(nu,nv),rval(nu,nv))
    mval = 0d0
    rval = 0d0

    ! the isosurface and the MEP on it. ierr is the worst error of
    ! the rays: 1 and 2 from surface_point, 3 if the MEP could not be
    ! calculated. After the first error (failed), the rows of the
    ! grid not started yet are not calculated.
    ierr = 0
    failed = .false.
    call progress_start(nup*nv,"points")
    !$omp parallel do private (uvec,xp,rmid,mep,ok,istat,skip) reduction(max:ierr) schedule(dynamic)
    do iu = 1, nup
       !$omp atomic read
       skip = failed
       if (skip) cycle
       if (abort_poll()) cycle
       do iv = 1, nv
          ! the point on the isosurface
          uvec = grid_direction(iu,iv)
          call surface_point(uvec,bisect_eps,rmid,istat)
          if (istat /= 0) then
             ierr = max(ierr,istat)
             !$omp atomic write
             failed = .true.
             cycle
          end if
          xp = xx + rmid * uvec
          call s%f(id)%wfn%mep(xp,mep,ok)
          if (.not.ok) then
             ierr = max(ierr,3)
             !$omp atomic write
             failed = .true.
             cycle
          end if

          rval(iu,iv) = rmid
          mval(iu,iv) = mep
       end do
       call progress_step(nv)
    end do
    !$omp end parallel do
    if (abort_poll()) return
    if (ierr == 1) then
       errmsg = "The electron density is lower than that of the isosurface at " // string(brak_init,'f',decimal=1) //&
          " bohr from the atom"
    elseif (ierr == 2) then
       errmsg = "The isosurface was not found within " // string(brak_max,'f',decimal=1) // " bohr of the atom in&
          & some directions (they may go through the rest of the molecule: try a smaller maximum angle)"
    elseif (ierr == 3) then
       errmsg = errmsg_mep
    end if
    if (ierr /= 0) return
    rval(nu,:) = rval(1,:)
    mval(nu,:) = mval(1,:)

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
       if (abort_poll()) return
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

    if (abort_poll()) return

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
       if (abort_poll()) return
       uvec = dmax(:,i)

       ! range, bracket and bisect
       if (ms(i) > 0d0) then
          ! bracket
          rini = ds(i)
          rat = ds(i) * brak_rat
          rfin = -1d0
          do while(rat < range_max)
             xp = xx + rat * uvec
             call s%f(id)%wfn%mep(xp,mep,ok)
             if (.not.ok) then
                errmsg = errmsg_mep
                return
             end if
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
                call s%f(id)%wfn%mep(xp,mep,ok)
                if (.not.ok) then
                   errmsg = errmsg_mep
                   return
                end if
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

    ! the results: the sigma-holes are the maxima that were kept
    res%ib = opts%ib
    res%nu = nu
    res%nv = nv
    res%minv = minv
    res%x0 = xx
    res%umat = umat
    call move_alloc(rval,res%rval)
    call move_alloc(mval,res%mval)
    res%ndrop = ndrop
    res%nhole = count(keep(1:nmax))
    allocate(res%hole(res%nhole))
    k = 0
    do i = 1, nmax
       if (.not.keep(i)) cycle
       k = k + 1
       res%hole(k)%x = xx + ds(i) * dmax(:,i)
       res%hole(k)%dist = ds(i)
       res%hole(k)%ls = ls(i)
       res%hole(k)%ms = ms(i)
       res%hole(k)%rs = rs(i)
       res%hole(k)%ss = ss(i)
       res%hole(k)%refined = refined(i)
       if (ireg(i) > 0) then
          res%hole(k)%nmaxreg = nmaxreg(ireg(i))
          res%hole(k)%atlimit = any(iassign(:,1) == ireg(i))
       end if
    end do

  contains
    !> Unit vector from X to the point iu,iv of the grid.
    function grid_direction(iu,iv) result(d)
      integer, intent(in) :: iu, iv
      real*8 :: d(3)

      real*8 :: u, v, th, ph, xl(3)

      call grid_ray(nu,nv,minv,iu,iv,u,v,th,ph,xl)
      d = xl(1) * umat(:,1) + xl(2) * umat(:,2) + xl(3) * umat(:,3)

    end function grid_direction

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
      type(scalar_value) :: sval

      ! bracket the value
      r = 0d0
      istat = 0
      rini = brak_init
      rat = brak_init
      rfin = -1d0
      do while(rat < brak_max)
         x = xx + rat * uvec
         call s%f(id)%grd(x,request,sval)
         if (sval%f < isoval) then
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
         call s%f(id)%grd(x,request,sval)
         if (sval%f > isoval) then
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
      if (ok) call s%f(id)%wfn%mep(xx + r * d,val,ok)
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
         if (abort_poll()) return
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

  end subroutine sigmahole_calc

  !> Write the isosurface and the electrostatic potential on it (res,
  !> from sigmahole_calc) to a data file, one line per ray, with the
  !> lengths in the given units (iunit_bohr or iunit_ang; by default,
  !> the output units). Returns a non-empty errmsg if the file could
  !> not be written.
  module subroutine sigmahole_write_dat(res,file,errmsg,units)
    use global, only: iunit, dunit0
    use tools_io, only: fopen_write, fclose, string
    type(sigmahole_results), intent(in) :: res
    character*(*), intent(in) :: file
    character(len=:), allocatable, intent(out) :: errmsg
    integer, intent(in), optional :: units

    integer :: lu, iu, iv, i, iun
    real*8 :: u, v, th, ph, xl(3)

    errmsg = ""
    iun = iunit
    if (present(units)) iun = units
    lu = fopen_write(file,errstop=.false.)
    if (lu < 0) then
       errmsg = "Error opening the file: " // trim(file)
       return
    end if
    write (lu,'("# u v theta phi x y z r(u,v) mep(u,v)")')
    do iu = 1, res%nu
       do iv = 1, res%nv
          call grid_ray(res%nu,res%nv,res%minv,iu,iv,u,v,th,ph,xl)
          xl = xl * res%rval(iu,iv)

          write (lu,'(99(A," "))') string(u,'e',decimal=8), string(v,'e',decimal=8), &
             string(th,'e',decimal=8), string(ph,'e',decimal=8), &
             (string(xl(i)*dunit0(iun),'e',decimal=8),i=1,3), &
             string(res%rval(iu,iv)*dunit0(iun),'e',decimal=8), string(res%mval(iu,iv),'e',decimal=8)
       end do
       write (lu,*)
    end do
    call fclose(lu)

  end subroutine sigmahole_write_dat

  !> Write a gnuplot script that plots the data file datname (from
  !> sigmahole_write_dat), whose lengths are in the given units
  !> (iunit_bohr or iunit_ang; by default, the output units). Returns a
  !> non-empty errmsg if the file could not be written.
  module subroutine sigmahole_write_gnu(file,datname,errmsg,units)
    use global, only: iunit, iunit_bohr
    use tools_io, only: fopen_write, fclose
    character*(*), intent(in) :: file, datname
    character(len=:), allocatable, intent(out) :: errmsg
    integer, intent(in), optional :: units

    integer :: lu, iun
    character*(:), allocatable :: uname

    errmsg = ""
    iun = iunit
    if (present(units)) iun = units
    lu = fopen_write(file,errstop=.false.)
    if (lu < 0) then
       errmsg = "Error opening the file: " // trim(file)
       return
    end if
    write (lu,'("set terminal wxt size 800,800")')
    write (lu,'("set mapping cartesian")')
    write (lu,'("")')
    write (lu,'("set style line 1 lt 1 lw 1 lc rgb ""#000000""")')
    write (lu,'("set style line 2 lt 1 lw 1 lc rgb ""#000000""")')
    write (lu,'("unset clabel")')
    write (lu,'("")')
    write (lu,'("set palette defined (-0.03 ""red"", 0 ""white"", 0.03 ""blue"")")')
    write (lu,'("")')
    write (lu,'("unset title")')
    write (lu,'("unset key")')
    write (lu,'("")')
    write (lu,'("set view equal xyz")')
    if (iun == iunit_bohr) then
       uname = "bohr"
    else
       uname = "ang"
    end if
    write (lu,'("set xlabel ""x (",A,")""")') uname
    write (lu,'("set ylabel ""y (",A,")""")') uname
    write (lu,'("set zlabel ""z (",A,")""")') uname
    write (lu,'("set view 45")')
    write (lu,'("set pm3d depthorder # interpolate 0,0")')
    write (lu,'("set cbrange [-0.03:0.03]")')
    write (lu,'("")')
    write (lu,'("splot """,A,""" u 5:6:7:9 with pm3d")') datname
    write (lu,'("pause -1")')
    call fclose(lu)

  end subroutine sigmahole_write_gnu

  !> The parts of the isosurface examined in the sigma-hole
  !> calculations res, all of them for the same atom X, as one
  !> triangle mesh: the positions of the vertices (xv, Cartesian,
  !> bohr, as the atoms of the cell), the unit normals at them,
  !> pointing away from X (xn), the vertices of each triangle (idx,
  !> from one) and the MEP at the vertices (val, a.u.). With several
  !> results, the part of each ends where the surface is as near the
  !> axis of another (the continuation of its B-X line) as its own,
  !> so they do not overlap. With maxpts, the part of each has at
  !> most about that many points around its axis and in the polar
  !> angle (a mesh to draw a very fine grid with). Nothing is
  !> allocated if none of the results has a surface.
  module subroutine sigmahole_mesh(res,xv,xn,idx,val,maxpts)
    type(sigmahole_results), intent(in) :: res(:)
    real*8, allocatable, intent(out) :: xv(:,:), xn(:,:), val(:)
    integer, allocatable, intent(out) :: idx(:,:)
    integer, intent(in), optional :: maxpts

    type capmesh
       real*8, allocatable :: xv(:,:), xn(:,:), val(:)
       integer, allocatable :: idx(:,:)
    end type capmesh
    type(capmesh), allocatable :: cm(:)
    real*8, allocatable :: xcut(:,:)
    integer :: k, j, n, nres, nvert, ntri

    ! the part of each of the results, cut by the axes of the others
    nres = size(res,1)
    allocate(cm(nres),xcut(3,max(nres-1,0)))
    nvert = 0
    ntri = 0
    do k = 1, nres
       call cap_mesh(res(k),cm(k)%xv,cm(k)%xn,cm(k)%idx,cm(k)%val,maxpts)
       if (.not.allocated(cm(k)%xv)) cycle
       if (nres > 1) then
          n = 0
          do j = 1, nres
             if (j == k) cycle
             n = n + 1
             xcut(:,n) = res(j)%umat(:,3)
          end do
          call mesh_clip(res(k)%x0,res(k)%umat(:,3),xcut,cm(k)%xv,cm(k)%xn,cm(k)%idx,cm(k)%val)
       end if
       nvert = nvert + size(cm(k)%xv,2)
       ntri = ntri + size(cm(k)%idx,2)
    end do
    if (nvert == 0 .or. ntri == 0) return

    ! all of them, one after another
    allocate(xv(3,nvert),xn(3,nvert),val(nvert),idx(3,ntri))
    nvert = 0
    ntri = 0
    do k = 1, nres
       if (.not.allocated(cm(k)%xv)) cycle
       n = size(cm(k)%xv,2)
       j = size(cm(k)%idx,2)
       xv(:,nvert+1:nvert+n) = cm(k)%xv
       xn(:,nvert+1:nvert+n) = cm(k)%xn
       val(nvert+1:nvert+n) = cm(k)%val
       idx(:,ntri+1:ntri+j) = cm(k)%idx + nvert
       nvert = nvert + n
       ntri = ntri + j
    end do

  end subroutine sigmahole_mesh

  !> Given the results of several calculations for the same atom X,
  !> with different atoms bonded to it, leave each sigma-hole in only
  !> one of them: a maximum of the MEP in the part of the surface
  !> that two of the calculations examined is in both. Two
  !> sigma-holes of different results are the same one if the angle
  !> between them, seen from X, is below that of the refinement of
  !> the maxima or, if one of them could not be refined, the size of
  !> a cell of the grid. The sigma-holes are taken from best to worst
  !> (the refined ones first, and then the nearest the axis of their
  !> own results, the continuation of the B-X line), and one goes
  !> only if it is the same as one that stays.
  module subroutine sigmahole_unique(res)
    use param, only: pi
    type(sigmahole_results), intent(inout) :: res(:)

    integer, parameter :: ipending = 0, ikeep = 1, idrop = 2

    integer :: k, j, i, m, n, nres, mh, kbest, ibest
    real*8, allocatable :: d(:,:,:), sc(:,:), cell(:)
    integer, allocatable :: st(:,:)
    real*8 :: tol
    logical :: better

    nres = size(res,1)
    if (nres < 2) return
    mh = maxval(res%nhole)
    if (mh == 0) return

    ! the directions of the sigma-holes from X, how near the axis of
    ! their results they are (cosine of the angle), and the largest
    ! angle between neighbors in each grid (in the azimuth, and in
    ! the polar angle next to the zenith)
    allocate(d(3,mh,nres),sc(mh,nres),st(mh,nres),cell(nres))
    do k = 1, nres
       cell(k) = max(2d0 * pi / real(max(res(k)%nu-1,1),8),&
          2d0 * sqrt((1d0 - res(k)%minv) / real(max(res(k)%nv-1,1),8)))
       do i = 1, res(k)%nhole
          d(:,i,k) = res(k)%hole(i)%x - res(k)%x0
          d(:,i,k) = d(:,i,k) / max(norm2(d(:,i,k)),1d-40)
          sc(i,k) = dot_product(d(:,i,k),res(k)%umat(:,3))
       end do
    end do

    st = ipending
    do
       ! the best of those pending
       kbest = 0
       ibest = 0
       do k = 1, nres
          do i = 1, res(k)%nhole
             if (st(i,k) /= ipending) cycle
             better = (kbest == 0)
             if (.not.better) then
                if (res(k)%hole(i)%refined .neqv. res(kbest)%hole(ibest)%refined) then
                   better = res(k)%hole(i)%refined
                else
                   better = (sc(i,k) > sc(ibest,kbest))
                end if
             end if
             if (better) then
                kbest = k
                ibest = i
             end if
          end do
       end do
       if (kbest == 0) exit
       st(ibest,kbest) = ikeep

       ! it stays, and those of the other results that are the same go
       do j = 1, nres
          if (j == kbest) cycle
          do m = 1, res(j)%nhole
             if (st(m,j) /= ipending) cycle
             tol = refine_merge
             if (.not.res(kbest)%hole(ibest)%refined .or. .not.res(j)%hole(m)%refined) &
                tol = max(cell(kbest),cell(j))
             if (vecangle(d(:,ibest,kbest),d(:,m,j)) < tol) st(m,j) = idrop
          end do
       end do
    end do

    do k = 1, nres
       n = 0
       do i = 1, res(k)%nhole
          if (st(i,k) /= ikeep) cycle
          n = n + 1
          res(k)%hole(n) = res(k)%hole(i)
       end do
       res(k)%nhole = n
    end do

  end subroutine sigmahole_unique

  !xx! private procedures

  !> Angle between the unit vectors a and b (rad).
  function vecangle(a,b)
    real*8, intent(in) :: a(3), b(3)
    real*8 :: vecangle

    vecangle = acos(min(max(dot_product(a,b),-1d0),1d0))

  end function vecangle

  !> The part of the isosurface examined in a sigma-hole calculation
  !> (res) as a triangle mesh: the positions of the vertices (xv,
  !> Cartesian, bohr, as the atoms of the cell), the unit normals at
  !> them, pointing away from X (xn), the vertices of each triangle
  !> (idx, from one) and the MEP at the vertices (val, a.u.). The
  !> vertices are the grid points of the different rays, one polar
  !> angle after another from the maximum angle, and the zenith, which
  !> is the last. With maxpts, the mesh has at most about that many
  !> points around the axis and in the polar angle: the grid points
  !> in between are skipped evenly. Nothing is allocated if res has
  !> no surface.
  subroutine cap_mesh(res,xv,xn,idx,val,maxpts)
    use tools_math, only: cross
    type(sigmahole_results), intent(in) :: res
    real*8, allocatable, intent(out) :: xv(:,:), xn(:,:), val(:)
    integer, allocatable, intent(out) :: idx(:,:)
    integer, intent(in), optional :: maxpts

    integer :: nup, nvp, nvert, ntri, iu, iv, iug, ivg, iunext, i, k, it, su, sv
    real*8 :: u, v, th, ph, xl(3), fn(3)

    if (.not.allocated(res%rval) .or. .not.allocated(res%mval)) return
    if (res%nu < 4 .or. res%nv < 2) return

    ! the grid points of the mesh: one every su around the axis, nup
    ! in all (without the last u-point, which is the first again), and
    ! one every sv in the polar angle plus the last v, which is the
    ! zenith, nvp in all
    su = 1
    sv = 1
    if (present(maxpts)) then
       su = (res%nu - 2) / max(maxpts,4) + 1
       sv = (res%nv - 2) / max(maxpts,4) + 1
    end if
    nup = (res%nu - 2) / su + 1
    nvp = (res%nv - 2) / sv + 2

    ! the vertices: all the points of the last v are the zenith
    nvert = nup * (nvp - 1) + 1
    allocate(xv(3,nvert),xn(3,nvert),val(nvert))
    do iv = 1, nvp
       ivg = min((iv - 1) * sv + 1,res%nv)
       do iu = 1, merge(1,nup,iv == nvp)
          iug = (iu - 1) * su + 1
          k = (iv - 1) * nup + iu
          call grid_ray(res%nu,res%nv,res%minv,iug,ivg,u,v,th,ph,xl)
          xv(:,k) = res%x0 + res%rval(iug,ivg) * matmul(res%umat,xl)
          val(k) = res%mval(iug,ivg)
       end do
    end do

    ! the triangles: two in each cell of the grid (split as in the
    ! areas of the calculation, cell_triangle), one in the cells that
    ! have the zenith. Seen from outside, their vertices go
    ! counterclockwise.
    ntri = nup * (2 * (nvp - 2) + 1)
    allocate(idx(3,ntri))
    it = 0
    do iv = 1, nvp - 1
       k = (iv - 1) * nup
       do iu = 1, nup
          iunext = mod(iu,nup) + 1
          if (iv < nvp - 1) then
             idx(:,it+1) = (/k + iu,k + iunext,k + nup + iunext/)
             idx(:,it+2) = (/k + iu,k + nup + iunext,k + nup + iu/)
             it = it + 2
          else
             idx(:,it+1) = (/k + iu,k + iunext,nvert/)
             it = it + 1
          end if
       end do
    end do

    ! the normals: the sum of those of the triangles of each vertex,
    ! weighted by their area. They point away from X because of the
    ! order of the vertices of the triangles.
    xn = 0d0
    do it = 1, ntri
       fn = cross(xv(:,idx(2,it)) - xv(:,idx(1,it)),xv(:,idx(3,it)) - xv(:,idx(1,it)))
       do i = 1, 3
          xn(:,idx(i,it)) = xn(:,idx(i,it)) + fn
       end do
    end do
    do k = 1, nvert
       xn(:,k) = xn(:,k) / max(norm2(xn(:,k)),1d-40)
    end do

  end subroutine cap_mesh

  !> Cut the triangle mesh of a surface around the point x0 (vertices
  !> xv, normals xn, values val, triangles idx): leave the part whose
  !> direction from x0 is at least as near the unit vector ax as each
  !> of the unit vectors xcut(:,j). The triangles on the far side of
  !> the plane through x0 that is equally near ax and xcut(:,j) are
  !> dropped, and those across it are cut at the plane, with new
  !> vertices on it (position, normal and value interpolated along
  !> the edges). The vertices no triangle uses are removed.
  subroutine mesh_clip(x0,ax,xcut,xv,xn,idx,val)
    real*8, intent(in) :: x0(3), ax(3), xcut(:,:)
    real*8, allocatable, intent(inout) :: xv(:,:), xn(:,:), val(:)
    integer, allocatable, intent(inout) :: idx(:,:)

    integer, parameter :: ikeep = 0, idrop = 1, icut = 2

    integer :: ncut, nv, nt, nv2, nt2, ncuttri, it, i, i2, j, k, np, nq
    real*8, allocatable :: pl(:,:), sd(:,:), xv2(:,:), xn2(:,:), val2(:), p(:,:), q(:,:)
    integer, allocatable :: idx2(:,:), tstat(:), imap(:)
    real*8 :: da, db

    ncut = size(xcut,2)
    nv = size(xv,2)
    nt = size(idx,2)

    ! the planes (the side kept is that of the normal) and the signed
    ! distance of the vertices to them
    allocate(pl(3,ncut),sd(ncut,nv))
    do j = 1, ncut
       pl(:,j) = ax - xcut(:,j)
    end do
    do k = 1, nv
       do j = 1, ncut
          sd(j,k) = dot_product(xv(:,k) - x0,pl(:,j))
       end do
    end do

    ! the triangles: kept whole, dropped, or cut
    allocate(tstat(nt))
    tstat = icut
    ncuttri = 0
    do it = 1, nt
       if (all(sd(:,idx(:,it)) >= 0d0)) then
          tstat(it) = ikeep
       else
          do j = 1, ncut
             if (all(sd(j,idx(:,it)) < 0d0)) tstat(it) = idrop
          end do
       end if
       if (tstat(it) == icut) ncuttri = ncuttri + 1
    end do
    if (all(tstat == ikeep)) return

    ! the new mesh: the old vertices, then those of the triangles that
    ! are cut (a polygon with at most one more vertex per plane, as
    ! triangles around its first vertex)
    nv2 = nv + ncuttri * (3 + ncut)
    allocate(xv2(3,nv2),xn2(3,nv2),val2(nv2))
    allocate(idx2(3,count(tstat == ikeep) + ncuttri * (1 + ncut)))
    allocate(p(7,3 + ncut),q(7,3 + ncut))
    xv2(:,1:nv) = xv
    xn2(:,1:nv) = xn
    val2(1:nv) = val
    nv2 = nv
    nt2 = 0
    do it = 1, nt
       if (tstat(it) == ikeep) then
          nt2 = nt2 + 1
          idx2(:,nt2) = idx(:,it)
       elseif (tstat(it) == icut) then
          np = 3
          do i = 1, 3
             p(1:3,i) = xv(:,idx(i,it))
             p(4:6,i) = xn(:,idx(i,it))
             p(7,i) = val(idx(i,it))
          end do
          do j = 1, ncut
             nq = 0
             do i = 1, np
                i2 = mod(i,np) + 1
                da = dot_product(p(1:3,i) - x0,pl(:,j))
                db = dot_product(p(1:3,i2) - x0,pl(:,j))
                if (da >= 0d0) then
                   nq = nq + 1
                   q(:,nq) = p(:,i)
                end if
                if ((da >= 0d0) .neqv. (db >= 0d0)) then
                   nq = nq + 1
                   q(:,nq) = p(:,i) + (da / (da - db)) * (p(:,i2) - p(:,i))
                end if
             end do
             np = nq
             p(:,1:np) = q(:,1:np)
             if (np < 3) exit
          end do
          if (np < 3) cycle
          do i = 1, np
             xv2(:,nv2+i) = p(1:3,i)
             xn2(:,nv2+i) = p(4:6,i) / max(norm2(p(4:6,i)),1d-40)
             val2(nv2+i) = p(7,i)
          end do
          do i = 2, np - 1
             nt2 = nt2 + 1
             idx2(:,nt2) = (/nv2 + 1,nv2 + i,nv2 + i + 1/)
          end do
          nv2 = nv2 + np
       end if
    end do

    ! leave out the vertices that are not used
    allocate(imap(nv2))
    imap = 0
    do it = 1, nt2
       imap(idx2(:,it)) = 1
    end do
    k = 0
    do i = 1, nv2
       if (imap(i) == 0) cycle
       k = k + 1
       imap(i) = k
       xv2(:,k) = xv2(:,i)
       xn2(:,k) = xn2(:,i)
       val2(k) = val2(i)
    end do
    do it = 1, nt2
       idx2(:,it) = imap(idx2(:,it))
    end do
    xv = xv2(:,1:k)
    xn = xn2(:,1:k)
    val = val2(1:k)
    idx = idx2(:,1:nt2)

  end subroutine mesh_clip

  !> Ray iu,iv of a grid with nu points in the azimuth and nv in the
  !> polar angle, where minv is the value of v at the maximum angle
  !> (see sigmahole_results). Returns the grid coordinates (u,v), the
  !> azimuth (th) and polar angle (ph) in radians, and the unit vector
  !> in the local frame (xl).
  subroutine grid_ray(nu,nv,minv,iu,iv,u,v,th,ph,xl)
    use param, only: pi
    integer, intent(in) :: nu, nv
    real*8, intent(in) :: minv
    integer, intent(in) :: iu, iv
    real*8, intent(out) :: u, v, th, ph, xl(3)

    u = real(iu-1,8) / real(nu-1,8)
    v = (real(iv-1,8) / real(nv-1,8)) * (1-minv) + minv
    ph = acos(2*v-1)
    th = 2*pi*u
    xl(1) = cos(th)*sin(ph)
    xl(2) = sin(th)*sin(ph)
    xl(3) = cos(ph)

  end subroutine grid_ray

end submodule proc
