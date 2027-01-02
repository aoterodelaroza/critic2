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

!> Basic plotting capabilities: contour diagrams, 1d, 2d and 3d representations.
submodule (rhoplot) proc
  implicit none

  !xx! private procedures
  ! subroutine contour(ff,rg,nx,ny,niso,ziso,rootname,dognu,dolabels,hmax,isneg)
  ! subroutine relief(rootname,outfile,zmin,zmax)
  ! subroutine colormap(rootname,outfile,cmopt,rg,dolabels,hmax)
  ! subroutine hallarpuntos(ff,zc,x,y,nx,ny,np,xc,yc,pic,pjc)
  ! subroutine ordenarpuntos(np,xc,yc,pic,pjc,calpha,iso,nline,npt,lptr,xy,liso)
  ! subroutine linea (x,y,n,luw,ziso)
  ! subroutine plotvec(rg,norig,orig,udat)
  ! subroutine wrtpath(p,rg,udat)
  ! subroutine autochk(rg,hmax,scx,scy,ncand,cand,norig,orig)
  ! subroutine add_candidate(ncand,cand,x,typ,nup,ndown,fromlist)
  ! subroutine add_origin(norig,orig,x,around,nup,ndown)
  ! subroutine write_fichlabel(rootname,rg,hmax)
  ! subroutine write_fichgnu(rootname,rg,dolabels,docontour,dograds,isneg)

  !> A candidate to origin of gradient paths in GRDVEC.
  type grdvec_candidate
     real*8 :: x(3) ! position (crystallographic)
     integer :: typ ! type of critical point (signature)
     integer :: nup, ndown ! number of paths up and down (both zero: the default of its type)
     logical :: fromlist ! it comes from the CP list
  end type grdvec_candidate

  !> An origin of gradient paths in GRDVEC.
  type grdvec_origin
     real*8 :: x(3) ! position (crystallographic)
     logical :: around ! the paths start around it on the plot plane (or along its eigenvectors)
     integer :: nup, ndown ! number of paths up and down
  end type grdvec_origin

  real*8, parameter  :: hmax_def = 1d-1 !< default distance to the plane of the labels and origins (bohr)
  real*8, parameter  :: grpcpeps = 1d-2 !< maximum gradient of the critical points entered by the user
  real*8, parameter  :: epsdis = 1d-4 !< tolerance of the limits of the plot region (fraction of its axes)
  real*8, parameter  :: epsf = 1d-5 !< distance cutoff (cryst) for strict tests

contains

  ! Calculate properties at a point or at a set of points given by the user.
  module subroutine rhoplot_point(line)
    use systemmod, only: sy
    use global, only: eval_next, dunit0, iunit
    use arithmetic, only: eval
    use tools_io, only: ferror, faterr, lgetword, equal, getword, &
       isexpression_or_word, uout, string, fopen_read, fclose, getline
    use types, only: scalar_value, realloc
    use param, only: bohrtoa
    character*(*), intent(in) :: line

    type(scalar_value) :: res
    logical :: ok, doall
    integer :: lp, lp2, i, j, ifi, lu
    real*8 :: x0(3), xx(3), rdum, x1, y1, z1
    character(len=:), allocatable :: word, expr, str, errmsg
    integer :: np
    real*8, allocatable :: xp(:,:)

    ! check if the next field is a file
    lp = 1
    word = getword(line,lp)
    if (len_trim(word) == 0) goto 999
    inquire(file=word,exist=ok)

    if (.not.ok) then
       ! read the point
       np = 1
       allocate(xp(3,1))
       lp = 1
       ok = eval_next(xp(1,1),line,lp)
       ok = ok .and. eval_next(xp(2,1),line,lp)
       ok = ok .and. eval_next(xp(3,1),line,lp)
       if (.not. ok) goto 999
    else
       np = 0
       allocate(xp(3,10))
       lu = fopen_read(word)
       do while (getline(lu,str))
          read (str,*,err=998) x1, y1, z1
          np = np + 1
          if (np > size(xp,2)) call realloc(xp,3,2*np)
          xp(1,np) = x1
          xp(2,np) = y1
          xp(3,np) = z1
       end do
       call realloc(xp,3,np)
       call fclose(lu)
    end if

    ! read additional options
    ifi = sy%iref
    doall = .false.
    do while (.true.)
       word = lgetword(line,lp)
       if (equal(word,'all')) then
          doall = .true.
       elseif (equal(word,'field')) then
          lp2 = lp
          word = getword(line,lp)
          ifi = sy%fieldname_to_idx(word)
          if (ifi < 0) then
             lp = lp2
             ok = isexpression_or_word(expr,line,lp)
             if (.not.ok) then
                call ferror('rhoplot_point','wrong FIELD in POINT',faterr,line,syntax=.true.)
                return
             end if
          else
             if (.not.sy%goodfield(ifi)) then
                call ferror('rhoplot_point','field not allocated',faterr,line,syntax=.true.)
                return
             end if
          end if
       elseif(len_trim(word) < 1) then
          exit
       else
          call ferror('rhoplot_point','Unknown keyword in POINT',faterr,line,syntax=.true.)
          return
       end if
    end do

    do i = 1, np
       x0 = xp(:,i)
       write (uout,'("* POINT ",3(A,"  "))') (string(x0(j),'f',decimal=7),j=1,3)
       if (.not.sy%c%ismolecule) then
          xx = sy%c%x2c(x0)
          write (uout,'("  Coordinates (bohr): ",3(A,"  "))') (string(xx(j),'f',decimal=7),j=1,3)
          write (uout,'("  Coordinates (ang): ",3(A,"  "))') (string(xx(j)*bohrtoa,'f',decimal=7),j=1,3)
       else
          write (uout,'("  Coordinates (ang): ",3(A,"  "))') (string(x0(j),'f',decimal=7),j=1,3)
          xx = x0 / dunit0(iunit) - sy%c%molx0
          x0 = sy%c%c2x(xx)
       endif
       if (ifi > -1) then
          write (uout,'("+ Field: ",A)') string(ifi)
          call sy%propty(ifi,x0,res,.false.,doall)
       else
          rdum = sy%eval(expr,errmsg,xx)
          if (len_trim(errmsg) > 0) then
             call ferror('critic','error in expression ' // trim(expr) // ': ' // errmsg,faterr,line,syntax=.true.)
             return
          end if
          write (uout,'("  Expression (",A,"): ",A)') string(expr), string(rdum,'e',decimal=9)
       endif
       write (uout,*)
    end do

    return

998 continue
    call ferror('critic','error reading file in POINT keyword',faterr,line,syntax=.true.)
    return
999 continue
    call ferror('critic','wrong syntax in POINT keyword',faterr,line,syntax=.true.)
    return

  end subroutine rhoplot_point

  ! Calculate properties on a line
  module subroutine rhoplot_line(line)
    use systemmod, only: sy
    use global, only: eval_next, dunit0, iunit
    use tools_io, only: ferror, faterr, lgetword, equal, getword, equal,&
       isexpression_or_word, fopen_write, uout, string, fclose
    character*(*), intent(in) :: line

    integer :: lp, lp2, nti, id, luout, np
    real*8 :: x0(3), x1(3), xp(3), dist, xout(3)
    character(len=:), allocatable :: word, outfile, prop, expr, errmsg
    logical :: ok
    integer :: i, j
    real*8, allocatable :: rhoout(:), lapout(:)

    ! read the points
    lp = 1
    ok = eval_next(x0(1),line,lp)
    ok = ok .and. eval_next(x0(2),line,lp)
    ok = ok .and. eval_next(x0(3),line,lp)
    ok = ok .and. eval_next(x1(1),line,lp)
    ok = ok .and. eval_next(x1(2),line,lp)
    ok = ok .and. eval_next(x1(3),line,lp)
    ok = ok .and. eval_next(np,line,lp)
    if (.not. ok) then
       call ferror('rhoplot_line','wrong syntax in LINE',faterr,line,syntax=.true.)
       return
    end if

    ! at least two points
    np = max(np,2)

    ! read additional options
    nti = 0
    prop = ""
    id = sy%iref
    outfile = ""
    do while (.true.)
       word = lgetword(line,lp)
       if (equal(word,'file')) then
          outfile = getword(line,lp)
          if (len_trim(outfile) < 1) then
             call ferror('rhoplot_line','file name not found',faterr,line,syntax=.true.)
             return
          end if
       else if (equal(word,'field')) then
          lp2 = lp
          word = getword(line,lp)
          id = sy%fieldname_to_idx(word)
          if (id < 0) then
             lp = lp2
             ok = isexpression_or_word(expr,line,lp)
             if (.not.ok) then
                call ferror('rhoplot_line','wrong FIELD in LINE',faterr,line,syntax=.true.)
                return
             end if
          else
             if (.not.sy%goodfield(id)) then
                call ferror('rhoplot_line','field not allocated',faterr,line,syntax=.true.)
                return
             end if
          end if
       elseif (equal(word,'gx')) then
          nti = 1
          prop = word
       else if (equal(word,'gy')) then
          nti = 2
          prop = word
       else if (equal(word,'gz')) then
          nti = 3
          prop = word
       else if (equal(word,'gmod')) then
          nti = 4
          prop = word
       else if (equal(word,'hxx')) then
          nti = 5
          prop = word
       else if (equal(word,'hxy') .or. equal(word,'hyx')) then
          nti = 6
          prop = word
       else if (equal(word,'hxz') .or. equal(word,'hzx')) then
          nti = 7
          prop = word
       else if (equal(word,'hyy')) then
          nti = 8
          prop = word
       else if (equal(word,'hyz') .or. equal(word,'hzy')) then
          nti = 9
          prop = word
       else if (equal(word,'hzz')) then
          nti = 10
          prop = word
       else if (equal(word,'lap')) then
          nti = 11
          prop = word
       else if (len_trim(word) > 0) then
          call ferror('rhoplot_line','Unknown keyword in LINE',faterr,line,syntax=.true.)
          return
       else
          exit
       end if
    end do

    ! open the output
    if (len_trim(outfile) > 0) then
       luout = fopen_write(outfile)
    else
       luout = uout
       write (uout,'("* LINE ")')
    end if

    ! header
    write (luout,'("# Field values (f) along a line (d = distance).")')
    write (luout,'("# ",4a15,1p,2a20,0p)') "x","y","z","d","f",string(prop)

    ! calculate the line
    if (.not.sy%c%ismolecule) then
       x0 = sy%c%x2c(x0)
       x1 = sy%c%x2c(x1)
    else
       x0 = x0 / dunit0(iunit) - sy%c%molx0
       x1 = x1 / dunit0(iunit) - sy%c%molx0
    endif
    allocate(rhoout(np),lapout(np))
    if (.not.allocated(expr)) expr = ""
    call rhoplot_line_values(sy,x0,x1,np,id,expr,nti,rhoout,lapout,errmsg)
    if (len_trim(errmsg) > 0) &
       call ferror('rhoplot_line',errmsg,faterr)

    ! write the line to output
    do i = 1, np
       xp = x0 + (x1 - x0) * real(i-1,8) / real(np-1,8)
       dist = norm2(xp-x0) * dunit0(iunit)
       if (.not.sy%c%ismolecule) then
          xout = sy%c%c2x(xp)
       else
          xout = (xp + sy%c%molx0) * dunit0(iunit)
       end if
       if (nti == 0) then
          write (luout,'(99(" ",A))') (string(xout(j),'f',18,13),j=1,3),&
             string(dist,'f',18,13), string(rhoout(i),'e',20,13)
       else
          write (luout,'(99(" ",A))') (string(xout(j),'f',18,13),j=1,3),&
             string(dist,'f',18,13), string(rhoout(i),'e',20,13),&
             string(lapout(i),'e',20,13)
       end if
    end do
    write (luout,*)
    if (len_trim(outfile) > 0) then
       call fclose(luout)
       write (uout,'("* LINE written to file: ",A/)') string(outfile)
    end if

    ! clean up
    deallocate(rhoout,lapout)

  end subroutine rhoplot_line

  !> The field request that evaluates property nti of a field: the
  !> value (0), a first derivative (1 to 4: the gradient components and
  !> its norm) or a second derivative (the rest; as in LINE, PLANE and
  !> CUBE).
  pure module function rhoplot_nti_request(nti) result(request)
    use types, only: field_evaluation_avail
    integer, intent(in) :: nti
    type(field_evaluation_avail) :: request

    if (nti == 0) then
       call request%field_only()
    elseif (nti >= 1 .and. nti <= 4) then
       call request%field_nder1()
    else
       call request%field_nder2()
    end if

  end function rhoplot_nti_request

  !> The property nti of the field evaluated in res: 0 = f, 1-3 =
  !> gradient components, 4 = gradient norm, 5-10 = Hessian xx, xy,
  !> xz, yy, yz, zz, 11 = Laplacian; zero for any other nti.
  pure module function rhoplot_nti_value(res,nti) result(v)
    use types, only: scalar_value
    type(scalar_value), intent(in) :: res
    integer, intent(in) :: nti
    real*8 :: v

    select case(nti)
    case (0)
       v = res%f
    case (1)
       v = res%gf(1)
    case (2)
       v = res%gf(2)
    case (3)
       v = res%gf(3)
    case (4)
       v = res%gfmod
    case (5)
       v = res%hf(1,1)
    case (6)
       v = res%hf(1,2)
    case (7)
       v = res%hf(1,3)
    case (8)
       v = res%hf(2,2)
    case (9)
       v = res%hf(2,3)
    case (10)
       v = res%hf(3,3)
    case (11)
       v = res%del2f
    case default
       v = 0d0
    end select

  end function rhoplot_nti_value

  !> Calculate the values of a field along the line from x0 to x1
  !> (Cartesian, bohr, cell frame of system s) at np points. If id
  !> >= 0, use field id and return its value in f and the property
  !> nti in g (0 = f, 1-3 = gradient components, 4 = gradient norm,
  !> 5-10 = Hessian xx, xy, xz, yy, yz, zz, 11 = Laplacian);
  !> otherwise, evaluate the expression expr and return its value in
  !> both f and g. Returns a non-empty errmsg if the evaluation
  !> failed.
  module subroutine rhoplot_line_values(s,x0,x1,np,id,expr,nti,f,g,errmsg)
    use systemmod, only: system
    use types, only: scalar_value, vstring, field_evaluation_avail
    type(system), intent(inout) :: s
    real*8, intent(in) :: x0(3), x1(3)
    integer, intent(in) :: np, id, nti
    character*(*), intent(in) :: expr
    real*8, intent(out) :: f(np), g(np)
    character(len=:), allocatable, intent(out) :: errmsg

    integer :: i
    real*8 :: xp(3), rhopt, lappt
    type(scalar_value) :: res
    type(vstring) :: lerrs
    type(field_evaluation_avail) :: request
    character(len=:), allocatable :: lerrmsg

    request = rhoplot_nti_request(nti)

    ! calculate the line; the private error string is in a vstring:
    ! gfortran mishandles private deferred-length character variables
    lerrmsg = ""
    f = 0d0
    g = 0d0
    !$omp parallel do private(xp,res,rhopt,lappt,lerrs) schedule(dynamic)
    do i=1,np
       xp = x0 + (x1 - x0) * real(i-1,8) / real(max(np-1,1),8)
       lerrs%s = ""
       if (id >= 0) then
          call s%f(id)%grd(xp,request,res,periodic=.not.s%c%ismolecule)

          rhopt = res%f
          lappt = rhoplot_nti_value(res,nti)
       else
          rhopt = s%eval(expr,lerrs%s,xp)
          lappt = rhopt
       end if

       f(i) = rhopt
       g(i) = lappt
       if (len_trim(lerrs%s) > 0) then
          !$omp critical (iowrite)
          lerrmsg = lerrs%s
          !$omp end critical (iowrite)
       end if
    enddo
    !$omp end parallel do
    errmsg = lerrmsg

  end subroutine rhoplot_line_values

  ! Calculate properties on a 3d cube
  module subroutine rhoplot_cube(line)
    use systemmod, only: sy
    use crystalmod, only: crystal
    use global, only: eval_next, dunit0, iunit, fileroot, abort_requested
    use tools_io, only: lgetword, faterr, ferror, equal, getword, &
       isexpression_or_word, uout, string, isinteger
    use param, only: eye
    character*(*), intent(in) :: line

    integer :: lp, nti, id, nn(3)
    real*8 :: x0(3), x1(3), x00(3,3)
    real*8 :: rgr, xd(3,3)
    integer :: lp2
    character(len=:), allocatable :: word, outfile, expr, errmsg
    logical :: ok, doortho
    integer :: i, ibnd, ik, inr(3), ispin, ipart
    real*8, allocatable :: lf(:,:,:)
    logical :: dogrid, useexpr, doheader, iscell
    integer :: outform, ishift(3), dopsi
    integer :: ia(3), na(3)
    logical :: iused(3)
    type(crystal), pointer :: cr
    type(crystal), target :: nc

    integer, parameter :: nti_none = 0
    integer, parameter :: nti_f = 1
    integer, parameter :: nti_gx = 2
    integer, parameter :: nti_gy = 3
    integer, parameter :: nti_gz = 4
    integer, parameter :: nti_gmod = 5
    integer, parameter :: nti_hxx = 6
    integer, parameter :: nti_hxy = 7
    integer, parameter :: nti_hxz = 8
    integer, parameter :: nti_hyy = 9
    integer, parameter :: nti_hyz = 10
    integer, parameter :: nti_hzz = 11
    integer, parameter :: nti_lap = 12
    integer, parameter :: nti_real = 13
    integer, parameter :: nti_imag = 14
    integer, parameter :: nti_abs = 15

    ! read the points
    doortho = .false.
    lp = 1
    lp2 = 1
    dogrid = .false.
    dopsi = cubepsi_none
    doheader = .false.
    iscell = .false.
    word = lgetword(line,lp)
    ok = eval_next(x0(1),word,lp2)
    if (ok) then
       ! read initial and final points
       ok = ok .and. eval_next(x0(2),line,lp)
       ok = ok .and. eval_next(x0(3),line,lp)
       ok = ok .and. eval_next(x1(1),line,lp)
       ok = ok .and. eval_next(x1(2),line,lp)
       ok = ok .and. eval_next(x1(3),line,lp)
       if (.not. ok) then
          call ferror('rhoplot_cube','wrong CUBE syntax',faterr,line,syntax=.true.)
          return
       end if

       ! If it is a molecule, that was Cartesian
       if (sy%c%ismolecule) then
          x0 = sy%c%c2x(x0 / dunit0(iunit) - sy%c%molx0)
          x1 = sy%c%c2x(x1 / dunit0(iunit) - sy%c%molx0)
       endif

       ! cubic cube
       xd = 0d0
       do i = 1, 3
          xd(i,i) = x1(i) - x0(i)
       end do
    elseif (equal(word,'cell')) then
       ! whole cell, maybe non-cubic
       iscell = .true.
       xd = eye
       x0 = 0d0
    elseif (equal(word,'grid')) then
       dogrid = .true.
       xd = eye
       x0 = 0d0
    elseif (equal(word,'mlwf').or.equal(word,'wannier').or.equal(word,'unk').or.equal(word,'psink')) then
       dogrid = .true.
       inr = 0
       if (equal(word,'mlwf')) then
          dopsi = cubepsi_mlwf
       elseif (equal(word,'unk')) then
          dopsi = cubepsi_unk
       elseif (equal(word,'psink')) then
          dopsi = cubepsi_psink
       else
          dopsi = cubepsi_wannier
       end if
       ok = isinteger(ibnd,line,lp)
       if (dopsi == cubepsi_unk.or.dopsi == cubepsi_psink) then
          ok = ok .and. isinteger(ik,line,lp)
       end if
       if (dopsi /= cubepsi_unk) then
          ok = ok .and. isinteger(inr(1),line,lp)
          ok = ok .and. isinteger(inr(2),line,lp)
          ok = ok .and. isinteger(inr(3),line,lp)
       end if
       if (.not. ok) then
          call ferror('rhoplot_cube','wrong MLWF/WANNIER/UNK/PSINK syntax',faterr,line,syntax=.true.)
          return
       end if
       xd = eye
       x0 = 0d0
       ispin = 1
    else
       call ferror('rhoplot_cube','wrong CUBE syntax',faterr,line,syntax=.true.)
       return
    endif

    if (.not.dogrid) then
       ! read number of points or grid resolution
       lp2 = lp
       ok = eval_next(nn(1),line,lp)
       ok = ok .and. eval_next(nn(2),line,lp)
       ok = ok .and. eval_next(nn(3),line,lp)
       if (.not. ok) then
          lp = lp2
          ok = eval_next(rgr,line,lp)
          if (.not. ok) then
             call ferror('rhoplot_cube','wrong CUBE syntax',faterr,line,syntax=.true.)
             return
          end if
          rgr = rgr / dunit0(iunit)
          ! calculate the axis lengths to convert resolution into number of points
          do i = 1, 3
             nn(i) = nint(norm2(sy%c%x2c(xd(:,i))) / rgr) + 1
          end do
       else
          do i = 1, 3
             nn(i) = max(nn(i),2)
          end do
       end if
    end if

    ! the crystal pointer defaults to the current structure
    cr => sy%c

    ! read additional options
    ishift = 0
    nti = nti_none
    id = sy%iref
    useexpr = .false.
    expr = ""
    outform = cubefmt_cube
    outfile = trim(fileroot) // ".cube"
    ia = -1
    na = -1
    do while (.true.)
       word = lgetword(line,lp)
       if (equal(word,'file')) then
          outfile = getword(line,lp)
          if (len_trim(outfile) < 1) then
             call ferror('rhoplot_cube','file name not found',faterr,line,syntax=.true.)
             return
          end if
          outform = rhoplot_cube_outform(outfile)
       else if (equal(word,'field')) then
          lp2 = lp
          word = getword(line,lp)
          id = sy%fieldname_to_idx(word)
          if (id < 0) then
             lp = lp2
             ok = isexpression_or_word(expr,line,lp)
             useexpr = .true.
             if (.not.ok) then
                call ferror('rhoplot_cube','wrong FIELD in CUBE',faterr,line,syntax=.true.)
                return
             end if
          else
             if (.not.sy%goodfield(id)) then
                call ferror('rhoplot_cube','field not allocated',faterr,line,syntax=.true.)
                return
             end if
          end if
       else if (equal(word,'header')) then
          doheader = .true.
       else if (equal(word,'spin')) then
          ok = isinteger(ispin,line,lp)
          if (.not.ok) then
             call ferror('rhoplot_cube','wrong SPIN keyword in CUBE',faterr,line,syntax=.true.)
             return
          end if
          if (ispin < 1 .or. ispin > 2) then
             call ferror('rhoplot_cube','SPIN keyword in CUBE must be either 1 or 2',faterr,line,syntax=.true.)
             return
          end if
       else if (equal(word,'f')) then
          nti = nti_f
       elseif (equal(word,'gx')) then
          nti = nti_gx
       else if (equal(word,'gy')) then
          nti = nti_gy
       else if (equal(word,'gz')) then
          nti = nti_gz
       else if (equal(word,'gmod')) then
          nti = nti_gmod
       else if (equal(word,'hxx')) then
          nti = nti_hxx
       else if (equal(word,'hxy') .or. equal(word,'hyx')) then
          nti = nti_hxy
       else if (equal(word,'hxz') .or. equal(word,'hzx')) then
          nti = nti_hxz
       else if (equal(word,'hyy')) then
          nti = nti_hyy
       else if (equal(word,'hyz') .or. equal(word,'hzy')) then
          nti = nti_hyz
       else if (equal(word,'hzz')) then
          nti = nti_hzz
       else if (equal(word,'lap')) then
          nti = nti_lap
       else if (equal(word,'real')) then
          nti = nti_real
       else if (equal(word,'imag')) then
          nti = nti_imag
       else if (equal(word,'abs')) then
          nti = nti_abs
       else if (equal(word,'shift')) then
          if (.not.dogrid) then
             call ferror('rhoplot_cube','SHIFT can only be used with the GRID option in CUBE',faterr,line,syntax=.true.)
             return
          end if
          ok = isinteger(ishift(1),line,lp)
          ok = ok .and. isinteger(ishift(2),line,lp)
          ok = ok .and. isinteger(ishift(3),line,lp)
       else if (equal(word,'ortho')) then
          doortho = .true.
       else if (equal(word,'newcell')) then
          iused = .false.
          do i = 1, 3
             word = lgetword(line,lp)
             if (equal(word,'a')) then
                ia(i) = 1
             elseif (equal(word,'b')) then
                ia(i) = 2
             elseif (equal(word,'c')) then
                ia(i) = 3
             else
                call ferror('rhoplot_cube','error in axes passed to NEWCELL option',faterr,line,syntax=.true.)
                return
             end if
             if (iused(ia(i))) then
                call ferror('rhoplot_cube','repeated axes in NEWCELL option',faterr,line,syntax=.true.)
                return
             end if
             iused(ia(i)) = .true.

             ok = isinteger(na(i),line,lp)
             if (.not.ok) then
                call ferror('rhoplot_cube','error reading axis repetition in NEWCELL',faterr,line,syntax=.true.)
                return
             end if
             if (na(i) < 1) then
                call ferror('rhoplot_cube','error reading axis repetition in NEWCELL',faterr,line,syntax=.true.)
                return
             end if
          end do

          ! build the corresponding supercell
          x00 = 0d0
          do i = 1, 3
             x00(ia(i),i) = na(i)
          end do
          nc = sy%c
          call nc%newcell(x00,noenv=.true.,errmsg=errmsg)
          if (len_trim(errmsg) > 0) then
             call ferror('rhoplot_cube',errmsg,faterr,line,syntax=.true.)
             return
          end if
          cr => nc
       else if (len_trim(word) > 0) then
          call ferror('rhoplot_cube','Unknown keyword in CUBE',faterr,line,syntax=.true.)
          return
       else
          exit
       end if
    end do

    ! the wavefunction keywords take only REAL, IMAG, and ABS, and
    ! only they do
    if (dopsi /= cubepsi_none) then
       if (nti /= nti_none .and. nti < nti_real) then
          call ferror('rhoplot_cube','MLWF/WANNIER/UNK/PSINK in CUBE accept only REAL, IMAG, or ABS',&
             faterr,line,syntax=.true.)
          return
       end if
    elseif (nti >= nti_real) then
       call ferror('rhoplot_cube','REAL, IMAG, and ABS in CUBE require MLWF, WANNIER, UNK, or PSINK',&
          faterr,line,syntax=.true.)
       return
    end if

    ! calculate the distances
    x0 = cr%x2c(x0)
    do i = 1, 3
       xd(:,i) = cr%x2c(xd(:,i))
    end do

    ! re-do the lattice vectors if orthogonal vectors were requested
    if (doortho) then
       x1 = x0 + xd(:,1) + xd(:,2) + xd(:,3)
       xd = 0d0
       do i = 1, 3
          xd(i,i) = x1(i) - x0(i)
       end do
    end if

    ! step sizes and various checks
    if (dogrid) then
       errmsg = rhoplot_cube_gridcheck(sy,id,dopsi,ibnd,any(na > 0))
       if (len(errmsg) > 0) then
          call ferror('rhoplot_cube',errmsg,faterr,syntax=.true.)
          return
       end if
       nn = sy%f(id)%grid%n
    else
       if (any(na > 0)) then
          call ferror('rhoplot_cube','NEWCELL can only be used with GRID',faterr,syntax=.true.)
          return
       end if
    end if

    ! convert to one-step vectors in each direction
    if (any(na > 0)) then
       do i = 1, 3
          xd(:,i) = xd(:,i) / real(nn(ia(i)) * na(i),8)
       end do
    else
       do i = 1, 3
          xd(:,i) = xd(:,i) / real(nn(i),8)
       end do
    end if

    ! write cube header
    write (uout,'("* CUBE written to file: ",A/)') string(outfile)
    if (doheader) then
       call rhoplot_cube_write(cr,outform,lf,outfile,.true.,xd,x0,ishift,errmsg)
       if (len(errmsg) > 0) call ferror("rhoplot_cube",errmsg,faterr)
       return
    end if

    ! calculate properties
    if (dogrid) then
       if (nti == nti_real) then
          ipart = cubepart_real
       elseif (nti == nti_imag) then
          ipart = cubepart_imag
       else
          ipart = cubepart_abs
       end if
       call rhoplot_cube_gridvalues(sy,id,ia,na,dopsi,ibnd,ik,inr,ispin,ipart,lf)
    else
       ! the kernel numbers the properties from 0 (f): nti_f - 1
       if (useexpr) id = -1
       call rhoplot_cube_values(sy,x0,xd,nn,id,expr,max(nti-1,0),iscell.and..not.doortho,lf,errmsg)
       if (len_trim(errmsg) > 0) &
          call ferror('rhoplot_cube',errmsg,faterr)
    end if
    if (abort_requested) then
       write (uout,'("+ The calculation was cancelled: no file was written."/)')
       return
    end if

    ! cube body
    call rhoplot_cube_write(cr,outform,lf,outfile,.false.,xd,x0,ishift,errmsg)

  end subroutine rhoplot_cube

  !> Calculate the values of a field on the points x0 + ix*xd(:,1) +
  !> iy*xd(:,2) + iz*xd(:,3), ix = 0..nn(1)-1, ..., of a cube
  !> (Cartesian, bohr, cell frame of system s) in lf(nn(1),nn(2),nn(3)).
  !> If id >= 0, use field id and its property nti (0 = f, 1-3 =
  !> gradient components, 4 = gradient norm, 5-10 = Hessian xx, xy,
  !> xz, yy, yz, zz, 11 = Laplacian); otherwise, evaluate the
  !> expression expr. If oncell, the points are the nodes of a grid
  !> on the whole cell, and an expression of grid fields is evaluated
  !> on the grids directly. Returns a non-empty errmsg if the
  !> evaluation failed. Reports the progress by lines and stops when
  !> an abort is requested (lf is then incomplete).
  module subroutine rhoplot_cube_values(s,x0,xd,nn,id,expr,nti,oncell,lf,errmsg)
    use systemmod, only: system
    use grid3mod, only: grid3
    use global, only: abort_poll, progress_start, progress_step
    use types, only: scalar_value, vstring, field_evaluation_avail
    use iso_c_binding, only: c_loc
    type(system), intent(inout), target :: s
    real*8, intent(in) :: x0(3), xd(3,3)
    integer, intent(in) :: nn(3), id, nti
    character*(*), intent(in) :: expr
    logical, intent(in) :: oncell
    real*8, allocatable, intent(inout) :: lf(:,:,:)
    character(len=:), allocatable, intent(out) :: errmsg

    integer :: ix, iy, iz
    real*8 :: xp(3), lappt
    type(scalar_value) :: res
    type(vstring) :: lerrs
    type(field_evaluation_avail) :: request
    type(grid3) :: faux
    character(len=:), allocatable :: lerrmsg

    errmsg = ""
    if (allocated(lf)) deallocate(lf)
    allocate(lf(nn(1),nn(2),nn(3)))

    ! an expression of grid fields on the whole cell is evaluated on
    ! the grids directly
    if (id < 0 .and. oncell) then
       call faux%new_eval(c_loc(s),c_loc(s%c),nn,expr,s%c%m_x2c)
       if (faux%isinit) then
          lf = faux%f
          call faux%end()
          return
       end if
    end if

    request = rhoplot_nti_request(nti)

    ! calculate the cube; the private error string is in a vstring:
    ! gfortran mishandles private deferred-length character variables
    lerrmsg = ""
    call progress_start(nn(3)*nn(2),"lines")
    !$omp parallel do private(xp,res,lappt,lerrs,ix,iy) schedule(dynamic)
    do iz = 0, nn(3)-1
       do iy = 0, nn(2)-1
          if (abort_poll()) cycle
          do ix = 0, nn(1)-1
             xp = x0 + real(ix,8) * xd(:,1) + real(iy,8) * xd(:,2) &
                + real(iz,8) * xd(:,3)
             lerrs%s = ""
             if (id >= 0) then
                call s%f(id)%grd(xp,request,res,periodic=.not.s%c%ismolecule)
                lappt = rhoplot_nti_value(res,nti)
             else
                lappt = s%eval(expr,lerrs%s,xp)
             end if
             lf(ix+1,iy+1,iz+1) = lappt
             if (len_trim(lerrs%s) > 0) then
                !$omp critical (fieldwrite)
                lerrmsg = lerrs%s
                !$omp end critical (fieldwrite)
             end if
          end do
          call progress_step()
       end do
    end do
    !$omp end parallel do
    errmsg = lerrmsg

  end subroutine rhoplot_cube_values

  !> Check that the nodes of field id of system s can be written as a
  !> cube: the field is a grid and, for a wavefunction (ipsi /=
  !> cubepsi_none, band ibnd), a periodic QE grid with the right
  !> files. supercell: the grid is to be repeated in a supercell.
  !> Returns the reason if it cannot, an empty string otherwise.
  module function rhoplot_cube_gridcheck(s,id,ipsi,ibnd,supercell) result(errmsg)
    use systemmod, only: system
    use fieldmod, only: type_grid
    type(system), intent(in) :: s
    integer, intent(in) :: id, ipsi, ibnd
    logical, intent(in) :: supercell
    character(len=:), allocatable :: errmsg

    logical :: ok

    errmsg = ""
    ok = (id > -1)
    if (ok) ok = ok .and. s%f(id)%type == type_grid .and. allocated(s%f(id)%grid)
    if (.not.ok) then
       errmsg = 'CUBE GRID/MLWF/... can only be used with grid fields'
       return
    end if
    if (ipsi /= cubepsi_none) then
       if (.not.s%f(id)%grid%isqe) then
          errmsg = 'CUBE MLWF/WANNIER/... requires a QE wavefunction file (pwc)'
       elseif (ipsi == cubepsi_mlwf.and..not.s%f(id)%grid%iswan) then
          errmsg = 'CUBE MLWF requires a wannier90 checkpoint file (chk)'
       elseif (ibnd < 1 .or. ibnd > s%f(id)%grid%qe%nbnd) then
          errmsg = 'CUBE MLWF/WANNIER/...: incorrect band number'
       end if
       if (len(errmsg) > 0) return
    end if
    if (s%f(id)%grid%partial) then
       errmsg = 'CUBE MLWF/WANNIER/...: cannot be used with non-periodic grids'
    elseif (supercell .and. ipsi /= cubepsi_none) then
       errmsg = 'MLWF/WANNIER/...: incompatible with NEWCELL'
    end if

  end function rhoplot_cube_gridcheck

  !> Return in f the nodes of grid field id of system s (checked with
  !> rhoplot_cube_gridcheck). If na(1) > 0, the grid is repeated
  !> na(i) times along the cell axis ia(i) (i = 1..3, a permutation),
  !> as in CUBE GRID NEWCELL. If the field has a core augmentation,
  !> the core density is added (an abort stops it: f is then
  !> incomplete). If ipsi /= cubepsi_none, f is instead the part ipart
  !> (cubepart_*) of the wavefunction: band ibnd, k-point ik (UNK and
  !> PSINK), spin ispin, and lattice translation inr (all but UNK).
  module subroutine rhoplot_cube_gridvalues(s,id,ia,na,ipsi,ibnd,ik,inr,ispin,ipart,f)
    use systemmod, only: system
    use global, only: abort_requested
    type(system), intent(inout) :: s
    integer, intent(in) :: id, ia(3), na(3), ipsi, ibnd, ik, inr(3), ispin, ipart
    real*8, allocatable, intent(inout) :: f(:,:,:)

    integer :: i1, i2, i3, j, k, nn(3)
    real*8, allocatable :: ff(:,:,:), ff2(:,:,:)
    complex*16, allocatable :: caux(:,:,:)

    if (allocated(f)) deallocate(f)
    nn = s%f(id)%grid%n
    if (ipsi == cubepsi_none) then
       if (na(1) > 0) then
          ! GRID keyword, with NEWCELL -> rearrange grid
          allocate(ff2(nn(ia(1)),nn(ia(2)),nn(ia(3))))
          do k = 1, nn(3)
             do j = 1, nn(2)
                if (ia(2) == 1 .and. ia(3) == 2) then     ! ia(1) == 3
                   ff2(k,:,j) = s%f(id)%grid%f(:,j,k)
                elseif (ia(2) == 1 .and. ia(3) == 3) then ! ia(1) == 2
                   ff2(j,:,k) = s%f(id)%grid%f(:,j,k)
                elseif (ia(2) == 2 .and. ia(3) == 1) then ! ia(1) == 3
                   ff2(k,j,:) = s%f(id)%grid%f(:,j,k)
                elseif (ia(2) == 2 .and. ia(3) == 3) then ! ia(1) == 1
                   ff2(:,j,k) = s%f(id)%grid%f(:,j,k)
                elseif (ia(2) == 3 .and. ia(3) == 1) then ! ia(1) == 2
                   ff2(j,k,:) = s%f(id)%grid%f(:,j,k)
                elseif (ia(2) == 3 .and. ia(3) == 2) then ! ia(1) == 1
                   ff2(:,k,j) = s%f(id)%grid%f(:,j,k)
                end if
             end do
          end do

          ! multiply rearranged grid
          allocate(f(na(1)*nn(ia(1)),na(2)*nn(ia(2)),na(3)*nn(ia(3))))
          do i1 = 1, na(1)
             do i2 = 1, na(2)
                do i3 = 1, na(3)
                   f((i1-1)*nn(ia(1))+1:i1*nn(ia(1)),(i2-1)*nn(ia(2))+1:i2*nn(ia(2)),&
                      (i3-1)*nn(ia(3))+1:i3*nn(ia(3))) = ff2
                end do
             end do
          end do
       else
          ! GRID keyword, current cell
          f = s%f(id)%grid%f
          if (s%f(id)%usecore) then
             call s%c%promolecular_array3(ff,nn,s%f(id)%zpsp)
             if (abort_requested) return
             f = f + ff
          end if
       end if
    else
       allocate(caux(nn(1),nn(2),nn(3)))
       if (ipsi == cubepsi_mlwf .or. ipsi == cubepsi_wannier) then
          ! MLWF and WANNIER keywords
          call s%f(id)%grid%get_qe_wnr_standalone(s%f(id)%c%omega,ibnd,ispin,inr,(ipsi == cubepsi_mlwf),caux)
       else
          ! UNK and PSINK keyword
          call s%f(id)%grid%get_qe_psink_standalone(s%f(id)%c%omega,ibnd,ik,ispin,(ipsi == cubepsi_psink),inr,caux)
       end if
       if (ipart == cubepart_real) then
          f = real(caux,8)
       elseif (ipart == cubepart_imag) then
          f = aimag(caux)
       else
          f = abs(caux)
       end if
    end if

  end subroutine rhoplot_cube_gridvalues

  !> Write the values f of a cube with origin x0 and step vectors xd
  !> (Cartesian, bohr, cell frame of crystal cr) to file, in format
  !> outform (cubefmt_*). The VASP and XSF formats take no origin or
  !> steps: they are for grids on the whole cell. If header, write
  !> only the header (f may be unallocated). ishift shifts the nodes
  !> of a text cube. Returns a non-empty errmsg if the file cannot be
  !> written.
  module subroutine rhoplot_cube_write(cr,outform,f,file,header,xd,x0,ishift,errmsg)
    use crystalmod, only: crystal
    type(crystal), intent(in) :: cr
    integer, intent(in) :: outform
    real*8, allocatable, intent(in) :: f(:,:,:)
    character*(*), intent(in) :: file
    logical, intent(in) :: header
    real*8, intent(in) :: xd(3,3), x0(3)
    integer, intent(in) :: ishift(3)
    character(len=:), allocatable, intent(out) :: errmsg

    errmsg = ""
    if (outform == cubefmt_bincube) then
       if (header) then
          errmsg = "BINCUBE format is incompatible with HEADER"
       else
          call cr%writegrid_cube(f,file,.false.,.true.,xd,x0+cr%molx0)
       end if
    elseif (outform == cubefmt_cube) then
       if (header) then
          call cr%writegrid_cube(f,file,.true.,.false.,xd,x0+cr%molx0)
       else
          call cr%writegrid_cube(f,file,.false.,.false.,xd,x0+cr%molx0,ishift0=ishift)
       end if
    elseif (outform == cubefmt_vasp) then
       call cr%writegrid_vasp(f,file,header,.false.)
    elseif (outform == cubefmt_vaspnov) then
       call cr%writegrid_vasp(f,file,header,.true.)
    elseif (outform == cubefmt_xsf) then
       call cr%writegrid_xsf(f,file,header)
    end if

  end subroutine rhoplot_cube_write

  !> The cube format (cubefmt_*) of file, from its extension: cube,
  !> bincube, xsf, ELFCAR (VASP without the valence), and VASP
  !> otherwise.
  module function rhoplot_cube_outform(file) result(outform)
    use tools_io, only: equal
    character*(*), intent(in) :: file
    integer :: outform

    character(len=:), allocatable :: wext1

    wext1 = file(index(file,'.',.true.)+1:)
    if (equal(wext1,'cube')) then
       outform = cubefmt_cube
    elseif (equal(wext1,'bincube')) then
       outform = cubefmt_bincube
    elseif (equal(wext1,'xsf')) then
       outform = cubefmt_xsf
    elseif (equal(wext1,'ELFCAR')) then
       outform = cubefmt_vaspnov
    else
       outform = cubefmt_vasp
    end if

  end function rhoplot_cube_outform

  !> Calculate properties on a plane.
  module subroutine rhoplot_plane(line)
    use systemmod, only: sy
    use global, only: eval_next, dunit0, iunit, fileroot, iunitname0, iunit, dunit0,&
       abort_requested
    use tools_io, only: ferror, faterr, lgetword, equal, getword, &
       isexpression_or_word, fopen_write, uout, string, fclose
    use tools_math, only: plane_scale_extend, assign_ziso, niso_manual,&
       niso_lin, niso_log, niso_atan, niso_bader
    use types, only: realloc
    character*(*), intent(in) :: line

    integer :: lp2, lp, nti, id, luout, nx, ny, niso_type, niso, nn
    real*8 :: x0(3), x1(3), x2(3), xp(3), du, dv
    real*8 :: uu(3), vv(3), fmin, fmax
    real*8 :: sx0, sy0, zx0, zx1, zy0, zy1, zmin, zmax, rdum
    real*8 :: hmax
    logical :: docontour, dorelief, docolormap, fset, isneg
    character(len=:), allocatable :: word, outfile, root0, expr
    logical :: ok
    type(plot_region) :: rg
    integer :: ix, iy, cmopt
    real*8, allocatable :: ff(:,:), ziso(:)
    character(len=:), allocatable :: errmsg

    ! read the points
    lp = 1
    ok = eval_next(x0(1),line,lp)
    ok = ok .and. eval_next(x0(2),line,lp)
    ok = ok .and. eval_next(x0(3),line,lp)
    ok = ok .and. eval_next(x1(1),line,lp)
    ok = ok .and. eval_next(x1(2),line,lp)
    ok = ok .and. eval_next(x1(3),line,lp)
    ok = ok .and. eval_next(x2(1),line,lp)
    ok = ok .and. eval_next(x2(2),line,lp)
    ok = ok .and. eval_next(x2(3),line,lp)
    if (.not. ok) then
       call ferror('rhoplot_plane','Wrong PLANE command: x0, x1, x2',faterr,line,syntax=.true.)
       return
    end if
    if (sy%c%ismolecule) then
       x0 = sy%c%c2x(x0 / dunit0(iunit) - sy%c%molx0)
       x1 = sy%c%c2x(x1 / dunit0(iunit) - sy%c%molx0)
       x2 = sy%c%c2x(x2 / dunit0(iunit) - sy%c%molx0)
    endif

    ok = eval_next(nx,line,lp)
    ok = ok .and. eval_next(ny,line,lp)
    if (.not. ok) then
       call ferror('rhoplot_plane','Wrong PLANE command: nx and ny',faterr,line,syntax=.true.)
       return
    end if

    ! at least two points
    nx = max(nx,2)
    ny = max(ny,2)

    ! read additional options
    hmax = hmax_def
    fset = .false.
    sx0 = 1d0
    sy0 = 1d0
    zx0 = 0d0
    zx1 = 0d0
    zy0 = 0d0
    zy1 = 0d0
    nti = 0
    docontour = .false.
    dorelief = .false.
    docolormap = .false.
    id = sy%iref
    outfile = trim(fileroot) // "_plane.dat"
    do while (.true.)
       word = lgetword(line,lp)
       if (equal(word,'file')) then
          outfile = getword(line,lp)
          if (len_trim(outfile) < 1) then
             call ferror('rhoplot_plane','file name not found',faterr,line,syntax=.true.)
             return
          end if
       else if (equal(word,'field')) then
          lp2 = lp
          word = getword(line,lp)
          id = sy%fieldname_to_idx(word)
          if (id < 0) then
             lp = lp2
             ok = isexpression_or_word(expr,line,lp)
             if (.not.ok) then
                call ferror('rhoplot_plane','wrong FIELD in PLANE',faterr,line,syntax=.true.)
                return
             end if
          else
             if (.not.sy%goodfield(id)) then
                call ferror('rhoplot_plane','field not allocated',faterr,line,syntax=.true.)
                return
             end if
          end if
       elseif (equal(word,'scale')) then
          ok = eval_next(sx0,line,lp)
          ok = ok .and. eval_next(sy0,line,lp)
          if (.not. ok) then
             call ferror('rhoplot_plane','wrong SCALE keyword in PLANE',faterr,line,syntax=.true.)
             return
          end if
       elseif (equal(word,'extendx')) then
          ok = eval_next(zx0,line,lp)
          ok = ok .and. eval_next(zx1,line,lp)
          if (.not. ok) then
             call ferror('rhoplot_plane','wrong EXTENDX keyword in PLANE',faterr,line,syntax=.true.)
             return
          end if
          zx0 = zx0 / dunit0(iunit)
          zx1 = zx1 / dunit0(iunit)
       elseif (equal(word,'extendy')) then
          ok = eval_next(zy0,line,lp)
          ok = ok .and. eval_next(zy1,line,lp)
          if (.not. ok) then
             call ferror('rhoplot_plane','wrong EXTENDY keyword in PLANE',faterr,line,syntax=.true.)
             return
          end if
          zy0 = zy0 / dunit0(iunit)
          zy1 = zy1 / dunit0(iunit)
       elseif (equal(word,'labelz')) then
          ok = eval_next(hmax,line,lp)
          if (.not. ok) then
             call ferror('rhoplot_plane','wrong LABELZ keyword in PLANE',faterr,line,syntax=.true.)
             return
          end if
       else if (equal(word,'relief')) then
          dorelief = .true.
          zmin = -1d0
          zmax = 1d0
          ok = eval_next(zmin,line,lp)
          ok = ok .and. eval_next(zmax,line,lp)
          if (.not.ok) then
             call ferror('rhoplot_plane','wrong levels in RELIEF',faterr,line,syntax=.true.)
             return
          end if
       else if (equal(word,'contour')) then
          lp2 = lp
          word = lgetword(line,lp)
          docontour = .true.
          if (equal(word,'lin')) then
             niso_type = niso_lin
          elseif (equal(word,'log')) then
             niso_type = niso_log
          elseif (equal(word,'atan')) then
             niso_type = niso_atan
          elseif (equal(word,'bader')) then
             niso_type = niso_bader
          else
             niso_type = niso_manual
             lp = lp2
             ok = eval_next(rdum,line,lp)
             if (ok) then
                niso = 1
                if (allocated(ziso)) deallocate(ziso)
                allocate(ziso(1))
                ziso(1) = rdum
                do while (.true.)
                   lp2 = lp
                   ok = eval_next(rdum,line,lp)
                   if (.not.ok) exit
                   niso = niso + 1
                   if (niso > size(ziso,1)) call realloc(ziso,2*niso)
                   ziso(niso) = rdum
                end do
                call realloc(ziso,niso)
             else
                call ferror("rhoplot_plane","Unknown contour keyword",faterr,line,syntax=.true.)
                return
             end if
          end if
          if (niso_type == niso_lin .or. niso_type == niso_log .or. niso_type == niso_atan) then
             ok = eval_next(niso,line,lp)
             if (.not.ok) then
                call ferror("rhoplot_plane","number of isovalues not found",faterr,line,syntax=.true.)
                return
             end if
             lp2 = lp
             ok = eval_next(fmin,line,lp)
             ok = ok .and. eval_next(fmax,line,lp)
             if (.not.ok) then
                lp = lp2
             else
                fset = .true.
             end if
          end if
       else if (equal(word,'colormap')) then
          docolormap = .true.
          lp2 = lp
          word = lgetword(line,lp)
          cmopt = 0
          if (equal(word,'log')) then
             cmopt = 1
          elseif (equal(word,'atan')) then
             cmopt = 2
          else
             lp = lp2
          end if
       elseif (equal(word,'f')) then
          nti = 0
       else if (equal(word,'gx')) then
          nti = 1
       else if (equal(word,'gy')) then
          nti = 2
       else if (equal(word,'gz')) then
          nti = 3
       else if (equal(word,'gmod')) then
          nti = 4
       else if (equal(word,'hxx')) then
          nti = 5
       else if (equal(word,'hxy') .or. equal(word,'hyx')) then
          nti = 6
       else if (equal(word,'hxz') .or. equal(word,'hzx')) then
          nti = 7
       else if (equal(word,'hyy')) then
          nti = 8
       else if (equal(word,'hyz') .or. equal(word,'hzy')) then
          nti = 9
       else if (equal(word,'hzz')) then
          nti = 10
       else if (equal(word,'lap')) then
          nti = 11
       else if (len_trim(word) > 0) then
          call ferror('rhoplot_plane','Unknown keyword in PLANE',faterr,line,syntax=.true.)
          return
       else
          exit
       end if
    end do

    ! root file name
    nn = index(outfile,".",.true.)
    if (nn == 0) nn = len(trim(outfile)) + 1
    root0 = outfile(1:nn-1)

    ! Transform to Cartesian, extend and scale, and set up the plane
    ! vectors.
    x0 = sy%c%x2c(x0)
    x1 = sy%c%x2c(x1)
    x2 = sy%c%x2c(x2)
    call plane_scale_extend(x0,x1,x2,sx0,sy0,zx0,zx1,zy0,zy1)
    if (docontour .or. docolormap) then
       call rg%set(x0,x1,x2,ok)
       if (.not.ok) &
          call ferror('rhoplot_plane','The three points of the plane are on a line',faterr)
    end if
    uu = (x1-x0) / real(nx-1,8)
    vv = (x2-x0) / real(ny-1,8)
    du = norm2(uu) * dunit0(iunit)
    dv = norm2(vv) * dunit0(iunit)

    ! field values on the plane
    if (.not.allocated(expr)) expr = ""
    allocate(ff(nx,ny))
    call rhoplot_plane_values(sy,x0,uu,vv,nx,ny,id,expr,nti,ff,errmsg,progress=.true.)
    if (len_trim(errmsg) > 0) &
       call ferror('rhoplot_plane',errmsg,faterr)
    if (abort_requested) then
       write (uout,'("+ The calculation was cancelled: no file was written."/)')
       return
    end if

    ! open the output
    if (len_trim(outfile) > 0) then
       luout = fopen_write(outfile)
    else
       luout = uout
       write (uout,'("* PLANE ")')
    end if

    ! header
    write (luout,'("# Field values (and derivatives) on a plane (units=",A,").")') iunitname0(iunit)
    write (luout,'("# x y z u v f ")')

    x0 = sy%c%c2x(x0)
    x1 = sy%c%c2x(x1)
    x2 = sy%c%c2x(x2)
    uu = sy%c%c2x(uu)
    vv = sy%c%c2x(vv)
    do ix = 1, nx
       do iy = 1, ny
          xp = x0 + real(ix-1,8) * uu + real(iy-1,8) * vv
          xp = (sy%c%x2c(xp) + sy%c%molx0) * dunit0(iunit)
          write (luout,'(" ",5(f15.10," "),1p,1(e18.10," "),0p)') xp, real(ix-1,8)*du, real(iy-1,8)*dv, ff(ix,iy)
       end do
       write (luout,*)
    end do

    ! contour/relief/colormap plots
    if (docontour) then
       if (.not.fset) then
          fmin = minval(ff)
          fmax = maxval(ff)
       end if
       call assign_ziso(niso_type,niso,ziso,fmin,fmax)
       call contour(ff,rg,nx,ny,niso,ziso,root0,.true.,.true.,hmax,isneg)
    end if
    if (dorelief) call relief(root0,string(outfile),zmin,zmax)
    if (docolormap) call colormap(root0,string(outfile),cmopt,rg,.true.,hmax)

    if (len_trim(outfile) > 0) then
       call fclose(luout)
       write (uout,'("* PLANE written to file: ",A)') string(outfile)
       write (uout,*)
    end if

    if (allocated(ziso)) deallocate(ziso)
    deallocate(ff)

  end subroutine rhoplot_plane

  !> Calculate the values of a field on the points x0 + (ix-1)*uu +
  !> (iy-1)*vv, ix = 1..nx, iy = 1..ny, of a plane (Cartesian, bohr,
  !> cell frame of system s) in ff(nx,ny). If id >= 0, use field id
  !> and its property nti (0 = f, 1-3 = gradient components, 4 =
  !> gradient norm, 5-10 = Hessian xx, xy, xz, yy, yz, zz, 11 =
  !> Laplacian); otherwise, evaluate the expression expr. Returns a
  !> non-empty errmsg if the evaluation failed. If progress, report
  !> the progress by rows and stop when an abort is requested (the
  !> rows not calculated are zero).
  module subroutine rhoplot_plane_values(s,x0,uu,vv,nx,ny,id,expr,nti,ff,errmsg,progress)
    use systemmod, only: system
    use types, only: scalar_value, vstring, field_evaluation_avail
    use global, only: progress_start, progress_step, abort_poll
    type(system), intent(inout) :: s
    real*8, intent(in) :: x0(3), uu(3), vv(3)
    integer, intent(in) :: nx, ny, id, nti
    character*(*), intent(in) :: expr
    real*8, intent(out) :: ff(nx,ny)
    character(len=:), allocatable, intent(out) :: errmsg
    logical, intent(in), optional :: progress

    integer :: ix, iy
    logical :: progress_
    real*8 :: xp(3), rhopt
    type(scalar_value) :: res
    type(vstring) :: lerrs
    type(field_evaluation_avail) :: request
    character(len=:), allocatable :: lerrmsg

    progress_ = .false.
    if (present(progress)) progress_ = progress

    request = rhoplot_nti_request(nti)

    ! calculate the plane; the private error string is in a vstring:
    ! gfortran mishandles private deferred-length character variables
    lerrmsg = ""
    ff = 0d0
    if (progress_) call progress_start(nx,"rows")
    !$omp parallel do private(xp,res,rhopt,lerrs,iy) schedule(dynamic)
    do ix = 1, nx
       if (progress_) then
          if (abort_poll()) cycle
       end if
       do iy = 1, ny
          xp = x0 + real(ix-1,8) * uu + real(iy-1,8) * vv

          lerrs%s = ""
          if (id >= 0) then
             call s%f(id)%grd(xp,request,res,periodic=.not.s%c%ismolecule)
             rhopt = rhoplot_nti_value(res,nti)
          else
             rhopt = s%eval(expr,lerrs%s,xp)
          endif
          ff(ix,iy) = rhopt
          if (len_trim(lerrs%s) > 0) then
             !$omp critical (iowrite)
             lerrmsg = lerrs%s
             !$omp end critical (iowrite)
          end if
       end do
       if (progress_) call progress_step()
    end do
    !$omp end parallel do
    errmsg = lerrmsg

  end subroutine rhoplot_plane_values

  !> Contour lines of the values ff(nx,ny) on the points of a plane
  !> with sides of length r01 (the first index) and r02 (the second)
  !> forming an angle whose cosine is cosalfa, for the isovalues
  !> ziso(1:niso). Returns the nline lines, in order of isovalue:
  !> line i has the points lptr(i) to lptr(i+1)-1 of xy, which are
  !> the coordinates (bohr) in an orthogonal frame of the plane (x
  !> along the first side, y perpendicular to it), and the isovalue
  !> ziso(liso(i)). A closed line repeats its first point at the end.
  module subroutine rhoplot_contour_lines(ff,nx,ny,r01,r02,cosalfa,niso,ziso,nline,lptr,xy,liso)
    use types, only: realloc
    integer, intent(in) :: nx, ny
    real*8, intent(in) :: ff(nx,ny)
    real*8, intent(in) :: r01, r02, cosalfa
    integer, intent(in) :: niso
    real*8, intent(in) :: ziso(niso)
    integer, intent(out) :: nline
    integer, allocatable, intent(inout) :: lptr(:)
    real*8, allocatable, intent(inout) :: xy(:,:)
    integer, allocatable, intent(inout) :: liso(:)

    integer :: i, j, npt, np0
    real*8, allocatable :: x(:), y(:)
    real*8, allocatable :: xc(:), yc(:), pic(:), pjc(:)

    nline = 0
    npt = 0
    if (allocated(lptr)) deallocate(lptr)
    if (allocated(xy)) deallocate(xy)
    if (allocated(liso)) deallocate(liso)
    allocate(lptr(11),xy(2,1000),liso(10))
    lptr(1) = 1

    ! the grid in each direction
    allocate(x(nx),y(ny))
    do i = 1, nx
       x(i) = (i-1) * r01 / real(nx-1,8)
    end do
    do j = 1, ny
       y(j) = (j-1) * r02 / real(ny-1,8)
    end do

    ! the crossings for each isovalue, joined into lines
    allocate(xc(1000),yc(1000),pic(1000),pjc(1000))
    do i = 1, niso
       call hallarpuntos(ff,ziso(i),x,y,nx,ny,np0,xc,yc,pic,pjc)
       call ordenarpuntos(np0,xc,yc,pic,pjc,cosalfa,i,nline,npt,lptr,xy,liso)
    end do
    call realloc(lptr,nline+1)
    call realloc(liso,nline)
    call realloc(xy,2,npt)

  end subroutine rhoplot_contour_lines

  !> Plot of gradient paths and contours in the style of aimpac's grdvec.
  module subroutine rhoplot_grdvec()
    use systemmod, only: sy
    use global, only: fileroot, eval_next, dunit0, iunit
    use tools_io, only: uout, uin, ucopy, getline, lgetword, equal,&
       faterr, ferror, string, ioj_right, fopen_write, getword, fclose
    use tools_math, only: plane_scale_extend, assign_ziso, &
       niso_manual, niso_atan, niso_lin, niso_log, niso_bader
    use types, only: scalar_value, realloc, field_evaluation_avail
    character(len=:), allocatable :: line, word, datafile, rootname
    integer :: lpold, lp, udat, i, j
    integer :: updum, dndum, updum1, dndum1, iatr, ncand, norig
    real*8  :: xp(3), rhopt
    logical :: doagain, ok, autocheck
    real*8  :: r0(3), r1(3), r2(3), xdum
    real*8  :: rx(3,0:2)
    integer :: cpid
    integer :: niso_type, nfi, ix, iy
    real*8 :: sx0, sy0, zx0, zx1, zy0, zy1, rdum
    real*8 :: x0(3), uu(3), vv(3), fmin, fmax
    real*8 :: hmax, outcpx, outcpy
    logical :: docontour, dograds, goodplane, fset, isneg
    integer :: n1, n2, niso
    type(plot_region) :: rg
    type(grdvec_candidate), allocatable :: cand(:)
    type(grdvec_origin), allocatable :: orig(:)
    type(scalar_value) :: res
    real*8, allocatable :: ff(:,:), ziso(:)
    type(field_evaluation_avail) :: request

    ! Header
    write (uout,'("* GRDVEC: gradient paths and contours in 2d")')

    ! Initialization
    rootname = trim(fileroot)
    datafile = trim(fileroot) // ".dat"
    autocheck = .false.
    norig = 0
    ncand = 0
    allocate(cand(10),orig(10))
    isneg = .false.
    outcpx = 1d0
    outcpy = 1d0
    docontour = .false.
    dograds = .false.
    nfi = 0
    sx0 = 1d0
    sy0 = 1d0
    zx0 = 0d0
    zx1 = 0d0
    zy0 = 0d0
    zy1 = 0d0
    hmax = hmax_def

    !.Read user options:
    doagain = getline(uin,line,ucopy=ucopy)
    goodplane = .false.
    do while (doagain)
       lp=1
       word = lgetword(line,lp)

       if (equal(word,'files').or.equal(word,'root').or.equal(word,'oname')) then
          ! skip spaces
          rootname = adjustl(line(lp:))
          datafile = trim(rootname) // ".dat"

       else if (equal(word,'plane')) then
          ok = eval_next (r0(1), line, lp)
          ok = ok .and. eval_next (r0(2), line, lp)
          ok = ok .and. eval_next (r0(3), line, lp)
          ok = ok .and. eval_next (r1(1), line, lp)
          ok = ok .and. eval_next (r1(2), line, lp)
          ok = ok .and. eval_next (r1(3), line, lp)
          ok = ok .and. eval_next (r2(1), line, lp)
          ok = ok .and. eval_next (r2(2), line, lp)
          ok = ok .and. eval_next (r2(3), line, lp)
          if (.not. ok) then
             call ferror('rhoplot_grdvec','wrong PLANE keyword in GRDVEC',faterr,line,syntax=.true.)
             return
          end if
          if (sy%c%ismolecule) then
             r0 = sy%c%c2x(r0 / dunit0(iunit) - sy%c%molx0)
             r1 = sy%c%c2x(r1 / dunit0(iunit) - sy%c%molx0)
             r2 = sy%c%c2x(r2 / dunit0(iunit) - sy%c%molx0)
          endif
          goodplane = .true.
          ok = check_no_extra_word()
          if (.not.ok) return

       elseif (equal(word,'scale')) then
          ok = eval_next(sx0,line,lp)
          ok = ok .and. eval_next(sy0,line,lp)
          if (.not. ok) then
             call ferror('rhoplot_grdvec','wrong SCALE keyword in GRDVEC',faterr,line,syntax=.true.)
             return
          end if
          ok = check_no_extra_word()
          if (.not.ok) return
       elseif (equal(word,'extendx')) then
          ok = eval_next(zx0,line,lp)
          ok = ok .and. eval_next(zx1,line,lp)
          if (.not. ok) then
             call ferror('rhoplot_grdvec','wrong EXTENDX keyword in GRDVEC',faterr,line,syntax=.true.)
             return
          end if
          zx0 = zx0 / dunit0(iunit)
          zx1 = zx1 / dunit0(iunit)
          ok = check_no_extra_word()
          if (.not.ok) return
       elseif (equal(word,'extendy')) then
          ok = eval_next(zy0,line,lp)
          ok = ok .and. eval_next(zy1,line,lp)
          if (.not. ok) then
             call ferror('rhoplot_grdvec','wrong EXTENDY keyword in GRDVEC',faterr,line,syntax=.true.)
             return
          end if
          zy0 = zy0 / dunit0(iunit)
          zy1 = zy1 / dunit0(iunit)
          ok = check_no_extra_word()
          if (.not.ok) return
       else if (equal(word,'outcp')) then
          ok = eval_next(outcpx, line, lp)
          ok = ok .and. eval_next(outcpy, line, lp)
          if (.not. ok) then
             call ferror('rhoplot_grdvec','Bad outcp options',faterr,line,syntax=.true.)
             return
          end if
          ok = check_no_extra_word()
          if (.not.ok) return

       else if (equal(word,'hmax')) then
          ok = eval_next (xdum, line, lp)
          if (ok) hmax = xdum / dunit0(iunit)
          if (.not. ok) then
             call ferror('rhoplot_grdvec','Wrong hmax line',faterr,line,syntax=.true.)
             return
          end if
          ok = check_no_extra_word()
          if (.not.ok) return

       else if (equal(word,'cp')) then
          ok = eval_next (cpid, line, lp)
          ok = ok .and. eval_next (updum, line, lp)
          ok = ok .and. eval_next (dndum, line, lp)
          if (.not. ok) then
             call ferror('rhoplot_grdvec','bad cp option',faterr,line,syntax=.true.)
             return
          end if
          if (cpid <= 0 .or. cpid > sy%f(sy%iref)%ncpcel) then
             call ferror('rhoplot_grdvec','cp not recognized',faterr,line,syntax=.true.)
             return
          end if
          call add_candidate(ncand,cand,sy%f(sy%iref)%cpcel(cpid)%x,sy%f(sy%iref)%cpcel(cpid)%typ,&
             updum,dndum,.true.)
          dograds = .true.
          autocheck = .true.
          ok = check_no_extra_word()
          if (.not.ok) return

       else if (equal(word,'cpall')) then
          ! copy cps
          do i = 1, sy%f(sy%iref)%ncpcel
             call add_candidate(ncand,cand,sy%f(sy%iref)%cpcel(i)%x,sy%f(sy%iref)%cpcel(i)%typ,0,0,.true.)
          end do
          dograds = .true.
          autocheck = .true.
          ok = check_no_extra_word()
          if (.not.ok) return

       else if (equal(word,'bcpall')) then
          ok = eval_next (updum, line, lp)
          if (.not.ok) updum = 2
          ok = eval_next (dndum, line, lp)
          if (.not.ok) dndum = 0

          ! copy bcps
          do i = 1, sy%f(sy%iref)%ncpcel
             if (sy%f(sy%iref)%cpcel(i)%typ == -1) &
                call add_candidate(ncand,cand,sy%f(sy%iref)%cpcel(i)%x,-1,updum,dndum,.true.)
          end do
          dograds = .true.
          autocheck = .true.
          ok = check_no_extra_word()
          if (.not.ok) return

       else if (equal(word,'rbcpall')) then
          ok = eval_next (updum, line, lp)
          if (.not.ok) updum = 2
          ok = eval_next (dndum, line, lp)
          if (.not.ok) dndum = 0
          ok = eval_next (updum1, line, lp)
          if (.not.ok) updum1 = 0
          ok = eval_next (dndum1, line, lp)
          if (.not.ok) dndum1 = 2

          ! copy rcps and bcps
          do i = 1, sy%f(sy%iref)%ncpcel
             if (sy%f(sy%iref)%cpcel(i)%typ == -1) then
                call add_candidate(ncand,cand,sy%f(sy%iref)%cpcel(i)%x,-1,updum,dndum,.true.)
             else if (sy%f(sy%iref)%cpcel(i)%typ == 1) then
                call add_candidate(ncand,cand,sy%f(sy%iref)%cpcel(i)%x,1,updum1,dndum1,.true.)
             end if
          end do
          dograds = .true.
          autocheck = .true.
          ok = check_no_extra_word()
          if (.not.ok) return

       else if (equal(word,'orig')) then
          dograds = .true.
          ok = eval_next (xp(1), line, lp)
          ok = ok .and. eval_next (xp(2), line, lp)
          ok = ok .and. eval_next (xp(3), line, lp)
          ok = ok .and. eval_next (iatr, line, lp)
          ok = ok .and. eval_next (updum, line, lp)
          ok = ok .and. eval_next (dndum, line, lp)
          if (.not. ok) then
             call ferror('rhoplot_grdvec','wrong ORIG keyword in GRDVEC',faterr,line,syntax=.true.)
             return
          end if
          if (sy%c%ismolecule) &
             xp = sy%c%c2x(xp / dunit0(iunit) - sy%c%molx0)
          ok = check_no_extra_word()
          if (.not.ok) return
          call add_origin(norig,orig,xp,iatr == 1,updum,dndum)

       elseif (equal (word,'check')) then
          ok = check_no_extra_word()
          if (.not.ok) return
          ! read the user-entered points (their type is found in autochk)
          do while (.true.)
             ok = getline(uin,line,.true.,ucopy)
             lp = 1
             word = lgetword(line,lp)
             if (equal(word,'endcheck') .or. equal(word,'end')) exit
             lp = 1
             ok = eval_next (xp(1), line, lp)
             ok = ok .and. eval_next (xp(2), line, lp)
             ok = ok .and. eval_next (xp(3), line, lp)
             if (.not.ok) then
                call ferror('rhoplot_grdvec','wrong point in CHECK',faterr,line,syntax=.true.)
                return
             end if
             ok = check_no_extra_word()
             if (.not.ok) return
             if (sy%c%ismolecule) &
                xp = sy%c%c2x(xp / dunit0(iunit) - sy%c%molx0)
             call add_candidate(ncand,cand,xp,0,0,0,.false.)
          enddo
          dograds = .true.
          autocheck = .true.
          ok = check_no_extra_word()
          if (.not.ok) return

       elseif (equal(word,'contour')) then

          ! pass contours to the gnu file
          docontour = .true.

          ! read the field
          word = lgetword(line,lp)
          if (equal(word,'f') .or. equal(word,'rho')) then
             nfi = 0
          else if (equal(word,'gx')) then
             nfi = 1
          else if (equal(word,'gy')) then
             nfi = 2
          else if (equal(word,'gz')) then
             nfi = 3
          else if (equal(word,'gmod')) then
             nfi = 4
          else if (equal(word,'hxx')) then
             nfi = 5
          else if (equal(word,'hxy') .or. equal(word,'hyx')) then
             nfi = 6
          else if (equal(word,'hxz') .or. equal(word,'hzx')) then
             nfi = 7
          else if (equal(word,'hyy')) then
             nfi = 8
          else if (equal(word,'hyz') .or. equal(word,'hzy')) then
             nfi = 9
          else if (equal(word,'hzz')) then
             nfi = 10
          else if (equal(word,'lap')) then
             nfi = 11
          else
             call ferror('rhoplot_grdvec','contour field keyword needed',faterr,line,syntax=.true.)
             return
          end if

          ! read the number of points
          ok = eval_next (n1, line, lp)
          ok = ok .and. eval_next (n2, line, lp)
          if (.not.ok) then
             call ferror('rhoplot_grdvec','contour number of points needed',faterr,line,syntax=.true.)
             return
          end if
          n1 = max(n1,2)
          n2 = max(n2,2)

          ok = .true.
          fset = .false.
          lpold = lp
          word = lgetword(line,lp)
          if (equal(word,'atan') .or. equal(word,'log') .or. equal(word,'lin')) then
             if (equal(word,'log')) then
                niso_type = niso_log
             elseif (equal(word,'lin')) then
                niso_type = niso_lin
             else
                niso_type = niso_atan
             end if
             ok = eval_next (niso, line, lp)
             if (ok) then
                lpold = lp
                ok = eval_next (fmin, line, lp)
                ok = ok .and. eval_next (fmax, line, lp)
                if (.not.ok) then
                   lp = lpold
                   ok = .true.
                else
                   fset = .true.
                end if
             end if
          else if (equal(word,'bader')) then
             niso_type = niso_bader
          else
             lp = lpold
             niso_type = niso_manual
             if (allocated(ziso)) deallocate(ziso)
             allocate(ziso(1))
             niso = 0
             do while (.true.)
                ok = eval_next(rdum,line,lp)
                if (.not.ok) exit
                niso = niso + 1
                if (niso > size(ziso,1)) call realloc(ziso,2*niso)
                ziso(niso) = rdum
             end do
             if (niso == 0) then
                call ferror("rhoplot_grdvec","wrong contour values",faterr,line,syntax=.true.)
                return
             end if
             call realloc(ziso,niso)
             ok = .true.
          end if

          if (.not.ok) then
             call ferror('rhoplot_grdvec','wrong contour values',faterr,line,syntax=.true.)
             return
          end if
          ok = check_no_extra_word()
          if (.not.ok) return

       else if (equal(word,'endgrdvec').or.equal(word,'end')) then
          ok = check_no_extra_word()
          if (.not.ok) return
          goto 999
       else
          call ferror('rhoplot_grdvec','Unkown keyword in GRDVEC',faterr,line,syntax=.true.)
          return
       endif
       doagain = getline(uin,line,ucopy=ucopy)
    enddo
    call ferror('rhoplot_grdvec','Unexpected end of input',faterr,line,syntax=.true.)
    return
999 continue
    if (.not.goodplane) then
       call ferror('rhoplot_grdvec','No PLANE given in GRDVEC',faterr,syntax=.true.)
       return
    end if
    if (.not.dograds .and. .not.docontour) then
       call ferror('rhoplot_grdvec','Nothing to plot in GRDVEC: no gradient path origins and no CONTOUR',&
          faterr,syntax=.true.)
       return
    end if

    ! extend and scale
    r0 = sy%c%x2c(r0)
    r1 = sy%c%x2c(r1)
    r2 = sy%c%x2c(r2)
    call plane_scale_extend(r0,r1,r2,sx0,sy0,zx0,zx1,zy0,zy1)
    call rg%set(r0,r1,r2,ok)
    if (.not.ok) then
       call ferror('rhoplot_grdvec','The three points of PLANE are on a line',faterr,syntax=.true.)
       return
    end if

    ! output the plane
    write (uout,'("* Name of the output data file: ",a)') string(datafile)
    rx(:,0) = r0
    rx(:,1) = r1
    rx(:,2) = r2
    do i = 0, 2
       if (sy%c%ismolecule) then
          rx(:,i) = (rx(:,i) + sy%c%molx0) * dunit0(iunit)
       else
          rx(:,i) = sy%c%c2x(rx(:,i))
       end if
    end do
    write (uout,'("  Plane origin: ",3(A," "))') (string(rx(j,0),'f',12,6,ioj_right),j=1,3)
    write (uout,'("  Plane x-end:  ",3(A," "))') (string(rx(j,1),'f',12,6,ioj_right),j=1,3)
    write (uout,'("  Plane y-end:  ",3(A," "))') (string(rx(j,2),'f',12,6,ioj_right),j=1,3)

    ! calculate the contour plot
    if (docontour) then
       allocate(ff(n1,n2))
       x0 = rg%x0
       uu = rg%a / real(n1-1,8)
       vv = rg%b / real(n2-1,8)
       request = rhoplot_nti_request(nfi)
       !$omp parallel do private(xp,res,rhopt) schedule(dynamic)
       do ix = 1, n1
          do iy = 1, n2
             xp = x0 + real(ix-1,8) * uu + real(iy-1,8) * vv
             call sy%f(sy%iref)%grd(xp,request,res,periodic=.not.sy%c%ismolecule)
             rhopt = rhoplot_nti_value(res,nfi)
             ff(ix,iy) = rhopt
          end do
       end do
       !$omp end parallel do
       if (.not.fset) then
          fmin = minval(ff)
          fmax = maxval(ff)
       end if
       call assign_ziso(niso_type,niso,ziso,fmin,fmax)
       call contour(ff,rg,n1,n2,niso,ziso,rootname,.false.,.false.,hmax,isneg)
       if (allocated(ziso)) deallocate(ziso)
       deallocate(ff)
    end if

    ! the origins of the gradient paths, and the paths
    call print_plane()
    if (autocheck) call autochk(rg,hmax,outcpx,outcpy,ncand,cand,norig,orig)
    udat = fopen_write(datafile)
    call plotvec(rg,norig,orig,udat)
    call fclose(udat)

    ! print labels
    call write_fichlabel(rootname,rg,hmax)

    ! print gnuplot
    call write_fichgnu(rootname,rg,.true.,docontour,dograds,isneg)
    write (uout,*)

  contains

    !> Write the plane to the output.
    subroutine print_plane()
      character*2, parameter :: lbl(0:2) = (/"r0","r1","r2"/)
      integer :: k

      write (uout,'("* Plot of the gradient vector field in the plane:")')
      write (uout,'("    r = r0 + u * (r1 - r0) + v * (r2 - r0)")')
      write (uout,'("  where the parametric coordinates u and v go from 0 to 1.")')
      if (.not.sy%c%ismolecule) then
         do k = 0, 2
            write (uout,'("+ Crystal coordinates of ",A,": ",3(A,"  "))') lbl(k), (string(rx(j,k),'f',12,6,ioj_right),j=1,3)
         end do
         do k = 0, 2
            xp = sy%c%x2c(rx(:,k))
            write (uout,'("+ Cartesian coordinates of ",A,": ",3(A," "))') lbl(k), (string(xp(j),'f',12,6,ioj_right),j=1,3)
         end do
      else
         do k = 0, 2
            write (uout,'("+ Coordinates of ",A,": ",3(A," "))') lbl(k), (string(rx(j,k),'f',12,6,ioj_right),j=1,3)
         end do
      end if

    end subroutine print_plane

    function check_no_extra_word()
      character(len=:), allocatable :: aux2
      logical :: check_no_extra_word
      aux2 = getword(line,lp)
      check_no_extra_word = .true.
      if (len_trim(aux2) > 0) then
         call ferror('rhoplot_grdvec','Unknown extra keyword',faterr,line,syntax=.true.)
         check_no_extra_word = .false.
      end if
    end function check_no_extra_word

  end subroutine rhoplot_grdvec

  !> Set the plot region from its origin (x0), the end of the first
  !> side (x1), and the end of the second side (x2), in Cartesian
  !> coordinates (bohr). Returns ok = .false. if the three points are on
  !> a line.
  module subroutine plot_region_set(rg,x0,x1,x2,ok)
    use tools_math, only: cross, matinv
    class(plot_region), intent(inout) :: rg
    real*8, intent(in) :: x0(3), x1(3), x2(3)
    logical, intent(out) :: ok

    real*8 :: xn(3), xnn

    rg%x0 = x0
    rg%a = x1 - x0
    rg%b = x2 - x0
    rg%ra = norm2(rg%a)
    rg%rb = norm2(rg%b)
    xn = cross(rg%a,rg%b)
    xnn = norm2(xn)
    ok = (xnn > 1d-8 * rg%ra * rg%rb)
    if (.not.ok) return

    rg%cosab = dot_product(rg%a,rg%b) / (rg%ra * rg%rb)
    rg%sinab = xnn / (rg%ra * rg%rb)
    rg%en = xn / xnn
    rg%e1 = rg%a / rg%ra
    rg%e2 = cross(rg%en,rg%e1)
    rg%c2p(:,1) = rg%a
    rg%c2p(:,2) = rg%b
    rg%c2p(:,3) = rg%en
    call matinv(rg%c2p,3)

  end subroutine plot_region_set

  !> The coordinates in the region of a point x (Cartesian, bohr): the
  !> fractions of the two sides and the height over the plane (bohr).
  pure module function plot_region_uvh(rg,x) result(uvh)
    class(plot_region), intent(in) :: rg
    real*8, intent(in) :: x(3)
    real*8 :: uvh(3)

    uvh = matmul(rg%c2p,x - rg%x0)

  end function plot_region_uvh

  !> The position in the plot (bohr; x along the first side, from the
  !> origin of the region) of the point with coordinates uvh.
  pure module function plot_region_xy(rg,uvh) result(xy)
    class(plot_region), intent(in) :: rg
    real*8, intent(in) :: uvh(3)
    real*8 :: xy(2)

    xy(1) = uvh(1) * rg%ra + uvh(2) * rg%rb * rg%cosab
    xy(2) = uvh(2) * rg%rb * rg%sinab

  end function plot_region_xy

  !> Clip the segment between two points, given by their coordinates in
  !> the region (uvh0 and uvh1), at the limits of the region. Returns
  !> whether any part of it is inside (visible) and, if so, that part:
  !> from t0 to t1, with t = 0 at the first point and t = 1 at the
  !> second. The height over the plane is not used.
  pure module subroutine plot_region_clip(rg,uvh0,uvh1,visible,t0,t1)
    class(plot_region), intent(in) :: rg
    real*8, intent(in) :: uvh0(3), uvh1(3)
    logical, intent(out) :: visible
    real*8, intent(out) :: t0, t1

    integer :: k
    real*8 :: d, ta, tb

    t0 = 0d0
    t1 = 1d0
    visible = .true.
    do k = 1, 2
       d = uvh1(k) - uvh0(k)
       if (d == 0d0) then
          visible = visible .and. (uvh0(k) >= -epsdis) .and. (uvh0(k) <= 1d0 + epsdis)
       else
          ta = (-epsdis - uvh0(k)) / d
          tb = (1d0 + epsdis - uvh0(k)) / d
          t0 = max(t0,min(ta,tb))
          t1 = min(t1,max(ta,tb))
       end if
    end do
    visible = visible .and. (t0 <= t1)

  end subroutine plot_region_clip

  !> Find the lattice copies of point x (crystallographic coordinates
  !> of crystal c) closer than hmax (bohr) to the plane and inside the
  !> region with its sides scaled by scx and scy: between 1-scx and scx
  !> along the first, and 1-scy and scy along the second. Returns
  !> the number of copies (n), the lattice vectors (lvec(:,1:n)), their
  !> coordinates in the region (uvh(:,1:n)), and the minimum distance to
  !> the plane of the copies tried (hmin, bohr). In a molecule, the only
  !> copy is the point itself.
  module subroutine plot_region_copies(rg,c,x,scx,scy,hmax,n,lvec,uvh,hmin)
    use crystalmod, only: crystal
    use types, only: realloc
    class(plot_region), intent(in) :: rg
    type(crystal), intent(in) :: c
    real*8, intent(in) :: x(3)
    real*8, intent(in) :: scx, scy, hmax
    integer, intent(out) :: n
    integer, allocatable, intent(inout) :: lvec(:,:)
    real*8, allocatable, intent(inout) :: uvh(:,:)
    real*8, intent(out) :: hmin

    integer :: i, j, k, lo(3), hi(3)
    real*8 :: u(0:1), v(0:1), xc(3), xmin(3), xmax(3), p(3)

    n = 0
    hmin = huge(1d0)
    if (.not.allocated(lvec)) allocate(lvec(3,10))
    if (.not.allocated(uvh)) allocate(uvh(3,10))

    ! the limits of the scaled region
    u = (/1d0 - scx - epsdis, scx + epsdis/)
    v = (/1d0 - scy - epsdis, scy + epsdis/)

    ! the lattice translations to try, from the extent of the corners of
    ! the region: a point of the main cell plus the translation must be
    ! between xmin and xmax
    lo = 0
    hi = 0
    if (.not.c%ismolecule) then
       xmin = huge(1d0)
       xmax = -huge(1d0)
       do i = 0, 1
          do j = 0, 1
             do k = -1, 1, 2
                xc = c%c2x(rg%x0 + u(i) * rg%a + v(j) * rg%b + real(k,8) * hmax * rg%en)
                xmin = min(xmin,xc)
                xmax = max(xmax,xc)
             end do
          end do
       end do
       lo = floor(xmin) - 1 - floor(x)
       hi = ceiling(xmax) - floor(x)
    end if

    do i = lo(1), hi(1)
       do j = lo(2), hi(2)
          do k = lo(3), hi(3)
             p = rg%uvh(c%x2c(x + real((/i,j,k/),8)))
             hmin = min(hmin,abs(p(3)))
             if (p(1) < u(0) .or. p(1) > u(1) .or. p(2) < v(0) .or. p(2) > v(1) .or.&
                abs(p(3)) > hmax) cycle
             n = n + 1
             if (n > size(lvec,2)) call realloc(lvec,3,2*n)
             if (n > size(uvh,2)) call realloc(uvh,3,2*n)
             lvec(:,n) = (/i,j,k/)
             uvh(:,n) = p
          end do
       end do
    end do

  end subroutine plot_region_copies

  !xx! private procedures

  !> Contour plots using the 2d-field ff, defined on the plot region
  !> rg. The number of points in each direction is nx and ny. ziso(1:niso) is the
  !> array contaiing the contour levels. rootname is the root for all
  !> the files generated (.iso, .neg.iso, -grd.dat, -label.gnu,
  !> .gnu). If dolabels, write the labels file, with the critical
  !> points closer than hmax to the plane. If dognu, write the gnu
  !> file. Returns in isneg whether ff has negative values.
  subroutine contour(ff,rg,nx,ny,niso,ziso,rootname,dognu,dolabels,hmax,isneg)
    use tools_io, only: fopen_write, uout, string, fclose
    integer, intent(in) :: nx, ny
    real*8, intent(in) :: ff(nx,ny)
    type(plot_region), intent(in) :: rg
    integer, intent(in) :: niso
    real*8, intent(in) :: ziso(niso)
    character*(*), intent(in) :: rootname
    logical, intent(in) :: dognu, dolabels
    real*8, intent(in) :: hmax
    logical, intent(out) :: isneg

    character(len=:), allocatable :: root0, fichiso, fichiso1, fichgnu
    integer :: lud, lud1
    integer :: i, j, nline
    integer, allocatable :: lptr(:), liso(:)
    real*8, allocatable :: xy(:,:), x(:), y(:)

    ! set rootname
    root0 = rootname

    ! name files
    fichgnu = trim(root0) // '-contour.gnu'
    fichiso = trim(root0) // '.iso'
    fichiso1 = trim(root0) // '.neg.iso'

    ! connect units for writing.
    lud = fopen_write(fichiso)
    lud1 = fopen_write(fichiso1)

    write (uout,'("* Name of the contour lines file: ",a)') string(fichiso)
    write (uout,'("* Name of the negative contour lines file: ",a)') string(fichiso1)

    ! the contour lines: the positive isovalues in one file and the
    ! rest in the other
    isneg = minval(ff) < 0d0
    call rhoplot_contour_lines(ff,nx,ny,rg%ra,rg%rb,rg%cosab,niso,ziso,nline,lptr,xy,liso)
    do i = 1, nline
       j = lptr(i+1) - lptr(i)
       x = xy(1,lptr(i):lptr(i+1)-1)
       y = xy(2,lptr(i):lptr(i+1)-1)
       if (ziso(liso(i)).gt.0) then
          call linea(x,y,j,lud,ziso(liso(i)))
       else
          call linea(x,y,j,lud1,ziso(liso(i)))
       endif
    enddo
    call fclose(lud)
    call fclose(lud1)

    if (dolabels) call write_fichlabel(root0,rg,hmax)
    if (dognu) call write_fichgnu(root0,rg,dolabels,.true.,.false.,isneg)

  end subroutine contour

  !> Write a gnuplot template for the relief plot
  subroutine relief(rootname,outfile,zmin,zmax)
    use tools_io, only: fopen_write, uout, string, fclose
    real*8, intent(in) :: zmin, zmax
    character*(*), intent(in) :: rootname, outfile

    character(len=:), allocatable :: file
    integer :: lu

    ! file name
    file = trim(rootname) // '-relief.gnu'

    ! connect unit
    lu = fopen_write(file)
    write (uout,'("* Gnuplot file (relief): ",a)') string(file)

    write (lu,'("set terminal pdfcairo")')
    write (lu,'("set output """,A,"-relief.pdf""")') rootname
    write (lu,'("set encoding iso_8859_1")')
    write (lu,'("")')
    write (lu,'("set style line 1 lt 1 lc rgb ""#000000"" ")')
    write (lu,'("")')
    write (lu,'("# Define the zrange and the capping functions")')
    write (lu,'("zmin = ",A)') string(zmin,'e',12,5)
    write (lu,'("zmax = ",A)') string(zmax,'e',12,5)
    write (lu,'("stats """,A,""" u 6 nooutput")') outfile
    write (lu,'("min(x) = (x<zmin)?min=x:zmin")')
    write (lu,'("max(x) = (x>zmax)?max=zmax:x")')
    write (lu,'("set zrange [(zmin<STATS_min)?STATS_min:zmin:(zmax>STATS_max)?STATS_max:zmax]")')
    write (lu,'("")')
    write (lu,'("# tics, etc")')
    write (lu,'("unset colorbox")')
    write (lu,'("unset title")')
    write (lu,'("set format x ""%.1f""")')
    write (lu,'("set format y ""%.1f""")')
    write (lu,'("")')
    write (lu,'("# Surface definition")')
    write (lu,'("set pm3d depthorder hidden3d 1")')
    write (lu,'("set hidden3d")')
    write (lu,'("set style fill transparent solid 0.7")')
    write (lu,'("set palette rgb 9,9,3")')
    write (lu,'("set view 60,45")')
    write (lu,'("set size ratio -1")')
    write (lu,'("")')
    write (lu,'("splot """,A,""" u 4:5:(max($6)) ls 1 w pm3d notitle")') outfile

    ! wrap up
    call fclose(lu)

  end subroutine relief

  !> Write a gnuplot template for the color map plot
  subroutine colormap(rootname,outfile,cmopt,rg,dolabels,hmax)
    use tools_io, only: fopen_write, uout, string, fclose
    character*(*), intent(in) :: rootname, outfile
    integer, intent(in) :: cmopt
    type(plot_region), intent(in) :: rg
    logical, intent(in) :: dolabels
    real*8, intent(in) :: hmax

    character(len=:), allocatable :: file, fichlabel
    integer :: lu

    ! file name
    file = trim(rootname) // '-colormap.gnu'

    ! connect unit
    lu = fopen_write(file)
    write (uout,'("* Gnuplot file (colormap): ",a)') string(file)

    write (lu,'("set encoding iso_8859_1")')
    write (lu,'("set terminal postscript eps color enhanced ""Helvetica""")')
    write (lu,'("set output """,A,"-colormap.eps""")') rootname
    write (lu,'("")')
    write (lu,'("# line styles")')
    write (lu,'("set style line 1 lt 1 lw 1 lc rgb ""#000000""")')
    write (lu,'("set style line 2 lt 1 lw 1 lc rgb ""#000000""")')
    write (lu,'("")')
    write (lu,'("# title, key, size")')
    write (lu,'("unset title")')
    write (lu,'("unset key")')
    write (lu,'("set size ratio -1")')
    write (lu,'("")')
    write (lu,'("# set pm3d at b map interpolate 5,5")')
    write (lu,'("set pm3d at b map")')
    write (lu,'("")')
    write (lu,'("# tics")')
    write (lu,'("set cbtics")')
    write (lu,'("")')
    write (lu,'("# color schemes")')
    write (lu,'("set palette defined ( 0 ""red"", 1 ""white"", 2 ""green"" ) ")')
    write (lu,'("")')
    write (lu,'("# set contours")')
    write (lu,'("unset clabel")')
    write (lu,'("set contour base")')
    write (lu,'("set cntrparam bspline")')
    write (lu,'("# set cntrparam levels incremental -min,step,max")')
    write (lu,'("")')

    if (dolabels) then
       fichlabel = trim(rootname) // "-label.gnu"
       write (lu,'("load ''",A,"''")') string(fichlabel)
       call write_fichlabel(rootname,rg,hmax)
    end if

    if (cmopt == 1) then
       write (lu,'("splot """,A,""" u 4:5:(log(abs($6))) ls 1 w pm3d notitle")') outfile
    elseif (cmopt == 2) then
       write (lu,'("splot """,A,""" u 4:5:(2/pi*atan($6)) ls 1 w pm3d notitle")') outfile
    else
       write (lu,'("splot """,A,""" u 4:5:6 ls 1 w pm3d notitle")') outfile
    end if

    ! wrap up
    call fclose(lu)

  end subroutine colormap

  !> Find the points of the contour with value zc on the grid ff
  !> (coordinates x, y), using linear interpolation: np of them, in
  !> xc, yc, with the grid indices pic, pjc (half-integer = between
  !> two nodes). The arrays grow as needed.
  subroutine hallarpuntos(ff,zc,x,y,nx,ny,np,xc,yc,pic,pjc)
    use ieee_arithmetic, only: ieee_is_finite
    use param, only: zero
    use types, only: realloc
    integer, intent(in) :: nx, ny
    real*8, intent(in) :: ff(nx,ny)
    real*8, intent(in) :: zc
    real*8, intent(in) :: x(:), y(:)
    integer, intent(out) :: np
    real*8, allocatable, intent(inout) :: xc(:), yc(:), pic(:), pjc(:)

    integer :: i, j
    real*8 :: xa, ya, za, xb, yb, zb
    real*8 :: zazc, zbzc

    ! initialize
    np = 0

    ! A node on the level counts as above it (half-open rule): a
    ! crossing is an edge with one end below and the other on or above
    ! the level. Nodes exactly on the level used to be points of their
    ! own, which turned a plateau on the level (a zero field, the
    ! minimum of the data) into a lattice of spurious lines. The lines
    ! do not enter a region of non-finite values.

    ! run over columns
    do i = 1, nx
       xa = x(i)
       ya = y(1)
       za = ff(i,1)
       zazc = za-zc

       do j = 2,ny
          xb = x(i)
          yb = y(j)
          zb = ff(i,j)
          zbzc = zb-zc

          ! sign changed, interpolate and write a point
          if (ieee_is_finite(za) .and. ieee_is_finite(zb)) then
             if ((zazc < zero) .neqv. (zbzc < zero)) &
                call add_point(xb,ya-zazc*(yb-ya)/(zb-za),real(i,8),j-0.5d0)
          end if
          ! reassign zazc
          ya = yb
          za = zb
          zazc = zbzc
       enddo
    enddo

    ! run over rows
    do j = 1,ny
       xa = x(1)
       ya = y(j)
       za = ff(1,j)
       zazc = za-zc

       do i = 2, nx
          xb = x(i)
          yb = y(j)
          zb = ff(i,j)
          zbzc = zb-zc
          ! sign changed, interpolate and write a point
          if (ieee_is_finite(za) .and. ieee_is_finite(zb)) then
             if ((zazc < zero) .neqv. (zbzc < zero)) &
                call add_point(xa-zazc*(xb-xa)/(zb-za),yb,i-0.5d0,real(j,8))
          end if
          ! reassign zazc
          xa = xb
          za = zb
          zazc = zbzc
       enddo
    enddo

  contains
    subroutine add_point(xx,yy,pi,pj)
      real*8, intent(in) :: xx, yy, pi, pj

      np = np + 1
      if (np > size(xc)) then
         call realloc(xc,2*np)
         call realloc(yc,2*np)
         call realloc(pic,2*np)
         call realloc(pjc,2*np)
      end if
      xc(np) = xx
      yc(np) = yy
      pic(np) = pi
      pjc(np) = pj

    end subroutine add_point
  end subroutine hallarpuntos

  !> Determines the connectivity of the np contour points xc, yc
  !> (grid indices pic, pjc; see hallarpuntos) and adds the lines,
  !> with isovalue index iso, to the nline lines with npt points in
  !> lptr, xy, liso (see rhoplot_contour_lines), in the orthogonal
  !> frame of the plane (calpha = cosine of the angle of its sides).
  subroutine ordenarpuntos(np,xc,yc,pic,pjc,calpha,iso,nline,npt,lptr,xy,liso)
    use param, only: one, half, zero
    use types, only: realloc
    real*8, parameter :: eps = 0.10d0

    integer, intent(in) :: np
    real*8, intent(in) :: xc(:), yc(:), pic(:), pjc(:)
    real*8, intent(in) :: calpha
    integer, intent(in) :: iso
    integer, intent(inout) :: nline, npt
    integer, allocatable, intent(inout) :: lptr(:)
    real*8, allocatable, intent(inout) :: xy(:,:)
    integer, allocatable, intent(inout) :: liso(:)

    real*8 :: salpha

    logical :: cerrada, primerabusqueda, hallado, incompleta
    integer :: puntoinicial
    integer :: puntofinal, puntoactual, salto, nptoscurva
    integer :: nptosestudiados, npuntos
    ! allocatable: np is not bounded, and these could not fit in the stack
    logical, allocatable :: lc(:)
    integer, allocatable :: punto(:)
    real*8, allocatable :: x(:), y(:)
    integer :: k, n1
    real*8  :: pi0, pj0, pi1, pj1, pi2, pj2, si1, sj1

    ! inline functions
    logical :: adyacentes
    adyacentes(pi0,pj0,pi1,pj1,si1,sj1)=(abs(abs(pi0-pi1)-si1) < eps).and.&
       (abs(abs(pj0-pj1)-sj1) < eps)

    ! initialize
    npuntos = np
    allocate(lc(np),punto(-np-1:np+1),x(np+1),y(np+1))
    lc = .false.
    nptosestudiados = 0

    ! run over all points
    x = 0d0
    y = 0d0
    n1 = 1
    do while (nptosestudiados.lt.npuntos)

       ! search for a non-used point and start a curve
       k = n1
       do while (k.le.npuntos)
          if (.not.lc(k)) exit
          k = k+1
       enddo
       if (k.gt.npuntos) then
          return
       end if
       ! the isoline starts at k
       n1 = k

       lc(n1) = .true.
       pi1 = pic(n1)
       pj1 = pjc(n1)

       ! initialize search vars.
       puntoinicial = 0
       puntofinal = 0
       puntoactual = 0
       punto(puntoactual) = n1
       salto = 1
       primerabusqueda = .true.
       incompleta = .true.
       cerrada = .false.

       ! search
       do while (incompleta)
          hallado = .true.
          do while (hallado)
             hallado = .false.

             ! (pi1,pj1) is the last found point: a crossing of a column
             ! (integer pi1) continues to the next column, a crossing of
             ! a row (integer pj1) to the next row, and either to a
             ! crossing of the other kind in the same cell
             si1 = zero
             sj1 = zero
             if (abs(pi1-nint(pi1)) <= eps) si1 = one
             if (abs(pj1-nint(pj1)) <= eps) sj1 = one
             k = n1
             do while ((.not.hallado) .and. (k.lt.npuntos))
                k = k+1
                if (.not.lc(k)) then
                   pi2 = pic(k)
                   pj2 = pjc(k)
                   if (adyacentes(pi1,pj1,pi2,pj2,half,half) .or. adyacentes(pi1,pj1,pi2,pj2,si1,sj1)) then
                      hallado = .true.
                      puntoactual = puntoactual+salto
                      punto(puntoactual) = k
                      puntoinicial = min(puntoinicial,puntoactual)
                      puntofinal = max(puntofinal,puntoactual)
                      lc(k) = .true.
                      pi1 = pi2
                      pj1 = pj2
                   endif
                endif
             enddo
          enddo

          ! no adyacent point found. Probe if it is a closed or open curve
          if ((puntofinal-puntoinicial+1).gt.2) then
             pi0 = pic(punto(puntoinicial))
             pj0 = pjc(punto(puntoinicial))
             pi1 = pic(punto(puntofinal))
             pj1 = pjc(punto(puntofinal))
             si1 = zero
             sj1 = zero
             if (abs(pi1-nint(pi1)) <= eps) si1 = one
             if (abs(pj1-nint(pj1)) <= eps) sj1 = one
             if (adyacentes(pi0,pj0,pi1,pj1,half,half) .or. adyacentes(pi0,pj0,pi1,pj1,si1,sj1)) &
                cerrada = .true.
          endif

          ! closed
          if (cerrada) then
             incompleta = .false.
             puntofinal = puntofinal+1
             punto(puntofinal) = punto(puntoinicial)
             ! open -> back to the first point to explore the other branch
          else if (primerabusqueda) then
             primerabusqueda = .false.
             puntoactual = 0
             salto = -1
             pi1 = pic(punto(puntoactual))
             pj1 = pjc(punto(puntoactual))
             ! curve is complete
          else
             incompleta = .false.
          endif
       enddo

       ! write
       nptoscurva = puntofinal-puntoinicial+1
       do k = puntoinicial, puntofinal
          x(k-puntoinicial+1) = xc(punto(k))
          y(k-puntoinicial+1) = yc(punto(k))
       enddo

       ! transform to non-orthogonal coordinates
       salpha = sqrt(1d0-calpha**2)
       x = x + y * calpha
       y = y * salpha

       call add_line(nptoscurva)

       ! update number of points
       if (cerrada) nptoscurva = nptoscurva-1
       nptosestudiados = nptosestudiados+nptoscurva
    enddo

  contains
    !> Add the line in x(1:n), y(1:n) to the output.
    subroutine add_line(n)
      integer, intent(in) :: n

      integer :: kk

      if (npt + n > size(xy,2)) call realloc(xy,2,max(2*size(xy,2),npt+n))
      if (nline + 2 > size(lptr)) call realloc(lptr,2*size(lptr))
      if (nline + 1 > size(liso)) call realloc(liso,2*size(liso))
      do kk = 1, n
         xy(1,npt+kk) = x(kk)
         xy(2,npt+kk) = y(kk)
      end do
      npt = npt + n
      nline = nline + 1
      liso(nline) = iso
      lptr(nline+1) = npt + 1

    end subroutine add_line
  end subroutine ordenarpuntos

  !> Write (x(n),y(n)) curve in luw.
  subroutine linea(x,y,n,luw,ziso)
    use global, only: dunit0, iunit
    use tools_io, only: string
    integer, intent(in) :: n
    real*8, dimension(n), intent(in) :: x, y
    integer, intent(in) :: luw
    real*8, intent(in) :: ziso

    integer :: i

    write (luw,*)
    write (luw,'("# z = ",A)') string(ziso,'e',20,14)
    do i = 1, n
       write (luw,20) x(i) * dunit0(iunit), y(i) * dunit0(iunit)
    enddo
20  format (1p, 2(" ",e15.8))

  end subroutine linea

  !> Trace the gradient paths of the reference field from the origins
  !> (orig(1:norig)) and write them to the udat logical unit, on the
  !> plot region rg.
  subroutine plotvec(rg,norig,orig,udat)
    use systemmod, only: sy
    use flux, only: flux_seed, flux_path, flux_seeds_circle, flux_seeds_cut, flux_trace
    use global, only: dunit0, iunit, iunitname0, prunedist
    use tools_io, only: uout, string, ioj_right, ioj_left
    type(plot_region), intent(in) :: rg
    integer, intent(in) :: norig
    type(grdvec_origin), intent(in) :: orig(:)
    integer, intent(in) :: udat

    integer :: i, j, iorig, ntotpts
    real*8 :: xy(2), xc(3)
    integer, allocatable :: nseed(:), irank(:), isig(:)
    real*8, allocatable :: xprint(:,:)
    type(flux_seed), allocatable :: seeds(:)
    type(flux_path), allocatable :: paths(:)

    allocate(nseed(0:norig),irank(norig),isig(norig),xprint(3,norig),seeds(0))

    ! the list of origins, and the seeds of their paths: those of
    ! origin i are nseed(i-1)+1 to nseed(i)
    write (uout,'("+ List of critical points that act as in-plane gradient path generators")')
    write (uout,'("# i       xcrys        ycrys        zcrys    iatr   up down     xplane       yplane")')
    nseed = 0
    do iorig = 1, norig
       xc = sy%c%x2c(orig(iorig)%x)
       xy = rg%xy(rg%uvh(xc)) * dunit0(iunit)

       ! the coordinates of the origin in the output: crystallographic
       ! (crystals) or molecular (molecules)
       xprint(:,iorig) = orig(iorig)%x
       if (sy%c%ismolecule) xprint(:,iorig) = (xc + sy%c%molx0) * dunit0(iunit)
       write (uout,'(99(A,"  "))') string(iorig,length=5,justify=ioj_left), &
          (string(xprint(j,iorig),'f',decimal=6,length=11,justify=4),j=1,3),&
          string(merge(1,0,orig(iorig)%around),length=3,justify=ioj_right), &
          string(orig(iorig)%nup,length=3,justify=ioj_right), &
          string(orig(iorig)%ndown,length=3,justify=ioj_right), &
          (string(xy(j),'f',decimal=6,length=11,justify=4),j=1,2)

       if (orig(iorig)%around) then
          irank(iorig) = 3
          isig(iorig) = merge(3,-3,orig(iorig)%nup > 0)
          call flux_seeds_circle(xc,+1,orig(iorig)%nup,rg%e1,rg%e2,seeds)
          call flux_seeds_circle(xc,-1,orig(iorig)%ndown,rg%e1,rg%e2,seeds)
       else
          call flux_seeds_cut(sy%f(sy%iref),xc,orig(iorig)%nup,orig(iorig)%ndown,rg%en,seeds,&
             irank(iorig),isig(iorig))
       end if
       nseed(iorig) = size(seeds,1)
    end do
    write (uout,*)

    ! trace the paths
    call flux_trace(sy%f(sy%iref),seeds,paths,prunedist)

    ! write the data file
    write (udat,'("# Gradient path information")')
    write (udat,'("# u(",A,") v(",A,") x(",A,") y(",A,") z(",A,") color")') (trim(iunitname0(iunit)),j=1,5)

    write (uout,'("+ List of gradient paths traced")')
    write (uout,'("# i       xcrys        ycrys        zcrys        type    up down    pts")')
    do iorig = 1, norig
       ntotpts = 0
       do i = nseed(iorig-1)+1, nseed(iorig)
          call wrtpath(paths(i)%p,rg,udat)
          ntotpts = ntotpts + size(paths(i)%p,1)
       end do
       write (uout,'(4(A,"  "),"(",A,",",A,") ",3(A,"  "))') &
          string(iorig,length=5,justify=ioj_left), &
          (string(xprint(j,iorig),'f',decimal=6,length=11,justify=4),j=1,3),&
          string(irank(iorig),length=3,justify=ioj_right),&
          string(isig(iorig),length=3,justify=ioj_right),&
          string(orig(iorig)%nup,length=3,justify=ioj_right),&
          string(orig(iorig)%ndown,length=3,justify=ioj_right),&
          string(ntotpts,length=5,justify=ioj_right)
    end do
    write (uout,*)

  end subroutine plotvec

  !> Write the gradient path p to the udat logical unit, projected on
  !> the plot plane and clipped at the limits of the plot region rg.
  subroutine wrtpath(p,rg,udat)
    use systemmod, only: sy
    use global, only: prunedist, dunit0, iunit
    use types, only: gpathp
    use param, only: jmlcol, icrd_crys
    type(gpathp), intent(in) :: p(:)
    type(plot_region), intent(in) :: rg
    integer, intent(in) :: udat

    integer :: i, n, nid1, nid2, iz, rgb(3), icol
    real*8 :: dist1, dist2, dd
    real*8 :: uvh0(3), uvh1(3), dx(3), t0, t1
    logical :: wasblank, visible

    n = size(p,1)
    if (n == 0) return

    ! identify the endpoints
    nid1 = sy%c%identify_atom(p(1)%x,icrd_crys,dist=dist1,distmax=1.1d0*prunedist)
    nid2 = sy%c%identify_atom(p(n)%x,icrd_crys,dist=dist2,distmax=1.1d0*prunedist)
    rgb = (/0,0,0/)
    if (nid1 > 0 .and. (dist1 < dist2 .or. nid2 == 0)) then
       iz = sy%c%spc(sy%c%atcel(nid1)%is)%z
       if (iz /= 1) rgb = jmlcol(:,iz)
    elseif (nid2 > 0 .and. (dist2 < dist1 .or. nid1 == 0)) then
       iz = sy%c%spc(sy%c%atcel(nid2)%is)%z
       if (iz /= 1) rgb = jmlcol(:,iz)
    endif
    icol = (rgb(1) * 256 + rgb(2)) * 256 + rgb(3)

    write (udat,*)
    write (udat,*)
    dd = dunit0(iunit)

    ! a path with only one point
    uvh1 = rg%uvh(p(1)%r)
    if (n == 1) then
       if (all(uvh1(1:2) >= -epsdis) .and. all(uvh1(1:2) <= 1d0 + epsdis)) call write_point(p(1)%r)
       return
    end if

    ! run over the segments of the path
    wasblank = .true.
    do i = 2, n
       ! the segment from point i-1 to point i in the coordinates of
       ! the plot region
       uvh0 = uvh1
       uvh1 = rg%uvh(p(i)%r)

       ! the part of the segment inside the plot region: from t0 to
       ! t1, with t = 0 at point i-1 and t = 1 at point i
       call rg%clip(uvh0,uvh1,visible,t0,t1)
       if (.not.visible) then
          ! the whole segment is outside
          if (.not.wasblank) write (udat,*)
          wasblank = .true.
       else
          ! the start of a new piece of the path, then the end of
          ! the segment; the piece ends here if the path leaves the region
          dx = p(i)%r - p(i-1)%r
          if (wasblank) call write_point(p(i-1)%r + t0 * dx)
          wasblank = (t1 < 1d0)
          if (wasblank) then
             call write_point(p(i-1)%r + t1 * dx)
             write (udat,*)
          else
             call write_point(p(i)%r)
          end if
       end if
    enddo

  contains

    !> Write the point x0 (Cartesian) of the path: its coordinates
    !> in the plot, and in space.
    subroutine write_point(x0)
      real*8, intent(in) :: x0(3)

      integer :: j
      real*8 :: x(3), xy(2)

      xy = rg%xy(rg%uvh(x0))
      ! Cartesian coordinates: those of the molecule, in a molecule
      x = x0 + sy%c%molx0
      write (udat,'(2f15.9,1p,3e15.6,I10)') xy*dd, (x(j)*dd, j = 1, 3), icol

    end subroutine write_point

  end subroutine wrtpath

  !> Check the candidate critical points (cand(1:ncand)): remove
  !> repeated points, check that those entered by the user (CHECK)
  !> are critical points, and find the copies of each that are closer
  !> than hmax to the plot region rg with its sides scaled by scx and
  !> scy, which are added to the origins of gradient paths
  !> (orig(1:norig)). The candidates from the list of critical points
  !> are not tested: a critical point of a field on a grid that comes
  !> from a symmetry operation may not have a zero gradient.
  subroutine autochk(rg,hmax,scx,scy,ncand,cand,norig,orig)
    use systemmod, only: sy
    use global, only: dunit0, iunit
    use tools_io, only: uout, string, ioj_left, ioj_right
    use types, only: scalar_value, field_evaluation_avail
    type(plot_region), intent(in) :: rg
    real*8, intent(in) :: hmax, scx, scy
    integer, intent(in) :: ncand
    type(grdvec_candidate), allocatable, intent(inout) :: cand(:)
    integer, intent(inout) :: norig
    type(grdvec_origin), allocatable, intent(inout) :: orig(:)

    integer :: i, j, ncopies, iup, idn
    integer, allocatable :: lvec(:,:)
    real*8  :: xp(3), xout(3), hmin
    real*8, allocatable :: uvh(:,:)
    type(scalar_value) :: res
    type(field_evaluation_avail) :: request
    logical, allocatable :: rejected(:)

    !
    write (uout,'("+ List of candidate in-plane CPs")')
    write (uout,'("# cp       x           y           z")')
    do i = 1, ncand
       if (.not.sy%c%ismolecule) cand(i)%x = cand(i)%x - floor(cand(i)%x)
       xout = cand(i)%x
       if (sy%c%ismolecule) xout = (sy%c%x2c(xout) + sy%c%molx0) * dunit0(iunit)
       write (uout,'("  ",4(A,"  "))') string(i,length=3,justify=ioj_left), &
          (string(xout(j),'f',10,6,ioj_right),j=1,3)
    enddo
    write (uout,*)

    write (uout,'("+ Pruning actions on the in-plane CP list")')
    call request%field_nder2()
    allocate(rejected(ncand))
    rejected = .false.
    do i = 1, ncand
       if (rejected(i)) cycle

       !.discard repeated points; the one that stays is from the CP
       !.list if any of them is, and takes the number of paths of a
       !.repeated point if it has none of its own
       do j = i+1, ncand
          if (rejected(j)) cycle
          if (sy%c%are_close(cand(j)%x,cand(i)%x,epsf)) then
             write (uout,'("  CP ",A," is equivalent to ",A," -> Rejected!")') string(j), string(i)
             rejected(j) = .true.
             if (cand(j)%fromlist) cand(i)%fromlist = .true.
             if (cand(i)%nup == 0 .and. cand(i)%ndown == 0) then
                cand(i)%nup = cand(j)%nup
                cand(i)%ndown = cand(j)%ndown
             end if
          endif
       enddo

       !.Get the properties
       xp = sy%c%x2c(cand(i)%x)
       call sy%f(sy%iref)%grd(xp,request,res,periodic=.not.sy%c%ismolecule)
       if (cand(i)%fromlist) then
          ! from the CP list: its type is that of the field at the
          ! point or, failing that, the type in the list
          if (res%valid .and. res%r == 3) cand(i)%typ = res%s
       elseif (.not.res%valid) then
          write (uout,'("  CP ",A," has an invalid value -> Rejected!")') string(i)
          cycle
       elseif (res%gfmod > grpcpeps) then
          write (uout,'("  CP ",A," has a large gradient: ",A," -> Rejected!")') &
             string(i), string(res%gfmod,'e',decimal=6)
          cycle
       else
          cand(i)%typ = res%s
       endif

       !.The paths from each copy of this point: those given by the
       !.user or the default of its type
       iup = 2
       idn = 2
       if (cand(i)%nup > 0 .or. cand(i)%ndown > 0) then
          iup = cand(i)%nup
          idn = cand(i)%ndown
       elseif (cand(i)%typ == -3) then
          iup = 0
          idn = 36
       elseif (cand(i)%typ == +3) then
          iup = 36
          idn = 0
       end if

       !.The copies close to the plot region are origins of gradient paths
       call rg%copies(sy%c,cand(i)%x,scx,scy,hmax,ncopies,lvec,uvh,hmin)
       do j = 1, ncopies
          call add_origin(norig,orig,cand(i)%x + real(lvec(:,j),8),abs(cand(i)%typ) == 3,iup,idn)
       end do
       write (uout,'("  CP ",A," created ",A," copies in plane (hmin = ",A,")")') &
          string(i), string(ncopies), string(hmin,'f',decimal=6)
    end do
    write (uout,*)

  end subroutine autochk

  !> Add a point to the list of candidate critical points of GRDVEC
  !> (cand(1:ncand)); see grdvec_candidate for the rest of the arguments.
  subroutine add_candidate(ncand,cand,x,typ,nup,ndown,fromlist)
    integer, intent(inout) :: ncand
    type(grdvec_candidate), allocatable, intent(inout) :: cand(:)
    real*8, intent(in) :: x(3)
    integer, intent(in) :: typ, nup, ndown
    logical, intent(in) :: fromlist

    type(grdvec_candidate), allocatable :: aux(:)

    if (ncand >= size(cand,1)) then
       allocate(aux(2*ncand+10))
       aux(1:ncand) = cand(1:ncand)
       call move_alloc(aux,cand)
    end if
    ncand = ncand + 1
    cand(ncand) = grdvec_candidate(x,typ,nup,ndown,fromlist)

  end subroutine add_candidate

  !> Add a point to the list of origins of gradient paths of GRDVEC
  !> (orig(1:norig)); see grdvec_origin for the rest of the arguments.
  subroutine add_origin(norig,orig,x,around,nup,ndown)
    integer, intent(inout) :: norig
    type(grdvec_origin), allocatable, intent(inout) :: orig(:)
    real*8, intent(in) :: x(3)
    logical, intent(in) :: around
    integer, intent(in) :: nup, ndown

    type(grdvec_origin), allocatable :: aux(:)

    if (norig >= size(orig,1)) then
       allocate(aux(2*norig+10))
       aux(1:norig) = orig(1:norig)
       call move_alloc(aux,orig)
    end if
    norig = norig + 1
    orig(norig) = grdvec_origin(x,around,nup,ndown)

  end subroutine add_origin

  !> Writes the "label" file to rootname-label.gnu. The labels file
  !> contains the list of critical points contained in the plot
  !> region rg and closer than hmax to its plane, ready to be read in
  !> gnuplot.
  subroutine write_fichlabel(rootname,rg,hmax)
    use global, only: dunit0, iunit
    use systemmod, only: sy
    use tools_io, only: uout, string, fopen_write, fclose, nameguess
    character*(*), intent(in) :: rootname
    type(plot_region), intent(in) :: rg
    real*8, intent(in) :: hmax

    character(len=:), allocatable :: fichlabel
    integer :: i, j, n, lul
    integer, allocatable :: lvec(:,:)
    real*8 :: xy(2), hmin
    real*8, allocatable :: uvh(:,:)
    character*2 :: cpletter

    fichlabel = trim(rootname) // "-label.gnu"

    write (uout,'("* Name of the labels file: ",a)') string(fichlabel)
    write (uout,*)

    ! Create labels file
    lul = fopen_write(fichlabel)
    do i = 1, sy%f(sy%iref)%ncpcel
       call rg%copies(sy%c,sy%f(sy%iref)%cpcel(i)%x,1d0,1d0,hmax,n,lvec,uvh,hmin)
       if (n == 0) cycle

       ! assign cp letter, check if it is a nucleus
       select case (sy%f(sy%iref)%cpcel(i)%typ)
       case (3)
          cpletter = "c"
       case (1)
          cpletter = "r"
       case (-1)
          cpletter = "b"
       case default
          if (sy%f(sy%iref)%cpcel(i)%isnuc) then
             cpletter = nameguess(sy%c%spc(sy%c%at(sy%f(sy%iref)%cpcel(i)%idx)%is)%z,.true.)
          else
             cpletter = "n"
          endif
       end select
       do j = 1, n
          xy = rg%xy(uvh(:,j)) * dunit0(iunit)
          write (lul,'(3a,f12.6,a,f12.6,a)') 'set label "',trim(cpletter),'" at ',xy(1),&
             ',',xy(2),' center front'
       end do
    end do
    call fclose(lul)

  end subroutine write_fichlabel

  !> Writes the gnuplot file rootname.gnu. If dolabels, write the
  !> labels file too. If docontour, write the .iso (postivie iso
  !> -values) and the .neg.iso (negative iso-values). If dograds,
  !> write the file containing the gradient paths. isneg = there are
  !> negative contours.
  subroutine write_fichgnu(rootname,rg,dolabels,docontour,dograds,isneg)
    use global, only: iunitname0, iunit, dunit0
    use tools_io, only: uout, string, fopen_write, string, fclose
    character*(*), intent(in) :: rootname
    type(plot_region), intent(in) :: rg
    logical, intent(in) :: dolabels, docontour, dograds, isneg

    integer :: lun
    character(len=:), allocatable :: fichgnu, fichlabel, fichiso, fichiso1, fichgrd
    character(len=:), allocatable :: swri
    real*8 :: dd

    dd = dunit0(iunit)
    fichgnu = trim(rootname) // '.gnu'
    fichlabel = trim(rootname) // "-label.gnu"
    fichiso = trim(rootname) // ".iso"
    fichiso1 = trim(rootname) // ".neg.iso"
    fichgrd = trim(rootname) // ".dat"

    write (uout,'("* Name of the gnuplot script file: ",a/)') string(fichgnu)

    lun=fopen_write(fichgnu)

    write (lun,*) "set terminal postscript eps color enhanced size 10,7 'Helvetica' 40"
    write (lun,*) "set style line 1 lt 1 lc rgbcolor variable lw 4"
    write (lun,*) 'set style line 2 lt 1 lc rgbcolor "#007700"'
    write (lun,*) 'set style line 3 lt 4 lc rgbcolor "#0000ff"'
    write (lun,*) 'set output "' // trim(rootname) // '.eps"'
    write (lun,*) 'set size ratio -1'
    write (lun,*) 'unset key'
    ! title
    write (lun,*) 'set xlabel "x (',trim(iunitname0(iunit)),' )"'
    write (lun,*) 'set ylabel "y (',trim(iunitname0(iunit)),' )"'
    ! ranges
    write (lun,18) min(0d0,rg%rb*rg%cosab)*dd, max(rg%ra,rg%ra+rg%rb*rg%cosab)*dd, 0d0,&
       rg%rb*rg%sinab*dd
    ! labels
    if (dolabels) &
       write (lun,*) 'load "',string(fichlabel),'"'
    ! contours
    swri = ""
    if (docontour) then
       swri = trim(swri) // """" // string(fichiso) // """ with lines ls 2"
       if (isneg) &
          swri = trim(swri) // ", """ // string(fichiso1) // """ with lines ls 3"
       if (dograds) swri = trim(swri) // ", "
    end if
    if (dograds) then
       swri = swri // """" // string(fichgrd) // """ u 1:2:6 with lines ls 1"
    end if

    write (lun,'("plot ",A)') swri
    call fclose(lun)

18  format (' set xrange [',f7.3,':',f7.3,'] '/' set yrange [',f7.3,':',f7.3,']')

  end subroutine write_fichgnu

end submodule proc
