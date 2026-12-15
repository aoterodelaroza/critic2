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

! Calculate the STM map of the surface slab in the input using the
! Tersoff-Hamann approximation and either a constant height or a constant
! current. The reference field is assumed to be the DOS at the Fermi level
! (although the density will also give reasonable results).
submodule (stm) proc
  implicit none

  !xx! private procedures
  ! function mode_string(opts,fr) result(str)
  ! subroutine write_data_header(fid,s,opts,fr)
  ! function point_signal(s,opts,fr,x2,ok) result(f)
  ! function height_signal(fr,z,ok) result(f)
  ! function plane_xy(s,fr,x1,x2) result(xy)
  ! function line_point(x0,x1,i,nn) result(x)
  ! function height_bisect(s,id,fr,x,rho0,ok) result(z)
  ! function height_grid(g,fr,i1,i2,rho0,ok) result(z)

  ! names of the crystallographic axes
  character*1, parameter :: laxis(3) = (/"a","b","c"/)

  ! the angles of the vacuum axis with the other two are right if
  ! they differ from 90 degrees by less than this (degrees)
  real*8, parameter :: angle_eps = 1d-2

contains

  !> Driver of the STM keyword: read the options in line, calculate
  !> the STM signal of the reference field on the surface plane (or
  !> along a line on it) and write the data file and the gnuplot
  !> script.
  module subroutine stm_driver(line)
    use systemmod, only: sy
    use citations, only: cite_print, cite_stm_1985
    use global, only: eval_next, fileroot, abort_requested
    use tools_io, only: ferror, faterr, uout, lgetword, equal, string

    character*(*), intent(inout) :: line

    type(stm_options) :: opts
    type(stm_frame) :: fr
    character(len=:), allocatable :: word, fname, errmsg, face
    logical :: ok, doline
    integer :: lp, nn, nfail
    real*8 :: rtmp, x0(2), x1(2)
    real*8, allocatable :: ff(:,:), fl(:)

    if (sy%c%ismolecule) then
       call ferror("stm_driver","STM can not be used with molecules",faterr,syntax=.true.)
       return
    end if

    ! header
    write (uout,'("* Scanning tunneling microscopy plots ")')
    call cite_print((/cite_stm_1985/))

    ! defaults
    opts%ifield = sy%iref
    doline = .false.
    x0 = 0d0
    x1 = 1d0
    nn = 201

    ! parse the input and check sanity
    lp = 1
    do while(.true.)
       word = lgetword(line,lp)
       if (equal(word,"current")) then
          opts%iscur = .true.
          ok = eval_next(rtmp,line,lp)
          if (ok) opts%rcur = rtmp
       elseif (equal(word,"height")) then
          opts%iscur = .false.
          ok = eval_next(rtmp,line,lp)
          if (ok) then
             opts%autohei = .false.
             opts%rhei = rtmp
          end if
       elseif (equal(word,"top")) then
          ok = eval_next(opts%rtop,line,lp)
          if (.not.ok) then
             call ferror('stm_driver','Wrong syntax in STM/TOP',faterr,syntax=.true.)
             return
          end if
          opts%autotop = .false.
       elseif (equal(word,"face")) then
          word = lgetword(line,lp)
          if (equal(word,"upper")) then
             opts%lower = .false.
          elseif (equal(word,"lower")) then
             opts%lower = .true.
          else
             call ferror('stm_driver','Wrong syntax in STM/FACE',faterr,syntax=.true.)
             return
          end if
       elseif (equal(word,"npts")) then
          ok = eval_next(opts%np(1),line,lp)
          ok = ok .and. eval_next(opts%np(2),line,lp)
          if (ok) ok = all(opts%np > 0)
          if (.not.ok) then
             call ferror('stm_driver','Wrong syntax in STM/NPTS',faterr,syntax=.true.)
             return
          end if
       elseif (equal(word,"cells").or.equal(word,"cell")) then
          ok = eval_next(opts%nx(1),line,lp)
          ok = ok .and. eval_next(opts%nx(2),line,lp)
          if (ok) ok = all(opts%nx > 0)
          if (.not.ok) then
             call ferror('stm_driver','Wrong syntax in STM/CELLS',faterr,syntax=.true.)
             return
          end if
       elseif (equal(word,"line")) then
          doline = .true.
          ok = eval_next(x0(1),line,lp)
          ok = ok .and. eval_next(x0(2),line,lp)
          ok = ok .and. eval_next(x1(1),line,lp)
          ok = ok .and. eval_next(x1(2),line,lp)
          ok = ok .and. eval_next(nn,line,lp)
          if (ok) ok = (nn >= 2)
          if (.not.ok) then
             call ferror('stm_driver','Wrong syntax in STM/LINE',faterr,syntax=.true.)
             return
          end if
       elseif (len_trim(word) > 0) then
          call ferror('stm_driver','Unknown extra keyword',faterr,line,syntax=.true.)
          return
       else
          exit
       end if
    end do

    ! the vacuum axis, the surface and the default options
    call stm_setup(sy,opts,fr,errmsg)
    if (len_trim(errmsg) > 0) then
       call ferror('stm_driver',errmsg,faterr,syntax=.true.)
       return
    end if
    face = ""
    if (fr%dir < 0) face = " (lower face of the slab)"
    write (uout,'("  Vacuum along the ",A," axis; surface",A," at ",A,"-axis coord. = ",A)') &
       laxis(fr%ix), face, laxis(fr%ix), trim(string(fr%rsurf - floor(fr%rsurf),'f',8,4))

    if (.not.doline) then
       ! calculate the STM signal in a plane
       write (uout,'("  Mode: ",A)') mode_string(opts,fr)
       write (uout,'("  In-plane points: ",A,", ",A)') string(fr%np(1)), string(fr%np(2))
       call stm_map(sy,opts,fr,ff,nfail)
       if (abort_requested) then
          write (uout,'("+ The calculation was cancelled: no file was written."/)')
          return
       end if
       if (nfail > 0) then
          call ferror('stm_driver','Could not find the target density over ' // string(nfail) //&
             ' of the ' // string(fr%np(1)*fr%np(2)) // ' points of the plane',faterr,syntax=.true.)
          return
       end if

       ! write the data to a file
       fname = trim(fileroot) // "_stm.dat"
       write (uout,'("+ Name of the STM data file: ",A)') string(fname)
       call stm_write_map(sy,opts,fr,ff,fname,errmsg)
       if (len_trim(errmsg) > 0) then
          call ferror('stm_driver',errmsg,faterr,syntax=.true.)
          return
       end if

       ! write the gnuplot script
       fname = trim(fileroot) // "_stm.gnu"
       write (uout,'("+ Name of the STM gnuplot script: ",A)') string(fname)
       call stm_write_gnu(sy,opts,fr,fname,trim(fileroot) // "_stm.dat",trim(fileroot) // "_stm.eps",errmsg)
       if (len_trim(errmsg) > 0) then
          call ferror('stm_driver',errmsg,faterr,syntax=.true.)
          return
       end if
    else
       ! calculate the STM signal along a line
       call stm_line(sy,opts,fr,x0,x1,nn,fl,nfail)
       if (abort_requested) then
          write (uout,'("+ The calculation was cancelled: no file was written."/)')
          return
       end if
       if (nfail > 0) then
          call ferror('stm_driver','Could not find the target density over ' // string(nfail) //&
             ' of the ' // string(nn) // ' points of the line',faterr,syntax=.true.)
          return
       end if

       ! write the line to a file
       fname = trim(fileroot) // "_stm_line.dat"
       write (uout,'("+ Name of the STM data file (line): ",A)') string(fname)
       call stm_write_line(sy,opts,fr,x0,x1,fl,fname,errmsg)
       if (len_trim(errmsg) > 0) then
          call ferror('stm_driver',errmsg,faterr,syntax=.true.)
          return
       end if
    endif

    ! final blank line
    write (uout,*)

  end subroutine stm_driver

  !> Prepare the STM calculation of system s with options opts: find
  !> the vacuum axis (the first of c, b, a that has a vacuum, as the
  !> rest of the program understands it: an empty gap longer than
  !> iperiod_vacthr, and is perpendicular to the other two) and the
  !> surface (the last atom before the vacuum or, for the lower face,
  !> the first one after it), and set the options left to their
  !> defaults (reference for the heights, constant-height plane,
  !> number of points). Returns a non-empty errmsg if the STM signal
  !> cannot be calculated in this system.
  module subroutine stm_setup(s,opts,fr,errmsg)
    use systemmod, only: system
    use fieldmod, only: type_grid
    use crystalmod, only: iperiod_vacthr
    type(system), intent(in) :: s
    type(stm_options), intent(in) :: opts
    type(stm_frame), intent(out) :: fr
    character(len=:), allocatable, intent(out) :: errmsg

    integer :: i, id
    real*8 :: v1(3), v2(3)
    logical :: isvac(3), isperp(3)

    errmsg = ""
    if (s%c%ismolecule) then
       errmsg = "STM can not be used with molecules"
       return
    end if
    id = opts%ifield
    if (.not.s%goodfield(id)) then
       errmsg = "The field for the STM calculation is not defined"
       return
    end if

    ! the vacuum axis: the first of c, b, a with a vacuum and
    ! perpendicular to the other two axes (angle i is the one between
    ! the other two axes, so those of axis i are the other two angles)
    isvac = (s%c%vaclength > iperiod_vacthr)
    do i = 1, 3
       isperp(i) = all(abs(s%c%bb - 90d0) <= angle_eps .or. (/1,2,3/) == i)
    end do
    fr%ix = 0
    do i = 3, 1, -1
       if (isvac(i) .and. isperp(i)) then
          fr%ix = i
          exit
       end if
    end do
    if (fr%ix == 0) then
       if (any(isvac)) then
          errmsg = "The vacuum axis is not perpendicular to the other two axes"
       else
          errmsg = "Could not detect vacuum for STM calculation"
       end if
       return
    end if

    ! the in-plane axes and the frame of the plane
    fr%ip = pack((/1,2,3/),(/1,2,3/) /= fr%ix)
    v1 = s%c%m_x2c(:,fr%ip(1))
    v2 = s%c%m_x2c(:,fr%ip(2))
    fr%e(:,1) = v1 / norm2(v1)
    v2 = v2 - dot_product(v2,fr%e(:,1)) * fr%e(:,1)
    fr%e(:,2) = v2 / norm2(v2)

    ! the surface, the middle of the vacuum, and the other face of
    ! the slab: the vacuum goes from vacbot (the upper face of the
    ! slab) up to vactop (the lower face of its next image)
    fr%axlen = s%c%aa(fr%ix)
    fr%rvac = 0.5d0 * (s%c%vacbot(fr%ix) + s%c%vactop(fr%ix))
    if (opts%lower) then
       fr%dir = -1
       fr%rsurf = s%c%vactop(fr%ix)
       fr%rbot = s%c%vacbot(fr%ix) + 1d0
    else
       fr%dir = 1
       fr%rsurf = s%c%vacbot(fr%ix)
       fr%rbot = s%c%vactop(fr%ix) - 1d0
    end if

    ! the reference for the heights (its lattice image in the period
    ! of the axis that ends in the middle of the vacuum and has the
    ! slab in it, because the heights are not reduced to the cell)
    ! and the constant-height plane (by default, in the cell)
    if (opts%autotop) then
       fr%rtop = fr%rsurf
    else
       fr%rtop = opts%rtop - fr%dir * ceiling(fr%dir * (opts%rtop - fr%rvac))
    end if
    if (opts%autohei) then
       fr%rhei = fr%rsurf + fr%dir / fr%axlen
       fr%rhei = fr%rhei - floor(fr%rhei)
    else
       fr%rhei = opts%rhei
    end if

    ! the points in the plane
    fr%isgrid = .false.
    if (all(opts%np > 0)) then
       fr%np = opts%np
    elseif (s%f(id)%type == type_grid) then
       fr%np = s%f(id)%grid%n(fr%ip)
       fr%isgrid = .not.s%f(id)%grid%partial
    else
       fr%np = 51
    end if

  end subroutine stm_setup

  !> Calculate the STM signal of system s on the points of the surface
  !> plane, with the options opts and the frame fr from stm_setup.
  !> Returns ff(np(1),np(2)): the value at the point with coordinates
  !> (i-1)/np(1), (j-1)/np(2) along the in-plane axes. In constant
  !> current mode, the height of the tip over the reference, in
  !> angstrom; in constant height mode, the value of the field (never
  !> negative). nfail is the number of points over which the field
  !> does not take the constant-current value between the middle of
  !> the vacuum and the other face of the slab; their value is NaN. If
  !> the calculation is cancelled (abort_requested), the rows left
  !> are zero.
  module subroutine stm_map(s,opts,fr,ff,nfail)
    use systemmod, only: system
    use global, only: abort_poll
    type(system), intent(inout) :: s
    type(stm_options), intent(in) :: opts
    type(stm_frame), intent(in) :: fr
    real*8, allocatable, intent(out) :: ff(:,:)
    integer, intent(out) :: nfail

    integer :: i, j
    real*8 :: z
    logical :: ok

    nfail = 0
    allocate(ff(fr%np(1),fr%np(2)))
    ff = 0d0

    !$omp parallel do private(j,z,ok) reduction(+:nfail) schedule(dynamic)
    do i = 1, fr%np(1)
       if (abort_poll()) cycle
       do j = 1, fr%np(2)
          if (opts%iscur .and. fr%isgrid) then
             z = height_grid(s%f(opts%ifield)%grid,fr,i,j,opts%rcur,ok)
             ff(i,j) = height_signal(fr,z,ok)
          else
             ff(i,j) = point_signal(s,opts,fr,(/real(i-1,8) / fr%np(1),real(j-1,8) / fr%np(2)/),ok)
          end if
          if (.not.ok) nfail = nfail + 1
       end do
    end do
    !$omp end parallel do

  end subroutine stm_map

  !> Calculate the STM signal of system s on nn points of the line
  !> from x0 to x1 (coordinates along the two in-plane axes, cryst.),
  !> with the options opts and the frame fr from stm_setup. Returns
  !> fl(nn), as the values of stm_map, and nfail, the number of points
  !> over which the constant-current value is not found (NaN).
  module subroutine stm_line(s,opts,fr,x0,x1,nn,fl,nfail)
    use systemmod, only: system
    use global, only: abort_poll
    type(system), intent(inout) :: s
    type(stm_options), intent(in) :: opts
    type(stm_frame), intent(in) :: fr
    real*8, intent(in) :: x0(2), x1(2)
    integer, intent(in) :: nn
    real*8, allocatable, intent(out) :: fl(:)
    integer, intent(out) :: nfail

    integer :: i
    logical :: ok

    nfail = 0
    allocate(fl(nn))
    fl = 0d0

    !$omp parallel do private(ok) reduction(+:nfail) schedule(dynamic)
    do i = 1, nn
       if (abort_poll()) cycle
       fl(i) = point_signal(s,opts,fr,line_point(x0,x1,i,nn),ok)
       if (.not.ok) nfail = nfail + 1
    end do
    !$omp end parallel do

  end subroutine stm_line

  !> Write the STM signal on the plane (ff, from stm_map) to a data
  !> file: one line per point, with the number of cells of the options
  !> along each in-plane axis. Returns a non-empty errmsg if the file
  !> could not be written.
  module subroutine stm_write_map(s,opts,fr,ff,file,errmsg)
    use systemmod, only: system
    use tools_io, only: fopen_write, fclose, string
    type(system), intent(in) :: s
    type(stm_options), intent(in) :: opts
    type(stm_frame), intent(in) :: fr
    real*8, intent(in) :: ff(:,:)
    character*(*), intent(in) :: file
    character(len=:), allocatable, intent(out) :: errmsg

    integer :: fid, i, j, i1, i2
    real*8 :: x(2), xy(2)

    errmsg = ""
    fid = fopen_write(file,errstop=.false.)
    if (fid < 0) then
       errmsg = "Error opening the file: " // trim(file)
       return
    end if
    call write_data_header(fid,s,opts,fr)
    write (fid,'("## In-plane points: ",A,", ",A)') string(fr%np(1)), string(fr%np(2))
    write (fid,'("## All cartesian units are angstrom. fstm is a.u. for constant-height/ang for constant-current.")')
    write (fid,'("## Columns: xcryst, ycryst, xcart, ycart, fstm")')
    do i1 = 1, opts%nx(1)
       do i = 1, fr%np(1)
          do i2 = 1, opts%nx(2)
             do j = 1, fr%np(2)
                x(1) = i1-1 + real(i-1,8) / fr%np(1)
                x(2) = i2-1 + real(j-1,8) / fr%np(2)
                xy = plane_xy(s,fr,x(1),x(2))
                write (fid,'(5(A," "))') string(x(1),'e',15,7,4), string(x(2),'e',15,7,4), &
                   string(xy(1),'e',15,7,4), string(xy(2),'e',15,7,4), &
                   string(ff(i,j),'e',20,12,6)
             end do
          end do
          write (fid,*)
       end do
    end do
    call fclose(fid)

  end subroutine stm_write_map

  !> Write a gnuplot script that plots the data file of stm_write_map
  !> (called datname in the script) to the postscript file epsname.
  !> Returns a non-empty errmsg if the file could not be written.
  module subroutine stm_write_gnu(s,opts,fr,file,datname,epsname,errmsg)
    use systemmod, only: system
    use tools_io, only: fopen_write, fclose, string
    type(system), intent(in) :: s
    type(stm_options), intent(in) :: opts
    type(stm_frame), intent(in) :: fr
    character*(*), intent(in) :: file, datname, epsname
    character(len=:), allocatable, intent(out) :: errmsg

    integer :: fid, i, j
    real*8 :: x(2), xy(2), xmin(2), xmax(2)

    ! the limits of the plot: the points are on a parallelogram, so
    ! those at its corners
    xmin = 1d40
    xmax = -1d40
    do i = 0, 1
       do j = 0, 1
          x = 0d0
          if (i == 1) x(1) = opts%nx(1)-1 + real(fr%np(1)-1,8) / fr%np(1)
          if (j == 1) x(2) = opts%nx(2)-1 + real(fr%np(2)-1,8) / fr%np(2)
          xy = plane_xy(s,fr,x(1),x(2))
          xmin = min(xmin,xy)
          xmax = max(xmax,xy)
       end do
    end do

    errmsg = ""
    fid = fopen_write(file,errstop=.false.)
    if (fid < 0) then
       errmsg = "Error opening the file: " // trim(file)
       return
    end if
    write (fid,'("set encoding iso_8859_1")')
    write (fid,'("set terminal postscript eps color enhanced ''Helvetica, 20''")')
    write (fid,'("set output ''",A,"''")') trim(epsname)
    write (fid,*)
    write (fid,'("set palette rgb 34,35,36")')
    write (fid,'("set style line 1 lt 1 lw 1 lc rgb ''#000000''")')
    write (fid,'("set style line 2 lt 1 lw 1 lc rgb ''#000000''")')
    write (fid,*)
    if (opts%iscur) then
       write (fid,'("set title ''Constant current plot, ",A," density''")') &
          trim(string(opts%rcur,'e',9,3))
    else
       write (fid,'("set title ''Constant height plot, ",A,"-axis coord. = ",A,"''")') &
          laxis(fr%ix), trim(string(fr%rhei,'f',8,4))
    endif
    write (fid,*)
    write (fid,'("set xrange [",A,":",A,"]")') trim(string(xmin(1),'e',12,6)), trim(string(xmax(1),'e',12,6))
    write (fid,'("set yrange [",A,":",A,"]")') trim(string(xmin(2),'e',12,6)), trim(string(xmax(2),'e',12,6))
    write (fid,'("set xtics nomirror out")')
    write (fid,'("set ytics nomirror out")')
    write (fid,'("set xlabel ''x (\305)''")')
    write (fid,'("set ylabel ''y (\305)''")')
    write (fid,*)
    write (fid,'("unset key")')
    write (fid,'("set size ratio -1")')
    write (fid,*)
    write (fid,'("# set pm3d at b map interpolate 5,5")')
    write (fid,'("set pm3d at b map")')
    write (fid,*)
    if (opts%iscur) then
       write (fid,'("set cbtics")')
       write (fid,'("set cblabel ''Distance to the surface (\305)''")')
    else
       write (fid,'("set cbtics format ''%.3f''")')
       write (fid,'("set cblabel ''Electron density (a.u.)''")')
    endif
    write (fid,*)
    write (fid,'("splot ''",A,"'' u 3:4:5 w pm3d notitle ls 1")') trim(datname)
    call fclose(fid)

  end subroutine stm_write_gnu

  !> Write the STM signal along the line from x0 to x1 (fl, from
  !> stm_line) to a data file. Returns a non-empty errmsg if the file
  !> could not be written.
  module subroutine stm_write_line(s,opts,fr,x0,x1,fl,file,errmsg)
    use systemmod, only: system
    use tools_io, only: fopen_write, fclose, string
    type(system), intent(in) :: s
    type(stm_options), intent(in) :: opts
    type(stm_frame), intent(in) :: fr
    real*8, intent(in) :: x0(2), x1(2)
    real*8, intent(in) :: fl(:)
    character*(*), intent(in) :: file
    character(len=:), allocatable, intent(out) :: errmsg

    integer :: fid, i, nn
    real*8 :: x(2), xy(2), xy0(2)

    nn = size(fl,1)
    errmsg = ""
    fid = fopen_write(file,errstop=.false.)
    if (fid < 0) then
       errmsg = "Error opening the file: " // trim(file)
       return
    end if
    call write_data_header(fid,s,opts,fr)
    write (fid,'("## Initial point (cryst): ",A,", ",A)') trim(string(x0(1),'e',12,5)), trim(string(x0(2),'e',12,5))
    write (fid,'("## Final point (cryst): ",A,", ",A)') trim(string(x1(1),'e',12,5)), trim(string(x1(2),'e',12,5))
    write (fid,'("## Number of  points: ",A)') trim(string(nn))
    write (fid,'("## All cartesian units are angstrom. fstm is a.u. for constant-height/ang for constant-current.")')
    write (fid,'("## Columns: xcryst, ycryst, xcart, ycart, distance, fstm")')
    xy0 = plane_xy(s,fr,x0(1),x0(2))
    do i = 1, nn
       x = line_point(x0,x1,i,nn)
       xy = plane_xy(s,fr,x(1),x(2))
       write (fid,'(6(A," "))') string(x(1),'e',15,7,4), string(x(2),'e',15,7,4), &
          string(xy(1),'e',15,7,4), string(xy(2),'e',15,7,4), &
          string(norm2(xy-xy0),'e',15,7,4), string(fl(i),'e',20,12,6)
    end do
    call fclose(fid)

  end subroutine stm_write_line

  !xx! private procedures

  !> The mode of the STM calculation and its value, for the output
  !> and the data files.
  function mode_string(opts,fr) result(str)
    use tools_io, only: string
    type(stm_options), intent(in) :: opts
    type(stm_frame), intent(in) :: fr
    character(len=:), allocatable :: str

    if (opts%iscur) then
       str = "constant current, " // trim(string(opts%rcur,'e',9,3)) // " density."
    else
       str = "constant height, " // laxis(fr%ix) // "-axis coord. = " // trim(string(fr%rhei,'f',8,4))
    end if

  end function mode_string

  !> Write the first lines of the header of the STM data files to
  !> logical unit fid.
  subroutine write_data_header(fid,s,opts,fr)
    use systemmod, only: system
    use tools_io, only: string
    integer, intent(in) :: fid
    type(system), intent(in) :: s
    type(stm_options), intent(in) :: opts
    type(stm_frame), intent(in) :: fr

    write (fid,'("## STM data generated by critic2.")')
    write (fid,'("## Using field number ",A," of type ",A)') string(opts%ifield), s%f(opts%ifield)%typestring(.false.)
    write (fid,'("## Mode: ",A)') mode_string(opts,fr)
    if (fr%dir < 0) write (fid,'("## Lower face of the slab.")')

  end subroutine write_data_header

  !> The STM signal of system s at the in-plane point x2 (cryst.),
  !> with the options opts and the frame fr: the height of the tip
  !> over the reference (angstrom) in constant current mode, the value
  !> of the field (never negative) in constant height mode. Returns
  !> NaN and ok = .false. if the constant-current height is not found.
  function point_signal(s,opts,fr,x2,ok) result(f)
    use systemmod, only: system
    type(system), intent(inout) :: s
    type(stm_options), intent(in) :: opts
    type(stm_frame), intent(in) :: fr
    real*8, intent(in) :: x2(2)
    logical, intent(out) :: ok
    real*8 :: f

    real*8 :: xx(3), z

    xx(fr%ip) = x2
    if (opts%iscur) then
       ! constant current
       xx(fr%ix) = 0d0
       z = height_bisect(s,opts%ifield,fr,xx,opts%rcur,ok)
       f = height_signal(fr,z,ok)
    else
       ! constant height
       xx(fr%ix) = fr%rhei
       f = max(s%f(opts%ifield)%grd0(s%c%x2c(xx)),0d0)
       ok = .true.
    end if

  end function point_signal

  !> The constant-current signal of the tip at height z (bohr; from
  !> the cell origin along the vacuum axis, towards the vacuum of the
  !> face, as height_bisect and height_grid give it): its height over
  !> the reference (angstrom), or NaN if the height was not found (ok
  !> = .false.).
  function height_signal(fr,z,ok) result(f)
    use param, only: bohrtoa
    use ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    type(stm_frame), intent(in) :: fr
    real*8, intent(in) :: z
    logical, intent(in) :: ok
    real*8 :: f

    if (ok) then
       f = (z - fr%dir * fr%rtop * fr%axlen) * bohrtoa
    else
       f = ieee_value(f,ieee_quiet_nan)
    end if

  end function height_signal

  !> Position in the frame of the surface plane (angstrom) of the
  !> point with coordinates x1 and x2 along the in-plane axes (cryst.).
  function plane_xy(s,fr,x1,x2) result(xy)
    use systemmod, only: system
    use param, only: bohrtoa
    type(system), intent(in) :: s
    type(stm_frame), intent(in) :: fr
    real*8, intent(in) :: x1, x2
    real*8 :: xy(2)

    real*8 :: xx(3)

    xx(fr%ip(1)) = x1
    xx(fr%ip(2)) = x2
    xx(fr%ix) = 0d0
    xx = s%c%x2c(xx)
    xy(1) = dot_product(xx,fr%e(:,1)) * bohrtoa
    xy(2) = dot_product(xx,fr%e(:,2)) * bohrtoa

  end function plane_xy

  !> Point i of the nn points of the line from x0 to x1.
  pure function line_point(x0,x1,i,nn) result(x)
    real*8, intent(in) :: x0(2), x1(2)
    integer, intent(in) :: i, nn
    real*8 :: x(2)

    x = x0 + (x1 - x0) * real(i-1,8) / real(max(nn-1,1),8)

  end function line_point

  !> Height of the tip at constant current over the in-plane point x
  !> (cryst.; the coordinate along the vacuum axis is not used): the
  !> tip comes down from the middle of the vacuum until field id of
  !> system s is higher than rho0, and the height where it equals
  !> rho0 is found by bisection. Returns the height from the cell
  !> origin along the vacuum axis (bohr), counted towards the vacuum
  !> of the face (fr%dir times the coordinate along the axis, so the
  !> tip always comes down in it), or ok = .false. if the field is
  !> already higher than rho0 in the middle of the vacuum or it is not
  !> when the tip reaches the other face of the slab (over an adsorbed
  !> molecule the tip stays on it, and elsewhere it goes on down to
  !> the surface under it).
  function height_bisect(s,id,fr,x,rho0,ok) result(z)
    use systemmod, only: system
    type(system), intent(inout) :: s
    integer, intent(in) :: id
    type(stm_frame), intent(in) :: fr
    real*8, intent(in) :: x(3)
    real*8, intent(in) :: rho0
    logical, intent(out) :: ok
    real*8 :: z

    real*8 :: za, zb, zm, zlow

    real*8, parameter :: step = 0.3d0 ! step of the tip (bohr)
    real*8, parameter :: zeps = 1d-4 ! the height is converged to this (bohr)

    ok = .false.
    z = 0d0
    zlow = fr%dir * fr%rbot * fr%axlen
    zb = fr%dir * fr%rvac * fr%axlen
    if (feval(zb) > rho0) return

    do while (zb > zlow)
       za = max(zb - step,zlow)
       if (feval(za) > rho0) then
          ! the field is higher than rho0 at za and not at zb
          do while (zb - za > zeps)
             zm = 0.5d0 * (za + zb)
             if (feval(zm) > rho0) then
                za = zm
             else
                zb = zm
             end if
          end do
          z = 0.5d0 * (za + zb)
          ok = .true.
          return
       end if
       zb = za
    end do

  contains
    !> the field at height zz over the point
    function feval(zz)
      real*8, intent(in) :: zz
      real*8 :: feval

      real*8 :: xx(3)

      xx = x
      xx(fr%ix) = fr%dir * zz / fr%axlen
      feval = s%f(id)%grd0(s%c%x2c(xx))

    end function feval
  end function height_bisect

  !> Height of the tip at constant current over the node i1, i2
  !> (along the in-plane axes) of the grid g, which spans the cell:
  !> the tip comes down from node kvac along the vacuum axis (the
  !> middle of the vacuum) to node kfloor (the other face of the
  !> slab), and the height where the field equals rho0 is interpolated
  !> linearly between the first node where it is higher and the one
  !> above. The nodes are counted from zero towards the vacuum of the
  !> face (node k is node fr%dir * k along the axis) and not reduced
  !> to the cell. Returns the height from the cell origin along the
  !> vacuum axis (bohr), counted the same way, or ok = .false. if the
  !> field is already higher than rho0 at kvac or it is not at any
  !> node down to kfloor.
  function height_grid(g,fr,i1,i2,rho0,ok) result(z)
    use grid3mod, only: grid3
    type(grid3), intent(in) :: g
    type(stm_frame), intent(in) :: fr
    integer, intent(in) :: i1, i2
    real*8, intent(in) :: rho0
    logical, intent(out) :: ok
    real*8 :: z

    integer :: k, n, idx(3), kfloor, kvac
    real*8 :: f0, f1

    ok = .false.
    z = 0d0
    n = g%n(fr%ix)
    kfloor = nint(fr%dir * fr%rbot * n)
    kvac = nint(fr%dir * fr%rvac * n)
    idx(fr%ip(1)) = i1
    idx(fr%ip(2)) = i2
    idx(fr%ix) = modulo(fr%dir * kvac,n) + 1
    f1 = g%f(idx(1),idx(2),idx(3))
    if (f1 > rho0) return

    do k = kvac-1, kfloor, -1
       idx(fr%ix) = modulo(fr%dir * k,n) + 1
       f0 = g%f(idx(1),idx(2),idx(3))
       if (f0 > rho0) then
          z = (real(k,8) + (rho0 - f0) / (f1 - f0)) / real(n,8) * fr%axlen
          ok = .true.
          return
       end if
       f1 = f0
    end do

  end function height_grid

end submodule proc
