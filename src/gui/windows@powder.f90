! Copyright (c) 2019-2022 Alberto Otero de la Roza <aoterodelaroza@gmail.com>,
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


! Routines for the powder diffraction window (the POWDER keyword).
submodule (windows) powder
  use interfaces_cimgui
  implicit none

  !xx! private procedures
  ! subroutine pattern_new(pw)
  ! subroutine pattern_add(pw,isys)
  ! subroutine pattern_add_file(pw,file,errmsg)
  ! subroutine pattern_remove(pw,i)
  ! function pattern_listed(pw,isys) result(listed)
  ! function pattern_ok(p) result(ok)
  ! function pattern_label(p) result(label)
  ! function pattern_drawn(p) result(drawn)
  ! function pattern_shaped(p) result(shaped)
  ! subroutine pattern_range(pw,p,lo,hi)
  ! subroutine pattern_calc_range(pw,p,lo,hi)
  ! function pattern_stale(pw,p) result(stale)
  ! function pattern_cost(pw,p) result(t)
  ! subroutine pattern_calc(pw,i)
  ! subroutine pattern_convert(p,lambda)
  ! subroutine background_calc(pw,id,errmsg)
  ! subroutine patterns_update(pw)
  ! subroutine pattern_window(pw,p,k0,n)
  ! function dspacing(lambda,th2) result(d)
  ! subroutine make_curves(pw)
  ! subroutine reflections_table(p,k0,n,ttshown)
  ! subroutine reflection_tooltip(pw,mouse)
  ! subroutine export_plot(w)

  ! the colors of the patterns, in the order they are added
  integer, parameter :: ncolor = 8
  real(c_float), parameter :: pattern_rgb(3,ncolor) = reshape((/&
     0.20_c_float,0.55_c_float,0.95_c_float,&
     0.95_c_float,0.35_c_float,0.20_c_float,&
     0.30_c_float,0.75_c_float,0.40_c_float,&
     0.95_c_float,0.75_c_float,0.20_c_float,&
     0.65_c_float,0.45_c_float,0.90_c_float,&
     0.25_c_float,0.80_c_float,0.80_c_float,&
     0.95_c_float,0.50_c_float,0.75_c_float,&
     0.60_c_float,0.60_c_float,0.60_c_float/),(/3,ncolor/))

  ! a peak outside the 2*theta range is in the pattern if it is
  ! closer to it than this many times its width (as the POWDER
  ! keyword, where the tail of a peak ends)
  real*8, parameter :: soft_fac = 10.73d0

  ! the time it takes to calculate the reflections of a crystal:
  ! seconds per reflection and atom, where the reflections are the
  ! volume of the cell over the cube of the smallest interplanar
  ! distance (measured in a debug build). The patterns that take less
  ! than cost_inline in all are calculated when they change; the
  ! others, in a blocking job once their systems have not changed for
  ! job_wait seconds
  real*8, parameter :: cost_peaks = 1.3d-7
  real*8, parameter :: cost_inline = 0.05d0
  real*8, parameter :: job_wait = 0.5d0

  integer, parameter :: table_nrows = 5 ! rows of the table of patterns in view
  integer, parameter :: refl_nrows = 6 ! rows of the table of reflections in view
  integer, parameter :: plot_minlines = 10 ! least height of the plot (lines)
  real*8, parameter :: hover_tol = 6d0 ! the reflection under the mouse in the plot is this near (pixels)
  real*8, parameter :: stack_step = 100d0 ! stacked patterns: the height of each (the highest point is 100)
  real*8, parameter :: th2_minwidth = 0.1d0 ! narrowest 2*theta range (degrees)

  ! the peaks of a list read from a file that are this close are one
  ! reflection, and the narrowest peak it can have (degrees)
  real*8, parameter :: samepeak_eps = 1d-6
  real*8, parameter :: fwhm_min = 1d-6

  ! the wavelengths the window takes (Å)
  real*8, parameter :: lambda_min = 0.01d0
  real*8, parameter :: lambda_max = 10d0

  ! the files a pattern and the reference of a background can be read
  ! from, for the file dialog, and what the dialog is for (the token
  ! it gives back)
  character(len=*), parameter :: pattern_filter = "Diffraction patterns (xy dat txt peaks){.xy,.dat,.txt,.peaks}"
  character(len=*), parameter :: reference_filter = "Diffraction profiles (xy dat txt){.xy,.dat,.txt}"
  integer, parameter :: itoken_pattern = 1
  integer, parameter :: itoken_reference = 2

  integer(c_int), parameter :: nknot_max = 200_c_int ! most knots of the spline of a background
  real(c_float), parameter :: bg_shade = 0.6_c_float ! the color of a background: that of its pattern, this much darker
  real(c_float), parameter :: sub_tint = 0.5_c_float ! a subtracted profile drawn with its profile: this much lighter

contains

  !> Draw the powder diffraction window: the radiation, the table of
  !> patterns (those of crystals chosen from the tree, and those read
  !> from files), the settings of the pattern selected in it, and the
  !> plot. The reflections of a pattern are calculated again when its
  !> system or the radiation change; a pattern from a file is
  !> converted from the wavelength it was measured with to that of
  !> the window. A profile read from a file has a section for its
  !> background, calculated in a blocking job when the user asks.
  module subroutine draw_powder(w)
    use interfaces_glfw, only: glfwGetTime
    use systems, only: sys, sysc, sys_init, ok_system
    use crystalmod, only: xrpd_background_available
    use utils, only: iw_text, iw_button, iw_tooltip, iw_dragfloat_real8, iw_close_event,&
       iw_setpos_bottomright, iw_table_column, iw_table_headers_row, iw_calcheight,&
       iw_separatortext, iw_checkbox, iw_plot_curves, iw_highlight_selectable, iw_coloredit,&
       iw_inputint, iw_menuitem, iw_calcwidth, file_name_base
    use tools_io, only: string
    class(window), intent(inout), target :: w

    logical :: doquit, ldum, ch, ok, clicked, still, dlgopen, hasplot, recurve, stale, hov
    logical :: haswidth, newmsg, hasbg, hasref, noscale
    character(len=:,kind=c_char), allocatable, target :: str2
    integer :: i, isys, ncrys, ncryssel, nloading, nstale, idum, iremove, k0, nrefl
    real*8 :: mouse(4)
    integer, allocatable :: idx(:)
    integer(c_int) :: tflags
    real(c_float) :: hmin, hmsg
    real*8 :: tcost, now, speed
    type(ImVec2) :: sz0
    character(len=:), allocatable :: name, sid, errmsg
    character(len=:,kind=c_char), allocatable, target :: str1

    logical, save :: ttshown = .false. ! tooltip flag

    doquit = .false.
    recurve = .false. ! the curves of the plot are made again
    newmsg = .false. ! there is a new message: bring it into view

    ! the crystals in the tree that are loaded, and how many of them
    ! are selected in it
    call tree_system_list(idx,.false.)
    ncrys = 0
    ncryssel = 0
    nloading = 0
    do i = 1, size(idx,1)
       if (.not.ok_system(idx(i),sys_init)) then
          ! (the members of a collapsed group stay unloaded)
          if (.not.sysc(idx(i))%hidden) nloading = nloading + 1
          cycle
       end if
       if (sys(idx(i))%c%ismolecule) cycle
       ncrys = ncrys + 1
       idx(ncrys) = idx(i)
       if (sysc(idx(ncrys))%tselected) ncryssel = ncryssel + 1
    end do

    ! the first patterns: the crystals selected in the tree if they
    ! are several, or the system of the main view (once the systems
    ! have been loaded)
    if (.not.w%pw%init .and. nloading == 0) then
       w%pw%init = .true.
       if (ncryssel > 1) then
          do i = 1, ncrys
             if (sysc(idx(i))%tselected) call pattern_add(w%pw,idx(i))
          end do
       else
          isys = win(iwin_view)%isys
          if (ok_system(isys,sys_init)) then
             if (.not.sys(isys)%c%ismolecule) call pattern_add(w%pw,isys)
          end if
       end if
    end if

    ! the file that the file dialog gave: a pattern, or the reference
    ! of the background of a pattern (if it is still there)
    if (w%okfile_set .and. w%okfile_read) then
       w%errmsg = ""
       w%okmsg = ""
       if (w%itoken == itoken_reference) then
          do i = 1, w%pw%npat
             if (w%pw%pat(i)%id == w%pw%dlgid) w%pw%pat(i)%bg%reffile = trim(w%okfile)
          end do
       else
          call pattern_add_file(w%pw,trim(w%okfile),errmsg)
          if (len_trim(errmsg) > 0) &
             w%errmsg = "Could not read a pattern from " // file_name_base(trim(w%okfile)) // ": " // trim(errmsg)
       end if
       w%okfile_set = .false.
       w%okfile_read = .false.
       newmsg = (len_trim(w%errmsg) > 0)
    end if

    ! the message that the blocking job left
    if (w%pw%newmsg) then
       newmsg = .true.
       w%pw%newmsg = .false.
    end if

    ! the patterns of the systems that are gone are removed
    i = 1
    do while (i <= w%pw%npat)
       if (pattern_ok(w%pw%pat(i))) then
          i = i + 1
       else
          call pattern_remove(w%pw,i)
       end if
    end do

    ! the patterns follow their systems: the name, and the reflections,
    ! which are calculated now if that is quick
    nstale = 0
    tcost = 0d0
    still = .true.
    now = glfwGetTime()
    do i = 1, w%pw%npat
       associate(p => w%pw%pat(i))
         isys = 0
         if (p%kind == pwkind_calc) then
            isys = p%sref%get(sys_init)
            name = trim(sysc(isys)%seed%name)
            ok = allocated(p%name)
            if (ok) ok = (p%name == name)
            if (.not.ok) then
               p%name = name
               recurve = .true.
            end if
         end if
         if (pattern_stale(w%pw,p)) then
            nstale = nstale + 1
            tcost = tcost + pattern_cost(w%pw,p)
            if (isys > 0) then
               if (now - sysc(isys)%timelastchange_geometry < job_wait) still = .false.
            end if
         end if
       end associate
    end do
    if (w%pw%bgjob > 0) then
       ! (the background that the user asked for in the last frame: a
       ! blocking job, run_powder, asked for until it runs)
       ldum = w%request_block()
    elseif (nstale > 0) then
       if (tcost < cost_inline) then
          call patterns_update(w%pw)
       elseif (still .and. .not.(igIsAnyItemActive() .and. w%focused())) then
          ! (a blocking job, run_powder: not while a system is moving
          ! or a setting of this window is being changed)
          ldum = w%request_block()
       end if
    end if

    ! a file dialog of this window is open, for the image of the
    ! plot or for the file of a pattern (one at a time: both give
    ! their file in w%okfile)
    dlgopen = .false.
    do i = 1, nwin
       if (win(i)%isopen .and. win(i)%type == wintype_dialog) then
          if (win(i)%parent() /= w%id) cycle
          if (win(i)%purpose == wpurp_dialog_savemapfile .or. win(i)%purpose == wpurp_dialog_openonefilemodal) &
             dlgopen = .true.
       end if
    end do

    ! the radiation: all the patterns share it
    call iw_separatortext("Radiation",w%pw%secrad,hasmore=.true.)
    if (w%pw%secrad%open) then
       call iw_text("Wavelength (Å)",alignframe=.true.)
       ldum = iw_dragfloat_real8("##powderlambda",x1=w%pw%lambda,speed=0.001d0,min=lambda_min,max=lambda_max,&
          decimal=4,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
       if (.not.(w%pw%lambda >= lambda_min)) w%pw%lambda = lambda_min
       call iw_tooltip("Wavelength of the radiation (1.5406 Å is Cu Kα)",ttshown)
       call iw_text("Polarization",alignframe=.true.,gap=.true.)
       ldum = iw_dragfloat_real8("##powderfpol",x1=w%pw%fpol,speed=0.01d0,min=0d0,max=1d0,&
          decimal=2,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
       if (.not.(w%pw%fpol >= 0d0)) w%pw%fpol = 0d0
       call iw_tooltip("Polarization of the radiation: 0 for unpolarized radiation, 0.95 for&
          & synchrotron radiation",ttshown)
       call iw_text("2θ range (°)",alignframe=.true.)
       ch = iw_dragfloat_real8("##powderth2",x2=w%pw%th2,speed=0.1d0,min=0.01d0,max=180d0,&
          decimal=2,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
       call iw_tooltip("Initial and final angles of the patterns",ttshown)
       if (ch) then
          ! (a value typed in may not be a number; the range has some width)
          if (.not.(w%pw%th2(1) >= 0.01d0)) w%pw%th2(1) = 0.01d0
          if (.not.(w%pw%th2(2) <= 180d0)) w%pw%th2(2) = 180d0
          if (.not.(w%pw%th2(2) >= w%pw%th2(1) + th2_minwidth)) then
             w%pw%th2(2) = min(w%pw%th2(1) + th2_minwidth,180d0)
             w%pw%th2(1) = min(w%pw%th2(1),w%pw%th2(2) - th2_minwidth)
          end if
          recurve = .true.
          w%pw%refit = .true.
       end if
       if (w%pw%secrad%more) then
          call iw_text("Points",alignframe=.true.)
          ch = iw_inputint("##powdernpts",w%pw%npts,width=8,sameline=.true.)
          call iw_tooltip("Number of points of each pattern in the 2θ range",ttshown)
          w%pw%npts = max(min(w%pw%npts,1000001_c_int),101_c_int)
          if (ch) recurve = .true.
          if (iw_checkbox("Peaks outside the range##powdersoft",w%pw%soft,labelleft=.true.,gap=.true.)) &
             recurve = .true.
          call iw_tooltip("The patterns have the tails of the peaks that are right outside the&
             & 2θ range (SOFT in the POWDER keyword; HARD if this is off)",ttshown)
       end if
    end if

    ! the patterns
    call iw_separatortext("Patterns (" // string(w%pw%npat) // ")",w%pw%secpat)
    if (w%pw%secpat%open) then
       ! (the crystals of the tree: those listed already cannot be added again)
       ldum = iw_button("Add from Systems##powderadd",popupcontext=ok,popupflags=ImGuiPopupFlags_MouseButtonLeft)
       if (ok) then
          if (iw_menuitem("Selected in Tree (" // string(ncryssel) // ")",enabled=(ncryssel > 0))) then
             do i = 1, ncrys
                if (sysc(idx(i))%tselected .and. .not.pattern_listed(w%pw,idx(i))) call pattern_add(w%pw,idx(i))
             end do
          end if
          if (iw_menuitem("All Crystals (" // string(ncrys) // ")",enabled=(ncrys > 0))) then
             do i = 1, ncrys
                if (.not.pattern_listed(w%pw,idx(i))) call pattern_add(w%pw,idx(i))
             end do
          end if
          if (ncrys > 0) call igSeparator()
          do i = 1, ncrys
             ok = pattern_listed(w%pw,idx(i))
             if (iw_menuitem(string(idx(i)) // ": " // trim(sysc(idx(i))%seed%name) // "##powderaddsys" //&
                string(idx(i)),selected=ok,enabled=.not.ok)) call pattern_add(w%pw,idx(i))
          end do
          call igEndPopup()
       end if
       call iw_tooltip("Add the powder diffraction patterns of crystals in the tree",ttshown)
       if (iw_button("Add from File...##powderaddfile",sameline=.true.,disabled=dlgopen)) then
          w%errmsg = ""
          w%okmsg = ""
          idum = stack_create_window(wintype_dialog,.true.,wpurp_dialog_openonefilemodal,idparent=w%id,&
             itoken=itoken_pattern,dialog_filter=pattern_filter)
       end if
       call iw_tooltip("Add a pattern read from a file: a profile (two columns, the angle 2θ in&
          & degrees and the intensity) or, if the file has the peaks extension, a list of peaks&
          & as the XRPD keyword writes it",ttshown,whendisabled=.true.)
       iremove = 0
       if (iw_button("Remove##powderremove",sameline=.true.,disabled=(w%pw%isel == 0))) iremove = w%pw%isel
       call iw_tooltip("Remove the pattern selected in the table",ttshown,whendisabled=.true.)
       if (iw_checkbox("Stack##powderstack",w%pw%stack,labelleft=.true.,gap=.true.)) then
          recurve = .true.
          w%pw%refit = .true.
       end if
       call iw_tooltip("Draw each pattern above the one before, instead of all on the same&
          & baseline",ttshown)

       tflags = ImGuiTableFlags_None
       tflags = ior(tflags,ImGuiTableFlags_NoSavedSettings)
       tflags = ior(tflags,ImGuiTableFlags_RowBg)
       tflags = ior(tflags,ImGuiTableFlags_Borders)
       tflags = ior(tflags,ImGuiTableFlags_ScrollY)
       str1 = "##powderpatterns" // c_null_char
       sz0%x = 0._c_float
       sz0%y = iw_calcheight(table_nrows,1,.false.)
       if (igBeginTable(c_loc(str1),4,tflags,sz0,0._c_float)) then
          call iw_table_column("Show",id=0_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_column("Id",id=1_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_column("Pattern",id=2_c_int,flags=ImGuiTableColumnFlags_WidthStretch)
          call iw_table_column("Reflections",id=3_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_headers_row(freezetop=.true.,ttshown=ttshown,tooltips=&
             "Draw the pattern in the plot, and its color" // c_null_char //&
             "Number of the system in the tree (none if the pattern is from a file)" // c_null_char //&
             "Name of the system, or of the file the pattern was read from. Click a pattern to&
             & change its settings" // c_null_char //&
             "Number of reflections in the 2θ range (those with the same angle count&
             & once)" // c_null_char)
          do i = 1, w%pw%npat
             associate(p => w%pw%pat(i))
               sid = string(p%id)
               call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
               if (igTableSetColumnIndex(0_c_int)) then
                  ! (the row is selected by a click anywhere else in it)
                  ch = iw_checkbox("##powdershow" // sid,p%show)
                  if (ch) w%pw%refit = .true.
                  ldum = iw_coloredit("##powdercolor" // sid,rgb=p%rgb,sameline=.true.)
                  if (ch .or. ldum) recurve = .true.
               end if
               ldum = iw_highlight_selectable("##powderrow" // sid,clicked=clicked,selected=(i == w%pw%isel))
               if (clicked) w%pw%isel = i
               if (igTableSetColumnIndex(1_c_int)) then
                  if (p%kind == pwkind_calc) call iw_text(string(p%sref%id),alignframe=.true.)
               end if
               if (igTableSetColumnIndex(2_c_int)) then
                  call iw_text(p%name,alignframe=.true.)
                  if (p%kind /= pwkind_calc) call iw_tooltip(p%file,ttshown)
               end if
               if (igTableSetColumnIndex(3_c_int)) then
                  stale = pattern_stale(w%pw,p)
                  if (p%kind == pwkind_xy) then
                     ! (a profile has no reflections)
                  elseif (stale) then
                     ! (not calculated yet, or for the system or the
                     ! radiation as they were: the plot has the old one)
                     call iw_text("...",alignframe=.true.,disabled=.true.)
                  elseif (p%cancelled) then
                     if (iw_button("Calculate##powderretry" // sid)) p%done = .false.
                     call iw_tooltip("The calculation of this pattern was cancelled. Calculate it now",ttshown)
                  elseif (len_trim(p%errmsg) > 0) then
                     call iw_text("Error",alignframe=.true.,danger=.true.)
                     call iw_tooltip(p%errmsg,ttshown)
                  else
                     call pattern_window(w%pw,p,k0,nrefl)
                     call iw_text(string(nrefl),alignframe=.true.)
                  end if
               end if
             end associate
          end do
          call igEndTable()
       end if
       if (iremove > 0) call pattern_remove(w%pw,iremove)
    end if

    ! the settings of the pattern selected in the table
    call iw_separatortext("Selected pattern",w%pw%secset)
    if (w%pw%secset%open) then
       if (w%pw%isel == 0) then
          call iw_text("Click a pattern in the table to change its settings",disabled=.true.)
       else
          associate(p => w%pw%pat(w%pw%isel))
            ch = .false.
            if (p%kind /= pwkind_calc) then
               call iw_text("Measured wavelength (Å)",alignframe=.true.)
               ldum = iw_dragfloat_real8("##powderlambda0",x1=p%lambda0,speed=0.001d0,min=lambda_min,&
                  max=lambda_max,decimal=4,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
               if (.not.(p%lambda0 >= lambda_min)) p%lambda0 = lambda_min
               call iw_tooltip("Wavelength of the radiation this pattern was measured with. If it is&
                  & not that of the window, the angles of the pattern are converted to it: each&
                  & reflection keeps its distance between planes",ttshown)
               if (ldum) then
                  call pattern_convert(p,w%pw%lambda)
                  ch = .true.
               end if
            end if
            ! (a profile and the peaks that have their own shapes do not use the width)
            haswidth = (p%kind /= pwkind_xy) .and. .not.pattern_shaped(p)
            call iw_text("Peak width (°)",alignframe=.true.,disabled=.not.haswidth)
            if (.not.haswidth) call igBeginDisabled(.true._c_bool)
            ldum = iw_dragfloat_real8("##powdersigma",x1=p%sigma,speed=0.001d0,min=0.001d0,max=5d0,&
               decimal=3,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
            if (.not.haswidth) call igEndDisabled()
            ch = ch .or. ldum
            if (.not.(p%sigma >= 0.001d0)) p%sigma = 0.001d0
            if (haswidth) then
               call iw_tooltip("Gaussian broadening of the diffraction peaks of this pattern (the&
                  & SIGMA of the POWDER keyword)",ttshown)
            elseif (p%kind == pwkind_xy) then
               call iw_tooltip("This pattern is a profile read from a file: it is drawn as it&
                  & is",ttshown,whendisabled=.true.)
            else
               call iw_tooltip("The peaks of this pattern have the shapes given in its&
                  & file",ttshown,whendisabled=.true.)
            end if
            call iw_text("Color",alignframe=.true.,gap=.true.)
            ldum = iw_coloredit("##powdersetcolor",rgb=p%rgb,sameline=.true.)
            ch = ch .or. ldum
            call iw_tooltip("Color of this pattern in the plot",ttshown)
            call iw_text("Scale",alignframe=.true.)
            ldum = iw_dragfloat_real8("##powderscale",x1=p%scale,speed=0.01d0,min=0d0,max=1000d0,&
               decimal=3,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
            ch = ch .or. ldum
            if (.not.(p%scale >= 0d0)) p%scale = 1d0
            call iw_tooltip("The intensities of this pattern are multiplied by this factor. With a&
               & factor of one, its highest point in the 2θ range is 100",ttshown)
            call iw_text("Offset",alignframe=.true.,gap=.true.)
            ldum = iw_dragfloat_real8("##powderoffset",x1=p%offset,speed=1d0,min=-1d5,max=1d5,&
               decimal=1,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
            ch = ch .or. ldum
            if (.not.(abs(p%offset) <= 1d5)) p%offset = 0d0
            call iw_tooltip("This is added to the intensities of this pattern, after the scale&
               & factor: it moves the pattern up or down in the plot",ttshown)
            ldum = iw_checkbox("Profile##powderprofile",p%profile,labelleft=.true.)
            ch = ch .or. ldum
            call iw_tooltip("Draw this pattern as a curve: a peak at each reflection, or the&
               & profile read from its file",ttshown)
            if (p%kind == pwkind_xy) call igBeginDisabled(.true._c_bool)
            ldum = iw_checkbox("Sticks##powdersticks",p%sticks,labelleft=.true.,gap=.true.)
            if (p%kind == pwkind_xy) call igEndDisabled()
            ch = ch .or. ldum
            if (p%kind == pwkind_xy) then
               call iw_tooltip("This pattern is a profile read from a file: it has no&
                  & reflections",ttshown,whendisabled=.true.)
            else
               call iw_tooltip("Draw a vertical line at each reflection of this pattern, as high as&
                  & the peak of a reflection that overlaps no other",ttshown)
            end if
            if (ch) recurve = .true.
          end associate
       end if
    end if

    ! the background of the pattern selected in the table, if it is a
    ! profile read from a file
    ok = (w%pw%isel > 0)
    if (ok) ok = (w%pw%pat(w%pw%isel)%kind == pwkind_xy)
    if (ok) then
       call iw_separatortext("Background",w%pw%secbg,hasmore=.true.)
    end if
    if (ok .and. w%pw%secbg%open) then
       associate(p => w%pw%pat(w%pw%isel))
         hasbg = allocated(p%bg%y)
         call iw_text("Knots",alignframe=.true.)
         str1 = "##powderbgknots" // c_null_char
         str2 = "%d" // c_null_char
         call igSameLine(0._c_float,-1._c_float)
         call igPushItemWidth(iw_calcwidth(4,1))
         ldum = igDragInt(c_loc(str1),p%bg%nknot,0.2_c_float,2_c_int,nknot_max,c_loc(str2),&
            ImGuiSliderFlags_AlwaysClamp)
         call igPopItemWidth()
         p%bg%nknot = max(min(p%bg%nknot,nknot_max),2_c_int)
         call iw_tooltip("Number of knots of the spline that the background is: with more knots it&
            & follows the profile more closely",ttshown)
         if (iw_button("Calculate##powderbgcalc",sameline=.true.,disabled=.not.xrpd_background_available())) then
            w%errmsg = ""
            w%okmsg = ""
            w%pw%bgjob = p%id
         end if
         if (xrpd_background_available()) then
            call iw_tooltip("Calculate the background of this profile with these settings (the&
               & BACKGROUND of the XRPD keyword)",ttshown)
         else
            call iw_tooltip("The background needs critic2 built with NLOPT",ttshown,whendisabled=.true.)
         end if
         if (iw_button("Clear##powderbgclear",sameline=.true.,disabled=.not.hasbg)) then
            deallocate(p%bg%y)
            hasbg = .false.
            recurve = .true.
         end if
         call iw_tooltip("Remove the background of this profile",ttshown,whendisabled=.true.)

         ! what is drawn, besides the profile
         call igBeginDisabled(logical(.not.hasbg,c_bool))
         ch = iw_checkbox("Background##powderbgdraw",p%bg%drawbg,labelleft=.true.)
         call iw_tooltip("Draw the background, in a darker color",ttshown,whendisabled=.true.)
         ldum = iw_checkbox("Subtracted##powderbgsub",p%bg%drawsub,labelleft=.true.,gap=.true.)
         call iw_tooltip("Draw the profile minus its background. The highest point in the 2θ&
            & range of what is drawn of the pattern is at 100",ttshown,whendisabled=.true.)
         call igEndDisabled()
         if (ch .or. ldum) recurve = .true.

         if (w%pw%secbg%more) then
            ! the deviation of the points
            ldum = iw_checkbox("Counts##powderbgcounts",p%bg%counts,labelleft=.true.)
            call iw_tooltip("The intensities are counts: the standard deviation of a point is the&
               & square root of its intensity, if all of them are positive. If this is off, or&
               & some intensity is not positive, all the points have the same deviation&
               & (NOCOUNTS)",ttshown)
            call iw_text("Noise",alignframe=.true.,gap=.true.,disabled=p%bg%counts)
            speed = 1d-3 * max(maxval(abs(p%y0)),1d-6)
            call igBeginDisabled(logical(p%bg%counts,c_bool))
            ldum = iw_dragfloat_real8("##powderbgnoise",x1=p%bg%noise,speed=speed,min=0d0,sig=4,&
               flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
            call igEndDisabled()
            if (.not.(p%bg%noise >= 0d0)) p%bg%noise = 0d0
            call iw_tooltip("The standard deviation of all the points, if the intensities are not&
               & counts (NOISE). Zero: it is estimated from the profile",ttshown,whendisabled=.true.)
            if (hasbg) then
               if (p%bg%sigma < 0d0) then
                  call iw_text("Used: square root",alignframe=.true.,disabled=.true.,gap=.true.)
               else
                  call iw_text("Used: " // string(p%bg%sigma,'e',decimal=3),alignframe=.true.,disabled=.true.,&
                     gap=.true.)
               end if
               call iw_tooltip("The standard deviation of the points that the background was&
                  & calculated with",ttshown)
            end if

            ! the reference
            hasref = (len(p%bg%reffile) > 0)
            call iw_text("Reference",alignframe=.true.)
            if (iw_button("Browse...##powderbgref",sameline=.true.,disabled=dlgopen)) then
               w%pw%dlgid = p%id
               idum = stack_create_window(wintype_dialog,.true.,wpurp_dialog_openonefilemodal,idparent=w%id,&
                  itoken=itoken_reference,dialog_filter=reference_filter)
            end if
            call iw_tooltip("The profile of a reference measured as this one, for instance the&
               & amorphous phase: the background is then a spline plus the reference times a scale&
               & factor (AMORPHOUS). A file with two columns, the angle 2θ and the intensity; its&
               & angles have to cover those of the profile",ttshown,whendisabled=.true.)
            if (hasref) then
               ! (the name last: a long one runs off the window, not the button)
               if (iw_button("Clear##powderbgrefclear",sameline=.true.)) then
                  p%bg%reffile = ""
                  hasref = .false.
               end if
               call iw_tooltip("Use no reference",ttshown)
            end if
            if (hasref) then
               call iw_text(file_name_base(p%bg%reffile),alignframe=.true.,sameline=.true.)
               call iw_tooltip(p%bg%reffile,ttshown)
            end if
            call igBeginDisabled(logical(.not.hasref,c_bool))
            ldum = iw_checkbox("Fit scale##powderbgfitscale",p%bg%fitscale,labelleft=.true.)
            call iw_tooltip("The scale factor of the reference is fitted to the profile; if this is&
               & off, it is the one given (SCALE)",ttshown,whendisabled=.true.)
            call igEndDisabled()
            noscale = .not.hasref .or. p%bg%fitscale
            call iw_text("Scale",alignframe=.true.,gap=.true.,disabled=noscale)
            call igBeginDisabled(logical(noscale,c_bool))
            ldum = iw_dragfloat_real8("##powderbgscale",x1=p%bg%scale,speed=0.01d0,min=0d0,sig=4,&
               flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
            call igEndDisabled()
            if (.not.(p%bg%scale >= 0d0)) p%bg%scale = 0d0
            call iw_tooltip("The scale factor of the reference: the one fitted, once the background&
               & has been calculated, or the one to use",ttshown,whendisabled=.true.)
         end if
       end associate
    end if

    ! the reflections of the pattern selected in the table: those it
    ! has, as the plot, if they are being calculated again
    ok = (w%pw%isel > 0)
    k0 = 0
    nrefl = 0
    if (ok) then
       associate(p => w%pw%pat(w%pw%isel))
         ok = p%done .and. .not.p%cancelled .and. (len_trim(p%errmsg) == 0) .and. (p%kind /= pwkind_xy)
         if (ok) call pattern_window(w%pw,p,k0,nrefl)
       end associate
    end if
    if (ok) then
       call iw_separatortext("Reflections (" // string(nrefl) // ")",w%pw%secrefl)
    else
       call iw_separatortext("Reflections",w%pw%secrefl)
    end if
    if (w%pw%secrefl%open) then
       if (w%pw%isel == 0) then
          call iw_text("Click a pattern in the table to list its reflections",disabled=.true.)
       elseif (w%pw%pat(w%pw%isel)%kind == pwkind_xy) then
          call iw_text("This pattern is a profile read from a file: it has no reflections",disabled=.true.)
       elseif (.not.ok) then
          call iw_text("The reflections of this pattern have not been calculated",disabled=.true.)
       elseif (nrefl == 0) then
          call iw_text("This pattern has no reflections in the 2θ range",disabled=.true.)
       else
          call reflections_table(w%pw%pat(w%pw%isel),k0,nrefl,ttshown)
       end if
    end if

    ! the plot fills the rest of the window, less the messages
    hmsg = msg_height(w%errmsg) + msg_height(w%okmsg)
    if (recurve .and. allocated(w%pw%pc)) deallocate(w%pw%pc)
    if (.not.allocated(w%pw%pc)) call make_curves(w%pw)
    hasplot = (size(w%pw%pc,1) > 0)
    if (hasplot) then
       call igGetContentRegionAvail(sz0)
       hmin = iw_calcheight(plot_minlines,0,.false.)
       sz0%y = max(sz0%y - hmsg,hmin)
       w%heightslack = w%heightslack + sz0%y - hmin
       ! (its size and its axes, for the image)
       w%smap%szmap = (/sz0%x,sz0%y/)
       call iw_plot_curves("##powderplot",w%pw%pc,"2θ (°)","Intensity",-1._c_float,sz0%y,w%pw%refit,&
          legendloc=ImPlotLocation_NorthEast,lims=w%pw%plotlims,legendout=.true.,hovered=hov,mouse=mouse,&
          xfit=w%pw%th2)
       ! (the reflection under the mouse, unless the plot is being dragged)
       if (hov) then
          if (.not.igIsMouseDown(ImGuiMouseButton_Left)) call reflection_tooltip(w%pw,mouse)
       end if
    elseif (w%pw%npat == 0) then
       call iw_text("Add a crystal with Add from Systems to plot its powder diffraction pattern, or&
          & a pattern read from a file with Add from File",disabled=.true.,wrap=.true.)
    else
       call iw_text("There is nothing to plot: no pattern is shown with its profile or its sticks,&
          & or none has anything in the 2θ range",disabled=.true.,wrap=.true.)
    end if

    ! the image of the plot that the file dialog asked for
    if (w%okfile_set .and. .not.w%okfile_read) then
       call export_plot(w)
       w%okfile_set = .false.
       newmsg = .true.
    end if

    ! the message from reading a pattern or writing the image (in
    ! view when it is new: the window may be too short for it)
    if (len_trim(w%errmsg) > 0) call iw_text(w%errmsg,danger=.true.,wrap=.true.)
    if (len_trim(w%okmsg) > 0) call iw_text(w%okmsg,wrap=.true.)
    if (newmsg) call igSetScrollHereY(1._c_float)

    ! the bottom row
    call iw_setpos_bottomright(len("Save Plot...") + len("Close"),2)
    if (iw_button("Save Plot...##powderpng",disabled=(dlgopen .or. .not.hasplot))) then
       w%errmsg = ""
       w%okmsg = ""
       w%okfile = okfile_default(0,"powder_pattern","png")
       idum = stack_create_window(wintype_dialog,.true.,wpurp_dialog_savemapfile,idparent=w%id,orraise=-1)
    end if
    call iw_tooltip("Save the plot to a PNG image file",ttshown,whendisabled=.true.)

    ! close button
    if (iw_button("Close",sameline=.true.)) doquit = .true.

    ! exit if focused and received the close keybinding
    if (iw_close_event(w%focused(),okcloses=.false.)) doquit = .true.

    ! quit = close the window
    if (doquit) call w%end()

  contains

    !> The height message str takes in the window, with the space
    !> after it: it is wrapped, and can have several lines. Zero if it
    !> is empty.
    function msg_height(str) result(h)
      use gui_main, only: g
      character(len=*), intent(in) :: str
      real(c_float) :: h

      type(ImVec2) :: avail, sz
      character(len=:,kind=c_char), allocatable, target :: strc

      h = 0._c_float
      if (len_trim(str) == 0) return
      call igGetContentRegionAvail(avail)
      strc = trim(str) // c_null_char
      call igCalcTextSize(sz,c_loc(strc),c_null_ptr,.false._c_bool,avail%x)
      h = sz%y + g%Style%ItemSpacing%y

    end function msg_height

  end subroutine draw_powder

  !> Draw the overlay of the blocking job of the powder diffraction
  !> window: the background of a profile, or the reflections of the
  !> patterns that are slow to calculate.
  module subroutine block_powder(w)
    use utils, only: iw_wait_overlay
    use tools_io, only: string
    class(window), intent(inout), target :: w

    integer :: i, n

    if (w%pw%bgjob > 0) then
       call iw_wait_overlay("Calculating the background...","",.true.)
       return
    end if

    n = 0
    do i = 1, w%pw%npat
       if (.not.pattern_ok(w%pw%pat(i))) cycle
       if (pattern_stale(w%pw,w%pw%pat(i))) n = n + 1
    end do
    call iw_wait_overlay("Calculating the powder patterns...","Patterns: " // string(n),.true.)

  end subroutine block_powder

  !> Run the blocking job of the powder diffraction window: calculate
  !> the background that the user asked for (pw%bgjob) or, if none,
  !> the reflections of the patterns that are out of date. If the
  !> former is cancelled, the pattern keeps the background it had. If
  !> the latter is, the patterns that were left are marked as such,
  !> and are calculated when their system or the radiation change,
  !> or when the user asks.
  module subroutine run_powder(w)
    use gui_main, only: begin_cancellable, end_cancellable
    use global, only: progress_start
    class(window), intent(inout), target :: w

    logical :: ldum
    integer :: i, n
    character(len=:), allocatable :: errmsg

    if (w%pw%bgjob > 0) then
       call begin_cancellable()
       call background_calc(w%pw,w%pw%bgjob,errmsg)
       w%pw%bgjob = 0
       if (end_cancellable()) errmsg = ""
       if (len_trim(errmsg) > 0) then
          w%errmsg = "Could not calculate the background: " // trim(errmsg)
          w%pw%newmsg = .true.
       end if
       return
    end if

    n = 0
    do i = 1, w%pw%npat
       if (.not.pattern_ok(w%pw%pat(i))) cycle
       if (pattern_stale(w%pw,w%pw%pat(i))) n = n + 1
    end do

    call begin_cancellable()
    call progress_start(n,"Patterns")
    call patterns_update(w%pw)
    ldum = end_cancellable()

  end subroutine run_powder

  !xx! private procedures

  !> Add a pattern to the patterns of the powder diffraction window
  !> (pw), the last one, with its id and its color, and select it in
  !> the table. The caller sets where it comes from.
  subroutine pattern_new(pw)
    type(powder_state), intent(inout) :: pw

    type(powder_pattern), allocatable :: aux(:)

    if (.not.allocated(pw%pat)) allocate(pw%pat(8))
    if (pw%npat == size(pw%pat,1)) then
       allocate(aux(2*pw%npat))
       aux(1:pw%npat) = pw%pat(1:pw%npat)
       call move_alloc(aux,pw%pat)
    end if
    pw%npat = pw%npat + 1
    pw%nextid = pw%nextid + 1
    pw%pat(pw%npat) = powder_pattern()
    associate(p => pw%pat(pw%npat))
      p%id = pw%nextid
      p%name = ""
      p%errmsg = ""
      p%bg%reffile = ""
      p%rgb = pattern_rgb(:,mod(p%id-1,ncolor)+1)
    end associate
    pw%isel = pw%npat
    if (allocated(pw%pc)) deallocate(pw%pc)
    pw%refit = .true.

  end subroutine pattern_new

  !> Add the pattern of the system in slot isys to the patterns of
  !> the powder diffraction window (pw), and select it in the table.
  subroutine pattern_add(pw,isys)
    use systems, only: sysc
    type(powder_state), intent(inout) :: pw
    integer, intent(in) :: isys

    call pattern_new(pw)
    associate(p => pw%pat(pw%npat))
      call p%sref%set(isys)
      p%name = trim(sysc(isys)%seed%name)
    end associate

  end subroutine pattern_add

  !> Add the pattern read from a file to the patterns of the powder
  !> diffraction window (pw), and select it in the table: a list of
  !> peaks if the file has the peaks extension (as the XRPD keyword
  !> writes it), and otherwise a profile, the angle (2*theta, degrees)
  !> and the intensity in two columns. The pattern was measured with
  !> the wavelength the file says or, if it says none, that of the
  !> window. If the file cannot be read or has no pattern, none is
  !> added and errmsg says why.
  subroutine pattern_add_file(pw,file,errmsg)
    use utils, only: file_name_base
    use tools_io, only: file_read_xy, lower
    type(powder_state), intent(inout) :: pw
    character(len=*), intent(in) :: file
    character(len=:), allocatable, intent(out) :: errmsg

    logical :: ispeaks
    integer :: idx, n
    real*8 :: lambda0
    real*8, allocatable :: x(:), y(:)
    type(xrpd_peaklist) :: pk

    errmsg = ""

    ! read the file
    lambda0 = pw%lambda
    idx = index(file,'.',.true.)
    ispeaks = .false.
    if (idx > 0) ispeaks = (lower(file(idx+1:)) == "peaks")
    if (ispeaks) then
       call pk%from_peaks_file(file,errmsg)
       if (len_trim(errmsg) == 0 .and. pk%npeak == 0) errmsg = "the file has no peaks"
       if (len_trim(errmsg) == 0 .and. pk%havepeakshape) then
          if (any(pk%fwhm(1:pk%npeak) < fwhm_min)) errmsg = "a peak has a width that is not positive"
       end if
       if (pk%havelambda) lambda0 = pk%lambda
    else
       call file_read_xy(file,n,x,y,errmsg)
       if (len_trim(errmsg) == 0 .and. n < 2) &
          errmsg = "the file has fewer than two points (two columns of numbers: angle and intensity)"
       if (len_trim(errmsg) == 0) then
          if (any(x < 0d0 .or. x > 180d0)) errmsg = "the angles are not between 0 and 180 degrees"
       end if
    end if
    if (len_trim(errmsg) > 0) then
       ! (the messages of the readers end with the file, which the caller gives)
       idx = index(errmsg,": " // trim(file))
       if (idx > 0) errmsg = errmsg(1:idx-1)
       return
    end if
    lambda0 = min(max(lambda0,lambda_min),lambda_max)

    ! the new pattern
    call pattern_new(pw)
    associate(p => pw%pat(pw%npat))
      p%file = file
      p%name = file_name_base(file)
      p%lambda0 = lambda0
      if (ispeaks) then
         p%kind = pwkind_peaks
         p%pk0 = pk
      else
         p%kind = pwkind_xy
         call move_alloc(x,p%x0)
         call move_alloc(y,p%y0)
      end if
      call pattern_convert(p,pw%lambda)
    end associate

  end subroutine pattern_add_file

  !> Remove pattern i from the patterns of the powder diffraction
  !> window (pw). The pattern selected in the table stays selected; if
  !> it is the one removed, the next one is (or the last one).
  subroutine pattern_remove(pw,i)
    type(powder_state), intent(inout) :: pw
    integer, intent(in) :: i

    integer :: j

    if (i < 1 .or. i > pw%npat) return
    do j = i, pw%npat-1
       pw%pat(j) = pw%pat(j+1)
    end do
    pw%npat = pw%npat - 1
    if (pw%isel > i) pw%isel = pw%isel - 1
    pw%isel = min(pw%isel,pw%npat)
    if (allocated(pw%pc)) deallocate(pw%pc)
    pw%refit = .true.

  end subroutine pattern_remove

  !> Whether the system in slot isys has a pattern in the powder
  !> diffraction window (pw).
  function pattern_listed(pw,isys) result(listed)
    use systems, only: sys_init
    type(powder_state), intent(in) :: pw
    integer, intent(in) :: isys
    logical :: listed

    integer :: i

    listed = .false.
    do i = 1, pw%npat
       if (pw%pat(i)%kind /= pwkind_calc) cycle
       listed = pw%pat(i)%sref%is(isys,sys_init)
       if (listed) return
    end do

  end function pattern_listed

  !> Whether pattern p of the powder diffraction window still has
  !> where it comes from: it was read from a file, or its system is
  !> there and initialized.
  function pattern_ok(p) result(ok)
    use systems, only: sys_init
    type(powder_pattern), intent(in) :: p
    logical :: ok

    ok = (p%kind /= pwkind_calc)
    if (.not.ok) ok = p%sref%ok(sys_init)

  end function pattern_ok

  !> The name of pattern p of the powder diffraction window in the
  !> plot: the number and the name of its system, or the name of its
  !> file.
  function pattern_label(p) result(label)
    use tools_io, only: string
    type(powder_pattern), intent(in) :: p
    character(len=:), allocatable :: label

    if (p%kind == pwkind_calc) then
       label = string(p%sref%id) // ": " // p%name
    else
       label = p%name
    end if

  end function pattern_label

  !> Whether pattern p of the powder diffraction window is drawn in
  !> the plot: it is shown, with its profile or its sticks. A profile
  !> read from a file has no sticks, and can have its background or
  !> what is left without it instead.
  function pattern_drawn(p) result(drawn)
    type(powder_pattern), intent(in) :: p
    logical :: drawn

    if (p%kind == pwkind_xy) then
       drawn = p%profile
       if (allocated(p%bg%y)) drawn = drawn .or. p%bg%drawbg .or. p%bg%drawsub
    else
       drawn = p%profile .or. p%sticks
    end if
    drawn = drawn .and. p%show

  end function pattern_drawn

  !> Whether the reflections of pattern p of the powder diffraction
  !> window have their own shapes: a list of peaks read from a file
  !> that gives them (widths and Gaussian fractions).
  function pattern_shaped(p) result(shaped)
    type(powder_pattern), intent(in) :: p
    logical :: shaped

    shaped = (p%kind == pwkind_peaks)
    if (shaped) shaped = p%pk0%havepeakshape

  end function pattern_shaped

  !> The 2*theta range (lo to hi, degrees) of the reflections that are
  !> in pattern p of the powder diffraction window (pw): the range of
  !> the window and, if the patterns have the tails of the peaks
  !> outside it, the peaks that are close enough to it for the width
  !> of the pattern.
  subroutine pattern_range(pw,p,lo,hi)
    type(powder_state), intent(in) :: pw
    type(powder_pattern), intent(in) :: p
    real*8, intent(out) :: lo, hi

    lo = pw%th2(1)
    hi = pw%th2(2)
    if (pw%soft) then
       lo = max(lo - soft_fac * p%sigma,0d0)
       hi = min(hi + soft_fac * p%sigma,180d0)
    end if

  end subroutine pattern_range

  !> The 2*theta range (lo to hi, degrees) of the reflections that
  !> are calculated for pattern p of the powder diffraction window
  !> (pw): some more than the pattern needs (pattern_range), so that a
  !> wider peak does not need them calculated again.
  subroutine pattern_calc_range(pw,p,lo,hi)
    type(powder_state), intent(in) :: pw
    type(powder_pattern), intent(in) :: p
    real*8, intent(out) :: lo, hi

    call pattern_range(pw,p,lo,hi)
    lo = max(lo - (pw%th2(1) - lo),0d0)
    hi = min(hi + (hi - pw%th2(2)),180d0)

  end subroutine pattern_calc_range

  !> Whether the reflections of pattern p of the powder diffraction
  !> window (pw) have to be calculated: they have not been, the system
  !> or the radiation have changed since, or they do not cover the
  !> 2*theta range; those of a pattern from a file, when they are not
  !> for the wavelength of the window. The system of the pattern must
  !> be initialized.
  function pattern_stale(pw,p) result(stale)
    use systems, only: sysc, sys_init
    type(powder_state), intent(in) :: pw
    type(powder_pattern), intent(in) :: p
    logical :: stale

    integer :: isys
    real*8 :: lo, hi

    stale = .not.p%done
    if (stale) return
    if (p%kind /= pwkind_calc) then
       stale = (p%lambda /= pw%lambda)
       return
    end if
    isys = p%sref%get(sys_init)
    if (isys == 0) return
    call pattern_range(pw,p,lo,hi)
    stale = (p%tgeom /= sysc(isys)%timelastchange_geometry) .or. (p%lambda /= pw%lambda) .or.&
       (p%fpol /= pw%fpol) .or. (lo < p%th2(1)) .or. (hi > p%th2(2))

  end function pattern_stale

  !> The time (seconds) it takes to calculate the reflections of
  !> pattern p of the powder diffraction window (pw), roughly. The
  !> system of the pattern must be initialized.
  function pattern_cost(pw,p) result(t)
    use systems, only: sys, sys_init
    use param, only: bohrtoa
    type(powder_state), intent(in) :: pw
    type(powder_pattern), intent(in) :: p
    real*8 :: t

    integer :: isys
    real*8 :: lo, hi, dmin

    ! (a pattern from a file takes no time)
    t = 0d0
    if (p%kind /= pwkind_calc) return
    isys = p%sref%get(sys_init)
    if (isys == 0) return
    call pattern_calc_range(pw,p,lo,hi)
    dmin = dspacing(pw%lambda,hi)
    t = cost_peaks * sys(isys)%c%omega * bohrtoa**3 / dmin**3 * real(sys(isys)%c%ncel,8)

  end function pattern_cost

  !> Calculate the reflections of pattern i of the powder diffraction
  !> window (pw) for its system and the radiation of the window, in
  !> the 2*theta range of pattern_calc_range. If the calculation is
  !> cancelled, or was before it started (in a blocking job), the
  !> pattern has no reflections and is marked as cancelled: it is not
  !> out of date. The system of the pattern must be initialized. A
  !> pattern from a file is converted to the wavelength of the window
  !> instead (pattern_convert).
  subroutine pattern_calc(pw,i)
    use systems, only: sys, sysc, sys_init
    use global, only: abort_requested
    use param, only: pi
    type(powder_state), intent(inout) :: pw
    integer, intent(in) :: i

    integer :: isys
    real*8 :: lo, hi

    associate(p => pw%pat(i))
      if (p%kind /= pwkind_calc) then
         call pattern_convert(p,pw%lambda)
         return
      end if
      isys = p%sref%get(sys_init)
      if (isys == 0) return
      call pattern_calc_range(pw,p,lo,hi)

      p%done = .true.
      p%tgeom = sysc(isys)%timelastchange_geometry
      p%lambda = pw%lambda
      p%fpol = pw%fpol
      p%th2 = (/lo,hi/)
      p%errmsg = ""
      p%cancelled = abort_requested
      if (.not.p%cancelled) then
         call sys(isys)%c%powder(1,lo,hi,pw%lambda,pw%fpol,th2p=p%th2p,ip=p%ip,hvecp=p%hvecp,errmsg=p%errmsg)
         p%cancelled = abort_requested
      end if
      if (p%cancelled .or. len_trim(p%errmsg) > 0) then
         ! (no reflections in the range is not an error: the pattern is flat)
         if (allocated(p%th2p)) deallocate(p%th2p)
         if (allocated(p%ip)) deallocate(p%ip)
         if (allocated(p%hvecp)) deallocate(p%hvecp)
         allocate(p%th2p(0),p%ip(0),p%hvecp(3,0))
         if (p%cancelled) p%errmsg = ""
         if (index(p%errmsg,"no peaks") > 0) p%errmsg = ""
      else
         ! (the kernel gives the angles in radians)
         p%th2p = p%th2p * 180d0 / pi
      end if
      ! (a peak is as high as the intensity of its reflection)
      p%hp = p%ip
    end associate

  end subroutine pattern_calc

  !> Convert pattern p of the powder diffraction window, read from a
  !> file, from the wavelength it was measured with to lambda (Å),
  !> that of the window: each point of a profile and each peak of a
  !> list goes to the angle that has the same distance between planes
  !> (a point that lambda cannot show gets a negative angle, and such
  !> a peak is left out), and the intensities are not changed. The
  !> peaks of a list are the reflections of the pattern; a peak with
  !> its own shape is as high as the shape makes it, and one without,
  !> as its intensity (those at the same angle are added into one
  !> reflection). A profile has no reflections.
  subroutine pattern_convert(p,lambda)
    use crystalmod, only: xrpd_th2_change_lambda
    use param, only: pi
    type(powder_pattern), intent(inout) :: p
    real*8, intent(in) :: lambda

    integer :: k, n, m

    p%done = .true.
    p%cancelled = .false.
    p%lambda = lambda
    p%errmsg = ""
    if (p%kind == pwkind_xy) then
       if (allocated(p%xp)) deallocate(p%xp)
       allocate(p%xp(size(p%x0,1)))
       call xrpd_th2_change_lambda(p%x0,p%lambda0,lambda,p%xp)
       return
    end if

    p%pk = p%pk0
    call p%pk%change_lambda(p%lambda0,lambda)
    n = p%pk%npeak
    if (allocated(p%th2p)) deallocate(p%th2p)
    if (allocated(p%ip)) deallocate(p%ip)
    if (allocated(p%hp)) deallocate(p%hp)
    if (pattern_shaped(p)) then
       ! (the top of a peak of unit area: Gaussian and Lorentzian parts)
       p%th2p = p%pk%th2(1:n)
       p%ip = p%pk%ip(1:n)
       p%hp = p%ip * (p%pk%cgau(1:n) * 2d0 * sqrt(log(2d0) / pi) + (1d0 - p%pk%cgau(1:n)) * 2d0 / pi) /&
          p%pk%fwhm(1:n)
    else
       ! (the peaks at the same angle are one reflection, as in a
       ! calculated pattern: the list is in order of angle)
       allocate(p%th2p(n),p%ip(n))
       m = 0
       do k = 1, n
          if (m > 0) then
             if (abs(p%pk%th2(k) - p%th2p(m)) < samepeak_eps) then
                p%ip(m) = p%ip(m) + p%pk%ip(k)
                cycle
             end if
          end if
          m = m + 1
          p%th2p(m) = p%pk%th2(k)
          p%ip(m) = p%pk%ip(k)
       end do
       p%th2p = p%th2p(1:m)
       p%ip = p%ip(1:m)
       p%hp = p%ip
    end if

  end subroutine pattern_convert

  !> Calculate the background of the pattern with number id of the
  !> powder diffraction window (pw), a profile read from a file, with
  !> the settings of the pattern (the BACKGROUND of the XRPD keyword),
  !> and drop the curves of the plot. The reference, if the pattern
  !> has one, is read from its file. If the background cannot be
  !> calculated, or the calculation is cancelled, the pattern keeps
  !> the one it had and errmsg says why.
  subroutine background_calc(pw,id,errmsg)
    use crystalmod, only: xrpd_calculate_background
    use tools_io, only: file_read_xy
    type(powder_state), intent(inout) :: pw
    integer, intent(in) :: id
    character(len=:), allocatable, intent(out) :: errmsg

    integer :: i, ip, na
    real*8 :: scale0, scale, sigma, noise
    real*8, allocatable :: xa(:), ya(:), yb(:)

    errmsg = ""
    ip = 0
    do i = 1, pw%npat
       if (pw%pat(i)%id == id .and. pw%pat(i)%kind == pwkind_xy) ip = i
    end do
    if (ip == 0) return

    associate(p => pw%pat(ip))
      ! the reference (file_read_xy leaves room in the arrays if it
      ! finds no points)
      if (len(p%bg%reffile) > 0) then
         call file_read_xy(p%bg%reffile,na,xa,ya,errmsg)
         if (len_trim(errmsg) > 0) return
         xa = xa(1:na)
         ya = ya(1:na)
      end if

      ! the background (xa and ya are absent if not allocated)
      scale0 = -1d0
      if (.not.p%bg%fitscale) scale0 = p%bg%scale
      noise = -1d0
      if (.not.p%bg%counts) noise = p%bg%noise
      call xrpd_calculate_background(p%x0,p%y0,yb,errmsg,nknot=int(p%bg%nknot),xa=xa,ya=ya,scale0=scale0,&
         scale=scale,nocounts=.not.p%bg%counts,noise0=noise,sigma=sigma)
      if (len_trim(errmsg) > 0) return
      call move_alloc(yb,p%bg%y)
      p%bg%sigma = sigma
      if (allocated(xa)) p%bg%scale = scale
    end associate
    if (allocated(pw%pc)) deallocate(pw%pc)

  end subroutine background_calc

  !> Calculate the reflections of the patterns of the powder
  !> diffraction window (pw) that are out of date (pattern_calc), and
  !> drop the curves of the plot. The axes of the plot are set to show
  !> a pattern that had no curve before.
  subroutine patterns_update(pw)
    use global, only: progress_step
    type(powder_state), intent(inout) :: pw

    integer :: i

    do i = 1, pw%npat
       if (.not.pattern_ok(pw%pat(i))) cycle
       if (.not.pattern_stale(pw,pw%pat(i))) cycle
       if (.not.pw%pat(i)%done .or. pw%pat(i)%cancelled) pw%refit = .true.
       call pattern_calc(pw,i)
       ! (the progress bar of the blocking job, run_powder)
       call progress_step()
    end do
    if (allocated(pw%pc)) deallocate(pw%pc)

  end subroutine patterns_update

  !> The reflections of pattern p of the powder diffraction window
  !> (pw) that are in the 2*theta range of the window: they are in
  !> order of angle, so those from k0+1 to k0+n (n is zero if there
  !> are none, or they are not calculated).
  subroutine pattern_window(pw,p,k0,n)
    type(powder_state), intent(in) :: pw
    type(powder_pattern), intent(in) :: p
    integer, intent(out) :: k0, n

    k0 = 0
    n = 0
    if (.not.allocated(p%th2p)) return
    k0 = count(p%th2p < pw%th2(1))
    n = count(p%th2p <= pw%th2(2)) - k0

  end subroutine pattern_window

  !> Distance (angstrom) between the planes of the reflection at
  !> angle th2 (2*theta, degrees) for wavelength lambda (angstrom).
  function dspacing(lambda,th2) result(d)
    use param, only: rad
    real*8, intent(in) :: lambda, th2
    real*8 :: d

    d = lambda / (2d0 * sin(0.5d0 * th2 * rad))

  end function dspacing

  !> Make the curves of the plot of the powder diffraction window
  !> (pw%pc) from the reflections of the patterns that are shown: each
  !> one with Gaussian peaks of its width, its highest point in the
  !> 2*theta range at 100, times its scale factor and plus its offset
  !> and, if the patterns are stacked, the height of those before it.
  !> A pattern has a profile, sticks at its reflections (as high as
  !> the peak of a reflection alone), or both; with neither, it is
  !> as if it were not shown. The peaks of a list read from a file
  !> that gives their shapes have those instead, and a profile read
  !> from a file is drawn as it is, its highest point in the range at
  !> 100; its background and what is left without it are curves of
  !> their own. Sets where each pattern is in the plot (ybase, yfac).
  subroutine make_curves(pw)
    use utils, only: iw_plotkind_line, iw_plotkind_sticks
    use tools_math, only: synthetic_powder
    use tools_io, only: string
    type(powder_state), intent(inout) :: pw

    integer :: i, nc, nshown, k0, n
    real*8 :: lo, hi, fnorm, hmax
    real*8, allocatable :: t(:), ih(:)
    logical :: drawbg, drawsub
    logical, allocatable :: inrange(:)
    character(len=:), allocatable :: label, errmsg, sid, lbg, lsub
    real(c_float) :: rgbsub(3)
    real*8, allocatable :: xr(:), yr(:), ybr(:)
    type(iw_plotcurve), allocatable :: pc(:)
    type(xrpd_peaklist) :: pk

    ! (a pattern has three curves at most)
    allocate(pc(3*pw%npat))
    nc = 0
    nshown = 0
    do i = 1, pw%npat
       associate(p => pw%pat(i))
         p%ybase = 0d0
         p%yfac = 0d0
         if (.not.pattern_drawn(p)) cycle
         nshown = nshown + 1
         if (.not.p%done) cycle
         p%ybase = p%offset
         if (pw%stack) p%ybase = p%ybase + stack_step * real(nshown-1,8)
         sid = string(p%id)
         label = pattern_label(p) // "##powdercurve" // sid

         if (p%kind == pwkind_xy) then
            ! a profile read from a file: its points in the range,
            ! its background and what is left without it. The highest
            ! point of those drawn is at 100
            inrange = (p%xp >= pw%th2(1) .and. p%xp <= pw%th2(2))
            if (.not.any(inrange)) cycle
            drawbg = allocated(p%bg%y) .and. p%bg%drawbg
            drawsub = allocated(p%bg%y) .and. p%bg%drawsub
            xr = pack(p%xp,inrange)
            yr = pack(p%y0,inrange)
            if (allocated(p%bg%y)) ybr = pack(p%bg%y,inrange)
            hmax = -huge(1d0)
            if (p%profile) hmax = maxval(yr)
            if (drawbg) hmax = max(hmax,maxval(ybr))
            if (drawsub) hmax = max(hmax,maxval(yr - ybr))
            fnorm = p%scale
            if (hmax > 100d0 * tiny(1d0)) fnorm = fnorm * 100d0 / hmax
            ! (under the entry of the profile in the legend, if it is
            ! drawn; with the name of the pattern otherwise)
            if (p%profile) then
               call add_line(label,p%rgb,xr,yr * fnorm + p%ybase)
               lbg = "  background"
               lsub = "  subtracted"
               rgbsub = p%rgb + sub_tint * (1._c_float - p%rgb)
            else
               lbg = pattern_label(p) // " (background)"
               lsub = pattern_label(p) // " (subtracted)"
               rgbsub = p%rgb
            end if
            if (drawbg) call add_line(lbg // "##powdercurvebg" // sid,bg_shade * p%rgb,xr,ybr * fnorm + p%ybase)
            if (drawsub) call add_line(lsub // "##powdercurvesub" // sid,rgbsub,xr,(yr - ybr) * fnorm + p%ybase)
            cycle
         end if
         if (.not.allocated(p%th2p)) cycle

         ! the profile, also for the height of the sticks
         if (pattern_shaped(p)) then
            ! (peaks with their own shapes, whose tails are long: all
            ! of them, or those in the range)
            if (pw%soft) then
               if (p%pk%npeak == 0) cycle
               call p%pk%calculate_profile(int(pw%npts),t,ih,errmsg,pw%th2(1),pw%th2(2))
            else
               pk = p%pk
               call pk%restrict(pw%th2(1),pw%th2(2))
               if (pk%npeak == 0) cycle
               call pk%calculate_profile(int(pw%npts),t,ih,errmsg,pw%th2(1),pw%th2(2))
            end if
            if (len_trim(errmsg) > 0) cycle
            hmax = maxval(ih)
            fnorm = 0d0
            if (hmax > 100d0 * tiny(1d0)) then
               fnorm = 100d0 / hmax
               ih = ih * fnorm
            end if
         else
            call pattern_range(pw,p,lo,hi)
            inrange = (p%th2p >= lo .and. p%th2p <= hi)
            if (.not.any(inrange)) cycle
            call synthetic_powder(pw%th2(1),pw%th2(2),int(pw%npts),p%sigma,pack(p%th2p,inrange),&
               pack(p%ip,inrange),t,ih,fnorm)
         end if

         ! the height of the reflections: that of the profile, but the
         ! strongest in the range is 100 at most (if the points are
         ! too far apart for the width of the peaks, the profile
         ! misses their tops and its factor is too much)
         call pattern_window(pw,p,k0,n)
         if (n > 0) then
            hmax = maxval(p%hp(k0+1:k0+n))
            if (hmax > 0d0) then
               p%yfac = 100d0 / hmax
               if (fnorm > 0d0) p%yfac = min(p%yfac,fnorm)
               p%yfac = p%yfac * p%scale
            end if
         end if
         if (p%profile) call add_line(label,p%rgb,t,ih * p%scale + p%ybase)

         ! the sticks: the reflections in the range (same entry of
         ! the legend as the profile)
         if (p%sticks .and. n > 0) then
            nc = nc + 1
            pc(nc)%label = label
            pc(nc)%kind = iw_plotkind_sticks
            pc(nc)%rgb = p%rgb
            pc(nc)%x = p%th2p(k0+1:k0+n)
            pc(nc)%y = p%ybase + p%hp(k0+1:k0+n) * p%yfac
            pc(nc)%base = p%ybase
         end if
       end associate
    end do
    pw%pc = pc(1:nc)

  contains
    !> Add a line with the given label, color and points to the curves.
    subroutine add_line(label,rgb,x,y)
      character(len=*), intent(in) :: label
      real(c_float), intent(in) :: rgb(3)
      real*8, intent(in) :: x(:), y(:)

      nc = nc + 1
      pc(nc)%label = label
      pc(nc)%kind = iw_plotkind_line
      pc(nc)%rgb = rgb
      pc(nc)%x = x
      pc(nc)%y = y

    end subroutine add_line

  end subroutine make_curves

  !> The table of reflections k0+1 to k0+n of pattern p of the powder
  !> diffraction window, those in the 2*theta range (pattern_window,
  !> n > 0): indices (a calculated pattern only), angle, interplanar
  !> distance and intensity relative to the strongest of them (100).
  !> ttshown is the tooltip flag.
  subroutine reflections_table(p,k0,n,ttshown)
    use utils, only: iw_text, iw_table_column, iw_table_headers_row, iw_calcheight
    use tools_io, only: string
    type(powder_pattern), intent(in) :: p
    integer, intent(in) :: k0, n
    logical, intent(inout) :: ttshown

    integer :: k, kr
    integer(c_int) :: tflags, ic
    logical :: hkl
    real*8 :: imax
    character(len=:), allocatable :: tips
    type(ImVec2) :: sz0
    type(c_ptr), target :: clipper
    type(ImGuiListClipper), pointer :: clipper_f
    character(len=:,kind=c_char), allocatable, target :: str1

    imax = maxval(p%ip(k0+1:k0+n))
    if (.not.(imax > 0d0)) imax = 1d0

    tflags = ImGuiTableFlags_None
    tflags = ior(tflags,ImGuiTableFlags_NoSavedSettings)
    tflags = ior(tflags,ImGuiTableFlags_RowBg)
    tflags = ior(tflags,ImGuiTableFlags_Borders)
    tflags = ior(tflags,ImGuiTableFlags_ScrollY)
    str1 = "##powderreflections" // c_null_char
    sz0%x = 0._c_float
    sz0%y = iw_calcheight(refl_nrows,1,.false.)
    ! (ic: the columns before the angle)
    hkl = (p%kind == pwkind_calc)
    ic = 0_c_int
    tips = ""
    if (hkl) then
       ic = 3_c_int
       tips = repeat("Indices of the reflection: one of those at this angle" // c_null_char,3)
    end if
    tips = tips // "Diffraction angle" // c_null_char //&
       "Distance between the planes of the reflection" // c_null_char //&
       "Intensity of the reflections at this angle, relative to the strongest in the 2θ&
       & range (100)" // c_null_char
    if (igBeginTable(c_loc(str1),ic+3_c_int,tflags,sz0,0._c_float)) then
       if (hkl) then
          call iw_table_column("h",id=0_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_column("k",id=1_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_column("l",id=2_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
       end if
       call iw_table_column("2θ (°)",id=ic,flags=ImGuiTableColumnFlags_WidthFixed)
       call iw_table_column("d (Å)",id=ic+1_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
       call iw_table_column("Intensity",id=ic+2_c_int,flags=ImGuiTableColumnFlags_WidthStretch)
       call iw_table_headers_row(freezetop=.true.,ttshown=ttshown,tooltips=tips)

       clipper = ImGuiListClipper_ImGuiListClipper()
       call ImGuiListClipper_Begin(clipper,int(n,c_int),-1._c_float)
       do while (ImGuiListClipper_Step(clipper))
          call c_f_pointer(clipper,clipper_f)
          do kr = clipper_f%DisplayStart+1, clipper_f%DisplayEnd
             k = k0 + kr
             call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
             if (hkl) then
                if (igTableSetColumnIndex(0_c_int)) call iw_text(string(p%hvecp(1,k)))
                if (igTableSetColumnIndex(1_c_int)) call iw_text(string(p%hvecp(2,k)))
                if (igTableSetColumnIndex(2_c_int)) call iw_text(string(p%hvecp(3,k)))
             end if
             if (igTableSetColumnIndex(ic)) call iw_text(string(p%th2p(k),'f',decimal=3))
             if (igTableSetColumnIndex(ic+1_c_int)) call iw_text(string(dspacing(p%lambda,p%th2p(k)),'f',decimal=4))
             if (igTableSetColumnIndex(ic+2_c_int)) call iw_text(string(p%ip(k) / imax * 100d0,'f',decimal=2))
          end do
       end do
       call ImGuiListClipper_End(clipper)
       call ImGuiListClipper_destroy(clipper)
       call igEndTable()
    end if

  end subroutine reflections_table

  !> The tooltip of the reflection under the mouse in the plot of the
  !> powder diffraction window (pw), if there is one within hover_tol
  !> pixels of it: its pattern, indices, angle, interplanar distance
  !> and intensity relative to the strongest reflection of the pattern
  !> in the 2*theta range (100). A reflection is the line from the
  !> baseline of its pattern to the top of its peak, whether or not
  !> the sticks are drawn. mouse is the report of iw_plot_curves:
  !> position in the units of the axes and pixels per unit.
  subroutine reflection_tooltip(pw,mouse)
    use utils, only: iw_text
    use tools_io, only: string
    type(powder_state), intent(in) :: pw
    real*8, intent(in) :: mouse(4)

    integer :: i, k, k0, n, ibest, kbest
    real*8 :: best, dx, dy, d, top, imax

    ibest = 0
    kbest = 0
    best = hover_tol
    do i = 1, pw%npat
       associate(p => pw%pat(i))
         ! (the patterns that are in the plot)
         if (.not.(p%yfac > 0d0)) cycle
         call pattern_window(pw,p,k0,n)
         do k = k0+1, k0+n
            dx = abs(p%th2p(k) - mouse(1)) * mouse(3)
            if (dx > best) cycle
            top = p%ybase + p%hp(k) * p%yfac
            dy = max(min(p%ybase,top) - mouse(2),mouse(2) - max(p%ybase,top),0d0) * mouse(4)
            d = sqrt(dx * dx + dy * dy)
            if (d < best) then
               best = d
               ibest = i
               kbest = k
            end if
         end do
       end associate
    end do
    if (ibest == 0) return

    associate(p => pw%pat(ibest))
      call pattern_window(pw,p,k0,n)
      imax = maxval(p%ip(k0+1:k0+n))
      if (.not.(imax > 0d0)) imax = 1d0
      call igBeginTooltip()
      call iw_text(pattern_label(p))
      if (p%kind == pwkind_calc) then
         call iw_text("hkl: " // string(p%hvecp(1,kbest)) // " " // string(p%hvecp(2,kbest)) // " " //&
            string(p%hvecp(3,kbest)))
      end if
      call iw_text("2θ: " // string(p%th2p(kbest),'f',decimal=3) // "°")
      call iw_text("d: " // string(dspacing(p%lambda,p%th2p(kbest)),'f',decimal=4) // " Å")
      call iw_text("Intensity: " // string(p%ip(kbest) / imax * 100d0,'f',decimal=2))
      call igEndTooltip()
    end associate

  end subroutine reflection_tooltip

  !> Write the plot of the powder diffraction window (w), as shown in
  !> it, to the PNG file the file dialog gave (w%okfile).
  subroutine export_plot(w)
    use utils, only: iw_plot_curves
    class(window), intent(inout), target :: w

    type(print_job) :: pj
    logical :: ok, ldum

    w%errmsg = ""
    w%okmsg = ""
    if (.not.allocated(w%pw%pc)) call make_curves(w%pw)
    ok = (size(w%pw%pc,1) > 0) .and. all(w%smap%szmap > 0._c_float)
    if (.not.ok) then
       w%errmsg = "There is no plot to save"
       return
    end if

    ! the plot in the print context
    call print_image_start(pj,w%smap%szmap,w%smap%imgscale)
    do while (print_image_next(pj))
       ldum = .false.
       call iw_plot_curves("##powderplot",w%pw%pc,"2θ (°)","Intensity",-1._c_float,w%smap%szmap(2),ldum,&
          legendloc=ImPlotLocation_NorthEast,lims=w%pw%plotlims,legendout=.true.,forprint=.true.)
    end do
    call print_image_finish(pj,w%okfile,"Plot",w%errmsg,w%okmsg)

  end subroutine export_plot

end submodule powder
