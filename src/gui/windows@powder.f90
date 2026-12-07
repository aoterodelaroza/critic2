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
  ! subroutine pattern_add(pw,isys)
  ! subroutine pattern_remove(pw,i)
  ! function pattern_listed(pw,isys) result(listed)
  ! subroutine pattern_range(pw,p,lo,hi)
  ! subroutine pattern_calc_range(pw,p,lo,hi)
  ! function pattern_stale(pw,p) result(stale)
  ! function pattern_cost(pw,p) result(t)
  ! subroutine pattern_calc(pw,i)
  ! subroutine patterns_update(pw)
  ! function pattern_nrefl(pw,p) result(n)
  ! subroutine make_curves(pw)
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
  integer, parameter :: plot_minlines = 10 ! least height of the plot (lines)
  real*8, parameter :: stack_step = 100d0 ! stacked patterns: the height of each (the highest point is 100)
  real*8, parameter :: th2_minwidth = 0.1d0 ! narrowest 2*theta range (degrees)

contains

  !> Draw the powder diffraction window: the radiation, the table of
  !> patterns (one per crystal chosen from the tree), the settings of
  !> the pattern selected in it, and the plot. The reflections of a
  !> pattern are calculated again when its system or the radiation
  !> change.
  module subroutine draw_powder(w)
    use interfaces_glfw, only: glfwGetTime
    use systems, only: sys, sysc, sys_init, ok_system
    use utils, only: iw_text, iw_button, iw_tooltip, iw_dragfloat_real8, iw_close_event,&
       iw_setpos_bottomright, iw_table_column, iw_table_headers_row, iw_calcheight,&
       iw_separatortext, iw_checkbox, iw_plot_curves, iw_highlight_selectable, iw_coloredit,&
       iw_inputint, iw_menuitem
    use tools_io, only: string
    class(window), intent(inout), target :: w

    logical :: doquit, ldum, ch, ok, clicked, still, dlgopen, hasplot, recurve, stale
    integer :: i, isys, ncrys, ncryssel, nloading, nstale, idum, iremove
    integer, allocatable :: idx(:)
    integer(c_int) :: tflags
    real(c_float) :: hmin, hmsg
    real*8 :: tcost, now
    type(ImVec2) :: sz0
    character(len=:), allocatable :: name, sid
    character(len=:,kind=c_char), allocatable, target :: str1

    logical, save :: ttshown = .false. ! tooltip flag

    doquit = .false.
    recurve = .false. ! the curves of the plot are made again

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

    ! the patterns of the systems that are gone are removed
    i = 1
    do while (i <= w%pw%npat)
       if (w%pw%pat(i)%sref%ok(sys_init)) then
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
         isys = p%sref%get(sys_init)
         name = trim(sysc(isys)%seed%name)
         ok = allocated(p%name)
         if (ok) ok = (p%name == name)
         if (.not.ok) then
            p%name = name
            recurve = .true.
         end if
         if (pattern_stale(w%pw,p)) then
            nstale = nstale + 1
            tcost = tcost + pattern_cost(w%pw,p)
            if (now - sysc(isys)%timelastchange_geometry < job_wait) still = .false.
         end if
       end associate
    end do
    if (nstale > 0) then
       if (tcost < cost_inline) then
          call patterns_update(w%pw)
       elseif (still .and. .not.(igIsAnyItemActive() .and. w%focused())) then
          ! (a blocking job, run_powder: not while a system is moving
          ! or a setting of this window is being changed)
          ldum = w%request_block()
       end if
    end if

    ! a file dialog for the image of the plot is open
    dlgopen = .false.
    do i = 1, nwin
       if (win(i)%isopen .and. win(i)%type == wintype_dialog) then
          if (win(i)%purpose == wpurp_dialog_savemapfile .and. win(i)%parent() == w%id) dlgopen = .true.
       end if
    end do

    ! the radiation: all the patterns share it
    call iw_separatortext("Radiation",w%pw%secrad,hasmore=.true.)
    if (w%pw%secrad%open) then
       call iw_text("Wavelength (Å)",alignframe=.true.)
       ldum = iw_dragfloat_real8("##powderlambda",x1=w%pw%lambda,speed=0.001d0,min=0.01d0,max=10d0,&
          decimal=4,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
       if (.not.(w%pw%lambda >= 0.01d0)) w%pw%lambda = 0.01d0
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
          call iw_table_column("System",id=2_c_int,flags=ImGuiTableColumnFlags_WidthStretch)
          call iw_table_column("Reflections",id=3_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_headers_row(freezetop=.true.,ttshown=ttshown,tooltips=&
             "Draw the pattern in the plot, and its color" // c_null_char //&
             "Number of the system" // c_null_char //&
             "Name of the system. Click a pattern to change its settings" // c_null_char //&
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
               if (igTableSetColumnIndex(1_c_int)) call iw_text(string(p%sref%id),alignframe=.true.)
               if (igTableSetColumnIndex(2_c_int)) call iw_text(p%name,alignframe=.true.)
               if (igTableSetColumnIndex(3_c_int)) then
                  stale = pattern_stale(w%pw,p)
                  if (stale) then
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
                     call iw_text(string(pattern_nrefl(w%pw,p)),alignframe=.true.)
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
            call iw_text("Peak width (°)",alignframe=.true.)
            ldum = iw_dragfloat_real8("##powdersigma",x1=p%sigma,speed=0.001d0,min=0.001d0,max=5d0,&
               decimal=3,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
            ch = ch .or. ldum
            if (.not.(p%sigma >= 0.001d0)) p%sigma = 0.001d0
            call iw_tooltip("Gaussian broadening of the diffraction peaks of this pattern (the&
               & SIGMA of the POWDER keyword)",ttshown)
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
            if (ch) recurve = .true.
          end associate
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
          legendloc=ImPlotLocation_NorthEast,lims=w%pw%plotlims,legendout=.true.)
    elseif (w%pw%npat == 0) then
       call iw_text("Add a crystal with Add from Systems to plot its powder diffraction pattern",&
          disabled=.true.,wrap=.true.)
    else
       call iw_text("There is nothing to plot: no pattern is shown, or none has reflections in&
          & the 2θ range",disabled=.true.,wrap=.true.)
    end if

    ! the image of the plot that the file dialog asked for
    if (w%okfile_set) then
       call export_plot(w)
       w%okfile_set = .false.
    end if

    ! the message from writing the image
    if (len_trim(w%errmsg) > 0) call iw_text(w%errmsg,danger=.true.,wrap=.true.)
    if (len_trim(w%okmsg) > 0) call iw_text(w%okmsg,wrap=.true.)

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
  !> window: the reflections of the patterns that are slow to calculate.
  module subroutine block_powder(w)
    use systems, only: sys_init
    use utils, only: iw_wait_overlay
    use tools_io, only: string
    class(window), intent(inout), target :: w

    integer :: i, n

    n = 0
    do i = 1, w%pw%npat
       if (.not.w%pw%pat(i)%sref%ok(sys_init)) cycle
       if (pattern_stale(w%pw,w%pw%pat(i))) n = n + 1
    end do
    call iw_wait_overlay("Calculating the powder patterns...","Patterns: " // string(n),.true.)

  end subroutine block_powder

  !> Run the blocking job of the powder diffraction window: calculate
  !> the reflections of the patterns that are out of date. If it is
  !> cancelled, the patterns that were left are marked as such, and
  !> are calculated when their system or the radiation change, or
  !> when the user asks.
  module subroutine run_powder(w)
    use gui_main, only: begin_cancellable, end_cancellable
    use systems, only: sys_init
    use global, only: progress_start
    class(window), intent(inout), target :: w

    logical :: ldum
    integer :: i, n

    n = 0
    do i = 1, w%pw%npat
       if (.not.w%pw%pat(i)%sref%ok(sys_init)) cycle
       if (pattern_stale(w%pw,w%pw%pat(i))) n = n + 1
    end do

    call begin_cancellable()
    call progress_start(n,"Patterns")
    call patterns_update(w%pw)
    ldum = end_cancellable()

  end subroutine run_powder

  !xx! private procedures

  !> Add the pattern of the system in slot isys to the patterns of
  !> the powder diffraction window (pw), and select it in the table.
  subroutine pattern_add(pw,isys)
    use systems, only: sysc
    type(powder_state), intent(inout) :: pw
    integer, intent(in) :: isys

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
      call p%sref%set(isys)
      p%name = trim(sysc(isys)%seed%name)
      p%errmsg = ""
      p%rgb = pattern_rgb(:,mod(p%id-1,ncolor)+1)
    end associate
    pw%isel = pw%npat
    if (allocated(pw%pc)) deallocate(pw%pc)
    pw%refit = .true.

  end subroutine pattern_add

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
       listed = pw%pat(i)%sref%is(isys,sys_init)
       if (listed) return
    end do

  end function pattern_listed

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
  !> 2*theta range. The system of the pattern must be initialized.
  function pattern_stale(pw,p) result(stale)
    use systems, only: sysc, sys_init
    type(powder_state), intent(in) :: pw
    type(powder_pattern), intent(in) :: p
    logical :: stale

    integer :: isys
    real*8 :: lo, hi

    stale = .not.p%done
    if (stale) return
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
    use param, only: bohrtoa, pi
    type(powder_state), intent(in) :: pw
    type(powder_pattern), intent(in) :: p
    real*8 :: t

    integer :: isys
    real*8 :: lo, hi, dmin

    t = 0d0
    isys = p%sref%get(sys_init)
    if (isys == 0) return
    call pattern_calc_range(pw,p,lo,hi)
    dmin = pw%lambda / (2d0 * sin(0.5d0 * hi * pi / 180d0))
    t = cost_peaks * sys(isys)%c%omega * bohrtoa**3 / dmin**3 * real(sys(isys)%c%ncel,8)

  end function pattern_cost

  !> Calculate the reflections of pattern i of the powder diffraction
  !> window (pw) for its system and the radiation of the window, in
  !> the 2*theta range of pattern_calc_range. If the calculation is
  !> cancelled, or was before it started (in a blocking job), the
  !> pattern has no reflections and is marked as cancelled: it is not
  !> out of date. The system of the pattern must be initialized.
  subroutine pattern_calc(pw,i)
    use systems, only: sys, sysc, sys_init
    use global, only: abort_requested
    use param, only: pi
    type(powder_state), intent(inout) :: pw
    integer, intent(in) :: i

    integer :: isys
    real*8 :: lo, hi

    associate(p => pw%pat(i))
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
    end associate

  end subroutine pattern_calc

  !> Calculate the reflections of the patterns of the powder
  !> diffraction window (pw) that are out of date (pattern_calc), and
  !> drop the curves of the plot. The axes of the plot are set to show
  !> a pattern that had no curve before.
  subroutine patterns_update(pw)
    use systems, only: sys_init
    use global, only: progress_step
    type(powder_state), intent(inout) :: pw

    integer :: i

    do i = 1, pw%npat
       if (.not.pw%pat(i)%sref%ok(sys_init)) cycle
       if (.not.pattern_stale(pw,pw%pat(i))) cycle
       if (.not.pw%pat(i)%done .or. pw%pat(i)%cancelled) pw%refit = .true.
       call pattern_calc(pw,i)
       ! (the progress bar of the blocking job, run_powder)
       call progress_step()
    end do
    if (allocated(pw%pc)) deallocate(pw%pc)

  end subroutine patterns_update

  !> Number of reflections of pattern p of the powder diffraction
  !> window (pw) in the 2*theta range of the window.
  function pattern_nrefl(pw,p) result(n)
    type(powder_state), intent(in) :: pw
    type(powder_pattern), intent(in) :: p
    integer :: n

    n = 0
    if (allocated(p%th2p)) n = count(p%th2p >= pw%th2(1) .and. p%th2p <= pw%th2(2))

  end function pattern_nrefl

  !> Make the curves of the plot of the powder diffraction window
  !> (pw%pc) from the reflections of the patterns that are shown: each
  !> one with Gaussian peaks of its width, its highest point in the
  !> 2*theta range at 100, times its scale factor and plus its offset
  !> and, if the patterns are stacked, the height of those before it.
  subroutine make_curves(pw)
    use utils, only: iw_plotkind_line
    use tools_math, only: synthetic_powder
    use tools_io, only: string
    type(powder_state), intent(inout) :: pw

    integer :: i, nc, nshown
    real*8 :: lo, hi
    real*8, allocatable :: t(:), ih(:)
    logical, allocatable :: inrange(:)
    type(iw_plotcurve), allocatable :: pc(:)

    allocate(pc(pw%npat))
    nc = 0
    nshown = 0
    do i = 1, pw%npat
       associate(p => pw%pat(i))
         if (.not.p%show) cycle
         nshown = nshown + 1
         if (.not.p%done .or. .not.allocated(p%th2p)) cycle
         call pattern_range(pw,p,lo,hi)
         inrange = (p%th2p >= lo .and. p%th2p <= hi)
         if (.not.any(inrange)) cycle
         call synthetic_powder(pw%th2(1),pw%th2(2),int(pw%npts),p%sigma,pack(p%th2p,inrange),&
            pack(p%ip,inrange),t,ih)
         nc = nc + 1
         pc(nc)%label = string(p%sref%id) // ": " // p%name // "##powdercurve" // string(p%id)
         pc(nc)%kind = iw_plotkind_line
         pc(nc)%rgb = p%rgb
         pc(nc)%x = t
         pc(nc)%y = ih * p%scale + p%offset
         if (pw%stack) pc(nc)%y = pc(nc)%y + stack_step * real(nshown-1,8)
       end associate
    end do
    pw%pc = pc(1:nc)

  end subroutine make_curves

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
