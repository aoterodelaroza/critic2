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
  ! function window_raise() result(ipw)
  ! function dialog_open(id) result(isopen)
  ! subroutine pattern_new(pw)
  ! subroutine pattern_add(pw,isys)
  ! subroutine pattern_add_file(pw,file,errmsg)
  ! subroutine pattern_remove(pw,i)
  ! function pattern_listed(pw,isys) result(listed)
  ! function pattern_system(pw,isys) result(ip)
  ! subroutine pattern_show_system(pw,recurve)
  ! function pattern_ok(p) result(ok)
  ! function pattern_label(p) result(label)
  ! function pattern_drawn(p) result(drawn)
  ! function pattern_shaped(p) result(shaped)
  ! subroutine pattern_range(pw,p,lo,hi)
  ! subroutine pattern_calc_range(pw,p,lo,hi)
  ! function pattern_stale(pw,p) result(stale)
  ! function is_peaks_file(file)
  ! function pattern_cost(pw,p) result(t)
  ! subroutine pattern_calc(pw,i)
  ! subroutine pattern_file_reflections(p)
  ! subroutine background_calc(pw,id,errmsg)
  ! subroutine fit_calc(pw,id,file,errmsg)
  ! subroutine fit_clear(p)
  ! subroutine settings_fix(lambda,fpol,th2,sigma,scale)
  ! subroutine pattern_settings_set(pw,i,lam,pol,th2,draw,recurve)
  ! function fit_input(p) result(y)
  ! function pattern_index(pw,id) result(ip)
  ! subroutine patterns_update(pw)
  ! subroutine pattern_window(p,k0,n)
  ! function dspacing(lambda,th2) result(d)
  ! subroutine pattern_profile(pw,p,t,ih,fnorm,ok)
  ! subroutine make_curves(pw)
  ! subroutine reflections_table(w,p,k0,n,height,ksel,kmark,scroll,khov,kclick,ttshown)
  ! function reflection_index(p,r) result(k)
  ! subroutine reflection_at(pw,mouse,r)
  ! subroutine reflection_tooltip(pw,r)
  ! subroutine reflection_marks(pw,marks,nm)
  ! subroutine export_plot(w)
  ! subroutine export_data(w)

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
  integer, parameter :: global_nchar = 7 ! characters in each number of the global options
  integer, parameter :: refl_nrows = 6 ! rows of the table of reflections in view
  integer, parameter :: plot_minlines = 9 ! least height of the plot (lines)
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
  character(len=*), parameter :: peaks_filter = "Lists of peaks (peaks){.peaks}"
  integer, parameter :: itoken_pattern = 1
  integer, parameter :: itoken_reference = 2
  integer, parameter :: itoken_refit = 3
  integer, parameter :: itoken_pattern_compare = 4

  ! the tables of the window, for table_write_*
  integer, parameter :: itable_patterns = 1
  integer, parameter :: itable_reflections = 2

  ! what the data file that a file dialog asks for gets (pw%dlgsave),
  ! and the types of file of those dialogs
  integer, parameter :: pwsave_plot = 0 ! the curves of the plot
  integer, parameter :: pwsave_bg = 1 ! a profile, its background and what is left without it
  integer, parameter :: pwsave_fit = 2 ! the profile fitted to a profile
  integer, parameter :: pwsave_peaks = 3 ! the list of peaks fitted to a profile
  character(len=*), parameter :: xy_save_filter = "Pattern (*.xy) {.xy}"
  character(len=*), parameter :: peaks_save_filter = "List of peaks (*.peaks) {.peaks}"
  character(len=*), parameter :: data_save_filter = "Text data (*.dat) {.dat}"

  ! the blocking jobs of the window (pw%job), besides the reflections
  ! of the patterns: the background and the fit of a profile
  integer, parameter :: pwjob_none = 0
  integer, parameter :: pwjob_bg = 1
  integer, parameter :: pwjob_fit = 2

  integer(c_int), parameter :: nknot_max = 200_c_int ! most knots of the spline of a background
  real(c_float), parameter :: bg_shade = 0.6_c_float ! the color of a background: that of its pattern, this much darker
  real(c_float), parameter :: sub_tint = 0.5_c_float ! a subtracted profile drawn with its profile: this much lighter
  real*8, parameter :: fwhmmax_min = 0.01d0 ! the maximum width of the peaks of a fit, at least and at most (degrees)
  real*8, parameter :: fwhmmax_max = 10d0

contains

  !> Draw the powder diffraction window: the table of patterns (those
  !> of crystals chosen from the tree, and those read from files),
  !> whose cells have the settings of each pattern (its radiation, its
  !> 2*theta range and how it is drawn), the global options under it,
  !> which set those of all the patterns, and the plot. The
  !> reflections of a pattern are calculated again when its system or
  !> its radiation change. The profile read from a file that is
  !> selected in the table has a section for its background and
  !> another for the fit of its peaks, both done in a blocking job
  !> when the user asks.
  module subroutine draw_powder(w)
    use interfaces_glfw, only: glfwGetTime
    use gui_main, only: g
    use systems, only: sys, sysc, sys_init, ok_system
    use crystalmod, only: xrpd_processing_available
    use utils, only: iw_text, iw_button, iw_tooltip, iw_dragfloat_real8, iw_close_event,&
       iw_setpos_bottomright, iw_table_column, iw_table_headers_row, iw_calcheight,&
       iw_separatortext, iw_checkbox, iw_plot_curves, iw_highlight_selectable, iw_coloredit,&
       iw_inputint, iw_menuitem, iw_calcwidth, iw_intstepper, file_name_base, file_name_root,&
       iw_separatortext_height, iw_plotcurve, iw_close_button, iw_textwidth, pair_gap,&
       iw_capture_text
    use tools_io, only: string
    use tools, only: qcksort
    class(window), intent(inout), target :: w

    logical :: doquit, ldum, ch, ok, clicked, still, dlgopen, hasplot, recurve, stale, hov
    logical :: newmsg, hasbg, hasref, noscale, canproc, nosticks, nowidth
    logical :: hastable, plotdrawn, fromplot, nopat, nofit, cancmp
    logical :: chlam, chpol, chth2, chdraw, chsig, chsca, chprof, chstick, failed
    integer(c_int) :: colfix, colhide
    real(c_float) :: xl1, xl2, xl3, xw1, xw2
    integer :: k, ksel, khov, kclick, n0, nfit
    real(c_float) :: hbelow, htable
    integer :: nmark
    type(powder_reflection) :: rplot, rnew
    type(iw_plotcurve) :: marks(2)
    character(len=:), allocatable :: str
    real*8, allocatable :: yin(:)
    character(len=:,kind=c_char), allocatable, target :: str2
    integer :: i, isys, ncrys, ncryssel, nloading, nstale, idum, iremove, k0, nrefl, iwrite
    real*8 :: mouse(4), xfit(2)
    integer, allocatable :: idx(:), idnew(:)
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

    ! the file that the file dialog gave: a pattern, the reference of
    ! the background of a pattern (if it is still there), or the
    ! peaks that the fit of a pattern starts from
    if (w%okfile_set .and. w%okfile_read) then
       w%errmsg = ""
       w%okmsg = ""
       if (w%itoken == itoken_reference) then
          i = pattern_index(w%pw,w%pw%dlgid)
          if (i > 0) w%pw%pat(i)%bg%reffile = trim(w%okfile)
       elseif (w%itoken == itoken_refit) then
          w%pw%job = pwjob_fit
          w%pw%jobid = w%pw%dlgid
          w%pw%jobfile = trim(w%okfile)
       else
          ! (one pattern from each of the files, which come separated
          ! by null characters; a message for each that cannot be read)
          n0 = w%pw%npat
          str = trim(w%okfile)
          do while (len(str) > 0)
             k = index(str,c_null_char)
             if (k == 0) k = len(str) + 1
             if (k > 1) then
                call pattern_add_file(w%pw,str(1:k-1),errmsg)
                if (len_trim(errmsg) > 0) then
                   if (len_trim(w%errmsg) > 0) w%errmsg = w%errmsg // new_line('a')
                   w%errmsg = w%errmsg // "Could not read a pattern from " // file_name_base(str(1:k-1)) //&
                      ": " // trim(errmsg)
                end if
             end if
             str = str(k+1:)
          end do
          ! (the compare structures window asked for them: those that
          ! have peaks to compare go to its Against table, and it comes
          ! back to the front; a profile stays here, to be fitted)
          if (w%itoken == itoken_pattern_compare) then
             allocate(idnew(w%pw%npat-n0))
             k = 0
             do i = n0+1, w%pw%npat
                if (.not.powder_pattern_haspeaks(w%pw%pat(i))) cycle
                k = k + 1
                idnew(k) = w%pw%pat(i)%id
             end do
             nfit = w%pw%npat - n0 - k
             if (k > 0) call compare_take_patterns(w%uid,idnew(1:k),.true.)
             if (nfit > 0) &
                w%okmsg = "A profile has no peaks to compare until it is fitted: fit it in the Fit section,&
                & then use Compare with Structures"
          end if
       end if
       w%okfile_set = .false.
       w%okfile_read = .false.
       newmsg = (len_trim(w%errmsg) > 0 .or. len_trim(w%okmsg) > 0)
    end if

    ! the message that the blocking job left
    if (w%pw%newmsg) then
       newmsg = .true.
       w%pw%newmsg = .false.
    end if

    ! the compare structures window asked for the pattern of a system
    ! (powder_show_system): once the system is loaded, and after the
    ! first patterns
    if (w%pw%init .and. w%pw%ask%sref%ok(sys_init)) call pattern_show_system(w%pw,recurve)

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
    if (w%pw%job /= pwjob_none) then
       ! (the background or the fit that the user asked for in the
       ! last frame: a blocking job, run_powder, asked for until it
       ! runs)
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

    ! a file dialog of this window is open: for the image of the
    ! plot, for the file of a pattern or for a data file (one at a
    ! time: the first two give their file in w%okfile, the last in
    ! w%oktext; what the data file gets is in dlgsave, and the
    ! pattern it is for, if it is for one, in dlgid)
    dlgopen = dialog_open(w%id)

    ! the compare structures window asked for patterns from files
    ! (powder_ask_patterns): the same dialog as Add from File, with
    ! its own token. Not if another dialog of this window is open:
    ! they share the file and the token
    if (w%pw%askfile) then
       w%pw%askfile = .false.
       if (.not.dlgopen) call pattern_dialog(itoken_pattern_compare)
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
       if (iw_button("Add from File...##powderaddfile",sameline=.true.,disabled=dlgopen)) &
          call pattern_dialog(itoken_pattern)
       call iw_tooltip("Add the patterns read from one or more files, each of them a profile (two&
          & columns, the angle 2θ in degrees and the intensity) or, if the file has the peaks&
          & extension, a list of peaks as the XRPD keyword writes it",ttshown,whendisabled=.true.)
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
       tflags = ior(tflags,ImGuiTableFlags_Hideable)
       str1 = "##powderpatterns" // c_null_char
       sz0%x = 0._c_float
       sz0%y = iw_calcheight(table_nrows,1,.false.)
       iremove = 0
       if (igBeginTable(c_loc(str1),14,tflags,sz0,0._c_float)) then
          ! (a right click on the headers chooses the columns shown,
          ! except the three that a pattern cannot do without)
          colfix = ior(ImGuiTableColumnFlags_WidthFixed,ImGuiTableColumnFlags_NoHide)
          colhide = ior(ImGuiTableColumnFlags_WidthFixed,ImGuiTableColumnFlags_DefaultHide)
          call iw_table_column("(remove button)##powderremovecol",id=0_c_int,&
             flags=ior(colfix,ImGuiTableColumnFlags_NoHeaderLabel))
          call iw_table_column("Show",id=1_c_int,flags=colfix)
          call iw_table_column("Id",id=2_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_column("Pattern",id=3_c_int,&
             flags=ior(ImGuiTableColumnFlags_WidthStretch,ImGuiTableColumnFlags_NoHide))
          call iw_table_column("Refl.",id=4_c_int,flags=colhide)
          call iw_table_column("λ/Å",id=5_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_column("Pol.",id=6_c_int,flags=colhide)
          call iw_table_column("2θ ini",id=7_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_column("2θ end",id=8_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_column("Width",id=9_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_column("Scale",id=10_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_column("Offset",id=11_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_column("Profile",id=12_c_int,flags=colhide)
          call iw_table_column("Sticks",id=13_c_int,flags=colhide)
          call iw_table_headers_row(freezetop=.true.,writemenu=iwrite,ttshown=ttshown,tooltips=&
             "" // c_null_char //&
             "Draw the pattern in the plot, and its color" // c_null_char //&
             "Number of the system in the tree (none if the pattern is from a file)" // c_null_char //&
             "Name of the system, or of the file the pattern was read from. Click a pattern to&
             & select it: its reflections, its background and its fit are&
             & below" // c_null_char //&
             "Number of reflections in the 2θ range (those with the same angle count&
             & once)" // c_null_char //&
             "Wavelength of the radiation (Å): that the pattern was measured with, if it is from&
             & a file (a file that gives none starts from the global one)" // c_null_char //&
             "Polarization of the radiation (calculated patterns only)" // c_null_char //&
             "Initial angle 2θ of the pattern (°)" // c_null_char //&
             "Final angle 2θ of the pattern (°)" // c_null_char //&
             "Gaussian broadening of the peaks of the pattern (°; the SIGMA of the POWDER&
             & keyword). A profile read from a file is drawn as it is, and the peaks of a list&
             & that gives their shapes have those" // c_null_char //&
             "Factor on the intensities of the pattern" // c_null_char //&
             "Added to the intensities of the pattern, after the scale factor" // c_null_char //&
             "Draw the pattern as a curve: a peak at each reflection, or the profile read from&
             & its file" // c_null_char //&
             "Draw a vertical line at each reflection of the pattern, as high as the peak of a&
             & reflection that overlaps no other (a profile read from a file, once its peaks&
             & are fitted)" // c_null_char)
          ! (the table as text, from the menu of its headers: the
          ! boxes are written as yes or no)
          call w%table_write_begin(itable_patterns,iwrite)
          do i = 1, w%pw%npat
             associate(p => w%pw%pat(i))
               sid = string(p%id)
               call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
               ! (the close icon is one line of text high: centered on
               ! the row frames)
               if (igTableSetColumnIndex(0_c_int)) then
                  call igSetCursorPosY(igGetCursorPosY() + g%Style%FramePadding%y)
                  if (iw_close_button("##powderremove" // sid)) iremove = i
                  call iw_tooltip("Remove this pattern",ttshown)
               end if
               if (igTableSetColumnIndex(1_c_int)) then
                  ! (the row is selected by a click anywhere else in it)
                  ch = iw_checkbox("##powdershow" // sid,p%show)
                  call iw_capture_text(merge("yes","no ",p%show))
                  if (ch) w%pw%refit = .true.
                  ldum = iw_coloredit("##powdercolor" // sid,rgb=p%rgb,sameline=.true.)
                  if (ch .or. ldum) recurve = .true.
               end if
               ldum = iw_highlight_selectable("##powderrow" // sid,clicked=clicked,selected=(i == w%pw%isel))
               if (clicked) w%pw%isel = i
               if (igTableSetColumnIndex(2_c_int)) then
                  if (p%kind == pwkind_calc) call iw_text(string(p%sref%id),alignframe=.true.)
               end if
               ! the name, with what went wrong in the calculation of
               ! the pattern, if something did (in this column, which
               ! is always shown)
               stale = pattern_stale(w%pw,p)
               failed = .not.stale .and. (len_trim(p%errmsg) > 0)
               if (igTableSetColumnIndex(3_c_int)) then
                  if (p%cancelled .and. .not.stale) then
                     if (iw_button("Calculate##powderretry" // sid,nocapture=.true.)) p%done = .false.
                     call iw_tooltip("The calculation of this pattern was cancelled. Calculate it now",ttshown)
                     call iw_text(p%name,sameline=.true.)
                  else
                     call iw_text(p%name,alignframe=.true.,danger=failed)
                  end if
                  if (failed) then
                     call iw_tooltip("Error: " // trim(p%errmsg),ttshown)
                  elseif (p%kind /= pwkind_calc) then
                     call iw_tooltip(p%file,ttshown)
                  end if
               end if
               if (igTableSetColumnIndex(4_c_int)) then
                  if (p%kind == pwkind_xy .and. .not.allocated(p%fit%y)) then
                     ! (a profile has no reflections until it is fitted)
                  elseif (stale) then
                     ! (not calculated yet, or for the system or the
                     ! radiation as they were: the plot has the old one)
                     call iw_text("...",alignframe=.true.,disabled=.true.)
                  elseif (.not.(p%cancelled .or. failed)) then
                     call pattern_window(p,k0,nrefl)
                     call iw_text(string(nrefl),alignframe=.true.)
                  end if
               end if
               ! the radiation, the range and how the pattern is drawn
               chlam = .false.
               chpol = .false.
               chth2 = .false.
               chdraw = .false.
               if (igTableSetColumnIndex(5_c_int)) &
                  chlam = iw_dragfloat_real8("##powdertlambda" // sid,x1=p%lambda0,speed=0.001d0,&
                  min=lambda_min,max=lambda_max,decimal=4,flags=ImGuiSliderFlags_AlwaysClamp,nchar=6)
               if (igTableSetColumnIndex(6_c_int)) then
                  ! (the intensities of a pattern from a file are those measured)
                  if (p%kind == pwkind_calc) &
                     chpol = iw_dragfloat_real8("##powdertfpol" // sid,x1=p%fpol0,speed=0.01d0,min=0d0,&
                     max=1d0,decimal=2,flags=ImGuiSliderFlags_AlwaysClamp,nchar=4)
               end if
               if (igTableSetColumnIndex(7_c_int)) &
                  chth2 = iw_dragfloat_real8("##powdertth2ini" // sid,x1=p%th20(1),speed=0.1d0,min=0.01d0,&
                  max=180d0,decimal=2,flags=ImGuiSliderFlags_AlwaysClamp,nchar=6)
               if (igTableSetColumnIndex(8_c_int)) then
                  ldum = iw_dragfloat_real8("##powdertth2end" // sid,x1=p%th20(2),speed=0.1d0,min=0.01d0,&
                     max=180d0,decimal=2,flags=ImGuiSliderFlags_AlwaysClamp,nchar=6)
                  chth2 = chth2 .or. ldum
               end if
               if (igTableSetColumnIndex(9_c_int)) then
                  ! (a profile and the peaks that have their own shapes do not use the width)
                  nowidth = (p%kind == pwkind_xy) .or. pattern_shaped(p)
                  call igBeginDisabled(logical(nowidth,c_bool))
                  chdraw = iw_dragfloat_real8("##powdertsigma" // sid,x1=p%sigma,speed=0.001d0,min=0.001d0,&
                     max=5d0,decimal=3,flags=ImGuiSliderFlags_AlwaysClamp,nchar=5)
                  call igEndDisabled()
               end if
               if (igTableSetColumnIndex(10_c_int)) then
                  ldum = iw_dragfloat_real8("##powdertscale" // sid,x1=p%scale,speed=0.01d0,min=0d0,&
                     max=1000d0,decimal=3,flags=ImGuiSliderFlags_AlwaysClamp,nchar=7)
                  chdraw = chdraw .or. ldum
               end if
               if (igTableSetColumnIndex(11_c_int)) then
                  ldum = iw_dragfloat_real8("##powdertoffset" // sid,x1=p%offset,speed=1d0,min=-1d5,&
                     max=1d5,decimal=1,flags=ImGuiSliderFlags_AlwaysClamp,nchar=7)
                  chdraw = chdraw .or. ldum
               end if
               if (igTableSetColumnIndex(12_c_int)) then
                  ldum = iw_checkbox("##powdertprofile" // sid,p%profile)
                  call iw_capture_text(merge("yes","no ",p%profile))
                  chdraw = chdraw .or. ldum
               end if
               if (igTableSetColumnIndex(13_c_int)) then
                  nosticks = (p%kind == pwkind_xy .and. .not.allocated(p%fit%y))
                  call igBeginDisabled(logical(nosticks,c_bool))
                  ldum = iw_checkbox("##powdertsticks" // sid,p%sticks)
                  call igEndDisabled()
                  call iw_capture_text(merge("yes","no ",p%sticks))
                  chdraw = chdraw .or. ldum
               end if
               call pattern_settings_set(w%pw,i,chlam,chpol,chth2,chdraw,recurve)
             end associate
          end do
          call w%table_write_end(itable_patterns,"Powder diffraction patterns")
          call igEndTable()
       end if
       if (iremove > 0) call pattern_remove(w%pw,iremove)

       ! which patterns are shown (only a change redraws the curves)
       ch = .false.
       nopat = (w%pw%npat == 0)
       associate(show => w%pw%pat(1:w%pw%npat)%show)
         call iw_text("Show",alignframe=.true.)
         if (iw_button("All##powdershowall",sameline=.true.,disabled=nopat)) then
            ch = .not.all(show)
            show = .true.
         end if
         call iw_tooltip("Show all the patterns in the plot",ttshown,whendisabled=.true.)
         if (iw_button("None##powdershownone",sameline=.true.,disabled=nopat)) then
            ch = any(show)
            show = .false.
         end if
         call iw_tooltip("Hide all the patterns in the plot",ttshown,whendisabled=.true.)
         if (iw_button("Toggle##powdershowtoggle",sameline=.true.,disabled=nopat)) then
            show = .not.show
            ch = .true.
         end if
         call iw_tooltip("Show the hidden patterns and hide the shown ones",ttshown,whendisabled=.true.)
       end associate
       if (ch) then
          recurve = .true.
          w%pw%refit = .true.
       end if

       ! global options: a change applies to all the patterns in
       ! the table (the wavelength, to the calculated ones only), and
       ! a new pattern starts from them
       call iw_text("Global options",highlight=.true.)
       ! (two rows of three label and widget pairs, the pairs of a
       ! column at the same place: the radiation and the range of
       ! angles, then how the patterns are drawn)
       xl1 = igGetCursorPosX()
       xw1 = xl1 + max(iw_textwidth("Wavelength (Å)"),iw_textwidth("Peak width (°)")) + g%Style%ItemSpacing%x
       call iw_text("Wavelength (Å)",alignframe=.true.)
       call igSameLine(xw1,-1._c_float)
       chlam = iw_dragfloat_real8("##powderlambda",x1=w%pw%lambda,speed=0.001d0,min=lambda_min,&
          max=lambda_max,decimal=4,flags=ImGuiSliderFlags_AlwaysClamp,nchar=global_nchar)
       call iw_tooltip("Wavelength of the radiation of all the calculated patterns (1.5406 Å is&
          & Cu Kα). A pattern read from a file keeps the wavelength it was measured with, which&
          & can be changed in the table",ttshown)
       call igSameLine(0._c_float,iw_calcwidth(pair_gap,0))
       xl2 = igGetCursorPosX()
       xw2 = xl2 + max(iw_textwidth("Polarization"),iw_textwidth("Scale")) + g%Style%ItemSpacing%x
       call iw_text("Polarization",alignframe=.true.)
       call igSameLine(xw2,-1._c_float)
       chpol = iw_dragfloat_real8("##powderfpol",x1=w%pw%fpol,speed=0.01d0,min=0d0,max=1d0,&
          decimal=2,flags=ImGuiSliderFlags_AlwaysClamp,nchar=global_nchar)
       call iw_tooltip("Polarization of the radiation of all the calculated patterns: 0 for&
          & unpolarized radiation, 0.95 for synchrotron radiation",ttshown)
       call igSameLine(0._c_float,iw_calcwidth(pair_gap,0))
       xl3 = igGetCursorPosX()
       call iw_text("2θ range (°)",alignframe=.true.)
       chth2 = iw_dragfloat_real8("##powderth2",x2=w%pw%th2,speed=0.1d0,min=0.01d0,max=180d0,&
          decimal=2,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.,nchar=global_nchar)
       call iw_tooltip("Initial and final angles of all the patterns",ttshown)

       call iw_text("Peak width (°)",alignframe=.true.)
       call igSameLine(xw1,-1._c_float)
       chsig = iw_dragfloat_real8("##powdersigma",x1=w%pw%sigma,speed=0.001d0,min=0.001d0,max=5d0,&
          decimal=3,flags=ImGuiSliderFlags_AlwaysClamp,nchar=global_nchar)
       call iw_tooltip("Gaussian broadening of the diffraction peaks of all the patterns (the SIGMA&
          & of the POWDER keyword). A profile read from a file is drawn as it is, and the peaks&
          & of a list that gives their shapes have those",ttshown)
       call igSameLine(xl2,-1._c_float)
       call iw_text("Scale",alignframe=.true.)
       call igSameLine(xw2,-1._c_float)
       chsca = iw_dragfloat_real8("##powderscale",x1=w%pw%scale,speed=0.01d0,min=0d0,max=1000d0,&
          decimal=3,flags=ImGuiSliderFlags_AlwaysClamp,nchar=global_nchar)
       call iw_tooltip("The intensities of all the patterns are multiplied by this factor. With a&
          & factor of one, the highest point of a pattern in its 2θ range is 100",ttshown)
       call igSameLine(xl3,-1._c_float)
       chprof = iw_checkbox("Profile##powderprofile",w%pw%profile,labelleft=.true.)
       call iw_tooltip("Draw all the patterns as curves: a peak at each reflection, or the&
          & profile read from the file",ttshown)
       chstick = iw_checkbox("Sticks##powdersticks",w%pw%sticks,labelleft=.true.,gap=.true.)
       call iw_tooltip("Draw a vertical line at each reflection of all the patterns, as high as&
          & the peak of a reflection that overlaps no other (a profile read from a file has&
          & them once its peaks are fitted)",ttshown)
       chdraw = chsig .or. chsca .or. chprof .or. chstick
       if (chlam .or. chpol .or. chth2 .or. chdraw) then
          call settings_fix(w%pw%lambda,w%pw%fpol,w%pw%th2,w%pw%sigma,w%pw%scale)
          do i = 1, w%pw%npat
             associate(p => w%pw%pat(i))
               ! (a pattern from a file keeps the wavelength it was measured with)
               if (chlam .and. p%kind == pwkind_calc) p%lambda0 = w%pw%lambda
               if (chpol) p%fpol0 = w%pw%fpol
               if (chth2) p%th20 = w%pw%th2
               if (chsig) p%sigma = w%pw%sigma
               if (chsca) p%scale = w%pw%scale
               if (chprof) p%profile = w%pw%profile
               if (chstick) p%sticks = w%pw%sticks
             end associate
             call pattern_settings_set(w%pw,i,chlam,chpol,chth2,chdraw,recurve)
          end do
       end if
    end if

    ! the background of the pattern selected in the table, if it is a
    ! profile read from a file
    ok = (w%pw%isel > 0)
    if (ok) ok = (w%pw%pat(w%pw%isel)%kind == pwkind_xy)
    canproc = xrpd_processing_available()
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
         if (iw_button("Calculate##powderbgcalc",sameline=.true.,disabled=.not.canproc)) then
            w%errmsg = ""
            w%okmsg = ""
            w%pw%job = pwjob_bg
            w%pw%jobid = p%id
         end if
         if (canproc) then
            call iw_tooltip("Calculate the background of this profile with these settings (the&
               & BACKGROUND of the XRPD keyword). The fit of the profile, if it has one, is&
               & removed: it was made without this background",ttshown)
         else
            call iw_tooltip("The background needs critic2 built with NLOPT",ttshown,whendisabled=.true.)
         end if
         if (iw_button("Clear##powderbgclear",sameline=.true.,disabled=.not.hasbg)) then
            deallocate(p%bg%y)
            call fit_clear(p)
            hasbg = .false.
            recurve = .true.
         end if
         call iw_tooltip("Remove the background of this profile, and its fit, which was made&
            & with it",ttshown,whendisabled=.true.)
         if (iw_button("Save...##powderbgsave",sameline=.true.,disabled=(dlgopen .or. .not.hasbg))) &
            call save_dialog(pwsave_bg,p%id,file_name_root(p%name) // "_background","xy",&
            "Save Background",xy_save_filter)
         call iw_tooltip("Write this profile, in its 2θ range, to a text file with four columns:&
            & the angle, the intensity as it was read (the original), the background and the&
            & intensity minus the background",ttshown,whendisabled=.true.)

         ! what is drawn of the pattern: the profile as it was read
         ! (the same setting as the Profile column of the table), its
         ! background and what is left without it
         chdraw = iw_checkbox("Original##powderbgorig",p%profile,labelleft=.true.)
         call iw_tooltip("Draw the profile as it was read from the file (the same setting as the&
            & Profile column of the table, which is hidden at first)",ttshown)
         call igBeginDisabled(logical(.not.hasbg,c_bool))
         ch = iw_checkbox("Background##powderbgdraw",p%bg%drawbg,labelleft=.true.,gap=.true.)
         call iw_tooltip("Draw the background, in a darker color",ttshown,whendisabled=.true.)
         ldum = iw_checkbox("Subtracted##powderbgsub",p%bg%drawsub,labelleft=.true.,gap=.true.)
         call iw_tooltip("Draw the profile minus its background. The highest point in the 2θ&
            & range of what is drawn of the pattern is at 100",ttshown,whendisabled=.true.)
         call igEndDisabled()
         if (chdraw .or. ch .or. ldum) recurve = .true.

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
                  call iw_text("Current noise: square root",alignframe=.true.,disabled=.true.,gap=.true.)
               else
                  call iw_text("Current noise: " // string(p%bg%sigma,'e',decimal=3),alignframe=.true.,disabled=.true.,&
                     gap=.true.)
               end if
               call iw_tooltip("The standard deviation of the points that the background was&
                  & calculated with",ttshown)
            end if

            ! the reference
            hasref = (len(p%bg%reffile) > 0)
            call iw_text("Reference background",alignframe=.true.)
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
            ldum = iw_checkbox("Reference fit scale##powderbgfitscale",p%bg%fitscale,labelleft=.true.)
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

    ! the fit of the pattern selected in the table, if it is a
    ! profile read from a file
    if (ok) then
       call iw_separatortext("Fit",w%pw%secfit,hasmore=.true.)
    end if
    if (ok .and. w%pw%secfit%open) then
       associate(p => w%pw%pat(w%pw%isel))
         if (iw_button("Fit##powderfitrun",disabled=.not.canproc)) then
            w%errmsg = ""
            w%okmsg = ""
            w%pw%job = pwjob_fit
            w%pw%jobid = p%id
            w%pw%jobfile = ""
         end if
         if (canproc) then
            call iw_tooltip("Fit the peaks of this profile, less its background if it has one: a&
               & peak is put at each maximum above the threshold, and the positions, widths, shapes&
               & and areas of all of them are fitted to the profile (the FIT of the XRPD&
               & keyword)",ttshown)
         else
            call iw_tooltip("The fit needs critic2 built with NLOPT",ttshown,whendisabled=.true.)
         end if
         if (iw_button("Refit from File...##powderfitrefit",sameline=.true.,disabled=(dlgopen .or. .not.canproc))) then
            w%pw%dlgid = p%id
            idum = stack_create_window(wintype_dialog,.true.,wpurp_dialog_openonefilemodal,idparent=w%id,&
               itoken=itoken_refit,dialog_filter=peaks_filter)
         end if
         if (canproc) then
            call iw_tooltip("Fit this profile, less its background if it has one, starting from the&
               & peaks of a list read from a file (the REFIT of the XRPD keyword): for instance, a&
               & list written by an earlier fit and edited by hand",ttshown,whendisabled=.true.)
         else
            call iw_tooltip("The fit needs critic2 built with NLOPT",ttshown,whendisabled=.true.)
         end if
         if (iw_button("Clear##powderfitclear",sameline=.true.,disabled=.not.allocated(p%fit%y))) then
            call fit_clear(p)
            recurve = .true.
         end if
         call iw_tooltip("Remove the fit of this profile",ttshown,whendisabled=.true.)
         nofit = dlgopen .or. .not.allocated(p%fit%y)
         if (iw_button("Save Profile...##powderfitsave",sameline=.true.,disabled=nofit)) &
            call save_dialog(pwsave_fit,p%id,file_name_root(p%name) // "_fit","xy",&
            "Save Fitted Profile",xy_save_filter)
         call iw_tooltip("Write the fitted profile, in the 2θ range of the pattern, to a text file&
            & with two columns: the angle and the intensity",ttshown,whendisabled=.true.)
         if (iw_button("Save Peaks...##powderfitpeaks",sameline=.true.,disabled=nofit)) &
            call save_dialog(pwsave_peaks,p%id,file_name_root(p%name),"peaks",&
            "Save Fitted Peaks",peaks_save_filter)
         call iw_tooltip("Write the fitted peaks in the 2θ range of the pattern, those of the&
            & Reflections table, to a file in the format of the XRPD keyword: it can be read&
            & again with Add from File and with Refit from File",ttshown,whendisabled=.true.)

         ! what is drawn, and the result
         call igBeginDisabled(logical(.not.allocated(p%fit%y),c_bool))
         ch = iw_checkbox("Fitted profile##powderfitdraw",p%fit%draw,labelleft=.true.)
         call iw_tooltip("Draw the profile that the fitted peaks make. Their sticks are drawn&
            & with Sticks, in the table of patterns, and they are listed in&
            & Reflections",ttshown,whendisabled=.true.)
         call igEndDisabled()
         if (ch) recurve = .true.
         if (allocated(p%fit%y)) then
            call iw_text("Peaks: " // string(p%pk0%npeak) // ", RMS: " // string(p%fit%rms,'e',decimal=3),&
               alignframe=.true.,disabled=.true.,gap=.true.)
            if (p%fit%nbroad > 0) then
               call iw_tooltip("Number of fitted peaks and root mean square of the difference between&
                  & the profile and the fit. Peaks with the maximum width: " // string(p%fit%nbroad) //&
                  " (" // string(100d0 * p%fit%fbroad,'f',decimal=1) // "% of the area)",ttshown)
            else
               call iw_tooltip("Number of fitted peaks and root mean square of the difference between&
                  & the profile and the fit",ttshown)
            end if
         end if

         if (w%pw%secfit%more) then
            ! the detection of the peaks
            ch = iw_checkbox("Automatic threshold##powderfitauto",p%fit%autothr,labelleft=.true.)
            call iw_tooltip("A maximum of the profile is a peak if it is above the median of the&
               & intensities; if this is off, above the threshold given",ttshown)
            if (ch .and. .not.p%fit%autothr .and. p%fit%thr == 0d0) then
               ! (the threshold starts at the automatic one: with none,
               ! every maximum of the noise is a peak)
               yin = fit_input(p)
               call qcksort(yin)
               p%fit%thr = yin((size(yin,1) + 1) / 2)
            end if
            call iw_text("Threshold",alignframe=.true.,gap=.true.,disabled=p%fit%autothr)
            speed = 1d-3 * max(maxval(abs(p%y0)),1d-6)
            call igBeginDisabled(logical(p%fit%autothr,c_bool))
            ldum = iw_dragfloat_real8("##powderfitthr",x1=p%fit%thr,speed=speed,sig=4,sameline=.true.)
            call igEndDisabled()
            if (.not.(abs(p%fit%thr) <= huge(1d0))) p%fit%thr = 0d0
            call iw_tooltip("A maximum of the profile is a peak if its intensity, in the units of&
               & the file and less the background, is above this. A fit is slower and less stable&
               & with many small peaks",ttshown,whendisabled=.true.)
            call iw_text("Adjacent points",alignframe=.true.)
            ldum = iw_intstepper("##powderfitnadj",p%fit%nadj,minval=1_c_int,maxval=2_c_int,sameline=.true.,&
               tooltip="A maximum is a point that is higher than this many points on either side of it:&
               & one or two")
            p%fit%nadj = max(min(p%fit%nadj,2_c_int),1_c_int)
            call iw_text("Maximum width (°)",alignframe=.true.,gap=.true.)
            ldum = iw_dragfloat_real8("##powderfitfwhmmax",x1=p%fit%fwhmmax,speed=0.01d0,min=fwhmmax_min,&
               max=fwhmmax_max,decimal=2,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
            if (.not.(p%fit%fwhmmax >= fwhmmax_min)) p%fit%fwhmmax = fwhmmax_min
            call iw_tooltip("The largest full width at half maximum that a peak can have (FWHMMAX),&
               & in degrees at the wavelength of Cu Kα1. The fit puts peaks with this width where&
               & the profile has broad features that are not peaks",ttshown)
            ldum = iw_checkbox("Drop broad peaks##powderfitdropbroad",p%fit%dropbroad,labelleft=.true.)
            call iw_tooltip("Leave the peaks that have the maximum width out of the list of peaks:&
               & they are in the fitted profile, but they are not reflections (DROPBROAD)",ttshown)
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
         ok = p%done .and. .not.p%cancelled .and. (len_trim(p%errmsg) == 0) .and.&
            (p%kind /= pwkind_xy .or. allocated(p%fit%y))
         if (ok) call pattern_window(p,k0,nrefl)
       end associate
    end if
    hastable = w%pw%secrefl%open .and. ok .and. (nrefl > 0)

    ! the chosen reflection is one of that pattern, for as long as
    ! the pattern has it
    ksel = 0
    if (ok) ksel = reflection_index(w%pw%pat(w%pw%isel),w%pw%rsel)
    if (ksel == 0) w%pw%rsel = powder_reflection()

    ! the plot: it takes the height that the reflections, under it,
    ! and the messages leave
    call iw_separatortext("Plot",w%pw%secplot,hasmore=.true.)
    if (w%pw%secplot%open .and. w%pw%secplot%more) then
       call iw_text("Points",alignframe=.true.)
       ch = iw_inputint("##powdernpts",w%pw%npts,width=8,sameline=.true.)
       call iw_tooltip("Number of points of each pattern in its 2θ range",ttshown)
       w%pw%npts = max(min(w%pw%npts,1000001_c_int),101_c_int)
       if (ch) recurve = .true.
       if (iw_checkbox("Peaks outside the range##powdersoft",w%pw%soft,labelleft=.true.,gap=.true.)) &
          recurve = .true.
       call iw_tooltip("The patterns have the tails of the peaks that are right outside their&
          & 2θ ranges (SOFT in the POWDER keyword; HARD if this is off)",ttshown)
    end if
    hmsg = msg_height(w%errmsg) + msg_height(w%okmsg)
    htable = iw_calcheight(refl_nrows,1,.false.)
    if (recurve .and. allocated(w%pw%pc)) deallocate(w%pw%pc)
    if (.not.allocated(w%pw%pc)) call make_curves(w%pw)
    hasplot = (size(w%pw%pc,1) > 0)
    plotdrawn = w%pw%secplot%open .and. hasplot
    hov = .false.
    rplot = powder_reflection()
    if (w%pw%secplot%open) then
       if (hasplot) then
          hbelow = hmsg + iw_separatortext_height()
          if (hastable) then
             hbelow = hbelow + htable + g%Style%ItemSpacing%y
          elseif (w%pw%secrefl%open) then
             hbelow = hbelow + igGetTextLineHeightWithSpacing()
          end if
          call igGetContentRegionAvail(sz0)
          hmin = iw_calcheight(plot_minlines,0,.false.)
          sz0%y = max(sz0%y - hbelow,hmin)
          w%heightslack = w%heightslack + sz0%y - hmin
          ! (its size and its axes, for the image)
          w%smap%szmap = (/sz0%x,sz0%y/)
          call reflection_marks(w%pw,marks,nmark)
          ! (fitting the axes shows the 2θ ranges of the patterns drawn)
          xfit = (/180d0,0d0/)
          do i = 1, w%pw%npat
             if (.not.pattern_drawn(w%pw%pat(i))) cycle
             xfit(1) = min(xfit(1),w%pw%pat(i)%th20(1))
             xfit(2) = max(xfit(2),w%pw%pat(i)%th20(2))
          end do
          if (xfit(1) >= xfit(2)) xfit = w%pw%th2
          call iw_plot_curves("##powderplot",w%pw%pc,"2θ (°)","Intensity",-1._c_float,sz0%y,w%pw%refit,&
             legendloc=ImPlotLocation_NorthEast,lims=w%pw%plotlims,legendout=.true.,hovered=hov,mouse=mouse,&
             xfit=xfit,marks=marks(1:nmark))
          if (hov) call reflection_at(w%pw,mouse,rplot)
       elseif (w%pw%npat == 0) then
          call iw_text("Add a crystal with Add from Systems to plot its powder diffraction pattern, or&
             & a pattern read from a file with Add from File",disabled=.true.,wrap=.true.)
       else
          call iw_text("There is nothing to plot: no pattern is shown with its profile or its sticks,&
             & or none has anything in its 2θ range",disabled=.true.,wrap=.true.)
       end if
    end if

    ! a click on a reflection of the plot chooses it: not the end of
    ! a drag, which moves the plot, or the second click of a double
    ! click, which shows all of the plot (the first click has chosen
    ! the reflection by then)
    rnew = powder_reflection()
    if (hov .and. igIsMouseClicked(ImGuiMouseButton_Left,.false._c_bool)) then
       w%pw%rpress = rplot
       if (igIsMouseDoubleClicked(ImGuiMouseButton_Left)) w%pw%rpress = powder_reflection()
    end if
    if (w%pw%rpress%id /= 0) then
       if (igIsMouseDragging(ImGuiMouseButton_Left,-1._c_float)) then
          w%pw%rpress = powder_reflection()
       elseif (igIsMouseReleased(ImGuiMouseButton_Left)) then
          if (rplot%id == w%pw%rpress%id .and. rplot%k == w%pw%rpress%k) rnew = rplot
          w%pw%rpress = powder_reflection()
       end if
    end if
    fromplot = (rnew%id /= 0)

    ! the reflection under the mouse has a tooltip, and is marked in
    ! the plot in the next frame and in the table, unless the plot
    ! is being dragged
    if (igIsMouseDown(ImGuiMouseButton_Left)) rplot = powder_reflection()
    call reflection_tooltip(w%pw,rplot)
    w%pw%rhov = rplot

    ! the reflections: the table has the chosen one marked, and the
    ! one under the mouse in the plot
    if (ok) then
       call iw_separatortext("Reflections (" // string(nrefl) // ")",w%pw%secrefl)
    else
       call iw_separatortext("Reflections",w%pw%secrefl)
    end if
    if (w%pw%secrefl%open) then
       if (w%pw%isel == 0) then
          call iw_text("Click a pattern in the table to list its reflections",disabled=.true.)
       elseif (w%pw%pat(w%pw%isel)%kind == pwkind_xy .and. .not.allocated(w%pw%pat(w%pw%isel)%fit%y)) then
          call iw_text("This pattern is a profile read from a file: fit it to have its peaks",disabled=.true.)
       elseif (.not.ok) then
          call iw_text("The reflections of this pattern have not been calculated",disabled=.true.)
       elseif (nrefl == 0) then
          call iw_text("This pattern has no reflections in the 2θ range",disabled=.true.)
       else
          associate(p => w%pw%pat(w%pw%isel))
            ! (without the plot, the table takes the height that is left)
            if (.not.plotdrawn) then
               call igGetContentRegionAvail(sz0)
               sz0%y = max(sz0%y - hmsg,htable)
               w%heightslack = w%heightslack + sz0%y - htable
               htable = sz0%y
            end if
            call reflections_table(w,p,k0,nrefl,htable,ksel,reflection_index(p,rplot),(w%pw%rscroll > 0),&
               khov,kclick,ttshown)
            ! (the table too, if the window is too short for it)
            if (w%pw%rscroll > 0) call igSetScrollHereY(1._c_float)
            if (khov > 0) w%pw%rhov = powder_reflection(p%id,khov,p%th2p(khov))
            if (kclick > 0) rnew = powder_reflection(p%id,kclick,p%th2p(kclick))
          end associate
       end if
    end if
    w%pw%rscroll = max(w%pw%rscroll - 1,0)

    ! the reflection that was clicked is the chosen one, and its
    ! pattern the one selected in the table (a click on one from the
    ! plot brings its row into view); a click on the chosen one
    ! leaves none
    if (rnew%id /= 0) then
       if (rnew%id == w%pw%rsel%id .and. rnew%k == w%pw%rsel%k) then
          w%pw%rsel = powder_reflection()
       else
          i = pattern_index(w%pw,rnew%id)
          if (i > 0) then
             w%pw%isel = i
             w%pw%rsel = rnew
             if (fromplot) then
                w%pw%rscroll = 2
                w%pw%secrefl%open = .true.
             end if
          end if
       end if
    end if

    ! the image of the plot and the data file that the file dialogs
    ! asked for
    if (w%okfile_set .and. .not.w%okfile_read) then
       call export_plot(w)
       w%okfile_set = .false.
       newmsg = .true.
    end if
    if (w%oktext_set) then
       call export_data(w)
       w%oktext_set = .false.
       newmsg = .true.
    end if

    ! the message from reading a pattern or writing a file (in view
    ! when it is new: the window may be too short for it)
    if (len_trim(w%errmsg) > 0) call iw_text(w%errmsg,danger=.true.,wrap=.true.)
    if (len_trim(w%okmsg) > 0) call iw_text(w%okmsg,wrap=.true.)
    if (newmsg) call igSetScrollHereY(1._c_float)

    ! the bottom row
    call iw_setpos_bottomright(len("Compare with Structures...") + len("Save Data...") + len("Save Plot...") +&
       len("Close"),4)
    ! (the pattern selected in the table, to the compare structures window)
    cancmp = (w%pw%isel > 0)
    if (cancmp) cancmp = powder_pattern_haspeaks(w%pw%pat(w%pw%isel))
    if (iw_button("Compare with Structures...##powdercompare",disabled=.not.cancmp)) &
       call compare_take_patterns(w%uid,(/w%pw%pat(w%pw%isel)%id/),.false.)
    if (cancmp) then
       call iw_tooltip("Compare the pattern selected in the table with crystals of the tree, to find the&
          & one it belongs to: it is chosen in the Against table of the Compare Structures window, which&
          & compares its peaks with those of the crystals",ttshown)
    else
       call iw_tooltip("Compare a pattern read from a file with crystals of the tree, in the Compare&
          & Structures window. Select in the table a list of peaks, or a profile that has been&
          & fitted (Fit section)",ttshown,whendisabled=.true.)
    end if
    if (iw_button("Save Data...##powderdata",sameline=.true.,disabled=(dlgopen .or. .not.hasplot))) &
       call save_dialog(pwsave_plot,0,"powder_patterns","dat","Save Pattern Data",data_save_filter)
    call iw_tooltip("Write the patterns shown in the plot to a text file, as they are drawn (with&
       & their scale factors, their offsets and the stacking): one block of two columns, the&
       & angle and the intensity, for each curve of the plot",ttshown,whendisabled=.true.)
    ! (the image is the plot as it is in the window: its size and its axes)
    if (iw_button("Save Plot...##powderpng",sameline=.true.,disabled=(dlgopen .or. .not.plotdrawn))) then
       w%errmsg = ""
       w%okmsg = ""
       w%okfile = okfile_default(0,"powder_pattern","png")
       idum = stack_create_window(wintype_dialog,.true.,wpurp_dialog_savemapfile,idparent=w%id,orraise=-1)
    end if
    call iw_tooltip("Save the plot, as it is in the window, to a PNG image file",ttshown,whendisabled=.true.)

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

    !> Open the file dialog for the files of patterns to add to the
    !> window. itoken: itoken_pattern, or itoken_pattern_compare if
    !> the patterns are for the compare structures window too.
    subroutine pattern_dialog(itoken)
      integer, intent(in) :: itoken

      w%errmsg = ""
      w%okmsg = ""
      idum = stack_create_window(wintype_dialog,.true.,wpurp_dialog_openonefilemodal,idparent=w%id,&
         itoken=itoken,dialog_filter=pattern_filter)
      if (idum > 0) win(idum)%dialog_multi = .true.

    end subroutine pattern_dialog

    !> Open the file dialog for a data file of the window: what
    !> (pwsave_*) says what is written to it, and id is the pattern
    !> it is for (0: none). The dialog has this title and filter, and
    !> starts at a file with this root and extension.
    subroutine save_dialog(what,id,root,ext,title,filter)
      integer, intent(in) :: what, id
      character(len=*), intent(in) :: root, ext, title, filter

      w%errmsg = ""
      w%okmsg = ""
      w%pw%dlgsave = what
      w%pw%dlgid = id
      w%oktext = okfile_default(0,root,ext)
      idum = stack_create_window(wintype_dialog,.true.,wpurp_dialog_savetextfile,idparent=w%id,orraise=-1,&
         dialog_title=title,dialog_filter=filter)

    end subroutine save_dialog

  end subroutine draw_powder

  !> Draw the overlay of the blocking job of the powder diffraction
  !> window: the background or the fit of a profile, or the
  !> reflections of the patterns that are slow to calculate.
  module subroutine block_powder(w)
    use utils, only: iw_wait_overlay
    use tools_io, only: string
    class(window), intent(inout), target :: w

    integer :: i, n

    if (w%pw%job == pwjob_bg) then
       call iw_wait_overlay("Calculating the background...","",.true.)
       return
    elseif (w%pw%job == pwjob_fit) then
       call iw_wait_overlay("Fitting the profile...","",.true.)
       return
    end if

    n = 0
    do i = 1, w%pw%npat
       if (.not.pattern_ok(w%pw%pat(i))) cycle
       if (pattern_stale(w%pw,w%pw%pat(i))) n = n + 1
    end do
    call iw_wait_overlay("Calculating the powder patterns...","Patterns: " // string(n),.true.)

  end subroutine block_powder

  !> Run the blocking job of the powder diffraction window: the
  !> background or the fit that the user asked for (pw%job) or, if
  !> none, the reflections of the patterns that are out of date. If
  !> the former are cancelled, the pattern keeps what it had. If the
  !> latter is, the patterns that were left are marked as such, and
  !> are calculated when their system or the radiation change, or
  !> when the user asks.
  module subroutine run_powder(w)
    use gui_main, only: begin_cancellable, end_cancellable
    use global, only: progress_start
    class(window), intent(inout), target :: w

    logical :: ldum
    integer :: i, n
    character(len=:), allocatable :: errmsg, what

    if (w%pw%job /= pwjob_none) then
       call begin_cancellable()
       if (w%pw%job == pwjob_bg) then
          what = "calculate the background"
          call background_calc(w%pw,w%pw%jobid,errmsg)
       else
          what = "fit the profile"
          call fit_calc(w%pw,w%pw%jobid,w%pw%jobfile,errmsg)
       end if
       w%pw%job = pwjob_none
       if (end_cancellable()) errmsg = ""
       if (len_trim(errmsg) > 0) then
          w%errmsg = "Could not " // what // ": " // trim(errmsg)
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

  !> Whether pattern p of the powder diffraction window has a list of
  !> peaks, for another window to use (powder_pattern_peaks): one read
  !> from a file, or the peaks fitted to its profile.
  module function powder_pattern_haspeaks(p) result(haspeaks)
    type(powder_pattern), intent(in) :: p
    logical :: haspeaks

    haspeaks = (p%kind == pwkind_peaks) .or. (p%kind == pwkind_xy .and. allocated(p%fit%y))
    if (haspeaks) haspeaks = (p%pk0%npeak > 0)

  end function powder_pattern_haspeaks

  !> The list of peaks (pk) of pattern p of the powder diffraction
  !> window, for a file or for another window: all its peaks, at the
  !> wavelength of the pattern in the window, which the list carries.
  module subroutine powder_pattern_peaks(p,pk)
    type(powder_pattern), intent(in) :: p
    type(xrpd_peaklist), intent(out) :: pk

    pk = p%pk0
    pk%havelambda = .true.
    pk%lambda = p%lambda0

  end subroutine powder_pattern_peaks

  !> The profile of pattern p of the powder diffraction window, for
  !> another window: its angles (x, degrees, at the wavelength of the
  !> pattern) and its intensities less its background, if it has one
  !> (y). No points if the pattern is not a profile read from a file.
  module subroutine powder_pattern_profile(p,x,y)
    type(powder_pattern), intent(in) :: p
    real*8, allocatable, intent(out) :: x(:), y(:)

    if (p%kind == pwkind_xy) then
       x = p%x0
       y = fit_input(p)
    else
       allocate(x(0),y(0))
    end if

  end subroutine powder_pattern_profile

  !> Ask for the files of diffraction patterns for the compare
  !> structures window: the powder diffraction window is opened if it
  !> is not, and it opens its dialog to add patterns from files
  !> (draw_powder), unless it has a file dialog open
  !> (powder_dialog_open). The patterns read that have peaks to
  !> compare are then chosen in the Against table of the compare
  !> structures window (compare_take_patterns), and the others stay
  !> in this window to be fitted.
  module subroutine powder_ask_patterns()
    integer :: ipw

    ipw = window_raise()
    win(ipw)%pw%askfile = .true.

  end subroutine powder_ask_patterns

  !> Show the diffraction pattern of the system sref, for the compare
  !> structures window, which compared it with a reference: the
  !> system ref, or pattern idpat of the powder diffraction window
  !> with unique id uidpw (not that pattern if the window is another
  !> one by now). lambda, fpol, th2: the wavelength (angstrom), the
  !> polarization and the 2*theta range (degrees) of the comparison.
  !> The powder diffraction window is opened if it is not, and it
  !> adds the pattern once the system is loaded (draw_powder,
  !> pattern_show_system).
  module subroutine powder_show_system(sref,ref,uidpw,idpat,lambda,fpol,th2)
    type(sys_ref), intent(in) :: sref, ref
    integer*8, intent(in) :: uidpw
    integer, intent(in) :: idpat
    real*8, intent(in) :: lambda, fpol, th2(2)

    integer :: ipw

    ipw = window_raise()
    associate(ask => win(ipw)%pw%ask)
      ask%sref = sref
      ask%ref = ref
      ask%idpat = 0
      if (win(ipw)%uid == uidpw) ask%idpat = idpat
      ask%lambda = lambda
      ask%fpol = fpol
      ask%th2 = th2
    end associate

  end subroutine powder_show_system

  !> Whether the powder diffraction window is open and has a file
  !> dialog open: it cannot open another then (powder_ask_patterns).
  module function powder_dialog_open() result(isopen)
    logical :: isopen

    integer :: i

    isopen = .false.
    do i = 1, nwin
       if (win(i)%isopen .and. win(i)%type == wintype_powder) isopen = dialog_open(win(i)%id)
    end do

  end function powder_dialog_open

  !xx! private procedures

  !> Open the powder diffraction window, or bring it to the front if
  !> it is open, for a request from another window: its place in the
  !> stack.
  function window_raise() result(ipw)
    integer :: ipw

    ipw = stack_create_window(wintype_powder,.true.,orraise=-1)
    ! (a collapsed window is not drawn, and would not see the request)
    call igSetWindowCollapsed_Str(c_loc(win(ipw)%name),.false._c_bool,ImGuiCond_Always)

  end function window_raise

  !> Whether window id (the powder diffraction window) has a file
  !> dialog open: for the image of the plot, for the file of a
  !> pattern or for a data file. One at a time: they give their file
  !> in the same fields of the window.
  function dialog_open(id) result(isopen)
    integer, intent(in) :: id
    logical :: isopen

    integer :: i

    isopen = .false.
    do i = 1, nwin
       if (win(i)%isopen .and. win(i)%type == wintype_dialog) then
          if (win(i)%parent() /= id) cycle
          if (win(i)%purpose == wpurp_dialog_savemapfile .or. win(i)%purpose == wpurp_dialog_openonefilemodal .or.&
             win(i)%purpose == wpurp_dialog_savetextfile) isopen = .true.
       end if
    end do

  end function dialog_open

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
      p%lambda0 = pw%lambda
      p%fpol0 = pw%fpol
      p%th20 = pw%th2
      p%sigma = pw%sigma
      p%scale = pw%scale
      p%profile = pw%profile
      p%sticks = pw%sticks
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
  !> the wavelength the file says or, if it says none, the last one
  !> set in the window (pw%lambda). If the file cannot be read or has no pattern, none is
  !> added and errmsg says why.
  subroutine pattern_add_file(pw,file,errmsg)
    use utils, only: file_name_base
    use tools_io, only: file_read_xy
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
    ispeaks = is_peaks_file(file)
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
      call pattern_file_reflections(p)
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
    if (pw%isel == i) then
       ! (the selection does not move to another pattern)
       pw%isel = 0
    elseif (pw%isel > i) then
       pw%isel = pw%isel - 1
    end if
    if (allocated(pw%pc)) deallocate(pw%pc)
    pw%refit = .true.

  end subroutine pattern_remove

  !> Whether the system in slot isys has a pattern in the powder
  !> diffraction window (pw).
  function pattern_listed(pw,isys) result(listed)
    type(powder_state), intent(in) :: pw
    integer, intent(in) :: isys
    logical :: listed

    listed = (pattern_system(pw,isys) > 0)

  end function pattern_listed

  !> The pattern of the powder diffraction window (pw) calculated
  !> from the system in slot isys: its place in the table, or zero if
  !> the system has none.
  function pattern_system(pw,isys) result(ip)
    use systems, only: sys_init
    type(powder_state), intent(in) :: pw
    integer, intent(in) :: isys
    integer :: ip

    integer :: i

    ip = 0
    do i = 1, pw%npat
       if (pw%pat(i)%kind /= pwkind_calc) cycle
       if (pw%pat(i)%sref%is(isys,sys_init)) then
          ip = i
          return
       end if
    end do

  end function pattern_system

  !> Add the pattern of the system that the compare structures window
  !> asked for (pw%ask, whose system is loaded) to the powder
  !> diffraction window (pw), if it is not there, and select it.
  !> Before it, the pattern of the reference it was compared with, if
  !> that is a system and is not there either. The pattern takes the
  !> radiation and the 2*theta range that its reference has in the
  !> window, to be drawn with it; those of the comparison if the
  !> reference is not there (a pattern that was removed) or was
  !> added now. Both are shown. recurve: the curves of the plot are
  !> made again.
  subroutine pattern_show_system(pw,recurve)
    use systems, only: sys_init
    type(powder_state), intent(inout) :: pw
    logical, intent(inout) :: recurve

    integer :: isys, iref, ip, kref
    type(powder_request) :: ask

    ! (the request is served: there is none from now on)
    ask = pw%ask
    pw%ask = powder_request()
    isys = ask%sref%get(sys_init)
    iref = ask%ref%get(sys_init)

    ! the reference: a pattern of the window, or that of a system
    kref = pattern_index(pw,ask%idpat)
    if (iref > 0) then
       kref = pattern_system(pw,iref)
       if (kref == 0) then
          call pattern_add(pw,iref)
          kref = pw%npat
          call set_radiation(kref,ask%lambda,ask%fpol,ask%th2)
       end if
    end if

    ! the system
    ip = pattern_system(pw,isys)
    if (ip == 0) then
       call pattern_add(pw,isys)
       ip = pw%npat
    end if
    if (kref > 0) then
       ! (a pattern from a file has no polarization)
       if (pw%pat(kref)%kind == pwkind_calc) ask%fpol = pw%pat(kref)%fpol0
       call set_radiation(ip,pw%pat(kref)%lambda0,ask%fpol,pw%pat(kref)%th20)
       pw%pat(kref)%show = .true.
    else
       call set_radiation(ip,ask%lambda,ask%fpol,ask%th2)
    end if
    pw%pat(ip)%show = .true.
    if (.not.pattern_drawn(pw%pat(ip))) pw%pat(ip)%profile = .true.
    pw%isel = ip
    pw%secplot%open = .true.
    recurve = .true.

  contains
    !> Set the wavelength, the polarization and the 2*theta range of
    !> pattern i.
    subroutine set_radiation(i,lambda,fpol,th2)
      integer, intent(in) :: i
      real*8, intent(in) :: lambda, fpol, th2(2)

      pw%pat(i)%lambda0 = lambda
      pw%pat(i)%fpol0 = fpol
      pw%pat(i)%th20 = th2
      call pattern_settings_set(pw,i,.true.,.true.,.true.,.false.,recurve)

    end subroutine set_radiation

  end subroutine pattern_show_system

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
  !> read from a file can have its background or what is left without
  !> it instead and, once it is fitted, the fitted profile and the
  !> sticks of its peaks.
  function pattern_drawn(p) result(drawn)
    type(powder_pattern), intent(in) :: p
    logical :: drawn

    if (p%kind == pwkind_xy) then
       drawn = p%profile
       if (allocated(p%bg%y)) drawn = drawn .or. p%bg%drawbg .or. p%bg%drawsub
       if (allocated(p%fit%y)) drawn = drawn .or. p%fit%draw .or. p%sticks
    else
       drawn = p%profile .or. p%sticks
    end if
    drawn = drawn .and. p%show

  end function pattern_drawn

  !> Whether the reflections of pattern p of the powder diffraction
  !> window have their own shapes: a list of peaks read from a file
  !> that gives them (widths and Gaussian fractions), or the peaks
  !> fitted to a profile.
  function pattern_shaped(p) result(shaped)
    type(powder_pattern), intent(in) :: p
    logical :: shaped

    shaped = (p%kind == pwkind_peaks) .or. (p%kind == pwkind_xy .and. allocated(p%fit%y))
    if (shaped) shaped = p%pk0%havepeakshape

  end function pattern_shaped

  !> The 2*theta range (lo to hi, degrees) of the reflections that are
  !> in pattern p of the powder diffraction window (pw): the range of
  !> the pattern and, if the patterns have the tails of the peaks
  !> outside it, the peaks that are close enough to it for the width
  !> of the pattern.
  subroutine pattern_range(pw,p,lo,hi)
    type(powder_state), intent(in) :: pw
    type(powder_pattern), intent(in) :: p
    real*8, intent(out) :: lo, hi

    lo = p%th20(1)
    hi = p%th20(2)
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
    lo = max(lo - (p%th20(1) - lo),0d0)
    hi = min(hi + (hi - p%th20(2)),180d0)

  end subroutine pattern_calc_range

  !> Whether the reflections of pattern p of the powder diffraction
  !> window (pw) have to be calculated: they have not been, the system
  !> or the radiation have changed since, or they do not cover the
  !> 2*theta range (a pattern from a file, only when they have not
  !> been made). The system of the pattern must be initialized.
  function pattern_stale(pw,p) result(stale)
    use systems, only: sysc, sys_init
    type(powder_state), intent(in) :: pw
    type(powder_pattern), intent(in) :: p
    logical :: stale

    integer :: isys
    real*8 :: lo, hi

    stale = .not.p%done
    if (stale) return
    if (p%kind /= pwkind_calc) return
    isys = p%sref%get(sys_init)
    if (isys == 0) return
    call pattern_range(pw,p,lo,hi)
    stale = (p%tgeom /= sysc(isys)%timelastchange_geometry) .or. (p%lambda /= p%lambda0) .or.&
       (p%fpol /= p%fpol0) .or. (lo < p%th2(1)) .or. (hi > p%th2(2))

  end function pattern_stale

  !> Whether a file is a list of peaks: it has the peaks extension.
  function is_peaks_file(file)
    use tools_io, only: splitext, lower
    character(len=*), intent(in) :: file
    logical :: is_peaks_file

    character(len=:), allocatable :: root, ext

    call splitext(trim(file),root,ext)
    is_peaks_file = (lower(ext) == "peaks")

  end function is_peaks_file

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
    dmin = dspacing(p%lambda0,hi)
    t = cost_peaks * sys(isys)%c%omega * bohrtoa**3 / dmin**3 * real(sys(isys)%c%ncel,8)

  end function pattern_cost

  !> Calculate the reflections of pattern i of the powder diffraction
  !> window (pw) for its system and its radiation, in the 2*theta
  !> range of pattern_calc_range. If the calculation is
  !> cancelled, or was before it started (in a blocking job), the
  !> pattern has no reflections and is marked as cancelled: it is not
  !> out of date. The system of the pattern must be initialized. A
  !> pattern from a file has those of pattern_file_reflections
  !> instead.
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
         call pattern_file_reflections(p)
         return
      end if
      isys = p%sref%get(sys_init)
      if (isys == 0) return
      call pattern_calc_range(pw,p,lo,hi)

      p%done = .true.
      p%tgeom = sysc(isys)%timelastchange_geometry
      p%lambda = p%lambda0
      p%fpol = p%fpol0
      p%th2 = (/lo,hi/)
      p%errmsg = ""
      p%cancelled = abort_requested
      if (.not.p%cancelled) then
         call sys(isys)%c%powder(1,lo,hi,p%lambda0,p%fpol0,th2p=p%th2p,ip=p%ip,hvecp=p%hvecp,errmsg=p%errmsg)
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

  !> The reflections of pattern p of the powder diffraction window,
  !> read from a file. The peaks of a list are the reflections of the
  !> pattern; a peak with its own shape is as high as the shape makes
  !> it, and one without, as its intensity (those at the same angle
  !> are added into one reflection). A profile has no reflections
  !> until it is fitted: its are then the fitted peaks, as high as
  !> they are in the intensities of the profile.
  subroutine pattern_file_reflections(p)
    use param, only: pi
    type(powder_pattern), intent(inout) :: p

    integer :: k, n, m

    p%done = .true.
    p%cancelled = .false.
    p%lambda = p%lambda0
    p%errmsg = ""
    if (allocated(p%th2p)) deallocate(p%th2p)
    if (allocated(p%ip)) deallocate(p%ip)
    if (allocated(p%hp)) deallocate(p%hp)
    if (p%kind == pwkind_xy .and. .not.allocated(p%fit%y)) return

    n = p%pk0%npeak
    if (pattern_shaped(p)) then
       ! (the top of a peak of unit area: Gaussian and Lorentzian parts)
       p%th2p = p%pk0%th2(1:n)
       p%ip = p%pk0%ip(1:n)
       p%hp = p%ip * (p%pk0%cgau(1:n) * 2d0 * sqrt(log(2d0) / pi) + (1d0 - p%pk0%cgau(1:n)) * 2d0 / pi) /&
          p%pk0%fwhm(1:n)
    else
       ! (the peaks at the same angle are one reflection, as in a
       ! calculated pattern: the list is in order of angle)
       allocate(p%th2p(n),p%ip(n))
       m = 0
       do k = 1, n
          if (m > 0) then
             if (abs(p%pk0%th2(k) - p%th2p(m)) < samepeak_eps) then
                p%ip(m) = p%ip(m) + p%pk0%ip(k)
                cycle
             end if
          end if
          m = m + 1
          p%th2p(m) = p%pk0%th2(k)
          p%ip(m) = p%pk0%ip(k)
       end do
       p%th2p = p%th2p(1:m)
       p%ip = p%ip(1:m)
       p%hp = p%ip
    end if

  end subroutine pattern_file_reflections

  !> Calculate the background of the pattern with number id of the
  !> powder diffraction window (pw), a profile read from a file, with
  !> the settings of the pattern (the BACKGROUND of the XRPD keyword),
  !> and drop the curves of the plot and the fit of the pattern, made
  !> with the background it had. The reference, if the pattern has
  !> one, is read from its file. If the background cannot be
  !> calculated, or the calculation is cancelled, the pattern keeps
  !> the one it had and errmsg says why.
  subroutine background_calc(pw,id,errmsg)
    use crystalmod, only: xrpd_calculate_background
    use tools_io, only: file_read_xy
    type(powder_state), intent(inout) :: pw
    integer, intent(in) :: id
    character(len=:), allocatable, intent(out) :: errmsg

    integer :: ip, na
    real*8 :: scale0, scale, sigma, noise
    real*8, allocatable :: xa(:), ya(:), yb(:)

    errmsg = ""
    ip = pattern_index(pw,id)
    if (ip == 0) return
    if (pw%pat(ip)%kind /= pwkind_xy) return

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
      call fit_clear(p)
    end associate
    if (allocated(pw%pc)) deallocate(pw%pc)

  end subroutine background_calc

  !> Fit the peaks of the pattern with number id of the powder
  !> diffraction window (pw), a profile read from a file, less its
  !> background if it has one, with the settings of the pattern (the
  !> FIT of the XRPD keyword), and drop the curves of the plot. If
  !> file is not empty, the fit starts from the peaks in that file
  !> (REFIT), at the wavelength the file gives or, if it gives none,
  !> at the one the pattern was measured with. The fitted peaks are
  !> the reflections of the pattern. If the profile cannot be fitted,
  !> or the fit is cancelled, the pattern keeps the fit it had and
  !> errmsg says why.
  subroutine fit_calc(pw,id,file,errmsg)
    use crystalmod, only: xrpd_peaklist
    type(powder_state), intent(inout) :: pw
    integer, intent(in) :: id
    character(len=*), intent(in) :: file
    character(len=:), allocatable, intent(out) :: errmsg

    integer :: ip, nbroad
    real*8 :: ymax, yshift, rms, fbroad, lambdain
    real*8, allocatable :: yin(:), yc(:)
    type(xrpd_peaklist) :: pk
    type(xrpd_peaklist), allocatable :: pin

    errmsg = ""
    ip = pattern_index(pw,id)
    if (ip == 0) return
    if (pw%pat(ip)%kind /= pwkind_xy) return

    associate(p => pw%pat(ip))
      ! the peaks it starts from, at the wavelength of the pattern
      if (len_trim(file) > 0) then
         allocate(pin)
         call pin%from_peaks_file(file,errmsg)
         if (len_trim(errmsg) > 0) return
         if (pin%havelambda) then
            lambdain = pin%lambda
            call pin%change_lambda(lambdain,p%lambda0)
         end if
         if (pin%npeak == 0) then
            errmsg = "the file has no peaks that the wavelength of the pattern shows"
            return
         end if
      end if

      ! the fit (pin is absent if not allocated; the automatic
      ! threshold is the lowest number). The kernel fits the
      ! intensities moved up until none of them is negative, so the
      ! threshold is moved as much
      yin = fit_input(p)
      yshift = min(minval(yin),0d0)
      ymax = -huge(1d0)
      if (.not.p%fit%autothr) ymax = p%fit%thr - yshift
      call pk%from_profile(p%x0,yin,rms,errmsg,ymax_detect0=ymax,nadj0=int(p%fit%nadj),pkinput=pin,ycalc=yc,&
         lambda0=p%lambda0,fwhmmax0=p%fit%fwhmmax,dropbroad0=p%fit%dropbroad,nbroad=nbroad,fbroad=fbroad)
      if (len_trim(errmsg) > 0) return

      ! the fitted peaks come in order of height, and the reflections
      ! of a pattern are in order of angle; the fitted profile, back
      ! to the intensities of the profile
      call pk%sort()
      p%pk0 = pk
      p%fit%y = yc + yshift
      p%fit%rms = rms
      p%fit%nbroad = nbroad
      p%fit%fbroad = fbroad
      call pattern_file_reflections(p)
    end associate
    if (allocated(pw%pc)) deallocate(pw%pc)

  end subroutine fit_calc

  !> Remove the fit of pattern p of the powder diffraction window, a
  !> profile read from a file, if it has one, and with it its
  !> reflections.
  subroutine fit_clear(p)
    type(powder_pattern), intent(inout) :: p

    if (.not.allocated(p%fit%y)) return
    deallocate(p%fit%y)
    call p%pk0%end()
    call pattern_file_reflections(p)

  end subroutine fit_clear

  !> Make the settings of a pattern of the powder diffraction window,
  !> or the global options of the window, valid: a value typed in may
  !> not be a number, and the 2*theta range has some width. lambda:
  !> wavelength (Å), fpol: polarization, th2: 2*theta range
  !> (degrees), sigma: peak width (degrees), scale: factor on the
  !> intensities.
  subroutine settings_fix(lambda,fpol,th2,sigma,scale)
    real*8, intent(inout) :: lambda, fpol, th2(2), sigma, scale

    if (.not.(lambda >= lambda_min)) lambda = lambda_min
    if (.not.(fpol >= 0d0)) fpol = 0d0
    if (.not.(th2(1) >= 0.01d0)) th2(1) = 0.01d0
    if (.not.(th2(2) <= 180d0)) th2(2) = 180d0
    if (.not.(th2(2) >= th2(1) + th2_minwidth)) then
       th2(2) = min(th2(1) + th2_minwidth,180d0)
       th2(1) = min(th2(1),th2(2) - th2_minwidth)
    end if
    if (.not.(sigma >= 0.001d0)) sigma = 0.001d0
    if (.not.(scale >= 0d0)) scale = 1d0

  end subroutine settings_fix

  !> The settings of pattern i of the powder diffraction window (pw)
  !> that are true have changed: lam (its wavelength), pol (its
  !> polarization), th2 (its 2*theta range) and draw (how it is
  !> drawn: its peak width, scale, offset, profile or sticks). Makes
  !> them valid (settings_fix). A calculated pattern is out of date
  !> with a new radiation; one from a file has its reflections at the
  !> same angles, and only their distances between planes change.
  !> recurve: the curves of the plot are made again (with a new
  !> range, the plot also fits its axes to them).
  subroutine pattern_settings_set(pw,i,lam,pol,th2,draw,recurve)
    type(powder_state), intent(inout) :: pw
    integer, intent(in) :: i
    logical, intent(in) :: lam, pol, th2, draw
    logical, intent(inout) :: recurve

    if (.not.(lam .or. pol .or. th2 .or. draw)) return
    associate(p => pw%pat(i))
      call settings_fix(p%lambda0,p%fpol0,p%th20,p%sigma,p%scale)
      ! (the offset is of the pattern only: there is no global one)
      if (.not.(abs(p%offset) <= 1d5)) p%offset = 0d0
      if (lam .and. p%kind /= pwkind_calc) p%lambda = p%lambda0
      if (th2) then
         pw%refit = .true.
         recurve = .true.
      end if
      if (draw) recurve = .true.
    end associate

  end subroutine pattern_settings_set

  !> The intensities of pattern p of the powder diffraction window, a
  !> profile read from a file, that its fit is made to: those of the
  !> file, less the background if it has one.
  function fit_input(p) result(y)
    type(powder_pattern), intent(in) :: p
    real*8, allocatable :: y(:)

    y = p%y0
    if (allocated(p%bg%y)) y = y - p%bg%y

  end function fit_input

  !> The pattern of the powder diffraction window (pw) that has
  !> number id, or zero if it is not there.
  function pattern_index(pw,id) result(ip)
    type(powder_state), intent(in) :: pw
    integer, intent(in) :: id
    integer :: ip

    integer :: i

    ip = 0
    do i = 1, pw%npat
       if (pw%pat(i)%id == id) ip = i
    end do

  end function pattern_index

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
  !> that are in its 2*theta range: they are in order of angle, so
  !> those from k0+1 to k0+n (n is zero if there are none, or they
  !> are not calculated).
  subroutine pattern_window(p,k0,n)
    type(powder_pattern), intent(in) :: p
    integer, intent(out) :: k0, n

    k0 = 0
    n = 0
    if (.not.allocated(p%th2p)) return
    k0 = count(p%th2p < p%th20(1))
    n = count(p%th2p <= p%th20(2)) - k0

  end subroutine pattern_window

  !> Distance (angstrom) between the planes of the reflection at
  !> angle th2 (2*theta, degrees) for wavelength lambda (angstrom).
  function dspacing(lambda,th2) result(d)
    use param, only: rad
    real*8, intent(in) :: lambda, th2
    real*8 :: d

    d = lambda / (2d0 * sin(0.5d0 * th2 * rad))

  end function dspacing

  !> The profile of pattern p of the powder diffraction window (pw),
  !> one calculated from a system or a list of peaks, in its 2*theta
  !> range: its points (t, degrees) and their
  !> intensities (ih), the highest of them 100. The peaks of a list
  !> that gives their shapes have those (their tails are long: all
  !> the peaks or, if the patterns do not have the tails of the peaks
  !> outside the range, those in it), and the others are Gaussian
  !> with the width of the pattern. A reflection that overlaps no
  !> other is fnorm times its height (hp) high in the profile (zero:
  !> the profile is flat). If there is no profile, because the
  !> pattern has no reflections for it, ok is false.
  subroutine pattern_profile(pw,p,t,ih,fnorm,ok)
    use tools_math, only: synthetic_powder
    type(powder_state), intent(in) :: pw
    type(powder_pattern), intent(in) :: p
    real*8, allocatable, intent(inout) :: t(:), ih(:)
    real*8, intent(out) :: fnorm
    logical, intent(out) :: ok

    real*8 :: lo, hi, hmax
    logical, allocatable :: inrange(:)
    character(len=:), allocatable :: errmsg
    type(xrpd_peaklist) :: pk

    ok = .false.
    fnorm = 0d0
    if (.not.allocated(p%th2p)) return
    if (pattern_shaped(p)) then
       pk = p%pk0
       if (.not.pw%soft) call pk%restrict(p%th20(1),p%th20(2))
       if (pk%npeak == 0) return
       call pk%calculate_profile(int(pw%npts),t,ih,errmsg,p%th20(1),p%th20(2))
       if (len_trim(errmsg) > 0) return
       hmax = maxval(ih)
       if (hmax > 100d0 * tiny(1d0)) then
          fnorm = 100d0 / hmax
          ih = ih * fnorm
       end if
    else
       call pattern_range(pw,p,lo,hi)
       inrange = (p%th2p >= lo .and. p%th2p <= hi)
       if (.not.any(inrange)) return
       call synthetic_powder(p%th20(1),p%th20(2),int(pw%npts),p%sigma,pack(p%th2p,inrange),&
          pack(p%ip,inrange),t,ih,fnorm)
    end if
    ok = .true.

  end subroutine pattern_profile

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
  !> 100; its background, what is left without it and the profile
  !> fitted to it are curves of their own, and its fitted peaks have
  !> sticks. Sets where each pattern is in the plot (ybase, yfac).
  subroutine make_curves(pw)
    use utils, only: iw_plotkind_line, iw_plotkind_sticks
    use tools_io, only: string
    type(powder_state), intent(inout) :: pw

    integer :: i, nc, nshown, k0, n, nf
    real*8 :: fnorm, hmax
    real*8, allocatable :: t(:), ih(:)
    logical :: drawbg, drawsub, drawfit, first, ok
    logical, allocatable :: inrange(:)
    character(len=:), allocatable :: label, sid, lpeaks
    real(c_float) :: rgbsub(3)
    real*8, allocatable :: xr(:), yr(:), ybr(:)
    type(iw_plotcurve), allocatable :: pc(:)

    ! (a pattern has five curves at most)
    allocate(pc(5*pw%npat))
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
            ! its background, what is left without it, the fitted
            ! profile (at the first points of the profile) and the
            ! sticks of the fitted peaks. The highest point of those
            ! drawn is at 100
            inrange = (p%x0 >= p%th20(1) .and. p%x0 <= p%th20(2))
            if (.not.any(inrange)) cycle
            drawbg = allocated(p%bg%y) .and. p%bg%drawbg
            drawsub = allocated(p%bg%y) .and. p%bg%drawsub
            xr = pack(p%x0,inrange)
            yr = pack(p%y0,inrange)
            if (allocated(p%bg%y)) ybr = pack(p%bg%y,inrange)
            drawfit = .false.
            n = 0
            if (allocated(p%fit%y)) then
               nf = size(p%fit%y,1)
               drawfit = p%fit%draw .and. any(inrange(1:nf))
               call pattern_window(p,k0,n)
            end if
            hmax = -huge(1d0)
            if (p%profile) hmax = maxval(yr)
            if (drawbg) hmax = max(hmax,maxval(ybr))
            if (drawsub) hmax = max(hmax,maxval(yr - ybr))
            if (drawfit) hmax = max(hmax,maxval(p%fit%y,inrange(1:nf)))
            if (hmax == -huge(1d0) .and. n > 0) hmax = maxval(p%hp(k0+1:k0+n))
            fnorm = p%scale
            if (hmax > 100d0 * tiny(1d0)) fnorm = fnorm * 100d0 / hmax
            ! (in the legend, the first of them has the name of the
            ! pattern and the others are under it)
            first = .true.
            rgbsub = p%rgb
            if (p%profile) then
               call add_line(label,p%rgb,xr,yr * fnorm + p%ybase)
               first = .false.
               rgbsub = p%rgb + sub_tint * (1._c_float - p%rgb)
            end if
            if (drawbg) call add_line(sublabel("background") // "##powdercurvebg" // sid,bg_shade * p%rgb,xr,&
               ybr * fnorm + p%ybase)
            if (drawsub) call add_line(sublabel("subtracted") // "##powdercurvesub" // sid,rgbsub,xr,&
               (yr - ybr) * fnorm + p%ybase)
            if (drawfit) call add_line(sublabel("fit") // "##powdercurvefit" // sid,fit_rgb(p%rgb),&
               pack(p%x0(1:nf),inrange(1:nf)),pack(p%fit%y,inrange(1:nf)) * fnorm + p%ybase)

            ! the fitted peaks: as high as each is on its own, in the
            ! intensities of the profile (the same entry of the legend
            ! as the profile, if it is drawn)
            if (n > 0) then
               p%yfac = fnorm
               lpeaks = label
               if (.not.p%profile) lpeaks = sublabel("peaks") // "##powdercurvepeaks" // sid
               if (p%sticks) call add_sticks(lpeaks,p%rgb,p%th2p(k0+1:k0+n),p%ybase + p%hp(k0+1:k0+n) * p%yfac,&
                  p%ybase)
            end if
            cycle
         end if

         ! the profile, also for the height of the sticks
         call pattern_profile(pw,p,t,ih,fnorm,ok)
         if (.not.ok) cycle

         ! the height of the reflections: that of the profile, but the
         ! strongest in the range is 100 at most (if the points are
         ! too far apart for the width of the peaks, the profile
         ! misses their tops and its factor is too much)
         call pattern_window(p,k0,n)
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
         if (p%sticks .and. n > 0) &
            call add_sticks(label,p%rgb,p%th2p(k0+1:k0+n),p%ybase + p%hp(k0+1:k0+n) * p%yfac,p%ybase)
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

    !> Add sticks with the given label and color to the curves, from
    !> base to y at each x.
    subroutine add_sticks(label,rgb,x,y,base)
      character(len=*), intent(in) :: label
      real(c_float), intent(in) :: rgb(3)
      real*8, intent(in) :: x(:), y(:)
      real*8, intent(in) :: base

      nc = nc + 1
      pc(nc)%label = label
      pc(nc)%kind = iw_plotkind_sticks
      pc(nc)%rgb = rgb
      pc(nc)%x = x
      pc(nc)%y = y
      pc(nc)%base = base

    end subroutine add_sticks

    !> The entry of the legend for a curve of pattern i other than
    !> its profile (what: its background, its fit...): with the name
    !> of the pattern if it is the first of its curves (first, which
    !> is then turned off), and under that entry otherwise.
    function sublabel(what) result(str)
      character(len=*), intent(in) :: what
      character(len=:), allocatable :: str

      if (first) then
         str = pattern_label(pw%pat(i)) // " (" // what // ")"
      else
         str = "  " // what
      end if
      first = .false.

    end function sublabel

    !> The color of the profile fitted to a pattern of color rgb: one
    !> that stands out against it. Its channels, rotated; for a gray,
    !> which that does not change, a red (one that is not a color of
    !> the patterns or of their fits): another gray would be lost
    !> either in the dark plot of the window or in the white one of
    !> the image.
    function fit_rgb(rgb)
      real(c_float), intent(in) :: rgb(3)
      real(c_float) :: fit_rgb(3)

      real(c_float), parameter :: gray_eps = 0.2_c_float
      real(c_float), parameter :: gray_fit(3) = (/0.85_c_float,0.05_c_float,0.05_c_float/)

      fit_rgb = cshift(rgb,-1)
      if (maxval(abs(fit_rgb - rgb)) <= gray_eps) fit_rgb = gray_fit

    end function fit_rgb

  end subroutine make_curves

  !> The table of reflections k0+1 to k0+n of pattern p of the powder
  !> diffraction window, those in the 2*theta range (pattern_window,
  !> n > 0), height high: indices (a calculated pattern only), angle,
  !> interplanar distance and intensity relative to the strongest of
  !> them (100). The row of reflection ksel is drawn as selected and
  !> that of kmark as if the mouse were on it (zero: none); if
  !> scroll, the former is brought into view. Returns the reflection
  !> of the row under the mouse (khov) and that of the row that was
  !> clicked (kclick), zero if none. ttshown is the tooltip flag. The
  !> menu of its headers writes the table as text, through window w.
  subroutine reflections_table(w,p,k0,n,height,ksel,kmark,scroll,khov,kclick,ttshown)
    use gui_main, only: ColorTableHighlightRow
    use utils, only: iw_text, iw_table_column, iw_table_headers_row, iw_highlight_selectable
    use tools_io, only: string
    class(window), intent(inout), target :: w
    type(powder_pattern), intent(in) :: p
    integer, intent(in) :: k0, n
    real(c_float), intent(in) :: height
    integer, intent(in) :: ksel, kmark
    logical, intent(in) :: scroll
    integer, intent(out) :: khov, kclick
    logical, intent(inout) :: ttshown

    integer :: k, kr, iwrite
    integer(c_int) :: tflags, ic
    logical :: hkl, clicked
    real*8 :: imax
    character(len=:), allocatable :: tips
    type(ImVec2) :: sz0
    type(c_ptr), target :: clipper
    type(ImGuiListClipper), pointer :: clipper_f
    character(len=:,kind=c_char), allocatable, target :: str1

    khov = 0
    kclick = 0
    imax = maxval(p%ip(k0+1:k0+n))
    if (.not.(imax > 0d0)) imax = 1d0

    tflags = ImGuiTableFlags_None
    tflags = ior(tflags,ImGuiTableFlags_NoSavedSettings)
    tflags = ior(tflags,ImGuiTableFlags_RowBg)
    tflags = ior(tflags,ImGuiTableFlags_Borders)
    tflags = ior(tflags,ImGuiTableFlags_ScrollY)
    str1 = "##powderreflections" // c_null_char
    sz0%x = 0._c_float
    sz0%y = height
    ! (ic: the columns before the angle)
    hkl = (p%kind == pwkind_calc)
    ic = 0_c_int
    tips = ""
    if (hkl) then
       ic = 3_c_int
       tips = repeat("Indices of the reflection: one of those at this angle" // c_null_char,3)
    end if
    tips = tips // "Diffraction angle. Click a reflection to mark it in the plot" // c_null_char //&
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
       call iw_table_headers_row(freezetop=.true.,writemenu=iwrite,ttshown=ttshown,tooltips=tips)

       clipper = ImGuiListClipper_ImGuiListClipper()
       call ImGuiListClipper_Begin(clipper,int(n,c_int),-1._c_float)
       ! (the table as text, from the menu of its headers: all its rows)
       call w%table_write_begin(itable_reflections,iwrite,clipper)
       ! (the row that is brought into view has to be drawn)
       if (scroll .and. ksel > 0) &
          call ImGuiListClipper_ForceDisplayRangeByIndices(clipper,int(ksel-k0-1,c_int),int(ksel-k0,c_int))
       do while (ImGuiListClipper_Step(clipper))
          call c_f_pointer(clipper,clipper_f)
          do kr = clipper_f%DisplayStart+1, clipper_f%DisplayEnd
             k = k0 + kr
             call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
             if (k == kmark) call igTableSetBgColor(ImGuiTableBgTarget_RowBg1,igGetColorU32_Vec4(ImVec4(&
                ColorTableHighlightRow(1),ColorTableHighlightRow(2),ColorTableHighlightRow(3),&
                ColorTableHighlightRow(4))),-1_c_int)
             if (hkl) then
                if (igTableSetColumnIndex(0_c_int)) call iw_text(string(p%hvecp(1,k)))
                if (igTableSetColumnIndex(1_c_int)) call iw_text(string(p%hvecp(2,k)))
                if (igTableSetColumnIndex(2_c_int)) call iw_text(string(p%hvecp(3,k)))
             end if
             if (igTableSetColumnIndex(ic)) call iw_text(string(p%th2p(k),'f',decimal=3))
             ! (the row: a selectable over all its cells)
             if (iw_highlight_selectable("##powderreflrow" // string(k),clicked=clicked,selected=(k == ksel),&
                nonav=.true.)) khov = k
             if (clicked) kclick = k
             if (scroll .and. k == ksel) call igSetScrollHereY(0.5_c_float)
             if (igTableSetColumnIndex(ic+1_c_int)) call iw_text(string(dspacing(p%lambda,p%th2p(k)),'f',decimal=4))
             if (igTableSetColumnIndex(ic+2_c_int)) call iw_text(string(p%ip(k) / imax * 100d0,'f',decimal=2))
          end do
       end do
       call ImGuiListClipper_End(clipper)
       call ImGuiListClipper_destroy(clipper)
       call w%table_write_end(itable_reflections,"Reflections of " // pattern_label(p) // ", wavelength " //&
          string(p%lambda,'f',decimal=4) // " ang")
       call igEndTable()
    end if

  end subroutine reflections_table

  !> The place of reflection r in the reflections of pattern p of the
  !> powder diffraction window, or zero if it is none of them: it is
  !> of another pattern, the pattern has other reflections now, or it
  !> is outside the 2*theta range of the pattern.
  function reflection_index(p,r) result(k)
    type(powder_pattern), intent(in) :: p
    type(powder_reflection), intent(in) :: r
    integer :: k

    k = 0
    if (r%id == 0 .or. r%id /= p%id) return
    if (.not.allocated(p%th2p)) return
    if (r%k < 1 .or. r%k > size(p%th2p,1)) return
    if (p%th2p(r%k) /= r%th2) return
    if (r%th2 < p%th20(1) .or. r%th2 > p%th20(2)) return
    k = r%k

  end function reflection_index

  !> The reflection under the mouse in the plot of the powder
  !> diffraction window (pw), r, if there is one within hover_tol
  !> pixels of it (none: its id is zero). A reflection is the line
  !> from the baseline of its pattern to the top of its peak, whether
  !> or not the sticks are drawn. mouse is the report of
  !> iw_plot_curves: position in the units of the axes and pixels
  !> per unit.
  subroutine reflection_at(pw,mouse,r)
    type(powder_state), intent(in) :: pw
    real*8, intent(in) :: mouse(4)
    type(powder_reflection), intent(out) :: r

    integer :: i, k, k0, n
    real*8 :: best, dx, dy, d, top

    best = hover_tol
    do i = 1, pw%npat
       associate(p => pw%pat(i))
         ! (the patterns that are in the plot)
         if (.not.(p%yfac > 0d0)) cycle
         call pattern_window(p,k0,n)
         do k = k0+1, k0+n
            dx = abs(p%th2p(k) - mouse(1)) * mouse(3)
            if (dx > best) cycle
            top = p%ybase + p%hp(k) * p%yfac
            dy = max(min(p%ybase,top) - mouse(2),mouse(2) - max(p%ybase,top),0d0) * mouse(4)
            d = sqrt(dx * dx + dy * dy)
            if (d < best) then
               best = d
               r = powder_reflection(p%id,k,p%th2p(k))
            end if
         end do
       end associate
    end do

  end subroutine reflection_at

  !> The tooltip of reflection r of the powder diffraction window
  !> (pw), the one under the mouse in the plot (reflection_at), if
  !> it is one of a pattern: the pattern, indices, angle,
  !> interplanar distance and intensity relative to the strongest
  !> reflection of the pattern in the 2*theta range (100).
  subroutine reflection_tooltip(pw,r)
    use utils, only: iw_text
    use tools_io, only: string
    type(powder_state), intent(in) :: pw
    type(powder_reflection), intent(in) :: r

    integer :: i, k, k0, n
    real*8 :: imax

    i = pattern_index(pw,r%id)
    if (i == 0) return
    associate(p => pw%pat(i))
      k = reflection_index(p,r)
      if (k == 0) return
      call pattern_window(p,k0,n)
      imax = maxval(p%ip(k0+1:k0+n))
      if (.not.(imax > 0d0)) imax = 1d0
      call igBeginTooltip()
      call iw_text(pattern_label(p))
      if (p%kind == pwkind_calc) then
         call iw_text("hkl: " // string(p%hvecp(1,k)) // " " // string(p%hvecp(2,k)) // " " //&
            string(p%hvecp(3,k)))
      end if
      call iw_text("2θ: " // string(p%th2p(k),'f',decimal=3) // "°")
      call iw_text("d: " // string(dspacing(p%lambda,p%th2p(k)),'f',decimal=4) // " Å")
      call iw_text("Intensity: " // string(p%ip(k) / imax * 100d0,'f',decimal=2))
      call igEndTooltip()
    end associate

  end subroutine reflection_tooltip

  !> The marks of the plot of the powder diffraction window (pw),
  !> the first nm of marks: the reflection under the mouse in the
  !> last frame, in the plot or in the table (rhov), and the chosen
  !> one (rsel), each of them a line from the baseline of its pattern
  !> to the top of its peak, if the pattern is in the plot. The
  !> chosen one has the color of the text and the other, one between
  !> that and the color of its pattern.
  subroutine reflection_marks(pw,marks,nm)
    use gui_main, only: g
    use utils, only: iw_plotcurve, iw_plotkind_sticks
    use tools_io, only: string
    type(powder_state), intent(in) :: pw
    type(iw_plotcurve), intent(inout) :: marks(2)
    integer, intent(out) :: nm

    real(c_float) :: rgbtext(3)

    nm = 0
    rgbtext(1) = g%Style%Colors(ImGuiCol_Text+1)%x
    rgbtext(2) = g%Style%Colors(ImGuiCol_Text+1)%y
    rgbtext(3) = g%Style%Colors(ImGuiCol_Text+1)%z
    if (pw%rhov%id /= pw%rsel%id .or. pw%rhov%k /= pw%rsel%k) call add_mark(pw%rhov,0.5_c_float)
    call add_mark(pw%rsel,1._c_float)

  contains
    !> Add the mark of reflection r, if it is in the plot: ftext of
    !> its color is that of the text, and the rest that of its
    !> pattern.
    subroutine add_mark(r,ftext)
      type(powder_reflection), intent(in) :: r
      real(c_float), intent(in) :: ftext

      integer :: i, k

      i = pattern_index(pw,r%id)
      if (i == 0) return
      associate(p => pw%pat(i))
        if (.not.(p%yfac > 0d0)) return
        k = reflection_index(p,r)
        if (k == 0) return
        nm = nm + 1
        marks(nm)%label = "##powdermark" // string(nm)
        marks(nm)%kind = iw_plotkind_sticks
        marks(nm)%rgb = ftext * rgbtext + (1._c_float - ftext) * p%rgb
        marks(nm)%x = (/p%th2p(k)/)
        marks(nm)%y = (/p%ybase + p%hp(k) * p%yfac/)
        marks(nm)%base = p%ybase
      end associate

    end subroutine add_mark

  end subroutine reflection_marks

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

  !> Write the data file that the file dialog of the powder
  !> diffraction window (w) gave (w%oktext). What it gets is in
  !> w%pw%dlgsave. pwsave_plot: the curves of the plot, as they are
  !> drawn (with the scale factors, the offsets and the stacking of
  !> the patterns), a block of two columns each. The others are for
  !> the pattern in w%pw%dlgid, a profile read from a file, in its
  !> 2*theta range and with the intensities of the file. pwsave_bg:
  !> the profile, its background and the profile less the
  !> background, in columns. pwsave_fit: the fitted profile, at the
  !> points of the profile that the fit used. pwsave_peaks: the
  !> fitted peaks, those of the Reflections table, in the format of
  !> the XRPD keyword.
  subroutine export_data(w)
    use utils, only: iw_plotkind_sticks
    use tools_io, only: fopen_write, fclose, string, uout
    class(window), intent(inout), target :: w

    integer :: ip, lu, i, k, nf
    logical :: ok, isbg
    character(len=:), allocatable :: errmsg, label
    type(xrpd_peaklist) :: pk

    w%errmsg = ""
    w%okmsg = ""
    associate(file => w%oktext)
      if (w%pw%dlgsave == pwsave_plot) then
         ! the curves of the plot
         if (.not.allocated(w%pw%pc)) call make_curves(w%pw)
         if (size(w%pw%pc,1) == 0) then
            w%errmsg = "There are no patterns in the plot: nothing was written"
            return
         end if
         lu = fopen_write(file,errstop=.false.)
         if (lu < 0) then
            w%errmsg = "Could not open file: " // trim(file)
            return
         end if
         write (lu,'("# Powder diffraction patterns, as drawn in the plot: with the scale factor, the offset")')
         write (lu,'("# and the stacking of each pattern. One block per curve, separated by two blank lines.")')
         write (lu,'("# Column 1: 2*theta (degrees)")')
         write (lu,'("# Column 2: intensity")')
         do i = 1, size(w%pw%pc,1)
            associate(c => w%pw%pc(i))
              ! (the name in the legend, without its id)
              label = c%label
              k = index(label,"##")
              if (k > 0) label = label(1:k-1)
              write (lu,'(/)')
              if (c%kind == iw_plotkind_sticks) then
                 write (lu,'("# ",A," (sticks, from ",A,")")') label, string(c%base,'f',decimal=4)
              else
                 write (lu,'("# ",A)') label
              end if
              do k = 1, size(c%x,1)
                 write (lu,'(*(1X,ES18.10))') c%x(k), c%y(k)
              end do
            end associate
         end do
         call fclose(lu)
         w%okmsg = "Patterns in the plot (" // string(size(w%pw%pc,1)) // " curves) written to: " // trim(file)
      else
         ! of a profile read from a file (it may have changed while
         ! the dialog was open)
         ip = pattern_index(w%pw,w%pw%dlgid)
         if (ip == 0) then
            w%errmsg = "The pattern is not in the window any more: nothing was written"
            return
         end if
         associate(p => w%pw%pat(ip), th2 => w%pw%pat(ip)%th20)
           isbg = (w%pw%dlgsave == pwsave_bg)
           ok = (p%kind == pwkind_xy)
           if (ok) then
              if (isbg) then
                 ok = allocated(p%bg%y)
              else
                 ok = allocated(p%fit%y)
              end if
           end if
           if (.not.ok) then
              w%errmsg = "The pattern changed while the dialog was open and does not have that any more:&
                 & nothing was written"
              return
           end if
           if (w%pw%dlgsave == pwsave_peaks) then
              ! the list of peaks (restrict sets the range as its limits)
              call powder_pattern_peaks(p,pk)
              call pk%restrict(th2(1),th2(2))
              if (pk%npeak == 0) then
                 w%errmsg = "The pattern has no peaks in the 2θ range: nothing was written"
                 return
              end if
              call pk%write(file,errmsg)
              if (len_trim(errmsg) > 0) then
                 w%errmsg = "Could not open file: " // trim(file)
                 return
              end if
              w%okmsg = "List of peaks (" // string(pk%npeak) // ") written to: " // trim(file)
           else
              ! columns, at the points of the profile in the range
              ! (the fit, at those it used: the first of them)
              nf = size(p%x0,1)
              if (.not.isbg) nf = size(p%fit%y,1)
              if (.not.any(p%x0(1:nf) >= th2(1) .and. p%x0(1:nf) <= th2(2))) then
                 w%errmsg = "The pattern has nothing in the 2θ range: nothing was written"
                 return
              end if
              lu = fopen_write(file,errstop=.false.)
              if (lu < 0) then
                 w%errmsg = "Could not open file: " // trim(file)
                 return
              end if
              write (lu,'("# Powder diffraction pattern: ",A)') pattern_label(p)
              write (lu,'("# Wavelength (ang): ",A)') string(p%lambda0,'f',decimal=6)
              write (lu,'("# Column 1: 2*theta (degrees)")')
              if (isbg) then
                 write (lu,'("# Column 2: intensity")')
                 write (lu,'("# Column 3: background")')
                 write (lu,'("# Column 4: intensity minus background")')
              else
                 write (lu,'("# Column 2: fitted profile, ",A," peaks")') string(p%pk0%npeak)
              end if
              do k = 1, nf
                 if (p%x0(k) < th2(1) .or. p%x0(k) > th2(2)) cycle
                 if (isbg) then
                    write (lu,'(*(1X,ES18.10))') p%x0(k), p%y0(k), p%bg%y(k), p%y0(k) - p%bg%y(k)
                 else
                    write (lu,'(*(1X,ES18.10))') p%x0(k), p%fit%y(k)
                 end if
              end do
              call fclose(lu)
              if (isbg) then
                 w%okmsg = "Profile and background written to: " // trim(file)
              else
                 w%okmsg = "Fitted profile written to: " // trim(file)
              end if
           end if
         end associate
      end if
      write (uout,'("* ",A/)') w%okmsg
      call okfile_save_dir(file)
    end associate

  end subroutine export_data

end submodule powder
