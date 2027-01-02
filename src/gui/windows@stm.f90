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

! The STM image window (the STM keyword): the scanning tunneling
! microscopy image of a slab in the Tersoff-Hamann approximation,
! at constant current or constant height, from a field of the system
! (the local density of states), drawn as seen from the vacuum and
! written to the files of the keyword or saved as a picture, with
! the atoms of the face over it and the profile of the image along a
! line whose ends are dragged on it.
submodule (windows) stm
  use interfaces_cimgui
  use param, only: bohrtoa
  use stm, only: stm_options
  implicit none

  !xx! private procedures
  ! subroutine stm_form_setup(st,isys,opts,fr,errmsg)
  ! function stm_image_key(st,isys,opts,fr) result(key)
  ! subroutine stm_store_image(st,opts,fr,ff,nfail,key)
  ! function stm_cheap(isys,opts,npts,measure)
  ! function stm_line_key(st,key) result(lkey)
  ! subroutine stm_store_line(st,isys,opts,fr,fl,nfail,lkey,cheap)

  ! names of the crystallographic axes
  character*1, parameter :: laxis(3) = (/"a","b","c"/)

  ! the number of points along each in-plane axis, and the number of
  ! cells drawn along each
  integer(c_int), parameter :: npts_min = 2
  integer(c_int), parameter :: npts_max = 2000
  integer(c_int), parameter :: ncell_max = 20

  ! the image and the profile follow the form and the line as they
  ! change (no Calculate) if each is estimated to take at most this
  ! long (s), from the measured cost of an evaluation of the field
  ! (field_cost): one evaluation per point at constant height, about
  ! nbisect per point at constant current (the tip comes down to the
  ! surface over each). A constant-current image made from the nodes
  ! of a grid field always does
  real*8, parameter :: tlive = 0.3d0
  integer, parameter :: nbisect = 100

  ! the ends of the line stay within this many cells of the origin
  real*8, parameter :: line_max = 1d3

  ! the smallest constant-current value
  real*8, parameter :: rcur_min = 1d-12

  ! number of colors of the scale, and the color of the points where
  ! the constant-current value was not found
  integer, parameter :: nlut = 256
  real(c_float), parameter :: rgb_notfound(3) = (/0.5_c_float,0.5_c_float,0.5_c_float/)

  ! minimum height of the image (lines)
  integer, parameter :: img_minlines = 10

  ! the atoms over the image: the largest depth under the last atom
  ! of the face (bohr), the range of the size of their circles (times
  ! the covalent radius), and the radius under which a circle has no
  ! outline, and under and over which it is not drawn at all (pixels;
  ! the plot can be zoomed without limit)
  real*8, parameter :: adepth_max = 1d3
  real(c_float), parameter :: ascale_min = 0.05_c_float
  real(c_float), parameter :: ascale_max = 2._c_float
  real(c_float), parameter :: atom_rline = 2._c_float
  real(c_float), parameter :: atom_rmin = 0.5_c_float
  real(c_float), parameter :: atom_rmax = 1e5_c_float
  ! the most circles drawn in a frame
  integer, parameter :: ncirc_max = 20000

  ! the line scan: height of the plot of the profile (lines), color
  ! of its curve, and size of the ends of the line on the image
  integer, parameter :: prof_lines = 7
  real(c_float), parameter :: rgb_profile(3) = (/0.95_c_float,0.75_c_float,0.2_c_float/)
  real(c_float), parameter :: scan_endsize = 5._c_float

contains

  !> Draw the STM image window: the image of the slab shown by the
  !> anchor view, from one of its fields, at constant current or
  !> constant height, over its upper or lower face, as STM calculates
  !> it. The image follows the form when it is quick to calculate
  !> (stm_cheap); when it is not, it is calculated on request, in a
  !> blocking job (run_stm), and so is the profile of the image along
  !> the line of the scan.
  module subroutine draw_stm(w)
    use systems, only: sys, sysc, sys_init, ok_system, are_threads_running
    use stm, only: stm_map, stm_line
    use gui_main, only: g
    use utils, only: iw_text, iw_button, iw_tooltip, iw_close_event, iw_setpos_bottomright,&
       iw_separatortext, iw_combo_simple, iw_inputint, iw_dragfloat_real8, iw_dragfloat_realc,&
       iw_checkbox, iw_field_combo, iw_calcwidth, iw_calcheight, iw_cmap_optstr,&
       iw_separatortext_height
    use tools_io, only: string
    class(window), intent(inout), target :: w

    logical :: doquit, goodsys, syschanged, ch, okset, stale, live, hasimg, okwrite, refit, okimg
    logical :: lstale, haslin, drawn, mdown
    integer :: isys, iview, idum, ifield, nfail, nline, npad
    type(stm_options) :: opts
    type(stm_frame) :: fr
    character(len=:), allocatable :: errset, why, whyw, whyi
    integer*8 :: key(15), lkey(20)
    real*8, allocatable :: ff(:,:), fl(:)
    real*8 :: am(2,2)
    type(ImVec2) :: sz0
    real(c_float) :: hres, himg, hprof

    logical, save :: ttshown = .false. ! tooltip flag

    ! with the left button of the mouse down, the line that is being
    ! moved keeps its profile, and the cost of a field is not measured
    ! (a drag may change the form or the system in every frame)
    mdown = igIsMouseDown(ImGuiMouseButton_Left)
    w%stm%ldrag = w%stm%ldrag .and. mdown

    ! this window operates on the system shown by its anchor view
    doquit = .not.w%anchor(iview,isys,syschanged)
    goodsys = .not.doquit
    if (goodsys) goodsys = ok_system(isys,sys_init)

    ! initialize the state on the first pass
    if (w%firstpass) then
       call w%plane_free_texture()
       w%stm = stm_state()
       w%smap = slicemap_state()
       w%errmsg = ""
       w%okmsg = ""
    end if

    ! a new system: its reference field, and no image; the form stays
    ! as it is, but for the reference of the heights
    if (goodsys) then
       if (.not.w%stm%sys%is(isys) .or. syschanged) then
          call w%stm%sys%set(isys)
          w%errmsg = ""
          w%okmsg = ""
          call w%stm%fref%set(sys(isys),sys(isys)%iref)
          w%stm%inote = 0
          w%stm%autotop = .true.
          if (allocated(w%stm%ff)) deallocate(w%stm%ff)
          if (allocated(w%stm%lpc(1)%y)) deallocate(w%stm%lpc(1)%y)
          w%okfile = okfile_default(isys,"slab","dat")
          w%okfile = w%okfile(1:len(w%okfile)-4) // "_stm.dat"
          w%stm%pngfile = w%okfile(1:len(w%okfile)-4) // ".png"
          ! (a file chosen for the system before is not for this one)
          w%okfile_set = .false.
          w%stm%pngset = .false.
       end if
       ! the reference field, if the field is gone
       if (.not.w%stm%fref%ok(sys(isys))) call w%stm%fref%set(sys(isys),sys(isys)%iref)
    end if

    okset = .false.
    stale = .false.
    hasimg = .false.
    lstale = .false.
    haslin = .false.
    okimg = .false.
    if (goodsys) then
       ! the system, and what waits for Calculate
       call draw_system()

       ! the field
       call iw_separatortext("Field",w%stm%sec(stm_sec_field))
       if (w%stm%sec(stm_sec_field)%open) then
          call iw_text("Field",alignframe=.true.)
          ifield = w%stm%fref%id
          if (iw_field_combo("##stmfield",isys,ifield,width=iw_calcwidth(30,1),&
             nonestr="<field not available>",sameline=.true.)) call w%stm%fref%set(sys(isys),ifield)
          call iw_tooltip("Field the image is made from: the local density of states of the slab&
             & around the Fermi level (the electron density gives a reasonable image too)",ttshown)
       end if

       ! the mode and the face
       call draw_mode()

       ! how the image is drawn
       call iw_separatortext("Image",w%stm%sec(stm_sec_image),hasmore=.true.)
       if (w%stm%sec(stm_sec_image)%open) call draw_image_options()

       ! the slab as STM sees it with this form and, if it is not the
       ! one the image was calculated for, the image again (only what
       ! takes no time; the rest waits for Calculate)
       call stm_form_setup(w%stm,isys,opts,fr,errset)
       okset = (len_trim(errset) == 0)
       if (okset) then
          key = stm_image_key(w%stm,isys,opts,fr)
          stale = .not.allocated(w%stm%ff)
          if (.not.stale) stale = any(key /= w%stm%key)
          live = .false.
          if (stale .and. .not.are_threads_running()) then
             live = (opts%iscur .and. fr%isgrid)
             if (.not.live) live = stm_cheap(isys,opts,product(fr%np),.not.mdown)
          end if
          if (live) then
             call stm_map(sys(isys),opts,fr,ff,nfail)
             call stm_store_image(w%stm,opts,fr,ff,nfail,key)
             w%errmsg = ""
             w%okmsg = ""
             stale = .false.
          end if
          hasimg = allocated(w%stm%ff)

          ! the profile along the line, if it is not that of this
          ! form and this line and it is cheap: also when the image
          ! waits for Calculate (the profile is not made from it, but
          ! there is no profile before there is an image). A profile
          ! that took a calculation stays while the image waits: it
          ! is that of the image, and the form may come back to it.
          ! While the line is moved with the mouse, the profile waits
          ! for the release of the button
          if (w%stm%line) then
             lkey = stm_line_key(w%stm,key)
             lstale = .not.allocated(w%stm%lpc(1)%y)
             if (.not.lstale) lstale = any(lkey /= w%stm%lkey)
             live = .false.
             if (lstale .and. hasimg .and. .not.w%stm%ldrag .and. .not.are_threads_running()) then
                live = stm_cheap(isys,opts,int(w%stm%lnn),.not.mdown)
                if (stale .and. allocated(w%stm%lpc(1)%y)) live = live .and. w%stm%lcheap
             end if
             if (live) then
                call stm_line(sys(isys),opts,fr,w%stm%lx0,w%stm%lx1,int(w%stm%lnn),fl,nfail)
                call stm_store_line(w%stm,isys,opts,fr,fl,nfail,lkey,.true.)
                w%errmsg = ""
                w%okmsg = ""
                lstale = .false.
             end if
             haslin = allocated(w%stm%lpc(1)%y)
          end if
          ! (what was said about the last image is not about this form;
          ! the note of a picture saved with the profile out of date stays)
          if (stale .or. (lstale .and. .not.w%stm%lstale0)) w%okmsg = ""
       end if
       hprof = iw_calcheight(prof_lines,0,.false.)

       ! the image takes the rest of the window, leaving room for
       ! what comes after it: the value under the mouse, the section
       ! of the profile, the notes, and the messages. The window grows
       ! to fit its content: the stretch of the image beyond its
       ! minimum height is elastic, not content to fit
       if (w%stm%sec(stm_sec_image)%open) then
          if (okset) call iw_text("Vacuum along " // laxis(fr%ix) // ", surface at " // laxis(fr%ix) //&
             " = " // string(fr%rsurf - floor(fr%rsurf),'f',decimal=4) // ", " // string(fr%np(1)) //&
             " x " // string(fr%np(2)) // " points",disabled=.true.)
          if (hasimg) then
             nline = 1
             if (w%stm%nfail > 0) nline = nline + 1
             if (haslin .and. w%stm%lnfail > 0) nline = nline + 1
             if (len_trim(w%errmsg) > 0 .or. len_trim(w%okmsg) > 0) nline = nline + 1
             npad = 0
             if (w%stm%sec(stm_sec_line)%open) npad = merge(2,1,w%stm%line)
             hres = iw_calcheight(npad,nline,.true.) + g%Style%ItemSpacing%y + iw_separatortext_height()
             if (w%stm%sec(stm_sec_line)%open .and. haslin) hres = hres + hprof + g%Style%ItemSpacing%y
             himg = iw_calcheight(img_minlines,0,.false.)
             call igGetContentRegionAvail(sz0)
             sz0%y = max(sz0%y - hres,himg)
             w%heightslack = sz0%y - himg
             call update_frame(refit)
             call update_texture()
             call draw_image(sz0,refit,.false.,drawn)
             ! (a plot scrolled out of view is not drawn: the fit waits for it)
             w%stm%refit = refit .and. .not.drawn
             ! (the picture is that of an image of this form, as drawn here)
             okimg = drawn .and. .not.stale .and. w%smap%tex /= 0 .and. all(w%smap%szmap > 0._c_float)
          elseif (okset .and. are_threads_running()) then
             call iw_text("Waiting for the initialization threads to finish",disabled=.true.)
          elseif (okset) then
             call iw_text("Press Calculate to make the image",disabled=.true.)
          end if
       end if

       ! the line scan
       call iw_separatortext("Profile",w%stm%sec(stm_sec_line))
       if (w%stm%sec(stm_sec_line)%open) call draw_profile()

       ! the notes, what is wrong with the system, and the messages
       if (hasimg .and. w%stm%nfail > 0) &
          call iw_text("Current not reached over " // string(w%stm%nfail) // " of the " //&
             string(size(w%stm%ff)) // " points (gray)",danger=.true.,wrap=.true.)
       if (haslin .and. w%stm%lnfail > 0) &
          call iw_text("Current not reached over " // string(w%stm%lnfail) // " of the " //&
             string(size(w%stm%lpc(1)%y)) // " points of the line",danger=.true.,wrap=.true.)
       if (.not.okset) call iw_text(errset,danger=.true.,wrap=.true.)
       if (len_trim(w%errmsg) > 0) then
          call iw_text(w%errmsg,danger=.true.,wrap=.true.)
       elseif (len_trim(w%okmsg) > 0) then
          call iw_text(w%okmsg,wrap=.true.)
       end if

       ! the files, with the name chosen in the dialog
       if (w%okfile_set) call write_files()

       ! the picture of the image, in the file chosen in the dialog
       if (w%stm%pngset) call export_image()
    end if
    w%okfile_set = .false.
    w%stm%pngset = .false.
    w%stm%lstale0 = lstale
    ! (not with a button of the mouse down: what is out of date may
    ! be so only until the button is released)
    w%stm%inote = 0
    if (hasimg .and. .not.mdown) then
       if (stale) then
          w%stm%inote = 1
       elseif (lstale) then
          w%stm%inote = 2
       end if
    end if

    ! bottom row: calculate, write the files, save the picture, close
    okwrite = hasimg .and..not.stale .and..not.lstale
    call iw_setpos_bottomright(len("Calculate") + len("Write Files...") + len("Save Image...") + len("Close"),4)
    why = "the image and the profile are those of these settings"
    if (.not.goodsys) then
       why = why_nosys
    elseif (.not.okset) then
       why = errset
    elseif (.not.stale .and. lstale) then
       why = "the line is being moved"
    end if
    if (iw_button("Calculate##stmcalc",danger=.true.,disabled=.not.(okset .and. (stale .or. (lstale .and. .not.w%stm%ldrag))))) &
       call request_job()
    call iw_tooltip("Calculate the image and the profile along the line. They follow the form as it&
       & changes when that is quick; when it is not, they are calculated here (Esc cancels the&
       & calculation)",ttshown,whendisabled=.true.,why=why)
    whyw = "the image or the profile is not that of these settings (press Calculate)"
    if (.not.hasimg) whyw = "there is no image yet (press Calculate)"
    if (iw_button("Write Files...##stmwrite",sameline=.true.,disabled=.not.okwrite)) &
       idum = stack_create_window(wintype_dialog,.true.,wpurp_dialog_savestmfiles,idparent=w%id,orraise=-1)
    call iw_tooltip("Write the image to a data file, with a gnuplot script that plots it, and the&
       & profile along the line to another data file",ttshown,whendisabled=.true.,why=whyw)
    whyi = "the image of these settings is not drawn in the window"
    if (.not.hasimg) whyi = "there is no image yet (press Calculate)"
    if (iw_button("Save Image...##stmsave",sameline=.true.,disabled=.not.okimg)) &
       idum = stack_create_window(wintype_dialog,.true.,wpurp_dialog_savemapfile,idparent=w%id,orraise=-1)
    call iw_tooltip("Save the image as it is drawn in the window, with the atoms and the line of the&
       & scan if they are shown, to a PNG image file",ttshown,whendisabled=.true.,why=whyi)
    if (iw_button("Close",sameline=.true.)) doquit = .true.

    ! exit if focused and received the close keybinding
    if (iw_close_event(w%focused(),okcloses=.false.)) doquit = .true.

    ! quit = close the window
    if (doquit) call w%end()

  contains

    !> The line of the system, with the note of what waits for
    !> Calculate (as the last frame left it) after its name: at the
    !> top, where it is seen, and in a line that is always there, so
    !> that nothing moves when the note comes and goes. The name is cut
    !> short if the two do not fit in the line.
    subroutine draw_system()
      use utils, only: iw_textwidth, pair_gap
      character(len=:), allocatable :: name, note
      real(c_float) :: wfree
      type(ImVec2) :: sz
      integer :: n, n0

      ! (the number of the system is not cut)
      n0 = len(string(isys)) + 2
      name = string(isys) // ": " // trim(sysc(isys)%seed%name)
      note = ""
      if (w%stm%inote == 1) then
         note = "Press Calculate to update the image"
      elseif (w%stm%inote == 2) then
         note = "Press Calculate to update the profile"
      end if
      if (len(note) > 0) then
         call igGetContentRegionAvail(sz)
         wfree = sz%x - iw_textwidth("System") - g%Style%ItemSpacing%x - iw_calcwidth(pair_gap,0) -&
            iw_textwidth(note)
         if (iw_textwidth(name) > wfree) then
            n = len(name) - 1
            do while (n > n0)
               ! (not in the middle of a UTF-8 character)
               if (iand(ichar(name(n+1:n+1)),192) /= 128) then
                  if (iw_textwidth(name(1:n) // "...") <= wfree) exit
               end if
               n = n - 1
            end do
            if (n + 3 < len(name)) name = name(1:n) // "..."
         end if
      end if
      call iw_text("System",highlight=.true.)
      call iw_text(name,sameline=.true.)
      if (len(note) > 0) call iw_text(note,danger=.true.,gap=.true.)

    end subroutine draw_system

    !> The Mode section: constant current or constant height, the
    !> value of each, and the face of the slab. More: the reference of
    !> the heights of the constant-current image.
    subroutine draw_mode()
      logical :: was

      call iw_separatortext("Mode",w%stm%sec(stm_sec_mode),hasmore=(w%stm%imode == 0))
      if (.not.w%stm%sec(stm_sec_mode)%open) return

      call iw_text("Mode",alignframe=.true.)
      call iw_combo_simple("##stmmode","Constant current" // c_null_char // "Constant height" // c_null_char,&
         w%stm%imode,sameline=.true.,changed=ch)
      ! (a fixed range of colors is in the units of the other mode)
      if (ch) w%stm%crange = .false.
      call iw_tooltip("Constant current: the tip follows the surface on which the field has a given&
         & value, and the image is its height. Constant height: the tip stays on a plane over the&
         & surface, and the image is the value of the field on it",ttshown)
      call iw_text("Face",alignframe=.true.,gap=.true.)
      call iw_combo_simple("##stmface","Upper" // c_null_char // "Lower" // c_null_char,w%stm%iface,&
         sameline=.true.)
      call iw_tooltip("Face of the slab the tip scans: the upper one (the vacuum is over it along the&
         & vacuum axis) or the lower one. The image is drawn as seen from the vacuum of the face",ttshown)

      if (w%stm%imode == 0) then
         call iw_text("Current (a.u.)",alignframe=.true.)
         ch = iw_dragfloat_real8("##stmrcur",x1=w%stm%rcur,speed=0.01d0*max(w%stm%rcur,1d-8),min=rcur_min,&
            sig=4,sameline=.true.)
         w%stm%rcur = max(w%stm%rcur,rcur_min)
         call iw_tooltip("Value of the field the tip follows (the tunneling current is proportional to&
            & the local density of states at the tip): the tip comes down from the middle of the vacuum&
            & until it finds it (ctrl+click to type a value, e.g. 1e-4)",ttshown)
         if (w%stm%sec(stm_sec_mode)%more) then
            was = w%stm%autotop
            ch = iw_checkbox("Heights from the surface##stmautotop",w%stm%autotop,labelleft=.true.)
            call iw_tooltip("Measure the heights from the last atom of the face (for instance, an atom&
               & of an adsorbed molecule), or from a given coordinate along the vacuum axis",ttshown)
            if (.not.w%stm%autotop) then
               ! it starts at the surface of the last image
               if (was .and. allocated(w%stm%ff)) w%stm%rtop = w%stm%fr%rsurf - floor(w%stm%fr%rsurf)
               call iw_text("Reference (frac)",alignframe=.true.,gap=.true.)
               ch = iw_dragfloat_real8("##stmrtop",x1=w%stm%rtop,speed=0.001d0,decimal=4,sameline=.true.)
               call iw_tooltip("Coordinate along the vacuum axis the heights are measured from&
                  & (crystallographic)",ttshown)
            end if
         end if
      else
         call iw_text("Height (Å)",alignframe=.true.)
         ch = iw_dragfloat_real8("##stmhei",x1=w%stm%hei,speed=0.01d0,scale=bohrtoa,decimal=3,sameline=.true.)
         call iw_tooltip("Height of the plane of the tip over the last atom of the face",ttshown)
      end if

    end subroutine draw_mode

    !> The options of the Image section: the cells drawn, the
    !> colormap, and whether the atoms of the face are drawn over the
    !> image. More: the number of points, which atoms are drawn and
    !> their size, and a fixed range of values for the colors.
    subroutine draw_image_options()
      logical :: was
      real*8 :: smin, smax

      call iw_text("Cells",alignframe=.true.)
      ch = iw_inputint("##stmnx1",w%stm%nx(1),width=4,sameline=.true.)
      call iw_tooltip("Number of cells drawn (and written to the files) along the first in-plane&
         & axis",ttshown)
      call iw_text("x",alignframe=.true.,sameline=.true.)
      ch = iw_inputint("##stmnx2",w%stm%nx(2),width=4,sameline=.true.)
      call iw_tooltip("Number of cells drawn (and written to the files) along the second in-plane&
         & axis",ttshown)
      w%stm%nx = max(min(w%stm%nx,ncell_max),1)
      call iw_text("Colormap",alignframe=.true.,gap=.true.)
      call iw_combo_simple("##stmcmap",iw_cmap_optstr,w%stm%icmap,startsatone=.true.,sameline=.true.)
      call iw_tooltip("Colormap of the image",ttshown)
      ch = iw_checkbox("Atoms##stmatoms",w%stm%atoms,gap=.true.,labelleft=.true.)
      call iw_tooltip("Draw the atoms of the face over the image, as circles in the colors of the&
         & elements. The atom under the mouse is named in the line after the image",ttshown)
      if (.not.w%stm%sec(stm_sec_image)%more) return

      ! more: the points (those of the last image, if they are not given)
      if (w%stm%autonp .and. allocated(w%stm%ff)) w%stm%np = max(min(w%stm%fr%np,npts_max),npts_min)
      call iw_text("Points",alignframe=.true.)
      if (w%stm%autonp) call igBeginDisabled(.true._c_bool)
      ch = iw_inputint("##stmnp1",w%stm%np(1),width=6,sameline=.true.,notlive=.true.)
      call iw_tooltip("Number of points along the first in-plane axis (" // string(npts_min) // " to " //&
         string(npts_max) // ")",ttshown,whendisabled=.true.)
      call iw_text("x",alignframe=.true.,sameline=.true.)
      ch = iw_inputint("##stmnp2",w%stm%np(2),width=6,sameline=.true.,notlive=.true.)
      call iw_tooltip("Number of points along the second in-plane axis (" // string(npts_min) // " to " //&
         string(npts_max) // ")",ttshown,whendisabled=.true.)
      if (w%stm%autonp) call igEndDisabled()
      w%stm%np = max(min(w%stm%np,npts_max),npts_min)
      ch = iw_checkbox("Automatic##stmautonp",w%stm%autonp,gap=.true.,labelleft=.true.)
      call iw_tooltip("Use the nodes of the grid of the field (51 points along each axis if the field&
         & is not on a grid)",ttshown)

      ! more: the atoms drawn over the image
      if (w%stm%atoms) then
         call iw_text("Atom depth (Å)",alignframe=.true.)
         ch = iw_dragfloat_real8("##stmadepth",x1=w%stm%adepth,speed=0.01d0,min=0d0,&
            max=adepth_max*bohrtoa,scale=bohrtoa,decimal=2,sameline=.true.,&
            flags=ImGuiSliderFlags_AlwaysClamp)
         w%stm%adepth = max(min(w%stm%adepth,adepth_max),0d0)
         call iw_tooltip("Draw the atoms that are at most this far under the last atom of the face,&
            & along the vacuum axis",ttshown)
         call iw_text("Atom size",alignframe=.true.,gap=.true.)
         ch = iw_dragfloat_realc("##stmascale",x1=w%stm%ascale,speed=0.01_c_float,min=ascale_min,&
            max=ascale_max,decimal=2,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
         call iw_tooltip("Radius of the circles of the atoms, relative to their covalent radii",ttshown)
      end if

      ! more: the range of the colors; general format, and a drag
      ! proportional to the value (the field in the vacuum is small)
      was = w%stm%crange
      ch = iw_checkbox("Fixed range##stmcrange",w%stm%crange,labelleft=.true.)
      call iw_tooltip("Colors for a fixed range of values (or the range of the values of the&
         & image)",ttshown)
      if (.not.w%stm%crange) return
      ! it starts at the range of the image
      if (.not.was .and. allocated(w%stm%ff)) then
         w%stm%cmin = w%stm%fmin
         w%stm%cmax = w%stm%fmax
      end if
      smin = abs(w%stm%cmin)
      if (smin == 0d0) smin = abs(w%stm%cmax)
      smax = abs(w%stm%cmax)
      if (smax == 0d0) smax = abs(w%stm%cmin)
      call iw_text("Min",alignframe=.true.,gap=.true.)
      ch = iw_dragfloat_real8("##stmcmin",x1=w%stm%cmin,speed=0.01d0*max(smin,1d-6),sig=4,sameline=.true.)
      call iw_tooltip("The value of the first color (ctrl+click to type a value, e.g. 1e-6)",ttshown)
      call iw_text("Max",alignframe=.true.,gap=.true.)
      ch = iw_dragfloat_real8("##stmcmax",x1=w%stm%cmax,speed=0.01d0*max(smax,1d-6),sig=4,sameline=.true.)
      call iw_tooltip("The value of the last color (ctrl+click to type a value, e.g. 1e-6)",ttshown)

    end subroutine draw_image_options

    !> The frame of the plot of the image: am, the plot coordinates
    !> (Å) of the two in-plane lattice vectors. The image is drawn as
    !> the tip sees it, from the vacuum of the face: the first plot
    !> axis is along the first in-plane lattice vector, and the second
    !> one is turned so that the two and the direction to the vacuum
    !> are right-handed. refit = the region drawn is not the one last
    !> plotted, or the plot has not been drawn since it changed (the
    !> plot fits its axes to it again).
    subroutine update_frame(refit)
      use tools_math, only: cross
      logical, intent(out) :: refit

      real*8 :: xx(3), xc(3), vsgn, region(2,4)
      integer :: k

      associate(sfr => w%stm%fr)
        vsgn = sign(1d0,sfr%dir * dot_product(cross(sfr%e(:,1),sfr%e(:,2)),sys(isys)%c%m_x2c(:,sfr%ix)))
        do k = 1, 2
           xx = 0d0
           xx(sfr%ip(k)) = 1d0
           xc = sys(isys)%c%x2c(xx)
           am(1,k) = dot_product(xc,sfr%e(:,1)) * bohrtoa
           am(2,k) = vsgn * dot_product(xc,sfr%e(:,2)) * bohrtoa
        end do
      end associate

      ! the corners of the image
      region(:,1) = 0d0
      region(:,2) = am(:,1) * w%stm%nx(1)
      region(:,3) = am(:,1) * w%stm%nx(1) + am(:,2) * w%stm%nx(2)
      region(:,4) = am(:,2) * w%stm%nx(2)
      refit = any(abs(region - w%stm%region) > 1d-10)
      if (refit) w%stm%region = region
      refit = refit .or. w%stm%refit

    end subroutine update_frame

    !> The texture of the image, one texel per point, made again if
    !> the image, the colormap, or the range of the colors are not
    !> those it was made from, and the range of the colors in tmin,
    !> tmax of the smap. The texture repeats, as the image does.
    subroutine update_texture()
      use interfaces_opengl3
      use utils, only: iw_colormap_lut
      use ieee_arithmetic, only: ieee_is_finite
      integer*8 :: keytex(4)
      integer :: i, j, k, n1, n2
      integer(c_int), target :: maxtex
      real(c_float) :: lut(3,nlut), rgb(3)
      real*8 :: tmin, tmax
      character(kind=c_char), allocatable, target :: pix(:)

      keytex(1) = w%stm%icmap
      keytex(2) = merge(1_8,0_8,w%stm%crange)
      keytex(3) = 0
      keytex(4) = 0
      if (w%stm%crange) then
         keytex(3) = transfer(w%stm%cmin,keytex(3))
         keytex(4) = transfer(w%stm%cmax,keytex(4))
      end if
      if (allocated(w%stm%keytex) .and. w%smap%tex /= 0) then
         if (all(w%stm%keytex == keytex)) return
      end if
      w%stm%keytex = keytex

      ! the range of the colors
      if (w%stm%crange) then
         tmin = w%stm%cmin
         tmax = w%stm%cmax
      else
         tmin = w%stm%fmin
         tmax = w%stm%fmax
      end if
      if (.not.(tmax > tmin)) tmax = tmin + max(1d-6 * abs(tmin),1d-12)
      w%smap%tmin = tmin
      w%smap%tmax = tmax

      ! the image fits in a texture
      n1 = size(w%stm%ff,1)
      n2 = size(w%stm%ff,2)
      maxtex = 0
      call glGetIntegerv(GL_MAX_TEXTURE_SIZE,c_loc(maxtex))
      if (max(n1,n2) > maxtex) then
         call w%plane_free_texture()
         return
      end if

      ! the colors, as RGBA bytes (the first in-plane axis runs
      ! fastest, along the width of the texture)
      call iw_colormap_lut(w%stm%icmap,lut)
      allocate(pix(4*n1*n2))
      k = 0
      do j = 1, n2
         do i = 1, n1
            k = k + 1
            if (ieee_is_finite(w%stm%ff(i,j))) then
               rgb = lut(:,1 + nint(min(max((w%stm%ff(i,j) - tmin) / (tmax - tmin),0d0),1d0) * (nlut-1)))
            else
               rgb = rgb_notfound
            end if
            pix(4*k-3) = char(nint(rgb(1) * 255))
            pix(4*k-2) = char(nint(rgb(2) * 255))
            pix(4*k-1) = char(nint(rgb(3) * 255))
            pix(4*k) = char(255)
         end do
      end do

      ! upload
      if (w%smap%tex == 0) call glGenTextures(1,c_loc(w%smap%tex))
      call glBindTexture(GL_TEXTURE_2D,w%smap%tex)
      call glPixelStorei(GL_UNPACK_ALIGNMENT,1)
      call glTexImage2D(GL_TEXTURE_2D,0,GL_RGBA,int(n1,c_int),int(n2,c_int),0,GL_RGBA,&
         GL_UNSIGNED_BYTE,c_loc(pix))
      call glTexParameteri(GL_TEXTURE_2D,GL_TEXTURE_MIN_FILTER,GL_LINEAR)
      call glTexParameteri(GL_TEXTURE_2D,GL_TEXTURE_MAG_FILTER,GL_LINEAR)
      call glTexParameteri(GL_TEXTURE_2D,GL_TEXTURE_WRAP_S,GL_REPEAT)
      call glTexParameteri(GL_TEXTURE_2D,GL_TEXTURE_WRAP_T,GL_REPEAT)
      call glBindTexture(GL_TEXTURE_2D,0)

    end subroutine update_texture

    !> The image (size sz), with the atoms of the face and the line of
    !> the scan over it and the color bar on its right, and the value
    !> and the atom under the mouse in the line after it. If refit,
    !> fit the axes to the image. If forprint, draw it for
    !> export_image: with the axes as last shown in the window, and
    !> nothing that answers to the mouse. drawn = the plot was drawn
    !> (it is not if it is out of view).
    subroutine draw_image(sz,refit,forprint,drawn)
      use utils, only: iw_colormap_id
      use ieee_arithmetic, only: ieee_is_finite
      type(ImVec2), intent(in) :: sz
      logical, intent(in) :: refit, forprint
      logical, intent(out), optional :: drawn

      character(kind=c_char,len=:), allocatable, target :: str1, str2, str3
      character(len=:), allocatable :: sval
      integer :: j, i1, i2, n1, n2, hatom
      integer(c_int) :: flags
      real(c_double) :: xmin, xmax, ymin, ymax, mu, mv
      real(c_float) :: px(4), py(4), wbar, o1, o2, u1, u2
      real*8 :: det, xf(2), val
      logical :: hover
      type(ImVec2) :: pmin, pmax, szp
      type(c_ptr) :: dl

      n1 = size(w%stm%ff,1)
      n2 = size(w%stm%ff,2)
      hover = .false.
      hatom = 0

      ! the plot leaves room for the color bar on its right
      wbar = iw_calcwidth(10,0)
      szp = sz
      szp%x = max(sz%x - wbar,iw_calcwidth(20,0))

      str1 = "##stmimage" // c_null_char
      flags = ior(ImPlotFlags_NoTitle,ImPlotFlags_Equal)
      flags = ior(flags,ImPlotFlags_NoLegend)
      if (forprint) then
         flags = ior(flags,ImPlotFlags_NoInputs)
      else
         flags = ior(flags,ImPlotFlags_Crosshairs)
      end if
      ! (the size of what is drawn: the plot has a minimum width)
      w%smap%szmap = (/szp%x + wbar,sz%y/)
      if (present(drawn)) drawn = .false.
      if (ipBeginPlot(c_loc(str1),szp,flags)) then
         if (present(drawn)) drawn = .true.
         str2 = "x (Å)" // c_null_char
         str3 = "y (Å)" // c_null_char
         call ipSetupAxes(c_loc(str2),c_loc(str3),ImPlotAxisFlags_None,ImPlotAxisFlags_None)
         if (forprint) then
            call ipSetupAxisLimits(ImAxis_X1,w%smap%lims(1),w%smap%lims(2),ImPlotCond_Always)
            call ipSetupAxisLimits(ImAxis_Y1,w%smap%lims(3),w%smap%lims(4),ImPlotCond_Always)
         elseif (refit) then
            call ipSetupAxisLimits(ImAxis_X1,minval(w%stm%region(1,:)),maxval(w%stm%region(1,:)),&
               ImPlotCond_Always)
            call ipSetupAxisLimits(ImAxis_Y1,minval(w%stm%region(2,:)),maxval(w%stm%region(2,:)),&
               ImPlotCond_Always)
         end if

         ! the texture on the cells, inside the plot; the texels are
         ! centered on the points, and the texture repeats with the cell
         call ipGetPlotCurrentLimits(xmin,xmax,ymin,ymax)
         if (.not.forprint) w%smap%lims = (/xmin,xmax,ymin,ymax/)
         call ipPlotToPixels(xmin,ymin,ImAxis_X1,ImAxis_Y1,px(1),py(1))
         call ipPlotToPixels(xmax,ymax,ImAxis_X1,ImAxis_Y1,px(2),py(2))
         pmin%x = min(px(1),px(2))
         pmin%y = min(py(1),py(2))
         pmax%x = max(px(1),px(2))
         pmax%y = max(py(1),py(2))
         if (w%smap%tex /= 0) then
            dl = igGetWindowDrawList()
            call ImDrawList_PushClipRect(dl,pmin,pmax,.true._c_bool)
            do j = 1, 4
               call ipPlotToPixels(w%stm%region(1,j),w%stm%region(2,j),ImAxis_X1,ImAxis_Y1,px(j),py(j))
            end do
            o1 = 0.5_c_float / n1
            o2 = 0.5_c_float / n2
            u1 = o1 + real(w%stm%nx(1),c_float)
            u2 = o2 + real(w%stm%nx(2),c_float)
            call ImDrawList_AddImageQuad(dl,int(w%smap%tex,c_intptr_t),&
               ImVec2(px(1),py(1)),ImVec2(px(2),py(2)),ImVec2(px(3),py(3)),ImVec2(px(4),py(4)),&
               ImVec2(o1,o2),ImVec2(u1,o2),ImVec2(u1,u2),ImVec2(o1,u2),-1_c_int)
            call ImDrawList_PopClipRect(dl)
         end if

         ! the atoms of the face, and the line of the scan over them
         if (w%stm%atoms) call draw_atoms(pmin,pmax,hatom)
         if (w%stm%line) call draw_scan_line(pmin,pmax,forprint)

         ! the point under the mouse: its coordinates along the
         ! in-plane axes, and the value at the nearest point of the
         ! image
         if (.not.forprint .and. ipIsPlotHovered()) then
            call ipGetPlotMousePos(mu,mv)
            det = am(1,1) * am(2,2) - am(1,2) * am(2,1)
            if (abs(det) > 1d-12) then
               xf(1) = (am(2,2) * mu - am(1,2) * mv) / det
               xf(2) = (am(1,1) * mv - am(2,1) * mu) / det
               hover = all(xf >= 0d0) .and. xf(1) <= w%stm%nx(1) .and. xf(2) <= w%stm%nx(2)
            end if
         end if
         call ipEndPlot()
      end if

      ! the color bar
      call igSameLine(0._c_float,-1._c_float)
      str1 = "##stmcbar" // c_null_char
      str2 = "%.3g" // c_null_char
      call ipColormapScale(c_loc(str1),w%smap%tmin,w%smap%tmax,ImVec2(wbar,szp%y),c_loc(str2),&
         iw_colormap_id(w%stm%icmap))
      if (forprint) return
      if (w%stm%iscur) then
         call iw_tooltip("Colors of the image: the height of the tip (Å)",ttshown)
      else
         call iw_tooltip("Colors of the image: the value of the field (a.u.)",ttshown)
      end if
      if (w%smap%tex == 0) call iw_text("The image has too many points to be drawn",danger=.true.)

      ! the value under the mouse
      if (hover) then
         i1 = modulo(nint(xf(1) * n1),n1) + 1
         i2 = modulo(nint(xf(2) * n2),n2) + 1
         val = w%stm%ff(i1,i2)
         if (.not.ieee_is_finite(val)) then
            sval = "current not found"
         elseif (w%stm%iscur) then
            sval = "height = " // string(val,'f',decimal=4) // " Å"
         else
            sval = "field = " // string(val,'e',decimal=4)
         end if
         if (hatom > 0) &
            sval = sval // ", atom " // string(hatom) // " (" //&
            trim(sys(isys)%c%spc(sys(isys)%c%atcel(hatom)%is)%name) // ")"
         call iw_text(laxis(w%stm%fr%ip(1)) // " = " // string(xf(1),'f',decimal=4) // ", " //&
            laxis(w%stm%fr%ip(2)) // " = " // string(xf(2),'f',decimal=4) // ", " // sval)
      else
         call iw_text("Move the mouse over the image to read its values",disabled=.true.)
      end if

    end subroutine draw_image

    !> The atoms of the face over the image, inside the plot (whose
    !> area is from pmin to pmax, pixels): those at most adepth under
    !> the last atom of the face, in each of the cells of the image,
    !> as circles in the color of the element with the radius of the
    !> form, the deepest under the others. If there are more than
    !> ncirc_max circles on the plot, the deepest are left out.
    !> Returns the atom under the mouse (its index in the complete
    !> list) in hatom, or zero.
    subroutine draw_atoms(pmin,pmax,hatom)
      use gui_main, only: ColorElement, ColorBlack, ColorWhite, lumweights
      use tools, only: mergesort
      use param, only: atmcov, maxzat0
      type(ImVec2), intent(in) :: pmin, pmax
      integer, intent(out) :: hatom

      integer :: i, j, k, m, n, nc, ncmax, iz
      integer, allocatable :: idx(:)
      integer(c_int), allocatable :: ccol(:,:)
      real*8, allocatable :: dep(:)
      real(c_float), allocatable :: cpos(:,:)
      real*8 :: d, xf(2), xp(2), p0(2), pp(2), q(2), rad
      real(c_float) :: px(3), py(3), rgb(3)
      integer(c_int) :: cfill, cline
      logical :: hov
      type(ImVec2) :: mouse
      type(c_ptr) :: dl

      ! an atom this close to a side of the cell (cryst.) is on it
      real*8, parameter :: eps = 1d-5

      hatom = 0
      nc = 0
      associate(c => sys(isys)%c, sfr => w%stm%fr)
        ! the atoms: their depth under the last atom of the face (zero
        ! for that atom and its lattice images), the last ones first
        n = 0
        allocate(idx(c%ncel),dep(c%ncel))
        do i = 1, c%ncel
           d = sfr%dir * (sfr%rsurf - c%atcel(i)%x(sfr%ix))
           dep(i) = (d - floor(d + eps)) * sfr%axlen
           if (dep(i) <= w%stm%adepth + eps) then
              n = n + 1
              idx(n) = i
           end if
        end do
        if (n == 0) return
        call mergesort(dep,idx,1,n)

        ! from the coordinates of the plot (Å) to pixels: the origin,
        ! and the pixels per Å along each axis (the same but for the
        ! sign: the axes of the plot have the same scale)
        call ipPlotToPixels(0._c_double,0._c_double,ImAxis_X1,ImAxis_Y1,px(1),py(1))
        call ipPlotToPixels(1._c_double,0._c_double,ImAxis_X1,ImAxis_Y1,px(2),py(2))
        call ipPlotToPixels(0._c_double,1._c_double,ImAxis_X1,ImAxis_Y1,px(3),py(3))
        p0 = real((/px(1),py(1)/),8)
        pp = real((/px(2) - px(1),py(3) - py(1)/),8)

        ! the mouse, if it is on the plot
        hov = ipIsPlotHovered()
        if (hov) call igGetMousePos(mouse)

        ! the circles on the plot (center, radius, colors of the disc
        ! and its outline), in each cell and on the far sides of the
        ! last ones: an atom on a side of the cell is on both sides
        ncmax = min(ncirc_max,n * product(w%stm%nx + 1))
        allocate(cpos(3,ncmax),ccol(2,ncmax))
        atoms: do m = 1, n
           i = idx(m)
           iz = min(max(c%spc(c%atcel(i)%is)%z,0),maxzat0)
           rad = w%stm%ascale * atmcov(iz) * bohrtoa * abs(pp(1))
           if (.not.(rad >= atom_rmin .and. rad <= atom_rmax)) cycle
           rgb = ColorElement(:,iz)
           cfill = igGetColorU32_Vec4(ImVec4(rgb(1),rgb(2),rgb(3),1._c_float))
           if (dot_product(lumweights,rgb) > 0.5_c_float) then
              cline = igGetColorU32_Vec4(ColorBlack)
           else
              cline = igGetColorU32_Vec4(ColorWhite)
           end if
           xf = c%atcel(i)%x(sfr%ip)
           xf = xf - floor(xf + eps)
           do k = 0, w%stm%nx(2)
              if (xf(2) + k > w%stm%nx(2) + eps) cycle
              do j = 0, w%stm%nx(1)
                 if (xf(1) + j > w%stm%nx(1) + eps) cycle
                 xp = matmul(am,xf + real((/j,k/),8))
                 q = p0 + xp * pp
                 if (.not.(q(1) + rad >= pmin%x .and. q(1) - rad <= pmax%x)) cycle
                 if (.not.(q(2) + rad >= pmin%y .and. q(2) - rad <= pmax%y)) cycle
                 if (nc == ncmax) exit atoms
                 nc = nc + 1
                 cpos(:,nc) = real((/q(1),q(2),rad/),c_float)
                 ccol(:,nc) = (/cfill,cline/)
                 ! (the first circle the mouse is on is over the others)
                 if (hov .and. hatom == 0) then
                    if ((mouse%x - q(1))**2 + (mouse%y - q(2))**2 <= rad**2) hatom = i
                 end if
              end do
           end do
        end do atoms
      end associate

      ! the deepest first
      dl = igGetWindowDrawList()
      call ImDrawList_PushClipRect(dl,pmin,pmax,.true._c_bool)
      do m = nc, 1, -1
         call ImDrawList_AddCircleFilled(dl,ImVec2(cpos(1,m),cpos(2,m)),cpos(3,m),ccol(1,m),0_c_int)
         if (cpos(3,m) >= atom_rline) &
            call ImDrawList_AddCircle(dl,ImVec2(cpos(1,m),cpos(2,m)),cpos(3,m),ccol(2,m),0_c_int,1._c_float)
      end do
      call ImDrawList_PopClipRect(dl)

    end subroutine draw_atoms

    !> The line of the scan on the image, inside the plot (whose area
    !> is from pmin to pmax, pixels): the line, outlined so that it
    !> shows on any color, and its two ends, which can be dragged
    !> (not if forprint: they are only drawn).
    subroutine draw_scan_line(pmin,pmax,forprint)
      type(ImVec2), intent(in) :: pmin, pmax
      logical, intent(in) :: forprint

      integer :: k
      integer(c_int) :: cin, cout
      real(c_double) :: u(2), v(2)
      real(c_float) :: px(2), py(2)
      real*8 :: det, xp(2)
      type(c_ptr) :: dl

      det = am(1,1) * am(2,2) - am(1,2) * am(2,1)
      if (abs(det) < 1d-12) return

      ! the ends, in the coordinates of the plot
      xp = matmul(am,w%stm%lx0)
      u(1) = xp(1)
      v(1) = xp(2)
      xp = matmul(am,w%stm%lx1)
      u(2) = xp(1)
      v(2) = xp(2)

      ! the line
      cin = igGetColorU32_Vec4(ImVec4(1._c_float,1._c_float,1._c_float,1._c_float))
      cout = igGetColorU32_Vec4(ImVec4(0._c_float,0._c_float,0._c_float,1._c_float))
      do k = 1, 2
         call ipPlotToPixels(u(k),v(k),ImAxis_X1,ImAxis_Y1,px(k),py(k))
      end do
      dl = igGetWindowDrawList()
      call ImDrawList_PushClipRect(dl,pmin,pmax,.true._c_bool)
      call ImDrawList_AddLine(dl,ImVec2(px(1),py(1)),ImVec2(px(2),py(2)),cout,4._c_float)
      call ImDrawList_AddLine(dl,ImVec2(px(1),py(1)),ImVec2(px(2),py(2)),cin,2._c_float)
      do k = 1, 2
         call ImDrawList_AddCircleFilled(dl,ImVec2(px(k),py(k)),scan_endsize + 1.5_c_float,cout,0_c_int)
         if (forprint) call ImDrawList_AddCircleFilled(dl,ImVec2(px(k),py(k)),scan_endsize,cin,0_c_int)
      end do
      call ImDrawList_PopClipRect(dl)
      if (forprint) return

      ! the ends: a drag moves them
      do k = 1, 2
         if (logical(ipDragPoint(int(k,c_int),u(k),v(k),ImVec4(1._c_float,1._c_float,1._c_float,1._c_float),&
            scan_endsize,ImPlotDragToolFlags_NoFit))) then
            xp(1) = (am(2,2) * u(k) - am(1,2) * v(k)) / det
            xp(2) = (am(1,1) * v(k) - am(2,1) * u(k)) / det
            xp = max(min(xp,line_max),-line_max)
            if (k == 1) then
               w%stm%lx0 = xp
            else
               w%stm%lx1 = xp
            end if
            w%stm%ldrag = .true.
         end if
      end do

    end subroutine draw_scan_line

    !> The Profile section: whether the image is scanned along a line,
    !> the ends and the points of the line, and the plot of the
    !> profile along it.
    subroutine draw_profile()
      use utils, only: iw_plot_curves
      character(len=:), allocatable :: ylab

      ch = iw_checkbox("Line scan##stmline",w%stm%line,labelleft=.true.)
      call iw_tooltip("Scan the image along a line: the height of the tip (constant current) or the&
         & value of the field (constant height) on the points of the line, against the distance&
         & along it. The ends of the line can be dragged on the image",ttshown)
      if (.not.w%stm%line) return
      call iw_text("Points",alignframe=.true.,gap=.true.)
      ch = iw_inputint("##stmlnn",w%stm%lnn,width=6,sameline=.true.,notlive=.true.)
      call iw_tooltip("Number of points of the line (" // string(npts_min) // " to " //&
         string(npts_max) // ")",ttshown)
      w%stm%lnn = max(min(w%stm%lnn,npts_max),npts_min)

      call iw_text("Start",alignframe=.true.)
      ch = iw_dragfloat_real8("##stmlx0",x2=w%stm%lx0,speed=0.002d0,decimal=4,sameline=.true.)
      if (ch) w%stm%ldrag = .true.
      call iw_tooltip("First point of the line: its coordinates along the two in-plane axes&
         & (crystallographic)",ttshown)
      call iw_text("End",alignframe=.true.,gap=.true.)
      ch = iw_dragfloat_real8("##stmlx1",x2=w%stm%lx1,speed=0.002d0,decimal=4,sameline=.true.)
      if (ch) w%stm%ldrag = .true.
      call iw_tooltip("Last point of the line: its coordinates along the two in-plane axes&
         & (crystallographic)",ttshown)
      w%stm%lx0 = max(min(w%stm%lx0,line_max),-line_max)
      w%stm%lx1 = max(min(w%stm%lx1,line_max),-line_max)

      ! the profile
      if (.not.haslin) return
      if (w%stm%liscur) then
         ylab = "Height (Å)"
      else
         ylab = "Field (a.u.)"
      end if
      call iw_plot_curves("##stmprofile",w%stm%lpc,"Distance (Å)",ylab,-1._c_float,hprof,&
         w%stm%lrefit,yfit=w%stm%lyfit)

    end subroutine draw_profile

    !> Request the blocking job that calculates the image of this form
    !> and the profile along its line (run_stm).
    subroutine request_job()

      w%errmsg = ""
      w%okmsg = ""
      if (.not.w%request_block()) return
      w%stm%jsys = isys
      w%stm%jfield = w%stm%fref%id

    end subroutine request_job

    !> Write the image to the data file chosen in the dialog
    !> (w%okfile), with the cells of the form, and the gnuplot script
    !> that plots it, with the same name and the gnu extension. If
    !> there is a line scan, write its profile too, to the data file
    !> with the same name ending in _line.
    subroutine write_files()
      use stm, only: stm_write_map, stm_write_gnu, stm_write_line
      use utils, only: file_name_root, file_name_base
      use tools_io, only: uout, lower
      character(len=:), allocatable :: file, root, errmsg, lfile

      w%errmsg = ""
      w%okmsg = ""
      if (.not.(hasimg .and..not.stale)) then
         w%errmsg = "There is no image of this form to write"
         return
      end if
      ! (the line may have moved in this frame, after its profile was
      ! found to be that of the line)
      if (haslin) lstale = lstale .or. any(stm_line_key(w%stm,key) /= w%stm%lkey)
      if (lstale) then
         w%errmsg = "The profile is not that of this line (press Calculate): no file was written"
         return
      end if
      if (w%stm%nfail > 0) then
         w%errmsg = "The field does not reach the current over " // string(w%stm%nfail) // " of the " //&
            string(size(w%stm%ff)) // " points: no file was written"
         return
      end if
      if (haslin .and. w%stm%lnfail > 0) then
         w%errmsg = "The field does not reach the current over " // string(w%stm%lnfail) // " of the " //&
            string(size(w%stm%lpc(1)%y)) // " points of the line: no file was written"
         return
      end if
      file = trim(w%okfile)
      root = file_name_root(file)
      ! (whatever its case: some file systems do not tell them apart)
      if (lower(root // ".gnu") == lower(file)) then
         w%errmsg = "The data file cannot have the gnu extension: no file was written"
         return
      end if

      ! the options of the form are those of the image (it is not
      ! stale), with the cells of the form
      call stm_write_map(sys(isys),opts,w%stm%fr,w%stm%ff,file,errmsg)
      if (len_trim(errmsg) == 0) &
         call stm_write_gnu(sys(isys),opts,w%stm%fr,root // ".gnu",file_name_base(file),&
            file_name_base(root) // ".eps",errmsg)
      lfile = ""
      if (haslin .and. len_trim(errmsg) == 0) then
         lfile = root // "_line.dat"
         call stm_write_line(sys(isys),opts,w%stm%fr,w%stm%lx0,w%stm%lx1,w%stm%lpc(1)%y,lfile,errmsg)
      end if
      if (len_trim(errmsg) > 0) then
         w%errmsg = errmsg
         return
      end if
      w%okmsg = "Files written: " // file_name_base(file) // ", " // file_name_base(root) // ".gnu"
      write (uout,'("* STM image written to files: ",A,", ",A)') file, root // ".gnu"
      if (len(lfile) > 0) then
         w%okmsg = w%okmsg // ", " // file_name_base(lfile)
         write (uout,'("  Profile along the line written to file: ",A)') lfile
      end if
      write (uout,*)
      call okfile_save_dir(w%okfile)

    end subroutine write_files

    !> Save the image, as drawn in the window in this frame, to the PNG
    !> file chosen in the dialog (w%stm%pngfile), for a publication:
    !> drawn again in a separate ImGui context, black on white, at its
    !> size and with its axes in the window, and rendered into a
    !> framebuffer w%smap%imgscale times larger (print_image_start).
    subroutine export_image()
      use utils, only: file_name_base
      type(print_job) :: pj

      w%errmsg = ""
      w%okmsg = ""
      if (.not.okimg) then
         w%errmsg = "There is no image of this form to save"
         return
      end if
      call print_image_start(pj,w%smap%szmap,w%smap%imgscale)
      do while (print_image_next(pj))
         call draw_image(ImVec2(w%smap%szmap(1),w%smap%szmap(2)),.false.,.true.)
      end do
      call print_image_finish(pj,w%stm%pngfile,"STM",w%errmsg)
      ! (the name only, as for the other files: the note is one line)
      if (len_trim(w%errmsg) == 0) w%okmsg = "Image written: " // file_name_base(w%stm%pngfile)

    end subroutine export_image

  end subroutine draw_stm

  !> Draw the overlay of the pending job of the STM image window.
  module subroutine block_stm(w)
    use systems, only: sys, sysc, ok_system, sys_init
    use utils, only: iw_wait_overlay
    use tools_io, only: string
    use param, only: newline
    class(window), intent(inout), target :: w

    character(len=:), allocatable :: info
    integer :: isys

    info = ""
    isys = w%stm%jsys
    if (ok_system(isys,sys_init)) then
       info = "System: " // string(isys) // ": " // trim(sysc(isys)%seed%name)
       if (sys(isys)%goodfield(w%stm%jfield)) &
          info = info // newline // "Field:  " // string(w%stm%jfield) // ": " //&
          trim(sys(isys)%f(w%stm%jfield)%name)
    end if
    call iw_wait_overlay("Calculating the STM image...",info,.true.)

  end subroutine block_stm

  !> Run the pending job of the STM image window, called by the main
  !> loop after the frame with the overlay: calculate the image of
  !> the form, if the one it has is not, and the profile along the
  !> line of the scan, if there is one. The calculation can be
  !> cancelled with Esc, and then the two stay as they were.
  module subroutine run_stm(w)
    use systems, only: sys, ok_system, sys_init
    use stm, only: stm_map, stm_line
    use gui_main, only: begin_cancellable, end_cancellable
    class(window), intent(inout), target :: w

    integer :: isys, nfail, lnfail
    logical :: doimg
    type(stm_options) :: opts
    type(stm_frame) :: fr
    character(len=:), allocatable :: errmsg
    integer*8 :: key(15)
    real*8, allocatable :: ff(:,:), fl(:)

    isys = w%stm%jsys
    if (.not.ok_system(isys,sys_init)) return
    if (.not.w%stm%sys%is(isys) .or. w%stm%fref%id /= w%stm%jfield) return

    ! the slab and the options, as the window had them when it
    ! requested the job
    call stm_form_setup(w%stm,isys,opts,fr,errmsg)
    if (len_trim(errmsg) > 0) then
       w%errmsg = errmsg
       return
    end if

    key = stm_image_key(w%stm,isys,opts,fr)
    doimg = .not.allocated(w%stm%ff)
    if (.not.doimg) doimg = any(key /= w%stm%key)

    call begin_cancellable()
    if (doimg) call stm_map(sys(isys),opts,fr,ff,nfail)
    if (w%stm%line) call stm_line(sys(isys),opts,fr,w%stm%lx0,w%stm%lx1,int(w%stm%lnn),fl,lnfail)
    if (end_cancellable()) then
       w%errmsg = "The calculation was cancelled: nothing was updated"
       return
    end if
    if (doimg) call stm_store_image(w%stm,opts,fr,ff,nfail,key)
    ! (the cost of the field is not measured here: the threads that
    ! the job stopped may be running again)
    if (w%stm%line) call stm_store_line(w%stm,isys,opts,fr,fl,lnfail,stm_line_key(w%stm,key),&
       stm_cheap(isys,opts,int(w%stm%lnn),.false.))
    w%errmsg = ""
    w%stm%inote = 0

  end subroutine run_stm

  !xx! private procedures

  !> The options of the STM calculation the form of the window (st)
  !> asks for in system isys, and the slab as STM sees it with them
  !> (stm_setup). The plane of the constant-height mode is at the
  !> height of the form over the surface. Returns a non-empty errmsg
  !> if the image cannot be calculated in this system.
  subroutine stm_form_setup(st,isys,opts,fr,errmsg)
    use systems, only: sys
    use stm, only: stm_setup
    type(stm_state), intent(in) :: st
    integer, intent(in) :: isys
    type(stm_options), intent(out) :: opts
    type(stm_frame), intent(out) :: fr
    character(len=:), allocatable, intent(out) :: errmsg

    opts%ifield = st%fref%id
    opts%iscur = (st%imode == 0)
    opts%rcur = st%rcur
    opts%lower = (st%iface == 1)
    opts%autotop = st%autotop
    opts%rtop = st%rtop
    if (.not.st%autonp) opts%np = st%np
    opts%nx = st%nx
    if (sys(isys)%c%ncel == 0) then
       errmsg = "This system has no atoms"
       return
    end if
    call stm_setup(sys(isys),opts,fr,errmsg)
    if (len_trim(errmsg) > 0) return

    ! the plane of the tip (in the cell)
    opts%autohei = .false.
    opts%rhei = fr%rsurf + fr%dir * st%hei / fr%axlen
    opts%rhei = opts%rhei - floor(opts%rhei)
    fr%rhei = opts%rhei

  end subroutine stm_form_setup

  !> What the image of the STM window (st) depends on, for system
  !> isys with the options opts and the frame fr (stm_form_setup): the
  !> system and its geometry, the field and its data, the slab, the
  !> mode and its value, and the points. The image is calculated again
  !> when any of them changes.
  function stm_image_key(st,isys,opts,fr) result(key)
    use systems, only: sys, sysc
    type(stm_state), intent(in) :: st
    integer, intent(in) :: isys
    type(stm_options), intent(in) :: opts
    type(stm_frame), intent(in) :: fr
    integer*8 :: key(15)

    key(1) = st%sys%uid
    key(2) = transfer(sysc(isys)%timelastchange_geometry,key(2))
    key(3) = st%fref%uid
    key(4) = st%fref%id
    key(5) = sys(isys)%field_cuid(st%fref%id)
    key(6) = fr%ix
    key(7) = fr%dir
    key(8) = transfer(fr%rsurf,key(8))
    key(9) = transfer(fr%rvac,key(9))
    key(10) = transfer(fr%rbot,key(10))
    key(11) = fr%np(1)
    key(12) = fr%np(2)
    if (opts%iscur) then
       key(13) = 0
       key(14) = transfer(opts%rcur,key(14))
       key(15) = transfer(fr%rtop,key(15))
    else
       key(13) = 1
       key(14) = transfer(fr%rhei,key(14))
       key(15) = 0
    end if

  end function stm_image_key

  !> Keep the image ff (from stm_map, with nfail points where the
  !> constant-current value was not found) in the state of the STM
  !> window (st), with the mode and the frame it was calculated for
  !> (opts, fr), what it depends on (key), and the range of its
  !> values. The texture is made again.
  subroutine stm_store_image(st,opts,fr,ff,nfail,key)
    use ieee_arithmetic, only: ieee_is_finite
    type(stm_state), intent(inout) :: st
    type(stm_options), intent(in) :: opts
    type(stm_frame), intent(in) :: fr
    real*8, allocatable, intent(inout) :: ff(:,:)
    integer, intent(in) :: nfail
    integer*8, intent(in) :: key(15)

    call move_alloc(ff,st%ff)
    st%iscur = opts%iscur
    st%fr = fr
    st%nfail = nfail
    st%key = key
    if (allocated(st%keytex)) deallocate(st%keytex)
    st%fmin = minval(st%ff,mask=ieee_is_finite(st%ff))
    st%fmax = maxval(st%ff,mask=ieee_is_finite(st%ff))
    if (st%fmax < st%fmin) then
       st%fmin = 0d0
       st%fmax = 1d0
    end if

  end subroutine stm_store_image

  !> Whether an image or a profile of npts points of system isys
  !> with the options opts can be made in the draw routine: by the
  !> cost of an evaluation of the field (measured once for the field
  !> and kept, field_cost), it takes at most tlive, with one
  !> evaluation per point at constant height and about nbisect at
  !> constant current. If measure, a cost that is not known is
  !> measured now (never while a dynamics run changes the fields at
  !> every step, which would measure it again each time); otherwise,
  !> or if it cannot be measured, the answer is no.
  function stm_cheap(isys,opts,npts,measure)
    use systems, only: sysc, field_cost
    use types, only: field_evaluation_avail
    integer, intent(in) :: isys
    type(stm_options), intent(in) :: opts
    integer, intent(in) :: npts
    logical, intent(in) :: measure
    logical :: stm_cheap

    type(field_evaluation_avail) :: req
    real*8 :: secs

    call req%field_only()
    secs = field_cost(isys,opts%ifield,measure .and. .not.sysc(isys)%md_run,req)
    stm_cheap = (secs >= 0d0 .and. real(npts,8) * merge(nbisect,1,opts%iscur) * secs <= tlive)

  end function stm_cheap

  !> What the profile along the line of the form of the window (st)
  !> depends on: the image it is a section of (key, stm_image_key),
  !> the ends of the line, and its number of points.
  function stm_line_key(st,key) result(lkey)
    type(stm_state), intent(in) :: st
    integer*8, intent(in) :: key(15)
    integer*8 :: lkey(20)

    lkey(1:15) = key
    lkey(16:17) = transfer(st%lx0,lkey(16:17))
    lkey(18:19) = transfer(st%lx1,lkey(18:19))
    lkey(20) = st%lnn

  end function stm_line_key

  !> Store in the state of the window (st) the profile along the line
  !> of its form (fl, from stm_line, moved to the values of its curve;
  !> nfail points where the constant-current value was not found) for
  !> system isys with the options opts and the frame fr, what it
  !> depends on (lkey), its mode, whether the draw routine can make
  !> it (cheap), the distance along the line (Å) of its points, and
  !> the range of its values.
  !> The plot fits its axes again.
  subroutine stm_store_line(st,isys,opts,fr,fl,nfail,lkey,cheap)
    use systems, only: sys
    use ieee_arithmetic, only: ieee_is_finite
    type(stm_state), intent(inout) :: st
    integer, intent(in) :: isys
    type(stm_options), intent(in) :: opts
    type(stm_frame), intent(in) :: fr
    real*8, allocatable, intent(inout) :: fl(:)
    integer, intent(in) :: nfail
    integer*8, intent(in) :: lkey(20)
    logical, intent(in) :: cheap

    integer :: i, nn
    real*8 :: xx(3), dist, fmin, fmax, pad

    call move_alloc(fl,st%lpc(1)%y)
    st%lnfail = nfail
    st%lkey = lkey
    st%liscur = opts%iscur
    st%lcheap = cheap
    st%lrefit = .true.
    nn = size(st%lpc(1)%y,1)

    ! the length of the line, in the plane of the surface
    xx = 0d0
    xx(fr%ip) = st%lx1 - st%lx0
    xx = sys(isys)%c%x2c(xx)
    dist = sqrt(dot_product(xx,fr%e(:,1))**2 + dot_product(xx,fr%e(:,2))**2) * bohrtoa

    ! the curve
    st%lpc(1)%label = "##stmprofile"
    st%lpc(1)%rgb = rgb_profile
    if (allocated(st%lpc(1)%x)) deallocate(st%lpc(1)%x)
    allocate(st%lpc(1)%x(nn))
    do i = 1, nn
       st%lpc(1)%x(i) = dist * real(i-1,8) / real(max(nn-1,1),8)
    end do

    ! the range of the values, with some room above and below
    fmin = minval(st%lpc(1)%y,mask=ieee_is_finite(st%lpc(1)%y))
    fmax = maxval(st%lpc(1)%y,mask=ieee_is_finite(st%lpc(1)%y))
    if (fmax < fmin) then
       fmin = 0d0
       fmax = 1d0
    end if
    pad = 0.05d0 * (fmax - fmin)
    if (.not.(pad > 0d0)) pad = max(1d-6 * abs(fmin),1d-12)
    st%lyfit = (/fmin - pad,fmax + pad/)

  end subroutine stm_store_line

end submodule stm
