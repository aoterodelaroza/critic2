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
! written to the files of the keyword.
submodule (windows) stm
  use interfaces_cimgui
  use param, only: bohrtoa
  use stm, only: stm_options
  implicit none

  !xx! private procedures
  ! subroutine stm_form_setup(st,isys,opts,fr,errmsg)
  ! function stm_image_key(st,isys,opts,fr) result(key)
  ! subroutine stm_store_image(st,opts,fr,ff,nfail,key)

  ! names of the crystallographic axes
  character*1, parameter :: laxis(3) = (/"a","b","c"/)

  ! the number of points along each in-plane axis, and the number of
  ! cells drawn along each
  integer(c_int), parameter :: npts_min = 2
  integer(c_int), parameter :: npts_max = 2000
  integer(c_int), parameter :: ncell_max = 20

  ! the image follows the form as it changes (no Calculate) if it is
  ! made from the nodes of a grid field, or by interpolation in a grid
  ! field on at most this many points
  integer, parameter :: nlive_max = 250000

  ! the smallest constant-current value
  real*8, parameter :: rcur_min = 1d-12

  ! number of colors of the scale, and the color of the points where
  ! the constant-current value was not found
  integer, parameter :: nlut = 256
  real(c_float), parameter :: rgb_notfound(3) = (/0.5_c_float,0.5_c_float,0.5_c_float/)

  ! minimum height of the image (lines)
  integer, parameter :: img_minlines = 10

contains

  !> Draw the STM image window: the image of the slab shown by the
  !> anchor view, from one of its fields, at constant current or
  !> constant height, over its upper or lower face, as STM calculates
  !> it. The image of a grid field follows the form; that of any other
  !> field is calculated on request, in a blocking job (run_stm).
  module subroutine draw_stm(w)
    use systems, only: sys, sysc, sys_init, ok_system, are_threads_running
    use fieldmod, only: type_grid
    use stm, only: stm_map
    use gui_main, only: g
    use utils, only: iw_text, iw_button, iw_tooltip, iw_close_event, iw_setpos_bottomright,&
       iw_separatortext, iw_combo_simple, iw_inputint, iw_dragfloat_real8, iw_checkbox,&
       iw_field_combo, iw_calcwidth, iw_calcheight, iw_cmap_optstr
    use tools_io, only: string
    class(window), intent(inout), target :: w

    logical :: doquit, goodsys, syschanged, ch, okset, stale, live, hasimg, okwrite, refit
    integer :: isys, iview, idum, ifield, nfail, nline
    type(stm_options) :: opts
    type(stm_frame) :: fr
    character(len=:), allocatable :: errset
    integer*8 :: key(15)
    real*8, allocatable :: ff(:,:)
    real*8 :: am(2,2)
    type(ImVec2) :: sz0
    real(c_float) :: hres, himg

    logical, save :: ttshown = .false. ! tooltip flag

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
          w%stm%autotop = .true.
          if (allocated(w%stm%ff)) deallocate(w%stm%ff)
          w%okfile = okfile_default(isys,"slab","dat")
          w%okfile = w%okfile(1:len(w%okfile)-4) // "_stm.dat"
       end if
       ! the reference field, if the field is gone
       if (.not.w%stm%fref%ok(sys(isys))) call w%stm%fref%set(sys(isys),sys(isys)%iref)
    end if

    okset = .false.
    stale = .false.
    hasimg = .false.
    if (goodsys) then
       ! the system
       call iw_text("System",highlight=.true.)
       call iw_text(string(isys) // ": " // trim(sysc(isys)%seed%name),sameline=.true.)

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
          live = (sys(isys)%f(opts%ifield)%type == type_grid)
          if (live .and. opts%iscur) then
             live = fr%isgrid
          elseif (live) then
             live = (product(fr%np) <= nlive_max)
          end if
          if (stale .and. live .and. .not.are_threads_running()) then
             call stm_map(sys(isys),opts,fr,ff,nfail)
             call stm_store_image(w%stm,opts,fr,ff,nfail,key)
             w%errmsg = ""
             w%okmsg = ""
             stale = .false.
          end if
          hasimg = allocated(w%stm%ff)
          ! (what was said about the last image is not about this form)
          if (stale) w%okmsg = ""
       end if

       ! the image takes the rest of the window, leaving room for the
       ! lines after it: the value under the mouse, the notes, and the
       ! messages. The window grows to fit its content: the stretch
       ! of the image beyond its minimum height is elastic, not
       ! content to fit
       if (w%stm%sec(stm_sec_image)%open) then
          if (okset) call iw_text("Vacuum along " // laxis(fr%ix) // ", surface at " // laxis(fr%ix) //&
             " = " // string(fr%rsurf - floor(fr%rsurf),'f',decimal=4) // ", " // string(fr%np(1)) //&
             " x " // string(fr%np(2)) // " points",disabled=.true.)
          if (hasimg) then
             nline = 1
             if (stale) nline = nline + 1
             if (w%stm%nfail > 0) nline = nline + 1
             if (len_trim(w%errmsg) > 0 .or. len_trim(w%okmsg) > 0) nline = nline + 1
             hres = iw_calcheight(0,nline,.true.) + g%Style%ItemSpacing%y
             himg = iw_calcheight(img_minlines,0,.false.)
             call igGetContentRegionAvail(sz0)
             sz0%y = max(sz0%y - hres,himg)
             w%heightslack = sz0%y - himg
             call update_frame(refit)
             call update_texture()
             call draw_image(sz0,refit)
          elseif (okset .and. are_threads_running()) then
             call iw_text("Waiting for the initialization threads to finish",disabled=.true.)
          elseif (okset) then
             call iw_text("Press Calculate to make the image",disabled=.true.)
          end if
       end if

       ! the notes, what is wrong with the system, and the messages
       if (hasimg .and. stale) &
          call iw_text("Press Calculate to update the image",wrap=.true.)
       if (hasimg .and. w%stm%nfail > 0) &
          call iw_text("Current not reached over " // string(w%stm%nfail) // " of the " //&
             string(size(w%stm%ff)) // " points (gray)",danger=.true.,wrap=.true.)
       if (.not.okset) call iw_text(errset,danger=.true.,wrap=.true.)
       if (len_trim(w%errmsg) > 0) then
          call iw_text(w%errmsg,danger=.true.,wrap=.true.)
       elseif (len_trim(w%okmsg) > 0) then
          call iw_text(w%okmsg,wrap=.true.)
       end if

       ! the files, with the name chosen in the dialog
       if (w%okfile_set) call write_files()
    end if
    w%okfile_set = .false.

    ! bottom row: calculate, write the files, close
    okwrite = hasimg .and..not.stale
    call iw_setpos_bottomright(len("Calculate") + len("Write Files...") + len("Close"),3)
    if (iw_button("Calculate##stmcalc",danger=.true.,disabled=.not.(okset .and. stale))) call request_job()
    call iw_tooltip("Calculate the image. The image of a field on a grid follows the form as it&
       & changes; that of any other field is calculated here (Esc cancels the calculation)",ttshown,&
       whendisabled=.true.)
    if (iw_button("Write Files...##stmwrite",sameline=.true.,disabled=.not.okwrite)) &
       idum = stack_create_window(wintype_dialog,.true.,wpurp_dialog_savestmfiles,idparent=w%id,orraise=-1)
    call iw_tooltip("Write the image to a data file, with a gnuplot script that plots it (the files&
       & of the STM keyword)",ttshown,whendisabled=.true.)
    if (iw_button("Close",sameline=.true.)) doquit = .true.

    ! exit if focused and received the close keybinding
    if (iw_close_event(w%focused(),okcloses=.false.)) doquit = .true.

    ! quit = close the window
    if (doquit) call w%end()

  contains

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

    !> The options of the Image section: the cells drawn and the
    !> colormap. More: the number of points and a fixed range of
    !> values for the colors.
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
    !> plotted (the plot fits its axes to it again).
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

    !> The image (size sz), with the color bar on its right, and the
    !> value under the mouse in the line after it. If refit, fit the
    !> axes to the image.
    subroutine draw_image(sz,refit)
      use utils, only: iw_colormap_id
      use ieee_arithmetic, only: ieee_is_finite
      type(ImVec2), intent(in) :: sz
      logical, intent(in) :: refit

      character(kind=c_char,len=:), allocatable, target :: str1, str2, str3
      character(len=:), allocatable :: sval
      integer :: j, i1, i2, n1, n2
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

      ! the plot leaves room for the color bar on its right
      wbar = iw_calcwidth(10,0)
      szp = sz
      szp%x = max(sz%x - wbar,iw_calcwidth(20,0))

      str1 = "##stmimage" // c_null_char
      flags = ior(ImPlotFlags_NoTitle,ImPlotFlags_Equal)
      flags = ior(flags,ImPlotFlags_NoLegend)
      flags = ior(flags,ImPlotFlags_Crosshairs)
      w%smap%szmap = (/sz%x,sz%y/)
      if (ipBeginPlot(c_loc(str1),szp,flags)) then
         str2 = "x (Å)" // c_null_char
         str3 = "y (Å)" // c_null_char
         call ipSetupAxes(c_loc(str2),c_loc(str3),ImPlotAxisFlags_None,ImPlotAxisFlags_None)
         if (refit) then
            call ipSetupAxisLimits(ImAxis_X1,minval(w%stm%region(1,:)),maxval(w%stm%region(1,:)),&
               ImPlotCond_Always)
            call ipSetupAxisLimits(ImAxis_Y1,minval(w%stm%region(2,:)),maxval(w%stm%region(2,:)),&
               ImPlotCond_Always)
         end if

         ! the texture on the cells, inside the plot; the texels are
         ! centered on the points, and the texture repeats with the cell
         call ipGetPlotCurrentLimits(xmin,xmax,ymin,ymax)
         w%smap%lims = (/xmin,xmax,ymin,ymax/)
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

         ! the point under the mouse: its coordinates along the
         ! in-plane axes, and the value at the nearest point of the
         ! image
         if (ipIsPlotHovered()) then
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
         call iw_text(laxis(w%stm%fr%ip(1)) // " = " // string(xf(1),'f',decimal=4) // ", " //&
            laxis(w%stm%fr%ip(2)) // " = " // string(xf(2),'f',decimal=4) // ", " // sval)
      else
         call iw_text("Move the mouse over the image to read its values",disabled=.true.)
      end if

    end subroutine draw_image

    !> Request the blocking job that calculates the image of this form
    !> (run_stm).
    subroutine request_job()

      w%errmsg = ""
      w%okmsg = ""
      if (.not.w%request_block()) return
      w%stm%jsys = isys
      w%stm%jfield = w%stm%fref%id

    end subroutine request_job

    !> Write the image to the data file chosen in the dialog
    !> (w%okfile), with the cells of the form, and the gnuplot script
    !> that plots it, with the same name and the gnu extension.
    subroutine write_files()
      use stm, only: stm_write_map, stm_write_gnu
      use utils, only: file_name_root, file_name_base
      use tools_io, only: uout, lower
      character(len=:), allocatable :: file, root, errmsg

      w%errmsg = ""
      w%okmsg = ""
      if (.not.(hasimg .and..not.stale)) then
         w%errmsg = "There is no image of this form to write"
         return
      end if
      if (w%stm%nfail > 0) then
         w%errmsg = "The field does not reach the current over " // string(w%stm%nfail) // " of the " //&
            string(size(w%stm%ff)) // " points: no file was written"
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
      if (len_trim(errmsg) > 0) then
         w%errmsg = errmsg
         return
      end if
      w%okmsg = "Files written: " // file_name_base(file) // ", " // file_name_base(root) // ".gnu"
      write (uout,'("* STM image written to files: ",A,", ",A/)') file, root // ".gnu"
      call okfile_save_dir(w%okfile)

    end subroutine write_files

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
  !> the form. The calculation can be cancelled with Esc, and then
  !> the image stays as it was.
  module subroutine run_stm(w)
    use systems, only: sys, ok_system, sys_init
    use stm, only: stm_map
    use gui_main, only: begin_cancellable, end_cancellable
    class(window), intent(inout), target :: w

    integer :: isys, nfail
    type(stm_options) :: opts
    type(stm_frame) :: fr
    character(len=:), allocatable :: errmsg
    real*8, allocatable :: ff(:,:)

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

    call begin_cancellable()
    call stm_map(sys(isys),opts,fr,ff,nfail)
    if (end_cancellable()) then
       w%errmsg = "The calculation was cancelled: the image was not updated"
       return
    end if
    call stm_store_image(w%stm,opts,fr,ff,nfail,stm_image_key(w%stm,isys,opts,fr))
    w%errmsg = ""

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

end submodule stm
