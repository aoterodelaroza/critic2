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

! Some utilities for building the GUI (e.g. wrappers around ImGui routines).
submodule (utils) proc
  use iso_c_binding
  implicit none

  ! toolbar captions (iw_caption_below): font size relative to the
  ! interface font
  real(c_float), parameter :: caption_scale = 0.6_c_float

  ! framed icon buttons (iw_icon_togglebutton and its row companions)
  real(c_float), parameter :: framed_padfac = 0.125_c_float ! extra padding on each side, in icon sides
  real(c_float), parameter :: framed_fillalpha = 0.4_c_float ! fill while off, as a fraction of the button color alpha
  real(c_float), parameter :: framed_bordalpha = 0.35_c_float ! alpha of the border (text color)

  ! deferred-commit state for the iw_inputtext/iw_inputint/iw_inputint3/iw_inputfloat/
  ! iw_inputfloat3 widgets (notlive): the ImGui ID and in-progress value of the input
  ! currently being edited. Only one item is active at a time, so the edit ID is shared
  ! across all of them; only the value buffer differs by type.
  integer(c_int) :: input_editid = 0_c_int
  integer(c_int) :: inputint_editbuf = 0_c_int
  integer(c_int) :: inputint3_editbuf(3) = 0_c_int
  real(c_float) :: inputfloat_editbuf = 0._c_float
  real(c_float) :: inputfloat3_editbuf(3) = 0._c_float
  character(kind=c_char,len=:), allocatable :: inputtext_editbuf

  ! iw_inputtext with grabfocus and selectall: the input that will
  ! select its text when it takes the keyboard, and the frame of the
  ! request (it takes the keyboard a frame or two later)
  integer(c_int) :: input_selectid = 0_c_int
  integer(c_int) :: input_selectframe = 0_c_int

contains

  !> Draw a periodic table and return the selected atomic number.
  module function iw_periodictable()
    use interfaces_cimgui
    use tools_io, only: nameguess, string
    use gui_main, only: g, ColorElement, ColorBlack
    use param, only: elemname
    integer :: iw_periodictable

    integer :: irow, icol, iz
    real(c_float) :: width
    type(ImVec2) :: szero
    real(c_float) :: ssquare(2)
    type(ImVec4) :: color = ColorBlack
    integer, parameter :: ptable(18,9) = reshape((/&
        1, -1, -1, -1, -1, -1, -1,  0, -1, -1, -1, -1, -1, -1, -1, -1, -1,  2,&
        3,  4, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,  5,  6,  7,  8,  9, 10,&
       11, 12, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, 13, 14, 15, 16, 17, 18,&
       19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36,&
       37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54,&
       55, 56, 71, 72, 73, 74, 75, 76, 77, 78, 79, 80, 81, 82, 83, 84, 85, 86,&
       87, 88,103,104,105,106,107,108,109,110,111,112,113,114,115,116,117,118,&
       -1, -1, 57, 58, 59, 60, 61, 62, 63, 64, 65, 66, 67, 68, 69, 70, -1, -1,&
       -1, -1, 89, 90, 91, 92, 93, 94, 95, 96, 97, 98, 99,100,101,102, -1, -1 &
       /),(/18,9/))

    ! initialize
    szero%x = 0._c_float
    szero%y = 0._c_float
    width = iw_calcwidth(2,1)
    ssquare = width

    ! set some padding variables to zero
    call igPushStyleVar_Vec2(ImGuiStyleVar_FramePadding,szero)

    ! draw the buttons
    iw_periodictable = -1
    do irow = 1, size(ptable,2)
       do icol = 1, size(ptable,1)
          iz = ptable(icol,irow)
          if (iz >= 0) then
             color%x = ColorElement(1,iz)
             color%y = ColorElement(2,iz)
             color%z = ColorElement(3,iz)
             call igPushStyleColor_Vec4(ImGuiCol_Button,color)
             call igPushStyleColor_Vec4(ImGuiCol_Text,ColorBlack)

             call igSameLine((icol-1)*width + g%Style%WindowPadding%y,1._c_float)
             if (iw_button(nameguess(iz,.true.),siz=ssquare)) then
                iw_periodictable = iz
                call igPopStyleColor(2)
                call igPopStyleVar(1_c_int)
                return
             end if
             call igPopStyleColor(2)
             call iw_tooltip(trim(elemname(iz)) // " (Z=" // string(iz) // ")")
          end if
       end do
       call igNewLine()
    end do

    ! reset the padding
    call igPopStyleVar(1_c_int)

  end function iw_periodictable

  !> Create an input text widget with the given label and the given
  !> width, and buffer size bufsize. The text is given as either texta
  !> (allocatable string) or textf (fixed string). grabfocus = grab focus
  !> when drawn. sameline = place in the same line as the previous widget.
  !> flags = flags from ImGuiInputTextFlags_*. selectall = with grabfocus,
  !> select the text when the input takes the keyboard, so that typing
  !> replaces it (ImGuiInputTextFlags_AutoSelectAll does nothing in a
  !> multiline input).
  module function iw_inputtext(label,bufsize,texta,textf,width,grabfocus,sameline,notlive,flags,&
     nlines,selectall)
    use interfaces_cimgui
    character(len=*), intent(in) :: label
    integer, intent(in) :: bufsize
    character(len=:), allocatable, intent(inout), optional :: texta
    character(len=*), intent(inout), optional :: textf
    integer, intent(in), optional :: width
    logical, intent(in), optional :: grabfocus
    logical, intent(in), optional :: sameline
    logical, intent(in), optional :: notlive
    integer(c_int), intent(in), optional :: flags
    integer, intent(in), optional :: nlines
    logical, intent(in), optional :: selectall
    logical :: iw_inputtext

    integer(c_int) :: flags_, myid
    character(kind=c_char,len=:), allocatable, target :: label_, text_
    character(kind=c_char,len=:), allocatable :: src
    integer :: ll
    logical :: sameline_, notlive_, editing
    type(ImVec2) :: szml

    ! the text, when writing the table it is in
    if (iw_capturing) then
       if (present(texta)) then
          if (allocated(texta)) call capture_cell(texta)
       elseif (present(textf)) then
          call capture_cell(textf)
       end if
    end if

    ! process input options
    flags_ = ImGuiInputTextFlags_None
    if (present(flags)) flags_ = flags
    sameline_ = .false.
    if (present(sameline)) sameline_ = sameline
    notlive_ = .false.
    if (present(notlive)) notlive_ = notlive

    ! must have exactly one of the text outputs
    if (.not.present(texta) .and. .not.present(textf)) return
    label_ = trim(label) // c_null_char
    myid = igGetID_Str(c_loc(label_))

    ! choose the source string used to fill the edit buffer this frame. With deferred
    ! commit, keep editing a persistent buffer for the active item so texta/textf are
    ! left untouched while typing and only updated when the value is committed.
    if (notlive_ .and. myid == input_editid) then
       src = inputtext_editbuf
    elseif (present(texta)) then
       src = texta
    else
       src = trim(textf)
    end if

    ! set up the C buffer from the source string
    allocate(character(len=bufsize+1) :: text_)
    ll = min(len(src),bufsize)
    if (ll > 0) text_(1:ll) = src(1:ll)
    text_(ll+1:) = c_null_char

    ! push width
    if (present(width)) &
       call igPushItemWidth(iw_calcwidth(width,1))

    ! same line
    if (sameline_) &
       call igSameLine(0._c_float,-1._c_float)

    ! grab focus
    if (present(grabfocus)) then
       if (grabfocus) then
          call igSetKeyboardFocusHere(0_c_int)
          if (present(selectall)) then
             if (selectall) then
                input_selectid = myid
                input_selectframe = igGetFrameCount()
             end if
          end if
       end if
    end if

    ! call inputtext (multiline if a number of lines was given)
    if (present(nlines)) then
       szml%x = 0._c_float
       szml%y = iw_calcheight(nlines,0,.false.)
       iw_inputtext = logical(igInputTextMultiline(c_loc(label_),c_loc(text_),int(bufsize,c_size_t),&
          szml,flags_,c_null_funptr,c_null_ptr))
    else
       iw_inputtext = logical(igInputText(c_loc(label_),c_loc(text_),int(bufsize,c_size_t),flags_,c_null_funptr,c_null_ptr))
    end if

    ! pop the width
    if (present(width)) &
       call igPopItemWidth()

    ! select the text once the input has the keyboard; a request that is
    ! not answered in a few frames (the input was not drawn) is dropped
    if (input_selectid /= 0_c_int .and. input_selectid == myid) then
       if (igIsItemActive()) then
          if (c_associated(igGetInputTextState(myid))) &
             call ImGuiInputTextState_SelectAll(igGetInputTextState(myid))
          input_selectid = 0_c_int
       elseif (igGetFrameCount() > input_selectframe + 3) then
          input_selectid = 0_c_int
       end if
    end if

    ! text currently held in the C buffer
    ll = index(text_,c_null_char)-1
    if (ll < 0) ll = len(text_)

    if (notlive_) then
       ! deferred commit: edit a persistent buffer so texta/textf are left untouched while
       ! typing and only updated when the value is committed (Enter, Tab, or click-away). We do
       ! not use ImGuiInputTextFlags_EnterReturnsTrue, which would discard the text on Tab/click.
       call input_edit_update(myid,editing,iw_inputtext)
       if (editing) inputtext_editbuf = text_(1:ll)
    end if

    ! write the text out: on commit if deferred, on every change if live
    if (iw_inputtext) then
       if (present(texta)) then
          texta = text_(1:ll)
       else
          textf = text_(1:ll)
       end if
    end if

  end function iw_inputtext

  !> Drag float button for 1, 2, 3, and 4 floating point numbers. The
  !> number of buttons shown is determined by whether the x1, x2, x3,
  !> or x4 argument is passed.  Speed = step for the dragfloat. Min
  !> and max = minimum and maximum values. scale = scale the numbers
  !> by this value before and after the drag. decimal = the number of
  !> decimal places on the label. flags = combination of
  !> ImGuiSliderFlags_* flags. Version for real(c_float) type.
  module function iw_dragfloat_realc(str,x1,x2,x3,x4,speed,min,max,scale,decimal,&
     sameline,notlive,flags)
    use interfaces_cimgui
    use tools_io, only: string
    character(len=*,kind=c_char), intent(in) :: str
    real(c_float), intent(inout), optional :: x1
    real(c_float), intent(inout), optional :: x2(2)
    real(c_float), intent(inout), optional :: x3(3)
    real(c_float), intent(inout), optional :: x4(4)
    real(c_float), intent(in), optional :: speed, min, max, scale
    integer, intent(in), optional :: decimal
    logical, intent(in), optional :: sameline
    logical, intent(in), optional :: notlive
    integer(c_int), intent(in), optional :: flags
    logical :: iw_dragfloat_realc

    real(c_float) :: speed_, min_, max_, scale_
    character(len=:,kind=c_char), allocatable, target :: str_, sformat_
    integer(c_int) :: flags_
    logical :: notlive_
    real(c_float) :: x1_, x2_(2), x3_(3), x4_(4)
    integer :: n, decimal_
    real(c_float) :: width
    logical :: sameline_

    ! process options
    str_ = trim(str) // c_null_char
    speed_ = 1._c_float
    if (present(speed)) speed_ = speed
    min_ = -FLT_MAX
    if (present(min)) min_ = min
    max_ = FLT_MAX
    if (present(max)) max_ = max
    scale_ = 1._c_float
    if (present(scale)) scale_ = scale
    decimal_ = 3
    if (present(decimal)) decimal_ = decimal
    sformat_ = "%." // string(decimal_) // "f" // c_null_char
    sameline_ = .false.
    if (present(sameline)) sameline_ = sameline
    flags_ = 0_c_int
    if (present(flags)) flags_ = flags
    notlive_ = .false.
    if (present(notlive)) notlive_ = notlive

    ! same line
    if (sameline_) &
       call igSameLine(0._c_float,-1._c_float)

    ! calculate width
    if (present(x1)) then
       n = 1
    elseif (present(x2)) then
       n = 2
    elseif (present(x3)) then
       n = 3
    elseif (present(x4)) then
       n = 4
    end if
    width = dragfloat_width(n,decimal_,min_,max_,present(min),present(max))

    ! draw the float
    call igPushItemWidth(width)
    if (present(x1)) then
       x1_ = x1 * scale_
       iw_dragfloat_realc = igDragFloat(c_loc(str_),x1_,speed_,min_,max_,c_loc(sformat_),flags_)
       if (iw_dragfloat_realc) x1 = x1_ / scale_
    elseif (present(x2)) then
       x2_ = x2 * scale_
       iw_dragfloat_realc = igDragFloat2(c_loc(str_),x2_,speed_,min_,max_,c_loc(sformat_),flags_)
       if (iw_dragfloat_realc) x2 = x2_ / scale_
    elseif (present(x3)) then
       x3_ = x3 * scale_
       iw_dragfloat_realc = igDragFloat3(c_loc(str_),x3_,speed_,min_,max_,c_loc(sformat_),flags_)
       if (iw_dragfloat_realc) x3 = x3_ / scale_
    elseif (present(x4)) then
       x4_ = x4 * scale_
       iw_dragfloat_realc = igDragFloat4(c_loc(str_),x4_,speed_,min_,max_,c_loc(sformat_),flags_)
       if (iw_dragfloat_realc) x4 = x4_ / scale_
    else
       iw_dragfloat_realc = .false.
    end if
    call igPopItemWidth()

    if (notlive_) then
       if (iw_dragfloat_realc .and. igIsItemActive()) &
          iw_dragfloat_realc = igIsMouseDragging(ImGuiMouseButton_Left,-1._c_float)
       ! also commit when the user leaves the field by Enter, Tab, or click-away
       iw_dragfloat_realc = iw_dragfloat_realc .or. logical(igIsItemDeactivatedAfterEdit())
    end if

  end function iw_dragfloat_realc

  !> Drag float button for 1, 2, 3, and 4 floating point numbers. The
  !> number of buttons shown is determined by whether the x1, x2, x3,
  !> or x4 argument is passed.  Speed = step for the dragfloat. Min
  !> and max = minimum and maximum values. scale = scale the numbers
  !> by this value before and after the drag. decimal = decimals of
  !> the fixed format of the label; sig = significant digits of a
  !> general format instead (%g: exponent for very small or large
  !> values; takes precedence over decimal). flags = combination of
  !> ImGuiSliderFlags_* flags. nchar = width of each number, in
  !> characters (default: from the bounds and the decimals). Version
  !> for real*8 type.
  module function iw_dragfloat_real8(str,x1,x2,x3,x4,speed,min,max,scale,decimal,&
     sameline,notlive,committed,flags,sig,nchar)
    use interfaces_cimgui
    use tools_io, only: string
    character(len=*,kind=c_char), intent(in) :: str
    real*8, intent(inout), optional :: x1
    real*8, intent(inout), optional :: x2(2)
    real*8, intent(inout), optional :: x3(3)
    real*8, intent(inout), optional :: x4(4)
    real*8, intent(in), optional :: speed, min, max, scale
    integer, intent(in), optional :: decimal, sig, nchar
    logical, intent(in), optional :: sameline
    logical, intent(in), optional :: notlive
    logical, intent(out), optional :: committed
    integer(c_int), intent(in), optional :: flags
    logical :: iw_dragfloat_real8

    real*8 :: scale_
    real(c_float) :: speed_, min_, max_, xw(4), xold(4)
    character(len=:,kind=c_char), allocatable, target :: str_, sformat_
    integer(c_int) :: flags_
    logical :: notlive_
    integer :: n, decimal_, i
    real(c_float) :: width
    logical :: sameline_
    real*8 :: xv(4)
    character(len=:), allocatable :: scap

    ! process options
    str_ = trim(str) // c_null_char
    ! (a bound or a speed beyond the single precision of the widget
    ! is the largest it has: the range of a field can be that wide)
    speed_ = 1._c_float
    if (present(speed)) speed_ = real(fltcap(speed),c_float)
    min_ = -FLT_MAX
    if (present(min)) min_ = real(fltcap(min),c_float)
    max_ = FLT_MAX
    if (present(max)) max_ = real(fltcap(max),c_float)
    scale_ = 1._c_float
    if (present(scale)) scale_ = scale
    decimal_ = 3
    if (present(decimal)) decimal_ = decimal

    ! the numbers of the field
    n = 0
    xv = 0d0
    if (present(x1)) then
       n = 1
       xv(1) = x1
    elseif (present(x2)) then
       n = 2
       xv(1:2) = x2
    elseif (present(x3)) then
       n = 3
       xv(1:3) = x3
    elseif (present(x4)) then
       n = 4
       xv = x4
    end if

    ! the values, when writing the table they are in
    if (iw_capturing) then
       scap = ""
       do i = 1, n
          if (i > 1) scap = scap // " "
          if (present(sig)) then
             scap = scap // string(xv(i)*scale_,'e',decimal=sig-1)
          else
             scap = scap // string(xv(i)*scale_,'f',decimal=decimal_)
          end if
       end do
       call capture_cell(scap)
    end if
    if (present(sig)) then
       sformat_ = "%." // string(sig) // "g" // c_null_char
    else
       sformat_ = "%." // string(decimal_) // "f" // c_null_char
    end if
    sameline_ = .false.
    if (present(sameline)) sameline_ = sameline
    flags_ = 0_c_int
    if (present(flags)) flags_ = flags
    notlive_ = .false.
    if (present(notlive)) notlive_ = notlive

    ! same line
    if (sameline_) &
       call igSameLine(0._c_float,-1._c_float)

    ! calculate width
    width = dragfloat_width(n,decimal_,min_,max_,present(min),present(max),sig,nchar)

    ! draw the float. The widget works in single precision: only the
    ! numbers it changes are taken from it, and as the decimal numbers
    ! they are (flt2dbl), so the rest keep their double precision
    call igPushItemWidth(width)
    xw = real(fltcap(xv * scale_),c_float)
    xold = xw
    select case (n)
    case (1)
       iw_dragfloat_real8 = igDragFloat(c_loc(str_),xw(1),speed_,min_,max_,c_loc(sformat_),flags_)
    case (2)
       iw_dragfloat_real8 = igDragFloat2(c_loc(str_),xw,speed_,min_,max_,c_loc(sformat_),flags_)
    case (3)
       iw_dragfloat_real8 = igDragFloat3(c_loc(str_),xw,speed_,min_,max_,c_loc(sformat_),flags_)
    case (4)
       iw_dragfloat_real8 = igDragFloat4(c_loc(str_),xw,speed_,min_,max_,c_loc(sformat_),flags_)
    case default
       iw_dragfloat_real8 = .false.
    end select
    call igPopItemWidth()
    if (iw_dragfloat_real8) then
       do i = 1, n
          if (xw(i) /= xold(i)) xv(i) = flt2dbl(xw(i),decimal_,sig) / scale_
       end do
       if (present(x1)) then
          x1 = xv(1)
       elseif (present(x2)) then
          x2 = xv(1:2)
       elseif (present(x3)) then
          x3 = xv(1:3)
       elseif (present(x4)) then
          x4 = xv
       end if
    end if

    if (present(committed)) committed = .false.
    if (notlive_) then
       if (iw_dragfloat_real8 .and. igIsItemActive()) &
          iw_dragfloat_real8 = igIsMouseDragging(ImGuiMouseButton_Left,-1._c_float)
       ! also commit when the user leaves the field by Enter, Tab, or click-away;
       ! report that final commit separately so callers can distinguish it from a
       ! drag still in progress
       if (present(committed)) committed = logical(igIsItemDeactivatedAfterEdit())
       iw_dragfloat_real8 = iw_dragfloat_real8 .or. logical(igIsItemDeactivatedAfterEdit())
    end if

  end function iw_dragfloat_real8

  !> Integer input box around igInputInt. step and step_fast are the
  !> increments for the +/- buttons (default 0 = hide the buttons).
  !> width = field width in number of characters. sameline = draw in the
  !> same line as the previous widget. flags = ImGuiInputTextFlags_*. If
  !> notlive, return .true. only when the value is committed (Enter,
  !> Tab to the next item, or clicking away), instead of on every keystroke.
  module function iw_inputint(str,ival,step,step_fast,width,sameline,notlive,flags)
    use interfaces_cimgui
    character(len=*,kind=c_char), intent(in) :: str
    integer(c_int), intent(inout) :: ival
    integer(c_int), intent(in), optional :: step, step_fast
    integer, intent(in), optional :: width
    logical, intent(in), optional :: sameline
    logical, intent(in), optional :: notlive
    integer(c_int), intent(in), optional :: flags
    logical :: iw_inputint

    character(len=:,kind=c_char), allocatable, target :: str_
    integer(c_int) :: flags_, step_, step_fast_, v, myid
    logical :: sameline_, notlive_, editing

    ! process options
    str_ = trim(str) // c_null_char
    step_ = 0_c_int
    if (present(step)) step_ = step
    step_fast_ = 0_c_int
    if (present(step_fast)) step_fast_ = step_fast
    sameline_ = .false.
    if (present(sameline)) sameline_ = sameline
    flags_ = 0_c_int
    if (present(flags)) flags_ = flags
    notlive_ = .false.
    if (present(notlive)) notlive_ = notlive

    ! same line
    if (sameline_) &
       call igSameLine(0._c_float,-1._c_float)

    ! width
    if (present(width)) &
       call igPushItemWidth(iw_calcwidth(width,1))

    if (notlive_) then
       ! deferred commit: edit a persistent buffer so ival is left untouched while typing and
       ! only updated when the value is committed (Enter, Tab, or click-away). We do not use
       ! ImGuiInputTextFlags_EnterReturnsTrue, which would discard the typed value on Tab/click.
       myid = igGetID_Str(c_loc(str_))
       if (myid == input_editid) then
          v = inputint_editbuf
       else
          v = ival
       end if
       iw_inputint = logical(igInputInt(c_loc(str_),v,step_,step_fast_,flags_))
       call input_edit_update(myid,editing,iw_inputint)
       if (editing) inputint_editbuf = v
       if (iw_inputint) ival = v
    else
       ! live: ival updates on every change
       iw_inputint = logical(igInputInt(c_loc(str_),ival,step_,step_fast_,flags_))
    end if

    ! pop the width
    if (present(width)) &
       call igPopItemWidth()

  end function iw_inputint

  !> Input box for three integers, wrapping igInputInt3. width = field width
  !> in number of characters. sameline = draw in the same line as the previous
  !> widget. flags = ImGuiInputTextFlags_*. If notlive, ival is left untouched
  !> while typing and updated (and .true. returned) only when the value is
  !> committed (Enter, Tab, or click-away), instead of on every keystroke.
  module function iw_inputint3(str,ival,width,sameline,notlive,flags)
    use interfaces_cimgui
    character(len=*,kind=c_char), intent(in) :: str
    integer(c_int), intent(inout) :: ival(3)
    integer, intent(in), optional :: width
    logical, intent(in), optional :: sameline
    logical, intent(in), optional :: notlive
    integer(c_int), intent(in), optional :: flags
    logical :: iw_inputint3

    character(len=:,kind=c_char), allocatable, target :: str_
    integer(c_int) :: flags_, v(3), myid
    logical :: sameline_, notlive_, editing

    ! process options
    str_ = trim(str) // c_null_char
    sameline_ = .false.
    if (present(sameline)) sameline_ = sameline
    flags_ = 0_c_int
    if (present(flags)) flags_ = flags
    notlive_ = .false.
    if (present(notlive)) notlive_ = notlive

    ! same line
    if (sameline_) &
       call igSameLine(0._c_float,-1._c_float)

    ! width
    if (present(width)) &
       call igPushItemWidth(iw_calcwidth(width,1))

    if (notlive_) then
       ! deferred commit: edit a persistent buffer so ival is left untouched
       ! while typing (see iw_inputint)
       myid = igGetID_Str(c_loc(str_))
       if (myid == input_editid) then
          v = inputint3_editbuf
       else
          v = ival
       end if
       iw_inputint3 = logical(igInputInt3(c_loc(str_),v,flags_))
       call input_edit_update(myid,editing,iw_inputint3)
       if (editing) inputint3_editbuf = v
       if (iw_inputint3) ival = v
    else
       ! live: ival updates on every change
       iw_inputint3 = logical(igInputInt3(c_loc(str_),ival,flags_))
    end if

    ! pop the width
    if (present(width)) &
       call igPopItemWidth()

  end function iw_inputint3

  !> Input box for a floating-point number, wrapping igInputFloat. step and
  !> step_fast are the increments for the +/- buttons (default 0 = hide them).
  !> decimal = number of decimals shown (default 3). width = field width in
  !> number of characters. sameline = draw in the same line as the previous
  !> widget. flags = ImGuiInputTextFlags_*. If notlive, val is left untouched
  !> while typing and updated (and .true. returned) only when the value is
  !> committed (Enter, Tab, or click-away), instead of on every keystroke.
  module function iw_inputfloat(str,val,step,step_fast,decimal,width,sameline,notlive,flags)
    use interfaces_cimgui
    use tools_io, only: string
    character(len=*,kind=c_char), intent(in) :: str
    real(c_float), intent(inout) :: val
    real(c_float), intent(in), optional :: step, step_fast
    integer, intent(in), optional :: decimal
    integer, intent(in), optional :: width
    logical, intent(in), optional :: sameline
    logical, intent(in), optional :: notlive
    integer(c_int), intent(in), optional :: flags
    logical :: iw_inputfloat

    character(len=:,kind=c_char), allocatable, target :: str_, fmt_
    integer(c_int) :: flags_, myid
    real(c_float) :: step_, step_fast_, v
    logical :: sameline_, notlive_, editing

    ! process options
    str_ = trim(str) // c_null_char
    step_ = 0._c_float
    if (present(step)) step_ = step
    step_fast_ = 0._c_float
    if (present(step_fast)) step_fast_ = step_fast
    fmt_ = "%.3f" // c_null_char
    if (present(decimal)) fmt_ = "%." // string(decimal) // "f" // c_null_char
    sameline_ = .false.
    if (present(sameline)) sameline_ = sameline
    flags_ = 0_c_int
    if (present(flags)) flags_ = flags
    notlive_ = .false.
    if (present(notlive)) notlive_ = notlive

    ! same line
    if (sameline_) &
       call igSameLine(0._c_float,-1._c_float)

    ! width
    if (present(width)) &
       call igPushItemWidth(iw_calcwidth(width,1))

    if (notlive_) then
       ! deferred commit: edit a persistent buffer so val is left untouched
       ! while typing (see iw_inputint)
       myid = igGetID_Str(c_loc(str_))
       if (myid == input_editid) then
          v = inputfloat_editbuf
       else
          v = val
       end if
       iw_inputfloat = logical(igInputFloat(c_loc(str_),v,step_,step_fast_,c_loc(fmt_),flags_))
       call input_edit_update(myid,editing,iw_inputfloat)
       if (editing) inputfloat_editbuf = v
       if (iw_inputfloat) val = v
    else
       ! live: val updates on every change
       iw_inputfloat = logical(igInputFloat(c_loc(str_),val,step_,step_fast_,c_loc(fmt_),flags_))
    end if

    ! pop the width
    if (present(width)) &
       call igPopItemWidth()

  end function iw_inputfloat

  !> Input box for three floating-point numbers, wrapping igInputFloat3.
  !> decimal = number of decimals shown (default 3). width = field width in
  !> number of characters. sameline = draw in the same line as the previous
  !> widget. flags = ImGuiInputTextFlags_*. If notlive, val is left untouched
  !> while typing and updated (and .true. returned) only when the value is
  !> committed (Enter, Tab, or click-away), instead of on every keystroke.
  module function iw_inputfloat3(str,val,decimal,width,sameline,notlive,flags)
    use interfaces_cimgui
    use tools_io, only: string
    character(len=*,kind=c_char), intent(in) :: str
    real(c_float), intent(inout) :: val(3)
    integer, intent(in), optional :: decimal
    integer, intent(in), optional :: width
    logical, intent(in), optional :: sameline
    logical, intent(in), optional :: notlive
    integer(c_int), intent(in), optional :: flags
    logical :: iw_inputfloat3

    character(len=:,kind=c_char), allocatable, target :: str_, fmt_
    integer(c_int) :: flags_, myid
    real(c_float) :: v(3)
    logical :: sameline_, notlive_, editing

    ! process options
    str_ = trim(str) // c_null_char
    fmt_ = "%.3f" // c_null_char
    if (present(decimal)) fmt_ = "%." // string(decimal) // "f" // c_null_char
    sameline_ = .false.
    if (present(sameline)) sameline_ = sameline
    flags_ = 0_c_int
    if (present(flags)) flags_ = flags
    notlive_ = .false.
    if (present(notlive)) notlive_ = notlive

    ! same line
    if (sameline_) &
       call igSameLine(0._c_float,-1._c_float)

    ! width
    if (present(width)) &
       call igPushItemWidth(iw_calcwidth(width,1))

    if (notlive_) then
       ! deferred commit (see iw_inputint)
       myid = igGetID_Str(c_loc(str_))
       if (myid == input_editid) then
          v = inputfloat3_editbuf
       else
          v = val
       end if
       iw_inputfloat3 = logical(igInputFloat3(c_loc(str_),v,c_loc(fmt_),flags_))
       call input_edit_update(myid,editing,iw_inputfloat3)
       if (editing) inputfloat3_editbuf = v
       if (iw_inputfloat3) val = v
    else
       ! live: val updates on every change
       iw_inputfloat3 = logical(igInputFloat3(c_loc(str_),val,c_loc(fmt_),flags_))
    end if

    ! pop the width
    if (present(width)) &
       call igPopItemWidth()

  end function iw_inputfloat3

  !> Clamp a 3-color to the 0->1 interval
  module subroutine iw_clamp_color3(rgb)
    real(c_float), intent(inout) :: rgb(3)

    rgb = min(rgb,1._c_float)
    rgb = max(rgb,0._c_float)

  end subroutine iw_clamp_color3

  !> Clamp a 4-color to the 0->1 interval
  module subroutine iw_clamp_color4(rgba)
    real(c_float), intent(inout) :: rgba(4)

    rgba = min(rgba,1._c_float)
    rgba = max(rgba,0._c_float)

  end subroutine iw_clamp_color4

  !> Draw a dragcolor3 widget with title str and color rgb. If
  !> sameline, draw it in the same line as the last object. If
  !> nolabel, do not show the widget label. Returns true if the color
  !> changed.
  module function iw_coloredit(str,rgb,rgba,sameline,nolabel,nointeraction)
    use interfaces_cimgui
    character(len=*,kind=c_char), intent(in) :: str
    real(c_float), intent(inout), optional :: rgb(3)
    real(c_float), intent(inout), optional :: rgba(4)
    logical, intent(in), optional :: sameline, nolabel, nointeraction
    logical :: iw_coloredit

    character(len=:,kind=c_char), allocatable, target :: str1
    logical :: sameline_, nolabel_, nointeraction_
    integer(c_int) :: flags

    sameline_ = .false.
    if (present(sameline)) sameline_ = sameline
    nolabel_ = .false.
    if (present(nolabel)) nolabel_ = nolabel
    nointeraction_ = .false.
    if (present(nointeraction)) nointeraction_ = nointeraction

    if (sameline_) &
       call igSameLine(0._c_float,-1._c_float)
    str1 = str // c_null_char

    flags = ImGuiColorEditFlags_NoInputs
    if (nolabel_) flags = ImGuiColorEditFlags_NoLabel
    if (nointeraction_) then
       flags = ior(flags,ImGuiColorEditFlags_NoPicker)
       flags = ior(flags,ImGuiColorEditFlags_NoOptions)
       flags = ior(flags,ImGuiColorEditFlags_NoTooltip)
       flags = ior(flags,ImGuiColorEditFlags_NoSidePreview)
       flags = ior(flags,ImGuiColorEditFlags_NoDragDrop)
    end if
    if (present(rgb)) then
       iw_coloredit = igColorEdit3(c_loc(str1),rgb,flags)
       call iw_clamp_color3(rgb)
    elseif (present(rgba)) then
       iw_coloredit = igColorEdit4(c_loc(str1),rgba,flags)
       call iw_clamp_color4(rgba)
    end if

  end function iw_coloredit

  !> Set the cursor X position a distance from the end of the content
  !> region corresponding to ntext characters and nbutton buttons.
  module subroutine iw_setposx_fromend(ntext,nbutton)
    use interfaces_cimgui
    integer, intent(in) :: ntext
    integer, intent(in) :: nbutton

    real(c_float) :: posx

    call igSameLine(0._c_float,-1._c_float)
    posx = iw_calcwidth(ntext,nbutton,from_end=.true.)
    if (posx > igGetCursorPosX()) &
       call igSetCursorPosX(posx)

  end subroutine iw_setposx_fromend

  !> The vertical room the row of buttons at the bottom of a window
  !> needs under the content: iw_setpos_bottomright skips down to leave
  !> exactly this, and iw_bottomrow_begin reserves it under the region.
  module function iw_bottomrow_room()
    use interfaces_cimgui
    use gui_main, only: g
    real(c_float) :: iw_bottomrow_room

    iw_bottomrow_room = igGetTextLineHeightWithSpacing() + g%Style%WindowPadding%y

  end function iw_bottomrow_room

  !> Begin the scrolling child region that holds the content of a
  !> window above its row of buttons at the bottom: it takes all the
  !> height but the row (and the spacing between them), which
  !> iw_setpos_bottomright places after ending the region.
  module subroutine iw_bottomrow_begin()
    use interfaces_cimgui
    use gui_main, only: g

    type(ImVec2) :: sz
    character(len=:,kind=c_char), allocatable, target :: str
    logical :: ldum

    iw_bottomrow_y0 = igGetCursorPosY()
    sz%x = 0._c_float
    sz%y = -(iw_bottomrow_room() + g%Style%ItemSpacing%y)
    str = "##bottomrowregion" // c_null_char
    ldum = igBeginChild_Str(c_loc(str),sz,.false._c_bool,ImGuiWindowFlags_None)
    iw_bottomrow_open = .true.

  end subroutine iw_bottomrow_begin

  !> End the region begun by iw_bottomrow_begin, if it is open, and
  !> record the window height that shows all of its content and the
  !> row of buttons (iw_bottomrow_height).
  module subroutine iw_bottomrow_end()
    use interfaces_cimgui
    use gui_main, only: g

    if (.not.iw_bottomrow_open) return
    ! the content (the cursor is one spacing past its last item), the
    ! spacing before the row, the row and the bottom padding
    iw_bottomrow_height = iw_bottomrow_y0 + igGetCursorPosY() + iw_bottomrow_room() + g%Style%WindowPadding%y
    call igEndChild()
    iw_bottomrow_open = .false.

  end subroutine iw_bottomrow_end

  !> The width of the window being drawn, also from inside a child
  !> region such as the one above the row of buttons (igGetWindowWidth
  !> gives the width of the region there).
  module function iw_window_width()
    use interfaces_cimgui
    real(c_float) :: iw_window_width

    type(ImGuiWindow), pointer :: wptr

    call c_f_pointer(igGetCurrentWindow(),wptr)
    if (c_associated(wptr%RootWindow)) call c_f_pointer(wptr%RootWindow,wptr)
    iw_window_width = wptr%Size%x

  end function iw_window_width

  !> Move the cursor to the bottom of the window and, unless centered, to the
  !> right, leaving room for the trailing widget row: ntext characters of text
  !> and nbutton buttons (as in iw_calcwidth). Used for the final button row of
  !> a dialog, which sits in the bottom-right corner regardless of how much
  !> content is above it. If centered, the row is centered horizontally instead.
  module subroutine iw_setpos_bottomright(ntext,nbutton,ncheck,centered)
    use interfaces_cimgui
    use gui_main, only: g
    integer, intent(in) :: ntext
    integer, intent(in) :: nbutton
    integer, intent(in), optional :: ncheck
    logical, intent(in), optional :: centered

    logical :: centered_
    integer :: ncheck_
    type(ImVec2) :: szavail
    real(c_float) :: skip

    ! the content above the row ends here (see iw_bottomrow_begin)
    call iw_bottomrow_end()

    centered_ = .false.
    if (present(centered)) centered_ = centered
    ncheck_ = 0
    if (present(ncheck)) ncheck_ = ncheck

    call igGetContentRegionAvail(szavail)

    ! horizontal: right-aligned (leaving room for the scrollbar) or centered
    if (centered_) then
       call igSetCursorPosX(0.5_c_float * (igGetWindowWidth() - iw_calcwidth(ntext,nbutton,ncheck_)))
    else
       call igSetCursorPosX(iw_calcwidth(ntext,nbutton,ncheck_,from_end=.true.) - g%Style%ScrollbarSize)
    end if

    ! vertical: skip the remaining space, if there is room for one more
    ! line (recorded in iw_bottom_skip)
    skip = szavail%y - iw_bottomrow_room()
    if (skip > 0._c_float) then
       call igSetCursorPosY(igGetCursorPosY() + skip)
       iw_bottom_skip = iw_bottom_skip + skip
    end if
    iw_bottomrow_ypos = igGetCursorPosY()
    iw_bottomrow_xpos = igGetCursorPosX()

  end subroutine iw_setpos_bottomright

  !> Dim the whole main viewport with a blank, focused, undecorated
  !> window: the background of the overlays shown while the GUI is
  !> blocked by a long calculation (the input console, the critical
  !> points window).
  module subroutine iw_blank_background()
    use interfaces_cimgui
    use gui_main, only: mainvwp, ColorWaitBg
    integer(c_int) :: flags
    type(ImVec2) :: sz
    character(kind=c_char,len=:), allocatable, target :: str1
    logical(c_bool) :: ldum

    flags = ImGuiWindowFlags_NoDecoration
    flags = ior(flags,ImGuiWindowFlags_NoMove)
    flags = ior(flags,ImGuiWindowFlags_NoSavedSettings)
    sz%x = 0._c_float
    sz%y = 0._c_float
    call igSetNextWindowPos(mainvwp%WorkPos,0,sz)
    call igSetNextWindowSize(mainvwp%WorkSize,0)
    call igPushStyleColor_Vec4(ImGuiCol_WindowBg,ColorWaitBg)
    str1 = "##blankbackground" // c_null_char
    ldum = .true.
    call igSetNextWindowFocus()
    ldum = igBegin(c_loc(str1), ldum, flags)
    call igEnd()
    call igPopStyleColor(1)

  end subroutine iw_blank_background

  !> The overlay shown while the GUI is blocked by a long calculation
  !> (a blocking job, drawn in the frame before it runs): a blank
  !> background and a centered window with the title (highlighted),
  !> the info lines, and, if the job can be cancelled with Esc
  !> (gui_main's begin_cancellable), a progress bar (updated during
  !> the job at job_progress_rect) and the Esc message (in red).
  module subroutine iw_wait_overlay(title,info,cancellable)
    use interfaces_cimgui
    use gui_main, only: g, mainvwp, job_progress_on, job_progress_rect, job_progress_vp
    character(len=*), intent(in) :: title
    character(len=*), intent(in) :: info
    logical, intent(in) :: cancellable

    character(len=*), parameter :: escmsg = "Press Esc to cancel."
    character(len=*), parameter :: progmsg = "Preparing..."

    integer(c_int) :: flags
    type(ImVec2) :: pos, sz, pivot, szi, p0
    character(kind=c_char,len=:), allocatable, target :: str1
    logical(c_bool) :: ldum
    real(c_float) :: wid, hbar

    call iw_blank_background()
    job_progress_on = .false.
    job_progress_vp = c_null_ptr

    ! a centered window, sized for its contents: it is only drawn in
    ! one frame, and an auto-resized window is invisible in its first
    str1 = info // c_null_char
    call igCalcTextSize(szi,c_loc(str1),c_null_ptr,.false._c_bool,-1._c_float)
    wid = max(iw_textwidth(title),szi%x)
    sz%y = igGetTextLineHeight() + szi%y + g%Style%ItemSpacing%y
    if (cancellable) then
       hbar = igGetFrameHeight()
       wid = max(wid,iw_textwidth(escmsg))
       sz%y = sz%y + hbar + igGetTextLineHeight() + 2 * g%Style%ItemSpacing%y
    end if
    sz%x = wid + 2 * g%Style%WindowPadding%x
    sz%y = sz%y + 2 * g%Style%WindowPadding%y
    pos%x = mainvwp%Pos%x + mainvwp%Size%x * 0.5_c_float
    pos%y = mainvwp%Pos%y + mainvwp%Size%y * 0.5_c_float
    pivot%x = 0.5_c_float
    pivot%y = 0.5_c_float
    call igSetNextWindowPos(pos,0,pivot)
    call igSetNextWindowSize(sz,0)
    flags = ImGuiWindowFlags_NoDecoration
    flags = ior(flags,ImGuiWindowFlags_NoDocking)
    flags = ior(flags,ImGuiWindowFlags_NoSavedSettings)
    flags = ior(flags,ImGuiWindowFlags_NoFocusOnAppearing)
    flags = ior(flags,ImGuiWindowFlags_NoNav)
    ldum = .true.
    str1 = "##popupwait" // c_null_char
    call igSetNextWindowFocus()
    if (igBegin(c_loc(str1), ldum, flags)) then
       call iw_text(title,highlight=.true.)
       call iw_text(info)
       if (cancellable) then
          call igGetCursorScreenPos(p0)
          job_progress_on = .true.
          job_progress_rect = (/p0%x,p0%y,p0%x+wid,p0%y+hbar/)
          ! (with detachable windows, the overlay is its own OS window
          ! when another one covers the middle of the main window)
          job_progress_vp = igGetWindowViewport()
          str1 = progmsg // c_null_char
          call own_progress_bar(p0%x,p0%y,p0%x+wid,p0%y+hbar,0._c_float,c_loc(str1))
          call igDummy(ImVec2(wid,hbar))
          call iw_text(escmsg,danger=.true.)
       end if
    end if
    call igEnd()

  end subroutine iw_wait_overlay

  !> Draw the header row of the current table, as igTableHeadersRow
  !> does, except that the headers of the columns listed in icol read
  !> the corresponding entry of shorts -- a list of null-terminated
  !> labels -- instead of the names those columns were set up
  !> with. If freezetop, the header row stays in view while the table
  !> scrolls; if autofit, every column is then given the width of its
  !> widest entry. If rclicked is present, it returns whether the
  !> header row was right-clicked, and the caller opens its own
  !> popup instead of the table's context menu (which opening a popup
  !> in the same frame replaces). tooltips: one null-terminated
  !> tooltip per column, in order (empty for none), shown on its header.
  module subroutine iw_table_headers_row(icol,shorts,freezetop,autofit,rclicked,writemenu,ttshown,&
     tooltips)
    use interfaces_cimgui
    integer(c_int), intent(in), optional :: icol(:)
    character(len=*,kind=c_char), intent(in), optional :: shorts
    logical, intent(in), optional :: freezetop
    logical, intent(in), optional :: autofit
    logical, intent(out), optional :: rclicked
    integer, intent(out), optional :: writemenu
    logical, intent(inout), optional :: ttshown
    character(len=*,kind=c_char), intent(in), optional :: tooltips

    integer(c_int) :: i, ncol, ihov
    integer :: k, kshort
    type(c_ptr) :: tbl
    ! the start of ImGui's table structure, for its flags
    type, bind(c) :: table_head
       integer(c_int) :: id
       integer(c_int) :: flags
    end type table_head
    type(table_head), pointer :: thead
    real(c_float) :: rowh, y1
    type(ImVec2) :: pos, mpos
    character(len=:,kind=c_char), allocatable, target :: str
    logical :: freezetop_, autofit_, rclick

    freezetop_ = .false.
    if (present(freezetop)) freezetop_ = freezetop
    autofit_ = .false.
    if (present(autofit)) autofit_ = autofit

    ! keep the header row in view while the table scrolls
    if (freezetop_) call igTableSetupScrollFreeze(0_c_int,1_c_int)

    ! open the header row
    call igGetCursorScreenPos(pos)
    y1 = pos%y
    rowh = igTableGetHeaderRowHeight()
    call igTableNextRow(ImGuiTableRowFlags_Headers,rowh)

    ncol = igTableGetColumnCount()
    do i = 0_c_int, ncol-1_c_int
       if (.not.igTableSetColumnIndex(i)) cycle
       ! an id of its own, so that columns with no label do not collide
       call igPushID_Int(i)

       ! which override this column takes, if any
       kshort = 0
       if (present(icol) .and. present(shorts)) then
          do k = 1, size(icol)
             if (icol(k) == i) then
                kshort = k
                exit
             end if
          end do
       end if

       if (iand(igTableGetColumnFlags(i),ImGuiTableColumnFlags_NoHeaderLabel) /= 0) then
          str = c_null_char
          call igTableHeader(c_loc(str))
       elseif (kshort > 0) then
          str = nth_label(shorts,kshort) // c_null_char
          call igTableHeader(c_loc(str))
       else
          ! the column's own name, handed straight to imgui
          call igTableHeader(igTableGetColumnName_Int(i))
       end if
       ! the tooltip of the header (tooltips: one null-terminated string
       ! per column, in order; an empty one for none)
       if (present(tooltips)) then
          if (igIsItemHovered(ImGuiHoveredFlags_AllowWhenBlockedByPopup)) then
             str = nth_label(tooltips,int(i,4)+1)
             if (len(str) > 0) call iw_tooltip(str,ttshown)
          end if
       end if
       call igPopID()
    end do

    ! a right-click on the header row; on the strip past the last
    ! column, it opens the popup that belongs to no column, as it does
    ! in igTableHeadersRow (unless the caller opens its own)
    call igGetMousePos(mpos)
    ihov = igTableGetHoveredColumn()
    rclick = igIsMouseReleased(1_c_int) .and. ihov >= 0 .and. mpos%y >= y1 .and. mpos%y < y1 + rowh
    if (present(rclicked)) then
       rclicked = rclick
    elseif (rclick .and. ihov == ncol .and. .not.present(writemenu)) then
       call igTableOpenContextMenu(-1_c_int)
    end if

    ! a right-click opens the menu that writes the table as text,
    ! after the entries of the table's own menu, which it replaces
    ! (sizing, ordering, and hiding columns, if the table allows them;
    ! the table is passed: the popup has no current table)
    if (present(writemenu)) then
       writemenu = iw_tblwrite_none
       tbl = igGetCurrentTable()
       str = "##tablewritemenu" // c_null_char
       if (rclick) call igOpenPopup_Str(c_loc(str),ImGuiPopupFlags_None)
       if (igBeginPopup(c_loc(str),ImGuiWindowFlags_None)) then
          call c_f_pointer(tbl,thead)
          if (iand(thead%flags,ior(ImGuiTableFlags_Resizable,ior(ImGuiTableFlags_Reorderable,&
             ImGuiTableFlags_Hideable))) /= 0) then
             call igTableDrawContextMenu(tbl)
             call igSeparator()
          end if
          call iw_table_write_items(writemenu,ttshown)
          call igEndPopup()
       end if
    end if

    ! give every column the width of its widest entry
    if (autofit_) call igTableSetColumnWidthAutoAll(igGetCurrentTable())

  contains
    !> The k-th label (1-based) of a list of null-terminated labels.
    !> Empty if the list has fewer than k of them.
    function nth_label(str,k) result(sub)
      character(len=*,kind=c_char), intent(in) :: str
      integer, intent(in) :: k
      character(len=:,kind=c_char), allocatable :: sub

      integer :: i0, idx, n

      sub = ""
      i0 = 1
      do n = 1, k
         idx = index(str(i0:),c_null_char)
         if (idx == 0) return
         if (n == k) then
            sub = str(i0:i0+idx-2)
            return
         end if
         i0 = i0 + idx
      end do

    end function nth_label

  end subroutine iw_table_headers_row

  !> The entries of a menu that write the current table as text (in an
  !> open popup): to the output window, a text file, or the console
  !> the GUI was launched from (only if there is one). iwrite returns
  !> the choice (iw_tblwrite_*), and is left unchanged otherwise.
  module subroutine iw_table_write_items(iwrite,ttshown)
    use gui_main, only: stdout_console
    integer, intent(inout) :: iwrite
    logical, intent(inout), optional :: ttshown

    if (iw_menuitem("Write to Output")) iwrite = iw_tblwrite_output
    call iw_tooltip("Write the table, as shown (the visible columns, in the order of the&
       & rows), to the output window",ttshown)
    if (iw_menuitem("Write to Text File...")) iwrite = iw_tblwrite_file
    call iw_tooltip("Write the table, as shown, to a text file (chosen in a file browser;&
       & table.txt by default)",ttshown)
    if (iw_menuitem("Write to Console",enabled=stdout_console)) iwrite = iw_tblwrite_console
    if (stdout_console) then
       call iw_tooltip("Write the table, as shown, to the console the GUI was launched from",&
          ttshown)
    else
       call iw_tooltip("Write the table, as shown, to the console the GUI was launched from&
          & (not available: the GUI was not launched from a console)",ttshown,whendisabled=.true.)
    end if

  end subroutine iw_table_write_items

  !> Start capturing the text of the cells of the table being drawn
  !> (see iw_capturing). The table's rows are drawn afterwards; a
  !> clipped table must draw them all.
  module subroutine iw_capture_begin()

    ncap = 0
    if (.not.allocated(cap)) allocate(cap(64))
    iw_capturing = .true.

  end subroutine iw_capture_begin

  !> Record str as the text of the current table cell while capturing
  !> (for the cells drawn without the iw_ widgets, as a raw selectable
  !> with a visible label; label: str is a widget label).
  module subroutine iw_capture_text(str,label)
    character(len=*), intent(in) :: str
    logical, intent(in), optional :: label

    call capture_cell(str,label)

  end subroutine iw_capture_text

  !> Stop capturing without writing anything.
  module subroutine iw_capture_abort()

    ncap = 0
    iw_capturing = .false.

  end subroutine iw_capture_abort

  !> Stop capturing and write the captured table as text to unit lu
  !> (inside the table, before igEndTable): a line with title (unless
  !> empty), the header (the names of the columns), and the rows in
  !> the order they were drawn. Only the enabled columns with some text
  !> in their cells; numeric columns are right-aligned, the others
  !> left-aligned. ierr: the iostat of the writes.
  module subroutine iw_capture_end(lu,title,ierr)
    use interfaces_cimgui
    use c_interface_module, only: C_F_string_alloc
    use types, only: vstring
    integer, intent(in) :: lu
    character(len=*), intent(in) :: title
    integer, intent(out) :: ierr

    integer :: i, k, m, nr, nk, ncol, lastrow
    integer, allocatable :: colmap(:), wid(:)
    type(vstring), allocatable :: txt(:,:), hdr(:)
    character(len=:), allocatable :: name, line, pad
    logical, allocatable :: hastext(:), isnum(:)
    integer(c_int) :: flags

    ierr = 0
    iw_capturing = .false.

    ! the columns: enabled and with some text (colmap: the table
    ! column to the written column, 0 if left out)
    ncol = igTableGetColumnCount()
    allocate(colmap(0:ncol-1),hastext(0:ncol-1),hdr(ncol))
    hastext = .false.
    do i = 1, ncap
       if (cap(i)%col >= 0 .and. cap(i)%col < ncol) hastext(cap(i)%col) = .true.
    end do
    colmap = 0
    nk = 0
    do i = 0, ncol-1
       flags = igTableGetColumnFlags(i)
       if (iand(flags,ImGuiTableColumnFlags_IsEnabled) == 0) cycle
       name = ""
       if (iand(flags,ImGuiTableColumnFlags_NoHeaderLabel) == 0) then
          call C_F_string_alloc(igTableGetColumnName_Int(i),name)
          name = strip_id(name)
       end if
       if (.not.hastext(i)) cycle
       nk = nk + 1
       colmap(i) = nk
       hdr(nk)%s = name
    end do

    ! the rows: the captures come in the order the rows were drawn
    nr = 0
    lastrow = -huge(1)
    do i = 1, ncap
       if (cap(i)%row /= lastrow) nr = nr + 1
       lastrow = cap(i)%row
    end do

    ! the cells: header, then the rows (the texts of a cell joined)
    allocate(txt(0:nr,nk))
    do m = 1, nk
       txt(0,m)%s = hdr(m)%s
       do k = 1, nr
          txt(k,m)%s = ""
       end do
    end do
    k = 0
    lastrow = -huge(1)
    do i = 1, ncap
       if (cap(i)%row /= lastrow) k = k + 1
       lastrow = cap(i)%row
       m = 0
       if (cap(i)%col >= 0 .and. cap(i)%col < ncol) m = colmap(cap(i)%col)
       if (m == 0) cycle
       if (len(txt(k,m)%s) > 0) then
          txt(k,m)%s = txt(k,m)%s // " " // cap(i)%s
       else
          txt(k,m)%s = cap(i)%s
       end if
    end do
    ncap = 0

    ! the width (in characters) and alignment of each column
    allocate(wid(nk),isnum(nk))
    do m = 1, nk
       wid(m) = 0
       isnum(m) = .true.
       do k = 0, nr
          wid(m) = max(wid(m),nchars(txt(k,m)%s))
          if (k > 0 .and. len(txt(k,m)%s) > 0) isnum(m) = isnum(m) .and. is_number(txt(k,m)%s)
       end do
    end do

    ! write
    if (len_trim(title) > 0) write (lu,'("* ",A)',iostat=ierr) trim(title)
    if (nk == 0) nr = -1
    do k = 0, nr
       if (ierr /= 0) exit
       line = ""
       do m = 1, nk
          pad = repeat(" ",wid(m)-nchars(txt(k,m)%s))
          if (isnum(m) .and. k > 0) then
             line = line // pad // txt(k,m)%s
          else
             line = line // txt(k,m)%s // pad
          end if
          if (m < nk) line = line // "  "
       end do
       write (lu,'(A)',iostat=ierr) trim(line)
    end do
    if (ierr == 0) write (lu,'(A)',iostat=ierr) ""

  contains
    !> Whether str is a number (digits, sign, point, exponent).
    logical function is_number(str)
      character(len=*), intent(in) :: str

      real*8 :: x
      integer :: ios

      is_number = (verify(str,"0123456789+-.eEdD") == 0)
      if (is_number) then
         read (str,*,iostat=ios) x
         is_number = (ios == 0)
      end if

    end function is_number

    !> The number of characters in str (trailing blanks excluded):
    !> the bytes that do not continue a UTF-8 character.
    integer function nchars(str)
      character(len=*), intent(in) :: str

      integer :: j

      nchars = 0
      do j = 1, len_trim(str)
         if (iand(ichar(str(j:j)),192) /= 128) nchars = nchars + 1
      end do

    end function nchars
  end subroutine iw_capture_end

  !> Read the sort column (sortcid, the column's user id) and
  !> direction (sortdir) of the current sortable table; defcid and
  !> ascending if no column is sorted. Returns whether the sort
  !> changed since it was last consumed; if consume, it is marked as
  !> seen.
  module function iw_table_sort_specs(sortcid,sortdir,defcid,consume) result(dirty)
    use interfaces_cimgui
    integer(c_int), intent(inout) :: sortcid, sortdir
    integer(c_int), intent(in) :: defcid
    logical, intent(in) :: consume
    logical :: dirty

    type(c_ptr) :: ptrc
    type(ImGuiTableSortSpecs), pointer :: sortspecs
    type(ImGuiTableColumnSortSpecs), pointer :: colspecs

    dirty = .false.
    ptrc = igTableGetSortSpecs()
    if (.not.c_associated(ptrc)) return
    call c_f_pointer(ptrc,sortspecs)
    if (c_associated(sortspecs%Specs)) then
       call c_f_pointer(sortspecs%Specs,colspecs)
       sortcid = colspecs%ColumnUserID
       sortdir = colspecs%SortDirection
       dirty = sortspecs%SpecsDirty
       if (consume) sortspecs%SpecsDirty = .false.
    else
       sortcid = defcid
       sortdir = 1
    end if

  end function iw_table_sort_specs

  !> Set up one column of the current table, wrapping
  !> igTableSetupColumn. The column is identified either by id, or by
  !> icol, a counter that is incremented and then used as the id (so
  !> successive calls number the columns from the caller's starting
  !> value). If sortid and icolsort are given, record in icolsort the
  !> sorting key sortid associated with this column. flags =
  !> ImGuiTableColumnFlags_* (default: None). width = initial width or
  !> weight (default: 0, automatic). label is both the header of the
  !> column and its entry in the popup that shows and hides columns;
  !> iw_table_headers_row draws a header shorter than that entry,
  !> where the two have to differ.
  module subroutine iw_table_column(label,id,icol,sortid,icolsort,flags,width)
    use interfaces_cimgui
    character(len=*,kind=c_char), intent(in) :: label
    integer(c_int), intent(in), optional :: id
    integer, intent(inout), optional :: icol
    integer, intent(in), optional :: sortid
    integer, intent(inout), optional :: icolsort(0:)
    integer(c_int), intent(in), optional :: flags
    real(c_float), intent(in), optional :: width

    character(len=:,kind=c_char), allocatable, target :: str1
    integer(c_int) :: flags_, id_
    real(c_float) :: width_

    ! process options
    flags_ = ImGuiTableColumnFlags_None
    if (present(flags)) flags_ = flags
    width_ = 0._c_float
    if (present(width)) width_ = width

    ! column id: advance the counter if one was given
    id_ = 0_c_int
    if (present(icol)) then
       icol = icol + 1
       id_ = int(icol,c_int)
    elseif (present(id)) then
       id_ = id
    end if

    ! record the sorting key for this column
    if (present(sortid) .and. present(icolsort)) &
       icolsort(id_) = sortid

    ! not trimmed: some column labels carry a significant trailing blank
    str1 = label // c_null_char
    call igTableSetupColumn(c_loc(str1),flags_,width_,id_)

  end subroutine iw_table_column

  !> Begin a menu with the given label, wrapping igBeginMenu. enabled = whether
  !> the menu can be opened (default: true). If emphasis, write the menu label
  !> in the emphasis color (the menu entries themselves are not colored). If it
  !> returns .true., the caller must close the menu with igEndMenu.
  module function iw_beginmenu(label,enabled,emphasis)
    use interfaces_cimgui
    use gui_main, only: ColorEmphasisText
    character(len=*,kind=c_char), intent(in) :: label
    logical, intent(in), optional :: enabled
    logical, intent(in), optional :: emphasis
    logical :: iw_beginmenu

    character(len=:,kind=c_char), allocatable, target :: str1
    logical(c_bool) :: enabled_
    logical :: emphasis_

    enabled_ = .true._c_bool
    if (present(enabled)) enabled_ = logical(enabled,c_bool)
    emphasis_ = .false.
    if (present(emphasis)) emphasis_ = emphasis

    str1 = trim(label) // c_null_char
    if (emphasis_) call igPushStyleColor_Vec4(ImGuiCol_Text,ColorEmphasisText)
    iw_beginmenu = logical(igBeginMenu(c_loc(str1),enabled_))
    if (emphasis_) call igPopStyleColor(1_c_int)

  end function iw_beginmenu

  !> Begin a tab item with the given label, wrapping igBeginTabItem. flags =
  !> ImGuiTabItemFlags_* (default: None). If it returns .true., the caller must
  !> close the tab item with igEndTabItem.
  module function iw_begintabitem(label,flags)
    use interfaces_cimgui
    character(len=*,kind=c_char), intent(in) :: label
    integer(c_int), intent(in), optional :: flags
    logical :: iw_begintabitem

    character(len=:,kind=c_char), allocatable, target :: str1
    integer(c_int) :: flags_

    flags_ = ImGuiTabItemFlags_None
    if (present(flags)) flags_ = flags

    str1 = trim(label) // c_null_char
    iw_begintabitem = logical(igBeginTabItem(c_loc(str1),c_null_ptr,flags_))

  end function iw_begintabitem

  !> Whether the keybinding to close a dialog fired this frame: the OK or close
  !> binding while the dialog is focused (pass w%focused() in focused), or the
  !> close-all binding regardless of focus. If okcloses is false, the OK binding
  !> is not a close event; use it in dialogs whose OK action does not always
  !> close the window, and that handle the OK binding themselves.
  module function iw_close_event(focused,okcloses)
    use keybindings, only: is_bind_event, BIND_OK_FOCUSED_DIALOG, BIND_CLOSE_FOCUSED_DIALOG,&
       BIND_CLOSE_ALL_DIALOGS
    logical, intent(in) :: focused
    logical, intent(in), optional :: okcloses
    logical :: iw_close_event

    logical :: okcloses_

    okcloses_ = .true.
    if (present(okcloses)) okcloses_ = okcloses

    iw_close_event = (focused .and. ((okcloses_ .and. is_bind_event(BIND_OK_FOCUSED_DIALOG)) .or.&
       is_bind_event(BIND_CLOSE_FOCUSED_DIALOG))) .or. is_bind_event(BIND_CLOSE_ALL_DIALOGS)

  end function iw_close_event

  !> Calculate the height of nline text lines and npadline padded lines:
  !>   frame-line1-frame-itemspace-frame-line2-frame-windowpad
  !> If endpad, add the end window padding
  module function iw_calcheight(npadline,nline,endpad)
    use interfaces_cimgui
    use gui_main, only: g
    integer, intent(in) :: npadline
    integer, intent(in) :: nline
    logical, intent(in), optional :: endpad
    real(c_float) :: iw_calcheight

    logical :: endpad_

    endpad_ = .false.
    if (present(endpad)) endpad_ = endpad

    iw_calcheight = nline * igGetTextLineHeight() + &
       npadline * (igGetTextLineHeight() + 2 * g%Style%FramePadding%y) + &
       (npadline+nline - 1) * g%Style%ItemSpacing%y
    if (endpad_) iw_calcheight = iw_calcheight + g%Style%WindowPadding%y

  end function iw_calcheight

  !> Calculate the width of ntext characters, nbutton buttons, and ncheck
  !> checkboxes (a checkbox is a tick box one frame high plus the gap to its
  !> label, so it is wider than a button with the same label).
  !>
  !> SomeText    |  Button1  |    |  Button2  |  ||--end of window
  !>             ^--^     ^--^    ^--^     ^--^    <-- FramePadding.x
  !>        ^----^           ^----^                <-- ItemSpacing.x
  !>                                          ^--^ <-- WindowPadding.x
  !>
  !> If from_end, return the position to place the cursor at the
  !> calculated distance from the end of the window, or the current
  !> position if it is negative.
  module function iw_calcwidth(ntext,nbutton,ncheck,from_end)
    use interfaces_cimgui
    use gui_main, only: g
    integer, intent(in) :: ntext
    integer, intent(in) :: nbutton
    integer, intent(in), optional :: ncheck
    logical, intent(in), optional :: from_end
    real(c_float) :: iw_calcwidth

    integer :: ncheck_, nitem
    type(ImGuiWindow), pointer :: wptr

    ncheck_ = 0
    if (present(ncheck)) ncheck_ = ncheck

    ! calculate width: the text, plus the frame padding of each button, plus
    ! the tick box and label gap of each checkbox, plus the spacing between
    ! consecutive items
    iw_calcwidth = iw_textwidth(repeat(" ",ntext))
    nitem = nbutton + ncheck_
    if (nbutton > 0) &
       iw_calcwidth = iw_calcwidth + nbutton * (2 * g%Style%FramePadding%x)
    if (ncheck_ > 0) &
       iw_calcwidth = iw_calcwidth + ncheck_ * (igGetTextLineHeight() + &
          2 * g%Style%FramePadding%y + g%Style%ItemInnerSpacing%x)
    if (nitem > 0) &
       iw_calcwidth = iw_calcwidth + (nitem - 1) * g%Style%ItemSpacing%x
    if (present(from_end)) then
       if (from_end) then
          ! the padding of the window being drawn: none in the region
          ! above a row of buttons (see iw_bottomrow_begin)
          call c_f_pointer(igGetCurrentWindow(),wptr)
          iw_calcwidth = igGetWindowWidth() - wptr%WindowPadding%x - iw_calcwidth
       end if
    end if
    iw_calcwidth = max(iw_calcwidth,0._c_float)

  end function iw_calcwidth

  !> Width of text str as the current font draws it.
  module function iw_textwidth(str) result(wid)
    use interfaces_cimgui
    character(len=*), intent(in) :: str
    real(c_float) :: wid

    character(kind=c_char,len=:), allocatable, target :: s
    type(ImVec2) :: sz

    s = str // c_null_char
    call igCalcTextSize(sz,c_loc(s),c_null_ptr,.false._c_bool,-1._c_float)
    wid = sz%x

  end function iw_textwidth

  !> Simple combo with title str. stropt contains the options
  !> separated by \0 and terminated by \0. ival is the current value
  !> of the combo. sameline = place it in the same line as the last
  !> item. samline_nospace = like sameline, but no extra
  !> space. changed = returns true if the combo option
  !> changed. noarrow = hide the arrow on the right of the combo.
  !> tooltips_nowrap = the option tooltips are not word-wrapped (text
  !> laid out by the caller). tooltips_hltitle = the first line of each
  !> option tooltip is a title, drawn in the highlight color.
  !> tooltips = a description of each option, in the format of stropt:
  !> shown when hovering the option in the open combo, and the one of
  !> the current option when hovering the closed combo (ttshown = the
  !> tooltip flag). disabled = the options (in order; those beyond its
  !> size are not) that are greyed out and cannot be chosen; they keep
  !> their tooltips.
  module subroutine iw_combo_simple(str,stropt,ival,sameline,sameline_nospace,changed,noarrow,startsatone,&
     tooltips,ttshown,tooltips_nowrap,tooltips_hltitle,disabled)
    use interfaces_cimgui
    use types, only: realloc
    character(len=*,kind=c_char), intent(in) :: str
    character(len=*,kind=c_char), intent(in) :: stropt
    integer, intent(inout) :: ival
    logical, intent(in), optional :: sameline
    logical, intent(in), optional :: sameline_nospace
    logical, intent(out), optional :: changed
    logical, intent(in), optional :: noarrow
    logical, intent(in), optional :: startsatone
    character(len=*,kind=c_char), intent(in), optional :: tooltips
    logical, intent(inout), optional :: ttshown
    logical, intent(in), optional :: tooltips_nowrap
    logical, intent(in), optional :: tooltips_hltitle
    logical, intent(in), optional :: disabled(:)

    type(ImVec2) :: szero
    character(len=:,kind=c_char), allocatable, target :: str1, str2, preview
    character(len=:,kind=c_char), allocatable, target :: stropt1
    logical :: sameline_, sameline_nospace_, noarrow_, isdis
    integer :: ll, maxlen, nword, i, iselect, off, ival0
    integer(c_int) :: flags
    integer, allocatable :: idx(:)
    logical(c_bool) :: selected

    ! process input options
    noarrow_ = .false.
    if (present(noarrow)) noarrow_ = noarrow
    ! offset for 1-based indexing (ival=1 selects the first element); work internally with 0-based ival0
    off = 0
    if (present(startsatone)) then
       if (startsatone) off = 1
    end if
    ival0 = ival - off
    sameline_ = .false.
    if (present(sameline)) sameline_ = sameline
    sameline_nospace_ = .false.
    if (present(sameline_nospace)) sameline_nospace_ = sameline_nospace
    szero%x = 0
    szero%y = 0

    ! strip null chars from the options string
    str1 = str // c_null_char
    stropt1 = stropt
    do while (.true.)
       ll = len(stropt1)
       if (index(stropt1,c_null_char,back=.true.) == ll) then
          stropt1 = stropt1(1:ll-1)
       else
          exit
       end if
    end do
    stropt1 = stropt1 // c_null_char

    ! number of words and indices of the nulls
    allocate(idx(20))
    preview = c_null_char
    nword = 0
    idx(1) = 0
    maxlen = 0
    do i = 1, len(stropt1)
       if (stropt1(i:i) == c_null_char) then
          nword = nword + 1
          if (nword+1 > size(idx,1)) call realloc(idx,2*nword)
          idx(nword+1) = i
          if (ival0+1 == nword) preview = stropt1(idx(nword)+1:i-1) // c_null_char
          maxlen = max(maxlen,i-1-idx(nword))
       end if
    end do

    ! same line
    if (sameline_) call igSameLine(0._c_float,-1._c_float)
    if (sameline_nospace_) call igSameLine(0._c_float,0._c_float)

    ! display the combo
    if (noarrow_) then
       call igSetNextItemWidth(iw_calcwidth(maxlen+1,0))
    else
       call igSetNextItemWidth(iw_calcwidth(maxlen+4,0))
    end if
    iselect = ival0
    flags = ImGuiComboFlags_None
    if (noarrow_) flags = ior(flags,ImGuiComboFlags_NoArrowButton)
    if (igBeginCombo(c_loc(str1),c_loc(preview),flags)) then
       do i = 1, nword
          str2 = stropt1(idx(i)+1:idx(i+1)-1) // c_null_char
          selected = (i == ival0+1)
          ! (two options with the same text are two items)
          call igPushID_Int(int(i,c_int))
          isdis = .false.
          if (present(disabled)) then
             if (i <= size(disabled)) isdis = disabled(i)
          end if
          if (igSelectable_Bool(c_loc(str2),selected,&
             merge(ImGuiSelectableFlags_Disabled,ImGuiSelectableFlags_None,isdis),szero)) &
             iselect = i-1
          if (present(tooltips)) call option_tooltip(i,isdis)
          if (selected) &
             call igSetItemDefaultFocus()
          call igPopID()
       end do
       call igEndCombo()
    elseif (present(tooltips)) then
       ! the closed combo: the description of the current option
       call option_tooltip(ival0+1,.false.)
    end if
    if (present(changed)) changed = (ival0 /= iselect)
    ival = iselect + off

  contains
    !> The tooltip of option k (1-based) from tooltips, if it has one
    !> (dis: the option is disabled).
    subroutine option_tooltip(k,dis)
      integer, intent(in) :: k
      logical, intent(in) :: dis

      integer :: j, n, j0

      n = 0
      j0 = 0
      do j = 1, len(tooltips) + 1
         if (j <= len(tooltips)) then
            if (tooltips(j:j) /= c_null_char) cycle
         end if
         n = n + 1
         if (n == k) then
            if (j - 1 > j0) call iw_tooltip(tooltips(j0+1:j-1),ttshown,nowrap=tooltips_nowrap,&
               whendisabled=dis,hltitle=tooltips_hltitle)
            return
         end if
         j0 = j
      end do

    end subroutine option_tooltip

  end subroutine iw_combo_simple

  !> Draw a radio button with title str. If bool and boolval are given
  !> associated with logical bool and with value boolval. If int and
  !> intval are presented, associated with integer int and with value
  !> intval
  module function iw_radiobutton(str,bool,boolval,int,intval,sameline)
    use interfaces_cimgui
    character(len=*,kind=c_char), intent(in) :: str
    logical, intent(inout), optional :: bool
    logical, intent(in), optional :: boolval
    integer(c_int), intent(inout), optional :: int
    integer(c_int), intent(in), optional :: intval
    logical, intent(in), optional :: sameline
    logical :: iw_radiobutton

    character(len=:,kind=c_char), allocatable, target :: str1
    logical :: sameline_

    iw_radiobutton = .false.
    sameline_ = .false.
    if (present(sameline)) sameline_ = sameline

    if (sameline_) &
       call igSameLine(0._c_float,-1._c_float)
    str1 = str // c_null_char
    if (present(bool).and.present(boolval)) then
       if (igRadioButton_Bool(c_loc(str1),logical(bool.eqv.boolval,c_bool))) then
          bool = boolval
          iw_radiobutton = .true.
       end if
    elseif (present(int).and.present(intval)) then
       if (igRadioButton_IntPtr(c_loc(str1),int,intval)) iw_radiobutton = .true.
    end if

  end function iw_radiobutton

  !> Draw an integer stepper widget: an optional left label, a "-"
  !> button (decrement by one), an integer input field, and a "+" button
  !> (increment by one). ival is the value, modified in place. The
  !> built-in input steppers are suppressed; the field width is sized to
  !> the number of digits (ndigit, or computed from ival if absent). The
  !> value is clamped to [minval,maxval] (whichever is present). sameline
  !> draws the widget in the same line as the previous one. If notlive
  !> is present and true, the input commits only on Enter. If tooltip is
  !> present, it is shown when hovering over the input field or either
  !> button. If norepeat is present and true, a button held down steps
  !> only once (for a value whose change is costly to apply). Returns
  !> .true. if the value changed.
  module function iw_intstepper(str,ival,label,minval,maxval,ndigit,sameline,notlive,flags,tooltip,&
     norepeat)
    use interfaces_cimgui
    use gui_main, only: g
    character(len=*,kind=c_char), intent(in) :: str
    integer(c_int), intent(inout) :: ival
    character(len=*,kind=c_char), intent(in), optional :: label
    integer(c_int), intent(in), optional :: minval, maxval
    integer, intent(in), optional :: ndigit
    logical, intent(in), optional :: sameline
    logical, intent(in), optional :: notlive
    integer(c_int), intent(in), optional :: flags
    character(len=*,kind=c_char), intent(in), optional :: tooltip
    logical, intent(in), optional :: norepeat
    logical :: iw_intstepper

    logical :: sameline_, ldum, repeat_
    integer :: nd
    integer(c_int) :: old
    logical, save :: ttshown = .false.

    old = ival
    sameline_ = .false.
    if (present(sameline)) sameline_ = sameline
    repeat_ = .true.
    if (present(norepeat)) repeat_ = .not.norepeat

    ! field width (number of digits)
    if (present(ndigit)) then
       nd = ndigit
    else
       nd = ceiling(log10(max(ival,1_c_int) + 0.1))
    end if

    ! optional left label (tight against the "-" button)
    if (sameline_) call igSameLine(0._c_float,-1._c_float)
    if (present(label)) then
       call iw_text(label,alignframe=.true.)
       call igSameLine(0._c_float,g%Style%FramePadding%x)
    end if

    ! "-" button / input field / "+" button (buttons auto-repeat when held, unless norepeat); the "_" after
    ! the "##" keeps a str that starts with "#" from making "###", which would give the
    ! three the same ID (ImGui hashes only what follows "###"). The input field
    ! reuses iw_inputint so it inherits the notlive/flags handling (and its no-loss commit).
    call igPushButtonRepeat(logical(repeat_,c_bool))
    if (iw_button("-##_" // str)) ival = ival - 1
    if (present(tooltip)) call iw_tooltip(tooltip,ttshown)
    call igSameLine(0._c_float,0.5_c_float*g%Style%FramePadding%x)
    ldum = iw_inputint("##_" // str,ival,width=nd,notlive=notlive,flags=flags)
    if (present(tooltip)) call iw_tooltip(tooltip,ttshown)
    call igSameLine(0._c_float,0.5_c_float*g%Style%FramePadding%x)
    if (iw_button("+##_" // str)) ival = ival + 1
    if (present(tooltip)) call iw_tooltip(tooltip,ttshown)
    call igPopButtonRepeat()

    ! clamp and report change
    if (present(minval)) ival = max(ival,minval)
    if (present(maxval)) ival = min(ival,maxval)
    iw_intstepper = (ival /= old)

  end function iw_intstepper

  !> Draw a checkbox with title str. The value of the checkbox is
  !> associated with bool. sameline = draw it in the same line as the
  !> previous widget. labelleft = write the title (the part of str
  !> before ##) to the left of the box instead of to its right, as a
  !> label aligned to the frame. gap = in the same line, after the
  !> wider space that separates label-widget pairs.
  module function iw_checkbox(str,bool,sameline,highlight,labelleft,gap)
    use interfaces_cimgui
    use gui_main, only: ColorHighlightText
    character(len=*,kind=c_char), intent(in) :: str
    logical, intent(inout) :: bool
    logical, intent(in), optional :: sameline
    logical, intent(in), optional :: highlight
    logical, intent(in), optional :: labelleft
    logical, intent(in), optional :: gap
    logical :: iw_checkbox

    logical :: sameline_, labelleft_, gap_
    character(len=:,kind=c_char), allocatable, target :: str1
    logical(c_bool) :: bool_
    logical :: highlight_

    iw_checkbox = .false.
    bool_ = logical(bool,c_bool)
    sameline_ = .false.
    highlight_ = .false.
    labelleft_ = .false.
    gap_ = .false.
    if (present(sameline)) sameline_ = sameline
    if (present(highlight)) highlight_ = highlight
    if (present(labelleft)) labelleft_ = labelleft
    if (present(gap)) gap_ = gap
    call pair_sameline(sameline_,gap_)

    ! the label on the left: the text and the box (with its label
    ! hidden; ## + the whole str keeps the ID unique) are one item, a
    ! group, so a tooltip covers both, and clicking the text toggles
    ! the box
    if (labelleft_) then
       call igBeginGroup()
       call iw_text(strip_id(str),alignframe=.true.,highlight=highlight_)
       if (igIsItemHovered(ImGuiHoveredFlags_None) .and. igIsMouseClicked(ImGuiMouseButton_Left,.false._c_bool)) then
          bool_ = .not.bool_
          iw_checkbox = .true.
       end if
       call igSameLine(0._c_float,-1._c_float)
       str1 = "##" // str // c_null_char
    else
       str1 = str // c_null_char
    end if

    if (highlight_) &
       call igPushStyleColor_Vec4(ImGuiCol_Text,ColorHighlightText)
    iw_checkbox = igCheckbox(c_loc(str1),bool_) .or. iw_checkbox
    bool = logical(bool_)
    if (highlight_) &
       call igPopStyleColor(1)
    if (labelleft_) call igEndGroup()

  end function iw_checkbox

  !> Draw text. highlight = use the highlight color. danger = use the
  !> danger color. disabled = use the disabled font. sameline = draw
  !> it in the same line as the previous widget. sameline_nospace =
  !> draw it in the same line adjacent to the previous item. noadvance
  !> = do not advance the cursor after writing. centered = center the
  !> text in the window. nocapture = the text is not part of the table
  !> cell it is in, when the table is written as text.
  !> rgba = use this color for the text. gap = draw it in the same
  !> line, after the wider space that separates label-widget pairs
  !> (the text is the label of the next widget). wrap = wrap at the
  !> window edge; not for tooltips or popups (auto-resize windows
  !> measure edge-wrapped text one word per line in their hidden first
  !> frame and show up that tall for a frame): push
  !> igPushTextWrapPos(iw_tooltip_wrapwidth()) there instead, as
  !> iw_tooltip does.
  module subroutine iw_text(str,highlight,danger,disabled,sameline,sameline_nospace,&
     noadvance,centered,alignframe,rgb,rgba,wrap,nocapture,gap)
    use interfaces_cimgui
    use gui_main, only: g, ColorHighlightText, ColorDangerText
    character(len=*,kind=c_char), intent(in) :: str
    logical, intent(in), optional :: highlight
    logical, intent(in), optional :: danger
    logical, intent(in), optional :: disabled
    logical, intent(in), optional :: sameline
    logical, intent(in), optional :: sameline_nospace
    logical, intent(in), optional :: noadvance
    logical, intent(in), optional :: centered
    logical, intent(in), optional :: alignframe
    real(c_float), intent(in), optional :: rgb(3)
    real(c_float), intent(in), optional :: rgba(4)
    logical, intent(in), optional :: wrap
    logical, intent(in), optional :: nocapture
    logical, intent(in), optional :: gap

    character(len=:,kind=c_char), allocatable, target :: str1

    logical :: highlight_, danger_, disabled_, sameline_, sameline_nospace_
    logical :: noadvance_, centered_, alignframe_, wrap_, gap_
    logical :: pushedcolor
    real(c_float) :: pos, wwidth, twidth
    type(ImVec4) :: col

    ! the text of the table cell (unless nocapture: a decoration)
    call capture_cell(str,skip=nocapture)
    highlight_ = .false.
    danger_ = .false.
    sameline_ = .false.
    sameline_nospace_ = .false.
    disabled_ = .false.
    noadvance_ = .false.
    centered_ = .false.
    alignframe_ = .false.
    wrap_ = .false.
    gap_ = .false.
    if (present(wrap)) wrap_ = wrap
    if (present(gap)) gap_ = gap
    if (present(highlight)) highlight_ = highlight
    if (present(danger)) danger_ = danger
    if (present(sameline)) sameline_ = sameline
    if (present(sameline_nospace)) sameline_nospace_ = sameline_nospace
    if (present(disabled)) disabled_ = disabled
    if (present(noadvance)) noadvance_ = noadvance
    if (present(centered)) centered_ = centered
    if (present(alignframe)) alignframe_ = alignframe

    str1 = str // c_null_char
    if (alignframe_) call igAlignTextToFramePadding()
    if (noadvance_) pos = igGetCursorPosX()
    call pair_sameline(sameline_,gap_)
    if (sameline_nospace_) call igSameLine(0._c_float,0._c_float)
    if (centered_) then
       wwidth = igGetWindowWidth()
       twidth = iw_textwidth(str)
       call igSetCursorPosX((wwidth - twidth) * 0.5_c_float)
    end if
    pushedcolor = .true.
    if (disabled_) then
       col = g%Style%Colors(ImGuiCol_TextDisabled+1)
    elseif (highlight_) then
       col = ColorHighlightText
    elseif (danger_) then
       col = ColorDangerText
    elseif (present(rgb)) then
       col = ImVec4(rgb(1),rgb(2),rgb(3),1._c_float)
    elseif (present(rgba)) then
       col = ImVec4(rgba(1),rgba(2),rgba(3),rgba(4))
    else
       pushedcolor = .false.
    end if
    if (pushedcolor) call igPushStyleColor_Vec4(ImGuiCol_Text,col)
    ! wrap at the window edge if requested
    if (wrap_) call igPushTextWrapPos(0._c_float)
    ! unformatted: the text is data, not a printf format string
    call igTextUnformatted(c_loc(str1),c_null_ptr)
    if (wrap_) call igPopTextWrapPos()
    if (pushedcolor) call igPopStyleColor(1)
    if (noadvance_) then
       call igSameLine(0._c_float,0._c_float)
       call igSetCursorPosX(pos)
    end if

  end subroutine iw_text

  !> Draw a section title: the text str in the highlight color,
  !> followed by a horizontal separator line to the right edge of the
  !> window (like ImGui's SeparatorText), with some space above it.
  !> If sec is present, a triangle before the title opens and closes
  !> the section (sec%open; the caller draws the body only if open)
  !> and, if hasmore, a More/Less button after the title of an open
  !> section flips sec%more (the section shows its less common
  !> settings when true).
  module subroutine iw_separatortext(str,sec,hasmore)
    use interfaces_cimgui
    character(len=*,kind=c_char), intent(in) :: str
    type(iw_section), intent(inout), optional :: sec
    logical, intent(in), optional :: hasmore

    type(ImVec2) :: p0, p1, avail, sz
    integer(c_int) :: col
    real(c_float) :: hline, pos
    logical :: hasmore_
    character(len=:,kind=c_char), allocatable, target :: str1

    hasmore_ = .false.
    if (present(hasmore)) hasmore_ = hasmore
    call igSpacing()

    ! the triangle that opens and closes the section: the text, with
    ! an invisible button on it
    if (present(sec)) then
       pos = igGetCursorPosX()
       call iw_text(merge("▼","▶",sec%open),highlight=.true.)
       call igSameLine(0._c_float,-1._c_float)
       call igSetCursorPosX(pos)
       str1 = "##separatortextopen" // str // c_null_char
       sz%x = iw_calcwidth(1,1)
       sz%y = iw_calcheight(1,0)
       if (igInvisibleButton(c_loc(str1),sz,ImGuiButtonFlags_None)) sec%open = .not.sec%open
       call igSameLine(0._c_float,-1._c_float)
    end if
    call iw_text(str,highlight=.true.)

    ! the More/Less button: a small button, as tall as the text
    if (present(sec) .and. hasmore_) then
       if (sec%open) then
          str1 = merge("Less","More",sec%more) // "##separatortextmore" // str // c_null_char
          call igSameLine(0._c_float,-1._c_float)
          if (igSmallButton(c_loc(str1))) sec%more = .not.sec%more
       end if
    end if

    ! the line, at the middle of the text, from the cursor to the
    ! right edge (none if the window is narrower than the title)
    call igSameLine(0._c_float,-1._c_float)
    hline = igGetTextLineHeight()
    call igGetCursorScreenPos(p0)
    call igGetContentRegionAvail(avail)
    avail%x = max(avail%x,0._c_float)
    p0%y = p0%y + 0.5_c_float * hline
    p1 = ImVec2(p0%x + avail%x,p0%y)
    col = igGetColorU32_Col(ImGuiCol_Separator,1._c_float)
    call ImDrawList_AddLine(igGetWindowDrawList(),p0,p1,col,1._c_float)

    ! finish the line
    call igDummy(ImVec2(avail%x,hline))

  end subroutine iw_separatortext

  !> Height taken in a layout by the title of a section that opens
  !> and closes (iw_separatortext with sec): the spacing above it,
  !> the line, as tall as the button on its triangle (a frame), and
  !> the spacing below. If plain, the title of a section that does
  !> not (iw_separatortext without sec), whose line is as tall as the
  !> text.
  module function iw_separatortext_height(plain)
    use interfaces_cimgui
    use gui_main, only: g
    logical, intent(in), optional :: plain
    real(c_float) :: iw_separatortext_height

    logical :: plain_

    plain_ = .false.
    if (present(plain)) plain_ = plain
    if (plain_) then
       iw_separatortext_height = igGetTextLineHeight() + 2._c_float * g%Style%ItemSpacing%y
    else
       iw_separatortext_height = iw_calcheight(1,0) + 2._c_float * g%Style%ItemSpacing%y
    end if

  end function iw_separatortext_height

  !> Create a menu item with the given label. If keybind is present
  !> use the key bind text as shortcut. If selected, mark the menu
  !> item as selected (default = false). If enabled, mark the menu
  !> item as enabled (default = true).
  module function iw_menuitem(label,keybind,selected,enabled,shortcut_text,danger)
    use interfaces_cimgui
    use keybindings, only: get_bind_keyname
    use gui_main, only: ColorDangerText
    character(len=*,kind=c_char), intent(in) :: label
    integer, intent(in), optional :: keybind
    logical, intent(in), optional :: selected
    logical, intent(in), optional :: enabled
    character(len=*,kind=c_char), intent(in), optional :: shortcut_text
    logical, intent(in), optional :: danger
    logical :: iw_menuitem

    character(len=:,kind=c_char), allocatable, target :: str1, str2
    type(c_ptr) :: shortcutptr
    logical(c_bool) :: selected_, enabled_
    logical :: danger_

    str1 = trim(label) // c_null_char
    if (present(keybind)) then
       str2 = trim(get_bind_keyname(keybind)) // c_null_char
       shortcutptr = c_loc(str2)
    elseif (present(shortcut_text)) then
       str2 = trim(shortcut_text) // c_null_char
       shortcutptr = c_loc(str2)
    else
       shortcutptr = c_null_ptr
    end if
    selected_ = .false._c_bool
    if (present(selected)) selected_ = selected
    enabled_ = .true._c_bool
    if (present(enabled)) enabled_ = enabled
    danger_ = .false.
    if (present(danger)) danger_ = danger

    if (danger_) call igPushStyleColor_Vec4(ImGuiCol_Text,ColorDangerText)
    iw_menuitem = igMenuItem_Bool(c_loc(str1),shortcutptr,selected_,enabled_)
    if (danger_) call igPopStyleColor(1_c_int)

  end function iw_menuitem

  !> Draw a button. If danger, use the danger color; if selected, the
  !> color of an armed toolbar button (iw_icon_togglebutton with state
  !> on), for the chosen one of a row of options. If sameline, draw
  !> the button in the same line as the preceding widgets.  If
  !> disabled, disable the button. If siz, use this size for the
  !> button. If popupcontext and poupflags, open a popup context with
  !> the given flags and return the resulting bool in popupcontext.
  module function iw_button(str,danger,sameline,disabled,siz,popupcontext,popupflags,nocapture,caption,&
     selected)
    use interfaces_cimgui
    use gui_main, only: g, ColorDangerButton
    character(len=*,kind=c_char), intent(in) :: str
    logical, intent(in), optional :: danger
    logical, intent(in), optional :: sameline
    logical, intent(in), optional :: disabled
    real(c_float), intent(in), optional :: siz(2)
    logical, intent(inout), optional :: popupcontext
    integer(c_int), intent(in), optional :: popupflags
    logical, intent(in), optional :: nocapture
    character(len=*), intent(in), optional :: caption
    logical, intent(in), optional :: selected
    logical :: iw_button

    character(len=:,kind=c_char), allocatable, target :: str1
    logical :: danger_, sameline_, disabled_, selected_
    type(ImVec2) :: sz

    ! the label is the text of the table cell (an action button in a
    ! cell passes nocapture)
    call capture_cell(str,label=.true.,skip=nocapture)
    if (present(siz)) then
       sz%x = siz(1)
       sz%y = siz(2)
    else
       sz%x = 0._c_float
       sz%y = 0._c_float
    end if
    danger_ = .false.
    sameline_ = .false.
    disabled_ = .false.
    if (present(danger)) danger_ = danger
    if (present(sameline)) sameline_ = sameline
    if (present(disabled)) disabled_ = disabled
    selected_ = .false.
    if (present(selected)) selected_ = selected

    if (sameline_) call igSameLine(0._c_float,-1._c_float)
    str1 = trim(str) // c_null_char
    if (selected_) then
       call igPushStyleColor_Vec4(ImGuiCol_Button,g%Style%Colors(ImGuiCol_ButtonActive+1))
    elseif (danger_) then
       call igPushStyleColor_Vec4(ImGuiCol_Button,ColorDangerButton)
    end if
    call igBeginDisabled(logical(disabled_,c_bool))
    iw_button = logical(igButton(c_loc(str1),sz))
    call igEndDisabled()
    if (selected_ .or. danger_) &
       call igPopStyleColor(1)
    if (present(caption)) call iw_caption_below(caption)
    if (present(popupcontext) .and. present(popupflags)) &
       popupcontext = igBeginPopupContextItem(c_loc(str1),popupflags)

  end function iw_button

  !> Draw a button labeled str whose background is the color rgb of the
  !> atom it stands for, with the label in black or white, whichever
  !> reads better on it. havergb = the color is known; if false, the
  !> button keeps the default colors. disabled = grayed out and
  !> unresponsive. inert = does not react to the mouse and never
  !> returns pressed, for buttons that only display an atom. Returns
  !> .true. when clicked.
  module function iw_atom_button(str,rgb,havergb,sameline,disabled,inert) result(pressed)
    use interfaces_cimgui
    use gui_main, only: g, ColorButtonHoverFactor, ColorButtonActiveFactor, lumweights,&
       ColorBlack, ColorWhite
    character(len=*,kind=c_char), intent(in) :: str
    real(c_float), intent(in) :: rgb(3)
    logical, intent(in) :: havergb
    logical, intent(in), optional :: sameline
    logical, intent(in), optional :: disabled
    logical, intent(in), optional :: inert
    logical :: pressed

    logical :: inert_
    integer(c_int) :: npop
    type(ImVec4) :: cbase, col4

    inert_ = .false.
    if (present(inert)) inert_ = inert

    ! the background color: the atom's, or the default button color
    if (havergb) then
       cbase = ImVec4(rgb(1),rgb(2),rgb(3),1._c_float)
    else
       cbase = g%Style%Colors(ImGuiCol_Button+1)
    end if

    ! the three button states. An inert button keeps the same color in
    ! all of them, so it does not light up under the mouse. Nothing
    ! needs pushing if the color is the default one and it does react.
    npop = 0
    if (havergb .or. inert_) then
       call igPushStyleColor_Vec4(ImGuiCol_Button,cbase)
       if (inert_) then
          col4 = cbase
       else
          col4 = ImVec4(min(cbase%x*ColorButtonHoverFactor,1._c_float),&
             min(cbase%y*ColorButtonHoverFactor,1._c_float),&
             min(cbase%z*ColorButtonHoverFactor,1._c_float),cbase%w)
       end if
       call igPushStyleColor_Vec4(ImGuiCol_ButtonHovered,col4)
       if (.not.inert_) &
          col4 = ImVec4(cbase%x*ColorButtonActiveFactor,cbase%y*ColorButtonActiveFactor,&
          cbase%z*ColorButtonActiveFactor,cbase%w)
       call igPushStyleColor_Vec4(ImGuiCol_ButtonActive,col4)
       npop = 3
    end if

    ! readable label: black on light atoms, white on dark ones
    if (havergb) then
       if (dot_product(lumweights,rgb) > 0.5_c_float) then
          col4 = ColorBlack
       else
          col4 = ColorWhite
       end if
       call igPushStyleColor_Vec4(ImGuiCol_Text,col4)
       npop = npop + 1
    end if

    pressed = iw_button(str,sameline=sameline,disabled=disabled)
    if (npop > 0) call igPopStyleColor(npop)
    if (inert_) pressed = .false.

  end function iw_atom_button

  !> Draw a clickable icon button of side fontsize%y: an invisible button
  !> (id from strid) with the tinted texture tex drawn on top, brightened
  !> while hovered. If the texture is unavailable (tex==0), the fallback
  !> text glyph is drawn instead, so the control keeps working with no
  !> icon assets. Returns .true. when clicked.
  module function iw_icon_button(strid,tex,rgba,fallback) result(pressed)
    use interfaces_cimgui
    use gui_main, only: fontsize
    character(len=*,kind=c_char), intent(in) :: strid
    integer(c_int), intent(in) :: tex
    real(c_float), intent(in) :: rgba(4)
    character(len=*,kind=c_char), intent(in) :: fallback
    logical :: pressed

    type(ImVec2) :: sz, uv0, uv1
    type(ImVec4) :: tintcol, nobord
    real(c_float) :: posx, posy, col(4)
    character(kind=c_char,len=:), allocatable, target :: strl

    sz = ImVec2(fontsize%y,fontsize%y)
    uv0 = ImVec2(0._c_float,0._c_float)
    uv1 = ImVec2(1._c_float,1._c_float)
    nobord = ImVec4(0._c_float,0._c_float,0._c_float,0._c_float)
    call igAlignTextToFramePadding()
    posx = igGetCursorPosX()
    posy = igGetCursorPosY()

    ! invisible button first (captures the click and hover), then draw the
    ! icon (or a text glyph, if the texture is unavailable) on top
    strl = strid // c_null_char
    pressed = logical(igInvisibleButton(c_loc(strl),sz,ImGuiButtonFlags_None))
    ! brighten the tint toward white while hovered
    col = rgba
    if (igIsItemHovered(ImGuiHoveredFlags_None)) &
       col(1:3) = rgba(1:3) + (1._c_float-rgba(1:3))*0.4_c_float
    ! over the button: SameLine returns to the top of the line, which is
    ! not where the button is if the caller moved the cursor down
    call igSameLine(0._c_float,-1._c_float)
    call igSetCursorPosX(posx)
    call igSetCursorPosY(posy)
    if (tex /= 0) then
       tintcol = ImVec4(col(1),col(2),col(3),col(4))
       call igImage(int(tex,c_intptr_t),sz,uv0,uv1,tintcol,nobord)
    else
       ! a stand-in for the icon, not text of a table cell
       call iw_text(fallback,rgba=col,nocapture=.true.)
    end if

  end function iw_icon_button

  !> Draw an icon toggle button: the tinted texture tex on a button
  !> whose background is highlighted while state is on and transparent
  !> while off. The icon side is iconscale text line heights (a little
  !> over one, because the artwork is line art and reads as spindly at
  !> exactly the height of a glyph). If the texture is unavailable
  !> (tex==0), a text button with the fallback glyph is drawn instead,
  !> so the control keeps working with no icon assets.
  !> Clicking flips state; returns .true. when that happens. If state
  !> is absent, the button is a momentary flat button (always drawn in
  !> the off style). If popupcontext and popupflags are given, open a
  !> context popup attached to the button and return whether it is
  !> open. If danger, tint the icon red (fallback: danger button
  !> color). If framed, the button has a border, a faint fill while
  !> off, and more padding around the icon, the same in both
  !> directions (a square button), so the glyph reads as a button, and
  !> with sameline it sits iw_framed_gap from the previous item;
  !> whatever lines up with a row of these passes framed to
  !> iw_iconbutton_height and iw_push_iconrow_frame as well.
  module function iw_icon_togglebutton(strid,tex,fallback,state,disabled,sameline,&
     popupcontext,popupflags,danger,caption,framed) result(changed)
    use interfaces_cimgui
    use gui_main, only: g, fontsize, iconscale, ColorDangerButton
    character(len=*,kind=c_char), intent(in) :: strid
    integer(c_int), intent(in) :: tex
    character(len=*,kind=c_char), intent(in) :: fallback
    logical, intent(inout), optional :: state
    logical, intent(in), optional :: disabled
    logical, intent(in), optional :: sameline
    logical, intent(inout), optional :: popupcontext
    integer(c_int), intent(in), optional :: popupflags
    logical, intent(in), optional :: danger
    character(len=*), intent(in), optional :: caption
    logical, intent(in), optional :: framed
    logical :: changed

    logical :: disabled_, danger_, state_, framed_
    real(c_float) :: side
    type(ImVec2) :: sz, uv0, uv1, pad
    type(ImVec4) :: bgcol, tintcol, bordcol
    character(kind=c_char,len=:), allocatable, target :: strl

    disabled_ = .false.
    if (present(disabled)) disabled_ = disabled
    danger_ = .false.
    if (present(danger)) danger_ = danger
    state_ = .false.
    if (present(state)) state_ = state
    side = iconscale * fontsize%y
    framed_ = .false.
    if (present(framed)) framed_ = framed
    if (present(sameline)) then
       if (sameline .and. framed_) then
          call igSameLine(0._c_float,iw_framed_gap)
       elseif (sameline) then
          call igSameLine(0._c_float,-1._c_float)
       end if
    end if

    ! framed: more room around the icon, the same in both directions
    ! so the button is square
    pad = g%Style%FramePadding
    if (framed_) then
       pad%x = 0.5_c_float * (iw_iconbutton_height(framed=.true.) - side)
       pad%y = pad%x
    end if

    ! button background: pressed-button color when on; when off,
    ! transparent, or a faint button color if framed
    if (state_) then
       call igPushStyleColor_Vec4(ImGuiCol_Button,g%Style%Colors(ImGuiCol_ButtonActive+1))
    else
       bgcol = ImVec4(0._c_float,0._c_float,0._c_float,0._c_float)
       if (framed_) then
          bgcol = g%Style%Colors(ImGuiCol_Button+1)
          bgcol%w = framed_fillalpha * bgcol%w
       end if
       call igPushStyleColor_Vec4(ImGuiCol_Button,bgcol)
    end if
    if (framed_) then
       bordcol = g%Style%Colors(ImGuiCol_Text+1)
       bordcol%w = framed_bordalpha
       call igPushStyleColor_Vec4(ImGuiCol_Border,bordcol)
       call igPushStyleVar_Float(ImGuiStyleVar_FrameBorderSize,1._c_float)
    end if
    call igBeginDisabled(logical(disabled_,c_bool))
    if (tex /= 0) then
       sz = ImVec2(side,side)
       uv0 = ImVec2(0._c_float,0._c_float)
       uv1 = ImVec2(1._c_float,1._c_float)
       bgcol = ImVec4(0._c_float,0._c_float,0._c_float,0._c_float)
       if (danger_) then
          tintcol = ImVec4(0.86_c_float,0.20_c_float,0.18_c_float,1._c_float)
       else
          tintcol = ImVec4(1._c_float,1._c_float,1._c_float,1._c_float)
       end if
       strl = strid // c_null_char
       changed = logical(igImageButtonEx(igGetID_Str(c_loc(strl)),int(tex,c_intptr_t),sz,uv0,uv1,&
          pad,bgcol,tintcol))
    else
       ! same footprint as the icon branch, so a row of these lays out
       ! identically whether or not the assets loaded (a zero height
       ! would give the default frame height, ignoring the scale)
       sz = ImVec2(side + 2._c_float*pad%x,side + 2._c_float*pad%y)
       strl = fallback // "###" // strid // c_null_char
       if (danger_) &
          call igPushStyleColor_Vec4(ImGuiCol_Button,ColorDangerButton)
       changed = logical(igButton(c_loc(strl),sz))
       if (danger_) &
          call igPopStyleColor(1)
    end if
    call igEndDisabled()
    if (framed_) then
       call igPopStyleVar(1)
       call igPopStyleColor(1)
    end if
    call igPopStyleColor(1)
    if (changed .and. present(state)) state = .not.state
    if (present(caption)) call iw_caption_below(caption)
    ! attach the context popup to the last item (the button in either branch)
    if (present(popupcontext) .and. present(popupflags)) &
       popupcontext = igBeginPopupContextItem(c_null_ptr,popupflags)

  end function iw_icon_togglebutton

  !> Draw str in small print under the last item, centered between the
  !> screen x coordinate xmin (default: the left edge of the last item)
  !> and the right edge of the last item: the caption of a toolbar button,
  !> or of a group of them. The line the item is on grows to hold the
  !> caption, so the next line starts under it. Nothing is drawn if the
  !> toolbar labels are disabled in the preferences.
  module subroutine iw_caption_below(str,xmin)
    use interfaces_cimgui
    use gui_main, only: g, toolbar_labels
    character(len=*), intent(in) :: str
    real(c_float), intent(in), optional :: xmin

    real(c_float) :: fs
    type(ImVec2) :: p0, p1, pos, top
    character(kind=c_char,len=:), allocatable, target :: strl

    if (.not.toolbar_labels) return
    call igGetItemRectMin(p0)
    call igGetItemRectMax(p1)
    if (present(xmin)) p0%x = xmin

    ! the caption, just below the item
    fs = caption_scale * g%FontSize
    pos%x = 0.5_c_float * (p0%x + p1%x - iw_caption_width(str))
    pos%y = p1%y
    strl = str // c_null_char
    call ImDrawList_AddText_FontPtr(igGetWindowDrawList(),g%Font,fs,pos,&
       igGetColorU32_Col(ImGuiCol_Text,1._c_float),c_loc(strl),c_null_ptr,0._c_float,c_null_ptr)

    ! make the line tall enough for it: a zero-width item that leaves the
    ! last item (for its tooltip and popups) alone
    call igSameLine(0._c_float,0._c_float)
    call igGetCursorScreenPos(top)
    call igItemSize_Vec2(ImVec2(0._c_float,p1%y + fs + 1._c_float - g%Style%ItemSpacing%y - top%y),-1._c_float)

  end subroutine iw_caption_below

  !> The width of the caption str drawn by iw_caption_below (zero if
  !> the toolbar labels are disabled in the preferences).
  module function iw_caption_width(str) result(wid)
    use gui_main, only: toolbar_labels
    character(len=*), intent(in) :: str
    real(c_float) :: wid

    wid = 0._c_float
    if (toolbar_labels) wid = caption_scale * iw_textwidth(str)

  end function iw_caption_width

  !> A narrow button with a small triangle pointing down, as tall as the
  !> buttons of iw_icon_togglebutton, to sit right after one of them and
  !> open a popup with more choices (the two make a split button).
  !> Returns .true. when clicked.
  module function iw_flyout_button(strid,disabled) result(pressed)
    use interfaces_cimgui
    use gui_main, only: g, fontsize
    character(len=*,kind=c_char), intent(in) :: strid
    logical, intent(in), optional :: disabled
    logical :: pressed

    logical :: disabled_
    real(c_float) :: hw, cx, cy, alpha
    type(ImVec2) :: sz, p0, p1, a, b, c
    type(c_ptr) :: dl
    character(kind=c_char,len=:), allocatable, target :: strl

    disabled_ = .false.
    if (present(disabled)) disabled_ = disabled
    sz%x = 0.6_c_float * fontsize%y
    sz%y = iw_iconbutton_height()

    strl = strid // c_null_char
    call igBeginDisabled(logical(disabled_,c_bool))
    pressed = logical(igInvisibleButton(c_loc(strl),sz,ImGuiButtonFlags_None))
    call igEndDisabled()

    ! the hovered background, as in a button, and the triangle
    call igGetItemRectMin(p0)
    call igGetItemRectMax(p1)
    dl = igGetWindowDrawList()
    if (.not.disabled_ .and. igIsItemHovered(ImGuiHoveredFlags_None)) &
       call ImDrawList_AddRectFilled(dl,p0,p1,igGetColorU32_Col(ImGuiCol_ButtonHovered,1._c_float),&
       g%Style%FrameRounding,0_c_int)
    hw = 0.22_c_float * fontsize%y
    cx = 0.5_c_float * (p0%x + p1%x)
    cy = 0.5_c_float * (p0%y + p1%y)
    a = ImVec2(cx - hw,cy - 0.5_c_float * hw)
    b = ImVec2(cx + hw,cy - 0.5_c_float * hw)
    c = ImVec2(cx,cy + 0.6_c_float * hw)
    alpha = 1._c_float
    if (disabled_) alpha = g%Style%DisabledAlpha
    call ImDrawList_AddTriangleFilled(dl,a,b,c,igGetColorU32_Col(ImGuiCol_Text,alpha))

  end function iw_flyout_button

  !> Height of the frame that iw_icon_togglebutton draws, for laying
  !> out whatever has to line up with a row of them (a row label, say).
  !> framed is the same option that function takes: the height then
  !> comes from the horizontal frame padding, which
  !> iw_push_iconrow_frame leaves alone, plus the extra room.
  module function iw_iconbutton_height(framed) result(h)
    use interfaces_cimgui
    use gui_main, only: g, fontsize, iconscale
    logical, intent(in), optional :: framed
    real(c_float) :: h

    real(c_float) :: side

    side = iconscale * fontsize%y
    h = side + 2._c_float * g%Style%FramePadding%y
    if (present(framed)) then
       if (framed) h = side + 2._c_float * (g%Style%FramePadding%x + framed_padfac * side)
    end if

  end function iw_iconbutton_height

  !> Push a frame padding that makes the standard-height framed
  !> widgets of a toolbar row (buttons, combos, inputs) as tall as the
  !> icon buttons they sit next to, so their frames line up instead of
  !> the shorter one floating inside the row. framed is the same
  !> option iw_icon_togglebutton takes. Pair with
  !> iw_pop_iconrow_frame, and pop before drawing anything the row
  !> itself does not contain (the contents of a popup the button
  !> opens, say).
  module subroutine iw_push_iconrow_frame(framed)
    use interfaces_cimgui
    use gui_main, only: g, fontsize
    logical, intent(in), optional :: framed

    type(ImVec2) :: sz

    sz%x = g%Style%FramePadding%x
    sz%y = max(0.5_c_float * (iw_iconbutton_height(framed) - fontsize%y),0._c_float)
    call igPushStyleVar_Vec2(ImGuiStyleVar_FramePadding,sz)

  end subroutine iw_push_iconrow_frame

  !> Undo iw_push_iconrow_frame.
  module subroutine iw_pop_iconrow_frame()
    use interfaces_cimgui

    call igPopStyleVar(1)

  end subroutine iw_pop_iconrow_frame

  !> Write str in the current table cell flush with its right edge. A
  !> numeric column reads much better that way: the digits line up under
  !> each other and under the end of the header, instead of floating in
  !> the middle of a column padded out to a fixed width.
  module subroutine iw_cell_right(str)
    use interfaces_cimgui
    character(len=*), intent(in) :: str

    type(ImVec2) :: szavail

    call igGetContentRegionAvail(szavail)
    call igSetCursorPosX(igGetCursorPosX() + max(szavail%x - iw_textwidth(str),0._c_float))
    call iw_text(str)

  end subroutine iw_cell_right

  !> Draw the standard close button (a red X icon) with the given id.
  !> Returns .true. when clicked.
  module function iw_close_button(strid) result(pressed)
    use icons, only: icon_tex, icon_ui_close
    character(len=*,kind=c_char), intent(in) :: strid
    logical :: pressed

    real(c_float), parameter :: rgba_close(4) = (/0.86_c_float,0.20_c_float,0.18_c_float,1.00_c_float/)

    pressed = iw_icon_button(strid,icon_tex(icon_ui_close),rgba_close,"✕")

  end function iw_close_button

  !> Create a wrapped tooltip, maybe with a delay to show. ttshown
  !> activates the delay, and is the show flag for the delayed tooltip.
  !> whendisabled shows the tooltip also for a disabled widget, which is
  !> where the user most needs to be told why it cannot be used. With
  !> hltitle, the first line of str is a title, drawn in the highlight
  !> color above the rest. why is the reason the widget cannot be used
  !> now: if it is not blank and the widget is disabled, the tooltip
  !> is shown (as with whendisabled) and ends with the reason, in a
  !> paragraph of its own and in the danger color; it is ignored if
  !> the widget is enabled. The reason can be written in lowercase or
  !> as a sentence: its first letter is put in uppercase and a final
  !> period is dropped. A blank str gives no tooltip, or only the
  !> reason.
  module subroutine iw_tooltip(str,ttshown,rgba,nowrap,whendisabled,hltitle,why)
    use interfaces_cimgui
    use gui_main, only: g, tooltip_delay, tooltip_enabled, pending_block_window, force_run_commands,&
       ColorDangerText
    use param, only: newline
    use tools_io, only: upper
    character(len=*,kind=c_char), intent(in) :: str
    logical, intent(inout), optional :: ttshown
    real(c_float), intent(in), optional :: rgba(4)
    logical, intent(in), optional :: nowrap
    logical, intent(in), optional :: whendisabled
    logical, intent(in), optional :: hltitle
    character(len=*), intent(in), optional :: why

    character(len=:,kind=c_char), allocatable, target :: strloc
    character(len=:), allocatable :: reason
    integer :: flags, idx
    type(ImVec4) :: col
    logical :: nowrap_, hltitle_, isdis

    ! no tooltips once a blocking job was requested: its overlay is
    ! drawn later in this frame, which stays on the screen during the
    ! job (and the mouse is still on the button that started it)
    if (.not.tooltip_enabled .or. pending_block_window > 0 .or. force_run_commands > 0) return
    nowrap_ = .false.
    if (present(nowrap)) nowrap_ = nowrap
    hltitle_ = .false.
    if (present(hltitle)) hltitle_ = hltitle

    ! the reason is given only for a disabled widget
    isdis = .false.
    if (present(why)) then
       if (len_trim(why) > 0) isdis = (iand(g%LastItemData%InFlags,ImGuiItemFlags_Disabled) /= 0)
    end if
    if (len_trim(str) == 0 .and..not.isdis) return

    if (present(rgba)) then
       col%x = rgba(1)
       col%y = rgba(2)
       col%z = rgba(3)
       col%w = rgba(4)
       call igPushStyleColor_Vec4(ImGuiCol_Text,col)
    end if

    flags = ImGuiHoveredFlags_AllowWhenBlockedByPopup
    if (present(whendisabled)) then
       if (whendisabled) flags = ior(flags,ImGuiHoveredFlags_AllowWhenDisabled)
    end if
    if (isdis) flags = ior(flags,ImGuiHoveredFlags_AllowWhenDisabled)
    if (present(ttshown)) then
       if (igIsItemHovered_delayed(flags,tooltip_delay,ttshown)) call show_tooltip()
    else
       if (igIsItemHovered(flags)) call show_tooltip()
    end if

    if (present(rgba)) &
       call igPopStyleColor(1)

  contains
    subroutine show_tooltip()
      call igBeginTooltip()
      if (.not.nowrap_) call igPushTextWrapPos(iw_tooltip_wrapwidth())
      strloc = trim(str) // c_null_char
      if (hltitle_) then
         ! the title line in the highlight color, then the rest
         idx = index(str,newline)
         if (idx == 0) idx = len(str) + 1
         call iw_text(str(1:idx-1),highlight=.true.)
         strloc = trim(str(min(idx+1,len(str)+1):)) // c_null_char
      end if
      ! unformatted: the text is data, not a printf format string
      if (len(strloc) > 1) call igTextUnformatted(c_loc(strloc),c_null_ptr)
      if (isdis) then
         ! the reason, in a paragraph of its own and in the danger color
         if (len(strloc) > 1) call igSpacing()
         reason = trim(adjustl(why))
         if (len(reason) > 1) then
            if (reason(len(reason):len(reason)) == "." .and. reason(len(reason)-1:len(reason)-1) /= ".") &
               reason = reason(1:len(reason)-1)
         end if
         if (len(reason) > 0) reason(1:1) = upper(reason(1:1))
         strloc = reason // c_null_char
         call igPushStyleColor_Vec4(ImGuiCol_Text,ColorDangerText)
         call igTextUnformatted(c_loc(strloc),c_null_ptr)
         call igPopStyleColor(1_c_int)
      end if
      if (.not.nowrap_) call igPopTextWrapPos()
      call igEndTooltip()
    end subroutine show_tooltip
  end subroutine iw_tooltip

  !> The wrap width of the tooltips (pixels): tooltip_wrap_factor
  !> character widths. Always positive, so that a tooltip never wraps
  !> at its own edge (see iw_text).
  module function iw_tooltip_wrapwidth() result(w)
    use gui_main, only: tooltip_wrap_factor, fontsize
    real(c_float) :: w

    w = max(tooltip_wrap_factor,5._c_float) * fontsize%x

  end function iw_tooltip_wrapwidth

  !> The text str broken at its blanks into lines of at most the
  !> tooltip wrap width (a longer word stays whole on its own line), for
  !> a nowrap tooltip that mixes wrapped text with lines laid out by the
  !> caller (a key table). The width is counted in characters: the GUI
  !> font is monospace, so that is iw_tooltip_wrapwidth in columns.
  module function iw_tooltip_wraptext(str) result(out)
    use gui_main, only: fontsize
    use param, only: newline
    character(len=*), intent(in) :: str
    character(len=:), allocatable :: out

    integer :: i, j, n, ncol, icol

    ncol = nint(iw_tooltip_wrapwidth() / fontsize%x)
    out = ""
    icol = 0
    n = len_trim(str)
    i = 1
    do while (i <= n)
       ! the next word, str(i:j-1), and the blank after it
       j = index(str(i:n)," ")
       if (j == 0) then
          j = n + 1
       else
          j = i + j - 1
       end if
       if (j > i) then
          if (icol == 0) then
             out = out // str(i:j-1)
             icol = j - i
          elseif (icol + 1 + (j - i) <= ncol) then
             out = out // " " // str(i:j-1)
             icol = icol + 1 + (j - i)
          else
             out = out // newline // str(i:j-1)
             icol = j - i
          end if
       end if
       i = j + 1
    end do

  end function iw_tooltip_wraptext

  !> Draw a "(?)" help marker (in the same line as the previous widget
  !> unless sameline is present and false) and attach the tooltip str to
  !> it. The tooltip has no delay (it is shown without a ttshown timer).
  module subroutine iw_helpermark(str,sameline)
    character(len=*,kind=c_char), intent(in) :: str
    logical, intent(in), optional :: sameline

    logical :: sameline_

    sameline_ = .true.
    if (present(sameline)) sameline_ = sameline
    call iw_text("(?)",sameline=sameline_)
    call iw_tooltip(str)

  end subroutine iw_helpermark

  !> The Insert button of an expression input, and its menu: the fields
  !> of system isys with the quantities that can be taken from each
  !> (value, gradient, Laplacian, ..., orbitals of wavefunctions, the
  !> chemical functions it supports), the math functions, operators
  !> and structural variables, examples for the context ctx
  !> (iw_exprctx_*) written with the fields of the system, and the
  !> sections of the manual. A field quantity, operator or variable is
  !> appended to the expression (texta or textf), a math function is
  !> applied to it, and an example replaces it. Returns true if the
  !> expression changed. strid is the ImGui id suffix ("##...") of the
  !> button. If ifield is given, the examples use that field instead of
  !> the reference field.
  module function iw_expression_helper(strid,isys,ctx,texta,textf,ttshown,ifield) result(inserted)
    use interfaces_cimgui
    use systems, only: sys
    use fieldmod, only: field, type_grid, type_wfn, type_fhiaims
    use wfn_private, only: wfn_rhf, wfn_uhf
    use arithmetic, only: arith_name, arith_names, arithkind_math, arithkind_chem,&
       arithkind_svar, arithreq_none, arithreq_gkin, arithreq_stress, arithreq_basis,&
       arithreq_rhf
    use types, only: field_evaluation_avail
    use tools_io, only: string
    use param, only: critic2_url
    character(len=*,kind=c_char), intent(in) :: strid
    integer, intent(in) :: isys
    integer, intent(in) :: ctx
    character(len=:), allocatable, intent(inout), optional :: texta
    character(len=*), intent(inout), optional :: textf
    logical, intent(inout), optional :: ttshown
    integer, intent(in), optional :: ifield
    logical :: inserted, spinpol

    character(len=*), parameter :: manual = critic2_url // "manual/arithmetics/"
    character(len=2), parameter :: dername(9) = (/"x ","y ","z ","xx","xy","xz","yy","yz","zz"/)
    character(len=*), parameter :: needvirt = "Needs the virtual orbitals:&
       & load the field with 'Read virtual orbitals'"
    character(len=*), parameter :: novirt = "The file has no virtual orbitals"

    logical :: ok, ldum
    integer :: i, j, ir, ir2, ireq
    type(field_evaluation_avail) :: av
    character(len=:), allocatable :: fi, fr, lbl, whyvirt
    character(len=:,kind=c_char), allocatable, target :: str1, str2
    character(len=1) :: prev
    logical :: ingrid
    type(ImVec2) :: szero

    inserted = .false.
    ingrid = .false.
    szero%x = 0._c_float
    szero%y = 0._c_float
    ldum = iw_button("Insert" // strid,sameline=.true.,popupcontext=ok,&
       popupflags=ImGuiPopupFlags_MouseButtonLeft)
    call iw_tooltip("Insert a field quantity, function, operator, structural variable, or an&
       & example in the expression, or open the manual",ttshown)
    if (.not.ok) return

    ! the field the examples use: the caller's, the reference, or the
    ! first loaded (none if only the promolecular density); and a
    ! second one for the examples with two fields
    ir = 0
    if (present(ifield)) then
       if (ifield > 0 .and. sys(isys)%goodfield(ifield)) ir = ifield
    end if
    if (ir == 0 .and. sys(isys)%iref > 0) then
       if (sys(isys)%goodfield(sys(isys)%iref)) ir = sys(isys)%iref
    end if
    ir2 = 0
    do i = 1, sys(isys)%nf
       if (.not.sys(isys)%goodfield(i)) cycle
       if (ir == 0) then
          ir = i
       elseif (ir2 == 0 .and. i /= ir) then
          ir2 = i
       end if
    end do
    fr = string(ir)

    ! the fields of the system and their quantities
    call iw_text("Fields of this system",highlight=.true.)
    do i = 0, sys(isys)%nf
       if (.not.sys(isys)%goodfield(i)) cycle
       fi = "$" // string(i)
       if (i == 0) then
          lbl = fi // ": promolecular density"
       else
          lbl = fi // ": " // trim(sys(isys)%f(i)%name)
       end if
       if (iw_beginmenu(lbl // "##exprfield" // string(i))) then
          associate(f => sys(isys)%f(i))
            call grid_begin("fieldq" // string(i),3)
            call item(fi,"Value")
            call item(fi // ":g","Gradient norm")
            call item(fi // ":l","Laplacian")
            call newrow()
            do j = 1, 9
               call item(fi // ":" // trim(dername(j)),"Derivative d/d" // trim(dername(j)))
            end do
            call newrow()
            do j = 1, 3
               call item(fi // ":h" // string(j),"Hessian eigenvalue " // string(j) // " (ascending)")
            end do
            call item(fi // ":hd","Hessian determinant")
            if (i > 0) then
               if (f%type == type_grid .and. f%usecore) then
                  call newrow()
                  call item(fi // ":v","Valence value")
                  call item(fi // ":c","Core value")
                  call item(fi // ":lv","Valence Laplacian")
               end if
               if (f%type == type_wfn) then
                  if (f%has_unread_virtuals()) then
                     whyvirt = needvirt
                  else
                     whyvirt = novirt
                  end if
                  if (f%wfn%wfntyp == wfn_rhf) then
                     call newrow()
                     call item(fi // ":HOMO","Highest occupied molecular orbital")
                     call item(fi // ":LUMO","Lowest unoccupied molecular orbital",f%wfn%hasvirtual,whyvirt)
                  elseif (f%wfn%wfntyp == wfn_uhf) then
                     call newrow()
                     call item(fi // ":AHOMO","Alpha highest occupied molecular orbital")
                     call item(fi // ":BHOMO","Beta highest occupied molecular orbital")
                     call newrow()
                     call item(fi // ":ALUMO","Alpha lowest unoccupied molecular orbital",f%wfn%hasvirtual,whyvirt)
                     call item(fi // ":BLUMO","Beta lowest unoccupied molecular orbital",f%wfn%hasvirtual,whyvirt)
                  end if
               end if
               ! spin-polarized fields
               spinpol = .false.
               if (f%type == type_wfn) spinpol = (f%wfn%wfntyp == wfn_uhf)
               if (f%type == type_fhiaims) spinpol = (f%fhiaims%nspin == 2)
               if (spinpol) then
                  call newrow()
                  call item(fi // ":up","Spin-up density")
                  call item(fi // ":dn","Spin-down density")
                  call item(fi // ":sp","Spin density (up - down)")
               end if
            end if
            call grid_end()
            if (iw_beginmenu("Chemical Functions")) then
               call f%eval_avail(av)
               ireq = arithreq_none
               call grid_begin("chem" // string(i) // "_0",4)
               do j = 1, size(arith_names,1)
                  if (arith_names(j)%kind /= arithkind_chem) cycle
                  ! a separator between the any-field, wavefunction, and basis-set groups
                  if (reqgroup(arith_names(j)%req) /= reqgroup(ireq)) then
                     call grid_end()
                     call igSeparator()
                     call grid_begin("chem" // string(i) // "_" // string(reqgroup(arith_names(j)%req)),4)
                  end if
                  ireq = arith_names(j)%req
                  call chemitem(arith_names(j),i,f,av)
               end do
               call grid_end()
               call igEndMenu()
            end if
          end associate
          call igEndMenu()
       end if
    end do

    ! functions, operators, constants, and structural variables
    call igSeparator()
    if (iw_beginmenu("Math Functions")) then
       call iw_text("Applied to the whole expression",disabled=.true.)
       call grid_begin("math",4)
       do j = 1, size(arith_names,1)
          if (arith_names(j)%kind /= arithkind_math) cycle
          if (cell(trim(arith_names(j)%name),.true.,trim(arith_names(j)%desc) // ": " //&
             trim(arith_names(j)%name) // trim(arith_names(j)%args))) &
             call wrap(trim(arith_names(j)%name),index(arith_names(j)%args,",") > 0)
       end do
       call grid_end()
       call igEndMenu()
    end if
    if (iw_beginmenu("Operators and Constants")) then
       call grid_begin("ops",6)
       call item(" + ","Add")
       call item(" - ","Subtract")
       call item(" * ","Multiply")
       call item(" / ","Divide")
       call item("**","Power")
       call item(" % ","Modulo")
       call grid_end()
       call igSeparator()
       call iw_text("Comparisons give 1 if true, 0 if false",disabled=.true.)
       call grid_begin("cmp",6)
       call item(" == ","Equal")
       call item(" != ","Not equal")
       call item(" < ","Less than")
       call item(" <= ","Less or equal")
       call item(" > ","Greater than")
       call item(" >= ","Greater or equal")
       call item(" && ","And")
       call item(" || ","Or")
       call grid_end()
       call igSeparator()
       call grid_begin("const",6)
       call item("pi","Pi")
       call item("e","Euler's number")
       call item("eps","Machine precision")
       call grid_end()
       call igEndMenu()
    end if
    if (iw_beginmenu("Structural Variables")) then
       call grid_begin("svar",3)
       prev = ""
       do j = 1, size(arith_names,1)
          if (arith_names(j)%kind /= arithkind_svar) cycle
          ! the x,y,z triplets in their own rows: relies on the order
          ! of the table, where each triplet starts with an x name and
          ! ends with a z name
          if (arith_names(j)%name(1:1) == "x" .or. prev == "z") call newrow()
          prev = arith_names(j)%name(1:1)
          call item("@" // trim(arith_names(j)%name),trim(arith_names(j)%desc))
       end do
       call grid_end()
       call igEndMenu()
    end if

    ! examples for this context, with the fields of the system
    call igSeparator()
    if (iw_beginmenu("Examples")) then
       call iw_text("Replace the expression",disabled=.true.)
       if (ir == 0 .and. ctx /= iw_exprctx_atoms) &
          call iw_text("Load a field for more examples",disabled=.true.)
       select case (ctx)
       case (iw_exprctx_field)
          if (ir > 0) then
             call example("2*$" // fr,"Twice field " // fr)
             call example("$" // fr // "-$0","Deformation density (field " // fr // " minus promolecular)")
             if (ir2 > 0) call example("$" // fr // "-$" // string(ir2),"Difference of two fields&
                & (e.g. spin density from the alpha and beta densities)")
             call example("rdg(" // fr // ")","Reduced density gradient of field " // fr)
             call example("(@idnuc==1)*$" // fr,"Field " // fr // " in the Voronoi region of atom 1")
          end if
          call example("(@idnuc==1)*$0","Promolecular density in the Voronoi region of atom 1")
       case (iw_exprctx_point)
          if (ir > 0) then
             call example("$" // fr // ":l","Laplacian of field " // fr)
             call example("gtf(" // fr // ")","Thomas-Fermi kinetic energy density of field " // fr)
             call example("$" // fr // "-$0","Deformation density (field " // fr // " minus promolecular)")
             call example("rdg(" // fr // ")","Reduced density gradient of field " // fr)
          end if
          call example("@dnuc","Distance to the nearest atom")
       case (iw_exprctx_atoms)
          call example("@dnuc:2","Distance to the nearest atom 2")
          call example("abs(@x) < 2 && abs(@y) < 2 && abs(@z) < 2","Atoms in the (-2,2) box")
          call example("@z > 0","Atoms above the z = 0 plane")
          call example("log($0)","Logarithm of the promolecular density")
       case (iw_exprctx_iso)
          if (ir > 0) then
             call example("$" // fr,"Field " // fr)
             call example("$" // fr // ":l","Laplacian of field " // fr)
             call example("$" // fr // "-$0","Deformation density (field " // fr // " minus promolecular)")
          end if
          call example("@dnuc","Distance to the nearest atom")
       end select
       call igEndMenu()
    end if

    ! the manual
    if (iw_beginmenu("Manual")) then
       if (iw_menuitem("Expressions: Fields, Modifiers, Operators")) call openmanual("#c2-arithbasic")
       if (iw_menuitem("Functions (Math and Chemical)")) call openmanual("#availchemfun")
       if (iw_menuitem("Structural Variables (@x, @dnuc, ...)")) call openmanual("#c2-structvar")
       if (iw_menuitem("Exchange-Correlation Functionals (libxc)")) call openmanual("#libxc")
       call igEndMenu()
    end if
    call igEndPopup()

  contains
    !> An entry labelled str (without the blanks) that appends str to
    !> the expression, with the explanation tip as its tooltip. If not
    !> enabled, greyed out, and the tooltip also gives the reason
    !> (why).
    subroutine item(str,tip,enabled,why)
      character(len=*), intent(in) :: str, tip
      logical, intent(in), optional :: enabled
      character(len=*), intent(in), optional :: why
      logical :: en
      character(len=:), allocatable :: ttip
      en = .true.
      if (present(enabled)) en = enabled
      ttip = tip
      if (present(why) .and. .not.en) ttip = tip // ". " // why
      if (cell(trim(adjustl(str)),en,ttip)) call put(str,.true.)
    end subroutine item

    !> Draw an entry with label lbl and tooltip tip: a selectable in
    !> the next cell of the open grid, or a menu item if there is no
    !> grid. If not en, greyed out. Returns true if clicked.
    function cell(lbl,en,tip) result(clicked)
      character(len=*), intent(in) :: lbl, tip
      logical, intent(in) :: en
      logical :: clicked
      if (ingrid) then
         ldum = igTableNextColumn()
         str2 = lbl // c_null_char
         clicked = igSelectable_Bool(c_loc(str2),.false._c_bool,&
            merge(ImGuiSelectableFlags_Disabled,ImGuiSelectableFlags_None,.not.en),szero)
      else
         clicked = iw_menuitem(lbl,enabled=en)
      end if
      call iw_tooltip(tip,ttshown,whendisabled=.not.en)
    end function cell

    !> Begin a grid of entries with ncol columns; id is unique in the menu.
    subroutine grid_begin(id,ncol)
      character(len=*), intent(in) :: id
      integer, intent(in) :: ncol
      str2 = "##exprgrid" // id // c_null_char
      ingrid = igBeginTable(c_loc(str2),int(ncol,c_int),&
         ior(ImGuiTableFlags_SizingFixedFit,ImGuiTableFlags_NoHostExtendX),szero,0._c_float)
    end subroutine grid_begin

    !> Start a new row of the open grid.
    subroutine newrow()
      if (ingrid) call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
    end subroutine newrow

    !> End the open grid.
    subroutine grid_end()
      if (ingrid) call igEndTable()
      ingrid = .false.
    end subroutine grid_end

    !> A menu entry for chemical function a applied to field id,
    !> greyed out if field f (with evaluation categories av) or critic2
    !> does not provide what it needs.
    subroutine chemitem(a,id,f,av)
      type(arith_name), intent(in) :: a
      integer, intent(in) :: id
      type(field), intent(in) :: f
      type(field_evaluation_avail), intent(in) :: av

      logical :: en
      character(len=:), allocatable :: str, why, tip

      ! what to insert
      if (a%name == "xhole") then
         str = "xhole(" // string(id) // ",0,0,0)"
      elseif (a%name == "xc") then
         str = "xc($" // string(id) // ",1)"
      else
         str = trim(a%name) // "(" // string(id) // ")"
      end if

      ! is it available for this field?
      en = chemfun_avail(a,f,av,why)
      tip = trim(a%desc)
      if (a%name == "xc") tip = tip // ". xc(rho,...,idx) takes expressions (density, gradient,...)&
         & and the libxc functional id last: xc($" // string(id) // ",1) is Slater exchange"
      call item(str,tip,en,why)
    end subroutine chemitem

    !> The group of a chemical function in the menu, from its
    !> requirement (arithreq_*).
    integer function reqgroup(req)
      integer, intent(in) :: req
      select case (req)
      case (arithreq_none)
         reqgroup = 0
      case (arithreq_gkin,arithreq_stress)
         reqgroup = 1
      case (arithreq_basis,arithreq_rhf)
         reqgroup = 2
      case default
         reqgroup = 3
      end select
    end function reqgroup

    !> Apply the function fname to the expression; with a second
    !> argument (0) if twoarg.
    subroutine wrap(fname,twoarg)
      character(len=*), intent(in) :: fname
      logical, intent(in) :: twoarg

      character(len=:), allocatable :: cur

      cur = ""
      if (present(texta)) then
         if (allocated(texta)) cur = trim(texta)
      elseif (present(textf)) then
         cur = trim(textf)
      end if
      if (twoarg) then
         call put(fname // "(" // cur // ",0)",.false.)
      else
         call put(fname // "(" // cur // ")",.false.)
      end if
    end subroutine wrap

    !> A menu entry that replaces the expression with the example str,
    !> with the explanation tip as its tooltip.
    subroutine example(str,tip)
      character(len=*), intent(in) :: str, tip
      if (cell(str,.true.,tip)) call put(str,.false.)
    end subroutine example

    !> Append str to the expression, or replace it.
    subroutine put(str,append)
      character(len=*), intent(in) :: str
      logical, intent(in) :: append
      if (present(texta)) then
         if (.not.allocated(texta)) texta = ""
         if (append) then
            texta = texta // str
         else
            texta = str
         end if
      elseif (present(textf)) then
         if (append) then
            textf = trim(textf) // str
         else
            textf = str
         end if
      end if
      inserted = .true.
    end subroutine put

    !> Open the section anchor of the manual page on expressions.
    subroutine openmanual(anchor)
      character(len=*), intent(in) :: anchor
      str1 = manual // anchor // c_null_char
      call openLink(c_loc(str1))
    end subroutine openmanual

  end function iw_expression_helper

  !> Draw a literature citation (citations module): its one-line text
  !> and, below it, an Open DOI button (disabled if the work has no
  !> DOI) and a Copy-to-clipboard button, indented with indent. tag
  !> makes the button IDs unique in the window.
  module subroutine iw_citation(id,tag,ttshown,indent)
    use interfaces_cimgui
    use citations, only: cite_line, cite_doi_url
    integer, intent(in) :: id
    character(len=*), intent(in) :: tag
    logical, intent(inout) :: ttshown
    logical, intent(in), optional :: indent

    logical :: indent_
    character(len=:), allocatable :: line, url
    character(kind=c_char,len=:), allocatable, target :: str

    indent_ = .false.
    if (present(indent)) indent_ = indent

    line = cite_line(id)
    url = cite_doi_url(id)
    call iw_text(line,wrap=.true.)
    if (indent_) call igIndent(0._c_float)
    if (iw_button("Open DOI##" // tag,disabled=(len(url) == 0))) then
       str = url // c_null_char
       call openLink(c_loc(str))
    end if
    call iw_tooltip("Open the article in the browser",ttshown)
    if (iw_button("Copy##" // tag,sameline=.true.)) then
       str = line // c_null_char
       call igSetClipboardText(c_loc(str))
    end if
    call iw_tooltip("Copy the citation to the clipboard",ttshown)
    if (indent_) call igUnindent(0._c_float)

  end subroutine iw_citation

  !> Whether chemical function a (one of arith_names) can be evaluated
  !> with field f, whose evaluation categories are av; if not, why
  !> explains what it needs.
  module function chemfun_avail(a,f,av,why) result(en)
    use fieldmod, only: field, type_wfn
    use wfn_private, only: wfn_rhf
    use arithmetic, only: arith_name, arithreq_gkin, arithreq_stress, arithreq_basis,&
       arithreq_rhf, arithreq_libxc, arith_have_libxc
    use types, only: field_evaluation_avail, fieldeval_category_gkin, fieldeval_category_stress
    type(arith_name), intent(in) :: a
    type(field), intent(in) :: f
    type(field_evaluation_avail), intent(in) :: av
    character(len=:), allocatable, intent(out) :: why
    logical :: en

    en = .true.
    why = ""
    select case (a%req)
    case (arithreq_gkin)
       en = av%avail(fieldeval_category_gkin)
       why = "Needs the kinetic energy density: a wavefunction field (wfn, wfx, fchk, molden,...)&
          & or DFTB+"
    case (arithreq_stress)
       en = av%avail(fieldeval_category_stress)
       why = "Needs the stress tensor: a molecular wavefunction field (wfn, wfx, fchk, molden,...)"
    case (arithreq_basis)
       en = (f%type == type_wfn)
       if (en) en = allocated(f%wfn%cint)
       why = "Needs a restricted molecular wavefunction with the basis set (fchk)"
    case (arithreq_rhf)
       en = (f%type == type_wfn)
       if (en) en = (f%wfn%wfntyp == wfn_rhf)
       why = "Needs a restricted molecular wavefunction field"
    case (arithreq_libxc)
       en = arith_have_libxc
       why = "Needs critic2 compiled with libxc"
    end select

  end function chemfun_avail

  !> Create a selectable that highlights the current row. Return true
  !> if the selectable is hovered. If clicked is present, return .true.
  !> if clicked. Moving to the row with the keyboard counts as a
  !> click, unless nonav: for rows that a click toggles. In a table,
  !> a selected row is painted as the background of the row.
  module function iw_highlight_selectable(str,clicked,selected,nonav)
    use interfaces_cimgui
    use gui_main, only: g, ColorTableHighlightRow
    character(len=*,kind=c_char), intent(in) :: str
    logical, intent(out), optional :: clicked
    logical, intent(in), optional :: selected
    logical, intent(in), optional :: nonav
    logical :: iw_highlight_selectable

    type(ImVec2) :: sz1, szero, cpos
    real(c_float) :: pos
    integer(c_int) :: flags
    character(kind=c_char,len=:), allocatable, target :: str2
    logical :: ldum, nonav_, intable
    logical(c_bool) :: sel_
    type(ImGuiWindow), pointer :: wptr

    sel_ = .false._c_bool
    if (present(selected)) sel_ = logical(selected,c_bool)
    szero%x = 0
    szero%y = 0
    sz1%x = g%Style%ItemSpacing%x
    sz1%y = g%Style%ItemSpacing%y + g%Style%CellPadding%y + g%Style%FramePadding%y
    call igPushStyleVar_Vec2(ImGuiStyleVar_ItemSpacing,sz1)
    call igPushStyleColor_Vec4(ImGuiCol_HeaderHovered,ImVec4(ColorTableHighlightRow(1),&
       ColorTableHighlightRow(2),ColorTableHighlightRow(3),ColorTableHighlightRow(4)))
    pos = igGetCursorPosX()
    flags = ImGuiSelectableFlags_SpanAllColumns
    flags = ior(flags,ImGuiSelectableFlags_AllowItemOverlap)
    ! (moving to the row with the keyboard selects it, unless asked not to)
    nonav_ = .false.
    if (present(nonav)) nonav_ = nonav
    if (.not.nonav_) flags = ior(flags,ImGuiSelectableFlags_SelectOnNav)
    str2 = trim(str) // c_null_char

    ! In a table, the selectable goes at the top of the cell (where the
    ! row's text was drawn, if the caller drew any: the table sets the
    ! work rect to the cell when the cell begins), so it lands on its
    ! row whether or not the caller submitted an item in the cell. A
    ! SameLine would not do: it follows the last item submitted, which
    ! is in the previous row when this column is clipped off the window
    ! and the caller skipped its text. Outside a table, the selectable
    ! shares the line of the last item
    intable = c_associated(g%CurrentTable) .and. c_associated(g%CurrentWindow)
    if (intable) then
       call c_f_pointer(g%CurrentWindow,wptr)
       call igGetCursorScreenPos(cpos)
       call igSetCursorPosY(igGetCursorPosY() - (cpos%y - wptr%WorkRect%Min%y))
       ! (the selectables of consecutive rows overlap, and so would
       ! their selected colors: the row background does not. It is the
       ! second layer, drawn over the row color of the caller, if any)
       if (sel_) &
          call igTableSetBgColor(ImGuiTableBgTarget_RowBg1,igGetColorU32_Col(ImGuiCol_Header,1._c_float),-1_c_int)
    else
       call igSameLine(0._c_float,0._c_float)
    end if
    ldum = igSelectable_Bool(c_loc(str2),logical(sel_ .and. .not.intable,c_bool),flags,szero)
    if (present(clicked)) clicked = ldum
    call igSetCursorPosX(pos)
    iw_highlight_selectable = .false.
    if (igIsItemHovered(ImGuiHoveredFlags_None)) then
       iw_highlight_selectable = &
          igIsMouseHoveringRect(g%LastItemData%NavRect%min,g%LastItemData%NavRect%max,.false._c_bool)
    end if
    call igPopStyleColor(1_c_int)
    call igPopStyleVar(1_c_int)

  end function iw_highlight_selectable

  ! Returns true if the last item has been hovered for at least thr
  ! seconds. If already_shown (the tooltip has already been displayed),
  ! do not use the delay.
  module function igIsItemHovered_delayed(flags,thr,already_shown)
    use gui_main, only: g
    use interfaces_cimgui, only: igIsItemHovered, igGetItemRectMin, igGetFrameCount, ImVec2
    integer(c_int), value :: flags
    real(c_float), intent(in) :: thr
    logical, intent(in) :: already_shown
    logical(c_bool) :: igIsItemHovered_delayed

    type(ImVec2) :: rmin
    integer(c_int) :: frame
    type(ImVec2), save :: rmin0 = ImVec2(-1._c_float,-1._c_float)
    integer(c_int), save :: frame0 = -10
    real(c_double), save :: time0 = 0d0

    igIsItemHovered_delayed = .false.
    if (.not.igIsItemHovered(flags)) return
    if (already_shown) then
       igIsItemHovered_delayed = .true.
    elseif (g%LastItemData%ID /= 0) then
       igIsItemHovered_delayed = (g%HoveredIdTimer >= thr)
    else
       ! ImGui (1.88) times the hover of items with an ID only: time
       ! that of an item without one (text, image) by its position,
       ! while it stays hovered in consecutive frames. One timer is
       ! enough, because one item is hovered at a time; an item that
       ! moves every frame never gets its tooltip. ImGui 1.89 does this
       ! itself (ImGuiHoveredFlags_DelayNormal): drop this branch then.
       call igGetItemRectMin(rmin)
       frame = igGetFrameCount()
       if (frame > frame0 + 1 .or. rmin%x /= rmin0%x .or. rmin%y /= rmin0%y) time0 = g%Time
       rmin0 = rmin
       frame0 = frame
       igIsItemHovered_delayed = (g%Time - time0 >= thr)
    end if

  end function igIsItemHovered_delayed

  ! Get a date/time string in a format adequate for the GUI
  module function get_time_string() result(output)
    use tools_io, only: string
    character(len=:), allocatable :: output

    integer :: values(8)

    call date_and_time(values=values)

    output = string(values(5),2,pad0=.true.) // ":" // string(values(6),2,pad0=.true.) //&
       ":" // string(values(7),2,pad0=.true.) // " - " // string(values(1)) // "/" // &
       string(values(2)) // "/" // string(values(3))

  end function get_time_string

  !> A duration of t seconds, in whatever unit reads best for its size
  !> (us/ms/s/min/h).
  module function duration_string(t) result(str)
    use tools_io, only: string
    real*8, intent(in) :: t
    character(len=:), allocatable :: str

    if (t < 1d-3) then
       str = string(t*1d6,'f',decimal=0) // " µs"
    elseif (t < 1d0) then
       str = string(t*1d3,'f',decimal=1) // " ms"
    elseif (t < 60d0) then
       str = string(t,'f',decimal=1) // " s"
    elseif (t < 3600d0) then
       str = string(t/60d0,'f',decimal=1) // " min"
    else
       str = string(t/3600d0,'f',decimal=1) // " h"
    end if

  end function duration_string

  !> Read the buffer buf line by line up to the null character. Write
  !> the read lines to logical unit LU
  module subroutine buffer_to_string_array(buf,lu,prefix,suffix)
    use param, only: newline
    character*(*), intent(in) :: buf
    integer, intent(in) :: lu
    character*(*), intent(in), optional :: prefix
    character*(*), intent(in), optional :: suffix

    integer :: idx
    character(kind=c_char,len=:), allocatable, target :: left, pre, suf
    logical :: exloop

    pre = ""
    suf = ""
    if (present(prefix)) pre = prefix
    if (present(suffix)) suf = suffix

    idx = 0
    left = buf(1:index(buf,c_null_char)-1)
    exloop = .false.
    do while (.not.exloop)
       idx = index(left,newline)
       if (idx == 0) then
          idx = len_trim(left) + 1
          exloop = .true.
       end if
       if (len_trim(left(:idx-1)) > 0) then
          write (lu,'(A,A,A)') pre, left(:idx-1), suf
       end if
       if(.not.exloop) left = left(idx+1:)
    end do

  end subroutine buffer_to_string_array

  !> Calculate a nice starting position for the next window based on
  !> the existing windows.
  module subroutine get_nice_next_window_pos(pos)
    use windows, only: nwin, win
    use interfaces_cimgui
    use gui_main, only: mainvwp
    type(ImVec2), intent(out) :: pos

    integer :: i
    real(c_float) :: step
    logical :: found

    step = igGetTextLineHeightWithSpacing()
    pos%x = mainvwp%Pos%x + step
    pos%y = mainvwp%Pos%y + step

    found = .true.
    do while (found)
       pos%x = pos%x + step
       pos%y = pos%y + step

       found = .false.
       do i = 1, nwin
          if (win(i)%isopen.and..not.win(i)%isdocked) then
             if (abs(win(i)%pos(1) - pos%x) < step .and. abs(win(i)%pos(2) - pos%y) < step) then
                found = .true.
                exit
             end if
          end if
       end do
    end do

  end subroutine get_nice_next_window_pos

  !> Get the current working directory from imgui. No trailing /.
  module function get_current_working_dir()
    use interfaces_cimgui, only: getCurrentWorkDir
    use param, only: dirsep
    character(len=:), allocatable :: get_current_working_dir

    character(kind=c_char,len=:), allocatable, target :: strc

    integer :: idum, in

    allocate(character(len=10241) :: strc)
    idum = getCurrentWorkDir(c_loc(strc),10240_c_size_t)
    in = index(strc,c_null_char)-1
    if (strc(in:in) == dirsep.and.in > 0) in = in - 1
    get_current_working_dir = strc(1:in)

  end function get_current_working_dir

  !> The base name of a file: its path with the directory part
  !> removed. Either directory separator is accepted, as in a path
  !> typed with forward slashes on Windows.
  module function file_name_base(file) result(base)
    use param, only: dirsep
    character(len=*), intent(in) :: file
    character(len=:), allocatable :: base

    integer :: idx

    idx = max(index(file,dirsep,back=.true.),index(file,"/",back=.true.))
    base = trim(file(idx+1:))

  end function file_name_base

  !> Take the first file off a list of files separated by null
  !> characters, as the file dialogs give them: file is the first name
  !> of the list that is not blank, and the list is left with the
  !> names after it. file is empty when there are no more.
  module subroutine pop_file(list,file)
    character(len=:), allocatable, intent(inout) :: list
    character(len=:), allocatable, intent(out) :: file

    integer :: idx

    file = ""
    if (.not.allocated(list)) return
    do while (len(list) > 0 .and. len_trim(file) == 0)
       idx = index(list,c_null_char)
       if (idx == 0) idx = len(list) + 1
       file = list(1:idx-1)
       list = list(min(idx+1,len(list)+1):)
    end do
    if (len_trim(file) == 0) file = ""

  end subroutine pop_file

  !> (x.scf.in, x.alm.in), remove the double extension (similar to the
  !> rule in struct_detect_write_format in crystalmod). If the base
  !> name has no extension, return file unchanged (trimmed).
  module function file_name_root(file) result(root)
    use tools_io, only: equal, lower
    use param, only: dirsep
    character(len=*), intent(in) :: file
    character(len=:), allocatable :: root

    character(len=:), allocatable :: ext, ext0
    integer :: idir, idx

    root = trim(file)
    idir = index(root,dirsep,back=.true.)
    idx = index(root(idir+1:),'.',back=.true.)
    if (idx == 0) return
    ext = lower(root(idir+idx+1:))
    root = root(:idir+idx-1)
    ! compound extensions come off whole: .scf.in and .scf.out (quantum
    ! espresso), .alm.in (alamode)
    if (equal(ext,'in') .or. equal(ext,'out')) then
       ext0 = ext
       idx = index(root(idir+1:),'.',back=.true.)
       if (idx > 0) then
          ext = lower(root(idir+idx+1:))
          if (equal(ext,'scf') .or. (equal(ext,'alm') .and. equal(ext0,'in'))) &
             root = root(:idir+idx-1)
       end if
    end if

  end function file_name_root

  !> The directory part of a file path, with its trailing separator
  !> (empty if the path has none). Either directory separator is
  !> accepted, as in file_name_base.
  module function file_name_dir(file) result(dir)
    use param, only: dirsep
    character(len=*), intent(in) :: file
    character(len=:), allocatable :: dir

    integer :: idx

    idx = max(index(file,dirsep,back=.true.),index(file,"/",back=.true.))
    dir = file(1:idx)

  end function file_name_dir

  !> The absolute path of a file: the path itself if it is absolute
  !> (or has a drive letter, on Windows), or the path relative to the
  !> current working directory.
  module function file_name_abs(file) result(abs)
    use param, only: dirsep
    character(len=*), intent(in) :: file
    character(len=:), allocatable :: abs

    logical :: isabs

    abs = trim(adjustl(file))
    isabs = .false.
    if (len(abs) >= 1) isabs = (abs(1:1) == dirsep .or. abs(1:1) == "/")
    if (.not.isabs .and. dirsep == "\" .and. len(abs) >= 2) isabs = (abs(2:2) == ":")
    if (.not.isabs) abs = get_current_working_dir() // dirsep // abs

  end function file_name_abs

  !> A real number x in fixed notation with decimal decimals, without
  !> the trailing zeros (and without the point if nothing follows it).
  module function string_nozeros(x,decimal) result(str)
    use tools_io, only: string
    real*8, intent(in) :: x
    integer, intent(in) :: decimal
    character(len=:), allocatable :: str

    integer :: n

    str = string(x,'f',decimal=decimal)
    n = len(str)
    do while (n > 1 .and. str(n:n) == "0")
       n = n - 1
    end do
    if (str(n:n) == ".") n = n - 1
    str = str(1:n)

  end function string_nozeros

  !> A fractional coordinate x as a fraction (1/2, -1/3, 2), or 0.
  module function frac_string(x) result(str)
    use tools_math, only: rational_approx
    use tools_io, only: string
    real*8, intent(in) :: x
    character(len=:), allocatable :: str

    integer*8 :: q, r

    call rational_approx(x,q,r,1d-4)
    if (q == 0) then
       str = "0"
    elseif (r == 1) then
       str = string(int(q))
    else
       str = string(int(q)) // "/" // string(int(r))
    end if

  end function frac_string

  !> A point in fractional coordinates x as (a, b, c), each component
  !> a fraction (frac_string).
  module function frac_point_string(x) result(str)
    real*8, intent(in) :: x(3)
    character(len=:), allocatable :: str

    str = "(" // frac_string(x(1)) // ", " // frac_string(x(2)) // ", " // frac_string(x(3)) // ")"

  end function frac_point_string

  !xx! private procedures !xx!

  !> A "nice" step (1, 2 or 5 times a power of ten) that divides span
  !> into about ntarget intervals.
  function nice_step(span,ntarget) result(step)
    real*8, intent(in) :: span
    integer, intent(in) :: ntarget
    real*8 :: step

    real*8 :: raw, f
    integer :: ie

    step = 1d0
    if (span <= 0d0) return
    raw = span / real(max(ntarget,1),8)
    ie = floor(log10(raw))
    f = raw / 10d0**ie
    if (f <= 1d0) then
       step = 10d0**ie
    elseif (f <= 2d0) then
       step = 2d0 * 10d0**ie
    elseif (f <= 5d0) then
       step = 5d0 * 10d0**ie
    else
       step = 10d0**(ie+1)
    end if

  end function nice_step

  !> Record str as the text of the current table cell while capturing
  !> (iw_capturing; inside a table, and not blank). If label, str is a
  !> widget label: its ImGui id is not part of the text. If skip, it
  !> is not recorded (it is not part of the cell's text).
  subroutine capture_cell(str,label,skip)
    use interfaces_cimgui
    character(len=*), intent(in) :: str
    logical, intent(in), optional :: label
    logical, intent(in), optional :: skip

    character(len=:), allocatable :: s
    type(capcell), allocatable :: aux(:)
    logical :: label_

    if (.not.iw_capturing) return
    if (present(skip)) then
       if (skip) return
    end if
    if (.not.c_associated(igGetCurrentTable())) return
    label_ = .false.
    if (present(label)) label_ = label
    if (label_) then
       s = strip_id(str)
    else
       s = trim(adjustl(str))
    end if
    if (len(s) == 0) return

    if (ncap == size(cap)) then
       allocate(aux(2*ncap))
       aux(1:ncap) = cap
       call move_alloc(aux,cap)
    end if
    ncap = ncap + 1
    cap(ncap)%row = igTableGetRowIndex()
    cap(ncap)%col = igTableGetColumnIndex()
    cap(ncap)%s = s

  end subroutine capture_cell

  !> The text of a widget label str: without its ImGui id (from "##")
  !> or a terminating null, and without leading and trailing blanks.
  !> Put the next item in the same line as the previous one, after
  !> the usual spacing (sameline) or after the wider space that
  !> separates label-widget pairs (gap).
  subroutine pair_sameline(sameline,gap)
    use interfaces_cimgui, only: igSameLine
    logical, intent(in) :: sameline, gap

    if (gap) then
       call igSameLine(0._c_float,iw_calcwidth(pair_gap,0))
    elseif (sameline) then
       call igSameLine(0._c_float,-1._c_float)
    end if

  end subroutine pair_sameline

  function strip_id(str) result(s)
    character(len=*), intent(in) :: str
    character(len=:), allocatable :: s

    integer :: idx

    s = str
    idx = index(s,c_null_char)
    if (idx > 0) s = s(1:idx-1)
    idx = index(s,"##")
    if (idx > 0) s = s(1:idx-1)
    s = trim(adjustl(s))

  end function strip_id

  !> Deferred-commit bookkeeping for the notlive iw_input* widgets; call
  !> immediately after the widget has been drawn. Takes over the edit state if
  !> the widget was just activated, then reports in editing whether this item is
  !> the one being edited (so its persistent buffer must be refreshed with the
  !> value shown this frame) and in commit whether the edit has just been
  !> finished (Enter, Tab, or click-away), in which case the edit state is
  !> released and the caller writes the value back to its own variable. Holding
  !> this in a single place is what enforces the invariant shared by all the
  !> notlive widgets: only one item is being edited at any time, so a single
  !> edit ID is enough and only the value buffer differs by type.
  subroutine input_edit_update(myid,editing,commit)
    use interfaces_cimgui, only: igIsItemActivated, igIsItemDeactivatedAfterEdit
    integer(c_int), intent(in) :: myid
    logical, intent(out) :: editing
    logical, intent(out) :: commit

    if (logical(igIsItemActivated())) input_editid = myid
    editing = (myid == input_editid)
    commit = (editing .and. logical(igIsItemDeactivatedAfterEdit()))
    if (commit) input_editid = 0_c_int

  end subroutine input_edit_update

  !> The value x brought inside the range of the single precision
  !> reals of the widgets, so its conversion does not overflow.
  elemental function fltcap(x) result(y)
    real*8, intent(in) :: x
    real*8 :: y

    real*8, parameter :: fmax = real(huge(1._c_float),8)

    y = max(min(x,fmax),-fmax)

  end function fltcap

  !> The double precision value of the single precision number x
  !> that a widget returns: the number the widget shows (with
  !> decimal decimals or, if given, sig significant digits) if that
  !> is x in single precision; otherwise, the shortest decimal number
  !> that is. So a field where the user writes 0.7093 gives 0.7093d0
  !> and not 0.70929998...
  function flt2dbl(x,decimal,sig) result(d)
    use tools_io, only: string
    real(c_float), intent(in) :: x
    integer, intent(in) :: decimal
    integer, intent(in), optional :: sig
    real*8 :: d

    integer :: i

    if (present(sig)) then
       if (isdecimal('(ES32.' // string(max(sig-1,0)) // ')')) return
    else
       if (isdecimal('(F32.' // string(max(decimal,0)) // ')')) return
    end if
    do i = 0, 8
       if (isdecimal('(ES32.' // string(i) // ')')) return
    end do
    d = real(x,8)

  contains
    !> Write x with the format fmt and read it as d. True if d is x
    !> in single precision.
    function isdecimal(fmt)
      character(len=*), intent(in) :: fmt
      logical :: isdecimal

      integer :: ios
      character(len=32) :: buf

      isdecimal = .false.
      write (buf,fmt,iostat=ios) x
      if (ios /= 0) return
      read (buf,*,iostat=ios) d
      if (ios /= 0) return
      ! (the range first: the conversion of a number rounded up past
      ! the largest single precision real overflows)
      if (.not.(abs(d) <= real(huge(x),8))) return
      isdecimal = (real(d,c_float) == x)

    end function isdecimal
  end function flt2dbl

  !> Width of a drag-float widget holding n numbers with decimal decimals.
  !> Reserve room for the integer part of the field's range (taken from the
  !> bounds vmin/vmax, active only if havemin/havemax) plus the decimals, so a
  !> large maximum (e.g. a temperature up to 10000) is not clipped; small-valued
  !> fields keep the previous default of (4+decimal) characters. With sig
  !> (general format with sig significant digits) the width is fixed,
  !> and with nchar0 it is that many characters per number (a compact
  !> field, in a table or in a grid of fields of one width).
  function dragfloat_width(n,decimal,vmin,vmax,havemin,havemax,sig,nchar0) result(width)
    use interfaces_cimgui
    use gui_main, only: g
    integer, intent(in) :: n
    integer, intent(in) :: decimal
    real(c_float), intent(in) :: vmin, vmax
    logical, intent(in) :: havemin, havemax
    integer, intent(in), optional :: sig, nchar0
    real(c_float) :: width

    integer :: nintdig, nchar
    real(c_float) :: vabs, wdig

    ! width of a single digit
    wdig = iw_textwidth("0")

    if (present(nchar0)) then
       nchar = nchar0
    elseif (present(sig)) then
       ! general format: sign, the digits, the point, and the exponent (e-06)
       nchar = sig + 6
    else
       ! largest absolute value the field can take
       vabs = 1._c_float
       if (havemax .and. abs(vmax) > vabs) vabs = abs(vmax)
       if (havemin .and. abs(vmin) > vabs) vabs = abs(vmin)

       ! integer digits (biased up near powers of ten so 10000 gets 5, never fewer
       ! than 3 to preserve the old (4+decimal) default for small-valued fields)
       nintdig = int(log10(vabs) + 1e-4_c_float) + 1
       if (nintdig < 3) nintdig = 3

       ! characters in the widest value: sign, integer digits, decimal
       ! point (only if there are decimals) and decimals
       nchar = 1 + nintdig + decimal
       if (decimal > 0) nchar = nchar + 1
    end if
    width = nchar * wdig * n + n * (2 * g%Style%FramePadding%x) + (n-1) * g%Style%ItemInnerSpacing%x

  end function dragfloat_width

  !> Draw the periodicity controls: the "Periodicity" label, the
  !> Follow-selection/Main-cell-only/Manual radio buttons over pertype
  !> when it is given, and the a/b/c cell-count steppers over nc with a
  !> Reset button. Without pertype the steppers are always drawn (the
  !> Display object of a view, which always has an explicit cell
  !> count); with it they appear only in manual mode. Returns true if
  !> the periodicity changed.
  module function iw_periodicity_widget(nc,ttshown,pertype) result(changed)
    use display, only: pertype_follow, pertype_none, pertype_manual
    integer(c_int), intent(inout) :: nc(3)
    logical, intent(inout), optional :: ttshown
    integer(c_int), intent(inout), optional :: pertype
    logical :: changed

    logical :: ldum, dosteppers
    integer :: ipad
    integer(c_int) :: nc_(3)

    changed = .false.

    call iw_text("Periodicity",alignframe=.true.)

    ! the periodicity type, where the caller has one
    dosteppers = .true.
    if (present(pertype)) then
       changed = changed .or. iw_radiobutton("Follow selection",int=pertype,intval=pertype_follow)
       call iw_tooltip("This object is drawn over the cells set in the Display object of the view",ttshown)
       changed = changed .or. iw_radiobutton("Main cell only",int=pertype,intval=pertype_none,sameline=.true.)
       call iw_tooltip("This object is represented only in the main cell and not repeated by translation",&
          ttshown)
       changed = changed .or. iw_radiobutton("Manual",int=pertype,intval=pertype_manual,sameline=.true.)
       call iw_tooltip("Set the number of periodic cells for this object alone",ttshown)
       dosteppers = (pertype == pertype_manual)
    end if
    if (.not.dosteppers) return

    ! number of cells along each axis (all three share a digit width, so
    ! they do not jump around as the counts grow), then the reset
    ipad = ceiling(log10(max(maxval(nc),1) + 0.1))
    nc_ = nc
    ldum = iw_intstepper("aaxis",nc_(1),label="a:",minval=1_c_int,ndigit=ipad,notlive=.true.,&
       tooltip="Number of cells represented along the a crystallographic axis")
    ldum = iw_intstepper("baxis",nc_(2),label="b:",minval=1_c_int,ndigit=ipad,notlive=.true.,&
       sameline=.true.,tooltip="Number of cells represented along the b crystallographic axis")
    ldum = iw_intstepper("caxis",nc_(3),label="c:",minval=1_c_int,ndigit=ipad,notlive=.true.,&
       sameline=.true.,tooltip="Number of cells represented along the c crystallographic axis")
    if (any(nc_ /= nc)) then
       nc = nc_
       changed = .true.
    end if

    if (iw_button("Reset##periodicity",sameline=.true.)) then
       nc = 1
       changed = .true.
    end if
    call iw_tooltip("Reset the number of cells to one",ttshown)

  end function iw_periodicity_widget

  !> Combo that selects one of the fields of system isys (including the
  !> promolecular field 0), listing only the initialized ones. ifield is
  !> updated and the result is true when the selection changed. width is
  !> the widget width (the available content region if absent, which is
  !> what a table cell wants); nonestr is the preview shown when ifield is
  !> not a field of this system. If onlygrid, list only grid fields.
  module function iw_field_combo(strid,isys,ifield,width,nonestr,onlygrid,sameline) result(ch)
    use interfaces_cimgui
    use systems, only: sys
    use fieldmod, only: type_grid
    use tools_io, only: string
    character(len=*,kind=c_char), intent(in) :: strid
    integer, intent(in) :: isys
    integer, intent(inout) :: ifield
    real(c_float), intent(in), optional :: width
    character(len=*), intent(in), optional :: nonestr
    logical, intent(in), optional :: onlygrid
    logical, intent(in), optional :: sameline
    logical :: ch

    integer :: i
    type(ImVec2) :: szero, szavail
    logical(c_bool) :: issel
    logical :: onlygrid_
    character(kind=c_char,len=:), allocatable, target :: str1, str2

    ch = .false.
    onlygrid_ = .false.
    if (present(onlygrid)) onlygrid_ = onlygrid
    if (present(sameline)) then
       if (sameline) call igSameLine(0._c_float,-1._c_float)
    end if
    szero%x = 0
    szero%y = 0
    if (sys(isys)%goodfield(ifield)) then
       str2 = string(ifield) // ": " // trim(sys(isys)%f(ifield)%name) // c_null_char
    elseif (present(nonestr)) then
       str2 = nonestr // c_null_char
    else
       str2 = "<none>" // c_null_char
    end if
    str1 = strid // c_null_char
    if (present(width)) then
       call igSetNextItemWidth(width)
    else
       call igGetContentRegionAvail(szavail)
       call igSetNextItemWidth(szavail%x)
    end if
    if (igBeginCombo(c_loc(str1),c_loc(str2),ImGuiComboFlags_None)) then
       do i = 0, sys(isys)%nf
          if (.not.sys(isys)%f(i)%isinit) cycle
          if (onlygrid_ .and. .not.sys(isys)%goodfield(i,type=type_grid)) cycle
          issel = (ifield == i)
          str2 = string(i) // ": " // trim(sys(isys)%f(i)%name) // c_null_char
          if (igSelectable_Bool(c_loc(str2),issel,ImGuiSelectableFlags_None,szero)) then
             if (ifield /= i) then
                ifield = i
                ch = .true.
             end if
          end if
          if (issel) &
             call igSetItemDefaultFocus()
       end do
       call igEndCombo()
    end if

  end function iw_field_combo

  !> Fill lut (3,n) with n colors evenly sampled from colormap icmap (an
  !> index into iw_cmap_name), from the low end of the map to the high end.
  !> Sampling into a table once is much cheaper than asking implot for every
  !> value to be colored, and the table is what the surface and the legend
  !> share.
  module subroutine iw_colormap_lut(icmap,lut)
    use interfaces_cimgui
    integer, intent(in) :: icmap
    real(c_float), intent(out) :: lut(:,:)

    integer :: i, n
    real(c_float) :: t
    type(ImVec4) :: col

    n = size(lut,2)
    do i = 1, n
       t = 0._c_float
       if (n > 1) t = real(i-1,c_float) / real(n-1,c_float)
       call ipSampleColormap(t,iw_colormap_id(icmap),col)
       lut(1,i) = col%x
       lut(2,i) = col%y
       lut(3,i) = col%z
    end do

  end subroutine iw_colormap_lut

  !> The implot id of colormap icmap (an index into iw_cmap_name).
  module function iw_colormap_id(icmap) result(id)
    use interfaces_cimgui
    integer, intent(in) :: icmap
    integer(c_int) :: id

    ! the implot constants are bind(c) variables, so this cannot be a
    ! parameter table; keep the order the same as iw_cmap_name
    select case (icmap)
    case (2)
       id = ImPlotColormap_Plasma
    case (3)
       id = ImPlotColormap_Hot
    case (4)
       id = ImPlotColormap_Cool
    case (5)
       id = ImPlotColormap_Jet
    case (6)
       id = ImPlotColormap_RdBu
    case (7)
       id = ImPlotColormap_Spectral
    case (8)
       id = ImPlotColormap_Greys
    case default
       id = ImPlotColormap_Viridis
    end select

  end function iw_colormap_id

  !> Draw the color legend of values drawn through a colormap: the
  !> colormap icmap as a horizontal bar that takes the rest of the
  !> line, with tick labels at round values underneath. vlo and vhi
  !> are the values at the two ends of the colormap: the lower is on
  !> the left whichever comes first, as the colors are assigned, and
  !> two equal values are a narrow range around them. With filled
  !> false (nothing is mapped) the bar is drawn empty, but it keeps
  !> its height, so what is under it does not move. Drawn here rather
  !> than with implot's ColormapScale, which labels the ticks its
  !> locator places outside the range and then clips them.
  module subroutine iw_colorbar(icmap,vlo,vhi,filled)
    use interfaces_cimgui
    use gui_main, only: fontsize
    use tools_io, only: string
    integer, intent(in) :: icmap
    real*8, intent(in) :: vlo, vhi
    logical, intent(in) :: filled

    integer, parameter :: nband = 64 ! bands the gradient is drawn with

    integer :: i, ndec, nlab
    integer*8 :: i8
    logical :: usesci
    real*8 :: step, v, span, lo, hi, reps
    real(c_float) :: barw, barh, pad, xa, xb, wl, xprev
    real(c_float) :: lut(3,nband)
    type(ImVec2) :: p0, pa, pb, szdum
    type(ImVec4) :: col
    type(c_ptr) :: dl
    character(kind=c_char,len=:), allocatable, target :: strl

    lo = min(vlo,vhi)
    hi = max(vlo,vhi)
    if (hi <= lo) then
       reps = max(1d-6 * abs(lo),1d-12)
       lo = lo - reps
       hi = hi + reps
    end if
    span = hi - lo

    ! a wide, short bar: the window is short of height, not of width
    barh = 1.2_c_float * fontsize%y
    pad = 0.3_c_float * fontsize%y
    call igGetContentRegionAvail(szdum)
    barw = max(szdum%x - 2._c_float * fontsize%x,iw_calcwidth(20,0))
    call igGetCursorScreenPos(p0)
    dl = igGetWindowDrawList()

    ! the gradient, in bands from the left (lo) to the right (hi), then
    ! labels at round values under the bar: as many as fit without touching,
    ! centered on their value but kept inside the bar, so the ends are not
    ! cut off. One format for the whole scale, so they read as one row: the
    ! values are round multiples of the step, so fixed point needs exactly
    ! the step's decimals; very large or very small ones go scientific
    ! instead of growing a tail of zeros
    if (filled .and. span > 0d0) then
       call iw_colormap_lut(icmap,lut)
       do i = 1, nband
          xa = p0%x + barw * real(i-1,c_float) / real(nband,c_float)
          xb = p0%x + barw * real(i,c_float) / real(nband,c_float)
          pa = ImVec2(xa,p0%y)
          pb = ImVec2(xb + 1._c_float,p0%y + barh)
          col = ImVec4(lut(1,i),lut(2,i),lut(3,i),1._c_float)
          call ImDrawList_AddRectFilled(dl,pa,pb,igGetColorU32_Vec4(col),0._c_float,0_c_int)
       end do

       ! the round step for the labels that fit; a finer one if only
       ! one of its multiples is inside the range (a range that ends just
       ! short of a round value), because one label gives no scale. Five
       ! more intervals always bring the step to half the span or less,
       ! which has two multiples inside
       nlab = max(int(barw / iw_calcwidth(12,0)),1)
       do i = nlab, nlab + 5
          step = nice_step(span,i)
          if (floor(hi/step + 1d-10,8) > ceiling(lo/step - 1d-10,8)) exit
       end do
       ndec = max(-floor(log10(step)),0)
       xprev = p0%x - pad
       usesci = (ndec > 8 .or. max(abs(lo),abs(hi)) >= 1d5)
       ! 64-bit bounds: v/step is unbounded for a small user-typed range
       ! at a large offset, even though the tick count itself is bounded
       do i8 = ceiling(lo/step - 1d-10,8), floor(hi/step + 1d-10,8)
          v = real(i8,8) * step
          if (v < lo .or. v > hi) cycle
          if (usesci) then
             strl = string(v,'e',decimal=2) // c_null_char
          elseif (ndec == 0) then
             strl = string(nint(v)) // c_null_char ! whole numbers, without a trailing dot
          else
             strl = string(v,'f',decimal=ndec) // c_null_char
          end if
          wl = iw_textwidth(strl)
          xa = p0%x + barw * real((v - lo) / span,c_float) - 0.5_c_float * wl
          xa = min(max(xa,p0%x),p0%x + barw - wl)
          if (xa < xprev + pad) cycle ! it would touch the label before it
          xprev = xa + wl
          pa = ImVec2(xa,p0%y + barh + pad)
          call ImDrawList_AddText_Vec2(dl,pa,igGetColorU32_Col(ImGuiCol_Text,1._c_float),&
             c_loc(strl),c_null_ptr)
       end do
    end if

    ! the frame goes on top of the bands, and stands alone when there are none
    pa = ImVec2(p0%x,p0%y)
    pb = ImVec2(p0%x + barw,p0%y + barh)
    call ImDrawList_AddRect(dl,pa,pb,igGetColorU32_Col(ImGuiCol_Border,1._c_float),&
       0._c_float,0_c_int,1._c_float)

    ! reserve the space the bar and its labels occupy
    szdum = ImVec2(barw,barh + pad + fontsize%y)
    call igDummy(szdum)

  end subroutine iw_colorbar

  !> The colormap combo of an object colored by values (icmap, an
  !> index into iw_cmap_name; choosing one ends icmap_auto, the
  !> colormap that follows the values). idsuffix makes the ID unique
  !> and tooltip explains what is colored; with gap, the line
  !> continues one that has widgets already. Returns whether it
  !> changed.
  module function iw_colormap_widget(icmap,icmap_auto,idsuffix,tooltip,gap,ttshown) result(changed)
    integer, intent(inout) :: icmap
    logical, intent(inout) :: icmap_auto
    character(len=*), intent(in) :: idsuffix, tooltip
    logical, intent(in) :: gap
    logical, intent(inout) :: ttshown
    logical :: changed

    integer :: isc

    call iw_text("Colormap",alignframe=.true.,gap=gap)
    isc = max(min(icmap,iw_ncmap),1)
    call iw_combo_simple("##" // idsuffix // "cmap",iw_cmap_optstr,isc,sameline=.true.,changed=changed,&
       startsatone=.true.)
    if (changed) then
       icmap = isc
       icmap_auto = .false. ! the user has chosen: stop suggesting
    end if
    call iw_tooltip(tooltip,ttshown)

  end function iw_colormap_widget

  !> The range of the colormap of an object colored by values, in a
  !> line: whether it follows the values (maprange_auto; tooltip says
  !> which values) and the range, to type if it does not and
  !> otherwise as text, if it is known (the object was drawn with it).
  !> With scale, the range is shown and typed multiplied by it (other
  !> units). idsuffix makes the IDs unique. With gap, the line
  !> continues one that has widgets already; decimal is the number of
  !> decimals of the range written as text (default 4; fewer where
  !> the line is short of room). Returns whether any changed.
  module function iw_maprange_widgets(maprange,maprange_auto,known,idsuffix,tooltip,ttshown,scale,gap,decimal) result(changed)
    use tools_io, only: string
    real*8, intent(inout) :: maprange(2)
    logical, intent(inout) :: maprange_auto
    logical, intent(in) :: known
    character(len=*), intent(in) :: idsuffix, tooltip
    logical, intent(inout) :: ttshown
    real*8, intent(in), optional :: scale
    logical, intent(in), optional :: gap
    integer, intent(in), optional :: decimal
    logical :: changed

    logical :: ch, gap_
    integer :: ndec
    real*8 :: speed, sc

    sc = 1d0
    if (present(scale)) sc = scale
    gap_ = .false.
    if (present(gap)) gap_ = gap
    ndec = 4
    if (present(decimal)) ndec = decimal
    changed = iw_checkbox("Auto range##" // idsuffix // "auto",maprange_auto,labelleft=.true.,gap=gap_)
    call iw_tooltip(tooltip,ttshown)
    call iw_text("Range",alignframe=.true.,gap=.true.)
    if (.not.maprange_auto) then
       speed = max(0.01d0 * maxval(abs(maprange)) * sc,1d-6)
       ch = iw_dragfloat_real8("##" // idsuffix // "range",x2=maprange,speed=speed,scale=sc,sig=4,sameline=.true.)
       changed = changed .or. ch
       call iw_tooltip("Values at the two ends of the colormap",ttshown)
    elseif (known) then
       call iw_text("[" // string(sc*maprange(1),'e',decimal=ndec) // ", " // string(sc*maprange(2),'e',decimal=ndec) //&
          "]",sameline=.true.)
    else
       call iw_text("[--, --]",sameline=.true.)
    end if

  end function iw_maprange_widgets

  !> The estimated time of a calculation (secs, seconds), where the
  !> form says how big the calculation is: "~" and the time, after
  !> what the line has already, in the color of disabled text, or in
  !> the danger color if it is longer than iw_cost_warn. tooltip says
  !> what the estimate is made from (a default if not given). Nothing
  !> is drawn for a negative time (not known).
  module subroutine iw_cost_text(secs,ttshown,tooltip)
    real*8, intent(in) :: secs
    logical, intent(inout) :: ttshown
    character(len=*), intent(in), optional :: tooltip

    logical :: long

    if (secs < 0d0) return
    long = (secs > iw_cost_warn)
    call iw_text("~" // duration_string(secs),sameline=.true.,danger=long,disabled=.not.long)
    if (present(tooltip)) then
       call iw_tooltip(tooltip,ttshown)
    else
       call iw_tooltip("Estimated time of the calculation, from the measured cost of evaluating the&
          & quantity at a point (in red if it is long)",ttshown)
    end if

  end subroutine iw_cost_text

  !> The opacity widget of an object, with its label, continuing a
  !> line that has widgets already. idsuffix makes the ID unique and
  !> what names what is drawn in the tooltip. Returns whether it
  !> changed.
  module function iw_opacity_widget(alpha,idsuffix,what,ttshown) result(changed)
    use interfaces_cimgui, only: ImGuiSliderFlags_AlwaysClamp
    real*8, intent(inout) :: alpha
    character(len=*), intent(in) :: idsuffix, what
    logical, intent(inout) :: ttshown
    logical :: changed

    call iw_text("Opacity",alignframe=.true.,gap=.true.)
    changed = iw_dragfloat_real8("##" // idsuffix // "alpha",x1=alpha,speed=0.005d0,min=0d0,max=1d0,&
       decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
    call iw_tooltip("Opacity of the " // what // " (0 = transparent, 1 = opaque)",ttshown)

  end function iw_opacity_widget

  !> Draw a plot of the given curves with id strid (## and the name),
  !> axis labels xlabel and ylabel, and size width times height (as in
  !> ImGui: negative to fill the space available). The legend comes
  !> from the labels of the curves, and goes in the top left corner
  !> or in corner legendloc (ImPlotLocation_*). If refit, set the axes to
  !> show all the curves and return refit as false: the caller sets
  !> it when the curves change and keeps it between frames, because
  !> a plot that is out of view is not drawn. Otherwise the zoom of
  !> the user is kept. With legendout, the legend goes outside the
  !> area of the plot, beside that corner, where it hides no curve,
  !> and a click on one of its entries does not hide the curve (the
  !> caller has its own way, which an image of the plot follows).
  !> If lims is present, it returns the limits of
  !> the axes (xmin, xmax, ymin, ymax). With forprint (for an image
  !> in a print context), the plot takes no input and its axes are
  !> lims. If hovered is present, it returns whether the mouse is
  !> over the area of the plot; if mouse is present, it returns
  !> where, when it is: its position in the units of the axes (x, y)
  !> and the pixels that a unit of each axis takes (x, y), for the
  !> caller to find what is under it. If xfit is present, refit sets
  !> the horizontal axis to that range instead of that of the curves,
  !> and if yfit is present, the value axis to that one (for curves
  !> whose changes are small next to their values).
  !> The curves in marks, if present, are drawn over the others with
  !> a thicker line, to mark something in them: a refit does not
  !> count them (and a label that is only a ## suffix keeps them out
  !> of the legend).
  module subroutine iw_plot_curves(strid,curves,xlabel,ylabel,width,height,refit,legendloc,lims,forprint,&
     legendout,hovered,mouse,xfit,marks,yfit)
    use interfaces_cimgui
    character(len=*,kind=c_char), intent(in) :: strid
    type(iw_plotcurve), intent(in), target :: curves(:)
    character(len=*,kind=c_char), intent(in) :: xlabel
    character(len=*,kind=c_char), intent(in) :: ylabel
    real(c_float), intent(in) :: width, height
    logical, intent(inout) :: refit
    integer(c_int), intent(in), optional :: legendloc
    real*8, intent(inout), optional :: lims(4)
    logical, intent(in), optional :: forprint
    logical, intent(in), optional :: legendout
    logical, intent(out), optional :: hovered
    real*8, intent(out), optional :: mouse(4)
    real*8, intent(in), optional :: xfit(2)
    type(iw_plotcurve), intent(in), target, optional :: marks(:)
    real*8, intent(in), optional :: yfit(2)

    integer :: i, n
    integer(c_int) :: loc, flags, lflags
    logical :: sticks, isprint
    real*8 :: xlo, xhi, ylo, yhi, pad
    real(c_double) :: mx, my
    real(c_float) :: px(2), py(2)
    type(ImVec2) :: sz
    character(kind=c_char,len=:), allocatable, target :: str1, str2

    real(c_float), parameter :: lineweight = 2._c_float
    real(c_float), parameter :: markweight = 4._c_float

    if (present(hovered)) hovered = .false.
    if (present(mouse)) mouse = 0d0
    isprint = .false.
    if (present(forprint)) isprint = forprint .and. present(lims)
    sz%x = width
    sz%y = height
    str1 = trim(strid) // c_null_char
    flags = ImPlotFlags_NoTitle
    if (isprint) flags = ior(flags,ImPlotFlags_NoInputs)
    if (.not.ipBeginPlot(c_loc(str1),sz,flags)) return
    str1 = trim(xlabel) // c_null_char
    str2 = trim(ylabel) // c_null_char
    call ipSetupAxes(c_loc(str1),c_loc(str2),ImPlotAxisFlags_None,ImPlotAxisFlags_None)
    ! (always: the plot remembers the corner of its last legend)
    loc = ImPlotLocation_NorthWest
    if (present(legendloc)) loc = legendloc
    lflags = 0_c_int
    if (present(legendout)) then
       if (legendout) lflags = ior(ImPlotLegendFlags_Outside,ImPlotLegendFlags_NoButtons)
    end if
    call ipSetupLegend(loc,lflags)

    ! the axes that show all the curves: zero is always in the value
    ! axis, and there is some room above and below, and on the sides
    ! if there are sticks (the first and the last would be on the frame)
    if (isprint) then
       call ipSetupAxisLimits(ImAxis_X1,lims(1),lims(2),ImPlotCond_Always)
       call ipSetupAxisLimits(ImAxis_Y1,lims(3),lims(4),ImPlotCond_Always)
    elseif (refit) then
       sticks = .false.
       xlo = huge(1d0)
       xhi = -huge(1d0)
       ylo = 0d0
       yhi = 0d0
       do i = 1, size(curves,1)
          n = npoints(curves(i))
          if (n == 0) cycle
          xlo = min(xlo,minval(curves(i)%x(1:n)))
          xhi = max(xhi,maxval(curves(i)%x(1:n)))
          ylo = min(ylo,minval(curves(i)%y(1:n)))
          yhi = max(yhi,maxval(curves(i)%y(1:n)))
          if (curves(i)%kind == iw_plotkind_sticks) then
             sticks = .true.
             ylo = min(ylo,curves(i)%base)
             yhi = max(yhi,curves(i)%base)
          end if
       end do
       if (xhi >= xlo) then
          if (.not.(xhi > xlo)) xhi = xlo + 1d0
          if (.not.(yhi > ylo)) yhi = ylo + 1d0
          pad = 0.05d0 * (yhi - ylo)
          if (ylo < 0d0) ylo = ylo - pad
          yhi = yhi + pad
          if (present(yfit)) then
             ylo = yfit(1)
             yhi = yfit(2)
          end if
          if (present(xfit)) then
             xlo = xfit(1)
             xhi = xfit(2)
          elseif (sticks) then
             pad = 0.02d0 * (xhi - xlo)
             xlo = xlo - pad
             xhi = xhi + pad
          end if
          call ipSetupAxisLimits(ImAxis_X1,xlo,xhi,ImPlotCond_Always)
          call ipSetupAxisLimits(ImAxis_Y1,ylo,yhi,ImPlotCond_Always)
       end if
       refit = .false.
    end if

    ! the curves, and the marks over them
    do i = 1, size(curves,1)
       call draw_curve(curves(i),lineweight)
    end do
    if (present(marks)) then
       do i = 1, size(marks,1)
          call draw_curve(marks(i),markweight)
       end do
    end if
    if (present(lims) .and. .not.isprint) call ipGetPlotCurrentLimits(lims(1),lims(2),lims(3),lims(4))

    ! where the mouse is, for the caller
    if ((present(hovered) .or. present(mouse)) .and. .not.isprint) then
       if (ipIsPlotHovered()) then
          if (present(hovered)) hovered = .true.
          if (present(mouse)) then
             call ipGetPlotMousePos(mx,my)
             call ipPlotToPixels(mx,my,ImAxis_X1,ImAxis_Y1,px(1),py(1))
             call ipPlotToPixels(mx+1._c_double,my+1._c_double,ImAxis_X1,ImAxis_Y1,px(2),py(2))
             mouse = (/real(mx,8),real(my,8),real(abs(px(2)-px(1)),8),real(abs(py(2)-py(1)),8)/)
          end if
       end if
    end if
    call ipEndPlot()

  contains
    !> Number of points of curve c (zero if it has none).
    function npoints(c) result(n)
      type(iw_plotcurve), intent(in) :: c
      integer :: n

      n = 0
      if (allocated(c%x) .and. allocated(c%y)) n = min(size(c%x,1),size(c%y,1))

    end function npoints

    !> Draw curve c with a line of the given weight.
    subroutine draw_curve(c,weight)
      type(iw_plotcurve), intent(in), target :: c
      real(c_float), intent(in) :: weight

      integer :: k, n
      character(kind=c_char,len=:), allocatable, target :: label
      real(c_double), allocatable, target :: xseg(:), yseg(:)

      n = npoints(c)
      if (n == 0) return
      label = ""
      if (allocated(c%label)) label = c%label
      label = label // c_null_char
      call ipSetNextLineStyle(ImVec4(c%rgb(1),c%rgb(2),c%rgb(3),1._c_float),weight)

      if (c%kind == iw_plotkind_sticks) then
         ! one segment from the base to each point
         allocate(xseg(2*n),yseg(2*n))
         do k = 1, n
            xseg(2*k-1) = c%x(k)
            xseg(2*k) = c%x(k)
            yseg(2*k-1) = c%base
            yseg(2*k) = c%y(k)
         end do
         call ipPlotLine(c_loc(label),c_loc(xseg),c_loc(yseg),int(2*n,c_int),ImPlotLineFlags_Segments,0_c_int)
      else
         call ipPlotLine(c_loc(label),c_loc(c%x),c_loc(c%y),int(n,c_int),ImPlotLineFlags_SkipNaN,0_c_int)
      end if

    end subroutine draw_curve

  end subroutine iw_plot_curves

end submodule proc
