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

! Some utilities for building the GUI: wrappers around ImGui routines,
! math utilities adapted from the glm library,...
module utils
  use iso_c_binding
  use param, only: newline
  implicit none

  private

  ! Where an expression is evaluated, for the examples of the
  ! expression helper (iw_expression_helper)
  integer, parameter, public :: iw_exprctx_field = 1 ! a new field, everywhere in space (LOAD AS)
  integer, parameter, public :: iw_exprctx_point = 2 ! a property at points (POINTPROP)
  integer, parameter, public :: iw_exprctx_atoms = 3 ! at the atomic positions (geometry filter)
  integer, parameter, public :: iw_exprctx_iso = 4 ! on an isosurface (its colors)

  ! What an arithmetic expression can contain, for the tooltips of the
  ! places that take one (the atom filter, the isosurface color map,...)
  character(len=*), parameter, public :: iw_arith_help = &
     "An arithmetic expression over the fields of this system ($0 is the promolecular density,&
     & $1 the first field loaded,...), the structural variables (@x, @y, @z,...), and the usual&
     & operators and functions. Examples:"//newline//&
     "- '$1' = the value of field 1"//newline//&
     "- '$1-$2' = the difference between two fields"//newline//&
     "- 'log(abs($1))' = a function of a field"//newline//&
     "- '@x < 3' = a comparison (non-zero is true)"

  ! the space between label-widget pairs in a line (gap option of
  ! iw_text and iw_checkbox), in characters
  integer, parameter, public :: pair_gap = 3

  ! the space between the framed icon buttons of a row
  ! (iw_icon_togglebutton with framed and sameline), in pixels
  real(c_float), parameter, public :: iw_framed_gap = 5._c_float

  ! the state of a section of a form (iw_separatortext): shown, and
  ! showing its less common settings (More/Less)
  type, public :: iw_section
     logical :: open = .true.
     logical :: more = .false.
  end type iw_section

  ! a curve of a plot (iw_plot_curves). Two curves with the same label
  ! are one entry in the legend.
  integer, parameter, public :: iw_plotkind_line = 0 ! a line through the points
  integer, parameter, public :: iw_plotkind_sticks = 1 ! a vertical line from the base to each point
  type, public :: iw_plotcurve
     character(len=:), allocatable :: label ! name in the legend (may carry a ## suffix)
     integer :: kind = iw_plotkind_line ! how it is drawn (iw_plotkind_*)
     real(c_float) :: rgb(3) = 1._c_float ! color
     real(c_double), allocatable :: x(:), y(:) ! the points
     real(c_double) :: base = 0._c_double ! sticks: the value they start from
  end type iw_plotcurve

  ! Continuous colormaps offered by the GUI, in the order they are shown. They
  ! are implot's own, so a mapped surface and an implot color legend come from
  ! the same table. The implot ids are bind(c) variables (not parameters), so
  ! the mapping from these indices to them is resolved at run time in
  ! iw_colormap_id.
  integer, parameter, public :: iw_ncmap = 8
  character(len=8), parameter, public :: iw_cmap_name(iw_ncmap) = &
     (/ character(len=8) :: "Viridis", "Plasma", "Hot", "Cool", "Jet", "RdBu", "Spectral", "Greys" /)
  character(len=*), parameter, public :: iw_cmap_optstr = &
     "Viridis"//c_null_char//"Plasma"//c_null_char//"Hot"//c_null_char//"Cool"//c_null_char//&
     "Jet"//c_null_char//"RdBu"//c_null_char//"Spectral"//c_null_char//"Greys"//c_null_char
  ! a calculation estimated to take longer than this (s) has its
  ! estimate in the danger color (iw_cost_text)
  real*8, parameter, public :: iw_cost_warn = 3d0

  integer, parameter, public :: iw_cmap_viridis = 1 ! perceptual sequential (the usual default)
  integer, parameter, public :: iw_cmap_hot = 3 ! black-red-yellow-white
  integer, parameter, public :: iw_cmap_jet = 5 ! blue-green-red
  integer, parameter, public :: iw_cmap_rdbu = 6 ! diverging, for values that change sign

  ! Space skipped by iw_setpos_bottomright in the window being drawn
  ! (reset by window_draw); not content, for grow-to-fit windows
  real(c_float), public :: iw_bottom_skip = 0._c_float

  ! The row of buttons at the bottom of a window (iw_setpos_bottomright)
  ! stays in view however tall the content is: window_draw draws the
  ! content in a scrolling child region that leaves room for the row
  ! (iw_bottomrow_begin), and iw_setpos_bottomright ends the region
  ! before placing the row in the window itself. iw_bottomrow_height:
  ! the window height that shows all the content and the row (-1 = no
  ! region this frame), for the windows that grow to their content
  real(c_float), public :: iw_bottomrow_height = -1._c_float
  ! Window-local y of the row of buttons iw_setpos_bottomright placed
  ! in the window being drawn (-1 if it placed none): where the window
  ! framework draws the Help button, at the left end of the row
  real(c_float), public :: iw_bottomrow_ypos = -1._c_float
  real(c_float), public :: iw_bottomrow_xpos = 0._c_float ! window-local x where that row starts (the Help button needs the room to its left)
  logical :: iw_bottomrow_open = .false. ! the region is open
  real(c_float) :: iw_bottomrow_y0 = 0._c_float ! where it starts in the window

  ! Writing a table as text: while iw_capturing, the cell widgets
  ! (iw_text, iw_button and the badges drawn with it, iw_inputtext,
  ! iw_dragfloat_real8) record the text they show in the current table
  ! cell, by row and column (iw_capture_begin/iw_capture_end)
  logical, public :: iw_capturing = .false.
  type capcell
     integer :: row = 0 ! table row (igTableGetRowIndex)
     integer :: col = 0 ! table column (igTableGetColumnIndex)
     character(len=:), allocatable :: s ! the text
  end type capcell
  integer :: ncap = 0
  type(capcell), allocatable :: cap(:)
  ! where a table is written (iw_table_write_items)
  integer, parameter, public :: iw_tblwrite_none = 0
  integer, parameter, public :: iw_tblwrite_output = 1
  integer, parameter, public :: iw_tblwrite_file = 2
  integer, parameter, public :: iw_tblwrite_console = 3

  !xx! proc submodule !xx!
  public :: iw_periodictable
  public :: iw_inputtext
  public :: iw_dragfloat_realc
  public :: iw_dragfloat_real8
  public :: iw_inputint
  public :: iw_inputint3
  public :: iw_inputfloat
  public :: iw_inputfloat3
  public :: iw_clamp_color3
  public :: iw_clamp_color4
  public :: iw_coloredit
  public :: iw_colormap_lut
  public :: iw_field_combo
  public :: iw_periodicity_widget
  public :: iw_colormap_id
  public :: iw_colorbar
  public :: iw_colormap_widget
  public :: iw_maprange_widgets
  public :: iw_cost_text
  public :: iw_opacity_widget
  public :: iw_setposx_fromend
  public :: iw_setpos_bottomright
  public :: iw_bottomrow_begin
  public :: iw_bottomrow_end
  public :: iw_window_width
  public :: iw_blank_background
  public :: iw_wait_overlay
  public :: iw_calcheight
  public :: iw_calcwidth
  public :: iw_textwidth
  public :: iw_table_column
  public :: iw_table_headers_row
  public :: iw_table_sort_specs
  public :: iw_capture_begin
  public :: iw_capture_end
  public :: iw_capture_abort
  public :: iw_capture_text
  public :: iw_table_write_items
  public :: iw_beginmenu
  public :: iw_begintabitem
  public :: iw_close_event
  public :: iw_combo_simple
  public :: iw_radiobutton
  public :: iw_intstepper
  public :: iw_checkbox
  public :: iw_text
  public :: iw_separatortext
  public :: iw_separatortext_height
  public :: iw_button
  public :: iw_atom_button
  public :: iw_icon_button
  public :: iw_icon_togglebutton
  public :: iw_iconbutton_height
  public :: iw_flyout_button
  public :: iw_caption_below
  public :: iw_caption_width
  public :: iw_push_iconrow_frame
  public :: iw_pop_iconrow_frame
  public :: iw_close_button
  public :: iw_cell_right
  public :: iw_menuitem
  public :: iw_tooltip, iw_tooltip_wrapwidth, iw_tooltip_wraptext
  public :: iw_helpermark
  public :: iw_expression_helper
  public :: iw_citation
  public :: chemfun_avail
  public :: iw_highlight_selectable
  public :: iw_plot_curves
  public :: igIsItemHovered_delayed
  public :: get_time_string
  public :: duration_string
  public :: buffer_to_string_array
  public :: get_nice_next_window_pos
  public :: get_current_working_dir
  public :: file_name_root
  public :: file_name_base
  public :: pop_file
  public :: file_name_dir
  public :: file_name_abs
  public :: string_nozeros
  public :: frac_string
  public :: frac_point_string
  !xx! math submodule !xx!
  public :: infiniteperspective
  public :: ortho
  public :: lookat
  public :: project
  public :: unproject
  public :: translate
  public :: rotate
  public :: mult
  public :: invmult

  ! module procedure interfaces
  interface
     !xx! proc submodule !xx!
     module function iw_periodictable()
       integer :: iw_periodictable
     end function iw_periodictable
     module function iw_inputtext(label,bufsize,texta,textf,width,grabfocus,sameline,notlive,flags,&
        nlines,selectall)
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
     end function iw_inputtext
     module function iw_dragfloat_realc(str,x1,x2,x3,x4,speed,min,max,scale,decimal,&
        sameline,notlive,flags)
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
     end function iw_dragfloat_realc
     module function iw_dragfloat_real8(str,x1,x2,x3,x4,speed,min,max,scale,decimal,&
        sameline,notlive,committed,flags,sig,nchar)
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
     end function iw_dragfloat_real8
     module function iw_inputint(str,ival,step,step_fast,width,sameline,notlive,flags)
       character(len=*,kind=c_char), intent(in) :: str
       integer(c_int), intent(inout) :: ival
       integer(c_int), intent(in), optional :: step, step_fast
       integer, intent(in), optional :: width
       logical, intent(in), optional :: sameline
       logical, intent(in), optional :: notlive
       integer(c_int), intent(in), optional :: flags
       logical :: iw_inputint
     end function iw_inputint
     module function iw_inputint3(str,ival,width,sameline,notlive,flags)
       character(len=*,kind=c_char), intent(in) :: str
       integer(c_int), intent(inout) :: ival(3)
       integer, intent(in), optional :: width
       logical, intent(in), optional :: sameline
       logical, intent(in), optional :: notlive
       integer(c_int), intent(in), optional :: flags
       logical :: iw_inputint3
     end function iw_inputint3
     module function iw_inputfloat(str,val,step,step_fast,decimal,width,sameline,notlive,flags)
       character(len=*,kind=c_char), intent(in) :: str
       real(c_float), intent(inout) :: val
       real(c_float), intent(in), optional :: step, step_fast
       integer, intent(in), optional :: decimal
       integer, intent(in), optional :: width
       logical, intent(in), optional :: sameline
       logical, intent(in), optional :: notlive
       integer(c_int), intent(in), optional :: flags
       logical :: iw_inputfloat
     end function iw_inputfloat
     module function iw_inputfloat3(str,val,decimal,width,sameline,notlive,flags)
       character(len=*,kind=c_char), intent(in) :: str
       real(c_float), intent(inout) :: val(3)
       integer, intent(in), optional :: decimal
       integer, intent(in), optional :: width
       logical, intent(in), optional :: sameline
       logical, intent(in), optional :: notlive
       integer(c_int), intent(in), optional :: flags
       logical :: iw_inputfloat3
     end function iw_inputfloat3
     module subroutine iw_clamp_color3(rgb)
       real(c_float), intent(inout) :: rgb(3)
     end subroutine iw_clamp_color3
     module subroutine iw_clamp_color4(rgba)
       real(c_float), intent(inout) :: rgba(4)
     end subroutine iw_clamp_color4
     module function iw_coloredit(str,rgb,rgba,sameline,nolabel,nointeraction)
       character(len=*,kind=c_char), intent(in) :: str
       real(c_float), intent(inout), optional :: rgb(3)
       real(c_float), intent(inout), optional :: rgba(4)
       logical, intent(in), optional :: sameline, nolabel, nointeraction
       logical :: iw_coloredit
     end function iw_coloredit
     module subroutine iw_setposx_fromend(ntext,nbutton)
       integer, intent(in) :: ntext
       integer, intent(in) :: nbutton
     end subroutine iw_setposx_fromend
     module subroutine iw_blank_background()
     end subroutine iw_blank_background
     module subroutine iw_wait_overlay(title,info,cancellable)
       character(len=*), intent(in) :: title
       character(len=*), intent(in) :: info
       logical, intent(in) :: cancellable
     end subroutine iw_wait_overlay
     module subroutine iw_bottomrow_begin()
     end subroutine iw_bottomrow_begin
     module subroutine iw_bottomrow_end()
     end subroutine iw_bottomrow_end
     module function iw_bottomrow_room()
       real(c_float) :: iw_bottomrow_room
     end function iw_bottomrow_room
     module function iw_window_width()
       real(c_float) :: iw_window_width
     end function iw_window_width
     module subroutine iw_setpos_bottomright(ntext,nbutton,ncheck,centered)
       integer, intent(in) :: ntext
       integer, intent(in) :: nbutton
       integer, intent(in), optional :: ncheck
       logical, intent(in), optional :: centered
     end subroutine iw_setpos_bottomright
     module subroutine iw_table_headers_row(icol,shorts,freezetop,autofit,rclicked,writemenu,ttshown,&
        tooltips)
       integer(c_int), intent(in), optional :: icol(:)
       character(len=*,kind=c_char), intent(in), optional :: shorts
       logical, intent(in), optional :: freezetop
       logical, intent(in), optional :: autofit
       logical, intent(out), optional :: rclicked
       integer, intent(out), optional :: writemenu
       logical, intent(inout), optional :: ttshown
       character(len=*,kind=c_char), intent(in), optional :: tooltips
     end subroutine iw_table_headers_row
     module subroutine iw_capture_begin()
     end subroutine iw_capture_begin
     module subroutine iw_capture_abort()
     end subroutine iw_capture_abort
     module subroutine iw_capture_text(str,label)
       character(len=*), intent(in) :: str
       logical, intent(in), optional :: label
     end subroutine iw_capture_text
     module subroutine iw_capture_end(lu,title,ierr)
       integer, intent(in) :: lu
       character(len=*), intent(in) :: title
       integer, intent(out) :: ierr
     end subroutine iw_capture_end
     module subroutine iw_table_write_items(iwrite,ttshown)
       integer, intent(inout) :: iwrite
       logical, intent(inout), optional :: ttshown
     end subroutine iw_table_write_items
     module function iw_table_sort_specs(sortcid,sortdir,defcid,consume) result(dirty)
       integer(c_int), intent(inout) :: sortcid, sortdir
       integer(c_int), intent(in) :: defcid
       logical, intent(in) :: consume
       logical :: dirty
     end function iw_table_sort_specs
     module subroutine iw_table_column(label,id,icol,sortid,icolsort,flags,width)
       character(len=*,kind=c_char), intent(in) :: label
       integer(c_int), intent(in), optional :: id
       integer, intent(inout), optional :: icol
       integer, intent(in), optional :: sortid
       integer, intent(inout), optional :: icolsort(0:)
       integer(c_int), intent(in), optional :: flags
       real(c_float), intent(in), optional :: width
     end subroutine iw_table_column
     module function iw_beginmenu(label,enabled,emphasis)
       character(len=*,kind=c_char), intent(in) :: label
       logical, intent(in), optional :: enabled
       logical, intent(in), optional :: emphasis
       logical :: iw_beginmenu
     end function iw_beginmenu
     module function iw_begintabitem(label,flags)
       character(len=*,kind=c_char), intent(in) :: label
       integer(c_int), intent(in), optional :: flags
       logical :: iw_begintabitem
     end function iw_begintabitem
     module function iw_close_event(focused,okcloses)
       logical, intent(in) :: focused
       logical, intent(in), optional :: okcloses
       logical :: iw_close_event
     end function iw_close_event
     module function iw_periodicity_widget(nc,ttshown,pertype) result(changed)
       integer(c_int), intent(inout) :: nc(3)
       logical, intent(inout), optional :: ttshown
       integer(c_int), intent(inout), optional :: pertype
       logical :: changed
     end function iw_periodicity_widget
     module function iw_field_combo(strid,isys,ifield,width,nonestr,onlygrid,sameline) result(ch)
       character(len=*,kind=c_char), intent(in) :: strid
       integer, intent(in) :: isys
       integer, intent(inout) :: ifield
       real(c_float), intent(in), optional :: width
       character(len=*), intent(in), optional :: nonestr
       logical, intent(in), optional :: onlygrid
       logical, intent(in), optional :: sameline
       logical :: ch
     end function iw_field_combo
     module subroutine iw_colormap_lut(icmap,lut)
       integer, intent(in) :: icmap
       real(c_float), intent(out) :: lut(:,:)
     end subroutine iw_colormap_lut
     module function iw_colormap_id(icmap) result(id)
       integer, intent(in) :: icmap
       integer(c_int) :: id
     end function iw_colormap_id
     module subroutine iw_colorbar(icmap,vlo,vhi,filled)
       integer, intent(in) :: icmap
       real*8, intent(in) :: vlo, vhi
       logical, intent(in) :: filled
     end subroutine iw_colorbar
     module function iw_colormap_widget(icmap,icmap_auto,idsuffix,tooltip,gap,ttshown) result(changed)
       integer, intent(inout) :: icmap
       logical, intent(inout) :: icmap_auto
       character(len=*), intent(in) :: idsuffix, tooltip
       logical, intent(in) :: gap
       logical, intent(inout) :: ttshown
       logical :: changed
     end function iw_colormap_widget
     module function iw_maprange_widgets(maprange,maprange_auto,known,idsuffix,tooltip,ttshown,scale,gap,decimal) result(changed)
       real*8, intent(inout) :: maprange(2)
       logical, intent(inout) :: maprange_auto
       logical, intent(in) :: known
       character(len=*), intent(in) :: idsuffix, tooltip
       logical, intent(inout) :: ttshown
       real*8, intent(in), optional :: scale
       logical, intent(in), optional :: gap
       integer, intent(in), optional :: decimal
       logical :: changed
     end function iw_maprange_widgets
     module subroutine iw_cost_text(secs,ttshown,tooltip)
       real*8, intent(in) :: secs
       logical, intent(inout) :: ttshown
       character(len=*), intent(in), optional :: tooltip
     end subroutine iw_cost_text
     module function iw_opacity_widget(alpha,idsuffix,what,ttshown) result(changed)
       real*8, intent(inout) :: alpha
       character(len=*), intent(in) :: idsuffix, what
       logical, intent(inout) :: ttshown
       logical :: changed
     end function iw_opacity_widget
     module function iw_calcheight(npadline,nline,endpad)
       integer, intent(in) :: npadline
       integer, intent(in) :: nline
       logical, intent(in), optional :: endpad
       real(c_float) :: iw_calcheight
     end function iw_calcheight
     module function iw_textwidth(str) result(wid)
       character(len=*), intent(in) :: str
       real(c_float) :: wid
     end function iw_textwidth
     module function iw_calcwidth(ntext,nbutton,ncheck,from_end)
       integer, intent(in) :: ntext
       integer, intent(in) :: nbutton
       integer, intent(in), optional :: ncheck
       logical, intent(in), optional :: from_end
       real(c_float) :: iw_calcwidth
     end function iw_calcwidth
     module subroutine iw_combo_simple(str,stropt,ival,sameline,sameline_nospace,changed,&
        noarrow,startsatone,tooltips,ttshown,tooltips_nowrap,tooltips_hltitle,disabled)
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
     end subroutine iw_combo_simple
     module function iw_radiobutton(str,bool,boolval,int,intval,sameline)
       character(len=*,kind=c_char), intent(in) :: str
       logical, intent(inout), optional :: bool
       logical, intent(in), optional :: boolval
       integer(c_int), intent(inout), optional :: int
       integer(c_int), intent(in), optional :: intval
       logical, intent(in), optional :: sameline
       logical :: iw_radiobutton
     end function iw_radiobutton
     module function iw_intstepper(str,ival,label,minval,maxval,ndigit,sameline,notlive,flags,tooltip,&
        norepeat)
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
     end function iw_intstepper
     module function iw_checkbox(str,bool,sameline,highlight,labelleft,gap)
       character(len=*,kind=c_char), intent(in) :: str
       logical, intent(inout) :: bool
       logical, intent(in), optional :: sameline
       logical, intent(in), optional :: highlight
       logical, intent(in), optional :: labelleft
       logical, intent(in), optional :: gap
       logical :: iw_checkbox
     end function iw_checkbox
     module subroutine iw_text(str,highlight,danger,disabled,sameline,sameline_nospace,&
        noadvance,centered,alignframe,rgb,rgba,wrap,nocapture,gap)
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
     end subroutine iw_text
     module subroutine iw_separatortext(str,sec,hasmore)
       character(len=*,kind=c_char), intent(in) :: str
       type(iw_section), intent(inout), optional :: sec
       logical, intent(in), optional :: hasmore
     end subroutine iw_separatortext
     module function iw_separatortext_height(plain)
       logical, intent(in), optional :: plain
       real(c_float) :: iw_separatortext_height
     end function iw_separatortext_height
     module function iw_menuitem(label,keybind,selected,enabled,shortcut_text,danger)
       character(len=*,kind=c_char), intent(in) :: label
       integer, intent(in), optional :: keybind
       logical, intent(in), optional :: selected
       logical, intent(in), optional :: enabled
       character(len=*,kind=c_char), intent(in), optional :: shortcut_text
       logical, intent(in), optional :: danger
       logical :: iw_menuitem
     end function iw_menuitem
     module function iw_button(str,danger,sameline,disabled,siz,&
        popupcontext,popupflags,nocapture,caption,selected)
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
     end function iw_button
     module function iw_atom_button(str,rgb,havergb,sameline,disabled,inert) result(pressed)
       character(len=*,kind=c_char), intent(in) :: str
       real(c_float), intent(in) :: rgb(3)
       logical, intent(in) :: havergb
       logical, intent(in), optional :: sameline
       logical, intent(in), optional :: disabled
       logical, intent(in), optional :: inert
       logical :: pressed
     end function iw_atom_button
     module function iw_icon_button(strid,tex,rgba,fallback) result(pressed)
       character(len=*,kind=c_char), intent(in) :: strid
       integer(c_int), intent(in) :: tex
       real(c_float), intent(in) :: rgba(4)
       character(len=*,kind=c_char), intent(in) :: fallback
       logical :: pressed
     end function iw_icon_button
     module function iw_icon_togglebutton(strid,tex,fallback,state,disabled,sameline,&
        popupcontext,popupflags,danger,caption,framed) result(changed)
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
     end function iw_icon_togglebutton
     module subroutine iw_push_iconrow_frame(framed)
       logical, intent(in), optional :: framed
     end subroutine iw_push_iconrow_frame
     module subroutine iw_pop_iconrow_frame()
     end subroutine iw_pop_iconrow_frame
     module subroutine iw_caption_below(str,xmin)
       character(len=*), intent(in) :: str
       real(c_float), intent(in), optional :: xmin
     end subroutine iw_caption_below
     module function iw_caption_width(str) result(wid)
       character(len=*), intent(in) :: str
       real(c_float) :: wid
     end function iw_caption_width
     module function iw_flyout_button(strid,disabled) result(pressed)
       character(len=*,kind=c_char), intent(in) :: strid
       logical, intent(in), optional :: disabled
       logical :: pressed
     end function iw_flyout_button
     module function iw_iconbutton_height(framed) result(h)
       logical, intent(in), optional :: framed
       real(c_float) :: h
     end function iw_iconbutton_height
     module subroutine iw_cell_right(str)
       character(len=*), intent(in) :: str
     end subroutine iw_cell_right
     module function iw_close_button(strid) result(pressed)
       character(len=*,kind=c_char), intent(in) :: strid
       logical :: pressed
     end function iw_close_button
     module subroutine iw_tooltip(str,ttshown,rgba,nowrap,whendisabled,hltitle,why)
       character(len=*,kind=c_char), intent(in) :: str
       logical, intent(inout), optional :: ttshown
       real(c_float), intent(in), optional :: rgba(4)
       logical, intent(in), optional :: nowrap
       logical, intent(in), optional :: whendisabled
       logical, intent(in), optional :: hltitle
       character(len=*), intent(in), optional :: why
     end subroutine iw_tooltip
     module function iw_tooltip_wrapwidth() result(w)
       real(c_float) :: w
     end function iw_tooltip_wrapwidth
     module function iw_tooltip_wraptext(str) result(out)
       character(len=*), intent(in) :: str
       character(len=:), allocatable :: out
     end function iw_tooltip_wraptext
     module subroutine iw_helpermark(str,sameline)
       character(len=*,kind=c_char), intent(in) :: str
       logical, intent(in), optional :: sameline
     end subroutine iw_helpermark
     module function iw_expression_helper(strid,isys,ctx,texta,textf,ttshown,ifield) result(inserted)
       character(len=*,kind=c_char), intent(in) :: strid
       integer, intent(in) :: isys
       integer, intent(in) :: ctx
       character(len=:), allocatable, intent(inout), optional :: texta
       character(len=*), intent(inout), optional :: textf
       logical, intent(inout), optional :: ttshown
       integer, intent(in), optional :: ifield
       logical :: inserted
     end function iw_expression_helper
     module subroutine iw_citation(id,tag,ttshown,indent)
       integer, intent(in) :: id
       character(len=*), intent(in) :: tag
       logical, intent(inout) :: ttshown
       logical, intent(in), optional :: indent
     end subroutine iw_citation
     module function chemfun_avail(a,f,av,why) result(en)
       use fieldmod, only: field
       use arithmetic, only: arith_name
       use types, only: field_evaluation_avail
       type(arith_name), intent(in) :: a
       type(field), intent(in) :: f
       type(field_evaluation_avail), intent(in) :: av
       character(len=:), allocatable, intent(out) :: why
       logical :: en
     end function chemfun_avail
     module function iw_highlight_selectable(str,clicked,selected,nonav)
       character(len=*,kind=c_char), intent(in) :: str
       logical, intent(out), optional :: clicked
       logical, intent(in), optional :: selected
       logical, intent(in), optional :: nonav
       logical :: iw_highlight_selectable
     end function iw_highlight_selectable
     module subroutine iw_plot_curves(strid,curves,xlabel,ylabel,width,height,refit,legendloc,lims,forprint,&
        legendout,hovered,mouse,xfit,marks,yfit)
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
     end subroutine iw_plot_curves
     module function igIsItemHovered_delayed(flags,thr,already_shown)
       integer(c_int), value :: flags
       real(c_float), intent(in) :: thr
       logical, intent(in) :: already_shown
       logical(c_bool) :: igIsItemHovered_delayed
     end function igIsItemHovered_delayed
     module function get_time_string()
       character(len=:), allocatable :: get_time_string
     end function get_time_string
     module function duration_string(t) result(str)
       real*8, intent(in) :: t
       character(len=:), allocatable :: str
     end function duration_string
     module subroutine buffer_to_string_array(buf,lu,prefix,suffix)
       character*(*), intent(in) :: buf
       integer, intent(in) :: lu
       character*(*), intent(in), optional :: prefix
       character*(*), intent(in), optional :: suffix
     end subroutine buffer_to_string_array
     module subroutine get_nice_next_window_pos(pos)
       use interfaces_cimgui, only: ImVec2
       type(ImVec2), intent(out) :: pos
     end subroutine get_nice_next_window_pos
     module function get_current_working_dir()
       character(len=:), allocatable :: get_current_working_dir
     end function get_current_working_dir
     module function file_name_base(file) result(base)
       character(len=*), intent(in) :: file
       character(len=:), allocatable :: base
     end function file_name_base
     module subroutine pop_file(list,file)
       character(len=:), allocatable, intent(inout) :: list
       character(len=:), allocatable, intent(out) :: file
     end subroutine pop_file
     module function file_name_root(file) result(root)
       character(len=*), intent(in) :: file
       character(len=:), allocatable :: root
     end function file_name_root
     module function file_name_dir(file) result(dir)
       character(len=*), intent(in) :: file
       character(len=:), allocatable :: dir
     end function file_name_dir
     module function file_name_abs(file) result(abs)
       character(len=*), intent(in) :: file
       character(len=:), allocatable :: abs
     end function file_name_abs
     module function string_nozeros(x,decimal) result(str)
       real*8, intent(in) :: x
       integer, intent(in) :: decimal
       character(len=:), allocatable :: str
     end function string_nozeros
     module function frac_string(x) result(str)
       real*8, intent(in) :: x
       character(len=:), allocatable :: str
     end function frac_string
     module function frac_point_string(x) result(str)
       real*8, intent(in) :: x(3)
       character(len=:), allocatable :: str
     end function frac_point_string
     !xx! math submodule !xx!
     module subroutine infiniteperspective(m,fovy,aspect,znear)
       use iso_c_binding, only: c_float
       real(c_float), intent(out) :: m(4,4)
       real(c_float), intent(in) :: fovy, aspect, znear
     end subroutine infiniteperspective
     module subroutine ortho(m,left,right,bottom,top,znear,zfar)
       use iso_c_binding, only: c_float
       real(c_float), intent(out) :: m(4,4)
       real(c_float), intent(in) :: left, right, bottom, top, znear, zfar
     end subroutine ortho
     module subroutine lookat(m,eye,center,up)
       use iso_c_binding, only: c_float
       real(c_float), intent(out) :: m(4,4)
       real(c_float), intent(in) :: eye(3)
       real(c_float), intent(in) :: center(3)
       real(c_float), intent(in) :: up(3)
     end subroutine lookat
     module subroutine project(pos,mview,proj,viewport_a)
       use iso_c_binding, only: c_float, c_int
       real(c_float), intent(inout) :: pos(3)
       real(c_float), intent(in) :: mview(4,4)
       real(c_float), intent(in) :: proj(4,4)
       integer(c_int), intent(in) :: viewport_a
     end subroutine project
     module subroutine unproject(pos,mview,proj,viewport_a)
       use iso_c_binding, only: c_float, c_int
       real(c_float), intent(inout) :: pos(3)
       real(c_float), intent(in) :: mview(4,4)
       real(c_float), intent(in) :: proj(4,4)
       integer(c_int), intent(in) :: viewport_a
     end subroutine unproject
     module subroutine translate(mat,v)
       real(c_float), intent(inout) :: mat(4,4)
       real(c_float), intent(in) :: v(3)
     end subroutine translate
     module subroutine rotate(mat,angle,axis)
       real(c_float), intent(inout) :: mat(4,4)
       real(c_float), intent(in) :: angle
       real(c_float), intent(in) :: axis(3)
     end subroutine rotate
     module subroutine mult(m,mat,v,notrans)
       real(c_float), intent(out) :: m(3)
       real(c_float), intent(in) :: mat(4,4)
       real(c_float), intent(in) :: v(3)
       logical, intent(in), optional :: notrans
     end subroutine mult
     module subroutine invmult(v,mat,notrans)
       real(c_float), intent(inout) :: v(3)
       real(c_float), intent(in) :: mat(4,4)
       logical, intent(in), optional :: notrans
     end subroutine invmult
  end interface

end module utils

