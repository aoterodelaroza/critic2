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

! Routines for the crystal voids window.
submodule (windows) voids
  use interfaces_cimgui
  use param, only: bohrtoa
  use utils, only: iw_cost_warn
  implicit none

  ! the atomic radii used in the packing tab
  integer, parameter :: vdrad_vdw = 0 ! van der Waals radii
  integer, parameter :: vdrad_cov = 1 ! covalent radii
  integer, parameter :: vdrad_nnm = 2 ! half the distance to the nearest neighbor

  ! bohr^3 to Å^3, for the volumes reported by every tab
  real*8, parameter :: fac3 = bohrtoa**3

  ! A run expected to last longer than this is flagged in red, and so is a
  ! grid of more than bigwarngridpts points when the cost of a point could
  ! not be measured.
  real*8, parameter :: bigwarn_secs = iw_cost_warn

  ! the whole-cell region takes no coordinates, but the calls that stage a
  ! region want an argument for them
  real*8, parameter :: xnull(3,0:3) = 0d0

  ! range of the grid spacing control (Å)
  real*8, parameter :: voids_spacing_max = 1d0
  integer, parameter :: bigwarngridpts = 500000

  ! Width of a vertical border line in a table
  real(c_float), parameter :: tblborder = 1._c_float

  ! Longest center-vertex distance the polyhedra tab accepts (Å).
  ! triangulation) reasonable.
  real*8, parameter :: voids_pol_rmax_max = 10d0

  ! range of the factor scaling the atomic radii in the packing tab
  real*8, parameter :: voids_pck_scale_min = 0.1d0
  real*8, parameter :: voids_pck_scale_max = 3d0

contains

  !> Draw the crystal voids window: measure the empty space in the system
  !> shown by the anchor view with three different definitions of a void,
  !> one per tab.
  module subroutine draw_voids(w)
    use systems, only: sysc, sys, sys_init, ok_system
    use scenes, only: rep_ref
    use utils, only: iw_text, iw_button, iw_tooltip, iw_close_event, iw_begintabitem,&
       iw_setpos_bottomright
    use tools_io, only: string
    class(window), intent(inout), target :: w

    logical :: doquit, goodsys, iscrystal, syschanged
    integer :: isys, iview
    integer(c_int) :: flags
    character(kind=c_char,len=:), allocatable, target :: str1

    logical, save :: ttshown = .false. ! tooltip flag

    ! this window operates on the system shown by its anchor view
    doquit = .not.w%anchor(iview,isys,syschanged)
    goodsys = .not.doquit
    if (goodsys) goodsys = ok_system(isys,sys_init)
    iscrystal = goodsys
    if (iscrystal) iscrystal = .not.sys(isys)%c%ismolecule

    ! initialize the form on the first pass
    if (w%firstpass) then
       w%vd = voids_state()
       w%errmsg = ""
    end if

    ! The results describe one geometry of one system: drop them when either
    ! changes underneath them.
    if (goodsys) then
       if (.not.w%vd%sys%is(isys)) then
          ! a different system: everything measured for the old one goes
          if (allocated(w%vd%pol_isc)) deallocate(w%vd%pol_isc)
          if (allocated(w%vd%pol_isv)) deallocate(w%vd%pol_isv)
          w%vd%iso_spacing = voids_spacing_def
          w%vd%iso_spacing_auto = .true.
          w%vd%iso_secs = -1d0
          w%vd%iso_secs_ncel = -1
          ! (the object of the other system stays in its scene, on its own)
          call w%end_voids()
          w%vd%isoref = rep_ref()
          w%vd%iso_new = .false.
          call w%vd%sys%set(isys)
          call drop_results()
       elseif (w%vd%timelast /= sysc(isys)%timelastchange_geometry .or. atoms_moving(isys)) then
          ! the same system changed, or its atoms are being moved in a
          ! view (the geometry changes when the drag ends): recalculate.
          ! The object of the isosurface draws nothing until then, like
          ! the rest of the results, instead of sampling the grid again
          ! by itself (without the progress window or a way to cancel)
          call drop_results()
          call iso_object_release(w,.true.)
       end if
    end if

    ! the system the voids are measured in
    if (goodsys) then
       call iw_text("System",highlight=.true.)
       call iw_text(string(isys) // ": " // trim(sysc(isys)%seed%name),sameline=.true.)
    end if

    ! all three definitions need a periodic cell to measure the empty space in
    if (goodsys .and. .not.iscrystal) &
       call iw_text("The void analysis can only be done in crystals",danger=.true.,wrap=.true.)

    ! the three ways of measuring the empty space, one per tab
    if (iscrystal) then
       str1 = "##drawvoids_tabbar" // c_null_char
       flags = ImGuiTabBarFlags_None
       if (igBeginTabBar(c_loc(str1),flags)) then
          if (iw_begintabitem("Isosurface##drawvoids_isotab")) then
             call draw_isosurface_tab(w,isys,iview,ttshown)
             call igEndTabItem()
          end if
          call iw_tooltip("Define the crystal voids as the regions where the promolecular&
             & density is low",ttshown)

          if (iw_begintabitem("Polyhedra##drawvoids_poltab")) then
             call draw_polyhedra_tab(w,isys,iview,ttshown)
             call igEndTabItem()
          end if
          call iw_tooltip("Define the crystal voids as the left-over space from drawing&
             & the coordination polyhedra",ttshown)

          if (iw_begintabitem("Packing##drawvoids_pcktab")) then
             call draw_packing_tab(w,isys,iview,ttshown)
             call igEndTabItem()
          end if
          call iw_tooltip("The empty space is whatever falls outside the atomic spheres",ttshown)
          call igEndTabBar()
       end if
    end if

    ! the error message from the last calculation, whichever tab ran it
    if (len_trim(w%errmsg) > 0) call iw_text(w%errmsg,danger=.true.,wrap=.true.)

    ! close button
    call iw_setpos_bottomright(5,1)
    if (iw_button("Close")) doquit = .true.

    ! exit if focused and received the close keybinding
    if (iw_close_event(w%focused(),okcloses=.false.)) doquit = .true.

    ! quit = close the window
    if (doquit) call w%end()

  contains
    ! Forget what every tab calculated, and the message that came with it.
    subroutine drop_results()

      w%vd%iso_done = .false.
      w%vd%pol_done = .false.
      w%vd%pck_done = .false.
      ! the hovered row indexes the results that are going away
      w%vd%pol_n = 0
      w%vd%pol_hover = 0
      ! the sampled grid and its labels describe the geometry they were
      ! taken on
      if (allocated(w%vd%iso_f)) deallocate(w%vd%iso_f)
      if (allocated(w%vd%iso_lbl)) deallocate(w%vd%iso_lbl)
      ! the packing benchmark measures a fraction of the cell, so unlike
      ! the field-evaluation rate of the isosurface tab it describes the
      ! geometry it was taken on
      w%vd%pck_secs = -1d0
      w%vd%pck_pin = -1d0
      w%vd%pck_secs_ncel = -1
      if (allocated(w%vd%pck_rnn2)) deallocate(w%vd%pck_rnn2)
      w%vd%timelast = sysc(isys)%timelastchange_geometry
      w%vd%pol_errmsg = ""
      w%errmsg = ""

    end subroutine drop_results

  end subroutine draw_voids

  !xx! private procedures

  !> Draw the isosurface tab: the voids are the connected regions where the
  !> promolecular density is lower than the isovalue.
  subroutine draw_isosurface_tab(w,isys,iview,ttshown)
    use systems, only: sys, sysc
    use rhoplot, only: rhoplot_nti_request
    use representations, only: iso_region_cell, reptype_isosurface, repflavor_isosurface
    use scenes, only: rep_ref
    use gui_main, only: g
    use utils, only: iw_window_width, iw_table_headers_row, iw_text, iw_button, iw_tooltip, iw_dragfloat_real8, iw_calcheight,&
       iw_table_column, iw_checkbox, iw_highlight_selectable, iw_cost_text, iw_cell_right,&
       iw_separatortext
    use tools_io, only: string, ioj_right
    type(window), intent(inout), target :: w
    integer, intent(in) :: isys
    integer, intent(in) :: iview
    logical, intent(inout) :: ttshown

    logical :: expensive, hasview, isovalchanged, showcb
    integer :: ihoverlast, iwrite
    integer, parameter :: itable_voids = 1 ! the table, for table_write_*
    integer :: i, n(3), irep
    integer*8 :: npts
    real*8 :: tcost, rdum
    integer(c_int) :: flags
    character(kind=c_char,len=:), allocatable, target :: str1, s
    character(len=:), allocatable :: sid, svol, spct, sxyz, srho
    real(c_float) :: wcol(5)
    type(ImVec2) :: sz0, szavail
    type(c_ptr), target :: clipper
    type(ImGuiListClipper), pointer :: clipper_f

    integer, parameter :: ic_iso_id = 0
    integer, parameter :: ic_iso_vol = 1
    integer, parameter :: ic_iso_pct = 2
    integer, parameter :: ic_iso_x = 3
    integer, parameter :: ic_iso_rho = 4

    call tab_explanation("Calculate the size of the voids in the crystal from &
       &the isosurfaces of the promolecular density, sampled on a grid.")

    ! The cost of a grid point, and the spacing that cost affords. Both are
    ! settled before the form is drawn, so the spacing shown is the one the
    ! grid below is built from
    if (w%vd%iso_secs <= 0d0 .or. &
       abs(sys(isys)%c%ncel - w%vd%iso_secs_ncel) > max(1,w%vd%iso_secs_ncel/4)) then
       rdum = field_cost_auto(isys,0,rhoplot_nti_request(0))
       ! a failed measurement is not recorded, so it is retried; the
       ! field returns before its benchmark loop when it cannot measure
       if (rdum > 0d0) then
          w%vd%iso_secs = rdum
          w%vd%iso_secs_ncel = sys(isys)%c%ncel
       end if
    end if
    if (w%vd%iso_spacing_auto .and. w%vd%iso_secs > 0d0) call autoset_spacing()

    ! the hovered row is picked up again every frame the table is drawn
    ihoverlast = w%vd%iso_hover
    w%vd%iso_hover = 0
    hasview = view_real(iview)

    ! the isosurface in the view: an object of the view that follows
    ! the form while this window is open (whichever section is open)
    call iso_object()

    ! The settings: the isovalue that separates a void from the rest of the
    ! cell, and the grid the density is sampled on. Changing either of them
    ! makes the results on screen stale, so they go away until the user asks
    ! for the calculation again
    isovalchanged = .false.
    ! the grid the spacing gives (again after the spacing drag below)
    call grid_cost()
    call iw_separatortext("Isosurface",w%vd%iso_secform)
    if (w%vd%iso_secform%open) then
       call iw_text("Isovalue (a.u.)",alignframe=.true.)
       ! acted on below, once the grid the form asks for is known
       isovalchanged = iw_dragfloat_real8("##voidsisoval",x1=w%vd%iso_isoval,&
          speed=0.01d0 * max(abs(w%vd%iso_isoval),1d-6),min=1d-6,max=1d0,sig=4,&
          flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
       call iw_tooltip("A point belongs to a void if the promolecular density (the sum of&
          & the in-vacuo atomic densities) at that point is lower than this value",ttshown)

       ! the grid, chosen by its spacing
       call iw_text("Grid spacing (Å)",alignframe=.true.)
       if (iw_dragfloat_real8("##voidsspacing",x1=w%vd%iso_spacing,speed=0.005d0,&
          min=0.02d0,max=voids_spacing_max,decimal=3,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)) then
          w%vd%iso_done = .false.
          w%vd%iso_spacing_auto = .false. ! the user's now; stop choosing it for them
          call grid_cost()
       end if
       call iw_tooltip("Approximate distance between two consecutive points of the grid on&
          & which the promolecular density is calculated. A finer grid resolves the shape of&
          & the voids better but takes longer",ttshown)

       ! the grid that spacing gives, red when it is going to cost a
       ! lot, and the time it is estimated to take
       call iw_text("Grid",alignframe=.true.)
       call iw_text(string(n(1)) // " × " // string(n(2)) // " × " // string(n(3)) //&
          " = " // string(npts) // " points",sameline=.true.,danger=expensive)
       if (tcost > 0d0) then
          call iw_cost_text(tcost,ttshown)
       elseif (expensive) then
          call iw_text("(takes a while to calculate)",sameline=.true.,danger=.true.)
       end if

       ! run the calculation
       if (iw_button("Calculate##voidsisocalc",danger=.true.)) then
          if (w%request_block()) then
             w%vd%pending = voidsjob_iso
             w%vd%pending_n = n
          end if
       end if
       call iw_tooltip("Calculate the promolecular density on the grid and group the points&
          & below the isovalue into voids",ttshown)

       ! show the isosurface that bounds the voids in the view: an
       ! object of the view, made when the calculation ends (the box
       ! says whether it is shown; the user's choice is also the one
       ! for the next calculation that has no object)
       if (allocated(w%vd%iso_f)) then
          if (iw_checkbox("Show isosurface##voidsisoshow",showcb,labelleft=.true.)) then
             w%vd%iso_show = showcb
             call show_object(showcb)
          end if
          call iw_tooltip("Draw the isosurface that determines the voids in the view: an object of&
             & the view, which follows this form while this window is open and stays, editable&
             & from the Objects menu of the view, when it is closed",ttshown)

          ! The grid is the expensive half and only Calculate samples it, so a
          ! grid the form has moved away from is stale until Calculate is
          ! pressed again; worded as the isosurface editor words it. The
          ! isovalue is not in this: it costs nothing to change and is applied
          ! as it moves
          if (showcb .and. .not.have_grid(w,n)) &
             call iw_text("settings changed",danger=.true.,sameline=.true.)
       end if
    end if

    ! The isovalue does not change the grid
    if (isovalchanged) then
       if (have_grid(w,n)) then
          call find_voids(w,isys)
       else
          w%vd%iso_done = .false.
       end if
    end if

    ! the results of the last run
    if (w%vd%iso_done) call iw_separatortext("Results",w%vd%iso_secres)
    if (w%vd%iso_done .and. w%vd%iso_secres%open) then
       call iw_text("Total void volume")
       call iw_text(string(w%vd%iso_vtot*fac3,'f',decimal=4) // " Å³ (" //&
          string(w%vd%iso_vtot/sys(isys)%c%omega*100d0,'f',decimal=2) // "% of the cell)",&
          sameline=.true.)
       call iw_text("Cell volume")
       call iw_text(string(sys(isys)%c%omega*fac3,'f',decimal=4) // " Å³",sameline=.true.)
       call iw_text("Number of voids")
       call iw_text(string(w%vd%iso_nvoid),sameline=.true.)

       ! one row per void, largest first
       flags = ImGuiTableFlags_None
       flags = ior(flags,ImGuiTableFlags_NoSavedSettings)
       flags = ior(flags,ImGuiTableFlags_RowBg)
       flags = ior(flags,ImGuiTableFlags_Borders)
       flags = ior(flags,ImGuiTableFlags_SizingFixedFit)
       flags = ior(flags,ImGuiTableFlags_ScrollY)
       if (w%vd%iso_nvoid > 0) then
          sid = string(w%vd%iso_nvoid)
          svol = string(w%vd%iso_vol(1)*fac3,'f',decimal=5)
          spct = string(w%vd%iso_vol(1)/sys(isys)%c%omega*100d0,'f',decimal=3)
          sxyz = string(w%vd%iso_x(1,1),'f',length=8,decimal=5,justify=ioj_right) //&
             string(w%vd%iso_x(2,1),'f',length=8,decimal=5,justify=ioj_right) //&
             string(w%vd%iso_x(3,1),'f',length=8,decimal=5,justify=ioj_right)
          srho = string(w%vd%iso_rho(1),'e',decimal=4)
       else
          sid = ""
          svol = ""
          spct = ""
          sxyz = ""
          srho = ""
       end if
       wcol(1) = colwidth("Id",sid)
       wcol(2) = colwidth("Volume (Å³)",svol)
       wcol(3) = colwidth("% cell",spct)
       wcol(4) = colwidth("Minimum position (frac.)",sxyz)
       wcol(5) = colwidth("ρ (a.u.)",srho)

       ! the table ends where its columns do, instead of trailing an empty
       ! strip out to the edge of the window
       str1 = "##tablevoidsiso" // c_null_char
       call igGetContentRegionAvail(szavail)
       sz0%x = tblwidth(wcol(1:5))
       ! room for the scroll bar only when there will be one to make room for
       if (w%vd%iso_nvoid > 10) sz0%x = sz0%x + g%Style%ScrollbarSize
       ! The window opens at a modest width, before it can know what the
       ! table will need; now that the table has said, ask for the width
       ! that shows it whole rather than clipping the last column. This is
       ! a one-shot request, so it fires until the window is wide enough
       ! and then stops, and the user can resize afterwards
       if (sz0%x > szavail%x) &
          call ask_width(w,iw_window_width() + (sz0%x - szavail%x))
       sz0%x = min(sz0%x,szavail%x)
       sz0%y = iw_calcheight(min(w%vd%iso_nvoid,10)+1,0,.false.)
       if (igBeginTable(c_loc(str1),5,flags,sz0,0._c_float)) then
          call iw_table_column("Id",id=ic_iso_id,flags=ImGuiTableColumnFlags_WidthFixed,&
             width=wcol(1))
          call iw_table_column("Volume (Å³)",id=ic_iso_vol,flags=ImGuiTableColumnFlags_WidthFixed,&
             width=wcol(2))
          call iw_table_column("% cell",id=ic_iso_pct,flags=ImGuiTableColumnFlags_WidthFixed,&
             width=wcol(3))
          call iw_table_column("Minimum position (frac.)",id=ic_iso_x,&
             flags=ImGuiTableColumnFlags_WidthFixed,width=wcol(4))
          call iw_table_column("ρ (a.u.)",id=ic_iso_rho,flags=ImGuiTableColumnFlags_WidthFixed,&
             width=wcol(5))
          call iw_table_headers_row(freezetop=.true.,writemenu=iwrite,ttshown=ttshown)

          clipper = ImGuiListClipper_ImGuiListClipper()
          call ImGuiListClipper_Begin(clipper,w%vd%iso_nvoid,igGetTextLineHeightWithSpacing())
          call w%table_write_begin(itable_voids,iwrite,clipper)
          do while (ImGuiListClipper_Step(clipper))
             call c_f_pointer(clipper,clipper_f)
             do i = clipper_f%DisplayStart+1, clipper_f%DisplayEnd
                call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
                if (igTableSetColumnIndex(ic_iso_id)) then
                   ! selectable spans the row
                   call iw_text(string(i))
                   if (iw_highlight_selectable("##voidsrow" // string(i))) &
                      w%vd%iso_hover = i
                end if
                if (igTableSetColumnIndex(ic_iso_vol)) &
                   call iw_cell_right(string(w%vd%iso_vol(i)*fac3,'f',decimal=5))
                if (igTableSetColumnIndex(ic_iso_pct)) &
                   call iw_cell_right(string(w%vd%iso_vol(i)/sys(isys)%c%omega*100d0,'f',decimal=3))
                if (igTableSetColumnIndex(ic_iso_x)) then
                   ! the three coordinates are all in [0,1], so a common
                   ! width lines them up without padding the column out
                   s = string(w%vd%iso_x(1,i),'f',length=8,decimal=5,justify=ioj_right) //&
                      string(w%vd%iso_x(2,i),'f',length=8,decimal=5,justify=ioj_right) //&
                      string(w%vd%iso_x(3,i),'f',length=8,decimal=5,justify=ioj_right)
                   call iw_cell_right(s)
                end if
                if (igTableSetColumnIndex(ic_iso_rho)) &
                   call iw_cell_right(string(w%vd%iso_rho(i),'e',decimal=4))
             end do
          end do
          call ImGuiListClipper_End(clipper)
          call ImGuiListClipper_destroy(clipper)
          call w%table_write_end(itable_voids,table_title("Voids",isys))
          call igEndTable()
       end if
    end if

  contains
    ! The grid the current spacing gives, its point count, what it is going
    ! to cost, and whether that is enough to warn about. With no measurement
    ! to go on, the point count stands in for the cost
    subroutine grid_cost()

      call grid_from_spacing(sys(isys)%c%aa,w%vd%iso_spacing,n)
      ! the point count is counted in integer*8: three grid dimensions the
      ! spacing slider can reach overflow a default integer
      npts = int(n(1),8) * int(n(2),8) * int(n(3),8)
      tcost = -1d0
      if (w%vd%iso_secs > 0d0) tcost = real(npts,8) * w%vd%iso_secs
      if (tcost > 0d0) then
         expensive = (tcost > bigwarn_secs)
      else
         expensive = (npts > int(bigwarngridpts,8))
      end if

    end subroutine grid_cost

    ! The object of the anchor view that draws the isosurface that
    ! bounds the voids (irep, zero if it has none), and whether it is
    ! shown (showcb). After a calculation, the object is made (or
    ! shown), if the user wants the isosurface shown. While this
    ! window has the density on its grid, the object follows it: the
    ! promolecular density on that grid, the isovalue of the form, the
    ! voids of the points, and the void under the mouse. An object
    ! that was given another field in its editor is left alone: it is
    ! not of this window any more.
    subroutine iso_object()

      irep = 0
      showcb = w%vd%iso_show
      if (.not.hasview) return
      associate(sc => win(iview)%sc)
        irep = w%vd%isoref%get(sc)
        if (irep > 0) then
           if (sc%rep(irep)%iso%fref%id /= 0 .or. .not.sc%rep(irep)%iso%isvalue()) then
              call sc%rep(irep)%iso%clear_groups()
              sc%forcebuildlists = .true.
              w%vd%isoref = rep_ref()
              irep = 0
           end if
        end if
        if (w%vd%iso_new) then
           w%vd%iso_new = .false.
           if (w%vd%iso_show .and. allocated(w%vd%iso_f)) call show_object(.true.)
        end if
        if (irep == 0) then
           ! there is an isosurface and no object: it is not shown
           if (allocated(w%vd%iso_f)) showcb = .false.
           return
        end if
        showcb = sc%rep(irep)%shown
      end associate
      call sync_object()

    end subroutine iso_object

    ! Give the object of the isosurface (irep, in the anchor view) what
    ! the window has: the isovalue of the form, the grid of the last
    ! calculation with its samples, the voids of the points and the
    ! void under the mouse.
    subroutine sync_object()
      logical :: changed, handover
      integer, allocatable :: lblcopy(:,:,:)

      if (.not.allocated(w%vd%iso_f)) return
      associate(sc => win(iview)%sc)
        associate(r => sc%rep(irep))
          changed = .false.
          if (r%iso%niso < 1) call r%iso%add_iso(isoval=w%vd%iso_isoval)
          if (r%iso%slot(1)%isoval /= w%vd%iso_isoval) then
             r%iso%slot(1)%isoval = w%vd%iso_isoval
             changed = .true.
          end if
          ! hand over the samples instead of letting the object calculate
          ! them again: after a calculation, and whenever the object does
          ! not have them for this grid and this geometry (a new object,
          ! one brought back by the history of the view)
          handover = w%vd%iso_f_dirty
          handover = handover .or. .not.r%iso%grid_isapplied(shape(w%vd%iso_f),iso_region_cell,xnull)
          handover = handover .or. .not.allocated(r%iso%ff)
          handover = handover .or. (sysc(isys)%timelastchange_geometry > r%iso%time_built)
          if (handover) then
             call r%iso%apply_grid(shape(w%vd%iso_f),iso_region_cell,xnull)
             call r%iso%set_samples(isys,w%vd%iso_f,.false.)
             w%vd%iso_f_dirty = .false.
             w%vd%iso_lbl_dirty = .true.
             changed = .true.
          end if
          ! which void each grid point belongs to, so that the surface can pick one out.
          if (allocated(w%vd%iso_lbl)) then
             if (w%vd%iso_lbl_dirty .or. .not.allocated(r%iso%lbl)) then
                lblcopy = w%vd%iso_lbl
                call r%iso%set_groups(lblcopy)
                w%vd%iso_lbl_dirty = .false.
                changed = .true.
             end if
          end if
          ! the void under the cursor, as of the last frame the table was drawn
          if (r%iso%ihighlight /= ihoverlast) then
             r%iso%ihighlight = ihoverlast
             changed = .true.
          end if
          if (changed) sc%forcebuildlists = .true.
        end associate
      end associate

    end subroutine sync_object

    ! Show or hide the object of the isosurface in the anchor view, as
    ! a step of the history of the view. To show it, the object is
    ! made if the view has none and there is an isosurface: one of the
    ! value of field 0, the promolecular density, which is what the
    ! voids are defined on (iso_object gives it the rest).
    subroutine show_object(show)
      logical, intent(in) :: show

      if (.not.hasview) return
      associate(sc => win(iview)%sc)
        if (irep == 0) then
           if (.not.(show .and. allocated(w%vd%iso_f))) return
           call sc%add_representation(reptype_isosurface,repflavor_isosurface,id=irep)
           if (irep <= 0) then
              irep = 0
              w%errmsg = "Could not create the isosurface object"
              return
           end if
           call sc%rep(irep)%iso%set_field(isys,0,value=.true.)
           sc%rep(irep)%name = "Crystal voids"
           sc%rep(irep)%shown = .true.
           call w%vd%isoref%set(sc,irep)
           ! (complete before the step is noted, so that the history
           ! keeps an object that draws)
           call sync_object()
           call sc%undo_note("Add " // trim(sc%rep(irep)%name))
        else
           call sc%set_shown(irep,show)
        end if
      end associate

    end subroutine show_object

    ! Choose the grid spacing this system can afford
    subroutine autoset_spacing()
      integer :: it, na(3)
      real*8 :: sp
      integer*8 :: np

      real*8, parameter :: coarsen_min = 1.05d0 ! smallest step, so the loop always advances
      integer, parameter :: maxit = 30

      sp = voids_spacing_def
      do it = 1, maxit
         call grid_from_spacing(sys(isys)%c%aa,sp,na)
         np = int(na(1),8) * int(na(2),8) * int(na(3),8)
         if (real(np,8) * w%vd%iso_secs <= bigwarn_secs) exit
         if (sp >= voids_spacing_max) exit
         ! the point count goes as the inverse cube of the spacing, so this
         ! lands on the budget in one step; the loop is for the rounding and
         ! the two-point-per-axis floor
         sp = min(sp * max((real(np,8) * w%vd%iso_secs / bigwarn_secs)**(1d0/3d0),&
            coarsen_min),voids_spacing_max)
      end do
      w%vd%iso_spacing = sp

    end subroutine autoset_spacing

  end subroutine draw_isosurface_tab

  !> Draw the polyhedra tab: the volume of the coordination polyhedra, and
  !> the part of the cell they do not cover.
  subroutine draw_polyhedra_tab(w,isys,iview,ttshown)
    use systems, only: sys, sysc
    use gui_main, only: g
    use representations, only: polycoplanar_def
    use utils, only: iw_window_width, iw_table_headers_row, iw_text, iw_button, iw_tooltip, iw_dragfloat_real8, iw_combo_simple,&
       iw_calcheight, iw_calcwidth, iw_table_column, iw_checkbox, iw_highlight_selectable, iw_cell_right,&
       iw_separatortext
    use global, only: bondfactor
    use tools_io, only: string, ioj_center
    use param, only: atmcov
    type(window), intent(inout), target :: w
    integer, intent(in) :: isys
    integer, intent(in) :: iview
    logical, intent(inout) :: ttshown

    logical :: changed, hasview, ldum, havesel, keep
    integer :: i, j, jj, imax, nat, nf, ier, nspc, ihoverlast, ihighlight, iwrite
    integer, parameter :: itable_polyhedra = 2 ! the table, for table_write_*
    type(c_ptr), target :: clipper
    type(ImGuiListClipper), pointer :: clipper_f
    integer(c_int) :: flags
    real*8 :: dmin, dmax, vol, dev, rminold, rmaxold
    character(kind=c_char,len=:), allocatable, target :: str1, s
    real(c_float) :: wcol(6)
    type(ImVec2) :: sz0, szavail

    integer, parameter :: ic_pol_id = 0
    integer, parameter :: ic_pol_at = 1
    integer, parameter :: ic_pol_mult = 2
    integer, parameter :: ic_pol_nv = 3
    integer, parameter :: ic_pol_d = 4
    integer, parameter :: ic_pol_vol = 5

    nspc = sys(isys)%c%nspc
    keep = .false.

    call tab_explanation("Calculate the size of the voids in the crystal from &
       &the volume of the coordination polyhedra.")

    ! the species and their distance range, defaulted the first time this
    ! system is seen (the masks are dropped when the window moves to another
    ! one, and they are sized for the species of this one)
    havesel = allocated(w%vd%pol_isc) .and. allocated(w%vd%pol_isv)
    if (havesel) havesel = (size(w%vd%pol_isc,1) == nspc .and. size(w%vd%pol_isv,1) == nspc)
    if (.not.havesel) call reset_species()

    ! the row the mouse was on when the table was last drawn: its polyhedra
    ! are the ones picked out in the view
    ihoverlast = w%vd%pol_hover
    w%vd%pol_hover = 0
    ihighlight = 0
    if (ihoverlast > 0 .and. ihoverlast <= w%vd%pol_n) ihighlight = w%vd%pol_id(ihoverlast)

    ! the species at the center of the polyhedra and at their vertices; any
    ! number of them can be picked at either end. Changing the selection makes
    ! the results on screen stale, so they are calculated again, and the
    ! distance range follows the species
    call iw_separatortext("Polyhedra",w%vd%pol_secform)
    if (w%vd%pol_secform%open) then
       call iw_text("Center",alignframe=.true.)
       call species_combo("##voidspolcenter",w%vd%pol_isc,changed)
       if (changed) then
          call reset_distance_range()
          w%vd%pol_done = .false.
       end if
       call iw_tooltip("Species of the atoms at the center of the coordination polyhedra",ttshown)

       call iw_text("Vertices",alignframe=.true.,gap=.true.)
       call species_combo("##voidspolvertex",w%vd%pol_isv,changed)
       if (changed) then
          call reset_distance_range()
          w%vd%pol_done = .false.
       end if
       call iw_tooltip("Species of the atoms at the vertices of the coordination polyhedra",ttshown)

       ! The distance range that decides which atoms are vertices. The value
       ! follows the drag (so the polyhedra in the view do too), but the
       ! volumes are recalculated when the drag is let go or the typed value
       ! entered: the triangulation is too slow to run on every frame
       call iw_text("Distance range (Å)",alignframe=.true.)
       rminold = w%vd%pol_rmin
       rmaxold = w%vd%pol_rmax
       ldum = iw_dragfloat_real8("##voidspolrmin",x1=w%vd%pol_rmin,speed=0.01d0,min=0d0,&
          max=voids_pol_rmax_max,decimal=4,flags=ImGuiSliderFlags_AlwaysClamp,&
          notlive=.true.,committed=changed,sameline=.true.)
       if (changed) w%vd%pol_done = .false.
       call iw_tooltip("Shortest center-vertex distance (Å)",ttshown)
       call iw_text("to",alignframe=.true.,sameline=.true.)
       ldum = iw_dragfloat_real8("##voidspolrmax",x1=w%vd%pol_rmax,speed=0.01d0,min=0d0,&
          max=voids_pol_rmax_max,decimal=4,flags=ImGuiSliderFlags_AlwaysClamp,&
          notlive=.true.,committed=changed,sameline=.true.)
       if (changed) w%vd%pol_done = .false.
       call iw_tooltip("Longest center-vertex distance (Å)",ttshown)
       ! An inverted range selects no vertices at all, which looks like a
       ! system with no polyhedra in it. Instead of letting the two cross, the
       ! one the user moved pushes the other along. Which one moved is the one
       ! whose value changed in this frame: a value typed into the ctrl+click
       ! box is written without the widget reporting a drag, so the return of
       ! the widget does not say
       if (w%vd%pol_rmin > w%vd%pol_rmax) then
          if (w%vd%pol_rmax /= rmaxold) then
             w%vd%pol_rmin = w%vd%pol_rmax
          else
             w%vd%pol_rmax = w%vd%pol_rmin
          end if
       end if
       if (iw_button("Reset##voidspolreset",sameline=.true.)) then
          call reset_species()
          w%vd%pol_done = .false.
       end if
       call iw_tooltip("Restore the defaults for this system: the species at the center and&
          & corners, and the distance range",ttshown)

       ldum = iw_checkbox("Show polyhedra##voidspolshow",w%vd%pol_show,labelleft=.true.)
       call iw_tooltip("Draw the coordination polyhedra in the view, for as long as this tab is&
          & open",ttshown)
       keep = iw_button("Create Object##voidspolcreate",sameline=.true.,disabled=.not.w%vd%pol_show)
       call iw_tooltip("Make the polyhedra shown an object of the view, editable from the Objects&
          & menu of the view and kept after this window is closed",ttshown,&
          why="the polyhedra are not shown")
    end if

    ! Show the polyhedra in the view. The transient representation lives
    ! for as long as this tab keeps re-arming it, so it goes away when the
    ! window is closed or another tab is selected
    hasview = view_real(iview)
    if (w%vd%pol_show .and. hasview) then
       call win(iview)%sc%show_transient_polyhedra(w%uid,2,w%vd%pol_isc,w%vd%pol_isv,&
          w%vd%pol_rmin/bohrtoa,w%vd%pol_rmax/bohrtoa,ihighlight=ihighlight)
       ! (the object takes the place of the polyhedra shown)
       if (keep) then
          if (keep_preview(w,iview,2,"Coordination polyhedra") > 0) w%vd%pol_show = .false.
       end if
    end if

    ! There is no calculate button: the volumes are recalculated as soon as
    ! any of the settings above changes (pol_done is the flag that says the
    ! results describe the current form). The exception is a live dynamics
    ! run, which moves the atoms on every frame: the polyhedra would be
    ! rebuilt at that rate for numbers that are stale as soon as they are
    ! read, so the table waits until the run stops
    if (.not.w%vd%pol_done) then
       if (sysc(isys)%md_run) then
          call iw_text("The volumes are not calculated while a dynamics run is active",&
             danger=.true.,wrap=.true.)
       else
          call run_polyhedra()
       end if
    end if

    ! what went wrong in the last run, if anything
    if (allocated(w%vd%pol_errmsg)) then
       if (len_trim(w%vd%pol_errmsg) > 0) &
          call iw_text(w%vd%pol_errmsg,danger=.true.,wrap=.true.)
    end if

    ! the results of the last run
    if (w%vd%pol_done) call iw_separatortext("Results",w%vd%pol_secres)
    if (w%vd%pol_done .and. w%vd%pol_secres%open) then
       call iw_text("Inside the polyhedra")
       call iw_text(string(w%vd%pol_vtot*fac3,'f',decimal=4) // " Å³ (" //&
          string(w%vd%pol_vtot/sys(isys)%c%omega*100d0,'f',decimal=2) // "% of the cell)",&
          sameline=.true.)
       call iw_text("Outside the polyhedra")
       call iw_text(string((sys(isys)%c%omega-w%vd%pol_vtot)*fac3,'f',decimal=4) // " Å³ (" //&
          string((1d0-w%vd%pol_vtot/sys(isys)%c%omega)*100d0,'f',decimal=2) // "% of the cell)",&
          sameline=.true.)
       call iw_text("Cell volume")
       call iw_text(string(sys(isys)%c%omega*fac3,'f',decimal=4) // " Å³",sameline=.true.)
       if (w%vd%pol_n == 0) then
          call iw_text("No coordination polyhedra were found in this distance range",&
             danger=.true.,wrap=.true.)
       elseif (w%vd%pol_vtot > sys(isys)%c%omega) then
          ! the volumes are added up one polyhedron at a time, which only
          ! measures the empty space if the polyhedra do not overlap. They
          ! add up to more than the cell when they do, and the difference
          ! below is then not a volume of anything
          call iw_text("The polyhedra add up to more than the cell volume, so the volume&
             & outside them is not meaningful",danger=.true.,wrap=.true.)
       end if
       ! a center whose vertices span a plane at most encloses no volume, so
       ! it is left out of the table; the view still draws it flat
       if (w%vd%pol_nfew > 0) &
          call iw_text(string(w%vd%pol_nfew) // " center(s) enclose no volume in this&
          & range",wrap=.true.)

       ! one row per polyhedron
       if (w%vd%pol_n > 0) then
          flags = ImGuiTableFlags_None
          flags = ior(flags,ImGuiTableFlags_NoSavedSettings)
          flags = ior(flags,ImGuiTableFlags_RowBg)
          flags = ior(flags,ImGuiTableFlags_Borders)
          flags = ior(flags,ImGuiTableFlags_SizingFixedFit)
          flags = ior(flags,ImGuiTableFlags_ScrollY)
          ! column widths from the widest value each one holds, as in the
          ! isosurface tab. These rows are in no particular order, so the
          ! extremes are taken over all of them -- there is one row per
          ! non-equivalent atom, so the pass is short
          jj = w%vd%pol_id(1)
          do i = 1, w%vd%pol_n
             if (len_trim(sys(isys)%c%at(w%vd%pol_id(i))%name) >&
                len_trim(sys(isys)%c%at(jj)%name)) jj = w%vd%pol_id(i)
          end do
          wcol(1) = colwidth("Id",string(maxval(w%vd%pol_id(1:w%vd%pol_n))))
          wcol(2) = colwidth("Atom",trim(sys(isys)%c%at(jj)%name))
          imax = 0
          do i = 1, w%vd%pol_n
             imax = max(imax,sys(isys)%c%at(w%vd%pol_id(i))%mult)
          end do
          wcol(3) = colwidth("Mult",string(imax))
          wcol(4) = colwidth("nv",string(maxval(w%vd%pol_nv(1:w%vd%pol_n))))
          wcol(5) = colwidth("Distances (Å)",&
             string(maxval(w%vd%pol_dmin(1:w%vd%pol_n))*bohrtoa,'f',decimal=4) // " to " //&
             string(maxval(w%vd%pol_dmax(1:w%vd%pol_n))*bohrtoa,'f',decimal=4))
          wcol(6) = colwidth("Volume (Å³)",&
             string(maxval(w%vd%pol_vol(1:w%vd%pol_n))*fac3,'f',decimal=5))

          str1 = "##tablevoidspol" // c_null_char
          call igGetContentRegionAvail(szavail)
          sz0%x = tblwidth(wcol(1:6))
          if (w%vd%pol_n > 10) sz0%x = sz0%x + g%Style%ScrollbarSize
          if (sz0%x > szavail%x) then
             call ask_width(w,iw_window_width() + (sz0%x - szavail%x))
             flags = ior(flags,ImGuiTableFlags_ScrollX)
          end if
          sz0%x = min(sz0%x,szavail%x)
          sz0%y = iw_calcheight(min(w%vd%pol_n,10)+1,0,.false.)
          if (igBeginTable(c_loc(str1),6,flags,sz0,0._c_float)) then
             call iw_table_column("Id",id=ic_pol_id,flags=ImGuiTableColumnFlags_WidthFixed,&
                width=wcol(1))
             call iw_table_column("Atom",id=ic_pol_at,flags=ImGuiTableColumnFlags_WidthFixed,&
                width=wcol(2))
             call iw_table_column("Mult",id=ic_pol_mult,flags=ImGuiTableColumnFlags_WidthFixed,&
                width=wcol(3))
             call iw_table_column("nv",id=ic_pol_nv,flags=ImGuiTableColumnFlags_WidthFixed,&
                width=wcol(4))
             call iw_table_column("Distances (Å)",id=ic_pol_d,flags=ImGuiTableColumnFlags_WidthFixed,&
                width=wcol(5))
             call iw_table_column("Volume (Å³)",id=ic_pol_vol,flags=ImGuiTableColumnFlags_WidthFixed,&
                width=wcol(6))
             call iw_table_headers_row(freezetop=.true.,writemenu=iwrite,ttshown=ttshown)

             ! the rows go through a clipper
             clipper = ImGuiListClipper_ImGuiListClipper()
             call ImGuiListClipper_Begin(clipper,w%vd%pol_n,igGetTextLineHeightWithSpacing())
             call w%table_write_begin(itable_polyhedra,iwrite,clipper)
             do while (ImGuiListClipper_Step(clipper))
                call c_f_pointer(clipper,clipper_f)
                do i = clipper_f%DisplayStart+1, clipper_f%DisplayEnd
                j = w%vd%pol_id(i)
                call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
                if (igTableSetColumnIndex(ic_pol_id)) &
                   call iw_text(string(j))
                ! the selectable spans the row; emit it outside the column
                ! block so it survives column 0 being clipped
                if (iw_highlight_selectable("##voidspolrow" // string(i))) &
                   w%vd%pol_hover = i
                if (igTableSetColumnIndex(ic_pol_at)) &
                   call iw_text(string(sys(isys)%c%at(j)%name,4,ioj_center))
                if (igTableSetColumnIndex(ic_pol_mult)) &
                   call iw_cell_right(string(sys(isys)%c%at(j)%mult))
                if (igTableSetColumnIndex(ic_pol_nv)) &
                   call iw_cell_right(string(w%vd%pol_nv(i)))
                if (igTableSetColumnIndex(ic_pol_d)) then
                   s = string(w%vd%pol_dmin(i)*bohrtoa,'f',decimal=4) // " to " //&
                      string(w%vd%pol_dmax(i)*bohrtoa,'f',decimal=4)
                   call iw_cell_right(s)
                end if
                if (igTableSetColumnIndex(ic_pol_vol)) &
                   call iw_cell_right(string(w%vd%pol_vol(i)*fac3,'f',decimal=5))
                end do
             end do
             call ImGuiListClipper_End(clipper)
             call ImGuiListClipper_destroy(clipper)
             call w%table_write_end(itable_polyhedra,table_title("Coordination polyhedra",isys))
             call igEndTable()
          end if
       end if
    end if

  contains
    ! The default center and vertex species for this system, from the same
    ! split into polyhedron centers and corners that the coordination
    ! polyhedra of a representation start from, plus the distance range
    ! that goes with them.
    subroutine reset_species()
      use representations, only: coordpoly_classify_species

      logical, allocatable :: spccenter(:), spccorner(:)

      if (allocated(w%vd%pol_isc)) deallocate(w%vd%pol_isc)
      if (allocated(w%vd%pol_isv)) deallocate(w%vd%pol_isv)
      allocate(w%vd%pol_isc(nspc),w%vd%pol_isv(nspc))

      ! the same split into centers and corners the coordination polyhedra of
      ! a representation start from; every species on either side is taken
      call coordpoly_classify_species(isys,spccenter,spccorner)
      if (allocated(spccenter)) then
         w%vd%pol_isc = spccenter
         w%vd%pol_isv = spccorner
      else
         w%vd%pol_isc = .true.
         w%vd%pol_isv = .true.
      end if
      ! every species at both ends, in case the classification has nothing to
      ! say about this system (unknown atomic numbers, say)
      if (.not.any(w%vd%pol_isc) .or. .not.any(w%vd%pol_isv)) then
         w%vd%pol_isc = .true.
         w%vd%pol_isv = .true.
      end if
      call reset_distance_range()

    end subroutine reset_species

    ! A combo that picks any number of species: the button shows the ones
    ! chosen and the popup carries a checkbox per species. Returns whether
    ! the selection changed.
    subroutine species_combo(str,mask,ch)
      character(len=*,kind=c_char), intent(in) :: str
      logical, intent(inout) :: mask(:)
      logical, intent(out) :: ch

      integer :: k, maxlen
      character(kind=c_char,len=:), allocatable, target :: strl, prev

      ! the names of the selected species, and the width of the longest text
      ! the button can end up holding (so it does not resize as they are picked)
      ch = .false.
      prev = ""
      maxlen = 4 ! "none"
      do k = 1, nspc
         if (mask(k)) then
            if (len_trim(prev) > 0) prev = prev // ","
            prev = prev // trim(sys(isys)%c%spc(k)%name)
         end if
         maxlen = maxlen + len_trim(sys(isys)%c%spc(k)%name) + 1
      end do
      if (len_trim(prev) == 0) prev = "none"
      prev = prev // c_null_char
      strl = str // c_null_char

      call igSetNextItemWidth(iw_calcwidth(min(maxlen,16)+4,0))
      call igSameLine(0._c_float,-1._c_float)
      if (igBeginCombo(c_loc(strl),c_loc(prev),ImGuiComboFlags_None)) then
         do k = 1, nspc
            if (iw_checkbox(trim(sys(isys)%c%spc(k)%name) // str // "_" // string(k),mask(k))) &
               ch = .true.
         end do
         call igEndCombo()
      end if

    end subroutine species_combo

    ! The default distance range for the selected species: from zero to the
    ! largest sum of covalent radii times the bond factor over the selected
    ! center-vertex pairs, as the coordination polyhedra of a representation do.
    subroutine reset_distance_range()
      integer :: k1, k2, kz1, kz2

      w%vd%pol_rmin = 0d0
      w%vd%pol_rmax = 0d0
      do k1 = 1, nspc
         if (.not.w%vd%pol_isc(k1)) cycle
         kz1 = sys(isys)%c%spc(k1)%z
         do k2 = 1, nspc
            if (.not.w%vd%pol_isv(k2)) cycle
            kz2 = sys(isys)%c%spc(k2)%z
            w%vd%pol_rmax = max(w%vd%pol_rmax,(atmcov(kz1) + atmcov(kz2)) * bondfactor * bohrtoa)
         end do
      end do
      w%vd%pol_rmax = min(w%vd%pol_rmax,voids_pol_rmax_max)

    end subroutine reset_distance_range

    ! Build the coordination polyhedron of every non-equivalent atom of the
    ! center species.
    subroutine run_polyhedra()
      integer :: k

      w%vd%pol_errmsg = ""
      w%vd%pol_done = .false.
      w%vd%pol_n = 0
      w%vd%pol_nfew = 0
      w%vd%pol_vtot = 0d0
      if (allocated(w%vd%pol_id)) deallocate(w%vd%pol_id)
      if (allocated(w%vd%pol_nv)) deallocate(w%vd%pol_nv)
      if (allocated(w%vd%pol_dmin)) deallocate(w%vd%pol_dmin)
      if (allocated(w%vd%pol_dmax)) deallocate(w%vd%pol_dmax)
      if (allocated(w%vd%pol_vol)) deallocate(w%vd%pol_vol)
      allocate(w%vd%pol_id(sys(isys)%c%nneq),w%vd%pol_nv(sys(isys)%c%nneq))
      allocate(w%vd%pol_dmin(sys(isys)%c%nneq),w%vd%pol_dmax(sys(isys)%c%nneq))
      allocate(w%vd%pol_vol(sys(isys)%c%nneq))

      do k = 1, sys(isys)%c%nneq
         if (.not.w%vd%pol_isc(sys(isys)%c%at(k)%is)) cycle
         call sys(isys)%c%coord_polyhedron(sys(isys)%c%at(k)%x,0,0,&
            w%vd%pol_rmin/bohrtoa,w%vd%pol_rmax/bohrtoa,nat,dmin,dmax,nf,vol,ier,dev=dev,&
            ispc=w%vd%pol_isv)
         ! a center encloses a volume only if it has four vertices or more and
         ! they do not all lie in one plane (same coplanarity tolerance the
         ! view draws with, so the table and the scene agree)
         if (nat <= 3 .or. dev < polycoplanar_def) then
            if (nat > 0) w%vd%pol_nfew = w%vd%pol_nfew + 1
            cycle
         end if
         if (ier /= 0) then
            w%vd%pol_errmsg = "Failed to triangulate the coordination polyhedron of atom " //&
               string(k)
            cycle
         end if
         w%vd%pol_n = w%vd%pol_n + 1
         w%vd%pol_id(w%vd%pol_n) = k
         w%vd%pol_nv(w%vd%pol_n) = nat
         w%vd%pol_dmin(w%vd%pol_n) = dmin
         w%vd%pol_dmax(w%vd%pol_n) = dmax
         w%vd%pol_vol(w%vd%pol_n) = vol
         w%vd%pol_vtot = w%vd%pol_vtot + sys(isys)%c%at(k)%mult * vol
      end do
      w%vd%pol_done = .true.

    end subroutine run_polyhedra

  end subroutine draw_polyhedra_tab

  !> Draw the packing tab: the atoms are spheres and the void is whatever
  !> falls outside all of them.
  subroutine draw_packing_tab(w,isys,iview,ttshown)
    use systems, only: sys
    use utils, only: iw_text, iw_button, iw_tooltip, iw_dragfloat_real8, iw_combo_simple,&
       iw_checkbox, iw_cost_text, iw_separatortext
    use tools_io, only: string
    use param, only: atmvdw, atmcov, maxzat0
    type(window), intent(inout), target :: w
    integer, intent(in) :: isys
    integer, intent(in) :: iview
    logical, intent(inout) :: ttshown

    logical :: changed, scalechanged, ismc, hasview, ldum, keep
    integer :: irep
    real*8 :: vvoid, perr, tcost

    call tab_explanation("Calculate the size of the voids in the crystal from &
       &the volume of overlapping atomic spheres.")

    ! The nearest-neighbor spheres never overlap, so their volume is a sum
    ! and there is nothing to sample. Scaled up they do overlap, and the
    ! volume is sampled like it is for the other two radii
    ismc = pck_is_mc(w)
    scalechanged = .false.
    keep = .false.

    ! which spheres the atoms are
    call iw_separatortext("Spheres",w%vd%pck_secform)
    if (w%vd%pck_secform%open) then
       call iw_text("Atomic radii",alignframe=.true.)
       call iw_combo_simple("##voidspckradii","Van der Waals" // c_null_char // "Covalent" //&
          c_null_char // "Half the nearest-neighbor distance" // c_null_char,w%vd%pck_radii,&
          sameline=.true.,changed=changed)
       if (changed) w%vd%pck_done = .false.
       call iw_tooltip("Radius assigned to each atom (the spheres may overlap)",ttshown)

       ! every radius is multiplied by this factor
       call iw_text("Scale",alignframe=.true.)
       scalechanged = iw_dragfloat_real8("##voidspckscale",x1=w%vd%pck_scale,speed=0.01d0,&
          min=voids_pck_scale_min,max=voids_pck_scale_max,decimal=3,&
          flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
       if (scalechanged) w%vd%pck_done = .false.
       call iw_tooltip("Factor multiplying the radius of every atom",ttshown)
       if (changed .or. scalechanged) ismc = pck_is_mc(w)

       ! the Monte Carlo sampling stops when it reaches this relative error
       call igBeginDisabled(logical(.not.ismc,c_bool))
       call iw_text("Precision",alignframe=.true.)
       if (iw_dragfloat_real8("##voidspckprec",x1=w%vd%pck_prec,speed=1d-3,min=1d-4,&
          max=1d-1,decimal=4,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)) &
          w%vd%pck_done = .false.
       call iw_tooltip("The volume covered by the spheres is calculated by Monte Carlo sampling,&
          & which stops when the standard deviation of the volume divided by the volume itself&
          & reaches this value. A smaller value takes longer",ttshown)
       call igEndDisabled()

       ! what the sampling is going to cost: the number of points it takes to
       ! reach the requested precision times the measured cost of one point;
       ! written after the precision, which is what sets it
       tcost = -1d0
       if (ismc) then
          ! not while the scale slider is being dragged (the benchmark blocks
          ! the frame and a drag crosses several measurement bands) or the
          ! system runs a dynamics (the atoms move in every frame)
          if (cost_measure_ok(isys)) call measure_cost()
          if (w%vd%pck_secs > 0d0) tcost = mc_npoints() * w%vd%pck_secs
       end if
       if (tcost > 0d0) &
          call iw_cost_text(tcost,ttshown,tooltip="Estimated time of the calculation, from the measured&
          & cost of a sample point and the number of points that this precision needs (in red if it is&
          & long)")

       ! run the calculation
       if (iw_button("Calculate##voidspckcalc",danger=.true.)) call request_packing()
       call iw_tooltip("Calculate the volume covered by the atomic spheres and the empty space&
          & left outside them",ttshown)

       ldum = iw_checkbox("Show spheres##voidspckshow",w%vd%pck_show,labelleft=.true.)
       call iw_tooltip("Draw the atomic spheres whose volume is measured in the view, for as long&
          & as this tab is open",ttshown)
       keep = iw_button("Create Object##voidspckcreate",sameline=.true.,disabled=.not.w%vd%pck_show)
       call iw_tooltip("Make the spheres shown an object of the view, editable from the Objects&
          & menu of the view and kept after this window is closed",ttshown,&
          why="the spheres are not shown")
    end if

    ! Show the spheres in the view. The transient representation lives for
    ! as long as this tab keeps re-arming it, so it goes away when the
    ! window is closed or another tab is selected
    hasview = view_real(iview)
    if (w%vd%pck_show .and. hasview) then
       call win(iview)%sc%show_transient_spacefill(w%uid,3,nneq_radii())
       ! (the object takes the place of the spheres shown; it is told
       ! which radii these are, where it has the choice, to keep them
       ! when the geometry changes)
       if (keep) then
          irep = keep_preview(w,iview,3,"Atomic spheres")
          if (irep > 0) then
             w%vd%pck_show = .false.
             if (w%vd%pck_radii == vdrad_cov .or. w%vd%pck_radii == vdrad_vdw) then
                win(iview)%sc%rep(irep)%atoms%radii_type = merge(0,1,w%vd%pck_radii == vdrad_cov)
                win(iview)%sc%rep(irep)%atoms%radii_scale = w%vd%pck_scale
             end if
          end if
       end if
    end if

    ! the results of the last run
    if (w%vd%pck_done) call iw_separatortext("Results",w%vd%pck_secres)
    if (w%vd%pck_done .and. w%vd%pck_secres%open) then
       vvoid = sys(isys)%c%omega - w%vd%pck_vfill
       ! vdw_volume samples until the standard deviation falls to this
       ! fraction of the volume; the nearest-neighbor spheres are summed
       ! exactly and have none
       perr = 0d0
       if (ismc) perr = w%vd%pck_prec * w%vd%pck_vfill

       call iw_text("Volume inside the spheres")
       call iw_text(string(w%vd%pck_vfill*fac3,'f',decimal=4) // pmstring(perr*fac3) //&
          " Å³",sameline=.true.)
       call iw_text("Void (interstitial) volume")
       call iw_text(string(vvoid*fac3,'f',decimal=4) // pmstring(perr*fac3) // " Å³",&
          sameline=.true.)
       call iw_text("Cell volume")
       call iw_text(string(sys(isys)%c%omega*fac3,'f',decimal=4) // " Å³",sameline=.true.)
       call iw_text("Packing ratio")
       call iw_text(string(w%vd%pck_vfill/sys(isys)%c%omega*100d0,'f',decimal=4) //&
          pmstring(perr/sys(isys)%c%omega*100d0) // "%",sameline=.true.)
    end if

  contains
    ! The "+- error" part of a result, dropped when the volume is exact.
    function pmstring(err) result(s)
      real*8, intent(in) :: err
      character(len=:), allocatable :: s

      s = ""
      if (err > 0d0) s = " ± " // string(err,'f',decimal=4)

    end function pmstring

    ! The radii of the current form as a table indexed by atomic number
    ! (bohr), for the two that are a function of it.
    function radii_table() result(rt)
      real*8 :: rt(0:maxzat0)

      if (w%vd%pck_radii == vdrad_cov) then
         rt = atmcov * w%vd%pck_scale
      else ! vdrad_vdw
         rt = atmvdw * w%vd%pck_scale
      end if

    end function radii_table

    ! The radius of every non-equivalent atom for the current form (bohr).
    function nneq_radii() result(rneq)
      real*8, allocatable :: rneq(:)

      integer :: i
      real*8 :: rt(0:maxzat0)

      allocate(rneq(sys(isys)%c%nneq))
      if (w%vd%pck_radii == vdrad_nnm) then
         ! get_rnn2 runs a neighbor search per atom and its result changes
         ! only with the geometry, so it is kept between frames
         if (allocated(w%vd%pck_rnn2)) then
            if (size(w%vd%pck_rnn2,1) /= sys(isys)%c%nneq) deallocate(w%vd%pck_rnn2)
         end if
         if (.not.allocated(w%vd%pck_rnn2)) then
            allocate(w%vd%pck_rnn2(sys(isys)%c%nneq))
            do i = 1, sys(isys)%c%nneq
               w%vd%pck_rnn2(i) = sys(isys)%c%get_rnn2(i)
            end do
         end if
         rneq = w%vd%pck_rnn2 * w%vd%pck_scale
      else
         rt = radii_table()
         do i = 1, sys(isys)%c%nneq
            rneq(i) = rt(sys(isys)%c%spc(sys(isys)%c%at(i)%is)%z)
         end do
      end if

    end function nneq_radii

    ! The radius of every atom in the cell for the current form (bohr).
    subroutine atom_radii(ratom)
      real*8, allocatable, intent(out) :: ratom(:)

      integer :: i
      real*8, allocatable :: rneq(:)

      rneq = nneq_radii()
      allocate(ratom(sys(isys)%c%ncel))
      do i = 1, sys(isys)%c%ncel
         ratom(i) = rneq(sys(isys)%c%atcel(i)%idx)
      end do

    end subroutine atom_radii

    ! Measure the cost of one Monte Carlo sample point (seconds) and the
    ! fraction of the points that fall inside the spheres, by running the
    ! sampling loop of vdw_volume on batches of random points of growing
    ! size until the timing is meaningful. Both are kept in the window
    ! state and measured again only when the system or the radii change
    ! enough for the numbers in hand to be out of date.
    subroutine measure_cost()
      use interfaces_glfw, only: glfwGetTime
      use param, only: icrd_cart

      logical :: peratom
      integer :: i, nb, ntot, nin, nat
      real*8 :: t, x(3), rt(0:maxzat0)
      real*8, allocatable :: ratom(:), rsp(:,:)

      real*8, parameter :: timetarget = 0.05d0 ! benchmark until a batch takes this long
      integer, parameter :: nbatch0 = 64 ! initial batch size (a slow system stops after one)
      integer, parameter :: nptsmax = 16384 ! total benchmark points cap (fast systems)

      ! the measurement in hand describes this form well enough if it was
      ! taken for a system of a similar size and radii of a similar length
      if (w%vd%pck_secs > 0d0 .and. w%vd%pck_secs_radii == w%vd%pck_radii) then
         if (abs(sys(isys)%c%ncel - w%vd%pck_secs_ncel) <= max(1,w%vd%pck_secs_ncel/4) .and.&
            w%vd%pck_scale > 0.8d0 * w%vd%pck_secs_scale .and.&
            w%vd%pck_scale < 1.25d0 * w%vd%pck_secs_scale) return
      end if

      ! the same loop the sampling runs, on random points of the cell, and
      ! with the same cutoffs
      peratom = (w%vd%pck_radii == vdrad_nnm)
      if (peratom) then
         call atom_radii(ratom)
      else
         rt = radii_table()
         allocate(rsp(sys(isys)%c%nspc,2))
         rsp(:,1) = 0d0
         do i = 1, sys(isys)%c%nspc
            rsp(i,2) = rt(sys(isys)%c%spc(i)%z)
         end do
      end if
      ntot = 0
      nin = 0
      nb = nbatch0
      do while (.true.)
         t = glfwGetTime()
         do i = 1, nb
            call random_number(x)
            x = sys(isys)%c%x2c(x)
            if (peratom) then
               call sys(isys)%c%list_near_atoms(x,icrd_cart,.false.,nat,up2dcidx=ratom)
            else
               call sys(isys)%c%list_near_atoms(x,icrd_cart,.false.,nat,up2dsp=rsp)
            end if
            if (nat > 0) nin = nin + 1
         end do
         t = glfwGetTime() - t
         ntot = ntot + nb
         if (t >= timetarget .or. ntot >= nptsmax) exit
         nb = min(4 * nb,nptsmax - ntot)
      end do

      ! seconds per sample point, and the fraction of them inside the
      ! spheres. A batch too fast for the clock to resolve would leave
      ! pck_secs at zero and have the benchmark run again every frame,
      ! so keep it strictly positive
      w%vd%pck_secs = max(t,epsilon(1d0)) / real(nb,8)
      w%vd%pck_pin = real(nin,8) / real(ntot,8)
      w%vd%pck_secs_ncel = sys(isys)%c%ncel
      w%vd%pck_secs_radii = w%vd%pck_radii
      w%vd%pck_secs_scale = w%vd%pck_scale

    end subroutine measure_cost

    ! Number of points the Monte Carlo sampling needs to reach the
    ! requested precision, for the measured fraction of the points
    ! inside the spheres (vdw_volume's stopping test).
    function mc_npoints() result(n)
      use crystalmod, only: vdw_volume_npoints
      real*8 :: n

      n = vdw_volume_npoints(w%vd%pck_pin,w%vd%pck_prec)

    end function mc_npoints

    ! Request the blocking job that calculates the volume covered by
    ! the atomic spheres (run_voids), with the radii of the form.
    subroutine request_packing()
      real*8, allocatable :: ratom(:)

      if (.not.w%request_block()) return
      w%vd%pending = voidsjob_packing
      if (w%vd%pck_radii == vdrad_nnm) then
         ! these radii are not a function of the atomic number, so they go
         ! one per atom
         call atom_radii(ratom)
         w%vd%pending_r = ratom
      else
         ! per-species cutoffs: cheaper per sample point than one per atom
         w%vd%pending_r = radii_table()
      end if

    end subroutine request_packing

  end subroutine draw_packing_tab

  !> Write the paragraph that says what a tab does, at the top of the tab
  !> and above its controls. Faded, so it reads as a caption and does not
  !> compete with the labels of the form below it.
  subroutine tab_explanation(str)
    use utils, only: iw_text
    character(len=*), intent(in) :: str

    call iw_text(str,disabled=.true.,wrap=.true.)

  end subroutine tab_explanation

  !> Ask the window to grow to width wd
  subroutine ask_width(w,wd)
    type(window), intent(inout) :: w
    real(c_float), intent(in) :: wd

    if (abs(wd - w%vd%widthreq) < 1._c_float) return
    w%vd%widthreq = wd
    w%needwidth = wd

  end subroutine ask_width

  !> Make the preview with tag tag that the voids window w shows in
  !> view iview an object of the view, with name name, as a step of
  !> its history. Returns the slot of the object (0 = not made: the
  !> window has the error message).
  function keep_preview(w,iview,tag,name) result(irep)
    type(window), intent(inout), target :: w
    integer, intent(in) :: iview, tag
    character(len=*), intent(in) :: name
    integer :: irep

    call win(iview)%sc%keep_transient(w%uid,tag,name,irep)
    if (irep > 0) then
       call win(iview)%sc%undo_note("Add " // name)
    else
       irep = 0
       w%errmsg = "Could not create the object"
    end if

  end function keep_preview

  !> The object that voids window w made for the isosurface loses what
  !> only the window knows, the voids of its points and the one that
  !> was picked out, and with ungrid also its grid: it draws nothing
  !> until the window calculates again. It is looked for in the scene
  !> of the anchor view and in the main scene of the system the window
  !> measured, which the view may not be showing any more.
  subroutine iso_object_release(w,ungrid)
    use systems, only: sysc, sys_init
    use scenes, only: scene
    use representations, only: iso_region_cell
    type(window), intent(inout), target :: w
    logical, intent(in) :: ungrid

    integer :: iview, iold

    iview = w%anchor_view()
    if (iview >= 1 .and. iview <= nwin) then
       if (win(iview)%isopen .and. associated(win(iview)%sc)) call release(win(iview)%sc)
    end if
    iold = w%vd%sys%get(sys_init)
    if (iold > 0) call release(sysc(iold)%sc)

  contains
    subroutine release(sc)
      type(scene), intent(inout) :: sc

      integer :: irep

      irep = w%vd%isoref%get(sc)
      if (irep <= 0) return
      if (allocated(sc%rep(irep)%iso%lbl)) then
         call sc%rep(irep)%iso%clear_groups()
         sc%forcebuildlists = .true.
      end if
      if (ungrid .and. any(sc%rep(irep)%iso%nptsxyz /= 0)) then
         call sc%rep(irep)%iso%apply_grid((/0,0,0/),iso_region_cell,xnull)
         sc%forcebuildlists = .true.
      end if

    end subroutine release
  end subroutine iso_object_release

  !> Whether the window is holding the promolecular density sampled on the
  !> grid n.
  function have_grid(w,n) result(ok)
    type(window), intent(in) :: w
    integer, intent(in) :: n(3)
    logical :: ok

    ok = allocated(w%vd%iso_f)
    if (ok) ok = all(shape(w%vd%iso_f) == n)

  end function have_grid

  !> Width for a table column that has to hold both header and value: the
  !> wider of the two as the font actually draws them.
  function colwidth(header,value) result(wd)
    use utils, only: iw_textwidth
    character(len=*), intent(in) :: header
    character(len=*), intent(in) :: value
    real(c_float) :: wd

    wd = max(iw_textwidth(header),iw_textwidth(value))

  end function colwidth

  !> Width of a table whose columns have the given widths
  function tblwidth(wcol) result(wd)
    use gui_main, only: g
    real(c_float), intent(in) :: wcol(:)
    real(c_float) :: wd

    integer :: ncol

    ncol = size(wcol,1)
    wd = sum(wcol) + real(ncol,c_float) * 2._c_float * g%Style%CellPadding%x +&
       real(ncol+1,c_float) * tblborder

  end function tblwidth

  !> Number of grid points along each lattice vector that comes closest to
  !> the target spacing (in Å) for a cell with lengths aa (in bohr). At
  !> least two points are used along each direction.
  subroutine grid_from_spacing(aa,spacing,n)
    real*8, intent(in) :: aa(3)
    real*8, intent(in) :: spacing
    integer, intent(out) :: n(3)

    integer :: i

    do i = 1, 3
       n(i) = max(nint(aa(i) * bohrtoa / spacing),2)
    end do

  end subroutine grid_from_spacing

  !> Draw the overlay of the blocking job of the voids window
  !> (run_voids).
  module subroutine block_voids(w)
    use systems, only: sysc, sys_init
    use utils, only: iw_wait_overlay
    use tools_io, only: string
    use param, only: newline
    class(window), intent(inout), target :: w

    character(len=:), allocatable :: info, title
    logical :: cancellable
    integer :: isys

    info = ""
    isys = w%vd%sys%get(sys_init)
    if (isys > 0) &
       info = "System: " // string(isys) // ": " // trim(sysc(isys)%seed%name)
    if (w%vd%pending == voidsjob_iso) then
       title = "Calculating the voids in the promolecular density..."
       info = info // newline // "Grid:   " // string(w%vd%pending_n(1)) // " x " //&
          string(w%vd%pending_n(2)) // " x " // string(w%vd%pending_n(3))
       cancellable = .true.
    else
       title = "Calculating the volume of the atomic spheres..."
       cancellable = pck_is_mc(w)
    end if
    call iw_wait_overlay(title,info,cancellable)

  end subroutine block_voids

  !> Run the blocking job of the voids window, called by the main loop
  !> after the frame with the overlay: the promolecular density on a
  !> grid and its voids, or the volume covered by the atomic spheres.
  !> Both can be cancelled with Esc (the results are discarded).
  module subroutine run_voids(w)
    use systems, only: sys, sys_init
    use gui_main, only: begin_cancellable, end_cancellable
    use global, only: abort_requested
    use param, only: pi
    class(window), intent(inout), target :: w

    integer :: isys, job
    logical :: cancelled
    real*8 :: vfill
    real*8, allocatable :: f(:,:,:)

    isys = w%vd%sys%get(sys_init)
    job = w%vd%pending
    w%vd%pending = 0
    if (isys == 0) return
    w%errmsg = ""

    ! the results are kept until the new ones are complete: a cancel
    ! leaves those on the screen
    call begin_cancellable()
    if (job == voidsjob_iso) then
       ! sample the promolecular density, unless the grid on hand is
       ! already the one asked for (Calculate repeating the previous
       ! grid). This is the expensive half
       if (.not.have_grid(w,w%vd%pending_n)) then
          call sys(isys)%c%promolecular_array3(f,w%vd%pending_n)
          if (.not.abort_requested) then
             call move_alloc(f,w%vd%iso_f)
             w%vd%iso_f_dirty = .true.
             ! the results on the screen were for the previous grid
             w%vd%iso_done = .false.
          end if
       end if

       ! which of its points are void, and how they group into domains
       if (.not.abort_requested) then
          call find_voids(w,isys)
          ! (the isosurface is shown in the view, if the user wants it)
          w%vd%iso_new = .true.
       end if
    elseif (job == voidsjob_packing .and. allocated(w%vd%pending_r)) then
       if (w%vd%pck_radii == vdrad_nnm) then
          if (pck_is_mc(w)) then
             vfill = sys(isys)%c%vdw_volume(w%vd%pck_prec,ratom=w%vd%pending_r)
          else
             ! the spheres do not overlap: the volume is the sum of theirs
             vfill = sum(4d0/3d0 * pi * w%vd%pending_r**3)
          end if
       else
          vfill = sys(isys)%c%vdw_volume(w%vd%pck_prec,rtable=w%vd%pending_r)
       end if
       if (.not.abort_requested) then
          w%vd%pck_vfill = vfill
          w%vd%pck_done = .true.
       end if
    end if
    cancelled = end_cancellable()
    if (cancelled) w%errmsg = "The calculation was cancelled"

  end subroutine run_voids

  !> The voids window w is closed, or moves to another system: the
  !> object it made for the isosurface stays in its view as it is,
  !> without the voids of its points or the one that was picked out.
  module subroutine end_voids(w)
    class(window), intent(inout), target :: w

    call iso_object_release(w,.false.)

  end subroutine end_voids

  !> Find the voids in the promolecular density on the grid of the
  !> voids window (w%vd%iso_f) for system isys, and keep them in the
  !> window. If the calculation is cancelled (the blocking job), the
  !> window is left as it was.
  subroutine find_voids(w,isys)
    use systems, only: sys
    use global, only: abort_requested
    type(window), intent(inout), target :: w
    integer, intent(in) :: isys

    integer :: nvoid
    real*8 :: vtot
    real*8, allocatable :: vol(:), x(:,:), rho(:)
    integer, allocatable :: lbl(:,:,:)
    character(len=:), allocatable :: errmsg

    if (.not.allocated(w%vd%iso_f)) return
    call sys(isys)%c%void_domains(w%vd%iso_f,w%vd%iso_isoval,vtot,nvoid,vol,x,rho,errmsg,ilbl=lbl)
    if (abort_requested) return
    w%vd%iso_vtot = vtot
    w%vd%iso_nvoid = nvoid
    call move_alloc(vol,w%vd%iso_vol)
    call move_alloc(x,w%vd%iso_x)
    call move_alloc(rho,w%vd%iso_rho)
    if (allocated(w%vd%iso_lbl)) deallocate(w%vd%iso_lbl)
    if (allocated(lbl)) call move_alloc(lbl,w%vd%iso_lbl)
    w%errmsg = errmsg
    w%vd%iso_done = (len_trim(errmsg) == 0)
    ! the labels are new, so the copy the isosurface holds is not these
    w%vd%iso_lbl_dirty = .true.

  end subroutine find_voids

  !> Whether the packing volume of the voids window is calculated by
  !> Monte Carlo: the nearest-neighbor spheres do not overlap, unless
  !> they are scaled up.
  logical function pck_is_mc(w)
    type(window), intent(in) :: w

    pck_is_mc = (w%vd%pck_radii /= vdrad_nnm) .or. (w%vd%pck_scale > 1d0)

  end function pck_is_mc

end submodule voids
