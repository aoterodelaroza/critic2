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

! Windows, view.
submodule (windows) view
  use interfaces_cimgui
  use scenes, only: space_real, space_recip
  implicit none

  ! 4-identity matrix (c-float)
  real(c_float), parameter :: zero = 0._c_float
  real(c_float), parameter :: one = 1._c_float
  real(c_float), parameter :: eye4(4,4) = reshape((/&
     one,zero,zero,zero,&
     zero,one,zero,zero,&
     zero,zero,one,zero,&
     zero,zero,zero,one/),shape(eye4))

  ! ilock parameters for mouse interaction with view
  integer, parameter :: ilock_no = 0
  integer, parameter :: ilock_left = 1
  integer, parameter :: ilock_right = 2
  integer, parameter :: ilock_scroll = 3
  integer, parameter :: ilock_middle = 4
  integer, parameter :: ilock_mddrag = 5    ! dragging an atom during interactive dynamics
  integer, parameter :: ilock_mdmovemol = 6 ! rigidly translating a molecule during interactive dynamics
  integer, parameter :: ilock_mdrotmol = 7  ! rigidly rotating a molecule during interactive dynamics

  ! kinds of pending press capture (w%measure_pend), resolved on release
  integer, parameter :: pend_none = 0
  integer, parameter :: pend_measure = 1     ! toggle a measurement (navigation)
  integer, parameter :: pend_measure_sel = 2 ! toggle the measurement of the selected atoms (navigation)
  integer, parameter :: pend_pick = 3        ! deliver an atom pick (forced pick modes)
  integer, parameter :: pend_pick_alt = 4    ! deliver an alternate-action pick (builder)
  integer, parameter :: pend_editexit = 5    ! end the builder's geometry edit session, or close its cell tool (navigation)

  ! minimum time elapsed between consecutive queries of the pick buffer (seconds)
  real*8, parameter :: pick_interval = 1d0 / 10d0

  ! render-texture sizing (pixels). The texture is sized up to the view window
  ! (snapped to a bucket, capped) so the still image stays sharp; while the user
  ! manipulates the camera the scene is rendered at interactive_texture_side to
  ! keep interaction fast regardless of window size.
  integer(c_int), parameter :: min_texture_side = 1024_c_int
  integer(c_int), parameter :: max_texture_side = 4096_c_int
  integer(c_int), parameter :: interactive_texture_side = 1024_c_int
  integer(c_int), parameter :: texture_side_bucket = 256_c_int
  integer, parameter :: syscombo_nchar = 14 ! width of the system combo in the toolbar (characters)
  integer, parameter :: syscombo_nchar_min = 8 ! the least it shrinks to before going on its own line


contains

  !> Draw the view.
  module subroutine draw_view(w)
    use interfaces_glfw, only: glfwGetTime
    use interfaces_opengl3
    use interfaces_cimgui
    use keybindings, only: is_bind_event, BIND_VIEW_INC_NCELL, BIND_VIEW_DEC_NCELL,&
       BIND_VIEW_ALIGN_A_AXIS, BIND_VIEW_ALIGN_B_AXIS, BIND_VIEW_ALIGN_C_AXIS,&
       BIND_VIEW_ALIGN_X_AXIS, BIND_VIEW_ALIGN_Y_AXIS, BIND_VIEW_ALIGN_Z_AXIS,&
       BIND_VIEW_TOGGLE_ATOMS, BIND_VIEW_TOGGLE_BONDS, BIND_VIEW_CYCLE_LABELS,&
       BIND_VIEW_TOGGLE_CELL, BIND_VIEW_TOGGLE_POLYHEDRA, BIND_RECALC_BONDS,&
       BIND_VIEW_TRANSFORM_SUPERCELL,&
       get_bind_keyname, BIND_EDITSELECT_REMOVE, BIND_EDITSELECT_SELECT_ALL,&
       BIND_CLOSE_FOCUSED_DIALOG, BIND_CLOSE_ALL_DIALOGS, BIND_EDIT_D_A_PHI,&
       BIND_VIEW_TOGGLE_ANNOTATE, BIND_VIEW_TOGGLE_KSPACE
    use representations, only: labeltype_atprop, reptype_atoms, reptype_bonds, reptype_labels, reptype_polyhedra,&
       reptype_unitcell, reptype_axes, reptype_symelem, repflavor_atoms_basic,&
       repflavor_bonds_basic, repflavor_bonds_vdwcontacts, repflavor_bonds_hbonds,&
       repflavor_labels_basic, repflavor_polyhedra_basic, repflavor_unitcell_basic,&
       repflavor_symelem, reptype_text,&
       reptype_measure, reptype_isosurface, repflavor_isosurface,&
       reptype_shapes, repstyle_ballandstick, repstyle_licorice,&
       repstyle_sticks, reptype_cps, repflavor_cps, reptype_gpaths, repflavor_gpaths,&
       reptype_planar, reptype_legend, repflavor_legend, reptype_scalebar, repflavor_scalebar,&
       reptype_colorbar, repflavor_colorbar, reptype_slice, repflavor_slice, reptype_wscell,&
       repflavor_wscell, reptype_latvec, repflavor_latvec, reptype_bz, repflavor_bz, reptype_reclat,&
       repflavor_reclat, reptype_reccell, repflavor_reccell, reptype_recaxes, repflavor_recaxes,&
       reptype_skpoints, repflavor_skpoints, reptype_kpath, repflavor_kpath, reptype_guest,&
       repflavor_guest, reptype_surface, repflavor_surface
    use utils, only: iw_table_headers_row, iw_calcheight, iw_calcwidth, iw_setposx_fromend, iw_coloredit, iw_menuitem,&
       iw_dragfloat_realc, iw_text, iw_button, iw_tooltip, iw_intstepper, iw_radiobutton,&
       iw_icon_togglebutton, iw_table_column, iw_beginmenu, iw_periodicity_widget,&
       iw_push_iconrow_frame, iw_pop_iconrow_frame, iw_iconbutton_height, iw_separatortext
    use icons, only: icon_tex, icon_ui_atoms, icon_ui_bonds, icon_ui_labels, icon_ui_cell,&
       icon_ui_polyhedra, icon_ui_label_num, icon_ui_label_wyck, icon_ui_camera,&
       icon_ui_applyall, icon_ui_reset, icon_ui_draw, icon_ui_objects,&
       icon_ui_tools, icon_ui_newview, icon_ui_display, icon_ui_annotate
    use crystalmod, only: iperiod_vacthr
    use systems, only: sysc, sys, sys_init, nsys, ok_system, group_is_scf, group_master, main_scene,&
       cp_anchor_make, sys_ready, atprop_mesh_regions
    use gui_main, only: g, io, fontsize, lockbehavior, tree_select_updates_view,&
       ColorBlack, ColorWhite, ColorClearTransparent, show_tools_menu
    use tools_io, only: string
    class(window), intent(inout), target :: w

    integer :: i, k, nrep, is, istart, nchar
    logical :: onlysel
    type(ImVec2) :: szavail, sz0, sz1, szero, pos
    type(ImVec4) :: tintcol, bgcol
    character(kind=c_char,len=:), allocatable, target :: str1, str2
    character(len=:), allocatable, target :: msg
    character(len=:), allocatable :: whyr, whyc, whyk
    logical(c_bool) :: is_selected, lcombo
    logical :: hover, okmods, chbuild, chrender, goodsys, ldum, ok, ismol, isatom, isbond
    logical :: isuc, islabelsl, needpick, enabled, enabledr, ispoly, symenabled, istarget
    integer :: islabels
    character(len=10) :: labelprop ! the atomic property of the labels shown (label type labeltype_atprop)
    logical :: ch
    integer(c_int) :: flags, idum
    integer(c_int) :: newside, vside
    real(c_float) :: scal, rgba(4)
    real(c_float) :: rscale, tmpuv
    logical :: interacting, pickbonds, pickatoms, picklat
    integer :: pickmode
    real*8 :: time
    type(ImVec2) :: sz
    logical :: changedisplay(5) ! 1=atoms, 2=bonds, 3=labels, 4=cell, 5=polyhedra
    integer, allocatable :: imesh(:) ! the regions of the atomic properties that have a surface

    logical, save :: ttshown = .false. ! tooltip flag

    ! camera alignment axes: button label, axis argument for align_view_axis, and
    ! keybinding. The first three are crystallographic (offered for crystals
    ! only), the last three Cartesian (always offered).
    integer, parameter :: naxal = 6
    integer, parameter :: naxal_cryst = 3
    character(len=1,kind=c_char), parameter :: axal_label(naxal) = (/"a","b","c","x","y","z"/)
    character(len=16), parameter :: axal_kind(naxal) = (/"crystallographic","crystallographic",&
       "crystallographic","Cartesian       ","Cartesian       ","Cartesian       "/)
    integer, parameter :: axal_arg(naxal) = (/1,2,3,-1,-2,-3/)
    integer, parameter :: axal_bind(naxal) = (/BIND_VIEW_ALIGN_A_AXIS,BIND_VIEW_ALIGN_B_AXIS,&
       BIND_VIEW_ALIGN_C_AXIS,BIND_VIEW_ALIGN_X_AXIS,BIND_VIEW_ALIGN_Y_AXIS,BIND_VIEW_ALIGN_Z_AXIS/)

    ! coordinate this with objects (representation) menu in scenes module
    integer(c_int), parameter :: ic_closebutton = 0
    integer(c_int), parameter :: ic_viewbutton = 1
    integer(c_int), parameter :: ic_name = 2
    integer(c_int), parameter :: ic_type = 3
    integer(c_int), parameter :: ic_editbutton = 4

    ! initialize
    time = glfwGetTime()
    szero%x = 0
    szero%y = 0
    chrender = .false.
    chbuild = .false.
    if (w%firstpass) then
       w%mousepos_lastpick%x = 0._c_float
       w%mousepos_lastpick%y = 0._c_float
       call viewmode_to_navigate(w)
    end if

    !! update the tree based on time signals between dependent windows
    ! track the tree system if this is the main view and the option is active
    if (w%timelast_assign < win(iwin_tree)%timelast_assign .and.&
       w%ismain .and. tree_select_updates_view) then
       call w%select_view(win(iwin_tree)%isys)
    end if

    ! whether this is the view the view keybindings act upon: the focused
    ! view (or the one driven by a focused builder/dynamics window), else
    ! the main view. Without this, one keypress would hit every open view.
    istarget = (w%id == view_target_window())

    ! whether the selected view system is a good system, and associate the
    ! scene. Another system loaded into the slot of the one the view showed
    ! is a change of system, as if selected (the first time, the view only
    ! records the system it shows)
    goodsys = ok_system(w%isys,sys_init)
    if (goodsys) then
       if (w%isys_uid == 0) then
          w%isys_uid = sysc(w%isys)%uid
       elseif (w%isys_uid /= sysc(w%isys)%uid) then
          call w%select_view(w%isys)
       end if
       ! a molecule has no reciprocal space
       if (w%kspace .and. sys(w%isys)%c%ismolecule) call w%view_set_kspace(.false.)
    end if
    if (goodsys) then
       if (w%ismain) then
          w%sc => main_scene(w%isys,w%kspace)
       else
          if (.not.associated(w%sc)) allocate(w%sc)
          if (w%sc%isinit == 0) call w%sc%init(w%isys,merge(space_recip,space_real,w%kspace))
       end if
    else
       if (w%ismain) then
          nullify(w%sc)
       else
          if (associated(w%sc)) then
             call w%sc%end()
             deallocate(w%sc)
          end if
          if (associated(w%scother)) then
             call w%scother%end()
             deallocate(w%scother)
          end if
          w%forcerender = .true.
       end if
    end if

    ! switch between the real- and reciprocal-space scenes (crystals)
    if (goodsys .and. istarget) then
       if (.not.sys(w%isys)%c%ismolecule .and. is_bind_event(BIND_VIEW_TOGGLE_KSPACE)) &
          call w%view_set_kspace(.not.w%kspace)
    end if

    ! flags for shortcuts
    isatom = .false.
    isbond = .false.
    islabels = -1
    labelprop = ""
    islabelsl = .false.
    isuc = .false.
    ispoly = .false.
    if (associated(w%sc)) then
       do i = 1, w%sc%nrep
          if (w%sc%rep(i)%isinit) then
             if (.not.w%sc%rep(i)%shown) cycle
             if (w%sc%rep(i)%type == reptype_atoms) then
                isatom = .true.
             elseif (w%sc%rep(i)%type == reptype_bonds) then
                isbond = .true.
             elseif (w%sc%rep(i)%type == reptype_polyhedra) then
                ispoly = .true.
             elseif (w%sc%rep(i)%type == reptype_labels) then
                islabels = w%sc%rep(i)%labels%type
                labelprop = w%sc%rep(i)%labels%apname
             elseif (w%sc%rep(i)%type == reptype_unitcell) then
                isuc = .true.
             end if
          end if
       end do
       if (islabels >= 0) islabelsl = .true.
    end if

    ! process shortcut display bindings (real-space objects)
    if (associated(w%sc) .and. istarget .and. .not.w%kspace) then
       changedisplay = .false.
       if (is_bind_event(BIND_VIEW_TOGGLE_ATOMS)) then
          changedisplay(1) = .true.
          isatom = .not.isatom
       end if
       if (is_bind_event(BIND_VIEW_TOGGLE_BONDS)) then
          changedisplay(2) = .true.
          isbond = .not.isbond
       end if
       if (is_bind_event(BIND_VIEW_CYCLE_LABELS)) then
          changedisplay(3) = .true.
          call cycle_labels()
       end if
       if (is_bind_event(BIND_VIEW_TOGGLE_CELL)) then
          changedisplay(4) = .true.
          isuc = .not.isuc
       end if
       if (is_bind_event(BIND_VIEW_TOGGLE_POLYHEDRA)) then
          changedisplay(5) = .true.
          ispoly = .not.ispoly
       end if
       if (is_bind_event(BIND_RECALC_BONDS)) &
          call sysc(w%isys)%rebond()
       if (is_bind_event(BIND_VIEW_TOGGLE_ANNOTATE)) &
          call annot_toggle(w)
       if (any(changedisplay)) then
          call apply_displayflags(atoms=changedisplay(1),bonds=changedisplay(2),&
             labels=changedisplay(3),cell=changedisplay(4),poly=changedisplay(5))
          chbuild = .true.
          call note_undo("Show/hide objects",.false.)
       end if
    end if

    ! toolbar: the annotation row button, and the display toggles (atoms,
    ! bonds, labels, cell, polyhedra)
    enabled = associated(w%sc)
    ismol = .false.
    if (goodsys) ismol = sys(w%isys)%c%ismolecule

    ! toolbar: annotation row button, first, which shows the row of tools
    ! that draw and edit the 2D and 3D shapes, texts, measurements and axes
    ! the real-space toggles act on the objects of the structure, which a
    ! reciprocal-space scene does not have
    enabledr = enabled .and. .not.w%kspace
    ! the reasons a button of the toolbar is disabled, if it needs a
    ! scene in real space (whyr) and of a crystal (whyc), or the scene
    ! of a crystal (whyk)
    whyr = why_if(enabled,why_noreal,why_noscene)
    whyk = why_if(enabled,why_nocrys,why_noscene)
    whyc = why_if(enabled .and. ismol,why_nocrys,whyr)
    ldum = w%annot%shown
    if (iw_icon_togglebutton("annotbutton",icon_tex(icon_ui_annotate),"An",ldum,&
       disabled=.not.enabledr)) call annot_toggle(w)
    call iw_tooltip("Show or hide the annotation toolbar, with the tools that draw 2D and 3D &
       &shapes, texts, measurements, and axes in the view (" //&
       trim(get_bind_keyname(BIND_VIEW_TOGGLE_ANNOTATE)) // ")",ttshown,why=whyr)
    call igSameLine(0._c_float,-1._c_float)
    call igSeparatorEx(ImGuiSeparatorFlags_Vertical)

    if (iw_icon_togglebutton("atomstoggle",icon_tex(icon_ui_atoms),"At",isatom,disabled=.not.enabledr,&
       sameline=.true.,caption="Atoms")) then
       call apply_displayflags(atoms=.true.)
       chbuild = .true.
       call note_undo("Show/hide atoms")
    end if
    call iw_tooltip("Show or hide the atoms ("//&
       trim(get_bind_keyname(BIND_VIEW_TOGGLE_ATOMS)) // ").",ttshown,why=whyr)

    if (iw_icon_togglebutton("bondstoggle",icon_tex(icon_ui_bonds),"Bn",isbond,disabled=.not.enabledr,&
       sameline=.true.,caption="Bonds")) then
       call apply_displayflags(bonds=.true.)
       chbuild = .true.
       call note_undo("Show/hide bonds")
    end if
    call iw_tooltip("Show or hide the bonds ("//&
       trim(get_bind_keyname(BIND_VIEW_TOGGLE_BONDS)) // ").",ttshown,why=whyr)

    ! labels button: cycle through the label types, with an icon showing
    ! the current type (A = atom name, # = atom index, 4a = Wyckoff site).
    ! The widget's flip of islabelsl is irrelevant: cycle_labels recomputes it.
    idum = icon_ui_labels
    if (islabels == 2) then
       idum = icon_ui_label_num
    elseif (islabels == 8) then
       idum = icon_ui_label_wyck
    end if
    if (iw_icon_togglebutton("labelstoggle",icon_tex(idum),"Lb",islabelsl,disabled=.not.enabledr,&
       sameline=.true.,caption="Labels")) then
       call cycle_labels()
       call apply_displayflags(labels=.true.)
       chbuild = .true.
       call note_undo("Change labels")
    end if
    call iw_tooltip("Cycle the labels objects: none, atom name, atom index, Wyckoff site ("//&
       trim(get_bind_keyname(BIND_VIEW_CYCLE_LABELS)) // ").",ttshown,why=whyr)

    if (iw_icon_togglebutton("celltoggle",icon_tex(icon_ui_cell),"Cl",isuc,disabled=(.not.enabledr .or. ismol),&
       sameline=.true.,caption="Cell")) then
       call apply_displayflags(cell=.true.)
       chbuild = .true.
       call note_undo("Show/hide unit cell")
    end if
    call iw_tooltip("Show or hide the unit cell ("//&
       trim(get_bind_keyname(BIND_VIEW_TOGGLE_CELL)) // ").",ttshown,whendisabled=.true.,why=whyc)

    if (iw_icon_togglebutton("polytoggle",icon_tex(icon_ui_polyhedra),"Ph",ispoly,disabled=.not.enabledr,&
       sameline=.true.,caption="Poly")) then
       call apply_displayflags(poly=.true.)
       chbuild = .true.
       call note_undo("Show/hide polyhedra")
    end if
    call iw_tooltip("Show or hide the atomic polyhedra ("//&
       trim(get_bind_keyname(BIND_VIEW_TOGGLE_POLYHEDRA)) // ").",ttshown,why=whyr)

    ! toolbar: periodicity button with live a×b×c label
    if (associated(w%sc)) then
       msg = string(w%sc%disp%ncell(1)) // "×" // string(w%sc%disp%ncell(2)) // "×" //&
          string(w%sc%disp%ncell(3))
    else
       msg = "1×1×1"
    end if
    call igSameLine(0._c_float,2._c_float * g%Style%ItemSpacing%x)
    ! as tall as the icon buttons it sits between, or it would be a
    ! short frame in the middle of the row (popped before the popup
    ! below, which is not part of the toolbar row)
    call iw_push_iconrow_frame()
    ldum = iw_button(msg // "###viewperiodicity",disabled=(.not.enabledr .or. ismol),popupcontext=ok,&
       popupflags=ImGuiPopupFlags_MouseButtonLeft,caption="Cells")
    call iw_pop_iconrow_frame()
    call iw_tooltip("Number of unit cells displayed along the a, b, and c axes",ttshown,&
       whendisabled=.true.,why=whyc)
    if (ok) then
       if (associated(w%sc)) then
          if (iw_periodicity_widget(w%sc%disp%ncell,ttshown)) then
             chbuild = .true.
             call note_undo("Change number of cells")
          end if

          ! make the displayed supercell the new unit cell
          if (iw_button("Transform to Supercell##periodicity",danger=.true.,&
             disabled=.not.can_transform_supercell())) &
             call transform_to_supercell()
          call iw_tooltip("Apply the displayed periodicity as a cell transformation, so the "//&
             "supercell on screen becomes the new unit cell ("//&
             trim(get_bind_keyname(BIND_VIEW_TRANSFORM_SUPERCELL))//")",ttshown,&
             why="the view shows a single cell")
          if (len_trim(w%errmsg) > 0) &
             call iw_text(w%errmsg,danger=.true.,wrap=.true.)
       end if
       call igEndPopup()
    end if

    ! toolbar: switch between the real-space and the reciprocal-space
    ! scenes of the system
    ldum = w%kspace
    if (iw_icon_togglebutton("kspacetoggle",0_c_int,"k",ldum,disabled=(.not.enabled .or. ismol),&
       sameline=.true.,caption="k-space")) call w%view_set_kspace(.not.w%kspace)
    call iw_tooltip("Switch between the real-space and the reciprocal-space objects of &
       &this crystal (" // trim(get_bind_keyname(BIND_VIEW_TOGGLE_KSPACE)) // ")",ttshown,&
       whendisabled=.true.,why=whyk)

    ! toolbar: camera button, with the projection, camera position, and
    ! camera lock controls in a popup
    call igSameLine(0._c_float,2._c_float * g%Style%ItemSpacing%x)
    ldum = iw_icon_togglebutton("camerabutton",icon_tex(icon_ui_camera),"Cam",&
       disabled=.not.enabled,popupcontext=ok,popupflags=ImGuiPopupFlags_MouseButtonLeft,caption="Camera")
    call iw_tooltip("Change the camera and scene settings",ttshown,why=why_noscene)
    if (ok) then
       if (associated(w%sc)) then
          ! projection mode
          call iw_separatortext("Projection")
          if (iw_radiobutton("Orthographic##projortho",bool=w%sc%isortho,boolval=.true.)) then
             call w%sc%update_projection_matrix()
             chrender = .true.
          end if
          call iw_tooltip("Parallel projection, with no perspective distortion",ttshown)
          if (iw_radiobutton("Perspective##projpersp",bool=w%sc%isortho,boolval=.false.,sameline=.true.)) then
             call w%sc%update_projection_matrix()
             chrender = .true.
          end if
          call iw_tooltip("Perspective projection, with distant objects appearing smaller",ttshown)

          ! camera position: align view axis
          call iw_separatortext("Camera position")
          istart = 1
          if (sys(w%isys)%c%ismolecule) istart = naxal_cryst + 1 ! molecules: Cartesian axes only
          do i = istart, naxal
             if (iw_button(axal_label(i),sameline=(i > istart))) then
                call w%sc%align_view_axis(axal_arg(i))
                chrender = .true.
             end if
             call iw_tooltip("Align the camera along the " // trim(axal_kind(i)) // " " // axal_label(i) //&
                " axis (" // trim(get_bind_keyname(axal_bind(i))) // ").",ttshown)
          end do
          call iw_text("Reset distance",alignframe=.true.)
          ch = iw_dragfloat_realc("##resetdistance",x1=w%sc%camresetdist,speed=0.01_c_float,&
             min=0.1_c_float,max=8.0_c_float,decimal=2,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
          if (ch) chrender = .true. ! constant-size labels and the gizmo depend on camresetdist
          call iw_tooltip("Ratio controlling distance from object when resetting camera",ttshown)

          ! camera lock: share the camera position and orientation between
          ! systems (only meaningful in the main view, which is the one that
          ! follows the tree selection)
          if (w%ismain) then
             call iw_separatortext("Camera lock")
             if (iw_radiobutton("Lock all##camlock",int=lockbehavior,intval=2_c_int)) then
                do k = 1, nsys
                   sysc(k)%sc%lockedcam = -1
                end do
             end if
             call iw_tooltip("Use the same camera position for all loaded systems",ttshown)

             if (iw_radiobutton("SCF only##camlock",int=lockbehavior,intval=1_c_int,sameline=.true.)) then
                do k = 1, nsys
                   ! only the steps of one calculation share a camera; a group
                   ! of unrelated systems does not
                   if (group_is_scf(k)) then
                      sysc(k)%sc%lockedcam = sysc(group_master(k))%uid
                   else
                      sysc(k)%sc%lockedcam = 0
                   end if
                end do
             end if
             call iw_tooltip("Use the same camera position for all SCF iterations of the same system",ttshown)

             if (iw_radiobutton("Unlock all##camlock",int=lockbehavior,intval=0_c_int,sameline=.true.)) then
                do k = 1, nsys
                   sysc(k)%sc%lockedcam = 0
                end do
             end if
             call iw_tooltip("No systems share the same camera position",ttshown)
          end if

          ! background color
          call iw_separatortext("Background")
          call iw_text("Color",alignframe=.true.)
          if (iw_coloredit("##bgcolor",rgb=w%sc%bgcolor,sameline=.true.)) then
             chrender = .true.
             call note_undo("Change background color")
          end if
          call iw_tooltip("Change the background color of the scene",ttshown)
       end if
       call igEndPopup()
    end if

    ! toolbar: apply the settings of this scene to all systems
    if (iw_icon_togglebutton("applyallbutton",icon_tex(icon_ui_applyall),"Ap",&
       disabled=.not.enabledr,sameline=.true.,danger=.true.,caption="All")) then
       ! only a multi-selection scopes
       onlysel = (tree_nselected() > 1)
       do i = 1, nsys
          if (onlysel .and. .not.sysc(i)%tselected) cycle
          if (sysc(i)%status == sys_init .and. i /= w%isys) then
             ! the objects before, for the undo history of that system (its
             ! scene is not in a main view, which would save them)
             call sysc(i)%undo_frame_begin(.false.)
             ! which kinds of objects are shown (atoms, bonds, labels,
             ! polyhedra, unit cell)
             call apply_kinds(sysc(i)%sc,i,.true.,.true.,.true.,.true.,.true.)
             ! rest
             ! the Display settings between crystals (the Show masks are
             ! sized for each system)
             if (.not.sys(w%isys)%c%ismolecule.and..not.sys(i)%c%ismolecule) &
                call sysc(i)%sc%disp%copy_settings(w%sc%disp)
             sysc(i)%sc%bgcolor = w%sc%bgcolor
             sysc(i)%sc%camresetdist = w%sc%camresetdist
             sysc(i)%sc%isortho = w%sc%isortho
             if (sysc(i)%sc%iscaminit) call sysc(i)%sc%update_projection_matrix()
             ! only an initialized system: the initialization thread may be
             ! setting up the scene of any other
             call sysc(i)%sc%build_lists()
             call sysc(i)%sc%undo_note("Apply settings of " // trim(sysc(w%isys)%seed%name),.false.)
          end if
       end do
    end if
    call iw_tooltip("Apply the settings of this scene to the systems selected in the&
       & tree, or to all systems if fewer than two are selected",ttshown,why=whyr)

    ! toolbar: reset this scene to the default settings
    if (iw_icon_togglebutton("resetscenebutton",icon_tex(icon_ui_reset),"Rs",&
       disabled=.not.enabled,sameline=.true.,danger=.true.,caption="Reset")) then
       call w%sc%init(w%isys)
       chbuild = .true.
    end if
    call iw_tooltip("Reset this scene to the default settings",ttshown,why=why_noscene)

    ! toolbar: display selection button, opens the window that chooses the
    ! part of the system the objects of this view are drawn over
    call igSameLine(0._c_float,-1._c_float)
    call igSeparatorEx(ImGuiSeparatorFlags_Vertical)
    if (iw_icon_togglebutton("displaybutton",icon_tex(icon_ui_display),"Ds",&
       disabled=.not.enabledr,sameline=.true.,caption="Show")) &
       idum = stack_create_window(wintype_display,.true.,idparent=w%id,orraise=-1)
    call iw_tooltip("Select the part of the system displayed in this view",ttshown,why=whyr)

    ! toolbar: draw button, with a popup for adding new objects to the view
    ldum = iw_icon_togglebutton("drawbutton",icon_tex(icon_ui_draw),"Dw",sameline=.true.,&
       disabled=.not.enabled,popupcontext=ok,popupflags=ImGuiPopupFlags_MouseButtonLeft,caption="Draw")
    call iw_tooltip("Add a new object to the view",ttshown,why=why_noscene)
    if (ok .and. w%kspace) then
       ! the reciprocal-space objects
       if (associated(w%sc)) then
          if (iw_menuitem("Brillouin Zone")) &
             call w%add_rep_and_edit(reptype_bz,repflavor_bz)
          call iw_tooltip("The first Brillouin zone: the Wigner-Seitz cell of the reciprocal lattice",ttshown)
          if (iw_menuitem("Lattice Vectors")) &
             call w%add_rep_and_edit(reptype_reclat,repflavor_reclat)
          call iw_tooltip("Spheres at the reciprocal lattice points",ttshown)
          if (iw_menuitem("Reciprocal Cell")) &
             call w%add_rep_and_edit(reptype_reccell,repflavor_reccell)
          call iw_tooltip("The cell spanned by the reciprocal lattice vectors a*, b*, c*",ttshown)
          if (iw_menuitem("Reciprocal Axes")) &
             call w%add_rep_and_edit(reptype_recaxes,repflavor_recaxes)
          call iw_tooltip("The directions of the reciprocal lattice vectors a*, b*, c*, in a corner of &
             &the view",ttshown)

          ! the k-point objects
          call igSeparator()

          if (iw_menuitem("Special Points")) &
             call w%add_rep_and_edit(reptype_skpoints,repflavor_skpoints)
          call iw_tooltip("Spheres and labels at the special k-points of the Brillouin zone (Hinuma et al.)",ttshown)
          if (iw_menuitem("K-Path")) &
             call w%add_rep_and_edit(reptype_kpath,repflavor_kpath)
          call iw_tooltip("A path through k-points for a band structure calculation, starting from the &
             &suggested path of the Brillouin zone; the points are added by clicking them",ttshown)
       end if
       call igEndPopup()
    elseif (ok) then
       if (associated(w%sc)) then
          ! styles: whole looks for the structure, replacing the atoms and
          ! bonds objects in one go
          if (iw_beginmenu("Styles",emphasis=.true.)) then
             if (iw_menuitem("Ball and Stick")) then
                call w%sc%set_style(repstyle_ballandstick)
                call note_undo("Apply style: ball and stick")
             end if
             call iw_tooltip("Atoms as balls with covalent radii, bonds as sticks of a single color",&
                ttshown)

             if (iw_menuitem("Licorice")) then
                call w%sc%set_style(repstyle_licorice)
                call note_undo("Apply style: licorice")
             end if
             call iw_tooltip("Atoms and bonds with the same radius, colored by the atoms",ttshown)

             if (iw_menuitem("Sticks")) then
                call w%sc%set_style(repstyle_sticks)
                call note_undo("Apply style: sticks")
             end if
             call iw_tooltip("Bonds only, as sticks colored by the two atoms they join",ttshown)

             call igEndMenu()
          end if
          call iw_tooltip("Give the structure one of the predefined looks",ttshown)

          call igSeparator()

          if (iw_menuitem("Atoms")) &
             call w%add_rep_and_edit(reptype_atoms,repflavor_atoms_basic)
          call iw_tooltip("Draw the atoms as balls, with covalent radii",ttshown)

          ! bonds submenu
          if (iw_beginmenu("Bonds")) then
             if (iw_menuitem("Bonds")) &
                call w%add_rep_and_edit(reptype_bonds,repflavor_bonds_basic)
             call iw_tooltip("Draw the bonds as sticks of a single color",ttshown)

             if (iw_menuitem("Van der Waals Contacts")) &
                call w%add_rep_and_edit(reptype_bonds,repflavor_bonds_vdwcontacts)
             call iw_tooltip("Display contacts between nonbonded atoms closer than the sum &
                &of their van der Waals radii",ttshown)

             if (iw_menuitem("Hydrogen Bonds")) &
                call w%add_rep_and_edit(reptype_bonds,repflavor_bonds_hbonds)
             call iw_tooltip("Display contacts between hydrogen bonded atoms",ttshown)

             call igEndMenu()
          end if
          call iw_tooltip("Add an object drawing bonds or contacts between the atoms",ttshown)

          if (iw_menuitem("Labels")) &
             call w%add_rep_and_edit(reptype_labels,repflavor_labels_basic)
          call iw_tooltip("Draw labels on the atoms",ttshown)

          if (iw_menuitem("Coordination Polyhedra")) &
             call w%add_rep_and_edit(reptype_polyhedra,repflavor_polyhedra_basic)
          call iw_tooltip("Draw coordination polyhedra around the center atoms",ttshown)

          ! the rest of the objects, grouped by type
          call igSeparator()

          ! cell and symmetry submenu
          if (iw_beginmenu("Cell and Symmetry")) then
             if (.not.sys(w%isys)%c%ismolecule) then
                if (iw_menuitem("Unit Cell")) &
                   call w%add_rep_and_edit(reptype_unitcell,repflavor_unitcell_basic)
                call iw_tooltip("Display the unit cell",ttshown)

                if (iw_menuitem("Wigner-Seitz Cell")) &
                   call w%add_rep_and_edit(reptype_wscell,repflavor_wscell)
                call iw_tooltip("Display the Wigner-Seitz cell of the lattice",ttshown)

                if (iw_menuitem("Lattice Vectors")) &
                   call w%add_rep_and_edit(reptype_latvec,repflavor_latvec)
                call iw_tooltip("Draw a sphere at each lattice point",ttshown)
             end if

             ! symmetry available for crystals (always) or molecules with a point group
             symenabled = .true.
             if (sys(w%isys)%c%ismolecule) symenabled = sys(w%isys)%c%pg%avail
             if (iw_menuitem("Symmetry Elements",enabled=symenabled)) &
                call w%add_rep_and_edit(reptype_symelem,repflavor_symelem)
             call iw_tooltip("Display symmetry elements",ttshown,&
                why="the point group of the molecule is not available")

             call igEndMenu()
          end if

          ! another system drawn in this view
          ldum = .false.
          do i = 1, nsys
             ldum = (i /= w%isys .and. ok_system(i,sys_ready))
             if (ldum) exit
          end do
          if (iw_menuitem("Other System",enabled=ldum)) &
             call w%add_rep_and_edit(reptype_guest,repflavor_guest)
          call iw_tooltip("Draw another loaded system in this view, in its own coordinates or as placed&
             & by the Compare Structures window",ttshown,why="no other system is loaded")

          ! fields submenu
          if (iw_beginmenu("Fields")) then
             if (iw_menuitem("Isosurface")) &
                call w%add_rep_and_edit(reptype_isosurface,repflavor_isosurface)
             call iw_tooltip("Display an isosurface of a scalar field",ttshown)

             if (iw_menuitem("Plane Map")) &
                call w%add_rep_and_edit(reptype_slice,repflavor_slice)
             call iw_tooltip("Display the values of a scalar field on a plane as colors and&
                & contour lines",ttshown)

             if (iw_menuitem("Critical Points")) &
                call w%add_rep_and_edit(reptype_cps,repflavor_cps)
             call iw_tooltip("Display the critical points of a scalar field",ttshown)

             if (iw_menuitem("Gradient Paths")) &
                call w%add_rep_and_edit(reptype_gpaths,repflavor_gpaths)
             call iw_tooltip("Display the bond paths of a scalar field",ttshown)

             call atprop_mesh_regions(w%isys,imesh)
             if (iw_menuitem("Basin Surface",enabled=(size(imesh) > 0))) &
                call w%add_rep_and_edit(reptype_surface,repflavor_surface)
             call iw_tooltip("Display the surface of an atomic basin calculated by bisection (Tools >&
                & Integration > Atomic Properties...)",ttshown,&
                why="no atomic basin has been calculated by bisection")

             call igEndMenu()
          end if

          ! annotations submenu: the texts, measurements and shapes made
          ! with the annotation toolbar
          if (iw_beginmenu("Annotations")) then
             if (iw_menuitem("Text")) &
                call annot_draw_menu(w,reptype_text)
             call iw_tooltip("Add text annotations to the view, placed with the annotation toolbar",&
                ttshown)

             if (iw_menuitem("Measurements")) &
                call annot_draw_menu(w,reptype_measure)
             call iw_tooltip("Measure and display distances, angles, and dihedrals, picked with &
                &the annotation toolbar",ttshown)

             if (iw_menuitem("3D Shapes")) &
                call annot_draw_menu(w,reptype_shapes)
             call iw_tooltip("Add 3D shapes (spheres, boxes, arrows, cones, cylinders) to the scene, &
                &drawn with the annotation toolbar; they move with the structure",ttshown)

             if (iw_menuitem("2D Drawing")) &
                call annot_draw_menu(w,reptype_planar)
             call iw_tooltip("Draw 2D shapes (ellipses, rectangles, polygons, lines, arrows, freehand) &
                &on the screen with the annotation toolbar; they stay fixed when the camera moves",ttshown)

             call igEndMenu()
          end if

          ! guides submenu: the axes and the boxes in the corners of the view
          if (iw_beginmenu("Guides")) then
             if (iw_menuitem("Axes")) &
                call w%add_rep_and_edit(reptype_axes,annot_flavor(reptype_axes))
             call iw_tooltip("Display the cartesian (lab-frame) x/y/z axes; the editor's toolbar &
                &drags them into place",ttshown)

             if (iw_menuitem("Legend")) &
                call w%add_rep_and_edit(reptype_legend,repflavor_legend)
             call iw_tooltip("Show a legend with the color of each atomic species in a corner of the view",&
                ttshown)

             if (iw_menuitem("Scale Bar")) &
                call w%add_rep_and_edit(reptype_scalebar,repflavor_scalebar)
             call iw_tooltip("Show a scale bar of a given length in a corner of the view; it follows the zoom",&
                ttshown)

             if (iw_menuitem("Color Bar")) &
                call w%add_rep_and_edit(reptype_colorbar,repflavor_colorbar)
             call iw_tooltip("Show the colormap of an isosurface colored by a field or an expression, &
                &with its values, in a corner of the view",ttshown)

             call igEndMenu()
          end if
       end if
       call igEndPopup()
    end if

    ! toolbar: objects list button, with the list of objects in a popup
    ldum = iw_icon_togglebutton("objectsbutton",icon_tex(icon_ui_objects),"Ob",&
       disabled=.not.enabled,sameline=.true.,popupcontext=ok,popupflags=ImGuiPopupFlags_MouseButtonLeft,caption="Objects")
    call iw_tooltip("Remove and modify the objects in the view",ttshown,why=why_noscene)
    if (ok) then
       if (associated(w%sc)) then
          call iw_separatortext("Objects")

          ! set table style
          sz%x = 3._c_float
          sz%y = 1._c_float
          call igPushStyleVar_Vec2(ImGuiStyleVar_FramePadding,sz)
          sz%x = 8._c_float
          sz%y = 5._c_float
          call igPushStyleVar_Vec2(ImGuiStyleVar_ItemSpacing,sz)
          sz%x = 2._c_float
          sz%y = 2._c_float
          call igPushStyleVar_Vec2(ImGuiStyleVar_CellPadding,sz)

          ! the objects table
          str2 = "Objects##0,0" // c_null_char
          flags = ImGuiTableFlags_NoSavedSettings
          flags = ior(flags,ImGuiTableFlags_RowBg)
          flags = ior(flags,ImGuiTableFlags_Borders)
          flags = ior(flags,ImGuiTableFlags_SizingFixedFit)
          sz0%x = 0
          nrep = count(w%sc%rep(1:w%sc%nrep)%isinit)
          nrep = min(nrep,10)
          sz0%y = iw_calcheight(nrep,0,.true.)
          if (igBeginTable(c_loc(str2),5,flags,sz0,0._c_float)) then
             call iw_table_column("##1closebutton",id=ic_closebutton,width=max(4._c_float, fontsize%y + 2._c_float))

             call iw_table_column("##1viewbutton",id=ic_viewbutton)

             call iw_table_column("Name##1name",id=ic_name,flags=ImGuiTableColumnFlags_WidthStretch)

             call iw_table_column("Type##1type",id=ic_type)

             call iw_table_column("##1editbutton",id=ic_editbutton,width=iw_calcwidth(4,1))

             ! draw the header
             call iw_table_headers_row(autofit=.true.)

             if (w%sc%representation_menu(w%id)) chbuild = .true.

             call igEndTable()
          end if
          call igPopStyleVar(3_c_int)
       end if
       call igEndPopup()
    end if

    ! toolbar: tools button
    ldum = iw_icon_togglebutton("toolsbutton",icon_tex(icon_ui_tools),"Tl",&
       disabled=.not.enabled,sameline=.true.,popupcontext=ok,popupflags=ImGuiPopupFlags_MouseButtonLeft,caption="Tools")
    call iw_tooltip("Show various tools operating on the view of this system",ttshown,why=why_noscene)
    if (ok) then
       call show_tools_menu(w%isys,w%id,ttshown)
       call igEndPopup()
    end if

    ! toolbar: new alternate view button
    if (iw_icon_togglebutton("newviewbutton",icon_tex(icon_ui_newview),"Nw",&
       disabled=.not.enabled,sameline=.true.,caption="View")) then
       idum = stack_create_window(wintype_view,.true.,purpose=wpurp_view_alternate)
       win(idum)%sc = w%sc
       win(idum)%kspace = w%kspace
       ! the value copy aliased the source scene's GL handles; detach so the new
       ! view lazily builds its own instance buffers
       call win(idum)%sc%gl%detach()
       ! the points selected and under the mouse in a k-path editor of
       ! this view are highlighted in this view only (the copy came
       ! with the draw lists, so they are built again)
       do i = 1, win(idum)%sc%nrep
          if (win(idum)%sc%rep(i)%kpath%isel == 0 .and. win(idum)%sc%rep(i)%kpath%ihover == 0) cycle
          win(idum)%sc%rep(i)%kpath%isel = 0
          win(idum)%sc%rep(i)%kpath%ihover = 0
          win(idum)%sc%forcebuildlists = .true.
       end do
       win(idum)%isys = w%isys
       call win(idum)%sc%reset_animation()
    end if
    call iw_tooltip("Create a new view for the current scene",ttshown,why=why_noscene)

    ! the selected system combo, at the end of the toolbar row: the
    ! system number and its name, shortened to fit a short width that
    ! shrinks to the room left in the row (the popup widens to the full
    ! names, and the tooltip gives the full name and file). It goes on
    ! its own line only if the row has no room for a minimal one. The
    ! arrow button is square, as wide as the icon-row frame is tall.
    call igSameLine(0._c_float,-1._c_float)
    call igGetContentRegionAvail(szavail)
    nchar = syscombo_nchar
    do while (nchar > syscombo_nchar_min .and. iw_calcwidth(nchar,1) + iw_iconbutton_height() > szavail%x)
       nchar = nchar - 1
    end do
    if (iw_calcwidth(nchar,1) + iw_iconbutton_height() > szavail%x) then
       call igNewLine()
       nchar = syscombo_nchar
    end if
    call igSetNextItemWidth(iw_calcwidth(nchar,1) + iw_iconbutton_height())
    str2 = "" // c_null_char
    msg = ""
    if (goodsys) then
       msg = string(w%isys) // ": " // trim(sysc(w%isys)%seed%name)
       if (len(msg) > nchar) then
          str2 = msg(1:nchar-3) // "..." // c_null_char
       else
          str2 = msg // c_null_char
       end if
       if (allocated(sysc(w%isys)%fullname)) then
          if (len_trim(sysc(w%isys)%fullname) > 0) msg = msg // " (" // trim(sysc(w%isys)%fullname) // ")"
       end if
    end if
    str1 = "##systemcombo" // c_null_char
    ! as tall as the icon buttons it shares the toolbar with
    call iw_push_iconrow_frame()
    lcombo = igBeginCombo(c_loc(str1),c_loc(str2),ImGuiComboFlags_None)
    call iw_pop_iconrow_frame()
    if (lcombo) then
       do i = 1, nsys
          if (sysc(i)%status == sys_init) then
             is_selected = (w%isys == i)
             str2 = string(i) // ": " // trim(sysc(i)%seed%name) // c_null_char
             if (igSelectable_Bool(c_loc(str2),is_selected,ImGuiSelectableFlags_None,szero)) &
                call w%select_view(i)
             if (is_selected) &
                call igSetItemDefaultFocus()
          end if
       end do
       call igEndCombo()
    end if
    if (len_trim(msg) > 0) then
       call iw_tooltip("Choose the system displayed: " // msg,ttshown)
    else
       call iw_tooltip("Choose the system displayed",ttshown)
    end if

    ! the annotation row, under the toolbar
    call draw_annot_row(w,ttshown)

    ! update the draw lists and render
    if (associated(w%sc)) then
       ! rebuild when the system changed, or when fields were loaded,
       ! removed or copied (the field set generation, bumped by the core)
       if (w%sc%fieldgen_built /= sys(w%isys)%fieldgen) w%sc%forcebuildlists = .true.
       ! (or when a system drawn in this scene as a guest changed)
       if (w%sc%guests_stale()) w%sc%forcebuildlists = .true.
       if (w%sc%timelastbuild < sysc(w%isys)%timelastchange_buildlists) then
          w%sc%forcebuildlists = .true.
          ! during interactive dynamics the geometry changes every frame but the
          ! atom identities are stable, so keep the pick index (else grabbing an
          ! atom would be impossible)
          if (.not.sysc(w%isys)%md_run) w%mousepos_idx = 0
          ! the CP list may have changed: forget the CP under the
          ! cursor, and the one captured by a pick press
          w%mousepos_cp = 0
          w%measure_pend_cp = 0
          w%mousepos_lat = 0
          w%measure_pend_lat = 0
          w%mousepos_kp = 0
          w%measure_pend_kp = 0
          w%mousepos_anchor = w%mousepos_idx
       end if
       if (chbuild) w%sc%forcebuildlists = .true.
       if (chrender .or. w%sc%forcebuildlists .or. w%sc%timelastrender < sysc(w%isys)%timelastchange_render) &
          w%forcerender = .true.

       ! continuous render if animation is active
       if (w%sc%ifreq_selected > 0.and.w%sc%iqpt_selected > 0.and.sys(w%isys)%c%vib%hasvibs.and.&
          w%sc%animation > 0) &
          w%forcerender = .true.
    end if

    ! get the remaining size for the texture
    call igGetContentRegionAvail(szavail)
    szavail%y = szavail%y - igGetTextLineHeightWithSpacing() - g%Style%WindowPadding%y

    ! resize the render texture to the window (snapped to a bucket and capped),
    ! so the still image stays sharp without pixelation on large windows. Only
    ! reallocate when the bucketed side changes, to avoid churn during resize.
    newside = max(ceiling(max(szavail%x,szavail%y)),1)
    newside = ((newside + texture_side_bucket - 1) / texture_side_bucket) * texture_side_bucket
    newside = min(max(newside, min_texture_side), max_texture_side)
    if (newside /= w%FBOside) then
       call w%delete_texture_view()
       call w%create_texture_view(newside)
       w%forcerender = .true.
    end if

    ! Adaptive resolution: while the camera is being manipulated, render at a
    ! reduced (interactive) resolution to stay responsive on large windows.
    interacting = associated(w%sc) .and. (w%ilock /= ilock_no)
    if (interacting .neqv. w%lowresrender) w%forcerender = .true.
    ! bonds in the pick buffer: only drawn in the bond-picking modes (only
    ! the bonds) and for the object editing tools that place things on
    ! bonds (the bonds and the atoms), so a change needs a fresh pick render.
    pickbonds = vm_is_bondpick(w%viewmode) .or. objedit_bondpick(w)
    pickatoms = .not.vm_is_bondpick(w%viewmode)
    picklat = (w%viewmode == vm_pick_atom .and. w%vmdata%latonly)
    if (picklat) then
       pickmode = 3
    elseif (pickbonds) then
       pickmode = merge(2,1,pickatoms)
    else
       pickmode = 0
    end if
    if (.not.interacting .and. pickmode /= w%pickmode_last) w%forcerender = .true.
    if (interacting) then
       rscale = real(min(w%FBOside,interactive_texture_side),c_float) / real(w%FBOside,c_float)
    else
       rscale = 1._c_float
    end if

    ! draw the texture, largest region with the same shape as the available region
    ! that fits into the texture square
    scal = real(w%FBOside,c_float) / max(max(szavail%x,szavail%y),1._c_float)
    sz0%x = 0.5 * (real(w%FBOside,c_float) - szavail%x * scal) / real(w%FBOside,c_float)
    sz0%y = 0.5 * (real(w%FBOside,c_float) - szavail%y * scal) / real(w%FBOside,c_float)
    sz1%x = 1._c_float - sz0%x
    sz1%y = 1._c_float - sz0%y

    ! record the visible (cropped) region so the scene can place
    ! window-anchored objects (e.g. the axes gizmo) relative to it. This uses the
    ! unscaled crop (relative to the full square render). If the visible region
    ! changed and the scene has window-anchored objects, force a re-render so
    ! they track the new window geometry.
    if (associated(w%sc)) then
       if (w%sc%hasanchoredobj .and. &
          (abs(sz0%x - w%sc%viewuv0(1)) > 1e-6_c_float .or. abs(sz0%y - w%sc%viewuv0(2)) > 1e-6_c_float)) &
          w%forcerender = .true.
       w%sc%viewuv0 = (/sz0%x,sz0%y/)
    end if

    ! during interactive low-res rendering the scene is rasterized into the
    ! lower-left rscale-fraction of the texture, so sample only that sub-region.
    sz0%x = rscale * sz0%x
    sz0%y = rscale * sz0%y
    sz1%x = rscale * sz1%x
    sz1%y = rscale * sz1%y

    ! render the image to the texture, if requested
    if (w%forcerender) then
       ! viewport side: full texture, or the interactive sub-square (lower-left)
       vside = max(nint(rscale * w%FBOside),1)

       ! render to the draw framebuffer
       call glBindFramebuffer(GL_FRAMEBUFFER, w%FBO)
       call glViewport(0_c_int,0_c_int,vside,vside)
       if (associated(w%sc)) then
          call glClearColor(w%sc%bgcolor(1),w%sc%bgcolor(2),&
             w%sc%bgcolor(3),1._c_float)
       else
          call glClearColor(ColorClearTransparent(1),ColorClearTransparent(2),&
             ColorClearTransparent(3),ColorClearTransparent(4))
       end if
       call glClear(ior(GL_COLOR_BUFFER_BIT,GL_DEPTH_BUFFER_BIT))
       if (associated(w%sc)) call w%sc%render()
       call glBindFramebuffer(GL_FRAMEBUFFER, 0)

       ! render to the pick frame buffer. Skip this (heavy RGBA32F) pass while
       ! interacting: picking is only queried when the view is idle, and the
       ! mouse-to-texture mapping assumes the full-resolution pick buffer.
       if (.not.interacting) then
          call glBindFramebuffer(GL_FRAMEBUFFER, w%FBOpick)
          call glViewport(0_c_int,0_c_int,w%FBOside,w%FBOside)
          call glClearColor(ColorClearTransparent(1),ColorClearTransparent(2),&
             ColorClearTransparent(3),ColorClearTransparent(4))
          call glClear(ior(GL_COLOR_BUFFER_BIT,GL_DEPTH_BUFFER_BIT))
          if (associated(w%sc)) call w%sc%renderpick(pickbonds,atoms=pickatoms,latonly=picklat)
          call glBindFramebuffer(GL_FRAMEBUFFER, 0)
          ! only latch when the pass actually ran, so the buffer and the flag
          ! cannot disagree after a camera drag suppressed it
          w%pickmode_last = pickmode
       end if

       w%lowresrender = interacting
       w%forcerender = .false.
    end if

    ! border and tint for the image, draw the image, update the rectangle
    tintcol = ColorWhite
    bgcol = ColorBlack
    call igPushStyleColor_Vec4(ImGuiCol_Button,bgcol)
    call igPushStyleColor_Vec4(ImGuiCol_ButtonActive,bgcol)
    call igPushStyleColor_Vec4(ImGuiCol_ButtonHovered,bgcol)
    ! the render texture is a bottom-left-origin OpenGL FBO; flip the vertical
    ! UVs so the scene is presented right-side up. Without this the 3D geometry
    ! (and the Cartesian-axes gizmo) renders vertically mirrored / left-handed.
    tmpuv = sz0%y
    sz0%y = sz1%y
    sz1%y = tmpuv
    ! a click on the view while a text input elsewhere has the keyboard:
    ! take the keyboard back before the image is drawn, so that the click
    ! reaches the view (ImGui hovers no other item while one is active,
    ! and the input lets go only later in the frame)
    if (io%WantTextInput .and. any_mouse_clicked()) then
       if (igIsWindowHovered(ImGuiHoveredFlags_None) .and.&
          igIsMouseHoveringRect(w%v_rmin,w%v_rmax,.true._c_bool)) call igClearActiveID()
    end if
    str1 = "##imagebutton" // c_null_char
    ldum = igImageButtonEx(igGetID_Str(c_loc(str1)),int(w%FBOtex,c_intptr_t), szavail, sz0, sz1, szero, bgcol, tintcol)
    call igPopStyleColor(3)

    ! get view geometry and mouse position
    call igGetItemRectMin(w%v_rmin)
    call igGetItemRectMax(w%v_rmax)
    call igGetMousePos(pos)

    ! get hover and needpick
    hover = goodsys .and. w%ilock == ilock_no
    if (hover) hover = igIsItemHovered(ImGuiHoveredFlags_None)

    ! the mouse over the canvas, for the windows that follow it
    ! (view_hover_point)
    w%mousepos_hover = hover

    ! set view modes based on user's key presses. The mode modifiers are
    ! honored while this view holds a drag lock, while the canvas is the
    ! active item (a left press on it: ImGui then hovers no window, and
    ! the mode of the held key would drop before its drag starts) or
    ! over this view window (the canvas, its toolbar and the mode bar,
    ! so the bar shows the mode a held key gives; ChildWindows counts
    ! the open combo list and the toolbar popups, since the window
    ! itself has no children), and never while a text field is taking
    ! input, since otherwise typing with ctrl held would switch the mode.
    if (goodsys) then
       okmods = (w%ilock /= ilock_no)
       if (.not.okmods) okmods = igIsItemActive()
       if (.not.okmods) okmods = igIsWindowHovered(ior(ImGuiHoveredFlags_ChildWindows,&
          ImGuiHoveredFlags_AllowWhenBlockedByPopup))
       call w%viewmode_set_mode(okmods .and. .not.io%WantTextInput)
    end if
    needpick = hover .and. (abs(w%mousepos_lastpick%x-pos%x) > 1e-4.or.abs(w%mousepos_lastpick%y-pos%y) > 1e-4) .and.&
       (w%timelast_view_getpixel + pick_interval < time)
    needpick = needpick .or. w%viewmode_activate_picking(hover)
    ! during interactive dynamics, re-pick each throttle interval even if the
    ! cursor is still, so the atom under a stationary cursor stays selectable as
    ! it moves (needed for grab-and-drag)
    if (hover .and. w%isys >= 1 .and. w%isys <= nsys) needpick = needpick .or. &
       (sysc(w%isys)%md_run .and. (w%timelast_view_getpixel + pick_interval < time))

    ! get the ID of the atom or bond under mouse
    if (needpick) then
       w%mousepos_idx = 0
       w%mousepos_bidx = 0
       w%mousepos_cp = 0
       w%mousepos_lat = 0
       w%mousepos_kp = 0
       w%mousepos_anchor = 0
       w%mousepos_lastpick = pos
       call w%mousepos_to_texpos(pos)
       call w%getpixel(pos,rgba=rgba)

       ! the red channel holds the draw-list index; a 1 in the green channel
       ! marks it as a cylinder (bond) instead of a sphere (atom).
       w%mousepos_idx(1:4) = transfer(rgba,w%mousepos_idx(1:4))
       w%mousepos_idx(5) = w%mousepos_idx(1)
       if (rgba(2) > 0.5_c_float) then
          ! transform to the bond identity: two cell atoms and a lattice vector
          if (associated(w%sc) .and. w%mousepos_idx(1) > 0 .and. w%mousepos_idx(1) <= w%sc%obj%ncyl) then
             if (w%sc%obj%cyl(w%mousepos_idx(1))%bidx(1) > 0) &
                w%mousepos_bidx = w%sc%obj%cyl(w%mousepos_idx(1))%bidx
          end if
          w%mousepos_idx = 0
       elseif (associated(w%sc) .and. w%mousepos_idx(1) > 0 .and. w%mousepos_idx(1) <= w%sc%obj%nsph) then
          ! a critical point: its own identity, no atom under the mouse
          if (w%sc%obj%sph(w%mousepos_idx(1))%cpidx(1) > 0) then
             ! a pending rebuild means the spheres may index an older
             ! CP list: pick nothing until the lists are rebuilt
             if (.not.w%sc%forcebuildlists) then
                w%mousepos_cp = w%sc%obj%sph(w%mousepos_idx(1))%cpidx
                ! the measurement anchor of the critical point, and its sphere
                w%mousepos_anchor(1:4) = cp_anchor_make(w%isys,w%mousepos_cp(5),w%mousepos_cp(1),&
                   w%mousepos_cp(2:4))
                if (w%mousepos_anchor(1) /= 0) w%mousepos_anchor(5) = w%mousepos_idx(1)
             end if
             w%mousepos_idx = 0
          elseif (w%sc%obj%sph(w%mousepos_idx(1))%latidx(4) > 0) then
             ! a lattice point: its own identity, no atom under the mouse
             ! (nothing while a rebuild is pending, as for the CPs)
             if (.not.w%sc%forcebuildlists) w%mousepos_lat = w%sc%obj%sph(w%mousepos_idx(1))%latidx
             w%mousepos_idx = 0
          elseif (w%sc%obj%sph(w%mousepos_idx(1))%kpidx(1) > 0) then
             ! a special k-point: its own identity (the same rebuild rule)
             if (.not.w%sc%forcebuildlists) w%mousepos_kp = w%sc%obj%sph(w%mousepos_idx(1))%kpidx
             w%mousepos_idx = 0
          else
             ! transform to atom cell ID and lattice vector
             w%mousepos_idx(1:4) = w%sc%obj%sph(w%mousepos_idx(1))%idx
             w%mousepos_anchor = w%mousepos_idx
          end if
       else
          w%mousepos_idx = 0
       end if
       w%timelast_view_getpixel = time
    elseif (.not.hover) then
       w%mousepos_idx = 0
       w%mousepos_bidx = 0
       w%mousepos_cp = 0
       w%mousepos_lat = 0
       w%mousepos_kp = 0
       w%mousepos_anchor = 0
       ! forget where the last pick was taken: the cursor can leave the view
       ! and come back to the very same pixel, and the "has it moved" test
       ! above would then never fire, leaving the atom unidentified
       w%mousepos_lastpick%x = -huge(1._c_float)
       w%mousepos_lastpick%y = -huge(1._c_float)
    end if

    ! the viewmode display on the bar; it shows the atom under the
    ! cursor, which it reads from w%mousepos_idx (zeroed above when the
    ! view is not hovered)
    call w%viewmode_bar_display()

    ! the overlay at the mouse cursor: what the next click does here
    if (hover) &
       call w%draw_cursor_overlay(w%mousepos_anchor)

    ! Process mouse events
    call w%viewmode_process_events(hover)

    ! process keybindings
    !! increase and decrease the number of cells shown
    if (associated(w%sc)) then
       if (istarget) then
          if (.not.sys(w%isys)%c%ismolecule .and. .not.w%kspace) then
             if (is_bind_event(BIND_VIEW_INC_NCELL)) then
                do i = 1, 3
                   if (sys(w%isys)%c%vaclength(i) < iperiod_vacthr) &
                      w%sc%disp%ncell(i) = w%sc%disp%ncell(i) + 1
                end do
                w%sc%forcebuildlists = .true.
                call note_undo("Change number of cells",.false.)
             elseif (is_bind_event(BIND_VIEW_DEC_NCELL)) then
                do i = 1, 3
                   if (sys(w%isys)%c%vaclength(i) < iperiod_vacthr) &
                      w%sc%disp%ncell(i) = w%sc%disp%ncell(i) - 1
                end do
                w%sc%disp%ncell = max(w%sc%disp%ncell,1)
                w%sc%forcebuildlists = .true.
                call note_undo("Change number of cells",.false.)
             elseif (is_bind_event(BIND_VIEW_TRANSFORM_SUPERCELL)) then
                call transform_to_supercell()
             end if
          end if
          ! align the camera along an axis (crystallographic ones for crystals only)
          istart = 1
          if (sys(w%isys)%c%ismolecule) istart = naxal_cryst + 1
          do i = istart, naxal
             if (is_bind_event(axal_bind(i))) then
                call w%sc%align_view_axis(axal_arg(i))
                w%forcerender = .true.
             end if
          end do
       end if
    end if

    ! right-align the rest of the contents
    call iw_setposx_fromend(5,1)

    ! Keyboard actions on the current atom selection. Unlike the display
    ! and camera binds above, these edit the system, so they need this
    ! view focused and not merely targeted: Delete is also the tree's
    ! remove-system bind, and Ctrl+A passes the text-input guard, so
    ! acting from another focused window would fire them twice or while
    ! the user is typing. A reciprocal-space view does not show the atoms.
    if (w%focused() .and. ok_system(w%isys,sys_init) .and. .not.w%kspace) then
       is = w%isys
       ok = selection_active(w)
       ! in the object editing mode, Delete goes to the object being edited
       if (ok .and. w%viewmode /= vm_objedit .and. is_bind_event(BIND_EDITSELECT_REMOVE)) then
          ! delete the selected atoms
          call sysc(is)%edit_highlighted_atoms(remove=.true.,errmsg=msg)
          sysc(is)%sc%nextbuildlists_fixcam = .true.
          w%forcerender = .true.
       elseif (is_bind_event(BIND_EDITSELECT_SELECT_ALL)) then
          ! select all atoms
          call sysc(is)%highlight_all()
          w%forcerender = .true.
       end if

       ! open the builder for this view and activate edit distance for
       ! the measure-selected atoms
       if (is_bind_event(BIND_EDIT_D_A_PHI)) then
          idum = stack_create_window(wintype_builder,.true.,idparent=w%id,orraise=-1)
          win(idum)%edit_pending = .true.
       end if
    end if

    if (.not.w%ismain) then
       ! the close button
       if (iw_button("Close",danger=.true.)) w%isopen = .false.

       ! exit if focused and received the close keybinding
       if ((w%focused() .and. is_bind_event(BIND_CLOSE_FOCUSED_DIALOG)) .or.&
          is_bind_event(BIND_CLOSE_ALL_DIALOGS)) then
          w%isopen = .false.
       end if
    end if

  contains
    !> Copy the display shortcut flags (isatom, isbond, islabelsl, isuc,
    !> ispoly host variables) to the objects of the current scene: every
    !> object of a kind is shown or hidden together, and a kind that is
    !> shown with no object of it in the scene gets a new one. Each
    !> optional argument selects one flag, applied if present and true.
    subroutine apply_displayflags(atoms,bonds,labels,cell,poly)
      logical, intent(in), optional :: atoms, bonds, labels, cell, poly

      logical :: doatoms, dobonds, dolabels, docell, dopoly

      doatoms = .false.
      if (present(atoms)) doatoms = atoms
      dobonds = .false.
      if (present(bonds)) dobonds = bonds
      dolabels = .false.
      if (present(labels)) dolabels = labels
      docell = .false.
      if (present(cell)) docell = cell
      dopoly = .false.
      if (present(poly)) dopoly = poly

      call apply_kinds(w%sc,w%isys,doatoms,dobonds,dolabels,docell,dopoly)

    end subroutine apply_displayflags

    !> Show or hide the objects of scene sc (of system isys) according to
    !> the display shortcut flags (isatom, isbond, islabelsl, islabels,
    !> isuc, ispoly host variables); each logical selects one kind. A kind
    !> that is shown with no object of it in the scene gets a new one.
    !> Shared by the toolbar buttons (on the current scene) and by the
    !> apply-to-all-systems button (on every other scene).
    subroutine apply_kinds(sc,isys,doatoms,dobonds,dolabels,docell,dopoly)
      type(scene), intent(inout) :: sc
      integer, intent(in) :: isys
      logical, intent(in) :: doatoms, dobonds, dolabels, docell, dopoly

      integer :: ltype

      if (doatoms) call sc%set_kind_shown(reptype_atoms,repflavor_atoms_basic,isatom)
      if (dobonds) call sc%set_kind_shown(reptype_bonds,repflavor_bonds_basic,isbond)
      if (dopoly) call sc%set_kind_shown(reptype_polyhedra,repflavor_polyhedra_basic,ispoly)
      ! the unit cell: only between crystals (a molecule has none, and its
      ! scene must not switch off the cell of a crystal)
      if (docell .and. .not.sys(isys)%c%ismolecule .and. .not.sys(w%isys)%c%ismolecule) &
         call sc%set_kind_shown(reptype_unitcell,repflavor_unitcell_basic,isuc)
      if (dolabels) then
         ! a molecule has no Wyckoff positions: fall back to the atom names
         ltype = islabels
         if (sys(isys)%c%ismolecule .and. ltype == 8) ltype = 0
         if (ltype == labeltype_atprop) then
            call sc%set_kind_shown(reptype_labels,repflavor_labels_basic,islabelsl,labeltype=ltype,&
               labelprop=labelprop)
         else
            call sc%set_kind_shown(reptype_labels,repflavor_labels_basic,islabelsl,labeltype=ltype)
         end if
      end if

    end subroutine apply_kinds

    !> Note a change (label) of the objects of this view for the undo
    !> history of the system (gesture as in undo_note_objects: false for
    !> keys).
    subroutine note_undo(label,gesture)
      character(len=*), intent(in) :: label
      logical, intent(in), optional :: gesture
      if (associated(w%sc)) call w%sc%undo_note(label,gesture)
    end subroutine note_undo

    !> Advance the label state (islabels, islabelsl host variables) one
    !> step in the cycle: none -> atom name -> atom index -> Wyckoff
    !> site (crystals only) -> none. Shared by the labels keybinding
    !> and the toolbar labels button.
    subroutine cycle_labels()

      if (islabels == -1) then ! no labels -> atom-name
         islabels = 1
      elseif (islabels == 1) then ! atom-name -> celatom
         islabels = 2
      elseif (islabels == 2 .and..not.sys(w%isys)%c%ismolecule) then ! celatom -> wyckoff
         islabels = 8
      else ! * -> no labels
         islabels = -1
      end if
      islabelsl = (islabels >= 0)

    end subroutine cycle_labels

    !> Whether the displayed periodicity can be turned into a cell
    !> transformation: a crystal showing more than one cell along some axis.
    function can_transform_supercell() result(ok)
      logical :: ok

      ok = .false.
      if (.not.associated(w%sc)) return
      if (.not.ok_system(w%isys,sys_init)) return
      if (sys(w%isys)%c%ismolecule) return
      ok = any(w%sc%disp%ncell > 1)

    end function can_transform_supercell

    !> Turn the periodicity currently displayed in this view into a supercell
    !> transformation of the system (a diagonal newcell). The new cell contains
    !> everything that was on screen, so the displayed periodicity goes back to
    !> 1x1x1 and the picture is unchanged.
    subroutine transform_to_supercell()
      real*8 :: m(3,3)

      if (.not.can_transform_supercell()) return

      w%errmsg = ""
      m = 0d0
      m(1,1) = real(w%sc%disp%ncell(1),8)
      m(2,2) = real(w%sc%disp%ncell(2),8)
      m(3,3) = real(w%sc%disp%ncell(3),8)
      call sysc(w%isys)%transform_cell_matrix(m,(/0d0,0d0,0d0/),.false.,errmsg=w%errmsg)
      if (len_trim(w%errmsg) > 0) return

      ! the old content is now one cell; keep the camera where it was
      w%sc%disp%ncell = 1
      w%sc%nextbuildlists_fixcam = .true.
      sysc(w%isys)%sc%nextbuildlists_fixcam = .true.
      chbuild = .true.

    end subroutine transform_to_supercell
  end subroutine draw_view

  !> Create the texture for the view window, with atex x atex pixels.
  module subroutine create_texture_view(w,atex)
    use interfaces_opengl3
    use gui_main, only: ColorClearTransparent
    use tools_io, only: ferror, faterr, string
    class(window), intent(inout), target :: w
    integer, intent(in) :: atex

    ! FBO and buffers
    call glGenTextures(1, c_loc(w%FBOtex))
    call glGenTextures(1, c_loc(w%FBOrgba))
    call glGenRenderbuffers(1, c_loc(w%FBOdepth))
    call glGenRenderbuffers(1, c_loc(w%FBOdepthp))
    call glGenFramebuffers(1, c_loc(w%FBO))
    call glGenFramebuffers(1, c_loc(w%FBOpick))

    ! textures
    call glBindTexture(GL_TEXTURE_2D, w%FBOtex)
    call glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA8, atex, atex, 0, GL_RGBA, GL_UNSIGNED_BYTE, c_null_ptr)
    call glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR)
    call glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR)
    call glBindTexture(GL_TEXTURE_2D, 0)

    call glBindTexture(GL_TEXTURE_2D, w%FBOrgba)
    call glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA32F, atex, atex, 0, GL_RGBA, GL_FLOAT, c_null_ptr)
    call glBindTexture(GL_TEXTURE_2D, 0)

    ! render buffers
    call glBindRenderbuffer(GL_RENDERBUFFER, w%FBOdepth)
    call glRenderbufferStorage(GL_RENDERBUFFER, GL_DEPTH_COMPONENT24, atex, atex)
    call glBindRenderbuffer(GL_RENDERBUFFER, 0)
    call glBindRenderbuffer(GL_RENDERBUFFER, w%FBOdepthp)
    call glRenderbufferStorage(GL_RENDERBUFFER, GL_DEPTH_COMPONENT24, atex, atex)
    call glBindRenderbuffer(GL_RENDERBUFFER, 0)

    ! frame buffers
    call glBindFramebuffer(GL_FRAMEBUFFER, w%FBO)
    call glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, w%FBOtex, 0)
    call glFramebufferRenderbuffer(GL_FRAMEBUFFER, GL_DEPTH_ATTACHMENT, GL_RENDERBUFFER, w%FBOdepth)
    if (glCheckFramebufferStatus(GL_FRAMEBUFFER) /= GL_FRAMEBUFFER_COMPLETE) &
       call ferror('create_texture_view','framebuffer (draw) is not complete at side ' // &
       string(atex),faterr)
    call glBindFramebuffer(GL_FRAMEBUFFER, 0)

    call glBindFramebuffer(GL_FRAMEBUFFER, w%FBOpick)
    call glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, w%FBOrgba, 0)
    call glFramebufferRenderbuffer(GL_FRAMEBUFFER, GL_DEPTH_ATTACHMENT, GL_RENDERBUFFER, w%FBOdepthp)
    if (glCheckFramebufferStatus(GL_FRAMEBUFFER) /= GL_FRAMEBUFFER_COMPLETE) &
       call ferror('create_texture_view','framebuffer (pick) is not complete at side ' // &
       string(atex),faterr)
    call glBindFramebuffer(GL_FRAMEBUFFER, 0)

    ! write the texture side
    w%FBOside = atex

    ! initial clear
    call glBindFramebuffer(GL_FRAMEBUFFER, w%FBO)
    call glViewport(0_c_int,0_c_int,w%FBOside,w%FBOside)
    call glClearColor(ColorClearTransparent(1),ColorClearTransparent(2),&
       ColorClearTransparent(3),ColorClearTransparent(4))
    call glClear(ior(GL_COLOR_BUFFER_BIT,GL_DEPTH_BUFFER_BIT))
    call glBindFramebuffer(GL_FRAMEBUFFER, 0)

    call glBindFramebuffer(GL_FRAMEBUFFER, w%FBOpick)
    call glViewport(0_c_int,0_c_int,w%FBOside,w%FBOside)
    call glClearColor(ColorClearTransparent(1),ColorClearTransparent(2),&
       ColorClearTransparent(3),ColorClearTransparent(4))
    call glClear(ior(GL_COLOR_BUFFER_BIT,GL_DEPTH_BUFFER_BIT))
    call glBindFramebuffer(GL_FRAMEBUFFER, 0)

  end subroutine create_texture_view

  !> Delete the texture for the view window
  module subroutine delete_texture_view(w)
    use interfaces_opengl3
    class(window), intent(inout), target :: w

    call glDeleteTextures(1, c_loc(w%FBOtex))
    call glDeleteTextures(1, c_loc(w%FBOrgba))
    call glDeleteRenderbuffers(1, c_loc(w%FBOdepth))
    call glDeleteRenderbuffers(1, c_loc(w%FBOdepthp))
    call glDeleteFramebuffers(1, c_loc(w%FBO))
    call glDeleteFramebuffers(1, c_loc(w%FBOpick))

  end subroutine delete_texture_view

  !> Select system isys in view window.
  module subroutine select_view(w,isys)
    use interfaces_glfw, only: glfwGetTime
    use systems, only: nsys, sysc, sys, sys_init, main_scene
    class(window), intent(inout), target :: w
    integer, intent(in) :: isys

    if (isys < 1 .or. isys > nsys) return
    if (sysc(isys)%status /= sys_init) w%forcerender = .true. ! for removing the last system in tree
    if (w%isys == isys .and. w%isys_uid == sysc(isys)%uid) return

    ! release any interactive-MD grab on the outgoing system
    if (w%isys >= 1 .and. w%isys <= nsys) then
       sysc(w%isys)%md%drag_iat = 0
       sysc(w%isys)%md%interacting = .false.
    end if

    ! close any in-place move drag: it belongs to the outgoing system, which
    ! would otherwise keep the moved atoms without a rebuild
    call moveobj_end_drag(w)
    w%moveobj_icel = 0
    w%moveobj_imol = 0
    w%moveobj_isdiscrete = .false.
    w%moveobj_nsel = 0

    ! select and render the new scene, in the space the view shows (a
    ! molecule has only the real-space one); an alternate view drops
    ! its scene of the other space, which belonged to the old system
    w%isys = isys
    w%isys_uid = sysc(isys)%uid
    ! (a system still loading has no crystal yet; draw_view turns
    ! k-space off when it is ready)
    if (sysc(isys)%status == sys_init) then
       if (sys(isys)%c%ismolecule) w%kspace = .false.
    end if
    if (w%ismain) then
       w%sc => main_scene(w%isys,w%kspace)
    else
       if (.not.associated(w%sc)) allocate(w%sc)
       call w%sc%end()
       call w%sc%init(w%isys,merge(space_recip,space_real,w%kspace))
       if (associated(w%scother)) then
          call w%scother%end()
          deallocate(w%scother)
       end if
    end if
    w%forcerender = .true.

    ! reset the mouse variables
    w%ilock = ilock_no
    w%mousepos_lastpick%x = 0._c_float
    w%mousepos_lastpick%y = 0._c_float
    w%mousepos_idx = 0
    w%mousepos_cp = 0
    w%mousepos_lat = 0
    w%mousepos_kp = 0
    w%mousepos_anchor = 0

    ! reset the viewmodes; the annotation tools work on the objects of
    ! the new scene
    call viewmode_to_navigate(w)
    w%annot%rref = rep_ref()
    w%annot%newrep = .false.

    ! set the time
    w%timelast_assign = glfwGetTime()

  end subroutine select_view

  !> Show the reciprocal-space scene of the system in view w (kspace),
  !> or its real-space scene. A molecule has only the real-space one.
  !> The main view shows the scenes of the system; an alternate view
  !> owns both, and keeps the one it leaves for the next switch. The
  !> camera of the new scene takes the orientation of the old one, so
  !> a direction points the same way in both spaces. The state of the
  !> view that refers to objects of the old scene (picks, modes, the
  !> annotation tools) is reset.
  module subroutine view_set_kspace(w,kspace)
    use systems, only: sys, sys_init, ok_system, main_scene
    class(window), intent(inout), target :: w
    logical, intent(in) :: kspace

    logical :: ks, hasrot
    type(scene), pointer :: saux
    real(c_float) :: rot(3,3)

    ks = kspace
    if (ok_system(w%isys,sys_init)) then
       if (sys(w%isys)%c%ismolecule) ks = .false.
    end if
    if (ks .eqv. w%kspace) return
    w%kspace = ks

    ! the orientation of the scene the view leaves
    hasrot = .false.
    if (associated(w%sc)) then
       hasrot = w%sc%iscaminit
       if (hasrot) rot = w%sc%world(1:3,1:3)
    end if

    ! the scene of the new space
    if (w%ismain) then
       w%sc => main_scene(w%isys,ks)
    else
       saux => w%scother
       w%scother => w%sc
       w%sc => saux
       if (.not.associated(w%sc)) allocate(w%sc)
       if (w%sc%isinit == 0) call w%sc%init(w%isys,merge(space_recip,space_real,ks))
    end if
    if (associated(w%sc) .and. hasrot) then
       if (allocated(w%sc%rotpending)) deallocate(w%sc%rotpending)
       allocate(w%sc%rotpending(3,3))
       w%sc%rotpending = rot
    end if
    w%forcerender = .true.

    ! the interaction state belongs to the old scene
    w%ilock = ilock_no
    w%mousepos_idx = 0
    w%mousepos_cp = 0
    w%mousepos_lat = 0
    w%mousepos_anchor = 0
    w%mousepos_kp = 0
    w%measure_pend_cp = 0
    w%measure_pend_lat = 0
    w%measure_pend_kp = 0
    call viewmode_to_navigate(w)
    w%annot%shown = .false.
    w%annot%rref = rep_ref()
    w%annot%newrep = .false.

  end subroutine view_set_kspace

  !> Process the user keybindings that set the viewmode. okmods = whether
  !> the mode modifiers may be read this frame (the view is under the
  !> cursor or holds a drag lock, and no text field is taking input);
  !> the window-forced modes are resolved regardless.
  module subroutine viewmode_set_mode(w,okmods)
    use keybindings, only: is_bind_event, BIND_VIEWMODE_SELECT, BIND_VIEWMODE_MOVEMOL,&
       BIND_VIEWMODE_MOVEATOM
    use systems, only: nsys, sysc
    class(window), intent(inout), target :: w
    logical, intent(in) :: okmods

    logical :: ok
    integer :: id
    integer :: idp ! the view a dynamics window is anchored to

    ! While a run driven by a dynamics window is active on the viewed
    ! system, force the dedicated MD interaction mode in all views of
    ! that system and lock it: the user cannot switch modes until the
    ! run stops.
    if (w%isys >= 1 .and. w%isys <= nsys) then
       if (sysc(w%isys)%md_run) then
          do id = 1, nwin
             if (.not.win(id)%isinit .or. .not.win(id)%isopen) cycle
             if (win(id)%type == wintype_dynamics) then
                ! a dynamics window drives the system its parent view shows
                idp = win(id)%anchor_view()
                if (idp == 0) cycle
                if (win(idp)%isys /= w%isys) cycle
             elseif (win(id)%type == wintype_water_cluster) then
                ! the demo drives the run on its own generated system
                if (win(id)%isys /= w%isys) cycle
             else
                cycle
             end if
             w%viewmode = vm_mdinteract
             w%viewmode_transient = .false.
             return
          end do
          ! ownerless run (e.g. a builder relaxation): lock the navigation
          ! mode and release any armed pick mode so edits cannot fight the run
          if (vm_is_owned(w%viewmode)) then
             w%vmdata%idx = 0
             w%vmdata%bidx = 0
             w%vmdata%cpidx = 0
             w%vmdata%latidx = 0
          end if
          call viewmode_to_navigate(w)
          return
       end if
    end if
    if (w%viewmode == vm_mdinteract) then
       ! the run stopped: leave the forced mode
       call viewmode_to_navigate(w)
    end if

    ! if the viewmode is forced by another window, check that window is still valid
    if (vm_is_owned(w%viewmode)) then
       id = w%vmdata%owner
       ok = (id > 0 .and. id <= nwin)
       if (ok) ok = win(id)%isinit
       if (ok) ok = (win(id)%uid == w%vmdata%owner_uid)
       if (.not.ok) then
          call viewmode_to_navigate(w)
          w%vmdata%owner = 0
          w%vmdata%owner_uid = 0
       end if
    end if

    ! the window_forced view mode cannot be overridden by keybindings
    if (w%viewmode < 0) return

    ! a reciprocal-space view only navigates: the other modes select,
    ! move or edit the structure, which it does not show
    if (w%kspace) then
       if (w%viewmode /= vm_navigate) call viewmode_to_navigate(w)
       return
    end if

    ! the mode modifiers are not up for reading this frame
    if (.not.okmods) return

    ! select mode (shift)
    if (is_bind_event(BIND_VIEWMODE_SELECT,held=.true.)) then
       w%viewmode = vm_select
       w%viewmode_transient = .true.
    end if

    ! move-molecules mode (ctrl)
    if (is_bind_event(BIND_VIEWMODE_MOVEMOL,held=.true.)) then
       w%viewmode = vm_movemol
       w%viewmode_transient = .true.
    end if

    ! move-atoms mode (alt)
    if (is_bind_event(BIND_VIEWMODE_MOVEATOM,held=.true.)) then
       w%viewmode = vm_moveatom
       w%viewmode_transient = .true.
    end if

  end subroutine viewmode_set_mode

  !> Enter a window-forced pick view mode. The mode behaves like
  !> navigation (same camera binds) with measurements disabled; a
  !> click with a pick bind stores the ID of the atom under the mouse
  !> in w%vmdata%idx (mousepos_idx layout; zero = no atom / cancelled)
  !> and which pick bind fired in w%vmdata%flag (1 = main, 2 =
  !> alternate), and the cancel keybinding exits the mode. message is
  !> the prompt shown in the bar below the view. Without it the bar
  !> shows the mode hint from viewmode_text. idcaller is the window
  !> ID (win(:)) of the caller, used by the caller to verify it owns
  !> the pick result.
  module subroutine viewmode_set_forced(w,mode,message,idcaller,acceptempty,latonly,kspace,keepempty)
    class(window), intent(inout), target :: w
    integer, intent(in) :: mode
    character(len=*), intent(in), optional :: message
    integer, intent(in) :: idcaller
    logical, intent(in), optional :: acceptempty
    logical, intent(in), optional :: latonly
    logical, intent(in), optional :: kspace
    logical, intent(in), optional :: keepempty

    logical :: kspace_

    ! the picks are of the real-space objects, unless the caller asks
    ! for the reciprocal-space ones (kspace: reciprocal lattice points
    ! and special k-points)
    kspace_ = .false.
    if (present(kspace)) kspace_ = kspace
    if (w%kspace .neqv. kspace_) call w%view_set_kspace(kspace_)

    call objedit_drop_picks(w)
    w%viewmode = mode
    w%viewmode_transient = .false.
    w%vmdata%owner = idcaller
    w%vmdata%owner_uid = 0
    if (idcaller >= 1 .and. idcaller <= nwin) w%vmdata%owner_uid = win(idcaller)%uid
    if (allocated(w%vmdata%msg)) deallocate(w%vmdata%msg)
    if (present(message)) w%vmdata%msg = trim(message)
    w%vmdata%acceptempty = .false.
    if (present(acceptempty)) w%vmdata%acceptempty = acceptempty
    w%vmdata%latonly = .false.
    if (present(latonly)) w%vmdata%latonly = latonly
    w%vmdata%keepempty = .false.
    if (present(keepempty)) w%vmdata%keepempty = keepempty
    w%vmdata%idx = 0
    w%vmdata%bidx = 0
    w%vmdata%cpidx = 0
    w%vmdata%latidx = 0
    w%vmdata%kpidx = 0
    w%vmdata%xpos = 0._c_float
    w%vmdata%flag = 0
    w%vmdata%tooltip_iz = 0
    w%vmdata%frag_isligand = .false.
    if (allocated(w%vmdata%tooltip_frag)) deallocate(w%vmdata%tooltip_frag)
    ! drop any pending press capture, so a press begun under the previous
    ! mode cannot deliver a pick under this one on release
    w%measure_pend = pend_none
    call objedit_drop_picks(w)

  end subroutine viewmode_set_forced

  !> Release a forced view mode commanded by caller window idcaller: if that
  !> caller still owns an active forced mode, return the view to navigation.
  !> Whether the view mode of view w is owned by window idcaller: the
  !> window that forced it, not a later one in its slot.
  module function viewmode_owner_is(w,idcaller) result(ok)
    class(window), intent(in) :: w
    integer, intent(in) :: idcaller
    logical :: ok

    ok = (w%vmdata%owner == idcaller .and. idcaller >= 1 .and. idcaller <= nwin)
    if (ok) ok = (win(idcaller)%uid == w%vmdata%owner_uid)

  end function viewmode_owner_is

  !> The companion to viewmode_set_forced, for cancelling a pending pick. If
  !> mode is present, release only that forced mode.
  module subroutine viewmode_release_forced(w,idcaller,mode)
    class(window), intent(inout), target :: w
    integer, intent(in) :: idcaller
    integer, intent(in), optional :: mode

    if (w%viewmode_owner_is(idcaller) .and. vm_is_owned(w%viewmode)) then
       if (present(mode)) then
          if (w%viewmode /= mode) return
       end if
       call objedit_drop_picks(w)
       call viewmode_to_navigate(w)
    end if

  end subroutine viewmode_release_forced

  !> Exit any forced view mode: return the view to navigation, dropping
  !> the pick result and any pending press capture.
  module subroutine viewmode_exit_forced(w)
    class(window), intent(inout), target :: w

    w%vmdata%idx = 0
    w%vmdata%bidx = 0
    w%vmdata%cpidx = 0
    w%vmdata%latidx = 0
    call objedit_drop_picks(w)
    call viewmode_to_navigate(w)
    w%measure_pend = pend_none

  end subroutine viewmode_exit_forced

  !> Return the view to the default (navigation) view mode.
  subroutine viewmode_to_navigate(w)
    class(window), intent(inout) :: w

    w%viewmode = vm_navigate
    w%viewmode_transient = .false.

  end subroutine viewmode_to_navigate

  !> End an in-place move drag on the system it was started on
  !> (moveobj_sys, not necessarily the one displayed now; nothing if
  !> that system is gone, even if another took its slot): rebuild the
  !> crystal once (symmetry, environment, molecular fragments) keeping
  !> the bonds, then post the geometry event that resets the fields and
  !> captures the undo state (and clears the selection, unless the drag
  !> moved it). A no-op if no in-place edit is pending.
  subroutine moveobj_end_drag(w)
    use systems, only: sys, sysc, sys_init, lastchange_geometry
    class(window), intent(inout) :: w

    integer :: isys

    if (.not.w%moveobj_dirty) return
    w%moveobj_dirty = .false.
    isys = w%moveobj_sys%get(sys_init)
    if (isys == 0) return

    w%errmsg = ""
    call sys(isys)%c%rebuild_after_move(copybonding=.true.,errmsg=w%errmsg)
    sysc(isys)%sc%nextbuildlists_fixcam = .true.
    ! the rebuild failed: do not record a geometry change over a structure
    ! that was not actually modified (it would capture a bad undo state)
    if (len_trim(w%errmsg) > 0) return
    ! the selection that was moved is kept, to move it again (the
    ! rebuild keeps the order of the atoms)
    if (w%moveobj_nsel > 0) then
       call sysc(isys)%post_event(lastchange_geometry,keepsel=.true.,label="Move selection")
    else
       call sysc(isys)%post_event(lastchange_geometry,label="Move atoms")
    end if
    w%forcerender = .true.

  end subroutine moveobj_end_drag

  !> The user-facing text for view mode mode: hint is the one-line
  !> message shown in the bar next to the mode combo, descr is the
  !> sentence or two heading the mode tooltip, and picklbl/altlbl are
  !> the tooltip key-table labels for the main and alternate pick binds
  !> (empty picklbl = use the generic bindnames label, empty altlbl =
  !> the mode has no alternate action). w is the view window showing the
  !> mode (the builder passes its parent view, for the armed-fragment name).
  module subroutine viewmode_text(w,mode,hint,descr,picklbl,altlbl)
    use keybindings, only: get_bind_keyname, BIND_PICKATOM_SELECT, BIND_PICKATOM_ALT,&
       BIND_PICKATOM_EXIT, BIND_CANCEL, BIND_NAV_MEASURE, BIND_SELECT_MOLECULES,&
       BIND_MOVEMOL_TRANSLATE, BIND_MOVEMOL_ROTATE
    class(window), intent(in) :: w
    integer, intent(in) :: mode
    character(len=:), allocatable, intent(out) :: hint, descr, picklbl, altlbl

    character(len=:), allocatable :: frag

    hint = ""
    descr = ""
    picklbl = ""
    altlbl = ""

    ! the armed fragment, for the add-fragments texts
    frag = "the fragment"
    if (allocated(w%vmdata%tooltip_frag)) then
       if (len_trim(w%vmdata%tooltip_frag) > 0) frag = trim(w%vmdata%tooltip_frag)
    end if

    select case (mode)
    case (vm_navigate)
       descr = "Move the camera around the scene, and click atoms ("//kn(BIND_NAV_MEASURE)//&
          ") to measure distances, angles and dihedrals. The structure is not modified."
    case (vm_select)
       hint = "Click to select atoms and molecules"
       descr = "Click or drag a rectangle to select atoms. Select a "//&
          "molecule clicking "//kn(BIND_SELECT_MOLECULES)//"."
    case (vm_movemol)
       if (selection_active(w)) then
          hint = "Translate and rotate the selected atoms"
          descr = "Drag anywhere in the view to translate ("//kn(BIND_MOVEMOL_TRANSLATE)//&
             ") or rotate ("//kn(BIND_MOVEMOL_ROTATE)//") the selected atoms as a rigid body; "//&
             "the selection is kept. Without a selection, the mode moves the molecule under "//&
             "the cursor."
       else
          hint = "Translate and rotate molecules"
          descr = "Drag a molecule to translate ("//kn(BIND_MOVEMOL_TRANSLATE)//") or rotate ("//&
             kn(BIND_MOVEMOL_ROTATE)//") it as a rigid body, leaving its internal geometry "//&
             "untouched. With atoms selected, the mode moves the selection instead."
       end if
    case (vm_moveatom)
       hint = "Translate atoms"
       descr = "Drag a single atom to move it."
    case (vm_mdinteract)
       hint = "Drag atoms and molecules to steer the run"
       descr = "Steer the running dynamics with the mouse: drag an atom, or translate or "//&
          "rotate a whole molecule, while the run is active."
    case (vm_objedit)
       hint = "Edit the object in the view"
       descr = "Draw new items of the objects in the view, or select, edit, and remove the "//&
          "existing ones, with the tool chosen in the annotation toolbar of the view or in "//&
          "the toolbar of an object editor."
    case (vm_pick_bond)
       if (w%vmdata%acceptempty) then
          hint = "Pick a bond or a position in the view"
          descr = "A window is waiting for a bond or a position: click a bond to pick it, "//&
             "or anywhere else to use the clicked point. Cancelling ("//kn(BIND_CANCEL)//&
             ") aborts the pick."
       else
          hint = "Pick a bond in the view"
          descr = "A window is waiting for a bond: click one to pick it. Clicking "//&
             "anywhere else, or cancelling ("//kn(BIND_CANCEL)//"), aborts the pick."
       end if
    case (vm_pick_atom)
       if (w%vmdata%acceptempty) then
          hint = "Pick a position in the view"
          descr = "A window is waiting for a position: click an atom to use its position, "//&
             "or empty space to use the clicked point. Cancelling ("//kn(BIND_CANCEL)//&
             ") aborts the pick."
       elseif (w%vmdata%keepempty) then
          hint = "Pick in the view"
          descr = "A window is waiting for a pick: click to make it. A click on anything "//&
             "else does nothing; "//kn(BIND_PICKATOM_EXIT)//" on empty space, or cancelling ("//&
             kn(BIND_CANCEL)//"), aborts the pick."
       else
          hint = "Pick an atom in the view"
          descr = "A window is waiting for an atom: click to pick one. Clicking "//&
             "empty space, or cancelling ("//kn(BIND_CANCEL)//"), aborts the pick."
       end if
    case (vm_builder_valence)
       hint = "Click to add or remove hydrogens"
       descr = "Add ("//kn(BIND_PICKATOM_SELECT)//") or remove ("//kn(BIND_PICKATOM_ALT)//&
          ") hydrogens on the clicked atoms, repositioning the terminal substituents."
       picklbl = "Add hydrogen to atom"
       altlbl = "Remove hydrogen from atom"
    case (vm_builder_remove)
       hint = "Click to remove atoms"
       descr = "Remove the clicked atoms, along with their terminal hydrogens."
       picklbl = "Remove atom"
    case (vm_builder_trim)
       hint = "Click to trim branches"
       descr = "Remove the clicked atoms, their terminal hydrogens, and every fragment the "//&
          "removal leaves disconnected."
       picklbl = "Trim branch at atom"
    case (vm_builder_addatom)
       hint = "Click to add or replace atoms"
       descr = "Add an atom of the chosen element with the selected local geometry. "//&
          "Clicking an atom replaces it, keeping the substituents that are not terminal hydrogens."
       picklbl = "Add atoms"
    case (vm_builder_addfragment)
       hint = "Click to add "//frag
       if (w%vmdata%frag_isligand) then
          descr = "Clicking an atom bonds "//frag//" to it as a ligand, keeping the clicked "//&
             "atom; clicking empty space places "//frag//" there."
       else
          descr = "Clicking an atom replaces it with "//frag//&
             "; clicking empty space places "//frag//" there with a hydrogen cap."
       end if
       picklbl = "Add fragment"
    case (vm_builder_bondremove)
       hint = "Click to remove bonds"
       descr = "Remove the clicked bond. Only the connectivity changes: the atoms stay "//&
          "where they are."
       picklbl = "Remove bond"
    case (vm_builder_bondorder)
       hint = "Click to cycle the bond order"
       descr = "Cycle the order of the clicked bond: single, double, triple, aromatic, "//&
          "dashed, and back to single."
       picklbl = "Cycle bond order"
    case (vm_builder_bond,vm_builder_bondh)
       hint = "Click to bond atoms"
       descr = "Click on two atoms to bond them. "
       if (mode == vm_builder_bondh) then
          hint = hint // ", deleting hydrogens"
          descr = descr // "If neither is a hydrogen, each loses a terminal hydrogen"
       else
          descr = descr // "Only the connectivity changes: no atom is moved or deleted"
       end if
       picklbl = "Pick bond atoms"
    end select

  contains
    !> The name of the key bound to bind, trimmed for use in a message.
    function kn(bind)
      integer, intent(in) :: bind
      character(len=:), allocatable :: kn

      kn = trim(get_bind_keyname(bind))

    end function kn
  end subroutine viewmode_text

  !> The glyph that stands for view mode mode wherever it is offered or
  !> announced (the mouse cursor, the builder palette, the geometry
  !> window): itex is the icon texture (0 if the asset did not load) and
  !> fallback the short label to draw in its place.
  module subroutine viewmode_icon(mode,itex,fallback)
    use icons, only: icon_tex, icon_vm_remove, icon_vm_trim, icon_vm_bond,&
       icon_vm_fragment, icon_vm_pick, icon_vm_select, icon_vm_move,&
       icon_vm_mdinteract, icon_vm_bondrm, icon_vm_bondorder, icon_vm_bondh,&
       icon_vm_valence, icon_vm_addatom
    integer, intent(in) :: mode
    integer(c_int), intent(out) :: itex
    character(len=:), allocatable, intent(out), optional :: fallback

    integer :: iicon
    character(len=:), allocatable :: fall ! deferred: some glyphs are multi-byte UTF-8

    iicon = 0
    fall = ""
    select case (mode)
    case (vm_select)
       iicon = icon_vm_select
       fall = "Se"
    case (vm_movemol,vm_moveatom)
       ! moving one atom deforms the molecule, moving a whole one does not
       iicon = icon_vm_move
       fall = "Mv"
    case (vm_mdinteract)
       iicon = icon_vm_mdinteract
       fall = "MD"
    case (vm_pick_atom,vm_pick_bond)
       iicon = icon_vm_pick
       fall = "Pk"
    case (vm_builder_valence)
       iicon = icon_vm_valence
       fall = "±H"
    case (vm_builder_remove)
       iicon = icon_vm_remove
       fall = "-A"
    case (vm_builder_trim)
       iicon = icon_vm_trim
       fall = "Tr"
    case (vm_builder_bondremove)
       iicon = icon_vm_bondrm
       fall = "-B"
    case (vm_builder_bondorder)
       iicon = icon_vm_bondorder
       fall = "Or"
    case (vm_builder_bondh)
       iicon = icon_vm_bondh
       fall = "BH"
    case (vm_builder_bond)
       iicon = icon_vm_bond
       fall = "Bo"
    case (vm_builder_addatom)
       iicon = icon_vm_addatom
       fall = "+A"
    case (vm_builder_addfragment)
       iicon = icon_vm_fragment
       fall = "+F"
    end select

    itex = 0
    if (iicon > 0) itex = icon_tex(iicon)
    ! the -H variant deletes a hydrogen from each atom; the plain one
    ! only adds connectivity
    if (itex == 0 .and. mode == vm_builder_bondh) itex = icon_tex(icon_vm_bond)
    if (present(fallback)) fallback = fall

  end subroutine viewmode_icon

  !> Returns the one-line identity of the atom under the cursor for
  !> the view bar.
  function hover_identity(w,idx) result(msg)
    use systems, only: sys, ok_system, sys_init
    use global, only: dunit0, iunit_ang
    use tools_io, only: string
    class(window), intent(in) :: w
    integer(c_int), intent(in) :: idx(5)
    character(len=:), allocatable :: msg

    integer :: icel, ineq
    real*8 :: x0(3)

    msg = ""
    if (idx(1) <= 0) return
    if (.not.ok_system(w%isys,sys_init)) return
    icel = idx(1)
    ineq = sys(w%isys)%c%atcel(icel)%idx

    ! lead with the occupant list for a mixed site, otherwise the atom name
    ! (mix_string returns empty for a single-occupant site)
    msg = sys(w%isys)%c%mix_string(ineq)
    if (len_trim(msg) == 0) &
       msg = trim(sys(w%isys)%c%at(ineq)%name)
    if (.not.sys(w%isys)%c%ismolecule) then
       x0 = sys(w%isys)%c%atcel(icel)%x

       msg = trim(msg) // " [cellid=" // string(icel) // "+(" // string(idx(2)) // "," // string(idx(3)) //&
          "," // string(idx(4)) // "),nneqid=" // string(ineq) // ",wyckoff=" // &
          string(sys(w%isys)%c%at(ineq)%mult) // string(sys(w%isys)%c%at(ineq)%wyc)
       if (sys(w%isys)%c%nmol > 1) &
          msg = msg // ",molid=" // string(sys(w%isys)%c%idatcelmol(1,icel))
       msg = msg // "] " //&
          string(x0(1)+idx(2),'f',decimal=4) //" "// string(x0(2)+idx(3),'f',decimal=4) //" "//&
          string(x0(3)+idx(4),'f',decimal=4) // " (frac)"
    else
       x0 = (sys(w%isys)%c%atcel(icel)%r+sys(w%isys)%c%molx0) * dunit0(iunit_ang)

       msg = trim(msg) // " [id=" // string(icel)
       if (sys(w%isys)%c%nmol > 1) &
          msg = msg // ",molid=" // string(sys(w%isys)%c%idatcelmol(1,icel))
       msg = msg // "] " //&
          string(x0(1),'f',decimal=4) //" "// string(x0(2),'f',decimal=4) //" "//&
          string(x0(3),'f',decimal=4) // " (Å)"
    end if

  end function hover_identity

  !> Returns the one-line identity of the critical point under the
  !> cursor for the view bar. cpidx = complete CP list index (1),
  !> lattice vector (2:4), and field (5), as in dl_sphere%cpidx.
  function cp_hover_identity(w,cpidx) result(msg)
    use systems, only: sys, ok_system, sys_init
    use representations, only: cps_abbrev
    use global, only: dunit0, iunit_ang
    use tools_io, only: string
    class(window), intent(in) :: w
    integer(c_int), intent(in) :: cpidx(5)
    character(len=:), allocatable :: msg

    integer :: icel, ineq, ifield, it, j, iend
    real*8 :: x0(3)

    msg = ""
    if (cpidx(1) <= 0) return
    if (.not.ok_system(w%isys,sys_init)) return
    ifield = cpidx(5)
    if (.not.sys(w%isys)%goodfield(ifield)) return
    icel = cpidx(1)
    associate(f => sys(w%isys)%f(ifield), c => sys(w%isys)%c)
      if (icel > f%ncpcel) return
      ineq = f%cpcel(icel)%idx
      it = f%cp(ineq)%typind

      ! name and type, and the attractors joined by a bond CP
      msg = trim(f%cp(ineq)%name)
      if (it >= 0 .and. it <= 3) msg = msg // " " // cps_abbrev(it)
      if (f%isbcp(f%cp(ineq)) .and. all(f%cp(ineq)%ipath > 0)) then
         do j = 1, 2
            iend = f%cp(ineq)%ipath(j)
            msg = msg // merge(" ","-",j == 1)
            ! nuclei by their atom label (the nuclear CP only carries the species)
            if (iend <= c%nneq) then
               msg = msg // trim(c%at(iend)%name)
            else
               msg = msg // trim(f%cp(iend)%name)
            end if
         end do
      end if

      ! field value at the CP (first: the bar is clipped)
      msg = msg // " f=" // string(f%cp(ineq)%s%f,'e',decimal=4)

      ! identity and position
      if (.not.c%ismolecule) then
         x0 = f%cpcel(icel)%x + cpidx(2:4)
         msg = msg // " [cpid=" // string(icel) // "+(" // string(cpidx(2)) // "," // string(cpidx(3)) //&
            "," // string(cpidx(4)) // "),nneqid=" // string(ineq) // ",mult=" // string(f%cp(ineq)%mult) //&
            ",field=" // string(ifield) // "] " // string(x0(1),'f',decimal=4) // " " //&
            string(x0(2),'f',decimal=4) // " " // string(x0(3),'f',decimal=4) // " (frac)"
      else
         x0 = (c%x2c(f%cpcel(icel)%x + cpidx(2:4)) + c%molx0) * dunit0(iunit_ang)
         msg = msg // " [id=" // string(icel) // ",field=" // string(ifield) // "] " //&
            string(x0(1),'f',decimal=4) // " " // string(x0(2),'f',decimal=4) // " " //&
            string(x0(3),'f',decimal=4) // " (Å)"
      end if
    end associate

  end function cp_hover_identity

  !> The view-bar identity of the lattice point latidx (cell and
  !> centering vector, as in dl_sphere%latidx) under the cursor: its
  !> fractional and Cartesian coordinates. In a reciprocal-space view,
  !> the reciprocal lattice point (h, k, l in latidx(1:3)) and its
  !> reciprocal cartesian coordinates (1/Å, without 2*pi).
  function lat_hover_identity(w,latidx) result(msg)
    use systems, only: sys, ok_system, sys_init
    use global, only: dunit0, iunit_ang
    use utils, only: frac_point_string
    use tools_io, only: string
    use param, only: bohrtoa
    class(window), intent(in) :: w
    integer(c_int), intent(in) :: latidx(4)
    character(len=:), allocatable :: msg

    real*8 :: x(3), x0(3)

    msg = ""
    if (latidx(4) <= 0) return
    if (.not.ok_system(w%isys,sys_init)) return
    associate(c => sys(w%isys)%c)
      if (w%kspace) then
         x = latidx(1:3)
         x0 = matmul(c%m_rx2rc,x) / bohrtoa
         msg = "Reciprocal lattice point " // frac_point_string(x) // " " //&
            string(x0(1),'f',decimal=4) // " " // string(x0(2),'f',decimal=4) // " " //&
            string(x0(3),'f',decimal=4) // " (1/Å)"
         return
      end if
      if (latidx(4) > c%ncv) return
      x = latidx(1:3) + c%cen(:,latidx(4))
      x0 = (c%x2c(x) + c%molx0) * dunit0(iunit_ang)
      msg = "Lattice point " // frac_point_string(x) // " " //&
         string(x0(1),'f',decimal=4) // " " // string(x0(2),'f',decimal=4) // " " //&
         string(x0(3),'f',decimal=4) // " (Å)"
    end associate

  end function lat_hover_identity

  !> The identity of the special k-point kpidx (dl_sphere%kpidx, a
  !> point of sysc%skp or one of its images) under the mouse, for the
  !> view bar: its label, reciprocal crystallographic coordinates and
  !> reciprocal Cartesian coordinates in 1/Å. Empty if there is none.
  function skp_hover_identity(w,kpidx) result(msg)
    use systems, only: sys, sysc, ok_system, sys_init
    use representations, only: hpkot_label
    use utils, only: frac_point_string
    use tools_io, only: string
    use param, only: bohrtoa
    class(window), intent(in) :: w
    integer(c_int), intent(in) :: kpidx(2)
    character(len=:), allocatable :: msg

    real*8 :: x(3), x0(3)

    msg = ""
    if (kpidx(1) <= 0) return
    if (.not.ok_system(w%isys,sys_init)) return
    if (.not.skp_point(w%isys,kpidx,x)) return
    x0 = matmul(sys(w%isys)%c%m_rx2rc,x) / bohrtoa
    where (abs(x0) < 1d-10) x0 = 0d0
    msg = "Special k-point " // hpkot_label(sysc(w%isys)%skp%lbl(kpidx(1))) // " " //&
       frac_point_string(x) // " " // string(x0(1),'f',decimal=4) // " " //&
       string(x0(2),'f',decimal=4) // " " // string(x0(3),'f',decimal=4) // " (1/Å)"

  end function skp_hover_identity

  !> The reciprocal crystallographic coordinates x (and the HPKOT
  !> label lbl) of the special k-point kpidx (dl_sphere%kpidx) of
  !> system isys, from its cached list (sysc%skp). Returns false if
  !> the list does not have it.
  module function skp_point(isys,kpidx,x,lbl) result(ok)
    use systems, only: sysc
    integer, intent(in) :: isys
    integer(c_int), intent(in) :: kpidx(2)
    real*8, intent(out) :: x(3)
    character(len=*), intent(out), optional :: lbl
    logical :: ok

    ok = .false.
    x = 0d0
    if (present(lbl)) lbl = ""
    associate(skp => sysc(isys)%skp)
      if (.not.allocated(skp%lbl)) return
      if (kpidx(1) < 1 .or. kpidx(1) > size(skp%lbl,1)) return
      if (kpidx(2) > 0) then
         if (.not.allocated(skp%ieq)) return
         if (kpidx(2) > size(skp%ieq,1)) return
         if (skp%ieq(kpidx(2)) /= kpidx(1)) return
         x = skp%xkeq(:,kpidx(2))
      else
         x = skp%xk(:,kpidx(1))
      end if
      if (present(lbl)) lbl = skp%lbl(kpidx(1))
    end associate
    ok = .true.

  end function skp_point

  !> The image drawn at the mouse cursor for the current view mode: itex
  !> is the icon texture saying what the next click does (0 = none), txt
  !> is a short label drawn instead when the cue is a chemical symbol
  !> rather than a glyph (empty = none), and tint is the colour for
  !> either.
  subroutine cursor_icon(w,itex,txt,tint)
    use tools_io, only: nameguess
    class(window), intent(in) :: w
    integer(c_int), intent(out) :: itex
    character(len=:), allocatable, intent(out) :: txt
    real(c_float), intent(out) :: tint(4)

    real(c_float), parameter :: col_red(4) = (/0.93_c_float,0.24_c_float,0.24_c_float,1._c_float/)
    real(c_float), parameter :: col_black(4) = (/0._c_float,0._c_float,0._c_float,1._c_float/)

    txt = ""
    tint = col_red
    call viewmode_icon(w%viewmode,itex)

    ! the modes whose cursor is not just the mode glyph in red
    select case (w%viewmode)
    case (vm_movemol,vm_builder_bond)
       tint = col_black
    case (vm_builder_valence)
       ! the ± sign stands in when the asset is missing
       if (itex == 0) txt = "±H"
    case (vm_builder_addatom)
       ! the symbol of the element about to be added, not the tool glyph
       itex = 0
       if (w%vmdata%tooltip_iz > 0) txt = trim(nameguess(w%vmdata%tooltip_iz,.true.))
    end select

  end subroutine cursor_icon

  !> The mode combo of the bar below the view, with a tooltip per mode
  !> (its description and bindings), and the message next to it.
  module subroutine viewmode_bar_display(w)
    use keybindings, only: get_bind_keyname, bindnames,&
       BIND_NUM, group_viewmode_navigation, group_viewmode_select,&
       group_viewmode_movemol, group_viewmode_moveatom, group_viewmode_mdinteract,&
       group_viewmode_objedit, groupbind, BIND_PICKATOM_SELECT, BIND_PICKATOM_ALT, BIND_NAV_MEASURE,&
       BIND_PICKATOM_EXIT, BIND_CANCEL, BIND_NAV_MEASURE_TOGGLE, BIND_VIEWMODE_SELECT,&
       BIND_VIEWMODE_MOVEMOL, BIND_VIEWMODE_MOVEATOM
    use utils, only: iw_combo_simple, iw_tooltip, iw_tooltip_wraptext, iw_text
    use tools_io, only: string
    use param, only: newline
    class(window), intent(inout), target :: w

    integer :: i, isel
    logical :: ch
    character(len=:), allocatable :: viewmode_items, viewmode_tips
    character(len=:), allocatable :: hint, idmsg
    character(len=:), allocatable :: descr, picklbl, altlbl ! unused outputs of viewmode_text

    logical, save :: ttshown = .false. ! tooltip flag

    ! the options of the combo and their tooltips (the description of
    ! the mode and its bindings, readable from the open list without
    ! entering the mode)
    viewmode_items = ""
    viewmode_tips = ""
    do i = 0, vm_NUM
       viewmode_items = viewmode_items // vm_label(i) // c_null_char
       viewmode_tips = viewmode_tips // mode_tooltip(i) // c_null_char
    end do

    ! a window-forced mode is one more entry, selected: picking a
    ! normal mode leaves a window-forced pick, while vm_mdinteract is
    ! re-forced each frame. A mode the user picks is not transient.
    if (w%viewmode < 0) then
       isel = vm_NUM+1
       viewmode_items = viewmode_items // vm_label(w%viewmode) // c_null_char
       viewmode_tips = viewmode_tips // mode_tooltip(w%viewmode) // c_null_char
    else
       isel = w%viewmode
    end if
    call iw_combo_simple("##viewmode",viewmode_items,isel,changed=ch,tooltips=viewmode_tips,&
       ttshown=ttshown,tooltips_nowrap=.true.,tooltips_hltitle=.true.)
    if (ch) then
       w%viewmode = isel
       w%viewmode_transient = .false.
    end if

    ! the hint for the bar
    call viewmode_text(w,w%viewmode,hint,descr,picklbl,altlbl)

    ! Next to the combo, in order of precedence: the prompt of the window
    ! waiting for a pick (a live instruction, so it survives hovering), the
    ! atom under the cursor, then the mode hint. The identity takes the
    ! hint's place instead of being appended to it, so the bar does not
    ! grow while hovering; it is plain, being data rather than an
    ! instruction.
    idmsg = hover_identity(w,w%mousepos_idx)
    if (len_trim(idmsg) == 0) idmsg = cp_hover_identity(w,w%mousepos_cp)
    if (len_trim(idmsg) == 0) idmsg = lat_hover_identity(w,w%mousepos_lat)
    if (len_trim(idmsg) == 0) idmsg = skp_hover_identity(w,w%mousepos_kp)
    if (len_trim(w%errmsg) > 0) then
       ! an edit failed (e.g. a drag that could not be applied): the error
       ! outranks any hint, and stays until the next action clears it
       call bar_message(w%errmsg,danger=.true.)
    elseif (vm_is_owned(w%viewmode) .and. allocated(w%vmdata%msg)) then
       call bar_message(w%vmdata%msg,highlight=.true.)
    elseif (len_trim(idmsg) > 0) then
       ! data ordered by importance, so the window clipping it loses the least
       call iw_text(idmsg,sameline=.true.)
    elseif (len_trim(hint) > 0) then
       call bar_message(hint,highlight=.true.)
    end if

  contains
    !> The tooltip of view mode mode: its name, what it does, and one
    !> line per key or mouse binding in its group, plus the pick actions
    !> and exit gestures of the window-forced modes.
    function mode_tooltip(mode) result(str)
      integer, intent(in) :: mode
      character(len=:), allocatable :: str

      integer :: i, n, ll, mygroup, ihold
      logical :: pickmode, emptyexit
      character(len=:), allocatable :: mdescr, mhint, mpicklbl, maltlbl, exitlbl
      character(len=64) :: keyline(BIND_NUM+6), lblline(BIND_NUM+6) ! group binds + the extra lines below

      pickmode = vm_is_forcedpick(mode)
      ! modes needing an explicit exit-bind tooltip line: the persistent
      ! builder picks (the move modes list theirs through their own group)
      emptyexit = vm_exits_on_empty(mode)
      if (mode == vm_pick_atom .and. mode == w%viewmode) emptyexit = w%vmdata%keepempty
      call viewmode_text(w,mode,mhint,mdescr,mpicklbl,maltlbl)

      ! the keybinding group for this view mode and, for the transient
      ! modes, the key held to enter it; the window-forced pick modes
      ! share the navigation binds (minus measurements)
      ihold = 0
      if (pickmode) then
         mygroup = group_viewmode_navigation
      else
         select case (mode)
         case (vm_navigate)
            mygroup = group_viewmode_navigation
         case (vm_select)
            mygroup = group_viewmode_select
            ihold = BIND_VIEWMODE_SELECT
         case (vm_movemol)
            mygroup = group_viewmode_movemol
            ihold = BIND_VIEWMODE_MOVEMOL
         case (vm_moveatom)
            mygroup = group_viewmode_moveatom
            ihold = BIND_VIEWMODE_MOVEATOM
         case (vm_mdinteract)
            mygroup = group_viewmode_mdinteract
         case (vm_objedit)
            mygroup = group_viewmode_objedit
         case default
            mygroup = 0
         end select
      end if
      ! what the exit gestures do: a window pick is cancelled, the
      ! other forced modes are left
      if (mode == vm_pick_atom .or. mode == vm_pick_bond) then
         exitlbl = "Cancel the pick"
      else
         exitlbl = "Exit mode"
      end if

      ! the lines: the key that enters a transient mode while held, one
      ! per bind in the group (measurements and selection are disabled
      ! in the forced pick modes), then the pick action(s) and the exit
      ! gestures
      n = 0
      if (ihold > 0) then
         n = n + 1
         keyline(n) = trim(get_bind_keyname(ihold))
         lblline(n) = "Hold to enter this mode"
      end if
      do i = 1, BIND_NUM
         if (groupbind(i) /= mygroup) cycle
         if (pickmode .and. (i == BIND_NAV_MEASURE .or. i == BIND_NAV_MEASURE_TOGGLE)) cycle
         n = n + 1
         keyline(n) = trim(get_bind_keyname(i))
         lblline(n) = trim(bindnames(i))
      end do
      if (pickmode) then
         ! what the pick does in this mode, and its alternate action
         ! if it has one; the modes that do nothing mode-specific
         ! with the pick fall back to the generic bind name
         n = n + 1
         keyline(n) = trim(get_bind_keyname(BIND_PICKATOM_SELECT))
         if (len_trim(mpicklbl) > 0) then
            lblline(n) = mpicklbl
         else
            lblline(n) = trim(bindnames(BIND_PICKATOM_SELECT))
         end if
         ! the alternate bind leaves the mode; where it has an action
         ! of its own it does that on an atom and exits off one
         n = n + 1
         keyline(n) = trim(get_bind_keyname(BIND_PICKATOM_ALT))
         if (len_trim(maltlbl) > 0) then
            lblline(n) = trim(maltlbl) // ", or exit elsewhere"
         else
            lblline(n) = exitlbl
         end if
         n = n + 1
         keyline(n) = trim(get_bind_keyname(BIND_CANCEL))
         lblline(n) = exitlbl
      end if
      if (emptyexit) then
         n = n + 1
         keyline(n) = trim(get_bind_keyname(BIND_PICKATOM_EXIT))
         lblline(n) = trim(bindnames(BIND_PICKATOM_EXIT))
      end if
      if (mode == vm_objedit) then
         n = n + 1
         keyline(n) = trim(get_bind_keyname(BIND_CANCEL))
         lblline(n) = exitlbl
      end if

      ! align the key column
      ll = 1
      do i = 1, n
         ll = max(ll,len_trim(keyline(i)))
      end do

      ! the text: the mode name, what the mode does (wrapped at the
      ! tooltip width), then the key table (one binding per line)
      str = vm_label(mode)
      if (len_trim(mdescr) > 0) str = str // newline // iw_tooltip_wraptext(mdescr)
      str = str // newline
      do i = 1, n
         str = str // newline // string(trim(keyline(i)),length=ll+1) // " " // trim(lblline(i))
      end do

    end function mode_tooltip

    !> The name of view mode mode. Move Molecules is shown as Move
    !> Selection while atoms are selected. In the current object editing mode,
    !> the type of the object the tool works on (select and remove), or
    !> of the objects it draws; the name of the mode otherwise.
    function vm_label(mode) result(str)
      use representations, only: repflavor_name
      integer, intent(in) :: mode
      character(len=:), allocatable :: str

      integer :: irep

      str = trim(vmnames(mode))
      if (mode == vm_movemol) then
         if (selection_active(w)) str = "Move Selection"
      end if
      if (mode /= vm_objedit .or. mode /= w%viewmode) return
      if (w%annot%itool <= objtool_kind0) then
         irep = annot_irep(w)
         if (annot_valid(w,irep,0)) &
            str = trim(repflavor_name(w%sc%rep(irep)%flavor))
      elseif (w%annot%itype > 0) then
         str = trim(repflavor_name(annot_flavor(w%annot%itype)))
      end if

    end function vm_label

    !> Write the message str in the bar, cut to vmbar_maxlen characters
    !> with an ellipsis if it is longer (the full text then in a tooltip).
    !> The length is counted in UTF-8 characters, and the cut never falls
    !> inside one.
    subroutine bar_message(str,highlight,danger)
      character(len=*), intent(in) :: str
      logical, intent(in), optional :: highlight, danger

      integer :: i, nc, iend

      ! the first byte of character vmbar_maxlen, if there are more than that
      nc = 0
      iend = 0
      do i = 1, len_trim(str)
         if (iand(ichar(str(i:i)),192) == 128) cycle ! UTF-8 continuation byte
         nc = nc + 1
         if (nc == vmbar_maxlen) iend = i
         if (nc > vmbar_maxlen) exit
      end do
      if (nc <= vmbar_maxlen) then
         call iw_text(trim(str),highlight=highlight,danger=danger,sameline=.true.)
         return
      end if

      ! the first vmbar_maxlen-1 characters, and the ellipsis
      iend = iend - 1
      call iw_text(str(1:iend) // "…",highlight=highlight,danger=danger,sameline=.true.)
      call iw_tooltip(trim(str),ttshown)

    end subroutine bar_message
  end subroutine viewmode_bar_display

  !> Returns whether a pixel should be read from the picking baffer
  !> according to the current view mode and window state.  hover =
  !> whether the view is active and being hovered.
  module function viewmode_activate_picking(w,hover)
    use keybindings, only: is_bind_event, BIND_NAV_MEASURE, BIND_SELECT_MOLECULES_AND_DESELECT,&
       BIND_NAV_MEASURE_TOGGLE, BIND_PICKATOM_SELECT,&
       BIND_PICKATOM_ALT, BIND_PICKATOM_EXIT, BIND_MOVEMOL_EXIT, BIND_MOVEATOM_EXIT,&
       BIND_MDINTERACT_DRAGATOM, BIND_MDINTERACT_MOVEMOL, BIND_MDINTERACT_ROTMOL
    class(window), intent(inout), target :: w
    logical, intent(in) :: hover
    logical :: viewmode_activate_picking

    viewmode_activate_picking = .false.
    if (.not.hover) return

    if (vm_is_forcedpick(w%viewmode)) then
       ! in forced view mode, only the pick binds consume the atom under
       ! the cursor; the exit bind also repicks, so the exit-on-empty-space
       ! gesture never acts on a stale pick
       viewmode_activate_picking = is_bind_event(BIND_PICKATOM_SELECT,norepeat=.true.) .or.&
          (w%viewmode == vm_builder_valence .and. is_bind_event(BIND_PICKATOM_ALT,norepeat=.true.)) .or.&
          is_bind_event(BIND_PICKATOM_EXIT,norepeat=.true.)
    elseif (w%viewmode == vm_mdinteract) then
       ! interactive MD: atoms move every frame and the regular repick is
       ! throttled, so refresh the pick on a grab-bind press so the drag
       ! latches the atom actually under the cursor
       viewmode_activate_picking = is_bind_event(BIND_MDINTERACT_DRAGATOM,norepeat=.true.) .or.&
          is_bind_event(BIND_MDINTERACT_MOVEMOL,norepeat=.true.) .or.&
          is_bind_event(BIND_MDINTERACT_ROTMOL,norepeat=.true.)
    elseif (w%viewmode == vm_navigate) then
       ! navigate -> when measuring, on a double click (to clear the selection),
       ! or on a right/middle button press (to capture the atom under the cursor
       ! for a measurement toggle, resolved on release)
       viewmode_activate_picking = is_bind_event(BIND_NAV_MEASURE) .or.&
          is_bind_event(BIND_SELECT_MOLECULES_AND_DESELECT) .or.&
          is_bind_event(BIND_NAV_MEASURE_TOGGLE)
    elseif (w%viewmode == vm_select .or. w%viewmode == vm_movemol .or. w%viewmode == vm_moveatom) then
       ! select -> on any click, so the atom under the mouse is fresh
       ! move atoms -> on any click, to latch the grabbed atom/molecule;
       ! also on the exit bind (in case it is rebound off the mouse)
       viewmode_activate_picking = any_mouse_clicked() .or.&
          is_bind_event(BIND_MOVEMOL_EXIT,norepeat=.true.) .or. is_bind_event(BIND_MOVEATOM_EXIT,norepeat=.true.)
    elseif (w%viewmode == vm_objedit) then
       ! object editing -> on any click and during a drag, so that the
       ! points snap to the atom actually under the mouse
       viewmode_activate_picking = any_mouse_clicked() .or. w%oe%op /= objop_none
    end if

  end function viewmode_activate_picking

  !> Process the mouse events in the view window, according to the
  !> different view modes. hover = whether the view is active and
  !> being hovered.
  module subroutine viewmode_process_events(w,hover)
    use interfaces_cimgui
    use scenes, only: scene
    use utils, only: translate, rotate, mult, invmult
    use tools_math, only: cross_cfloat, matinv_cfloat, axisangle2mat
    use keybindings, only: is_bind_event, is_bind_mousescroll, BIND_NAV_ROTATE,&
       BIND_NAV_ROTATE_PERP, BIND_PICKATOM_EXIT, BIND_MOVEMOL_EXIT, BIND_MOVEATOM_EXIT,&
       BIND_NAV_TRANSLATE, BIND_NAV_ZOOM, BIND_NAV_RESET, BIND_NAV_MEASURE,&
       BIND_SELECT_MOLECULES_AND_DESELECT, BIND_SELECT_ATOMS,&
       BIND_SELECT_MOLECULES, BIND_MOVEMOL_TRANSLATE, BIND_MOVEMOL_ROTATE,&
       BIND_MOVEMOL_ROTATE_PERP, BIND_MOVEATOM_TRANSLATE,&
       BIND_MDINTERACT_DRAGATOM, BIND_MDINTERACT_MOVEMOL, BIND_MDINTERACT_ROTMOL,&
       BIND_MOVEMOL_CHANGECELL, BIND_MOVEATOM_CHANGECELL,&
       BIND_SELECT_ZOOM, BIND_MDINTERACT_ZOOM, BIND_NAV_MEASURE_TOGGLE,&
       BIND_PICKATOM_SELECT, BIND_PICKATOM_ALT,&
       BIND_CANCEL, BIND_PASTE, bind_mouse_button, BIND_OBJEDIT_DRAW, BIND_OBJEDIT_EXIT,&
       BIND_OBJEDIT_TRANSLATE, BIND_OBJEDIT_ZOOM, BIND_OBJEDIT_CONSTRAIN, BIND_OBJEDIT_NOSNAP,&
       is_bind_mod_held, BIND_EDIT_WHEEL
    use systems, only: nsys, sysc, sys, atlisttype_ncel_frac, lastchange_geometry,&
       lastchange_buildlists, ok_system, sys_init
    use global, only: iunit_bohr
    use gui_main, only: io, ColorHighlightSelectScene
    class(window), intent(inout), target :: w
    logical, intent(in) :: hover

    type(ImVec2) :: texpos, mousepos, pmin, pmax
    integer :: isys, ibedit
    integer(c_int) :: col, ibtn
    logical :: ok, dragged, forcedpick, editexit

    integer(c_int), parameter :: izerob(8) = 0_c_int ! "no bond", for the picks that cannot target one
    integer(c_int), parameter :: izerocp(5) = 0_c_int ! "no critical point", likewise
    integer(c_int), parameter :: izerokp(2) = 0_c_int ! "no special k-point", likewise
    integer(c_int), parameter :: izerolat(4) = 0_c_int ! "no lattice point", likewise

    real(c_float), parameter :: mousesens_zoom0 = 0.15_c_float
    real(c_float), parameter :: mousesens_rot0 = 3._c_float
    real(c_float), parameter :: mousesens_vol0 = 0.05_c_float ! per-notch fractional cell-volume change
    real(c_float), parameter :: selrect_thr = 4._c_float ! click/drag threshold (pixels)

    ! first pass when opened, reset the state
    if (w%firstpass) then
       w%mposlast%x = 0._c_float
       w%mposlast%y = 0._c_float
       w%mpos0_r = 0._c_float
       w%mpos0_l = 0._c_float
       w%oldview = 0._c_float
       w%cpos0_l = 0._c_float
       w%mpos0_s = 0._c_float
       w%mpos0_m = 0._c_float
       w%ilock = ilock_no
       w%selrect_active = .false.
       w%measure_pend = pend_none
    end if

    ! Window-forced pick modes: they behave like navigation (same
    ! camera binds), except that measurements and atom selection are
    ! disabled, a click with the pick bind (press and release without
    ! dragging) delivers the atom under the cursor to the commanding
    ! window, and the cancel keybinding exits/cancels the mode.  Also
    ! exit if the window that commanded the mode is gone.
    forcedpick = vm_is_forcedpick(w%viewmode)
    if (vm_is_owned(w%viewmode)) then
       ! check the commanding window is still active
       ok = (w%vmdata%owner >= 1 .and. w%vmdata%owner <= nwin)
       if (ok) ok = win(w%vmdata%owner)%isinit .and. win(w%vmdata%owner)%isopen
       if (ok) ok = (win(w%vmdata%owner)%uid == w%vmdata%owner_uid)
       ! The cancel keybinding exits/cancels the mode (the result stays
       ! zero). The global cancel handler (process_cancel_bind) already
       ! covers this when a view, builder, or dynamics window is focused,
       ! with MD-stop priority; this check gives the binding global reach.
       if (ok) ok = .not.is_bind_event(BIND_CANCEL,iview=w%id)
       ! the exit bind on empty space also exits the persistent builder
       ! pick modes (not add-atoms, where every click places a fragment)
       ! and the picks that ignore the clicks on nothing
       if (ok .and. (vm_exits_on_empty(w%viewmode) .or. w%vmdata%keepempty)) &
          ok = .not.exit_on_empty(BIND_PICKATOM_EXIT)
       if (.not.ok) then
          call w%viewmode_exit_forced()
          return
       end if
    end if

    ! an in-place move drag leaves the crystal without a consistent symmetry,
    ! environment, or fragment list: close it as soon as the drag is over or
    ! the move mode is gone (the normal release path calls this from the drag
    ! handler; this catches the drag ending any other way). Before the checks
    ! below, which would otherwise skip the rebuild if the scene goes away.
    if (w%ilock == ilock_no .or. &
       (w%viewmode /= vm_movemol .and. w%viewmode /= vm_moveatom)) call moveobj_end_drag(w)

    ! only process if there is an associated system is viewed and scene is initialized
    if (w%isys < 1 .or. w%isys > nsys) return
    if (.not.associated(w%sc)) return
    if (w%sc%isinit < 2) return

    ! release any interactive-dynamics grab whenever the view is not in the
    ! forced MD mode
    if (w%viewmode /= vm_mdinteract) then
       if (w%ilock == ilock_mddrag .or. w%ilock == ilock_mdmovemol .or. w%ilock == ilock_mdrotmol) &
          w%ilock = ilock_no
       sysc(w%isys)%md%drag_iat = 0
       sysc(w%isys)%md%interacting = .false.
    end if

    ! drop any drag carried over from select mode
    if (w%viewmode /= vm_select) then
       w%selrect_active = .false.
    end if

    ! drop any pending press capture whose mode is gone: measure captures
    ! (1/2) and the builder exit capture are only valid in navigation,
    ! pick and alternate-pick captures
    ! (3/4) only in the window-forced pick modes; anything else is a stale
    ! press (e.g. the mode changed or the viewed system switched between
    ! the press and the release) whose release would otherwise fire an
    ! unrelated action later.
    if (w%viewmode == vm_navigate) then
       if (w%measure_pend == pend_pick .or. w%measure_pend == pend_pick_alt) &
          w%measure_pend = pend_none
    elseif (forcedpick) then
       if (w%measure_pend == pend_measure .or. w%measure_pend == pend_measure_sel .or.&
          w%measure_pend == pend_editexit) &
          w%measure_pend = pend_none
    else
       w%measure_pend = pend_none
    end if

    ! paste the clipboard fragment: only with the cursor over the view, at the
    ! mouse position and on the atom underneath if there is one
    if (hover .and. .not.io%WantTextInput .and. ok_system(w%isys,sys_init) .and.&
       is_bind_event(BIND_PASTE,norepeat=.true.,iview=w%id)) then
       call igGetMousePos(mousepos)
       texpos = mousepos
       call w%mousepos_to_texpos(texpos)
       call paste_clipboard_fragment(w%isys,w%id,(/texpos%x,texpos%y/),w%mousepos_idx(1))
       if (associated(w%sc)) w%sc%nextbuildlists_fixcam = .true.
       w%forcerender = .true.
    end if

    ! process mode-specific events
    if (w%viewmode == vm_objedit) then
       ! draw and edit objects with the tool of the view (w%annot)
       call objedit_events()
    elseif (w%viewmode == vm_navigate .or. forcedpick) then
       ! navigation mode
       call igGetMousePos(mousepos)
       texpos = mousepos
       call w%mousepos_to_texpos(texpos)

       ! camera controls: zoom, pan, rotate, perpendicular-rotate. While
       ! the builder edits a measurement of this system, the wheel steps
       ! the measurement and does not zoom
       if (.not.edit_wheel()) call cam_zoom(BIND_NAV_ZOOM)
       call cam_translate(BIND_NAV_TRANSLATE)
       call cam_rotate(BIND_NAV_ROTATE)
       call cam_perp(BIND_NAV_ROTATE_PERP)

       ! reset the view; in the valence builder mode, not with the cursor
       ! on an atom, because a rapid succession of alternate picks (removing
       ! hydrogens) would trigger the double-click reset mid-editing
       if (hover .and. is_bind_event(BIND_NAV_RESET,.false.,iview=w%id)) then
          if (.not.(w%viewmode == vm_builder_valence .and. w%mousepos_idx(1) > 0)) then
             call w%sc%reset()
             w%forcerender = .true.
          end if
       end if

       ! A geometry edit session, or a cell tool on display, in a
       ! builder of this view claims the exit clicks, which end it: the
       ! measure bind (for the cell tool, on empty space) and the
       ! measure toggle bind
       editexit = .false.
       if (hover .and. .not.forcedpick) then
          ibedit = builder_editing()
          if (ibedit > 0 .or. builder_celltool() > 0) then
             if (ibedit > 0) then
                ok = is_bind_event(BIND_NAV_MEASURE,iview=w%id)
             else
                ok = exit_on_empty(BIND_NAV_MEASURE)
             end if
             if (ok) then
                call builder_exit()
                editexit = .true.
             elseif (is_bind_event(BIND_NAV_MEASURE_TOGGLE,iview=w%id)) then
                if (bind_mouse_button(BIND_NAV_MEASURE_TOGGLE) >= 0) then
                   w%measure_pend = pend_editexit
                   w%press_p0 = mousepos
                else
                   call builder_exit()
                end if
                editexit = .true.
             end if
          end if
       end if

       ! atom selection and measurements are disabled in the forced pick modes
       if (.not.forcedpick .and. .not.editexit) then
          ! atom selection
          if (hover .and. is_bind_event(BIND_NAV_MEASURE,iview=w%id)) then
             call w%sc%select_atom(w%mousepos_anchor)
             w%forcerender = .true.
          end if

          ! measurement: with 1-3 atoms selected, the measure binding on another
          ! atom toggles the corresponding measurement (distance/angle/dihedral) --
          ! the same click again removes it. On empty space, it toggles the
          ! measurement made of the 2-4 selected atoms. For a mouse-button binding,
          ! capture the atom on the press (while the view is still hovered) and
          ! resolve on release only if the cursor did not drag (so a right drag
          ! still pans the camera and the right-double click still resets the
          ! view); for a non-mouse binding there is no drag to disambiguate, so
          ! act at once.
          if (hover .and. is_bind_event(BIND_NAV_MEASURE_TOGGLE,iview=w%id)) then
             if (w%mousepos_anchor(1) /= 0) then
                if (bind_mouse_button(BIND_NAV_MEASURE_TOGGLE) >= 0) then
                   w%measure_pend = pend_measure
                   w%measure_pend_idx = w%mousepos_anchor
                   w%press_p0 = mousepos
                else
                   call w%sc%toggle_measurement(w%mousepos_anchor)
                   w%forcerender = .true.
                end if
             elseif (w%sc%nmsel >= 2) then
                if (bind_mouse_button(BIND_NAV_MEASURE_TOGGLE) >= 0) then
                   w%measure_pend = pend_measure_sel
                   w%press_p0 = mousepos
                else
                   call w%sc%toggle_measurement_sel()
                   w%forcerender = .true.
                end if
             end if
          end if
       elseif (forcedpick) then
          ! forced pick modes: capture the atom under the cursor (possibly
          ! none) on a pick-bind press, resolved on release if the cursor
          ! did not drag past the threshold (so a left/right drag still
          ! rotates/pans the camera). The alternate pick bind leaves the
          ! mode, except on an atom in the valence mode, where it removes
          ! a hydrogen instead. For a non-mouse bind there is no drag to
          ! disambiguate, so deliver at once (once per press: norepeat).
          if (hover .and. is_bind_event(BIND_PICKATOM_SELECT,norepeat=.true.,iview=w%id)) then
             if (bind_mouse_button(BIND_PICKATOM_SELECT) >= 0) then
                w%measure_pend = pend_pick
                w%measure_pend_idx = w%mousepos_idx
                w%measure_pend_bidx = w%mousepos_bidx
                w%measure_pend_cp = w%mousepos_cp
                w%measure_pend_lat = w%mousepos_lat
                w%measure_pend_kp = w%mousepos_kp
                w%press_p0 = mousepos
             else
                call deliver_pick(w%mousepos_idx(1:4),w%mousepos_bidx,w%mousepos_cp,w%mousepos_lat,&
                   w%mousepos_kp,.false.)
             end if
          elseif (hover .and. is_bind_event(BIND_PICKATOM_ALT,norepeat=.true.,iview=w%id)) then
             if (bind_mouse_button(BIND_PICKATOM_ALT) >= 0) then
                w%measure_pend = pend_pick_alt
                w%measure_pend_idx = w%mousepos_idx
                w%measure_pend_bidx = w%mousepos_bidx
                w%press_p0 = mousepos
             else
                if (resolve_alt_pick(w%mousepos_idx(1:4))) return
             end if
          end if
       end if
       ! resolve the pending (mouse) measurement or pick on release (runs even
       ! when hover is off, e.g. while a camera-drag lock is held); a drag past
       ! the threshold cancels. The button is looked up once and guarded (>= 0)
       ! so a bind that is no longer a mouse button never reaches
       ! igIsMouseReleased with -1.
       if (w%measure_pend /= pend_none) then
          call igGetMousePos(mousepos)
          ibtn = -1_c_int
          if (w%measure_pend == pend_measure .or. w%measure_pend == pend_measure_sel .or.&
             w%measure_pend == pend_editexit) &
             ibtn = bind_mouse_button(BIND_NAV_MEASURE_TOGGLE)
          if (w%measure_pend == pend_pick) ibtn = bind_mouse_button(BIND_PICKATOM_SELECT)
          if (w%measure_pend == pend_pick_alt) ibtn = bind_mouse_button(BIND_PICKATOM_ALT)
          if (ibtn < 0) then
             w%measure_pend = pend_none
          elseif (igIsMouseReleased(ibtn)) then
             if (abs(mousepos%x-w%press_p0%x) <= selrect_thr .and.&
                 abs(mousepos%y-w%press_p0%y) <= selrect_thr) then
                if (w%measure_pend == pend_measure) then
                   call w%sc%toggle_measurement(w%measure_pend_idx)
                   w%forcerender = .true.
                elseif (w%measure_pend == pend_measure_sel) then
                   call w%sc%toggle_measurement_sel()
                   w%forcerender = .true.
                elseif (w%measure_pend == pend_pick) then
                   call deliver_pick(w%measure_pend_idx(1:4),w%measure_pend_bidx,w%measure_pend_cp,&
                      w%measure_pend_lat,w%measure_pend_kp,.false.)
                elseif (w%measure_pend == pend_pick_alt) then
                   w%measure_pend = pend_none
                   if (resolve_alt_pick(w%measure_pend_idx(1:4))) return
                elseif (w%measure_pend == pend_editexit) then
                   call builder_exit()
                end if
             end if
             w%measure_pend = pend_none
          end if
       end if

       ! double click on empty space clears the selection (a critical
       ! point under the cursor is not empty space)
       if (.not.forcedpick .and. .not.editexit .and. hover .and.&
          is_bind_event(BIND_NAV_MEASURE,iview=w%id) .and. w%mousepos_idx(1) == 0 .and.&
          w%mousepos_cp(1) == 0 .and. w%mousepos_lat(4) == 0 .and. w%mousepos_kp(1) == 0) then
          call sysc(w%isys)%highlight_clear(.false.)
          w%forcerender = .true.
       end if
    elseif (w%viewmode == vm_mdinteract) then
       ! forced interactive-dynamics mode: grab the atom/molecule under the
       ! cursor first (the grabs take priority and latch a lock), then run the
       ! camera controls keyed to this mode's own binds, so a drag on empty space
       ! rotates/pans/spins the camera and the wheel zooms.
       isys = w%isys

       call igGetMousePos(mousepos)
       texpos = mousepos
       call w%mousepos_to_texpos(texpos)

       call md_atom_drag()
       call md_mol_move()
       call md_mol_rotate()

       call cam_zoom(BIND_MDINTERACT_ZOOM)
       call cam_translate(BIND_MDINTERACT_MOVEMOL)
       call cam_rotate(BIND_MDINTERACT_DRAGATOM)
       call cam_perp(BIND_MDINTERACT_ROTMOL)
    elseif (w%viewmode == vm_select) then
       ! select mode
       isys = w%isys
       call igGetMousePos(mousepos)

       ! mouse wheel zooms the camera (no other camera controls, so the left
       ! drag is free for the rubber-band selection)
       call cam_zoom(BIND_SELECT_ZOOM)

       ! select the whole fragment under the mouse with either a right click or
       ! a left double click; a single left click starts a potential rubber band
       if (hover) then
          if (is_bind_event(BIND_SELECT_MOLECULES_AND_DESELECT,iview=w%id)) then
             if (w%mousepos_idx(1) > 0) then
                ! the first click of the pair already toggled this single atom on
                ! its release; undo it before toggling the fragment
                call toggle_cellatoms((/w%mousepos_idx(1)/))
                call toggle_fragment(w%mousepos_idx(1))
             else
                ! double click on empty space clears the selection
                call sysc(isys)%highlight_clear(.false.)
             end if
             w%selrect_active = .false.
             w%forcerender = .true.
          elseif (is_bind_event(BIND_SELECT_MOLECULES,iview=w%id) .and. w%mousepos_idx(1) > 0) then
             call toggle_fragment(w%mousepos_idx(1))
             w%selrect_active = .false.
             w%forcerender = .true.
          elseif (is_bind_event(BIND_SELECT_ATOMS,iview=w%id)) then
             ! left click: start a potential rubber-band drag
             w%selrect_active = .true.
             w%press_p0 = mousepos
          end if
       end if

       ! left drag/release: rubber-band rectangle or single-atom toggle
       if (w%selrect_active) then
          dragged = abs(mousepos%x-w%press_p0%x) > selrect_thr .or.&
             abs(mousepos%y-w%press_p0%y) > selrect_thr
          if (is_bind_event(BIND_SELECT_ATOMS,.true.,iview=w%id)) then
             ! draw the rubber band once dragged beyond the click/drag threshold
             if (dragged) then
                pmin%x = min(w%press_p0%x,mousepos%x)
                pmin%y = min(w%press_p0%y,mousepos%y)
                pmax%x = max(w%press_p0%x,mousepos%x)
                pmax%y = max(w%press_p0%y,mousepos%y)
                ! translucent fill plus a slightly darker border
                col = igGetColorU32_Vec4(ImVec4(ColorHighlightSelectScene(1),&
                   ColorHighlightSelectScene(2),ColorHighlightSelectScene(3),0.3_c_float))
                call ImDrawList_AddRectFilled(igGetWindowDrawList(),pmin,pmax,col,0._c_float,0_c_int)
                col = igGetColorU32_Vec4(ImVec4(0.6_c_float*ColorHighlightSelectScene(1),&
                   0.6_c_float*ColorHighlightSelectScene(2),0.6_c_float*ColorHighlightSelectScene(3),0.8_c_float))
                call ImDrawList_AddRect(igGetWindowDrawList(),pmin,pmax,col,0._c_float,0_c_int,1.5_c_float)
             end if
          else
             ! mouse released: a drag selects a rectangle, a static click toggles one atom
             if (dragged) then
                call select_in_rect(w%press_p0,mousepos)
             elseif (w%mousepos_idx(1) > 0) then
                call toggle_cellatoms((/w%mousepos_idx(1)/))
             end if
             w%selrect_active = .false.
             w%forcerender = .true.
          end if
       end if
    elseif (w%viewmode == vm_movemol) then
       ! move-molecules mode: rigidly drag the molecule/atom under the cursor,
       ! preserving the bonding; with atoms selected at the press, the drag
       ! moves the selection instead, wherever it starts

       ! the exit bind on empty space exits back to navigation
       if (exit_on_empty(BIND_MOVEMOL_EXIT)) then
          call viewmode_to_navigate(w)
          return
       end if

       isys = w%isys
       call igGetMousePos(mousepos)
       texpos = mousepos
       call w%mousepos_to_texpos(texpos)

       ! change cell (crystal) / zoom camera (molecule)
       call moveobj_scroll(BIND_MOVEMOL_CHANGECELL)

       ! translate (right mouse): whole molecule if the fragment is discrete,
       ! otherwise just the single atom; the grabbed atom stays under the cursor
       call moveobj_translate(BIND_MOVEMOL_TRANSLATE,ilock_right,w%mpos0_r,.true.)

       ! rotate the molecule about its COM (left mouse), discrete fragments only
       call movemol_rotate()

       ! rotate the molecule about the screen-perpendicular axis (middle mouse),
       ! discrete fragments only
       call movemol_rotate_perp()
    elseif (w%viewmode == vm_moveatom) then
       ! move-atoms mode: left- or right-drag translates the single atom under
       ! the cursor (never the whole molecule); scroll resizes the cell (crystals)

       ! the exit bind on empty space exits back to navigation
       if (exit_on_empty(BIND_MOVEATOM_EXIT)) then
          call viewmode_to_navigate(w)
          return
       end if

       isys = w%isys
       call igGetMousePos(mousepos)
       texpos = mousepos
       call w%mousepos_to_texpos(texpos)

       ! change cell (crystal) / zoom camera (molecule)
       call moveobj_scroll(BIND_MOVEATOM_CHANGECELL)

       ! translate the single atom under the cursor (left mouse)
       call moveobj_translate(BIND_MOVEATOM_TRANSLATE,ilock_left,w%mpos0_l,.false.)
    end if

    ! if this is a transient view mode, reset to default (navigation); the
    ! window-forced modes are never transient (viewmode_set_forced clears
    ! the flag), hence the viewmode >= 0 guard
    if (w%viewmode_transient .and. w%viewmode >= 0) &
       call viewmode_to_navigate(w)

  contains
    !> The object editing view mode (vm_objedit): draw new items, and
    !> select, edit or remove the existing ones, with the tool of the
    !> view (w%annot), armed in its annotation row or in the toolbar of an
    !> object editor. This reads the input common to all object types
    !> (the camera binds, the mouse, the draw/constrain/exit binds), finds
    !> the object the tool works on, and hands the input to the handler
    !> of its type. A drawing tool works on an object of its type, made
    !> with the first press if there is none; the select and remove tools
    !> work on the object whose item is under the press. The exit bind,
    !> if the handler did not use it and nothing is in progress, turns
    !> the tool off (back to navigation).
    subroutine objedit_events()
      use representations, only: representation, reptype_planar, reptype_shapes, reptype_text,&
         reptype_measure, reptype_axes

      type(representation), pointer :: r
      type(objedit_input) :: inp
      integer :: irep, i
      integer(c_int) :: ibtnd, ibtne
      real*8 :: dx, dy
      logical :: hit, created, fb0, isclick

      inp%itool = w%annot%itool
      if (inp%itool == objtool_none .or. .not.associated(w%sc)) then
         w%oe%op = objop_none
         w%oe%rpress = .false.
         w%oe%cpress = .false.
         call w%viewmode_exit_forced()
         return
      end if

      ! camera controls of this mode
      call igGetMousePos(mousepos)
      texpos = mousepos
      call w%mousepos_to_texpos(texpos)
      call cam_zoom(BIND_OBJEDIT_ZOOM)
      call cam_translate(BIND_OBJEDIT_TRANSLATE)

      ! the mouse in the NDC of the render buffer (no motion if ImGui has
      ! no mouse position), and the NDC size of a screen pixel
      if (abs(mousepos%x) > 1e20_c_float .or. abs(mousepos%y) > 1e20_c_float) then
         inp%xm = w%oe%x0
      else
         inp%xm(1) = 2d0 * texpos%x / w%FBOside - 1d0
         inp%xm(2) = 2d0 * texpos%y / w%FBOside - 1d0
      end if
      inp%hover = hover
      inp%tex = real(0.5d0 * (inp%xm + 1d0) * w%FBOside,c_float)
      dx = w%v_rmax%x - w%v_rmin%x
      dy = w%v_rmax%y - w%v_rmin%y
      inp%pxs = 2d0 / max(dx,dy,1d0)
      inp%constrain = is_bind_mod_held(BIND_OBJEDIT_CONSTRAIN)
      inp%nosnap = is_bind_mod_held(BIND_OBJEDIT_NOSNAP)

      ! the draw and exit binds are tested at the button level when they
      ! are mouse buttons: the press works with the constrain modifier
      ! held, and the exit acts on a click (press and release without
      ! dragging), since a drag with it may move the camera
      ibtnd = bind_mouse_button(BIND_OBJEDIT_DRAW)
      ibtne = bind_mouse_button(BIND_OBJEDIT_EXIT)
      if (ibtnd >= 0) then
         inp%press = hover .and. igIsMouseClicked(ibtnd,.false._c_bool)
         inp%down = igIsMouseDown(ibtnd)
         if (inp%press) inp%dbl = igIsMouseDoubleClicked(ibtnd)
      else
         inp%press = hover .and. is_bind_event(BIND_OBJEDIT_DRAW,norepeat=.true.,iview=w%id)
         inp%down = is_bind_event(BIND_OBJEDIT_DRAW,held=.true.,iview=w%id)
      end if
      if (ibtne >= 0) then
         if (hover .and. igIsMouseClicked(ibtne,.false._c_bool)) then
            w%oe%rpress = .true.
            w%oe%rmoved = .false.
            w%oe%xr0 = inp%xm
         elseif (w%oe%rpress) then
            if (norm2(inp%xm - w%oe%xr0) > objedit_drag_px * inp%pxs) w%oe%rmoved = .true.
            if (igIsMouseReleased(ibtne)) then
               w%oe%rpress = .false.
               inp%exitev = .not.w%oe%rmoved
            end if
         end if
      else
         inp%exitev = hover .and. is_bind_event(BIND_OBJEDIT_EXIT,norepeat=.true.,iview=w%id)
      end if

      ! a tool that acts on a click alone gets it on release, if the
      ! mouse did not move past the drag threshold since the press; past
      ! it, the drag rotates the camera, as in navigation. The select
      ! and remove tools work the same way when the press grabs nothing
      ! in any of the objects edited in the view, and a double click
      ! there (both presses on empty space: not the second press of a
      ! double click that removed an item) turns them off. The click is
      ! delivered at the position of the press. A rotation in progress
      ! ends on release even if the tool changed.
      isclick = objtool_isclick(w%annot%itype,inp%itool)
      if (.not.isclick .and. inp%press .and. w%oe%op == objop_none .and. w%ilock /= ilock_left .and.&
         (inp%itool == objtool_select .or. inp%itool == objtool_remove)) then
         isclick = .true.
         do i = 1, w%sc%nrep
            if (.not.annot_valid(w,i,0)) cycle
            if (w%objedit_hit(w%sc%rep(i),inp)) then
               isclick = .false.
               exit
            end if
         end do
         ! a double click on empty space turns the tool off
         if (isclick .and. inp%dbl .and. w%oe%cempty) then
            call w%annot_set_tool(0,objtool_none,0)
            return
         end if
         w%oe%cempty = isclick
      end if
      if (w%ilock == ilock_left) then
         call cam_rotate(BIND_NAV_ROTATE)
      elseif (isclick .or. w%oe%cpress) then
         if (inp%press) then
            w%oe%cpress = .true.
            w%oe%xc0 = inp%xm
            inp%press = .false.
         elseif (w%oe%cpress) then
            if (.not.inp%down) then
               w%oe%cpress = .false.
               inp%press = hover
               inp%xm = w%oe%xc0
               inp%tex = real(0.5d0 * (inp%xm + 1d0) * w%FBOside,c_float)
            elseif (norm2(inp%xm - w%oe%xc0) > objedit_drag_px * inp%pxs) then
               w%oe%cpress = .false.
               call cam_rotate(BIND_NAV_ROTATE,start=hover)
            end if
         end if
      else
         w%oe%cpress = .false.
      end if

      ! the atom tools edit the styles of the scene, not one object
      if (w%annot%itype == reptype_atoms .and. inp%itool > objtool_kind0) then
         fb0 = w%sc%forcebuildlists
         w%sc%forcebuildlists = .false.
         call w%atomtool_events(inp)
         call objedit_undo_commit(fb0)
         if (inp%exitev .and. w%oe%op == objop_none) &
            call w%annot_set_tool(0,objtool_none,0)
         return
      end if

      ! the object the tool works on
      irep = annot_irep(w)
      hit = .false.
      created = .false.
      if (inp%itool == objtool_select .or. inp%itool == objtool_remove) then
         ! a press goes to the current object if it grabs something there,
         ! else to the first other one where it does
         if (.not.annot_valid(w,irep,0)) irep = 0
         if (inp%press .and. w%oe%op == objop_none) then
            if (irep > 0) hit = w%objedit_hit(w%sc%rep(irep),inp)
            if (.not.hit) then
               do i = 1, w%sc%nrep
                  if (i == irep .or. .not.annot_valid(w,i,0)) cycle
                  if (w%objedit_hit(w%sc%rep(i),inp)) then
                     if (irep > 0) call annot_unselect(w%sc%rep(irep))
                     irep = i
                     hit = .true.
                     exit
                  end if
               end do
            end if
            ! a press on empty space: the axes have no selected item, so
            ! they are deselected by not being the current object
            if (.not.hit .and. irep > 0) then
               if (w%sc%rep(irep)%type == reptype_axes) irep = 0
            end if
         end if
      elseif (w%annot%newrep .or. .not.annot_valid(w,irep,w%annot%itype)) then
         ! a drawing tool without its object: made with the first press
         irep = 0
         if (inp%press) then
            call w%sc%add_representation(w%annot%itype,annot_flavor(w%annot%itype),id=irep)
            w%annot%newrep = .false.
            created = .true.
         end if
      end if
      call w%annot%rref%set(w%sc,irep)

      ! the handler of the object type; a change it makes flags the
      ! scene for a rebuild (that of a new object does not count: the
      ! object comes with the first change, or goes away)
      fb0 = w%sc%forcebuildlists
      w%sc%forcebuildlists = .false.
      if (irep > 0) then
         r => w%sc%rep(irep)
         select case (r%type)
         case (reptype_planar)
            call w%planar_events(r,inp)
         case (reptype_shapes)
            call w%shapes_events(r,inp)
         case (reptype_text)
            call w%text_events(r,inp)
         case (reptype_measure)
            call w%measure_events(r,inp)
         case (reptype_axes)
            call w%axes_events(r,inp)
         end select

         ! a double click on an item with the select tool opens the editor
         ! of its object (the text handler sends the keyboard to its box)
         if (hit .and. inp%dbl .and. inp%itool == objtool_select .and. r%type /= reptype_text) &
            call w%annot_edit_object()

         ! an object made by this press that got nothing from it (a click
         ! on empty space, the first atom of a measurement) goes away
         ! again, along with its number in the object names
         if (created .and. w%oe%op == objop_none .and. annot_empty(r)) then
            w%sc%icount(r%flavor) = w%sc%icount(r%flavor) - 1
            call r%end()
            w%annot%rref = rep_ref()
         end if
      end if
      call objedit_undo_commit(fb0)

      ! the exit bind, if the handler did not use it
      if (inp%exitev .and. w%oe%op == objop_none) &
         call w%annot_set_tool(0,objtool_none,0)

    end subroutine objedit_events

    !> After the handler of the object editing mode (vm_objedit): if it
    !> changed the scene (flagged it for a rebuild), note the change for
    !> the undo history of the system (main views; the frames of a drag
    !> make one state, captured when it is released). The rebuild flag
    !> the scene had before the handler (fb0) is kept.
    subroutine objedit_undo_commit(fb0)
      logical, intent(in) :: fb0

      logical :: changed

      changed = w%sc%forcebuildlists
      w%sc%forcebuildlists = fb0 .or. changed
      if (changed) call w%sc%undo_note(objedit_undo_label(w%annot%itype,w%annot%itool))

    end subroutine objedit_undo_commit

    !> The builder window running a geometry edit session on the system
    !> this view shows, or 0 if there is none.
    function builder_editing() result(ib)
      integer :: ib

      integer :: i

      ib = 0
      do i = 1, nwin
         if (.not.win(i)%isinit .or. .not.win(i)%isopen) cycle
         if (win(i)%type /= wintype_builder) cycle
         if (win(i)%edit_kind == 0) cycle
         if (.not.win(i)%edit_sys%is(w%isys)) cycle
         ib = i
         return
      end do

    end function builder_editing

    !> The builder window of this view that has a cell tool with a
    !> panel on display (builder_tool above it_edit), or 0 if there is
    !> none.
    function builder_celltool() result(ib)
      integer :: ib

      integer :: i

      ib = 0
      do i = 1, nwin
         if (.not.win(i)%isinit .or. .not.win(i)%isopen) cycle
         if (win(i)%type /= wintype_builder) cycle
         if (win(i)%builder_tool <= it_edit) cycle
         if (win(i)%anchor_view() /= w%id) cycle
         ib = i
         return
      end do

    end function builder_celltool

    !> End what claims the exit clicks in a builder of this view: its
    !> geometry edit session or else its cell tool on display.
    subroutine builder_exit()
      integer :: ib

      ib = builder_editing()
      if (ib > 0) then
         call win(ib)%edit_stop()
      else
         ib = builder_celltool()
         if (ib > 0) win(ib)%builder_tool = it_none
      end if

    end subroutine builder_exit

    ! whether the given view-mode exit bind fired on empty space this
    ! frame (the exit gesture for the move modes and the persistent
    ! builder pick modes)
    function exit_on_empty(bindid)
      integer, intent(in) :: bindid
      logical :: exit_on_empty

      ! a bond, a critical point or a lattice point under the cursor is not empty space,
      ! even though they leave mousepos_idx zero: without this a
      ! double-click meant to cycle a bond order twice would also leave
      ! the mode
      exit_on_empty = hover .and. is_bind_event(bindid,norepeat=.true.,iview=w%id) .and.&
         w%mousepos_idx(1) == 0 .and. w%mousepos_bidx(1) == 0 .and. w%mousepos_cp(1) == 0 .and.&
         w%mousepos_lat(4) == 0 .and. w%mousepos_kp(1) == 0

    end function exit_on_empty

    ! Resolve a completed alternate pick Returns .true. if the mode
    ! was left, so the caller stops processing events for a mode that
    ! is no longer active.
    function resolve_alt_pick(idx) result(exited)
      integer(c_int), intent(in) :: idx(4)
      logical :: exited

      exited = .not.(w%viewmode == vm_builder_valence .and. idx(1) > 0)
      if (exited) then
         call w%viewmode_exit_forced()
      else
         call deliver_pick(idx,izerob,izerocp,izerolat,izerokp,.true.)
      end if

    end function resolve_alt_pick

    ! Deliver a completed pick to the commanding window. bidx is the bond
    ! under the cursor, used by the bond modes; idx the atom, used by the
    ! rest (the two are mutually exclusive); cp the critical point (as
    ! mousepos_cp) and lat the lattice point (as mousepos_lat), delivered
    ! with an empty-space click. Pick-bond
    ! mode: deliver the bond (or nothing = cancelled; or, if the window
    ! accepts positions, the click as an empty-space one) and exit the
    ! mode. Pick-atom mode: deliver the atom (or zero = clicked on empty
    ! space = cancelled) and exit the mode. Persistent builder modes:
    ! deliver only a real atom (add-atoms also delivers empty-space
    ! clicks, with the click position), flag whether the main or the
    ! alternate pick bind fired, and stay in the mode for successive
    ! edits.
    subroutine deliver_pick(idx,bidx,cp,lat,kp,alt)
      integer(c_int), intent(in) :: idx(4)
      integer(c_int), intent(in) :: bidx(8)
      integer(c_int), intent(in) :: cp(5)
      integer(c_int), intent(in) :: lat(4)
      integer(c_int), intent(in) :: kp(2)
      logical, intent(in) :: alt

      logical :: deliver

      if (w%viewmode == vm_pick_bond) then
         ! a window is waiting for one bond: deliver it and end the mode. A
         ! click that hit no bond aborts the pick (flag stays 0), unless
         ! the commanding window accepts a position instead: then the
         ! click is delivered as an empty-space click of vm_pick_atom (the
         ! atoms only occlude in the bond pick render, so there is no atom)
         w%vmdata%bidx = 0
         w%vmdata%idx = 0
         w%vmdata%cpidx = 0
         w%vmdata%latidx = 0
         if (.not.alt) then
            if (bidx(1) > 0) then
               w%vmdata%bidx = bidx
               w%vmdata%flag = 1
            elseif (w%vmdata%acceptempty) then
               w%vmdata%flag = 1
               w%vmdata%xpos = (/texpos%x,texpos%y/)
            end if
         end if
         call viewmode_to_navigate(w)
      elseif (w%viewmode == vm_builder_bondremove .or. w%viewmode == vm_builder_bondorder) then
         ! the builder bond tools: deliver the bond and stay in the mode. Atom
         ! hits are ignored, there being nothing to do with them here
         if (bidx(1) > 0 .and. .not.alt) then
            w%vmdata%bidx = bidx
            w%vmdata%flag = 1
         end if
      elseif (w%viewmode == vm_pick_atom) then
         ! deliver the atom if there is one. An empty-space click is
         ! delivered (idx = 0, with the click position in texture
         ! coordinates for unprojection via view_click_frame) only if the
         ! commanding window accepts it; otherwise it aborts the pick
         ! (flag stays 0). A window that accepts positions also gets the
         ! critical point (cpidx) or the lattice point (latidx) under the
         ! cursor. The mode ends either way, unless the window asked for
         ! the clicks on nothing to be ignored (keepempty).
         w%vmdata%idx = 0
         w%vmdata%bidx = 0
         w%vmdata%cpidx = 0
         w%vmdata%latidx = 0
         w%vmdata%kpidx = 0
         if (w%vmdata%latonly) then
            ! only a lattice point (or a special k-point, in reciprocal
            ! space) is delivered; anything else aborts
            w%vmdata%latidx = lat
            w%vmdata%kpidx = kp
            deliver = (lat(4) > 0 .or. kp(1) > 0)
         else
            if (idx(1) > 0) w%vmdata%idx = idx
            if (idx(1) == 0 .and. w%vmdata%acceptempty) then
               w%vmdata%cpidx = cp
               w%vmdata%latidx = lat
               w%vmdata%kpidx = kp
            end if
            deliver = (idx(1) > 0 .or. w%vmdata%acceptempty)
         end if
         if (deliver) then
            w%vmdata%flag = 1
            w%vmdata%xpos = (/texpos%x,texpos%y/)
         elseif (w%vmdata%keepempty) then
            return
         end if
         call viewmode_to_navigate(w)
      elseif (w%viewmode == vm_builder_addatom .or. w%viewmode == vm_builder_addfragment) then
         ! deliver the click position (texture coordinates), even on empty
         ! space, plus the atom under the cursor if any
         if (.not.alt) then
            w%vmdata%idx = 0
            if (idx(1) > 0) w%vmdata%idx = idx
            w%vmdata%flag = 1
            w%vmdata%xpos = (/texpos%x,texpos%y/)
         end if
      elseif (idx(1) > 0) then
         w%vmdata%idx = idx
         w%vmdata%flag = merge(2,1,alt)
      end if
    end subroutine deliver_pick

    ! adimensional scroll amount for the given bind: from the mouse wheel, or
    ! from a held key + vertical drag (latched via ilock_scroll). Shared by the
    ! camera zoom and the move-mode change-cell scroll.
    subroutine scroll_amount(bindid,delta)
      integer, intent(in) :: bindid
      real(c_float), intent(out) :: delta

      logical :: mine

      ! the latch belongs to the bind that took it (several binds poll
      ! this routine in a frame)
      mine = (w%ilock == ilock_scroll .and. w%ilock_scroll_bind == bindid)
      delta = 0._c_float
      if (hover.and.(w%ilock == ilock_no .or. mine).and. is_bind_event(bindid,.false.,iview=w%id)) then
         if (is_bind_mousescroll(bindid)) then
            delta = io%MouseWheel
         else
            w%mpos0_s = mousepos%y
            w%ilock = ilock_scroll
            w%ilock_scroll_bind = bindid
         end if
      elseif (mine) then
         if (is_bind_event(bindid,.true.,iview=w%id)) then
            ! 10/a to make it adimensional
            delta = (w%mpos0_s-mousepos%y) * (10._c_float / w%FBOside)
            w%mpos0_s = mousepos%y
         else
            w%ilock = ilock_no
         end if
      end if
    end subroutine scroll_amount

    ! Hand the scroll of BIND_EDIT_WHEEL to the builder's edit session
    ! on this system, if there is one with an atom set to move and its
    ! panel is being drawn (it consumes the notches): the notches
    ! accumulate on the builder window, which applies them on its next
    ! frame. Returns whether the bind took the input, so the camera
    ! zoom (usually the same wheel) stays out of it. Not in the forced
    ! pick modes, where the measurement gestures are off.
    function edit_wheel() result(taken)
      logical :: taken

      integer :: ib
      real(c_float) :: delta

      taken = .false.
      if (forcedpick) return
      if (.not.(hover .or. w%ilock == ilock_scroll)) return
      ib = builder_editing()
      if (ib == 0) return
      if (.not.win(ib)%builder_shown) return
      if (all(win(ib)%edit_imove == 0)) return
      call scroll_amount(BIND_EDIT_WHEEL,delta)
      taken = (delta /= 0._c_float) .or.&
         (w%ilock == ilock_scroll .and. w%ilock_scroll_bind == BIND_EDIT_WHEEL)
      if (delta /= 0._c_float) win(ib)%edit_wheel = win(ib)%edit_wheel + dble(delta)

    end function edit_wheel

    ! zoom the camera with the given bind (mouse scroll, or held key + vertical drag)
    subroutine cam_zoom(bindid)
      integer, intent(in) :: bindid
      real(c_float) :: ratio

      call scroll_amount(bindid,ratio)
      if (ratio /= 0._c_float) then
         ratio = min(max(mousesens_zoom0*ratio,-0.99999_c_float),0.9999_c_float)
         call w%sc%cam_zoom(ratio)
         w%forcerender = .true.
      end if
    end subroutine cam_zoom

    ! translate/pan the camera by dragging with the given bind
    subroutine cam_translate(bindid)
      integer, intent(in) :: bindid
      real(c_float) :: vnew(3), vold(3), xc(3)

      if (hover.and.is_bind_event(bindid,.false.,iview=w%id).and.(w%ilock == ilock_no.or.w%ilock == ilock_right)) then
         call depth_anchor(w%mpos0_r)
         w%oldview = w%sc%view
         w%ilock = ilock_right
         w%mposlast = mousepos
      elseif (w%ilock == ilock_right) then
         call igSetMouseCursor(ImGuiMouseCursor_Hand)
         if (is_bind_event(bindid,.true.,iview=w%id)) then
            if (mousepos%x /= w%mposlast%x .or. mousepos%y /= w%mposlast%y) then
               vnew = (/texpos%x,texpos%y,w%mpos0_r(3)/)
               call w%texpos_to_view(vnew)
               vold = w%mpos0_r
               call w%texpos_to_view(vold)
               xc = vold - vnew
               call invmult(xc,w%oldview)
               call w%sc%cam_move(xc)
               w%forcerender = .true.
            end if
         else
            w%ilock = ilock_no
         end if
      end if
    end subroutine cam_translate

    ! rotate (arcball) the camera by dragging with the given bind. If
    ! start is given, it says whether the drag starts now instead of the
    ! press of the bind.
    subroutine cam_rotate(bindid,start)
      integer, intent(in) :: bindid
      logical, intent(in), optional :: start
      real(c_float) :: axis(3), ang
      logical :: start_

      if (present(start)) then
         start_ = start
      else
         start_ = hover .and. is_bind_event(bindid,.false.,iview=w%id)
      end if
      if (start_ .and. (w%ilock == ilock_no .or. w%ilock == ilock_left)) then
         call arcball_anchor(w%mpos0_l,w%cpos0_l)
         w%ilock = ilock_left
      elseif (w%ilock == ilock_left) then
         call igSetMouseCursor(ImGuiMouseCursor_Hand)
         if (is_bind_event(bindid,.true.,iview=w%id)) then
            if (texpos%x /= w%mpos0_l(1) .or. texpos%y /= w%mpos0_l(2)) then
               call arcball_axis_angle(w%mpos0_l,w%cpos0_l,axis,ang)
               call w%sc%cam_rotate(axis,ang)
               call arcball_anchor(w%mpos0_l,w%cpos0_l)
               w%forcerender = .true.
            end if
         else
            w%ilock = ilock_no
         end if
      end if
    end subroutine cam_rotate

    ! rotate the camera around the screen-perpendicular axis with the given bind
    subroutine cam_perp(bindid)
      integer, intent(in) :: bindid
      real(c_float) :: axis(3), ang
      logical :: okrot

      if (hover .and. is_bind_event(bindid,.false.,iview=w%id) .and.&
         (w%ilock == ilock_no .or. w%ilock == ilock_middle)) then
         call perp_anchor(w%sc%scenecenter)
         w%ilock = ilock_middle
      elseif (w%ilock == ilock_middle) then
         call igSetMouseCursor(ImGuiMouseCursor_Hand)
         if (is_bind_event(bindid,.true.,iview=w%id)) then
            call perp_axis_angle(axis,ang,okrot)
            if (okrot) then
               call w%sc%cam_rotate(axis,ang)
               w%forcerender = .true.
            end if
         else
            w%ilock = ilock_no
         end if
      end if
    end subroutine cam_perp

    ! change-cell bind while in a move mode: change the cell volume isotropically
    ! for a crystal, otherwise fall back to the camera zoom. bindid is bound to
    ! the mouse scroll by default, but supports a held key + vertical drag too
    ! (same two behaviors as the navigation zoom). Unlike the atom/molecule
    ! drags this stays on the seed-rebuild path: rescaling changes the lattice,
    ! so there is no in-place counterpart, and the wheel fires per notch.
    subroutine moveobj_scroll(bindid)
      integer, intent(in) :: bindid
      real(c_float) :: delta, rr

      call scroll_amount(bindid,delta)
      if (delta == 0._c_float) return

      if (sys(isys)%c%ismolecule) then
         rr = min(max(mousesens_zoom0*delta,-0.99999_c_float),0.9999_c_float)
         call w%sc%cam_zoom(rr)
         w%forcerender = .true.
      else
         ! rescale the cell volume but keep the current bonds (copybonding)
         w%errmsg = ""
         call sys(isys)%c%move_cell(0,1d0 + real(mousesens_vol0*delta,8),iunit_bohr,&
            .false.,.true.,copybonding=.true.,errmsg=w%errmsg)
         if (len_trim(w%errmsg) == 0) then
            sysc(isys)%sc%nextbuildlists_fixcam = .true.
            call sysc(isys)%post_event(lastchange_geometry,label="Scale cell")
         end if
         w%forcerender = .true.
      end if
    end subroutine moveobj_scroll

    ! translate the latched object by dragging with the given mouse bind;
    ! ilockval and anchor are the per-button lock state and drag anchor. With
    ! domol, a discrete fragment moves as a whole (move-molecules mode);
    ! otherwise only the grabbed atom moves (move-atoms mode). Either way the
    ! grabbed atom stays under the cursor. With a selection latched
    ! (move-molecules mode), the drag starts anywhere and moves the selection.
    subroutine moveobj_translate(bindid,ilockval,anchor,domol)
      integer, intent(in) :: bindid, ilockval
      real(c_float), intent(inout) :: anchor(3)
      logical, intent(in) :: domol
      real*8 :: dxbohr(3)

      if (hover.and.is_bind_event(bindid,.false.,iview=w%id).and.&
         (w%ilock == ilock_no.or.w%ilock == ilockval)) then
         call moveobj_latch()
         if (moveobj_hastarget()) then
            if (w%moveobj_nsel > 0) then
               call movesel_depth_anchor(anchor)
            else
               call depth_anchor(anchor)
            end if
            w%ilock = ilockval
            w%mposlast = mousepos
         end if
      elseif (w%ilock == ilockval) then
         call igSetMouseCursor(ImGuiMouseCursor_Hand)
         if (moveobj_hastarget() .and. is_bind_event(bindid,.true.,iview=w%id)) then
            if (moveobj_moved(mousepos%x - w%mposlast%x,mousepos%y - w%mposlast%y)) then
               call drag_delta_world(anchor,dxbohr)
               if (w%moveobj_nsel > 0) then
                  call sys(isys)%c%move_atoms_inplace(w%moveobj_isel(1:w%moveobj_nsel),dxbohr)
               elseif (domol .and. w%moveobj_isdiscrete) then
                  call sys(isys)%c%move_molecule_inplace(w%moveobj_imol,dxbohr)
               else
                  call sys(isys)%c%move_atom_inplace(w%moveobj_icel,dxbohr)
               end if
               call moveobj_frame_event()
               anchor = (/texpos%x,texpos%y,anchor(3)/)
               w%mposlast = mousepos
            end if
         else
            call moveobj_end_drag(w)
            w%ilock = ilock_no
         end if
      end if
    end subroutine moveobj_translate

    ! move-molecules mode: rotate the latched molecule about its COM by
    ! dragging with the left mouse bind, arcball-style; discrete fragments
    ! only. With a selection latched, the selection about its COM.
    subroutine movemol_rotate()
      real(c_float) :: axis(3), ang

      if (hover.and.is_bind_event(BIND_MOVEMOL_ROTATE,.false.,iview=w%id).and.&
         (w%ilock == ilock_no.or.w%ilock == ilock_left)) then
         call moveobj_latch()
         if (movemol_canrotate()) then
            call arcball_anchor(w%mpos0_l,w%cpos0_l)
            w%ilock = ilock_left
         end if
      elseif (w%ilock == ilock_left) then
         call igSetMouseCursor(ImGuiMouseCursor_Hand)
         if (movemol_canrotate() .and. is_bind_event(BIND_MOVEMOL_ROTATE,.true.,iview=w%id)) then
            if (moveobj_moved(texpos%x - w%mpos0_l(1),texpos%y - w%mpos0_l(2))) then
               call arcball_axis_angle(w%mpos0_l,w%cpos0_l,axis,ang)
               call movemol_rotate_molecule(axis,ang)
               call arcball_anchor(w%mpos0_l,w%cpos0_l)
            end if
         else
            call moveobj_end_drag(w)
            w%ilock = ilock_no
         end if
      end if
    end subroutine movemol_rotate

    ! move-molecules mode: rotate the latched molecule about the
    ! screen-perpendicular axis through its COM by dragging with the middle
    ! mouse bind; discrete fragments only. With a selection latched, the
    ! selection about its COM.
    subroutine movemol_rotate_perp()
      real(c_float) :: comc(3), comt(3), axis(3), ang
      logical :: okrot

      if (hover.and.is_bind_event(BIND_MOVEMOL_ROTATE_PERP,.false.,iview=w%id).and.&
         (w%ilock == ilock_no.or.w%ilock == ilock_middle)) then
         call moveobj_latch()
         if (movemol_canrotate()) then
            ! project the center of mass of the molecule (or of the
            ! selection) to screen
            if (w%moveobj_nsel > 0) then
               comc = real(sys(isys)%c%atoms_center(w%moveobj_isel(1:w%moveobj_nsel),w%moveobj_lsel),c_float)
            else
               comc = real(sys(isys)%c%mol(w%moveobj_imol)%cmass(),c_float)
            end if
            call mult(comt,w%sc%world,comc)
            call perp_anchor(comt)
            w%ilock = ilock_middle
         end if
      elseif (w%ilock == ilock_middle) then
         call igSetMouseCursor(ImGuiMouseCursor_Hand)
         if (movemol_canrotate() .and. is_bind_event(BIND_MOVEMOL_ROTATE_PERP,.true.,iview=w%id)) then
            call perp_axis_angle(axis,ang,okrot)
            if (okrot) call movemol_rotate_molecule(axis,ang)
         else
            call moveobj_end_drag(w)
            w%ilock = ilock_no
         end if
      end if
    end subroutine movemol_rotate_perp

    ! Interactive dynamics (vm_mdinteract): grab the atom under the cursor and
    ! drag it to follow the mouse (left button), by setting the MD drag
    ! target that the integrator clamps each step. Latches on the grabbed atom's
    ! depth plane. Does nothing (leaving the camera rotation to run) if the
    ! cursor is not over an atom.
    subroutine md_atom_drag()
      real(c_float) :: vnew(3)
      real*8 :: dxbohr(3)

      if (hover.and.is_bind_event(BIND_MDINTERACT_DRAGATOM,.false.,iview=w%id).and.w%ilock == ilock_no.and.&
         w%mousepos_idx(1) > 0 .and. sysc(isys)%md%ready) then
         sysc(isys)%md%drag_iat = w%mousepos_idx(1)
         sysc(isys)%md%drag_target = sys(isys)%c%atcel(w%mousepos_idx(1))%r
         vnew = real(sys(isys)%c%atcel(w%mousepos_idx(1))%r,c_float)
         call w%world_to_texpos(vnew)
         w%mpos0_r = (/texpos%x,texpos%y,vnew(3)/)
         w%ilock = ilock_mddrag
         w%mposlast = mousepos
      elseif (w%ilock == ilock_mddrag) then
         call igSetMouseCursor(ImGuiMouseCursor_Hand)
         if (is_bind_event(BIND_MDINTERACT_DRAGATOM,.true.,iview=w%id)) then
            if (mousepos%x /= w%mposlast%x .or. mousepos%y /= w%mposlast%y) then
               call drag_delta_world(w%mpos0_r,dxbohr)
               sysc(isys)%md%drag_target = sysc(isys)%md%drag_target + dxbohr
               w%mpos0_r = (/texpos%x,texpos%y,w%mpos0_r(3)/)
               w%mposlast = mousepos
               w%forcerender = .true.
            end if
         else
            w%ilock = ilock_no
            sysc(isys)%md%drag_iat = 0
         end if
      end if
    end subroutine md_atom_drag

    ! interactive dynamics (vm_mdinteract): rigidly translate the molecule under the
    ! cursor (right button) so it follows the mouse, by shifting its atoms in the
    ! MD position buffer. Does nothing (leaving the camera pan to run) if the
    ! cursor is not over an atom.
    subroutine md_mol_move()
      real*8 :: dxbohr(3)

      if (hover.and.is_bind_event(BIND_MDINTERACT_MOVEMOL,.false.,iview=w%id).and.w%ilock == ilock_no.and.&
         w%mousepos_idx(1) > 0 .and. sysc(isys)%md%ready) then
         call moveobj_latch()
         if (w%moveobj_icel > 0) then
            call depth_anchor(w%mpos0_r)
            w%ilock = ilock_mdmovemol
            w%mposlast = mousepos
            sysc(isys)%md%interacting = .true.
         end if
      elseif (w%ilock == ilock_mdmovemol) then
         call igSetMouseCursor(ImGuiMouseCursor_Hand)
         if (w%moveobj_icel > 0 .and. is_bind_event(BIND_MDINTERACT_MOVEMOL,.true.,iview=w%id)) then
            if (mousepos%x /= w%mposlast%x .or. mousepos%y /= w%mposlast%y) then
               call drag_delta_world(w%mpos0_r,dxbohr)
               call md_move_fragment(dxbohr)
               w%mpos0_r = (/texpos%x,texpos%y,w%mpos0_r(3)/)
               w%mposlast = mousepos
               w%forcerender = .true.
            end if
         else
            w%ilock = ilock_no
            sysc(isys)%md%interacting = .false.
         end if
      end if
    end subroutine md_mol_move

    ! interactive dynamics (vm_mdinteract): rigidly rotate the molecule under the
    ! cursor about its center of mass (middle button), arcball-style, by
    ! rotating its atoms in the MD position buffer. Does nothing (leaving the
    ! camera perpendicular rotation to run) if the cursor is not over an atom.
    subroutine md_mol_rotate()
      real(c_float) :: axis(3), ang, axisw(3)
      real*8 :: rmat(3,3)
      logical :: okax

      if (hover.and.is_bind_event(BIND_MDINTERACT_ROTMOL,.false.,iview=w%id).and.w%ilock == ilock_no.and.&
         w%mousepos_idx(1) > 0 .and. sysc(isys)%md%ready) then
         call moveobj_latch()
         if (w%moveobj_icel > 0) then
            call arcball_anchor(w%mpos0_m,w%cpos0_m)
            w%ilock = ilock_mdrotmol
            sysc(isys)%md%interacting = .true.
         end if
      elseif (w%ilock == ilock_mdrotmol) then
         call igSetMouseCursor(ImGuiMouseCursor_Hand)
         if (w%moveobj_icel > 0 .and. is_bind_event(BIND_MDINTERACT_ROTMOL,.true.,iview=w%id)) then
            if (texpos%x /= w%mpos0_m(1) .or. texpos%y /= w%mpos0_m(2)) then
               ! arcball axis (eye) + angle, same math as the camera rotation,
               ! then axis from eye to world (bohr) and rotate the fragment
               call arcball_axis_angle(w%mpos0_m,w%cpos0_m,axis,ang)
               call axis_eye_to_world(axis,axisw,okax)
               if (okax) then
                  rmat = axisangle2mat(real(axisw,8),real(ang,8))
                  call md_rotate_fragment(rmat)
                  w%forcerender = .true.
               end if
               call arcball_anchor(w%mpos0_m,w%cpos0_m)
            end if
         else
            w%ilock = ilock_no
            sysc(isys)%md%interacting = .false.
         end if
      end if
    end subroutine md_mol_rotate

    ! set the arcball drag anchor at the current cursor position: mpos0 is
    ! the texture-space anchor and cpos0 its view-space image (used to latch
    ! and to re-anchor after each applied rotation)
    subroutine arcball_anchor(mpos0,cpos0)
      real(c_float), intent(out) :: mpos0(3), cpos0(3)

      mpos0 = (/texpos%x,texpos%y,0._c_float/)
      cpos0 = mpos0
      call w%texpos_to_view(cpos0)
    end subroutine arcball_anchor

    ! arcball rotation from the anchor (mpos0,cpos0) to the current cursor
    ! position: rotation axis in eye coordinates plus angle (radians)
    subroutine arcball_axis_angle(mpos0,cpos0,axis,ang)
      real(c_float), intent(in) :: mpos0(3), cpos0(3)
      real(c_float), intent(out) :: axis(3), ang

      real(c_float) :: vc(3), zpos(3), dm(2)

      vc = (/texpos%x,texpos%y,mpos0(3)/)
      call w%texpos_to_view(vc)
      zpos = (/0._c_float,0._c_float,1._c_float/)
      axis = cross_cfloat(zpos,vc - cpos0)
      dm(1) = texpos%x - mpos0(1)
      dm(2) = texpos%y - mpos0(2)
      ang = 2._c_float * norm2(dm) * mousesens_rot0 / w%FBOside
    end subroutine arcball_axis_angle

    ! anchor a screen-perpendicular rotation drag about center (world
    ! coordinates, after the scene world transformation): project it to
    ! texture space (w%mpos0_m) and set the reference direction from it to
    ! the cursor (w%cpos0_m)
    subroutine perp_anchor(center)
      real(c_float), intent(in) :: center(3)

      real(c_float) :: vc(3), dc

      w%mpos0_m = center
      call w%world_to_texpos(w%mpos0_m)
      vc = (/texpos%x,texpos%y,0._c_float/)
      vc = vc - w%mpos0_m
      dc = norm2(vc)
      if (dc > 0._c_float) then
         w%cpos0_m = vc / dc
      else
         w%cpos0_m = (/0._c_float,-1._c_float,0._c_float/)
      end if
    end subroutine perp_anchor

    ! screen-perpendicular rotation from the anchored direction (w%cpos0_m)
    ! to the current cursor direction about the projected center (w%mpos0_m):
    ! perpendicular axis + angle, re-anchoring the direction; ok0 = .false.
    ! if the cursor sits on the projected center
    subroutine perp_axis_angle(axis,ang,ok0)
      real(c_float), intent(out) :: axis(3), ang
      logical, intent(out) :: ok0

      real(c_float) :: vc(3), dc, cx(3)

      ok0 = .false.
      axis = (/0._c_float,0._c_float,1._c_float/)
      ang = 0._c_float
      vc = (/texpos%x,texpos%y,0._c_float/)
      vc = vc - w%mpos0_m
      dc = norm2(vc)
      if (dc <= 0._c_float) return
      vc = vc / dc
      cx = cross_cfloat(w%cpos0_m,vc)
      ang = atan2(cx(3),dot_product(w%cpos0_m,vc))
      w%cpos0_m = vc
      ok0 = .true.
    end subroutine perp_axis_angle

    ! convert a rotation axis from eye/view to world (bohr) coordinates,
    ! normalized; ok0 = .false. if the axis is degenerate
    subroutine axis_eye_to_world(axis0,axisw,ok0)
      real(c_float), intent(in) :: axis0(3)
      real(c_float), intent(out) :: axisw(3)
      logical, intent(out) :: ok0

      real(c_float) :: lax

      ok0 = .false.
      axisw = 0._c_float
      lax = norm2(axis0)
      if (lax <= 1e-10_c_float) return
      axisw = axis0 / lax
      call invmult(axisw,w%sc%world,notrans=.true.)
      ok0 = (norm2(axisw) > 1e-10_c_float)
    end subroutine axis_eye_to_world

    ! set a translation-drag anchor at the current cursor position, at the
    ! depth of the object under the cursor (from the pick buffer), so
    ! that what was grabbed stays under the cursor in the perspective
    ! projection, where the on-screen motion depends on the depth. With
    ! nothing under the cursor, use the scene-center depth plane: the
    ! far plane (z=1) is at infinity in perspective and crashes unproject
    subroutine depth_anchor(anchor)
      real(c_float), intent(out) :: anchor(3)
      real(c_float) :: vc(3), depth

      call w%getpixel(texpos,depth=depth)
      if (.not.(depth > 0._c_float .and. depth < 1._c_float)) then
         vc = w%sc%scenecenter
         call w%world_to_texpos(vc)
         depth = vc(3)
      end if
      anchor = (/texpos%x,texpos%y,depth/)
    end subroutine depth_anchor

    ! world (bohr) displacement matching the cursor motion from the given
    ! drag anchor (texture space + depth) on its depth plane (used by the
    ! move-mode and MD translation drags)
    subroutine drag_delta_world(anchor,dbohr)
      real(c_float), intent(in) :: anchor(3)
      real*8, intent(out) :: dbohr(3)
      real(c_float) :: va(3), vb(3), dc(3)

      va = (/texpos%x,texpos%y,anchor(3)/)
      call w%texpos_to_view(va)
      vb = anchor
      call w%texpos_to_view(vb)
      dc = va - vb
      call invmult(dc,w%sc%view,notrans=.true.)  ! eye -> tworld
      call invmult(dc,w%sc%world,notrans=.true.) ! tworld -> world (bohr)
      dbohr = real(dc,8)
    end subroutine drag_delta_world

    ! shift the latched fragment's atoms in the MD position buffer by dx (bohr):
    ! the whole molecule if it is discrete, otherwise just the single latched
    ! atom (matching the move-molecules mode); keep c synced
    subroutine md_move_fragment(dx)
      real*8, intent(in) :: dx(3)
      integer :: imol, k, iat

      imol = w%moveobj_imol
      if (w%moveobj_isdiscrete .and. imol >= 1 .and. imol <= sys(isys)%c%nmol) then
         do k = 1, sys(isys)%c%mol(imol)%nat
            iat = sys(isys)%c%mol(imol)%at(k)%cidx
            sysc(isys)%md%r(:,iat) = sysc(isys)%md%r(:,iat) + dx
         end do
      elseif (w%moveobj_icel > 0) then
         sysc(isys)%md%r(:,w%moveobj_icel) = sysc(isys)%md%r(:,w%moveobj_icel) + dx
      end if
      call sys(isys)%c%update_positions(sysc(isys)%md%r)
    end subroutine md_move_fragment

    ! rotate the latched molecule's atoms in the MD position buffer about their
    ! mass-weighted center by rmat (world/bohr); discrete molecules only (as in
    ! the move-molecules mode); keep c synced
    subroutine md_rotate_fragment(rmat)
      real*8, intent(in) :: rmat(3,3)
      integer :: imol, k, iat
      real*8 :: com(3), mtot

      imol = w%moveobj_imol
      if (.not.w%moveobj_isdiscrete .or. imol < 1 .or. imol > sys(isys)%c%nmol) return
      com = 0d0
      mtot = 0d0
      do k = 1, sys(isys)%c%mol(imol)%nat
         iat = sys(isys)%c%mol(imol)%at(k)%cidx
         com = com + sysc(isys)%md%mass(iat) * sysc(isys)%md%r(:,iat)
         mtot = mtot + sysc(isys)%md%mass(iat)
      end do
      if (mtot <= 0d0) return
      com = com / mtot
      do k = 1, sys(isys)%c%mol(imol)%nat
         iat = sys(isys)%c%mol(imol)%at(k)%cidx
         sysc(isys)%md%r(:,iat) = com + matmul(rmat, sysc(isys)%md%r(:,iat) - com)
      end do
      call sys(isys)%c%update_positions(sysc(isys)%md%r)
    end subroutine md_rotate_fragment

    ! latch the cell atom and its molecular fragment under the cursor at the
    ! start of a move drag and, in the move-molecules mode, the selected
    ! atoms: if there are any, the drag moves them and not the molecule,
    ! as the compact image they have now (the images are not chosen again
    ! during the drag, or a rotation would not be rigid)
    subroutine moveobj_latch()
      integer :: jmol

      call moveobj_end_drag(w)
      w%moveobj_icel = 0
      w%moveobj_imol = 0
      w%moveobj_isdiscrete = .false.
      w%moveobj_nsel = 0
      if (w%viewmode == vm_movemol) &
         call sysc(isys)%highlighted_atom_list(w%moveobj_nsel,w%moveobj_isel)
      if (w%moveobj_nsel > 0) &
         call sys(isys)%c%atoms_images(w%moveobj_isel(1:w%moveobj_nsel),w%moveobj_lsel)
      if (w%mousepos_idx(1) <= 0) return
      w%moveobj_icel = w%mousepos_idx(1)
      if (allocated(sys(isys)%c%idatcelmol)) then
         jmol = sys(isys)%c%idatcelmol(1,w%moveobj_icel)
         w%moveobj_imol = jmol
         if (jmol >= 1 .and. jmol <= sys(isys)%c%nmol) &
            w%moveobj_isdiscrete = sys(isys)%c%mol(jmol)%discrete
      end if
    end subroutine moveobj_latch

    ! whether a move drag has something to move: the latched selection,
    ! or the latched atom
    function moveobj_hastarget()
      logical :: moveobj_hastarget

      moveobj_hastarget = (w%moveobj_nsel > 0 .or. w%moveobj_icel > 0)

    end function moveobj_hastarget

    ! whether a move-molecules drag has something to rotate: the latched
    ! selection, or the latched molecule if it is a discrete fragment
    function movemol_canrotate()
      logical :: movemol_canrotate

      movemol_canrotate = (w%moveobj_nsel > 0) .or. (w%moveobj_icel > 0 .and. w%moveobj_isdiscrete)

    end function movemol_canrotate

    ! whether the cursor has moved by (dx,dy) enough for a move drag to
    ! act. A selection drag starts anywhere, also with the click that
    ! exits the mode on empty space: it does nothing until the cursor
    ! is past the click threshold.
    function moveobj_moved(dx,dy)
      real(c_float), intent(in) :: dx, dy
      logical :: moveobj_moved

      moveobj_moved = (dx /= 0._c_float .or. dy /= 0._c_float)
      if (moveobj_moved .and. w%moveobj_nsel > 0 .and. .not.w%moveobj_dirty) &
         moveobj_moved = (abs(dx) > selrect_thr .or. abs(dy) > selrect_thr)

    end function moveobj_moved

    ! set the translation-drag anchor of a selection drag at the current
    ! cursor position: at the depth of the selected atom under the cursor,
    ! which then stays under it, or, with none there, at the depth of
    ! the center of mass of the selection
    subroutine movesel_depth_anchor(anchor)
      real(c_float), intent(out) :: anchor(3)

      real(c_float) :: comc(3), comt(3)

      call depth_anchor(anchor)
      if (cellatom_selected(w%mousepos_idx(1))) return
      comc = real(sys(isys)%c%atoms_center(w%moveobj_isel(1:w%moveobj_nsel),w%moveobj_lsel),c_float)
      call mult(comt,w%sc%world,comc)
      call w%world_to_texpos(comt)
      if (comt(3) > 0._c_float .and. comt(3) < 1._c_float) anchor(3) = comt(3)

    end subroutine movesel_depth_anchor

    ! rotate the latched molecule rigidly about its center of mass, or
    ! the latched selection about its own.
    ! axis0 is in eye/view coordinates (as produced by the navigation
    ! arcball math); ang0 is the rotation angle (radians).
    subroutine movemol_rotate_molecule(axis0,ang0)
      use tools_math, only: axisangle2mat
      real(c_float), intent(in) :: axis0(3)
      real(c_float), intent(in) :: ang0

      real(c_float) :: axisw(3)
      real*8 :: rinc(3,3)
      integer :: imol
      logical :: okax

      imol = w%moveobj_imol
      if (imol < 1 .and. w%moveobj_nsel == 0) return

      ! axis from eye/view to world (bohr), matching scene_cam_rotate
      call axis_eye_to_world(axis0,axisw,okax)
      if (.not.okax) return

      ! incremental rotation (Rodrigues) about the world-space axis; the
      ! in-place rotation carries the cached standard frame along with it
      rinc = axisangle2mat(real(axisw,8),real(ang0,8))
      if (w%moveobj_nsel > 0) then
         call sys(isys)%c%rotate_atoms_inplace(w%moveobj_isel(1:w%moveobj_nsel),w%moveobj_lsel,rinc)
      else
         call sys(isys)%c%rotate_molecule_inplace(imol,rinc)
      end if
      call moveobj_frame_event()

    end subroutine movemol_rotate_molecule

    ! One frame of an in-place move drag: the atom positions changed, so the
    ! scene draw lists have to be rebuilt, but the crystal is left without a
    ! consistent symmetry, environment, or fragment list until the drag ends
    ! (see moveobj_end_drag). The atom ids do not change during the drag, so
    ! the selection, the measurements, and the loaded fields are not discarded
    ! frame by frame; they are reset once by the geometry event at the end.
    subroutine moveobj_frame_event()
      use systems, only: sighole_clear

      ! the sigma-holes of the system are of the geometry it had, and
      ! the objects that draw them would stay behind the atoms
      call sighole_clear(isys)
      w%moveobj_dirty = .true.
      call w%moveobj_sys%set(isys)
      sysc(isys)%sc%nextbuildlists_fixcam = .true.
      call sysc(isys)%post_event(lastchange_buildlists)
      w%forcerender = .true.
    end subroutine moveobj_frame_event

    ! whether cell atom icel is currently in the persistent selection
    function cellatom_selected(icel)
      logical :: cellatom_selected
      integer, intent(in) :: icel

      cellatom_selected = .false.
      if (allocated(sysc(isys)%highlight_rgba)) then
         if (icel >= 1 .and. icel <= size(sysc(isys)%highlight_rgba,2)) &
            cellatom_selected = all(sysc(isys)%highlight_rgba(:,icel) >= 0._c_float)
      end if
    end function cellatom_selected

    ! toggle a list of cell atoms: if all are already selected, clear them;
    ! otherwise select all of them
    subroutine toggle_cellatoms(idlist)
      integer, intent(in) :: idlist(:)

      integer :: k
      logical :: allsel

      if (size(idlist) == 0) return
      allsel = .true.
      do k = 1, size(idlist)
         if (.not.cellatom_selected(idlist(k))) then
            allsel = .false.
            exit
         end if
      end do
      if (allsel) then
         call sysc(isys)%highlight_clear(.false.,idlist,atlisttype_ncel_frac)
      else
         call sysc(isys)%highlight_atoms(.false.,idlist,atlisttype_ncel_frac,&
            spread(ColorHighlightSelectScene,2,size(idlist)))
      end if
    end subroutine toggle_cellatoms

    ! toggle the whole fragment (molecule) that cell atom icel belongs to
    subroutine toggle_fragment(icel)
      integer, intent(in) :: icel

      integer :: jmol, k
      integer, allocatable :: flist(:)

      jmol = sys(isys)%c%idatcelmol(1,icel)
      allocate(flist(sys(isys)%c%mol(jmol)%nat))
      do k = 1, sys(isys)%c%mol(jmol)%nat
         flist(k) = sys(isys)%c%mol(jmol)%at(k)%cidx
      end do
      call toggle_cellatoms(flist)
    end subroutine toggle_fragment

    ! Add to the selection every atom whose projected center falls inside the
    ! screen-space rectangle delimited by p0 and p1.
    subroutine select_in_rect(p0,p1)
      type(ImVec2), intent(in) :: p0, p1

      type(ImVec2) :: t0, t1
      integer :: isph, jcel, n
      real(c_float) :: xmin, xmax, ymin, ymax, xp(3), xt(3)
      integer, allocatable :: lst(:)
      logical, allocatable :: seen(:)

      if (.not.associated(w%sc)) return
      if (w%sc%isinit < 2) return
      if (sys(isys)%c%ncel <= 0) return
      if (w%sc%obj%nsph <= 0) return

      ! rectangle corners: mouse position -> texture position
      t0 = p0
      t1 = p1
      call w%mousepos_to_texpos(t0)
      call w%mousepos_to_texpos(t1)
      xmin = min(t0%x,t1%x)
      xmax = max(t0%x,t1%x)
      ymin = min(t0%y,t1%y)
      ymax = max(t0%y,t1%y)

      ! project every drawn sphere center and collect the unique cell atoms whose
      ! centers fall inside the rectangle
      allocate(lst(w%sc%obj%nsph),seen(sys(isys)%c%ncel))
      seen = .false.
      n = 0
      do isph = 1, w%sc%obj%nsph
         jcel = w%sc%obj%sph(isph)%idx(1)
         if (jcel < 1 .or. jcel > sys(isys)%c%ncel) cycle
         if (seen(jcel)) cycle

         ! world coordinates -> texture position (x,y) + depth (z)
         xt = w%sc%obj%sph(isph)%x
         call mult(xp,w%sc%world,xt)
         call w%world_to_texpos(xp)
         if (xp(3) < 0._c_float .or. xp(3) > 1._c_float) cycle ! outside the view frustum
         if (xp(1) < xmin .or. xp(1) > xmax) cycle
         if (xp(2) < ymin .or. xp(2) > ymax) cycle

         n = n + 1
         lst(n) = jcel
         seen(jcel) = .true.
      end do

      if (n > 0) &
         call sysc(isys)%highlight_atoms(.false.,lst(1:n),atlisttype_ncel_frac,&
            spread(ColorHighlightSelectScene,2,n))
    end subroutine select_in_rect
  end subroutine viewmode_process_events

  !> Whether view mode is one of the persistent builder tool modes.
  pure function vm_is_builder(mode)
    integer, intent(in) :: mode
    logical :: vm_is_builder

    vm_is_builder = (mode >= vm_builder_lo .and. mode <= vm_builder_hi)
  end function vm_is_builder

  !> Whether view mode is one of the bond operations: creating a bond
  !> (with or without dropping hydrogens), removing one, or cycling its
  !> order. These share their arming and click handling, and are offered
  !> by both the builder and the geometry window.
  pure module function vm_is_bondmode(mode)
    integer, intent(in) :: mode
    logical :: vm_is_bondmode

    vm_is_bondmode = (mode == vm_builder_bond .or. mode == vm_builder_bondh .or.&
       mode == vm_builder_bondremove .or. mode == vm_builder_bondorder)
  end function vm_is_bondmode

  !> Whether view mode acts on the bond under the cursor: the two
  !> builder bond tools and the one-shot bond pick. These are the only
  !> modes for which the bonds are drawn into the pick buffer.
  pure function vm_is_bondpick(mode)
    integer, intent(in) :: mode
    logical :: vm_is_bondpick

    vm_is_bondpick = (mode == vm_builder_bondremove .or. mode == vm_builder_bondorder .or.&
       mode == vm_pick_bond)
  end function vm_is_bondpick

  !> Whether view mode equals one of the window-forced pick modes (an
  !> owner window awaits atom picks; navigation camera binds active).
  pure module function vm_is_forcedpick(mode)
    integer, intent(in) :: mode
    logical :: vm_is_forcedpick

    vm_is_forcedpick = (vm_is_builder(mode) .or. mode == vm_pick_atom .or. mode == vm_pick_bond)
  end function vm_is_forcedpick

  !> Whether view mode is owned by another window (w%vmdata%owner): the
  !> window-forced pick modes and the object editing mode. The
  !> view leaves these modes when the owner goes away or on cancel.
  pure module function vm_is_owned(mode)
    integer, intent(in) :: mode
    logical :: vm_is_owned

    vm_is_owned = (vm_is_forcedpick(mode) .or. mode == vm_objedit)
  end function vm_is_owned

  !> Whether view mode is one of the persistent builder pick modes that
  !> the exit bind leaves when it is used on empty space (not add-atoms
  !> or add-fragment, where every click places something).
  pure module function vm_exits_on_empty(mode)
    integer, intent(in) :: mode
    logical :: vm_exits_on_empty

    vm_exits_on_empty = (vm_is_builder(mode) .and. mode /= vm_builder_addatom .and.&
       mode /= vm_builder_addfragment)
  end function vm_exits_on_empty

  !> Whether view w is in the object editing mode with a tool that
  !> places items on bonds (the text tool for bonds, the distance tool
  !> before its first atom), which needs the bonds in the pick buffer.
  function objedit_bondpick(w) result(ok)
    use representations, only: reptype_text, reptype_measure, textpos_bond
    class(window), intent(in) :: w
    logical :: ok

    ok = .false.
    if (w%viewmode /= vm_objedit) return
    if (w%annot%itype == reptype_text) then
       ok = (w%annot%itool == objtool_kind0 + 1 + textpos_bond)
    elseif (w%annot%itype == reptype_measure .and. associated(w%sc)) then
       ok = (w%annot%itool == objtool_kind0 + 1 .and. w%sc%nmsel == 0)
    end if

  end function objedit_bondpick

  !> Whether view w is in the object editing mode with a measuring tool
  !> armed (atoms picked into the measure selection).
  function objedit_measuring(w) result(ok)
    use representations, only: reptype_measure
    class(window), intent(in) :: w
    logical :: ok

    ok = (w%viewmode == vm_objedit .and. w%annot%itype == reptype_measure .and.&
       w%annot%itool > objtool_kind0)

  end function objedit_measuring

  !> Drop the atoms picked into the measure selection of view w by the
  !> measuring tools, when the view enters or leaves them, so that a
  !> measurement in progress never becomes the selection of another mode
  !> (or a tool starts with the selection of navigation).
  subroutine objedit_drop_picks(w)
    use representations, only: reptype_measure
    class(window), intent(inout) :: w

    if (w%viewmode /= vm_objedit .or. .not.associated(w%sc)) return
    if (w%annot%itype == reptype_measure) w%sc%nmsel = 0

  end subroutine objedit_drop_picks

  !> Whether any mouse button was clicked this frame
  function any_mouse_clicked()
    logical :: any_mouse_clicked

    any_mouse_clicked = igIsMouseClicked(ImGuiMouseButton_Left,.false._c_bool) .or.&
       igIsMouseClicked(ImGuiMouseButton_Right,.false._c_bool) .or.&
       igIsMouseClicked(ImGuiMouseButton_Middle,.false._c_bool)

  end function any_mouse_clicked

  !> Draw overlay at the mouse cursor: the image announcing what the
  !> active view mode does, and the running measurement readout. idx
  !> is the measurement anchor under the cursor (mousepos_anchor: an
  !> atom, or a critical point with idx(1) < 0).
  module subroutine draw_cursor_overlay(w,idx)
    use interfaces_cimgui
    use utils, only: iw_text, iw_tooltip_wrapwidth
    use systems, only: sys, anchor_xfrac
    use gui_main, only: fontsize, ColorMeasureSelect, uiscale
    use keybindings, only: get_bind_keyname, BIND_EDIT_D_A_PHI
    use tools_io, only: string
    use param, only: bohrtoa, pi
    class(window), intent(inout), target :: w
    integer(c_int), intent(in) :: idx(5)

    integer :: nmsel
    integer :: msel(5,4)
    integer :: idx1(4), idx2(4), idx3(4), idx4(4)
    real*8 :: d, ang, xd(3,4)
    integer(c_int) :: itex
    character(len=:), allocatable :: txt
    logical :: domeas, havecue
    real(c_float) :: tint(4)
    type(ImVec2) :: sz, mpos

    ! how far from the cursor hotspot the image sits, in pixels at 100% scale
    real(c_float), parameter :: cursoroffx = 14._c_float
    real(c_float), parameter :: cursoroffy = 29._c_float

    ! the image announcing what this mode does
    call cursor_icon(w,itex,txt,tint)
    havecue = (itex /= 0 .or. len_trim(txt) > 0)

    ! the measurement readout, in navigation (the one mode whose keybinding
    ! group carries the measurement binds) and with a measuring tool of a
    ! measurement editor
    domeas = (w%viewmode == vm_navigate) .or. objedit_measuring(w)
    if (domeas) domeas = associated(w%sc)
    if (domeas) then
       nmsel = w%sc%nmsel
       domeas = (nmsel > 0)
    end if
    if (domeas) then
       msel = w%sc%msel
       if (nmsel == 1 .and. (idx(1) == 0 .or. idx(5) == msel(5,1))) domeas = .false.
    end if
    if (.not.havecue .and. .not.domeas) return

    ! The image announcing the mode, drawn on a transparent surface with
    ! no padding so it marks the cursor without hiding the scene behind
    ! it. It never coincides with the measurement readout below: the
    ! modes that show an image are exactly the ones that do not measure.
    if (havecue) then
       ! place it ourselves, just off the cursor hotspot
       call igGetMousePos(mpos)
       mpos%x = mpos%x + cursoroffx * uiscale
       mpos%y = mpos%y + cursoroffy * uiscale
       call igSetNextWindowPos(mpos,ImGuiCond_Always,ImVec2(0._c_float,0._c_float))
       call igPushStyleColor_Vec4(ImGuiCol_PopupBg,&
          ImVec4(0._c_float,0._c_float,0._c_float,0._c_float))
       call igPushStyleColor_Vec4(ImGuiCol_Border,&
          ImVec4(0._c_float,0._c_float,0._c_float,0._c_float))
       call igPushStyleVar_Vec2(ImGuiStyleVar_WindowPadding,ImVec2(0._c_float,0._c_float))
       call igBeginTooltip()

       ! the mode icon
       if (itex /= 0) then
          sz%x = 1.2_c_float * fontsize%y
          sz%y = sz%x
          call igImage(int(itex,c_intptr_t),sz,ImVec2(0._c_float,0._c_float),&
             ImVec2(1._c_float,1._c_float),&
             ImVec4(tint(1),tint(2),tint(3),tint(4)),&
             ImVec4(0._c_float,0._c_float,0._c_float,0._c_float))
       end if

       ! the chemical symbol, for the modes whose cue is a symbol and not
       ! a glyph (the element being added, the hydrogen being added or
       ! removed): plain text, so it sits as close in as the icons do
       if (len_trim(txt) > 0) &
          call iw_text(txt,rgba=tint)

       call igEndTooltip()
       call igPopStyleVar(1_c_int)
       call igPopStyleColor(2_c_int)
    end if

    if (domeas) then
       call igBeginTooltip()
       call iw_text("Distance (d), angle (α), dihedral (φ)")

       ! distance 1-2
       idx1 = msel(1:4,1)
       if (nmsel == 1) then
          idx2 = idx(1:4)
          if (idx(1) == 0) goto 999
       else
          idx2 = msel(1:4,2)
       end if
       d = pair_distance(idx1,idx2)
       if (d > 1d-14) call measure_label("d(",1,2,d,.false.)

       ! distance and angle with atom 3
       if (nmsel > 1) then
          ! distance 2-3
          idx1 = msel(1:4,2)
          if (nmsel == 2) then
             idx2 = idx(1:4)
             if (idx(1) == 0) goto 999
             if (idx(5) == msel(5,2) .or. idx(5) == msel(5,1)) goto 999
          else
             idx2 = msel(1:4,3)
          end if
          d = pair_distance(idx1,idx2)
          if (d > 1d-14) call measure_label("d(",2,3,d,.false.)

          ! angle 1-2-3
          idx3 = msel(1:4,1)
          if (triple_angle(idx3,idx1,idx2,ang)) &
             call measure_label(", α(",1,3,ang,.true.)
       end if

       ! distance, angle, dihedral
       if (nmsel > 2) then
          ! distance 3-4
          idx1 = msel(1:4,3)
          if (nmsel == 3) then
             idx2 = idx(1:4)
             if (idx(1) == 0) goto 999
             if (idx(5) == msel(5,3) .or. idx(5) == msel(5,2) .or. idx(5) == msel(5,1)) goto 999
          else
             idx2 = msel(1:4,4)
          end if
          d = pair_distance(idx1,idx2)
          if (d > 1d-14) call measure_label("d(",3,4,d,.false.)

          ! angle 2-3-4
          idx3 = msel(1:4,2)
          if (triple_angle(idx3,idx1,idx2,ang)) &
             call measure_label(", α(",2,4,ang,.true.)

          ! dihedral 1-2-3-4
          idx4 = msel(1:4,1)
          if (anchor_xfrac(w%isys,idx4,xd(:,1)) .and. anchor_xfrac(w%isys,idx3,xd(:,2)) .and.&
             anchor_xfrac(w%isys,idx1,xd(:,3)) .and. anchor_xfrac(w%isys,idx2,xd(:,4))) then
             ang = sys(w%isys)%c%dihedral(xd(:,1),xd(:,2),xd(:,3),xd(:,4)) * 180d0 / pi
             call measure_label(", φ(",1,4,ang,.true.)
          end if
       end if

    end if
999 continue ! exit here

    ! usage hint: how to turn the current selection + hovered atom into a
    ! persistent measurement, or remove it. Only in navigation: the
    ! measurement binds do not fire in the other modes
    if (domeas .and. w%viewmode == vm_navigate) then
       call igPushTextWrapPos(iw_tooltip_wrapwidth())
       call igNewLine()
       call iw_text("Right-click stamps/removes a measurement",&
          rgb=(/0.6_c_float,0.6_c_float,0.6_c_float/))
       ! the edit moves atoms: not offered when a critical point is selected
       if (nmsel >= 2 .and. nmsel <= 4 .and. all(msel(1,1:nmsel) > 0)) then
          call iw_text(trim(get_bind_keyname(BIND_EDIT_D_A_PHI))//" edits the "//&
             trim(editnoun(nmsel)),rgb=(/0.6_c_float,0.6_c_float,0.6_c_float/))
       end if
       call igPopTextWrapPos()
    end if

    ! finish the measurement readout (the image above closed its own)
    if (domeas) &
       call igEndTooltip()

  contains
    !> What an edit of nsel selected atoms changes, for the usage hint.
    function editnoun(nsel) result(str)
      integer, intent(in) :: nsel
      character(len=:), allocatable :: str

      character(len=*), parameter :: noun(2:4) = (/"distance","angle   ","dihedral"/)

      str = trim(noun(min(max(nsel,2),4)))

    end function editnoun

    !> Distance, in angstrom, between the two measurement anchors ia and
    !> ib (atoms or critical points: id and lattice vector). Zero if an
    !> anchor names nothing.
    function pair_distance(ia,ib) result(d)
      integer, intent(in) :: ia(4), ib(4)
      real*8 :: d

      real*8 :: xa(3), xb(3)

      d = 0d0
      if (anchor_xfrac(w%isys,ia,xa) .and. anchor_xfrac(w%isys,ib,xb)) &
         d = sys(w%isys)%c%distance(xa,xb) * bohrtoa

    end function pair_distance

    !> Angle ia-ib-ic, in degrees, returned in ang. Returns false, with ang
    !> undefined, if an anchor names nothing or either of the two bond
    !> lengths is zero.
    function triple_angle(ia,ib,ic,ang) result(ok)
      integer, intent(in) :: ia(4), ib(4), ic(4)
      real*8, intent(out) :: ang
      logical :: ok

      real*8 :: xa(3), xb(3), xc(3), da, db

      ok = anchor_xfrac(w%isys,ia,xa) .and. anchor_xfrac(w%isys,ib,xb) .and. anchor_xfrac(w%isys,ic,xc)
      if (.not.ok) return
      da = sys(w%isys)%c%distance(xa,xb)
      db = sys(w%isys)%c%distance(xc,xb)
      ok = (da > 1d-14 .and. db > 1d-14)
      if (ok) ang = sys(w%isys)%c%angle(xa,xb,xc) * 180d0 / pi

    end function triple_angle

    !> Write one measurement readout: the leading text lead (e.g. "d(" or
    !> ", α("), then the selection slots n1 to n2 each in its own selection
    !> colour -- with a slot beyond the current selection shown as "*", since
    !> that one is the atom being hovered and not a selected one -- then the
    !> value val and its unit. isang = val is an angle in degrees, written with
    !> two decimals and continuing the current line; otherwise it is a distance
    !> in angstrom, written with four decimals and starting a new line.
    subroutine measure_label(lead,n1,n2,val,isang)
      character(len=*,kind=c_char), intent(in) :: lead
      integer, intent(in) :: n1, n2
      real*8, intent(in) :: val
      logical, intent(in) :: isang

      integer :: k, dec
      character(len=3,kind=c_char) :: unit

      if (isang) then
         dec = 2
         unit = "°"
      else
         dec = 4
         unit = " Å"
      end if

      call iw_text(lead,sameline_nospace=isang)
      do k = n1, n2
         if (k <= nmsel) then
            call iw_text(string(k),rgb=ColorMeasureSelect(1:3,k),sameline_nospace=.true.)
         else
            call iw_text("*",sameline_nospace=.true.)
         end if
      end do
      call iw_text(")=" // string(val,'f',decimal=dec) // trim(unit),sameline_nospace=.true.)

    end subroutine measure_label

  end subroutine draw_cursor_overlay

  !> Mouse position to texture position (screen coordinates)
  module subroutine mousepos_to_texpos(w,pos)
    class(window), intent(inout), target :: w
    type(ImVec2), intent(inout) :: pos

    real(c_float) :: dx, dy, xratio, yratio

    if (abs(pos%x) > 1e20 .or. abs(pos%y) > 1e20) return

    dx = max(w%v_rmax%x - w%v_rmin%x,1._c_float)
    dy = max(w%v_rmax%y - w%v_rmin%y,1._c_float)
    xratio = 2._c_float * dx / max(dx,dy)
    yratio = 2._c_float * dy / max(dx,dy)

    pos%x = ((pos%x - w%v_rmin%x) / dx - 0.5_c_float) * xratio
    pos%y = (0.5_c_float - (pos%y - w%v_rmin%y) / dy) * yratio

    pos%x = (0.5_c_float * pos%x + 0.5_c_float) * w%FBOside
    ! the render texture is now presented right-side up (see draw_view), so the
    ! texture row increases upward like the framebuffer (origin bottom-left):
    ! screen-top maps to the top framebuffer row, matching glReadPixels in getpixel.
    pos%y = (0.5_c_float + 0.5_c_float * pos%y) * w%FBOside

  end subroutine mousepos_to_texpos

  !> Texture position (pixels in the render texture) to mouse position
  !> (screen coordinates): the exact inverse of mousepos_to_texpos.
  module subroutine texpos_to_mousepos(w,pos)
    class(window), intent(inout), target :: w
    type(ImVec2), intent(inout) :: pos

    real(c_float) :: x, y, xratio1, yratio1

    pos%x = (pos%x / w%FBOside) * 2._c_float - 1._c_float
    pos%y = (pos%y / w%FBOside) * 2._c_float - 1._c_float

    x = max(w%v_rmax%x - w%v_rmin%x,1._c_float)
    y = max(w%v_rmax%y - w%v_rmin%y,1._c_float)
    xratio1 = 0.5_c_float * max(x,y) / x
    yratio1 = 0.5_c_float * max(x,y) / y

    ! mousepos_to_texpos measures the texture row upward and the screen row
    ! downward, so undoing it flips y back
    pos%x = w%v_rmin%x + x * (0.5_c_float + xratio1 * pos%x)
    pos%y = w%v_rmin%y + y * (0.5_c_float - yratio1 * pos%y)

  end subroutine texpos_to_mousepos

  !> Get the view depth from the texture position
  module subroutine getpixel(w,pos,depth,rgba)
    use interfaces_opengl3
    class(window), intent(inout), target :: w
    type(ImVec2), intent(inout) :: pos
    real(c_float), intent(out), optional :: depth
    real(c_float), intent(out), optional :: rgba(4)

    real(c_float), target :: depth_, rgba_(4)

    ! outside the texture there is nothing to read (the top and right
    ! edges of the view map to one past the last pixel): the far plane
    ! and no object
    if (present(depth)) depth = 1._c_float
    if (present(rgba)) rgba = 0._c_float
    if (.not.(pos%x >= 0._c_float .and. pos%x < real(w%FBOside,c_float) .and.&
       pos%y >= 0._c_float .and. pos%y < real(w%FBOside,c_float))) return

    call glBindFramebuffer(GL_FRAMEBUFFER, w%FBOpick)
    if (present(depth)) then
       call glReadPixels(int(pos%x), int(pos%y), 1_c_int, 1_c_int, GL_DEPTH_COMPONENT, GL_FLOAT, c_loc(depth_))
       depth = depth_
    end if
    if (present(rgba)) then
       call glReadPixels(int(pos%x), int(pos%y), 1_c_int, 1_c_int, GL_RGBA, GL_FLOAT, c_loc(rgba_))
       rgba = rgba_
    end if
    call glBindFramebuffer(GL_FRAMEBUFFER, 0)

  end subroutine getpixel

  !> Transform from view coordinates to texture position (x,y)
  !> plus depth (z).
  module subroutine view_to_texpos(w,pos)
    use utils, only: project, unproject
    use scenes, only: scene
    class(window), intent(inout), target :: w
    real(c_float), intent(inout) :: pos(3)

    if (.not.associated(w%sc)) return
    if (w%sc%isinit < 2) return

    call project(pos,eye4,w%sc%projection,w%FBOside)

  end subroutine view_to_texpos

  !> Transform texture position (x,y) plus depth (z) to view
  !> coordinates.
  module subroutine texpos_to_view(w,pos)
    use utils, only: unproject
    use scenes, only: scene
    class(window), intent(inout), target :: w
    real(c_float), intent(inout) :: pos(3)

    if (.not.associated(w%sc)) return
    if (w%sc%isinit < 2) return

    call unproject(pos,eye4,w%sc%projection,w%FBOside)

  end subroutine texpos_to_view

  !> Transform from world coordinates to texture position (x,y)
  !> plus depth (z).
  module subroutine world_to_texpos(w,pos)
    use utils, only: project
    use scenes, only: scene
    class(window), intent(inout), target :: w
    real(c_float), intent(inout) :: pos(3)

    if (.not.associated(w%sc)) return
    if (w%sc%isinit < 2) return

    call project(pos,w%sc%view,w%sc%projection,w%FBOside)

  end subroutine world_to_texpos

  !> Transform texture position (x,y) plus depth (z) to world
  !> coordinates.
  module subroutine texpos_to_world(w,pos)
    use utils, only: unproject
    use scenes, only: scene
    class(window), intent(inout), target :: w
    real(c_float), intent(inout) :: pos(3)

    if (.not.associated(w%sc)) return
    if (w%sc%isinit < 2) return

    call unproject(pos,w%sc%view,w%sc%projection,w%FBOside)

  end subroutine texpos_to_world

  !> Unproject the clicked texture position xpos in view iview onto the
  !> plane parallel to the screen through the scene center: x0 is the
  !> clicked point in world coordinates and, if rcam is present, its
  !> columns are the camera axes (screen right, screen up, towards
  !> the viewer).
  module subroutine view_click_frame(iview,xpos,x0,ok,rcam)
    use utils, only: invmult, mult
    use tools_math, only: cross
    integer, intent(in) :: iview
    real(c_float), intent(in) :: xpos(2)
    real*8, intent(out) :: x0(3)
    logical, intent(out) :: ok
    real*8, intent(out), optional :: rcam(3,3)

    real(c_float) :: v0(3), vx(3), vy(3)

    ok = .false.
    if (.not.associated(win(iview)%sc)) return

    ! depth of the scene center (tworld), then unproject the click
    ! (texture y points up)
    call mult(v0,win(iview)%sc%world,win(iview)%sc%scenecenter)
    call win(iview)%world_to_texpos(v0)
    vx = (/xpos(1) + 10._c_float, xpos(2), v0(3)/)
    vy = (/xpos(1), xpos(2) + 10._c_float, v0(3)/)
    v0 = (/xpos(1), xpos(2), v0(3)/)
    call win(iview)%texpos_to_world(v0)
    call invmult(v0,win(iview)%sc%world)
    x0 = real(v0,8)

    ! camera axes from two offset points, as the columns of a rotation:
    ! (x,y,z) = (screen right, screen up, toward the viewer)
    if (present(rcam)) then
       call win(iview)%texpos_to_world(vx)
       call win(iview)%texpos_to_world(vy)
       call invmult(vx,win(iview)%sc%world)
       call invmult(vy,win(iview)%sc%world)
       rcam(:,1) = real(vx - v0,8)
       rcam(:,1) = rcam(:,1) / norm2(rcam(:,1))
       rcam(:,2) = real(vy - v0,8)
       rcam(:,2) = rcam(:,2) - dot_product(rcam(:,2),rcam(:,1)) * rcam(:,1)
       rcam(:,2) = rcam(:,2) / norm2(rcam(:,2))
       rcam(:,3) = cross(rcam(:,1),rcam(:,2))
    end if
    ok = .true.

  end subroutine view_click_frame

  !> Window-fraction position of a click at texture position xpos in
  !> view iview, as fractions of the visible view rectangle from its
  !> left and bottom borders (clamped to [0,1]): the coordinates the
  !> window-anchored objects (overlay strings, the axes gizmo) are
  !> placed with.
  module subroutine view_texpos_to_winfrac(iview,xpos,winfrac)
    integer, intent(in) :: iview
    real(c_float), intent(in) :: xpos(2)
    real*8, intent(out) :: winfrac(2)

    real*8 :: d(2)

    associate (w => win(iview))
      ! mousepos_to_texpos maps the view fraction f along the axis of size d
      ! to the texture position (0.5 + (f - 0.5) * d / max(dx,dy)) * FBOside
      ! (with the y fraction measured from the bottom); solve that for f
      d(1) = max(real(w%v_rmax%x - w%v_rmin%x,8),1d0)
      d(2) = max(real(w%v_rmax%y - w%v_rmin%y,8),1d0)
      winfrac = 0.5d0 + (real(xpos,8) / max(real(w%FBOside,8),1d0) - 0.5d0) * maxval(d) / d
    end associate
    winfrac = min(max(winfrac,0d0),1d0)

  end subroutine view_texpos_to_winfrac

  !> Point delivered by a finished vm_pick_atom pick (or a vm_pick_bond
  !> pick that accepts positions) on view iview for system isys: xc =
  !> the clicked atom's position (including its lattice translation),
  !> the midpoint of the clicked bond, the position of the clicked
  !> critical point (pick that accepts positions), or, on an accepted empty-space
  !> click, the click unprojected onto the plane of the scene center, in
  !> cell-frame Cartesian bohr. ok = .false. if the pick delivered
  !> nothing (it was cancelled) or the unprojection failed. Does not
  !> retire the pick.
  module subroutine view_pick_point(iview,isys,xc,ok)
    integer, intent(in) :: iview
    integer, intent(in) :: isys
    real*8, intent(out) :: xc(3)
    logical, intent(out) :: ok

    xc = 0d0
    ok = .false.
    associate(v => win(iview))
      if (v%vmdata%flag /= 1) return
      call pick_position(iview,isys,v%vmdata%idx,v%vmdata%bidx,v%vmdata%latidx,v%vmdata%cpidx,&
         v%vmdata%xpos,xc,ok)
    end associate

  end subroutine view_pick_point

  !> Point under the mouse in view iview, which shows system isys: the
  !> point that a click of a vm_pick_atom pick that accepts positions
  !> would deliver now (see view_pick_point), in cell-frame Cartesian
  !> bohr, and the cell atom under the mouse (iat; zero if there is
  !> none). ok = .false. if the mouse is not over the canvas of the
  !> view, the view shows another system or the unprojection failed.
  module subroutine view_hover_point(iview,isys,xc,iat,ok)
    use interfaces_cimgui
    use systems, only: sys
    integer, intent(in) :: iview
    integer, intent(in) :: isys
    real*8, intent(out) :: xc(3)
    integer, intent(out) :: iat
    logical, intent(out) :: ok

    type(ImVec2) :: pos

    xc = 0d0
    iat = 0
    ok = .false.
    if (.not.win(iview)%mousepos_hover .or. win(iview)%isys /= isys) return
    call igGetMousePos(pos)
    call win(iview)%mousepos_to_texpos(pos)
    associate(v => win(iview))
      if (v%mousepos_idx(1) > 0 .and. v%mousepos_idx(1) <= sys(isys)%c%ncel) iat = v%mousepos_idx(1)
      call pick_position(iview,isys,v%mousepos_idx(1:4),v%mousepos_bidx,v%mousepos_lat,v%mousepos_cp,&
         (/pos%x,pos%y/),xc,ok)
    end associate

  end subroutine view_hover_point

  !> Read and retire the result of a forced atom/point pick that window
  !> idcaller commanded on view iview (viewmode_set_forced with
  !> vm_pick_atom, or vm_pick_bond with acceptempty; a picked bond gives
  !> its midpoint), for system isys with pick session stamp pick.
  !> istat: ipick_pending (still picking), ipick_lost (taken over by
  !> another window, view moved to another system, or the geometry
  !> changed -- the caller should forget the pick), ipick_cancelled
  !> (finished without a point), or ipick_point (finished; xc = picked
  !> point in cell-frame Cartesian bohr: a clicked atom's position
  !> including its lattice translation, or the empty-space click
  !> unprojected onto the plane of the scene center). If present,
  !> cpidx is the clicked critical point (as dl_sphere%cpidx; zero if
  !> none), and latidx the clicked lattice point (as dl_sphere%latidx:
  !> cell and centering vector; zero if none), delivered with
  !> acceptempty or latonly, and atidx the clicked atom (cell index
  !> and lattice vector; zero if none). Releases the forced mode and
  !> resets the view's pick data as needed; the caller keeps only its
  !> own pending marker and the destination of the point.
  module subroutine view_pick_result(iview,idcaller,isys,pick,istat,xc,cpidx,latidx,kpidx,atidx)
    use systems, only: sysc
    integer, intent(in) :: iview
    integer, intent(in) :: idcaller
    integer, intent(in) :: isys
    type(pairpick), intent(in) :: pick
    integer, intent(out) :: istat
    real*8, intent(out) :: xc(3)
    integer, intent(out), optional :: cpidx(5)
    integer, intent(out), optional :: latidx(4)
    integer, intent(out), optional :: kpidx(2)
    integer, intent(out), optional :: atidx(4)

    logical :: okp

    istat = ipick_pending
    xc = 0d0
    if (present(cpidx)) cpidx = 0
    if (present(latidx)) latidx = 0
    if (present(kpidx)) kpidx = 0
    if (present(atidx)) atidx = 0
    associate(v => win(iview))
      if (.not.v%viewmode_owner_is(idcaller)) then
         ! the pick was taken over by another window
         istat = ipick_lost
      elseif (v%isys /= isys .or. pick%is_stale(sysc(isys)%timelastchange_geometry)) then
         ! the view moved to another system or the geometry changed
         ! (stale cell-atom ids): cancel the pick
         call v%viewmode_release_forced(idcaller)
         istat = ipick_lost
      elseif (v%viewmode >= 0) then
         ! the pick finished (nothing delivered means cancelled)
         call view_pick_point(iview,isys,xc,okp)
         istat = merge(ipick_point,ipick_cancelled,okp)
         if (present(cpidx) .and. okp) cpidx = v%vmdata%cpidx
         if (present(latidx) .and. okp) latidx = v%vmdata%latidx
         if (present(kpidx) .and. okp) kpidx = v%vmdata%kpidx
         if (present(atidx) .and. okp) atidx = v%vmdata%idx
         v%vmdata%idx = 0
         v%vmdata%bidx = 0
         v%vmdata%cpidx = 0
         v%vmdata%latidx = 0
         v%vmdata%kpidx = 0
         v%vmdata%flag = 0
      end if
    end associate

  end subroutine view_pick_result

  !> Read and retire the result of a forced on-screen position pick
  !> that window idcaller commanded on view iview (viewmode_set_forced
  !> with vm_pick_atom and acceptempty). The position does not depend
  !> on the system or its geometry, so only a takeover loses the pick.
  !> istat: ipick_pending, ipick_lost (taken over by another window),
  !> ipick_cancelled, or ipick_point (finished; winfrac = the click
  !> as fractions of the view window from the left and bottom, on an
  !> atom or on empty space). winfrac is unchanged unless a point is
  !> delivered. Resets the view's pick data when the pick finishes.
  module subroutine view_pick_winfrac(iview,idcaller,istat,winfrac)
    integer, intent(in) :: iview
    integer, intent(in) :: idcaller
    integer, intent(out) :: istat
    real*8, intent(inout) :: winfrac(2)

    istat = ipick_pending
    associate(v => win(iview))
      if (.not.v%viewmode_owner_is(idcaller)) then
         ! the pick was taken over by another window
         istat = ipick_lost
      elseif (v%viewmode >= 0) then
         ! the pick finished (nothing delivered, or a bond, means cancelled)
         if (v%vmdata%flag == 1 .and. v%vmdata%bidx(1) == 0) then
            call view_texpos_to_winfrac(iview,v%vmdata%xpos,winfrac)
            istat = ipick_point
         else
            istat = ipick_cancelled
         end if
         v%vmdata%idx = 0
         v%vmdata%bidx = 0
         v%vmdata%cpidx = 0
         v%vmdata%latidx = 0
         v%vmdata%flag = 0
      end if
    end associate

  end subroutine view_pick_winfrac

  !> Export the current view to an image file with currently selected
  !> window options. The file name is file and the file format (PNG,
  !> BMP, TGA, JPE) is fformat. nsample = number of samples for
  !> anti-aliasing jpgquality = jpg quality. exportview = export the
  !> view or the whole texture.  npixel = number of pixels in the
  !> export buffer. transparentbg = transparent background. Sets the
  !> w%errmsg flag, which becomes non-zero in case of error.
  module subroutine export_to_image(w,file,fformat,nsample,npixel,transparentbg,&
     exportview,jpgquality,errmsg)
    use interfaces_opengl3
    use interfaces_stb
    use systems, only: sys_init, ok_system
    use tools_io, only: string
    class(window), intent(inout), target :: w
    character(kind=c_char,len=*), intent(in) :: file
    character(kind=c_char,len=*), intent(in) :: fformat
    integer(c_int), intent(in) :: nsample, jpgquality, npixel
    logical, intent(in) :: exportview, transparentbg
    character(kind=c_char,len=:), allocatable, intent(inout) :: errmsg

    integer(c_int), target :: msFBO, endFBO ! framebuffer
    integer(c_int), target :: msFBOdepth, endFBOdepth ! framebuffer, depth buffer
    integer(c_int), target :: msFBOtex, endFBOtex ! framebuffer, texture
    integer :: isys
    integer :: width, height, origin(2)
    integer(c_signed_char), allocatable, target :: data(:)
    character(kind=c_char,len=:), allocatable, target :: str
    integer(c_int) :: idum, nsamp
    integer(c_int), target :: maxsamp

    ! reset the error message
    errmsg = ""

    ! get the scene and the system
    if (.not.associated(w%sc)) then
       errmsg = "Scene is not available for exporting"
       return
    end if
    isys = w%sc%id
    if (.not.ok_system(isys,sys_init) .or. isys /= w%isys) then
       errmsg = "System is not initialized"
       return
    end if

    ! the driver may support fewer samples than requested (software
    ! rendering: 4), and asking for more fails
    nsamp = max(nsample,1_c_int)
    maxsamp = 0
    call glGetIntegerv(GL_MAX_SAMPLES,c_loc(maxsamp))
    if (maxsamp > 0) nsamp = min(nsamp,maxsamp)
    maxsamp = 0
    call glGetIntegerv(GL_MAX_COLOR_TEXTURE_SAMPLES,c_loc(maxsamp))
    if (maxsamp > 0) nsamp = min(nsamp,maxsamp)

    ! generate textures and buffers
    call glGenTextures(1, c_loc(msFBOtex))
    call glGenRenderbuffers(1, c_loc(msFBOdepth))
    call glGenFramebuffers(1, c_loc(msFBO))
    call glGenTextures(1, c_loc(endFBOtex))
    call glGenRenderbuffers(1, c_loc(endFBOdepth))
    call glGenFramebuffers(1, c_loc(endFBO))

    ! textures
    call glBindTexture(GL_TEXTURE_2D_MULTISAMPLE, msFBOtex)
    call glTexImage2DMultisample(GL_TEXTURE_2D_MULTISAMPLE, nsamp, GL_RGBA8, npixel, npixel,&
       int(GL_TRUE,c_signed_char))
    call glBindTexture(GL_TEXTURE_2D, 0)
    call glBindTexture(GL_TEXTURE_2D, endFBOtex)
    call glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA8, npixel, npixel, 0, GL_RGBA, GL_UNSIGNED_BYTE, c_null_ptr)
    call glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR)
    call glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR)
    call glBindTexture(GL_TEXTURE_2D, 0)

    ! render buffer
    call glBindRenderbuffer(GL_RENDERBUFFER, msFBOdepth)
    call glRenderbufferStorageMultisample(GL_RENDERBUFFER, nsamp, GL_DEPTH_COMPONENT24, npixel, npixel)
    call glBindRenderbuffer(GL_RENDERBUFFER, 0)
    call glBindRenderbuffer(GL_RENDERBUFFER, endFBOdepth)
    call glRenderbufferStorage(GL_RENDERBUFFER, GL_DEPTH_COMPONENT24, npixel, npixel)
    call glBindRenderbuffer(GL_RENDERBUFFER, 0)

    ! frame buffer
    call glBindFramebuffer(GL_FRAMEBUFFER, msFBO)
    call glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D_MULTISAMPLE, msFBOtex, 0)
    call glFramebufferRenderbuffer(GL_FRAMEBUFFER, GL_DEPTH_ATTACHMENT, GL_RENDERBUFFER, msFBOdepth)
    if (glCheckFramebufferStatus(GL_FRAMEBUFFER) /= GL_FRAMEBUFFER_COMPLETE) then
       errmsg = "Failed creating the multi-sampled framebuffer (too large?)"
       goto 999
    end if
    call glBindFramebuffer(GL_FRAMEBUFFER, endFBO)
    call glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, endFBOtex, 0)
    call glFramebufferRenderbuffer(GL_FRAMEBUFFER, GL_DEPTH_ATTACHMENT, GL_RENDERBUFFER, endFBOdepth)
    if (glCheckFramebufferStatus(GL_FRAMEBUFFER) /= GL_FRAMEBUFFER_COMPLETE) then
       errmsg = "Failed creating the render framebuffer (too large?)"
       goto 999
    end if
    call glBindFramebuffer(GL_FRAMEBUFFER, 0)

    ! render the scene to the multisampled framebuffer
    call glBindFramebuffer(GL_FRAMEBUFFER, msFBO)
    call glViewport(0_c_int,0_c_int,npixel,npixel)
    if (transparentbg) then
       call glClearColor(w%sc%bgcolor(1),w%sc%bgcolor(2),w%sc%bgcolor(3),0._c_float)
    else
       call glClearColor(w%sc%bgcolor(1),w%sc%bgcolor(2),w%sc%bgcolor(3),1._c_float)
    end if
    call glClear(ior(GL_COLOR_BUFFER_BIT,GL_DEPTH_BUFFER_BIT))
    call w%sc%render(nopreviews=.true.)
    call glBindFramebuffer(GL_FRAMEBUFFER, 0)

    ! blit the multisampled buffer to the normal colorbuffer
    call glBindFramebuffer(GL_READ_FRAMEBUFFER, msFBO)
    call glBindFramebuffer(GL_DRAW_FRAMEBUFFER, endFBO)
    call glBlitFramebuffer(0, 0, npixel, npixel, 0, 0, npixel, npixel, GL_COLOR_BUFFER_BIT, GL_LINEAR)
    call glBindFramebuffer(GL_READ_FRAMEBUFFER, 0)
    call glBindFramebuffer(GL_DRAW_FRAMEBUFFER, 0)

    ! Read from the regular framebuffer into the data array
    call glBindFramebuffer(GL_FRAMEBUFFER, endFBO)
    call w%export_image_size(npixel,exportview,width,height,origin)
    allocate(data(4 * width * height))
    data = 0_c_signed_char
    call glReadPixels(origin(1), origin(2), width, height, GL_RGBA, GL_UNSIGNED_BYTE, c_loc(data))
    call glBindFramebuffer(GL_FRAMEBUFFER, 0)
    if (glCheckFramebufferStatus(GL_FRAMEBUFFER) /= GL_FRAMEBUFFER_COMPLETE) &
       errmsg = "Error rendering export image"

    ! write the file. glReadPixels returns rows bottom-to-top while stb writes
    ! top-to-bottom, so flip vertically on write to match the on-screen view.
    call stbi_flip_vertically_on_write(1_c_int)
    str = trim(file) // c_null_char
    if (fformat(1:3) == "PNG") then
       idum = stbi_write_png(c_loc(str), width, height, 4, c_loc(data), 4*width)
    elseif (fformat(1:3) == "BMP") then
       idum = stbi_write_bmp(c_loc(str), width, height, 4, c_loc(data))
    elseif (fformat(1:3) == "TGA") then
       idum = stbi_write_tga(c_loc(str), width, height, 4, c_loc(data))
    elseif (fformat(1:3) == "JPE") then
       idum = stbi_write_jpg(c_loc(str), width, height, 4, c_loc(data), jpgquality)
    else
       idum = 0
       errmsg = "Unknown file format: "  // string(fformat)
    end if
    call stbi_flip_vertically_on_write(0_c_int)
    if (idum == 0) &
       errmsg = "Error exporting image to file: "  // string(file)

999 continue

    ! delete the buffers
    call glBindFramebuffer(GL_FRAMEBUFFER, 0)
    call glDeleteTextures(1, c_loc(msFBOtex))
    call glDeleteRenderbuffers(1, c_loc(msFBOdepth))
    call glDeleteFramebuffers(1, c_loc(msFBO))
    call glDeleteTextures(1, c_loc(endFBOtex))
    call glDeleteRenderbuffers(1, c_loc(endFBOdepth))
    call glDeleteFramebuffers(1, c_loc(endFBO))

  end subroutine export_to_image

  !> Export the current system to a PNG file using the same file name
  !> but with png extension, using all defaults
  module subroutine export_to_png_simple(w)
    use systems, only: sys_loaded_not_init, ok_system
    class(window), intent(inout), target :: w

    character(kind=c_char,len=:), allocatable :: file, errmsg

    character(kind=c_char,len=3), parameter :: fformat = "PNG"
    integer(c_int), parameter :: nsample = 16
    integer(c_int), parameter :: jpgquality = 90
    logical, parameter :: exportview = .true.
    logical, parameter :: transparentbg = .true.

    ! get the root of the file name and append the png extension
    if (.not.ok_system(w%isys,sys_loaded_not_init)) return
    file = okfile_default(w%isys,"image","png",uselastdir=.false.)

    ! export
    call w%export_to_image(file,fformat,nsample,w%FBOside,transparentbg,exportview,&
       jpgquality,errmsg)

  end subroutine export_to_png_simple

  !> Compute the size in pixels (width x height) of the image that
  !> export_to_image writes with render buffer size npixel and,
  !> optionally, the origin of the crop rectangle in the buffer. If
  !> exportview, the current viewport rectangle is cropped from the
  !> buffer; otherwise the whole buffer is used.
  module subroutine export_image_size(w,npixel,exportview,width,height,origin)
    class(window), intent(inout), target :: w
    integer(c_int), intent(in) :: npixel
    logical, intent(in) :: exportview
    integer, intent(out) :: width, height
    integer, intent(out), optional :: origin(2)

    type(ImVec2) :: x0, x1

    if (.not.exportview) then
       ! whole texture
       width = npixel
       height = npixel
       if (present(origin)) origin = 0
    else
       ! viewport only
       x0 = w%v_rmin
       x1 = w%v_rmax
       call w%mousepos_to_texpos(x0)
       call w%mousepos_to_texpos(x1)
       ! the texture is presented right-side up, so v_rmin (screen top) maps to
       ! the larger texture row and v_rmax to the smaller; use abs/min so the
       ! crop rectangle (glReadPixels origin is the lower-left) is well defined
       width = min(nint(abs(x1%x - x0%x) / real(w%FBOside,8) * npixel),npixel)
       height = min(nint(abs(x1%y - x0%y) / real(w%FBOside,8) * npixel),npixel)
       if (present(origin)) then
          origin(1) = max(nint(min(x0%x,x1%x) / real(w%FBOside,8) * npixel),0)
          origin(2) = max(nint(min(x0%y,x1%y) / real(w%FBOside,8) * npixel),0)
       end if
    end if

  end subroutine export_image_size

  !> Add a new representation with the given type and flavor to this
  !> view window's scene, then open the edit representation window for
  !> it. An isosurface is bound to field ifield, if given, instead of
  !> the reference field. Returns its id in irep (0 if it could not be
  !> made). Does nothing if the scene is not available.
  !> add_representation flags the scene for rebuild. With reuse, no
  !> representation is added if the scene has one of this type
  !> already: the first one in the object list is shown, and its
  !> editor opened (or raised).
  module subroutine add_rep_and_edit(w,itype,flavor,ifield,irep,reuse)
    use representations, only: reptype_isosurface, reptype_is_recip, reptype_surface
    use systems, only: sysc, atprop_mesh_regions, atprop_region_at
    class(window), intent(inout), target :: w
    integer, intent(in) :: itype, flavor
    integer, intent(in), optional :: ifield
    integer, intent(out), optional :: irep
    logical, intent(in), optional :: reuse

    integer :: i, id, idw, ireg
    logical :: reuse_
    integer, allocatable :: imesh(:)
    logical, allocatable :: drawn(:)

    reuse_ = .false.
    if (present(reuse)) reuse_ = reuse
    if (present(irep)) irep = 0
    ! the view shows the space of the object (real/reciprocal)
    if (reptype_is_recip(itype) .neqv. w%kspace) call w%view_set_kspace(reptype_is_recip(itype))
    if (.not.associated(w%sc)) return
    if (w%sc%isinit == 0) call w%sc%init(w%isys)

    ! with reuse, edit the first object of this type in the object
    ! list, if there is one, and show it if it was hidden
    if (reuse_) then
       id = 0
       do i = 1, w%sc%nrep
          if (.not.w%sc%rep(i)%isinit .or. w%sc%rep(i)%type /= itype) cycle
          if (id == 0) then
             id = i
          elseif (w%sc%rep(i)%iord < w%sc%rep(id)%iord) then
             id = i
          end if
       end do
       if (id > 0) then
          if (.not.w%sc%rep(id)%shown) then
             w%sc%rep(id)%shown = .true.
             w%sc%forcebuildlists = .true.
          end if
          idw = stack_create_window(wintype_editrep,.true.,isys=w%isys,irep=id,&
             idparent=w%id,orraise=-1)
          if (present(irep)) irep = id
          return
       end if
    end if

    call w%sc%add_representation(itype,flavor,id=id)
    if (id <= 0) return
    if (itype == reptype_isosurface) then
       ! bind the field first: set_field re-stages an ungenerated grid,
       ! and benchmarking the reference field would price one never drawn
       if (present(ifield)) &
          call w%sc%rep(id)%iso%set_field(w%isys,ifield)
       ! a new isosurface picks a grid it can sample quickly and draws
       ! right away, instead of waiting for the user to commit one
       call w%sc%rep(id)%iso%autogrid(w%isys)
    elseif (itype == reptype_surface) then
       ! a new surface object draws the first region of the atomic
       ! properties with a surface that no other object of the scene
       ! draws or, if they all are, the first with a surface
       allocate(drawn(sysc(w%isys)%atprop%r%nattr))
       drawn = .false.
       do i = 1, w%sc%nrep
          if (.not.w%sc%rep(i)%isinit .or. w%sc%rep(i)%type /= reptype_surface) cycle
          if (.not.w%sc%rep(i)%surf%set) cycle
          ireg = atprop_region_at(w%isys,w%sc%rep(i)%surf%x)
          if (ireg >= 1 .and. ireg <= size(drawn)) drawn(ireg) = .true.
       end do
       call atprop_mesh_regions(w%isys,imesh)
       ireg = 0
       do i = 1, size(imesh)
          if (ireg == 0) ireg = imesh(i)
          if (.not.drawn(imesh(i))) then
             ireg = imesh(i)
             exit
          end if
       end do
       if (ireg > 0) call w%sc%rep(id)%surface_set_region(ireg)
    end if
    idw = stack_create_window(wintype_editrep,.true.,isys=w%isys,irep=id,&
       idparent=w%id,orraise=-1)
    if (id > 0) call w%sc%undo_note("Add " // trim(w%sc%rep(id)%name))
    if (present(irep)) irep = id

  end subroutine add_rep_and_edit

  !> Arm tool itool (objtool_*, or objtool_kind0 + a kind of the object
  !> type itype) of the object editing mode of view w, which the view
  !> owns whether the tool comes from its annotation row or from the
  !> toolbar of an object editor. A drawing tool works on object irep
  !> of the scene (an object editor); irep = 0 picks the current object
  !> of type itype, which is made with the first item if there is none,
  !> and irep = -1 makes a new one with the first item (the Draw menu).
  !> The select and remove tools work on all the objects edited with
  !> the mouse (itype = 0 from the annotation row; irep, if positive,
  !> is the object they start on). objtool_none releases the mode.
  module subroutine annot_set_tool(w,itype,itool,irep)
    class(window), intent(inout), target :: w
    integer, intent(in) :: itype, itool, irep

    integer :: ig

    w%oe%op = objop_none
    w%oe%rpress = .false.
    w%oe%cpress = .false.
    w%forcerender = .true.
    if (itool == objtool_none .or. .not.associated(w%sc)) then
       call w%viewmode_release_forced(w%id,vm_objedit)
       w%annot%itool = objtool_none
       return
    end if

    ! the picks of a measuring tool do not survive a change of tool
    call objedit_drop_picks(w)
    w%annot%itool = itool
    w%annot%itype = itype
    w%annot%newrep = (irep < 0)
    if (irep > 0) then
       call w%annot%rref%set(w%sc,irep)
    elseif (irep < 0) then
       w%annot%rref = rep_ref()
    end if
    ig = annot_group(itype)
    if (irep == 0 .and. ig > 0 .and. itool > objtool_kind0) then
       if (annot_isobj(ig)) call w%annot%rref%set(w%sc,annot_find_rep(w,itype))
    end if
    if (ig > 0 .and. itool > objtool_kind0) w%annot%face(ig) = itool
    call w%viewmode_set_forced(vm_objedit,objtool_prompt(itype,itool),w%id)

  end subroutine annot_set_tool

  !> Open (or raise) the editor of the object the annotation tool of
  !> view w works on. If focustext, the text box of the editor (a text
  !> object) takes the keyboard.
  module subroutine annot_edit_object(w,focustext)
    class(window), intent(inout), target :: w
    logical, intent(in), optional :: focustext

    integer :: idw, irep

    irep = annot_irep(w)
    if (.not.annot_valid(w,irep,0)) return
    idw = stack_create_window(wintype_editrep,.true.,isys=w%isys,irep=irep,&
       idparent=w%id,orraise=-1)
    if (present(focustext)) then
       if (focustext) win(idw)%editrep_focustext = igGetFrameCount()
    end if

  end subroutine annot_edit_object

  !> Draw the annotation row of view w under its toolbar, if it is
  !> shown: the button that opens the editor of the object the tools
  !> work on, and the select and remove tools, which work on all the
  !> objects edited with the mouse; then one button per object type of
  !> annot_types, with the tool last armed in its group (the arrow next
  !> to it, or a right click on it, offers the others). The armed tool follows
  !> the mode of the view: it goes off when the view leaves the object
  !> editing mode. ttshown = the tooltip flag.
  subroutine draw_annot_row(w,ttshown)
    use utils, only: iw_icon_togglebutton, iw_tooltip, iw_flyout_button, iw_text, iw_caption_below
    use systems, only: sys
    use icons, only: icon_tex, icon_ui_objprops
    use representations, only: repflavor_name
    use tools_io, only: string
    class(window), intent(inout), target :: w
    logical, intent(inout) :: ttshown

    integer :: ig, i, k, itype
    logical :: enabled, openpop, ismol
    character(len=:), allocatable :: whye
    type(ImVec2) :: p0
    integer, allocatable :: tools(:), icons(:)
    character(len=2), allocatable :: falls(:)
    character(kind=c_char,len=:), allocatable, target :: strpop

    ! the captions of the select and remove tools
    character(len=6), parameter :: rowcaps(2) = (/"Select","Delete"/)

    ! the tool goes off if the view left the mode
    if (w%annot%itool /= objtool_none .and..not.(w%viewmode == vm_objedit .and.&
       w%viewmode_owner_is(w%id))) w%annot%itool = objtool_none
    if (.not.w%annot%shown) return
    enabled = associated(w%sc)
    ismol = .false.
    if (enabled) ismol = sys(w%isys)%c%ismolecule

    ! the editor of the object the tools work on, and the select and
    ! remove tools, for all the object types
    whye = "the tools are not working on an object"
    if (.not.enabled) whye = why_noscene
    if (iw_icon_togglebutton("annoteditbutton",icon_tex(icon_ui_objprops),"Ed",&
       disabled=.not.enabled .or. .not.annot_valid(w,annot_irep(w),0),caption="Edit")) &
       call w%annot_edit_object()
    call iw_tooltip("Open the editor of the object the tools are working on: the list of its &
       &items, and their colors, sizes, and styles",ttshown,why=whye)
    call objtool_list(0,tools,icons,falls)
    do i = 1, size(tools)
       call tool_button(0,tools(i),icons(i),falls(i),.true.,"",caption=trim(rowcaps(i)))
    end do

    ! one button per object type, with the tool last armed in it; the
    ! others in a popup
    do ig = 1, nannot
       itype = annot_types(ig)
       call igSameLine(0._c_float,-1._c_float)
       call igSeparatorEx(ImGuiSeparatorFlags_Vertical)
       call objtool_list(itype,tools,icons,falls)
       k = findloc(tools,w%annot%face(ig),1)
       call tool_button(itype,tools(k),icons(k),falls(k),.true.,". The arrow next to this " //&
          "button, or a right click on it, has the other " // trim(repflavor_name(annot_flavor(itype))) //&
          " tools")
       openpop = enabled .and. igIsItemHovered(ImGuiHoveredFlags_None) .and.&
          igIsMouseClicked(ImGuiMouseButton_Right,.false._c_bool)
       call igGetItemRectMin(p0)
       call igSameLine(0._c_float,1._c_float)
       if (iw_flyout_button("##annotmore" // string(ig),disabled=.not.enabled)) openpop = .true.
       call iw_tooltip("More " // trim(repflavor_name(annot_flavor(itype))) // " tools",ttshown,&
          why=why_noscene)
       call iw_caption_below(trim(annot_caption(ig)),xmin=p0%x)

       strpop = "##annotpopup" // string(ig) // c_null_char
       if (openpop) call igOpenPopup_Str(c_loc(strpop),ImGuiPopupFlags_None)
       if (igBeginPopup(c_loc(strpop),ImGuiWindowFlags_None)) then
          call iw_text(trim(repflavor_name(annot_flavor(itype))),highlight=.true.)
          if (itype == reptype_atoms) call atomtool_group_combo()
          k = 0
          do i = 1, size(tools)
             if (tools(i) <= objtool_kind0) cycle
             ! the shift tool is armed by its lattice directions (atomtool_extras)
             if (itype == reptype_atoms .and. tools(i) == objtool_kind0+atomtool_shift) cycle
             k = k + 1
             call tool_button(itype,tools(i),icons(i),falls(i),k > 1,"",inpopup=.true.)
          end do
          if (itype == reptype_atoms) call atomtool_extras()
          call igEndPopup()
       end if
    end do

  contains
    !> The button of tool itool of object type itype (0 = select and
    !> remove, for all the types), with icon icon and fallback text fall,
    !> on the same line as the previous one if sameline. more is added to
    !> its tooltip. A click arms the tool, or turns it off if it was
    !> armed; in a popup (inpopup), it also closes the popup.
    subroutine tool_button(itype,itool,icon,fall,sameline,more,inpopup,caption)
      use gui_main, only: tooltip_enabled
      integer, intent(in) :: itype, itool, icon
      character(len=*), intent(in) :: fall, more
      logical, intent(in) :: sameline
      logical, intent(in), optional :: inpopup
      character(len=*), intent(in), optional :: caption

      logical :: armed, dis, isshift

      if (itype == 0) then
         armed = (w%annot%itool == itool)
      else
         armed = (w%annot%itool == itool .and. w%annot%itype == itype)
      end if
      ! the shift tool needs lattice vectors (but it can always be turned off)
      isshift = (itype == reptype_atoms .and. itool == objtool_kind0+atomtool_shift)
      dis = .not.enabled .or. (ismol .and. .not.armed .and. isshift)
      if (iw_icon_togglebutton("##annottool" // string(itype) // "_" // string(itool),&
         icon_tex(icon),trim(fall),state=armed,disabled=dis,sameline=sameline,&
         caption=caption)) then
         if (armed) then
            call w%annot_set_tool(itype,itool,0)
         else
            call w%annot_set_tool(0,objtool_none,0)
         end if
         if (present(inpopup)) then
            if (inpopup) call igCloseCurrentPopup()
         end if
      end if
      if (tooltip_enabled) then
         if (igIsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled)) then
            call iw_tooltip(objtool_hint(itype,itool) // more,ttshown,&
               why=why_if(enabled,why_nocrys,why_noscene))
         end if
      end if

    end subroutine tool_button

    !> The combo of the groups the atom tools act on, in the popup of the
    !> atom tools: the clicked atom alone, or all the atoms in its
    !> symmetry-unique atom (crystals only), species, or molecule.
    subroutine atomtool_group_combo()
      use systems, only: atlisttype_species, atlisttype_nneq, atlisttype_nmol
      use utils, only: iw_combo_simple

      integer :: ival
      integer, allocatable :: atypes(:)
      character(len=:), allocatable :: stropt
      logical :: changed

      if (ismol) then
         atypes = (/0,atlisttype_species,atlisttype_nmol/)
         stropt = "Atom" // c_null_char // "Species" // c_null_char // "Molecule" // c_null_char
      else
         atypes = (/0,atlisttype_nneq,atlisttype_species,atlisttype_nmol/)
         stropt = "Atom" // c_null_char // "Symmetry unique" // c_null_char // "Species" //&
            c_null_char // "Molecule" // c_null_char
      end if
      stropt = stropt // c_null_char // c_null_char
      ! a choice not offered here (symmetry unique in a molecule) shows
      ! as Atom, but is kept until another is chosen
      ival = findloc(atypes,w%annot%atype,1)
      if (ival == 0) ival = 1

      call igAlignTextToFramePadding()
      call iw_text("Apply to")
      call iw_combo_simple("##annotatomgroup",stropt,ival,sameline=.true.,startsatone=.true.,&
         changed=changed)
      call iw_tooltip("The atoms the atom tools act on: the clicked atom (or the selection, &
         &if the atom is in it) alone, or all the atoms in the same symmetry-unique atom, &
         &species, or molecule",ttshown)
      if (changed) w%annot%atype = atypes(ival)

    end subroutine atomtool_group_combo

    !> The paint color, the lattice directions that arm the shift tool
    !> (the armed one highlighted; disabled in a molecule), and the reset
    !> button, in the popup of the atom tools. The reset brings the atom
    !> styles of the atom-based objects and the Show masks of the Display
    !> back to the defaults, grouped by species. The polyhedra are left
    !> alone: the polyhedron tool undoes itself (a second click), and
    !> their defaults are not what the tool started from.
    subroutine atomtool_extras()
      use representations, only: reptype_is_atombased
      use systems, only: atlisttype_species
      use utils, only: iw_coloredit, iw_button, iw_caption_width
      use gui_main, only: g

      integer :: i, k
      logical :: ldum, shiftarmed, sel
      real(c_float) :: pad
      type(ImVec2) :: pmin

      character(len=2), parameter :: dirs(6) = (/"+a","-a","+b","-b","+c","-c"/)
      integer(c_int), parameter :: dirv(3,6) = reshape((/1,0,0, -1,0,0, 0,1,0, 0,-1,0,&
         0,0,1, 0,0,-1/),shape(dirv))

      ! the swatch, with room on both sides for its caption
      pad = max(0.5_c_float * (iw_caption_width("Paint") - igGetFrameHeight()),0._c_float)
      call igSetCursorPosX(igGetCursorPosX() + pad)
      ldum = iw_coloredit("##annotpaint",rgb=w%annot%paint_rgb)
      call iw_tooltip("Color of the paint tool",ttshown)
      call iw_caption_below("Paint")

      call igSameLine(0._c_float,pad + g%Style%ItemSpacing%x)
      call igSeparatorEx(ImGuiSeparatorFlags_Vertical)
      ! the lattice directions, which arm the shift tool along them (or
      ! turn it off, if armed along it), as the tool buttons do; the
      ! armed one in the color of an armed tool button
      shiftarmed = (w%annot%itype == reptype_atoms .and. w%annot%itool == objtool_kind0+atomtool_shift)
      do k = 1, 6
         sel = shiftarmed .and. all(w%annot%shift_lvec == dirv(:,k))
         if (iw_button(dirs(k) // "##annotshift",sameline=.true.,disabled=ismol,selected=sel)) then
            if (sel) then
               call w%annot_set_tool(0,objtool_none,0)
            else
               w%annot%shift_lvec = dirv(:,k)
               call w%annot_set_tool(reptype_atoms,objtool_kind0+atomtool_shift,0)
            end if
            call igCloseCurrentPopup()
         end if
         call iw_tooltip("Lattice shift: click atoms to draw them one cell along " // dirs(k) //&
            ". Click the armed direction again to turn the tool off",ttshown,&
            why=why_nocrys)
         if (k == 1) call igGetItemRectMin(pmin)
      end do
      call iw_caption_below("Lattice Shift",xmin=pmin%x)

      call igSameLine(0._c_float,-1._c_float)
      call igSeparatorEx(ImGuiSeparatorFlags_Vertical)
      if (iw_button("Reset##annotatomreset",danger=.true.,sameline=.true.)) then
         do i = 1, w%sc%nrep
            associate(r => w%sc%rep(i))
              if (.not.r%isinit .or. r%owner /= 0) cycle
              if (.not.reptype_is_atombased(r%type)) cycle
              r%atoms%style%type = atlisttype_species
              call r%atoms%style%reset(r)
            end associate
         end do
         w%sc%disp%atype = atlisttype_species
         call w%sc%disp%reset_shown(w%isys)
         w%sc%forcebuildlists = .true.
         w%sc%nextbuildlists_fixcam = .true.
         call w%sc%undo_note("Reset atom styles")
         call igCloseCurrentPopup()
      end if
      call iw_tooltip("Bring the colors and sizes of the atoms back to the defaults, show &
         &all the hidden atoms and molecules, and undo their lattice-vector shifts (the &
         &polyhedron tool undoes itself: click the atom again)",ttshown)

    end subroutine atomtool_extras
  end subroutine draw_annot_row

  !> Show or hide the annotation row of view w; hiding it turns its
  !> tool off.
  subroutine annot_toggle(w)
    class(window), intent(inout), target :: w

    w%annot%shown = .not.w%annot%shown
    if (.not.w%annot%shown .and. w%annot%itool /= objtool_none) &
       call w%annot_set_tool(0,objtool_none,0)

  end subroutine annot_toggle

  !> The Draw menu entry of the object type itype, one of annot_types
  !> (the axes have their own editor instead), in view w: show the
  !> annotation row and arm the tool on the button of the type, whose
  !> first item goes to a new object.
  subroutine annot_draw_menu(w,itype)
    class(window), intent(inout), target :: w
    integer, intent(in) :: itype

    if (.not.associated(w%sc)) return
    if (w%sc%isinit == 0) call w%sc%init(w%isys)
    w%annot%shown = .true.
    call w%annot_set_tool(itype,w%annot%face(annot_group(itype)),-1)

  end subroutine annot_draw_menu

  !> Whether irep is an object of the scene of view w of type itype
  !> (with itype = 0, of any of the types in annot_types whose tools
  !> work on objects).
  function annot_valid(w,irep,itype) result(ok)
    class(window), intent(in) :: w
    integer, intent(in) :: irep, itype
    logical :: ok

    ok = associated(w%sc)
    if (ok) ok = (irep >= 1 .and. irep <= w%sc%nrep)
    if (ok) ok = w%sc%rep(irep)%isinit
    if (.not.ok) return
    if (itype > 0) then
       ok = (w%sc%rep(irep)%type == itype)
    else
       ok = any(annot_types == w%sc%rep(irep)%type .and. annot_isobj)
    end if

  end function annot_valid

  !> The slot of the object the annotation tool of view w works on, 0
  !> if none (or it is gone).
  function annot_irep(w) result(irep)
    class(window), intent(in) :: w
    integer :: irep

    irep = 0
    if (associated(w%sc)) irep = w%annot%rref%get(w%sc)

  end function annot_irep

  !> The current object of type itype in the scene of view w: the one
  !> the annotation tool works on, if it has that type, else the last
  !> one of the scene. 0 if there is none.
  function annot_find_rep(w,itype) result(irep)
    class(window), intent(in) :: w
    integer, intent(in) :: itype
    integer :: irep

    irep = annot_irep(w)
    if (annot_valid(w,irep,itype)) return
    do irep = w%sc%nrep, 1, -1
       if (annot_valid(w,irep,itype)) return
    end do
    irep = 0

  end function annot_find_rep

  !> The group of object type itype in the annotation row (its index in
  !> annot_types), 0 if it has none.
  pure function annot_group(itype) result(ig)
    integer, intent(in) :: itype
    integer :: ig

    ig = findloc(annot_types,itype,1)

  end function annot_group

  !> What tool itool (objtool_*, or objtool_kind0 + a kind) of the
  !> object type itype did to the objects, for the Undo/Redo menu items
  !> (itype = 0 for the select and remove tools of the annotation row):
  !> the atom tools by name, the others by the kind of object.
  function objedit_undo_label(itype,itool) result(str)
    use representations, only: repflavor_name
    integer, intent(in) :: itype, itool
    character(len=:), allocatable :: str

    if (itool == objtool_select) then
       str = "Edit annotation"
    elseif (itool == objtool_remove) then
       str = "Remove annotation"
    elseif (itype == reptype_atoms) then
       select case (itool - objtool_kind0)
       case (atomtool_paint)
          str = "Paint atoms"
       case (atomtool_enlarge)
          str = "Enlarge atoms"
       case (atomtool_shrink)
          str = "Shrink atoms"
       case (atomtool_hide)
          str = "Hide atoms"
       case (atomtool_poly)
          str = "Show/hide polyhedra"
       case (atomtool_label)
          str = "Show/hide labels"
       case (atomtool_shift)
          str = "Shift atoms"
       case default
          str = "Edit atoms"
       end select
    else
       str = "Edit " // trim(repflavor_name(annot_flavor(itype)))
    end if

  end function objedit_undo_label

  !> The flavor of the objects of type itype (one of annot_types).
  function annot_flavor(itype) result(iflv)
    use representations, only: repflavor_planar, repflavor_shapes, repflavor_text,&
       repflavor_measure, repflavor_axes, repflavor_unknown, repflavor_atoms_basic
    integer, intent(in) :: itype
    integer :: iflv

    select case (itype)
    case (reptype_atoms)
       iflv = repflavor_atoms_basic
    case (reptype_planar)
       iflv = repflavor_planar
    case (reptype_shapes)
       iflv = repflavor_shapes
    case (reptype_text)
       iflv = repflavor_text
    case (reptype_measure)
       iflv = repflavor_measure
    case (reptype_axes)
       iflv = repflavor_axes
    case default
       iflv = repflavor_unknown
    end select

  end function annot_flavor

  !> Whether object r (one of annot_types) has no items. The axes are
  !> never empty: they are drawn as soon as they exist.
  function annot_empty(r) result(ok)
    use representations, only: representation
    type(representation), intent(in) :: r
    logical :: ok

    select case (r%type)
    case (reptype_planar)
       ok = (r%planar%nshape == 0)
    case (reptype_shapes)
       ok = (r%shapes%nshape == 0)
    case (reptype_text)
       ok = (r%text%ntext == 0)
    case (reptype_measure)
       ok = (r%measure%nitem == 0)
    case default
       ok = .false.
    end select

  end function annot_empty

  !> Unselect the selected item of object r (the select tool moved to
  !> another object).
  subroutine annot_unselect(r)
    use representations, only: representation
    type(representation), intent(inout) :: r

    select case (r%type)
    case (reptype_planar)
       r%planar%isel = 0
    case (reptype_shapes)
       r%shapes%isel = 0
    case (reptype_text)
       r%text%isel = 0
    case (reptype_measure)
       r%measure%isel = 0
    end select

  end subroutine annot_unselect

  !xx! private procedures

  !> Whether the system shown in view w has atoms selected.
  function selection_active(w)
    use systems, only: sysc, nsys
    class(window), intent(in) :: w
    logical :: selection_active

    selection_active = .false.
    if (w%isys < 1 .or. w%isys > nsys) return
    if (allocated(sysc(w%isys)%highlight_rgba)) &
       selection_active = any(sysc(w%isys)%highlight_rgba >= 0._c_float)

  end function selection_active

  !> Position of what a pick in view iview identifies, for system
  !> isys: the atom idx (cell atom and lattice translation), the bond
  !> bidx (the midpoint of its two atom images), the lattice point
  !> latidx, the critical point cpidx (a cell CP of its field,
  !> possibly stale) or, with none of them, the texture position xpos
  !> unprojected onto the plane of the scene center. xc is in
  !> cell-frame Cartesian bohr; ok = .false. if the unprojection
  !> failed.
  subroutine pick_position(iview,isys,idx,bidx,latidx,cpidx,xpos,xc,ok)
    use systems, only: sys
    integer, intent(in) :: iview
    integer, intent(in) :: isys
    integer(c_int), intent(in) :: idx(4)
    integer(c_int), intent(in) :: bidx(8)
    integer(c_int), intent(in) :: latidx(4)
    integer(c_int), intent(in) :: cpidx(5)
    real(c_float), intent(in) :: xpos(2)
    real*8, intent(out) :: xc(3)
    logical, intent(out) :: ok

    xc = 0d0
    ok = .false.
    if (idx(1) > 0 .and. idx(1) <= sys(isys)%c%ncel) then
       ! an atom was clicked: use its position
       xc = sys(isys)%c%x2c(sys(isys)%c%atcel(idx(1))%x + idx(2:4))
       ok = .true.
    elseif (bidx(1) > 0) then
       ! a bond was clicked: the midpoint of its two atom images
       associate(c => sys(isys)%c, b => bidx)
         xc = 0.5d0 * (c%x2c(c%atcel(b(1))%x + b(2:4)) + c%x2c(c%atcel(b(5))%x + b(6:8)))
       end associate
       ok = .true.
    elseif (latidx(4) > 0) then
       ! a lattice point was clicked: its position
       associate(c => sys(isys)%c, l => latidx)
         ok = (l(4) <= c%ncv)
         if (ok) xc = c%x2c(l(1:3) + c%cen(:,l(4)))
       end associate
       if (.not.ok) call view_click_frame(iview,xpos,xc,ok)
    else
       ! a critical point was clicked: its position (cpidx is a cell
       ! CP of the field, possibly stale)
       if (cpidx(1) > 0 .and. sys(isys)%goodfield(cpidx(5))) then
          associate(f => sys(isys)%f(cpidx(5)), cp => cpidx)
            ok = (cp(1) <= f%ncpcel)
            if (ok) xc = sys(isys)%c%x2c(f%cpcel(cp(1))%x + cp(2:4))
          end associate
       end if

       ! empty space (or a stale CP): unproject the click onto the
       ! plane of the scene center
       if (.not.ok) call view_click_frame(iview,xpos,xc,ok)
    end if

  end subroutine pick_position

end submodule view
