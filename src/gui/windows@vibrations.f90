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

! Routines for the vibrations window.
submodule (windows) vibrations
  use interfaces_cimgui
  implicit none
contains

  !> Draw the vibrations window
  module subroutine draw_vibrations(w)
    use interfaces_glfw, only: glfwGetTime
    use crystalseedmod, only: crystalseed
    use scenes, only: anim_speed_default, anim_amplitude_default, anim_amplitude_max,&
       anim_speed_max
    use systems, only: sysc, sys, sys_init, add_systems_from_seeds,&
       launch_initialization_thread, ok_system
    use utils, only: iw_table_headers_row, iw_text, iw_button, iw_tooltip, iw_calcheight, iw_calcwidth, iw_combo_simple,&
       iw_radiobutton, iw_dragfloat_real8, iw_close_event, iw_setpos_bottomright, iw_table_column,&
       iw_separatortext,&
       iw_checkbox, iw_coloredit
    use tools_math, only: rational_approx
    use tools_io, only: string, ioj_right
    use param, only: cm1tothz, bohrtoa
    class(window), intent(inout), target :: w

    logical(c_bool) :: selected
    logical :: doquit, goodsys, vib_ok, goodparent, ldum, fset, syschanged, viewchanged
    integer :: isys, isysold, iview, iviewold, i, digits, iaux, iwrite
    integer*8 :: uidold
    ! the tables of the window that can be written as text
    integer, parameter :: itable_qpoints = 1, itable_freqs = 2
    integer(c_int) :: flags
    character(kind=c_char,len=:), allocatable, target :: s, str1, strl
    type(ImVec2) :: sz0, szero
    real*8 :: unitfactor, xx(3)
    integer*8 :: q, r(3)
    type(crystalseed), allocatable :: seed(:)

    integer, parameter :: ic_q_id = 0
    integer, parameter :: ic_q_qpt = 1
    real*8, parameter :: rational_approx_eps = 1d-3
    integer, parameter :: maxncell_suggest = 20 ! largest suggested periodicity the Set button applies

    logical, save :: ttshown = .false. ! tooltip flag

    ! this window acts on the system shown in its anchor view
    isysold = w%isys
    iviewold = w%vibrations_iview
    uidold = w%vibrations_viewuid
    goodparent = w%anchor(iview,isys,syschanged)
    if (goodparent) then
       w%vibrations_iview = iview
       w%vibrations_viewuid = win(iview)%uid
    end if
    viewchanged = .false.
    if (goodparent .and..not.w%firstpass) viewchanged = syschanged .or. (win(iview)%uid /= uidold)

    ! initialize state
    if (w%firstpass) then
       w%errmsg = ""
       w%ifrequnit = 0
       w%iqptunit = 0
    end if

    ! the mode selection lives in the view's scene, so it is dropped both on the
    ! first pass and whenever the anchor moves to a different view or system
    if (goodparent .and. (w%firstpass .or. viewchanged)) &
       call clear_mode_selection()

    ! the scene the selection lived in keeps it (and its animation) unless it
    ! is dropped here: the old system's scene if the old view is the main view
    ! (which now shows the new system's scene), or the old alternate view's
    ! own scene if that view still shows the old system
    if (viewchanged .and. iviewold > 0 .and. iviewold <= nwin) then
       if (win(iviewold)%type == wintype_view .and. win(iviewold)%isinit .and. win(iviewold)%uid == uidold) then
          if (win(iviewold)%ismain) then
             if (ok_system(isysold,sys_init)) call sysc(isysold)%sc%clear_vib_mode()
          elseif (associated(win(iviewold)%sc) .and. win(iviewold)%isys == isysold) then
             call win(iviewold)%sc%clear_vib_mode()
          end if
          win(iviewold)%forcerender = .true.
       end if
    end if

    ! initialize
    szero%x = 0
    szero%y = 0
    doquit = .not.goodparent
    if (.not.doquit) doquit = .not.associated(win(iview)%sc)

    ! vibrations ok?
    goodsys = ok_system(isys,sys_init)
    vib_ok = goodsys
    if (vib_ok) vib_ok = sys(isys)%c%vib%hasvibs
    if (vib_ok) vib_ok = (sys(isys)%c%vib%nqpt > 0) .and. (sys(isys)%c%vib%nfreq > 0)
    if (vib_ok) vib_ok = associated(win(iview)%sc)

    ! drop stale mode selections
    if (vib_ok) then
       if (win(iview)%sc%iqpt_selected > sys(isys)%c%vib%nqpt .or.&
          win(iview)%sc%ifreq_selected > sys(isys)%c%vib%nfreq) &
          call clear_mode_selection()
    end if

    ! header
    if (goodsys) then
       ! system name
       call iw_text("System",highlight=.true.)
       call iw_text("(" // string(isys) // ") " // trim(sysc(isys)%seed%name),sameline=.true.)

       ! source of vibration data
       call iw_separatortext("Vibrations",w%vib_secdata)
    end if
    if (goodsys .and. w%vib_secdata%open) then
       call iw_text("Data",alignframe=.true.)
       if (.not.vib_ok) then
          if (iw_button("Load",danger=.true.,sameline=.true.)) &
             iaux = stack_create_window(wintype_dialog,.true.,purpose=wpurp_dialog_openvibfile,isys=isys,orraise=-1)
          call iw_tooltip("Load vibration data from a file for this system",ttshown)
       end if
       if (iw_button("Clear",sameline=.true.,danger=.true.)) then
          call sys(isys)%c%vib%end()
          call clear_mode_selection()
          vib_ok = .false.
       end if
       call iw_tooltip("Clear vibration data for this system",ttshown)
       if (.not.vib_ok) then
          call iw_text("<none>",sameline=.true.)
       else
          call iw_text(sys(isys)%c%vib%file,sameline=.true.)
       end if
    end if

    ! maybe the error message
    if (len_trim(w%errmsg) > 0) call iw_text(w%errmsg,danger=.true.,wrap=.true.)

    ! the modes
    if (vib_ok .and. w%vib_secdata%open) then

       if (.not.sys(isys)%c%ismolecule) then
          ! q-points table
          call igBeginGroup()
          call iw_text("Q-points",alignframe=.true.)
          call iw_combo_simple("##qptunit","Fractional" // c_null_char // "1/bohr" // c_null_char //&
             "1/Å" // c_null_char,w%iqptunit,sameline=.true.)
          call iw_tooltip("Units for the q-points",ttshown)

          flags = ImGuiTableFlags_None
          flags = ior(flags,ImGuiTableFlags_NoSavedSettings)
          flags = ior(flags,ImGuiTableFlags_RowBg)
          flags = ior(flags,ImGuiTableFlags_Borders)
          flags = ior(flags,ImGuiTableFlags_SizingFixedFit)
          flags = ior(flags,ImGuiTableFlags_ScrollY)
          str1="##tablevibrationqpoints" // c_null_char
          sz0%x = iw_calcwidth(37,0)
          sz0%y = iw_calcheight(5,0,.false.)
          if (igBeginTable(c_loc(str1),2,flags,sz0,0._c_float)) then
             ! header setup
             call iw_table_column("Id",id=ic_q_id,flags=ImGuiTableColumnFlags_WidthFixed)

             call iw_table_column("Coordinates",id=ic_q_qpt,flags=ImGuiTableColumnFlags_WidthFixed)

             ! draw the header
             call iw_table_headers_row(freezetop=.true.,autofit=.true.,writemenu=iwrite,ttshown=ttshown)
             call w%table_write_begin(itable_qpoints,iwrite)

             ! draw the rows
             do i = 1, sys(isys)%c%vib%nqpt
                call igTableNextRow(ImGuiTableRowFlags_None, 0._c_float)

                xx = sys(isys)%c%vib%qpt(:,i)
                if (w%iqptunit == 0) then ! fractional
                   digits = 5
                elseif (w%iqptunit == 1) then ! 1/bohr
                   xx = sys(isys)%c%rx2rc(xx)
                   digits = 6
                else ! 1/ang
                   xx = sys(isys)%c%rx2rc(xx) / bohrtoa
                   digits = 6
                end if

                ! id
                if (igTableSetColumnIndex(ic_q_id)) then
                   ! selectable
                   call igAlignTextToFramePadding()
                   strl = "##selectq" // string(i) // c_null_char
                   flags = ImGuiSelectableFlags_SpanAllColumns
                   flags = ior(flags,ImGuiSelectableFlags_SelectOnNav)
                   selected = (win(iview)%sc%iqpt_selected == i)
                   if (igSelectable_Bool(c_loc(strl),selected,flags,szero)) then
                      win(iview)%sc%iqpt_selected = i
                      win(iview)%sc%forcebuildlists = .true.
                   end if

                   ! text
                   call iw_text(string(i),sameline=.true.)
                end if

                ! coordinates
                if (igTableSetColumnIndex(ic_q_qpt)) then
                   s = string(xx(1),'f',length=10,decimal=digits,justify=ioj_right)//&
                      string(xx(2),'f',length=10,decimal=digits,justify=ioj_right)//&
                      string(xx(3),'f',length=10,decimal=digits,justify=ioj_right)
                   call iw_text(s)
                end if
             end do ! i = 1, sys(isys)%c%vib%nqpt
             call w%table_write_end(itable_qpoints,table_title("q-points",isys))
             call igEndTable()
          end if ! begintable
          call igEndGroup()
          call igSameLine(0._c_float,-1._c_float)
       else
          win(iview)%sc%iqpt_selected = 1
       end if

       ! frequency table
       call igBeginGroup()
       ! header
       call iw_text("Frequencies",alignframe=.true.)
       call iw_combo_simple("##frequnit","1/cm" // c_null_char // "THz" // c_null_char,&
          w%ifrequnit,sameline=.true.)
       call iw_tooltip("Units for the frequencies",ttshown)
       if (w%ifrequnit == 0) then
          unitfactor = 1d0
          digits = 2
       else
          unitfactor = cm1tothz
          digits = 4
       end if

       ! frequencies table
       flags = ImGuiTableFlags_None
       flags = ior(flags,ImGuiTableFlags_NoSavedSettings)
       flags = ior(flags,ImGuiTableFlags_RowBg)
       flags = ior(flags,ImGuiTableFlags_Borders)
       flags = ior(flags,ImGuiTableFlags_SizingFixedFit)
       flags = ior(flags,ImGuiTableFlags_ScrollY)
       flags = ior(flags,ImGuiTableFlags_ScrollX)
       str1="##tablevibrationfreqs" // c_null_char
       sz0%x = 0._c_float
       sz0%y = iw_calcheight(5,0,.false.)

       ! whether the qpt/frequency was set before this frame's clicks in the
       ! table (read below, also when the table is not drawn)
       fset = (win(iview)%sc%iqpt_selected > 0 .and. win(iview)%sc%ifreq_selected > 0)
       if (igBeginTable(c_loc(str1),2,flags,sz0,0._c_float)) then
          ! header setup
          call iw_table_column("Id",id=ic_q_id,flags=ImGuiTableColumnFlags_WidthFixed)

          call iw_table_column("Frequency",id=ic_q_qpt,flags=ImGuiTableColumnFlags_WidthFixed)

          ! draw the header
          call iw_table_headers_row(freezetop=.true.,autofit=.true.,writemenu=iwrite,ttshown=ttshown)
          call w%table_write_begin(itable_freqs,iwrite)

          if (win(iview)%sc%iqpt_selected > 0) then
             ! draw the rows
             do i = 1, sys(isys)%c%vib%nfreq
                call igTableNextRow(ImGuiTableRowFlags_None, 0._c_float)

                ! id
                if (igTableSetColumnIndex(ic_q_id)) then
                   ! selectable
                   call igAlignTextToFramePadding()
                   strl = "##selectf" // string(i) // c_null_char
                   flags = ImGuiSelectableFlags_SpanAllColumns
                   flags = ior(flags,ImGuiSelectableFlags_SelectOnNav)
                   selected = (win(iview)%sc%ifreq_selected == i)
                   if (igSelectable_Bool(c_loc(strl),selected,flags,szero)) then
                      win(iview)%sc%ifreq_selected = i
                      win(iview)%sc%forcebuildlists = .true.
                   end if

                   ! text
                   call iw_text(string(i),sameline=.true.)
                end if

                ! frequency
                if (igTableSetColumnIndex(ic_q_qpt)) then
                   s = string(sys(isys)%c%vib%freq(i,win(iview)%sc%iqpt_selected)*unitfactor,'f',&
                      length=9,decimal=digits,justify=ioj_right)
                   call iw_text(s)
                end if
             end do
          end if
          call w%table_write_end(itable_freqs,table_title("Frequencies at q-point " //&
             string(win(iview)%sc%iqpt_selected),isys))
          call igEndTable()
       end if ! igBeginTable (frequencies)
       call igEndGroup()

       ! suggested periodicity
       if (win(iview)%sc%iqpt_selected > 0 .and..not.sys(isys)%c%ismolecule) then
          call iw_text("Suggested periodicity",alignframe=.true.)
          do i = 1, 3
             if (abs(sys(isys)%c%vib%qpt(i,win(iview)%sc%iqpt_selected)) > rational_approx_eps) then
                call rational_approx(sys(isys)%c%vib%qpt(i,win(iview)%sc%iqpt_selected),q,r(i),rational_approx_eps)
             else
                r(i) = 1
             end if
          end do
          call iw_text("[" // string(r(1)) // " " // string(r(2)) // " " // string(r(3)) // "]",sameline=.true.)
          if (iw_button("Set",sameline=.true.,disabled=any(r > maxncell_suggest))) then
             win(iview)%sc%disp%ncell = int(r)
             win(iview)%sc%forcebuildlists = .true.
             call win(iview)%sc%undo_note("Set cells from q-point")
          end if
          call iw_tooltip("Change the number of unit cells represented to the suggested value",ttshown,&
             why="the suggested value has more than " // string(maxncell_suggest) // " cells along a direction")
       end if

       ! set initial value of animation to automatic
       if (win(iview)%sc%iqpt_selected > 0 .and. win(iview)%sc%ifreq_selected > 0 .and.&
          win(iview)%sc%animation == 0 .and. .not.fset) then
          win(iview)%sc%animation = 2
          win(iview)%sc%anim_speed = anim_speed_default
          win(iview)%sc%anim_amplitude = anim_amplitude_default
          win(iview)%sc%forcebuildlists = .true.
       end if
    end if
    if (vib_ok) call iw_separatortext("Animation",w%vib_secanim)
    if (vib_ok .and. w%vib_secanim%open) then
       ! animation radio buttons (no animation if no values selected). The
       ! atomic displacements are only in the draw lists if they were built
       ! while animating, so turning the animation on rebuilds them
       if (iw_radiobutton("None",int=win(iview)%sc%animation,intval=0_c_int)) then
          win(iview)%forcerender = .true.
       end if
       call iw_tooltip("Stop the animation",ttshown)
       if (iw_radiobutton("Automatic",int=win(iview)%sc%animation,intval=2_c_int,sameline=.true.)) then
          win(iview)%sc%anim_speed = anim_speed_default
          win(iview)%sc%anim_amplitude = anim_amplitude_default
          win(iview)%sc%forcebuildlists = .true.
       end if
       call iw_tooltip("Animate the scene with atomic displacements corresponding to a periodic phase",ttshown)
       if (iw_radiobutton("Manual/nudge structure",int=win(iview)%sc%animation,intval=1_c_int,sameline=.true.)) then
          win(iview)%sc%anim_amplitude = 0d0
          win(iview)%sc%anim_phase = 0d0
          win(iview)%sc%forcebuildlists = .true.
          win(iview)%forcerender = .true.
       end if
       call iw_tooltip("Animate the scene using a manually set atomic displacement value",ttshown)

       if (win(iview)%sc%animation == 1) then
          ! manual
          if (.not.sys(isys)%c%ismolecule) then
             ! crystals
             call iw_text("Amplitude",alignframe=.true.)
             if (iw_dragfloat_real8("##amplitude",x1=win(iview)%sc%anim_amplitude,sameline=.true.,&
                speed=0.01d0,min=0d0,max=anim_amplitude_max,decimal=2,flags=ImGuiSliderFlags_AlwaysClamp))&
                win(iview)%forcerender = .true.
             call iw_tooltip("Amplitude of the atomic displacements",ttshown)

             call iw_text("Phase",alignframe=.true.,gap=.true.)
             if (iw_dragfloat_real8("##phase",x1=win(iview)%sc%anim_phase,speed=0.001d0,&
                min=-1d0,max=1d0,decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)) &
                win(iview)%forcerender = .true.
             call iw_tooltip("Phase for the atomic displacements along the chosen phonon normal mode",ttshown)
          else
             ! molecules
             call iw_text("Displacement",alignframe=.true.)
             if (iw_dragfloat_real8("##amplitude",x1=win(iview)%sc%anim_amplitude,sameline=.true.,&
                speed=0.01d0,min=-anim_amplitude_max,max=anim_amplitude_max,decimal=2,&
                flags=ImGuiSliderFlags_AlwaysClamp))&
                win(iview)%forcerender = .true.
             call iw_tooltip("Extent of the atomic displacements",ttshown)
          end if

          ! create nudged system
          if (iw_button("Create Nudged System")) then
             if (allocated(seed)) deallocate(seed)
             allocate(seed(1))
             call sys(isys)%c%makeseed_nudged(seed(1),sys(isys)%c%vib%qpt(:,win(iview)%sc%iqpt_selected),&
                sys(isys)%c%vib%vec(:,:,win(iview)%sc%ifreq_selected,win(iview)%sc%iqpt_selected),&
                win(iview)%sc%vib_amplitude(),win(iview)%sc%anim_phase)
             seed(1)%name = trim(sysc(isys)%seed%name) // " (nudge)"
             call add_systems_from_seeds(1,seed)
             call launch_initialization_thread()
          end if
          call iw_tooltip("Create a new system with displaced atomic positions as shown in the view",ttshown)

       elseif (win(iview)%sc%animation == 2) then
          ! automatic
          call iw_text("Amplitude",alignframe=.true.)
          ldum = iw_dragfloat_real8("##amplitude",x1=win(iview)%sc%anim_amplitude,sameline=.true.,&
             speed=0.01d0,min=0d0,max=anim_amplitude_max,decimal=2,flags=ImGuiSliderFlags_AlwaysClamp)
          call iw_tooltip("Amplitude of the atomic displacements",ttshown)

          call iw_text("Speed",alignframe=.true.,gap=.true.)
          if (iw_dragfloat_real8("##speed",x1=win(iview)%sc%anim_speed,speed=0.02d0,min=0.0d0,&
             max=anim_speed_max,decimal=2,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)) &
             win(iview)%sc%timerefanimation = glfwGetTime()
          call iw_tooltip("Speed of the atomic displacements",ttshown)
       end if

       ! displacement arrows: shown while this window keeps them armed
       if (win(iview)%sc%iqpt_selected > 0 .and. win(iview)%sc%ifreq_selected > 0) then
          ldum = iw_checkbox("Displacement arrows##showvibarrows",win(iview)%sc%vibarrow_show,labelleft=.true.)
          call iw_tooltip("Show an arrow on every atom, from its equilibrium position along the &
             &displacement caused by the selected mode",ttshown)

          if (win(iview)%sc%vibarrow_show) then
             call iw_text("Length (Å)",alignframe=.true.)
             ldum = iw_dragfloat_real8("##vibarrowlength",x1=win(iview)%sc%vibarrow_length,sameline=.true.,&
                speed=0.01d0,min=0d0,max=5d0,scale=bohrtoa,decimal=2,flags=ImGuiSliderFlags_AlwaysClamp)
             call iw_tooltip("Length of the arrow of the atom with the largest vibration amplitude; &
                &the arrows show the displacements at the animation phase, so they can be shorter",ttshown)

             call iw_text("Thickness (Å)",alignframe=.true.,gap=.true.)
             ldum = iw_dragfloat_real8("##vibarrowradius",x1=win(iview)%sc%vibarrow%rad,&
                speed=0.002d0,min=0d0,max=0.5d0,scale=bohrtoa,decimal=3,sameline=.true.,&
                flags=ImGuiSliderFlags_AlwaysClamp)
             call iw_tooltip("Radius of the arrow shafts",ttshown)

             call iw_text("Head size",alignframe=.true.)
             ldum = iw_dragfloat_real8("##vibarrowheadr",x1=win(iview)%sc%vibarrow%headr,sameline=.true.,&
                speed=0.02d0,min=1d0,max=6d0,decimal=2,flags=ImGuiSliderFlags_AlwaysClamp)
             call iw_tooltip("Width of the arrowheads, in units of the shaft radius",ttshown)

             call iw_text("Color",alignframe=.true.,gap=.true.)
             ldum = iw_coloredit("##vibarrowcolor",rgb=win(iview)%sc%vibarrow%rgb,sameline=.true.)
             call iw_tooltip("Color of the arrows",ttshown)

             ! re-arm the transient shapes object that draws the arrows
             call win(iview)%sc%show_transient_vibarrows(w%uid,1)
          end if
       end if
    end if ! vib_ok

    ! right-align and bottom-align for the rest of the contents
    call iw_setpos_bottomright(5,1)

    ! final buttons: close
    if (iw_button("Close")) doquit = .true.
    call iw_tooltip("Close this window",ttshown)

    ! exit if focused and received the close keybinding
    if (iw_close_event(w%focused())) doquit = .true.

    ! quit = close the window
    if (doquit) &
       call w%end()

  contains
    !> Drop the vibrational mode selection and stop the animation. The selection
    !> lives in the anchor view's scene, not in this window.
    subroutine clear_mode_selection()

      if (.not.associated(win(iview)%sc)) return
      call win(iview)%sc%clear_vib_mode()
      win(iview)%forcerender = .true.

    end subroutine clear_mode_selection

  end subroutine draw_vibrations

end submodule vibrations
