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

! Routines for the edit representation window.
submodule (windows) editrep
  use interfaces_cimgui
  implicit none

contains

  !> Update tasks for the edit representation window, before the
  !> window is created.
  module subroutine update_editrep(w)
    use systems, only: sys_init, ok_system, sysc
    use representations, only: reptype_gpaths
    use windows, only: win
    class(window), intent(inout), target :: w

    integer :: isys, iview, i
    logical :: doquit

    ! This window edits one object living in its anchor view's scene, so unlike
    ! the other view tools it does not follow the view to another system: the
    ! object belongs to the scene it was created in. Check the anchor, the
    ! system and the object are all still there, and close otherwise.
    isys = w%isys
    iview = editrep_resolve(w)
    doquit = (iview == 0)
    if (.not.doquit) doquit = .not.ok_system(isys,sys_init)
    if (.not.doquit) doquit = (win(iview)%isys /= isys)
    if (.not.doquit) doquit = (w%rep%type <= 0)

    ! if they aren't, quit the window; a gradient path highlighted from
    ! the table of this editor goes back to normal (the object may be
    ! gone, so the system's scene is swept instead of w%rep)
    if (doquit) then
       if (ok_system(isys,sys_init)) then
          do i = 1, sysc(isys)%sc%nrep
             if (.not.sysc(isys)%sc%rep(i)%isinit) cycle
             if (sysc(isys)%sc%rep(i)%type /= reptype_gpaths) cycle
             if (all(sysc(isys)%sc%rep(i)%gpaths%ihover == 0) .and. all(sysc(isys)%sc%rep(i)%gpaths%thover == 0)) cycle
             sysc(isys)%sc%rep(i)%gpaths%ihover = 0
             sysc(isys)%sc%rep(i)%gpaths%thover = 0
             sysc(isys)%sc%forcebuildlists = .true.
          end do
       end if
       call w%end()
    end if

  end subroutine update_editrep

  !> Draw the edit represenatation window.
  module subroutine draw_editrep(w)
    use representations, only: representation, reptype_atoms, reptype_bonds, reptype_labels,&
       reptype_polyhedra, reptype_unitcell, reptype_axes, reptype_symelem, reptype_text,&
       reptype_measure, reptype_isosurface, reptype_shapes, reptype_cps, reptype_gpaths, iso_map_color,&
       reptype_planar, reptype_legend, reptype_scalebar, reptype_colorbar, reptype_slice, field_has_cps,&
       reptype_wscell, reptype_latvec, reptype_bz, reptype_reclat, reptype_reccell, reptype_recaxes,&
       reptype_skpoints, reptype_kpath, reptype_guest, reptype_surface
    use windows, only: win
    use keybindings, only: is_bind_event, BIND_OK_FOCUSED_DIALOG
    use systems, only: sysc, sys_init, ok_system
    use utils, only: iw_text, iw_tooltip, iw_button, iw_calcheight, iw_checkbox,&
       iw_inputtext, iw_close_event, iw_setpos_bottomright
    use tools_io, only: string
    class(window), intent(inout), target :: w

    integer :: isys, iview, idum
    logical :: doquit, ok, ch
    character(len=:), allocatable :: exportlbl
    logical :: changed, renamed

    logical, save :: ttshown = .false. ! tooltip flag

    ! check the anchor, the system and the object are all still there (see
    ! update_editrep); the last test catches the anchor view moving to another
    ! system, which leaves this object behind in the old scene
    isys = w%isys
    iview = editrep_resolve(w)
    doquit = (iview == 0)
    if (.not.doquit) doquit = .not.ok_system(isys,sys_init)
    if (.not.doquit) doquit = .not.win(iview)%isopen
    if (.not.doquit) doquit = (win(iview)%isys /= isys)
    if (.not.doquit) doquit = (w%rep%type <= 0)

    if (.not.doquit) then
       ! whether the rep has changed
       changed = .false.
       renamed = .false.

       ! system
       call iw_text("System",highlight=.true.)
       call iw_text("(" // string(isys) // ") " // trim(sysc(isys)%seed%name),sameline=.true.)

       ! name block (the representation type is fixed at creation and cannot be
       ! changed here)
       call iw_text("Name",alignframe=.true.)
       renamed = iw_inputtext("##nametextinput",bufsize=1023,texta=w%rep%name,width=30,sameline=.true.)
       call iw_tooltip("Name of this object",ttshown)

       ! shown checkbox
       ch = iw_checkbox("Show##shownobject",w%rep%shown,labelleft=.true.,gap=.true.)
       changed = changed .or. ch
       call iw_tooltip("Toggle show/hide this object",ttshown)

       ! periodicity override (gradient paths: after their field, in
       ! draw_editrep_gpaths; isosurfaces: in their Region section, in
       ! draw_editrep_isosurface; a guest system: the cells of the
       ! guest, in draw_editrep_guest)
       if (w%rep%type /= reptype_gpaths .and. w%rep%type /= reptype_isosurface .and.&
          w%rep%type /= reptype_guest) then
          ch = periodicity_widget(w,ttshown)
          changed = changed .or. ch
       end if

       ! update the representation to respond to changes in the number of
       ! atoms and molecules, then draw the type-dependent items
       call w%rep%update()
       if (w%rep%type == reptype_atoms) then
          ch = w%draw_editrep_atoms(ttshown)
          changed = changed .or. ch
       elseif (w%rep%type == reptype_bonds) then
          ch = w%draw_editrep_bonds(ttshown)
          changed = changed .or. ch
       elseif (w%rep%type == reptype_labels) then
          ch = w%draw_editrep_labels(ttshown)
          changed = changed .or. ch
       elseif (w%rep%type == reptype_polyhedra) then
          ch = w%draw_editrep_polyhedra(ttshown)
          changed = changed .or. ch
       elseif (w%rep%type == reptype_unitcell .or. w%rep%type == reptype_reccell) then
          ch = w%draw_editrep_unitcell(ttshown)
          changed = changed .or. ch
       elseif (w%rep%type == reptype_wscell .or. w%rep%type == reptype_bz) then
          ch = w%draw_editrep_wscell(ttshown)
          changed = changed .or. ch
       elseif (w%rep%type == reptype_latvec .or. w%rep%type == reptype_reclat) then
          ch = w%draw_editrep_latvec(ttshown)
          changed = changed .or. ch
       elseif (w%rep%type == reptype_skpoints) then
          ch = w%draw_editrep_skpoints(ttshown)
          changed = changed .or. ch
       elseif (w%rep%type == reptype_kpath) then
          ch = w%draw_editrep_kpath(ttshown)
          changed = changed .or. ch
       elseif (w%rep%type == reptype_axes .or. w%rep%type == reptype_recaxes) then
          ch = w%draw_editrep_axes(ttshown)
          changed = changed .or. ch
       elseif (w%rep%type == reptype_symelem) then
          ch = w%draw_editrep_symelem(ttshown)
          changed = changed .or. ch
       elseif (w%rep%type == reptype_text) then
          ch = w%draw_editrep_text(ttshown)
          changed = changed .or. ch
       elseif (w%rep%type == reptype_measure) then
          ch = w%draw_editrep_measure(ttshown)
          changed = changed .or. ch
       elseif (w%rep%type == reptype_isosurface) then
          ch = w%draw_editrep_isosurface(ttshown)
          changed = changed .or. ch
       elseif (w%rep%type == reptype_shapes) then
          ch = w%draw_editrep_shapes(ttshown)
          changed = changed .or. ch
       elseif (w%rep%type == reptype_planar) then
          ch = w%draw_editrep_planar(ttshown)
          changed = changed .or. ch
       elseif (w%rep%type == reptype_cps) then
          ch = w%draw_editrep_cps(ttshown)
          changed = changed .or. ch
       elseif (w%rep%type == reptype_gpaths) then
          ch = w%draw_editrep_gpaths(ttshown)
          changed = changed .or. ch
       elseif (w%rep%type == reptype_legend) then
          ch = w%draw_editrep_legend(ttshown)
          changed = changed .or. ch
       elseif (w%rep%type == reptype_scalebar) then
          ch = w%draw_editrep_scalebar(ttshown)
          changed = changed .or. ch
       elseif (w%rep%type == reptype_guest) then
          ch = w%draw_editrep_guest(ttshown)
          changed = changed .or. ch
       elseif (w%rep%type == reptype_surface) then
          ch = w%draw_editrep_surface(ttshown)
          changed = changed .or. ch
       elseif (w%rep%type == reptype_colorbar) then
          ch = w%draw_editrep_colorbar(ttshown)
          changed = changed .or. ch
       elseif (w%rep%type == reptype_slice) then
          ch = w%draw_editrep_slice(ttshown)
          changed = changed .or. ch
       end if


       ! rebuild draw lists if necessary
       if (changed) win(iview)%sc%forcebuildlists = .true.
       if (changed) then
          call win(iview)%sc%undo_note("Edit " // trim(w%rep%name))
       elseif (renamed) then
          call win(iview)%sc%undo_note("Rename object")
       end if

       ! right-align and bottom-align for the rest of the contents
       ! (gradient paths and plane maps: with their export button)
       exportlbl = ""
       if (w%rep%type == reptype_gpaths) exportlbl = "Export to Text File"
       if (w%rep%type == reptype_slice) exportlbl = "Export to Image"
       call iw_setpos_bottomright(len("Reset") + len(exportlbl) + len("Close"),merge(3,2,len(exportlbl) > 0))

       ! reset button
       if (iw_button("Reset",danger=.true.)) then
          call w%rep%set_defaults(0)
          win(iview)%sc%forcebuildlists = .true.
          call win(iview)%sc%undo_note("Reset " // trim(w%rep%name))
       end if
       if (w%rep%type == reptype_gpaths) then
          call iw_tooltip("Reset all the settings of this object to their defaults, and remove all&
             & the traced gradient paths",ttshown)
       elseif (w%rep%type == reptype_kpath) then
          call iw_tooltip("Reset all the settings of this object to their defaults, and replace&
             & the path with the one suggested for this crystal",ttshown)
       else
          call iw_tooltip("Reset all the settings of this object to their defaults",ttshown)
       end if

       ! export the gradient paths, bond and traced, to a text file
       ! (written by draw_editrep_gpaths when the dialog sets oktext)
       if (w%rep%type == reptype_gpaths) then
          ok = (w%rep%gpaths%ntrace > 0) .or. field_has_cps(isys,w%rep%gpaths%fref%id,withpaths=.true.)
          if (iw_button(exportlbl,sameline=.true.,disabled=.not.ok)) then
             if (.not.allocated(w%oktext)) w%oktext = "paths.txt"
             idum = stack_create_window(wintype_dialog,.true.,wpurp_dialog_savetextfile,&
                idparent=w%id,orraise=-1,dialog_title="Export Gradient Paths",&
                dialog_filter="Text (*.txt) {.txt}")
          end if
          call iw_tooltip("Write the points of the gradient paths to a text file",ttshown)
       end if

       ! export the plot of a plane map to a PNG image (written by
       ! draw_editrep_slice when the dialog sets okfile), if the
       ! object has values and the Map section shows them
       if (w%rep%type == reptype_slice) then
          ok = allocated(w%rep%slice%c) .and. w%editrep_slicesec(slicesec_map)%open
          if (ok) ok = allocated(w%rep%slice%c%ff)
          if (iw_button(exportlbl,sameline=.true.,disabled=.not.ok)) &
             idum = stack_create_window(wintype_dialog,.true.,wpurp_dialog_savemapfile,&
             idparent=w%id,orraise=-1)
          call iw_tooltip("Save the plot of the map, as shown in this window, to a PNG image file",ttshown)
       end if

       ! close button
       ok = (w%focused() .and. is_bind_event(BIND_OK_FOCUSED_DIALOG))
       ok = ok .or. iw_button("Close",sameline=.true.)
       if (ok) doquit = .true.
    end if

    ! exit if focused and received the close keybinding
    if (iw_close_event(w%focused())) doquit = .true.

    ! quit = close the window; a mapped-isosurface line still held commits
    ! its pending rebuild here, because the release edge never fires once
    ! the window is gone
    if (doquit) then
       ! a pick this editor commanded to the view is released
       if (iview > 0) call win(iview)%viewmode_release_forced(w%id)
       if (w%editrep_isoline >= 1 .and. iview > 0 .and. associated(w%rep)) then
          if (w%rep%isinit .and. w%rep%type == reptype_isosurface .and.&
             win(iview)%isopen .and. associated(win(iview)%sc)) then
             if (w%editrep_isoline <= w%rep%iso%niso) then
                if (w%rep%iso%slot(w%editrep_isoline)%imap_mode /= iso_map_color) &
                   win(iview)%sc%forcebuildlists = .true.
             end if
          end if
       end if

       ! a gradient path or group highlighted from the table goes back
       ! to normal
       if (iview > 0 .and. associated(w%rep)) then
          if (w%rep%isinit .and. w%rep%type == reptype_gpaths) then
             if (any(w%rep%gpaths%ihover /= 0) .or. any(w%rep%gpaths%thover /= 0)) then
                w%rep%gpaths%ihover = 0
                w%rep%gpaths%thover = 0
                if (win(iview)%isopen .and. associated(win(iview)%sc)) win(iview)%sc%forcebuildlists = .true.
             end if
          end if
       end if
       call w%end()
    end if

  end subroutine draw_editrep

  !> Draw the editrep (Object) window, atoms class. Returns true if
  !> the scene needs rendering again. ttshown = the tooltip flag.
  !> Draw the editrep window, atoms class. Returns true if the
  !> representation has changed.
  module function draw_editrep_atoms(w,ttshown) result(changed)
    use systems, only: sys, sysc, atlisttype_species, atprop_names
    use gui_main, only: ColorHighlightScene
    use tools_io, only: string
    use representations, only: atomcolor_atprop, atoms_hascolors
    use utils, only: iw_text, iw_tooltip, iw_combo_simple, iw_button,&
       iw_checkbox, iw_coloredit, iw_dragfloat_real8, iw_separatortext
    use param, only: atmcov, atmvdw, bohrtoa
    class(window), intent(inout), target :: w
    logical, intent(inout) :: ttshown
    logical :: changed

    integer :: ispc, isys, iz
    logical :: ch, typechanged, hasprop, chmap, addcb
    character(len=10), allocatable :: names(:)
    integer :: i, ihighlight, highlight_type

    ! initialize
    ihighlight = 0
    highlight_type = atlisttype_species
    changed = .false.
    addcb = .false.
    isys = w%isys

    ! the style of all atoms
    ! (More: the range of the colormap of an atomic property)
    hasprop = .false.
    if (w%rep%atoms%color_type == atomcolor_atprop) then
       call atprop_names(isys,names)
       hasprop = (size(names) > 0)
    end if
    call iw_separatortext("Style",w%editrep_sec(1),hasmore=hasprop)
    if (w%editrep_sec(1)%open) then
       call iw_text("Radii",alignframe=.true.)
       call iw_combo_simple("##atomradiicombo","Covalent"//c_null_char//"Van der Waals"//c_null_char//&
          "Constant"//c_null_char,w%rep%atoms%radii_type,changed=ch,sameline=.true.)
       call iw_tooltip("Set atomic radii to the tabulated values of this type",ttshown)

       if (w%rep%atoms%radii_type == 2) then
          ! constant size
          call iw_text("Value (Å)",alignframe=.true.,gap=.true.)
          ch = ch .or. iw_dragfloat_real8("##atomradii",x1=w%rep%atoms%radii_value,speed=0.01d0,&
             min=0d0,max=5d0,scale=bohrtoa,decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
          call iw_tooltip("Atomic radii (Å)",ttshown)

          if (ch) then
             w%rep%atoms%style%rad(1:w%rep%atoms%style%ntype) = w%rep%atoms%radii_value
             changed = .true.
          end if
       else
          ! variable size
          call iw_text("Scale",alignframe=.true.,gap=.true.)
          ch = ch .or. iw_dragfloat_real8("##atomradiiscale",x1=w%rep%atoms%radii_scale,speed=0.01d0,&
             min=0d0,max=5d0,decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
          call iw_tooltip("Scale factor for the tabulated atomic radii",ttshown)

          if (ch) then
             do i = 1, w%rep%atoms%style%ntype
                ispc = sysc(isys)%attype_species(w%rep%atoms%style%type,i)
                iz = sys(isys)%c%spc(ispc)%z
                if (w%rep%atoms%radii_type == 0) then
                   w%rep%atoms%style%rad(i) = atmcov(iz)
                else
                   w%rep%atoms%style%rad(i) = atmvdw(iz)
                end if
                w%rep%atoms%style%rad(i) = w%rep%atoms%style%rad(i) * w%rep%atoms%radii_scale
             end do
             changed = .true.
          end if
       end if

       ! style buttons: set color
       call iw_text("Colors",alignframe=.true.)
       call iw_combo_simple("##atomcolorselect","Current defaults" // c_null_char //&
          "jmol (light)" // c_null_char // "jmol2 (dark)" // c_null_char // "Atomic property" // c_null_char,&
          w%rep%atoms%color_type,changed=ch,sameline=.true.)
       call iw_tooltip("Set the color of all atoms to the tabulated values, or to the values of a charge or&
          & another property of the atoms calculated in Tools > Integration > Atomic Properties, through&
          & a colormap",ttshown)
       if (ch .and. w%rep%atoms%color_type == atomcolor_atprop) then
          call w%rep%atoms_atprop_colors()
          changed = .true.
       elseif (ch) then
          call w%rep%atoms%style%reset_colors(w%rep)
          changed = .true.
       end if

       ! an atomic property: which one, the colormap and its range
       if (w%rep%atoms%color_type == atomcolor_atprop) then
          call iw_text("Property",alignframe=.true.)
          chmap = iw_atprop_combo("##atomcolorprop",isys,w%rep%atoms%apname,sameline=.true.)
          if (.not.hasprop) then
             call iw_text("not calculated yet (Atomic Properties tool)",disabled=.true.,sameline=.true.)
             call iw_tooltip("The system has no atomic properties for the geometry it has now: calculate them&
                & in Tools > Integration > Atomic Properties. The atoms have the colors of the elements",ttshown)
          else
             call iw_tooltip("The property the atoms are colored by: the charge of the atom, or one of the&
                & properties integrated in the last calculation of the atomic properties of the system. The&
                & colors of the table, one row per atom, are written again whenever it changes; an atom&
                & without the property is grey",ttshown)
             ch = colormap_widget(w%rep%atoms%icmap,w%rep%atoms%icmap_auto,"atomcolor",&
                "Colors the values of the property are drawn with",.true.,ttshown)
             chmap = chmap .or. ch

             ! the range the colormap spans, and whether it follows the values
             if (w%editrep_sec(1)%more) then
                ch = maprange_widgets(w%rep%atoms%maprange,w%rep%atoms%maprange_auto,.true.,"atomcolor",&
                   "Span the colormap over the values of the property on the atoms (a range symmetric&
                   & about zero if they change sign)",ttshown)
                chmap = chmap .or. ch
             end if
             if (chmap) then
                call w%rep%atoms_atprop_colors()
                changed = .true.
             end if

             ! a color bar object in the view for these colors (made at
             ! the end: adding an object to the scene can move the objects)
             addcb = addcolorbar_button("atom","the atoms",.not.atoms_hascolors(w%rep),ttshown)
          end if
       end if

       ! border size and color
       call iw_text("Border size (Å)",alignframe=.true.)
       changed = changed .or. iw_dragfloat_real8("##atomborder",x1=w%rep%atoms%border_size,&
          speed=0.002d0,min=0d0,max=1d0,scale=bohrtoa,decimal=3,sameline=.true.,&
          flags=ImGuiSliderFlags_AlwaysClamp)
       call iw_tooltip("Change the thickness of the atom borders",ttshown)
       call iw_text("Border color",alignframe=.true.,gap=.true.)
       changed = changed .or. iw_coloredit("##atombordercolor",rgb=w%rep%atoms%border_rgb,sameline=.true.)
       call iw_tooltip("Color of the border for the atoms",ttshown)

       ! the atoms at the centers of coordination polyhedra
       changed = changed .or. iw_checkbox("Shrink atoms to fit inside polyhedra",w%rep%atoms%fitpoly,&
          labelleft=.true.)
       call iw_tooltip("Draw the atoms at the centers of the coordination polyhedra small &
          &enough to fit inside them (but never smaller than about a third of their size)",ttshown)

       ! occupancy sectors
       if (sys(isys)%c%haveocc) then
          changed = changed .or. iw_checkbox("Occupancy sectors",w%rep%atoms%occ_sectors,labelleft=.true.)
          call iw_tooltip("Draw partially occupied sites as spheres with a filled "//&
             "sector proportional to the occupancy",ttshown)
          if (w%rep%atoms%occ_sectors) then
             call iw_text("Vacancy color",alignframe=.true.,gap=.true.)
             changed = changed .or. iw_coloredit("##atomvacancycolor",rgb=w%rep%atoms%occ_empty_rgb,&
                sameline=.true.)
             call iw_tooltip("Color of the sector corresponding to a vacancy drawn on partially occupied atoms",&
                ttshown)
          end if
       end if

       ! reset the style
       if (iw_button("Reset##resetglobalatoms",danger=.true.)) then
          call w%rep%set_defaults(1)
          changed = .true.
       end if
       call iw_tooltip("Reset the style of the atoms to the default settings",ttshown)
    end if

    ! the atom and molecule style tables (a change of grouping
    ! remakes the style arrays, and the table is drawn next frame)
    ch = atom_table_widget(isys,w%rep%atoms%style%type,typechanged,ihighlight,highlight_type,&
       rgb=w%rep%atoms%style%rgb,rad=w%rep%atoms%style%rad)
    if (typechanged) call w%rep%atoms%style%reset(w%rep)
    ! (the colors of an atomic property are per atom)
    if (typechanged .and. w%rep%atoms%color_type == atomcolor_atprop) call w%rep%atoms_atprop_colors()
    changed = changed .or. ch
    if (w%rep%mols%style%isinit) then
       ch = mol_table_widget(isys,ihighlight,highlight_type,&
          tint=w%rep%mols%style%tint_rgb,scale=w%rep%mols%style%scale_rad)
       changed = changed .or. ch
    end if

    ! process transient highlighs
    if (ihighlight > 0) then
       call sysc(isys)%highlight_atoms(.true.,(/ihighlight/),highlight_type,&
          reshape(ColorHighlightScene,(/4,1/)))
    end if

    ! the color bar of the colors of an atomic property
    if (addcb) call editrep_add_colorbar(w,w%anchor_view())

  end function draw_editrep_atoms

  !> Draw the editrep window, bonds class. Returns true if the
  !> representation has changed.
  module function draw_editrep_bonds(w,ttshown) result(changed)
    use systems, only: sys
    use tools_io, only: string
    use utils, only: iw_table_headers_row, iw_text, iw_tooltip, iw_combo_simple, iw_button, iw_calcwidth,&
       iw_radiobutton, iw_calcheight, iw_checkbox, iw_coloredit, iw_separatortext,&
       iw_dragfloat_real8, iw_table_column
    use param, only: atmcov0, newline, bohrtoa
    use global, only: bondfactor_def, bonddelta_def
    class(window), intent(inout), target :: w
    logical, intent(inout) :: ttshown
    logical :: changed

    integer :: isys, iz
    character(kind=c_char,len=:), allocatable, target :: str1, suffix
    logical :: ch, ldum
    integer(c_int) :: flags, nspcpair
    integer :: i, j, k, nrow
    type(c_ptr), target :: clipper
    type(ImGuiListClipper), pointer :: clipper_f
    integer, allocatable :: indi(:), indj(:)
    type(ImVec2) :: sz

    integer(c_int), parameter :: ic_sp1 = 0
    integer(c_int), parameter :: ic_sp2 = 1
    integer(c_int), parameter :: ic_shown = 2

    ! initialize
    changed = .false.
    isys = w%isys

    ! the style of all bonds
    call iw_separatortext("Style",w%editrep_sec(1))
    ch = .false.
    if (w%editrep_sec(1)%open) then
       call iw_text("Style",alignframe=.true.)
       call iw_combo_simple("##tablebondstyleglobalselect",&
          "Single color"//c_null_char//"Two colors"//c_null_char,w%rep%bonds%color_style,sameline=.true.,changed=ch,&
          tooltips="Draw each bond in a single color, the bond color"//c_null_char//&
          "Draw each bond in the colors of its two atoms, each on its side"//c_null_char,ttshown=ttshown)

       call iw_text("Radius (Å)",alignframe=.true.,gap=.true.)
       ch = ch .or. iw_dragfloat_real8("##radiusbondtableglobal",x1=w%rep%bonds%rad,speed=0.005d0,&
          min=0d0,max=2d0,scale=bohrtoa,decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
       call iw_tooltip("Radius of the bonds",ttshown)

       ! border size and color
       call iw_text("Border size (Å)",alignframe=.true.)
       ch = ch .or. iw_dragfloat_real8("##bondborder",x1=w%rep%bonds%border_size,speed=0.002d0,&
          min=0d0,max=1d0,scale=bohrtoa,decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
       call iw_tooltip("Change the thickness of the bond borders",ttshown)
       call iw_text("Border color",alignframe=.true.,gap=.true.)
       ch = ch .or. iw_coloredit("##bondbordercolor",rgb=w%rep%bonds%border_rgb,sameline=.true.)
       call iw_tooltip("Color of the border for the bonds",ttshown)

       ! color
       call iw_text("Color",alignframe=.true.)
       ch = ch .or. iw_coloredit("##colorbondtableglobal",rgb=w%rep%bonds%rgb,sameline=.true.)
       call iw_tooltip("Color of the bonds",ttshown)

       ! order
       call iw_text("Order",alignframe=.true.,gap=.true.)
       call iw_combo_simple("##tablebondorderselectglobal",&
          "Dashed"//c_null_char//"Single"//c_null_char//"Double"//c_null_char//"Triple"//c_null_char//&
          "Calculated"//c_null_char,&
          w%rep%bonds%order,sameline=.true.,changed=ldum)
       ch = ch .or. ldum
       call iw_tooltip("Bond order: a fixed order for all bonds (dashed, single, double, triple) or the&
          & order determined by critic2 for each bond (calculated)",ttshown)

       ! both atoms
       ch = ch .or. iw_checkbox("Both atoms##bothatomstableglobal",w%rep%bonds%bothends,labelleft=.true.,&
          gap=.true.)
       call iw_tooltip("Represent a bond if both end-atoms are in the scene (checked) or if only &
          &one end-atom is in the scene (unchecked)",ttshown)

       ! Jeffrey-Steiner hydrogen-bond strength classification
       ch = ch .or. iw_checkbox("Hydrogen bonds##hbondclassify",w%rep%bonds%hbond_classify,labelleft=.true.)
       call iw_tooltip("Represent only hydrogen bonds and color them by their Jeffrey-Steiner strength.",ttshown)

       if (w%rep%bonds%hbond_classify) then
          call iw_text("Strong",alignframe=.true.)
          ch = ch .or. iw_coloredit("##hbstrongcolor",rgb=w%rep%bonds%hbond_rgb(:,1),sameline=.true.)
          call iw_text("Moderate",alignframe=.true.,gap=.true.)
          ch = ch .or. iw_coloredit("##hbmodcolor",rgb=w%rep%bonds%hbond_rgb(:,2),sameline=.true.)
          call iw_text("Weak",alignframe=.true.,gap=.true.)
          ch = ch .or. iw_coloredit("##hbweakcolor",rgb=w%rep%bonds%hbond_rgb(:,3),sameline=.true.)

          call iw_text("H...A distance (Å)",alignframe=.true.)
          ch = ch .or. iw_dragfloat_real8("strong|moderate##hbdist1",x1=w%rep%bonds%hbond_dist(1),speed=0.01d0,&
             min=0d0,max=5d0,scale=bohrtoa,decimal=2,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
          call iw_tooltip("H...A distance class boundaries",ttshown)
          ch = ch .or. iw_dragfloat_real8("moderate|weak##hbdist2",x1=w%rep%bonds%hbond_dist(2),speed=0.01d0,&
             min=0d0,max=5d0,scale=bohrtoa,decimal=2,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
          call iw_tooltip("H...A distance class boundaries",ttshown)

          call iw_text("D-H...A angle (°)",alignframe=.true.)
          ch = ch .or. iw_dragfloat_real8("weak|moderate##hbang1",x1=w%rep%bonds%hbond_ang(1),speed=0.5d0,&
             min=0d0,max=180d0,decimal=1,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
          call iw_tooltip("D-H...A angle class boundaries",ttshown)
          ch = ch .or. iw_dragfloat_real8("moderate|strong##hbang2",x1=w%rep%bonds%hbond_ang(2),speed=0.5d0,&
             min=0d0,max=180d0,decimal=1,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
          call iw_tooltip("D-H...A angle class boundaries",ttshown)
       end if

       ! reset the style and the bonds
       if (iw_button("Reset##resetglobal",danger=.true.)) then
          call w%rep%set_defaults(2)
          changed = .true.
       end if
       call iw_tooltip("Reset to the covalent bonding for this system and the default settings",ttshown)
    end if

    ! the atom pairs whose bonds are shown
    call iw_separatortext("Atom pairs",w%editrep_sec(2))
    if (w%editrep_sec(2)%open) then
       nspcpair = min(5,sys(isys)%c%nspc*(sys(isys)%c%nspc+1)/2+1)
       flags = ImGuiTableFlags_None
       flags = ior(flags,ImGuiTableFlags_NoSavedSettings)
       flags = ior(flags,ImGuiTableFlags_Borders)
       flags = ior(flags,ImGuiTableFlags_SizingFixedFit)
       flags = ior(flags,ImGuiTableFlags_RowBg)
       flags = ior(flags,ImGuiTableFlags_ScrollY)
       str1="##tablespeciesbonding" // c_null_char
       sz%x = iw_calcwidth(17,3)
       sz%y = iw_calcheight(nspcpair,0,.false.)
       if (igBeginTable(c_loc(str1),3,flags,sz,0._c_float)) then
          ! header setup
          call iw_table_column("Atom 1",id=ic_sp1,flags=ImGuiTableColumnFlags_WidthFixed)

          call iw_table_column("Atom 2",id=ic_sp2,flags=ImGuiTableColumnFlags_WidthFixed)

          call iw_table_column("Show",id=ic_shown,flags=ImGuiTableColumnFlags_WidthFixed)

          ! draw the header
          call iw_table_headers_row(freezetop=.true.,autofit=.true.)

          ! start the clipper
          nrow = sys(isys)%c%nspc * (sys(isys)%c%nspc + 1) / 2
          clipper = ImGuiListClipper_ImGuiListClipper()
          call ImGuiListClipper_Begin(clipper,nrow,-1._c_float)
          allocate(indi(nrow),indj(nrow))
          k = 0
          do i = 1, sys(isys)%c%nspc
             do j = i, sys(isys)%c%nspc
                k = k + 1
                indi(k) = i
                indj(k) = j
             end do
          end do

          ! draw the rows
          do while(ImGuiListClipper_Step(clipper))
             call c_f_pointer(clipper,clipper_f)
             do k = clipper_f%DisplayStart+1, clipper_f%DisplayEnd
                i = indi(k)
                j = indj(k)

                call igTableNextRow(ImGuiTableRowFlags_None, 0._c_float)
                suffix = "_" // string(i) // "_" // string(j)

                ! species
                if (igTableSetColumnIndex(ic_sp1)) then
                   call iw_text(trim(sys(isys)%c%spc(i)%name),alignframe=.true.)
                end if
                if (igTableSetColumnIndex(ic_sp2)) &
                   call iw_text(trim(sys(isys)%c%spc(j)%name))

                ! shown
                if (igTableSetColumnIndex(ic_shown)) then
                   if (iw_checkbox("##bondtableshown" // suffix,w%rep%bonds%style%shown(i,j))) then
                      ch = .true.
                      w%rep%bonds%style%shown(j,i) = w%rep%bonds%style%shown(i,j)
                   end if
                   call iw_tooltip("Toggle display of bonds connecting these atom types",ttshown)
                end if
             end do ! clipper range
          end do ! clipper step

          ! end the clipper and the table
          deallocate(indi,indj)
          call ImGuiListClipper_End(clipper)
          call ImGuiListClipper_destroy(clipper)
          call igEndTable()
       end if ! begintable

       ! style buttons: show/hide
       if (iw_button("Show All##showallbonds")) then
          w%rep%bonds%style%shown = .true.
          ch = .true.
       end if
       call iw_tooltip("Show all bonds in the system",ttshown)
       if (iw_button("Hide All##hideallbonds",sameline=.true.)) then
          w%rep%bonds%style%shown = .false.
          ch = .true.
       end if
       call iw_tooltip("Hide all bonds in the system",ttshown)
       if (iw_button("Toggle Show/Hide##toggleallatoms",sameline=.true.)) then
          do i = 1, sys(isys)%c%nspc
             do j = i, sys(isys)%c%nspc
                w%rep%bonds%style%shown(j,i) = .not.w%rep%bonds%style%shown(j,i)
                w%rep%bonds%style%shown(i,j) = w%rep%bonds%style%shown(j,i)
             end do
          end do
          ch = .true.
       end if
       call iw_tooltip("Toggle the show/hide status for all bonds",ttshown)
    end if

    !! recalculate bonds block !!
    call iw_separatortext("Bond calculation",w%editrep_sec(3))
    if (w%editrep_sec(3)%open) then
       ! choose between the system's bonds and per-representation custom bonds
       call iw_text("Bonds",alignframe=.true.)
       if (iw_radiobutton("System",bool=w%rep%bonds%style%use_sys_nstar,boolval=.true.,sameline=.true.)) then
          ! switched back to system bonds: re-read the system connectivity and redraw
          call w%rep%bonds%style%copy_neighstars_from_system(w%rep%id)
          changed = .true.
       end if
       call iw_tooltip("Draw the bonds calculated for the system. Use view/edit geometry window to modify.",ttshown)
       ldum = iw_radiobutton("Custom",bool=w%rep%bonds%style%use_sys_nstar,boolval=.false.,sameline=.true.)
       call iw_tooltip("Draw bonds computed for this representation with custom distance criteria",ttshown)

       ! recalculation controls, only shown for custom bonds (same
       ! criteria as the geometry window's Recalculate Bonds section)
       if (.not.w%rep%bonds%style%use_sys_nstar) then
          ! explanation of the bonding criteria
          call iw_text("Atoms A and B are bonded if:")
          call iw_text("  A and B non-metals: d < (r_cov(i)+r_cov(j))*f"//newline//&
             "  A or B metal:       d < d_NN + δ"//newline//&
             "r_cov = covalent radius. d_NN = nearest-neighbor distance.")

          ! per-species covalent radii table
          flags = ImGuiTableFlags_None
          flags = ior(flags,ImGuiTableFlags_Resizable)
          flags = ior(flags,ImGuiTableFlags_NoSavedSettings)
          flags = ior(flags,ImGuiTableFlags_ScrollY)
          flags = ior(flags,ImGuiTableFlags_ScrollX)
          flags = ior(flags,ImGuiTableFlags_Borders)
          flags = ior(flags,ImGuiTableFlags_SizingFixedFit)
          str1 = "##tableatomrcov_editrep" // c_null_char
          sz%x = 0
          sz%y = iw_calcheight(min(5,sys(isys)%c%nspc)+1,0,.false.)
          if (igBeginTable(c_loc(str1),3,flags,sz,0._c_float)) then
             call iw_table_column("Atom",id=0)
             call iw_table_column("Z",id=1)
             call iw_table_column("Radius (Å)",id=2)
             call iw_table_headers_row(freezetop=.true.)

             do i = 1, sys(isys)%c%nspc
                iz = sys(isys)%c%spc(i)%z
                if (iz <= 0) cycle
                call igTableNextRow(ImGuiTableRowFlags_None, 0._c_float)
                if (igTableSetColumnIndex(0)) then
                   call iw_text(trim(sys(isys)%c%spc(i)%name),alignframe=.true.)
                end if
                if (igTableSetColumnIndex(1)) then
                   call iw_text(string(iz),alignframe=.true.)
                end if
                if (igTableSetColumnIndex(2)) then
                   ldum = iw_dragfloat_real8("##tableradius_editrep" // string(i),x1=w%rep%bonds%atmrad(iz),&
                      speed=0.01d0,min=0d0,max=2.65d0,scale=bohrtoa,decimal=3,&
                      flags=ImGuiSliderFlags_AlwaysClamp)
                end if
             end do
             call igEndTable()
          end if

          ! bond factor and bond delta
          call iw_text("Bond factor (f)",alignframe=.true.)
          ldum = iw_dragfloat_real8("##bondfactor_editrep",x1=w%rep%bonds%bfactor,&
             speed=0.001d0,min=1d0,max=4d0,decimal=4,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
          call iw_tooltip("Bond factor parameter (multiplicative) for non-metal bonding (see formula above)",ttshown)
          call iw_text("Bond delta δ (Å)",alignframe=.true.,gap=.true.)
          ldum = iw_dragfloat_real8("##bonddelta_editrep",x1=w%rep%bonds%bdelta,&
             speed=0.001d0,min=0d0,max=2d0,scale=bohrtoa,decimal=4,sameline=.true.,&
             flags=ImGuiSliderFlags_AlwaysClamp)
          call iw_tooltip("Distance tolerance (additive) for metal bonding (see formula above)",ttshown)

          ! apply and reset buttons
          if (iw_button("Apply##applyglobal",danger=.true.)) then
             call w%rep%bonds%style%generate_neighstars(w%rep)
             changed = .true.
          end if
          call iw_tooltip("Recalculate and draw bonds using the criteria above",ttshown)
          if (iw_button("Reset##resetcustombond",sameline=.true.)) then
             w%rep%bonds%atmrad = atmcov0
             w%rep%bonds%bfactor = bondfactor_def
             w%rep%bonds%bdelta = bonddelta_def
          end if
          call iw_tooltip("Reset covalent radii, bond factor, and bond delta to defaults",ttshown)
       end if
    end if
    ! immediately update if non-distances have changed
    if (ch) changed = .true.

  end function draw_editrep_bonds

  !> Draw the editrep window, labels class. Returns true if the
  !> representation has changed.
  module function draw_editrep_labels(w,ttshown) result(changed)
    use systems, only: sys, sysc, atlisttype_species, atlisttype_ncel_ang, atlisttype_nmol,&
       atlisttype_nneq
    use gui_main, only: ColorHighlightScene
    use tools_io, only: string
    use utils, only: iw_table_headers_row, iw_text, iw_tooltip, iw_combo_simple, iw_button, iw_calcwidth,&
       iw_calcheight, iw_checkbox, iw_coloredit, iw_highlight_selectable,&
       iw_dragfloat_real8, iw_inputtext, iw_table_column, iw_field_combo, iw_separatortext, iw_intstepper
    use representations, only: cps_field, cps_abbrev, labeltype_atprop, label_apdec_max
    class(window), intent(inout), target :: w
    logical, intent(inout) :: ttshown
    logical :: changed

    integer :: isys
    character(kind=c_char,len=:), allocatable, target :: str1, suffix
    logical :: ch
    integer(c_int) :: lst, flags
    integer :: i, intable, nrow, is, ncol, ihighlight, highlight_type, ifield, ncp
    type(c_ptr), target :: clipper
    type(ImGuiListClipper), pointer :: clipper_f
    type(ImVec2) :: sz

    logical :: noprop, ch2
    integer(c_int) :: ltype0

    ! the label types of a molecule: from the type to the entry of the
    ! combo and back (no lattice vectors, symmetry or Wyckoff positions)
    integer(c_int), parameter :: lsttrans(0:labeltype_atprop) = (/0,1,2,2,2,3,4,5,0,6/)
    integer(c_int), parameter :: lsttransi(0:6) = (/0,1,2,5,6,7,labeltype_atprop/)

    ! initialize
    ihighlight = 0
    highlight_type = atlisttype_species
    changed = .false.
    isys = w%isys

    ! the style of all labels
    call iw_separatortext("Style",w%editrep_sec(1))
    if (w%editrep_sec(1)%open) then
       call iw_text("Text",alignframe=.true.)
       if (sys(isys)%c%ismolecule) then
          ! (a type that a molecule does not have becomes one it has)
          ltype0 = w%rep%labels%type
          lst = lsttrans(w%rep%labels%type)
          call iw_combo_simple("##labelcontentselect","Atomic symbol"//c_null_char//&
             "Atom name"// c_null_char//"Atom ID"// c_null_char//&
             "Species ID"// c_null_char// "Atomic number"// c_null_char// "Molecule ID"// c_null_char//&
             "Atomic property"//c_null_char,&
             lst,changed=ch,sameline=.true.)
          w%rep%labels%type = lsttransi(lst)
          ch = (w%rep%labels%type /= ltype0)
       else
          call iw_combo_simple("##labelcontentselect","Atomic symbol"//c_null_char//&
             "Atom name"//c_null_char//"Cell atom ID"//c_null_char//&
             "Cell atom ID + lattice vector"//c_null_char//"Symmetry-unique atom ID"//c_null_char//&
             "Species ID"//c_null_char//"Atomic number"//c_null_char//"Molecule ID"//c_null_char//&
             "Wyckoff position"//c_null_char//"Atomic property"//c_null_char,&
             w%rep%labels%type,changed=ch,sameline=.true.)
       end if
       if (ch) call w%rep%labels%style%reset(w%rep)
       call iw_tooltip("Text to display in the atom labels. Atomic property: a charge or another property&
          & of the atoms calculated in Tools > Integration > Atomic Properties",ttshown)
       changed = changed .or. ch

       ! an atomic property: which one, and the decimals of the value
       if (w%rep%labels%type == labeltype_atprop) then
          call iw_text("Property",alignframe=.true.)
          ch = iw_atprop_combo("##labelatprop",isys,w%rep%labels%apname,sameline=.true.,none=noprop)
          if (noprop) then
             call iw_text("not calculated yet (Atomic Properties tool)",disabled=.true.,sameline=.true.)
             call iw_tooltip("The system has no atomic properties for the geometry it has now: calculate them&
                & in Tools > Integration > Atomic Properties",ttshown)
          else
             call iw_tooltip("The property the labels show: the charge of the atom, or one of the properties&
                & integrated in the last calculation of the atomic properties of the system",ttshown)
             call iw_text("Decimals",alignframe=.true.,gap=.true.)
             ch2 = iw_intstepper("##labelatpropdec",w%rep%labels%apdec,minval=0_c_int,maxval=label_apdec_max,&
                ndigit=1,sameline=.true.)
             call iw_tooltip("Number of decimals of the values",ttshown)
             if (ch .or. ch2) then
                call w%rep%labels%style%atprop_text(w%rep)
                changed = .true.
             end if
          end if
       end if

       ! scale, constant size, color
       call iw_text("Scale",alignframe=.true.)
       ch = iw_dragfloat_real8("##labelscale",x1=w%rep%labels%scale,speed=0.01d0,&
          min=0d0,max=10d0,decimal=2,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
       changed = changed .or. ch
       call iw_tooltip("Scale factor for the atom labels",ttshown)

       ch = iw_checkbox("Constant size##labelconstsize",&
          w%rep%labels%const_size,labelleft=.true.,gap=.true.)
       changed = changed .or. ch
       call iw_tooltip("Labels have constant size (on) or labels scale with the&
          & size of the associated atom (off)",ttshown)

       call iw_text("Color",alignframe=.true.,gap=.true.)
       ch = iw_coloredit("##labelcolor",rgb=w%rep%labels%rgb,sameline=.true.)
       changed = changed .or. ch
       call iw_tooltip("Color of the atom labels",ttshown)

       ! offset
       call iw_text("Offset (Å)",alignframe=.true.)
       ch = iw_dragfloat_real8("##labeloffset",x3=w%rep%labels%offset,&
          speed=0.001d0,min=99.999d0,max=99.999d0,decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
       changed = changed .or. ch
       call iw_tooltip("Offset the position of the labels relative to the atom center",ttshown)

       ! field whose critical points are labeled, if any field has them
       ! and the label type has CP rows (the rows follow in update_styles)
       if (any(w%rep%labels%type == (/0,1,2,3,4,8/)) .and. cps_field(isys) >= 0) then
          call iw_text("Critical points of",alignframe=.true.)
          ifield = w%rep%labels%fref%id
          if (iw_field_combo("##labelcpfieldcombo",isys,ifield,width=iw_calcwidth(30,1),&
             nonestr="<field not available>",sameline=.true.)) then
             call w%rep%labels%fref%set(sys(isys),ifield)
             changed = .true.
          end if
          call iw_tooltip("Field whose critical points can be labeled (rows below the atoms in the table)",ttshown)

          call iw_text("CP scale",alignframe=.true.,gap=.true.)
          ch = iw_dragfloat_real8("##labelscalecp",x1=w%rep%labels%scale_cp,&
             speed=0.01d0,min=0d0,max=10d0,decimal=2,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
          changed = changed .or. ch
          call iw_tooltip("Scale factor for the critical point labels",ttshown)
       end if

       ! reset the labels
       if (iw_button("Reset##resetglobal",danger=.true.)) then
          w%rep%labels%type = 0
          call w%rep%set_defaults(3)
          call w%rep%labels%style%reset(w%rep)
          changed = .true.
       end if
       call iw_tooltip("Reset the labels to the default settings",ttshown)
    end if

    ! number of entries in the table
    select case(w%rep%labels%type)
    case (0,5,6)
       intable = atlisttype_species
       nrow = sys(isys)%c%nspc
       ncol = 5
       str1 = "Labels per species"
    case (2,3,labeltype_atprop)
       intable = atlisttype_ncel_ang
       nrow = sys(isys)%c%ncel
       ncol = 5
       str1 = "Labels per atom"
    case (1,4,8)
       intable = atlisttype_nneq
       nrow = sys(isys)%c%nneq
       ncol = 5
       str1 = "Labels per symmetry-unique atom"
    case (7)
       intable = atlisttype_nmol
       nrow = sys(isys)%c%nmol
       ncol = 3
       str1 = "Labels per molecule"
    end select

    ! table for label selection
    call iw_separatortext(str1,w%editrep_sec(2))
    if (w%editrep_sec(2)%open) then
       ! the table itself
       flags = ImGuiTableFlags_None
       flags = ior(flags,ImGuiTableFlags_NoSavedSettings)
       flags = ior(flags,ImGuiTableFlags_RowBg)
       flags = ior(flags,ImGuiTableFlags_Borders)
       flags = ior(flags,ImGuiTableFlags_SizingFixedFit)
       flags = ior(flags,ImGuiTableFlags_ScrollY)
       str1="##tablespecieslabels" // c_null_char
       sz%x = iw_calcwidth(30,ncol)
       ncp = w%rep%labels%style%ncp
       sz%y = iw_calcheight(min(8,nrow+ncp+1),0,.false.)
       if (igBeginTable(c_loc(str1),ncol,flags,sz,0._c_float)) then
          ncol = -1

          ! header setup
          call iw_table_column("Id",icol=ncol,flags=ImGuiTableColumnFlags_WidthFixed)

          if (intable /= atlisttype_nmol) then
             call iw_table_column("Atom",icol=ncol,flags=ImGuiTableColumnFlags_WidthFixed)

             call iw_table_column("Z ",icol=ncol,flags=ImGuiTableColumnFlags_WidthFixed)
          end if

          call iw_table_column("Show",icol=ncol,flags=ImGuiTableColumnFlags_WidthFixed)

          call iw_table_column("Text",icol=ncol,flags=ImGuiTableColumnFlags_WidthStretch)

          ! draw the header
          call iw_table_headers_row(freezetop=.true.,autofit=.true.)

          ! start the clipper
          clipper = ImGuiListClipper_ImGuiListClipper()
          call ImGuiListClipper_Begin(clipper,nrow+ncp,-1._c_float)

          ! draw the rows
          do while(ImGuiListClipper_Step(clipper))
             call c_f_pointer(clipper,clipper_f)
             do i = clipper_f%DisplayStart+1, clipper_f%DisplayEnd

                ! set up the next row
                call igTableNextRow(ImGuiTableRowFlags_None, 0._c_float)
                suffix = "_" // string(i)
                ncol = -1

                ! the critical point rows come after the atoms
                if (i > nrow) then
                   call draw_cp_row(i-nrow)
                   cycle
                end if

                ! id
                ncol = ncol + 1
                if (igTableSetColumnIndex(ncol)) then
                   call iw_text(string(i),alignframe=.true.)

                   ! the highlight selectable
                   if (iw_highlight_selectable("##selectablelabeltable" // suffix)) then
                      ihighlight = i
                      highlight_type = intable
                   end if
                end if

                is = sysc(isys)%attype_species(intable,i)

                ! atom
                if (intable /= atlisttype_nmol) then
                   ncol = ncol + 1
                   if (igTableSetColumnIndex(ncol)) &
                      call iw_text(trim(sys(isys)%c%spc(is)%name))

                   ! Z
                   ncol = ncol + 1
                   if (igTableSetColumnIndex(ncol)) &
                      call iw_text(string(sys(isys)%c%spc(is)%z))
                end if

                ! shown
                ncol = ncol + 1
                if (igTableSetColumnIndex(ncol)) then
                   ch = iw_checkbox("##labeltableshown" // suffix,w%rep%labels%style%shown(i))
                   changed = changed .or. ch
                   call iw_tooltip("Toggle display of labels for these atoms/molecules",ttshown)
                end if

                ! text
                ncol = ncol + 1
                if (igTableSetColumnIndex(ncol)) then
                   if (w%rep%labels%type == labeltype_atprop) then
                      ! (the value of the property: not a text to edit)
                      call iw_text(trim(w%rep%labels%style%str(i)),alignframe=.true.)
                   else
                      ch = iw_inputtext("##labeltabletext" // string(i),bufsize=32,&
                         textf=w%rep%labels%style%str(i),width=15)
                      changed = changed .or. ch
                      call iw_tooltip("Text for the atomic labels",ttshown)
                   end if
                end if
             end do ! table rows: clipper range
          end do ! table rows: clipper step

          ! end the clipper and the table
          call ImGuiListClipper_End(clipper)
          call ImGuiListClipper_destroy(clipper)
          call igEndTable()
       end if ! begintable

       ! style buttons: show/hide, for the atoms and for the CPs (the
       ! labels padded to the same width)
       call iw_text("Atoms",alignframe=.true.)
       call igSameLine(0._c_float,-1._c_float)
       ch = showhide_buttons(w%rep%labels%style%shown,"labels","labels",ttshown)
       changed = changed .or. ch
       if (ncp > 0) then
          call iw_text("CPs  ",alignframe=.true.)
          call igSameLine(0._c_float,-1._c_float)
          ch = showhide_buttons(w%rep%labels%style%cpshown,"cplabels","critical point labels",ttshown)
          changed = changed .or. ch
       end if
    end if

    ! process transient highlighs
    if (ihighlight > 0) then
       call sysc(isys)%highlight_atoms(.true.,(/ihighlight/),highlight_type,&
          reshape(ColorHighlightScene,(/4,1/)))
    end if

  contains
    !> Draw row j of the critical point rows of the label table.
    subroutine draw_cp_row(j)
      integer, intent(in) :: j

      integer :: it

      ! id: the cell CP (types 2,3) or symmetry-unique CP index; none
      ! for the per-type rows
      ncol = ncol + 1
      if (igTableSetColumnIndex(ncol)) then
         select case(w%rep%labels%type)
         case (2,3)
            call iw_text(string(sys(isys)%c%ncel+j),alignframe=.true.)
         case (1,4,8)
            call iw_text(string(sys(isys)%c%nneq+j),alignframe=.true.)
         case default
            call iw_text("",alignframe=.true.)
         end select
      end if

      ! CP type in the atom column, and nothing in the Z column
      if (intable /= atlisttype_nmol) then
         ncol = ncol + 1
         it = w%rep%labels%style%cptyp(j)
         if (igTableSetColumnIndex(ncol) .and. it >= 0 .and. it <= 3) &
            call iw_text(cps_abbrev(it))
         ncol = ncol + 1
      end if

      ! shown
      ncol = ncol + 1
      if (igTableSetColumnIndex(ncol)) then
         ch = iw_checkbox("##labeltablecpshown" // suffix,w%rep%labels%style%cpshown(j))
         changed = changed .or. ch
         call iw_tooltip("Toggle display of labels for these critical points",ttshown)
      end if

      ! text
      ncol = ncol + 1
      if (igTableSetColumnIndex(ncol)) then
         ch = iw_inputtext("##labeltablecptext" // suffix,bufsize=32,&
            textf=w%rep%labels%style%cpstr(j),width=15)
         changed = changed .or. ch
         call iw_tooltip("Text for the critical point labels",ttshown)
      end if

    end subroutine draw_cp_row
  end function draw_editrep_labels

  !> Draw the editrep window, coordination polyhedra class. Returns
  !> true if the representation has changed.
  module function draw_editrep_polyhedra(w,ttshown) result(changed)
    use systems, only: sys, sysc, atlisttype_species, atlisttype_nneq
    use gui_main, only: ColorHighlightScene
    use tools_io, only: string
    use utils, only: iw_table_headers_row, iw_text, iw_tooltip, iw_combo_simple, iw_button, iw_calcwidth,&
       iw_calcheight, iw_checkbox, iw_coloredit, iw_dragfloat_real8, iw_table_column,&
       iw_helpermark, iw_separatortext
    use param, only: bohrtoa
    class(window), intent(inout), target :: w
    logical, intent(inout) :: ttshown
    logical :: changed

    integer :: ispc, isys, iz
    character(kind=c_char,len=:), allocatable, target :: str1
    logical :: ch, typechanged
    integer(c_int) :: flags
    integer :: i, j, ncol, ihighlight, highlight_type
    integer :: itype_combo, newtype
    type(ImVec2) :: sz

    ! initialize
    changed = .false.
    ihighlight = 0
    highlight_type = atlisttype_species
    isys = w%isys

    ! make sure the style is initialized and matches the current system
    if (.not.w%rep%poly%style%isinit) then
       call w%rep%poly%style%reset(w%rep)
    elseif (w%rep%poly%style%ntype /= sysc(isys)%attype_number(w%rep%poly%style%type) .or.&
       size(w%rep%poly%style%corner,1) /= sys(isys)%c%nspc) then
       call w%rep%poly%style%reset(w%rep)
    end if

    ! the polyhedra: their centers and corners
    call iw_separatortext("Polyhedra",w%editrep_sec(1))
    if (w%editrep_sec(1)%open) then
       ! center type selector
       itype_combo = 0
       if (w%rep%poly%style%type == atlisttype_nneq) itype_combo = 1
       if (w%rep%poly%style%type == sysc(isys)%attype_celatom_type()) itype_combo = 2
       call iw_text("Centers",alignframe=.true.)
       call iw_combo_simple("##polycentertype","Species" // c_null_char //&
          "Non-equivalent atoms" // c_null_char // "Cell atoms" // c_null_char,itype_combo,sameline=.true.)
       call iw_tooltip("How to group the atoms that act as polyhedra centers",ttshown)
       call iw_helpermark("In the table, each row corresponds to a polyhedron center. &
          &For each center, the columns show the atom name, whether the polyhedron is shown (Show),&
          & the distance range to the corners (Min/Max), and which atomic species are allowed as corners.",&
          sameline=.true.)
       newtype = atlisttype_species
       if (itype_combo == 1) newtype = atlisttype_nneq
       if (itype_combo == 2) newtype = sysc(isys)%attype_celatom_type()
       if (newtype /= w%rep%poly%style%type) then
          w%rep%poly%style%type = newtype
          call w%rep%poly%style%reset(w%rep)
          changed = .true.
       end if

       ! per-center table: each row is a center atom; the species columns
       ! on the right select which species are its corners
       flags = ImGuiTableFlags_None
       flags = ior(flags,ImGuiTableFlags_NoSavedSettings)
       flags = ior(flags,ImGuiTableFlags_ScrollY)
       flags = ior(flags,ImGuiTableFlags_ScrollX)
       flags = ior(flags,ImGuiTableFlags_Borders)
       flags = ior(flags,ImGuiTableFlags_SizingFixedFit)
       ncol = 5 + sys(isys)%c%nspc
       str1 = "##tablepolycenters_editrep" // c_null_char
       sz%x = 0
       sz%y = iw_calcheight(min(8,w%rep%poly%style%ntype)+1,0,.false.)
       if (igBeginTable(c_loc(str1),ncol,flags,sz,0._c_float)) then
          call iw_table_column("Id",id=0)
          call iw_table_column("Atom",id=1)
          call iw_table_column("Show",id=2)
          call iw_table_column("Min (Å)",id=3)
          call iw_table_column("Max (Å)",id=4)
          do j = 1, sys(isys)%c%nspc
             call iw_table_column(trim(sys(isys)%c%spc(j)%name),id=4+j)
          end do
          call igTableSetupScrollFreeze(1,1)
          call iw_table_headers_row()

          do i = 1, w%rep%poly%style%ntype
             ispc = sysc(isys)%attype_species(w%rep%poly%style%type,i)
             iz = sys(isys)%c%spc(ispc)%z
             if (iz <= 0) cycle
             call igTableNextRow(ImGuiTableRowFlags_None, 0._c_float)
             if (igTableSetColumnIndex(0)) then
                call iw_text(string(i),alignframe=.true.)
             end if
             if (igTableSetColumnIndex(1)) &
                call iw_text(sysc(isys)%attype_name(w%rep%poly%style%type,i))
             if (igTableSetColumnIndex(2)) &
                changed = changed .or. iw_checkbox("##polyshown" // string(i),w%rep%poly%style%shown(i))
             if (igTableSetColumnIndex(3)) &
                changed = changed .or. iw_dragfloat_real8("##polydmin" // string(i),&
                   x1=w%rep%poly%style%dmin(i),speed=0.01d0,min=0d0,max=20d0,scale=bohrtoa,&
                   decimal=3,flags=ImGuiSliderFlags_AlwaysClamp)
             if (igTableSetColumnIndex(4)) &
                changed = changed .or. iw_dragfloat_real8("##polydmax" // string(i),&
                   x1=w%rep%poly%style%dmax(i),speed=0.01d0,min=0d0,max=20d0,scale=bohrtoa,&
                   decimal=3,flags=ImGuiSliderFlags_AlwaysClamp)
             do j = 1, sys(isys)%c%nspc
                if (igTableSetColumnIndex(4+j)) &
                   changed = changed .or. iw_checkbox("##polycorner" // string(i) // "_" // string(j),&
                      w%rep%poly%style%corner(j,i))
             end do
          end do
          call igEndTable()
       end if

       if (iw_button("Reset##resetpolycenters",danger=.true.)) then
          call w%rep%poly%style%reset(w%rep)
          changed = .true.
       end if
       call iw_tooltip("Reset the centers, corners, and distances to defaults",ttshown)
    end if

    ! appearance
    call iw_separatortext("Style",w%editrep_sec(2))
    if (w%editrep_sec(2)%open) then
       call iw_text("Face opacity",alignframe=.true.)
       changed = changed .or. iw_dragfloat_real8("##polyalpha",x1=w%rep%poly%alpha,&
          speed=0.005d0,min=0d0,max=1d0,decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
       call iw_tooltip("Opacity of the polyhedron faces (0 = transparent, 1 = opaque)",ttshown)

       changed = changed .or. iw_checkbox("Faces use the central atom color##polyusecen",w%rep%poly%usecentercolor,&
          labelleft=.true.)
       call iw_tooltip("Color the faces with the shade of the central (cation) atom",ttshown)
       if (.not.w%rep%poly%usecentercolor) then
          call iw_text("Face color",alignframe=.true.,gap=.true.)
          changed = changed .or. iw_coloredit("##polyfacecolor",rgb=w%rep%poly%rgb,sameline=.true.)
       end if

       call iw_text("Edge radius (Å)",alignframe=.true.)
       changed = changed .or. iw_dragfloat_real8("##polyedgerad",x1=w%rep%poly%edge_rad,&
          speed=0.002d0,min=0d0,max=1d0,scale=bohrtoa,decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
       call iw_tooltip("Radius of the polyhedron edge cylinders",ttshown)

       changed = changed .or. iw_checkbox("Edges use the central atom color##polyusecenedge",&
          w%rep%poly%usecentercolor_edge,labelleft=.true.)
       call iw_tooltip("Color the edges with the shade of the central (cation) atom",ttshown)
       if (.not.w%rep%poly%usecentercolor_edge) then
          call iw_text("Edge color",alignframe=.true.,gap=.true.)
          changed = changed .or. iw_coloredit("##polyedgecolor",rgb=w%rep%poly%edge_rgb,sameline=.true.)
       end if

       ! show the corner atoms of coordination polyhedra, with the colors and
       ! radii of this object (the table below, shown only when they are drawn)
       ch = iw_checkbox("Show atoms at polyhedra corners##polyshowcorners",w%rep%poly%showcorners,&
          labelleft=.true.)
       changed = changed .or. ch
       call iw_tooltip("Also draw the atoms at the polyhedra corners that the Display leaves out, "//&
          "with the colors and radii in the table below.",ttshown)
    end if

    ! the corner atom table
    if (w%rep%poly%showcorners) then
       ch = atom_table_widget(isys,w%rep%atoms%style%type,typechanged,ihighlight,highlight_type,&
          rgb=w%rep%atoms%style%rgb,rad=w%rep%atoms%style%rad)
       if (typechanged) call w%rep%atoms%style%reset(w%rep)
       changed = changed .or. ch .or. typechanged
    end if

    ! process transient highlighs
    if (ihighlight > 0) then
       call sysc(isys)%highlight_atoms(.true.,(/ihighlight/),highlight_type,&
          reshape(ColorHighlightScene,(/4,1/)))
    end if

  end function draw_editrep_polyhedra

  !> Draw the editrep window, unit cell class. Returns true if the
  !> scene needs rendering again. ttshown = the tooltip flag.
  module function draw_editrep_unitcell(w,ttshown) result(changed)
    use representations, only: reptype_reccell
    use utils, only: iw_text, iw_tooltip, iw_clamp_color3, iw_checkbox,&
       iw_coloredit, iw_dragfloat_real8, iw_separatortext
    use param, only: bohrtoa
    class(window), intent(inout), target :: w
    logical, intent(inout) :: ttshown
    logical :: changed

    logical :: ch, isrec
    real*8 :: u

    ! initialize
    changed = .false.
    isrec = (w%rep%type == reptype_reccell)

    !! styles
    ! each widget is evaluated into ch first: .or. is allowed to short-circuit,
    ! and a widget skipped because changed is already true is a widget not drawn
    call iw_separatortext("Style",w%editrep_sec(1))
    if (w%editrep_sec(1)%open) then
       if (isrec) then
          ch = iw_checkbox("Color reciprocal axes",w%rep%uc%coloraxes,labelleft=.true.)
          call iw_tooltip("Draw the edges along a*, b*, c* in the axis colors (a*=red, b*=green, c*=blue)",ttshown)
       else
          ch = iw_checkbox("Color crystallographic axes",w%rep%uc%coloraxes,labelleft=.true.)
          call iw_tooltip("Represent crystallographic axes with colors (a=red,b=green,c=blue)",ttshown)
       end if
       changed = changed .or. ch
       if (.not.isrec) then
          ch = iw_checkbox("Hide axes in vacuum directions",w%rep%uc%vaccutsticks,labelleft=.true.)
          call iw_tooltip("In systems with vacuum direction(s), do not show the unit cell in the vacuum region",ttshown)
          changed = changed .or. ch
       end if

       if (isrec) then
          ! bohr^-1 stored, 1/Å shown, in steps fit for the reciprocal cell
          u = recip_unit(w%isys)
          call iw_text("Radius (1/Å)",alignframe=.true.)
          ch = iw_dragfloat_real8("##outer",x1=w%rep%uc%radius,speed=2d-3*u,min=0d0,max=2d0*u,&
             scale=1d0/bohrtoa,decimal=5,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
       else
          call iw_text("Radius (Å)",alignframe=.true.)
          ch = iw_dragfloat_real8("##outer",x1=w%rep%uc%radius,speed=0.005d0,&
             min=0d0,max=5d0,scale=bohrtoa,decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
       end if
       call iw_tooltip("Radii of the cell edges",ttshown)
       changed = changed .or. ch

       call iw_text("Color",alignframe=.true.,gap=.true.)
       ch = iw_coloredit("##uccolor",rgb=w%rep%uc%rgb,sameline=.true.)
       call iw_tooltip("Color of the cell edges",ttshown)
       if (ch) then
          w%rep%uc%rgb = min(w%rep%uc%rgb,1._c_float)
          w%rep%uc%rgb = max(w%rep%uc%rgb,0._c_float)
          changed = .true.
       end if

       if (isrec) then
          call iw_text("Origin shift (hkl)",alignframe=.true.)
          ch = iw_dragfloat_real8("##originuc",x3=w%rep%uc%origin,speed=0.001d0,decimal=5,sameline=.true.)
          call iw_tooltip("Translation of the reciprocal cell (in the reciprocal basis a*, b*, c*)",ttshown)
       else
          call iw_text("Origin shift (fractional)",alignframe=.true.)
          ch = iw_dragfloat_real8("##originuc",x3=w%rep%uc%origin,speed=0.001d0,decimal=5,sameline=.true.)
          call iw_tooltip("Translation vector for the origin of the cell drawn (moves the cell sticks only)",ttshown)
       end if
       changed = changed .or. ch
    end if

    !! inner divisions (a single reciprocal cell has none)
    if (isrec) return
    call iw_separatortext("Inner divisions",w%editrep_sec(2))
    if (w%editrep_sec(2)%open) then
       ch = iw_checkbox("Show inner divisions",w%rep%uc%inner,labelleft=.true.)
       call iw_tooltip("Represent the inner divisions inside a supercell",ttshown)
       changed = changed .or. ch
       if (w%rep%uc%inner) then
          call iw_text("Radius (Å)",alignframe=.true.)
          ch = iw_dragfloat_real8("##inner",x1=w%rep%uc%radiusinner,speed=0.005d0,&
             min=0d0,max=5d0,scale=bohrtoa,decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
          call iw_tooltip("Radii of the inner unit cell edges",ttshown)
          changed = changed .or. ch

          ch = iw_checkbox("Dashed lines",w%rep%uc%innerstipple,labelleft=.true.)
          call iw_tooltip("Use dashed lines for the inner cell divisions",ttshown)
          changed = changed .or. ch

          if (w%rep%uc%innerstipple) then
             call iw_text("Dash length (Å)",alignframe=.true.,gap=.true.)
             ch = iw_dragfloat_real8("##innerdash",x1=w%rep%uc%innersteplen,speed=0.1d0,&
                min=0.001d0,max=100d0,scale=bohrtoa,decimal=1,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
             call iw_tooltip("Length of the dashed lines for the inner cell divisions (in Å)",ttshown)
             changed = changed .or. ch
          end if
       end if
    end if

  end function draw_editrep_unitcell

  !> Draw the editrep window, Wigner-Seitz cell options, and those of
  !> the Brillouin zone (the cell of the reciprocal lattice, at the
  !> reciprocal lattice points in its range). Returns true if the scene
  !> needs to be rendered again.
  module function draw_editrep_wscell(w,ttshown) result(changed)
    use representations, only: wscell_geometry, lattice_points, wscell_isdrawn, recip_points,&
       reptype_bz
    use utils, only: iw_text, iw_tooltip, iw_checkbox, iw_coloredit, iw_dragfloat_real8,&
       iw_separatortext, iw_combo_simple, iw_intstepper
    use systems, only: sys, sysc
    use tools_io, only: string
    use param, only: bohrtoa
    class(window), intent(inout), target :: w
    logical, intent(inout) :: ttshown
    logical :: changed

    logical :: ch
    integer :: i, iview, np
    integer, allocatable :: nside(:), iside(:,:), ipt(:,:)
    real*8, allocatable :: xv(:,:), xpt(:,:)
    logical, allocatable :: shown(:)
    logical :: chpts, isbz
    real*8 :: lscale

    ! initialize
    changed = .false.
    isbz = (w%rep%type == reptype_bz)

    ! the size of the cell, recalculated only when the lattice or the geometry change
    associate(ws => w%rep%ws)
      if (ws%cache_lattice /= ws%lattice .or. ws%cache_rev /= sysc(w%isys)%rev_geometry) then
         call wscell_geometry(w%isys,ws%lattice,ws%nf,ws%nv,nside,iside,xv,recip=isbz)
         ws%cache_lattice = ws%lattice
         ws%cache_rev = sysc(w%isys)%rev_geometry
      end if
    end associate

    !! the cell
    ! each widget is evaluated into ch first: .or. is allowed to short-circuit,
    ! and a widget skipped because changed is already true is a widget not drawn
    if (isbz) then
       call iw_separatortext("Zone",w%editrep_sec(1))
    else
       call iw_separatortext("Cell",w%editrep_sec(1))
    end if
    if (w%editrep_sec(1)%open) then
       if (isbz) then
          ! the reciprocal lattice points listed
          call iw_text("Range",alignframe=.true.)
          ch = iw_intstepper("##bzrange",w%rep%ws%nrange,minval=0,maxval=10,sameline=.true.)
          call iw_tooltip("The reciprocal lattice points listed have |h|, |k|, |l| up to this",ttshown)
       else
          call iw_text("Lattice",alignframe=.true.)
          call iw_combo_simple("##wslattice","Unit cell" // c_null_char // "Primitive (centered)" // c_null_char,&
             w%rep%ws%lattice,changed=ch,sameline=.true.)
          call iw_tooltip("Lattice whose Wigner-Seitz cell is drawn: the lattice of the unit cell, &
             &or the lattice of the unit cell and its centering vectors (the same for a primitive cell)",ttshown)
       end if
       changed = changed .or. ch

       ! the lattice points of the displayed cells (reciprocal lattice
       ! points in the range), and whether they have a cell
       iview = w%anchor_view()
       np = 0
       if (isbz) then
          call recip_points(w%isys,w%rep%ws%lattice,w%rep%ws%nrange,np,ipt)
       elseif (iview > 0) then
          call lattice_points(w%isys,w%rep%ws%lattice,win(iview)%sc%disp,w%rep%disp,np,ipt)
       end if
       allocate(shown(np),xpt(3,np))
       associate(c => sys(w%isys)%c)
         do i = 1, np
            ! (a reciprocal lattice point has centering index 1, the origin)
            xpt(:,i) = ipt(1:3,i) + c%cen(:,ipt(4,i))
            shown(i) = wscell_isdrawn(w%rep%ws,xpt(:,i))
         end do
       end associate
       if (np > 0) then
          if (isbz) then
             call iw_text("Zones at " // string(count(shown)) // " of " // string(np) //&
                " reciprocal lattice points")
          else
             call iw_text("Cells at " // string(count(shown)) // " of " // string(np) // " lattice points")
          end if
          if (isbz) then
             chpts = point_table(xpt,shown,.true.,"wspt",&
                "Draw a Brillouin zone around this reciprocal lattice point","Brillouin zones",ttshown)
          else
             chpts = point_table(xpt,shown,.false.,"wspt",&
                "Draw a Wigner-Seitz cell around this lattice point","Wigner-Seitz cells",ttshown)
          end if

          ! the cells drawn are the lattice points checked in the table,
          ! plus the stored points not in it (outside the displayed cells
          ! or not lattice points of the current lattice), kept for later
          if (chpts) then
             call merge_point_list(w%rep%ws%pts,xpt,shown)
             changed = .true.
          end if
       end if

       if (w%rep%ws%nf > 0) &
          call iw_text("Faces: " // string(w%rep%ws%nf) // ", vertices: " // string(w%rep%ws%nv) //&
             ", edges: " // string(w%rep%ws%nf+w%rep%ws%nv-2))

       if (isbz) then
          call iw_text("Origin shift (hkl)",alignframe=.true.)
          ch = iw_dragfloat_real8("##originws",x3=w%rep%ws%origin,speed=0.001d0,decimal=5,sameline=.true.)
          call iw_tooltip("Shift applied to all the Brillouin zones (in the reciprocal basis a*, b*, c*)",ttshown)
       else
          call iw_text("Origin shift (fractional)",alignframe=.true.)
          ch = iw_dragfloat_real8("##originws",x3=w%rep%ws%origin,speed=0.001d0,decimal=5,sameline=.true.)
          call iw_tooltip("Shift applied to all the Wigner-Seitz cells (fractional)",ttshown)
       end if
       changed = changed .or. ch
    end if

    !! faces
    call iw_separatortext("Faces",w%editrep_sec(2))
    if (w%editrep_sec(2)%open) then
       ch = iw_checkbox("Show faces",w%rep%ws%showfaces,labelleft=.true.)
       call iw_tooltip("Draw the faces of the cell",ttshown)
       changed = changed .or. ch
       if (w%rep%ws%showfaces) then
          ch = color_opacity_widgets(w%rep%ws%rgb,w%rep%ws%alpha,"wsface","faces",.true.,ttshown)
          changed = changed .or. ch
       end if
    end if

    !! edges
    call iw_separatortext("Edges",w%editrep_sec(3))
    if (w%editrep_sec(3)%open) then
       ch = iw_checkbox("Show edges",w%rep%ws%showedges,labelleft=.true.)
       call iw_tooltip("Draw the edges of the cell",ttshown)
       changed = changed .or. ch
       if (w%rep%ws%showedges) then
          if (isbz) then
             ! bohr^-1 stored, 1/Å shown, in steps fit for the reciprocal cell
             lscale = 1d0 / bohrtoa
             call iw_text("Radius (1/Å)",alignframe=.true.,gap=.true.)
             ch = iw_dragfloat_real8("##wsedgerad",x1=w%rep%ws%edge_rad,&
                speed=2d-3*recip_unit(w%isys),min=0d0,max=recip_unit(w%isys),scale=lscale,decimal=5,sameline=.true.,&
                flags=ImGuiSliderFlags_AlwaysClamp)
          else
             call iw_text("Radius (Å)",alignframe=.true.,gap=.true.)
             ch = iw_dragfloat_real8("##wsedgerad",x1=w%rep%ws%edge_rad,speed=0.002d0,&
                min=0d0,max=1d0,scale=bohrtoa,decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
          end if
          call iw_tooltip("Radius of the edge cylinders",ttshown)
          changed = changed .or. ch

          call iw_text("Color",alignframe=.true.,gap=.true.)
          ch = iw_coloredit("##wsedgecolor",rgb=w%rep%ws%edge_rgb,sameline=.true.)
          call iw_tooltip("Color of the edges",ttshown)
          changed = changed .or. ch
       end if
    end if

    ! error message, outside the sections
    if (w%rep%ws%nf <= 0) then
       if (isbz) then
          call iw_text("The Brillouin zone could not be calculated",danger=.true.)
       else
          call iw_text("The Wigner-Seitz cell could not be calculated",danger=.true.)
       end if
    end if

  end function draw_editrep_wscell

  !> Draw the editrep window, lattice vectors class, and the
  !> reciprocal lattice (the points hkl in its range). Returns true if
  !> the scene needs rendering again.
  module function draw_editrep_latvec(w,ttshown) result(changed)
    use representations, only: lattice_points, replat_primitive, recip_points, reptype_reclat,&
       point_in_list
    use utils, only: iw_text, iw_tooltip, iw_checkbox, iw_coloredit, iw_separatortext,&
       iw_combo_simple, iw_intstepper
    use systems, only: sys
    use tools_io, only: string
    class(window), intent(inout), target :: w
    logical, intent(inout) :: ttshown
    logical :: changed

    logical :: ch
    integer :: i, iview, np
    integer, allocatable :: ipt(:,:)
    logical :: isrec, chpts
    real*8, allocatable :: xpt(:,:)
    logical, allocatable :: shown(:)

    ! initialize
    changed = .false.
    isrec = (w%rep%type == reptype_reclat)

    !! the lattice
    ! each widget is evaluated into ch first: .or. is allowed to short-circuit,
    ! and a widget skipped because changed is already true is a widget not drawn
    call iw_separatortext("Lattice",w%editrep_sec(1))
    if (w%editrep_sec(1)%open) then
       if (isrec) then
          call iw_text("Real-space lattice",alignframe=.true.)
          call iw_combo_simple("##lvlattice","Unit cell" // c_null_char //&
             "Primitive" // c_null_char,w%rep%lv%lattice,changed=ch,sameline=.true.)
          call iw_tooltip("Reciprocal lattice whose points are drawn: that of the unit cell (every hkl), &
             &or that of the primitive lattice, without the hkl that the centering vectors extinguish &
             &(the same for a primitive cell)",ttshown)
       else
          call iw_text("Lattice",alignframe=.true.)
          call iw_combo_simple("##lvlattice","Unit cell" // c_null_char // "Primitive (centered)" // c_null_char,&
             w%rep%lv%lattice,changed=ch,sameline=.true.)
          call iw_tooltip("Lattice whose points are drawn: the lattice of the unit cell, &
             &or the lattice of the unit cell and its centering vectors (the same for a primitive cell)",ttshown)
       end if
       changed = changed .or. ch

       ! the reciprocal lattice points drawn have |h|,|k|,|l| up to the range
       if (isrec) then
          call iw_text("Range",alignframe=.true.)
          ch = iw_intstepper("##lvrange",w%rep%lv%nrange,minval=0,maxval=10,sameline=.true.)
          call iw_tooltip("The reciprocal lattice points drawn have |h|, |k|, |l| up to this",ttshown)
          changed = changed .or. ch
       end if

       ! the lattice points in the region drawn, and whether each is shown
       iview = w%anchor_view()
       np = 0
       if (isrec) then
          call recip_points(w%isys,w%rep%lv%lattice,w%rep%lv%nrange,np,ipt)
       elseif (iview > 0) then
          call lattice_points(w%isys,w%rep%lv%lattice,win(iview)%sc%disp,w%rep%disp,np,ipt)
       end if
       allocate(shown(np),xpt(3,np))
       associate(c => sys(w%isys)%c)
         do i = 1, np
            ! (a reciprocal lattice point has centering index 1, the origin)
            xpt(:,i) = ipt(1:3,i) + c%cen(:,ipt(4,i))
            shown(i) = .not.point_in_list(w%rep%lv%hide,xpt(:,i))
         end do
       end associate
       if (np > 0) then
          call iw_text("Lattice points: " // string(count(shown)) // " of " // string(np) // " shown")
          if (isrec) then
             chpts = point_table(xpt,shown,.true.,"lvpt",&
                "Draw the sphere at this reciprocal lattice point","lattice points",ttshown)
          else
             chpts = point_table(xpt,shown,.false.,"lvpt",&
                "Draw the sphere at this lattice point","lattice points",ttshown)
          end if

          ! the points hidden are those unchecked in the table, plus the
          ! stored points not in it (outside the region drawn, or not
          ! points of the current lattice), kept for later
          if (chpts) then
             call merge_point_list(w%rep%lv%hide,xpt,.not.shown)
             changed = .true.
          end if
       end if
    end if

    !! the spheres
    call iw_separatortext("Spheres",w%editrep_sec(2),hasmore=.true.)
    if (w%editrep_sec(2)%open) then
       ch = sphere_style_widgets(w%rep%lv%rad,w%rep%lv%rgb,w%rep%lv%alpha,isrec,w%isys,"lv",&
          "lattice point spheres",ttshown)
       changed = changed .or. ch

       ! the points at the centering vectors, if there are any drawn
       if (.not.isrec .and. w%rep%lv%lattice == replat_primitive .and. sys(w%isys)%c%ncv > 1) then
          ch = iw_checkbox("Separate centering color",w%rep%lv%usecenrgb,labelleft=.true.)
          call iw_tooltip("Draw the lattice points at a centering vector (other than the cell &
             &origins) in their own color",ttshown)
          changed = changed .or. ch
          if (w%rep%lv%usecenrgb) then
             call iw_text("Centering color",alignframe=.true.,gap=.true.)
             ch = iw_coloredit("##lvcencolor",rgb=w%rep%lv%cenrgb,sameline=.true.)
             call iw_tooltip("Color of the lattice points at a centering vector",ttshown)
             changed = changed .or. ch
          end if
       end if

       ! border size and color
       if (w%editrep_sec(2)%more) then
          ch = sphere_border_widgets(w%rep%lv%border_size,w%rep%lv%border_rgb,isrec,w%isys,"lv",ttshown)
          changed = changed .or. ch
       end if
    end if

  end function draw_editrep_latvec

  !> Draw the editrep window, surface of a region class. Returns true
  !> if the scene needs rendering again. ttshown = the tooltip flag.
  module function draw_editrep_surface(w,ttshown) result(changed)
    use utils, only: iw_text, iw_tooltip, iw_separatortext, iw_combo_simple, iw_field_combo,&
       iw_dragfloat_real8, iw_inputtext, iw_expression_helper, iw_exprctx_iso, iw_arith_help, iw_button
    use systems, only: sys, atprop_mesh_regions, atprop_region_at, atprop_basin_name
    use representations, only: iso_map_color, iso_map_field, iso_map_expr, iso_map_optstr, iso_explen,&
       surface_clear_drawn
    use param, only: newline
    class(window), intent(inout), target :: w
    logical, intent(inout) :: ttshown
    logical :: changed

    logical :: ch, newmode, newmap, addcb, applyall
    integer :: i, icur, isel, imode, ifield
    integer, allocatable :: ilist(:)
    character(kind=c_char,len=:), allocatable :: stropt
    character(len=:), allocatable :: experr

    ! initialize
    changed = .false.
    addcb = .false.
    applyall = .false.

    !! the region
    ! each widget is evaluated into ch first: .or. is allowed to short-circuit,
    ! and a widget skipped because changed is already true is a widget not drawn
    call iw_separatortext("Region",w%editrep_sec(1))
    if (w%editrep_sec(1)%open) then
       ! the regions of the results that have a surface, and the one
       ! of the object among them
       icur = 0
       if (w%rep%surf%set) icur = atprop_region_at(w%isys,w%rep%surf%x)
       call atprop_mesh_regions(w%isys,ilist)
       isel = 0
       stropt = ""
       do i = 1, size(ilist)
          stropt = stropt // atprop_basin_name(w%isys,ilist(i)) // c_null_char
          if (ilist(i) == icur) isel = i
       end do

       if (size(ilist) == 0) then
          call iw_text("The atomic properties of this system have no surfaces.")
          call iw_text("They are calculated by the bisection method of")
          call iw_text("Tools > Integration > Atomic Properties...")
       else
          call iw_text("Region",alignframe=.true.)
          call iw_combo_simple("##surfregion",stropt,isel,sameline=.true.,changed=ch,startsatone=.true.)
          call iw_tooltip("Region of the atomic properties whose surface is drawn. The object takes &
             &the name of the region and the color of its atom",ttshown)
          if (ch .and. isel >= 1 .and. isel <= size(ilist)) then
             call w%rep%surface_set_region(ilist(isel))
             changed = .true.
          end if
          if (isel == 0) call iw_text("The region of this object is not in the atomic properties now")
       end if
    end if

    !! the style
    call iw_separatortext("Style",w%editrep_sec(2))
    if (w%editrep_sec(2)%open) then
       associate(sf => w%rep%surf)
         ! where the color comes from (iso_map_color, iso_map_field, iso_map_expr)
         newmode = .false.
         newmap = .false.
         call iw_text("Coloring",alignframe=.true.)
         imode = sf%imap_mode
         call iw_combo_simple("##surfmapmode",iso_map_optstr,imode,sameline=.true.,changed=ch)
         call iw_tooltip("Whether the surface has a single color or takes it from the values of a field&
            & or an expression at its points",ttshown)
         if (ch .and. imode /= sf%imap_mode) then
            sf%imap_mode = imode
            ! the first time, the reference field
            if (sf%imap_mode == iso_map_field .and. .not.sf%mapref%ok(sys(w%isys))) &
               call sf%mapref%set(sys(w%isys),sys(w%isys)%iref)
            newmode = .true.
         end if

         if (sf%imap_mode == iso_map_color) then
            ch = color_opacity_widgets(sf%rgb,sf%alpha,"surf","surface",.true.,ttshown)
            changed = changed .or. ch
         else
            if (sf%imap_mode == iso_map_field) then
               ! the field (one that is gone shows as none, so that the
               ! one that may be in its slot now can be chosen)
               call iw_text("Field",alignframe=.true.,gap=.true.)
               ifield = sf%mapref%get(sys(w%isys))
               if (iw_field_combo("##surfmapfield",w%isys,ifield,sameline=.true.)) then
                  call sf%mapref%set(sys(w%isys),ifield)
                  newmap = .true.
               end if
               call iw_tooltip("Field whose values color the surface",ttshown)
            else
               ! the expression, applied when it is entered or built by inserting
               call iw_text("Expression",alignframe=.true.)
               ch = iw_inputtext("##surfmapexpr",bufsize=iso_explen,textf=sf%mapexpr,width=28,sameline=.true.,&
                  notlive=.true.)
               call iw_tooltip("Expression whose values color the surface." // newline // iw_arith_help,ttshown)
               newmap = newmap .or. ch
               ch = iw_expression_helper("##surfexprhelp",w%isys,iw_exprctx_iso,textf=sf%mapexpr,ttshown=ttshown)
               newmap = newmap .or. ch
            end if

            ! colormap and opacity
            ch = colormap_widget(sf%icmap,sf%icmap_auto,"surfmap","Colors the values are drawn with",&
               .false.,ttshown)
            changed = changed .or. ch
            call iw_text("Opacity",alignframe=.true.,gap=.true.)
            ch = iw_dragfloat_real8("##surfmapalpha",x1=sf%alpha,speed=0.005d0,min=0d0,max=1d0,&
               decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
            call iw_tooltip("Opacity of the surface (0 = transparent, 1 = opaque)",ttshown)
            changed = changed .or. ch

            ! the range the colormap spans, and whether it follows the values
            ch = maprange_widgets(sf%maprange,sf%maprange_auto,sf%mapped .and. .not.(newmode .or. newmap),"surfmap",&
               "Span the colormap over the values on this surface (a range symmetric about zero if&
               & they change sign). Give the surfaces of several basins the same range to compare&
               & their colors",ttshown)
            changed = changed .or. ch

            ! a color bar object in the view for these colors (made at
            ! the end: adding an object to the scene can move the objects)
            addcb = addcolorbar_button("surf","this surface",.not.sf%mapped .or. newmode .or. newmap,ttshown)
         end if

         ! the same for every basin surface of the view
         applyall = iw_button("Apply to All##surfapplyall",danger=.true.,sameline=(sf%imap_mode /= iso_map_color))
         call iw_tooltip("Give the other basin surfaces of this view the coloring of this one (the mode,&
            & the field or the expression, and the colormap; not its single color) and its opacity.&
            & Colored by a field or an expression, all take one range, so that their colors can be&
            & compared: the range typed here or, with ""Auto range"", the range of the values on all&
            & of them, which is left as the typed range of each",ttshown)

         ! a new field or expression is a new quantity: it starts with
         ! the colormap and the range that suit its values (another
         ! mode keeps them, as the quantity of that mode may be the
         ! one they were set for). What the last draw found is of the
         ! old coloring (and a hidden object is not drawn again until
         ! it is shown)
         if (newmap) then
            sf%icmap_auto = .true.
            sf%maprange_auto = .true.
         end if
         if (newmode .or. newmap) then
            call surface_clear_drawn(sf)
            if (sf%imap_mode == iso_map_expr .and. len_trim(sf%mapexpr) > 0) then
               call sys(w%isys)%check_expression(trim(sf%mapexpr),experr)
               sf%maperr = experr
            end if
            changed = .true.
         end if

         ! what the colors could not cover
         if (sf%imap_mode == iso_map_field .and. .not.sf%mapref%ok(sys(w%isys))) then
            call iw_text("The field is not there: the surface has its single color",danger=.true.,wrap=.true.)
         elseif (sf%imap_mode == iso_map_expr .and. len_trim(sf%maperr) > 0) then
            call iw_text("Error: " // trim(sf%maperr),danger=.true.,wrap=.true.)
         elseif (sf%imap_mode == iso_map_expr .and. sf%mapoutdomain) then
            call iw_text("The expression could not be evaluated on part of this surface (shown in grey)",&
               danger=.true.,wrap=.true.)
         elseif (sf%imap_mode == iso_map_field .and. sf%mapoutdomain) then
            call iw_text("Some of this surface is outside the domain of the field (shown in grey)",&
               danger=.true.,wrap=.true.)
         end if
       end associate
    end if
    if (applyall) then
       ch = surface_apply_all(w,w%anchor_view())
       changed = changed .or. ch
    end if
    if (addcb) call editrep_add_colorbar(w,w%anchor_view())

  end function draw_editrep_surface

  !> Draw the editrep window, special k-points class. Returns true if
  !> the scene needs rendering again. ttshown = the tooltip flag.
  module function draw_editrep_skpoints(w,ttshown) result(changed)
    use representations, only: hpkot_label, skpoints_shown
    use utils, only: iw_text, iw_tooltip, iw_checkbox, iw_coloredit, iw_dragfloat_real8,&
       iw_separatortext
    use systems, only: sys, sysc
    use tools_io, only: string
    use param, only: bohrtoa
    class(window), intent(inout), target :: w
    logical, intent(inout) :: ttshown
    logical :: changed

    logical :: ch, chpts
    integer :: i, np
    real*8 :: x0(3)
    logical, allocatable :: shown(:)
    character(len=12), allocatable :: lbl(:), dist(:)

    ! initialize
    changed = .false.
    call sysc(w%isys)%update_skpoints()

    !! the points
    ! each widget is evaluated into ch first: .or. is allowed to short-circuit,
    ! and a widget skipped because changed is already true is a widget not drawn
    call iw_separatortext("Points",w%editrep_sec(1))
    if (w%editrep_sec(1)%open) then
       associate(skp => sysc(w%isys)%skp, c => sys(w%isys)%c)
         if (.not.allocated(skp%lbl)) then
            call iw_text("No special k-points: " // skp%errmsg,danger=.true.)
         else
            call iw_text("Extended Bravais lattice: " // skp%ext // " (space group " // string(skp%spgnum) // ")")
            call iw_tooltip("The Bravais lattice of the crystal, extended with the relations between the &
               &lattice parameters that select the set of points and the band path (Hinuma et al., &
               &Comput. Mater. Sci. 128 (2017) 140)",ttshown)
            if (skp%issuper) &
               call iw_text("The crystal is a supercell: the points are those of its primitive cell",danger=.true.)

            ! the symmetry-equivalent points
            ch = iw_checkbox("Equivalent points",w%rep%skp%equiv,labelleft=.true.)
            call iw_tooltip("Draw every image of the points in the table by the symmetry operations of the &
               &crystal and time reversal that lies in the first Brillouin zone, with the label of its point",&
               ttshown)
            changed = changed .or. ch
            if (w%rep%skp%equiv) &
               call iw_text("(" // string(size(skp%ieq,1)) // " points)",sameline=.true.)

            ! the table of points (label, coordinates, |k| in 1/Å), and
            ! whether each is shown
            np = size(skp%lbl,1)
            call skpoints_shown(w%rep%skp%hide,skp%lbl,skp%xk,skp%xkeq,skp%ieq,shown)
            call iw_text("Points: " // string(count(shown)) // " of " // string(np) // " shown")
            allocate(lbl(np),dist(np))
            do i = 1, np
               lbl(i) = hpkot_label(skp%lbl(i))
               x0 = matmul(c%m_rx2rc,skp%xk(:,i)) / bohrtoa
               dist(i) = string(norm2(x0),'f',decimal=4)
            end do
            chpts = point_table(skp%xk,shown,.true.,"skpt","Draw this point (and its images)",&
               "special k-points",ttshown,lbl=lbl,extra=dist,extrahdr="|k| (1/Å)")

            ! the points hidden are those unchecked in the table
            if (chpts) then
               w%rep%skp%hide = pack(skp%lbl,.not.shown)
               changed = .true.
            end if
         end if
       end associate
    end if

    !! the spheres
    call iw_separatortext("Spheres",w%editrep_sec(2),hasmore=.true.)
    if (w%editrep_sec(2)%open) then
       ch = sphere_style_widgets(w%rep%skp%rad,w%rep%skp%rgb,w%rep%skp%alpha,.true.,w%isys,"skp",&
          "spheres at the special k-points",ttshown)
       changed = changed .or. ch
       if (w%editrep_sec(2)%more) then
          ch = sphere_border_widgets(w%rep%skp%border_size,w%rep%skp%border_rgb,.true.,w%isys,"skp",ttshown)
          changed = changed .or. ch
       end if
    end if

    !! the labels
    call iw_separatortext("Labels",w%editrep_sec(3))
    if (w%editrep_sec(3)%open) then
       ch = iw_checkbox("Show labels",w%rep%skp%showlabels,labelleft=.true.)
       call iw_tooltip("Write the name of each point next to its sphere",ttshown)
       changed = changed .or. ch

       ch = label_style_widgets(w%rep%skp%label_scale,w%rep%skp%label_const_size,w%rep%skp%label_rgb,&
          w%rep%skp%label_offset,"skp","spheres",ttshown)
       changed = changed .or. ch
    end if

  end function draw_editrep_skpoints

  !> Draw the editrep window, k-path class. Returns true if the scene
  !> needs rendering again. ttshown = the tooltip flag.
  module function draw_editrep_kpath(w,ttshown) result(changed)
    use representations, only: kpath_point, kpath_seed, kpath_insert, kpath_delete, kpath_move,&
       kpath_write, kpath_fmt_qe, kpath_fmt_vasp
    use utils, only: iw_text, iw_tooltip, iw_checkbox, iw_coloredit, iw_dragfloat_real8,&
       iw_separatortext, iw_table_column, iw_table_headers_row, iw_calcheight, frac_point_string,&
       iw_button, iw_close_button, iw_highlight_selectable, iw_inputtext, iw_combo_simple,&
       iw_intstepper
    use systems, only: sys, sysc
    use tools_io, only: string, uout, fopen_write, fclose
    use param, only: bohrtoa
    class(window), intent(inout), target :: w
    logical, intent(inout) :: ttshown
    logical :: changed

    logical :: ch, ldum, okwrite
    integer :: i, iview, idel, ihover, istat, ipos, lu, idum
    integer(c_int) :: flags
    integer :: lat(4), kpidx(2)
    real*8 :: x0(3), xc(3), u
    type(ImVec2) :: sz0
    type(kpath_point) :: pt
    character(kind=c_char,len=:), allocatable, target :: str1

    ! initialize
    changed = .false.
    iview = w%anchor_view()

    ! the result of a pending pick: a special k-point (its label and
    ! coordinates) or a reciprocal lattice point, added after the
    ! selected point (at the end if none is selected)
    if (w%editrep_pick_item > 0 .and. iview > 0) then
       call view_pick_result(iview,w%id,w%isys,w%editrep_pick,istat,xc,latidx=lat,kpidx=kpidx)
       if (istat == ipick_point) then
          pt = kpath_point()
          ipos = w%rep%kpath%npt + 1
          if (w%rep%kpath%isel >= 1 .and. w%rep%kpath%isel <= w%rep%kpath%npt) ipos = w%rep%kpath%isel + 1
          if (kpidx(1) > 0) then
             if (skp_point(w%isys,kpidx,pt%x,pt%lbl)) then
                call kpath_insert(w%rep%kpath,pt,ipos)
                changed = .true.
             end if
          elseif (lat(4) > 0) then
             pt%x = lat(1:3)
             call kpath_insert(w%rep%kpath,pt,ipos)
             changed = .true.
          end if
       end if
       if (istat /= ipick_pending) w%editrep_pick_item = 0
    end if

    !! the path
    ! each widget is evaluated into ch first: .or. is allowed to short-circuit,
    ! and a widget skipped because changed is already true is a widget not drawn
    call iw_separatortext("Path",w%editrep_sec(1))
    idel = 0
    ihover = 0
    if (w%editrep_sec(1)%open) then
       associate(kp => w%rep%kpath, c => sys(w%isys)%c, skp => sysc(w%isys)%skp)
         call iw_text("Points: " // string(kp%npt))
         ! no suggested path to start from
         if (kp%npt == 0 .and. .not.allocated(skp%lbl) .and. allocated(skp%errmsg)) &
            call iw_text("No special k-points: " // skp%errmsg,danger=.true.)
         flags = ImGuiTableFlags_None
         flags = ior(flags,ImGuiTableFlags_NoSavedSettings)
         flags = ior(flags,ImGuiTableFlags_RowBg)
         flags = ior(flags,ImGuiTableFlags_Borders)
         flags = ior(flags,ImGuiTableFlags_ScrollY)
         flags = ior(flags,ImGuiTableFlags_SizingFixedFit)
         str1 = "##kpathtable" // c_null_char
         sz0%x = 0
         sz0%y = iw_calcheight(min(kp%npt,8)+1,0,.false.)
         if (igBeginTable(c_loc(str1),5,flags,sz0,0._c_float)) then
            call iw_table_column("",id=0,flags=ImGuiTableColumnFlags_WidthFixed)
            call iw_table_column("Break",id=1,flags=ImGuiTableColumnFlags_WidthFixed)
            call iw_table_column("Label",id=2,flags=ImGuiTableColumnFlags_WidthFixed)
            call iw_table_column("hkl",id=3,flags=ImGuiTableColumnFlags_WidthStretch)
            call iw_table_column("|k| (1/Å)",id=4,flags=ImGuiTableColumnFlags_WidthFixed)
            call iw_table_headers_row(freezetop=.true.)

            do i = 1, kp%npt
               call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)

               ! delete button
               if (igTableSetColumnIndex(0)) then
                  call igAlignTextToFramePadding()
                  if (iw_close_button("##kpathdel" // string(i))) idel = i
                  call iw_tooltip("Remove this point from the path",ttshown)
               end if

               ! break checkbox (the first point has nothing before it)
               if (igTableSetColumnIndex(1)) then
                  if (i > 1) then
                     ch = iw_checkbox("##kpathbreak" // string(i),kp%pt(i)%break)
                     call iw_tooltip("The path jumps to this point: no arrow from the previous one",ttshown)
                     changed = changed .or. ch
                  end if
               end if

               ! label
               if (igTableSetColumnIndex(2)) then
                  ch = iw_inputtext("##kpathlbl" // string(i),bufsize=16,textf=kp%pt(i)%lbl,width=8)
                  call iw_tooltip("Label of this point (HPKOT notation, e.g. GAMMA, X_1)",ttshown)
                  changed = changed .or. ch
               end if

               ! coordinates, and the row-spanning selectable
               if (igTableSetColumnIndex(3)) then
                  call iw_text(frac_point_string(kp%pt(i)%x),alignframe=.true.)
                  if (iw_highlight_selectable("##kpathsel" // string(i),clicked=ch,selected=(i == kp%isel))) &
                     ihover = i
                  if (ch) then
                     ! the selected point is highlighted in the view (a
                     ! rebuild, not an edit of the object); clicking it
                     ! again unselects it (with the mouse: keyboard
                     ! navigation onto the row also reports a click)
                     if (i == kp%isel .and. igIsMouseReleased(ImGuiMouseButton_Left)) then
                        kp%isel = 0
                     else
                        kp%isel = i
                     end if
                     if (iview > 0) win(iview)%sc%forcebuildlists = .true.
                  end if
               end if

               ! distance to the origin
               if (igTableSetColumnIndex(4)) then
                  x0 = matmul(c%m_rx2rc,kp%pt(i)%x) / bohrtoa
                  call iw_text(string(norm2(x0),'f',decimal=4),alignframe=.true.)
               end if
            end do
            call igEndTable()
         end if

         ! add a point by picking it in the view
         if (iw_button("Add Point",disabled=(w%editrep_pick_item > 0 .or. iview == 0))) then
            w%editrep_pick_item = 1
            call w%editrep_pick%arm()
            call win(iview)%viewmode_set_forced(vm_pick_atom,"Click a special k-point or a lattice point",&
               w%id,latonly=.true.,kspace=.true.)
         end if
         call iw_tooltip("Add a point to the path, after the selected point (at the end if none is &
            &selected): click a special k-point or a reciprocal lattice point in the view",ttshown)

         ! move the selected point
         if (iw_button("Move Up",sameline=.true.,disabled=(kp%isel <= 1 .or. kp%isel > kp%npt))) then
            call kpath_move(kp,kp%isel,kp%isel-1)
            changed = .true.
         end if
         call iw_tooltip("Move the selected point one place up the path",ttshown)
         if (iw_button("Move Down",sameline=.true.,disabled=(kp%isel < 1 .or. kp%isel >= kp%npt))) then
            call kpath_move(kp,kp%isel,kp%isel+1)
            changed = .true.
         end if
         call iw_tooltip("Move the selected point one place down the path",ttshown)

         ! the suggested path again
         if (iw_button("Reset to Suggested Path",sameline=.true.)) then
            call kpath_seed(kp,w%isys)
            changed = .true.
         end if
         call iw_tooltip("Replace the path with the band path suggested for this crystal (Hinuma et al.)",ttshown)
       end associate
    end if

    ! process a deletion (the rows have moved under the mouse)
    if (idel > 0) then
       call kpath_delete(w%rep%kpath,idel)
       ihover = 0
       changed = .true.
    end if

    ! the point under the mouse in the table is highlighted in the view
    ! (a rebuild, not an edit of the object)
    if (ihover /= w%rep%kpath%ihover) then
       w%rep%kpath%ihover = ihover
       if (iview > 0) win(iview)%sc%forcebuildlists = .true.
    end if

    !! the style (bohr^-1 stored, 1/Å shown, in steps fit for the reciprocal cell)
    call iw_separatortext("Style",w%editrep_sec(2))
    if (w%editrep_sec(2)%open) then
       u = recip_unit(w%isys)
       associate(kp => w%rep%kpath)
         call iw_text("Radius (1/Å)",alignframe=.true.)
         ch = iw_dragfloat_real8("##kpathrad",x1=kp%rad,speed=2d-3*u,min=0d0,max=5d0*u,&
            scale=1d0/bohrtoa,decimal=5,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
         call iw_tooltip("Radius of the shaft of the path arrows; the arrowheads scale with it",ttshown)
         changed = changed .or. ch

         call iw_text("Color",alignframe=.true.,gap=.true.)
         ch = iw_coloredit("##kpathcolor",rgb=kp%rgb,sameline=.true.)
         call iw_tooltip("Color of the path arrows and points",ttshown)
         changed = changed .or. ch

         ch = iw_checkbox("Points",kp%showpts,labelleft=.true.)
         call iw_tooltip("Draw a sphere at each point of the path",ttshown)
         changed = changed .or. ch
         if (kp%showpts) then
            call iw_text("Point radius (1/Å)",alignframe=.true.,gap=.true.)
            ch = iw_dragfloat_real8("##kpathptrad",x1=kp%ptrad,speed=2d-3*u,min=0d0,max=5d0*u,&
               scale=1d0/bohrtoa,decimal=5,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
            call iw_tooltip("Radius of the spheres at the points",ttshown)
            changed = changed .or. ch
         end if

         ch = iw_checkbox("Labels",kp%showlabels,labelleft=.true.)
         call iw_tooltip("Write the label of each point next to it",ttshown)
         changed = changed .or. ch
         if (kp%showlabels) then
            ch = label_style_widgets(kp%label_scale,kp%label_const_size,kp%label_rgb,kp%label_offset,&
               "kpath","points",ttshown)
            changed = changed .or. ch
         end if
       end associate
    end if

    !! the export
    call iw_separatortext("Export",w%editrep_sec(3))
    if (w%editrep_sec(3)%open) then
       associate(kp => w%rep%kpath)
         call iw_text("Format",alignframe=.true.)
         call iw_combo_simple("##kpathfmt","Text table" // c_null_char // "Quantum ESPRESSO (crystal_b)" //&
            c_null_char // "VASP (line mode)" // c_null_char,kp%fmt,sameline=.true.)
         call iw_tooltip("Format of the exported path: a table of labels and coordinates; the K_POINTS &
            &crystal_b card of a Quantum ESPRESSO band structure calculation; or a VASP KPOINTS file &
            &in line mode. Coordinates are in the reciprocal basis of this cell",ttshown)
         if (kp%fmt == kpath_fmt_qe .or. kp%fmt == kpath_fmt_vasp) then
            call iw_text("Points per segment",alignframe=.true.,gap=.true.)
            ldum = iw_intstepper("##kpathnseg",kp%nseg,minval=1,maxval=1000,sameline=.true.)
            call iw_tooltip("Number of k-points along each segment of the path",ttshown)
         end if

         ! something to write: points, or segments in the VASP format
         okwrite = (kp%npt > 0)
         if (kp%fmt == kpath_fmt_vasp .and. kp%npt > 1) then
            okwrite = any(.not.kp%pt(2:kp%npt)%break)
         elseif (kp%fmt == kpath_fmt_vasp) then
            okwrite = .false.
         end if
         if (iw_button("Write to Output",disabled=.not.okwrite)) then
            call kpath_write(kp,w%isys,uout)
            ldum = read_output_uout(.true.,"[K-path export]")
         end if
         call iw_tooltip("Write the path in the chosen format to the Output console",ttshown)
         if (iw_button("Write to File...",sameline=.true.,disabled=.not.okwrite)) then
            if (.not.allocated(w%oktext)) w%oktext = "kpath.txt"
            idum = stack_create_window(wintype_dialog,.true.,wpurp_dialog_savetextfile,idparent=w%id,orraise=-1,&
               dialog_title="Export K-Path",dialog_filter="Text (*.txt) {.txt}")
         end if
         call iw_tooltip("Write the path in the chosen format to a file",ttshown)
       end associate
    end if

    ! the file chosen with Write to File: write the path
    if (w%oktext_set) then
       w%oktext_set = .false.
       w%errmsg = ""
       lu = fopen_write(w%oktext,errstop=.false.)
       if (lu < 0) then
          w%errmsg = "Could not open file: " // trim(w%oktext)
       else
          call kpath_write(w%rep%kpath,w%isys,lu)
          call fclose(lu)
          call okfile_save_dir(w%oktext)
       end if
    end if
    if (len_trim(w%errmsg) > 0) call iw_text(w%errmsg,danger=.true.,wrap=.true.)

  end function draw_editrep_kpath

  !> Draw the editrep window, legend class. Returns true if the scene
  !> needs rendering again. ttshown = the tooltip flag.
  module function draw_editrep_legend(w,ttshown) result(changed)
    use utils, only: iw_text, iw_tooltip, iw_checkbox, iw_coloredit, iw_dragfloat_real8,&
       iw_combo_simple, iw_table_column, iw_table_headers_row, iw_inputtext, iw_calcwidth,&
       iw_calcheight, iw_separatortext
    use systems, only: sys
    use shapes, only: legend_label_len
    use representations, only: legcorner_combostr
    use tools_io, only: string
    class(window), intent(inout), target :: w
    logical, intent(inout) :: ttshown
    logical :: changed

    logical :: ch
    real(c_float) :: rgba(4)
    character(kind=c_char,len=:), allocatable, target :: str1
    integer(c_int) :: flags
    integer :: is, ncol
    type(ImVec2) :: sz

    ! initialize
    changed = .false.

    ! each widget is evaluated into ch first: .or. is allowed to short-circuit,
    ! and a widget skipped because changed is already true is a widget not drawn
    call iw_separatortext("Placement",w%editrep_sec(1))
    if (w%editrep_sec(1)%open) then
       call iw_text("Corner",alignframe=.true.)
       call iw_combo_simple("##legendcorner",legcorner_combostr,w%rep%legend%corner,changed=ch,sameline=.true.)
       call iw_tooltip("Corner of the view where the legend is drawn",ttshown)
       changed = changed .or. ch

       call iw_text("Size",alignframe=.true.,gap=.true.)
       ch = iw_dragfloat_real8("##legendsize",x1=w%rep%legend%scale,speed=0.01d0,&
          min=0.2d0,max=5d0,decimal=2,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
       call iw_tooltip("Size of the legend (1 = default)",ttshown)
       changed = changed .or. ch
    end if

    ! the species rows: whether they are shown, and their text
    call iw_separatortext("Species",w%editrep_sec(2))
    if (w%rep%legend%nspc == sys(w%isys)%c%nspc .and. allocated(w%rep%legend%shown) .and.&
       w%editrep_sec(2)%open) then
       flags = ImGuiTableFlags_None
       flags = ior(flags,ImGuiTableFlags_NoSavedSettings)
       flags = ior(flags,ImGuiTableFlags_RowBg)
       flags = ior(flags,ImGuiTableFlags_Borders)
       flags = ior(flags,ImGuiTableFlags_SizingFixedFit)
       flags = ior(flags,ImGuiTableFlags_ScrollY)
       str1 = "##tablelegendspecies" // c_null_char
       sz%x = iw_calcwidth(30,3)
       sz%y = iw_calcheight(min(8,w%rep%legend%nspc+1),0,.false.)
       if (igBeginTable(c_loc(str1),3,flags,sz,0._c_float)) then
          ncol = -1
          call iw_table_column("Species",icol=ncol,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_column("Show",icol=ncol,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_column("Text",icol=ncol,flags=ImGuiTableColumnFlags_WidthStretch)
          call iw_table_headers_row(freezetop=.true.,autofit=.true.)

          do is = 1, w%rep%legend%nspc
             call igTableNextRow(ImGuiTableRowFlags_None, 0._c_float)

             ! species
             if (igTableSetColumnIndex(0_c_int)) &
                call iw_text(trim(sys(w%isys)%c%spc(is)%name),alignframe=.true.)

             ! shown
             if (igTableSetColumnIndex(1_c_int)) then
                ch = iw_checkbox("##legendtableshown" // string(is),w%rep%legend%shown(is))
                call iw_tooltip("Show this species in the legend",ttshown)
                changed = changed .or. ch
             end if

             ! text
             if (igTableSetColumnIndex(2_c_int)) then
                ch = iw_inputtext("##legendtabletext" // string(is),bufsize=legend_label_len,&
                   textf=w%rep%legend%label(is),width=15)
                call iw_tooltip("Text for this species in the legend",ttshown)
                changed = changed .or. ch
             end if
          end do
          call igEndTable()
       end if
    end if

    call iw_separatortext("Colors",w%editrep_sec(3))
    if (w%editrep_sec(3)%open) then
       call iw_text("Text",alignframe=.true.)
       ch = iw_coloredit("##legendtextcolor",rgb=w%rep%legend%textrgb,sameline=.true.)
       call iw_tooltip("Color of the legend text",ttshown)
       changed = changed .or. ch

       rgba = (/w%rep%legend%bgrgb,w%rep%legend%bgalpha/)
       call iw_text("Background",alignframe=.true.,gap=.true.)
       ch = iw_coloredit("##legendbgcolor",rgba=rgba,sameline=.true.)
       call iw_tooltip("Color and opacity of the background of the legend box",ttshown)
       if (ch) then
          w%rep%legend%bgrgb = rgba(1:3)
          w%rep%legend%bgalpha = rgba(4)
          changed = .true.
       end if

       ch = iw_checkbox("Border##legendborder",w%rep%legend%border,labelleft=.true.)
       call iw_tooltip("Draw the border of the legend box",ttshown)
       changed = changed .or. ch
       if (w%rep%legend%border) then
          call iw_text("Border color",alignframe=.true.,gap=.true.)
          ch = iw_coloredit("##legendbordercolor",rgb=w%rep%legend%borderrgb,sameline=.true.)
          call iw_tooltip("Color of the border of the legend box",ttshown)
          changed = changed .or. ch
       end if
    end if

  end function draw_editrep_legend

  !> Draw the editor of a guest system object (another system drawn
  !> in the view): which system, its placement, and its look. Return
  !> true if the object changed.
  module function draw_editrep_guest(w,ttshown) result(changed)
    use utils, only: iw_text, iw_tooltip, iw_checkbox, iw_coloredit, iw_dragfloat_real8,&
       iw_dragfloat_realc, iw_combo_simple, iw_button, iw_separatortext, iw_periodicity_widget
    use systems, only: sys, sysc, nsys, sys_ready, ok_system
    use tools_io, only: string
    use param, only: bohrtoa, eye
    class(window), intent(inout), target :: w
    logical, intent(inout) :: ttshown
    logical :: changed

    logical :: ch, gok, paired, placed
    integer :: j, nl, ival, ibase
    integer, allocatable :: ilist(:)
    character(len=:), allocatable :: str

    ! initialize
    changed = .false.
    gok = w%rep%guest_ok()

    ! each widget is evaluated into ch first: .or. is allowed to short-circuit,
    ! and a widget skipped because changed is already true is a widget not drawn
    call iw_separatortext("Guest",w%editrep_sec(1))
    if (w%editrep_sec(1)%open) then
       ! the other systems that are ready (and none, if the guest is gone)
       allocate(ilist(nsys))
       nl = 0
       ibase = 0
       ival = 0
       str = ""
       if (.not.gok) then
          str = "(none)" // c_null_char
          ibase = 1
       end if
       do j = 1, nsys
          if (j == w%isys .or. .not.ok_system(j,sys_ready)) cycle
          nl = nl + 1
          ilist(nl) = j
          str = str // "(" // string(j) // ") " // trim(sysc(j)%seed%name) // c_null_char
          if (gok .and. j == w%rep%id) ival = ibase + nl - 1
       end do
       if (nl == 0) then
          call iw_text("The system drawn here was closed, and there is no other system to draw",&
             danger=.true.,wrap=.true.)
       else
          call iw_text("Guest system",alignframe=.true.)
          call iw_combo_simple("##guestsystem",str,ival,sameline=.true.,changed=ch)
          call iw_tooltip("The system drawn in this view. Choosing another one places it in its&
             & own coordinates",ttshown)
          if (ch) then
             j = ival - ibase + 1
             if (j >= 1 .and. j <= nl) then
                call w%rep%guest_set_system(ilist(j))
                gok = w%rep%guest_ok()
                changed = .true.
             end if
          end if
          if (.not.gok) call iw_text("The system drawn here was closed: choose another",danger=.true.)
       end if

       if (gok) then
          ! how the guest is placed
          paired = w%rep%guest_paired(w%isys)
          call iw_text("Placement:")
          if (allocated(w%rep%guest%placed)) then
             str = w%rep%guest%placed
          else
             str = "own coordinates"
          end if
          if (any(w%rep%guest%trans /= 0d0) .and. .not.allocated(w%rep%guest%placed)) str = str // ", translated"
          call iw_text(str,sameline=.true.)
          call iw_tooltip("How the guest is placed in the view: in its own Cartesian coordinates,&
             & or rotated and moved onto this system by the Compare Structures window",ttshown)
          if (allocated(w%rep%guest%pairs) .and. .not.paired) &
             call iw_text("The atoms matched by the fit no longer apply: one of the structures changed. The guest&
             & is drawn in its own cells",disabled=.true.,wrap=.true.)

          call iw_text("Translation (Å)",alignframe=.true.)
          ch = iw_dragfloat_real8("##guesttrans",x3=w%rep%guest%trans,speed=0.01d0,scale=bohrtoa,&
             decimal=3,sameline=.true.)
          call iw_tooltip("Move the guest by this vector, in Cartesian coordinates, after it is&
             & rotated",ttshown)
          changed = changed .or. ch

          placed = allocated(w%rep%guest%placed) .or. allocated(w%rep%guest%pairs) .or.&
             any(w%rep%guest%rot /= eye) .or. any(w%rep%guest%trans /= 0d0)
          if (iw_button("Clear Placement##guestclear",disabled=.not.placed)) then
             call w%rep%guest_set_system(w%rep%id)
             changed = .true.
             paired = .false.
          end if
          call iw_tooltip("Draw the guest in its own coordinates, without the rotation, the&
             & translation and the matched atoms of the fit",ttshown)

          ! the cells of a crystal drawn in its own cells
          if (.not.sys(w%rep%id)%c%ismolecule .and. .not.paired) then
             ch = iw_periodicity_widget(w%rep%guest%disp%ncell,ttshown)
             changed = changed .or. ch
          end if
       end if
    end if

    ! the look of the guest
    call iw_separatortext("Style",w%editrep_sec(2))
    if (w%editrep_sec(2)%open) then
       ch = iw_checkbox("Atoms##guestatoms",w%rep%guest%atoms,labelleft=.true.)
       call iw_tooltip("Draw the atoms of the guest",ttshown)
       changed = changed .or. ch
       ch = iw_checkbox("Bonds##guestbonds",w%rep%guest%bonds,labelleft=.true.,gap=.true.)
       call iw_tooltip("Draw the bonds of the guest",ttshown)
       changed = changed .or. ch
       ch = iw_checkbox("Hide hydrogens##guesthideh",w%rep%guest%hideh,labelleft=.true.,gap=.true.)
       call iw_tooltip("Do not draw the hydrogen atoms of the guest",ttshown)
       changed = changed .or. ch

       call iw_text("Color",alignframe=.true.)
       ch = iw_coloredit("##guestrgb",rgb=w%rep%guest%rgb,sameline=.true.)
       call iw_tooltip("Color mixed with the colors of the atoms and bonds of the guest",ttshown)
       changed = changed .or. ch
       call iw_text("Mix",alignframe=.true.,gap=.true.)
       ch = iw_dragfloat_realc("##guestmix",x1=w%rep%guest%mix,speed=0.01_c_float,min=0._c_float,&
          max=1._c_float,decimal=2,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
       call iw_tooltip("How much of the color is mixed in (0 = the colors of the guest, 1 = this&
          & color only)",ttshown)
       changed = changed .or. ch
       call iw_text("Opacity",alignframe=.true.,gap=.true.)
       ch = iw_dragfloat_realc("##guestalpha",x1=w%rep%guest%alpha,speed=0.01_c_float,min=0._c_float,&
          max=1._c_float,decimal=2,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
       call iw_tooltip("Opacity of the atoms of the guest (1 = opaque). The bonds are always&
          & opaque",ttshown)
       changed = changed .or. ch

       call iw_text("Atom radii",alignframe=.true.)
       ch = iw_dragfloat_real8("##guestradscale",x1=w%rep%guest%radscale,speed=0.01d0,min=0d0,&
          max=5d0,decimal=2,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
       call iw_tooltip("Scale of the radii of the atoms of the guest (1 = as in their style)",ttshown)
       changed = changed .or. ch
       call iw_text("Bond radii",alignframe=.true.,gap=.true.)
       ch = iw_dragfloat_real8("##guestbondscale",x1=w%rep%guest%bondscale,speed=0.01d0,min=0d0,&
          max=5d0,decimal=2,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
       call iw_tooltip("Scale of the radii of the bonds of the guest (1 = as in their style)",ttshown)
       changed = changed .or. ch
    end if

  end function draw_editrep_guest

  !> Draw the editrep window, scale bar class. Returns true if the
  !> scene needs rebuilding.
  module function draw_editrep_scalebar(w,ttshown) result(changed)
    use utils, only: iw_text, iw_tooltip, iw_coloredit, iw_dragfloat_real8, iw_combo_simple,&
       iw_checkbox, iw_radiobutton, iw_inputtext, iw_button, iw_separatortext
    use representations, only: scaleunit_combostr, scaleunit_tobohr, scalepos_combostr,&
       scalepos_custom, scalebar_text_len, planarheads_none, planarheads_both
    class(window), intent(inout), target :: w
    logical, intent(inout) :: ttshown
    logical :: changed

    logical :: ch
    integer :: iview, iheads, iunit0, istat
    real*8 :: pxs, wpx

    ! initialize
    changed = .false.
    pxs = 0d0
    iview = w%anchor_view()
    if (iview > 0) pxs = view_ndc_per_pixel(iview)

    ! handle a pending pick of the custom position, commanded to the
    ! parent view: a click (on an atom or on empty space) sets the
    ! center of the bar. The pick is dropped if the view is gone, and
    ! cancelled if the placement was changed while it was out.
    if (w%editrep_pick_item > 0) then
       if (iview == 0) then
          w%editrep_pick_item = 0
       elseif (w%rep%scalebar%corner /= scalepos_custom) then
          call win(iview)%viewmode_release_forced(w%id)
          w%editrep_pick_item = 0
       else
          call view_pick_winfrac(iview,w%id,istat,w%rep%scalebar%winpos)
          if (istat == ipick_point) changed = .true.
          if (istat /= ipick_pending) w%editrep_pick_item = 0
       end if
    end if

    ! each widget is evaluated into ch first: .or. is allowed to short-circuit,
    ! and a widget skipped because changed is already true is a widget not drawn
    call iw_separatortext("Bar",w%editrep_sec(1))
    if (w%editrep_sec(1)%open) then
       call iw_text("Length",alignframe=.true.)
       ch = iw_dragfloat_real8("##scalebarvalue",x1=w%rep%scalebar%value,speed=0.01d0,&
          min=1d-3,max=1d6,decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
       call iw_tooltip("Length of the bar in the scene. In the perspective projection, the length &
          &is exact at the depth of the center of the scene",ttshown)
       changed = changed .or. ch

       ! a new unit keeps the length of the bar: the number is converted
       iunit0 = w%rep%scalebar%unit
       call iw_text("Unit",alignframe=.true.,gap=.true.)
       call iw_combo_simple("##scalebarunit",scaleunit_combostr,w%rep%scalebar%unit,changed=ch,&
          sameline=.true.)
       call iw_tooltip("Unit of the length of the bar",ttshown)
       if (ch) then
          w%rep%scalebar%value = w%rep%scalebar%value * scaleunit_tobohr(iunit0) /&
             scaleunit_tobohr(w%rep%scalebar%unit)
          changed = .true.
       end if

       iheads = merge(1,0,w%rep%scalebar%heads /= planarheads_none)
       call iw_text("Ends",alignframe=.true.)
       call iw_combo_simple("##scalebarheads","Plain" // c_null_char // "Arrows" // c_null_char,&
          iheads,changed=ch,sameline=.true.)
       call iw_tooltip("Ends of the bar: plain, or with arrowheads at both ends",ttshown)
       if (ch) then
          w%rep%scalebar%heads = merge(planarheads_both,planarheads_none,iheads == 1)
          changed = .true.
       end if

       if (pxs > 0d0) then
          wpx = w%rep%scalebar%width / pxs
          call iw_text("Width (px)",alignframe=.true.,gap=.true.)
          ch = iw_dragfloat_real8("##scalebarwidth",x1=wpx,speed=0.1d0,min=0.5d0,max=100d0,&
             decimal=1,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
          call iw_tooltip("Width of the line of the bar, in pixels of the view",ttshown)
          if (ch) then
             w%rep%scalebar%width = wpx * pxs
             changed = .true.
          end if
       end if

       call iw_text("Color",alignframe=.true.,gap=.true.)
       ch = iw_coloredit("##scalebarrgb",rgb=w%rep%scalebar%rgb,sameline=.true.)
       call iw_tooltip("Color of the bar",ttshown)
       changed = changed .or. ch
    end if

    call iw_separatortext("Placement",w%editrep_sec(2))
    if (w%editrep_sec(2)%open) then
       call iw_text("Position",alignframe=.true.)
       call iw_combo_simple("##scalebarcorner",scalepos_combostr,w%rep%scalebar%corner,changed=ch,&
          sameline=.true.)
       call iw_tooltip("Where the scale bar is drawn: in a corner of the view, or with the center &
          &of the bar at a custom position",ttshown)
       changed = changed .or. ch
       if (iview > 0) then
          if (iw_button("Pick##scalebarpick",sameline=.true.,disabled=(w%editrep_pick_item > 0))) then
             ! the pick sets a custom position: switch to it now, so that
             ! choosing a corner while the pick is out cancels it
             w%rep%scalebar%corner = scalepos_custom
             changed = .true.
             w%editrep_pick_item = 1
             call win(iview)%viewmode_set_forced(vm_pick_atom,"Pick the position of the scale bar",w%id,&
                acceptempty=.true.)
          end if
          call iw_tooltip("Click, then pick the position of the center of the bar in the view window",ttshown)
       end if
       if (w%rep%scalebar%corner == scalepos_custom) then
          call iw_text("Center",alignframe=.true.)
          ch = iw_dragfloat_real8("##scalebarwinpos",x2=w%rep%scalebar%winpos,&
             speed=0.005d0,min=0d0,max=1d0,decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
          call iw_tooltip("Position of the center of the bar in the view, as fractions of the window &
             &size from the left and bottom borders",ttshown)
          changed = changed .or. ch
       end if
    end if

    call iw_separatortext("Text",w%editrep_sec(3))
    if (w%editrep_sec(3)%open) then
       ch = iw_checkbox("Show text##scalebarshowtext",w%rep%scalebar%showtext,labelleft=.true.)
       call iw_tooltip("Draw a text over the bar",ttshown)
       changed = changed .or. ch
       if (w%rep%scalebar%showtext) then
          call iw_text("Text",alignframe=.true.,gap=.true.)
          ch = iw_radiobutton("Length##scalebarlentext",bool=w%rep%scalebar%customtext,boolval=.false.,&
             sameline=.true.)
          call iw_tooltip("The text is the length of the bar and its unit",ttshown)
          changed = changed .or. ch
          ch = iw_radiobutton("Custom##scalebarcustomtext",bool=w%rep%scalebar%customtext,boolval=.true.,&
             sameline=.true.)
          call iw_tooltip("The text is a message of your choice",ttshown)
          changed = changed .or. ch
          if (w%rep%scalebar%customtext) then
             ch = iw_inputtext("##scalebartext",bufsize=scalebar_text_len,textf=w%rep%scalebar%text,width=25,&
                sameline=.true.)
             call iw_tooltip("Text over the bar",ttshown)
             changed = changed .or. ch
          end if
          call iw_text("Size",alignframe=.true.)
          ch = iw_dragfloat_real8("##scalebarsize",x1=w%rep%scalebar%scale,speed=0.01d0,&
             min=0.2d0,max=5d0,decimal=2,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
          call iw_tooltip("Size of the text (1 = default)",ttshown)
          changed = changed .or. ch
          call iw_text("Color",alignframe=.true.,gap=.true.)
          ch = iw_coloredit("##scalebartextrgb",rgb=w%rep%scalebar%textrgb,sameline=.true.)
          call iw_tooltip("Color of the text",ttshown)
          changed = changed .or. ch
       end if
    end if

  end function draw_editrep_scalebar

  !> Draw the editrep window, color bar class. Returns true if the
  !> scene needs rebuilding.
  module function draw_editrep_colorbar(w,ttshown) result(changed)
    use utils, only: iw_text, iw_tooltip, iw_coloredit, iw_dragfloat_real8, iw_combo_simple,&
       iw_checkbox, iw_radiobutton, iw_inputtext, iw_button, iw_inputint, iw_separatortext
    use representations, only: scalepos_combostr, scalepos_custom, colorbar_text_len,&
       colorbar_nticks_max, reptype_isosurface, iso_slot_hascolors, colorbar_rep,&
       iso_slot_index, reptype_atoms, colorbar_hascolors, colorbar_source, colorbar_candidate
    use tools_io, only: string
    class(window), intent(inout), target :: w
    logical, intent(inout) :: ttshown
    logical :: changed

    logical :: ch, isiso
    integer :: iview, istat, i, n, irep, isel
    integer(c_int) :: nticks
    integer*8, allocatable :: uids(:)
    real*8 :: pxs, wpx
    character(len=:,kind=c_char), allocatable :: stropt

    ! initialize
    changed = .false.
    pxs = 0d0
    iview = w%anchor_view()
    if (iview > 0) pxs = view_ndc_per_pixel(iview)

    ! handle a pending pick of the custom position, as in the scale bar
    if (w%editrep_pick_item > 0) then
       if (iview == 0) then
          w%editrep_pick_item = 0
       elseif (w%rep%colorbar%corner /= scalepos_custom) then
          call win(iview)%viewmode_release_forced(w%id)
          w%editrep_pick_item = 0
       else
          call view_pick_winfrac(iview,w%id,istat,w%rep%colorbar%winpos)
          if (istat == ipick_point) changed = .true.
          if (istat /= ipick_pending) w%editrep_pick_item = 0
       end if
    end if

    ! the object whose colors are shown (and the isosurface, in an
    ! isosurface object)
    call iw_separatortext("Source",w%editrep_sec(1))
    if (iview > 0 .and. w%editrep_sec(1)%open) then
       associate(sc => win(iview)%sc)
         ! the isosurface objects of the scene, and the atoms objects
         ! colored by a property and the basin surfaces colored by a
         ! field or an expression, by unique identifier
         allocate(uids(sc%nrep))
         stropt = "Automatic" // c_null_char
         n = 0
         isel = 0
         do i = 1, sc%nrep
            if (.not.sc%rep(i)%isinit) cycle
            if (.not.colorbar_source(sc%rep(i))) cycle
            if (.not.colorbar_candidate(sc%rep(i)) .and. sc%rep(i)%uid /= w%rep%colorbar%srcuid) cycle
            n = n + 1
            uids(n) = sc%rep(i)%uid
            stropt = stropt // trim(sc%rep(i)%name) // c_null_char
            if (uids(n) == w%rep%colorbar%srcuid) isel = n
         end do
         ! the chosen object is gone: show and store the automatic choice
         ! (an undo of the deletion brings back the link with the object)
         if (isel == 0 .and. w%rep%colorbar%srcuid > 0) then
            w%rep%colorbar%srcuid = 0
            w%rep%colorbar%slotuid = 0
         end if
         call iw_text("Object",alignframe=.true.)
         call iw_combo_simple("##colorbarobject",stropt,isel,changed=ch,sameline=.true.)
         call iw_tooltip("Object whose colors are shown: an isosurface object, an atoms object &
            &colored by an atomic property, or a basin surface colored by a field or an expression. &
            &Automatic: the first shown isosurface object with an isosurface colored by a field or &
            &an expression, else the first shown atoms object colored by a property, else the first &
            &shown basin surface colored by a field or an expression",ttshown)
         if (ch) then
            w%rep%colorbar%srcuid = 0
            if (isel > 0) w%rep%colorbar%srcuid = uids(isel)
            w%rep%colorbar%slotuid = 0
            changed = .true.
         end if

         ! the isosurface of the chosen object
         irep = colorbar_rep(w%rep%colorbar,sc%rep,sc%nrep)
         isiso = .false.
         if (irep > 0) isiso = (sc%rep(irep)%type == reptype_isosurface)
         if (isel > 0 .and. isiso) then
            associate(ri => sc%rep(irep))
              stropt = "First colored" // c_null_char
              do i = 1, ri%iso%niso
                 stropt = stropt // string(i) // ": " // string(ri%iso%slot(i)%isoval,'e',decimal=3)
                 if (.not.iso_slot_hascolors(ri%iso%slot(i),ri%id)) stropt = stropt // " (not colored)"
                 stropt = stropt // c_null_char
              end do
              isel = iso_slot_index(ri%iso,w%rep%colorbar%slotuid)
              call iw_text("Isovalue",alignframe=.true.)
              call iw_combo_simple("##colorbarslot",stropt,isel,changed=ch,sameline=.true.)
              call iw_tooltip("Isosurface of the object whose colors are shown",ttshown)
              if (ch) then
                 w%rep%colorbar%slotuid = 0
                 if (isel > 0) w%rep%colorbar%slotuid = ri%iso%slot(isel)%uid
                 changed = .true.
              end if
            end associate
         end if

         ! why nothing is drawn
         if (irep == 0) then
            call iw_text("No shown object colored by a field, an expression or a property",&
               danger=.true.,wrap=.true.)
         elseif (.not.colorbar_hascolors(w%rep%colorbar,sc%rep(irep))) then
            if (sc%rep(irep)%type /= reptype_atoms) then
               call iw_text("Hidden, or not colored by a field or an expression",danger=.true.)
            else
               call iw_text("Hidden, or not colored by a calculated property",danger=.true.)
            end if
         end if
       end associate
    end if

    ! each widget is evaluated into ch first: .or. is allowed to short-circuit,
    ! and a widget skipped because changed is already true is a widget not drawn
    call iw_separatortext("Placement",w%editrep_sec(2))
    if (w%editrep_sec(2)%open) then
       call iw_text("Position",alignframe=.true.)
       call iw_combo_simple("##colorbarcorner",scalepos_combostr,w%rep%colorbar%corner,changed=ch,&
          sameline=.true.)
       call iw_tooltip("Where the color bar is drawn: in a corner of the view, or with the center &
          &of the strip at a custom position",ttshown)
       changed = changed .or. ch
       if (iview > 0) then
          if (iw_button("Pick##colorbarpick",sameline=.true.,disabled=(w%editrep_pick_item > 0))) then
             ! the pick sets a custom position: switch to it now, so that
             ! choosing a corner while the pick is out cancels it
             w%rep%colorbar%corner = scalepos_custom
             changed = .true.
             w%editrep_pick_item = 1
             call win(iview)%viewmode_set_forced(vm_pick_atom,"Pick the position of the color bar",w%id,&
                acceptempty=.true.)
          end if
          call iw_tooltip("Click, then pick the position of the center of the strip in the view window",ttshown)
       end if
       if (w%rep%colorbar%corner == scalepos_custom) then
          call iw_text("Center",alignframe=.true.)
          ch = iw_dragfloat_real8("##colorbarwinpos",x2=w%rep%colorbar%winpos,&
             speed=0.005d0,min=0d0,max=1d0,decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
          call iw_tooltip("Position of the center of the strip in the view, as fractions of the window &
             &size from the left and bottom borders",ttshown)
          changed = changed .or. ch
       end if
       call iw_text("Orientation",alignframe=.true.)
       ch = iw_radiobutton("Vertical##colorbarvert",bool=w%rep%colorbar%vertical,boolval=.true.,sameline=.true.)
       call iw_tooltip("Vertical strip, low values at the bottom and the tick values on the right",ttshown)
       changed = changed .or. ch
       ch = iw_radiobutton("Horizontal##colorbarhorz",bool=w%rep%colorbar%vertical,boolval=.false.,&
          sameline=.true.)
       call iw_tooltip("Horizontal strip, low values on the left and the tick values below",ttshown)
       changed = changed .or. ch
    end if

    call iw_separatortext("Strip",w%editrep_sec(3))
    if (w%editrep_sec(3)%open) then
       call iw_text("Length",alignframe=.true.)
       ch = iw_dragfloat_real8("##colorbarlength",x1=w%rep%colorbar%length,speed=0.005d0,&
          min=0.05d0,max=1d0,decimal=2,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
       call iw_tooltip("Length of the strip, as a fraction of the height (vertical) or the width &
          &(horizontal) of the view",ttshown)
       changed = changed .or. ch
       if (pxs > 0d0) then
          wpx = w%rep%colorbar%thick / pxs
          call iw_text("Thickness (px)",alignframe=.true.,gap=.true.)
          ch = iw_dragfloat_real8("##colorbarthick",x1=wpx,speed=0.1d0,min=1d0,max=200d0,&
             decimal=1,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
          call iw_tooltip("Thickness of the strip, in pixels of the view",ttshown)
          if (ch) then
             w%rep%colorbar%thick = wpx * pxs
             changed = .true.
          end if
       end if
       ch = iw_checkbox("Border and ticks##colorbarborder",w%rep%colorbar%border,labelleft=.true.)
       call iw_tooltip("Draw a border around the strip and a mark at each tick value",ttshown)
       changed = changed .or. ch
       if (w%rep%colorbar%border) then
          call iw_text("Color",alignframe=.true.,gap=.true.)
          ch = iw_coloredit("##colorbarborderrgb",rgb=w%rep%colorbar%borderrgb,sameline=.true.)
          call iw_tooltip("Color of the border and the tick marks",ttshown)
          changed = changed .or. ch
       end if
       nticks = int(w%rep%colorbar%nticks,c_int)
       call iw_text("Tick values",alignframe=.true.)
       ch = iw_inputint("##colorbarnticks",nticks,width=8,sameline=.true.)
       call iw_tooltip("Number of tick values, evenly spaced along the strip with the two ends",ttshown)
       if (ch) then
          w%rep%colorbar%nticks = max(min(int(nticks),colorbar_nticks_max),2)
          changed = .true.
       end if
    end if

    call iw_separatortext("Text",w%editrep_sec(4))
    if (w%editrep_sec(4)%open) then
       call iw_text("Size",alignframe=.true.)
       ch = iw_dragfloat_real8("##colorbarsize",x1=w%rep%colorbar%scale,speed=0.01d0,&
          min=0.2d0,max=5d0,decimal=2,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
       call iw_tooltip("Size of the tick values and the title (1 = default)",ttshown)
       changed = changed .or. ch
       call iw_text("Color",alignframe=.true.,gap=.true.)
       ch = iw_coloredit("##colorbartextrgb",rgb=w%rep%colorbar%textrgb,sameline=.true.)
       call iw_tooltip("Color of the tick values and the title",ttshown)
       changed = changed .or. ch
       ch = iw_checkbox("Title##colorbarshowtitle",w%rep%colorbar%showtitle,labelleft=.true.)
       call iw_tooltip("Draw a title over the strip",ttshown)
       changed = changed .or. ch
       if (w%rep%colorbar%showtitle) then
          ch = iw_radiobutton("Automatic##colorbarfieldtitle",bool=w%rep%colorbar%customtitle,boolval=.false.,&
             sameline=.true.)
          call iw_tooltip("The title is the name of the field or the expression that colors the isosurface,&
             & or the property that colors the atoms",ttshown)
          changed = changed .or. ch
          ch = iw_radiobutton("Custom##colorbarcustomtitle",bool=w%rep%colorbar%customtitle,boolval=.true.,&
             sameline=.true.)
          call iw_tooltip("The title is a text of your choice",ttshown)
          changed = changed .or. ch
          if (w%rep%colorbar%customtitle) then
             ch = iw_inputtext("##colorbartitle",bufsize=colorbar_text_len,textf=w%rep%colorbar%title,width=25,&
                sameline=.true.)
             call iw_tooltip("Title of the color bar",ttshown)
             changed = changed .or. ch
          end if
          call iw_text("Title offset",alignframe=.true.)
          ch = iw_dragfloat_real8("##colorbartitleoff",x2=w%rep%colorbar%titleoff,speed=0.02d0,&
             min=-50d0,max=50d0,decimal=2,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
          call iw_tooltip("Displacement of the title from its place, centered over the strip: to the &
             &right and up, in units of the height of the text",ttshown)
          changed = changed .or. ch
       end if
    end if

  end function draw_editrep_colorbar

  !> Draw the editrep window, cartesian axes class, and the reciprocal
  !> axes (a*, b*, c*, always in the window). Returns true if the
  !> scene needs rendering again. ttshown = the tooltip flag.
  module function draw_editrep_axes(w,ttshown) result(changed)
    use windows, only: win
    use representations, only: axplace_scene, axplace_window, reptype_recaxes
    use utils, only: iw_text, iw_tooltip, iw_checkbox, iw_coloredit, iw_dragfloat_real8, iw_inputtext,&
       iw_radiobutton, iw_combo_simple, iw_separatortext
    use systems, only: sys
    use param, only: bohrtoa
    class(window), intent(inout), target :: w
    logical, intent(inout) :: ttshown
    logical :: changed

    logical :: ch, isrec
    integer :: icoord, iview
    real*8 :: zf
    character(len=2) :: axname(3)

    ! initialize
    changed = .false.
    isrec = (w%rep%type == reptype_recaxes)
    if (isrec) then
       axname = (/"a*","b*","c*"/)
    else
       axname = (/"x ","y ","z "/)
    end if

    ! the toolbar, which places and edits the axes in the view (the
    ! reciprocal axes are always in the window)
    if (w%anchor_view() > 0 .and. .not.isrec) &
       call w%editrep_toolbar(ttshown)

    !! placement: the kind of axes, and where they are
    call iw_separatortext("Placement",w%editrep_sec(1))
    if (w%editrep_sec(1)%open) then
       ! axes kind: cartesian (x/y/z) or crystallographic (a/b/c). Only
       ! meaningful for crystals (molecules have no lattice vectors).
       if (.not.sys(w%isys)%c%ismolecule .and. .not.isrec) then
          icoord = w%rep%axes%kind
          call iw_text("Type",alignframe=.true.)
          call iw_combo_simple("##axeskind","Cartesian" // c_null_char // &
             "Crystallographic" // c_null_char,icoord,changed=ch,sameline=.true.)
          call iw_tooltip("Represent the cartesian (x/y/z) or crystallographic (a/b/c) axes",ttshown)
          if (ch) then
             w%rep%axes%kind = icoord
             if (icoord == 0) then
                w%rep%axes%labelstr(1) = "x"
                w%rep%axes%labelstr(2) = "y"
                w%rep%axes%labelstr(3) = "z"
             else
                w%rep%axes%labelstr(1) = "a"
                w%rep%axes%labelstr(2) = "b"
                w%rep%axes%labelstr(3) = "c"
             end if
             changed = .true.
          end if
       end if

       ! position
       if (.not.isrec) then
          call iw_text("Position",alignframe=.true.)
          ch = iw_radiobutton("Fixed in window",int=w%rep%axes%placement,intval=int(axplace_window,c_int),&
             sameline=.true.)
          if (ch) w%rep%axes%scale_auto = .true. ! re-size the gizmo for the scene
          changed = changed .or. ch
          call iw_tooltip("Anchor the axes at a fixed position in the window",ttshown)
          ch = iw_radiobutton("In the scene",int=w%rep%axes%placement,&
             intval=int(axplace_scene,c_int),sameline=.true.)
          changed = changed .or. ch
          call iw_tooltip("Place the axes at a point of the scene",ttshown)
       end if
       if (w%rep%axes%placement == axplace_scene) then
          call iw_text("Coordinates",alignframe=.true.)
          if (sys(w%isys)%c%ismolecule) then
             ! molecules: only cartesian options, referred to the molecular center
             icoord = max(w%rep%axes%coordtype,1) - 1
             call iw_combo_simple("##axescoord","Cartesian (Å)" // c_null_char // &
                "Cartesian (bohr)" // c_null_char,icoord,changed=ch,sameline=.true.)
             if (ch .or. (icoord+1) /= w%rep%axes%coordtype) changed = .true.
             w%rep%axes%coordtype = icoord + 1
          else
             icoord = w%rep%axes%coordtype
             call iw_combo_simple("##axescoord","Crystallographic" // c_null_char // &
                "Cartesian (Å)" // c_null_char // "Cartesian (bohr)" // c_null_char,icoord,changed=ch,&
                sameline=.true.)
             if (ch .or. icoord /= w%rep%axes%coordtype) changed = .true.
             w%rep%axes%coordtype = icoord
          end if
          call iw_tooltip("Coordinate system in which the origin is given",ttshown)
          call iw_text("Origin",alignframe=.true.)
          changed = changed .or. iw_dragfloat_real8("##originaxes",x3=w%rep%axes%origin,speed=0.001d0,decimal=5,&
             sameline=.true.)
          call iw_tooltip("Coordinates for the origin of the axes",ttshown)
       else
          call iw_text("From left",alignframe=.true.)
          changed = changed .or. iw_dragfloat_real8("##axeswinx",x1=w%rep%axes%winpos(1),speed=0.005d0,&
             min=0d0,max=1d0,decimal=2,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
          call iw_tooltip("Horizontal position of the axes, as a fraction of the window width from the left",ttshown)
          call iw_text("From bottom",alignframe=.true.,gap=.true.)
          changed = changed .or. iw_dragfloat_real8("##axeswiny",x1=w%rep%axes%winpos(2),speed=0.005d0,&
             min=0d0,max=1d0,decimal=2,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
          call iw_tooltip("Vertical position of the axes, as a fraction of the window height from the bottom",ttshown)
          if (iw_checkbox("Scale with zoom##axesscalewithzoom",w%rep%axes%scalewithzoom,labelleft=.true.)) then
             changed = .true.
             ! keep the apparent on-screen size unchanged across the toggle
             iview = w%anchor_view()
             if (iview > 0) then
                zf = real(win(iview)%sc%overlay_zoom_factor(),8)
                if (zf > 1d-10) then
                   if (w%rep%axes%scalewithzoom) then
                      w%rep%axes%scale = w%rep%axes%scale * zf
                   else
                      w%rep%axes%scale = w%rep%axes%scale / zf
                   end if
                   w%rep%axes%scale_auto = .false.
                end if
             end if
          end if
          call iw_tooltip("Let the gizmo grow and shrink as the scene is zoomed in and out (on), or keep&
             & it at a constant size on the window (off)",ttshown)
       end if
    end if

    !! style: scale, arrow geometry and colors
    call iw_separatortext("Style",w%editrep_sec(2))
    if (w%editrep_sec(2)%open) then
       call iw_text("Scale",alignframe=.true.)
       ch = iw_dragfloat_real8("##axesscale",x1=w%rep%axes%scale,speed=0.01d0,&
          min=0.01d0,max=100d0,decimal=2,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
       if (ch) w%rep%axes%scale_auto = .false. ! a manual edit disables auto-sizing
       changed = changed .or. ch
       call iw_tooltip("Global scale factor applied to the whole gizmo (arrows and labels)",ttshown)

       ! arrow shafts (the reciprocal axes are drawn with the defaults, scaled)
       if (.not.isrec) then
          call iw_text("Shaft length (Å)",alignframe=.true.)
          ch = iw_dragfloat_real8("##arrowshaftlength",x1=w%rep%axes%length,speed=0.01d0,&
             min=0d0,max=100d0,scale=bohrtoa,decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
          changed = changed .or. ch
          call iw_tooltip("Length of each cartesian axis",ttshown)
          call iw_text("Shaft radius (Å)",alignframe=.true.,gap=.true.)
          ch = iw_dragfloat_real8("##axesradius",x1=w%rep%axes%radius,speed=0.005d0,&
             min=0d0,max=5d0,scale=bohrtoa,decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
          changed = changed .or. ch
          call iw_tooltip("Radius of the axis shafts",ttshown)

          ! arrowheads
          call iw_text("Head length (Å)",alignframe=.true.)
          ch = iw_dragfloat_real8("##arrowheadlength",x1=w%rep%axes%conelength,speed=0.005d0,&
             min=0d0,max=10d0,scale=bohrtoa,decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
          changed = changed .or. ch
          call iw_tooltip("Length of the arrowhead cones (controls how pointy the arrows are)",ttshown)
          call iw_text("Head radius (Å)",alignframe=.true.,gap=.true.)
          ch = iw_dragfloat_real8("##conerad",x1=w%rep%axes%coneradius,speed=0.005d0,&
             min=0d0,max=5d0,scale=bohrtoa,decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
          changed = changed .or. ch
          call iw_tooltip("Base radius of the arrowhead cones (controls how wide the arrows are)",ttshown)
       end if

       ! colors
       call iw_text("Colors",alignframe=.true.)
       call iw_text(trim(axname(1)),alignframe=.true.,sameline=.true.)
       ch = iw_coloredit("##axescolx",rgb=w%rep%axes%rgb(:,1),sameline=.true.)
       changed = changed .or. ch
       call iw_tooltip("Color of the " // trim(axname(1)) // " axis",ttshown)
       call iw_text(trim(axname(2)),alignframe=.true.,gap=.true.)
       ch = iw_coloredit("##axescoly",rgb=w%rep%axes%rgb(:,2),sameline=.true.)
       changed = changed .or. ch
       call iw_tooltip("Color of the " // trim(axname(2)) // " axis",ttshown)
       call iw_text(trim(axname(3)),alignframe=.true.,gap=.true.)
       ch = iw_coloredit("##axescolz",rgb=w%rep%axes%rgb(:,3),sameline=.true.)
       changed = changed .or. ch
       call iw_tooltip("Color of the " // trim(axname(3)) // " axis",ttshown)
    end if

    !! labels
    call iw_separatortext("Labels",w%editrep_sec(3))
    if (w%editrep_sec(3)%open) then
       changed = changed .or. iw_checkbox("Show labels##axesshowlabels",w%rep%axes%showlabels,labelleft=.true.)
       call iw_tooltip("Draw the x/y/z labels at the axis tips",ttshown)
       if (w%rep%axes%showlabels) then
          call iw_text("Size",alignframe=.true.)
          changed = changed .or. iw_dragfloat_real8("##axeslabelsize",x1=w%rep%axes%labelscale,speed=0.01d0,&
             min=0.1d0,max=5d0,decimal=2,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
          call iw_tooltip("Scale of the axis labels",ttshown)
          call iw_text("Color",alignframe=.true.,gap=.true.)
          changed = changed .or. iw_coloredit("##axeslabel",rgb=w%rep%axes%labelrgb,sameline=.true.)
          call iw_tooltip("Color of the axis labels",ttshown)
          if (w%rep%axes%placement == axplace_scene) then
             ! for the window-anchored gizmo the label zoom behavior follows the
             ! "Scale with zoom" option above
             changed = changed .or. iw_checkbox("Constant size##axeslabelconstsize",&
                w%rep%axes%labelconstsize,labelleft=.true.,gap=.true.)
             call iw_tooltip("Labels have constant size (on) or labels scale with the&
                & size of the arrowhead (off)",ttshown)
          end if
          call iw_text("Text",alignframe=.true.)
          changed = changed .or. iw_inputtext("##lblx",bufsize=31,textf=w%rep%axes%labelstr(1),width=5,&
             sameline=.true.)
          changed = changed .or. iw_inputtext("##lbly",bufsize=31,textf=w%rep%axes%labelstr(2),width=5,&
             sameline=.true.)
          changed = changed .or. iw_inputtext("##lblz",bufsize=31,textf=w%rep%axes%labelstr(3),width=5,&
             sameline=.true.)
          call iw_tooltip("Text shown for each axis label",ttshown)

          ! the label placement (the reciprocal axes keep the defaults)
          if (.not.isrec) then
             call iw_text("Distance to arrow head (Å)",alignframe=.true.)
             ch = iw_dragfloat_real8("##axeslabeldist",x1=w%rep%axes%labeldistance,&
                speed=0.01d0,scale=bohrtoa,decimal=3,sameline=.true.)
             changed = changed .or. ch
             call iw_tooltip("Distance from the arrowhead to the label, along the axis (all axes)",ttshown)
             call iw_text("x offset (Å)",alignframe=.true.)
             ch = iw_dragfloat_real8("##axeslbloffx",x3=w%rep%axes%labeloffset(:,1),&
                speed=0.01d0,scale=bohrtoa,decimal=3,sameline=.true.)
             changed = changed .or. ch
             call iw_tooltip("Cartesian offset (Å) of the x-axis label from its position on the axis",ttshown)
             call iw_text("y offset (Å)",alignframe=.true.)
             ch = iw_dragfloat_real8("##axeslbloffy",x3=w%rep%axes%labeloffset(:,2),&
                speed=0.01d0,scale=bohrtoa,decimal=3,sameline=.true.)
             changed = changed .or. ch
             call iw_tooltip("Cartesian offset (Å) of the y-axis label from its position on the axis",ttshown)
             call iw_text("z offset (Å)",alignframe=.true.)
             ch = iw_dragfloat_real8("##axeslbloffz",x3=w%rep%axes%labeloffset(:,3),&
                speed=0.01d0,scale=bohrtoa,decimal=3,sameline=.true.)
             changed = changed .or. ch
             call iw_tooltip("Cartesian offset (Å) of the z-axis label from its position on the axis",ttshown)
          end if
       end if
    end if

  end function draw_editrep_axes

  !xx! shared table widgets (also used by the display window)

  !> Draw the table of atom groups of system isys, grouped by itype
  !> (atlisttype_*), with the columns the caller asks for: a Show
  !> checkbox column when shown is given (with Show All / Hide All /
  !> Toggle buttons under the table), and Col / Radius columns when rgb
  !> and rad are given. Returns whether anything changed. A change of
  !> grouping is reported in typechanged, and the table is still drawn
  !> over the previous grouping (which the arrays describe); the caller
  !> remakes its arrays for the new one. ihighlight/highlight_type are set to the
  !> row under the mouse (and its grouping) for the scene highlight, and
  !> left alone otherwise.
  module function atom_table_widget(isys,itype,typechanged,ihighlight,highlight_type,shown,rgb,rad,&
     shift) result(changed)
    use systems, only: sys, sysc, atlisttype_species, atlisttype_nneq, atlisttype_ncel_ang,&
       atlisttype_ncel_frac
    use utils, only: iw_table_headers_row, iw_text, iw_tooltip, iw_calcheight, iw_checkbox, iw_button, iw_coloredit,&
       iw_highlight_selectable, iw_dragfloat_real8, iw_table_column, iw_intstepper, iw_separatortext
    use tools_io, only: string, ioj_right
    use param, only: bohrtoa
    use display, only: disp_maxshift
    integer, intent(in) :: isys
    integer, intent(inout) :: itype
    logical, intent(out) :: typechanged
    integer, intent(inout) :: ihighlight
    integer, intent(inout) :: highlight_type
    logical, intent(inout), optional :: shown(:)
    real(c_float), intent(inout), optional :: rgb(:,:)
    real*8, intent(inout), optional :: rad(:)
    integer, intent(inout), optional :: shift(:,:)
    logical :: changed

    logical :: domol, docoord, doshown, dostyle, doshift, ch
    integer(c_int) :: flags
    character(kind=c_char,len=:), allocatable, target :: s, str1, str2, suffix
    real*8 :: x0(3)
    type(ImVec2) :: sz0
    integer :: ispc, i, j, iz, ncol, icol, ntype, itab
    type(c_ptr), target :: clipper
    type(ImGuiListClipper), pointer :: clipper_f

    logical, save :: ttshown = .false. ! tooltip flag

    integer, parameter :: atlisttype_allowed_crys(3) = (/atlisttype_species,atlisttype_nneq,&
       atlisttype_ncel_frac/)
    integer, parameter :: atlisttype_allowed_mol(2) = (/atlisttype_species,atlisttype_ncel_ang/)
    integer, allocatable :: atlisttype_allowed(:)

    ! initialize
    changed = .false.
    typechanged = .false.
    doshown = present(shown)
    dostyle = present(rgb) .and. present(rad)
    doshift = present(shift)
    if (doshift) doshift = .not.sys(isys)%c%ismolecule
    if (doshown) then
       call iw_separatortext("Shown atoms")
    elseif (dostyle) then
       call iw_separatortext("Atom style")
    end if
    if (sys(isys)%c%ismolecule) then
       atlisttype_allowed = atlisttype_allowed_mol
    else
       atlisttype_allowed = atlisttype_allowed_crys
    end if

    ! the grouping; a change is the caller's to apply, so this frame the
    ! table is still drawn over the grouping the arrays describe
    itab = itype
    call iw_text("Atom types",alignframe=.true.)
    typechanged = sysc(isys)%attype_combo_simple("##atomtypeselection",itype,&
       atlisttype_allowed,units=.false.,sameline=.true.)
    call iw_tooltip("Group atoms by these categories",ttshown)
    changed = changed .or. typechanged

    ! the arrays must describe this grouping
    ntype = sysc(isys)%attype_number(itab)
    if (doshown) then
       if (size(shown,1) /= ntype) return
    end if
    if (dostyle) then
       if (size(rgb,2) /= ntype .or. size(rad,1) /= ntype) return
    end if
    if (doshift) then
       if (size(shift,2) /= ntype) return
    end if

    ! whether to do the molecule column and the coordinates
    domol = (itab == atlisttype_ncel_ang)
    docoord = (itab == atlisttype_nneq .or. itab == atlisttype_ncel_ang .or. itab == atlisttype_ncel_frac)
    ncol = 3
    if (doshown) ncol = ncol + 1 ! show
    if (dostyle) ncol = ncol + 2 ! col, radius
    if (doshift) ncol = ncol + 1 ! lattice-vector shift
    if (domol) ncol = ncol + 1 ! mol
    if (docoord) ncol = ncol + 1 ! coordinates

    ! atom table
    flags = ImGuiTableFlags_None
    flags = ior(flags,ImGuiTableFlags_Resizable)
    flags = ior(flags,ImGuiTableFlags_Reorderable)
    flags = ior(flags,ImGuiTableFlags_NoSavedSettings)
    flags = ior(flags,ImGuiTableFlags_Borders)
    flags = ior(flags,ImGuiTableFlags_SizingFixedFit)
    flags = ior(flags,ImGuiTableFlags_ScrollY)
    str1="##tableatomstyles" // c_null_char
    sz0%x = 0
    sz0%y = iw_calcheight(min(5,ntype)+1,0,.false.)
    if (igBeginTable(c_loc(str1),ncol,flags,sz0,0._c_float)) then
       icol = -1

       ! header setup
       call iw_table_column("Id",icol=icol)
       call iw_table_column("Atom",icol=icol)
       call iw_table_column("Z ",icol=icol)
       if (doshown) call iw_table_column("Show",icol=icol)
       if (dostyle) then
          call iw_table_column("Col",icol=icol)
          call iw_table_column("Radius",icol=icol)
       end if
       if (doshift) call iw_table_column("Shift",icol=icol)
       if (domol) call iw_table_column("Mol",icol=icol)
       if (docoord) then
          if (itab == atlisttype_ncel_ang) then
             str2 = "Coordinates (Å)"
          else
             str2 = "Coordinates (fractional)"
          end if
          call iw_table_column(str2,icol=icol,flags=ImGuiTableColumnFlags_WidthStretch)
       end if

       ! draw the header
       call iw_table_headers_row(freezetop=.true.,autofit=.true.)

       ! start the clipper
       clipper = ImGuiListClipper_ImGuiListClipper()
       call ImGuiListClipper_Begin(clipper,ntype,-1._c_float)

       ! draw the rows
       do while(ImGuiListClipper_Step(clipper))
          call c_f_pointer(clipper,clipper_f)
          do i = clipper_f%DisplayStart+1, clipper_f%DisplayEnd
             suffix = "_" // string(i)
             icol = -1

             call igTableNextRow(ImGuiTableRowFlags_None, 0._c_float)
             ispc = sysc(isys)%attype_species(itab,i)
             iz = sys(isys)%c%spc(ispc)%z

             ! id
             icol = icol + 1
             if (igTableSetColumnIndex(icol)) then
                call iw_text(string(i),alignframe=.true.)

                ! the highlight selectable
                if (iw_highlight_selectable("##selectableatomtable" // suffix)) then
                   ihighlight = i
                   highlight_type = itab
                end if
             end if

             ! name
             icol = icol + 1
             if (igTableSetColumnIndex(icol)) call iw_text(sysc(isys)%attype_name(itab,i))

             ! Z
             icol = icol + 1
             if (igTableSetColumnIndex(icol)) call iw_text(string(iz))

             ! shown
             if (doshown) then
                icol = icol + 1
                if (igTableSetColumnIndex(icol)) then
                   changed = changed .or. iw_checkbox("##tableshown" // suffix ,shown(i))
                   call iw_tooltip("Toggle display of the atom/bond/label associated to this atom",ttshown)
                end if
             end if

             ! color and radius
             if (dostyle) then
                icol = icol + 1
                if (igTableSetColumnIndex(icol)) then
                   ch = iw_coloredit("##tablecolor" // suffix,rgb=rgb(:,i))
                   call iw_tooltip("Atom color",ttshown)
                   changed = changed .or. ch
                end if

                icol = icol + 1
                if (igTableSetColumnIndex(icol)) then
                   ch = iw_dragfloat_real8("##tableradius" // string(i),x1=rad(i),speed=0.01d0,&
                      min=0d0,max=5d0,scale=bohrtoa,decimal=3,flags=ImGuiSliderFlags_AlwaysClamp)
                   call iw_tooltip("Radius of the sphere representing the atom",ttshown)
                   if (ch) then
                      rad(i) = max(rad(i),0d0)
                      changed = .true.
                   end if
                end if
             end if

             ! lattice-vector shift
             if (doshift) then
                icol = icol + 1
                if (igTableSetColumnIndex(icol)) then
                   do j = 1, 3
                      ch = iw_intstepper("tableshift" // string(j) // suffix,shift(j,i),&
                         minval=-disp_maxshift,maxval=disp_maxshift,ndigit=3,notlive=.true.,&
                         sameline=(j > 1),tooltip="Draw these atoms this lattice vector away &
                         &(fractional, integers)")
                      changed = changed .or. ch
                   end do
                end if
             end if

             ! molecule
             if (domol) then
                icol = icol + 1
                ! i is a complete list index in this case
                if (igTableSetColumnIndex(icol)) call iw_text(string(sys(isys)%c%idatcelmol(1,i)))
             end if

             ! coordinates
             if (docoord) then
                icol = icol + 1
                if (igTableSetColumnIndex(icol)) then
                   s = ""
                   if (itab > 0) then
                      x0 = sysc(isys)%attype_coordinates(itab,i)
                      s = string(x0(1),'f',8,4,ioj_right) //" "// string(x0(2),'f',8,4,ioj_right) //" "//&
                         string(x0(3),'f',8,4,ioj_right)
                   end if
                   call iw_text(s)
                end if
             end if
          end do ! clipper indices
       end do ! clipper step

       ! end the clipper and the table
       call ImGuiListClipper_End(clipper)
       call ImGuiListClipper_destroy(clipper)
       call igEndTable()
    end if

    ! show/hide buttons
    if (doshown) then
       ch = showhide_buttons(shown,"atoms","atoms/bonds/labels",ttshown)
       changed = changed .or. ch
    end if

  end function atom_table_widget

  !> Draw the table of molecules of system isys (nothing if it has one
  !> molecule or fewer), with the columns the caller asks for: a Show
  !> checkbox column when shown is given (with Show All / Hide All /
  !> Toggle buttons under the table), and Tint / Scale columns when tint
  !> and scale are given. Returns whether anything changed.
  !> ihighlight/highlight_type are set to the row under the mouse (and
  !> the molecule grouping), and left alone otherwise.
  module function mol_table_widget(isys,ihighlight,highlight_type,shown,tint,scale) result(changed)
    use systems, only: sys, atlisttype_nmol
    use utils, only: iw_table_headers_row, iw_text, iw_tooltip, iw_calcheight, iw_checkbox, iw_button, iw_coloredit,&
       iw_highlight_selectable, iw_dragfloat_real8, iw_table_column, iw_separatortext
    use tools_io, only: string
    integer, intent(in) :: isys
    integer, intent(inout) :: ihighlight
    integer, intent(inout) :: highlight_type
    logical, intent(inout), optional :: shown(:)
    real(c_float), intent(inout), optional :: tint(:,:)
    real*8, intent(inout), optional :: scale(:)
    logical :: changed

    logical :: doshown, dostyle, ch
    integer(c_int) :: flags
    character(kind=c_char,len=:), allocatable, target :: str1
    type(ImVec2) :: sz0
    integer :: i, ncol, icol, nmol
    type(c_ptr), target :: clipper
    type(ImGuiListClipper), pointer :: clipper_f

    logical, save :: ttshown = .false. ! tooltip flag

    ! initialize
    changed = .false.
    doshown = present(shown)
    dostyle = present(tint) .and. present(scale)
    nmol = sys(isys)%c%nmol
    if (nmol <= 1) return
    if (doshown) then
       if (size(shown,1) /= nmol) return
    end if
    if (dostyle) then
       if (size(tint,2) /= nmol .or. size(scale,1) /= nmol) return
    end if
    if (doshown) then
       call iw_separatortext("Shown molecules")
    elseif (dostyle) then
       call iw_separatortext("Molecule style")
    end if

    ncol = 2
    if (doshown) ncol = ncol + 1 ! show
    if (dostyle) ncol = ncol + 2 ! tint, scale
    ncol = ncol + 1 ! center of mass

    ! molecule table
    flags = ImGuiTableFlags_None
    flags = ior(flags,ImGuiTableFlags_Resizable)
    flags = ior(flags,ImGuiTableFlags_Reorderable)
    flags = ior(flags,ImGuiTableFlags_NoSavedSettings)
    flags = ior(flags,ImGuiTableFlags_Borders)
    flags = ior(flags,ImGuiTableFlags_SizingFixedFit)
    flags = ior(flags,ImGuiTableFlags_ScrollY)
    str1="##tablemolstyles" // c_null_char
    sz0%x = 0
    sz0%y = iw_calcheight(min(5,nmol)+1,0,.false.)
    if (igBeginTable(c_loc(str1),ncol,flags,sz0,0._c_float)) then
       icol = -1

       ! header setup
       call iw_table_column("Id",icol=icol)
       call iw_table_column("Nat",icol=icol)
       if (doshown) call iw_table_column("Show",icol=icol)
       if (dostyle) then
          call iw_table_column("Tint",icol=icol)
          call iw_table_column("Scale",icol=icol)
       end if
       call iw_table_column(cmass_header(isys),icol=icol,flags=ImGuiTableColumnFlags_WidthStretch)

       ! draw the header
       call iw_table_headers_row(freezetop=.true.,autofit=.true.)

       ! start the clipper
       clipper = ImGuiListClipper_ImGuiListClipper()
       call ImGuiListClipper_Begin(clipper,nmol,-1._c_float)

       ! draw the rows
       do while(ImGuiListClipper_Step(clipper))
          call c_f_pointer(clipper,clipper_f)
          do i = clipper_f%DisplayStart+1, clipper_f%DisplayEnd
             icol = -1
             call igTableNextRow(ImGuiTableRowFlags_None, 0._c_float)

             ! id
             icol = icol + 1
             if (igTableSetColumnIndex(icol)) then
                call iw_text(string(i),alignframe=.true.)

                ! the highlight selectable
                if (iw_highlight_selectable("##selectablemoltable_" // string(i))) then
                   ihighlight = i
                   highlight_type = atlisttype_nmol
                end if
             end if

             ! nat
             icol = icol + 1
             if (igTableSetColumnIndex(icol)) call iw_text(string(sys(isys)%c%mol(i)%nat),alignframe=.true.)

             ! shown
             if (doshown) then
                icol = icol + 1
                if (igTableSetColumnIndex(icol)) then
                   ch = iw_checkbox("##tablemolshown" // string(i),shown(i))
                   changed = changed .or. ch
                   call iw_tooltip("Toggle display of all atoms in this molecule",ttshown)
                end if
             end if

             ! tint and scale
             if (dostyle) then
                icol = icol + 1
                if (igTableSetColumnIndex(icol)) then
                   ch = iw_coloredit("##tablemolcolor" // string(i),rgb=tint(:,i))
                   call iw_tooltip("Molecule color tint",ttshown)
                   changed = changed .or. ch
                end if

                icol = icol + 1
                if (igTableSetColumnIndex(icol)) then
                   ch = iw_dragfloat_real8("##tablemolradius" // string(i),&
                      x1=scale(i),speed=0.005d0,min=0d0,max=5d0,decimal=3,&
                      flags=ImGuiSliderFlags_AlwaysClamp)
                   changed = changed .or. ch
                   call iw_tooltip("Scale factor for the atomic radii in this molecule",ttshown)
                end if
             end if

             ! center of mass
             icol = icol + 1
             if (igTableSetColumnIndex(icol)) then
                call iw_text(cmass_string(isys,sys(isys)%c%mol(i)%cmass(.false.)),alignframe=.true.)
             end if
          end do ! clipper indices
       end do ! clipper step

       ! end the clipper and the table
       call ImGuiListClipper_End(clipper)
       call ImGuiListClipper_destroy(clipper)
       call igEndTable()
    end if

    ! show/hide buttons
    if (doshown) then
       ch = showhide_buttons(shown,"molecules","molecules",ttshown)
       changed = changed .or. ch
    end if

  end function mol_table_widget

  !> The header of a center-of-mass column of a table of system isys:
  !> Cartesian in angstrom (molecules) or fractional (crystals).
  module function cmass_header(isys) result(str)
    use systems, only: sys
    integer, intent(in) :: isys
    character(len=:), allocatable :: str

    if (sys(isys)%c%ismolecule) then
       str = "Center of mass (Å)"
    else
       str = "Center of mass (fractional)"
    end if

  end function cmass_header

  !> The center of mass xc (cell-frame Cartesian, bohr) of a fragment
  !> of system isys, formatted for a center-of-mass column of a table
  !> (in the units of cmass_header).
  module function cmass_string(isys,xc) result(str)
    use systems, only: sys
    use global, only: iunit_ang, dunit0
    use tools_io, only: string, ioj_right
    integer, intent(in) :: isys
    real*8, intent(in) :: xc(3)
    character(len=:), allocatable :: str

    real*8 :: x0(3)

    if (sys(isys)%c%ismolecule) then
       x0 = (xc+sys(isys)%c%molx0) * dunit0(iunit_ang)
    else
       x0 = sys(isys)%c%c2x(xc)
    endif
    str = string(x0(1),'f',8,4,ioj_right) //" "// string(x0(2),'f',8,4,ioj_right) //" "//&
       string(x0(3),'f',8,4,ioj_right)

  end function cmass_string

  !xx! private procedures

  !> Point w%rep to the object the editor w edits (w%rref), in the
  !> scene of its anchor view, and return that view; if the view, its
  !> scene, or the object is gone, nullify w%rep and return 0. Called
  !> at the entry points of the editor (update, draw, block, run), and
  !> by regenerate_window_pointers when the list of objects moves:
  !> w%rep is good only within them.
  module function editrep_resolve(w) result(iview)
    class(window), intent(inout), target :: w
    integer :: iview

    integer :: irep

    nullify(w%rep)
    iview = w%anchor_view()
    if (iview == 0) return
    irep = 0
    if (associated(win(iview)%sc)) irep = w%rref%get(win(iview)%sc)
    if (irep == 0) then
       iview = 0
       return
    end if
    w%rep => win(iview)%sc%rep(irep)

  end function editrep_resolve

  !> Give the other basin surfaces of the scene of view iview the
  !> coloring of the one edited in w: where the color comes from, the
  !> field or the expression, the colormap and the opacity (each keeps
  !> its single color). Colored by a field or an expression, all of
  !> them take one range and one colormap: those of the object or, if
  !> its range follows the values, those that suit the values on all
  !> the surfaces (colormap_auto), which become the fixed range and
  !> colormap of every one, this object too (if none has values, they
  !> all go on following their own). Returns whether there was
  !> another basin surface to change.
  function surface_apply_all(w,iview) result(done)
    use representations, only: reptype_surface, iso_map_color, colormap_auto, surface_copy_style
    class(window), intent(inout), target :: w
    integer, intent(in) :: iview
    logical :: done

    integer :: i
    logical :: fixed
    real*8 :: vmin, vmax, v1, v2

    done = .false.
    if (iview < 1 .or. .not.associated(w%rep)) return
    if (w%rep%type /= reptype_surface) return
    associate(sc => win(iview)%sc, sf => w%rep%surf)
      ! the coloring, with the colormap and the range of this one
      do i = 1, sc%nrep
         if (.not.sc%rep(i)%isinit .or. sc%rep(i)%type /= reptype_surface) cycle
         if (sc%rep(i)%uid == w%rep%uid) cycle
         call surface_copy_style(sc%rep(i)%surf,sf)
         done = .true.
      end do
      if (.not.done .or. sf%imap_mode == iso_map_color) return

      ! a range that follows the values: the one of the values on all
      ! the surfaces, with the colormap that suits it
      fixed = .not.sf%maprange_auto
      if (.not.fixed) then
         vmin = huge(1d0)
         vmax = -huge(1d0)
         do i = 1, sc%nrep
            if (.not.sc%rep(i)%isinit .or. sc%rep(i)%type /= reptype_surface) cycle
            if (.not.sc%rep(i)%surface_value_range(v1,v2)) cycle
            fixed = .true.
            vmin = min(vmin,v1)
            vmax = max(vmax,v2)
         end do
         if (.not.fixed) return
         call colormap_auto(vmin,vmax,sf%icmap,sf%icmap_auto,sf%maprange,.true.)
         sf%maprange_auto = .false.
      end if

      ! one range needs one colormap: one that follows the values
      ! would be chosen by those of each surface
      sf%icmap_auto = .false.
      do i = 1, sc%nrep
         if (.not.sc%rep(i)%isinit .or. sc%rep(i)%type /= reptype_surface) cycle
         if (sc%rep(i)%uid == w%rep%uid) cycle
         sc%rep(i)%surf%icmap = sf%icmap
         sc%rep(i)%surf%icmap_auto = .false.
         sc%rep(i)%surf%maprange = sf%maprange
         sc%rep(i)%surf%maprange_auto = .false.
      end do
    end associate

  end function surface_apply_all

  !> Show the colormap of the object edited in w with a color bar
  !> object in the scene of view iview, and open its editor: the
  !> selected isosurface of an isosurface object, the atoms of an
  !> atoms object colored by a property, or a basin surface colored
  !> by a field or an expression. The color bar is the first
  !> one that already shows this object, else the first one that is
  !> not tied to an existing object (automatic, or tied to one that
  !> was deleted) and is not showing another object automatically,
  !> else a new one. It is linked to this object (and isosurface), and
  !> shown. Adding an object can move the objects of the scene, so
  !> this is called outside any alias to w%rep.
  subroutine editrep_add_colorbar(w,iview)
    use representations, only: reptype_colorbar, repflavor_colorbar, reptype_isosurface,&
       colorbar_rep, colorbar_source, rep_slot_of, legcorner_bottomright, legcorner_topright,&
       legcorner_bottomleft, legcorner_topleft
    class(window), intent(inout), target :: w
    integer, intent(in) :: iview

    integer :: i, k, irep, ifree, idw
    integer*8 :: uid, cuid, slotuid
    logical :: isnew, attached, used(0:3)

    ! the corners a new bar is tried in (the other side first: two
    ! bars on one side overlap)
    integer, parameter :: corners(4) = (/legcorner_bottomright,legcorner_bottomleft,&
       legcorner_topright,legcorner_topleft/)

    if (iview < 1 .or. .not.associated(w%rep)) return
    uid = w%rep%uid
    slotuid = 0
    if (w%rep%type == reptype_isosurface) then
       if (w%rep%iso%isel >= 1 .and. w%rep%iso%isel <= w%rep%iso%niso) &
          slotuid = w%rep%iso%slot(w%rep%iso%isel)%uid
    end if

    ! a color bar showing this object, else the first one not tied to
    ! an existing object that a color bar can show
    irep = 0
    ifree = 0
    associate(sc => win(iview)%sc)
      do i = 1, sc%nrep
         if (.not.sc%rep(i)%isinit .or. sc%rep(i)%type /= reptype_colorbar) cycle
         cuid = sc%rep(i)%colorbar%srcuid
         if (cuid == uid) then
            irep = i
            exit
         end if
         if (ifree > 0) cycle
         attached = .false.
         k = rep_slot_of(sc%rep,sc%nrep,cuid)
         if (k > 0) attached = colorbar_source(sc%rep(k))
         if (attached) cycle
         ! an unattached bar follows the first colored object: take
         ! it only if that is none or this object
         k = colorbar_rep(sc%rep(i)%colorbar,sc%rep,sc%nrep)
         if (k == 0) then
            ifree = i
         elseif (sc%rep(k)%uid == uid) then
            ifree = i
         end if
      end do
    end associate
    if (irep == 0) irep = ifree

    ! else a new one (this can move the objects, and w%rep with them)
    isnew = (irep == 0)
    if (isnew) call win(iview)%sc%add_representation(reptype_colorbar,repflavor_colorbar,id=irep)
    if (irep < 1) return

    ! a new bar goes to the first corner with no other shown color bar
    if (isnew) then
       associate(sc => win(iview)%sc)
         used = .false.
         do i = 1, sc%nrep
            if (i == irep .or. .not.sc%rep(i)%isinit) cycle
            if (sc%rep(i)%type /= reptype_colorbar .or. .not.sc%rep(i)%shown) cycle
            if (sc%rep(i)%colorbar%corner >= 0 .and. sc%rep(i)%colorbar%corner <= 3) &
               used(sc%rep(i)%colorbar%corner) = .true.
         end do
         do i = 1, size(corners)
            if (used(corners(i))) cycle
            sc%rep(irep)%colorbar%corner = corners(i)
            exit
         end do
       end associate
    end if

    ! a bar already linked to this object (and isosurface) and shown: only raise its editor
    if (.not.isnew .and. win(iview)%sc%rep(irep)%shown .and. win(iview)%sc%rep(irep)%colorbar%srcuid == uid&
       .and. win(iview)%sc%rep(irep)%colorbar%slotuid == slotuid) then
       idw = stack_create_window(wintype_editrep,.true.,isys=w%isys,irep=irep,idparent=iview,orraise=-1)
       return
    end if

    ! link it to this object (and isosurface), and show it
    win(iview)%sc%rep(irep)%colorbar%srcuid = uid
    win(iview)%sc%rep(irep)%colorbar%slotuid = slotuid
    win(iview)%sc%rep(irep)%shown = .true.
    win(iview)%sc%forcebuildlists = .true.
    if (isnew) then
       call win(iview)%sc%undo_note("Add " // trim(win(iview)%sc%rep(irep)%name))
    else
       call win(iview)%sc%undo_note("Edit " // trim(win(iview)%sc%rep(irep)%name))
    end if
    idw = stack_create_window(wintype_editrep,.true.,isys=w%isys,irep=irep,idparent=iview,orraise=-1)

  end subroutine editrep_add_colorbar

  !> NDC of the render buffer per screen pixel in view window iview:
  !> the render buffer spans the longest side of the view image.
  function view_ndc_per_pixel(iview) result(pxs)
    integer, intent(in) :: iview
    real*8 :: pxs

    real*8 :: dx, dy

    dx = win(iview)%v_rmax%x - win(iview)%v_rmin%x
    dy = win(iview)%v_rmax%y - win(iview)%v_rmin%y
    pxs = 2d0 / max(dx,dy,1d0)

  end function view_ndc_per_pixel

  !> Draw the periodicity override of the object of editrep window w,
  !> for the objects drawn over the cells of the Display (atoms, unit
  !> cell, and a whole-cell isosurface) in crystals. Returns true if it
  !> changed.
  function periodicity_widget(w,ttshown) result(changed)
    use systems, only: sys
    use utils, only: iw_periodicity_widget
    class(window), intent(inout) :: w
    logical, intent(inout) :: ttshown
    logical :: changed

    changed = .false.
    if (sys(w%isys)%c%ismolecule .or. .not.w%rep%uses_periodicity()) return
    changed = iw_periodicity_widget(w%rep%disp%ncell,ttshown,pertype=w%rep%disp%pertype)

  end function periodicity_widget

  !> The scale, constant size, color and offset widgets of the labels
  !> of an object. idsuffix makes the IDs unique and what names the
  !> labeled objects (plural) in the tooltips. Returns whether any
  !> changed.
  function label_style_widgets(scale,const_size,rgb,offset,idsuffix,what,ttshown) result(changed)
    use utils, only: iw_text, iw_tooltip, iw_checkbox, iw_coloredit, iw_dragfloat_real8
    real*8, intent(inout) :: scale
    logical, intent(inout) :: const_size
    real(c_float), intent(inout) :: rgb(3)
    real*8, intent(inout) :: offset(3)
    character(len=*), intent(in) :: idsuffix, what
    logical, intent(inout) :: ttshown
    logical :: changed

    logical :: ch

    changed = .false.
    call iw_text("Scale",alignframe=.true.)
    ch = iw_dragfloat_real8("##" // idsuffix // "labelscale",x1=scale,speed=0.01d0,&
       min=0d0,max=10d0,decimal=2,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
    call iw_tooltip("Size of the labels, relative to the radius of the " // what,ttshown)
    changed = changed .or. ch

    ch = iw_checkbox("Constant size##" // idsuffix // "labelconstsize",const_size,labelleft=.true.,gap=.true.)
    call iw_tooltip("Labels have constant size (on) or scale with the " // what // " (off)",ttshown)
    changed = changed .or. ch

    call iw_text("Color",alignframe=.true.,gap=.true.)
    ch = iw_coloredit("##" // idsuffix // "labelcolor",rgb=rgb,sameline=.true.)
    call iw_tooltip("Color of the labels",ttshown)
    changed = changed .or. ch

    call iw_text("Offset (Å)",alignframe=.true.)
    ch = iw_dragfloat_real8("##" // idsuffix // "labeloffset",x3=offset,speed=0.001d0,&
       min=-99.999d0,max=99.999d0,decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
    call iw_tooltip("Offset of the labels from the centers of the " // what,ttshown)
    changed = changed .or. ch

  end function label_style_widgets

  !> The radius, color and opacity widgets of the spheres of an object
  !> (rad in bohr, or bohr^-1 drawn in the reciprocal scene of system
  !> isys if isrec). idsuffix makes the IDs unique and what names the
  !> spheres in the tooltips. Returns whether any changed.
  function sphere_style_widgets(rad,rgb,alpha,isrec,isys,idsuffix,what,ttshown) result(changed)
    use utils, only: iw_text, iw_tooltip, iw_coloredit, iw_dragfloat_real8
    use param, only: bohrtoa
    real*8, intent(inout) :: rad
    real(c_float), intent(inout) :: rgb(3)
    real*8, intent(inout) :: alpha
    logical, intent(in) :: isrec
    integer, intent(in) :: isys
    character(len=*), intent(in) :: idsuffix, what
    logical, intent(inout) :: ttshown
    logical :: changed

    logical :: ch
    real*8 :: u

    changed = .false.
    if (isrec) then
       ! bohr^-1 stored, 1/Å shown, in steps fit for the reciprocal cell
       u = recip_unit(isys)
       call iw_text("Radius (1/Å)",alignframe=.true.)
       ch = iw_dragfloat_real8("##" // idsuffix // "rad",x1=rad,speed=2d-3*u,min=0d0,max=5d0*u,&
          scale=1d0/bohrtoa,decimal=5,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
    else
       call iw_text("Radius (Å)",alignframe=.true.)
       ch = iw_dragfloat_real8("##" // idsuffix // "rad",x1=rad,speed=0.002d0,min=0d0,max=5d0,scale=bohrtoa,&
          decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
    end if
    call iw_tooltip("Radius of the " // what,ttshown)
    changed = changed .or. ch

    ch = color_opacity_widgets(rgb,alpha,idsuffix,what,.true.,ttshown)
    changed = changed .or. ch

  end function sphere_style_widgets

  !> The button that shows the colormap of the object edited with a
  !> color bar object in the view (the caller runs editrep_add_colorbar
  !> after its widgets: adding an object to the scene can move the
  !> objects). idsuffix makes the ID unique and what names what has
  !> the colors in the tooltip. Returns whether it was pressed.
  function addcolorbar_button(idsuffix,what,disabled,ttshown) result(clicked)
    use utils, only: iw_button, iw_tooltip
    character(len=*), intent(in) :: idsuffix, what
    logical, intent(in) :: disabled
    logical, intent(inout) :: ttshown
    logical :: clicked

    clicked = iw_button("Add Color Bar##" // idsuffix // "addcolorbar",disabled=disabled)
    call iw_tooltip("Show the colormap of " // what // " in the view with a color bar object: one&
       & already showing this object, or one that follows no object in particular, is reused;&
       & otherwise a new one is made",ttshown,whendisabled=.true.)

  end function addcolorbar_button

  !> The colormap combo of an object colored by values (icmap, an
  !> index into iw_cmap_name; choosing one ends icmap_auto, the
  !> colormap that follows the values). idsuffix makes the ID unique
  !> and tooltip explains what is colored; with gap, the line
  !> continues one that has widgets already. Returns whether it
  !> changed.
  function colormap_widget(icmap,icmap_auto,idsuffix,tooltip,gap,ttshown) result(changed)
    use utils, only: iw_text, iw_tooltip, iw_combo_simple, iw_cmap_optstr, iw_ncmap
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

  end function colormap_widget

  !> The range of the colormap of an object colored by values, in a
  !> line: whether it follows the values (maprange_auto; tooltip says
  !> which values) and the range, to type if it does not and
  !> otherwise as text, if it is known (the object was drawn with it).
  !> idsuffix makes the IDs unique. Returns whether any changed.
  function maprange_widgets(maprange,maprange_auto,known,idsuffix,tooltip,ttshown) result(changed)
    use utils, only: iw_text, iw_tooltip, iw_checkbox, iw_dragfloat_real8
    use tools_io, only: string
    real*8, intent(inout) :: maprange(2)
    logical, intent(inout) :: maprange_auto
    logical, intent(in) :: known
    character(len=*), intent(in) :: idsuffix, tooltip
    logical, intent(inout) :: ttshown
    logical :: changed

    logical :: ch
    real*8 :: speed

    changed = iw_checkbox("Auto range##" // idsuffix // "auto",maprange_auto,labelleft=.true.)
    call iw_tooltip(tooltip,ttshown)
    call iw_text("Range",alignframe=.true.,gap=.true.)
    if (.not.maprange_auto) then
       speed = max(0.01d0 * maxval(abs(maprange)),1d-6)
       ch = iw_dragfloat_real8("##" // idsuffix // "range",x2=maprange,speed=speed,sig=4,sameline=.true.)
       changed = changed .or. ch
       call iw_tooltip("Values at the two ends of the colormap",ttshown)
    elseif (known) then
       call iw_text("[" // string(maprange(1),'e',decimal=4) // ", " // string(maprange(2),'e',decimal=4) // "]",&
          sameline=.true.)
    else
       call iw_text("[--, --]",sameline=.true.)
    end if

  end function maprange_widgets

  !> The color and opacity widgets of an object, in a line. idsuffix
  !> makes the IDs unique and what names what is colored in the
  !> tooltips; with gap, the line continues one that has widgets
  !> already. Returns whether any changed.
  function color_opacity_widgets(rgb,alpha,idsuffix,what,gap,ttshown) result(changed)
    use utils, only: iw_text, iw_tooltip, iw_coloredit, iw_dragfloat_real8
    real(c_float), intent(inout) :: rgb(3)
    real*8, intent(inout) :: alpha
    character(len=*), intent(in) :: idsuffix, what
    logical, intent(in) :: gap
    logical, intent(inout) :: ttshown
    logical :: changed

    logical :: ch

    call iw_text("Color",alignframe=.true.,gap=gap)
    changed = iw_coloredit("##" // idsuffix // "color",rgb=rgb,sameline=.true.)
    call iw_tooltip("Color of the " // what,ttshown)

    call iw_text("Opacity",alignframe=.true.,gap=.true.)
    ch = iw_dragfloat_real8("##" // idsuffix // "alpha",x1=alpha,speed=0.005d0,min=0d0,max=1d0,&
       decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
    call iw_tooltip("Opacity of the " // what // " (0 = transparent, 1 = opaque)",ttshown)
    changed = changed .or. ch

  end function color_opacity_widgets

  !> The border size and color widgets of the spheres of an object
  !> (border_size in bohr, or bohr^-1 drawn in the reciprocal scene of
  !> system isys if isrec). idsuffix makes the IDs unique. Returns
  !> whether any changed.
  function sphere_border_widgets(border_size,border_rgb,isrec,isys,idsuffix,ttshown) result(changed)
    use utils, only: iw_text, iw_tooltip, iw_coloredit, iw_dragfloat_real8
    use param, only: bohrtoa
    real*8, intent(inout) :: border_size
    real(c_float), intent(inout) :: border_rgb(3)
    logical, intent(in) :: isrec
    integer, intent(in) :: isys
    character(len=*), intent(in) :: idsuffix
    logical, intent(inout) :: ttshown
    logical :: changed

    logical :: ch
    real*8 :: u

    changed = .false.
    if (isrec) then
       u = recip_unit(isys)
       call iw_text("Border size (1/Å)",alignframe=.true.)
       ch = iw_dragfloat_real8("##" // idsuffix // "border",x1=border_size,speed=2d-3*u,min=0d0,max=u,&
          scale=1d0/bohrtoa,decimal=5,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
    else
       call iw_text("Border size (Å)",alignframe=.true.)
       ch = iw_dragfloat_real8("##" // idsuffix // "border",x1=border_size,speed=0.002d0,min=0d0,max=1d0,&
          scale=bohrtoa,decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
    end if
    call iw_tooltip("Thickness of the sphere borders",ttshown)
    changed = changed .or. ch

    call iw_text("Border color",alignframe=.true.,gap=.true.)
    ch = iw_coloredit("##" // idsuffix // "bordercolor",rgb=border_rgb,sameline=.true.)
    call iw_tooltip("Color of the sphere borders",ttshown)
    changed = changed .or. ch

  end function sphere_border_widgets

  !> The table of the lattice points xpt (fractional; hkl if isrec)
  !> of an object editor, with a Show checkbox in each row (shown) and
  !> the Show All / Hide All / Toggle Show/Hide buttons under it (only
  !> the visible rows are drawn). idsuffix makes the IDs unique,
  !> tooltip is that of the checkboxes and what names the points in
  !> the tooltips of the buttons. With lbl, a Label column precedes the
  !> coordinates; with extra (and its header extrahdr), a text column
  !> follows them. Returns whether shown changed.
  function point_table(xpt,shown,isrec,idsuffix,tooltip,what,ttshown,lbl,extra,extrahdr) result(changed)
    use utils, only: iw_checkbox, iw_tooltip, iw_text, iw_table_column, iw_table_headers_row,&
       iw_calcwidth, iw_calcheight, frac_point_string
    use tools_io, only: string
    real*8, intent(in) :: xpt(:,:)
    logical, intent(inout) :: shown(:)
    logical, intent(in) :: isrec
    character(len=*), intent(in) :: idsuffix, tooltip, what
    logical, intent(inout) :: ttshown
    character(len=*), intent(in), optional :: lbl(:)
    character(len=*), intent(in), optional :: extra(:)
    character(len=*), intent(in), optional :: extrahdr
    logical :: changed

    integer :: i, np, ncol, nchar, icoord
    logical :: ch
    integer(c_int) :: flags
    type(ImVec2) :: sz
    type(c_ptr) :: clipper
    type(ImGuiListClipper), pointer :: clipper_f
    character(kind=c_char,len=:), allocatable, target :: str1

    changed = .false.
    np = size(shown)
    flags = ImGuiTableFlags_None
    flags = ior(flags,ImGuiTableFlags_NoSavedSettings)
    flags = ior(flags,ImGuiTableFlags_RowBg)
    flags = ior(flags,ImGuiTableFlags_Borders)
    flags = ior(flags,ImGuiTableFlags_SizingFixedFit)
    flags = ior(flags,ImGuiTableFlags_ScrollY)
    str1 = "##table" // idsuffix // c_null_char
    nchar = 30
    if (present(lbl)) nchar = nchar + 8
    if (present(extra)) nchar = nchar + 12
    sz%x = iw_calcwidth(nchar,2)
    sz%y = iw_calcheight(min(8,np+1),0,.false.)
    icoord = 1
    if (present(lbl)) icoord = 2
    if (igBeginTable(c_loc(str1),icoord+1+merge(1,0,present(extra)),flags,sz,0._c_float)) then
       ncol = -1
       call iw_table_column("Show",icol=ncol,flags=ImGuiTableColumnFlags_WidthFixed)
       if (present(lbl)) call iw_table_column("Label",icol=ncol,flags=ImGuiTableColumnFlags_WidthFixed)
       if (isrec) then
          call iw_table_column("hkl",icol=ncol,flags=ImGuiTableColumnFlags_WidthStretch)
       else
          call iw_table_column("Lattice point",icol=ncol,flags=ImGuiTableColumnFlags_WidthStretch)
       end if
       if (present(extra)) call iw_table_column(extrahdr,icol=ncol,flags=ImGuiTableColumnFlags_WidthFixed)
       call iw_table_headers_row(freezetop=.true.,autofit=.true.)

       clipper = ImGuiListClipper_ImGuiListClipper()
       call ImGuiListClipper_Begin(clipper,int(np,c_int),-1._c_float)
       do while(ImGuiListClipper_Step(clipper))
          call c_f_pointer(clipper,clipper_f)
          do i = clipper_f%DisplayStart+1, clipper_f%DisplayEnd
             call igTableNextRow(ImGuiTableRowFlags_None, 0._c_float)
             if (igTableSetColumnIndex(0_c_int)) then
                ch = iw_checkbox("##" // idsuffix // "shown" // string(i),shown(i))
                call iw_tooltip(tooltip,ttshown)
                changed = changed .or. ch
             end if
             if (present(lbl)) then
                if (igTableSetColumnIndex(1_c_int)) &
                   call iw_text(trim(lbl(i)),alignframe=.true.)
             end if
             if (igTableSetColumnIndex(int(icoord,c_int))) &
                call iw_text(frac_point_string(xpt(:,i)),alignframe=.true.)
             if (present(extra)) then
                if (igTableSetColumnIndex(int(icoord+1,c_int))) &
                   call iw_text(trim(extra(i)),alignframe=.true.)
             end if
          end do
       end do
       call ImGuiListClipper_End(clipper)
       call ImGuiListClipper_destroy(clipper)
       call igEndTable()
    end if
    ch = showhide_buttons(shown,idsuffix // "s",what,ttshown)
    changed = changed .or. ch

  end function point_table

  !> Update the stored point list of an object from the table of points
  !> xpt (fractional): the entries of list not in the table are kept,
  !> followed by the table points selected in sel.
  subroutine merge_point_list(list,xpt,sel)
    use representations, only: point_in_list
    real*8, allocatable, intent(inout) :: list(:,:)
    real*8, allocatable, intent(in) :: xpt(:,:)
    logical, intent(in) :: sel(:)

    integer :: i
    logical, allocatable :: listed(:)
    real*8, allocatable :: xkeep(:,:)

    if (.not.allocated(list)) allocate(list(3,0))
    allocate(listed(size(list,2)))
    do i = 1, size(list,2)
       listed(i) = point_in_list(xpt,list(:,i))
    end do
    xkeep = list(:,pack((/(i,i=1,size(listed))/),.not.listed))
    list = reshape((/xkeep,xpt(:,pack((/(i,i=1,size(sel))/),sel))/),(/3,size(xkeep,2)+count(sel)/))

  end subroutine merge_point_list

  !> The Show All / Hide All / Toggle Show/Hide button row over the mask
  !> shown; idsuffix makes the button IDs unique and what names the
  !> items in the tooltips. Returns whether the mask changed.
  function showhide_buttons(shown,idsuffix,what,ttshown) result(changed)
    use utils, only: iw_button, iw_tooltip
    logical, intent(inout) :: shown(:)
    character(len=*), intent(in) :: idsuffix
    character(len=*), intent(in) :: what
    logical, intent(inout) :: ttshown
    logical :: changed

    changed = .false.
    if (iw_button("Show All##showall" // idsuffix)) then
       shown = .true.
       changed = .true.
    end if
    call iw_tooltip("Show all " // what // " in the system",ttshown)
    if (iw_button("Hide All##hideall" // idsuffix,sameline=.true.)) then
       shown = .false.
       changed = .true.
    end if
    call iw_tooltip("Hide all " // what // " in the system",ttshown)
    if (iw_button("Toggle Show/Hide##toggleall" // idsuffix,sameline=.true.)) then
       shown = .not.shown
       changed = .true.
    end if
    call iw_tooltip("Toggle the show/hide status for all " // what,ttshown)

  end function showhide_buttons

  !> The Apply to Type / Apply to All button pair under the options of
  !> the selected item of a list: the first copies the style of the
  !> selected item to the other items of the same type (typename, plural)
  !> and the second to every other item (items, plural). idsuffix makes
  !> the button IDs unique. Returns 0 (no click), 1 (apply to type), or
  !> 2 (apply to all).
  function apply_style_buttons(idsuffix,typename,items,ttshown) result(imode)
    use utils, only: iw_button, iw_tooltip
    character(len=*), intent(in) :: idsuffix
    character(len=*), intent(in) :: typename
    character(len=*), intent(in) :: items
    logical, intent(inout) :: ttshown
    integer :: imode

    imode = 0
    if (iw_button("Apply to Type##applytype" // idsuffix,danger=.true.)) imode = 1
    call iw_tooltip("Apply these style options to all the " // typename,ttshown)
    if (iw_button("Apply to All##applyall" // idsuffix,danger=.true.,sameline=.true.)) imode = 2
    call iw_tooltip("Apply these style options to all the " // items // ". Options that do &
       &not apply to an item's type are left as they are.",ttshown)

  end function apply_style_buttons

  !> Draw the editrep (Object) window, symmetry-elements class. Returns true if
  !> the scene needs rendering again. ttshown = the tooltip flag.
  module function draw_editrep_symelem(w,ttshown) result(changed)
    use utils, only: iw_table_headers_row, iw_text, iw_tooltip, iw_checkbox, iw_coloredit, iw_dragfloat_real8, iw_combo_simple,&
       iw_button, iw_calcheight, iw_table_column, iw_separatortext
    use systems, only: sys
    use tools_io, only: string
    class(window), intent(inout), target :: w
    logical, intent(inout) :: ttshown
    logical :: changed

    logical :: ch, hasdir
    integer :: i, icoord, ntype, ncol, icolop, iwrite
    ! the table, for table_write_* (the measurement tables are 2-4)
    integer, parameter :: itable_symelem = 1
    integer(c_int) :: flags
    type(ImVec2) :: sz0
    character(kind=c_char,len=:), allocatable, target :: str1

    changed = .false.

    ! the symmetry-element style (element types + visibility) was refreshed by
    ! the caller if the geometry changed since the last reset
    ntype = w%rep%symelem%style%se%ntype

    ! the direction column has the axis/plane-normal indices, only for crystals
    hasdir = .not.sys(w%isys)%c%ismolecule

    !! origin (molecules only; in a crystal the element positions are calculated)
    if (sys(w%isys)%c%ismolecule) then
       call iw_separatortext("Origin",w%editrep_sec(1))
       if (w%editrep_sec(1)%open) then
          ! cartesian options only (coordtype 1/2), referred to the molecular
          ! center; the combo is 0-based, hence the +/-1 offset
          icoord = max(w%rep%symelem%coordtype,1) - 1
          call iw_text("Coordinates",alignframe=.true.)
          call iw_combo_simple("##symelemcoord","Cartesian (Å)" // c_null_char // &
             "Cartesian (bohr)" // c_null_char,icoord,changed=ch,sameline=.true.)
          if (ch .or. (icoord+1) /= w%rep%symelem%coordtype) changed = .true.
          w%rep%symelem%coordtype = icoord + 1
          call iw_tooltip("Coordinate system in which the origin is given",ttshown)
          call iw_text("Origin",alignframe=.true.)
          changed = changed .or. iw_dragfloat_real8("##originsymelem",x3=w%rep%symelem%origin,speed=0.001d0,&
             decimal=5,sameline=.true.)
          call iw_tooltip("Point all the symmetry elements pass through",ttshown)
       end if
    end if

    !! color
    call iw_separatortext("Style",w%editrep_sec(2))
    if (w%editrep_sec(2)%open) then
       changed = changed .or. iw_checkbox("Custom color##symelemcustomrgb",w%rep%symelem%usecustomrgb,&
          labelleft=.true.)
       call iw_tooltip("Color all elements with a single custom color. If off, mirror planes and glide &
          &planes have colors of their own and rotation axes are colored by rotation order. A glide &
          &plane and a screw axis also carry a dashed arrow along the translation that goes with it.",&
          ttshown)
       if (w%rep%symelem%usecustomrgb) &
          changed = changed .or. iw_coloredit("##symelemrgb",rgb=w%rep%symelem%rgb,sameline=.true.)
    end if

    !! elements
    call iw_separatortext("Elements",w%editrep_sec(3))
    if (w%rep%symelem%style%isinit .and. w%editrep_sec(3)%open) then
       call iw_text("The symmetry elements of this system. Operations lists the symmetry operations &
          &that generate each element, numbered as in the symmetry table of the View/Edit Geometry &
          &window; one operation can generate elements with different symbols.",disabled=.true.,wrap=.true.)

       ! all / none / toggle
       if (iw_button("All##symelemall")) then
          w%rep%symelem%style%shown = .true.
          changed = .true.
       end if
       call iw_tooltip("Show all symmetry elements",ttshown)
       if (iw_button("None##symelemnone",sameline=.true.)) then
          w%rep%symelem%style%shown = .false.
          changed = .true.
       end if
       call iw_tooltip("Hide all symmetry elements",ttshown)
       if (iw_button("Toggle##symelemtoggle",sameline=.true.)) then
          w%rep%symelem%style%shown = .not.w%rep%symelem%style%shown
          changed = .true.
       end if
       call iw_tooltip("Toggle the symmetry element selection",ttshown)

       ! per-element-type table
       flags = ImGuiTableFlags_None
       flags = ior(flags,ImGuiTableFlags_RowBg)
       flags = ior(flags,ImGuiTableFlags_Borders)
       flags = ior(flags,ImGuiTableFlags_ScrollY)
       flags = ior(flags,ImGuiTableFlags_SizingFixedFit)
       icolop = merge(3,2,hasdir)
       ncol = icolop + 1
       str1 = "##symelemtable" // c_null_char
       sz0%x = 0
       sz0%y = iw_calcheight(min(ntype,10)+1,0,.false.)
       if (igBeginTable(c_loc(str1),ncol,flags,sz0,0._c_float)) then
          call iw_table_column("Show",id=0)
          call iw_table_column("Symbol",id=1)
          if (hasdir) call iw_table_column("Direction",id=2)
          call iw_table_column("Operations",id=icolop)
          call iw_table_headers_row(freezetop=.true.,writemenu=iwrite,ttshown=ttshown)
          call w%table_write_begin(itable_symelem,iwrite)

          do i = 1, ntype
             call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
             if (igTableSetColumnIndex(0)) then
                if (iw_checkbox("##symelemshow" // string(i),w%rep%symelem%style%shown(i))) changed = .true.
             end if
             if (igTableSetColumnIndex(1)) call iw_text(trim(w%rep%symelem%style%se%label(i)))
             if (hasdir) then
                if (igTableSetColumnIndex(2)) call iw_text(trim(w%rep%symelem%style%se%dirlabel(i)))
             end if
             if (igTableSetColumnIndex(icolop)) &
                call iw_text(oplist_string(w%rep%symelem%style%se,i))
          end do
          call w%table_write_end(itable_symelem,"Symmetry elements")
          call igEndTable()
       end if
    end if

  end function draw_editrep_symelem

  !> Blank-separated list of the symmetry operations that generate element
  !> type it of the element list se, for the Operations column.
  function oplist_string(se,it) result(str)
    use crystalmod, only: symelem_list
    use tools_io, only: string
    type(symelem_list), intent(in) :: se
    integer, intent(in) :: it
    character(len=:), allocatable :: str

    integer :: i

    str = ""
    do i = 1, se%nop(it)
       if (i == 1) then
          str = string(se%iop(i,it))
       else
          str = str // " " // string(se%iop(i,it))
       end if
    end do

  end function oplist_string

  !> Draw the editrep window, text annotations. Returns true if the
  !> scene needs rendering again. ttshown = the tooltip flag.
  module function draw_editrep_text(w,ttshown) result(changed)
    use representations, only: textpos_screen, textpos_point, textpos_atom, textpos_bond,&
       text_delete, text_copy_style
    use utils, only: iw_table_headers_row, iw_text, iw_tooltip, iw_checkbox, iw_coloredit, iw_dragfloat_real8, iw_combo_simple,&
       iw_button, iw_calcheight, iw_inputtext, iw_close_button, iw_highlight_selectable, iw_radiobutton,&
       iw_table_column, iw_separatortext
    use systems, only: sys, sysc
    use tools_io, only: string
    use param, only: bohrtoa
    class(window), intent(inout), target :: w
    logical, intent(inout) :: ttshown
    logical :: changed

    logical :: ch, ok, okp, ldum, focus
    integer :: i, iview, isel, idel, ipl, iplpick, imode
    real*8 :: xc(3)
    integer(c_int) :: flags
    type(ImVec2) :: sz0
    character(kind=c_char,len=:), allocatable, target :: str1

    ! names of the placements (textpos_*), for the table and the Apply to Type tooltip
    character(len=11), parameter :: placename(0:3) = (/"on-screen  ","3D position",&
       "atom       ","bond       "/)

    ! initialize
    changed = .false.
    iview = w%anchor_view()

    ! handle a pending atom pick commanded to the parent view
    if (w%editrep_pick_item > 0) then
       ok = (w%editrep_pick_item <= w%rep%text%ntext)
       if (ok) ok = (win(iview)%viewmode_owner_is(w%id)) .and.&
          .not.w%editrep_pick%is_stale(sysc(w%isys)%timelastchange_geometry)
       if (.not.ok) then
          ! the item was deleted, another window took over the pick, or the
          ! geometry changed (stale cell-atom ids): cancel
          call win(iview)%viewmode_release_forced(w%id)
          w%editrep_pick_item = 0
       elseif (win(iview)%viewmode >= 0) then
          ! the pick finished
          i = w%editrep_pick_item
          iplpick = w%rep%text%t(i)%placement
          ! the delivery has to be the kind of anchor the item still wants:
          ! the placement can be changed while the pick is out
          if (win(iview)%vmdata%bidx(1) > 0 .and. iplpick == textpos_bond) then
             ! a bond: its two atom images anchor the text
             w%rep%text%t(i)%idx1 = win(iview)%vmdata%bidx(1:4)
             w%rep%text%t(i)%idx2 = win(iview)%vmdata%bidx(5:8)
             changed = .true.
          elseif (win(iview)%vmdata%idx(1) > 0 .and. iplpick == textpos_atom) then
             ! an atom
             w%rep%text%t(i)%idx1 = win(iview)%vmdata%idx(1:4)
             changed = .true.
          elseif (win(iview)%vmdata%flag == 1 .and. win(iview)%vmdata%bidx(1) == 0 .and.&
             iplpick == textpos_point) then
             ! a 3D position: the clicked atom, or the empty-space click
             ! unprojected onto the plane of the scene center. A bond delivery
             ! (the placement was changed while a bond pick was out) carries no
             ! click position, so it is left to be discarded below
             call view_pick_point(iview,w%isys,xc,okp)
             if (okp) then
                if (sys(w%isys)%c%ismolecule) then
                   w%rep%text%t(i)%pos = (xc + sys(w%isys)%c%molx0) * bohrtoa
                else
                   w%rep%text%t(i)%pos = sys(w%isys)%c%c2x(xc)
                end if
                changed = .true.
             end if
          elseif (win(iview)%vmdata%flag == 1 .and. win(iview)%vmdata%bidx(1) == 0 .and.&
             iplpick == textpos_screen) then
             ! an on-screen position: the click as a fraction of the view window
             call view_texpos_to_winfrac(iview,win(iview)%vmdata%xpos,w%rep%text%t(i)%winpos)
             changed = .true.
          end if
          ! the pick is over either way; nothing delivered means it was cancelled
          w%editrep_pick_item = 0
          win(iview)%vmdata%idx = 0
          win(iview)%vmdata%bidx = 0
          win(iview)%vmdata%flag = 0
       end if
    end if

    ! the toolbar, which edits the texts in the view: select, remove,
    ! and one tool per placement
    if (iview > 0) &
       call w%editrep_toolbar(ttshown)

    ! table of text items
    call iw_separatortext("Texts",w%editrep_sec(1))
    idel = 0
    if (w%editrep_sec(1)%open) then
       flags = ImGuiTableFlags_None
       flags = ior(flags,ImGuiTableFlags_RowBg)
       flags = ior(flags,ImGuiTableFlags_Borders)
       flags = ior(flags,ImGuiTableFlags_ScrollY)
       flags = ior(flags,ImGuiTableFlags_SizingFixedFit)
       str1 = "##texttable" // c_null_char
       sz0%x = 0
       sz0%y = iw_calcheight(min(w%rep%text%ntext,5)+1,0,.false.)
       if (igBeginTable(c_loc(str1),4,flags,sz0,0._c_float)) then
          call iw_table_column("",id=0,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_column("Show",id=1,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_column("Text",id=2,flags=ImGuiTableColumnFlags_WidthStretch)
          call iw_table_column("Placement",id=3,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_headers_row(freezetop=.true.)

          do i = 1, w%rep%text%ntext
             call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
             ! delete button
             if (igTableSetColumnIndex(0)) then
                call igAlignTextToFramePadding()
                if (iw_close_button("##textdel" // string(i))) idel = i
                call iw_tooltip("Remove this text",ttshown)
             end if
             ! shown checkbox
             if (igTableSetColumnIndex(1)) then
                if (iw_checkbox("##textshow" // string(i),w%rep%text%t(i)%shown)) changed = .true.
                call iw_tooltip("Toggle show/hide this text",ttshown)
             end if
             ! the text (first line only; edited in the box below the table)
             if (igTableSetColumnIndex(2)) then
                call iw_text(first_line(w%rep%text%t(i)%str),alignframe=.true.)
             end if
             ! placement summary; a row-spanning selectable picks the edited item,
             ! and the row being edited is shown highlighted
             if (igTableSetColumnIndex(3)) then
                call iw_text(trim(placename(w%rep%text%t(i)%placement)),alignframe=.true.)
                ldum = iw_highlight_selectable("##textsel" // string(i),clicked=ch,&
                   selected=(i == w%rep%text%isel))
                if (ch) w%rep%text%isel = i
             end if
          end do
          call igEndTable()
       end if
    end if

    ! process a deletion, dropping a mouse drag on the texts in the view
    if (idel > 0) then
       call text_delete(w%rep%text,idel)
       if (iview > 0) then
          if (win(iview)%annot%rref%same(w%rref) .and. win(iview)%oe%op == objop_move) &
             win(iview)%oe%op = objop_none
       end if
       if (w%editrep_pick_item == idel) then
          ! cancel a pick pending on the deleted item
          call win(iview)%viewmode_release_forced(w%id)
          w%editrep_pick_item = 0
       elseif (w%editrep_pick_item > idel) then
          w%editrep_pick_item = w%editrep_pick_item - 1
       end if
       changed = .true.
    end if

    !! section for changing the selected text; a text placed or
    !! double-clicked in the view asks for the keyboard (an old request,
    !! made while this window was not drawn, is dropped)
    focus = (w%editrep_focustext >= 0 .and. igGetFrameCount() - w%editrep_focustext <= 2)
    w%editrep_focustext = -1
    if (w%rep%text%isel >= 1 .and. w%rep%text%isel <= w%rep%text%ntext) then
       isel = w%rep%text%isel

       ! the text, edited in a multiline box (opened for a focus request)
       if (focus) w%editrep_sec(2)%open = .true.
       call iw_separatortext("Text",w%editrep_sec(2))
       if (w%editrep_sec(2)%open) then
          if (focus) call igSetWindowFocus_Nil()
          if (iw_inputtext("##textstredit",bufsize=4095,texta=w%rep%text%t(isel)%str,nlines=3,&
             grabfocus=focus,selectall=.true.)) changed = .true.
          call iw_tooltip("Text of the selected annotation (multiple lines allowed)",ttshown)
       end if

       ! placement
       call iw_separatortext("Placement",w%editrep_sec(3))
       ipl = w%rep%text%t(isel)%placement
       if (w%editrep_sec(3)%open) then
          call iw_text("Anchor",alignframe=.true.)
          call iw_combo_simple("##textplacement","On-screen" // c_null_char // "3D position" // c_null_char //&
             "Atom" // c_null_char // "Bond" // c_null_char,ipl,changed=ch,sameline=.true.)
          changed = changed .or. ch
          w%rep%text%t(isel)%placement = ipl
          call iw_tooltip("Place the text: anchored to the view (on-screen), at a &
             &3D position in the system, or tied to an atom or a bond",ttshown)

          if (ipl == textpos_screen) then
             call iw_text("Position",alignframe=.true.)
             ch = iw_dragfloat_real8("##textwinpos",x2=w%rep%text%t(isel)%winpos,&
                speed=0.005d0,min=0d0,max=1d0,decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
             call iw_tooltip("Position of the text in the viewport, as fractions of the window &
                &size from the left and bottom borders",ttshown)
             changed = changed .or. ch
             call text_pick_button("textpickwinpos",vm_pick_atom,"Pick the on-screen position for the text",&
                "Click, then pick the position in the view window",acceptempty=.true.,sameline=.true.)
             call iw_text("Draw",alignframe=.true.)
             ch = iw_radiobutton("In front##textfront",bool=w%rep%text%t(isel)%infront,&
                boolval=.true.,sameline=.true.)
             call iw_tooltip("Draw the text in front of the scene",ttshown)
             changed = changed .or. ch
             ch = iw_radiobutton("Behind##textbehind",bool=w%rep%text%t(isel)%infront,&
                boolval=.false.,sameline=.true.)
             call iw_tooltip("Draw the text behind the scene",ttshown)
             changed = changed .or. ch
          elseif (ipl == textpos_point) then
             call iw_text("Position",alignframe=.true.)
             ch = iw_dragfloat_real8("##textpos",x3=w%rep%text%t(isel)%pos,&
                speed=0.001d0,decimal=5,sameline=.true.)
             if (sys(w%isys)%c%ismolecule) then
                call iw_tooltip("Position of the text (Cartesian coordinates, Å)",ttshown)
             else
                call iw_tooltip("Position of the text (fractional coordinates)",ttshown)
             end if
             changed = changed .or. ch
             call text_pick_button("textpickpos",vm_pick_atom,"Pick the text position",&
                "Click, then pick the position in the view window: an atom to use its &
                &position, or empty space for the clicked point on the plane through the &
                &scene center",acceptempty=.true.,sameline=.true.)
          elseif (ipl == textpos_atom) then
             call iw_text("Atom",alignframe=.true.)
             call text_pick_button("textpickatom",vm_pick_atom,"Pick the atom to anchor the text to",&
                "Click, then pick the anchor atom in the view window",sameline=.true.)
             call anchor_atom_button(w%rep%text%t(isel)%idx1,"##textanchor1","Anchor atom of the text")
          else ! textpos_bond
             call iw_text("Bond",alignframe=.true.)
             call text_pick_button("textpickbond",vm_pick_bond,"Pick the bond to anchor the text to",&
                "Click, then pick the bond in the view window",sameline=.true.)
             call anchor_atom_button(w%rep%text%t(isel)%idx1,"##textanchor1",&
                "First atom of the anchor bond")
             call anchor_atom_button(w%rep%text%t(isel)%idx2,"##textanchor2",&
                "Second atom of the anchor bond")
          end if

          ! 3D placements: on-screen offset from the anchor and depth toggle
          if (ipl /= textpos_screen) then
             call iw_text("Offset (Å)",alignframe=.true.)
             ch = iw_dragfloat_real8("##textoffset",x2=w%rep%text%t(isel)%offset,&
                speed=0.01d0,decimal=2,sameline=.true.)
             call iw_tooltip("Offset of the text from its anchor, in on-screen (in-plane) coordinates",ttshown)
             changed = changed .or. ch
             ch = iw_checkbox("Depth##textdepth",w%rep%text%t(isel)%depth,labelleft=.true.,gap=.true.)
             call iw_tooltip("The text is hidden by objects in front of it. If unchecked, the &
                &text is drawn on top of all objects.",ttshown)
             changed = changed .or. ch
          end if
       end if

       ! style
       call iw_separatortext("Style",w%editrep_sec(4))
       if (w%editrep_sec(4)%open) then
          call iw_text("Size",alignframe=.true.)
          ch = iw_dragfloat_real8("##textscale",x1=w%rep%text%t(isel)%scale,&
             speed=0.01d0,min=0.05d0,max=10d0,decimal=2,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
          call iw_tooltip("Size of the text",ttshown)
          changed = changed .or. ch
          call iw_text("Color",alignframe=.true.,gap=.true.)
          ch = iw_coloredit("##textcolor",rgb=w%rep%text%t(isel)%rgb,sameline=.true.)
          call iw_tooltip("Color of the text",ttshown)
          changed = changed .or. ch
          ch = iw_checkbox("Scale with zoom##textzoom",w%rep%text%t(isel)%scalewithzoom,labelleft=.true.,&
             gap=.true.)
          call iw_tooltip("Whether the text size scales when zooming in and out, or stays &
             &at a constant on-screen size",ttshown)
          changed = changed .or. ch

          ! apply these style options to the texts with this placement, or to all
          imode = apply_style_buttons("text","texts with " // trim(placename(ipl)) // " placement",&
             "texts",ttshown)
          if (imode > 0) then
             do i = 1, w%rep%text%ntext
                if (i == isel .or. (imode == 1 .and. w%rep%text%t(i)%placement /= ipl)) cycle
                call text_copy_style(w%rep%text%t(i),w%rep%text%t(isel))
             end do
             changed = .true.
          end if
       end if
    end if

  contains
    !> Draw the Pick button for the placement of the selected text: arms a
    !> pick of mode mode (vm_pick_atom or vm_pick_bond) in the anchor view
    !> that fills the anchor or the position of the item. id is the ImGui
    !> id suffix, msg the prompt shown in the view bar, and tt the button
    !> tooltip; acceptempty makes an empty-space click deliver a position
    !> instead of cancelling. The result is received at the top of this
    !> routine. One pick can be pending at a time.
    subroutine text_pick_button(id,mode,msg,tt,acceptempty,sameline)
      character(len=*), intent(in) :: id, msg, tt
      integer, intent(in) :: mode
      logical, intent(in), optional :: acceptempty, sameline

      logical :: aempty, sline

      aempty = .false.
      if (present(acceptempty)) aempty = acceptempty
      sline = .false.
      if (present(sameline)) sline = sameline

      if (iw_button("Pick##" // id,sameline=sline,disabled=(w%editrep_pick_item > 0))) then
         w%editrep_pick_item = isel
         call w%editrep_pick%arm()
         call win(iview)%viewmode_set_forced(mode,msg,w%id,acceptempty=aempty)
      end if
      call iw_tooltip(tt,ttshown)

    end subroutine text_pick_button

    !> First line of a text (with a continuation mark if there are more lines).
    function first_line(str) result(s)
      character(len=*), intent(in) :: str
      character(len=:), allocatable :: s
      integer :: idx
      idx = index(str,new_line('a'))
      if (idx > 0) then
         s = str(1:idx-1) // " (...)"
      else
         s = str
      end if
    end function first_line

    !> Inert colored button naming the anchor atom idx, in the atom color
    !> and the species+cell-index form the rest of the GUI uses ("?" when
    !> the anchor is unset or no longer names a cell atom). idn is the
    !> ImGui id suffix, the anchors of one item being told apart by it,
    !> and tt the button tooltip.
    subroutine anchor_atom_button(idx,idn,tt)
      integer(c_int), intent(in) :: idx(4)
      character(len=*), intent(in) :: idn, tt

      logical :: ldum2

      ldum2 = draw_anchor_button(iview,w%isys,idx,idn,sameline=.true.,inert=.true.)
      call iw_tooltip(tt,ttshown)

    end subroutine anchor_atom_button

  end function draw_editrep_text

  !> Draw the editrep (Object) window, measurements class. Returns true if the
  !> scene needs rendering again. ttshown = the tooltip flag.
  module function draw_editrep_measure(w,ttshown) result(changed)
    use representations, only: measurement_item, measure_delete
    use utils, only: iw_table_headers_row, iw_text, iw_tooltip, iw_checkbox, iw_coloredit, iw_dragfloat_real8, iw_button,&
       iw_calcheight, iw_close_button, iw_intstepper, iw_highlight_selectable,&
       iw_table_column, iw_begintabitem, iw_separatortext
    use keybindings, only: get_bind_keyname, BIND_NAV_MEASURE, BIND_NAV_MEASURE_TOGGLE
    use systems, only: sys, sysc
    use tools_io, only: string
    use param, only: pi, bohrtoa
    use interfaces_glfw, only: glfwGetTime
    class(window), intent(inout), target :: w
    logical, intent(inout) :: ttshown
    logical :: changed

    integer(c_int) :: flags
    integer :: idel, k, iview, i, itab
    logical :: ok
    type(ImVec2) :: sz0
    character(kind=c_char,len=:), allocatable, target :: str1

    changed = .false.
    idel = 0
    iview = w%anchor_view()

    ! keep the selected item in range
    if (w%rep%measure%isel > w%rep%measure%nitem) w%rep%measure%isel = w%rep%measure%nitem
    if (w%rep%measure%isel < 0) w%rep%measure%isel = 0

    ! handle a pending atom pick commanded to the parent view: when the user
    ! clicks an atom button in a table, the view enters pick mode and the picked
    ! atom replaces that measurement atom (mirrors the text-anchor pick above)
    if (w%editrep_pick_item > 0) then
       ok = (w%editrep_pick_item <= w%rep%measure%nitem)
       if (ok) ok = (win(iview)%viewmode_owner_is(w%id)) .and.&
          .not.w%editrep_pick%is_stale(sysc(w%isys)%timelastchange_geometry)
       if (.not.ok) then
          ! the item was deleted, another window took over the pick, or the
          ! geometry changed (stale cell-atom ids): cancel
          call win(iview)%viewmode_release_forced(w%id)
          w%editrep_pick_item = 0
          w%editrep_pick_slot = 0
       elseif (win(iview)%viewmode >= 0) then
          ! the pick finished: replace the atom if one was picked (else cancelled)
          i = w%editrep_pick_item
          k = w%editrep_pick_slot
          if (win(iview)%vmdata%bidx(1) > 0) then
             ! a bond: its two atom images become the ends of the distance
             if (w%rep%measure%item(i)%n == 2) then
                call w%rep%measure%item(i)%set_anchor(1,w%isys,win(iview)%vmdata%bidx(1:4))
                call w%rep%measure%item(i)%set_anchor(2,w%isys,win(iview)%vmdata%bidx(5:8))
                changed = .true.
             end if
          elseif (win(iview)%vmdata%idx(1) > 0 .and. k >= 1 .and. k <= w%rep%measure%item(i)%n) then
             call w%rep%measure%item(i)%set_anchor(k,w%isys,win(iview)%vmdata%idx(1:4))
             changed = .true.
          end if
          w%editrep_pick_item = 0
          w%editrep_pick_slot = 0
          win(iview)%vmdata%idx = 0
          win(iview)%vmdata%bidx = 0
       end if
    end if

    ! the toolbar, which makes and edits the measurements in the view:
    ! select, remove, and one tool per kind
    if (iview > 0) &
       call w%editrep_toolbar(ttshown)

    ! usage hint
    call iw_separatortext("Measurements",w%editrep_sec(1))
    if (w%editrep_sec(1)%open) then
       call iw_text("Measure with the toolbar: pick the atoms in the view window, two for a "//&
          "distance (or a bond), three for an angle (the second atom is the vertex), four for a "//&
          "dihedral. In navigation, "//trim(get_bind_keyname(BIND_NAV_MEASURE))//" selects atoms and "//&
          trim(get_bind_keyname(BIND_NAV_MEASURE_TOGGLE))//" on the last atom, or on empty space, "//&
          "adds the measurement to the first measurements object; the same click again removes it.",&
          disabled=.true.,wrap=.true.)

       ! a measurement selected elsewhere (the view) brings up its tab
       itab = 0
       if (w%rep%measure%isel /= w%lastselected) then
          if (w%rep%measure%isel >= 1) itab = w%rep%measure%item(w%rep%measure%isel)%n
          w%lastselected = w%rep%measure%isel
       end if
       ! one tab per category: a selectable table, then the options for the
       ! selected row underneath
       str1 = "##editrepmeasuretabbar" // c_null_char
       flags = ImGuiTabBarFlags_None
       if (igBeginTabBar(c_loc(str1),flags)) then
          if (iw_begintabitem("Distances##editrepmeasure_disttab",flags=tabflags(2))) then
             call cat_table(2,"dist")
             call item_options(2)
             call igEndTabItem()
          end if
          if (iw_begintabitem("Angles##editrepmeasure_angtab",flags=tabflags(3))) then
             call cat_table(3,"ang")
             call item_options(3)
             call igEndTabItem()
          end if
          if (iw_begintabitem("Dihedrals##editrepmeasure_dihtab",flags=tabflags(4))) then
             call cat_table(4,"dih")
             call item_options(4)
             call igEndTabItem()
          end if
          call igEndTabBar()
       end if
    end if

    ! process a deletion (global item index), dropping a mouse drag on the
    ! measurements in the view
    if (idel > 0) then
       call measure_delete(w%rep%measure,idel)
       w%lastselected = w%rep%measure%isel ! the same selection: the tab stays
       if (iview > 0) then
          if (win(iview)%annot%rref%same(w%rref) .and. win(iview)%oe%op /= objop_none) &
             win(iview)%oe%op = objop_none
       end if
       ! keep a pending atom pick bound to the right item (or cancel it if that
       ! item was the one deleted), so the pick can't commit to the wrong row
       if (w%editrep_pick_item == idel) then
          call win(iview)%viewmode_release_forced(w%id)
          w%editrep_pick_item = 0
          w%editrep_pick_slot = 0
       elseif (w%editrep_pick_item > idel) then
          w%editrep_pick_item = w%editrep_pick_item - 1
       end if
       changed = .true.
    end if

  contains

    !> Flags of the tab of the measurements with n atoms: selected if the
    !> selection moved to one of them.
    function tabflags(n) result(fl)
      integer, intent(in) :: n
      integer(c_int) :: fl

      fl = ImGuiTabItemFlags_None
      if (itab == n) fl = ImGuiTabItemFlags_SetSelected

    end function tabflags

    !> Draw the table of measurement items of the given category (ncat
    !> = number of atoms: 2 distances, 3 angles, 4 dihedrals). Every
    !> atom is a colored button that commands the view into pick mode
    !> to replace it. Every row has the value and is selectable (sets
    !> that editor).
    subroutine cat_table(ncat,tabidn)
      integer, intent(in) :: ncat
      character(len=*), intent(in) :: tabidn

      integer(c_int) :: tflags
      integer :: i, k, nrow, ncol, icvalue, iwrite
      logical :: ch, ldum

      ! count items of this category (for the table height)
      nrow = 0
      do i = 1, w%rep%measure%nitem
         if (w%rep%measure%item(i)%n == ncat) nrow = nrow + 1
      end do

      ! columns: delete, show, one button per atom (ncat of them), value
      ncol = ncat + 3
      icvalue = ncat + 2

      tflags = ImGuiTableFlags_None
      tflags = ior(tflags,ImGuiTableFlags_RowBg)
      tflags = ior(tflags,ImGuiTableFlags_Borders)
      tflags = ior(tflags,ImGuiTableFlags_ScrollY)
      tflags = ior(tflags,ImGuiTableFlags_SizingFixedFit)
      str1 = "##measuretable" // tabidn // c_null_char
      sz0%x = 0
      sz0%y = iw_calcheight(min(nrow,6)+1,0,.false.)
      if (igBeginTable(c_loc(str1),ncol,tflags,sz0,0._c_float)) then
         call iw_table_column("",id=0,flags=ImGuiTableColumnFlags_WidthFixed)
         call iw_table_column("Show",id=1,flags=ImGuiTableColumnFlags_WidthFixed)
         do k = 1, ncat
            call iw_table_column("Atom " // string(k),id=k+1,flags=ImGuiTableColumnFlags_WidthFixed)
         end do
         call iw_table_column("Value",id=icvalue,flags=ImGuiTableColumnFlags_WidthStretch)
         call iw_table_headers_row(freezetop=.true.,writemenu=iwrite,ttshown=ttshown)
         ! (the table id is the number of atoms: 2-4; 1 is symmetry elements)
         call w%table_write_begin(ncat,iwrite)

         do i = 1, w%rep%measure%nitem
            if (w%rep%measure%item(i)%n /= ncat) cycle
            call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
            ! delete button
            if (igTableSetColumnIndex(0)) then
               call igAlignTextToFramePadding()
               if (iw_close_button("##measuredel" // tabidn // string(i))) idel = i
               call iw_tooltip("Remove this measurement",ttshown)
            end if
            ! shown checkbox
            if (igTableSetColumnIndex(1)) then
               if (iw_checkbox("##measureshow" // tabidn // string(i),w%rep%measure%item(i)%shown)) &
                  changed = .true.
               call iw_tooltip("Toggle show/hide this measurement",ttshown)
            end if
            ! one colored atom button per atom
            do k = 1, ncat
               if (igTableSetColumnIndex(k+1)) &
                  call atom_button(i,k,"##a" // string(k) // tabidn // string(i))
            end do
            ! value, plus a row-spanning selectable that picks the edited item
            if (igTableSetColumnIndex(icvalue)) then
               call iw_text(item_value_str(w%rep%measure%item(i)),alignframe=.true.)
               ldum = iw_highlight_selectable("##measuresel" // tabidn // string(i),&
                  clicked=ch,selected=(i == w%rep%measure%isel))
               if (ch) w%rep%measure%isel = i
            end if
         end do
         call w%table_write_end(ncat,"Measurements (" // string(ncat) // " atoms)")
         call igEndTable()
      end if
    end subroutine cat_table

    !> Draw the per-item options for the selected measurement, underneath its
    !> table, but only when the selected item belongs to this category (ncat).
    subroutine item_options(ncat)
      integer, intent(in) :: ncat

      integer :: is, j, imode
      integer(c_int) :: idec

      character(len=9), parameter :: catname(2:4) = (/"distances","angles   ","dihedrals"/)

      is = w%rep%measure%isel
      if (is < 1 .or. is > w%rep%measure%nitem) return
      if (w%rep%measure%item(is)%n /= ncat) return

      associate (it => w%rep%measure%item(is))
         ! color (the table has no color column for any category)
         call iw_text("Color",alignframe=.true.)
         changed = changed .or. iw_coloredit("##measureitemcol",rgb=it%rgb,sameline=.true.)
         call iw_tooltip("Color of this measurement",ttshown)
         ! decimals
         idec = int(it%ndec,c_int)
         call iw_text("Decimals",alignframe=.true.,gap=.true.)
         ! the tooltip goes on the stepper: a plain text has no item id, so a
         ! delayed (ttshown) tooltip attached to it never fires
         if (iw_intstepper("measureitemdec",idec,minval=0_c_int,maxval=8_c_int,sameline=.true.,&
            tooltip="Decimal places shown for this value")) then
            it%ndec = idec
            changed = .true.
         end if
         ! segment/arm/edge radius
         call iw_text("Segment radius (Å)",alignframe=.true.,gap=.true.)
         changed = changed .or. iw_dragfloat_real8("##measureitemrad",&
            x1=it%rad,speed=0.001d0,min=0.005d0,max=1d0,scale=bohrtoa,decimal=3,sameline=.true.,&
            flags=ImGuiSliderFlags_AlwaysClamp)
         call iw_tooltip("Radius of the segments, arms, and dihedral edges",ttshown)
         ! distances: a bond fills both ends in one pick, then the line style
         if (ncat == 2) then
            changed = changed .or. iw_checkbox("Dashed line##measureitemdash",it%dashed,labelleft=.true.)
            call iw_tooltip("Draw the segment as a dashed line instead of a solid one",ttshown)
            if (it%dashed) then
               call iw_text("Dash length (Å)",alignframe=.true.,gap=.true.)
               changed = changed .or. iw_dragfloat_real8("##measureitemdashlen",&
                  x1=it%dashlen,speed=0.005d0,min=0.02d0,max=5d0,scale=bohrtoa,decimal=2,sameline=.true.,&
                  flags=ImGuiSliderFlags_AlwaysClamp)
               call iw_tooltip("Length of each dash (and gap) along the segment",ttshown)
            end if
            changed = changed .or. iw_checkbox("Orient label along segment##measureitemorient",it%orient,&
               labelleft=.true.)
            call iw_tooltip("Run the label along the segment; if unchecked, keep it horizontal",ttshown)
         end if
         ! sector (angles and dihedrals)
         if (ncat >= 3) then
            call iw_text("Sector radius (Å)",alignframe=.true.)
            changed = changed .or. iw_dragfloat_real8("##measureitemsrad",&
               x1=it%sectorrad,speed=0.01d0,min=0.05d0,max=10d0,scale=bohrtoa,decimal=2,sameline=.true.,&
               flags=ImGuiSliderFlags_AlwaysClamp)
            call iw_tooltip("Radius of the angle/dihedral sector",ttshown)
            call iw_text("Sector opacity",alignframe=.true.,gap=.true.)
            changed = changed .or. iw_dragfloat_real8("##measureitemsalpha",&
               x1=it%sectoralpha,speed=0.01d0,min=0d0,max=1d0,decimal=2,sameline=.true.,&
               flags=ImGuiSliderFlags_AlwaysClamp)
            call iw_tooltip("Opacity of the angle/dihedral sector",ttshown)
         end if
         ! plane opacity and extension (dihedrals)
         if (ncat == 4) then
            call iw_text("Plane opacity",alignframe=.true.)
            changed = changed .or. iw_dragfloat_real8("##measureitempalpha",&
               x1=it%planealpha,speed=0.01d0,min=0d0,max=1d0,decimal=2,sameline=.true.,&
               flags=ImGuiSliderFlags_AlwaysClamp)
            call iw_tooltip("Opacity of the dihedral planes",ttshown)
            call iw_text("Plane extension (%)",alignframe=.true.,gap=.true.)
            changed = changed .or. iw_dragfloat_real8("##measureitempext",&
               x1=it%planeext,speed=1d0,min=0d0,max=100d0,scale=100d0,decimal=0,sameline=.true.,&
               flags=ImGuiSliderFlags_AlwaysClamp)
            call iw_tooltip("How far each plane rectangle extends beyond the atoms, "//&
               "as a percentage of its size on each side",ttshown)
         end if
         ! label size and scaling: constant on-screen size, or scaling with the system
         call iw_text("Label size",alignframe=.true.)
         changed = changed .or. iw_dragfloat_real8("##measureitemtscale",&
            x1=it%textscale,speed=0.01d0,min=0.05d0,max=10d0,decimal=2,sameline=.true.,&
            flags=ImGuiSliderFlags_AlwaysClamp)
         call iw_tooltip("Size of the numeric label",ttshown)
         changed = changed .or. iw_checkbox("Scale with system size##measureitemscsys",it%scalesystem,&
            labelleft=.true.,gap=.true.)
         call iw_tooltip("Checked: the label scales with the system (grows when zooming in). "//&
            "Unchecked: it keeps a constant, legible on-screen size for any system size.",ttshown)
         ! in-plane (screen-relative) offset of the label from its anchor
         call iw_text("Label offset (Å)",alignframe=.true.)
         changed = changed .or. iw_dragfloat_real8("##measureitemoffset",&
            x2=it%offset,speed=0.01d0,decimal=2,sameline=.true.)
         call iw_tooltip("Offset of the label from its anchor, in the screen plane (angstrom)",ttshown)
         ! distances: a bond fills both ends in one pick
         if (ncat == 2) then
            if (iw_button("Pick Bond##measurepickbond",disabled=(w%editrep_pick_item > 0))) then
               w%editrep_pick_item = is
               w%editrep_pick_slot = 0 ! a bond fills both ends, not one slot
               call w%editrep_pick%arm()
               call win(iview)%viewmode_set_forced(vm_pick_bond,&
                  "Pick the bond to measure",w%id)
            end if
            call iw_tooltip("Click, then pick a bond in the view window: its two atoms become&
               & the ends of this distance",ttshown)
         end if
         ! apply these style options to the measurements in this tab, or to all
         imode = apply_style_buttons("measure",trim(catname(ncat)),"measurements",ttshown)
         if (imode > 0) then
            do j = 1, w%rep%measure%nitem
               if (j == is .or. (imode == 1 .and. w%rep%measure%item(j)%n /= ncat)) cycle
               call w%rep%measure%item(j)%copy_style(it)
            end do
            changed = .true.
         end if
      end associate
    end subroutine item_options

    !> Draw a button for atom islot of measurement item iitem (cell
    !> atom id + lattice vector), tinted with its color in the parent
    !> view. Label = species name + cell id ("?" if the atom is
    !> stale). Clicking it commands the parent view into pick mode.
    subroutine atom_button(iitem,islot,idn)
      integer, intent(in) :: iitem, islot
      character(len=*), intent(in) :: idn

      logical :: clicked
      character(len=:), allocatable :: lbl

      clicked = draw_anchor_button(iview,w%isys,w%rep%measure%item(iitem)%idx(:,islot),idn,&
         disabled=(w%editrep_pick_item > 0),lbl=lbl,stamp=w%rep%measure%item(iitem)%stamp(islot))
      if (w%rep%measure%item(iitem)%idx(1,islot) < 0) then
         call iw_tooltip("Critical point " // lbl // " (click to pick an atom to replace it in the view)",ttshown)
      else
         call iw_tooltip("Atom " // lbl // " (click to pick a replacement in the view)",ttshown)
      end if

      ! command the parent view into pick mode; the poll at the top of
      ! draw_editrep_measure commits the picked atom into this slot
      if (clicked) then
         w%editrep_pick_item = iitem
         w%editrep_pick_slot = islot
         call w%editrep_pick%arm()
         call win(iview)%viewmode_set_forced(vm_pick_atom,&
            "Pick the replacement atom",w%id)
      end if
    end subroutine atom_button

    !> Current value of a measurement, formatted with units (or "(stale)" if an
    !> anchor atom no longer exists).
    function item_value_str(item) result(s)
      type(measurement_item), intent(in) :: item
      character(len=:), allocatable :: s
      real*8 :: f(3,4), val
      if (.not.item%anchors_xfrac(w%isys,f)) then
         s = "(stale)"
         return
      end if
      if (item%n == 2) then
         val = sys(w%isys)%c%distance(f(:,1),f(:,2)) * bohrtoa
         s = string(val,'f',decimal=item%ndec) // " Å"
      elseif (item%n == 3) then
         val = sys(w%isys)%c%angle(f(:,1),f(:,2),f(:,3)) * 180d0 / pi
         s = string(val,'f',decimal=item%ndec) // "°"
      else
         val = sys(w%isys)%c%dihedral(f(:,1),f(:,2),f(:,3),f(:,4)) * 180d0 / pi
         s = string(val,'f',decimal=item%ndec) // "°"
      end if
    end function item_value_str

  end function draw_editrep_measure

  !> Draw the editrep window, shapes class. Returns true if the scene needs
  !> rendering again.
  module function draw_editrep_shapes(w,ttshown) result(changed)
    use representations, only: rep_shape, shapekind_sphere, shapekind_box, shapekind_arrow,&
       shapekind_cone, shapekind_NUM, shapekind_name, shapekind_combostr,&
       shape_size_def, shape_edge_def, arrow_length_def, arrow_radius_def, shapes_delete,&
       shape_copy_style, shape_proportions
    use utils, only: iw_table_headers_row, iw_text, iw_tooltip, iw_checkbox, iw_coloredit,&
       iw_dragfloat_real8, iw_dragfloat_realc, iw_combo_simple, iw_button, iw_calcheight,&
       iw_close_button, iw_highlight_selectable, iw_table_column, iw_separatortext
    use systems, only: sys
    use tools_io, only: string, lower
    use param, only: bohrtoa
    class(window), intent(inout), target :: w
    logical, intent(inout) :: ttshown
    logical :: changed

    logical :: ch, ldum
    integer :: i, k, iview, isel, idel, ikind, istat, ndec, imode
    real*8 :: xc(3), xdsp(3)
    integer(c_int) :: flags
    type(ImVec2) :: sz0
    character(kind=c_char,len=:), allocatable, target :: str1
    character(len=:), allocatable :: strunit

    ! initialize
    changed = .false.
    iview = w%anchor_view()

    ! positions are shown the way the atomic coordinates are shown elsewhere:
    ! fractional in a crystal, cartesian angstrom in a molecule
    if (sys(w%isys)%c%ismolecule) then
       strunit = "Å"
       ndec = 4
    else
       strunit = "fractional"
       ndec = 6
    end if

    ! handle a pending position pick commanded to the parent view
    if (w%editrep_pick_item > 0) then
       if (w%editrep_pick_item > w%rep%shapes%nshape) then
          ! the shape was deleted under the pick
          call win(iview)%viewmode_release_forced(w%id)
          w%editrep_pick_item = 0
       else
          call view_pick_result(iview,w%id,w%isys,w%editrep_pick,istat,xc)
          if (istat == ipick_point) then
             ! the shapes are anchored in the absolute frame
             if (sys(w%isys)%c%ismolecule) xc = xc + sys(w%isys)%c%molx0
             associate (sh => w%rep%shapes%shape(w%editrep_pick_item))
               if (w%editrep_pick_slot == 0) then
                  ! the anchor: the end points stay where they are, so the
                  ! vectors to them absorb the move (a sphere has none)
                  if (sh%kind == shapekind_box) then
                     do k = 1, 3
                        sh%v(:,k) = sh%v(:,k) + sh%x1 - xc
                     end do
                  elseif (sh%kind /= shapekind_sphere) then
                     sh%v(:,1) = sh%v(:,1) + sh%x1 - xc
                  end if
                  sh%x1 = xc
               else
                  ! an end point: only that vector changes
                  sh%v(:,w%editrep_pick_slot) = xc - sh%x1
               end if
             end associate
             changed = .true.
          end if
          if (istat /= ipick_pending) w%editrep_pick_item = 0
       end if
    end if

    ! the toolbar, which edits the shapes in the view: select, remove,
    ! and one tool per kind of shape
    if (iview > 0) &
       call w%editrep_toolbar(ttshown)

    ! table of shapes
    call iw_separatortext("3D shapes",w%editrep_sec(1))
    idel = 0
    if (w%editrep_sec(1)%open) then
       flags = ImGuiTableFlags_None
       flags = ior(flags,ImGuiTableFlags_RowBg)
       flags = ior(flags,ImGuiTableFlags_Borders)
       flags = ior(flags,ImGuiTableFlags_ScrollY)
       flags = ior(flags,ImGuiTableFlags_SizingFixedFit)
       str1 = "##shapestable" // c_null_char
       sz0%x = 0
       sz0%y = iw_calcheight(min(w%rep%shapes%nshape,5)+1,0,.false.)
       if (igBeginTable(c_loc(str1),4,flags,sz0,0._c_float)) then
          call iw_table_column("",id=0,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_column("Show",id=1,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_column("Kind",id=2,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_column("Position (" // strunit // ")",id=3,&
             flags=ImGuiTableColumnFlags_WidthStretch)
          call iw_table_headers_row(freezetop=.true.)

          do i = 1, w%rep%shapes%nshape
             call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)

             ! delete button
             if (igTableSetColumnIndex(0)) then
                call igAlignTextToFramePadding()
                if (iw_close_button("##shapedel" // string(i))) idel = i
                call iw_tooltip("Remove this shape",ttshown)
             end if

             ! shown checkbox
             if (igTableSetColumnIndex(1)) then
                if (iw_checkbox("##shapeshow" // string(i),w%rep%shapes%shape(i)%shown)) changed = .true.
                call iw_tooltip("Toggle show/hide this shape",ttshown)
             end if

             ! kind
             if (igTableSetColumnIndex(2)) &
                call iw_text(kind_label(w%rep%shapes%shape(i)%kind),alignframe=.true.)

             ! position, and the row-spanning selectable that picks the edited shape
             if (igTableSetColumnIndex(3)) then
                xdsp = pos_to_display(w%rep%shapes%shape(i)%x1)
                call iw_text("(" // string(xdsp(1),'f',decimal=ndec) // ", " //&
                   string(xdsp(2),'f',decimal=ndec) // ", " // string(xdsp(3),'f',decimal=ndec) //&
                   ")",alignframe=.true.)
                ldum = iw_highlight_selectable("##shapesel" // string(i),clicked=ch,&
                   selected=(i == w%rep%shapes%isel))
                if (ch) w%rep%shapes%isel = i
             end if
          end do
          call igEndTable()
       end if
    end if

    ! process a deletion, dropping a mouse drag on the shapes in the view
    if (idel > 0) then
       call shapes_delete(w%rep%shapes,idel)
       if (win(iview)%oe%op == objop_handle .or. win(iview)%oe%op == objop_move) &
          win(iview)%oe%op = objop_none
       if (w%editrep_pick_item == idel) then
          ! cancel a pick pending on the deleted shape
          call win(iview)%viewmode_release_forced(w%id)
          w%editrep_pick_item = 0
       elseif (w%editrep_pick_item > idel) then
          w%editrep_pick_item = w%editrep_pick_item - 1
       end if
       changed = .true.
    end if
    if (w%rep%shapes%isel < 1 .or. w%rep%shapes%isel > w%rep%shapes%nshape) return

    ! options for the selected shape. Each widget is evaluated into ch first:
    ! .or. is allowed to short-circuit, and a widget skipped because changed is
    ! already true is a widget not drawn
    isel = w%rep%shapes%isel
    associate (sh => w%rep%shapes%shape(isel))
      call iw_separatortext("Shape " // string(isel) // " (" // kind_label(sh%kind) // ")",w%editrep_sec(2))
      if (w%editrep_sec(2)%open) then
         ! the kind; a shape that changes kind keeps its position and gets a
         ! default vector if it has none to show
         ikind = sh%kind
         call iw_text("Kind",alignframe=.true.)
         call iw_combo_simple("##shapekind",shapekind_combostr,ikind,changed=ch,&
            startsatone=.true.,sameline=.true.)
         if (ch) then
            sh%kind = ikind
            ! the radius means a different thing for every kind (sphere radius,
            ! box edge thickness, shaft thickness...), so it always goes back to
            ! the default; the position is kept, and so is every vector the new
            ! kind can use (seed_vectors only fills in the ones it lacks); a cone
            ! or a cylinder then takes its width from its length
            call seed_radius(sh)
            call seed_vectors(sh)
            call shape_proportions(sh)
         end if
         changed = changed .or. ch
         call iw_tooltip("Kind of 3D shape",ttshown)

         ! the anchor; moving it translates the whole shape, since the end
         ! points below are stored as vectors from it
         xdsp = pos_to_display(sh%x1)
         call iw_text("Position",alignframe=.true.)
         ch = iw_dragfloat_real8("##shapepos",x3=xdsp,speed=0.001d0,&
            decimal=ndec,notlive=.true.,sameline=.true.)
         if (ch) sh%x1 = pos_from_display(xdsp)
         call iw_tooltip("Position of the shape (" // strunit // "): the center of a sphere, a corner of a box, the &
            &tail of an arrow, the center of the base of a cone or the first end of a cylinder",ttshown)
         changed = changed .or. ch
         call shape_pick_button("shapepick",0,"Pick the position for the shape")

         ! the end points, one per axis for a box and one for the rest
         if (sh%kind == shapekind_box) then
            do k = 1, 3
               xdsp = pos_to_display(sh%x1 + sh%v(:,k))
               call iw_text("Axis " // string(k) // " end",alignframe=.true.)
               ch = iw_dragfloat_real8("##shapeend" // string(k),&
                  x3=xdsp,speed=0.001d0,decimal=ndec,notlive=.true.,sameline=.true.)
               if (ch) sh%v(:,k) = pos_from_display(xdsp) - sh%x1
               call iw_tooltip("End point of axis " // string(k) // " of the box (" // strunit // "), i.e. the corner &
                  &reached from the position along that axis",ttshown)
               changed = changed .or. ch
               call shape_pick_button("shapeendpick" // string(k),k,&
                  "Pick the end point of axis " // string(k))
            end do
         elseif (sh%kind /= shapekind_sphere) then
            xdsp = pos_to_display(sh%x1 + sh%v(:,1))
            call iw_text("End point",alignframe=.true.)
            ch = iw_dragfloat_real8("##shapeend1",x3=xdsp,&
               speed=0.001d0,decimal=ndec,notlive=.true.,sameline=.true.)
            if (ch) sh%v(:,1) = pos_from_display(xdsp) - sh%x1
            call iw_tooltip("Tip of the arrow, apex of the cone, or the other end of the cylinder (" //&
               strunit // ")",ttshown)
            changed = changed .or. ch
            call shape_pick_button("shapeendpick1",1,"Pick the end point")
         end if

         ! the radius/thickness
         if (sh%kind == shapekind_sphere) then
            str1 = "Radius (Å)"
         elseif (sh%kind == shapekind_box) then
            str1 = "Edge thickness (Å)"
         elseif (sh%kind == shapekind_arrow) then
            str1 = "Shaft thickness (Å)"
         elseif (sh%kind == shapekind_cone) then
            str1 = "Base width (Å)"
         else
            str1 = "Thickness (Å)"
         end if
         call iw_text(str1,alignframe=.true.)
         ch = iw_dragfloat_real8("##shaperad",x1=sh%rad,speed=0.002d0,min=0d0,max=20d0,scale=bohrtoa,&
            decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
         call iw_tooltip("Radius of the sphere, thickness of the box edges or of the cylinder &
            &and the arrow shaft, or width of the base of the cone",ttshown)
         changed = changed .or. ch

         ! the arrowhead
         if (sh%kind == shapekind_arrow) then
            call iw_text("Head size",alignframe=.true.)
            ch = iw_dragfloat_real8("##shapeheadr",x1=sh%headr,speed=0.02d0,min=1d0,&
               max=6d0,decimal=2,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
            call iw_tooltip("Width of the arrowhead, in units of the shaft thickness",ttshown)
            changed = changed .or. ch

            call iw_text("Head length",alignframe=.true.,gap=.true.)
            ch = iw_dragfloat_real8("##shapeheadl",x1=sh%headl,speed=0.005d0,min=0d0,&
               max=1d0,decimal=2,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
            call iw_tooltip("Length of the arrowhead, as a fraction of the whole arrow",ttshown)
            changed = changed .or. ch
         end if

         ! the color, and the opacity for the kinds that are not drawn opaque
         call iw_text("Color",alignframe=.true.)
         ch = iw_coloredit("##shapecolor",rgb=sh%rgb,sameline=.true.)
         call iw_tooltip("Color of the shape",ttshown)
         changed = changed .or. ch

         if (sh%kind == shapekind_sphere .or. sh%kind == shapekind_box) then
            call iw_text("Opacity",alignframe=.true.,gap=.true.)
            ch = iw_dragfloat_realc("##shapealpha",x1=sh%alpha,speed=0.01_c_float,&
               min=0._c_float,max=1._c_float,decimal=2,sameline=.true.,&
               flags=ImGuiSliderFlags_AlwaysClamp)
            call iw_tooltip("Opacity of the object",ttshown)
            changed = changed .or. ch
      end if
      end if

      ! apply these style options to the shapes of this kind, or to all
      imode = apply_style_buttons("shapes",lower(kind_label(sh%kind)) // " shapes","shapes",ttshown)
      if (imode > 0) then
         do i = 1, w%rep%shapes%nshape
            if (i == isel .or. (imode == 1 .and. w%rep%shapes%shape(i)%kind /= sh%kind)) cycle
            call shape_copy_style(w%rep%shapes%shape(i),sh)
         end do
         changed = .true.
      end if
    end associate

  contains
    !> Convert the absolute-frame cartesian position xc (bohr) to the units
    !> the editor shows: fractional for a crystal, angstrom for a molecule.
    function pos_to_display(xc) result(x)
      real*8, intent(in) :: xc(3)
      real*8 :: x(3)

      if (sys(w%isys)%c%ismolecule) then
         x = xc * bohrtoa
      else
         x = sys(w%isys)%c%c2x(xc)
      end if

    end function pos_to_display

    !> Inverse of pos_to_display.
    function pos_from_display(x) result(xc)
      real*8, intent(in) :: x(3)
      real*8 :: xc(3)

      if (sys(w%isys)%c%ismolecule) then
         xc = x / bohrtoa
      else
         xc = sys(w%isys)%c%x2c(x)
      end if

    end function pos_from_display

    !> Button that commands the parent view to pick a position for the shape
    !> being edited. islot is the destination: 0 the anchor, k the end point
    !> of vector k.
    subroutine shape_pick_button(id,islot,tt)
      character(len=*), intent(in) :: id
      integer, intent(in) :: islot
      character(len=*), intent(in) :: tt

      if (iw_button("Pick##" // id,sameline=.true.,disabled=(w%editrep_pick_item > 0))) then
         w%editrep_pick_item = isel
         w%editrep_pick_slot = islot
         call w%editrep_pick%arm()
         call win(iview)%viewmode_set_forced(vm_pick_atom,tt,w%id,acceptempty=.true.)
      end if
      call iw_tooltip(tt // " (click an atom, or empty space for a point on the plane through &
         &the scene center)",ttshown)

    end subroutine shape_pick_button

    !> Name of shape kind k, for the table and the per-shape header.
    function kind_label(k) result(str)
      integer, intent(in) :: k
      character(len=:), allocatable :: str

      if (k >= 1 .and. k <= shapekind_NUM) then
         str = trim(shapekind_name(k))
      else
         str = "???"
      end if

    end function kind_label

    !> Fill in the geometry vectors that the kind of the shape sh needs and
    !> does not have yet; a vector it already has is kept, so a shape keeps
    !> its size across a kind change. A zero vector would draw nothing (a box
    !> with one would be a flat or collapsed parallelepiped).
    subroutine seed_vectors(sh)
      type(rep_shape), intent(inout) :: sh

      integer :: j

      if (sh%kind == shapekind_sphere) return
      if (sh%kind == shapekind_box) then
         do j = 1, 3
            if (all(abs(sh%v(:,j)) < 1d-10)) sh%v(j,j) = shape_size_def
         end do
      elseif (all(abs(sh%v(:,1)) < 1d-10)) then
         sh%v(1,1) = arrow_length_def
      end if

    end subroutine seed_vectors

    !> Default radius for the kind of the shape sh: the sphere radius, the
    !> thickness of the box edges, or the shaft/base radius of the rest.
    subroutine seed_radius(sh)
      type(rep_shape), intent(inout) :: sh

      if (sh%kind == shapekind_sphere) then
         sh%rad = 0.5d0 * shape_size_def
      elseif (sh%kind == shapekind_box) then
         sh%rad = shape_edge_def
      else
         sh%rad = arrow_radius_def
      end if

    end subroutine seed_radius

  end function draw_editrep_shapes

  !> Draw the editrep window, planar shapes class. Returns true if the
  !> scene needs rendering again. ttshown = the tooltip flag.
  module function draw_editrep_planar(w,ttshown) result(changed)
    use representations, only: planar_shape, planarkind_name,&
       planarkind_ellipse, planarkind_rect, planarkind_arrow, planarkind_freehand,&
       planarkind_curve, planarheads_combostr, planardash_combostr, planarfill_combostr,&
       planarfill_hatched, planarfill_crosshatched, planar_isclosed, planar_haspoints, planar_delete,&
       planar_copy_style
    use utils, only: iw_table_headers_row, iw_text, iw_tooltip, iw_checkbox, iw_coloredit,&
       iw_dragfloat_real8, iw_dragfloat_realc, iw_combo_simple, iw_button, iw_calcheight,&
       iw_close_button, iw_highlight_selectable, iw_table_column, iw_separatortext
    use tools_io, only: string, lower
    use param, only: pi
    class(window), intent(inout), target :: w
    logical, intent(inout) :: ttshown
    logical :: changed

    logical :: ch, ldum
    integer :: i, k, iview, isel, idel, iswap, ihead, idash, ifill, imode
    integer(c_int) :: flags
    real*8 :: xdsp(2), pxs, wpx, angd
    type(ImVec2) :: sz0
    character(kind=c_char,len=:), allocatable, target :: str1
    type(planar_shape) :: shaux

    character(len=6), parameter :: curvept(3) = (/"Start ","Middle","End   "/)

    ! initialize
    changed = .false.
    iview = w%anchor_view()
    if (iview == 0) return

    ! NDC per screen pixel in the view
    pxs = view_ndc_per_pixel(iview)

    ! the toolbar, which edits the drawing in the view: select, remove,
    ! and one tool per kind of shape
    call w%editrep_toolbar(ttshown)

    ! table of shapes
    call iw_separatortext("2D drawing",w%editrep_sec(1))
    idel = 0
    if (w%editrep_sec(1)%open) then
       flags = ImGuiTableFlags_None
       flags = ior(flags,ImGuiTableFlags_RowBg)
       flags = ior(flags,ImGuiTableFlags_Borders)
       flags = ior(flags,ImGuiTableFlags_ScrollY)
       flags = ior(flags,ImGuiTableFlags_SizingFixedFit)
       str1 = "##planartable" // c_null_char
       sz0%x = 0
       sz0%y = iw_calcheight(min(w%rep%planar%nshape,5)+1,0,.false.)
       if (igBeginTable(c_loc(str1),4,flags,sz0,0._c_float)) then
          call iw_table_column("",id=0,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_column("Show",id=1,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_column("Kind",id=2,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_column("Position (view)",id=3,flags=ImGuiTableColumnFlags_WidthStretch)
          call iw_table_headers_row(freezetop=.true.)

          do i = 1, w%rep%planar%nshape
             call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)

             ! delete button
             if (igTableSetColumnIndex(0)) then
                call igAlignTextToFramePadding()
                if (iw_close_button("##planardel" // string(i))) idel = i
                call iw_tooltip("Remove this shape",ttshown)
             end if

             ! shown checkbox
             if (igTableSetColumnIndex(1)) then
                if (iw_checkbox("##planarshow" // string(i),w%rep%planar%shape(i)%shown)) changed = .true.
                call iw_tooltip("Toggle show/hide this shape",ttshown)
             end if

             ! kind
             if (igTableSetColumnIndex(2)) &
                call iw_text(kind_label(w%rep%planar%shape(i)%kind),alignframe=.true.)

             ! position, and the row-spanning selectable that picks the edited shape
             if (igTableSetColumnIndex(3)) then
                xdsp = anchor_pos(w%rep%planar%shape(i))
                call iw_text("(" // string(xdsp(1),'f',decimal=3) // ", " //&
                   string(xdsp(2),'f',decimal=3) // ")",alignframe=.true.)
                ldum = iw_highlight_selectable("##planarsel" // string(i),clicked=ch,&
                   selected=(i == w%rep%planar%isel))
                if (ch) then
                   w%rep%planar%isel = i
                   win(iview)%forcerender = .true.
                end if
             end if
          end do
          call igEndTable()
       end if
    end if

    ! process a deletion, dropping a mouse drag on the shapes in the view
    if (idel > 0) then
       call planar_delete(w%rep%planar,idel)
       if (win(iview)%oe%op == objop_handle .or. win(iview)%oe%op == objop_move) &
          win(iview)%oe%op = objop_none
       changed = .true.
    end if
    if (w%rep%planar%nshape == 0) return
    if (w%rep%planar%isel < 1 .or. w%rep%planar%isel > w%rep%planar%nshape) return

    ! options for the selected shape. Each widget is evaluated into ch first:
    ! .or. is allowed to short-circuit, and a widget skipped because changed is
    ! already true is a widget not drawn
    isel = w%rep%planar%isel
    iswap = 0
    associate (sh => w%rep%planar%shape(isel))
      call iw_separatortext("Shape " // string(isel) // " (" // kind_label(sh%kind) // ")",w%editrep_sec(2))
      if (w%editrep_sec(2)%open) then
         ! drawing order
         call iw_text("Order",alignframe=.true.)
         if (iw_button("Raise##planarraise",sameline=.true.,disabled=(isel == w%rep%planar%nshape))) &
            iswap = isel + 1
         call iw_tooltip("Draw this shape after (on top of) the next one",ttshown)
         if (iw_button("Lower##planarlower",sameline=.true.,disabled=(isel == 1))) &
            iswap = isel - 1
         call iw_tooltip("Draw this shape before (under) the previous one",ttshown)

         ! in front of or behind the scene
         ch = iw_checkbox("In front of the scene##planarinfront",sh%infront,labelleft=.true.,gap=.true.)
         call iw_tooltip("Draw the shape on top of the scene (checked) or behind it, only over &
            &the background (unchecked)",ttshown)
         changed = changed .or. ch

         ! geometry, in view coordinates (the render buffer spans -1 to 1)
         if (sh%kind == planarkind_ellipse .or. sh%kind == planarkind_rect) then
            call iw_text("Center",alignframe=.true.)
            ch = iw_dragfloat_real8("##planarxc",x2=sh%xc,speed=0.002d0,min=-10d0,max=10d0,&
               decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
            call iw_tooltip("Position of the center (view coordinates: -1 to 1 across the render &
               &buffer, which spans the longest side of the view)",ttshown)
            changed = changed .or. ch
            call iw_text("Half-sizes",alignframe=.true.)
            ch = iw_dragfloat_real8("##planarhs",x2=sh%hs,speed=0.002d0,min=0d0,max=4d0,&
               decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
            call iw_tooltip("Half of the width and of the height of the shape, before the rotation &
               &(view coordinates)",ttshown)
            changed = changed .or. ch
            angd = sh%ang * 180d0 / pi
            call iw_text("Angle (°)",alignframe=.true.)
            ch = iw_dragfloat_real8("##planarang",x1=angd,speed=0.5d0,min=-180d0,max=180d0,&
               decimal=1,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
            if (ch) sh%ang = angd * pi / 180d0
            call iw_tooltip("Rotation of the shape, counterclockwise",ttshown)
            changed = changed .or. ch
         elseif (sh%kind == planarkind_freehand) then
            call iw_text("Freehand line with " // string(sh%npt) // " points")
         elseif (planar_haspoints(sh)) then
            do k = 1, sh%npt
               if (sh%kind == planarkind_curve) then
                  str1 = trim(curvept(k))
               else
                  str1 = "Point " // string(k)
               end if
               call iw_text(str1,alignframe=.true.)
               ch = iw_dragfloat_real8("##planarpt" // string(k),x2=sh%x(:,k),&
                  speed=0.002d0,min=-10d0,max=10d0,decimal=3,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
               if (sh%kind == planarkind_curve .and. k == 2) then
                  call iw_tooltip("Point midway along the curve: it sets the bend (view coordinates)",&
                     ttshown)
               else
                  call iw_tooltip("Position of " // lower(str1) // " (view coordinates)",ttshown)
               end if
               changed = changed .or. ch
            end do
         end if
      end if

      ! the outline
      call iw_separatortext("Outline",w%editrep_sec(3))
      if (w%editrep_sec(3)%open) then
         ch = iw_checkbox("Outline##planarstroke",sh%stroke,labelleft=.true.)
         call iw_tooltip("Draw the outline of the shape",ttshown)
         changed = changed .or. ch
         wpx = sh%width / pxs
         call iw_text("Width (px)",alignframe=.true.,gap=.true.)
         ch = iw_dragfloat_real8("##planarwidth",x1=wpx,speed=0.1d0,min=0.5d0,max=100d0,&
            decimal=1,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
         if (ch) sh%width = wpx * pxs
         call iw_tooltip("Width of the outline, in pixels of the view at its current size (it &
            &scales with the view and the exported image)",ttshown)
         changed = changed .or. ch
         idash = sh%dash
         call iw_text("Style",alignframe=.true.,gap=.true.)
         call iw_combo_simple("##planardash",planardash_combostr,idash,changed=ch,sameline=.true.)
         if (ch) sh%dash = idash
         call iw_tooltip("Style of the outline: solid, dashed, or dotted (the dash and dot spacing &
            &scales with the width)",ttshown)
         changed = changed .or. ch
         call iw_text("Color",alignframe=.true.)
         ch = iw_coloredit("##planarrgb",rgb=sh%rgb,sameline=.true.)
         call iw_tooltip("Color of the outline",ttshown)
         changed = changed .or. ch
         call iw_text("Opacity",alignframe=.true.,gap=.true.)
         ch = iw_dragfloat_realc("##planaralpha",x1=sh%alpha,speed=0.01_c_float,&
            min=0._c_float,max=1._c_float,decimal=2,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
         call iw_tooltip("Opacity of the outline",ttshown)
         changed = changed .or. ch

         ! the arrowheads
         if (sh%kind == planarkind_arrow .or. sh%kind == planarkind_curve) then
            ihead = sh%heads
            call iw_text("Heads",alignframe=.true.)
            call iw_combo_simple("##planarheads",planarheads_combostr,ihead,changed=ch,sameline=.true.)
            if (ch) sh%heads = ihead
            call iw_tooltip("Arrowheads: none (a line), at the end, at the start, or at both ends",&
               ttshown)
            changed = changed .or. ch
            call iw_text("Head length",alignframe=.true.)
            ch = iw_dragfloat_real8("##planarheadl",x1=sh%headl,speed=0.05d0,min=1d0,&
               max=20d0,decimal=1,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
            call iw_tooltip("Length of the arrowhead, in units of the outline width",ttshown)
            changed = changed .or. ch
            call iw_text("Head width",alignframe=.true.,gap=.true.)
            ch = iw_dragfloat_real8("##planarheadw",x1=sh%headw,speed=0.05d0,min=1d0,&
               max=20d0,decimal=1,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
            call iw_tooltip("Width of the arrowhead, in units of the outline width",ttshown)
            changed = changed .or. ch
         end if
      end if

      ! the fill
      if (planar_isclosed(sh)) then
         call iw_separatortext("Fill",w%editrep_sec(4))
         if (w%editrep_sec(4)%open) then
            ifill = sh%filltype
            call iw_text("Fill",alignframe=.true.)
            call iw_combo_simple("##planarfilltype",planarfill_combostr,ifill,changed=ch,sameline=.true.)
            if (ch) sh%filltype = ifill
            call iw_tooltip("Fill of the inside of the shape: none, solid, or lines (hatched) or &
               &crossed lines (cross-hatched) in the fill color",ttshown)
            changed = changed .or. ch
            call iw_text("Color",alignframe=.true.,gap=.true.)
            ch = iw_coloredit("##planarfillrgb",rgb=sh%fillrgb,sameline=.true.)
            call iw_tooltip("Color of the inside of the shape",ttshown)
            changed = changed .or. ch
            call iw_text("Opacity",alignframe=.true.,gap=.true.)
            ch = iw_dragfloat_realc("##planarfillalpha",x1=sh%fillalpha,speed=0.01_c_float,&
               min=0._c_float,max=1._c_float,decimal=2,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
            call iw_tooltip("Opacity of the inside of the shape",ttshown)
            changed = changed .or. ch

            ! the hatch lines
            if (sh%filltype == planarfill_hatched .or. sh%filltype == planarfill_crosshatched) then
               angd = sh%hatchang * 180d0 / pi
               call iw_text("Hatch angle (°)",alignframe=.true.)
               ch = iw_dragfloat_real8("##planarhatchang",x1=angd,speed=0.5d0,min=-90d0,&
                  max=90d0,decimal=1,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
               if (ch) sh%hatchang = angd * pi / 180d0
               call iw_tooltip("Angle of the hatch lines, counterclockwise from the horizontal",ttshown)
               changed = changed .or. ch
               wpx = sh%hatchsp / pxs
               call iw_text("Spacing (px)",alignframe=.true.,gap=.true.)
               ch = iw_dragfloat_real8("##planarhatchsp",x1=wpx,speed=0.1d0,min=2d0,&
                  max=200d0,decimal=1,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
               if (ch) sh%hatchsp = wpx * pxs
               call iw_tooltip("Distance between the hatch lines, in pixels of the view at its &
                  &current size",ttshown)
               changed = changed .or. ch
               wpx = sh%hatchw / pxs
               call iw_text("Line width (px)",alignframe=.true.,gap=.true.)
               ch = iw_dragfloat_real8("##planarhatchw",x1=wpx,speed=0.05d0,min=0.5d0,&
                  max=50d0,decimal=1,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
               if (ch) sh%hatchw = wpx * pxs
               call iw_tooltip("Width of the hatch lines, in pixels of the view at its current size",&
                  ttshown)
               changed = changed .or. ch
            end if
         end if
      end if

      ! apply these style options to the shapes of this kind, or to all
      imode = apply_style_buttons("planar",lower(kind_label(sh%kind)) // " shapes","shapes",ttshown)
      if (imode > 0) then
         do i = 1, w%rep%planar%nshape
            if (i == isel .or. (imode == 1 .and. w%rep%planar%shape(i)%kind /= sh%kind)) cycle
            call planar_copy_style(w%rep%planar%shape(i),sh)
         end do
         changed = .true.
      end if
    end associate

    ! a change in the drawing order, keeping the shape selected
    if (iswap > 0) then
       shaux = w%rep%planar%shape(iswap)
       w%rep%planar%shape(iswap) = w%rep%planar%shape(isel)
       w%rep%planar%shape(isel) = shaux
       w%rep%planar%isel = iswap
       changed = .true.
    end if

  contains
    !> Name of planar shape kind k, for the table and the per-shape header.
    function kind_label(k) result(str)
      integer, intent(in) :: k
      character(len=:), allocatable :: str

      str = trim(planarkind_name(k))

    end function kind_label

    !> The position shown for a shape in the table: the center of an
    !> ellipse or rectangle, the first point of the rest.
    function anchor_pos(sh) result(x)
      type(planar_shape), intent(in) :: sh
      real*8 :: x(2)

      if (planar_haspoints(sh) .and. sh%npt > 0) then
         x = sh%x(:,1)
      else
         x = sh%xc
      end if

    end function anchor_pos

  end function draw_editrep_planar

  !> Draw the toolbar of the object editor w: one icon button per tool
  !> of its object type (objtool_list). A tool button arms the object
  !> editing mode of the view on this object (annot_set_tool), and
  !> clicking the armed tool again turns it off. The view owns the tool,
  !> so a tool shows as armed here when the view works on this object
  !> with it, whether it was armed here or in the annotation row of the
  !> view. The cancel bind turns the tool off while this window has the
  !> focus (the view handles it when it does).
  module subroutine editrep_toolbar(w,ttshown)
    use utils, only: iw_tooltip, iw_icon_togglebutton, iw_separatortext
    use gui_main, only: tooltip_enabled
    use keybindings, only: is_bind_event, BIND_CANCEL
    use icons, only: icon_tex
    use tools_io, only: string
    class(window), intent(inout), target :: w
    logical, intent(inout) :: ttshown

    integer :: iview, i, k, itool, itype
    logical :: ldum
    integer, allocatable :: tools(:), icons(:)
    character(len=2), allocatable :: falls(:)

    iview = w%anchor_view()
    if (iview == 0) return
    itype = w%rep%type

    ! the tool of the view, if it works on this object
    itool = objtool_none
    if (win(iview)%viewmode == vm_objedit .and. win(iview)%viewmode_owner_is(iview) .and.&
       win(iview)%annot%rref%same(w%rref)) itool = win(iview)%annot%itool
    if (itool /= objtool_none .and. w%focused()) then
       if (is_bind_event(BIND_CANCEL,norepeat=.true.)) then
          call win(iview)%annot_set_tool(0,objtool_none,0)
          itool = objtool_none
       end if
    end if

    call iw_separatortext("Toolbar")
    call objtool_list(itype,tools,icons,falls)
    do i = 1, size(tools)
       k = tools(i)
       ldum = (itool == k)
       if (iw_icon_togglebutton("##objtool" // string(k),icon_tex(icons(i)),trim(falls(i)),&
          state=ldum,sameline=(i > 1),framed=.true.)) then
          ! a tool takes the view from a pick commanded by this window's
          ! tables, which is then abandoned
          w%editrep_pick_item = 0
          if (ldum) then
             call win(iview)%annot_set_tool(itype,k,w%rref%get(win(iview)%sc))
          else
             call win(iview)%annot_set_tool(0,objtool_none,0)
          end if
       end if
       if (tooltip_enabled) then
          if (igIsItemHovered(ImGuiHoveredFlags_None)) call iw_tooltip(objtool_hint(itype,k),ttshown)
       end if
    end do

  end subroutine editrep_toolbar

  !> The tools of the object type itype (reptype_planar, _shapes, _text,
  !> _measure, _axes): select, remove (not for the axes) and one per kind
  !> of item it draws (objtool_kind0 + kind), with their icons (icon_*
  !> ids) and the texts drawn instead if they did not load.
  module subroutine objtool_list(itype,tools,icons,falls)
    use representations, only: planarkind_NUM, shapekind_NUM, textpos_bond, axplace_scene,&
       axplace_window
    use icons, only: icon_pl_select, icon_vm_remove, icon_pl_ellipse, icon_pl_rect,&
       icon_pl_polygon, icon_pl_polyline, icon_pl_arrow, icon_pl_freehand, icon_pl_curve,&
       icon_sh_sphere, icon_ui_cell, icon_sh_cone, icon_sh_cylinder, icon_tx_screen,&
       icon_tx_point, icon_tx_atom, icon_tx_bond, icon_ms_distance, icon_ms_angle,&
       icon_ms_dihedral, icon_ax_scene, icon_ax_window, icon_at_paint, icon_at_enlarge,&
       icon_at_shrink, icon_at_hide, icon_ui_polyhedra, icon_ui_labels, icon_at_shift
    integer, intent(in) :: itype
    integer, allocatable, intent(out) :: tools(:)
    integer, allocatable, intent(out) :: icons(:)
    character(len=2), allocatable, intent(out) :: falls(:)

    integer :: k

    if (itype == reptype_atoms) then
       ! the atom tools (atomtool_*), with no select or remove
       tools = (/(k, k = objtool_kind0+1, objtool_kind0+atomtool_NUM)/)
       icons = (/icon_at_paint,icon_at_enlarge,icon_at_shrink,icon_at_hide,icon_ui_polyhedra,&
          icon_ui_labels,icon_at_shift/)
       falls = (/"Pa","En","Sh","Hi","Po","La","Lv"/)
    elseif (itype == reptype_planar) then
       ! the kinds are planarkind_*
       tools = (/(k, k = objtool_select, objtool_kind0+planarkind_NUM)/)
       icons = (/icon_pl_select,icon_vm_remove,icon_pl_ellipse,icon_pl_rect,icon_pl_polygon,&
          icon_pl_polyline,icon_pl_arrow,icon_pl_curve,icon_pl_freehand/)
       falls = (/"Se","Rm","El","Re","Pg","Pl","Ar","Cu","Fh"/)
    elseif (itype == reptype_shapes) then
       ! the kinds are shapekind_*
       tools = (/(k, k = objtool_select, objtool_kind0+shapekind_NUM)/)
       icons = (/icon_pl_select,icon_vm_remove,icon_sh_sphere,icon_ui_cell,icon_pl_arrow,&
          icon_sh_cone,icon_sh_cylinder/)
       falls = (/"Se","Rm","Sp","Bx","Ar","Co","Cy"/)
    elseif (itype == reptype_text) then
       ! the tool of placement ipl is objtool_kind0 + ipl + 1
       tools = (/(k, k = objtool_select, objtool_kind0+textpos_bond+1)/)
       icons = (/icon_pl_select,icon_vm_remove,icon_tx_screen,icon_tx_point,icon_tx_atom,&
          icon_tx_bond/)
       falls = (/"Se","Rm","Sc","Pt","At","Bd"/)
    elseif (itype == reptype_measure) then
       ! the tool for n atoms is objtool_kind0 + n - 1
       tools = (/(k, k = objtool_select, objtool_kind0+3)/)
       icons = (/icon_pl_select,icon_vm_remove,icon_ms_distance,icon_ms_angle,icon_ms_dihedral/)
       falls = (/"Se","Rm","Di","An","Dh"/)
    elseif (itype == reptype_axes) then
       ! select, and the two placements (objtool_kind0 + 1 + axplace_*)
       tools = (/objtool_select,objtool_kind0+1+axplace_scene,objtool_kind0+1+axplace_window/)
       icons = (/icon_pl_select,icon_ax_scene,icon_ax_window/)
       falls = (/"Se","Sc","Wi"/)
    else
       ! select and remove, for all the object types (the annotation row)
       tools = (/objtool_select,objtool_remove/)
       icons = (/icon_pl_select,icon_vm_remove/)
       falls = (/"Se","Rm"/)
    end if

  end subroutine objtool_list

  !> Whether tool itool (objtool_kind0 + a kind) of the object type
  !> itype acts on a click alone, with no meaning for a drag: the atom
  !> tools except paint, and the tools that place texts, measure, or
  !> place the axes. A drag with them rotates the camera, as in
  !> navigation.
  module function objtool_isclick(itype,itool) result(ok)
    integer, intent(in) :: itype, itool
    logical :: ok

    ok = .false.
    if (itool <= objtool_kind0) return
    if (itype == reptype_atoms) then
       ok = (itool /= objtool_kind0 + atomtool_paint)
    else
       ok = (itype == reptype_text .or. itype == reptype_measure .or. itype == reptype_axes)
    end if

  end function objtool_isclick

  !> The tooltip for tool itool (objtool_*, or objtool_kind0 + a kind) of
  !> the object type itype in the toolbars; itype = 0 for the select and
  !> remove tools of the annotation row, which work on all the types.
  module function objtool_hint(itype,itool) result(str)
    use keybindings, only: BIND_OBJEDIT_DRAW, BIND_OBJEDIT_DELETE
    integer, intent(in) :: itype, itool
    character(len=:), allocatable :: str

    if (itype == reptype_atoms) then
       str = atom_tool_hint(itool)
    elseif (itype == reptype_planar) then
       str = planar_tool_hint(itool)
    elseif (itype == reptype_shapes) then
       str = shapes_tool_hint(itool)
    elseif (itype == reptype_text) then
       str = text_tool_hint(itool)
    elseif (itype == reptype_measure) then
       str = measure_tool_hint(itool)
    elseif (itype == reptype_axes) then
       str = axes_tool_hint(itool)
    elseif (itool == objtool_select) then
       str = "Select: click (" // kn(BIND_OBJEDIT_DRAW) // ") a 2D or 3D shape, a text, a " //&
          "measurement, or the axes to select it, and drag it or its handles to edit it; " //&
          "double-click it to open its object editor. " // kn(BIND_OBJEDIT_DELETE) //&
          " removes the selected item. " // exit_hint()
    elseif (itool == objtool_remove) then
       str = "Remove: click (" // kn(BIND_OBJEDIT_DRAW) // ") a 2D or 3D shape, a text, or a " //&
          "measurement to remove it. " // exit_hint()
    else
       str = ""
    end if

  end function objtool_hint

  !> The prompt for tool itool (objtool_*, or objtool_kind0 + a kind) of
  !> the object type itype in the view bar; itype = 0 for the select and
  !> remove tools of the annotation row, which work on all the types.
  module function objtool_prompt(itype,itool) result(str)
    integer, intent(in) :: itype, itool
    character(len=:), allocatable :: str

    if (itype == reptype_atoms) then
       str = atom_tool_prompt(itool)
    elseif (itype == reptype_planar) then
       str = planar_tool_prompt(itool)
    elseif (itype == reptype_shapes) then
       str = shapes_tool_prompt(itool)
    elseif (itype == reptype_text) then
       str = text_tool_prompt(itool)
    elseif (itype == reptype_measure) then
       str = measure_tool_prompt(itool)
    elseif (itype == reptype_axes) then
       str = axes_tool_prompt(itool)
    elseif (itool == objtool_select) then
       str = "Click an item to select it; drag to edit it"
    elseif (itool == objtool_remove) then
       str = "Click an item to remove it"
    else
       str = ""
    end if

  end function objtool_prompt

  !> Draw the editrep window, isosurface class. Returns true if the
  !> scene needs rendering again. ttshown = the tooltip flag.
  module function draw_editrep_isosurface(w,ttshown) result(changed)
    use systems, only: sys
    use representations, only: iso_isgridfield, quant_ready, iso_region_cell, iso_nhist,&
       iso_hscale_name, iso_hscale_y, iso_map_color, iso_map_field, iso_map_expr, iso_map_optstr,&
       iso_explen, iso_region_to_box, iso_region_point_from_cart, rep_shape, iso_slot_hascolors
    use grid3mod, only: hscale_num, hscale_log, hscale_asinh
    use utils, only: iw_table_headers_row, iw_text, iw_tooltip, iw_coloredit, iw_dragfloat_real8, iw_textwidth,&
       iw_calcwidth, iw_calcheight, iw_combo_simple, iw_button, iw_intstepper, iw_checkbox,&
       iw_close_button, iw_table_column, iw_highlight_selectable,&
       iw_field_combo, iw_colormap_lut, iw_arith_help,&
       iw_expression_helper, iw_exprctx_iso, iw_helpermark, iw_inputtext,&
       duration_string, iw_separatortext
    use gui_main, only: fontsize
    use param, only: newline
    use tools_io, only: string
    class(window), intent(inout), target :: w
    logical, intent(inout) :: ttshown
    logical :: changed

    integer :: i, isys, iview, nstage(3), irow, istat, ihb, iheld
    integer :: nsc, isc, scmap(hscale_num), idel, iline, imode, ifield, ntick, nti0
    integer(c_int) :: tflags, dtflags

    real(c_float), parameter :: hist_lwidth = 4.5_c_float ! histogram curve width (px)
    real(c_float), parameter :: hist_lwdrag = 5.5_c_float ! isovalue line width (px)
    real*8 :: box(3,0:3), prev0(3), prevv(3,3), flo(3), fhi(3), xpick(3), xlo, xhi, xeps, costest
    logical :: measure
    real*8 :: xnew, dx, dmin, alpha8, rlo, rhi, reps
    logical :: ch, ldum, goodf, isgrid, navail, okbox, capped, lapply, haverange, okquant, isexpr0
    logical :: ismapped, hascolors, plotted, addcb, wasauto
    real(c_float) :: rgba(4)
    real*8 :: speed
    real(c_double) :: xdrag
    real(c_float) :: pxline, pyline
    real(c_double), target :: hx(2*iso_nhist), hy(2*iso_nhist)
    character(kind=c_char,len=:), allocatable, target :: str1, str2
    character(len=:), allocatable :: str3, experr
    type(ImVec2) :: szplot, sztab, mpos, szavail
    real(c_float) :: plotw
    real(c_double), target :: tickv(32)
    type(ImVec4) :: colline, colhist

    ! initialize
    changed = .false.
    isys = w%isys
    iview = w%anchor_view()

    ! handle a pending region-point pick commanded to the anchor view
    if (w%editrep_isopick >= 0) then
       if (w%rep%iso%iregion /= w%editrep_isopick_mode .or.&
          .not.sys(isys)%goodfield(w%rep%iso%fref%id)) then
          call win(iview)%viewmode_release_forced(w%id)
          w%editrep_isopick = -1
       else
          call view_pick_result(iview,w%id,isys,w%editrep_pick,istat,xpick)
          if (istat == ipick_point) &
             call iso_region_point_from_cart(isys,w%rep%iso%iregion,xpick,&
                w%rep%iso%rgn_x(:,w%editrep_isopick))
          if (istat /= ipick_pending) w%editrep_isopick = -1
       end if
    end if

    ! property section: the quantity (a property of a field, or an
    ! expression). A field change re-runs the field policy
    ! (set_field); a new kind or property, the quantity policy
    ! (set_quantity); an edit of the expression keeps the levels and
    ! only defers the sampling (edit_expr). In every case nothing is
    ! sampled until the user commits a grid
    goodf = sys(isys)%goodfield(w%rep%iso%fref%id)
    call iw_separatortext("Property",w%editrep_sec(isosec_property))
    if (w%editrep_sec(isosec_property)%open) then
       ifield = w%rep%iso%fref%id
       isexpr0 = w%rep%iso%isexpr
       nti0 = w%rep%iso%nti
       ch = quantity_form(isys,w%rep%iso%isexpr,w%rep%iso%fref,w%rep%iso%nti,w%rep%iso%expr,&
          w%rep%iso%exprerr,"iso","the isosurface","the grid",ttshown,fieldw=20)
       if (ch) then
          if (w%rep%iso%fref%id /= ifield) then
             call w%rep%iso%set_field(isys,w%rep%iso%fref%id)
          elseif (w%rep%iso%isexpr .neqv. isexpr0 .or. w%rep%iso%nti /= nti0) then
             call w%rep%iso%set_quantity(isys)
          else
             call w%rep%iso%edit_expr()
          end if
          w%editrep_isoline = 0
          changed = .true.
       end if
    end if
    if (.not.goodf) then
       call iw_text("The selected field is not available in this system",danger=.true.,wrap=.true.)
       w%editrep_isoline = 0
       return
    end if
    ! an expression has to be complete and valid to be sampled
    okquant = quant_ready(w%rep%iso%isexpr,w%rep%iso%expr,w%rep%iso%exprerr)

    ! read the field: the native level may have stopped being available
    ! (e.g. a different field reloaded into the same slot). isgrid: the
    ! sampling is limited to the domain of a grid field
    isgrid = iso_isgridfield(isys,w%rep%iso%domain_field())
    if (.not.w%rep%iso%nativeok(isys) .and. w%rep%iso%ilevel == 0) then
       call w%rep%iso%set_quantity(isys)
       w%editrep_isoline = 0
       changed = .true.
    end if

    ! region section
    ! the isosurface wraps only on the whole cell, and not on a grid
    ! field that does not span it (partial)
    ldum = .false.
    if (isgrid) ldum = sys(isys)%f(w%rep%iso%domain_field())%grid%partial
    ldum = region_form(isys,w%rep%iso%iregion,w%rep%iso%rgn_x,w%editrep_sec(isosec_region),"iso",&
       "the isosurface",&
       ttshown,irow,pickoff=(w%editrep_isopick >= 0),&
       periodic=(w%rep%iso%iregion == iso_region_cell .and..not.ldum))
    if (irow >= 0) then
       ! a pick of region row irow in the anchor view; the result is
       ! received at the top of draw_editrep_isosurface, which also
       ! cancels it if the region mode stops matching the one stamped
       ! here
       w%editrep_isopick = irow
       w%editrep_isopick_mode = w%rep%iso%iregion
       call w%editrep_pick%arm()
       call win(iview)%viewmode_set_forced(vm_pick_atom,"Pick the region point",w%id,&
          acceptempty=.true.)
    end if
    ! the periodicity override of a whole-cell isosurface, after the
    ! region selectors
    if (w%editrep_sec(isosec_region)%open) then
       ch = periodicity_widget(w,ttshown)
       changed = changed .or. ch
    end if

    ! the region box
    call iso_region_to_box(isys,w%rep%iso%iregion,w%rep%iso%rgn_x,box,okbox)
    if (.not.okbox) &
       call iw_text("The region is degenerate (zero volume)",danger=.true.,wrap=.true.)

    ! grid section: the coarseness level ("Native grid" only for the
    ! value of a grid field over the whole cell)
    navail = w%rep%iso%nativeok(isys) .and. (w%rep%iso%iregion == iso_region_cell)
    ldum = grid_level_form(isys,w%rep%iso%domain_field(),w%rep%iso%iregion,box,okbox,navail,&
       w%rep%iso%ilevel,w%rep%iso%icustom,w%rep%iso%nptscustom,w%rep%iso%ptsangcustom,&
       w%editrep_sec(isosec_grid),"iso","the isosurface",ttshown,nstage,capped)
    if (w%editrep_sec(isosec_grid)%open) then
       ! whether the staged grid and region are the applied ones
       lapply = .false.
       if (okbox) lapply = .not.w%rep%iso%grid_isapplied(nstage,w%rep%iso%iregion,w%rep%iso%rgn_x)
       if (iw_button("Calculate Grid",danger=.true.,disabled=.not.lapply .or. .not.okquant)) then
          w%errmsg = ""
          if (all(nstage == 0)) then
             ! the native grid of a grid field: nothing to sample
             call w%rep%iso%apply_grid(nstage,w%rep%iso%iregion,w%rep%iso%rgn_x)
             changed = .true.
          elseif (w%request_block()) then
             ! the field is sampled in a blocking job (run_editrep)
             w%editrep_pending_n = nstage
          else
             w%errmsg = "Another calculation is starting: press the button again"
          end if
       end if
       call iw_tooltip("Use the selected grid and region for the isosurface. The options&
          & above have no effect on the isosurface until this button is pressed",ttshown)
       ! the cost of a field property is the field's (over a
       ! representative domain, not this region): measured by the
       ! button, shown whenever the field has one (measured here or in
       ! any other window). An expression is timed on this region
       measure = iw_button("Estimate Cost",sameline=.true.,disabled=all(nstage == 0) .or. .not.okquant)
       call iw_tooltip("Measure the cost of evaluating the quantity, to estimate the time the grid takes&
          & (the measurement of a field is kept with it and shared by all windows)",ttshown)
       costest = w%rep%iso%measure_cost(isys,measure)
       if (costest >= 0d0 .and. any(nstage /= 0)) &
          call iw_text("~" // duration_string(costest * product(real(nstage,8))),sameline=.true.)

       ! the state of the options, on the same line as the button that fixes it
       if (okbox .and. .not.w%rep%iso%isgenerated(isys)) then
          call iw_text("not generated",danger=.true.,sameline=.true.)
       elseif (lapply) then ! false for a degenerate region
          call iw_text("settings changed",danger=.true.,sameline=.true.)
       end if
    end if
    ! the messages of the last grid calculation, whether or not the
    ! section is open
    if (len_trim(w%errmsg) > 0) call iw_text(w%errmsg,danger=.true.,wrap=.true.)
    if (w%rep%iso%outdomain) &
       call iw_text("The quantity could not be evaluated in part of the region",&
          danger=.true.,wrap=.true.)

    ! show the staged region in the view for as long as this editor is
    ! open
    if (okbox .and. win(iview)%sc%isinit /= 0 .and.&
       .not.(w%rep%iso%iregion == iso_region_cell .and. .not.sys(isys)%c%ismolecule)) then
       if (w%rep%iso%iregion == iso_region_cell .and. isgrid) then
          call sys(isys)%f(w%rep%iso%domain_field())%grid%get_domain(prevv,prev0,flo=flo,fhi=fhi)
          prev0 = prev0 + matmul(prevv,flo)
          do i = 1, 3
             prevv(:,i) = prevv(:,i) * (fhi(i) - flo(i))
          end do
       else
          prev0 = box(:,0)
          prevv = box(:,1:3)
       end if
       call region_show_box(iview,w%uid,isys,prev0,prevv)
    end if

    ! isosurface
    call iw_separatortext("Isosurfaces",w%editrep_sec(isosec_isos))
    plotted = .false.
    if (w%editrep_sec(isosec_isos)%open) then
       idel = 0

       ! histogram of the values backing the mesh, with one draggable line
       ! per isosurface
       if (w%rep%iso%nhist > 0) then
          ! the width the value axis will get, for the tick spacing below
          call igGetContentRegionAvail(szavail)
          plotw = szavail%x - iw_calcwidth(8,0)
          str1 = "##isohistogram" // c_null_char
          szplot%x = -1._c_float
          szplot%y = iw_calcheight(1,5,.false.)
          if (ipBeginPlot(c_loc(str1),szplot,ior(ior(ImPlotFlags_NoTitle,ImPlotFlags_NoLegend),&
             ior(ImPlotFlags_NoInputs,ImPlotFlags_NoMouseText)))) then
             plotted = .true.
             ! no tick marks
             str1 = "Field value" // c_null_char
             str2 = "Points" // c_null_char
             call ipSetupAxes(c_loc(str1),c_loc(str2),ImPlotAxisFlags_NoTickMarks,&
                ImPlotAxisFlags_NoTickMarks)
             call ipSetupAxisScale(ImAxis_X1,implot_scale(w%rep%iso%hist_xscale))
             call ipSetupAxisScale(ImAxis_Y1,implot_scale(w%rep%iso%hist_yscale))

             ! the staircase binned to match the value axis
             hx = w%rep%iso%hist_x(:,w%rep%iso%hist_xscale)
             hy = w%rep%iso%hist_y(:,w%rep%iso%hist_xscale)

             ! explicit limits, always locked
             xlo = w%rep%iso%frange(1)
             xhi = w%rep%iso%frange(2)
             if (w%rep%iso%hist_xscale == hscale_asinh .and. xlo*xhi >= 0d0) then
                xeps = 1d-6 * max(abs(xlo),abs(xhi))
                xlo = min(xlo,-xeps)
                xhi = max(xhi,xeps)
             end if
             call ipSetupAxisLimits(ImAxis_X1,real(xlo,c_double),real(xhi,c_double),&
                ImPlotCond_Always)

             ! decade ticks, spaced so their labels do not run into each other.
             if (w%rep%iso%hist_xscale == hscale_log .and. xlo > 0d0) then
                ntick = log_ticks(xlo,xhi,plotw,tickv)
                if (ntick >= 2) &
                   call ipSetupAxisTicksValues(ImAxis_X1,c_loc(tickv),int(ntick,c_int),.false._c_bool)
             end if
             if (w%rep%iso%hist_yscale == hscale_log) then
                call ipSetupAxisLimits(ImAxis_Y1,0.5_c_double,real(maxval(hy)*2d0,c_double),&
                   ImPlotCond_Always)
             else
                call ipSetupAxisLimits(ImAxis_Y1,0._c_double,real(maxval(hy)*1.05d0,c_double),&
                   ImPlotCond_Always)
             end if

             ! outline only
             str1 = "Distribution" // c_null_char
             colhist = ImVec4(0.78_c_float,0.78_c_float,0.78_c_float,1._c_float)
             call ipSetNextLineStyle(colhist,hist_lwidth)
             call ipPlotLine(c_loc(str1),c_loc(hx),c_loc(hy),&
                int(w%rep%iso%nhist,c_int),ImPlotLineFlags_None,0_c_int)

             ! one draggable line per isosurface, in its own colour
             iheld = w%editrep_isoline ! the line held in the previous frame (0 = none)
             iline = iheld
             if (iline < 1 .or. iline > w%rep%iso%niso) then
                iline = 1
                call igGetMousePos(mpos)
                dmin = huge(dmin)
                do i = 1, w%rep%iso%niso
                   call ipPlotToPixels(real(w%rep%iso%slot(i)%isoval,c_double),1._c_double,&
                      ImAxis_X1,ImAxis_Y1,pxline,pyline)
                   dx = abs(real(pxline - mpos%x,8))
                   if (dx < dmin) then
                      dmin = dx
                      iline = i
                   end if
                end do
             end if
             w%editrep_isoline = 0
             do i = 1, w%rep%iso%niso
                associate (s => w%rep%iso%slot(i))
                  xdrag = real(s%isoval,c_double)
                  colline = ImVec4(s%rgb(1),s%rgb(2),s%rgb(3),1._c_float)
                  dtflags = ImPlotDragToolFlags_None
                  if (i /= iline) dtflags = ImPlotDragToolFlags_NoInputs
                  if (logical(ipDragLineX(int(i-1,c_int),xdrag,colline,hist_lwdrag,dtflags))) then
                     ! keep the grab on this line for as long as it is held,
                     ! wherever the cursor goes
                     w%editrep_isoline = i
                     xnew = max(min(real(xdrag,8),w%rep%iso%frange(2)),w%rep%iso%frange(1))
                     ! a held but motionless line changes nothing: rebuilding
                     ! the scene for it would be pure waste
                     if (xnew /= s%isoval) then
                        s%isoval = xnew
                        w%rep%iso%isoval_pending = .false. ! the user chooses the level
                        ! a flat isosurface is only re-triangulated, and follows
                        ! the line as it slides. A mapped one also pays a map
                        ! evaluation at every vertex of the new mesh, which is too
                        ! much for every frame of a drag: it waits for the release
                        if (s%imap_mode == iso_map_color) changed = .true.
                     end if
                  end if
                end associate
             end do
             ! the level of a mapped isosurface lands when its line is let go
             if (iheld >= 1 .and. w%editrep_isoline == 0) then
                if (iheld <= w%rep%iso%niso) then
                   if (w%rep%iso%slot(iheld)%imap_mode /= iso_map_color) changed = .true.
                end if
             end if
             call ipEndPlot()
          end if
          call iw_tooltip("Distribution of the values of the field over the grid data.&
             & Drag the vertical line to change the isovalue of the isosurface drawn in that color.",ttshown)
       end if

       if (w%rep%iso%nhist > 0) then
          ! axis scales
          call iw_text("Scale x",alignframe=.true.)
          nsc = 0
          do i = 1, hscale_num
             if (.not.w%rep%iso%hist_have(i)) cycle
             nsc = nsc + 1
             scmap(nsc) = i
             if (i == w%rep%iso%hist_xscale) isc = nsc
          end do
          str1 = ""
          do i = 1, nsc
             str1 = str1 // trim(iso_hscale_name(scmap(i))) // c_null_char
          end do
          call iw_combo_simple("##isohistxscale",str1,isc,sameline=.true.,changed=ch,startsatone=.true.)
          if (ch) w%rep%iso%hist_xscale = scmap(max(min(isc,nsc),1))
          call iw_tooltip("Scale of the value axis",ttshown)

          call iw_text("y",alignframe=.true.,gap=.true.)
          isc = 1
          str1 = ""
          do i = 1, size(iso_hscale_y)
             str1 = str1 // trim(iso_hscale_name(iso_hscale_y(i))) // c_null_char
             if (iso_hscale_y(i) == w%rep%iso%hist_yscale) isc = i
          end do
          call iw_combo_simple("##isohistyscale",str1,isc,sameline=.true.,changed=ch,startsatone=.true.)
          if (ch) w%rep%iso%hist_yscale = iso_hscale_y(max(min(isc,size(iso_hscale_y)),1))
          call iw_tooltip("Scale of the count axis",ttshown)
       else
          call iw_text("The distribution of the values of the field appears here once the&
             & grid has been calculated",disabled=.true.,wrap=.true.)
       end if

       ! the isosurfaces of this object: one row each
       tflags = ImGuiTableFlags_None
       tflags = ior(tflags,ImGuiTableFlags_RowBg)
       tflags = ior(tflags,ImGuiTableFlags_Borders)
       tflags = ior(tflags,ImGuiTableFlags_SizingFixedFit)
       str1 = "##isotable" // c_null_char
       ! the table grows with the list
       sztab%x = 0
       sztab%y = 0
       ! the range prefix of the level tooltips does not depend on the row
       haverange = (w%rep%iso%frange(1) <= w%rep%iso%frange(2))
       if (haverange) &
          str3 = "Value of the field on this isosurface, in atomic units (data range: " //&
          string(w%rep%iso%frange(1),'e',decimal=4) // " to " //&
          string(w%rep%iso%frange(2),'e',decimal=4) // ")"
       if (igBeginTable(c_loc(str1),5,tflags,sztab,0._c_float)) then
          ! the row-control column keeps the width of its widgets even when it is empty
          call iw_table_column("",id=0,flags=ImGuiTableColumnFlags_WidthFixed,&
             width=max(4._c_float,iw_calcwidth(1,1,ncheck=1)))
          call iw_table_column("Mode",id=1,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_column("Color/map",id=2,flags=ImGuiTableColumnFlags_WidthFixed,&
             width=iw_calcwidth(12,1))
          ! the isovalue drag sizes itself from the integer digits of the data
          ! range, so it takes the slack; the readout beside it is a fixed width
          call iw_table_column("Isovalue",id=3,flags=ImGuiTableColumnFlags_WidthStretch)
          call iw_table_column("Encloses",id=4,flags=ImGuiTableColumnFlags_WidthFixed,&
             width=iw_calcwidth(13,0))
          ! one row per isosurface; the headers explain the columns
          call iw_table_headers_row(tooltips=c_null_char //&
             "Where the color of each isosurface comes from: a single color, or the values of a&
             & field or an expression mapped on it" // c_null_char //&
             "The color of the isosurface, or the field or expression mapped on it. Click a row&
             & to edit the colors of a mapped isosurface below the table" // c_null_char //&
             "Value of the field on each isosurface (atomic units); the lines of the histogram&
             & above can be dragged too" // c_null_char //&
             "What each isosurface encloses: the fraction of the integral of |f| over the region,&
             & and the fraction of its volume" // c_null_char,ttshown=ttshown)

          do i = 1, w%rep%iso%niso
             associate (s => w%rep%iso%slot(i))
               call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
               ! draw this isosurface, and remove it (never the last one)
               if (igTableSetColumnIndex(0)) then
                  if (iw_checkbox("##isoshown" // string(i),s%shown)) changed = .true.
                  call iw_tooltip("Draw this isosurface in the view",ttshown)
                  if (w%rep%iso%niso > 1) then
                     call igSameLine(0._c_float,-1._c_float)
                     if (iw_close_button("##isodel" // string(i))) idel = i
                     call iw_tooltip("Remove this isosurface",ttshown)
                  end if
               end if
               ! where the color of this isosurface comes from
               if (igTableSetColumnIndex(1)) then
                  imode = s%imap_mode
                  call iw_combo_simple("##isomapmode" // string(i),iso_map_optstr,imode,changed=ch)
                  if (ch .and. imode /= s%imap_mode) then
                     s%imap_mode = imode
                     ! first time this isosurface is mapped: start from the
                     ! field it is an isosurface of, which always exists
                     if (s%imap_mode == iso_map_field .and. s%mapref%id < 0) s%mapref = w%rep%iso%fref
                     w%rep%iso%isel = i
                     changed = .true.
                  end if
                  call iw_tooltip("Whether this isosurface has a single color or takes it&
                     & from the values of another field or expression",ttshown)
               end if
               ! the color itself
               if (igTableSetColumnIndex(2)) then
                  if (s%imap_mode == iso_map_field) then
                     ifield = s%mapref%id
                     if (iw_field_combo("##isomapfield" // string(i),isys,ifield)) then
                        call s%set_map_field(isys,ifield)
                        w%rep%iso%isel = i
                        changed = .true.
                     end if
                     call iw_tooltip("Field whose values color this isosurface",ttshown)
                  elseif (s%imap_mode == iso_map_expr) then
                     call igGetContentRegionAvail(szavail)
                     call igSetNextItemWidth(szavail%x)
                     if (iw_inputtext("##isomapexpr" // string(i),bufsize=iso_explen,&
                        textf=s%mapexpr,notlive=.true.)) then
                        ! a new expression is a new quantity, like a new field
                        s%maperr = ""
                        s%icmap_auto = .true.
                        s%maprange_auto = .true.
                        w%rep%iso%isel = i
                        changed = .true.
                     end if
                     call iw_tooltip("Expression whose values color this isosurface."//newline//&
                        iw_arith_help,ttshown)
                  else
                     rgba(1:3) = s%rgb
                     rgba(4) = s%alpha
                     if (iw_coloredit("##isocol" // string(i),rgba=rgba)) then
                        s%rgb = rgba(1:3)
                        s%alpha = rgba(4)
                        changed = .true.
                     end if
                     call iw_tooltip("Color and opacity of this isosurface",ttshown)
                  end if
               end if
               ! the level: this widget is notlive, so its re-triangulation
               ! runs on commit rather than on every frame of the drag
               if (igTableSetColumnIndex(3)) then
                  ! a drag proportional to the level (1% per pixel); from
                  ! zero, start at the scale of the range of the field
                  speed = 0.01d0 * abs(s%isoval)
                  if (s%isoval == 0d0) then
                     speed = 1d-4
                     if (haverange) speed = 0.01d0 * maxval(abs(w%rep%iso%frange))
                  end if
                  ! same as the histogram line: a mapped isosurface is rebuilt on
                  ! the commit (the drag let go, or the typed value entered),
                  ! a flat one on every step of the drag
                  if (haverange) then
                     ldum = iw_dragfloat_real8("##isoval" // string(i),x1=s%isoval,&
                        speed=speed,sig=4,notlive=.true.,min=w%rep%iso%frange(1),&
                        max=w%rep%iso%frange(2),flags=ImGuiSliderFlags_AlwaysClamp,committed=ch)
                     if (ldum) w%rep%iso%isoval_pending = .false. ! the user chooses the level
                     if (s%imap_mode /= iso_map_color) ldum = ch
                     changed = changed .or. ldum
                     call iw_tooltip(str3,ttshown)
                  else
                     ldum = iw_dragfloat_real8("##isoval" // string(i),x1=s%isoval,&
                        speed=speed,sig=4,notlive=.true.,committed=ch)
                     if (ldum) w%rep%iso%isoval_pending = .false. ! the user chooses the level
                     if (s%imap_mode /= iso_map_color) ldum = ch
                     changed = changed .or. ldum
                     call iw_tooltip("Value of the field on this isosurface (atomic units)",ttshown)
                  end if
               end if
               ! what this isosurface encloses, the number that decides a level
               if (igTableSetColumnIndex(4)) then
                  ihb = hist_bin(s%isoval)
                  if (ihb >= 1) then
                     call iw_text(string(100d0*w%rep%iso%hist_q(ihb),'f',decimal=1) // "%/" //&
                        string(100d0*w%rep%iso%hist_v(ihb),'f',decimal=1) // "%",alignframe=.true.)
                  else
                     call iw_text("--",alignframe=.true.)
                  end if
                  ! a row-spanning selectable picks the isosurface whose map
                  ! options are shown under the table
                  ldum = iw_highlight_selectable("##isosel" // string(i),clicked=ch,&
                     selected=(i == w%rep%iso%isel))
                  if (ch) w%rep%iso%isel = i
               end if
             end associate
          end do

          ! the last row adds an isosurface, with a level and a color picked
          ! from the ones already there
          call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
          if (igTableSetColumnIndex(1)) then
             if (iw_button("Add##isoadd")) then
                call w%rep%iso%add_iso()
                changed = .true.
             end if
             call iw_tooltip("Add an isosurface to this object",ttshown)
          end if
          call igEndTable()
       end if
       if (idel > 0) then
          call w%rep%iso%del_iso(idel)
          ! the slots above the deleted one moved down
          if (idel < w%rep%iso%isel) w%rep%iso%isel = w%rep%iso%isel - 1
          changed = .true.
       end if
    end if
    if (.not.plotted .and. w%editrep_isoline /= 0) then
       ! the histogram did not draw this frame: treat the held line as
       ! released so a mapped isosurface commits its pending rebuild
       if (w%editrep_isoline >= 1 .and. w%editrep_isoline <= w%rep%iso%niso) then
          if (w%rep%iso%slot(w%editrep_isoline)%imap_mode /= iso_map_color) changed = .true.
       end if
       w%editrep_isoline = 0
    end if

    ! the options of the field map of the selected isosurface, underneath the
    ! table: colormap, opacity, the range the colormap spans and its legend.
    ! Only a mapped isosurface has any (a flat one carries its color and
    ! opacity in the table swatch), but the block is drawn either way, greyed
    ! out: its height must not depend on which row is selected, or picking a
    ! row would shift everything under it. Only an expression adds a line to
    ! it, for the help of what is being written
    if (w%rep%iso%niso < 1) return
    w%rep%iso%isel = max(min(w%rep%iso%isel,w%rep%iso%niso),1)
    call iw_separatortext("Color map of isosurface " // string(w%rep%iso%isel),w%editrep_sec(isosec_cmap))
    if (.not.w%editrep_sec(isosec_cmap)%open) return
    addcb = .false.
    associate (s => w%rep%iso%slot(w%rep%iso%isel))
       ! two questions, and they are not the same one. Whether this isosurface
       ! is mapped at all decides what the user may edit -- the colormap, the
       ! opacity (which in map mode lives nowhere else) and the range policy
       ! stay editable while the surface is hidden or not yet calculated.
       ! Whether its colors have actually been computed decides what may be
       ! reported: asking the state, rather than clearing it wherever it could
       ! go stale, is what keeps the legend from describing a surface that is
       ! gone -- a field change, or a grid that has not been calculated yet
       ismapped = (s%imap_mode == iso_map_field)
       if (ismapped) ismapped = s%mapref%ok(sys(isys))
       if (s%imap_mode == iso_map_expr) ismapped = (len_trim(s%mapexpr) > 0)
       hascolors = ismapped
       if (hascolors) hascolors = s%built .and. allocated(s%mesh%rgbv)

       ! the help and the error are messages: they stay legible
       if (s%imap_mode == iso_map_expr) then
          call iw_text("Expression",alignframe=.true.)
          call iw_helpermark(iw_arith_help)
          if (iw_expression_helper("##isoexprhelp",isys,iw_exprctx_iso,textf=s%mapexpr,&
             ttshown=ttshown)) then
             ! an expression built by inserting is applied when it is
             ! valid; until then, show what is wrong with it
             call sys(isys)%check_expression(trim(s%mapexpr),experr)
             s%maperr = experr
             if (len_trim(experr) == 0) then
                ! a new expression is a new quantity, like a new field
                s%icmap_auto = .true.
                s%maprange_auto = .true.
                changed = .true.
             end if
          end if
       end if
       if (len_trim(s%maperr) > 0) &
          call iw_text("Error: " // trim(s%maperr),danger=.true.,wrap=.true.)

       if (.not.ismapped) call igBeginDisabled(.true._c_bool)
       ! colormap
       ch = colormap_widget(s%icmap,s%icmap_auto,"isomap","Colors the values of the map field are drawn with",&
          .false.,ttshown)
       changed = changed .or. ch

       ! opacity (in color mode this lives in the color picker)
       alpha8 = real(s%alpha,8)
       call iw_text("Opacity",alignframe=.true.,gap=.true.)
       if (iw_dragfloat_real8("##isomapalpha",x1=alpha8,speed=0.01d0,min=0d0,max=1d0,&
          decimal=2,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)) then
          s%alpha = real(alpha8,c_float)
          changed = .true.
       end if
       call iw_tooltip("Opacity of this isosurface (1 = opaque)",ttshown)

       ! the range the colormap spans, and whether it follows the data
       wasauto = s%maprange_auto
       ch = maprange_widgets(s%maprange,s%maprange_auto,hascolors,"isomap",&
          "Span the colormap over the values the map field takes on this isosurface",ttshown)
       changed = changed .or. ch
       ! the range is recomputed by the pass that evaluates the map
       ! field, so switching it back on asks for that pass again
       if (s%maprange_auto .and. .not.wasauto) s%imap_built = -1

       ! the legend
       rlo = s%maprange(1)
       rhi = s%maprange(2)
       if (rhi <= rlo) then
          reps = max(1d-6 * abs(rlo),1d-12)
          rlo = rlo - reps
          rhi = rhi + reps
       end if
       call draw_colorbar(s%icmap,rlo,rhi,hascolors)
       if (.not.ismapped) call igEndDisabled()

       ! a color bar object in the view for this isosurface; it is made
       ! after this block, because adding an object to the scene can
       ! move the objects (and this one with them)
       addcb = addcolorbar_button("iso","this isosurface",.not.iso_slot_hascolors(s,isys),ttshown)

       ! what the colors could not cover, where there are colors
       if (hascolors .and. s%mapoutdomain) then
          if (s%imap_mode == iso_map_expr) then
             call iw_text("The expression could not be evaluated on part of this&
                & isosurface (shown in grey)",danger=.true.,wrap=.true.)
          else
             call iw_text("Some of this isosurface is outside the domain of the map&
                & field (shown in grey)",danger=.true.,wrap=.true.)
          end if
       end if
    end associate
    if (addcb) call editrep_add_colorbar(w,iview)

  contains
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

    !> Decade tick values between vlo and vhi (both positive) for a
    !> logarithmic axis wpix pixels long, thinned so that the labels do
    !> not overlap. Returns how many were written into tv.
    function log_ticks(vlo,vhi,wpix,tv) result(nt)
      real*8, intent(in) :: vlo, vhi
      real(c_float), intent(in) :: wpix
      real(c_double), intent(out) :: tv(:)
      integer :: nt

      integer :: e, emin, emax, estep, nmax

      nt = 0
      if (vlo <= 0d0 .or. vhi <= vlo) return
      emin = ceiling(log10(vlo) - 1d-10)
      emax = floor(log10(vhi) + 1d-10)
      if (emax < emin) return

      ! how many labels fit: a decade label is about six characters wide,
      ! and they need a gap of their own between them
      nmax = max(int(wpix / iw_calcwidth(9,0)),2)
      estep = max((emax - emin + nmax - 1) / nmax,1)

      do e = emin, emax, estep
         if (nt >= size(tv)) exit
         nt = nt + 1
         tv(nt) = 10d0**e
      end do
      if (nt < 2) nt = 0

    end function log_ticks

    !> Draw the color legend of a field map: the colormap icmap as a
    !> horizontal bar from vlo (left) to vhi (right), with tick labels at
    !> round values underneath. With filled false the bar is drawn empty:
    !> nothing is mapped, but the legend keeps its height so that picking
    !> a row in the table does not shift what is under it. Drawn here
    !> rather than with implot's ColormapScale, which labels the ticks its
    !> locator places outside the range and then clips them.
    subroutine draw_colorbar(icmap,vlo,vhi,filled)
      integer, intent(in) :: icmap
      real*8, intent(in) :: vlo, vhi
      logical, intent(in) :: filled

      integer, parameter :: nband = 64 ! bands the gradient is drawn with

      integer :: i, ndec, nlab
      integer*8 :: i8
      logical :: usesci
      real*8 :: step, v, span
      real(c_float) :: barw, barh, pad, xa, xb, wl
      real(c_float) :: lut(3,nband)
      type(ImVec2) :: p0, pa, pb, szdum
      type(ImVec4) :: col
      type(c_ptr) :: dl
      character(kind=c_char,len=:), allocatable, target :: strl

      span = vhi - vlo

      ! a wide, short bar: the window is short of height, not of width
      barh = 1.2_c_float * fontsize%y
      pad = 0.3_c_float * fontsize%y
      call igGetContentRegionAvail(szdum)
      barw = max(szdum%x - 2._c_float * fontsize%x,iw_calcwidth(20,0))
      call igGetCursorScreenPos(p0)
      dl = igGetWindowDrawList()

      ! the gradient, in bands from the left (vlo) to the right (vhi), then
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

         nlab = max(int(barw / iw_calcwidth(12,0)),1)
         step = nice_step(span,nlab)
         ndec = max(-floor(log10(step)),0)
         usesci = (ndec > 8 .or. max(abs(vlo),abs(vhi)) >= 1d5)
         ! 64-bit bounds: v/step is unbounded for a small user-typed range
         ! at a large offset, even though the tick count itself is bounded
         do i8 = ceiling(vlo/step - 1d-10,8), floor(vhi/step + 1d-10,8)
            v = real(i8,8) * step
            if (v < vlo .or. v > vhi) cycle
            if (usesci) then
               strl = string(v,'e',decimal=2) // c_null_char
            elseif (ndec == 0) then
               strl = string(nint(v)) // c_null_char ! whole numbers, without a trailing dot
            else
               strl = string(v,'f',decimal=ndec) // c_null_char
            end if
            wl = iw_textwidth(strl)
            xa = p0%x + barw * real((v - vlo) / span,c_float) - 0.5_c_float * wl
            xa = min(max(xa,p0%x),p0%x + barw - wl)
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

    end subroutine draw_colorbar

    !> ImPlot axis scale for one of the hscale_* ids.
    function implot_scale(is) result(isc_)
      integer, intent(in) :: is
      integer(c_int) :: isc_

      if (is == hscale_log) then
         isc_ = ImPlotScale_Log10
      elseif (is == hscale_asinh) then
         isc_ = ImPlotScale_SymLog
      else
         isc_ = ImPlotScale_Linear
      end if

    end function implot_scale

    !> Index of the bin containing the value x in the binning the
    !> cumulative arrays use: logarithmic in |x| over hist_cumrange.
    !> Returns 0 when there is no histogram or x is zero (a zero
    !> isosurface encloses everything, which the caller reports as
    !> unavailable rather than as 100%).
    function hist_bin(x) result(ib)
      real*8, intent(in) :: x
      integer :: ib

      real*8 :: t, lo, hi

      ib = 0
      if (w%rep%iso%nhist <= 0) return
      if (x == 0d0) return
      lo = w%rep%iso%hist_cumrange(1)
      hi = w%rep%iso%hist_cumrange(2)
      if (hi <= lo) return
      t = (log10(abs(x)) - lo) / (hi - lo)
      ib = min(max(1 + int(t * iso_nhist),1),iso_nhist)

    end function hist_bin

  end function draw_editrep_isosurface

  !> The Region section of a form in system isys (the isosurface
  !> editor, the cube window): the mode iregion (an iso_region_*,
  !> reset to the first one the system kind offers if it does not
  !> offer it) and the coordinates x of the region, in the layout of
  !> iso_region_to_box. sec = the state of the section; sfx = the
  !> prefix of the widget IDs; what = what is calculated over the
  !> region, for the tooltip of the modes ("the isosurface"). ipick:
  !> the row whose Pick button was clicked (-1 = none; pickoff
  !> disables them). If nativeok, the mode region_native (the nodes of
  !> a grid field) is offered too. periodic: whether the grid on the
  !> region repeats with the lattice (default: on the whole cell and
  !> the native grid), noted in crystals. bboxbuf: the buffer (Å) of
  !> the bounding-box mode when it is seeded (default
  !> iso_bbox_buffer_def). Returns whether anything changed.
  module function region_form(isys,iregion,x,sec,sfx,what,ttshown,ipick,pickoff,nativeok,periodic,&
     bboxbuf) result(changed)
    use systems, only: sys
    use representations, only: iso_region_cell, iso_region_frac, iso_region_ortho, iso_region_parallel,&
       iso_region_simplebox, iso_region_cube, iso_region_bbox, iso_region_name, iso_region_desc,&
       iso_knd_cry, iso_knd_mol, iso_region_modes_cry, iso_region_modes_mol, iso_region_seed
    use utils, only: iw_tooltip_wrapwidth, iw_text, iw_tooltip, iw_dragfloat_real8, iw_calcwidth, iw_button, iw_separatortext,&
       igIsItemHovered_delayed
    use gui_main, only: g, tooltip_enabled, tooltip_delay
    use tools_io, only: string
    integer, intent(in) :: isys
    integer, intent(inout) :: iregion
    real*8, intent(inout) :: x(3,0:3)
    type(iw_section), intent(inout) :: sec
    character(len=*), intent(in) :: sfx, what
    logical, intent(inout) :: ttshown
    integer, intent(out) :: ipick
    logical, intent(in), optional :: pickoff
    logical, intent(in), optional :: nativeok
    logical, intent(in), optional :: periodic
    real*8, intent(in), optional :: bboxbuf
    logical :: changed

    integer :: i, iknd, nmode, nrow
    integer :: rmodes(size(iso_region_modes_mol)+size(iso_region_modes_cry)+1)
    logical :: ch, pickoff_, isper
    logical(c_bool) :: is_selected
    character(kind=c_char,len=:), allocatable, target :: str1, str2
    character(len=:), allocatable :: str3
    type(ImVec2) :: szero

    changed = .false.
    ipick = -1
    pickoff_ = .false.
    if (present(pickoff)) pickoff_ = pickoff
    szero%x = 0
    szero%y = 0

    ! the modes this system kind offers, the native grid first
    nmode = 0
    if (present(nativeok)) then
       if (nativeok) then
          nmode = 1
          rmodes(1) = region_native
       end if
    end if
    if (sys(isys)%c%ismolecule) then
       iknd = iso_knd_mol
       rmodes(nmode+1:nmode+size(iso_region_modes_mol)) = iso_region_modes_mol
       nmode = nmode + size(iso_region_modes_mol)
    else
       iknd = iso_knd_cry
       rmodes(nmode+1:nmode+size(iso_region_modes_cry)) = iso_region_modes_cry
       nmode = nmode + size(iso_region_modes_cry)
    end if
    ! reset a staged mode this system kind does not offer
    if (all(rmodes(1:nmode) /= iregion)) then
       iregion = rmodes(1)
       if (iregion /= region_native) call iso_region_seed(isys,iregion,x,bboxbuf)
       changed = .true.
    end if
    call iw_separatortext("Region",sec)
    if (.not.sec%open) return

    call iw_text("Mode",alignframe=.true.)
    str1 = "##" // sfx // "region" // c_null_char
    str2 = mode_name(iregion) // c_null_char
    call igSameLine(0._c_float,-1._c_float)
    call igSetNextItemWidth(iw_calcwidth(len(iso_region_name)+4,0))
    if (igBeginCombo(c_loc(str1),c_loc(str2),ImGuiComboFlags_None)) then
       do i = 1, nmode
          is_selected = (iregion == rmodes(i))
          str2 = mode_name(rmodes(i)) // c_null_char
          if (igSelectable_Bool(c_loc(str2),is_selected,ImGuiSelectableFlags_None,szero)) then
             if (iregion /= rmodes(i)) then
                iregion = rmodes(i)
                if (iregion /= region_native) call iso_region_seed(isys,iregion,x,bboxbuf)
                changed = .true.
             end if
          end if
          if (is_selected) &
             call igSetItemDefaultFocus()
       end do
       call igEndCombo()
    end if
    ! the modes explained in a tooltip, one per line
    if (igIsItemHovered_delayed(ImGuiHoveredFlags_None,tooltip_delay,ttshown)) then
       if (tooltip_enabled .and. igIsMouseHoveringRect(g%LastItemData%NavRect%min,&
          g%LastItemData%NavRect%max,.false._c_bool)) then
          call igBeginTooltip()
          ! wrap at the width of the other tooltips, never at the window
          ! edge: a tooltip sizes itself to its content, so edge-wrapped
          ! text is measured one word per line in the hidden first frame
          ! and the tooltip shows up thousands of pixels tall for a frame
          call igPushTextWrapPos(iw_tooltip_wrapwidth())
          call iw_text("Region over which " // what // " is calculated:")
          call iw_text("")
          do i = 1, nmode
             if (rmodes(i) == region_native) then
                call iw_text(mode_name(rmodes(i)) // " = The nodes of the grid field itself")
             else
                call iw_text(mode_name(rmodes(i)) // " = " // trim(iso_region_desc(rmodes(i))))
             end if
          end do
          if (.not.sys(isys)%c%ismolecule) then
             call iw_text("")
             call iw_text("Periodic = the grid repeats with the lattice; only the whole cell can give&
                & a periodic grid")
          end if
          call igPopTextWrapPos()
          call igEndTooltip()
       end if
    end if

    ! in crystals, whether the grid on the region repeats with the
    ! lattice: given by the caller, else only on the whole cell. The
    ! explanation is in the tooltip of the modes: a delayed tooltip on
    ! a plain text does not show
    if (.not.sys(isys)%c%ismolecule) then
       isper = (iregion == iso_region_cell .or. iregion == region_native)
       if (present(periodic)) isper = periodic
       if (isper) then
          call iw_text("Periodic",disabled=.true.,sameline=.true.)
       else
          call iw_text("Not periodic",disabled=.true.,sameline=.true.)
       end if
    end if

    ! Region coordinates
    if (iregion == iso_region_bbox) then
       call iw_text("Buffer (Å)",alignframe=.true.)
       ch = iw_dragfloat_real8("##" // sfx // "rgnbuf",x1=x(1,1),sameline=.true.,&
          speed=0.05d0,decimal=3,min=0d0,flags=ImGuiSliderFlags_AlwaysClamp)
       changed = changed .or. ch
       x(2:3,1) = x(1,1)
       call iw_tooltip("Distance added around the bounding box of the atoms, in&
          & every direction",ttshown)
    elseif (iregion == iso_region_simplebox .or. iregion == iso_region_cube) then
       ! both labels padded to the width of the longest, so the drags line up
       ! and do not shift when the mode changes
       if (iregion == iso_region_cube) then
          str3 = "Half-length (Å)"
       else
          str3 = "Half-lengths (Å)"
       end if
       call iw_text(string("x0 (Å)",length=len("Half-lengths (Å)")),alignframe=.true.)
       ch = iw_dragfloat_real8("##" // sfx // "rgn0",x3=x(:,0),sameline=.true.,&
          speed=0.05d0,decimal=3)
       changed = changed .or. ch
       call iw_tooltip(region_point_tooltip(0),ttshown)
       call pick_button(0)
       call iw_text(string(str3,length=len("Half-lengths (Å)")),alignframe=.true.)
       if (iregion == iso_region_cube) then
          ch = iw_dragfloat_real8("##" // sfx // "rgn1",x1=x(1,1),sameline=.true.,&
             speed=0.05d0,decimal=3,min=0d0,flags=ImGuiSliderFlags_AlwaysClamp)
          x(2:3,1) = x(1,1)
       else
          ch = iw_dragfloat_real8("##" // sfx // "rgn1",x3=x(:,1),sameline=.true.,&
             speed=0.05d0,decimal=3,min=0d0,flags=ImGuiSliderFlags_AlwaysClamp)
       end if
       changed = changed .or. ch
       call iw_tooltip(region_point_tooltip(1),ttshown)
    elseif (iregion /= iso_region_cell .and. iregion /= region_native) then
       nrow = 1 ! last drag row: the far corner, or the third edge endpoint
       if (iregion == iso_region_parallel) nrow = 3
       do i = 0, nrow
          str3 = "##" // sfx // "rgn" // string(i)
          if (iregion == iso_region_frac) then
             call iw_text("x" // string(i),alignframe=.true.)
             ch = iw_dragfloat_real8(str3,x3=x(:,i),sameline=.true.,&
                speed=0.01d0,decimal=4)
          else
             call iw_text("x" // string(i) // " (Å)",alignframe=.true.)
             ch = iw_dragfloat_real8(str3,x3=x(:,i),sameline=.true.,&
                speed=0.05d0,decimal=3)
          end if
          changed = changed .or. ch
          call iw_tooltip(region_point_tooltip(i),ttshown)
          call pick_button(i)
       end do
    end if

  contains

    !> The name of region mode im in this system kind.
    function mode_name(im) result(str)
      integer, intent(in) :: im
      character(len=:), allocatable :: str

      if (im == region_native) then
         str = "Native grid"
      else
         str = trim(iso_region_name(im,iknd))
      end if

    end function mode_name

    !> The Pick button of region coordinate row irow: the row is
    !> returned in ipick, for the caller to arm a pick in its view.
    subroutine pick_button(irow)
      integer, intent(in) :: irow

      if (iw_button("Pick##" // sfx // "rgnpick" // string(irow),sameline=.true.,disabled=pickoff_)) &
         ipick = irow
      call iw_tooltip("Pick this point in the view: click an atom to use its position,&
         & or empty space to use the clicked point",ttshown)

    end subroutine pick_button

    !> Tooltip text for region coordinate row i (0 = origin/first
    !> corner/center) of the region mode.
    function region_point_tooltip(i) result(str)
      integer, intent(in) :: i
      character(len=:), allocatable :: str

      if (iregion == iso_region_frac) then
         if (i == 0) then
            str = "First corner of the region (fractional coordinates)"
         else
            str = "Second corner of the region (fractional coordinates)"
         end if
      elseif (iregion == iso_region_ortho) then
         if (i == 0) then
            str = "First corner of the region (Cartesian coordinates, Å)"
         else
            str = "Second corner of the region (Cartesian coordinates, Å)"
         end if
      elseif (iregion == iso_region_parallel) then
         if (i == 0) then
            str = "Origin of the region parallelepiped (Cartesian coordinates, Å)"
         else
            str = "Endpoint of edge " // string(i) // " of the region parallelepiped (Cartesian, Å)"
         end if
      elseif (iregion == iso_region_cube) then
         if (i == 0) then
            str = "Center of the region (Cartesian coordinates, Å); seeded with the molecular centroid"
         else
            str = "Half the edge length of the cube"
         end if
      else ! iso_region_simplebox
         if (i == 0) then
            str = "Center of the region (Cartesian coordinates, Å); seeded with the molecular centroid"
         else
            str = "Half the box length along each Cartesian axis"
         end if
      end if

    end function region_point_tooltip
  end function region_form

  !> The Grid section of a form in system isys: the coarseness level
  !> of the grid over the staged region (iso_region_* mode iregion,
  !> box from iso_region_to_box, degenerate if not okbox) as the
  !> isosurface editor stages it: the native grid of grid field
  !> ifield (offered if navail), a named level, or a custom grid given
  !> as nptscustom points or a resolution ptsangcustom (icustom), and
  !> the dimensions nn the level gives (all-zero for the native grid
  !> and for a degenerate region; capped if the total was). sec = the
  !> state of the section (the level is reset from native when it is
  !> not available even if the section is closed); sfx = the prefix
  !> of the widget IDs; what = what is calculated on the grid, for the
  !> tooltips ("the isosurface"). Returns whether the level or the
  !> custom grid changed.
  module function grid_level_form(isys,ifield,iregion,box,okbox,navail,ilevel,icustom,nptscustom,&
     ptsangcustom,sec,sfx,what,ttshown,nn,capped) result(changed)
    use systems, only: sys
    use representations, only: iso_level_custom, iso_level_optstr_custom, iso_level_tipstr_custom,&
       iso_defaultlevel, iso_custom_ptsang, iso_custom_mode_optstr, iso_custom_mode_tipstr,&
       iso_ptsang_min, iso_ptsang_max, iso_npts_custom_min, iso_npts_custom_max,&
       iso_stage_grid_size, iso_stage_box_lengths, iso_ptsang_from_npts, iso_level_ptsang
    use utils, only: iw_text, iw_tooltip, iw_combo_simple, iw_dragfloat_real8, iw_intstepper,&
       iw_separatortext
    use tools_io, only: string
    integer, intent(in) :: isys, ifield, iregion
    real*8, intent(in) :: box(3,0:3)
    logical, intent(in) :: okbox, navail
    integer, intent(inout) :: ilevel, icustom, nptscustom(3)
    real*8, intent(inout) :: ptsangcustom
    type(iw_section), intent(inout) :: sec
    character(len=*), intent(in) :: sfx, what
    logical, intent(inout) :: ttshown
    integer, intent(out) :: nn(3)
    logical, intent(out) :: capped
    logical :: changed

    logical :: ch, ch2, ldum
    integer :: ilevprev, ipad, nshow(3)
    integer(c_int) :: ncus(3)
    character(kind=c_char,len=:), allocatable, target :: str1, str2
    character(len=:), allocatable :: str3

    changed = .false.
    if (.not.navail .and. ilevel == 0) then
       ilevel = iso_defaultlevel
       changed = .true.
    end if
    nn = grid_size(ilevel)
    call iw_separatortext("Grid",sec)
    if (.not.sec%open) return

    if (navail) then
       str1 = "Native grid" // c_null_char // iso_level_optstr_custom
       str2 = "The grid of the field itself" // c_null_char // iso_level_tipstr_custom
    else
       str1 = iso_level_optstr_custom
       str2 = iso_level_tipstr_custom
    end if
    ilevprev = ilevel
    call iw_text("Level",alignframe=.true.)
    call iw_combo_simple("##" // sfx // "level",str1,ilevel,startsatone=.not.navail,&
       sameline=.true.,changed=ch,tooltips=str2,ttshown=ttshown)
    changed = changed .or. ch

    ! custom level: the grid given by the user, either as the number of
    ! points along each axis or as a resolution in points per angstrom
    if (ilevel == iso_level_custom) then
       ! arriving at the custom level: start from the grid that was on
       ! screen, written both ways, so either mode continues it. The
       ! resolution is the one those dimensions amount to, not the
       ! level's tabulated value: a named level is floored per axis and
       ! capped in total, so the two need not describe the same grid
       if (ch .and. ilevprev /= iso_level_custom) then
          if (ilevprev == 0) then
             nptscustom = sys(isys)%f(ifield)%grid%n
          elseif (okbox) then
             nptscustom = grid_size(ilevprev)
          end if
          ! only where the dimensions were re-seeded: a degenerate region
          ! leaves both alone, rather than deriving one from the other's
          ! stale value over a zero-volume box
          if (okbox .or. ilevprev == 0) ptsangcustom = npts_to_ptsang(nptscustom)
       end if

       call iw_text("Given as",alignframe=.true.,gap=.true.)
       call iw_combo_simple("##" // sfx // "custom",iso_custom_mode_optstr,icustom,&
          sameline=.true.,changed=ch2,tooltips=iso_custom_mode_tipstr,ttshown=ttshown)
       changed = changed .or. ch2
       ! switching between the two carries the grid over, so the mode
       ! change by itself does not move the grid
       if (ch2 .and. okbox) then
          if (icustom == iso_custom_ptsang) then
             ptsangcustom = npts_to_ptsang(nptscustom)
          else
             ! the dimensions the resolution on screen gives, which the
             ! staged options no longer decode to now that the mode changed
             nptscustom = iso_stage_grid_size(isys,ifield,iregion,iso_level_custom,iso_custom_ptsang,&
                nptscustom,ptsangcustom,box)
          end if
       end if

       if (icustom == iso_custom_ptsang) then
          call iw_text("Resolution (pts/Å)",alignframe=.true.)
          ch = iw_dragfloat_real8("##" // sfx // "ptsang",x1=ptsangcustom,sameline=.true.,&
             speed=0.05d0,decimal=2,min=iso_ptsang_min,max=iso_ptsang_max,&
             flags=ImGuiSliderFlags_AlwaysClamp)
          changed = changed .or. ch
          call iw_tooltip("Number of grid points per angstrom along each axis of the grid",ttshown)
       else
          ncus = nptscustom
          ipad = ceiling(log10(max(maxval(ncus),1) + 0.1))
          call iw_text("Points",alignframe=.true.)
          ldum = iw_intstepper("n1##" // sfx // "npts1",ncus(1),label="n1:",minval=int(iso_npts_custom_min,c_int),&
             maxval=int(iso_npts_custom_max,c_int),ndigit=ipad,notlive=.true.,sameline=.true.)
          ldum = iw_intstepper("n2##" // sfx // "npts2",ncus(2),label="n2:",minval=int(iso_npts_custom_min,c_int),&
             maxval=int(iso_npts_custom_max,c_int),ndigit=ipad,notlive=.true.,sameline=.true.)
          ldum = iw_intstepper("n3##" // sfx // "npts3",ncus(3),label="n3:",minval=int(iso_npts_custom_min,c_int),&
             maxval=int(iso_npts_custom_max,c_int),ndigit=ipad,notlive=.true.,sameline=.true.)
          call iw_tooltip("Number of grid points along each axis of the grid",ttshown)
          if (any(ncus /= nptscustom)) changed = .true.
          nptscustom = ncus
       end if
       nn = grid_size(ilevel)
    end if

    ! the dimensions of the grid
    if (okbox .or. ilevel == 0) then
       nshow = nn
       str3 = ""
       if (ilevel == 0) then
          nshow = sys(isys)%f(ifield)%grid%n
          str3 = " (native)"
       elseif (capped) then
          str3 = " (capped)"
       end if
       if (ilevel /= iso_level_custom .or. icustom == iso_custom_ptsang .or. capped) then
          call iw_text("Grid",alignframe=.true.)
          call iw_text(string(nshow(1)) // " x " // string(nshow(2)) // " x " //&
             string(nshow(3)) // str3,sameline=.true.)
          call iw_tooltip("Dimensions of the grid that will support " // what,ttshown)
       end if
    end if

  contains

    !> The dimensions level ilev gives over the staged region: all-zero
    !> for the native grid and for a degenerate region.
    function grid_size(ilev) result(n)
      integer, intent(in) :: ilev
      integer :: n(3)

      n = 0
      capped = .false.
      if (ilev == 0 .or. .not.okbox) return
      n = iso_stage_grid_size(isys,ifield,iregion,ilev,icustom,nptscustom,ptsangcustom,box,capped)

    end function grid_size

    !> The resolution (points per angstrom) that grid dimensions n
    !> amount to over the staged region, within the bounds a custom
    !> resolution obeys, so the two ways of writing a custom grid agree
    !> on the total number of points.
    function npts_to_ptsang(n) result(pa)
      integer, intent(in) :: n(3)
      real*8 :: pa

      pa = iso_ptsang_from_npts(product(real(n,8)),iso_stage_box_lengths(isys,ifield,iregion,box))
      if (pa <= 0d0) pa = iso_level_ptsang(iso_defaultlevel)
      pa = min(max(pa,iso_ptsang_min),iso_ptsang_max)

    end function npts_to_ptsang

  end function grid_level_form

  !> Show the box with origin x0 and edge vectors v (cell-frame
  !> Cartesian bohr) of a form owned by window uid as a transient
  !> shape of the scene of view iview of system isys, in the shared
  !> style of the region previews.
  module subroutine region_show_box(iview,uid,isys,x0,v)
    use systems, only: sys
    use representations, only: rep_shape, shapekind_box
    integer, intent(in) :: iview
    integer*8, intent(in) :: uid
    integer, intent(in) :: isys
    real*8, intent(in) :: x0(3), v(3,3)

    real*8 :: x00(3)

    if (.not.associated(win(iview)%sc)) return
    if (win(iview)%sc%isinit == 0) return
    x00 = x0
    if (sys(isys)%c%ismolecule) x00 = x00 + sys(isys)%c%molx0
    call win(iview)%sc%show_transient_shapes(uid,1,(/rep_shape(kind=shapekind_box,&
       x1=x00,v=v,rad=region_edgerad,rgb=region_rgb,alpha=region_alpha)/))

  end subroutine region_show_box


  !> Draw the editrep window, critical points class. Returns true if
  !> the representation has changed. ttshown = the tooltip flag.
  module function draw_editrep_cps(w,ttshown) result(changed)
    use systems, only: sys
    use representations, only: cps_rad_def, cps_name
    use utils, only: iw_text, iw_tooltip, iw_checkbox, iw_coloredit, iw_dragfloat_realc,&
       iw_field_combo, iw_calcwidth, iw_separatortext, iw_table_column, iw_table_headers_row
    use param, only: bohrtoa
    use tools_io, only: string
    class(window), intent(inout), target :: w
    logical, intent(inout) :: ttshown
    logical :: changed

    integer :: isys, ifield, i, it, ncount(0:3)
    logical :: ch
    integer(c_int) :: flags
    type(ImVec2) :: sz
    character(kind=c_char,len=:), allocatable, target :: str1

    ! initialize
    changed = .false.
    isys = w%isys

    ! field selector
    call iw_text("Field",alignframe=.true.)
    ifield = w%rep%cps%fref%id
    if (iw_field_combo("##cpsfieldcombo",isys,ifield,width=iw_calcwidth(30,1),&
       nonestr="<field not available>",sameline=.true.)) then
       call w%rep%cps%fref%set(sys(isys),ifield)
       changed = .true.
    end if
    call iw_tooltip("Field whose critical points are displayed",ttshown)
    if (.not.sys(isys)%goodfield(w%rep%cps%fref%id)) then
       call iw_text("The selected field is not available in this system",danger=.true.,wrap=.true.)
       return
    end if

    ! count the critical points in the cell, by type (not the nuclei)
    ncount = 0
    associate(f => sys(isys)%f(w%rep%cps%fref%id))
      do i = sys(isys)%c%nneq+1, f%ncp
         it = f%cp(i)%typind
         if (it >= 0 .and. it <= 3) ncount(it) = ncount(it) + f%cp(i)%mult
      end do
    end associate
    if (all(ncount == 0)) &
       call iw_text("This field has no critical points other than the nuclei (find them in the&
          & Critical Points window)",disabled=.true.,wrap=.true.)

    ! the style: a global radius scale, then the per-type show, color
    ! and radius
    call iw_separatortext("Style",w%editrep_sec(1))
    if (w%editrep_sec(1)%open) then
       call iw_text("Radius scale",alignframe=.true.)
       ch = iw_dragfloat_realc("##cpsradscale",x1=w%rep%cps%radscale,speed=0.01_c_float,&
          min=0.01_c_float,max=10._c_float,decimal=2,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
       call iw_tooltip("Scale factor applied to the radii of all critical points",ttshown)
       changed = changed .or. ch

       ! one row per type: shown, color, radius, and the count in the cell
       flags = ImGuiTableFlags_None
       flags = ior(flags,ImGuiTableFlags_RowBg)
       flags = ior(flags,ImGuiTableFlags_Borders)
       flags = ior(flags,ImGuiTableFlags_SizingFixedFit)
       str1 = "##cpstable" // c_null_char
       sz%x = 0
       sz%y = 0
       if (igBeginTable(c_loc(str1),5,flags,sz,0._c_float)) then
          call iw_table_column("Show",id=0,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_column("Type",id=1,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_column("Color",id=2,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_column("Radius (Å)",id=3,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_column("In cell",id=4,flags=ImGuiTableColumnFlags_WidthStretch)
          call iw_table_headers_row()
          do it = 0, 3
             call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
             if (igTableSetColumnIndex(0)) then
                ch = iw_checkbox("##cpsshow" // string(it),w%rep%cps%show(it))
                call iw_tooltip("Show the critical points of this type",ttshown)
                changed = changed .or. ch
             end if
             if (igTableSetColumnIndex(1)) &
                call iw_text(trim(cps_name(it)),alignframe=.true.)
             if (igTableSetColumnIndex(2)) then
                ch = iw_coloredit("##cpscolor" // string(it),rgb=w%rep%cps%rgb(:,it))
                call iw_tooltip("Color of the critical points of this type",ttshown)
                changed = changed .or. ch
             end if
             if (igTableSetColumnIndex(3)) then
                ch = iw_dragfloat_realc("##cpsrad" // string(it),x1=w%rep%cps%rad(it),speed=0.002_c_float,&
                   min=0.01_c_float,max=2._c_float,scale=real(bohrtoa,c_float),decimal=3,&
                   flags=ImGuiSliderFlags_AlwaysClamp)
                call iw_tooltip("Radius of the critical points of this type in Å, before the scale (default " //&
                   string(real(cps_rad_def,8)*bohrtoa,'f',decimal=3) // " Å)",ttshown)
                changed = changed .or. ch
             end if
             if (igTableSetColumnIndex(4)) &
                call iw_text(string(ncount(it)),alignframe=.true.)
          end do
          call igEndTable()
       end if
    end if

  end function draw_editrep_cps

  !> Draw the editrep window, gradient paths class. Returns true if
  !> the representation has changed.
  module function draw_editrep_gpaths(w,ttshown) result(changed)
    use systems, only: sys, sysc, atlisttype_species
    use gui_main, only: ColorHighlightScene, ColorGpath
    use representations, only: gpaths_rad_def, field_has_cps, gtrace_axis, gtrace_rings, gpaths_style_tube
    use utils, only: iw_text, iw_tooltip, iw_coloredit, iw_dragfloat_realc,&
       iw_field_combo, iw_calcwidth, iw_calcheight, iw_combo_simple, iw_checkbox,&
       iw_table_column, iw_table_headers_row, iw_atom_button, iw_highlight_selectable, iw_button, iw_inputfloat,&
       iw_inputtext, iw_close_button, iw_separatortext
    use param, only: bohrtoa
    use tools_io, only: string
    use tools, only: mergesort
    class(window), intent(inout), target :: w
    logical, intent(inout) :: ttshown
    logical :: changed

    integer :: isys, iview, ifield, ihighlight, highlight_type, i, j, k, ncol, ihover(3)
    integer :: nuniq, ncell, irem, ithov(2), ntc
    integer, allocatable :: iuniq(:,:), icell(:,:)
    integer(c_int) :: istyle, itable
    logical :: ldum
    logical :: ch, typechanged, pathsok, ok
    character(kind=c_char,len=:), allocatable, target :: str1, suffix
    type(c_ptr), target :: clipper
    type(ImGuiListClipper), pointer :: clipper_f
    type(ImVec2) :: sz

    ! initialize
    changed = .false.
    isys = w%isys
    iview = w%anchor_view()
    ihighlight = 0
    highlight_type = atlisttype_species
    ihover = 0

    ! field selector
    call iw_text("Field",alignframe=.true.)
    ifield = w%rep%gpaths%fref%id
    if (iw_field_combo("##gpathsfieldcombo",isys,ifield,width=iw_calcwidth(30,1),&
       nonestr="<field not available>",sameline=.true.)) then
       call w%rep%gpaths%fref%set(sys(isys),ifield)
       changed = .true.
    end if
    call iw_tooltip("Field whose gradient paths are displayed",ttshown)
    ok = sys(isys)%goodfield(w%rep%gpaths%fref%id)
    if (.not.ok) then
       call iw_text("The selected field is not available in this system",danger=.true.,wrap=.true.)
    elseif (.not.field_has_cps(isys,w%rep%gpaths%fref%id,withpaths=.true.)) then
       call iw_text("This field has no gradient paths (find them in the Critical Points window, or&
          & load a checkpoint that has them)",disabled=.true.,wrap=.true.)
    end if

    ! periodicity override
    ch = periodicity_widget(w,ttshown)
    changed = changed .or. ch
    if (.not.ok) return

    ! style of all paths, bond and traced
    pathsok = w%rep%gpaths%paths_ok(isys)
    call iw_separatortext("Style",w%editrep_sec(1))
    if (w%editrep_sec(1)%open) then
       istyle = int(w%rep%gpaths%style,c_int)
       call iw_text("Style",alignframe=.true.)
       call iw_combo_simple("##gpathsstyle","Continuous path" // c_null_char //&
          "String of spheres" // c_null_char,istyle,changed=ch,sameline=.true.,tooltips=&
          "Draw each path as a continuous tube" // c_null_char //&
          "Draw each path as a string of spheres, one per path point" // c_null_char,ttshown=ttshown)
       ! the combo items are in the order of the gpaths_style_* values
       if (ch) then
          w%rep%gpaths%style = int(istyle)
          changed = .true.
       end if

       ! global color and radius: set those of all paths, bond and traced
       call iw_text("Color",alignframe=.true.)
       ch = iw_coloredit("##gpathscolor",rgb=w%rep%gpaths%rgb,sameline=.true.)
       call iw_tooltip("Color of all gradient paths (sets the color of every path in the table&
          & below)",ttshown)
       if (ch) then
          call w%rep%gpaths%apply_style(.true.,.false.)
          changed = .true.
       end if
       call iw_text("Radius (Å)",alignframe=.true.,gap=.true.)
       ch = iw_dragfloat_realc("##gpathsrad",x1=w%rep%gpaths%rad,speed=0.002_c_float,&
          min=0.005_c_float,max=1._c_float,scale=real(bohrtoa,c_float),decimal=3,&
          sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
       call iw_tooltip("Radius of the tubes or spheres of all gradient paths in Å (sets the radius&
          & of every "//&
          "path in the table below; default " // string(real(gpaths_rad_def,8)*bohrtoa,'f',decimal=3) // " Å)",&
          ttshown)
       if (ch) then
          call w%rep%gpaths%apply_style(.false.,.true.)
          changed = .true.
       end if

       ! reset the style
       if (iw_button("Reset##gpathsstylereset",danger=.true.)) then
          w%rep%gpaths%style = gpaths_style_tube
          w%rep%gpaths%rgb = ColorGpath
          w%rep%gpaths%rad = gpaths_rad_def
          call w%rep%gpaths%apply_style(.true.,.true.)
          changed = .true.
       end if
       call iw_tooltip("Reset the style of all gradient paths to the defaults",ttshown)
    end if

    ! the table of gradient paths: the two bond paths of each
    ! symmetry-unique BCP (or of each cell BCP, chosen with a combo when
    ! there are more), followed by the groups of traced paths
    nuniq = 0
    ncell = 0
    if (pathsok) then
       associate(c => sys(isys)%c, f => sys(isys)%f(w%rep%gpaths%fref%id))
         ! the rows
         allocate(iuniq(2,2*f%ncp),icell(2,2*f%ncpcel))
         do i = c%nneq+1, f%ncp
            do j = 1, 2
               if (f%cpgp(j,i)%n < 2) cycle
               nuniq = nuniq + 1
               iuniq(:,nuniq) = (/j,i/)
            end do
         end do
         do k = c%ncel+1, f%ncpcel
            do j = 1, 2
               if (f%cpgp(j,f%cpcel(k)%idx)%n < 2) cycle
               ncell = ncell + 1
               icell(:,ncell) = (/j,k/)
            end do
         end do
       end associate
    end if
    ! the rows of the traced groups: one per group, or one per copy of
    ! each traced group (Cell list)
    ntc = 0
    do i = 1, w%rep%gpaths%ntrace
       ntc = ntc + max(trace_ncopy(i),1)
    end do

    irem = 0
    ithov = 0
    if (nuniq > 0 .or. w%rep%gpaths%ntrace > 0) then
       call iw_separatortext("Gradient paths",w%editrep_sec(2))
       if (w%editrep_sec(2)%open) then
          if (ncell > nuniq .or. ntc > w%rep%gpaths%ntrace) then
             ! which bond paths: symmetry-unique or cell (the combo items
             ! are in the order of the tablecell values)
             itable = int(w%rep%gpaths%tablecell,c_int)
             call iw_text("Path list",alignframe=.true.)
             call iw_combo_simple("##gpathstablecombo","Symmetry-unique" // c_null_char //&
                "Cell" // c_null_char,itable,changed=ch,sameline=.true.,tooltips=&
                "The paths of the symmetry-unique critical points (an edit applies to all their&
                & copies in the cell)" // c_null_char //&
                "The paths of every critical point in the cell" // c_null_char,ttshown=ttshown)
             if (ch) w%rep%gpaths%tablecell = int(itable)
             call draw_path_table(w%rep%gpaths%tablecell == 1,merge(ncell,nuniq,w%rep%gpaths%tablecell == 1))
          else
             call draw_path_table(.false.,nuniq)
          end if

          ! remove a group of traced paths (after the table; the groups
          ! are renumbered, so nothing stays highlighted)
          if (irem > 0) then
             call w%rep%gpaths%remove_trace(irem)
             ithov = 0
             changed = .true.
          end if

          ! show/hide all paths, and remove the traced ones
          if (iw_button("Show All##gpathsshowall")) call show_all(1)
          call iw_tooltip("Show all the gradient paths",ttshown)
          if (iw_button("Hide All##gpathshideall",sameline=.true.)) call show_all(2)
          call iw_tooltip("Hide all the gradient paths",ttshown)
          if (iw_button("Toggle Show/Hide##gpathstoggleall",sameline=.true.)) call show_all(3)
          call iw_tooltip("Toggle the show/hide status of all the gradient paths",ttshown)
          if (w%rep%gpaths%ntrace > 0) then
             if (iw_button("Remove All##gpathsremall",sameline=.true.,danger=.true.)) then
                call w%rep%gpaths%drop_traces()
                changed = .true.
             end if
             call iw_tooltip("Remove all the traced gradient paths",ttshown)
          end if
       end if
    end if

    ! the bond paths: which are shown, and the atoms at their ends
    call iw_separatortext("Bond paths",w%editrep_sec(3))
    if (w%editrep_sec(3)%open) then
       if (nuniq > 0) then
          ! show only the bond paths within or between molecules
          call iw_text("Show only",alignframe=.true.)
          if (iw_button("Intramolecular##gpathsintramol",sameline=.true.)) call select_paths(1)
          call iw_tooltip("Show the bond paths between atoms of the same molecule and hide all others",ttshown)
          if (iw_button("Intermolecular##gpathsintermol",sameline=.true.)) call select_paths(2)
          call iw_tooltip("Show the bond paths between atoms of different molecules and hide all others",ttshown)

          ! show only the bond paths with a field value at the BCP above
          ! or below a threshold
          call iw_text("Field value at the BCP",alignframe=.true.)
          ldum = iw_inputfloat("##gpathsfthr",w%rep%gpaths%fthr,decimal=6,width=12,sameline=.true.)
          call iw_tooltip("Threshold for the Above and Below buttons (field value at the bond critical point, "//&
             "atomic units)",ttshown)
          if (iw_button("Above##gpathsabove",sameline=.true.)) call select_paths(3)
          call iw_tooltip("Show the bond paths whose BCP has a field value above the threshold "//&
             "and hide all others",ttshown)
          if (iw_button("Below##gpathsbelow",sameline=.true.)) call select_paths(4)
          call iw_tooltip("Show the bond paths whose BCP has a field value below the threshold "//&
             "and hide all others",ttshown)
       end if

       ! the atoms at the ends of the bond paths (and of the traced paths),
       ! with their own colors and radii (the table, shown only when they
       ! are drawn)
       ch = iw_checkbox("Show atoms at bond path ends##gpathsshowends",w%rep%gpaths%showends,labelleft=.true.)
       changed = changed .or. ch
       call iw_tooltip("Draw the atoms at the ends of the paths, with the colors and radii in the&
          & table below",ttshown)
    end if
    if (w%rep%gpaths%showends) then
       ch = atom_table_widget(isys,w%rep%atoms%style%type,typechanged,ihighlight,highlight_type,&
          rgb=w%rep%atoms%style%rgb,rad=w%rep%atoms%style%rad)
       if (typechanged) call w%rep%atoms%style%reset(w%rep)
       changed = changed .or. ch .or. typechanged
    end if

    ! the file chosen with Export to Text File: write the paths
    if (w%oktext_set) then
       w%oktext_set = .false.
       call write_paths(isys,w%rep,trim(w%oktext),w%errmsg)
       if (len(w%errmsg) == 0) call okfile_save_dir(w%oktext)
    end if
    if (len_trim(w%errmsg) > 0) call iw_text(w%errmsg,danger=.true.,wrap=.true.)

    ! the path or group under the mouse in the table is highlighted in
    ! the view (a rebuild, not an edit of the object)
    if (any(ihover /= w%rep%gpaths%ihover) .or. any(ithov /= w%rep%gpaths%thover)) then
       w%rep%gpaths%ihover = ihover
       w%rep%gpaths%thover = ithov
       if (iview > 0) win(iview)%sc%forcebuildlists = .true.
    end if

    ! process transient highlights
    if (ihighlight > 0) then
       call sysc(isys)%highlight_atoms(.true.,(/ihighlight/),highlight_type,&
          reshape(ColorHighlightScene,(/4,1/)))
    end if

  contains
    !> The table of the gradient paths: the bond paths of the
    !> symmetry-unique CPs (cell = .false.) or of the cell CPs (cell =
    !> .true.), nb rows, followed by the groups of traced paths (or
    !> their copies, if cell).
    subroutine draw_path_table(cell,nb)
      logical, intent(in) :: cell
      integer, intent(in) :: nb

      integer :: k, kk, n, it, kc, ntr, is, ic
      integer, allocatable :: itrow(:,:), key(:), iperm(:), firstcel(:)
      integer(c_int) :: flags

      ! the rows of the traced groups: (group, 0) or (group, copy)
      ntr = merge(ntc,w%rep%gpaths%ntrace,cell)
      allocate(itrow(2,ntr))
      ntr = 0
      do it = 1, w%rep%gpaths%ntrace
         if (cell .and. trace_ncopy(it) > 0) then
            do kc = 1, trace_ncopy(it)
               ntr = ntr + 1
               itrow(:,ntr) = (/it,kc/)
            end do
         else
            ntr = ntr + 1
            itrow(:,ntr) = (/it,0/)
         end if
      end do
      n = nb + ntr

      ! sort the rows by the CP they start from, in the order of the
      ! critical point list of the Trace Gradient Paths window (a
      ! symmetry-unique CP goes where its first cell copy is); stable,
      ! so the bond paths go first and the groups in their order; the
      ! groups with no CP seed, or not traced yet, go last (a stale
      ! seed CP only misplaces its row: it is checked where it indexes)
      allocate(key(n),iperm(n))
      associate(f => sys(isys)%f(w%rep%gpaths%fref%id))
        allocate(firstcel(f%ncp))
        firstcel = huge(1)
        do k = f%ncpcel, 1, -1
           firstcel(f%cpcel(k)%idx) = k
        end do
        do k = 1, n
           iperm(k) = k
           key(k) = huge(1)
           if (k <= nb) then
              if (cell) then
                 key(k) = icell(2,k)
              else
                 key(k) = firstcel(iuniq(2,k))
              end if
           else
              it = itrow(1,k-nb)
              kc = itrow(2,k-nb)
              associate(t => w%rep%gpaths%trace(it))
                if (trace_ncopy(it) == 0 .or. t%nsite == 0) cycle
                if (kc > 0) then
                   call copy_site(it,kc,is,ic)
                   if (t%site(is)%icel(ic) > 0) key(k) = t%site(is)%icel(ic)
                elseif (t%site(1)%icp > 0 .and. t%site(1)%icp <= f%ncp) then
                   key(k) = firstcel(t%site(1)%icp)
                end if
              end associate
           end if
        end do
      end associate
      if (n > 1) call mergesort(key,iperm,1,n)

      flags = ImGuiTableFlags_None
      flags = ior(flags,ImGuiTableFlags_NoSavedSettings)
      flags = ior(flags,ImGuiTableFlags_RowBg)
      flags = ior(flags,ImGuiTableFlags_Borders)
      flags = ior(flags,ImGuiTableFlags_SizingFixedFit)
      flags = ior(flags,ImGuiTableFlags_ScrollY)
      if (cell) then
         str1 = "##tablegpathscell" // c_null_char
      else
         str1 = "##tablegpathsuniq" // c_null_char
      end if
      sz%x = 0._c_float
      sz%y = iw_calcheight(min(10,n+1),0,.false.)
      if (igBeginTable(c_loc(str1),6,flags,sz,0._c_float)) then
         ncol = -1
         call iw_table_column("",icol=ncol,flags=ImGuiTableColumnFlags_WidthFixed)
         call iw_table_column("Show",icol=ncol,flags=ImGuiTableColumnFlags_WidthFixed)
         call iw_table_column("Color",icol=ncol,flags=ImGuiTableColumnFlags_WidthFixed)
         call iw_table_column("Radius (Å)",icol=ncol,flags=ImGuiTableColumnFlags_WidthFixed)
         call iw_table_column("Paths",icol=ncol,flags=ImGuiTableColumnFlags_WidthFixed)
         call iw_table_column("Endpoints/Description",icol=ncol,flags=ImGuiTableColumnFlags_WidthStretch)
         call iw_table_headers_row(freezetop=.true.,autofit=.true.)

         clipper = ImGuiListClipper_ImGuiListClipper()
         call ImGuiListClipper_Begin(clipper,n,-1._c_float)
         do while(ImGuiListClipper_Step(clipper))
            call c_f_pointer(clipper,clipper_f)
            do k = clipper_f%DisplayStart+1, clipper_f%DisplayEnd
               call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
               kk = iperm(k)
               if (kk > nb) then
                  call draw_trace_row(itrow(1,kk-nb),itrow(2,kk-nb))
               elseif (cell) then
                  call draw_path_row(kk,icell(1,kk),0,icell(2,kk))
               else
                  call draw_path_row(kk,iuniq(1,kk),iuniq(2,kk),0)
               end if
            end do
         end do
         call ImGuiListClipper_End(clipper)
         call ImGuiListClipper_destroy(clipper)
         call igEndTable()
      end if

    end subroutine draw_path_table

    !> Row k of a table: path j of the symmetry-unique CP i (icp = 0;
    !> the values of its first cell copy, and an edit sets all copies),
    !> or of the cell CP icp (i = 0).
    subroutine draw_path_row(k,j,i,icp)
      integer, intent(in) :: k, j, i, icp

      integer :: iend, iu
      integer, allocatable :: kc(:)
      real(c_float) :: rgb(3), rad
      logical :: lsh

      associate(f => sys(isys)%f(w%rep%gpaths%fref%id), g => w%rep%gpaths)
        ! the cell paths of the row (the first one gives the values
        ! shown), and its unique CP
        if (icp > 0) then
           kc = (/icp/)
           iu = f%cpcel(icp)%idx
           suffix = "_c" // string(k)
        else
           kc = g%pcopy(g%pfirst(i):g%pfirst(i+1)-1)
           iu = i
           suffix = "_u" // string(k)
        end if
        lsh = g%pshown(j,kc(1))
        rgb = g%prgb(:,j,kc(1))
        rad = g%prad(j,kc(1))

        ! the row selectable that highlights the path in the view:
        ! first in the row, so the highlight holds while the mouse is
        ! on the widgets too (a bond path cannot be removed)
        if (igTableSetColumnIndex(0_c_int)) then
           call iw_text("",alignframe=.true.)
           if (iw_highlight_selectable("##gpathsrowsel" // suffix)) ihover = (/j,i,icp/)
        end if

        ! show
        if (igTableSetColumnIndex(1_c_int)) then
           if (iw_checkbox("##gpathsrowshown" // suffix,lsh)) then
              g%pshown(j,kc) = lsh
              changed = .true.
           end if
           call iw_tooltip("Show this gradient path",ttshown)
           call mixed_note(any(g%pshown(j,kc) .neqv. g%pshown(j,kc(1))))
        end if

        ! color and radius of this path
        if (igTableSetColumnIndex(2_c_int)) then
           if (iw_coloredit("##gpathsrowcolor" // suffix,rgb=rgb)) then
              g%prgb(1,j,kc) = rgb(1)
              g%prgb(2,j,kc) = rgb(2)
              g%prgb(3,j,kc) = rgb(3)
              changed = .true.
           end if
           call iw_tooltip("Color of this gradient path",ttshown)
           call mixed_note(any(g%prgb(:,j,kc) /= spread(g%prgb(:,j,kc(1)),2,size(kc))))
        end if
        if (igTableSetColumnIndex(3_c_int)) then
           if (iw_dragfloat_realc("##gpathsrowrad" // suffix,x1=rad,speed=0.002_c_float,&
              min=0.005_c_float,max=1._c_float,scale=real(bohrtoa,c_float),decimal=3,&
              flags=ImGuiSliderFlags_AlwaysClamp)) then
              g%prad(j,kc) = rad
              changed = .true.
           end if
           call iw_tooltip("Radius of this gradient path in Å",ttshown)
           call mixed_note(any(g%prad(j,kc) /= g%prad(j,kc(1))))
        end if

        ! number of paths: one per cell CP of the row
        if (igTableSetColumnIndex(4_c_int)) call iw_text(string(size(kc)),alignframe=.true.)

        ! the ends: the CP the path starts from (a BCP), and the one it
        ! ends at (a nucleus or a non-nuclear attractor; none if it
        ! leaves the molecule)
        if (igTableSetColumnIndex(5_c_int)) then
           call cp_atom_badge(iview,isys,g%fref%id,merge(icp,iu,icp > 0),icp > 0,"gpathsend1" // suffix)
           call igSameLine(0._c_float,-1._c_float)
           if (icp > 0) then
              ! cell path: the cell CP at the end, and its lattice vector
              iend = f%cpcel(icp)%ipath(j)
              if (iend >= 1 .and. iend <= f%ncpcel) then
                 call cp_atom_badge(iview,isys,g%fref%id,iend,.true.,"gpathsend2" // suffix,&
                    f%cpcel(icp)%ilvec(:,j))
              else
                 ! the cell list marks no end; the unique list tells
                 ! whether the path leaves the molecule
                 call no_end(f%cp(iu)%ipath(j))
              end if
           else
              ! symmetry-unique path: the symmetry-unique CP at the end
              iend = f%cp(i)%ipath(j)
              if (iend >= 1 .and. iend <= f%ncp) then
                 call cp_atom_badge(iview,isys,g%fref%id,iend,.false.,"gpathsend2" // suffix)
              else
                 call no_end(iend)
              end if
           end if
        end if
      end associate

    end subroutine draw_path_row

    !> Row of the group it of traced paths (kc = 0; an edit sets all
    !> its copies), or of its copy kc (Cell list): remove (groups
    !> only), show, color, radius, number of paths, and description
    !> (the badges of the seed CP and, for a single path, of the CP at
    !> its end; else the label). The row under the mouse goes to ithov,
    !> and a click on remove to irem.
    subroutine draw_trace_row(it,kc)
      integer, intent(in) :: it, kc

      integer :: is, ic, k, ncp
      integer, allocatable :: kk(:)
      real(c_float) :: pos0(2), rgb(3), rad
      logical :: lsh

      associate(t => w%rep%gpaths%trace(it))
        suffix = "_t" // string(it) // "_" // string(kc)

        ! the copies of the row (the first one gives the values shown):
        ! all for a group, also if it is not traced yet (they hold the
        ! style it takes when it is again, e.g. after an undo); and its
        ! site
        ncp = trace_ncopy(it)
        if (kc > 0) then
           kk = (/kc/)
        elseif (allocated(t%cshown)) then
           kk = (/(k, k=1,size(t%cshown,1))/)
        else
           allocate(kk(0))
        end if
        is = 1
        ic = 1
        if (kc > 0) call copy_site(it,kc,is,ic)
        if (size(kk) > 0) then
           lsh = t%cshown(kk(1))
           rgb = t%crgb(:,kk(1))
           rad = t%crad(kk(1))
        else
           lsh = t%shown
           rgb = t%rgb
           rad = t%rad
        end if

        ! the row selectable that highlights the group or copy, and
        ! remove (groups only)
        if (igTableSetColumnIndex(0_c_int)) then
           pos0 = (/igGetCursorPosX(),igGetCursorPosY()/)
           call iw_text("",alignframe=.true.)
           if (iw_highlight_selectable("##gptrrowsel" // suffix)) ithov = (/it,kc/)
           if (kc == 0) then
              ! the icon is a text line high, centered in the frame-high row
              call igSameLine(0._c_float,0._c_float)
              call igSetCursorPosX(pos0(1))
              call igSetCursorPosY(pos0(2) + 0.5_c_float * (igGetFrameHeight() - igGetTextLineHeight()))
              if (iw_close_button("##gptrrem" // suffix)) irem = it
              call iw_tooltip("Remove these gradient paths",ttshown)
           end if
        end if

        ! show, color and radius
        if (igTableSetColumnIndex(1_c_int)) then
           if (iw_checkbox("##gptrshown" // suffix,lsh)) then
              if (kc == 0) t%shown = lsh
              if (allocated(t%cshown)) t%cshown(kk) = lsh
              changed = .true.
           end if
           call iw_tooltip("Show these gradient paths",ttshown)
           if (size(kk) > 1) call mixed_note(any(t%cshown(kk) .neqv. t%cshown(kk(1))))
        end if
        if (igTableSetColumnIndex(2_c_int)) then
           if (iw_coloredit("##gptrcolor" // suffix,rgb=rgb)) then
              if (kc == 0) t%rgb = rgb
              if (allocated(t%crgb)) t%crgb(:,kk) = spread(rgb,2,size(kk))
              changed = .true.
           end if
           call iw_tooltip("Color of these gradient paths",ttshown)
           if (size(kk) > 1) call mixed_note(any(t%crgb(:,kk) /= spread(t%crgb(:,kk(1)),2,size(kk))))
        end if
        if (igTableSetColumnIndex(3_c_int)) then
           if (iw_dragfloat_realc("##gptrrad" // suffix,x1=rad,speed=0.002_c_float,&
              min=0.005_c_float,max=1._c_float,scale=real(bohrtoa,c_float),decimal=3,&
              flags=ImGuiSliderFlags_AlwaysClamp)) then
              if (kc == 0) t%rad = rad
              if (allocated(t%crad)) t%crad(kk) = rad
              changed = .true.
           end if
           call iw_tooltip("Radius of these gradient paths in Å",ttshown)
           if (size(kk) > 1) call mixed_note(any(t%crad(kk) /= t%crad(kk(1))))
        end if

        ! number of paths, and description
        if (ncp == 0) then
           if (igTableSetColumnIndex(5_c_int)) call iw_text("(not traced yet)",disabled=.true.,alignframe=.true.)
        else
           if (igTableSetColumnIndex(4_c_int)) then
              if (kc > 0) then
                 call iw_text(string(t%site(is)%npath),alignframe=.true.)
              else
                 call iw_text(string(t%npath),alignframe=.true.)
              end if
           end if
           if (igTableSetColumnIndex(5_c_int)) then
              associate(s => t%site(is))
                ! the seed CP (for a group, if it has only one site)
                if (s%icp > 0 .and. (kc > 0 .or. t%nsite == 1)) then
                   call cp_atom_badge(iview,isys,w%rep%gpaths%fref%id,merge(s%icel(ic),s%icp,kc > 0),kc > 0,&
                      "gptrseed" // suffix)
                   call igSameLine(0._c_float,-1._c_float)
                end if

                ! a single axial path: the CP at its end, else the label
                if (t%kind == gtrace_axis .and. s%npath == 1 .and. (kc > 0 .or. t%nsite == 1)) then
                   if (kc > 0) then
                      call end_badge(s%path(1)%cend(ic),s%path(1)%clend(:,ic))
                   else
                      call end_badge(s%path(1)%icpend)
                   end if
                elseif (t%kind == gtrace_rings .and. kc > 0) then
                   call iw_text("ring paths",alignframe=.true.)
                else
                   call iw_text(t%label,alignframe=.true.)
                end if
              end associate
           end if
        end if
      end associate

    end subroutine draw_trace_row

    !> Badge of the CP at the end of a single traced path, on the
    !> current line: the symmetry-unique CP icp (no lvec), or the cell
    !> CP icp displaced by lattice vector lvec; infinity in a molecule
    !> if none (icp = 0).
    subroutine end_badge(icp,lvec)
      integer, intent(in) :: icp
      integer, intent(in), optional :: lvec(3)

      real(c_float) :: rgb(3)

      associate(f => sys(isys)%f(w%rep%gpaths%fref%id))
        if (present(lvec) .and. icp >= 1 .and. icp <= f%ncpcel) then
           call cp_atom_badge(iview,isys,w%rep%gpaths%fref%id,icp,.true.,"gptrend" // suffix,lvec)
        elseif (.not.present(lvec) .and. icp >= 1 .and. icp <= f%ncp) then
           call cp_atom_badge(iview,isys,w%rep%gpaths%fref%id,icp,.false.,"gptrend" // suffix)
        elseif (sys(isys)%c%ismolecule) then
           rgb = 0._c_float
           ldum = iw_atom_button("∞##gptrend" // suffix,rgb,havergb=.false.,inert=.true.)
        else
           call iw_text("?",disabled=.true.,alignframe=.true.)
        end if
      end associate

    end subroutine end_badge

    !> Number of copies of the traced group it with a style (0 if it
    !> is not traced yet).
    function trace_ncopy(it) result(n)
      integer, intent(in) :: it
      integer :: n

      n = merge(w%rep%gpaths%trace(it)%ncopy,0,w%rep%gpaths%trace(it)%traced)

    end function trace_ncopy

    !> The site is and the copy ic in it of copy kc of the traced group
    !> it (the copies are numbered through the sites).
    subroutine copy_site(it,kc,is,ic)
      integer, intent(in) :: it, kc
      integer, intent(out) :: is, ic

      ic = kc
      associate(t => w%rep%gpaths%trace(it))
        do is = 1, t%nsite
           if (ic <= t%site(is)%ncopy) return
           ic = ic - t%site(is)%ncopy
        end do
      end associate

    end subroutine copy_site

    !> Show (mode 1), hide (2), or toggle (3) all the bond paths and
    !> groups of traced paths.
    subroutine show_all(mode)
      integer, intent(in) :: mode

      integer :: it

      associate(g => w%rep%gpaths)
        ! the bond paths (only if the field has them)
        if (allocated(g%pshown)) g%pshown = (mode == 1 .or. (mode == 3 .and. .not.g%pshown))
        do it = 1, g%ntrace
           associate(t => g%trace(it))
             t%shown = (mode == 1 .or. (mode == 3 .and. .not.t%shown))
             if (allocated(t%cshown)) t%cshown = (mode == 1 .or. (mode == 3 .and. .not.t%cshown))
           end associate
        end do
      end associate
      changed = .true.

    end subroutine show_all

    !> Show only the bond paths of the BCPs that are intramolecular
    !> (mode 1: both ends are atoms of the same molecule),
    !> intermolecular (2: atoms of different molecules), or whose
    !> field value is above (3) or below (4) the threshold; hide all
    !> other paths.
    subroutine select_paths(mode)
      integer, intent(in) :: mode

      integer :: kk, a1, a2, l1(3), l2(3)
      logical :: ok

      associate(c => sys(isys)%c, f => sys(isys)%f(w%rep%gpaths%fref%id), g => w%rep%gpaths)
        ! the molecules need the molecular data of the crystal
        if (mode <= 2 .and. .not.allocated(c%idatcelmol)) return
        g%pshown = .false.
        do kk = c%ncel+1, f%ncpcel
           if (mode <= 2) then
              ! both ends must be nuclei (atoms)
              call g%path_end(isys,kk,1,a1,l1)
              call g%path_end(isys,kk,2,a2,l2)
              if (a1 == 0 .or. a2 == 0) cycle
              ok = c%in_same_molecule(a1,l1,a2,l2)
              if (mode == 2) ok = .not.ok
           elseif (mode == 3) then
              ok = (f%cp(f%cpcel(kk)%idx)%s%f > g%fthr)
           else
              ok = (f%cp(f%cpcel(kk)%idx)%s%f < g%fthr)
           end if
           g%pshown(:,kk) = ok
        end do
      end associate
      changed = .true.

    end subroutine select_paths

    !> "mixed" after a widget of a row whose cell copies have
    !> different values for it (ismixed).
    subroutine mixed_note(ismixed)
      logical, intent(in) :: ismixed

      if (.not.ismixed) return
      call iw_text("mixed",disabled=.true.,sameline=.true.)
      call iw_tooltip("The cell copies of this path have different values (Cell tab); "//&
         "an edit here sets all of them",ttshown)

    end subroutine mixed_note

    !> The end cell of a path that does not end at a CP.
    subroutine no_end(iend)
      integer, intent(in) :: iend

      if (iend == -1) then
         call iw_text("(leaves the molecule)",disabled=.true.)
      else
         call iw_text("?",disabled=.true.)
      end if

    end subroutine no_end

  end function draw_editrep_gpaths

  !> Draw the overlay of the blocking job of the edit representation
  !> window: sampling the field of an isosurface (run_editrep).
  module subroutine block_editrep(w)
    use representations, only: quant_label
    use systems, only: sys, sysc, sys_init, ok_system
    use utils, only: iw_wait_overlay
    use tools_io, only: string
    use param, only: newline
    class(window), intent(inout), target :: w

    character(len=:), allocatable :: info
    integer :: isys

    info = ""
    isys = w%isys
    if (ok_system(isys,sys_init)) then
       info = "System: " // string(isys) // ": " // trim(sysc(isys)%seed%name)
       if (editrep_resolve(w) > 0) then
          info = info // newline // "Quantity: " // quant_label(w%rep%iso%isexpr,w%rep%iso%expr,&
             w%rep%iso%fref%id,w%rep%iso%nti)
       end if
    end if
    info = info // newline // "Grid:   " // string(w%editrep_pending_n(1)) // " x " //&
       string(w%editrep_pending_n(2)) // " x " // string(w%editrep_pending_n(3))
    call iw_wait_overlay("Sampling the isosurface...",info,.true.)

  end subroutine block_editrep

  !> Run the blocking job of the edit representation window, called by
  !> the main loop after the frame with the overlay: sample the field of
  !> the isosurface on the staged grid and region, and apply them only
  !> if the sampling completes. A cancel (Esc) leaves the isosurface as
  !> it was.
  module subroutine run_editrep(w)
    use representations, only: reptype_isosurface
    use systems, only: sys, sys_init, ok_system
    use gui_main, only: begin_cancellable, end_cancellable
    class(window), intent(inout), target :: w

    integer :: isys, iview
    logical :: cancelled, outdomain, ok
    real*8, allocatable :: ff(:,:,:)

    ! the representation, its field, and its view must still be there
    isys = w%isys
    iview = editrep_resolve(w)
    if (iview == 0 .or. .not.ok_system(isys,sys_init)) return
    if (.not.win(iview)%isopen) return
    if (win(iview)%isys /= isys) return
    if (w%rep%type /= reptype_isosurface) return
    if (.not.w%rep%iso%fref%ok(sys(isys))) return

    associate(iso => w%rep%iso)
      call begin_cancellable()
      call iso%sample(isys,w%editrep_pending_n,iso%iregion,iso%rgn_x,iso%imosel,iso%imoidx,&
         ff,outdomain,ok)
      cancelled = end_cancellable()
      if (cancelled) then
         w%errmsg = "The sampling was cancelled: the grid is unchanged"
      else
         w%errmsg = ""
         call iso%apply_grid(w%editrep_pending_n,iso%iregion,iso%rgn_x)
         if (ok) call iso%set_samples(isys,ff,outdomain)
         win(iview)%sc%forcebuildlists = .true.
         call win(iview)%sc%undo_note("Calculate grid",.false.)
      end if
    end associate

  end subroutine run_editrep

  !xx! private procedures

  !> The prompt for tool itool (objtool_*, or objtool_kind0 + planarkind_*) of the 2D drawing editor
  !> in the view bar: short enough for it (vmbar_maxlen); the tooltip in
  !> the toolbar (planar_tool_hint) has the rest.
  function planar_tool_prompt(itool) result(str)
    use representations, only: planarkind_ellipse, planarkind_rect, planarkind_arrow,&
       planarkind_freehand, planarkind_curve, planarkind_NUM
    integer, intent(in) :: itool
    character(len=:), allocatable :: str

    integer :: ik

    ik = itool - objtool_kind0
    if (itool == objtool_select) then
       str = "Click a shape to select it; drag to edit it"
    elseif (itool == objtool_remove) then
       str = "Click a shape to remove it"
    elseif (ik == planarkind_ellipse) then
       str = "Drag to draw an ellipse"
    elseif (ik == planarkind_rect) then
       str = "Drag to draw a rectangle"
    elseif (ik == planarkind_arrow) then
       str = "Drag from the tail to the tip of the arrow"
    elseif (ik == planarkind_curve) then
       str = "Drag from the tail to the tip of the curve"
    elseif (ik == planarkind_freehand) then
       str = "Drag to draw a freehand line"
    elseif (ik >= 1 .and. ik <= planarkind_NUM) then
       str = "Click to add points; double-click to finish"
    else
       str = ""
    end if

  end function planar_tool_prompt

  !> The tooltip for tool itool (objtool_*, or objtool_kind0 + planarkind_*) of the 2D drawing
  !> editor in its toolbar. The keys are those bound in the 2D Drawing
  !> mode.
  function planar_tool_hint(itool) result(str)
    use representations, only: planarkind_ellipse, planarkind_rect, planarkind_arrow,&
       planarkind_freehand, planarkind_NUM, planarkind_name, planarkind_curve
    use keybindings, only: BIND_OBJEDIT_DRAW, BIND_OBJEDIT_EXIT, BIND_OBJEDIT_CONSTRAIN,&
       BIND_OBJEDIT_DELETE, BIND_OBJEDIT_FINISH, BIND_OBJEDIT_DELPOINT
    integer, intent(in) :: itool
    character(len=:), allocatable :: str

    integer :: ik

    ik = itool - objtool_kind0
    if (itool == objtool_select) then
       str = "Select: click a shape (" // kn(BIND_OBJEDIT_DRAW) // ") to select it, drag it to move it, " //&
          "and drag its handles to resize, rotate, or move its points (" //&
          kn(BIND_OBJEDIT_CONSTRAIN) // ": constrain). " // kn(BIND_OBJEDIT_DELETE) //&
          " removes the selected shape"
    elseif (itool == objtool_remove) then
       str = "Remove: click a shape (" // kn(BIND_OBJEDIT_DRAW) // ") to remove it"
    elseif (ik == planarkind_ellipse) then
       str = "Ellipse: drag to draw (" // kn(BIND_OBJEDIT_CONSTRAIN) // ": a circle)"
    elseif (ik == planarkind_rect) then
       str = "Rectangle: drag to draw (" // kn(BIND_OBJEDIT_CONSTRAIN) // ": a square)"
    elseif (ik == planarkind_arrow) then
       str = "Arrow or line: drag from the tail to the tip (" // kn(BIND_OBJEDIT_CONSTRAIN) //&
          ": snap to 45°)"
    elseif (ik == planarkind_curve) then
       str = "Curved arrow or line: drag from the tail to the tip (" // kn(BIND_OBJEDIT_CONSTRAIN) //&
          ": snap to 45°); with Select, drag the middle handle to bend it"
    elseif (ik == planarkind_freehand) then
       str = "Freehand: drag to draw"
    elseif (ik >= 1 .and. ik <= planarkind_NUM) then
       str = trim(planarkind_name(ik)) // ": click (" // kn(BIND_OBJEDIT_DRAW) // ") to add points; " //&
          "double-click, " // kn(BIND_OBJEDIT_FINISH) // ", or " // kn(BIND_OBJEDIT_EXIT) //&
          " to finish (" // kn(BIND_OBJEDIT_DELPOINT) // ": remove the last point)"
    else
       str = ""
    end if
    if (len(str) > 0) str = str // ". " // exit_hint()

  end function planar_tool_hint

  !> The prompt for tool itool (objtool_*, or objtool_kind0 + shapekind_*)
  !> of the 3D shapes editor in the view bar: short enough for it
  !> (vmbar_maxlen); the tooltip in the toolbar (shapes_tool_hint) has the
  !> rest.
  function shapes_tool_prompt(itool) result(str)
    use representations, only: shapekind_sphere, shapekind_box, shapekind_arrow,&
       shapekind_cone, shapekind_cylinder
    integer, intent(in) :: itool
    character(len=:), allocatable :: str

    integer :: ik

    ik = itool - objtool_kind0
    if (itool == objtool_select) then
       str = "Click a shape to select it; drag to edit it"
    elseif (itool == objtool_remove) then
       str = "Click a shape to remove it"
    elseif (ik == shapekind_sphere) then
       str = "Drag from the center out to the radius"
    elseif (ik == shapekind_box) then
       str = "Drag between two opposite corners"
    elseif (ik == shapekind_arrow) then
       str = "Drag from the tail to the tip of the arrow"
    elseif (ik == shapekind_cone) then
       str = "Drag from the base to the apex of the cone"
    elseif (ik == shapekind_cylinder) then
       str = "Drag from one end to the other"
    else
       str = ""
    end if

  end function shapes_tool_prompt

  !> The tooltip for tool itool (objtool_*, or objtool_kind0 + shapekind_*)
  !> of the 3D shapes editor in its toolbar. The keys are those bound in
  !> the object editing mode.
  function shapes_tool_hint(itool) result(str)
    use representations, only: shapekind_sphere, shapekind_box, shapekind_arrow,&
       shapekind_cone, shapekind_cylinder
    use keybindings, only: BIND_OBJEDIT_DRAW, BIND_OBJEDIT_CONSTRAIN, BIND_OBJEDIT_DELETE,&
       BIND_OBJEDIT_NOSNAP
    integer, intent(in) :: itool
    character(len=:), allocatable :: str

    integer :: ik
    character(len=:), allocatable :: snap

    ik = itool - objtool_kind0
    snap = ". The points snap to the atom under the mouse (" // kn(BIND_OBJEDIT_NOSNAP) //&
       ": do not snap)"
    if (itool == objtool_select) then
       str = "Select: click a shape (" // kn(BIND_OBJEDIT_DRAW) // ") to select it, drag it to " //&
          "move it, and drag its handles to resize it or move its ends (" //&
          kn(BIND_OBJEDIT_CONSTRAIN) // ": along an axis). " // kn(BIND_OBJEDIT_DELETE) //&
          " removes the selected shape" // snap
    elseif (itool == objtool_remove) then
       str = "Remove: click a shape (" // kn(BIND_OBJEDIT_DRAW) // ") to remove it"
    elseif (ik == shapekind_sphere) then
       str = "Sphere: drag from the center out to the radius" // snap
    elseif (ik == shapekind_box) then
       str = "Box: drag between two opposite corners, with edges along the cell (crystal) " //&
          "or cartesian (molecule) axes; the depth is the shorter edge (" //&
          kn(BIND_OBJEDIT_CONSTRAIN) // ": a cube)" // snap
    elseif (ik == shapekind_arrow) then
       str = "Arrow: drag from the tail to the tip (" // kn(BIND_OBJEDIT_CONSTRAIN) //&
          ": along an axis)" // snap
    elseif (ik == shapekind_cone) then
       str = "Cone: drag from the center of the base to the apex (" //&
          kn(BIND_OBJEDIT_CONSTRAIN) // ": along an axis)" // snap
    elseif (ik == shapekind_cylinder) then
       str = "Cylinder: drag from one end to the other (" // kn(BIND_OBJEDIT_CONSTRAIN) //&
          ": along an axis)" // snap
    else
       str = ""
    end if
    if (len(str) > 0) str = str // ". " // exit_hint()

  end function shapes_tool_hint

  !> The prompt for tool itool (objtool_*, or objtool_kind0 + 1 +
  !> textpos_*) of the text editor in the view bar: short enough for it
  !> (vmbar_maxlen); the tooltip in the toolbar (text_tool_hint) has the
  !> rest.
  function text_tool_prompt(itool) result(str)
    use representations, only: textpos_screen, textpos_point, textpos_atom, textpos_bond
    integer, intent(in) :: itool
    character(len=:), allocatable :: str

    integer :: ipl

    ipl = itool - objtool_kind0 - 1
    if (itool == objtool_select) then
       str = "Click a text to select it; drag to move it"
    elseif (itool == objtool_remove) then
       str = "Click a text to remove it"
    elseif (ipl == textpos_screen) then
       str = "Click to place an on-screen text"
    elseif (ipl == textpos_point) then
       str = "Click to place a text at a 3D point"
    elseif (ipl == textpos_atom) then
       str = "Click an atom to place a text on it"
    elseif (ipl == textpos_bond) then
       str = "Click a bond to place a text on it"
    else
       str = ""
    end if

  end function text_tool_prompt

  !> The tooltip for tool itool (objtool_*, or objtool_kind0 + 1 +
  !> textpos_*) of the text editor in its toolbar. The keys are those
  !> bound in the object editing mode.
  function text_tool_hint(itool) result(str)
    use representations, only: textpos_screen, textpos_point, textpos_atom, textpos_bond
    use keybindings, only: BIND_OBJEDIT_DRAW, BIND_OBJEDIT_CONSTRAIN, BIND_OBJEDIT_DELETE,&
       BIND_OBJEDIT_NOSNAP
    integer, intent(in) :: itool
    character(len=:), allocatable :: str

    integer :: ipl
    character(len=:), allocatable :: typing

    ipl = itool - objtool_kind0 - 1
    typing = ". Type the text right away: the text box of its object editor takes the keyboard"
    if (itool == objtool_select) then
       str = "Select: click a text (" // kn(BIND_OBJEDIT_DRAW) // ") to select it and drag it to " //&
          "move it: an on-screen text in the window, a text at a 3D point in the plane facing " //&
          "the camera (onto the atom under the mouse; " // kn(BIND_OBJEDIT_NOSNAP) // ": do not " //&
          "snap; " // kn(BIND_OBJEDIT_CONSTRAIN) // ": along an axis), and a text on an atom or " //&
          "bond away from it. Double-click a text to edit it. " // kn(BIND_OBJEDIT_DELETE) //&
          " removes the selected text"
    elseif (itool == objtool_remove) then
       str = "Remove: click a text (" // kn(BIND_OBJEDIT_DRAW) // ") to remove it"
    elseif (ipl == textpos_screen) then
       str = "On-screen text: click to place a text that stays at that position of the window" //&
          typing
    elseif (ipl == textpos_point) then
       str = "Text at a 3D point: click an atom to place the text at its position, or empty " //&
          "space for the point on the plane through the scene center (" //&
          kn(BIND_OBJEDIT_NOSNAP) // ": do not snap to atoms)" // typing
    elseif (ipl == textpos_atom) then
       str = "Text on an atom: click an atom to tie a text to it" // typing
    elseif (ipl == textpos_bond) then
       str = "Text on a bond: click a bond to tie a text to its midpoint" // typing
    else
       str = ""
    end if
    if (len(str) > 0) str = str // ". " // exit_hint()

  end function text_tool_hint

  !> The prompt for tool itool (objtool_*, or objtool_kind0 + number of
  !> atoms - 1) of the measurement editor in the view bar: short enough
  !> for it (vmbar_maxlen); the tooltip in the toolbar
  !> (measure_tool_hint) has the rest.
  function measure_tool_prompt(itool) result(str)
    integer, intent(in) :: itool
    character(len=:), allocatable :: str

    integer :: n

    n = itool - objtool_kind0 + 1
    if (itool == objtool_select) then
       str = "Click a measurement to select it; drag to edit it"
    elseif (itool == objtool_remove) then
       str = "Click a measurement to remove it"
    elseif (n == 2) then
       str = "Click two atoms, or a bond"
    elseif (n == 3) then
       str = "Click three atoms; the second is the vertex"
    elseif (n == 4) then
       str = "Click four atoms; the 2nd and 3rd are the axis"
    else
       str = ""
    end if

  end function measure_tool_prompt

  !> The tooltip for tool itool (objtool_*, or objtool_kind0 + number of
  !> atoms - 1) of the measurement editor in its toolbar. The keys are
  !> those bound in the object editing mode.
  function measure_tool_hint(itool) result(str)
    use keybindings, only: BIND_OBJEDIT_DRAW, BIND_OBJEDIT_EXIT, BIND_OBJEDIT_DELETE
    integer, intent(in) :: itool
    character(len=:), allocatable :: str

    integer :: n
    character(len=:), allocatable :: picks

    n = itool - objtool_kind0 + 1
    picks = ". The picked atoms are numbered in the view, and the values show at the " //&
       "mouse; click a picked atom again to drop it, " // kn(BIND_OBJEDIT_EXIT) //&
       " drops them all. Critical points can be picked too. Measuring the same atoms " //&
       "again selects the measurement"
    if (itool == objtool_select) then
       str = "Select: click a measurement (" // kn(BIND_OBJEDIT_DRAW) // "), its label or its " //&
          "lines, to select it; drag its label to move it, or one of its atoms onto another " //&
          "atom to measure from there. " // kn(BIND_OBJEDIT_DELETE) // " removes the selected " //&
          "measurement"
    elseif (itool == objtool_remove) then
       str = "Remove: click a measurement (" // kn(BIND_OBJEDIT_DRAW) // ") to remove it"
    elseif (n == 2) then
       str = "Distance: click two atoms (" // kn(BIND_OBJEDIT_DRAW) // "), or one bond" // picks
    elseif (n == 3) then
       str = "Angle: click three atoms (" // kn(BIND_OBJEDIT_DRAW) // "); the second one is " //&
          "the vertex" // picks
    elseif (n == 4) then
       str = "Dihedral: click four atoms (" // kn(BIND_OBJEDIT_DRAW) // "); the second and " //&
          "third ones are the axis" // picks
    else
       str = ""
    end if
    if (len(str) > 0) str = str // ". " // exit_hint()

  end function measure_tool_hint

  !> The prompt for tool itool (objtool_select, or objtool_kind0 + 1 +
  !> axplace_*) of the axes editor in the view bar: short enough for it
  !> (vmbar_maxlen); the tooltip in the toolbar (axes_tool_hint) has the
  !> rest.
  function axes_tool_prompt(itool) result(str)
    use representations, only: axplace_scene, axplace_window
    integer, intent(in) :: itool
    character(len=:), allocatable :: str

    if (itool == objtool_select) then
       str = "Drag the axes, an arrow tip, or a label"
    elseif (itool == objtool_kind0 + 1 + axplace_scene) then
       str = "Click an atom or a point to place the axes"
    elseif (itool == objtool_kind0 + 1 + axplace_window) then
       str = "Click to place the axes in the window"
    else
       str = ""
    end if

  end function axes_tool_prompt

  !> The tooltip for tool itool (objtool_select, or objtool_kind0 + 1 +
  !> axplace_*) of the axes editor in its toolbar. The keys are those
  !> bound in the object editing mode.
  function axes_tool_hint(itool) result(str)
    use representations, only: axplace_scene, axplace_window
    use keybindings, only: BIND_OBJEDIT_DRAW, BIND_OBJEDIT_CONSTRAIN, BIND_OBJEDIT_NOSNAP
    integer, intent(in) :: itool
    character(len=:), allocatable :: str

    if (itool == objtool_select) then
       str = "Select: drag (" // kn(BIND_OBJEDIT_DRAW) // ") the axes by their origin or " //&
          "shafts to move them (in the scene: onto the atom under the mouse; " //&
          kn(BIND_OBJEDIT_NOSNAP) // ": do not snap; " // kn(BIND_OBJEDIT_CONSTRAIN) //&
          ": along an axis), an arrow tip to resize them, or a label to move it"
    elseif (itool == objtool_kind0 + 1 + axplace_scene) then
       str = "Place in the scene: click an atom to put the origin of the axes on it, or empty " //&
          "space for the point on the plane through the scene center (" //&
          kn(BIND_OBJEDIT_NOSNAP) // ": do not snap to atoms)"
    elseif (itool == objtool_kind0 + 1 + axplace_window) then
       str = "Place in the window: click to anchor the axes at that position of the window, " //&
          "where they stay as the view moves"
    else
       str = ""
    end if
    if (len(str) > 0) str = str // ". " // exit_hint()

  end function axes_tool_hint

  !> The prompt for atom tool itool (objtool_kind0 + atomtool_*) in the
  !> view bar: short enough for it (vmbar_maxlen); the tooltip in the
  !> toolbar (atom_tool_hint) has the rest.
  function atom_tool_prompt(itool) result(str)
    integer, intent(in) :: itool
    character(len=:), allocatable :: str

    select case (itool - objtool_kind0)
    case (atomtool_paint)
       str = "Click or drag over atoms to paint them"
    case (atomtool_enlarge)
       str = "Click an atom to make it larger"
    case (atomtool_shrink)
       str = "Click an atom to make it smaller"
    case (atomtool_hide)
       str = "Click an atom to hide it"
    case (atomtool_poly)
       str = "Click an atom to toggle its polyhedron"
    case (atomtool_label)
       str = "Click an atom to show or hide its label"
    case (atomtool_shift)
       str = "Click an atom to shift it one cell"
    case default
       str = ""
    end select

  end function atom_tool_prompt

  !> The tooltip for atom tool itool (objtool_kind0 + atomtool_*) in the
  !> toolbar. The keys are those bound in the object editing mode.
  function atom_tool_hint(itool) result(str)
    use keybindings, only: BIND_OBJEDIT_DRAW
    integer, intent(in) :: itool
    character(len=:), allocatable :: str

    character(len=:), allocatable :: sel

    sel = ". Clicking a selected atom acts on the whole selection; if the atoms are not all of a " //&
       "kind, the object switches to one row per atom in its editor"
    select case (itool - objtool_kind0)
    case (atomtool_paint)
       str = "Paint: click (" // kn(BIND_OBJEDIT_DRAW) // ") atoms, or drag over them, to give " //&
          "them the paint color (chosen in the arrow menu of this button)" // sel
    case (atomtool_enlarge)
       str = "Enlarge: click (" // kn(BIND_OBJEDIT_DRAW) // ") an atom to make it 25% larger" // sel
    case (atomtool_shrink)
       str = "Shrink: click (" // kn(BIND_OBJEDIT_DRAW) // ") an atom to make it 25% smaller" // sel
    case (atomtool_hide)
       str = "Hide: click (" // kn(BIND_OBJEDIT_DRAW) // ") an atom to hide it in the view " //&
          "(Display Settings, or Reset in the arrow menu of this button, show it again)" // sel
    case (atomtool_poly)
       str = "Polyhedron: click (" // kn(BIND_OBJEDIT_DRAW) // ") an atom to show or hide the " //&
          "coordination polyhedron centered on it" // sel
    case (atomtool_label)
       str = "Label: click (" // kn(BIND_OBJEDIT_DRAW) // ") an atom to show or hide its label. " //&
          "The labels go by the label type of the labels object (atom names if it is made " //&
          "here): with atom names, all the symmetry-equivalent atoms of a crystal change " //&
          "together. Clicking a selected atom acts on the whole selection"
    case (atomtool_shift)
       str = "Lattice shift: click (" // kn(BIND_OBJEDIT_DRAW) // ") atoms to draw them one " //&
          "cell along the last lattice direction armed with the Lattice Shift buttons (+a, " //&
          "-a, +b, -b, +c, -c) in the arrow menu of this button (crystals only); the shifts " //&
          "add up, so the opposite direction undoes one. The Shift column of the Display " //&
          "Settings window shows and edits them" // sel
    case default
       str = ""
    end select
    if (len(str) > 0) str = str // ". " // exit_hint()

  end function atom_tool_hint

  !> The end of the toolbar tooltips of the object editors: the keys
  !> that turn the tool off.
  function exit_hint() result(str)
    use keybindings, only: BIND_OBJEDIT_EXIT, BIND_CANCEL
    character(len=:), allocatable :: str

    str = kn(BIND_OBJEDIT_EXIT) // " or " // kn(BIND_CANCEL) // ": back to navigation"

  end function exit_hint

  !> The name of the key bound to bind, trimmed for use in a message.
  function kn(bind)
    use keybindings, only: get_bind_keyname
    integer, intent(in) :: bind
    character(len=:), allocatable :: kn

    kn = trim(get_bind_keyname(bind))

  end function kn

  !> Write the gradient paths of the gradient paths object r of system
  !> isys to a text file: the bond paths of every cell BCP (AUTO), and
  !> each copy of each site of each group traced with the Trace Gradient
  !> Paths tool, with the Cartesian coordinates (Å; for molecules in the
  !> frame of the input), the fractional coordinates (crystals), and the
  !> field value. The header of each path gives its source, its initial
  !> direction, and whether it goes up or down. On error, errmsg is not
  !> empty.
  subroutine write_paths(isys,r,file,errmsg)
    use systems, only: sys, sysc
    use tools_io, only: fopen_write, fclose, string
    use param, only: bohrtoa
    use representations, only: cps_abbrev, field_has_cps
    integer, intent(in) :: isys
    type(representation), intent(in) :: r
    character(len=*), intent(in) :: file
    character(len=:), allocatable, intent(inout) :: errmsg

    integer :: lu, it, is, ic, i, j, k, n, icp, ifield, iup
    real*8 :: xf(3), xs(3), xt(3), rot(3,3)
    character(len=:), allocatable :: str

    errmsg = ""
    lu = fopen_write(file,errstop=.false.)
    if (lu < 0) then
       errmsg = "Could not open file: " // file
       return
    end if

    ifield = r%gpaths%fref%id
    associate(c => sys(isys)%c, g => r%gpaths)
      write (lu,'("# Gradient paths written by critic2")')
      write (lu,'("# System: ",A)') trim(sysc(isys)%seed%name)
      if (sys(isys)%goodfield(ifield)) &
         write (lu,'("# Field: ",A,": ",A)') string(ifield), trim(sys(isys)%f(ifield)%name)
      if (c%ismolecule) then
         write (lu,'("# Columns: x y z (Cartesian, Å) field")')
      else
         write (lu,'("# Columns: x y z (Cartesian, Å) xf yf zf (fractional) field")')
      end if

      ! the bond paths of each cell BCP: those of its symmetry-unique
      ! BCP, carried by the operation that generates it
      if (field_has_cps(isys,ifield,withpaths=.true.)) then
         associate(f => sys(isys)%f(ifield))
           do icp = c%ncel+1, f%ncpcel
              i = f%cpcel(icp)%idx
              if (all(f%cpgp(:,i)%n < 2)) cycle
              rot = c%rotm(1:3,1:3,f%cpcel(icp)%ir)
              xt = c%rotm(:,4,f%cpcel(icp)%ir) + c%cen(:,f%cpcel(icp)%ic) + f%cpcel(icp)%lvec
              str = cplabel(i,icp)
              xs = matmul(rot,f%cp(i)%x) + xt
              iup = -sign(1,f%typnuc)
              write (lu,'("#")')
              write (lu,'("# Bond paths of ",A)') str
              do j = 1, 2
                 n = f%cpgp(j,i)%n
                 if (n < 2) cycle
                 write (lu,'("# Bond path ",A,": ",A," points")') string(j), string(n)
                 call write_seed(str,xs,rotdir(rot,merge(1d0,-1d0,j == 1) * f%cp(i)%brvec),iup)
                 do k = 1, n
                    xf = matmul(rot,f%cpgp(j,i)%x(:,k)) + xt
                    call write_point(xf,f%grd0(c%x2c(xf)))
                 end do
                 write (lu,*)
              end do
           end do
         end associate
      end if

      ! the traced groups
      do it = 1, g%ntrace
         associate(t => g%trace(it))
           if (.not.t%traced) cycle
           ! the seed CP of a one-site group (as in the editor table), and the label
           str = ""
           if (t%nsite == 1 .and. sys(isys)%goodfield(ifield)) then
              i = t%site(1)%icp
              if (i >= 1 .and. i <= sys(isys)%f(ifield)%ncp) str = cplabel(i,0) // " "
           end if
           if (allocated(t%label)) str = str // t%label
           write (lu,'("#")')
           write (lu,'("# Group ",A,": ",A)') string(it), str
           do is = 1, t%nsite
              associate(s => t%site(is))
                do ic = 1, s%ncopy
                   ! the source of the paths of this copy
                   str = "point"
                   if (s%icel(ic) > 0 .and. sys(isys)%goodfield(ifield)) &
                      str = cplabel(sys(isys)%f(ifield)%cpcel(s%icel(ic))%idx,s%icel(ic))
                   xs = matmul(s%cop(:,1:3,ic),s%x) + s%cop(:,4,ic)
                   do j = 1, s%npath
                      n = s%path(j)%n
                      write (lu,'("# Path ",A," of site ",A,", copy ",A,": ",A," points")') &
                         string(j), string(is), string(ic), string(n)
                      call write_seed(str,xs,rotdir(s%cop(:,1:3,ic),s%path(j)%dir),s%path(j)%iup)
                      do k = 1, n
                         xf = matmul(s%cop(:,1:3,ic),s%path(j)%x(:,k)) + s%cop(:,4,ic)
                         call write_point(xf,s%path(j)%f(k))
                      end do
                      write (lu,*)
                   end do
                end do
              end associate
           end do
         end associate
      end do
    end associate
    call fclose(lu)

  contains
    !> Write the seed of a path: the name of its source, the position
    !> of the source xf (crystallographic), the initial direction dir
    !> (Cartesian unit vector; zero = none, follows the gradient), and whether
    !> it goes up (iup = +1) or down (-1).
    subroutine write_seed(name,xf,dir,iup)
      character(len=*), intent(in) :: name
      real*8, intent(in) :: xf(3), dir(3)
      integer, intent(in) :: iup

      real*8 :: xc(3)

      associate(c => sys(isys)%c)
        xc = c%x2c(xf)
        if (c%ismolecule) then
           xc = (xc + c%molx0) * bohrtoa
           write (lu,'("# Source: ",A," at ",3F14.8," (Å)")') name, xc
        else
           xc = xc * bohrtoa
           write (lu,'("# Source: ",A," at ",3F14.8," (Å), ",3F12.8," (fractional)")') name, xc, xf
        end if
      end associate
      if (norm2(dir) > 0d0) then
         write (lu,'("# Initial direction: ",3F12.8," (Cartesian)")') dir
      else
         write (lu,'("# Initial direction: none (follows the gradient)")')
      end if
      if (iup > 0) then
         write (lu,'("# Goes up (towards increasing field)")')
      else
         write (lu,'("# Goes down (towards decreasing field)")')
      end if

    end subroutine write_seed

    !> The Cartesian vector dir carried by the crystallographic
    !> rotation r.
    function rotdir(r,dir)
      real*8, intent(in) :: r(3,3), dir(3)
      real*8 :: rotdir(3)

      associate(c => sys(isys)%c)
        rotdir = matmul(c%m_x2c,matmul(r,matmul(c%m_c2x,dir)))
      end associate

    end function rotdir

    !> The label of the symmetry-unique CP i of the field: its type
    !> and name, and the cell CP icel if icel > 0.
    function cplabel(i,icel)
      integer, intent(in) :: i, icel
      character(len=:), allocatable :: cplabel

      associate(cp => sys(isys)%f(ifield)%cp(i))
        cplabel = merge("NCP",cps_abbrev(cp%typind),cp%typ == -3) // " " // trim(cp%name)
      end associate
      if (icel > 0) cplabel = cplabel // " (cell CP " // string(icel) // ")"

    end function cplabel

    !> Write the point xf (crystallographic) with field value fval.
    subroutine write_point(xf,fval)
      real*8, intent(in) :: xf(3), fval

      real*8 :: xc(3)

      associate(c => sys(isys)%c)
        xc = c%x2c(xf)
        if (c%ismolecule) then
           xc = (xc + c%molx0) * bohrtoa
           write (lu,'(3F16.8,1X,ES18.10)') xc, fval
        else
           xc = xc * bohrtoa
           write (lu,'(3F16.8,3F14.8,1X,ES18.10)') xc, xf, fval
        end if
      end associate

    end subroutine write_point

  end subroutine write_paths

  !> The reciprocal length (1/Å) drawn in the reciprocal-space scene
  !> of system isys as large as 1 Å is in real space: the scale of the
  !> drag widgets of the reciprocal sizes, stored in bohr^-1.
  function recip_unit(isys) result(u)
    use representations, only: recip_scale
    use systems, only: sys
    use param, only: bohrtoa
    integer, intent(in) :: isys
    real*8 :: u

    u = 1d0 / (recip_scale(sys(isys)%c) * bohrtoa**2)

  end function recip_unit

end submodule editrep
