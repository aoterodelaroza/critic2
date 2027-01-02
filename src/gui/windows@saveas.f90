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

! Routines for the save as... window.
submodule (windows) saveas
  use interfaces_cimgui
  implicit none

  ! settings remembered from the last successful save (this session).
  ! The 50 rklength default is a deliberate GUI choice (the CLI writers
  ! default to 40 when no rklength is given).
  real(c_float) :: lastrk = 50._c_float
  logical :: lastnosym = .false.
  logical :: lastcartesian = .false.
  logical :: lastdocell = .true.

contains

  !> Draw the save as window
  module subroutine draw_saveas(w)
    use param, only: isformat_write_usesym, isformat_write_is3d
    use windows, only: wintype_dialog, wpurp_dialog_savefile
    use systems, only: sys, sysc, sys_init, ok_system
    use crystalmod, only: struct_detect_write_format
    use utils, only: iw_text, iw_button, iw_tooltip, iw_checkbox,&
       iw_combo_simple, iw_dragfloat_realc, iw_close_event, iw_setpos_bottomright,&
       iw_inputtext, file_name_root, file_name_base, iw_separatortext
    use keybindings, only: is_bind_event, BIND_OK_FOCUSED_DIALOG
    use tools_io, only: string, uout
    class(window), intent(inout), target :: w

    logical :: doquit, ok, okvalid, syschanged, changed, ismol, userk, usecell, showopt, okb
    integer :: isys, iview, iaux, ifmt, idetect
    logical(c_bool) :: ldum

    logical, save :: ttshown = .false. ! tooltip flag

    ! build the format combo options on first use
    call build_write_format_combo()

    ! this window writes the system shown by its anchor view
    doquit = .not.w%anchor(iview,isys,syschanged)
    if (.not.doquit) doquit = .not.ok_system(isys,sys_init)

    ! initialize state
    if (w%firstpass) then
       w%saveas_format = 0
       w%saveas_rk = lastrk
       w%saveas_nosym = lastnosym
       w%saveas_cartesian = lastcartesian
       w%saveas_docell = lastdocell
    end if

    ! the file name follows the system: when the view moves to another
    ! system (or the window is raised for one, from the tree), propose
    ! that system's file instead of keeping the previous one's, which
    ! OK would then overwrite. A format chosen by the user stays
    if (w%firstpass .or. syschanged) then
       w%okfile = okfile_default(isys,"structure","in")
       if (w%saveas_format > 0) &
          w%okfile = file_name_root(w%okfile) // "." // trim(fmtext(fmtperm(w%saveas_format)))
       w%errmsg = ""
    end if

    ! the system being written
    if (.not.doquit) then
       call iw_text("System",highlight=.true.)
       call iw_text(string(isys) // ": " // trim(sysc(isys)%seed%name),sameline=.true.)
    end if

    ! file name: editable field plus browse button
    changed = .false.
    call iw_separatortext("File",w%saveas_secfile)
    if (w%saveas_secfile%open) then
       call iw_text("File",alignframe=.true.)
       ldum = iw_inputtext("##saveasfile",bufsize=1023,texta=w%okfile,width=36,sameline=.true.)
       call iw_tooltip("File the structure will be written to (with auto-detect,&
          & the extension selects the format)",ttshown)
       if (iw_button("Browse...",sameline=.true.)) &
          iaux = stack_create_window(wintype_dialog,.true.,wpurp_dialog_savefile,idparent=w%id,orraise=-1)
       call iw_tooltip("Choose the file with a file browser",ttshown)
       call w%okfile_warn_overwrite()

       ! format combo
       call iw_text("Format",alignframe=.true.)
       call iw_combo_simple("##saveasformat",write_format_combostr,w%saveas_format,changed=changed,&
          sameline=.true.)
       call iw_tooltip("File format for the written structure. If auto-detect,&
          & the format is chosen based on the file extension",ttshown)
    end if

    ! if the user set a format, change the file extension to match it
    if (changed .and. w%saveas_format > 0) &
       w%okfile = file_name_root(w%okfile) // "." // trim(fmtext(fmtperm(w%saveas_format)))

    ! the write format resulting from the combo selection; the
    ! auto-detected format is FHIaims input if the extension is unknown
    call struct_detect_write_format(w%okfile,idetect)
    if (w%saveas_format == 0) then
       ifmt = idetect
       if (ifmt == isformat_w_unknown) ifmt = isformat_w_aimsin
       ! show the detected format below the combo
       if (w%saveas_secfile%open) then
          call iw_text("Detected:")
          call iw_text(trim(fmtnames(ifmt)),sameline=.true.)
       end if
    else
       ifmt = fmtperm(w%saveas_format)
       ! warn if the file extension does not match the selected format
       if (idetect /= ifmt .and. w%saveas_secfile%open) &
          call iw_text("Extension does not match the selected format",danger=.true.,wrap=.true.)
    end if

    ! whether the write will produce a molecule or a crystal: some
    ! formats are inherently molecular, some follow the system, the
    ! rest always write a cell
    ismol = .false.
    if (.not.doquit) then
       if (ifmt == isformat_w_xyz .or. ifmt == isformat_w_gjf .or. ifmt == isformat_w_cml .or.&
          ifmt == isformat_w_obj .or. ifmt == isformat_w_ply .or. ifmt == isformat_w_off) then
          ismol = .true.
       elseif (ifmt == isformat_w_aimsin .or. ifmt == isformat_w_pdb .or. ifmt == isformat_w_pyscf .or.&
          ifmt == isformat_w_dftbp_gen .or. ifmt == isformat_w_dftbp_hsd) then
          ismol = sys(isys)%c%ismolecule
       end if
       if (w%saveas_secfile%open) then
          call iw_text("Structure:")
          call iw_text(trim(merge("molecule","crystal ",ismol)),sameline=.true.)
       end if
    end if

    ! the k-point grid (rklength) applies to espresso, CASTEP, and to
    ! FHIaims crystals (for a molecule, FHIaims would write a
    ! meaningless k-point grid to the companion control file)
    userk = (ifmt == isformat_w_qein .or. ifmt == isformat_w_castepcell .or.&
       (ifmt == isformat_w_aimsin .and. .not.ismol))

    ! the unit cell can be shown in 3D model files (crystals only)
    usecell = isformat_write_is3d(ifmt) .and. .not.doquit
    if (usecell) usecell = .not.sys(isys)%c%ismolecule

    ! options, only for the formats that support them
    showopt = userk .or. usecell .or. isformat_write_usesym(ifmt)
    if (showopt) then
       call iw_separatortext("Options",w%saveas_secopt)
       showopt = w%saveas_secopt%open
    end if

    ! k-point grid (rklength)
    if (userk .and. showopt) then
       call iw_text("Rk (bohr)",alignframe=.true.)
       ldum = iw_dragfloat_realc("##saveasrk",x1=w%saveas_rk,speed=1._c_float,&
          min=1._c_float,max=200._c_float,decimal=1,flags=ImGuiSliderFlags_AlwaysClamp,&
          sameline=.true.)
       call iw_tooltip("Length parameter for calculating the k-point grid",ttshown)
       if (ifmt == isformat_w_aimsin) then
          call iw_text("K-point grid written to a companion _control file")
          ! warn if the companion file exists (check cached on okfile change)
          if (.not.allocated(w%saveas_lastcontrol)) w%saveas_lastcontrol = ""
          if (trim(w%okfile) // "_control" /= w%saveas_lastcontrol) then
             w%saveas_lastcontrol = trim(w%okfile) // "_control"
             inquire(file=w%saveas_lastcontrol,exist=w%saveas_control_exists)
          end if
          if (w%saveas_control_exists) &
             call iw_text("The _control file exists and will be overwritten",danger=.true.,wrap=.true.)
       end if
    end if

    ! do not use symmetry
    if (isformat_write_usesym(ifmt) .and. showopt) then
       ldum = iw_checkbox("Do not use symmetry##saveasnosym",w%saveas_nosym,labelleft=.true.)
       call iw_tooltip("Write the structure without using the space group symmetry (P1)",ttshown)
    end if

    ! Cartesian coordinates (crystals only; ismol is .false. when doquit)
    if (ifmt == isformat_w_aimsin .and. .not.ismol .and. .not.doquit .and. showopt) then
       ldum = iw_checkbox("Cartesian coordinates##saveascartesian",w%saveas_cartesian,labelleft=.true.)
       call iw_tooltip("Write Cartesian atomic coordinates (atom) instead of&
          & fractional coordinates (atom_frac)",ttshown)
    end if

    ! show the unit cell in the 3D model
    if (usecell .and. showopt) then
       ldum = iw_checkbox("Show unit cell##saveasdocell",w%saveas_docell,labelleft=.true.)
       call iw_tooltip("Draw the unit cell edges in the written 3D model file",ttshown)
    end if

    ! maybe the error message
    if (len_trim(w%errmsg) > 0) call iw_text(w%errmsg,danger=.true.,wrap=.true.)

    ! right-align and bottom-align for the rest of the contents
    call iw_setpos_bottomright(8,2)

    ! final buttons: OK
    okvalid = (len_trim(w%okfile) > 0) .and. .not.doquit
    ok = (w%focused() .and. is_bind_event(BIND_OK_FOCUSED_DIALOG)) .and. okvalid
    okb = iw_button("OK",disabled=.not.okvalid)
    ok = ok .or. okb
    call iw_tooltip("Write the structure to the file",ttshown,why=why_nofile)
    if (ok) then
       ! write the structure; pass the rklength only if it applies
       if (ifmt == isformat_w_obj .and. index(file_name_base(w%okfile),'.') == 0) then
          w%errmsg = "The file name needs an extension: the materials are written to a file with the&
             & same name and the .mtl extension"
       elseif (userk) then
          call sys(isys)%c%write_any_file(w%okfile,w%errmsg,iwformat=ifmt,&
             rklength=real(w%saveas_rk,8),nosym=w%saveas_nosym,cartesian=w%saveas_cartesian,&
             docell=w%saveas_docell)
       else
          call sys(isys)%c%write_any_file(w%okfile,w%errmsg,iwformat=ifmt,&
             nosym=w%saveas_nosym,cartesian=w%saveas_cartesian,docell=w%saveas_docell)
       end if

       ! on success, remember the settings, report, and quit
       if (len_trim(w%errmsg) == 0) then
          lastrk = w%saveas_rk
          lastnosym = w%saveas_nosym
          lastcartesian = w%saveas_cartesian
          lastdocell = w%saveas_docell
          call okfile_save_dir(w%okfile)
          write (uout,'("Saved structure file: ",A)') trim(w%okfile)
          doquit = .true.
       end if
    end if

    ! final buttons: cancel
    if (iw_button("Cancel",sameline=.true.)) doquit = .true.

    ! exit if focused and received the close keybinding
    if (iw_close_event(w%focused())) doquit = .true.

    ! quit = close the window
    if (doquit) call w%end()

  end subroutine draw_saveas

end submodule saveas
