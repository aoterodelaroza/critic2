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

! The class to handle ImGui windows, general routines.
submodule (windows) proc
  use interfaces_cimgui
  use global, only: new_uid
  implicit none

  ! initial side for the view texture
  integer(c_int), parameter :: initial_texture_side = 1024_c_int

  ! strings and permutations for the open file dialogs
  integer, allocatable :: isperm_openfiles(:), isperm_inv_openfiles(:)
  character(kind=c_char,len=:), allocatable, target :: combostr_openfiles, dialogstr_openfiles
  integer, allocatable :: isperm_openfieldfile(:), isperm_inv_openfieldfile(:)
  character(kind=c_char,len=:), allocatable, target :: combostr_openfieldfile, dialogstr_openfieldfile
  integer, allocatable :: isperm_openvibfile(:), isperm_inv_openvibfile(:)
  character(kind=c_char,len=:), allocatable, target :: combostr_openvibfile, dialogstr_openvibfile

  !xx! private procedures
  ! subroutine dialog_user_callback(vFilter, vUserData, vCantContinue)
  ! subroutine set_window_rref(w,irep)

contains

  !> Return the ID of the view window that the view keybindings act
  !> upon: the focused view, or the parent view of a focused builder or
  !> dynamics window; if no window has the focus, the main view. If some
  !> other window is focused, return the main view, or zero if strict.
  module function view_target_window(strict)
    logical, intent(in), optional :: strict
    integer :: view_target_window

    integer :: i, iv
    logical :: strict_

    strict_ = .false.
    if (present(strict)) strict_ = strict

    view_target_window = iwin_view
    do i = 1, nwin
       if (.not.win(i)%isinit) cycle
       if (.not.win(i)%focused()) cycle
       if (win(i)%type == wintype_view) then
          view_target_window = i
       elseif (win(i)%type == wintype_builder .or. win(i)%type == wintype_dynamics) then
          ! these windows drive the view they were opened from
          iv = win(i)%anchor_view()
          if (iv > 0) view_target_window = iv
       elseif (strict_) then
          view_target_window = 0
       end if
       exit
    end do

  end function view_target_window

  !> Initialize data required in the windows@proc submodule
  module subroutine windows_init()
    use fieldseedmod, only: field_format_string
    use param

    integer :: i, nn
    integer, allocatable :: itmp(:)
    character(len=:), allocatable :: fmtkey, fmtdesc
    logical :: isg

    ! open structure file
    !! for the dialog: list of extensions "seen"
    dialogstr_openfiles = &
       "&
       &All files (*.*){*.*},&
       &ABINIT (DEN...){(DEN|ELF|POT|VHA\VHXC|VXC|GDEN1|GDEN2|GDEN3|LDEN|KDEN|PAWDEN|VCLMB|VPSP)},&
       &ADF (molden){.molden},&
       &cif (cif){.cif},&
       &CASTEP (cell|geom){.cell,.geom},&
       &critic2 scene (scene){.scene},&
       &CRYSTAL (out){.out},&
       &cube (cube|bincube){.cube,.bincube},&
       &DFTB+ (gen){.gen},&
       &DMACRYS (dmain|16|21){.dmain,.16,.21},&
       &elk (OUT){.OUT},&
       &FHIaims (in|in.next_step|out|own|dat){.in,.next_step,.out,.own,.dat},&
       &FPLO (out){.out},&
       &Gaussian (com|gjf|zmat|log|wfn|wfx|fchk|cube){.com,.gjf,.zmat,.log,.wfn,.wfx,.fchk,.cube},&
       &GULP (gin|grs|gout|got){.gin,.grs,.gout,.got},&
       &ORCA (out|molden|molden.input){.out,.molden,.input},&
       &pdb (pdb){.pdb},&
       &postg (pgout){.pgout},&
       &psi4 (molden|dat){.molden,.dat},&
       &Quantum ESPRESSO (out|in|pwi|pwo|cube|pwc) {.out,.in,.pwi,.pwo,.cube,.pwc},&
       &SHELX (res|ins){.res,.ins.16},&
       &SIESTA (fdf|STRUCT_IN|STRUCT_OUT) {.fdf,.STRUCT_IN,.STRUCT_OUT},&
       &TINKER (frac) {.frac},&
       &Tripos MOL2 (mol2){.mol2},&
       &VASP (POSCAR|CONTCAR|...){(CONTCAR|CHGCAR|ELFCAR|CHG|AECCAR0|AECCAR1|AECCAR2|POSCAR)},&
       &WIEN2k (struct){.struct},&
       &Xcrysden (xsf|axsf) {.xsf,.axsf},&
       &xyz (xyz){.xyz},&
       &"// c_null_char

    !! for the dialog: options to force a particular format
    combostr_openfiles = "" &
       // "Auto-detect" // c_null_char &             ! isformat_r_unknown
       // "Abinit DEN-style file" // c_null_char &   ! isformat_r_abinit
       // "Binary cube" // c_null_char &             ! isformat_r_bincube
       // "CASTEP cell" // c_null_char &             ! isformat_r_castepcell
       // "CASTEP geom" // c_null_char &             ! isformat_r_castepgeom
       // "CIF file" // c_null_char &                ! isformat_r_cif
       // "CRYSTAL output" // c_null_char &          ! isformat_r_crystal
       // "Cube" // c_null_char &                    ! isformat_r_cube
       // "DFTB+ gen file" // c_null_char &          ! isformat_r_gen
       // "DMACRYS .21 file" // c_null_char &        ! isformat_r_f21
       // "DMACRYS dmain file" // c_null_char &      ! isformat_r_dmain
       // "elk GEOMETRY.OUT" // c_null_char &        ! isformat_r_elk
       // "FHIaims input" // c_null_char &           ! isformat_r_aimsin
       // "FHIaims output" // c_null_char &          ! isformat_r_aimsout
       // "FHIaims dgrid file" // c_null_char &      ! isformat_r_dgrid
       // "FPLO output" // c_null_char &             ! isformat_r_fploout
       // "Gaussian fchk" // c_null_char &           ! isformat_r_fchk
       // "Gaussian input" // c_null_char &          ! isformat_r_gjf
       // "Gaussian output" // c_null_char &         ! isformat_r_gaussian
       // "Gaussian wfn" // c_null_char &            ! isformat_r_wfn
       // "Gaussian wfx" // c_null_char &            ! isformat_r_wfx
       // "Gaussian zmat file" // c_null_char &      ! isformat_r_zmat
       // "GULP input" // c_null_char &              ! isformat_r_gulpin
       // "GULP output" // c_null_char &             ! isformat_r_gulpout
       // "mol2 file" // c_null_char &               ! isformat_r_mol2
       // "Molden-style file" // c_null_char &       ! isformat_r_molden
       // "ORCA output file" // c_null_char &        ! isformat_r_orca
       // "pdb file" // c_null_char &                ! isformat_r_pdb
       // "postg output" // c_null_char &            ! isformat_r_pgout
       // "psi4 output" // c_null_char &             ! isformat_r_dat
       // "Quantum ESPRESSO input" // c_null_char &  ! isformat_r_qein
       // "Quantum ESPRESSO output" // c_null_char & ! isformat_r_qeout
       // "Quantum ESPRESSO pwc" // c_null_char &    ! isformat_r_pwc
       // "SHELX" // c_null_char &                   ! isformat_r_shelx
       // "SIESTA fdf input" // c_null_char &        ! isformat_r_fdf
       // "SIESTA IN/OUT file" // c_null_char &      ! isformat_r_siesta
       // "TINKER frac file" // c_null_char &        ! isformat_r_tinkerfrac
       // "VASP" // c_null_char &                    ! isformat_r_vasp
       // "WIEN2k struct file" // c_null_char &      ! isformat_r_struct
       // "Xcrysden axsf file" // c_null_char &      ! isformat_r_axsf
       // "Xcrysden xsf file" // c_null_char &       ! isformat_r_xsf
       // "xyz file" // c_null_char                  ! isformat_r_xyz
    nn = 0
    do i = 1,len(combostr_openfiles)
       if (combostr_openfiles(i:i) == c_null_char) nn = nn + 1
    end do

    !! Permutations for interpreting the format coming out of the dialog combo
    !! (same sequence as in combostr_openfiles)
    allocate(isperm_openfiles(0:nn-1))
    isperm_openfiles(0:nn-1) = (/isformat_r_unknown,isformat_r_abinit,isformat_r_bincube,&
       isformat_r_castepcell,isformat_r_castepgeom,isformat_r_cif,isformat_r_crystal,&
       isformat_r_cube,isformat_r_gen,isformat_r_f21,isformat_r_dmain,isformat_r_elk,&
       isformat_r_aimsin,isformat_r_aimsout,isformat_r_dgrid,isformat_r_fploout,isformat_r_fchk,isformat_r_gjf,&
       isformat_r_gaussian,isformat_r_wfn,isformat_r_wfx,isformat_r_zmat,isformat_r_gulpin,&
       isformat_r_gulpout,isformat_r_mol2,&
       isformat_r_molden,isformat_r_orca,isformat_r_pdb,isformat_r_pgout,isformat_r_dat,&
       isformat_r_qein,isformat_r_qeout,isformat_r_pwc,isformat_r_shelx,isformat_r_fdf,isformat_r_siesta,&
       isformat_r_tinkerfrac,isformat_r_vasp,isformat_r_struct,isformat_r_axsf,&
       isformat_r_xsf,isformat_r_xyz/)

    !! Inverse of the permutation above
    allocate(isperm_inv_openfiles(0:maxval(isperm_openfiles)))
    isperm_inv_openfiles = 0
    do i = 0, nn-1
       isperm_inv_openfiles(isperm_openfiles(i)) = i
    end do

    ! open field file
    !! for the dialog: list of extensions "seen"
    dialogstr_openfieldfile =&
                "&
                &All files (*.*){*.*},&
                &ABINIT (DEN...){(DEN|ELF|POT|VHA\VHXC|VXC|GDEN1|GDEN2|GDEN3|LDEN|KDEN|PAWDEN|VCLMB|VPSP)},&
                &Aimpac (qub){.qub},&
                &Binary cube file (bincube){.bincube},&
                &CASTEP grid file (fmt){.fmt},&
                &Cube file (cube){.cube},&
                &DAT grid (DAT){.DAT},&
                &DFTB+ (detailed.xml){.xml},&
                &FHI-aims dgrid (dat){.dat},&
                &elk (grid){.grid},&
                &elk STATE.OUT (OUT){.OUT},&
                &FPLO grid (001){.001},&
                &Gaussian wavefunction (wfn|wfx|fchk){.wfn,.wfx,.fchk},&
                &Molden-style file (molden){.molden},&
                &Plain text grid (txt){.txt},&
                &Quantum ESPRESSO pwc file (pwc){.pwc},&
                &SIESTA (RHO...) {(RHO|BADER|DRHO|LDOS|VT|VH)},&
                &VASP ELFCAR{(ELFCAR)},&
                &VASP (CHGCAR...){(CONTCAR|CHGCAR|ELFCAR|CHG|AECCAR0|AECCAR1|AECCAR2|POSCAR)},&
                &WIEN2k (clmsum...){.clmsum,.clmup,.clmdn},&
                &Xcrysden (xsf|axsf) {.xsf,.axsf},&
                &"// c_null_char

    !! Formats offered in the dialog combo, in display order (Auto-detect
    !! first). This list is the only owner of the order; the display names
    !! come from field_format_string, so a new format needs only the
    !! fieldseedmod table, an entry here, and (optionally) the extension
    !! filter above
    itmp = (/ifformat_unknown,ifformat_abinit,ifformat_qub,ifformat_bincube,&
       ifformat_fmt,ifformat_cube,ifformat_dat,ifformat_dftb,ifformat_elkgrid,ifformat_elk,&
       ifformat_fhiaims,ifformat_fplogrid,ifformat_wfn,ifformat_wfx,ifformat_fchk,ifformat_molden,ifformat_txt,&
       ifformat_pwc,ifformat_siestagrid,ifformat_vaspnov,ifformat_vasp,ifformat_wien,ifformat_xsf/)
    nn = size(itmp,1)
    allocate(isperm_openfieldfile(0:nn-1))
    isperm_openfieldfile(0:nn-1) = itmp
    deallocate(itmp)
    combostr_openfieldfile = "Auto-detect" // c_null_char
    do i = 1, nn-1
       call field_format_string(isperm_openfieldfile(i),fmtkey,fmtdesc,isg)
       combostr_openfieldfile = combostr_openfieldfile // fmtdesc // c_null_char
    end do

    !! Inverse of the permutation above
    allocate(isperm_inv_openfieldfile(0:maxval(isperm_openfieldfile)))
    isperm_inv_openfieldfile = 0
    do i = 0, nn-1
       isperm_inv_openfieldfile(isperm_openfieldfile(i)) = i
    end do

    ! open vibration file
    dialogstr_openvibfile = &
       "&
       &All files (*.*){*.*},&
       &Quantum ESPRESSO matdyn.x modes file (modes){.modes},&
       &Quantum ESPRESSO eig file (eig){.eig},&
       &Quantum ESPRESSO ph.x dyn file (dyn){.dyn},&
       &phonopy ascii file (ascii){.ascii},&
       &phonopy yaml file (yaml){.yaml},&
       &phonopy hdf5 file (hdf5){.hdf5},&
       &crystal output file (out){.out},&
       &Gaussian output file (log){.log},&
       &Gaussian fchk file (fchk){.fchk},&
       &CASTEP phonon file (phonon){.phonon},&
       &"// c_null_char
    combostr_openvibfile = "" &
       // "Auto-detect" // c_null_char &                 ! ivformat_unknown
       // "Quantum ESPRESSO modes file" // c_null_char & ! ivformat_matdynmodes
       // "Quantum ESPRESSO eig file" // c_null_char   & ! ivformat_matdyneig
       // "Quantum ESPRESSO dyn file" // c_null_char   & ! ivformat_qedyn
       // "phonopy ascii file" // c_null_char          & ! ivformat_phonopy_ascii
       // "phonopy yaml file" // c_null_char           & ! ivformat_phonopy_yaml
       // "phonopy hdf5 file" // c_null_char           & ! ivformat_phonopy_hdf5
       // "crystal output file" // c_null_char         & ! ivformat_crystal_out
       // "Gaussian output file" // c_null_char        & ! ivformat_gaussian_log
       // "Gaussian fchk file" // c_null_char          & ! ivformat_gaussian_fchk
       // "CASTEP phonon file" // c_null_char            ! ivformat_castep_phonon
    nn = 0
    do i = 1,len(combostr_openvibfile)
       if (combostr_openvibfile(i:i) == c_null_char) nn = nn + 1
    end do

    allocate(isperm_openvibfile(0:nn-1))
    isperm_openvibfile(0:nn-1) = (/ivformat_unknown,ivformat_matdynmodes,&
       ivformat_matdyneig,ivformat_qedyn,ivformat_phonopy_ascii,ivformat_phonopy_yaml,&
       ivformat_phonopy_hdf5,ivformat_crystal_out,ivformat_gaussian_log,&
       ivformat_gaussian_fchk,ivformat_castep_phonon/)

    allocate(isperm_inv_openvibfile(0:maxval(isperm_openvibfile)))
    isperm_inv_openvibfile = 0
    do i = 0, nn-1
       isperm_inv_openvibfile(isperm_openvibfile(i)) = i
    end do

  end subroutine windows_init

  !xx! Module functions and subroutines

  !> Reallocate the window stack if there are only a few windows
  !> left. This must be done *outside* any window method because it
  !> will change the location of all window pointers.
  module subroutine stack_realloc_maybe()
    type(window), allocatable :: winaux(:)

    integer :: i

    integer, parameter :: iroom = 5

    if (nwin+iroom > size(win,1)) then
       ! the window array is deep-copied below, so drop the caches that
       ! can be rebuilt: an MO window can be holding hundreds of MB of
       ! sampling grids, and copying them to grow the stack is pure cost
       do i = 1, nwin
          call win(i)%drop_caches()
       end do
       allocate(winaux(2*(nwin+iroom)))
       winaux(1:size(win,1)) = win
       call move_alloc(winaux,win)
       call regenerate_window_pointers()
    end if

  end subroutine stack_realloc_maybe

  !> Create a window in the window stack with the given type. Returns
  !> the window ID. If isopen, initialize the window as open. purpose =
  !> for dialogs, purpose of the dialog. isys = associated system.
  !> irep = associated representation. idparent = window ID of the
  !> caller. permanent = do not kill the window when closed.
  !> orraise = if this is a valid window ID, raise the window instead
  !> of creating a new one; if orraise < 0, raise the first window
  !> from the stack with the same type as type.
  module function stack_create_window(type,isopen,purpose,isys,irep,idparent,itoken,permanent,orraise,&
     dialog_filter,dialog_title)
    use tools_io, only: ferror, faterr
    use windows, only: window, nwin, win
    integer, intent(in) :: type
    logical, intent(in) :: isopen
    integer, intent(in), optional :: purpose
    integer, intent(in), optional :: isys
    integer, intent(in), optional :: irep
    integer, intent(in), optional :: idparent
    integer, intent(in), optional :: itoken
    logical, intent(in), optional :: permanent
    integer, intent(in), optional :: orraise
    character(len=*,kind=c_char), intent(in), optional :: dialog_filter
    character(len=*,kind=c_char), intent(in), optional :: dialog_title

    integer :: stack_create_window

    integer :: i, id, raiseid
    logical :: ok
    integer, parameter :: maxwin = 40

    ! If orraise and the window exists, raise it, update parameters, and exit
    if (present(orraise)) then
       if (orraise < 0) then
          raiseid = 0
          do i = 1, nwin
             ok = win(i)%type == type .and. win(i)%isopen
             ! specific tests according to type
             if (ok.and.type == wintype_dialog.and.present(purpose)) ok = (win(i)%purpose == purpose)
             ! these save dialogs belong to the window that opened them
             if (ok.and.type == wintype_dialog.and.present(purpose).and.present(idparent)) then
                if (purpose == wpurp_dialog_savegridfile .or. purpose == wpurp_dialog_savencifiles .or.&
                   purpose == wpurp_dialog_savemapfile .or. purpose == wpurp_dialog_savetextfile .or.&
                   purpose == wpurp_dialog_savestmfiles) &
                   ok = (win(i)%parent() == idparent)
             end if
             if (ok.and.type == wintype_editrep.and.present(isys).and.present(irep).and.present(idparent)) then
                ok = (win(i)%isys == isys .and. win(i)%parent() == idparent)
                if (ok) ok = (idparent >= 1 .and. idparent <= nwin)
                if (ok) ok = associated(win(idparent)%sc)
                if (ok) ok = (win(i)%rref%get(win(idparent)%sc) == irep)
                if (ok.and.present(itoken)) &
                   ok = (win(i)%itoken == itoken)
             end if
             if (ok.and.type == wintype_scfplot.and.present(isys)) ok = (win(i)%isys == isys)
             if (ok.and.type == wintype_geometry.and.present(idparent)) ok = (win(i)%parent() == idparent)
             if (ok.and.type == wintype_vibrations.and.present(idparent)) ok = (win(i)%parent() == idparent)
             if (ok.and.type == wintype_mo.and.present(idparent)) ok = (win(i)%parent() == idparent)
             if (ok.and.type == wintype_dynamics.and.present(idparent)) ok = (win(i)%parent() == idparent)
             if (ok.and.type == wintype_builder.and.present(idparent)) ok = (win(i)%parent() == idparent)
             if (ok.and.type == wintype_exportimage.and.present(idparent)) ok = (win(i)%parent() == idparent)
             if (ok.and.type == wintype_saveas.and.present(idparent)) ok = (win(i)%parent() == idparent)
             if (ok.and.type == wintype_save_multiple.and.present(idparent)) ok = (win(i)%parent() == idparent)
             if (ok.and.type == wintype_extract.and.present(idparent)) ok = (win(i)%parent() == idparent)
             if (ok.and.type == wintype_rattle.and.present(idparent)) ok = (win(i)%parent() == idparent)
             if (ok.and.type == wintype_voids.and.present(idparent)) ok = (win(i)%parent() == idparent)
             if (ok.and.type == wintype_kpoints.and.present(idparent)) ok = (win(i)%parent() == idparent)
             if (ok.and.type == wintype_environ.and.present(idparent)) ok = (win(i)%parent() == idparent)
             if (ok.and.type == wintype_cp.and.present(idparent)) ok = (win(i)%parent() == idparent)
             if (ok.and.type == wintype_gpaths.and.present(idparent)) ok = (win(i)%parent() == idparent)
             if (ok.and.type == wintype_point.and.present(idparent)) ok = (win(i)%parent() == idparent)
             if (ok.and.type == wintype_line.and.present(idparent)) ok = (win(i)%parent() == idparent)
             if (ok.and.type == wintype_cube.and.present(idparent)) ok = (win(i)%parent() == idparent)
             if (ok.and.type == wintype_nci.and.present(idparent)) ok = (win(i)%parent() == idparent)
             if (ok.and.type == wintype_stm.and.present(idparent)) ok = (win(i)%parent() == idparent)
             if (ok.and.type == wintype_sigmahole.and.present(idparent)) ok = (win(i)%parent() == idparent)
             if (ok.and.type == wintype_atprop.and.present(idparent)) ok = (win(i)%parent() == idparent)
             if (ok.and.type == wintype_display.and.present(idparent)) ok = (win(i)%parent() == idparent)
             if (ok.and.type == wintype_water_cluster.and.present(idparent)) ok = (win(i)%parent() == idparent)
             if (ok.and.type == wintype_melting.and.present(idparent)) ok = (win(i)%parent() == idparent)
             if (ok.and.type == wintype_load_field.and.present(isys)) ok = (win(i)%isys == isys)
             if (ok) then
                raiseid = i
                exit
             end if
          end do
       else
          raiseid = orraise
       end if
       if (raiseid > 0 .and. raiseid <= nwin) then
          stack_create_window = raiseid
          if (present(isys)) win(raiseid)%isys = isys
          if (present(idparent)) call set_window_parent(win(raiseid),idparent)
          if (present(irep)) call set_window_rref(win(raiseid),irep)
          if (present(itoken)) win(raiseid)%itoken = itoken
          call igSetWindowFocus_Str(c_loc(win(raiseid)%name))
          return
       end if
    end if

    ! allocate the stack if this is the first window
    if (.not.allocated(win)) allocate(win(maxwin))

    ! find the first unused window or create a new one
    id = 0
    do i = 1, nwin
       if (.not.win(i)%isinit.and..not.win(i)%permanent) then
          id = i
          exit
       end if
    end do
    if (id == 0) then
       nwin = nwin + 1
       id = nwin
    end if

    ! The stack is grown by stack_realloc_maybe once per frame; it cannot be
    ! grown here because that would move all the window pointers (see the
    ! comment in stack_realloc_maybe). Overflowing it means more windows were
    ! created in a single frame than the slack allows: a bug, not a user error.
    if (nwin > size(win,1)) &
       call ferror('stack_create_window','too many windows',faterr)

    ! initialize the new window
    call win(id)%init(type,isopen,id,purpose,isys,irep,idparent,itoken,dialog_filter,dialog_title)
    if (present(permanent)) then
       win(id)%permanent = permanent
    else
       win(id)%permanent = .false.
    end if
    stack_create_window = id

  end function stack_create_window

  !> Make window idparent the parent of window w, recording its uid
  !> so that w can tell when that slot goes to another window.
  subroutine set_window_parent(w,idparent)
    type(window), intent(inout) :: w
    integer, intent(in) :: idparent

    w%idparent = idparent
    w%idparent_uid = 0
    if (idparent >= 1 .and. idparent <= nwin) w%idparent_uid = win(idparent)%uid

  end subroutine set_window_parent

  !> Point the object reference of window w (an object editor) to the
  !> object in slot irep of the scene of its parent view.
  subroutine set_window_rref(w,irep)
    type(window), intent(inout) :: w
    integer, intent(in) :: irep

    w%rref = rep_ref()
    if (w%idparent < 1 .or. w%idparent > nwin) return
    if (.not.associated(win(w%idparent)%sc)) return
    call w%rref%set(win(w%idparent)%sc,irep)

  end subroutine set_window_rref

  !> Start writing table tid of window w as text, after its header row
  !> and before its rows. req is the choice of the table's menu in
  !> this frame (iw_tblwrite_*). Writing to a text file first asks for
  !> the file in a save dialog: the table is written the next time it
  !> is drawn after the dialog returns. A clipped table passes its
  !> clipper (after ImGuiListClipper_Begin), so that all its rows are
  !> drawn while capturing.
  module subroutine table_write_begin(w,tid,req,clipper)
    use interfaces_cimgui, only: ImGuiListClipper, ImGuiListClipper_ForceDisplayRangeByIndices
    use utils, only: iw_capture_begin, iw_tblwrite_none, iw_tblwrite_file
    class(window), intent(inout), target :: w
    integer, intent(in) :: tid, req
    type(c_ptr), intent(in), optional :: clipper

    integer :: idum
    type(ImGuiListClipper), pointer :: clipper_f

    w%tw%table = 0
    if (tid > 0 .and. w%tw%pending == tid) then
       ! the file chosen in the dialog
       w%tw%pending = 0
       w%tw%dest = iw_tblwrite_file
    elseif (req == iw_tblwrite_file) then
       ! choose the file
       w%tw%dialog = tid
       idum = stack_create_window(wintype_dialog,.true.,wpurp_dialog_savetablefile,&
          idparent=w%id,orraise=-1)
       return
    elseif (req /= iw_tblwrite_none) then
       ! the output window or the console
       w%tw%dest = req
    else
       return
    end if
    w%tw%table = tid
    call iw_capture_begin()
    if (present(clipper)) then
       call c_f_pointer(clipper,clipper_f)
       call ImGuiListClipper_ForceDisplayRangeByIndices(clipper,0_c_int,clipper_f%ItemsCount)
    end if

  end subroutine table_write_begin

  !> Write table tid of window w, whose rows were drawn after
  !> table_write_begin (inside the table, before igEndTable), with a
  !> title line. Report errors in w%errmsg; a console that cannot be
  !> written to (it was closed) is not offered again.
  module subroutine table_write_end(w,tid,title)
    use iso_fortran_env, only: output_unit
    use utils, only: iw_capture_end, iw_capture_abort, iw_tblwrite_output, iw_tblwrite_file,&
       iw_tblwrite_console
    use gui_main, only: stdout_console
    use tools_io, only: uout, fopen_write, fclose
    class(window), intent(inout), target :: w
    integer, intent(in) :: tid
    character(len=*), intent(in) :: title

    integer :: ios, lu
    logical :: ldum

    if (w%tw%table /= tid .or. tid == 0) return
    w%tw%table = 0
    if (w%tw%dest == iw_tblwrite_output) then
       call iw_capture_end(uout,title,ios)
       ldum = read_output_uout(.true.,"[Table export]")
    elseif (w%tw%dest == iw_tblwrite_console) then
       call iw_capture_end(output_unit,title,ios)
       if (ios == 0) flush(output_unit,iostat=ios)
       if (ios /= 0) then
          stdout_console = .false.
          w%errmsg = "Could not write to the console the GUI was launched from"
       end if
    elseif (w%tw%dest == iw_tblwrite_file) then
       lu = fopen_write(w%tw%file,errstop=.false.)
       if (lu < 0) then
          call iw_capture_abort()
          w%errmsg = "Cannot write the file: " // w%tw%file
          return
       end if
       call iw_capture_end(lu,title,ios)
       call fclose(lu)
       if (ios /= 0) then
          w%errmsg = "Error writing the file: " // w%tw%file
       else
          w%errmsg = ""
          call okfile_save_dir(w%tw%file)
          write (uout,'("* Table written to: ",A/)') w%tw%file
       end if
    else
       call iw_capture_abort()
    end if

  end subroutine table_write_end

  !> The title of a table of system isys written as text: what, and
  !> the system.
  module function table_title(what,isys) result(str)
    use systems, only: sysc
    use tools_io, only: string
    character(len=*), intent(in) :: what
    integer, intent(in) :: isys
    character(len=:), allocatable :: str

    str = what // " of system " // string(isys) // " (" // trim(sysc(isys)%seed%name) // ")"

  end function table_title

  !> The window's tables changed (another system, list, ...): forget a
  !> pending write of one of them to a file, chosen (or being chosen)
  !> in the save dialog for the table that was there.
  module subroutine table_write_cancel(w)
    class(window), intent(inout), target :: w

    if (w%tw%pending /= 0) &
       w%errmsg = "The table changed before it could be written: it was not written"
    w%tw%pending = 0
    w%tw%dialog = 0

  end subroutine table_write_cancel

  !> Show a danger-colored warning if the window's okfile exists on
  !> disk. The existence check is cached and re-run only when okfile
  !> changes.
  module subroutine okfile_warn_overwrite(w)
    use utils, only: iw_text
    class(window), intent(inout) :: w

    if (w%okfile /= w%okfile_lastcheck) then
       w%okfile_lastcheck = w%okfile
       if (len_trim(w%okfile) > 0) then
          inquire(file=w%okfile,exist=w%okfile_exists)
       else
          w%okfile_exists = .false.
       end if
    end if
    if (w%okfile_exists) &
       call iw_text("File exists and will be overwritten",danger=.true.,wrap=.true.)

  end subroutine okfile_warn_overwrite

  !> Default file name for a save window operating on system isys: the
  !> root of the system's source file (defname if unavailable) plus
  !> extension ext. Unless uselastdir is present and false, put the
  !> file in the last directory recorded by okfile_save_dir (if any)
  !> instead of the source file's directory.
  module function okfile_default(isys,defname,ext,uselastdir) result(file)
    use systems, only: sysc, ok_system, sys_loaded_not_init
    use utils, only: get_current_working_dir, file_name_root
    use param, only: dirsep
    integer, intent(in) :: isys
    character(len=*), intent(in) :: defname
    character(len=*), intent(in) :: ext
    logical, intent(in), optional :: uselastdir
    character(kind=c_char,len=:), allocatable :: file

    character(len=:), allocatable :: root
    integer :: idx
    logical :: uselast

    uselast = .true.
    if (present(uselastdir)) uselast = uselastdir
    if (.not.allocated(okfile_lastdir)) okfile_lastdir = ""

    ! root of the system's source file, or defname in the cwd
    root = ""
    if (ok_system(isys,sys_loaded_not_init)) then
       if (len_trim(sysc(isys)%seed%file) > 0) &
          root = file_name_root(sysc(isys)%seed%file)
    end if
    if (len_trim(root) == 0) &
       root = get_current_working_dir() // dirsep // defname

    ! replace the directory with the last-used one
    if (uselast .and. len_trim(okfile_lastdir) > 0) then
       idx = index(root,dirsep,back=.true.)
       root = okfile_lastdir // dirsep // root(idx+1:)
    end if

    file = root // "." // trim(ext)

  end function okfile_default

  !> Record the directory of file as the last one used by the save
  !> windows (used by okfile_default). No-op if file has no path.
  module subroutine okfile_save_dir(file)
    use param, only: dirsep
    character(len=*), intent(in) :: file

    integer :: idx

    idx = index(file,dirsep,back=.true.)
    if (idx > 1) okfile_lastdir = file(1:idx-1)

  end subroutine okfile_save_dir

  !> Build the option string for the write-format combos, unless it
  !> has been built already. The first entry is "Auto-detect" (used
  !> only by the save-as window) and the rest are the write formats in
  !> fmtperm order, starting at write_format_combostr(icombo_fmt1:).
  module subroutine build_write_format_combo()

    integer :: i

    if (allocated(write_format_combostr)) return
    write_format_combostr = "Auto-detect" // c_null_char
    icombo_fmt1 = len(write_format_combostr) + 1
    do i = 1, isformat_w_max
       write_format_combostr = write_format_combostr // trim(fmtnames(fmtperm(i))) // c_null_char
    end do

  end subroutine build_write_format_combo

  !> Whether the system of demo window w (water cluster, melting) is
  !> still the one it made: not removed, and not another system loaded
  !> into its slot. The system must have at least initialization
  !> level (default: sys_loaded_not_init, i.e. it may be still
  !> initializing).
  module function demo_owns_system(w,level) result(ok)
    class(window), intent(in) :: w
    integer, intent(in), optional :: level
    logical :: ok

    ok = w%demo_sys%is(w%isys,level)

  end function demo_owns_system

  !> Cancel the object editing operations in progress (vm_objedit) in
  !> the views of system isys, after an undo or redo changed their
  !> objects under them: a drag, or a shape drawn point by point.
  module subroutine objedit_cancel_views(isys)
    integer, intent(in) :: isys

    integer :: i

    if (.not.allocated(win)) return
    do i = 1, nwin
       if (.not.win(i)%isinit .or. win(i)%type /= wintype_view) cycle
       if (win(i)%isys /= isys) cycle
       win(i)%oe%op = objop_none
       win(i)%oe%rpress = .false.
       win(i)%oe%cpress = .false.
    end do

  end subroutine objedit_cancel_views

  !> Whether an object editing operation (vm_objedit) is in progress in
  !> a view of system isys (a drag, or a shape drawn point by point),
  !> or a drag moving atoms or molecules. The first keeps its own state
  !> until it changes the objects, so the objects before it are those
  !> from before it started; the second rebuilds the scene every frame
  !> without changing them.
  module function objedit_busy(isys) result(busy)
    integer, intent(in) :: isys
    logical :: busy

    integer :: i

    busy = atoms_moving(isys)
    if (busy .or. .not.allocated(win)) return
    do i = 1, nwin
       if (.not.win(i)%isinit .or. win(i)%type /= wintype_view) cycle
       if (win(i)%isys /= isys) cycle
       if (win(i)%oe%op /= objop_none) then
          busy = .true.
          return
       end if
    end do

  end function objedit_busy

  !> Whether the atoms or molecules of system isys are being moved in
  !> a view (a drag in progress). The geometry of the system changes
  !> only when the drag ends, so the results a window has for it are
  !> out of date in the meantime without the system saying so.
  module function atoms_moving(isys) result(moving)
    integer, intent(in) :: isys
    logical :: moving

    integer :: i

    moving = .false.
    if (.not.allocated(win)) return
    do i = 1, nwin
       if (.not.win(i)%isinit .or. win(i)%type /= wintype_view) cycle
       if (win(i)%isys == isys .and. win(i)%moveobj_dirty) then
          moving = .true.
          return
       end if
    end do

  end function atoms_moving

  !> Whether this frame is a good moment to measure, unasked, a cost
  !> of system isys that is not known (the cost of a field, which
  !> takes about a tenth of a second and is kept with the field; the
  !> probe of an expression). Not while the system runs a dynamics
  !> (its fields are made again at every step, and the cost would be
  !> measured at every frame), while systems are being initialized
  !> (their threads compete with the measurement), or while the user
  !> holds a widget or the mouse button (a drag may change the form
  !> or the system in every frame, and a text is still being typed).
  module function cost_measure_ok(isys) result(ok)
    use systems, only: sysc, sys_init, ok_system, are_threads_running
    integer, intent(in) :: isys
    logical :: ok

    ok = ok_system(isys,sys_init)
    if (ok) ok = .not.sysc(isys)%md_run
    if (ok) ok = .not.are_threads_running()
    if (ok) ok = .not.igIsAnyItemActive()
    if (ok) ok = .not.igIsMouseDown(ImGuiMouseButton_Left)

  end function cost_measure_ok

  !> The cost of evaluating request on field ifield of system isys
  !> (seconds per point; negative if not known), as field_cost, for
  !> the estimates that the windows show without being asked: a cost
  !> that the field does not have is measured now if this is a good
  !> moment (cost_measure_ok) and the field can keep it (a field
  !> without an identifier of its data would be measured again in
  !> every frame).
  module function field_cost_auto(isys,ifield,request) result(secs)
    use systems, only: sys, field_cost
    use types, only: field_evaluation_avail
    integer, intent(in) :: isys, ifield
    type(field_evaluation_avail), intent(in) :: request
    real*8 :: secs

    logical :: measure

    measure = cost_measure_ok(isys)
    if (measure) measure = (sys(isys)%field_cuid(ifield) > 0)
    secs = field_cost(isys,ifield,measure,request)

  end function field_cost_auto

  !> One of two reasons a widget is disabled (why in iw_tooltip): a if
  !> cond, b otherwise.
  module function why_if(cond,a,b) result(why)
    logical, intent(in) :: cond
    character(len=*), intent(in) :: a, b
    character(len=:), allocatable :: why

    if (cond) then
       why = a
    else
       why = b
    end if

  end function why_if

  !> The reason system isys cannot be used (why in iw_tooltip), or a
  !> blank string if it can: none if there is no such system, otherwise
  !> that it is a group header or that it is still being loaded.
  module function why_sys(isys,none) result(why)
    use systems, only: sysc, nsys, sys_empty, sys_group, sys_init
    integer, intent(in) :: isys
    character(len=*), intent(in) :: none
    character(len=:), allocatable :: why

    why = none
    if (isys < 1 .or. isys > nsys) return
    if (sysc(isys)%status == sys_empty) return
    if (sysc(isys)%status == sys_group) then
       why = why_group
    elseif (sysc(isys)%status /= sys_init) then
       why = why_loading
    else
       why = ""
    end if

  end function why_sys

  !> Whether window iview is a view that shows a system in real space,
  !> with its scene made: the objects of real space (atoms,
  !> surfaces, the results of the tool windows) can be drawn in it.
  module function view_real(iview) result(ok)
    use scenes, only: space_real
    integer, intent(in) :: iview
    logical :: ok

    ok = (iview >= 1 .and. iview <= nwin)
    if (ok) ok = win(iview)%isopen .and. win(iview)%type == wintype_view .and. associated(win(iview)%sc)
    if (ok) ok = (win(iview)%sc%isinit /= 0 .and. win(iview)%sc%space == space_real)

  end function view_real

  !> Regenerate the pointers the windows hold into arrays that may have
  !> been moved by a move_alloc: the system list (sysc), a scene's
  !> representation list (sc%rep), or the window stack itself. Called
  !> right after any of those three grows.
  !>
  !> The scenes are re-pointed first because the edit-representation
  !> windows point into them: doing both in one pass would make an
  !> editrep window whose parent view comes later in the stack follow
  !> the parent's stale scene pointer.
  module subroutine regenerate_window_pointers()
    use systems, only: main_scene

    integer :: i, iv

    ! the scene shown by each view window
    do i = 1, nwin
       if (.not.win(i)%isinit) cycle
       if (win(i)%type /= wintype_view) cycle

       ! An alternate view owns its scene: it was allocated on the heap
       ! by window_init and is released by window_end, so it does not
       ! travel with any of the arrays and must be left alone. Clearing
       ! it here would leak the scene and blank the view.
       if (.not.win(i)%ismain) cycle

       ! The main view shows the scene of its system, which lives inside
       ! the sysc array and moves with it.
       win(i)%sc => main_scene(win(i)%isys,win(i)%kspace)
    end do

    ! the representation edited by each edit-representation window; if
    ! it cannot be resolved the pointer is left null, and update_editrep
    ! closes the window on the next pass
    do i = 1, nwin
       if (.not.win(i)%isinit) cycle
       if (win(i)%type /= wintype_editrep) cycle
       iv = editrep_resolve(win(i))
    end do

  end subroutine regenerate_window_pointers

  !> Initialize a window of the given type. If isiopen, initialize it
  !> as open.
  module subroutine window_init(w,type,isopen,id,purpose,isys,irep,idparent,itoken,dialog_filter,&
     dialog_title)
    use interfaces_opengl3
    use gui_main, only: ColorDialogDir, ColorDialogFile
    use representations, only: reptype_slice, reptype_kpath
    use systems, only: always_read_virtuals
    use tools_io, only: ferror, faterr
    use param, only: bohrtoa
    class(window), intent(inout), target :: w
    integer, intent(in) :: type
    logical, intent(in) :: isopen
    integer, intent(in) :: id
    integer, intent(in), optional :: purpose
    integer, intent(in), optional :: isys
    integer, intent(in), optional :: irep
    integer, intent(in), optional :: idparent
    integer, intent(in), optional :: itoken
    character(len=*,kind=c_char), intent(in), optional :: dialog_filter
    character(len=*,kind=c_char), intent(in), optional :: dialog_title

    character(kind=c_char,len=:), allocatable, target :: str1

    ! initialization of the state
    w%isinit = .true.
    w%firstpass = .true.
    w%isopen = isopen
    w%type = type
    w%id = -id
    w%name = "" // c_null_char
    w%errmsg = ""
    w%okmsg = ""
    w%isys = 1
    w%ptr = c_null_ptr
    w%growtofit = .false.
    w%hasbottomrow = .false.
    w%flags = ImGuiWindowFlags_None
    w%tw = table_write_state()
    w%needheight = 0._c_float
    w%needwidth = 0._c_float
    w%fitting = .false.
    w%fitlast = 0._c_float
    w%sortcid = 0
    w%sortdir = 1
    w%okfile = ""
    ! only the one-file modal dialog (wpurp_dialog_openonefilemodal)
    ! and the save text file dialog honor dialog_filter; other purposes
    ! use their own filter lists; the title is for the save text file
    ! dialog only
    if (allocated(w%dialog_filter)) deallocate(w%dialog_filter)
    if (present(dialog_filter)) w%dialog_filter = dialog_filter
    w%dialog_multi = .false.
    if (allocated(w%dialog_title)) deallocate(w%dialog_title)
    if (present(dialog_title)) w%dialog_title = dialog_title
    if (allocated(w%oktext)) deallocate(w%oktext)
    w%oktext_set = .false.
    w%okfile_lastcheck = ""
    w%okfile_set = .false. ! whether the library file has been set by the user
    w%okfile_read = .false. ! whether the structure list should be re-read from the lib
    nullify(w%sc)
    nullify(w%scother)
    w%kspace = .false.
    w%forcerender = .true.
    if (allocated(w%iord)) deallocate(w%iord)
    w%lastselected = 0
    w%tabselected = ""
    ! the side-pane callback data lives on the heap: the file dialog is
    ! given its address and keeps it while the dialog is open, so it
    ! must not move with the window stack (see the type declaration)
    if (.not.associated(w%dialog_data)) allocate(w%dialog_data)
    w%dialog_data%dptr = c_null_ptr
    w%dialog_data%mol = -1
    w%dialog_data%showhidden = .false._c_bool
    w%dialog_data%isformat = isformat_r_unknown
    w%dialog_data%readlastonly = .false._c_bool
    w%dialog_data%purpose = wpurp_unknown
    w%dialog_data%molcubic = .false.
    w%dialog_data%rborder = rborder_def*bohrtoa
    w%plotn = 0
    ! an identifier that is never reused, so that children of this
    ! window can tell it apart from whatever window takes its slot later
    w%uid = new_uid()
    w%isys_uid = 0
    w%demo_sys = sys_ref()
    w%vibrations_iview = 0
    w%vibrations_viewuid = 0
    if (present(isys)) w%isys = isys
    w%idparent_uid = 0
    if (present(idparent)) call set_window_parent(w,idparent)
    if (present(irep)) call set_window_rref(w,irep)
    if (present(itoken)) w%itoken = itoken
    w%purpose = wpurp_unknown
    if (present(purpose)) w%purpose = purpose
    w%geometry_expression = ""

    ! Type-specific initialization
    if (type == wintype_dialog) then
       ! dialog
       w%dptr = IGFD_Create()
       str1 = "+" // c_null_char
       call IGFD_SetFileStyle(w%dptr,IGFD_FileStyleByTypeDir,c_null_ptr,ColorDialogDir,c_loc(str1),c_null_ptr)
       str1 = " " // c_null_char
       call IGFD_SetFileStyle(w%dptr,IGFD_FileStyleByTypeFile,c_null_ptr,ColorDialogFile,c_loc(str1),c_null_ptr)
       if (.not.present(purpose)) &
          call ferror('window_init','dialog requires a purpose',faterr)
    elseif (type == wintype_load_field) then
       ! dialog: load field window
       if (.not.present(isys)) &
          call ferror('window_init','load_field requires isys',faterr)
       w%lf = loadfield_state() ! the slot may carry a previous window's form
       w%lf%readvirtual = always_read_virtuals
    elseif (type == wintype_scfplot) then
       ! SCF plot window
       if (.not.present(isys)) &
          call ferror('window_init','scfplot requires isys',faterr)
    elseif (type == wintype_editrep) then
       ! edit representation window
       if (.not.present(isys)) &
          call ferror('window_init','editrep requires isys',faterr)
       if (.not.present(irep)) &
          call ferror('window_init','editrep requires irep',faterr)
       if (.not.present(idparent)) &
          call ferror('window_init','editrep requires idparent',faterr)
       ! only point at the object if the parent view has it; otherwise
       ! leave the pointer null and update_editrep closes the window
       nullify(w%rep)
       if (idparent >= 1 .and. idparent <= nwin) then
          if (associated(win(idparent)%sc)) then
             if (allocated(win(idparent)%sc%rep)) then
                if (irep >= 1 .and. irep <= size(win(idparent)%sc%rep,1)) &
                   w%rep => win(idparent)%sc%rep(irep)
             end if
          end if
       end if
       ! the export file: the image of the plot of a plane map, or the
       ! traced gradient paths
       w%okfile = okfile_default(isys,"structure","paths.txt")
       if (associated(w%rep)) then
          if (w%rep%type == reptype_slice) then
             w%okfile = okfile_default(isys,"map","png")
             w%okfile = w%okfile(1:len(w%okfile)-4) // "_plane.png"
          elseif (w%rep%type == reptype_kpath) then
             w%okfile = okfile_default(isys,"structure","kpath.txt")
          end if
       end if
       ! the plot of a plane map, and its table of values (closed to
       ! begin with)
       w%smap = slicemap_state()
       w%editrep_slicesec = iw_section()
       w%editrep_slicesec(slicesec_values)%open = .false.
    elseif (type == wintype_exportimage) then
       ! export image window
       if (.not.present(idparent)) &
          call ferror('window_init','exportimage requires idparent',faterr)
    elseif (type == wintype_saveas) then
       ! save structure as window
       if (.not.present(idparent)) &
          call ferror('window_init','saveas requires idparent',faterr)
       if (allocated(w%saveas_lastcontrol)) deallocate(w%saveas_lastcontrol)
       w%saveas_control_exists = .false.
    elseif (type == wintype_save_multiple) then
       ! save multiple structures window
       if (.not.present(idparent)) &
          call ferror('window_init','save_multiple requires idparent',faterr)
       w%sm = savemult_state() ! the slot may carry a previous window's list
       ! a collapsed window consumes firstpass without drawing its body, so
       ! these have to be usable before that block ever runs
       w%savemult_pattern = ""
       w%savemult_scope = 0
       w%savemult_format = 1
       w%savemult_exist = 0
       w%savemult_rk = 50._c_float
       w%savemult_nosym = .false.
       w%savemult_cartesian = .false.
       w%savemult_docell = .true.
       if (allocated(w%savemult_lastcheck)) deallocate(w%savemult_lastcheck)
       w%savemult_direxists = .false.
    elseif (type == wintype_extract) then
       ! extract cluster as molecule window
       if (.not.present(idparent)) &
          call ferror('window_init','extract requires idparent',faterr)
    elseif (type == wintype_rattle) then
       ! rattle structure window
       if (.not.present(idparent)) &
          call ferror('window_init','rattle requires idparent',faterr)
    elseif (type == wintype_voids) then
       ! crystal voids window
       if (.not.present(idparent)) &
          call ferror('window_init','voids requires idparent',faterr)
    elseif (type == wintype_kpoints) then
       ! k-point grid window
       if (.not.present(idparent)) &
          call ferror('window_init','kpoints requires idparent',faterr)
    elseif (type == wintype_compare) then
       ! compare structures window: the slot may carry the form and
       ! the results of a previous window
       w%cs = compare_state()
    elseif (type == wintype_powder) then
       ! powder diffraction window: the slot may carry the patterns of
       ! a previous window
       w%pw = powder_state()
    elseif (type == wintype_environ) then
       ! atomic environments window
       if (.not.present(idparent)) &
          call ferror('window_init','atomic environments requires idparent',faterr)
    elseif (type == wintype_cp) then
       ! critical points window
       if (.not.present(idparent)) &
          call ferror('window_init','critical points requires idparent',faterr)
    elseif (type == wintype_gpaths) then
       ! trace gradient paths window
       if (.not.present(idparent)) &
          call ferror('window_init','trace gradient paths requires idparent',faterr)
    elseif (type == wintype_point) then
       ! point properties window
       if (.not.present(idparent)) &
          call ferror('window_init','point properties requires idparent',faterr)
    elseif (type == wintype_line) then
       ! line profile window
       if (.not.present(idparent)) &
          call ferror('window_init','line profile requires idparent',faterr)
    elseif (type == wintype_cube) then
       ! cube window
       if (.not.present(idparent)) &
          call ferror('window_init','cube window requires idparent',faterr)
    elseif (type == wintype_nci) then
       ! NCI plot window
       if (.not.present(idparent)) &
          call ferror('window_init','nci window requires idparent',faterr)
    elseif (type == wintype_stm) then
       ! STM image window
       if (.not.present(idparent)) &
          call ferror('window_init','STM image window requires idparent',faterr)
    elseif (type == wintype_sigmahole) then
       ! sigma-holes window
       if (.not.present(idparent)) &
          call ferror('window_init','sigma-holes window requires idparent',faterr)
    elseif (type == wintype_atprop) then
       ! atomic properties window
       if (.not.present(idparent)) &
          call ferror('window_init','atomic properties window requires idparent',faterr)
    elseif (type == wintype_display) then
       ! selection window
       if (.not.present(idparent)) &
          call ferror('window_init','display requires idparent',faterr)
    elseif (type == wintype_vibrations) then
       ! vibrations window
       if (.not.present(idparent)) &
          call ferror('window_init','vibrations requires idparent',faterr)
    elseif (type == wintype_mo) then
       ! molecular orbitals window
       if (.not.present(idparent)) &
          call ferror('window_init','mo requires idparent',faterr)
    elseif (type == wintype_dynamics) then
       ! dynamics window
       if (.not.present(idparent)) &
          call ferror('window_init','dynamics requires idparent',faterr)
       w%isys = 0
    elseif (type == wintype_water_cluster) then
       ! water cluster demonstration window
       if (.not.present(idparent)) &
          call ferror('window_init','water_cluster requires idparent',faterr)
       w%isys = 0
       ! per-participant state: never inherit the previous player's name
       ! from a recycled window slot
       w%wc_name = ""
    elseif (type == wintype_melting) then
       ! metal melting demonstration window
       if (.not.present(idparent)) &
          call ferror('window_init','melting requires idparent',faterr)
       w%isys = 0
    elseif (type == wintype_builder) then
       ! builder window, tied to the parent view
       if (.not.present(idparent)) &
          call ferror('window_init','builder requires idparent',faterr)
    elseif (type == wintype_view) then
       ! view window
       if (.not.present(purpose)) &
          call ferror('window_init','view requires purpose',faterr)
       if (purpose == wpurp_view_main) then
          w%ismain = .true.
       elseif (purpose == wpurp_view_alternate) then
          w%ismain = .false.
          allocate(w%sc)
       else
          call ferror('window_init','unknown view purpose',faterr)
       end if
       call w%create_texture_view(initial_texture_side)
    elseif (type == wintype_geometry) then
       ! geometry window: anchored to the view whose system it edits
       if (.not.present(idparent)) &
          call ferror('window_init','geometry requires idparent',faterr)
    end if

  end subroutine window_init

  !> Release the caches this window can rebuild on demand, without
  !> otherwise changing what it shows. Used before the window stack is
  !> deep-copied to grow it, where carrying the caches along is pure
  !> cost.
  module subroutine window_drop_caches(w)
    class(window), intent(inout) :: w

    integer :: i

    if (w%type == wintype_mo) then
       ! the per-orbital sampling grids and the diagram's level list,
       ! both rebuilt on demand
       w%mo_cache = mo_cache_state()
       w%mo_diag = mo_diagram_state()
    elseif (w%type == wintype_voids) then
       ! the sampled promolecular density and the nearest-neighbor radii;
       ! the voids window notices they are gone (it asks allocated(), not a
       ! flag) and takes them again
       if (allocated(w%vd%iso_f)) deallocate(w%vd%iso_f)
       if (allocated(w%vd%iso_lbl)) deallocate(w%vd%iso_lbl)
       if (allocated(w%vd%pck_rnn2)) deallocate(w%vd%pck_rnn2)
    elseif (w%type == wintype_point) then
       ! the report at the point; without its key, it is calculated again
       if (allocated(w%pt%item)) deallocate(w%pt%item)
       w%pt%nitem = 0
       if (allocated(w%pt%key)) deallocate(w%pt%key)
    elseif (w%type == wintype_line) then
       ! the values of the curves and the line; without their keys,
       ! they are calculated again
       do i = 1, w%ln%ncurve
          if (allocated(w%ln%curve(i)%y)) deallocate(w%ln%curve(i)%y)
          if (allocated(w%ln%curve(i)%key)) deallocate(w%ln%curve(i)%key)
       end do
       if (allocated(w%ln%d)) deallocate(w%ln%d)
       w%ln%keysys = 0
    elseif (w%type == wintype_editrep) then
       ! the plot of a plane map: the contour lines and the labels;
       ! without their keys, they are made again (the texture is on
       ! the GPU)
       if (allocated(w%smap%cpos)) deallocate(w%smap%cpos)
       if (allocated(w%smap%cneg)) deallocate(w%smap%cneg)
       w%smap%gencont = 0
       if (allocated(w%smap%xmark)) deallocate(w%smap%xmark)
       if (allocated(w%smap%lmark)) deallocate(w%smap%lmark)
       if (allocated(w%smap%keymark)) deallocate(w%smap%keymark)
       w%smap%nmark = 0
    elseif (w%type == wintype_compare) then
       ! the curves of the pair in the plot, made again from the
       ! comparison (not the fit of a pair of molecules: it is small
       ! and can take long to make)
       if (allocated(w%cs%pc)) deallocate(w%cs%pc)
    elseif (w%type == wintype_powder) then
       ! the curves of the plot, made again from the reflections (not
       ! the reflections: they can take long to calculate)
       if (allocated(w%pw%pc)) deallocate(w%pw%pc)
    elseif (w%type == wintype_atprop) then
       ! the pairs shown by the table of overlap populations, in order
       if (allocated(w%ap%ovidx)) deallocate(w%ap%ovidx)
    end if

  end subroutine window_drop_caches

  !> Request a blocking job for window w: the main loop draws its
  !> overlay later in this frame (block_draw) and runs it after the
  !> frame (block_run). Returns false if another job was already
  !> requested in this frame.
  module function window_request_block(w) result(ok)
    use gui_main, only: pending_block_window
    class(window), intent(inout), target :: w
    logical :: ok

    ok = (pending_block_window == 0)
    if (ok) pending_block_window = w%id

  end function window_request_block

  !> Draw the overlay of the blocking job of window w, which the main
  !> loop runs after this frame (gui_main%pending_block_window).
  module subroutine window_block_draw(w)
    class(window), intent(inout), target :: w

    if (w%type == wintype_cp) then
       call w%block_cp()
    elseif (w%type == wintype_gpaths) then
       call w%block_gpaths()
    elseif (w%type == wintype_load_field .or. w%type == wintype_tree) then
       ! the tree loads fields from its menu (FFT, resample)
       call w%block_load_field()
    elseif (w%type == wintype_voids) then
       call w%block_voids()
    elseif (w%type == wintype_compare) then
       call w%block_compare()
    elseif (w%type == wintype_powder) then
       call w%block_powder()
    elseif (w%type == wintype_editrep) then
       call w%block_editrep()
    elseif (w%type == wintype_mo) then
       call w%block_mo()
    elseif (w%type == wintype_cube) then
       call w%block_cube()
    elseif (w%type == wintype_nci) then
       call w%block_nci()
    elseif (w%type == wintype_stm) then
       call w%block_stm()
    elseif (w%type == wintype_sigmahole) then
       call w%block_sigmahole()
    elseif (w%type == wintype_atprop) then
       call w%block_atprop()
    elseif (w%type == wintype_rattle) then
       call w%block_rattle()
    end if

  end subroutine window_block_draw

  !> Run the blocking job of window w (gui_main%pending_block_window),
  !> after the frame with its overlay.
  module subroutine window_block_run(w)
    class(window), intent(inout), target :: w

    if (w%type == wintype_cp) then
       call w%run_cp_pending()
    elseif (w%type == wintype_gpaths) then
       call w%run_gpaths()
    elseif (w%type == wintype_load_field .or. w%type == wintype_tree) then
       call w%run_load_field()
    elseif (w%type == wintype_voids) then
       call w%run_voids()
    elseif (w%type == wintype_compare) then
       call w%run_compare()
    elseif (w%type == wintype_powder) then
       call w%run_powder()
    elseif (w%type == wintype_editrep) then
       call w%run_editrep()
    elseif (w%type == wintype_mo) then
       call w%run_mo()
    elseif (w%type == wintype_cube) then
       call w%run_cube()
    elseif (w%type == wintype_nci) then
       call w%run_nci()
    elseif (w%type == wintype_stm) then
       call w%run_stm()
    elseif (w%type == wintype_sigmahole) then
       call w%run_sigmahole()
    elseif (w%type == wintype_atprop) then
       call w%run_atprop()
    elseif (w%type == wintype_rattle) then
       call w%run_rattle()
    end if

  end subroutine window_block_run

  !> End a window and deallocate the data.
  module subroutine window_end(w)
    use systems, only: ok_system, sysc, sys, sys_init, lastchange_geometry, remove_system
    use gui_main, only: settings_save
    use representations, only: reptype_kpath
    use interfaces_opengl3
    use tools_io, only: ferror, warning
    class(window), intent(inout), target :: w

    integer :: isysd, iv
    logical :: park
    character(len=:), allocatable :: errmsg

    ! window-specific destruction
    if (w%isinit) then
       if (w%type == wintype_dialog .and. c_associated(w%dptr)) then
          ! destroy the dialog
          call IGFD_Destroy(w%dptr)
          w%dptr = c_null_ptr
       elseif (w%type == wintype_view) then
          ! delete the texture and deallocate the scene if not the main view
          call w%delete_texture_view()
          ! the state of a closed NCI plot window of this view, if any
          call w%end_nci()
          w%nc = nci_state()
          if (.not.w%ismain) then
             if (associated(w%sc)) deallocate(w%sc)
             if (associated(w%scother)) then
                call w%scother%end()
                deallocate(w%scother)
             end if
          end if
       elseif (w%type == wintype_cp) then
          ! the CP under the mouse in its table is no longer highlighted
          call w%clear_cp_hover()
       elseif (w%type == wintype_compare) then
          ! the texture of the heat map
          call w%compare_free_texture()
       elseif (w%type == wintype_stm) then
          ! the texture of the image
          call w%plane_free_texture()
       elseif (w%type == wintype_editrep) then
          ! the texture of the plot of a plane map
          call w%plane_free_texture()
          ! the points selected and under the mouse in the table of a
          ! k-path editor are no longer highlighted, however the window
          ! was closed: the object is in the scene of the anchor view,
          ! or in the reciprocal-space scene the view has left (the
          ! system's, for the main view only: the objects of an
          ! alternate view made from it have the same uids)
          iv = w%anchor_view()
          if (iv > 0) then
             if (associated(win(iv)%sc)) call kpath_unselect(win(iv)%sc)
             if (associated(win(iv)%scother)) call kpath_unselect(win(iv)%scother)
             if (win(iv)%ismain .and. ok_system(w%isys,sys_init)) call kpath_unselect(sysc(w%isys)%sck)
          end if
       elseif (w%type == wintype_gpaths) then
          ! the seed CP under the mouse is no longer highlighted
          call w%clear_gpaths_hover()
       elseif (w%type == wintype_preferences) then
          ! save the preferences, however the window was closed
          call settings_save()
       elseif (w%type == wintype_vibrations) then
          ! reset the animation status of the parent
          isysd = w%anchor_view()
          if (isysd > 0) then
             if (associated(win(isysd)%sc)) then
                win(isysd)%sc%iqpt_selected = 0
                win(isysd)%sc%ifreq_selected = 0
                win(isysd)%sc%animation = 0
                win(isysd)%forcerender = .true.
             end if
          end if
       elseif (w%type == wintype_dynamics) then
          ! stop the dynamics run, rebuild the crystal, free the state
          isysd = w%isys
          if (ok_system(isysd,sys_init,uid=w%isys_uid)) then
             if (sysc(isysd)%md%ready) then
                ! the window is going away, so its errmsg cannot be shown:
                ! report a failed rebuild in the output console instead
                call sys(isysd)%c%rebuild_after_move(errmsg=errmsg)
                if (len_trim(errmsg) > 0) &
                   call ferror('window_end','could not rebuild the structure after the '//&
                   'dynamics run: '//trim(errmsg),warning)
                call sysc(isysd)%post_event(lastchange_geometry)
             end if
             sysc(isysd)%md_run = .false.
             call sysc(isysd)%md%free()
             iv = w%anchor_view()
             if (iv > 0) then
                if (associated(win(iv)%sc)) win(iv)%forcerender = .true.
             end if
          end if
       elseif (w%type == wintype_rattle) then
          if (allocated(w%rattle_esteamfile)) deallocate(w%rattle_esteamfile)
          ! a sampling run belongs to this window: closing it must
          ! stop the dynamics and put the sampled-from structure back
          if (w%rattle_running) then
             isysd = w%rattle_sys%get(sys_init)
             w%rattle_running = .false.
             if (isysd > 0) then
                call sysc(isysd)%md_reset()
                call sysc(isysd)%md_stop(errmsg)
                if (len_trim(errmsg) > 0) &
                   call ferror('window_end','could not rebuild the structure after the '//&
                   'sampling run: '//trim(errmsg),warning)
             end if
          end if
       elseif (w%type == wintype_water_cluster .or. w%type == wintype_melting) then
          ! the demos own the system they generate; remove it on close so it
          ! does not linger (remove_system stops and frees the run)
          if (w%demo_owns_system(sys_init)) call remove_system(w%isys)
       elseif (w%type == wintype_nci) then
          ! a window with a result leaves its state with its view, for
          ! the next NCI plot window of that view to continue with the
          ! plot; otherwise, drop the heap results and the labels on
          ! the isosurface object
          iv = w%anchor_view()
          park = (iv > 0) .and. associated(w%nc%res)
          if (park) park = win(iv)%isopen .and. w%nc%sys%is(win(iv)%isys,sys_init)
          if (park) then
             ! (no domain stays highlighted on the isosurface, and the
             ! field of the region between the fragments is made again)
             if (associated(win(iv)%sc)) then
                if (w%nc%isoref%ok(win(iv)%sc)) then
                   if (win(iv)%sc%rep(w%nc%isoref%id)%iso%ihighlight /= 0) then
                      win(iv)%sc%rep(w%nc%isoref%id)%iso%ihighlight = 0
                      win(iv)%sc%forcebuildlists = .true.
                   end if
                end if
             end if
             if (allocated(w%nc%region_g)) deallocate(w%nc%region_g)
             call win(iv)%end_nci()
             win(iv)%nc = w%nc
             win(iv)%nc%parked = .true.
             win(iv)%nc%picking = .false.
             win(iv)%nc%dragline = 0
             win(iv)%nc%hoverdom = 0
             win(iv)%nc%jsys = 0
             ! (the heap results now belong to the view)
             w%nc = nci_state()
          else
             call w%end_nci()
          end if
       elseif (w%type == wintype_builder) then
          ! release the mode or the pick forced on the parent view, if still active
          iv = w%anchor_view()
          if (iv > 0) call win(iv)%viewmode_release_forced(w%id)
          ! stop the edit session
          call w%edit_stop()
       elseif (w%type == wintype_geometry) then
          ! remove all highlights
          if (ok_system(w%isys,sys_init,uid=w%isys_uid)) &
             call sysc(w%isys)%highlight_clear(.false.)
       elseif (w%type == wintype_voids) then
          ! its isosurface object stays in the view, without the voids
          call w%end_voids()
       end if
    end if

    ! reset the scalar state
    w%firstpass = .true.
    w%isinit = .false.
    w%isopen = .false.
    w%id = -1
    w%idparent = 0
    w%itoken = 0
    w%isys = 0
    w%rref = rep_ref()
    w%ptr = c_null_ptr
    w%timelast_focused = 0d0
    w%lastselected = 0
    w%plotn = 0
    nullify(w%rep)
    w%viewmode = vm_navigate
    w%viewmode_transient = .false.
    w%geometry_expression_ok = .false.
    call w%geometry_addbond%clear()
    w%editrep_pick_item = 0
    w%editrep_pick_slot = 0
    w%annot = annot_state()
    w%editrep_focustext = -1
    w%oe = objedit_state()
    w%editrep_isopick = -1
    w%editrep_isoline = 0
    call w%editrep_pick%clear()
    w%wc_started = .false.
    w%builder_tool = it_none
    w%builder_vm = 0
    w%builder_sys = sys_ref()
    call w%builder_bond%clear()
    ! (edit-session markers are cleared by the edit_stop call above, and
    ! the session payload is re-seeded by the start routines)
    w%edit_pending = .false.
    w%edit_time = 0d0

    ! Release every allocatable this window can be holding. A closed
    ! window keeps its slot until the slot is reused, so anything left
    ! allocated here stays in memory for the rest of the session; some
    ! of it is large (the MO sampling grids, the rattle snapshots, the
    ! symmetry tables). The name is kept as an empty C string because
    ! its address is taken with c_loc.
    w%name = "" // c_null_char
    if (allocated(w%errmsg)) deallocate(w%errmsg)
    if (allocated(w%okmsg)) deallocate(w%okmsg)
    if (allocated(w%iord)) deallocate(w%iord)
    if (allocated(w%tabselected)) deallocate(w%tabselected)
    if (allocated(w%dialog_filter)) deallocate(w%dialog_filter)
    if (allocated(w%dialog_title)) deallocate(w%dialog_title)
    if (allocated(w%oktext)) deallocate(w%oktext)
    if (allocated(w%okfile)) deallocate(w%okfile)
    if (allocated(w%okfilter)) deallocate(w%okfilter)
    if (allocated(w%okfile_lastcheck)) deallocate(w%okfile_lastcheck)
    if (allocated(w%plotx)) deallocate(w%plotx)
    if (allocated(w%ploty)) deallocate(w%ploty)
    if (allocated(w%saveas_lastcontrol)) deallocate(w%saveas_lastcontrol)
    if (allocated(w%savemult_pattern)) deallocate(w%savemult_pattern)
    if (allocated(w%savemult_lastcheck)) deallocate(w%savemult_lastcheck)
    if (allocated(w%rattle_seed)) deallocate(w%rattle_seed)
    if (allocated(w%builder_frag_name)) deallocate(w%builder_frag_name)
    if (allocated(w%builder_frag_z)) deallocate(w%builder_frag_z)
    if (allocated(w%builder_frag_x)) deallocate(w%builder_frag_x)
    if (allocated(w%edit_frag)) deallocate(w%edit_frag)
    if (allocated(w%edit_fraglv)) deallocate(w%edit_fraglv)
    if (allocated(w%geometry_expression)) deallocate(w%geometry_expression)
    if (allocated(w%geometry_expr_error)) deallocate(w%geometry_expr_error)
    if (allocated(w%geometry_sym_ops)) deallocate(w%geometry_sym_ops)
    if (allocated(w%geometry_sym_hm)) deallocate(w%geometry_sym_hm)
    if (allocated(w%geometry_sym_axes)) deallocate(w%geometry_sym_axes)
    if (allocated(w%geometry_sym_sel)) deallocate(w%geometry_sym_sel)
    if (allocated(w%geometry_spcsel)) deallocate(w%geometry_spcsel)
    if (allocated(w%geometry_sym_analyze_eps)) deallocate(w%geometry_sym_analyze_eps)
    if (allocated(w%geometry_sym_analyze_sym)) deallocate(w%geometry_sym_analyze_sym)
    if (allocated(w%geometry_sym_analyze_num)) deallocate(w%geometry_sym_analyze_num)
    if (allocated(w%wc_name)) deallocate(w%wc_name)

    ! The components that are derived types with allocatables of their
    ! own: assigning the default value deallocates everything inside
    ! them (the MO grids, the file list, the level diagram, the pick
    ! prompt strings).
    w%vmdata = viewmode_data() ! drops the stale forced-mode owner and pick data
    w%lf = loadfield_state()
    w%sm = savemult_state()
    w%mo_cache = mo_cache_state()
    w%mo_diag = mo_diagram_state()
    w%vd = voids_state() ! the sampled grid and its labels, one per point of it
    w%cs = compare_state() ! the comparison, with the patterns of the structures
    w%pw = powder_state() ! the patterns, with their reflections
    w%stm = stm_state() ! the image
    w%sh = sigmahole_state() ! the results
    w%ap = atprop_state() ! the files of the recipe
    w%cp = cp_state() ! the seed list and the pending job
    w%env = environ_state() ! the neighbour lists
    w%mt = melting_state() ! the per-atom order and the history of the run
    w%geometry_cell = cellform_state() ! the supercell search results

    ! the side-pane callback data lives on the heap (see the type
    ! declaration); the dialog that was given its address is destroyed
    ! above, so it can go now
    if (associated(w%dialog_data)) deallocate(w%dialog_data)

  contains
    !> Unselect the point of the k-path this editor works on, if it
    !> is an object of scene sc and has one selected or under the
    !> mouse.
    subroutine kpath_unselect(sc)
      type(scene), intent(inout) :: sc

      integer :: id

      id = w%rref%get(sc)
      if (id == 0) return
      if (sc%rep(id)%type /= reptype_kpath) return
      if (sc%rep(id)%kpath%isel == 0 .and. sc%rep(id)%kpath%ihover == 0) return
      sc%rep(id)%kpath%isel = 0
      sc%rep(id)%kpath%ihover = 0
      sc%forcebuildlists = .true.

    end subroutine kpath_unselect

  end subroutine window_end

  !> Draw the energy-backend combo for system isys.
  module subroutine draw_ff_backend_combo(isys,strid,nchars,sameline)
    use systems, only: sys, sysc
    use energy, only: ff_list, ff_backend_applicable, ff_backend_label, ff_backend_default
    use utils, only: iw_combo_simple, iw_calcwidth
    integer, intent(in) :: isys, nchars
    character(len=*), intent(in) :: strid
    logical, intent(in), optional :: sameline

    integer :: i, nback, icombo, backids(size(ff_list))
    character(len=:), allocatable :: str

    ! resolve the automatic default and inapplicable backends
    if (sysc(isys)%md_backend < 0 .or.&
       .not.ff_backend_applicable(sysc(isys)%md_backend,sys(isys)%c)) &
       sysc(isys)%md_backend = ff_backend_default(sys(isys)%c)

    ! build the list of applicable backends
    str = ""
    nback = 0
    do i = 1, size(ff_list)
       if (.not.ff_backend_applicable(ff_list(i),sys(isys)%c)) cycle
       nback = nback + 1
       backids(nback) = ff_list(i)
       str = str // trim(ff_backend_label(ff_list(i))) // c_null_char
    end do

    ! translate the stored backend id to its position in the filtered list
    icombo = 0
    do i = 1, nback
       if (backids(i) == sysc(isys)%md_backend) icombo = i - 1
    end do
    call igPushItemWidth(iw_calcwidth(nchars,1))
    call iw_combo_simple(strid,str,icombo,sameline=sameline)
    call igPopItemWidth()

    ! persist the selection
    sysc(isys)%md_backend = backids(icombo+1)

  end subroutine draw_ff_backend_combo

  !> Draw the EAM potential picker for system isys: a combo with the
  !> catalogue potentials that cover the system (catalogue order, the
  !> first is the default) and a Browse button for a potential file of
  !> the user's own, which is then listed first. Meant to follow the
  !> backend combo when the backend is ff_eam. w is the window drawing
  !> it, to which the file dialog reports back. The combo sizes itself
  !> to the longest name (iw_combo_simple).
  module subroutine draw_ff_eam_potential(w,isys,strid,sameline)
    use systems, only: sys, sysc
    use energy, only: eam_catalog_list
    use utils, only: iw_combo_simple, iw_button, iw_tooltip, file_name_base
    use types, only: vstring
    class(window), intent(inout) :: w
    integer, intent(in) :: isys
    character(len=*), intent(in) :: strid
    logical, intent(in), optional :: sameline

    integer :: i, n, ncat, icombo, idum
    type(vstring), allocatable :: names(:), paths(:), opt(:)
    logical, allocatable :: covers(:)
    character(len=:), allocatable :: str
    logical :: changed
    logical, save :: ttshown = .false.

    ! a file chosen in the Browse dialog
    if (w%okfile_set .and. w%itoken == itoken_eamfile) then
       sysc(isys)%md_eamfile = w%okfile
       w%okfile_set = .false.
    end if
    call sysc(isys)%md_resolve_eamfile()

    ! the options: the covering catalogue entries, preceded by the
    ! selected file when it is not one of them (a file of the user's own)
    call eam_catalog_list(sys(isys)%c,ncat,names,paths,covers)
    allocate(opt(ncat+1))
    n = 0
    icombo = -1
    str = ""
    do i = 1, ncat
       if (.not.covers(i)) cycle
       n = n + 1
       opt(n)%s = paths(i)%s
       str = str // trim(names(i)%s) // c_null_char
       if (paths(i)%s == sysc(isys)%md_eamfile) icombo = n - 1
    end do
    if (icombo < 0 .and. len_trim(sysc(isys)%md_eamfile) > 0) then
       opt(2:n+1) = opt(1:n)
       opt(1)%s = sysc(isys)%md_eamfile
       n = n + 1
       str = file_name_base(sysc(isys)%md_eamfile) // " (file)" // c_null_char // str
       icombo = 0
    end if
    icombo = max(icombo,0)

    call iw_combo_simple(strid,str,icombo,sameline=sameline,changed=changed)
    call iw_tooltip("Tabulated EAM potential for this system. The list has the shipped&
       & potentials that cover all its elements, the first being the default; Browse&
       & to use a setfl (.eam.alloy) or eam/fs (.eam.fs) file of your own.",ttshown)
    if (changed .and. n > 0) sysc(isys)%md_eamfile = opt(icombo+1)%s

    ! browse for a file
    if (iw_button("Browse...##eambrowse" // strid,sameline=.true.)) then
       idum = stack_create_window(wintype_dialog,.true.,wpurp_dialog_openonefilemodal,&
          idparent=w%id,itoken=itoken_eamfile,&
          dialog_filter="EAM potential (eam.alloy eam.fs){.alloy,.fs}")
    end if
    call iw_tooltip("Choose an EAM potential file (setfl .eam.alloy or eam/fs .eam.fs)",ttshown)

  end subroutine draw_ff_eam_potential


  !> Return true if the root of this window is focused
  module function window_focused(w)
    use gui_main, only: g
    class(window), intent(inout) :: w
    logical :: window_focused

    type(ImGuiWindow), pointer :: wptr, navwin, navwinroot

    window_focused = .false.
    if (.not.c_associated(w%ptr).or..not.c_associated(g%NavWindow)) return
    call c_f_pointer(w%ptr,wptr)
    call c_f_pointer(g%NavWindow,navwin)
    if (.not.c_associated(navwin%RootWindow)) return
    call c_f_pointer(navwin%RootWindow,navwinroot)
    window_focused = associated(wptr,navwinroot)

  end function window_focused

  !> Index in of the live view window this window is anchored to,
  !> taken from w%idparent, or zero if the anchor is gone or was never
  !> a view window.
  !> Index in win(:) of the window that created this one, or zero if
  !> that window is gone. The slot index alone is not enough: an ended
  !> window's slot is handed to the next window created, so the
  !> parent's uid, recorded at creation, has to match as well.
  module function window_parent(w) result(ip)
    class(window), intent(in) :: w
    integer :: ip

    ip = 0
    if (w%idparent < 1 .or. w%idparent > nwin) return
    if (.not.win(w%idparent)%isinit) return
    if (win(w%idparent)%uid /= w%idparent_uid) return
    ip = w%idparent

  end function window_parent

  !> Index in win(:) of the view window this window is anchored to, or
  !> zero if the anchor is gone or is no longer a view.
  module function window_anchor_view(w) result(iview)
    class(window), intent(in) :: w
    integer :: iview

    iview = w%parent()
    if (iview == 0) return
    if (win(iview)%type /= wintype_view) iview = 0

  end function window_anchor_view

  !> Resolve this window's anchor: the view window it is bound to
  !> (w%idparent) and the system that view is currently
  !> showing. Returns .false. if the anchor is gone or is no longer a
  !> view window, in which case the caller should close
  !> itself. changed is .true. on the frame the anchor view switched
  !> to a different system, so that the caller can drop the state it
  !> had cached for the previous one; it also covers a window that was
  !> raised onto a different view by stack_create_window. The resolved
  !> system is cached in w%isys.
  module function window_anchor(w,iview,isys,changed) result(ok)
    use systems, only: sysc, nsys
    class(window), intent(inout) :: w
    integer, intent(out) :: iview
    integer, intent(out) :: isys
    logical, intent(out) :: changed
    logical :: ok

    iview = w%anchor_view()
    ok = (iview > 0)
    isys = 0
    changed = .false.
    if (.not.ok) return

    isys = win(iview)%isys
    changed = (isys /= w%isys)
    if (isys >= 1 .and. isys <= nsys) then
       ! another system loaded into the same slot is a change too (not
       ! on the first call, which only records the system)
       if (w%isys_uid /= 0) changed = changed .or. (sysc(isys)%uid /= w%isys_uid)
       w%isys_uid = sysc(isys)%uid
    end if
    w%isys = isys

  end function window_anchor

  !> Point this window's anchor view at system isys. Does nothing if
  !> the anchor is gone.
  module subroutine window_retarget(w,isys)
    class(window), intent(inout) :: w
    integer, intent(in) :: isys

    integer :: iview

    iview = w%anchor_view()
    if (iview > 0) &
       call win(iview)%select_view(isys)

  end subroutine window_retarget

  !> Draw an ImGui window.
  module subroutine window_draw(w)
    use gui_main, only: fontsize, g, mainvwp, multi_viewports
    use interfaces_glfw, only: glfwGetTime
    use utils, only: iw_text, get_nice_next_window_pos, iw_calcwidth, iw_bottom_skip,&
       iw_capturing, iw_capture_abort, file_name_root, iw_bottomrow_begin, iw_bottomrow_end,&
       iw_bottomrow_height, iw_bottomrow_ypos, iw_bottomrow_xpos, iw_button, iw_tooltip
    use systems, only: sysc, ok_system, sys_init
    use tools_io, only: string, ferror, faterr
    use param, only: dirsep, newline
    use representations, only: iso_region_cell, reptype_slice
    use citations, only: cite_bibtex
    class(window), intent(inout), target :: w

    integer :: idp ! the window that opened this dialog, if still there

    integer :: i
    integer, allocatable :: icite(:)
    real(c_float) :: wneed
    character(kind=c_char,len=:), allocatable, target :: str1, str2, str3
    character(len=:), allocatable :: str4
    integer(c_int) :: dflags, nfilemax
    real(c_float) :: panewidth, hneed
    type(ImVec2) :: inisize, pos, pivot, szmin, szmax, szgrow, szwant, monpos, monsiz
    logical :: ownmon
    type(ImGuiWindow), pointer :: wptr

    logical, save :: ttshown = .false. ! tooltip flag

    if (.not.w%isinit) return
    if (.not.w%isopen.and..not.w%permanent) then
       ! the window may have been closed in imgui (x button)
       call w%end()
       return
    end if

    ! record the last time this window was focused (close-dialog bind)
    if (w%focused()) w%timelast_focused = glfwGetTime()

    ! First pass on creation: assign ID, name, and flags
    if (w%id < 0) then
       w%firstpass = .true.
       w%id = abs(w%id)
       w%pos = 0._c_float
       w%isdocked = .false.
       if (w%type == wintype_tree) then
          call init_window("Tree")
       elseif (w%type == wintype_view) then
          if (w%ismain) then
             call init_window("Main View")
          else
             call init_window("Alternate View",90,30)
             call get_nice_next_window_pos(pos)
             pivot%x = 0._c_float
             pivot%y = 0._c_float
             call igSetNextWindowPos(pos,ImGuiCond_None,pivot)
          end if
       elseif (w%type == wintype_console_input) then
          call init_window("Input")
       elseif (w%type == wintype_console_output) then
          call init_window("Output")
       elseif (w%type == wintype_about) then
          call init_window("About",72)
       elseif (w%type == wintype_help) then
          call init_window("Help",92,34)
       elseif (w%type == wintype_dialog) then
          w%dialog_data%dptr = w%dptr
          w%dialog_data%purpose = w%purpose
          ! the file dialog's own flags, for opening it (w%flags are the
          ! ImGui window flags IGFD_DisplayDialog draws it with)
          if (w%dialog_data%showhidden) then
             dflags = ImGuiFileDialogFlags_None
          else
             dflags = ImGuiFileDialogFlags_DontShowHiddenFiles
          end if
          str2 = "" // c_null_char ! default path
          inisize%x = 90 * fontsize%x
          inisize%y = 30 * fontsize%y
          call clamp_to_display(inisize)
          call igSetNextWindowSize(inisize,ImGuiCond_FirstUseEver)
          ! a file dialog is the widest window in the GUI: center it, or the
          ! cascade offset pushes its side pane past the edge of the display
          pos%x = mainvwp%Pos%x + max(0.5_c_float * (mainvwp%Size%x - inisize%x),0._c_float)
          pos%y = mainvwp%Pos%y + max(0.5_c_float * (mainvwp%Size%y - inisize%y),0._c_float)
          pivot%x = 0._c_float
          pivot%y = 0._c_float
          call igSetNextWindowPos(pos,ImGuiCond_FirstUseEver,pivot)

          ! width of the dialog side pane: wide enough for its longest
          ! option label at the current font size, so that raising the UI
          ! scale does not clip the pane contents
          panewidth = max(280._c_float,iw_calcwidth(28,0,1))

          str1 = "All files (*.*){*.*}" // c_null_char
          if (w%purpose == wpurp_dialog_openfiles) then
             ! open dialog
             w%name = "Open File(s)##" // string(w%id) // "_" // string(w%type) // "_" // string(w%purpose)  // c_null_char
             call IGFD_OpenPaneDialog2(w%dptr,c_loc(w%name),c_loc(w%name),c_loc(dialogstr_openfiles),c_loc(str2),&
                c_funloc(dialog_user_callback),panewidth,0_c_int,c_loc(w%dialog_data),dflags)
          elseif (w%purpose == wpurp_dialog_savelogfile) then
             w%name = "Save Log File##" // string(w%id) // "_" // string(w%type) // "_" // string(w%purpose)  // c_null_char
             str2 = "file.log" // c_null_char
             str3 = "./" // c_null_char
             call IGFD_OpenPaneDialog(w%dptr,c_loc(w%name),c_loc(w%name),c_loc(str1),c_loc(str3),c_loc(str2),&
                c_funloc(dialog_user_callback),panewidth,1_c_int,c_loc(w%dialog_data),dflags)
          elseif (w%purpose == wpurp_dialog_openlibraryfile) then
             w%name = "Open Library File##" // string(w%id) // "_" // string(w%type) // "_" // string(w%purpose)  // c_null_char
             call IGFD_OpenPaneDialog2(w%dptr,c_loc(w%name),c_loc(w%name),c_loc(str1),c_loc(str2),&
                c_funloc(dialog_user_callback),panewidth,1_c_int,c_loc(w%dialog_data),dflags)
          elseif (w%purpose == wpurp_dialog_openfieldfile) then
             w%name = "Open Field File(s)##" // string(w%id) // "_" // string(w%type) // "_" // string(w%purpose)  // c_null_char
             call IGFD_OpenPaneDialog2(w%dptr,c_loc(w%name),c_loc(w%name),c_loc(dialogstr_openfieldfile),&
                c_loc(str2),c_funloc(dialog_user_callback),panewidth,1_c_int,c_loc(w%dialog_data),dflags)
          elseif (w%purpose == wpurp_dialog_openfieldfiles) then
             ! (any number of files, one field of system w%isys from each)
             if (ok_system(w%isys,sys_init)) w%isys_uid = sysc(w%isys)%uid
             w%name = "Load Fields from Files##" // string(w%id) // "_" // string(w%type) // "_" // string(w%purpose)  // c_null_char
             call IGFD_OpenPaneDialog2(w%dptr,c_loc(w%name),c_loc(w%name),c_loc(dialogstr_openfieldfile),&
                c_loc(str2),c_funloc(dialog_user_callback),panewidth,0_c_int,c_loc(w%dialog_data),dflags)
          elseif (w%purpose == wpurp_dialog_openvibfile) then
             w%name = "Open Vibration Data File(s)##" // string(w%id) // "_" // string(w%type) // "_" // string(w%purpose)  // c_null_char
             call IGFD_OpenPaneDialog2(w%dptr,c_loc(w%name),c_loc(w%name),c_loc(dialogstr_openvibfile),&
                c_loc(str2),c_funloc(dialog_user_callback),panewidth,0_c_int,c_loc(w%dialog_data),dflags)
          elseif (w%purpose == wpurp_dialog_openonefilemodal) then
             ! (one file, or any number of them if the caller asked)
             str4 = "Open File"
             nfilemax = 1_c_int
             if (w%dialog_multi) then
                str4 = "Open File(s)"
                nfilemax = 0_c_int
             end if
             w%name = str4 // "##" // string(w%id) // "_" // string(w%type) // "_" // string(w%purpose)  // c_null_char
             if (allocated(w%dialog_filter)) &
                str1 = w%dialog_filter // ",All files (*.*){*.*}" // c_null_char
             call IGFD_OpenPaneDialog2(w%dptr,c_loc(w%name),c_loc(w%name),c_loc(str1),c_loc(str2),&
                c_funloc(dialog_user_callback),panewidth,nfilemax,c_loc(w%dialog_data),dflags)
          elseif (w%purpose == wpurp_dialog_saveimagefile) then
             w%name = "Save Image File##" // string(w%id) // "_" // string(w%type) // "_" // string(w%purpose) // c_null_char
             str1 = "PNG (*.png) {.png},BMP (*.bmp) {.bmp},TGA (*.tga) {.tga},JPEG (*.jpg) {.jpg}"// c_null_char
             call dialog_initial_file(w%parent(),"image.png",str2,str3)
             call IGFD_OpenPaneDialog(w%dptr,c_loc(w%name),c_loc(w%name),c_loc(str1),c_loc(str3),c_loc(str2),&
                c_funloc(dialog_user_callback),panewidth,1_c_int,c_loc(w%dialog_data),dflags)
          elseif (w%purpose == wpurp_dialog_savefile .or. w%purpose == wpurp_dialog_savecpfile) then
             if (w%purpose == wpurp_dialog_savefile) then
                w%name = "Save Structure File##" // string(w%id) // "_" // string(w%type) // "_" // string(w%purpose) // c_null_char
                str1 = "&
                   &FHIaims input (*.in) {.in},&
                   &CIF (*.cif) {.cif},&
                   &Quantum ESPRESSO input (*.pwi) {.pwi},&
                   &VASP (*.POSCAR) {.POSCAR},&
                   &CASTEP cell (*.cell) {.cell},&
                   &SHELX res (*.res) {.res},&
                   &CRYSTAL input (*.d12) {.d12},&
                   &abinit input (*.abin) {.abin},&
                   &elk GEOMETRY.OUT (*.elk) {.elk},&
                   &Gaussian input (*.gjf) {.gjf},&
                   &Gaussian input, periodic (*.gau) {.gau},&
                   &xyz (*.xyz) {.xyz},&
                   &CML (*.cml) {.cml},&
                   &critic2 input (*.cri) {.cri},&
                   &escher/octave (*.m) {.m},&
                   &dcp database (*.db) {.db},&
                   &GULP input (*.gin) {.gin},&
                   &LAMMPS data (*.lammps) {.lammps},&
                   &SIESTA fdf (*.fdf) {.fdf},&
                   &SIESTA STRUCT_IN (*.struct_in) {.struct_in},&
                   &DFTB+ hsd (*.hsd) {.hsd},&
                   &DFTB+ gen (*.gen) {.gen},&
                   &pyscf script (*.pyscf) {.pyscf},&
                   &TINKER frac (*.frac) {.frac},&
                   &tessel (*.tess) {.tess},&
                   &pdb (*.pdb) {.pdb},&
                   &Wavefront obj (*.obj) {.obj},&
                   &PLY (*.ply) {.ply},&
                   &OFF (*.off) {.off},&
                   &All files (*.*){*.*}"// c_null_char
                call dialog_initial_file(w%parent(),"structure.in",str2,str3)
             else
                w%name = "Export Critical Points##" // string(w%id) // "_" // string(w%type) // "_" // string(w%purpose) // c_null_char
                str1 = "&
                   &CIF (*.cif) {.cif},&
                   &xyz (*.xyz) {.xyz},&
                   &JSON (*.json) {.json},&
                   &VMD script (*.vmd) {.vmd},&
                   &critic2 input (*.cri) {.cri},&
                   &CML (*.cml) {.cml},&
                   &Quantum ESPRESSO input (*.pwi) {.pwi},&
                   &VASP (*.POSCAR) {.POSCAR},&
                   &Wavefront obj (*.obj) {.obj},&
                   &All files (*.*){*.*}"// c_null_char
                call dialog_initial_file(w%parent(),"cps.cif",str2,str3)
             end if
             call IGFD_OpenPaneDialog(w%dptr,c_loc(w%name),c_loc(w%name),c_loc(str1),c_loc(str3),c_loc(str2),&
                c_funloc(dialog_user_callback),panewidth,1_c_int,c_loc(w%dialog_data),&
                ior(dflags,ImGuiFileDialogFlags_ConfirmOverwrite))
          elseif (w%purpose == wpurp_dialog_savetextfile) then
             ! a text file that the parent window writes (gradient
             ! paths, k-path, radial distribution, powder pattern): the
             ! caller gives the title and the filters, and sets the
             ! parent's oktext to the file the dialog starts at; the
             ! filter chosen sets the extension
             str4 = "Save Text File"
             if (allocated(w%dialog_title)) str4 = w%dialog_title
             w%name = str4 // "##" // string(w%id) // "_" // string(w%type) // "_" // string(w%purpose) // c_null_char
             if (allocated(w%dialog_filter)) &
                str1 = w%dialog_filter // ",All files (*.*){*.*}" // c_null_char
             idp = w%parent()
             str4 = ""
             if (idp > 0) then
                if (allocated(win(idp)%oktext)) str4 = win(idp)%oktext
             end if
             call dialog_initial_file(idp,"file.txt",str2,str3,ref=str4)
             call IGFD_OpenDialog(w%dptr,c_loc(w%name),c_loc(w%name),c_loc(str1),c_loc(str3),c_loc(str2),&
                1_c_int,c_null_ptr,ior(ior(dflags,ImGuiFileDialogFlags_ConfirmOverwrite),&
                ImGuiFileDialogFlags_SyncFilterExtension))
          elseif (w%purpose == wpurp_dialog_savemapfile) then
             ! a plot (a plane map, the plot of the NCI plot window,
             ! the radial distribution of the atomic environments
             ! window or the image of the STM image window), as shown
             ! in its window, as a PNG image; the pane has its scale
             w%name = "Export to Image##" // string(w%id) // "_" // string(w%type) // "_" // string(w%purpose) // c_null_char
             str1 = "PNG (*.png) {.png}" // c_null_char
             idp = w%parent()
             if (idp > 0) then
                w%dialog_data%imgscale = win(idp)%smap%imgscale
                w%dialog_data%szmap = win(idp)%smap%szmap
                ! (the plot of the NCI plot window has its own file)
                if (win(idp)%type == wintype_nci .and. allocated(win(idp)%nc%pngfile)) str4 = win(idp)%nc%pngfile
                ! (and so does the image of the STM image window)
                if (win(idp)%type == wintype_stm .and. allocated(win(idp)%stm%pngfile)) str4 = win(idp)%stm%pngfile
             end if
             if (allocated(str4)) then
                call dialog_initial_file(idp,"plot.png",str2,str3,ref=str4)
             else
                call dialog_initial_file(idp,"map_plane.png",str2,str3)
             end if
             call IGFD_OpenPaneDialog(w%dptr,c_loc(w%name),c_loc(w%name),c_loc(str1),c_loc(str3),c_loc(str2),&
                c_funloc(dialog_user_callback),panewidth,1_c_int,c_loc(w%dialog_data),&
                ior(dflags,ImGuiFileDialogFlags_ConfirmOverwrite))
          elseif (w%purpose == wpurp_dialog_savegridfile) then
             ! the grid of the cube window; the XSF and VASP formats only
             ! for grids on the whole cell; the format follows the
             ! extension of the name, and a chosen format sets it
             w%name = "Write Grid File##" // string(w%id) // "_" // string(w%type) // "_" // string(w%purpose) // c_null_char
             str1 = "Gaussian cube (*.cube) {.cube},Binary cube (*.bincube) {.bincube}"
             idp = w%parent()
             if (idp > 0) then
                if (win(idp)%cu%iregion == region_native .or. win(idp)%cu%iregion == iso_region_cell) &
                   str1 = str1 // ",XSF (*.xsf) {.xsf},VASP CHGCAR (*.CHGCAR) {.CHGCAR},&
                   &VASP ELFCAR (*.ELFCAR) {.ELFCAR}"
             end if
             str1 = str1 // c_null_char
             call dialog_initial_file(idp,"grid.cube",str2,str3)
             call IGFD_OpenDialog(w%dptr,c_loc(w%name),c_loc(w%name),c_loc(str1),c_loc(str3),c_loc(str2),&
                1_c_int,c_null_ptr,ior(ior(dflags,ImGuiFileDialogFlags_ConfirmOverwrite),&
                ImGuiFileDialogFlags_SyncFilterExtension))
          elseif (w%purpose == wpurp_dialog_savestmfiles) then
             ! the files of the STM image window: the data file, and
             ! the gnuplot script with the same name and its extension
             w%name = "Write STM Files##" // string(w%id) // "_" // string(w%type) // "_" // string(w%purpose) // c_null_char
             str1 = "STM image data (*.dat) {.dat}" // c_null_char
             idp = w%parent()
             call dialog_initial_file(idp,"stm.dat",str2,str3)
             call IGFD_OpenDialog(w%dptr,c_loc(w%name),c_loc(w%name),c_loc(str1),c_loc(str3),c_loc(str2),&
                1_c_int,c_null_ptr,ior(dflags,ImGuiFileDialogFlags_ConfirmOverwrite))
          elseif (w%purpose == wpurp_dialog_savencifiles) then
             ! the files of the NCI plot window: the root of their names
             ! is the chosen name without its extension
             w%name = "Write NCI Files##" // string(w%id) // "_" // string(w%type) // "_" // string(w%purpose) // c_null_char
             str1 = "NCI plot data (*.dat) {.dat}" // c_null_char
             idp = w%parent()
             call dialog_initial_file(idp,"nci.dat",str2,str3)
             call IGFD_OpenDialog(w%dptr,c_loc(w%name),c_loc(w%name),c_loc(str1),c_loc(str3),c_loc(str2),&
                1_c_int,c_null_ptr,ior(dflags,ImGuiFileDialogFlags_ConfirmOverwrite))
          elseif (w%purpose == wpurp_dialog_savetablefile) then
             ! a table of the parent window, as text: to the file its
             ! tables were last written to, or table.txt next to its
             ! okfile
             w%name = "Write Table to Text File##" // string(w%id) // "_" // string(w%type) // "_" // string(w%purpose) // c_null_char
             str1 = "Text (*.txt) {.txt},All files (*.*){*.*}" // c_null_char
             idp = w%parent()
             str4 = "table.txt"
             if (idp > 0) then
                if (allocated(win(idp)%tw%file)) then
                   str4 = win(idp)%tw%file
                elseif (allocated(win(idp)%okfile)) then
                   str4 = win(idp)%okfile(1:index(win(idp)%okfile,dirsep,back=.true.)) // "table.txt"
                end if
             end if
             call dialog_initial_file(idp,"table.txt",str2,str3,ref=str4)
             call IGFD_OpenDialog(w%dptr,c_loc(w%name),c_loc(w%name),c_loc(str1),c_loc(str3),c_loc(str2),&
                1_c_int,c_null_ptr,ior(dflags,ImGuiFileDialogFlags_ConfirmOverwrite))
          elseif (w%purpose == wpurp_dialog_savescenefile .or. w%purpose == wpurp_dialog_saveobjfile) then
             ! the scene (or 3D model) of system w%isys: next to the file
             ! it came from, with its name and the scene (obj) extension
             if (w%purpose == wpurp_dialog_savescenefile) then
                w%name = "Save Scene"
                str1 = "critic2 scene (*.scene) {.scene},All files (*.*){*.*}" // c_null_char
                str4 = ".scene"
             else
                w%name = "Export to 3D Model"
                str1 = "Wavefront obj (*.obj) {.obj},All files (*.*){*.*}" // c_null_char
                str4 = ".obj"
             end if
             w%name = w%name // "##" // string(w%id) // "_" // string(w%type) // "_" // string(w%purpose) // c_null_char
             if (ok_system(w%isys,sys_init)) then
                w%isys_uid = sysc(w%isys)%uid
                call dialog_initial_file(0,"system" // str4,str2,str3,&
                   ref=file_name_root(sysc(w%isys)%fullname) // str4)
             else
                call dialog_initial_file(0,"system" // str4,str2,str3)
             end if
             call IGFD_OpenDialog(w%dptr,c_loc(w%name),c_loc(w%name),c_loc(str1),c_loc(str3),c_loc(str2),&
                1_c_int,c_null_ptr,ior(dflags,ImGuiFileDialogFlags_ConfirmOverwrite))
          elseif (w%purpose == wpurp_dialog_selectdir) then
             w%name = "Select Directory##" // string(w%id) // "_" // string(w%type) // "_" // string(w%purpose) // c_null_char
             str2 = "" // c_null_char
             str3 = "./" // c_null_char
             idp = w%parent()
       if (idp > 0) then
                if (allocated(win(idp)%okfile)) then
                   if (len_trim(win(idp)%okfile) > 0) &
                      str3 = trim(win(idp)%okfile) // c_null_char
                end if
             end if
             ! a null filter list puts the dialog in directory-selection mode
             call IGFD_OpenPaneDialog(w%dptr,c_loc(w%name),c_loc(w%name),c_null_ptr,c_loc(str3),c_loc(str2),&
                c_funloc(dialog_user_callback),panewidth,1_c_int,c_loc(w%dialog_data),dflags)
          else
             call ferror('window_draw','unknown dialog purpose: ' // string(w%purpose),faterr)
          end if
       elseif (w%type == wintype_new_struct) then
          call init_window("New Structure",72,34)
       elseif (w%type == wintype_new_struct_library) then
          call init_window("New Structure from Library",90,30)
       elseif (w%type == wintype_load_field) then
          call init_window("Load Field",72)
       elseif (w%type == wintype_scfplot) then
          call init_window("SCF Iterations (" // string(w%isys) // ")",45,45,square=.true.)
       elseif (w%type == wintype_editrep) then
          ! a plane map editor holds the plot of the map, and grows
          ! with it
          if (editrep_resolve(w) > 0) then
             if (w%rep%type == reptype_slice) then
                call init_window("Object [" // string(w%rep%name) // "]",72,70,grow=.true.)
             else
                call init_window("Object [" // string(w%rep%name) // "]",63,46)
             end if
          else
             call init_window("Object",63,46)
          end if
       elseif (w%type == wintype_exportimage) then
          call init_window("Export to Image",60)
       elseif (w%type == wintype_saveas) then
          call init_window("Save As",60)
       elseif (w%type == wintype_save_multiple) then
          call init_window("Save Multiple Structures",64,36)
       elseif (w%type == wintype_extract) then
          call init_window("Extract as Molecule(s)",60)
       elseif (w%type == wintype_rattle) then
          call init_window("Rattle Structure",55)
       elseif (w%type == wintype_voids) then
          call init_window("Crystal Voids",62,35)
       elseif (w%type == wintype_kpoints) then
          call init_window("K-Point Grid",50,30)
       elseif (w%type == wintype_compare) then
          call init_window("Compare Structures",68,34)
       elseif (w%type == wintype_powder) then
          call init_window("Powder Diffraction",88,35)
       elseif (w%type == wintype_environ) then
          call init_window("Atomic Environments",80,46,grow=.true.)
       elseif (w%type == wintype_cp) then
          call init_window("Critical Points",70,30,grow=.true.)
       elseif (w%type == wintype_gpaths) then
          call init_window("Trace Gradient Paths",66,34,grow=.true.)
       elseif (w%type == wintype_point) then
          call init_window("Point Properties",76,30,grow=.true.)
       elseif (w%type == wintype_line) then
          call init_window("Line Profile",80,40,grow=.true.)
       elseif (w%type == wintype_cube) then
          call init_window("Calculate Grid",72,20,grow=.true.)
       elseif (w%type == wintype_nci) then
          call init_window("NCI Plot",72,40,grow=.true.)
       elseif (w%type == wintype_stm) then
          call init_window("STM Image",64,36,grow=.true.)
       elseif (w%type == wintype_sigmahole) then
          call init_window("Sigma-Holes",92,24,grow=.true.)
       elseif (w%type == wintype_atprop) then
          call init_window("Atomic Properties",72,41,grow=.true.)
       elseif (w%type == wintype_display) then
          call init_window("Display Selection",62)
       elseif (w%type == wintype_vibrations) then
          call init_window("Vibrations",62)
       elseif (w%type == wintype_mo) then
          ! a starting point only: draw_mo asks for a width that fits
          ! the diagram and however many spin tables this wavefunction
          ! turns out to need, as soon as it knows
          call init_window("Molecular Orbitals",70)
       elseif (w%type == wintype_dynamics) then
          call init_window("Dynamics",55)
       elseif (w%type == wintype_water_cluster) then
          call init_window("Water Cluster Demonstration",55,30)
       elseif (w%type == wintype_melting) then
          call init_window("Metal Demonstration",58,32)
       elseif (w%type == wintype_geometry) then
          call init_window("View/Edit Geometry",82,30)
       elseif (w%type == wintype_preferences) then
          call init_window("Preferences",81,33)
       elseif (w%type == wintype_treeplot) then
          call init_window("Plot Tree Data",55,25)
       elseif (w%type == wintype_builder) then
          ! wide enough for the tool palette on a single row
          call init_window("Builder",63,30)
       end if
       ! the windows with a row of buttons at the bottom
       ! (iw_setpos_bottomright): their content goes in a scrolling
       ! region above the row (see iw_bottomrow_begin), and those that
       ! are not grow-to-fit grow to their content until the user
       ! resizes them (see fitting, before igBegin)
       w%hasbottomrow = .not.any(w%type == (/wintype_tree,wintype_view,wintype_console_input,&
          wintype_console_output,wintype_dialog,wintype_scfplot,wintype_preferences,wintype_treeplot,&
          wintype_builder/))
       w%fitting = w%hasbottomrow .and. .not.w%growtofit
       ! only the permanent windows go in the layout file: the names of
       ! the others carry their stack slot, and would pile up entries
       if (.not.w%permanent) w%flags = ior(w%flags,ImGuiWindowFlags_NoSavedSettings)
    end if

    ! Window pre-processing: some windows (scf plot, edit rep)
    ! require having a valid system/representation/etc.
    ! associated
    if (w%isopen) then
       if (w%type == wintype_scfplot) then
          call w%update_scfplot()
       elseif (w%type == wintype_editrep) then
          call w%update_editrep()
       elseif (w%type == wintype_console_output) then
          call w%update_co()
       end if
    end if

    ! Draw the window contents, depending on type
    if (w%isopen) then
       ! assign the pointer ID for the window, if not a dialog
       if (w%type == wintype_dialog) then
          w%ptr = IGFD_GetCurrentWindow(w%dptr)
          call w%draw_dialog()
       else
          ! keep floating windows within a usable size range: at least a
          ! few glyphs, at most the display (docked windows follow their
          ! dock node and are left alone). In a grow-to-fit window whose
          ! content overflowed last frame, raise the minimum to the
          ! height of the content, which grows the window to show all of
          ! it; manual resizing works otherwise, so the window can never
          ! stay shorter than its content but keeps its size when the
          ! content shrinks. Content taller than the display grows the
          ! window to the display and scrolls for the rest: giving up on
          ! the grow instead would leave the window at whatever size it
          ! happened to have, which on a small display is the bare
          ! minimum -- a couple of header lines and a scroll bar. A
          ! collapsed grow-to-fit window is left alone, and one whose
          ! bottom would fall under the display is moved up (not past
          ! the menu bar). A window with a row of buttons at the bottom
          ! that is not grow-to-fit does the same with the content as a
          ! target rather than a minimum, until the user resizes it
          ! (fitting): it opens without a scroll bar, also when its
          ! content arrives a few frames later (a grid computed on
          ! opening) or changes with a tab or a section, and can be made
          ! smaller afterwards.
          if (.not.w%isdocked) then
             ! the largest size the window grows to by itself: the main
             ! window. A window in its own OS window (detached) can be
             ! resized up to the work area of its monitor, but grows
             ! only as much as an attached window: the height it grows
             ! to is also the least it can be resized to (grow-to-fit),
             ! and a monitor-tall minimum would make it impossible to
             ! shrink a window whose content is taller than that.
             szgrow%x = huge(1._c_float)
             szgrow%y = huge(1._c_float)
             call clamp_to_display(szgrow)
             szmax = szgrow
             ownmon = (own_window_monitor_workarea(w%ptr,monpos,monsiz) /= 0)
             if (ownmon) then
                szmax%x = huge(1._c_float)
                szmax%y = huge(1._c_float)
                call clamp_to_display(szmax,monsiz)
                call clamp_to_display(szgrow,monsiz)
             end if
             szmin%x = min(25._c_float * fontsize%x,szmax%x)
             szmin%y = min(6._c_float * fontsize%y,szmax%y)
             ! the size to set this frame, if any (a negative axis is
             ! left as it is)
             szwant%x = -1._c_float
             szwant%y = -1._c_float
             if ((w%growtofit .or. w%fitting) .and. c_associated(w%ptr)) then
                call c_f_pointer(w%ptr,wptr)
                ! fitting ends with a manual resize: a height other than
                ! the one expected here (ImGui keeps whole pixels)
                if (w%fitting .and. w%fitlast > 0._c_float .and. abs(wptr%SizeFull%y - w%fitlast) > 0.5_c_float) &
                   w%fitting = .false.
                ! a collapsed window (its title bar only) is left alone:
                ! it does not show its content, and raising it to make
                ! room for the content it does not show moves it every
                ! frame
                if (.not.wptr%Collapsed .and. (w%growtofit .or. w%fitting)) then
                   ! the height that shows the content, at most szgrow
                   hneed = szmin%y
                   if (w%needheight > 0._c_float) hneed = max(hneed,min(w%needheight,szgrow%y))
                   ! a detached window is not raised (raise_to_fit): grow
                   ! it only to the bottom of its monitor
                   if (ownmon) hneed = max(min(hneed,monpos%y + monsiz%y - wptr%Pos%y),szmin%y)
                   if (w%growtofit) then
                      szmin%y = hneed
                   else
                      if (hneed > wptr%SizeFull%y + 0.5_c_float) szwant%y = hneed
                      w%fitlast = aint(max(hneed,wptr%SizeFull%y))
                   end if
                   ! the buttons and the resize grip are at the window's
                   ! bottom: raise the window if the grown window, or the
                   ! window itself (a tall initial size on a short
                   ! display), would stick out under the bottom edge of
                   ! the display, but no higher than the menu bar. Not by
                   ! its own size while the mouse is down: moving the
                   ! window under a resize grip that is being dragged
                   ! makes the window grow and run up every frame.
                   if (.not.igIsMouseDown(ImGuiMouseButton_Left)) hneed = max(hneed,min(wptr%Size%y,szmax%y))
                   call raise_to_fit(hneed,szmax%y)
                end if
             end if
             call igSetNextWindowSizeConstraints(szmin,szmax,c_null_funptr,c_null_ptr)

             ! a one-shot width, asked for by the window's own content
             ! once it knows how wide it wants to be (the initial width
             ! passed to init_window is fixed before the content is
             ! known). Applied once and cleared, so the user can resize
             ! the window afterwards and keep the size.
             if (w%needwidth > 0._c_float .and. c_associated(w%ptr)) then
                szwant%x = min(max(w%needwidth,szmin%x),szgrow%x)
                ! nor to the right of it, for a detached window
                if (ownmon) then
                   call c_f_pointer(w%ptr,wptr)
                   szwant%x = max(min(szwant%x,monpos%x + monsiz%x - wptr%Pos%x),szmin%x)
                end if
             end if
             if (szwant%x > 0._c_float .or. szwant%y > 0._c_float) then
                call c_f_pointer(w%ptr,wptr)
                if (szwant%x < 0._c_float) szwant%x = wptr%SizeFull%x
                if (szwant%y < 0._c_float) szwant%y = wptr%SizeFull%y
                call igSetNextWindowSize(szwant,ImGuiCond_Always)
             end if
          end if
          ! cleared whether or not it could be applied: a docked window
          ! must not keep the request and spring to that width the first
          ! time it is undocked, long after the user has sized it
          w%needwidth = 0._c_float
          if (w%type == wintype_builder) w%builder_shown = .false.
          if (w%type == wintype_view) w%mousepos_hover = .false.
          ! with detachable windows, a new window that does not fit in
          ! the main window (a tall initial size) would open as an OS
          ! window of its own; start it in the main window instead, where
          ! the move-up above places it
          if (w%firstpass) call igSetNextWindowViewport(mainvwp%ID)
          if (igBegin(c_loc(w%name),w%isopen,w%flags)) then
             w%ptr = igGetCurrentWindow()
             w%heightslack = 0._c_float ! only a body that stretches to fill sets this
             iw_bottom_skip = 0._c_float ! set by iw_setpos_bottomright
             iw_bottomrow_ypos = -1._c_float ! set by iw_setpos_bottomright
             ! the content of a window with a row of buttons at the
             ! bottom goes in a scrolling region above the row, which
             ! iw_setpos_bottomright ends (see iw_bottomrow_begin); not
             ! while ImGui is still sizing a window to its content (the
             ! first frames of a window given no initial height), when a
             ! region that fills the window would hide the content from
             ! that measurement
             iw_bottomrow_height = -1._c_float
             if (w%hasbottomrow) then
                call c_f_pointer(w%ptr,wptr)
                if (wptr%AutoFitFramesY <= 0) call iw_bottomrow_begin()
             end if
             if (w%type == wintype_tree) then
                call w%draw_tree()
             elseif (w%type == wintype_view) then
                call w%draw_view()
             elseif (w%type == wintype_console_input) then
                call w%draw_ci()
             elseif (w%type == wintype_console_output) then
                call w%draw_co()
             elseif (w%type == wintype_about) then
                call w%draw_about()
             elseif (w%type == wintype_help) then
                call w%draw_help()
             elseif (w%type == wintype_new_struct) then
                call w%draw_new_struct()
             elseif (w%type == wintype_new_struct_library) then
                call w%draw_new_struct_library()
             elseif (w%type == wintype_load_field) then
                call w%draw_load_field()
             elseif (w%type == wintype_scfplot) then
                call w%draw_scfplot()
             elseif (w%type == wintype_editrep) then
                call w%draw_editrep()
             elseif (w%type == wintype_exportimage) then
                call w%draw_exportimage()
             elseif (w%type == wintype_saveas) then
                call w%draw_saveas()
             elseif (w%type == wintype_save_multiple) then
                call w%draw_save_multiple()
             elseif (w%type == wintype_extract) then
                call w%draw_extract()
             elseif (w%type == wintype_rattle) then
                call w%draw_rattle()
             elseif (w%type == wintype_voids) then
                call w%draw_voids()
             elseif (w%type == wintype_kpoints) then
                call w%draw_kpoints()
             elseif (w%type == wintype_compare) then
                call w%draw_compare()
             elseif (w%type == wintype_powder) then
                call w%draw_powder()
             elseif (w%type == wintype_environ) then
                call w%draw_environ()
             elseif (w%type == wintype_cp) then
                call w%draw_cp()
             elseif (w%type == wintype_gpaths) then
                call w%draw_gpaths()
             elseif (w%type == wintype_point) then
                call w%draw_point()
             elseif (w%type == wintype_line) then
                call w%draw_line()
             elseif (w%type == wintype_cube) then
                call w%draw_cube()
             elseif (w%type == wintype_nci) then
                call w%draw_nci()
             elseif (w%type == wintype_stm) then
                call w%draw_stm()
             elseif (w%type == wintype_sigmahole) then
                call w%draw_sigmahole()
             elseif (w%type == wintype_atprop) then
                call w%draw_atprop()
             elseif (w%type == wintype_display) then
                call w%draw_display()
             elseif (w%type == wintype_vibrations) then
                call w%draw_vibrations()
             elseif (w%type == wintype_mo) then
                call w%draw_mo()
             elseif (w%type == wintype_dynamics) then
                call w%draw_dynamics()
             elseif (w%type == wintype_water_cluster) then
                call w%draw_water_cluster()
             elseif (w%type == wintype_melting) then
                call w%draw_melting()
             elseif (w%type == wintype_geometry) then
                call w%draw_geometry()
             elseif (w%type == wintype_preferences) then
                call w%draw_preferences()
             elseif (w%type == wintype_treeplot) then
                call w%draw_treeplot()
             elseif (w%type == wintype_builder) then
                call w%draw_builder()
             end if

             ! the region above the row of buttons, if the body left it
             ! open (it returned before the row)
             call iw_bottomrow_end()

             ! the Help button of a window with a help topic, at the
             ! left end of its row of buttons (the row is right-aligned),
             ! and the Cite button next to it if the topic has
             ! references; not when the window is too narrow to fit them
             ! before the row
             if (iw_bottomrow_ypos >= 0._c_float) then
                str4 = window_help_topic(w)
                if (len(str4) > 0) then
                   icite = help_topic_cites(str4)
                   if (size(icite,1) > 0) then
                      wneed = iw_calcwidth(8,2) + g%Style%ItemSpacing%x
                   else
                      wneed = iw_calcwidth(4,1)
                   end if
                   if (g%Style%WindowPadding%x + wneed + g%Style%ItemSpacing%x <= iw_bottomrow_xpos) then
                      call igSetCursorPosX(g%Style%WindowPadding%x)
                      call igSetCursorPosY(iw_bottomrow_ypos)
                      if (iw_button("Help##windowhelp")) call help_open(str4)
                      call iw_tooltip("Open the help for this window",ttshown)
                      if (size(icite,1) > 0) then
                         if (iw_button("Cite##windowcite",sameline=.true.)) then
                            str1 = ""
                            do i = 1, size(icite,1)
                               if (i > 1) str1 = str1 // newline // newline
                               str1 = str1 // cite_bibtex(icite(i))
                            end do
                            str1 = str1 // c_null_char
                            call igSetClipboardText(c_loc(str1))
                         end if
                         call iw_tooltip("Copy the references for the method of this window to the "//&
                            "clipboard, in BibTeX format",ttshown)
                      end if
                   end if
                end if
             end if

             ! a table that started capturing its cells but was not
             ! written (its table_write_end not reached) stops it here
             if (iw_capturing) then
                call iw_capture_abort()
                w%tw%table = 0
             end if

             ! The window height that shows all of this window's content,
             ! for the grow-to-fit constraint of the next frame. Measured
             ! from the laid-out content rather than from the scrollbar:
             ! a scrollbar only exists while the window is too short, so
             ! deriving the height from it makes the constraint switch
             ! itself off as soon as it has worked, and the window then
             ! flips between the two sizes on alternate frames.
             ! A body that stretches part of itself to fill the window
             ! reports how much it added (as iw_setpos_bottomright does,
             ! in iw_bottom_skip): measured with the stretch in it, the
             ! content would grow with the window, the minimum would
             ! ratchet up to whatever height the user last set, and the
             ! window could never be made smaller again. A window with a
             ! row of buttons that is not grow-to-fit measures its
             ! content too, to grow to it while fitting (see fitting
             ! before igBegin), through the region above the row.
             if (.not.w%isdocked) then
                w%heightslack = w%heightslack + iw_bottom_skip
                if (iw_bottomrow_height > 0._c_float) then
                   ! measured by the region above the row of buttons
                   w%needheight = iw_bottomrow_height - w%heightslack
                elseif (w%growtofit) then
                   w%needheight = igGetCursorPosY() + g%Style%WindowPadding%y - w%heightslack
                else
                   w%needheight = 0._c_float
                end if
             end if
          end if
          call igEnd()
       end if
       w%firstpass = .false.

       ! write down window info
       if (c_associated(w%ptr)) then
          call c_f_pointer(w%ptr,wptr)
          w%pos(1) = wptr%Pos%x
          w%pos(2) = wptr%Pos%y
          w%isdocked = wptr%DockIsActive
       end if
    else
       w%firstpass = .true.
    end if

  contains
    !> Name the window being created after title (plus the window ID, which
    !> keeps the ImGui identifier unique), give it the default flags and, if nx
    !> and ny are present, an initial size of nx by ny characters. If only nx
    !> is present, fit the initial height to the first frame's content and grow
    !> the window whenever its content overflows it (grow-to-fit). If grow,
    !> grow-to-fit with the initial height ny.
    subroutine init_window(title,nx,ny,square,grow)
      character(len=*,kind=c_char), intent(in) :: title
      integer, intent(in), optional :: nx, ny
      logical, intent(in), optional :: square
      logical, intent(in), optional :: grow

      logical :: square_

      square_ = .false.
      if (present(square)) square_ = square

      w%name = title // "##" // string(w%id) // "_" // string(w%type) // "_" // string(w%purpose) // c_null_char
      w%flags = ImGuiWindowFlags_None
      if (present(nx)) then
         inisize%x = nx * fontsize%x
         if (present(ny)) then
            ! square windows measure the height in glyph widths too, so that
            ! they come out actually square and not one line-height per
            ! character
            if (square_) then
               inisize%y = ny * fontsize%x
            else
               inisize%y = ny * fontsize%y
            end if
         else
            ! no height given: fit the height to the content on the first
            ! frame (a zero axis means auto-fit) and grow the window when
            ! its content overflows it (see the size constraints before
            ! igBegin)
            w%growtofit = .true.
            inisize%y = 0._c_float
         end if
         if (present(grow)) then
            if (grow) w%growtofit = .true.
         end if
         call clamp_to_display(inisize)
         call igSetNextWindowSize(inisize,ImGuiCond_FirstUseEver)
      end if

    end subroutine init_window

    !> Move the window up if its bottom would fall under the display
    !> when it is hneed tall (hmax = usable display height), but no
    !> higher than the menu bar. With detachable windows, positions are
    !> desktop coordinates (measured here from the main viewport), and a
    !> window being moved or in an OS window of its own is left where
    !> the user puts it.
    subroutine raise_to_fit(hneed,hmax)
      real(c_float), intent(in) :: hneed, hmax

      logical :: userplaced
      type(ImVec2) :: pos, pivot
      type(ImGuiWindow), pointer :: wptr

      call c_f_pointer(w%ptr,wptr)
      userplaced = wptr%ViewportOwned .or. (multi_viewports .and. c_associated(g%MovingWindow,w%ptr))
      if (.not.userplaced .and. wptr%Pos%y - mainvwp%Pos%y + hneed > hmax) then
         pos%x = wptr%Pos%x
         pos%y = max(mainvwp%Pos%y + hmax - hneed,mainvwp%WorkPos%y)
         pivot%x = 0._c_float
         pivot%y = 0._c_float
         call igSetNextWindowPos(pos,ImGuiCond_Always,pivot)
      end if

    end subroutine raise_to_fit

    !> Clamp an initial window size to what fits in the application
    !> window (or in dsiz, the work area of the monitor of a detached
    !> window), leaving room for the title bar and the drop shadow. A
    !> window sized in characters overflows the display when the user
    !> raises the font scale, and whatever sits on its right (the side
    !> pane of a file dialog, say) is then cut off.
    subroutine clamp_to_display(siz,dsiz)
      use gui_main, only: io
      type(ImVec2), intent(inout) :: siz
      type(ImVec2), intent(in), optional :: dsiz

      real(c_float), parameter :: margin = 2._c_float
      type(ImVec2) :: ds

      ds = io%DisplaySize
      if (present(dsiz)) ds = dsiz
      if (ds%x > 0._c_float) siz%x = min(siz%x,ds%x - margin * fontsize%x)
      if (ds%y > 0._c_float) siz%y = min(siz%y,ds%y - margin * fontsize%y)

    end subroutine clamp_to_display

    !> Initial file name and path for a save dialog, taken from ref if
    !> given, else from the caller window's current okfile if
    !> available; defname in ./ otherwise. Both are returned
    !> null-terminated.
    subroutine dialog_initial_file(idparent,defname,file,path,ref)
      use param, only: dirsep
      integer, intent(in) :: idparent
      character(len=*), intent(in) :: defname
      character(kind=c_char,len=:), allocatable, target, intent(out) :: file, path
      character(len=*), intent(in), optional :: ref

      character(len=:), allocatable :: src
      integer :: idx

      file = defname // c_null_char
      path = "./" // c_null_char

      ! the file the dialog starts at: ref, or the parent's okfile
      src = ""
      if (present(ref)) then
         src = trim(ref)
      elseif (idparent >= 1 .and. idparent <= nwin) then
         if (allocated(win(idparent)%okfile)) src = trim(win(idparent)%okfile)
      end if
      if (len(src) > 0) then
         idx = index(src,dirsep,back=.true.)
         if (idx > 1) path = src(1:idx-1) // c_null_char
         if (idx < len(src)) file = src(idx+1:) // c_null_char
      end if

    end subroutine dialog_initial_file

  end subroutine window_draw

  !xx! private procedures

  ! the callback for the right-hand-side pane of the dialog
  subroutine dialog_user_callback(vFilter, vUserData, vCantContinue)
    use gui_main, only: g
    use utils, only: igIsItemHovered_delayed, iw_tooltip, iw_text, iw_radiobutton, iw_combo_simple, iw_textwidth,&
       iw_checkbox, iw_inputfloat, iw_separatortext, iw_dragfloat_realc
    use interfaces_cimgui
    use tools_io, only: string
    type(c_ptr), intent(in), value :: vFilter ! const char *
    type(c_ptr), value :: vUserData ! void *
    logical(c_bool) :: vCantContinue ! bool *

    type(dialog_userdata), pointer :: data
    logical(c_bool) :: ldum
    integer(c_int) :: flags
    real(c_float) :: wsz(2), xs
    integer(c_int) :: npix(2)

    logical, save :: ttshown = .false. ! tooltip flag

    ! generate the data pointer
    call c_f_pointer(vUserData,data)

    !! common options !!

    ! header
    call iw_separatortext("Options")

    ! show hidden files
    if (iw_checkbox("Show hidden files",data%showhidden,labelleft=.true.)) then
       flags = IGFD_GetFlags(data%dptr)
       if (data%showhidden) then
          flags = iand(flags,not(ImGuiFileDialogFlags_DontShowHiddenFiles))
       else
          flags = ior(flags,ImGuiFileDialogFlags_DontShowHiddenFiles)
       end if
       call IGFD_SetFlags(data%dptr,flags)
    end if
    call iw_tooltip("Show the hidden files and directories",ttshown)

    !! options specific to the open files dialog !!
    if (data%purpose == wpurp_dialog_openfiles) then
       ldum = iw_checkbox("Read last structure only",data%readlastonly,labelleft=.true.)
       call iw_tooltip("Read only the last structure in the file",ttshown)
       call igNewLine()

       ! radio buttons for auto/crystal/molecule
       call iw_separatortext("Read structures as")
       ldum = iw_radiobutton("Auto-detect",int=data%mol,intval=-1_c_int)
       call iw_tooltip("Auto-detect whether new structures are read as crystals or molecules",ttshown)
       ldum = iw_radiobutton("Crystal",int=data%mol,intval=0_c_int)
       call iw_tooltip("Force new structures to be read as crystals",ttshown)
       ldum = iw_radiobutton("Molecule",int=data%mol,intval=1_c_int)
       call iw_tooltip("Force new structures to be read as molecules",ttshown)

       ! molecular options
       call igIndent(0._c_float)
       call iw_text("Cell border (Å)",alignframe=.true.)
       call igPushItemWidth(iw_textwidth(string(data%rborder,'f',decimal=3)) + 2 * g%Style%FramePadding%x)
       ldum = iw_inputfloat("##rborder",data%rborder,sameline=.true.)
       call iw_tooltip("Size of the periodic cell border around new molecules",ttshown)
       call igPopItemWidth()

       ldum = iw_checkbox("Cubic cell",data%molcubic,labelleft=.true.)
       call iw_tooltip("Read new molecules inside cubic periodic cell",ttshown)
       call igUnindent(0._c_float)
       call igNewLine()

       ! Input structure format (isformat)
       call iw_separatortext("File format")
       data%isformat = isperm_inv_openfiles(data%isformat)
       call iw_combo_simple("##formatcombo",combostr_openfiles,data%isformat)
       call iw_tooltip("Force the new structure to be read with this file format, or auto-detect&
          &from the extension",ttshown)
       call igNewLine()
       data%isformat = isperm_openfiles(data%isformat)

    elseif (data%purpose == wpurp_dialog_openfieldfile .or. data%purpose == wpurp_dialog_openfieldfiles) then
       ! Input field format (ifformat)
       call iw_separatortext("File format")
       data%isformat = isperm_inv_openfieldfile(data%isformat)
       call iw_combo_simple("##formatcombo",combostr_openfieldfile,data%isformat)
       call iw_tooltip("Force the new field to be read with the given file format, or auto-detect&
          & from the extension",ttshown)
       call igNewLine()
       data%isformat = isperm_openfieldfile(data%isformat)

    elseif (data%purpose == wpurp_dialog_openvibfile) then
       ! Input field format (ifformat)
       call iw_separatortext("Vibration data format")
       data%isformat = isperm_inv_openvibfile(data%isformat)
       call iw_combo_simple("##formatcombo",combostr_openvibfile,data%isformat)
       call iw_tooltip("Force the new field to be read with the given file format, or auto-detect&
          &from the extension",ttshown)
       call igNewLine()
       data%isformat = isperm_openvibfile(data%isformat)

    elseif (data%purpose == wpurp_dialog_savemapfile) then
       ! scale of the exported plane map, and the size it gives
       call iw_separatortext("Image")
       call iw_text("Scale",alignframe=.true.)
       ldum = iw_dragfloat_realc("##imgscale",x1=data%imgscale,speed=0.05_c_float,min=1._c_float,&
          max=16._c_float,decimal=1,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
       call iw_tooltip("Pixels of the image per pixel of the map in the window (text and lines grow&
          & with it)",ttshown)
       if (all(data%szmap > 0._c_float)) then
          call print_image_size(data%szmap,data%imgscale,wsz,xs,npix)
          call iw_text("Size: " // string(npix(1)) // " x " // string(npix(2)) // " pixels")
       end if
    end if

  end subroutine dialog_user_callback

  !xx! pairpick: a staged atom pick for two-atom operations

  !> Stamp the pick time without staging an atom (the pick session
  !> starts now; earlier geometry changes do not invalidate it).
  module subroutine pairpick_arm(pp)
    use interfaces_glfw, only: glfwGetTime
    class(pairpick), intent(inout) :: pp

    pp%idx = 0
    pp%time = glfwGetTime()

  end subroutine pairpick_arm

  !> Stage an atom (cell index + lattice vector) and stamp the time.
  module subroutine pairpick_stage(pp,idx)
    use interfaces_glfw, only: glfwGetTime
    class(pairpick), intent(inout) :: pp
    integer, intent(in) :: idx(4)

    pp%idx = idx
    pp%time = glfwGetTime()

  end subroutine pairpick_stage

  !> Forget the staged atom and the time stamp.
  module subroutine pairpick_clear(pp)
    class(pairpick), intent(inout) :: pp

    pp%idx = 0
    pp%time = 0d0

  end subroutine pairpick_clear

  !> Whether an atom is staged.
  pure module function pairpick_is_staged(pp)
    class(pairpick), intent(in) :: pp
    logical :: pairpick_is_staged

    pairpick_is_staged = (pp%idx(1) > 0)

  end function pairpick_is_staged

  !> Whether the stored pick is stale: the geometry changed after the
  !> stamp, so any stored cell-atom index may point elsewhere.
  pure module function pairpick_is_stale(pp,timelastchange)
    class(pairpick), intent(in) :: pp
    real*8, intent(in) :: timelastchange
    logical :: pairpick_is_stale

    pairpick_is_stale = (timelastchange > pp%time)

  end function pairpick_is_stale

  !> Whether the staged atom (index and lattice vector) equals idx.
  pure module function pairpick_same(pp,idx)
    class(pairpick), intent(in) :: pp
    integer, intent(in) :: idx(4)
    logical :: pairpick_same

    pairpick_same = all(pp%idx == idx)

  end function pairpick_same

  !> Color of the atom with index iat in the atom list of type itype
  !> (system isys) as drawn by the first shown atoms representation in
  !> view window iview. Returns .true. and fills rgb if found. Used to
  !> paint atom buttons in the windows attached to a view.
  module function atom_view_rgb(iview,isys,itype,iat,rgb) result(have)
    use representations, only: reptype_is_atombased
    use systems, only: sys, sysc
    integer, intent(in) :: iview, isys, itype, iat
    real(c_float), intent(out) :: rgb(3)
    logical :: have

    integer :: jrep, idd, i

    have = .false.
    rgb = 0._c_float
    if (iview < 1 .or. iview > nwin) return
    if (.not.win(iview)%isinit) return
    ! The style index is computed from isys but indexes the view's scene, so the
    ! two must agree. They can disagree for one frame after a window retargets
    ! its view, and the style arrays are sized per system.
    if (win(iview)%isys /= isys) return
    if (.not.associated(win(iview)%sc)) return
    do jrep = 1, win(iview)%sc%nrep
       ! every atom-based object carries an atom style, so a scene with only
       ! a bonds object (a large system) still gives the element colors
       if (reptype_is_atombased(win(iview)%sc%rep(jrep)%type) .and. win(iview)%sc%rep(jrep)%isinit .and.&
          win(iview)%sc%rep(jrep)%shown) then
          idd = sysc(isys)%attype_type_id_to_id(itype,iat,win(iview)%sc%rep(jrep)%atoms%style%type)
          if (idd == 0) then
             ! the style is finer than the group asked for (e.g. one row
             ! per cell atom after the atom tools): its first cell atom
             do i = 1, sys(isys)%c%ncel
                if (sysc(isys)%attype_celatom_to_id(itype,i) == iat) then
                   idd = sysc(isys)%attype_celatom_to_id(win(iview)%sc%rep(jrep)%atoms%style%type,i)
                   exit
                end if
             end do
          end if
          if (idd /= 0) then
             have = .true.
             rgb = win(iview)%sc%rep(jrep)%atoms%style%rgb(:,idd)
             return
          end if
       end if
    end do

  end function atom_view_rgb

  !> Color rgb of critical point icp (symmetry-unique CP list) of field ifield
  !> of system isys in view window iview: the color of its type in the
  !> view's critical points object for that field, or the preferences
  !> color if there is none. Returns false if the CP type is unknown.
  module function cp_view_rgb(iview,isys,ifield,icp,rgb) result(have)
    use representations, only: reptype_cps
    use systems, only: sys
    use gui_main, only: ColorCP
    integer, intent(in) :: iview, isys, ifield, icp
    real(c_float), intent(out) :: rgb(3)
    logical :: have

    integer :: it, jrep

    rgb = 0._c_float
    it = sys(isys)%f(ifield)%cp(icp)%typind
    have = (it >= 0 .and. it <= 3)
    if (.not.have) return
    rgb = ColorCP(:,it)
    if (iview < 1 .or. iview > nwin) return
    if (.not.win(iview)%isinit) return
    if (win(iview)%isys /= isys) return
    if (.not.associated(win(iview)%sc)) return
    do jrep = 1, win(iview)%sc%nrep
       if (win(iview)%sc%rep(jrep)%isinit .and. win(iview)%sc%rep(jrep)%type == reptype_cps .and.&
          win(iview)%sc%rep(jrep)%cps%fref%get(sys(isys)) == ifield) then
          rgb = win(iview)%sc%rep(jrep)%cps%rgb(:,it)
          return
       end if
    end do

  end function cp_view_rgb

  !> Inert badge of symmetry-unique CP icp of field ifield of system
  !> isys, in its color in view iview (cp_view_rgb). str is the label
  !> and ImGui ID ("text##id").
  module subroutine cp_badge(iview,isys,ifield,icp,str)
    use utils, only: iw_atom_button
    integer, intent(in) :: iview, isys, ifield, icp
    character(len=*), intent(in) :: str

    real(c_float) :: rgb(3)
    logical :: have, ldum

    have = cp_view_rgb(iview,isys,ifield,icp,rgb)
    ldum = iw_atom_button(str,rgb,havergb=have,inert=.true.)

  end subroutine cp_badge

  !> Inert badge of atom iat of list type itype of system isys, in its
  !> color in view iview (atom_view_rgb). str is the label and ImGui ID
  !> ("text##id"), as in cp_badge.
  module subroutine atom_badge(iview,isys,iat,itype,str)
    use utils, only: iw_atom_button
    integer, intent(in) :: iview, isys, iat, itype
    character(len=*), intent(in) :: str

    real(c_float) :: rgb(3)
    logical :: have, ldum

    have = atom_view_rgb(iview,isys,itype,iat,rgb)
    ldum = iw_atom_button(str,rgb,havergb=have,inert=.true.)

  end subroutine atom_badge

  !> Inert badge of critical point icp of field ifield of system isys:
  !> a cell CP if cell (displaced by lattice vector lvec, if given),
  !> else a symmetry-unique CP. A nucleus is shown as its atom, in its
  !> color in view iview (atom_badge), and labeled as the atom
  !> buttons do (species and cell index, or atom name); any other CP
  !> by its name (and cell index), in the color of its type
  !> (cp_badge). id is the ImGui ID.
  module subroutine cp_atom_badge(iview,isys,ifield,icp,cell,id,lvec)
    use systems, only: sys, atlisttype_nneq, atlisttype_ncel_frac
    use tools_io, only: string
    integer, intent(in) :: iview, isys, ifield, icp
    logical, intent(in) :: cell
    character(len=*), intent(in) :: id
    integer, intent(in), optional :: lvec(3)

    character(len=:), allocatable :: str

    str = ""
    if (present(lvec)) str = lvec_str(lvec)
    str = str // "##" // id
    associate(c => sys(isys)%c, f => sys(isys)%f(ifield))
      if (cell .and. icp <= c%ncel) then
         call atom_badge(iview,isys,icp,atlisttype_ncel_frac,&
            trim(c%spc(c%atcel(icp)%is)%name) // " " // string(icp) // str)
      elseif (cell) then
         call cp_badge(iview,isys,ifield,f%cpcel(icp)%idx,&
            trim(f%cp(f%cpcel(icp)%idx)%name) // " " // string(icp) // str)
      elseif (icp <= c%nneq) then
         call atom_badge(iview,isys,icp,atlisttype_nneq,trim(c%at(icp)%name) // str)
      else
         call cp_badge(iview,isys,ifield,icp,trim(f%cp(icp)%name) // str)
      end if
    end associate

  end subroutine cp_atom_badge

  !> "+(l1,l2,l3)" for a nonzero lattice vector, empty otherwise.
  module function lvec_str(l) result(str)
    use tools_io, only: string
    integer, intent(in) :: l(3)
    character(len=:), allocatable :: str

    str = ""
    if (any(l /= 0)) str = "+(" // string(l(1)) // "," // string(l(2)) // "," // string(l(3)) // ")"

  end function lvec_str

  !> Short anchor label: atom name + "#" + cell-atom index, or the name
  !> of the critical point (idx(1) < 0), or `notset` when idx names no
  !> atom or CP of system isys (or is stale, see anchor_xfrac and
  !> stamp). With species, the species name and a space are used
  !> instead of the atom name, which is the shorter form the atom
  !> buttons want. In a crystal, an anchor outside the (0,0,0) cell
  !> carries its lattice vector.
  module function anchor_label(isys,idx,notset,species,stamp) result(s)
    use systems, only: sys, anchor_xfrac, cp_anchor_resolve
    use tools_io, only: string
    integer, intent(in) :: isys
    integer(c_int), intent(in) :: idx(4)
    character(len=*), intent(in) :: notset
    logical, intent(in), optional :: species
    integer*8, intent(in), optional :: stamp
    character(len=:), allocatable :: s

    logical :: species_
    integer :: ifield, icel, loff(3)
    real*8 :: xdum(3)

    species_ = .false.
    if (present(species)) species_ = species

    ! notset if the anchor names nothing (or is stale)
    s = notset
    if (idx(1) < 0) then
       ! critical point: its name
       if (.not.cp_anchor_resolve(isys,idx(1),ifield,icel,loff)) return
       s = trim(sys(isys)%f(ifield)%cp(sys(isys)%f(ifield)%cpcel(icel)%idx)%name)
    else
       if (.not.anchor_xfrac(isys,idx,xdum,stamp)) return
       if (species_) then
          s = trim(sys(isys)%c%spc(sys(isys)%c%atcel(idx(1))%is)%name) // " " // string(idx(1))
       else
          s = trim(sys(isys)%c%at(sys(isys)%c%atcel(idx(1))%idx)%name) // "#" // string(idx(1))
       end if
    end if
    s = s // lvec_str(int(idx(2:4)))

  end function anchor_label

  !> Draw the button that names the atom anchored by idx (cell atom index plus
  !> lattice vector) in system isys: labeled with the species name and the cell
  !> index ("?" when the anchor no longer names a cell atom) and painted with
  !> the color the atom has in view window iview. This is how the windows
  !> attached to a view identify an atom. strid is the ImGui id suffix that
  !> tells apart the buttons of one window, and sameline, disabled, and inert
  !> are passed to iw_atom_button (an inert button identifies the atom, it is
  !> not a control). lbl returns the label, which the caller may want for its
  !> tooltip. Returns true if the button was pressed.
  module function draw_anchor_button(iview,isys,idx,strid,sameline,disabled,inert,lbl,stamp)&
     result(pressed)
    use utils, only: iw_atom_button
    use systems, only: sys, atlisttype_ncel_frac, cp_anchor_resolve
    integer, intent(in) :: iview, isys
    integer(c_int), intent(in) :: idx(4)
    character(len=*), intent(in) :: strid
    logical, intent(in), optional :: sameline, disabled, inert
    character(len=:), allocatable, intent(out), optional :: lbl
    integer*8, intent(in), optional :: stamp
    logical :: pressed

    integer :: ifield, icel, loff(3)
    real(c_float) :: rgb(3)
    logical :: havergb
    character(len=:), allocatable :: lbl_

    ! species name, cell index and, out of the (0,0,0) cell, the lattice
    ! vector; the name of a critical point; "?" if stale
    lbl_ = anchor_label(isys,idx,"?",species=.true.,stamp=stamp)

    ! the color of the atom in the view, if the anchor still names one; a
    ! critical point takes the color of its type in the view's critical
    ! points object (the preferences color if there is none)
    havergb = .false.
    rgb = 0._c_float
    if (lbl_ /= "?") then
       if (idx(1) > 0) then
          havergb = atom_view_rgb(iview,isys,atlisttype_ncel_frac,idx(1),rgb)
       elseif (cp_anchor_resolve(isys,idx(1),ifield,icel,loff)) then
          havergb = cp_view_rgb(iview,isys,ifield,sys(isys)%f(ifield)%cpcel(icel)%idx,rgb)
       end if
    end if

    pressed = iw_atom_button(lbl_ // strid,rgb,havergb=havergb,sameline=sameline,&
       disabled=disabled,inert=inert)
    if (present(lbl)) lbl = lbl_

  end function draw_anchor_button

  !xx! shared forms: image export through a print context, field quantity

  !> Size of the image exported from a window (the editor of a plane
  !> map, the NCI plot, ...) whose plot and color bar take szmap (pixels of
  !> the window), at the given scale: its size in the window, with the
  !> padding of the print context (wsz), the scale used (xs, from 1 to
  !> scale, so the image fits in maxpix), and its size in pixels
  !> (npix).
  module subroutine print_image_size(szmap,scale,wsz,xs,npix)
    real(c_float), intent(in) :: szmap(2), scale
    real(c_float), intent(out) :: wsz(2), xs
    integer(c_int), intent(out) :: npix(2)

    real(c_float), parameter :: pad = 8._c_float ! window padding of the print context (ImGui default)
    real(c_float), parameter :: spc = 8._c_float ! item spacing of the print context (ImGui default)
    real(c_float), parameter :: maxpix = 8192._c_float ! largest side of the image (pixels)

    wsz = szmap + (/spc + 2 * pad,2 * pad/)
    xs = max(1._c_float,min(scale,maxpix / maxval(wsz)))
    npix = nint(xs * wsz)

  end subroutine print_image_size

  !> Start the image of a plot that takes szmap (pixels of the
  !> window) at the given scale (print_image_size): a print context
  !> for it. The plot is drawn in the frames that print_image_next
  !> gives, and the image is written by print_image_finish.
  module subroutine print_image_start(pj,szmap,scale)
    use gui_main, only: shader_version, font_ranges
    type(print_job), intent(out) :: pj
    real(c_float), intent(in) :: szmap(2), scale

    character(kind=c_char,len=:), allocatable, target :: str
    real(c_float) :: xs

    call print_image_size(szmap,scale,pj%wsz,xs,pj%npix)
    str = shader_version
    pj%pc = ipPrintContextCreate(igGetFontSize(),xs,print_bakemax,font_dejavu_base85_ptr,&
       c_loc(font_ranges),c_loc(str))

  end subroutine print_image_start

  !> Begin the next frame of the image pj, after ending the one
  !> before; false (and no frame) when they are done. There are two:
  !> the plot lays itself out in the first.
  module function print_image_next(pj) result(more)
    type(print_job), intent(inout) :: pj
    logical :: more

    integer, parameter :: nframe = 2

    if (pj%open) pj%dd = ipPrintFrameEnd()
    pj%open = .false.
    more = (pj%frame < nframe)
    if (.not.more) return
    pj%frame = pj%frame + 1
    call ipPrintFrameBegin(pj%pc,pj%wsz(1),pj%wsz(2))
    pj%open = .true.

  end function print_image_next

  !> Render the last frame of the image pj to the PNG file, on white,
  !> and destroy its print context. On success, errmsg is empty, okmsg
  !> (if present) and the output say that the image (what: "Plane
  !> map", ...) was written, and the directory of the file is the one
  !> of the next dialog.
  module subroutine print_image_finish(pj,file,what,errmsg,okmsg)
    use interfaces_opengl3
    use interfaces_stb
    use tools_io, only: uout, string
    type(print_job), intent(inout) :: pj
    character(len=*), intent(in) :: file, what
    character(len=:), allocatable, intent(inout) :: errmsg
    character(len=:), allocatable, intent(inout), optional :: okmsg

    character(kind=c_char,len=:), allocatable, target :: str
    character(kind=c_char), allocatable, target :: pix(:)
    integer(c_int), target :: fbo, rbo
    integer(c_int) :: idum

    if (.not.c_associated(pj%pc)) then
       errmsg = "The image was not started"
       return
    end if

    ! a frame left open by a drawing loop that did not run to the end
    if (pj%open) pj%dd = ipPrintFrameEnd()
    pj%open = .false.

    ! render the last frame to a framebuffer and read it back
    if (c_associated(pj%dd)) then
       call glGenFramebuffers(1_c_int,c_loc(fbo))
       call glGenRenderbuffers(1_c_int,c_loc(rbo))
       call glBindRenderbuffer(GL_RENDERBUFFER,rbo)
       call glRenderbufferStorage(GL_RENDERBUFFER,GL_RGBA8,pj%npix(1),pj%npix(2))
       call glBindRenderbuffer(GL_RENDERBUFFER,0_c_int)
       call glBindFramebuffer(GL_FRAMEBUFFER,fbo)
       call glFramebufferRenderbuffer(GL_FRAMEBUFFER,GL_COLOR_ATTACHMENT0,GL_RENDERBUFFER,rbo)
       if (glCheckFramebufferStatus(GL_FRAMEBUFFER) == GL_FRAMEBUFFER_COMPLETE) then
          call glViewport(0_c_int,0_c_int,pj%npix(1),pj%npix(2))
          call glClearColor(1._c_float,1._c_float,1._c_float,1._c_float)
          call glClear(GL_COLOR_BUFFER_BIT)
          call ImGui_ImplOpenGL3_RenderDrawData(pj%dd)
          allocate(pix(4*pj%npix(1)*pj%npix(2)))
          call glReadPixels(0_c_int,0_c_int,pj%npix(1),pj%npix(2),GL_RGBA,GL_UNSIGNED_BYTE,c_loc(pix))
       end if
       call glBindFramebuffer(GL_FRAMEBUFFER,0_c_int)
       call glDeleteFramebuffers(1_c_int,c_loc(fbo))
       call glDeleteRenderbuffers(1_c_int,c_loc(rbo))
       if (.not.allocated(pix)) errmsg = "Could not create the framebuffer for the image (too large?)"
    else
       errmsg = "No frame was drawn for the image"
    end if
    call ipPrintContextDestroy(pj%pc)
    if (.not.allocated(pix)) return

    ! write the file (the rows of the framebuffer go bottom to top)
    pix(4::4) = char(255,c_char)
    str = trim(file) // c_null_char
    call stbi_flip_vertically_on_write(1_c_int)
    idum = stbi_write_png(c_loc(str),pj%npix(1),pj%npix(2),4_c_int,c_loc(pix),4_c_int*pj%npix(1))
    call stbi_flip_vertically_on_write(0_c_int)
    if (idum == 0) then
       errmsg = "Error writing the image file: " // trim(file)
       return
    end if

    errmsg = ""
    write (uout,'("* ",A," image (",A,"x",A," pixels) written to: ",A/)') what, string(pj%npix(1)),&
       string(pj%npix(2)), trim(file)
    call okfile_save_dir(file)
    if (present(okmsg)) okmsg = what // " image written to: " // trim(file)

  end subroutine print_image_finish

  !> The quantity of a form (the plane map and isosurface editors,
  !> the cube window) in system isys: quantity nti of a field
  !> fref, or an arithmetic expression expr (if isexpr; checked as it
  !> is typed, into exprerr). sfx = the prefix of the widget IDs;
  !> place = where the quantity is (for the tooltips: "the map"), and
  !> pts = whose points the expression is evaluated at ("the
  !> plane"). Returns whether it changed.
  module function quantity_form(isys,isexpr,fref,nti,expr,exprerr,sfx,place,pts,ttshown,fieldw) result(changed)
    use systems, only: sys
    use utils, only: iw_text, iw_tooltip, iw_calcwidth, iw_combo_simple, iw_field_combo, iw_inputtext,&
       iw_expression_helper, iw_exprctx_point
    integer, intent(in) :: isys
    logical, intent(inout) :: isexpr
    type(field_ref), intent(inout) :: fref
    integer, intent(inout) :: nti
    character(len=*), intent(inout) :: expr, exprerr
    character(len=*), intent(in) :: sfx, place, pts
    logical, intent(inout) :: ttshown
    integer, intent(in), optional :: fieldw
    logical :: changed

    integer :: ikind, ifield, fw
    logical :: echanged
    character(len=:), allocatable :: lerr

    changed = .false.

    call iw_text("Kind",alignframe=.true.)
    ikind = merge(1,0,isexpr)
    call iw_combo_simple("##" // sfx // "kind","Field" // c_null_char // "Expression" // c_null_char,ikind,&
       sameline=.true.)
    call iw_tooltip("A quantity of a field, or an arithmetic expression of the fields",ttshown)
    changed = changed .or. (isexpr .neqv. (ikind == 1))
    isexpr = (ikind == 1)
    if (.not.isexpr) then
       ! the field and its quantity, in the same line as the kind
       ifield = fref%id
       ! the field combo is as wide as the window allows (fieldw characters)
       fw = 24
       if (present(fieldw)) fw = fieldw
       if (iw_field_combo("##" // sfx // "field",isys,ifield,width=iw_calcwidth(fw,1),&
          nonestr="<field not available>",sameline=.true.)) then
          call fref%set(sys(isys),ifield)
          changed = .true.
       end if
       call iw_tooltip("Field on " // place,ttshown)
       if (quantity_combo("##" // sfx // "quant",isys,fref%id,nti,ttshown,sameline=.true.)) changed = .true.
    else
       ! on its own line, with room for the Insert button
       call iw_text("Expression",alignframe=.true.)
       echanged = iw_inputtext("##" // sfx // "expr",bufsize=1023,textf=expr,width=36,sameline=.true.)
       call iw_tooltip("Arithmetic expression of the fields of the system (for instance,&
          & ""$1 - $2"" or ""$1:l""), evaluated at the points of " // pts,ttshown)
       if (iw_expression_helper("##" // sfx // "help",isys,iw_exprctx_point,textf=expr,&
          ttshown=ttshown,ifield=sys(isys)%iref)) echanged = .true.
       if (echanged) then
          changed = .true.
          exprerr = ""
          if (len_trim(expr) > 0) then
             call sys(isys)%check_expression(trim(expr),lerr)
             exprerr = lerr
          end if
       end if
       if (len_trim(expr) == 0) then
          call iw_text("The expression is empty",danger=.true.,wrap=.true.)
       elseif (len_trim(exprerr) > 0) then
          call iw_text(trim(exprerr),danger=.true.,wrap=.true.)
       end if
    end if

  end function quantity_form

  !> A combo for quantity nti of field ifield of system isys: its value
  !> and derivatives, and the chemical functions the field can
  !> evaluate (elf, lol,...), with their descriptions as tooltips. A
  !> chemical function the field cannot evaluate goes back to the
  !> value; while the field is not available, the choice is kept.
  !> strid = the widget ID. Returns whether nti changed.
  module function quantity_combo(strid,isys,ifield,nti,ttshown,sameline) result(changed)
    use systems, only: sys
    use arithmetic, only: arith_names
    use types, only: field_evaluation_avail
    use representations, only: nquant, quant_chem
    use utils, only: iw_combo_simple, chemfun_avail
    character(len=*), intent(in) :: strid
    integer, intent(in) :: isys, ifield
    integer, intent(inout) :: nti
    logical, intent(inout) :: ttshown
    logical, intent(in), optional :: sameline
    logical :: changed

    integer :: j, n, ic, nti0
    integer :: map(0:nquant+size(arith_names,1)-1)
    logical :: good, ch
    character(len=:), allocatable :: str, tips, why
    type(field_evaluation_avail) :: av

    ! the value and the derivatives (nti = 0 to nquant-1), and their
    ! descriptions
    character(len=*,kind=c_char), parameter :: quant_combo = &
       "Value (f)" // c_null_char // "Gradient, x" // c_null_char // "Gradient, y" // c_null_char //&
       "Gradient, z" // c_null_char // "Gradient norm" // c_null_char // "Hessian, xx" // c_null_char //&
       "Hessian, xy" // c_null_char // "Hessian, xz" // c_null_char // "Hessian, yy" // c_null_char //&
       "Hessian, yz" // c_null_char // "Hessian, zz" // c_null_char // "Laplacian" // c_null_char
    character(len=*,kind=c_char), parameter :: quant_tips = &
       "Value of the field" // c_null_char // "x component of the gradient" // c_null_char //&
       "y component of the gradient" // c_null_char // "z component of the gradient" // c_null_char //&
       "Norm of the gradient" // c_null_char // "xx component of the Hessian" // c_null_char //&
       "xy component of the Hessian" // c_null_char // "xz component of the Hessian" // c_null_char //&
       "yy component of the Hessian" // c_null_char // "yz component of the Hessian" // c_null_char //&
       "zz component of the Hessian" // c_null_char // "Laplacian of the field" // c_null_char

    ! the entries: the properties, then the chemical functions
    nti0 = nti
    str = quant_combo
    tips = quant_tips
    do j = 0, nquant-1
       map(j) = j
    end do
    n = nquant
    good = sys(isys)%goodfield(ifield)
    if (good) then
       call sys(isys)%f(ifield)%eval_avail(av)
       do j = 1, size(arith_names,1)
          if (quant_chem(nquant+j) == 0) cycle
          if (.not.chemfun_avail(arith_names(j),sys(isys)%f(ifield),av,why)) cycle
          str = str // trim(arith_names(j)%name) // c_null_char
          tips = tips // trim(arith_names(j)%desc) // " (" // trim(arith_names(j)%name) // ")" // c_null_char
          map(n) = nquant + j
          n = n + 1
       end do
    end if

    ! the combo
    ic = 0
    do j = 0, n-1
       if (map(j) == nti) ic = j
    end do
    call iw_combo_simple(strid,str,ic,sameline=sameline,changed=ch,tooltips=tips,ttshown=ttshown)
    if (good .or. ch) nti = map(max(min(ic,n-1),0))
    changed = (nti /= nti0)

  end function quantity_combo

end submodule proc
