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

! Routines for the atomic properties window (the YT, BADER,
! HIRSHFELD, VORONOI and ISOSURFACE keywords, the INTEGRABLE list of
! the system, and the recipes for the files of the electronic
! structure programs).
submodule (windows) atprop
  use interfaces_cimgui
  use integration, only: imtype_yt, imtype_bader, imtype_hirshfeld, imtype_voronoi, imtype_isosurface,&
     imtype_bisect, int_multipole_label
  use systems, only: atprop_touch, atprop_reg_basins, atprop_reg_atoms, atprop_reg_iso,&
     atprop_store_regions, atprop_store_surfaces, atprop_region_word, atprop_basin_name,&
     atprop_basin_fields,&
     zsrc_default => atprop_zsrc_default,&
     zsrc_edited => atprop_zsrc_edited, zsrc_file => atprop_zsrc_file
  use param, only: bohrtoa
  implicit none

  ! the tables of results, for the write menu
  integer, parameter :: itable_results = 1
  integer, parameter :: itable_mpoles = 2
  integer, parameter :: itable_overlap = 3

  ! the kinds of property the form adds, in the order of its combo
  ! (from zero): the keywords of INTEGRABLE for a field (the
  ! multipoles take the highest l), and an arithmetic expression (the
  ! last)
  integer, parameter :: nkind = 8
  integer, parameter :: ikind_expr = nkind - 1
  integer, parameter :: ikind_mpoles = 5
  character(len=10), parameter :: kind_key(0:nkind-2) = (/"f         ","fval      ","gmod      ",&
     "lap       ","lapval    ","multipoles","overlap   "/)

  ! the smallest overlap population between two atoms that the
  ! results keep
  real*8, parameter :: overlap_minkeep = 1d-4

  ! the highest l of the multipoles that the table of multipoles
  ! shows, and that the form adds (a table has a limited number of
  ! columns: 64, less those of the regions)
  integer(c_int), parameter :: maxl_table = 6_c_int

  ! the columns of the table of results before the properties, and
  ! the most properties it shows (a table has a limited number of columns)
  integer, parameter :: ncol_attr = 4
  integer, parameter :: ncol_iso = 2 ! (the isosurface regions: their number and maximum)
  integer, parameter :: maxcol_prop = 50

  ! the smallest number of rows of the table of results
  integer, parameter :: minrow_results = 5

  ! the electrons integrated and those of the neutral atoms differ if
  ! they do by more than this number of electrons or this fraction,
  ! and always if by more than the last (a charged cell has to show)
  real*8, parameter :: nelec_tol_abs = 5d-2
  real*8, parameter :: nelec_tol_rel = 1d-3
  real*8, parameter :: nelec_tol_max = 5d-1

  ! the recipes, in the order of the combo of the form (from zero)
  integer, parameter :: irecipe_none = 0
  integer, parameter :: irecipe_vasp = 1
  integer, parameter :: irecipe_qe = 2
  integer, parameter :: irecipe_abinit = 3
  integer, parameter :: nrecipe = 3

  ! the files of the recipes (atprop_state%rfile). The first is the
  ! valence density, which is integrated, in all of them. VASP: the
  ! core and valence densities whose sum is the all-electron density,
  ! the reference field, and the pseudopotentials, with the valence
  ! electrons of the species (the spin density is the second block of
  ! the first file). Quantum ESPRESSO: the all-electron density, the
  ! pseudopotentials (several files, separated by null characters) or
  ! the output of pw.x, and the spin density. abinit: the all-electron
  ! valence density (the valence electrons are in the header of the
  ! valence density)
  integer, parameter :: islot_val = 1
  integer, parameter :: islot_aeccar0 = 2
  integer, parameter :: islot_aeccar2 = 3
  integer, parameter :: islot_potcar = 4
  integer, parameter :: islot_qeae = 2
  integer, parameter :: islot_qepsp = 3
  integer, parameter :: islot_qespin = 4
  integer, parameter :: islot_pawden = 2
  integer, parameter :: recipe_nslot(nrecipe) = (/4,4,2/) ! the number of files
  integer, parameter :: recipe_islot_zval(nrecipe) = (/islot_potcar,islot_qepsp,islot_val/) ! the file with the valence electrons
  integer, parameter :: recipe_islot_ae(2,nrecipe) = reshape((/islot_aeccar0,islot_aeccar2,&
     islot_qeae,0,islot_pawden,0/),(/2,nrecipe/)) ! the all-electron density (zero = no file)
  character(len=*), parameter :: recipe_ae_text(nrecipe) = [character(len=64) ::&
     "the AECCAR0 and the AECCAR2 (LAECHG = .TRUE. in the INCAR)",&
     "the all-electron density (pp.x with plot_num = 21, PAW only)",&
     "the all-electron valence density (prtden 2, PAW only)"]
  character(len=*), parameter :: recipe_psp_text(nrecipe) = [character(len=20) ::&
     "the POTCAR","the pseudopotentials",""] ! (not a file of its own in abinit)
  character(len=*), parameter :: recipe_val_text(nrecipe) = [character(len=52) ::&
     "CHGCAR","a cube or xsf file written by pp.x with plot_num = 0",&
     "the _DEN file, written with prtden 1 or more"]
  character(len=*), parameter :: slot_name(atprop_nslot,nrecipe) = reshape([character(len=20) ::&
     "CHGCAR","AECCAR0","AECCAR2","POTCAR",&
     "Valence density","All-electron density","Pseudopotentials","Spin density",&
     "_DEN","_PAWDEN","",""],(/atprop_nslot,nrecipe/))
  character(len=*), parameter :: slot_tip(atprop_nslot,nrecipe) = reshape([character(len=230) ::&
     "The valence density, which is integrated in the basins: the charge of an atom is its valence&
     & electrons less this integral. With ISPIN = 2, its second block is the spin density, whose&
     & integrals are the magnetic moments",&
     "The core density (LAECHG = .TRUE. in the INCAR). With the AECCAR2, it makes the all-electron&
     & density, whose basins are those of the atoms",&
     "The all-electron valence density (LAECHG = .TRUE. in the INCAR). With the AECCAR0, it makes the&
     & all-electron density, whose basins are those of the atoms",&
     "The pseudopotentials, for the valence electrons of the species (the Charges section)",&
     "The valence density, which is integrated in the basins: a cube or xsf file written by pp.x with&
     & plot_num = 0. The charge of an atom is its valence electrons less this integral",&
     "The all-electron density of a PAW calculation, whose basins are those of the atoms: a cube or xsf&
     & file written by pp.x with plot_num = 21",&
     "The valence electrons of the species (the Charges section): the UPF files of the pseudopotentials&
     & (several can be chosen) or the output of pw.x",&
     "The spin density of a spin-polarized calculation: a cube or xsf file written by pp.x with&
     & plot_num = 6. Its integrals in the basins are the magnetic moments of the atoms (Bohr&
     & magnetons)",&
     "The valence density (prtden 1 or more), which is integrated in the basins: the charge of an atom&
     & is its valence electrons, which are read from this file, less this integral",&
     "The all-electron valence density of a PAW calculation (prtden 2). With the core of the atoms&
     & added, its basins are those of the atoms",&
     "",""],(/atprop_nslot,nrecipe/))

  ! the names that Find Files looks for in the Quantum ESPRESSO recipe
  character(len=*), parameter :: qe_name_val = "rho.cube"
  character(len=*), parameter :: qe_name_ae = "rhoae.cube"
  character(len=*), parameter :: qe_name_spin = "rhospin.cube"

  ! the end of the name of the all-electron valence density of abinit
  character(len=*), parameter :: abinit_name_ae = "_PAWDEN"

  ! the methods, in the order of the combo of the form (from zero).
  ! The first two find the basins of the attractors of the reference
  ! field; in the next three the regions are the atoms, whatever the
  ! reference field is; the next integrates the regions inside the
  ! isosurfaces of the reference field. Those work on the grid of the
  ! reference field. The last finds the basins of the attractors of
  ! a reference field that is not a grid, by bisection. The two
  ! Hirshfeld methods take a reference field that is not a grid too,
  ! which they integrate on a mesh of points around the atoms
  integer, parameter :: imethod_yt = 0
  integer, parameter :: imethod_bader = 1
  integer, parameter :: imethod_hirsh = 2
  integer, parameter :: imethod_hirshi = 3
  integer, parameter :: imethod_voronoi = 4
  integer, parameter :: imethod_iso = 5
  integer, parameter :: imethod_bisect = 6
  character(len=*), parameter :: method_names(0:6) = [character(len=24) ::&
     "Yu-Trinkle","Bader (Henkelman et al.)","Hirshfeld","Hirshfeld-I","Voronoi","Isosurface regions",&
     "Bisection"]
  ! the smallest tolerance of the Hirshfeld-I iteration (electrons)
  real*8, parameter :: hirsh_tol_min = 1d-12
  ! the method of the integration module (imtype_*) for each of them
  integer, parameter :: method_imtype(0:6) = (/imtype_yt,imtype_bader,imtype_hirshfeld,imtype_hirshfeld,&
     imtype_voronoi,imtype_isosurface,imtype_bisect/)
  ! and what its regions are (atprop_reg_*, systems)
  integer, parameter :: method_ireg(0:6) = (/atprop_reg_basins,atprop_reg_basins,atprop_reg_atoms,&
     atprop_reg_atoms,atprop_reg_atoms,atprop_reg_iso,atprop_reg_basins/)
  ! bisection: the rays per atom offered (Lebedev quadratures), and
  ! the evaluations of the reference field that a ray takes, more or
  ! less (the gradient path of every step of its bisection), for the
  ! estimate of the cost
  integer, parameter :: bisect_nrays(0:6) = (/110,194,302,590,1202,2702,4802/)
  real*8, parameter :: bisect_evals_ray = 1800d0
  ! and the most nodes of its Gauss-Legendre grid in each angle (the
  ! integration has work arrays with the size of their product)
  integer(c_int), parameter :: bisect_maxnodes = 200_c_int

  ! the kinds of integrable property (itype_*, systemmod)
  character(len=22), parameter :: itype_desc(13) = (/&
     "Volume                ","Field value           ","Valence field         ",&
     "Gradient norm         ","Laplacian             ","Valence Laplacian     ",&
     "Expression            ","Multipoles            ","Delocalization indices",&
     "Delocalization indices","Delocalization indices","Delocalization indices",&
     "Overlap populations   "/)

  !xx! private procedures
  ! function recipe_guess(isys) result(irecipe)
  ! function is_ppx_cube(file)
  ! subroutine recipe_find_files(w,isys)
  ! subroutine qein_upf_files(file,list)
  ! function method_basins(imethod)
  ! function method_atoms(imethod)
  ! function recipe_reason(w) result(reason)
  ! function recipe_hasae(w) result(hasae)
  ! subroutine recipe_setup(w,isys,note,errmsg)
  ! subroutine recipe_core(isys,zc,unknown,nocore)
  ! subroutine recipe_check_structure(isys,irecipe,file,errmsg)
  ! subroutine recipe_field(isys,irecipe,file,anycore,zc,id,errmsg,isnew,iblk)
  ! subroutine read_zval_files(isys,files,keepedited,errmsg,okmsg)
  ! function run_reason(isys,imethod,selected) result(reason)
  ! subroutine method_fit(w,isys)
  ! function method_onmesh(isys,imethod) result(onmesh)
  ! function method_fits(isys,imethod) result(ok)
  ! subroutine mesh_results(isys,acc,bas,res)
  ! function bisect_gauleg_rays(ntheta,nphi) result(n)
  ! subroutine bisect_quadrature(w,meth,ntheta,nphi,np,nrays,label)
  ! subroutine bisect_atoms(isys,selected,cplist,rows)
  ! subroutine bisect_expand(isys,rows,bas0,res0,bas,res)
  ! function zval_default(isys,itype,fid,is,fromzpsp,guess) result(zval)
  ! function cell(icol)
  ! function method_name(imethod) result(str)
  ! function prop_kind_name(itype) result(str)
  ! subroutine bisect_skip(isys,res)
  ! subroutine overlap_pairs(isys,x,res,o)
  ! function value_str(x) result(str)
  ! subroutine store_results(r,isys,bas,res)
  ! function view_real(iview) result(ok)
  ! function basin_object(sc,isys,i,nosurf) result(irep)
  ! subroutine basin_show(isys,iview,i,errmsg)
  ! subroutine basin_hide(isys,i,iview)
  ! function system_scene(isys,k) result(sc)
  ! subroutine basin_surfaces_autonamed(isys,uids)
  ! subroutine basin_surfaces_update(isys,autonamed)
  ! subroutine basins_apply(w,isys,iview,irow,on,iall)

contains

  !> Draw the contents of the atomic properties window: the reference
  !> field of the system, its list of integrable properties, the
  !> method that divides the cell in regions on the grid of the
  !> reference field (the basins of its attractors: YT, BADER; the
  !> atoms: HIRSHFELD, VORONOI; the regions inside its isosurfaces:
  !> ISOSURFACE), and the properties integrated in them.
  module subroutine draw_atprop(w)
    use systems, only: sys, sysc, sys_init, ok_system, atprop_results, atprop_current, atprop_charge_column,&
       atprop_region_charge, atprop_charges_unset, atprop_names, field_cost
    use fieldmod, only: type_grid
    use systemmod, only: itype_v, itype_f, itype_fval, itype_expr, itype_mpoles
    use utils, only: iw_text, iw_button, iw_tooltip, iw_close_event, iw_setpos_bottomright, duration_string,&
       iw_separatortext, iw_combo_simple, iw_checkbox, iw_field_combo, iw_calcwidth, iw_calcheight, iw_begintabitem,&
       iw_inputtext, iw_inputint, iw_intstepper, iw_dragfloat_real8, iw_expression_helper, iw_exprctx_field, iw_table_column,&
       iw_table_headers_row, iw_cell_right, iw_close_button, file_name_dir, file_name_base
    use gui_main, only: g
    use tools_io, only: string
    class(window), intent(inout), target :: w

    logical :: doquit, goodsys, syschanged
    ! there are results for the geometry of the system; they are
    ! isosurface regions
    logical :: hasres, isores
    integer :: isys, iview, idum
    character(len=:), allocatable :: reason, jreason, zerrmsg, zokmsg
    ! the properties that can be the number of electrons (the columns
    ! of the results, or the properties of the system if there are no
    ! results): their names, kinds and fields;
    ! the one in use (0 = none), the one the user chose (0 = none),
    ! the one the window would choose, and the column of the results
    ! with the electrons (0 = none)
    integer :: nc, icand, isel, iauto, jq
    ! the region whose check box was clicked (0 = none) and its new
    ! state; all the regions are to be shown (1) or hidden (-1)
    integer :: ibasrow, ibasall
    logical :: bason
    character(len=10), allocatable :: cname(:)
    integer, allocatable :: ctype(:), cfid(:)

    logical, save :: ttshown = .false. ! tooltip flag

    ! this window operates on the system shown by its anchor view
    doquit = .not.w%anchor(iview,isys,syschanged)
    goodsys = .not.doquit
    if (goodsys) goodsys = ok_system(isys,sys_init)

    ! initialize the state on the first pass
    if (w%firstpass) then
       w%ap = atprop_state()
       w%errmsg = ""
       w%okmsg = ""
    end if

    reason = "There is no system"
    jreason = reason
    hasres = .false.
    isores = .false.
    if (goodsys) then
       ! a new system: the form that adds a property starts again;
       ! the options of the method stay
       if (.not.w%ap%sys%is(isys) .or. syschanged) then
          call w%ap%sys%set(isys)
          w%ap%pkind = 0
          w%ap%pname = ""
          w%ap%pexpr = ""
          w%ap%pexprerr = ""
          call w%ap%pfref%set(sys(isys),sys(isys)%iref)
          ! the recipe of the program that wrote the file of the
          ! system, if its files are next to it
          w%ap%irecipe = recipe_guess(isys)
          call recipe_find_files(w,isys)
          ! (a recipe loads grids: the bisection of the last system is
          ! no reason against it)
          if (w%ap%irecipe /= irecipe_none .and. w%ap%imethod == imethod_bisect) w%ap%imethod = imethod_yt
          if (len(recipe_reason(w)) > 0) w%ap%irecipe = irecipe_none
          call method_fit(w,isys)
          w%errmsg = ""
          w%okmsg = ""
          if (allocated(w%oktext)) deallocate(w%oktext)
          w%oktext_set = .false.
       end if
       ! the results of the system, if they are those of its geometry
       ! now (they are kept: an undo may go back to theirs)
       hasres = atprop_current(isys)
       isores = hasres .and. sysc(isys)%atprop%r%ireg == atprop_reg_iso
       ! (a message about results that are not shown any more)
       if (.not.hasres) w%okmsg = ""
       ! the reference field, if the field of the form is gone
       if (.not.w%ap%pfref%ok(sys(isys))) call w%ap%pfref%set(sys(isys),sys(isys)%iref)

       ! the system
       call iw_text("System",highlight=.true.)
       call iw_text(string(isys) // ": " // trim(sysc(isys)%seed%name),sameline=.true.)

       ! the sections; a recipe sets the reference field and the
       ! properties, so their sections are not shown with one
       call draw_recipe()
       if (w%ap%irecipe == irecipe_none) then
          call draw_field()
          call draw_props()
       end if
       call draw_method()
       call setup_charges()
       if (w%ap%imethod /= imethod_iso) call draw_charges()
       if (w%ap%irecipe == irecipe_none) then
          reason = run_reason(isys,w%ap%imethod,w%ap%bis_selected)
       else
          reason = recipe_reason(w)
       end if
       jreason = ""
       if (.not.hasres) then
          jreason = "There are no results to write"
       elseif (isores) then
          jreason = "The isosurface regions are not written to a JSON file"
       elseif (.not.allocated(sysc(isys)%atprop%r%json)) then
          jreason = "There is no JSON file for these results: the bisection method and the Hirshfeld&
             & methods on a mesh do not write one, and a scene file does not keep that of the other&
             & methods (calculate again)"
       end if
       ibasrow = 0
       ibasall = 0
       bason = .false.
       call draw_results(sysc(isys)%atprop%r)
       if (ibasrow > 0 .or. ibasall /= 0) call basins_apply(w,isys,iview,ibasrow,bason,ibasall)

       ! the messages, whichever section is open
       if (len_trim(w%errmsg) > 0) then
          call iw_text(w%errmsg,danger=.true.,wrap=.true.)
       elseif (len_trim(w%okmsg) > 0) then
          call iw_text(w%okmsg,wrap=.true.)
       end if

       ! the JSON file, with the name chosen in the dialog
       if (w%oktext_set) call write_json(sysc(isys)%atprop%r)

       ! the file chosen in the dialog: the valence electrons (several
       ! files), or a file of the recipe
       if (w%okfile_set .and. w%okfile_read) then
          if (w%itoken >= 1 .and. w%itoken <= atprop_nslot) then
             w%ap%rfile(w%itoken)%s = trim(w%okfile)
             w%errmsg = ""
             w%okmsg = ""
          else
             call read_zval_files(isys,trim(w%okfile),.false.,zerrmsg,zokmsg)
             w%errmsg = zerrmsg
             w%okmsg = zokmsg
          end if
       end if
    end if
    w%oktext_set = .false.
    w%okfile_set = .false.
    w%okfile_read = .false.

    ! bottom row: calculate, write the JSON file, close
    call iw_setpos_bottomright(len("Calculate") + len("Write JSON...") + len("Close"),3)
    if (iw_button("Calculate##atpropcalc",danger=.true.,disabled=(len(reason) > 0))) call request_job()
    if (len(reason) > 0) then
       call iw_tooltip(reason,ttshown,whendisabled=.true.)
    else
       call iw_tooltip("Find the regions of the method chosen (the basins of the attractors of the&
          & reference field, the atoms or the regions inside its isosurfaces) and integrate the&
          & properties of the list in them (Esc cancels the calculation; a bisection can take long:&
          & see its cost in the Method section first). With a recipe, its files&
          & are loaded first and it sets the reference field and the properties. The whole report,&
          & as the keyword of the method writes it, goes to the output console",ttshown)
    end if
    if (iw_button("Write JSON...##atpropjson",sameline=.true.,disabled=(len(jreason) > 0))) then
       if (.not.allocated(w%oktext)) w%oktext = okfile_default(isys,"atprop","json")
       idum = stack_create_window(wintype_dialog,.true.,wpurp_dialog_savetextfile,idparent=w%id,orraise=-1,&
          dialog_title="Write Atomic Properties",dialog_filter="JSON (*.json) {.json}")
    end if
    if (len(jreason) > 0) then
       call iw_tooltip(jreason,ttshown,whendisabled=.true.)
    else
       call iw_tooltip("Write the structure, the reference field, the attractors and the integrated&
          & properties of the last calculation to a JSON file (the JSON option of the keyword of&
          & the method)",ttshown)
    end if
    if (iw_button("Close",sameline=.true.)) doquit = .true.

    ! exit if focused and received the close keybinding
    if (iw_close_event(w%focused(),okcloses=.false.)) doquit = .true.

    ! quit = close the window
    if (doquit) call w%end()

  contains

    !> The Recipe section: the files of an electronic structure
    !> program, from which Calculate loads the fields and sets the
    !> reference field, the properties and the valence electrons.
    subroutine draw_recipe()
      integer :: k, j, iclear
      integer(c_int) :: tflags
      character(kind=c_char,len=:), allocatable, target :: str1
      character(len=:), allocatable :: dir, shown, rest, filter
      logical :: multi
      type(ImVec2) :: sz0
      logical :: ch

      call iw_separatortext("Recipe",w%ap%sec(atprop_sec_recipe))
      if (.not.w%ap%sec(atprop_sec_recipe)%open) return

      call iw_text("Recipe",alignframe=.true.)
      call iw_combo_simple("##atproprecipe","None" // c_null_char // "VASP" // c_null_char //&
         "Quantum ESPRESSO" // c_null_char // "abinit" // c_null_char,w%ap%irecipe,sameline=.true.,&
         changed=ch,tooltips=&
         "No recipe: the reference field and the properties are those of the system, set in the&
         & sections below" // c_null_char //&
         "Charges from the files of a VASP calculation. Calculate loads them as fields of the system&
         & (a file that is loaded already is not loaded again), makes the all-electron density&
         & (AECCAR0 + AECCAR2, written with LAECHG = .TRUE.) the reference field, integrates the&
         & valence density (CHGCAR) in its basins and reads the valence electrons of the species&
         & from the POTCAR. The list of properties becomes the volume, the valence electrons and, in&
         & a calculation with ISPIN = 2, the magnetic moments (the spin density of the CHGCAR)" //&
         c_null_char //&
         "Charges from the files of a Quantum ESPRESSO calculation. Calculate loads them as fields of&
         & the system (a file that is loaded already is not loaded again), makes the all-electron&
         & density (pp.x with plot_num = 21) the reference field, integrates the valence density (pp.x&
         & with plot_num = 0) in its basins and reads the valence electrons of the species from the&
         & pseudopotentials or the output of pw.x. The list of properties becomes the volume, the&
         & valence electrons and, with the spin density (pp.x with plot_num = 6), the magnetic&
         & moments" // c_null_char //&
         "Charges from the files of an abinit calculation. Calculate loads them as fields of the system&
         & (a file that is loaded already is not loaded again), makes the all-electron valence density&
         & (_PAWDEN, written with prtden 2) with the core of the atoms added the reference field,&
         & integrates the valence density (_DEN) in its basins and reads the valence electrons of the&
         & species from the _DEN. The list of properties becomes the volume and the valence electrons"&
         // c_null_char)
      if (ch) then
         w%errmsg = ""
         w%okmsg = ""
         if (w%ap%irecipe /= irecipe_none) call recipe_find_files(w,isys)
      end if
      if (w%ap%irecipe == irecipe_none) return

      ! the files
      dir = ""
      if (allocated(sysc(isys)%fullname)) dir = file_name_dir(sysc(isys)%fullname)
      iclear = 0
      tflags = ImGuiTableFlags_None
      tflags = ior(tflags,ImGuiTableFlags_NoSavedSettings)
      tflags = ior(tflags,ImGuiTableFlags_RowBg)
      tflags = ior(tflags,ImGuiTableFlags_Borders)
      tflags = ior(tflags,ImGuiTableFlags_SizingFixedFit)
      str1 = "##atproprecipetable" // c_null_char
      sz0%x = 0._c_float
      sz0%y = 0._c_float
      if (igBeginTable(c_loc(str1),3,tflags,sz0,0._c_float)) then
         call iw_table_column("File",id=0_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
         call iw_table_column("Path",id=1_c_int,flags=ImGuiTableColumnFlags_WidthStretch)
         call iw_table_column("(choose)",id=2_c_int,flags=ior(ImGuiTableColumnFlags_WidthFixed,&
            ImGuiTableColumnFlags_NoHeaderLabel))
         call iw_table_headers_row()
         do k = 1, recipe_nslot(w%ap%irecipe)
            call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
            if (igTableSetColumnIndex(0_c_int)) then
               call iw_text(trim(slot_name(k,w%ap%irecipe)),alignframe=.true.)
               call iw_tooltip(trim(slot_tip(k,w%ap%irecipe)),ttshown)
            end if
            if (igTableSetColumnIndex(1_c_int)) then
               if (len(w%ap%rfile(k)%s) == 0) then
                  call iw_text("none",disabled=.true.,alignframe=.true.)
               else
                  ! the files of the row (separated by null characters);
                  ! one in the directory of the system shows its name only
                  shown = ""
                  rest = w%ap%rfile(k)%s
                  do while (len(rest) > 0)
                     j = index(rest,c_null_char)
                     if (j == 0) j = len(rest) + 1
                     if (j > 1) then
                        if (len(shown) > 0) shown = shown // ", "
                        if (len(dir) > 0 .and. file_name_dir(rest(1:j-1)) == dir) then
                           shown = shown // file_name_base(rest(1:j-1))
                        else
                           shown = shown // rest(1:j-1)
                        end if
                     end if
                     rest = rest(min(j+1,len(rest)+1):)
                  end do
                  call iw_text(shown,alignframe=.true.)
                  call iw_tooltip(shown,ttshown)
               end if
            end if
            if (igTableSetColumnIndex(2_c_int)) then
               if (iw_button("Browse...##atproprbrowse" // string(k))) then
                  multi = .false.
                  if (w%ap%irecipe == irecipe_vasp) then
                     filter = "VASP (CHGCAR AECCAR POTCAR){(CHGCAR|CHG|AECCAR0|AECCAR2|POTCAR)}"
                  elseif (w%ap%irecipe == irecipe_abinit) then
                     filter = "abinit (DEN PAWDEN){(_DEN$|_PAWDEN$)}"
                  elseif (k == islot_qepsp) then
                     filter = "Pseudopotentials and pw.x output (UPF out){.UPF,.upf,.out}"
                     multi = .true.
                  else
                     filter = "Density on a grid (cube xsf){.cube,.xsf}"
                  end if
                  idum = stack_create_window(wintype_dialog,.true.,wpurp_dialog_openonefilemodal,&
                     idparent=w%id,itoken=k,dialog_filter=filter)
                  if (idum > 0) win(idum)%dialog_multi = multi
               end if
               call iw_tooltip("Choose this file",ttshown)
               call igSameLine(0._c_float,-1._c_float)
               call igSetCursorPosY(igGetCursorPosY() + g%Style%FramePadding%y)
               if (iw_close_button("##atproprclear" // string(k))) iclear = k
               call iw_tooltip("Do not use this file",ttshown)
            end if
         end do
         call igEndTable()
      end if
      if (iclear > 0) then
         w%ap%rfile(iclear)%s = ""
         w%errmsg = ""
      end if
      if (iw_button("Find Files##atproprfind")) then
         call recipe_find_files(w,isys)
         w%errmsg = ""
      end if
      call iw_tooltip("Look for the files in the directory of the file of the system",ttshown)

      ! what the recipe does without the files that are not needed
      if (method_atoms(w%ap%imethod)) then
         if (recipe_hasae(w)) &
            call iw_text("With this method, the regions are the atoms and the reference field is the&
            & valence density: the all-electron density is not used.",disabled=.true.,wrap=.true.)
      elseif (.not.recipe_hasae(w)) then
         call iw_text("Without " // trim(recipe_ae_text(w%ap%irecipe)) // ", the basins are those of the&
            & valence density with the core of the atoms added, which needs the valence electrons of the&
            & species.",disabled=.true.,wrap=.true.)
      end if
      if (recipe_islot_zval(w%ap%irecipe) /= islot_val .and.&
         len(w%ap%rfile(recipe_islot_zval(w%ap%irecipe))%s) == 0) &
         call iw_text("Without " // trim(recipe_psp_text(w%ap%irecipe)) // ", the valence electrons of&
         & the species are those of the Charges section.",disabled=.true.,wrap=.true.)

    end subroutine draw_recipe

    !> The Reference field section: the reference field of the
    !> system, whose attractors and basins are the ones integrated.
    subroutine draw_field()
      integer :: iref
      logical :: okmethod

      call iw_separatortext("Reference field",w%ap%sec(atprop_sec_field))
      if (.not.w%ap%sec(atprop_sec_field)%open) return

      call iw_text("Field",alignframe=.true.)
      iref = sys(isys)%iref
      if (iw_field_combo("##atpropref",isys,iref,width=iw_calcwidth(30,1),&
         nonestr="<field not available>",sameline=.true.)) then
         call sys(isys)%set_reference(iref,.false.)
         call w%ap%pfref%set(sys(isys),sys(isys)%iref)
         call method_fit(w,isys)
         w%errmsg = ""
         w%okmsg = ""
      end if
      call iw_tooltip("The reference field of the system: the properties are integrated in the basins&
         & of its attractors (the atoms, for an electron density). The Bisection method is for a field&
         & that is not a grid, the Hirshfeld methods take both, and the other methods integrate on&
         & the grid of a field that is one.&
         & Choosing a field here makes it the reference field of the system, as in the tree,&
         & and its lists of integrable and point properties start again",ttshown)
      iref = sys(isys)%iref
      if (sys(isys)%goodfield(iref,type=type_grid)) then
         call iw_text(string(sys(isys)%f(iref)%grid%n(1)) // " x " // string(sys(isys)%f(iref)%grid%n(2)) //&
            " x " // string(sys(isys)%f(iref)%grid%n(3)) // " points",disabled=.true.,gap=.true.)
         if (sys(isys)%f(iref)%grid%partial) &
            call iw_text("Does not span the cell",danger=.true.,gap=.true.)
      else
         ! (the bisection and the Hirshfeld methods on a mesh take it)
         okmethod = (w%ap%imethod == imethod_bisect) .or. method_onmesh(isys,w%ap%imethod)
         call iw_text("Not a grid",danger=.not.okmethod,disabled=okmethod,gap=.true.)
      end if

    end subroutine draw_field

    !> The Properties section: the list of integrable properties of
    !> the system (INTEGRABLE), with a button that removes each, and
    !> the form that adds one.
    subroutine draw_props()
      integer :: k, idel, fid, ifield, n0
      integer(c_int) :: tflags
      character(kind=c_char,len=:), allocatable, target :: str1
      character(len=:), allocatable :: suffix, sfield, skind, lexpr, lname, line, lerr
      type(ImVec2) :: sz0
      logical :: ldum, echanged, clicked

      call iw_separatortext("Properties",w%ap%sec(atprop_sec_props))
      if (.not.w%ap%sec(atprop_sec_props)%open) return
      if (.not.allocated(sys(isys)%propi)) then
         call iw_text("The system has no reference field",disabled=.true.)
         return
      end if

      ! the list
      idel = 0
      tflags = ImGuiTableFlags_None
      tflags = ior(tflags,ImGuiTableFlags_NoSavedSettings)
      tflags = ior(tflags,ImGuiTableFlags_RowBg)
      tflags = ior(tflags,ImGuiTableFlags_Borders)
      tflags = ior(tflags,ImGuiTableFlags_SizingFixedFit)
      str1 = "##atpropproptable" // c_null_char
      sz0%x = 0._c_float
      sz0%y = 0._c_float
      if (igBeginTable(c_loc(str1),4,tflags,sz0,0._c_float)) then
         call iw_table_column("Name",id=0_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
         call iw_table_column("Kind",id=1_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
         call iw_table_column("Field",id=2_c_int,flags=ImGuiTableColumnFlags_WidthStretch)
         call iw_table_column("(delete)",id=3_c_int,flags=ior(ImGuiTableColumnFlags_WidthFixed,&
            ImGuiTableColumnFlags_NoHeaderLabel))
         call iw_table_headers_row()
         do k = 1, sys(isys)%npropi
            if (.not.sys(isys)%propi(k)%used) cycle
            suffix = "atpropprop" // string(k)
            call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
            if (igTableSetColumnIndex(0_c_int)) &
               call iw_text(trim(sys(isys)%propi(k)%prop_name),alignframe=.true.)
            if (igTableSetColumnIndex(1_c_int)) then
               skind = prop_kind_name(sys(isys)%propi(k)%itype)
               if (sys(isys)%propi(k)%itype == itype_mpoles) &
                  skind = skind // " (Lmax " // string(sys(isys)%propi(k)%lmax) // ")"
               call iw_text(skind,alignframe=.true.)
            end if
            if (igTableSetColumnIndex(2_c_int)) then
               if (sys(isys)%propi(k)%itype == itype_v) then
                  call iw_text("--",disabled=.true.,alignframe=.true.)
               elseif (sys(isys)%propi(k)%itype == itype_expr) then
                  call iw_text(trim(sys(isys)%propi(k)%expr),alignframe=.true.)
               else
                  fid = sys(isys)%propi_field(k)
                  if (sys(isys)%goodfield(fid)) then
                     sfield = string(fid) // ": " // trim(sys(isys)%f(fid)%name)
                     if (fid == sys(isys)%iref) sfield = sfield // " (reference)"
                     call iw_text(sfield,alignframe=.true.)
                  else
                     call iw_text("<field not available>",danger=.true.,alignframe=.true.)
                  end if
               end if
            end if
            if (igTableSetColumnIndex(3_c_int)) then
               ! the close icon is one line of text high: centered on the row frames
               call igSetCursorPosY(igGetCursorPosY() + g%Style%FramePadding%y)
               if (iw_close_button("##" // suffix // "del")) idel = k
               call iw_tooltip("Remove this property from the list of the system",ttshown)
            end if
         end do
         call igEndTable()
      end if
      if (idel > 0) then
         call sys(isys)%delete_integprop(idel)
         w%errmsg = ""
      end if

      ! the form that adds a property: its kind and field
      call iw_text("New",alignframe=.true.)
      call iw_combo_simple("##atpropkind","Field value" // c_null_char // "Valence field" // c_null_char //&
         "Gradient norm" // c_null_char // "Laplacian" // c_null_char // "Valence Laplacian" // c_null_char //&
         "Multipoles" // c_null_char // "Overlap populations" // c_null_char // "Expression" // c_null_char,&
         w%ap%pkind,sameline=.true.,tooltips=&
         "The value of the field, with the core density if the field has one (F)" // c_null_char //&
         "The value of the field, without the core density (FVAL)" // c_null_char //&
         "The norm of the gradient of the field (GMOD)" // c_null_char //&
         "The Laplacian of the field (LAP)" // c_null_char //&
         "The Laplacian of the field, without the core density (LAPVAL)" // c_null_char //&
         "The multipole moments of the field in each basin, about its attractor (MULTIPOLES)" // c_null_char //&
         "The Hirshfeld overlap populations (bond orders) of the pairs of atoms: the integral of the field&
         & times the weights of both atoms. Only the Hirshfeld methods on a grid calculate them&
         & (OVERLAP)" // c_null_char //&
         "An arithmetic expression of the fields of the system" // c_null_char,ttshown=ttshown)
      call iw_tooltip("The kind of property to add: a function of a field, or an arithmetic&
         & expression of the fields of the system. The property is integrated in the basins of the&
         & reference field: the integral of an electron density is the number of electrons of&
         & each atom",ttshown)
      if (w%ap%pkind /= ikind_expr) then
         call iw_text("Field",alignframe=.true.,gap=.true.)
         ifield = w%ap%pfref%id
         if (iw_field_combo("##atpropfield",isys,ifield,width=iw_calcwidth(26,1),&
            nonestr="<field not available>",sameline=.true.)) call w%ap%pfref%set(sys(isys),ifield)
         call iw_tooltip("The field of the new property. It can be any field of the system: the&
            & fields on a grid with the same number of points as the reference field are&
            & integrated as they are, and the others are evaluated at its points",ttshown)
      end if

      ! its name and expression
      echanged = .false.
      call iw_text("Name",alignframe=.true.)
      ldum = iw_inputtext("##atpropname",bufsize=11,textf=w%ap%pname,width=10,sameline=.true.)
      call iw_tooltip("Name of the new property in the tables (at most 10 characters, no spaces).&
         & If empty, the property is named after its field and kind, or its expression",ttshown)
      if (w%ap%pkind == ikind_mpoles) then
         call iw_text("Lmax",alignframe=.true.,gap=.true.)
         ldum = iw_intstepper("atproplmax",w%ap%plmax,minval=0_c_int,maxval=maxl_table,sameline=.true.)
         call iw_tooltip("The highest order l of the multipoles: 0 is the integral of the field, 1 adds&
            & the dipole, 2 the quadrupole. The Yu-Trinkle, Bader, Voronoi and isosurface methods&
            & calculate them; the Hirshfeld methods and the bisection do not",ttshown)
      end if
      if (w%ap%pkind == ikind_expr) then
         call iw_text("Expression",alignframe=.true.,gap=.true.)
         echanged = iw_inputtext("##atpropexpr",bufsize=mlen-1,textf=w%ap%pexpr,width=26,sameline=.true.)
         call iw_tooltip("Arithmetic expression of the fields of the system (for instance,&
            & ""$1 - $2""), evaluated at the points of the grid of the reference field",ttshown)
         if (iw_expression_helper("##atpropexprhelp",isys,iw_exprctx_field,textf=w%ap%pexpr,&
            ttshown=ttshown)) echanged = .true.
      end if
      clicked = iw_button("Add##atpropadd",sameline=.true.)
      call iw_tooltip("Add the property to the list of the system",ttshown)

      ! check the expression as it is typed
      if (w%ap%pkind == ikind_expr) then
         if (echanged) then
            w%ap%pexprerr = ""
            if (len_trim(w%ap%pexpr) > 0) then
               call sys(isys)%check_expression(trim(w%ap%pexpr),lerr)
               w%ap%pexprerr = lerr
            end if
         end if
         if (len_trim(w%ap%pexpr) > 0) then
            if (len_trim(w%ap%pexprerr) > 0) then
               call iw_text(trim(w%ap%pexprerr),danger=.true.,wrap=.true.)
            else
               call iw_text("valid expression",disabled=.true.)
            end if
         end if
      end if
      if (.not.clicked) return

      ! the INTEGRABLE line of the property
      lname = trim(adjustl(w%ap%pname))
      if (index(lname," ") > 0) then
         w%errmsg = "The name of the property must be a single word"
         return
      end if
      if (w%ap%pkind == ikind_expr) then
         lexpr = trim(adjustl(w%ap%pexpr))
         if (len(lexpr) == 0) then
            w%errmsg = "The expression of the property is empty"
            return
         end if
         call sys(isys)%check_expression(lexpr,lerr)
         if (len_trim(lerr) > 0) then
            w%errmsg = "Invalid expression: " // trim(lerr)
            return
         end if
         if (index(lexpr,'"') == 0) then
            line = '"' // lexpr // '"'
         elseif (index(lexpr,"'") == 0) then
            line = "'" // lexpr // "'"
         else
            w%errmsg = "The expression cannot have both single and double quotes"
            return
         end if
      else
         ifield = w%ap%pfref%id
         if (.not.sys(isys)%goodfield(ifield)) then
            w%errmsg = "The field of the property is not available"
            return
         end if
         line = string(ifield) // " " // trim(kind_key(w%ap%pkind))
         if (w%ap%pkind == ikind_mpoles) line = line // " " // string(max(0_c_int,min(w%ap%plmax,maxl_table)))
      end if

      ! add it, with its name
      n0 = sys(isys)%npropi
      call sys(isys)%new_integrable_string(line,lerr)
      if (len_trim(lerr) > 0 .or. sys(isys)%npropi /= n0 + 1) then
         w%errmsg = "Could not add the property"
         if (len_trim(lerr) > 0) w%errmsg = w%errmsg // ": " // trim(lerr)
         return
      end if
      if (len(lname) > 0) sys(isys)%propi(sys(isys)%npropi)%prop_name = lname
      w%errmsg = ""
      w%ap%pname = ""
      if (w%ap%pkind == ikind_expr) then
         w%ap%pexpr = ""
         w%ap%pexprerr = ""
      end if

    end subroutine draw_props

    !> The Method section: the method that divides the cell in regions
    !> on the grid of the reference field, and the regions of the
    !> isosurface method. More: the attractors that are not atoms (YT,
    !> BADER), or the iteration of Hirshfeld-I. For a reference field
    !> that is not a grid, the bisection method and its rays.
    subroutine draw_method()
      logical :: ldum, hasmore, onmesh
      logical :: nomethod(lbound(method_names,1):ubound(method_names,1))
      integer :: k, ihl
      character(kind=c_char,len=:), allocatable :: stropt

      ! (a recipe makes its grid the reference field: no mesh)
      onmesh = (w%ap%irecipe == irecipe_none)
      if (onmesh) onmesh = method_onmesh(isys,w%ap%imethod)
      hasmore = method_basins(w%ap%imethod) .or. w%ap%imethod == imethod_hirshi .or. onmesh
      call iw_separatortext("Method",w%ap%sec(atprop_sec_method),hasmore=hasmore)
      if (.not.w%ap%sec(atprop_sec_method)%open) return

      call iw_text("Method",alignframe=.true.)
      stropt = ""
      do k = lbound(method_names,1), ubound(method_names,1)
         stropt = stropt // trim(method_names(k)) // c_null_char
      end do
      ! the methods that cannot run are greyed out: those that cannot
      ! take the reference field or, with a recipe, which loads the
      ! grids of the charges of the atoms, the bisection and the
      ! isosurface regions (recipe_reason)
      do k = lbound(method_names,1), ubound(method_names,1)
         if (w%ap%irecipe /= irecipe_none) then
            nomethod(k) = (k == imethod_bisect .or. k == imethod_iso)
         else
            nomethod(k) = .not.method_fits(isys,k)
         end if
      end do
      call iw_combo_simple("##atpropmethod",stropt,w%ap%imethod,sameline=.true.,disabled=nomethod,tooltips=&
         "The method of Yu and Trinkle (YT): every point of the grid is shared between the basins&
         & of the attractors of the reference field, with weights calculated from the flux of its&
         & gradient to the neighbors of the point. More accurate than the method of Henkelman et&
         & al. for a given grid" // c_null_char //&
         "The on-grid method of Henkelman et al. (BADER): every point of the grid belongs to the&
         & basin of the maximum of the reference field that the gradient path from it reaches.&
         & Uses less memory" // c_null_char //&
         "The Hirshfeld partition (HIRSHFELD): every point of the grid is shared between the atoms&
         & in proportion to the densities of the free neutral atoms at the point. The reference&
         & field gives the grid only. If the reference field is not a grid, it is the electron&
         & density, and it is integrated on a mesh of points around the atoms: only its integral&
         & and the volume" // c_null_char //&
         "The iterative Hirshfeld partition (HIRSHFELD ITERATIVE): as Hirshfeld, but the free atoms&
         & have the populations that the partition of the reference field gives them, found by&
         & iteration. The reference field has to be the electron density; if it is a valence&
         & density, with its pseudopotential charges (ZPSP). If it is not a grid, it is integrated&
         & on a mesh of points around the atoms: only its integral and the volume" // c_null_char //&
         "The Voronoi partition (VORONOI): every point of the grid belongs to the atom closest to&
         & it. The reference field gives the grid only" // c_null_char //&
         "The regions where the reference field is higher or lower than a value (ISOSURFACE). They&
         & are not atoms, so there are no charges" // c_null_char //&
         "The basins of the attractors of a reference field that is not a grid (a wavefunction, the&
         & densities of WIEN2k, elk or FHI-aims), found by bisection (INTEGRALS): the surface of&
         & every basin is located along rays from its atom, and the properties are integrated&
         & inside it. Accurate, and slow" // c_null_char,ttshown=ttshown)
      call iw_tooltip("The method that divides the cell in regions: on the grid of the reference field,&
         & or by bisection or with the Hirshfeld methods on a mesh if the reference field is not a&
         & grid. The methods that cannot take the reference field, or that a recipe cannot be used&
         & with, are greyed out",ttshown)
      ! (the method may have changed in the combo)
      onmesh = (w%ap%irecipe == irecipe_none)
      if (onmesh) onmesh = method_onmesh(isys,w%ap%imethod)
      if (onmesh) &
         call iw_text("The reference field is not a grid: it is integrated on a mesh of points around the&
         & atoms, which gives its integral and the volume of the atoms only.",disabled=.true.,wrap=.true.)

      ! the regions of the isosurface method
      if (w%ap%imethod == imethod_iso) then
         call iw_text("Reference field",alignframe=.true.)
         ihl = merge(0,1,w%ap%iso_higher)
         call iw_combo_simple("##atpropisohl","higher than" // c_null_char // "lower than" // c_null_char,&
            ihl,sameline=.true.)
         w%ap%iso_higher = (ihl == 0)
         call iw_tooltip("Integrate the regions where the reference field is higher or lower than the&
            & value (HIGHER, LOWER)",ttshown)
         ldum = iw_dragfloat_real8("##atpropisov",x1=w%ap%iso_value,speed=1d-3,sig=4,sameline=.true.)
         call iw_tooltip("The value of the reference field at the surface of the regions. Drag, or&
            & double click to type a value",ttshown)
         call iw_text("Discard",alignframe=.true.)
         ldum = iw_inputtext("##atpropisodiscard",bufsize=1023,textf=w%ap%iso_discard,width=40,sameline=.true.)
         call iw_tooltip("An arithmetic expression of the fields of the system, evaluated at the&
            & points of the grid: those where it is not zero are not in any region (DISCARD). For&
            & instance, ""@idnuc != 3"" keeps the regions around atom 3 only. Empty: no point is&
            & left out",ttshown)
      end if
      ! the rays and the atoms of the bisection method
      if (w%ap%imethod == imethod_bisect) then
         call draw_bisect()
         return
      end if
      ! (the method may have changed in the combo)
      if (.not.w%ap%sec(atprop_sec_method)%more) return

      if (w%ap%imethod == imethod_hirshi) then
         call iw_text("Tolerance (electrons)",alignframe=.true.)
         ldum = iw_dragfloat_real8("##atprophitol",x1=w%ap%hirsh_tol,&
            speed=0.05d0*max(w%ap%hirsh_tol,hirsh_tol_min),min=hirsh_tol_min,sig=2,sameline=.true.)
         call iw_tooltip("The iteration ends when no population changes by more than this (TOL). A&
            & larger value saves time in a large system",ttshown)
         call iw_text("Iterations",alignframe=.true.,gap=.true.)
         ldum = iw_inputint("##atprophimaxit",w%ap%hirsh_maxit,sameline=.true.,width=4)
         w%ap%hirsh_maxit = max(w%ap%hirsh_maxit,1_c_int)
         call iw_tooltip("The most iterations (MAXIT); every one is an integration over the grid (or&
            & the mesh). If the populations have not converged by then, the window says so",ttshown)
      end if
      if (onmesh) then
         call iw_text("Mesh quality",alignframe=.true.)
         call iw_combo_simple("##atprophimesh",meshlevel_names,w%ap%hirsh_mlevel,startsatone=.true.,&
            sameline=.true.)
         call iw_tooltip("The level of the mesh of points around every atom (MESHTYPE): more points&
            & give more accurate integrals and take longer. Check the sum of the populations&
            & against the electrons of the system",ttshown)
      end if
      if (.not.method_basins(w%ap%imethod)) return

      ldum = iw_checkbox("Non-nuclear maxima",w%ap%nnm,labelleft=.true.)
      call iw_tooltip("Look for attractors that are not atoms (NNM). If unchecked, every maximum of&
         & the grid is assigned to the atom closest to it. If checked, a maximum farther from the atoms&
         & than the atom distance is an attractor on its own, with its own basin, and it is added&
         & to the critical points of the reference field",ttshown)
      if (w%ap%nnm) then
         call iw_text("Atom distance (Å)",alignframe=.true.,gap=.true.)
         ldum = iw_dragfloat_real8("##atpropratom",x1=w%ap%ratom,speed=0.01d0,min=0d0,scale=bohrtoa,&
            decimal=3,sameline=.true.)
         call iw_tooltip("A maximum of the grid closer than this distance to an atom is that atom&
            & (RATOM)",ttshown)
         call iw_text("Discard",alignframe=.true.)
         ldum = iw_inputtext("##atpropdiscard",bufsize=1023,textf=w%ap%discard,width=40,sameline=.true.)
         call iw_tooltip("An arithmetic expression of the fields of the system, evaluated at the&
            & maxima that are not atoms: those where it is not zero are not attractors (DISCARD).&
            & For instance, ""$1 < 1e-2"" drops the maxima with low density. Empty: all of them&
            & are kept",ttshown)
      end if

    end subroutine draw_method

    !> The options of the bisection method in the Method section: the
    !> rays per atom, the atoms that are integrated and the estimate
    !> of the cost. More: a Gauss-Legendre grid of rays.
    subroutine draw_bisect()
      use types, only: field_evaluation_avail
      integer :: k, isel, nbas, nrays, iref, meth, ntheta, nphi, np
      logical :: ldum, measure, okf
      real*8 :: secs
      integer, allocatable :: cplist(:), rows(:)
      character(kind=c_char,len=:), allocatable :: stropt
      character(len=:), allocatable :: label
      type(field_evaluation_avail) :: request

      ! the rays
      call iw_text("Rays per atom",alignframe=.true.)
      stropt = ""
      do k = lbound(bisect_nrays,1), ubound(bisect_nrays,1)
         stropt = stropt // string(bisect_nrays(k)) // c_null_char
      end do
      if (w%ap%bis_gauleg) call igBeginDisabled(.true._c_bool)
      call iw_combo_simple("##atpropbisrays",stropt,w%ap%bis_irays,sameline=.true.)
      if (w%ap%bis_gauleg) call igEndDisabled()
      call iw_tooltip("The directions from every atom along which the surface of its basin is located,&
         & and the nodes of the angular quadrature (INTEGRALS LEBEDEV). The cost is proportional to&
         & them, and the error of the integrals goes down slowly with them: a few hundred give&
         & the charges of a molecule to about 0.001 electrons. In a crystal with cubic symmetry&
         & the convergence is slower: try the Gauss-Legendre grid (More)",ttshown,whendisabled=.true.)

      ! the atoms
      call iw_text("Atoms",alignframe=.true.,gap=.true.)
      isel = merge(1,0,w%ap%bis_selected)
      call iw_combo_simple("##atpropbisatoms","All" // c_null_char // "Selected in the view" // c_null_char,&
         isel,sameline=.true.,tooltips=&
         "The basins of all the atoms, and of the maxima that are not atoms in the list of critical&
         & points of the reference field (find them first with Tools > QTAIM > Critical Points). The&
         & atoms that are equivalent by symmetry are integrated once" // c_null_char //&
         "The basins of the atoms selected in the view only. The table has those atoms, and there is&
         & no check of the total number of electrons" // c_null_char,ttshown=ttshown)
      w%ap%bis_selected = (isel == 1)
      call iw_tooltip("The atoms whose basins are integrated",ttshown)

      ! the cost
      iref = sys(isys)%iref
      okf = sys(isys)%goodfield(iref) .and. .not.sys(isys)%goodfield(iref,type=type_grid)
      measure = iw_button("Estimate Cost##atpropbisest",disabled=.not.okf)
      call iw_tooltip("Estimate how long the calculation takes, from the time that an evaluation of&
         & the reference field takes (measured now, if it has not been) and the evaluations that a&
         & ray needs, about " // string(nint(bisect_evals_ray)) // ". It is a rough figure",ttshown,&
         whendisabled=.true.)
      if (okf) then
         call request%field_nder1()
         secs = field_cost(isys,iref,measure,request)
         if (secs >= 0d0) then
            if (w%ap%bis_selected) then
               call bisect_atoms(isys,.true.,cplist,rows)
               nbas = size(cplist)
            else
               nbas = sys(isys)%c%nneq
            end if
            call bisect_quadrature(w,meth,ntheta,nphi,np,nrays,label)
            if (nbas > 0) &
               call iw_text("~" // duration_string(secs * real(nbas,8) * real(nrays,8) * bisect_evals_ray) //&
               " (" // string(nbas) // trim(merge(" basin, "," basins,",nbas == 1)) // " " // string(nrays) //&
               " rays each)",sameline=.true.,disabled=.true.)
         end if
      end if
      if (.not.w%ap%sec(atprop_sec_method)%more) return

      ! the other grid of rays
      ldum = iw_checkbox("Gauss-Legendre grid",w%ap%bis_gauleg,labelleft=.true.)
      call iw_tooltip("Use a product of Gauss-Legendre quadratures in the two angles instead of the&
         & Lebedev quadrature (INTEGRALS GAULEG). Its rays do not fall on the symmetry directions of&
         & a cubic crystal, where the surfaces of the basins have ridges, so it converges better&
         & there",ttshown)
      if (w%ap%bis_gauleg) then
         call iw_text("Polar nodes",alignframe=.true.)
         ldum = iw_intstepper("atpropbisnth",w%ap%bis_ntheta,minval=2_c_int,maxval=bisect_maxnodes,&
            sameline=.true.)
         call iw_tooltip("The nodes in the polar angle",ttshown)
         call iw_text("Azimuthal nodes",alignframe=.true.,gap=.true.)
         ldum = iw_intstepper("atpropbisnph",w%ap%bis_nphi,minval=2_c_int,maxval=bisect_maxnodes,&
            sameline=.true.)
         call iw_tooltip("The nodes in the azimuthal angle at the equator; fewer near the poles",ttshown)
      end if

    end subroutine draw_bisect

    !> The charges, every frame: the electrons of the neutral atoms
    !> of the species, the properties that can be the number of
    !> electrons of an atom and the one that is.
    subroutine setup_charges()
      integer :: is, j, k, nspc
      logical :: ldum, dropped

      ! one value per species of the system; a species that is now
      ! another element goes back to the value of the window
      nspc = sys(isys)%c%nspc
      dropped = .false.
      if (allocated(sysc(isys)%atprop%zval)) then
         if (size(sysc(isys)%atprop%zval) /= nspc) then
            if (allocated(sysc(isys)%atprop%zsrc)) dropped = any(sysc(isys)%atprop%zsrc /= zsrc_default)
            deallocate(sysc(isys)%atprop%zval)
         end if
      end if
      if (.not.allocated(sysc(isys)%atprop%zval)) then
         if (allocated(sysc(isys)%atprop%zsrc)) deallocate(sysc(isys)%atprop%zsrc)
         if (allocated(sysc(isys)%atprop%zspc)) deallocate(sysc(isys)%atprop%zspc)
         allocate(sysc(isys)%atprop%zval(nspc),sysc(isys)%atprop%zsrc(nspc),sysc(isys)%atprop%zspc(nspc))
         sysc(isys)%atprop%zval = 0d0
         sysc(isys)%atprop%zsrc = zsrc_default
         sysc(isys)%atprop%zspc = sys(isys)%c%spc(1:nspc)%z
      end if
      do is = 1, nspc
         if (sysc(isys)%atprop%zspc(is) == sys(isys)%c%spc(is)%z) cycle
         sysc(isys)%atprop%zspc(is) = sys(isys)%c%spc(is)%z
         dropped = dropped .or. (sysc(isys)%atprop%zsrc(is) /= zsrc_default)
         sysc(isys)%atprop%zsrc(is) = zsrc_default
      end do
      ! (a value the user gave is gone: what is drawn from the charges, again)
      if (dropped) call atprop_touch(isys)

      ! the properties that are a field or an expression
      nc = 0
      if (hasres) then
         k = sysc(isys)%atprop%r%nprop
      else
         k = 0
         if (allocated(sys(isys)%propi)) k = sys(isys)%npropi
      end if
      allocate(cname(k),ctype(k),cfid(k))
      do j = 1, k
         if (hasres) then
            call add_candidate(sysc(isys)%atprop%r%pname(j),sysc(isys)%atprop%r%pitype(j),-1)
         elseif (sys(isys)%propi(j)%used) then
            call add_candidate(adjustl(sys(isys)%propi(j)%prop_name),sys(isys)%propi(j)%itype,&
               sys(isys)%propi_field(j))
         end if
      end do

      ! the one the window chooses (the first that is a field), the
      ! one with the name the user chose, and the one in use
      iauto = 0
      isel = 0
      do j = 1, nc
         if (iauto == 0 .and. ctype(j) /= itype_expr) iauto = j
         if (isel == 0 .and. len_trim(sysc(isys)%atprop%qname) > 0 .and. cname(j) == sysc(isys)%atprop%qname) isel = j
      end do
      icand = isel
      if (icand == 0) icand = iauto
      ! the column of the results with the electrons (the same rule;
      ! none for the isosurface regions, which are not atoms)
      jq = 0
      if (hasres) jq = atprop_charge_column(isys)

      ! the electrons of the neutral atoms that the user did not set
      do is = 1, nspc
         if (sysc(isys)%atprop%zsrc(is) == zsrc_default) call default_zval(is,sysc(isys)%atprop%zval(is),ldum)
      end do

    end subroutine setup_charges

    !> Add a property to those that can be the number of electrons,
    !> if it is of the right kind (a field or an expression).
    subroutine add_candidate(name,itype,fid)
      character*(*), intent(in) :: name
      integer, intent(in) :: itype, fid

      if (itype /= itype_f .and. itype /= itype_fval .and. itype /= itype_expr) return
      nc = nc + 1
      cname(nc) = name
      ctype(nc) = itype
      cfid(nc) = fid

    end subroutine add_candidate

    !> The electrons of the neutral atom of species is that the window
    !> gives (zv), and whether they are a pseudopotential charge: for
    !> the property of the results in use, those of the calculation;
    !> otherwise, those of the property of the system in use.
    subroutine default_zval(is,zv,frompsp)
      integer, intent(in) :: is
      real*8, intent(out) :: zv
      logical, intent(out) :: frompsp

      if (jq > 0) then
         zv = sysc(isys)%atprop%r%zdef(is,jq)
         frompsp = sysc(isys)%atprop%r%zdefpsp(is,jq)
      elseif (icand > 0) then
         zv = zval_default(isys,ctype(icand),cfid(icand),is,frompsp)
      else
         zv = zval_default(isys,0,-1,is,frompsp)
      end if

    end subroutine default_zval

    !> The Charges section: the property that is the number of
    !> electrons of an atom, and the electrons of the neutral atom of
    !> each species; the charge is the second less the first.
    subroutine draw_charges()
      integer :: is, j, ival
      integer(c_int) :: tflags
      character(kind=c_char,len=:), allocatable, target :: str1, stropt
      type(ImVec2) :: sz0
      logical :: ch, fromzpsp
      real*8 :: zdum

      call iw_separatortext("Charges",w%ap%sec(atprop_sec_charges))
      if (.not.w%ap%sec(atprop_sec_charges)%open) return

      ! the property that is the number of electrons
      call iw_text("Electrons",alignframe=.true.)
      stropt = "Automatic"
      if (iauto > 0) stropt = stropt // " (" // trim(cname(iauto)) // ")"
      stropt = stropt // c_null_char
      do j = 1, nc
         stropt = stropt // trim(cname(j)) // c_null_char
      end do
      ival = isel
      call iw_combo_simple("##atpropqprop",stropt,ival,sameline=.true.,changed=ch)
      if (ch) then
         sysc(isys)%atprop%qname = ""
         if (ival >= 1 .and. ival <= nc) sysc(isys)%atprop%qname = cname(ival)
         call atprop_touch(isys)
      end if
      call iw_tooltip("The integrated property that is the number of electrons of an atom: its charge is&
         & the electrons of the neutral atom less this property. Automatic takes the first property&
         & of the list that is a field (Pop, the reference field, in the default list): choose&
         & another if the electron density is a different field. The table of results has the&
         & charges if there is such a property",ttshown)

      ! the electrons of the neutral atoms
      tflags = ImGuiTableFlags_None
      tflags = ior(tflags,ImGuiTableFlags_NoSavedSettings)
      tflags = ior(tflags,ImGuiTableFlags_RowBg)
      tflags = ior(tflags,ImGuiTableFlags_Borders)
      tflags = ior(tflags,ImGuiTableFlags_SizingFixedFit)
      str1 = "##atpropzvaltable" // c_null_char
      sz0%x = 0._c_float
      sz0%y = 0._c_float
      if (igBeginTable(c_loc(str1),4,tflags,sz0,0._c_float)) then
         call iw_table_column("Species",id=0_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
         call iw_table_column("Z",id=1_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
         call iw_table_column("Valence electrons",id=2_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
         call iw_table_column("From",id=3_c_int,flags=ImGuiTableColumnFlags_WidthStretch)
         call iw_table_headers_row()
         do is = 1, sys(isys)%c%nspc
            call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
            if (igTableSetColumnIndex(0_c_int)) call iw_text(trim(sys(isys)%c%spc(is)%name),alignframe=.true.)
            if (igTableSetColumnIndex(1_c_int)) call iw_text(string(sys(isys)%c%spc(is)%z),alignframe=.true.)
            if (igTableSetColumnIndex(2_c_int)) then
               ch = iw_dragfloat_real8("##atpropzval" // string(is),x1=sysc(isys)%atprop%zval(is),speed=0.05d0,min=0d0,&
                  decimal=3,nchar=8)
               if (ch) then
                  sysc(isys)%atprop%zsrc(is) = zsrc_edited
                  call atprop_touch(isys)
                  w%okmsg = ""
               end if
               call iw_tooltip("Number of electrons of the neutral atom of this species in the density&
                  & that is integrated: the valence electrons of its pseudopotential (ZPSP, ZVAL), or&
                  & the atomic number if the density has all the electrons. Drag, or double click to&
                  & type a value",ttshown)
            end if
            if (igTableSetColumnIndex(3_c_int)) then
               if (sysc(isys)%atprop%zsrc(is) == zsrc_edited) then
                  call iw_text("edited",alignframe=.true.)
               elseif (sysc(isys)%atprop%zsrc(is) == zsrc_file) then
                  call iw_text("file",alignframe=.true.)
               else
                  call default_zval(is,zdum,fromzpsp)
                  call iw_text(merge("pseudopotential charge of the field","atomic number                      ",&
                     fromzpsp),disabled=.true.,alignframe=.true.)
               end if
            end if
         end do
         call igEndTable()
      end if

      ! from a file, and back to the values of the window
      if (iw_button("Read from File...##atpropzvalread")) then
         idum = stack_create_window(wintype_dialog,.true.,wpurp_dialog_openonefilemodal,idparent=w%id,&
            itoken=0,dialog_filter="Pseudopotentials (POTCAR UPF out DEN){(POTCAR),(_DEN$),.upf,.UPF,.out}")
         if (idum > 0) win(idum)%dialog_multi = .true.
      end if
      call iw_tooltip("Read the valence electrons of the species from the pseudopotential files of the&
         & calculation: a VASP POTCAR, the UPF files of Quantum ESPRESSO (several can be chosen), the&
         & output of pw.x or a density file of abinit (_DEN). The species that are not in the files keep&
         & their values",ttshown)
      if (iw_button("Reset##atpropzvalreset",sameline=.true.,disabled=all(sysc(isys)%atprop%zsrc == zsrc_default))) then
         sysc(isys)%atprop%zsrc = zsrc_default
         call atprop_touch(isys)
         w%okmsg = ""
      end if
      call iw_tooltip("Back to the values of the window: the pseudopotential charges (the ZPSP option&
         & of LOAD) of the field that is integrated or, if it has none, of the reference field; the&
         & atomic numbers if neither has them or the property includes the core density",ttshown,&
         whendisabled=.true.)

    end subroutine draw_charges

    !> The Results section: the table of the regions (attractors,
    !> atoms or isosurface regions) with the properties integrated in
    !> them, and their sums.
    subroutine draw_results(r)
      type(atprop_results), intent(in) :: r
      integer :: i, k
      real*8 :: nint, nexp, qsum
      logical :: bad, qunset, hasreg, okview, hasmp, hasov
      character(len=:), allocatable :: regname
      character(len=:), allocatable :: what, sval
      character(kind=c_char,len=:), allocatable, target :: str1

      call iw_separatortext("Results",w%ap%sec(atprop_sec_results))
      if (.not.w%ap%sec(atprop_sec_results)%open) return
      if (.not.hasres) then
         if (r%done) then
            call iw_text("The results are those of another geometry of the system",disabled=.true.)
         else
            call iw_text("Not calculated yet",disabled=.true.)
         end if
         return
      end if

      ! the calculation, and what it did not integrate
      if (isores) then
         ! (the value, without the zeros at the end)
         sval = value_str(r%iso_value)
         if (index(sval,"E") == 0 .and. index(sval,".") > 0) then
            k = verify(sval,"0",back=.true.)
            if (sval(k:k) == ".") k = k - 1
            sval = sval(1:k)
         end if
         what = trim(merge(" region "," regions",r%nattr == 1)) // " of field " //&
            r%fname // trim(merge(" higher"," lower ",r%iso_higher)) //&
            " than " // sval
      elseif (r%ireg == atprop_reg_atoms) then
         what = " atoms, reference field " // r%fname
      else
         what = " attractors of field " // r%fname
      end if
      call iw_text(r%method // ", " // string(r%nattr) // what,disabled=.true.,&
         wrap=.true.)
      if (len(r%notes) > 0) call iw_text(r%notes,danger=.true.,wrap=.true.)
      if (len(r%warn) > 0) call iw_text(r%warn,danger=.true.,wrap=.true.)

      ! the charges: the electrons integrated, against those of the
      ! neutral atoms of the cell
      qsum = 0d0
      qunset = .false.
      if (jq > 0) then
         nint = sum(r%val(1:r%nattr,jq))
         nexp = 0d0
         do i = 1, sys(isys)%c%ncel
            nexp = nexp + sysc(isys)%atprop%zval(sys(isys)%c%atcel(i)%is)
         end do
         do i = 1, r%nattr
            qsum = qsum + atprop_region_charge(isys,i,jq)
         end do
         bad = (abs(nint - nexp) > min(nelec_tol_max,max(nelec_tol_abs,nelec_tol_rel * abs(nexp))))
         what = "Electrons: " // value_str(nint) // " integrated (" // trim(r%pname(jq)) // ")"
         qunset = atprop_charges_unset(isys,jq)
         if (r%partial) then
            ! (some of the atoms, by choice: no total to compare with)
            call iw_text(what // " in " // string(r%nattr) // " of the " // string(sys(isys)%c%ncel) //&
               " atoms",disabled=.true.)
         elseif (qunset) then
            ! (a valence density whose valence electrons nobody gave:
            ! nothing is wrong with the integral, and there are no charges)
            call iw_text(what // ", fewer than those of the atoms (" // value_str(nexp) // "). If this is a&
               & valence density, set the valence electrons of the species in Charges to get the charges",&
               wrap=.true.)
         else
            call iw_text(what // ", " // value_str(nexp) // " expected",disabled=.not.bad,danger=bad)
         end if
         call iw_tooltip("The sum of the property that is the number of electrons, and the electrons&
            & expected: those of the neutral atoms of the cell (the Charges section). If they differ, the&
            & charges do not add up to zero: the valence electrons of a species are not those of its&
            & pseudopotential, the cell is charged, the grid is too coarse for this density, or&
            & maxima that are not atoms were discarded. A density on a grid with fewer electrons than the&
            & atomic numbers of its atoms, when nothing says how many each species has in it, is taken&
            & for a valence density: it has no charges until the valence electrons are set in the&
            & Charges section (typed, or read from the pseudopotential files)",ttshown)
      end if

      ! the properties on the atoms of the view
      if (.not.isores) call draw_onatoms()

      ! the regions drawn in the view: all of them, or none
      hasreg = (r%regref%ok(sys(isys)) .or. allocated(r%srf)) .and. allocated(r%basref)
      okview = view_real(iview)
      regname = atprop_region_word(isys)
      if (hasreg) then
         call iw_text(regname // "s",alignframe=.true.)
         if (iw_button("Show All##atpropbasall",sameline=.true.,disabled=.not.okview)) ibasall = 1
         call iw_tooltip("Draw every region of the table in the view: the surface that bounds it, around&
            & each copy of its atom that the view shows, as an object (the Objects menu of the view) in&
            & the color of the atom. The check box of a row draws its region alone",ttshown)
         if (iw_button("Hide All##atpropbasnone",sameline=.true.,disabled=.not.okview)) ibasall = -1
         call iw_tooltip("Remove the regions drawn from the view",ttshown)
      end if

      ! the tables: that of the properties and, in tabs, those of the
      ! other results if there are any
      hasmp = allocated(r%mp)
      if (hasmp) hasmp = (size(r%mp) > 0)
      hasov = allocated(r%ov)
      if (hasov) hasov = (size(r%ov) > 0)
      if (.not.hasmp .and. .not.hasov) then
         call table_props(r,qsum,qunset,hasreg,okview,regname)
         return
      end if
      str1 = "##atpropresultstabs" // c_null_char
      if (igBeginTabBar(c_loc(str1),ImGuiTabBarFlags_None)) then
         if (iw_begintabitem("Properties##atpropresultstab")) then
            call table_props(r,qsum,qunset,hasreg,okview,regname)
            call igEndTabItem()
         end if
         if (hasmp) then
            if (iw_begintabitem("Multipoles##atpropmpolestab")) then
               call table_mpoles(r)
               call igEndTabItem()
            end if
         end if
         if (hasov) then
            if (iw_begintabitem("Overlap Populations##atpropoverlaptab")) then
               call table_overlap(r)
               call igEndTabItem()
            end if
         end if
         call igEndTabBar()
      end if

    end subroutine draw_results

    !> Begin a table of the results with identifier id and ncol
    !> columns, which can be hidden; the first nfreeze of them stay in
    !> view, with the header, when it scrolls (up to the first one
    !> that is hidden). If sortable, a click on a header
    !> sorts it by that column. Its size is the rest of the window
    !> (leaving the lines of the message, one if there is none), but
    !> at least a few rows (the rows beyond them are the ones a window
    !> that grows to its content gives up first).
    function results_table_begin(id,ncol,nfreeze,sortable) result(ok)
      character(len=*), intent(in) :: id
      integer, intent(in) :: ncol, nfreeze
      logical, intent(in), optional :: sortable
      logical :: ok
      integer :: i, nf
      integer(c_int) :: tflags
      character(kind=c_char,len=:), allocatable, target :: str1, strmsg
      type(ImVec2) :: sz0, szmsg
      real(c_float) :: hmsg

      call igGetContentRegionAvail(sz0)
      hmsg = igGetTextLineHeightWithSpacing()
      strmsg = trim(w%errmsg) // c_null_char
      if (len_trim(w%errmsg) == 0) strmsg = trim(w%okmsg) // c_null_char
      if (len(strmsg) > 1) then
         call igCalcTextSize(szmsg,c_loc(strmsg),c_null_ptr,.false._c_bool,sz0%x)
         hmsg = max(hmsg,szmsg%y + g%Style%ItemSpacing%y)
      end if
      sz0%x = 0._c_float
      sz0%y = max(sz0%y - hmsg,iw_calcheight(minrow_results,0,.false.))
      w%heightslack = sz0%y - iw_calcheight(minrow_results,0,.false.)

      tflags = ImGuiTableFlags_None
      tflags = ior(tflags,ImGuiTableFlags_NoSavedSettings)
      tflags = ior(tflags,ImGuiTableFlags_RowBg)
      tflags = ior(tflags,ImGuiTableFlags_Borders)
      tflags = ior(tflags,ImGuiTableFlags_SizingFixedFit)
      tflags = ior(tflags,ImGuiTableFlags_ScrollX)
      tflags = ior(tflags,ImGuiTableFlags_ScrollY)
      tflags = ior(tflags,ImGuiTableFlags_Hideable)
      if (present(sortable)) then
         if (sortable) tflags = ior(tflags,ImGuiTableFlags_Sortable)
      end if
      str1 = id // c_null_char
      ok = igBeginTable(c_loc(str1),int(ncol,c_int),tflags,sz0,0._c_float)
      if (.not.ok) return

      ! (the frozen columns are the first ones up to a hidden one, as of
      ! the last frame: imgui counts them among the columns shown when
      ! it places them but by position when it draws them, and the two
      ! agree only if none of them is hidden)
      nf = 0
      do i = 0, nfreeze-1
         if (iand(igTableGetColumnFlags(int(i,c_int)),ImGuiTableColumnFlags_IsEnabled) == 0) exit
         nf = nf + 1
      end do
      call igTableSetupScrollFreeze(int(nf,c_int),1_c_int)

    end function results_table_begin

    !> The first columns of a table of the regions of the results r:
    !> the number of the region and, if it is an attractor or an
    !> atom, its critical point, name and atomic number; if it is an
    !> isosurface region, the position of its maximum.
    subroutine region_columns(r)
      type(atprop_results), intent(in) :: r

      ! (the number of the region cannot be hidden: its column has the
      ! label of the row of the sums)
      call iw_table_column("Id",id=0_c_int,flags=ior(ImGuiTableColumnFlags_WidthFixed,&
         ImGuiTableColumnFlags_NoHide))
      if (isores) then
         call iw_table_column(merge("Maximum","Minimum",r%iso_higher) // " (cryst.)",id=1_c_int,&
            flags=ImGuiTableColumnFlags_WidthFixed)
      else
         call iw_table_column("CP",id=1_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
         call iw_table_column("Name",id=2_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
         call iw_table_column("Z",id=3_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
      end if

    end subroutine region_columns

    !> The cells of region i of the results r in the first columns of
    !> a table (region_columns).
    subroutine region_cells(r,i)
      type(atprop_results), intent(in) :: r
      integer, intent(in) :: i

      if (cell(0)) call iw_cell_right(string(i))
      if (isores) then
         if (cell(1)) call iw_text(string(r%x(1,i),'f',decimal=4) // " " //&
            string(r%x(2,i),'f',decimal=4) // " " //&
            string(r%x(3,i),'f',decimal=4))
      else
         if (cell(1)) then
            if (r%icp(i) > 0) then
               call iw_cell_right(string(r%icp(i)))
            else
               call iw_cell_right("--")
            end if
         end if
         if (cell(2)) call iw_text(trim(r%name(i)))
         if (cell(3)) then
            if (r%iz(i) > 0) then
               call iw_cell_right(string(r%iz(i)))
            else
               call iw_cell_right("--")
            end if
         end if
      end if

    end subroutine region_cells

    !> The table of the properties of the results r: one row per
    !> region, with the check box that draws it in the view (hasreg:
    !> the regions can be drawn, and are called regname; okview: there
    !> is a view to draw them in), its charge and the properties
    !> integrated in it, and a last row with their sums (qsum: that
    !> of the charges; qunset: there are no charges, and their column
    !> is empty).
    subroutine table_props(r,qsum,qunset,hasreg,okview,regname)
      use utils, only: iw_capture_text
      type(atprop_results), intent(in) :: r
      real*8, intent(in) :: qsum
      logical, intent(in) :: qunset, hasreg, okview
      character(len=*), intent(in) :: regname
      integer :: i, j, k, np, iwrite, nq, nfix, nreg
      character(len=:), allocatable :: tid
      logical :: bshown, ch
      type(c_ptr) :: clipper
      type(ImGuiListClipper), pointer :: clipper_f

      nq = merge(1,0,jq > 0)
      np = min(r%nprop,maxcol_prop)
      ! (the last of the fixed columns is that of the regions drawn;
      ! those of the regions stay in view)
      nreg = merge(ncol_iso,ncol_attr,isores)
      nfix = nreg + merge(1,0,hasreg)
      ! (a table for each set of columns: imgui keeps the hidden columns
      ! by their position)
      tid = "##atpropresults" // merge("i","a",isores) // merge("b","-",hasreg) // merge("q","-",jq > 0)
      do j = 1, np
         tid = tid // "|" // trim(r%pname(j))
      end do
      if (results_table_begin(tid,nfix + nq + np,nreg)) then
         call region_columns(r)
         if (hasreg) call iw_table_column(regname,id=int(nfix-1,c_int),flags=ImGuiTableColumnFlags_WidthFixed)
         if (jq > 0) call iw_table_column("Charge",id=int(nfix,c_int),flags=ImGuiTableColumnFlags_WidthFixed)
         do j = 1, np
            call iw_table_column(trim(r%pname(j)) // "##atprescol" // string(j),&
               id=int(nfix + nq + j - 1,c_int),flags=ImGuiTableColumnFlags_WidthFixed)
         end do
         call iw_table_headers_row(writemenu=iwrite,ttshown=ttshown)

         ! (the last row is the sum over the attractors)
         clipper = ImGuiListClipper_ImGuiListClipper()
         ! (the rows with a check box are taller: their height is measured)
         call ImGuiListClipper_Begin(clipper,int(r%nattr + 1,c_int),&
            merge(-1._c_float,igGetTextLineHeightWithSpacing(),hasreg))
         call w%table_write_begin(itable_results,iwrite,clipper)
         do while (ImGuiListClipper_Step(clipper))
            call c_f_pointer(clipper,clipper_f)
            do i = clipper_f%DisplayStart+1, clipper_f%DisplayEnd
               call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
               if (i <= r%nattr) then
                  call region_cells(r,i)
                  if (hasreg) then
                     if (cell(nfix-1)) then
                        bshown = .false.
                        if (okview) then
                           k = basin_object(win(iview)%sc,isys,i)
                           if (k > 0) bshown = win(iview)%sc%rep(k)%shown
                        end if
                        if (.not.okview) call igBeginDisabled(.true._c_bool)
                        ch = iw_checkbox("##atpropbasin" // string(i),bshown)
                        if (.not.okview) call igEndDisabled()
                        call iw_capture_text(merge("yes","no ",bshown))
                        if (ch) then
                           ibasrow = i
                           bason = bshown
                        end if
                     end if
                  end if
                  if (jq > 0) then
                     if (cell(nfix)) call charge_cell(atprop_region_charge(isys,i,jq),qunset)
                  end if
                  do j = 1, np
                     if (cell(nfix + nq + j - 1)) call iw_cell_right(value_str(r%val(i,j)))
                  end do
               else
                  if (cell(0)) call iw_text("Sum")
                  do k = 1, nfix-1
                     if (cell(k)) call iw_text("")
                  end do
                  if (jq > 0) then
                     if (cell(nfix)) call charge_cell(qsum,qunset)
                  end if
                  do j = 1, np
                     if (cell(nfix + nq + j - 1)) &
                        call iw_cell_right(value_str(sum(r%val(1:r%nattr,j))))
                  end do
               end if
            end do
         end do
         call ImGuiListClipper_End(clipper)
         call ImGuiListClipper_destroy(clipper)
         call w%table_write_end(itable_results,table_title("Atomic properties (" //&
            r%method // ", field " // r%fname // ")",isys))
         call igEndTable()
      end if

    end subroutine table_props

    !> A cell of the column of the charges of the table of the
    !> results: the charge q, or nothing if there are no charges
    !> (unset).
    subroutine charge_cell(q,unset)
      real*8, intent(in) :: q
      logical, intent(in) :: unset

      if (unset) then
         call iw_text("")
      else
         call iw_cell_right(value_str(q))
      end if

    end subroutine charge_cell

    !> The table of the multipoles of the results r: those of one of
    !> its properties that are multipoles, which a combo chooses, with
    !> one row per region and one column per multipole, up to the l
    !> that the columns of a table have room for.
    subroutine table_mpoles(r)
      type(atprop_results), intent(in) :: r
      integer :: i, j, isel, lshow, nq, nfix, iwrite
      type(c_ptr) :: clipper
      type(ImGuiListClipper), pointer :: clipper_f

      ! the property
      isel = max(1,min(w%ap%imp,size(r%mp))) - 1
      call iw_text("Property",alignframe=.true.)
      call iw_combo_simple("##atpropmpsel",name_options(r,.false.),isel,sameline=.true.)
      call iw_tooltip("The property whose multipoles the table shows: the integrals of its field times&
         & the real solid harmonics of the position relative to the attractor of each region, in&
         & atomic units",ttshown)
      w%ap%imp = isel + 1

      associate(mp => r%mp(w%ap%imp))
        lshow = min(mp%lmax,int(maxl_table))
        if (lshow < mp%lmax) call iw_text("l up to " // string(lshow) // " of " // string(mp%lmax) //&
           " shown",disabled=.true.,sameline=.true.)
        nq = (lshow + 1)**2
        nfix = merge(ncol_iso,ncol_attr,isores)
        if (results_table_begin("##atpropmpoles" // merge("i","a",isores),nfix + nq,nfix)) then
           call region_columns(r)
           do j = 1, nq
              call iw_table_column(int_multipole_label(j),id=int(nfix + j - 1,c_int),&
                 flags=ImGuiTableColumnFlags_WidthFixed)
           end do
           call iw_table_headers_row(writemenu=iwrite,ttshown=ttshown)

           clipper = ImGuiListClipper_ImGuiListClipper()
           call ImGuiListClipper_Begin(clipper,int(r%nattr,c_int),igGetTextLineHeightWithSpacing())
           call w%table_write_begin(itable_mpoles,iwrite,clipper)
           do while (ImGuiListClipper_Step(clipper))
              call c_f_pointer(clipper,clipper_f)
              do i = clipper_f%DisplayStart+1, clipper_f%DisplayEnd
                 call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
                 call region_cells(r,i)
                 do j = 1, nq
                    if (cell(nfix + j - 1)) call iw_cell_right(value_str(mp%q(j,i)))
                 end do
              end do
           end do
           call ImGuiListClipper_End(clipper)
           call ImGuiListClipper_destroy(clipper)
           call w%table_write_end(itable_mpoles,table_title("Multipoles of " // trim(mp%name) // " (" //&
              r%method // ", field " // r%fname // ")",isys))
           call igEndTable()
        end if
      end associate

    end subroutine table_mpoles

    !> The table of the overlap populations of the results r: those
    !> of one of its properties, which a combo chooses, with one row
    !> per pair of atoms whose overlap is at least a value, sorted by
    !> the column whose header is clicked.
    subroutine table_overlap(r)
      use utils, only: iw_table_sort_specs
      type(atprop_results), intent(in) :: r
      integer :: i, ip, isel, iwrite
      logical :: ch, redo
      integer(c_int) :: cflags
      type(c_ptr) :: clipper
      type(ImGuiListClipper), pointer :: clipper_f

      ! the property and the pairs that are shown
      isel = max(1,min(w%ap%iov,size(r%ov))) - 1
      call iw_text("Property",alignframe=.true.)
      call iw_combo_simple("##atpropovsel",name_options(r,.true.),isel,sameline=.true.,changed=redo)
      call iw_tooltip("The property whose overlap populations the table shows: for each pair of atoms, the&
         & integral of its field times the Hirshfeld weights of both. With the electron density, it&
         & measures the electrons the two atoms share (a bond order)",ttshown)
      w%ap%iov = isel + 1
      call iw_text("Minimum overlap",alignframe=.true.,gap=.true.)
      ch = iw_dragfloat_real8("##atpropovmin",x1=w%ap%ovmin,speed=1d-3,min=0d0,decimal=4,sameline=.true.)
      call iw_tooltip("The pairs with a smaller overlap population (in absolute value) are not shown. The&
         & results keep the pairs above " // string(overlap_minkeep,'e',decimal=0),ttshown)
      redo = redo .or. ch
      ch = iw_checkbox("Self overlaps##atpropovself",w%ap%ovself,labelleft=.true.,gap=.true.)
      call iw_tooltip("Show also the overlap of each atom with itself: the part of its population that it&
         & shares with no other atom",ttshown)
      redo = redo .or. ch
      ! (the list of pairs is made again when the table is next drawn)
      if (redo .and. allocated(w%ap%ovidx)) deallocate(w%ap%ovidx)

      associate(o => r%ov(w%ap%iov))
        if (results_table_begin("##atpropoverlap",5,0,sortable=.true.)) then
           call iw_table_column("Atom 1",id=0_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
           call iw_table_column("Atom 2",id=1_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
           cflags = ior(ImGuiTableColumnFlags_WidthFixed,ImGuiTableColumnFlags_NoSort)
           call iw_table_column("Lattice vector",id=2_c_int,flags=cflags)
           call iw_table_column("Distance (Å)",id=3_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
           cflags = ior(ImGuiTableColumnFlags_WidthFixed,ImGuiTableColumnFlags_DefaultSort)
           cflags = ior(cflags,ImGuiTableColumnFlags_PreferSortDescending)
           ! (it cannot be hidden: a table always has a column to sort by)
           cflags = ior(cflags,ImGuiTableColumnFlags_NoHide)
           call iw_table_column("Overlap",id=4_c_int,flags=cflags)
           call iw_table_headers_row(writemenu=iwrite,ttshown=ttshown)

           ! the pairs shown, in order: made again if the form, the
           ! order or the results changed
           ch = iw_table_sort_specs(w%sortcid,w%sortdir,4_c_int,.true.)
           if (ch .or. .not.allocated(w%ap%ovidx) .or. w%ap%ovrev /= sysc(isys)%atprop%rev) &
              call overlap_order(o)

           clipper = ImGuiListClipper_ImGuiListClipper()
           call ImGuiListClipper_Begin(clipper,int(size(w%ap%ovidx),c_int),igGetTextLineHeightWithSpacing())
           call w%table_write_begin(itable_overlap,iwrite,clipper)
           do while (ImGuiListClipper_Step(clipper))
              call c_f_pointer(clipper,clipper_f)
              do i = clipper_f%DisplayStart+1, clipper_f%DisplayEnd
                 ip = w%ap%ovidx(i)
                 if (ip < 1 .or. ip > o%npair) cycle
                 call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
                 if (cell(0)) call iw_text(string(o%ia(ip)) // " " // trim(r%name(o%ia(ip))))
                 if (cell(1)) call iw_text(string(o%ja(ip)) // " " // trim(r%name(o%ja(ip))))
                 if (cell(2)) call iw_text(string(o%lvec(1,ip)) // " " // string(o%lvec(2,ip)) // " " //&
                    string(o%lvec(3,ip)))
                 if (cell(3)) call iw_cell_right(string(o%dist(ip) * bohrtoa,'f',decimal=4))
                 if (cell(4)) call iw_cell_right(value_str(o%ov(ip)))
              end do
           end do
           call ImGuiListClipper_End(clipper)
           call ImGuiListClipper_destroy(clipper)
           call w%table_write_end(itable_overlap,table_title("Overlap populations of " // trim(o%name) //&
              " (" // r%method // ", field " // r%fname // ")",isys))
           call igEndTable()
        end if
      end associate

    end subroutine table_overlap

    !> Make the list of the pairs of the overlap populations o that
    !> the table of the window shows, in its order: those with an
    !> overlap of at least the value of the form, with or without the
    !> overlap of an atom with itself, sorted by the column and in the
    !> direction of the table (the pairs with the same value stay in
    !> the order of the results: by first atom, then by second).
    subroutine overlap_order(o)
      use systems, only: atprop_overlap
      use tools, only: mergesort
      type(atprop_overlap), intent(in) :: o
      integer :: i, n
      integer, allocatable :: ip(:), io(:)
      real*8, allocatable :: key(:)

      allocate(ip(o%npair),key(o%npair))
      n = 0
      do i = 1, o%npair
         if (abs(o%ov(i)) < w%ap%ovmin) cycle
         if (.not.w%ap%ovself .and. o%ia(i) == o%ja(i)) then
            if (all(o%lvec(:,i) == 0)) cycle
         end if
         n = n + 1
         ip(n) = i
         if (w%sortcid == 0) then
            key(n) = real(o%ia(i),8)
         elseif (w%sortcid == 1) then
            key(n) = real(o%ja(i),8)
         elseif (w%sortcid == 3) then
            key(n) = o%dist(i)
         else
            key(n) = o%ov(i)
         end if
      end do
      allocate(io(n))
      do i = 1, n
         io(i) = i
      end do
      if (n > 1) call mergesort(key(1:n),io,1,n)
      if (w%sortdir == ImGuiSortDirection_Descending) io = io(n:1:-1)
      w%ap%ovidx = ip(io)
      w%ap%ovrev = sysc(isys)%atprop%rev

    end subroutine overlap_order

    !> The options of a combo of the properties of the results r that
    !> have multipoles or, if overlap, overlap populations: their
    !> names (a blank name is shown as two hyphens).
    function name_options(r,overlap) result(str)
      type(atprop_results), intent(in) :: r
      logical, intent(in) :: overlap
      character(kind=c_char,len=:), allocatable :: str
      integer :: k, n
      character(len=len(r%pname)) :: name

      if (overlap) then
         n = size(r%ov)
      else
         n = size(r%mp)
      end if
      str = ""
      do k = 1, n
         if (overlap) then
            name = r%ov(k)%name
         else
            name = r%mp(k)%name
         end if
         if (len_trim(name) > 0) then
            str = str // trim(name) // c_null_char
         else
            str = str // "--" // c_null_char
         end if
      end do

    end function name_options

    !> The line that shows a property of the results on the atoms of
    !> the view of the window: the property, whether the labels of the
    !> view show it and whether its atoms are colored by it (options of
    !> its labels and atoms objects, which this line sets). While the
    !> atoms are colored, a second line has the colormap and its range
    !> (those of the first atoms object that is colored, set in all the
    !> objects colored by the same property).
    subroutine draw_onatoms()
      use representations, only: reptype_atoms, reptype_labels, repflavor_labels_basic, labeltype_atprop,&
         atomcolor_atprop
      use utils, only: iw_cmap_optstr, iw_ncmap
      integer :: i, icol, icmap
      logical :: okview, lab, lab0, col, col0, ch, chprop, chmap, cauto, rauto
      real*8 :: rng(2)
      character(len=10), allocatable :: names(:)
      character(len=10) :: colprop

      ! nothing to show
      call atprop_names(isys,names)
      if (size(names) == 0) return

      ! the view, and the property its labels show or its atoms are
      ! colored by
      okview = view_real(iview)
      lab = .false.
      col = .false.
      icol = 0
      if (okview) then
         ! (the property of the labels, or else that of the colors)
         do i = 1, win(iview)%sc%nrep
            if (.not.win(iview)%sc%rep(i)%isinit .or. .not.win(iview)%sc%rep(i)%shown) cycle
            if (win(iview)%sc%rep(i)%type == reptype_labels) then
               if (lab .or. win(iview)%sc%rep(i)%labels%type /= labeltype_atprop) cycle
               lab = .true.
               w%ap%viewprop = win(iview)%sc%rep(i)%labels%apname
            elseif (win(iview)%sc%rep(i)%type == reptype_atoms) then
               if (col .or. win(iview)%sc%rep(i)%atoms%color_type /= atomcolor_atprop) cycle
               col = .true.
               icol = i
               colprop = win(iview)%sc%rep(i)%atoms%apname
            end if
         end do
         if (col .and. .not.lab) w%ap%viewprop = colprop
      end if
      ! (the first of the list, if the property of the window is not in it)
      if (.not.lab .and. .not.col .and. all(names /= w%ap%viewprop)) w%ap%viewprop = names(1)

      call iw_text("Show on atoms",alignframe=.true.)
      chprop = iw_atprop_combo("##atpropviewprop",isys,w%ap%viewprop,sameline=.true.)
      call iw_tooltip("The property shown on the atoms of the view: the charge, or one of the properties&
         & of the table",ttshown)
      lab0 = lab
      col0 = col
      if (.not.okview) call igBeginDisabled(.true._c_bool)
      ch = iw_checkbox("Labels##atpropviewlab",lab,labelleft=.true.,gap=.true.)
      call iw_tooltip("Label the atoms of the view with the property (the Atomic property text of its&
         & labels object, where the labels of each atom and the number of decimals are chosen)",ttshown)
      ch = iw_checkbox("Colors##atpropviewcol",col,labelleft=.true.,gap=.true.)
      call iw_tooltip("Color the atoms of the view by the property (the Atomic property colors of its&
         & atoms object). The colormap and its range are chosen in the line below",ttshown)
      if (.not.okview) call igEndDisabled()
      if (.not.okview) return

      ! labels switched on or off, or another property while they are on
      if (lab .and. (chprop .or. .not.lab0)) then
         call win(iview)%sc%set_kind_shown(reptype_labels,repflavor_labels_basic,.true.,&
            labeltype=labeltype_atprop,labelprop=w%ap%viewprop)
         call win(iview)%sc%undo_note("Label atoms with " // trim(w%ap%viewprop))
      elseif (lab0 .and. .not.lab) then
         call win(iview)%sc%set_kind_shown(reptype_labels,repflavor_labels_basic,.false.)
         call win(iview)%sc%undo_note("Hide labels")
      end if

      ! the same for the colors
      if ((col .neqv. col0) .or. (col .and. chprop)) then
         call win(iview)%sc%set_atprop_colors(col,w%ap%viewprop,ch)
         if (ch .and. col) then
            call win(iview)%sc%undo_note("Color atoms by " // trim(w%ap%viewprop))
         elseif (ch) then
            call win(iview)%sc%undo_note("Color atoms by element")
         end if
      end if

      ! the colormap of the atoms and its range, while they are colored
      ! (those of the property the atoms have, which is not the one of
      ! the combo if the labels show another)
      if (.not.col .or. icol == 0) return
      colprop = win(iview)%sc%rep(icol)%atoms%apname
      icmap = max(min(win(iview)%sc%rep(icol)%atoms%icmap,iw_ncmap),1)
      cauto = win(iview)%sc%rep(icol)%atoms%icmap_auto
      rng = win(iview)%sc%rep(icol)%atoms%maprange
      rauto = win(iview)%sc%rep(icol)%atoms%maprange_auto
      call iw_text("Colormap",alignframe=.true.)
      call iw_combo_simple("##atpropviewcmap",iw_cmap_optstr,icmap,sameline=.true.,changed=chmap,&
         startsatone=.true.)
      call iw_tooltip("The colors the values of the property are drawn with. Until another is chosen, it&
         & is a red-blue map for values of both signs and a sequential map for values of one sign",ttshown)
      if (chmap) cauto = .false. ! the user has chosen: stop suggesting
      ch = iw_checkbox("Auto range##atpropviewauto",rauto,labelleft=.true.,gap=.true.)
      chmap = chmap .or. ch
      call iw_tooltip("Span the colormap over the values of the property on the atoms (a range symmetric&
         & about zero if they change sign). Uncheck it to set the range",ttshown)
      call iw_text("Range",alignframe=.true.,gap=.true.)
      if (rauto) then
         ! (few digits, to fit the line: the numbers are those of the table)
         call iw_text("[" // string(rng(1),'e',decimal=2) // ", " // string(rng(2),'e',decimal=2) // "]",&
            sameline=.true.)
      else
         ch = iw_dragfloat_real8("##atpropviewrange",x2=rng,speed=max(0.01d0 * maxval(abs(rng)),1d-6),sig=4,&
            sameline=.true.)
         chmap = chmap .or. ch
         call iw_tooltip("The values at the two ends of the colormap. Drag, or double click to type a&
            & value",ttshown)
      end if
      if (chmap) then
         call win(iview)%sc%set_atprop_colors(.true.,colprop,ch,icmap=icmap,icmap_auto=cauto,maprange=rng,&
            maprange_auto=rauto)
         if (ch) call win(iview)%sc%undo_note("Change the colormap of the atoms")
      end if

    end subroutine draw_onatoms

    !> Request the calculation of the form (run_atprop).
    subroutine request_job()

      w%errmsg = ""
      w%okmsg = ""
      if (.not.w%request_block()) return
      w%ap%jsys = isys

    end subroutine request_job

    !> Write the results to the JSON file chosen in the dialog (w%oktext).
    subroutine write_json(r)
      use utils, only: file_name_base
      use tools_io, only: fopen_write, fclose
      type(atprop_results), intent(in) :: r
      integer :: lu, n

      w%errmsg = ""
      w%okmsg = ""
      if (len(jreason) > 0) then
         w%errmsg = jreason
         return
      end if
      lu = fopen_write(w%oktext,errstop=.false.)
      if (lu < 0) then
         w%errmsg = "Could not write the file: " // trim(w%oktext)
         return
      end if
      ! (the text ends with a new line, and so does the record)
      n = len(r%json)
      if (n > 0) then
         if (r%json(n:n) == new_line("a")) n = n - 1
      end if
      write (lu,'(A)') r%json(1:n)
      call fclose(lu)
      call okfile_save_dir(w%oktext)
      w%okmsg = "JSON file written: " // file_name_base(w%oktext)

    end subroutine write_json

  end subroutine draw_atprop

  !> Draw the overlay of the pending job of the atomic properties window.
  module subroutine block_atprop(w)
    use systems, only: sys, sysc, ok_system, sys_init
    use utils, only: iw_wait_overlay
    use tools_io, only: string
    use param, only: newline
    class(window), intent(inout), target :: w

    character(len=:), allocatable :: info
    integer :: isys

    info = ""
    isys = w%ap%jsys
    if (ok_system(isys,sys_init)) then
       info = "System: " // string(isys) // ": " // trim(sysc(isys)%seed%name)
       ! (a recipe sets the reference field in the job)
       if (w%ap%irecipe == irecipe_none .and. sys(isys)%goodfield(sys(isys)%iref)) &
          info = info // newline // "Field:  " // string(sys(isys)%iref) // ": " //&
          trim(sys(isys)%f(sys(isys)%iref)%name)
    end if
    if (w%ap%irecipe /= irecipe_none) then
       call iw_wait_overlay("Loading the fields and integrating the atomic properties...",info,.true.)
    else
       call iw_wait_overlay("Integrating the atomic properties...",info,.true.)
    end if

  end subroutine block_atprop

  !> Run the pending job of the atomic properties window, called by
  !> the main loop after the frame with the overlay: find the basins
  !> of the attractors of the reference field with the method of the
  !> form and integrate the properties of the system in them. The
  !> report of the keyword of the method goes to the output console.
  !> The calculation can be cancelled with Esc, and then the results
  !> stay as they were.
  module subroutine run_atprop(w)
    use systems, only: sys, sysc, ok_system, sys_init, lastchange_cplist
    use systemmod, only: sy, itype_expr
    use integration, only: intgrid_init, intgrid_compute, int_output_header, int_output_fields,&
       int_output_multipoles, int_output_json
    use bisect, only: integrals_compute
    use hirshfeld, only: hirsh_mesh
    use global, only: mesh_type
    use gui_main, only: begin_cancellable, end_cancellable
    use types, only: basindat, int_result
    use surface, only: minisurf
    use tools_io, only: uout
    class(window), intent(inout), target :: w

    type(minisurf), allocatable :: srf(:)
    integer :: isys, ncp0
    character(len=:), allocatable :: errmsg, note, mname, label
    type(basindat) :: bas, bas0
    type(int_result), allocatable :: res(:), res0(:)
    logical :: cancelled, isbis, ismesh
    real*8, allocatable :: acc(:,:)
    type(field_ref) :: oldreg
    integer*8, allocatable :: autonamed(:)
    integer :: i, meth, ntheta, nphi, np, nrays
    integer, allocatable :: cplist(:), rows(:)

    ! the message of a cancelled recipe, which may have changed the system
    character(len=*), parameter :: cancel_msg = "The calculation was cancelled: the results were not&
       & updated. The fields that the recipe loaded stay, and so do the reference field and the&
       & properties if it set them"

    isys = w%ap%jsys
    if (.not.ok_system(isys,sys_init)) return
    if (.not.w%ap%sys%is(isys)) return
    note = ""

    ! the recipe: the fields, the reference field and the properties
    if (w%ap%irecipe /= irecipe_none) then
       call begin_cancellable()
       call recipe_setup(w,isys,note,errmsg)
       cancelled = end_cancellable()
       if (cancelled) then
          w%errmsg = cancel_msg
          return
       elseif (len_trim(errmsg) > 0) then
          w%errmsg = errmsg
          return
       end if
       call w%ap%pfref%set(sys(isys),sys(isys)%iref)
    end if
    errmsg = run_reason(isys,w%ap%imethod,w%ap%bis_selected)
    if (len(errmsg) > 0) then
       w%errmsg = errmsg
       return
    end if
    isbis = (w%ap%imethod == imethod_bisect)
    ismesh = method_onmesh(isys,w%ap%imethod)
    mname = method_name(w%ap%imethod)

    ! the method and the options of the form
    if (ismesh) mname = mname // " (mesh)"
    if (isbis) then
       ! the atoms and the rays, and the expressions of the properties,
       ! which the integration evaluates without a way back
       call bisect_atoms(isys,w%ap%bis_selected,cplist,rows)
       call bisect_quadrature(w,meth,ntheta,nphi,np,nrays,label)
       mname = mname // " (" // label // ")"
       do i = 1, sys(isys)%npropi
          if (.not.sys(isys)%propi(i)%used .or. sys(isys)%propi(i)%itype /= itype_expr) cycle
          call sys(isys)%check_expression(sys(isys)%propi(i)%expr,errmsg)
          if (len_trim(errmsg) > 0) then
             w%errmsg = "The expression of property " // trim(sys(isys)%propi(i)%prop_name) //&
                " can not be evaluated: " // trim(errmsg)
             return
          end if
       end do
    else
       call intgrid_init(sys(isys),bas,method_imtype(w%ap%imethod))
       if (method_basins(w%ap%imethod) .and. w%ap%nnm) then
          bas%ratom = max(w%ap%ratom,0d0)
          bas%expr = trim(adjustl(w%ap%discard))
       elseif (w%ap%imethod == imethod_hirshi) then
          bas%hirsh_iter = .true.
          bas%hirsh_tol = max(w%ap%hirsh_tol,hirsh_tol_min)
          bas%hirsh_maxit = max(w%ap%hirsh_maxit,1_c_int)
       elseif (w%ap%imethod == imethod_iso) then
          bas%higher = w%ap%iso_higher
          bas%isov = w%ap%iso_value
          bas%expr = trim(adjustl(w%ap%iso_discard))
       end if
    end if

    ! run it (the report of the integration uses the global system)
    sy => sys(isys)
    ncp0 = sys(isys)%f(sys(isys)%iref)%ncpcel
    call begin_cancellable()
    if (ismesh) then
       call hirsh_mesh(sys(isys),bas%hirsh_iter,bas%hirsh_tol,bas%hirsh_maxit,mesh_type,w%ap%hirsh_mlevel,&
          acc,errmsg,bas%hirsh_warn)
    elseif (isbis) then
       call integrals_compute(meth,ntheta,nphi,np,cplist,.false.,.false.,bas0,res0,errmsg,srf)
    else
       call intgrid_compute(sys(isys),bas,res,errmsg)
    end if
    cancelled = end_cancellable()

    ! the attractors that are not atoms are new critical points
    if (sys(isys)%f(sys(isys)%iref)%ncpcel /= ncp0) call sysc(isys)%post_event(lastchange_cplist)
    if (cancelled) then
       w%errmsg = "The calculation was cancelled: nothing was updated"
       if (w%ap%irecipe /= irecipe_none) w%errmsg = cancel_msg
       return
    elseif (len_trim(errmsg) > 0) then
       w%errmsg = "The calculation failed: " // trim(errmsg)
       return
    end if

    ! the report, as the keywords write it. The bisection integrates
    ! the atoms that are not equivalent: the results of the window
    ! have a row for every atom of the cell
    if (ismesh) then
       if (.not.allocated(acc)) then
          w%errmsg = "The calculation failed: no results"
          return
       end if
       call mesh_results(isys,acc,bas,res)
    elseif (isbis) then
       call bisect_skip(isys,res0)
       call int_output_header(bas0,res0,.true.,.true.)
       call int_output_fields(bas0,res0,.true.,.true.)
       call bisect_expand(isys,rows,bas0,res0,bas,res)
    else
       write (uout,*)
       call int_output_header(bas,res)
       call int_output_fields(bas,res)
       call int_output_multipoles(bas,res)
    end if

    ! the results of the window, with the text of the JSON file, and
    ! the regions as a field (in place of that of the last results).
    ! The surface objects of the basins that have a surface in the new
    ! results stay, and draw it
    oldreg = sysc(isys)%atprop%r%regref
    call basin_surfaces_autonamed(isys,autonamed)
    do i = 1, sysc(isys)%atprop%r%nattr
       call basin_hide(isys,i,0)
    end do
    call store_results(sysc(isys)%atprop%r,isys,bas,res)
    sysc(isys)%atprop%r%method = mname
    sysc(isys)%atprop%r%ireg = method_ireg(w%ap%imethod)
    if (isbis) sysc(isys)%atprop%r%partial = (size(rows) > 0 .and. size(rows) < sys(isys)%c%ncel)
    call atprop_store_regions(isys,bas,oldreg)
    if (isbis .and. allocated(srf)) call atprop_store_surfaces(isys,bas0,srf,bas)
    call basin_surfaces_update(isys,autonamed)
    ! (the isosurface regions have no JSON: the string comes back
    ! empty; the bisection and the mesh have none either)
    errmsg = ""
    if (.not.isbis .and. .not.ismesh) call int_output_json("",bas,res,errmsg,sysc(isys)%atprop%r%json)
    if (allocated(sysc(isys)%atprop%r%json)) then
       if (len(errmsg) > 0 .or. len(sysc(isys)%atprop%r%json) == 0) deallocate(sysc(isys)%atprop%r%json)
    end if
    w%okmsg = ""

    ! what the recipe could not do and the warnings of the Hirshfeld-I
    ! iteration, which the results depend on
    if (allocated(bas%hirsh_warn)) then
       if (len(note) > 0 .and. len(bas%hirsh_warn) > 0) note = note // new_line("a")
       note = note // bas%hirsh_warn
    end if
    sysc(isys)%atprop%r%warn = note
    call atprop_touch(isys)
    w%errmsg = ""

  end subroutine run_atprop

  !> A combo with the atomic properties of system isys that can be
  !> shown on its atoms (systems, atprop_names), with name selected;
  !> name is the last entry, marked, if the results do not have it.
  !> Returns true, and the new name, if the user chose another. If the
  !> system has none (no results for this geometry), nothing is drawn
  !> and none is true.
  module function iw_atprop_combo(str,isys,name,sameline,none) result(changed)
    use systems, only: atprop_names
    use utils, only: iw_combo_simple
    character(len=*,kind=c_char), intent(in) :: str
    integer, intent(in) :: isys
    character(len=*), intent(inout) :: name
    logical, intent(in), optional :: sameline
    logical, intent(out), optional :: none
    logical :: changed

    character(len=10), allocatable :: names(:)
    character(kind=c_char,len=:), allocatable :: stropt
    integer :: j, isel

    changed = .false.
    call atprop_names(isys,names)
    if (present(none)) none = (size(names) == 0)
    if (size(names) == 0) return

    isel = -1
    stropt = ""
    do j = 1, size(names)
       stropt = stropt // trim(names(j)) // c_null_char
       if (names(j) == name) isel = j - 1
    end do
    if (isel < 0) then
       stropt = stropt // trim(name) // " (not calculated)" // c_null_char
       isel = size(names)
    end if
    call iw_combo_simple(str,stropt,isel,changed=changed,sameline=sameline)
    if (changed) changed = (isel >= 0 .and. isel < size(names))
    if (changed) name = names(isel+1)

  end function iw_atprop_combo

  !xx! private procedures

  !> The recipe for the program that wrote the file of system isys
  !> (irecipe_none if it is not known).
  function recipe_guess(isys) result(irecipe)
    use systems, only: sysc
    use param, only: isformat_r_vasp, isformat_r_qein, isformat_r_qeout, isformat_r_cube,&
       isformat_r_abinit
    integer, intent(in) :: isys
    integer :: irecipe

    irecipe = irecipe_none
    if (sysc(isys)%seed%isformat == isformat_r_vasp) then
       irecipe = irecipe_vasp
    elseif (sysc(isys)%seed%isformat == isformat_r_qein .or. sysc(isys)%seed%isformat == isformat_r_qeout) then
       irecipe = irecipe_qe
    elseif (sysc(isys)%seed%isformat == isformat_r_abinit) then
       irecipe = irecipe_abinit
    elseif (sysc(isys)%seed%isformat == isformat_r_cube .and. allocated(sysc(isys)%fullname)) then
       if (is_ppx_cube(sysc(isys)%fullname)) irecipe = irecipe_qe
    end if

  end function recipe_guess

  !> Whether a cube file was written by pp.x (Quantum ESPRESSO), which
  !> says so in its first line.
  function is_ppx_cube(file)
    use tools_io, only: fopen_read, fclose, getline_raw, lower
    character(len=*), intent(in) :: file
    logical :: is_ppx_cube

    integer :: lu
    character(len=:), allocatable :: line

    is_ppx_cube = .false.
    lu = fopen_read(file,errstop=.false.)
    if (lu < 0) return
    if (getline_raw(lu,line,.false.)) is_ppx_cube = (index(lower(line),"pwscf") > 0)
    call fclose(lu)

  end function is_ppx_cube

  !> Look for the files of the recipe of the window next to the file
  !> of system isys. The files that are not found are left empty.
  !> VASP: the names the program gives them, or after the name of the
  !> file of the system (name.CHGCAR). Quantum ESPRESSO: the densities
  !> by the names qe_name_val, qe_name_ae and qe_name_spin, or the file
  !> of the system (the valence density) if it is a cube file written
  !> by pp.x and has none of the other names; and the output of
  !> pw.x (the file of the system or name.scf.out) or the
  !> pseudopotentials of its input (the same, or name.scf.in). abinit:
  !> the files with the name of the file of the system up to its last
  !> underscore (name_DEN, name_PAWDEN), if it is an abinit file.
  subroutine recipe_find_files(w,isys)
    use systems, only: sysc
    use utils, only: file_name_dir, file_name_root, file_name_base
    use param, only: isformat_r_qein, isformat_r_qeout, isformat_r_cube, isformat_r_abinit
    class(window), intent(inout) :: w
    integer, intent(in) :: isys

    character(len=:), allocatable :: dir, root, file
    integer :: k, j
    logical :: exists

    do k = 1, atprop_nslot
       w%ap%rfile(k)%s = ""
    end do
    if (w%ap%irecipe == irecipe_none) return
    if (.not.allocated(sysc(isys)%fullname)) return
    dir = file_name_dir(sysc(isys)%fullname)
    if (len(dir) == 0) return
    root = file_name_root(sysc(isys)%fullname)

    if (w%ap%irecipe == irecipe_vasp) then
       do k = 1, recipe_nslot(irecipe_vasp)
          file = dir // trim(slot_name(k,irecipe_vasp))
          inquire(file=file,exist=exists)
          if (.not.exists .and. root /= sysc(isys)%fullname) then
             file = root // "." // trim(slot_name(k,irecipe_vasp))
             inquire(file=file,exist=exists)
          end if
          if (exists) w%ap%rfile(k)%s = file
       end do

    elseif (w%ap%irecipe == irecipe_qe) then
       ! the densities
       inquire(file=dir // qe_name_val,exist=exists)
       if (exists) then
          w%ap%rfile(islot_val)%s = dir // qe_name_val
       elseif (sysc(isys)%seed%isformat == isformat_r_cube .and.&
          file_name_base(sysc(isys)%fullname) /= qe_name_ae .and.&
          file_name_base(sysc(isys)%fullname) /= qe_name_spin) then
          if (is_ppx_cube(sysc(isys)%fullname)) w%ap%rfile(islot_val)%s = sysc(isys)%fullname
       end if
       inquire(file=dir // qe_name_ae,exist=exists)
       if (exists) w%ap%rfile(islot_qeae)%s = dir // qe_name_ae
       inquire(file=dir // qe_name_spin,exist=exists)
       if (exists) w%ap%rfile(islot_qespin)%s = dir // qe_name_spin

       ! the valence electrons: the output of pw.x, or the
       ! pseudopotentials of its input
       if (sysc(isys)%seed%isformat == isformat_r_qeout) then
          w%ap%rfile(islot_qepsp)%s = sysc(isys)%fullname
       else
          inquire(file=root // ".scf.out",exist=exists)
          if (exists) w%ap%rfile(islot_qepsp)%s = root // ".scf.out"
       end if
       if (len(w%ap%rfile(islot_qepsp)%s) == 0) then
          if (sysc(isys)%seed%isformat == isformat_r_qein) then
             call qein_upf_files(sysc(isys)%fullname,w%ap%rfile(islot_qepsp)%s)
          else
             inquire(file=root // ".scf.in",exist=exists)
             if (exists) call qein_upf_files(root // ".scf.in",w%ap%rfile(islot_qepsp)%s)
          end if
       end if

    elseif (w%ap%irecipe == irecipe_abinit) then
       if (sysc(isys)%seed%isformat /= isformat_r_abinit) return
       k = index(sysc(isys)%fullname,"_",back=.true.)
       if (k <= len(dir)) return
       do j = 1, recipe_nslot(irecipe_abinit)
          file = sysc(isys)%fullname(1:k-1) // trim(slot_name(j,irecipe_abinit))
          inquire(file=file,exist=exists)
          if (exists) w%ap%rfile(j)%s = file
       end do
    end if

  end subroutine recipe_find_files

  !> The pseudopotential files of an input of pw.x (Quantum ESPRESSO)
  !> that exist, separated by null characters (list): the files of its
  !> ATOMIC_SPECIES in its pseudo_dir (relative to the directory of
  !> the input; by default, the ESPRESSO_PSEUDO environment variable
  !> or $HOME/espresso/pseudo, as in pw.x) or next to the input.
  subroutine qein_upf_files(file,list)
    use crystalseedmod, only: read_qein_pseudos
    use utils, only: file_name_dir
    use tools_io, only: getenv_alloc
    use param, only: dirsep, mlen
    character(len=*), intent(in) :: file
    character(len=:), allocatable, intent(inout) :: list

    integer :: k, n
    character(len=:), allocatable :: pdir, dir, cand, errmsg
    character(len=mlen), allocatable :: names(:)
    logical :: exists

    list = ""
    call read_qein_pseudos(file,pdir,n,names,errmsg)
    if (n == 0) return

    ! the directory of the pseudopotentials
    dir = file_name_dir(file)
    if (len(pdir) == 0) then
       pdir = getenv_alloc("ESPRESSO_PSEUDO")
       if (len(pdir) == 0) then
          pdir = getenv_alloc("HOME")
          if (len(pdir) > 0) pdir = pdir // dirsep // "espresso" // dirsep // "pseudo"
       end if
    elseif (pdir(1:1) /= "/" .and. index(pdir,":") == 0) then
       ! (without the ./, so that the files in the directory of the
       ! input show as files of that directory)
       if (pdir == ".") pdir = ""
       if (len(pdir) >= 2) then
          if (pdir(1:2) == "./") pdir = pdir(3:)
       end if
       pdir = dir // pdir
    end if
    k = len(pdir)
    if (k > 0) then
       if (pdir(k:k) /= "/" .and. pdir(k:k) /= dirsep) pdir = pdir // dirsep
    end if

    ! the files that exist
    do k = 1, n
       exists = .false.
       if (len(pdir) > 0) then
          cand = pdir // trim(names(k))
          inquire(file=cand,exist=exists)
       end if
       if (.not.exists) then
          cand = dir // trim(names(k))
          inquire(file=cand,exist=exists)
       end if
       if (exists) then
          if (len(list) > 0) list = list // c_null_char
          list = list // cand
       end if
    end do

  end subroutine qein_upf_files

  !> Whether the regions of a method of the window are the basins of
  !> the attractors of the reference field (YT, BADER).
  function method_basins(imethod)
    integer, intent(in) :: imethod
    logical :: method_basins

    method_basins = (method_ireg(imethod) == atprop_reg_basins)

  end function method_basins

  !> Whether the regions of a method of the window are the atoms,
  !> whatever the reference field is (Hirshfeld, Hirshfeld-I, Voronoi).
  function method_atoms(imethod)
    integer, intent(in) :: imethod
    logical :: method_atoms

    method_atoms = (method_ireg(imethod) == atprop_reg_atoms)

  end function method_atoms

  !> Why the recipe of the window cannot run (empty if it can): the
  !> method has no atoms, it has no valence density, or the one it has
  !> is the all-electron valence density of abinit.
  function recipe_reason(w) result(reason)
    class(window), intent(in) :: w
    character(len=:), allocatable :: reason

    integer :: n

    reason = ""
    if (w%ap%irecipe < 1 .or. w%ap%irecipe > nrecipe) return
    if (w%ap%imethod == imethod_iso) then
       reason = "The isosurface regions are those of a field of your choice, and a recipe is for the&
          & charges of the atoms: choose the recipe None"
    elseif (w%ap%imethod == imethod_bisect) then
       reason = "A recipe loads grids, and the bisection method is for a reference field that is not a&
          & grid: choose another method, or the recipe None"
    elseif (len(w%ap%rfile(islot_val)%s) == 0) then
       reason = "The recipe needs the valence density (" // trim(recipe_val_text(w%ap%irecipe)) // ")"
    elseif (w%ap%irecipe == irecipe_abinit) then
       ! (the two files of abinit have the same electrons: by the name)
       n = len(w%ap%rfile(islot_val)%s)
       if (n >= len(abinit_name_ae)) then
          if (w%ap%rfile(islot_val)%s(n-len(abinit_name_ae)+1:) == abinit_name_ae) &
             reason = "The file of the valence density is a _PAWDEN, whose integrals on a grid are not good:&
             & the recipe integrates the _DEN"
       end if
    end if

  end function recipe_reason

  !> Whether the recipe of the window has the files of the
  !> all-electron density.
  function recipe_hasae(w) result(hasae)
    class(window), intent(in) :: w
    logical :: hasae

    integer :: k, islot

    hasae = .false.
    if (w%ap%irecipe < 1 .or. w%ap%irecipe > nrecipe) return
    do k = 1, size(recipe_islot_ae,1)
       islot = recipe_islot_ae(k,w%ap%irecipe)
       if (islot == 0) cycle
       if (len(w%ap%rfile(islot)%s) == 0) return
    end do
    hasae = .true.

  end function recipe_hasae

  !> Set up system isys for the recipe of the window. Read the valence
  !> electrons of the species from its pseudopotentials (those the
  !> user set stay), load the fields of its files (those loaded
  !> already are not loaded again), make the reference field (the
  !> all-electron density or, without it, the valence density with the
  !> core of the atoms added; the valence density if the regions of
  !> the method are the atoms), and leave the volume, the valence
  !> electrons and, if the files have a spin density, the magnetic
  !> moments as the list of properties of the system; the second
  !> becomes the number of electrons of the Charges section. On
  !> output, note is what the recipe could not do but does not stop
  !> the calculation (empty if nothing). On error, errmsg is not
  !> empty. If the user cancels, the routine returns at once with an
  !> empty errmsg (abort_requested is set).
  subroutine recipe_setup(w,isys,note,errmsg)
    use systems, only: sys, sysc
    use systemmod, only: itype_v, itype_f, itype_fval
    use fieldmod, only: type_grid
    use crystalseedmod, only: read_valence_charges
    use global, only: abort_requested, abort_poll
    use utils, only: file_name_abs
    use tools_io, only: string
    class(window), intent(inout) :: w
    integer, intent(in) :: isys
    character(len=:), allocatable, intent(out) :: note
    character(len=:), allocatable, intent(out) :: errmsg

    logical :: hasae, usecore, isnew, same
    integer :: idval, idae0, idae2, idref, idspin, k, kq, ipsp, irecipe, is, n1, n2
    integer, allocatable :: zc(:), zc0(:), z1(:), z2(:)
    character(len=:), allocatable :: line, name, unknown, nocore, okmsg, ferr, fspin, pre, mid
    real*8 :: ncore
    real*8, allocatable :: q1(:), q2(:)

    ! the all-electron density has more electrons than the valence
    ! density; if it has fewer than this fraction, it is not it
    real*8, parameter :: ae_min_ratio = 0.95d0

    ! a _PAWDEN of abinit has the core (prtden 3) if it has more
    ! electrons than the valence density by this fraction of the core
    ! electrons of the atoms (the core is not integrated well on a
    ! grid); otherwise, it is the valence density (prtden 2)
    real*8, parameter :: pawden_core_ratio = 0.25d0

    ! the valence electrons of two pseudopotentials are the same up to this
    real*8, parameter :: zval_tol = 1d-6

    ! a spin density has at most the electrons of the valence density,
    ! up to this fraction
    real*8, parameter :: spin_tol = 1d-3

    ! the basins of a density without the core of some atoms
    character(len=*), parameter :: msg_nocore = "The basins are those of the valence density without&
       & the core of "
    character(len=*), parameter :: msg_nomax = ", which may have no maximum at those atoms: "

    note = ""
    errmsg = recipe_reason(w)
    if (len(errmsg) > 0) return
    irecipe = w%ap%irecipe

    ! the valence electrons of the species, which the core needs
    ipsp = recipe_islot_zval(w%ap%irecipe)
    if (len(w%ap%rfile(ipsp)%s) > 0) then
       call read_zval_files(isys,w%ap%rfile(ipsp)%s,.true.,note,okmsg)
       if (len(note) > 0 .and. len(okmsg) == 0) then
          errmsg = note
          note = ""
          return
       end if
    end if
    call recipe_core(isys,zc,unknown,nocore)
    allocate(zc0(size(zc,1)))
    zc0 = 0

    ! the fields of the files, which have to be of this structure.
    ! If the regions of the method are the atoms, the reference field
    ! is the valence density (the all-electron density is not smooth
    ! enough for them) and the core does not matter, except in
    ! Hirshfeld-I, which adds the core electrons to the populations
    hasae = recipe_hasae(w) .and. .not.method_atoms(w%ap%imethod)
    usecore = (method_basins(w%ap%imethod) .and. .not.hasae) .or. w%ap%imethod == imethod_hirshi
    call recipe_field(isys,irecipe,w%ap%rfile(islot_val)%s,.not.usecore,zc,idval,errmsg)
    if (len(errmsg) > 0 .or. abort_poll()) return
    idref = idval
    if (hasae .and. irecipe == irecipe_vasp) then
       call recipe_field(isys,irecipe,w%ap%rfile(islot_aeccar0)%s,.false.,zc0,idae0,errmsg)
       if (len(errmsg) > 0 .or. abort_poll()) return
       call recipe_field(isys,irecipe,w%ap%rfile(islot_aeccar2)%s,.false.,zc0,idae2,errmsg)
       if (len(errmsg) > 0 .or. abort_poll()) return
       if (any(sys(isys)%f(idae0)%grid%n /= sys(isys)%f(idval)%grid%n) .or.&
          any(sys(isys)%f(idae2)%grid%n /= sys(isys)%f(idval)%grid%n)) then
          errmsg = "The grids of the CHGCAR, the AECCAR0 and the AECCAR2 are not the same size"
          return
       end if

       ! the all-electron density: the one made before from the same
       ! two fields (it is newer than both), or a new one
       line = 'as "$' // string(idae0) // "+$" // string(idae2) // '"'
       idref = 0
       do k = 1, sys(isys)%nf
          if (.not.sys(isys)%goodfield(k,type=type_grid)) cycle
          if (.not.allocated(sys(isys)%f(k)%loadcmd)) cycle
          if (sys(isys)%f(k)%loadcmd /= line) cycle
          if (sys(isys)%f(k)%uid < sys(isys)%f(idae0)%uid .or. sys(isys)%f(k)%uid < sys(isys)%f(idae2)%uid) cycle
          idref = k
          exit
       end do
       if (idref == 0) then
          call sys(isys)%load_field_string(line,.false.,idref,errmsg)
          if (abort_requested) return
          if (len_trim(errmsg) > 0) then
             errmsg = "Could not make the all-electron density: " // trim(errmsg)
             return
          end if
          errmsg = ""
       end if
    elseif (hasae .and. irecipe == irecipe_qe) then
       call recipe_field(isys,irecipe,w%ap%rfile(islot_qeae)%s,.false.,zc0,idref,errmsg)
       if (len(errmsg) > 0 .or. abort_poll()) return
       if (any(sys(isys)%f(idref)%grid%n /= sys(isys)%f(idval)%grid%n)) then
          errmsg = "The grids of the valence and the all-electron densities are not the same size"
          return
       end if
       if (sum(sys(isys)%f(idref)%grid%f) < ae_min_ratio * sum(sys(isys)%f(idval)%grid%f)) then
          errmsg = "The all-electron density has fewer electrons than the valence density: are the two&
             & files exchanged?"
          return
       end if
    elseif (hasae) then
       ! abinit: the all-electron valence density with the core of the
       ! atoms added or, if the file has the core already, as it is.
       ! The core is that of the pseudopotentials of the valence
       ! density, which have to be those of this file
       call read_valence_charges(w%ap%rfile(islot_val)%s,n1,z1,q1,ferr)
       call read_valence_charges(w%ap%rfile(islot_pawden)%s,n2,z2,q2,ferr)
       same = (n1 == n2)
       if (same) same = all(z1(1:n1) == z2(1:n1)) .and. all(abs(q1(1:n1) - q2(1:n1)) < zval_tol)
       if (.not.same) then
          errmsg = "The _DEN and the _PAWDEN are not of the same calculation: their pseudopotentials are&
             & different"
          return
       end if
       call recipe_field(isys,irecipe,w%ap%rfile(islot_pawden)%s,.false.,zc,idref,errmsg,isnew)
       if (len(errmsg) > 0 .or. abort_poll()) return
       if (any(sys(isys)%f(idref)%grid%n /= sys(isys)%f(idval)%grid%n)) then
          errmsg = "The grids of the _DEN and the _PAWDEN are not the same size"
          return
       end if
       ncore = 0d0
       do k = 1, sys(isys)%c%ncel
          is = sys(isys)%c%atcel(k)%is
          if (zc(is) > 0) ncore = ncore + real(sys(isys)%c%spc(is)%z - zc(is),8)
       end do
       usecore = (ncore <= 0d0) .or. nelec(idref) - nelec(idval) <= pawden_core_ratio * ncore
       if (.not.usecore .and. sys(isys)%f(idref)%usecore) then
          ! (the copy with the core that was loaded to count its
          ! electrons is of no more use)
          if (isnew) call sys(isys)%unload_field(idref)
          call recipe_field(isys,irecipe,w%ap%rfile(islot_pawden)%s,.false.,zc0,idref,errmsg)
          if (len(errmsg) > 0 .or. abort_poll()) return
       end if
    end if
    if (usecore) then
       ! the basins, or the Hirshfeld-I populations, miss the core of
       ! some atoms
       pre = msg_nocore
       mid = msg_nomax
       if (w%ap%imethod == imethod_hirshi) then
          pre = "Hirshfeld-I adds the core electrons of the atoms to their populations, and those of "
          mid = " are missing: "
       end if
       if (len(unknown) > 0) call add_note(pre // unknown // mid // "their valence electrons are not&
          & known (the pseudopotentials, or the Charges section)")
       if (len(nocore) > 0) call add_note(pre // nocore // mid // "the program has no core density&
          & for those valence electrons")
    end if

    ! the spin density, whose integrals are the magnetic moments: the
    ! second block of the CHGCAR, which is followed by two more in a
    ! noncollinear calculation (VASP), or a file (Quantum ESPRESSO).
    ! The CHGCAR is not chosen for its spin density, so the charges
    ! are calculated if it is not good
    idspin = 0
    if (irecipe == irecipe_vasp) then
       if (sys(isys)%f(idval)%grid%hasnextblock) then
          call recipe_field(isys,irecipe,w%ap%rfile(islot_val)%s,.false.,zc0,idspin,ferr,isnew,2)
          if (abort_poll()) return
          if (idspin == 0) then
             call no_moments("the second block of the CHGCAR could not be read")
          elseif (sys(isys)%f(idspin)%grid%hasnextblock) then
             call no_moments("the CHGCAR has more than two blocks (a noncollinear calculation?)")
          elseif (abs(nelec(idspin)) > (1d0 + spin_tol) * nelec(idval)) then
             call no_moments("the second block of the CHGCAR has more electrons than the first, so it&
                & is not a spin density")
          elseif (isnew) then
             ! (the field of the first block has the same name)
             sys(isys)%f(idspin)%name = trim(sys(isys)%f(idspin)%name) // " (spin density)"
          end if
       end if
    elseif (irecipe == irecipe_qe .and. len(w%ap%rfile(islot_qespin)%s) > 0) then
       ! (the path of no file is not that of a file)
       fspin = file_name_abs(w%ap%rfile(islot_qespin)%s)
       if (fspin == file_name_abs(w%ap%rfile(islot_val)%s) .or.&
          fspin == file_name_abs(w%ap%rfile(islot_qeae)%s)) then
          errmsg = "The file of the spin density is that of another density of the recipe: the spin&
             & density is written by pp.x with plot_num = 6"
          return
       end if
       call recipe_field(isys,irecipe,w%ap%rfile(islot_qespin)%s,.false.,zc0,idspin,errmsg)
       if (len(errmsg) > 0 .or. abort_poll()) return
       if (any(sys(isys)%f(idspin)%grid%n /= sys(isys)%f(idval)%grid%n)) then
          errmsg = "The grids of the valence and the spin densities are not the same size"
          return
       end if
       if (abs(nelec(idspin)) > (1d0 + spin_tol) * nelec(idval)) then
          errmsg = "The spin density has more electrons than the valence density: it is not a spin&
             & density (pp.x with plot_num = 6)"
          return
       elseif (abs(nelec(idspin)) > (1d0 - spin_tol) * nelec(idval)) then
          call add_note("The spin density has as many electrons as the valence density: unless all&
             & the electrons have the same spin, the file is not a spin density (pp.x with&
             & plot_num = 6)")
       end if
    end if
    sysc(isys)%showfields = .true.

    ! the reference field
    if (sys(isys)%iref /= idref) call sys(isys)%set_reference(idref,.false.)

    ! the list of properties: the volume, the valence electrons (the
    ! integrals of the all-electron density on a grid are not good)
    ! and the magnetic moments. The valence electrons are the first
    ! property of the list with the integral of the valence density,
    ! without the core that is added to a field with pseudopotential
    ! charges, or a new one; the magnetic moments, the integral of
    ! the spin density, come after them
    kq = 0
    do k = 1, sys(isys)%npropi
       if (is_valence(k)) then
          kq = k
          name = trim(adjustl(sys(isys)%propi(k)%prop_name))
          exit
       end if
    end do
    do k = sys(isys)%npropi, 1, -1
       if (k == kq .or. .not.sys(isys)%propi(k)%used) cycle
       if (sys(isys)%propi(k)%itype /= itype_v) call sys(isys)%delete_integprop(k)
    end do
    if (kq == 0) then
       name = "Pop"
       call sys(isys)%new_integrable_string(string(idval) // " fval name " // name,errmsg)
       if (len_trim(errmsg) > 0) then
          errmsg = "Could not add the valence electrons to the list of properties: " // trim(errmsg)
          return
       end if
       errmsg = ""
    end if
    sysc(isys)%atprop%qname = name
    call atprop_touch(isys)
    if (idspin > 0) then
       call sys(isys)%new_integrable_string(string(idspin) // " f name Moment",errmsg)
       if (len_trim(errmsg) > 0) then
          errmsg = "Could not add the magnetic moments to the list of properties: " // trim(errmsg)
          return
       end if
       errmsg = ""
    end if

  contains

    !> Add a line to what the recipe could not do (note).
    subroutine add_note(str)
      character(len=*), intent(in) :: str

      if (len(note) > 0) note = note // new_line("a")
      note = note // str

    end subroutine add_note

    !> Leave the magnetic moments out: the spin density is not used
    !> (it is unloaded if it was loaded now), and a note says why.
    subroutine no_moments(why)
      character(len=*), intent(in) :: why

      if (idspin > 0 .and. isnew) call sys(isys)%unload_field(idspin)
      idspin = 0
      call add_note("The magnetic moments are not calculated: " // why)

    end subroutine no_moments

    !> The electrons of the cell in grid field id.
    function nelec(id)
      integer, intent(in) :: id
      real*8 :: nelec

      nelec = sys(isys)%f(id)%grid%cell_integral(sys(isys)%c%omega)

    end function nelec

    !> Whether property k of the list is the integral of the valence
    !> density (the field of the first file) with no core added.
    function is_valence(k)
      integer, intent(in) :: k
      logical :: is_valence

      is_valence = .false.
      if (.not.sys(isys)%propi(k)%used) return
      if (sys(isys)%propi_field(k) /= idval) return
      is_valence = (sys(isys)%propi(k)%itype == itype_fval) .or.&
         (sys(isys)%propi(k)%itype == itype_f .and. .not.sys(isys)%f(idval)%usecore)

    end function is_valence

  end subroutine recipe_setup

  !> The pseudopotential charges of the species of system isys for
  !> the core that is added to the valence density, from the valence
  !> electrons of the Charges section: zc (zero for a species with no
  !> core). The species of an element have the same, the first that
  !> was given (LOAD sets them by element). unknown has the names of the species that may have a
  !> core but whose valence electrons were not given, and nocore those
  !> with valence electrons (in parentheses) for which the program has
  !> no core density (empty if none).
  subroutine recipe_core(isys,zc,unknown,nocore)
    use systems, only: sys, sysc
    use grid1mod, only: grid1_register_core
    use tools_io, only: string
    integer, intent(in) :: isys
    integer, allocatable, intent(out) :: zc(:)
    character(len=:), allocatable, intent(out) :: unknown, nocore

    integer :: is, js, nspc, z
    integer, allocatable :: zc0(:)
    character(len=:), allocatable :: errmsg

    ! the atoms up to this atomic number have no core
    integer, parameter :: zmax_nocore = 2

    nspc = sys(isys)%c%nspc
    allocate(zc(nspc),zc0(nspc))
    zc = 0
    unknown = ""
    nocore = ""
    if (.not.allocated(sysc(isys)%atprop%zval)) return
    if (size(sysc(isys)%atprop%zval) /= nspc) return

    ! the charges given
    zc0 = 0
    do is = 1, nspc
       ! (a whole number of electrons between one and those of the atom)
       if (sysc(isys)%atprop%zval(is) >= 0.5d0 .and.&
          sysc(isys)%atprop%zval(is) < real(sys(isys)%c%spc(is)%z,8) - 0.5d0) &
          zc0(is) = nint(sysc(isys)%atprop%zval(is))
    end do

    ! the first given to a species of the same element
    do is = 1, nspc
       do js = 1, nspc
          if (zc0(js) == 0 .or. sys(isys)%c%spc(js)%z /= sys(isys)%c%spc(is)%z) cycle
          zc(is) = zc0(js)
          exit
       end do
    end do

    ! the species that are left without their core
    do is = 1, nspc
       z = sys(isys)%c%spc(is)%z
       if (zc(is) > 0) then
          call grid1_register_core(z,zc(is),errmsg)
          if (len_trim(errmsg) > 0) then
             if (len(nocore) > 0) nocore = nocore // ", "
             nocore = nocore // trim(sys(isys)%c%spc(is)%name) // " (" // string(zc(is)) // ")"
             zc(is) = 0
          end if
       elseif (z > zmax_nocore .and. sysc(isys)%atprop%zsrc(is) == zsrc_default) then
          if (len(unknown) > 0) unknown = unknown // ", "
          unknown = unknown // trim(sys(isys)%c%spc(is)%name)
       end if
    end do

  end subroutine recipe_core

  !> Check that the structure in a density file of recipe irecipe
  !> (VASP, a cube or xsf file, or an abinit file) is that of system
  !> isys: the same cell, and each atom of the file at an atom of the
  !> system of the same element (if the file has the elements). If it
  !> is not, or the file cannot be read, errmsg says why.
  subroutine recipe_check_structure(isys,irecipe,file,errmsg)
    use systems, only: sys
    use crystalseedmod, only: crystalseed
    use utils, only: file_name_base
    use tools_io, only: string
    use tools_math, only: m_x2c_from_cellpar
    use param, only: icrd_crys
    integer, intent(in) :: isys
    integer, intent(in) :: irecipe
    character(len=*), intent(in) :: file
    character(len=:), allocatable, intent(out) :: errmsg

    type(crystalseed) :: seed
    logical :: hastypes
    integer :: i, j, id, ier
    real*8 :: g(3,3), m(3,3)
    character(len=:), allocatable :: why

    ! the cells are different if an element of their metric tensors
    ! differs by more than this fraction of the lengths involved, and
    ! an atom of the file is at an atom of the system up to this
    ! distance (bohr)
    real*8, parameter :: cell_tol = 1d-4
    real*8, parameter :: atom_tol = 1d-1

    if (irecipe == irecipe_vasp) then
       call seed%read_vasp(file,.false.,hastypes,errmsg)
    elseif (irecipe == irecipe_abinit) then
       call seed%read_abinit(file,.false.,errmsg)
       hastypes = .true.
    else
       call seed%read_any_file(file,0,errmsg)
       hastypes = .true.
    end if
    if (len_trim(errmsg) == 0) then
       m = 0d0
       if (.not.allocated(seed%x)) then
          errmsg = "it has no atoms"
       elseif (seed%useabr == 1) then
          m = m_x2c_from_cellpar(seed%aa,seed%bb,ier)
          if (ier /= 0) errmsg = "its cell is not valid"
       elseif (seed%useabr == 2) then
          m = seed%m_x2c
       else
          errmsg = "it has no cell"
       end if
    end if
    if (len_trim(errmsg) > 0) then
       errmsg = "Could not read the structure in " // file_name_base(file) // ": " // trim(errmsg)
       return
    end if
    errmsg = ""

    why = ""
    g = matmul(transpose(m),m)
    do i = 1, 3
       do j = 1, 3
          if (abs(g(i,j) - sys(isys)%c%gtensor(i,j)) > &
             cell_tol * sqrt(sys(isys)%c%gtensor(i,i) * sys(isys)%c%gtensor(j,j))) why = "the cell is different"
       end do
    end do
    if (len(why) == 0 .and. seed%nat /= sys(isys)%c%ncel) &
       why = "it has " // string(seed%nat) // " atoms and the cell of the system has " // string(sys(isys)%c%ncel)
    if (len(why) == 0) then
       do i = 1, seed%nat
          id = sys(isys)%c%identify_atom(seed%x(:,i),icrd_crys,distmax=atom_tol)
          if (id == 0) then
             why = "its atom " // string(i) // " is not at an atom of the system"
          elseif (hastypes) then
             if (seed%spc(seed%is(i))%z /= sys(isys)%c%spc(sys(isys)%c%atcel(id)%is)%z) &
                why = "its atom " // string(i) // " (" // trim(seed%spc(seed%is(i))%name) //&
                ") is at an atom of another element of the system"
          end if
          if (len(why) > 0) exit
       end do
    end if
    if (len(why) > 0) &
       errmsg = "The structure in " // file_name_base(file) // " is not that of the system: " // why

  end subroutine recipe_check_structure

  !> The field of system isys with the density of a file of recipe
  !> irecipe (block iblk of a CHGCAR, AECCAR0 or AECCAR2, the first if
  !> it is not given; a cube or xsf file; an abinit file): the one
  !> that is loaded already or, if there is none, a new one (id),
  !> which has to be of the structure of the system. The field has the
  !> pseudopotential charges zc (all zero for no core), or any if
  !> anycore; a new one has none with anycore. On error, errmsg is not
  !> empty and id is zero. If present, isnew is whether the field was
  !> loaded now.
  subroutine recipe_field(isys,irecipe,file,anycore,zc,id,errmsg,isnew,iblk)
    use systems, only: sys
    use fieldmod, only: type_grid
    use fieldseedmod, only: fieldseed
    use global, only: abort_requested
    use utils, only: file_name_abs, file_name_base
    use tools_io, only: quoteword, lower, nameguess, string
    use param, only: ifformat_vasp, ifformat_cube, ifformat_bincube, ifformat_xsf, ifformat_abinit
    integer, intent(in) :: isys
    integer, intent(in) :: irecipe
    character(len=*), intent(in) :: file
    logical, intent(in) :: anycore
    integer, intent(in) :: zc(:)
    integer, intent(out) :: id
    character(len=:), allocatable, intent(out) :: errmsg
    logical, intent(out), optional :: isnew
    integer, intent(in), optional :: iblk

    integer :: k, is, js, iblk_
    type(fieldseed) :: seed
    character(len=:), allocatable :: line, fabs
    logical :: ok

    id = 0
    if (present(isnew)) isnew = .false.
    iblk_ = 1
    if (present(iblk)) iblk_ = iblk
    call recipe_check_structure(isys,irecipe,file,errmsg)
    if (len(errmsg) > 0) return

    ! a field of the whole cell that was loaded from this file alone
    ! (the same block of a VASP file), with the values of the file
    ! and the core asked for
    fabs = file_name_abs(file)
    do k = 1, sys(isys)%nf
       if (.not.sys(isys)%goodfield(k,type=type_grid)) cycle
       if (sys(isys)%f(k)%grid%partial) cycle
       if (.not.allocated(sys(isys)%f(k)%loadcmd) .or. .not.allocated(sys(isys)%f(k)%loadfiles)) cycle
       if (size(sys(isys)%f(k)%loadfiles,1) /= 1) cycle
       if (file_name_abs(trim(sys(isys)%f(k)%loadfiles(1))) /= fabs) cycle
       line = sys(isys)%f(k)%loadcmd
       call seed%parse(line,.true.)
       if (irecipe == irecipe_vasp) then
          ok = (seed%iff == ifformat_vasp .and. seed%vaspblk == iblk_)
       elseif (irecipe == irecipe_abinit) then
          ok = (seed%iff == ifformat_abinit)
       else
          ok = (seed%iff == ifformat_cube .or. seed%iff == ifformat_bincube .or. seed%iff == ifformat_xsf)
       end if
       if (.not.ok) cycle
       if (index(lower(seed%elseopt),"normalize") > 0) cycle
       if (allocated(sys(isys)%f(k)%optcmd)) then
          if (index(lower(sys(isys)%f(k)%optcmd),"normalize") > 0) cycle
       end if
       if (.not.anycore) then
          if (sys(isys)%f(k)%usecore .neqv. any(zc > 0)) cycle
          if (sys(isys)%f(k)%usecore) then
             if (.not.allocated(sys(isys)%f(k)%zpsp)) cycle
             if (size(sys(isys)%f(k)%zpsp,1) /= size(zc,1)) cycle
             if (any(max(sys(isys)%f(k)%zpsp,0) /= zc)) cycle
          end if
       end if
       id = k
       return
    end do

    ! a new field, with the core of each element
    line = quoteword(file)
    if (irecipe == irecipe_vasp) then
       line = "vasp " // line
       if (iblk_ > 1) line = line // " " // string(iblk_)
    end if
    if (irecipe == irecipe_abinit) line = "abinit " // line
    if (.not.anycore .and. any(zc > 0)) then
       line = line // " zpsp"
       do is = 1, size(zc,1)
          if (zc(is) <= 0) cycle
          ok = .true.
          do js = 1, is-1
             if (sys(isys)%c%spc(js)%z == sys(isys)%c%spc(is)%z) ok = .false.
          end do
          if (ok) line = line // " " // lower(trim(nameguess(sys(isys)%c%spc(is)%z,.true.))) // " " // string(zc(is))
       end do
    end if
    call sys(isys)%load_field_string(line,.false.,id,errmsg)
    if (abort_requested) return
    if (len_trim(errmsg) > 0) then
       errmsg = "Could not load " // file_name_base(file) // ": " // trim(errmsg)
       id = 0
       return
    end if
    errmsg = ""
    if (.not.sys(isys)%goodfield(id,type=type_grid)) then
       errmsg = "Could not load " // file_name_base(file) // " as a grid"
       id = 0
       return
    end if
    if (present(isnew)) isnew = .true.

  end subroutine recipe_field

  !> Read the valence electrons of the species of system isys from
  !> pseudopotential files (files, separated by null characters). The
  !> pseudopotentials of a file go to the species in order if they are
  !> the same elements in the same order (a POTCAR, which can have two
  !> of the same element), and by element otherwise. With keepedited,
  !> the values the user edited stay. On output, okmsg has the species
  !> that were read (empty if none) and errmsg the files that could
  !> not be read, or that nothing was read.
  subroutine read_zval_files(isys,files,keepedited,errmsg,okmsg)
    use systems, only: sys, sysc
    use crystalseedmod, only: read_valence_charges
    use utils, only: file_name_base
    integer, intent(in) :: isys
    character(len=*), intent(in) :: files
    logical, intent(in) :: keepedited
    character(len=:), allocatable, intent(out) :: errmsg, okmsg

    character(len=:), allocatable :: str, ferr, done
    integer :: k, m, n, is, nspc
    integer, allocatable :: z(:)
    real*8, allocatable :: q(:)
    logical, allocatable :: isset(:)
    logical :: inorder

    errmsg = ""
    okmsg = ""
    nspc = sys(isys)%c%nspc
    if (.not.allocated(sysc(isys)%atprop%zval)) return
    if (size(sysc(isys)%atprop%zval) /= nspc) return
    allocate(isset(nspc))
    isset = .false.
    str = files
    do while (len(str) > 0)
       k = index(str,c_null_char)
       if (k == 0) k = len(str) + 1
       if (k > 1) then
          call read_valence_charges(str(1:k-1),n,z,q,ferr)
          if (len_trim(ferr) > 0) then
             if (len(errmsg) > 0) errmsg = errmsg // new_line("a")
             errmsg = errmsg // file_name_base(str(1:k-1)) // ": " // trim(ferr)
          end if
          inorder = (n == nspc)
          if (inorder) inorder = all(z(1:n) == sys(isys)%c%spc(1:nspc)%z)
          do m = 1, n
             do is = 1, nspc
                if (inorder .and. is /= m) cycle
                if (sys(isys)%c%spc(is)%z /= z(m)) cycle
                isset(is) = .true.
                if (keepedited .and. sysc(isys)%atprop%zsrc(is) == zsrc_edited) cycle
                sysc(isys)%atprop%zval(is) = q(m)
                sysc(isys)%atprop%zsrc(is) = zsrc_file
             end do
          end do
       end if
       str = str(k+1:)
    end do
    done = ""
    do is = 1, nspc
       if (.not.isset(is)) cycle
       if (len(done) > 0) done = done // ", "
       done = done // trim(sys(isys)%c%spc(is)%name)
    end do
    if (len(done) > 0) then
       call atprop_touch(isys)
       okmsg = "Valence electrons read for " // done
    elseif (len(errmsg) == 0) then
       errmsg = "The files have no pseudopotential of a species of this system"
    end if

  end subroutine read_zval_files

  !> Why the atomic properties cannot be calculated in system isys
  !> now: empty if they can.
  function run_reason(isys,imethod,selected) result(reason)
    use systems, only: sys, sysc
    use fieldmod, only: type_grid
    use systemmod, only: itype_deloc_wnr, itype_deloc_psink, itype_deloc_sijchk, itype_deloc_fachk
    integer, intent(in) :: isys, imethod
    logical, intent(in) :: selected
    character(len=:), allocatable :: reason

    integer :: k, nsel
    integer, allocatable :: isel(:)
    logical :: isgrid

    reason = ""
    if (.not.sys(isys)%goodfield(sys(isys)%iref)) then
       reason = "The system has no reference field"
       return
    end if
    isgrid = (sys(isys)%f(sys(isys)%iref)%type == type_grid)
    if (.not.method_fits(isys,imethod)) then
       if (isgrid) then
          reason = "The reference field is a grid, and the bisection method is for fields that are not:&
             & choose one of the other methods, which integrate on the grid"
       else
          reason = "The reference field is not a grid: this method integrates on the grid of the&
             & reference field. Choose the Bisection method or one of the Hirshfeld methods"
       end if
       return
    end if
    if (imethod == imethod_bisect) then
       if (selected) then
          call sysc(isys)%highlighted_atom_list(nsel,isel)
          if (nsel == 0) then
             reason = "No atoms are selected in the view"
             return
          end if
       end if
    elseif (isgrid) then
       if (sys(isys)%f(sys(isys)%iref)%grid%partial) then
          reason = "The grid of the reference field does not span the cell of the system"
          return
       end if
    end if
    if (.not.allocated(sys(isys)%propi) .or. sys(isys)%npropi <= 0) then
       reason = "The system has no integrable properties"
       return
    end if
    do k = 1, sys(isys)%npropi
       if (.not.sys(isys)%propi(k)%used) cycle
       if (sys(isys)%propi(k)%itype == itype_deloc_wnr .or. sys(isys)%propi(k)%itype == itype_deloc_psink .or.&
          sys(isys)%propi(k)%itype == itype_deloc_sijchk .or. sys(isys)%propi(k)%itype == itype_deloc_fachk) then
          reason = "The list of properties has delocalization indices, which this window does not&
             & calculate: remove them from the list or use the command-line keywords"
          return
       end if
    end do

  end function run_reason

  !> Without a recipe, set the method of the form of window w to one
  !> that fits the reference field of system isys: if it is not a
  !> grid, bisection, unless the method is one of the Hirshfeld
  !> methods, which integrate it on a mesh; if it is a grid and the
  !> method was bisection, a method on the grid (Yu-Trinkle).
  subroutine method_fit(w,isys)
    class(window), intent(inout) :: w
    integer, intent(in) :: isys

    if (w%ap%irecipe /= irecipe_none) return
    if (method_fits(isys,w%ap%imethod)) return
    if (w%ap%imethod == imethod_bisect) then
       w%ap%imethod = imethod_yt
    else
       w%ap%imethod = imethod_bisect
    end if

  end subroutine method_fit

  !> Whether method imethod of the window integrates the reference
  !> field of system isys on a mesh of points around the atoms: the
  !> Hirshfeld methods, if the reference field is not a grid.
  function method_onmesh(isys,imethod) result(onmesh)
    use systems, only: sys
    use fieldmod, only: type_grid
    integer, intent(in) :: isys, imethod
    logical :: onmesh

    onmesh = (imethod == imethod_hirsh .or. imethod == imethod_hirshi)
    if (onmesh) onmesh = sys(isys)%goodfield(sys(isys)%iref)
    if (onmesh) onmesh = (sys(isys)%f(sys(isys)%iref)%type /= type_grid)

  end function method_onmesh

  !> Whether method imethod of the window can take the reference
  !> field of system isys: one that is a grid, any method but the
  !> bisection; one that is not, the bisection and the methods that
  !> integrate it on a mesh (method_onmesh). True if the system has no
  !> reference field.
  function method_fits(isys,imethod) result(ok)
    use systems, only: sys
    use fieldmod, only: type_grid
    integer, intent(in) :: isys, imethod
    logical :: ok

    ok = .true.
    if (.not.sys(isys)%goodfield(sys(isys)%iref)) return
    if (sys(isys)%f(sys(isys)%iref)%type == type_grid) then
       ok = (imethod /= imethod_bisect)
    else
       ok = (imethod == imethod_bisect) .or. method_onmesh(isys,imethod)
    end if

  end function method_fits

  !> From the populations and the volumes of the atoms of system isys
  !> integrated on a mesh (acc, from hirsh_mesh), the results as the
  !> integration on a grid gives them: the atoms of the cell as the
  !> attractors of bas (already initialized: intgrid_init), and res,
  !> where the volume and the properties that are the reference field
  !> have their integrals; the rest of the integrable properties are
  !> not integrated, with the reason.
  subroutine mesh_results(isys,acc,bas,res)
    use systems, only: sys
    use systemmod, only: itype_v, itype_f, itype_fval, itype_mpoles, itype_hirshfeld_ovpop
    use fieldmod, only: type_wfn
    use types, only: basindat, int_result, out_field
    integer, intent(in) :: isys
    real*8, intent(in) :: acc(:,:)
    type(basindat), intent(inout) :: bas
    type(int_result), allocatable, intent(out) :: res(:)

    integer :: i, k, n, iref
    logical :: hascore

    ! the atoms: the first critical points of the reference field
    iref = sys(isys)%iref
    n = sys(isys)%c%ncel
    bas%nattr = n
    if (allocated(bas%icp)) deallocate(bas%icp)
    if (allocated(bas%xattr)) deallocate(bas%xattr)
    allocate(bas%icp(n),bas%xattr(3,n))
    do i = 1, n
       bas%icp(i) = i
       bas%xattr(:,i) = sys(isys)%f(iref)%cpcel(i)%x
    end do

    ! the mesh has the field with its core electrons, if it has them
    ! (the core of a pseudopotential, or that of a wavefunction file)
    hascore = sys(isys)%f(iref)%usecore
    if (sys(isys)%f(iref)%type == type_wfn) hascore = hascore .or. (sys(isys)%f(iref)%wfn%nedf > 0)

    allocate(res(sys(isys)%npropi))
    do k = 1, sys(isys)%npropi
       if (.not.sys(isys)%propi(k)%used) cycle
       if (sys(isys)%propi(k)%itype == itype_v) then
          res(k)%psum = acc(1:n,2)
       elseif (sys(isys)%propi(k)%itype == itype_mpoles) then
          res(k)%reason = "the mesh does not calculate multipoles"
          cycle
       elseif (sys(isys)%propi(k)%itype == itype_hirshfeld_ovpop) then
          res(k)%reason = "the mesh does not calculate overlap populations"
          cycle
       elseif (sys(isys)%propi_field(k) /= iref) then
          res(k)%reason = "the mesh integrates only the reference field and the volume"
          cycle
       elseif (sys(isys)%propi(k)%itype == itype_f .or.&
          (sys(isys)%propi(k)%itype == itype_fval .and. .not.hascore)) then
          res(k)%psum = acc(1:n,1)
       elseif (sys(isys)%propi(k)%itype == itype_fval) then
          res(k)%reason = "the mesh has the field with its core, not the valence"
          cycle
       else
          res(k)%reason = "the mesh integrates only the reference field and the volume"
          cycle
       end if
       res(k)%done = .true.
       res(k)%outmode = out_field
    end do

  end subroutine mesh_results

  !> The rays of the Gauss-Legendre grid of the bisection method with
  !> ntheta and nphi nodes (nphi of them at the equator and fewer near
  !> the poles: the rule of gauleg_nodes, surface).
  function bisect_gauleg_rays(ntheta,nphi) result(n)
    use tools_math, only: gauleg
    use param, only: pi
    integer, intent(in) :: ntheta, nphi
    integer :: n

    real*8 :: t(max(ntheta,1)), wt(max(ntheta,1))

    n = 0
    if (ntheta < 1 .or. nphi < 1) return
    call gauleg(0d0,pi,t,wt,ntheta)
    n = sum(int(nphi * abs(sin(t(1:ntheta)))) + 1)

  end function bisect_gauleg_rays

  !> The rays of the bisection method in the form of window w, as
  !> integrals_compute (bisect) takes them: the quadrature meth, the
  !> nodes of the Gauss-Legendre grid (ntheta, nphi) or of the Lebedev
  !> quadrature (np); nrays is how many rays every atom has, and label
  !> a text for the name of the method.
  subroutine bisect_quadrature(w,meth,ntheta,nphi,np,nrays,label)
    use global, only: INT_gauleg, INT_lebedev
    use tools_io, only: string
    class(window), intent(in) :: w
    integer, intent(out) :: meth, ntheta, nphi, np, nrays
    character(len=:), allocatable, intent(out) :: label

    ntheta = 0
    nphi = 0
    np = 0
    if (w%ap%bis_gauleg) then
       meth = INT_gauleg
       ntheta = min(max(int(w%ap%bis_ntheta),1),int(bisect_maxnodes))
       nphi = min(max(int(w%ap%bis_nphi),1),int(bisect_maxnodes))
       nrays = bisect_gauleg_rays(ntheta,nphi)
       label = "Gauss-Legendre " // string(ntheta) // "x" // string(nphi)
    else
       meth = INT_lebedev
       np = bisect_nrays(w%ap%bis_irays)
       nrays = np
       label = string(np) // " rays"
    end if

  end subroutine bisect_quadrature

  !> The atoms of a bisection in system isys. With selected, the
  !> atoms selected in its views: rows has them (complete list, in
  !> order) and cplist the atoms of the non-equivalent list that they
  !> are copies of, which are the ones to integrate. Otherwise all the
  !> atoms, and the maxima that are not atoms in the list of critical
  !> points of the reference field: cplist and rows have size zero
  !> (integrals_compute and bisect_expand take that as all of them).
  subroutine bisect_atoms(isys,selected,cplist,rows)
    use systems, only: sys, sysc
    integer, intent(in) :: isys
    logical, intent(in) :: selected
    integer, allocatable, intent(out) :: cplist(:), rows(:)

    integer :: i, n
    integer, allocatable :: iat(:)
    logical, allocatable :: isneq(:)

    if (.not.selected) then
       allocate(cplist(0),rows(0))
       return
    end if
    call sysc(isys)%highlighted_atom_list(n,iat)
    allocate(isneq(sys(isys)%c%nneq))
    isneq = .false.
    do i = 1, n
       isneq(sys(isys)%c%atcel(iat(i))%idx) = .true.
    end do
    rows = iat(1:n)
    cplist = pack((/(i,i=1,sys(isys)%c%nneq)/),isneq)

  end subroutine bisect_atoms

  !> From the results of a bisection in system isys (bas0, res0, from
  !> integrals_compute: one attractor for every critical point of the
  !> non-equivalent list that was integrated), those of the window,
  !> with one attractor for every critical point of the cell: the
  !> ones in rows (complete list of critical points of the reference
  !> field, whose first entries are the atoms of the cell), or all the
  !> copies of those that were integrated if rows has size zero. Each
  !> one has the integrals of the one it is a copy of.
  subroutine bisect_expand(isys,rows,bas0,res0,bas,res)
    use systems, only: sys
    use types, only: basindat, int_result
    integer, intent(in) :: isys
    integer, intent(in) :: rows(:)
    type(basindat), intent(in) :: bas0
    type(int_result), intent(in) :: res0(:)
    type(basindat), intent(out) :: bas
    type(int_result), allocatable, intent(out) :: res(:)

    integer :: i, j, k, n
    integer, allocatable :: imap(:), jrow(:)

    associate(f => sys(isys)%f(sys(isys)%iref))
      ! the attractor of the results for each non-equivalent critical point
      allocate(imap(f%ncp))
      imap = 0
      do n = 1, bas0%nattr
         j = bas0%icp(n)
         if (j >= 1 .and. j <= f%ncpcel) imap(f%cpcel(j)%idx) = n
      end do

      ! the critical points of the cell in the results
      if (size(rows) > 0) then
         jrow = pack(rows,rows >= 1 .and. rows <= f%ncpcel)
      else
         jrow = (/(j,j=1,f%ncpcel)/)
      end if
      jrow = pack(jrow,imap(f%cpcel(jrow)%idx) > 0)

      ! and their integrals
      bas = bas0
      bas%nattr = size(jrow)
      bas%icp = jrow
      if (allocated(bas%xattr)) deallocate(bas%xattr)
      allocate(bas%xattr(3,size(jrow)))
      do i = 1, size(jrow)
         bas%xattr(:,i) = f%cpcel(jrow(i))%x
      end do
      res = res0
      do k = 1, size(res)
         if (allocated(res0(k)%psum)) res(k)%psum = res0(k)%psum(imap(f%cpcel(jrow)%idx))
      end do
    end associate

  end subroutine bisect_expand

  !> The electrons of the neutral atom of species is of system isys in
  !> a property of kind itype (itype_*, systemmod) of field fid, when
  !> nobody set them: the pseudopotential charge (ZPSP) of the field
  !> or, if it has none, of the reference field; and the atomic number
  !> if there is none or the property has the core density added. If
  !> fromzpsp is present, whether it is a pseudopotential charge. If
  !> guess is present, whether it is the atomic number for lack of
  !> anything else, of a density that may have the valence electrons
  !> only: nothing says the field has all the electrons (a core
  !> density added, or a field that is not a grid).
  function zval_default(isys,itype,fid,is,fromzpsp,guess) result(zval)
    use systems, only: sys
    use systemmod, only: itype_f
    use fieldmod, only: type_grid
    use param, only: maxzat
    integer, intent(in) :: isys, itype, fid, is
    logical, intent(out), optional :: fromzpsp
    logical, intent(out), optional :: guess
    real*8 :: zval

    integer :: k, id(2)
    logical :: ok

    if (present(fromzpsp)) fromzpsp = .false.
    if (present(guess)) guess = .false.
    zval = 0d0
    if (sys(isys)%c%spc(is)%z < 1 .or. sys(isys)%c%spc(is)%z > maxzat) return
    zval = real(sys(isys)%c%spc(is)%z,8)

    ! the field value of a field with a core density has all the electrons
    ok = sys(isys)%goodfield(fid)
    if (ok) ok = (itype == itype_f .and. sys(isys)%f(fid)%usecore)
    if (ok) return

    id(1) = fid
    id(2) = sys(isys)%iref
    do k = 1, 2
       if (.not.sys(isys)%goodfield(id(k))) cycle
       if (.not.allocated(sys(isys)%f(id(k))%zpsp)) cycle
       if (is > size(sys(isys)%f(id(k))%zpsp,1)) cycle
       if (sys(isys)%f(id(k))%zpsp(is) <= 0) cycle
       zval = real(sys(isys)%f(id(k))%zpsp(is),8)
       if (present(fromzpsp)) fromzpsp = .true.
       return
    end do

    ! (the atomic number: a field that is not a grid has all the electrons)
    if (present(guess)) then
       guess = .true.
       if (sys(isys)%goodfield(fid)) guess = sys(isys)%goodfield(fid,type=type_grid)
    end if

  end function zval_default

  !> Move to column icol (from zero) of the current row of a table.
  !> True if its cell has to be drawn: it is in view, or the table is
  !> being written (the columns scrolled out of view are written too).
  function cell(icol)
    use utils, only: iw_capturing
    integer, intent(in) :: icol
    logical :: cell

    cell = igTableSetColumnIndex(int(icol,c_int))
    cell = cell .or. iw_capturing

  end function cell

  !> The name of method imethod of the window (imethod_*).
  function method_name(imethod) result(str)
    integer, intent(in) :: imethod
    character(len=:), allocatable :: str

    str = "Unknown"
    if (imethod >= lbound(method_names,1) .and. imethod <= ubound(method_names,1)) &
       str = trim(method_names(imethod))

  end function method_name

  !> The name of the kind of an integrable property (itype_*, systemmod).
  function prop_kind_name(itype) result(str)
    integer, intent(in) :: itype
    character(len=:), allocatable :: str

    str = "Unknown"
    if (itype >= 1 .and. itype <= size(itype_desc)) str = trim(itype_desc(itype))

  end function prop_kind_name

  !> Leave out of the results res of a bisection in system isys the
  !> properties that it does not calculate, which it integrates as
  !> the value of their field (the multipoles and the overlap
  !> populations): they are not done, with the reason.
  subroutine bisect_skip(isys,res)
    use systems, only: sys
    use systemmod, only: itype_mpoles, itype_hirshfeld_ovpop
    use types, only: int_result, out_none
    integer, intent(in) :: isys
    type(int_result), intent(inout) :: res(:)

    integer :: k

    do k = 1, min(size(res),sys(isys)%npropi)
       if (.not.sys(isys)%propi(k)%used) cycle
       if (sys(isys)%propi(k)%itype == itype_mpoles) then
          res(k)%reason = "the bisection does not calculate multipoles"
       elseif (sys(isys)%propi(k)%itype == itype_hirshfeld_ovpop) then
          res(k)%reason = "the bisection does not calculate overlap populations"
       else
          cycle
       end if
       res(k)%done = .false.
       res(k)%outmode = out_none
    end do

  end subroutine bisect_skip

  !> The overlap populations o of a property of system isys between
  !> the regions at x (cryst. coords.), from the results res of its
  !> integration (hirsh_op: the overlap of every pair of atoms of the
  !> cell, for each lattice vector of the second): the pairs with an
  !> overlap that is not negligible, each one once (the pair of two
  !> atoms and that of the second with the first at minus the lattice
  !> vector are the same). The overlaps of res must be allocated,
  !> with all the regions.
  subroutine overlap_pairs(isys,x,res,o)
    use systems, only: sys, atprop_overlap
    use types, only: int_result
    integer, intent(in) :: isys
    real*8, intent(in) :: x(:,:)
    type(int_result), intent(in) :: res
    type(atprop_overlap), intent(inout) :: o

    integer :: i, j, l1, l2, l3, n, nat, ipass
    real*8 :: v

    nat = size(x,2)

    ! count them, then take them
    do ipass = 1, 2
       n = 0
       do i = 1, nat
          do j = i, nat
             do l3 = lbound(res%hirsh_op,5), ubound(res%hirsh_op,5)
                do l2 = lbound(res%hirsh_op,4), ubound(res%hirsh_op,4)
                   do l1 = lbound(res%hirsh_op,3), ubound(res%hirsh_op,3)
                      v = res%hirsh_op(i,j,l1,l2,l3)
                      if (.not.(abs(v) >= overlap_minkeep)) cycle
                      ! (an atom and its copy: one of the two lattice vectors)
                      if (i == j) then
                         if (l1 < 0 .or. (l1 == 0 .and. (l2 < 0 .or. (l2 == 0 .and. l3 < 0)))) cycle
                      end if
                      n = n + 1
                      if (ipass == 1) cycle
                      o%ia(n) = i
                      o%ja(n) = j
                      o%lvec(:,n) = (/l1,l2,l3/)
                      o%dist(n) = sys(isys)%c%distance(x(:,i),x(:,j) + real((/l1,l2,l3/),8))
                      o%ov(n) = v
                   end do
                end do
             end do
          end do
       end do
       if (ipass == 1) allocate(o%ia(n),o%ja(n),o%lvec(3,n),o%dist(n),o%ov(n))
    end do
    o%npair = n

  end subroutine overlap_pairs

  !> An integrated property in the table of results: fixed point with
  !> six decimals, or exponential if it would not show or fit that way.
  function value_str(x) result(str)
    use tools_io, only: string
    real*8, intent(in) :: x
    character(len=:), allocatable :: str

    if (x == 0d0 .or. (abs(x) >= 1d-4 .and. abs(x) < 1d8)) then
       str = string(x,'f',decimal=6)
    else
       str = string(x,'e',decimal=6)
    end if

  end function value_str

  !> Store in r the results of an integration in system isys (bas and
  !> res, from intgrid_compute): the regions and the properties that
  !> were integrated in them, as the table shows them, for the
  !> geometry of the system now. The caller sets the method.
  subroutine store_results(r,isys,bas,res)
    use systems, only: sys, sysc, atprop_results
    use systemmod, only: itype_hirshfeld_ovpop
    use types, only: basindat, int_result, out_field, out_mpoles, out_hirsh_ovpop
    use tools_io, only: string
    type(atprop_results), intent(inout) :: r
    integer, intent(in) :: isys
    type(basindat), intent(in) :: bas
    type(int_result), intent(in) :: res(:)

    integer :: i, k, n, iref, idx, icp, is, nspc, nmp, nov, lmax
    integer, allocatable :: imap(:), imapm(:), imapo(:)
    logical :: ismp, isov

    r = atprop_results()
    iref = sys(isys)%iref
    r%done = .true.
    r%rev = sysc(isys)%rev_geometry
    r%iso_higher = bas%higher
    r%iso_value = bas%isov
    r%fname = string(iref) // ": " // trim(sys(isys)%f(iref)%name)

    ! the attractors
    r%nattr = bas%nattr
    allocate(r%icp(r%nattr),r%iz(r%nattr),r%is(r%nattr),r%name(r%nattr),r%basref(r%nattr))
    r%x = bas%xattr(:,1:r%nattr)
    do i = 1, r%nattr
       icp = bas%icp(i)
       r%icp(i) = 0
       r%iz(i) = 0
       r%is(i) = 0
       r%name(i) = "??"
       if (icp < 1 .or. icp > sys(isys)%f(iref)%ncpcel) cycle
       idx = sys(isys)%f(iref)%cpcel(icp)%idx
       r%icp(i) = icp
       r%name(i) = adjustl(sys(isys)%f(iref)%cp(idx)%name)
       if (sys(isys)%f(iref)%cp(idx)%isnuc) then
          r%is(i) = sys(isys)%c%at(idx)%is
          r%iz(i) = sys(isys)%c%spc(r%is(i))%z
       end if
    end do

    ! the properties that were integrated, and the ones that were not
    n = sys(isys)%npropi
    allocate(imap(n),imapm(n),imapo(n))
    r%nprop = 0
    nmp = 0
    nov = 0
    r%notes = ""
    do k = 1, n
       if (.not.sys(isys)%propi(k)%used) cycle
       ! (the multipoles, if they are all there)
       ismp = (res(k)%done .and. res(k)%outmode == out_mpoles .and. allocated(res(k)%mpole))
       if (ismp) then
          lmax = sys(isys)%propi(k)%lmax
          ismp = (lmax >= 0 .and. size(res(k)%mpole,2) >= r%nattr)
          if (ismp) ismp = (size(res(k)%mpole,1) == (lmax+1)**2)
       end if
       ! (the overlap populations, if they are those of all the regions)
       isov = (res(k)%done .and. res(k)%outmode == out_hirsh_ovpop .and. allocated(res(k)%hirsh_op))
       if (isov) isov = (size(res(k)%hirsh_op,1) >= r%nattr .and. size(res(k)%hirsh_op,2) >= r%nattr)
       if (res(k)%done .and. res(k)%outmode == out_field .and. allocated(res(k)%psum)) then
          r%nprop = r%nprop + 1
          imap(r%nprop) = k
       elseif (ismp) then
          nmp = nmp + 1
          imapm(nmp) = k
       elseif (isov) then
          nov = nov + 1
          imapo(nov) = k
       else
          if (len(r%notes) > 0) r%notes = r%notes // "; "
          r%notes = r%notes // trim(sys(isys)%propi(k)%prop_name) // ": not integrated"
          if (len_trim(res(k)%reason) > 0) then
             r%notes = r%notes // " (" // trim(res(k)%reason) // ")"
          elseif (sys(isys)%propi(k)%itype == itype_hirshfeld_ovpop) then
             r%notes = r%notes // " (only the Hirshfeld methods on a grid calculate overlap populations)"
          end if
       end if
    end do
    nspc = sys(isys)%c%nspc
    allocate(r%pname(r%nprop),r%pitype(r%nprop),r%val(r%nattr,r%nprop))
    allocate(r%zdef(nspc,r%nprop),r%zdefpsp(nspc,r%nprop),r%zdefguess(nspc,r%nprop))
    do k = 1, r%nprop
       r%pname(k) = adjustl(sys(isys)%propi(imap(k))%prop_name)
       r%pitype(k) = sys(isys)%propi(imap(k))%itype
       do is = 1, nspc
          r%zdef(is,k) = zval_default(isys,r%pitype(k),sys(isys)%propi_field(imap(k)),is,r%zdefpsp(is,k),&
             r%zdefguess(is,k))
       end do
       r%val(:,k) = res(imap(k))%psum(1:r%nattr)
    end do
    if (nmp > 0) then
       allocate(r%mp(nmp))
       do k = 1, nmp
          r%mp(k)%name = adjustl(sys(isys)%propi(imapm(k))%prop_name)
          r%mp(k)%lmax = sys(isys)%propi(imapm(k))%lmax
          r%mp(k)%q = res(imapm(k))%mpole(:,1:r%nattr)
       end do
    end if
    if (nov > 0) then
       allocate(r%ov(nov))
       do k = 1, nov
          r%ov(k)%name = adjustl(sys(isys)%propi(imapo(k))%prop_name)
          call overlap_pairs(isys,r%x,res(imapo(k)),r%ov(k))
       end do
    end if

  end subroutine store_results

  !> Whether window iview is a view that shows a system in real space,
  !> with its scene made: the atoms and the regions of the results are
  !> drawn in it.
  function view_real(iview) result(ok)
    use scenes, only: space_real
    integer, intent(in) :: iview
    logical :: ok

    ok = (iview >= 1 .and. iview <= nwin)
    if (ok) ok = win(iview)%isopen .and. win(iview)%type == wintype_view .and. associated(win(iview)%sc)
    if (ok) ok = (win(iview)%sc%isinit /= 0 .and. win(iview)%sc%space == space_real)

  end function view_real

  !> The object of scene sc that draws region i of the results of
  !> system isys: the surface object at the position of the region
  !> (results with surfaces, a bisection; not with nosurf) or the
  !> isosurface object of the field of the region, if it has one (0 =
  !> none). The basins of a bisection have fields only in the scene
  !> files written when they were drawn from them.
  function basin_object(sc,isys,i,nosurf) result(irep)
    use systems, only: sys, sysc, atprop_region_is
    use scenes, only: scene
    use representations, only: reptype_isosurface, reptype_surface
    type(scene), intent(in) :: sc
    integer, intent(in) :: isys, i
    logical, intent(in), optional :: nosurf
    integer :: irep

    integer :: k
    logical :: hasfield, hassurf

    irep = 0
    associate(r => sysc(isys)%atprop%r)
      if (.not.allocated(sc%rep)) return
      hasfield = r%basref(i)%ok(sys(isys))
      hassurf = allocated(r%srf)
      if (present(nosurf)) hassurf = hassurf .and. .not.nosurf
      do k = 1, sc%nrep
         if (.not.sc%rep(k)%isinit .or. sc%rep(k)%owner /= 0) cycle
         if (sc%rep(k)%type == reptype_surface .and. hassurf) then
            if (.not.sc%rep(k)%surf%set) cycle
            if (.not.atprop_region_is(isys,i,sc%rep(k)%surf%x)) cycle
         elseif (sc%rep(k)%type == reptype_isosurface .and. hasfield) then
            if (sc%rep(k)%iso%isexpr) cycle
            if (.not.sc%rep(k)%iso%fref%same(r%basref(i))) cycle
         else
            cycle
         end if
         irep = k
         return
      end do
    end associate

  end function basin_object

  !> Draw region i of the results of system isys in the scene of view
  !> iview: the surface that bounds it, in the color of its atom, at
  !> the copies of the atom that the view draws. The surface of a
  !> basin of a bisection (results with surfaces) is a surface object,
  !> drawn from the rays of the results; otherwise it is the
  !> isosurface at one half of the field of the region, which is one
  !> inside it and zero outside (atprop_basin_fields makes it),
  !> anchored to the atom. The object is made if the scene has none
  !> for the region; an object that is hidden is shown. errmsg is not
  !> empty if it could not be drawn: no field, or a surface that
  !> cannot be made into a mesh.
  subroutine basin_show(isys,iview,i,errmsg)
    use systems, only: sys, sysc, atprop_region_mesh
    use representations, only: reptype_isosurface, repflavor_isosurface, reptype_surface, repflavor_surface,&
       atprop_region_rgb, surf_alpha_def
    integer, intent(in) :: isys, iview, i
    character(len=:), allocatable, intent(out) :: errmsg

    integer :: irep
    logical :: insurf
    real*8, allocatable :: xv(:,:), xn(:,:)
    integer, allocatable :: idx(:,:)

    errmsg = ""
    associate(r => sysc(isys)%atprop%r, sc => win(iview)%sc)
      insurf = allocated(r%srf)
      ! the object is there
      irep = basin_object(sc,isys,i)
      if (irep > 0) then
         sc%rep(irep)%shown = .true.
         sc%forcebuildlists = .true.
         return
      end if

      ! the surface (the object would draw nothing and not say why),
      ! or the field
      if (insurf) then
         call atprop_region_mesh(isys,i,xv,xn,idx,errmsg)
         if (len(errmsg) > 0) return
      elseif (.not.r%basref(i)%ok(sys(isys))) then
         errmsg = "The field of " // atprop_basin_name(isys,i) // " is not there"
         return
      end if

      ! the object
      if (insurf) then
         call sc%add_representation(reptype_surface,repflavor_surface,id=irep)
      else
         call sc%add_representation(reptype_isosurface,repflavor_isosurface,id=irep)
      end if
      if (irep <= 0) then
         errmsg = atprop_basin_name(isys,i) // " could not be added to the view"
         return
      end if
      if (insurf) then
         call sc%rep(irep)%surface_set_region(i)
      else
         sc%rep(irep)%name = atprop_basin_name(isys,i)
         call sc%rep(irep)%iso%set_field(isys,r%basref(i)%id,value=.true.)
         sc%rep(irep)%iso%anchored = .true.
         sc%rep(irep)%iso%xanchor = r%x(:,i)
         if (sc%rep(irep)%iso%niso < 1) call sc%rep(irep)%iso%add_iso()
         sc%rep(irep)%iso%slot(1)%isoval = 0.5d0
         sc%rep(irep)%iso%slot(1)%shown = .true.
         sc%rep(irep)%iso%slot(1)%alpha = real(surf_alpha_def,c_float)
         sc%rep(irep)%iso%slot(1)%rgb = atprop_region_rgb(isys,i)
         sc%rep(irep)%iso%slot(1)%built = .false.
      end if
      sc%rep(irep)%shown = .true.
      sc%forcebuildlists = .true.
    end associate

  end subroutine basin_show

  !> Remove the objects that draw region i of the results of system
  !> isys from the scene of view iview; the field of the region, if
  !> it is drawn from one, stays (the object can come back: an undo,
  !> or the check box of the region). With iview = 0, the field of
  !> the region is dropped: the isosurface objects that draw it are
  !> removed from every scene of the system and the field is unloaded
  !> (a new calculation; the surface objects stay for
  !> basin_surfaces_update, after the new results are stored).
  subroutine basin_hide(isys,i,iview)
    use systems, only: sys, sysc
    use scenes, only: scene
    integer, intent(in) :: isys, i, iview

    integer :: k
    type(scene), pointer :: scp

    associate(r => sysc(isys)%atprop%r)
      if (iview > 0) then
         call remove_from(win(iview)%sc)
         return
      end if
      do k = 0, nwin
         scp => system_scene(isys,k)
         if (associated(scp)) call remove_from(scp)
      end do
      if (r%basref(i)%ok(sys(isys))) call sys(isys)%unload_field(r%basref(i)%id)
      r%basref(i) = field_ref()
    end associate

  contains
    !> Remove the objects of the region from scene sc.
    subroutine remove_from(sc)
      type(scene), intent(inout) :: sc
      integer :: irep

      do
         irep = basin_object(sc,isys,i,nosurf=(iview == 0))
         if (irep == 0) exit
         call sc%rep(irep)%end()
         sc%forcebuildlists = .true.
      end do

    end subroutine remove_from

  end subroutine basin_hide

  !> The scenes that draw system isys in real space, for k = 0 to
  !> nwin: the scene of the system (k = 0), which no view may show,
  !> and the scene of window k if it is an alternate view of the
  !> system, which has its own. Not associated for any other k.
  function system_scene(isys,k) result(sc)
    use systems, only: sysc
    use scenes, only: scene
    integer, intent(in) :: isys, k
    type(scene), pointer :: sc

    sc => null()
    if (k == 0) then
       sc => sysc(isys)%sc
    elseif (k >= 1 .and. k <= nwin) then
       if (.not.win(k)%isopen .or. win(k)%type /= wintype_view) return
       if (.not.associated(win(k)%sc)) return
       if (win(k)%sc%id /= isys .or. associated(win(k)%sc,sysc(isys)%sc)) return
       sc => win(k)%sc
    end if

  end function system_scene

  !> The surface objects, in the scenes of system isys, that have the
  !> name of the region of its results at their position (the user
  !> gave them no other): their unique identifiers. Run before the
  !> results are replaced, for basin_surfaces_update to give them the
  !> names of the new ones.
  subroutine basin_surfaces_autonamed(isys,uids)
    use systems, only: sysc, atprop_region_is
    use scenes, only: scene
    use representations, only: reptype_surface
    integer, intent(in) :: isys
    integer*8, allocatable, intent(out) :: uids(:)

    integer :: k, irep, i
    type(scene), pointer :: sc

    allocate(uids(0))
    do k = 0, nwin
       sc => system_scene(isys,k)
       if (.not.associated(sc)) cycle
       if (.not.allocated(sc%rep)) cycle
       do irep = 1, sc%nrep
          if (.not.sc%rep(irep)%isinit .or. sc%rep(irep)%owner /= 0) cycle
          if (sc%rep(irep)%type /= reptype_surface) cycle
          if (.not.sc%rep(irep)%surf%set .or. .not.allocated(sc%rep(irep)%name)) cycle
          do i = 1, sysc(isys)%atprop%r%nattr
             if (.not.atprop_region_is(isys,i,sc%rep(irep)%surf%x)) cycle
             if (sc%rep(irep)%name == atprop_basin_name(isys,i)) uids = (/uids,sc%rep(irep)%uid/)
             exit
          end do
       end do
    end do

  end subroutine basin_surfaces_autonamed

  !> The surface objects of the scenes of system isys after its
  !> results were replaced (a new calculation). Those that the new
  !> results give nothing to draw are removed: the ones at a position
  !> that is not of a region with a surface that can be drawn (the
  !> results are not of a bisection, or the basin was not integrated
  !> or has too few rays). The others stay as they are, and draw the
  !> surfaces of the results from now on; those in autonamed
  !> (basin_surfaces_autonamed) take the name of their region in the
  !> new results, which may number them otherwise. An object that has
  !> no region yet stays.
  subroutine basin_surfaces_update(isys,autonamed)
    use systems, only: atprop_region_at, atprop_region_mesh
    use scenes, only: scene
    use representations, only: reptype_surface
    integer, intent(in) :: isys
    integer*8, intent(in) :: autonamed(:)

    integer :: k, irep, ireg
    type(scene), pointer :: sc
    real*8, allocatable :: xv(:,:), xn(:,:)
    integer, allocatable :: idx(:,:)
    character(len=:), allocatable :: errmsg

    do k = 0, nwin
       sc => system_scene(isys,k)
       if (.not.associated(sc)) cycle
       if (.not.allocated(sc%rep)) cycle
       do irep = 1, sc%nrep
          if (.not.sc%rep(irep)%isinit .or. sc%rep(irep)%owner /= 0) cycle
          if (sc%rep(irep)%type /= reptype_surface) cycle
          if (.not.sc%rep(irep)%surf%set) cycle
          ireg = atprop_region_at(isys,sc%rep(irep)%surf%x)
          errmsg = ""
          if (ireg > 0) call atprop_region_mesh(isys,ireg,xv,xn,idx,errmsg)
          if (ireg == 0 .or. len(errmsg) > 0) then
             call sc%rep(irep)%end()
             sc%forcebuildlists = .true.
          elseif (any(autonamed == sc%rep(irep)%uid)) then
             sc%rep(irep)%name = atprop_basin_name(isys,ireg)
          end if
       end do
    end do

  end subroutine basin_surfaces_update

  !> Apply what the user asked for in the results of the atomic
  !> properties window w about the regions of system isys drawn in
  !> view iview: show (on) or hide region irow, if positive; show
  !> (iall = 1) or hide (-1) all of them. The basins of a bisection
  !> are drawn from their surfaces and the regions of the other
  !> methods from a field made for each. A region that has nothing to
  !> draw (no surface, in a bisection; no points of the grid: the
  !> basin of an atom that is not a maximum of the reference field)
  !> is not drawn: with all of them, the window says how many. What
  !> could not be done is the message of the window.
  subroutine basins_apply(w,isys,iview,irow,on,iall)
    use systems, only: sys, sysc, atprop_mesh_regions
    use tools_io, only: string, lower
    type(window), intent(inout), target :: w
    integer, intent(in) :: isys, iview, irow, iall
    logical, intent(in) :: on

    integer :: i, nempty
    logical :: insurf
    logical, allocatable :: candraw(:)
    integer, allocatable :: imesh(:), list(:)
    character(len=:), allocatable :: errmsg, errshow, what, nothing

    if (.not.view_real(iview)) return
    w%errmsg = ""
    w%okmsg = ""
    errmsg = ""
    associate(r => sysc(isys)%atprop%r)
      what = lower(atprop_region_word(isys)) // "s"
      insurf = allocated(r%srf)
      nothing = "points of the grid"
      if (insurf) nothing = "surface"

      if (iall > 0 .or. (irow >= 1 .and. irow <= r%nattr .and. on)) then
         ! the regions that can be drawn: those with a surface, or
         ! with a field (made now for those asked for that can have one)
         allocate(candraw(r%nattr))
         candraw = .false.
         if (insurf) then
            call atprop_mesh_regions(isys,imesh)
            candraw(imesh) = .true.
         else
            if (iall > 0) then
               list = (/(i,i=1,r%nattr)/)
            else
               list = (/irow/)
            end if
            call atprop_basin_fields(isys,list,errmsg)
            do i = 1, r%nattr
               candraw(i) = r%basref(i)%ok(sys(isys))
            end do
         end if
      end if

      if (iall > 0) then
         ! (what could not be drawn is said once: the first of them)
         do i = 1, r%nattr
            if (.not.candraw(i)) cycle
            call basin_show(isys,iview,i,errshow)
            if (len(errshow) > 0 .and. len(errmsg) == 0) errmsg = errshow
         end do
         nempty = count(.not.candraw)
         if (nempty > 0 .and. len(errmsg) == 0) &
            w%okmsg = string(nempty) // " of the " // what // " have no " // nothing // ": not drawn"
         call win(iview)%sc%undo_note("Show all " // what)
      elseif (iall < 0) then
         do i = 1, r%nattr
            call basin_hide(isys,i,iview)
         end do
         call win(iview)%sc%undo_note("Hide all " // what)
      elseif (irow >= 1 .and. irow <= r%nattr) then
         if (on) then
            if (len(errmsg) == 0 .and. .not.candraw(irow)) errmsg = atprop_basin_name(isys,irow) // " has no " // nothing
            if (len(errmsg) == 0) call basin_show(isys,iview,irow,errmsg)
            call win(iview)%sc%undo_note("Show " // atprop_basin_name(isys,irow))
         else
            call basin_hide(isys,irow,iview)
            call win(iview)%sc%undo_note("Hide " // atprop_basin_name(isys,irow))
         end if
      end if
    end associate
    w%errmsg = errmsg

  end subroutine basins_apply

end submodule atprop
