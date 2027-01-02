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


! Routines for the compare structures window (the COMPARE and COMPAREVC keywords).
submodule (windows) compare
  use interfaces_cimgui
  use crystalmod, only: xrpd_vcmode_sp, icompare_gpwdf, icompare_powder, icompare_rdf, icompare_sorted,&
     icompare_umeyama, icompare_ullmann, icompare_amd, icompare_emd, compare_emd_maxpeaks
  implicit none

  !xx! private procedures
  ! function method_requested(cs,ismol) result(imethod)
  ! function result_method(cs) result(imethod)
  ! function method_name(imethod) result(str)
  ! function method_short(imethod) result(str)
  ! function result_quantity(cs,long) result(str)
  ! function result_value(cs,imethod,x) result(str)
  ! function method_isrms(imethod) result(isrms)
  ! function quantity_name(imethod) result(str)
  ! function value_string(imethod,x) result(str)
  ! function system_label(cs,i) result(str)
  ! function system_id(cs,i) result(str)
  ! subroutine pair_curves(cs)
  ! subroutine pair_axes(imethod,xlabel,ylabel,legendloc)
  ! subroutine pair_update(w)
  ! function pair_slow(cs) result(slow)
  ! function overlay_state(cs) result(iov)
  ! function xtal_pair(cs) result(ok)
  ! function xtal_atoms_shown(cs) result(shown)
  ! subroutine xtal_update(w)
  ! subroutine pair_crystals(cs)
  ! subroutine pair_clear(cs)
  ! subroutine pair_molecules(cs)
  ! subroutine pair_new_system(w)
  ! subroutine add_new_system(w,seed,line,id)
  ! subroutine view_system(sref)
  ! subroutine vc_result(w,ttshown)
  ! subroutine vc_new_system(w)
  ! subroutine vc_plot_pattern(w)
  ! function value_nomatch(imethod,x) result(nomatch)
  ! subroutine heat_map(w,hgt,isrms,ttshown,forprint)
  ! function result_view(cs) result(iview)
  ! function threshold_kind(imethod) result(ikind)
  ! function threshold_unit(ikind) result(str)
  ! subroutine groups_update(cs)
  ! subroutine groups_header(w,ttshown)
  ! subroutine groups_table(w,sz,isrms,doscroll,ttshown)
  ! subroutine ref_update(cs)
  ! subroutine ref_table(w,sz,isrms,doscroll,ttshown)
  ! subroutine cost_estimate(cs,imethod,ismol,idx,npat,lambda,th2end,npair,isunique,isvcpair,tmodel,msg,tip)
  ! subroutine export_plot(w)
  ! subroutine sel_update(cs,usesel,patonly)
  ! subroutine sel_table(w,itab,idx,ismol,width,disabled,ttshown,ipw,ipat)
  ! subroutine pat_owner(cs,uid)
  ! subroutine pat_update(cs,withpat,ipw,ipat)
  ! subroutine pat_choose(cs,ipw,ipat,imode)
  ! subroutine pat_take(cs,ipw,ipat,take)
  ! subroutine pat_radiation(cs,ipw,ipat,lambda,th2,lamfixed,errmsg)
  ! subroutine radiation_options(cs,haspat,cmp)
  ! function pair_ordered(cs,i,j) result(pair)
  ! function pair_shown(cs,i,j,isrms) result(shown)
  ! subroutine pair_cell(cs,i,j,ka,kb)
  ! subroutine pair_choose(w,i,j,isrms)
  ! function ref_isfirst(cs) result(isfirst)

  ! the methods offered for crystals and for molecules, in the order
  ! of their combos
  ! (the variable-cell comparison is not a method of the comparison
  ! kernel but icompare_gpwdf with a search for the cell of one of the
  ! two crystals that matches the other best: for every pair, by the
  ! kernel (struct_comparison%vcmode), or for two crystals and with
  ! the cell that is found as part of the result, by the window
  ! (one crystal in each table: compare_state%isvc, gaussian_compare))
  integer, parameter :: icompare_vc = -1
  integer, parameter :: met_crys(0:5) = (/icompare_gpwdf,icompare_vc,icompare_powder,icompare_rdf,&
     icompare_amd,icompare_emd/)
  integer, parameter :: met_mol(0:3) = (/icompare_ullmann,icompare_umeyama,icompare_sorted,&
     icompare_rdf/)

  ! what the results are (compare_state%op), from the systems chosen in
  ! the two tables
  integer, parameter :: iop_all = 0 ! the differences between pairs of structures, as a matrix
  integer, parameter :: iop_one = 1 ! the differences between one structure (the reference) and the others
  integer, parameter :: iop_unique = 2 ! the structures that are unique and their repeats, as COMPARE REDUCE

  ! the plots that can be saved as an image (compare_state%pngplot, the
  ! second index of plotsize and plotlims)
  integer, parameter :: iplot_heat = 1 ! the heat map
  integer, parameter :: iplot_pair = 2 ! the plot of the pair section

  ! the time of a comparison (cost_estimate): seconds of one thread
  ! for each structure (cost_s_*) and for each pair (cost_p_*) per unit
  ! of size, measured in a debug build. The size is nrefl*atoms (peak
  ! lists), nrefl (profiles), atoms**2/volume*rend**3 or atoms**2 (RDF),
  ! atoms (AMD) for a structure; nrefl**1.5 (GPWDF and each cell of
  ! the variable-cell searches), nrefl**3 (EMD), atoms**3 (Umeyama),
  ! sequences*atoms**2 (Ullmann) for a pair. nrefl is the volume of
  ! the cell over the cube of the smallest interplanar distance. The
  ! estimate is shown from cost_warn seconds on
  real*8, parameter :: cost_s_peaks = 3.5d-6
  real*8, parameter :: cost_s_profile = 1.2d-3
  real*8, parameter :: cost_s_rdf = 9.5d-4
  real*8, parameter :: cost_s_rdfmol = 2.1d-4
  real*8, parameter :: cost_s_rdfmol0 = 455d0 ! (the part of a molecule that does not grow with it, in atoms**2)
  real*8, parameter :: cost_s_amd = 1.6d-4
  real*8, parameter :: cost_p_gpwdf = 8.3d-7
  real*8, parameter :: cost_p_profile = 1.5d-4 ! (powder and RDF: about constant)
  real*8, parameter :: cost_p_dot = 2d-6 ! (AMD and same atom order: about constant)
  real*8, parameter :: cost_p_emd = 2.5d-8
  real*8, parameter :: cost_emd_peakfac = 1.47d0 ! emd: distinct peaks = this * nrefl / symmetry operations
  real*8, parameter :: cost_s_umeyama = 7d-9 ! (eigenvectors, once per molecule)
  real*8, parameter :: cost_p_umeyama = 2.2d-9
  real*8, parameter :: cost_p_ullmann = 2.5d-7
  real*8, parameter :: cost_p_vc = 8d-7
  real*8, parameter :: cost_vc_neval(0:2) = (/5d3,1d4,5d1/) ! cells tried by each search (quick, safe, local)
  real*8, parameter :: cost_molblock = 32d0 ! pairs of molecules: at most this many in parallel (molblock in the kernel)
  real*8, parameter :: pair_job_time = 0.3d0 ! matching a pair of molecules that took longer (s) is a job that can be cancelled

  ! the blocking jobs of the window (pending_kind)
  integer, parameter :: cmpjob_compare = 1 ! compare the systems (Calculate)
  integer, parameter :: cmpjob_pair = 2 ! match the atoms of the pair of molecules chosen
  integer, parameter :: cmpjob_xtal = 3 ! match the pair of crystals chosen, for the overlay
  integer, parameter :: xtal_job_atoms = 32 ! with more atoms in a cell, matching two crystals is a job that can be cancelled
  real*8, parameter :: xtal_pairtol_fac = 2d0 ! a guest atom of another image of a host atom: at most this times the largest distance
  real*8, parameter :: xtal_pairtol_add = 0.2d0 ! ...plus this (bohr) from where its pair moves
  real*8, parameter :: xtal_vcslack = 1.2d0 ! lattice tolerances for a variable-cell result: this times the limits of the search
  real*8, parameter :: cost_pareff = 0.6d0 ! pairs in parallel (VC, molecules): fraction of the threads that counts
  integer, parameter :: cost_nsample = 50 ! structures the sizes are taken from
  integer, parameter :: cost_maxatoms = 20000 ! or fewer, once they have this many atoms in all
  real*8, parameter :: cost_warn = 30d0
  real*8, parameter :: cost_mincal = 1d0 ! shortest comparison that corrects the estimates (s)

  ! measured over estimated time of the last comparison made with each
  ! method in this session (icompare_vc to the last icompare_*): it
  ! corrects the estimates that follow
  real*8 :: cost_scale(-1:8) = 1d0

  ! the threshold for repeated structures, for each kind of difference
  ! (threshold_kind): speed of its field, largest value and decimals
  real*8, parameter :: reps_speed(3) = (/1d-3,5d-3,5d-3/)
  real*8, parameter :: reps_top(3) = (/1d0,100d0,180d0/)
  integer, parameter :: reps_decimal(3) = (/6,4,4/)

  ! what the result section shows
  ! (result_view; compare_state%resview is one of the first two)
  integer, parameter :: iview_table = 0 ! the differences in a table
  integer, parameter :: iview_heat = 1 ! the differences in a heat map
  integer, parameter :: iview_groups = 2 ! the unique and the repeated structures
  integer, parameter :: iview_ref = 3 ! the differences from one structure, sorted

  ! most structures in the table of differences: it has one column
  ! per structure plus one, and an imgui table has 64 at most. With
  ! more than compare_maxtable_def structures, the heat map is what
  ! a new comparison shows
  integer, parameter :: compare_maxtable = 63
  integer, parameter :: compare_maxtable_def = 15

  ! rows of the table of differences while the plot of a pair shares
  ! the window with it, and lines of the smallest plot; lines of the
  ! heat map with the plot, and of the smallest heat map without it
  integer, parameter :: compare_rows_withplot = 7
  integer, parameter :: compare_plot_minlines = 7
  integer, parameter :: compare_heat_withplot = 10
  integer, parameter :: compare_heat_minlines = 12

  ! the second molecule of a pair drawn on the first one in the view
  ! (a guest of the first): size of its atoms relative to those of its
  ! own view, their opacity, the size of its bonds likewise, and how
  ! much of the color of the second structure of a pair is mixed with
  ! its own colors
  real*8, parameter :: ghost_atomscale = 1.15d0
  real(c_float), parameter :: ghost_alpha = 0.4_c_float
  real*8, parameter :: ghost_bondscale = 0.8d0
  real(c_float), parameter :: ghost_mix = 0.5_c_float
  ! whether it can be drawn (overlay_state): yes, or one of the two
  ! systems was closed, or changed after the comparison
  integer, parameter :: ioverlay_ok = 0
  integer, parameter :: ioverlay_closed = 1
  integer, parameter :: ioverlay_changed = 2

  ! colors of the two structures in the plot of a pair, and of the
  ! deformed crystal in its original cell (variable cell)
  real(c_float), parameter :: pair_rgb(3,3) = reshape((/&
     0.95_c_float,0.35_c_float,0.20_c_float,&
     0.20_c_float,0.55_c_float,0.95_c_float,&
     0.60_c_float,0.60_c_float,0.60_c_float/),(/3,3/))
  ! (the measured profile of a pattern has the color of the pattern,
  ! mixed with this much of the last one)
  real(c_float), parameter :: profile_grey = 0.55_c_float

contains

  !> Draw the compare structures window: every system chosen in the
  !> Compare table is compared with every system chosen in the Against
  !> table, as COMPARE does. The result is the differences from one
  !> structure (one against several, sorted), or the matrix of
  !> differences, as a table or as a heat map. Or the structures of
  !> the Compare table that are unique and those that repeat them.
  !> The Pair section shows what was compared for the pair chosen
  !> there: a plot of the two functions or, for the rms of the atomic
  !> positions, the atoms of the two molecules, with the second
  !> molecule moved onto the first in the view. Two crystals with the
  !> variable-cell method: the cell of the Compare crystal that
  !> matches the Against crystal best. With the methods that compare
  !> lists of diffraction peaks (GPWDF, variable cell), the Against
  !> table also has the patterns that the powder diffraction window
  !> read from files: the crystals are compared with their peaks.
  module subroutine draw_compare(w)
    use systems, only: sys, sysc, sys_init, ok_system
    use gui_main, only: g
    use crystalmod, only: crystal, gaussian_compare_available, xrpd_max_elong_def_quick,&
       xrpd_max_ang_def_quick, xrpd_max_elong_def_safe, xrpd_max_ang_def_safe
    use utils, only: iw_text, iw_button, iw_tooltip, iw_dragfloat_real8, iw_close_event,&
       iw_setpos_bottomright, iw_table_column, iw_table_headers_row, iw_calcheight,&
       iw_separatortext, iw_cell_right, iw_combo_simple, iw_checkbox, iw_capturing,&
       iw_separatortext_height, iw_plot_curves, iw_highlight_selectable
    use tools_io, only: string
    class(window), intent(inout), target :: w

    integer, parameter :: itable_matrix = 1 ! the tables, for table_write_*
    integer, parameter :: itable_atoms = 2

    logical :: doquit, ldum, ismol, okcalc, ok, haspair, isrms, withbox, doscroll, oknew
    logical :: isvc, ch, hasnew, isheat, isgroups, isref, usesel, isunique, isvcpair, ina, inb, hasplot, hasvalue, dlgopen
    logical :: isxtal, showatoms
    logical, allocatable :: ua(:), ub(:)
    logical(c_bool) :: issel
    integer :: i, j, k, n, ns, nok, nloading, nhidden, nmol, ncrys, nbot, nlin, iwrite, imethod, isys, iview
    integer :: iguest, iov
    integer :: ikind, nchar, nbutton, nmolsel, ncryssel, na, nb, nab, nu, nrow, ncol, ir, jc, krow
    integer :: ipw, npat
    logical :: withpat, lamfixed
    integer, allocatable :: idx(:), iu(:), ipat(:)
    integer(c_int) :: tflags, legendloc
    real(c_float) :: hmin, hbelow, wtab
    real*8 :: tcost, npair, lam, th2(2)
    type(ImVec2) :: sz0, szero
    type(c_ptr) :: clipper
    type(ImGuiListClipper), pointer :: clipper_f
    character(len=:), allocatable :: whynew
    character(len=:), allocatable :: reason, tips, xlabel, ylabel, hint, costmsg, costtip, skind, raderr
    character(len=:,kind=c_char), allocatable, target :: str1

    logical, save :: ttshown = .false. ! tooltip flag

    doquit = .false.

    ! the systems in the tree that are loaded. The members of a
    ! collapsed group stay unloaded until the user expands the group
    ! in the tree
    call tree_system_list(idx,.false.)
    nok = 0
    nloading = 0
    nhidden = 0
    nmol = 0
    nmolsel = 0
    ncryssel = 0
    do i = 1, size(idx,1)
       if (.not.ok_system(idx(i),sys_init)) then
          if (sysc(idx(i))%hidden) then
             nhidden = nhidden + 1
          else
             nloading = nloading + 1
          end if
          cycle
       end if
       nok = nok + 1
       idx(nok) = idx(i)
       if (sys(idx(nok))%c%ismolecule) nmol = nmol + 1
       if (sysc(idx(nok))%tselected) then
          if (sys(idx(nok))%c%ismolecule) then
             nmolsel = nmolsel + 1
          else
             ncryssel = ncryssel + 1
          end if
       end if
    end do
    ncrys = nok - nmol

    ! the systems that are listed: the crystals or the molecules, the
    ! most numerous of the two (among those selected in the tree, if
    ! they are several) until the user chooses
    if (w%cs%kindauto) then
       w%cs%kind = 0
       if (nmolsel + ncryssel > 1) then
          if (nmolsel > ncryssel) w%cs%kind = 1
       else
          if (nmol > ncrys) w%cs%kind = 1
       end if
    end if
    ismol = (w%cs%kind == 1)
    ! (the tables follow the selection of the tree if it has more than
    ! one of the systems that are listed)
    usesel = (merge(nmolsel,ncryssel,ismol) > 1)
    n = 0
    do i = 1, nok
       if (sys(idx(i))%c%ismolecule .eqv. ismol) then
          n = n + 1
          idx(n) = idx(i)
       end if
    end do
    imethod = method_requested(w%cs,ismol)

    ! the patterns of the powder diffraction window chosen in the
    ! Against table, which lists them for the methods that compare
    ! lists of peaks
    isunique = w%cs%unique
    withpat = .not.ismol .and. (imethod == icompare_gpwdf .or. imethod == icompare_vc)
    call pat_update(w%cs,withpat,ipw,ipat)
    npat = 0
    if (ipw > 0 .and. .not.isunique) npat = size(w%cs%selpat,1)
    ! the systems chosen in the two tables, and those of either: the
    ! structures that are compared (unique structures: the Compare
    ! table only)
    call sel_update(w%cs,usesel,npat > 0)
    na = 0
    nb = 0
    nab = 0
    nu = 0
    allocate(iu(n),ua(n),ub(n))
    do i = 1, n
       ina = w%cs%sel(1,idx(i))
       inb = w%cs%sel(2,idx(i)) .and. .not.isunique
       if (ina) na = na + 1
       if (inb) nb = nb + 1
       if (ina .and. inb) nab = nab + 1
       if (ina .or. inb) then
          nu = nu + 1
          iu(nu) = idx(i)
          ua(nu) = ina
          ub(nu) = inb
       end if
    end do
    ! (a pattern is one more structure of the Against table)
    nb = nb + npat
    ! (the pairs: one structure of each table, each pair once and no
    ! structure with itself)
    if (isunique) then
       npair = 0.5d0 * real(na,8) * real(na-1,8)
    else
       npair = real(na,8) * real(nb,8) - real(nab,8) - 0.5d0 * real(nab,8) * real(nab-1,8)
    end if
    ! (two crystals, or a crystal and a pattern, with the variable-cell
    ! method: the search for the cell is part of the result)
    isvcpair = (imethod == icompare_vc .and. .not.isunique .and. nu + npat == 2)

    ! whether the comparison can be run and, if not, the reason
    okcalc = (npair >= 1d0)
    reason = ""
    skind = "crystals"
    if (ismol) skind = "molecules"
    if (isunique .and. na < 2) then
       reason = "Select at least two " // skind // " in the Compare table"
    elseif (na == 0) then
       reason = "Select the " // skind // " to compare in the Compare table"
    elseif (.not.isunique .and. nb == 0) then
       reason = "Select the " // skind // " to compare them with in the Against table"
    elseif (.not.okcalc) then
       reason = "Select two different " // skind // " to compare"
    elseif (imethod == icompare_vc .and. .not.gaussian_compare_available()) then
       okcalc = .false.
       reason = "The variable-cell comparison needs critic2 built with NLOPT"
    end if

    ! the wavelength and the 2*theta range of the comparison: those of
    ! the form or, with patterns, what they make of them
    lam = w%cs%lambda
    th2 = w%cs%th2
    lamfixed = .false.
    if (npat > 0) then
       call pat_radiation(w%cs,ipw,ipat,lam,th2,lamfixed,raderr)
       if (len_trim(raderr) > 0 .and. okcalc) then
          okcalc = .false.
          reason = raderr
       end if
    end if

    ! a file dialog for the image of a plot is open (the two plots share
    ! it: it keeps the name and the size of the first)
    dlgopen = .false.
    do i = 1, nwin
       if (win(i)%isopen .and. win(i)%type == wintype_dialog) then
          if (win(i)%purpose == wpurp_dialog_savemapfile .and. win(i)%parent() == w%id) dlgopen = .true.
       end if
    end do

    ! the systems
    call iw_separatortext("Systems (" // string(n) // ")",w%cs%secsys)
    if (w%cs%secsys%open) then
       call iw_text("Compare",alignframe=.true.)
       str1 = "Crystals" // c_null_char // "Molecules" // c_null_char
       call iw_combo_simple("##comparekind",str1,w%cs%kind,sameline=.true.,changed=ch)
       if (ch) w%cs%kindauto = .false.
       call iw_tooltip("List and compare the crystals or molecules of the tree",ttshown)
       ldum = iw_checkbox("Unique structures##compareunique",w%cs%unique,labelleft=.true.,gap=.true.)
       call iw_tooltip("Find the structures in the Compare table that are unique and those that are&
          & repeated",ttshown)
       ! (measured patterns, through the powder diffraction window)
       if (iw_button("Add Pattern...##compareaddpat",sameline=.true.,disabled=powder_dialog_open())) &
          call powder_ask_patterns()
       call iw_tooltip("Read measured diffraction patterns from files, to compare the crystals with&
          & them. They are added to the Powder Diffraction window, and the lists of peaks are chosen&
          & in the Against table; a profile has to be fitted in that window before it is compared",&
          ttshown,&
          why="a file dialog of the Powder Diffraction window is open")

       ! the two tables, side by side: every system chosen in the first
       ! is compared with every system chosen in the second
       call igGetContentRegionAvail(sz0)
       wtab = 0.5_c_float * (sz0%x - g%Style%ItemSpacing%x)
       call sel_table(w,1,idx(1:n),ismol,wtab,.false.,ttshown,0,ipat(1:0))
       call igSameLine(0._c_float,-1._c_float)
       call sel_table(w,2,idx(1:n),ismol,wtab,isunique,ttshown,ipw,ipat)

       ! the systems left out
       if (ismol .and. ncrys == 1) then
          call iw_text("1 crystal is left out")
       elseif (ismol .and. ncrys > 1) then
          call iw_text(string(ncrys) // " crystals are left out")
       elseif (.not.ismol .and. nmol == 1) then
          call iw_text("1 molecule is left out")
       elseif (.not.ismol .and. nmol > 1) then
          call iw_text(string(nmol) // " molecules are left out")
       end if
       if (nloading > 0) &
          call iw_text(string(nloading) // " more systems are still loading",danger=.true.,wrap=.true.)
       if (nhidden > 0) &
          call iw_text(string(nhidden) // " systems in collapsed groups are skipped: expand the&
          & groups in the tree to load them",danger=.true.,wrap=.true.)
    end if

    ! the method and its settings
    call iw_separatortext("Method",w%cs%secmethod,hasmore=.true.)
    if (w%cs%secmethod%open) then
       call iw_text("Method",alignframe=.true.)
       if (ismol) then
          str1 = ""
          do i = 0, ubound(met_mol,1)
             str1 = str1 // method_name(met_mol(i)) // c_null_char
          end do
          call iw_combo_simple("##comparemetmol",str1,w%cs%imol,sameline=.true.,&
             tooltips="Find the sequence of atoms of one molecule that matches the other using the&
             & bond connectivity, and report the RMS of the atomic positions after applying the&
             & best rotation. Reliable, but it can be slow in large or very symmetric&
             & molecules" // c_null_char //&
             "Find the sequence of atoms with Umeyama's weighted graph matching and report the RMS&
             & of the atomic positions after applying the best rotation. Fast but only&
             & approximate" // c_null_char //&
             "The atoms are in the same order in all the molecules: report the RMS of the atomic&
             & positions after applying the best rotation" // c_null_char //&
             "Compare the radial distribution functions of the molecules. The difference is zero&
             & for equal molecules and one at most" // c_null_char,ttshown=ttshown)
       else
          str1 = ""
          do i = 0, ubound(met_crys,1)
             str1 = str1 // method_name(met_crys(i)) // c_null_char
          end do
          call iw_combo_simple("##comparemetcrys",str1,w%cs%icrys,sameline=.true.,changed=ch,&
             tooltips="Compare the powder diffraction patterns with Gaussian cross-correlation&
             & functions. The difference is zero for equal crystals and one at most" // c_null_char //&
             "As GPWDF, after changing the cell of the crystal of the Compare table to the one that&
             & matches the crystal of the Against table best. Use this when you need to take into&
             & account distortions of the structure (temperature, pressure, calculated against&
             & measured,...). Much slower than GPWDF" // c_null_char //&
             "Compare the powder diffraction patterns with de Gelder's cross-correlation function&
             & (triangle weight). The difference is zero for equal crystals and one at most" // c_null_char //&
             "Compare the radial distribution functions of the crystals. The difference is zero&
             & for equal crystals and one at most" // c_null_char //&
             "Compare the average minimum distances: the average distance from an atom to its first,&
             & second... hundredth neighbor. The difference is a distance" // c_null_char //&
             "Compare the lists of powder diffraction peaks with the earth mover's distance. The&
             & difference is an angle" // c_null_char,ttshown=ttshown)
          if (ch) w%cs%icrysauto = .false.
       end if
       if (imethod == icompare_vc) then
          call iw_text("Search",alignframe=.true.)
          str1 = "Global, quick" // c_null_char // "Global, safe" // c_null_char // "Local" // c_null_char
          call iw_combo_simple("##comparevcsearch",str1,w%cs%vcsearch,sameline=.true.,changed=ch,&
             tooltips="Search all the cells within the limits (set to 10% of the cell lengths and&
             & 5° of the angles), until 5000 cells in a row do not improve the match" // c_null_char //&
             "Search all the cells within the limits (set to 15% of the cell lengths and 10° of&
             & the angles), until 10000 cells in a row do not improve the match. Slower" // c_null_char //&
             "Go to the closest cell that matches better than its neighbors, starting from the&
             & original cell and within the limits. Fast, for cells that are already&
             & similar" // c_null_char,ttshown=ttshown)
          ! (the limits of the search follow it)
          if (ch .and. w%cs%vcsearch == 0) then
             w%cs%vcelong = 100d0 * xrpd_max_elong_def_quick
             w%cs%vcang = xrpd_max_ang_def_quick
          elseif (ch .and. w%cs%vcsearch == 1) then
             w%cs%vcelong = 100d0 * xrpd_max_elong_def_safe
             w%cs%vcang = xrpd_max_ang_def_safe
          end if
       end if
       ! (unique structures: the threshold, in the units of the method;
       ! a value typed in may not be a number)
       if (w%cs%unique) then
          ikind = threshold_kind(imethod)
          call iw_text("Threshold" // threshold_unit(ikind),alignframe=.true.)
          ldum = iw_dragfloat_real8("##compareformreps",x1=w%cs%reps(ikind),speed=reps_speed(ikind),min=0d0,&
             max=reps_top(ikind),decimal=reps_decimal(ikind),flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
          if (.not.(w%cs%reps(ikind) >= 0d0)) w%cs%reps(ikind) = 0d0
          call iw_tooltip("Two structures are considered the same if their difference is&
             & less than this",ttshown)
       end if

       ! the rarely used settings: those of every method, and those of
       ! the method chosen
       if (w%cs%secmethod%more) then
          ldum = iw_checkbox("Ignore hydrogens##comparenoh",w%cs%noh,labelleft=.true.)
          call iw_tooltip("Remove the hydrogen atoms from the structures before comparing them",ttshown)
       end if
       if (w%cs%secmethod%more .and. .not.method_isrms(imethod)) then
          if (imethod == icompare_rdf) then
             call iw_text("End distance (Å)",alignframe=.true.)
             ldum = iw_dragfloat_real8("##comparerend",x1=w%cs%rend,speed=0.1d0,min=1d0,max=50d0,&
                decimal=2,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
             call iw_tooltip("The radial distribution functions are calculated from zero to&
                & this distance",ttshown)
             call iw_text("Peak width (Å)",alignframe=.true.,gap=.true.)
             ldum = iw_dragfloat_real8("##comparersigma",x1=w%cs%rsigma,speed=0.001d0,min=0.001d0,max=2d0,&
                decimal=3,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
             call iw_tooltip("Gaussian broadening of the peaks of the radial distribution&
                & functions",ttshown)
          elseif (imethod == icompare_amd) then
             call iw_text("Norm",alignframe=.true.)
             str1 = "Maximum" // c_null_char // "Sum" // c_null_char // "Euclidean" // c_null_char
             call iw_combo_simple("##compareamdnorm",str1,w%cs%amdnorm,sameline=.true.,&
                tooltips="The largest of the absolute differences between the two vectors of&
                & average minimum distances" // c_null_char //&
                "The sum of the absolute differences" // c_null_char //&
                "The square root of the sum of the squared differences" // c_null_char,&
                ttshown=ttshown)
          else
             call iw_text("2θ range (°)",alignframe=.true.)
             ldum = iw_dragfloat_real8("##compareth2",x2=w%cs%th2,speed=0.1d0,min=0.01d0,max=180d0,&
                decimal=2,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
             call iw_tooltip("Initial and final angles of the powder diffraction patterns,&
                & at the wavelength below",ttshown)
             if (npat > 0 .and. th2(2) > th2(1)) then
                ! (with patterns: the part of it that they cover)
                call iw_text("Compared: " // string(th2(1),'f',decimal=2) // " to " //&
                   string(th2(2),'f',decimal=2),sameline=.true.)
                call iw_tooltip("The part of the range that the patterns chosen in the Against table&
                   & cover, which is the one compared",ttshown)
             end if
             ! (with patterns that share a wavelength: theirs, and the
             ! one of the form is kept)
             call iw_text("Wavelength (Å)",alignframe=.true.,disabled=lamfixed)
             call igBeginDisabled(logical(lamfixed,c_bool))
             ldum = iw_dragfloat_real8("##comparelambda",x1=lam,speed=0.001d0,min=0.01d0,max=10d0,&
                decimal=4,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
             call igEndDisabled()
             if (lamfixed) then
                call iw_tooltip("The wavelength of the patterns chosen in the Against table, at which&
                   & the patterns of the crystals are calculated too",ttshown,whendisabled=.true.)
             elseif (npat > 0) then
                w%cs%lambda = lam
                call iw_tooltip("Wavelength of the radiation for the patterns of the crystals (1.5406 Å&
                   & is Cu Kα). The patterns chosen in the Against table have different wavelengths:&
                   & each is compared at its own",ttshown)
             else
                w%cs%lambda = lam
                call iw_tooltip("Wavelength of the radiation (1.5406 Å is Cu Kα)",ttshown)
             end if
             call iw_text("Polarization",alignframe=.true.,gap=.true.)
             ldum = iw_dragfloat_real8("##comparefpol",x1=w%cs%fpol,speed=0.01d0,min=0d0,max=1d0,&
                decimal=2,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
             call iw_tooltip("Polarization of the radiation: 0 for unpolarized radiation, 0.95 for&
                & synchrotron radiation",ttshown)
             if (imethod /= icompare_emd) then
                call iw_text("Peak width (°)",alignframe=.true.)
                ldum = iw_dragfloat_real8("##comparesigma",x1=w%cs%sigma,speed=0.001d0,min=0.001d0,max=5d0,&
                   decimal=3,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
                call iw_tooltip("Gaussian broadening of the diffraction peaks, in degrees of 2θ for&
                   & Cu Kα radiation",ttshown)
             end if
             if (imethod == icompare_gpwdf .or. imethod == icompare_vc) then
                call iw_text("Triangle width (°)",alignframe=.true.,gap=.true.)
                ldum = iw_dragfloat_real8("##comparealpha",x1=w%cs%alpha,speed=0.001d0,min=0d0,max=10d0,&
                   decimal=3,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
                call iw_tooltip("Width of the triangle in the Gaussian cross-correlation function,&
                   & in degrees of 2θ for Cu Kα radiation",ttshown)
             end if
             if (imethod == icompare_vc) then
                call iw_text("Largest length change (%)",alignframe=.true.)
                ldum = iw_dragfloat_real8("##comparevcelong",x1=w%cs%vcelong,speed=0.1d0,min=0.1d0,max=50d0,&
                   decimal=1,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
                call iw_tooltip("The search covers the cells with lengths that differ by this much at&
                   & most from those of the crystal",ttshown)
                call iw_text("Largest angle change (°)",alignframe=.true.)
                ldum = iw_dragfloat_real8("##comparevcang",x1=w%cs%vcang,speed=0.1d0,min=0.1d0,max=45d0,&
                   decimal=1,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
                call iw_tooltip("The search covers the cells with angles that differ by this much at&
                   & most from those of the crystal",ttshown)
             end if
          end if
       end if
    end if

    ! the messages under the sections, which the box that fills the
    ! window leaves room for
    nbot = 0
    if (len_trim(reason) > 0) nbot = nbot + 1
    if (len_trim(w%errmsg) > 0) nbot = nbot + 1
    if (len_trim(w%okmsg) > 0) nbot = nbot + 1

    ! the pair section: what was compared for the pair chosen in the
    ! table. The plot of the two functions or, for the rms of the
    ! atomic positions, the table of the atoms shares the window with
    ! the table of differences when there is a pair to show. They are
    ! made when the pair changes or the cache was dropped; the fit of
    ! the molecules, also with the section closed (the view shows it)
    haspair = w%cs%done
    isrms = .false.
    if (w%cs%done) isrms = method_isrms(w%cs%cmp%imethod_used)
    isvc = (w%cs%done .and. w%cs%isvc)
    ! (what the result section shows)
    iview = -1
    if (w%cs%done) iview = result_view(w%cs)
    isheat = (iview == iview_heat)
    isgroups = (iview == iview_groups)
    isref = (iview == iview_ref)
    withbox = .false.
    if (haspair .and. all(w%cs%pair > 0) .and. (isrms .or. w%cs%secpair%open)) then
       call pair_update(w)
       if (isrms) then
          withbox = w%cs%secpair%open .and. w%cs%molok
       else
          withbox = (size(w%cs%pc,1) > 0) .or. xtal_atoms_shown(w%cs)
       end if
    end if
    ! (the table is smaller with the plot: the row of a new pair is
    ! brought into view, in the frame after it is chosen)
    doscroll = withbox .and. w%cs%pairscroll
    w%cs%pairscroll = .false.

    ! the result of the last comparison
    call iw_separatortext("Result",w%cs%secres)
    if (w%cs%secres%open) then
       if (.not.w%cs%done) then
          call iw_text("No comparison has been calculated",disabled=.true.)
       else
          ns = w%cs%cmp%ns
          nrow = size(w%cs%irow,1)
          ncol = size(w%cs%icol,1)
          ! the molecular methods need the same atoms in all the molecules
          if (w%cs%cmp%imethod_used /= w%cs%cmp%imethod) then
             if (w%cs%op == iop_unique) then
                call iw_text("The molecules do not have the same number of atoms of each element:&
                   & their radial distribution functions were compared instead, with the threshold&
                   & for that method",wrap=.true.)
             else
                call iw_text("The molecules do not have the same number of atoms of each element:&
                   & their radial distribution functions were compared instead",wrap=.true.)
             end if
          end if
          do i = 1, w%cs%nmsg
             call iw_text(w%cs%msg(i)%s,danger=.true.,wrap=.true.)
          end do

          if (isvc) then
             ! two crystals and the cell of the second that matches the first
             call vc_result(w,ttshown)
          else
             ! the matrix: a table with one row per structure of the
             ! Compare table and one column per structure of the Against
             ! table, or a heat map with one point per pair (the table
             ! has too many columns for many structures); or the
             ! differences from the reference; or the structures that
             ! are unique, each with its repeats
             ch = .false.
             if (w%cs%op == iop_one) then
                ! (one against several: the differences from it)
                ! (the reference, if it is the one of the Against table: the
                ! crystal that keeps its cell in the variable-cell method)
                if (ref_isfirst(w%cs)) then
                   call iw_text("Reference")
                else
                   call iw_text("Compared")
                end if
                call iw_text(system_label(w%cs,w%cs%iref),sameline=.true.)
             elseif (w%cs%op /= iop_unique .and. ncol <= compare_maxtable) then
                call iw_text("Show",alignframe=.true.)
                call iw_combo_simple("##compareview","Table" // c_null_char // "Heat map" // c_null_char,&
                   w%cs%resview,sameline=.true.,changed=ch,&
                   tooltips="The differences as numbers, in a table with a row for each structure of&
                   & the Compare table and a column for each structure of the Against&
                   & table" // c_null_char // "The differences as colors, in a map with a point for&
                   & each pair of structures: those of the Compare table down and those of the&
                   & Against table across" // c_null_char,ttshown=ttshown)
             end if
             ! (the tables bring the row of the pair into view)
             if (ch) w%cs%pairscroll = .true.
             iview = result_view(w%cs)
             isheat = (iview == iview_heat)
             isgroups = (iview == iview_groups)
             isref = (iview == iview_ref)
             call iw_text(result_quantity(w%cs),alignframe=isheat)
             if (isheat) then
                if (iw_button("Save Plot...##compareheatpng",sameline=.true.,disabled=dlgopen)) &
                   call ask_png(iplot_heat)
                call iw_tooltip("Save the heat map to a PNG image file",ttshown,&
                   why=why_dialog)
             end if
             ! (the threshold, and how many structures are unique)
             if (isgroups) call groups_header(w,ttshown)

             tflags = ImGuiTableFlags_None
             tflags = ior(tflags,ImGuiTableFlags_NoSavedSettings)
             tflags = ior(tflags,ImGuiTableFlags_RowBg)
             tflags = ior(tflags,ImGuiTableFlags_Borders)
             tflags = ior(tflags,ImGuiTableFlags_SizingFixedFit)
             tflags = ior(tflags,ImGuiTableFlags_Resizable)
             tflags = ior(tflags,ImGuiTableFlags_ScrollX)
             tflags = ior(tflags,ImGuiTableFlags_ScrollY)
             ! imgui keeps the columns of a table by its id: a new table
             ! when their number changes
             str1 = "##comparematrix" // string(ncol) // c_null_char
             call igGetContentRegionAvail(sz0)
             sz0%x = 0._c_float
             if (withbox) then
                ! a small map or a few rows: the plot or the atoms of the
                ! pair take the rest
                ! (the lists have a row per structure)
                k = merge(ns,nrow,isref .or. isgroups)
                sz0%y = iw_calcheight(merge(compare_heat_withplot,min(k+2,compare_rows_withplot),isheat),&
                   0,.false.)
             else
                ! the rest of the window, less the pair section and the
                ! messages below, but at least a few rows (the stretch
                ! beyond them is elastic)
                hbelow = nbot * igGetTextLineHeightWithSpacing()
                if (haspair) then
                   hbelow = hbelow + iw_separatortext_height()
                   if (w%cs%secpair%open) then
                      ! (a pair with nothing to plot: the value if they
                      ! are two, the names of two molecules, and the
                      ! notice)
                      nlin = 1
                      if (all(w%cs%pair > 0)) then
                         if (w%cs%pair(1) /= w%cs%pair(2)) nlin = nlin + 1
                         if (w%cs%pair(1) /= w%cs%pair(2) .and. isrms) nlin = nlin + 1
                      end if
                      hbelow = hbelow + nlin * igGetTextLineHeightWithSpacing()
                   end if
                end if
                hmin = iw_calcheight(merge(compare_heat_minlines,6,isheat),0,.false.)
                sz0%y = max(sz0%y - hbelow,hmin)
                w%heightslack = sz0%y - hmin
             end if
             if (isheat) then
                call heat_map(w,sz0%y,isrms,ttshown,.false.)
             elseif (isgroups) then
                call groups_table(w,sz0,isrms,doscroll,ttshown)
             elseif (isref) then
                call ref_table(w,sz0,isrms,doscroll,ttshown)
             elseif (igBeginTable(c_loc(str1),int(ncol+1,c_int),tflags,sz0,0._c_float)) then
                ! the names and the header stay in view
                call igTableSetupScrollFreeze(1_c_int,1_c_int)
                call iw_table_column("System",id=0_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
                tips = c_null_char
                do j = 1, ncol
                   jc = w%cs%icol(j)
                   call iw_table_column(system_id(w%cs,jc) // "##comparecol" // string(j),id=int(j,c_int),&
                      flags=ImGuiTableColumnFlags_WidthFixed)
                   tips = tips // system_label(w%cs,jc) // c_null_char
                end do
                call iw_table_headers_row(writemenu=iwrite,ttshown=ttshown,tooltips=tips)

                ! (the row with the pair, in either order)
                krow = 0
                if (doscroll) then
                   call pair_cell(w%cs,w%cs%pair(1),w%cs%pair(2),krow,k)
                   if (krow == 0) call pair_cell(w%cs,w%cs%pair(2),w%cs%pair(1),krow,k)
                end if

                ! (the values are selectable when there is a pair to show for them)
                szero%x = 0._c_float
                szero%y = 0._c_float
                call igPushStyleVar_Vec2(ImGuiStyleVar_SelectableTextAlign,ImVec2(1._c_float,0._c_float))
                clipper = ImGuiListClipper_ImGuiListClipper()
                call ImGuiListClipper_Begin(clipper,nrow,-1._c_float)
                if (krow > 0) call ImGuiListClipper_ForceDisplayRangeByIndices(clipper,&
                   int(krow-1,c_int),int(krow,c_int))
                call w%table_write_begin(itable_matrix,iwrite,clipper)
                do while (ImGuiListClipper_Step(clipper))
                   call c_f_pointer(clipper,clipper_f)
                   do i = clipper_f%DisplayStart+1, clipper_f%DisplayEnd
                      ir = w%cs%irow(i)
                      call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
                      if (i == krow) call igSetScrollHereY(0.5_c_float)
                      ! (the columns scrolled out of view are written too)
                      ok = igTableSetColumnIndex(0_c_int)
                      if (ok .or. iw_capturing) &
                         call iw_text(system_label(w%cs,ir))
                      do j = 1, ncol
                         jc = w%cs%icol(j)
                         ok = igTableSetColumnIndex(int(j,c_int))
                         if (.not.ok .and. .not.iw_capturing) cycle
                         str1 = value_string(w%cs%cmp%imethod_used,w%cs%cmp%diff(ir,jc))
                         if (iw_capturing .or. (isrms .and. ir == jc)) then
                            call iw_cell_right(str1)
                         else
                            ! click to choose the pair for the pair section
                            issel = pair_shown(w%cs,ir,jc,isrms)
                            str1 = str1 // "##comparecell" // string(i) // "_" // string(j) // c_null_char
                            if (igSelectable_Bool(c_loc(str1),issel,ImGuiSelectableFlags_None,szero)) &
                               call pair_choose(w,ir,jc,isrms)
                         end if
                      end do
                   end do
                end do
                call ImGuiListClipper_End(clipper)
                call ImGuiListClipper_destroy(clipper)
                call igPopStyleVar(1_c_int)
                call w%table_write_end(itable_matrix,"Comparison of structures, " //&
                   result_quantity(w%cs,long=.true.))
                call igEndTable()
             end if
          end if
       end if
    end if

    ! the pair chosen in the table: what was compared
    if (haspair) then
       call iw_separatortext("Pair",w%cs%secpair)
       if (w%cs%secpair%open) then
          if (all(w%cs%pair > 0)) then
             ! (the curves or the fit of a pair chosen in this frame)
             call pair_update(w)
             hasplot = .false.
             if (.not.isrms .and. allocated(w%cs%pc)) hasplot = (size(w%cs%pc,1) > 0)
             ! (two crystals: the table of their atoms instead)
             showatoms = xtal_atoms_shown(w%cs)
             if (showatoms) hasplot = .false.

             associate(i1 => w%cs%pair(1), i2 => w%cs%pair(2))
               ! (the legend of the plot names the structures; the
               ! two molecules have no plot; the button that saves the
               ! plot goes on the line of the value, if there is one)
               hasvalue = (.not.isvc .and. i1 /= i2)
               if (hasvalue) then
                  if (isrms) call iw_text("Between " // system_label(w%cs,i1) // " and " //&
                     system_label(w%cs,i2),wrap=.true.)
                  call iw_text(result_value(w%cs,w%cs%cmp%imethod_used,w%cs%cmp%diff(i1,i2)),&
                     alignframe=hasplot)
               end if
               if (hasplot) then
                  if (iw_button("Save Plot...##comparepairpng",sameline=hasvalue,disabled=dlgopen)) &
                     call ask_png(iplot_pair)
                  call iw_tooltip("Save the plot, as shown, to a PNG image file",ttshown,&
                     why=why_dialog)
               end if
               ! (variable cell as a method, also for two crystals)
               if (w%cs%cmp%vcmode /= xrpd_vcmode_sp .and. i1 /= i2) &
                  call iw_text("After the search for the cell; the plot has the original cells",disabled=.true.)
             end associate
             if (isrms) then
                if (w%cs%pending_kind == cmpjob_pair) then
                   ! (under the overlay of the job)
                   call iw_text("Matching the atoms...",disabled=.true.)
                elseif (w%cs%molcancel) then
                   call iw_text("The matching was cancelled; click the value again to retry",&
                      disabled=.true.,wrap=.true.)
                elseif (.not.w%cs%molok) then
                   call iw_text("The atoms of these molecules could not be matched",disabled=.true.)
                else
                   ! the atoms of the first molecule, each with the atom
                   ! of the second that matches it
                   associate(c1 => w%cs%mol(w%cs%pair(1)), c2 => w%cs%mol(w%cs%pair(2)))
                     k = maxloc(w%cs%moldev,1)
                     call iw_text("Largest distance (Å)")
                     call iw_text(string(w%cs%moldev(k) * bohrtoa,'f',decimal=5) // " (atom " //&
                        string(k) // ", " // trim(c1%spc(c1%atcel(k)%is)%name) // ")",sameline=.true.)
                     if (iw_checkbox("Show overlay##compareoverlay",w%cs%overlay,labelleft=.true.)) then
                        if (w%cs%overlay) call view_system(w%cs%sref(w%cs%pair(1)))
                     end if
                     call iw_tooltip("Draw the second molecule on the first one in the view, moved and&
                        & rotated to match it as well as possible",ttshown)
                     ldum = iw_checkbox("Move new system##comparemovenew",w%cs%movenew,labelleft=.true.,&
                        gap=.true.)
                     call iw_tooltip("The system made by Create System has the atoms of the second&
                        & molecule moved onto the first, as in the overlay. Otherwise, they stay where&
                        & they are in the second molecule",ttshown)
                     ! (the fit on the screen is that of the pair before the
                     ! swap until the end of the frame)
                     if (iw_button("Swap##compareswap",sameline=.true.)) then
                        w%cs%pair = w%cs%pair(2:1:-1)
                        w%cs%pairscroll = .true.
                        call view_system(w%cs%sref(w%cs%pair(1)))
                     end if
                     call iw_tooltip("Exchange the two molecules",ttshown)
                     if (iw_button("Create Object##comparekeepmol",sameline=.true.,&
                        disabled=.not.w%cs%overlay .or. overlay_state(w%cs) /= ioverlay_ok)) &
                        w%cs%keepguest = .true.
                     call iw_tooltip("Add the overlay to the objects of the view of the first molecule,&
                        & where it stays after this window is closed and can be edited",ttshown,&
                        why="the overlay is not drawn in the view")
                     ! (why there is no overlay in the view)
                     if (w%cs%overlay) then
                        iov = overlay_state(w%cs)
                        if (iov == ioverlay_closed) then
                           call iw_text("No overlay: a molecule of the pair was closed",disabled=.true.)
                        elseif (iov == ioverlay_changed) then
                           call iw_text("No overlay: a molecule of the pair changed after the comparison",&
                              disabled=.true.)
                        end if
                     end if

                     ! the table fills the rest of the window
                     call atoms_table(c1,c2,w%cs%molperm,w%cs%moldev,"molecule",&
                        method_name(w%cs%cmp%imethod_used))
                   end associate
                end if
             else
                ! two crystals: the second on the first in the view, and
                ! the atoms that match instead of the plot
                isxtal = xtal_pair(w%cs)
                if (isxtal) then
                   if (iw_checkbox("Show overlay##comparexoverlay",w%cs%overlay,labelleft=.true.)) then
                      if (w%cs%overlay) then
                         ! (a cancelled matching is made again)
                         if (w%cs%xm%cancelled) w%cs%xm%key = 0
                         call view_system(w%cs%sref(w%cs%pair(1)))
                      end if
                   end if
                   call iw_tooltip("Draw the second crystal on the first one in the view with&
                      & translucent atoms, in the lattice of the first (strained, if the two cells&
                      & differ) and moved to match it as well as possible",ttshown)
                   if (w%cs%overlay) then
                      iov = overlay_state(w%cs)
                      if (w%cs%pending_kind == cmpjob_xtal) then
                         ! (under the overlay of the job)
                         call iw_text("Matching the atoms...",disabled=.true.)
                      elseif (iov == ioverlay_closed) then
                         call iw_text("No overlay: a crystal of the pair was closed",disabled=.true.)
                      elseif (iov == ioverlay_changed) then
                         call iw_text("No overlay: a crystal of the pair changed after the comparison",&
                            disabled=.true.)
                      elseif (any(w%cs%xm%key /= w%cs%pair)) then
                         ! (matched at the end of this frame)
                         continue
                      elseif (w%cs%xm%cancelled) then
                         call iw_text("The matching was cancelled; check the box again to retry",&
                            disabled=.true.,wrap=.true.)
                      elseif (.not.w%cs%xm%ok) then
                         call iw_text("No overlay: " // w%cs%xm%msg,disabled=.true.,wrap=.true.)
                      else
                         call iw_text("Show",alignframe=.true.,gap=.true.)
                         call iw_combo_simple("##comparepairview","Plot" // c_null_char //&
                            "Matched atoms" // c_null_char,w%cs%pairview,sameline=.true.,&
                            tooltips="The curves that were compared" // c_null_char //&
                            "The atoms of the cell of the first crystal, each with the atom of the&
                            & second that matches it" // c_null_char,ttshown=ttshown)
                         if (iw_button("Create Object##comparekeepxtal",sameline=.true.)) &
                            w%cs%keepguest = .true.
                         call iw_tooltip("Add the overlay to the objects of the view of the first&
                            & crystal, where it stays after this window is closed and can be edited",ttshown)
                         str1 = "Atoms matched: RMS " // string(w%cs%xm%rms * bohrtoa,'f',decimal=5) //&
                            " Å, largest distance " // string(w%cs%xm%dmax * bohrtoa,'f',decimal=5) // " Å"
                         if (w%cs%xm%mirror) str1 = str1 // " (mirror image)"
                         call iw_text(str1)
                         call iw_tooltip("The distances between the atoms of the first crystal and the&
                            & atoms of the second that match them, with the second in the lattice of&
                            & the first. Mirror image: the second crystal matches the first only after&
                            & a reflection",ttshown)
                         if (w%cs%xm%nsuper > 0) then
                            call iw_text("A primitive cell of the first crystal is " // string(w%cs%xm%nsuper) //&
                               " of the second",disabled=.true.)
                         elseif (w%cs%xm%nsuper < 0) then
                            call iw_text("A primitive cell of the second crystal is " // string(-w%cs%xm%nsuper) //&
                               " of the first",disabled=.true.)
                         end if
                      end if
                   end if
                end if
                if (showatoms) then
                   isys = w%cs%sref(w%cs%pair(1))%get(sys_init)
                   iguest = w%cs%sref(w%cs%pair(2))%get(sys_init)
                   call atoms_table(sys(isys)%c,sys(iguest)%c,w%cs%xm%pairs(1,:),w%cs%xm%dev,"crystal",&
                      "in the lattice of the first")
                elseif (size(w%cs%pc,1) == 0) then
                   call iw_text("There is nothing to plot for these structures",disabled=.true.)
                else
                   ! the plot fills the rest of the window
                   call pair_axes(w%cs%cmp%imethod_used,xlabel,ylabel,legendloc)
                   call igGetContentRegionAvail(sz0)
                   hmin = iw_calcheight(compare_plot_minlines,0,.false.)
                   sz0%y = max(sz0%y - nbot * igGetTextLineHeightWithSpacing(),hmin)
                   ! (added to the stretch of the table: in the frame the
                   ! pair is chosen, the table has filled the window)
                   w%heightslack = w%heightslack + sz0%y - hmin
                   ! (its size and its axes, for the image)
                   w%cs%plotsize(:,iplot_pair) = (/sz0%x,sz0%y/)
                   call iw_plot_curves("##compareplot",w%cs%pc,xlabel,ylabel,-1._c_float,sz0%y,w%cs%pairfit,&
                      legendloc=legendloc,lims=w%cs%plotlims(:,iplot_pair))
                end if
             end if
          else
             ! (how to choose a pair, and what it shows)
             hint = "Click a value in the table"
             if (isheat) hint = "Click a point in the map"
             if (isgroups) hint = "Click a repeated structure"
             if (isref) hint = "Click a structure"
             if (isrms) then
                hint = hint // " to match the two molecules"
             else
                hint = hint // " to plot the two structures"
             end if
             call iw_text(hint,disabled=.true.)
          end if
       end if
    end if

    ! the second molecule of the pair on the first one, in the view of
    ! the first, as its guest (every frame: the object lasts one), and
    ! without its hydrogens if the comparison ignored them. The guest
    ! is the system as it is now and the fit is that of the molecules
    ! that were compared: no overlay if either changed since. The fit
    ! of a pair chosen in the table in this frame is made here with
    ! the section closed; from here on, the fit belongs to the pair
    if (isrms .and. all(w%cs%pair > 0)) then
       call pair_update(w)
       if (w%cs%overlay .and. w%cs%molok) then
          if (overlay_state(w%cs) == ioverlay_ok) then
             isys = w%cs%sref(w%cs%pair(1))%get(sys_init)
             iguest = w%cs%sref(w%cs%pair(2))%get(sys_init)
             if (sysc(isys)%sc%isinit /= 0) call sysc(isys)%sc%show_transient_guest(w%uid,1,iguest,&
                w%cs%molrot,w%cs%moltrans,rgb=pair_rgb(:,2),mix=ghost_mix,alpha=ghost_alpha,&
                radscale=ghost_atomscale,bondscale=ghost_bondscale,hideh=w%cs%cmp%noh)
             if (w%cs%keepguest) call keep_overlay(w,isys,iguest,"fitted in Compare Structures, RMS " //&
                string(sqrt(sum(w%cs%moldev**2) / max(size(w%cs%moldev),1)) * bohrtoa,'f',decimal=5) //&
                " Å")
          end if
       end if
    end if

    ! the second crystal of the pair on the first one, likewise: in the
    ! lattice of the first, the atoms that match those its view shows
    if (haspair .and. .not.isrms .and. w%cs%overlay) then
       call xtal_update(w)
       if (w%cs%xm%ok .and. all(w%cs%xm%key == w%cs%pair)) then
          if (overlay_state(w%cs) == ioverlay_ok) then
             isys = w%cs%sref(w%cs%pair(1))%get(sys_init)
             iguest = w%cs%sref(w%cs%pair(2))%get(sys_init)
             if (sysc(isys)%sc%isinit /= 0) call sysc(isys)%sc%show_transient_guest(w%uid,1,iguest,&
                w%cs%xm%rot,w%cs%xm%trans,rgb=pair_rgb(:,2),mix=ghost_mix,alpha=ghost_alpha,&
                radscale=ghost_atomscale,bondscale=ghost_bondscale,hideh=w%cs%cmp%noh,&
                pairs=w%cs%xm%pairs,pairtol=xtal_pairtol_fac*w%cs%xm%dmax+xtal_pairtol_add)
             if (w%cs%keepguest) then
                str1 = "fitted in Compare Structures, RMS " // string(w%cs%xm%rms * bohrtoa,'f',decimal=5) // " Å"
                if (w%cs%xm%mirror) str1 = str1 // ", mirror image"
                call keep_overlay(w,isys,iguest,str1)
             end if
          end if
       end if
    end if

    ! (a Create Object click with no overlay drawn in this frame is
    ! dropped)
    w%cs%keepguest = .false.

    ! the image of a plot that the file dialog asked for
    if (w%okfile_set) then
       call export_plot(w)
       w%okfile_set = .false.
    end if

    ! why the comparison cannot be run, the error message from the last
    ! one or from writing the table or the image, and the system that
    ! was created
    if (len_trim(reason) > 0) call iw_text(reason,wrap=.true.)
    if (len_trim(w%errmsg) > 0) call iw_text(w%errmsg,danger=.true.,wrap=.true.)
    if (len_trim(w%okmsg) > 0) call iw_text(w%okmsg,wrap=.true.)

    ! a new system: the deformed crystal of the variable-cell
    ! comparison, or the second molecule of the pair with its atoms in
    ! the order of the first (not without the hydrogens: the match
    ! does not have them)
    hasnew = isvc .or. isrms
    ! (and the time the comparison would take, if it is long)
    tcost = 0d0
    costmsg = ""
    if (okcalc) &
       call cost_estimate(w%cs,imethod,ismol,iu(1:nu),npat,lam,th2(2),npair,isunique,isvcpair,tcost,costmsg,costtip)
    ! (the row: the text of the estimate counts as one more button,
    ! less the padding of its frame)
    nchar = len(costmsg) + len("Calculate") + len("Close")
    nbutton = 2
    if (hasnew) then
       nchar = nchar + len("Create System")
       nbutton = nbutton + 1
    end if
    if (isvc) then
       nchar = nchar + len("Plot Pattern...")
       nbutton = nbutton + 1
    end if
    if (len(costmsg) > 0) nbutton = nbutton + 1
    call iw_setpos_bottomright(nchar,nbutton)
    if (len(costmsg) > 0) call igSetCursorPosX(igGetCursorPosX() + 2._c_float * g%Style%FramePadding%x)
    if (hasnew) then
       if (isvc) then
          if (iw_button("Create System##comparenew")) call vc_new_system(w)
          call iw_tooltip("Add a system with the deformed crystal: the same atoms in the cell that&
             & matches the reference best",ttshown)
          if (iw_button("Plot Pattern...##compareplotpat",sameline=.true.)) call vc_plot_pattern(w)
          call iw_tooltip("Show the diffraction pattern of the deformed crystal in the Powder Diffraction&
             & window, with the reference. The crystal is added as a new system first, as Create System&
             & does, unless that has been done and the system is still there",ttshown)
       else
          oknew = all(w%cs%pair > 0) .and. w%cs%molok .and. .not.w%cs%cmp%noh
          if (iw_button("Create System##comparenew",disabled=.not.oknew)) call pair_new_system(w)
          whynew = "no pair of molecules is chosen"
          if (w%cs%cmp%noh) then
             whynew = "the comparison ignored the hydrogens (compare the molecules again with&
                & Ignore hydrogens off, under More in the Method section)"
          elseif (all(w%cs%pair > 0)) then
             whynew = "the atoms of the two molecules are not matched"
          end if
          call iw_tooltip("Add a system with the second molecule of the pair and its atoms in the&
             & order of the first molecule",ttshown,why=whynew)
       end if
    end if
    if (len(costmsg) > 0) then
       call iw_text(costmsg,danger=.true.,alignframe=.true.,sameline=hasnew)
       call iw_tooltip(costtip,ttshown)
    end if

    ! run the comparison: a blocking job (run_compare) with the systems
    ! chosen in the two tables now, and the peaks of the patterns
    ! chosen as they are now
    if (iw_button("Calculate##comparecalc",danger=.true.,disabled=.not.okcalc,&
       sameline=(hasnew .or. len(costmsg) > 0))) then
       if (w%request_block()) then
          w%okmsg = ""
          if (allocated(w%cs%pending)) deallocate(w%cs%pending)
          allocate(w%cs%pending(nu))
          do i = 1, nu
             call w%cs%pending(i)%set(iu(i))
          end do
          w%cs%pending_a = ua(1:nu)
          w%cs%pending_b = ub(1:nu)
          w%cs%pending_unique = isunique
          w%cs%pending_ismol = ismol
          w%cs%pending_method = imethod
          w%cs%pending_cost = tcost
          w%cs%pending_kind = cmpjob_compare
          call pat_take(w%cs,ipw,ipat,npat > 0)
       end if
    end if
    call iw_tooltip("Compare the systems chosen in the two tables",ttshown,why=reason)

    ! close button
    if (iw_button("Close",sameline=.true.)) doquit = .true.

    ! exit if focused and received the close keybinding
    if (iw_close_event(w%focused(),okcloses=.false.)) doquit = .true.

    ! quit = close the window
    if (doquit) call w%end()

  contains

    !> The table with the atoms of the first structure of the pair
    !> (c1), each with the atom of the second (c2) that matches it
    !> (perm; 0 = none) and the distance between the two (dev,
    !> bohr). what names the structures (molecule, crystal) and how
    !> ends the title of the table when it is written. The table
    !> fills the rest of the window.
    subroutine atoms_table(c1,c2,perm,dev,what,how)
      type(crystal), intent(in) :: c1, c2
      integer, intent(in) :: perm(:)
      real*8, intent(in) :: dev(:)
      character*(*), intent(in) :: what, how

      integer :: ii, kk

      tflags = ImGuiTableFlags_None
      tflags = ior(tflags,ImGuiTableFlags_NoSavedSettings)
      tflags = ior(tflags,ImGuiTableFlags_RowBg)
      tflags = ior(tflags,ImGuiTableFlags_Borders)
      tflags = ior(tflags,ImGuiTableFlags_SizingFixedFit)
      tflags = ior(tflags,ImGuiTableFlags_ScrollY)
      str1 = "##compareatoms" // c_null_char
      call igGetContentRegionAvail(sz0)
      sz0%x = 0._c_float
      hmin = iw_calcheight(compare_plot_minlines,0,.false.)
      sz0%y = max(sz0%y - nbot * igGetTextLineHeightWithSpacing(),hmin)
      ! (added to the stretch of the table of differences: in
      ! the frame the pair is chosen, it has filled the window)
      w%heightslack = w%heightslack + sz0%y - hmin
      if (igBeginTable(c_loc(str1),3,tflags,sz0,0._c_float)) then
         call igTableSetupScrollFreeze(0_c_int,1_c_int)
         call iw_table_column("Atom",id=0_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
         call iw_table_column("Matched atom",id=1_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
         call iw_table_column("Distance (Å)",id=2_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
         call iw_table_headers_row(writemenu=iwrite,ttshown=ttshown,tooltips=&
            "Atom of the first " // what // c_null_char //&
            "Atom of the second " // what // " that matches it" // c_null_char //&
            "Distance between the two atoms with the second " // what // " moved onto the&
            & first" // c_null_char)
         clipper = ImGuiListClipper_ImGuiListClipper()
         call ImGuiListClipper_Begin(clipper,size(dev,1),-1._c_float)
         call w%table_write_begin(itable_atoms,iwrite,clipper)
         do while (ImGuiListClipper_Step(clipper))
            call c_f_pointer(clipper,clipper_f)
            do ii = clipper_f%DisplayStart+1, clipper_f%DisplayEnd
               call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
               kk = perm(ii)
               if (igTableSetColumnIndex(0_c_int)) &
                  call iw_text(string(ii) // " " // trim(c1%spc(c1%atcel(ii)%is)%name))
               if (kk < 1 .or. kk > c2%ncel) then
                  ! (an atom left out of the match)
                  if (igTableSetColumnIndex(1_c_int)) call iw_text("-")
                  if (igTableSetColumnIndex(2_c_int)) call iw_cell_right("-")
               else
                  if (igTableSetColumnIndex(1_c_int)) &
                     call iw_text(string(kk) // " " // trim(c2%spc(c2%atcel(kk)%is)%name))
                  if (igTableSetColumnIndex(2_c_int)) &
                     call iw_cell_right(string(dev(ii) * bohrtoa,'f',decimal=5))
               end if
            end do
         end do
         call ImGuiListClipper_End(clipper)
         call ImGuiListClipper_destroy(clipper)
         call w%table_write_end(itable_atoms,"Atoms of " // system_label(w%cs,w%cs%pair(1)) //&
            " matched to those of " // system_label(w%cs,w%cs%pair(2)) // ", " // how)
         call igEndTable()
      end if

    end subroutine atoms_table

    !> Ask for the PNG file of plot ipl (iplot_*), at its size in the
    !> window.
    subroutine ask_png(ipl)
      integer, intent(in) :: ipl

      integer :: idum

      w%cs%pngplot = ipl
      w%smap%szmap = w%cs%plotsize(:,ipl)
      w%okfile = okfile_default(0,trim(merge("compare_heat_map","compare_pair    ",ipl == iplot_heat)),"png")
      idum = stack_create_window(wintype_dialog,.true.,wpurp_dialog_savemapfile,idparent=w%id,orraise=-1)

    end subroutine ask_png

  end subroutine draw_compare

  !> Draw the overlay of the blocking job of the compare structures
  !> window (run_compare).
  module subroutine block_compare(w)
    use utils, only: iw_wait_overlay
    use tools_io, only: string
    use param, only: newline
    class(window), intent(inout), target :: w

    character(len=:), allocatable :: info

    character(len=:), allocatable :: title

    if (w%cs%pending_kind == cmpjob_pair) then
       title = "Matching the atoms..."
       info = "Molecules: " // system_label(w%cs,w%cs%pair(1)) // " and " //&
          system_label(w%cs,w%cs%pair(2)) // newline //&
          "Method:    " // method_name(w%cs%cmp%imethod_used)
    elseif (w%cs%pending_kind == cmpjob_xtal) then
       title = "Matching the atoms..."
       info = "Crystals: " // system_label(w%cs,w%cs%pair(1)) // " and " //&
          system_label(w%cs,w%cs%pair(2))
    else
       title = "Comparing the structures..."
       info = ""
       if (allocated(w%cs%pending)) then
          info = "Systems: " // string(size(w%cs%pending,1)) // newline
          if (allocated(w%cs%pending_pat)) &
             info = info // "Patterns: " // string(size(w%cs%pending_pat,1)) // newline
          info = info // "Method:  " // method_name(w%cs%pending_method)
       end if
    end if
    call iw_wait_overlay(title,info,.true.)

  end subroutine block_compare

  !> Run the blocking job of the compare structures window: match the
  !> atoms of the pair of molecules chosen, if that is the job
  !> (pair_update), or compare
  !> the systems taken when Calculate was pressed with the settings of
  !> the form. Only the pairs with one system of each table are
  !> compared, or the unique structures are found. The results on the
  !> screen are kept if the calculation is cancelled, and dropped if it
  !> fails. With two molecules and the rms of the atomic positions,
  !> the main view shows the first. Two crystals with the
  !> variable-cell method: the Against crystal is the reference
  !> and the Compare crystal is deformed; the job searches for the
  !> cell of the second, then compares the powder patterns of the
  !> reference, the second crystal and the second crystal in the cell
  !> it found. The patterns taken with the systems (lists of peaks of
  !> the powder diffraction window, chosen in the Against table) are
  !> the first structures of the comparison: each is at its own
  !> wavelength, the patterns of the crystals are calculated at that
  !> wavelength if all have the same, and the 2*theta range is the
  !> part of the range of the form that all of them cover (the
  !> comparison kernel sees to both). A pattern
  !> and a crystal with the variable-cell method: the pattern is the
  !> reference.
  module subroutine run_compare(w)
    use systems, only: sys, sysc, sys_init
    use gui_main, only: begin_cancellable, end_cancellable
    use crystalmod, only: crystal, xrpd_peaklist, gaussian_compare, xrpd_maxfeval_def_quick,&
       xrpd_besteps_def_quick, xrpd_maxfeval_def_safe, xrpd_besteps_def_safe, xrpd_vcmode_local,&
       xrpd_vcmode_global
    use crystalseedmod, only: crystalseed
    use types, only: realloc
    use param, only: isformat_r_derived
    class(window), intent(inout), target :: w

    integer :: i, k, ns, nsy, npk, nc, nmsg, imode, maxfeval, iop, ikind, iref, na, nb, ka, kb
    integer*8 :: tick(2), tickrate
    real*8 :: telap
    integer, allocatable :: isys(:), rev(:)
    logical :: cancelled, samesys, isvc
    logical, allocatable :: seta(:), setb(:)
    real*8 :: vcdiff, besteps, vclim(2), opeps, lamvc
    type(crystal), allocatable :: c(:)
    type(struct_comparison) :: cmp
    type(xrpd_peaklist) :: p2
    type(compare_pattern), allocatable :: pat(:)
    type(xrpd_peaklist), allocatable :: pks(:)
    character(len=:), allocatable :: pkfile(:)
    real*8, allocatable :: mdiff(:,:), mf(:,:), mfx(:,:), mt(:)
    type(xrpd_peaklist), allocatable :: mpk(:)
    real*4, allocatable :: mtd(:,:)
    type(crystalseed) :: seed
    type(vstring), allocatable :: msg(:)
    character(len=:), allocatable :: errmsg

    ! the atoms of the pair of molecules chosen (pair_update)
    if (w%cs%pending_kind == cmpjob_pair) then
       w%cs%pending_kind = 0
       call begin_cancellable()
       call pair_molecules(w%cs)
       w%cs%molcancel = end_cancellable()
       return
    end if

    ! the pair of crystals chosen, for the overlay (xtal_update)
    if (w%cs%pending_kind == cmpjob_xtal) then
       w%cs%pending_kind = 0
       call begin_cancellable()
       call pair_crystals(w%cs)
       w%cs%xm%cancelled = end_cancellable()
       return
    end if

    w%cs%pending_kind = 0
    if (.not.allocated(w%cs%pending)) return
    w%errmsg = ""

    ! the structures: the patterns, then the systems (isys: zero for
    ! a pattern), all of which must still be there
    nsy = size(w%cs%pending,1)
    npk = 0
    if (allocated(w%cs%pending_pat)) then
       call move_alloc(w%cs%pending_pat,pat)
       npk = size(pat,1)
    end if
    ns = npk + nsy
    allocate(isys(ns),seta(ns),setb(ns))
    isys = 0
    do i = 1, nsy
       isys(npk+i) = w%cs%pending(i)%get(sys_init)
    end do
    deallocate(w%cs%pending)
    ! (and the table each was chosen in: taken with them; a pattern
    ! is in the Against table)
    seta(1:npk) = .false.
    setb(1:npk) = .true.
    seta(npk+1:ns) = w%cs%pending_a
    setb(npk+1:ns) = w%cs%pending_b
    deallocate(w%cs%pending_a,w%cs%pending_b)
    if (any(isys(npk+1:ns) == 0)) then
       w%cs%done = .false.
       w%errmsg = "Some of the systems are no longer available"
       return
    end if

    ! what is done with them: the unique structures are found, or the
    ! pairs with one structure of each table are compared. One
    ! structure against several: it is the reference of the result.
    ! Two crystals with the variable-cell method: the search for the
    ! cell is made here, with the reference (Against) first and the
    ! crystal that is deformed (Compare) second; if both are in both
    ! tables, in their order. A pattern and a crystal: they are in
    ! that order already
    na = count(seta)
    nb = count(setb)
    iop = iop_all
    iref = 0
    isvc = .false.
    if (w%cs%pending_unique) then
       iop = iop_unique
    else
       isvc = (w%cs%pending_method == icompare_vc .and. ns == 2)
       if (isvc .and. .not.(setb(1) .and. seta(2))) isys = isys(2:1:-1)
       if (.not.isvc .and. max(na,nb) > 1 .and. (na == 1 .or. nb == 1)) then
          iop = iop_one
          do i = 1, ns
             if (merge(setb(i),seta(i),nb == 1)) iref = i
          end do
       end if
       if (.not.isvc .and. .not.all(seta .and. setb)) then
          cmp%seta = seta
          cmp%setb = setb
       end if
    end if

    ! the settings of the comparison. The end of the range and the
    ! peak width are those of the RDF if that is the method, or the
    ! method the molecular comparison falls back to
    cmp%ismol = w%cs%pending_ismol
    cmp%imethod = w%cs%pending_method
    cmp%savetime = .true.
    if (cmp%imethod == icompare_vc) cmp%imethod = icompare_gpwdf
    cmp%noh = w%cs%noh
    call radiation_options(w%cs,npk > 0,cmp)
    cmp%alpha = w%cs%alpha
    cmp%amd_norm = w%cs%amdnorm
    cmp%sigma = w%cs%sigma
    if (cmp%ismol .or. cmp%imethod == icompare_rdf) then
       ! (distances, not angles)
       cmp%xend = w%cs%rend / bohrtoa
       cmp%sigma = w%cs%rsigma / bohrtoa
    end if

    ! the search for the cell (variable cell)
    imode = xrpd_vcmode_global
    maxfeval = xrpd_maxfeval_def_quick
    besteps = xrpd_besteps_def_quick
    if (w%cs%vcsearch == 1) then
       maxfeval = xrpd_maxfeval_def_safe
       besteps = xrpd_besteps_def_safe
    elseif (w%cs%vcsearch == 2) then
       imode = xrpd_vcmode_local
    end if
    vclim = (/w%cs%vcelong / 100d0,w%cs%vcang/)
    ! (otherwise: one search for each pair, by the kernel)
    if (w%cs%pending_method == icompare_vc .and. .not.isvc) then
       cmp%vcmode = imode
       cmp%vc_maxfeval = maxfeval
       cmp%vc_besteps = besteps
       cmp%vc_max_elong = vclim(1)
       cmp%vc_max_ang = vclim(2)
    end if

    ! the comparison works on copies of the structures (it removes
    ! their hydrogens, if asked to). Variable cell: the third is the
    ! second crystal, for now in its own cell
    nc = ns
    if (isvc) nc = 3
    allocate(c(nc),msg(10),rev(nc))
    rev = -1
    do i = 1, ns
       if (isys(i) > 0) then
          c(i) = sys(isys(i))%c
          rev(i) = sysc(isys(i))%rev_geometry
       end if
    end do
    if (isvc) then
       c(3) = c(2)
       rev(3) = rev(2)
    end if
    nmsg = 0
    call begin_cancellable()
    call system_clock(tick(1),tickrate)
    ! (the lists of peaks of the patterns, with their names as labels)
    k = 1
    do i = 1, npk
       k = max(k,len(pat(i)%name))
    end do
    allocate(character(len=k) :: pkfile(nc))
    allocate(pks(nc))
    pkfile = ""
    do i = 1, npk
       pkfile(i) = pat(i)%name
       pks(i) = pat(i)%pk
    end do
    call cmp%setup(c,errmsg,pkfile,pks)
    call collect_warnings()
    ! (unique structures: the threshold for the kind of difference of
    ! the method that is used; the kernel compares distances in bohr)
    opeps = 0d0
    if (iop == iop_unique .and. len_trim(errmsg) == 0) then
       ikind = threshold_kind(cmp%imethod_used)
       opeps = w%cs%reps(ikind)
       cmp%epsreduce = opeps
       if (ikind == 2) cmp%epsreduce = opeps / bohrtoa
    end if
    if (isvc .and. len_trim(errmsg) == 0) then
       ! the cell of the second crystal that makes its pattern match
       ! the pattern of the reference best (a list of peaks: the one
       ! the comparison has, back at its own wavelength)
       lamvc = cmp%lambda_used
       if (cmp%ispeaks(1)) then
          lamvc = cmp%pklambda(1)
          p2 = cmp%pk(1)
          call p2%change_lambda(xrpd_lambda_def,lamvc)
       else
          call p2%from_crystal(c(1),cmp%th2ini_used,cmp%xend_used,cmp%lambda_used,cmp%fpol_used,&
             .false.,.false.,errmsg)
       end if
       if (len_trim(errmsg) == 0) &
          call gaussian_compare(c(2),p2,imode,vcdiff,errmsg,seedout=seed,verbose0=.false.,&
          alpha0=cmp%alpha,lambda0=lamvc,fpol0=cmp%fpol_used,maxfeval0=maxfeval,&
          besteps0=besteps,max_elong_def0=vclim(1),max_ang_def0=vclim(2),sigma0=cmp%sigma)
       if (len_trim(errmsg) == 0) call c(3)%struct_new(seed,errmsg)
    end if
    if (len_trim(errmsg) == 0) then
       call cmp%descriptors(c,errmsg)
       call collect_warnings()
    end if
    if (len_trim(errmsg) == 0) then
       call cmp%matrix(c,errmsg)
       call collect_warnings()
    end if
    call system_clock(tick(2))
    ! (seconds of the whole comparison)
    telap = real(tick(2) - tick(1),8) / real(max(tickrate,1_8),8)
    cancelled = end_cancellable()

    if (cancelled) then
       w%errmsg = "The calculation was cancelled"
       return
    end if
    w%cs%done = .false.
    if (len_trim(errmsg) > 0) then
       w%errmsg = "The comparison failed: " // errmsg
       return
    end if

    ! the results, with the names the systems have now
    samesys = .false.
    if (allocated(w%cs%sref)) then
       if (size(w%cs%sref,1) == ns) then
          samesys = .true.
          do i = 1, ns
             if (isys(i) > 0) then
                if (.not.w%cs%sref(i)%is(isys(i),sys_init)) samesys = .false.
             else
                if (w%cs%id(i) /= -pat(i)%id) samesys = .false.
             end if
          end do
       end if
    end if
    ! (the large arrays are moved, not copied: the matrix and the
    ! patterns can take hundreds of MB)
    call move_alloc(cmp%diff,mdiff)
    call move_alloc(cmp%f,mf)
    call move_alloc(cmp%fx,mfx)
    call move_alloc(cmp%t,mt)
    call move_alloc(cmp%pk,mpk)
    call move_alloc(cmp%tdiff,mtd)
    w%cs%cmp = cmp
    call move_alloc(mdiff,w%cs%cmp%diff)
    call move_alloc(mf,w%cs%cmp%f)
    call move_alloc(mfx,w%cs%cmp%fx)
    call move_alloc(mt,w%cs%cmp%t)
    call move_alloc(mpk,w%cs%cmp%pk)
    call move_alloc(mtd,w%cs%cmp%tdiff)
    ! (the rows and the columns of the matrix: the structures of the
    ! Compare and of the Against table, or all of them)
    if (allocated(cmp%seta)) then
       w%cs%irow = pack((/(i,i=1,ns)/),seta)
       w%cs%icol = pack((/(i,i=1,ns)/),setb)
    else
       w%cs%irow = (/(i,i=1,ns)/)
       w%cs%icol = w%cs%irow
    end if
    if (allocated(w%cs%id)) deallocate(w%cs%id)
    if (allocated(w%cs%name)) deallocate(w%cs%name)
    if (allocated(w%cs%sref)) deallocate(w%cs%sref)
    allocate(w%cs%id(nc),w%cs%name(nc),w%cs%sref(nc))
    do i = 1, ns
       if (isys(i) > 0) then
          w%cs%id(i) = isys(i)
          w%cs%name(i)%s = trim(sysc(isys(i))%seed%name)
          call w%cs%sref(i)%set(isys(i))
       else
          ! (a pattern: no system)
          w%cs%id(i) = -pat(i)%id
          w%cs%name(i)%s = pat(i)%name
       end if
    end do
    ! (the geometry of the systems that was compared, to know if they
    ! changed afterwards)
    call move_alloc(rev,w%cs%rev)
    ! (the patterns, for the profile in the plot of a pair)
    call move_alloc(pat,w%cs%pat)
    ! (variable cell: the difference found by the search, the two
    ! cells, and the crystal in the new cell with all its atoms)
    w%cs%isvc = isvc
    w%cs%vcsref = sys_ref()
    if (isvc) then
       w%cs%id(3) = isys(2)
       w%cs%name(3)%s = w%cs%name(2)%s // " (deformed)"
       call w%cs%sref(3)%set(isys(2))
       w%cs%vcdiff = max(vcdiff,0d0)
       w%cs%vccell(1:3,1) = c(2)%aa
       w%cs%vccell(4:6,1) = c(2)%bb
       w%cs%vccell(1:3,2) = seed%aa
       w%cs%vccell(4:6,2) = seed%bb
       w%cs%vclim = vclim
       call sys(isys(2))%c%makeseed(w%cs%vcseed,.false.)
       w%cs%vcseed%useabr = 1
       w%cs%vcseed%aa = seed%aa
       w%cs%vcseed%bb = seed%bb
       ! (not the file the crystal came from: saving the new system
       ! asks for a file name, and restoring it uses this seed)
       w%cs%vcseed%file = ""
       w%cs%vcseed%isformat = isformat_r_derived
    end if
    ! (the molecules, to match the atoms of the pair chosen afterwards)
    if (allocated(w%cs%mol)) deallocate(w%cs%mol)
    if (method_isrms(cmp%imethod_used)) call move_alloc(c,w%cs%mol)
    w%cs%nmsg = nmsg
    call move_alloc(msg,w%cs%msg)
    w%cs%done = .true.
    ! (the estimates of the time for this method follow this one, if
    ! it was long enough to tell and all its pairs were compared)
    if (iop /= iop_unique .and. w%cs%pending_cost > 0d0 .and. telap > cost_mincal .and.&
       (w%cs%pending_method == icompare_vc .or. cmp%imethod_used == w%cs%pending_method)) &
       cost_scale(w%cs%pending_method) = min(max(telap / w%cs%pending_cost,1d-1),1d1)
    ! (the heat map is made again; for other systems, the differences
    ! are shown as the heat map if they are many)
    w%cs%gen = w%cs%gen + 1
    if (.not.samesys) w%cs%resview = merge(iview_heat,iview_table,&
       max(size(w%cs%irow,1),size(w%cs%icol,1)) > compare_maxtable_def)
    ! (one against several: the reference is that one)
    w%cs%op = iop
    w%cs%opeps = opeps
    if (w%cs%op == iop_one) then
       w%cs%iref = iref
       w%cs%reftop = .true.
    end if

    ! the pair in the plot: the one it had if the systems are the
    ! same, the first pair for two structures, or none yet
    if (.not.samesys) w%cs%pair = 0
    ! (a structure alone has a plot, but nothing to match; and the
    ! pair is a point of the matrix in either order, or the reference
    ! of one against several alone)
    if (all(w%cs%pair > 0)) then
       call pair_cell(w%cs,w%cs%pair(1),w%cs%pair(2),ka,kb)
       if (ka == 0) call pair_cell(w%cs,w%cs%pair(2),w%cs%pair(1),ka,kb)
       if (w%cs%pair(1) == w%cs%pair(2) .and. method_isrms(cmp%imethod_used)) then
          w%cs%pair = 0
       elseif (w%cs%pair(1) == w%cs%pair(2) .and. iop == iop_one) then
          if (w%cs%pair(1) /= iref) w%cs%pair = 0
       elseif (ka == 0) then
          w%cs%pair = 0
       end if
    end if
    if (ns == 2 .and. any(w%cs%pair == 0)) w%cs%pair = pair_ordered(w%cs,1,2)
    ! (the one of the Against table first, also in a pair kept from
    ! the last comparison: two molecules or two crystals, the second
    ! is drawn on the first)
    if (all(w%cs%pair > 0)) w%cs%pair = pair_ordered(w%cs,w%cs%pair(1),w%cs%pair(2))
    ! (unique structures: only a repeat and its unique structure, which
    ! is the first of two molecules, or a structure alone; two
    ! structures are the pair whatever they are)
    if (w%cs%op == iop_unique .and. ns > 2 .and. all(w%cs%pair > 0) .and. w%cs%pair(1) /= w%cs%pair(2)) then
       if (cmp%irepeat(w%cs%pair(2)) /= w%cs%pair(1) .and. (cmp%irepeat(w%cs%pair(1)) /= w%cs%pair(2) .or.&
          method_isrms(cmp%imethod_used))) w%cs%pair = 0
    end if
    if (isvc) w%cs%pair = (/1,3/)
    w%cs%pairkey = 0
    w%cs%xm%key = 0
    if (allocated(w%cs%pc)) deallocate(w%cs%pc)
    if (allocated(w%cs%moldev)) deallocate(w%cs%moldev)
    ! (the atoms of a pair of molecules are matched here, or in a job
    ! of their own if that may take long. Two molecules: the second is
    ! drawn on the first)
    if (method_isrms(cmp%imethod_used)) then
       call pair_update(w)
       if (ns == 2 .and. all(w%cs%pair > 0)) call view_system(w%cs%sref(w%cs%pair(1)))
    elseif (w%cs%overlay .and. xtal_pair(w%cs)) then
       ! (two crystals: likewise, matched in the next frame)
       if (ns == 2) call view_system(w%cs%sref(w%cs%pair(1)))
    end if

  contains
    !> Keep the warnings from the last stage of the comparison. The
    !> other messages repeat the settings of the form.
    subroutine collect_warnings()
      integer :: im

      do im = 1, cmp%nmsg
         if (.not.cmp%msgwarn(im)) cycle
         if (nmsg == size(msg,1)) call realloc(msg,2*nmsg)
         nmsg = nmsg + 1
         msg(nmsg)%s = "Warning: " // cmp%msg(im)%s
      end do

    end subroutine collect_warnings

  end subroutine run_compare

  !> Choose patterns of the powder diffraction window in the Against
  !> table of the compare structures window, which is opened if it
  !> is not and comes to the front: the patterns with ids idpat of
  !> the window with unique id uidpw, in addition to those chosen
  !> now if keep. The form is set to compare crystals with a method
  !> that takes patterns: the one the user chose, if it is one of
  !> them, and otherwise the variable-cell one, or the fixed-cell
  !> one if that cannot run. If the user has not changed the tables,
  !> the patterns are all there is in the Against table (sel_update).
  module subroutine compare_take_patterns(uidpw,idpat,keep)
    use crystalmod, only: gaussian_compare_available
    integer*8, intent(in) :: uidpw
    integer, intent(in) :: idpat(:)
    logical, intent(in) :: keep

    integer :: i, iw, imethod

    iw = stack_create_window(wintype_compare,.true.,orraise=-1)
    if (iw <= 0) return
    associate(cs => win(iw)%cs)
      ! crystals, against the patterns
      cs%kind = 0
      cs%kindauto = .false.
      cs%unique = .false.
      cs%secsys%open = .true.
      imethod = method_requested(cs,.false.)
      if (cs%icrysauto .or. (imethod /= icompare_gpwdf .and. imethod /= icompare_vc)) then
         ! (met_crys starts at zero)
         imethod = icompare_gpwdf
         if (gaussian_compare_available()) imethod = icompare_vc
         cs%icrys = findloc(met_crys,imethod,dim=1) - 1
      end if

      ! the patterns
      call pat_owner(cs,uidpw)
      if (.not.keep) cs%selpat = cs%selpat(1:0)
      do i = 1, size(idpat,1)
         if (.not.any(cs%selpat == idpat(i))) cs%selpat = (/cs%selpat,idpat(i)/)
      end do
    end associate

  end subroutine compare_take_patterns

  !xx! private procedures

  !> The comparison method chosen in the form cs: the one in the combo
  !> for molecules (ismol) or for crystals.
  function method_requested(cs,ismol) result(imethod)
    type(compare_state), intent(in) :: cs
    logical, intent(in) :: ismol
    integer :: imethod

    if (ismol) then
       imethod = met_mol(max(min(cs%imol,ubound(met_mol,1)),0))
    else
       imethod = met_crys(max(min(cs%icrys,ubound(met_crys,1)),0))
    end if

  end function method_requested

  !> The method of the results in cs, to name it: the variable-cell
  !> comparison if the cell was searched (for two crystals, or for
  !> every pair), or the method the kernel used.
  function result_method(cs) result(imethod)
    type(compare_state), intent(in) :: cs
    integer :: imethod

    imethod = cs%cmp%imethod_used
    if (cs%isvc .or. cs%cmp%vcmode /= xrpd_vcmode_sp) imethod = icompare_vc

  end function result_method

  !> Name of comparison method imethod (icompare_*).
  function method_name(imethod) result(str)
    integer, intent(in) :: imethod
    character(len=:), allocatable :: str

    if (imethod == icompare_gpwdf) then
       str = "Gaussian powder patterns (GPWDF)"
    elseif (imethod == icompare_powder) then
       str = "Powder patterns (de Gelder)"
    elseif (imethod == icompare_rdf) then
       str = "Radial distribution functions (RDF)"
    elseif (imethod == icompare_amd) then
       str = "Average minimum distances (AMD)"
    elseif (imethod == icompare_emd) then
       str = "Powder patterns, earth mover's distance (EMD)"
    elseif (imethod == icompare_vc) then
       str = "Gaussian powder patterns, variable cell (VC-GPWDF)"
    elseif (imethod == icompare_ullmann) then
       str = "Graph matching (Ullmann)"
    elseif (imethod == icompare_umeyama) then
       str = "Graph matching (Umeyama)"
    elseif (imethod == icompare_sorted) then
       str = "Same atom order"
    else
       str = ""
    end if

  end function method_name

  !> Short name of comparison method imethod (icompare_*), for the
  !> lines with no room for its name.
  function method_short(imethod) result(str)
    integer, intent(in) :: imethod
    character(len=:), allocatable :: str

    if (imethod == icompare_gpwdf) then
       str = "GPWDF"
    elseif (imethod == icompare_powder) then
       str = "de Gelder"
    elseif (imethod == icompare_rdf) then
       str = "RDF"
    elseif (imethod == icompare_amd) then
       str = "AMD"
    elseif (imethod == icompare_emd) then
       str = "EMD"
    elseif (imethod == icompare_vc) then
       str = "VC-GPWDF"
    elseif (imethod == icompare_ullmann) then
       str = "Ullmann"
    elseif (imethod == icompare_umeyama) then
       str = "Umeyama"
    elseif (imethod == icompare_sorted) then
       str = "Same atom order"
    else
       str = ""
    end if

  end function method_short

  !> The line that heads the result of the last comparison in cs: the
  !> method that gave it and the quantity it calculated, with its
  !> units as the window shows it. long: the full name of the method
  !> (for the tables written out), not the short one.
  function result_quantity(cs,long) result(str)
    type(compare_state), intent(in) :: cs
    logical, intent(in), optional :: long
    character(len=:), allocatable :: str

    logical :: long_

    long_ = .false.
    if (present(long)) long_ = long
    if (long_) then
       str = method_name(result_method(cs))
    else
       str = method_short(result_method(cs))
    end if
    str = str // ": " // quantity_name(cs%cmp%imethod_used)

  end function result_quantity

  !> The difference x between two structures of the last comparison
  !> in cs, given by comparison method imethod, on a line of its own:
  !> the method that gave it, the value and its units as the window
  !> shows them.
  function result_value(cs,imethod,x) result(str)
    type(compare_state), intent(in) :: cs
    integer, intent(in) :: imethod
    real*8, intent(in) :: x
    character(len=:), allocatable :: str

    str = method_short(result_method(cs)) // ": " // value_string(imethod,x)
    if (value_nomatch(imethod,x)) then
       continue
    elseif (method_isrms(imethod)) then
       str = str // " Å (RMS of the atomic positions)"
    elseif (imethod == icompare_amd) then
       str = str // " Å"
    elseif (imethod == icompare_emd) then
       str = str // "°"
    else
       str = str // " (0 = equal, 1 = maximum)"
    end if

  end function result_value

  !> Whether comparison method imethod gives the rms of the atomic
  !> positions of two molecules.
  function method_isrms(imethod) result(isrms)
    integer, intent(in) :: imethod
    logical :: isrms

    isrms = (imethod == icompare_ullmann .or. imethod == icompare_umeyama .or.&
       imethod == icompare_sorted)

  end function method_isrms

  !> The quantity that comparison method imethod calculates, with its
  !> units as the window shows it.
  function quantity_name(imethod) result(str)
    integer, intent(in) :: imethod
    character(len=:), allocatable :: str

    if (method_isrms(imethod)) then
       str = "RMS of the atomic positions (Å)"
    elseif (imethod == icompare_amd) then
       str = "Difference (Å)"
    elseif (imethod == icompare_emd) then
       str = "Difference (°)"
    else
       str = "Difference (0 = equal, 1 = maximum)"
    end if

  end function quantity_name

  !> The difference x between two structures given by comparison
  !> method imethod, as the window shows it: distances in angstrom.
  function value_string(imethod,x) result(str)
    use tools_io, only: string
    integer, intent(in) :: imethod
    real*8, intent(in) :: x
    character(len=:), allocatable :: str

    if (value_nomatch(imethod,x)) then
       str = "no match"
    elseif (method_isrms(imethod)) then
       str = string(x * bohrtoa,'f',decimal=5)
    elseif (imethod == icompare_amd) then
       str = string(x * bohrtoa,'f',decimal=5)
    elseif (imethod == icompare_emd) then
       str = string(x,'f',decimal=5)
    else
       str = string(x,'f',decimal=6)
    end if

  end function value_string

  !> Whether the difference x between two structures given by
  !> comparison method imethod means that they could not be compared:
  !> no sequence of atoms matches the bonds of both molecules.
  function value_nomatch(imethod,x) result(nomatch)
    integer, intent(in) :: imethod
    real*8, intent(in) :: x
    logical :: nomatch

    nomatch = method_isrms(imethod) .and. (x > 1d-3 * huge(1d0))

  end function value_nomatch

  !> The name of structure i of the last comparison in cs: the id of
  !> its system and its name, or the name of its pattern.
  function system_label(cs,i) result(str)
    use tools_io, only: string
    type(compare_state), intent(in) :: cs
    integer, intent(in) :: i
    character(len=:), allocatable :: str

    if (cs%id(i) > 0) then
       str = string(cs%id(i)) // ": " // cs%name(i)%s
    else
       str = cs%name(i)%s
    end if

  end function system_label

  !> The short name of structure i of the last comparison in cs: the
  !> id of its system or, for a pattern, which has none, its name.
  function system_id(cs,i) result(str)
    use tools_io, only: string
    type(compare_state), intent(in) :: cs
    integer, intent(in) :: i
    character(len=:), allocatable :: str

    if (cs%id(i) > 0) then
       str = string(cs%id(i))
    else
       str = cs%name(i)%s
    end if

  end function system_id

  !> Make the curves of the plot for the pair of structures chosen in
  !> cs (cs%pc, one structure if both are the same; none if the
  !> method has nothing to plot for them): the functions the last
  !> comparison compared, with the distances in angstrom. Behind them,
  !> the measured profile of a pattern that has one, less its
  !> background, with the strongest peak fitted to it as high as in
  !> the plot. A new pair also sets the axes of the plot to show its
  !> curves.
  subroutine pair_curves(cs)
    use utils, only: iw_plotcurve, iw_plotkind_line, iw_plotkind_sticks
    use crystalmod, only: xrpd_th2_change_lambda
    use tools_io, only: string
    use param, only: pi
    type(compare_state), intent(inout) :: cs

    integer :: k, nk, nc, np, ids(3), icol(3)
    real*8 :: xfac, yfac
    real*8, allocatable :: x(:), y(:), xs(:), ys(:)
    character(len=:), allocatable :: label
    type(iw_plotcurve) :: pc(6), pp(3)
    type(iw_plotcurve), allocatable :: aux(:)

    nc = 0
    np = 0
    if (any(cs%pairkey /= cs%pair)) cs%pairfit = .true.
    cs%pairkey = cs%pair

    ! the units of the plot (the square of the rdf still integrates
    ! to one against the distance in angstrom)
    xfac = 1d0
    yfac = 1d0
    if (cs%cmp%imethod_used == icompare_rdf) then
       xfac = bohrtoa
       yfac = 1d0 / sqrt(bohrtoa)
    elseif (cs%cmp%imethod_used == icompare_amd) then
       yfac = bohrtoa
    end if

    ! the structures in the plot and their colors (variable cell: the
    ! deformed crystal in its original cell, behind the reference and
    ! the crystal in the cell that was found)
    nk = 2
    ids(1:2) = cs%pair
    icol = (/1,2,3/)
    if (cs%pair(1) == cs%pair(2)) nk = 1
    if (cs%isvc) then
       nk = 3
       ids = (/2,1,3/)
       icol = (/3,1,2/)
    end if
    do k = 1, nk
       call cs%cmp%curve(ids(k),x,y,xs,ys)
       ! (the line and the sticks of a structure are one legend entry)
       label = system_label(cs,ids(k)) // "##comparecurve" // string(k)
       call add_curve(iw_plotkind_line,x,y)
       call add_curve(iw_plotkind_sticks,xs,ys)
       call add_profile()
    end do
    ! (the profiles first: they are drawn behind the rest)
    allocate(aux(np+nc))
    aux(1:np) = pp(1:np)
    aux(np+1:np+nc) = pc(1:nc)
    call move_alloc(aux,cs%pc)

  contains
    !> Add the curve with points xx, yy and kind ikind (iw_plotkind_*)
    !> for structure k of the pair, if it has any points.
    subroutine add_curve(ikind,xx,yy)
      integer, intent(in) :: ikind
      real*8, intent(in) :: xx(:), yy(:)

      if (size(xx,1) == 0) return
      nc = nc + 1
      pc(nc)%label = label
      pc(nc)%kind = ikind
      pc(nc)%rgb = pair_rgb(:,icol(k))
      pc(nc)%x = xx * xfac
      pc(nc)%y = yy * yfac

    end subroutine add_curve

    !> Add the measured profile of structure k of the pair, if it is a
    !> pattern that has one: the part in the range of the comparison,
    !> at its wavelength. The strongest of the peaks fitted to it in
    !> that range, which are in the units of the profile, is as high
    !> as the highest stick (ys). Peaks of another width do not reach
    !> their sticks: a stick is the area of its peak.
    subroutine add_profile()
      integer :: i, n, km
      real*8 :: top
      real*8, allocatable :: xp(:), xk(:)
      logical, allocatable :: inr(:), ink(:)

      i = ids(k)
      if (cs%id(i) >= 0 .or. size(ys,1) == 0) return
      associate(pt => cs%pat(i), lo => cs%cmp%th2ini_used, hi => cs%cmp%xend_used)
        n = pt%pk%npeak
        if (size(pt%x,1) == 0 .or. n == 0 .or. .not.pt%pk%havepeakshape) return

        ! the angles at the wavelength of the comparison (one that is
        ! not reached comes back negative)
        allocate(xp(size(pt%x,1)),xk(n))
        call xrpd_th2_change_lambda(pt%x,pt%pk%lambda,cs%cmp%lambda_used,xp)
        call xrpd_th2_change_lambda(pt%pk%th2(1:n),pt%pk%lambda,cs%cmp%lambda_used,xk)
        inr = (xp >= lo .and. xp <= hi)
        ink = (xk >= lo .and. xk <= hi .and. pt%pk%fwhm(1:n) > 0d0)
        if (.not.any(inr) .or. .not.any(ink)) return

        ! the top of the strongest peak (a pseudo-Voigt function)
        km = maxloc(pt%pk%ip(1:n),1,mask=ink)
        top = pt%pk%ip(km) * (pt%pk%cgau(km) * 2d0 * sqrt(log(2d0) / pi) +&
           (1d0 - pt%pk%cgau(km)) * 2d0 / pi) / pt%pk%fwhm(km)
        if (.not.(top > 0d0)) return

        np = np + 1
        pp(np)%label = cs%name(i)%s // " (measured)##compareprofile" // string(k)
        pp(np)%kind = iw_plotkind_line
        pp(np)%rgb = (1._c_float - profile_grey) * pair_rgb(:,icol(k)) + profile_grey * pair_rgb(:,3)
        pp(np)%x = pack(xp,inr)
        pp(np)%y = pack(pt%y,inr) * (maxval(ys) / top)
      end associate

    end subroutine add_profile

  end subroutine pair_curves

  !> The labels of the axes in the plot of a pair for comparison
  !> method imethod, and the corner of its legend (legendloc), where
  !> the curves leave room: the average minimum distances grow with
  !> the neighbor.
  subroutine pair_axes(imethod,xlabel,ylabel,legendloc)
    integer, intent(in) :: imethod
    character(len=:), allocatable, intent(out) :: xlabel, ylabel
    integer(c_int), intent(out) :: legendloc

    legendloc = ImPlotLocation_NorthEast
    if (imethod == icompare_amd) legendloc = ImPlotLocation_SouthEast
    if (imethod == icompare_rdf) then
       xlabel = "Distance (Å)"
       ylabel = "RDF"
    elseif (imethod == icompare_amd) then
       xlabel = "Neighbor"
       ylabel = "AMD (Å)"
    else
       xlabel = "2θ (°)"
       ylabel = "Intensity"
    end if

  end subroutine pair_axes

  !> Make the cache of the pair chosen in window w (the fit of the
  !> molecules for the rms of the atomic positions, the curves
  !> otherwise) if it belongs to another pair or was dropped. A
  !> matching of the molecules that may take long is left to a
  !> blocking job (run_compare), which can be cancelled.
  subroutine pair_update(w)
    class(window), intent(inout), target :: w

    if (any(w%cs%pair < 1)) return
    if (method_isrms(w%cs%cmp%imethod_used)) then
       if (any(w%cs%pairkey /= w%cs%pair) .or. .not.allocated(w%cs%moldev)) then
          if (pair_slow(w%cs)) then
             ! (nothing matched until the job runs; the request is
             ! made again in the next frame if it fails)
             call pair_clear(w%cs)
             if (w%request_block()) then
                w%cs%pending_kind = cmpjob_pair
             else
                w%cs%pairkey = 0
             end if
          else
             call pair_molecules(w%cs)
          end if
       end if
    else
       if (any(w%cs%pairkey /= w%cs%pair) .or. .not.allocated(w%cs%pc)) call pair_curves(w%cs)
    end if

  end subroutine pair_update

  !> Whether matching the atoms of the pair of molecules chosen in cs
  !> may take long: graph matching (Ullmann, the only method that
  !> stops on a cancel) took longer than pair_job_time for this pair in
  !> the comparison, or its time was not kept.
  function pair_slow(cs) result(slow)
    type(compare_state), intent(in) :: cs
    logical :: slow

    slow = .false.
    if (cs%cmp%imethod_used /= icompare_ullmann) return
    slow = .true.
    if (.not.allocated(cs%cmp%tdiff)) return
    if (any(cs%pair > size(cs%cmp%tdiff,1))) return
    slow = (cs%cmp%tdiff(cs%pair(1),cs%pair(2)) > pair_job_time)

  end function pair_slow

  !> Whether the second molecule of the pair chosen in cs can be drawn
  !> on the first one in the view (ioverlay_*): the overlay draws the
  !> second system as it is now with the fit of the molecules that
  !> were compared, so both systems have to be there with the geometry
  !> they had then.
  function overlay_state(cs) result(iov)
    use systems, only: sysc, sys_init
    type(compare_state), intent(in) :: cs
    integer :: iov

    integer :: k, isys

    iov = ioverlay_closed
    if (.not.allocated(cs%sref) .or. .not.allocated(cs%rev)) return
    if (any(cs%pair < 1) .or. any(cs%pair > size(cs%sref,1)) .or. any(cs%pair > size(cs%rev,1))) return
    do k = 1, 2
       isys = cs%sref(cs%pair(k))%get(sys_init)
       if (isys <= 0) return
    end do
    iov = ioverlay_changed
    do k = 1, 2
       isys = cs%sref(cs%pair(k))%get(sys_init)
       if (sysc(isys)%rev_geometry /= cs%rev(cs%pair(k))) return
    end do
    iov = ioverlay_ok

  end function overlay_state

  !> Whether the pair chosen in cs is a pair of crystals for which the
  !> second can be drawn on the first: two different systems (not
  !> patterns) that were compared as crystals. Systems that are gone
  !> count (overlay_state tells).
  function xtal_pair(cs) result(ok)
    type(compare_state), intent(in) :: cs
    logical :: ok

    ok = .false.
    if (.not.cs%done .or. cs%cmp%ismol .or. method_isrms(cs%cmp%imethod_used)) return
    if (.not.allocated(cs%id) .or. any(cs%pair < 1)) return
    if (any(cs%pair > size(cs%id,1))) return
    if (any(cs%id(cs%pair) <= 0)) return
    ok = (cs%id(cs%pair(1)) /= cs%id(cs%pair(2)))

  end function xtal_pair

  !> Whether the pair section of cs shows the table of the atoms of
  !> two crystals that match, instead of the plot: it was asked for
  !> and the two crystals are matched and drawn one on the other.
  function xtal_atoms_shown(cs) result(shown)
    type(compare_state), intent(in) :: cs
    logical :: shown

    shown = .false.
    if (cs%pairview /= 1 .or. .not.cs%overlay .or. cs%pending_kind == cmpjob_xtal) return
    if (.not.xtal_pair(cs)) return
    if (.not.cs%xm%ok .or. any(cs%xm%key /= cs%pair)) return
    shown = (overlay_state(cs) == ioverlay_ok)

  end function xtal_atoms_shown

  !> Match the pair of crystals chosen in window w for the overlay
  !> (pair_crystals), if it was not matched yet and the two systems are
  !> there as they were compared. Large crystals are left to a
  !> blocking job (run_compare), which can be cancelled.
  subroutine xtal_update(w)
    use systems, only: sys, sys_init
    class(window), intent(inout), target :: w

    integer :: i1, i2

    if (.not.xtal_pair(w%cs)) return
    if (all(w%cs%xm%key == w%cs%pair)) return
    if (w%cs%pending_kind /= 0) return
    if (overlay_state(w%cs) /= ioverlay_ok) return
    i1 = w%cs%sref(w%cs%pair(1))%get(sys_init)
    i2 = w%cs%sref(w%cs%pair(2))%get(sys_init)
    if (max(sys(i1)%c%ncel,sys(i2)%c%ncel) > xtal_job_atoms) then
       ! (the request is made again in the next frame if it fails)
       if (w%request_block()) w%cs%pending_kind = cmpjob_xtal
    else
       call pair_crystals(w%cs)
    end if

  end subroutine xtal_update

  !> Match the pair of crystals chosen in cs (compare_crystal_pair),
  !> for the overlay: how the second system, as it is now, lies on the
  !> first (cs%xm), without the hydrogens if the comparison left them
  !> out. The lattices may differ as much as a search for the cell was
  !> allowed to change them, if there was one. If the crystals cannot
  !> be matched, cs%xm%ok is false and cs%xm%msg says why.
  subroutine pair_crystals(cs)
    use systems, only: sys, sys_init
    use crystalmod, only: compare_crystal_pair, crystal_match_ltol_def, crystal_match_atol_def
    type(compare_state), intent(inout) :: cs

    integer :: i1, i2
    real*8 :: ltol, atol
    integer, allocatable :: perm(:), lvec(:,:)
    character(len=:), allocatable :: errmsg

    cs%xm = compare_xmatch()
    cs%xm%key = cs%pair
    cs%xm%msg = "the two crystals are not there"
    allocate(cs%xm%dev(0),cs%xm%pairs(4,0))
    if (.not.xtal_pair(cs)) return
    if (overlay_state(cs) /= ioverlay_ok) return
    i1 = cs%sref(cs%pair(1))%get(sys_init)
    i2 = cs%sref(cs%pair(2))%get(sys_init)
    cs%xm%msg = "the two structures must be crystals"
    if (sys(i1)%c%ismolecule .or. sys(i2)%c%ismolecule) return

    ltol = crystal_match_ltol_def
    atol = crystal_match_atol_def
    if (cs%isvc) then
       ltol = max(ltol,xtal_vcslack * cs%vclim(1))
       atol = max(atol,xtal_vcslack * cs%vclim(2))
    elseif (cs%cmp%vcmode /= xrpd_vcmode_sp) then
       ltol = max(ltol,xtal_vcslack * cs%cmp%vc_max_elong)
       atol = max(atol,xtal_vcslack * cs%cmp%vc_max_ang)
    end if
    call compare_crystal_pair(sys(i1)%c,sys(i2)%c,cs%xm%ok,cs%xm%rms,cs%xm%dmax,cs%xm%rot,cs%xm%trans,&
       cs%xm%mirror,perm,lvec,cs%xm%dev,errmsg,noh=cs%cmp%noh,ltol=ltol,atol=atol,nsuper=cs%xm%nsuper)
    cs%xm%msg = errmsg
    deallocate(cs%xm%pairs)
    allocate(cs%xm%pairs(4,size(perm,1)))
    cs%xm%pairs(1,:) = perm
    cs%xm%pairs(2:4,:) = lvec

  end subroutine pair_crystals

  !> Clear the match of the pair of molecules in cs: it is made for
  !> the pair chosen now, and the atoms are not matched.
  subroutine pair_clear(cs)
    type(compare_state), intent(inout) :: cs

    cs%pairkey = cs%pair
    cs%molok = .false.
    cs%molcancel = .false.
    if (allocated(cs%molperm)) deallocate(cs%molperm)
    if (allocated(cs%molx)) deallocate(cs%molx)
    if (allocated(cs%moldev)) deallocate(cs%moldev)
    allocate(cs%molperm(0),cs%molx(3,0),cs%moldev(0))

  end subroutine pair_clear

  !> Match the atoms of the pair of molecules chosen in cs, for the
  !> rms of the atomic positions, as the last comparison did: the atom
  !> of the second molecule that corresponds to each atom of the first
  !> (cs%molperm), the atoms of the second molecule moved onto the
  !> first (cs%molx), the rotation and translation that move them
  !> (cs%molrot and cs%moltrans, for the view) and the distance from
  !> each atom of the first to its match (cs%moldev). If the atoms
  !> cannot be matched, cs%molok is false and the lists are empty.
  subroutine pair_molecules(cs)
    use crystalmod, only: compare_molecule_pair
    type(compare_state), intent(inout) :: cs

    integer :: i1, i2, k, n
    real*8 :: rms, mrot(3,3), xcm(3), xcmfit(3)
    integer, allocatable :: perm(:)

    call pair_clear(cs)
    i1 = cs%pair(1)
    i2 = cs%pair(2)
    if (.not.allocated(cs%mol) .or. i1 == i2 .or. min(i1,i2) < 1) return
    if (max(i1,i2) > size(cs%mol,1)) return

    ! the match, in the order of the comparison (the lower index was
    ! its reference): perm is the atom of the higher that corresponds
    ! to each atom of the lower, and molx is the second molecule of the
    ! pair (i2) moved onto the first, in its own atom order (no atoms
    ! if they could not be matched)
    if (i1 < i2) then
       call compare_molecule_pair(cs%mol(i1),cs%mol(i2),cs%cmp%imethod_used,rms,perm,mrot=mrot,&
          xfit2=cs%molx)
       ! (the rotation takes the first argument onto the second)
       mrot = transpose(mrot)
    else
       call compare_molecule_pair(cs%mol(i2),cs%mol(i1),cs%cmp%imethod_used,rms,perm,mrot=mrot,&
          xfit1=cs%molx)
    end if
    n = size(cs%molx,2)
    if (n == 0) return
    deallocate(cs%molperm,cs%moldev)
    allocate(cs%molperm(n),cs%moldev(n))
    if (i1 < i2) then
       cs%molperm = perm
    else
       do k = 1, n
          cs%molperm(perm(k)) = k
       end do
    end if

    associate(c1 => cs%mol(i1), c2 => cs%mol(i2))
      do k = 1, n
         cs%moldev(k) = norm2(cs%molx(:,cs%molperm(k)) - (c1%atcel(k)%r + c1%molx0))
      end do

      ! the rotation and the translation that move the second molecule
      ! onto the first, for the view: the rotation of the match, about
      ! the centers of the matched atoms
      xcm = 0d0
      do k = 1, n
         xcm = xcm + c2%atcel(k)%r + c2%molx0
      end do
      xcm = xcm / real(n,8)
      xcmfit = sum(cs%molx,2) / real(n,8)
      cs%molrot = mrot
      cs%moltrans = xcmfit - matmul(mrot,xcm)
    end associate
    cs%molok = .true.

  end subroutine pair_molecules

  !> Add a system with the second molecule of the pair chosen in the
  !> compare structures window w and its atoms in the order of the
  !> first molecule (pair_molecules); moved onto the first molecule,
  !> if asked to in the form.
  subroutine pair_new_system(w)
    use crystalseedmod, only: crystalseed
    use fragmentmod, only: fragment
    use tools_io, only: string
    use param, only: icrd_cart
    class(window), intent(inout) :: w

    integer :: k, m, n
    integer, allocatable :: is(:), idx(:)
    real*8, allocatable :: xyz(:,:)
    type(fragment) :: fr
    type(crystalseed), allocatable :: seed(:)

    w%okmsg = ""
    if (.not.w%cs%molok .or. .not.allocated(w%cs%mol) .or. any(w%cs%pair < 1)) return

    ! the atoms of the second molecule, in the order of the first
    associate(c2 => w%cs%mol(w%cs%pair(2)))
      n = size(w%cs%molperm,1)
      allocate(xyz(3,n),is(n),idx(n))
      do k = 1, n
         m = w%cs%molperm(k)
         if (w%cs%movenew) then
            xyz(:,k) = w%cs%molx(:,m)
         else
            xyz(:,k) = c2%atcel(m)%r + c2%molx0
         end if
         is(k) = c2%atcel(m)%is
         idx(k) = k
      end do
      call fr%build(c2%nspc,c2%spc(1:c2%nspc),n,xyz,icrd_cart,is,idx,idx,c2%m_x2c)
    end associate

    ! the new system
    allocate(seed(1))
    call seed(1)%from_fragment(fr)
    seed(1)%name = w%cs%name(w%cs%pair(2))%s // " (reordered)"
    call add_new_system(w,seed,"Reordered molecule: system " // string(w%cs%id(w%cs%pair(2))) //&
       " with the atoms in the order of system " // string(w%cs%id(w%cs%pair(1))))

  end subroutine pair_new_system

  !> Add the system in seed(1) to the tree, from the compare
  !> structures window w: the window shows its number and the output
  !> gets the line (what the system is). id, if present: its slot,
  !> zero if it was not added.
  subroutine add_new_system(w,seed,line,id)
    use systems, only: add_systems_from_seeds, launch_initialization_thread
    use crystalseedmod, only: crystalseed
    use tools_io, only: string, uout
    class(window), intent(inout) :: w
    type(crystalseed), allocatable, intent(in) :: seed(:)
    character*(*), intent(in) :: line
    integer, intent(out), optional :: id

    integer, allocatable :: idlist(:)

    if (present(id)) id = 0
    call add_systems_from_seeds(1,seed,idlist=idlist,noselect=.true.)
    call launch_initialization_thread()
    if (size(idlist,1) > 0) then
       if (present(id)) id = idlist(1)
       w%okmsg = "Created system " // string(idlist(1)) // ": " // trim(seed(1)%name)
       write (uout,'(A)') line
    end if

  end subroutine add_new_system

  !> The overlay of the pair (the transient guest of window w, iguest
  !> drawn in the scene of isys) becomes an object of that scene, with
  !> placed saying how it was placed. The overlay is then turned off,
  !> and the editor of the object opens if the main view shows isys.
  subroutine keep_overlay(w,isys,iguest,placed)
    use systems, only: sysc
    type(window), intent(inout) :: w
    integer, intent(in) :: isys, iguest
    character(len=*), intent(in) :: placed

    integer :: id, idum

    call sysc(isys)%sc%keep_transient_guest(w%uid,1,"Overlay of " // trim(sysc(iguest)%seed%name),&
       placed,id)
    if (id <= 0) return
    w%cs%overlay = .false.
    call sysc(isys)%sc%undo_note("Add " // trim(sysc(isys)%sc%rep(id)%name))
    if (win(iwin_view)%isopen .and. win(iwin_view)%isys == isys) &
       idum = stack_create_window(wintype_editrep,.true.,isys=isys,irep=id,idparent=iwin_view,orraise=-1)

  end subroutine keep_overlay

  !> Show the system sref in the main view, if it is still there, and
  !> make it the current system of the tree.
  subroutine view_system(sref)
    use systems, only: sys_ref, sys_init
    type(sys_ref), intent(in) :: sref

    integer :: isys

    isys = sref%get(sys_init)
    if (isys == 0) return
    call win(iwin_view)%select_view(isys)
    call win(iwin_tree)%select_system_tree(isys)

  end subroutine view_system

  !> Draw the result of the variable-cell comparison in window w: the
  !> two crystals, the difference between their powder patterns with
  !> the cell found by the search and with the original cell, and the
  !> two cells of the crystal that was deformed. ttshown is the
  !> tooltip flag of the window.
  subroutine vc_result(w,ttshown)
    use utils, only: iw_text, iw_table_column, iw_table_headers_row, iw_cell_right
    use tools_io, only: string
    use tools_math, only: m_x2c_from_cellpar, det3
    class(window), intent(inout), target :: w
    logical, intent(inout) :: ttshown

    integer, parameter :: itable_cell = 3 ! the table, for table_write_*
    character(len=16), parameter :: rname(7) = (/ character(len=16) :: "a (Å)","b (Å)","c (Å)",&
       "α (°)","β (°)","γ (°)","Volume (Å³)" /)

    integer :: i, k, iwrite
    integer(c_int) :: tflags
    real*8 :: val(7,2), x
    type(ImVec2) :: sz0
    character(len=:), allocatable :: atlim, str
    character(len=:,kind=c_char), allocatable, target :: str1

    call iw_text("Reference")
    call iw_text(system_label(w%cs,1),sameline=.true.)
    call iw_text("Deformed crystal")
    call iw_text(system_label(w%cs,2),sameline=.true.)
    call iw_text(result_value(w%cs,icompare_gpwdf,w%cs%vcdiff))
    call iw_text("Original cell: " // value_string(icompare_gpwdf,w%cs%cmp%diff(1,2)))

    ! the two cells, as the window shows them, and the parameters that
    ! ended at a limit of the search
    do k = 1, 2
       val(1:3,k) = w%cs%vccell(1:3,k) * bohrtoa
       val(4:6,k) = w%cs%vccell(4:6,k)
       val(7,k) = det3(m_x2c_from_cellpar(w%cs%vccell(1:3,k),w%cs%vccell(4:6,k))) * bohrtoa**3
    end do
    ! (the search keeps the angles between 10 and 170 degrees)
    atlim = ""
    do i = 1, 6
       if (i <= 3) then
          x = abs(val(i,2) / val(i,1) - 1d0) / w%cs%vclim(1)
       else
          x = abs(val(i,2) - val(i,1)) / w%cs%vclim(2)
          if (val(i,2) <= 10d0 + 1d-3 * w%cs%vclim(2) .or. val(i,2) >= 170d0 - 1d-3 * w%cs%vclim(2)) x = 1d0
       end if
       if (x >= 1d0 - 1d-3) then
          if (len(atlim) > 0) atlim = atlim // ", "
          atlim = atlim // rname(i)(1:index(rname(i)," ")-1)
       end if
    end do

    tflags = ImGuiTableFlags_None
    tflags = ior(tflags,ImGuiTableFlags_NoSavedSettings)
    tflags = ior(tflags,ImGuiTableFlags_RowBg)
    tflags = ior(tflags,ImGuiTableFlags_Borders)
    tflags = ior(tflags,ImGuiTableFlags_SizingFixedFit)
    str1 = "##comparevccell" // c_null_char
    sz0%x = 0._c_float
    sz0%y = 0._c_float
    if (igBeginTable(c_loc(str1),4,tflags,sz0,0._c_float)) then
       call iw_table_column("Cell",id=0_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
       call iw_table_column("Original",id=1_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
       call iw_table_column("Deformed",id=2_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
       call iw_table_column("Change",id=3_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
       call iw_table_headers_row(writemenu=iwrite,ttshown=ttshown,tooltips=&
          "Cell parameters of the deformed crystal" // c_null_char //&
          "In the cell of the crystal" // c_null_char //&
          "In the cell that matches the reference best" // c_null_char //&
          "Change of the lengths and the volume relative to the original, and of the angles" // c_null_char)
       call w%table_write_begin(itable_cell,iwrite)
       do i = 1, 7
          call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
          if (igTableSetColumnIndex(0_c_int)) call iw_text(trim(rname(i)))
          do k = 1, 2
             if (igTableSetColumnIndex(int(k,c_int))) then
                if (i >= 4 .and. i <= 6) then
                   call iw_cell_right(string(val(i,k),'f',decimal=3))
                else
                   call iw_cell_right(string(val(i,k),'f',decimal=4))
                end if
             end if
          end do
          if (igTableSetColumnIndex(3_c_int)) then
             if (i >= 4 .and. i <= 6) then
                x = val(i,2) - val(i,1)
                str = string(abs(x),'f',decimal=2) // "°"
             else
                x = 100d0 * (val(i,2) / val(i,1) - 1d0)
                str = string(abs(x),'f',decimal=2) // " %"
             end if
             ! (not a negative zero)
             if (x <= -0.005d0) then
                str = "-" // str
             else
                str = "+" // str
             end if
             call iw_cell_right(str)
          end if
       end do
       call w%table_write_end(itable_cell,"Cell of " // system_label(w%cs,2) // " deformed to match " //&
          system_label(w%cs,1) // ", " // method_name(icompare_vc))
       call igEndTable()
    end if
    if (len(atlim) > 0) &
       call iw_text("At the limit of the search: " // atlim,danger=.true.,wrap=.true.)

  end subroutine vc_result

  !> Add a system with the crystal that the variable-cell comparison
  !> of window w deformed, in the cell it found. The window keeps
  !> which one it is (vcsref), for its diffraction pattern.
  subroutine vc_new_system(w)
    use crystalseedmod, only: crystalseed
    use tools_io, only: string
    class(window), intent(inout) :: w

    integer :: id
    type(crystalseed), allocatable :: seed(:)
    character(len=:), allocatable :: ref

    w%okmsg = ""
    if (.not.w%cs%isvc .or. .not.allocated(w%cs%name)) return

    allocate(seed(1))
    seed(1) = w%cs%vcseed
    seed(1)%name = w%cs%name(3)%s
    if (w%cs%id(1) > 0) then
       ref = "system " // string(w%cs%id(1))
    else
       ref = "pattern " // w%cs%name(1)%s
    end if
    call add_new_system(w,seed,"Deformed crystal: system " // string(w%cs%id(2)) //&
       " in the cell that matches " // ref,id)
    call w%cs%vcsref%set(id)

  end subroutine vc_new_system

  !> Show the diffraction pattern of the crystal that the
  !> variable-cell comparison of window w deformed, in the cell it
  !> found, in the powder diffraction window, with the reference it
  !> was matched to and the radiation of the comparison. The crystal
  !> is the last system made from it, if it is still there, or a new
  !> one (vc_new_system).
  subroutine vc_plot_pattern(w)
    use systems, only: sys_loaded_not_init
    class(window), intent(inout) :: w

    integer :: idpat
    integer*8 :: uidpw

    if (.not.w%cs%vcsref%ok(sys_loaded_not_init)) call vc_new_system(w)
    if (.not.w%cs%vcsref%ok(sys_loaded_not_init)) return

    ! the reference: a system, or a pattern of that window
    idpat = 0
    uidpw = 0
    if (w%cs%id(1) < 0) then
       idpat = -w%cs%id(1)
       uidpw = w%cs%pat(1)%uidwin
    end if
    call powder_show_system(w%cs%vcsref,w%cs%sref(1),uidpw,idpat,w%cs%cmp%lambda_used,&
       w%cs%cmp%fpol_used,(/w%cs%cmp%th2ini_used,w%cs%cmp%xend_used/))

  end subroutine vc_plot_pattern

  !> Draw the heat map of the differences between the structures of
  !> the last comparison of window w, as wide as the window and with
  !> height hgt: a point for each pair, with the structures of the
  !> Compare table down (the first one at the top, as in the table)
  !> and those of the Against table across, and the color bar on its
  !> right. The colors run from white (zero) to black (one in the
  !> methods whose difference is one at most, and the largest
  !> difference in the others); the pairs of molecules that could not
  !> be matched are gray. A tooltip gives the systems of the pair
  !> under the mouse and their difference, a click on it chooses it
  !> for the pair section, and a double click shows the whole map
  !> again; the map cannot be made smaller than that, and it follows
  !> the shape of the plot until the user moves it. isrms: the
  !> differences are the rms of the atomic positions of two molecules.
  !> With forprint, it is drawn for the image (export_plot): at its
  !> size and with its axes in the window, with no input and no mark
  !> on the chosen pair.
  subroutine heat_map(w,hgt,isrms,ttshown,forprint)
    use interfaces_opengl3
    use utils, only: iw_text, iw_tooltip, iw_calcwidth, iw_colormap_lut, iw_colormap_id,&
       iw_cmap_hot
    use tools_io, only: string
    class(window), intent(inout), target :: w
    real(c_float), intent(in) :: hgt
    logical, intent(in) :: isrms
    logical, intent(inout) :: ttshown
    logical, intent(in) :: forprint

    integer, parameter :: nlut = 256 ! colors in the scale
    real(c_float), parameter :: click_slop = 4._c_float ! most movement of the mouse in a click (pixels)
    real(c_float), parameter :: mark_min = 7._c_float ! smallest outline of the chosen pair (pixels)
    real(c_float), parameter :: rgb_nomatch(3) = 0.5_c_float ! color of the pairs with no match
    real*8, parameter :: zoomout_max = 1.05d0 ! largest scale of the plot relative to the whole map
    real*8, parameter :: crop_tol = 2d-3 ! fraction of the whole map that may be out of the plot
    real(c_float), parameter :: noclick = -1e30_c_float ! no click on the map is under way

    integer :: i, j, k, nr, nc, ir, jc, ka, kb, imethod
    integer(c_int), target :: maxtex
    integer(c_int) :: flags, colin, colout
    logical :: justfit
    real*8 :: fac, vmax, tol, d
    real(c_float) :: lut(3,nlut), rgb(3), wbar, px(2), py(2)
    real(c_double) :: xmin, xmax, ymin, ymax, mu, mv, rx, ry, scl
    character(kind=c_char), allocatable, target :: pix(:)
    character(kind=c_char,len=:), allocatable, target :: str1, str2
    type(ImVec2) :: avail, szp, pmin, pmax, mpos
    type(c_ptr) :: dl

    ! the structures down and across
    nr = size(w%cs%irow,1)
    nc = size(w%cs%icol,1)
    imethod = w%cs%cmp%imethod_used

    ! the texture: one texel per pair, made again after each comparison
    ! (the image uses the one in the window)
    if (forprint .and. w%cs%hmtex == 0) return
    if (.not.forprint .and. (w%cs%hmtex == 0 .or. w%cs%hmgen /= w%cs%gen)) then
       maxtex = 0
       call glGetIntegerv(GL_MAX_TEXTURE_SIZE,c_loc(maxtex))
       ! (the bytes of the texture are counted with a default integer)
       if (max(nr,nc) > maxtex .or. 4d0 * real(nr,8) * real(nc,8) > real(huge(1),8)) then
          call iw_text("Too many structures to draw the heat map",danger=.true.)
          return
       end if

       ! the top of the scale, as the window shows it (distances in
       ! angstrom): one if the difference is one at most, the largest
       ! difference otherwise; all the structures equal: any scale
       fac = 1d0
       if (isrms .or. imethod == icompare_amd) fac = bohrtoa
       if (threshold_kind(imethod) == 1) then
          vmax = 1d0
       else
          vmax = 0d0
          do j = 1, nc
             do i = 1, nr
                d = w%cs%cmp%diff(w%cs%irow(i),w%cs%icol(j))
                if (.not.value_nomatch(imethod,d)) vmax = max(vmax,d)
             end do
          end do
          if (.not.(vmax > 0d0)) vmax = 1d0 / fac
       end if
       w%cs%hmmax = vmax * fac

       ! the colors, as RGBA bytes: the structure across runs fastest,
       ! along the width of the texture; the scale goes the other way
       ! round, from white (equal) to black (the top of the scale)
       call iw_colormap_lut(iw_cmap_hot,lut)
       allocate(pix(4*nr*nc))
       k = 0
       do i = 1, nr
          do j = 1, nc
             k = k + 1
             d = w%cs%cmp%diff(w%cs%irow(i),w%cs%icol(j))
             if (value_nomatch(imethod,d)) then
                rgb = rgb_nomatch
             else
                rgb = lut(:,nlut - nint(min(max(d / vmax,0d0),1d0) * (nlut-1)))
             end if
             pix(4*k-3) = char(nint(rgb(1) * 255))
             pix(4*k-2) = char(nint(rgb(2) * 255))
             pix(4*k-1) = char(nint(rgb(3) * 255))
             pix(4*k) = char(255)
          end do
       end do

       ! upload (a texel stays a square of one color when enlarged;
       ! with more texels than pixels, each pixel is their average)
       if (w%cs%hmtex == 0) call glGenTextures(1,c_loc(w%cs%hmtex))
       call glBindTexture(GL_TEXTURE_2D,w%cs%hmtex)
       call glPixelStorei(GL_UNPACK_ALIGNMENT,1)
       call glTexImage2D(GL_TEXTURE_2D,0,GL_RGBA,int(nc,c_int),int(nr,c_int),0,GL_RGBA,&
          GL_UNSIGNED_BYTE,c_loc(pix))
       call glGenerateMipmap(GL_TEXTURE_2D)
       call glTexParameteri(GL_TEXTURE_2D,GL_TEXTURE_MIN_FILTER,GL_LINEAR_MIPMAP_LINEAR)
       call glTexParameteri(GL_TEXTURE_2D,GL_TEXTURE_MAG_FILTER,GL_NEAREST)
       call glTexParameteri(GL_TEXTURE_2D,GL_TEXTURE_WRAP_S,GL_CLAMP_TO_EDGE)
       call glTexParameteri(GL_TEXTURE_2D,GL_TEXTURE_WRAP_T,GL_CLAMP_TO_EDGE)
       call glBindTexture(GL_TEXTURE_2D,0)
       w%cs%hmgen = w%cs%gen
       w%cs%hmfit = 2
    end if

    ! the plot leaves room for the color bar on its right (the image:
    ! the size in the window)
    wbar = iw_calcwidth(10,0)
    if (forprint) then
       szp%x = w%cs%plotsize(1,iplot_heat) - wbar
       szp%y = w%cs%plotsize(2,iplot_heat)
    else
       call igGetContentRegionAvail(avail)
       szp%x = max(avail%x - wbar,iw_calcwidth(20,0))
       szp%y = hgt
       w%cs%plotsize(:,iplot_heat) = (/szp%x + wbar,szp%y/)
    end if

    ! the structure in place i is between i-1/2 and i+1/2 in its axis
    str1 = "##compareheat" // c_null_char
    flags = ior(ImPlotFlags_NoTitle,ImPlotFlags_Equal)
    flags = ior(flags,ImPlotFlags_NoLegend)
    flags = ior(flags,ImPlotFlags_NoMouseText)
    if (forprint) then
       flags = ior(flags,ImPlotFlags_NoInputs)
    else
       flags = ior(flags,ImPlotFlags_Crosshairs)
    end if
    if (ipBeginPlot(c_loc(str1),szp,flags)) then
       call ipSetupAxes(c_null_ptr,c_null_ptr,ImPlotAxisFlags_NoGridLines,&
          ior(ImPlotAxisFlags_NoGridLines,ImPlotAxisFlags_Invert))
       str2 = "%g" // c_null_char
       call ipSetupAxisFormat(ImAxis_X1,c_loc(str2))
       call ipSetupAxisFormat(ImAxis_Y1,c_loc(str2))
       justfit = .false.
       if (forprint) then
          ! (the image: the axes as in the window)
          call ipSetupAxisLimits(ImAxis_X1,w%cs%plotlims(1,iplot_heat),w%cs%plotlims(2,iplot_heat),&
             ImPlotCond_Always)
          call ipSetupAxisLimits(ImAxis_Y1,w%cs%plotlims(3,iplot_heat),w%cs%plotlims(4,iplot_heat),&
             ImPlotCond_Always)
       elseif (w%cs%hmfit > 0) then
          ! the whole map, with the scale of both axes already the
          ! same (in two frames: the size of the plot is that of the
          ! last one, and it changes with the labels of the axes)
          rx = real(nc,c_double)
          ry = real(nr,c_double)
          if (all(w%cs%hmarea > 0._c_float)) then
             ! (the scale that fits the map both across and down)
             scl = max(rx / w%cs%hmarea(1),ry / w%cs%hmarea(2))
             rx = scl * w%cs%hmarea(1)
             ry = scl * w%cs%hmarea(2)
          end if
          call ipSetupAxisLimits(ImAxis_X1,0.5_c_double*(nc+1-rx),0.5_c_double*(nc+1+rx),ImPlotCond_Always)
          call ipSetupAxisLimits(ImAxis_Y1,0.5_c_double*(nr+1-ry),0.5_c_double*(nr+1+ry),ImPlotCond_Always)
          w%cs%hmfit = w%cs%hmfit - 1
          justfit = (w%cs%hmfit == 0)
       end if

       ! the texture, inside the plot
       call ipGetPlotCurrentLimits(xmin,xmax,ymin,ymax)
       call ipPlotToPixels(xmin,ymin,ImAxis_X1,ImAxis_Y1,px(1),py(1))
       call ipPlotToPixels(xmax,ymax,ImAxis_X1,ImAxis_Y1,px(2),py(2))
       pmin%x = min(px(1),px(2))
       pmin%y = min(py(1),py(2))
       pmax%x = max(px(1),px(2))
       pmax%y = max(py(1),py(2))
       if (.not.forprint) then
          w%cs%hmarea = (/pmax%x-pmin%x,pmax%y-pmin%y/)
          w%cs%plotlims(:,iplot_heat) = (/xmin,xmax,ymin,ymax/)
          if (justfit .and. w%cs%hmarea(2) > 0._c_float) then
             ! the plot with the whole map in it, to tell when it changes
             w%cs%hmview = (/0.5d0*(xmin+xmax),ymin,ymax,(ymax-ymin)/w%cs%hmarea(2)/)
          elseif (w%cs%hmfit == 0 .and. w%cs%hmarea(2) > 0._c_float .and. w%cs%hmview(4) > 0d0) then
             ! there is nothing to see around the whole map: back to it
             if ((ymax-ymin) / w%cs%hmarea(2) > zoomout_max * w%cs%hmview(4)) w%cs%hmfit = 2
             ! the plot changed shape with the whole map in it, and the map
             ! does not fit across now (implot keeps the limits down)
             tol = 1d-6 * max(nr,nc)
             if (abs(0.5d0*(xmin+xmax) - w%cs%hmview(1)) < tol .and. abs(ymin - w%cs%hmview(2)) < tol .and.&
                abs(ymax - w%cs%hmview(3)) < tol .and. xmax-xmin < nc * (1d0 - crop_tol)) w%cs%hmfit = 2
          end if
       end if
       dl = igGetWindowDrawList()
       call ImDrawList_PushClipRect(dl,pmin,pmax,.true._c_bool)
       call ipPlotToPixels(0.5_c_double,0.5_c_double,ImAxis_X1,ImAxis_Y1,px(1),py(1))
       call ipPlotToPixels(real(nc,c_double)+0.5_c_double,real(nr,c_double)+0.5_c_double,&
          ImAxis_X1,ImAxis_Y1,px(2),py(2))
       call ImDrawList_AddImageQuad(dl,int(w%cs%hmtex,c_intptr_t),&
          ImVec2(px(1),py(1)),ImVec2(px(2),py(1)),ImVec2(px(2),py(2)),ImVec2(px(1),py(2)),&
          ImVec2(0._c_float,0._c_float),ImVec2(1._c_float,0._c_float),&
          ImVec2(1._c_float,1._c_float),ImVec2(0._c_float,1._c_float),-1_c_int)

       ! the pair in the pair section: its point and, if the pair is
       ! the same there, the one with its structures the other way
       ! round (pair_shown); not in the image
       if (.not.forprint .and. all(w%cs%pair > 0)) then
          colin = igGetColorU32_Vec4(ImVec4(1._c_float,1._c_float,1._c_float,1._c_float))
          colout = igGetColorU32_Vec4(ImVec4(0._c_float,0._c_float,0._c_float,1._c_float))
          do k = 1, 2
             ir = w%cs%pair(k)
             jc = w%cs%pair(3-k)
             call pair_cell(w%cs,ir,jc,ka,kb)
             if (ka > 0 .and. pair_shown(w%cs,ir,jc,isrms)) call outline(ka,kb)
             if (ir == jc) exit
          end do
       end if
       call ImDrawList_PopClipRect(dl)

       if (.not.forprint .and. ipIsPlotHovered()) then
          call ipGetPlotMousePos(mu,mv)
          i = nint(mv)
          j = nint(mu)
          if (i >= 1 .and. i <= nr .and. j >= 1 .and. j <= nc) then
             ir = w%cs%irow(i)
             jc = w%cs%icol(j)
             ! the pair under the mouse: the two systems and their difference
             call igBeginTooltip()
             call iw_text(system_id(w%cs,ir) // "/" // system_id(w%cs,jc) // ": " //&
                value_string(imethod,w%cs%cmp%diff(ir,jc)))
             call igEndTooltip()

             ! a click chooses it for the pair section (not the end of
             ! a drag, which moves the map; the second of a pair of
             ! molecules is drawn on the first)
             call igGetMousePos(mpos)
             if (igIsMouseClicked(0_c_int,.false._c_bool)) w%cs%hmclick = (/mpos%x,mpos%y/)
             if (igIsMouseReleased(0_c_int) .and. .not.(isrms .and. ir == jc)) then
                if (all(abs((/mpos%x,mpos%y/) - w%cs%hmclick) < click_slop)) call pair_choose(w,ir,jc,isrms)
             end if
          end if
          ! a double click shows the whole map (implot has nothing to
          ! fit the axes to); its second click chooses no pair: the map
          ! moves under the mouse before the button is released
          if (igIsMouseDoubleClicked(0_c_int)) then
             w%cs%hmfit = 2
             w%cs%hmclick = noclick
          end if
       end if
       ! (a click ends with the button, wherever it is released)
       if (.not.forprint .and. igIsMouseReleased(0_c_int)) w%cs%hmclick = noclick
       call ipEndPlot()
    end if

    ! the color bar, reversed (zero, white, at the top)
    call igSameLine(0._c_float,-1._c_float)
    str1 = "##compareheatbar" // c_null_char
    str2 = "%.3g" // c_null_char
    call ipColormapScale(c_loc(str1),real(w%cs%hmmax,c_double),0._c_double,ImVec2(wbar,szp%y),&
       c_loc(str2),iw_colormap_id(iw_cmap_hot))
    if (.not.forprint) call iw_tooltip(quantity_name(imethod),ttshown)

  contains
    !> Draw an outline around the point in place i1 down and i2
    !> across, large enough to be seen.
    subroutine outline(i1,i2)
      integer, intent(in) :: i1, i2

      real(c_float) :: qx(2), qy(2), pad
      type(ImVec2) :: q1, q2

      call ipPlotToPixels(real(i2,c_double)-0.5_c_double,real(i1,c_double)-0.5_c_double,&
         ImAxis_X1,ImAxis_Y1,qx(1),qy(1))
      call ipPlotToPixels(real(i2,c_double)+0.5_c_double,real(i1,c_double)+0.5_c_double,&
         ImAxis_X1,ImAxis_Y1,qx(2),qy(2))
      pad = max(0.5_c_float * (mark_min - abs(qx(2)-qx(1))),0._c_float)
      q1%x = min(qx(1),qx(2)) - pad
      q2%x = max(qx(1),qx(2)) + pad
      pad = max(0.5_c_float * (mark_min - abs(qy(2)-qy(1))),0._c_float)
      q1%y = min(qy(1),qy(2)) - pad
      q2%y = max(qy(1),qy(2)) + pad
      call ImDrawList_AddRect(dl,q1,q2,colout,0._c_float,0_c_int,3._c_float)
      call ImDrawList_AddRect(dl,q1,q2,colin,0._c_float,0_c_int,1._c_float)

    end subroutine outline

  end subroutine heat_map

  !> What the result section shows for the structures of the last
  !> comparison in cs (iview_*): the table or the heat map of the
  !> matrix of differences (the choice of the user, or the heat map if
  !> they are too many for the table), the differences from one
  !> structure, or the unique structures and their repeats.
  function result_view(cs) result(iview)
    type(compare_state), intent(in) :: cs
    integer :: iview

    if (cs%op == iop_one) then
       iview = iview_ref
    elseif (cs%op == iop_unique) then
       iview = iview_groups
    elseif (size(cs%icol,1) > compare_maxtable .or. cs%resview == iview_heat) then
       iview = iview_heat
    else
       iview = iview_table
    end if

  end function result_view

  !> The kind of difference that comparison method imethod gives, as
  !> an index in the thresholds for repeated structures
  !> (compare_state%reps): 1 = from zero to one, 2 = a distance, 3 =
  !> an angle.
  function threshold_kind(imethod) result(ikind)
    integer, intent(in) :: imethod
    integer :: ikind

    if (method_isrms(imethod) .or. imethod == icompare_amd) then
       ikind = 2
    elseif (imethod == icompare_emd) then
       ikind = 3
    else
       ikind = 1
    end if

  end function threshold_kind

  !> The units of the threshold for a difference of kind ikind
  !> (threshold_kind) as the window shows it, to follow its name:
  !> blank if it has none.
  function threshold_unit(ikind) result(str)
    integer, intent(in) :: ikind
    character(len=:), allocatable :: str

    if (ikind == 2) then
       str = " (Å)"
    elseif (ikind == 3) then
       str = " (°)"
    else
       str = ""
    end if

  end function threshold_unit

  !> Make the table of the unique and the repeated structures that
  !> the last comparison in cs found, if it is not made: how many
  !> repeats each structure has, and the order of the rows.
  subroutine groups_update(cs)
    type(compare_state), intent(inout) :: cs

    integer :: i, j, k, ns

    ns = cs%cmp%ns
    if (allocated(cs%grporder)) then
       if (cs%grpgen == cs%gen .and. size(cs%grporder,1) == ns) return
    end if
    cs%grpgen = cs%gen
    if (allocated(cs%nrepeat)) deallocate(cs%nrepeat)
    if (allocated(cs%grporder)) deallocate(cs%grporder)
    allocate(cs%nrepeat(ns),cs%grporder(ns))

    ! the order of the table: each unique structure, then its repeats
    ! (a repeat comes after its unique one)
    cs%nrepeat = 0
    k = 0
    do i = 1, ns
       if (cs%cmp%irepeat(i) > 0) cycle
       k = k + 1
       cs%grporder(k) = i
       do j = i+1, ns
          if (cs%cmp%irepeat(j) == i) then
             cs%nrepeat(i) = cs%nrepeat(i) + 1
             k = k + 1
             cs%grporder(k) = j
          end if
       end do
    end do
    cs%nunique = count(cs%cmp%irepeat == 0)

  end subroutine groups_update

  !> Draw the lines above the table of unique and repeated structures
  !> of the compare structures window w: the threshold, the button
  !> that selects the unique structures in the tree, and how many
  !> structures there are of each.
  subroutine groups_header(w,ttshown)
    use systems, only: sys_init
    use utils, only: iw_text, iw_button, iw_tooltip
    use tools_io, only: string
    class(window), intent(inout), target :: w
    logical, intent(inout) :: ttshown

    logical :: iscur
    integer :: i, n, isys, ikind, icur
    integer, allocatable :: idsel(:)

    ! the threshold the unique structures were found with
    ikind = threshold_kind(w%cs%cmp%imethod_used)
    call iw_text("Threshold" // threshold_unit(ikind),alignframe=.true.)
    call iw_text(string(w%cs%opeps,'f',decimal=reps_decimal(ikind)),sameline=.true.)
    call groups_update(w%cs)

    ! select the unique structures in the tree: those that are still
    ! there. The current system is always in the selection of the
    ! tree: if it is not one of them, the first of them takes its place
    if (iw_button("Select Unique##compareselunique",sameline=.true.)) then
       allocate(idsel(w%cs%nunique))
       n = 0
       icur = 0
       iscur = .false.
       do i = 1, w%cs%cmp%ns
          if (w%cs%cmp%irepeat(i) > 0) cycle
          isys = w%cs%sref(i)%get(sys_init)
          if (isys == 0) cycle
          n = n + 1
          idsel(n) = isys
          if (icur == 0) icur = i
          if (isys == win(iwin_tree)%isys) iscur = .true.
       end do
       call tree_select_systems(idsel(1:n))
       if (icur > 0 .and. .not.iscur) call view_system(w%cs%sref(icur))
       w%okmsg = "Unique systems selected in the tree: " // string(n)
       if (n < w%cs%nunique) w%okmsg = w%okmsg // " (" // string(w%cs%nunique - n) // " not in it any more)"
    end if
    call iw_tooltip("Make the unique structures the selection of the tree",ttshown)

    call iw_text(string(w%cs%nunique) // " unique, " // string(w%cs%cmp%ns - w%cs%nunique) // " repeated")

  end subroutine groups_header

  !> Draw the table of the unique and repeated structures of the last
  !> comparison of window w, with size sz: each unique structure with
  !> the number of structures that repeat it, followed by them, each
  !> with its difference to the unique one. A click on a repeated
  !> structure chooses it and its unique structure for the pair
  !> section; on a unique one, the structure alone. isrms: the
  !> differences are the rms of the atomic positions of two molecules
  !> (the unique one is the first, and one molecule alone is no pair).
  !> doscroll: bring the row of the pair into view.
  subroutine groups_table(w,sz,isrms,doscroll,ttshown)
    use utils, only: iw_text, iw_table_column, iw_table_headers_row, iw_highlight_selectable,&
       iw_cell_right
    use tools_io, only: string
    class(window), intent(inout), target :: w
    type(ImVec2), intent(in) :: sz
    logical, intent(in) :: isrms
    logical, intent(in) :: doscroll
    logical, intent(inout) :: ttshown

    integer, parameter :: itable_groups = 4 ! the table, for table_write_*

    logical :: ldum, clicked
    integer :: i, k, iu, ns, iwrite, imethod, krow
    integer(c_int) :: tflags
    type(c_ptr) :: clipper
    type(ImGuiListClipper), pointer :: clipper_f
    character(len=:,kind=c_char), allocatable, target :: str1

    call groups_update(w%cs)
    ns = w%cs%cmp%ns
    imethod = w%cs%cmp%imethod_used

    tflags = ImGuiTableFlags_None
    tflags = ior(tflags,ImGuiTableFlags_NoSavedSettings)
    tflags = ior(tflags,ImGuiTableFlags_RowBg)
    tflags = ior(tflags,ImGuiTableFlags_Borders)
    tflags = ior(tflags,ImGuiTableFlags_SizingFixedFit)
    tflags = ior(tflags,ImGuiTableFlags_ScrollY)
    str1 = "##comparegroups" // c_null_char
    if (igBeginTable(c_loc(str1),5,tflags,sz,0._c_float)) then
       call igTableSetupScrollFreeze(0_c_int,1_c_int)
       ! (a long name gives way to the other columns)
       call iw_table_column("Id",id=0_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
       call iw_table_column("System",id=1_c_int,flags=ImGuiTableColumnFlags_WidthStretch)
       call iw_table_column("Repeats",id=2_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
       call iw_table_column("Same as",id=3_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
       call iw_table_column("Difference",id=4_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
       call iw_table_headers_row(writemenu=iwrite,ttshown=ttshown,tooltips=&
          "Number of the system" // c_null_char //&
          "Name of the system. The repeated structures are under the unique structure they&
          & repeat" // c_null_char //&
          "Unique structures: how many structures repeat this one" // c_null_char //&
          "Repeated structures: the unique structure this one repeats" // c_null_char //&
          "Repeated structures: the difference with the unique structure. " //&
          quantity_name(imethod) // c_null_char)
       ! (the table is smaller with the plot: the row of the pair, if
       ! it has one, is brought into view)
       krow = 0
       if (doscroll) then
          do k = 1, ns
             if (row_selected(w%cs%grporder(k))) krow = k
             if (krow > 0) exit
          end do
       end if
       clipper = ImGuiListClipper_ImGuiListClipper()
       call ImGuiListClipper_Begin(clipper,ns,-1._c_float)
       if (krow > 0) call ImGuiListClipper_ForceDisplayRangeByIndices(clipper,int(krow-1,c_int),int(krow,c_int))
       call w%table_write_begin(itable_groups,iwrite,clipper)
       do while (ImGuiListClipper_Step(clipper))
          call c_f_pointer(clipper,clipper_f)
          do k = clipper_f%DisplayStart+1, clipper_f%DisplayEnd
             i = w%cs%grporder(k)
             iu = w%cs%cmp%irepeat(i)
             call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
             if (k == krow) call igSetScrollHereY(0.5_c_float)
             if (igTableSetColumnIndex(0_c_int)) &
                call iw_cell_right(string(w%cs%id(i)))

             ! the row chooses the pair: the unique structure and this
             ! repeat of it, or the unique structure alone (not a
             ! molecule: there is nothing to match it with)
             if (iu > 0 .or. .not.isrms) then
                ldum = iw_highlight_selectable("##comparegrouprow" // string(i),clicked=clicked,&
                   selected=row_selected(i))
                if (clicked) call pair_choose(w,merge(iu,i,iu > 0),i,isrms)
             end if

             if (igTableSetColumnIndex(1_c_int)) then
                if (iu > 0) then
                   call iw_text("  " // w%cs%name(i)%s)
                else
                   call iw_text(w%cs%name(i)%s)
                end if
             end if
             if (iu == 0) then
                if (igTableSetColumnIndex(2_c_int)) call iw_cell_right(string(w%cs%nrepeat(i)))
             else
                if (igTableSetColumnIndex(3_c_int)) call iw_cell_right(string(w%cs%id(iu)))
                if (igTableSetColumnIndex(4_c_int)) &
                   call iw_cell_right(value_string(imethod,w%cs%cmp%diff(iu,i)))
             end if
          end do
       end do
       call ImGuiListClipper_End(clipper)
       call ImGuiListClipper_destroy(clipper)
       call w%table_write_end(itable_groups,"Unique and repeated structures, " //&
          method_name(result_method(w%cs)) //&
          ", threshold" // threshold_unit(threshold_kind(imethod)) // " " //&
          string(w%cs%opeps,'f',decimal=reps_decimal(threshold_kind(imethod))))
       call igEndTable()
    end if

  contains
    !> Whether the row of structure i1 is that of the pair in the pair
    !> section: a repeated structure and the unique one it repeats (in
    !> either order: Swap), or a unique structure alone.
    function row_selected(i1) result(issel)
      integer, intent(in) :: i1
      logical :: issel

      integer :: iu1

      iu1 = w%cs%cmp%irepeat(i1)
      issel = pair_shown(w%cs,merge(iu1,i1,iu1 > 0),i1,.false.)

    end function row_selected

  end subroutine groups_table

  !> Make the order of the structures of the last comparison in cs
  !> from the closest to the reference to the farthest, if it is not
  !> for that comparison. The reference comes first; molecules with
  !> no match, last.
  subroutine ref_update(cs)
    use tools, only: mergesort
    type(compare_state), intent(inout) :: cs

    integer :: i, ns
    real*8, allocatable :: dref(:)

    ns = cs%cmp%ns
    if (cs%iref < 1 .or. cs%iref > ns) cs%iref = 1

    ! the order of the table
    if (allocated(cs%reforder)) then
       if (cs%refgen == cs%gen .and. size(cs%reforder,1) == ns) return
    end if
    cs%refgen = cs%gen
    ! (the reference below every difference, so it sorts first even
    ! if another structure is identical to it; a stable sort keeps
    ! equal differences in the order of the structures)
    dref = cs%cmp%diff(:,cs%iref)
    dref(cs%iref) = -huge(1d0)
    cs%reforder = (/(i,i=1,ns)/)
    call mergesort(dref,cs%reforder,1,ns)

  end subroutine ref_update

  !> Draw the table of the differences from one structure of the last
  !> comparison of window w, with size sz: the reference, then the
  !> other structures from the closest to the farthest. A click on a
  !> structure chooses it and the reference for the pair section; on
  !> the reference, the reference alone. isrms: the differences are
  !> the rms of the atomic positions of two molecules (the reference
  !> is the first, and one molecule alone is no pair). doscroll: bring
  !> the row of the pair into view.
  subroutine ref_table(w,sz,isrms,doscroll,ttshown)
    use utils, only: iw_text, iw_table_column, iw_table_headers_row, iw_highlight_selectable,&
       iw_cell_right
    use tools_io, only: string
    class(window), intent(inout), target :: w
    type(ImVec2), intent(in) :: sz
    logical, intent(in) :: isrms
    logical, intent(in) :: doscroll
    logical, intent(inout) :: ttshown

    integer, parameter :: itable_ref = 5 ! the table, for table_write_*

    logical :: ldum, clicked
    integer :: i, k, ir, ns, iwrite, imethod, krow
    integer(c_int) :: tflags
    type(c_ptr) :: clipper
    type(ImGuiListClipper), pointer :: clipper_f
    character(len=:,kind=c_char), allocatable, target :: str1

    call ref_update(w%cs)
    ns = w%cs%cmp%ns
    ir = w%cs%iref
    imethod = w%cs%cmp%imethod_used

    tflags = ImGuiTableFlags_None
    tflags = ior(tflags,ImGuiTableFlags_NoSavedSettings)
    tflags = ior(tflags,ImGuiTableFlags_RowBg)
    tflags = ior(tflags,ImGuiTableFlags_Borders)
    tflags = ior(tflags,ImGuiTableFlags_SizingFixedFit)
    tflags = ior(tflags,ImGuiTableFlags_ScrollY)
    str1 = "##comparereftable" // c_null_char
    if (igBeginTable(c_loc(str1),3,tflags,sz,0._c_float)) then
       call igTableSetupScrollFreeze(0_c_int,1_c_int)
       ! (a new reference: its row, the first, in view)
       if (w%cs%reftop) call igSetScrollY_Float(0._c_float)
       w%cs%reftop = .false.
       ! (a long name gives way to the other columns)
       call iw_table_column("Id",id=0_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
       call iw_table_column("System",id=1_c_int,flags=ImGuiTableColumnFlags_WidthStretch)
       call iw_table_column("Difference",id=2_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
       call iw_table_headers_row(writemenu=iwrite,ttshown=ttshown,tooltips=&
          "Number of the system" // c_null_char //&
          "Name of the system. The one the others are compared with is the first" // c_null_char //&
          "The difference with the first system. " // quantity_name(imethod) // c_null_char)
       ! (the table is smaller with the plot: the row of the pair, if
       ! it has one, is brought into view)
       krow = 0
       if (doscroll) then
          do k = 1, ns
             if (pair_shown(w%cs,ir,w%cs%reforder(k),isrms)) krow = k
             if (krow > 0) exit
          end do
       end if
       clipper = ImGuiListClipper_ImGuiListClipper()
       call ImGuiListClipper_Begin(clipper,ns,-1._c_float)
       if (krow > 0) call ImGuiListClipper_ForceDisplayRangeByIndices(clipper,int(krow-1,c_int),int(krow,c_int))
       call w%table_write_begin(itable_ref,iwrite,clipper)
       do while (ImGuiListClipper_Step(clipper))
          call c_f_pointer(clipper,clipper_f)
          do k = clipper_f%DisplayStart+1, clipper_f%DisplayEnd
             i = w%cs%reforder(k)
             call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
             if (k == krow) call igSetScrollHereY(0.5_c_float)
             ! (a pattern has no number)
             if (igTableSetColumnIndex(0_c_int)) then
                if (w%cs%id(i) > 0) call iw_cell_right(string(w%cs%id(i)))
             end if

             ! the row chooses the pair: the reference and this
             ! structure, or the reference alone (not a molecule: there
             ! is nothing to match it with)
             if (i /= ir .or. .not.isrms) then
                ldum = iw_highlight_selectable("##comparerefrow" // string(i),clicked=clicked,&
                   selected=pair_shown(w%cs,ir,i,isrms))
                if (clicked) call pair_choose(w,ir,i,isrms)
             end if

             if (igTableSetColumnIndex(1_c_int)) call iw_text(w%cs%name(i)%s)
             if (igTableSetColumnIndex(2_c_int)) then
                if (i == ir) then
                   if (ref_isfirst(w%cs)) then
                      call iw_cell_right("reference")
                   else
                      call iw_cell_right("compared")
                   end if
                else
                   call iw_cell_right(value_string(imethod,w%cs%cmp%diff(i,ir)))
                end if
             end if
          end do
       end do
       call ImGuiListClipper_End(clipper)
       call ImGuiListClipper_destroy(clipper)
       call w%table_write_end(itable_ref,"Differences from " // system_label(w%cs,ir) // ", " //&
          method_name(result_method(w%cs)))
       call igEndTable()
    end if

  end subroutine ref_table

  !> Bring the choice of systems in the two tables of the form cs up
  !> to date (cs%sel): until the user changes a table, both follow the
  !> selection of the tree, with the systems selected in it (usesel:
  !> more than one of those listed are) or all the systems otherwise;
  !> not the Against table if it has patterns by then (patonly: those
  !> that compare_take_patterns chose), which are all there is in it.
  !> Afterwards, a new system is in neither table, and so is one that
  !> was not loaded yet.
  subroutine sel_update(cs,usesel,patonly)
    use systems, only: nsys, sysc, sys_init, ok_system
    type(compare_state), intent(inout) :: cs
    logical, intent(in) :: usesel
    logical, intent(in) :: patonly

    integer :: i, nold
    logical, allocatable :: sel(:,:)
    integer*8, allocatable :: seluid(:)

    ! room for all the systems
    nold = 0
    if (allocated(cs%sel)) nold = size(cs%sel,2)
    if (nold < nsys .or. .not.allocated(cs%sel)) then
       allocate(sel(2,nsys),seluid(nsys))
       sel = .false.
       seluid = 0
       ! (sel and seluid are always allocated together, here)
       if (nold > 0) then
          sel(:,1:nold) = cs%sel
          seluid(1:nold) = cs%seluid
       end if
       call move_alloc(sel,cs%sel)
       call move_alloc(seluid,cs%seluid)
    end if

    do i = 1, nsys
       if (cs%selauto) then
          ! (a system that is not loaded yet is a new system when it is)
          cs%sel(:,i) = .false.
          cs%seluid(i) = 0
          if (.not.ok_system(i,sys_init)) cycle
          cs%sel(:,i) = (sysc(i)%tselected .or. .not.usesel)
          if (patonly) cs%sel(2,i) = .false.
       elseif (cs%seluid(i) /= sysc(i)%uid) then
          cs%sel(:,i) = .false.
       end if
       cs%seluid(i) = sysc(i)%uid
    end do

  end subroutine sel_update

  !> Draw one of the two tables of systems of the compare structures
  !> window w, with the given width: the Compare table (itab = 1) or
  !> the Against table (2), with the systems in idx (molecules if
  !> ismol) and the ones chosen in it highlighted. A click on a row
  !> chooses the system or leaves it out, a shift-click chooses all
  !> the systems from the last one clicked, and the buttons choose
  !> all the rows, none or the others. disabled: the table is not
  !> used. The table has first the patterns ipat of the powder
  !> diffraction window ipw (pat_update; none if ipat is empty),
  !> chosen with a click too; those with no peaks to compare
  !> (powder_pattern_haspeaks) are disabled.
  subroutine sel_table(w,itab,idx,ismol,width,disabled,ttshown,ipw,ipat)
    use systems, only: sysc
    use utils, only: iw_text, iw_button, iw_tooltip, iw_table_column, iw_table_headers_row,&
       iw_calcheight, iw_cell_right, iw_highlight_selectable
    use tools_io, only: string
    class(window), intent(inout), target :: w
    integer, intent(in) :: itab
    integer, intent(in) :: idx(:)
    logical, intent(in) :: ismol
    real(c_float), intent(in) :: width
    logical, intent(in) :: disabled
    logical, intent(inout) :: ttshown
    integer, intent(in) :: ipw
    integer, intent(in) :: ipat(:)

    integer, parameter :: nrows = 6 ! rows of the table in view

    integer :: i, k, n, np, nsel, ianchor, i0, i1
    logical :: ldum, clicked, changed, usable
    integer(c_int) :: tflags
    type(ImVec2) :: sz
    type(c_ptr) :: clipper
    type(ImGuiListClipper), pointer :: clipper_f
    character(len=:), allocatable :: sid, tip
    character(len=:,kind=c_char), allocatable, target :: str1

    ! the reason the table is disabled (the Against table)
    character(len=*), parameter :: why_unique = "with Unique structures, only the Compare table is used"

    n = size(idx,1)
    np = size(ipat,1)
    sid = string(itab)
    changed = .false.
    nsel = count(w%cs%sel(itab,idx))
    if (np > 0) nsel = nsel + size(w%cs%selpat,1)

    call igBeginGroup()
    call igBeginDisabled(logical(disabled,c_bool))
    ! the name of the table, the number of rows chosen, and the buttons
    if (itab == 1) then
       call iw_text("Compare (" // string(nsel) // ")",highlight=.true.,alignframe=.true.)
       tip = "The systems that are compared with those of the Against table"
    else
       call iw_text("Against (" // string(nsel) // ")",highlight=.true.,alignframe=.true.)
       tip = "The systems that those of the Compare table are compared with"
       if (.not.ismol) tip = tip // ". With the GPWDF methods, the patterns that the Powder Diffraction&
          & window has read from files come first"
    end if
    call iw_tooltip(tip // ". Click a row to choose it or leave it out; shift-click to choose&
       & all the systems from the last one clicked",ttshown)
    if (iw_button("All##comparesel" // sid,sameline=.true.)) then
       w%cs%sel(itab,idx) = .true.
       if (np > 0) call pat_choose(w%cs,ipw,ipat,1)
       changed = .true.
    end if
    call iw_tooltip("Choose all the rows of this table",ttshown,why=why_unique)
    if (iw_button("None##comparesel" // sid,sameline=.true.)) then
       w%cs%sel(itab,idx) = .false.
       if (np > 0) call pat_choose(w%cs,ipw,ipat,0)
       changed = .true.
    end if
    call iw_tooltip("Leave out all the rows of this table",ttshown,why=why_unique)
    if (iw_button("Toggle##comparesel" // sid,sameline=.true.)) then
       w%cs%sel(itab,idx) = .not.w%cs%sel(itab,idx)
       if (np > 0) call pat_choose(w%cs,ipw,ipat,-1)
       changed = .true.
    end if
    call iw_tooltip("Choose the rows that are left out in this table, and leave out those that&
       & are chosen",ttshown,why=why_unique)

    tflags = ImGuiTableFlags_None
    tflags = ior(tflags,ImGuiTableFlags_NoSavedSettings)
    tflags = ior(tflags,ImGuiTableFlags_RowBg)
    tflags = ior(tflags,ImGuiTableFlags_Borders)
    tflags = ior(tflags,ImGuiTableFlags_ScrollY)
    str1 = "##comparesystems" // sid // c_null_char
    sz%x = width
    sz%y = iw_calcheight(nrows,0,.false.)
    if (igBeginTable(c_loc(str1),2,tflags,sz,0._c_float)) then
       call iw_table_column("Id",id=0_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
       call iw_table_column("System",id=1_c_int,flags=ImGuiTableColumnFlags_WidthStretch)
       call iw_table_headers_row(freezetop=.true.)
       if (n + np > 0) then
          clipper = ImGuiListClipper_ImGuiListClipper()
          call ImGuiListClipper_Begin(clipper,n+np,-1._c_float)
          do while (ImGuiListClipper_Step(clipper))
             call c_f_pointer(clipper,clipper_f)
             do i = clipper_f%DisplayStart+1, clipper_f%DisplayEnd
                call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
                if (i <= np) then
                   ! a pattern of the powder diffraction window (it has
                   ! no number); one that cannot be compared says why
                   associate(p => win(ipw)%pw%pat(ipat(i)))
                     usable = powder_pattern_haspeaks(p)
                     ldum = igTableSetColumnIndex(0_c_int)
                     call igBeginDisabled(logical(.not.usable,c_bool))
                     ldum = iw_highlight_selectable("##comparepatrow" // sid // "_" // string(p%id),&
                        clicked=clicked,selected=any(w%cs%selpat == p%id),nonav=.true.)
                     call igEndDisabled()
                     if (usable) then
                        call iw_tooltip("Pattern of the Powder Diffraction window, read from " // p%file,&
                           ttshown)
                     else
                        call iw_tooltip("This profile has no peaks to compare yet: fit it in the Fit section&
                           & of the Powder Diffraction window",ttshown,whendisabled=.true.)
                     end if
                     if (igTableSetColumnIndex(1_c_int)) call iw_text(p%name,disabled=.not.usable)
                     if (clicked) then
                        if (any(w%cs%selpat == p%id)) then
                           w%cs%selpat = pack(w%cs%selpat,w%cs%selpat /= p%id)
                        else
                           w%cs%selpat = (/w%cs%selpat,p%id/)
                        end if
                        changed = .true.
                     end if
                   end associate
                   cycle
                end if

                ! a system
                k = i - np
                if (igTableSetColumnIndex(0_c_int)) &
                   call iw_cell_right(string(idx(k)))
                ! (a click toggles the row: moving to it with the keyboard
                ! is not one)
                ldum = iw_highlight_selectable("##comparesysrow" // sid // "_" // string(idx(k)),&
                   clicked=clicked,selected=w%cs%sel(itab,idx(k)),nonav=.true.)
                if (clicked) then
                   ! (the row last clicked, if it is still in the table)
                   ianchor = findloc(idx,w%cs%selanchor(itab),dim=1)
                   if (igIsKeyDown(ImGuiKey_ModShift) .and. ianchor > 0) then
                      i0 = min(ianchor,k)
                      i1 = max(ianchor,k)
                      w%cs%sel(itab,idx(i0:i1)) = .true.
                   else
                      w%cs%sel(itab,idx(k)) = .not.w%cs%sel(itab,idx(k))
                      w%cs%selanchor(itab) = idx(k)
                   end if
                   changed = .true.
                end if
                if (igTableSetColumnIndex(1_c_int)) &
                   call iw_text(trim(sysc(idx(k))%seed%name))
             end do
          end do
          call ImGuiListClipper_End(clipper)
          call ImGuiListClipper_destroy(clipper)
       else
          call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
          if (igTableSetColumnIndex(1_c_int)) then
             if (ismol) then
                call iw_text("No molecules")
             else
                call iw_text("No crystals")
             end if
          end if
       end if
       call igEndTable()
    end if
    call igEndDisabled()
    call igEndGroup()

    ! the tables and the kind of system are the choice of the user now
    if (changed) then
       w%cs%selauto = .false.
       w%cs%kindauto = .false.
    end if

  end subroutine sel_table

  !> The patterns chosen in the Against table of the form cs are
  !> those of the powder diffraction window with unique id uid (zero:
  !> none): the ones of another window are dropped.
  subroutine pat_owner(cs,uid)
    type(compare_state), intent(inout) :: cs
    integer*8, intent(in) :: uid

    if (.not.allocated(cs%selpat)) allocate(cs%selpat(0))
    if (cs%selpatwin /= uid) cs%selpat = cs%selpat(1:0)
    cs%selpatwin = uid

  end subroutine pat_owner

  !> Find the patterns of the powder diffraction window that the
  !> Against table of the form cs lists: those read from a file, if
  !> the comparison takes lists of peaks (withpat) and that window is
  !> open. Returns the window (ipw; zero: none) and the patterns, as
  !> positions in its list (ipat; empty if there are none). The
  !> patterns chosen in the table (cs%selpat) are dropped if they are
  !> not there any more, have no peaks to compare
  !> (powder_pattern_haspeaks) or belong to another window; they are
  !> kept, and not looked at, while the comparison does not take them.
  subroutine pat_update(cs,withpat,ipw,ipat)
    type(compare_state), intent(inout) :: cs
    logical, intent(in) :: withpat
    integer, intent(out) :: ipw
    integer, allocatable, intent(out) :: ipat(:)

    integer :: i, k
    integer*8 :: uid
    logical, allocatable :: keep(:)

    ipw = 0
    allocate(ipat(0))
    if (.not.withpat) return

    ! the window (there is one at most): the patterns chosen are its own
    uid = 0
    do i = 1, nwin
       if (win(i)%isopen .and. win(i)%type == wintype_powder) then
          ipw = i
          uid = win(i)%uid
       end if
    end do
    call pat_owner(cs,uid)
    if (ipw == 0) return

    associate(pw => win(ipw)%pw)
      if (pw%npat > 0) ipat = pack((/(i,i=1,pw%npat)/),pw%pat(1:pw%npat)%kind /= pwkind_calc)
      allocate(keep(size(cs%selpat,1)))
      keep = .false.
      do k = 1, size(cs%selpat,1)
         do i = 1, size(ipat,1)
            if (pw%pat(ipat(i))%id == cs%selpat(k)) keep(k) = powder_pattern_haspeaks(pw%pat(ipat(i)))
         end do
      end do
      if (.not.all(keep)) cs%selpat = pack(cs%selpat,keep)
    end associate

  end subroutine pat_update

  !> Choose patterns of the Against table of the form cs, among the
  !> patterns ipat of the powder diffraction window ipw that have
  !> peaks to compare: all of them (imode = 1), none (0), or those
  !> that are not chosen now (-1).
  subroutine pat_choose(cs,ipw,ipat,imode)
    type(compare_state), intent(inout) :: cs
    integer, intent(in) :: ipw
    integer, intent(in) :: ipat(:)
    integer, intent(in) :: imode

    integer :: k, n
    integer, allocatable :: id(:)

    n = 0
    allocate(id(size(ipat,1)))
    do k = 1, size(ipat,1)
       associate(p => win(ipw)%pw%pat(ipat(k)))
         if (imode == 0 .or. .not.powder_pattern_haspeaks(p)) cycle
         if (imode < 0 .and. any(cs%selpat == p%id)) cycle
         n = n + 1
         id(n) = p%id
       end associate
    end do
    cs%selpat = id(1:n)

  end subroutine pat_choose

  !> Take the patterns chosen in the Against table of the form cs for
  !> the comparison that is about to run (cs%pending_pat), if take;
  !> otherwise, it has none. They are those of the patterns ipat of the
  !> powder diffraction window ipw, each with its name and its list of
  !> peaks as it is now, and a profile with its points less the
  !> background, for the plot of a pair. The range and the other
  !> settings of a pattern in that window, which are for its plot, do
  !> not count.
  subroutine pat_take(cs,ipw,ipat,take)
    type(compare_state), intent(inout) :: cs
    integer, intent(in) :: ipw
    integer, intent(in) :: ipat(:)
    logical, intent(in) :: take

    integer :: k, n

    if (allocated(cs%pending_pat)) deallocate(cs%pending_pat)
    if (.not.take) return

    ! (the patterns chosen are among those listed: pat_update)
    allocate(cs%pending_pat(size(cs%selpat,1)))
    n = 0
    do k = 1, size(ipat,1)
       associate(p => win(ipw)%pw%pat(ipat(k)))
         if (.not.any(cs%selpat == p%id)) cycle
         n = n + 1
         cs%pending_pat(n)%id = p%id
         cs%pending_pat(n)%uidwin = win(ipw)%uid
         cs%pending_pat(n)%name = p%name
         call powder_pattern_peaks(p,cs%pending_pat(n)%pk)
         call powder_pattern_profile(p,cs%pending_pat(n)%x,cs%pending_pat(n)%y)
       end associate
    end do

  end subroutine pat_take

  !> The wavelength (lambda, angstrom) and the 2*theta range (th2,
  !> degrees, at that wavelength) of a comparison with the settings of
  !> the form cs and the patterns chosen in its Against table, which
  !> are among the patterns ipat of the powder diffraction window ipw.
  !> The comparison kernel decides them (struct_comparison%radiation)
  !> from the same options and lists of peaks as the comparison
  !> itself (run_compare). lamfixed: the patterns set the wavelength,
  !> instead of the form. Returns a non-empty errmsg if they cannot
  !> be compared in the range of the form (th2 is zero then).
  subroutine pat_radiation(cs,ipw,ipat,lambda,th2,lamfixed,errmsg)
    use crystalmod, only: struct_comparison
    type(compare_state), intent(in) :: cs
    integer, intent(in) :: ipw
    integer, intent(in) :: ipat(:)
    real*8, intent(out) :: lambda
    real*8, intent(out) :: th2(2)
    logical, intent(out) :: lamfixed
    character(len=:), allocatable, intent(out) :: errmsg

    type(struct_comparison) :: cmp
    integer :: k, n

    ! the patterns chosen (the lists of that window are sorted)
    call radiation_options(cs,.true.,cmp)
    n = 0
    allocate(cmp%pk(size(cs%selpat,1)))
    do k = 1, size(ipat,1)
       associate(p => win(ipw)%pw%pat(ipat(k)))
         if (n == size(cmp%pk,1)) exit
         if (.not.any(cs%selpat == p%id)) cycle
         n = n + 1
         call powder_pattern_peaks(p,cmp%pk(n))
       end associate
    end do
    cmp%ns = n
    allocate(cmp%ispeaks(n))
    cmp%ispeaks = .true.
    if (n < size(cmp%pk,1)) cmp%pk = cmp%pk(1:n)

    call cmp%radiation(errmsg)
    lambda = cmp%lambda_used
    lamfixed = cmp%pklambda_common
    th2(1) = cmp%th2ini_used
    th2(2) = cmp%xend_used
    if (len_trim(errmsg) > 0) then
       ! (the messages of the kernel, as the form says it)
       th2 = 0d0
       if (index(errmsg,"overlap") > 0) then
          errmsg = "The 2θ range does not overlap that of the patterns chosen in the Against table"
       else
          errmsg = "The 2θ range cannot be compared with the patterns chosen in the Against table (" //&
             errmsg // ")"
       end if
    end if

  end subroutine pat_radiation

  !> Set the options of the comparison cmp for the radiation and the
  !> 2*theta range of the powder diffraction patterns, from the form
  !> cs: for a comparison (run_compare) and for what the form shows
  !> of it before (pat_radiation). haspat: with patterns of the powder
  !> diffraction window. Each of them is at its own wavelength, which
  !> is that of the crystals too if they all have the same, and the
  !> range is cut to the one they cover.
  subroutine radiation_options(cs,haspat,cmp)
    use crystalmod, only: struct_comparison
    type(compare_state), intent(in) :: cs
    logical, intent(in) :: haspat
    type(struct_comparison), intent(inout) :: cmp

    cmp%lambda = cs%lambda
    cmp%lambdaset = .not.haspat
    cmp%th2clamp = haspat
    cmp%fpol = cs%fpol
    cmp%fpolset = .true.
    cmp%th2ini = cs%th2(1)
    cmp%xend = cs%th2(2)

  end subroutine radiation_options

  !> Structures i and j of the last comparison in cs in the order of
  !> the pair section (the second of two molecules is moved onto the
  !> first): the structure of the Against table first. That is i
  !> first if all the pairs were compared, or if i is in the Against
  !> table and j in the Compare table; j first otherwise.
  function pair_ordered(cs,i,j) result(pair)
    type(compare_state), intent(in) :: cs
    integer, intent(in) :: i, j
    integer :: pair(2)

    pair = (/i,j/)
    if (allocated(cs%cmp%seta) .and. allocated(cs%cmp%setb)) then
       if (.not.(cs%cmp%setb(i) .and. cs%cmp%seta(j))) pair = (/j,i/)
    end if

  end function pair_ordered

  !> Whether the pair in the pair section of cs is the one that
  !> structures i and j give (pair_ordered). The other order counts
  !> too, unless it is another point of the result: two molecules
  !> (isrms) that pair_ordered left as i and j.
  function pair_shown(cs,i,j,isrms) result(shown)
    type(compare_state), intent(in) :: cs
    integer, intent(in) :: i, j
    logical, intent(in) :: isrms
    logical :: shown

    integer :: ip(2)

    ip = pair_ordered(cs,i,j)
    shown = all(cs%pair == ip)
    if (.not.isrms .or. ip(1) /= i) shown = (shown .or. all(cs%pair == ip(2:1:-1)))

  end function pair_shown

  !> Find the point of the matrix of the last comparison in cs with
  !> structure i down and structure j across: its row (ka) and its
  !> column (kb), or zero in both if the matrix does not have it.
  subroutine pair_cell(cs,i,j,ka,kb)
    type(compare_state), intent(in) :: cs
    integer, intent(in) :: i, j
    integer, intent(out) :: ka, kb

    ka = findloc(cs%irow,i,dim=1)
    kb = findloc(cs%icol,j,dim=1)
    if (ka == 0 .or. kb == 0) then
       ka = 0
       kb = 0
    end if

  end subroutine pair_cell

  !> Choose structures i and j of the last comparison of window w for
  !> the pair section, in their order (pair_ordered), or structure i
  !> alone if they are the same. The tables bring the row of the pair
  !> into view. Two molecules (isrms), or two crystals with the
  !> overlay: the main view changes to the first, and the second is
  !> drawn on it.
  subroutine pair_choose(w,i,j,isrms)
    class(window), intent(inout), target :: w
    integer, intent(in) :: i, j
    logical, intent(in) :: isrms

    w%cs%pair = pair_ordered(w%cs,i,j)
    w%cs%pairscroll = .true.
    ! (a cancelled matching is made again)
    if (w%cs%molcancel) w%cs%pairkey = 0
    if (w%cs%xm%cancelled) w%cs%xm%key = 0
    if (isrms .and. i /= j) then
       call view_system(w%cs%sref(w%cs%pair(1)))
    elseif (w%cs%overlay .and. xtal_pair(w%cs)) then
       call view_system(w%cs%sref(w%cs%pair(1)))
    end if

  end subroutine pair_choose

  !> Whether the structure the others are compared with in the last
  !> comparison in cs (one against several, cs%iref) is the first of
  !> its pairs (pair_ordered): the one of the Against table, which is
  !> the reference. Otherwise it is the one compared with each of them.
  function ref_isfirst(cs) result(isfirst)
    type(compare_state), intent(in) :: cs
    logical :: isfirst

    integer :: ip(2)

    ip = pair_ordered(cs,cs%iref,merge(2,1,cs%iref == 1))
    isfirst = (ip(1) == cs%iref)

  end function ref_isfirst

  !> Estimate the time that the comparison of the systems idx and
  !> npat patterns (lists of peaks) with method imethod (as molecules
  !> if ismol) and the settings in the form cs, at wavelength lambda
  !> (angstrom) and up to 2*theta th2end (degrees), would take: npair
  !> pairs of them are compared (at most, if isunique: the unique
  !> structures are found), or one search for the cell is made
  !> (isvcpair). Returns the seconds the built-in model gives (tmodel)
  !> and, if the time after the correction measured in this session
  !> is long, a short message with it (msg) and a longer explanation
  !> (tip); msg is blank otherwise. The sizes are those of a sample
  !> of the systems.
  subroutine cost_estimate(cs,imethod,ismol,idx,npat,lambda,th2end,npair,isunique,isvcpair,tmodel,msg,tip)
    use systems, only: sys
    use crystalmod, only: molecule_leaves
    use tools_io, only: string
    use param, only: pi
    !$ use omp_lib, only: omp_get_max_threads
    type(compare_state), intent(in) :: cs
    integer, intent(in) :: imethod
    logical, intent(in) :: ismol
    integer, intent(in) :: idx(:)
    integer, intent(in) :: npat
    real*8, intent(in) :: lambda, th2end
    real*8, intent(in) :: npair
    logical, intent(in) :: isunique, isvcpair
    real*8, intent(out) :: tmodel
    character(len=:), allocatable, intent(out) :: msg, tip

    integer :: i, j, k, l, n, nsam, nthr, jn, zj, m, natvis, i0
    logical, allocatable :: gone(:), leaf(:)
    integer, allocatable :: deg(:)
    real*8 :: dmin, nat, nrefl, lognp, ts, tp, t, pfac, npk
    logical :: emdbig
    real*8 :: s_at, s_at3, s_refl, s_reflat, s_refl15, s_refl3, s_rdf, s_ull

    tmodel = 0d0
    msg = ""
    tip = ""
    ! (a pattern costs nothing by itself: only its pairs count)
    n = size(idx,1)
    if (n + npat < 2 .or. n < 1) return
    nthr = 1
    !$ nthr = omp_get_max_threads()

    ! the sizes: averages over a sample of the structures
    dmin = max(lambda / (2d0 * sin(0.5d0 * min(th2end,180d0) * pi / 180d0)),0.5d0 * xrpd_lambda_def)
    s_at = 0d0
    s_at3 = 0d0
    s_refl = 0d0
    s_reflat = 0d0
    s_refl15 = 0d0
    s_refl3 = 0d0
    s_rdf = 0d0
    s_ull = 0d0
    emdbig = .false.
    nsam = 0
    natvis = 0
    do i = 1, n, max(n / cost_nsample,1)
       associate(c => sys(idx(i))%c)
         nsam = nsam + 1
         nat = real(c%ncel,8)
         if (cs%noh) nat = real(count(c%spc(c%atcel(1:c%ncel)%is)%z /= 1),8)
         if (ismol) then
            ! the sequences of atoms that the bonds allow. The
            ! terminal atoms (one bond) are paired by distance, so these
            ! are the sequences of the other atoms (the core): at least
            ! the orders of the equal terminal atoms of the core that
            ! hang from each atom (compare_molecule_ullmann)
            lognp = 0d0
            if (imethod == icompare_ullmann .and. allocated(c%nstar)) then
               ! (the bonds, without the hydrogens if they are ignored;
               ! deg: bonds to core atoms)
               gone = cs%noh .and. c%spc(c%atcel(1:c%ncel)%is)%z == 1
               call molecule_leaves(c,leaf,gone)
               if (allocated(deg)) deallocate(deg)
               allocate(deg(c%ncel))
               do j = 1, c%ncel
                  deg(j) = count(.not.gone(c%nstar(j)%idcon(1:c%nstar(j)%ncon)) .and.&
                     .not.leaf(c%nstar(j)%idcon(1:c%nstar(j)%ncon)))
               end do
               ! (all the atoms are searched if the core is too small)
               if (count(.not.gone .and. .not.leaf) < 3 .or. .not.any(leaf)) then
                  leaf = .false.
                  do j = 1, c%ncel
                     deg(j) = count(.not.gone(c%nstar(j)%idcon(1:c%nstar(j)%ncon)))
                  end do
               end if
               do j = 1, c%ncel
                  if (gone(j) .or. leaf(j)) cycle
                  do k = 1, c%nstar(j)%ncon
                     jn = c%nstar(j)%idcon(k)
                     if (gone(jn) .or. leaf(jn) .or. deg(jn) /= 1) cycle
                     zj = c%spc(c%atcel(jn)%is)%z
                     m = 1
                     do l = 1, k-1
                        i0 = c%nstar(j)%idcon(l)
                        if (gone(i0) .or. leaf(i0) .or. deg(i0) /= 1) cycle
                        if (c%spc(c%atcel(i0)%is)%z == zj) m = m + 1
                     end do
                     lognp = lognp + log(real(m,8))
                  end do
               end do
            end if
            s_ull = s_ull + exp(min(lognp,500d0)) * nat**2
            s_rdf = s_rdf + cost_s_rdfmol0 + nat**2
         else
            nrefl = c%omega * bohrtoa**3 / dmin**3
            s_refl = s_refl + nrefl
            s_reflat = s_reflat + nrefl * nat
            s_refl15 = s_refl15 + nrefl**1.5d0
            s_refl3 = s_refl3 + nrefl**3
            ! (emd: the distinct peaks; above the limit, it stops at once)
            npk = cost_emd_peakfac * nrefl / real(max(c%neqv,1) * max(c%ncv,1),8)
            if (npk > real(compare_emd_maxpeaks,8)) emdbig = .true.
            s_rdf = s_rdf + nat**2 / (c%omega * bohrtoa**3) * cs%rend**3
         end if
         s_at = s_at + nat
         s_at3 = s_at3 + nat**3
         ! (this runs in every frame: fewer of them if they are large)
         natvis = natvis + c%ncel
       end associate
       if (natvis > cost_maxatoms) exit
    end do

    ! seconds for each structure (ts) and each pair (tp), with the
    ! threads the stage uses
    ! (pairs run in parallel, each on one thread: effective number of threads)
    pfac = max(cost_pareff * min(real(nthr,8),npair),1d0)
    ts = 0d0
    tp = cost_p_dot / nthr
    if (imethod == icompare_gpwdf) then
       ts = cost_s_peaks * s_reflat / nthr
       tp = cost_p_gpwdf * s_refl15 / nthr
    elseif (imethod == icompare_vc) then
       ! (the searches for the pairs run in parallel, each on one thread)
       ts = cost_s_peaks * s_reflat / nthr
       tp = cost_p_vc * cost_vc_neval(max(min(cs%vcsearch,2),0)) * s_refl15
       if (.not.isvcpair) tp = tp / pfac
    elseif (imethod == icompare_powder) then
       ts = cost_s_profile * s_refl / nthr
       tp = cost_p_profile / nthr
    elseif (imethod == icompare_emd) then
       ts = cost_s_peaks * s_reflat
       tp = cost_p_emd * s_refl3
    elseif (imethod == icompare_rdf) then
       ts = merge(cost_s_rdfmol,cost_s_rdf,ismol) * s_rdf / nthr
       tp = cost_p_profile / nthr
    elseif (imethod == icompare_amd) then
       ts = cost_s_amd * s_at
    elseif (imethod == icompare_umeyama) then
       ts = cost_s_umeyama * s_at3 / nthr
       tp = cost_p_umeyama * s_at3 / min(pfac,max(cost_pareff * cost_molblock,1d0))
    elseif (imethod == icompare_ullmann) then
       tp = cost_p_ullmann * s_ull / min(pfac,max(cost_pareff * cost_molblock,1d0))
    end if
    tmodel = (real(n,8) * ts + npair * tp) / real(nsam,8)

    ! (emd: structures with too many peaks)
    if (imethod == icompare_emd .and. emdbig) then
       msg = "May fail: too many peaks"
       tip = "Some structures may have more than " // string(compare_emd_maxpeaks) // " diffraction peaks, &
          &which EMD cannot compare (the comparison then stops at once). Use a narrower 2θ range &
          &or another method."
       return
    end if

    ! the message, if it is long
    t = tmodel * cost_scale(imethod)
    if (t < cost_warn) return
    ! (graph matching: the sequences counted are a lower bound; unique
    ! structures: the pairs are an upper bound)
    if (imethod == icompare_ullmann .and. .not.isunique) then
       msg = "At least "
    elseif (isunique .and. imethod /= icompare_ullmann) then
       msg = "Up to "
    else
       msg = "About "
    end if
    if (t < 5400d0) then
       msg = msg // string(max(nint(t / 60d0),1)) // " min"
    elseif (t < 172800d0) then
       msg = msg // string(nint(t / 3600d0)) // " h"
    elseif (t < 8640000d0) then
       msg = msg // string(nint(t / 86400d0)) // " days"
    else
       msg = "Over 100 days"
    end if
    tip = "A rough estimate of the time this comparison takes: " // string(n+npat) // " structures and "
    if (isvcpair) then
       tip = tip // "one search for the cell."
    elseif (isunique) then
       tip = tip // "at most " // string(nint(min(npair,2d9))) // " pairs (fewer if many repeat)."
    else
       tip = tip // string(nint(min(npair,2d9))) // " pairs."
       if (nint(min(npair,2d9)) == 1) tip = tip(1:len(tip)-2) // "."
    end if
    if (imethod == icompare_ullmann) &
       tip = tip // " Graph matching can take much longer in symmetric molecules."
    tip = tip // " Press Esc to cancel a comparison that is running"

  end subroutine cost_estimate

  !> Save the plot w%cs%pngplot (iplot_*) to the PNG file w%okfile, which the file
  !> dialog gave, for a publication: drawn again in a separate ImGui
  !> context, black on white, at its size and with its axes in the
  !> window, and rendered into a framebuffer w%smap%imgscale times
  !> larger (print_image_start).
  subroutine export_plot(w)
    use utils, only: iw_plot_curves
    class(window), intent(inout), target :: w

    type(print_job) :: pj
    character(len=:), allocatable :: xlabel, ylabel, what, errprev
    integer(c_int) :: legendloc
    logical :: ok, ldum
    integer :: ipl

    ! the plot must still be the one in the window: the heat map of
    ! the last comparison, the curves of the pair chosen now
    errprev = w%errmsg
    w%errmsg = ""
    w%okmsg = ""
    ipl = w%cs%pngplot
    if (ipl == iplot_heat) then
       what = "Heat map"
       ok = w%cs%done .and. w%cs%hmtex /= 0 .and. w%cs%hmgen == w%cs%gen
       if (ok) ok = (result_view(w%cs) == iview_heat)
    elseif (ipl == iplot_pair) then
       what = "Plot"
       ok = w%cs%done .and. allocated(w%cs%pc) .and. all(w%cs%pair > 0) .and. all(w%cs%pairkey == w%cs%pair)
       if (ok) ok = (size(w%cs%pc,1) > 0)
    else
       ok = .false.
    end if
    if (ok) ok = all(w%cs%plotsize(:,ipl) > 0._c_float)
    if (.not.ok) then
       ! (keep the reason of a failed comparison in view)
       if (len_trim(errprev) > 0) then
          w%errmsg = "There is no plot to save. " // errprev
       else
          w%errmsg = "There is no plot to save"
       end if
       return
    end if
    w%smap%szmap = w%cs%plotsize(:,ipl)
    if (ipl == iplot_pair) call pair_axes(w%cs%cmp%imethod_used,xlabel,ylabel,legendloc)

    ! the plot in the print context (the plot of the pair takes the
    ! room of the color bar, which it does not have)
    call print_image_start(pj,w%smap%szmap,w%smap%imgscale)
    do while (print_image_next(pj))
       ldum = .false.
       if (ipl == iplot_heat) then
          call heat_map(w,w%smap%szmap(2),.false.,ldum,.true.)
       else
          call iw_plot_curves("##compareplot",w%cs%pc,xlabel,ylabel,-1._c_float,w%smap%szmap(2),ldum,&
             legendloc=legendloc,lims=w%cs%plotlims(:,iplot_pair),forprint=.true.)
       end if
    end do
    call print_image_finish(pj,w%okfile,what,w%errmsg,w%okmsg)

  end subroutine export_plot

  !> Delete the texture of the heat map of the compare structures
  !> window (w).
  module subroutine compare_free_texture(w)
    use interfaces_opengl3
    class(window), intent(inout), target :: w

    if (w%cs%hmtex /= 0) call glDeleteTextures(1,c_loc(w%cs%hmtex))
    w%cs%hmtex = 0

  end subroutine compare_free_texture

end submodule compare
