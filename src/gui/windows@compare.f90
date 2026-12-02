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


! Routines for the compare structures window (the COMPARE keyword).
submodule (windows) compare
  use interfaces_cimgui
  use crystalmod, only: icompare_gpwdf, icompare_powder, icompare_rdf, icompare_sorted,&
     icompare_umeyama, icompare_ullmann, icompare_amd, icompare_emd
  implicit none

  !xx! private procedures
  ! function method_requested(cs,ismol) result(imethod)
  ! function method_name(imethod) result(str)
  ! function method_isrms(imethod) result(isrms)
  ! function quantity_name(imethod) result(str)
  ! function value_string(imethod,x) result(str)
  ! function system_label(cs,i) result(str)
  ! subroutine pair_curves(cs)
  ! subroutine pair_axes(imethod,xlabel,ylabel)

  ! the methods offered for crystals and for molecules, in the order
  ! of their combos
  integer, parameter :: met_crys(0:4) = (/icompare_gpwdf,icompare_powder,icompare_rdf,&
     icompare_amd,icompare_emd/)
  integer, parameter :: met_mol(0:3) = (/icompare_ullmann,icompare_umeyama,icompare_sorted,&
     icompare_rdf/)

  ! most systems in one comparison: the result is a table with one
  ! column per system plus one, and an imgui table has 64 at most
  integer, parameter :: compare_maxsys = 63

  ! rows of the table of differences while the plot of a pair shares
  ! the window with it, and lines of the smallest plot
  integer, parameter :: compare_rows_withplot = 7
  integer, parameter :: compare_plot_minlines = 7

  ! colors of the two structures in the plot of a pair
  real(c_float), parameter :: pair_rgb(3,2) = reshape((/&
     0.95_c_float,0.35_c_float,0.20_c_float,&
     0.20_c_float,0.55_c_float,0.95_c_float/),(/3,2/))

contains

  !> Draw the compare structures window: the systems chosen in the
  !> tree are compared with each other, as COMPARE does, and the
  !> result is the difference between them (two systems) or the
  !> matrix of differences (more). The Pair section plots the
  !> functions that were compared for the pair chosen in the matrix.
  module subroutine draw_compare(w)
    use systems, only: sys, sysc, sys_init, ok_system
    use utils, only: iw_text, iw_button, iw_tooltip, iw_dragfloat_real8, iw_close_event,&
       iw_setpos_bottomright, iw_table_column, iw_table_headers_row, iw_calcheight,&
       iw_separatortext, iw_cell_right, iw_combo_simple, iw_checkbox, iw_capturing,&
       iw_separatortext_height, iw_plot_curves
    use tools_io, only: string
    class(window), intent(inout), target :: w

    integer, parameter :: itable_matrix = 1 ! the table, for table_write_*

    logical :: doquit, ldum, ismol, okcalc, hasset, ok, haspair, withplot, doscroll
    logical(c_bool) :: issel
    integer :: i, j, n, ns, nloading, nhidden, nmol, nbot, nlin, iwrite, imethod
    integer, allocatable :: idx(:)
    integer(c_int) :: tflags, legendloc
    real(c_float) :: hmin, hbelow
    type(ImVec2) :: sz0, szero
    type(c_ptr) :: clipper
    type(ImGuiListClipper), pointer :: clipper_f
    character(len=:), allocatable :: reason, tips, xlabel, ylabel
    character(len=:,kind=c_char), allocatable, target :: str1

    logical, save :: ttshown = .false. ! tooltip flag

    doquit = .false.

    ! on the first pass, use the tree selection if the user made one
    if (w%firstpass) then
       w%errmsg = ""
       w%cs%scope = 0
       if (tree_nselected() <= 1) w%cs%scope = 1
    end if

    ! the systems that will be compared: those that are loaded. The
    ! members of a collapsed group stay unloaded until the user expands
    ! the group in the tree
    call tree_system_list(idx,(w%cs%scope == 0))
    n = 0
    nloading = 0
    nhidden = 0
    nmol = 0
    do i = 1, size(idx,1)
       if (.not.ok_system(idx(i),sys_init)) then
          if (sysc(idx(i))%hidden) then
             nhidden = nhidden + 1
          else
             nloading = nloading + 1
          end if
          cycle
       end if
       n = n + 1
       idx(n) = idx(i)
       if (sys(idx(n))%c%ismolecule) nmol = nmol + 1
    end do
    ! a molecular comparison only if all of them are molecules
    ismol = (n > 0 .and. nmol == n)
    imethod = method_requested(w%cs,ismol)

    ! whether the comparison can be run and, if not, the reason
    okcalc = (n >= 2 .and. n <= compare_maxsys)
    reason = ""
    if (n < 2) then
       reason = "Choose at least two systems to compare"
    elseif (n > compare_maxsys) then
       reason = "Too many systems: at most " // string(compare_maxsys) // " can be compared"
    end if

    ! the systems
    call iw_separatortext("Systems (" // string(n) // ")",w%cs%secsys)
    if (w%cs%secsys%open) then
       call iw_text("Systems",alignframe=.true.)
       str1 = "Selected in the tree" // c_null_char // "All systems in the tree" // c_null_char
       call iw_combo_simple("##comparescope",str1,w%cs%scope,sameline=.true.)
       call iw_tooltip("Systems that are compared with each other. Select systems in the&
          & tree with control-click, shift-click, or the buttons",ttshown)

       tflags = ImGuiTableFlags_None
       tflags = ior(tflags,ImGuiTableFlags_NoSavedSettings)
       tflags = ior(tflags,ImGuiTableFlags_RowBg)
       tflags = ior(tflags,ImGuiTableFlags_Borders)
       tflags = ior(tflags,ImGuiTableFlags_ScrollY)
       str1 = "##comparesystems" // c_null_char
       sz0%x = 0._c_float
       sz0%y = iw_calcheight(5,0,.false.)
       if (igBeginTable(c_loc(str1),3,tflags,sz0,0._c_float)) then
          call iw_table_column("Id",id=0_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_column("System",id=1_c_int,flags=ImGuiTableColumnFlags_WidthStretch)
          call iw_table_column("Type",id=2_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
          call iw_table_headers_row(freezetop=.true.)
          if (n > 0) then
             clipper = ImGuiListClipper_ImGuiListClipper()
             call ImGuiListClipper_Begin(clipper,n,-1._c_float)
             do while (ImGuiListClipper_Step(clipper))
                call c_f_pointer(clipper,clipper_f)
                do i = clipper_f%DisplayStart+1, clipper_f%DisplayEnd
                   call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
                   if (igTableSetColumnIndex(0_c_int)) &
                      call iw_cell_right(string(idx(i)))
                   if (igTableSetColumnIndex(1_c_int)) &
                      call iw_text(trim(sysc(idx(i))%seed%name))
                   if (igTableSetColumnIndex(2_c_int)) then
                      if (sys(idx(i))%c%ismolecule) then
                         call iw_text("molecule")
                      else
                         call iw_text("crystal")
                      end if
                   end if
                end do
             end do
             call ImGuiListClipper_End(clipper)
             call ImGuiListClipper_destroy(clipper)
          else
             call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
             if (igTableSetColumnIndex(1_c_int)) &
                call iw_text("No systems")
          end if
          call igEndTable()
       end if

       ! how they are compared, and the systems left out
       if (n > 0) then
          call iw_text("Compared as")
          if (ismol) then
             call iw_text("molecules",sameline=.true.)
          else
             call iw_text("crystals",sameline=.true.)
          end if
          call iw_tooltip("The systems are compared as molecules only if all of them are&
             & molecules; otherwise, as crystals",ttshown)
          if (nmol > 0 .and. .not.ismol) &
             call iw_text("Molecules and crystals are mixed: the molecules are compared as&
             & crystals, in their cells",danger=.true.,wrap=.true.)
       end if
       if (nloading > 0) &
          call iw_text(string(nloading) // " more systems are still loading",danger=.true.,wrap=.true.)
       if (nhidden > 0) &
          call iw_text(string(nhidden) // " systems in collapsed groups are skipped: expand the&
          & groups in the tree to load them",danger=.true.,wrap=.true.)
    end if

    ! the method and its settings
    hasset = .not.method_isrms(imethod)
    call iw_separatortext("Method",w%cs%secmethod,hasmore=hasset)
    if (w%cs%secmethod%open) then
       call iw_text("Method",alignframe=.true.)
       if (ismol) then
          str1 = ""
          do i = 0, ubound(met_mol,1)
             str1 = str1 // method_name(met_mol(i)) // c_null_char
          end do
          call iw_combo_simple("##comparemetmol",str1,w%cs%imol,sameline=.true.,&
             tooltips="Find the sequence of atoms of one molecule that matches the other using the&
             & bonds (all the sequences compatible with them, then the one with the lowest RMS), and&
             & report the RMS of the atomic positions after the best rotation. Reliable, but it can&
             & be slow in large or very symmetric molecules" // c_null_char //&
             "Find the sequence of atoms with Umeyama's weighted graph matching and report the RMS of&
             & the atomic positions after the best rotation. Fast but approximate: check that the RMS&
             & is reasonable" // c_null_char //&
             "The atoms are in the same order in all the molecules: report the RMS of the atomic&
             & positions after the best rotation" // c_null_char //&
             "Compare the radial distribution functions of the molecules. The difference is zero&
             & for equal molecules and one at most" // c_null_char,ttshown=ttshown)
       else
          str1 = ""
          do i = 0, ubound(met_crys,1)
             str1 = str1 // method_name(met_crys(i)) // c_null_char
          end do
          call iw_combo_simple("##comparemetcrys",str1,w%cs%icrys,sameline=.true.,&
             tooltips="Compare the powder diffraction patterns with Gaussian cross-correlation&
             & functions. The difference is zero for equal crystals and one at most" // c_null_char //&
             "Compare the powder diffraction patterns with de Gelder's cross-correlation function&
             & (triangle weight). The difference is zero for equal crystals and one at most" // c_null_char //&
             "Compare the radial distribution functions of the crystals. The difference is zero&
             & for equal crystals and one at most" // c_null_char //&
             "Compare the average minimum distances: the average distance from an atom to its first,&
             & second... hundredth neighbor. The difference is a distance" // c_null_char //&
             "Compare the lists of powder diffraction peaks with the earth mover's distance. The&
             & difference is an angle" // c_null_char,ttshown=ttshown)
       end if
       ldum = iw_checkbox("Ignore hydrogens##comparenoh",w%cs%noh,labelleft=.true.)
       call iw_tooltip("Remove the hydrogen atoms from the structures before comparing them",ttshown)

       if (w%cs%secmethod%more .and. hasset) then
          if (imethod == icompare_rdf) then
             call iw_text("End distance (Å)",alignframe=.true.)
             ldum = iw_dragfloat_real8("##comparerend",x1=w%cs%rend,speed=0.1d0,min=1d0,max=50d0,&
                decimal=2,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
             call iw_tooltip("The radial distribution functions are calculated from zero to this&
                & distance. The time grows with its cube",ttshown)
             call iw_text("Peak width (Å)",alignframe=.true.,gap=.true.)
             ldum = iw_dragfloat_real8("##comparersigma",x1=w%cs%rsigma,speed=0.001d0,min=0.001d0,max=2d0,&
                decimal=3,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
             call iw_tooltip("Gaussian broadening of the peaks of the radial distribution&
                & functions (sigma)",ttshown)
          elseif (imethod == icompare_amd) then
             call iw_text("Norm",alignframe=.true.)
             str1 = "Maximum" // c_null_char // "Sum" // c_null_char // "Euclidean" // c_null_char
             call iw_combo_simple("##compareamdnorm",str1,w%cs%amdnorm,sameline=.true.,&
                tooltips="The largest of the absolute differences between the two vectors of&
                & average minimum distances (infinity-norm)" // c_null_char //&
                "The sum of the absolute differences (1-norm)" // c_null_char //&
                "The square root of the sum of the squared differences (2-norm)" // c_null_char,&
                ttshown=ttshown)
          else
             call iw_text("2θ range (°)",alignframe=.true.)
             ldum = iw_dragfloat_real8("##compareth2",x2=w%cs%th2,speed=0.1d0,min=0.01d0,max=180d0,&
                decimal=2,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
             call iw_tooltip("Initial and final angles of the powder diffraction patterns, at the&
                & wavelength below. The reflections with interplanar distance below 0.7703 Å are&
                & not compared",ttshown)
             call iw_text("Wavelength (Å)",alignframe=.true.)
             ldum = iw_dragfloat_real8("##comparelambda",x1=w%cs%lambda,speed=0.001d0,min=0.01d0,max=10d0,&
                decimal=4,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
             call iw_tooltip("Wavelength of the radiation (1.5406 Å is Cu Kα). The patterns are&
                & compared at constant interplanar distance, so the differences calculated with&
                & different wavelengths are comparable",ttshown)
             call iw_text("Polarization",alignframe=.true.,gap=.true.)
             ldum = iw_dragfloat_real8("##comparefpol",x1=w%cs%fpol,speed=0.01d0,min=0d0,max=1d0,&
                decimal=2,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
             call iw_tooltip("Polarization of the radiation: 0 for unpolarized radiation, 0.95 for&
                & synchrotron radiation",ttshown)
             if (imethod /= icompare_emd) then
                call iw_text("Peak width (°)",alignframe=.true.)
                ldum = iw_dragfloat_real8("##comparesigma",x1=w%cs%sigma,speed=0.001d0,min=0.001d0,max=5d0,&
                   decimal=3,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
                call iw_tooltip("Gaussian broadening of the diffraction peaks (sigma), in degrees&
                   & of 2θ for Cu Kα radiation",ttshown)
             end if
             if (imethod == icompare_gpwdf) then
                call iw_text("Triangle width (°)",alignframe=.true.,gap=.true.)
                ldum = iw_dragfloat_real8("##comparealpha",x1=w%cs%alpha,speed=0.001d0,min=0d0,max=10d0,&
                   decimal=3,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
                call iw_tooltip("Width of the triangle in the Gaussian cross-correlation function&
                   & (alpha), in degrees of 2θ for Cu Kα radiation: how far apart two peaks can be&
                   & and still count as overlapping",ttshown)
             end if
          end if
       end if
    end if

    ! the messages under the sections, which the box that fills the
    ! window leaves room for
    nbot = 0
    if (len_trim(reason) > 0) nbot = nbot + 1
    if (len_trim(w%errmsg) > 0) nbot = nbot + 1

    ! the pair section: the methods that compare a function of each
    ! structure. The plot shares the window with the table when there
    ! is a pair to show
    haspair = .false.
    if (w%cs%done) haspair = .not.method_isrms(w%cs%cmp%imethod_used)
    withplot = haspair .and. w%cs%secpair%open .and. all(w%cs%pair > 0)
    if (withplot) then
       ! the curves, made when the pair changes or the cache was dropped
       if (any(w%cs%pairkey /= w%cs%pair) .or. .not.allocated(w%cs%pc)) call pair_curves(w%cs)
       withplot = (size(w%cs%pc,1) > 0)
    end if
    ! (the table is smaller with the plot: the row of a new pair is
    ! brought into view, in the frame after it is chosen)
    doscroll = withplot .and. w%cs%pairscroll
    w%cs%pairscroll = .false.

    ! the result of the last comparison
    call iw_separatortext("Result",w%cs%secres)
    if (w%cs%secres%open) then
       if (.not.w%cs%done) then
          call iw_text("No comparison has been calculated",disabled=.true.)
       else
          ns = w%cs%cmp%ns
          call iw_text("Method")
          call iw_text(method_name(w%cs%cmp%imethod_used),sameline=.true.)
          ! the molecular methods need the same atoms in all the molecules
          if (w%cs%cmp%imethod_used /= w%cs%cmp%imethod) &
             call iw_text("The molecules do not have the same number of atoms of each element:&
             & their radial distribution functions were compared instead",wrap=.true.)
          do i = 1, w%cs%nmsg
             call iw_text(w%cs%msg(i)%s,danger=.true.,wrap=.true.)
          end do

          if (ns == 2) then
             ! two structures: one number
             call iw_text(quantity_name(w%cs%cmp%imethod_used))
             call iw_text(value_string(w%cs%cmp%imethod_used,w%cs%cmp%diff(1,2)),sameline=.true.)
             call iw_text("Between " // system_label(w%cs,1) // " and " // system_label(w%cs,2),wrap=.true.)
          else
             ! the matrix: one row and one column per structure
             call iw_text(quantity_name(w%cs%cmp%imethod_used))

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
             str1 = "##comparematrix" // string(ns) // c_null_char
             call igGetContentRegionAvail(sz0)
             sz0%x = 0._c_float
             if (withplot) then
                ! a few rows: the plot of the pair takes the rest
                sz0%y = iw_calcheight(min(ns+2,compare_rows_withplot),0,.false.)
             else
                ! the rest of the window, less the pair section and the
                ! messages below, but at least a few rows (the stretch
                ! beyond them is elastic)
                hbelow = nbot * igGetTextLineHeightWithSpacing()
                if (haspair) then
                   hbelow = hbelow + iw_separatortext_height()
                   if (w%cs%secpair%open) then
                      ! (a pair with nothing to plot: its names, the
                      ! value if they are two, and the notice)
                      nlin = 1
                      if (all(w%cs%pair > 0)) nlin = 2
                      if (all(w%cs%pair > 0) .and. w%cs%pair(1) /= w%cs%pair(2)) nlin = 3
                      hbelow = hbelow + nlin * igGetTextLineHeightWithSpacing()
                   end if
                end if
                hmin = iw_calcheight(6,0,.false.)
                sz0%y = max(sz0%y - hbelow,hmin)
                w%heightslack = sz0%y - hmin
             end if
             if (igBeginTable(c_loc(str1),int(ns+1,c_int),tflags,sz0,0._c_float)) then
                ! the names and the header stay in view
                call igTableSetupScrollFreeze(1_c_int,1_c_int)
                call iw_table_column("System",id=0_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
                tips = c_null_char
                do j = 1, ns
                   call iw_table_column(string(w%cs%id(j)) // "##comparecol" // string(j),id=int(j,c_int),&
                      flags=ImGuiTableColumnFlags_WidthFixed)
                   tips = tips // system_label(w%cs,j) // c_null_char
                end do
                call iw_table_headers_row(writemenu=iwrite,ttshown=ttshown,tooltips=tips)

                ! (the values are selectable when there is a plot for them)
                szero%x = 0._c_float
                szero%y = 0._c_float
                call igPushStyleVar_Vec2(ImGuiStyleVar_SelectableTextAlign,ImVec2(1._c_float,0._c_float))
                clipper = ImGuiListClipper_ImGuiListClipper()
                call ImGuiListClipper_Begin(clipper,ns,-1._c_float)
                if (doscroll) call ImGuiListClipper_ForceDisplayRangeByIndices(clipper,&
                   int(w%cs%pair(1)-1,c_int),int(w%cs%pair(1),c_int))
                call w%table_write_begin(itable_matrix,iwrite,clipper)
                do while (ImGuiListClipper_Step(clipper))
                   call c_f_pointer(clipper,clipper_f)
                   do i = clipper_f%DisplayStart+1, clipper_f%DisplayEnd
                      call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
                      if (doscroll .and. i == w%cs%pair(1)) call igSetScrollHereY(0.5_c_float)
                      ! (the columns scrolled out of view are written too)
                      ok = igTableSetColumnIndex(0_c_int)
                      if (ok .or. iw_capturing) &
                         call iw_text(system_label(w%cs,i))
                      do j = 1, ns
                         ok = igTableSetColumnIndex(int(j,c_int))
                         if (.not.ok .and. .not.iw_capturing) cycle
                         str1 = value_string(w%cs%cmp%imethod_used,w%cs%cmp%diff(i,j))
                         if (iw_capturing .or. .not.haspair) then
                            call iw_cell_right(str1)
                         else
                            ! click to choose the pair for the plot
                            issel = (all(w%cs%pair == (/i,j/)) .or. all(w%cs%pair == (/j,i/)))
                            str1 = str1 // "##comparecell" // string(i) // "_" // string(j) // c_null_char
                            if (igSelectable_Bool(c_loc(str1),issel,ImGuiSelectableFlags_None,szero)) then
                               w%cs%pair = (/i,j/)
                               w%cs%pairscroll = .true.
                            end if
                         end if
                      end do
                   end do
                end do
                call ImGuiListClipper_End(clipper)
                call ImGuiListClipper_destroy(clipper)
                call igPopStyleVar(1_c_int)
                call w%table_write_end(itable_matrix,"Comparison of structures, " //&
                   method_name(w%cs%cmp%imethod_used) // ": " // quantity_name(w%cs%cmp%imethod_used))
                call igEndTable()
             end if
          end if
       end if
    end if

    ! the pair chosen in the table: the functions that were compared
    if (haspair) then
       call iw_separatortext("Pair",w%cs%secpair)
       if (w%cs%secpair%open) then
          if (all(w%cs%pair > 0)) then
             associate(i1 => w%cs%pair(1), i2 => w%cs%pair(2))
               if (w%cs%cmp%ns > 2) then
                  if (i1 == i2) then
                     call iw_text(system_label(w%cs,i1),wrap=.true.)
                  else
                     call iw_text("Between " // system_label(w%cs,i1) // " and " //&
                        system_label(w%cs,i2),wrap=.true.)
                     call iw_text(quantity_name(w%cs%cmp%imethod_used))
                     call iw_text(value_string(w%cs%cmp%imethod_used,w%cs%cmp%diff(i1,i2)),sameline=.true.)
                  end if
               end if
             end associate

             ! (the curves of a pair chosen in this frame)
             if (any(w%cs%pairkey /= w%cs%pair) .or. .not.allocated(w%cs%pc)) call pair_curves(w%cs)
             if (size(w%cs%pc,1) == 0) then
                call iw_text("There is nothing to plot for these structures",disabled=.true.)
             else
                ! the plot fills the rest of the window
                call pair_axes(w%cs%cmp%imethod_used,xlabel,ylabel)
                call igGetContentRegionAvail(sz0)
                hmin = iw_calcheight(compare_plot_minlines,0,.false.)
                sz0%y = max(sz0%y - nbot * igGetTextLineHeightWithSpacing(),hmin)
                ! (added to the stretch of the table: in the frame the
                ! pair is chosen, the table has filled the window)
                w%heightslack = w%heightslack + sz0%y - hmin
                ! (the legend where the curves leave room: the average
                ! minimum distances grow with the neighbor)
                legendloc = ImPlotLocation_NorthEast
                if (w%cs%cmp%imethod_used == icompare_amd) legendloc = ImPlotLocation_SouthEast
                call iw_plot_curves("##compareplot",w%cs%pc,xlabel,ylabel,-1._c_float,sz0%y,w%cs%pairfit,&
                   legendloc=legendloc)
             end if
          else
             call iw_text("Click a value in the table to plot the two structures",disabled=.true.)
          end if
       end if
    end if

    ! why the comparison cannot be run, and the error message from the
    ! last one or from writing the table
    if (len_trim(reason) > 0) call iw_text(reason,wrap=.true.)
    if (len_trim(w%errmsg) > 0) call iw_text(w%errmsg,danger=.true.,wrap=.true.)

    ! run the comparison: a blocking job (run_compare) with the systems
    ! in the list now
    call iw_setpos_bottomright(len("Calculate") + len("Close"),2)
    if (iw_button("Calculate##comparecalc",danger=.true.,disabled=.not.okcalc)) then
       if (w%request_block()) then
          if (allocated(w%cs%pending)) deallocate(w%cs%pending)
          allocate(w%cs%pending(n))
          do i = 1, n
             call w%cs%pending(i)%set(idx(i))
          end do
          w%cs%pending_ismol = ismol
          w%cs%pending_method = imethod
       end if
    end if
    call iw_tooltip("Compare the systems in the list with each other",ttshown)

    ! close button
    if (iw_button("Close",sameline=.true.)) doquit = .true.

    ! exit if focused and received the close keybinding
    if (iw_close_event(w%focused(),okcloses=.false.)) doquit = .true.

    ! quit = close the window
    if (doquit) call w%end()

  end subroutine draw_compare

  !> Draw the overlay of the blocking job of the compare structures
  !> window (run_compare).
  module subroutine block_compare(w)
    use utils, only: iw_wait_overlay
    use tools_io, only: string
    use param, only: newline
    class(window), intent(inout), target :: w

    character(len=:), allocatable :: info

    info = ""
    if (allocated(w%cs%pending)) &
       info = "Systems: " // string(size(w%cs%pending,1)) // newline //&
       "Method:  " // method_name(w%cs%pending_method)
    call iw_wait_overlay("Comparing the structures...",info,.true.)

  end subroutine block_compare

  !> Run the blocking job of the compare structures window: compare
  !> the systems taken when Calculate was pressed with the settings of
  !> the form. The results on the screen are kept if the calculation
  !> is cancelled, and dropped if it fails.
  module subroutine run_compare(w)
    use systems, only: sys, sysc, sys_init
    use gui_main, only: begin_cancellable, end_cancellable
    use crystalmod, only: crystal
    use types, only: realloc
    class(window), intent(inout), target :: w

    integer :: i, ns, nmsg
    integer, allocatable :: isys(:)
    logical :: cancelled, samesys
    type(crystal), allocatable :: c(:)
    type(struct_comparison) :: cmp
    type(vstring), allocatable :: msg(:)
    character(len=:), allocatable :: errmsg

    if (.not.allocated(w%cs%pending)) return
    w%errmsg = ""

    ! the systems: all of them must still be there
    ns = size(w%cs%pending,1)
    allocate(isys(ns))
    do i = 1, ns
       isys(i) = w%cs%pending(i)%get(sys_init)
    end do
    deallocate(w%cs%pending)
    if (any(isys == 0)) then
       w%cs%done = .false.
       w%errmsg = "Some of the systems are no longer available"
       return
    end if

    ! the settings of the comparison. The end of the range and the
    ! peak width are those of the RDF if that is the method, or the
    ! method the molecular comparison falls back to
    cmp%ismol = w%cs%pending_ismol
    cmp%imethod = w%cs%pending_method
    cmp%noh = w%cs%noh
    cmp%lambda = w%cs%lambda
    cmp%lambdaset = .true.
    cmp%fpol = w%cs%fpol
    cmp%fpolset = .true.
    cmp%alpha = w%cs%alpha
    cmp%amd_norm = w%cs%amdnorm
    if (cmp%ismol .or. cmp%imethod == icompare_rdf) then
       cmp%xend = w%cs%rend / bohrtoa
       cmp%sigma = w%cs%rsigma / bohrtoa
    else
       cmp%th2ini = w%cs%th2(1)
       cmp%xend = w%cs%th2(2)
       cmp%sigma = w%cs%sigma
    end if

    ! the comparison works on copies of the structures (it removes
    ! their hydrogens, if asked to)
    allocate(c(ns),msg(10))
    do i = 1, ns
       c(i) = sys(isys(i))%c
    end do
    nmsg = 0
    call begin_cancellable()
    call cmp%setup(c,errmsg)
    call collect_warnings()
    if (len_trim(errmsg) == 0) then
       call cmp%descriptors(c,errmsg)
       call collect_warnings()
    end if
    if (len_trim(errmsg) == 0) then
       call cmp%matrix(c,errmsg)
       call collect_warnings()
    end if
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
    if (allocated(w%cs%id)) then
       if (size(w%cs%id,1) == ns) samesys = all(w%cs%id == isys)
    end if
    w%cs%cmp = cmp
    if (allocated(w%cs%id)) deallocate(w%cs%id)
    if (allocated(w%cs%name)) deallocate(w%cs%name)
    allocate(w%cs%id(ns),w%cs%name(ns))
    do i = 1, ns
       w%cs%id(i) = isys(i)
       w%cs%name(i)%s = trim(sysc(isys(i))%seed%name)
    end do
    w%cs%nmsg = nmsg
    call move_alloc(msg,w%cs%msg)
    w%cs%done = .true.

    ! the pair in the plot: the one it had if the systems are the
    ! same, the only one there is, or none yet
    if (.not.samesys) w%cs%pair = 0
    if (ns == 2) w%cs%pair = (/1,2/)
    w%cs%pairkey = 0
    if (allocated(w%cs%pc)) deallocate(w%cs%pc)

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

    if (method_isrms(imethod)) then
       if (x > 1d-3 * huge(1d0)) then
          ! no sequence of atoms matches the bonds of both molecules
          str = "no match"
       else
          str = string(x * bohrtoa,'f',decimal=5)
       end if
    elseif (imethod == icompare_amd) then
       str = string(x * bohrtoa,'f',decimal=5)
    elseif (imethod == icompare_emd) then
       str = string(x,'f',decimal=5)
    else
       str = string(x,'f',decimal=6)
    end if

  end function value_string

  !> The name of structure i of the last comparison in cs: the id of
  !> its system and its name.
  function system_label(cs,i) result(str)
    use tools_io, only: string
    type(compare_state), intent(in) :: cs
    integer, intent(in) :: i
    character(len=:), allocatable :: str

    str = string(cs%id(i)) // ": " // cs%name(i)%s

  end function system_label

  !> Make the curves of the plot for the pair of structures chosen in
  !> cs (cs%pc, one structure if both are the same; none if the
  !> method has nothing to plot for them): the functions the last
  !> comparison compared, with the distances in angstrom. A new pair
  !> also sets the axes of the plot to show its curves.
  subroutine pair_curves(cs)
    use utils, only: iw_plotcurve, iw_plotkind_line, iw_plotkind_sticks
    use tools_io, only: string
    type(compare_state), intent(inout) :: cs

    integer :: k, nk, nc
    real*8 :: xfac, yfac
    real*8, allocatable :: x(:), y(:), xs(:), ys(:)
    character(len=:), allocatable :: label
    type(iw_plotcurve) :: pc(4)

    nc = 0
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

    nk = 2
    if (cs%pair(1) == cs%pair(2)) nk = 1
    do k = 1, nk
       call cs%cmp%curve(cs%pair(k),x,y,xs,ys)
       ! (the line and the sticks of a structure are one legend entry)
       label = system_label(cs,cs%pair(k)) // "##comparecurve" // string(k)
       call add_curve(iw_plotkind_line,x,y)
       call add_curve(iw_plotkind_sticks,xs,ys)
    end do
    cs%pc = pc(1:nc)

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
      pc(nc)%rgb = pair_rgb(:,k)
      pc(nc)%x = xx * xfac
      pc(nc)%y = yy * yfac

    end subroutine add_curve

  end subroutine pair_curves

  !> The labels of the axes in the plot of a pair for comparison
  !> method imethod.
  subroutine pair_axes(imethod,xlabel,ylabel)
    integer, intent(in) :: imethod
    character(len=:), allocatable, intent(out) :: xlabel, ylabel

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

end submodule compare
