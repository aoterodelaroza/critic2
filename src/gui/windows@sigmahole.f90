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

! The sigma-holes window (the SIGMAHOLE keyword): the sigma-holes of
! an atom of a molecule, which are the maxima of the electrostatic
! potential on an isosurface of the electron density, on the side of
! the atom opposite to one of its bonds, from the wavefunction that
! is the reference field of the system. The table gives the position
! of each sigma-hole (distance to the atom and angle with the bond),
! its magnitude, its range and its size, and the surface with the
! potential on it is written to the files of the keyword.
submodule (windows) sigmahole
  use interfaces_cimgui
  use param, only: bohrtoa, hartokjmol, hartoev
  use sigmahole, only: sigmahole_maxpts
  implicit none

  !xx! private procedures
  ! function sh_options(sh,isys) result(opts)
  ! function sh_atom_label(isys,iat) result(str)

  ! the units of the magnitude (shunit_*), numbered as the entries of
  ! their combo: names, factors from atomic units, and decimals
  integer, parameter :: shunit_au = 0
  integer, parameter :: shunit_kcal = 1
  integer, parameter :: shunit_kj = 2
  integer, parameter :: shunit_ev = 3
  character(len=8), parameter :: shunit_name(0:3) = (/"a.u.    ","kcal/mol","kJ/mol  ","eV      "/)
  real*8, parameter :: shunit_fac(0:3) = (/1d0,hartokjmol/4.184d0,hartokjmol,hartoev/)
  integer, parameter :: shunit_dec(0:3) = (/6,2,2,4/)

  ! the electron density of the isosurface (a.u.)
  real*8, parameter :: isoval_min = 1d-6
  real*8, parameter :: isoval_max = 1d0

  ! the maximum angle (degrees)
  real*8, parameter :: maxang_min = 1d0
  real*8, parameter :: maxang_max = 179d0

  ! the least number of points around the axis and along the angle
  integer(c_int), parameter :: npts_min(2) = (/4_c_int,3_c_int/)

  ! minimum height of the table (rows, with the header)
  integer, parameter :: table_minlines = 5

  ! the markers in the view: halos on the atom with the sigma-holes and
  ! on the atom bonded to it (colors, opacity, radius relative to the
  ! covalent radius, and least radius in bohr)
  real(c_float), parameter :: atom_rgb(3) = (/1.0_c_float,0.6_c_float,0.1_c_float/)
  real(c_float), parameter :: base_rgb(3) = (/0.2_c_float,0.7_c_float,1.0_c_float/)
  real(c_float), parameter :: halo_alpha = 0.35_c_float
  real*8, parameter :: halo_scale = 0.85d0
  real*8, parameter :: halo_radmin = 0.5d0
  ! and spheres at the sigma-holes, joined to the atom by lines, as
  ! the sigma-hole surface draws them (sighole_rgb and the rest, in
  ! representations); that of the row under the mouse is larger and
  ! in this color (radius in bohr)
  real(c_float), parameter :: hover_rgb(3) = (/1.0_c_float,1.0_c_float,0.2_c_float/)
  real*8, parameter :: hole_radhover = 0.45d0

  ! tags of the transient objects of the window in the view (shapes):
  ! the marks on the atoms and the sigma-hole of the row under the
  ! mouse, which are previews, and the sigma-holes when no object of
  ! the view draws them, which the exported images have
  integer, parameter :: itag_markers = 1
  integer, parameter :: itag_holes = 2

  ! the name of the sigma-hole surface of an atom starts with this
  character(len=*), parameter :: object_name = "Sigma-Holes of "

contains

  !> Draw the sigma-holes window: the sigma-holes of an atom of the
  !> molecule shown by the anchor view, on the side opposite to its
  !> bond with another atom, or to each of its bonds (one calculation
  !> for each), from the reference field, as SIGMAHOLE calculates
  !> them. The calculation is a blocking job (run_sigmahole),
  !> requested with Calculate.
  module subroutine draw_sigmahole(w)
    use systems, only: sys, sysc, sys_init, ok_system, sighole_find
    use sigmahole, only: sigmahole_options, sigmahole_check
    use utils, only: iw_text, iw_button, iw_tooltip, iw_close_event, iw_setpos_bottomright,&
       iw_separatortext, iw_combo_simple, iw_inputint, iw_dragfloat_real8, iw_calcheight,&
       iw_table_column, iw_table_headers_row, iw_cell_right, iw_highlight_selectable, iw_checkbox,&
       iw_colorbar, iw_colormap_widget, iw_maprange_widgets, iw_opacity_widget
    use tools_io, only: string
    class(window), intent(inout), target :: w

    integer, parameter :: itable_holes = 1 ! the table, for table_write_*

    logical :: doquit, goodsys, syschanged, ismol, okset, stale, ch, ldum, hasall, hasres, dispch
    logical :: viewok, showcb, rangeok
    integer :: isys, iview, istat, iref, ncand, icand, icombo, ioff, i, k, ihover, nholes, ndrops
    integer :: ie, irep
    integer :: atpick(4)
    integer, allocatable :: cand(:), bases(:)
    real*8 :: xc(3)
    type(sigmahole_options) :: opts
    character(len=:), allocatable :: errset, dropmsg
    character(len=:,kind=c_char), allocatable :: strcand

    logical, save :: ttshown = .false. ! tooltip flag

    ! this window operates on the system shown by its anchor view
    doquit = .not.w%anchor(iview,isys,syschanged)
    goodsys = .not.doquit
    if (goodsys) goodsys = ok_system(isys,sys_init)
    ismol = .false.
    if (goodsys) ismol = sys(isys)%c%ismolecule .and. sys(isys)%c%ncel > 1

    ! initialize the state on the first pass
    if (w%firstpass) then
       w%sh = sigmahole_state()
       w%errmsg = ""
    end if

    ! a new system: no atoms chosen and no results; the rest of the
    ! form stays as it is
    if (goodsys) then
       if (.not.w%sh%sys%is(isys) .or. syschanged) then
          call w%sh%sys%set(isys)
          call cancel_pick()
          w%errmsg = ""
          call w%table_write_cancel()
          w%sh%ix = 0
          w%sh%ib = 0
          w%sh%newres = .false.
       end if
       ! the system has no sigma-holes while its atoms are being moved
       ! in a view (the view discards them): no table to write
       if (atoms_moving(isys)) call w%table_write_cancel()
    end if

    ! a pending pick in the view it was armed on; dropped, releasing the
    ! view, if the system is not ready or the window moved to another view
    if (w%sh%picking) then
       if (goodsys .and. ismol .and. iview == w%sh%pickview) then
          call view_pick_result(iview,w%id,isys,w%sh%pick,istat,xc,atidx=atpick)
          if (istat == ipick_point .and. atpick(1) > 0) then
             w%sh%ix = atpick(1)
             call w%table_write_cancel()
          end if
          if (istat /= ipick_pending) w%sh%picking = .false.
       else
          call cancel_pick()
       end if
    end if

    okset = .false.
    stale = .false.
    hasres = .false.
    viewok = .false.
    showcb = w%sh%showsurf
    rangeok = .false.
    ihover = 0
    ie = 0
    irep = 0
    if (goodsys) then
       ! the system and the field
       iref = sys(isys)%iref
       call iw_text("System",highlight=.true.)
       call iw_text(string(isys) // ": " // trim(sysc(isys)%seed%name),sameline=.true.)
       call iw_text("Field")
       if (sys(isys)%goodfield(iref)) then
          call iw_text(string(iref) // ": " // trim(sys(isys)%f(iref)%name),sameline=.true.)
       else
          call iw_text("<field not available>",sameline=.true.)
       end if
       call iw_tooltip("The reference field of the system: the wavefunction the electron density&
          & and the electrostatic potential are calculated from",ttshown)
    end if

    if (goodsys .and. ismol) then
       ! the atoms: those of the form if they are still atoms of the
       ! molecule, and the second one of those the first can go with
       call set_atoms()

       ! the sigma-holes that the system has for the atom, and the
       ! object that draws them in the view
       ie = sighole_find(isys,w%sh%ix)
       hasres = (ie > 0)
       viewok = associated(win(iview)%sc)
       if (viewok) viewok = (win(iview)%sc%isinit /= 0)
       call surface_object()

       call iw_separatortext("Atoms",w%sh%secatoms)
       if (w%sh%secatoms%open) then
          call iw_text("Atom",alignframe=.true.)
          ldum = draw_anchor_button(iview,isys,int((/w%sh%ix,0,0,0/),c_int),"##sigmaholeatom",&
             sameline=.true.,inert=.true.)
          call iw_tooltip("Atom whose sigma-holes are calculated (marked in orange in the view): its&
             & species and its index in the molecule",ttshown)
          if (iw_button("Pick##sigmaholepick",sameline=.true.,disabled=w%sh%picking)) then
             w%sh%picking = .true.
             w%sh%pickview = iview
             call w%sh%pick%arm()
             call win(iview)%viewmode_set_forced(vm_pick_atom,"Pick the atom with the sigma-holes",w%id)
          end if
          call iw_tooltip("Pick the atom in the view",ttshown)
          ! (with several atoms bonded, all of them is the first option)
          strcand = ""
          ioff = 0
          if (hasall) then
             strcand = "All" // c_null_char
             ioff = 1
          end if
          icombo = icand + ioff
          if (hasall .and. w%sh%allbonds) icombo = 0
          do i = 1, ncand
             strcand = strcand // sh_atom_label(isys,cand(i)) // c_null_char
          end do
          call iw_text("Bonded to",alignframe=.true.,gap=.true.)
          call iw_combo_simple("##sigmaholebase",strcand,icombo,sameline=.true.,changed=ch)
          if (ch) then
             if (hasall) w%sh%allbonds = (icombo == 0)
             i = icombo - ioff + 1
             if (i >= 1 .and. i <= ncand) w%sh%ib = cand(i)
          end if
          call iw_tooltip("The sigma-holes are searched for on the side of the atom opposite to its&
             & bond with this one (marked in blue in the view): around the continuation of the line&
             & that goes from this atom to it. The atoms listed are those bonded to the atom (all the&
             & others if it has no bonds). All: opposite to each of its bonds, with one calculation&
             & for each",ttshown)
       end if

       ! the atoms bonded the calculation is for
       if (hasall .and. w%sh%allbonds) then
          bases = cand(1:ncand)
       else
          bases = (/w%sh%ib/)
       end if

       ! the surface
       call iw_separatortext("Surface",w%sh%secsurf,hasmore=.true.)
       if (w%sh%secsurf%open) then
          call iw_text("Density (a.u.)",alignframe=.true.)
          ch = iw_dragfloat_real8("##sigmaholeisoval",x1=w%sh%isoval,speed=0.01d0*max(w%sh%isoval,isoval_min),&
             min=isoval_min,max=isoval_max,sig=4,sameline=.true.)
          w%sh%isoval = max(min(w%sh%isoval,isoval_max),isoval_min)
          call iw_tooltip("Electron density of the isosurface on which the electrostatic potential is&
             & examined: the surface of the molecule (ctrl+click to type a value, e.g. 2e-3)",ttshown)
          if (w%sh%secsurf%more) then
             call iw_text("Maximum angle (°)",alignframe=.true.,gap=.true.)
             ch = iw_dragfloat_real8("##sigmaholemaxang",x1=w%sh%maxang,speed=0.5d0,min=maxang_min,&
                max=maxang_max,decimal=1,sameline=.true.,flags=ImGuiSliderFlags_AlwaysClamp)
             w%sh%maxang = max(min(w%sh%maxang,maxang_max),maxang_min)
             call iw_tooltip("The part of the surface examined: up to this angle from the continuation&
                & of the bond, seen from the atom (90° is the half of the surface on the far side&
                & of the bond). With a wide angle the surface may reach the rest of the molecule,&
                & where it is not found",ttshown)
             call iw_text("Points",alignframe=.true.)
             ch = iw_inputint("##sigmaholenu",w%sh%npts(1),width=6,sameline=.true.,notlive=.true.)
             call iw_tooltip("Number of points around the axis of the bond (" // string(npts_min(1)) //&
                " to " // string(sigmahole_maxpts) // "). The time of the calculation is proportional&
                & to the product of the two numbers of points",ttshown)
             call iw_text("×",sameline=.true.)
             ch = iw_inputint("##sigmaholenv",w%sh%npts(2),width=6,sameline=.true.,notlive=.true.)
             call iw_tooltip("Number of points along the angle from the axis of the bond (" //&
                string(npts_min(2)) // " to " // string(sigmahole_maxpts) // ")",ttshown)
             w%sh%npts = max(min(w%sh%npts,int(sigmahole_maxpts,c_int)),npts_min)
          end if
       end if

       ! the surface of the results in the view
       call iw_separatortext("Display",w%sh%secdisp,hasmore=.true.)
       if (w%sh%secdisp%open) then
          ! (these are the settings of the object of the atom in the
          ! view, which is made when the surface is first shown)
          ! (the box says whether the object of this atom is shown;
          ! the user's choice is also the one for the atoms that have
          ! no object yet)
          ch = iw_checkbox("Show surface",showcb,labelleft=.true.)
          call iw_tooltip("Draw in the view the part of the surface that was examined, colored by&
             & the electrostatic potential on it, with the sigma-holes: an object of the view (a&
             & sigma-hole surface), which stays when this window is closed. Each atom has its own",&
             ttshown)
          if (ch) then
             w%sh%showsurf = showcb
             call show_object(showcb)
          end if
          dispch = iw_opacity_widget(w%sh%surfalpha,"sigmahole","surface",ttshown)
          if (w%sh%secdisp%more) then
             ldum = .false. ! no automatic colormap here
             ch = iw_colormap_widget(w%sh%icmap,ldum,"sigmahole","Colors the electrostatic potential is&
                & drawn with",.false.,ttshown)
             dispch = dispch .or. ch
             ch = iw_maprange_widgets(w%sh%maprange,w%sh%maprange_auto,rangeok,"sigmahole",&
                "Span the colormap over the electrostatic potential on this surface, in a range&
                & symmetric about zero. Give a range (in the magnitude units of the table) to&
                & compare the colors of the surfaces of several atoms",ttshown,scale=shunit_fac(w%sh%iunit))
             dispch = dispch .or. ch
          end if
          if (dispch .and. irep > 0) then
             call style_object()
             call win(iview)%sc%undo_note("Edit " // trim(win(iview)%sc%rep(irep)%name))
          end if

          ! the scale of the colors, in the units of the magnitude
          ! (empty until the surface is drawn with them)
          if (showcb) then
             call iw_text("Potential (" // trim(shunit_name(w%sh%iunit)) // ")",alignframe=.true.)
             call iw_tooltip("The colors of the electrostatic potential on the surface, in the&
                & magnitude units of the table",ttshown)
             call igSameLine(0._c_float,-1._c_float)
             call iw_colorbar(w%sh%icmap,shunit_fac(w%sh%iunit) * w%sh%maprange(1),&
                shunit_fac(w%sh%iunit) * w%sh%maprange(2),rangeok)
          end if
       end if

       ! whether the form can be calculated, and whether the results
       ! are those of the form
       ! (the atoms bonded are all good if the first is: see set_atoms)
       opts = sh_options(w%sh,isys)
       opts%ib = bases(1)
       call sigmahole_check(sys(isys),opts,errset)
       okset = (len_trim(errset) == 0)
       dropmsg = ""
       nholes = 0
       ndrops = 0
       if (hasres) then
          associate(sg => sysc(isys)%sighole(ie))
            stale = (sg%opts%ifield /= opts%ifield .or. sg%opts%ix /= opts%ix .or.&
               sg%opts%nu /= opts%nu .or. sg%opts%nv /= opts%nv .or. sg%opts%isoval /= opts%isoval .or.&
               sg%opts%maxang /= opts%maxang .or. size(sg%res,1) /= size(bases,1))
            if (.not.stale) stale = any(sg%res%ib /= bases)
            nholes = sum(sg%res%nhole)
            ndrops = sum(sg%res%ndrop)
          end associate
       end if

       ! the results
       if (hasres) then
          if (ndrops > 0) &
             dropmsg = "Maxima on the grid of points left out, the potential increases away from them: " //&
             string(ndrops)
          call iw_separatortext("Sigma-holes (" // string(nholes) // ")",w%sh%secres)
       else
          call iw_separatortext("Sigma-holes",w%sh%secres)
       end if
       if (w%sh%secres%open) call draw_results()

       ! the atoms of the form and the sigma-holes in the view
       ! (whichever sections are open)
       call draw_markers()

       ! the notes, what is wrong with the form, and the messages
       if (len(dropmsg) > 0) call iw_text(dropmsg,wrap=.true.)
       if (.not.okset) call iw_text(errset,danger=.true.,wrap=.true.)
    elseif (goodsys) then
       call iw_text("Sigma-holes can be calculated only in molecules with two or more atoms",&
          danger=.true.,wrap=.true.)
    end if
    if (goodsys) then
       if (len_trim(w%errmsg) > 0) call iw_text(w%errmsg,danger=.true.,wrap=.true.)
    end if

    ! bottom row: calculate, close
    call iw_setpos_bottomright(len("Calculate") + len("Close"),2)
    if (iw_button("Calculate##sigmaholecalc",danger=.true.,&
       disabled=.not.(okset .and. (stale .or. .not.hasres)))) call request_job()
    call iw_tooltip("Calculate the sigma-holes of the atom (Esc cancels the calculation)",ttshown,&
       whendisabled=.true.)
    if (iw_button("Close",sameline=.true.)) doquit = .true.

    ! exit if focused and received the close keybinding
    if (iw_close_event(w%focused(),okcloses=.false.)) doquit = .true.

    ! quit = close the window
    if (doquit) then
       call cancel_pick()
       call w%end()
    end if

  contains

    !> The sigma-hole surface of the atom in the anchor view (irep,
    !> zero if it has none), whose settings are those of the display
    !> section: they are read from it, with whether it is shown
    !> (showcb) and whether it is drawn with the range it has
    !> (rangeok). After a calculation, the object is made (or shown),
    !> if the user wants the surfaces shown. If the atom has
    !> sigma-holes and no object, the object was removed or never
    !> asked for: the surface is not shown.
    subroutine surface_object()
      use representations, only: reptype_surface, repflavor_sigsurface

      irep = 0
      if (.not.viewok) return
      associate(sc => win(iview)%sc)
        if (allocated(sc%rep)) then
           do i = 1, sc%nrep
              if (.not.sc%rep(i)%isinit .or. sc%rep(i)%owner /= 0) cycle
              if (sc%rep(i)%type /= reptype_surface .or. sc%rep(i)%flavor /= repflavor_sigsurface) cycle
              if (sc%rep(i)%surf%iat /= w%sh%ix) cycle
              irep = i
              exit
           end do
        end if
        if (w%sh%newres) then
           w%sh%newres = .false.
           if (irep > 0) then
              ! an object that the atom had: its colors are not those
              ! of the new sigma-holes until it is drawn again, and
              ! its name, if it is the one it was given, may be that
              ! of another atom that had this number
              sc%rep(irep)%surf%mapped = .false.
              sc%forcebuildlists = .true.
              if (index(sc%rep(irep)%name,object_name) == 1) &
                 sc%rep(irep)%name = object_name // sh_atom_label(isys,w%sh%ix)
           end if
           if (hasres .and. w%sh%showsurf) call show_object(.true.)
        end if
      end associate
      if (irep > 0) then
         associate(r => win(iview)%sc%rep(irep))
           showcb = r%shown
           rangeok = hasres .and. r%surf%mapped
           w%sh%surfalpha = r%surf%alpha
           w%sh%icmap = r%surf%icmap
           w%sh%maprange = r%surf%maprange
           w%sh%maprange_auto = r%surf%maprange_auto
         end associate
      elseif (hasres) then
         showcb = .false.
      end if

    end subroutine surface_object

    !> Show or hide the sigma-hole surface of the atom in the anchor
    !> view, as a step of the history of the view. To show it, the
    !> object is made if the view has none and the atom has
    !> sigma-holes, with the settings of the display section.
    subroutine show_object(show)
      use representations, only: reptype_surface, repflavor_sigsurface
      logical, intent(in) :: show

      if (.not.viewok) return
      associate(sc => win(iview)%sc)
        if (irep == 0) then
           if (.not.(show .and. hasres)) return
           call sc%add_representation(reptype_surface,repflavor_sigsurface,id=irep)
           if (irep <= 0) then
              irep = 0
              w%errmsg = "The surface could not be added to the view"
              return
           end if
           sc%rep(irep)%surf%iat = w%sh%ix
           sc%rep(irep)%name = object_name // sh_atom_label(isys,w%sh%ix)
           sc%rep(irep)%shown = .true.
           call style_object()
           call sc%undo_note("Add " // trim(sc%rep(irep)%name))
        elseif (sc%rep(irep)%shown .neqv. show) then
           sc%rep(irep)%shown = show
           sc%forcebuildlists = .true.
           if (show) then
              call sc%undo_note("Show " // trim(sc%rep(irep)%name))
           else
              call sc%undo_note("Hide " // trim(sc%rep(irep)%name))
           end if
        end if
      end associate

    end subroutine show_object

    !> Give the sigma-hole surface of the atom in the anchor view, if
    !> it has one, the settings of the display section.
    subroutine style_object()

      if (irep == 0) return
      associate(sc => win(iview)%sc)
        sc%rep(irep)%surf%alpha = w%sh%surfalpha
        sc%rep(irep)%surf%icmap = w%sh%icmap
        sc%rep(irep)%surf%maprange = w%sh%maprange
        sc%rep(irep)%surf%maprange_auto = w%sh%maprange_auto
        sc%forcebuildlists = .true.
      end associate

    end subroutine style_object

    !> Number of atoms bonded to cell atom iat.
    function nbonded(iat) result(n)
      integer, intent(in) :: iat
      integer :: n

      n = 0
      associate(c => sys(isys)%c)
        if (.not.allocated(c%nstar)) return
        if (iat > size(c%nstar,1)) return
        n = c%nstar(iat)%ncon
      end associate

    end function nbonded

    !> Set the atoms of the form. The atom with the sigma-holes: the
    !> one it has, if it is an atom of the molecule; otherwise, the
    !> heaviest atom with a bond (the first atom, if there are no
    !> bonds). The atom bonded to it: the one of the form, if it is
    !> one of the atoms it can go with (cand(1:ncand); the atoms bonded
    !> to the first or, if it has none, all the other atoms), otherwise
    !> the first of them, and its position in cand (icand, from zero).
    !> hasall: the atom has several atoms bonded, so the calculation
    !> can be for all of them.
    subroutine set_atoms()
      integer :: zmax, z, j

      associate(c => sys(isys)%c)
        if (w%sh%ix < 1 .or. w%sh%ix > c%ncel) then
           w%sh%ix = 1
           zmax = 0
           do i = 1, c%ncel
              if (nbonded(i) == 0) cycle
              z = c%spc(c%atcel(i)%is)%z
              if (z > zmax) then
                 zmax = z
                 w%sh%ix = i
              end if
           end do
        end if

        ncand = 0
        allocate(cand(c%ncel))
        do i = 1, nbonded(w%sh%ix)
           j = c%nstar(w%sh%ix)%idcon(i)
           if (j < 1 .or. j > c%ncel .or. j == w%sh%ix) cycle
           if (any(cand(1:ncand) == j)) cycle
           ncand = ncand + 1
           cand(ncand) = j
        end do
        hasall = (ncand > 1)
        if (ncand == 0) then
           do i = 1, c%ncel
              if (i == w%sh%ix) cycle
              ncand = ncand + 1
              cand(ncand) = i
           end do
        end if
      end associate

      icand = 0
      do i = 1, ncand
         if (cand(i) == w%sh%ib) icand = i - 1
      end do
      w%sh%ib = cand(icand+1)

    end subroutine set_atoms

    !> The section of the results: the units of the magnitude, what the
    !> results are of (with a note if they are not those of the form),
    !> and the table of the sigma-holes.
    subroutine draw_results()
      integer(c_int) :: tflags
      integer :: iwrite, iu, irow
      type(ImVec2) :: sz0
      character(len=:,kind=c_char), allocatable, target :: str1
      character(len=:), allocatable :: note
      real(c_float) :: hbelow

      call iw_text("Magnitude units",alignframe=.true.)
      call iw_combo_simple("##sigmaholeunit","a.u." // c_null_char // "kcal/mol" // c_null_char //&
         "kJ/mol" // c_null_char // "eV" // c_null_char,w%sh%iunit,sameline=.true.,changed=ch)
      if (ch) call w%table_write_cancel()
      iu = w%sh%iunit
      call iw_tooltip("Units of the electrostatic potential in the table and in the scale of the&
         & colors: atomic units, or the energy of a unit positive charge at the point",ttshown)
      ! (in this line, which is always there: nothing moves when the
      ! note comes and goes)
      if (hasres .and. stale) call iw_text("Press Calculate to update",danger=.true.,gap=.true.)

      if (.not.hasres) then
         if (okset) call iw_text("Press Calculate to find the sigma-holes",disabled=.true.)
         return
      end if

      ! what the results are of
      call iw_text(sysc(isys)%sighole(ie)%title,disabled=.true.)
      if (nholes == 0) then
         call iw_text("The electrostatic potential has no maximum on this part of the surface",wrap=.true.)
         return
      end if

      ! the table takes the rest of the window, leaving room for the
      ! messages that come after it, but at least a few rows (the
      ! stretch beyond them is elastic)
      hbelow = message_height(dropmsg)
      if (.not.okset) hbelow = hbelow + message_height(errset)
      hbelow = hbelow + message_height(w%errmsg)
      tflags = ImGuiTableFlags_None
      tflags = ior(tflags,ImGuiTableFlags_NoSavedSettings)
      tflags = ior(tflags,ImGuiTableFlags_RowBg)
      tflags = ior(tflags,ImGuiTableFlags_Borders)
      tflags = ior(tflags,ImGuiTableFlags_SizingFixedFit)
      tflags = ior(tflags,ImGuiTableFlags_ScrollX)
      tflags = ior(tflags,ImGuiTableFlags_ScrollY)
      str1 = "##sigmaholetable" // c_null_char
      call igGetContentRegionAvail(sz0)
      sz0%x = 0._c_float
      sz0%y = max(sz0%y - hbelow,iw_calcheight(table_minlines,0,.false.))
      w%heightslack = sz0%y - iw_calcheight(table_minlines,0,.false.)
      if (.not.igBeginTable(c_loc(str1),8,tflags,sz0,0._c_float)) return
      call iw_table_column("Id",id=0_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
      call iw_table_column("Opposite to",id=1_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
      call iw_table_column("Distance (Å)",id=2_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
      call iw_table_column("Angle (°)",id=3_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
      call iw_table_column("Magnitude (" // trim(shunit_name(iu)) // ")",id=4_c_int,&
         flags=ImGuiTableColumnFlags_WidthFixed)
      call iw_table_column("Range (Å)",id=5_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
      call iw_table_column("Size (Å²)",id=6_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
      call iw_table_column("Notes",id=7_c_int,flags=ImGuiTableColumnFlags_WidthFixed)
      call iw_table_headers_row(freezetop=.true.,writemenu=iwrite,ttshown=ttshown,tooltips=&
         "" // c_null_char //&
         "The atom at the other end of the bond: the sigma-hole is on the side of the atom opposite&
         & to its bond with this one" // c_null_char //&
         "Distance from the atom to the sigma-hole" // c_null_char //&
         "Linearity: the angle between the bond and the line from the atom to the sigma-hole (180°&
         & on the continuation of the bond)" // c_null_char //&
         "Electrostatic potential at the sigma-hole" // c_null_char //&
         "Distance from the atom to the point where the electrostatic potential changes sign, going&
         & away from the atom through the sigma-hole (n/a if it does not change sign nearby)" // c_null_char //&
         "Area of the region of the surface around the sigma-hole where the electrostatic potential&
         & is positive (n/a if the region has several maxima or the potential is not&
         & positive)" // c_null_char //&
         "Not refined: the position could not be refined, and the values are those of a point of&
         & the grid. Region with several maxima: the region of positive potential around the&
         & sigma-hole has other maxima, and no size is given. At maximum angle: that region reaches&
         & the edge of the part of the surface examined, and the size is that of the part&
         & inside" // c_null_char)

      call w%table_write_begin(itable_holes,iwrite)
      associate(sg => sysc(isys)%sighole(ie))
        irow = 0
        do k = 1, size(sg%res,1)
           do i = 1, sg%res(k)%nhole
              irow = irow + 1
              associate(h => sg%res(k)%hole(i))
                call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
                if (cell(0)) &
                   call iw_cell_right(string(irow))
                ! selectable spans the row (outside the column block, so it
                ! survives column 0 being clipped); hovering it marks its
                ! sigma-hole in the view
                if (iw_highlight_selectable("##sigmaholerow" // string(irow))) ihover = irow
                if (cell(1)) &
                   call iw_text(sh_atom_label(isys,sg%res(k)%ib))
                if (cell(2)) &
                   call iw_cell_right(string(h%dist*bohrtoa,'f',decimal=4))
                if (cell(3)) &
                   call iw_cell_right(string(h%ls,'f',decimal=2))
                if (cell(4)) &
                   call iw_cell_right(string(h%ms*shunit_fac(iu),'f',decimal=shunit_dec(iu)))
                if (cell(5)) then
                   if (h%rs > 0d0) then
                      call iw_cell_right(string(h%rs*bohrtoa,'f',decimal=4))
                   else
                      call iw_cell_right("n/a")
                   end if
                end if
                if (cell(6)) then
                   if (h%ss > 0d0) then
                      call iw_cell_right(string(h%ss*bohrtoa**2,'f',decimal=4))
                   else
                      call iw_cell_right("n/a")
                   end if
                end if
                if (cell(7)) then
                   note = ""
                   if (.not.h%refined) note = "Not refined"
                   if (h%nmaxreg > 1) then
                      if (len(note) > 0) note = note // "; "
                      note = note // "Region with " // string(h%nmaxreg) // " maxima"
                   elseif (h%nmaxreg == 1 .and. h%atlimit) then
                      if (len(note) > 0) note = note // "; "
                      note = note // "At maximum angle"
                   end if
                   call iw_text(note)
                end if
              end associate
           end do
        end do
        call w%table_write_end(itable_holes,table_title("Sigma-holes of " // sg%title,isys))
      end associate
      call igEndTable()

    end subroutine draw_results

    !> Mark in the anchor view the atom with the sigma-holes and the
    !> atoms bonded to it that the calculation is for, as the form has
    !> them, with translucent halos, and the sigma-hole of the row
    !> under the mouse (ihover), with a sphere on the surface joined
    !> to its atom by a line, larger than the others and in another
    !> color: previews, which the exported images do not have. The
    !> sigma-holes are drawn by the sigma-hole surface of the atom,
    !> if it wants them, or here, in the same way, if the view does
    !> not show that object.
    subroutine draw_markers()
      use representations, only: rep_shape, sighole_rgb, sighole_rgb_neg, sighole_rad, sighole_linerad
      type(rep_shape), allocatable :: shp(:), shh(:)
      real*8 :: x0(3), xh(3)
      real(c_float) :: rgb(3)
      integer :: n, nh, irow
      logical :: objshown

      if (.not.viewok) return
      objshown = .false.
      if (irep > 0) objshown = win(iview)%sc%rep(irep)%shown

      ! the atoms
      allocate(shp(1 + size(bases,1) + 2),shh(2 * nholes))
      shp(1) = atom_halo(w%sh%ix,atom_rgb)
      do k = 1, size(bases,1)
         shp(1+k) = atom_halo(bases(k),base_rgb)
      end do
      n = 1 + size(bases,1)

      ! the sigma-holes (none if the atom has no results)
      nh = 0
      irow = 0
      if (hasres) then
         do k = 1, size(sysc(isys)%sighole(ie)%res,1)
            associate(res => sysc(isys)%sighole(ie)%res(k))
              x0 = res%x0 + sys(isys)%c%molx0
              do i = 1, res%nhole
                 irow = irow + 1
                 xh = res%hole(i)%x + sys(isys)%c%molx0
                 if (.not.objshown) then
                    rgb = sighole_rgb
                    if (res%hole(i)%ms <= 0d0) rgb = sighole_rgb_neg
                    shh(nh+1:nh+2) = hole_shapes(x0,xh,sighole_rad,sighole_linerad,rgb)
                    nh = nh + 2
                 end if
                 if (irow == ihover) then
                    shp(n+1:n+2) = hole_shapes(x0,xh,hole_radhover,2d0 * sighole_linerad,hover_rgb)
                    n = n + 2
                 end if
              end do
            end associate
         end do
      end if
      call win(iview)%sc%show_transient_shapes(w%uid,itag_markers,shp(1:n))
      call win(iview)%sc%show_transient_shapes(w%uid,itag_holes,shh(1:nh),preview=.false.)

    end subroutine draw_markers

    !> The two shapes that mark a sigma-hole at xh of the atom at x0
    !> (bohr, in the frame of the shapes): a sphere of radius rad and
    !> a line of radius radl to the atom, in color rgb.
    function hole_shapes(x0,xh,rad,radl,rgb) result(shp)
      use representations, only: rep_shape, shapekind_sphere, shapekind_cylinder
      real*8, intent(in) :: x0(3), xh(3), rad, radl
      real(c_float), intent(in) :: rgb(3)
      type(rep_shape) :: shp(2)

      shp(1) = rep_shape(kind=shapekind_sphere,x1=xh,rad=rad,rgb=rgb,rim=.true.)
      shp(2) = rep_shape(kind=shapekind_cylinder,x1=x0,&
         v=reshape((/xh-x0,0d0,0d0,0d0,0d0,0d0,0d0/),(/3,3/)),rad=radl,rgb=rgb)

    end function hole_shapes

    !> The halo around cell atom iat, with color rgb (the shapes are in
    !> the absolute frame of the molecule: molx0 is added).
    function atom_halo(iat,rgb) result(sh)
      use representations, only: rep_shape, shapekind_sphere
      use param, only: atmcov0
      integer, intent(in) :: iat
      real(c_float), intent(in) :: rgb(3)
      type(rep_shape) :: sh

      associate(c => sys(isys)%c)
        sh = rep_shape(kind=shapekind_sphere,x1=c%atcel(iat)%r + c%molx0,&
           rad=max(halo_scale * atmcov0(c%spc(c%atcel(iat)%is)%z),halo_radmin),&
           rgb=rgb,alpha=halo_alpha,rim=.true.)
      end associate

    end function atom_halo

    !> Move to column icol (from zero) of the current row of the
    !> table. True if its cell has to be drawn: it is in view, or the
    !> table is being written (the columns scrolled out of view are
    !> written too).
    function cell(icol)
      use utils, only: iw_capturing
      integer, intent(in) :: icol
      logical :: cell

      cell = igTableSetColumnIndex(int(icol,c_int))
      cell = cell .or. iw_capturing

    end function cell

    !> Height that a message of the window takes under the table,
    !> wrapped at the width of the window (zero if it is empty).
    function message_height(msg) result(h)
      use gui_main, only: g
      character(len=*), intent(in) :: msg
      real(c_float) :: h

      character(kind=c_char,len=:), allocatable, target :: str1
      type(ImVec2) :: sz, szavail

      h = 0._c_float
      if (len_trim(msg) == 0) return
      call igGetContentRegionAvail(szavail)
      str1 = trim(msg) // c_null_char
      call igCalcTextSize(sz,c_loc(str1),c_null_ptr,.false._c_bool,szavail%x)
      h = sz%y + g%Style%ItemSpacing%y

    end function message_height

    !> Request the blocking job that calculates the sigma-holes of the
    !> form (run_sigmahole).
    subroutine request_job()

      w%errmsg = ""
      call cancel_pick()
      if (.not.w%request_block()) return
      w%sh%jsys = isys
      w%sh%jib = bases

    end subroutine request_job

    !> Forget a pending pick and release the view it was armed on.
    subroutine cancel_pick()
      if (.not.w%sh%picking) return
      if (w%sh%pickview >= 1 .and. w%sh%pickview <= nwin) &
         call win(w%sh%pickview)%viewmode_release_forced(w%id)
      w%sh%picking = .false.
    end subroutine cancel_pick

  end subroutine draw_sigmahole

  !> Draw the overlay of the pending job of the sigma-holes window.
  module subroutine block_sigmahole(w)
    use systems, only: sysc, ok_system, sys_init
    use utils, only: iw_wait_overlay
    use tools_io, only: string
    use param, only: newline
    class(window), intent(inout), target :: w

    character(len=:), allocatable :: info
    integer :: isys

    info = ""
    isys = w%sh%jsys
    if (ok_system(isys,sys_init)) then
       info = "System: " // string(isys) // ": " // trim(sysc(isys)%seed%name)
       if (w%sh%sys%is(isys)) then
          info = info // newline // "Atom:   " // sh_atom_label(isys,w%sh%ix)
          if (allocated(w%sh%jib)) then
             if (size(w%sh%jib,1) > 1) &
                info = info // newline // "Bonds:  " // string(size(w%sh%jib,1)) // ", one after another"
          end if
       end if
    end if
    call iw_wait_overlay("Calculating the sigma-holes...",info,.true.)

  end subroutine block_sigmahole

  !> Run the pending job of the sigma-holes window, called by the main
  !> loop after the frame with the overlay: calculate the sigma-holes
  !> of the form, opposite to each of the atoms bonded it was
  !> requested for, one calculation after another. The calculation can
  !> be cancelled with Esc, and then the results stay as they were.
  module subroutine run_sigmahole(w)
    use systems, only: sys, ok_system, sys_init, sighole_store
    use sigmahole, only: sigmahole_options, sigmahole_results, sigmahole_calc, sigmahole_unique
    use gui_main, only: begin_cancellable, end_cancellable
    use global, only: abort_poll
    use utils, only: string_nozeros
    use tools_io, only: string
    class(window), intent(inout), target :: w

    integer :: isys, k, nres
    type(sigmahole_options) :: opts
    type(sigmahole_results), allocatable :: res(:)
    character(len=:), allocatable :: errmsg, strden, strbase

    isys = w%sh%jsys
    if (.not.ok_system(isys,sys_init)) return
    if (.not.w%sh%sys%is(isys)) return
    if (.not.allocated(w%sh%jib)) return
    nres = size(w%sh%jib,1)
    if (nres == 0) return

    ! the options, as the window had them when it requested the job
    ! (the calculation checks them)
    opts = sh_options(w%sh,isys)
    errmsg = ""
    allocate(res(nres))
    call begin_cancellable()
    do k = 1, nres
       opts%ib = w%sh%jib(k)
       call sigmahole_calc(sys(isys),opts,res(k),errmsg)
       if (len_trim(errmsg) > 0) then
          if (nres > 1) errmsg = "Opposite to " // sh_atom_label(isys,opts%ib) // ": " // errmsg
          exit
       end if
       if (abort_poll()) exit
    end do
    if (end_cancellable()) then
       w%errmsg = "The calculation was cancelled: nothing was updated"
       return
    end if
    if (len_trim(errmsg) > 0) then
       w%errmsg = errmsg
       return
    end if

    ! a maximum in the part of the surface that two of them examined
    ! goes with the bond it is nearest the continuation of
    if (nres > 1) call sigmahole_unique(res)

    ! they are the sigma-holes of the atom in the system now, with a
    ! title that says what they are of
    call w%table_write_cancel()
    if (opts%isoval >= 1d-3) then
       strden = string_nozeros(opts%isoval,6)
    else
       strden = string(opts%isoval,'e',decimal=3)
    end if
    if (nres > 1) then
       strbase = "its " // string(nres) // " bonds"
    else
       strbase = sh_atom_label(isys,w%sh%jib(1))
    end if
    call sighole_store(isys,res,opts,sh_atom_label(isys,opts%ix) // " opposite to " // strbase //&
       ", density " // strden // " a.u., up to " // string_nozeros(opts%maxang,1) //&
       "°, " // string(opts%nu) // " × " // string(opts%nv) // " points")
    w%sh%newres = .true.
    w%errmsg = ""

  end subroutine run_sigmahole

  !xx! private procedures

  !> The options of the calculation of the form sh, for system isys
  !> (which must be available): its reference field, the atoms, and
  !> the surface.
  function sh_options(sh,isys) result(opts)
    use systems, only: sys
    use sigmahole, only: sigmahole_options
    type(sigmahole_state), intent(in) :: sh
    integer, intent(in) :: isys
    type(sigmahole_options) :: opts

    opts%ifield = sys(isys)%iref
    opts%ix = sh%ix
    opts%ib = sh%ib
    opts%nu = int(sh%npts(1))
    opts%nv = int(sh%npts(2))
    opts%isoval = sh%isoval
    opts%maxang = sh%maxang

  end function sh_options

  !> The name of cell atom iat of system isys (which must be
  !> available), as in the button of the atom: its species and its
  !> index, or "?" if there is no such atom.
  function sh_atom_label(isys,iat) result(str)
    integer, intent(in) :: isys, iat
    character(len=:), allocatable :: str

    str = anchor_label(isys,int((/iat,0,0,0/),c_int),"?",species=.true.)

  end function sh_atom_label

end submodule sigmahole
