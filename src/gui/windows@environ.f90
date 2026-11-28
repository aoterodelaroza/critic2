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

! Routines for the atomic environments window (the ENVIRON, ECON and
! COORD keywords, for one atom).
submodule (windows) environ
  use interfaces_cimgui
  use param, only: bohrtoa
  implicit none

  ! transient markers in the view: halos around the centre, the
  ! coordinated neighbours, and the neighbours of the hovered row
  ! (color, opacity), and the radius of a halo relative to the
  ! covalent radius of the atom (the atoms are drawn at 0.7)
  real(c_float), parameter :: center_rgb(3) = (/1.0_c_float,0.6_c_float,0.1_c_float/)
  real(c_float), parameter :: coord_rgb(3) = (/0.2_c_float,0.7_c_float,1.0_c_float/)
  real(c_float), parameter :: hover_rgb(3) = (/1.0_c_float,1.0_c_float,0.2_c_float/)
  real(c_float), parameter :: halo_alpha = 0.35_c_float
  real(c_float), parameter :: hover_alpha = 0.7_c_float
  real*8, parameter :: halo_scale = 0.85d0
  real*8, parameter :: halo_radmin = 0.5d0
  ! the centre is (environ_state%cmode)
  integer, parameter :: cmode_atom = 0
  integer, parameter :: cmode_point = 1
  ! a point: the largest coordinate in a crystal (cells), and how
  ! close to an atom it is at the atom (bohr; the field that gives it
  ! has single precision)
  real*8, parameter :: point_fracmax = 10d0
  real*8, parameter :: point_eps = 1d-3
  ! coordinated: the rule (environ_state%cnrule)
  integer, parameter :: cnrule_bonded = 0
  integer, parameter :: cnrule_covrad = 1
  integer, parameter :: cnrule_econ = 2
  ! opacity of the background of the rows with coordinated neighbours
  ! in the table (in the color of their halos)
  real(c_float), parameter :: coord_bgalpha = 0.3_c_float

  ! the radial distribution: points of the curves (at least and at
  ! most; two per width of the gaussians in between), height of the
  ! plot (lines), and the most curves that are all shown to begin
  ! with (if more, only the total)
  integer, parameter :: rdf_npts = 501
  integer, parameter :: rdf_maxpts = 4001
  integer, parameter :: rdf_nlines = 10
  integer, parameter :: rdf_maxshown = 9
  ! margin of the neighbour search beyond what the plot needs (Å), so
  ! dragging the width does not search on every frame
  real*8, parameter :: rdf_margin = 1d0
  ! what the radial distribution is around (environ_state%rdfmode):
  ! the centre, or all the atoms of the structure (0 and 1, the
  ! options of the combo)
  integer, parameter :: rdf_center = 0
  ! the curves: opacity of the area and of the button of a hidden
  ! curve, and weights of the line of the count and of the two lines
  ! of the coordination number
  real(c_float), parameter :: rdf_fillalpha = 0.5_c_float
  real(c_float), parameter :: rdf_dimalpha = 0.3_c_float
  real(c_float), parameter :: rdf_lineweight = 1.5_c_float
  real(c_float), parameter :: rdf_cnweight = 3._c_float
  real(c_float), parameter :: rdf_cnweight_in = 1.4_c_float

  ! what a row of the table is (environ_state%rows; 0 = a neighbour)
  integer, parameter :: rows_shells = 1

  ! the columns of the neighbour table
  integer(c_int), parameter :: ic_shell = 0
  integer(c_int), parameter :: ic_name = 1
  integer(c_int), parameter :: ic_id = 2
  integer(c_int), parameter :: ic_cidx = 3
  integer(c_int), parameter :: ic_lvec = 4
  integer(c_int), parameter :: ic_count = 5
  integer(c_int), parameter :: ic_dist = 6
  integer(c_int), parameter :: ic_wecon = 7
  integer(c_int), parameter :: ic_geom = 8

contains

  !> Draw the atomic environments window: the neighbours of an atom of
  !> the system shown by the anchor view (picked in the view), in a
  !> table with a row per neighbour or per shell, as ENVIRON lists
  !> them, with the coordination (by one of three rules) and the ECoN
  !> weight of each and, per shell, the closest ideal shape to its
  !> coordinated neighbours; and the radial distribution. The atom
  !> and its neighbours are marked in the view.
  module subroutine draw_environ(w)
    use systems, only: sys, sysc, sys_init, ok_system
    use gui_main, only: g
    use utils, only: iw_text, iw_button, iw_tooltip, iw_dragfloat_real8, iw_close_event,&
       iw_setpos_bottomright, iw_table_column, iw_table_headers_row, iw_calcheight,&
       iw_separatortext, iw_separatortext_height, iw_highlight_selectable, iw_cell_right,&
       iw_combo_simple, iw_intstepper, iw_helpermark, iw_checkbox
    use tools_io, only: string
    class(window), intent(inout), target :: w

    integer, parameter :: itable_neigh = 1 ! the table, for table_write_*

    logical :: doquit, goodsys, syschanged, ismol, ldum, noatoms
    integer :: isys, iview, istat, iwrite, nrow, ncol, ihover
    integer :: rj0, rj1 ! the neighbours of the radial distribution near the mouse
    type(ImVec4), allocatable :: rdfcol(:) ! colors of its atoms: the centre (0) and the species
    logical :: okrdf ! its plot was drawn in this frame
    real(c_double) :: rdflims(6) ! and its axes: distance, neighbours, coordination number (min, max)
    integer :: idum
    logical :: ispt ! the centre is a point
    integer :: iatc ! the cell atom at the centre (0 if it is a point)
    real*8 :: cx(3) ! the centre in the main cell (crystallographic)
    integer :: clv(3) ! and the lattice vector of its image
    logical :: changed
    real*8 :: xlim, speed
    character(len=:), allocatable :: units, coords
    real*8 :: rhover
    real(c_float) :: hbelow ! height of what is laid out below the table of neighbours
    integer :: atpick(4)
    integer(c_int) :: icol(0:8) ! position of each column in the table (-1 = not shown)
    integer(c_int) :: tflags
    real*8 :: xc(3)
    type(ImVec2) :: sz0
    type(c_ptr) :: clipper
    type(ImGuiListClipper), pointer :: clipper_f
    character(len=:,kind=c_char), allocatable, target :: str1

    logical, save :: ttshown = .false. ! tooltip flag

    ! this window operates on the system shown by its anchor view
    doquit = .not.w%anchor(iview,isys,syschanged)
    goodsys = .not.doquit
    if (goodsys) goodsys = ok_system(isys,sys_init)
    ! a system with no atoms has no environments
    noatoms = .false.
    if (goodsys) noatoms = (sys(isys)%c%ncel == 0)
    if (noatoms) goodsys = .false.
    ismol = .false.
    if (goodsys) ismol = sys(isys)%c%ismolecule

    ! initialize the form on the first pass
    if (w%firstpass) then
       w%env = environ_state()
       w%errmsg = ""
       w%okmsg = ""
    end if

    ! a new system: the centre is its first atom
    if (goodsys) then
       if (.not.w%env%sys%is(isys) .or. syschanged) then
          call w%env%sys%set(isys)
          call cancel_pick()
          w%errmsg = ""
          w%okmsg = ""
          call w%table_write_cancel()
          w%env%cmode = cmode_atom
          w%env%idx = (/1,0,0,0/)
          w%env%ispc = 0
          if (allocated(w%env%rdfshow)) deallocate(w%env%rdfshow)
          ! the files of the radial distribution are named after the
          ! system; a file that a dialog gave for the previous one
          ! (while the window was hidden) is not written
          if (allocated(w%env%pngfile)) deallocate(w%env%pngfile)
          if (allocated(w%okfile)) deallocate(w%okfile)
          w%okfile_set = .false.
          w%env%pngset = .false.
          w%env%ls = environ_list()
       end if
    end if

    ! a pending pick in the view it was armed on; dropped, releasing the
    ! view, if the system is not ready or the window moved to another view
    if (w%env%picking) then
       if (goodsys .and. iview == w%env%pickview) then
          call view_pick_result(iview,w%id,isys,w%env%pick,istat,xc,atidx=atpick)
          if (istat == ipick_point .and. atpick(1) > 0) then
             w%env%idx = atpick
             call w%table_write_cancel()
          end if
          if (istat /= ipick_pending) w%env%picking = .false.
       else
          call cancel_pick()
       end if
    end if

    ! a centre that is gone after a change of geometry, or a species
    ! that is gone
    if (goodsys) then
       if (w%env%idx(1) < 1 .or. w%env%idx(1) > sys(isys)%c%ncel) w%env%idx = (/1,0,0,0/)
       if (ismol) w%env%idx(2:4) = 0
       if (w%env%ispc < 0 .or. w%env%ispc > sys(isys)%c%nspc) w%env%ispc = 0
    end if

    ihover = 0
    rhover = -1d0
    rj0 = 1
    rj1 = 0
    okrdf = .false.
    if (goodsys) then
       ! the system
       call iw_text("System",highlight=.true.)
       call iw_text(string(isys) // ": " // trim(sysc(isys)%seed%name),sameline=.true.)

       ! the centre: an atom or a point
       call iw_text("Center",highlight=.true.,alignframe=.true.)
       call iw_combo_simple("##environcmode","Atom" // c_null_char // "Point" // c_null_char,&
          w%env%cmode,sameline=.true.,changed=changed,&
          tooltips="The environment of an atom of the system" // c_null_char //&
          "The environment of a point given by its coordinates: an empty site, the middle of a&
          & ring or a cage" // c_null_char,ttshown=ttshown)
       if (changed) then
          call cancel_pick()
          call w%table_write_cancel()
          ! the point starts at the atom
          if (w%env%cmode == cmode_point) w%env%xpt = point_at_atom()
       end if
       if (w%env%cmode == cmode_atom) then
          ! the atom, and its image in a crystal, in its color in the view
          ldum = draw_anchor_button(iview,isys,int(w%env%idx,c_int),"##environcenter",&
             sameline=.true.,inert=.true.)
          if (ismol) then
             call iw_tooltip("Atom whose environment is shown (marked in orange in the view): its&
                & species and its index in the molecule",ttshown)
          else
             call iw_tooltip("Atom whose environment is shown (marked in orange in the view): its&
                & species, its index in the unit cell and, if it is not in the main cell, the&
                & lattice vector of its image",ttshown)
          end if
          if (iw_button("Pick##environpick",sameline=.true.,disabled=w%env%picking)) then
             w%env%picking = .true.
             w%env%pickview = iview
             call w%env%pick%arm()
             call win(iview)%viewmode_set_forced(vm_pick_atom,"Pick the central atom",w%id)
          end if
          call iw_tooltip("Pick the atom in the view",ttshown)
       else
          ! the point, within reach of the atoms: a far point makes
          ! the searches very long
          if (ismol) then
             associate(c => sys(isys)%c)
               xlim = maxval(max(abs(c%molx0),abs(c%x2c((/1d0,1d0,1d0/)) + c%molx0))) * bohrtoa
             end associate
             speed = 0.01d0
             units = "(Å)"
             coords = "Cartesian coordinates in Å, within the cell of the molecule"
          else
             xlim = point_fracmax
             speed = 0.002d0
             units = "(fractional)"
             coords = "crystallographic coordinates"
          end if
          changed = iw_dragfloat_real8(units // "##environpoint",x3=w%env%xpt,speed=speed,min=-xlim,&
             max=xlim,decimal=4,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
          call iw_tooltip("Point whose environment is shown (marked in orange in the view): its " //&
             coords // ". An atom at the point is not listed",ttshown)
          if (changed) call w%table_write_cancel()
       end if

       ! the neighbour list, calculated again if anything it depends on changed
       call set_center()
       call update_list()

       ! what is laid out below the table of neighbours, which takes
       ! the rest of the window: the radial distribution (its header
       ! and its body) and the messages
       hbelow = g%Style%ItemSpacing%y + iw_separatortext_height(plain=.true.) +&
          g%Style%ItemSpacing%y + rdf_body_height()
       if (sysc(isys)%md_run) hbelow = hbelow + g%Style%ItemSpacing%y + igGetTextLineHeight()
       if (len_trim(w%errmsg) > 0) then
          hbelow = hbelow + g%Style%ItemSpacing%y + message_height(w%errmsg)
       elseif (len_trim(w%okmsg) > 0) then
          hbelow = hbelow + g%Style%ItemSpacing%y + message_height(w%okmsg)
       end if

       ! the neighbours
       call iw_separatortext("Neighbors (" // string(w%env%ls%nat) // ")",w%env%secneigh)
       if (w%env%secneigh%open) call draw_neigh_section()

       ! the radial distribution, always shown
       call iw_separatortext("Radial distribution")
       call draw_rdf_section()

       ! the centre and its neighbours in the anchor view
       call draw_markers()

       ! the files of the radial distribution that the dialogs asked for
       if (w%okfile_set) call export_rdf_data()
       if (w%env%pngset) call export_rdf_plot()

       ! the message from writing the tables and the files; the
       ! values wait for the end of a dynamics run
       if (sysc(isys)%md_run) call iw_text("The environment is not updated while a dynamics run&
          & is active",danger=.true.,wrap=.true.)
       if (len_trim(w%errmsg) > 0) then
          call iw_text(w%errmsg,danger=.true.,wrap=.true.)
       elseif (len_trim(w%okmsg) > 0) then
          call iw_text(w%okmsg,wrap=.true.)
       end if
    end if

    if (noatoms) call iw_text("This system has no atoms",danger=.true.)

    ! the answers of the dialogs are taken, also if there was nothing
    ! to write
    w%okfile_set = .false.
    w%env%pngset = .false.

    ! bottom row: the files of the radial distribution, close
    call iw_setpos_bottomright(len("Export Data...") + len("Save Plot...") + len("Close"),3)
    if (iw_button("Export Data...##environrdfdata",disabled=.not.okrdf)) then
       if (.not.allocated(w%okfile)) w%okfile = rdf_default_file("dat")
       idum = stack_create_window(wintype_dialog,.true.,wpurp_dialog_saverdffile,idparent=w%id,orraise=-1)
    end if
    call iw_tooltip("Write the curves shown in the radial distribution plot to a text file: the&
       & distance and, for each curve, the neighbors per Å and the coordination number",ttshown,&
       whendisabled=.true.)
    if (iw_button("Save Plot...##environrdfplotpng",sameline=.true.,disabled=.not.okrdf)) then
       if (.not.allocated(w%env%pngfile)) w%env%pngfile = rdf_default_file("png")
       idum = stack_create_window(wintype_dialog,.true.,wpurp_dialog_savemapfile,idparent=w%id,orraise=-1)
    end if
    call iw_tooltip("Save the radial distribution plot, with its axes as shown, to a PNG image&
       & file",ttshown,whendisabled=.true.)
    if (iw_button("Close",sameline=.true.)) doquit = .true.

    ! exit if focused and received the close keybinding
    if (iw_close_event(w%focused(),okcloses=.false.)) doquit = .true.

    ! quit = close the window
    if (doquit) then
       call cancel_pick()
       call w%end()
    end if

  contains

    !> The centre of this frame, from the form: whether it is a point
    !> (ispt), its cell atom (iatc; 0 for a point), its position in
    !> the main cell (cx, crystallographic) and the lattice vector of
    !> its image (clv). A point at an atom has the position of the
    !> atom.
    subroutine set_center()
      use param, only: icrd_crys
      integer :: id, lv(3)

      associate(c => sys(isys)%c)
        ispt = (w%env%cmode == cmode_point)
        if (.not.ispt) then
           iatc = w%env%idx(1)
           cx = c%atcel(iatc)%x
           clv = w%env%idx(2:4)
        else
           iatc = 0
           if (ismol) then
              cx = c%c2x(w%env%xpt / bohrtoa - c%molx0)
              clv = 0
           else
              clv = floor(w%env%xpt)
              cx = w%env%xpt - clv
           end if
           ! a point at an atom, to the precision of its field, is at
           ! the atom: the searches leave the atom out
           id = c%identify_atom(cx,icrd_crys,lvec=lv,distmax=point_eps)
           if (id > 0) then
              cx = c%atcel(id)%x
              clv = clv + lv
           end if
        end if
      end associate

    end subroutine set_center

    !> Whether the centre is the one of a key of the list: the same
    !> cell atom (kiat) or, if it is a point (kiat = 0), the same
    !> coordinates in the form (kx; not cx, which changes with the cell
    !> of a molecule in a dynamics run). An atom that moved is a
    !> change of geometry.
    function same_center(kiat,kx) result(same)
      integer, intent(in) :: kiat
      real*8, intent(in) :: kx(3)
      logical :: same

      same = (kiat == iatc)
      if (same .and. ispt) same = all(kx == w%env%xpt)

    end function same_center

    !> The position of the centre atom of the form as the coordinates
    !> of a point: crystallographic (those of its image), or
    !> Cartesian in Å in a molecule.
    function point_at_atom() result(x)
      real*8 :: x(3)

      associate(c => sys(isys)%c)
        if (ismol) then
           x = (c%x2c(c%atcel(w%env%idx(1))%x) + c%molx0) * bohrtoa
        else
           x = c%atcel(w%env%idx(1))%x + w%env%idx(2:4)
        end if
      end associate

    end function point_at_atom

    !> Position of the centre in the scene (as atpos).
    function cenpos() result(x)
      real*8 :: x(3)

      associate(c => sys(isys)%c)
        x = c%x2c(cx + clv)
        if (ismol) x = x + c%molx0
      end associate

    end function cenpos

    !> The centre, for the titles of the files: the cell atom, or the
    !> point and its coordinates.
    function center_title() result(str)
      character(len=:), allocatable :: str

      if (.not.ispt) then
         str = "atom " // string(iatc)
      else
         str = "the point (" // string(w%env%xpt(1),'f',decimal=4) // " " //&
            string(w%env%xpt(2),'f',decimal=4) // " " // string(w%env%xpt(3),'f',decimal=4) // ")"
         if (ismol) then
            str = str // " in Cartesian coordinates (ang)"
         else
            str = str // " in crystallographic coordinates"
         end if
      end if

    end function center_title

    !> Calculate what the window shows about the centre, each part
    !> again only if anything it depends on changed: the ECoN (the
    !> atom and the geometry), the coordination set (also the rule and
    !> the bonds), and the neighbour list (also the cutoff and the
    !> species); then which neighbours are coordinated, and the shapes
    !> of the shells.
    !> During a dynamics run nothing is calculated (the atoms move on
    !> every frame without a geometry change): the values of the atom
    !> are kept (those of another atom or system are dropped), and
    !> everything is calculated again when the run stops.
    subroutine update_list()
      use param, only: icrd_crys
      use crystalmod, only: econ_weight, econ_wmin
      real*8, allocatable :: up2d
      integer, allocatable :: up2sh, ispc0
      integer, allocatable :: iperm(:), eid(:), lvec(:,:)
      real*8, allocatable :: dist(:)
      logical, allocatable :: inec(:)
      real*8, allocatable :: econ1(:), nd(:), nd1(:) ! the rest of the ECoN: not shown
      integer :: i, j, k, irule
      real*8 :: time
      logical :: newcoord, newlist, newsearch, newgeom

      ! a point has no bonds or radius: its coordination is by weight
      irule = w%env%cnrule
      if (ispt) irule = cnrule_econ

      associate(c => sys(isys)%c, ls => w%env%ls)
        if (sysc(isys)%md_run) then
           if (ls%ndkeysys /= w%env%sys%uid .or. .not.same_center(ls%ndkeyiat,ls%ndkeyx)) &
              ls = environ_list()
           ls%mdstale = .true.
           return
        end if
        if (ls%mdstale) then
           ls%ndkeytime = -1d0
           ls%ckeytime = -1d0
           ls%keytime = -1d0
           ls%mdstale = .false.
        end if

        ! the ECoN of the atom, per species, its mean weighted
        ! distance (all species), which gives the weights, and the
        ! neighbours with a weight of at least econ_wmin (as the
        ! integer CN of ECON); the other stages depend on the geometry
        ! too, so they follow when it changes
        time = sysc(isys)%timelastchange_geometry
        if (ls%ndkeysys /= w%env%sys%uid .or. .not.same_center(ls%ndkeyiat,ls%ndkeyx) .or.&
           ls%ndkeytime /= time) then
           ls%ndkeysys = w%env%sys%uid
           ls%ndkeyiat = iatc
           ls%ndkeyx = w%env%xpt
           ls%ndkeytime = time
           if (allocated(ls%econ)) deallocate(ls%econ)
           allocate(ls%econ(0:c%nspc),econ1(0:c%nspc),nd(0:c%nspc),nd1(0:c%nspc))
           call c%econ_atom(cx,ls%econ,econ1,nd,nd1,eid,dist,lvec)
           ls%dav = nd(0)
           allocate(inec(size(eid)))
           inec = .false.
           if (ls%dav > 0d0) inec = (econ_weight(dist,ls%dav) >= econ_wmin)
           ls%ecid = pack(eid,inec)
           ls%eclvec = lvec(:,pack((/(i,i=1,size(eid))/),inec))
        end if

        ! the coordination set
        ! (rule 1 reads the radii and bond factor of the system, which
        ! the geometry window edits before they are applied)
        time = max(sysc(isys)%timelastchange_geometry,sysc(isys)%timelastchange_rebond)
        newcoord = (ls%ckeysys /= w%env%sys%uid .or. .not.same_center(ls%ckeyiat,ls%ckeyx) .or.&
           ls%ckeyrule /= irule .or. ls%ckeytime /= time)
        if (.not.newcoord .and. irule == cnrule_covrad) then
           newcoord = (ls%ckeybf /= sysc(isys)%bondfactor)
           if (.not.newcoord) newcoord = any(ls%ckeyrcov /= sysc(isys)%atmcov(c%spc(1:c%nspc)%z))
        end if
        if (newcoord) then
           ls%ckeysys = w%env%sys%uid
           ls%ckeyiat = iatc
           ls%ckeyx = w%env%xpt
           ls%ckeyrule = irule
           ls%ckeytime = time
           ls%ckeybf = sysc(isys)%bondfactor
           ls%ckeyrcov = sysc(isys)%atmcov(c%spc(1:c%nspc)%z)
           call coordination_set(irule)
        end if

        ! the neighbour list (newsearch: also the neighbours of the
        ! radial distribution around the centre, which do not depend
        ! on how far it goes or on its species; newgeom: also those
        ! around all atoms, which do not depend on the centre either)
        newgeom = (ls%keysys /= w%env%sys%uid .or. ls%keytime /= time)
        newsearch = newgeom .or. .not.same_center(ls%keyiat,ls%keyx)
        newlist = newsearch .or. (ls%keymode /= w%env%upmode) .or. (ls%keyspc /= w%env%ispc)
        if (.not.newlist) then
           if (w%env%upmode == 0) newlist = (ls%keydist /= w%env%updist)
           if (w%env%upmode == 1) newlist = (ls%keyshell /= w%env%upshell)
        end if
        if (newlist) then
           ls%keysys = w%env%sys%uid
           ls%keyiat = iatc
           ls%keyx = w%env%xpt
           ls%keymode = w%env%upmode
           ls%keyspc = w%env%ispc
           ls%keytime = time
           ls%keydist = w%env%updist
           ls%keyshell = w%env%upshell

           ! the list, around the centre in the main cell (an unallocated
           ! criterion is an absent argument)
           if (w%env%upmode == 0) then
              up2d = w%env%updist / bohrtoa
           else
              up2sh = w%env%upshell
           end if
           if (w%env%ispc > 0) ispc0 = w%env%ispc
           call c%list_near_atoms(cx,icrd_crys,.true.,ls%nat,ls%eid,ls%dist,ls%lvec,ls%ishell,&
              up2d=up2d,up2sh=up2sh,ispc0=ispc0,nozero=.true.)

           ! within a shell (the same distance), by non-equivalent atom
           allocate(iperm(ls%nat))
           do i = 1, ls%nat
              iperm(i) = i
           end do
           do i = 2, ls%nat
              k = iperm(i)
              j = i - 1
              do while (j >= 1)
                 if (ls%ishell(iperm(j)) /= ls%ishell(k) .or.&
                    c%atcel(ls%eid(iperm(j)))%idx <= c%atcel(ls%eid(k))%idx) exit
                 iperm(j+1) = iperm(j)
                 j = j - 1
              end do
              iperm(j+1) = k
           end do
           ls%eid = ls%eid(iperm)
           ls%dist = ls%dist(iperm)
           ls%lvec = ls%lvec(:,iperm)
           ls%ishell = ls%ishell(iperm)

           ! the groups: runs in the same shell and non-equivalent atom
           if (allocated(ls%igroup)) deallocate(ls%igroup)
           allocate(ls%igroup(ls%nat+1))
           ls%ngroup = 0
           do i = 1, ls%nat
              if (i > 1) then
                 if (ls%ishell(i) == ls%ishell(i-1) .and.&
                    c%atcel(ls%eid(i))%idx == c%atcel(ls%eid(i-1))%idx) cycle
              end if
              ls%ngroup = ls%ngroup + 1
              ls%igroup(ls%ngroup) = i
           end do
           ls%igroup(ls%ngroup+1) = ls%nat + 1

           ! the ECoN weight of each neighbour
           if (allocated(ls%wecon)) deallocate(ls%wecon)
           allocate(ls%wecon(ls%nat))
           ls%wecon = 0d0
           if (ls%dav > 0d0) ls%wecon = econ_weight(ls%dist,ls%dav)
        end if

        ! the radial distribution goes with the list (calculated
        ! where it is drawn)
        if (newlist) ls%rkeysigma = -1d0
        if (newgeom .or. (newsearch .and. w%env%rdfmode == rdf_center)) ls%rsearch = -1d0

        ! coordinated: in the coordination set; and the shapes of the
        ! coordinated neighbours of each shell
        if (newcoord .or. newlist) then
           if (allocated(ls%iscoord)) deallocate(ls%iscoord)
           allocate(ls%iscoord(ls%nat))
           ls%iscoord = .false.
           do i = 1, ls%nat
              do j = 1, ls%ncoord
                 if (ls%cid(j) == ls%eid(i) .and. all(ls%clvec(:,j) == ls%lvec(:,i))) then
                    ls%iscoord(i) = .true.
                    exit
                 end if
              end do
           end do
           call shell_shapes()
        end if
      end associate

    end subroutine update_list

    !> The closest ideal shapes to the coordinated neighbours of each
    !> shell of the list (all its atoms in the list, whichever their
    !> kind); none for the shells without them.
    subroutine shell_shapes()
      use crystalmod, only: coordination_shape
      integer :: i, n, nsh
      logical :: last
      real*8 :: xc(3)
      real*8, allocatable :: xv(:,:)

      associate(ls => w%env%ls)
        nsh = 0
        if (ls%nat > 0) nsh = maxval(ls%ishell(1:ls%nat))
        if (allocated(ls%cshape)) deallocate(ls%cshape,ls%cshdev)
        allocate(ls%cshape(2,nsh),ls%cshdev(2,nsh),xv(3,ls%nat))
        ls%cshape = 0
        ls%cshdev = 0d0
        xc = cenpos()

        ! the list is sorted by shell: gather the coordinated neighbours
        ! of each run
        n = 0
        do i = 1, ls%nat
           if (ls%iscoord(i)) then
              n = n + 1
              xv(:,n) = atpos(ls%eid(i),ls%lvec(:,i))
           end if
           last = (i == ls%nat)
           if (.not.last) last = (ls%ishell(i+1) /= ls%ishell(i))
           if (last) then
              if (n > 0) call coordination_shape(xc,xv(:,1:n),ls%cshape(:,ls%ishell(i)),&
                 ls%cshdev(:,ls%ishell(i)))
              n = 0
           end if
        end do
      end associate

    end subroutine shell_shapes

    !> The radial distributions: around the centre (rdfmode 0), one
    !> curve per species (curve j = the neighbours of species j), or
    !> the mean around the atoms of each species in the structure
    !> (rdfmode 1), one curve per ordered pair of species (curve
    !> (i-1)*nspc+j = the neighbours of species j around an atom of
    !> species i). Each curve is the count of neighbours broadened with
    !> gaussians of unit area, with its running coordination number;
    !> curve 0 is the total: all the neighbours of the centre, or of
    !> the average atom. They go up to the end of the list (beyond its
    !> last shell by four widths, in shells mode). The neighbours are
    !> searched four widths further, for the gaussians that reach into
    !> the plot, plus a margin, and counted in a histogram of the
    !> distance for each curve; they are searched again only if the
    !> centre, the geometry, the bonds or what the plot is around
    !> changed, or the plot needs them further.
    subroutine radial_distribution()
      use param, only: icrd_crys
      integer, allocatable :: eid(:), nsp(:)
      real*8, allocatable :: dist(:)
      integer :: i, j, k, kk, b, n, k0, k1, nc, nbin, ic, nat, npts
      real*8 :: sig, dk, fac, rb, cum, wt, e0, e1

      real*8, parameter :: dh0 = 1d-3 ! bin width of the histograms (Å)
      integer, parameter :: maxbin = 1000000 ! at most this many bins in all, with wider bins
      integer, parameter :: maxtot = 1000000 ! at most this many points in all the curves

      associate(c => sys(isys)%c, ls => w%env%ls)
        ls%rkeysigma = w%env%rdfsigma
        if (ls%rmode /= w%env%rdfmode) ls%rsearch = -1d0
        ls%rmode = w%env%rdfmode

        ! the range of the plot (Å)
        sig = w%env%rdfsigma
        if (w%env%upmode == 0) then
           ls%rmax = w%env%updist
        elseif (ls%nat > 0) then
           ls%rmax = ls%dist(ls%nat) * bohrtoa + 4d0 * sig
        else
           ls%rmax = 1d0
        end if

        ! the neighbours, counted by distance (Å)
        if (ls%rsearch < ls%rmax + 4d0 * sig) then
           ls%rsearch = ls%rmax + 4d0 * sig + rdf_margin
           nc = rdf_ncurve()
           ls%rdh = max(dh0,ls%rsearch * real(nc,8) / real(maxbin,8))
           nbin = int(ls%rsearch / ls%rdh) + 1
           if (allocated(ls%rhist)) deallocate(ls%rhist)
           if (allocated(ls%rwtot)) deallocate(ls%rwtot)
           allocate(ls%rhist(nbin,nc),ls%rwtot(nc),nsp(c%nspc))
           ls%rhist = 0d0

           ! the atoms of each species
           nsp = 0
           do i = 1, c%ncel
              j = c%atcel(i)%is
              nsp(j) = nsp(j) + 1
           end do

           if (w%env%rdfmode == rdf_center) then
              ! the neighbours of the centre, sorted, kept for the marks
              call c%list_near_atoms(cx,icrd_crys,.true.,ls%nrdf,ls%rid,ls%rdist,ls%rlvec,&
                 up2d=ls%rsearch/bohrtoa,nozero=.true.)
              ls%rdist = ls%rdist * bohrtoa
              do i = 1, ls%nrdf
                 b = min(int(ls%rdist(i) / ls%rdh) + 1,nbin)
                 j = c%atcel(ls%rid(i))%is
                 ls%rhist(b,j) = ls%rhist(b,j) + 1d0
              end do
              ls%rwtot = 1d0
           else
              ! the neighbours of each non-equivalent atom, which stands
              ! for mult of the nsp atoms of its species
              ls%nrdf = 0
              do k = 1, c%nneq
                 i = c%at(k)%is
                 wt = real(c%at(k)%mult,8) / real(nsp(i),8)
                 call c%list_near_atoms(c%at(k)%x,icrd_crys,.false.,nat,eid,dist,&
                    up2d=ls%rsearch/bohrtoa,nozero=.true.)
                 do n = 1, nat
                    b = min(int(dist(n) * bohrtoa / ls%rdh) + 1,nbin)
                    ic = (i-1) * c%nspc + c%atcel(eid(n))%is
                    ls%rhist(b,ic) = ls%rhist(b,ic) + wt
                 end do
              end do
              ! the average atom is of species i with probability nsp(i)/ncel
              do i = 1, c%nspc
                 ls%rwtot((i-1)*c%nspc+1:i*c%nspc) = real(nsp(i),8) / real(c%ncel,8)
              end do
           end if
        end if
        nbin = size(ls%rhist,1)
        nc = size(ls%rhist,2)

        ! the broadened counts, adding each gaussian where it is not
        ! negligible, and the running coordination numbers: at each
        ! point, the neighbours up to it. A point has the mean of the
        ! gaussian over its step of the grid, so the areas are right
        ! and no peak is missed where the grid is coarser than the
        ! gaussians (a long range with a small width, or many curves)
        if (allocated(ls%rr)) deallocate(ls%rr,ls%rg,ls%rcn,ls%rempty)
        npts = min(max(ceiling(2d0 * ls%rmax / sig) + 1,rdf_npts),rdf_maxpts,&
           max(maxtot / (nc+1),rdf_npts))
        allocate(ls%rr(npts),ls%rg(npts,0:nc),ls%rcn(npts,0:nc),ls%rempty(nc))
        dk = ls%rmax / real(npts-1,8)
        do k = 1, npts
           ls%rr(k) = real(k-1,8) * dk
        end do
        ls%rg = 0d0
        ls%rcn = 0d0
        fac = 1d0 / (sig * sqrt(2d0))
        do ic = 1, nc
           cum = 0d0
           k = 1
           do b = 1, nbin
              if (ls%rhist(b,ic) <= 0d0) cycle
              rb = (real(b,8) - 0.5d0) * ls%rdh
              do while (k <= npts)
                 if (ls%rr(k) >= rb) exit
                 ls%rcn(k,ic) = cum
                 k = k + 1
              end do
              cum = cum + ls%rhist(b,ic)
              k0 = max(floor((rb - 5d0*sig) / dk) + 1,1)
              k1 = min(ceiling((rb + 5d0*sig) / dk) + 1,npts)
              if (k0 > k1) cycle ! too far beyond the end of the plot
              e0 = erf((ls%rr(k0) - 0.5d0*dk - rb) * fac)
              do kk = k0, k1
                 e1 = erf((ls%rr(kk) + 0.5d0*dk - rb) * fac)
                 ls%rg(kk,ic) = ls%rg(kk,ic) + ls%rhist(b,ic) * 0.5d0 * (e1 - e0) / dk
                 e0 = e1
              end do
           end do
           if (k <= npts) ls%rcn(k:npts,ic) = cum
           ls%rempty(ic) = (maxval(ls%rg(:,ic)) <= 0d0)
           ls%rg(:,0) = ls%rg(:,0) + ls%rwtot(ic) * ls%rg(:,ic)
           ls%rcn(:,0) = ls%rcn(:,0) + ls%rwtot(ic) * ls%rcn(:,ic)
        end do
        ls%rrefit = .true.
      end associate

    end subroutine radial_distribution

    !> Number of curves of the radial distribution, besides the total:
    !> one per species around the centre, or one per ordered pair of
    !> species.
    function rdf_ncurve() result(nc)
      integer :: nc

      nc = sys(isys)%c%nspc
      if (w%env%rdfmode /= rdf_center) nc = nc * nc

    end function rdf_ncurve

    !> Whether the list has the radial distributions that the form
    !> asks for (always, after radial_distribution; they may be those
    !> of another choice, or none, during a dynamics run).
    function rdf_hasdata() result(ok)
      logical :: ok

      ok = allocated(w%env%ls%rr) .and. w%env%ls%rmode == w%env%rdfmode
      if (ok) ok = (ubound(w%env%ls%rg,2) == rdf_ncurve())

    end function rdf_hasdata

    !> Whether curve ic of the radial distribution is left out of the
    !> plot and of the buttons: it has no neighbours in the range of
    !> the plot (never the total).
    function rdf_left_out(ic) result(out)
      integer, intent(in) :: ic
      logical :: out

      out = .false.
      if (ic > 0 .and. rdf_hasdata()) out = w%env%ls%rempty(ic)

    end function rdf_left_out

    !> The atoms of curve ic > 0 of the radial distribution: the
    !> neighbours are of species ib, around the centre (ia = 0) or
    !> around the atoms of species ia.
    subroutine rdf_curve_atoms(ic,ia,ib)
      integer, intent(in) :: ic
      integer, intent(out) :: ia, ib

      if (w%env%rdfmode == rdf_center) then
         ia = 0
         ib = ic
      else
         ia = (ic-1) / sys(isys)%c%nspc + 1
         ib = mod(ic-1,sys(isys)%c%nspc) + 1
      end if

    end subroutine rdf_curve_atoms

    !> Name of the atoms a curve of the radial distribution is about:
    !> species is, or the centre (is = 0; an atom with its cell index
    !> if long, or the point).
    function rdf_atom_name(is,long) result(str)
      integer, intent(in) :: is
      logical, intent(in) :: long
      character(len=:), allocatable :: str

      associate(c => sys(isys)%c)
        if (is > 0) then
           str = trim(c%spc(is)%name)
        elseif (ispt) then
           str = "point"
        else
           str = trim(c%spc(c%atcel(iatc)%is)%name)
           if (long) str = str // " " // string(iatc)
        end if
      end associate

    end function rdf_atom_name

    !> Color of the atoms a curve of the radial distribution is about
    !> (species is, or the centre if is = 0): theirs in the view (of
    !> the first atom of the species, if they differ), or that of the
    !> element; that of the text for a point.
    function rdf_atom_color(is) result(col)
      use systems, only: atlisttype_species, atlisttype_ncel_frac
      use gui_main, only: ColorElement
      integer, intent(in) :: is
      type(ImVec4) :: col

      integer :: iz
      real(c_float) :: rgb(3)
      logical :: have

      ! a point has the color of the text
      if (is == 0 .and. ispt) then
         col = g%Style%Colors(ImGuiCol_Text+1)
         return
      end if

      associate(c => sys(isys)%c)
        if (is > 0) then
           have = atom_view_rgb(iview,isys,atlisttype_species,is,rgb)
           iz = c%spc(is)%z
        else
           have = atom_view_rgb(iview,isys,atlisttype_ncel_frac,iatc,rgb)
           iz = c%spc(c%atcel(iatc)%is)%z
        end if
        if (.not.have) rgb = ColorElement(:,iz)
        col = ImVec4(rgb(1),rgb(2),rgb(3),1._c_float)
      end associate

    end function rdf_atom_color

    !> Name of curve ic of the radial distribution, for the legend and
    !> the tooltips: whose neighbours, and around whom.
    function rdf_curve_name(ic) result(str)
      integer, intent(in) :: ic
      character(len=:), allocatable :: str

      integer :: ia, ib

      if (ic > 0) then
         call rdf_curve_atoms(ic,ia,ib)
         str = rdf_atom_name(ib,.false.) // " around " // rdf_atom_name(ia,.true.)
      elseif (w%env%rdfmode == rdf_center) then
         str = "All around " // rdf_atom_name(0,.true.)
      else
         str = "All around all"
      end if

    end function rdf_curve_name

    !> The buttons that show and hide the curves of the radial
    !> distribution, which are also their key: "Total", and for each
    !> other curve the atom at the centre and its neighbours, in their
    !> colors; none for the curves with no neighbours in the plot.
    !> They wrap to the width of the window: returns the
    !> number of lines they take. If not draw, only count the lines
    !> (at the start of a line, as when drawing).
    subroutine rdf_toggles(draw,nlines)
      use utils, only: iw_textwidth, iw_atom_button
      logical, intent(in) :: draw
      integer, intent(out) :: nlines

      integer :: ic, ia, ib
      real(c_float) :: x, wd, wmax, pad
      type(ImVec2) :: avail
      type(ImVec4) :: col
      character(len=:), allocatable :: na, nb, tip
      logical :: newline, clicked, ch, dimmed

      call igGetContentRegionAvail(avail)
      wmax = avail%x
      pad = 2._c_float * g%Style%FramePadding%x
      if (draw) call iw_text("Curves",alignframe=.true.)
      x = iw_textwidth("Curves")
      nlines = 1
      do ic = 0, rdf_ncurve()
         if (rdf_left_out(ic)) cycle

         ! the width of the button, and whether it goes to a new line
         if (ic == 0) then
            wd = iw_textwidth("Total") + pad
         else
            call rdf_curve_atoms(ic,ia,ib)
            na = rdf_atom_name(ia,.false.)
            nb = rdf_atom_name(ib,.false.)
            wd = iw_textwidth(na) + iw_textwidth(nb) + 2._c_float * pad
         end if
         newline = (x + g%Style%ItemSpacing%x + wd > wmax)
         if (newline) then
            nlines = nlines + 1
            x = wd
         else
            x = x + g%Style%ItemSpacing%x + wd
         end if
         if (.not.draw) cycle

         ! the button: dimmed if the curve is hidden (not its tooltip)
         if (.not.newline) call igSameLine(0._c_float,-1._c_float)
         dimmed = .not.w%env%rdfshow(ic)
         if (dimmed) call igPushStyleVar_Float(ImGuiStyleVar_Alpha,rdf_dimalpha * g%Style%Alpha)
         if (ic == 0) then
            tip = rdf_curve_name(ic) // ": the neighbors of all species. Click to show or hide&
               & the curve"
            clicked = iw_button("Total##environrdftotal")
         else
            tip = rdf_curve_name(ic) // ". Click to show or hide the curve"
            call igBeginGroup()
            col = rdfcol(ia)
            clicked = iw_atom_button(na // "##environrdfa" // string(ic),(/col%x,col%y,col%z/),.true.)
            call igSameLine(0._c_float,0._c_float)
            col = rdfcol(ib)
            ch = iw_atom_button(nb // "##environrdfb" // string(ic),(/col%x,col%y,col%z/),.true.)
            clicked = clicked .or. ch
            call igEndGroup()
         end if
         if (dimmed) call igPopStyleVar(1_c_int)
         call iw_tooltip(tip,ttshown)
         if (clicked) then
            w%env%rdfshow(ic) = .not.w%env%rdfshow(ic)
            w%env%ls%rrefit = .true.
         end if
      end do

    end subroutine rdf_toggles

    !> Whether neighbour i of the centre in the radial distribution
    !> (ls%rid) is in a curve that is shown.
    function rdf_marked(i) result(ok)
      integer, intent(in) :: i
      logical :: ok

      ok = w%env%rdfshow(0)
      if (.not.ok) ok = w%env%rdfshow(sys(isys)%c%atcel(w%env%ls%rid(i))%is)

    end function rdf_marked

    !> Height of the body of the radial distribution section, as
    !> draw_rdf_section lays it out: the form, the buttons of the
    !> curves, the plot and the line below it; the form alone if there
    !> is nothing to plot (a dynamics run that started with other
    !> distributions). Called at the start of a line.
    function rdf_body_height() result(h)
      real(c_float) :: h

      integer :: ntl

      if (sysc(isys)%md_run .and. .not.rdf_hasdata()) then
         h = iw_calcheight(1,0)
      else
         call rdf_toggles(.false.,ntl)
         h = iw_calcheight(rdf_nlines+1+ntl,1)
      end if

    end function rdf_body_height

    !> Height of a message of the window, wrapped at its width (a
    !> message with a file name is often longer than a line).
    function message_height(msg) result(h)
      character(len=*), intent(in) :: msg
      real(c_float) :: h

      character(kind=c_char,len=:), allocatable, target :: str1
      type(ImVec2) :: sz, szavail

      call igGetContentRegionAvail(szavail)
      str1 = trim(msg) // c_null_char
      call igCalcTextSize(sz,c_loc(str1),c_null_ptr,.false._c_bool,szavail%x)
      h = sz%y

    end function message_height

    !> The plot of the radial distributions: for each curve shown,
    !> the broadened count (the line in the color of the atom at the
    !> centre, the area in the color of its neighbours) and, if they
    !> are asked for, its running coordination number (a line of both
    !> colors). In the window (not forprint), it sets rhover to the
    !> distance under the mouse (Å), if it is on the plot of the
    !> centre, and records the size of the plot (w%smap%szmap) and its
    !> axes (rdflims) for the image. With forprint, the plot is drawn
    !> for the image (export_rdf_plot): at that size and with those
    !> axes, with the curves named in the legend (the buttons are not
    !> in the image) and its colors darkened where they would not
    !> show on white.
    subroutine draw_rdf_plot(forprint)
      logical, intent(in) :: forprint

      character(kind=c_char,len=:), allocatable, target :: strp, strc, strx, stry
      type(ImVec2) :: szp
      type(ImVec4) :: cola, colb
      real(c_double) :: xm, ym, y1max, y2max, d1, d2
      integer :: ic, nc, ia, ib
      integer(c_int) :: npts, flags

      nc = rdf_ncurve()
      npts = size(w%env%ls%rr,1)
      flags = ImPlotFlags_NoTitle
      if (forprint) then
         flags = ior(flags,ImPlotFlags_NoInputs)
         szp = ImVec2(w%smap%szmap(1),w%smap%szmap(2))
      else
         szp%x = -1._c_float
         szp%y = iw_calcheight(rdf_nlines,0)
      end if
      strp = "##environrdfplot" // c_null_char
      associate(ls => w%env%ls)
        if (ipBeginPlot(c_loc(strp),szp,flags)) then
           strx = "Distance (Å)" // c_null_char
           stry = "Neighbors per Å" // c_null_char
           call ipSetupAxes(c_loc(strx),c_loc(stry),ImPlotAxisFlags_None,ImPlotAxisFlags_None)
           if (w%env%rdfcn) then
              stry = "Coordination number" // c_null_char
              call ipSetupAxis(ImAxis_Y2,c_loc(stry),ImPlotAxisFlags_AuxDefault)
           end if
           ! the legend (the coordination numbers) beside the plot,
           ! not over the curves, and only a key: the buttons above
           ! show and hide the curves
           call ipSetupLegend(ImPlotLocation_NorthEast,&
              ior(ImPlotLegendFlags_Outside,ImPlotLegendFlags_NoButtons))
           if (forprint) then
              call ipSetupAxisLimits(ImAxis_X1,rdflims(1),rdflims(2),ImPlotCond_Always)
              call ipSetupAxisLimits(ImAxis_Y1,rdflims(3),rdflims(4),ImPlotCond_Always)
              if (w%env%rdfcn) &
                 call ipSetupAxisLimits(ImAxis_Y2,rdflims(5),rdflims(6),ImPlotCond_Always)
           elseif (ls%rrefit) then
              y1max = 0d0
              y2max = 1d0
              do ic = 0, nc
                 if (.not.w%env%rdfshow(ic)) cycle
                 y1max = max(y1max,maxval(ls%rg(:,ic)))
                 y2max = max(y2max,ls%rcn(npts,ic))
              end do
              if (y1max <= 0d0) y1max = 1d0
              call ipSetupAxisLimits(ImAxis_X1,0._c_double,ls%rmax,ImPlotCond_Always)
              call ipSetupAxisLimits(ImAxis_Y1,0._c_double,1.05d0*y1max,ImPlotCond_Always)
              if (w%env%rdfcn) &
                 call ipSetupAxisLimits(ImAxis_Y2,0._c_double,1.05d0*y2max,ImPlotCond_Always)
              ls%rrefit = .false.
           end if

           ! the curves, the total first (below the others). In the
           ! window the counts have no name, so they are not in the
           ! legend: their key is the buttons, which have both colors.
           ! The parts of a count share its name, and so do the two
           ! lines of a coordination number, so each is one entry in
           ! the legend, in the color of the last part drawn (###: the
           ! same plot item whatever the name says)
           do ic = 0, nc
              if (.not.w%env%rdfshow(ic) .or. rdf_left_out(ic)) cycle
              if (forprint) then
                 strp = rdf_curve_name(ic) // "###environrdf" // string(ic) // c_null_char
              else
                 strp = "##environrdf" // string(ic) // c_null_char
              end if
              if (ic > 0) then
                 call rdf_curve_atoms(ic,ia,ib)
                 cola = rdfcol(ia)
                 colb = rdfcol(ib)
                 if (forprint) then
                    cola = rdf_print_color(cola)
                    colb = rdf_print_color(colb)
                 end if
                 ! the area, with no line. Steps, not a shaded line:
                 ! ImPlot divides by zero where a shaded line is flat,
                 ! and the debug build traps it
                 call ipSetAxes(ImAxis_X1,ImAxis_Y1)
                 call ipSetNextLineStyle(ImVec4(cola%x,cola%y,cola%z,0._c_float),1._c_float)
                 call ipSetNextFillStyle(colb,rdf_fillalpha)
                 call ipPlotStairs(c_loc(strp),c_loc(ls%rr),c_loc(ls%rg(1,ic)),npts,&
                    ImPlotStairsFlags_Shaded,0_c_int)
              else
                 ! the total, in the color of the text (black in the image)
                 cola = g%Style%Colors(ImGuiCol_Text+1)
                 if (forprint) cola = ImVec4(0._c_float,0._c_float,0._c_float,1._c_float)
                 colb = cola
                 if (forprint) then
                    ! its entry in the legend before that of its
                    ! coordination number, as the area does for the
                    ! others (a line of one point: nothing is drawn)
                    call ipSetNextLineStyle(cola,rdf_lineweight)
                    call ipPlotLine(c_loc(strp),c_loc(ls%rr),c_loc(ls%rg(1,ic)),1_c_int,&
                       ImPlotLineFlags_None,0_c_int)
                 end if
              end if
              if (w%env%rdfcn) then
                 ! a line in the color of the neighbours inside a
                 ! wider one in the color of the atom at the centre
                 strc = "CN: " // rdf_curve_name(ic) // "###environrdfcn" // string(ic) // c_null_char
                 call ipSetAxes(ImAxis_X1,ImAxis_Y2)
                 if (ic > 0) then
                    call ipSetNextLineStyle(cola,rdf_cnweight)
                    call ipPlotStairs(c_loc(strc),c_loc(ls%rr),c_loc(ls%rcn(1,ic)),npts,&
                       ImPlotStairsFlags_None,0_c_int)
                 end if
                 call ipSetNextLineStyle(colb,rdf_cnweight_in)
                 call ipPlotStairs(c_loc(strc),c_loc(ls%rr),c_loc(ls%rcn(1,ic)),npts,&
                    ImPlotStairsFlags_None,0_c_int)
              end if
              call ipSetAxes(ImAxis_X1,ImAxis_Y1)
              call ipSetNextLineStyle(cola,rdf_lineweight)
              call ipPlotLine(c_loc(strp),c_loc(ls%rr),c_loc(ls%rg(1,ic)),npts,&
                 ImPlotLineFlags_None,0_c_int)
              if (forprint .and. ic > 0) then
                 ! the entry of the count in the legend in the color of
                 ! the neighbours, as that of its coordination number
                 ! (a line of one point: nothing is drawn)
                 call ipSetNextLineStyle(colb,rdf_lineweight)
                 call ipPlotLine(c_loc(strp),c_loc(ls%rr),c_loc(ls%rg(1,ic)),1_c_int,&
                    ImPlotLineFlags_None,0_c_int)
              end if
           end do

           if (.not.forprint) then
              ! the distance under the mouse, within the range of the
              ! curves (the plot can be zoomed out beyond it)
              if (w%env%rdfmode == rdf_center) then
                 if (ipIsPlotHovered()) then
                    call ipGetPlotMousePos(xm,ym)
                    rhover = min(max(real(xm,8),0d0),ls%rmax)
                 end if
              end if

              ! the axes, for the image
              call ipSetAxes(ImAxis_X1,ImAxis_Y1)
              call ipGetPlotCurrentLimits(rdflims(1),rdflims(2),rdflims(3),rdflims(4))
              if (w%env%rdfcn) then
                 call ipSetAxes(ImAxis_X1,ImAxis_Y2)
                 call ipGetPlotCurrentLimits(d1,d2,rdflims(5),rdflims(6))
              end if
              okrdf = .true.
           end if
           call ipEndPlot()
           if (.not.forprint) then
              call igGetItemRectSize(szp)
              w%smap%szmap = (/szp%x,szp%y/)
           end if
        end if
      end associate

    end subroutine draw_rdf_plot

    !> A color of the plot of the radial distributions for its image:
    !> darkened if it is too light to show on white (hydrogen, the
    !> light grays), keeping its hue.
    function rdf_print_color(col) result(colp)
      use gui_main, only: lumweights
      type(ImVec4), intent(in) :: col
      type(ImVec4) :: colp

      real(c_float) :: lum
      real(c_float), parameter :: lummax = 0.6_c_float ! the largest luminance on white

      colp = col
      lum = dot_product(lumweights,(/col%x,col%y,col%z/))
      if (lum > lummax) colp = ImVec4(col%x*lummax/lum,col%y*lummax/lum,col%z*lummax/lum,col%w)

    end function rdf_print_color

    !> Default name of a file of the radial distribution with
    !> extension ext: the root of the file of the system and _rdf.
    function rdf_default_file(ext) result(file)
      character(len=*), intent(in) :: ext
      character(kind=c_char,len=:), allocatable :: file

      file = okfile_default(isys,"structure",ext)
      file = file(1:len(file)-len(ext)-1) // "_rdf." // ext

    end function rdf_default_file

    !> Write the curves shown in the plot of the radial distributions
    !> to the text file w%okfile, which the file dialog gave: a
    !> commented header that says what they are, then a line for each
    !> distance (Å) with the neighbours per Å and the running
    !> coordination number of each curve.
    subroutine export_rdf_data()
      use tools_io, only: fopen_write, fclose, uout
      integer :: lu, ic, k, n
      integer, allocatable :: idc(:)

      w%errmsg = ""
      w%okmsg = ""
      if (.not.okrdf) then
         w%errmsg = "There is no radial distribution to write"
         return
      end if

      ! the curves shown
      allocate(idc(rdf_ncurve()+1))
      n = 0
      do ic = 0, rdf_ncurve()
         if (.not.w%env%rdfshow(ic) .or. rdf_left_out(ic)) cycle
         n = n + 1
         idc(n) = ic
      end do
      if (n == 0) then
         w%errmsg = "No curve is shown in the radial distribution: nothing was written"
         return
      end if

      lu = fopen_write(w%okfile,errstop=.false.)
      if (lu < 0) then
         w%errmsg = "Could not open file: " // trim(w%okfile)
         return
      end if
      associate(ls => w%env%ls)
        write (lu,'("# ",A)') table_title("Radial distribution",isys)
        if (w%env%rdfmode == rdf_center .and. ispt) then
           write (lu,'("# Around ",A,", one curve per species of the neighbors")') center_title()
        elseif (w%env%rdfmode == rdf_center) then
           write (lu,'("# Around atom ",A," (cell atom ",A,"), one curve per species of the neighbors")') &
              rdf_atom_name(0,.false.), string(iatc)
        else
           write (lu,'("# Mean around the atoms of each species (and of all, in the total)")')
        end if
        write (lu,'("# Each neighbor is a gaussian of unit area with standard deviation (ang): ",A)') &
           string(ls%rkeysigma,'f',decimal=4)
        write (lu,'("# Column 1: distance (ang)")')
        do k = 1, n
           write (lu,'("# Columns ",A,", ",A,": neighbors per ang and coordination number, ",A)') &
              string(2*k), string(2*k+1), rdf_curve_name(idc(k))
        end do
        do k = 1, size(ls%rr,1)
           write (lu,'(*(1X,ES18.10))') ls%rr(k), (ls%rg(k,idc(ic)), ls%rcn(k,idc(ic)),ic=1,n)
        end do
      end associate
      call fclose(lu)
      write (uout,'("* Radial distribution (",A," curves) written to: ",A/)') string(n), trim(w%okfile)
      w%okmsg = "Radial distribution data written to: " // trim(w%okfile)
      call okfile_save_dir(w%okfile)

    end subroutine export_rdf_data

    !> Save the plot of the radial distributions to the PNG file
    !> w%env%pngfile, which the file dialog gave, for a publication:
    !> drawn again in a separate ImGui context, black on white, at
    !> its size and with its axes in the window, and rendered into a
    !> framebuffer w%smap%imgscale times larger (see export_map in
    !> the editrep_plane submodule).
    subroutine export_rdf_plot()
      use gui_main, only: shader_version, font_ranges
      use tools_io, only: uout
      type(c_ptr) :: pc, dd
      character(kind=c_char,len=:), allocatable, target :: str
      integer(c_int) :: npix(2)
      real(c_float) :: wsz(2), xs
      integer :: i

      w%errmsg = ""
      w%okmsg = ""
      if (.not.okrdf .or. any(w%smap%szmap <= 0._c_float)) then
         w%errmsg = "There is no plot to save"
         return
      end if

      ! the plot in the print context (two frames: the plot lays
      ! itself out in the first)
      call print_image_size(w%smap%szmap,w%smap%imgscale,wsz,xs,npix)
      str = shader_version
      pc = ipPrintContextCreate(igGetFontSize(),xs,print_bakemax,font_dejavu_base85_ptr,c_loc(font_ranges),c_loc(str))
      do i = 1, 2
         call ipPrintFrameBegin(pc,wsz(1),wsz(2))
         call draw_rdf_plot(.true.)
         dd = ipPrintFrameEnd()
      end do
      call print_image_write(dd,npix,w%env%pngfile,w%errmsg)
      call ipPrintContextDestroy(pc)
      if (len(w%errmsg) == 0) then
         write (uout,'("* Radial distribution image (",A,"x",A," pixels) written to: ",A/)') string(npix(1)),&
            string(npix(2)), trim(w%env%pngfile)
         w%okmsg = "Radial distribution image written to: " // trim(w%env%pngfile)
         call okfile_save_dir(w%env%pngfile)
      end if

    end subroutine export_rdf_plot

    !> The radial distribution section: what it is around, the width
    !> of the gaussians, whether the coordination numbers are plotted,
    !> the buttons of the curves, the plot (draw_rdf_plot) and the
    !> line below it. The distributions are calculated again if the
    !> list, the width or the form changed (not during a dynamics
    !> run). Sets rj0:rj1 to the neighbours of the centre within two
    !> widths of the distance under the mouse.
    subroutine draw_rdf_section()
      integer :: i, nc, ncn, nmark, ntl
      real*8 :: sig
      logical :: changed
      character(len=:), allocatable :: opt

      call iw_text("Around",alignframe=.true.)
      opt = "Center atom"
      if (ispt) opt = "Center point"
      call iw_combo_simple("##environrdfmode",opt // c_null_char // "All atoms" //&
         c_null_char,w%env%rdfmode,sameline=.true.,changed=changed,&
         tooltips="The neighbors of the atom or point in 'Center': one curve per species of the&
         & neighbors" // c_null_char //&
         "The mean over the atoms of the structure: one curve per pair of species, the&
         & neighbors of one around an atom of the other" // c_null_char,&
         ttshown=ttshown)
      call iw_tooltip("Whose neighbors the plot counts",ttshown)
      if (changed .and. allocated(w%env%rdfshow)) deallocate(w%env%rdfshow)
      call iw_text("Width (Å)",alignframe=.true.,gap=.true.)
      ldum = iw_dragfloat_real8("##environrdfsigma",x1=w%env%rdfsigma,speed=0.002d0,min=0.005d0,&
         max=1d0,decimal=3,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
      call iw_tooltip("Standard deviation of the gaussian (of unit area) that broadens each&
         & neighbor, so the area under a curve is a number of neighbors",ttshown)
      if (iw_checkbox("Coordination number",w%env%rdfcn,labelleft=.true.,gap=.true.)) &
         w%env%ls%rrefit = .true.
      call iw_tooltip("Plot the running coordination number of each curve (right axis), in the&
         & colors of the curve: the neighbors closer than each distance, of the species and&
         & around the atom that the key of the curve gives",ttshown)

      if (.not.sysc(isys)%md_run) then
         if (w%env%ls%rkeysigma /= w%env%rdfsigma .or. w%env%ls%rmode /= w%env%rdfmode) &
            call radial_distribution()
      end if
      if (.not.rdf_hasdata()) return

      ! the curves, all shown to begin with unless they are too many
      ! (then only the total), and the colors of their atoms
      nc = rdf_ncurve()
      if (allocated(w%env%rdfshow)) then
         if (ubound(w%env%rdfshow,1) /= nc) deallocate(w%env%rdfshow)
      end if
      if (.not.allocated(w%env%rdfshow)) then
         allocate(w%env%rdfshow(0:nc))
         w%env%rdfshow = (nc <= rdf_maxshown)
         w%env%rdfshow(0) = .true.
      end if
      if (allocated(rdfcol)) deallocate(rdfcol)
      allocate(rdfcol(0:sys(isys)%c%nspc))
      do i = 0, sys(isys)%c%nspc
         rdfcol(i) = rdf_atom_color(i)
      end do
      call rdf_toggles(.true.,ntl)

      call draw_rdf_plot(.false.)

      associate(ls => w%env%ls)
        ! what is under the mouse: the neighbours within two widths
        ! (rj0:rj1; the list is sorted), those in the curves shown,
        ! and their coordination number
        if (rhover >= 0d0) then
           sig = w%env%rdfsigma
           do while (rj0 <= ls%nrdf)
              if (ls%rdist(rj0) >= rhover - 2d0 * sig) exit
              rj0 = rj0 + 1
           end do
           rj1 = rj0 - 1
           do while (rj1 < ls%nrdf)
              if (ls%rdist(rj1+1) > rhover + 2d0 * sig) exit
              rj1 = rj1 + 1
           end do
           nmark = 0
           do i = rj0, rj1
              if (rdf_marked(i)) nmark = nmark + 1
           end do
           ncn = 0
           do i = 1, ls%nrdf
              if (ls%rdist(i) > rhover) exit
              if (rdf_marked(i)) ncn = ncn + 1
           end do
           call iw_text("At " // string(rhover,'f',decimal=3) // " Å: " // string(nmark) //&
              " neighbors within 2 widths (yellow), CN " // string(ncn))
        elseif (w%env%rdfmode == rdf_center) then
           call iw_text("Hover the plot to mark the neighbors at a distance",disabled=.true.)
        else
           call iw_text("Each curve is the mean over the atoms of its species",disabled=.true.)
        end if
      end associate

    end subroutine draw_rdf_section

    !> The coordination set of the centre by rule irule (cnrule_*; a
    !> point has only the last).
    !> Bonded: the bonds of the atom in the system; covalent radii:
    !> the atoms closer than the bond factor times the sum of the
    !> covalent radii (those of the system, used for its bonds); ECoN
    !> weight: the atoms with a weight of at least econ_wmin.
    subroutine coordination_set(irule)
      use param, only: icrd_crys
      integer, intent(in) :: irule
      integer :: i, n
      real*8, allocatable :: up2dsp(:,:)
      real*8 :: rcov

      associate(c => sys(isys)%c, ls => w%env%ls)
        if (irule == cnrule_bonded) then
           ! bonded
           n = 0
           if (allocated(c%nstar)) n = c%nstar(iatc)%ncon
           if (allocated(ls%cid)) deallocate(ls%cid,ls%clvec)
           allocate(ls%cid(n),ls%clvec(3,n))
           do i = 1, n
              ls%cid(i) = c%nstar(iatc)%idcon(i)
              ls%clvec(:,i) = c%nstar(iatc)%lcon(:,i)
           end do
           ls%ncoord = n
        elseif (irule == cnrule_covrad) then
           ! covalent radii
           allocate(up2dsp(c%nspc,2))
           up2dsp(:,1) = 0d0
           rcov = sysc(isys)%atmcov(c%spc(c%atcel(iatc)%is)%z)
           do i = 1, c%nspc
              up2dsp(i,2) = sysc(isys)%bondfactor * (rcov + sysc(isys)%atmcov(c%spc(i)%z))
           end do
           call c%list_near_atoms(cx,icrd_crys,.false.,ls%ncoord,eid=ls%cid,lvec=ls%clvec,&
              up2dsp=up2dsp,nozero=.true.)
        else
           ! ECoN weight: from the ECoN stage
           ls%cid = ls%ecid
           ls%clvec = ls%eclvec
           ls%ncoord = size(ls%cid)
        end if
      end associate

    end subroutine coordination_set

    !> The neighbors section (the section is open): how far the list
    !> goes and its species, the ECoN of the atom with that species,
    !> the coordination rule, and the table,
    !> with one row per neighbor or per shell.
    subroutine draw_neigh_section()
      use crystalmod, only: econ_wmin
      integer :: i, iopt
      logical :: changed
      character(len=:), allocatable :: s

      call iw_text("Up to",alignframe=.true.)
      call iw_combo_simple("##environupmode","Distance (Å)" // c_null_char // "Shells" //&
         c_null_char,w%env%upmode,sameline=.true.)
      call iw_tooltip("List the neighbors up to a distance from the center, or up to a number&
         & of shells (atoms at the same distance)",ttshown)
      if (w%env%upmode == 0) then
         ldum = iw_dragfloat_real8("##environupdist",x1=w%env%updist,speed=0.02d0,min=0.1d0,&
            max=50d0,decimal=2,flags=ImGuiSliderFlags_AlwaysClamp,sameline=.true.)
         call iw_tooltip("Largest distance from the center to the neighbors in the list",ttshown)
      else
         ldum = iw_intstepper("##environupshell",w%env%upshell,minval=1_c_int,maxval=100_c_int,&
            sameline=.true.)
         call iw_tooltip("Number of shells of neighbors in the list",ttshown)
      end if

      call iw_text("Species",alignframe=.true.,gap=.true.)
      s = "All" // c_null_char
      do i = 1, sys(isys)%c%nspc
         s = s // trim(sys(isys)%c%spc(i)%name) // c_null_char
      end do
      call iw_combo_simple("##environspc",s,w%env%ispc,sameline=.true.)
      call iw_tooltip("List only the neighbors of this species",ttshown)

      ! the ECoN of the centre with the neighbors of that species
      call iw_text("ECoN:",highlight=.true.,alignframe=.true.,gap=.true.)
      s = "-"
      if (allocated(w%env%ls%econ)) then
         if (w%env%ispc <= ubound(w%env%ls%econ,1)) &
            s = string(w%env%ls%econ(w%env%ispc),'f',decimal=4)
      end if
      call iw_text(s,sameline=.true.)
      call iw_tooltip("Effective coordination number of the center with the neighbors of the&
         & species in 'Species' (all of them, or one): each counts with a weight that decays&
         & with its distance relative to their mean weighted distance (iterated, as ECON)",ttshown)

      call iw_text("Coordinated",alignframe=.true.)
      if (ispt) then
         ! a point: by weight (the rule for the atoms is kept)
         iopt = 0
         call igBeginDisabled(.true._c_bool)
         call iw_combo_simple("##environcnrulept","ECoN weight" // c_null_char,iopt,sameline=.true.)
         call igEndDisabled()
         call iw_tooltip("Which neighbors are coordinated to the point: those whose weight in its&
            & ECoN is at least " // string(econ_wmin,'f',decimal=1) // " (a point has no bonds or&
            & covalent radius, so the other rules do not apply). They are marked in blue in the&
            & view and in the table, which gives their geometry with shells as rows",ttshown,&
            whendisabled=.true.)
      else
         call iw_combo_simple("##environcnrule","Bonded" // c_null_char // "Covalent radii" //&
            c_null_char // "ECoN weight" // c_null_char,w%env%cnrule,sameline=.true.,&
            tooltips="The neighbors bonded to the atom (as the bonds of the system)" // c_null_char //&
            "The neighbors closer than the bond factor times the sum of the covalent radii&
            & (those of the system, used for its bonds)" // c_null_char //&
            "The neighbors whose weight in the ECoN of the atom is at least " //&
            string(econ_wmin,'f',decimal=1) // c_null_char,&
            ttshown=ttshown)
         call iw_tooltip("Which neighbors are coordinated to the atom: they are marked in blue in&
            & the view and in the table, which gives their geometry with shells as rows",ttshown)
      end if

      call iw_text("Rows",alignframe=.true.,gap=.true.)
      call iw_combo_simple("##environrows","Atoms" // c_null_char // "Shells" // c_null_char,&
         w%env%rows,sameline=.true.,changed=changed,&
         tooltips="One row per neighbor" // c_null_char //&
         "One row per shell and atom (a shell may hold several kinds of atom), with the number&
         & of atoms and the geometry of the coordinated neighbors in the shell" // c_null_char,&
         ttshown=ttshown)
      call iw_tooltip("What a row of the table is. The neighbors of the row under the mouse are&
         & marked in yellow in the view",ttshown)
      call iw_helpermark("The rows with a blue background are the neighbors coordinated to the&
         & center, by the rule in 'Coordinated'; they have blue halos in the view. With shells as&
         & rows, a row is blue if any of its atoms is coordinated.")
      ! a table waiting to be written to a file is not the one shown now
      if (changed) call w%table_write_cancel()

      ! the table
      call draw_table()

    end subroutine draw_neigh_section

    !> The geometry cell of a row of the table of shells with
    !> coordinated neighbors, in shell ish: the closest ideal shape to
    !> the coordinated neighbors of the shell and its deviation, and
    !> the second closest in the tooltip. Returns the right end of the
    !> text (screen coordinates), wherever the table clips it.
    function geometry_cell(ish) result(xend)
      integer, intent(in) :: ish
      real(c_float) :: xend

      type(ImVec2) :: rmax
      character(len=:), allocatable :: str

      if (w%env%ls%cshape(1,ish) == 0) then
         ! no ideal shape with this number of neighbors
         call iw_text("-")
      else
         call iw_text(shape_label(ish,1))
         ! the text of the tooltip, only if it is going to be shown
         if (igIsItemHovered(ImGuiHoveredFlags_AllowWhenBlockedByPopup)) then
            str = "Closest ideal shape to the coordinated neighbors listed in this shell (of any&
               & kind), and the root mean square difference between their sorted angles at the&
               & center and those of the shape (zero for a perfect match; distances do not count)"
            if (w%env%ls%cshape(2,ish) > 0) str = str // ". Next closest: " // shape_label(ish,2)
            call iw_tooltip(str,ttshown)
         end if
      end if
      call igGetItemRectMax(rmax)
      xend = rmax%x

    end function geometry_cell

    !> The closest (k = 1) or second closest (2) ideal shape to the
    !> coordinated neighbors of shell ish, and its deviation.
    function shape_label(ish,k) result(str)
      use crystalmod, only: coordination_shape_name
      integer, intent(in) :: ish, k
      character(len=:), allocatable :: str

      str = coordination_shape_name(w%env%ls%cshape(k,ish)) // " (" //&
         string(w%env%ls%cshdev(k,ish),'f',decimal=1) // "°)"

    end function shape_label

    !> The table of neighbours (the section is open): one row per
    !> neighbour, or one per group (shell and atom) if the rows are
    !> shells. The rows with coordinated neighbours have a background
    !> and, if they are groups, the geometry of their shell. Sets
    !> ihover to the hovered row.
    subroutine draw_table()
      use utils, only: iw_window_width
      integer :: i, i1, i2
      logical :: hascoord
      logical :: grouped
      integer(c_int) :: coordbg
      type(ImVec2) :: pos
      real(c_float) :: xright, xover

      grouped = (w%env%rows == rows_shells)
      tflags = ImGuiTableFlags_None
      tflags = ior(tflags,ImGuiTableFlags_NoSavedSettings)
      tflags = ior(tflags,ImGuiTableFlags_RowBg)
      tflags = ior(tflags,ImGuiTableFlags_Borders)
      tflags = ior(tflags,ImGuiTableFlags_SizingFixedFit)
      tflags = ior(tflags,ImGuiTableFlags_ScrollY)
      ! a different table in each mode, so each keeps its own column widths
      if (grouped) then
         str1 = "##environtableshells" // c_null_char
         nrow = w%env%ls%ngroup
      else
         str1 = "##environtable" // c_null_char
         nrow = w%env%ls%nat
      end if

      ! the columns of this mode
      ncol = 0
      icol = -1
      call addcol(ic_shell)
      call addcol(ic_name)
      call addcol(ic_id)
      if (grouped) then
         call addcol(ic_count)
      else
         ! in a molecule, the cell id is the id
         if (.not.ismol) then
            call addcol(ic_cidx)
            call addcol(ic_lvec)
         end if
      end if
      call addcol(ic_dist)
      call addcol(ic_wecon)
      if (grouped) call addcol(ic_geom)

      ! the rest of the window above what is laid out below the table,
      ! but at least a few rows (the stretch beyond them is elastic)
      call igGetCursorScreenPos(pos)
      call igGetContentRegionAvail(sz0)
      xright = pos%x + sz0%x
      xover = -huge(1._c_float)
      sz0%x = 0._c_float
      sz0%y = sz0%y - hbelow
      sz0%y = max(sz0%y,iw_calcheight(6,0,.false.))
      w%heightslack = sz0%y - iw_calcheight(6,0,.false.)
      if (.not.igBeginTable(c_loc(str1),ncol,tflags,sz0,0._c_float)) return
      ! the rows end at the vertical scroll bar, if there is one
      if (igGetScrollMaxY() > 0._c_float) xright = xright - g%Style%ScrollbarSize
      coordbg = igGetColorU32_Vec4(ImVec4(coord_rgb(1),coord_rgb(2),coord_rgb(3),coord_bgalpha))

      ! the headers, in the order of the columns
      call column(ic_shell,"Shell")
      call column(ic_name,"Atom")
      call column(ic_id,"Id")
      call column(ic_cidx,"Cell id")
      call column(ic_lvec,"Lattice vector")
      call column(ic_count,"Count")
      call column(ic_dist,"Distance (Å)")
      call column(ic_wecon,"ECoN weight")
      call column(ic_geom,"Geometry")
      call iw_table_headers_row(freezetop=.true.,writemenu=iwrite,ttshown=ttshown)

      clipper = ImGuiListClipper_ImGuiListClipper()
      call ImGuiListClipper_Begin(clipper,nrow,igGetTextLineHeightWithSpacing())
      call w%table_write_begin(itable_neigh,iwrite,clipper)
      do while (ImGuiListClipper_Step(clipper))
         call c_f_pointer(clipper,clipper_f)
         do i = clipper_f%DisplayStart+1, clipper_f%DisplayEnd
            ! the neighbours in this row: one, or the atoms of a group
            call row_range(i,i1,i2)
            hascoord = any(w%env%ls%iscoord(i1:i2))

            call igTableNextRow(ImGuiTableRowFlags_None,0._c_float)
            if (hascoord) call igTableSetBgColor(ImGuiTableBgTarget_RowBg0,coordbg,-1_c_int)
            associate(c => sys(isys)%c, ls => w%env%ls, j => w%env%ls%eid(i1))
              if (setcol(ic_shell)) &
                 call iw_cell_right(string(ls%ishell(i1)))
              ! selectable spans the row; hovering it marks its atoms in the view
              if (iw_highlight_selectable("##environrow" // string(i))) ihover = i
              if (setcol(ic_name)) &
                 call iw_text(trim(c%at(c%atcel(j)%idx)%name))
              if (setcol(ic_id)) &
                 call iw_cell_right(string(c%atcel(j)%idx))
              if (setcol(ic_count)) &
                 call iw_cell_right(string(i2-i1+1))
              if (setcol(ic_cidx)) &
                 call iw_cell_right(string(j))
              if (setcol(ic_lvec)) &
                 call iw_text(lvec_string(ls%lvec(:,i1)+clv))
              if (setcol(ic_dist)) &
                 call iw_cell_right(string(ls%dist(i1)*bohrtoa,'f',decimal=5))
              if (setcol(ic_wecon)) &
                 call iw_cell_right(string(ls%wecon(i1),'f',decimal=4))
              if (hascoord) then
                 if (setcol(ic_geom)) xover = max(xover,geometry_cell(ls%ishell(i1)) - xright)
              end if
            end associate
         end do
      end do
      call ImGuiListClipper_End(clipper)
      call ImGuiListClipper_destroy(clipper)
      call w%table_write_end(itable_neigh,table_title("Environment of " // center_title(),isys))
      call igEndTable()

      ! if the geometry (the last column) does not fit, ask the window
      ! to grow: once for each width, so the user can make it narrower
      ! afterwards
      xover = xover + g%Style%CellPadding%x + 1._c_float
      if (xover > 0._c_float) then
         xover = iw_window_width() + xover
         if (abs(xover - w%env%widthreq) >= 1._c_float) then
            w%env%widthreq = xover
            w%needwidth = xover
         end if
      end if

    end subroutine draw_table

    !> Add column id to the columns of the table (at the end).
    subroutine addcol(id)
      integer(c_int), intent(in) :: id
      icol(id) = int(ncol,c_int)
      ncol = ncol + 1
    end subroutine addcol

    !> Move to column id of the current row; false if the table does
    !> not have it, or if it is clipped.
    function setcol(id) result(ok)
      integer(c_int), intent(in) :: id
      logical :: ok
      ok = .false.
      if (icol(id) < 0) return
      ok = igTableSetColumnIndex(icol(id))
    end function setcol

    !> The header of column id, if the table has it.
    subroutine column(id,title)
      integer(c_int), intent(in) :: id
      character(len=*), intent(in) :: title
      if (icol(id) < 0) return
      call iw_table_column(title,id=id,flags=ImGuiTableColumnFlags_WidthFixed)
    end subroutine column

    !> The neighbours i1 to i2 in row irow of the table: one, or the
    !> atoms of a group if grouped.
    subroutine row_range(irow,i1,i2)
      integer, intent(in) :: irow
      integer, intent(out) :: i1, i2

      if (w%env%rows == rows_shells) then
         i1 = w%env%ls%igroup(irow)
         i2 = w%env%ls%igroup(irow+1) - 1
      else
         i1 = irow
         i2 = irow
      end if

    end subroutine row_range

    !> Mark the centre, its coordinated neighbours, and the neighbours
    !> of the hovered row in the anchor view, with translucent halos.
    subroutine draw_markers()
      use representations, only: rep_shape, shapekind_sphere, shapekind_cylinder
      type(rep_shape), allocatable :: shp(:)
      integer :: i, n, i1, i2
      real*8 :: x0(3), rad

      if (.not.associated(win(iview)%sc)) return
      if (win(iview)%sc%isinit == 0) return

      ! the atoms of the hovered row
      i1 = 1
      i2 = 0
      if (ihover > 0) call row_range(ihover,i1,i2)

      allocate(shp(1 + w%env%ls%ncoord + 2 * max(i2-i1+1,0) + max(rj1-rj0+1,0)))
      n = 1
      x0 = cenpos()
      rad = halo_radmin
      if (.not.ispt) rad = halo_rad(iatc)
      shp(1) = rep_shape(kind=shapekind_sphere,x1=x0,rad=rad,rgb=center_rgb,alpha=halo_alpha,rim=.true.)

      ! the coordinated neighbours
      do i = 1, w%env%ls%ncoord
         n = n + 1
         shp(n) = rep_shape(kind=shapekind_sphere,x1=atpos(w%env%ls%cid(i),w%env%ls%clvec(:,i)),&
            rad=halo_rad(w%env%ls%cid(i)),rgb=coord_rgb,alpha=halo_alpha,rim=.true.)
      end do

      ! the neighbours of the hovered row, with a line from the centre
      ! (it shows past the bonds)
      do i = i1, i2
         n = n + 1
         shp(n) = rep_shape(kind=shapekind_sphere,x1=atpos(w%env%ls%eid(i),w%env%ls%lvec(:,i)),&
            rad=halo_rad(w%env%ls%eid(i)),rgb=hover_rgb,alpha=hover_alpha,rim=.true.)
         n = n + 1
         shp(n) = rep_shape(kind=shapekind_cylinder,x1=x0,&
            v=reshape((/atpos(w%env%ls%eid(i),w%env%ls%lvec(:,i))-x0,0d0,0d0,0d0,0d0,0d0,0d0/),(/3,3/)),&
            rad=0.05d0,rgb=hover_rgb)
      end do

      ! the neighbours near the distance under the mouse in the plot
      if (rhover >= 0d0) then
         do i = rj0, rj1
            if (.not.rdf_marked(i)) cycle
            n = n + 1
            shp(n) = rep_shape(kind=shapekind_sphere,x1=atpos(w%env%ls%rid(i),w%env%ls%rlvec(:,i)),&
               rad=halo_rad(w%env%ls%rid(i)),rgb=hover_rgb,alpha=hover_alpha,rim=.true.)
         end do
      end if
      call win(iview)%sc%show_transient_shapes(w%uid,1,shp(1:n))

    end subroutine draw_markers

    !> Position in the scene (Cartesian, bohr; molecules: in the
    !> frame of the shapes) of cell atom iat with lattice vector lv
    !> from the centre's cell, in the image of the centre.
    function atpos(iat,lv) result(x)
      integer, intent(in) :: iat, lv(3)
      real*8 :: x(3)
      associate(c => sys(isys)%c)
        x = c%x2c(c%atcel(iat)%x + lv + clv)
        if (ismol) x = x + c%molx0
      end associate
    end function atpos

    !> Radius of the halo around cell atom iat.
    function halo_rad(iat) result(r)
      use param, only: atmcov0
      integer, intent(in) :: iat
      real*8 :: r
      associate(c => sys(isys)%c)
        r = max(halo_scale * atmcov0(c%spc(c%atcel(iat)%is)%z),halo_radmin)
      end associate
    end function halo_rad

    !> A lattice vector as text.
    function lvec_string(lv) result(str)
      integer, intent(in) :: lv(3)
      character(len=:), allocatable :: str
      str = string(lv(1)) // " " // string(lv(2)) // " " // string(lv(3))
    end function lvec_string

    !> Forget a pending pick and release the view it was armed on.
    subroutine cancel_pick()
      if (.not.w%env%picking) return
      if (w%env%pickview >= 1 .and. w%env%pickview <= nwin) &
         call win(w%env%pickview)%viewmode_release_forced(w%id)
      w%env%picking = .false.
    end subroutine cancel_pick

  end subroutine draw_environ

end submodule environ
