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

! Scene object and GL rendering utilities
submodule (representations) proc
  use param, only: bohrtoa
  use global, only: new_uid
  implicit none

  ! extension of unit cell in the vacuum direction
  real*8, parameter :: vacextension = 2d0 / bohrtoa

  ! a guest crystal drawn by the pairs of its atoms with those of the
  ! host: two positions (fractional coordinates) this close are the same
  real*8, parameter :: guest_pair_eps = 1d-3

  ! what add_cp_items appends for each critical point (its images)
  integer, parameter :: cpitem_sphere = 1 ! a sphere (critical points object)
  integer, parameter :: cpitem_label = 2 ! a label (labels object)
  integer, parameter :: cpitem_path = 3 ! the bond paths of a BCP (gradient paths object)

contains

  !> Initialize a representation for system isys. itype is the
  !> representation type, flavor is the representation flavor, and
  !> icount is the count array of the calling scene.
  module subroutine representation_init(r,isys,itype,flavor,icount)
    use systems, only: sys_ready, ok_system
    use tools_io, only: string
    class(representation), intent(inout) :: r
    integer, intent(in) :: isys
    integer, intent(in) :: itype
    integer, intent(in) :: flavor
    integer, intent(inout) :: icount(0:repflavor_NUM)

    ! check the system is sane
    if (.not.ok_system(isys,sys_ready)) return

    ! save the basic information in the represntation from the arguments
    r%id = isys
    r%type = itype
    r%flavor = flavor

    ! a valid type marks the object as initialized; the name comes from
    ! the flavor, which belongs to exactly one kind
    r%isinit = (itype >= reptype_atoms .and. itype <= reptype_NUM)
    r%shown = r%isinit
    if (r%isinit .and. flavor >= 0 .and. flavor <= repflavor_NUM) then
       r%name = trim(repflavor_name(flavor))
    else
       r%name = ""
    end if

    ! increment type counter and set name
    icount(flavor) = icount(flavor) + 1
    if (icount(flavor) > 1) then
       r%name = trim(r%name) // "/" // string(icount(flavor))
    end if

    ! increment global counter
    icount(0) = icount(0) + 1
    r%iord = icount(0)
    r%uid = new_uid()

    ! set all default values
    call r%set_defaults(0)

  end subroutine representation_init

  !> Set all values to default for the representation. Set a subset of
  !> defaults if itype = 0 (all), 1 (atom), 2 (bonds), 3 (labels),
  !> 4 (mol), 5 (unit cell), 6 (cartesian axes), 7 (unused, was the rotation axis),
  !> 8 (coordination polyhedra), 9 (symmetry elements), 10 (text annotations),
  !> 11 (measurements), 12 (isosurfaces), 13 (geometric shapes),
  !> 14 (critical points), 15 (gradient paths), 16 (planar shapes),
  !> 17 (legend), 18 (scale bar), 19 (color bar), 20 (plane map),
  !> 21 (Wigner-Seitz cell), 22 (lattice vectors), 23 (special k-points),
  !> 24 (k-path), 25 (surface of a region).
  module subroutine representation_set_defaults(r,itype)
    use systems, only: sys, sys_ready, ok_system, atprop_charge_name, atprop_region_at
    use global, only: bondfactor_def, bonddelta_def
    use gui_main, only: ColorAtomBorder_def, ColorBond_def, ColorBondBorder_def,&
       ColorLabel_def, ColorAxes_def, ColorVdwContacts_def,&
       ColorHbonds_def, ColorHbondStrong_def, ColorHbondModerate_def, ColorHbondWeak_def,&
       ColorOccEmpty_def, ColorCP, ColorGpath
    use param, only: atmcov0, atmvdw0
    class(representation), intent(inout) :: r
    integer, intent(in) :: itype

    integer :: isys

    ! check the system is sane
    isys = r%id
    if (.not.ok_system(isys,sys_ready)) return

    !! initialize an empty representation
    if (itype == 0) then
       ! the view of the scene Display: follow its periodicity
       r%disp = rep_display()
    end if

    !--> guest system: the look (the system and its placement stay)
    if (itype == 0 .and. r%type == reptype_guest) then
       r%guest%atoms = .true.
       r%guest%bonds = .true.
       r%guest%hideh = .false.
       r%guest%rgb = guest_rgb_def
       r%guest%mix = 0._c_float
       r%guest%alpha = 1._c_float
       r%guest%radscale = 1d0
       r%guest%bondscale = 1d0
       call r%guest%disp%init(isys)
    end if

    !--> atoms
    if (itype == 0 .or. itype == 1) then
       r%atoms%radii_type = 0
       r%atoms%radii_scale = atomcovradscale_def
       r%atoms%radii_value = atomconstantrad_def
       r%atoms%color_type = 0
       r%atoms%apname = atprop_charge_name
       r%atoms%icmap = iso_cmap_div
       r%atoms%icmap_auto = .true.
       r%atoms%maprange = (/-1d0,1d0/)
       r%atoms%maprange_auto = .true.
       r%atoms%border_size = atomborder_def
       r%atoms%border_rgb = ColorAtomBorder_def
       r%atoms%occ_sectors = occ_sectors_def
       r%atoms%occ_empty_rgb = ColorOccEmpty_def
       r%atoms%fitpoly = fitpoly_def
       if (r%flavor == repflavor_atoms_licorice .or. r%flavor == repflavor_bonds_licorice) then
          r%atoms%radii_type = 2
          r%atoms%radii_value = atomrad_licorice_def
       end if
    end if

    !--> bonds
    if (itype == 0 .or. itype == 2) then
       r%bonds%atmrad = atmcov0
       r%bonds%bfactor = bondfactor_def
       r%bonds%bdelta = bonddelta_def
       r%bonds%color_style = 0
       r%bonds%border_size = bondborder_def
       r%bonds%rad = bondrad_def
       r%bonds%border_rgb = ColorBondBorder_def
       r%bonds%rgb = ColorBond_def
       r%bonds%order = 4 ! calculated (value from ordcon)
       r%bonds%imol = 0
       r%bonds%bothends = .true.
       r%bonds%hbond_classify = hbond_classify_def
       if (r%flavor == repflavor_bonds_sticks) then
          r%bonds%color_style = 1
          r%bonds%border_size = bondborder_stickflav_def
       elseif (r%flavor == repflavor_bonds_licorice) then
          r%bonds%color_style = 1
          r%bonds%rad = bondrad_licorice_def
       elseif (r%flavor == repflavor_bonds_vdwcontacts) then
          ! van der waals contacts: dashed, intermolecular-only bonds using
          ! the sum of the van der Waals radii as the distance cutoff
          r%bonds%atmrad = atmvdw0
          r%bonds%bfactor = bondfactor_vdwcontacts_def
          r%bonds%order = 0 ! dashed
          r%bonds%imol = 2 ! intermolecular only
          r%bonds%bothends = .false.
          r%bonds%rad = bondrad_vdwcontacts_def
          r%bonds%border_size = 0d0
          r%bonds%rgb = ColorVdwContacts_def
       elseif (r%flavor == repflavor_bonds_hbonds) then
          ! hydrogen bonds: dashed, intermolecular-only contacts.
          ! Jeffrey-Steiner strength classification (distance + D-H...A angle) is applied at render time.
          r%bonds%atmrad = atmvdw0
          r%bonds%bfactor = bondfactor_hbonds_def
          r%bonds%order = 0 ! dashed
          r%bonds%imol = 2 ! intermolecular only
          r%bonds%bothends = .false.
          r%bonds%rad = bondrad_vdwcontacts_def
          r%bonds%border_size = 0d0
          r%bonds%rgb = ColorHbonds_def
          r%bonds%hbond_classify = .true.
          r%bonds%hbond_rgb(:,1) = ColorHbondStrong_def
          r%bonds%hbond_rgb(:,2) = ColorHbondModerate_def
          r%bonds%hbond_rgb(:,3) = ColorHbondWeak_def
          r%bonds%hbond_dist = hbond_dist_def
          r%bonds%hbond_ang = hbond_ang_def
       end if
    end if

    !--> labels
    if (itype == 0 .or. itype == 3) then
       r%labels%type = 0
       r%labels%apname = atprop_charge_name
       r%labels%apdec = 2
       r%labels%scale = label_scale_def
       r%labels%scale_cp = label_scale_cp_def
       r%labels%rgb = ColorLabel_def
       r%labels%const_size = .false.
       r%labels%offset = (/0d0,0d0,0d0/)
       r%labels%fref = field_ref() ! set by update_styles (cps_field_default)
    end if

    ! unit cell
    if (itype == 0 .or. itype == 5) then
       r%uc%inner = .true.
       r%uc%coloraxes = .true.
       r%uc%vaccutsticks = .true.
       r%uc%radius = uc_radius_def
       r%uc%radiusinner = uc_radiusinner_def
       r%uc%rgb = 0._c_float
       r%uc%innersteplen = uc_innersteplen_def
       r%uc%innerstipple = .true.
       r%uc%origin = 0d0
       ! reciprocal cell: its sizes are in bohr^-1
       if (r%type == reptype_reccell) r%uc%radius = uc_radius_def / recip_scale(sys(isys)%c)
    end if

    ! cartesian axes
    if (itype == 0 .or. itype == 6) then
       r%axes%kind = 0 ! cartesian
       r%axes%placement = axplace_window
       r%axes%origin = 0d0
       if (sys(isys)%c%ismolecule) then
          r%axes%coordtype = 1 ! cartesian (angstrom)
       else
          r%axes%coordtype = 0 ! crystallographic
       end if
       r%axes%winpos = axes_winpos_def
       r%axes%length = axes_length_def
       r%axes%radius = axes_radius_def
       r%axes%conelength = axes_conelength_def
       r%axes%coneradius = axes_coneradius_def
       r%axes%rgb = ColorAxes_def ! x = red, y = green, z = blue
       r%axes%showlabels = .true.
       r%axes%labelscale = axes_labelscale_def
       r%axes%labelconstsize = .false.
       r%axes%labeldistance = axes_labeldistance_def
       r%axes%labeloffset = 0d0
       r%axes%scalewithzoom = .false.
       r%axes%scale = 1d0
       r%axes%scale_auto = (r%axes%placement == axplace_window)
       r%axes%labelrgb = 0._c_float
       r%axes%labelstr(1) = "x"
       r%axes%labelstr(2) = "y"
       r%axes%labelstr(3) = "z"
       ! reciprocal axes: a*, b*, c*, always in the window
       if (r%type == reptype_recaxes) then
          r%axes%kind = 2
          r%axes%labelstr(1) = "a*"
          r%axes%labelstr(2) = "b*"
          r%axes%labelstr(3) = "c*"
       end if
    end if

    ! coordination polyhedra
    if (itype == 0 .or. itype == 8) then
       r%poly%alpha = polyalpha_def
       r%poly%usecentercolor = poly_usecentercolor_def
       r%poly%rgb = polyface_rgb_def
       r%poly%edge_rad = polyedgerad_def
       r%poly%edge_rgb = polyedge_rgb_def
       r%poly%usecentercolor_edge = poly_usecentercolor_edge_def
       r%poly%coplanar_eps = polycoplanar_def
       r%poly%showcorners = poly_showcorners_def
       r%poly%ihighlight = 0
       r%poly%rgbhl = iso_rgb_hl
    end if

    ! symmetry elements
    if (itype == 0 .or. itype == 9) then
       if (sys(isys)%c%ismolecule) then
          r%symelem%coordtype = 2 ! cartesian (bohr)
          if (sys(isys)%c%pg%avail) then
             r%symelem%origin = sys(isys)%c%pg%xcm + sys(isys)%c%molx0
          else
             r%symelem%origin = 0d0
          end if
       else
          r%symelem%coordtype = 0 ! crystallographic
          r%symelem%origin = 0d0
       end if
       r%symelem%usecustomrgb = .false.
       r%symelem%rgb = symelem_rgb_def
       if (r%symelem%style%isinit) r%symelem%style%shown = .true.
    end if

    ! text annotations
    if (itype == 0 .or. itype == 10) then
       ! a new text object starts empty (the editor's toolbar adds the items)
       r%text%ntext = 0
       r%text%isel = 0
       if (allocated(r%text%t)) deallocate(r%text%t)
    end if

    ! measurements: the item list (and per-item style) is preserved; a fresh
    ! representation starts empty. Style is per-item, so nothing category-wide
    ! to reset here.
    if (itype == 0 .or. itype == 11) then
       if (.not.allocated(r%measure%item)) r%measure%nitem = 0
       r%measure%isel = 0
    end if

    ! isosurfaces
    if (itype == 0 .or. itype == 12) then
       call r%iso%fref%set(sys(isys),max(sys(isys)%iref,0))
       ! the custom grid is seeded written both ways, and valid: the
       ! editor re-seeds it from the grid on screen when the custom level
       ! is picked, but a degenerate region leaves it nothing to read
       r%iso%icustom = iso_custom_npts
       r%iso%nptscustom = iso_npts_custom_min
       r%iso%ptsangcustom = iso_level_ptsang(iso_defaultlevel)
       r%iso%ilevel = iso_defaultlevel
       ! through apply_grid, so that the stamp of the applied state is
       ! written here too (set_field re-applies it for an isosurface)
       call r%iso%apply_grid((/0,0,0/),r%iso%iregion,r%iso%rgn_x)
       r%iso%niso = 0
       if (allocated(r%iso%slot)) deallocate(r%iso%slot)
       call r%iso%add_iso() ! the last-resort default level; set_field overwrites it below
       if (allocated(r%iso%qkey_built)) deallocate(r%iso%qkey_built)
       if (r%type == reptype_isosurface) &
          call r%iso%set_field(isys,r%iso%fref%id)
    end if

    ! critical points
    if (itype == 0 .or. itype == 14) then
       r%cps = rep_cps()
       call r%cps%fref%set(sys(isys),cps_field_default(isys))
       r%cps%rgb = ColorCP
    end if

    ! gradient paths
    if (itype == 0 .or. itype == 15) then
       r%gpaths = rep_gpaths()
       call r%gpaths%fref%set(sys(isys),cps_field_default(isys,withpaths=.true.))
       r%gpaths%rgb = ColorGpath
    end if

    ! geometric shapes
    if (itype == 0 .or. itype == 13) then
       r%shapes%nshape = 0
       r%shapes%isel = 0
       if (allocated(r%shapes%shape)) deallocate(r%shapes%shape)
       ! a new object starts empty: the shapes are drawn in the view
    end if

    ! planar shapes: a new object starts empty, the shapes are drawn in the view
    if (itype == 0 .or. itype == 16) then
       r%planar%nshape = 0
       r%planar%isel = 0
       if (allocated(r%planar%shape)) deallocate(r%planar%shape)
    end if

    ! legend
    if (itype == 0 .or. itype == 17) then
       r%legend = rep_legend()
    end if

    ! scale bar
    if (itype == 0 .or. itype == 18) then
       r%scalebar = rep_scalebar()
    end if

    ! color bar
    if (itype == 0 .or. itype == 19) then
       r%colorbar = rep_colorbar()
    end if

    ! plane map: the default plane of the system
    if (itype == 0 .or. itype == 20) then
       r%slice = rep_slice()
       if (r%type == reptype_slice) call r%slice%d%set_defaults(isys)
    end if

    ! Wigner-Seitz cell
    if (itype == 0 .or. itype == 21) then
       r%ws = rep_wscell()
       ! one cell, at the origin
       allocate(r%ws%pts(3,1))
       r%ws%pts = 0d0
       ! Brillouin zone: its sizes are in bohr^-1
       if (r%type == reptype_bz) r%ws%edge_rad = wsedgerad_def / recip_scale(sys(isys)%c)
    end if

    ! lattice vectors
    if (itype == 0 .or. itype == 22) then
       r%lv = rep_latvec()
       ! reciprocal lattice: its sizes are in bohr^-1
       if (r%type == reptype_reclat) then
          r%lv%rad = latvec_rad_def / recip_scale(sys(isys)%c)
          r%lv%border_size = atomborder_def / recip_scale(sys(isys)%c)
       end if
    end if

    ! special k-points (sizes in bohr^-1)
    if (itype == 0 .or. itype == 23) then
       r%skp = rep_skpoints()
       r%skp%rad = skp_rad_def / recip_scale(sys(isys)%c)
       r%skp%border_size = atomborder_def / recip_scale(sys(isys)%c)
       r%skp%label_rgb = ColorLabel_def
    end if

    ! k-path (sizes in bohr^-1): the suggested band path of the system
    if (itype == 0 .or. itype == 24) then
       r%kpath = rep_kpath()
       r%kpath%rad = kpath_rad_def / recip_scale(sys(isys)%c)
       r%kpath%ptrad = kpath_ptrad_def / recip_scale(sys(isys)%c)
       r%kpath%label_rgb = ColorLabel_def
       if (r%type == reptype_kpath) call kpath_seed(r%kpath,isys)
    end if

    ! surface of a region: the look, with the color of its atom (the
    ! region stays)
    if (itype == 0 .or. itype == 25) then
       r%surf%rgb = surf_rgb_def
       r%surf%alpha = surf_alpha_def
       r%surf%imap_mode = iso_map_color
       r%surf%mapref = field_ref()
       r%surf%mapexpr = ""
       r%surf%icmap = iso_cmap_seq
       r%surf%icmap_auto = .true.
       r%surf%maprange = (/0d0,1d0/)
       r%surf%maprange_auto = .true.
       call surface_clear_drawn(r%surf)
       if (r%type == reptype_surface .and. r%surf%set) &
          r%surf%rgb = atprop_region_rgb(isys,atprop_region_at(isys,r%surf%x))
       if (r%type == reptype_surface .and. r%flavor == repflavor_sigsurface) then
          ! a sigma-hole surface: the colors of the potential, and the markers
          r%surf%imap_mode = iso_map_field
          r%surf%icmap = iso_cmap_div
          r%surf%icmap_auto = .false.
          r%surf%markers = .true.
       end if
    end if

    ! initialize the styles
    call r%reset_all_styles(itype)

  end subroutine representation_set_defaults

  !> Whether this representation is drawn over the cells of the Display
  module function representation_uses_periodicity(r) result(ok)
    class(representation), intent(in) :: r
    logical :: ok

    ok = reptype_is_atombased(r%type) .or. r%type == reptype_unitcell .or. r%type == reptype_symelem .or.&
       r%type == reptype_cps .or. r%type == reptype_gpaths .or. r%type == reptype_wscell .or.&
       r%type == reptype_latvec .or. r%type == reptype_surface
    if (r%type == reptype_isosurface) ok = r%iso%per0_built

  end function representation_uses_periodicity

  !> Whether this representation kind is drawn over the atoms of the
  !> system: the kinds that consume the scene Display
  module function reptype_is_atombased(itype) result(ok)
    integer, intent(in) :: itype
    logical :: ok

    ok = (itype == reptype_atoms .or. itype == reptype_bonds .or.&
       itype == reptype_labels .or. itype == reptype_polyhedra)

  end function reptype_is_atombased

  !> The lattice points of system isys in the region drawn by an
  !> object with periodicity override ovr in a view with Display disp,
  !> by the rule for the atoms: a point is drawn if it is in the
  !> ncells cells starting at the display origin (tshift), and also on
  !> the upper faces of the region if the Display draws borders. The
  !> points are the cell origins (lattice = replat_cell) or the cell
  !> origins plus the centering vectors (replat_primitive). Returns np
  !> points in ipt(:,1:np): the cell (1:3) and the centering vector
  !> (4); the point is at ipt(1:3) + c%cen(:,ipt(4)) (fractional). If
  !> margin is given, the region grows by that many cells on each side.
  module subroutine lattice_points(isys,lattice,disp,ovr,np,ipt,margin)
    use systems, only: sys
    integer, intent(in) :: isys
    integer, intent(in) :: lattice
    type(scene_display), intent(in) :: disp
    type(rep_display), intent(in) :: ovr
    integer, intent(out) :: np
    integer, allocatable, intent(inout) :: ipt(:,:)
    integer, intent(in), optional :: margin

    real*8, parameter :: eps = 1d-5 ! on a face of the region (fractional)

    integer :: i1, i2, i3, k, ncv, n(3), l0(3), l1(3)
    real*8 :: x(3), tshift(3), xhi(3)
    logical :: border

    if (allocated(ipt)) deallocate(ipt)
    np = 0
    associate(c => sys(isys)%c)
      if (c%ismolecule) then
         allocate(ipt(4,0))
         return
      end if
      n = disp%ncells(ovr)
      tshift = disp%tshift
      border = disp%border
      if (ovr%ignoresel) then
         tshift = 0d0
         border = .true.
      end if
      if (present(margin)) then
         tshift = tshift - margin
         n = n + 2 * margin
      end if
      ncv = 1
      if (lattice == replat_primitive) ncv = c%ncv

      ! the upper faces of the region are included only with borders
      xhi = n + merge(eps,-eps,border)

      ! the cell origins that can reach the region
      l0 = floor(tshift) - 1
      l1 = ceiling(tshift) + n
      allocate(ipt(4,product(l1-l0+1)*ncv))
      do i1 = l0(1), l1(1)
         do i2 = l0(2), l1(2)
            do i3 = l0(3), l1(3)
               do k = 1, ncv
                  x = (/i1,i2,i3/) + c%cen(:,k) - tshift
                  if (any(x < -eps) .or. any(x > xhi)) cycle
                  np = np + 1
                  ipt(:,np) = (/i1,i2,i3,k/)
               end do
            end do
         end do
      end do
    end associate
    call origin_first(np,ipt)

  end subroutine lattice_points

  !> The fractional start s of the cell in which the atoms of system
  !> isys are drawn by an object with periodicity override ovr in a
  !> view with Display disp, for what is drawn over a whole cell (a
  !> periodic isosurface): the display origin (tshift), or, along a
  !> vacuum direction, where the atoms are moved to reassemble the
  !> slab (atom_image_vacuum), the middle of the vacuum. The cells
  !> drawn are then [s, s+1), [s+1, s+2), etc. Zero in molecules.
  !> Along a vacuum direction the display origin is ignored (the atom
  !> loops apply both and split the slab again there).
  module function display_cell_window(isys,disp,ovr) result(s)
    use systems, only: sys
    integer, intent(in) :: isys
    type(scene_display), intent(in) :: disp
    type(rep_display), intent(in) :: ovr
    real*8 :: s(3)

    logical :: dovac(3)
    real*8 :: ucini(3), ucend(3)

    s = 0d0
    if (sys(isys)%c%ismolecule) return
    if (.not.ovr%ignoresel) s = disp%tshift
    call atom_image_vacuum(sys(isys)%c,isys,dovac,ucini,ucend)
    where (dovac) s = 0.5d0 * (sys(isys)%c%vacbot + sys(isys)%c%vactop) - 1d0

  end function display_cell_window

  !> Whether the Wigner-Seitz cell object ws draws a cell at the
  !> lattice point with fractional coordinates x.
  module function wscell_isdrawn(ws,x) result(ok)
    type(rep_wscell), intent(in) :: ws
    real*8, intent(in) :: x(3)
    logical :: ok

    ok = point_in_list(ws%pts,x)

  end function wscell_isdrawn

  !> Whether the point x (fractional) is one of the points in pts (3 x
  !> n; none if not allocated).
  module function point_in_list(pts,x) result(ok)
    real*8, allocatable, intent(in) :: pts(:,:)
    real*8, intent(in) :: x(3)
    logical :: ok

    real*8, parameter :: eps = 1d-5
    integer :: i

    ok = .false.
    if (.not.allocated(pts)) return
    do i = 1, size(pts,2)
       if (all(abs(pts(:,i) - x) < eps)) then
          ok = .true.
          return
       end if
    end do

  end function point_in_list

  !> The Wigner-Seitz cell of system isys around the origin lattice
  !> point: the lattice of the unit cell (lattice = replat_cell, the
  !> cell calculated by critic2 with the crystal structure) or the
  !> lattice of the cell and its centering vectors (replat_primitive).
  !> Returns the number of faces (nf) and vertices (nv), the number of
  !> vertices of each face (nside) with their indices in cyclic order
  !> (iside), and the vertices (xv, cartesian bohr). nf = 0 if there
  !> is no cell (molecules, or qhull failed). With recip, the cell of
  !> the reciprocal lattice instead: the reciprocal of the lattice of
  !> the unit cell (replat_cell), or the reciprocal of the primitive
  !> lattice, whose cell is the first Brillouin zone (replat_primitive),
  !> with the vertices in the frame of the reciprocal-space scene
  !> (recip_scale times the reciprocal cartesian coordinates, bohr^-1).
  module subroutine wscell_geometry(isys,lattice,nf,nv,nside,iside,xv,recip)
    use systems, only: sys
    use tools, only: wscell, primitive_lattice
    use tools_math, only: matinv
    integer, intent(in) :: isys
    integer, intent(in) :: lattice
    integer, intent(out) :: nf, nv
    integer, allocatable, intent(inout) :: nside(:), iside(:,:)
    real*8, allocatable, intent(inout) :: xv(:,:)
    logical, intent(in), optional :: recip

    real*8 :: b(3,3)
    logical :: okp, lrec, lprim
    character(len=:), allocatable :: errmsg

    nf = 0
    nv = 0
    lrec = .false.
    if (present(recip)) lrec = recip
    associate(c => sys(isys)%c)
      if (c%ismolecule) return
      lprim = (lattice == replat_primitive .and. c%ncv > 1)
      if (lprim .or. lrec) then
         ! the basis: of the primitive lattice (no cell if none is found)
         ! or of the cell; reciprocal: its reciprocal, in the frame of the
         ! reciprocal-space scene
         if (lprim) then
            call primitive_lattice(c%m_x2c,c%ncv,c%cen,b,okp)
            if (.not.okp) return
         else
            b = c%m_x2c
         end if
         if (lrec) then
            call matinv(b,3)
            b = recip_scale(c) * transpose(b)
         end if
         call wscell(b,.true.,nf=nf,nv=nv,iside=iside,nside=nside,x=xv,errmsg=errmsg)
         if (len_trim(errmsg) > 0) then
            nf = 0
            nv = 0
            return
         end if
         xv = matmul(b,xv(:,1:nv))
      else
         ! the cell calculated with the crystal structure
         if (c%ws_nf <= 0 .or. .not.allocated(c%ws_x)) return
         nf = c%ws_nf
         nv = c%ws_nv
         nside = c%ws_nside
         iside = c%ws_iside
         xv = matmul(c%m_x2c,c%ws_x(:,1:nv))
      end if
    end associate

  end subroutine wscell_geometry

  !> The reciprocal lattice points of system isys with |h|,|k|,|l| <=
  !> n, in the reciprocal basis of the unit cell (a*, b*, c*, without
  !> 2*pi): all of them (lattice = replat_cell), or only those of the
  !> reciprocal of the primitive lattice, with h*t integer for every
  !> centering vector t (replat_primitive; the others are the
  !> reflections a centered cell extinguishes). Returns np points in
  !> ipt(:,1:np): h, k, l (1:3) and 1 (4, so the point identifies itself
  !> in the pick as a lattice point does). Molecules have none.
  module subroutine recip_points(isys,lattice,n,np,ipt)
    use systems, only: sys
    integer, intent(in) :: isys
    integer, intent(in) :: lattice
    integer, intent(in) :: n
    integer, intent(out) :: np
    integer, allocatable, intent(inout) :: ipt(:,:)

    real*8, parameter :: eps = 1d-5
    integer :: i, j, k, l, nn
    real*8 :: x

    np = 0
    if (allocated(ipt)) deallocate(ipt)
    nn = max(n,0)
    allocate(ipt(4,(2*nn+1)**3))
    associate(c => sys(isys)%c)
      if (c%ismolecule) return
      do i = -nn, nn
         do j = -nn, nn
            loop: do k = -nn, nn
               if (lattice == replat_primitive) then
                  do l = 2, c%ncv
                     x = i * c%cen(1,l) + j * c%cen(2,l) + k * c%cen(3,l)
                     if (abs(x - nint(x)) > eps) cycle loop
                  end do
               end if
               np = np + 1
               ipt(:,np) = (/i,j,k,1/)
            end do loop
         end do
      end do
    end associate
    call origin_first(np,ipt)

  end subroutine recip_points

  !> The scale of the reciprocal-space scene of crystal c: positions
  !> in the scene are this times the reciprocal cartesian coordinates
  !> (bohr^-1, without 2*pi), so the reciprocal cell of a cubic crystal
  !> is drawn as large as its unit cell, and the camera and drawing
  !> sizes made for structures work. It never shows in the interface,
  !> which gives reciprocal coordinates in hkl and in 1/Å.
  module function recip_scale(c) result(s)
    type(crystal), intent(in) :: c
    real*8 :: s

    s = max(c%omega,1d-10)**(2d0/3d0)

  end function recip_scale

  !> Whether the objects of kind itype belong to reciprocal space.
  module function reptype_is_recip(itype) result(ok)
    integer, intent(in) :: itype
    logical :: ok

    ok = (itype == reptype_bz .or. itype == reptype_reclat .or. itype == reptype_reccell .or.&
       itype == reptype_recaxes .or. itype == reptype_skpoints .or. itype == reptype_kpath)

  end function reptype_is_recip

  !> The label of a special k-point in HPKOT notation (GAMMA, X_1,
  !> SIGMA_0) written with the Greek letter and subscript digits (Γ,
  !> X₁, Σ₀), in UTF-8.
  module function hpkot_label(lbl) result(str)
    character*(*), intent(in) :: lbl
    character(len=:), allocatable :: str

    ! the subscript digits, three bytes each in UTF-8 (U+2080 to U+2089)
    character(len=*), parameter :: subdigits = "₀₁₂₃₄₅₆₇₈₉"

    integer :: i, iu, id

    ! the Greek letters
    str = trim(lbl)
    iu = index(str,"_")
    if (iu > 0) then
       str = str(1:iu-1)
    end if
    select case (str)
    case ("GAMMA")
       str = "Γ"
    case ("DELTA")
       str = "Δ"
    case ("LAMBDA")
       str = "Λ"
    case ("SIGMA")
       str = "Σ"
    end select

    ! the subscript
    if (iu > 0) then
       do i = iu+1, len_trim(lbl)
          id = index("0123456789",lbl(i:i))
          if (id > 0) then
             str = str // subdigits(3*id-2:3*id)
          else
             str = str // lbl(i:i)
          end if
       end do
    end if

  end function hpkot_label

  !> Which special k-points of a system are shown by an object: those
  !> whose HPKOT label (lbl) is not in its hide list (shown). If
  !> shownimg is present, also which of the symmetry-equivalent images
  !> (xkeq, images of the points ieq) are: an image is hidden when any
  !> point of its orbit is (the points xk at the same position as an
  !> image belong to its orbit).
  module subroutine skpoints_shown(hide,lbl,xk,xkeq,ieq,shown,shownimg)
    character(len=8), allocatable, intent(in) :: hide(:)
    character(len=8), intent(in) :: lbl(:)
    real*8, intent(in) :: xk(:,:)
    real*8, intent(in) :: xkeq(:,:)
    integer, intent(in) :: ieq(:)
    logical, allocatable, intent(inout) :: shown(:)
    logical, allocatable, intent(inout), optional :: shownimg(:)

    real*8, parameter :: eps = 1d-6

    integer :: i, j, n
    integer, allocatable :: irep(:)

    n = size(lbl,1)
    if (allocated(shown)) deallocate(shown)
    allocate(shown(n))
    do j = 1, n
       shown(j) = .true.
       if (allocated(hide)) shown(j) = .not.any(hide == lbl(j))
    end do
    if (.not.present(shownimg)) return

    ! the orbit of each point: that of the image at its position
    allocate(irep(n))
    irep = 0
    do j = 1, n
       do i = 1, size(ieq,1)
          if (all(abs(xkeq(:,i) - xk(:,j)) < eps)) then
             irep(j) = ieq(i)
             exit
          end if
       end do
    end do

    ! an image is shown if no point of its orbit is hidden
    if (allocated(shownimg)) deallocate(shownimg)
    allocate(shownimg(size(ieq,1)))
    do i = 1, size(ieq,1)
       shownimg(i) = .not.any(.not.shown .and. irep == ieq(i))
    end do

  end subroutine skpoints_shown

  !> Replace the points of the k-path kp with the band path suggested
  !> for system isys (sysc%skp%ipath, HPKOT): the end points of its
  !> segments, breaking where consecutive segments do not join. No
  !> points if the system has no special k-points.
  module subroutine kpath_seed(kp,isys)
    use systems, only: sysc
    type(rep_kpath), intent(inout) :: kp
    integer, intent(in) :: isys

    integer :: i, nseg

    kp%npt = 0
    kp%isel = 0
    if (allocated(kp%pt)) deallocate(kp%pt)
    call sysc(isys)%update_skpoints()
    associate(skp => sysc(isys)%skp)
      if (.not.allocated(skp%lbl) .or. .not.allocated(skp%ipath)) return
      nseg = size(skp%ipath,2)
      allocate(kp%pt(2*nseg))
      do i = 1, nseg
         if (i == 1) then
            call add_point(skp%ipath(1,i),.false.)
         elseif (skp%ipath(1,i) /= skp%ipath(2,i-1)) then
            call add_point(skp%ipath(1,i),.true.)
         end if
         call add_point(skp%ipath(2,i),.false.)
      end do
    end associate

  contains
    subroutine add_point(j,break)
      integer, intent(in) :: j
      logical, intent(in) :: break

      kp%npt = kp%npt + 1
      kp%pt(kp%npt)%lbl = sysc(isys)%skp%lbl(j)
      kp%pt(kp%npt)%x = sysc(isys)%skp%xk(:,j)
      kp%pt(kp%npt)%break = break

    end subroutine add_point
  end subroutine kpath_seed

  !> Insert point pt in the k-path kp at position ipos (1 to npt+1)
  !> and select it.
  module subroutine kpath_insert(kp,pt,ipos)
    type(rep_kpath), intent(inout) :: kp
    type(kpath_point), intent(in) :: pt
    integer, intent(in) :: ipos

    integer :: i
    type(kpath_point), allocatable :: aux(:)

    i = max(1,min(ipos,kp%npt+1))
    allocate(aux(kp%npt+1))
    if (i > 1) aux(1:i-1) = kp%pt(1:i-1)
    aux(i) = pt
    if (i <= kp%npt) aux(i+1:kp%npt+1) = kp%pt(i:kp%npt)
    call move_alloc(aux,kp%pt)
    kp%npt = kp%npt + 1
    kp%isel = i
    kp%pt(1)%break = .false.

  end subroutine kpath_insert

  !> Remove point idel from the k-path kp. The selection stays on the
  !> point it was on, or is cleared if that was the one removed.
  module subroutine kpath_delete(kp,idel)
    type(rep_kpath), intent(inout) :: kp
    integer, intent(in) :: idel

    if (idel < 1 .or. idel > kp%npt) return
    kp%pt(idel:kp%npt-1) = kp%pt(idel+1:kp%npt)
    kp%npt = kp%npt - 1
    if (kp%isel == idel) then
       kp%isel = 0
    elseif (kp%isel > idel) then
       kp%isel = kp%isel - 1
    end if
    if (kp%npt > 0) kp%pt(1)%break = .false.

  end subroutine kpath_delete

  !> Exchange points i and j of the k-path kp (the selection follows
  !> its point).
  module subroutine kpath_move(kp,i,j)
    type(rep_kpath), intent(inout) :: kp
    integer, intent(in) :: i, j

    type(kpath_point) :: pt

    if (i < 1 .or. i > kp%npt .or. j < 1 .or. j > kp%npt) return
    pt = kp%pt(i)
    kp%pt(i) = kp%pt(j)
    kp%pt(j) = pt
    if (kp%isel == i) then
       kp%isel = j
    elseif (kp%isel == j) then
       kp%isel = i
    end if
    kp%pt(1)%break = .false.

  end subroutine kpath_move

  !> Write the k-path kp of system isys to logical unit lu in its
  !> export format (kp%fmt): a text table of labels and reciprocal
  !> crystallographic coordinates, a Quantum ESPRESSO K_POINTS
  !> crystal_b card (kp%nseg points per segment, 0 across a break), or
  !> a VASP KPOINTS file in line mode (kp%nseg points per segment).
  module subroutine kpath_write(kp,isys,lu)
    use systems, only: sysc
    use tools_io, only: string, ioj_left
    type(rep_kpath), intent(in) :: kp
    integer, intent(in) :: isys
    integer, intent(in) :: lu

    integer :: i, j, nw
    character(len=:), allocatable :: lbl

    select case (kp%fmt)
    case (kpath_fmt_qe)
       write (lu,'("K_POINTS crystal_b")')
       write (lu,'(A)') string(kp%npt)
       do i = 1, kp%npt
          ! the number of points to the next one; 0 marks a jump (a
          ! break, or the end of the path)
          nw = kp%nseg
          if (i == kp%npt) then
             nw = 0
          elseif (kp%pt(i+1)%break) then
             nw = 0
          end if
          write (lu,'(2X,3(A," "),A,"  ! ",A)') (string(kp%pt(i)%x(j),'f',decimal=10),j=1,3),&
             string(nw), trim(kp%pt(i)%lbl)
       end do
    case (kpath_fmt_vasp)
       write (lu,'("k-path (critic2): ",A)') trim(sysc(isys)%seed%name)
       write (lu,'(A)') string(kp%nseg)
       write (lu,'("Line-mode")')
       write (lu,'("Reciprocal")')
       do i = 2, kp%npt
          if (kp%pt(i)%break) cycle
          write (lu,'(3(A," "),"  ",A)') (string(kp%pt(i-1)%x(j),'f',decimal=10),j=1,3),trim(kp%pt(i-1)%lbl)
          write (lu,'(3(A," "),"  ",A)') (string(kp%pt(i)%x(j),'f',decimal=10),j=1,3),trim(kp%pt(i)%lbl)
          write (lu,*)
       end do
    case default
       write (lu,'("# k-path written by critic2")')
       write (lu,'("# System: ",A)') trim(sysc(isys)%seed%name)
       write (lu,'("# Coordinates in the reciprocal basis of the crystal (no 2*pi); a blank line is a break")')
       write (lu,'("# label         k1              k2              k3")')
       do i = 1, kp%npt
          if (i > 1 .and. kp%pt(i)%break) write (lu,*)
          lbl = trim(kp%pt(i)%lbl)
          if (len(lbl) == 0) lbl = "-"
          write (lu,'(2X,A,3(" ",A))') string(lbl,length=12,justify=ioj_left),&
             (string(kp%pt(i)%x(j),'f',length=15,decimal=10,justify=3),j=1,3)
       end do
    end select

  end subroutine kpath_write

  !> The row of the label style of the labels object r that holds cell
  !> atom iat: its species, non-equivalent atom, cell atom, or molecule,
  !> depending on the label type.
  module function labels_row(r,iat) result(idl)
    use systems, only: sys
    type(representation), intent(in) :: r
    integer, intent(in) :: iat
    integer :: idl

    select case(r%labels%type)
    case (0,5,6)
       idl = sys(r%id)%c%atcel(iat)%is
    case (2,3,labeltype_atprop)
       idl = iat
    case (1,4,8)
       idl = sys(r%id)%c%atcel(iat)%idx
    case (7)
       idl = sys(r%id)%c%idatcelmol(1,iat)
    case default
       idl = 0
    end select

  end function labels_row

  !> Whether field k of system isys has critical points other than
  !> the nuclei (from AUTO or a checkpoint file). If withpaths, also
  !> the bond paths of its bond critical points.
  module function field_has_cps(isys,k,withpaths) result(ok)
    use systems, only: sys, sys_ready, ok_system
    integer, intent(in) :: isys, k
    logical, intent(in), optional :: withpaths
    logical :: ok

    ok = ok_system(isys,sys_ready)
    if (ok) ok = sys(isys)%goodfield(k)
    if (ok) ok = (sys(isys)%f(k)%ncp > sys(isys)%c%nneq)
    if (ok .and. present(withpaths)) then
       if (withpaths) then
          ok = allocated(sys(isys)%f(k)%cpgp)
          if (ok) ok = any(sys(isys)%f(k)%cpgp%n > 1)
       end if
    end if

  end function field_has_cps

  !> The Wyckoff letter of each symmetry-unique non-nuclear CP of
  !> field ifield of system isys (wyc(i) for CP nneq+i), from its cell
  !> copies ("?" if spglib cannot tell). Not allocated for molecules
  !> or a field without non-nuclear CPs.
  module subroutine cp_wyckoff(isys,ifield,wyc)
    use systems, only: sys
    integer, intent(in) :: isys, ifield
    character*1, allocatable, intent(out) :: wyc(:)

    integer :: j, nx
    character*1, allocatable :: wcel(:)

    associate(c => sys(isys)%c, f => sys(isys)%f(ifield))
      if (c%ismolecule .or. f%ncp <= c%nneq) return
      ! one letter per cell CP, then per symmetry-unique CP
      nx = f%ncpcel - c%ncel
      allocate(wcel(nx),wyc(f%ncp-c%nneq))
      call c%wyckoff_sites(nx,reshape((/(f%cpcel(c%ncel+j)%x,j=1,nx)/),(/3,nx/)),&
         (/(f%cpcel(c%ncel+j)%idx - c%nneq,j=1,nx)/),wcel)
      wyc = "?"
      do j = 1, nx
         wyc(f%cpcel(c%ncel+j)%idx - c%nneq) = wcel(j)
      end do
    end associate

  end subroutine cp_wyckoff

  !> The field of system isys whose critical points are drawn by
  !> default: the reference field if it has CPs other than the nuclei,
  !> otherwise the first field that does, or -1 if none has them. If
  !> withpaths, the CPs must come with their bond paths.
  module function cps_field(isys,withpaths) result(ifield)
    use systems, only: sys, sys_ready, ok_system
    integer, intent(in) :: isys
    logical, intent(in), optional :: withpaths
    integer :: ifield

    integer :: k

    ifield = -1
    if (.not.ok_system(isys,sys_ready)) return
    if (field_has_cps(isys,sys(isys)%iref,withpaths)) then
       ifield = sys(isys)%iref
       return
    end if
    do k = 0, sys(isys)%nf
       if (field_has_cps(isys,k,withpaths)) then
          ifield = k
          return
       end if
    end do

  end function cps_field

  !> The field of system isys whose critical points a new object (CPs,
  !> labels, or gradient paths, withpaths) shows, and the fallback when
  !> its field is gone: the default of cps_field, else the reference
  !> field.
  module function cps_field_default(isys,withpaths) result(ifield)
    use systems, only: sys
    integer, intent(in) :: isys
    logical, intent(in), optional :: withpaths
    integer :: ifield

    ifield = cps_field(isys,withpaths)
    if (ifield < 0) ifield = max(sys(isys)%iref,0)

  end function cps_field_default

  !> The origin of the axes placed in the scene of crystal c, in
  !> cartesian bohr (the molecular frame of a molecule, before the
  !> molx0 shift of the scene), from its coordinates (ax%coordtype: 0
  !> crystallographic, Å for a molecule; 1 cartesian Å; 2 cartesian bohr).
  module function rep_axes_origin_cart(ax,c) result(x)
    class(rep_axes), intent(in) :: ax
    type(crystal), intent(in) :: c
    real*8 :: x(3)

    if (ax%coordtype == 2) then
       x = ax%origin
    elseif (ax%coordtype == 0 .and. .not.c%ismolecule) then
       x = c%x2c(ax%origin)
    else
       x = ax%origin / bohrtoa
    end if

  end function rep_axes_origin_cart

  !> Set the origin of the axes (in its coordinates, ax%coordtype) to
  !> the cartesian point x (bohr); the inverse of origin_cart.
  module subroutine rep_axes_set_origin_cart(ax,c,x)
    class(rep_axes), intent(inout) :: ax
    type(crystal), intent(in) :: c
    real*8, intent(in) :: x(3)

    if (ax%coordtype == 2) then
       ax%origin = x
    elseif (ax%coordtype == 0 .and. .not.c%ismolecule) then
       ax%origin = c%c2x(x)
    else
       ax%origin = x * bohrtoa
    end if

  end subroutine rep_axes_set_origin_cart

  !> The unit vectors along the axes (columns, cartesian) in crystal c:
  !> the cell axes for the crystallographic axes of a crystal, the
  !> cartesian axes otherwise.
  module function rep_axes_dirs(ax,c) result(u)
    class(rep_axes), intent(in) :: ax
    type(crystal), intent(in) :: c
    real*8 :: u(3,3)

    integer :: k

    u = 0d0
    do k = 1, 3
       if (ax%kind == 1 .and. .not.c%ismolecule) then
          u(:,k) = c%m_x2c(:,k) / norm2(c%m_x2c(:,k))
       elseif (ax%kind == 2 .and. .not.c%ismolecule) then
          ! reciprocal: a*, b*, c*
          u(:,k) = c%m_rx2rc(:,k) / norm2(c%m_rx2rc(:,k))
       else
          u(k,k) = 1d0
       end if
    end do

  end function rep_axes_dirs

  !> Set the per-item style of a measurement to the defaults for its
  !> kind (n = 2 distance, 3 angle, 4 dihedral).
  module subroutine measurement_item_set_defaults(it,n)
    class(measurement_item), intent(inout) :: it
    integer, intent(in) :: n

    it%rad = measure_rad_def
    it%sectorrad = measure_sectorrad_def
    it%sectoralpha = measure_sectoralpha_def
    it%planealpha = measure_planealpha_def
    it%planeext = measure_planeext_def
    it%textscale = measure_textscale_def
    it%dashed = .false.
    it%dashlen = measure_dashlen_def
    it%orient = .true.
    it%scalesystem = .true.
    it%offset = 0d0
    if (n == 2) then
       it%rgb = measure_rgb_dist_def
       it%ndec = measure_ndeclen_def
    elseif (n == 3) then
       it%rgb = measure_rgb_ang_def
       it%ndec = measure_ndecang_def
    else
       it%rgb = measure_rgb_dih_def
       it%ndec = measure_ndecang_def
    end if

  end subroutine measurement_item_set_defaults

  !> Set anchor k of the measurement to idx (an atom or a critical
  !> point of system isys, see anchor_xfrac), with its identity stamp.
  module subroutine measurement_item_set_anchor(it,k,isys,idx)
    use systems, only: anchor_stamp
    class(measurement_item), intent(inout) :: it
    integer, intent(in) :: k, isys
    integer(c_int), intent(in) :: idx(4)

    it%idx(:,k) = idx
    it%stamp(k) = anchor_stamp(isys,idx)

  end subroutine measurement_item_set_anchor

  !> Whether the measurement is the one made of the n anchors aidx(:,1:n)
  !> (the same anchors, in the same or the reversed order; the vertex of
  !> an angle stays in the middle).
  module function measurement_item_matches(it,aidx,n) result(match)
    class(measurement_item), intent(in) :: it
    integer, intent(in) :: aidx(4,4)
    integer, intent(in) :: n
    logical :: match

    match = .false.
    if (it%n /= n) return
    if (n == 2) then
       match = (same(it%idx(:,1),aidx(:,1)) .and. same(it%idx(:,2),aidx(:,2))) .or. &
               (same(it%idx(:,1),aidx(:,2)) .and. same(it%idx(:,2),aidx(:,1)))
    elseif (n == 3) then
       match = same(it%idx(:,2),aidx(:,2)) .and. ( &
          (same(it%idx(:,1),aidx(:,1)) .and. same(it%idx(:,3),aidx(:,3))) .or. &
          (same(it%idx(:,1),aidx(:,3)) .and. same(it%idx(:,3),aidx(:,1))) )
    else
       match = (same(it%idx(:,1),aidx(:,1)) .and. same(it%idx(:,2),aidx(:,2)) .and. &
                same(it%idx(:,3),aidx(:,3)) .and. same(it%idx(:,4),aidx(:,4))) .or. &
               (same(it%idx(:,1),aidx(:,4)) .and. same(it%idx(:,2),aidx(:,3)) .and. &
                same(it%idx(:,3),aidx(:,2)) .and. same(it%idx(:,4),aidx(:,1)))
    end if

  contains
    logical function same(a,b)
      integer(c_int), intent(in) :: a(4)
      integer, intent(in) :: b(4)
      same = all(int(a) == b)
    end function same
  end function measurement_item_matches

  !> Append to p the measurement made of the n anchors aidx(:,1:n)
  !> (atoms or critical points of system isys), with the default style
  !> of its kind, and select it.
  module subroutine measure_append(p,isys,aidx,n)
    type(rep_measure), intent(inout) :: p
    integer, intent(in) :: isys
    integer, intent(in) :: aidx(4,4)
    integer, intent(in) :: n

    type(measurement_item), allocatable :: aux(:)
    integer :: k

    allocate(aux(p%nitem+1))
    if (p%nitem > 0) aux(1:p%nitem) = p%item(1:p%nitem)
    call move_alloc(aux,p%item)
    p%nitem = p%nitem + 1
    associate (it => p%item(p%nitem))
      it = measurement_item()
      it%n = n
      do k = 1, n
         call it%set_anchor(k,isys,aidx(:,k))
      end do
      call it%set_defaults(n)
    end associate
    p%isel = p%nitem

  end subroutine measure_append

  !> The measurement of p made of the n anchors aidx(:,1:n) (see the
  !> matches method), other than item iskip; 0 if there is none.
  module function measure_find(p,aidx,n,iskip) result(k)
    type(rep_measure), intent(in) :: p
    integer, intent(in) :: aidx(4,4)
    integer, intent(in) :: n
    integer, intent(in), optional :: iskip
    integer :: k

    do k = 1, p%nitem
       if (present(iskip)) then
          if (k == iskip) cycle
       end if
       if (p%item(k)%matches(aidx,n)) return
    end do
    k = 0

  end function measure_find

  !> Remove measurement idel from p. The selection stays on the item it
  !> was on, or is cleared if that was the one removed.
  module subroutine measure_delete(p,idel)
    type(rep_measure), intent(inout) :: p
    integer, intent(in) :: idel

    integer :: i

    if (idel < 1 .or. idel > p%nitem) return
    do i = idel, p%nitem-1
       p%item(i) = p%item(i+1)
    end do
    p%nitem = p%nitem - 1
    if (p%isel == idel) then
       p%isel = 0
    elseif (p%isel > idel) then
       p%isel = p%isel - 1
    end if

  end subroutine measure_delete

  !> Fractional coordinates xf(:,1:n) of the anchors of the measurement
  !> in system isys. Returns .false. if the item is stale (an anchor
  !> names no atom or CP, or its stamp no longer matches).
  module function measurement_item_anchors_xfrac(it,isys,xf) result(ok)
    use systems, only: anchor_xfrac
    class(measurement_item), intent(in) :: it
    integer, intent(in) :: isys
    real*8, intent(out) :: xf(3,4)
    logical :: ok

    integer :: k

    xf = 0d0
    ok = .false.
    do k = 1, it%n
       ok = anchor_xfrac(isys,it%idx(:,k),xf(:,k),it%stamp(k))
       if (.not.ok) return
    end do

  end function measurement_item_anchors_xfrac

  !> Copy the style fields of src into dst: color, segment radius,
  !> label size/decimals/scaling/offset, plus the fields both kinds
  !> have (line style and label orientation for distances, the sector
  !> for angles and dihedrals, the planes for dihedrals). The identity
  !> fields (shown/n/idx) are left untouched. Used by the Apply to
  !> Type/Apply to All buttons.
  module subroutine measurement_item_copy_style(dst,src)
    class(measurement_item), intent(inout) :: dst
    type(measurement_item), intent(in) :: src

    dst%rgb = src%rgb
    dst%rad = src%rad
    dst%textscale = src%textscale
    dst%ndec = src%ndec
    dst%scalesystem = src%scalesystem
    dst%offset = src%offset
    if (src%n == 2 .and. dst%n == 2) then
       dst%dashed = src%dashed
       dst%dashlen = src%dashlen
       dst%orient = src%orient
    end if
    if (src%n >= 3 .and. dst%n >= 3) then
       dst%sectorrad = src%sectorrad
       dst%sectoralpha = src%sectoralpha
    end if
    if (src%n == 4 .and. dst%n == 4) then
       dst%planealpha = src%planealpha
       dst%planeext = src%planeext
    end if

  end subroutine measurement_item_copy_style

  !> Terminate a representation
  module subroutine representation_end(r)
    class(representation), intent(inout) :: r

    r%isinit = .false.
    r%shown = .false.
    r%type = reptype_none
    r%flavor = repflavor_unknown
    r%id = 0
    r%iord = 0
    r%uid = 0
    r%owner = 0
    r%itag = 0
    r%armed = .false.
    r%preview = .false.
    r%name = ""
    r%disp = rep_display()
    r%text%ntext = 0
    if (allocated(r%text%t)) deallocate(r%text%t)
    r%measure%nitem = 0
    if (allocated(r%measure%item)) deallocate(r%measure%item)
    r%shapes%nshape = 0
    if (allocated(r%shapes%shape)) deallocate(r%shapes%shape)
    r%planar%nshape = 0
    r%planar%isel = 0
    if (allocated(r%planar%shape)) deallocate(r%planar%shape)
    r%iso = rep_isosurface()
    r%cps = rep_cps()
    r%gpaths = rep_gpaths()
    r%legend = rep_legend()
    r%scalebar = rep_scalebar()
    r%colorbar = rep_colorbar()
    r%slice = rep_slice()
    r%ws = rep_wscell()
    r%lv = rep_latvec()
    r%guest = rep_guest()
    r%surf = rep_surface()

    call r%atoms%style%end()
    call r%bonds%style%end()
    call r%labels%style%end()
    call r%mols%style%end()
    call r%poly%style%end()
    call r%symelem%style%end()

  end subroutine representation_end

  !> The colormap and the range that suit values between vmin and
  !> vmax, for the ones that are automatic (icmap_auto, maprange_auto):
  !> values of one sign get the sequential map over their own range,
  !> values that change sign the diverging map over a range symmetric
  !> about zero, so the neutral middle sits at zero.
  module subroutine colormap_auto(vmin,vmax,icmap,icmap_auto,maprange,maprange_auto)
    real*8, intent(in) :: vmin, vmax
    integer, intent(inout) :: icmap
    logical, intent(in) :: icmap_auto
    real*8, intent(inout) :: maprange(2)
    logical, intent(in) :: maprange_auto

    logical :: bothsigns

    bothsigns = (vmin < 0d0 .and. vmax > 0d0)
    if (icmap_auto) then
       if (bothsigns) then
          icmap = iso_cmap_div
       else
          icmap = iso_cmap_seq
       end if
    end if
    if (maprange_auto) then
       if (bothsigns) then
          maprange(2) = max(abs(vmin),abs(vmax))
          maprange(1) = -maprange(2)
       else
          maprange = (/vmin,vmax/)
       end if
    end if

  end subroutine colormap_auto

  !> The colors rgb(3,n) of the n values val through colormap icmap
  !> over the range maprange; the ones of the two that are automatic
  !> (icmap_auto, maprange_auto) are set first to those that suit the
  !> values (colormap_auto). A value that is not there (ok false) is
  !> not counted and has the color iso_rgb_invalid.
  module subroutine colormap_colors(val,ok,icmap,icmap_auto,maprange,maprange_auto,rgb)
    real*8, intent(in) :: val(:)
    logical, intent(in) :: ok(:)
    integer, intent(inout) :: icmap
    logical, intent(in) :: icmap_auto
    real*8, intent(inout) :: maprange(2)
    logical, intent(in) :: maprange_auto
    real(c_float), intent(out) :: rgb(:,:)

    integer :: j
    real*8 :: vmin, vmax, lo, hi
    real(c_float) :: lut(3,iso_nlut)

    vmin = 0d0
    vmax = 0d0
    if (any(ok)) then
       vmin = minval(val,mask=ok)
       vmax = maxval(val,mask=ok)
    end if
    call colormap_auto(vmin,vmax,icmap,icmap_auto,maprange,maprange_auto)
    call iw_colormap_lut(icmap,lut)
    lo = min(maprange(1),maprange(2))
    hi = max(maprange(1),maprange(2))
    do j = 1, size(val)
       if (ok(j)) then
          rgb(:,j) = colormap_rgb(lut,lo,hi,val(j))
       else
          rgb(:,j) = iso_rgb_invalid
       end if
    end do

  end subroutine colormap_colors

  !> The color of value v in the colormap table lut(3,:), which spans
  !> the values from lo to hi (values outside take the color of the
  !> end; a value that is not a number, iso_rgb_invalid).
  module function colormap_rgb(lut,lo,hi,v) result(rgb)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    real(c_float), intent(in) :: lut(:,:)
    real*8, intent(in) :: lo, hi, v
    real(c_float) :: rgb(3)

    real*8 :: t, x, d
    integer :: n

    n = size(lut,2)
    rgb = iso_rgb_invalid
    if (n < 1) return
    if (.not.ieee_is_finite(v)) return

    ! halves, and the ends before the division: no overflow with
    ! huge values or with a degenerate range (both ends together)
    x = 0.5d0 * v - 0.5d0 * lo
    d = 0.5d0 * hi - 0.5d0 * lo
    if (x <= 0d0) then
       t = 0d0
    elseif (x >= d) then
       t = 1d0
    else
       t = x / d
    end if
    rgb = lut(:,min(1+nint(t*(n-1)),n))

  end function colormap_rgb

  !> Update the representation styles to respond to changes in the the
  !> associated system.
  module subroutine update_styles(r)
    use systems, only: sys, sys_ready, ok_system, sysc
    use tools_io, only: uout, string
    class(representation), intent(inout) :: r

    logical :: doreset, isguest, atombased
    integer :: i
    character(len=:), allocatable :: errmsg
    type(gpaths_trace) :: t

    ! consistency checks
    if (.not.r%isinit .or. r%id == 0) return
    if (.not.ok_system(r%id,sys_ready)) return

    ! a guest object has the atom, molecule and bond styles of its
    ! system (the guest), which follow its geometry even if the object
    ! is transient; nothing to do if the guest is gone
    isguest = (r%type == reptype_guest)
    if (isguest .and. .not.r%guest_ok()) return
    atombased = reptype_is_atombased(r%type) .or. isguest

    ! atom colors and radii: the atom-based kinds, and the gradient
    ! paths (the atoms at the bond path ends)
    if (atombased .or. r%type == reptype_gpaths) then
       doreset = .not.r%atoms%style%isinit
       if (r%owner == 0 .or. isguest) then
          doreset = doreset .or. (r%atoms%style%rev /= sysc(r%id)%rev_geometry)
       else
          doreset = doreset .or. (r%atoms%style%ntype /= sysc(r%id)%attype_number(r%atoms%style%type))
       end if
       if (doreset) call r%atoms%style%reset(r)

       ! colors of an atomic property: if the colors were reset, or the
       ! results or the charges of the system changed
       if (r%atoms%color_type == atomcolor_atprop) then
          if (r%atoms%style%rev_atprop /= sysc(r%id)%atprop%rev) call r%atoms_atprop_colors()
       end if
    end if

    ! legend: one row per species, reset if the species changed
    if (r%type == reptype_legend) call legend_sync()

    if (atombased) then
       ! molecules: if the geometry or the bonds changed
       doreset = .not.r%mols%style%isinit
       doreset = doreset .or. (r%mols%style%rev /= sysc(r%id)%rev_rebond)
       if (doreset) call r%mols%style%reset(r)

       ! styles of a single kind
       if (r%type == reptype_bonds .or. isguest) then
          ! bonds: if the geometry changed, the neighbor stars again (the
          ! bonds shown by species stay, unless the species changed)
          doreset = .not.r%bonds%style%isinit
          if (.not.doreset .and. r%bonds%style%rev /= sysc(r%id)%rev_geometry) then
             doreset = .not.allocated(r%bonds%style%spcz)
             if (.not.doreset) doreset = (size(r%bonds%style%spcz,1) /= sys(r%id)%c%nspc)
             if (.not.doreset) doreset = any(r%bonds%style%spcz /= sys(r%id)%c%spc(1:sys(r%id)%c%nspc)%z)
             if (.not.doreset) call r%bonds%style%refresh_nstar(r)
          end if
          if (doreset) call r%bonds%style%reset(r)

          ! bonds: if the system has been rebonded and this representation tracks
          ! the bonds in the system (%use_sys_nstar), recalculate the bond style
          doreset = r%bonds%style%use_sys_nstar .and. (r%bonds%style%rev_nstar /= sysc(r%id)%rev_rebond)
          if (doreset) call r%bonds%style%copy_neighstars_from_system(r%id)
       elseif (r%type == reptype_labels) then
          ! the field whose critical points are labeled: if it is gone
          ! (or not set yet), the same default as a new CP object. Set
          ! first, so the resets below build the CP rows for it.
          if (.not.r%labels%fref%ok(sys(r%id))) then
             call r%labels%fref%set(sys(r%id),cps_field_default(r%id))
             r%labels%style%cpfield = -1
          end if

          ! labels: if the geometry changed
          doreset = .not.r%labels%style%isinit
          doreset = doreset .or. (r%labels%style%rev /= sysc(r%id)%rev_geometry)
          if (doreset) call r%labels%style%reset(r)

          ! labels of an atomic property: if the results or the charges
          ! of the system changed
          if (r%labels%type == labeltype_atprop) then
             if (r%labels%style%rev_atprop /= sysc(r%id)%atprop%rev) call r%labels%style%atprop_text(r)
          end if

          ! critical point labels: if the CP list may have changed or the
          ! field changed
          doreset = (sysc(r%id)%timelastchange_cplist > r%labels%style%timelastreset_cp)
          doreset = doreset .or. (r%labels%style%cpfield /= r%labels%fref%id)
          if (doreset) call r%labels%style%reset_cps(r)
       elseif (r%type == reptype_polyhedra) then
          ! coordination polyhedra
          if (r%owner == 0) then
             doreset = .not.r%poly%style%isinit
             doreset = doreset .or. (r%poly%style%rev /= sysc(r%id)%rev_geometry)
             if (doreset) call r%poly%style%reset(r)
          elseif (r%poly%style%isinit) then
             if (r%poly%style%ntype /= sysc(r%id)%attype_number(r%poly%style%type) .or.&
                size(r%poly%style%corner,1) /= sys(r%id)%c%nspc) &
                call r%poly%style%end()
          end if
       end if

    elseif (r%type == reptype_symelem) then
       ! symmetry elements: if the geometry changed (transient items are the
       ! producer's, as above)
       doreset = .not.r%symelem%style%isinit
       doreset = doreset .or. (r%symelem%style%rev /= sysc(r%id)%rev_geometry)
       if (doreset .and. r%owner == 0) call r%symelem%style%reset(r)

    elseif (r%type == reptype_isosurface) then
       ! isosurfaces: re-run the field policy (default isovalue and grid
       ! level) if the selected field is gone -- falling back to the
       ! reference field -- or the quantity policy if the native level
       ! is selected but no longer available (e.g. a different field
       ! loaded into the same slot). An expression only names its
       ! fields itself: the slot is rebound without touching the
       ! object, and the samples go stale through the key of the
       ! fields it uses. The cached mesh goes stale in
       ! add_draw_elements.
       if (.not.r%iso%fref%ok(sys(r%id))) then
          if (r%iso%isexpr) then
             call r%iso%fref%set(sys(r%id),sys(r%id)%iref)
          else
             call r%iso%set_field(r%id,sys(r%id)%iref)
          end if
       elseif (r%iso%ilevel == 0 .and. .not.r%iso%nativeok(r%id)) then
          call r%iso%set_quantity(r%id)
       end if

       ! the fields that color the surfaces: if gone, the field of the
       ! isosurface itself, as when a surface is first mapped (and the
       ! colormap and the range follow its values)
       do i = 1, r%iso%niso
          if (r%iso%slot(i)%mapref%id < 0) cycle
          if (r%iso%slot(i)%mapref%ok(sys(r%id))) cycle
          r%iso%slot(i)%mapref = r%iso%fref
          r%iso%slot(i)%icmap_auto = .true.
          r%iso%slot(i)%maprange_auto = .true.
          r%iso%slot(i)%imap_built = -1
       end do

    elseif (r%type == reptype_slice) then
       ! plane maps: if the field is gone, the reference field
       if (.not.r%slice%d%fref%ok(sys(r%id))) &
          call r%slice%d%fref%set(sys(r%id),sys(r%id)%iref)

    elseif (r%type == reptype_cps) then
       ! critical points: if the selected field is gone, fall back to
       ! the same default as a new object
       if (.not.r%cps%fref%ok(sys(r%id))) &
          call r%cps%fref%set(sys(r%id),cps_field_default(r%id))

    elseif (r%type == reptype_gpaths) then
       ! gradient paths: the same, preferring a field with bond paths
       if (.not.r%gpaths%fref%ok(sys(r%id))) then
          call r%gpaths%fref%set(sys(r%id),cps_field_default(r%id,withpaths=.true.))
          r%gpaths%pfield = -1
       end if

       ! per-path colors and radii: if the CP list may have changed or
       ! the field changed
       doreset = (r%gpaths%pfield /= r%gpaths%fref%id)
       doreset = doreset .or. (sysc(r%id)%timelastchange_cplist > r%gpaths%ptime)
       if (doreset) call r%gpaths%reset_paths(r%id)

       ! traced paths: dropped if the field, its CP list, or the geometry
       ! changed; those not traced yet (from a scene file or an undo) are
       ! traced now, but those seeded at a CP only once the field has
       ! critical points
       if (r%gpaths%traces_stale(r%id)) then
          write (uout,'("* Gradient paths of object ",A," removed: the field, its critical points,&
             & or the structure changed"/)') r%name
          call r%gpaths%drop_traces()
       end if
       i = 1
       do while (i <= r%gpaths%ntrace)
          if (.not.r%gpaths%trace(i)%traced) then
             if (.not.trace_ready(r%gpaths%trace(i))) then
                i = i + 1
                cycle
             end if
             t = r%gpaths%trace(i)
             call r%gpaths%run_trace(r%id,t,errmsg)
             if (len(errmsg) > 0) then
                write (uout,'("* Gradient paths ",A," of object ",A," removed: ",A/)') &
                   string(i), r%name, errmsg
                call r%gpaths%remove_trace(i)
                cycle
             end if
             r%gpaths%trace(i) = t
          end if
          i = i + 1
       end do
    end if

  contains

    !> Whether the seed of traced gradient path group t of this
    !> gradient paths object can be traced: a point, a nucleus, or a CP
    !> of a field that has critical points other than the nuclei.
    logical function trace_ready(t)
      type(gpaths_trace), intent(in) :: t

      trace_ready = (t%kind == gtrace_point)
      if (.not.trace_ready) trace_ready = field_has_cps(r%id,r%gpaths%fref%id)
      if (.not.trace_ready .and. t%kind == gtrace_sphere .and. sys(r%id)%goodfield(r%gpaths%fref%id)) &
         trace_ready = (sys(r%id)%f(r%gpaths%fref%id)%identify_cp(t%x,1d-4) > 0)

    end function trace_ready

    !> Rebuild the per-species rows of the legend if the species of the
    !> system changed (atomic numbers or names). A species that was
    !> already there keeps its row; a new one is shown, with the element
    !> symbol as text (the species name if not an element).
    subroutine legend_sync()
      use tools_io, only: nameguess
      use param, only: maxzat
      integer :: is, j, iz
      integer, allocatable :: spcz0(:)
      character(len=10), allocatable :: spcname0(:)
      logical, allocatable :: shown0(:)
      character(len=legend_label_len), allocatable :: label0(:)

      associate(c => sys(r%id)%c, lg => r%legend)
        ! the rows are allocated together, in this routine
        if (lg%nspc == c%nspc .and. allocated(lg%spcz)) then
           if (all(lg%spcz(1:c%nspc) == c%spc(1:c%nspc)%z) .and.&
              all(lg%spcname(1:c%nspc) == c%spc(1:c%nspc)%name)) return
        end if

        ! the old rows, to be matched to the new species
        if (allocated(lg%spcz)) then
           call move_alloc(lg%spcz,spcz0)
           call move_alloc(lg%spcname,spcname0)
           call move_alloc(lg%shown,shown0)
           call move_alloc(lg%label,label0)
        else
           allocate(spcz0(0),spcname0(0),shown0(0),label0(0))
        end if

        lg%nspc = c%nspc
        allocate(lg%spcz(c%nspc),lg%spcname(c%nspc),lg%shown(c%nspc),lg%label(c%nspc))
        do is = 1, c%nspc
           iz = c%spc(is)%z
           lg%spcz(is) = iz
           lg%spcname(is) = c%spc(is)%name
           lg%shown(is) = .true.
           if (iz >= 1 .and. iz <= maxzat) then
              lg%label(is) = nameguess(iz,.true.)
           else
              lg%label(is) = c%spc(is)%name
           end if
           do j = 1, size(spcz0,1)
              if (spcz0(j) == iz .and. spcname0(j) == lg%spcname(is)) then
                 lg%shown(is) = shown0(j)
                 lg%label(is) = label0(j)
                 exit
              end if
           end do
        end do
      end associate

    end subroutine legend_sync

  end subroutine update_styles

  !> True if r is a guest object and its guest system (the one in slot
  !> r%id, with unique identifier r%guest%sysuid) is still there and
  !> ready to be drawn.
  module function representation_guest_ok(r) result(ok)
    use systems, only: sys_ready, ok_system
    class(representation), intent(in) :: r
    logical :: ok

    ok = .false.
    if (.not.r%isinit .or. r%type /= reptype_guest) return
    if (r%guest%sysuid == 0) return
    ok = ok_system(r%id,sys_ready,uid=r%guest%sysuid)

  end function representation_guest_ok

  !> Make system isys the guest of guest object r, in its own
  !> coordinates (no placement, no pairs): its styles are made again
  !> for it at the next update, and its Display is the default one.
  !> Nothing is done if isys is not ready.
  module subroutine representation_guest_set_system(r,isys)
    use systems, only: sysc, sys_ready, ok_system
    class(representation), intent(inout) :: r
    integer, intent(in) :: isys

    if (r%type /= reptype_guest) return
    if (.not.ok_system(isys,sys_ready)) return
    r%id = isys
    r%guest%sysuid = sysc(isys)%uid
    call r%atoms%style%end()
    call r%bonds%style%end()
    call r%mols%style%end()
    call r%guest%disp%init(isys)
    r%guest%rot = eye
    r%guest%trans = 0d0
    if (allocated(r%guest%pairs)) deallocate(r%guest%pairs)
    r%guest%pairtol = 0d0
    r%guest%revh = -1
    r%guest%revg = -1
    if (allocated(r%guest%placed)) deallocate(r%guest%placed)

  end subroutine representation_guest_set_system

  !> Make surface object r draw region ireg of the results of the
  !> atomic properties of its system: it takes the position of the
  !> region, its name and its color (atprop_region_rgb). Nothing is
  !> done if the results do not have the region or are not those of
  !> the geometry of the system.
  module subroutine representation_surface_set_region(r,ireg)
    use systems, only: sysc, atprop_current, atprop_basin_name
    class(representation), intent(inout) :: r
    integer, intent(in) :: ireg

    if (r%type /= reptype_surface) return
    if (.not.atprop_current(r%id)) return
    associate(ar => sysc(r%id)%atprop%r)
      if (ireg < 1 .or. ireg > ar%nattr) return
      r%surf%set = .true.
      r%surf%x = ar%x(:,ireg)
      r%name = atprop_basin_name(r%id,ireg)
      r%surf%rgb = atprop_region_rgb(r%id,ireg)
    end associate

  end subroutine representation_surface_set_region

  !> The lowest and the highest of the values that color the surface
  !> of object r, a basin surface colored by a field or an
  !> expression, at the points of the surface it draws now. Returns
  !> false if it has none (it has a single color, or no surface in
  !> the results, or the field or the expression have no values).
  module function representation_surface_value_range(r,vmin,vmax) result(ok)
    use systems, only: atprop_region_at, atprop_region_mesh
    class(representation), intent(inout) :: r
    real*8, intent(out) :: vmin, vmax
    logical :: ok

    integer :: ireg
    real*8, allocatable :: xv(:,:), xn(:,:), val(:)
    integer, allocatable :: idx(:,:)
    logical, allocatable :: vok(:)
    character(len=:), allocatable :: errmsg

    ok = .false.
    vmin = 0d0
    vmax = 0d0
    if (r%type /= reptype_surface) return
    if (.not.r%surf%set) return
    ireg = atprop_region_at(r%id,r%surf%x)
    if (ireg == 0) return
    call atprop_region_mesh(r%id,ireg,xv,xn,idx,errmsg)
    if (len(errmsg) > 0) return
    call surface_map_values(r,ireg,xv,val,vok)
    if (.not.allocated(val)) return
    ok = any(vok)
    if (.not.ok) return
    vmin = minval(val,mask=vok)
    vmax = maxval(val,mask=vok)

  end function representation_surface_value_range

  !> The color of the objects that draw region ireg of the results of
  !> the atomic properties of system isys: that of its atom or, if
  !> the region is not an atom, a color of the isosurface palette.
  !> The default color of a surface if the results do not have the
  !> region.
  module function atprop_region_rgb(isys,ireg) result(rgb)
    use systems, only: sysc
    use gui_main, only: ColorElement
    integer, intent(in) :: isys, ireg
    real(c_float) :: rgb(3)

    rgb = surf_rgb_def
    associate(ar => sysc(isys)%atprop%r)
      if (.not.allocated(ar%iz)) return
      if (ireg < 1 .or. ireg > min(ar%nattr,size(ar%iz))) return
      if (ar%iz(ireg) > 0) then
         rgb = ColorElement(:,ar%iz(ireg))
      else
         rgb = iso_rgb_palette(:,mod(ireg-1,iso_npalette)+1)
      end if
    end associate

  end function atprop_region_rgb

  !> True if guest object r is drawn by the pairs of its atoms with
  !> those of host system ihost (see add_guest_elements): the two are
  !> crystals, and the pairs were made for the structures they have
  !> now (their geometry revisions, when known).
  module function representation_guest_paired(r,ihost) result(ok)
    use systems, only: sys, sysc, sys_ready, ok_system
    class(representation), intent(in) :: r
    integer, intent(in) :: ihost
    logical :: ok

    ok = r%guest_ok() .and. allocated(r%guest%pairs)
    if (ok) ok = ok_system(ihost,sys_ready)
    if (ok) ok = .not.sys(r%id)%c%ismolecule .and. .not.sys(ihost)%c%ismolecule
    if (ok) ok = (size(r%guest%pairs,1) == 4 .and. size(r%guest%pairs,2) == sys(ihost)%c%ncel)
    if (ok .and. r%guest%revh >= 0) ok = (r%guest%revh == sysc(ihost)%rev_geometry)
    if (ok .and. r%guest%revg >= 0) ok = (r%guest%revg == sysc(r%id)%rev_geometry)

  end function representation_guest_paired

  !> Add the atoms and the bonds of the guest object r to the draw
  !> lists obj of a scene of system ihost (the host). They are built
  !> as the atoms and the bonds of any other object, with the styles
  !> of the object and the Display of the guest (r%guest%disp), then
  !> placed in the host (r%guest%rot and trans), given the look of the
  !> guest (mixed color, opacity of the atoms, radii scales) and added
  !> to the lists as elements that cannot be picked and do not move in
  !> the animations. The bonds stay opaque: the scene draws all the
  !> cylinders in one pass that writes depth, so a translucent one
  !> would cut out the translucent atoms behind it. Nothing is added
  !> if the guest system is gone. The styles are up to date
  !> (update_styles).
  !>
  !> If the two systems are crystals and the object has the pairs of
  !> atoms of host and guest (r%guest%pairs), the guest is drawn where
  !> the host is shown instead of in the cells of its own Display: the
  !> atoms of the guest are the ones paired with the atoms of the host
  !> that the Display of the host (disph) shows, image by image, and
  !> its bonds are those between them. The pairs give the atom of the
  !> guest for each atom of the cell of the host; the placement, which
  !> has to take the lattice of the guest onto that of the host
  !> (whichever the cells the two are given in), gives it for the
  !> other cells.
  module subroutine add_guest_elements(r,ihost,disph,obj)
    use systems, only: sys, sysc, sys_ready, ok_system
    use tools_math, only: matinv
    class(representation), intent(inout) :: r
    integer, intent(in) :: ihost
    type(scene_display), intent(in) :: disph
    type(scene_objects), intent(inout) :: obj

    integer :: i, j, ier, ih, jg, nw, lv(3), lmin(3), lmax(3), nn(3,3)
    integer :: icount(0:repflavor_NUM)
    real(c_float) :: rot(3,3), tr(3), mix, rgb(3)
    real*8 :: x0g(3), x0h(3), trd(3), roti(3,3), xn(3,3), y(3), d(3), dbest
    logical :: bypairs, intn
    integer, allocatable :: want(:,:)
    logical, allocatable :: lwant(:,:,:,:)
    type(representation), allocatable :: rh
    type(scene_objects) :: oh
    type(scene_display) :: dispg
    type(scene_objects) :: og

    r%guest%drawn = .false.
    if (.not.r%isinit .or. .not.r%shown) return
    if (.not.r%guest_ok()) return
    if (.not.ok_system(ihost,sys_ready)) return
    r%guest%drawn = .true.

    ! the Display of the guest, without the hydrogens if asked to (in a
    ! copy: the masks of the object are the user's)
    call r%guest%disp%update(r%id)
    dispg = r%guest%disp
    if (r%guest%hideh .and. allocated(dispg%ashown)) then
       do i = 1, size(dispg%ashown,1)
          if (sys(r%id)%c%spc(sysc(r%id)%attype_species(dispg%atype,i))%z == 1) dispg%ashown(i) = .false.
       end do
    end if

    ! from the frame of the scene of the guest to that of the host: the
    ! scene of a molecule has its origin at the origin of its cell
    x0g = 0d0
    if (sys(r%id)%c%ismolecule) x0g = sys(r%id)%c%molx0
    x0h = 0d0
    if (sys(ihost)%c%ismolecule) x0h = sys(ihost)%c%molx0
    trd = matmul(r%guest%rot,x0g) + r%guest%trans - x0h
    rot = real(r%guest%rot,c_float)
    tr = real(trd,c_float)
    mix = min(max(r%guest%mix,0._c_float),1._c_float)
    rgb = mix * r%guest%rgb

    ! the guest where the host is shown: the atoms of the guest that
    ! are paired with the atoms the host shows
    bypairs = r%guest_paired(ihost)
    if (bypairs) then
       roti = r%guest%rot
       call matinv(roti,3,ier)
       bypairs = (ier == 0)
    end if
    if (bypairs) then
       associate(ch => sys(ihost)%c, cg => sys(r%id)%c)
         ! the atoms that the Display of the host shows, as an atoms
         ! object of the host draws them
         allocate(rh)
         icount = 0
         call rh%init(ihost,reptype_atoms,repflavor_atoms_basic,icount)
         call rh%update()
         call oh%reset()
         call rh%add_draw_elements(disph,oh,.false.,0,0,noghost=.true.)
         call rh%end()
         deallocate(rh)

         ! the lattice vectors of the cell of the host, in the cell of
         ! the guest: whole numbers, unless the guest is a supercell of
         ! the host or one of them is a centering vector of the guest
         xn = matmul(cg%m_c2x,matmul(roti,ch%m_x2c))
         nn = nint(xn)
         intn = all(abs(xn - nn) < guest_pair_eps)

         ! the images of the atoms of the guest that go with them
         allocate(want(4,max(oh%nsph,1)))
         nw = 0
         do i = 1, oh%nsph
            ih = oh%sph(i)%idx(1)
            if (ih < 1 .or. ih > ch%ncel) cycle
            jg = r%guest%pairs(1,ih)
            if (jg < 1 .or. jg > cg%ncel) cycle
            if (intn) then
               lv = r%guest%pairs(2:4,ih) + matmul(nn,oh%sph(i)%idx(2:4))
            else
               ! (the image of the atom of the guest, of the same element,
               ! that is nearest to that position, the pair moved by the
               ! lattice vector of the host, if close enough)
               y = cg%atcel(jg)%x + real(r%guest%pairs(2:4,ih),8) + matmul(xn,real(oh%sph(i)%idx(2:4),8))
               ier = 0
               dbest = r%guest%pairtol**2
               do j = 1, cg%ncel
                  if (cg%spc(cg%atcel(j)%is)%z /= cg%spc(cg%atcel(jg)%is)%z) cycle
                  d = y - cg%atcel(j)%x
                  d = matmul(cg%m_x2c,d - nint(d))
                  if (dot_product(d,d) < dbest) then
                     dbest = dot_product(d,d)
                     ier = j
                  end if
               end do
               if (ier == 0) cycle
               jg = ier
               lv = nint(y - cg%atcel(jg)%x)
            end if
            nw = nw + 1
            want(1,nw) = jg
            want(2:4,nw) = lv
         end do
         call oh%end()
         ! (none of the atoms shown has a pair)
         if (nw == 0) return

         ! the cells of the guest that have them, which are the ones built
         lmin = minval(want(2:4,1:nw),2)
         lmax = maxval(want(2:4,1:nw),2)
         allocate(lwant(cg%ncel,lmin(1):lmax(1),lmin(2):lmax(2),lmin(3):lmax(3)))
         lwant = .false.
         do i = 1, nw
            lwant(want(1,i),want(2,i),want(3,i),want(4,i)) = .true.
         end do
         dispg%tshift = real(lmin,8)
         dispg%ncell = lmax - lmin + 1
         dispg%border = .false.
         dispg%onemotif = .false.
         if (allocated(dispg%ashift)) dispg%ashift = 0
       end associate
    end if

    ! the atoms and the bonds, in the frame of the scene of the guest
    call og%reset()
    call r%add_draw_elements(dispg,og,.false.,0,0,noghost=.true.,novacwrap=bypairs)

    do i = 1, og%nsph
       if (bypairs) then
          if (.not.wanted(og%sph(i)%idx)) cycle
       end if
       associate(s => og%sph(i))
         s%x = matmul(rot,s%x) + tr
         s%r = s%r * real(r%guest%radscale,c_float)
         s%rgb = (1._c_float - mix) * s%rgb + rgb
         s%pie_rgb = (1._c_float - mix) * s%pie_rgb + spread(rgb,2,size(s%pie_rgb,2))
         s%alpha = s%alpha * r%guest%alpha
         s%idx = 0
         s%xdelta = (0._c_float,0._c_float)
         s%ghost = .false.
         s%fitpoly = .false.
       end associate
       call dl_append(obj%sph,obj%nsph,og%sph(i))
    end do
    do i = 1, og%ncyl
       if (bypairs) then
          if (.not.wanted(og%cyl(i)%bidx(1:4)) .or. .not.wanted(og%cyl(i)%bidx(5:8))) cycle
       end if
       associate(s => og%cyl(i))
         s%x1 = matmul(rot,s%x1) + tr
         s%x2 = matmul(rot,s%x2) + tr
         s%arvec = matmul(rot,s%arvec)
         s%r = s%r * real(r%guest%bondscale,c_float)
         s%rgb = (1._c_float - mix) * s%rgb + rgb
         s%bidx = 0
         s%x1delta = (0._c_float,0._c_float)
         s%x2delta = (0._c_float,0._c_float)
       end associate
       call dl_append(obj%cyl,obj%ncyl,og%cyl(i))
    end do

  contains

    !> Whether an image of an atom of the guest (cell atom and
    !> lattice vector) is one of those that go with the atoms the host
    !> shows.
    function wanted(idx)
      integer(c_int), intent(in) :: idx(4)
      logical :: wanted

      wanted = .false.
      if (idx(1) < lbound(lwant,1) .or. idx(1) > ubound(lwant,1)) return
      if (any(idx(2:4) < lmin) .or. any(idx(2:4) > lmax)) return
      wanted = lwant(idx(1),idx(2),idx(3),idx(4))

    end function wanted

  end subroutine add_guest_elements

  !> Add the spheres, cylinder, etc. to the draw lists. Use nc number
  !> of cells and the data from representation r. If doanim, use qpt
  !> iqpt and frequency ifreq to animate the representation. A legend
  !> takes the atom colors from the atoms object ratoms (the element
  !> colors if not given). A color bar shows the colors of the object
  !> riso (colorbar_rep). With fullcell, a unit cell object draws the
  !> whole cell in the vacuum directions, whatever its own setting.
  module subroutine add_draw_elements(r,disp,obj,doanim,iqpt,ifreq,noghost,ratoms,riso,fullcell,novacwrap)
    use systems, only: sys, sysc
    use crystalmod, only: crystal, iperiod_vacthr, symop_kind_plane, symop_kind_axis,&
       symop_kind_point, symelem_list, elem_box, elem_maxpt, clip_point_box,&
       clip_line_box, clip_plane_box
    use gui_main, only: ColorAxes_def, ColorElement, ColorAtomBorder_def, ColorHighlightScene,&
       ColorHighlightSelectScene
    use shapes, only: maxpie, dl_radcap, dl_legend, dl_scalebar, dl_colorbar
    use tools_io, only: string
    use tools_math, only: cross, plane_from_points
    use types, only: realloc
    use tools, only: mergesort
    use param, only: tpi, img, icrd_crys, pi
    class(representation), intent(inout) :: r
    type(scene_display), intent(in) :: disp
    type(scene_objects), intent(inout) :: obj
    logical, intent(in) :: doanim
    integer, intent(in) :: iqpt, ifreq
    logical, intent(in), optional :: noghost
    type(representation), intent(in), optional :: ratoms
    type(representation), intent(in), optional :: riso
    logical, intent(in), optional :: fullcell
    logical, intent(in), optional :: novacwrap

    logical, allocatable :: lshown(:,:,:,:)
    logical :: step, isedge(3), usetshift, doanim_, dobonds, isvac(3), cutvac
    logical :: doatoms, dolabels, dopolyhedra, uselshown, doghost
    logical :: atomsdrawn, markdisplay
    logical :: isvacdir, docycle, dovac(3), border, onemotif, usemasks, useshift
    integer :: n(3), i, j, k, imol, lvec(3), id, n0(3), n1(3), idisp, shlo(3), shhi(3)
    integer :: i1, i2, i3, ix(3), idl
    integer :: ib, ineigh, ixn(3), ix1(3), ix2(3), nstep, vacshift(3)
    integer :: nimg, nres, nbond, mb, mbb
    real(c_float) :: rgb(3), occ1, piecum(3), piergb(3,3)
    real*8 :: rad1, rad2, axsc
    integer, allocatable :: hbcat(:) ! per-bond H-bond class cache for the current atom
    real(c_float) :: bondrgb(3)
    type(crystal), pointer :: c ! the system's crystal structure (sys(r%id)%c)
    complex*16, allocatable :: vibbase(:,:) ! per-atom vibration phasors (3,ncel)
    logical :: hasmode ! there is a vibrational mode selected in the scene
    real*8 :: xx(3), xc(3), x0(3), x1(3), x2(3), uoriginc(3), xpolyc(3), axdir(3,3)
    real*8 :: ucini(3), ucend(3), xa(3), xb(3), hl, rin
    real*8 :: xmeas(3,4), xfmeas(3,4), dval
    integer :: iat, natm
    complex*16 :: xdelta1(3)
    type(dl_sphere) :: dsph
    type(dl_radcap) :: dcap
    type(dl_cylinder) :: dcyl
    type(dl_cylinder_over) :: dcylover
    type(dl_plane) :: dplane
    type(dl_string) :: dstr
    type(dl_string_over) :: dstrover
    logical :: fixed
    character(len=:), allocatable :: errmsg
    real*8, allocatable :: xvpoly(:,:), up2dsp(:,:)
    complex*16, allocatable :: dvpoly(:,:)
    integer, allocatable :: eidp(:), lvecp(:,:)
    real(c_float) :: rgbface(3), rgbedge(3)
    integer :: natp, idpoly, kp, ka, kb
    logical :: dopoly, corneractive, okpoly
    integer, allocatable :: cornlist(:,:)
    integer :: ncorn, ica
    type(symelem_list) :: sel ! symmetry elements in the displayed region
    real*8 :: sebo(3), sebv(3,3) ! box the elements are clipped to
    type(elem_box) :: sebox ! the same, ready for clip_elem_box
    real*8 :: sexoff(3) ! shift applied to the symmetry elements (molecules)
    logical :: okbox
    logical :: istrans

    integer, parameter :: uc(3,2,12) = reshape((/&
       0,0,0,  1,0,0,&
       0,0,0,  0,1,0,&
       0,0,0,  0,0,1,&
       1,1,0,  1,1,1,&
       1,0,1,  1,1,1,&
       0,1,1,  1,1,1,&
       1,0,0,  1,1,0,&
       0,1,0,  1,1,0,&
       0,1,0,  0,1,1,&
       0,0,1,  0,1,1,&
       0,0,1,  1,0,1,&
       1,0,0,  1,0,1/),shape(uc))
    integer, parameter :: ucdir(12) = (/1, 2, 3, 3, 2, 1, 2, 1, 3, 2, 1, 3/)

    ! system has been initialized: ensured by scene_build_lists, which
    ! calls this routine.

    ! return if not initialized
    if (.not.r%isinit) return
    if (.not.r%shown) return

    ! the system's crystal structure (also visible in the contained routines)
    c => sys(r%id)%c

    ! the draw lists have been reset/allocated by scene_build_lists
    ! (scene_objects%reset); dl_append grows them as needed

    ! is there a mode to display? (the selection is clamped in scene_render, but
    ! a pick render can reach the lists before that, with a stale selection)
    hasmode = c%vib%hasvibs
    if (hasmode) hasmode = (iqpt > 0 .and. ifreq > 0 .and. iqpt <= c%vib%nqpt .and.&
       ifreq <= c%vib%nfreq)

    doanim_ = doanim .and. hasmode

    ! precompute the per-atom vibration phasors: displacement of atom iat at
    ! lattice translation L is vibbase(:,iat) * exp(i 2 pi q.L) (see vibdelta)
    if (doanim_) call vib_phasors(c,iqpt,ifreq,vibbase)

    if (reptype_is_atombased(r%type) .or. r%type == reptype_guest) then
       !!! atoms and bonds representation !!!
       ! (and the guest system: its atoms and its bonds in one object, in
       ! the frame of the guest; add_guest_elements places them)

       !! first, the atoms
       border = disp%border
       onemotif = disp%onemotif
       usemasks = allocated(disp%ashown) .and. allocated(disp%mshown)
       usetshift = any(abs(disp%tshift) > 1d-5)
       if (r%disp%ignoresel) then
          border = .true.
          onemotif = .false.
          usemasks = .false.
          usetshift = .false.
       end if
       ! the lattice-vector shifts of the Display (crystals only)
       useshift = usemasks .and. .not.c%ismolecule

       ! calculate the periodicity
       n = disp%ncells(r%disp)

       ! what this object draws, from its kind
       doatoms = (r%type == reptype_atoms)
       dolabels = (r%type == reptype_labels) .and. r%labels%style%isinit
       dobonds = (r%type == reptype_bonds) .and. r%bonds%style%isinit
       if (r%type == reptype_guest) then
          doatoms = r%guest%atoms
          dobonds = r%guest%bonds .and. r%bonds%style%isinit
       end if
       dopolyhedra = (r%type == reptype_polyhedra) .and. r%poly%style%isinit
       atomsdrawn = .false.
       if (present(noghost)) atomsdrawn = noghost
       doghost = dobonds .and. .not.atomsdrawn

       ! whether we will force the polyhedra corner atoms to be drawn
       corneractive = dopolyhedra .and. r%poly%showcorners
       markdisplay = dobonds .or. (corneractive .and. atomsdrawn)

       ! allocate the array that checks whether an atom image has been
       ! drawn (bonds), also used to deduplicate the forced corner atoms
       uselshown = dobonds .or. corneractive
       if (uselshown) then
          ! bound the lattice translations reachable by the loops below so the
          ! atom and bond sites can index lshown directly (no bounds checks):
          ! the base image range is [-1,n] (border), plus the vacuum shift (1),
          ! the tshift rounding (the adjustment is -floor(x-tshift), bounded by
          ! ceiling(|tshift|)+1 because the atomic coordinates x are in [0,1)),
          ! the molecule lattice vectors (onemotif), and the neighbor-star
          ! connectivity vectors (bonds). Polyhedra corner images are not
          ! bounded by this; that path keeps using check_lshown, which grows
          ! the array as needed.
          mb = 1
          if (usetshift) mb = mb + maxval(ceiling(abs(disp%tshift))) + 1
          shlo = 0
          shhi = 0
          if (useshift) then
             shlo = min(minval(disp%ashift,2),0)
             shhi = max(maxval(disp%ashift,2),0)
          end if
          if (onemotif) then
             mbb = 0
             do imol = 1, c%nmol
                do k = 1, c%mol(imol)%nat
                   mbb = max(mbb,maxval(abs(c%mol(imol)%at(k)%lvec)))
                end do
             end do
             mb = mb + mbb
          end if
          if (dobonds) then
             mbb = 0
             do i = 1, c%ncel
                if (r%bonds%style%nstar(i)%ncon > 0) &
                   mbb = max(mbb,maxval(abs(r%bonds%style%nstar(i)%lcon(:,1:r%bonds%style%nstar(i)%ncon))))
             end do
             mb = mb + mbb
          end if
          ! the shifts of the Display extend the range on their side only
          allocate(lshown(c%ncel,-1-mb+shlo(1):n(1)+mb+shhi(1),-1-mb+shlo(2):n(2)+mb+shhi(2),&
             -1-mb+shlo(3):n(3)+mb+shhi(3)))
          lshown = .false.
       end if

       ! presize the draw lists from the known atom/bond counts (the 2x growth
       ! in dl_append absorbs border/vacuum extras and forced polyhedra corners)
       nimg = product(n)
       nres = c%ncel * nimg
       if (doatoms .or. doghost .or. corneractive) call obj%reserve(nsph = obj%nsph + nres)
       if (dolabels) call obj%reserve(nstring = obj%nstring + nres)
       if (dobonds) then
          nbond = sum(r%bonds%style%nstar(1:c%ncel)%ncon) / 2
          if (r%bonds%color_style /= 0) nbond = 2*nbond
          call obj%reserve(ncyl = obj%ncyl + nbond*nimg)
       end if
       ncorn = 0
       if (corneractive) allocate(cornlist(4,100))

       ! coordination polyhedra: per-species distance-window scratch
       if (dopolyhedra) allocate(up2dsp(c%nspc,2))

       ! whether there is vacuum in any direction
       call atom_image_vacuum(c,r%id,dovac,ucini,ucend)
       ! (the images asked for exactly, not wrapped across the vacuum)
       if (present(novacwrap)) then
          if (novacwrap) dovac = .false.
       end if

       ! run over atoms, either directly or per-molecule
       i = 0
       imol = 0
       do while(.true.)
          if (onemotif) then
             ! this is a new molecule if there are no molecules or this is the last atom
             ! in the previous one
             step = (imol == 0)
             if (.not.step) step = (k == c%mol(imol)%nat)
             if (step) then
                imol = imol + 1
                k = 0
             end if

             ! we are finished if we have all molecules
             if (imol > c%nmol) exit

             ! Add the new atom, translated by the molecule lattice vector
             k = k + 1
             i = c%mol(imol)%at(k)%cidx
             lvec = c%mol(imol)%at(k)%lvec
          else
             ! next atom in the complete list, exit if done
             i = i + 1
             if (i > c%ncel) exit
             lvec = 0
             imol = c%idatcelmol(1,i)
          end if
          ! i is current atom from the complete atom list
          ! imol is the corresponding molecule

          ! skip the atoms and molecules hidden in the Display
          if (usemasks) then
             idisp = sysc(r%id)%attype_celatom_to_id(disp%atype,i)
             if (.not.disp%ashown(idisp)) cycle
             if (.not.disp%mshown(imol)) cycle
          end if

          ! the style entry of this atom
          id = sysc(r%id)%attype_celatom_to_id(r%atoms%style%type,i)

          ! the range of periodic images of this atom (border) and its
          ! translation across the cell in a vacuum direction
          call atom_image_range(c%atcel(i)%x,lvec,n,border,onemotif,dovac,ucini,ucend,&
             n0,n1,vacshift)

          ! draw it the lattice vector away that the Display shifts it (after
          ! the vacuum translation, which would otherwise undo a shift along
          ! a vacuum direction)
          if (useshift) lvec = lvec + disp%ashift(:,idisp)

          ! draw the spheres and cylinders
          rgb = r%atoms%style%rgb(:,id) * r%mols%style%tint_rgb(:,imol)
          rad1 = r%atoms%style%rad(id) * r%mols%style%scale_rad(imol)

          ! occupancy pie sectors for this atom (occ1 = first sector; piecum/piergb
          ! carry the extra sectors of a mixed/substitutional site); only the
          ! spheres of an atoms object show them
          if (doatoms) call mixpie(c%atcel(i)%idx,occ1,piecum,piergb)

          ! coordination polyhedron: if this atom is a shown center, find its
          ! corner atoms once (translation-invariant; reused for every image)
          dopoly = .false.
          if (dopolyhedra) then
             idpoly = sysc(r%id)%attype_celatom_to_id(r%poly%style%type,i)
             if (r%poly%style%shown(idpoly) .and. r%poly%style%dmax(idpoly) > 0d0 .and.&
                any(r%poly%style%corner(:,idpoly))) then
                do j = 1, c%nspc
                   if (r%poly%style%corner(j,idpoly)) then
                      up2dsp(j,1) = r%poly%style%dmin(idpoly)
                      up2dsp(j,2) = r%poly%style%dmax(idpoly)
                   else
                      up2dsp(j,:) = 0d0
                   end if
                end do
                call c%list_near_atoms(c%atcel(i)%x,icrd_crys,.true.,&
                   natp,eid=eidp,lvec=lvecp,up2dsp=up2dsp,nozero=.true.)
                dopoly = (natp >= 3)
                if (dopoly) then
                   ! grow-only corner buffers (reused across center atoms)
                   if (allocated(xvpoly)) then
                      if (size(xvpoly,2) < natp) deallocate(xvpoly)
                   end if
                   if (.not.allocated(xvpoly)) allocate(xvpoly(3,natp))
                   if (allocated(dvpoly)) then
                      if (size(dvpoly,2) < natp) deallocate(dvpoly)
                   end if
                   if (.not.allocated(dvpoly)) allocate(dvpoly(3,natp))
                   if (r%poly%usecentercolor) then
                      rgbface = rgb
                   else
                      rgbface = r%poly%rgb
                   end if
                   if (r%poly%usecentercolor_edge) then
                      rgbedge = rgb
                   else
                      rgbedge = r%poly%edge_rgb
                   end if
                   if (c%atcel(i)%idx == r%poly%ihighlight) then
                      rgbface = r%poly%rgbhl
                      rgbedge = r%poly%rgbhl
                   end if
                end if
             end if
          end if

          ! lazy per-bond H-bond classification cache for this atom: the
          ! classification is translation-invariant, so it is computed once per
          ! unique bond (hbond_class) and reused for every periodic image
          if (dobonds .and. r%bonds%hbond_classify) then
             if (allocated(hbcat)) then
                if (size(hbcat,1) < r%bonds%style%nstar(i)%ncon) deallocate(hbcat)
             end if
             if (.not.allocated(hbcat)) allocate(hbcat(max(r%bonds%style%nstar(i)%ncon,1)))
             hbcat(1:r%bonds%style%nstar(i)%ncon) = -1
          end if

          do i1 = n0(1), n1(1)
             do i2 = n0(2), n1(2)
                do i3 = n0(3), n1(3)
                   ix = (/i1,i2,i3/) + lvec + vacshift
                   if (usetshift) then
                      xx = c%atcel(i)%x - disp%tshift
                      ix = ix + nint(xx - floor(xx) + disp%tshift - c%atcel(i)%x)
                   end if

                   xx = c%atcel(i)%x + ix
                   xc = c%x2c(xx)

                   ! draw the coordination polyhedron for this center image
                   ! (corners are the search result translated to this image)
                   if (dopoly) then
                      do kp = 1, natp
                         xpolyc = c%atcel(eidp(kp))%x + lvecp(:,kp) + ix
                         xvpoly(:,kp) = c%x2c(xpolyc)
                         dvpoly(:,kp) = vibdelta(eidp(kp),lvecp(:,kp)+ix) ! per-corner vibration delta
                      end do
                      call build_polyhedron(xvpoly(:,1:natp),dvpoly(:,1:natp),natp,xc,&
                         rgbface,rgbedge,r%poly%alpha,r%poly%edge_rad,r%poly%coplanar_eps,okpoly,rin)

                      ! the center atom image is drawn inside its polyhedron
                      ! (the scene shrinks its fitpoly spheres after all
                      ! objects are built)
                      if (okpoly .and. rin < huge(1d0)) then
                         dcap%idx(1) = i
                         dcap%idx(2:4) = ix
                         dcap%r = real(poly_centerfit * rin,c_float)
                         call dl_append(obj%cap,obj%ncap,dcap)
                      end if

                      ! collect this polyhedron's corner atom images to force
                      ! them visible after the main loop (deduplicated there)
                      if (okpoly .and. corneractive) then
                         do kp = 1, natp
                            ncorn = ncorn + 1
                            if (ncorn > size(cornlist,2)) call realloc(cornlist,4,2*ncorn)
                            cornlist(1,ncorn) = eidp(kp)
                            cornlist(2:4,ncorn) = lvecp(:,kp) + ix
                         end do
                      end if
                   end if

                   ! animation delta of this (center) atom (the polyhedra take
                   ! the deltas of their corners instead)
                   if (doatoms .or. dobonds .or. dolabels) xdelta1 = vibdelta(i,ix)

                   ! draw the atom, or the ghost pick target of a bonds
                   ! object: it carries the real idx and is rendered only into
                   ! the pick buffer (skipped in the visible sphere pass)
                   if (doatoms .or. doghost) then
                      dsph%x = real(xc,c_float)
                      dsph%rgb = rgb
                      dsph%idx(1) = i
                      dsph%idx(2:4) = ix
                      dsph%xdelta = cmplx(xdelta1,kind=c_float_complex)
                      if (doatoms) then
                         dsph%r = real(rad1,c_float)
                         dsph%border = real(r%atoms%border_size,c_float)
                         dsph%rgbborder = r%atoms%border_rgb
                         dsph%occ = occ1
                         dsph%occ_empty_rgb = r%atoms%occ_empty_rgb
                         dsph%pie_cum = piecum
                         dsph%pie_rgb = piergb
                         dsph%ghost = .false.
                         dsph%fitpoly = r%atoms%fitpoly
                      else
                         dsph%r = real(2d0 * r%bonds%rad,c_float) ! generous click radius
                         dsph%border = 0._c_float
                         dsph%rgbborder = rgb
                         dsph%occ = 1._c_float
                         dsph%ghost = .true.
                         dsph%fitpoly = .false.
                      end if
                      call dl_append(obj%sph,obj%nsph,dsph)
                   end if

                   ! mark this atom image as drawn (for bonds and for
                   ! deduplicating forced polyhedra corner atoms); ix is within
                   ! the lshown bounds by construction (see the mb margin above)
                   if (markdisplay) lshown(i,ix(1),ix(2),ix(3)) = .true.

                   ! bonds
                   if (dobonds) then
                      do ib = 1, r%bonds%style%nstar(i)%ncon
                         ineigh = r%bonds%style%nstar(i)%idcon(ib)
                         if (.not.r%bonds%style%shown(c%atcel(ineigh)%is,c%atcel(i)%is)) cycle
                         ixn = ix + r%bonds%style%nstar(i)%lcon(:,ib)

                         if (r%bonds%imol == 1) then ! intramol
                            if (.not.c%in_same_molecule(i,ix,ineigh,ixn)) cycle
                         elseif (r%bonds%imol == 2) then ! intermol
                            if (c%in_same_molecule(i,ix,ineigh,ixn)) cycle
                         end if

                         if (r%bonds%bothends) then
                            ! skip if the atom has been represented already
                            ! (draws once, and only if both atoms are present)
                            if (.not.lshown(ineigh,ixn(1),ixn(2),ixn(3))) cycle
                         else
                            ! skip if the atom has not been represented already
                            ! (draws once, only one of the atoms need be present)
                            if (lshown(ineigh,ixn(1),ixn(2),ixn(3))) cycle
                         end if

                         ! bond color
                         bondrgb = r%bonds%rgb
                         if (r%bonds%hbond_classify) then
                            if (hbcat(ib) < 0) hbcat(ib) = hbond_class(i,ib)
                            if (hbcat(ib) == 0) cycle ! not an H-bond
                            bondrgb = r%bonds%hbond_rgb(:,hbcat(ib))
                         end if

                         ! emit the bond cylinder(s) from this center image
                         call emit_bond(i,ib,ix,ineigh,ixn,xc,rgb,rad1,xdelta1,bondrgb)
                      end do ! ncon
                   end if

                   if (dolabels) then
                      idl = labels_row(r,i)

                      ! labels
                      ! (an atomic property with no text: an atom without it)
                      if (r%labels%style%shown(idl) .and. (r%labels%type /= labeltype_atprop .or.&
                         len_trim(r%labels%style%str(idl)) > 0)) &
                         call append_label(xc,xdelta1,rad1,r%labels%scale,r%labels%style%str(idl),ix)
                   end if ! label_display
                end do ! i3
             end do ! i2
          end do ! i1
       end do ! loop over complete atom list (i)

       ! labels of the critical points
       if (dolabels) call add_cp_items(r%labels%fref%id,cpitem_label)

       ! draw the polyhedra corner atoms that the selection did not already draw
       ! (so every drawn polyhedron shows its corner atoms)
       if (corneractive) then
          do ica = 1, ncorn
             ix = cornlist(2:4,ica)
             call check_lshown(cornlist(1,ica),ix(1),ix(2),ix(3))
             if (lshown(cornlist(1,ica),ix(1),ix(2),ix(3))) cycle ! already drawn
             lshown(cornlist(1,ica),ix(1),ix(2),ix(3)) = .true.
             call append_forced_atom(cornlist(1,ica),ix,.true.,.true.)
          end do
       end if

       if (allocated(cornlist)) deallocate(cornlist)
       if (allocated(up2dsp)) deallocate(up2dsp)
    elseif (r%type == reptype_unitcell) then
       !!! unit cell representation !!!

       ! number of cells
       n = disp%ncells(r%disp)

       ! vacuum directions: we have a vacuum and only one cell in that
       ! direction (not if the whole cell was asked for)
       isvac = .false.
       cutvac = r%uc%vaccutsticks
       if (present(fullcell)) cutvac = cutvac .and. .not.fullcell
       if (cutvac) then
          do i = 1, 3
             if (c%vaclength(i) > iperiod_vacthr .and. n(i) == 1) then
                isvac(i) = .true.
             end if
          end do
       end if

       ! origin shift for the drawn cell (Cartesian)
       uoriginc = c%x2c(r%uc%origin)

       ! external cell
       do i = 1, 12
          ix1 = uc(:,1,i) * n
          ix2 = uc(:,2,i) * n
          call process_vacuum_uc_sticks(ix1,ix2,x1,x2,docycle)
          if (docycle) cycle

          ! add the sticks
          dcyl%x1 = real(x1,c_float)
          dcyl%x2 = real(x2,c_float)
          dcyl%r = real(r%uc%radius,c_float)
          if (r%uc%coloraxes.and.i>=1.and.i<=3) then
             dcyl%rgb = ColorAxes_def(:,i)
          else
             dcyl%rgb = r%uc%rgb
          end if
          call dl_append(obj%cylflat,obj%ncylflat,dcyl)
       end do

       ! draw inner cylinders
       if (r%uc%inner) then
          do i1 = 0, n(1)-1
             do i2 = 0, n(2)-1
                do i3 = 0, n(3)-1
                   do i = 1, 12
                      ix1 = (/i1,i2,i3/) + uc(:,1,i)
                      ix2 = (/i1,i2,i3/) + uc(:,2,i)

                      ! skip outer cylinders
                      isedge = (ix1 == 0 .and. ix2 == 0) .or. (ix1 == n .and. ix2 == n)
                      isedge(ucdir(i)) = .true.
                      if (all(isedge)) cycle

                      ! process vacuum
                      call process_vacuum_uc_sticks(ix1,ix2,x1,x2,docycle)
                      if (docycle) cycle

                      ! stippled lines for the inner lines
                      dcyl%r = real(r%uc%radiusinner,c_float)
                      dcyl%rgb = r%uc%rgb
                      if (r%uc%innerstipple) then
                         nstep = ceiling(norm2(x2 - x1) / r%uc%innersteplen)
                         do j = 1, nstep
                            dcyl%x1 = real(x1 + real(2*j-1,8)/real(2*nstep,8) * (x2-x1) ,c_float)
                            dcyl%x2 = real(x1 + real(2*j,8)/real(2*nstep,8) * (x2-x1) ,c_float)
                            call dl_append(obj%cylflat,obj%ncylflat,dcyl)
                         end do
                      else
                         dcyl%x1 = real(x1 ,c_float)
                         dcyl%x2 = real(x2 ,c_float)
                         call dl_append(obj%cylflat,obj%ncylflat,dcyl)
                      end if
                   end do
                end do
             end do
          end do
       end if
    elseif (r%type == reptype_wscell .or. r%type == reptype_bz) then
       !!! Wigner-Seitz cell, Brillouin zone !!!
       call append_wscell()
    elseif (r%type == reptype_latvec .or. r%type == reptype_reclat) then
       !!! lattice vectors, reciprocal lattice !!!
       call append_latvec()
    elseif (r%type == reptype_surface) then
       !!! surface of a region of the atomic properties !!!
       call append_surface()
    elseif (r%type == reptype_skpoints) then
       !!! special k-points !!!
       call append_skpoints()
    elseif (r%type == reptype_kpath) then
       !!! k-path !!!
       call append_kpath()
    elseif (r%type == reptype_reccell) then
       !!! reciprocal cell !!!
       call append_reccell()
    elseif (r%type == reptype_axes .or. r%type == reptype_recaxes) then
       !!! cartesian axes representation !!!

       ! placement: at the cartesian origin (+shift), or anchored to a
       ! fixed window position. In the latter case the geometry is built
       ! around the local origin and positioned at render time; the window
       ! position is stamped onto each overlay draw item below.
       fixed = (r%axes%placement == axplace_window)
       if (fixed) then
          uoriginc = 0d0
          ! stamp the window placement onto the overlay templates so every
          ! appended overlay item carries its own position/scale flag
          dcylover%winpos = real(r%axes%winpos,c_float)
          dcylover%scalewithzoom = r%axes%scalewithzoom
          dstrover%winpos = real(r%axes%winpos,c_float)
          dstrover%scalewithzoom = r%axes%scalewithzoom
       else
          ! origin in the requested coordinate system, converted to
          ! cartesian (bohr)
          uoriginc = r%axes%origin_cart(c)
          ! for molecules, cartesian coordinates are referred to the molecular center
          if (c%ismolecule) uoriginc = uoriginc - c%molx0
       end if

       ! global scale factor applied to the whole gizmo (arrows and labels)
       axsc = r%axes%scale
       axdir = r%axes%dirs(c)

       ! arrowhead geometry (head length capped so it never exceeds the
       ! total axis length)
       rad1 = min(r%axes%conelength, r%axes%length) * axsc ! head length
       rad2 = r%axes%coneradius * axsc ! head radius

       do k = 1, 3
          ! unit direction for this axis: cartesian (lab-frame) or along
          ! the crystallographic lattice vector
          x0 = axdir(:,k)

          ! shaft (round, lit cylinder)
          x1 = uoriginc
          x2 = uoriginc + max(r%axes%length * axsc - rad1,0d0) * x0
          dcyl%x1 = real(x1,c_float)
          dcyl%x2 = real(x2,c_float)
          dcyl%x1delta = cmplx(0d0,0d0,kind=c_float_complex)
          dcyl%x2delta = cmplx(0d0,0d0,kind=c_float_complex)
          dcyl%r = real(r%axes%radius * axsc,c_float)
          dcyl%rgb = r%axes%rgb(:,k)
          dcyl%order = 1
          dcyl%border = 0._c_float
          dcyl%rgbborder = 0._c_float
          if (fixed) then
             dcylover%dl_cylinder = dcyl
             call dl_append(obj%cylover,obj%ncylover,dcylover)
          else
             call dl_append(obj%cyl,obj%ncyl,dcyl)
          end if

          ! arrowhead (cone) from the shaft end to the axis tip
          dcyl%x1 = real(x2,c_float)
          dcyl%x2 = real(uoriginc + r%axes%length * axsc * x0,c_float)
          dcyl%r = real(rad2,c_float)
          if (fixed) then
             dcylover%dl_cylinder = dcyl
             call dl_append(obj%coneover,obj%nconeover,dcylover)
          else
             call dl_append(obj%cone,obj%ncone,dcyl)
          end if

          ! label: along the axis from the arrowhead tip by the shared
          ! distance, plus the per-axis cartesian offset
          if (r%axes%showlabels) then
             dstr%x = real(uoriginc + (r%axes%length + r%axes%labeldistance) * axsc * x0 + &
                r%axes%labeloffset(:,k) * axsc,c_float)
             dstr%xdelta = cmplx(0d0,0d0,kind=c_float_complex)
             dstr%r = real(rad2,c_float)
             dstr%rgb = r%axes%labelrgb
             if (r%axes%labelconstsize) then
                dstr%scale = real(r%axes%labelscale * axsc,c_float)
             else
                dstr%scale = real(-r%axes%labelscale * axsc,c_float)
             end if
             dstr%offset = 0._c_float
             dstr%str = trim(r%axes%labelstr(k))
             if (r%owner == 0) then
                ! the label of axis k, for the editor's picks
                dstr%repuid = r%uid
                dstr%item = k
             end if
             if (fixed) then
                dstrover%dl_string = dstr
                dstrover%depth = .false. ! the gizmo labels always draw in front
                call dl_append(obj%stringover,obj%nstringover,dstrover)
             else
                call dl_append(obj%string,obj%nstring,dstr)
             end if
          end if
       end do
    elseif (r%type == reptype_shapes) then
       !!! list of geometric shapes !!!

       ! one cylinder (shaft) and one sphere at most per shape
       call obj%reserve(nsph = obj%nsph + r%shapes%nshape, ncyl = obj%ncyl + r%shapes%nshape)

       do i = 1, r%shapes%nshape
          associate (sh => r%shapes%shape(i))
            if (.not.sh%shown) cycle

            ! anchor in cartesian (bohr); for molecules referred to the molecular center
            uoriginc = sh%x1
            if (c%ismolecule) uoriginc = uoriginc - c%molx0

            ! unknown kinds are skipped
            if (sh%kind == shapekind_box) then
               ! the twelve edges of the parallelepiped spanned by sh%v
               do j = 1, 12
                  dcyl = dl_cylinder(x1=real(uoriginc + matmul(sh%v,real(uc(:,1,j),8)),c_float),&
                     x2=real(uoriginc + matmul(sh%v,real(uc(:,2,j),8)),c_float),&
                     r=real(sh%rad,c_float),rgb=sh%rgb)
                  call dl_append(obj%cylflat,obj%ncylflat,dcyl)
               end do
               ! the six faces, if they were asked for: the face perpendicular
               ! to edge k is spanned by the other two edges, and there is one
               ! at each end of edge k
               if (sh%alpha > 0._c_float) then
                  do j = 1, 3
                     ka = modulo(j,3) + 1
                     kb = modulo(j+1,3) + 1
                     dplane = dl_plane(x=real(uoriginc + 0.5d0*(sh%v(:,ka) + sh%v(:,kb)),c_float),&
                        e1=real(0.5d0*sh%v(:,ka),c_float),e2=real(0.5d0*sh%v(:,kb),c_float),&
                        rgb=sh%rgb,alpha=sh%alpha)
                     call dl_append(obj%plane,obj%nplane,dplane)
                     dplane%x = dplane%x + real(sh%v(:,j),c_float)
                     call dl_append(obj%plane,obj%nplane,dplane)
                  end do
               end if
            elseif (sh%kind == shapekind_sphere) then
               dsph = dl_sphere(x=real(uoriginc,c_float),r=real(sh%rad,c_float),rgb=sh%rgb,&
                  idx=0,xdelta=cmplx(0._c_float,0._c_float,c_float_complex),&
                  border=merge(real(atomborder_def,c_float),0._c_float,sh%rim),&
                  rgbborder=ColorAtomBorder_def,alpha=sh%alpha,rim=sh%rim)
               call dl_append(obj%sph,obj%nsph,dsph)
            elseif (norm2(sh%v(:,1)) > 1d-6) then
               ! the kinds that run along v(:,1); a degenerate one is skipped
               x1 = uoriginc + sh%v(:,1)
               if (sh%kind == shapekind_cylinder) then
                  call measure_segment(uoriginc,x1,sh%rgb,sh%rad,.false.,0d0)
               elseif (sh%kind == shapekind_cone) then
                  call append_cone(uoriginc,x1,sh%rad,sh%rgb)
               elseif (sh%kind == shapekind_arrow) then
                  ! the arrows of the user end at the surface of the atoms
                  ! they are snapped to; the transient ones (vibrations)
                  ! start at the atom centers
                  if (r%owner == 0) then
                     call arrow_to_atoms(uoriginc,x1,sh%headl,xa,xb,hl)
                  else
                     xa = uoriginc
                     xb = x1
                     hl = sh%headl
                  end if
                  call append_arrow(xa,xb,sh%rgb,sh%rad,sh%headr,hl,.false.,0d0)
               end if
            end if
          end associate
       end do
    elseif (r%type == reptype_planar) then
       !!! planar shapes, in the NDC of the render buffer !!!
       do i = 1, r%planar%nshape
          if (r%planar%shape(i)%shown) call planar_tessellate(r%planar%shape(i),obj)
       end do
    elseif (r%type == reptype_legend) then
       !!! legend of the atomic species, laid out at render time !!!
       call append_legend()
    elseif (r%type == reptype_scalebar) then
       !!! scale bar, laid out at render time !!!
       call append_scalebar()
    elseif (r%type == reptype_colorbar) then
       !!! color bar of a colored isosurface or of colored atoms, laid out at render time !!!
       if (present(riso)) call append_colorbar()
    elseif (r%type == reptype_slice) then
       !!! map of a field on a plane !!!
       call slice_draw(r,obj)
    elseif (r%type == reptype_symelem) then
       !!! symmetry elements (planes/axes/inversion centers) !!!
       if (r%symelem%style%isinit) then
          ! The elements are clipped to the box they are drawn in: the
          ! displayed cells for a crystal, a cube around the scene for a
          ! molecule. symelem_margin keeps the plane frames from z-fighting
          ! with the unit-cell sticks.
          n = disp%ncells(r%disp)
          if (c%ismolecule) then
             sebv = 0d0
             do j = 1, 3
                sebv(j,j) = 2d0 * symelem_margin * r%symelem%size
             end do
             sebo = r%symelem%cen - 0.5d0 * (sebv(:,1) + sebv(:,2) + sebv(:,3))
          else
             do j = 1, 3
                sebv(:,j) = c%m_x2c(:,j) * real(n(j),8)
             end do
             sebo = 0.5d0 * (1d0 - symelem_margin) * (sebv(:,1) + sebv(:,2) + sebv(:,3))
             sebv = symelem_margin * sebv
          end if
          call sebox%set(sebo,sebv,okbox)
          if (.not.okbox) return

          ! A transient item draws the elements of the operations its producer
          ! selected; the user-facing object draws all of them, filtered by the
          ! per-type visibility. In a molecule (where every point-group element
          ! goes through the center of mass), sexoff carries the point the user
          ! moved the set to.
          istrans = (r%symelem%style%nop > 0)
          sexoff = 0d0
          if (c%ismolecule .and. .not.istrans) then
             if (r%symelem%coordtype == 2) then
                uoriginc = r%symelem%origin ! cartesian (bohr)
             else
                uoriginc = r%symelem%origin / bohrtoa ! cartesian (angstrom)
             end if
             sexoff = uoriginc - c%molx0 - c%pg%xcm
          end if

          ! the symmetry elements in the displayed region
          if (istrans) then
             call c%list_symelems(n,disp%border,sel,iop=r%symelem%style%iop(1:r%symelem%style%nop))
          else
             call c%list_symelems(n,disp%border,sel)
          end if
          do i1 = 1, sel%n
             i2 = sel%itype(i1)
             if (.not.istrans) then
                if (i2 < 1 .or. i2 > r%symelem%style%se%ntype) cycle
                if (.not.r%symelem%style%shown(i2)) cycle
             end if
             call draw_symmetry_element(sel%kind(i2),sel%dir(:,i2),sel%order(i2),&
                sel%x(:,i1) + sexoff,r%symelem%usecustomrgb,r%symelem%rgb,sel%tint(:,i1))
          end do
          call sel%end()
       end if
    elseif (r%type == reptype_text) then
       !!! user text annotations !!!
       do i = 1, r%text%ntext
          if (.not.r%text%t(i)%shown) cycle
          if (.not.allocated(r%text%t(i)%str)) cycle
          if (len_trim(r%text%t(i)%str) == 0) cycle

          if (r%text%t(i)%placement == textpos_screen) then
             ! viewport-anchored overlay string, positioned at render time
             dstrover%winpos = real(r%text%t(i)%winpos,c_float)
             dstrover%scalewithzoom = r%text%t(i)%scalewithzoom
             dstrover%x = 0._c_float
             dstrover%xdelta = cmplx(0d0,0d0,kind=c_float_complex)
             dstrover%r = 0._c_float
             dstrover%rgb = r%text%t(i)%rgb
             dstrover%scale = real(r%text%t(i)%scale,c_float) ! sign unused in the overlay
             dstrover%offset = 0._c_float
             dstrover%depth = .not.r%text%t(i)%infront
             dstrover%str = trim(r%text%t(i)%str)
             if (r%owner == 0) then
                ! a text the editor can pick (not a transient one)
                dstrover%repuid = r%uid
                dstrover%item = i
             end if
             call dl_append(obj%stringover,obj%nstringover,dstrover)
          else
             ! world-anchored string: resolve the anchor position, animation
             ! delta, and push-out radius from the placement
             if (r%text%t(i)%placement == textpos_point) then
                ! fractional coordinates (crystal) or angstrom (molecule)
                if (c%ismolecule) then
                   xx = r%text%t(i)%pos / bohrtoa - c%molx0
                else
                   xx = c%x2c(r%text%t(i)%pos)
                end if
                xdelta1 = 0d0
                rad1 = 0d0
             elseif (r%text%t(i)%placement == textpos_atom) then
                ! skip unset anchors and anchors made stale by a geometry edit
                id = r%text%t(i)%idx1(1)
                if (id < 1 .or. id > c%ncel) cycle
                ix = r%text%t(i)%idx1(2:4)
                xx = c%x2c(c%atcel(id)%x + ix)
                xdelta1 = vibdelta(id,ix)
                rad1 = atmcov0(c%spc(c%atcel(id)%is)%z) ! clear the atom sphere
             else ! textpos_bond
                id = r%text%t(i)%idx1(1)
                ineigh = r%text%t(i)%idx2(1)
                if (id < 1 .or. id > c%ncel) cycle
                if (ineigh < 1 .or. ineigh > c%ncel) cycle
                ix = r%text%t(i)%idx1(2:4)
                ix2 = r%text%t(i)%idx2(2:4)
                x1 = c%x2c(c%atcel(id)%x + ix)
                x2 = c%x2c(c%atcel(ineigh)%x + ix2)
                xx = 0.5d0 * (x1 + x2) ! bond midpoint
                xdelta1 = 0.5d0 * (vibdelta(id,ix) + vibdelta(ineigh,ix2))
                rad1 = 2d0 * bondrad_def ! clear the bond cylinder
             end if
             dstr%x = real(xx,c_float)
             dstr%xdelta = cmplx(xdelta1,kind=c_float_complex)
             dstr%r = real(rad1,c_float)
             dstr%rgb = r%text%t(i)%rgb
             if (r%text%t(i)%scalewithzoom) then
                dstr%scale = real(-r%text%t(i)%scale,c_float)
             else
                dstr%scale = real(r%text%t(i)%scale,c_float)
             end if
             dstr%offset(1:2) = real(r%text%t(i)%offset,c_float)
             dstr%offset(3) = 0._c_float
             dstr%depth = r%text%t(i)%depth
             dstr%str = trim(r%text%t(i)%str)
             if (r%owner == 0) then
                dstr%repuid = r%uid
                dstr%item = i
             end if
             call dl_append(obj%string,obj%nstring,dstr)
          end if
       end do
    elseif (r%type == reptype_measure) then
       !!! measurements (distances / angles / dihedrals) !!!
       do i = 1, r%measure%nitem
          if (.not.r%measure%item(i)%shown) cycle
          natm = r%measure%item(i)%n
          if (natm < 2 .or. natm > 4) cycle

          ! resolve the anchor positions (atoms or critical points); a
          ! stale item (an anchor was deleted) is not drawn, and comes
          ! back if the deletion is undone (atoms) or the CP is found
          ! again (critical points)
          if (.not.r%measure%item(i)%anchors_xfrac(r%id,xfmeas)) cycle
          do iat = 1, natm
             xmeas(:,iat) = c%x2c(xfmeas(:,iat))
          end do

          associate (mm => r%measure%item(i))
             if (natm == 2) then
                ! distance: one segment plus the value (Å). If oriented, the
                ! label runs along the segment; otherwise it is horizontal.
                dval = c%distance(xfmeas(:,1),xfmeas(:,2)) * bohrtoa
                call measure_segment(xmeas(:,1),xmeas(:,2),mm%rgb,mm%rad,mm%dashed,mm%dashlen)
                xx = 0.5d0 * (xmeas(:,1) + xmeas(:,2))
                call measure_string(xx,mm%rgb,mm%textscale,mm%scalesystem,mm%offset,&
                   string(dval,'f',decimal=mm%ndec) // " Å",x2c=xmeas(:,2),orient=mm%orient)
             elseif (natm == 3) then
                ! angle at atom 2: two arms, a sector, and the value (deg)
                dval = c%angle(xfmeas(:,1),xfmeas(:,2),xfmeas(:,3)) * 180d0 / pi
                call measure_segment(xmeas(:,2),xmeas(:,1),mm%rgb,mm%rad,mm%dashed,mm%dashlen)
                call measure_segment(xmeas(:,2),xmeas(:,3),mm%rgb,mm%rad,mm%dashed,mm%dashlen)
                x0 = xmeas(:,1) - xmeas(:,2)
                x1 = xmeas(:,3) - xmeas(:,2)
                ! cap the sector radius so it never overshoots the shorter arm
                rad1 = min(mm%sectorrad,0.6d0*norm2(x0),0.6d0*norm2(x1))
                call measure_sector(xmeas(:,2),x0,x1,rad1,mm%rgb,mm%sectoralpha,mm%rad,mm%dashed,mm%dashlen)
                xx = measure_bisector(x0,x1)
                xx = xmeas(:,2) + (rad1*1.25d0) * xx
                call measure_string(xx,mm%rgb,mm%textscale,mm%scalesystem,mm%offset,&
                   string(dval,'f',decimal=mm%ndec) // "°")
             else
                ! dihedral: two planes (A-B-C and B-C-D) sharing the B-C edge, a
                ! sector around the B-C axis, and the value (deg). Each plane is a
                ! rectangle (right angles, aligned to the B-C axis) that bounds its
                ! triplet, extended by mm%planeext on each side.
                dval = c%dihedral(xfmeas(:,1),xfmeas(:,2),xfmeas(:,3),xfmeas(:,4)) * 180d0 / pi
                call measure_plane_rect(xmeas(:,2),xmeas(:,3),xmeas(:,1),mm%planeext,mm%rgb,mm%planealpha)
                call measure_plane_rect(xmeas(:,2),xmeas(:,3),xmeas(:,4),mm%planeext,mm%rgb,mm%planealpha)
                ! outline the backbone bonds so the planes read clearly
                call measure_segment(xmeas(:,1),xmeas(:,2),mm%rgb,mm%rad,mm%dashed,mm%dashlen)
                call measure_segment(xmeas(:,2),xmeas(:,3),mm%rgb,mm%rad,mm%dashed,mm%dashlen)
                call measure_segment(xmeas(:,3),xmeas(:,4),mm%rgb,mm%rad,mm%dashed,mm%dashlen)
                ! sector in the plane perpendicular to the B-C axis at its midpoint
                x0 = xmeas(:,3) - xmeas(:,2)
                x0 = x0 / max(norm2(x0),1d-30)
                xc = 0.5d0 * (xmeas(:,2) + xmeas(:,3))
                x1 = xmeas(:,1) - xmeas(:,2)
                x1 = x1 - dot_product(x1,x0)*x0
                x2 = xmeas(:,4) - xmeas(:,3)
                x2 = x2 - dot_product(x2,x0)*x0
                ! cap the sector radius so it does not overshoot the arms
                rad1 = min(mm%sectorrad,0.6d0*norm2(x1),0.6d0*norm2(x2))
                call measure_sector(xc,x1,x2,rad1,mm%rgb,mm%sectoralpha,mm%rad,mm%dashed,mm%dashlen)
                xx = measure_bisector(x1,x2)
                xx = xc + (rad1*1.25d0) * xx
                call measure_string(xx,mm%rgb,mm%textscale,mm%scalesystem,mm%offset,&
                   string(dval,'f',decimal=mm%ndec) // "°")
             end if
          end associate
       end do
    elseif (r%type == reptype_isosurface) then
       !!! isosurface of a scalar field !!!
       call add_isosurface_meshes()
    elseif (r%type == reptype_cps) then
       !!! critical points of a scalar field !!!
       call add_cp_items(r%cps%fref%id,cpitem_sphere)
    elseif (r%type == reptype_gpaths) then
       !!! gradient paths of a scalar field !!!
       call add_cp_items(r%gpaths%fref%id,cpitem_path)
       call add_traced_paths()
    end if ! reptype
  contains

    !> The key of the values that color isosurface s (s%imap_built):
    !> that of its map field or of an expression (field_values_key).
    function map_key(s) result(key)
      use systems, only: field_values_key
      type(iso_slot), intent(in) :: s
      integer*8 :: key

      key = field_values_key(r%id,s%mapref%id,s%imap_mode == iso_map_expr)

    end function map_key

    !> Append, for the non-nuclear critical points of field ifield (the
    !> nuclei are the atoms), the spheres (mode = cpitem_sphere,
    !> critical points object), the labels (cpitem_label, labels
    !> object), or the bond paths of the BCPs (cpitem_path, gradient
    !> paths object). The images follow the Display like the atoms:
    !> periodicity, border, origin shift, and the translation across
    !> the cell in vacuum directions; a bond path goes with the image of
    !> its BCP. The spheres carry no atom identity (idx = 0) but a CP one
    !> (cpidx), which the pick render uses for hovering.
    subroutine add_cp_items(ifield,mode)
      integer, intent(in) :: ifield
      integer, intent(in) :: mode

      ! a bond path in Cartesian coordinates
      type :: cartpath
         real(c_float), allocatable :: x(:,:)
      end type cartpath

      integer :: icp, i, j, k, it, irow, nitem, nc(3), m0(3), m1(3), vshift(3), j1, j2, j3
      logical :: bord, tsh, vac(3)
      real*8 :: ui(3), ue(3), xf(3), t(3)
      real(c_float) :: dx(3)
      integer :: np(2), iend(2), lend(3,2), lx(3)
      logical :: beads, pathsok, hov(2)
      type(dl_cylinder) :: dpath
      type(cartpath) :: xpath(2)

      if (.not.field_has_cps(r%id,ifield,withpaths=(mode == cpitem_path))) return
      if (mode == cpitem_label) then
         if (r%labels%style%cpfield /= ifield) return
         if (.not.any(r%labels%style%cpshown)) return
      end if
      associate(f => sys(r%id)%f(ifield))
        bord = disp%border
        tsh = any(abs(disp%tshift) > 1d-5)
        if (r%disp%ignoresel) then
           bord = .true.
           tsh = .false.
        end if
        nc = disp%ncells(r%disp)
        call atom_image_vacuum(c,r%id,vac,ui,ue)

        ! presize for the shown CPs, one item each (a path segment or
        ! sphere each for the paths); dl_append absorbs the border images
        beads = (mode == cpitem_path .and. r%gpaths%style == gpaths_style_beads)
        pathsok = .false.
        if (mode == cpitem_path) pathsok = r%gpaths%paths_ok(r%id)
        nitem = 0
        do icp = c%ncel+1, f%ncpcel
           if (cp_item_row(ifield,mode,icp) == 0) cycle
           if (mode == cpitem_path) then
              i = f%cpcel(icp)%idx
              do j = 1, 2
                 if (f%cpgp(j,i)%n < 2) cycle
                 nitem = nitem + f%cpgp(j,i)%n - 1
                 if (beads .and. j == 1) nitem = nitem + 1
              end do
           else
              nitem = nitem + 1
           end if
        end do
        nitem = nitem * product(nc)
        select case(mode)
        case (cpitem_label)
           call obj%reserve(nstring = obj%nstring + nitem)
        case (cpitem_path)
           if (beads) then
              call obj%reserve(nsph = obj%nsph + nitem)
              dsph = dl_sphere(x=0._c_float,r=r%gpaths%rad,rgb=r%gpaths%rgb,idx=0,&
                 xdelta=cmplx(0._c_float,0._c_float,c_float_complex),border=0._c_float,&
                 rgbborder=r%gpaths%rgb)
           else
              call obj%reserve(ncyl = obj%ncyl + nitem)
              ! the path segments differ only in their ends
              dpath = dl_cylinder(x1=0._c_float,x2=0._c_float,r=r%gpaths%rad,rgb=r%gpaths%rgb)
           end if
           if (r%gpaths%showends .and. pathsok) then
              ! each image of an end atom only once (lshown is free here:
              ! a gradient paths object draws no atoms otherwise)
              if (allocated(lshown)) deallocate(lshown)
              allocate(lshown(c%ncel,-1:nc(1),-1:nc(2),-1:nc(3)))
              lshown = .false.
           end if
        case default
           call obj%reserve(nsph = obj%nsph + nitem)
        end select

        do icp = c%ncel+1, f%ncpcel
           irow = cp_item_row(ifield,mode,icp)
           if (irow == 0) cycle
           it = f%cp(f%cpcel(icp)%idx)%typind

           ! the bond paths of this BCP (Cartesian, main image): the
           ! paths of its symmetry-unique BCP, carried by the operation
           ! that generates it
           if (mode == cpitem_path) then
              i = f%cpcel(icp)%idx
              t = c%rotm(:,4,f%cpcel(icp)%ir) + c%cen(:,f%cpcel(icp)%ic) + f%cpcel(icp)%lvec
              do j = 1, 2
                 np(j) = f%cpgp(j,i)%n
                 iend(j) = 0
                 ! hidden paths draw nothing (nor their end atom); the
                 ! highlighted ones, all copies of a symmetry-unique path
                 ! or one cell path
                 hov(j) = .false.
                 if (pathsok) then
                    if (.not.r%gpaths%pshown(j,icp)) np(j) = 0
                    hov(j) = (r%gpaths%ihover(1) == j) .and. &
                       ((r%gpaths%ihover(2) == i) .or. (r%gpaths%ihover(3) == icp))
                 end if
                 if (np(j) < 2) then
                    np(j) = 0
                    cycle
                 end if
                 xpath(j)%x = real(matmul(c%m_x2c,matmul(c%rotm(1:3,1:3,f%cpcel(icp)%ir),&
                    f%cpgp(j,i)%x(:,1:np(j))) + spread(t,2,np(j))),c_float)

                 ! the atom at the end of this bond path, if it is a
                 ! nucleus: the attractor in the CP list, mapped to its
                 ! cell atom (main image of this BCP)
                 if (r%gpaths%showends .and. pathsok) &
                    call r%gpaths%path_end(r%id,icp,j,iend(j),lend(:,j))
              end do
           end if

           ! image range, and the translation that brings the CP into
           ! the shifted cell (origin shift in the Display)
           call atom_image_range(f%cpcel(icp)%x,(/0,0,0/),nc,bord,.false.,vac,ui,ue,m0,m1,vshift)
           if (tsh) then
              xf = f%cpcel(icp)%x - disp%tshift
              vshift = vshift + nint(xf - floor(xf) + disp%tshift - f%cpcel(icp)%x)
           end if
           do j1 = m0(1), m1(1)
              do j2 = m0(2), m1(2)
                 do j3 = m0(3), m1(3)
                    xf = f%cpcel(icp)%x + (/j1,j2,j3/) + vshift
                    if (mode == cpitem_label) then
                       ! the labels object does not know the radius the
                       ! CP object draws: use the default CP radius
                       call append_label(c%x2c(xf),(/(0d0,0d0),(0d0,0d0),(0d0,0d0)/),&
                          real(cps_rad_def,8),r%labels%scale_cp,r%labels%style%cpstr(irow),(/j1,j2,j3/)+vshift)
                    elseif (mode == cpitem_path) then
                       ! the image offset, then the segments or spheres
                       dx = real(c%x2c(real((/j1,j2,j3/) + vshift,8)),c_float)
                       do j = 1, 2
                          ! this path's color and radius (hidden, or
                          ! highlighted if under the mouse in the editor)
                          if (np(j) == 0) cycle
                          if (pathsok) then
                             if (hov(j)) then
                                dsph%rgb = ColorHighlightScene(1:3)
                                dsph%r = 2._c_float * r%gpaths%prad(j,icp)
                             else
                                dsph%rgb = r%gpaths%prgb(:,j,icp)
                                dsph%r = r%gpaths%prad(j,icp)
                             end if
                             dsph%rgbborder = dsph%rgb
                             dpath%rgb = dsph%rgb
                             dpath%r = dsph%r
                          end if
                          if (beads) then
                             ! both paths start at the BCP: draw it once,
                             ! with path 2 only if path 1 is not drawn or
                             ! path 2 is highlighted
                             do k = merge(2,1,j == 2 .and. np(1) > 0 .and. .not.hov(2)), np(j)
                                dsph%x = xpath(j)%x(:,k) + dx
                                call dl_append(obj%sph,obj%nsph,dsph)
                             end do
                          else
                             do k = 1, np(j)-1
                                dpath%x1 = xpath(j)%x(:,k) + dx
                                dpath%x2 = xpath(j)%x(:,k+1) + dx
                                call dl_append(obj%cyl,obj%ncyl,dpath)
                             end do
                          end if

                          ! the atom at the end of this bond path
                          if (iend(j) > 0) then
                             lx = lend(:,j) + (/j1,j2,j3/) + vshift
                             call check_lshown(iend(j),lx(1),lx(2),lx(3))
                             if (.not.lshown(iend(j),lx(1),lx(2),lx(3))) then
                                lshown(iend(j),lx(1),lx(2),lx(3)) = .true.
                                call append_forced_atom(iend(j),lx,.false.,.false.)
                             end if
                          end if
                       end do
                    else
                       dsph = dl_sphere(x=real(c%x2c(xf),c_float),r=r%cps%radscale*r%cps%rad(it),rgb=r%cps%rgb(:,it),&
                          idx=0,xdelta=cmplx(0._c_float,0._c_float,c_float_complex),&
                          border=real(atomborder_def,c_float),rgbborder=ColorAtomBorder_def,&
                          cpidx=(/icp,j1+vshift(1),j2+vshift(2),j3+vshift(3),ifield/))
                       ! highlighted if under the mouse in the critical points window
                       if (r%cps%ihover(1) == f%cpcel(icp)%idx .or. r%cps%ihover(2) == icp) then
                          dsph%rgb = ColorHighlightScene(1:3)
                          dsph%r = 1.5_c_float * dsph%r
                       end if
                       call dl_append(obj%sph,obj%nsph,dsph)
                    end if
                 end do
              end do
           end do
        end do

      end associate

    end subroutine add_cp_items

    !> Append the traced gradient path groups of the gradient paths
    !> object (Trace Gradient Paths tool): for each copy of each site, the
    !> paths as tubes or strings of spheres, and the nuclei at their ends
    !> (if showends). The images of a copy follow the Display like those
    !> of a CP at the seed position.
    subroutine add_traced_paths()
      integer :: it, is, ic, kc, j, k, n, nc(3), m0(3), m1(3), vshift(3), j1, j2, j3, lx(3), nitem, nmax, iat
      logical :: bord, tsh, vac(3), beads
      real*8 :: ui(3), ue(3), xs(3), xf(3), am(3,3), bv(3)
      real(c_float) :: dx(3), rgb(3), rad
      real(c_float), allocatable :: xp(:,:)
      type(dl_cylinder) :: dpath

      if (r%gpaths%ntrace == 0) return
      if (.not.any(r%gpaths%trace(1:r%gpaths%ntrace)%traced)) return
      bord = disp%border
      tsh = any(abs(disp%tshift) > 1d-5)
      if (r%disp%ignoresel) then
         bord = .true.
         tsh = .false.
      end if
      nc = disp%ncells(r%disp)
      call atom_image_vacuum(c,r%id,vac,ui,ue)
      beads = (r%gpaths%style == gpaths_style_beads)

      ! presize, one item per segment or sphere (the border images are
      ! absorbed by dl_append); and the longest path
      nitem = 0
      nmax = 0
      do it = 1, r%gpaths%ntrace
         associate(t => r%gpaths%trace(it))
           if (.not.t%traced) cycle
           do is = 1, t%nsite
              do j = 1, t%site(is)%npath
                 nitem = nitem + t%site(is)%path(j)%n * t%site(is)%ncopy
                 nmax = max(nmax,t%site(is)%path(j)%n)
              end do
           end do
         end associate
      end do
      nitem = nitem * product(nc)
      if (beads) then
         call obj%reserve(nsph = obj%nsph + nitem)
      else
         call obj%reserve(ncyl = obj%ncyl + nitem)
      end if
      allocate(xp(3,nmax))

      ! each image of an end atom only once (shared with the bond paths)
      if (r%gpaths%showends .and. .not.allocated(lshown)) then
         allocate(lshown(c%ncel,-1:nc(1),-1:nc(2),-1:nc(3)))
         lshown = .false.
      end if

      do it = 1, r%gpaths%ntrace
         associate(t => r%gpaths%trace(it))
           if (.not.t%traced) cycle

           kc = 0
           do is = 1, t%nsite
              associate(s => t%site(is))
                do ic = 1, s%ncopy
                   kc = kc + 1
                   if (.not.t%cshown(kc)) cycle

                   ! the style of this copy (highlighted if it or its
                   ! group is under the mouse in a table)
                   rgb = t%crgb(:,kc)
                   rad = t%crad(kc)
                   if (r%gpaths%thover(1) == it .and. (r%gpaths%thover(2) == 0 .or. r%gpaths%thover(2) == kc)) then
                      rgb = ColorHighlightScene(1:3)
                      rad = 2._c_float * rad
                   end if
                   dsph = dl_sphere(x=0._c_float,r=rad,rgb=rgb,idx=0,&
                      xdelta=cmplx(0._c_float,0._c_float,c_float_complex),border=0._c_float,rgbborder=rgb)
                   dpath = dl_cylinder(x1=0._c_float,x2=0._c_float,r=rad,rgb=rgb)

                   ! the copy as a Cartesian affine map, and its image
                   ! range, from the seed position
                   am = matmul(c%m_x2c,s%cop(:,1:3,ic))
                   bv = matmul(c%m_x2c,s%cop(:,4,ic))
                   xs = matmul(s%cop(:,1:3,ic),s%x) + s%cop(:,4,ic)
                   call atom_image_range(xs,(/0,0,0/),nc,bord,.false.,vac,ui,ue,m0,m1,vshift)
                   if (tsh) then
                      xf = xs - disp%tshift
                      vshift = vshift + nint(xf - floor(xf) + disp%tshift - xs)
                   end if

                   do j = 1, s%npath
                      n = s%path(j)%n
                      if (n < 2) cycle
                      ! the path of this copy, Cartesian
                      xp(:,1:n) = real(matmul(am,s%path(j)%x(:,1:n)) + spread(bv,2,n),c_float)

                      do j1 = m0(1), m1(1)
                         do j2 = m0(2), m1(2)
                            do j3 = m0(3), m1(3)
                               dx = real(c%x2c(real((/j1,j2,j3/) + vshift,8)),c_float)
                               if (beads) then
                                  do k = 1, n
                                     dsph%x = xp(:,k) + dx
                                     call dl_append(obj%sph,obj%nsph,dsph)
                                  end do
                               else
                                  do k = 1, n-1
                                     dpath%x1 = xp(:,k) + dx
                                     dpath%x2 = xp(:,k+1) + dx
                                     call dl_append(obj%cyl,obj%ncyl,dpath)
                                  end do
                               end if

                               ! the nucleus at the end of this path
                               ! (the cell CPs 1..ncel are the nuclei)
                               iat = s%path(j)%cend(ic)
                               if (r%gpaths%showends .and. iat >= 1 .and. iat <= c%ncel) then
                                  lx = s%path(j)%clend(:,ic) + (/j1,j2,j3/) + vshift
                                  call check_lshown(iat,lx(1),lx(2),lx(3))
                                  if (.not.lshown(iat,lx(1),lx(2),lx(3))) then
                                     lshown(iat,lx(1),lx(2),lx(3)) = .true.
                                     call append_forced_atom(iat,lx,.false.,.false.)
                                  end if
                               end if
                            end do
                         end do
                      end do
                   end do
                end do
              end associate
           end do
         end associate
      end do

    end subroutine add_traced_paths

    !> For cell CP icp of field ifield and the add_cp_items mode: the
    !> label row if it is shown (labels), 1 if its type is shown
    !> (spheres) or if it is a BCP with bond paths (paths); 0 otherwise.
    function cp_item_row(ifield,mode,icp) result(irow)
      integer, intent(in) :: ifield
      integer, intent(in) :: mode
      integer, intent(in) :: icp
      integer :: irow

      integer :: it, i

      irow = 0
      associate(f => sys(r%id)%f(ifield))
        i = f%cpcel(icp)%idx
        ! paths: only the BCPs have them (AUTO's graph)
        if (mode == cpitem_path) then
           if (any(f%cpgp(:,i)%n > 1)) irow = 1
           return
        end if
        it = f%cp(i)%typind
        if (it < 0 .or. it > 3) return
        if (mode == cpitem_sphere) then
           if (r%cps%show(it)) irow = 1
           return
        end if
        select case(r%labels%type)
        case (0)
           irow = it + 1
        case (2,3)
           irow = icp - c%ncel
        case (1,4,8)
           irow = i - c%nneq
        end select
      end associate
      if (irow < 1 .or. irow > r%labels%style%ncp) then
         irow = 0
      elseif (.not.r%labels%style%cpshown(irow)) then
         irow = 0
      end if

    end function cp_item_row

    !> Append a label with text str at Cartesian position xc (bohr),
    !> vibration displacement xdelta, for an object of radius rad, with
    !> scale scl; the rest of the style comes from the labels object,
    !> and the lattice vector lvec is added to the text for label type 3.
    subroutine append_label(xc,xdelta,rad,scl,str,lvec)
      real*8, intent(in) :: xc(3)
      complex*16, intent(in) :: xdelta(3)
      real*8, intent(in) :: rad
      real*8, intent(in) :: scl
      character*(*), intent(in) :: str
      integer, intent(in) :: lvec(3)

      dstr%x = real(xc,c_float)
      dstr%xdelta = cmplx(xdelta,kind=c_float_complex)
      dstr%r = real(rad,c_float)
      dstr%rgb = r%labels%rgb
      if (r%labels%const_size) then
         dstr%scale = real(scl,c_float)
      else
         dstr%scale = real(-scl,c_float)
      end if
      dstr%offset = real(r%labels%offset,c_float)
      dstr%str = trim(str)
      if (r%labels%type == 3) &
         dstr%str = dstr%str // "[" // string(lvec(1)) // "," // string(lvec(2)) // "," //&
         string(lvec(3)) // "]"
      call dl_append(obj%string,obj%nstring,dstr)

    end subroutine append_label

    !> Build (if stale) and append the isosurface meshes of this
    !> representation. The field is triangulated over its domain: at
    !> the native grid resolution when the applied coarseness is
    !> "native" (grid fields only), otherwise sampled on the applied
    !> nptsxyz grid (OpenMP; the samples are cached so isovalue edits do
    !> not resample). A periodic mesh covers the cell the atoms are
    !> drawn in (display_cell_window). The cached triangulations in
    !> r%iso are reused until the field, the isovalue, the applied grid,
    !> or that cell changes.
    subroutine add_isosurface_meshes()
      integer :: i, ioff(3), nd(3)
      logical :: usegrid, resample, rebuild, per0, pereval, okbox, reoff
      real*8 :: xmat(3,3), cmat(3,3), x0c(3)
      real*8, allocatable :: ff(:,:,:)
      real(c_float), allocatable :: xrep(:,:)

      if (.not.sys(r%id)%goodfield(r%iso%fref%id)) return

      ! nothing to draw until a grid has been generated: sampling can be
      ! expensive, so it waits for the editor's Calculate grid button
      if (.not.r%iso%isgenerated(r%id)) return
      usegrid = all(r%iso%nptsxyz == 0) ! generated with no sampled grid = native grid

      ! decide whether the cached field samples and triangulations are
      ! stale: the quantity (another field or property, an expression
      ! edit, or the same field with new data: quant_stale), the MO,
      ! the applied grid, or a geometry change
      resample = r%iso%quant_stale(r%id)
      resample = resample .or. (r%iso%imosel_built /= r%iso%imosel)
      resample = resample .or. (r%iso%imoidx_built /= r%iso%imoidx)
      resample = resample .or. .not.r%iso%grid_isapplied(r%iso%nptsxyz_built,r%iso%iregion_built,&
         r%iso%rgn_x_built)
      resample = resample .or. (sysc(r%id)%timelastchange_geometry > r%iso%time_built)
      resample = resample .or. (.not.usegrid .and. .not.allocated(r%iso%ff))
      rebuild = resample
      do i = 1, r%iso%niso
         rebuild = rebuild .or. slot_stale(r%iso%slot(i))
      end do

      ! the domain the data cover and whether it is periodic: the native
      ! grid's own domain (partial grids span only part of the cell and
      ! never wrap), or the sampled box, its periodicities (mesh and
      ! field evaluation), and the endpoint-inclusive scaling, from the
      ! domain policy in iso_sampled_box
      if (usegrid) then
         associate(g => sys(r%id)%f(r%iso%fref%id)%grid)
           call g%get_domain(xmat,x0c,cmat)
           per0 = .not.c%ismolecule .and. .not.g%partial
           nd = g%n
         end associate
      else
         call r%iso%sampled_box(r%id,xmat,x0c,cmat,per0,pereval,okbox)
         nd = r%iso%nptsxyz
      end if

      ! a periodic mesh covers the cell the atoms are drawn in
      ! (display_cell_window), not necessarily the one at the origin: it
      ! is triangulated starting ioff grid points away; a new ioff
      ! re-triangulates every isosurface, without resampling
      ioff = 0
      if (per0) ioff = nint(display_cell_window(r%id,disp,r%disp) * real(nd,8))
      reoff = any(ioff /= r%iso%ioff_built)
      rebuild = rebuild .or. reoff

      ! re-triangulate the isosurfaces that are stale (all of them if the
      ! data were resampled); the others keep their meshes, so dragging
      ! one level does not re-triangulate the rest
      if (rebuild) then
         if (usegrid) then
            ! native grid: triangulate the grid values at their own
            ! resolution
            if (allocated(r%iso%ff)) deallocate(r%iso%ff)
            r%iso%outdomain = .false. ! native data needs no evaluation
            if (resample) &
               call r%iso%stamp_histogram(sys(r%id)%f(r%iso%fref%id)%grid%f)
            call triangulate(sys(r%id)%f(r%iso%fref%id)%grid%f,xmat,cmat,x0c,per0,resample .or. reoff,ioff)
         else
            ! sample on the applied grid
            if (.not.okbox) return ! degenerate applied region: draw nothing

            if (resample) then
               call r%iso%sample(r%id,r%iso%nptsxyz,r%iso%iregion_ap,r%iso%rgn_x_ap,&
                  r%iso%imosel,r%iso%imoidx,ff,r%iso%outdomain,okbox)
               call move_alloc(ff,r%iso%ff)
               call r%iso%stamp_histogram(r%iso%ff)
            end if
            call triangulate(r%iso%ff,xmat,cmat,x0c,per0,resample .or. reoff,ioff)
         end if
         r%iso%ioff_built = ioff
         ! each key is refreshed by the event it describes: these three
         ! answer "were the samples taken from this field, at this time?",
         ! and this block also runs for a rebuild that only re-triangulated
         r%iso%per0_built = per0
         if (resample) &
            call r%iso%stamp_built(r%id)
      end if

      ! periodicity: a periodic (whole-cell, non-partial, crystal) mesh
      ! is drawn once per cell -- the copies are exact periodic images
      ! and tile seamlessly -- with the same cell-count policy as the
      ! other representations. Regions, molecules, and partial-grid
      ! meshes draw a single copy, unless they belong to a point of the
      ! crystal (anchored): then they are drawn once per cell too, moved
      ! by the lattice vector that takes the point to the first cell
      ! drawn, where the atom loops draw an atom at it. The copies are
      ! lattice-translation
      ! offsets applied at draw time (per-copy uniform), so the geometry
      ! is stored and uploaded only once however many cells are shown.
      if (r%iso%per0_built) then
         call cell_copies(.true.,xrep)
      elseif (r%iso%anchored) then
         call cell_copies(.not.c%ismolecule,xrep,r%iso%xanchor)
      else
         call cell_copies(.false.,xrep)
      end if

      ! vertex colors: flat, or from the values of another field
      call color_slots()

      ! append the cached meshes to the draw list with their copy offsets
      do i = 1, r%iso%niso
         if (r%iso%slot(i)%mesh%nf == 0 .or. .not.r%iso%slot(i)%shown) cycle
         r%iso%slot(i)%mesh%rgb = r%iso%slot(i)%rgb
         r%iso%slot(i)%mesh%alpha = r%iso%slot(i)%alpha
         r%iso%slot(i)%mesh%xrep = xrep
         call dl_append(obj%msh,obj%nmsh,r%iso%slot(i)%mesh)
      end do

    end subroutine add_isosurface_meshes

    !> Whether isosurface s needs to be triangulated again: it never has
    !> been, or its level changed since it was. The single staleness test
    !> -- the gate below and triangulate's per-isosurface skip both use it.
    function slot_stale(s) result(stale)
      type(iso_slot), intent(in) :: s
      logical :: stale

      stale = .not.s%built .or. (s%isoval_built /= s%isoval)

    end function slot_stale

    !> Triangulate the isosurfaces of this object over the data ff
    !> (domain vectors xmat and their inverse cmat, Cartesian origin x0c,
    !> per0 = periodic data; the periodic meshes cover the cell that
    !> starts ioff grid points away). Only the isosurfaces whose level
    !> changed are rebuilt, unless force (the data itself changed, or
    !> ioff, so every mesh is stale).
    subroutine triangulate(ff,xmat,cmat,x0c,per0,force,ioff)
      use isosurfacemod, only: marching_cubes
      real*8, intent(in), contiguous :: ff(:,:,:)
      real*8, intent(in) :: xmat(3,3), cmat(3,3), x0c(3)
      logical, intent(in) :: per0, force
      integer, intent(in) :: ioff(3)

      integer :: i, nv, nf
      real*8, allocatable :: xv(:,:), nrm(:,:)
      integer, allocatable :: idx(:,:)

      do i = 1, r%iso%niso
         associate (s => r%iso%slot(i))
           if (.not.force .and. .not.slot_stale(s)) cycle
           call marching_cubes(int(shape(ff)),ff,xmat,cmat,s%isoval,per0,nv,xv,nrm,nf,idx,ioff)
           call save_mesh(s%mesh,nv,xv,nrm,nf,idx,x0c)
           s%isoval_built = s%isoval
           s%built = .true.
           s%imap_built = -1 ! new vertices: the map values belong to the old ones
           if (allocated(s%grp)) deallocate(s%grp) ! and the groups
           r%iso%ihighlight_built = -1 ! and so do the group colors
         end associate
      end do

    end subroutine triangulate

    !> Give every isosurface of this object its vertex colors: flat, or the
    !> values of another field through a colormap. Two stamped stages, so
    !> the expensive one runs only when it must: the map field is evaluated
    !> at the mesh vertices (only when the vertices or the field changed),
    !> and the values are turned into colors (only when the colormap, the
    !> range, or the values changed). Evaluating at the vertices rather
    !> than on the sampling grid is what makes this cheap: marching cubes
    !> emits one vertex per crossed edge, so there are one or two orders of
    !> magnitude fewer of them than there are grid points.
    subroutine color_slots()
      use systems, only: field_values_at
      integer :: i, j, nv
      integer*8 :: key
      logical :: doval, docol, goodmap
      real*8 :: lo, hi, vmin, vmax
      real(c_float) :: lut(3,iso_nlut)
      real*8, allocatable :: val(:)
      logical, allocatable :: vok(:)

      do i = 1, r%iso%niso
         associate (s => r%iso%slot(i))
           if (.not.s%built) cycle
           nv = s%mesh%nv

           goodmap = (nv > 0)
           if (goodmap) then
              if (s%imap_mode == iso_map_field) then
                 goodmap = s%mapref%ok(sys(r%id))
              elseif (s%imap_mode == iso_map_expr) then
                 goodmap = (len_trim(s%mapexpr) > 0)
              else
                 goodmap = .false.
              end if
           end if

           ! a flat isosurface with a producer-supplied grouping of the
           ! grid points: the highlighted group in rgbhl over the slot
           ! color (on a mapped one it goes over the map colors, below)
           if (allocated(r%iso%lbl) .and. nv > 0 .and. .not.goodmap) then
              if (r%iso%ihighlight > 0) then
                 call group_cache(s,nv)
                 if (allocated(s%mesh%rgbv)) then
                    if (size(s%mesh%rgbv,2) /= nv) deallocate(s%mesh%rgbv)
                 end if
                 if (.not.allocated(s%mesh%rgbv)) then
                    allocate(s%mesh%rgbv(3,nv))
                    s%mesh%rgbv = spread(s%rgb,2,nv)
                    r%iso%ihighlight_built = 0
                 end if
                 if (r%iso%ihighlight_built /= r%iso%ihighlight) then
                    do j = 1, nv
                       if (s%grp(j) == r%iso%ihighlight) then
                          s%mesh%rgbv(:,j) = r%iso%rgbhl
                       elseif (s%grp(j) == r%iso%ihighlight_built) then
                          s%mesh%rgbv(:,j) = s%rgb
                       end if
                    end do
                    r%iso%ihighlight_built = r%iso%ihighlight
                 end if
              elseif (allocated(s%mesh%rgbv)) then
                 ! nothing highlighted any more: back to the flat color
                 deallocate(s%mesh%rgbv)
                 r%iso%ihighlight_built = 0
              end if
              cycle
           end if

           ! nothing to color: a flat isosurface (the renderer repeats the
           ! mesh color, and dropping the array keeps it out of the
           ! per-frame draw-list copy) or an empty surface, whose values
           ! belong to the mesh it had before
           if (.not.goodmap) then
              if (allocated(s%mesh%rgbv)) deallocate(s%mesh%rgbv)
              if (allocated(s%mapval)) deallocate(s%mapval)
              if (allocated(s%mapok)) deallocate(s%mapok)
              s%mapoutdomain = .false.
              s%imap_built = -1
              s%mapexpr_built = ""
              cycle
           end if

           ! an expression that could not be evaluated on this mesh
           ! (no values, and its error) is not tried again until the
           ! expression, the fields or the mesh change
           key = map_key(s)
           if (s%imap_built == key .and. s%mapexpr_built == s%mapexpr .and. .not.allocated(s%mapval) .and.&
              len_trim(s%maperr) > 0) then
              if (allocated(s%mesh%rgbv)) deallocate(s%mesh%rgbv)
              cycle
           end if

           ! stage 1: the values that color the surface, at the vertices
           doval = (s%imap_built /= key)
           doval = doval .or. (s%mapexpr_built /= s%mapexpr)
           doval = doval .or. .not.allocated(s%mapval)
           if (.not.doval) doval = (size(s%mapval) /= nv)
           if (doval) then
              ! (the mesh vertices are in the Cartesian frame that the
              ! fields are evaluated in: save_mesh has already added the
              ! origin of the domain)
              if (s%imap_mode == iso_map_expr) then
                 call field_values_at(r%id,0,real(s%mesh%x(:,1:nv),8),val,vok,errmsg,expr=s%mapexpr)
              else
                 call field_values_at(r%id,s%mapref%id,real(s%mesh%x(:,1:nv),8),val,vok,errmsg)
              end if
              s%maperr = errmsg
              s%mapexpr_built = s%mapexpr
              s%imap_built = key
              if (.not.allocated(val)) then
                 ! an expression that cannot be evaluated: no colors, and
                 ! no values either (those it has are of another one)
                 if (allocated(s%mesh%rgbv)) deallocate(s%mesh%rgbv)
                 if (allocated(s%mapval)) deallocate(s%mapval)
                 if (allocated(s%mapok)) deallocate(s%mapok)
                 s%mapoutdomain = .false.
                 cycle
              end if
              call move_alloc(val,s%mapval)
              call move_alloc(vok,s%mapok)
              s%mapoutdomain = .not.all(s%mapok)
           end if

           ! the colormap and the range the values are mapped through. A map
           ! that has just been chosen suggests both from the values it finds
           ! on the surface: values of one sign get a sequential map over
           ! their own range, values that change sign a diverging one over a
           ! range symmetric about zero, so the neutral middle sits at zero.
           ! Both keep following the values until the user sets them (the
           ! editor asks for a fresh pass when auto is switched back on)
           if (doval .and. (s%icmap_auto .or. s%maprange_auto)) then
              vmin = 0d0
              vmax = 0d0
              if (any(s%mapok)) then
                 vmin = minval(s%mapval,mask=s%mapok)
                 vmax = maxval(s%mapval,mask=s%mapok)
              end if
              call colormap_auto(vmin,vmax,s%icmap,s%icmap_auto,s%maprange,s%maprange_auto)
           end if

           ! stage 2: the colors
           docol = doval
           docol = docol .or. .not.allocated(s%mesh%rgbv)
           if (.not.docol) docol = (size(s%mesh%rgbv,2) /= nv)
           docol = docol .or. (s%icmap_built /= s%icmap)
           docol = docol .or. any(s%maprange_built /= s%maprange)
           if (.not.docol .and. .not.allocated(r%iso%lbl)) cycle
           call iw_colormap_lut(s%icmap,lut)
           lo = min(s%maprange(1),s%maprange(2))
           hi = max(s%maprange(1),s%maprange(2))
           if (docol) then
              ! the per-vertex color array, reallocated only when the vertex
              ! count changed (a colormap or range edit recolors in place)
              if (allocated(s%mesh%rgbv)) then
                 if (size(s%mesh%rgbv,2) /= nv) deallocate(s%mesh%rgbv)
              end if
              if (.not.allocated(s%mesh%rgbv)) allocate(s%mesh%rgbv(3,nv))
              do j = 1, nv
                 s%mesh%rgbv(:,j) = map_color(s,j,lut,lo,hi)
              end do
              s%icmap_built = s%icmap
              s%maprange_built = s%maprange
              r%iso%ihighlight_built = 0
           end if

           ! stage 3: the highlighted group of the grid points over the
           ! map: only the vertices of the group that was highlighted and
           ! of the one that is now change
           if (allocated(r%iso%lbl)) then
              if (r%iso%ihighlight_built /= r%iso%ihighlight) then
                 call group_cache(s,nv)
                 do j = 1, nv
                    if (s%grp(j) == r%iso%ihighlight) then
                       s%mesh%rgbv(:,j) = r%iso%rgbhl
                    elseif (s%grp(j) == r%iso%ihighlight_built) then
                       s%mesh%rgbv(:,j) = map_color(s,j,lut,lo,hi)
                    end if
                 end do
                 r%iso%ihighlight_built = r%iso%ihighlight
              end if
           end if
         end associate
      end do

    end subroutine color_slots

    !> The color of vertex j of isosurface s from its map value, through
    !> the colormap lut over the range lo..hi (iso_rgb_invalid outside
    !> the map's domain).
    function map_color(s,j,lut,lo,hi) result(rgb)
      type(iso_slot), intent(in) :: s
      integer, intent(in) :: j
      real(c_float), intent(in) :: lut(3,iso_nlut)
      real*8, intent(in) :: lo, hi
      real(c_float) :: rgb(3)

      if (.not.s%mapok(j)) then
         rgb = iso_rgb_invalid
      else
         rgb = colormap_rgb(lut,lo,hi,s%mapval(j))
      end if

    end function map_color

    !> The group (r%iso%lbl) of each of the nv vertices of isosurface
    !> s, cached on the isosurface (s%grp) for this mesh and this
    !> generation of the labels: the nearest labeled grid point among
    !> the corners of the grid cell the vertex is in. The labels are on
    !> the grid the isosurface is built from: the data domain of the
    !> field on its native grid (a partial grid does not wrap), the
    !> cell otherwise.
    subroutine group_cache(s,nv)
      type(iso_slot), intent(inout) :: s
      integer, intent(in) :: nv

      integer :: j, k1, k2, k3, ilb, ibest, i0(3), ic(3), nl(3)
      real*8 :: xf(3), g(3), d, dbest, x2cd(3,3), x0c(3), c2xd(3,3)
      logical :: usedom, wrap

      if (allocated(s%grp)) then
         if (size(s%grp,1) == nv .and. s%grp_gen == r%iso%lblgen) return
         deallocate(s%grp)
      end if
      allocate(s%grp(nv))
      s%grp = 0
      s%grp_gen = r%iso%lblgen
      nl = shape(r%iso%lbl)
      if (any(nl < 1)) return

      usedom = all(r%iso%nptsxyz == 0) .and. iso_isgridfield(r%id,r%iso%fref%id)
      wrap = r%iso%per0_built
      if (usedom) call sys(r%id)%f(r%iso%fref%id)%grid%get_domain(x2cd,x0c,c2xd)

      do j = 1, nv
         ! the mesh vertex is Cartesian in the cell frame; the grid runs
         ! over its domain with point (i,j,k) at fractional (i-1)/n, so
         ! the grid coordinate of a point is one less than its index
         if (usedom) then
            xf = matmul(c2xd,real(s%mesh%x(:,j),8) - x0c)
         else
            xf = c%c2x(real(s%mesh%x(:,j),8))
         end if
         g = xf * real(nl,8)
         i0 = floor(g)

         ibest = 0
         dbest = huge(1d0)
         do k1 = 0, 1
            do k2 = 0, 1
               do k3 = 0, 1
                  if (wrap) then
                     ic = modulo(i0 + (/k1,k2,k3/),nl) + 1
                  else
                     ic = min(max(i0 + (/k1,k2,k3/),0),nl-1) + 1
                  end if
                  ilb = r%iso%lbl(ic(1),ic(2),ic(3))
                  if (ilb == 0) cycle
                  d = sum((g - real(i0 + (/k1,k2,k3/),8))**2)
                  if (d < dbest) then
                     dbest = d
                     ibest = ilb
                  end if
               end do
            end do
         end do
         s%grp(j) = ibest
      end do

    end subroutine group_cache

    !> Store a triangulation (nv vertices xv/nrm, nf triangles idx, all
    !> shifted by the domain origin x0c) into dl_mesh m in scene-ready
    !> form (c_float, 0-based indices).
    subroutine save_mesh(m,nv,xv,nrm,nf,idx,x0c)
      type(dl_mesh), intent(inout) :: m
      integer, intent(in) :: nv, nf
      real*8, intent(in) :: xv(:,:)
      real*8, intent(in) :: nrm(:,:)
      integer, intent(in) :: idx(:,:)
      real*8, intent(in) :: x0c(3)

      integer :: j

      m%nv = nv
      m%nf = nf
      if (allocated(m%x)) deallocate(m%x)
      allocate(m%x(3,nv))
      do j = 1, nv
         m%x(:,j) = real(xv(:,j) + x0c,c_float)
      end do
      m%nrm = real(nrm(:,1:nv),c_float)
      m%idx = int(idx(:,1:nf) - 1,c_int)

    end subroutine save_mesh

    !> Append a thin cylinder (a measurement segment/edge) from pa to pb,
    !> radius radv (bohr), solid or dashed.
    subroutine measure_segment(pa,pb,rgbc,radv,dashed,dashlenv)
      real*8, intent(in) :: pa(3), pb(3), radv, dashlenv
      real(c_float), intent(in) :: rgbc(3)
      logical, intent(in) :: dashed
      type(dl_cylinder) :: dcm
      dcm%x1 = real(pa,c_float)
      dcm%x2 = real(pb,c_float)
      dcm%x1delta = cmplx(0d0,0d0,kind=c_float_complex)
      dcm%x2delta = cmplx(0d0,0d0,kind=c_float_complex)
      dcm%r = real(radv,c_float)
      dcm%rgb = rgbc
      dcm%order = merge(0,1,dashed) ! 0 = dashed, 1 = solid
      dcm%dashlen = real(dashlenv,c_float)
      dcm%border = 0._c_float
      dcm%rgbborder = 0._c_float
      call dl_append(obj%cyl,obj%ncyl,dcm)
    end subroutine measure_segment

    !> Append a numeric label at the 3D position posc. If x2c is
    !> present, the label is oriented to run along the on-screen
    !> segment.
    subroutine measure_string(posc,rgbc,scalev,scalesystem,offset,str,x2c,orient)
      real*8, intent(in) :: posc(3), scalev, offset(2)
      logical, intent(in) :: scalesystem
      real(c_float), intent(in) :: rgbc(3)
      character(len=*), intent(in) :: str
      real*8, intent(in), optional :: x2c(3)
      logical, intent(in), optional :: orient
      type(dl_string) :: dsm
      logical :: doorient
      dsm%x = real(posc,c_float)
      if (r%owner == 0) then
         ! the label of measurement i (in the host loop), for the editor's picks
         dsm%repuid = r%uid
         dsm%item = i
      end if
      dsm%xdelta = cmplx(0d0,0d0,kind=c_float_complex)
      dsm%r = 0._c_float
      dsm%rgb = rgbc
      dsm%offset(1:2) = real(offset,c_float) ! in-plane (screen-relative) label offset (angstrom)
      dsm%offset(3) = 0._c_float
      dsm%depth = .false.
      ! size: scale with the system (scale-with-zoom, negative scale) or a
      ! constant on-screen size (fixedscreen clamps the reference so the label
      ! does not shrink to nothing on very large systems)
      if (scalesystem) then
         dsm%scale = real(-scalev,c_float)
         dsm%fixedscreen = .false.
      else
         dsm%scale = real(scalev,c_float)
         dsm%fixedscreen = .true.
      end if
      ! oriented label: run it along the segment only when a second point is
      ! given and orientation is on
      doorient = present(x2c)
      if (doorient .and. present(orient)) doorient = orient
      if (doorient) then
         dsm%oriented = .true.
         dsm%x2 = real(x2c,c_float)
      end if
      dsm%str = trim(str)
      call dl_append(obj%string,obj%nstring,dsm)
    end subroutine measure_string

    !> Append a double-sided filled triangle
    subroutine measure_triangle(pa,pb,pc,rgbc,alpha)
      real*8, intent(in) :: pa(3), pb(3), pc(3), alpha
      real(c_float), intent(in) :: rgbc(3)
      complex*16, parameter :: z3(3) = (0d0,0d0)
      ! front face, then back face (opposite winding) so it is visible from both sides
      call append_triangle(pa,pb,pc,z3,z3,z3,rgbc,alpha)
      call append_triangle(pa,pc,pb,z3,z3,z3,rgbc,alpha)
    end subroutine measure_triangle

    !> Append a filled rectangle for a dihedral half-plane. hb-hc is
    !> the shared (B-C) hinge; term is the terminal atom (A or D). The
    !> rectangle is the right-angled bounding box of {hb,hc,term} in
    !> the plane, with the hinge as one axis and the in-plane
    !> perpendicular (toward term) as the other, grown by the fraction
    !> ext on every side. Degenerate (collinear) planes are skipped.
    subroutine measure_plane_rect(hb,hc,term,ext,rgbc,alpha)
      real*8, intent(in) :: hb(3), hc(3), term(3), ext, alpha
      real(c_float), intent(in) :: rgbc(3)
      real*8 :: u(3), w(3), tv(3), lu, tu, tw, umin, umax, du, dw
      real*8 :: u0, u1, w0, w1, p1(3), p2(3), p3(3), p4(3)
      ! hinge axis
      u = hc - hb
      lu = norm2(u)
      if (lu < 1d-10) return
      u = u / lu
      ! in-plane axis perpendicular to the hinge, toward the terminal atom
      tv = term - hb
      tu = dot_product(tv,u)
      w = tv - tu * u
      tw = norm2(w)
      if (tw < 1d-10) return ! collinear triplet: zero-area plane
      w = w / tw
      ! bounding box of {hb=(0,0), hc=(lu,0), term=(tu,tw)} in the (u,w) frame at hb
      umin = min(0d0,lu,tu)
      umax = max(0d0,lu,tu)
      du = umax - umin
      dw = tw ! wmin = 0
      ! grow by ext on every side
      u0 = umin - ext*du
      u1 = umax + ext*du
      w0 = -ext*dw
      w1 = tw + ext*dw
      ! rectangle corners in cyclic order
      p1 = hb + u0*u + w0*w
      p2 = hb + u1*u + w0*w
      p3 = hb + u1*u + w1*w
      p4 = hb + u0*u + w1*w
      ! the two triangles of the quadrilateral p1-p2-p3-p4
      call measure_triangle(p1,p2,p3,rgbc,alpha)
      call measure_triangle(p1,p3,p4,rgbc,alpha)
    end subroutine measure_plane_rect

    !> Append a filled circular sector of radius radius at vertex vertexc,
    !> spanning from direction d1 to direction d2 (a fan of triangles).
    subroutine measure_sector(vertexc,d1,d2,radius,rgbc,alphav,radv,dashed,dashlenv)
      real*8, intent(in) :: vertexc(3), d1(3), d2(3), radius, alphav, radv, dashlenv
      real(c_float), intent(in) :: rgbc(3)
      logical, intent(in) :: dashed
      integer, parameter :: nfan = 24
      real*8 :: u1(3), u2(3), cosa, ang, sina, t, dcur(3), dnext(3), pcur(3), pnext(3)
      integer :: is
      u1 = d1 / max(norm2(d1),1d-30)
      u2 = d2 / max(norm2(d2),1d-30)
      cosa = max(min(dot_product(u1,u2),1d0),-1d0)
      ang = acos(cosa)
      if (ang < 1d-6 .or. radius < 1d-10) return
      sina = sin(ang)
      dcur = u1
      do is = 1, nfan
         t = dble(is) / dble(nfan)
         if (sina > 1d-12) then
            dnext = (sin((1d0-t)*ang)*u1 + sin(t*ang)*u2) / sina
         else
            dnext = u1
         end if
         ! filled fan triangle plus its outer-edge chord (arc points on the rim)
         pcur = vertexc + radius*dcur
         pnext = vertexc + radius*dnext
         call measure_triangle(vertexc,pcur,pnext,rgbc,alphav)
         call measure_segment(pcur,pnext,rgbc,radv,dashed,dashlenv)
         dcur = dnext
      end do
    end subroutine measure_sector

    !> Unit bisector of the two directions d1 and d2 (falls back to d1 if they
    !> are antiparallel).
    function measure_bisector(d1,d2) result(b)
      real*8, intent(in) :: d1(3), d2(3)
      real*8 :: b(3)
      b = d1 / max(norm2(d1),1d-30) + d2 / max(norm2(d2),1d-30)
      if (norm2(b) < 1d-10) b = d1
      b = b / max(norm2(b),1d-30)
    end function measure_bisector

    !> Jeffrey-Steiner hydrogen-bond strength classification of bond ib of cell
    !> atom i. Returns 0 if the contact is not an H-bond (skip it), or the
    !> strength class 1..3 (strong/moderate/weak). The geometry is
    !> translation-invariant, so this runs once per unique bond (zero-cell
    !> image) and the result is cached across periodic images.
    !> G. A. Jeffrey, An Introduction to Hydrogen Bonding, Oxford University Press, 1997
    !> T. Steiner, Angew. Chem. Intl. Ed. 41 (2002) 48, doi:10.1002/1521-3773(20020104)41:1<48::AID-ANIE48>3.0.CO;2-U
    function hbond_class(i,ib) result(cat)
      integer, intent(in) :: i, ib
      integer :: cat

      integer :: ineigh, hbzi, hbzn, hbhcel, hblv(3), hbacel, hbalv(3)
      integer :: hbdon, hbdc, hbac, hbib
      real*8 :: xhb_h(3), xhb_a(3), xhb_d(3), hbang, dd

      cat = 0
      ineigh = r%bonds%style%nstar(i)%idcon(ib)

      ! identify the H end (the other end is the acceptor); work in fractional
      ! coordinates with atom i in the zero cell
      hbzi = c%spc(c%atcel(i)%is)%z
      hbzn = c%spc(c%atcel(ineigh)%is)%z
      if (hbzi == 1) then
         hbhcel = i
         hblv = 0
         hbacel = ineigh
         hbalv = r%bonds%style%nstar(i)%lcon(:,ib)
      elseif (hbzn == 1) then
         hbhcel = ineigh
         hblv = r%bonds%style%nstar(i)%lcon(:,ib)
         hbacel = i
         hbalv = 0
      else
         return ! neither end is hydrogen: not an H-bond
      end if
      xhb_h = c%atcel(hbhcel)%x + hblv
      xhb_a = c%atcel(hbacel)%x + hbalv

      ! find the donor atom D in D-H...A
      hbdon = 0
      if (allocated(c%nstar)) then
         do hbib = 1, c%nstar(hbhcel)%ncon
            if (c%spc(c%atcel(&
               c%nstar(hbhcel)%idcon(hbib))%is)%z > 1) then
               hbdon = hbib
               exit
            end if
         end do
      end if
      if (hbdon == 0) return ! no donor atom: skip

      ! H...A distance class
      dd = c%distance(xhb_a,xhb_h)
      if (dd < r%bonds%hbond_dist(1)) then
         hbdc = 1
      elseif (dd < r%bonds%hbond_dist(2)) then
         hbdc = 2
      else
         hbdc = 3
      end if

      ! D-H...A angle class (the weaker of the two wins)
      xhb_d = c%atcel(c%nstar(hbhcel)%idcon(hbdon))%x +&
         hblv + c%nstar(hbhcel)%lcon(:,hbdon)
      hbang = c%angle(xhb_d,xhb_h,xhb_a) * 180d0 / pi
      if (hbang < hbond_angmin_def) return ! too bent to be a H-bond
      if (hbang >= r%bonds%hbond_ang(2)) then
         hbac = 1
      elseif (hbang >= r%bonds%hbond_ang(1)) then
         hbac = 2
      else
         hbac = 3
      end if
      cat = max(hbdc,hbac)

    end function hbond_class

    !> Append an opaque thin edge cylinder between cartesian points p and q
    !> (uses the host dcyl template for radius/color).
    subroutine append_edge(p,q)
      real*8, intent(in) :: p(3), q(3)

      dcyl%x1 = real(p,c_float)
      dcyl%x2 = real(q,c_float)
      call dl_append(obj%cyl,obj%ncyl,dcyl)

    end subroutine append_edge

    !> Draw one symmetry element of kind skind (symop_kind_plane/axis/point),
    !> with unit direction/normal sdir, rotation order sorder, passing through
    !> the cartesian-bohr point xel. If usecustom, everything is drawn in
    !> customrgb; otherwise planes and inversion centers use the default color
    !> and axes are colored by rotation order. The element is clipped to the
    !> box (host sebox): a plane becomes the polygon where it cuts the box and
    !> an axis the segment crossing it.
    subroutine draw_symmetry_element(skind,sdir,sorder,xel,usecustom,customrgb,stint)
      integer, intent(in) :: skind, sorder
      real*8, intent(in) :: sdir(3), xel(3)
      logical, intent(in) :: usecustom
      real(c_float), intent(in) :: customrgb(3)
      real*8, intent(in) :: stint(3)

      complex*16, parameter :: zz3(3) = (0d0,0d0)

      real*8 :: lx0(3), lxc(3), s1, s2, xa(3), xanch(3)
      real*8 :: xpt(3,elem_maxpt)
      real(c_float) :: rgbel(3)
      integer :: j1, j2, npt
      type(dl_sphere) :: dsph1
      logical :: ok, hastrans

      ! unit direction: the plane normal or the axis direction (cartesian)
      lx0 = sdir
      if (skind /= symop_kind_point) then
         if (norm2(lx0) < 1d-10) return
         lx0 = lx0 / norm2(lx0)
      end if

      ! a glide plane or a screw axis carries an intrinsic translation
      hastrans = any(stint /= 0d0)

      ! color: custom, or per-order for the axes, the glide color for a plane
      ! that translates, and the default otherwise
      rgbel = symelem_rgb_def
      if (usecustom) then
         rgbel = customrgb
      elseif (skind == symop_kind_axis) then
         if (sorder >= lbound(symelem_rgb_order,2) .and. sorder <= ubound(symelem_rgb_order,2)) then
            if (any(symelem_rgb_order(:,sorder) /= 0._c_float)) rgbel = symelem_rgb_order(:,sorder)
         end if
      elseif (skind == symop_kind_plane .and. hastrans) then
         rgbel = symelem_rgb_glide
      end if

      ! opaque thin-cylinder template (plane frame edges, axis shafts)
      dcyl%x1delta = cmplx(0d0,0d0,kind=c_float_complex)
      dcyl%x2delta = cmplx(0d0,0d0,kind=c_float_complex)
      dcyl%r = real(symelem_frame_radius,c_float)
      dcyl%alpha = 1._c_float
      dcyl%order = 1
      dcyl%border = 0._c_float
      dcyl%rgbborder = 0._c_float
      dcyl%rgb = rgbel

      if (skind == symop_kind_plane) then
         ! mirror/glide plane: the polygon where the plane cuts the box, as a
         ! translucent triangle fan with an opaque border frame; the clip
         ! returns the vertices already in order around the polygon
         call clip_plane_box(sebox,xel,lx0,ok,lxc,npt=npt,xpt=xpt)
         if (.not.ok) return
         xanch = lxc

         ! translucent fill
         do j1 = 2, npt-1
            call append_triangle(xpt(:,1),xpt(:,j1),xpt(:,j1+1),&
               zz3,zz3,zz3,rgbel,real(symelem_alpha,8))
         end do

         ! opaque border frame
         do j1 = 1, npt
            j2 = modulo(j1,npt) + 1
            call append_edge(xpt(:,j1),xpt(:,j2))
         end do
      elseif (skind == symop_kind_axis) then
         ! rotation/rotoinversion axis: an opaque shaft spanning the box.
         ! The radius grows with the rotation order so that coincident axes
         ! (e.g. 2 and -4 along [001]) are all visible.
         call clip_line_box(sebox,xel,lx0,ok,s1,s2)
         if (.not.ok) return
         xanch = xel + 0.5d0 * (s1 + s2) * lx0
         dcyl%r = real(symelem_axis_r(sorder),c_float)
         dcyl%x1 = real(xel + s1 * lx0,c_float)
         dcyl%x2 = real(xel + s2 * lx0,c_float)
         call dl_append(obj%cyl,obj%ncyl,dcyl)
      else
         ! inversion center: a small opaque sphere, if it is inside the box
         call clip_point_box(sebox,xel,ok)
         if (.not.ok) return
         dsph1 = dl_sphere(x=real(xel,c_float),r=real(symelem_point_radius,c_float),&
            rgb=rgbel,idx=0,xdelta=cmplx(0._c_float,0._c_float,c_float_complex),&
            border=0._c_float,rgbborder=0._c_float,alpha=1._c_float)
         call dl_append(obj%sph,obj%nsph,dsph1)
      end if

      ! the glide or screw translation, as an arrow along it
      if (hastrans) then
         xa = xanch
         if (skind == symop_kind_axis) &
            xa = xanch + (symelem_axis_r(sorder) + symelem_arrow_headr * symelem_arrow_radius) *&
            symelem_offdir(lx0)
         ! dashed, to tell the arrow from the element it belongs to
         call append_arrow(xa,xa + stint,rgbel,symelem_arrow_radius,symelem_arrow_headr,&
            arrow_headl_fraction(norm2(stint),symelem_arrow_headr * symelem_arrow_radius),.true.,&
            symelem_arrow_dashlen)
      end if

    end subroutine draw_symmetry_element

    !> Direction to lay the arrow of a screw axis along u out in
    function symelem_offdir(u) result(v)
      real*8, intent(in) :: u(3)
      real*8 :: v(3)

      integer :: imin

      imin = minloc(abs(u),1)
      v = 0d0
      v(imin) = 1d0
      v = v - dot_product(v,u) * u
      v = v / norm2(v)

    end function symelem_offdir

    !> Radius of the cylinder drawn for a rotation axis of order sorder: it
    !> grows with the order so that coincident axes are all visible.
    function symelem_axis_r(sorder) result(r)
      integer, intent(in) :: sorder
      real*8 :: r

      r = symelem_axis_radius * (1d0 + symelem_order_fat * (max(sorder,2) - 2))

    end function symelem_axis_r

    !> Arrow from x1 to x2 in color rgb, with shaft radius radv, arrowhead
    !> radius headr (in shaft radii) and arrowhead length headl (fraction of
    !> the arrow): a shaft up to the base of the head, dashed with period
    !> dashlenv if dashed, then the solid arrowhead cone, which dashing
    !> would make unreadable.
    subroutine append_arrow(x1,x2,rgb,radv,headr,headl,dashed,dashlenv)
      real*8, intent(in) :: x1(3), x2(3)
      real(c_float), intent(in) :: rgb(3)
      real*8, intent(in) :: radv, headr, headl, dashlenv
      logical, intent(in) :: dashed

      real*8 :: xbase(3)

      xbase = x1 + (1d0 - headl) * (x2 - x1)
      call measure_segment(x1,xbase,rgb,radv,dashed,dashlenv)
      if (headl * norm2(x2 - x1) > 1d-6) &
         call append_cone(xbase,x2,headr * radv,rgb)

    end subroutine append_arrow

    !> The arrow from x1 to x2 (a 3D shape) with each end that is on a
    !> drawn atom (it was snapped to its center) moved to the surface of
    !> that atom, in ya and yb, and its arrowhead length hl0 (a fraction
    !> of the arrow) scaled in hl so that the head keeps its length. The
    !> atom spheres are in obj already: the shapes are built after the
    !> rest of the scene. An arrow that would not reach out of its atoms
    !> is left as it is.
    subroutine arrow_to_atoms(x1,x2,hl0,ya,yb,hl)
      real*8, intent(in) :: x1(3), x2(3), hl0
      real*8, intent(out) :: ya(3), yb(3), hl
      real*8 :: u(3), len, ra, rb

      ya = x1
      yb = x2
      hl = hl0
      len = norm2(x2 - x1)
      ra = sphere_radius_at(x1,atoms=.true.)
      rb = sphere_radius_at(x2,atoms=.true.)
      if (ra + rb <= 0d0 .or. len - ra - rb < 1d-6) return
      u = (x2 - x1) / len
      ya = x1 + ra * u
      yb = x2 - rb * u
      hl = min(hl0 * len / (len - ra - rb),1d0)

    end subroutine arrow_to_atoms

    !> Radius of the largest sphere drawn centered at x (zero if there
    !> is none): an atom if atoms, an opaque sphere of any object
    !> otherwise.
    function sphere_radius_at(x,atoms) result(rr)
      real*8, intent(in) :: x(3)
      logical, intent(in) :: atoms
      real*8 :: rr
      integer :: j

      real*8, parameter :: eps = 1d-3

      rr = 0d0
      do j = 1, obj%nsph
         if (obj%sph(j)%ghost) cycle
         if (atoms .and. obj%sph(j)%idx(1) <= 0) cycle
         if (.not.atoms .and. obj%sph(j)%alpha < 1._c_float) cycle
         if (norm2(real(obj%sph(j)%x,8) - x) < eps) rr = max(rr,real(obj%sph(j)%r,8))
      end do

    end function sphere_radius_at

    !> Append a cone with its base center at x1 and its apex at x2, with base
    !> radius radv and color rgbc.
    subroutine append_cone(x1,x2,radv,rgbc)
      real*8, intent(in) :: x1(3), x2(3), radv
      real(c_float), intent(in) :: rgbc(3)

      type(dl_cylinder) :: dcc

      dcc%x1 = real(x1,c_float)
      dcc%x2 = real(x2,c_float)
      dcc%r = real(radv,c_float)
      dcc%rgb = rgbc
      call dl_append(obj%cone,obj%ncone,dcc)

    end subroutine append_cone


    !> Build a coordination polyhedron from nvv vertex positions xv
    !> (cartesian, bohr) around the center atom at xcen. Adds
    !> translucent triangular faces (color rgbf, opacity alphaf) and
    !> opaque edge cylinders (color rgbe, radius rade) to the draw
    !> lists. If the vertices are coplanar to within eps, a filled
    !> polygon is drawn instead of a 3D convex hull, but only if the
    !> center atom lies in the polygon plane (to within eps) and
    !> inside the polygon. Returns ok = .true. if anything was drawn,
    !> and in rin the inradius of the 3D polyhedron seen from the center
    !> atom (the distance to the nearest face; huge for a planar polygon,
    !> or if the center is not inside).
    subroutine build_polyhedron(xv,dv,nvv,xcen,rgbf,rgbe,alphaf,rade,eps,ok,rin)
      use iso_c_binding, only: c_float_complex
      use tools, only: triangulate_points
      integer, intent(in) :: nvv
      real*8, intent(in) :: xv(3,nvv)
      complex*16, intent(in) :: dv(3,nvv) ! per-vertex vibration deltas
      real*8, intent(in) :: xcen(3)
      real(c_float), intent(in) :: rgbf(3), rgbe(3)
      real*8, intent(in) :: alphaf, rade, eps
      logical, intent(out) :: ok
      real*8, intent(out) :: rin

      real*8, parameter :: edge_coplanar_cos = 0.9986d0 ! ~3 degrees
      real*8, parameter :: onedge_eps2 = 1d-12 ! squared in-plane distance to an edge (bohr^2)

      integer :: a, b, k, kk, ntri, nedge, ip, iq, e
      integer, allocatable :: itri(:,:), edgei(:,:), iord_(:)
      real*8, allocatable :: edgenrm(:,:), ang(:), uv(:,:)
      logical, allocatable :: edgekeep(:)
      real*8 :: cen0(3), nrm(3), dev, e1u(3), e2u(3), cc, nrm_a(3)
      real*8 :: xcd(3), u0, v0, edu, edv, edd, tt
      logical :: inside
      complex*16 :: dcen(3)
      integer :: ier
      type(dl_cylinder) :: dedge

      ok = .false.
      rin = huge(1d0)

      ! centroid (an interior reference point), best-fit plane unit normal, and
      ! the maximum out-of-plane deviation
      call plane_from_points(xv,nvv,cen0,nrm,dev)

      if (dev < eps .and. norm2(nrm) > 1d-10) then
         ! planar polygon: only drawn if the center atom is in the plane
         xcd = xcen - cen0
         if (abs(dot_product(xcd,nrm)) > eps) return

         ! order vertices by angle about the normal and fan-triangulate
         ! from the centroid
         e1u = xv(:,1) - cen0
         e1u = e1u - dot_product(e1u,nrm)*nrm
         if (norm2(e1u) < 1d-10) return
         e1u = e1u / norm2(e1u)
         e2u = cross(nrm,e1u)

         allocate(ang(nvv),iord_(nvv),uv(2,nvv))
         do k = 1, nvv
            uv(1,k) = dot_product(xv(:,k)-cen0,e1u) ! in-plane coordinates, reused below
            uv(2,k) = dot_product(xv(:,k)-cen0,e2u)
            ang(k) = atan2(uv(2,k),uv(1,k))
            iord_(k) = k
         end do
         call mergesort(ang,iord_,1,nvv)

         ! only drawn if the center atom is inside the polygon
         u0 = dot_product(xcd,e1u)
         v0 = dot_product(xcd,e2u)
         inside = .false.
         do k = 1, nvv
            a = iord_(k)
            b = iord_(mod(k,nvv)+1)

            ! distance from the projected center to this edge
            edu = uv(1,b) - uv(1,a)
            edv = uv(2,b) - uv(2,a)
            edd = edu*edu + edv*edv
            if (edd > 1d-20) then
               tt = min(max(((u0-uv(1,a))*edu + (v0-uv(2,a))*edv) / edd,0d0),1d0)
               if ((u0-uv(1,a)-tt*edu)**2 + (v0-uv(2,a)-tt*edv)**2 < onedge_eps2) then
                  inside = .true.
                  exit
               end if
            end if

            if ((uv(2,a) > v0) .neqv. (uv(2,b) > v0)) then
               if (u0 < uv(1,a) + (v0-uv(2,a))/(uv(2,b)-uv(2,a))*(uv(1,b)-uv(1,a))) inside = .not.inside
            end if
         end do
         if (.not.inside) return

         ! the fan apex sits at the centroid; animate it by the mean vertex delta
         dcen = 0d0
         do k = 1, nvv
            dcen = dcen + dv(:,k)
         end do
         dcen = dcen / nvv

         dedge%r = real(rade,c_float)
         dedge%rgb = rgbe
         do k = 1, nvv
            kk = mod(k,nvv) + 1
            call append_triangle(cen0,xv(:,iord_(k)),xv(:,iord_(kk)),&
               dcen,dv(:,iord_(k)),dv(:,iord_(kk)),rgbf,alphaf)
            dedge%x1 = real(xv(:,iord_(k)),c_float)
            dedge%x2 = real(xv(:,iord_(kk)),c_float)
            dedge%x1delta = cmplx(dv(:,iord_(k)),kind=c_float_complex)
            dedge%x2delta = cmplx(dv(:,iord_(kk)),kind=c_float_complex)
            call dl_append(obj%cylflat,obj%ncylflat,dedge)
         end do
         ok = .true.
         return
      end if

      ! 3D convex hull of the vertices, seen from the interior centroid
      call triangulate_points(cen0,xv,itri,ier)
      ntri = size(itri,2)
      if (ier /= 0 .or. ntri <= 0) return

      ! faces
      do a = 1, ntri
         call append_triangle(xv(:,itri(1,a)),xv(:,itri(2,a)),xv(:,itri(3,a)),&
            dv(:,itri(1,a)),dv(:,itri(2,a)),dv(:,itri(3,a)),rgbf,alphaf)
      end do

      ! edges: collect unique triangle edges and the adjacent-face normals;
      ! suppress edges shared by two near-coplanar triangles (triangulation
      ! diagonals across a flat polyhedron face)
      allocate(edgei(2,3*ntri),edgenrm(3,3*ntri),edgekeep(3*ntri))
      nedge = 0
      do a = 1, ntri
         nrm_a = cross(xv(:,itri(2,a))-xv(:,itri(1,a)),xv(:,itri(3,a))-xv(:,itri(1,a)))

         ! distance from the center to the plane of this face: the
         ! centroid is on the inner side of all faces, the center too if
         ! it is inside
         if (norm2(nrm_a) > 1d-10) then
            nrm_a = nrm_a / norm2(nrm_a)
            cc = dot_product(xv(:,itri(1,a)) - cen0,nrm_a)
            tt = dot_product(xv(:,itri(1,a)) - xcen,nrm_a)
            if (cc < 0d0) tt = -tt
            rin = min(rin,tt)
         end if
         do k = 1, 3
            ip = itri(k,a)
            iq = itri(mod(k,3)+1,a)
            if (ip > iq) then
               b = ip
               ip = iq
               iq = b
            end if
            e = 0
            do b = 1, nedge
               if (edgei(1,b) == ip .and. edgei(2,b) == iq) then
                  e = b
                  exit
               end if
            end do
            if (e == 0) then
               nedge = nedge + 1
               edgei(:,nedge) = (/ip,iq/)
               edgenrm(:,nedge) = nrm_a
               edgekeep(nedge) = .true.
            else
               cc = abs(dot_product(edgenrm(:,e),nrm_a))
               edgekeep(e) = (cc < edge_coplanar_cos)
            end if
         end do
      end do
      dedge%r = real(rade,c_float)
      dedge%rgb = rgbe
      do e = 1, nedge
         if (.not.edgekeep(e)) cycle
         dedge%x1 = real(xv(:,edgei(1,e)),c_float)
         dedge%x2 = real(xv(:,edgei(2,e)),c_float)
         dedge%x1delta = cmplx(dv(:,edgei(1,e)),kind=c_float_complex)
         dedge%x2delta = cmplx(dv(:,edgei(2,e)),kind=c_float_complex)
         call dl_append(obj%cylflat,obj%ncylflat,dedge)
      end do
      ! a center outside the polyhedron, or on one of its faces (to within
      ! the coplanarity tolerance, e.g. the metal of a square pyramid in
      ! its base) does not fit inside it
      if (rin <= eps) rin = huge(1d0)
      ok = .true.

    end subroutine build_polyhedron

    !> Append a translucent triangular face (vertices p1,p2,p3, cartesian bohr)
    !> with per-vertex vibration deltas d1,d2,d3.
    subroutine append_triangle(p1,p2,p3,d1,d2,d3,rgb_,alpha_)
      use iso_c_binding, only: c_float_complex
      real*8, intent(in) :: p1(3), p2(3), p3(3)
      complex*16, intent(in) :: d1(3), d2(3), d3(3)
      real(c_float), intent(in) :: rgb_(3)
      real*8, intent(in) :: alpha_
      type(dl_triangle) :: dtri

      dtri%x1 = real(p1,c_float)
      dtri%x2 = real(p2,c_float)
      dtri%x3 = real(p3,c_float)
      dtri%rgb = rgb_
      dtri%alpha = real(alpha_,c_float)
      dtri%x1delta = cmplx(d1,kind=c_float_complex)
      dtri%x2delta = cmplx(d2,kind=c_float_complex)
      dtri%x3delta = cmplx(d3,kind=c_float_complex)
      call dl_append(obj%triangle,obj%ntriangle,dtri)

    end subroutine append_triangle

    !> Append the sphere of cell atom iat at lattice translation ix,
    !> with this object's atom colors and radii (r%atoms%style), border,
    !> occupancy pie, and vibration displacement; also the molecule tint
    !> and radius scale if usemol. For the atoms another kind forces into
    !> the picture (polyhedra corners, bond path ends). If fitpoly,
    !> the sphere is shrunk to fit inside the polyhedron centered on it.
    subroutine append_forced_atom(iat,ix,usemol,fitpoly)
      integer, intent(in) :: iat
      integer, intent(in) :: ix(3)
      logical, intent(in) :: usemol
      logical, intent(in) :: fitpoly

      integer :: idc, imolc
      real(c_float) :: occa, piecuma(3), piergba(3,3)
      type(dl_sphere) :: ds

      idc = sysc(r%id)%attype_celatom_to_id(r%atoms%style%type,iat)
      ds%rgb = r%atoms%style%rgb(:,idc)
      ds%r = real(r%atoms%style%rad(idc),c_float)
      if (usemol) then
         imolc = c%idatcelmol(1,iat)
         ds%rgb = ds%rgb * r%mols%style%tint_rgb(:,imolc)
         ds%r = real(r%atoms%style%rad(idc) * r%mols%style%scale_rad(imolc),c_float)
      end if
      call mixpie(c%atcel(iat)%idx,occa,piecuma,piergba)
      ds%x = real(c%x2c(c%atcel(iat)%x + ix),c_float)
      ds%idx(1) = iat
      ds%idx(2:4) = ix
      ds%xdelta = cmplx(vibdelta(iat,ix),kind=c_float_complex)
      ds%border = real(r%atoms%border_size,c_float)
      ds%rgbborder = r%atoms%border_rgb
      ds%occ = occa
      ds%occ_empty_rgb = r%atoms%occ_empty_rgb
      ds%pie_cum = piecuma
      ds%pie_rgb = piergba
      ds%fitpoly = fitpoly
      call dl_append(obj%sph,obj%nsph,ds)

    end subroutine append_forced_atom

    !> Append the legend of this object: one row per shown atomic
    !> species with its text (r%legend%label) and its color in the atoms object
    !> ratoms (the color of its first cell atom), or the element color
    !> if there is no atoms object. Species with the same symbol and
    !> color share a row.
    subroutine append_legend()
      type(dl_legend) :: dleg
      integer :: is, iat, iz, k, idc
      character(len=legend_label_len) :: lbl
      real(c_float) :: rgbl(3)
      logical :: found

      dleg%corner = r%legend%corner
      dleg%h = real(legend_textheight * r%legend%scale,c_float)
      dleg%textrgb = r%legend%textrgb
      dleg%bgrgb = r%legend%bgrgb
      dleg%bgalpha = r%legend%bgalpha
      dleg%border = r%legend%border
      dleg%borderrgb = r%legend%borderrgb
      allocate(dleg%rgb(3,c%nspc),dleg%label(c%nspc))
      dleg%nrow = 0
      if (r%legend%nspc /= c%nspc) return
      do is = 1, c%nspc
         if (.not.r%legend%shown(is)) cycle
         lbl = r%legend%label(is)
         iz = c%spc(is)%z

         ! color: of the first cell atom of this species in the atoms object
         rgbl = ColorElement(:,max(min(iz,ubound(ColorElement,2)),0))
         ! (unless its atoms are colored by a property)
         if (present(ratoms)) then
            if (ratoms%atoms%style%isinit .and. ratoms%atoms%color_type /= atomcolor_atprop) then
               do iat = 1, c%ncel
                  if (c%atcel(iat)%is /= is) cycle
                  idc = sysc(r%id)%attype_celatom_to_id(ratoms%atoms%style%type,iat)
                  if (idc >= 1 .and. idc <= ratoms%atoms%style%ntype) &
                     rgbl = ratoms%atoms%style%rgb(:,idc)
                  exit
               end do
            end if
         end if

         ! skip the species already in the legend
         found = .false.
         do k = 1, dleg%nrow
            found = (dleg%label(k) == lbl .and. all(dleg%rgb(:,k) == rgbl))
            if (found) exit
         end do
         if (found) cycle
         dleg%nrow = dleg%nrow + 1
         dleg%label(dleg%nrow) = lbl
         dleg%rgb(:,dleg%nrow) = rgbl
      end do
      if (dleg%nrow > 0) call dl_append(obj%legend,obj%nlegend,dleg)

    end subroutine append_legend

    !> Append the scale bar of this object: its length in bohr, its
    !> placement, and its label: none, the user's text, or the length in
    !> the shortest decimal form and the unit.
    subroutine append_scalebar()
      use utils, only: string_nozeros
      type(dl_scalebar) :: dsb

      if (r%scalebar%value <= 0d0) return
      dsb%corner = r%scalebar%corner
      dsb%winpos = real(r%scalebar%winpos,c_float)
      dsb%len = real(r%scalebar%value * scaleunit_tobohr(r%scalebar%unit),c_float)
      ! the margins come from the text size; without text, the default size
      if (r%scalebar%showtext) then
         dsb%h = real(legend_textheight * r%scalebar%scale,c_float)
      else
         dsb%h = real(legend_textheight,c_float)
      end if
      dsb%width = real(r%scalebar%width,c_float)
      dsb%heads = r%scalebar%heads
      dsb%rgb = r%scalebar%rgb
      dsb%textrgb = r%scalebar%textrgb
      if (.not.r%scalebar%showtext) then
         dsb%label = ""
      elseif (r%scalebar%customtext) then
         dsb%label = trim(r%scalebar%text)
      else
         dsb%label = string_nozeros(r%scalebar%value,6) // " " // trim(scaleunit_symbol(r%scalebar%unit))
      end if
      call dl_append(obj%scalebar,obj%nscalebar,dsb)

    end subroutine append_scalebar

    !> Append the color bar of this object, for the object riso it
    !> shows (colorbar_rep): the colored isosurface of an isosurface
    !> object (colorbar_slot), the atoms of an atoms object colored
    !> by an atomic property, or a basin surface colored by a field or
    !> an expression. The bar has the colormap sampled from the
    !> low to the high end of the range, evenly spaced tick values, and
    !> the title: none, the user's text, or the field, the expression
    !> or the property the colors come from.
    subroutine append_colorbar()
      use utils, only: iw_colormap_lut
      type(dl_colorbar) :: dcb
      integer :: islot, k, nt, icmap
      real*8 :: lo, hi, v, step, vmax, maprange(2)

      ! the colormap, its range and the automatic title (the property,
      ! or the field or the expression the colors come from)
      if (.not.colorbar_hascolors(r%colorbar,riso)) return
      if (riso%type == reptype_atoms) then
         icmap = riso%atoms%icmap
         maprange = riso%atoms%maprange
         dcb%title = trim(riso%atoms%apname)
      elseif (riso%type == reptype_surface) then
         icmap = riso%surf%icmap
         maprange = riso%surf%maprange
         if (riso%flavor == repflavor_sigsurface) then
            dcb%title = "Electrostatic potential (a.u.)"
         elseif (riso%surf%imap_mode == iso_map_expr) then
            dcb%title = trim(riso%surf%mapexpr)
         else
            dcb%title = trim(sys(riso%id)%f(riso%surf%mapref%id)%name)
         end if
      else
         islot = colorbar_slot(r%colorbar,riso)
         associate(s => riso%iso%slot(islot))
           icmap = s%icmap
           maprange = s%maprange
           if (s%imap_mode == iso_map_expr) then
              dcb%title = trim(s%mapexpr)
           else
              dcb%title = trim(sys(riso%id)%f(s%mapref%id)%name)
           end if
         end associate
      end if
      lo = min(maprange(1),maprange(2))
      hi = max(maprange(1),maprange(2))
      allocate(dcb%rgb(3,colorbar_ncol))
      call iw_colormap_lut(icmap,dcb%rgb)

      ! no title, or the user's instead of the automatic one
      if (.not.r%colorbar%showtitle) then
         dcb%title = ""
      elseif (r%colorbar%customtitle) then
         dcb%title = trim(r%colorbar%title)
      end if
      ! the on-scene text buffer holds text_maxvert/6 glyphs: a long
      ! title (a field name can be a file path) is cut, without
      ! splitting a UTF-8 character
      if (len(dcb%title) > colorbar_title_max) then
         k = colorbar_title_max - 3
         do while (k > 1 .and. iachar(dcb%title(k+1:k+1)) >= 128 .and. iachar(dcb%title(k+1:k+1)) < 192)
            k = k - 1
         end do
         dcb%title = dcb%title(1:k) // "..."
      end if

      ! evenly spaced ticks, with the two ends; a degenerate range has one
      nt = max(min(r%colorbar%nticks,colorbar_nticks_max),2)
      if (hi - lo <= 1d-10 * max(abs(lo),abs(hi),1d-300)) nt = 1
      step = 0d0
      if (nt > 1) step = (hi - lo) / (nt - 1)
      vmax = max(abs(lo),abs(hi))
      dcb%ntick = nt
      allocate(dcb%tickpos(nt),dcb%ticklabel(nt))
      do k = 1, nt
         v = lo + (k-1) * step
         if (nt > 1) then
            dcb%tickpos(k) = real(k-1,c_float) / real(nt-1,c_float)
         else
            dcb%tickpos(k) = 0.5_c_float
         end if
         dcb%ticklabel(k) = colorbar_number(v,step,vmax)
      end do

      dcb%corner = r%colorbar%corner
      dcb%winpos = real(r%colorbar%winpos,c_float)
      dcb%vertical = r%colorbar%vertical
      dcb%length = real(r%colorbar%length,c_float)
      dcb%thick = real(r%colorbar%thick,c_float)
      dcb%h = real(legend_textheight * r%colorbar%scale,c_float)
      dcb%titleoff = real(r%colorbar%titleoff,c_float) * dcb%h
      dcb%textrgb = r%colorbar%textrgb
      dcb%border = r%colorbar%border
      dcb%borderrgb = r%colorbar%borderrgb
      call dl_append(obj%colorbar,obj%ncolorbar,dcb)

    end subroutine append_colorbar

    !> The text of the tick value v of a color bar whose ticks are step
    !> apart and whose largest absolute value is vmax: fixed point with
    !> as many decimals as the spacing needs, or exponential notation
    !> if the values are very large or very small or the spacing needs
    !> more than six decimals; there, the mantissa has as many digits
    !> as tell the ticks apart.
    function colorbar_number(v,step,vmax) result(str)
      use utils, only: string_nozeros
      real*8, intent(in) :: v, step, vmax
      character(len=:), allocatable :: str

      integer :: ndec

      ndec = 2
      if (step > 0d0) ndec = max(0,ceiling(-log10(step)) + 1)
      if (vmax >= 1d5 .or. (vmax < 1d-3 .and. vmax > 0d0) .or. ndec > 6) then
         ndec = 2
         if (step > 0d0 .and. vmax > 0d0) ndec = max(2,min(10,ceiling(log10(vmax/step)) + 1))
         str = string(v,'e',decimal=ndec)
      else
         ! a value that rounds to zero is written without a sign
         if (abs(v) < 0.5d0 * 10d0**(-ndec)) then
            str = "0"
         else
            str = string_nozeros(v,ndec)
         end if
      end if

    end function colorbar_number

    !> Vibration displacement of the periodic image of cell atom iat at
    !> lattice translation ix; zero if there is no selected mode (the phasors
    !> are not allocated). Uses the phasors precomputed in vibbase (mass, mode
    !> vector and atom-position phase); only the lattice-translation phase
    !> depends on the image.
    function vibdelta(iat,ix) result(dv)
      integer, intent(in) :: iat
      integer, intent(in) :: ix(3)
      complex*16 :: dv(3)

      dv = 0d0
      if (.not.allocated(vibbase)) return
      dv = vibbase(:,iat) * exp(img * tpi * dot_product(real(ix,8),c%vib%qpt(:,iqpt)))

    end function vibdelta

    ! Occupancy pie for the non-equivalent atom idx: occ1 is the first sector
    ! (representative occupancy); piecum = (t2,t3,ttot) cumulative sector
    ! boundaries and piergb = colors of sectors 2,3,4 for a mixed site (up to 4
    ! colored sectors, remainder grey). For a full/single-partial atom the extra
    ! sectors are zero-width. All defaults render exactly as the single-species
    ! sector path when the option is off or the atom is fully occupied.
    subroutine mixpie(idx,occ1,piecum,piergb)
      integer, intent(in) :: idx
      real(c_float), intent(out) :: occ1, piecum(3), piergb(3,3)

      integer :: k
      real(c_float) :: cum

      occ1 = 1._c_float
      piecum = 1._c_float
      piergb = 0._c_float
      if (.not.(r%atoms%occ_sectors .and. c%haveocc)) return

      ! haveocc guarantees %mix is allocated (one occupant for a single partial
      ! site, several for a mixed site). Draw the first maxpie occupants as
      ! colored sectors with cumulative boundaries, any remainder as grey; a
      ! single occupant leaves the extra sectors zero-width (see the shader).
      occ1 = real(c%at(idx)%mix%occ(1),c_float)
      cum = occ1
      do k = 2, maxpie
         if (c%at(idx)%mix%nocc >= k) then
            cum = cum + real(c%at(idx)%mix%occ(k),c_float)
            piergb(:,k-1) = ColorElement(:,c%spc(c%at(idx)%mix%is(k))%z)
         end if
         piecum(k-1) = cum
      end do

    end subroutine mixpie

    subroutine process_vacuum_uc_sticks(ix1,ix2,x1,x2,docycle)
      integer, intent(in) :: ix1(3), ix2(3)
      real*8, intent(out) :: x1(3), x2(3)
      logical, intent(out) :: docycle

      real*8 :: ucini(3), ucend(3)

      ! initialize
      docycle = .false.

      ! check whether this stick goes in the vacuum direction
      isvacdir = any((ix1 /= ix2) .and. isvac .and..not.all(isvac))

      ucini = real(ix1,8)
      ucend = real(ix2,8)
      if (isvacdir) then
         ! there is vacuum and this stick goes in the vacuum direction: cut it
         do j = 1, 3
            if (isvac(j)) then
               ucini(j) = c%vactop(j) - 1d0 - vacextension / c%aa(j)
               ucend(j) = c%vacbot(j) + vacextension / c%aa(j)
            end if
         end do
      elseif (any(isvac).and..not.all(isvac)) then
         ! there is vacuum and this stick does not go in the vacuum direction:
         ! remove it if "uc" has a 1 in that coordinate; shift it if it has 0 coordinate
         do j = 1, 3
            if (isvac(j)) then
               if (ix1(j) /= 0) then
                  docycle = .true.
                  return
               else
                  ucini(j) = 0.5d0 * (c%vactop(j) - 1d0 + c%vacbot(j))
                  ucend(j) = 0.5d0 * (c%vactop(j) - 1d0 + c%vacbot(j))
               end if
            end if
         end do
      end if

      ! stick ends (uoriginc = the cell origin shift, Cartesian)
      x1 = c%x2c(ucini) + uoriginc
      x2 = c%x2c(ucend) + uoriginc

    end subroutine process_vacuum_uc_sticks

    !> Emit the cylinder(s) for one bond from a center atom image to
    !> the neighbor image (ineigh,ixn). Cartesian endpoint x1 (bohr),
    !> color rgbcen, radius radcen, animation delta
    !> xdeltacen, and the final bond color bondrgb. icen/ib identify
    !> the center's neighbor-star entry.
    subroutine emit_bond(icen,ib,ixcen,ineigh,ixn,x1,rgbcen,radcen,xdeltacen,bondrgb)
      integer, intent(in) :: icen, ib, ixcen(3), ineigh, ixn(3)
      real*8, intent(in) :: x1(3), radcen
      real(c_float), intent(in) :: rgbcen(3), bondrgb(3)
      complex*16, intent(in) :: xdeltacen(3)

      integer :: iord, idaux
      real*8 :: x2(3), x0(3), dd, f1, f2, rad2
      complex*16 :: xdelta2(3), xdelta0(3)

      ! per-bond order: in "Calculated" mode (4) use the order stored in the
      ! connectivity (ordcon); otherwise use the fixed order
      if (r%bonds%order == 4) then
         iord = r%bonds%style%nstar(icen)%ordcon(ib)
      else
         iord = r%bonds%order
      end if

      ! other endpoint (Cartesian, bohr) and its animation delta
      x2 = c%atcel(ineigh)%x + ixn
      x2 = c%x2c(x2)
      xdelta2 = vibdelta(ineigh,ixn)

      ! fields shared by all cylinders of this bond
      dcyl%r = real(r%bonds%rad,c_float)
      dcyl%order = iord
      dcyl%border = real(r%bonds%border_size,c_float)
      dcyl%rgbborder = r%bonds%border_rgb
      dcyl%arvec = real(r%bonds%style%nstar(icen)%aromdir(:,ib),c_float)

      ! identity, for picking the bond in the view: the two atom images it
      ! joins, so a pick knows exactly which copy of the bond it hit
      dcyl%bidx(1) = icen
      dcyl%bidx(2:4) = ixcen
      dcyl%bidx(5) = ineigh
      dcyl%bidx(6:8) = ixn
      dcyl%brepord = r%bonds%order

      if (r%bonds%color_style == 0 .or. r%bonds%hbond_classify) then
         ! single cylinder with the bond color
         dcyl%x1 = real(x1,c_float)
         dcyl%x1delta = cmplx(xdeltacen,kind=c_float_complex)
         dcyl%x2 = real(x2,c_float)
         dcyl%x2delta = cmplx(xdelta2,kind=c_float_complex)
         dcyl%rgb = bondrgb
         call dl_append(obj%cyl,obj%ncyl,dcyl)
      else
         ! two half-cylinders, each colored like its end atom;
         ! the split point balances the two atomic radii
         idaux = sysc(r%id)%attype_celatom_to_id(r%atoms%style%type,ineigh)
         rad2 = r%atoms%style%rad(idaux) * r%mols%style%scale_rad(c%idatcelmol(1,ineigh))
         dd = norm2(x2 - x1)
         f1 = min(max((0.5d0 + 0.5d0 * (rad2 - radcen) / dd),0._c_float),1._c_float)
         f2 = 1._c_float - f1
         x0 = f1 * x1 + f2 * x2
         xdelta0 = f1 * xdeltacen + f2 * xdelta2

         dcyl%x1 = real(x1,c_float)
         dcyl%x1delta = cmplx(xdeltacen,kind=c_float_complex)
         dcyl%x2 = real(x0,c_float)
         dcyl%x2delta = cmplx(xdelta0,kind=c_float_complex)
         dcyl%rgb = rgbcen
         call dl_append(obj%cyl,obj%ncyl,dcyl)

         dcyl%x1 = real(x0,c_float)
         dcyl%x1delta = cmplx(xdelta0,kind=c_float_complex)
         dcyl%x2 = real(x2,c_float)
         dcyl%x2delta = cmplx(xdelta2,kind=c_float_complex)
         dcyl%rgb = r%atoms%style%rgb(:,idaux) * &
            r%mols%style%tint_rgb(:,c%idatcelmol(1,ineigh))
         call dl_append(obj%cyl,obj%ncyl,dcyl)
      end if

      ! drop the identity
      dcyl%bidx = 0

    end subroutine emit_bond

    subroutine check_lshown(i,i1,i2,i3)
      integer, intent(in) :: i, i1, i2, i3

      integer :: l, l1, l2, l3, u, u1, u2, u3
      logical, allocatable :: lshown_aux(:,:,:,:)

      if (i < lbound(lshown,1) .or. i > ubound(lshown,1) .or.&
         i1 < lbound(lshown,2) .or. i1 > ubound(lshown,2) .or.&
         i2 < lbound(lshown,3) .or. i2 > ubound(lshown,3) .or.&
         i3 < lbound(lshown,4) .or. i3 > ubound(lshown,4)) then
         l = min(i,lbound(lshown,1))
         u = max(i,ubound(lshown,1))
         l1 = min(i1,lbound(lshown,2))
         u1 = max(i1,ubound(lshown,2))
         l2 = min(i2,lbound(lshown,3))
         u2 = max(i2,ubound(lshown,3))
         l3 = min(i3,lbound(lshown,4))
         u3 = max(i3,ubound(lshown,4))
         allocate(lshown_aux(l:u,l1:u1,l2:u2,l3:u3))
         lshown_aux = .false.
         lshown_aux(lbound(lshown,1):ubound(lshown,1),lbound(lshown,2):ubound(lshown,2),&
            lbound(lshown,3):ubound(lshown,3),lbound(lshown,4):ubound(lshown,4)) = &
            lshown
         call move_alloc(lshown_aux,lshown)
      end if

    end subroutine check_lshown

    !> The surface of the region of the atomic properties that the
    !> object has, as a mesh: made from the results of the system
    !> every time (nothing is kept in the object), in the color and
    !> with the opacity of the object. In a crystal it is drawn once
    !> per cell, moved by the lattice vector that takes the position
    !> of the region to the first cell drawn, where the atom loops
    !> draw an atom at it (as an anchored isosurface). Nothing is
    !> drawn if the results do not have the region or its surface.
    subroutine append_surface()
      use systems, only: atprop_region_at, atprop_region_mesh
      integer :: ireg
      real*8, allocatable :: xv(:,:), xn(:,:), val(:)
      integer, allocatable :: idx(:,:)
      logical, allocatable :: vok(:)
      character(len=:), allocatable :: errmsg

      call surface_clear_drawn(r%surf)
      if (r%flavor == repflavor_sigsurface) then
         call append_sigsurface()
         return
      end if
      if (.not.r%surf%set) return
      ireg = atprop_region_at(r%id,r%surf%x)
      if (ireg == 0) return
      call atprop_region_mesh(r%id,ireg,xv,xn,idx,errmsg)
      if (len(errmsg) > 0) return

      ! the values of a field or an expression at the vertices, if
      ! they color the surface
      call surface_map_values(r,ireg,xv,val,vok)
      call emit_surface(xv,xn,idx,val,vok,.false.,.not.c%ismolecule,r%surf%x)

    end subroutine append_surface

    !> The sigma-holes of the atom that a sigma-hole surface has: the
    !> surface that was examined for them, which the sigma-holes of
    !> the system have as a mesh (nothing is kept in the object), in
    !> the color of the object or in those of the electrostatic
    !> potential on it, and a sphere at each sigma-hole, joined to the
    !> atom by a line. Nothing is drawn if the system has no
    !> sigma-holes of the atom for the geometry it has now.
    subroutine append_sigsurface()
      use systems, only: sysc, sighole_find
      integer :: ie, k, i
      real*8, allocatable :: val(:)
      logical, allocatable :: vok(:)
      real(c_float) :: rgb(3)
      type(dl_sphere) :: dsph

      ie = sighole_find(r%id,r%surf%iat)
      if (ie == 0) return
      associate(sg => sysc(r%id)%sighole(ie))
        ! the surface
        if (allocated(sg%xv)) then
           if (r%surf%imap_mode /= iso_map_color) then
              val = sg%val
              allocate(vok(size(val)))
              vok = .true.
           end if
           call emit_surface(sg%xv,sg%xn,sg%idx,val,vok,.true.,.false.)
        end if

        ! the sigma-holes
        if (.not.r%surf%markers) return
        do k = 1, size(sg%res,1)
           do i = 1, sg%res(k)%nhole
              rgb = sighole_rgb
              if (sg%res(k)%hole(i)%ms <= 0d0) rgb = sighole_rgb_neg
              dsph = dl_sphere(x=real(sg%res(k)%hole(i)%x,c_float),r=real(sighole_rad,c_float),rgb=rgb,&
                 idx=0,xdelta=cmplx(0._c_float,0._c_float,c_float_complex),&
                 border=real(atomborder_def,c_float),rgbborder=ColorAtomBorder_def,alpha=1._c_float,&
                 rim=.true.)
              call dl_append(obj%sph,obj%nsph,dsph)
              call measure_segment(sg%res(k)%x0,sg%res(k)%hole(i)%x,rgb,sighole_linerad,.false.,0d0)
           end do
        end do
      end associate

    end subroutine append_sigsurface

    !> Add to the draw lists the mesh of a surface object (vertices
    !> xv, unit normals xn, triangles idx): in the color of the
    !> object or, if val is allocated, in those of the values val at
    !> the vertices (the ones that vok says are there) through its
    !> colormap. With symrange, a range that follows the values is
    !> symmetric about zero. The copies of the mesh are those of
    !> cell_copies (percell, xanchor).
    subroutine emit_surface(xv,xn,idx,val,vok,symrange,percell,xanchor)
      real*8, intent(in) :: xv(:,:), xn(:,:)
      integer, intent(in) :: idx(:,:)
      real*8, allocatable, intent(in) :: val(:)
      logical, allocatable, intent(in) :: vok(:)
      logical, intent(in) :: symrange, percell
      real*8, intent(in), optional :: xanchor(3)

      type(dl_mesh) :: m
      logical :: autorange

      call save_mesh(m,size(xv,2),xv,xn,size(idx,2),idx,(/0d0,0d0,0d0/))
      m%rgb = r%surf%rgb
      m%alpha = real(r%surf%alpha,c_float)
      if (allocated(val)) then
         autorange = r%surf%maprange_auto
         if (symrange .and. autorange) then
            r%surf%maprange(2) = max(maxval(abs(val),mask=vok),tiny(1d0))
            r%surf%maprange(1) = -r%surf%maprange(2)
            autorange = .false.
         end if
         allocate(m%rgbv(3,size(val)))
         call colormap_colors(val,vok,r%surf%icmap,r%surf%icmap_auto,r%surf%maprange,autorange,m%rgbv)
         r%surf%mapped = .true.
         r%surf%mapoutdomain = .not.all(vok)
      end if
      call cell_copies(percell,m%xrep,xanchor)
      call dl_append(obj%msh,obj%nmsh,m)

    end subroutine emit_surface

    !> The offsets of the copies of a mesh (xrep of a dl_mesh): one
    !> per cell drawn, with the cell-count policy of the other objects
    !> (percell), or a single copy at zero. With xanchor (cryst.
    !> coords.), a point of the crystal that the mesh belongs to, the
    !> copies are moved by the lattice vector that takes the point to
    !> the first cell drawn, where the atom loops draw an atom at it.
    subroutine cell_copies(percell,xrep,xanchor)
      logical, intent(in) :: percell
      real(c_float), allocatable, intent(out) :: xrep(:,:)
      real*8, intent(in), optional :: xanchor(3)

      integer :: ncp(3), ish(3), i1, i2, i3, l

      ncp = 1
      ish = 0
      if (percell) then
         ncp = disp%ncells(r%disp)
         if (present(xanchor)) ish = -floor(xanchor - display_cell_window(r%id,disp,r%disp))
      end if
      allocate(xrep(3,product(ncp)))
      l = 0
      do i1 = 0, ncp(1)-1
         do i2 = 0, ncp(2)-1
            do i3 = 0, ncp(3)-1
               l = l + 1
               xrep(:,l) = real(c%x2c(real((/i1,i2,i3/) + ish,8)),c_float)
            end do
         end do
      end do

    end subroutine cell_copies

    !> The faces (translucent, fan-triangulated from their centroid)
    !> and the edges of the Wigner-Seitz cells, at the selected lattice
    !> points of the displayed cells plus the origin shift. A face or
    !> an edge shared by two cells is drawn once. The Brillouin zone is
    !> the same, with the reciprocal lattice points in its range.
    subroutine append_wscell()
      integer :: nf, nv, jf, jv, ia, ib, np, ip, nsel, mf, me, k
      integer, allocatable :: nside(:), iside(:,:), ipt(:,:)
      real*8, allocatable :: xv(:,:), xsel(:,:), fcen(:,:), emid(:,:), eend(:,:,:)
      integer, allocatable :: fcell(:), fidx(:)
      logical, allocatable :: keep(:)
      real*8 :: xo(3), rscale, mframe(3,3)
      logical :: isbz
      complex*16, parameter :: dzero(3) = (0d0,0d0)
      type(dl_cylinder) :: dedge

      isbz = (r%type == reptype_bz)
      call wscell_geometry(r%id,r%ws%lattice,nf,nv,nside,iside,xv,recip=isbz)
      if (nf <= 0) return

      ! the selected lattice points of the displayed cells (Brillouin
      ! zone: the reciprocal lattice points in its range, whose centering
      ! index is 1, the origin), and the frame they are drawn in
      if (isbz) then
         call recip_points(r%id,r%ws%lattice,r%ws%nrange,np,ipt)
         rscale = recip_scale(c)
         mframe = rscale * c%m_rx2rc
      else
         call lattice_points(r%id,r%ws%lattice,disp,r%disp,np,ipt)
         rscale = 1d0
         mframe = c%m_x2c
      end if
      allocate(xsel(3,np))
      nsel = 0
      do ip = 1, np
         xo = ipt(1:3,ip) + c%cen(:,ipt(4,ip))
         if (.not.wscell_isdrawn(r%ws,xo)) cycle
         nsel = nsel + 1
         xsel(:,nsel) = matmul(mframe,xo + r%ws%origin)
      end do
      if (nsel == 0) return

      ! faces: identified by their centroid
      if (r%ws%showfaces) then
         allocate(fcen(3,nsel*nf),fcell(nsel*nf),fidx(nsel*nf))
         mf = 0
         do ip = 1, nsel
            do jf = 1, nf
               if (nside(jf) < 3) cycle
               mf = mf + 1
               fcen(:,mf) = sum(xv(:,iside(1:nside(jf),jf)),2) / nside(jf) + xsel(:,ip)
               fcell(mf) = ip
               fidx(mf) = jf
            end do
         end do
         call unique_points(fcen,mf,keep)
         do k = 1, mf
            if (.not.keep(k)) cycle
            ip = fcell(k)
            jf = fidx(k)
            do jv = 1, nside(jf)
               ia = iside(jv,jf)
               ib = iside(mod(jv,nside(jf))+1,jf)
               call append_triangle(fcen(:,k),xv(:,ia)+xsel(:,ip),xv(:,ib)+xsel(:,ip),&
                  dzero,dzero,dzero,r%ws%rgb,r%ws%alpha)
            end do
         end do
      end if

      ! edges: identified by their midpoint
      if (r%ws%showedges) then
         k = sum(nside(1:nf))
         allocate(emid(3,nsel*k),eend(3,2,nsel*k))
         me = 0
         do ip = 1, nsel
            do jf = 1, nf
               do jv = 1, nside(jf)
                  ia = iside(jv,jf)
                  ib = iside(mod(jv,nside(jf))+1,jf)
                  me = me + 1
                  eend(:,1,me) = xv(:,ia) + xsel(:,ip)
                  eend(:,2,me) = xv(:,ib) + xsel(:,ip)
                  emid(:,me) = 0.5d0 * (eend(:,1,me) + eend(:,2,me))
               end do
            end do
         end do
         call unique_points(emid,me,keep)
         dedge%r = real(rscale * r%ws%edge_rad,c_float)
         dedge%rgb = r%ws%edge_rgb
         do k = 1, me
            if (.not.keep(k)) cycle
            dedge%x1 = real(eend(:,1,k),c_float)
            dedge%x2 = real(eend(:,2,k),c_float)
            call dl_append(obj%cylflat,obj%ncylflat,dedge)
         end do
      end if

    end subroutine append_wscell

    !> One sphere at each lattice point in the region drawn, carrying
    !> its identity (latidx: cell and centering vector) for the pick.
    !> The reciprocal lattice is the same, with the points in its range
    !> (latidx: h, k, l and 1).
    subroutine append_latvec()
      integer :: np, ip
      integer, allocatable :: ipt(:,:)
      type(dl_sphere) :: dlat
      real*8 :: xs(3), rscale, mframe(3,3)

      ! the points, and the frame they are drawn in (a reciprocal lattice
      ! point has centering index 1, the origin)
      if (r%type == reptype_reclat) then
         call recip_points(r%id,r%lv%lattice,r%lv%nrange,np,ipt)
         rscale = recip_scale(c)
         mframe = rscale * c%m_rx2rc
      else
         call lattice_points(r%id,r%lv%lattice,disp,r%disp,np,ipt,margin=r%lv%margin)
         rscale = 1d0
         mframe = c%m_x2c
      end if
      do ip = 1, np
         if (point_in_list(r%lv%hide,ipt(1:3,ip) + c%cen(:,ipt(4,ip)))) cycle
         xs = matmul(mframe,ipt(1:3,ip) + c%cen(:,ipt(4,ip)))
         dlat = dl_sphere(x=real(xs,c_float),r=real(rscale * r%lv%rad,c_float),&
            rgb=r%lv%rgb,idx=0,xdelta=cmplx(0._c_float,0._c_float,c_float_complex),&
            border=real(rscale * r%lv%border_size,c_float),rgbborder=r%lv%border_rgb,&
            alpha=real(r%lv%alpha,c_float),latidx=ipt(:,ip))
         if (r%lv%usecenrgb .and. ipt(4,ip) > 1) dlat%rgb = r%lv%cenrgb
         call dl_append(obj%sph,obj%nsph,dlat)
      end do

    end subroutine append_latvec

    !> A sphere and a label at each special k-point of the system
    !> (HPKOT; calculated once per geometry, sysc%skp), or at every
    !> symmetry-equivalent image of them in the first Brillouin zone if
    !> asked. The points hidden in the object are skipped, with their
    !> images. The spheres are not pickable.
    subroutine append_skpoints()
      integer :: i, j, np
      real*8 :: xs(3), rscale, mframe(3,3)
      type(dl_sphere) :: dsk
      logical, allocatable :: shown(:), shownimg(:)

      call sysc(r%id)%update_skpoints()
      associate(skp => sysc(r%id)%skp)
        if (.not.allocated(skp%lbl)) return
        rscale = recip_scale(c)
        mframe = rscale * c%m_rx2rc

        ! the points (and images) shown
        call skpoints_shown(r%skp%hide,skp%lbl,skp%xk,skp%xkeq,skp%ieq,shown,shownimg)
        np = size(skp%lbl,1)
        if (r%skp%equiv) np = size(skp%ieq,1)
        do i = 1, np
           if (r%skp%equiv) then
              if (.not.shownimg(i)) cycle
              j = skp%ieq(i)
              xs = matmul(mframe,skp%xkeq(:,i))
           else
              if (.not.shown(i)) cycle
              j = i
              xs = matmul(mframe,skp%xk(:,i))
           end if

           ! the sphere, carrying its identity (point and image) for the pick
           dsk = dl_sphere(x=real(xs,c_float),r=real(rscale * r%skp%rad,c_float),&
              rgb=r%skp%rgb,idx=0,xdelta=cmplx(0._c_float,0._c_float,c_float_complex),&
              border=real(rscale * r%skp%border_size,c_float),rgbborder=r%skp%border_rgb,&
              alpha=real(r%skp%alpha,c_float),kpidx=(/j,merge(i,0,r%skp%equiv)/))
           call dl_append(obj%sph,obj%nsph,dsk)

           ! the label
           if (r%skp%showlabels) &
              call append_kspace_label(xs,rscale * r%skp%rad,r%skp%label_scale,r%skp%label_const_size,&
              r%skp%label_rgb,r%skp%label_offset,hpkot_label(skp%lbl(j)))
        end do
      end associate

    end subroutine append_skpoints

    !> Append a label with text str at scene position xs, for a
    !> sphere of radius rad, with the label style scale, const_size
    !> (does not scale with the zoom), rgb and offset.
    subroutine append_kspace_label(xs,rad,scale,const_size,rgb,offset,str)
      real*8, intent(in) :: xs(3), rad, scale, offset(3)
      logical, intent(in) :: const_size
      real(c_float), intent(in) :: rgb(3)
      character(len=*), intent(in) :: str

      dstr%x = real(xs,c_float)
      dstr%xdelta = cmplx(0._c_float,0._c_float,c_float_complex)
      dstr%r = real(rad,c_float)
      dstr%rgb = rgb
      if (const_size) then
         dstr%scale = real(scale,c_float)
      else
         dstr%scale = real(-scale,c_float)
      end if
      dstr%offset = real(offset,c_float)
      dstr%str = str
      call dl_append(obj%string,obj%nstring,dstr)

    end subroutine append_kspace_label

    !> The k-path: an arrow from each point to the next (none into a
    !> point where the path breaks), with a sphere and a label at each
    !> point if asked. The arrows end on the surface of the largest
    !> sphere drawn at the point they go to, of this object or of the
    !> ones built before it (the special points), so the heads show:
    !> the k-paths are built after the rest of the scene. The points
    !> selected and under the mouse in the table of the editor are
    !> highlighted with a translucent sphere around them, in the
    !> selection and hover colors. Nothing here is pickable.
    subroutine append_kpath()
      integer :: i
      real*8 :: xs(3), xprev(3), rscale, mframe(3,3), rad, ptrad, headl, rsph, rprev, rsel, len, vis
      real(c_float) :: rgbahl(4)
      type(dl_sphere) :: dsk

      rscale = recip_scale(c)
      mframe = rscale * c%m_rx2rc
      xprev = 0d0
      rprev = 0d0
      associate(kp => r%kpath)
        rad = rscale * kp%rad
        ptrad = rscale * kp%ptrad
        do i = 1, kp%npt
           xs = matmul(mframe,kp%pt(i)%x)

           ! the radius of the largest opaque sphere at this point (zero
           ! if none)
           rsph = sphere_radius_at(xs,atoms=.false.)
           if (kp%showpts) rsph = max(rsph,ptrad)

           ! the highlight of the point under the mouse in the editor
           ! table (in the hover color), or else of the selected point
           ! (in the selection color): never smaller than the point
           ! sphere (shown or not) or an arrowhead, and always
           ! translucent: it does not hide the point, and it is not a
           ! sphere for the arrows of a later visit to end on
           if (i == kp%ihover .or. i == kp%isel) then
              rgbahl = merge(ColorHighlightScene,ColorHighlightSelectScene,i == kp%ihover)
              rsel = kpath_selscale * max(rsph,ptrad,kpath_headr * rad)
              dsk = dl_sphere(x=real(xs,c_float),r=real(rsel,c_float),&
                 rgb=rgbahl(1:3),idx=0,xdelta=cmplx(0._c_float,0._c_float,c_float_complex),&
                 border=0._c_float,rgbborder=0._c_float,alpha=min(rgbahl(4),kpath_selalpha))
              call dl_append(obj%sph,obj%nsph,dsk)
           end if

           ! the arrow from the previous point, if any of it shows
           ! between the two spheres; headl is the head length as a
           ! fraction of the arrow drawn, which stops at this sphere
           if (i > 1 .and. .not.kp%pt(i)%break) then
              len = norm2(xs - xprev)
              vis = len - rsph - rprev
              if (vis > 1d-6) then
                 headl = min(kpath_headl * kpath_headr * rad,0.5d0 * vis) / (len - rsph)
                 call append_arrow(xprev,xs - (rsph / len) * (xs - xprev),kp%rgb,rad,kpath_headr,&
                    headl,.false.,0d0)
              end if
           end if
           xprev = xs
           rprev = rsph

           if (kp%showpts) then
              dsk = dl_sphere(x=real(xs,c_float),r=real(ptrad,c_float),&
                 rgb=kp%rgb,idx=0,xdelta=cmplx(0._c_float,0._c_float,c_float_complex),&
                 border=0._c_float,rgbborder=0._c_float)
              call dl_append(obj%sph,obj%nsph,dsk)
           end if
           if (kp%showlabels .and. len_trim(kp%pt(i)%lbl) > 0) &
              call append_kspace_label(xs,ptrad,kp%label_scale,kp%label_const_size,&
              kp%label_rgb,kp%label_offset,hpkot_label(kp%pt(i)%lbl))
        end do
      end associate

    end subroutine append_kpath

    !> The twelve edges of the reciprocal cell (spanned by a*, b*, c*)
    !> at its origin, with a*, b*, c* in the axis colors if asked.
    subroutine append_reccell()
      integer :: i
      real*8 :: rscale, xa(3), xb(3), mframe(3,3)
      type(dl_cylinder) :: dedge

      rscale = recip_scale(c)
      mframe = rscale * c%m_rx2rc
      dedge%r = real(rscale * r%uc%radius,c_float)
      do i = 1, 12
         xa = matmul(mframe,r%uc%origin + real(uc(:,1,i),8))
         xb = matmul(mframe,r%uc%origin + real(uc(:,2,i),8))
         dedge%x1 = real(xa,c_float)
         dedge%x2 = real(xb,c_float)
         if (r%uc%coloraxes .and. i <= 3) then
            dedge%rgb = ColorAxes_def(:,i)
         else
            dedge%rgb = r%uc%rgb
         end if
         call dl_append(obj%cylflat,obj%ncylflat,dedge)
      end do

    end subroutine append_reccell

  end subroutine add_draw_elements

  !> Reset the per-path colors and radii of the gradient paths object
  !> to its global values, for the CP list of its field ifield in
  !> system isys (unallocated if the field has no paths). The values
  !> are kept if they are for the same field and the same CPs: the
  !> system's CP-list event also fires for changes to other fields and
  !> for console commands that change nothing.
  module subroutine gpaths_reset_paths(g,isys)
    use interfaces_glfw, only: glfwGetTime
    use systems, only: sys
    class(rep_gpaths), intent(inout) :: g
    integer, intent(in) :: isys

    integer :: n, i
    integer, allocatable :: ncnt(:)

    g%ptime = glfwGetTime()
    if (g%paths_ok(isys)) then
       associate(f => sys(isys)%f(g%fref%id))
         if (all(abs(g%pcpx - reshape((/(f%cpcel(n)%x,n=1,f%ncpcel)/),(/3,f%ncpcel/))) < 1d-8)) return
       end associate
    end if

    g%pfield = g%fref%id
    if (allocated(g%pcpx)) deallocate(g%pcpx)
    if (allocated(g%prgb)) deallocate(g%prgb)
    if (allocated(g%prad)) deallocate(g%prad)
    if (allocated(g%pshown)) deallocate(g%pshown)
    if (allocated(g%pfirst)) deallocate(g%pfirst)
    if (allocated(g%pcopy)) deallocate(g%pcopy)
    g%ihover = 0
    if (.not.field_has_cps(isys,g%fref%id,withpaths=.true.)) return
    associate(f => sys(isys)%f(g%fref%id), c => sys(isys)%c)
      allocate(g%pcpx(3,f%ncpcel),g%prgb(3,2,f%ncpcel),g%prad(2,f%ncpcel),g%pshown(2,f%ncpcel))
      g%pcpx = reshape((/(f%cpcel(n)%x,n=1,f%ncpcel)/),(/3,f%ncpcel/))

      ! the cell copies of each symmetry-unique CP, grouped
      allocate(g%pfirst(f%ncp+1),g%pcopy(f%ncpcel))
      g%pfirst = 0
      do n = 1, f%ncpcel
         g%pfirst(f%cpcel(n)%idx+1) = g%pfirst(f%cpcel(n)%idx+1) + 1
      end do
      g%pfirst(1) = 1
      do i = 1, f%ncp
         g%pfirst(i+1) = g%pfirst(i+1) + g%pfirst(i)
      end do
      allocate(ncnt(f%ncp))
      ncnt = 0
      do n = 1, f%ncpcel
         i = f%cpcel(n)%idx
         g%pcopy(g%pfirst(i)+ncnt(i)) = n
         ncnt(i) = ncnt(i) + 1
      end do
    end associate
    call g%fill_rgb()
    g%prad = g%rad
    g%pshown = .true.

  end subroutine gpaths_reset_paths

  !> Whether the per-path colors and radii of the gradient paths object
  !> are for a CP list of the size of its field's (system isys).
  module function gpaths_paths_ok(g,isys) result(ok)
    use systems, only: sys
    class(rep_gpaths), intent(in) :: g
    integer, intent(in) :: isys
    logical :: ok

    ok = allocated(g%prgb) .and. (g%pfield == g%fref%id)
    if (ok) ok = field_has_cps(isys,g%fref%id,withpaths=.true.)
    if (ok) ok = (size(g%prad,2) == sys(isys)%f(g%fref%id)%ncpcel)

  end function gpaths_paths_ok

  !> The atom at the end of path j of cell CP icp of the gradient paths
  !> object's field (system isys): its cell atom iat and lattice vector
  !> lvec, in the frame of the main image of the CP; iat = 0 if the path
  !> does not end at a nucleus. The nuclear cell CPs are the cell atoms,
  !> in order (cpcel(k) is atcel(k)).
  module subroutine gpaths_path_end(g,isys,icp,j,iat,lvec)
    use systems, only: sys
    class(rep_gpaths), intent(in) :: g
    integer, intent(in) :: isys, icp, j
    integer, intent(out) :: iat
    integer, intent(out) :: lvec(3)

    integer :: iend

    iat = 0
    lvec = 0
    associate(f => sys(isys)%f(g%fref%id))
      iend = f%cpcel(icp)%ipath(j)
      if (iend < 1 .or. iend > sys(isys)%c%ncel) return
      iat = iend
      lvec = f%cpcel(icp)%ilvec(:,j)
    end associate

  end subroutine gpaths_path_end

  !> Give every path of object g, bond paths and all the copies of the
  !> traced groups, the global color (color) and/or radius (radius).
  module subroutine gpaths_apply_style(g,color,radius)
    class(rep_gpaths), intent(inout) :: g
    logical, intent(in) :: color, radius

    integer :: i

    if (color) call g%fill_rgb()
    if (radius .and. allocated(g%prad)) g%prad = g%rad
    do i = 1, g%ntrace
       associate(t => g%trace(i))
         if (color) then
            t%rgb = g%rgb
            if (allocated(t%crgb)) t%crgb = spread(t%rgb,2,size(t%crgb,2))
         end if
         if (radius) then
            t%rad = g%rad
            if (allocated(t%crad)) t%crad = t%rad
         end if
       end associate
    end do

  end subroutine gpaths_apply_style

  !> Set the color of every bond path to the global color.
  module subroutine gpaths_fill_rgb(g)
    class(rep_gpaths), intent(inout) :: g

    integer :: k

    if (.not.allocated(g%prgb)) return
    do k = 1, 3
       g%prgb(k,:,:) = g%rgb(k)
    end do

  end subroutine gpaths_fill_rgb

  !> Append the traced gradient path group t to the gradient paths
  !> object g. t is left undefined (its paths are moved).
  module subroutine gpaths_add_trace(g,t)
    class(rep_gpaths), intent(inout) :: g
    type(gpaths_trace), intent(inout) :: t

    type(gpaths_trace), allocatable :: aux(:)
    integer :: i

    if (t%uid == 0) t%uid = new_uid()
    allocate(aux(g%ntrace+1))
    do i = 1, g%ntrace
       call move_trace(g%trace(i),aux(i))
    end do
    call move_trace(t,aux(g%ntrace+1))
    call move_alloc(aux,g%trace)
    g%ntrace = g%ntrace + 1

  end subroutine gpaths_add_trace

  !> Remove the traced gradient path group it from object g.
  module subroutine gpaths_remove_trace(g,it)
    class(rep_gpaths), intent(inout) :: g
    integer, intent(in) :: it

    integer :: i

    if (it < 1 .or. it > g%ntrace) return
    do i = it, g%ntrace-1
       call move_trace(g%trace(i+1),g%trace(i))
    end do
    g%trace(g%ntrace) = gpaths_trace()
    g%ntrace = g%ntrace - 1
    g%thover = 0

  end subroutine gpaths_remove_trace

  !> Remove all the traced gradient path groups of object g.
  module subroutine gpaths_drop_traces(g)
    class(rep_gpaths), intent(inout) :: g

    if (allocated(g%trace)) deallocate(g%trace)
    g%ntrace = 0
    g%thover = 0

  end subroutine gpaths_drop_traces

  !> Move the paths of the traced groups of object g into cache, with
  !> their label and number of paths (the groups keep their recipe,
  !> style, and traced flag).
  module subroutine gpaths_cache_take(g,cache)
    class(rep_gpaths), intent(inout) :: g
    type(gpaths_cache), intent(inout) :: cache

    integer :: i

    if (allocated(cache%t)) deallocate(cache%t)
    allocate(cache%t(g%ntrace))
    do i = 1, g%ntrace
       cache%t(i)%uid = g%trace(i)%uid
       cache%t(i)%traced = g%trace(i)%traced
       cache%t(i)%nsite = g%trace(i)%nsite
       cache%t(i)%npath = g%trace(i)%npath
       if (allocated(g%trace(i)%label)) cache%t(i)%label = g%trace(i)%label
       if (allocated(g%trace(i)%site)) call move_alloc(g%trace(i)%site,cache%t(i)%site)
    end do

  end subroutine gpaths_cache_take

  !> Give each traced group of object g the paths of the group with the
  !> same uid in cache (moved); a group without them is traced again
  !> when the object is next updated.
  module subroutine gpaths_cache_put(g,cache)
    class(rep_gpaths), intent(inout) :: g
    type(gpaths_cache), intent(inout) :: cache

    integer :: i, j

    do i = 1, g%ntrace
       g%trace(i)%traced = .false.
       g%trace(i)%nsite = 0
       if (allocated(g%trace(i)%site)) deallocate(g%trace(i)%site)
       ! a group not in the cache keeps its per-copy style (cshown,
       ! crgb, crad) for the next trace
       if (.not.allocated(cache%t)) cycle
       j = findloc(cache%t(:)%uid,g%trace(i)%uid,1)
       if (j == 0) cycle
       if (.not.allocated(cache%t(j)%site)) cycle
       call move_alloc(cache%t(j)%site,g%trace(i)%site)
       g%trace(i)%nsite = cache%t(j)%nsite
       g%trace(i)%npath = cache%t(j)%npath
       if (allocated(cache%t(j)%label)) g%trace(i)%label = cache%t(j)%label
       g%trace(i)%traced = cache%t(j)%traced
       call g%trace(i)%fill_copies()
    end do
    if (allocated(cache%t)) deallocate(cache%t)

  end subroutine gpaths_cache_put

  !> Whether the traced gradient path groups of object g (system isys)
  !> are stale: the field, its data, the geometry, or the CP list of
  !> the field changed since they were traced. Groups not traced yet
  !> (read from a scene file) are not stale.
  module function gpaths_traces_stale(g,isys) result(stale)
    use systems, only: sys, sysc
    class(rep_gpaths), intent(in) :: g
    integer, intent(in) :: isys
    logical :: stale

    stale = .false.
    if (g%ntrace == 0) return
    if (.not.any(g%trace(1:g%ntrace)%traced)) return
    stale = (g%tfield /= g%fref%id)
    if (.not.stale) stale = (sys(isys)%field_cuid(g%fref%id) /= g%tcuid)
    if (.not.stale) stale = (sysc(isys)%rev_geometry /= g%trev)
    if (.not.stale) stale = (sysc(isys)%timelastchange_cplist > g%ttime)

  end function gpaths_traces_stale

  !> Append to seeds the seeds of the paths of trace t from a site at
  !> x (crystallographic) on field ifield of system isys: from the
  !> point (point kind), or from the CP of type typ there following the
  !> recipe. Returns a non-empty errmsg on error (no seeds added).
  module subroutine gpaths_trace_make_seeds(t,isys,ifield,x,typ,seeds,errmsg)
    use systems, only: sys
    use flux, only: flux_seed, flux_seeds_point, flux_seeds_sphere, flux_seeds_axis
    use global, only: prunedist
    class(gpaths_trace), intent(in) :: t
    integer, intent(in) :: isys, ifield
    real*8, intent(in) :: x(3)
    integer, intent(in) :: typ
    type(flux_seed), allocatable, intent(inout) :: seeds(:)
    character(len=:), allocatable, intent(out) :: errmsg

    integer :: ircp, iup
    real*8 :: xc(3)

    errmsg = ""
    xc = sys(isys)%c%x2c(x)
    if (t%kind == gtrace_point) then
       call flux_seeds_point(xc,t%iup,seeds)
    elseif (t%kind == gtrace_sphere) then
       call flux_seeds_sphere(xc,merge(-1,1,typ == -3),t%ntheta,t%nphi,seeds)
    else
       ircp = merge(1,-1,typ == -1)
       if (t%kind == gtrace_rings .or. t%iup == gtrace_axis_axial) then
          iup = ircp
       elseif (t%iup == gtrace_axis_plane) then
          iup = -ircp
       else
          iup = 0
       end if
       call flux_seeds_axis(sys(isys)%f(ifield),xc,ircp,iup,t%npts,t%method,seeds,prunedist,errmsg)
       ! only one of the two axial paths (the first two seeds)
       if (iup == ircp .and. t%ipath > 0 .and. allocated(seeds)) then
          if (size(seeds,1) >= t%ipath) seeds = seeds(t%ipath:t%ipath)
       end if
    end if
    if (.not.allocated(seeds)) allocate(seeds(0))

  end subroutine gpaths_trace_make_seeds

  !> Count the copies of all the sites of group t, and if their number
  !> changed, give each the style of the group (rgb, rad, shown): that
  !> of its first old copy, shown if any was, if it had copies.
  module subroutine gpaths_trace_fill_copies(t)
    class(gpaths_trace), intent(inout) :: t

    integer :: n

    n = 0
    if (allocated(t%site)) n = sum(t%site(1:t%nsite)%ncopy)
    if (allocated(t%cshown)) then
       if (size(t%cshown,1) == n) return
       if (size(t%cshown,1) > 0) then
          t%shown = any(t%cshown)
          t%rgb = t%crgb(:,1)
          t%rad = t%crad(1)
       end if
       deallocate(t%crgb,t%crad,t%cshown)
    end if
    t%ncopy = n
    allocate(t%crgb(3,n),t%crad(n),t%cshown(n))
    t%crgb = spread(t%rgb,2,n)
    t%crad = t%rad
    t%cshown = t%shown

  end subroutine gpaths_trace_fill_copies

  !> Trace the gradient paths of group t with the field of object g
  !> (system isys), following its recipe; also set its label and number
  !> of paths. The paths of a CP seed are traced from its
  !> symmetry-unique CP and carried to the cell copies (all of them if
  !> t%sym, else the one at t%x) by the operations of the CP list; those
  !> of a point, to the symmetry-equivalent points if t%sym. On error,
  !> errmsg is not empty and t is not traced. If abortable, a cancel
  !> (abort_poll) skips the paths not yet traced (the caller then
  !> discards t).
  module subroutine gpaths_run_trace(g,isys,t,errmsg,abortable)
    use interfaces_glfw, only: glfwGetTime
    use systems, only: sys, sysc
    use flux, only: flux_seed, flux_path, flux_trace
    use global, only: prunedist
    use tools_io, only: string
    class(rep_gpaths), intent(inout) :: g
    integer, intent(in) :: isys
    type(gpaths_trace), intent(inout) :: t
    character(len=:), allocatable, intent(out) :: errmsg
    logical, intent(in), optional :: abortable

    real*8, parameter :: eps_cp = 1d-4 ! distance to identify the seed CP (bohr)
    real*8, parameter :: eps_end = 1d-2 ! distance from the end of a path to a CP (bohr)

    integer :: ifield, icel, i, n, typ
    real*8 :: xl(3)
    character(len=:), allocatable :: str

    errmsg = ""
    t%traced = .false.
    t%nsite = 0
    if (allocated(t%site)) deallocate(t%site)
    ifield = g%fref%id
    if (.not.sys(isys)%goodfield(ifield)) then
       errmsg = "The field is not available"
       return
    end if

    associate(f => sys(isys)%f(ifield), c => sys(isys)%c)
      ! the seed CP, by position
      icel = 0
      typ = 0
      if (t%kind == gtrace_sphere .or. t%kind == gtrace_axis) then
         icel = f%identify_cp(t%x,eps_cp)
         if (icel <= 0) then
            errmsg = "The seed critical point is not in the list of the field"
            return
         end if
         typ = f%cpcel(icel)%typ
      end if

      select case (t%kind)
      case (gtrace_point)
         allocate(t%site(1))
         t%nsite = 1
         t%site(1)%x = t%x
         call point_copies(t%site(1))
         call trace_site(t%site(1))
         if (len(errmsg) > 0) return
         ! the point as in the form: fractional, or Cartesian Å (molecules)
         xl = t%x
         if (c%ismolecule) xl = (c%x2c(t%x) + c%molx0) * bohrtoa
         str = "Point (" // string(xl(1),'f',decimal=4) // "," // string(xl(2),'f',decimal=4) //&
            "," // string(xl(3),'f',decimal=4) // "), "
         if (t%iup == 0) then
            str = str // "up and down"
         else
            str = str // trim(merge("up  ","down",t%iup > 0))
         end if

      case (gtrace_sphere)
         if (typ /= -3 .and. typ /= 3) then
            errmsg = "The seed of a sphere of paths must be a nuclear or cage critical point"
            return
         end if
         allocate(t%site(1))
         t%nsite = 1
         call cp_site(t%site(1),icel)
         if (len(errmsg) > 0) return
         str = "sphere " // string(t%ntheta) // "x" // string(t%nphi)

      case (gtrace_axis)
         if (typ /= -1 .and. typ /= 1) then
            errmsg = "The seed of axial and plane paths must be a bond or ring critical point"
            return
         end if
         allocate(t%site(1))
         t%nsite = 1
         call cp_site(t%site(1),icel)
         if (len(errmsg) > 0) return
         ! bond paths and interatomic surface (BCP), ring paths and
         ! interring surface (RCP)
         select case (t%iup)
         case (gtrace_axis_axial)
            str = merge("bond path","ring path",typ == -1)
            if (t%ipath == 0) str = str // "s"
         case (gtrace_axis_plane)
            str = merge("IAS plane","ICS plane",typ == -1)
         case default
            str = merge("bond paths and IAS plane","ring paths and ICS plane",typ == -1)
         end select

      case (gtrace_rings)
         ! one site per symmetry-unique RCP, at its first cell copy
         n = count(f%cp(c%nneq+1:f%ncp)%typ == 1)
         if (n == 0) then
            errmsg = "The field has no ring critical points"
            return
         end if
         allocate(t%site(n))
         t%nsite = 0
         do i = c%nneq+1, f%ncp
            if (f%cp(i)%typ /= 1) cycle
            t%nsite = t%nsite + 1
            call cp_site(t%site(t%nsite),findloc(f%cpcel(1:f%ncpcel)%idx,i,1))
            if (len(errmsg) > 0) return
         end do
         str = "Ring paths (" // string(t%nsite) // " RCPs)"
      end select

      ! the number of drawn paths
      t%npath = sum(t%site(1:t%nsite)%npath * t%site(1:t%nsite)%ncopy)
      t%label = str
      call t%fill_copies()
    end associate

    t%traced = .true.
    g%tfield = ifield
    g%tcuid = sys(isys)%field_cuid(ifield)
    g%trev = sysc(isys)%rev_geometry
    g%ttime = glfwGetTime()

  contains

    !> Fill site s for the CP seed at cell CP icel: traced from its
    !> symmetry-unique CP, with copies at the cell CPs of the same
    !> symmetry-unique CP (all of them if t%sym, else only icel).
    subroutine cp_site(s,icel)
      type(gpaths_site), intent(inout) :: s
      integer, intent(in) :: icel

      integer :: k, n

      associate(f => sys(isys)%f(ifield), c => sys(isys)%c)
        s%icp = f%cpcel(icel)%idx
        s%x = f%cp(s%icp)%x
        n = count(f%cpcel(1:f%ncpcel)%idx == s%icp)
        if (.not.t%sym) n = 1
        s%ncopy = n
        allocate(s%cop(3,4,n),s%icel(n))
        n = 0
        do k = 1, f%ncpcel
           if (f%cpcel(k)%idx /= s%icp) cycle
           if (.not.t%sym .and. k /= icel) cycle
           n = n + 1
           s%icel(n) = k
           s%cop(:,1:3,n) = c%rotm(:,1:3,f%cpcel(k)%ir)
           s%cop(:,4,n) = c%rotm(:,4,f%cpcel(k)%ir) + c%cen(:,f%cpcel(k)%ic) + f%cpcel(k)%lvec
        end do
      end associate
      call trace_site(s)

    end subroutine cp_site

    !> The copies of the point site s, each in the unit cell: the
    !> symmetry-equivalent points if t%sym, else the point itself (in a
    !> molecule, where it is, even outside the box).
    subroutine point_copies(s)
      type(gpaths_site), intent(inout) :: s

      integer :: k
      real*8, allocatable :: vec(:,:)
      integer, allocatable :: irotm(:), icenv(:)

      associate(c => sys(isys)%c)
        if (t%sym) then
           call c%symeqv(s%x,s%ncopy,vec,irotm,icenv)
           allocate(s%cop(3,4,s%ncopy))
           do k = 1, s%ncopy
              s%cop(:,1:3,k) = c%rotm(:,1:3,irotm(k))
              s%cop(:,4,k) = vec(:,k) - matmul(c%rotm(:,1:3,irotm(k)),s%x)
           end do
        else
           s%ncopy = 1
           allocate(s%cop(3,4,1))
           s%cop = 0d0
           do k = 1, 3
              s%cop(k,k,1) = 1d0
           end do
           if (.not.c%ismolecule) s%cop(:,4,1) = -floor(s%x)
        end if
        allocate(s%icel(s%ncopy))
        s%icel = 0
      end associate

    end subroutine point_copies

    !> Trace the paths of site s, from the point (point kind) or from the
    !> CP s%icp following the recipe, and find the cell CP at the end of
    !> each path for each copy of the site.
    subroutine trace_site(s)
      type(gpaths_site), intent(inout) :: s

      type(flux_seed), allocatable :: seeds(:)
      type(flux_path), allocatable :: paths(:)
      integer :: j, k, n, typ, icend
      real*8 :: y(3)
      character(len=:), allocatable :: err1

      associate(f => sys(isys)%f(ifield))
        typ = 0
        if (s%icp > 0) typ = f%cp(s%icp)%typ
        call t%make_seeds(isys,ifield,s%x,typ,seeds,err1)
        if (len(err1) > 0) then
           errmsg = err1
           return
        end if
        call flux_trace(f,seeds,paths,prunedist,abortable)

        s%npath = size(paths,1)
        allocate(s%path(s%npath))
        do j = 1, s%npath
           n = size(paths(j)%p,1)
           s%path(j)%n = n
           allocate(s%path(j)%x(3,n),s%path(j)%f(n))
           do k = 1, n
              s%path(j)%x(:,k) = paths(j)%p(k)%x
              s%path(j)%f(k) = paths(j)%p(k)%f
           end do
           s%path(j)%dir = paths(j)%seed%dir
           s%path(j)%iup = paths(j)%seed%iup

           ! the CP at the end of the path (a CP within eps_end; 0
           ! otherwise)
           s%path(j)%icpend = 0
           if (n >= 2 .and. paths(j)%icpend >= 1 .and. paths(j)%icpend <= f%ncpcel .and.&
              paths(j)%dend <= eps_end) s%path(j)%icpend = f%cpcel(paths(j)%icpend)%idx

           ! the cell CP at the end of each copy of the path
           allocate(s%path(j)%cend(s%ncopy),s%path(j)%clend(3,s%ncopy))
           s%path(j)%cend = 0
           s%path(j)%clend = 0
           if (s%path(j)%icpend > 0) then
              do k = 1, s%ncopy
                 y = matmul(s%cop(:,1:3,k),s%path(j)%x(:,n)) + s%cop(:,4,k)
                 icend = f%identify_cp(y,eps_end)
                 if (icend <= 0) cycle
                 s%path(j)%cend(k) = icend
                 s%path(j)%clend(:,k) = nint(y - f%cpcel(icend)%x)
              end do
           end if
        end do
      end associate

    end subroutine trace_site

  end subroutine gpaths_run_trace

  !> A new shape of kind ikind (shapekind_*) with the style of the
  !> selected shape in p (the defaults if none is selected), so that
  !> consecutive shapes look alike. Its geometry is empty (at the
  !> origin, zero vectors) for the caller to set. The thickness carries
  !> over only from a shape of the same kind, and not for a sphere,
  !> whose radius is geometry (zero here); a cone or cylinder gets its
  !> width from its length when drawn (shape_proportions).
  module function shapes_template(p,ikind) result(sh)
    type(rep_shapes), intent(in) :: p
    integer, intent(in) :: ikind
    type(rep_shape) :: sh

    sh = rep_shape()
    sh%rgb = shape_rgb_def
    sh%alpha = shape_alpha_def
    sh%rim = .true.
    if (ikind == shapekind_sphere) then
       sh%rad = 0d0
    elseif (ikind == shapekind_box) then
       sh%rad = shape_edge_def
    else
       sh%rad = arrow_radius_def
    end if
    if (p%isel >= 1 .and. p%isel <= p%nshape) then
       associate (s0 => p%shape(p%isel))
         sh%rgb = s0%rgb
         sh%alpha = s0%alpha
         sh%rim = s0%rim
         sh%headr = s0%headr
         sh%headl = s0%headl
         if (s0%kind == ikind .and. ikind /= shapekind_sphere) sh%rad = s0%rad
       end associate
    end if
    sh%kind = ikind
    sh%shown = .true.

  end function shapes_template

  !> A new text item with placement ipl (textpos_*) and the style of the
  !> selected item in p (the defaults if none is selected), so that
  !> consecutive texts look alike. Its anchor is unset for the caller to
  !> set.
  module function text_template(p,ipl) result(t)
    use gui_main, only: ColorLabel_def
    type(rep_text), intent(in) :: p
    integer, intent(in) :: ipl
    type(text_item) :: t

    t = text_item()
    t%str = "Text"
    t%rgb = ColorLabel_def
    if (p%isel >= 1 .and. p%isel <= p%ntext) then
       associate (t0 => p%t(p%isel))
         t%scale = t0%scale
         t%rgb = t0%rgb
         t%scalewithzoom = t0%scalewithzoom
         t%depth = t0%depth
         t%infront = t0%infront
       end associate
    end if
    t%placement = ipl

  end function text_template

  !> Append the text item t to the list in p and select it.
  module subroutine text_append(p,t)
    type(rep_text), intent(inout) :: p
    type(text_item), intent(in) :: t

    type(text_item), allocatable :: aux(:)

    allocate(aux(p%ntext+1))
    if (p%ntext > 0) aux(1:p%ntext) = p%t(1:p%ntext)
    aux(p%ntext+1) = t
    call move_alloc(aux,p%t)
    p%ntext = p%ntext + 1
    p%isel = p%ntext

  end subroutine text_append

  !> Remove text item idel from the list in p. The selection stays on
  !> the item it was on, or is cleared if that was the one removed.
  module subroutine text_delete(p,idel)
    type(rep_text), intent(inout) :: p
    integer, intent(in) :: idel

    integer :: i

    if (idel < 1 .or. idel > p%ntext) return
    do i = idel, p%ntext-1
       p%t(i) = p%t(i+1)
    end do
    p%ntext = p%ntext - 1
    if (p%isel == idel) then
       p%isel = 0
    elseif (p%isel > idel) then
       p%isel = p%isel - 1
    end if

  end subroutine text_delete

  !> Copy the style of text item src into dst: size, color and zoom
  !> scaling, plus the offset and depth if both are placed in 3D, or the
  !> in front/behind flag if both are on-screen. The text, placement,
  !> position, anchors and shown flag of dst are left untouched. Used by
  !> the Apply to Type/Apply to All buttons.
  module subroutine text_copy_style(dst,src)
    type(text_item), intent(inout) :: dst
    type(text_item), intent(in) :: src

    dst%scale = src%scale
    dst%rgb = src%rgb
    dst%scalewithzoom = src%scalewithzoom
    if (src%placement /= textpos_screen .and. dst%placement /= textpos_screen) then
       dst%offset = src%offset
       dst%depth = src%depth
    elseif (src%placement == textpos_screen .and. dst%placement == textpos_screen) then
       dst%infront = src%infront
    end if

  end subroutine text_copy_style

  !> Append the shape sh to the list in p and select it.
  module subroutine shapes_append(p,sh)
    type(rep_shapes), intent(inout) :: p
    type(rep_shape), intent(in) :: sh

    type(rep_shape), allocatable :: aux(:)

    allocate(aux(p%nshape+1))
    if (p%nshape > 0) aux(1:p%nshape) = p%shape(1:p%nshape)
    aux(p%nshape+1) = sh
    call move_alloc(aux,p%shape)
    p%nshape = p%nshape + 1
    p%isel = p%nshape

  end subroutine shapes_append

  !> Remove shape idel from the list in p. The selection stays on the
  !> shape it was on, or is cleared if that was the one removed.
  module subroutine shapes_delete(p,idel)
    type(rep_shapes), intent(inout) :: p
    integer, intent(in) :: idel

    integer :: i

    if (idel < 1 .or. idel > p%nshape) return
    do i = idel, p%nshape-1
       p%shape(i) = p%shape(i+1)
    end do
    p%nshape = p%nshape - 1
    if (p%isel == idel) then
       p%isel = 0
    elseif (p%isel > idel) then
       p%isel = p%isel - 1
    end if

  end subroutine shapes_delete

  !> Copy the style of shape src into dst: the color, and the fields
  !> that mean the same thing in both kinds (the opacity of spheres and
  !> boxes, the arrowhead of arrows, and the radius only between shapes
  !> of the same kind, since it is a different length in each). The
  !> position, vectors, kind and shown flag of dst are left untouched.
  !> Used by the Apply to Type/Apply to All buttons.
  module subroutine shape_copy_style(dst,src)
    type(rep_shape), intent(inout) :: dst
    type(rep_shape), intent(in) :: src

    dst%rgb = src%rgb
    if ((src%kind == shapekind_sphere .or. src%kind == shapekind_box) .and.&
       (dst%kind == shapekind_sphere .or. dst%kind == shapekind_box)) &
       dst%alpha = src%alpha
    if (src%kind == dst%kind) dst%rad = src%rad
    if (src%kind == shapekind_arrow .and. dst%kind == shapekind_arrow) then
       dst%headr = src%headr
       dst%headl = src%headl
    end if

  end subroutine shape_copy_style

  !> Copy the style of the basin surface src into dst: where the
  !> color comes from, the field or the expression, the colormap, the
  !> range and the opacity. The region and the single color of dst
  !> are left untouched, and what it was last drawn with is cleared.
  !> Used by the Apply to All button.
  module subroutine surface_copy_style(dst,src)
    type(rep_surface), intent(inout) :: dst
    type(rep_surface), intent(in) :: src

    dst%alpha = src%alpha
    dst%imap_mode = src%imap_mode
    dst%mapref = src%mapref
    dst%mapexpr = src%mapexpr
    dst%icmap = src%icmap
    dst%icmap_auto = src%icmap_auto
    dst%maprange = src%maprange
    dst%maprange_auto = src%maprange_auto
    call surface_clear_drawn(dst)

  end subroutine surface_copy_style

  !> Clear what the basin surface sf was last drawn with (whether it
  !> had the colors of its field or expression, the vertices without
  !> a value and the error of the expression): its coloring changed,
  !> or it is about to be drawn again.
  module subroutine surface_clear_drawn(sf)
    type(rep_surface), intent(inout) :: sf

    sf%mapped = .false.
    sf%mapoutdomain = .false.
    sf%maperr = ""

  end subroutine surface_clear_drawn

  !> Give the new shape sh the proportions of its kind for its length
  !> (the length of v(:,1)): the base width of a cone and the thickness
  !> of a cylinder grow with it, and the head of an arrow is a fixed
  !> multiple of its radius long, whatever the length of the arrow
  !> (at most half of it). Spheres, boxes and degenerate shapes are left
  !> alone. Used when the user draws a shape or changes its kind.
  module subroutine shape_proportions(sh)
    type(rep_shape), intent(inout) :: sh

    real*8 :: len

    len = norm2(sh%v(:,1))
    if (len < 1d-6) return
    if (sh%kind == shapekind_cone) then
       sh%rad = cone_width_frac * len
    elseif (sh%kind == shapekind_cylinder) then
       sh%rad = cylinder_width_frac * len
    elseif (sh%kind == shapekind_arrow) then
       sh%headl = min(arrow_headl_width * sh%headr * sh%rad / len,0.5d0)
    end if

  end subroutine shape_proportions

  !> Arrowhead length (as a fraction of the arrow, like rep_shape%headl)
  !> of an arrow drawn automatically (new-cell lattice vectors, vibration
  !> displacements, symmetry-element translations), len long and with
  !> head radius headrad: arrow_headl_auto head radii whatever its
  !> length, at most half of it.
  module function arrow_headl_fraction(len,headrad) result(headl)
    real*8, intent(in) :: len, headrad
    real*8 :: headl

    headl = 0.5d0
    if (len > 1d-6) headl = min(arrow_headl_auto * headrad / len,0.5d0)

  end function arrow_headl_fraction

  !> Whether the two geometric shapes differ in any field.
  module function shape_differs(a,b) result(ok)
    type(rep_shape), intent(in) :: a
    type(rep_shape), intent(in) :: b
    logical :: ok

    ok = (a%kind /= b%kind) .or. (a%shown .neqv. b%shown) .or.&
       any(abs(a%x1 - b%x1) > 1d-10) .or. any(abs(a%v - b%v) > 1d-10) .or.&
       abs(a%rad - b%rad) > 1d-10 .or. abs(a%headr - b%headr) > 1d-10 .or.&
       abs(a%headl - b%headl) > 1d-10 .or. any(abs(a%rgb - b%rgb) > 1e-5_c_float) .or.&
       abs(a%alpha - b%alpha) > 1e-5_c_float .or. (a%rim .neqv. b%rim)

  end function shape_differs

  !> Build the list of vibration displacement arrows for system isys:
  !> one arrow per drawn atom image, from the atom's equilibrium
  !> position along its displacement in the mode (iqpt,ifreq) at the
  !> animation phase phase (in units of pi/2, the convention of the
  !> manual animation and makeseed_nudged: the displacement is the real
  !> part of the mode phasor times exp(i*pi/2*phase)). length is the
  !> length of the arrow of the largest-amplitude atom (bohr) and templ
  !> carries the arrow style (radius, head width, color; the heads have
  !> the same length in all the arrows, see arrow_headl_fraction). shape
  !> is allocated on return on every path (possibly with nshape = 0, if
  !> there is no mode to show or the mode moves no atom) and is grown as
  !> needed.
  module subroutine vibration_arrow_shapes(isys,disp,iqpt,ifreq,phase,length,templ,nshape,shape)
    use systems, only: sys, sysc, sys_ready, ok_system
    use crystalmod, only: crystal
    use param, only: tpi, img, pi
    integer, intent(in) :: isys
    type(scene_display), intent(in) :: disp
    integer, intent(in) :: iqpt
    integer, intent(in) :: ifreq
    real*8, intent(in) :: phase
    real*8, intent(in) :: length
    type(rep_shape), intent(in) :: templ
    integer, intent(out) :: nshape
    type(rep_shape), allocatable, intent(inout) :: shape(:)

    type(crystal), pointer :: c
    complex*16, allocatable :: vibbase(:,:)
    real*8 :: fac, xx(3), xc(3), dv(3), ucini(3), ucend(3)
    integer :: i, k, imol, nmax, lvec(3), n(3), n0(3), n1(3), ix(3), vacshift(3)
    integer :: i1, i2, i3, idisp
    logical :: step, border, onemotif, usemasks, usetshift, dovac(3), useshift

    ! initialize
    nshape = 0
    if (.not.allocated(shape)) allocate(shape(1))
    if (.not.ok_system(isys,sys_ready)) return
    c => sys(isys)%c

    ! is there a mode to show?
    if (.not.c%vib%hasvibs) return
    if (iqpt <= 0 .or. ifreq <= 0) return
    if (iqpt > c%vib%nqpt .or. ifreq > c%vib%nfreq) return
    if (templ%rad <= 0d0) return

    ! per-atom phasors, shared with the animation, at the requested phase
    call vib_phasors(c,iqpt,ifreq,vibbase)
    vibbase = vibbase * exp(0.5d0 * phase * pi * img)

    ! the mode vectors are normalized: scale so the atom with the largest
    ! amplitude has an arrow of the requested length at its phase maximum
    fac = maxval(norm2(abs(vibbase),dim=1))
    if (fac < 1d-10) return
    fac = length / fac

    ! the same atom images the atom-based objects draw
    border = disp%border
    onemotif = disp%onemotif
    usetshift = any(abs(disp%tshift) > 1d-5)

    ! the Show masks are resized by scene_display%update, which runs in the
    ! scene build
    usemasks = allocated(disp%ashown) .and. allocated(disp%mshown)
    if (usemasks) usemasks = &
       (size(disp%ashown,1) == sysc(isys)%attype_number(disp%atype)) .and.&
       (size(disp%mshown,1) == c%nmol)
    useshift = usemasks .and. .not.c%ismolecule
    n = disp%ncells(rep_display())
    call atom_image_vacuum(c,isys,dovac,ucini,ucend)

    ! one arrow per atom image is the common case; the border adds at
    ! most one cell per direction, which is grown into rather than
    ! allocated up front
    nmax = max(c%ncel * product(n),1)
    if (size(shape,1) < nmax) then
       deallocate(shape)
       allocate(shape(nmax))
    end if
    nmax = size(shape,1)

    ! run over atoms, either directly or per-molecule
    i = 0
    imol = 0
    do while(.true.)
       if (onemotif) then
          ! this is a new molecule if there are no molecules or this is the last atom
          ! in the previous one
          step = (imol == 0)
          if (.not.step) step = (k == c%mol(imol)%nat)
          if (step) then
             imol = imol + 1
             k = 0
          end if

          ! we are finished if we have all molecules
          if (imol > c%nmol) exit

          ! Add the new atom, translated by the molecule lattice vector
          k = k + 1
          i = c%mol(imol)%at(k)%cidx
          lvec = c%mol(imol)%at(k)%lvec
       else
          ! next atom in the complete list, exit if done
          i = i + 1
          if (i > c%ncel) exit
          lvec = 0
          imol = c%idatcelmol(1,i)
       end if

       ! skip the atoms and molecules hidden in the Display
       if (usemasks) then
          idisp = sysc(isys)%attype_celatom_to_id(disp%atype,i)
          if (.not.disp%ashown(idisp)) cycle
          if (.not.disp%mshown(imol)) cycle
       end if

       ! the range of periodic images of this atom and its vacuum
       ! translation, and the shift of the Display
       call atom_image_range(c%atcel(i)%x,lvec,n,border,onemotif,dovac,ucini,ucend,&
          n0,n1,vacshift)
       if (useshift) lvec = lvec + disp%ashift(:,idisp)

       do i1 = n0(1), n1(1)
          do i2 = n0(2), n1(2)
             do i3 = n0(3), n1(3)
                ix = (/i1,i2,i3/) + lvec + vacshift
                if (usetshift) then
                   xx = c%atcel(i)%x - disp%tshift
                   ix = ix + nint(xx - floor(xx) + disp%tshift - c%atcel(i)%x)
                end if

                ! the displacement of this image, at the requested phase
                dv = fac * real(vibbase(:,i) * &
                   exp(img * tpi * dot_product(real(ix,8),c%vib%qpt(:,iqpt))),8)
                if (norm2(dv) < 1d-6) cycle

                ! the arrow, anchored in the absolute frame
                if (nshape >= nmax) call grow_shapes()
                xc = c%x2c(c%atcel(i)%x + ix)
                if (c%ismolecule) xc = xc + c%molx0
                nshape = nshape + 1
                shape(nshape) = templ
                shape(nshape)%x1 = xc
                shape(nshape)%v = 0d0
                shape(nshape)%v(:,1) = dv
                shape(nshape)%headl = arrow_headl_fraction(norm2(dv),templ%headr * templ%rad)
             end do
          end do
       end do
    end do

  contains
    !> Double the capacity of the shape buffer, keeping what is in it.
    subroutine grow_shapes()
      type(rep_shape), allocatable :: saux(:)

      allocate(saux(2*nmax))
      saux(1:nshape) = shape(1:nshape)
      call move_alloc(saux,shape)
      nmax = 2*nmax

    end subroutine grow_shapes

  end subroutine vibration_arrow_shapes

  !xx! private procedures: values of a basin surface

  !> The values that color the surface of object r, a basin surface
  !> colored by a field or an expression, at the vertices xv (3,nv,
  !> cell-frame Cartesian) of the mesh of its region ireg in the
  !> results of its system (atprop_region_values, which keeps them),
  !> and whether each vertex has one. Not allocated if it has a single
  !> color, or the field is not there, or the expression cannot be
  !> evaluated, which is noted in the object (maperr).
  subroutine surface_map_values(r,ireg,xv,val,vok)
    use systems, only: sys, atprop_region_values
    class(representation), intent(inout) :: r
    integer, intent(in) :: ireg
    real*8, intent(in) :: xv(:,:)
    real*8, allocatable, intent(out) :: val(:)
    logical, allocatable, intent(out) :: vok(:)

    character(len=:), allocatable :: errmsg

    if (r%surf%imap_mode == iso_map_field) then
       if (r%surf%mapref%ok(sys(r%id))) &
          call atprop_region_values(r%id,ireg,r%surf%mapref%id,xv,val,vok)
    elseif (r%surf%imap_mode == iso_map_expr) then
       call atprop_region_values(r%id,ireg,0,xv,val,vok,expr=r%surf%mapexpr,errmsg=errmsg)
       r%surf%maperr = errmsg
    end if

  end subroutine surface_map_values

  !xx! private procedures: atom-image enumeration

  !> Per-atom vibration phasors of crystal c for the mode (iqpt,ifreq): the
  !> displacement of cell atom iat at lattice translation L is
  !> vibbase(:,iat) * exp(i 2 pi q.L).
  subroutine vib_phasors(c,iqpt,ifreq,vibbase)
    use crystalmod, only: crystal
    use param, only: tpi, img, atmass
    type(crystal), intent(in) :: c
    integer, intent(in) :: iqpt
    integer, intent(in) :: ifreq
    complex*16, allocatable, intent(inout) :: vibbase(:,:)

    integer :: i

    if (allocated(vibbase)) deallocate(vibbase)
    allocate(vibbase(3,c%ncel))
    do i = 1, c%ncel
       vibbase(:,i) = c%vib%vec(:,i,ifreq,iqpt) * &
          exp(img * tpi * dot_product(c%atcel(i)%x,c%vib%qpt(:,iqpt))) / &
          sqrt(atmass(c%spc(c%atcel(i)%is)%z))
    end do

  end subroutine vib_phasors

  !> Move the origin (cell 0,0,0 and centering vector 1) to the front
  !> of the np lattice points in ipt(:,1:np) (as in lattice_points),
  !> keeping the order of the others: the lists of lattice points
  !> start with it.
  subroutine origin_first(np,ipt)
    integer, intent(in) :: np
    integer, intent(inout) :: ipt(:,:)

    integer :: i

    do i = 2, np
       if (all(ipt(1:3,i) == 0) .and. ipt(4,i) == 1) then
          ipt(:,1:i) = cshift(ipt(:,1:i),-1,2)
          return
       end if
    end do

  end subroutine origin_first

  !> Mark the distinct points among x(:,1:m) (cartesian, bohr): keep(i)
  !> is .true. for the first of every group of points closer than
  !> eps in each coordinate, .false. for the others.
  subroutine unique_points(x,m,keep)
    use tools, only: mergesort
    real*8, intent(in) :: x(:,:)
    integer, intent(in) :: m
    logical, allocatable, intent(inout) :: keep(:)

    real*8, parameter :: eps = 1d-5
    ! a generic direction: lattice-symmetric points rarely tie on it
    real*8, parameter :: dir(3) = (/1d0,0.618d0,0.377d0/)
    real*8, parameter :: epskey = eps * sum(dir)

    integer :: i, j, ii, jj
    integer, allocatable :: iord(:)
    real*8, allocatable :: x1(:)

    if (allocated(keep)) deallocate(keep)
    allocate(keep(m),iord(m),x1(m))
    if (m == 0) return
    x1 = matmul(dir,x(:,1:m))
    iord = (/(i,i=1,m)/)
    call mergesort(x1,iord,1,m)

    ! sorted by the projection on dir: a repeated point is among the
    ! preceding points with the same projection
    do ii = 1, m
       i = iord(ii)
       keep(i) = .true.
       do jj = ii-1, 1, -1
          j = iord(jj)
          if (x1(i) - x1(j) > epskey) exit
          if (keep(j) .and. all(abs(x(:,i) - x(:,j)) < eps)) then
             keep(i) = .false.
             exit
          end if
       end do
    end do

  end subroutine unique_points

  !> Move the traced gradient path group a into b (a is reset).
  subroutine move_trace(a,b)
    type(gpaths_trace), intent(inout) :: a
    type(gpaths_trace), intent(inout) :: b

    type(gpaths_site), allocatable :: site(:)

    if (allocated(a%site)) call move_alloc(a%site,site)
    b = a
    if (allocated(site)) call move_alloc(site,b%site)
    a = gpaths_trace()

  end subroutine move_trace

  !> Vacuum directions of the crystal c belonging to system isys, for the
  !> loops that draw one object per periodic image of an atom. dovac(j) is
  !> true if direction j has enough vacuum that the atoms are translated to
  !> reassemble the slab, and [ucini,ucend] is the fractional window outside
  !> which an atom is translated.
  subroutine atom_image_vacuum(c,isys,dovac,ucini,ucend)
    use crystalmod, only: crystal, iperiod_vacthr
    use systems, only: sysc
    type(crystal), intent(in) :: c
    integer, intent(in) :: isys
    logical, intent(out) :: dovac(3)
    real*8, intent(out) :: ucini(3)
    real*8, intent(out) :: ucend(3)

    ucini = 0d0
    ucend = 0d0
    ! no wrap for molecules, or while an interactive run exists (paused
    ! or not): its atoms are drawn where they are
    dovac = (c%vaclength > iperiod_vacthr)
    if (c%ismolecule .or. sysc(isys)%md%ready) dovac = .false.
    if (any(dovac)) then
       ucini = c%vactop - 1d0 - vacextension / c%aa
       ucend = c%vacbot + vacextension / c%aa
    end if

  end subroutine atom_image_vacuum

  !> Range of periodic images [n0,n1] and vacuum translation vacshift
  !> for the cell atom at fractional position x, carried by the
  !> molecule lattice vector lvec, in a loop drawing n(3) cells. With
  !> border, an atom sitting on a cell face is drawn on both faces;
  !> that does not apply in a vacuum direction or in one-motif mode
  !> (the molecules are already whole). dovac/ucini/ucend come from
  !> atom_image_vacuum.
  subroutine atom_image_range(x,lvec,n,border,onemotif,dovac,ucini,ucend,n0,n1,vacshift)
    real*8, intent(in) :: x(3)
    integer, intent(in) :: lvec(3)
    integer, intent(in) :: n(3)
    logical, intent(in) :: border
    logical, intent(in) :: onemotif
    logical, intent(in) :: dovac(3)
    real*8, intent(in) :: ucini(3)
    real*8, intent(in) :: ucend(3)
    integer, intent(out) :: n0(3)
    integer, intent(out) :: n1(3)
    integer, intent(out) :: vacshift(3)

    integer :: j
    real*8 :: xx(3)

    ! an atom this close to a cell face (fractional) is drawn on both faces
    real*8, parameter :: rthr = 0.01d0
    real*8, parameter :: rthr1 = 1-rthr

    ! calculate the border
    n0 = 0
    n1 = n-1
    if (border.and..not.onemotif) then
       do j = 1, 3
          ! not in a vacuum direction
          if (.not.dovac(j)) then
             if (x(j) < rthr) then
                n1(j) = n(j)
             elseif (x(j) > rthr1) then
                n0(j) = -1
             end if
          end if
       end do
    end if

    ! calculate the vacuum shift
    vacshift = 0
    if (any(dovac)) then
       xx = x + lvec
       do j = 1, 3
          if (dovac(j)) then
             if (xx(j) < ucini(j)) then
                vacshift(j) = 1
             elseif (xx(j) > ucend(j)) then
                vacshift(j) = -1
             end if
          end if
       end do
    end if

  end subroutine atom_image_range

end submodule proc
