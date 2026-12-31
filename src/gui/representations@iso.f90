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

! Isosurface representations (reptype_isosurface): field binding, grid
! regions and sizes, cost estimates, and the sampled-field bookkeeping.
submodule (representations) iso
  use global, only: new_uid
  implicit none

contains

  !> Default isovalue for field ifield of system isys. The policy, in
  !> order:
  !>
  !> - a promolecular density is a density by construction: in a
  !>   molecule use the conventional contour (iso_isoval_dens). A grid
  !>   field is not tested for being a density by integrating it: only
  !>   a smooth pseudo-density integrates to the electron count on its
  !>   grid (an all-electron one is tens of percent off, since a uniform
  !>   grid samples the nuclear cusps badly), and the valence charge is
  !>   only known if the user set the pseudopotential charges.
  !> - a grid that looks like an all-electron density
  !>   (field_guess_allelectron) uses iso_isoval_ae.
  !> - a spike-dominated grid (large max|f| over mean|f|: all-electron
  !>   or molecular densities, orbitals, laplacians) uses the level that
  !>   encloses iso_qcharge_def of the integral of |f|. Unlike the mean
  !>   it is not inflated by the core cusps, and unlike a plain value
  !>   quantile it does not follow the amount of vacuum in the box.
  !> - anything flat or bounded (ELF and the like, smooth valence
  !>   densities) keeps the old rule: twice the average of a
  !>   non-negative field, twice its rms if it is signed.
  !>
  !> The result is clamped to the range of the field. Non-grid fields
  !> other than the promolecular density have no cheap statistics, and
  !> fall back to a fixed value.
  module function iso_default_isovalue(isys,ifield) result(isoval)
    use systems, only: sys, sys_init, ok_system
    use fieldmod, only: type_grid, type_promol, type_promol_frag
    integer, intent(in) :: isys
    integer, intent(in) :: ifield
    real*8 :: isoval

    real*8 :: fmin, fmax, fmean, frms, qlevel, amean, rnuc, rval

    isoval = iso_isoval_def
    if (.not.ok_system(isys,sys_init)) return
    if (.not.sys(isys)%goodfield(ifield)) return

    ! the promolecular density is known to be a density
    if (sys(isys)%f(ifield)%type == type_promol .or.&
       sys(isys)%f(ifield)%type == type_promol_frag) then
       if (sys(isys)%c%ismolecule) isoval = iso_isoval_dens
       return
    end if

    ! everything else needs grid statistics
    if (sys(isys)%f(ifield)%type /= type_grid) return
    if (.not.sys(isys)%f(ifield)%grid%isinit) return
    call sys(isys)%f(ifield)%grid%stats(fmin=fmin,fmax=fmax,fmean=fmean,famean=amean,&
       frms=frms,qlevel=qlevel,qfrac=iso_qcharge_def)
    if (fmax <= fmin) return

    if (sys(isys)%f(ifield)%guess_allelectron(rnuc,rval)) then
       isoval = iso_isoval_ae
       if (isoval <= fmin .or. isoval >= fmax) isoval = 0.5d0 * (fmin + fmax)
    else
       isoval = isovalue_rule(fmin,fmax,fmean,amean,frms,qlevel)
    end if

  end function iso_default_isovalue

  !> Whether isosurface s of an object of system isys is colored by
  !> the values of a field or an expression, and its colors have been
  !> computed (the surface exists and its values could be mapped).
  module function iso_slot_hascolors(s,isys) result(ok)
    use systems, only: sys
    type(iso_slot), intent(in) :: s
    integer, intent(in) :: isys
    logical :: ok

    ok = .false.
    if (s%imap_mode == iso_map_field) then
       ok = s%mapref%ok(sys(isys))
    elseif (s%imap_mode == iso_map_expr) then
       ok = (len_trim(s%mapexpr) > 0 .and. len_trim(s%maperr) == 0)
    end if
    if (ok) ok = s%built .and. allocated(s%mesh%rgbv)

  end function iso_slot_hascolors

  !> Whether r is an atoms object colored by an atomic property of its
  !> system, with the colors of the colormap in its style (the
  !> property has values for the geometry of the system).
  module function atoms_hascolors(r) result(ok)
    type(representation), intent(in) :: r
    logical :: ok

    ok = (r%type == reptype_atoms .and. r%atoms%color_type == atomcolor_atprop)
    if (ok) ok = r%atoms%style%isinit .and. r%atoms%style%mapped

  end function atoms_hascolors

  !> Whether an object of the kind of r can be shown by a color bar:
  !> an isosurface object, an atoms object, or a basin surface.
  module function colorbar_source(r) result(ok)
    type(representation), intent(in) :: r
    logical :: ok

    ok = (r%type == reptype_isosurface .or. r%type == reptype_atoms .or. r%type == reptype_surface)

  end function colorbar_source

  !> Whether the object r is one to offer as the object of a color
  !> bar: an isosurface object, an atoms object colored by an atomic
  !> property, or a basin surface colored by a field or an expression
  !> (shown or not, and whether or not it has the colors now).
  module function colorbar_candidate(r) result(ok)
    type(representation), intent(in) :: r
    logical :: ok

    if (r%type == reptype_atoms) then
       ok = (r%atoms%color_type == atomcolor_atprop)
    elseif (r%type == reptype_surface) then
       ok = (r%surf%imap_mode /= iso_map_color)
    else
       ok = (r%type == reptype_isosurface)
    end if

  end function colorbar_candidate

  !> Whether the color bar cb has colors to show from object r: r is
  !> shown and has the isosurface the bar shows, with its colors
  !> (colorbar_slot), or is an atoms object colored by an atomic
  !> property (atoms_hascolors), or a basin surface that was drawn
  !> with the colors of a field or an expression.
  module function colorbar_hascolors(cb,r) result(ok)
    type(rep_colorbar), intent(in) :: cb
    type(representation), intent(in) :: r
    logical :: ok

    if (r%type == reptype_isosurface) then
       ok = (colorbar_slot(cb,r) > 0)
    elseif (r%type == reptype_surface) then
       ok = r%shown .and. r%surf%mapped
    else
       ok = r%shown .and. atoms_hascolors(r)
    end if

  end function colorbar_hascolors

  !> The object, among the nrep objects in rep, whose colors the color
  !> bar cb shows: the isosurface object, the atoms object or the
  !> basin surface with unique identifier cb%srcuid. If cb%srcuid is
  !> zero or that object is gone (an undo brings the object back with
  !> its own), the first isosurface object with colors to show
  !> (colorbar_hascolors), else the first such atoms object, else the
  !> first such basin surface. Returns 0 if there is none.
  module function colorbar_rep(cb,rep,nrep) result(irep)
    type(rep_colorbar), intent(in) :: cb
    type(representation), intent(in) :: rep(:)
    integer, intent(in) :: nrep
    integer :: irep

    integer :: k

    integer, parameter :: kinds(3) = (/reptype_isosurface,reptype_atoms,reptype_surface/)

    irep = rep_slot_of(rep,nrep,cb%srcuid)
    if (irep > 0) then
       if (colorbar_source(rep(irep))) return
    end if
    do k = 1, size(kinds)
       do irep = 1, nrep
          if (.not.rep(irep)%isinit .or. rep(irep)%type /= kinds(k)) cycle
          if (colorbar_hascolors(cb,rep(irep))) return
       end do
    end do
    irep = 0

  end function colorbar_rep

  !> The isosurface of the isosurface object riso whose colors the color
  !> bar cb shows: the isosurface with unique identifier cb%slotuid if
  !> riso is the object chosen explicitly and it has that isosurface,
  !> else the first shown colored isosurface. Returns 0 if
  !> the object or that isosurface is hidden (a hidden object does not
  !> recolor its meshes, so their colors may be stale) or that
  !> isosurface is not colored (a grouping of the grid points only
  !> highlights one group over the map).
  module function colorbar_slot(cb,riso) result(islot)
    type(rep_colorbar), intent(in) :: cb
    type(representation), intent(in) :: riso
    integer :: islot

    islot = 0
    if (.not.riso%shown) return
    if (cb%srcuid > 0 .and. cb%srcuid == riso%uid) &
       islot = iso_slot_index(riso%iso,cb%slotuid)
    if (islot > 0) then
       if (.not.riso%iso%slot(islot)%shown .or. .not.iso_slot_hascolors(riso%iso%slot(islot),riso%id)) &
          islot = 0
    else
       do islot = 1, riso%iso%niso
          if (riso%iso%slot(islot)%shown .and. iso_slot_hascolors(riso%iso%slot(islot),riso%id)) return
       end do
       islot = 0
    end if

  end function colorbar_slot

  !> The slot of the object with unique identifier uid among the nrep
  !> objects in rep, or 0 if there is none (also if uid is 0).
  module function rep_slot_of(rep,nrep,uid) result(islot)
    type(representation), intent(in) :: rep(:)
    integer, intent(in) :: nrep
    integer*8, intent(in) :: uid
    integer :: islot

    if (uid > 0) then
       do islot = 1, nrep
          if (rep(islot)%isinit .and. rep(islot)%uid == uid) return
       end do
    end if
    islot = 0

  end function rep_slot_of

  !> The index of the isosurface with unique identifier uid in
  !> isosurface object iso, or 0 if it has none.
  module function iso_slot_index(iso,uid) result(islot)
    type(rep_isosurface), intent(in) :: iso
    integer*8, intent(in) :: uid
    integer :: islot

    if (uid > 0) then
       do islot = 1, iso%niso
          if (iso%slot(islot)%uid == uid) return
       end do
    end if
    islot = 0

  end function iso_slot_index

  !> Edge lengths (angstrom) of the box an isosurface of system isys
  !> samples: the given region box, else the valid window of the grid
  !> domain when the target field is a grid (a partial grid's box does
  !> not span the cell, and only part of it can feed the interpolation;
  !> matches iso_sample_domain), else the unit cell. Zero if the system
  !> is not available.
  module function iso_box_lengths(isys,ifield,box) result(alen)
    use systems, only: sys, sys_init, ok_system
    integer, intent(in) :: isys
    integer, intent(in), optional :: ifield
    real*8, intent(in), optional :: box(3,0:3)
    real*8 :: alen(3)

    integer :: i
    real*8 :: xmat(3,3), x0c(3), flo(3), fhi(3)

    alen = 0d0
    if (.not.ok_system(isys,sys_init)) return

    xmat = sys(isys)%c%m_x2c
    flo = 0d0
    fhi = 1d0
    if (present(box)) then
       xmat = box(:,1:3)
    elseif (present(ifield)) then
       if (iso_isgridfield(isys,ifield)) &
          call sys(isys)%f(ifield)%grid%get_domain(xmat,x0c,flo=flo,fhi=fhi)
    end if
    do i = 1, 3
       alen(i) = norm2(xmat(:,i)) * max(fhi(i)-flo(i),0d0) * bohrtoa
    end do

  end function iso_box_lengths

  !> Sampling-grid dimensions for an isosurface of system isys at
  !> coarseness level ilevel: 0 = native grid (returns all-zero),
  !> 1..iso_nlevel = named levels (points per angstrom over the sampled
  !> box), iso_level_custom = a custom grid, given either as the
  !> ncustom dimensions or, if ptsang is present, as a resolution in
  !> points per angstrom. On a named level ptsang instead overrides the
  !> level's tabulated resolution, for a caller working to a budget of
  !> its own. Never returns all-zero for a non-native level (that value
  !> is the native-grid sentinel).
  module function iso_grid_size(isys,ilevel,ncustom,capped,ifield,box,ptsang) result(n)
    use systems, only: sys_init, ok_system
    integer, intent(in) :: isys
    integer, intent(in) :: ilevel
    integer, intent(in), optional :: ncustom(3)
    logical, intent(out), optional :: capped
    integer, intent(in), optional :: ifield
    real*8, intent(in), optional :: box(3,0:3)
    real*8, intent(in), optional :: ptsang
    integer :: n(3)

    integer :: i, it, nmin, nmax, nc(3)
    real*8 :: pa, fac, alen(3)

    n = 0
    if (present(capped)) capped = .false.
    if (ilevel <= 0) return
    if (.not.ok_system(isys,sys_init)) return

    if (ilevel > iso_nlevel .and. .not.present(ptsang)) then
       ! custom, points mode: the dimensions come straight from the
       ! user, and asking for a custom level without them (and without a
       ! resolution) is a caller error -- answer with the same "no grid"
       ! zero a non-positive level gives, rather than silently returning
       ! a useless minimum-sized one
       if (.not.present(ncustom)) return
       nmin = iso_npts_custom_min
       nc = ncustom
       n = min(max(nc,nmin),iso_npts_custom_max)
    else
       ! points per angstrom along the axes of the sampled box: the
       ! level's tabulated value, or the one the caller gives. A custom
       ! resolution is taken literally, down to the floor a custom grid
       ! obeys; a named level keeps the coarser floor of the presets
       if (ilevel > iso_nlevel) then
          nmin = iso_npts_custom_min
          nmax = iso_npts_custom_max
          pa = ptsang
       else
          nmin = iso_npts_axmin
          nmax = huge(1)
          pa = iso_level_ptsang(ilevel)
          if (present(ptsang)) pa = ptsang
       end if
       alen = iso_box_lengths(isys,ifield=ifield,box=box)
       do i = 1, 3
          n(i) = min(max(nint(alen(i) * pa),nmin),nmax)
       end do
    end if

    ! total-points cap: re-scale until honest, since the per-axis floor
    ! can push the total back up in very anisotropic cells
    do it = 1, 10
       if (product(real(n,8)) <= real(iso_maxpts_total,8)) exit
       fac = (real(iso_maxpts_total,8) / product(real(n,8)))**(1d0/3d0)
       n = max(nint(n * fac),nmin)
       if (present(capped)) capped = .true.
    end do

  end function iso_grid_size

  !> Points per angstrom to sample a box of edge lengths alen
  !> (angstrom) within the iso_autogrid_secs budget, given costest,
  !> the measured cost of one sample point in seconds.  The budget
  !> only ever coarsens: the answer is pamax, the resolution the
  !> caller would use anyway, dropped to whatever the budget allows
  !> when that would take too long.
  module function iso_auto_ptsang(costest,alen,pamax) result(ppa)
    real*8, intent(in) :: costest
    real*8, intent(in) :: alen(3)
    real*8, intent(in) :: pamax
    real*8 :: ppa

    real*8 :: pa

    ppa = pamax
    if (costest <= 0d0) return
    pa = iso_ptsang_from_npts(iso_autogrid_secs / costest,alen)
    if (pa <= 0d0) return
    ppa = min(pa,pamax)

  end function iso_auto_ptsang

  !> The resolution (points per angstrom) that a total of ntot sample
  !> points amounts to over a box of edge lengths alen (angstrom).
  module function iso_ptsang_from_npts(ntot,alen) result(ppa)
    real*8, intent(in) :: ntot
    real*8, intent(in) :: alen(3)
    real*8 :: ppa

    real*8 :: vol

    ppa = 0d0
    vol = alen(1) * alen(2) * alen(3)
    if (vol <= 0d0 .or. ntot <= 0d0) return
    ppa = (ntot / vol)**(1d0/3d0)

  end function iso_ptsang_from_npts

  !> Name of the named coarseness level ilevel, as it appears in
  !> iso_level_optstr. That string is the one place the names live; this
  !> unpacks one of them so callers building their own option list do not
  !> have to know it is null-separated.
  module function iso_level_label(ilevel) result(str)
    integer, intent(in) :: ilevel
    character(len=:), allocatable :: str

    integer :: i, i0, i1

    str = ""
    if (ilevel < 1 .or. ilevel > iso_nlevel) return
    i0 = 1
    do i = 1, ilevel
       i1 = index(iso_level_optstr(i0:),c_null_char) + i0 - 1
       if (i == ilevel) str = iso_level_optstr(i0:i1-1)
       i0 = i1 + 1
    end do

  end function iso_level_label

  !> The field-evaluation request that samples the molecular orbital
  !> selected on this isosurface. Meaningful only when imosel is nonzero;
  !> the sampling loop, the cost benchmark and the MO window all have to
  !> ask for exactly the same thing or they describe different work.
  module function iso_mo_request(r) result(request)
    use types, only: field_evaluation_avail, fieldeval_category_mo
    class(rep_isosurface), intent(in) :: r
    type(field_evaluation_avail) :: request

    call request%clear()
    request%avail(fieldeval_category_mo) = .true.
    request%moini = r%imosel
    request%moend = r%imoidx

  end function iso_mo_request

  !> Convert the staged region inputs (mode iregion, origin/corner or
  !> center in column 0 of x; far corner, edge endpoints, or
  !> half-lengths in columns 1-3, per mode) of system isys into the
  !> cell-frame Cartesian box (origin in column 0, edge vectors in
  !> columns 1-3). ok is false if the box is degenerate (near-zero
  !> volume). Cartesian inputs are in user-frame angstrom (the
  !> molecular frame for molecules). The frac mode mirrors the CUBE
  !> keyword's x0/x1 convention (rhoplot_cube).
  module subroutine iso_region_to_box(isys,iregion,x,box,ok)
    use systems, only: sys, sys_init, ok_system
    use tools_math, only: det3
    integer, intent(in) :: isys
    integer, intent(in) :: iregion
    real*8, intent(in) :: x(3,0:3)
    real*8, intent(out) :: box(3,0:3)
    logical, intent(out), optional :: ok

    integer :: i
    real*8 :: u0(3), u1(3)

    real*8, parameter :: voleps = 1d-8 ! minimum region volume relative to the edge lengths

    box = 0d0
    if (present(ok)) ok = .false.
    if (.not.ok_system(isys,sys_init)) return
    associate(c => sys(isys)%c)
      if (iregion == iso_region_frac) then
         ! cell-aligned box between fractional points x(:,0) and x(:,1)
         box(:,0) = c%x2c(x(:,0))
         do i = 1, 3
            box(:,i) = c%m_x2c(:,i) * (x(i,1) - x(i,0))
         end do
      elseif (iregion == iso_region_ortho .or. iregion == iso_region_simplebox .or.&
         iregion == iso_region_cube) then
         ! axis-aligned Cartesian box, between corners x(:,0) and x(:,1)
         ! (ortho) or centered on x(:,0) with half-lengths x(:,1)
         ! (simple box and cube; the cube's single half-length is
         ! replicated across x(:,1) by its writers)
         if (iregion == iso_region_ortho) then
            u0 = x(:,0) / bohrtoa
            u1 = x(:,1) / bohrtoa
         else
            u0 = (x(:,0) - x(:,1)) / bohrtoa
            u1 = (x(:,0) + x(:,1)) / bohrtoa
         end if
         if (c%ismolecule) then
            u0 = u0 - c%molx0
            u1 = u1 - c%molx0
         end if
         box(:,0) = u0
         do i = 1, 3
            box(i,i) = u1(i) - u0(i)
         end do
      elseif (iregion == iso_region_bbox) then
         ! bounding box of the atoms, grown by the buffer x(1,1) in every
         ! direction. Derived from the atoms on every call, so it follows
         ! geometry edits; only the buffer is user state.
         if (c%ncel > 0) then
            u0 = c%atcel(1)%r
            u1 = c%atcel(1)%r
            do i = 2, c%ncel
               u0 = min(u0,c%atcel(i)%r)
               u1 = max(u1,c%atcel(i)%r)
            end do
            u0 = u0 - max(x(1,1),0d0) / bohrtoa
            u1 = u1 + max(x(1,1),0d0) / bohrtoa
            box(:,0) = u0
            do i = 1, 3
               box(i,i) = u1(i) - u0(i)
            end do
         end if
      elseif (iregion == iso_region_parallel) then
         ! origin x(:,0) plus the endpoints of the three edges (the
         ! molecular frame shift cancels in the edge vectors)
         box(:,0) = x(:,0) / bohrtoa
         if (c%ismolecule) box(:,0) = box(:,0) - c%molx0
         do i = 1, 3
            box(:,i) = (x(:,i) - x(:,0)) / bohrtoa
         end do
      else
         ! whole cell
         box(:,1:3) = c%m_x2c
      end if
    end associate
    ! degenerate when the volume is tiny relative to the edge lengths
    ! (also catches zero-length edges)
    if (present(ok)) ok = (abs(det3(box(:,1:3))) > &
       voleps * norm2(box(:,1)) * norm2(box(:,2)) * norm2(box(:,3)))

  end subroutine iso_region_to_box

  !> Seed the staged region inputs of mode iregion for system isys with
  !> a sensible starting box: the whole-cell equivalent, except for the
  !> molecule-centered modes (simple box and cube), which start centered
  !> on the molecular centroid and covering the atoms plus a margin.
  !> In the bounding-box mode only the buffer is seeded: bboxbuf (Å)
  !> if given, otherwise iso_bbox_buffer_def.
  module subroutine iso_region_seed(isys,iregion,x,bboxbuf)
    use systems, only: sys, sys_init, ok_system
    integer, intent(in) :: isys
    integer, intent(in) :: iregion
    real*8, intent(out) :: x(3,0:3)
    real*8, intent(in), optional :: bboxbuf

    integer :: i
    real*8 :: xmin(3), xmax(3), xsh(3), xc(3), hl(3)

    real*8, parameter :: molmargin = 3d0 ! half-length margin beyond the atoms (ang)

    x = 0d0
    if (.not.ok_system(isys,sys_init)) return
    associate(c => sys(isys)%c)
      xsh = 0d0
      if (c%ismolecule) xsh = c%molx0
      if (iregion == iso_region_frac) then
         x(:,1) = 1d0
      elseif (iregion == iso_region_ortho) then
         ! Cartesian bounding box of the cell, in user-frame angstrom: the
         ! min/max of each component over the corners is the sum of the
         ! negative/positive entries of that row of the lattice matrix
         do i = 1, 3
            xmin(i) = sum(min(c%m_x2c(i,:),0d0))
            xmax(i) = sum(max(c%m_x2c(i,:),0d0))
         end do
         x(:,0) = (xmin + xsh) * bohrtoa
         x(:,1) = (xmax + xsh) * bohrtoa
      elseif (iregion == iso_region_parallel) then
         x(:,0) = xsh * bohrtoa
         do i = 1, 3
            x(:,i) = (c%m_x2c(:,i) + xsh) * bohrtoa
         end do
      elseif (iregion == iso_region_bbox) then
         ! only the buffer is stored; the box itself comes from the atoms
         x(:,1) = iso_bbox_buffer_def
         if (present(bboxbuf)) x(:,1) = bboxbuf
      elseif (iregion == iso_region_simplebox .or. iregion == iso_region_cube) then
         ! origin at the molecular centroid; half-lengths covering the
         ! atoms plus a margin
         xc = 0d0
         do i = 1, c%ncel
            xc = xc + c%atcel(i)%r
         end do
         if (c%ncel > 0) xc = xc / real(c%ncel,8)
         hl = 0d0
         do i = 1, c%ncel
            hl = max(hl,abs(c%atcel(i)%r - xc))
         end do
         x(:,0) = (xc + xsh) * bohrtoa
         x(:,1) = hl * bohrtoa + molmargin
         ! the cube's single half-length is stored replicated in x(:,1)
         if (iregion == iso_region_cube) x(:,1) = maxval(x(:,1))
      end if
    end associate

  end subroutine iso_region_seed

  !> Store the cell-frame Cartesian point xc (bohr) into a staged
  !> region coordinate row x of mode iregion, converting to the mode's
  !> units (fractional for cell fractions, user-frame angstrom
  !> otherwise): the inverse of iso_region_to_box's point convention,
  !> kept next to it so the units of rgn_x live in this module only.
  module subroutine iso_region_point_from_cart(isys,iregion,xc,x)
    use systems, only: sys, sys_init, ok_system
    integer, intent(in) :: isys
    integer, intent(in) :: iregion
    real*8, intent(in) :: xc(3)
    real*8, intent(out) :: x(3)

    x = 0d0
    if (.not.ok_system(isys,sys_init)) return
    associate(c => sys(isys)%c)
      if (iregion == iso_region_frac) then
         x = c%c2x(xc)
      elseif (c%ismolecule) then
         x = (xc + c%molx0) * bohrtoa
      else
         x = xc * bohrtoa
      end if
    end associate

  end subroutine iso_region_point_from_cart

  !> Commit a staged sampling grid (n points per axis, region mode
  !> iregion with its staged coordinates x) as the applied state of
  !> isosurface iso. The applied region is stored as user coordinates
  !> (not as a Cartesian box) so it tracks later cell/molecule edits.
  !> The counterpart of grid_isapplied; keep the two in sync.
  module subroutine iso_apply_grid(iso,n,iregion,x)
    class(rep_isosurface), intent(inout) :: iso
    integer, intent(in) :: n(3)
    integer, intent(in) :: iregion
    real*8, intent(in) :: x(3,0:3)

    iso%nptsxyz = n
    iso%iregion_ap = iregion
    iso%rgn_x_ap = x

  end subroutine iso_apply_grid

  !> Stage and apply the sampling grid of isosurface iso (system isys)
  !> so that a newly created isosurface draws by itself, without the
  !> user having to commit one with the editor's Calculate grid
  !> button.
  module subroutine iso_autogrid(iso,isys)
    use systems, only: sys, sys_init, ok_system
    class(rep_isosurface), intent(inout) :: iso
    integer, intent(in) :: isys

    integer :: ilev0, n(3)
    real*8 :: box(3,0:3), pamax, pa, costest
    logical :: okbox

    if (.not.ok_system(isys,sys_init)) return
    if (.not.sys(isys)%goodfield(iso%fref%id)) return
    if (iso%nativeok(isys)) return

    ! the box the sampling covers; only a region mode needs one
    box = 0d0
    if (iso%iregion /= iso_region_cell) then
       call iso_region_to_box(isys,iso%iregion,iso%rgn_x,box,okbox)
       if (.not.okbox) return
    end if

    ! the level the isosurface was created with is the ceiling: this
    ! only coarsens a grid that would take too long, it does not
    ! override the preference with a finer one
    ilev0 = max(min(iso%ilevel,iso_nlevel),1)
    n = iso%staged_grid_size(isys,ilev0,box)
    if (all(n == 0)) return

    ! seconds per sample point
    costest = iso%measure_cost(isys,.true.)
    if (costest < 0d0) return

    ! the resolution the budget affords. If it is the level's own, that
    ! level is what gets applied -- a named level says more in the
    ! editor than the same grid spelled out as a custom one
    pamax = iso_level_ptsang(ilev0)
    pa = iso_auto_ptsang(costest,iso%staged_box_lengths(isys,box),pamax)
    if (pa < pamax) then
       iso%ilevel = iso_level_custom
       iso%icustom = iso_custom_ptsang
       iso%ptsangcustom = min(max(pa,iso_ptsang_min),iso_ptsang_max)
       n = iso%staged_grid_size(isys,iso_level_custom,box)
    else
       iso%ilevel = ilev0
    end if
    if (all(n == 0)) return
    call iso%apply_grid(n,iso%iregion,iso%rgn_x)

  end subroutine iso_autogrid

  !> Sampling-grid dimensions over the staged region of system isys
  !> (iso_region_* mode iregion, box from iso_region_to_box) at
  !> coarseness level ilevel: 0 = native (all-zero), named levels,
  !> or a custom grid given as nptscustom points or, if icustom is
  !> iso_custom_ptsang, a resolution ptsangcustom (points/ang). On
  !> the whole cell the lengths are those of the domain of grid field
  !> ifield (-1 or not a grid: the cell); elsewhere, the box's.
  module function iso_stage_grid_size(isys,ifield,iregion,ilevel,icustom,nptscustom,ptsangcustom,box,capped) result(n)
    integer, intent(in) :: isys, ifield, iregion, ilevel, icustom
    integer, intent(in) :: nptscustom(3)
    real*8, intent(in) :: ptsangcustom
    real*8, intent(in) :: box(3,0:3)
    logical, intent(out), optional :: capped
    integer :: n(3)

    if (ilevel > iso_nlevel .and. icustom == iso_custom_ptsang) then
       if (iregion == iso_region_cell) then
          n = iso_grid_size(isys,ilevel,capped=capped,ptsang=ptsangcustom,ifield=ifield)
       else
          n = iso_grid_size(isys,ilevel,capped=capped,ptsang=ptsangcustom,box=box)
       end if
    elseif (iregion == iso_region_cell) then
       n = iso_grid_size(isys,ilevel,nptscustom,capped,ifield=ifield)
    else
       n = iso_grid_size(isys,ilevel,nptscustom,capped,box=box)
    end if

  end function iso_stage_grid_size

  !> Edge lengths (angstrom) of the box the staged region of system
  !> isys samples: the domain of grid field ifield on the whole cell
  !> (-1 or not a grid: the cell), the box elsewhere.
  module function iso_stage_box_lengths(isys,ifield,iregion,box) result(alen)
    integer, intent(in) :: isys, ifield, iregion
    real*8, intent(in) :: box(3,0:3)
    real*8 :: alen(3)

    if (iregion == iso_region_cell) then
       alen = iso_box_lengths(isys,ifield=ifield)
    else
       alen = iso_box_lengths(isys,box=box)
    end if

  end function iso_stage_box_lengths

  !> Sampling-grid dimensions for isosurface iso of system isys at
  !> coarseness level ilevel over the staged region (box from
  !> iso_region_to_box): iso_stage_grid_size on the staged options
  !> (icustom overrides the staged custom mode).
  module function iso_staged_grid_size(iso,isys,ilevel,box,capped,icustom) result(n)
    class(rep_isosurface), intent(in) :: iso
    integer, intent(in) :: isys
    integer, intent(in) :: ilevel
    real*8, intent(in) :: box(3,0:3)
    logical, intent(out), optional :: capped
    integer, intent(in), optional :: icustom
    integer :: n(3)

    integer :: ic

    ic = iso%icustom
    if (present(icustom)) ic = icustom
    n = iso_stage_grid_size(isys,iso%domain_field(),iso%iregion,ilevel,ic,iso%nptscustom,&
       iso%ptsangcustom,box,capped)

  end function iso_staged_grid_size

  !> Edge lengths (angstrom) of the box the staged options of
  !> isosurface iso sample in system isys (box from iso_region_to_box).
  module function iso_staged_box_lengths(iso,isys,box) result(alen)
    class(rep_isosurface), intent(in) :: iso
    integer, intent(in) :: isys
    real*8, intent(in) :: box(3,0:3)
    real*8 :: alen(3)

    alen = iso_stage_box_lengths(isys,iso%domain_field(),iso%iregion,box)

  end function iso_staged_box_lengths

  !> Seconds per point of what the sampling loop of isosurface iso of
  !> system isys evaluates -- one orbital if an MO is selected, the
  !> quantity of the field otherwise -- with the current parallelism.
  !> A property of a field is the cost the field has measured,
  !> measured now if there is none and measure is set (over a
  !> representative domain, not the staged region). An expression is
  !> timed on the staged region (if measure), in batches of increasing
  !> size until the timing is meaningful, and kept in iso%costest.
  !> Negative if unknown.
  module function iso_measure_cost(iso,isys,measure) result(secs)
    use systems, only: field_cost
    use rhoplot, only: rhoplot_nti_request
    use interfaces_glfw, only: glfwGetTime
    use types, only: field_evaluation_avail
    class(rep_isosurface), intent(inout) :: iso
    integer, intent(in) :: isys
    logical, intent(in) :: measure
    real*8 :: secs

    integer :: idq, ntiq, nb
    real*8 :: t
    logical :: outdomain, ok, same
    real*8, allocatable :: ff(:,:,:)
    integer*8, allocatable :: key(:)
    character(len=:), allocatable :: qexpr
    type(field_evaluation_avail) :: req

    real*8, parameter :: timetarget = 0.1d0 ! measure until a batch takes this long
    integer, parameter :: nbmax = 40 ! largest batch: nbmax**3 points

    call quant_eval(iso%isexpr,iso%expr,iso%fref%id,iso%nti,idq,qexpr,ntiq)
    if (idq >= 0) then
       if (iso%imosel /= 0) then
          req = iso%mo_request()
       else
          req = rhoplot_nti_request(ntiq)
       end if
       secs = field_cost(isys,idq,measure,req)
    else
       ! an incomplete or wrong expression has no cost to measure. The
       ! cost is for the expression and the data of the fields at the
       ! time (costkey; the routines that edit the expression drop
       ! it): with other data it is not known, and it is measured
       ! once, so one that cannot be measured is not tried again
       ! until they change (this may be asked in every frame)
       if (quant_ready(iso%isexpr,iso%expr,iso%exprerr)) then
          call quant_key(isys,iso%isexpr,iso%fref,iso%nti,key)
          same = allocated(iso%costkey)
          if (same) same = (size(key,1) == size(iso%costkey,1))
          if (same) same = all(key == iso%costkey)
          if (.not.same) iso%costest = -1d0
          if (measure .and. .not.same) then
             call move_alloc(key,iso%costkey)
             nb = 4
             do while (.true.)
                t = glfwGetTime()
                call iso%sample(isys,(/nb,nb,nb/),iso%iregion,iso%rgn_x,0,0,ff,outdomain,ok)
                t = glfwGetTime() - t
                if (.not.ok) exit
                if (t >= timetarget .or. nb >= nbmax) then
                   iso%costest = t / real(nb,8)**3
                   exit
                end if
                nb = min(2 * nb,nbmax)
             end do
          end if
       end if
       secs = iso%costest
    end if

  end function iso_measure_cost

  !> Return true if the staged sampling grid (n, iregion, x) is already
  !> the applied state of isosurface iso. The region coordinates are
  !> irrelevant in whole-cell mode.
  module function iso_grid_isapplied(iso,n,iregion,x) result(isap)
    class(rep_isosurface), intent(in) :: iso
    integer, intent(in) :: n(3)
    integer, intent(in) :: iregion
    real*8, intent(in) :: x(3,0:3)
    logical :: isap

    isap = all(iso%nptsxyz == n) .and. (iso%iregion_ap == iregion)
    if (isap .and. iregion /= iso_region_cell) isap = all(iso%rgn_x_ap == x)

  end function iso_grid_isapplied

  !> The box sampled by an isosurface over field ifield of system isys
  !> with region mode iregion (coordinates x) on an n(1) x n(2) x n(3)
  !> grid: the region box if one is set, else the valid window of the
  !> grid domain for grid fields (a partial grid's box does not span
  !> the cell, and its faces cannot feed the interpolation stencil),
  !> else the unit cell. Returns the box origin x0c, its edge matrix
  !> xmat and inverse cmat, the mesh periodicity per0 (whether the
  !> triangulation wraps; a region never does), and the
  !> field-evaluation periodicity pereval (a property of the system:
  !> always periodic in crystals -- grd aborts otherwise -- so a region
  !> can span several cells; never periodic in molecules). Region and
  !> partial-grid boxes are scaled per axis by n/(n-1) so the n samples
  !> span them inclusively and the surface reaches the box faces; the
  !> periodic whole-cell paths keep the endpoint-exclusive convention.
  !> ok is false for a degenerate box, an empty interpolation window,
  !> or fewer than 2 points on an axis that needs the inclusive scaling.
  module subroutine iso_sample_domain(isys,ifield,iregion,x,n,xmat,x0c,cmat,per0,pereval,ok)
    use systems, only: sys
    use tools_math, only: matinv
    integer, intent(in) :: isys
    integer, intent(in) :: ifield
    integer, intent(in) :: iregion
    real*8, intent(in) :: x(3,0:3)
    integer, intent(in) :: n(3)
    real*8, intent(out) :: xmat(3,3)
    real*8, intent(out) :: x0c(3)
    real*8, intent(out) :: cmat(3,3)
    logical, intent(out) :: per0
    logical, intent(out) :: pereval
    logical, intent(out) :: ok

    integer :: i, ier
    real*8 :: fac(3), box(3,0:3), flo(3), fhi(3)

    ok = .true.
    fac = 1d0
    associate(c => sys(isys)%c)
      pereval = .not.c%ismolecule
      if (iregion /= iso_region_cell) then
         call iso_region_to_box(isys,iregion,x,box,ok)
         x0c = box(:,0)
         xmat = box(:,1:3)
         cmat = xmat
         if (ok) then
            call matinv(cmat,3,ier)
            ok = (ier == 0)
         end if
         per0 = .false.
         fac = real(n,8) / real(max(n-1,1),8)
      elseif (iso_isgridfield(isys,ifield)) then
         associate(g => sys(isys)%f(ifield)%grid)
           call g%get_domain(xmat,x0c,cmat,flo=flo,fhi=fhi)
           per0 = .not.c%ismolecule .and. .not.g%partial
           if (g%partial) then
              ! restrict the sampling to the window of the domain box
              ! where interpolation is valid (get_domain owns that rule)
              ! and sample it endpoint-inclusively, like a region box
              ok = all(fhi > flo)
              x0c = x0c + matmul(xmat,flo)
              fac = (fhi - flo) * real(n,8) / real(max(n-1,1),8)
           end if
         end associate
      else
         xmat = c%m_x2c
         cmat = c%m_c2x
         x0c = 0d0
         per0 = .not.c%ismolecule
      end if
    end associate

    ! apply the axis scaling; the inclusive paths need at least 2 points
    ! per axis to place samples on both faces
    if (any(fac /= 1d0)) ok = ok .and. all(n >= 2)
    if (ok) then
       do i = 1, 3
          xmat(:,i) = xmat(:,i) * fac(i)
          cmat(i,:) = cmat(i,:) / fac(i)
       end do
    end if

  end subroutine iso_sample_domain

  !> The box sampled by the applied state of isosurface iso in system
  !> isys (derived fresh from the applied user coordinates, so cell
  !> edits are tracked). Thin wrapper over iso_sample_domain, which
  !> owns the domain policy.
  module subroutine iso_sampled_box(iso,isys,xmat,x0c,cmat,per0,pereval,ok)
    class(rep_isosurface), intent(in) :: iso
    integer, intent(in) :: isys
    real*8, intent(out) :: xmat(3,3)
    real*8, intent(out) :: x0c(3)
    real*8, intent(out) :: cmat(3,3)
    logical, intent(out) :: per0
    logical, intent(out) :: pereval
    logical, intent(out) :: ok

    call iso_sample_domain(isys,iso%domain_field(),iso%iregion_ap,iso%rgn_x_ap,iso%nptsxyz,&
       xmat,x0c,cmat,per0,pereval,ok)

  end subroutine iso_sampled_box

  !> Return true if field ifield of system isys is an initialized grid
  !> field (the predicate behind the "native grid" coarseness level).
  module function iso_isgridfield(isys,ifield) result(isg)
    use systems, only: sys
    use fieldmod, only: type_grid
    integer, intent(in) :: isys
    integer, intent(in) :: ifield
    logical :: isg

    isg = sys(isys)%goodfield(ifield,type=type_grid)
    if (isg) isg = sys(isys)%f(ifield)%grid%isinit

  end function iso_isgridfield

  !> Select field ifield of system isys for isosurface iso: reset the
  !> region to the default for this system kind and re-run the
  !> quantity policy (set_quantity: default isovalue, grid coarseness
  !> and applied dimensions). The quantity (property or expression)
  !> stays unless value is set, which makes it the plain value of the
  !> field. All paths that change the isosurface field go through
  !> here, so the field invariants live in one place.
  module subroutine iso_set_field(iso,isys,ifield,value)
    use systems, only: sys, sys_init, ok_system
    class(rep_isosurface), intent(inout) :: iso
    integer, intent(in) :: isys
    integer, intent(in) :: ifield
    logical, intent(in), optional :: value

    if (.not.ok_system(isys,sys_init)) return
    call iso%fref%set(sys(isys),max(ifield,0))
    if (present(value)) then
       if (value) then
          iso%isexpr = .false.
          iso%nti = 0
       end if
    end if
    ! an MO selection belongs to the previous field, and so does the
    ! point of the crystal its isosurfaces were drawn at
    iso%imosel = 0
    iso%imoidx = 0
    iso%anchored = .false.
    ! a field change resets the region to the default for this system
    ! kind. A grid field comes with its own data domain, so the whole
    ! cell shows it right away; a field that has to be sampled gets, in
    ! a molecule (whose cell is an artifact), the box around the atoms
    ! instead of that cell
    if (iso_isgridfield(isys,iso%domain_field()) .or. .not.sys(isys)%c%ismolecule) then
       iso%iregion = iso_region_cell
    else
       iso%iregion = iso_region_bbox
    end if
    call iso_region_seed(isys,iso%iregion,iso%rgn_x)
    call iso%set_quantity(isys)

  end subroutine iso_set_field

  !> Apply a change of the quantity of isosurface iso of system isys
  !> (its kind, property or expression; set_field for the field
  !> itself): keep a single isosurface at the default level for it,
  !> drop the colors, the histogram, the cost and the stale
  !> out-of-domain warning of the previous one, and reset the grid
  !> coarseness (native for the value of a grid field, else a sampled
  !> level) together with its applied dimensions. The region stays.
  !> All paths that change what the isosurface shows go through here,
  !> so the level/quantity invariant lives in one place.
  module subroutine iso_set_quantity(iso,isys)
    use systems, only: sys_init, ok_system
    class(rep_isosurface), intent(inout) :: iso
    integer, intent(in) :: isys

    if (.not.ok_system(isys,sys_init)) return
    ! an MO is an orbital of the field itself
    if (.not.iso%isvalue()) then
       iso%imosel = 0
       iso%imoidx = 0
    end if
    ! the isovalues of the previous quantity mean nothing for this one:
    ! keep a single isosurface (with its color) at the new default
    ! level. Only the value of a field has statistics to choose it from
    ! now; any other quantity takes it from its first samples
    if (iso%niso < 1) call iso%add_iso()
    iso%niso = 1
    iso%isoval_pending = .not.iso%isvalue()
    if (.not.iso%isoval_pending) iso%slot(1)%isoval = iso_default_isovalue(isys,iso%fref%id)
    iso%slot(1)%built = .false.
    ! the colors mapped on the previous surface describe values that are
    ! gone. Dropping them is the whole statement: it is what the editor
    ! reads to know it has no legend to draw, and the rest of the map state
    ! (the values, the stamps) is rebuilt by color_slots on the resample this
    ! change forces. A new quantity does get its colormap and its range
    ! suggested again
    if (allocated(iso%slot(1)%mesh%rgbv)) deallocate(iso%slot(1)%mesh%rgbv)
    iso%slot(1)%shown = .true. ! the surviving isosurface is the only one there is
    iso%slot(1)%icmap_auto = .true.
    iso%slot(1)%maprange_auto = .true.
    iso%slot(1)%maperr = ""
    ! the native grid when there is one; otherwise a sampled level,
    ! the one in use if it is one
    if (iso%nativeok(isys)) then
       iso%ilevel = 0
    elseif (iso%ilevel == 0) then
       iso%ilevel = iso_defaultlevel
    end if
    iso%costest = -1d0
    if (allocated(iso%costkey)) deallocate(iso%costkey)
    iso%outdomain = .false.
    ! the histogram and the range describe the previous quantity's data
    iso%nhist = 0
    iso%hist_xscale = 0 ! the new quantity suggests its own axis scale
    iso%frange = (/1d0,-1d0/)
    ! apply an all-zero grid: on the native grid this is the grid itself
    ! (cheap, built immediately); for anything else it means "not
    ! generated yet" -- sampling can be expensive, so nothing is built
    ! until the user commits a grid with the editor's Calculate grid
    ! button
    call iso%apply_grid((/0,0,0/),iso%iregion,iso%rgn_x)

  end subroutine iso_set_quantity

  !> The expression of isosurface iso was edited (a keystroke of the
  !> editor). Unlike a new quantity (set_quantity), this keeps the
  !> isosurfaces and their colors: the user is most likely fixing the
  !> expression that produced them. The first level is chosen again
  !> from the new samples, unless the user sets it before, and the
  !> grid is un-applied so nothing is sampled at every keystroke: the
  !> surface comes back with the editor's Calculate grid button.
  module subroutine iso_edit_expr(iso)
    class(rep_isosurface), intent(inout) :: iso

    iso%isoval_pending = .true.
    iso%costest = -1d0
    if (allocated(iso%costkey)) deallocate(iso%costkey)
    iso%outdomain = .false.
    call iso%apply_grid((/0,0,0/),iso%iregion,iso%rgn_x)

  end subroutine iso_edit_expr

  !> Whether the quantity of isosurface iso is the plain value of its
  !> field: the one with a native grid, grid statistics for its
  !> default isovalue, and molecular orbitals.
  module function iso_isvalue(iso) result(isv)
    class(rep_isosurface), intent(in) :: iso
    logical :: isv

    isv = .not.iso%isexpr .and. iso%nti == 0

  end function iso_isvalue

  !> Whether the native grid is available to isosurface iso of system
  !> isys: its quantity is the value of a grid field.
  module function iso_nativeok(iso,isys) result(ok)
    class(rep_isosurface), intent(in) :: iso
    integer, intent(in) :: isys
    logical :: ok

    ok = iso%isvalue() .and. iso_isgridfield(isys,iso%fref%id)

  end function iso_nativeok

  !> The field whose domain limits the sampling of isosurface iso (a
  !> partial grid cannot be evaluated beyond its window): its field,
  !> for a property of it; none (-1) for an expression, which is
  !> evaluated wherever its fields allow.
  module function iso_domain_field(iso) result(ifield)
    class(rep_isosurface), intent(in) :: iso
    integer :: ifield

    ifield = iso%fref%id
    if (iso%isexpr) ifield = -1

  end function iso_domain_field

  !> Whether the samples of isosurface iso in system isys were taken
  !> for a quantity other than the current one (or never taken): the
  !> keys of quant_key, and the expression itself.
  module function iso_quant_stale(iso,isys) result(stale)
    class(rep_isosurface), intent(in) :: iso
    integer, intent(in) :: isys
    logical :: stale

    integer*8, allocatable :: key(:)

    stale = .true.
    if (.not.allocated(iso%qkey_built)) return
    call quant_key(isys,iso%isexpr,iso%fref,iso%nti,key)
    if (size(key,1) /= size(iso%qkey_built,1)) return
    if (any(key /= iso%qkey_built)) return
    if (iso%isexpr) then
       if (.not.allocated(iso%expr_built)) return
       if (iso%expr_built /= trim(iso%expr)) return
    end if
    stale = .false.

  end function iso_quant_stale

  !> Color isosurface s by the values of field ifield of system isys,
  !> through colormap icmap (iw_cmap_*) between the values maprange;
  !> without them, the colormap and the range follow the values on
  !> the surface until the user sets them.
  module subroutine iso_slot_set_map_field(s,isys,ifield,icmap,maprange)
    use systems, only: sys
    class(iso_slot), intent(inout) :: s
    integer, intent(in) :: isys, ifield
    integer, intent(in), optional :: icmap
    real*8, intent(in), optional :: maprange(2)

    s%imap_mode = iso_map_field
    call s%mapref%set(sys(isys),ifield)
    s%icmap_auto = .not.present(icmap)
    if (present(icmap)) s%icmap = icmap
    s%maprange_auto = .not.present(maprange)
    if (present(maprange)) s%maprange = maprange

  end subroutine iso_slot_set_map_field

  !> Add an isosurface to isosurface object iso. Without isoval, the new
  !> level is chosen from the ones already there: the negative
  !> counterpart of the last isovalue if the data reach that far and no
  !> negative level is shown yet (the +/- pair of an orbital or a
  !> deformation density), otherwise half of it; the first isosurface of
  !> all takes the last-resort default. Without rgb, the color is the
  !> first one of the palette that no isosurface is using, so a new
  !> isosurface is visibly distinct from the others without the user
  !> having to pick.
  module subroutine iso_add_iso(iso,isoval,rgb)
    class(rep_isosurface), intent(inout) :: iso
    real*8, intent(in), optional :: isoval
    real(c_float), intent(in), optional :: rgb(3)

    integer :: i, j
    real*8 :: val
    logical :: used, haverange
    type(iso_slot), allocatable :: aux(:)

    ! grow the list
    if (.not.allocated(iso%slot)) allocate(iso%slot(4))
    if (iso%niso >= size(iso%slot)) then
       allocate(aux(2*size(iso%slot)))
       aux(1:iso%niso) = iso%slot(1:iso%niso)
       call move_alloc(aux,iso%slot)
    end if
    iso%niso = iso%niso + 1

    ! the level
    haverange = (iso%frange(1) <= iso%frange(2))
    if (present(isoval)) then
       val = isoval
    elseif (iso%niso == 1) then
       val = iso_isoval_def
    else
       val = iso%slot(iso%niso-1)%isoval
       if (haverange .and. all(iso%slot(1:iso%niso-1)%isoval > 0d0) .and. -val > iso%frange(1)) then
          val = -val
       else
          val = 0.5d0 * val
       end if
       ! a derived level outside the data shows nothing: fall back to
       ! halfway between the data limit and the outermost level there
       ! already, which is inside the data and distinct from all of them.
       ! (Not the middle of the range: value distributions are strongly
       ! skewed -- the reason the default level is a charge quantile --
       ! so the midpoint of a density is deep in the nuclear cusps.)
       if (haverange) then
          if (val <= iso%frange(1)) &
             val = 0.5d0 * (iso%frange(1) + minval(iso%slot(1:iso%niso-1)%isoval))
          if (val >= iso%frange(2)) &
             val = 0.5d0 * (iso%frange(2) + maxval(iso%slot(1:iso%niso-1)%isoval))
       end if
    end if

    ! the color: first palette entry no other isosurface is using
    iso%slot(iso%niso) = iso_slot(uid=new_uid(),isoval=val)
    if (present(rgb)) then
       iso%slot(iso%niso)%rgb = rgb
    else
       do i = 1, iso_npalette
          used = .false.
          do j = 1, iso%niso-1
             used = used .or. all(abs(iso%slot(j)%rgb - iso_rgb_palette(:,i)) < iso_rgb_tol)
          end do
          if (.not.used) exit
       end do
       if (i > iso_npalette) i = 1 ! all of them are in use: start over
       iso%slot(iso%niso)%rgb = iso_rgb_palette(:,i)
    end if

  end subroutine iso_add_iso

  !> Remove isosurface i from isosurface object iso. The isosurfaces
  !> above it move down whole (mesh and build stamp included), so they
  !> are not rebuilt. An isosurface object with no isosurfaces left is
  !> valid but draws nothing, so the caller decides whether to keep the
  !> last one (the editor does).
  module subroutine iso_del_iso(iso,i)
    class(rep_isosurface), intent(inout) :: iso
    integer, intent(in) :: i

    integer :: j

    if (i < 1 .or. i > iso%niso) return
    do j = i, iso%niso-1
       iso%slot(j) = iso%slot(j+1)
    end do
    iso%niso = iso%niso - 1
    ! the vacated entry still holds a copy of the triangulation that moved
    ! down; drop it instead of keeping a whole mesh alive unreachable
    iso%slot(iso%niso+1) = iso_slot()

  end subroutine iso_del_iso

  !> Recompute the value range and the plottable histogram of
  !> isosurface object iso from the data ff. Stamped with the samples,
  !> so it describes whatever the meshes were last built from. A
  !> pending default level (set_quantity) is chosen from these data.
  module subroutine iso_stamp_histogram(iso,ff)
    use grid3mod, only: field_stats
    class(rep_isosurface), intent(inout) :: iso
    real*8, intent(in) :: ff(:,:,:)

    integer :: i, is, idef
    real*8 :: hy(iso_nhist,hscale_num), dh, e1, e2, fmean, amean, frms, qlevel

    if (.not.allocated(iso%hist_x)) then
       allocate(iso%hist_x(2*iso_nhist,hscale_num),iso%hist_y(2*iso_nhist,hscale_num),&
          iso%hist_q(iso_nhist),iso%hist_v(iso_nhist))
       iso%hist_x = 0._c_double
       iso%hist_y = 0._c_double
    end if
    call field_stats(ff,fmin=iso%frange(1),fmax=iso%frange(2),fmean=fmean,famean=amean,&
       frms=frms,qlevel=qlevel,qfrac=iso_qcharge_def,hist=hy,&
       hrange=iso%hist_range,hhave=iso%hist_have,hcumq=iso%hist_q,&
       hcumv=iso%hist_v,hcumrange=iso%hist_cumrange,hdef=idef)
    ! the default level of a quantity without grid statistics, from
    ! its first samples (the rule of iso_default_isovalue)
    if (iso%isoval_pending .and. iso%niso >= 1) then
       if (iso%frange(2) > iso%frange(1)) then
          iso%slot(1)%isoval = isovalue_rule(iso%frange(1),iso%frange(2),fmean,amean,frms,qlevel)
          iso%slot(1)%built = .false.
       end if
       iso%isoval_pending = .false.
    end if
    ! take the suggested scale while the user has not chosen one, and
    ! whenever the chosen one is not available for this data
    if (iso%hist_xscale < 1 .or. iso%hist_xscale > hscale_num) then
       iso%hist_xscale = idef
    elseif (.not.iso%hist_have(iso%hist_xscale)) then
       iso%hist_xscale = idef
    end if
    ! staircase per scale, in field units (the axis applies the transform)
    do is = 1, hscale_num
       if (.not.iso%hist_have(is)) cycle
       dh = (iso%hist_range(2,is) - iso%hist_range(1,is)) / real(iso_nhist,8)
       do i = 1, iso_nhist
          e1 = iso%hist_range(1,is) + real(i-1,8)*dh
          e2 = iso%hist_range(1,is) + real(i,8)*dh
          if (is == hscale_log) then
             e1 = 10d0**e1
             e2 = 10d0**e2
          elseif (is == hscale_asinh) then
             e1 = 2d0 * sinh(0.5d0*e1)
             e2 = 2d0 * sinh(0.5d0*e2)
          end if
          iso%hist_x(2*i-1,is) = real(e1,c_double)
          iso%hist_x(2*i,is) = real(e2,c_double)
          iso%hist_y(2*i-1,is) = real(max(hy(i,is),0.5d0),c_double)
          iso%hist_y(2*i,is) = real(max(hy(i,is),0.5d0),c_double)
       end do
    end do
    ! a constant (or empty) field has no distribution to show
    if (any(iso%hist_have)) then
       iso%nhist = 2*iso_nhist
    else
       iso%nhist = 0
    end if

  end subroutine iso_stamp_histogram

  !> Move the caches of isosurface object iso into c (iso_cache): the
  !> field samples, the groups, the meshes and map values of the
  !> isosurfaces, the histogram, and their keys. The settings stay; put
  !> them back with cache_put.
  module subroutine iso_cache_take(iso,c)
    class(rep_isosurface), intent(inout) :: iso
    type(iso_cache), intent(inout) :: c

    integer :: k

    c = iso_cache()
    c%have = .true.
    call move_alloc(iso%ff,c%ff)
    call move_alloc(iso%lbl,c%lbl)
    call move_alloc(iso%hist_x,c%hist_x)
    call move_alloc(iso%hist_y,c%hist_y)
    call move_alloc(iso%hist_q,c%hist_q)
    call move_alloc(iso%hist_v,c%hist_v)
    if (allocated(iso%slot)) then
       allocate(c%slot(size(iso%slot,1)))
       do k = 1, size(iso%slot,1)
          call slot_cache_move(iso%slot(k),c%slot(k))
       end do
    end if
    call move_alloc(iso%qkey_built,c%qkey_built)
    call move_alloc(iso%expr_built,c%expr_built)
    c%imosel_built = iso%imosel_built
    c%imoidx_built = iso%imoidx_built
    c%ihighlight_built = iso%ihighlight_built
    c%nptsxyz_built = iso%nptsxyz_built
    c%iregion_built = iso%iregion_built
    c%rgn_x_built = iso%rgn_x_built
    c%per0_built = iso%per0_built
    c%ioff_built = iso%ioff_built
    c%outdomain = iso%outdomain
    c%time_built = iso%time_built
    c%frange = iso%frange
    c%hist_have = iso%hist_have
    c%hist_range = iso%hist_range
    c%hist_cumrange = iso%hist_cumrange
    c%nhist = iso%nhist

  end subroutine iso_cache_take

  !> Put the caches in c (taken by cache_take, maybe from another copy of
  !> the same object) into isosurface object iso, whose settings stay;
  !> the keys then say what has to be made again. Each isosurface takes
  !> the cached one at its level (the one at its own place first), so an
  !> isosurface added or removed in between does not hand its mesh to
  !> another; one with none is triangulated again. If c holds nothing,
  !> the samples are taken again. c is left empty.
  module subroutine iso_cache_put(iso,c)
    class(rep_isosurface), intent(inout) :: iso
    type(iso_cache), intent(inout) :: c

    integer :: k, j, nc
    logical, allocatable :: used(:)
    type(iso_slot) :: empty

    call move_alloc(c%ff,iso%ff)
    call move_alloc(c%lbl,iso%lbl)
    call move_alloc(c%hist_x,iso%hist_x)
    call move_alloc(c%hist_y,iso%hist_y)
    call move_alloc(c%hist_q,iso%hist_q)
    call move_alloc(c%hist_v,iso%hist_v)
    nc = 0
    if (allocated(c%slot)) nc = size(c%slot,1)
    allocate(used(nc))
    used = .false.
    if (allocated(iso%slot)) then
       do k = 1, size(iso%slot,1)
          j = 0
          if (k <= nc) then
             if (.not.used(k) .and. c%slot(k)%isoval_built == iso%slot(k)%isoval) j = k
          end if
          if (j == 0 .and. nc > 0) j = findloc(c%slot(:)%isoval_built == iso%slot(k)%isoval .and. .not.used,&
             .true.,1)
          if (j > 0) then
             used(j) = .true.
             call slot_cache_move(c%slot(j),iso%slot(k))
          else
             call slot_cache_move(empty,iso%slot(k))
          end if
       end do
    end if

    if (c%have) then
       call move_alloc(c%qkey_built,iso%qkey_built)
       call move_alloc(c%expr_built,iso%expr_built)
       iso%imosel_built = c%imosel_built
       iso%imoidx_built = c%imoidx_built
       iso%ihighlight_built = c%ihighlight_built
       iso%nptsxyz_built = c%nptsxyz_built
       iso%iregion_built = c%iregion_built
       iso%rgn_x_built = c%rgn_x_built
       iso%per0_built = c%per0_built
       iso%ioff_built = c%ioff_built
       iso%outdomain = c%outdomain
       iso%time_built = c%time_built
       iso%frange = c%frange
       iso%hist_have = c%hist_have
       iso%hist_range = c%hist_range
       iso%hist_cumrange = c%hist_cumrange
       iso%nhist = c%nhist
    else
       if (allocated(iso%qkey_built)) deallocate(iso%qkey_built)
       iso%nhist = 0
    end if
    c = iso_cache()

  end subroutine iso_cache_put

  !> Stamp the keys of isosurface object iso in system isys that say
  !> its field samples are current: the quantity they were taken for
  !> (quant_key, with the data of its fields) and its expression, the
  !> MO they show, the applied grid and region they were taken on, and
  !> the time. The single writer of the sample state, read back by
  !> quant_stale and the staleness test in add_isosurface_meshes.
  module subroutine iso_stamp_built(iso,isys)
    use interfaces_glfw, only: glfwGetTime
    class(rep_isosurface), intent(inout) :: iso
    integer, intent(in) :: isys

    call quant_key(isys,iso%isexpr,iso%fref,iso%nti,iso%qkey_built)
    iso%expr_built = trim(iso%expr)
    iso%imosel_built = iso%imosel
    iso%imoidx_built = iso%imoidx
    iso%nptsxyz_built = iso%nptsxyz
    iso%iregion_built = iso%iregion_ap
    iso%rgn_x_built = iso%rgn_x_ap
    iso%time_built = glfwGetTime()

  end subroutine iso_stamp_built

  !> Sample the quantity of isosurface iso (system isys), or the MO
  !> imoidx of its field if imosel is nonzero, on a grid of n points
  !> over the region iregion with coordinates x (the applied state or
  !> a staged one: iso is not modified, so a blocking job can sample
  !> first and apply the grid only if it was not cancelled), into ff.
  !> outdomain: some samples fell where the quantity cannot be
  !> evaluated (they are zeros). ok is false if the box is degenerate.
  !> The loop can be cancelled (ff is then incomplete) and reports its
  !> progress.
  module subroutine iso_sample(iso,isys,n,iregion,x,imosel,imoidx,ff,outdomain,ok)
    use systems, only: sys
    use rhoplot, only: rhoplot_nti_request, rhoplot_nti_value
    use global, only: abort_poll, progress_start, progress_step
    use types, only: scalar_value, field_evaluation_avail, fieldeval_category_mo, vstring
    class(rep_isosurface), intent(in) :: iso
    integer, intent(in) :: isys
    integer, intent(in) :: n(3)
    integer, intent(in) :: iregion
    real*8, intent(in) :: x(3,0:3)
    integer, intent(in) :: imosel
    integer, intent(in) :: imoidx
    real*8, allocatable, intent(inout) :: ff(:,:,:)
    logical, intent(out) :: outdomain
    logical, intent(out) :: ok

    integer :: j, k, l, idq, ntiq
    logical :: per0, pereval, lval, linvalid
    real*8 :: xp(3), xmat(3,3), cmat(3,3), x0c(3), val
    type(scalar_value) :: res
    type(vstring) :: lerrs
    type(field_evaluation_avail) :: request
    character(len=:), allocatable :: qexpr

    outdomain = .false.
    call iso_sample_domain(isys,iso%domain_field(),iregion,x,n,xmat,x0c,cmat,per0,pereval,ok)
    if (.not.ok) return
    if (allocated(ff)) deallocate(ff)
    allocate(ff(n(1),n(2),n(3)))

    ! what is evaluated: an orbital of the field (an MO-only request
    ! makes grd skip the density work; the request of iso_mo_request),
    ! the value of the field, another property of it, or an
    ! expression. Samples where it cannot be evaluated -- outside the
    ! domain of the field (e.g. a region beyond the cell of a grid
    ! field), too close to a partial grid's edge for the interpolation
    ! stencil, or an expression that fails there -- come back as
    ! zeros; remember that it happened so the editor can warn. The
    ! private error string of the expression is in a vstring:
    ! gfortran mishandles private deferred-length character variables
    call quant_eval(iso%isexpr,iso%expr,iso%fref%id,iso%nti,idq,qexpr,ntiq)
    if (imosel /= 0) then
       call request%clear()
       request%avail(fieldeval_category_mo) = .true.
       request%moini = imosel
       request%moend = imoidx
    elseif (idq >= 0) then
       request = rhoplot_nti_request(ntiq)
    end if
    linvalid = .false.
    call progress_start(n(3)*n(2),"lines")
    !$omp parallel do private(xp,res,lval,val,lerrs) schedule(dynamic) collapse(2) reduction(.or.:linvalid)
    do l = 1, n(3)
       do k = 1, n(2)
          if (abort_poll()) cycle
          do j = 1, n(1)
             xp = x0c + matmul(xmat,(/real(j-1,8)/n(1),real(k-1,8)/n(2),real(l-1,8)/n(3)/))
             if (imosel /= 0) then
                call sys(isys)%f(iso%fref%id)%grd(xp,request,res,periodic=pereval)
                lval = res%satisfied
                val = res%fspc
             elseif (idq < 0) then
                lerrs%s = ""
                val = sys(isys)%eval(qexpr,lerrs%s,xp)
                lval = (len_trim(lerrs%s) == 0)
             elseif (ntiq == 0) then
                val = sys(isys)%f(idq)%grd0(xp,periodic=pereval,valid=lval)
             else
                call sys(isys)%f(idq)%grd(xp,request,res,periodic=pereval)
                lval = res%valid
                val = rhoplot_nti_value(res,ntiq)
             end if
             if (lval) then
                ff(j,k,l) = val
             else
                ff(j,k,l) = 0d0
             end if
             linvalid = linvalid .or. .not.lval
          end do
          call progress_step()
       end do
    end do
    !$omp end parallel do
    outdomain = linvalid

  end subroutine iso_sample

  !> Install lbl (moved in) as the grouping of the grid points of
  !> isosurface object iso: the group of each point (0 = none), on the
  !> grid the isosurfaces are built from. A new generation, so the
  !> vertex groups cached on the isosurfaces are redone.
  module subroutine iso_set_groups(iso,lbl)
    class(rep_isosurface), intent(inout) :: iso
    integer, allocatable, intent(inout) :: lbl(:,:,:)

    if (allocated(iso%lbl)) deallocate(iso%lbl)
    call move_alloc(lbl,iso%lbl)
    iso%lblgen = iso%lblgen + 1

  end subroutine iso_set_groups

  !> Drop the grouping of the grid points of isosurface object iso
  !> and its highlight (an object that outlives the window that
  !> grouped it).
  module subroutine iso_clear_groups(iso)
    class(rep_isosurface), intent(inout) :: iso

    if (allocated(iso%lbl)) deallocate(iso%lbl)
    iso%lblgen = iso%lblgen + 1
    iso%ihighlight = 0

  end subroutine iso_clear_groups

  !> Install ff as the field samples of isosurface object iso in system
  !> isys, as if the renderer had just taken them: refresh the
  !> histogram, stamp the keys that say the samples are current for the
  !> selected field, MO, and applied grid, and drop the cached
  !> triangulations (the data changed even though the levels did not).
  !> The counterpart of the sampling loop in add_draw_elements, for a
  !> producer that samples or keeps its own grids -- the blocking jobs
  !> of the editor and the MO window, and the MO window's cache.
  module subroutine iso_set_samples(iso,isys,ff,outdomain)
    class(rep_isosurface), intent(inout) :: iso
    integer, intent(in) :: isys
    real*8, intent(in) :: ff(:,:,:)
    logical, intent(in) :: outdomain

    integer :: i

    iso%ff = ff
    iso%outdomain = outdomain
    call iso%stamp_histogram(ff)

    ! the samples describe this field, this MO, and this applied grid
    call iso%stamp_built(isys)

    ! the levels did not move but the data under them did (slot may be
    ! unallocated, so no array section here)
    do i = 1, iso%niso
       iso%slot(i)%built = .false.
    end do

  end subroutine iso_set_samples

  !> Return true if the applied state of isosurface iso in system isys
  !> describes a generated isosurface: a sampled grid has been
  !> committed, or the value of a grid field is shown over the whole
  !> cell (built directly from its data). False means nothing is drawn until
  !> the user commits a grid with the editor's Calculate grid button.
  !> The single decoder of the all-zero nptsxyz sentinel; the renderer
  !> and the editor warning both call it.
  module function iso_isgenerated(iso,isys) result(gen)
    class(rep_isosurface), intent(in) :: iso
    integer, intent(in) :: isys
    logical :: gen

    gen = any(iso%nptsxyz /= 0) .or. (iso%nativeok(isys) .and. iso%iregion_ap == iso_region_cell)

  end function iso_isgenerated

  !> The default isovalue for data with minimum fmin, maximum fmax,
  !> mean fmean, mean of |f| amean, rms frms, and qlevel = the level of
  !> |f| that encloses iso_qcharge_def of its integral: the policy of
  !> iso_default_isovalue, for data without a nuclear-cusp test.
  function isovalue_rule(fmin,fmax,fmean,amean,frms,qlevel) result(isoval)
    real*8, intent(in) :: fmin, fmax, fmean, amean, frms, qlevel
    real*8 :: isoval

    if (max(abs(fmin),abs(fmax)) > iso_spikeratio * amean) then
       ! qlevel is a level of |f|: use it on the side the field lives on
       if (fmax > 0d0) then
          isoval = qlevel
       else
          isoval = -qlevel
       end if
    elseif (fmin >= 0d0) then
       isoval = 2d0 * fmean
    else
       isoval = 2d0 * frms
    end if
    if (isoval <= fmin .or. isoval >= fmax) isoval = 0.5d0 * (fmin + fmax)

  end function isovalue_rule

  !> Move the cached mesh, map values, and keys of isosurface a into b
  !> (an empty a, as built by default, marks b as not built).
  subroutine slot_cache_move(a,b)
    type(iso_slot), intent(inout) :: a, b

    call move_alloc(a%mesh%x,b%mesh%x)
    call move_alloc(a%mesh%nrm,b%mesh%nrm)
    call move_alloc(a%mesh%idx,b%mesh%idx)
    call move_alloc(a%mesh%rgbv,b%mesh%rgbv)
    call move_alloc(a%mesh%xrep,b%mesh%xrep)
    b%mesh%nv = a%mesh%nv
    b%mesh%nf = a%mesh%nf
    b%mesh%rgb = a%mesh%rgb
    b%mesh%alpha = a%mesh%alpha
    call move_alloc(a%mapval,b%mapval)
    call move_alloc(a%mapok,b%mapok)
    call move_alloc(a%grp,b%grp)
    b%grp_gen = a%grp_gen
    b%mapoutdomain = a%mapoutdomain
    b%built = a%built
    b%isoval_built = a%isoval_built
    b%imap_built = a%imap_built
    b%mapexpr_built = a%mapexpr_built
    b%icmap_built = a%icmap_built
    b%maprange_built = a%maprange_built

  end subroutine slot_cache_move

end submodule iso
