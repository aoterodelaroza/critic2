! Copyright (c) 2007-2022 Alberto Otero de la Roza <aoterodelaroza@gmail.com>,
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

! Structure class and routines for molecular and crystal structure computations
submodule (crystalmod) proc
  implicit none

contains

  !> Initialize the struct arrays
  module subroutine struct_init(c)
    use param, only: isformat_r_unknown
    class(crystal), intent(inout) :: c

    integer :: i

    ! array initialization values
    integer, parameter :: mspc0 = 4
    integer, parameter :: mneq0 = 4
    integer, parameter :: mcel0 = 10

    ! deallocate all the arrays and reinitialize
    call c%end()

    ! allocate space for atoms
    if (.not.allocated(c%spc)) allocate(c%spc(mspc0))
    if (.not.allocated(c%at)) allocate(c%at(mneq0))
    if (.not.allocated(c%atcel)) allocate(c%atcel(mcel0))
    c%nspc = 0
    c%nneq = 0
    c%ncel = 0
    c%haveocc = .false.

    ! nullify metrics
    c%aa = 0d0
    c%bb = 0d0
    c%ar = 0d0
    c%omega = 0d0
    c%gtensor = 0d0
    c%grtensor = 0d0
    c%m_x2c = 0d0
    c%m_c2x = 0d0
    c%m_rx2rc = 0d0
    c%m_rc2rx = 0d0
    c%n2_x2c = 0d0
    c%n2_c2x = 0d0

    ! no symmetry
    call c%clearsym()
    call c%pg%clear()

    ! no molecule
    c%ismolecule = .false.
    c%molx0 = 0d0
    c%x0file = 0d0
    c%molborder = 0d0

    ! no ws
    c%ws_nv = 0
    c%ws_nf = 0
    c%ws_mnfv = 0
    if (allocated(c%ws_ineighx)) deallocate(c%ws_ineighx)
    if (allocated(c%ws_ineighxr)) deallocate(c%ws_ineighxr)
    if (allocated(c%ws_ineighc)) deallocate(c%ws_ineighc)
    if (allocated(c%ws_nside)) deallocate(c%ws_nside)
    if (allocated(c%ws_iside)) deallocate(c%ws_iside)
    if (allocated(c%ws_x)) deallocate(c%ws_x)
    c%isortho = .false.
    c%isortho_del = .false.

    ! initialize species
    do i = 1, mspc0
       c%spc(i)%name = ""
       c%spc(i)%z = 0
    end do

    ! no molecular fragments
    c%nmol = 0
    c%nmoldiscrete = 0
    if (allocated(c%nstar)) deallocate(c%nstar)
    if (allocated(c%mol)) deallocate(c%mol)
    c%nlvac = 0
    c%lvac = 0
    c%lcon = 0
    c%vaclength = 0d0
    c%vacbot = 0d0
    c%vactop = 0d0
    if (allocated(c%idatcelmol)) deallocate(c%idatcelmol)
    if (allocated(c%lvecmolc)) deallocate(c%lvecmolc)

    ! no 3d molecular crystals
    c%ismol3d = .false.

    ! the crystal is not initialized until struct_new is run
    c%file = ""
    c%libname = ""
    c%isformat = isformat_r_unknown
    c%isinit = .false.
    c%havesym = 0

  end subroutine struct_init

  !> Terminate allocated arrays
  pure module subroutine struct_end(c)
    use param, only: isformat_r_unknown
    class(crystal), intent(inout) :: c

    c%isinit = .false.
    if (allocated(c%spc)) deallocate(c%spc)
    if (allocated(c%at)) deallocate(c%at)
    if (allocated(c%atcel)) deallocate(c%atcel)
    if (allocated(c%cen)) deallocate(c%cen)
    if (allocated(c%ws_iside)) deallocate(c%ws_iside)
    if (allocated(c%ws_x)) deallocate(c%ws_x)
    if (allocated(c%nstar)) deallocate(c%nstar)
    if (allocated(c%mol)) deallocate(c%mol)
    if (allocated(c%idatcelmol)) deallocate(c%idatcelmol)
    if (allocated(c%lvecmolc)) deallocate(c%lvecmolc)
    c%isinit = .false.
    c%havesym = 0
    c%file = ""
    c%libname = ""
    c%isformat = isformat_r_unknown
    c%nspc = 0
    c%nneq = 0
    c%ncel = 0
    c%neqv = 0
    c%ncv = 0
    c%ismolecule = .false.
    c%molx0 = 0d0
    c%x0file = 0d0
    c%molborder = 0d0
    c%ws_nv = 0
    c%ws_nf = 0
    c%ws_mnfv = 0
    c%nmol = 0
    c%nmoldiscrete = 0
    c%nlvac = 0
    c%ismol3d = .false.
    call c%vib%end()

  end subroutine struct_end

  !> A short label for where this structure came from: the file it was
  !> read from or, if it was not read from a file, the library entry
  !> name. Empty for a structure generated in memory, which has neither.
  module function origin_label(c) result(str)
    class(crystal), intent(in) :: c
    character(len=:), allocatable :: str

    if (len_trim(c%file) > 0) then
       str = trim(c%file)
    else
       str = trim(c%libname)
    end if

  end function origin_label

  !> Create a new, complete crystal/molecule from a crystal seed. This
  !> routine never stops the program: on failure it returns the reason
  !> in errmsg (empty string on success) and leaves the crystal
  !> uninitialized (c%isinit is .false.), and it is up to the caller to
  !> report or recover. If noenv is present and true, do not load the
  !> atomic grids or the environment.
  module subroutine struct_new(c,seed,errmsg,noenv,ti)
    use crystalseedmod, only: crystalseed
    use grid1mod, only: grid1_register_ae
    use global, only: crsmall, molsmall, atomeps_structnew, bondfactor, symprec
    use tools_math, only: m_x2c_from_cellpar, m_c2x_from_cellpar, matinv, &
       cellpar_from_metric
    use tools_io, only: ferror, warning, string, usegui
    use types, only: realloc
    use param, only: eyet, eye, atmcov, icrd_crys
    class(crystal), intent(inout) :: c
    type(crystalseed), intent(in) :: seed
    character(len=:), allocatable, intent(out) :: errmsg
    logical, intent(in), optional :: noenv
    type(thread_info), intent(in), optional :: ti

    real*8 :: g(3,3), xmax(3), xmin(3), xcm(3), border, xx(3), delta(3)
    logical :: good, good2, doenv, copybonds, envbuilt, hascoinc
    integer :: i, j, k, l, iat, newmult, nclose
    real*8, allocatable :: atpos(:,:), occcel(:)
    integer, allocatable :: irotm(:), icenv(:), eidclose(:)
    logical, allocatable :: useatom(:)
    character*10, allocatable :: name(:)
    character(len=:), allocatable :: errmsg0
    logical :: haveatoms
    integer, allocatable :: igroup(:) !< coincident-atom grouping (mixed sites)
    integer, allocatable :: gis(:) !< species of the occupants of one mixed-site group
    integer, allocatable :: gidx(:) !< seed-atom index of each occupant (for the name)
    real*8, allocatable :: gocc(:) !< occupancy of the occupants of one mixed-site group
    integer :: ng, m, irep, iz1, iz2
    real*8 :: osum, otmp

    errmsg = ""

    ! check the seed for internal consistency
    call seed%check(errmsg0)
    if (len_trim(errmsg0) > 0) then
       errmsg = errmsg0
       return
    end if

    ! initialize the structure
    call c%init()
    c%ismolecule = seed%ismolecule
    c%file = seed%file
    c%libname = seed%libname
    c%isformat = seed%isformat

    !! first the cell, then the atoms !!

    ! if this is a molecule, calculate the center and encompassing cell
    border = max(seed%border,1d-6)
    if (seed%ismolecule .and. seed%nat > 0) then
       xmax = -1d40
       xmin =  1d40
       do i = 1, seed%nat
          do j = 1, 3
             xmax(j) = max(seed%x(j,i)+border,xmax(j))
             xmin(j) = min(seed%x(j,i)-border,xmin(j))
          end do
       end do
       if (seed%cubic) then
          xmin = minval(xmin)
          xmax = maxval(xmax)
       end if
       xcm = xmin + 0.5d0 * (xmax-xmin)
    else
       xmax = 1d0
       xcm = 0.5d0
       xmin = 0d0
    end if

    ! basic cell and centering information
    if (seed%useabr == 0) then
       ! a molecule for which no cell has been given (seed%check guarantees
       ! useabr==0 implies ismolecule)
       c%aa = xmax - xmin
       c%bb = 90d0

       c%m_x2c = m_x2c_from_cellpar(c%aa,c%bb)
       c%m_c2x = c%m_x2c
       call matinv(c%m_c2x,3)
       g = matmul(transpose(c%m_x2c),c%m_x2c)
    elseif (seed%useabr == 1) then
       ! use aa and bb
       c%aa = seed%aa
       c%bb = seed%bb
       c%m_x2c = m_x2c_from_cellpar(c%aa,c%bb)
       c%m_c2x = c%m_x2c
       call matinv(c%m_c2x,3)
       g = matmul(transpose(c%m_x2c),c%m_x2c)
    else
       ! use m_x2c
       c%m_x2c = seed%m_x2c
       c%m_c2x = c%m_x2c
       call matinv(c%m_c2x,3)
       g = matmul(transpose(c%m_x2c),c%m_x2c)
       call cellpar_from_metric(g,c%aa,c%bb)
    end if

    ! derived cell metrics + wigner-seitz reduced cell
    call set_cell_metrics(c,errmsg)
    if (len_trim(errmsg) > 0) return

    !! now the atoms, we can use shortest() and related functions past this !!

    ! check for repeats in the seed (for cif & shelx formats)
    ! checkrepeats implies havesym>0 and a crystal
    allocate(useatom(seed%nat))
    useatom = .true.
    ! igroup(l) is the surviving atom that dropped atom l coincides with (mixed
    ! sites: several species sharing one position are recorded, not discarded)
    allocate(igroup(seed%nat))
    do i = 1, seed%nat
       igroup(i) = i
    end do
    if (seed%checkrepeats .and. seed%nat > 0) then
       do i = 1, seed%nat
          if (.not.useatom(i)) cycle
          do j = 1, seed%neqv
             do k = 1, seed%ncv
                xx = matmul(seed%rotm(1:3,1:3,j),seed%x(:,i)) + seed%rotm(:,4,j) + seed%cen(:,k)
                do l = i+1, seed%nat
                   if (.not.useatom(l)) cycle
                   if (c%eql_distance(seed%x(:,l),xx) < atomeps_structnew) then
                      useatom(l) = .false.
                      igroup(l) = i
                   end if
                end do
             enddo
          enddo
       end do
    end if

    ! copy the species
    c%nspc = seed%nspc
    if (allocated(c%spc)) deallocate(c%spc)
    allocate(c%spc(c%nspc))
    c%spc = seed%spc(1:seed%nspc)

    ! do we have any atoms? (at least one atom of a species with z>0)
    haveatoms = .false.
    if (seed%nat > 0) then
       do i = 1, c%nspc
          if (c%spc(i)%z > 0) then
             haveatoms = .true.
             exit
          end if
       end do
    end if

    ! if the seed provides the symmetry operations, copy them to the crystal
    ! and make the identity the first operation. These are used both to expand
    ! a non-equivalent list (path A) and to reduce a complete list (path B1).
    ! havesym>0 implies a crystal.
    if (seed%havesym > 0) then
       c%havesym = 1
       c%neqv = seed%neqv
       c%ncv = seed%ncv
       if (allocated(c%cen)) deallocate(c%cen)
       allocate(c%cen(3,seed%ncv))
       c%cen = seed%cen(:,1:seed%ncv)
       c%rotm = 0d0
       c%rotm(:,:,1:seed%neqv) = seed%rotm(:,:,1:seed%neqv)

       ! permute the symmetry operations to make the identity the first
       if (c%neqv > 1) then
          if (.not.all(abs(eyet - c%rotm(:,:,1)) < 1d-12)) then
             good = .false.
             do i = 1, c%neqv
                if (all(abs(eye - c%rotm(1:3,1:3,i)) < 1d-12)) then
                   good2 = .false.
                   do j = 1, c%ncv
                      if (all(abs(c%rotm(:,4,i) - c%cen(:,j)) < 1d-12) .or.&
                          all(abs(c%rotm(:,4,i) + c%cen(:,j)) < 1d-12)) then
                         good2 = .true.
                      end if
                   end do
                   if (.not.good2) then
                      errmsg = 'identity operation in rotm with unknown translation vector'
                      return
                   end if
                   c%rotm(:,:,i) = c%rotm(:,:,1)
                   c%rotm(:,:,1) = eyet
                   good = .true.
                   exit
                end if
             end do
             if (.not.good) then
                errmsg = 'identity operation not found'
                return
             end if
          end if
       end if
    end if

    copybonds = .false.
    envbuilt = .false.
    if (seed%neqlist) then
       !! ========================= PATH A =========================
       !! The seed atoms are the non-equivalent (asymmetric unit) list and the
       !! seed carries its symmetry (seed%check: havesym>0, crystal). Copy them
       !! to the non-equivalent list c%at and expand to the complete cell list
       !! c%atcel with the symmetry operations.

       ! copy the (checkrepeats-filtered) atoms to the non-equivalent list. Atoms
       ! that coincided with a survivor are its co-occupants; when they are of a
       ! different species the site is a mixed/substitutional site.
       c%nneq = count(useatom)
       if (allocated(c%at)) deallocate(c%at)
       allocate(c%at(c%nneq))
       allocate(gis(seed%nat),gocc(seed%nat),gidx(seed%nat))
       i = 0
       do j = 1, seed%nat
          if (.not.useatom(j)) cycle
          i = i + 1

          ! gather the coincident group rooted at j (j plus all atoms merged into
          ! it), collapsing repeated species (keep the maximum occupancy). gidx
          ! records the seed atom each distinct species came from (for the name).
          ng = 0
          do m = 1, seed%nat
             if (m /= j .and. igroup(m) /= j) cycle
             otmp = 1d0
             if (allocated(seed%occ)) otmp = seed%occ(m)
             irep = 0
             do l = 1, ng
                if (gis(l) == seed%is(m)) then
                   irep = l
                   exit
                end if
             end do
             if (irep > 0) then
                gocc(irep) = max(gocc(irep),otmp)
             else
                ng = ng + 1
                gis(ng) = seed%is(m)
                gocc(ng) = otmp
                gidx(ng) = m
             end if
          end do

          if (ng >= 2) then
             ! mixed site: if over-occupied (occupancies sum to more
             ! than 1), normalize. Sort by decreasing occupancy (ties:
             ! higher atomic number first)
             osum = sum(gocc(1:ng))
             if (osum > 1d0 + 1d-4) &
                gocc(1:ng) = gocc(1:ng) / osum
             do l = 1, ng-1
                do m = l+1, ng
                   iz1 = c%spc(gis(l))%z
                   iz2 = c%spc(gis(m))%z
                   if (gocc(m) > gocc(l) .or. (gocc(m) == gocc(l) .and. iz2 > iz1)) then
                      otmp = gocc(l); gocc(l) = gocc(m); gocc(m) = otmp
                      irep = gis(l); gis(l) = gis(m); gis(m) = irep
                      irep = gidx(l); gidx(l) = gidx(m); gidx(m) = irep
                   end if
                end do
             end do
             allocate(c%at(i)%mix)
             c%at(i)%mix%nocc = ng
             c%at(i)%mix%is = gis(1:ng)
             c%at(i)%mix%occ = gocc(1:ng)
          end if

          ! representative = occupant 1; its seed atom gidx(1) carries the name
          c%at(i)%is = gis(1)
          c%at(i)%occ = gocc(1)
          c%at(i)%name = seed%atname(gidx(1))
          c%at(i)%x = seed%x(:,j)

          ! co-occupants carried explicitly by the seed (makeseed/newcell path,
          ! which emits representatives only, without the flat coincident atoms)
          if (allocated(seed%mix)) then
             if (seed%mix(j)%nocc >= 2) then
                if (.not.allocated(c%at(i)%mix)) allocate(c%at(i)%mix)
                c%at(i)%mix = seed%mix(j)
             end if
          end if
       end do

       ! wrap to the main cell, Cartesian coordinates, default Wyckoff letter
       do i = 1, c%nneq
          c%at(i)%x = c%at(i)%x - floor(c%at(i)%x)
          c%at(i)%r = c%x2c(c%at(i)%x)
          c%at(i)%wyc = "?"
       end do

       ! generate the complete atom list by applying the symmetry operations
       if (c%nneq > 0) then
          if (allocated(c%atcel)) deallocate(c%atcel)
          allocate(c%atcel(c%nneq*c%neqv*c%ncv))
          iat = 0
          do i = 1, c%nneq
             call c%symeqv(c%at(i)%x,c%at(i)%mult,atpos,irotm,icenv,atomeps_structnew)

             newmult = 0
             jloop: do j = 1, c%at(i)%mult
                iat = iat + 1
                newmult = newmult + 1
                c%atcel(iat)%x = atpos(:,j)
                c%atcel(iat)%r = c%x2c(atpos(:,j))

                c%atcel(iat)%rxc = c%x2xr(atpos(:,j))
                c%atcel(iat)%rxc = c%atcel(iat)%rxc - floor(c%atcel(iat)%rxc)
                c%atcel(iat)%rxc = c%xr2c(c%atcel(iat)%rxc)

                c%atcel(iat)%idx = i
                c%atcel(iat)%cidx = iat
                c%atcel(iat)%ir = irotm(j)
                c%atcel(iat)%ic = icenv(j)
                c%atcel(iat)%lvec = nint(atpos(:,j) - &
                   (matmul(c%rotm(1:3,1:3,irotm(j)),c%at(i)%x) + &
                   c%rotm(1:3,4,irotm(j)) + c%cen(:,icenv(j))))
                c%atcel(iat)%is = c%at(i)%is
             end do jloop

             if (newmult /= c%at(i)%mult) then
                errmsg = 'inconsistent multiplicity for atom ' // string(i)
                return
             end if
          end do
          c%ncel = iat
          if (allocated(atpos)) deallocate(atpos)
          if (allocated(irotm)) deallocate(irotm)
          if (allocated(icenv)) deallocate(icenv)
          call realloc(c%atcel,c%ncel)
       else
          c%ncel = 0
       end if
    else
       !! ========================= PATH B =========================
       !! The seed atoms are the complete cell list. Copy them to c%atcel,
       !! then reduce to the non-equivalent list c%at: applying the provided
       !! symmetry (B1), finding it (B2), or setting P1 (B3/B4).

       ! copy the atoms to the complete cell list; keep the names in cell order
       ! (celatom has no name field) for the reduction below
       c%ncel = seed%nat
       if (allocated(c%atcel)) deallocate(c%atcel)
       allocate(c%atcel(c%ncel))
       allocate(name(c%ncel),occcel(c%ncel))
       do i = 1, c%ncel
          c%atcel(i)%x = seed%x(:,i)
          c%atcel(i)%is = seed%is(i)
          c%atcel(i)%idx = i
          c%atcel(i)%cidx = i
          name(i) = seed%atname(i)
          if (allocated(seed%occ)) then
             occcel(i) = seed%occ(i)
          else
             occcel(i) = 1d0
          end if
       end do

       ! a structure read from a file with an origin (a cube) has that origin
       ! subtracted from its atomic positions, so a grid read from the same
       ! file has to be shifted by it. Molecules carry the same information in
       ! molx0 (set below), so this is only for crystals.
       if (.not.seed%ismolecule .and. seed%havex0) c%x0file = seed%molx0

       ! transform the coordinates for a molecule and fill the molecular fields
       ! (a molecule always has neqlist=.false., so this only runs here)
       if (seed%ismolecule) then
          if (seed%useabr == 0) then
             ! no cell given: center in the cell, convert to crystallographic
             do i = 1, c%ncel
                c%atcel(i)%x = (c%atcel(i)%x-xcm+0.5d0*c%aa) / c%aa
             end do

             ! Keep the (1/2,1/2,1/2) translation applied
             c%molx0 = -(/0.5d0, 0.5d0, 0.5d0/) * c%aa + xcm

             ! Set up the molecular cell. c%molborder is in fractional coordinates
             ! and gives the position of the molecular cell in each axis. By default,
             ! choose the molecular cell as the minimal encompassing cell for the molecule
             ! plus 80% of the border or 2 bohr, whichever is larger. The molecular cell
             ! can not exceed the actual unit cell
             c%molborder = max(border - max(2d0,0.8d0 * border),0d0) / (xmax - xmin)
          else
             if (any(abs(c%bb - 90d0) > 1d-3)) then
                errmsg = "MOLECULE does not allow non-orthogonal cells"
                return
             end if
             ! a cell has been given, save the origin
             if (seed%havex0) then
                c%molx0 = seed%molx0
             else
                c%molx0 = -(/0.5d0, 0.5d0, 0.5d0/) * c%aa
             endif

             ! calculate the molecular cell
             c%molborder = 0d0
             if (c%ncel > 0) then
                xmin = 1d40
                do i = 1, c%ncel
                   do j = 1, 3
                      xmin(j) = min(c%atcel(i)%x(j),xmin(j))
                      xmin(j) = min(1d0-max(c%atcel(i)%x(j),1d0-xmin(j)),xmin(j))
                   end do
                end do
                c%molborder = max(xmin - max(0.8d0 * xmin,2d0/c%aa),0d0)
             end if
          end if
       end if

       ! wrap to the main cell (crystals only; molecules are not wrapped, as the
       ! cell is just a bounding box), Cartesian and reduced coordinates. The
       ! wrapping shift (lwrap) is needed below for the bond lattice vectors.
       copybonds = seed%havebonds
       do i = 1, c%ncel
          if (.not.seed%ismolecule) then
             ! the shift is kept (lwrap): the input coordinates matter
             ! when reproducing the atom order of another code's supercell
             delta = -floor(c%atcel(i)%x)
             c%atcel(i)%x = c%atcel(i)%x + delta
             c%atcel(i)%lwrap = nint(delta)
          else
             c%atcel(i)%lwrap = 0
          end if
          c%atcel(i)%r = c%x2c(c%atcel(i)%x)
          c%atcel(i)%rxc = c%x2xr(c%atcel(i)%x)
          c%atcel(i)%rxc = c%atcel(i)%rxc - floor(c%atcel(i)%rxc)
          c%atcel(i)%rxc = c%xr2c(c%atcel(i)%rxc)
       end do

       ! determine the symmetry operations of the complete list, building the
       ! spatial index only when the reduction needs it (identify_atom). P1
       ! (B3/B4) needs neither: reduceatoms uses its trivial P1 fast path.
       if (seed%havesym > 0) then
          ! B1: the symmetry was provided and already copied above
          if (c%neqv*c%ncv > 1) then
             call c%build_env()
             envbuilt = .true.
          end if
       else if (.not.seed%ismolecule .and. haveatoms .and. &
          (seed%findsym == 1 .or. seed%findsym == -1 .and. seed%nat <= crsmall)) then
          ! candidate for symmetry guessing (B2), but atoms closer than the
          ! symmetry distance tolerance (symprec) cannot be told apart by the
          ! symmetry search (spglib rejects them as "too close"), so detect
          ! them.
          call c%build_env()
          envbuilt = .true.
          hascoinc = .false.
          cloop: do i = 1, c%ncel
             call c%list_near_atoms(c%atcel(i)%x,icrd_crys,.false.,nclose,eid=eidclose,&
                up2d=symprec)
             do j = 1, nclose
                ! the atom itself is in the list at zero distance; any other
                ! atom or lattice image within symprec is a coincidence
                if (eidclose(j) /= i) then
                   hascoinc = .true.
                   exit cloop
                end if
             end do
          end do cloop

          if (hascoinc) then
             ! B4: coincident atoms - set P1
             call c%clearsym()
          else
             ! B2: find the symmetry from the complete cell geometry
             c%havesym = 0
             call c%guess_spg(2)
             c%havesym = 1
          end if
       else
          ! B3/B4: no symmetry - set P1
          call c%clearsym()
       end if

       ! reduce the complete list to the non-equivalent list with the symmetry
       call c%reduceatoms(name,errmsg0,occ=occcel)
       if (len_trim(errmsg0) > 0) then
          if (seed%havesym > 0) then
             ! B1: the provided operations are inconsistent with the atom list
             errmsg = "reduceatoms: "//errmsg0
             return
          else if (usegui) then
             ! B2: the guessed symmetry is inconsistent - fall back to P1
             call c%clearsym()
             call c%reduceatoms(name,errmsg0,occ=occcel)
             if (len_trim(errmsg0) > 0) then
                errmsg = "reduceatoms: "//errmsg0
                return
             end if
          else
             errmsg = "reduceatoms: "//errmsg0
             return
          end if
       end if

       ! the guessed symmetry (B2) is found from species and positions only, so
       ! it may merge sites that differ in occupancy; if that happened, discard
       ! it and re-reduce in P1
       if (allocated(seed%occ) .and. seed%havesym == 0 .and. c%havesym > 0) then
          good = .true.
          do i = 1, c%ncel
             if (abs(occcel(i) - c%at(c%atcel(i)%idx)%occ) > 1d-3) then
                good = .false.
                exit
             end if
          end do
          if (.not.good) then
             call c%clearsym()
             call c%reduceatoms(name,errmsg0,occ=occcel)
             if (len_trim(errmsg0) > 0) then
                errmsg = "reduceatoms: "//errmsg0
                return
             end if
          end if
       end if

       ! restore co-occupants carried explicitly by the seed. c%atcel(i) is seed
       ! atom i and c%atcel(i)%idx is its non-equivalent atom after reduction.
       if (allocated(seed%mix)) then
          do i = 1, c%ncel
             if (seed%mix(i)%nocc >= 2 .and. .not.allocated(c%at(c%atcel(i)%idx)%mix)) then
                allocate(c%at(c%atcel(i)%idx)%mix)
                c%at(c%atcel(i)%idx)%mix = seed%mix(i)
             end if
          end do
       end if
       deallocate(name,occcel)
    end if
    if (allocated(useatom)) deallocate(useatom)

    ! flag the presence of non-trivial occupancies (partial or mixed)
    call c%set_haveocc()

    ! overlay the spglib space-group labels, common to both paths (P1 just
    ! resets the Wyckoffs). In path A havesym is always > 0.
    if (c%havesym > 0) then
       call c%spglib_wrap(c%spg,.false.,errmsg0,ti=ti)
       if (len_trim(errmsg0) > 0) then
          ! spglib could not analyze the cell -> keep the structure
          ! but without the spglib space-group dataset
          call ferror("struct_new","spglib could not assign the space group: "//trim(errmsg0),warning)
          c%spgavail = .false.
          call c%spgtowyc()
       else
          c%spgavail = .true.
          call c%spgtowyc(c%spg)
       end if
    else
       call c%spgtowyc()
    end if

    !! molecular symmetry !!
    if (seed%ismolecule.and.haveatoms) then
       if (seed%findsym == 1 .or. seed%findsym == -1 .and. seed%nat <= molsmall) then
          call c%calcmolsym(c%pg,errmsg0)
          if (len(errmsg0) > 0) call c%pg%clear()
       elseif (seed%findsym == -1) then
          call c%pg%init_as_c1()
       end if
    end if

    !! environments !!
    doenv = .true.
    if (present(noenv)) then
       if (noenv) doenv = .false.
    end if

    if (doenv) then
       ! load the atomic density grids
       do i = 1, c%nspc
          call grid1_register_ae(c%spc(i)%z,ti)
       end do

       ! set up the block environments (unless the reduction in path B already
       ! built the spatial index from the same, unchanged complete atom list)
       if (.not.envbuilt) call c%build_env()

       ! calculate vacuum lengths
       call c%calc_vacuum_lengths()

       ! Find atomic connectivity and molecular fragments, or copy from the
       ! seed. Copying needs the complete cell list.
       if (copybonds) then
          c%nstar = seed%nstar
          do i = 1, c%ncel
             do j = 1, c%nstar(i)%ncon
                c%nstar(i)%lcon(:,j) = c%nstar(i)%lcon(:,j) - c%atcel(c%nstar(i)%idcon(j))%lwrap + c%atcel(i)%lwrap
             end do
          end do
          ! connectivity was copied, not recomputed; still refresh the derived
          ! molecular data (the post-asterism tail of the rebond sequence)
          call c%refresh_molecular_data()
       else
          call c%rebond(atmcov,bondfactor)
       end if
    end if

    ! the initialization is done - this crystal is ready to use
    c%isinit = .true.

  end subroutine struct_new

  !> Recompute the partial-occupancy flag: haveocc is true if any
  !> non-equivalent atom has an occupancy below 1 (empty slice -> .false.).
  module subroutine set_haveocc(c)
    use global, only: occ_eps
    class(crystal), intent(inout) :: c

    integer :: i

    ! haveocc: any site with partial occupancy or with more than one occupant
    c%haveocc = .false.
    do i = 1, c%nneq
       if (c%at(i)%occ < 1d0-occ_eps) c%haveocc = .true.
       if (allocated(c%at(i)%mix)) then
          if (c%at(i)%mix%nocc >= 2) c%haveocc = .true.
       end if
       if (c%haveocc) exit
    end do

    ! Keep %mix allocated for every non-equivalent atom iff haveocc: a single
    ! (partial or full) occupancy is a one-occupant site. This way the rest of
    ! the code never has to test whether %mix is allocated - it is whenever
    ! haveocc is true.
    do i = 1, c%nneq
       if (c%haveocc) then
          if (.not.allocated(c%at(i)%mix)) then
             allocate(c%at(i)%mix)
             c%at(i)%mix%nocc = 1
             c%at(i)%mix%is = [c%at(i)%is]
             c%at(i)%mix%occ = [c%at(i)%occ]
          end if
       elseif (allocated(c%at(i)%mix)) then
          deallocate(c%at(i)%mix)
       end if
    end do

  end subroutine set_haveocc

  !> Calculate the vacuum lengths (c%vaclength) and the limits of the
  !> largest empty slab in each direction (c%vactop, c%vacbot), in
  !> fractional coordinates. Used to detect vacuum directions and to
  !> render isolated/slab systems on the side of the atoms in the GUI.
  module subroutine calc_vacuum_lengths(c)
    use tools, only: qcksort
    class(crystal), intent(inout) :: c

    ! a gap replaces the largest one so far only if it is longer by
    ! more than this (bohr). The coordinates span two periods, so a
    ! slab that straddles the cell face has its vacuum twice in the
    ! list, with the same length up to roundoff: the first copy is
    ! always chosen. Otherwise, the vacuum limits jump by a lattice
    ! vector when the structure is rebuilt. For the same reason, an
    ! atom this close below the upper cell face is taken to be on the
    ! lower one: an atom on the face is at zero or just under one
    ! depending on the roundoff.
    real*8, parameter :: eps = 1d-6

    integer :: i, j
    real*8 :: dx
    real*8, allocatable :: xcoord(:)
    integer, allocatable :: iord(:)

    if (c%ncel == 0) return
    allocate(xcoord(2*c%ncel),iord(2*c%ncel))
    do i = 1, 3
       do j = 1, c%ncel
          xcoord(j) = (c%atcel(j)%x(i) - floor(c%atcel(j)%x(i))) * c%aa(i)
          if (xcoord(j) > c%aa(i) - eps) xcoord(j) = 0d0
          xcoord(c%ncel+j) = xcoord(j) + c%aa(i)
          iord(j) = j
          iord(c%ncel+j) = c%ncel + j
       end do
       call qcksort(xcoord,iord,1,2*c%ncel)
       c%vaclength(i) = 0d0
       do j = 2, 2*c%ncel
          dx = xcoord(iord(j))-xcoord(iord(j-1))
          if (dx > c%vaclength(i) + eps) then
             c%vaclength(i) = dx
             c%vactop(i) = xcoord(iord(j)) / c%aa(i)
             c%vacbot(i) = xcoord(iord(j-1)) / c%aa(i)
          end if
       end do
    end do
    deallocate(xcoord,iord)

  end subroutine calc_vacuum_lengths

  !> Convert input cryst. -> cartesian. This routine is thread-safe.
  pure module function x2c(c,xx) result(res)
    class(crystal), intent(in) :: c
    real*8, intent(in) :: xx(3)
    real*8 :: res(3)

    res = matmul(c%m_x2c,xx)

  end function x2c

  !> Convert input cartesian -> cryst. This routine is thread-safe.
  pure module function c2x(c,xx) result(res)
    class(crystal), intent(in) :: c
    real*8, intent(in)  :: xx(3)
    real*8 :: res(3)

    res = matmul(c%m_c2x,xx)

  end function c2x

  !> Convert input reciprocal cryst. -> reciprocal cartesian. This routine is thread-safe.
  pure module function rx2rc(c,xx) result(res)
    class(crystal), intent(in) :: c
    real*8, intent(in) :: xx(3)
    real*8 :: res(3)

    res = matmul(c%m_rx2rc,xx)

  end function rx2rc

  !> Convert input reciprocal cartesian -> reciprocal cryst. This routine is thread-safe.
  pure module function rc2rx(c,xx) result(res)
    class(crystal), intent(in) :: c
    real*8, intent(in)  :: xx(3)
    real*8 :: res(3)

    res = matmul(c%m_rc2rx,xx)

  end function rc2rx

  !> Convert reduced cryst. -> cartesian. This routine is thread-safe.
  pure module function xr2c(c,xx) result(res)
    class(crystal), intent(in) :: c
    real*8, intent(in)  :: xx(3)
    real*8 :: res(3)

    res = matmul(c%m_xr2c,xx)

  end function xr2c

  !> Convert cartesian -> reduced cryst. This routine is thread-safe.
  pure module function c2xr(c,xx) result(res)
    class(crystal), intent(in) :: c
    real*8, intent(in)  :: xx(3)
    real*8 :: res(3)

    res = matmul(c%m_c2xr,xx)

  end function c2xr

  !> Convert reduced cryst. -> input cryst. This routine is thread-safe.
  pure module function xr2x(c,xx) result(res)
    class(crystal), intent(in) :: c
    real*8, intent(in)  :: xx(3)
    real*8 :: res(3)

    res = matmul(c%m_xr2x,xx)

  end function xr2x

  !> Convert input cryst. -> reduced cryst. This routine is thread-safe.
  pure module function x2xr(c,xx) result(res)
    class(crystal), intent(in) :: c
    real*8, intent(in)  :: xx(3)
    real*8 :: res(3)

    res = matmul(c%m_x2xr,xx)

  end function x2xr

  !> Compute the distance between points in crystallographic.  This
  !> routine is thread-safe.
  pure module function distance(c,x1,x2)
    class(crystal), intent(in) :: c !< Input crystal
    real*8, intent(in) :: x1(3) !< First point in cryst. coordinates
    real*8, intent(in) :: x2(3) !< Second point in cryst. coordinates
    real*8 :: distance

    real*8 :: xd(3)

    xd = c%x2c(x1 - x2)
    distance = norm2(xd)

  end function distance

  !> Compute the angle (radians) at the vertex x2 subtended by the three
  !> points x1, x2, x3 in crystallographic coordinates (the angle between
  !> vectors x2->x1 and x2->x3). Returns 0 if either vector is degenerate.
  !> This routine is thread-safe.
  pure module function angle(c,x1,x2,x3)
    class(crystal), intent(in) :: c !< Input crystal
    real*8, intent(in) :: x1(3) !< First point in cryst. coordinates
    real*8, intent(in) :: x2(3) !< Vertex point in cryst. coordinates
    real*8, intent(in) :: x3(3) !< Third point in cryst. coordinates
    real*8 :: angle

    real*8 :: v1(3), v2(3), n1, n2

    v1 = c%x2c(x1 - x2)
    v2 = c%x2c(x3 - x2)
    n1 = norm2(v1)
    n2 = norm2(v2)
    if (n1 < 1d-12 .or. n2 < 1d-12) then
       angle = 0d0
    else
       angle = acos(max(min(dot_product(v1,v2) / (n1*n2),1d0),-1d0))
    end if

  end function angle

  !> Compute the signed dihedral angle (radians, in (-pi,pi], IUPAC
  !> convention) of the four points x1, x2, x3, x4 in crystallographic
  !> coordinates: the angle between the (x1,x2,x3) and (x2,x3,x4) planes
  !> about the x2-x3 axis. Returns 0 for degenerate (collinear) input.
  !> This routine is thread-safe.
  pure module function dihedral(c,x1,x2,x3,x4)
    use tools_math, only: cross
    class(crystal), intent(in) :: c !< Input crystal
    real*8, intent(in) :: x1(3) !< First point in cryst. coordinates
    real*8, intent(in) :: x2(3) !< Second point in cryst. coordinates
    real*8, intent(in) :: x3(3) !< Third point in cryst. coordinates
    real*8, intent(in) :: x4(3) !< Fourth point in cryst. coordinates
    real*8 :: dihedral

    real*8 :: b1(3), b2(3), b3(3), n1(3), n2(3)

    b1 = c%x2c(x2 - x1)
    b2 = c%x2c(x3 - x2)
    b3 = c%x2c(x4 - x3)
    n1 = cross(b1,b2)
    n2 = cross(b2,b3)
    dihedral = atan2(norm2(b2) * dot_product(b1,n2), dot_product(n1,n2))

  end function dihedral

  !> Calculate the distance matrix (molecules only). If inverse,
  !> invert the distances. If conn, return the distance if the atoms
  !> are bonded, and the inverse distance if they are not, and zero
  !> along the diagonals.
  pure module subroutine distmatrix(c,d,inverse,conn)
    class(crystal), intent(in) :: c
    real*8, allocatable, intent(inout) :: d(:,:)
    logical, intent(in), optional :: inverse
    logical, intent(in), optional :: conn

    integer :: i, j
    logical :: inv_, conn_

    inv_ = .false.
    conn_ = .false.
    if (present(inverse)) inv_ = inverse
    if (present(conn)) conn_ = conn

    if (.not.c%ismolecule) return
    if (allocated(d)) deallocate(d)
    allocate(d(c%ncel,c%ncel))

    if (conn_) then
       d = 0.d0
       do i = 1, c%ncel
          do j = i+1, c%ncel
             d(i,j) = 1d0/norm2(c%atcel(i)%r - c%atcel(j)%r)
             d(j,i) = d(i,j)
          end do
       end do
       do i = 1, c%ncel
          do j = 1, c%nstar(i)%ncon
             d(i,c%nstar(i)%idcon(j)) = norm2(c%atcel(i)%r - c%atcel(c%nstar(i)%idcon(j))%r)
             d(c%nstar(i)%idcon(j),i) = d(i,c%nstar(i)%idcon(j))
          end do
       end do
    else
       d = 0d0
       do i = 1, c%ncel
          do j = i+1, c%ncel
             if (inv_) then
                d(i,j) = 1d0/norm2(c%atcel(i)%r - c%atcel(j)%r)
             else
                d(i,j) = norm2(c%atcel(i)%r - c%atcel(j)%r)
             end if
             d(j,i) = d(i,j)
          end do
       end do
    end if

  end subroutine distmatrix

  !> Compute the shortest distance between a point x1 and all
  !> lattice translations of another point x2. Input points in cryst.
  !> coordinates. This routine is thread-safe.
  pure module function eql_distance(c,x1,x2)
    class(crystal), intent(in) :: c !< Input crystal
    real*8, intent(in) :: x1(3) !< First point in cryst. coordinates
    real*8, intent(in) :: x2(3) !< Second point in cryst. coordinates
    real*8 :: eql_distance

    real*8 :: xd(3), dist

    xd = x1 - x2
    call c%shortest(xd,dist)
    eql_distance = dist

  end function eql_distance

  !> Given a point in crystallographic coordinates (x), find the
  !> lattice-translated copy of x with the shortest length. Returns
  !> the shortest-length vector in Cartesian coordinates and the
  !> distance. This routine is thread-safe.
  pure module subroutine shortest(c,x,dist)
    class(crystal), intent(in) :: c
    real*8, intent(inout) :: x(3)
    real*8, intent(out) :: dist

    integer :: i
    real*8 :: xtry(3), dvws, x0(3)

    if (c%isortho) then
       x = x - nint(x)
       x = matmul(c%m_x2c,x)
       dist = norm2(x)
    else
       x = matmul(c%m_x2xr,x)
       x = x - nint(x)
       x = matmul(c%m_xr2c,x)
       dist = norm2(x)

       if (.not.c%isortho_del) then
          x0 = x
          do i = 1, c%ws_nf
             xtry = x0 + c%ws_ineighc(:,i)
             dvws = norm2(xtry)
             if (dvws < dist) then
                x = xtry
                dist = dvws
             endif
          end do
       end if
    endif

  end subroutine shortest

  !> Determine if two points x0 and x1 (cryst.) are at a distance less
  !> than eps. Logical version of c%distance(). If d2 is present and
  !> are_close is .true., return the square of the distance in that
  !> argument.  This routine is thread-safe.
  module function are_close(c,x0,x1,eps,dd)
    use param, only: ctsq3
    class(crystal), intent(in) :: c
    real*8, intent(in) :: x0(3), x1(3)
    real*8, intent(in) :: eps
    real*8, intent(out), optional :: dd
    logical :: are_close

    real*8 :: x(3), dbound, dist

    are_close = .false.
    x = x0 - x1
    dbound = minval(abs(x)) * ctsq3 / c%n2_c2x
    if (dbound > eps) return
    x = matmul(c%m_x2c,x)
    if (any(abs(x) > eps)) return
    dist = norm2(x)
    are_close = (dist < eps)
    if (present(dd) .and. are_close) dd = dist

  end function are_close

  !> Determine if a points x0 is at a distance less than eps from x1
  !> or any of its lattice translations. x0 and x1 are in cryst.
  !> coords. Logical version of c%ldistance(). If d2 is present and
  !> are_close is .true., return the square of the distance in that
  !> argument. This routine is thread-safe.
  module function are_lclose(c,x0,x1,eps,dd)
    class(crystal), intent(in) :: c
    real*8, intent(in) :: x0(3), x1(3)
    real*8, intent(in) :: eps
    real*8, intent(out), optional :: dd
    logical :: are_lclose

    real*8 :: x(3), dist

    are_lclose = .false.
    x = x0 - x1
    call c%shortest(x,dist)
    are_lclose = (dist < eps)
    if (present(dd) .and. are_lclose) dd = dist

  end function are_lclose

  !> Calculate the nearest atom on a grid of points whose dimensions
  !> are given by n. Return the complete atom list IDs in the idg
  !> array. The atoms of the points of a run of the first index come
  !> from one search of the environment (near_candidates); a point
  !> with several atoms at the same distance is given the one
  !> nearest_atom chooses.
  module subroutine nearest_atom_grid(c,n,idg)
    use param, only: icrd_crys
    class(crystal), intent(inout) :: c
    integer, intent(in) :: n(3)
    integer, allocatable, intent(inout) :: idg(:,:,:)

    integer :: i, j, k, ia, ib, nid, nrun
    real*8 :: xdelta(3,3), dist, x(3), xa(3), xb(3), xm(3), rpad
    logical :: tie
    type(nearcand) :: cand

    ! initialize
    if (allocated(idg)) deallocate(idg)
    allocate(idg(n(1),n(2),n(3)))
    do i = 1, 3
       xdelta(:,i) = 0d0
       xdelta(i,i) = 1d0 / real(n(i),8)
    end do
    nrun = c%near_run_length(n(1))

    !$omp parallel do private(x,xa,xb,xm,ib,rpad,nid,dist,tie) firstprivate(cand) schedule(dynamic)
    do k = 1, n(3)
       do j = 1, n(2)
          do ia = 1, n(1), nrun
             ! The nearest atom of a point of the run is not farther
             ! than the one of the center plus the distance to the
             ! center (half the length of the run, rpad).
             ib = min(ia+nrun-1,n(1))
             xa = (ia-1) * xdelta(:,1) + (j-1) * xdelta(:,2) + (k-1) * xdelta(:,3)
             xb = (ib-1) * xdelta(:,1) + (j-1) * xdelta(:,2) + (k-1) * xdelta(:,3)
             xm = 0.5d0 * (xa + xb)
             rpad = 0.5d0 * norm2(c%x2c(xa) - c%x2c(xb))
             call c%nearest_atom(xm,icrd_crys,nid,dist)
             if (nid == 0) then
                idg(ia:ib,j,k) = 0
                cycle
             end if
             call c%near_candidates(xa,xb,icrd_crys,cand,up2d=(dist + rpad) * (1d0 + 1d-8) + 1d-8)

             do i = ia, ib
                x = (i-1) * xdelta(:,1) + (j-1) * xdelta(:,2) + (k-1) * xdelta(:,3)
                call c%nearest_from_candidates(cand,x,icrd_crys,nid,dist,tie)
                if (tie) call c%nearest_atom(x,icrd_crys,nid,dist)
                idg(i,j,k) = nid
             end do
          end do
       end do
    end do
    !$omp end parallel do

  end subroutine nearest_atom_grid

  !> Identify a species in the structure from a string. Step 1: check
  !> if str is equal to the name of any species (case sensitive). 2:
  !> same but case insensitive.  3: transform to Z and check if any
  !> species has that Z (if several, return the first one). 4: return
  !> 0 (not found).
  module function identify_spc(c,str) result(res)
    use crystalseedmod, only: crystalseed
    use tools_io, only: equal, lower, zatguess
    class(crystal), intent(inout) :: c
    character*(*), intent(in) :: str
    integer :: res

    integer :: i, iz
    character*(len_trim(str)) :: stri

    stri = trim(str)

    ! step 1
    do i = 1, c%nspc
       if (equal(c%spc(i)%name,stri)) then
          res = i
          return
       end if
    end do

    ! step 2
    stri = lower(stri)
    do i = 1, c%nspc
       if (equal(lower(c%spc(i)%name),stri)) then
          res = i
          return
       end if
    end do

    ! step 3
    iz = zatguess(stri)
    if (iz > 0) then
       do i = 1, c%nspc
          if (c%spc(i)%z == iz) then
             res = i
             return
          end if
       end do
    end if

    ! not found: return zero
    res = 0

  end function identify_spc

end submodule proc
