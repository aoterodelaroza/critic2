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

!> Scalar field class
submodule (fieldmod) proc
  implicit none

  !xx! private procedures
  ! function cost_key(request) result(key)
  ! function adaptive_stepper(fid,xpoint,h0,maxstep,res,hess,hdid)
  ! subroutine stepper_heun(fid,xpoint,grdt,h0,xout,req)
  ! subroutine stepper_bs(fid,xpoint,grdt,h0,xout,xerr,res,req,reqf)
  ! subroutine stepper_rkck(fid,xpoint,grdt,h0,xout,xerr,req)
  ! subroutine stepper_dp(fid,xpoint,grdt,h0,xout,xerr,res,req,reqf)
  ! subroutine cp_lookup_build(fid,iup,up2beta,rcap,lk)
  ! subroutine cp_lookup_nearest(fid,lk,xp,up2beta,rcap,id,dist,xc,xx)
  ! subroutine newton_attractor(fid,x0,iup,rmax,xcp,res,ok)

  ! eps to move to the main cell
  real*8, parameter :: flooreps = 1d-4 ! border around unit cell

  ! numerical differentiation parameters
  real*8, parameter :: derw = 1.4d0, derw2 = derw*derw, big = 1d30, safe = 2d0

  ! CP checkpoint file format identifier and version
  character(len=8), parameter :: chk_magic = "CRI2CPCK"
  integer, parameter :: chk_version = 3 ! 2 = bond paths added, 3 = nuclear cell CPs in atcel order
  integer, parameter :: chk_version_min = 3 ! older checkpoints may have the nuclei in another order

  ! first letter of the name of a non-nuclear CP, by typind
  character*(1), parameter :: smallnamecrit(0:3) = (/'n','b','r','c'/)

  ! Block lookup of the non-nuclear CPs in the complete list that can
  ! end a gradient path, on the blocks of the crystal environment
  type cp_lookup
     integer :: n = 0 ! number of CPs in the lookup
     real*8 :: rmax = 0d0 ! largest capture radius
     integer, allocatable :: iblock0(:,:,:) ! first CP in each block (complete list index)
     integer, allocatable :: inext(:) ! next CP in the same block
     real*8, allocatable :: xr(:,:) ! reduced crystallographic coordinates of the CPs
  end type cp_lookup

contains

  !> Adapt the size of an allocatable 1D type(field) array
  module subroutine realloc_field(a,nnew)
    use tools_io, only: ferror, faterr

    type(field), intent(inout), allocatable :: a(:)
    integer, intent(in) :: nnew

    type(field), allocatable :: temp(:)
    integer :: l1, u1

    if (.not.allocated(a)) &
       call ferror('realloc_field','array not allocated',faterr)
    l1 = lbound(a,1)
    u1 = ubound(a,1)
    if (u1 == nnew) return
    allocate(temp(l1:nnew))

    temp(l1:min(nnew,u1)) = a(l1:min(nnew,u1))
    call move_alloc(temp,a)

  end subroutine realloc_field

  !> Deallocate and uninitialize
  module subroutine field_end(f)
    class(field), intent(inout) :: f

    nullify(f%c)
    f%isinit = .false.
    f%type = type_uninit
    f%usecore = .false.
    f%numerical = .false.
    f%exact = .false.
    f%typnuc = -3
    f%name = ""
    f%file = ""
    if (allocated(f%loadcmd)) deallocate(f%loadcmd)
    if (allocated(f%loadfiles)) deallocate(f%loadfiles)
    if (allocated(f%optcmd)) deallocate(f%optcmd)
    f%cost = field_cost()
    if (allocated(f%elk)) deallocate(f%elk)
    if (allocated(f%wien)) deallocate(f%wien)
    if (allocated(f%pi)) deallocate(f%pi)
    if (allocated(f%grid)) deallocate(f%grid)
    if (allocated(f%wfn)) deallocate(f%wfn)
    if (allocated(f%dftb)) deallocate(f%dftb)
    if (allocated(f%fhiaims)) deallocate(f%fhiaims)
    if (allocated(f%fr)) deallocate(f%fr)
    if (allocated(f%zpsp)) deallocate(f%zpsp)
    f%expr = ""
    f%fcp_deferred = .true.
    if (allocated(f%cp)) deallocate(f%cp)
    if (allocated(f%cpcel)) deallocate(f%cpcel)
    if (allocated(f%cpgp)) deallocate(f%cpgp)
    f%ncp = 0
    f%ncpcel = 0

  end subroutine field_end

  !> Sets the default options for the given field.
  module subroutine field_set_default_options(ff)
    class(field), intent(inout) :: ff

    if (allocated(ff%grid)) call ff%grid%setmode('default')
    if (allocated(ff%wien)) ff%wien%cnorm = .true.
    ff%exact = .false.
    ff%usecore = .false.
    ff%numerical = .false.
    ff%typnuc = -3
    if (.not.allocated(ff%zpsp)) allocate(ff%zpsp(ff%c%nspc))
    ff%zpsp = -1

  end subroutine field_set_default_options

  !> Set field flags. fid is the field slot. line is the input line to
  !> parse. oksyn is true in output if the syntax was OK. dormt is
  !> true in output if the MT test discontinuity test needs to be run
  !> for elk/wien2k fields.
  module subroutine field_set_options(ff,line,errmsg,ti)
    use grid1mod, only: grid1_register_core
    use global, only: eval_next, new_uid
    use tools_io, only: string, lgetword, equal, zatguess,&
       isinteger, getword, equali
    use param, only: sqfp
    class(field), intent(inout) :: ff
    character*(*), intent(in) :: line
    character(len=:), allocatable, intent(out) :: errmsg
    type(thread_info), intent(in), optional :: ti

    character(len=:), allocatable :: word, word2, aux
    integer :: lp, lp2, iz, iq, i, is
    logical :: ok
    real*8 :: norm

    errmsg = ""
    ! the options change the values of the field: new data (cuid)
    if (ff%cuid > 0) ff%cuid = new_uid()
    ! parse the rest of the line
    lp = 1
    do while (.true.)
       word = lgetword(line,lp)
       if (equal(word,'tricubic') .or. equal(word,'trispline') .or. &
          equal(word,'trilinear') .or. equal(word,'nearest') .or. &
          equal(word,'smoothrho')) then
          if (.not.allocated(ff%grid)) then
             errmsg = "tricubic/... incompatible with fields other than grids"
             return
          end if
          call ff%grid%setmode(word)

          do while (.true.)
             lp2 = lp
             word = lgetword(line,lp)
             if (equal(word,'nenv')) then
                ok = isinteger(ff%grid%smr_nenv,line,lp)
                if (.not.ok) then
                   errmsg = "wrong nenv option in smoothrho"
                   return
                end if
             elseif (equal(word,'fdmax')) then
                ok = eval_next(ff%grid%smr_fdmax,line,lp)
                if (.not.ok) then
                   errmsg = "wrong fdmax option in smoothrho"
                   return
                end if
             else
                lp = lp2
                exit
             end if
          end do

       else if (equal(word,'exact')) then
          ff%exact = .true.
       else if (equal(word,'approximate')) then
          ff%exact = .false.
       else if (equal(word,'rhonorm')) then
          if (.not.ff%type == type_wien.or..not.allocated(ff%wien)) then
             errmsg = "rhonorm incompatible with fields other than wien2k"
             return
          end if
          if (.not.ff%wien%cnorm) then
             ff%wien%cnorm = .true.
             if (allocated(ff%wien%slm)) &
                ff%wien%slm(:,1,:) = ff%wien%slm(:,1,:) / sqfp
          end if
       else if (equal(word,'vnorm')) then
          if (.not.ff%type == type_wien.or..not.allocated(ff%wien)) then
             errmsg = "vnorm incompatible with fields other than wien2k"
             return
          end if
          if (ff%wien%cnorm) then
             ff%wien%cnorm = .false.
             if (allocated(ff%wien%slm)) &
                ff%wien%slm(:,1,:) = ff%wien%slm(:,1,:) * sqfp
          end if
       else if (equal(word,'numerical')) then
          ff%numerical = .true.
       else if (equal(word,'analytical')) then
          ff%numerical = .false.
       else if (equal(word,'nocore')) then
          ff%usecore = .false.
          if (.not.allocated(ff%zpsp)) allocate(ff%zpsp(ff%c%nspc))
          ff%zpsp = -1
       else if (equal(word,'typnuc')) then
          ok = eval_next(ff%typnuc,line,lp)
          if (.not.ok) then
             errmsg = "wrong typnuc"
             return
          end if
          if (ff%typnuc /= -3 .and. ff%typnuc /= -1 .and. &
             ff%typnuc /= +1 .and. ff%typnuc /= +3) then
             errmsg = "wrong typnuc"
             return
          end if
       else if (equal(word,'normalize')) then
          if (.not.ff%type == type_grid) then
             errmsg = "normalize incompatible with fields other than grids"
             return
          end if
          ok = eval_next(norm,line,lp)
          if (.not. ok) then
             errmsg = "value for normalize keyword missing"
             return
          end if
          call ff%grid%normalize(norm)
       else if (equal(word,'zpsp')) then
          ff%usecore = .true.
          if (.not.allocated(ff%zpsp)) allocate(ff%zpsp(ff%c%nspc))
          do while (.true.)
             lp2 = lp

             ! the species with this name and, if it is an atomic
             ! symbol, all the species of the element (LOAD takes only
             ! atomic symbols, and species of an element can have
             ! other names: Fe and Fe1)
             word2 = getword(line,lp)
             iz = -1
             if (len_trim(word2) > 0 .and. len_trim(word2) <= 2) iz = zatguess(word2)
             is = -1
             do i = 1, ff%c%nspc
                if (equali(ff%c%spc(i)%name,word2)) is = i
             end do
             if (is < 0 .and. iz <= 0) then
                ! must be some other keyword
                lp = lp2
                exit
             end if
             aux = getword(line,lp)
             if (.not.isinteger(iq,aux)) then
                errmsg = "wrong syntax in ZPSP"
                return
             end if
             do i = 1, ff%c%nspc
                if (equali(ff%c%spc(i)%name,word2) .or. ff%c%spc(i)%z == iz) ff%zpsp(i) = iq
             end do
          end do

          ! register the species
          ff%usecore = any(ff%zpsp > 0)
          if (ff%usecore) then
             do i = 1, ff%c%nspc
                if (ff%zpsp(i) > 0) then
                   call grid1_register_core(ff%c%spc(i)%z,ff%zpsp(i),errmsg,ti)
                   if (len_trim(errmsg) > 0) return
                end if
             end do
          end if
       else if (len_trim(word) > 0) then
          errmsg = "unknown extra keyword"
          return
       else
          exit
       end if
    end do

    ! precompute the grid interpolation coefficients
    if (allocated(ff%grid)) call ff%grid%build_interp()

  end subroutine field_set_options

  !> Whether the grid field f looks like an all-electron density by
  !> comparing it with the promolecular density of free all-electron
  !> atoms (rho_pro) on the grid's own nodes, so that the grid spacing
  !> cancels. Returns:
  !> - rnuc: the median over the symmetry-unique atoms with Z >= 3 of
  !>   f/rho_pro at the node nearest the nucleus. About 1 or more for an
  !>   all-electron (or core) density; nearly zero for valence/pseudo
  !>   densities and other scalar fields.
  !> - rval: the median of f/rho_pro over a subset of the nodes in the
  !>   valence region (rho_pro between 1e-3 and 0.1 a.u.).
  !>   About 1 for all-electron and valence densities; nearly zero for a
  !>   core-only density. Only calculated if rnuc is in its window.
  !> rnuc is zero and rval is -huge(1d0) if they could not be
  !> calculated. Changes nothing in the field.
  module function field_guess_allelectron(f,rnuc,rval) result(isae)
    use tools, only: qcksort
    use param, only: icrd_crys
    class(field), intent(in) :: f
    real*8, intent(out) :: rnuc
    real*8, intent(out) :: rval
    logical :: isae

    ! acceptance windows for the two ratios (calibrated with the AE and
    ! valence densities from VASP, QE, abinit, siesta, and Gaussian; the
    ! lower bounds leave room for a single spin channel, ~0.5)
    real*8, parameter :: rnuc_min = 0.25d0, rnuc_max = 10d0
    real*8, parameter :: rval_min = 0.25d0, rval_max = 2d0
    ! the valence region, promolecular density range (a.u.)
    real*8, parameter :: rhoval_min = 1d-3, rhoval_max = 0.1d0
    integer, parameter :: nsample = 16 ! maximum number of sampled nodes per direction

    integer :: i, j, k, iat, nr, idx(3), istep(3), ns(3), l1, l2, l3
    real*8 :: xdelta(3,3), x(3), rho, rhop(3), rhopp(3,3)
    real*8, allocatable :: ratio(:), vrat3(:,:,:)
    logical :: found

    isae = .false.
    rnuc = 0d0
    rval = -huge(1d0)
    if (.not.f%isinit .or. f%type /= type_grid .or. f%usecore) return
    if (.not.allocated(f%grid)) return
    if (.not.allocated(f%grid%f)) return

    associate(g => f%grid, c => f%c)
      ! step between nodes, crystallographic coordinates
      xdelta = matmul(g%c2x,g%x2cg)

      ! nuclear ratio: the node nearest each symmetry-unique atom with Z
      ! >= 3 (for a partial grid, the first lattice image inside it)
      allocate(ratio(c%nneq))
      nr = 0
      do iat = 1, c%nneq
         if (c%spc(c%at(iat)%is)%z < 3) cycle
         found = .false.
         lloop: do l1 = -1, 1
            do l2 = -1, 1
               do l3 = -1, 1
                  idx = nint(matmul(g%c2xl,matmul(g%x2c,c%at(iat)%x + (/l1,l2,l3/) - g%x0)) * g%n)
                  if (.not.g%partial) idx = modulo(idx,g%n)
                  found = all(idx >= 0) .and. all(idx < g%n)
                  if (found) exit lloop
               end do
            end do
         end do lloop
         if (.not.found) cycle
         x = g%x0 + matmul(xdelta,real(idx,8))
         call c%promolecular_atom(x,icrd_crys,rho,rhop,rhopp,0)
         if (rho <= 0d0) cycle
         nr = nr + 1
         ratio(nr) = g%f(idx(1)+1,idx(2)+1,idx(3)+1) / rho
      end do
      if (nr == 0) return
      rnuc = median(ratio(1:nr))

      ! not an all-electron or core density: no need for the other ratio
      if (rnuc < rnuc_min .or. rnuc > rnuc_max) return

      ! valence-region ratio: median of f/rho_pro over a strided subset of
      ! the nodes (robust against the oscillations of the core-only
      ! densities, which a sum is not)
      istep = (g%n + nsample - 1) / nsample
      ns = (g%n + istep - 1) / istep
      allocate(vrat3(ns(1),ns(2),ns(3)))
      vrat3 = huge(1d0)
      !$omp parallel do private(x,rho,rhop,rhopp) collapse(3)
      do k = 0, ns(3)-1
         do j = 0, ns(2)-1
            do i = 0, ns(1)-1
               x = g%x0 + matmul(xdelta,real((/i,j,k/)*istep,8))
               call c%promolecular_atom(x,icrd_crys,rho,rhop,rhopp,0)
               if (rho < rhoval_min .or. rho > rhoval_max) cycle
               vrat3(i+1,j+1,k+1) = g%f(i*istep(1)+1,j*istep(2)+1,k*istep(3)+1) / rho
            end do
         end do
      end do
      !$omp end parallel do
      ratio = pack(vrat3,vrat3 < huge(1d0))
      if (size(ratio) == 0) return
      rval = median(ratio)
    end associate

    isae = (rval >= rval_min .and. rval <= rval_max)

  contains
    !> The median of the values in a (sorted in place).
    function median(a) result(am)
      real*8, intent(inout) :: a(:)
      real*8 :: am

      integer :: n

      n = size(a)
      call qcksort(a)
      if (mod(n,2) == 1) then
         am = a(n/2+1)
      else
         am = 0.5d0 * (a(n/2) + a(n/2+1))
      end if

    end function median
  end function field_guess_allelectron

  !> Load a new field using the given field seed, the crystal
  !> structure pointer, the ID of the new field in the system (id)
  !> and the parent system's C pointer (sptr). If an error was
  !> found, returns a non-zero-length error message (errmsg).
  !> Some new fields are handled at system level (see load_field_string).
  module subroutine field_new(f,seed,c,id,sptr,errmsg,ti)
    use global, only: abort_requested, abort_poll, progress_start, progress_step
    use iso_c_binding, only: c_loc
    use types, only: realloc
    use fieldseedmod, only: fieldseed
    use arithmetic, only: eval, pretokenize, token
    use tools_io, only: equal, isinteger
    use param, only: ifformat_unknown, ifformat_wien, ifformat_elk, ifformat_pi,&
       ifformat_cube, ifformat_bincube, ifformat_abinit, ifformat_vasp,&
       ifformat_vaspnov, ifformat_qub,&
       ifformat_xsf, ifformat_elkgrid, ifformat_siestagrid, ifformat_fplogrid,&
       ifformat_dftb, ifformat_pwc, ifformat_fmt, ifformat_txt, ifformat_dat,&
       ifformat_wfn, ifformat_wfx, ifformat_fchk, ifformat_molden, ifformat_as,&
       ifformat_as_promolecular, ifformat_as_core, ifformat_as_resample,&
       ifformat_as_ft_x,ifformat_as_ft_y,ifformat_as_ft_z,ifformat_as_ft_xx,&
       ifformat_as_ft_xy,ifformat_as_ft_xz,ifformat_as_ft_yy,ifformat_as_ft_yz,&
       ifformat_as_ft_zz,ifformat_as_ft_grad,ifformat_as_ft_lap,ifformat_as_ft_pot,&
       ifformat_as_clm, ifformat_as_clm_sub, ifformat_as_ghost, &
       ifformat_copy, ifformat_promolecular, ifformat_promolecular_fragment, ifformat_fhiaims
    use hashmod, only: hash
    use iso_c_binding, only: c_ptr
    use types, only: vstring
    class(field), intent(inout) :: f !< Input field
    type(fieldseed), intent(in) :: seed
    type(crystal), intent(inout), target :: c
    integer, intent(in) :: id
    type(c_ptr), intent(in) :: sptr
    character(len=:), allocatable, intent(out) :: errmsg
    type(thread_info), intent(in), optional :: ti

    integer :: i, j, k, n(3)
    type(fragment) :: fr
    real*8 :: xdelta(3,3), x(3), rho
    real*8, allocatable :: faux(:,:,:)
    logical :: ifail
    type(vstring) :: lerrmsg
    type(token), allocatable :: toklist(:)

    errmsg = ""
    if (.not.c%isinit) then
       errmsg = "crystal not initialized"
       return
    end if
    call f%end()
    f%c => c
    f%sptr = sptr
    f%id = id
    f%name = adjustl(trim(seed%fid))

    ! set the initial pseudopotential charges
    if (.not.allocated(f%zpsp)) allocate(f%zpsp(f%c%nspc))
    f%zpsp = -1

    ! set the default field flags
    call f%set_default_options()

    ! interpret the seed and load the field
    if (seed%iff == ifformat_unknown) then
       errmsg = "unknown seed format"

    elseif (seed%iff == ifformat_wien) then
       if (.not.allocated(f%wien)) allocate(f%wien)
       call f%wien%end()
       call f%wien%read_clmsum(seed%file(1),seed%file(2),errmsg,ti=ti)
       f%type = type_wien
       f%file = seed%file(1)

    elseif (seed%iff == ifformat_elk) then
       if (seed%nfile == 1) then
          if (.not.allocated(f%grid)) allocate(f%grid)
          call f%grid%end()
          call f%grid%read_elk(c_loc(c),seed%file(1),c%m_x2c,errmsg,ti=ti)
          f%type = type_grid
          f%file = seed%file(1)
       elseif (seed%nfile == 2) then
          if (.not.allocated(f%elk)) allocate(f%elk)
          call f%elk%end()
          call f%elk%read_out(c_loc(f%c),seed%file(1),seed%file(2),errmsg=errmsg,ti=ti)
          f%type = type_elk
          f%file = seed%file(1)
       else
          if (.not.allocated(f%elk)) allocate(f%elk)
          call f%elk%end()
          call f%elk%read_out(c_loc(f%c),seed%file(1),seed%file(2),seed%file(3),&
             errmsg=errmsg,ti=ti)
          f%type = type_elk
          f%file = seed%file(3)
       endif

    elseif (seed%iff == ifformat_pi) then
       if (.not.allocated(f%pi)) allocate(f%pi)
       call f%pi%read(c_loc(f%c),seed%nfile,seed%piat,seed%file,errmsg,ti=ti)
       f%type = type_pi
       f%file = "<pi ion files>"

    elseif (seed%iff == ifformat_cube) then
       if (.not.allocated(f%grid)) allocate(f%grid)
       call f%grid%end()
       call f%grid%read_cube(c_loc(c),seed%file(1),c%m_x2c,c%molx0+c%x0file,errmsg,ti=ti)
       f%type = type_grid
       f%file = seed%file(1)

    elseif (seed%iff == ifformat_bincube) then
       if (.not.allocated(f%grid)) allocate(f%grid)
       call f%grid%end()
       call f%grid%read_bincube(c_loc(c),seed%file(1),c%m_x2c,c%molx0+c%x0file,errmsg,ti=ti)
       f%type = type_grid
       f%file = seed%file(1)

    elseif (seed%iff == ifformat_abinit) then
       if (.not.allocated(f%grid)) allocate(f%grid)
       call f%grid%end()
       call f%grid%read_abinit(c_loc(c),seed%file(1),c%m_x2c,errmsg,ti=ti)
       f%type = type_grid
       f%file = seed%file(1)

    elseif (seed%iff == ifformat_vasp .or. seed%iff == ifformat_vaspnov) then
       if (.not.allocated(f%grid)) allocate(f%grid)
       call f%grid%end()
       call f%grid%read_vasp(c_loc(c),seed%file(1),c%m_x2c,(seed%iff == ifformat_vasp),seed%vaspblk,&
          errmsg,ti=ti)
       f%type = type_grid
       f%file = seed%file(1)

    elseif (seed%iff == ifformat_qub) then
       if (.not.allocated(f%grid)) allocate(f%grid)
       call f%grid%end()
       call f%grid%read_qub(c_loc(c),seed%file(1),c%m_x2c,errmsg,ti=ti)
       f%type = type_grid
       f%file = seed%file(1)

    elseif (seed%iff == ifformat_xsf) then
       if (.not.allocated(f%grid)) allocate(f%grid)
       call f%grid%end()
       call f%grid%read_xsf(c_loc(c),seed%file(1),c%m_x2c,errmsg,ti=ti)
       f%type = type_grid
       f%file = seed%file(1)

    elseif (seed%iff == ifformat_fmt) then
       if (.not.allocated(f%grid)) allocate(f%grid)
       call f%grid%end()
       call f%grid%read_fmt(c_loc(c),seed%file(1),c%m_x2c,errmsg,ti=ti)
       f%type = type_grid
       f%file = seed%file(1)

    elseif (seed%iff == ifformat_txt) then
       if (.not.allocated(f%grid)) allocate(f%grid)
       call f%grid%end()
       call f%grid%read_txt(c_loc(c),seed%file(1),c%m_x2c,errmsg,ti=ti)
       f%type = type_grid
       f%file = seed%file(1)

    elseif (seed%iff == ifformat_dat) then
       if (.not.allocated(f%grid)) allocate(f%grid)
       call f%grid%end()
       call f%grid%read_dat(c_loc(c),seed%file(1),c%m_x2c,errmsg,ti=ti)
       f%type = type_grid
       f%file = seed%file(1)

    elseif (seed%iff == ifformat_elkgrid) then
       if (.not.allocated(f%grid)) allocate(f%grid)
       call f%grid%end()
       call f%grid%read_elk(c_loc(c),seed%file(1),c%m_x2c,errmsg,ti=ti)
       f%type = type_grid
       f%file = seed%file(1)

    elseif (seed%iff == ifformat_siestagrid) then
       if (.not.allocated(f%grid)) allocate(f%grid)
       call f%grid%end()
       call f%grid%read_siesta(c_loc(c),seed%file(1),c%m_x2c,errmsg,ti=ti)
       f%type = type_grid
       f%file = seed%file(1)

    elseif (seed%iff == ifformat_fplogrid) then
       if (.not.allocated(f%grid)) allocate(f%grid)
       call f%grid%end()
       call f%grid%read_fplo(c_loc(c),seed%file(1),c%m_x2c,errmsg,ti=ti)
       f%type = type_grid
       f%file = seed%file(1)

    elseif (seed%iff == ifformat_dftb) then
       if (.not.allocated(f%dftb)) allocate(f%dftb)
       call f%dftb%end()
       call f%dftb%read(c_loc(f%c),seed%file(1),seed%file(2),seed%file(3),errmsg,ti=ti)
       f%type = type_dftb
       f%file = seed%file(1)

    elseif (seed%iff == ifformat_fhiaims) then
       if (.not.allocated(f%fhiaims)) allocate(f%fhiaims)
       call f%fhiaims%end()
       call f%fhiaims%read(c_loc(f%c),seed%file(1),errmsg,ti=ti)
       f%type = type_fhiaims
       f%file = seed%file(1)

    elseif (seed%iff == ifformat_pwc) then
       if (.not.allocated(f%grid)) allocate(f%grid)
       call f%grid%end()

       f%type = type_grid
       f%file = seed%file(1)
       call f%grid%read_pwc(c_loc(c),seed%file(1),seed%pwcspin,seed%pwcikpt,seed%pwcibnd,&
          seed%pwcemin,seed%pwcemax,c%m_x2c,errmsg,ti=ti)
       if (seed%nfile == 2) then
          call f%grid%read_wannier_chk(seed%file(2),errmsg=errmsg,ti=ti)
       elseif (seed%nfile == 3) then
          call f%grid%read_wannier_chk(seed%file(2),seed%file(3),errmsg=errmsg,ti=ti)
       end if

    elseif (seed%iff == ifformat_wfn) then
       if (.not.allocated(f%wfn)) allocate(f%wfn)
       call f%wfn%end()
       call f%wfn%read_wfn(c_loc(f%c),seed%file(1),errmsg,ti=ti)
       f%type = type_wfn
       f%file = trim(seed%file(1))

    elseif (seed%iff == ifformat_wfx) then
       if (.not.allocated(f%wfn)) allocate(f%wfn)
       call f%wfn%end()
       call f%wfn%read_wfx(c_loc(f%c),seed%file(1),errmsg,ti=ti)
       f%type = type_wfn
       f%file = trim(seed%file(1))

    elseif (seed%iff == ifformat_fchk) then
       if (.not.allocated(f%wfn)) allocate(f%wfn)
       call f%wfn%end()
       call f%wfn%read_fchk(c_loc(f%c),seed%file(1),seed%readvirtual,errmsg,ti=ti)
       f%type = type_wfn
       f%file = trim(seed%file(1))

    elseif (seed%iff == ifformat_molden) then
       if (.not.allocated(f%wfn)) allocate(f%wfn)
       call f%wfn%end()
       call f%wfn%read_molden(c_loc(f%c),seed%file(1),seed%molden_type,seed%readvirtual,errmsg,ti=ti)
       f%type = type_wfn
       f%file = trim(seed%file(1))

    elseif (seed%iff == ifformat_promolecular) then
       call f%load_promolecular(f%c,id,"<promolecular>")
       f%name = "<promolecular>"

    elseif (seed%iff == ifformat_promolecular_fragment) then
       fr = f%c%identify_fragment_from_xyz(seed%file(1),errmsg,ti=ti)
       if (len_trim(errmsg) == 0) then
          if (fr%nat > 0) then
             call f%load_promolecular(f%c,id,trim(seed%file(1)),fr)
          else
             errmsg = "fragment contains unknown atoms"
          end if
       end if
       f%name = "<promolecular using fragment>"

    elseif (seed%iff == ifformat_as_promolecular.or.seed%iff == ifformat_as_core) then
       if (.not.allocated(f%grid)) allocate(f%grid)
       call f%grid%end()
       if (seed%iff == ifformat_as_promolecular) then
          if (seed%nfile > 0) then
             fr = c%identify_fragment_from_xyz(seed%file(1),errmsg,ti=ti)
             if (len_trim(errmsg) == 0) then
                if (fr%nat > 0) then
                   call c%promolecular_array3(faux,seed%n,fr=fr)
                   call f%grid%from_array3(faux,c%m_x2c,c_loc(c))
                   deallocate(faux)
                else
                   errmsg = "zero atoms in the fragment"
                end if
             end if
             f%name = "<generated>, promolecular grid using fragment"
          else
             call c%promolecular_array3(faux,seed%n)
             call f%grid%from_array3(faux,c%m_x2c,c_loc(c))
             deallocate(faux)
             f%name = "<generated>, promolecular grid"
          end if
       else
          call f%set_options(seed%elseopt,errmsg,ti) ! I need the zpsp now
          if (all(f%zpsp < 0)) then
             errmsg = "need zpsp values for load as core"
             return
          end if
          call c%promolecular_array3(faux,seed%n,zpsp=f%zpsp)
          call f%grid%from_array3(faux,c%m_x2c,c_loc(c))
          deallocate(faux)
          f%name = "<generated>, core grid"
       end if
       ! a cancelled calculation (the GUI): the grid is incomplete
       if (abort_requested) then
          errmsg = "the load was cancelled"
          goto 999
       end if
       f%type = type_grid
       f%file = ""

    elseif (seed%iff == ifformat_as_ghost) then
       call f%load_ghost(c,id,"<ghost>",seed%expr,sptr)
       f%name = "<ghost>, " // trim(seed%expr)

    elseif (seed%iff == ifformat_as) then
       if (.not.allocated(f%grid)) allocate(f%grid)
       f%type = type_grid
       f%file = ""
       n = seed%n
       call f%grid%new_eval(sptr,c_loc(c),n,seed%expr,c%m_x2c)
       if (.not.f%grid%isinit) then
          ! This handles the cases with xc(.), structural variables,
          ! chemfunctions or fields.
          call f%grid%end()
          f%grid%n = n
          allocate(f%grid%f(n(1),n(2),n(3)))

          do i = 1, 3
             xdelta(:,i) = 0d0
             xdelta(i,i) = 1d0 / real(n(i),8)
          end do

          ! tokenizing takes a while so let's do it here and use the token list later
          call pretokenize(seed%expr,toklist,errmsg,sptr)

          ifail = .false.
          errmsg = ""
          call progress_start(n(3)*n(2),"lines")
          !$omp parallel do private(x,rho,lerrmsg)
          do k = 1, n(3)
             do j = 1, n(2)
                ! a cancelled calculation (the GUI): the caller stops
                if (abort_poll()) cycle
                do i = 1, n(1)
                   if (ifail) cycle
                   x = (i-1) * xdelta(:,1) + (j-1) * xdelta(:,2) + (k-1) * xdelta(:,3)
                   x = c%x2c(x)
                   rho = eval(seed%expr,lerrmsg%s,x,sptr,.true.,toklist)
                   f%grid%f(i,j,k) = rho
                   if (len_trim(lerrmsg%s) > 0) then
                      !$omp critical(write)
                      errmsg = lerrmsg%s
                      ifail = .true.
                      !$omp end critical(write)
                   end if
                end do
                call progress_step()
             end do
          end do
          !$omp end parallel do
          ! a cancelled calculation (the GUI): the grid is incomplete
          if (abort_requested) errmsg = "the load was cancelled"
          if (len_trim(errmsg) > 0) goto 999
          f%grid%isinit = .true.
       end if
       f%name = "<generated>, grid: " // trim(seed%expr)

    elseif (seed%iff == ifformat_copy .or. seed%iff == ifformat_as_ft_x .or.&
       seed%iff == ifformat_as_ft_y .or. seed%iff == ifformat_as_ft_z .or. &
       seed%iff == ifformat_as_ft_xx .or. seed%iff == ifformat_as_ft_xy .or. &
       seed%iff == ifformat_as_ft_xz .or. seed%iff == ifformat_as_ft_yy .or. &
       seed%iff == ifformat_as_ft_yz .or. seed%iff == ifformat_as_ft_zz .or. &
       seed%iff == ifformat_as_ft_grad .or. seed%iff == ifformat_as_ft_lap .or. &
       seed%iff == ifformat_as_ft_pot .or.&
       seed%iff == ifformat_as_clm .or. seed%iff == ifformat_as_clm_sub .or.&
       seed%iff == ifformat_as_resample) then
       errmsg = "error in file format for field_new"
    else
       errmsg = "unknown seed format"
    end if
    if (len_trim(errmsg) > 0) goto 999

    ! set the rest of the variables passed with the field
    call f%set_options(seed%elseopt,errmsg,ti)
    if (len_trim(errmsg) > 0) goto 999

    ! if this is an "as core" field, deactivate the use of an additonal core (double count)
    if (seed%iff == ifformat_as_core) then ! same as nocore
       f%usecore = .false.
       if (.not.allocated(f%zpsp)) allocate(f%zpsp(f%c%nspc))
       f%zpsp = -1
    end if

    f%isinit = .true.
    call f%init_cplist()

    return
999 continue ! error termination with non-zero errmsg
    call f%end()

  end subroutine field_new

  !> Load a ghost field using expression expr. c = pointer to the
  !> crystal structure, id = numerical ID of the new field. name =
  !> name of the new field. sptr = C pointer to the parent system.
  module subroutine load_ghost(f,c,id,name,expr,sptr)
    use fragmentmod, only: fragment
    use hashmod, only: hash
    use iso_c_binding, only: c_ptr
    class(field), intent(inout) :: f !< Input/output field
    type(crystal), intent(in), target :: c
    integer, intent(in) :: id
    character*(*), intent(in) :: name
    character*(*), intent(in) :: expr
    type(c_ptr), intent(in) :: sptr

    if (.not.c%isinit) return
    call f%end()
    f%c => c
    f%id = id
    f%isinit = .true.
    f%type = type_ghost
    f%numerical = .true.
    f%exact = .false.
    f%name = adjustl(name)
    f%file = ""
    if (.not.allocated(f%zpsp)) allocate(f%zpsp(f%c%nspc))
    f%zpsp = -1
    f%expr = expr
    f%sptr = sptr
    call f%init_cplist()

  end subroutine load_ghost

  !> Load a promolecular density field using the given crystal
  !> structure. The ID and name of the field are also set using
  !> the provided arguments.
  module subroutine load_promolecular(f,c,id,name,fr)
    use fragmentmod, only: fragment
    class(field), intent(inout) :: f !< Input field
    type(crystal), intent(in), target :: c
    integer, intent(in) :: id
    character*(*), intent(in) :: name
    type(fragment), intent(in), optional :: fr

    if (.not.c%isinit) return
    call f%end()
    f%c => c
    f%id = id
    f%isinit = .true.
    if (present(fr)) then
       f%type = type_promol_frag
       f%fr = fr
    else
       f%type = type_promol
    end if
    f%numerical = .false.
    f%exact = .false.
    f%name = adjustl(name)
    f%file = ""
    f%typnuc = -3
    if (.not.allocated(f%zpsp)) allocate(f%zpsp(f%c%nspc))
    f%zpsp = -1
    call f%init_cplist()

  end subroutine load_promolecular

  !> Load field as a transformation of the 3d grid given in g. The
  !> transformation is given by ityp (ifformat_as_* flags in param).
  !> The resulting field is returned in f. The crystal structure (c)
  !> is used to inform the transformation. id and name are the
  !> numerical id and name of the new field. If ifformat_as_pot and
  !> isry_ is present and true, the output potential is in Rydberg. If
  !> ifformat_as_resample, the optional argument n contains the size
  !> of the resample grid, and it is mandatory.
  module subroutine load_as_fftgrid(f,c,id,name,g,ityp,isry_,n)
    use grid3mod, only: grid3
    use fragmentmod, only: fragment
    use tools_io, only: ferror, faterr
    use param, only: ifformat_as_resample
    class(field), intent(inout) :: f !< Input/output field
    type(crystal), intent(in), target :: c
    integer, intent(in) :: id
    character*(*), intent(in) :: name
    type(grid3), intent(in) :: g
    integer, intent(in) :: ityp
    logical, intent(in), optional :: isry_
    integer, intent(in), optional :: n(3)

    logical :: isry

    isry = .false.
    if (present(isry_)) isry = isry_

    if (ityp == ifformat_as_resample .and..not.present(n)) &
       call ferror("load_as_fftgrid","need size for fft resample",faterr)

    if (.not.c%isinit) return
    call f%end()
    f%c => c
    f%id = id
    f%isinit = .true.
    f%type = type_grid
    if (.not.allocated(f%grid)) allocate(f%grid)
    if (ityp == ifformat_as_resample) then
       call f%grid%resample(g,n)
    else
       call f%grid%fft(g,ityp)
    end if
    f%numerical = .false.
    f%exact = .false.
    f%name = adjustl(name)
    f%file = ""
    f%typnuc = -3
    if (.not.allocated(f%zpsp)) allocate(f%zpsp(f%c%nspc))
    f%zpsp = -1
    call f%init_cplist()

  end subroutine load_as_fftgrid

  !> Load field as a 3d grid given in g with dimensions n. The
  !> resulting field is returned in f. The crystal structure (c) is
  !> used to inform the transformation. id and name are the numerical
  !> id and name of the new field. If the grid does not span the
  !> cell, x0 is its origin (cryst. coords.) and x2cl the vectors that
  !> span it (Cartesian), as in grid3%from_array3.
  module subroutine load_grid_from_array3(f,c,id,name,g,x0,x2cl)
    use iso_c_binding, only: c_loc
    use fragmentmod, only: fragment
    class(field), intent(inout) :: f !< Input/output field
    type(crystal), intent(in), target :: c
    integer, intent(in) :: id
    character*(*), intent(in) :: name
    real*8, intent(in) :: g(:,:,:)
    real*8, intent(in), optional :: x0(3), x2cl(3,3)

    if (.not.c%isinit) return
    call f%end()
    f%c => c
    f%id = id
    f%isinit = .true.
    f%type = type_grid
    if (.not.allocated(f%grid)) allocate(f%grid)
    call f%grid%from_array3(g,c%m_x2c,c_loc(c),x0,x2cl)
    f%numerical = .false.
    f%exact = .false.
    f%name = adjustl(name)
    f%file = ""
    f%typnuc = -3
    if (.not.allocated(f%zpsp)) allocate(f%zpsp(f%c%nspc))
    f%zpsp = -1
    call f%init_cplist()

  end subroutine load_grid_from_array3

  !> Replace the values of grid field f by g (moved in; the
  !> dimensions of the grid), keeping its geometry, name, and
  !> options: the derived caches of the grid (interpolation
  !> coefficients, smoothing stencil) are dropped and the identifier
  !> of the data (cuid) renewed, so everything keyed on it (costs, GUI
  !> samples) is redone. The recipe of the field (set_recipe) is
  !> dropped: it made the values that are replaced. ok is false, and
  !> nothing changes, if f is not an initialized grid field or the
  !> dimensions differ.
  module subroutine replace_grid_data(f,g,ok)
    use global, only: new_uid
    class(field), intent(inout) :: f
    real*8, allocatable, intent(inout) :: g(:,:,:)
    logical, intent(out) :: ok

    ok = .false.
    if (.not.f%isinit .or. f%type /= type_grid) return
    if (.not.allocated(f%grid) .or. .not.allocated(g)) return
    if (.not.f%grid%isinit) return
    if (any(shape(g) /= f%grid%n)) return
    call move_alloc(g,f%grid%f)
    if (allocated(f%grid%c2)) deallocate(f%grid%c2)
    f%grid%smr_nlist = 0
    if (allocated(f%grid%smr_ilist)) deallocate(f%grid%smr_ilist)
    if (allocated(f%grid%smr_xlist)) deallocate(f%grid%smr_xlist)
    if (allocated(f%grid%smr_phiinv)) deallocate(f%grid%smr_phiinv)
    if (allocated(f%grid%smr_rho0)) deallocate(f%grid%smr_rho0)
    if (allocated(f%loadcmd)) deallocate(f%loadcmd)
    if (allocated(f%loadfiles)) deallocate(f%loadfiles)
    f%cuid = new_uid()
    ok = .true.

  end subroutine replace_grid_data

  !> Write grid field f as a Gaussian cube file (binary: critic2's
  !> bincube) named file, on the domain of its grid (the cell, or the
  !> grid's own box for a partial grid). ok is false, and nothing is
  !> written, if f is not an initialized grid field.
  module subroutine write_grid_cube(f,file,binary,ok)
    use tools_io, only: file_writable
    class(field), intent(in) :: f
    character*(*), intent(in) :: file
    logical, intent(in) :: binary
    logical, intent(out) :: ok

    integer :: j
    real*8 :: x2cd(3,3), x0c(3), xd(3,3)

    ok = .false.
    if (.not.f%isinit .or. f%type /= type_grid .or. .not.associated(f%c)) return
    if (.not.allocated(f%grid)) return
    if (.not.f%grid%isinit) return

    ! the cube writer stops the program if the file cannot be opened
    if (.not.file_writable(file)) return

    call f%grid%get_domain(x2cd,x0c)
    do j = 1, 3
       xd(:,j) = x2cd(:,j) / real(f%grid%n(j),8)
    end do
    call f%c%writegrid_cube(f%grid%f,file,.false.,binary,xd,x0c+f%c%molx0)
    ok = .true.

  end subroutine write_grid_cube

  !> Set the command cmd (a LOAD line without the keyword) that makes
  !> field f again, and the files it reads (files; none if absent),
  !> for the GUI scene files.
  module subroutine set_recipe(f,cmd,files)
    class(field), intent(inout) :: f
    character*(*), intent(in) :: cmd
    character*(*), intent(in), optional :: files(:)

    integer :: i

    f%loadcmd = trim(cmd)
    if (allocated(f%loadfiles)) deallocate(f%loadfiles)
    if (present(files)) then
       allocate(f%loadfiles(size(files,1)))
       do i = 1, size(files,1)
          f%loadfiles(i) = files(i)
       end do
    end if

  end subroutine set_recipe

  !> Calculate the scalar field f at point v (Cartesian) and its
  !> derivatives up to nder. Return the results in res0. If periodic
  !> is present and false, consider the field is defined in a
  !> non-periodic system. This routine is thread-safe.
  recursive module subroutine grd(f,v,request,res,periodic)
    use wfn_private, only: wfn_uhf
    use arithmetic, only: eval
    use types, only: scalar_value
    use global, only: CP_hdegen
    use tools_math, only: rsindex
    use tools_io, only: ferror, faterr
    use types, only: field_evaluation_avail, fieldeval_category_f, fieldeval_category_fder1, &
       fieldeval_category_fder2,&
       fieldeval_category_gkin, fieldeval_category_stress, fieldeval_category_spin,&
       fieldeval_category_mo, fieldeval_category_mep, fieldeval_category_uslater,&
       fieldeval_category_nheff, fieldeval_category_xhole,&
       fieldeval_category_NUM
    use param, only: icrd_cart
    class(field), intent(inout) :: f !< Input field
    real*8, intent(in) :: v(3) !< Target point in Cartesian coordinates
    type(field_evaluation_avail), intent(in) :: request !< Requested properties to calculate
    type(scalar_value), intent(out) :: res !< Output density and related scalar properties
    logical, intent(in), optional :: periodic !< Whether the system is to be considered periodic (molecules only)

    real*8 :: wx(3), wxr(3), wc(3), wcr(3), x(3), rdum
    integer :: i, nid, idx(3), nder, nderl, ndernum
    real*8 :: rho, grad(3), h(3,3), rhox(3), rhov(3), gradx(3,3), gradv(3,3)
    real*8 :: hx(3,3,3), hv(3,3,3), gkinx(3)
    real*8 :: fval(-ndif_jmax:ndif_jmax,3), fzero, virx, stressx(3,3)
    logical :: isgrid, per, skipvalassign, valid, dospin, dogkin
    character(len=:), allocatable :: errmsg

    real*8, parameter :: hini = 1d-3, errcnv = 1d-8
    real*8, parameter :: neargrideps = 1d-12

    if (.not.f%isinit) call ferror("grd","field not initialized",faterr)

    ! initialize output quantities
    call res%clear()
    res%valid = .true.
    call res%ev%clear()

    ! calculate the nder
    if (request%avail(fieldeval_category_fder2)) then
       nder = 2
    elseif (request%avail(fieldeval_category_fder1)) then
       nder = 1
    elseif (request%avail(fieldeval_category_f)) then
       nder = 0
    else
       nder = -1
    end if

    ! initialize flags
    if (present(periodic)) then
       per = periodic
    else
       per = .true.
    end if

    ! With numerical derivatives, the field and its derivatives are
    ! calculated by finite differences after the type selector. The
    ! selector still runs, with nder = -1, for the quantities that
    ! have no numerical counterpart (kinetic energy density, etc.).
    res%isnuc = .false.
    ndernum = -1
    if (f%numerical .and. nder >= 0) then
       ndernum = nder
       nder = -1
    end if

    ! To the main cell. Add a small safe zone around the limits of the unit cell
    ! to prevent precision problems.
    wx = f%c%c2x(v)
    wxr = f%c%c2xr(v)
    if (per) then
       do i = 1, 3
          if (wx(i) < -flooreps .or. wx(i) > 1d0+flooreps) &
             wx(i) = wx(i) - real(floor(wx(i)),8)
          if (wxr(i) < -flooreps .or. wxr(i) > 1d0+flooreps) &
             wxr(i) = wxr(i) - real(floor(wxr(i)),8)
       end do
    else
       if (.not.f%c%ismolecule) &
          call ferror("grd","non-periodic calculation in a crystal",faterr)
       ! if outside the main cell and the field is limited to a certain region of
       ! space, nullify the result and exit
       if ((any(wx < -flooreps) .or. any(wx > 1d0+flooreps)) .and. &
          f%type == type_grid .or. f%type == type_wien .or. f%type == type_elk .or.&
          f%type == type_pi) then
          res%valid = .false.
          return
       end if
    end if
    wc = f%c%x2c(wx)
    wcr = f%c%xr2c(wxr)

    ! type selector
    skipvalassign = .false.
    select case(f%type)
    case(type_grid)
       isgrid = .false.
       if (nder == 0 .and..not.f%grid%partial) then
          ! maybe we can get the grid point directly (the nodes of a
          ! partial grid are not fractions of the cell)
          x = modulo(wx,1d0) * f%grid%n
          idx = nint(x)
          isgrid = all(abs(x-idx) < neargrideps)
       end if
       if (isgrid) then
          idx = modulo(idx,f%grid%n)+1
          res%f = f%grid%f(idx(1),idx(2),idx(3))
          res%gf = 0d0
          res%hf = 0d0
          res%ev%avail(fieldeval_category_f) = .true.
       else
          call f%grid%interp(wx,res%f,res%gf,res%hf,valid)
          ! transformation of gf and hf to Cartesian done internally

          if (.not.valid) then
             call res%clear()
             res%valid = .false.
             return
          end if
          res%ev%avail(fieldeval_category_f) = .true.
          res%ev%avail(fieldeval_category_fder1) = .true.
          res%ev%avail(fieldeval_category_fder2) = .true.
       endif

    case(type_wien)
       call f%wien%rho2(wx,nder,res%f,res%gf,res%hf)
       res%gf = matmul(transpose(f%c%m_c2x),res%gf)
       res%hf = matmul(matmul(transpose(f%c%m_c2x),res%hf),f%c%m_c2x)

       if (nder >= 0) res%ev%avail(fieldeval_category_f) = .true.
       if (nder >= 1) res%ev%avail(fieldeval_category_fder1) = .true.
       if (nder >= 2) res%ev%avail(fieldeval_category_fder2) = .true.

    case(type_elk)
       call f%elk%rho2(wx,nder,res%f,res%gf,res%hf)
       res%gf = matmul(transpose(f%c%m_c2x),res%gf)
       res%hf = matmul(matmul(transpose(f%c%m_c2x),res%hf),f%c%m_c2x)

       if (nder >= 0) res%ev%avail(fieldeval_category_f) = .true.
       if (nder >= 1) res%ev%avail(fieldeval_category_fder1) = .true.
       if (nder >= 2) res%ev%avail(fieldeval_category_fder2) = .true.

    case(type_pi)
       call f%pi%rho2(wcr,f%exact,res%f,res%gf,res%hf)
       ! transformation of gf and hf to Cartesian not needed

       res%ev%avail(fieldeval_category_f) = .true.
       res%ev%avail(fieldeval_category_fder1) = .true.
       res%ev%avail(fieldeval_category_fder2) = .true.

    case(type_wfn)
       ! local nder
       nderl = nder
       if (request%avail(fieldeval_category_gkin)) nderl = max(nderl,1)
       if (request%avail(fieldeval_category_stress)) nderl = max(nderl,2)
       ! numerical derivatives: the valence and spin quantities have no
       ! numerical counterpart, so the wavefunction is always evaluated
       ! up to the requested order (no effect otherwise: ndernum = -1)
       nderl = max(nderl,ndernum)
       if (nderl >= 0) then
          call f%wfn%rho2(wcr,nderl,rhox,rhov,gradx,gradv,hx,hv,gkinx,virx,stressx)
          ! transformation of gf and hf to Cartesian not needed

          ! arrange output values
          skipvalassign = .true. ! valence and core assigned here
          res%f = rhox(1)
          res%fval = rhov(1)
          res%ev%avail(fieldeval_category_f) = .true.
          res%spinpol = (f%wfn%wfntyp == wfn_uhf)
          call set_spin_props(res,nderl,rhox,gradx,hx,gkinx,rhov,gradv,hv)

          if (nderl > 0) then
             res%gf = gradx(:,1)
             res%gfmodval = norm2(gradv(:,1))
             res%ev%avail(fieldeval_category_fder1) = .true.

             res%gkin = gkinx(1)
             res%ev%avail(fieldeval_category_gkin) = .true.

             if (nderl > 1) then
                res%hf = hx(:,:,1)
                res%del2fval = hv(1,1,1)+hv(2,2,1)+hv(3,3,1)
                res%ev%avail(fieldeval_category_fder2) = .true.

                res%stress = stressx
                res%vir = virx
                res%ev%avail(fieldeval_category_stress) = .true.
             end if
          end if
       end if

       ! calculate molecular orbitals and other special properties
       if (request%avail(fieldeval_category_mo)) then
          if (request%moini > 0) then
             call ferror("grd","calculation of MO range not implemetned",faterr)
          else
             call f%wfn%calculate_mo(wcr,res%fspc,request%moini,request%moend,errmsg)
             if (len(errmsg) == 0) &
                res%ev%avail(fieldeval_category_mo) = .true.
          end if
       elseif (request%avail(fieldeval_category_mep)) then
          call f%wfn%mep(wcr,res%fspc,valid)
          if (valid) &
             res%ev%avail(fieldeval_category_mep) = .true.
       elseif (request%avail(fieldeval_category_uslater)) then
          call f%wfn%uslater(wcr,valid,res%fspc)
          if (valid) &
             res%ev%avail(fieldeval_category_uslater) = .true.
       elseif (request%avail(fieldeval_category_nheff)) then
          call f%wfn%uslater(wcr,valid,rdum,nheff=res%fspc)
          if (valid) &
             res%ev%avail(fieldeval_category_nheff) = .true.
       elseif (request%avail(fieldeval_category_xhole)) then
          call f%wfn%xhole(wcr,request%xref,res%fspc,valid)
          if (valid) &
             res%ev%avail(fieldeval_category_xhole) = .true.
       end if

    case(type_dftb,type_fhiaims)
       nderl = nder
       if (request%avail(fieldeval_category_gkin)) nderl = max(nderl,1)
       ! spin densities of a spin-polarized calculation (FHI-aims), only
       ! when asked for (twice the cost)
       dospin = .false.
       if (f%type == type_fhiaims) &
          dospin = request%avail(fieldeval_category_spin) .and. f%fhiaims%nspin == 2
       ! numerical derivatives: the kinetic energy density and the spin
       ! quantities have no numerical counterpart; if either is
       ! requested, evaluate up to the requested order
       if (nderl >= 0 .or. dospin) nderl = max(nderl,ndernum)
       ! the kinetic energy density of an FHI-aims field with first
       ! derivatives only (gradient paths) is calculated if it is asked
       ! for, or with the spin densities: it takes three of the four
       ! products with the density matrix
       dogkin = request%avail(fieldeval_category_gkin) .or. dospin .or. nderl > 1
       if (nderl >= 0) then
          if (f%type == type_dftb) then
             call f%dftb%rho2(wcr,f%exact,nderl,res%f,res%gf,res%hf,res%gkin)
          else
             call f%fhiaims%rho2(wcr,nderl,dospin,dogkin,rhox,gradx,hx,gkinx)
             res%f = rhox(1)
             res%gf = gradx(:,1)
             res%hf = hx(:,:,1)
             res%gkin = gkinx(1)
             res%spinpol = (f%fhiaims%nspin == 2)
             ! all-electron: the valence spin densities are the spin densities
             if (dospin) call set_spin_props(res,nderl,rhox,gradx,hx,gkinx,rhox,gradx,hx)
          end if
          ! transformation of gf and hf to Cartesian not needed

          res%ev%avail(fieldeval_category_f) = .true.
          if (nderl > 0) then
             res%ev%avail(fieldeval_category_fder1) = .true.
             res%ev%avail(fieldeval_category_gkin) = (f%type == type_dftb) .or. dogkin
             if (nderl > 1) then
                res%ev%avail(fieldeval_category_fder2) = .true.
             end if
          end if
       end if

    case(type_promol)
       if (nder >= 0) then
          call f%c%promolecular_atom(wcr,icrd_cart,res%f,res%gf,res%hf,nder)
          ! transformation of gf and hf to Cartesian not needed

          if (nder >= 0) res%ev%avail(fieldeval_category_f) = .true.
          if (nder >= 1) res%ev%avail(fieldeval_category_fder1) = .true.
          if (nder >= 2) res%ev%avail(fieldeval_category_fder2) = .true.
       end if

    case(type_promol_frag)
       call f%c%promolecular_atom(wcr,icrd_cart,res%f,res%gf,res%hf,nder,fr=f%fr)
       ! transformation of gf and hf to Cartesian not needed

       if (nder >= 0) res%ev%avail(fieldeval_category_f) = .true.
       if (nder >= 1) res%ev%avail(fieldeval_category_fder1) = .true.
       if (nder >= 2) res%ev%avail(fieldeval_category_fder2) = .true.

    case(type_ghost)
       if (nder >= 0) then
          res%f = eval(f%expr,errmsg,wc,f%sptr,periodic)
          if (len_trim(errmsg) == 0) &
             res%ev%avail(fieldeval_category_f) = .true.
       end if

    case default
       call ferror("grd","unknown scalar field type",faterr)
    end select

    ! Numerical derivatives. These replace whatever the type selector
    ! calculated for the field and its derivatives. grd0 includes the
    ! core, so there is no core augmentation afterwards (nder = -1).
    if (ndernum >= 0) then
       fzero = grd0(f,v,periodic,valid)
       if (.not.valid) then
          res%valid = .false.
          call res%clear()
          return
       end if
       res%f = fzero
       res%gf = 0d0
       res%hf = 0d0
       if (ndernum > 0) then
          ! x
          fval(:,1) = 0d0
          fval(0,1) = fzero
          res%gf(1) = f%der1i((/1d0,0d0,0d0/),v,hini,errcnv,fval(:,1),periodic)
          ! y
          fval(:,2) = 0d0
          fval(0,2) = fzero
          res%gf(2) = f%der1i((/0d0,1d0,0d0/),v,hini,errcnv,fval(:,2),periodic)
          ! z
          fval(:,3) = 0d0
          fval(0,3) = fzero
          res%gf(3) = f%der1i((/0d0,0d0,1d0/),v,hini,errcnv,fval(:,3),periodic)

          if (ndernum > 1) then
             ! xx, yy, zz
             res%hf(1,1) = f%der2ii((/1d0,0d0,0d0/),v,0.5d0*hini,errcnv,fval(:,1),periodic)
             res%hf(2,2) = f%der2ii((/0d0,1d0,0d0/),v,0.5d0*hini,errcnv,fval(:,2),periodic)
             res%hf(3,3) = f%der2ii((/0d0,0d0,1d0/),v,0.5d0*hini,errcnv,fval(:,3),periodic)
             ! xy, xz, yz
             res%hf(1,2) = f%der2ij((/1d0,0d0,0d0/),(/0d0,1d0,0d0/),v,hini,hini,errcnv,periodic)
             res%hf(1,3) = f%der2ij((/1d0,0d0,0d0/),(/0d0,0d0,1d0/),v,hini,hini,errcnv,periodic)
             res%hf(2,3) = f%der2ij((/0d0,1d0,0d0/),(/0d0,0d0,1d0/),v,hini,hini,errcnv,periodic)
             ! final
             res%hf(2,1) = res%hf(1,2)
             res%hf(3,1) = res%hf(1,3)
             res%hf(3,2) = res%hf(2,3)
          end if
       end if
       res%ev%avail(fieldeval_category_f) = .true.
       res%ev%avail(fieldeval_category_fder1) = .true.
       res%ev%avail(fieldeval_category_fder2) = .true.
    end if

    ! save the valence-only value
    if (.not.skipvalassign) then
       if (request%avail(fieldeval_category_f)) &
          res%fval = res%f
       if (request%avail(fieldeval_category_fder1)) &
          res%gfmodval = norm2(res%gf) ! gfmod is not calculated until the end
       if (request%avail(fieldeval_category_fder2)) &
          res%del2fval = res%hf(1,1) + res%hf(2,2) + res%hf(3,3)

       ! with numerical derivatives, the field and its derivatives
       ! already have the core (grd0): take it out of the valence values
       if (ndernum >= 0 .and. f%usecore .and. any(f%zpsp /= -1)) then
          call f%c%promolecular_atom(wc,icrd_cart,rho,grad,h,ndernum,zpsp=f%zpsp)
          if (request%avail(fieldeval_category_f)) &
             res%fval = res%f - rho
          if (request%avail(fieldeval_category_fder1)) &
             res%gfmodval = norm2(res%gf - grad)
          if (request%avail(fieldeval_category_fder2)) &
             res%del2fval = res%del2fval - (h(1,1) + h(2,2) + h(3,3))
       end if
    end if

    ! augment with the core if applicable
    if (f%usecore .and. any(f%zpsp /= -1)) then
       if (nder >= 0) then
          call f%c%promolecular_atom(wc,icrd_cart,rho,grad,h,nder,zpsp=f%zpsp)
          if (request%avail(fieldeval_category_f)) &
             res%f = res%f + rho
          if (request%avail(fieldeval_category_fder1)) &
             res%gf  = res%gf + grad
          if (request%avail(fieldeval_category_fder2)) &
             res%hf = res%hf + h
       end if
    end if

    ! If it's on a nucleus, nullify the gradient (may not be zero in
    ! grid fields, for instance)
    nid = f%c%identify_atom(wc,icrd_cart,distmax=1d-5)
    res%isnuc = (nid > 0)

    ! gradient
    if (request%avail(fieldeval_category_fder1)) then
       if (res%isnuc) then
          res%gf = 0d0
          if (.not.skipvalassign) res%gfmodval = 0d0
       end if
       res%gfmod = norm2(res%gf)
    end if

    ! hessian
    if (request%avail(fieldeval_category_fder2)) then
       res%del2f = res%hf(1,1) + res%hf(2,2) + res%hf(3,3)
       res%hfevec = res%hf
       call rsindex(res%hfevec,res%hfeval,res%r,res%s,CP_hdegen)
    end if

    ! are we happy?
    res%satisfied = .true.
    do i = 1, fieldeval_category_NUM
       if (request%avail(i)) &
          res%satisfied = res%satisfied .and. res%ev%avail(i)
    end do

  end subroutine grd

  !> Report in av the property categories field f is able, in
  !> principle, to evaluate: the request/response counterpart of the
  !> per-type dispatch in grd (keep the two in sync). Categories other
  !> than the field and its derivatives require a molecular
  !> wavefunction (type_wfn), except the kinetic energy density, which
  !> DFTB+ and FHI-aims fields also provide.
  module subroutine eval_avail(f,av)
    use types, only: field_evaluation_avail, fieldeval_category_gkin, fieldeval_category_spin,&
       fieldeval_category_fder1, fieldeval_category_fder2
    class(field), intent(in) :: f
    type(field_evaluation_avail), intent(out) :: av

    call av%clear()
    if (.not.f%isinit) return
    select case (f%type)
    case (type_grid,type_wien,type_elk,type_pi,type_promol,type_promol_frag)
       call av%field_nder2()
    case (type_wfn)
       av%avail = .true.
    case (type_dftb)
       call av%field_nder2()
       av%avail(fieldeval_category_gkin) = .true.
    case (type_fhiaims)
       call av%field_nder2()
       av%avail(fieldeval_category_gkin) = .true.
       av%avail(fieldeval_category_spin) = (f%fhiaims%nspin == 2)
    case (type_ghost)
       call av%field_only()
    end select

    ! numerical differentiation provides the first and second
    ! derivatives whatever the field type (ghost fields always use it)
    if (f%numerical) then
       av%avail(fieldeval_category_fder1) = .true.
       av%avail(fieldeval_category_fder2) = .true.
    end if

  end subroutine eval_avail

  !> Return .true. if this is a molecular wavefunction field whose
  !> source file contains virtual (unoccupied) orbitals that were not
  !> read, i.e. if re-reading the file with the readvirtual option
  !> would make the virtual orbitals available.
  module function has_unread_virtuals(f)
    class(field), intent(in) :: f
    logical :: has_unread_virtuals

    has_unread_virtuals = .false.
    if (.not.f%isinit) return
    if (f%type /= type_wfn) return
    if (.not.allocated(f%wfn)) return
    has_unread_virtuals = f%wfn%virtinfile .and. .not.f%wfn%hasvirtual

  end function has_unread_virtuals

  !> Calculate only the value of the scalar field at the given point
  !> (v in Cartesian). If periodic is present and false, consider the
  !> field is defined in a non-periodic system. This routine is
  !> thread-safe.
  recursive module function grd0(f,v,periodic,valid)
    use arithmetic, only: eval
    use tools_io, only: ferror, faterr, usegui
    use param, only: icrd_cart
    class(field), intent(inout) :: f
    real*8, dimension(3), intent(in) :: v !< Target point in cartesian or spherical coordinates.
    real*8 :: grd0
    logical, intent(in), optional :: periodic !< Whether the system is to be considered periodic (molecules only)
    logical, intent(out), optional :: valid !< whether the evaluation was inside the field domain

    real*8 :: wx(3), wxr(3), wc(3), wcr(3)
    integer :: i
    real*8 :: h(3,3), grad(3), rho, rhoaux, gkin, vir, stress(3,3)
    real*8 :: hx(3,3,3), hv(3,3,3), gradx(3,3), gradv(3,3)
    real*8 :: rhox(3), rhov(3), gkinx(3)
    logical :: per, valid_
    character(len=:), allocatable :: errmsg

    ! initialize
    if (present(periodic)) then
       per = periodic
    else
       per = .true.
    end if
    grd0 = 0d0
    if (present(valid)) valid = .true.

    ! To the main cell. Add a small safe zone around the limits of the unit cell
    ! to prevent precision problems.
    wx = f%c%c2x(v)
    wxr = f%c%c2xr(v)
    if (per) then
       do i = 1, 3
          if (wx(i) < -flooreps .or. wx(i) > 1d0+flooreps) &
             wx(i) = wx(i) - real(floor(wx(i)),8)
          if (wxr(i) < -flooreps .or. wxr(i) > 1d0+flooreps) &
             wxr(i) = wxr(i) - real(floor(wxr(i)),8)
       end do
    else
       if (.not.f%c%ismolecule) &
          call ferror("grd","non-periodic calculation in a crystal",faterr)
       ! if outside the main cell and the field is limited to a certain region of
       ! space, nullify the result and exit
       if ((any(wx < -flooreps) .or. any(wx > 1d0+flooreps)) .and. &
          (f%type == type_grid .or. f%type == type_wien .or. f%type == type_elk .or.&
          f%type == type_pi)) then
          if (present(valid)) valid = .false.
          return
       end if
    end if
    wc = f%c%x2c(wx)
    wcr = f%c%xr2c(wxr)

    ! type selector
    select case(f%type)
    case(type_grid)
       call f%grid%interp(wx,rho,grad,h,valid_)
       if (.not.valid_) then
          rho = 0d0
          if (present(valid)) valid = .false.
       end if
    case(type_wien)
       call f%wien%rho2(wx,0,rho,grad,h)
    case(type_elk)
       call f%elk%rho2(wx,0,rho,grad,h)
    case(type_pi)
       call f%pi%rho2(wcr,f%exact,rho,grad,h)
    case(type_wfn)
       call f%wfn%rho2(wcr,0,rhox,rhov,gradx,gradv,hx,hv,gkinx,vir,stress)
       rho = rhox(1)
    case(type_dftb)
       call f%dftb%rho2(wcr,f%exact,0,rho,grad,h,gkin)
    case(type_fhiaims)
       call f%fhiaims%rho2(wcr,0,.false.,.false.,rhox,gradx,hx,gkinx)
       rho = rhox(1)
    case(type_promol)
       call f%c%promolecular_atom(wcr,icrd_cart,rho,grad,h,0)
    case(type_promol_frag)
       call f%c%promolecular_atom(wcr,icrd_cart,rho,grad,h,0,fr=f%fr)
    case(type_ghost)
       rho = eval(f%expr,errmsg,wc,f%sptr,periodic)
       if (len_trim(errmsg) > 0) then
          ! in the GUI, a point where the expression cannot be evaluated
          ! is a point outside the domain of the field
          if (.not.usegui) call ferror("grd",errmsg,faterr)
          rho = 0d0
          if (present(valid)) valid = .false.
       end if
    case default
       call ferror("grd","unknown scalar field type",faterr)
    end select

    if (f%usecore .and. any(f%zpsp /= -1)) then
       call f%c%promolecular_atom(wc,icrd_cart,rhoaux,grad,h,0,zpsp=f%zpsp)
       rho = rho + rhoaux
    end if
    grd0 = rho

  end function grd0

  !> Function derivative using finite differences and Richardson's
  !> extrapolation formula. This routine is thread-safe.
  recursive module function der1i(f,dir,x,h,errcnv,pool,periodic)
    class(field), intent(inout) :: f
    real*8 :: der1i
    real*8, intent(in) :: dir(3)
    real*8, intent(in) :: x(3), h, errcnv
    real*8, intent(inout) :: pool(-ndif_jmax:ndif_jmax)
    logical, intent(in), optional :: periodic

    real*8 :: err
    real*8 :: ww, hh, erract, n(ndif_jmax,ndif_jmax)
    real*8 :: f0, fp, fm
    integer :: i, j
    integer :: nh

    der1i = 0d0
    nh = 0
    hh = h
    if (pool(nh+1) == 0d0) then
       f0 = f%grd0(x+dir*hh,periodic)
       pool(nh+1) = f0
    else
       f0 = pool(nh+1)
    end if
    fp = f0
    if (pool(-nh-1) == 0d0) then
       f0 = f%grd0(x-dir*hh,periodic)
       pool(-nh-1) = f0
    else
       f0 = pool(-nh-1)
    end if
    fm = f0
    n(1,1) = (fp - fm) / (hh+hh)

    err = big
    do j = 2, ndif_jmax
       hh = hh / derw
       nh = nh + 1
       if (pool(nh+1) == 0d0) then
          f0 = f%grd0(x+dir*hh,periodic)
          pool(nh+1) = f0
       else
          f0 = pool(nh+1)
       end if
       fp = f0
       if (pool(-nh-1) == 0d0) then
          f0 = f%grd0(x-dir*hh,periodic)
          pool(-nh-1) = f0
       else
          f0 = pool(-nh-1)
       end if
       fm = f0
       n(1,j) = (fp - fm) / (hh+hh)
       ww = derw2
       do i = 2, j
          n(i,j) = (ww*n(i-1,j)-n(i-1,j-1))/(ww-1d0)
          ww = ww * derw2
          erract = max (abs(n(i,j)-n(i-1,j)), abs(n(i,j)-n(i-1,j-1)))
          if (erract.le.err) then
             err = erract
             der1i = n(i,j)
          endif
       enddo
       if ( abs(n(j,j)-n(j-1,j-1)) .gt. safe*err .or. err .le. errcnv ) return
    enddo

  end function der1i

  !> Function second derivative using finite differences and
  !> Richardson's extrapolation formula. This routine is thread-safe.
  recursive module function der2ii(f,dir,x,h,errcnv,pool,periodic)
    class(field), intent(inout) :: f
    real*8 :: der2ii
    real*8, intent(in) :: dir(3)
    real*8, intent(in) :: x(3), h, errcnv
    real*8, intent(inout) :: pool(-ndif_jmax:ndif_jmax)
    logical, intent(in), optional :: periodic

    real*8 :: err
    real*8 :: ww, hh, erract, n(ndif_jmax, ndif_jmax)
    real*8 :: fx, fp, fm, f0
    integer :: i, j
    integer :: nh

    der2ii = 0d0
    nh = 0
    hh = h
    if (pool(nh) == 0d0) then
       f0 = f%grd0(x,periodic)
       pool(nh) = f0
    else
       f0 = pool(nh)
    end if
    fx = 2 * f0
    if (pool(nh-1) == 0d0) then
       f0 = f%grd0(x-dir*(hh+hh),periodic)
       pool(nh-1) = f0
    else
       f0 = pool(nh-1)
    end if
    fm = f0
    if (pool(nh+1) == 0d0) then
       f0 = f%grd0(x+dir*(hh+hh),periodic)
       pool(nh+1) = f0
    else
       f0 = pool(nh+1)
    end if
    fp = f0
    n(1,1) = (fp - fx + fm) / (4d0*hh*hh)
    err = big
    do j = 2, ndif_jmax
       hh = hh / derw
       nh = nh + 1
       if (pool(nh+1) == 0d0) then
          f0 = f%grd0(x-dir*(hh+hh),periodic)
          pool(nh+1) = f0
       else
          f0 = pool(nh+1)
       end if
       fm = f0
       if (pool(-nh-1) == 0d0) then
          f0 = f%grd0(x+dir*(hh+hh),periodic)
          pool(-nh-1) = f0
       else
          f0 = pool(-nh-1)
       end if
       fp = f0
       n(1,j) = (fp - fx + fm) / (4d0*hh*hh)
       ww = derw2
       erract = 0d0
       do i = 2, j
          n(i,j) = (ww*n(i-1,j)-n(i-1,j-1))/(ww-1d0)
          ww = ww * derw2
          erract = max (abs(n(i,j)-n(i-1,j)), abs(n(i,j)-n(i-1,j-1)))
          if (erract.le.err) then
             err = erract
             der2ii = n(i,j)
          endif
       enddo
       if (erract .gt. safe*err .or. err .le. errcnv) return
    enddo
    return
  end function der2ii

  !> Function mixed second derivative using finite differences and
  !> Richardson's extrapolation formula. This routine is thread-safe.
  recursive module function der2ij(f,dir1,dir2,x,h1,h2,errcnv,periodic)
    class(field), intent(inout) :: f
    real*8 :: der2ij
    real*8, intent(in) :: dir1(3), dir2(3)
    real*8, intent(in) :: x(3), h1, h2, errcnv
    logical, intent(in), optional :: periodic

    real*8 :: err, fpp, fmp, fpm, fmm, f0
    real*8 :: hh1, hh2, erract, ww
    real*8 :: n(ndif_jmax,ndif_jmax)
    integer :: i, j

    der2ij = 0d0
    hh1 = h1
    hh2 = h2
    f0 = f%grd0(x+dir1*hh1+dir2*hh2,periodic)
    fpp = f0
    f0 = f%grd0(x+dir1*hh1-dir2*hh2,periodic)
    fpm = f0
    f0 = f%grd0(x-dir1*hh1+dir2*hh2,periodic)
    fmp = f0
    f0 = f%grd0(x-dir1*hh1-dir2*hh2,periodic)
    fmm = f0
    n(1,1) = (fpp - fmp - fpm + fmm ) / (4d0*hh1*hh2)
    err = big
    do j = 2, ndif_jmax
       hh1 = hh1 / derw
       hh2 = hh2 / derw
       f0 = f%grd0(x+dir1*hh1+dir2*hh2,periodic)
       fpp = f0
       f0 = f%grd0(x+dir1*hh1-dir2*hh2,periodic)
       fpm = f0
       f0 = f%grd0(x-dir1*hh1+dir2*hh2,periodic)
       fmp = f0
       f0 = f%grd0(x-dir1*hh1-dir2*hh2,periodic)
       fmm = f0
       n(1,j) = (fpp - fmp - fpm + fmm) / (4d0*hh1*hh2)
       ww = derw2
       do i = 2, j
          n(i,j) = (ww*n(i-1,j)-n(i-1,j-1))/(ww-1d0)
          ww = ww * derw2
          erract = max (abs(n(i,j)-n(i-1,j)), abs(n(i,j)-n(i-1,j-1)))
          if (erract.le.err) then
             err = erract
             der2ij = n(i,j)
          endif
       enddo
       if ( abs(n(j,j)-n(j-1,j-1)) .gt. safe*err .or. err .le. errcnv ) return
    enddo
  end function der2ij

  !> Return a string description of the field type.
  module function typestring(f,short) result(s)
    use tools_io, only: faterr, ferror
    class(field), intent(in) :: f
    character(len=:), allocatable :: s
    logical, intent(in) :: short

    if (.not.short) then
       select case (f%type)
       case (type_uninit)
          s = "not used"
       case (type_promol)
          s = "promolecular"
       case (type_grid)
          s = "grid"
       case (type_wien)
          s = "wien2k"
       case (type_elk)
          s = "elk"
       case (type_pi)
          s = "pi"
       case (type_wfn)
          s = "molecular wavefunction"
       case (type_dftb)
          s = "dftb+"
       case (type_fhiaims)
          s = "fhi-aims"
       case (type_promol_frag)
          s = "promolecular fragment"
       case (type_ghost)
          s = "ghost field"
       case default
          call ferror('typestring','unknown field type',faterr)
       end select
    else
       select case (f%type)
       case (type_uninit)
          s = "??"
       case (type_promol)
          s = "promol"
       case (type_grid)
          s = "grid"
       case (type_wien)
          s = "wien2k"
       case (type_elk)
          s = "elk"
       case (type_pi)
          s = "pi"
       case (type_wfn)
          s = "molwfn"
       case (type_dftb)
          s = "dftb+"
       case (type_fhiaims)
          s = "aims"
       case (type_promol_frag)
          s = "profrg"
       case (type_ghost)
          s = "ghost"
       case default
          call ferror('typestring','unknown field type',faterr)
       end select
    end if

  endfunction typestring

  !> Write information about the field to the standard output. If
  !> isload is true, show load-time information. If isset is true,
  !> show flags for this field.
  module subroutine printinfo(f,isload,isset)
    use citations, only: cite_print, cite_smoothrho_2022
    use grid3mod, only: mode_smr
    use wfn_private, only: molwfn, wfn_rhf, wfn_rohf, wfn_uhf, wfn_frac, &
       molden_type_orca, molden_type_psi4, molden_type_adf_sto, molden_type_generic, &
       molden_type_xtb, molden_type_pyscf
    use global, only: dunit0, iunit, iunitname0
    use tools_math, only: det3
    use tools_io, only: uout, string, ferror, faterr, ioj_center, nameguess, &
       ioj_right
    use param, only: hartoev
    class(field), intent(in) :: f
    logical, intent(in) :: isload
    logical, intent(in) :: isset
    real*8 :: fspin, omega

    character(len=:), allocatable :: str, aux
    integer :: i, is, j, k, n(3), nmoa, nmob, nocca, noccb
    real*8 :: x0(3)
    real*8 :: gmin, gmax, gmean, grms, rnp

    ! header
    if (.not.f%isinit) then
       write (uout,'("  Not initialized ")')
       return
    end if

    ! general information about the field
    if (len_trim(f%name) > 0) &
       write (uout,'("  Name: ",A)') string(f%name)
    if (len_trim(f%file) > 0) then
       write (uout,'("  Source: ",A)') string(f%file)
    else
       write (uout,'("  Source: <generated>")')
    end if
    write (uout,'("  Type: ",A)') f%typestring(.false.)

    ! type-specific
    if (f%type == type_promol) then
       !
    elseif (f%type == type_grid) then
       ! grids
       n = f%grid%n
       if (isload) then
          if (f%grid%partial) then
             write (uout,'("  Spans the unit cell? No")')
          else
             write (uout,'("  Spans the unit cell? Yes")')
          end if
          write (uout,'("  Grid dimensions : ",3(A,"  "))') (string(n(j)),j=1,3)
          if (f%c%ismolecule) then
             x0 = (f%c%x2c(f%grid%x0) + f%c%molx0) * dunit0(iunit)
             write (uout,'("  Grid origin (",A,") : ",3(A,"  "))') iunitname0(iunit),&
                (string(x0(j),'f',decimal=8),j=1,3)
          end if
          write (uout,'("  Grid origin (cryst. coords.) : ",3(A,"  "))') (string(f%grid%x0(j),'f',decimal=8),j=1,3)
          write (uout,'("  Max. length Voronoi-relevant vector (",A,"):  ",2(A,"  "))') iunitname0(iunit), &
             string(f%grid%dmax*dunit0(iunit),'f',decimal=5)
          write (uout,'("  First elements... ",3(A,"  "))') (string(f%grid%f(1,1,j),'e',decimal=12),j=1,min(3,f%grid%n(3)))
          write (uout,'("  Last elements... ",3(A,"  "))') &
             (string(f%grid%f(n(1),n(2),n(3)-2+j),'e',decimal=12),j=3-min(3,f%grid%n(3)),2)
          ! every quantity below comes from a single pass over the grid;
          ! the sum is n times the mean and the sum of squares n times the
          ! mean square, so the integrals are just the mean times a volume
          call f%grid%stats(fmin=gmin,fmax=gmax,fmean=gmean,frms=grms)
          rnp = real(product(n),8)
          write (uout,'("  Sum of elements... ",A)') string(gmean * rnp,'e',decimal=12)
          write (uout,'("  Sum of squares of elements... ",A)') string(grms * grms * rnp,'e',decimal=12)

          omega = det3(f%grid%x2cl)
          write (uout,'("  Grid domain/cell volume = ",A,"/",A)') string(omega,'f',decimal=4), string(f%c%omega,'f',decimal=4)
          write (uout,'("  Grid domain integral (",A,") = ",A)') string(f%id),&
             string(gmean * omega,'f',decimal=8)
          write (uout,'("  Cell integral (",A,") = ",A)') string(f%id),&
             string(gmean * f%c%omega,'f',decimal=8)
          write (uout,'("  Min: ",A)') string(gmin,'e',decimal=8)
          write (uout,'("  Average: ",A)') string(gmean,'e',decimal=8)
          write (uout,'("  Max: ",A)') string(gmax,'e',decimal=8)
       end if
       if (isset) then
          write (uout,'("  Interpolation mode (1=nearest,2=linear,3=spline,4=tricubic,5=smoothrho): ",A)') string(f%grid%mode)
          if (f%grid%mode == mode_smr) then
             write (uout,'("    smoothrho with ",A," stencil nodes and smoothing dmax factor = ",A)') &
                string(f%grid%smr_nenv), string(f%grid%smr_fdmax,'f',decimal=4)
             call cite_print((/cite_smoothrho_2022/),indent=4)
          end if
       end if
    elseif (f%type == type_wien) then
       if (isload) then
          write (uout,'("  Complex?: ",L)') f%wien%cmpl
          write (uout,'("  Spherical harmonics expansion LMmax: ",A)') string(size(f%wien%lm,2))
          write (uout,'("  Max. points in radial grid: ",A)') string(size(f%wien%slm,1))
          write (uout,'("  Total number of plane waves (new/orig): ",A,"/",A)') string(f%wien%nwav), string(f%wien%lastind)
       end if
       if (isset) then
          write (uout,'("  Density-style normalization? ",L)') f%wien%cnorm
       end if
    elseif (f%type == type_elk) then
       if (isload) then
          write (uout,'("  Number of LM pairs: ",A)') string(size(f%elk%rhomt,2))
          write (uout,'("  Max. points in radial grid: ",A)') string(size(f%elk%rhomt,1))
          write (uout,'("  Total number of plane waves: ",A)') string(size(f%elk%rhok))
       end if
    elseif (f%type == type_pi) then
       if (isset) then
          write (uout,'("  Exact calculation? ",L)') f%exact
       end if
       write (uout,'("  List of species and associated ion files")')
       write (uout,'("# spc  name    Z  ion file")')
       do i = 1, f%c%nspc
          if (f%pi%bas(i)%pi_used) then
             str = trim(f%pi%bas(i)%piname)
          else
             str = "<not used>"
          end if
          write (uout,'(99("  ",A))') &
             string(i,length=3,justify=ioj_right), &
             string(f%c%spc(f%c%at(i)%is)%name,length=5,justify=ioj_center), &
             string(f%c%spc(f%c%at(i)%is)%z,length=2,justify=ioj_right), &
             trim(str)
       end do

    elseif (f%type == type_wfn) then
       if (isload) then
          if (f%wfn%issto) then
             str = "(STO)"
          else
             str = "(GTO)"
          end if
          if (f%wfn%molden_type == molden_type_orca) then
             write (uout,'("  Molden file dialect: orca")')
          else if (f%wfn%molden_type == molden_type_psi4) then
             write (uout,'("  Molden file dialect: psi4")')
          else if (f%wfn%molden_type == molden_type_adf_sto) then
             write (uout,'("  Molden file dialect: ADF (STOs)")')
          else if (f%wfn%molden_type == molden_type_generic) then
             write (uout,'("  Molden file dialect: generic")')
          else if (f%wfn%molden_type == molden_type_xtb) then
             write (uout,'("  Molden file dialect: xtb")')
          else if (f%wfn%molden_type == molden_type_pyscf) then
             write (uout,'("  Molden file dialect: pyscf")')
          end if
          if (f%wfn%wfntyp == wfn_rhf) then
             write (uout,'("  Wavefunction type: restricted")')
             write (uout,'("  Number of MOs (total): ",A)') string(f%wfn%nmoall)
             write (uout,'("  Number of MOs (occupied): ",A)') string(f%wfn%nmoocc)
          elseif (f%wfn%wfntyp == wfn_rohf) then
             write (uout,'("  Wavefunction type: restricted open")')
             write (uout,'("  Number of MOs (total): ",A)') string(f%wfn%nmoall)
             write (uout,'("  Number of MOs (occupied): ",A)') string(f%wfn%nmoocc)
             write (uout,'("  Number of MOs (doubly-occupied): ",A)') string(f%wfn%nalpha)
          elseif (f%wfn%wfntyp == wfn_uhf) then
             write (uout,'("  Wavefunction type: unrestricted")')
             nmoa = f%wfn%get_mo_nspin(1,nocca)
             nmob = f%wfn%get_mo_nspin(2,noccb)
             write (uout,'("  Number of MOs (total): ",A," (alpha=",A,",beta=",A,")")') &
                string(f%wfn%nmoall), string(nmoa), string(nmob)
             write (uout,'("  Number of MOs (occupied): ",A," (alpha=",A,",beta=",A,")")') &
                string(f%wfn%nmoocc), string(nocca), string(noccb)
          elseif (f%wfn%wfntyp == wfn_frac) then
             write (uout,'("  Wavefunction type: fractional occupation")')
             write (uout,'("  Number of MOs: ",A)') string(f%wfn%nmoocc)
             write (uout,'("  Number of electrons: ",A)') string(nint(sum(f%wfn%occ(1:f%wfn%nmoocc))))
          end if
          write (uout,'("  Number of primitives ",A,": ",A)') str, string(f%wfn%npri)
          write (uout,'("  Number of EDFs: ",A)') string(f%wfn%nedf)
       end if
    elseif (f%type == type_dftb) then
       if (isload) then
          write (uout,'("  Number of states: ",A)') string(f%dftb%nstates)
          write (uout,'("  Number of spin channels: ",A)') string(f%dftb%nspin)
          write (uout,'("  Number of orbitals: ",A)') string(f%dftb%norb)
          write (uout,'("  Number of kpoints: ",A)') string(f%dftb%nkpt)
          write (uout,'("  Real wavefunction? ",L)') f%dftb%isreal
       end if
       if (isset) then
          write (uout,'("  Exact calculation? ",L)') f%exact
       end if
    elseif (f%type == type_fhiaims) then
       if (isload) then
          write (uout,'("  Number of states: ",A)') string(f%fhiaims%nstates)
          write (uout,'("  Number of spin channels: ",A)') string(f%fhiaims%nspin)
          write (uout,'("  Number of basis functions: ",A)') string(f%fhiaims%nbas)
          write (uout,'("  Number of kpoints: ",A)') string(f%fhiaims%nkpt)
          write (uout,'("  Real wavefunction? ",L)') f%fhiaims%isreal
          if (allocated(f%fhiaims%cs)) then
             write (uout,'("  Occupied orbitals: ",A)') string(f%fhiaims%nocc)
          else
             write (uout,'("  Density matrix blocks: ",A," (",A," MB)")') string(f%fhiaims%nblk),&
                string(size(f%fhiaims%dm,1,kind=8)*8d0/1024d0**2,'f',decimal=1)
          end if
       end if
    elseif (f%type == type_promol_frag) then
       if (isload) then
          write (uout,'("  Number of atoms in fragment: ",A)') string(f%fr%nat)
       end if
    elseif (f%type == type_ghost) then
       write (uout,'("  Expression: ",A)') string(f%expr)
    else
       call ferror("printinfo","unknown field type",faterr)
    end if

    ! flags for any field
    if (isset) then
       write (uout,'("  Use core densities? ",L)') f%usecore
       if (any(f%zpsp > 0)) then
          str = ""
          do i = 1, f%c%nspc
             if (f%zpsp(i) > 0) then
                aux = str // string(f%c%spc(i)%name) // "(" // string(f%zpsp(i)) // "), "
                str = aux
             end if
          end do
          aux = str
          str = aux(1:len_trim(aux)-1)
          write (uout,'("  Core charges (ZPSP): ",A)') str
       end if
       write (uout,'("  Numerical derivatives? ",L)') f%numerical
       write (uout,'("  Nuclear CP signature: ",A)') string(f%typnuc)
    end if

    write (uout,'("  Number of non-equivalent critical points: ",A)') string(f%ncp)
    write (uout,'("  Number of critical points in the unit cell: ",A)') string(f%ncpcel)

    if (f%type == type_grid) then
       if (f%grid%isqe) then
          if (f%grid%qe%nspin == 1) then
             fspin = 2d0
          else
             fspin = 1d0
          end if

          write (uout,*)
          write (uout,'("+ Plane-wave Kohn-Sham states for this field")')
          write (uout,'("  Spin: ",A," K-points: ",A," Bands: ",A)') string(f%grid%qe%nspin), string(f%grid%qe%nks), &
             string(f%grid%qe%nbnd)
          do i = 1, f%grid%qe%nks
             write (uout,'("# kpt ",A," (",A," ",A," ",A,") w=",A)') string(i,2,justify=ioj_right), &
                (string(f%grid%qe%kpt(j,i),'f',decimal=4,justify=ioj_right),j=1,3),&
                string(f%grid%qe%wk(i),'e',decimal=8)
             do is = 1, f%grid%qe%nspin
                write (uout,'("  Ek(",A,"):",99(" ",A))') string(is),&
                   (string(f%grid%qe%ek(j,i,1) * hartoev,'f',6,2,justify=ioj_right),j=1,f%grid%qe%nbnd)
                write (uout,'(" Occ(",A,"):",99(" ",A))') string(is),&
                   (string(f%grid%qe%occ(j,i,1)/f%grid%qe%wk(i)*fspin,'f',6,2,justify=ioj_right),j=1,f%grid%qe%nbnd)
             end do
          end do
       end if

       if (f%grid%iswan) then
          write (uout,*)
          write (uout,'("+ Wannier functions information for this field")')
          write (uout,'("  Real-space lattice vectors: ",3(A," "))') (string(f%grid%qe%nk(i)),i=1,3)
          write (uout,'("  Spin: ",A," Bands: ",A)') string(f%grid%qe%nspin), string(f%grid%qe%nbnd)
          write (uout,'("  Wannier function centers (cryst. coords.) and spreads: ")')
          write (uout,'("# bnd spin        ----  center  ----        spread(",A,")")') iunitname0(iunit)
          do i = 1, f%grid%qe%nspin
             do j = 1, f%grid%qe%nbndw(i)
                write (uout,'("  ",99(A," "))') string(j,4,ioj_center), string(i,2,ioj_center), &
                   (string(f%grid%qe%center(k,j,i),'f',10,6,4),k=1,3),&
                   string(f%grid%qe%spread(j,i) * dunit0(iunit),'f',14,8,4)
             end do
          end do
       end if
    end if

  end subroutine printinfo

  !> Write the field info to a JSON object. The field object to json
  !> with root p.
  module subroutine write_json(f,json,p)
    use json_module, only: json_value, json_core
    class(field), intent(in) :: f
    type(json_core), intent(inout) :: json
    type(json_value), pointer, intent(inout) :: p

    type(json_value), pointer :: s

    if (.not.f%isinit) return
    call json%create_object(s,'field')
    call json%add(p,s)

    call json%add(s,'id',f%id)
    call json%add(s,'name',trim(f%name))
    if (len_trim(f%file) > 0) then
       call json%add(s,'source',trim(f%file))
    else
       call json%add(s,'source','generated')
    end if
    call json%add(s,'type',trim(f%typestring(.false.)))

  end subroutine write_json

  !> Copy the critical point list of the field (the CPs, the complete
  !> list, and the bond paths) to backup b.
  module subroutine backup_cplist(f,b)
    class(field), intent(in) :: f
    type(cplist_backup), intent(out) :: b

    b%fcp_deferred = f%fcp_deferred
    b%ncp = f%ncp
    b%ncpcel = f%ncpcel
    if (allocated(f%cp)) b%cp = f%cp
    if (allocated(f%cpcel)) b%cpcel = f%cpcel
    if (allocated(f%cpgp)) b%cpgp = f%cpgp

  end subroutine backup_cplist

  !> Restore the critical point list of the field from backup b, made
  !> by backup_cplist. The backup is consumed (its arrays are moved).
  module subroutine restore_cplist(f,b)
    class(field), intent(inout) :: f
    type(cplist_backup), intent(inout) :: b

    f%fcp_deferred = b%fcp_deferred
    f%ncp = b%ncp
    f%ncpcel = b%ncpcel
    if (allocated(f%cp)) deallocate(f%cp)
    if (allocated(b%cp)) call move_alloc(b%cp,f%cp)
    if (allocated(f%cpcel)) deallocate(f%cpcel)
    if (allocated(b%cpcel)) call move_alloc(b%cpcel,f%cpcel)
    if (allocated(f%cpgp)) deallocate(f%cpgp)
    if (allocated(b%cpgp)) call move_alloc(b%cpgp,f%cpgp)

  end subroutine restore_cplist

  !> Initialize the critical point list with the atoms in the crystal
  !> structure.
  module subroutine init_cplist(f)
    use global, only: rbetadef, atomeps
    class(field), intent(inout) :: f

    integer :: i

    if (.not.f%c%isinit) return

    f%fcp_deferred = .true.
    if (allocated(f%cp)) deallocate(f%cp)
    if (allocated(f%cpcel)) deallocate(f%cpcel)
    if (allocated(f%cpgp)) deallocate(f%cpgp)

    !.initialize
    f%ncp = f%c%nneq
    allocate(f%cp(f%ncp))
    f%ncpcel = f%c%ncel
    allocate(f%cpcel(f%ncpcel))

    ! insert the nuclei in the list
    do i = 1, f%ncp
       f%cp(i)%x = f%c%at(i)%x - floor(f%c%at(i)%x)
       f%cp(i)%r = f%c%at(i)%r
       f%cp(i)%typ = f%typnuc
       f%cp(i)%typind = (f%cp(i)%typ+3)/2
       f%cp(i)%mult = f%c%at(i)%mult
       f%cp(i)%isdeg = .false.
       f%cp(i)%isnnm = .false.
       f%cp(i)%isnuc = .true.
       f%cp(i)%idx = i
       f%cp(i)%ir = 1
       f%cp(i)%ic = 1
       f%cp(i)%lvec = 0
       f%cp(i)%name = f%c%spc(f%c%at(i)%is)%name
       f%cp(i)%rbeta = rbetadef

       ! properties at the nuclei
       f%cp(i)%brdist = 0d0
       f%cp(i)%brpathlen = 0d0
       f%cp(i)%brang = 0d0

       ! calculate the point group symbol
       f%cp(i)%pg = f%c%sitesymm(f%cp(i)%x,atomeps)
    enddo

    ! add positions to the complete cp list
    call cpcel_nuclei(f)

  end subroutine init_cplist

  !> Calculate the scalar field at the nuclei and fill the
  !> corresponding fields in f%cp and f%cpcel. This operation is
  !> deferred from init_cplist to avoid the slow down of field
  !> initalization it causes.
  module subroutine init_cplist_deferred(f)
    use types, only: field_evaluation_avail
    class(field), intent(inout) :: f

    type(field_evaluation_avail) :: request
    integer :: i

    if (.not.f%fcp_deferred) return
    f%fcp_deferred = .false.

    call request%field_nder2()
    do i = 1, f%c%nneq
       call f%grd(f%c%at(i)%r,request,f%cp(i)%s)
       f%cp(i)%s%r = 3
       f%cp(i)%s%s = f%typnuc
    end do

  end subroutine init_cplist_deferred

  !> Name of the CP checkpoint file for this field: the file the
  !> field was read from with .chk_cps appended. If the field was not
  !> read from a file, root.chk_cps if root is given, or an empty
  !> string otherwise.
  module function chk_cps_file(f,root) result(file)
    class(field), intent(in) :: f
    character*(*), intent(in), optional :: root
    character(len=:), allocatable :: file

    file = trim(f%file)
    if (len(file) == 0 .or. index(file,"<") == 1) then
       if (.not.present(root)) then
          file = ""
          return
       end if
       file = trim(root)
    end if
    file = file // ".chk_cps"

  end function chk_cps_file

  !> Write the CP list of the field to checkpoint file. Returns a
  !> non-empty errmsg if the file could not be written.
  module subroutine write_chk_cps(f,file,errmsg,ti)
    use tools_io, only: fopen_write, fclose
    class(field), intent(in) :: f
    character*(*), intent(in) :: file
    character(len=:), allocatable, intent(out) :: errmsg
    type(thread_info), intent(in), optional :: ti

    character(len=:), allocatable :: str
    integer, allocatable :: ihdr(:)
    real*8, allocatable :: rhdr(:)
    integer :: lu, i, j

    errmsg = ""
    lu = fopen_write(file,"unformatted",errstop=.false.,ti=ti)
    if (lu < 0) then
       errmsg = "could not open checkpoint file " // file
       return
    end if

    call chk_fingerprint(f,ihdr,rhdr,str)
    write (lu) chk_magic, chk_version
    write (lu) size(ihdr), size(rhdr), len(str)
    write (lu) ihdr, rhdr, str
    write (lu) f%ncp, f%ncpcel
    write (lu) (f%cp(i),i=1,f%ncp)
    write (lu) (f%cpcel(i),i=1,f%ncpcel)
    write (lu) allocated(f%cpgp)
    if (allocated(f%cpgp)) then
       do i = 1, f%ncp
          do j = 1, 2
             write (lu) f%cpgp(j,i)%n
             if (f%cpgp(j,i)%n > 0) write (lu) f%cpgp(j,i)%x(:,1:f%cpgp(j,i)%n)
          end do
       end do
    end if
    call fclose(lu)

  end subroutine write_chk_cps

  !> Read the CP list of the field from a checkpoint file (and the
  !> bond paths, if the file has them). found is true if the file
  !> exists. The file is not used, and errmsg is
  !> non-empty, if it does not correspond to the current structure
  !> and field or if it cannot be read. The CP lists of the field are
  !> only modified if the whole file is read successfully.
  module subroutine read_chk_cps(f,file,found,errmsg,ti)
    use tools_io, only: fopen_read, fclose
    class(field), intent(inout) :: f
    character*(*), intent(in) :: file
    logical, intent(out) :: found
    character(len=:), allocatable, intent(out) :: errmsg
    type(thread_info), intent(in), optional :: ti

    character(len=:), allocatable :: str, str0
    integer, allocatable :: ihdr(:), ihdr0(:)
    real*8, allocatable :: rhdr(:), rhdr0(:)
    type(cp_type), allocatable :: cp(:), cpcel(:)
    type(cp_gpath), allocatable :: cpgp(:,:)
    character(len=len(chk_magic)) :: magic
    integer :: lu, i, j, ios, version, ni, nr, ns, ncp, ncpcel, n
    logical :: ok, hasgp

    real*8, parameter :: eps = 1d-6
    integer, parameter :: maxgpn = 10000000 ! largest number of points in a bond path

    errmsg = ""
    found = .false.
    if (.not.f%isinit .or. .not.associated(f%c)) return
    lu = fopen_read(file,"unformatted",errstop=.false.,ti=ti)
    if (lu < 0) return
    found = .true.

    ! check the format
    read (lu,iostat=ios) magic, version
    if (ios /= 0 .or. magic /= chk_magic .or. version < chk_version_min .or. version > chk_version) then
       errmsg = "unknown checkpoint format or version"
       call fclose(lu)
       return
    end if

    ! check the structure and field fingerprint
    call chk_fingerprint(f,ihdr0,rhdr0,str0)
    read (lu,iostat=ios) ni, nr, ns
    ok = (ios == 0 .and. ni == size(ihdr0) .and. nr == size(rhdr0) .and. ns == len(str0))
    if (ok) then
       allocate(ihdr(ni),rhdr(nr))
       allocate(character(len=ns) :: str)
       read (lu,iostat=ios) ihdr, rhdr, str
       ok = (ios == 0)
       if (ok) ok = all(ihdr == ihdr0) .and. all(abs(rhdr - rhdr0) <= eps) .and. (str == str0)
    end if
    if (.not.ok) then
       errmsg = "checkpoint does not match the structure or field"
       call fclose(lu)
       return
    end if

    ! read the CP lists
    read (lu,iostat=ios) ncp, ncpcel
    ok = (ios == 0 .and. ncp >= f%c%nneq .and. ncpcel >= f%c%ncel .and. ncpcel >= ncp)
    if (ok) then
       allocate(cp(ncp),cpcel(ncpcel))
       read (lu,iostat=ios) (cp(i),i=1,ncp)
       if (ios == 0) read (lu,iostat=ios) (cpcel(i),i=1,ncpcel)
       ok = (ios == 0)
       ! each CP of the complete list is one of the non-equivalent CPs
       if (ok) ok = all(cpcel(1:ncpcel)%idx >= 1 .and. cpcel(1:ncpcel)%idx <= ncp)
    end if

    ! read the bond paths
    hasgp = .false.
    if (ok) then
       read (lu,iostat=ios) hasgp
       ok = (ios == 0)
       if (ok .and. hasgp) then
          allocate(cpgp(2,ncp))
          paths: do i = 1, ncp
             do j = 1, 2
                read (lu,iostat=ios) n
                ok = (ios == 0 .and. n >= 0 .and. n <= maxgpn)
                if (.not.ok) exit paths
                cpgp(j,i)%n = n
                allocate(cpgp(j,i)%x(3,n))
                if (n > 0) read (lu,iostat=ios) cpgp(j,i)%x
                ok = (ios == 0)
                if (.not.ok) exit paths
             end do
          end do paths
       end if
    end if
    call fclose(lu)
    if (.not.ok) then
       errmsg = "error reading the checkpoint file"
       return
    end if

    ! commit to the field; the nuclear CPs in the checkpoint were
    ! already evaluated
    call move_alloc(cp,f%cp)
    call move_alloc(cpcel,f%cpcel)
    call move_alloc(cpgp,f%cpgp)
    f%ncp = ncp
    f%ncpcel = ncpcel
    f%fcp_deferred = .false.

  end subroutine read_chk_cps

  !> Given the point xp in crystallographic coordinates, calculates
  !> the nearest CP. In output, nid is the id from the complete CP
  !> list and dist is the distance. If type is given, only search
  !> among the CPs of that type. If nid0, consider only CPs with index
  !> nid0 (complete list) If id0, consider only CPs with index id0
  !> (non-equivalent list). If nozero, skip zero-distance CPs.
  module subroutine nearest_cp(f,xp,nid,dist,lvec,type,nid0,id0,nozero)
    class(field), intent(in) :: f
    real*8, intent(in) :: xp(:)
    integer, intent(out) :: nid
    real*8, intent(out) :: dist
    integer, intent(out), optional :: lvec(3)
    integer, intent(in), optional :: type
    integer, intent(in), optional :: nid0
    integer, intent(in), optional :: id0
    logical, intent(in), optional :: nozero

    real*8, parameter :: eps = 1d-10

    real*8 :: temp(3), dd, dmin
    integer :: j

    nid = 0
    dmin = 1d30
    do j = 1, f%ncpcel
       if (present(type)) then
          if (f%cpcel(j)%typ /= type) cycle
       end if
       if (present(nid0)) then
          if (f%cpcel(j)%idx /= nid0) cycle
       end if
       if (present(id0)) then
          if (j /= id0) cycle
       end if

       if (f%c%ismolecule) then
          temp = f%cpcel(j)%x - (xp - floor(xp))
          temp = f%c%x2c(temp)
          dd = norm2(temp)
       else
          temp = f%cpcel(j)%x - xp
          call f%c%shortest(temp,dd)
       end if
       if (present(nozero)) then
          if (dd < eps) cycle
       end if
       if (dd < dmin) then
          nid = j
          dmin = dd
          if (present(lvec)) then
             lvec = nint(f%cpcel(j)%x - xp - temp)
          end if
       end if
    end do
    dist = dmin

  end subroutine nearest_cp

  !> Identify a CP in the unit cell. Input: position in cryst
  !> coords. Output: the ncpcel CP index, or 0 if none found. eps is
  !> the distance threshold.
  module function identify_cp(f,x0,eps)
    class(field), intent(in) :: f
    integer :: identify_cp
    real*8, intent(in) :: x0(3)
    real*8, intent(in) :: eps

    real*8 :: x(3), dist2
    integer :: i

    identify_cp = 0
    do i = 1, f%ncpcel
       x = x0 - f%cpcel(i)%x
       call f%c%shortest(x,dist2)
       if (dist2 < eps) then
          identify_cp = i
          return
       end if
    end do

  end function identify_cp

  !> Test the muffin tin discontinuity. ilvl = 0: quiet. ilvl = 1:
  !> normal output.  ilvl = 2: verbose output.
  module subroutine testrmt(f,ilvl,errmsg,ti)
    use tools_io, only: uout, ferror, warning, string, fopen_write, fclose
    use types, only: scalar_value, field_evaluation_avail
    use param, only: pi
    class(field), intent(inout) :: f
    integer, intent(in) :: ilvl
    character(len=:), allocatable, intent(out) :: errmsg
    type(thread_info), intent(in), optional :: ti

    integer :: n, i, j
    integer :: ntheta, nphi
    integer :: nt, np
    real*8 :: phi, theta, dir(3), xnuc(3), xp(3)
    real*8 :: fin, fout, gfin, gfout
    real*8 :: r, rmt
    character*4 :: label
    character(len=:), allocatable :: linefile
    integer :: luline, luplane
    integer  :: npass(f%c%nneq), nfail(f%c%nneq)
    logical :: ok
    real*8 :: epsm, epsp, mepsm, mepsp, dif, dosum, mindif, maxdif
    type(scalar_value) :: res
    type(field_evaluation_avail) :: request

    real*8, parameter :: eps = 1d-3

    errmsg = ""
    if (f%type /= type_wien .and. f%type /= type_elk) then
       errmsg = "field must be of wien or elk type"
       return
    end if

    write (uout,'("* Muffin-tin discontinuity test")')

    call request%field_nder1()
    ntheta = 10
    nphi = 10
    do n = 1, f%c%nneq
       if (f%type == type_wien) then
          rmt = f%wien%rmt_atom(f%c%at(n)%x)
       else
          rmt = f%elk%rmt(f%c%at(n)%is)
       end if
       mepsm = 0d0
       mepsp = 0d0
       if (ilvl > 1) then
          write (uout,'("+ Analysis of the muffin tin discontinuity for atom ",A)') string(n)
          write (uout,'("  ntheta = ",A)') string(ntheta)
          write (uout,'("  nphi = ",A)') string(nphi)
       end if

       xnuc = f%c%at(n)%x
       if (ilvl > 1) write (uout,'("  coords = ",3(A," "))') (string(xnuc(j),'f',decimal=9),j=1,3)
       xnuc = f%c%x2c(xnuc)

       if (ilvl > 1) then
          write (uout,'("  rmt = ",A)') string(rmt,'f',decimal=7)
          write (uout,'(2(A8," "),6(A12," "),A4)') "Azim.", "Polar", "f_in",&
             "f_out", "f_in-f_out", "gf_in", "gf_out", "gf_in-gf_out", "ok?"
          write (uout,'(100("-"))')
       end if
       npass(n) = 0
       nfail(n) = 0
       dosum = 0d0
       mindif = 1d10
       maxdif = -1d10
       if (ilvl > 1) then
          ! write line
          linefile = "plane_" // string(n,2,pad0=.true.) // ".dbg"
          luplane = fopen_write(linefile,ti=ti)
          write (luplane,'("#",A,I3)') " atom: ", n
          write (luplane,'("#",A,1p,3(E20.13," "))') " at: ", f%c%at(n)%x
          write (luplane,'("#",A,1p,3(E20.13," "))') " atc: ", xnuc
          write (luplane,'("#",A,1p,E20.13)') " rmt: ", rmt
          write (luplane,'("#  theta phi in out")')
       end if
       do nt = 1, ntheta
          do np = 0, nphi
             if ((np == 0 .or. np == nphi) .and. nt /= 1) cycle
             phi = real(np,8) * pi / nphi
             theta = real(nt,8) * 2d0 * pi / ntheta
             dir(1) = 1d0 * cos(theta) * sin(phi)
             dir(2) = 1d0 * sin(theta) * sin(phi)
             dir(3) = 1d0 * cos(phi)

             xp = xnuc + (rmt+eps) * dir
             call f%grd(xp,request,res)
             fout = res%f
             gfout = dot_product(res%gf,xp-xnuc) / (rmt+eps)
             xp = xnuc + (rmt-eps) * dir
             call f%grd(xp,request,res)
             fin = res%f
             gfin = dot_product(res%gf,xp-xnuc) / (rmt-eps)

             dif = fout - fin
             dosum = dosum + dif * dif
             if (dif < mindif) mindif = dif
             if (dif > maxdif) maxdif = dif

             if (ilvl > 1) then
                ! write line
                write (luplane,'(1p,4(E20.13," "))') theta, phi, fin, fout
             end if

             if (gfin*gfout > 0d0) then
                label = "pass"
                npass(n) = npass(n) + 1
             else
                label = "fail"
                if (ilvl > 2) then
                   ! write line
                   linefile = "line_" // string(n,2,pad0=.true.) // "_" // string(nt,3,pad0=.true.) //&
                      "_" // string(np,3,pad0=.true.) // ".dbg"
                   luline = fopen_write(linefile,ti=ti)
                   write (luline,'("#",A,I3)') " atom: ", n
                   write (luline,'("#",A,1p,3(E20.13," "))') " at: ", f%c%at(n)%x
                   write (luline,'("#",A,1p,3(E20.13," "))') " atc: ", xnuc
                   write (luline,'("#",A,1p,E20.13)') " rmt: ", rmt
                   write (luline,'("#",A,1p,3(E20.13," "))') " dir: ", dir
                   write (luline,'("#",A,1p,E20.13)') " r_ini: ", 0.50d0 * rmt
                   write (luline,'("#",A,1p,E20.13)') " r_end: ", 4.50d0 * rmt
                   do i = 0, 1000
                      r = 0.50d0 * rmt + (real(i,8) / 1000) * 4d0 * rmt
                      xp = xnuc + r * dir
                      call f%grd(xp,request,res)
                      write (luline,'(1p,3(E20.13," "))') r, res%f, dot_product(res%gf,xp-xnuc) / r
                   end do

                   call fclose(luline)
                end if
                epsm = 0d0
                epsp = 0d0
                mepsm = min(epsm,mepsm)
                mepsp = max(epsp,mepsp)
                nfail(n) = nfail(n) + 1
             end if
             if (ilvl > 1) write (uout,'(2(F8.4," "),1p,6(E12.4," "),0p,A4)') &
                theta, phi, fin, fout, fin-fout, gfin, gfout, gfin-gfout, label
          end do
       end do
       dosum = sqrt(dosum / (npass(n)+nfail(n)))
       if (ilvl > 1) then
          write (uout,'(100("-"))')
          write (uout,*)
       end if
       if (ilvl > 1) then
          call fclose(luplane)
       end if
       if (nfail(n) > 0) then
          write (uout,'("  Atom: ",A," delta_m = ",A," delta_p = ",A)') &
             string(n), string(mepsm+1d-3,'f',decimal=6), string(mepsp+1d-3,'f',decimal=6)
          write (uout,*)
       end if
       write (uout,'("  Atom: ",A," rmt= ",A," RMS/max/min(fout-fin) = ",3(A,"  "))') &
          string(n), string(rmt,'f',decimal=7), string(dosum,'f',decimal=6), &
          string(maxdif,'f',decimal=6), string(mindif,'f',decimal=6)
    end do

    ok = .true.
    if (ilvl > 0) then
       write (uout,'("+ Summary ")')
       write (uout,'(A4,3(" ",A7))') "Atom", "Pass", "Fail", "Total"
    end if
    do n = 1, f%c%nneq
       if (ilvl > 0) write (uout,'(I4,3(" ",I7))') n, npass(n), nfail(n), npass(n)+nfail(n)
       ok = ok .and. (nfail(n) == 0)
    end do
    if (ilvl > 0) write (uout,*)
    write (uout,'("+ Assert - no spurious CPs on the muffin tin surface: ",L1/)') ok
    if (.not.ok) call ferror('testrmt','Spurious CPs on the muffin tin surface!',warning)

  end subroutine testrmt

  !> Test the speed of the grd call by calculating npts random point
  !> in the unit cell. Write the results to the standard output.
  module subroutine benchmark(f,npts)
    use tools_io, only: uout, string
    use types, only: scalar_value, field_evaluation_avail
    implicit none
    class(field), intent(inout) :: f
    integer, intent(in) :: npts

    integer :: i, j
    real*8 :: x(3), aux(3), dist
    integer :: c1, c2, rate
    real*8, allocatable :: randn(:,:,:)
    type(scalar_value) :: res
    logical :: inrmt
    integer, allocatable :: wpts(:)
    type(field_evaluation_avail) :: request

    allocate(wpts(f%c%nneq+1))
    write (uout,'("* Benchmark of the field ")')
    write (uout,'("* Field : ",A)') string(f%id)
    call request%field_only()

    if (f%type == type_wien .or. f%type == type_elk) then
       wpts = 0
       allocate(randn(3,npts,f%c%nneq+1))

       out: do while (any(wpts(1:f%c%nneq+1) < npts))
          call random_number(x)
          do i = 1, f%c%ncel
             if (f%c%atcel(i)%idx > f%c%nneq) cycle
             aux = x - f%c%atcel(i)%x
             aux = f%c%x2c(aux - nint(aux))
             dist = norm2(aux)
             if (f%type == type_wien) then
                inrmt = (dist < f%wien%rmt_atom(f%c%at(f%c%atcel(i)%idx)%x))
             else
                inrmt = (dist < f%elk%rmt(f%c%atcel(i)%is))
             end if
             if (inrmt) then
                if (wpts(f%c%atcel(i)%idx) >= npts) cycle out
                wpts(f%c%atcel(i)%idx) = wpts(f%c%atcel(i)%idx) + 1
                randn(:,wpts(f%c%atcel(i)%idx),f%c%atcel(i)%idx) = f%c%x2c(x)
                cycle out
             end if
          end do
          if (wpts(f%c%nneq+1) >= npts) cycle out
          wpts(f%c%nneq+1) = wpts(f%c%nneq+1) + 1
          randn(:,wpts(f%c%nneq+1),f%c%nneq+1) = f%c%x2c(x)
       end do out

       write (uout,'("* Benchmark of muffin / interstitial grd ")')
       write (uout,'("* Number of points per zone : ",A)') string(npts)
       do i = 1, f%c%nneq+1
          call system_clock(count=c1,count_rate=rate)
          do j = 1, npts
             call f%grd(randn(:,j,i),request,res)
          end do
          call system_clock(count=c2)

          if (i <= f%c%nneq) then
             write (uout,'("* Atom : ",A)') string(i)
          else
             write (uout,'("* Interstitial ")')
          end if
          write (uout,'("* Total wall time : ",A)') trim(string(real(c2-c1,8) / rate,'f',12,6)) // " s"
          write (uout,'("* Avg. wall time per call : ",A)') &
             trim(string(real(c2-c1,8) / rate / real(npts,8) * 1d6,'f',12,4)) // " us"
       end do
       write (uout,*)
       deallocate(randn)

    else
       allocate(randn(3,npts,1))

       call random_number(randn)
       do i = 1, npts
          randn(1:3,i,1) = f%c%x2c(randn(1:3,i,1))
       end do

       ! grd
       write (uout,'("  Benchmark of the grd call ")')
       write (uout,'("  Number of points : ",A)') string(npts)
       call system_clock(count=c1,count_rate=rate)
       do i = 1, npts
          call f%grd(randn(:,i,1),request,res)
       end do
       call system_clock(count=c2)

       write (uout,'("  Total wall time : ",A)') trim(string(real(c2-c1,8) / rate,'f',12,6)) // " s"
       write (uout,'("  Avg. wall time per call : ",A)') &
          trim(string(real(c2-c1,8) / rate / real(npts,8) * 1d6,'f',12,4)) // " us"
       write (uout,*)

       deallocate(randn)

    end if
    deallocate(wpts)

  end subroutine benchmark

  !> Do a Newton-Raphson search at point r (Cartesian). A CP is found
  !> when the gradient is less than gfnormeps. ier is the exit code: 0
  !> (success), 1 (singular Hessian or inverse fail), and 2 (too many iterations).
  module subroutine newton(f,r,gfnormeps,ier)
    use tools_math, only: matinvsym
    use types, only: scalar_value, field_evaluation_avail
    class(field), intent(inout) :: f
    real*8, dimension(3), intent(inout) :: r
    integer, intent(out) :: ier
    real*8, intent(in) :: gfnormeps

    integer :: it
    real*8 :: wx(3)
    type(scalar_value) :: res
    type(field_evaluation_avail) :: request

    integer, parameter :: maxit = 200

    call request%field_nder2()
    do it = 1, maxit
       ! evaluate and stop criterion
       call f%grd(r,request,res)
       wx = f%c%c2x(r)
       ! write (*,'("xx ",I4," ",3(F14.6," "),1p,3(E14.6," "))') it, wx, res%gfmod

       if (.not.res%valid) then
          ier = 1
          return
       elseif (res%gfmod < gfnormeps) then
          ier = 0
          return
       end if

       ! invert the Hessian
       call matinvsym(res%hf,3,ier)
       if (ier /= 0) return

       ! advance
       r = r - matmul(res%hf,res%gf)
    end do

    ! too many iterations
    ier = 2

  end subroutine newton

  !> Try to add the candidate CP x0 to the CP list. This routine
  !> checks if it is already known, and calculates all the relevant
  !> information: multiplicity, type, shell, assoc. nucleus, etc.
  !> Also, updates the complete CP list. Input x0 in Cartesian. If
  !> itype is present, assign itype as the type of critical bond
  !> (-3,-1,1,3). If typeok is present, only accept a CP type if the
  !> corresponding element in typeok is true.
  module subroutine addcp(f,x0,cpeps,nuceps,nucepsh,gfnormeps,itype,typeok)
    use arithmetic, only: eval
    use tools_io, only: ferror, string
    use types, only: scalar_value, realloc
    use global, only: rbetadef
    use types, only: realloc, field_evaluation_avail
    use param, only: icrd_crys
    class(field), intent(inout) :: f
    real*8, intent(in) :: x0(3) !< Position of the CP, in Cartesian coordinates
    real*8, intent(in) :: cpeps !< Discard CPs closer than cpeps from other CPs
    real*8, intent(in) :: nuceps !< Discard CPs closer than nuceps from nuclei
    real*8, intent(in) :: nucepsh !< Discard CPs closer than nucepsh from hydrogen
    real*8, intent(in) :: gfnormeps !< Discard CPs with gradient norm higher than this value
    integer, intent(in), optional :: itype !< Force a CP type (useful in grids)
    logical, intent(in), optional :: typeok(4) !< Filter out by CP type

    real*8 :: xc(3), x1(3)
    integer :: nid
    real*8 :: dist
    integer :: n, i, num, idx
    real*8, allocatable  :: sympos(:,:)
    integer, allocatable :: symrotm(:), symcenv(:)
    integer :: lnuc, lshell
    type(scalar_value) :: res
    type(field_evaluation_avail) :: request

    ! Transform to cryst. and main cell
    xc = f%c%c2x(x0)
    xc = xc - floor(xc)

    ! If the scalar field has shells, then determine associated nucleus (lnuc) and shell (lshell).
    ! valence / core associated shell
    lnuc = 0
    lshell = 0

    ! If it's a molecule and the CP is in the border, return
    if (f%c%ismolecule) then
       if (xc(1) < f%c%molborder(1) .or. xc(1) > (1d0-f%c%molborder(1)) .or.&
          xc(2) < f%c%molborder(2) .or. xc(2) > (1d0-f%c%molborder(2)) .or.&
          xc(3) < f%c%molborder(3) .or. xc(3) > (1d0-f%c%molborder(3))) goto 999
    endif

    ! distance to other CPs
    call f%nearest_cp(xc,nid,dist)
    if (nid > f%c%ncel .and. dist < cpeps) then
       goto 999
    end if

    ! distance to atoms
    nid = f%c%identify_atom(xc,icrd_crys,dist=dist,distmax=max(nuceps,nucepsh))
    if (nid > 0) then
       if (f%c%spc(f%c%atcel(nid)%is)%z == 1) then
          if (dist < nucepsh) goto 999
       else
          if (dist < nuceps) goto 999
       end if
    end if

    ! density info
    ! verify that the gradient norm is higher than the eps
    ! apply type filter
    call request%field_nder2()
    x1 = f%c%x2c(xc)
    call f%grd(x1,request,res)
    if (.not.res%valid) goto 999
    if (res%gfmod >= gfnormeps) goto 999
    if (present(typeok)) then
       idx = (res%s+5)/2
       if (idx >= 1 .and. idx <= 4) then
          if (.not.typeok(idx)) goto 999
       end if
    end if

    ! reallocate if more slots are needed for the new cp
    if (f%ncp >= size(f%cp)) then
       call realloc(f%cp,2*f%ncp)
    end if

    ! Write critical point in the list
    f%ncp = f%ncp + 1
    n = f%ncp
    f%cp(n)%x = xc
    f%cp(n)%r = x1

    ! Density info
    f%cp(n)%s = res

    ! Symmetry info
    f%cp(n)%pg = f%c%sitesymm(f%cp(n)%x,cpeps)
    f%cp(n)%idx = n
    f%cp(n)%ir = 1
    f%cp(n)%ic = 1
    f%cp(n)%lvec = 0

    ! Type of critical point
    if (.not.present(itype)) then
       f%cp(n)%isdeg = (f%cp(n)%s%r /= 3)
       f%cp(n)%typ = f%cp(n)%s%s
       f%cp(n)%typind = (f%cp(n)%s%s+3)/2
       f%cp(n)%isnuc = .false.
       f%cp(n)%isnnm = (f%cp(n)%s%s == f%typnuc)
    else
       f%cp(n)%s%r = 3
       f%cp(n)%s%s = itype
       f%cp(n)%isdeg = .false.
       f%cp(n)%typ = itype
       f%cp(n)%typind = (itype+3)/2
       f%cp(n)%isnuc = .false.
       f%cp(n)%isnnm = (itype == f%typnuc)
    end if

    ! discard degenerate critical points
    if (f%cp(n)%isdeg) then
       f%ncp = f%ncp - 1
       goto 999
    end if

    ! Wait until reconstruction to calculate graph properties
    if (allocated(f%cpgp)) deallocate(f%cpgp)
    f%cp(n)%brdist = 0d0
    f%cp(n)%brpathlen = 0d0
    f%cp(n)%brang = 0d0
    f%cp(n)%ipath = 0
    f%cp(n)%rbeta = Rbetadef
    f%cp(n)%brvec = 0d0

    ! Name
    num = count(f%cp(1:n)%typ == f%cp(n)%s%s)
    f%cp(n)%name = smallnamecrit(f%cp(n)%typind) // string(num)

    ! Add positions to the complete CP list
    call f%c%symeqv(f%cp(n)%x,f%cp(n)%mult,sympos,symrotm,symcenv,cpeps)
    do i = 1, f%cp(n)%mult
       f%ncpcel = f%ncpcel + 1
       if (f%ncpcel >= size(f%cpcel)) then
          call realloc(f%cpcel,2*f%ncpcel)
       end if

       f%cpcel(f%ncpcel) = f%cp(n)
       f%cpcel(f%ncpcel)%x = sympos(:,i)
       f%cpcel(f%ncpcel)%r = f%c%x2c(f%cpcel(f%ncpcel)%x)
       f%cpcel(f%ncpcel)%idx = n
       f%cpcel(f%ncpcel)%ir = symrotm(i)
       f%cpcel(f%ncpcel)%ic = symcenv(i)
       f%cpcel(f%ncpcel)%lvec = nint(f%cpcel(f%ncpcel)%x - &
          (matmul(f%c%rotm(1:3,1:3,symrotm(i)),f%cp(n)%x) + &
          f%c%rotm(1:3,4,symrotm(i)) + f%c%cen(:,symcenv(i))))
    end do
    deallocate(sympos,symrotm,symcenv)
999 continue

  end subroutine addcp

  !> Whether critical point cp of field f (from f%cp or f%cpcel) is a
  !> bond critical point: a non-nuclear CP of the type AUTO traces the
  !> bond paths from, with the sign of the nuclear signature (3,-1)
  !> for the default typnuc = -3.
  module function isbcp(f,cp)
    class(field), intent(in) :: f
    type(cp_type), intent(in) :: cp
    logical :: isbcp

    isbcp = (cp%typ == sign(1,f%typnuc) .and. .not.cp%isnuc)

  end function isbcp

  ! Sort the non-equivalent cp list
  module subroutine sortcps(f,cpeps)
    use tools, only: mergesort
    use types, only: cp_type
    class(field), intent(inout) :: f
    real*8, intent(in) :: cpeps !< Discard CPs closer than cpeps from other CPs

    integer :: i, j, mi
    real*8, allocatable :: sympos(:,:)
    integer, allocatable :: symrotm(:), symcenv(:), iaux(:)
    real*8, allocatable :: raux(:)
    integer, allocatable :: iperm(:)

    if (f%fcp_deferred) then
       call f%init_cplist_deferred()
       f%fcp_deferred = .false.
    end if

    ! the bond paths are indexed by the nneq CP list
    if (allocated(f%cpgp)) deallocate(f%cpgp)

    ! Sort the nneq CP list: first by type then by density, the atoms at the top
    allocate(iperm(f%ncp),raux(f%ncp),iaux(f%ncp))
    do i = 1, f%ncp
       raux(i) = -f%cp(i)%s%f
       iaux(i) = f%cp(i)%typind
       iperm(i) = i
    end do
    call mergesort(raux,iperm,f%c%nneq+1,f%ncp)
    call mergesort(iaux,iperm,f%c%nneq+1,f%ncp)
    f%cp = f%cp(iperm)

    ! Rename the non-nuclear CPs in the new order
    call rename_cps(f)

    ! Rewrite the complete CP list: the nuclei first, as the cell
    ! atoms (cpcel(j) is atcel(j)), then the images of the other CPs
    call cpcel_nuclei(f)
    f%ncpcel = f%c%ncel
    do i = f%c%nneq+1, f%ncp
       call f%c%symeqv(f%cp(i)%x,mi,sympos,symrotm,symcenv,cpeps)
       do j = 1, mi
          f%ncpcel = f%ncpcel + 1
          f%cpcel(f%ncpcel) = f%cp(i)
          f%cpcel(f%ncpcel)%x = sympos(:,j)
          f%cpcel(f%ncpcel)%r = f%c%x2c(f%cpcel(f%ncpcel)%x)
          f%cpcel(f%ncpcel)%idx = i
          f%cpcel(f%ncpcel)%ir = symrotm(j)
          f%cpcel(f%ncpcel)%ic = symcenv(j)
          f%cpcel(f%ncpcel)%lvec = nint(f%cpcel(f%ncpcel)%x - &
             (matmul(f%c%rotm(1:3,1:3,symrotm(j)),f%cp(i)%x) + &
             f%c%rotm(1:3,4,symrotm(j)) + f%c%cen(:,symcenv(j))))
       end do
    end do

  end subroutine sortcps

  !> Delete the symmetry-unique non-nuclear critical points i of field
  !> f with del(i) = .true. (nuclei are never deleted), and their
  !> copies in the complete list. The order of the remaining CPs is
  !> kept and they are renamed. The bond graph (the ends of the
  !> paths, which index the lists, and the paths themselves) is
  !> dropped: rebuild it with autocritic_graph.
  module subroutine delete_cps(f,del)
    class(field), intent(inout) :: f
    logical, intent(in) :: del(:)

    integer :: i, n, k
    integer, allocatable :: inew(:)

    if (allocated(f%cpgp)) deallocate(f%cpgp)

    ! the symmetry-unique list, and the new index of each old CP
    allocate(inew(f%ncp))
    inew = 0
    n = f%c%nneq
    do i = 1, f%c%nneq
       inew(i) = i
    end do
    do i = f%c%nneq+1, f%ncp
       if (i <= size(del)) then
          if (del(i)) cycle
       end if
       n = n + 1
       inew(i) = n
       f%cp(n) = f%cp(i)
    end do
    f%ncp = n

    ! the complete list
    k = f%c%ncel
    do i = f%c%ncel+1, f%ncpcel
       if (inew(f%cpcel(i)%idx) == 0) cycle
       k = k + 1
       f%cpcel(k) = f%cpcel(i)
       f%cpcel(k)%idx = inew(f%cpcel(i)%idx)
    end do
    f%ncpcel = k

    ! names, and no graph
    call rename_cps(f)
    do i = 1, f%ncp
       call nograph(f%cp(i))
    end do
    do i = 1, f%ncpcel
       f%cpcel(i)%name = f%cp(f%cpcel(i)%idx)%name
       call nograph(f%cpcel(i))
    end do

  contains
    subroutine nograph(cp)
      type(cp_type), intent(inout) :: cp
      cp%ipath = 0
      cp%ilvec = 0
      cp%brdist = 0d0
      cp%brpathlen = 0d0
      cp%brang = 0d0
    end subroutine nograph
  end subroutine delete_cps

  !> Generalized gradient tracing routine. The gp integration starts
  !> at xpoint (Cartesian). iup = 1 if the gp is traced up the
  !> density, -1 if down. nstep = number of steps (output) in the
  !> gradient path. ier = 0 (correct), 1 (short step), 2 (too many
  !> iterations), 3 (outside molcell in molecules). up2beta = .true.,
  !> stop when reaching a beta-sphere. plen, length of the gradient
  !> path. If path is present, return the gradient path. If prune is
  !> present, prune the gradient path to have point-to-point distances
  !> equal to prune. prune also sets the maximum step size. If pathini is
  !> present, initialize the output path with this point (Cartesian).
  !> On output, xpoint is the end of the path (Cartesian). The path
  !> ends (ier = 0) when it enters the capture sphere of a known CP of
  !> the right type (maxima going up, minima going down), when the
  !> gradient vanishes, or at an attractor not in the CP list, which
  !> is located with Newton steps when the path gets close to it.
  module subroutine gradient(fid,xpoint,iup,nstep,ier,up2beta,plen,path,prune,pathini)
    use global, only: nav_step, nav_gradeps, rbetadef
    use types, only: scalar_value, gpathp, realloc, field_evaluation_avail
    use param, only: icrd_crys, vsmall
    class(field), intent(inout) :: fid
    real*8, dimension(3), intent(inout) :: xpoint
    integer, intent(in) :: iup
    integer, intent(out) :: nstep
    integer, intent(out) :: ier
    logical, intent(in) :: up2beta
    real*8, intent(out) :: plen
    type(gpathp), intent(inout), allocatable, optional :: path(:)
    real*8, intent(in), optional :: prune
    real*8, intent(in), optional :: pathini(3)

    real*8, parameter :: minstep = 1d-12
    integer, parameter :: mhist = 5
    integer, parameter :: mstep0 = 10000
    real*8, parameter :: hfirst = 0.01d0

    integer :: mstep
    integer :: npath, nhist, idcp
    real*8 :: h0, hini, hdid, prune0, rcap, rsnap, rnucmax, dd, rate
    real*8 :: scalhist(mhist), hd0(3), hd1(3)
    real*8 :: xlast(3), xlast2(3), glast(3), xcrys(3), xcaux(3)
    real*8 :: xcp(3), xcpr(3)
    logical :: ok, incstep, hess
    type(scalar_value) :: res, resaux
    type(field_evaluation_avail) :: req1, req2
    type(cp_lookup) :: lk

    ! initialization
    call req1%field_nder1()
    call req2%field_nder2()
    ier = 0
    hini = abs(NAV_step) * iup
    h0 = hfirst * iup
    scalhist = 1d0
    nhist = 0
    xlast2 = xpoint
    xlast = xpoint
    glast = 0d0
    npath = 0
    plen = 0d0
    prune0 = -1d0
    if (present(prune)) then
       prune0 = prune
       hini = min(abs(hini),1.1d0*prune0) * iup
    end if
    rcap = min(Rbetadef,0.5d0*abs(hini))
    incstep = .false.
    mstep = nint(mstep0 * 0.1d0 / abs(hini))

    ! the Hessian is only needed at the step points stored in the path
    hess = present(path) .and. prune0 < 0d0

    ! block lookup of the non-nuclear CPs that can end the path, and
    ! the distance within which an attractor found with Newton steps
    ! is identified with a known CP
    call cp_lookup_build(fid,iup,up2beta,rcap,lk)
    rsnap = rcap
    if (lk%n > 0) rsnap = min(rcap,lk%rmax)

    ! the largest capture radius of the nuclei that can end the path:
    ! a point farther than this from every nucleus is in none
    rnucmax = 0d0
    if (fid%typnuc==-3 .and. iup==1 .or. fid%typnuc==3 .and. iup==-1) then
       rnucmax = rcap
       if (up2beta) rnucmax = max(rnucmax,maxval(fid%cp(1:fid%c%nneq)%rbeta))
    end if

    if (present(path)) then
       if (allocated(path)) deallocate(path)
       allocate(path(100))
    end if
    if (present(pathini)) then
       if (present(path)) then
          call fid%grd(pathini,req2,resaux)
          call addtopath(0,pathini,fid%c%c2x(pathini),resaux)
       end if
       plen = norm2(xpoint - pathini)
    end if

    ! properties at point
    if (present(path)) then
       call fid%grd(xpoint,req2,res)
       call addtopath(1,xpoint,fid%c%c2x(xpoint),res)
    else
       call fid%grd(xpoint,req1,res)
    end if

    do nstep = 1, mstep
       ! xpoint is in Cartesian coordinates, and res contains the
       ! evaluation at this point
       xcrys = fid%c%c2x(xpoint)

       ! is it in the capture sphere of a known CP?
       call known_cp(xpoint,xcrys,up2beta,rcap,idcp,xcp,xcpr)
       if (idcp /= 0) then
          ! Found a CP as the last point in the path
          incstep = .true.
          plen = plen + norm2(xpoint - xcp)
          xpoint = xcp
          ier = 0
          if (present(path)) then
             call fid%grd(xcp,req2,resaux)
             call addtopath(nstep+1,xcp,xcpr,resaux)
          end if
          goto 999
       end if

       ! is it outside the molcell?
       if (fid%c%ismolecule .and. iup==-1) then
          if (any(xcrys < fid%c%molborder) .or. any(xcrys > (1d0-fid%c%molborder))) then
             ! The gradient path exited the molecular cell
             ier = 3
             goto 999
          end if
       endif

       ! Is it a new CP?
       if (res%gfmod < NAV_gradeps) then
          ! Found a CP that was not on the list
          ier = 0
          if (present(path)) then
             if (norm2(path(npath)%r - xpoint) > 1d-10) then
                call fid%grd(xpoint,req2,resaux)
                call addtopath(nstep,xpoint,xcrys,resaux)
             end if
          end if
          goto 999
       end if

       ! Close to an attractor that is not on the list? The distance
       ! to it is estimated from the decrease of the gradient norm in
       ! the last step. If it is within the next step, try to land on
       ! it with Newton steps.
       if (nstep > 1) then
          dd = norm2(xpoint - xlast)
          rate = (norm2(glast) - res%gfmod) / max(dd,vsmall)
          if (rate > 0d0 .and. res%gfmod < rate * abs(h0)) then
             call newton_attractor(fid,xpoint,iup,min(1.5d0*abs(h0),abs(hini)),xcaux,resaux,ok)
             if (ok) then
                ! if the attractor is a known CP, use its position
                call known_cp(xcaux,fid%c%c2x(xcaux),.false.,rsnap,idcp,xcp,xcpr)
                if (idcp /= 0) then
                   xcaux = xcp
                   call fid%grd(xcaux,req2,resaux)
                end if
                incstep = .true.
                plen = plen + norm2(xcaux - xpoint)
                xpoint = xcaux
                ier = 0
                if (present(path)) &
                   call addtopath(nstep+1,xcaux,fid%c%c2x(xcaux),resaux)
                goto 999
             end if
          end if
       end if

       ! take step
       xlast2 = xlast
       xlast = xpoint
       glast = res%gf
       ok = adaptive_stepper(fid,xpoint,h0,hini,res,hess,hdid)

       ! is it outside the molcell?
       if (.not.res%valid) then
          ! The gradient path exited due to invalid evaluation
          ier = 3
          goto 999
       endif

       ! add to the trajectory angle history, terminate the gradient if the
       ! trajectory bounces around mhist times
       nhist = mod(nhist,mhist) + 1
       scalhist(nhist) = dot_product(xlast-xlast2,xpoint-xlast)
       ok = ok .and. .not.(all(scalhist < 0d0))

       if (.not.ok .or. abs(h0) < minstep) then
          ! The step is too small and the gradient path is bouncing around
          xpoint = xlast
          ier = 1
          goto 999
       end if

       ! save to the gradient path
       plen = plen + norm2(xpoint - xlast)
       if (present(path)) call addsteptopath(nstep+1)
    end do

    nstep = mstep
    ier = 2

999 continue
    if (incstep) nstep = nstep + 1
    if (present(path)) call realloc(path,npath)

  contains
    subroutine addtopath(istep,cart,crys,res)
      integer, intent(in) :: istep
      real*8, intent(in) :: cart(3),crys(3)
      type(scalar_value), intent(in) :: res

      npath = npath + 1
      if (npath > size(path,1)) call realloc(path,2*npath)
      path(npath)%i = istep
      path(npath)%x = crys
      path(npath)%r = cart
      path(npath)%f = res%f
      path(npath)%gf = res%gf
      path(npath)%hf = res%hf
    end subroutine addtopath

    !> Find the known CP of the right type (nuclei and lookup) closest
    !> to point xc (Cartesian; xx, crystallographic) whose capture
    !> sphere contains it. The capture radius is the beta-sphere if
    !> beta, rc otherwise. If found, return its index (id /= 0; for
    !> nuclei, in the atom list) and position (Cartesian, xk;
    !> crystallographic, xkr).
    subroutine known_cp(xc,xx,beta,rc,id,xk,xkr)
      real*8, intent(in) :: xc(3), xx(3)
      logical, intent(in) :: beta
      real*8, intent(in) :: rc
      integer, intent(out) :: id
      real*8, intent(out) :: xk(3), xkr(3)

      integer :: idnuc, lvec(3)
      real*8 :: dnuc, rnuc, dist

      id = 0
      dist = huge(1d0)
      xk = 0d0
      xkr = 0d0
      if (fid%typnuc==-3 .and. iup==1 .or. fid%typnuc==3 .and. iup==-1) then
         ! the nearest nucleus, if it is close enough to capture the point
         call fid%c%nearest_atom(xx,icrd_crys,idnuc,dnuc,distmax=rnucmax,lvec=lvec)
         if (idnuc > 0) then
            rnuc = rc
            if (beta) rnuc = fid%cp(fid%c%atcel(idnuc)%idx)%rbeta
            if (dnuc <= rnuc) then
               id = idnuc
               dist = dnuc
               xkr = fid%c%atcel(idnuc)%x + lvec
               xk = fid%c%x2c(xkr)
            end if
         end if
      end if
      call cp_lookup_nearest(fid,lk,xc,beta,rc,id,dist,xk,xkr)

    end subroutine known_cp

    !> Add the step from xlast to xpoint to the path. If pruning,
    !> the points are placed along a cubic Hermite interpolant of
    !> the step, at distance prune0 from the previous point.
    subroutine addsteptopath(istep)
      integer, intent(in) :: istep

      integer :: k
      real*8 :: ta, tb, tm, xp(3)

      if (prune0 < 0d0) then
         call addtopath(istep,xpoint,fid%c%c2x(xpoint),res)
         return
      end if

      ! end tangents of the step for the Hermite interpolant
      hd0 = hdid * glast / (norm2(glast) + vsmall)
      hd1 = hdid * res%gf / (res%gfmod + vsmall)
      ta = 0d0
      do while (norm2(xpoint - path(npath)%r) > prune0)
         ! bisect the parameter where the step crosses the sphere of
         ! radius prune0 around the last point in the path
         tb = 1d0
         do k = 1, 50
            tm = 0.5d0 * (ta + tb)
            if (norm2(hermite(tm) - path(npath)%r) > prune0) then
               tb = tm
            else
               ta = tm
            end if
         end do
         xp = hermite(tb)
         call fid%grd(xp,req2,resaux)
         call addtopath(istep,xp,fid%c%c2x(xp),resaux)
         ta = tb
      end do

    end subroutine addsteptopath

    !> Cubic Hermite interpolant of the last step, t in [0,1].
    function hermite(t) result(x)
      real*8, intent(in) :: t
      real*8 :: x(3)

      x = (2d0*t**3 - 3d0*t**2 + 1d0) * xlast + (t**3 - 2d0*t**2 + t) * hd0 +&
         (-2d0*t**3 + 3d0*t**2) * xpoint + (t**3 - t**2) * hd1

    end function hermite
  end subroutine gradient

  !> Seconds per point of evaluating request on this field with the
  !> current OpenMP parallelism. The value is the one measured before
  !> for this request, if the data of the field (cuid) are still those
  !> of the measurement. Otherwise, if measure, the evaluation is
  !> timed on random points of a representative domain -- the cell for
  !> a crystal, the box around the atoms plus a margin for a molecule;
  !> not any particular region -- in batches of growing size until the
  !> timing is meaningful, with the same OpenMP parallelism as a
  !> sampling loop, and kept as thread-seconds per point, so a later
  !> thread count scales it. A field without a cuid is measured but
  !> not remembered. Returns a negative value if no cost is known.
  module function cost_per_point(f,request,measure) result(secs)
    use types, only: fieldeval_category_f
    use param, only: bohrtoa
    !$ use omp_lib, only: omp_get_max_threads
    class(field), intent(inout) :: f
    type(field_evaluation_avail), intent(in) :: request
    logical, intent(in) :: measure
    real*8 :: secs

    integer :: key, i, nb, ntot, nthr
    integer*8 :: c0, c1, crate
    real*8 :: x0(3), x1(3), xmat(3,3), xp(3), t, rdum
    real*8, allocatable :: xr(:,:)
    logical :: periodic, fonly
    type(scalar_value) :: res
    type(field_cost_entry) :: e

    real*8, parameter :: timetarget = 0.1d0 ! benchmark until a batch takes this long
    integer, parameter :: nbatch0 = 32 ! initial batch size (a slow field stops after one batch)
    integer, parameter :: nptsmax = 65536 ! total benchmark points cap (fast fields)
    real*8, parameter :: molbuffer = 5d0 ! margin around the atoms of a molecule (angstrom; as the GUI's default region)

    secs = -1d0
    if (.not.f%isinit) return
    nthr = 1
    !$ nthr = omp_get_max_threads()

    ! the measurements in hand, if they are for these data
    if (f%cost%cuid /= f%cuid) f%cost = field_cost(cuid=f%cuid)
    key = cost_key(request)
    if (allocated(f%cost%e)) then
       do i = 1, size(f%cost%e)
          if (f%cost%e(i)%key == key) then
             secs = f%cost%e(i)%tsec / real(nthr,8)
             return
          end if
       end do
    end if
    if (.not.measure) return

    ! the sampling domain: x0 + xmat * (0..1)^3
    if (.not.associated(f%c)) return
    if (f%c%ncel == 0) return
    periodic = .not.f%c%ismolecule
    if (periodic) then
       x0 = 0d0
       xmat = f%c%m_x2c
    else
       x0 = f%c%atcel(1)%r
       x1 = x0
       do i = 2, f%c%ncel
          x0 = min(x0,f%c%atcel(i)%r)
          x1 = max(x1,f%c%atcel(i)%r)
       end do
       x0 = x0 - molbuffer / bohrtoa
       x1 = x1 + molbuffer / bohrtoa
       xmat = 0d0
       do i = 1, 3
          xmat(i,i) = x1(i) - x0(i)
       end do
    end if

    ! batches of growing size: a slow field stops after the first one, a
    ! fast one grows until the timing is meaningful. The rate comes from
    ! the last batch alone, so the earlier ones (dominated by OpenMP
    ! startup) only calibrate the batch size. The plain field is
    ! evaluated as the sampling loops do (grd0)
    fonly = (key == ibset(0,fieldeval_category_f-1))
    ntot = 0
    nb = nbatch0
    do while (.true.)
       allocate(xr(3,nb))
       call random_number(xr)
       call system_clock(c0,crate)
       !$omp parallel do private(xp,res,rdum) schedule(static)
       do i = 1, nb
          xp = x0 + matmul(xmat,xr(:,i))
          if (fonly) then
             rdum = f%grd0(xp,periodic=periodic)
          else
             call f%grd(xp,request,res,periodic=periodic)
          end if
       end do
       !$omp end parallel do
       call system_clock(c1)
       t = real(c1 - c0,8) / real(crate,8)
       ntot = ntot + nb
       deallocate(xr)
       if (t >= timetarget .or. ntot >= nptsmax) exit
       nb = min(4 * nb,nptsmax - ntot)
    end do
    secs = max(t,epsilon(1d0)) / real(nb,8)

    ! keep it, if the data can be told apart from other data
    if (f%cuid == 0) return
    e%key = key
    e%tsec = secs * real(nthr,8)
    if (allocated(f%cost%e)) then
       f%cost%e = [f%cost%e, e]
    else
       f%cost%e = [e]
    end if

  end function cost_per_point

  !xx! private procedures

  !> Fill the spin-resolved properties of res (density, gradient
  !> norm, Laplacian, kinetic energy density, up to nder) from the
  !> all-electron (x) and valence (v) arrays, whose last index is 1
  !> for the total, 2 for spin up and 3 for spin down, and mark the
  !> spin category as available.
  subroutine set_spin_props(res,nder,rhox,gradx,hx,gkinx,rhov,gradv,hv)
    use types, only: scalar_value, fieldeval_category_spin
    type(scalar_value), intent(inout) :: res
    integer, intent(in) :: nder
    real*8, intent(in) :: rhox(3), gradx(3,3), hx(3,3,3), gkinx(3), rhov(3), gradv(3,3), hv(3,3,3)

    integer :: j

    res%fspin = rhox(2:3)
    res%fspinval = rhov(2:3)
    res%ev%avail(fieldeval_category_spin) = .true.
    if (nder > 0) then
       do j = 1, 2
          res%gfmodspin(j) = norm2(gradx(:,1+j))
          res%gfmodspinval(j) = norm2(gradv(:,1+j))
       end do
       res%gkinspin = gkinx(2:3)
       if (nder > 1) then
          do j = 1, 2
             res%lapspin(j) = hx(1,1,1+j) + hx(2,2,1+j) + hx(3,3,1+j)
             res%lapspinval(j) = hv(1,1,1+j) + hv(2,2,1+j) + hv(3,3,1+j)
          end do
       end if
    end if

  end subroutine set_spin_props

  !> The categories of a request packed into an integer (the key of
  !> the cost entries; the MO range is not part of it, its cost does
  !> not depend on which orbital).
  function cost_key(request) result(key)
    use types, only: fieldeval_category_NUM
    type(field_evaluation_avail), intent(in) :: request
    integer :: key

    integer :: i

    key = 0
    do i = 1, fieldeval_category_NUM
       if (request%avail(i)) key = ibset(key,i-1)
    end do

  end function cost_key

  !> Fill the nuclear block of the complete CP list of field f:
  !> cpcel(j) is cell atom j (same order and symmetry operation), with
  !> the properties of its symmetry-unique nucleus (the convention
  !> every user of the list relies on). The position is the image of
  !> the symmetry-unique nucleus by that operation, which may differ
  !> from atcel(j)%x in the last digits if the input coordinates were
  !> rounded.
  subroutine cpcel_nuclei(f)
    class(field), intent(inout) :: f

    integer :: j

    do j = 1, f%c%ncel
       f%cpcel(j) = f%cp(f%c%atcel(j)%idx)
       f%cpcel(j)%idx = f%c%atcel(j)%idx
       f%cpcel(j)%ir = f%c%atcel(j)%ir
       f%cpcel(j)%ic = f%c%atcel(j)%ic
       f%cpcel(j)%lvec = f%c%atcel(j)%lvec
       f%cpcel(j)%x = matmul(f%c%rotm(1:3,1:3,f%cpcel(j)%ir),f%cp(f%cpcel(j)%idx)%x) + &
          f%c%rotm(:,4,f%cpcel(j)%ir) + f%c%cen(:,f%cpcel(j)%ic) + f%cpcel(j)%lvec
       f%cpcel(j)%r = f%c%x2c(f%cpcel(j)%x)
    end do

  end subroutine cpcel_nuclei

  !> Name the symmetry-unique non-nuclear CPs of field f in list order:
  !> type letter and their number among the CPs of that type (as
  !> addcp), and set their idx.
  subroutine rename_cps(f)
    use tools_io, only: string
    class(field), intent(inout) :: f

    integer :: i

    do i = f%c%nneq+1, f%ncp
       f%cp(i)%idx = i
       f%cp(i)%name = smallnamecrit(f%cp(i)%typind) // string(count(f%cp(1:i)%typ == f%cp(i)%typ))
    end do

  end subroutine rename_cps


  !> Take an adaptive step of a gradient path from xpoint
  !> (Cartesian). On input, res is the evaluation at xpoint and h0 the
  !> trial step length (positive up, negative down), and maxstep is
  !> the maximum step length. On output, if the step was successful
  !> (adaptive_stepper = .true.), xpoint is the new point, res the
  !> evaluation there (with the Hessian if hess), hdid the step
  !> taken, and h0 the proposed next step. The embedded steppers
  !> control the error transverse to the path (the error along the
  !> path does not change its shape) and reject the steps in which
  !> the direction reverses (overshooting a CP).
  function adaptive_stepper(fid,xpoint,h0,maxstep,res,hess,hdid)
    use global, only: nav_stepper, nav_stepper_heun, nav_stepper_rkck, nav_stepper_dp,&
       nav_stepper_euler, nav_maxerr, nav_gradeps
    use types, only: scalar_value, field_evaluation_avail
    use param, only: vsmall
    logical :: adaptive_stepper
    type(field), intent(inout) :: fid
    real*8, intent(inout) :: xpoint(3)
    real*8, intent(inout) :: h0
    real*8, intent(in) :: maxstep
    type(scalar_value), intent(inout) :: res
    logical, intent(in) :: hess
    real*8, intent(out) :: hdid

    real*8 :: grdt0(3), grdt(3), xtemp(3), xerrv(3), u(3)
    real*8 :: escalar, nerr, fac, pexp
    logical :: rejected, accept
    type(scalar_value) :: resn
    type(field_evaluation_avail) :: req1, reqf

    real*8, parameter :: hmin = 1d-12 ! smallest step length
    real*8, parameter :: safety = 0.9d0 ! safety factor in the step length control
    real*8, parameter :: facmin = 0.2d0 ! smallest step length reduction factor
    real*8, parameter :: facmax = 5d0 ! largest step length increase factor

    ! the intermediate stages need only the gradient
    call req1%field_nder1()
    if (hess) then
       call reqf%field_nder2()
    else
       call reqf%field_nder1()
    end if

    ! exponent in the step length control, 1/(p+1), with p the order
    ! of the lower-order solution in the embedded pair
    if (NAV_stepper == NAV_stepper_rkck .or. NAV_stepper == NAV_stepper_dp) then
       pexp = 1d0 / 5d0
    else
       pexp = 1d0 / 3d0
    end if

    adaptive_stepper = .false.
    hdid = 0d0
    grdt0 = res%gf / (res%gfmod + VSMALL)
    rejected = .false.
    do while (.true.)
       ! trial step, always from the direction at xpoint
       if (NAV_stepper == NAV_stepper_euler) then
          xtemp = xpoint + h0 * grdt0
          call fid%grd(xtemp,reqf,resn)
       else if (NAV_stepper == NAV_stepper_heun) then
          call stepper_heun(fid,xpoint,grdt0,h0,xtemp,req1)
          call fid%grd(xtemp,reqf,resn)
       else if (NAV_stepper == NAV_stepper_rkck) then
          call stepper_rkck(fid,xpoint,grdt0,h0,xtemp,xerrv,req1)
          call fid%grd(xtemp,reqf,resn)
       else if (NAV_stepper == NAV_stepper_dp) then
          call stepper_dp(fid,xpoint,grdt0,h0,xtemp,xerrv,resn,req1,reqf)
       else
          call stepper_bs(fid,xpoint,grdt0,h0,xtemp,xerrv,resn,req1,reqf)
       end if

       ! an invalid evaluation ends the path in the caller
       if (.not.resn%valid) then
          xpoint = xtemp
          res = resn
          hdid = h0
          adaptive_stepper = .true.
          return
       end if

       ! cosine of the angle between the directions at both ends
       grdt = resn%gf / (resn%gfmod + VSMALL)
       escalar = dot_product(grdt0,grdt)

       if (NAV_stepper == NAV_stepper_euler .or. NAV_stepper == NAV_stepper_heun) then
          ! poor man's adaptive step size: reject if the directions
          ! differ in more than 90 degrees or the step is much shorter
          ! than h0 (Heun, directions cancel across a CP), unless the
          ! new point is a CP; if the angle is favorable, take longer
          ! steps
          accept = (escalar >= 0d0 .and. norm2(xtemp - xpoint) >= 0.5d0*abs(h0)) .or.&
             resn%gfmod < 0.99d0*NAV_gradeps
          if (.not.accept) then
             fac = 0.5d0
          else if (escalar > 0.9d0 .and. .not.rejected) then
             fac = 1.6d0
          else
             fac = 1d0
          end if
       else
          ! error estimate, transverse to the step
          u = xtemp - xpoint
          if (norm2(u) > 0d0) u = u / norm2(u)
          xerrv = xerrv - dot_product(xerrv,u) * u
          nerr = norm2(xerrv)
          if (nerr > 0d0) then
             fac = safety * (NAV_maxerr / nerr)**pexp
          else
             fac = facmax
          end if

          accept = (nerr <= NAV_maxerr .and. escalar > 0d0)
          if (accept) then
             fac = min(fac,facmax)
             if (rejected) fac = min(fac,1d0)
          else if (escalar <= 0d0) then
             fac = 0.5d0
          else
             fac = max(fac,facmin)
          end if
       end if

       if (accept) then
          xpoint = xtemp
          res = resn
          hdid = h0
          h0 = sign(min(abs(maxstep),abs(h0)*fac),maxstep)
          adaptive_stepper = .true.
          return
       end if

       ! reject and try again with a shorter step
       h0 = h0 * fac
       rejected = .true.
       if (.not.(abs(h0) >= hmin)) return ! also catches a NaN step
    enddo

  end function adaptive_stepper

  !> Heun stepper. The intermediate evaluation uses request req.
  subroutine stepper_heun(fid,xpoint,grdt,h0,xout,req)
    use types, only: scalar_value, field_evaluation_avail
    use param, only: vsmall

    type(field), intent(inout) :: fid
    real*8, intent(in) :: xpoint(3), h0, grdt(3)
    real*8, intent(out) :: xout(3)
    type(field_evaluation_avail), intent(in) :: req

    real*8 :: ak2(3)
    type(scalar_value) :: res

    xout = xpoint + h0 * grdt

    call fid%grd(xout,req,res)
    ak2 = res%gf / (res%gfmod+VSMALL)
    xout = xpoint + 0.5d0 * h0 * (ak2 + grdt)

  end subroutine stepper_heun

  !> Bogacki-Shampine embedded 2(3) method, fsal. The intermediate
  !> evaluations use request req and the last one (at xout, returned
  !> in res) uses reqf.
  subroutine stepper_bs(fid,xpoint,grdt,h0,xout,xerr,res,req,reqf)
    use types, only: scalar_value, field_evaluation_avail
    use param, only: vsmall

    type(field), intent(inout) :: fid
    real*8, intent(in) :: xpoint(3), h0, grdt(3)
    real*8, intent(out) :: xout(3), xerr(3)
    type(scalar_value), intent(inout) :: res
    type(field_evaluation_avail), intent(in) :: req, reqf

    real*8, dimension(3) :: ak1, ak2, ak3, ak4

    ak1 = grdt

    xout = xpoint + h0 * (0.5d0*ak1)
    call fid%grd(xout,req,res)
    ak2 = res%gf / (res%gfmod+VSMALL)

    xout = xpoint + h0 * (0.75d0*ak2)
    call fid%grd(xout,req,res)
    ak3 = res%gf / (res%gfmod+VSMALL)

    xout = xpoint + h0 * (2d0/9d0*ak1 + 1d0/3d0*ak2 + 4d0/9d0*ak3)
    call fid%grd(xout,reqf,res)
    ak4 = res%gf / (res%gfmod+VSMALL)

    xerr = xpoint + h0 * (7d0/24d0*ak1 + 1d0/4d0*ak2 + 1d0/3d0*ak3 + 1d0/8d0*ak4) - xout

  end subroutine stepper_bs

  !> Runge-Kutta-Cash-Karp embedded 4(5)-order, local extrapolation.
  !> The intermediate evaluations use request req.
  subroutine stepper_rkck(fid,xpoint,grdt,h0,xout,xerr,req)
    use types, only: scalar_value, field_evaluation_avail
    use param, only: vsmall

    type(field), intent(inout) :: fid
    real*8, intent(in) :: xpoint(3), grdt(3), h0
    real*8, intent(out) :: xout(3), xerr(3)
    type(field_evaluation_avail), intent(in) :: req

    real*8, parameter :: B21=.2d0, &
         B31=3.d0/40.d0, B32=9.d0/40.d0,&
         B41=.3d0, B42=-.9d0, B43=1.2d0,&
         B51=-11.d0/54.d0, B52=2.5d0, B53=-70.d0/27.d0, B54=35.d0/27.d0,&
         B61=1631.d0/55296.d0,B62=175.d0/512.d0, B63=575.d0/13824.d0, B64=44275.d0/110592.d0, B65=253.d0/4096.d0,&
         C1=37.d0/378.d0, C3=250.d0/621.d0, C4=125.d0/594.d0, C6=512.d0/1771.d0,&
         DC1=C1-2825.d0/27648.d0, DC3=C3-18575.d0/48384.d0, DC4=C4-13525.d0/55296.d0, DC5=-277.d0/14336.d0, DC6=C6-.25d0
    real*8, dimension(3) :: ak2, ak3, ak4, ak5, ak6
    type(scalar_value) :: res

    xout = xpoint + h0*B21*grdt

    call fid%grd(xout,req,res)
    ak2 = res%gf / (res%gfmod+VSMALL)
    xout = xpoint + h0*(B31*grdt+B32*ak2)

    call fid%grd(xout,req,res)
    ak3 = res%gf / (res%gfmod+VSMALL)
    xout = xpoint + h0*(B41*grdt+B42*ak2+B43*ak3)

    call fid%grd(xout,req,res)
    ak4 = res%gf / (res%gfmod+VSMALL)
    xout = xpoint + h0*(B51*grdt+B52*ak2+B53*ak3+B54*ak4)

    call fid%grd(xout,req,res)
    ak5 = res%gf / (res%gfmod+VSMALL)
    xout = xpoint + h0*(B61*grdt+B62*ak2+B63*ak3+B64*ak4+B65*ak5)

    call fid%grd(xout,req,res)
    ak6 = res%gf / (res%gfmod+VSMALL)
    xout = xpoint + h0*(C1*grdt+C3*ak3+C4*ak4+C6*ak6)
    xerr = h0*(DC1*grdt+DC3*ak3+DC4*ak4+DC5*ak5+DC6*ak6)

  end subroutine stepper_rkck

  !> Dormand-Prince embedded 4(5)-order, local extrapolation, fsal.
  !> The intermediate evaluations use request req and the last one
  !> (at xout, returned in res) uses reqf.
  subroutine stepper_dp(fid,xpoint,grdt,h0,xout,xerr,res,req,reqf)
    use types, only: scalar_value, field_evaluation_avail
    use param, only: vsmall

    type(field), intent(inout) :: fid
    real*8, intent(in) :: xpoint(3), grdt(3), h0
    real*8, intent(out) :: xout(3), xerr(3)
    type(scalar_value), intent(inout) :: res
    type(field_evaluation_avail), intent(in) :: req, reqf

    real*8, parameter :: dp_a(7,7) = reshape((/&
       0.0d0,  0d0,0d0,0d0,0d0,0d0,0d0,&
       1d0/5d0,         0.0d0,0d0,0d0,0d0,0d0,0d0,&
       3d0/40d0,        9d0/40d0,       0.0d0,0d0,0d0,0d0,0d0,&
       44d0/45d0,      -56d0/15d0,      32d0/9d0,        0d0,0d0,0d0,0d0,&
       19372d0/6561d0, -25360d0/2187d0, 64448d0/6561d0, -212d0/729d0,  0d0,0d0,0d0,&
       9017d0/3168d0,  -355d0/33d0,     46732d0/5247d0,  49d0/176d0,  -5103d0/18656d0, 0d0,0d0,&
       35d0/384d0,      0d0,            500d0/1113d0,    125d0/192d0, -2187d0/6784d0,  11d0/84d0,      0d0&
       /),shape(dp_a),order=(/2,1/))
    real*8, parameter :: dp_b2(7) = (/5179d0/57600d0, 0d0, 7571d0/16695d0, 393d0/640d0,&
       -92097d0/339200d0, 187d0/2100d0, 1d0/40d0/)
    real*8, parameter :: dp_b(7) = (/ 35d0/384d0, 0d0, 500d0/1113d0, 125d0/192d0, &
       -2187d0/6784d0, 11d0/84d0, 0d0 /)
    real*8, parameter :: dp_c(7) = dp_b2 - dp_b
    real*8, dimension(3) :: ak2, ak3, ak4, ak5, ak6, ak7

    xout = xpoint + h0*dp_a(2,1)*grdt

    call fid%grd(xout,req,res)
    ak2 = res%gf / (res%gfmod+VSMALL)
    xout = xpoint + h0*(dp_a(3,1)*grdt+dp_a(3,2)*ak2)

    call fid%grd(xout,req,res)
    ak3 = res%gf / (res%gfmod+VSMALL)
    xout = xpoint + h0*(dp_a(4,1)*grdt+dp_a(4,2)*ak2+dp_a(4,3)*ak3)

    call fid%grd(xout,req,res)
    ak4 = res%gf / (res%gfmod+VSMALL)
    xout = xpoint + h0*(dp_a(5,1)*grdt+dp_a(5,2)*ak2+dp_a(5,3)*ak3+dp_a(5,4)*ak4)

    call fid%grd(xout,req,res)
    ak5 = res%gf / (res%gfmod+VSMALL)
    xout = xpoint + h0*(dp_a(6,1)*grdt+dp_a(6,2)*ak2+dp_a(6,3)*ak3+dp_a(6,4)*ak4+dp_a(6,5)*ak5)

    call fid%grd(xout,req,res)
    ak6 = res%gf / (res%gfmod+VSMALL)

    ! the 5th-order solution is the propagated one; the 7th stage is
    ! evaluated at it and is the first stage of the next step
    xout = xpoint + h0*(dp_b(1)*grdt+dp_b(2)*ak2+dp_b(3)*ak3+dp_b(4)*ak4+dp_b(5)*ak5+dp_b(6)*ak6)
    call fid%grd(xout,reqf,res)
    ak7 = res%gf / (res%gfmod+VSMALL)
    xerr = h0*(dp_c(1)*grdt+dp_c(2)*ak2+dp_c(3)*ak3+dp_c(4)*ak4+dp_c(5)*ak5+dp_c(6)*ak6+dp_c(7)*ak7)

  end subroutine stepper_dp

  !> Build the block lookup lk of the non-nuclear CPs in the complete
  !> list of field fid that can end a gradient path traced in
  !> direction iup (maxima going up, minima going down). The capture
  !> radius of a CP is its beta-sphere if up2beta, rcap otherwise.
  !> The blocks are those of the crystal environment.
  subroutine cp_lookup_build(fid,iup,up2beta,rcap,lk)
    type(field), intent(inout) :: fid
    integer, intent(in) :: iup
    logical, intent(in) :: up2beta
    real*8, intent(in) :: rcap
    type(cp_lookup), intent(inout) :: lk

    integer :: i, ib(3), nb(3)
    real*8 :: xr(3)

    lk%n = 0
    lk%rmax = 0d0
    if (fid%ncpcel <= fid%c%ncel) return

    nb = fid%c%nblock
    allocate(lk%iblock0(0:nb(1)-1,0:nb(2)-1,0:nb(3)-1),lk%inext(fid%ncpcel),lk%xr(3,fid%ncpcel))
    lk%iblock0 = 0
    lk%inext = 0
    do i = fid%c%ncel+1, fid%ncpcel
       if (.not.(fid%cpcel(i)%typ==-3 .and. iup==1 .or. fid%cpcel(i)%typ==3 .and. iup==-1)) cycle
       xr = fid%c%x2xr(fid%cpcel(i)%x)
       if (.not.fid%c%ismolecule) xr = xr - floor(xr)
       lk%xr(:,i) = xr
       ib = min(max(floor(xr * nb),0),nb-1)
       lk%inext(i) = lk%iblock0(ib(1),ib(2),ib(3))
       lk%iblock0(ib(1),ib(2),ib(3)) = i
       lk%n = lk%n + 1
       if (up2beta) then
          lk%rmax = max(lk%rmax,fid%cp(fid%cpcel(i)%idx)%rbeta)
       else
          lk%rmax = max(lk%rmax,rcap)
       end if
    end do

  end subroutine cp_lookup_build

  !> Find the CP in lookup lk of field fid closest to point xp
  !> (Cartesian) whose capture sphere (radius: beta-sphere if
  !> up2beta, rcap otherwise) contains it, if it is closer than
  !> dist. If found, return its index in the complete list (id), the
  !> distance (dist), and the position of the CP image in Cartesian
  !> (xc) and crystallographic (xx) coordinates.
  subroutine cp_lookup_nearest(fid,lk,xp,up2beta,rcap,id,dist,xc,xx)
    type(field), intent(inout) :: fid
    type(cp_lookup), intent(in) :: lk
    real*8, intent(in) :: xp(3)
    logical, intent(in) :: up2beta
    real*8, intent(in) :: rcap
    integer, intent(inout) :: id
    real*8, intent(inout) :: dist, xc(3), xx(3)

    integer :: i, j, k, idx, ib(3), i0(3), i1(3), nb(3)
    real*8 :: xr(3), ext(3), xri(3), xci(3), d, rc

    if (lk%n == 0) return

    ! range of blocks within the largest capture radius
    nb = fid%c%nblock
    xr = fid%c%c2xr(xp)
    do i = 1, 3
       ext(i) = lk%rmax * norm2(fid%c%m_c2xr(i,:))
    end do
    i0 = floor((xr - ext) * nb)
    i1 = floor((xr + ext) * nb)
    if (fid%c%ismolecule) then
       i0 = min(max(i0,0),nb-1)
       i1 = min(max(i1,0),nb-1)
    end if

    do i = i0(1), i1(1)
       do j = i0(2), i1(2)
          do k = i0(3), i1(3)
             ib = (/modulo(i,nb(1)), modulo(j,nb(2)), modulo(k,nb(3))/)
             idx = lk%iblock0(ib(1),ib(2),ib(3))
             do while (idx /= 0)
                xri = lk%xr(:,idx)
                if (.not.fid%c%ismolecule) xri = xri + ((/i,j,k/) - ib) / nb
                xci = fid%c%xr2c(xri)
                d = norm2(xci - xp)
                rc = rcap
                if (up2beta) rc = fid%cp(fid%cpcel(idx)%idx)%rbeta
                if (d <= rc .and. d < dist) then
                   id = idx
                   dist = d
                   xc = xci
                   xx = fid%c%xr2x(xri)
                end if
                idx = lk%inext(idx)
             end do
          end do
       end do
    end do

  end subroutine cp_lookup_nearest

  !> Look for an attractor of field fid (iup = 1: maximum, iup = -1:
  !> minimum) within a distance rmax of x0 (Cartesian) using Newton
  !> steps. The field must have the curvature of the attractor at x0
  !> and at every Newton iterate. If found, ok = .true., xcp is the
  !> attractor (Cartesian) and res the evaluation (with Hessian) at it.
  subroutine newton_attractor(fid,x0,iup,rmax,xcp,res,ok)
    use global, only: nav_gradeps
    use tools_math, only: matinv, det3
    use types, only: scalar_value, field_evaluation_avail
    type(field), intent(inout) :: fid
    real*8, intent(in) :: x0(3)
    integer, intent(in) :: iup
    real*8, intent(in) :: rmax
    real*8, intent(out) :: xcp(3)
    type(scalar_value), intent(inout) :: res
    logical, intent(out) :: ok

    integer :: it, ier
    real*8 :: f0, hm(3,3), dx(3), dxlast
    type(field_evaluation_avail) :: request

    integer, parameter :: mit = 20
    real*8, parameter :: dxeps = 1d-10

    ok = .false.
    call request%field_nder2()
    xcp = x0
    f0 = 0d0
    dxlast = huge(1d0)
    do it = 1, mit
       call fid%grd(xcp,request,res)
       if (.not.res%valid) return
       if (it == 1) f0 = res%f

       ! -iup * H must be positive definite (Sylvester's criterion)
       hm = -iup * res%hf
       if (hm(1,1) <= 0d0 .or. hm(1,1)*hm(2,2)-hm(1,2)*hm(2,1) <= 0d0 .or. det3(hm) <= 0d0) return

       ! converged
       if (res%gfmod < NAV_gradeps) exit

       ! Newton step
       hm = res%hf
       call matinv(hm,3,ier)
       if (ier /= 0) return
       dx = -matmul(hm,res%gf)
       if (it > 1 .and. norm2(dx) >= dxlast) return ! not converging
       dxlast = norm2(dx)
       xcp = xcp + dx
       if (norm2(xcp - x0) > rmax) return
       if (norm2(dx) < dxeps) then
          call fid%grd(xcp,request,res)
          if (.not.res%valid) return
          exit
       end if
    end do
    if (it > mit) return

    ! the path goes uphill (iup = 1) or downhill (iup = -1)
    ok = (iup * (res%f - f0) >= 0d0)

  end subroutine newton_attractor

  !> Fingerprint of the field and its structure, used to check that a
  !> CP checkpoint file corresponds to them. Integer (ihdr) and real
  !> (rhdr) data and the ghost field expression (str). For a grid, it
  !> includes the interpolation mode (and the smoothrho options).
  module subroutine chk_fingerprint(f,ihdr,rhdr,str)
    use grid3mod, only: mode_smr
    class(field), intent(in) :: f
    integer, allocatable, intent(out) :: ihdr(:)
    real*8, allocatable, intent(out) :: rhdr(:)
    character(len=:), allocatable, intent(out) :: str

    integer :: i

    associate(c => f%c)
      ihdr = [c%nneq, c%ncel, c%nspc, c%neqv, c%ncv, f%type, f%typnuc,&
         merge(1,0,f%usecore), merge(1,0,f%numerical),&
         (c%spc(c%at(i)%is)%z, i=1,c%nneq)]
      if (allocated(f%zpsp)) ihdr = [ihdr, f%zpsp]

      rhdr = [reshape(c%m_x2c,[9]), reshape(c%rotm(:,:,1:c%neqv),[12*c%neqv]),&
         (c%at(i)%x, i=1,c%nneq)]
      if (allocated(c%cen)) rhdr = [rhdr, reshape(c%cen(:,1:c%ncv),[3*c%ncv])]
    end associate

    ! the interpolation of a grid (the CPs depend on it: e.g. smoothrho
    ! removes the spurious CPs of tricubic near the nuclei)
    if (f%type == type_grid .and. allocated(f%grid)) then
       ihdr = [ihdr, f%grid%mode]
       if (f%grid%mode == mode_smr) then
          ihdr = [ihdr, f%grid%smr_nenv]
          rhdr = [rhdr, f%grid%smr_fdmax]
       end if
    end if

    if (f%type == type_ghost) then
       str = trim(f%expr)
    else
       str = ""
    end if

  end subroutine chk_fingerprint

end submodule proc
