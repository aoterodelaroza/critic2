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

! system class and associated routines
submodule (systemmod) proc
  implicit none

contains

  !> Allocate isy systems in the global variable. Make sy point to the
  !> first system.
  module subroutine systemmod_init(isy)
    integer, intent(in) :: isy

    if (allocated(sy_)) deallocate(sy_)
    allocate(sy_(isy))
    sy => sy_(1)

  end subroutine systemmod_init

  !> Deallocate sy_
  module subroutine systemmod_end()

    integer :: i

    if (allocated(sy_)) then
       do i = 1, size(sy_)
          call sy_(i)%end()
       end do
       deallocate(sy_)
    end if
    nullify(sy)

  end subroutine systemmod_end

  !> Deallocate the system variables and uninitialize
  module subroutine system_end(s)
    class(system), intent(inout) :: s

    integer :: i

    if (allocated(s%c)) then
       call s%c%end()
       deallocate(s%c)
    end if
    if (allocated(s%f)) then
       do i = 0, s%nf
          call s%f(i)%end()
       end do
       deallocate(s%f)
    end if
    s%nf = -1
    s%iref = 0
    s%refset = .false.
    s%npropi = 0
    if (allocated(s%propi)) deallocate(s%propi)
    s%npropp = 0
    if (allocated(s%propp)) deallocate(s%propp)
    s%isinit = .false.
    call s%fh%init()

  end subroutine system_end

  !> Initialize a system (allocate the crystal structure)
  module subroutine system_init(s)
    class(system), intent(inout) :: s

    call s%end()
    allocate(s%c)

  end subroutine system_init

  !< Clear symmetry in the system's structure and the CP list
  module subroutine clearsym(s)
    use types, only: realloc
    class(system), intent(inout) :: s

    integer :: i, j

    if (.not.s%isinit) return
    if (.not.s%c%isinit) return

    ! clear the symmetry and re-write the non-equivalent atom list
    call s%c%clearsym(cel2neq=.true.)
    call s%c%pg%clear()

    ! convert ncpcel to ncel for all fields; the bond paths are
    ! indexed by the old non-equivalent CP list
    do i = 0, s%nf
       if (s%f(i)%isinit) then
          if (allocated(s%f(i)%cpgp)) deallocate(s%f(i)%cpgp)
          call realloc(s%f(i)%cp,s%f(i)%ncpcel)
          ! every CP in the cell becomes its own non-equivalent CP
          do j = 1, s%f(i)%ncpcel
             s%f(i)%cpcel(j)%idx = j
             s%f(i)%cpcel(j)%ir = 1
             s%f(i)%cpcel(j)%ic = 1
             s%f(i)%cpcel(j)%lvec = 0
             s%f(i)%cpcel(j)%pg = 'C1'
             s%f(i)%cp(j) = s%f(i)%cpcel(j)
             s%f(i)%cp(j)%mult = 1
          end do
          s%f(i)%ncp = s%f(i)%ncpcel
       end if
    end do

  end subroutine clearsym

  !> Reset the fields, properties, and aliases to the promolecular
  !> density. The promolecular field (slot 0) is made again for the
  !> current structure, but it keeps its unique identifier: it is
  !> still the promolecular density of this system.
  module subroutine reset_fields(s)
    use global, only: new_uid
    class(system), intent(inout) :: s

    integer :: i
    integer*8 :: uid0

    if (.not.s%isinit) return
    if (.not.s%c%isinit) return

    ! set up the fields and the promolecular field
    uid0 = 0
    if (allocated(s%f)) then
       if (s%f(0)%isinit) uid0 = s%f(0)%uid
       do i = 0, s%nf
          call s%f(i)%end()
       end do
       deallocate(s%f)
    end if
    allocate(s%f(0:10))
    s%nf = 0
    call s%f(0)%load_promolecular(s%c,0,"<promolecular>")
    if (uid0 == 0) uid0 = new_uid()
    s%f(0)%uid = uid0
    s%f(0)%cuid = new_uid()
    call s%fh%init()
    call s%fh%put("rho0",0)
    call s%set_reference(0,.false.)
    s%refset = .false.
    call s%fieldset_changed()

  end subroutine reset_fields

  !> Set a given field as reference. If maybe, set the field as
  !> reference only if no reference field has been set yet.
  module subroutine set_reference(s,id,maybe)
    class(system), intent(inout) :: s
    integer, intent(in) :: id
    logical, intent(in) :: maybe

    if (.not.s%isinit) return
    if (.not.allocated(s%f) .or. .not.allocated(s%c)) return
    if (.not.s%c%isinit) return
    if (id < 0 .or. id > size(s%f)) return
    if (.not.s%goodfield(id)) return
    if (maybe .and. s%refset) return

    s%iref = id
    s%refset = .true.

    ! reset integrable and point properties
    call s%set_default_integprop()
    call s%set_default_pointprop()

  end subroutine set_reference

  !> Reset the integrable properties to the default list. The
  !> reference-field properties are not tied to the field (fuid = 0):
  !> they follow the reference slot, and set_reference makes them
  !> again when the reference changes.
  module subroutine set_default_integprop(s)
    class(system), intent(inout) :: s

    if (allocated(s%propi)) deallocate(s%propi)
    if (.not.s%c%ismolecule) then
       ! Volume, population, and Laplacian in crystals
       s%npropi = 3
       allocate(s%propi(s%npropi))
       s%propi(1)%used = .true.
       s%propi(1)%itype = itype_v
       s%propi(1)%fid = 0
       s%propi(1)%prop_name = "Volume"
       s%propi(2)%used = .true.
       s%propi(2)%itype = itype_fval
       s%propi(2)%fid = s%iref
       s%propi(2)%prop_name = "Pop"
       s%propi(3)%used = .true.
       s%propi(3)%itype = itype_lapval
       s%propi(3)%fid = s%iref
       s%propi(3)%prop_name = "Lap"
    else
       ! Population, and Laplacian in molecules
       s%npropi = 2
       allocate(s%propi(s%npropi))
       s%propi(1)%used = .true.
       s%propi(1)%itype = itype_fval
       s%propi(1)%fid = s%iref
       s%propi(1)%prop_name = "Pop"
       s%propi(2)%used = .true.
       s%propi(2)%itype = itype_lapval
       s%propi(2)%fid = s%iref
       s%propi(2)%prop_name = "Lap"
    end if

  end subroutine set_default_integprop

  !> Reset the point properties to the default list
  module subroutine set_default_pointprop(s)
    class(system), intent(inout) :: s

    if (.not.allocated(s%propp)) then
       allocate(s%propp(1))
       s%npropp = 0
    end if

  end subroutine set_default_pointprop

  !> Write information about the system to the standard output. lcrys
  !> = crystallographic information. lfield = list of fields. lpropi =
  !> integrable properties. lpropp = point properties. lalias = list
  !> of alias for the current fields. lzpsp = zpsp, core and
  !> pseudopotential charges.  linteg = integrable properties.
  !> lcp = summary of critical points for the reference field.
  module subroutine report(s,lcrys,lfield,lpropi,lpropp,lalias,lzpsp,lcp)
    use tools_io, only: uout, string, ioj_right, ioj_center, ferror, faterr,&
       nameguess
    class(system), intent(inout) :: s
    logical, intent(in) :: lcrys
    logical, intent(in) :: lfield
    logical, intent(in) :: lpropi
    logical, intent(in) :: lpropp
    logical, intent(in) :: lalias
    logical, intent(in) :: lzpsp
    logical, intent(in) :: lcp

    integer :: i, j, nal
    character*4 :: sprop, yesno
    character(len=:), allocatable :: aux, str, stradd
    integer :: numclass(0:3), multclass(0:3)

    if (lcrys) call s%c%report(.true.,.true.)
    if (lfield) then
       write (uout,'("* List of scalar fields")')
       do i = 0, s%nf
          if (s%f(i)%isinit) then
             write (uout,'("+ Field number ",A)') string(i)
             call s%f(i)%printinfo(.true.,.true.)
             if (lalias) then
                call s%aliasstring(i,nal,str)
                if (nal > 0) &
                   write (uout,'("  Alias for this field (",A,"):",A)') string(nal), str
             end if
             if (s%iref == i) then
                write (uout,'("  This is the REFERENCE field.")')
             end if
             write (uout,*)
          end if
       end do
    end if
    if (lpropi) then
       write (uout,'("* List of integrable properties (",A,")")') string(s%npropi)
       if (s%npropi > 0) then
          write (uout,'("# ",4(A,"  "))') &
             string("Id",length=3,justify=ioj_right), string("Type",length=4,justify=ioj_center), &
             string("Field",length=5,justify=ioj_right), string("Name")
       end if
       do i = 1, s%npropi
          if (.not.s%propi(i)%used) cycle
          stradd = ""
          select case(s%propi(i)%itype)
          case(itype_v)
             sprop = "v"
          case(itype_f)
             sprop = "f"
          case(itype_fval)
             sprop = "fval"
          case(itype_gmod)
             sprop = "gmod"
          case(itype_lap)
             sprop = "lap"
          case(itype_lapval)
             sprop = "lval"
          case(itype_expr)
             sprop = "expr"
          case(itype_mpoles)
             sprop = "mpol"
          case(itype_deloc_wnr)
             sprop = "dloc"
             stradd = " | Wannier overlaps, use_Sij_chk = " // string(s%propi(i)%sijchk) // ", use_Fa_chk = " //&
                string(s%propi(i)%fachk) // ", Wannier_cutoff = " // string(s%propi(i)%wancut,'f',5,2)
          case(itype_deloc_psink)
             sprop = "dloc"
             stradd = " | Bloch overlaps, use_Sij_chk = " // string(s%propi(i)%sijchk) // ", use_Fa_chk = " //&
                string(s%propi(i)%fachk)
          case(itype_deloc_sijchk)
             sprop = "dloc"
             stradd = " | read Sij from checkpoint file: " // string(s%propi(i)%sijchkfile)
          case(itype_deloc_fachk)
             sprop = "dloc"
             stradd = " | read Fa from checkpoint file: " // string(s%propi(i)%fachkfile)
          case(itype_hirshfeld_ovpop)
             sprop = "ovlp"
          case default
             call ferror('report','unknown property',faterr)
          end select

          if (s%propi(i)%itype == itype_expr) then
             write (uout,'("  ",2(A,"  "),"  ","""",A,"""")') &
                string(i,length=3,justify=ioj_right), string(sprop,length=4,justify=ioj_center), &
                string(s%propi(i)%expr)
          else
             write (uout,'("  ",99(A,"  "))') &
                string(i,length=3,justify=ioj_right), string(sprop,length=4,justify=ioj_center), &
                string(s%propi_field(i),length=5,justify=ioj_right), string(s%propi(i)%prop_name), &
                string(stradd)
          end if
       end do
       write (uout,*)
    end if

    if (lpropp) then
       write (uout,'("* List of additional properties at critical points (",A,")")') string(s%npropp)
       if (s%npropp > 0) then
          write(uout,'("# Id      Name       Expression")')
          do i = 1, s%npropp
             write (uout,'("  ",2(A,"  "),"  ","""",A,"""")') &
                string(i,length=3,justify=ioj_right), &
                string(s%propp(i)%name,length=10,justify=ioj_center), &
                string(s%propp(i)%expr)
          end do
       end if
       write (uout,*)
    end if

    if (lzpsp .and. allocated(s%f)) then
       write (uout,'("* List of core and pseudopotential charges for each field")')
       write (uout,'("# id  type   core?  ZPSP")')
       do i = 0, s%nf
          if (s%f(i)%isinit) then
             if (s%f(i)%usecore) then
                yesno = " yes"
             else
                yesno = " no "
             end if
             str = "  "
             do j = 1, s%f(i)%c%nspc
                if (s%f(i)%zpsp(j) > 0) then
                   aux = str // string(s%f(i)%c%spc(j)%name) // "(" // string(s%f(i)%zpsp(j)) // "), "
                   str = aux
                end if
             end do
             aux = str
             str = aux(1:len_trim(aux)-1)
             write (uout,'("  ",99(A," "))') string(i), string(s%f(i)%typestring(.true.),8,ioj_center),&
                yesno, str
          end if
       end do
       write (uout,*)
    end if

    if (lcp) then
       write (uout,'("* Summary of critical points for the reference field")')
       write (uout,'("  Non-equivalent critical points = ",A)') string(s%f(s%iref)%ncp)
       write (uout,'("  Cell critical points = ",A)') string(s%f(s%iref)%ncpcel)
       numclass = 0
       multclass = 0
       do i = 1, s%f(s%iref)%ncp
          numclass(s%f(s%iref)%cp(i)%typind) = numclass(s%f(s%iref)%cp(i)%typind) + 1
          multclass(s%f(s%iref)%cp(i)%typind) = multclass(s%f(s%iref)%cp(i)%typind) + s%f(s%iref)%cp(i)%mult
       end do
       write (uout,'("  Topological class (n|b|r|c): ",4(A,"(",A,") "))') &
          (string(numclass(i)),string(multclass(i)),i=0,3)
       if (s%c%ismolecule) then
          write (uout,'("  Poincare-Hopf sum: ",A)') string(multclass(0)-multclass(1)+multclass(2)-multclass(3))
       else
          write (uout,'("  Morse sum: ",A)') string(multclass(0)-multclass(1)+multclass(2)-multclass(3))
       endif
       write (uout,*)
    end if

  end subroutine report

  !> A string containing the aliases of a given field. Return the number
  !> of alias in nal.
  module subroutine aliasstring(s,id,nal,str)
    use tools_io, only: string
    class(system), intent(in) :: s
    integer, intent(in) :: id
    integer, intent(out) :: nal
    character(len=:), allocatable, intent(out) :: str

    integer :: nn, j, val
    character(len=:), allocatable :: key, aux

    nal = 1
    str = " $" // string(id) // ","
    nn = s%fh%keys()
    do j = 1, nn
       key = s%fh%getkey(j)
       val = s%fh%get(key,0)
       if (val == id) then
          nal = nal + 1
          aux = trim(str) // " $" // string(key) // ","
          str = aux
       end if
    end do
    aux = str(1:len_trim(str)-1)
    str = trim(aux)

  end subroutine aliasstring

  !> Add field f to system s (with C pointer sptr). Returns the new
  !> field ID and the error message (empty if no error).
  module subroutine add_field(s,sptr,f,verbose,id,errmsg)
    use global, only: new_uid
    use iso_c_binding, only: c_loc
    use tools_io, only: uout, string
    use fieldmod, only: field
    class(system), intent(inout) :: s
    type(c_ptr), intent(in) :: sptr
    type(field), intent(in) :: f
    logical, intent(in) :: verbose
    integer, intent(out) :: id
    character(len=:), allocatable, intent(out) :: errmsg

    logical :: isnewref
    integer :: nal
    character(len=:), allocatable :: str

    ! is the environment sane?
    errmsg = ""
    id = -1
    if (.not.s%isinit) then
       errmsg = "system not initialized"
       return
    end if
    if (.not.s%c%isinit) then
       errmsg = "crystal not initialized"
       return
    end if
    if (.not.allocated(s%f)) then
       errmsg = "memory for fields not allocated"
       return
    end if

    ! add the new field
    id = s%getfieldnum()
    s%f(id) = f
    s%f(id)%id = id
    s%f(id)%uid = new_uid()
    s%f(id)%cuid = new_uid()
    s%f(id)%sptr = sptr

    ! set it as reference, if applicable
    isnewref = .not.s%refset
    call s%set_reference(id,.true.)

    if (verbose) then
       ! write some info
       write (uout,'("+ Field number ",A)') string(id)
       call s%f(id)%printinfo(.true.,.true.)
       call s%aliasstring(id,nal,str)
       if (nal > 0) &
          write (uout,'("  Alias for this field (",A,"):",A)') string(nal), str
       write (uout,*)
       if (isnewref) then
          write (uout,'("* Field number ",A," is now REFERENCE."/)') string(id)
       end if
    end if

  end subroutine add_field

  !> Set up a new system using the information contained in a crystal
  !> seed.
  module subroutine new_from_seed(s,seed,errmsg,ti)
    use crystalseedmod, only: crystalseed
    class(system), intent(inout) :: s
    type(crystalseed), intent(in) :: seed
    character(len=:), allocatable, intent(out) :: errmsg
    type(thread_info), intent(in), optional :: ti

    call s%init()
    call s%c%struct_new(seed,errmsg,ti=ti)

    if (s%c%isinit) then
       s%isinit = .true.

       ! load the promolecular density field and set it as reference
       call s%reset_fields()
    else
       call s%end()
    end if

  end subroutine new_from_seed

  !> Load a new field from a command string. Return id number in id or
  !> -1 if failed. If the field could not be loaded, return the reason
  !> in errmsg. If verbose, write to standard output. If readchk, read
  !> the critical point list from the field's checkpoint file
  !> (<file>.chk_cps), if it exists. If autointerp (the GUI) and the new
  !> field is a grid with no interpolation keyword, use smoothrho if it
  !> looks like an all-electron density (field_guess_allelectron).
  module subroutine load_field_string(s,line,verbose,id,errmsg,ti,readchk,autointerp,idwant)
    use global, only: abort_requested
    use tools_io, only: getword, lgetword, equal, uout, string, ferror, warning
    use fieldmod, only: realloc_field, type_grid, type_elk, type_wien, type_ghost
    use fieldseedmod, only: fieldseed
    use arithmetic, only: fields_in_eval
    use param, only: mlen, ifformat_copy, ifformat_as_clm, ifformat_promolecular_fragment,&
       ifformat_as_clm_sub, ifformat_as_ghost, ifformat_as_promolecular,&
       ifformat_as_core, ifformat_promolecular,&
       ifformat_as_ft_x,ifformat_as_ft_y,ifformat_as_ft_z,ifformat_as_ft_xx,&
       ifformat_as_ft_xy,ifformat_as_ft_xz,ifformat_as_ft_yy,ifformat_as_ft_yz,&
       ifformat_as_ft_zz,ifformat_as_ft_grad,ifformat_as_ft_lap,ifformat_as_ft_pot,&
       ifformat_as, ifformat_as_resample, dirsep
    use iso_c_binding, only: c_loc, c_associated, c_ptr, c_f_pointer
    class(system), intent(inout), target :: s
    character*(*), intent(in) :: line
    logical, intent(in) :: verbose
    integer, intent(out) :: id
    character(len=:), allocatable, intent(out) :: errmsg
    type(thread_info), intent(in), optional :: ti
    logical, intent(in), optional :: readchk
    logical, intent(in), optional :: autointerp
    integer, intent(in), optional :: idwant

    integer :: oid, nal, id1, id2, n(3)
    logical :: ok, isnewref, found, dochk
    real*8 :: rnuc, rval
    type(fieldseed) :: seed
    integer :: idx
    character(len=:), allocatable :: str, aux, erreval, cpfile, errchk, via
    type(system), pointer :: syl
    logical, allocatable :: visited(:)

    ! is the environment sane?
    id = -1
    if (.not.s%isinit) then
       errmsg = "system not initialized"
       return
    end if
    if (.not.s%c%isinit) then
       errmsg = "crystal not initialized"
       return
    end if
    if (.not.allocated(s%f)) then
       errmsg = "memory for fields not allocated"
       return
    end if

    ! Parse the line and build a field seed. Handle errors here,
    ! before allocating memory for a new field
    call seed%parse(line,.true.,ti=ti)
    if (len_trim(seed%errmsg) > 0) then
       id = -1
       errmsg = trim(seed%errmsg)
       return
    endif

    ! Maybe we can load it as a grid if all the fields are grids
    ! and they are the same size
    if (seed%iff == ifformat_as_ghost.and..not.seed%ghost_explicit) then
       call s%expression_grid_size(seed%expr,n,errmsg)
       if (len_trim(errmsg) > 0) return
       if (all(n > 0)) then
          seed%n = n
          seed%iff = ifformat_as
       end if
    end if

    errmsg = ""
    if (seed%iff == ifformat_copy) then
       ! copy
       oid = s%fieldname_to_idx(seed%file(1))
       if (.not.s%goodfield(oid)) then
          errmsg = "wrong source field in LOAD COPY"
          return
       end if
       if (seed%nfile == 1) then
          id = s%getfieldnum(idwant)
       else
          id = s%fieldname_to_idx(seed%file(2))
          if (id < 0) then
             errmsg = "wrong target field in LOAD COPY"
             return
          end if
       end if
       call s%field_copy(oid,id)
       if (.not.s%f(id)%isinit) then
          call s%f(id)%end()
          errmsg = "failed copy"
          return
       end if
       s%f(id)%id = id
       s%f(id)%name = trim(s%f(oid)%name)

    elseif (seed%iff == ifformat_as_resample.or.seed%iff == ifformat_as_ft_x.or.&
       seed%iff == ifformat_as_ft_y.or.seed%iff == ifformat_as_ft_z.or.&
       seed%iff == ifformat_as_ft_xx.or.seed%iff == ifformat_as_ft_xy.or.&
       seed%iff == ifformat_as_ft_xz.or.seed%iff == ifformat_as_ft_yy.or.&
       seed%iff == ifformat_as_ft_yz.or.seed%iff == ifformat_as_ft_zz.or.&
       seed%iff == ifformat_as_ft_grad.or.seed%iff == ifformat_as_ft_lap.or.&
       seed%iff == ifformat_as_ft_pot) then

       ! load as lap/grad/pot id.s
       ! load as resample id.s {n1.i n2.i n3.i|sizeof id2.s}
       oid = s%fieldname_to_idx(seed%ids)
       if (.not.s%goodfield(oid)) then
          errmsg = "wrong source field in LOAD AS LAP/GRAD/POT/RESAMPLE"
          return
       end if
       if (seed%iff == ifformat_as_resample .and. len_trim(seed%ids2) > 0) then
          if (.not.resolve_sizeof(seed%ids2,seed%n)) return
       end if
       if (s%f(oid)%type == type_grid) then
          if (.not.s%f(oid)%grid%isinit) then
             errmsg = "the grid in source field of LOAD AS LAP/GRAD/POT is not initialized"
             return
          end if
          if (.not.allocated(s%f(oid)%grid%f)) then
             errmsg = "the grid in source field of LOAD AS LAP/GRAD/POT is not allocated"
             return
          end if
          if (s%f(oid)%grid%partial) then
             errmsg = "for FFT operations, the input grid must span the periodic cell"
             return
          end if
          id = s%getfieldnum(idwant)
          call s%f(id)%load_as_fftgrid(s%c,id,"<generated>",s%f(oid)%grid,seed%iff,seed%isry,seed%n)
       elseif (s%f(oid)%type == type_wien .and. seed%iff == ifformat_as_ft_lap) then
          id = s%getfieldnum(idwant)
          call s%field_copy(oid,id)
          call s%f(id)%wien%tolap()
       elseif (s%f(oid)%type == type_elk .and. seed%iff == ifformat_as_ft_lap) then
          id = s%getfieldnum(idwant)
          call s%field_copy(oid,id)
          call s%f(id)%elk%tolap()
       else
          if (seed%iff == ifformat_as_ft_lap) then
             errmsg = "LOAD AS FFT LAP can only be used with wien2k, elk, and grid fields"
          elseif (seed%iff == ifformat_as_resample) then
             errmsg = "LOAD AS RESAMPLE can only be uesd with grid fields"
          else
             errmsg = "LOAD AS FFT can only be uesd with grid fields"
          end if
          return
       end if
       s%f(id)%id = id
       if (seed%iff == ifformat_as_ft_x) then
          s%f(id)%name = "<generated>, x-derivative of $" // string(oid)
       elseif (seed%iff == ifformat_as_ft_y) then
          s%f(id)%name = "<generated>, y-derivative of $" // string(oid)
       elseif (seed%iff == ifformat_as_ft_z) then
          s%f(id)%name = "<generated>, z-derivative of $" // string(oid)
       elseif (seed%iff == ifformat_as_ft_xx) then
          s%f(id)%name = "<generated>, xx-derivative of $" // string(oid)
       elseif (seed%iff == ifformat_as_ft_xy) then
          s%f(id)%name = "<generated>, xy-derivative of $" // string(oid)
       elseif (seed%iff == ifformat_as_ft_xz) then
          s%f(id)%name = "<generated>, xz-derivative of $" // string(oid)
       elseif (seed%iff == ifformat_as_ft_yy) then
          s%f(id)%name = "<generated>, yy-derivative of $" // string(oid)
       elseif (seed%iff == ifformat_as_ft_yz) then
          s%f(id)%name = "<generated>, yz-derivative of $" // string(oid)
       elseif (seed%iff == ifformat_as_ft_zz) then
          s%f(id)%name = "<generated>, zz-derivative of $" // string(oid)
       elseif (seed%iff == ifformat_as_ft_grad) then
          s%f(id)%name = "<generated>, gradient of $" // string(oid)
       elseif (seed%iff == ifformat_as_ft_lap) then
          s%f(id)%name = "<generated>, Laplacian of $" // string(oid)
       elseif (seed%iff == ifformat_as_ft_pot) then
          s%f(id)%name = "<generated>, potential of $" // string(oid)
       elseif (seed%iff == ifformat_as_resample) then
          s%f(id)%name = "<generated>, resample of $" // string(oid)
       end if
       s%f(id)%file = "<generated>"

    elseif (seed%iff == ifformat_as_clm.or.seed%iff == ifformat_as_clm_sub) then
       ! clm add/sub
       id1 = s%fieldname_to_idx(seed%ids)
       id2 = s%fieldname_to_idx(seed%ids2)
       if (.not.s%goodfield(id1).or..not.s%goodfield(id2)) then
          errmsg = "wrong field in CLM"
          return
       end if
       id = s%getfieldnum(idwant)
       call s%field_copy(id1,id)
       if (seed%iff == ifformat_as_clm) then
          s%f(id)%name = "<generated>, sum of $" // string(id1) // " and $" // string(id2)
       else
          s%f(id)%name = "<generated>, difference of $" // string(id1) // " and $" // string(id2)
       end if
       s%f(id)%file = "<generated>"

       if (s%f(id1)%type == type_elk.and.s%f(id2)%type == type_elk) then
          if (seed%iff == ifformat_as_clm) then
             s%f(id)%elk%rhomt = s%f(id)%elk%rhomt + s%f(id2)%elk%rhomt
             s%f(id)%elk%rhok = s%f(id)%elk%rhok + s%f(id2)%elk%rhok
          else
             s%f(id)%elk%rhomt = s%f(id)%elk%rhomt - s%f(id2)%elk%rhomt
             s%f(id)%elk%rhok = s%f(id)%elk%rhok - s%f(id2)%elk%rhok
          end if
       elseif (s%f(id1)%type == type_wien.and.s%f(id2)%type == type_wien) then
          if (seed%iff == ifformat_as_clm) then
             s%f(id)%wien%slm = s%f(id)%wien%slm + s%f(id2)%wien%slm
             s%f(id)%wien%sk = s%f(id)%wien%sk + s%f(id2)%wien%sk
             if (allocated(s%f(id)%wien%ski).and.allocated(s%f(id2)%wien%ski)) &
                s%f(id)%wien%ski = s%f(id)%wien%ski + s%f(id2)%wien%ski
          else
             s%f(id)%wien%slm = s%f(id)%wien%slm - s%f(id2)%wien%slm
             s%f(id)%wien%sk = s%f(id)%wien%sk - s%f(id2)%wien%sk
             if (allocated(s%f(id)%wien%ski).and.allocated(s%f(id2)%wien%ski)) &
                s%f(id)%wien%ski = s%f(id)%wien%ski - s%f(id2)%wien%ski
          end if
       else
          errmsg = "fields in CLM must be wien or elk and the same type"
          call s%f(id)%end()
          return
       end if
       call s%f(id)%init_cplist()
    else
       ! rest
       id = s%getfieldnum(idwant)

       if (len_trim(seed%ids) > 0) then
          if (.not.resolve_sizeof(seed%ids,seed%n)) return
       end if

       ! ghost fields: test-evaluate the expression at an arbitrary
       ! point. An invalid expression (wrong syntax, unknown function or
       ! field, ...) is refused here; otherwise it would abort the
       ! program the first time the field is evaluated. This runs
       ! before the field exists, so its slot is free and an expression
       ! that refers to it fails instead of recursing forever. Its name
       ! can be in use (it moves to the new field), so check that the
       ! expression does not use the name, directly or through other
       ! ghost fields.
       syl => s
       if (seed%iff == ifformat_as_ghost) then
          call s%check_expression(seed%expr,erreval)
          if (len_trim(erreval) > 0) then
             errmsg = "invalid expression in ghost field: " // trim(erreval)
             return
          end if
          if (len_trim(seed%fid) > 0) then
             allocate(visited(0:s%nf))
             visited = .false.
             via = ""
             if (uses_name(seed%expr,trim(seed%fid),visited,via)) then
                errmsg = "ghost field " // trim(seed%fid) // " would refer to itself"
                if (len(via) > 0) errmsg = errmsg // " through " // via
                return
             end if
          end if
       end if

       call s%f(id)%field_new(seed,s%c,id,c_loc(syl),errmsg,ti=ti)
       if (seed%iff /= ifformat_promolecular .and. seed%iff /= ifformat_promolecular_fragment .and.&
          seed%iff /= ifformat_as_promolecular .and. seed%iff /= ifformat_as_core.and.&
          seed%iff /= ifformat_as_ghost .and. seed%iff /= ifformat_as) then
          idx = index(s%f(id)%file,dirsep,.true.)
          s%f(id)%name = s%f(id)%file(idx+1:)
       end if

       ! a cancelled load (the GUI; not the initialization threads, ti)
       if (abort_requested .and. .not.present(ti)) errmsg = "the load was cancelled"
       if (.not.s%f(id)%isinit .or. len_trim(errmsg) > 0) then
          call s%f(id)%end()
          return
       end if
    end if

    ! the command that made the field and the files it read, to make
    ! it again (GUI scene files); options set later go to optcmd. A
    ! copy starts with the options of its source at the time it was
    ! made (they are applied again after the source's later ones)
    if (seed%iff /= ifformat_copy .and. seed%nfile > 0 .and. allocated(seed%file)) then
       call s%f(id)%set_recipe(line,seed%file(1:seed%nfile))
    else
       call s%f(id)%set_recipe(line)
    end if
    if (seed%iff /= ifformat_copy .and. allocated(s%f(id)%optcmd)) deallocate(s%f(id)%optcmd)

    ! add to the field hash
    if (len_trim(seed%fid) > 0) &
       call s%fh%put(trim(seed%fid),id)

    ! set it as reference, if applicable
    isnewref = .not.s%refset
    call s%set_reference(id,.true.)

    if (verbose) then
       ! write some info
       write (uout,'("+ Field number ",A)') string(id)
       call s%f(id)%printinfo(.true.,.true.)
       call s%aliasstring(id,nal,str)
       if (nal > 0) &
          write (uout,'("  Alias for this field (",A,"):",A)') string(nal), str
       write (uout,*)
       if (isnewref) then
          write (uout,'("* Field number ",A," is now REFERENCE."/)') string(id)
       end if
    end if

    ! Test the muffin tin discontinuity, if applicable. Ignore the
    ! error message.
    if (seed%testrmt) &
       call s%f(id)%testrmt(0,aux,ti=ti)

    ! Automatic interpolation (the GUI): if the new field is a grid whose
    ! interpolation was not chosen explicitly, use smoothrho if it looks
    ! like an all-electron density. Before the checkpoint, so its CPs
    ! belong to the final field.
    ok = .false.
    if (present(autointerp)) ok = autointerp
    if (ok) ok = (s%f(id)%type == type_grid)
    if (ok) ok = .not.s%f(id)%grid%modeset
    if (ok) then
       if (s%f(id)%guess_allelectron(rnuc,rval)) then
          ! set_options only fails for fields without a grid
          call s%set_field_options(id,"smoothrho",errchk)
          str = "all-electron density"
          aux = "SMOOTHRHO"
       else
          str = "not an all-electron density"
          aux = "TRICUBIC"
       end if
       str = str // " (nucleus ratio " // string(rnuc,'f',decimal=3)
       if (rval > -huge(1d0)) str = str // ", valence ratio " // string(rval,'f',decimal=3)
       str = str // ")"
       write (uout,'("* Field ",A," (",A,"): ",A,", using ",A," interpolation")') string(id),&
          trim(s%f(id)%name), str, aux
    end if

    ! read the critical point list from the checkpoint file
    dochk = .false.
    if (present(readchk)) dochk = readchk
    if (dochk) then
       cpfile = s%f(id)%chk_cps_file()
       found = .false.
       errchk = ""
       if (len(cpfile) > 0) call s%f(id)%read_chk_cps(cpfile,found,errchk,ti=ti)
       if (found .and. len(errchk) > 0) then
          call ferror('load_field_string',errchk // '; ignoring ' // cpfile,warning)
       elseif (found) then
          write (uout,'("* Read ",A," critical points for field ",A," from: ",A)') &
             string(s%f(id)%ncp), string(id), cpfile
       end if
    end if

  contains
    !> Resolve a SIZEOF field reference into an explicit grid size (n).
    !> Sets errmsg and returns .false. on error.
    function resolve_sizeof(idstr,n) result(ok)
      character*(*), intent(in) :: idstr
      integer, intent(out) :: n(3)
      logical :: ok

      integer :: oid0

      ok = .false.
      oid0 = s%fieldname_to_idx(idstr)
      if (.not.s%goodfield(oid0)) then
         errmsg = "wrong field in SIZEOF"
         return
      end if
      if (s%f(oid0)%type /= type_grid) then
         errmsg = "field in SIZEOF is not a grid"
         return
      end if
      if (.not.s%f(oid0)%grid%isinit.or..not.allocated(s%f(oid0)%grid%f)) then
         errmsg = "field in SIZEOF is not initialized"
         return
      end if
      n = s%f(oid0)%grid%n
      ok = .true.

    end function resolve_sizeof

    !> Does expression expr use the field called name, directly or
    !> through the expressions of ghost fields? If it goes through
    !> ghost fields, return the first of them in via ($3). visited
    !> marks the ghost fields already looked at.
    recursive function uses_name(expr,name,visited,via) result(uses)
      character*(*), intent(in) :: expr, name
      logical, intent(inout) :: visited(0:)
      character(len=:), allocatable, intent(inout) :: via
      logical :: uses

      integer :: i, nn, idf
      character(len=mlen), allocatable :: idlist(:)
      character(len=:), allocatable :: errl

      uses = .false.
      call fields_in_eval(expr,errl,nn,idlist,c_loc(syl),chemargs=.true.)
      if (len_trim(errl) > 0) return
      do i = 1, nn
         uses = (trim(idlist(i)) == name)
         if (.not.uses) then
            idf = s%fieldname_to_idx(idlist(i))
            if (.not.s%goodfield(idf)) cycle
            if (s%f(idf)%type /= type_ghost .or. visited(idf)) cycle
            visited(idf) = .true.
            uses = uses_name(s%f(idf)%expr,name,visited,via)
            if (uses) via = "$" // trim(idlist(i))
         end if
         if (uses) return
      end do

    end function uses_name
  end subroutine load_field_string

  !> Returns true if the field is initialized. The field can be
  !> indexed by number (id) or by key (key), and one of them must be
  !> present. If type is given, the field is only good if it is of the
  !> given type. If n is given and the type is a grid the field is
  !> only good if its grid has dimensions n. If uid is given, the
  !> field is only good if it is the field with that unique identifier
  !> (not another one loaded later into the same slot). If idout is
  !> present, return the numeric ID of the field in that variable.
  module function goodfield(s,id,key,type,n,idout,uid) result(ok)
    use fieldmod, only: type_grid
    use tools_io, only: ferror, faterr
    class(system), intent(in) :: s
    integer, intent(in), optional :: id
    character*(*), intent(in), optional :: key
    integer, intent(in), optional :: type
    integer, intent(in), optional :: n(3)
    integer, intent(out), optional :: idout
    integer*8, intent(in), optional :: uid
    logical :: ok

    integer :: id0

    ok = .false.
    if (.not.allocated(s%f)) return
    if (present(id)) then
       id0 = id
    elseif (present(key)) then
       id0 = s%fieldname_to_idx(key)
    else
       call ferror("goodfield","must give either id or key",faterr)
    end if
    if (id0 < 0 .or. id0 > s%nf) return
    if (.not.s%f(id0)%isinit) return
    if (present(uid)) then
       if (s%f(id0)%uid /= uid) return
    end if
    if (present(type)) then
       if (s%f(id0)%type /= type) return
    end if
    if (present(n)) then
       if (s%f(id0)%type /= type_grid) return
       if (.not.s%f(id0)%grid%isinit) return
       if (any(s%f(id0)%grid%n /= n)) return
    end if
    if (present(idout)) idout = id0
    ok = .true.

  end function goodfield

  !> Convert a field name to the corresponding integer index.
  module function fieldname_to_idx(s,id) result(fid)
    use tools_io, only: isinteger
    class(system), intent(in) :: s
    character*(*), intent(in) :: id
    integer :: fid

    character(len=:), allocatable :: oid
    integer :: lp
    logical :: ok

    fid = -1
    oid = trim(adjustl(id))
    if (s%fh%iskey(oid)) then
       fid = s%fh%get(oid,fid)
    else
       ! the whole string has to be an integer: an expression that
       ! begins with a number ("2 * $1") is not a field
       lp = 1
       ok = isinteger(fid,oid,lp)
       if (.not.ok .or. lp <= len(oid)) fid = -1
    endif

  end function fieldname_to_idx

  !> Slot of the field integrated by integrable property i: its fid,
  !> or -1 if the field it was defined for is no longer in that slot
  !> (unloaded, or replaced by another field).
  module function propi_field(s,i) result(fid)
    class(system), intent(in) :: s
    integer, intent(in) :: i
    integer :: fid

    fid = s%propi(i)%fid
    if (s%propi(i)%fuid <= 0) return
    if (.not.s%goodfield(fid,uid=s%propi(i)%fuid)) fid = -1

  end function propi_field

  !> Find an open slot for a new field
  module function getfieldnum(s,idwant) result(id)
    use global, only: new_uid
    use fieldmod, only: realloc_field
    use tools_io, only: string
    class(system), intent(inout) :: s
    integer, intent(in), optional :: idwant
    integer :: id

    logical :: found

    id = -1
    if (.not.allocated(s%f)) return

    found = .false.
    if (present(idwant)) then
       ! the slot idwant, if it is free
       if (idwant > s%nf) then
          call realloc_field(s%f,idwant)
          s%nf = idwant
       end if
       if (idwant >= 1) found = .not.s%f(idwant)%isinit
       if (found) id = idwant
    end if
    if (.not.found) then
       do id = 1, s%nf
          if (.not.s%f(id)%isinit) then
             found = .true.
             exit
          end if
       end do
    end if
    if (.not.found) then
       call realloc_field(s%f,s%nf+1)
       s%nf = s%nf + 1
       id = s%nf
    end if
    s%f(id)%uid = new_uid()
    s%f(id)%cuid = new_uid()
    call s%fieldset_changed()

  end function getfieldnum

  !> Copy a field from one slot to another. The copy is a new field
  !> (new unique identifier), unless keepuid and slot id1 holds a
  !> field: then the copy replaces it as the same field (e.g. the same
  !> file read again), and keeps its identifier.
  module subroutine field_copy(s,id0,id1,keepuid)
    use global, only: new_uid
    use fieldmod, only: realloc_field
    use tools_io, only: string
    class(system), intent(inout) :: s
    integer, intent(in) :: id0
    integer, intent(in) :: id1
    logical, intent(in), optional :: keepuid

    integer*8 :: uid

    if (.not.allocated(s%f)) return
    if (.not.s%goodfield(id0)) return
    if (id1 > s%nf) then
       call realloc_field(s%f,id1)
       s%nf = id1
    end if
    uid = new_uid()
    if (present(keepuid)) then
       if (keepuid .and. s%f(id1)%isinit) uid = s%f(id1)%uid
    end if
    if (s%f(id1)%isinit) call s%f(id1)%end()
    s%f(id1) = s%f(id0)
    s%f(id1)%id = id1
    s%f(id1)%uid = uid
    s%f(id1)%cuid = new_uid()
    call s%f(id1)%init_cplist
    call s%fieldset_changed()

  end subroutine field_copy

  !> The set of fields of system s changed (a field loaded, copied,
  !> unloaded, or all of them reset): one more generation of the set
  !> (fieldgen), and new data for the ghost fields, whose values come
  !> from the others (their cuid, the key of the caches of values).
  module subroutine fieldset_changed(s)
    use global, only: new_uid
    use fieldmod, only: type_ghost
    class(system), intent(inout) :: s

    integer :: i

    s%fieldgen = s%fieldgen + 1
    if (.not.allocated(s%f)) return
    do i = lbound(s%f,1), s%nf
       if (s%f(i)%isinit .and. s%f(i)%type == type_ghost) s%f(i)%cuid = new_uid()
    end do

  end subroutine fieldset_changed

  !> Set the options of field id of system s from a SETFIELD-style
  !> string line. The values of the field change (it gets new data,
  !> field%cuid), and so do those of the ghost fields that use it
  !> (fieldset_changed). Callers use this, not field%set_options.
  module subroutine set_field_options(s,id,line,errmsg)
    class(system), intent(inout) :: s
    integer, intent(in) :: id
    character*(*), intent(in) :: line
    character(len=:), allocatable, intent(out) :: errmsg

    call s%f(id)%set_options(line,errmsg)
    call s%fieldset_changed()

    ! keep the options to make the field again (GUI scene files)
    if (len_trim(errmsg) == 0 .and. len_trim(line) > 0) then
       if (allocated(s%f(id)%optcmd)) then
          s%f(id)%optcmd = s%f(id)%optcmd // " " // trim(adjustl(line))
       else
          s%f(id)%optcmd = trim(adjustl(line))
       end if
    end if

  end subroutine set_field_options

  !> Identifier of the data of the field in slot id (field%cuid), or 0
  !> if there is no field there. The key of caches of field values.
  module function field_cuid(s,id) result(cuid)
    class(system), intent(in) :: s
    integer, intent(in) :: id
    integer*8 :: cuid

    cuid = 0
    if (s%goodfield(id)) cuid = s%f(id)%cuid

  end function field_cuid

  !> Point the reference fr to the field in slot id of system s.
  module subroutine field_ref_set(fr,s,id)
    class(field_ref), intent(inout) :: fr
    type(system), intent(in) :: s
    integer, intent(in) :: id

    fr%id = id
    fr%uid = 0
    if (s%goodfield(id)) fr%uid = s%f(id)%uid

  end subroutine field_ref_set

  !> True if the field the reference fr was set to is still in its
  !> slot of system s.
  module function field_ref_ok(fr,s) result(ok)
    class(field_ref), intent(in) :: fr
    type(system), intent(in) :: s
    logical :: ok

    ok = (fr%uid > 0)
    if (ok) ok = s%goodfield(fr%id,uid=fr%uid)

  end function field_ref_ok

  !> The slot in system s of the field the reference fr was set to, or
  !> -1 if it is gone.
  module function field_ref_get(fr,s) result(id)
    class(field_ref), intent(in) :: fr
    type(system), intent(in) :: s
    integer :: id

    id = -1
    if (fr%ok(s)) id = fr%id

  end function field_ref_get

  !> True if the references fr and other point to the same field, by
  !> identifier, as rep_ref (two references to the same empty slot are
  !> the same too).
  module function field_ref_same(fr,other) result(same)
    class(field_ref), intent(in) :: fr
    type(field_ref), intent(in) :: other
    logical :: same

    same = (fr%uid == other%uid .and. (fr%uid > 0 .or. fr%id == other%id))

  end function field_ref_same

  !> Unload a field given by identifier id.
  module subroutine unload_field(s,id)
    class(system), intent(inout) :: s
    integer, intent(in) :: id

    integer :: i, idum, nkeys
    character*255, allocatable :: key(:)

    if (.not.s%isinit) return
    if (.not.allocated(s%f)) return
    if (id < 0 .or. id > s%nf) return
    if (.not.s%f(id)%isinit) return

    call s%f(id)%end()

    nkeys = s%fh%keys()
    allocate(key(nkeys))
    do i = 1, nkeys
       key(i) = s%fh%getkey(i)
    end do

    ! clear all alias referring to this field
    do i = 1, nkeys
       idum = s%fh%get(trim(key(i)),idum)
       if (idum == id) call s%fh%delkey(trim(key(i)))
    end do
    deallocate(key)

    ! if this field was reference, make the reference point to 0
    if (s%iref == id) then
       call s%set_reference(0,.false.)
       s%refset = .false.
    end if
    call s%fieldset_changed()

  end subroutine unload_field

  !> Define fields as integrable. Atomic integrals for these fields
  !> will be calculated in the basins of the reference field.
  module subroutine new_integrable_string(s,line,errmsg)
    use fieldmod, only: type_grid
    use global, only: eval_next
    use tools_io, only: getword, lgetword, equal,&
       isexpression_or_word, string, isinteger, getline, isreal
    use types, only: realloc
    class(system), intent(inout) :: s
    character*(*), intent(in) :: line
    character(len=:), allocatable, intent(out) :: errmsg

    logical :: ok
    integer :: id, lp, lpold, idum, idum3(3), lp2
    character(len=:), allocatable :: word, expr, str
    logical :: useexpr, inpsijchk, inpfachk

    lp=1
    useexpr = .false.
    errmsg = ""
    inpsijchk = .false.
    inpfachk = .false.

    lpold = lp
    word = getword(line,lp)
    id = s%fieldname_to_idx(word)
    if (id < 0) then
       lp = lpold
       ! clear the integrable properties list
       word = lgetword(line,lp)
       if (equal(word,'clear')) then
          call s%set_default_integprop()
          return
       elseif (equal(word,'deloc_sijchk')) then
          inpsijchk = .true.
       elseif (equal(word,'deloc_fachk')) then
          inpfachk = .true.
       else
          lp = lpold
          if (isexpression_or_word(expr,line,lp)) then
             useexpr = .true.
          else
             errmsg = "wrong syntax in INTEGRABLE"
             return
          endif
       end if
    else
       if (.not.s%goodfield(id)) then
          errmsg = "field " // string(id) // " not allocated"
          return
       end if
       str = "$" // string(word)
    end if

    ! add integrable property
    s%npropi = s%npropi + 1
    if (s%npropi > size(s%propi)) &
       call realloc(s%propi,2*s%npropi)
    if (useexpr) then
       s%propi(s%npropi)%used = .true.
       s%propi(s%npropi)%fid = 0
       s%propi(s%npropi)%fuid = 0
       s%propi(s%npropi)%itype = itype_expr
       s%propi(s%npropi)%prop_name = trim(adjustl(expr))
       s%propi(s%npropi)%expr = expr
    elseif (inpsijchk) then
       s%propi(s%npropi)%used = .true.
       s%propi(s%npropi)%fid = -1
       s%propi(s%npropi)%fuid = 0
       s%propi(s%npropi)%itype = itype_deloc_sijchk
       s%propi(s%npropi)%prop_name = "delocsij"
       s%propi(s%npropi)%sijchkfile = getword(line,lp)
    elseif (inpfachk) then
       s%propi(s%npropi)%used = .true.
       s%propi(s%npropi)%fid = -1
       s%propi(s%npropi)%fuid = 0
       s%propi(s%npropi)%itype = itype_deloc_fachk
       s%propi(s%npropi)%prop_name = "delocfa"
       s%propi(s%npropi)%fachkfile = getword(line,lp)
    else
       s%propi(s%npropi)%used = .true.
       s%propi(s%npropi)%fid = id
       s%propi(s%npropi)%fuid = s%f(id)%uid
       s%propi(s%npropi)%itype = itype_f
       s%propi(s%npropi)%prop_name = ""
       s%propi(s%npropi)%lmax = 5
       do while (.true.)
          word = lgetword(line,lp)
          if (equal(word,"f")) then
             s%propi(s%npropi)%itype = itype_f
             str = trim(str) // "#f"
          elseif (equal(word,"fval")) then
             s%propi(s%npropi)%itype = itype_fval
             str = trim(str) // "#fval"
          elseif (equal(word,"gmod")) then
             s%propi(s%npropi)%itype = itype_gmod
             str = trim(str) // "#gmod"
          elseif (equal(word,"lap")) then
             s%propi(s%npropi)%itype = itype_lap
             str = trim(str) // "#lap"
          elseif (equal(word,"lapval")) then
             s%propi(s%npropi)%itype = itype_lapval
             str = trim(str) // "#lapval"
          elseif (equal(word,"multipoles") .or. equal(word,"multipole")) then
             s%propi(s%npropi)%itype = itype_mpoles
             str = trim(str) // "#mpol"
             ok = isinteger(idum,line,lp)
             if (ok) then
                ! (the limits of the spherical harmonics: genylm, tools_math)
                if (idum < 0 .or. idum > 50) then
                   errmsg = "Wrong MULTIPOLES lmax (it must be between 0 and 50)"
                   s%npropi = s%npropi - 1
                   return
                end if
                s%propi(s%npropi)%lmax = idum
             end if
          elseif (equal(word,"deloc")) then
             ok = s%f(id)%type == type_grid
             if (ok) ok = s%f(id)%grid%iswan
             if (ok) then
                s%propi(s%npropi)%itype = itype_deloc_wnr
             else
                s%propi(s%npropi)%itype = itype_deloc_psink
             end if

             ! default options
             str = trim(str) // "#deloca"
             s%propi(s%npropi)%useu = .true.
             s%propi(s%npropi)%sijchk = .true.
             s%propi(s%npropi)%fachk = .true.
             s%propi(s%npropi)%sijrestart = .true.
             s%propi(s%npropi)%wancut = 4d0
             s%propi(s%npropi)%sijchkfile = ""
             s%propi(s%npropi)%fachkfile = ""
             s%propi(s%npropi)%di3 = .false.

             ! process user options
             do while (.true.)
                lp2 = lp
                word = lgetword(line,lp)
                if (equal(word,"nosijchk")) then
                   s%propi(s%npropi)%sijchk = .false.
                else if (equal(word,"nofachk")) then
                   s%propi(s%npropi)%fachk = .false.
                else if (equal(word,"norestart")) then
                   s%propi(s%npropi)%sijrestart = .false.
                else if (equal(word,"wannier")) then
                   s%propi(s%npropi)%itype = itype_deloc_wnr
                else if (equal(word,"psink")) then
                   s%propi(s%npropi)%itype = itype_deloc_psink
                else if (equal(word,"nou")) then
                   s%propi(s%npropi)%useu = .false.
                else if (equal(word,"wancut")) then
                   ok = isreal(s%propi(s%npropi)%wancut,line,lp)
                   if (.not.ok) then
                      errmsg = "Wrong WANCUT value"
                      s%npropi = s%npropi - 1
                      return
                   end if
                else if (equal(word,"di3")) then
                   s%propi(s%npropi)%di3 = .true.
                   s%propi(s%npropi)%di3_atom1 = -1
                   s%propi(s%npropi)%di3_atom2 = (/-1,0,0,0/)
                   ok = isinteger(idum,line,lp)
                   if (ok) then
                      s%propi(s%npropi)%di3_atom1 = idum
                      ok = isinteger(idum,line,lp)
                      if (ok) then
                         s%propi(s%npropi)%di3_atom2(1) = idum
                         ok = isinteger(idum3(1),line,lp)
                         ok = ok .and. isinteger(idum3(2),line,lp)
                         ok = ok .and. isinteger(idum3(3),line,lp)
                         if (ok) s%propi(s%npropi)%di3_atom2(2:4) = idum3
                      end if
                   end if
                else
                   lp = lp2
                   exit
                end if
             end do
          elseif (equal(word,"overlap")) then
             s%propi(s%npropi)%itype = itype_hirshfeld_ovpop
             str = trim(str) // "#ovlp-pop"

             ! default options
             s%propi(s%npropi)%hirsh_show_self_overlaps = .true.
             s%propi(s%npropi)%hirsh_cutoff = 0d0

             ! process user options
             do while (.true.)
                lp2 = lp
                word = lgetword(line,lp)
                if (equal(word,"hide_self_overlaps")) then
                   s%propi(s%npropi)%hirsh_show_self_overlaps = .false.
                else if (equal(word,"output_cutoff")) then
                   ok = isreal(s%propi(s%npropi)%hirsh_cutoff,line,lp)
                   if (.not.ok) then
                      errmsg = "Wrong OUTPUT_CUTOFF value"
                      s%npropi = s%npropi - 1
                      return
                   end if
                else
                   lp = lp2
                   exit
                end if
             end do

          elseif (equal(word,"name")) then
             word = getword(line,lp)
             s%propi(s%npropi)%prop_name = string(word)
          else if (len_trim(word) > 0) then
             errmsg = "Unknown extra keyword in INTEGRABLE"
             s%npropi = s%npropi - 1
             return
          else
             exit
          end if
       end do
       if (trim(s%propi(s%npropi)%prop_name) == "") then
          s%propi(s%npropi)%prop_name = str
       end if
    end if

  end subroutine new_integrable_string

  !> Remove integrable property i from the list.
  module subroutine delete_integprop(s,i)
    class(system), intent(inout) :: s
    integer, intent(in) :: i

    if (i < 1 .or. i > s%npropi) return
    s%propi(i:s%npropi-1) = s%propi(i+1:s%npropi)
    s%npropi = s%npropi - 1

  end subroutine delete_integprop

  !> Define fields as point prop from a command string.
  module subroutine new_pointprop_string(s,line0,errmsg)
    use tools_io, only: getword, lower, equal, string
    use arithmetic, only: fields_in_eval
    use types, only: realloc
    use param, only: mlen
    use iso_c_binding, only: c_loc, c_ptr
    class(system), intent(inout), target :: s
    character*(*), intent(in) :: line0
    character(len=:), allocatable, intent(out) :: errmsg

    logical :: isblank, isstress
    integer :: lp, lp2, n, i
    character(len=:), allocatable :: expr, word, lword, line, aux
    character(len=mlen), allocatable :: idlist(:)
    type(system), pointer :: syl
    logical :: ismore

    ! initialize and get the first word
    errmsg = ""
    lp = 1
    line = line0
    word = getword(line,lp)
    lword = lower(word)

    ! determine if there are more words
    lp2 = lp
    aux = getword(line,lp2)
    ismore = (len_trim(aux) > 0)

    ! check if it is a single-word command: a keyword applies to the
    ! reference field
    isstress = .false.
    if (.not.ismore) then
       if (equal(lword,'clear')) then
          call s%set_default_pointprop()
          return
       elseif (equal(lword,'stress')) then
          lp = 1
          line = "stress(" // string(s%iref) // ")"
          isstress = .true.
       elseif (any(pointprop_keywords == lword)) then
          lp = 1
          line = lword // "(" // string(s%iref) // ")"
       elseif (len_trim(lword) == 0) then
          return
       endif
    end if

    ! Clean up the string
    expr = ""
    isblank = .false.
    do i = lp, len_trim(line)
       if (line(i:i) == " ") then
          if (.not.isblank) then
             expr = expr // line(i:i)
             isblank = .true.
          end if
       elseif (line(i:i) /= """" .and. line(i:i) /= "'") then
          expr = expr // line(i:i)
          isblank = .false.
       endif
    end do
    expr = trim(adjustl(expr))
    if (len_trim(expr) == 0) then
       errmsg = "wrong arithmetic expression or unknown syntax in POINTPROP"
       return
    end if

    ! Determine the fields in the expression, check that they are defined
    if (.not.isstress) then
       syl => s
       call fields_in_eval(expr,errmsg,n,idlist,c_loc(syl))
       if (len_trim(errmsg) > 0) then
          errmsg = errmsg // " in expression: " // expr
          return
       end if
       do i = 1, n
          if (.not.s%goodfield(s%fieldname_to_idx(idlist(i)))) then
             errmsg = "Unknown field in arithmetic expression (POINTPROP)"
             return
          end if
       end do
    end if

    ! Add this pointprop to the list
    s%npropp = s%npropp + 1
    if (.not.allocated(s%propp)) allocate(s%propp(1))
    if (s%npropp > size(s%propp)) &
       call realloc(s%propp,2*s%npropp)
    s%propp(s%npropp)%name = word
    s%propp(s%npropp)%expr = expr
    if (allocated(s%propp(s%npropp)%fused)) deallocate(s%propp(s%npropp)%fused)
    if (isstress) then
       s%propp(s%npropp)%ispecial = 1
       allocate(s%propp(s%npropp)%fused(1))
       s%propp(s%npropp)%nf = 1
       s%propp(s%npropp)%fused(1) = s%iref
    else
       s%propp(s%npropp)%ispecial = 0
       allocate(s%propp(s%npropp)%fused(n))
       s%propp(s%npropp)%nf = n
       do i = 1, n
          s%propp(s%npropp)%fused(i) = s%fieldname_to_idx(idlist(i))
       end do
    end if

    ! Clean up
    if (allocated(idlist)) deallocate(idlist)

  end subroutine new_pointprop_string

  !> Remove point property i from the list of the system.
  module subroutine delete_pointprop(s,i)
    class(system), intent(inout) :: s
    integer, intent(in) :: i

    if (i < 1 .or. i > s%npropp) return
    s%propp(i:s%npropp-1) = s%propp(i+1:s%npropp)
    s%npropp = s%npropp - 1

  end subroutine delete_pointprop

  !> Evaluate an arithmetic expression using the system's fields. If toklist
  !> is given, use the pre-tokenized expression (see pretokenize in the
  !> arithmetic module) instead of parsing expr; this saves the parsing cost
  !> when the same expression is evaluated many times.
  module function system_eval_expression(s,expr,errmsg,x0,toklist)
    use arithmetic, only: eval, token
    use iso_c_binding, only: c_loc
    class(system), intent(inout), target :: s
    character(*), intent(in) :: expr
    character(len=:), allocatable, intent(inout) :: errmsg
    real*8, intent(in), optional :: x0(3)
    type(token), intent(in), optional :: toklist(:)
    real*8 :: system_eval_expression

    type(system), pointer :: syl

    syl => s
    system_eval_expression = eval(expr,errmsg,x0,c_loc(syl),.not.syl%c%ismolecule,toklist)

  end function system_eval_expression

  !> Validate an arithmetic expression by evaluating it at an arbitrary
  !> probe point of the system, close to the first atom. Returns a
  !> non-empty errmsg if the expression is invalid (wrong syntax,
  !> unknown function or field, or a non-finite result at the probe
  !> point).
  module subroutine system_check_expression(s,expr,errmsg)
    class(system), intent(inout), target :: s
    character(*), intent(in) :: expr
    character(len=:), allocatable, intent(out) :: errmsg

    real*8 :: xtest(3), fdum

    ! an arbitrary off-symmetry point: near an atom, where the
    ! densities are not zero (in a molecule, a point of the cell far
    ! from the atoms gives, e.g., log($0) = -Inf)
    real*8, parameter :: xprobe(3) = (/0.109d0,0.217d0,0.313d0/)

    if (s%c%ncel > 0) then
       xtest = s%c%atcel(1)%r + xprobe
    else
       xtest = s%c%x2c(xprobe)
    end if
    fdum = s%eval(expr,errmsg,xtest)

  end subroutine system_check_expression

  !> If all the fields in expression expr are grids of the same size,
  !> return that size in n; otherwise (other field types, different
  !> sizes, or no fields), return n = 0. This is the size of the grid
  !> LOAD AS creates for expr when neither GHOST nor a size is given.
  !> Returns a non-empty errmsg if the fields in expr could not be read.
  module subroutine expression_grid_size(s,expr,n,errmsg)
    use fieldmod, only: type_grid
    use arithmetic, only: fields_in_eval
    use param, only: mlen
    use iso_c_binding, only: c_loc
    class(system), intent(inout), target :: s
    character(*), intent(in) :: expr
    integer, intent(out) :: n(3)
    character(len=:), allocatable, intent(inout) :: errmsg

    integer :: i, nn, idx
    character(len=mlen), allocatable :: idlist(:)
    type(system), pointer :: syl

    n = 0
    syl => s
    call fields_in_eval(expr,errmsg,nn,idlist,c_loc(syl))
    if (len_trim(errmsg) > 0) return

    ! the loop exits early (i <= nn) at the first field that is not
    ! a grid or has a different size
    do i = 1, nn
       if (.not.s%goodfield(key=idlist(i),type=type_grid,idout=idx)) exit
       if (i == 1) n = s%f(idx)%grid%n
       if (any(s%f(idx)%grid%n /= n)) exit
    end do
    if (i <= nn .or. any(n <= 0)) n = 0

  end subroutine expression_grid_size

  !> Calculate the properties of a field or all fields at a point plus
  !> the defined point properties of the system. The properties at
  !> point x0 (crystallographic) are calculated, followed by the value
  !> of all other fields at the point if allfields = .true.  Returns
  !> the properties in res and writes them to the standard output. If
  !> resinput is .true., use the information from the res variable
  !> instead of recalculating it.
  module subroutine propty(s,id,x0,res,resinput,allfields)
    use tools_io, only: uout, ferror, faterr
    use types, only: scalar_value
    class(system), intent(inout) :: s
    integer, intent(in) :: id
    real*8, dimension(:), intent(in) :: x0
    type(scalar_value), intent(inout) :: res
    logical, intent(in) :: resinput
    logical, intent(in) :: allfields

    integer :: i, nitem
    type(propty_item), allocatable :: item(:)
    character(len=:), allocatable :: errmsg

    ! the report, up to the first error, if any
    call s%propty_items(id,x0,res,resinput,allfields,item,nitem,errmsg)
    do i = 1, nitem
       write (uout,'(A)') item(i)%line()
    end do
    ! an interactive session carries on without the rest of the report
    if (len_trim(errmsg) > 0) call ferror("propty",errmsg,faterr,syntax=.true.)

  end subroutine propty

  !> Calculate the properties of field id at point x0 (crystallographic)
  !> plus the defined point properties of the system and, if allfields,
  !> the value of all other fields at the point, as the list of entries
  !> item(1:nitem) of the report written by propty. Returns the
  !> properties of field id in res; if resinput is .true., use the
  !> information from res instead of recalculating it. If the
  !> calculation of an entry fails, errmsg is the reason and the list
  !> stops before that entry; errmsg is empty otherwise.
  module subroutine propty_items(s,id,x0,res,resinput,allfields,item,nitem,errmsg)
    use global, only: cp_hdegen
    use tools_math, only: rsindex
    use tools_io, only: string
    use types, only: scalar_value, field_evaluation_avail, fieldeval_category_f,&
       fieldeval_category_fder1, fieldeval_category_fder2, fieldeval_category_gkin,&
       fieldeval_category_stress, fieldeval_category_spin
    class(system), intent(inout) :: s
    integer, intent(in) :: id
    real*8, dimension(:), intent(in) :: x0
    type(scalar_value), intent(inout) :: res
    logical, intent(in) :: resinput
    logical, intent(in) :: allfields
    type(propty_item), allocatable, intent(inout) :: item(:)
    integer, intent(out) :: nitem
    character(len=:), allocatable, intent(out) :: errmsg

    real*8 :: xp(3), fres, stvec(3,3), stval(3), xrow(3)
    integer :: str, sts
    integer :: i, j
    type(scalar_value) :: res2
    type(field_evaluation_avail) :: request
    character(len=:), allocatable :: lerr, lbl

    nitem = 0
    errmsg = ""
    if (.not.allocated(item)) allocate(item(20))

    ! get the scalar field properties
    xp = s%c%x2c(x0)
    if (.not.resinput) then
       call request%all_basic()
       call s%f(id)%grd(xp,request,res)
    end if

    if (.not.res%valid) then
       call add(propitem_text,propid_none,"Point outside scalar field definition domain.")
    else
       if (res%isnuc) then
          call add(propitem_value,propid_type,"Type ",value="nucleus")
       else
          call add(propitem_value,propid_type,"Type ",value="(" // string(res%r) // "," // string(res%s) // ")")
       end if

       if (res%ev%avail(fieldeval_category_f)) then
          call add(propitem_value,propid_f,"Field value (f)",(/res%f/))
          call add(propitem_value,propid_fval,"Field value, valence (fval)",(/res%fval/))
       end if

       if (res%ev%avail(fieldeval_category_fder1)) then
          call add(propitem_value,propid_gf,"Gradient (grad f)",res%gf)
          call add(propitem_value,propid_gfmod,"Gradient norm (|grad f|)",(/res%gfmod/))
          call add(propitem_value,propid_gfmodval,"Gradient norm, valence",(/res%gfmodval/))
       end if

       if (res%ev%avail(fieldeval_category_gkin)) then
          call add(propitem_value,propid_gkin,"Kinetic energy density (G,tau)",(/res%gkin/))
       end if

       if (res%ev%avail(fieldeval_category_fder2)) then
          call add(propitem_value,propid_lap,"Laplacian (del2 f)",(/res%del2f/))
          call add(propitem_value,propid_lapval,"Laplacian, valence (del2 fval)",(/res%del2fval/))
          call add(propitem_header,propid_hess,"Hessian")
          do j = 1, 3
             xrow = res%hf(j,:)
             call add(propitem_row,propid_hess,"",xrow)
          end do
          call add(propitem_value,propid_hesseval,"Hessian eigenvalues",res%hfeval)
          ! Write ellipticity, if it is a candidate for bond critical point
          if (res%r == 3 .and. res%s == -1 .and..not.res%isnuc) then
             call add(propitem_value,propid_ellip,"Ellipticity (l_1/l_2 - 1)",(/res%hfeval(1)/res%hfeval(2)-1.d0/))
          endif
       end if

       if (res%ev%avail(fieldeval_category_spin)) then
          do j = 1, 2
             lbl = merge("Spin up  ","Spin down",j == 1)
             if (res%ev%avail(fieldeval_category_fder2)) then
                call add(propitem_value,propid_spin,lbl // " field/gradient_norm/laplacian",&
                   (/res%fspin(j),res%gfmodspin(j),res%lapspin(j)/),vector=.true.)
             elseif (res%ev%avail(fieldeval_category_fder1)) then
                call add(propitem_value,propid_spin,lbl // " field/gradient_norm",&
                   (/res%fspin(j),res%gfmodspin(j)/),vector=.true.)
             elseif (res%ev%avail(fieldeval_category_f)) then
                call add(propitem_value,propid_spin,lbl // " field",(/res%fspin(j)/),vector=.true.)
             end if
             if (res%ev%avail(fieldeval_category_gkin)) &
                call add(propitem_value,propid_spingkin,lbl // " kinetic energy density (G)",(/res%gkinspin(j)/))
          end do
       end if

       ! properties at points defined by the user
       do i = 1, s%npropp
          if (s%propp(i)%ispecial == 0) then
             ! ispecial=0 ... use the expression
             fres = s%eval(s%propp(i)%expr,lerr,xp)
             if (len_trim(lerr) > 0) then
                errmsg = "Error evaluating expression: " // trim(lerr)
                return
             end if
             call add(propitem_value,propid_pointprop,string(s%propp(i)%name) // " (" //&
                string(s%propp(i)%expr) // ")",(/fres/),idx=i)
          else
             ! ispecial=1 ... schrodinger stress tensor
             if (res%ev%avail(fieldeval_category_stress)) then
                stvec = res%stress
                call rsindex(stvec,stval,str,sts,CP_hdegen)
                call add(propitem_header,propid_pointprop,"Stress tensor",idx=i)
                do j = 1, 3
                   xrow = res%stress(j,:)
                   call add(propitem_row,propid_pointprop,"",xrow,idx=i)
                end do
                call add(propitem_value,propid_pointprop,"Stress tensor eigenvalues",stval,idx=i)
             else
                errmsg = "Stress tensor cannot be calculated with this scalar field type"
                return
             endif
          end if
       end do
    end if

    ! rest of fields
    if (allfields) then
       call request%field_nder2()
       do i = 0, s%nf
          if (s%goodfield(i) .and. i/=id) then
             call s%f(i)%grd(xp,request,res2)
             if (res2%valid) then
                call add(propitem_value,propid_field,"Field " // string(i) // " (f,|grad|,lap)",&
                   (/res2%f,res2%gfmod,res2%del2f/),idx=i)
             end if
          end if
       end do
    end if

  contains
    !> Add an entry to the list: its kind and property (propid_*), the
    !> label, and the numbers x (in a row of a tensor if the kind is a
    !> row) or else the text value; the index idx of the point property
    !> or the field. Single numbers are written alone, unless vector.
    subroutine add(kind,iprop,label,x,value,idx,vector)
      integer, intent(in) :: kind, iprop
      character(len=*), intent(in) :: label
      real*8, intent(in), optional :: x(:)
      character(len=*), intent(in), optional :: value
      integer, intent(in), optional :: idx
      logical, intent(in), optional :: vector

      type(propty_item), allocatable :: aux(:)
      logical :: vector_

      if (nitem >= size(item,1)) then
         allocate(aux(max(2*nitem,20)))
         aux(1:nitem) = item(1:nitem)
         call move_alloc(aux,item)
      end if
      nitem = nitem + 1
      item(nitem)%kind = kind
      item(nitem)%iprop = iprop
      item(nitem)%idx = 0
      if (present(idx)) item(nitem)%idx = idx
      item(nitem)%label = label
      vector_ = .false.
      if (present(vector)) vector_ = vector
      if (present(x)) then
         item(nitem)%x = x
         if (kind == propitem_row) then
            item(nitem)%value = mrow(x)
         elseif (size(x,1) == 1 .and..not.vector_) then
            item(nitem)%value = string(x(1),'e',decimal=9)
         else
            item(nitem)%value = vec(x)
         end if
      else
         if (allocated(item(nitem)%x)) deallocate(item(nitem)%x)
         allocate(item(nitem)%x(0))
         item(nitem)%value = ""
         if (present(value)) item(nitem)%value = value
      end if

    end subroutine add

    !> The components of x, each followed by two spaces.
    function vec(x) result(vs)
      real*8, intent(in) :: x(:)
      character(len=:), allocatable :: vs

      integer :: k

      vs = ""
      do k = 1, size(x,1)
         vs = vs // string(x(k),'e',decimal=9) // "  "
      end do

    end function vec

    !> A row of a 3x3 tensor: the components, right-justified in
    !> columns, each followed by two spaces.
    function mrow(x) result(vs)
      real*8, intent(in) :: x(:)
      character(len=:), allocatable :: vs

      integer :: k

      vs = ""
      do k = 1, size(x,1)
         vs = vs // string(x(k),'e',decimal=9,length=16,justify=4) // "  "
      end do

    end function mrow

  end subroutine propty_items

  !> The entry it of the report of the properties at a point, as
  !> propty writes it to the output.
  module function propty_item_line(it) result(str)
    class(propty_item), intent(in) :: it
    character(len=:), allocatable :: str

    select case (it%kind)
    case (propitem_header)
       str = "  " // it%label // ":"
    case (propitem_row)
       str = "    " // it%value
    case (propitem_text)
       str = "  " // it%label
    case default
       str = "  " // it%label // ": " // it%value
    end select

  end function propty_item_line

  !> Calculate the value of all integrable properties at the given
  !> position xpos (Cartesian). This routine is thread-safe.
  module subroutine grdall(s,xpos,lprop,pmask)
    use types, only: scalar_value, field_evaluation_avail
    use tools_io, only: ferror, faterr
    class(system), intent(inout) :: s
    real*8, intent(in) :: xpos(3) !< Point (cartesian).
    real*8, intent(out) :: lprop(s%npropi) !< the properties vector.
    logical, intent(in), optional :: pmask(s%npropi) !< properties mask

    type(scalar_value) :: res(0:ubound(s%f,1))
    logical :: fdone(0:ubound(s%f,1)), pmask0(s%npropi)
    integer :: i, id
    character(len=:), allocatable :: errmsg
    type(field_evaluation_avail) :: request

    if (present(pmask)) then
       pmask0 = pmask
    else
       pmask0 = .true.
    end if

    call request%field_nder2()
    lprop = 0d0
    fdone = .false.
    do i = 1, s%npropi
       if (.not.pmask0(i)) cycle
       if (.not.s%propi(i)%used) cycle
       if (s%propi(i)%itype == itype_expr) then
          lprop(i) = s%eval(s%propi(i)%expr,errmsg,xpos)
          if (len_trim(errmsg) > 0) &
             call ferror("grdall","Error evaluating expression: " // trim(errmsg),faterr)
       else
          id = s%propi_field(i)
          if (.not.s%goodfield(id)) cycle
          if (.not.fdone(id).and.s%propi(i)%itype /= itype_v) then
             call s%f(id)%grd(xpos,request,res(id))
             fdone(id) = .true.
          end if

          select case(s%propi(i)%itype)
          case(itype_v)
             lprop(i) = 1
          case(itype_f)
             lprop(i) = res(id)%f
          case(itype_fval)
             lprop(i) = res(id)%fval
          case(itype_gmod)
             lprop(i) = res(id)%gfmod
          case(itype_lap)
             lprop(i) = res(id)%del2f
          case(itype_lapval)
             lprop(i) = res(id)%del2fval
          case(itype_mpoles)
             lprop(i) = res(id)%f
          case(itype_deloc_wnr,itype_deloc_psink,itype_deloc_sijchk,itype_deloc_fachk)
             lprop(i) = res(id)%f
          case default
             cycle
          end select
       end if
    end do

  end subroutine grdall

  !> Try to add the candidate CP x0 to the CP list of field id. Calls
  !> addcp from fieldmod.  Checks if the CP is already known, and
  !> calculates all the relevant information: multiplicity, type,
  !> shell, assoc. nucleus, etc.  Also, updates the complete CP
  !> list. Input x0 in Cartesian. If itype is present, assign itype as
  !> the type of critical bond (-3,-1,1,3).  If discexpr has non-zero
  !> length, discard the critical point if it gives a non-zero value
  !> for this expression. If typeok is present, only accept a CP type
  !> if the corresponding element in typeok is true.
  module subroutine addcp(s,id,x0,discard,cpeps,nuceps,nucepsh,gfnormeps,itype,typeok)
    use tools_io, only: ferror
    use types, only: scalar_value, field_evaluation_avail
    class(system), intent(inout) :: s
    integer, intent(in) :: id
    real*8, intent(in) :: x0(3) !< Position of the CP, in Cartesian coordinates
    type(discard_cp_expr), allocatable, intent(in) :: discard(:) !< Discard expressions
    real*8, intent(in) :: cpeps !< Discard CPs closer than cpeps from other CPs
    real*8, intent(in) :: nuceps !< Discard CPs closer than nuceps from nuclei
    real*8, intent(in) :: nucepsh !< Discard CPs closer than nucepsh from hydrogen
    real*8, intent(in) :: gfnormeps !< Discard CPs with gradient norm higher than this value
    integer, intent(in), optional :: itype !< Force a CP type (useful in grids)
    logical, intent(in), optional :: typeok(4) !< Filter out by CP type

    real*8 :: fval
    logical :: ok
    character(len=:), allocatable :: errmsg
    type(scalar_value) :: res
    integer :: idx, i
    type(field_evaluation_avail) :: request

    ! if discard expression is on
    if (allocated(discard)) then
       ! pre-filter by type here
       call request%field_nder2()
       call s%f(id)%grd(x0,request,res)
       idx = (res%s+5)/2
       if (present(typeok)) then
          if (.not.typeok(idx)) return
       end if

       ! apply the discard expressions
       do i = 1, size(discard,1)
          if (discard(i)%typeok(idx)) then
             fval = s%eval(discard(i)%s,errmsg,x0)
             if (len_trim(errmsg) > 0) return
             ok = (abs(fval) < 1d-30)
             if (.not.ok) return
          end if
       end do
    end if

    ! add the CP and write down the info
    call s%f(id)%addcp(x0,cpeps,nuceps,nucepsh,gfnormeps,itype,typeok)

  end subroutine addcp

end submodule proc
