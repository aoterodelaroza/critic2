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

! Driver routines for structural calculations
submodule (struct_drivers) proc
  implicit none

  !xx! private routines
  ! subroutine struct_comparevc_vcpwdf(s,line)
  ! subroutine struct_comparevc_vcgpwdf(s,line)
  ! subroutine xrpd_print_kernel_info(prefix,alpha,sigma,lambda,th2,p)

contains

  !xx! top-level routines

  !> Parse the input of the crystal keyword (line) and return an
  !> initialized crystal c. mol0=1, interpret the structure as a
  !> molecule; mol0=0, a crystal, mol0=-1, guess. If allownofile
  !> allow the program to read the following input lines to parse
  !> the crystal/molecule environment.
  module subroutine struct_crystal_input(line,mol0,allownofile,verbose,s0,cr0,seed0)
    use systemmod, only: system
    use crystalmod, only: crystal
    use param, only: isformat_r_cif, isformat_r_shelx, isformat_r_f21,&
       isformat_r_cube, isformat_r_bincube, isformat_r_struct, isformat_r_abinit,&
       isformat_r_elk, isformat_r_fploout,&
       isformat_r_qein, isformat_r_qeout, isformat_r_crystal, isformat_r_xyz, isformat_r_gjf,&
       isformat_r_wfn, isformat_r_wfx, isformat_r_fchk, isformat_r_molden,&
       isformat_r_gaussian, isformat_r_siesta, isformat_r_xsf, isformat_r_gen,&
       isformat_r_vasp, isformat_r_pwc, isformat_r_axsf, isformat_r_dat,&
       isformat_r_pgout, isformat_r_orca, isformat_r_dmain, isformat_r_aimsin,&
       isformat_r_aimsout, isformat_r_tinkerfrac, isformat_r_castepcell,&
       isformat_r_castepgeom, isformat_r_mol2, isformat_r_pdb, isformat_r_zmat,&
       isformat_r_sdf, isformat_r_magres, isformat_r_alamode, isformat_r_castepphonon,&
       isformat_r_akaikkr, isformat_r_xband, isformat_r_gulpin, isformat_r_gulpout,&
       isformat_r_fdf, isformat_r_dgrid, isformat_r_unknown
    use crystalseedmod, only: crystalseed, struct_detect_read_format,&
       struct_detect_ismol
    use global, only: doguess, iunit, dunit0, rborder_def, eval_next
    use tools_io, only: getword, equal, ferror, faterr, zatguess, lgetword,&
       string, uin, isinteger, isreal, lower
    use types, only: realloc
    character*(*), intent(in) :: line
    integer, intent(in) :: mol0
    logical, intent(in) :: allownofile
    logical, intent(in) :: verbose
    type(system), intent(inout), optional :: s0
    type(crystal), intent(inout), optional :: cr0
    type(crystalseed), intent(inout), optional :: seed0

    integer :: lp, lp2, istruct
    character(len=:), allocatable :: word, word2, lword, subline
    integer :: i, nn, isformat, id
    real*8 :: rborder, raux, xnudge
    logical :: docube, ok, ismol, mol, hastypes, readtypes
    type(crystalseed) :: seed
    character(len=:), allocatable :: errmsg

    ! read and parse
    lp=1
    word = getword(line,lp)

    ! detect the format for this file; see if we the user is forcing a particular format
    lword = lower(word)
    isformat = isformat_r_unknown
    if (equal(lword,'cif')) then
       isformat = isformat_r_cif
    elseif (equal(lword,'shelx')) then
       isformat = isformat_r_shelx
    elseif (equal(lword,'21')) then
       isformat = isformat_r_f21
    elseif (equal(lword,'cube')) then
       isformat = isformat_r_cube
    elseif (equal(lword,'bincube')) then
       isformat = isformat_r_bincube
    elseif (equal(lword,'wien')) then
       isformat = isformat_r_struct
    elseif (equal(lword,'abinit')) then
       isformat = isformat_r_abinit
    elseif (equal(lword,'elk')) then
       isformat = isformat_r_elk
    elseif (equal(lword,'qe_in')) then
       isformat = isformat_r_qein
    elseif (equal(lword,'qe_out')) then
       isformat = isformat_r_qeout
    elseif (equal(lword,'crystal')) then
       isformat = isformat_r_crystal
    elseif (equal(lword,'fplo')) then
       isformat = isformat_r_fploout
    elseif (equal(lword,'xyz')) then
       isformat = isformat_r_xyz
    elseif (equal(lword,'gjf').or.equal(lword,'com')) then
       isformat = isformat_r_gjf
    elseif (equal(lword,'zmat')) then
       isformat = isformat_r_zmat
    elseif (equal(lword,'wfn')) then
       isformat = isformat_r_wfn
    elseif (equal(lword,'wfx')) then
       isformat = isformat_r_wfx
    elseif (equal(lword,'fchk')) then
       isformat = isformat_r_fchk
    elseif (equal(lword,'molden')) then
       isformat = isformat_r_molden
    elseif (equal(lword,'gaussian')) then
       isformat = isformat_r_gaussian
    elseif (equal(lword,'siesta')) then
       isformat = isformat_r_siesta
    elseif (equal(lword,'fdf')) then
       isformat = isformat_r_fdf
    elseif (equal(lword,'cell')) then
       isformat = isformat_r_castepcell
    elseif (equal(lword,'phonon')) then
       isformat = isformat_r_castepphonon
    elseif (equal(lword,'geom')) then
       isformat = isformat_r_castepgeom
    elseif (equal(lword,'xsf')) then
       isformat = isformat_r_xsf
    elseif (equal(lword,'gen')) then
       isformat = isformat_r_gen
    elseif (equal(lword,'vasp')) then
       isformat = isformat_r_vasp
    elseif (equal(lword,'pwc')) then
       isformat = isformat_r_pwc
    elseif (equal(lword,'axsf')) then
       isformat = isformat_r_axsf
    elseif (equal(lword,'dat')) then
       isformat = isformat_r_dat
    elseif (equal(lword,'pgout')) then
       isformat = isformat_r_pgout
    elseif (equal(lword,'orca')) then
       isformat = isformat_r_orca
    elseif (equal(lword,'dmain')) then
       isformat = isformat_r_dmain
    elseif (equal(lword,'fhiaims_in')) then
       isformat = isformat_r_aimsin
    elseif (equal(lword,'fhiaims_out')) then
       isformat = isformat_r_aimsout
    elseif (equal(lword,'fhiaims_dgrid')) then
       isformat = isformat_r_dgrid
    elseif (equal(lword,'frac')) then
       isformat = isformat_r_tinkerfrac
    elseif (equal(lword,'mol2')) then
       isformat = isformat_r_mol2
    elseif (equal(lword,'pdb')) then
       isformat = isformat_r_pdb
    elseif (equal(lword,'sdf')) then
       isformat = isformat_r_sdf
    elseif (equal(lword,'magres')) then
       isformat = isformat_r_magres
    elseif (equal(lword,'alamode')) then
       isformat = isformat_r_alamode
    elseif (equal(lword,'akaikkr')) then
       isformat = isformat_r_akaikkr
    elseif (equal(lword,'xband')) then
       isformat = isformat_r_xband
    elseif (equal(lword,'gulp_in')) then
       isformat = isformat_r_gulpin
    elseif (equal(lword,'gulp_out')) then
       isformat = isformat_r_gulpout
    end if
    if (isformat /= isformat_r_unknown) then
       word = getword(line,lp)
    else
       call struct_detect_read_format(word,isformat)
    end if
    call struct_detect_ismol(word,isformat,ismol)
    subline = line(lp:)
    word2 = getword(line,lp)
    if (len_trim(word2) == 0) word2 = " "

    ! optional structure index (multi-structure output files); 0 = last
    lp2 = 1
    ok = isinteger(istruct,word2,lp2)
    if (.not.ok) istruct = 0

    ! is this a crystal or a molecule?
    if (mol0 == 1) then
       mol = .true.
    elseif (mol0 == 0) then
       mol = .false.
    elseif (mol0 == -1) then
       mol = ismol
    else
       call ferror("struct_crystal_input","unknown mol0",faterr)
    end if
    docube = .false.
    rborder = rborder_def
    id = 0
    lp2=1
    if (ismol) then
       do while(.true.)
          if (equal(word2,'cubic').or.equal(word2,'cube')) then
             docube = .true.
          elseif (equal(word2,'id')) then
             word2 = lgetword(line,lp)
             if (.not.isinteger(id,word2)) then
                call ferror('struct_crystal_input','Wrong ID in sdf/mol input',faterr,line,syntax=.true.)
                return
             end if
          elseif (eval_next(raux,word2,lp2)) then
             rborder = raux / dunit0(iunit)
          elseif (len_trim(word2) > 1) then
             if (isformat == isformat_r_mol2) then
                exit
             else
                call ferror('struct_crystal_input','Unknown extra keyword',faterr,line,syntax=.true.)
                return
             end if
          else
             exit
          end if
          lp2 = 1
          word2 = lgetword(line,lp)
       end do
    end if

    ! build the seed
    errmsg = ""
    if (isformat == isformat_r_cif) then
       call seed%read_cif(word,word2,mol,errmsg)

    elseif (isformat == isformat_r_mol2) then
       call seed%read_mol2(word,rborder,docube,word2,errmsg)

    elseif (isformat == isformat_r_sdf) then
       call seed%read_sdf(word,rborder,docube,errmsg,id)

    elseif (isformat == isformat_r_magres) then
       call seed%read_magres(word,mol,errmsg)

    elseif (isformat == isformat_r_alamode) then
       call seed%read_alamode(word,mol,errmsg)

    elseif (isformat == isformat_r_akaikkr) then
       call seed%read_akaikkr(word,mol,errmsg)

    elseif (isformat == isformat_r_xband) then
       call seed%read_xband(word,mol,errmsg)

    elseif (isformat == isformat_r_shelx) then
       call seed%read_shelx(word,mol,errmsg)

    elseif (isformat == isformat_r_f21) then
       call seed%read_f21(word,mol,errmsg)

    elseif (isformat == isformat_r_cube) then
       call seed%read_cube(word,mol,errmsg)

    elseif (isformat == isformat_r_bincube) then
       call seed%read_bincube(word,mol,errmsg)

    elseif (isformat == isformat_r_struct) then
       call seed%read_wien(word,mol,errmsg)

    elseif (isformat == isformat_r_vasp) then
       call seed%read_vasp(word,mol,hastypes,errmsg)
       if (.not.hastypes) then
          if (index(word2,'POTCAR') > 0) then
             call seed%read_potcar(word2,errmsg)
             readtypes = .true.
          else
             seed%nspc = 0
             allocate(seed%spc(2))
             do while(.true.)
                nn = zatguess(word2)
                if (nn >= 0) then
                   seed%nspc = seed%nspc + 1
                   if (seed%nspc > size(seed%spc,1)) &
                      call realloc(seed%spc,2*seed%nspc)
                   seed%spc(seed%nspc)%name = string(word2)
                   seed%spc(seed%nspc)%z = zatguess(word2)
                else
                   if (len_trim(word2) > 0) then
                      call ferror('struct_crystal_input','Unknown atom type in CRYSTAL',faterr,line,syntax=.true.)
                      return
                   end if
                   exit
                end if
                word2 = getword(line,lp)
             end do
          end if
          if (seed%nspc == 0) then
             errmsg = "Atom types not found (use POTCAR or give atom types after structure file)"
          else
             do i = 1, seed%nat
                seed%atname(i) = seed%spc(seed%is(i))%name
             end do
          end if
          call realloc(seed%spc,seed%nspc)
       end if

    elseif (isformat == isformat_r_abinit) then
       call seed%read_abinit(word,mol,errmsg)

    elseif (isformat == isformat_r_elk) then
       call seed%read_elk(word,mol,errmsg)

    elseif (isformat == isformat_r_qeout) then
       call seed%read_qeout(word,mol,istruct,errmsg)

    elseif (isformat == isformat_r_gulpin) then
       call seed%read_gulpin(word,mol,istruct,errmsg)

    elseif (isformat == isformat_r_gulpout) then
       call seed%read_gulpout(word,mol,istruct,errmsg)

    elseif (isformat == isformat_r_crystal) then
       call seed%read_crystalout(word,mol,errmsg)

    elseif (isformat == isformat_r_fploout) then
       call seed%read_fploout(word,mol,errmsg)

    elseif (isformat == isformat_r_qein) then
       call seed%read_qein(word,mol,errmsg)

    elseif (isformat == isformat_r_wfn.or.&
       isformat == isformat_r_wfx.or.isformat == isformat_r_fchk.or.&
       isformat == isformat_r_molden.or.isformat == isformat_r_gaussian.or.&
       isformat == isformat_r_dat.or.isformat == isformat_r_pgout.or.&
       isformat == isformat_r_orca.or.isformat == isformat_r_gjf.or.&
       isformat == isformat_r_zmat) then
       call seed%read_mol(word,isformat,rborder,docube,errmsg)

    elseif (isformat == isformat_r_xyz) then
       call seed%read_xyz(word,mol,rborder,docube,errmsg)

    elseif (isformat == isformat_r_pdb) then
       call seed%read_pdb(word,mol,errmsg)

    elseif (isformat == isformat_r_siesta) then
       call seed%read_siesta(word,mol,errmsg)

    elseif (isformat == isformat_r_fdf) then
       call seed%read_fdf(word,mol,errmsg)

    elseif (isformat == isformat_r_castepcell) then
       call seed%read_castep_cell(word,mol,errmsg)

    elseif (isformat == isformat_r_castepphonon) then
       call seed%read_castep_phonon(word,mol,errmsg)

    elseif (isformat == isformat_r_castepgeom) then
       call seed%read_castep_geom(word,mol,errmsg)

    elseif (isformat == isformat_r_xsf) then
       call seed%read_xsf(word,rborder,docube,errmsg)
       if (mol0 /= -1) &
          seed%ismolecule = mol

    elseif (isformat == isformat_r_gen) then
       call seed%read_dftbp(word,rborder,docube,errmsg)
       if (mol0 /= -1) &
          seed%ismolecule = mol

    elseif (isformat == isformat_r_pwc) then
       call seed%read_pwc(word,mol,errmsg)
       if (mol0 /= -1) &
          seed%ismolecule = mol

    elseif (isformat == isformat_r_axsf) then
       istruct = 1
       xnudge = 0d0

       lp2 = 1
       ok = isinteger(nn,word2,lp2)
       if (ok) then
          istruct = nn
          word2 = getword(line,lp)
          lp2 = 1
          ok = isreal(raux,word2,lp2)
          if (ok) xnudge = raux
       end if

       call seed%read_axsf(word,istruct,xnudge,rborder,docube,errmsg)
       if (mol0 /= -1) &
          seed%ismolecule = mol

    elseif (isformat == isformat_r_dmain) then
       call seed%read_dmain(word,mol,errmsg)

    elseif (isformat == isformat_r_aimsin) then
       call seed%read_aimsin(word,mol,rborder,docube,errmsg)

    elseif (isformat == isformat_r_dgrid) then
       call seed%read_dgrid(word,mol,rborder,docube,errmsg)

    elseif (isformat == isformat_r_aimsout) then
       call seed%read_aimsout(word,mol,rborder,docube,errmsg)

    elseif (isformat == isformat_r_tinkerfrac) then
       call seed%read_tinkerfrac(word,mol,errmsg)

    else if (equal(lower(word),'library')) then
       call seed%read_library(subline,ok,mol=mol)
       if (.not.ok) return

    else if (len_trim(word) < 1) then
       if (.not.allownofile) then
          call ferror('struct_crystal_input','Attempted to parse CRYSTAL/MOLECULE but allownofile=.true.',faterr,syntax=.true.)
          return
       end if

       if (.not.mol) then
          call seed%parse_crystal_env(uin,ok)
          if (.not.ok) return
       else
          call seed%parse_molecule_env(uin,ok)
          if (.not.ok) return
       endif
    else
       call ferror('struct_crystal_input','unrecognized file format',faterr,line,syntax=.true.)
       return
    end if
    if (len_trim(errmsg) > 0) then
       call ferror('struct_crystal_input',errmsg,faterr,line,syntax=.true.)
       return
    end if

    ! handle the doguess option
    if (.not.seed%ismolecule) then
       if (doguess == 0) then
          seed%findsym = 0
       elseif (doguess == 1 .and. seed%havesym == 0) then
          seed%findsym = 1
       end if
    end if

    if (present(s0)) then
       call s0%new_from_seed(seed,errmsg)
       if (len_trim(errmsg) > 0) then
          call ferror('struct_crystal_input',errmsg,faterr,line,syntax=.true.)
          return
       end if
       if (verbose) &
          call s0%report(.true.,.true.,.true.,.true.,.true.,.true.,.false.)
    end if
    if (present(cr0)) then
       call cr0%struct_new(seed,errmsg)
       if (len_trim(errmsg) > 0) then
          call ferror('struct_crystal_input',errmsg,faterr,line,syntax=.true.)
          return
       end if
       if (verbose) &
          call cr0%report(.true.,.true.)
    end if
    if (present(seed0)) then
       seed0 = seed
    end if

  end subroutine struct_crystal_input

  !> Clear the symmetry in the system.
  module subroutine struct_sym(s,line,verbose)
    use iso_c_binding, only: c_double
    use spglib, only: SpglibDataset, spg_standardize_cell
    use global, only: symprec
    use tools_math, only: matinv
    use tools_io, only: uout, lgetword, equal, isinteger, ferror, faterr, string
    type(system), intent(inout) :: s
    character*(*), intent(in) :: line
    logical, intent(in) :: verbose

    character(len=:), allocatable :: word, errmsg
    integer :: lp, i, idx, ndel
    real*8 :: osp
    type(SpglibDataset) :: spg
    real*8 :: x0(3,3)
    logical :: isempty
    logical, allocatable :: del(:)

    real*8, parameter :: spmin = 1d-10
    real*8, parameter :: factor = 10d0

    ! header
    write (uout,'("* SYM: manipulation of the crystal symmetry.")')
    write (uout,*)

    ! no molecules here
    if (s%c%ismolecule) then
       call ferror('struct_sym','Symmetry not available in a MOLECULE',faterr,line,syntax=.true.)
       return
    end if

    ! parse the input
    isempty = .false.
    lp = 1
    word = lgetword(line,lp)
    if (equal(word,'clear')) then
       write (uout,'("+ CLEAR the symmetry for this crystal structure.")')
       call s%clearsym()

    elseif (equal(word,'recalc')) then
       write (uout,'("+ RECALCULATE the symmetry operations.")')
       call s%c%calcsym(.false.,errmsg)
       if (len_trim(errmsg) > 0) &
          call ferror("struct_sym","spglib: "//errmsg,faterr)

    elseif (equal(word,'delete')) then
       write (uout,'("+ DELETE symmetry operations, reducing to a subgroup.")')
       allocate(del(s%c%neqv))
       del = .false.
       ndel = 0
       do while (isinteger(idx,line,lp))
          if (idx >= 1 .and. idx <= s%c%neqv) then
             del(idx) = .true.
             ndel = ndel + 1
          end if
       end do
       if (ndel == 0) then
          call ferror('struct_sym','SYM DELETE needs a list of operation indices',faterr,line,syntax=.true.)
          return
       end if
       call s%c%reduce_symmetry(del,errmsg)
       if (len_trim(errmsg) > 0) &
          call ferror("struct_sym","reduce_symmetry: "//errmsg,faterr)

    elseif (equal(word,'analysis')) then
       write (uout,'("+ ANALYSIS of the crystal symmetry.")')
       write (uout,*)
       osp = symprec

       write (uout,'("# Sym.Prec. Space group")')
       symprec = spmin / factor
       do i = 1, 11
          symprec = symprec * factor
          call s%c%spglib_wrap(spg,.false.,errmsg)
          if (len_trim(errmsg) > 0) exit
          write (uout,'(1p,"  ",A,A," ","(",A,")")') string(symprec,'e',10,2), string(spg%international_symbol), &
             string(spg%spacegroup_number)
       end do
       write (uout,*)
       symprec = osp
       return ! do not clear the fields or re-write the structure

    elseif (equal(word,'refine')) then
       x0 = s%c%cell_standard(.false.,.false.,.true.,errmsg=errmsg)
       if (len_trim(errmsg) > 0) then
          call ferror('struct_sym',errmsg,faterr,line,syntax=.true.)
          return
       end if

    elseif (equal(word,'wholemols')) then
       if (.not.s%c%ismol3d) then
          call ferror('struct_sym','Cannot apply WHOLEMOLS to a non-molecular crystal',faterr,line,syntax=.true.)
          return
       end if
       call s%c%wholemols(errmsg)
       if (len_trim(errmsg) > 0) then
          call ferror('struct_sym',errmsg,faterr,line,syntax=.true.)
          return
       end if

    else
       isempty = .true.
       call s%c%struct_report_symmetry()
    end if

    ! clear the fields and report the new structure
    if (.not.isempty) then
       call s%reset_fields()
       if (verbose) &
          call s%report(.true.,.true.,.true.,.true.,.true.,.true.,.false.)
    end if

  end subroutine struct_sym

  ! Write the crystal structure to a file. If usexyznames, use the
  ! atom names when writing an xyz file.
  module subroutine struct_write(s,line,usexyznames)
    use systemmod, only: system
    use crystalmod, only: struct_detect_write_format
    use global, only: eval_next, dunit0, iunit
    use tools_io, only: getword, equal, lower, lgetword, ferror, faterr, uout, &
       string, isreal, splitext
    use param, only: isformat_w_unknown, isformat_w_xyz, isformat_w_gjf, isformat_w_cml,&
       isformat_w_gaussian_periodic, isformat_w_qein, isformat_w_aimsin, isformat_w_vasp,&
       isformat_w_abinit, isformat_w_tessel, isformat_w_critic, isformat_w_crystal,&
       isformat_w_shelx, isformat_w_octave, isformat_w_dcpdb, isformat_w_gulp,&
       isformat_w_siesta_struct, isformat_w_tinkerfrac, isformat_w_pdb, isformat_w_castepcell,&
       isformat_w_alamode, isformat_write_usesym, isformat_write_userk, isformat_write_is3d
    type(system), intent(inout) :: s
    character*(*), intent(in) :: line
    logical, intent(in) :: usexyznames

    character(len=:), allocatable :: word, wext, file, wroot, fmtname, errmsg
    integer :: lp, ix(3), lp2, lpaux, iaux, nmer, isformat, i2, i3
    logical :: doborder, molmotif, dosym, docell, domolcell, ok, is3d, hasrk
    logical :: onemotif, environ, lnmer, doexternal, cartesian, usefrag
    real*8 :: rsph, xsph(3), rcub, xcub(3), renv, rkaux
    real*8, allocatable :: rk

    ! file name, extension and format
    lp = 1
    file = getword(line,lp)
    call splitext(file,wroot,wext)
    wext = lower(wext)
    call struct_detect_write_format(file,isformat)
    if (isformat == isformat_w_unknown) then
       call ferror('struct_write','unrecognized file format',faterr,line,syntax=.true.)
       return
    end if
    is3d = isformat_write_is3d(isformat)
    hasrk = isformat_write_userk(isformat)
    fmtname = format_name()

    ! defaults
    doborder = .false.
    lnmer = .false.
    onemotif = .false.
    molmotif = .false.
    environ = .false.
    docell = .false.
    domolcell = .false.
    dosym = .true.
    doexternal = .false.
    cartesian = .false.
    nmer = 1
    ix = 1
    rsph = -1d0
    xsph = 0d0
    rcub = -1d0
    xcub = 0d0
    renv = 0d0

    ! parse the options. The fragment options (BORDER, SPHERE, CUBE,
    ! MOLMOTIF, ONEMOTIF, ENVIRON, NMER, ix iy iz, CELL, MOLCELL) are
    ! accepted for every format; the rest only for the formats that
    ! use them.
    ! rk (k-point length) is allocated only if given, so that it is
    ! absent in the calls below otherwise.
    do while(.true.)
       word = lgetword(line,lp)
       lp2 = 1
       if (equal(word,'border')) then
          doborder = .true.
       elseif (equal(word,'onemotif')) then
          onemotif = .true.
       elseif (equal(word,'molmotif')) then
          molmotif = .true.
       elseif (equal(word,'environ')) then
          environ = .true.
          ok = eval_next(renv,line,lp)
          if (.not.ok) then
             call ferror('struct_write','incorrect ENVIRON',faterr,line,syntax=.true.)
             return
          end if
          renv = renv / dunit0(iunit)
       elseif (equal(word,'nmer')) then
          lnmer = .true.
          ok = eval_next(nmer,line,lp)
          if (.not.ok) then
             call ferror('struct_write','incorrect NMER',faterr,line,syntax=.true.)
             return
          end if
       elseif (equal(word,'sphere')) then
          ok = eval_next(rsph,line,lp)
          ok = ok .and. eval_next(xsph(1),line,lp)
          if (ok) then
             ok = ok .and. eval_next(xsph(2),line,lp)
             ok = ok .and. eval_next(xsph(3),line,lp)
             if (.not.ok) then
                call ferror('struct_write','incorrect WRITE SPHERE syntax',faterr,line,syntax=.true.)
                return
             end if
          else
             xsph = 0d0
          end if
          ! convert units and coordinates
          rsph = rsph / dunit0(iunit)
          if (s%c%ismolecule) then
             xsph = xsph / dunit0(iunit) - s%c%molx0
             xsph = s%c%c2x(xsph)
          endif
       elseif (equal(word,'cube')) then
          ok = eval_next(rcub,line,lp)
          ok = ok .and. eval_next(xcub(1),line,lp)
          if (ok) then
             ok = ok .and. eval_next(xcub(2),line,lp)
             ok = ok .and. eval_next(xcub(3),line,lp)
             if (.not.ok) then
                call ferror('struct_write','incorrect WRITE CUBE syntax',faterr,line,syntax=.true.)
                return
             end if
          else
             xcub = 0d0
          end if
          ! convert units and coordinates
          rcub = rcub / dunit0(iunit)
          if (s%c%ismolecule) then
             xcub = xcub / dunit0(iunit) - s%c%molx0
             xcub = s%c%c2x(xcub)
          endif
       elseif (equal(word,'cell')) then
          ! only has an effect in 3D models
          docell = .true.
       elseif (equal(word,'molcell')) then
          domolcell = .true.
       elseif (isformat_write_usesym(isformat) .and. (equal(word,'nosym').or.equal(word,'nosymm'))) then
          dosym = .false.
       elseif (isformat == isformat_w_crystal .and. equal(word,'external')) then
          doexternal = .true.
       elseif (isformat == isformat_w_aimsin .and. equal(word,'cartesian')) then
          cartesian = .true.
       elseif (equal(word,'primitive')) then
          ! accepted and ignored (legacy)
       elseif (hasrk .and. isreal(rkaux,word)) then
          ! for the formats that write a k-point grid, a single number
          ! is the k-point length and three numbers are ix iy iz
          lpaux = lp
          ok = eval_next(i2,line,lpaux)
          ok = ok .and. eval_next(i3,line,lpaux)
          if (ok) then
             ix = (/nint(rkaux),i2,i3/)
             lp = lpaux
          elseif (rkaux <= 0d0) then
             call ferror('struct_write','incorrect WRITE rklength',faterr,line,syntax=.true.)
             return
          else
             rk = rkaux
          end if
       elseif (eval_next(iaux,word,lp2)) then
          ix(1) = iaux
          ok = eval_next(ix(2),line,lp)
          ok = ok .and. eval_next(ix(3),line,lp)
          if (.not.ok) then
             call ferror('struct_write','incorrect WRITE syntax',faterr,line,syntax=.true.)
             return
          end if
       elseif (len_trim(word) > 0) then
          call ferror('struct_write','Unknown extra keyword or keyword not allowed for this format: ' // &
             trim(word),faterr,line,syntax=.true.)
          return
       else
          exit
       end if
    end do
    if ((onemotif.and.environ).or.(onemotif.and.molmotif).or.(molmotif.and.environ)) then
       call ferror('struct_write','Only one of onemotif, molmotif, environ is allowed',&
          faterr,line,syntax=.true.)
       return
    end if
    usefrag = doborder .or. onemotif .or. molmotif .or. environ .or. lnmer .or.&
       rsph > 0d0 .or. rcub > 0d0 .or. any(ix /= 1)

    ! header (the fort.34 file is written for crystals only)
    if (.not.lnmer) then
       write (uout,'("* WRITE ",A," file: ",A)') fmtname, string(file)
    else
       if (len(wext) > 0) then
          write (uout,'("* WRITE ",A," files: ",A,"_*.",A)') fmtname, string(wroot), trim(wext)
       else
          write (uout,'("* WRITE ",A," files: ",A,"_*")') fmtname, string(wroot)
       end if
    end if
    if (doexternal .and. .not.usefrag .and. .not.s%c%ismolecule) &
       write (uout,'(/"+ WRITE fort.34 file: ",A)') wroot // ".fort.34"

    ! write the file(s)
    if (is3d) then
       ! 3D models handle the fragment options themselves
       call s%c%write_3dmodel(file,wext,ix,doborder,onemotif,molmotif,&
          docell,domolcell,rsph,xsph,rcub,xcub)
    elseif (usefrag .or. isformat == isformat_w_xyz .or. isformat == isformat_w_gjf .or.&
       isformat == isformat_w_cml) then
       ! fragment(s) of the structure in any format
       call s%c%write_mol(file,isformat,ix,doborder,onemotif,molmotif,environ,renv,&
          lnmer,nmer,rsph,xsph,rcub,xcub,usexyznames,rklength0=rk,nosym0=.not.dosym,&
          cartesian0=cartesian,verbose0=.true.,external0=doexternal)
    else
       ! the whole structure
       call s%c%write_any_file(file,errmsg,iwformat=isformat,rklength=rk,nosym=.not.dosym,&
          cartesian=cartesian,verbose=.true.,external=doexternal)
       if (len_trim(errmsg) > 0) then
          call ferror('struct_write',errmsg,faterr,line,syntax=.true.)
          return
       end if
    end if
    write (uout,*)

  contains
    !> Name of the format for the output header: the extension unless
    !> the format has a customary name.
    function format_name() result(nm)
      character(len=:), allocatable :: nm

      select case (isformat)
      case (isformat_w_gaussian_periodic)
         nm = 'Gaussian'
      case (isformat_w_qein)
         nm = 'espresso'
      case (isformat_w_aimsin)
         nm = 'FHIaims'
      case (isformat_w_castepcell)
         nm = 'CASTEP cell'
      case (isformat_w_vasp)
         nm = 'VASP'
      case (isformat_w_abinit)
         nm = 'abinit'
      case (isformat_w_alamode)
         nm = 'alamode'
      case (isformat_w_tessel)
         nm = 'tess'
      case (isformat_w_critic)
         nm = 'critic2 input'
      case (isformat_w_crystal)
         nm = 'crystal'
      case (isformat_w_shelx)
         nm = 'res'
      case (isformat_w_octave)
         nm = 'escher'
      case (isformat_w_dcpdb)
         nm = 'db'
      case (isformat_w_gulp)
         nm = 'gulp'
      case (isformat_w_siesta_struct)
         nm = 'STRUCT_IN'
      case (isformat_w_tinkerfrac)
         nm = 'TINKER frac'
      case (isformat_w_pdb)
         nm = 'PDB'
      case default
         nm = trim(wext)
      end select

    end function format_name
  end subroutine struct_write

  ! Write multiple structures to several files.
  module subroutine struct_write_bulk(s,line0)
    use crystalmod, only: crystal, bulk_rattle_seeds
    use dynamics, only: bulk_md_seeds
    use crystalseedmod, only: crystalseed
    use systemmod, only: system
    use energy, only: ff_name_to_backend
    use tools_io, only: getline, uin, ucopy, lgetword, ferror, faterr, getword, equal,&
       string
    use global, only: fileroot, eval_next, dunit0, iunit
    use param, only: bohrtoa, random_seed_set
    type(system), intent(inout) :: s
    character*(*), intent(in) :: line0

    character(len=:), allocatable :: root, line, word, wff, file, pre, post, errmsg
    integer :: lp, idx, nseed, nn, i, npad, iseed
    integer :: backend, method, nini, ngen, nstride
    type(crystalseed), allocatable :: seed(:)
    real*8 :: rattle_mag, temp, dt
    logical :: ok, oneline
    type(crystal) :: caux

    real*8, parameter :: rattle_mag_default = 0.02d0 / bohrtoa ! 0.02 angstrom

    ! one-line form ("WRITE BULK <subcommand> ..."): run the single subcommand
    oneline = (len_trim(line0) > 0)

    ! initialize
    nseed = 0
    allocate(seed(10))
    rattle_mag = rattle_mag_default

    ! default file root: write FHIaims format
    root = trim(fileroot) // "-*.in"

    do
       if (oneline) then
          line = line0
       else
          if (.not.getline(uin,line,ucopy=ucopy)) exit
       end if
       lp = 1
       word = lgetword(line,lp)
       if (equal(word,"root")) then
          root = getword(line,lp)
          idx = index(root,'*')
          if (idx == 0) then
             call ferror('struct_write_bulk','ROOT must contain a * character',faterr,line,syntax=.true.)
             return
          end if
       elseif (equal(word,"rattle")) then
          ! read the number of structures
          ok = eval_next(nn,line,lp)
          if (.not.ok) &
             call ferror('struct_write_bulk','Incorrect number of structures in RATTLE',faterr,line,syntax=.true.)

          do while(.true.)
             word = lgetword(line,lp)
             if (equal(word,"mag")) then
                ok = eval_next(rattle_mag,line,lp)
                if (.not.ok) &
                   call ferror('struct_write_bulk','Incorrect value in MAG',faterr,line,syntax=.true.)
                rattle_mag = rattle_mag / dunit0(iunit)
             elseif (equal(word,"seed")) then
                ok = eval_next(iseed,line,lp)
                if (.not.ok) &
                   call ferror('struct_write_bulk','Incorrect value in SEED',faterr,line,syntax=.true.)
                call random_seed_set(iseed)
             elseif (len_trim(word) > 0) then
                call ferror('struct_write_bulk','Unknown extra keyword',faterr,line,syntax=.true.)
                return
             else
                exit
             end if
          end do

          call bulk_rattle_seeds(s%c,nn,rattle_mag,seed,nseed)
       elseif (equal(word,"md")) then
          ! MD generation of structures
          wff = lgetword(line,lp)
          call ff_name_to_backend(wff,backend,method,ok)
          if (.not.ok) then
             call ferror('struct_write_bulk','unknown force field in WRITE BULK MD: '//trim(wff),&
                faterr,line,syntax=.true.)
             return
          end if

          ! optional keyword parameters with sensible defaults (T in K, STEP in a.u.)
          temp = 300d0
          dt = 20d0
          nini = 1000
          ngen = 100
          nstride = 1
          do while (.true.)
             word = lgetword(line,lp)
             if (equal(word,"t")) then
                ok = eval_next(temp,line,lp)
                if (.not.ok) call ferror('struct_write_bulk','invalid temperature in WRITE BULK MD T',&
                   faterr,line,syntax=.true.)
             elseif (equal(word,"step")) then
                ok = eval_next(dt,line,lp)
                if (.not.ok) call ferror('struct_write_bulk','invalid time step in WRITE BULK MD STEP',&
                   faterr,line,syntax=.true.)
             elseif (equal(word,"ini")) then
                ok = eval_next(nini,line,lp)
                if (.not.ok) call ferror('struct_write_bulk','invalid step count in WRITE BULK MD INI',&
                   faterr,line,syntax=.true.)
             elseif (equal(word,"gen")) then
                ok = eval_next(ngen,line,lp)
                if (.not.ok) call ferror('struct_write_bulk','invalid step count in WRITE BULK MD GEN',&
                   faterr,line,syntax=.true.)
             elseif (equal(word,"stride")) then
                ok = eval_next(nstride,line,lp)
                if (.not.ok) call ferror('struct_write_bulk','invalid stride in WRITE BULK MD STRIDE',&
                   faterr,line,syntax=.true.)
             elseif (len_trim(word) > 0) then
                call ferror('struct_write_bulk','unknown keyword in WRITE BULK MD: '//trim(word),&
                   faterr,line,syntax=.true.)
                return
             else
                exit
             end if
          end do
          if (temp < 0d0 .or. dt <= 0d0 .or. nini < 0 .or. ngen < 1 .or. nstride < 1) then
             call ferror('struct_write_bulk','invalid parameters in WRITE BULK MD',faterr,line,syntax=.true.)
             return
          end if

          call bulk_md_seeds(s%c,backend,method,temp,dt,nini,ngen,nstride,seed,nseed,errmsg)
          if (len_trim(errmsg) > 0) &
             call ferror('struct_write_bulk',errmsg,faterr)
       elseif (equal(word,"end").or.equal(word,"endwrite")) then
          exit
       elseif (len_trim(word) > 0) then
          call ferror('struct_write_bulk','Unknown extra keyword',faterr,line,syntax=.true.)
          return
       end if
       if (oneline) exit ! one-line form: a single subcommand, no END
    end do

    ! create the crystals associated with the seeds and write them
    idx = index(root,'*')
    pre = root(:idx-1)
    post = root(idx+1:)
    npad = ceiling(log10(nseed+0.1d0))
    do i = 1, nseed
       file = pre // string(i,npad,pad0=.true.) // post
       call caux%struct_new(seed(i),errmsg)
       if (len_trim(errmsg) > 0) then
          call ferror('struct_drivers',errmsg,faterr,syntax=.true.)
          return
       end if
       call caux%write_any_file(file,errmsg)
       if (len_trim(errmsg) > 0) &
          call ferror("struct_write_bulk",errmsg,faterr)
    end do

  end subroutine struct_write_bulk

  !> Relabel atoms based on user's input
  module subroutine struct_atomlabel(s,line)
    use systemmod, only: system
    use global, only: iunitname0, dunit0, iunit
    use tools_io, only: tab, string, nameguess, lower, ioj_center, uout, equal
    use types, only: species, realloc
    type(system), intent(inout) :: s
    character*(*), intent(in) :: line

    character(len=:), allocatable :: templ, aux, aux2

    integer :: i, j, inum, idx, iz
    integer :: nspc
    integer, allocatable :: is(:)
    type(species), allocatable :: spc(:)
    logical :: found

    nspc = 0
    allocate(spc(1))
    allocate(is(s%c%nneq))

    ! clean up the input label and build the template
    templ = trim(adjustl(line))
    aux = ""
    do i = 1, len(templ)
       if (templ(i:i) == "'" .or. templ(i:i) == '"' .or. templ(i:i) == tab) cycle
       aux2 = trim(aux) // templ(i:i)
       aux = aux2
    end do
    templ = aux

    do i = 1, s%c%nneq
       iz = s%c%spc(s%c%at(i)%is)%z
       aux = trim(templ)
       do while(.true.)
          if (index(aux,"%aid") > 0) then
             ! the absolute index for this atom
             idx = index(aux,"%aid")
             aux2 = aux(1:idx-1) // string(i) // aux(idx+4:)
             aux = trim(aux2)
          elseif (index(aux,"%id") > 0) then
             ! the index by counting atoms only of this type
             inum = 0
             do j = 1, i
                if (s%c%spc(s%c%at(j)%is)%z == iz) inum = inum + 1
             end do
             idx = index(aux,"%id")
             aux2 = aux(1:idx-1) // string(inum) // aux(idx+3:)
             aux = trim(aux2)
          elseif (index(aux,"%S") > 0) then
             ! the atomic symbol
             idx = index(aux,"%S")
             aux2 = aux(1:idx-1) // string(nameguess(iz,.true.)) // aux(idx+2:)
             aux = trim(aux2)
          elseif (index(aux,"%s") > 0) then
             ! the atomic symbol, lowercase
             idx = index(aux,"%s")
             aux2 = aux(1:idx-1) // string(lower(nameguess(iz,.true.))) // aux(idx+2:)
             aux = trim(aux2)
          elseif (index(aux,"%l") > 0) then
             ! the original atom label
             idx = index(aux,"%l")
             aux2 = aux(1:idx-1) // string(s%c%at(i)%name) // aux(idx+2:)
             aux = trim(aux2)
          else
             exit
          endif
       end do

       found = .false.
       do j = 1, nspc
          if (equal(aux,spc(j)%name) .and. s%c%spc(s%c%at(i)%is)%z == spc(j)%z) then
             found = .true.
             is(i) = j
             exit
          end if
       end do

       if (.not.found) then
          nspc = nspc + 1
          if (nspc > size(spc,1)) &
             call realloc(spc,2*nspc)
          spc(nspc)%name = trim(aux)
          spc(nspc)%z = s%c%spc(s%c%at(i)%is)%z
          is(i) = nspc
       end if
    end do
    call realloc(spc,nspc)

    s%c%nspc = nspc
    if (allocated(s%c%spc)) deallocate(s%c%spc)
    allocate(s%c%spc(s%c%nspc))
    s%c%spc = spc
    do i = 1, s%c%nneq
       s%c%at(i)%is = is(i)
    end do
    if (allocated(s%c%atcel)) then
       do i = 1, s%c%ncel
          s%c%atcel(i)%is = s%c%at(s%c%atcel(i)%idx)%is
       end do
    end if
    deallocate(is)

    ! Write the list of atomic coordinates
    if (.not.s%c%ismolecule) then
       write (uout,'("+ List of non-equivalent atoms in the unit cell (cryst. coords.): ")')
       write (uout,'("# ",7(A," "))') string("nat",3,ioj_center), &
          string("x",14,ioj_center), string("y",14,ioj_center),&
          string("z",14,ioj_center), string("name",10,ioj_center), &
          string("mult",4,ioj_center), string("Z",4,ioj_center)
       do i=1, s%c%nneq
          write (uout,'("  ",7(A," "))') &
             string(i,3,ioj_center),&
             string(s%c%at(i)%x(1),'f',length=14,decimal=10,justify=3),&
             string(s%c%at(i)%x(2),'f',length=14,decimal=10,justify=3),&
             string(s%c%at(i)%x(3),'f',length=14,decimal=10,justify=3),&
             string(s%c%at(i)%name,10,ioj_center), &
             string(s%c%at(i)%mult,4,ioj_center), &
             string(s%c%spc(s%c%at(i)%is)%z,4,ioj_center)
       enddo
       write (uout,*)
    else
       write (uout,'("+ List of atoms in Cartesian coordinates (",A,"): ")') iunitname0(iunit)
       write (uout,'("# ",6(A," "))') string("at",3,ioj_center), &
          string("x",16,ioj_center), string("y",16,ioj_center),&
          string("z",16,ioj_center), string("name",10,ioj_center),&
          string("Z",4,ioj_center)
       do i=1,s%c%ncel
          write (uout,'("  ",6(A," "))') &
             string(i,3,ioj_center),&
             (string((s%c%atcel(i)%r(j)+s%c%molx0(j))*dunit0(iunit),'f',length=16,decimal=10,justify=5),j=1,3),&
             string(s%c%spc(s%c%atcel(i)%is)%name,10,ioj_center),&
             string(s%c%spc(s%c%atcel(i)%is)%z,4,ioj_center)
       enddo
       write (uout,*)
    end if

  end subroutine struct_atomlabel

  !> Calculate the powder diffraction pattern for the current
  !structure.
  module subroutine struct_powder(s,line)
    use crystalmod, only: xrpd_lambda_def, xrpd_fpol_def, xrpd_sigma_def, xrpd_peaklist
    use systemmod, only: system
    use global, only: fileroot, eval_next
    use tools_io, only: ferror, faterr, uout, lgetword, equal, getword, &
       fopen_write, string, ioj_center, string, fclose
    use param, only: pi
    type(system), intent(in) :: s
    character*(*), intent(in) :: line

    integer :: i, lp, lu, np, npts
    real*8 :: th2ini, th2end, lambda, fpol, sigma
    real*8, allocatable :: t(:), ih(:), th2p(:), ip(:)
    integer, allocatable :: hvecp(:,:)
    character(len=:), allocatable :: root, word, peaksfile, errmsg
    logical :: ok, ishard
    type(xrpd_peaklist) :: pk

    if (s%c%ismolecule) then
       call ferror("struct_powder","POWDER cannot be used with molecules",faterr,syntax=.true.)
       return
    end if

    ! default values
    th2ini = 5d0
    th2end = 90d0
    lambda = xrpd_lambda_def
    fpol = xrpd_fpol_def
    npts = 10001
    sigma = xrpd_sigma_def
    root = trim(fileroot) // "_xrd"
    ishard = .false.
    peaksfile = ""

    ! header
    write (uout,'("* POWDER: powder diffraction pattern")')
    write (uout,*)

    ! parse input
    lp = 1
    do while (.true.)
       word = lgetword(line,lp)
       if (equal(word,"th2ini")) then
          ok = eval_next(th2ini,line,lp)
          if (.not.ok) then
             call ferror('struct_powder','Incorrect TH2INI',faterr,line,syntax=.true.)
             return
          end if
       elseif (equal(word,"hard")) then
          ishard = .true.
       elseif (equal(word,"soft")) then
          ishard = .false.
       elseif (equal(word,"th2end")) then
          ok = eval_next(th2end,line,lp)
          if (.not.ok) then
             call ferror('struct_powder','Incorrect TH2END',faterr,line,syntax=.true.)
             return
          end if
       elseif (equal(word,"l").or.equal(word,"lambda")) then
          ok = eval_next(lambda,line,lp)
          if (.not.ok) then
             call ferror('struct_powder','Incorrect LAMBDA',faterr,line,syntax=.true.)
             return
          end if
       elseif (equal(word,"fpol")) then
          ok = eval_next(fpol,line,lp)
          if (.not.ok) then
             call ferror('struct_powder','Incorrect FPOL',faterr,line,syntax=.true.)
             return
          end if
       elseif (equal(word,"npts")) then
          ok = eval_next(npts,line,lp)
          if (.not.ok) then
             call ferror('struct_powder','Incorrect NPTS',faterr,line,syntax=.true.)
             return
          end if
       elseif (equal(word,"sigma")) then
          ok = eval_next(sigma,line,lp)
          if (.not.ok) then
             call ferror('struct_powder','Incorrect SIGMA',faterr,line,syntax=.true.)
             return
          end if
       elseif (equal(word,"root")) then
          root = getword(line,lp)
       elseif (equal(word,"peaks")) then
          peaksfile = getword(line,lp)
          if (len_trim(peaksfile) == 0) then
             call ferror('struct_powder','Missing file name in PEAKS',faterr,line,syntax=.true.)
             return
          end if
       elseif (len_trim(word) > 0) then
          call ferror('struct_powder','Unknown extra keyword',faterr,line,syntax=.true.)
          return
       else
          exit
       end if
    end do

    call s%c%powder(0,th2ini,th2end,lambda,fpol,npts=npts,sigma=sigma,ishard=ishard,&
       t=t,ih=ih,th2p=th2p,ip=ip,hvecp=hvecp)
    np = size(th2p)

    ! write the data file
    lu = fopen_write(trim(root) // ".dat")
    write (lu,'("# ",A,A)') string("2*theta",13,ioj_center), string("Intensity",13,ioj_center)
    do i = 1, npts
       write (lu,'(A," ",A)') string(t(i),"f",15,7,ioj_center), &
          string(ih(i),"f",15,7,ioj_center)
    end do
    call fclose(lu)
    deallocate(t,ih)

    ! write the gnuplot input file
    lu = fopen_write(trim(root) // ".gnu")
    write (lu,'("set terminal postscript eps color enhanced ""Helvetica"" 25")')
    write (lu,'("set output """,A,".eps""")') trim(root)
    write (lu,*)
    do i = 1, np
       write (lu,'("set label ",A," """,A,A,A,""" at ",A,",",A," center rotate by 90 font ""Helvetica,12""")') &
          string(i), string(hvecp(1,i)), string(hvecp(2,i)), string(hvecp(3,i)), &
          string(th2p(i)*180/pi,"f"), string(min(ip(i)+4,102d0),"f")
    end do
    write (lu,*)
    write (lu,'("set xlabel ""2{/Symbol Q} (degrees)""")')
    write (lu,'("set ylabel ""Intensity (arb. units)""")')
    write (lu,'("set xrange [",A,":",A,"]")') string(th2ini,"f"), string(th2end,"f")
    write (lu,'("set style data lines")')
    write (lu,'("set grid")')
    write (lu,'("unset key")')
    write (lu,'("plot """,A,".dat"" w lines")') string(root)
    write (lu,*)
    call fclose(lu)

    ! list of peaks and intensity in output
    write(uout,'("#i  h  k  l       2*theta        Intensity ")')
    do i = 1, np
       write (uout,'(99(A," "))') string(i,3), string(hvecp(1,i),2), string(hvecp(2,i),2),&
          string(hvecp(3,i),2), string(th2p(i)*180/pi,"f",15,7,7), string(ip(i),"f",15,7,7)
    end do
    write (uout,*)

    ! write the list of peaks (reflections inside the 2*theta range),
    ! with the range, the wavelength, and the polarization
    if (len_trim(peaksfile) > 0) then
       call pk%from_crystal(s%c,th2ini,th2end,lambda,fpol,.false.,.false.,errmsg)
       if (len_trim(errmsg) > 0) then
          call ferror('struct_powder',errmsg,faterr)
          return
       end if
       call pk%write(peaksfile)
       write (uout,'("+ List of peaks written to file: ",A/)') trim(peaksfile)
    end if

    if (allocated(t)) deallocate(t)
    if (allocated(ih)) deallocate(ih)
    if (allocated(th2p)) deallocate(th2p)
    if (allocated(ip)) deallocate(ip)
    if (allocated(hvecp)) deallocate(hvecp)

  end subroutine struct_powder

  !> Calculate the radial distribution function for the current
  !> structure.
  module subroutine struct_rdf(s,line)
    use systemmod, only: system
    use global, only: fileroot, eval_next, dunit0, iunit, iunitname0, iunit_bohr
    use tools_io, only: faterr, ferror, uout, lgetword, equal, fopen_write,&
       ioj_center, getword, string, fclose, isinteger
    use types, only: realloc
    type(system), intent(inout), target :: s
    character*(*), intent(in) :: line

    real*8 :: rini, rend
    character(len=:), allocatable :: root, word
    logical :: ok, ishard
    integer :: npts
    real*8, allocatable :: t(:), ih(:)
    integer, allocatable :: ipairs(:,:)
    integer :: lp, lu, i, npairs
    real*8 :: sigma

    ! default values
    rini = 0d0
    rend = 25d0
    root = trim(fileroot) // "_rdf"
    npts = 10001
    sigma = 0.05d0
    npairs = 0
    allocate(ipairs(2,10))
    ishard = .false.

    ! header
    write (uout,'("* RDF: radial distribution function")')
    write (uout,*)

    ! parse input
    lp = 1
    do while (.true.)
       word = lgetword(line,lp)
       if (equal(word,"rend")) then
          ok = eval_next(rend,line,lp)
          if (.not.ok) then
             call ferror('struct_rdf','Incorrect REND',faterr,line,syntax=.true.)
             return
          end if
          rend = rend / dunit0(iunit)
       elseif (equal(word,"rini")) then
          ok = eval_next(rini,line,lp)
          if (.not.ok) then
             call ferror('struct_rdf','Incorrect RINI',faterr,line,syntax=.true.)
             return
          end if
          rini = rini / dunit0(iunit)
       elseif (equal(word,"sigma")) then
          ok = eval_next(sigma,line,lp)
          if (.not.ok) then
             call ferror('struct_rdf','Incorrect SIGMA',faterr,line,syntax=.true.)
             return
          end if
          sigma = sigma / dunit0(iunit)
       elseif (equal(word,"hard")) then
          ishard = .true.
       elseif (equal(word,"soft")) then
          ishard = .false.
       elseif (equal(word,"npts")) then
          ok = eval_next(npts,line,lp)
          if (.not.ok) then
             call ferror('struct_rdf','Incorrect NPTS',faterr,line,syntax=.true.)
             return
          end if
       elseif (equal(word,"root")) then
          root = getword(line,lp)
       elseif (equal(word,"pair")) then
          npairs = npairs + 1
          if (npairs > size(ipairs,2)) then
             call realloc(ipairs,2,2*npairs)
          end if
          ipairs(1,npairs) = s%c%identify_spc(getword(line,lp))
          ipairs(2,npairs) = s%c%identify_spc(getword(line,lp))
          if (ipairs(1,npairs) == 0 .or. ipairs(2,npairs) == 0) then
             call ferror('struct_rdf','Unknown species in RDF/PAIR option',faterr,line,syntax=.true.)
             return
          end if
       elseif (len_trim(word) > 0) then
          call ferror('struct_rdf','Unknown extra keyword',faterr,line,syntax=.true.)
          return
       else
          exit
       end if
    end do

    call s%c%rdf(rini,rend,sigma,ishard,npts,t,ih,npairs,ipairs)

    ! write the data file
    lu = fopen_write(trim(root) // ".dat")
    write (lu,'("# ",A,A)') string("r (" // iunitname0(iunit) // ")",13,ioj_center),&
       string("RDF(r)",13,ioj_center)
    do i = 1, npts
       write (lu,'(A," ",A)') string(t(i) * dunit0(iunit),"f",15,7,ioj_center), &
          string(ih(i),"f",15,7,ioj_center)
    end do
    call fclose(lu)
    deallocate(t,ih)

    ! write the gnuplot input file
    lu = fopen_write(trim(root) // ".gnu")
    write (lu,'("set terminal postscript eps color enhanced ""Helvetica"" 25")')
    write (lu,'("set output """,A,".eps""")') trim(root)
    write (lu,*)
    if (iunit == iunit_bohr) then
       write (lu,'("set xlabel ""r (bohr)""")')
    else
       write (lu,'("set xlabel ""r (ang)""")')
    end if
    write (lu,'("set ylabel ""RDF(r)""")')
    write (lu,'("set xrange [",A,":",A,"]")') string(rini * dunit0(iunit),"f"), &
       string(rend * dunit0(iunit),"f")
    write (lu,'("set style data lines")')
    write (lu,'("set grid")')
    write (lu,'("unset key")')
    write (lu,'("plot """,A,".dat"" w lines")') string(root)
    write (lu,*)
    call fclose(lu)

    if (allocated(t)) deallocate(t)
    if (allocated(ih)) deallocate(ih)

  end subroutine struct_rdf

  !> Calculate the average minimum distances (AMD).
  !> Widdowson et al., "Average Minimum Distances of Periodic Point Sets-Foundational Invariants for Mapping Periodic Crystals"
  !> Match. Commun. Math. Comput. Chem., 87 (2022) 529, doi:10.46793/match.87-3.529W
  !> Reference implementation: https://github.com/dwiddo/average-minimum-distance
  module subroutine struct_amd(s,line)
    use citations, only: cite_print, cite_amd_2022
    use global, only: iunitname0, dunit0, iunit
    use tools_io, only: uout, isinteger, ferror, faterr, string, ioj_left, ioj_right, warning
    type(system), intent(inout) :: s
    character*(*), intent(in) :: line

    integer :: i, lp
    integer :: imax
    real*8, allocatable :: amd(:)
    logical :: ok

    integer, parameter :: imax_default = 100 ! default maximum nearest neighbor ordinal

    ! initialize
    imax = imax_default

    ! parse the rest of the options
    lp = 1
    ok = isinteger(imax,line,lp)
    if (.not.ok) imax = imax_default

    ! header
    write (uout,'("* AMD: average minimum distances")')
    call cite_print((/cite_amd_2022/),comment=.true.)
    write (uout,*)

    ! check input and allocate
    if (imax < 1) &
       call ferror('struct_amd','The size of the AMD vector must be positive',faterr)
    if (s%c%ismolecule .and. imax > s%c%ncel-1) then
       imax = s%c%ncel - 1
       call ferror('struct_amd','The AMD in a molecule can only have nn up to the number of atoms - 1',warning)
    end if

    ! calcualte the amd
    allocate(amd(imax))
    call s%c%amd(imax,amd)
    amd = amd * dunit0(iunit)

    ! print results
    write (uout,'("+ AMD vector in ",A)') iunitname0(iunit)
    write (uout,'("# nn = nearest neighbor ordinal (1 = first nn, 2 = second nn, etc.")')
    write (uout,'("# avgd = average k-nearest neighbor distance")')
    write (uout,'("# nn avgd")')
    do i = 1, imax
       write (uout,'(A," ",A)') string(i,5,ioj_left), string(amd(i),'f',10,6,ioj_right)
    end do
    write (uout,*)

  end subroutine struct_amd

  !> Compare two or more structures using the powder diffraction
  !> patterns or the radial distribution functions. Uses the
  !> similarity based on cross-correlation functions proposed in
  !>   de Gelder et al., J. Comput. Chem., 22 (2001) 273.
  module subroutine struct_compare(s,line)
    use citations, only: cite_print, cite_gpwdf_2024, cite_degelder_2001, cite_emd_2000, cite_amd_2022
    use systemmod, only: system
    use crystalmod, only: crystal, xrpd_lambda_def, xrpd_peaklist, xrpd_alpha_def,&
       xrpd_sigma_def, crosscorr_gaussian, xrpd_fpol_def, xrpd_th2ini_def, xrpd_th2end_def,&
       xrpd_th2_change_lambda, xrpd_th2_max, xrpd_lambda_eps
    use crystalseedmod, only: struct_detect_read_format, struct_detect_ismol, crystalseed
    use global, only: doguess, eval_next, dunit0, iunit, iunitname0
    use tools_math, only: triangle_convolve, rmsd_walker, umeyama_graph_matching,&
       ullmann_graph_matching, emd, synthetic_powder
    use tools_io, only: getword, equal, faterr, ferror, uout, string, ioj_center,&
       ioj_left, string, lower, lgetword, warning
    use types, only: realloc, vstring
    use param, only: isformat_r_unknown, maxzat, pi
    type(system), intent(in) :: s
    character*(*), intent(in) :: line

    character(len=:), allocatable :: word, lword, tname, difstr, errmsg
    integer :: doguess0
    integer :: lp, i, j, k, l, n, iz, is, idx, ncount, ierr
    integer :: ns, imol, isformat, mcon, nlist
    integer :: amd_norm ! 0 = norm-inf (default), 1 = norm-1, 2 = norm-2
    type(crystal), allocatable :: c(:)
    real*8 :: tini, tend, nor, h, xend, sigma, epsreduce, diffmin, diff2, xnorm2, lambda
    real*8 :: alpha, th2ini, xinir, xendr, xinil, xendl, tshift, fpol
    real*8 :: xa, xb, xar, xbr, xar0, xbr0, lamf, fpolf, pad
    logical :: isreflambda, th2iniset, xendset, lambdaset, fpolset, havefiles
    integer :: ndis, ndrop
    real*8, allocatable :: xaux(:), lami(:)
    type(xrpd_peaklist), allocatable :: pk(:)
    character*15 :: auxdif(5)
    type(xrpd_peaklist), allocatable :: xp(:)
    real*8, allocatable :: t(:), ih(:), iha(:,:), th2a(:,:)
    real*8, allocatable :: dref(:,:), ddg(:,:), ddh(:,:)
    integer, allocatable :: zcount1(:), zcount2(:), isperm(:), list(:,:), na(:), irepeat(:)
    real*8, allocatable :: diff(:,:), xnorm(:), x1(:,:), x2(:,:), ip(:), th2p(:)
    integer, allocatable :: iz1(:), ncon1(:), idcon1(:,:), iz2(:), ncon2(:), idcon2(:,:)
    integer, allocatable :: singleatom(:), ndisv(:)
    real*8, allocatable :: tg(:)
    logical :: ok, noh
    logical :: ismol, laux, lzc
    character*1024, allocatable :: fname(:)
    type(crystalseed) :: seed
    integer, allocatable :: fname_type(:)
    type(vstring) :: lerrmsg
    character(len=:), allocatable :: lerrs

    integer, parameter :: msg_counter = 50

    integer, parameter :: npts = 10001
    real*8, parameter :: rend0 = 25d0
    integer, parameter :: amd_imax = 100 ! length of the AMD vector
    real*8, parameter :: emd_discardp = 0.1d0 ! discard signals below this intentsity (highest I is 100)

    integer, parameter :: fname_current = 0
    integer, parameter :: fname_structure = 1
    integer, parameter :: fname_peaks = 2
    real*8, parameter :: triangle_alpha = 1d0

    integer :: imethod
    integer, parameter :: imethod_default = 0
    integer, parameter :: imethod_gpdwf = 1
    integer, parameter :: imethod_powder = 2
    integer, parameter :: imethod_rdf = 3
    integer, parameter :: imethod_sorted = 4
    integer, parameter :: imethod_umeyama = 5
    integer, parameter :: imethod_ullmann = 6
    integer, parameter :: imethod_amd = 7
    integer, parameter :: imethod_emd = 8

    ! initialize
    imethod = imethod_default
    lp = 1
    ns = 0
    xend = -1d0
    th2ini = -1d0
    isreflambda = .true.
    allocate(fname(10),fname_type(10))
    sigma = xrpd_sigma_def
    alpha = xrpd_alpha_def
    epsreduce = -1d0
    imol = -1
    amd_norm = 0
    noh = .false.
    lambda = xrpd_lambda_def
    fpol = xrpd_fpol_def
    lambdaset = .false.
    fpolset = .false.

    ! read the input options
    do while(.true.)
       word = getword(line,lp)
       lword = lower(word)
       if (equal(lword,'xend') .or. equal(lword,'th2end')) then
          ok = eval_next(xend,line,lp)
          if (.not.ok) then
             call ferror('struct_compare','incorrect TH2END',faterr,syntax=.true.)
             return
          end if
       elseif (equal(lword,'th2ini')) then
          ok = eval_next(th2ini,line,lp)
          if (.not.ok) then
             call ferror('struct_compare','incorrect TH2INI',faterr,syntax=.true.)
             return
          end if
       elseif (equal(lword,'sigma')) then
          ok = eval_next(sigma,line,lp)
          if (.not.ok) then
             call ferror('struct_compare','incorrect SIGMA',faterr,syntax=.true.)
             return
          end if
       elseif (equal(lword,'alpha')) then
          ok = eval_next(alpha,line,lp)
          if (.not.ok) then
             call ferror('struct_compare','incorrect ALPHA',faterr,syntax=.true.)
             return
          end if
       elseif (equal(lword,'lambda')) then
          ok = eval_next(lambda,line,lp)
          if (.not.ok) then
             call ferror('struct_compare','incorrect LAMBDA',faterr,syntax=.true.)
             return
          end if
          lambdaset = .true.
       elseif (equal(lword,'fpol')) then
          ok = eval_next(fpol,line,lp)
          if (.not.ok) then
             call ferror('struct_compare','incorrect FPOL',faterr,syntax=.true.)
             return
          end if
          fpolset = .true.
       elseif (equal(lword,'reduce')) then
          ok = eval_next(epsreduce,line,lp)
          if (.not.ok) then
             call ferror('struct_compare','incorrect REDUCE',faterr,syntax=.true.)
             return
          end if
       elseif (equal(lword,'gpwdf')) then
          imethod = imethod_gpdwf
       elseif (equal(lword,'powder')) then
          imethod = imethod_powder
       elseif (equal(lword,'rdf')) then
          imethod = imethod_rdf
       elseif (equal(lword,'amd')) then
          imethod = imethod_amd
       elseif (equal(lword,'ullmann')) then
          imethod = imethod_ullmann
       elseif (equal(lword,'umeyama')) then
          imethod = imethod_umeyama
       elseif (equal(lword,'sorted')) then
          imethod = imethod_sorted
       elseif (equal(lword,'emd')) then
          imethod = imethod_emd
       elseif (equal(lword,'molecule')) then
          imol = 1
       elseif (equal(lword,'crystal')) then
          imol = 0
       elseif (equal(lword,'noh')) then
          noh = .true.
       elseif (equal(lword,'norm')) then
          word = lgetword(line,lp)
          if (equal(word,'1')) then
             amd_norm = 1
          elseif (equal(word,'2')) then
             amd_norm = 2
          elseif (equal(word,'inf')) then
             amd_norm = 0
          else
             call ferror('struct_compare','incorrect NORM',faterr,syntax=.true.)
             return
          end if
       elseif (len_trim(word) > 0) then
          ns = ns + 1
          if (ns > size(fname)) then
             call realloc(fname,2*ns)
             call realloc(fname_type,2*ns)
          end if
          fname(ns) = word
          if (equal(fname(ns),".")) then
             fname_type(ns) = fname_current
          else
             idx = index(word,'.',.true.)
             if (equal(word(idx+1:),"peaks")) then
                fname_type(ns) = fname_peaks
             else
                fname_type(ns) = fname_structure
             end if
          end if
       else
          exit
       end if
    end do
    if (ns < 2) &
       call ferror('struct_compare','At least 2 structures are needed for the comparison',faterr)
    if (lambda <= 0d0 .or. alpha < 0d0 .or. sigma < 0d0 .or. alpha + sigma <= 0d0 .or.&
       fpol < 0d0 .or. fpol > 1d0) then
       call ferror('struct_compare','invalid LAMBDA, ALPHA, SIGMA, or FPOL',faterr,syntax=.true.)
       return
    end if

    ! no symmetry for new structures
    doguess0 = doguess
    doguess = 0

    ! determine whether to use crystal or molecule comparison
    if (imol == 0) then
       ismol = .false.
    elseif (imol == 1) then
       ismol = .true.
    else
       ismol = .true.
       do i = 1, ns
          if (fname_type(i) == fname_current) then
             if (.not.s%c%isinit) &
                call ferror('struct_compare','Current structure (".") is not initialized.',faterr)
             ismol = ismol .and. s%c%ismolecule
          elseif (fname_type(i) == fname_peaks) then
             ismol = .false.
             inquire(file=fname(i),exist=laux)
             if (.not.laux) &
                call ferror("struct_compare","file not found: " // string(fname(i)),faterr)
          elseif (fname_type(i) == fname_structure) then
             call struct_detect_read_format(fname(i),isformat)
             call struct_detect_ismol(fname(i),isformat,laux)
             ismol = ismol .and. laux
             if (isformat == isformat_r_unknown) &
                call ferror("struct_compare","unknown file format: " // string(fname(i)),faterr)
             inquire(file=fname(i),exist=laux)
             if (.not.laux) &
                call ferror("struct_compare","file not found: " // string(fname(i)),faterr)
          end if
       end do
       if (ismol) then
          imol = 1
       else
          imol = 0
       end if
    end if

    ! Read the structures and write header
    write (uout,'("* COMPARE: compare structures")')
    if (ismol) then
       tname = "Molecule"
    else
       tname = "Crystal"
    end if
    allocate(c(ns))
    do i = 1, ns
       if (fname_type(i) == fname_current) then
          write (uout,'("  ",A," ",A,": <current>")') string(tname), string(i,2)
          c(i) = s%c
       elseif (fname_type(i) == fname_peaks) then
          write (uout,'("  ",A," ",A,": ",A)') string(tname), string(i,2), string(fname(i))
          if (ismol) &
             call ferror("struct_compare","reading peaks files only allowed for crystals",faterr)
          if (imethod /= imethod_emd .and. imethod /= imethod_powder .and. imethod /= imethod_gpdwf .and.&
             imethod /= imethod_default) &
             call ferror("struct_compare","reading peaks files only allowed for GPWDF, EMD, and POWDER",faterr)
       else
          write (uout,'("  ",A," ",A,": ",A)') string(tname), string(i,2), string(fname(i))
          call struct_crystal_input(fname(i),imol,.false.,.false.,cr0=c(i))
          if (.not.c(i)%isinit) &
             call ferror("struct_compare","could not load crystal structure" // string(fname(i)),faterr)
       end if
    end do

    ! decide on the method, if it is not already set to a valid value
    if (ismol) then
       ! get the Z count and the sequence for the first molecule
       allocate(zcount1(maxzat),zcount2(maxzat))
       zcount1 = 0
       do i = 1, c(1)%ncel
          iz = c(1)%spc(c(1)%atcel(i)%is)%z
          zcount1(iz) = zcount1(iz) + 1
       end do

       ! get the Z count for the other molecules
       lzc = .true.
       do is = 2, ns
          zcount2 = 0
          do i = 1, c(is)%ncel
             iz = c(is)%spc(c(is)%atcel(i)%is)%z
             zcount2(iz) = zcount2(iz) + 1
          end do
          lzc = lzc .and. all(zcount2 == zcount1)
          if (.not.lzc) exit
       end do
       deallocate(zcount1,zcount2)

       ! rdf if the atom counts are not the same, otherwise ullmann is default
       if (.not.lzc) then
          imethod = imethod_rdf
       elseif (imethod == imethod_default .or. imethod == imethod_powder) then
          imethod = imethod_ullmann
       end if
    else
       if (imethod /= imethod_rdf .and. imethod /= imethod_amd .and.&
           imethod /= imethod_emd .and. imethod /= imethod_powder)&
           imethod = imethod_gpdwf
    end if

    ! strip the hydrogens
    if (noh) then
       write (uout,'("# Removing hydrogens from the structures.")')
       do i = 1, ns
          if (fname_type(i) == fname_peaks) cycle
          call c(i)%makeseed(seed,.true.)
          call seed%strip_hydrogens()
          call c(i)%struct_new(seed,errmsg)
          if (len_trim(errmsg) > 0) then
             doguess = doguess0
             call ferror('struct_drivers',errmsg,faterr,syntax=.true.)
             return
          end if
       end do
    end if

    ! rest of the header and default variables
    if (imethod == imethod_gpdwf) then
       write (uout,'("# Using cross-correlated Gaussian powder diffraction patterns (GPWDF).")')
       call cite_print((/cite_gpwdf_2024/),comment=.true.)
       write (uout,'("# Two structures are exactly equal if their difference = 0.")')
       difstr = "DIFF"
    elseif (imethod == imethod_powder) then
       write (uout,'("# Using cross-correlated POWDER diffraction patterns.")')
       call cite_print((/cite_degelder_2001/),comment=.true.)
       write (uout,'("# Two structures are exactly equal if their difference = 0.")')
       difstr = "DIFF"
    elseif (imethod == imethod_emd) then
       write (uout,'("# Using discrete powder diffraction patterns and the earth mover''s distance (EMD).")')
       call cite_print((/cite_emd_2000/),comment=.true.)
       write (uout,'("# Two structures are exactly equal if their difference = 0.")')
       difstr = "DIFF"
    elseif (imethod == imethod_rdf) then
       write (uout,'("# Using cross-correlated radial distribution functions (RDF).")')
       write (uout,'("# Two structures are exactly equal if their difference = 0.")')
       if (xend < 0d0) xend = rend0
       if (xend <= triangle_alpha) then
          doguess = doguess0
          call ferror('struct_compare','XEND must be larger than ' // string(triangle_alpha,'f',decimal=1) //&
             ' bohr in the RDF comparison',faterr,syntax=.true.)
          return
       end if
       difstr = "DIFF"
    elseif (imethod == imethod_amd) then
       write (uout,'("# Using average minimum distances (AMD) in bohr.")')
       call cite_print((/cite_amd_2022/),comment=.true.)
       write (uout,'("# Two structures are exactly equal if their difference = 0.")')
       if (xend < 0d0) xend = rend0
       difstr = "DIFF"
    else
       if (imethod == imethod_sorted) then
          write (uout,'("# Assuming the atom sequence is the same in all molecules.")')
       elseif (imethod == imethod_umeyama) then
          write (uout,'("# Using Umeyama''s graph matching algorithm.")')
       elseif (imethod == imethod_ullmann) then
          write (uout,'("# Using Ullmann''s graph matching algorithm.")')
       end if
       write (uout,'("# RMS of the atomic positions in ",A)') iunitname0(iunit)
       difstr = "RMS"
    end if
    if (imethod == imethod_gpdwf .or. imethod == imethod_powder .or. imethod == imethod_emd) then
       if (imethod == imethod_powder .and. sigma <= 0d0) then
          doguess = doguess0
          call ferror('struct_compare','SIGMA must be positive in the POWDER comparison',faterr,syntax=.true.)
          return
       end if

       ! read the lists of peaks
       allocate(pk(ns),lami(ns))
       havefiles = .false.
       do i = 1, ns
          if (fname_type(i) /= fname_peaks) cycle
          havefiles = .true.
          call pk(i)%from_peaks_file(fname(i),errmsg)
          if (len_trim(errmsg) > 0) &
             call ferror("struct_compare","error reading pattern " // string(i) // " from file " //&
                string(fname(i)) // ": " // errmsg,faterr)
          if (pk(i)%npeak == 0) &
             call ferror("struct_compare","no peaks in pattern " // string(i) // ": " // slabel(i),faterr)
       end do

       ! Radiation. The wavelength (lambda) and polarization (fpol) of
       ! the calculated patterns are, in order of preference: the
       ! LAMBDA and FPOL keywords, the values in the peaks files if
       ! they all have the same, the defaults. The angles in a list of
       ! peaks are at the wavelength given by the LAMBDA keyword or,
       ! if it is not used, the wavelength in its file or, if it has
       ! none, lambda.
       lamf = -1d0
       if (.not.lambdaset) then
          call common_value(pk%havelambda .and. fname_type(1:ns) == fname_peaks,pk%lambda,lamf,ok)
          if (lamf > 0d0 .and. ok) lambda = lamf
          if (.not.ok) &
             write (uout,'("# The peaks files have different wavelengths: using the default for the rest.")')
       end if
       if (.not.fpolset) then
          call common_value(pk%havefpol .and. fname_type(1:ns) == fname_peaks,pk%fpol,fpolf,ok)
          if (fpolf >= 0d0 .and. ok) fpol = fpolf
          if (.not.ok) &
             write (uout,'("# The peaks files have different polarizations: using the default.")')
       end if
       lami = lambda
       if (.not.lambdaset) then
          where (pk%havelambda .and. fname_type(1:ns) == fname_peaks) lami = pk%lambda
       end if
       isreflambda = (abs(lambda - xrpd_lambda_def) < xrpd_lambda_eps)

       ! The patterns are compared using the angles of the reflections
       ! at the reference wavelength, so the peak widths have the same
       ! meaning regardless of the wavelength. The 2*theta range at
       ! the reference wavelength (xinir to xendr) is, in order of
       ! preference: the TH2INI and XEND keywords (angles at lambda),
       ! the range common to all the lists of peaks (their limits or,
       ! if they have none, their first and last peaks plus a margin),
       ! the default range. The reflections that are not observable at
       ! the reference wavelength (d < lambda_ref/2) are not compared.
       th2iniset = (th2ini >= 0d0)
       xendset = (xend >= 0d0)
       xinir = -1d0
       xendr = -1d0
       if (th2iniset) then
          call xrpd_th2_change_lambda(th2ini,lambda,xrpd_lambda_def,xinir)
          if (xinir < 0d0) then
             doguess = doguess0
             call ferror('struct_compare','invalid 2*theta range',faterr,syntax=.true.)
             return
          end if
       end if
       if (xendset) then
          xb = xrpd_th2_max(lambda)
          if (xend > xb) then
             xend = xb
             call ferror('struct_compare','XEND reduced to ' // string(xend,'f',decimal=4) //&
                ': reflections with d < ' // string(0.5d0*xrpd_lambda_def,'f',decimal=4) //&
                ' ang are not compared',warning)
          end if
          call xrpd_th2_change_lambda(xend,lambda,xrpd_lambda_def,xendr)
          if (xendr < 0d0) xendr = 180d0
       end if
       if (havefiles .and. (xinir < 0d0 .or. xendr < 0d0)) then
          xar0 = 0d0
          xbr0 = 180d0
          do i = 1, ns
             if (fname_type(i) /= fname_peaks) cycle
             call pk(i)%get_range(lami(i),xa,xb)
             call xrpd_th2_change_lambda(xa,lami(i),xrpd_lambda_def,xar)
             call xrpd_th2_change_lambda(xb,lami(i),xrpd_lambda_def,xbr)
             if (xar < 0d0) xar = 180d0
             if (xbr < 0d0) xbr = 180d0
             xar0 = max(xar0,xar)
             xbr0 = min(xbr0,xbr)
          end do
          if (xinir < 0d0) xinir = xar0
          if (xendr < 0d0) xendr = xbr0
       end if
       if (xinir < 0d0) xinir = xrpd_th2ini_def
       if (xendr < 0d0) xendr = xrpd_th2end_def

       ! the range at lambda, for the calculated patterns
       if (.not.th2iniset) then
          call xrpd_th2_change_lambda(xinir,xrpd_lambda_def,lambda,th2ini)
          if (th2ini < 0d0) then
             doguess = doguess0
             call ferror('struct_compare','wavelength too long for the 2*theta range',faterr,syntax=.true.)
             return
          end if
       end if
       if (.not.xendset) then
          call xrpd_th2_change_lambda(xendr,xrpd_lambda_def,lambda,xend)
          if (xend < 0d0) then
             xend = 180d0
             call xrpd_th2_change_lambda(xend,lambda,xrpd_lambda_def,xendr)
          end if
       end if
       if (xinir >= xendr .or. th2ini >= xend) then
          doguess = doguess0
          if (havefiles .and. .not.(th2iniset .or. xendset)) then
             call ferror('struct_compare','the 2*theta ranges of the peaks files do not overlap',faterr,syntax=.true.)
          else
             call ferror('struct_compare','invalid 2*theta range',faterr,syntax=.true.)
          end if
          return
       end if
       if (.not.isreflambda) &
          write (uout,'("# Wavelength (ang): ",A)') string(lambda,'f',decimal=6)
       if (.not.isreflambda .or. th2iniset .or. havefiles) then
          write (uout,'("# Initial and final 2*theta: ",A," ",A)') &
             string(th2ini,'f',decimal=4), string(xend,'f',decimal=4)
       end if
       if (.not.isreflambda .and. imethod == imethod_gpdwf) &
          call xrpd_print_kernel_info("# ",alpha,sigma,lambda,0.5d0*(th2ini+xend))

       ! The lists of peaks: convert to the angles at the reference
       ! wavelength and remove the peaks outside the range (in POWDER,
       ! keep those with tails inside the range).
       tshift = sigma * sqrt(-2d0 * log(1d-25)) ! peak tails in POWDER
       pad = 1d-10
       if (imethod == imethod_powder) pad = tshift
       do i = 1, ns
          if (fname_type(i) /= fname_peaks) cycle
          if (abs(lami(i) - lambda) > xrpd_lambda_eps) then
             write (uout,'("# Wavelength (ang) of pattern ",A," (",A,"): ",A)') string(i), slabel(i),&
                string(lami(i),'f',decimal=6)
          elseif (.not.lambdaset .and. .not.pk(i)%havelambda .and. lamf > 0d0) then
             write (uout,'("# Wavelength (ang) of pattern ",A," (",A,"), not given in the file: ",A)') &
                string(i), slabel(i), string(lami(i),'f',decimal=6)
          end if
          call pk(i)%change_lambda(lami(i),xrpd_lambda_def,ndis)
          call pk(i)%restrict(xinir-pad,xendr+pad,ndrop)
          if (ndis + ndrop > 0) &
             write (uout,'("# Peaks outside the 2*theta range in pattern ",A," (",A,"), not compared: ",A)') &
                string(i), slabel(i), string(ndis+ndrop)
          if (pk(i)%npeak == 0) &
             call ferror("struct_compare","no peaks in the 2*theta range in pattern " // string(i) // ": " //&
                slabel(i),faterr)
       end do
    end if
    if (epsreduce > 0d0) then
       write (uout,'("# REDUCE: Only repeated/unique structures will be listed, at difference level: ",A)') &
          string(epsreduce,'e',10,4)
       allocate(irepeat(ns))
       irepeat = 0
    end if

    ! allocate space for difference/rms values
    allocate(diff(ns,ns))
    diff = 1d0

    if (imethod == imethod_gpdwf) then
       ! crystals: GPWDF

       ! calculate all the peak lists
       allocate(xp(ns),ndisv(ns))
       ndisv = 0
       ncount = 0
       ierr = 0
       lerrmsg%s = ""
       !$omp parallel do private(lerrs) schedule(dynamic)
       do i = 1, ns
          !$omp critical (ncount_)
          ncount = ncount + 1
          if (mod(ncount-1,msg_counter) == 0) &
             write (uout,'("  ... calculating pattern ",A," of ",A,".")') string(ncount), string(ns)
          !$omp end critical (ncount_)
          if (fname_type(i) == fname_peaks) then
             ! already in the range and at the reference wavelength
             xp(i) = pk(i)
             cycle
          elseif (fname_type(i) == fname_current) then
             call xp(i)%from_crystal(s%c,th2ini,xend,lambda,fpol,.false.,.false.,lerrs)
          else
             call xp(i)%from_crystal(c(i),th2ini,xend,lambda,fpol,.false.,.false.,lerrs)
          end if
          if (len(lerrs) > 0) then
             ! report the first pattern that fails
             !$omp critical (errmsg_)
             if (ierr == 0 .or. i < ierr) then
                ierr = i
                lerrmsg%s = "error calculating pattern " // string(i) // " from file " //&
                   string(fname(i)) // ": " // lerrs
             end if
             !$omp end critical (errmsg_)
             cycle
          end if

          ! angles at the reference wavelength; the reflections that
          ! are not observable are removed
          call xp(i)%change_lambda(lambda,xrpd_lambda_def,ndisv(i))
       end do
       !$omp end parallel do
       if (len_trim(lerrmsg%s) > 0) &
          call ferror("struct_compare",lerrmsg%s,faterr)
       do i = 1, ns
          if (fname_type(i) /= fname_peaks) call check_discard(i,ndisv(i),xp(i)%npeak)
       end do
       deallocate(ndisv)
       write (uout,'("  ... finished calculating patterns")')

       ! self-correlation
       allocate(xnorm(ns))
       lerrmsg%s = ""
       !$omp parallel do private(lerrs) schedule(dynamic)
       do i = 1, ns
          call crosscorr_gaussian(xp(i),xp(i),alpha,sigma,xnorm(i),lerrs,.false.)
          if (len_trim(lerrs) > 0) then
             !$omp critical (errmsg_)
             lerrmsg%s = lerrs
             !$omp end critical (errmsg_)
          end if
       end do
       !$omp end parallel do
       if (len_trim(lerrmsg%s) > 0) &
          call ferror("struct_compare","error calculating Gaussian crosscorrelation",faterr)
       xnorm = sqrt(abs(xnorm))

       ! calculate the overlap between diffraction patterns
       diff = 0d0
       ncount = 0
       do i = 1, ns
          ncount = ncount + 1
          if (mod(i-1,msg_counter) == 0) &
             write (uout,'("  ... comparing pattern ",A," of ",A,".")') string(i), string(ns)
          if (epsreduce > 0d0) then
             if (irepeat(i) > 0) cycle
          end if

          lerrmsg%s = ""
          !$omp parallel do private(xnorm2,lerrs) schedule(dynamic)
          do j = i+1, ns
             if (epsreduce > 0d0) then
                if (irepeat(j) > 0) cycle
             end if
             call crosscorr_gaussian(xp(i),xp(j),alpha,sigma,xnorm2,lerrs,.false.)
             if (allocated(lerrs)) then
                if (len_trim(lerrs) > 0) then
                   !$omp critical (errmsg_)
                   lerrmsg%s = lerrs
                   !$omp end critical (errmsg_)
                end if
             end if
             diff(i,j) = max(1d0 - xnorm2 / xnorm(i) / xnorm(j),0d0)
             diff(j,i) = diff(i,j)

             if (epsreduce > 0d0) then
                if (diff(i,j) < epsreduce) irepeat(j) = i
             end if
          end do
          !$omp end parallel do
          if (len_trim(lerrmsg%s) > 0) &
             call ferror("struct_compare","error calculating Gaussian crosscorrelation",faterr)
       end do
       deallocate(xnorm,xp)
       write (uout,'("  ... finished comparing patterns")')

    elseif (imethod == imethod_powder .or. imethod == imethod_rdf) then
       ! crystals: POWDER and RDF
       allocate(iha(npts,ns),singleatom(ns),t(npts))
       singleatom = -1

       if (imethod == imethod_powder .and..not.isreflambda) then
          ! range for the peak calculation at lambda: include the
          ! peaks outside the range whose tails are inside
          call xrpd_th2_change_lambda(max(xinir-tshift,1d-2),xrpd_lambda_def,lambda,xinil)
          call xrpd_th2_change_lambda(min(xendr+tshift,180d0),xrpd_lambda_def,lambda,xendl)
          if (xendl < 0d0) xendl = 180d0
       end if

       ncount = 0
       !$omp parallel do private(tini,tend,nor,n,xaux) firstprivate(t,ih,th2p,ip) schedule(dynamic)
       do i = 1, ns
          !$omp critical (ncount_)
          ncount = ncount + 1
          if (mod(ncount-1,msg_counter) == 0) &
             write (uout,'("  ... calculating pattern ",A," of ",A,".")') string(ncount), string(ns)
          !$omp end critical (ncount_)

          if (fname_type(i) == fname_peaks) then
             ! the peaks are already at the reference wavelength
             n = pk(i)%npeak
             call synthetic_powder(xinir,xendr,npts,sigma,pk(i)%th2(1:n),pk(i)%ip(1:n),t,ih)
             iha(:,i) = ih

             ! normalize the integral of abs(ih)
             tini = ih(1)**2
             tend = ih(npts)**2
             nor = (2d0 * sum(ih(2:npts-1)**2) + tini + tend) * (xendr - xinir) / 2d0 / real(npts-1,8)
             if (.not.(nor > 0d0)) &
                call ferror("struct_compare","no intensity in the 2*theta range in pattern " // string(i) //&
                   ": " // slabel(i),faterr)
             iha(:,i) = ih / sqrt(nor)
          else
             ! calculate the powder diffraction pattern
             if (imethod == imethod_powder) then
                if (isreflambda) then
                   call c(i)%powder(0,th2ini,xend,lambda,fpol,npts=npts,sigma=sigma,ishard=.false.,&
                      t=t,ih=ih)
                else
                   ! peaks at lambda, then the profile with the angles
                   ! at the reference wavelength
                   call c(i)%powder(1,xinil,xendl,lambda,fpol,th2p=th2p,ip=ip)
                   n = size(th2p,1)
                   allocate(xaux(n))
                   call xrpd_th2_change_lambda(th2p * 180d0 / pi,lambda,xrpd_lambda_def,xaux)
                   where (xaux < 0d0) ip = 0d0
                   call synthetic_powder(xinir,xendr,npts,sigma,xaux,ip,t,ih)
                   deallocate(xaux)
                end if

                ! normalize the integral of abs(ih)
                tini = ih(1)**2
                tend = ih(npts)**2
                nor = (2d0 * sum(ih(2:npts-1)**2) + tini + tend) * (xendr - xinir) / 2d0 / real(npts-1,8)
                if (.not.(nor > 0d0)) &
                   call ferror("struct_compare","no intensity in the 2*theta range in pattern " // string(i) //&
                      ": " // slabel(i),faterr)
                iha(:,i) = ih / sqrt(nor)
             else
                if (c(i)%ismolecule .and. c(i)%ncel == 1) then
                   ! a single atom has no RDF: compare the atomic numbers
                   singleatom(i) = c(i)%spc(c(i)%atcel(1)%is)%z
                else
                   call c(i)%rdf(0d0,xend,sigma,.false.,npts,t,ih)
                   iha(:,i) = ih
                end if
             end if
          end if
       end do
       !$omp end parallel do
       if (allocated(t)) deallocate(t)
       if (allocated(ih)) deallocate(ih)
       write (uout,'("  ... finished calculating patterns")')

       ! self-correlation
       allocate(xnorm(ns))
       if (imethod == imethod_powder) then
          h = (xendr-xinir) / real(npts-1,8)
       else
          ! the RDF grid goes from 0 to xend
          h = xend / real(npts-1,8)
       end if
       if (triangle_alpha / h >= real(npts,8)) &
          call ferror("struct_compare","the range of the comparison must be wider than " //&
             string(triangle_alpha,'f',decimal=1),faterr)

       ! the cross-correlation with triangle weight is the dot
       ! product with the pattern convolved with the triangle
       allocate(tg(npts))
       xnorm = 0d0
       !$omp parallel do firstprivate(tg) schedule(dynamic)
       do i = 1, ns
          if (singleatom(i) < 0) then
             call triangle_convolve(h,iha(:,i),triangle_alpha,tg)
             xnorm(i) = dot_product(iha(:,i),tg)
          end if
       end do
       !$omp end parallel do
       do i = 1, ns
          if (singleatom(i) < 0 .and. .not.(xnorm(i) > 0d0)) &
             call ferror("struct_compare","the pattern is zero in the comparison range for structure " //&
                string(i) // ": " // slabel(i),faterr)
       end do
       xnorm = sqrt(abs(xnorm))

       ! calculate the overlap between diffraction patterns
       diff = 0d0
       ncount = 0
       do i = 1, ns
          ncount = ncount + 1
          if (mod(i-1,msg_counter) == 0) &
             write (uout,'("  ... comparing pattern ",A," of ",A,".")') string(i), string(ns)
          if (epsreduce > 0d0) then
             if (irepeat(i) > 0) cycle
          end if
          if (singleatom(i) < 0) call triangle_convolve(h,iha(:,i),triangle_alpha,tg)
          !$omp parallel do schedule(dynamic)
          do j = i+1, ns
             if (epsreduce > 0d0) then
                if (irepeat(j) > 0) cycle
             end if
             if (singleatom(i) > 0 .and. singleatom(j) > 0) then
                if (singleatom(i) == singleatom(j)) then
                   diff(i,j) = 0d0
                else
                   diff(i,j) = 1d0
                end if
             else if (singleatom(i) > 0 .or. singleatom(j) > 0) then
                diff(i,j) = 1d0
             else
                diff(i,j) = max(1d0 - dot_product(tg,iha(:,j)) / xnorm(i) / xnorm(j),0d0)
             end if
             diff(j,i) = diff(i,j)

             if (epsreduce > 0d0) then
                if (diff(i,j) < epsreduce) irepeat(j) = i
             end if
          end do
          !$omp end parallel do
       end do
       deallocate(xnorm,tg)
       write (uout,'("  ... finished comparing patterns")')
    elseif (imethod == imethod_emd) then
       ! crystals: EMD
       allocate(na(ns),th2a(100,ns),iha(100,ns))
       do i = 1, ns
          if (fname_type(i) == fname_peaks) then
             ! already in the range and at the reference wavelength
             n = pk(i)%npeak
             th2p = pk(i)%th2(1:n)
             ip = pk(i)%ip(1:n)
          else
             ! calculate the powder diffraction pattern
             call c(i)%powder(0,th2ini,xend,lambda,fpol,npts=npts,sigma=sigma,ishard=.false.,&
                th2p=th2p,ip=ip,discardp=emd_discardp)
             n = size(ip,1)
             th2p(1:n) = th2p(1:n) * 180d0 / pi
          end if

          ! calculated patterns: angles at the reference wavelength;
          ! drop the reflections that are not observable
          ndis = 0
          if (fname_type(i) /= fname_peaks .and. .not.isreflambda .and. n > 0) then
             allocate(xaux(n))
             call xrpd_th2_change_lambda(th2p(1:n),lambda,xrpd_lambda_def,xaux)
             k = 0
             do j = 1, n
                if (xaux(j) < 0d0) cycle
                k = k + 1
                th2p(k) = xaux(j)
                ip(k) = ip(j)
             end do
             ndis = n - k
             n = k
             deallocate(xaux)
          end if
          call check_discard(i,ndis,n)

          ! normalize: the EMD compares distributions with the same
          ! total intensity
          nor = sum(ip(1:n))
          if (.not.(nor > 0d0)) &
             call ferror("struct_compare","no intensity in pattern " // string(i) // ": " // slabel(i),faterr)
          if (any(ip(1:n) < 0d0)) &
             call ferror("struct_compare","negative intensities in pattern " // string(i) // ": " // slabel(i),faterr)
          ip(1:n) = ip(1:n) / nor

          ! write it down
          if (n > size(th2a,1)) then
             call realloc(th2a,2*n,ns)
             call realloc(iha,2*n,ns)
          end if
          na(i) = n
          th2a(1:n,i) = th2p(1:n)
          iha(1:n,i) = ip(1:n)
       end do

       ! calculate the distance between diffraction patterns
       diff = 0d0
       do i = 1, ns
          do j = i+1, ns
             diff(i,j) = emd(1,na(i),th2a(1:na(i),i),iha(1:na(i),i),na(j),th2a(1:na(j),j),iha(1:na(j),j),1)
             diff(j,i) = diff(i,j)
             if (epsreduce > 0d0) then
                if (diff(i,j) < epsreduce) irepeat(j) = i
             end if
          end do
       end do

    elseif (imethod == imethod_amd) then
       ! crystals: AMD
       allocate(iha(amd_imax,ns))
       do i = 1, ns
          ! calculate the AMD
          call c(i)%amd(amd_imax,iha(:,i))
       end do

       ! compare
       diff = 0d0
       allocate(ip(amd_imax))
       do i = 1, ns
          do j = i+1, ns
             ip = abs(iha(:,i)-iha(:,j))
             if (amd_norm == 0) then
                diff(i,j) = maxval(ip)
             elseif (amd_norm == 1) then
                diff(i,j) = sum(ip)
             else
                diff(i,j) = norm2(ip)
             end if
             diff(j,i) = diff(i,j)
             if (epsreduce > 0d0) then
                if (diff(i,j) < epsreduce) irepeat(j) = i
             end if
          end do
       end do
       deallocate(ip)
    else
       ! molecules, ullmann, sorted, and umeyama. We have already made sure
       ! that the atoms counts are the same, so now we need the permutation
       ! prepare...
       n = c(1)%ncel
       allocate(isperm(n),x1(3,n),x2(3,n))
       if (imethod == imethod_umeyama) then
          allocate(dref(n,n),ddg(n,n),ddh(n,n))
       elseif (imethod == imethod_ullmann) then
          mcon = 0
          do i = 1, ns
             do j = 1, n
                mcon = max(mcon,c(i)%nstar(j)%ncon)
             end do
          end do
          allocate(iz1(n),ncon1(n),idcon1(mcon,n),iz2(n),ncon2(n),idcon2(mcon,n))
       end if

       ! run over structure pairs
       diff = 0d0
       do i = 1, ns
          ! save the atomic coordinates to x1
          do k = 1, n
             x1(:,k) = c(i)%atcel(k)%r + c(i)%molx0
          end do
          if (imethod == imethod_umeyama) then
             call c(i)%distmatrix(dref,conn=.true.)
          elseif (imethod == imethod_ullmann) then
             idcon1 = 0
             do k = 1, n
                iz1(k) = c(i)%spc(c(i)%atcel(k)%is)%z
                ncon1(k) = c(i)%nstar(k)%ncon
                idcon1(1:ncon1(k),k) = c(i)%nstar(k)%idcon(1:ncon1(k))
             end do
          end if

          do j = i+1, ns

             if (imethod == imethod_umeyama) then
                ddg = dref
                call c(j)%distmatrix(ddh,conn=.true.)
                call umeyama_graph_matching(n,ddg,ddh,isperm)
                do k = 1, n
                   x2(:,k) = c(j)%atcel(isperm(k))%r + c(j)%molx0
                end do
                diffmin = rmsd_walker(x1,x2)
             elseif (imethod == imethod_ullmann) then
                idcon2 = 0
                do k = 1, n
                   iz2(k) = c(j)%spc(c(j)%atcel(k)%is)%z
                   ncon2(k) = c(j)%nstar(k)%ncon
                   idcon2(1:ncon2(k),k) = c(j)%nstar(k)%idcon(1:ncon2(k))
                end do
                call ullmann_graph_matching(iz1,ncon1,idcon1,iz2,ncon2,idcon2,nlist,list)

                diffmin = huge(1d0)
                do k = 1, nlist
                   isperm = list(:,k)
                   do l = 1, n
                      x2(:,l) = c(j)%atcel(isperm(l))%r + c(j)%molx0
                   end do
                   diff2 = rmsd_walker(x1,x2)
                   if (diff2 < diffmin) diffmin = diff2
                end do
             else
                do k = 1, n
                   x2(:,k) = c(j)%atcel(k)%r + c(j)%molx0
                end do
                diffmin = rmsd_walker(x1,x2)
             end if

             ! calculate the RMS
             diff(i,j) = diffmin
             diff(j,i) = diff(i,j)
             if (epsreduce > 0d0) then
                if (diff(i,j) < epsreduce) irepeat(j) = i
             end if
          end do
       end do
       diff = diff * dunit0(iunit)
       deallocate(isperm,x1,x2)
       if (allocated(dref)) deallocate(dref)
       if (allocated(ddg)) deallocate(ddg)
       if (allocated(ddh)) deallocate(ddh)
       if (allocated(iz1)) deallocate(iz1)
       if (allocated(ncon1)) deallocate(ncon1)
       if (allocated(idcon1)) deallocate(idcon1)
       if (allocated(iz2)) deallocate(iz2)
       if (allocated(ncon2)) deallocate(ncon2)
       if (allocated(idcon2)) deallocate(idcon2)
    endif

    ! write output
    if (ns == 2) then
       write (uout,'("+ ",A," = ",A)') string(difstr), string(diff(1,2),'e',12,6)
    else
       do i = 0, (ns-1)/5
          write (uout,'(99(A," "))') string(tname,15,ioj_center), &
             (string(slabel(5*i+j),15,ioj_center),j=1,min(5,ns-i*5))
          write (uout,'(99(A," "))') string(difstr,15,ioj_center), &
             (string(5*i+j,15,ioj_center),j=1,min(5,ns-i*5))
          do j = 1, ns
             do k = 1, min(5,ns-i*5)
                auxdif(k) = string(diff(j,5*i+k),'f',15,7,3)
                if (epsreduce > 0d0) then
                   if (diff(j,5*i+k) < epsreduce) auxdif(k) = string(" not-calculated")
                end if
             end do
             write (uout,'("  ",99(A," "))') string(slabel(j),15,ioj_left), &
                (auxdif(k),k=1,min(5,ns-i*5))
          end do
          write (uout,*)
       end do
    endif
    write (uout,*)

    ! reduce
    if (epsreduce > 0d0) then
       write (uout,'("+ List of unique structures (",A,"): ")') string(count(irepeat == 0))
       do i = 1, ns
          if (irepeat(i) == 0) write (uout,'(A,": ",A," with multiplicity ",A)') &
             string(i), slabel(i), string(count(irepeat == i) + 1)
       end do
       write (uout,*)

       write (uout,'("+ List of repeated structures (",A,"): ")') string(ns-count(irepeat == 0))
       do i = 1, ns
          if (irepeat(i) > 0) write (uout,'(A,": ",A," same as ",A,": ",A)') &
             string(i), slabel(i), string(irepeat(i)), slabel(irepeat(i))
       end do
       write (uout,*)

       deallocate(irepeat)
    end if

    ! clean up
    deallocate(diff)
    doguess = doguess0

  contains
    !> Label for structure i in the output: the origin of the crystal
    !> or molecule, or the file name if it is a list of peaks.
    function slabel(i) result(str)
      integer, intent(in) :: i
      character(len=:), allocatable :: str

      if (fname_type(i) == fname_peaks) then
         str = trim(fname(i))
      else
         str = c(i)%origin_label()
      end if

    end function slabel

    !> Common value (x) of the elements of val for which have is
    !> true, used for the radiation in the peaks files. Returns x = -1
    !> if there are none, and ok = .false. if they are not all equal.
    subroutine common_value(have,val,x,ok)
      logical, intent(in) :: have(:)
      real*8, intent(in) :: val(:)
      real*8, intent(out) :: x
      logical, intent(out) :: ok

      integer :: j

      x = -1d0
      ok = .true.
      do j = 1, size(val,1)
         if (.not.have(j)) cycle
         if (x < 0d0) x = val(j)
         ok = ok .and. (abs(val(j) - x) < 1d-4)
      end do

    end subroutine common_value

    !> Warn if ndis peaks with d < lambda_ref/2 were discarded from
    !> pattern i, and stop if no peaks are left (nleft).
    subroutine check_discard(i,ndis,nleft)
      integer, intent(in) :: i, ndis, nleft

      if (ndis > 0) &
         call ferror("struct_compare","discarded " // string(ndis) // " peaks with d < " //&
            string(0.5d0*xrpd_lambda_def,'f',decimal=4) // " ang in pattern " // string(i),warning)
      if (nleft <= 0) &
         call ferror("struct_compare","no peaks in pattern " // string(i) // ": " // slabel(i),faterr)

    end subroutine check_discard

  end subroutine struct_compare

  !> Compare structures, allowing deformation of one crystal into the
  !> other such as may be cause by temperature or pressure effects
  !> without a phase change. Variable-cell version of the POWDIFF
  !> comparison method in struct_compare.
  module subroutine struct_comparevc(s,line)
    use tools_io, only: lgetword, equal
    type(system), intent(in) :: s
    character*(*), intent(in) :: line

    integer :: lp
    character(len=:), allocatable :: word

    ! header and initalization
    lp = 1
    word = lgetword(line,lp)
    if (equal(word,'vcpwdf')) then
       call struct_comparevc_vcpwdf(s,line(lp:))
    elseif (equal(word,'vcgpwdf')) then
       call struct_comparevc_vcgpwdf(s,line(lp:))
    else
#ifdef HAVE_NLOPT
       call struct_comparevc_vcgpwdf(s,line)
#else
       call struct_comparevc_vcpwdf(s,line)
#endif
    end if

  end subroutine struct_comparevc

  !> COMPAREVC: vcpwdf version. Transform both cells to the primitive, then
  !> calculate the deformation that brings one into agreement with the other.
  !> Returns the minimal powder diffraction pattern (de Gelder) overlap. See:
  !>   Mayo et al., CrystEngComm 24 (2022) 8326-8338.
  subroutine struct_comparevc_vcpwdf(s,line)
    use citations, only: cite_print, cite_vcpwdf_2022
    use spglib, only: spg_delaunay_reduce, spg_standardize_cell
    use crystalmod, only: crystal, vcpwdf_compare
    use crystalseedmod, only: crystalseed
    use tools_math, only: matinv, m_c2x_from_cellpar, det3, m_x2c_from_cellpar
    use tools_io, only: getword, faterr, ferror, uout, string, isreal, equal, lgetword
    type(system), intent(in) :: s
    character*(*), intent(in) :: line

    type(crystalseed) :: seed
    integer :: lp
    character(len=:), allocatable :: file1, file2, errmsg, word, writefile
    type(crystal) :: c1, c2, c2out
    real*8 :: diff
    logical :: ok, noh
    real*8 :: powdiff_thr, max_elong, max_ang, max_vol

    real*8, parameter :: max_elong_def = 0.3d0 ! at most 30% elongation of cell lengths
    real*8, parameter :: max_ang_def = 20d0    ! at most 20 degrees change in angle
    real*8, parameter :: max_vol_def = 0.5d0 ! at most 50% change in volume

    ! header and initalization
    write (uout,'("* COMPAREVC: compare crystal structures allowing for deformed cells")')
    write (uout,'("+ VCPWDF method: exploring lattice deformations until a match is found")')
    call cite_print((/cite_vcpwdf_2022/),comment=.true.)
    write (uout,*)

    ! read the input files
    lp = 1
    file1 = getword(line,lp)
    if (len_trim(file1) == 0) &
       call ferror('struct_comparevc_vcpwdf','Missing first structure file',faterr)
    file2 = getword(line,lp)
    if (len_trim(file2) == 0) &
       call ferror('struct_comparevc_vcpwdf','Missing second structure file',faterr)

    max_elong = max_elong_def
    max_ang = max_ang_def
    max_vol = max_vol_def
    powdiff_thr = -1d0
    writefile = ""
    noh = .false.
    do while (.true.)
       word = lgetword(line,lp)
       if (equal(word,'thr')) then
          ok = isreal(powdiff_thr,line,lp)
          if (.not.ok) call ferror('struct_comparevc_vcpwdf','Wrong THR',faterr)
       elseif (equal(word,'maxelong')) then
          ok = isreal(max_elong,line,lp)
          if (.not.ok) call ferror('struct_comparevc_vcpwdf','Wrong MAXELONG',faterr)
       elseif (equal(word,'maxang')) then
          ok = isreal(max_ang,line,lp)
          if (.not.ok) call ferror('struct_comparevc_vcpwdf','Wrong MAXANG',faterr)
       elseif (equal(word,'maxvol')) then
          ok = isreal(max_vol,line,lp)
          if (.not.ok) call ferror('struct_comparevc_vcpwdf','Wrong MAXVOL',faterr)
       elseif (equal(word,'write')) then
          writefile = getword(line,lp)
       elseif (equal(word,'noh')) then
          noh = .true.
       elseif (len_trim(word) > 0) then
          if (.not.ok) call ferror('struct_comparevc_vcpwdf','Unknown keyword',faterr)
       else
          exit
       end if
    end do

    ! read the structures, force symmetry recalculation
    if (equal(file1,".")) then
       write (uout,'("+ Structure from currently loaded file: ",A)') s%c%origin_label()
       c1 = s%c
       file1 = s%c%origin_label()
    else
       write (uout,'("+ Reading the structure from: ",A)') trim(file1)
       call seed%read_any_file(file1,-1,errmsg)
       if (len_trim(errmsg) > 0) &
          call ferror('struct_comparevc_vcpwdf','error reading geometry file: ' // file1,faterr)
       if (noh) call seed%strip_hydrogens()
       call c1%struct_new(seed,errmsg)
       if (len_trim(errmsg) > 0) then
          call ferror('struct_drivers',errmsg,faterr,syntax=.true.)
          return
       end if
       call c1%calcsym(.false.,errmsg)
       if (len_trim(errmsg) > 0) &
          call ferror('struct_comparevc_vcpwdf','error recalculating symmetry: ' // file1,faterr)
    end if

    ! read the second structure, force symmetry recalculation
    if (equal(file2,".")) then
       write (uout,'("+ Structure from currently loaded file: ",A)') s%c%origin_label()
       c2 = s%c
       file2 = s%c%origin_label()
    else
       write (uout,'("+ Reading the structure from: ",A)') trim(file2)
       call seed%read_any_file(file2,-1,errmsg)
       if (len_trim(errmsg) > 0) &
          call ferror('struct_comparevc_vcpwdf','error reading geometry file: ' // file2,faterr)
       if (noh) call seed%strip_hydrogens()
       call c2%struct_new(seed,errmsg)
       if (len_trim(errmsg) > 0) then
          call ferror('struct_drivers',errmsg,faterr,syntax=.true.)
          return
       end if
       call c2%calcsym(.false.,errmsg)
       if (len_trim(errmsg) > 0) &
          call ferror('struct_comparevc_vcpwdf','error recalculating symmetry: ' // file1,faterr)
    end if

    ! run the comparison
    if (len(writefile) > 0) then
       call vcpwdf_compare(c1,c2,diff,errmsg,max_elong,max_ang,max_vol,powdiff_thr,c2out,verbose=.true.)
    else
       call vcpwdf_compare(c1,c2,diff,errmsg,max_elong,max_ang,max_vol,powdiff_thr,verbose=.true.)
    end if
    if (len_trim(errmsg) > 0) &
       call ferror('struct_comparevc_vcpwdf',errmsg,faterr)

    ! write the final structure to output
    if (len(writefile) > 0) then
       write (uout,'("+ Structure 2 written to file: ",A/)') trim(writefile)
       call c2out%write_any_file(writefile,errmsg)
       if (len_trim(errmsg) > 0) &
          call ferror('struct_comparevc_vcpwdf',errmsg,faterr)
    end if

  end subroutine struct_comparevc_vcpwdf

  !> COMPAREVC: vcgpwdf version. Do a global search over lattice
  !> deformations of the first structure to have a list of diffraction
  !> angles and intensities that best matches a second structure or an
  !> experimental pattern. See:
  !> Otero-de-la-Roza, J. Appl. Cryst. 57 (2024) 1401-1414 (doi:10.1107/S1600576724007489)
  subroutine struct_comparevc_vcgpwdf(s,line)
    use citations, only: cite_print, cite_gpwdf_2024
    use tools_io, only: uout, ferror, faterr
#ifdef HAVE_NLOPT
    use global, only: fileroot
    use crystalseedmod, only: crystalseed
    use crystalmod, only: crystal, xrpd_peaklist, xrpd_fpol_def,&
       gaussian_compare, xrpd_alpha_def, xrpd_lambda_def,&
       xrpd_sigma_def, xrpd_th2_change_lambda, xrpd_default_th2_range, xrpd_th2_max
    use struct_drivers, only: struct_crystal_input
    use tools_io, only: getword, tictac, lgetword, equal, string,&
       fopen_read, fclose, getline, isreal, isinteger, fopen_write, ioj_center
    use types, only: realloc
#endif
    type(system), intent(in) :: s
    character*(*), intent(in) :: line

#ifdef HAVE_NLOPT
    integer :: lp
    integer :: i
    real*8 :: diff
    real*8, allocatable :: t(:), ih(:)
    character(len=:), allocatable :: word, file1, errmsg, writefile
    type(crystal) :: c1, c2
    integer :: imode, lu, maxfeval
    real*8 :: th2ini, th2end, alpha, sigma, lambda, fpol, besteps, max_elong, max_ang
    real*8 :: xaux, dxdth2, th2ini0, th2end0
    logical :: ok, readc2, lambdaset, fpolset
    integer :: ndrop
    type(crystalseed) :: seed
    type(xrpd_peaklist) :: p2

    ! global block
    integer :: neval
    real*8 :: lastval
    real*8 :: bestval
    integer :: nbesteval

    ! parameters
    integer, parameter :: imode_sp = 0
    integer, parameter :: imode_local = 1
    integer, parameter :: imode_global = 2
    integer, parameter :: final_npts = 10001
#endif

    ! header and initalization
    write (uout,'("* COMPAREVC: compare crystal structures allowing for deformed cells")')
    write (uout,'("+ VCGPWDF method: global lattice search for maximal powder diffraction overlap")')
    call cite_print((/cite_gpwdf_2024/),comment=.true.)
    write (uout,*)

#ifndef HAVE_NLOPT
    call ferror("struct_comparevc_vcgpwdf","COMPARE VCGPWDF can only be used if the NLOPT library is available",faterr)
#else
    ! initialize
    lp = 1
    neval = 0
    lastval = -1d0
    bestval = 1.1d0
    nbesteval = 0
    lambda = xrpd_lambda_def

    ! read crystal structures
    lp = 1
    file1 = getword(line,lp)
    write (uout,'("  Crystal 1: ",A)') string(file1)
    if (file1 == ".") then
       c1 = s%c
    else
       call struct_crystal_input(file1,0,.false.,.false.,cr0=c1)
    end if
    word = getword(line,lp)
    write (uout,'("  Crystal 2: ",A)') string(word)
    if (word == ".") then
       c2 = s%c
       readc2 = .true.
    elseif (index(word,".peaks") > 0 .and. len(word) - index(word,".peaks") == 6) then
       call p2%from_peaks_file(word,errmsg)
       if (len_trim(errmsg) > 0) &
          call ferror("struct_comparevc_vcgpwdf",errmsg,faterr)
       readc2 = .false.
    else
       ! read crystal structure 2
       call struct_crystal_input(word,0,.false.,.false.,cr0=c2)
       readc2 = .true.
    end if

    ! read additional options
    call set_quick_params()
    alpha = xrpd_alpha_def
    sigma = xrpd_sigma_def
    fpol = xrpd_fpol_def
    lambdaset = .false.
    fpolset = .false.
    th2ini = -1d0
    th2end = -1d0
    writefile = ""
    imode = imode_global
    do while (.true.)
       word = lgetword(line,lp)
       if (equal(word,'sp')) then
          imode = imode_sp
       elseif (equal(word,'local')) then
          imode = imode_local
       elseif (equal(word,'global')) then
          imode = imode_global
       elseif (equal(word,'quick')) then
          call set_quick_params()
       elseif (equal(word,'safe')) then
          call set_safe_params()
       elseif (equal(word,'alpha')) then
          ok = isreal(alpha,line,lp)
          if (.not.ok) then
             call ferror("struct_comparevc_vcgpwdf","invalid alpha in gaucomp",faterr,syntax=.true.)
             return
          end if
       elseif (equal(word,'sigma')) then
          ok = isreal(sigma,line,lp)
          if (.not.ok) then
             call ferror("struct_comparevc_vcgpwdf","invalid sigma in gaucomp",faterr,syntax=.true.)
             return
          end if
       elseif (equal(word,'fpol')) then
          ok = isreal(fpol,line,lp)
          if (.not.ok) then
             call ferror("struct_comparevc_vcgpwdf","invalid fpol in gaucomp",faterr,syntax=.true.)
             return
          end if
          fpolset = .true.
       elseif (equal(word,'maxfeval')) then
          ok = isinteger(maxfeval,line,lp)
          if (.not.ok) then
             call ferror("struct_comparevc_vcgpwdf","invalid maxfeval in gaucomp",faterr,syntax=.true.)
             return
          end if
       elseif (equal(word,'besteps')) then
          ok = isreal(besteps,line,lp)
          if (.not.ok) then
             call ferror("struct_comparevc_vcgpwdf","invalid besteps in gaucomp",faterr,syntax=.true.)
             return
          end if
       elseif (equal(word,'lambda')) then
          ok = isreal(lambda,line,lp)
          if (.not.ok) then
             call ferror("struct_comparevc_vcgpwdf","invalid lambda in gaucomp",faterr,syntax=.true.)
             return
          end if
          lambdaset = .true.
       elseif (equal(word,'th2ini')) then
          ok = isreal(th2ini,line,lp)
          if (ok) ok = (th2ini >= 0d0)
          if (.not.ok) then
             call ferror("struct_comparevc_vcgpwdf","invalid th2ini in gaucomp",faterr,syntax=.true.)
             return
          end if
       elseif (equal(word,'th2end')) then
          ok = isreal(th2end,line,lp)
          if (ok) ok = (th2end >= 0d0)
          if (.not.ok) then
             call ferror("struct_comparevc_vcgpwdf","invalid th2end in gaucomp",faterr,syntax=.true.)
             return
          end if
       elseif (equal(word,'maxelong')) then
          ok = isreal(max_elong,line,lp)
          if (.not.ok) then
             call ferror("struct_comparevc_vcgpwdf","invalid max_elong in gaucomp",faterr,syntax=.true.)
             return
          end if
       elseif (equal(word,'maxang')) then
          ok = isreal(max_ang,line,lp)
          if (.not.ok) then
             call ferror("struct_comparevc_vcgpwdf","invalid max_ang in gaucomp",faterr,syntax=.true.)
             return
          end if
       elseif (equal(word,'write')) then
          writefile = getword(line,lp)
       else
          exit
       end if
    end do

    ! radiation, in order of preference: the LAMBDA and FPOL keywords,
    ! the peaks file, the defaults
    if (.not.readc2) then
       if (.not.lambdaset .and. p2%havelambda) then
          lambda = p2%lambda
          write (uout,'("  Wavelength from the peaks file (ang): ",A)') string(lambda,'f',decimal=6)
       end if
       if (.not.fpolset .and. p2%havefpol) then
          fpol = p2%fpol
          write (uout,'("  Polarization factor from the peaks file: ",A)') string(fpol,'f',decimal=4)
       end if
    end if
    if (lambda <= 0d0 .or. alpha < 0d0 .or. sigma < 0d0 .or. alpha + sigma <= 0d0 .or.&
       fpol < 0d0 .or. fpol > 1d0) then
       call ferror("struct_comparevc_vcgpwdf","invalid LAMBDA, ALPHA, SIGMA, or FPOL",faterr,syntax=.true.)
       return
    end if

    ! 2*theta range, in order of preference: the TH2INI and TH2END
    ! keywords; the limits in the peaks file or, if it has none, its
    ! first and last peaks plus a margin; for a crystal, the angles at
    ! this wavelength equivalent to the default range. The reflections
    ! that are not observable at the reference wavelength are not
    ! compared.
    if (readc2) then
       call xrpd_default_th2_range(lambda,th2ini0,th2end0)
       if (th2ini0 < 0d0 .and. th2ini < 0d0) then
          call ferror("struct_comparevc_vcgpwdf","wavelength too long for the default 2*theta range",&
             faterr,syntax=.true.)
          return
       end if
    else
       call p2%get_range(lambda,th2ini0,th2end0)
    end if
    if (th2ini < 0d0) th2ini = th2ini0
    if (th2end < 0d0) th2end = th2end0
    th2end = min(th2end,xrpd_th2_max(lambda))
    if (th2ini >= th2end) then
       call ferror("struct_comparevc_vcgpwdf","invalid 2*theta range: " // string(th2ini,'f',decimal=4) //&
          " to " // string(th2end,'f',decimal=4),faterr,syntax=.true.)
       return
    end if
    write (uout,'("  Initial and final 2*theta: ",A," ",A)') &
       string(th2ini,'f',decimal=4), string(th2end,'f',decimal=4)

    ! the pattern to compare with, in this range
    if (readc2) then
       call p2%from_crystal(c2,th2ini,th2end,lambda,fpol,.false.,.false.,errmsg)
       if (len_trim(errmsg) > 0) &
          call ferror("struct_comparevc_vcgpwdf",errmsg,faterr)
    else
       call p2%restrict(th2ini,th2end,ndrop)
       if (ndrop > 0) &
          write (uout,'("  Peaks in the file outside this range (not compared): ",A)') string(ndrop)
       if (p2%npeak == 0) &
          call ferror("struct_comparevc_vcgpwdf","no peaks in the 2*theta range",faterr)
    end if
    call xrpd_print_kernel_info("  ",alpha,sigma,lambda,0.5d0*(th2ini+th2end),p2)

    ! run the comparison
    call gaussian_compare(c1,p2,imode,diff,errmsg,seedout=seed,verbose0=.true.,&
       alpha0=alpha,lambda0=lambda,fpol0=fpol,maxfeval0=maxfeval,besteps0=besteps,&
       max_elong_def0=max_elong,max_ang_def0=max_ang,sigma0=sigma)

    if (len_trim(errmsg) > 0) &
       call ferror("struct_comparevc_vcgpwdf",errmsg,faterr)

    write (uout,'("+ DIFF = ",A/)') string(max(diff,0d0),'f',decimal=10)

    ! write to output
    if (len(writefile) > 0 .and. imode /= imode_sp) then
       call c1%struct_new(seed,errmsg)
       if (len_trim(errmsg) > 0) then
          call ferror('struct_drivers',errmsg,faterr,syntax=.true.)
          return
       end if

       ! write structure to output
       call c1%write_any_file(writefile,errmsg)
       if (len_trim(errmsg) > 0) &
          call ferror("struct_comparevc_vcgpwdf",errmsg,faterr)
       write (uout,'("+ Final structure written to ",A/)') trim(writefile)

       ! write diffraction patterns to output
       word = trim(fileroot) // "-final.xy"
       lu = fopen_write(word)
       ! (the peak width is sigma at the reference wavelength)
       call xrpd_th2_change_lambda(0.5d0*(th2ini+th2end),lambda,xrpd_lambda_def,xaux,dxdth2)
       if (xaux < 0d0) dxdth2 = 1d0
       call c1%powder(0,th2ini,th2end,lambda,fpol,final_npts,&
          sigma/dxdth2,.false.,t=t,ih=ih)
       write (lu,'("# ",A,A)') string("2*theta",13,ioj_center), string("Intensity",13,ioj_center)
       do i = 1, final_npts
          write (lu,'(A," ",A)') string(t(i),"f",15,7,ioj_center), &
             string(ih(i),"f",15,7,ioj_center)
       end do
       call fclose(lu)
       write (uout,'("+ Final diffraction pattern written to ",A/)') trim(word)
    end if
contains
  subroutine set_quick_params()
    use crystalmod, only: xrpd_besteps_def_quick, xrpd_maxfeval_def_quick,&
       xrpd_max_ang_def_quick, xrpd_max_elong_def_quick

    max_elong = xrpd_max_elong_def_quick
    max_ang = xrpd_max_ang_def_quick
    maxfeval = xrpd_maxfeval_def_quick
    besteps = xrpd_besteps_def_quick

  end subroutine set_quick_params
  subroutine set_safe_params()
    use crystalmod, only: xrpd_besteps_def_safe, xrpd_maxfeval_def_safe,&
       xrpd_max_elong_def_safe, xrpd_max_ang_def_safe

    max_elong = xrpd_max_elong_def_safe
    max_ang = xrpd_max_ang_def_safe
    maxfeval = xrpd_maxfeval_def_safe
    besteps = xrpd_besteps_def_safe

  end subroutine set_safe_params
#endif

  end subroutine struct_comparevc_vcgpwdf

  !> Write to the output, in lines starting with prefix, the width of
  !> the kernel used in the comparison of powder patterns by GPWDF,
  !> with parameters alpha and
  !> sigma (degrees at the reference wavelength, xrpd_lambda_def). If
  !> the wavelength (lambda, angstrom) is not the reference, give
  !> also the equivalent width at angle th2 (degrees). If the peak
  !> list p is given and has peak shapes, compare with the median
  !> width of its peaks (angles in p measured with lambda).
  subroutine xrpd_print_kernel_info(prefix,alpha,sigma,lambda,th2,p)
    use crystalmod, only: xrpd_peaklist, xrpd_kernel_fwhm, xrpd_th2_change_lambda,&
       xrpd_lambda_def
    use tools, only: qcksort
    use tools_io, only: uout, string
    character*(*), intent(in) :: prefix
    real*8, intent(in) :: alpha, sigma, lambda, th2
    type(xrpd_peaklist), intent(in), optional :: p

    real*8 :: fwhm, fwhml, fmed, xaux, dxdth2
    real*8, allocatable :: faux(:)

    real*8, parameter :: ratio_warn = 10d0

    ! the kernel width, at the reference wavelength and at lambda
    fwhm = xrpd_kernel_fwhm(alpha,sigma)
    call xrpd_th2_change_lambda(th2,lambda,xrpd_lambda_def,xaux,dxdth2)
    if (xaux < 0d0) dxdth2 = 1d0
    fwhml = fwhm / dxdth2
    write (uout,'(A,"Peak comparison width (FWHM, degrees): ",A," at the reference wavelength (",A," ang)")') &
       prefix, string(fwhm,'f',decimal=4), string(xrpd_lambda_def,'f',decimal=4)
    if (abs(dxdth2 - 1d0) > 1d-10) then
       write (uout,'(A,"  equivalent to ",A," at lambda = ",A," ang and 2*theta = ",A)') &
          prefix, string(fwhml,'f',decimal=4), string(lambda,'f',decimal=4), string(th2,'f',decimal=4)
    end if

    ! compare with the peaks in the pattern
    if (.not.present(p)) return
    if (.not.p%havepeakshape .or. p%npeak == 0) return
    faux = p%fwhm(1:p%npeak)
    call qcksort(faux)
    fmed = faux((p%npeak+1)/2)
    write (uout,'(A,"Median width of the peaks in the pattern (FWHM, degrees): ",A)') &
       prefix, string(fmed,'f',decimal=4)
    if (fmed <= 0d0) return
    if (fwhml > ratio_warn * fmed) then
       write (uout,'(A,"NOTE: the comparison width is ",A," times the median peak width. If the pattern")') &
          prefix, string(fwhml/fmed,'f',decimal=1)
       write (uout,'(A,"was not measured with this wavelength, use LAMBDA.")') prefix
    end if

  end subroutine xrpd_print_kernel_info

  !> Calculate the atomic environment of a point or all the
  !> non-equivalent atoms in the unit cell.
  module subroutine struct_environ(s,line)
    use systemmod, only: system
    use global, only: eval_next, dunit0, iunit, iunitname0
    use tools_io, only: string, lgetword, equal, ferror, faterr, string, uout,&
       ioj_right, ioj_center, zatguess, isinteger
    use param, only: bohrtoa, icrd_crys
    type(system), intent(inout), target :: s
    character*(*), intent(in) :: line

    real*8 :: up2d
    integer :: nat
    integer, allocatable :: eid(:), ishell(:), lvec(:,:)
    real*8, allocatable :: dist(:)
    integer :: lp, lp2
    character(len=:), allocatable :: word
    real*8 :: x0(3), x0in(3)
    logical :: doatoms, ok, groupshell
    logical, allocatable :: isdone(:)
    integer :: i, j, k, l, idx

    integer :: iat, iby, iat_mode, iby_mode
    integer, parameter :: inone = 0
    integer, parameter :: iznuc = 1
    integer, parameter :: iid = 2
    integer, parameter :: iidcel = 3

    up2d = 5d0 / bohrtoa

    x0 = 0d0
    doatoms = .true.
    iat = 0
    iat_mode = inone
    iby = 0
    iby_mode = inone
    groupshell = .false.

    ! parse input
    lp = 1
    do while (.true.)
       word = lgetword(line,lp)
       if (equal(word,"dist")) then
          ok = eval_next(up2d,line,lp)
          if (.not.ok) then
             call ferror('struct_environ','Wrong DIST syntax',faterr,line,syntax=.true.)
             return
          end if
          up2d = up2d / dunit0(iunit)
       elseif (equal(word,"point")) then
          ok = eval_next(x0(1),line,lp)
          ok = ok .and. eval_next(x0(2),line,lp)
          ok = ok .and. eval_next(x0(3),line,lp)
          if (.not.ok) then
             call ferror('struct_environ','Wrong POINT syntax',faterr,line,syntax=.true.)
             return
          end if
          doatoms = .false.
          x0in = x0
          if (s%c%ismolecule) &
             x0 = s%c%c2x(x0 / dunit0(iunit) - s%c%molx0)
       elseif (equal(word,"atom")) then
          doatoms = .true.
          lp2 = lp
          word = lgetword(line,lp)
          iat = zatguess(word)
          if (iat < 0) then
             lp = lp2
             ok = isinteger(iat,line,lp)
             if (.not.ok) &
                call ferror('struct_environ','Syntax error in ENVIRON/ATOM',faterr,line,syntax=.true.)
             iat_mode = iid
          else
             iat_mode = iznuc
          end if
       elseif (equal(word,"celatom")) then
          ok = isinteger(iat,line,lp)
          if (.not.ok) &
             call ferror('struct_environ','Syntax error in ENVIRON/CELATOM',faterr,line,syntax=.true.)
          iat_mode = iidcel
          doatoms = .true.
       elseif (equal(word,"by")) then
          lp2 = lp
          word = lgetword(line,lp)
          iby = zatguess(word)
          if (iby < 0) then
             lp = lp2
             ok = isinteger(iby,line,lp)
             if (.not.ok) &
                call ferror('struct_environ','Syntax error in ENVIRON/BY',faterr,line,syntax=.true.)
             iby_mode = iid
          else
             iby_mode = iznuc
          end if
       elseif (equal(word,"shell").or.equal(word,"shells")) then
          groupshell = .true.
       elseif (len_trim(word) > 0) then
          call ferror('struct_environ','Unknown extra keyword',faterr,line,syntax=.true.)
          return
       else
          exit
       end if
    end do

    write (uout,'("* ENVIRON")')
    if (doatoms) then
       allocate(isdone(s%c%nneq))
       isdone = .false.
       do i = 1, s%c%ncel
          idx = s%c%atcel(i)%idx
          if (iat_mode == iid .and. idx /= iat .or. isdone(idx)) cycle
          if (iat_mode == iznuc .and. s%c%spc(s%c%at(idx)%is)%z /= iat .or. isdone(idx)) cycle
          if (iat_mode == iidcel .and. i /= iat) cycle
          isdone(idx) = .true.

          if (iby_mode == iid) then
             call s%c%list_near_atoms(s%c%atcel(i)%x,icrd_crys,.true.,nat,eid,dist,&
                lvec,ishell,up2d=up2d,nid0=iby,nozero=.true.)
          elseif (iby_mode == iznuc) then
             call s%c%list_near_atoms(s%c%atcel(i)%x,icrd_crys,.true.,nat,eid,dist,&
                lvec,ishell,up2d=up2d,iz0=iby,nozero=.true.)
          else
             call s%c%list_near_atoms(s%c%atcel(i)%x,icrd_crys,.true.,nat,eid,dist,&
                lvec,ishell,up2d=up2d,nozero=.true.)
          end if

          write (uout,'("+ Environment of atom ",A," (spc=",A,", nid=",A,") at ",3(A," "))') &
             string(i), string(s%c%at(idx)%name), string(idx), &
             (string(s%c%atcel(i)%x(j),'f',length=10,decimal=6),j=1,3)

          if (groupshell) then
             call output_by_shell()
          else
             call output_by_distance()
          end if
          if (iat_mode == iid) exit
       end do
       deallocate(isdone)
    else
       if (iby_mode == iid) then
          call s%c%list_near_atoms(x0,icrd_crys,.true.,nat,eid,dist,lvec,ishell,up2d=up2d,nid0=iby)
       elseif (iby_mode == iznuc) then
          call s%c%list_near_atoms(x0,icrd_crys,.true.,nat,eid,dist,lvec,ishell,up2d=up2d,iz0=iby)
       else
          call s%c%list_near_atoms(x0,icrd_crys,.true.,nat,eid,dist,lvec,ishell,up2d=up2d)
       end if

       write (uout,'("+ Environment of point ",3(A," "))') (string(x0in(j),'f',length=10,decimal=6),j=1,3)

       if (groupshell) then
          call output_by_shell()
       else
          call output_by_distance()
       end if
    end if

  contains
    subroutine output_by_distance()
      integer :: mshel, cidx, nidx
      real*8 :: xx(3)

      mshel = maxval(ishell)
      write (uout,'("# Up to distance (",A,"): ",A)') iunitname0(iunit), string(up2d*dunit0(iunit),'f',length=10,decimal=6)
      write (uout,'("# Number of atoms in the environment: ",A)') string(nat)
      write (uout,'("# Number of atomic shells in the environment: ",A)') string(mshel)
      write (uout,'("# nid = non-equivalent list atomic ID. id = complete list atomic ID plus lattice vector (lvec).")')
      write (uout,'("# name = atomic name (symbol). spc = atomic species. dist = distance. shel = shell ID.")')
      if (s%c%ismolecule) then
         write (uout,'("#nid   id      lvec     name   spc  dist(",A,") shel          Coordinates (",A,") ")') &
            iunitname0(iunit), iunitname0(iunit)
      else
         write (uout,'("#nid   id      lvec     name   spc  dist(",A,") shel      Coordinates (cryst. coord.) ")') iunitname0(iunit)
      end if
      do j = 1, nat
         cidx = eid(j)
         nidx = s%c%atcel(cidx)%idx
         if (s%c%ismolecule) then
            xx = (s%c%atcel(cidx)%r + s%c%molx0) * dunit0(iunit)
         else
            xx = s%c%atcel(cidx)%x + lvec(:,j)
         end if

         write (uout,'("  ",2(A," "),"(",A," ",A," ",A,")",99(" ",A))') string(nidx,4,ioj_center), string(cidx,4,ioj_center),&
            (string(lvec(k,j),2,ioj_right),k=1,3), string(s%c%spc(s%c%atcel(cidx)%is)%name,7,ioj_center),&
            string(s%c%atcel(cidx)%is,2,ioj_right), string(dist(j)*dunit0(iunit),'f',12,6,4), string(ishell(j),3,ioj_center),&
            (string(xx(k),'f',12,8,4),k=1,3)
      end do
      write (uout,*)
    end subroutine output_by_distance

    subroutine output_by_shell()
      integer :: mshel, cidx, nidx, nneig, ishl0
      real*8 :: xx(3)

      mshel = maxval(ishell)
      write (uout,'("# Up to distance (",A,"): ",A)') iunitname0(iunit), string(up2d*dunit0(iunit),'f',length=10,decimal=6)
      write (uout,'("# Number of atoms in the environment: ",A)') string(nat)
      write (uout,'("# Number of atomic shells in the environment: ",A)') string(mshel)
      write (uout,'("# ishl = shell ID. nneig = number of neighbors in the shell. nid = non-equivalent list atomic ID.")')
      write (uout,'("# name = atomic name (symbol). spc = atomic species. dist = distance. Rest of fields are for a single")')
      write (uout,'("# representative of the shell: id = complete list atomic ID plus lattice vector (lvec) and coordinates. ")')
      if (s%c%ismolecule) then
         write (uout,'("#ishl nneig nid   name   spc  dist(",A,")  id     lvec            Coordinates (",A,") ")') &
            iunitname0(iunit), iunitname0(iunit)
      else
         write (uout,'("#ishl nneig nid   name   spc  dist(",A,")  id     lvec        Coordinates (cryst. coord.) ")')&
            iunitname0(iunit)
      end if
      k = 1
      main: do j = 1, mshel
         ishl0 = k
         do while (ishell(k) == j)
            k = k + 1
            if (k > nat) exit
         end do
         if (k == 1) exit
         nneig = k - ishl0

         cidx = eid(k-1)
         nidx = s%c%atcel(cidx)%idx
         if (s%c%ismolecule) then
            xx = (s%c%atcel(cidx)%r + s%c%molx0) * dunit0(iunit)
         else
            xx = s%c%atcel(cidx)%x + lvec(:,k-1)
         end if

         write (uout,'(7(A," "),"(",3(A," "),")",99(A," "))') string(j,5,ioj_center),&
            string(nneig,5,ioj_center), string(nidx,4,ioj_center),&
            string(s%c%spc(s%c%atcel(cidx)%is)%name,7,ioj_center), string(s%c%atcel(cidx)%is,2,ioj_right),&
            string(dist(k-1)*dunit0(iunit),'f',12,6,4), string(cidx,4,ioj_center),&
            (string(lvec(l,k-1),2,ioj_right),l=1,3), (string(xx(l),'f',12,8,4),l=1,3)
      end do main
      write (uout,*)

    end subroutine output_by_shell

  end subroutine struct_environ

  !> Calculate the coordination numbers of all atoms.
  module subroutine struct_coord(s,line)
    use systemmod, only: system
    use global, only: bondfactor, eval_next, iunit, dunit0, iunitname0
    use tools_io, only: ferror, faterr, zatguess, lgetword, equal, isinteger, ioj_center,&
       ioj_left, ioj_right, uout, string
    use param, only: atmcov, icrd_crys
    type(system), intent(inout), target :: s
    character*(*), intent(in) :: line

    character(len=:), allocatable :: word
    integer :: lp, i, j, k
    real*8, allocatable :: rad(:)
    real*8 :: fac, dd
    logical :: ok, dodist
    integer :: nat
    integer, allocatable :: eid(:), coord2(:,:), coord2sp(:,:), coord3(:,:,:), coord3sp(:,:,:)
    real*8, allocatable :: up2dsp(:,:)

    ! allocate the default radii
    fac = bondfactor
    allocate(rad(s%c%nspc))
    rad = 0d0
    do i = 1, s%c%nspc
       if (s%c%spc(i)%z > 0) then
          rad(i) = atmcov(s%c%spc(i)%z)
       end if
    end do

    ! parse the input
    dodist = .false.
    lp = 1
    do while (.true.)
       word = lgetword(line,lp)
       if (equal(word,"dist")) then
          ok = eval_next(dd,line,lp)
          if (.not.ok .or. dd <= 0d0) then
             call ferror('struct_coord','Wrong DIST keyword',faterr,line,syntax=.true.)
             return
          end if
          dodist = .true.
       elseif (equal(word,"fac")) then
          ok = eval_next(fac,line,lp)
          if (.not.ok .or. fac <= 0d0) then
             call ferror('struct_coord','Wrong FAC keyword',faterr,line,syntax=.true.)
             return
          end if
       elseif (len_trim(word) > 0) then
          call ferror('struct_coord','Unknown extra keyword',faterr,line,syntax=.true.)
          return
       else
          exit
       end if
    end do

    ! with DIST, all atoms within dd are coordinated, whatever FAC
    if (dodist) then
       fac = 1d0
       rad = 0.5d0 * dd / dunit0(iunit)
    end if

    ! some output
    write (uout,'("* COORD: calculation of coordination numbers")')
    write (uout,'("+ Atomic radii for all species")')
    write (uout,'("# Atoms i and j are coordinated if distance(i,j) <= fac*(radi+radj), fac = ",A)') &
       string(fac,'f',length=5,decimal=2,justify=ioj_left)
    write (uout,'("# Radii in ",A)') iunitname0(iunit)
    write (uout,'("# ",99(A," "))') string("spc",3,ioj_center), &
       string("Z",3,ioj_center), string("name",7,ioj_center),&
       string("rad",length=5,justify=ioj_center)
    do i = 1, s%c%nspc
       write (uout,'("  ",99(A," "))') string(i,3,ioj_center), &
          string(s%c%spc(i)%z,3,ioj_center), string(s%c%spc(i)%name,7,ioj_center),&
          string(rad(i)*dunit0(iunit),'f',length=5,decimal=2,justify=ioj_right)
    end do
    write (uout,*)

    ! calculate the coordination numbers (per atom)
    allocate(up2dsp(s%c%nspc,2),coord2(s%c%nneq,s%c%nspc))
    up2dsp = 0d0
    coord2 = 0
    do i = 1, s%c%nneq
       up2dsp(:,2) = fac * (rad + rad(s%c%at(i)%is))
       call s%c%list_near_atoms(s%c%at(i)%x,icrd_crys,.false.,nat,eid,up2dsp=up2dsp,nozero=.true.)
       do j = 1, nat
          coord2(i,s%c%atcel(eid(j))%is) = coord2(i,s%c%atcel(eid(j))%is) + 1
       end do
    end do
    deallocate(rad,up2dsp)

    ! output coordination numbers (per non-equivalent atom)
    write (uout,'("+ Pair coordination numbers (per non-equivalent atom in the cell)")')
    write (uout,'("# id = non-equivalent atom ID. mult = multiplicity. rest = atomic species (by name).")')
    write (uout,'("# ",99(A," "))') string("nid",4,ioj_center), string("name",7,ioj_center), &
       string("mult",5,ioj_center), (string(s%c%spc(j)%name,5,ioj_left),j=1,s%c%nspc), "total"
    do i = 1, s%c%nneq
       write (uout,'("  ",99(A," "))') string(i,4,ioj_center), string(s%c%spc(s%c%at(i)%is)%name,7,ioj_center), &
          string(s%c%at(i)%mult,5,ioj_center), (string(coord2(i,j),5,ioj_center),j=1,s%c%nspc),&
          string(sum(coord2(i,1:s%c%nspc)),5,ioj_center)
    end do
    write (uout,*)

    ! calculate the coordination numbers (per species)
    allocate(coord2sp(s%c%nspc,s%c%nspc))
    coord2sp = 0
    do i = 1, s%c%nneq
       do j = 1, s%c%nspc
          coord2sp(s%c%at(i)%is,j) = coord2sp(s%c%at(i)%is,j) + coord2(i,j) * s%c%at(i)%mult
       end do
    end do

    write (uout,'("+ Pair coordination numbers (per species)")')
    write (uout,'("# ",99(A," "))') string("spc",8,ioj_center), (string(s%c%spc(j)%name,5,ioj_center),j=1,s%c%nspc)
    do i = 1, s%c%nspc
       write (uout,'("  ",99(A," "))') string(i,3,ioj_center), string(s%c%spc(i)%name,5,ioj_center), &
          (string((coord2sp(i,j)+coord2sp(j,i))/2,5,ioj_center),j=1,s%c%nspc)
    end do
    write (uout,*)
    deallocate(coord2sp)

    ! calculate the number of triplets
    allocate(coord3(s%c%nneq,s%c%nspc,s%c%nspc))
    coord3 = 0
    do i = 1, s%c%nneq
       do j = 1, s%c%nspc
          do k = 1, s%c%nspc
             if (j == k) then
                coord3(i,j,k) = coord3(i,j,k) + coord2(i,j) * (coord2(i,k)-1) / 2
             else
                coord3(i,j,k) = coord3(i,j,k) + coord2(i,j) * coord2(i,k)
             end if
          end do
       end do
    end do

    write (uout,'("+ Triplet coordination numbers (per non-equivalent atom in the cell)")')
    write (uout,'("# Y runs over atoms in the cell: nid = non-equivalent atom ID. mult = multiplicity.")')
    write (uout,'("#  ---    Y    ---     X     Z")')
    write (uout,'("# nid   name   mult   spc   spc  X-Y-Z")')
    do i = 1, s%c%nneq
       do j = 1, s%c%nspc
          do k = j, s%c%nspc
             write (uout,'("  ",99(A," "))') string(i,4,ioj_center), string(s%c%spc(s%c%at(i)%is)%name,7,ioj_center), &
                string(s%c%at(i)%mult,5,ioj_center), string(s%c%spc(j)%name,5,ioj_center), string(s%c%spc(k)%name,5,ioj_center),&
                string((coord3(i,j,k)+coord3(i,k,j))/2,5,ioj_center)
          end do
       end do
    end do
    write (uout,*)

    ! calculate the triplet coordination numbers (per species)
    allocate(coord3sp(s%c%nspc,s%c%nspc,s%c%nspc))
    coord3sp = 0
    do i = 1, s%c%nneq
       do j = 1, s%c%nspc
          do k = 1, s%c%nspc
             coord3sp(s%c%at(i)%is,j,k) = coord3sp(s%c%at(i)%is,j,k) + coord3(i,j,k) * s%c%at(i)%mult
          end do
       end do
    end do

    write (uout,'("+ Triplet coordination numbers (per species)")')
    write (uout,'("#   Y     X     Z   X-Y-Z")')
    do i = 1, s%c%nspc
       do j = 1, s%c%nspc
          do k = j, s%c%nspc
             write (uout,'("  ",99(A," "))') string(s%c%spc(j)%name,5,ioj_center), string(s%c%spc(i)%name,5,ioj_center), &
                string(s%c%spc(k)%name,5,ioj_center), string((coord3sp(i,j,k)+coord3sp(i,k,j))/2,5,ioj_center)
          end do
       end do
    end do
    write (uout,*)

    deallocate(coord3,coord3sp)

  end subroutine struct_coord

  !> Calculate the coordination polyedra.
  module subroutine struct_polyhedra(s,line)
    use systemmod, only: system
    use tools_io, only: equali, zatguess, ferror, faterr, getword, uout, string, ioj_left, ioj_center
    use global, only: bondfactor, eval_next, dunit0, iunit, iunitname0
    use param, only: atmcov
    type(system), intent(inout), target :: s
    character*(*), intent(in) :: line

    character(len=:), allocatable :: at1, at2
    integer :: lp, is1, is2, iz1, iz2
    real*8 :: rdum, rmin, rmax, vol, dmin, dmax
    logical :: ok
    integer :: i, j, nat, nf, ier

    ! Initialize
    lp = 1

    ! Literal interpretation of the species
    at1 = getword(line,lp)
    at2 = getword(line,lp)
    is1 = 0
    is2 = 0
    do i = 1, s%c%nspc
       if (is1 == 0) then
          if (equali(at1,s%c%spc(i)%name)) &
             is1 = i
       end if
       if (is2 == 0) then
          if (equali(at2,s%c%spc(i)%name)) &
             is2 = i
       end if
    end do

    ! If not found, convert to atomic number and try that instead
    if (is1 == 0) then
       iz1 = zatguess(at1)
    else
       iz1 = s%c%spc(is1)%z
    end if
    if (is2 == 0) then
       iz2 = zatguess(at2)
    else
       iz2 = s%c%spc(is2)%z
    end if
    if (iz1 <= 0) &
       call ferror("struct_polyhedra","unrecognized atomic species: " // at1,faterr)
    if (iz2 <= 0) &
       call ferror("struct_polyhedra","unrecognized atomic species: " // at2,faterr)

    ! default distance range
    rmin = 0d0
    rmax = (atmcov(iz1) + atmcov(iz2)) * bondfactor
    ok = eval_next(rdum,line,lp)
    if (ok) rmax = rdum / dunit0(iunit)
    ok = eval_next(rdum,line,lp)
    if (ok) then
       rmin = rmax
       rmax = rdum / dunit0(iunit)
    end if

    write (uout,'("* POLYHEDRA: calculation of coordination polyhedra")')
    if (is1 == 0) then
       write (uout,'("  Center of the polyhedra: Z = ",A)') string(iz1)
    else
       write (uout,'("  Center of the polyhedra: ",A)') trim(s%c%spc(is1)%name)
    end if
    if (is2 == 0) then
       write (uout,'("  Vertex of the polyhedra: Z = ",A)') string(iz2)
    else
       write (uout,'("  Vertex of the polyhedra: ",A)') trim(s%c%spc(is2)%name)
    end if
    write (uout,'("  Distance range(",A,"): ",A," to ",A)') string(iunitname0(iunit)),&
       string(rmin*dunit0(iunit),'f',decimal=4), string(rmax*dunit0(iunit),'f',decimal=4)
    write (uout, '("# nid = non-equivalent atom ID. at = atomic name (symbol)")')
    write (uout, '("# cryst coords = crystallographic coordinates. nv = number of vertices.")')
    write (uout, '("# rmin = minimum vertex distance (",A,"), rmax = maximum vertex distance (",A,").")') &
       string(iunitname0(iunit)), string(iunitname0(iunit))
    write (uout, '("# nf = number of faces. volume = polyhedron volume (",A,"^3).")') string(iunitname0(iunit))
    write (uout,'("#nid at mult   ----- Cryst. coords. -----     nv   rmin       rmax      nf   volume")')
    do i = 1, s%c%nneq
       if (is1 == 0) then
          if (s%c%spc(s%c%at(i)%is)%z /= iz1) cycle
       else
          if (s%c%at(i)%is /= is1) cycle
       end if

       ! build the coordination polyhedron around this atom
       call s%c%coord_polyhedron(s%c%at(i)%x,is2,iz2,rmin,rmax,nat,dmin,dmax,nf,vol,ier)
       if (nat <= 3) cycle ! fewer than four vertices in range: no polyhedron
       if (ier /= 0) &
          call ferror("struct_polyhedra","qhull failed to triangulate the polyhedron.",faterr)

       write (uout,'(99(A," "))') string(i,3,ioj_left), &
          string(s%c%at(i)%name,4,ioj_center),string(s%c%at(i)%mult,3),&
          (string(s%c%at(i)%x(j),'f',length=10,decimal=6),j=1,3),&
          string(nat,3,ioj_center), string(dmin*dunit0(iunit),'f',length=10,decimal=6),&
          string(dmax*dunit0(iunit),'f',length=10,decimal=6), string(nf,3,ioj_center),&
          string(vol*dunit0(iunit)**3,'f',length=10,decimal=6)
    end do
    write (uout,*)

  end subroutine struct_polyhedra

  !> Calculate the packing ratio of the crystal.
  module subroutine struct_packing(s,line)
    use systemmod, only: system
    use global, only: eval_next, abort_requested
    use tools_io, only: ferror, faterr, uout, lgetword, equal, string
    use param, only: atmvdw, atmcov
    type(system), intent(inout) :: s
    character*(*), intent(in) :: line

    integer :: lp
    logical :: ok
    character(len=:), allocatable :: word
    real*8 :: prec
    real*8 :: vout
    integer :: whichuse = 0

    if (s%c%ismolecule) then
       call ferror("critic2","PACKING cannot be used with molecules",faterr,syntax=.true.)
       return
    end if

    ! default values
    prec = 1d-2
    whichuse = 0 ! 0 = nnm, 1 = vdw, 2 = cov

    ! header
    write (uout,'("* PACKING")')

    ! parse input
    lp = 1
    do while (.true.)
       word = lgetword(line,lp)
       if (equal(word,"vdw")) then
          whichuse = 1
       elseif (equal(word,"cov")) then
          whichuse = 2
       elseif (equal(word,"prec")) then
          ok = eval_next(prec,line,lp)
          if (.not.ok) then
             call ferror('struct_packing','Wrong PREC syntax',faterr,line,syntax=.true.)
             return
          end if
       elseif (len_trim(word) > 0) then
          call ferror('struct_packing','Unknown extra keyword',faterr,line,syntax=.true.)
          return
       else
          exit
       end if
    end do

    if (whichuse == 0) then
       write (uout,'("+ Packing ratio (%): ",A)') string(s%c%get_pack_ratio(),'f',10,4)
    else
       if (whichuse == 1) then
          vout = s%c%vdw_volume(prec,atmvdw)
       else
          vout = s%c%vdw_volume(prec,atmcov)
       end if
       if (abort_requested) return
       write (uout,'("+ Van der Waals volume: ",A," +- ",A)') &
          string(vout,'f',decimal=6), string(prec*vout,'f',decimal=6)
       write (uout,'("+ Interstitial volume (outside vdw spheres): ",A," +- ",A)') &
          string(s%c%omega-vout,'f',decimal=6), string(prec*vout,'f',decimal=6)
       write (uout,'("+ Cell volume: ",A)') string(s%c%omega,'f',decimal=6)
       write (uout,'("+ Packing ratio (%): ",A," +- ",A)') string(vout/s%c%omega*100d0,'f',decimal=6), &
          string(prec*vout/s%c%omega*100d0,'f',decimal=6)
    end if
    write (uout,*)

  end subroutine struct_packing

  !> Calculate the van der Waals volume of a crystal or molecule.
  module subroutine struct_vdw(s,line)
    use global, only: iunitname0, dunit0, iunit, abort_requested
    use systemmod, only: system
    use tools_io, only: ferror, faterr, uout, lgetword, equal, string
    use global, only: eval_next
    type(system), intent(inout) :: s
    character*(*), intent(in) :: line

    integer :: lp
    logical :: ok
    character(len=:), allocatable :: word
    real*8 :: vvdw, fac3
    real*8 :: prec

    ! default values
    prec = 1d-2

    ! header
    write (uout,'("* VDW")')

    ! parse input
    lp = 1
    do while (.true.)
       word = lgetword(line,lp)
       if (equal(word,"prec")) then
          ok = eval_next(prec,line,lp)
          if (.not.ok) then
             call ferror('struct_packing','Wrong PREC syntax in VDW',faterr,line,syntax=.true.)
             return
          end if
       elseif (len_trim(word) > 0) then
          call ferror('struct_packing','Unknown extra keyword',faterr,line,syntax=.true.)
          return
       else
          exit
       end if
    end do

    ! calculate vdw volume
    fac3 = dunit0(iunit)**3
    vvdw = s%c%vdw_volume(prec) * fac3
    if (abort_requested) return

    ! output
    write (uout,'("+ Requested relative std. deviation (sigma_{Vvdw}/Vvdw): ",A)') string(prec,'e',decimal=4)
    write (uout,'("+ Van der Waals volume (Vvdw): ",A," +- ",A," ",A,"^3")') &
       string(vvdw,'f',decimal=6), string(prec*vvdw,'f',decimal=6),&
       iunitname0(iunit)
    if (.not.s%c%ismolecule) then
       write (uout,'("+ Interstitial volume (outside vdw spheres): ",A," +- ",A," ",A,"^3")') &
          string(s%c%omega*fac3-vvdw,'f',decimal=6), string(prec*vvdw,'f',decimal=6),&
          iunitname0(iunit)
       write (uout,'("+ Cell volume: ",A," ",A,"^3")') string(s%c%omega*fac3,'f',decimal=6),&
          iunitname0(iunit)
       write (uout,'("+ Packing ratio (%): ",A," +- ",A)') string(vvdw/s%c%omega/fac3*100d0,'f',decimal=6), &
          string(prec*vvdw/s%c%omega/fac3*100d0,'f',decimal=6)
    end if
    write (uout,*)

  end subroutine struct_vdw

  !> Edit a molecular or crystal structure
  module subroutine struct_edit(s,verbose,line0)
    use systemmod, only: system
    use tools_io, only: uout, ucopy, uin, getline, lgetword, equal, ferror, faterr,&
       getword, isinteger, string
    use global, only: eval_next_real, iunit, iunit_fractional, iunit_bohr, iunit_ang,&
       iunitname0, dunit0
    use crystalmod, only: vacpos_center, vacpos_bottom
    use types, only: realloc
    type(system), intent(inout) :: s
    logical, intent(in) :: verbose
    character(len=*), intent(in), optional :: line0

    character(len=:), allocatable :: line, word, errmsg
    integer :: lp
    integer :: idx, nat, i, iunit_l, iaxis, ipos
    integer, allocatable :: iat(:)
    logical :: ok, dorelative, dofraction, changed, usesym, oneline, doortho, dokeepmol, docut

    real*8 :: x(3), rdum, vac0, thick0, cut, cutpos

    character(len=1), parameter :: axname(3) = (/"a","b","c"/)

    ! one-line form ("EDIT <subcommand> ..."): run the single subcommand given
    ! on the EDIT line instead of reading a block terminated by END
    oneline = present(line0)
    if (oneline) oneline = (len_trim(line0) > 0)

    if (verbose) then
       write (uout,'("* Edit the crystal or molecular structure (EDIT)")')
       write (uout,*)
    end if

    ! transform to the primitive?
    errmsg = "Invalid syntax"
    changed = .false.
    do
       if (oneline) then
          line = line0
       else
          if (.not.getline(uin,line,ucopy=ucopy)) exit
       end if
       lp = 1
       word = lgetword(line,lp)
       if (equal(word,"delete")) then
          word = lgetword(line,lp)

          nat = 0
          if (allocated(iat)) deallocate(iat)
          if (equal(word,"atoms") .or. equal(word,"atom")) then
             ! read the list of atoms
             allocate(iat(10))
             do while (.true.)
                word = getword(line,lp)
                if (len_trim(word) == 0) exit
                ok = isinteger(idx,word)
                if (.not.ok) then
                   errmsg = "invalid atom number in delete atoms"
                   goto 999
                end if
                if (idx < 1 .or. idx > s%c%ncel) then
                   errmsg = "atomic ID " // string(idx) // " outside valid range"
                   goto 999
                end if
                nat = nat + 1
                if (nat > size(iat,1)) call realloc(iat,2*nat)
                iat(nat) = idx
             end do
          elseif (equal(word,"molecules") .or. equal(word,"molecule")) then
             ! read the list of molecules
             allocate(iat(10))
             do while (.true.)
                word = getword(line,lp)
                if (len_trim(word) == 0) exit
                ok = isinteger(idx,word)
                if (.not.ok) then
                   errmsg = "invalid molecule number in delete atoms"
                   goto 999
                end if
                if (idx < 1 .or. idx > s%c%nmol) then
                   errmsg = "molecule ID " // string(idx) // " outside valid range"
                   goto 999
                end if
                do i = 1, s%c%ncel
                   if (s%c%idatcelmol(1,i) == idx) then
                      nat = nat + 1
                      if (nat > size(iat,1)) call realloc(iat,2*nat)
                      iat(nat) = i
                   end if
                end do
             end do
          elseif (equal(word,"hydrogen") .or. equal(word,"hydrogens")) then
             allocate(iat(s%c%ncel))
             nat = 0
             do i = 1, s%c%ncel
                if (s%c%spc(s%c%atcel(i)%is)%z == 1) then
                   nat = nat + 1
                   iat(nat) = i
                end if
             end do
          else
             goto 999
          end if
          if (nat > 0) then
             ! transform
             call s%c%edit_atom_list(nat,iat(1:nat),remove=.true.,errmsg=errmsg)
             if (len_trim(errmsg) > 0) goto 999
             changed = .true.
          end if
       elseif (equal(word,"move")) then
          ! read atom ID and position
          ok = isinteger(idx,line,lp)
          if (.not.ok) then
             errmsg = "invalid atom number in move"
             goto 999
          end if
          if (idx < 1 .or. idx > s%c%ncel) then
             errmsg = "atomic ID " // string(idx) // " outside valid range"
             goto 999
          end if
          ok = eval_next_real(x(1),line,lp)
          ok = ok .and. eval_next_real(x(2),line,lp)
          ok = ok .and. eval_next_real(x(3),line,lp)

          ! parse the rest of the options
          if (s%c%ismolecule) then
             iunit_l = iunit
          else
             iunit_l = iunit_fractional
          end if
          usesym = .false.
          dorelative = .false.
          do while (.true.)
             word = lgetword(line,lp)
             if (equal(word,"relative")) then
                dorelative = .true.
             elseif (equal(word,"nneq")) then
                usesym = .true.
             elseif (equal(word,"bohr")) then
                iunit_l = iunit_bohr
             elseif (equal(word,"ang").or.equal(word,"angstrom")) then
                iunit_l = iunit_ang
             elseif (len_trim(word) == 0) then
                exit
             else
                errmsg = "unknown extra keyword: " // word
                goto 999
             end if
          end do

          ! transform
          call s%c%move_atom(idx,x,iunit_l,usesym,dorelative,errmsg=errmsg)
          if (len_trim(errmsg) > 0) goto 999
          changed = .true.

       elseif (equal(word,"cellmove")) then
          ! read axis/volume
          word = lgetword(line,lp)
          if (equal(word,"a")) then
             iaxis = 1
          elseif (equal(word,"b")) then
             iaxis = 2
          elseif (equal(word,"c")) then
             iaxis = 3
          elseif (equal(word,"alpha")) then
             iaxis = -1
          elseif (equal(word,"beta")) then
             iaxis = -2
          elseif (equal(word,"gamma")) then
             iaxis = -3
          elseif (equal(word,"volume").or.equal(word,"vol").or.equal(word,"v")) then
             iaxis = 0
          else
             errmsg = "unknown keyword in cellmove: " // word
             goto 999
          end if

          ! read displacement
          ok = eval_next_real(rdum,line,lp)
          if (.not.ok) then
             errmsg = "invalid numerical argument in cellmove"
             goto 999
          end if

          ! parse the rest of the options
          dofraction = .false.
          dorelative = .false.
          iunit_l = iunit
          do while (.true.)
             word = lgetword(line,lp)
             if (equal(word,"relative")) then
                dorelative = .true.
             elseif (equal(word,"fraction")) then
                dofraction = .true.
             elseif (equal(word,"bohr")) then
                iunit_l = iunit_bohr
             elseif (equal(word,"ang").or.equal(word,"angstrom")) then
                iunit_l = iunit_ang
             elseif (len_trim(word) == 0) then
                exit
             else
                errmsg = "unknown extra keyword: " // word
                goto 999
             end if
          end do

          ! transform
          call s%c%move_cell(iaxis,rdum,iunit_l,dorelative,dofraction,errmsg=errmsg)
          if (len_trim(errmsg) > 0) goto 999
          changed = .true.

       elseif (equal(word,"vacuum")) then
          ! VACUUM {A|B|C} len.r [BOHR|ANG] [CENTER|BOTTOM] [CUT x.r] [ORTHOGONAL] [KEEPMOL]
          word = lgetword(line,lp)
          iaxis = 0
          if (len_trim(word) == 1) iaxis = index("abc",trim(word))
          if (iaxis == 0) then
             errmsg = "unknown axis in vacuum: " // word
             goto 999
          end if

          ! read the vacuum length
          ok = eval_next_real(rdum,line,lp)
          if (.not.ok) then
             errmsg = "invalid numerical argument in vacuum"
             goto 999
          end if

          ! parse the rest of the options
          ipos = vacpos_center
          doortho = .false.
          dokeepmol = .false.
          docut = .false.
          iunit_l = iunit
          do while (.true.)
             word = lgetword(line,lp)
             if (equal(word,"center")) then
                ipos = vacpos_center
             elseif (equal(word,"bottom")) then
                ipos = vacpos_bottom
             elseif (equal(word,"cut")) then
                docut = eval_next_real(cut,line,lp)
                if (.not.docut) then
                   errmsg = "invalid position of the cut in vacuum"
                   goto 999
                end if
             elseif (equal(word,"orthogonal")) then
                doortho = .true.
             elseif (equal(word,"keepmol")) then
                dokeepmol = .true.
             elseif (equal(word,"bohr")) then
                iunit_l = iunit_bohr
             elseif (equal(word,"ang").or.equal(word,"angstrom")) then
                iunit_l = iunit_ang
             elseif (len_trim(word) == 0) then
                exit
             else
                errmsg = "unknown extra keyword: " // word
                goto 999
             end if
          end do
          rdum = rdum / dunit0(iunit_l)

          ! transform; the cut is that of the largest gap unless given
          if (docut) then
             call s%c%vacuum_info(iaxis,dokeepmol,vac0,thick0,cut=cut,cutpos=cutpos)
          else
             call s%c%vacuum_info(iaxis,dokeepmol,vac0,thick0,cutpos=cutpos)
          end if
          call s%c%set_vacuum(iaxis,rdum,ipos,doortho,dokeepmol,cut=cutpos,errmsg=errmsg)
          if (len_trim(errmsg) > 0) goto 999
          changed = .true.
          if (verbose) then
             write (uout,'("+ Vacuum along the ",A," axis set to ",A," ",A," (it was ",A,")")') &
                axname(iaxis), string(rdum*dunit0(iunit),'f',decimal=4), string(iunitname0(iunit)),&
                string(vac0*dunit0(iunit),'f',decimal=4)
             write (uout,'("  Cell cut at ",A," = ",A," (cryst. coord.); slab thickness = ",A," ",A)') &
                axname(iaxis), string(cutpos,'f',decimal=4), string(thick0*dunit0(iunit),'f',decimal=4),&
                string(iunitname0(iunit))
             write (uout,*)
          end if

       elseif (equal(word,"relax")) then
          ! EDIT RELAX ff.s [file.s] [thresh.r]: relax the geometry with force
          ! field ff (file = EAM potential file, EAM only)
          call struct_relax(s,line,lp,verbose,errmsg)
          if (len_trim(errmsg) > 0) goto 999
          changed = .true.

       elseif (equal(word,"end") .or. equal(word,"endedit")) then
          exit
       elseif (len_trim(word) > 0) then
          goto 999
       end if
       if (oneline) exit ! one-line form: a single subcommand, no END
    end do

    ! wrap up
    if (changed) then
       call s%reset_fields()
       if (verbose) &
          call s%report(.true.,.true.,.true.,.true.,.true.,.true.,.false.)
    end if

    return
999 continue

    call ferror('struct_edit',errmsg,faterr,line,syntax=.true.)

  end subroutine struct_edit

  !> Relax the geometry of system s with a built-in/library force
  !> field. Runs a FIRE relaxation, printing the per-step energy and
  !> maximum force, updates the structure in place, and reports the
  !> final energy. errmsg is set on error (empty on success).
  subroutine struct_relax(s,line,lp,verbose,errmsg)
    use systemmod, only: system
    use dynamics, only: mdrun, md_relax
    use energy, only: ff_backend_applicable, ff_backend_label, ff_name_to_backend, ff_eam
    use tools_io, only: uout, lgetword, getword, string, isreal
    use global, only: eval_next_real
    use param, only: hartoev, bohrtoa
    type(system), intent(inout) :: s
    character(len=*), intent(in) :: line
    integer, intent(inout) :: lp
    logical, intent(in) :: verbose
    character(len=:), allocatable, intent(out) :: errmsg

    integer, parameter :: maxstep = 5000
    real*8, parameter :: thresh_default = 1d-4 ! hartree/bohr

    type(mdrun) :: md
    character(len=:), allocatable :: word, ffname, eamfile
    integer :: backend, method, istep, lp2, lp3
    real*8 :: thresh, fmax, rtmp
    logical :: converged, ok

    errmsg = ""

    ! force-field identifier (uff/dreiding/gfn2/gfn1/gfnff/tip4p)
    word = lgetword(line,lp)
    call ff_name_to_backend(word,backend,method,ok)
    if (.not.ok) then
       errmsg = "unknown force field in EDIT RELAX: " // trim(word)
       return
    end if
    ffname = ff_backend_label(backend,method)

    ! EAM takes the potential file next (case-sensitive; absent means pick one
    ! from the dat/eam catalogue). Only a token that is consumed *entirely* by
    ! isreal is the optional threshold below; isreal stops at the first
    ! character it cannot use, so without the length test a file called
    ! 2Cu.eam.alloy would be read as the number 2 and silently discarded.
    eamfile = ""
    if (backend == ff_eam) then
       lp2 = lp
       word = getword(line,lp)
       lp3 = 1
       if (isreal(rtmp,word,lp3)) then
          if (lp3 > len_trim(word)) then
             lp = lp2 ! a bare number: the threshold, not a file name
          else
             eamfile = word
          end if
       else
          eamfile = word
       end if
    end if

    ! optional max-force convergence threshold (hartree/bohr); keep the default
    ! when absent (eval_next_real zeroes its output on a failed parse)
    thresh = thresh_default
    if (eval_next_real(rtmp,line,lp)) then
       thresh = rtmp
       if (thresh <= 0d0) then
          errmsg = "the EDIT RELAX force threshold must be positive"
          return
       end if
    end if

    ! the force field must be applicable to this system; an explicitly named EAM
    ! potential bypasses the check, since applicability is then decided by that
    ! file (eam_setup errors if it does not cover every element)
    if (len_trim(eamfile) == 0 .and. .not.ff_backend_applicable(backend,s%c)) then
       if (backend == ff_eam) then
          ! the usual cause is an element no shipped potential covers, and the
          ! generic message gives the user nothing to act on
          errmsg = "no EAM potential in the catalogue covers this system; name one on "//&
             "the EDIT RELAX line, or add it to the catalogue with "//&
             "tools/add-eam-potential.sh (see dat/eam/README)"
       else
          errmsg = "the " // trim(ffname) // " force field is not available for this system"
       end if
       return
    end if
    if (s%c%ncel == 0) then
       errmsg = "there are no atoms to relax"
       return
    end if

    ! set up the FIRE relaxation
    call md%init(s%c,backend=backend,method=method,mode=md_relax,eamfile=eamfile,&
       errmsg=errmsg)
    if (len_trim(errmsg) > 0) then
       call md%free() ! release any partial calculator state (e.g. tblite/xtb handles)
       return
    end if

    if (verbose) then
       write (uout,'("+ Geometry relaxation (FIRE) with the ",A," force field")') trim(ffname)
       if (backend == ff_eam .and. allocated(md%cl%eam%file)) &
          write (uout,'("  potential: ",A)') trim(md%cl%eam%file)
       if (.not.s%c%ismolecule) &
          write (uout,'("  (fixed cell: atomic positions only, the lattice is not relaxed)")')
       write (uout,'("  max-force convergence threshold (hartree/bohr): ",A)') string(thresh,'e',decimal=4)
       write (uout,'("  max-force convergence threshold (eV/ang):       ",A)') &
          string(thresh*hartoev/bohrtoa,'e',decimal=4)
       write (uout,'(/"   step         energy (Ha)      max|F| (Ha/bohr)    max|F| (eV/ang)")')
    end if

    ! relaxation loop
    converged = .false.
    fmax = 0d0
    do istep = 1, maxstep
       call md%step(s%c)
       if (.not.md%ready) then
          ! a force-field evaluation failed mid-relaxation (e.g. tblite/xtb SCF
          ! non-convergence); abort rather than report a spurious convergence
          errmsg = md%fail_message("force-field evaluation failed during relaxation")
          call md%free()
          return
       end if
       fmax = maxval(norm2(md%f,1)) ! largest atomic force magnitude
       if (verbose) &
          write (uout,'(2X,I6,3X,A,3X,A,3X,A)') istep, &
          string(md%epot,'f',length=18,decimal=10), &
          string(fmax,'e',length=16,decimal=8), &
          string(fmax*hartoev/bohrtoa,'e',length=14,decimal=6)
       if (fmax < thresh) then
          converged = .true.
          exit
       end if
    end do

    ! adopt the relaxed geometry (re-derive symmetry and the cell)
    call s%c%rebuild_after_move(errmsg=errmsg)
    if (len_trim(errmsg) > 0) return

    if (verbose) then
       write (uout,*)
       if (converged) then
          write (uout,'("  relaxation converged in ",A," steps")') string(istep)
       else
          write (uout,'("  WARNING: relaxation did NOT converge in ",A," steps")') string(maxstep)
       end if
       write (uout,'("  final energy (hartree): ",A)') string(md%epot,'f',decimal=10)
       write (uout,'("  final energy (eV):      ",A)') string(md%epot*hartoev,'f',decimal=6)
       write (uout,'("  final max|force| (hartree/bohr): ",A)') string(fmax,'e',decimal=6)
       write (uout,*)
    end if

    call md%free()

  end subroutine struct_relax

  !> Build a new crystal from the current crystal by cell transformation
  module subroutine struct_newcell(s,line,verbose)
    use systemmod, only: system
    use crystalmod, only: nice_cell, origin_atom, origin_cm, origin_center, origin_inversion
    use tools_math, only: matinv
    use global, only: iunitname0, dunit0, iunit, eval_next
    use tools_io, only: uout, ferror, faterr, lgetword, equal, string, isinteger, ioj_left,&
       ioj_right
    use tools, only: delaunay_reduction
    use param, only: eye
    type(system), intent(inout) :: s
    character*(*), intent(in) :: line
    logical, intent(in) :: verbose

    character(len=:), allocatable :: word, errmsg
    logical :: ok, doprim, doforce, donice, doreach, changed
    integer :: lp, lp2, dotyp, i, j, k, inice, icrit, ibest, ib
    character(len=:), allocatable :: srmax0, snice
    integer, allocatable :: nc(:), ic0(:)
    type(nice_cell), allocatable :: cand(:)
    real*8 :: x0(3,3), t0(3), rdum(4)
    logical :: doinv, dorefine, isdir
    integer :: ivec(3), iaxis, iorig, idorig

    integer, parameter :: inice_def = 64

    if (s%c%ismolecule) then
       call ferror("struct_newcell","NEWCELL cannot be used with molecules",faterr,syntax=.true.)
       return
    end if

    write (uout,'("* Transformation to a new unit cell (NEWCELL)")')
    write (uout,*)

    ! transform to the primitive?
    lp = 1
    doprim = .false.
    doforce = .false.
    dorefine = .false.
    donice = .false.
    doreach = .false.
    inice = inice_def
    icrit = 0 ! the nicest cell by default
    dotyp = 0
    isdir = .false.
    ivec = 0
    iaxis = 0
    do while (.true.)
       word = lgetword(line,lp)
       if (equal(word,"standard")) then
          dotyp = 1
          doprim = .false.
       elseif (equal(word,"primitive")) then
          doforce = .false.
          dotyp = 1
          doprim = .true.
       elseif (equal(word,"primstd")) then
          doforce = .true.
          dotyp = 1
          doprim = .true.
       elseif (equal(word,"niggli")) then
          dotyp = 2
       elseif (equal(word,"delaunay")) then
          dotyp = 3
       elseif (equal(word,"refine")) then
          dorefine = .true.
       elseif (equal(word,"nice") .or. equal(word,"reach")) then
          if (equal(word,"nice")) then
             donice = .true.
          else
             doreach = .true.
          end if
          lp2 = lp
          ok = isinteger(inice,line,lp)
          if (.not.ok) then
             lp = lp2
             inice = inice_def
          end if
          inice = max(inice,1)
       elseif ((donice.or.doreach) .and. equal(word,"mindisp")) then
          icrit = 1
       elseif (equal(word,"orient")) then
          ! ORIENT {HKL h.i k.i l.i|UVW u.i v.i w.i} [A|B|C] [PRIMITIVE] [ORIGIN x0.r y0.r z0.r]
          ! (the options are read below, with those of the lattice vectors)
          if (dotyp /= 0 .or. donice .or. doreach .or. dorefine) then
             call ferror("struct_newcell","ORIENT cannot be combined with other cell transformations",&
                faterr,line,syntax=.true.)
             return
          end if
          dotyp = 4
          word = lgetword(line,lp)
          if (equal(word,"hkl")) then
             isdir = .false.
          elseif (equal(word,"uvw")) then
             isdir = .true.
          else
             call ferror("struct_newcell","Expected HKL or UVW after ORIENT",faterr,line,syntax=.true.)
             return
          end if
          ok = isinteger(ivec(1),line,lp)
          ok = ok .and. isinteger(ivec(2),line,lp)
          ok = ok .and. isinteger(ivec(3),line,lp)
          if (.not.ok) then
             call ferror("struct_newcell","Wrong indices in NEWCELL ORIENT",faterr,line,syntax=.true.)
             return
          end if
          exit
       elseif (equal(word,"origin")) then
          ! ORIGIN {x0.r y0.r z0.r|ATOM id.i|CM|CENTER|INVERSION}: move
          ! the origin of the cell, with the same lattice vectors
          ! (the origin is read below, with the options of the lattice vectors)
          if (dotyp /= 0 .or. donice .or. doreach .or. dorefine) then
             call ferror("struct_newcell","ORIGIN can only be used alone, with ORIENT or with the lattice"//&
                " vectors of the new cell",faterr,line,syntax=.true.)
             return
          end if
          dotyp = 5
          lp = 1
          exit
       else
          lp = 1
          exit
       end if
    end do

    if (donice .and. doreach) then
       call ferror("struct_newcell","NICE and REACH cannot be used together",faterr,line,syntax=.true.)
       return
    end if

    ! search for a nice cell or the cell with the longest reach
    if (donice .or. doreach) then
       call s%c%cell_nice_list(inice,nc,ic0,cand,errmsg,doreach=doreach)
       if (len_trim(errmsg) > 0) &
          call ferror("struct_newcell",errmsg,faterr)

       if (doreach) then
          write (uout,'("+ List of longest-reach cells with increasing size")')
          write (uout,'("# n = size of the supercell is n times the input cell.")')
          write (uout,'("# reach = half the length of the shortest lattice vector of the supercell (",A,").")') &
             string(iunitname0(iunit))
          if (icrit > 0) &
             write (uout,'("# reach0 = reach of the longest-reach cell of that size, for comparison")')
          write (uout,'("# nops = symmetry operations of the crystal compatible with the supercell lattice;")')
          write (uout,'("# nindep, ndisp = independent atoms and displacements")')
          if (icrit == 1) then
             write (uout,'("# For each size, the LONGEST-REACH cell among those with the FEWEST DISPLACEMENTS")')
             write (uout,'("# of that size.")')
          else
             write (uout,'("# For each size, over all the sublattices of that size, the LONGEST-REACH cell; the")')
             write (uout,'("# most symmetric one when several tie, then the nicest.")')
          end if
          write (uout,'("# newcell transformation = use these parameters in a NEWCELL command to obtain the")')
          write (uout,'("# Delaunay-reduced cell of this sublattice")')
          srmax0 = ""
          if (icrit > 0) srmax0 = "reach0  "
          write (uout,'("#n   reach   ",A,"nops nindep ndisp  -- NEWCELL transformation --")') srmax0
       else
          write (uout,'("+ List of nice cells with increasing size")')
          write (uout,'("# n = size of the supercell is n times the input cell.")')
          write (uout,'("# rmax = radius of the largest sphere that fits in the supercell (",A,").")') &
             string(iunitname0(iunit))
          write (uout,'("# niceness = inverse of the cell skewness, higher is nicer, cubic cell = 1")')
          if (icrit > 0) &
             write (uout,'("# rmax0 = rmax of the nicest cell of that size, for comparison")')
          write (uout,'("# nops = symmetry operations of the crystal compatible with the supercell lattice;")')
          write (uout,'("# nindep, ndisp = independent atoms and displacements")')
          if (icrit == 1) then
             write (uout,'("# For each size, the NICEST cell among those with the FEWEST DISPLACEMENTS of that")')
             write (uout,'("# size.")')
          else
             write (uout,'("# For each size, over all the sublattices of that size, the NICEST cell; the most")')
             write (uout,'("# symmetric one when several tie.")')
          end if
          write (uout,'("# newcell transformation = use these parameters in a NEWCELL command to obtain this cell")')
          srmax0 = ""
          if (icrit > 0) srmax0 = "rmax0   "
          write (uout,'("#n   rmax   niceness  ",A,"nops nindep ndisp  -- NEWCELL transformation --")') srmax0
       end if
       do i = 1, inice
          call s%c%cell_nice_select(cand(ic0(i)+1:ic0(i)+nc(i)),icrit,ibest,errmsg,doreach=doreach)
          if (len_trim(errmsg) > 0) &
             call ferror("struct_newcell",errmsg,faterr)
          if (ibest == 0) cycle
          ib = ic0(i) + ibest
          ! the reach replaces rmax, and there is no niceness column
          snice = ""
          if (.not.doreach) snice = string(8d0 * cand(ib)%r**3 / (i*s%c%omega),'f',7,5) // " "
          srmax0 = ""
          if (icrit > 0) srmax0 = string(merge(cand(ic0(i)+1)%reach,cand(ic0(i)+1)%r,doreach)*dunit0(iunit),&
             'f',7,3) // " "
          write (uout,'(2(A," "),3A," ",2(A," ")," ",3(3(A," ")," "))') string(i,3,ioj_left),&
             string(merge(cand(ib)%reach,cand(ib)%r,doreach)*dunit0(iunit),'f',7,3),&
             snice, srmax0, string(cand(ib)%nops,4,ioj_right),&
             string(cand(ib)%nindep,6,ioj_right), string(cand(ib)%ndisp,5,ioj_right),&
             ((string(cand(ib)%m(j,k),length=2,justify=ioj_right),j=1,3),k=1,3)
       end do
       write (uout,*)
       return
    end if

    ! process the cell transformation
    t0 = 0d0
    x0 = 0d0
    errmsg = ""
    if (dotyp == 1) then
       x0 = s%c%cell_standard(doprim,doforce,dorefine,errmsg=errmsg)
       changed = any(abs(x0) > 1d-5)
    elseif (dotyp == 2) then
       x0 = s%c%cell_niggli(errmsg=errmsg)
       changed = any(abs(x0) > 1d-5)
    elseif (dotyp == 3) then
       x0 = s%c%cell_delaunay(errmsg=errmsg)
       changed = any(abs(x0) > 1d-5)
    elseif (dotyp == 5) then
       ! only the origin moves
       x0 = eye
    elseif (dotyp == 0) then
       ! read the vectors from the input
       ok = eval_next(rdum(1),line,lp)
       ok = ok .and. eval_next(rdum(2),line,lp)
       ok = ok .and. eval_next(rdum(3),line,lp)
       if (.not.ok) then
          call ferror("struct_newcell","Wrong syntax in NEWCELL",faterr,line,syntax=.true.)
          return
       end if

       lp2 = lp
       ok = eval_next(rdum(4),line,lp)
       if (ok) then
          x0(:,1) = rdum(1:3)
          x0(1,2) = rdum(4)
          ok = eval_next(x0(2,2),line,lp)
          ok = ok .and. eval_next(x0(3,2),line,lp)
          ok = ok .and. eval_next(x0(1,3),line,lp)
          ok = ok .and. eval_next(x0(2,3),line,lp)
          ok = ok .and. eval_next(x0(3,3),line,lp)
          if (.not.ok) then
             call ferror("struct_newcell","Wrong syntax in NEWCELL",faterr,line,syntax=.true.)
             return
          end if
       else
          lp = lp2
          do i = 1, 3
             x0(i,i) = rdum(i)
          end do
       end if
    end if

    ! the options of the lattice vectors: given, from ORIENT, or those
    ! of the current cell (ORIGIN)
    if (dotyp == 0 .or. dotyp >= 4) then
       doinv = .false.
       do while (.true.)
          word = lgetword(line,lp)
          i = 0
          if (dotyp == 4 .and. len_trim(word) == 1) i = index("abc",trim(word))
          if (equal(word,"origin")) then
             ! the new origin: calculated from the current structure, or
             ! a point in crystallographic coordinates of the current cell
             lp2 = lp
             word = lgetword(line,lp)
             iorig = 0
             idorig = 0
             if (equal(word,"atom")) then
                iorig = origin_atom
             elseif (equal(word,"cm")) then
                iorig = origin_cm
             elseif (equal(word,"center")) then
                iorig = origin_center
             elseif (equal(word,"inversion")) then
                iorig = origin_inversion
             end if
             if (iorig == 0) then
                lp = lp2
                ok = eval_next(t0(1),line,lp)
                ok = ok .and. eval_next(t0(2),line,lp)
                ok = ok .and. eval_next(t0(3),line,lp)
                if (.not.ok) then
                   call ferror("struct_newcell","Wrong ORIGIN syntax in NEWCELL",faterr,line,syntax=.true.)
                   return
                end if
             else
                if (iorig == origin_atom) then
                   if (.not.isinteger(idorig,line,lp)) then
                      call ferror("struct_newcell","Wrong atom in NEWCELL ORIGIN ATOM",faterr,line,syntax=.true.)
                      return
                   end if
                elseif ((iorig == origin_cm .or. iorig == origin_center) .and. dotyp /= 5) then
                   ! they depend on the contents of the cell, and the
                   ! new cell does not exist yet
                   call ferror("struct_newcell","ORIGIN CM and ORIGIN CENTER cannot be combined with a cell"//&
                      " transformation: use a separate NEWCELL ORIGIN",faterr,line,syntax=.true.)
                   return
                end if
                call s%c%cell_origin(iorig,idorig,t0,errmsg)
                if (len_trim(errmsg) > 0) then
                   call ferror("struct_newcell",errmsg,faterr,line,syntax=.true.)
                   return
                end if
             end if
          elseif (dotyp == 0 .and. (equal(word,"inv").or.equal(word,"inverse"))) then
             doinv = .true.
          elseif (i > 0 .and. iaxis == 0) then
             ! orient: the axis, once
             iaxis = i
          elseif (dotyp == 4 .and. equal(word,"primitive") .and. .not.doprim) then
             ! orient: the primitive cell, once (doprim is false on
             ! entry: orient does not combine with the standard cells)
             doprim = .true.
          elseif (len_trim(word) > 0) then
             call ferror('struct_newcell','Unknown extra keyword',faterr,line,syntax=.true.)
             return
          else
             exit
          end if
       end do
       if (doinv) call matinv(x0,3)

       ! orient the cell along a direction or perpendicular to a plane
       ! (the default axis is c)
       if (dotyp == 4) then
          if (iaxis == 0) iaxis = 3
          call s%c%cell_orient(ivec,isdir,iaxis,doprim,x0,errmsg)
       end if

       ! transform to the new crystal; nothing to do if only the origin
       ! moves and it moves by a lattice vector
       changed = (dotyp /= 5 .or. any(abs(t0 - nint(t0)) > 1d-10))
       if (changed .and. len_trim(errmsg) == 0) call s%c%newcell(x0,t0,errmsg=errmsg)
    end if

    ! report any error from the cell transformation
    if (len_trim(errmsg) > 0) then
       call ferror("struct_newcell",errmsg,faterr,line,syntax=.true.)
       return
    end if

    if (changed) then
       write (uout,'("  Lattice vectors of the new cell in the old setting (cryst. coord.):")')
       write (uout,'("    ",3(A," "))') (string(x0(i,1),'f',12,7,4),i=1,3)
       write (uout,'("    ",3(A," "))') (string(x0(i,2),'f',12,7,4),i=1,3)
       write (uout,'("    ",3(A," "))') (string(x0(i,3),'f',12,7,4),i=1,3)
       write (uout,'("  Origin translation: ",3(A," "))') (string(t0(i),'f',12,7,4),i=1,3)
       if (dotyp == 1 .and. dorefine) &
          write (uout,'("  Atomic positions have been refined.")')
       write (uout,*)

       ! reset all fields and properties to the default
       call s%reset_fields()

       ! report
       if (verbose) &
          call s%report(.true.,.true.,.true.,.true.,.true.,.true.,.false.)
    else
       write (uout,'("+ Cell transformation leads to the same cell: skipping."/)')
    end if

  end subroutine struct_newcell

  !> Driver for operations on crystal or molecular vibrations. If line0
  !> is not empty, it is a single sub-command given on the VIBRATIONS
  !> line. Otherwise, read sub-commands from the input until END (the
  !> VIBRATIONS ... ENDVIBRATIONS environment); this allows several
  !> operations on the same vibration data in one keyword.
  module subroutine struct_vibrations(s,line0,verbose)
    use global, only: eval_next, dunit0, iunit, iunitname0, vib_calculator, vib_memory, fileroot
    use tools_io, only: uout, uin, ucopy, getline, lgetword, getword, ferror, faterr,&
       equal, isinteger, string, ioj_right, fopen_write, fclose
    use crystalmod, only: supercell_matrix_from_ints, nice_cell, vib_calculator_from_name,&
       xdebye_select, xdebye_eval, xdebye_line,&
       vib_calculator_name
    use types, only: realloc
    use param, only: ivformat_unknown, ivformat_phonopy_fc2, vcalc_none, hartokjmol
    type(system), intent(inout) :: s
    character*(*), intent(in) :: line0
    logical, intent(in) :: verbose

    character(len=:), allocatable :: line, filename, word, mode, sline, errmsg, template
    character(len=:), allocatable :: dataset, scfile
    integer :: lp, lp0, ndim, idum, idim(9), smat(3,3), i, nq
    integer :: k, np, nk(3), i1, i2, i3, nq0, nimag
    integer :: nt, nqt, nz, npts, nusedm, ntotm, nimagm, lu, nrigid, inice, icrit, ibest, nrandom, rseed
    integer :: nirr, nopmesh, nopfc2, ngpts, nnegm, nqbadm
    integer, allocatable :: wq(:), nlowq(:)
    integer, allocatable :: nc(:), ic0(:)
    type(nice_cell), allocatable :: cand(:)
    real*8 :: dist, rk, q(3), q0(3), q1(3), qshift(3), fmin, fmax
    real*8 :: tmin, tmax, tstep, cutoff, sigma, rdum, zpe, fvib, svib, cv
    integer :: xdnp, xdne, xdnp0, xdne0, npairs
    real*8 :: ridge
    logical :: noridge
    real*8 :: xdr2, xddf, xddfkj, xdf0, xdfv, xdsv, xdcvv, xddsmax, xddcvmax
    logical :: doxdebye, xdasked, havexd
    character(len=:), allocatable :: qfile, dosfile, xdline, dropfile, sampling
    real*8 :: fminm, cuteffm
    real*8, allocatable :: qlist(:,:), tlist(:), tfreq(:,:), tqpt(:,:)
    real*8, allocatable :: fvibl(:), svibl(:), cvl(:), xdfl(:), xdsl(:), xdcvl(:), xdpar(:)
    logical, allocatable :: qprint(:)
    logical :: flipped, oneline, ok, doappend, domesh, dodos, plusminus, axes, docomm, doreal
    real*8 :: rkthermo
    logical :: ptdo, ptmol
    character(len=:), allocatable :: ptfile
    real*8 :: ptdev
    integer :: ptsum(3)
    real*8, allocatable :: ptproj(:,:,:), ptfl(:,:)

    ! default name of the file where CREATE_DISPLACEMENTS records how the
    ! displaced structures were generated, and where READ_FORCES looks for it
    character(len=*), parameter :: dataset_default = "critic2_disp.txt"

    ! header
    if (verbose) &
       write (uout,'("* VIBRATIONS: operations with vibrational frequencies and modes")')

    ! checks
    if (.not.s%isinit) &
       call ferror('struct_vibrations','System is not initialized',faterr)
    if (.not.s%c%isinit) &
       call ferror('struct_vibrations','A structure is required for VIBRATIONS',faterr)

    ! one sub-command on the VIBRATIONS line, or an environment terminated by END
    oneline = (len_trim(line0) > 0)

    do
       if (oneline) then
          line = line0
       else
          if (.not.getline(uin,line,ucopy=ucopy)) exit
       end if

       ! parse the line
       lp = 1
       word = lgetword(line,lp)
       if (len_trim(word) == 0) then
          ! blank line inside the environment
       elseif (equal(word,'end').or.equal(word,'endvibration').or.equal(word,'endvibrations')) then
          exit
       elseif (equal(word,'load')) then
          ! load frequencies and eigenvectors from a file; the format
          ! comes from the file name extension. Force constants are
          ! read with LOAD_FC2 and only with it.
          filename = getword(line,lp)
          if (len_trim(filename) == 0) &
             call ferror('struct_vibrations','LOAD needs a file name',faterr,line,syntax=.true.)
          if (verbose) &
             write (uout,'("  Loading vibrations file: ",A)') trim(filename)
          sline = line(lp:)

          call s%c%vib%read_file(s%c,filename,sline,ivformat_unknown,errmsg)
          if (len_trim(errmsg) > 0) &
             call ferror("struct_vibrations",errmsg,faterr)

       elseif (equal(word,'calculator')) then
          ! the electronic structure code: force-constant units, force
          ! outputs and default input format all follow from it
          mode = lgetword(line,lp)
          if (len_trim(mode) == 0) &
             call ferror('struct_vibrations','CALCULATOR needs the name of the code (qe, aims, vasp, ...)',&
                faterr,line,syntax=.true.)
          i = vib_calculator_from_name(mode)
          if (i == vcalc_none) &
             call ferror('struct_vibrations','unknown calculator: ' // trim(mode),faterr,line,syntax=.true.)
          vib_calculator = i
          if (verbose) &
             write (uout,'("+ Calculator set to: ",A)') vib_calculator_name(i)

       elseif (equal(word,'memory')) then
          ! the memory the force-constant regression may use, in GB
          ! unless the MB word follows
          if (.not.eval_next(rdum,line,lp)) &
             call ferror('struct_vibrations','MEMORY needs the amount of memory (GB, or MB with the MB word)',&
                faterr,line,syntax=.true.)
          if (rdum <= 0d0) &
             call ferror('struct_vibrations','the MEMORY must be positive',faterr,line,syntax=.true.)
          mode = lgetword(line,lp)
          if (equal(mode,'mb')) then
             rdum = rdum / 1024d0
          elseif (len_trim(mode) > 0 .and. .not.equal(mode,'gb')) then
             call ferror('struct_vibrations','unknown memory unit in MEMORY: ' // trim(mode),faterr,line,syntax=.true.)
          end if
          vib_memory = rdum
          if (verbose) &
             write (uout,'("+ Memory available to the force-constant regression: ",A," GB")') &
             string(vib_memory,'f',decimal=3)

       elseif (equal(word,'load_fc2')) then
          ! load a phonopy FORCE_CONSTANTS file. The file name is
          ! optional (it defaults to FORCE_CONSTANTS) and is resolved
          ! by the reader, together with the supercell; the units are
          ! those of the calculator.
          sline = line(lp:)
          call s%c%vib%read_file(s%c,"",sline,ivformat_phonopy_fc2,errmsg)
          if (len_trim(errmsg) > 0) &
             call ferror("struct_vibrations",errmsg,faterr)

          ! numerical checks on the force constants just read
          call s%c%vib%check_fc2(s%c,verbose,errmsg)
          if (len_trim(errmsg) > 0) &
             call ferror("struct_vibrations",errmsg,faterr)

       elseif (equal(word,'load_dynmat')) then
          ! force constants from the dynamical matrices at the wave
          ! vectors commensurate with the supercell (a phonopy
          ! qpoints.yaml written with WRITEDM): the inverse of the
          ! Fourier interpolation
          sline = line(lp:)
          call s%c%vib%load_dynmat(s%c,sline,verbose,errmsg)
          if (len_trim(errmsg) > 0) &
             call ferror("struct_vibrations",errmsg,faterr)

          ! numerical checks on the force constants just built
          call s%c%vib%check_fc2(s%c,verbose,errmsg)
          if (len_trim(errmsg) > 0) &
             call ferror("struct_vibrations",errmsg,faterr)

       elseif (equal(word,'born')) then
          ! the Born effective charges and the dielectric tensor (a
          ! phonopy BORN file, BORN by default) for the dipole-dipole
          ! correction of the force constants; NGPOINTS is the number
          ! of G-vectors in its reciprocal-space sum (by default chosen
          ! automatically; with the real-space sum the result does not
          ! depend on it)
          filename = ""
          ngpts = 0
          doreal = .true.
          do while (.true.)
             lp0 = lp
             mode = lgetword(line,lp)
             if (len_trim(mode) == 0) exit
             if (equal(mode,'ngpoints')) then
                if (.not.isinteger(ngpts,line,lp)) &
                   call ferror('struct_vibrations','NGPOINTS needs an integer in BORN',faterr,line,syntax=.true.)
                if (ngpts < 1) &
                   call ferror('struct_vibrations','NGPOINTS must be positive in BORN',faterr,line,syntax=.true.)
             elseif (equal(mode,'noreal')) then
                ! only the reciprocal-space part of the dipole-dipole
                ! interaction, as phonopy does by default
                doreal = .false.
             elseif (len_trim(filename) == 0) then
                lp = lp0
                filename = getword(line,lp)
             else
                call ferror('struct_vibrations','unknown keyword in BORN: ' // trim(mode),&
                   faterr,line,syntax=.true.)
             end if
          end do
          if (len_trim(filename) == 0) filename = "BORN"
          call s%c%vib%read_born(s%c,filename,ngpts,doreal,verbose,errmsg)
          if (len_trim(errmsg) > 0) &
             call ferror("struct_vibrations",errmsg,faterr)

       elseif (equal(word,'clear')) then
          ! CLEAR alone wipes everything; CLEAR FC2 and CLEAR FREQ
          ! wipe one half of the object, mirroring what LOAD does;
          ! CLEAR BORN removes the dipole-dipole correction
          mode = lgetword(line,lp)
          if (len_trim(mode) == 0) then
             call s%c%vib%end()
          elseif (equal(mode,'fc2').or.equal(mode,'force_constants')) then
             call s%c%vib%end(keepvibs=.true.)
          elseif (equal(mode,'freq').or.equal(mode,'frequencies')) then
             call s%c%vib%end(keepfc2=.true.)
          elseif (equal(mode,'born')) then
             call s%c%vib%clear_born()
          else
             call ferror('struct_vibrations','unknown keyword in CLEAR: ' // trim(mode),&
                faterr,line,syntax=.true.)
          end if

       elseif (equal(word,'create_displacements').or.equal(word,'displacements')) then
          ! the supercell (1, 3 or 9 integers anywhere on the line, or
          ! SUPERCELL file) and the options
          ndim = 0
          rk = -1d0
          dist = 0.02d0 ! bohr, phonopy's default for bohr-based codes
          template = ""
          scfile = ""
          dataset = dataset_default
          inice = 0
          icrit = 0 ! the nicest cell by default
          nrandom = 0
          rseed = -1
          plusminus = .false.
          axes = .false.
          do while (.true.)
             if (isinteger(idum,line,lp)) then
                ndim = ndim + 1
                if (ndim > 9) &
                   call ferror('struct_vibrations','too many integers in CREATE_DISPLACEMENTS',&
                      faterr,line,syntax=.true.)
                idim(ndim) = idum
                cycle
             end if
             mode = lgetword(line,lp)
             if (len_trim(mode) == 0) exit
             if (equal(mode,'random')) then
                ! random displacements of all atoms instead of the finite-difference list
                if (.not.eval_next(nrandom,line,lp)) then
                   call ferror('struct_vibrations','RANDOM needs the number of snapshots',faterr,line,syntax=.true.)
                   return
                end if
                if (nrandom < 1) then
                   call ferror('struct_vibrations','the number of RANDOM snapshots must be positive',&
                      faterr,line,syntax=.true.)
                   return
                end if
             elseif (equal(mode,'seed')) then
                if (.not.eval_next(rseed,line,lp)) then
                   call ferror('struct_vibrations','SEED needs an integer',faterr,line,syntax=.true.)
                   return
                end if
                if (rseed < 0) then
                   call ferror('struct_vibrations','the SEED must be a non-negative integer',faterr,line,syntax=.true.)
                   return
                end if
             elseif (equal(mode,'plusminus')) then
                plusminus = .true.
             elseif (equal(mode,'axes')) then
                ! +-a, +-b, +-c for every independent atom, not phonopy's directions
                axes = .true.
             elseif (equal(mode,'nice')) then
                ! choose the supercell of this size as NEWCELL NICE would
                if (.not.eval_next(inice,line,lp)) &
                   call ferror('struct_vibrations','NICE needs the size of the supercell',faterr,line,syntax=.true.)
                if (inice < 1) &
                   call ferror('struct_vibrations','the NICE size must be positive',faterr,line,syntax=.true.)
             elseif (equal(mode,'mindisp')) then
                icrit = 1
             elseif (equal(mode,'template')) then
                template = getword(line,lp)
                if (len_trim(template) == 0) &
                   call ferror('struct_vibrations','TEMPLATE needs a file name',faterr,line,syntax=.true.)
             elseif (equal(mode,'supercell')) then
                scfile = getword(line,lp)
                if (len_trim(scfile) == 0) &
                   call ferror('struct_vibrations','SUPERCELL needs a file name',faterr,line,syntax=.true.)
             elseif (equal(mode,'distance')) then
                if (.not.eval_next(dist,line,lp)) &
                   call ferror('struct_vibrations','error reading DISTANCE in CREATE_DISPLACEMENTS',&
                      faterr,line,syntax=.true.)
                dist = dist / dunit0(iunit)
             elseif (equal(mode,'dataset')) then
                dataset = getword(line,lp)
                if (len_trim(dataset) == 0) &
                   call ferror('struct_vibrations','DATASET needs a file name',faterr,line,syntax=.true.)
             elseif (equal(mode,'rklength').or.equal(mode,'rk')) then
                if (.not.eval_next(rk,line,lp)) &
                   call ferror('struct_vibrations','error reading RKLENGTH in CREATE_DISPLACEMENTS',&
                      faterr,line,syntax=.true.)
                if (rk <= 0d0) &
                   call ferror('struct_vibrations','RKLENGTH must be positive',faterr,line,syntax=.true.)
             else
                call ferror('struct_vibrations','unknown keyword in CREATE_DISPLACEMENTS: ' // trim(mode),&
                   faterr,line,syntax=.true.)
             end if
          end do

          if (nrandom == 0 .and. (rseed >= 0 .or. plusminus)) &
             call ferror('struct_vibrations','SEED and PLUSMINUS need RANDOM in CREATE_DISPLACEMENTS',&
                faterr,line,syntax=.true.)
          if (nrandom > 0 .and. axes) &
             call ferror('struct_vibrations','AXES and RANDOM cannot be combined in CREATE_DISPLACEMENTS',&
                faterr,line,syntax=.true.)

          ! NICE: pick the supercell of the requested size, as NEWCELL NICE
          ! would, and continue as if its nine integers had been typed
          if (inice > 0) then
             if (ndim > 0 .or. len_trim(scfile) > 0) then
                call ferror('struct_vibrations','NICE cannot be combined with the supercell matrix or &
                   &SUPERCELL',faterr,line,syntax=.true.)
                return
             end if
             call s%c%cell_nice_list(inice,nc,ic0,cand,errmsg,nmin=inice)
             if (len_trim(errmsg) > 0) &
                call ferror("struct_vibrations",errmsg,faterr)
             call s%c%cell_nice_select(cand(ic0(inice)+1:ic0(inice)+nc(inice)),icrit,ibest,errmsg,axes=axes)
             if (len_trim(errmsg) > 0) &
                call ferror("struct_vibrations",errmsg,faterr)
             if (ibest == 0) &
                call ferror('struct_vibrations','no supercell of size ' // string(inice) // ' found',faterr)
             ibest = ic0(inice) + ibest
             ndim = 9
             idim = reshape(cand(ibest)%m,(/9/))
             ! (the compatible operations, point group and independent
             ! atoms are reported by the displacement generation below)
             if (verbose) then
                write (uout,'("+ Supercell chosen by NICE ",A,": ",A," displacements; rmax of this cell ",&
                   &A," ",A,", of the nicest cell of this size ",A," ",A)') string(inice),&
                   string(cand(ibest)%ndisp),&
                   string(cand(ibest)%r*dunit0(iunit),'f',decimal=3), iunitname0(iunit),&
                   string(cand(ic0(inice)+1)%r*dunit0(iunit),'f',decimal=3), iunitname0(iunit)
                write (uout,'("  NEWCELL transformation: ",9(A," "))') (string(idim(k)),k=1,9)
             end if
          end if

          ! the supercell matrix, zero when it comes from a structure file
          smat = 0
          if (ndim > 0) then
             if (len_trim(scfile) > 0) &
                call ferror('struct_vibrations','give either the supercell matrix or SUPERCELL, not both',&
                   faterr,line,syntax=.true.)
             call supercell_matrix_from_ints(ndim,idim,.false.,smat,flipped,errmsg)
             if (len_trim(errmsg) > 0) &
                call ferror('struct_vibrations',errmsg,faterr,line,syntax=.true.)
             if (flipped .and. verbose) &
                write (uout,'("  Note: the supercell transformation has negative determinant; sign flipped")')
          elseif (len_trim(scfile) == 0) then
             call ferror('struct_vibrations','CREATE_DISPLACEMENTS needs a supercell (integers or SUPERCELL)',&
                faterr,line,syntax=.true.)
          end if

          if (rk > 0d0) then
             call s%c%create_displacements(smat,dist,template,dataset,scfile,verbose,errmsg,rklength=rk,&
                nrandom=nrandom,rseed=rseed,plusminus=plusminus,axes=axes)
          else
             call s%c%create_displacements(smat,dist,template,dataset,scfile,verbose,errmsg,&
                nrandom=nrandom,rseed=rseed,plusminus=plusminus,axes=axes)
          end if
          if (len_trim(errmsg) > 0) &
             call ferror("struct_vibrations",errmsg,faterr)

       elseif (equal(word,'read_forces')) then
          ! Where the calculated supercells are (a list or a * template,
          ! with or without the TEMPLATE/LIST keyword) and which
          ! displacement dataset describes them. Everything else --- the
          ! supercell, the displacement length, the reference structure
          ! and the displacement list --- comes from the dataset.
          filename = ""
          dataset = dataset_default
          npairs = 0
          ridge = -1d0
          noridge = .false.
          do while (.true.)
             lp0 = lp
             mode = lgetword(line,lp)
             if (len_trim(mode) == 0) exit
             if (equal(mode,'template').or.equal(mode,'list')) then
                filename = getword(line,lp)
                if (len_trim(filename) == 0) &
                   call ferror('struct_vibrations','TEMPLATE/LIST needs a file name',faterr,line,syntax=.true.)
             elseif (equal(mode,'pairs')) then
                ! fit only the first n data of a random dataset
                if (.not.eval_next(npairs,line,lp)) &
                   call ferror('struct_vibrations','PAIRS needs the number of pairs',faterr,line,syntax=.true.)
                if (npairs < 1) &
                   call ferror('struct_vibrations','PAIRS must be positive',faterr,line,syntax=.true.)
             elseif (equal(mode,'ridge')) then
                if (.not.eval_next(ridge,line,lp)) &
                   call ferror('struct_vibrations','RIDGE needs the ridge strength',faterr,line,syntax=.true.)
                if (ridge < 0d0) &
                   call ferror('struct_vibrations','the RIDGE strength must not be negative',faterr,line,syntax=.true.)
             elseif (equal(mode,'noridge')) then
                noridge = .true.
             elseif (equal(mode,'dataset')) then
                dataset = getword(line,lp)
                if (len_trim(dataset) == 0) &
                   call ferror('struct_vibrations','DATASET needs a file name',faterr,line,syntax=.true.)
             elseif (len_trim(filename) == 0) then
                ! the file name, given without a keyword
                lp = lp0
                filename = getword(line,lp)
             else
                call ferror('struct_vibrations','unknown keyword in READ_FORCES: ' // trim(mode),&
                   faterr,line,syntax=.true.)
             end if
          end do

          ! no ridge is a ridge of zero strength
          if (noridge) then
             if (ridge >= 0d0) &
                call ferror('struct_vibrations','RIDGE and NORIDGE are mutually exclusive',faterr,line,syntax=.true.)
             ridge = 0d0
          end if

          ! the dataset is what makes the displaced structures readable back
          inquire(file=dataset,exist=ok)
          if (.not.ok) &
             call ferror('struct_vibrations','displacement dataset file not found: ' // trim(dataset) //&
                '. It is written by CREATE_DISPLACEMENTS; give another one with DATASET',&
                faterr,line,syntax=.true.)

          call s%c%create_forces(filename,dataset,npairs,ridge,verbose,errmsg)
          if (len_trim(errmsg) > 0) &
             call ferror("struct_vibrations",errmsg,faterr)

          ! numerical checks on the resulting force constants
          call s%c%vib%check_fc2(s%c,verbose,errmsg)
          if (len_trim(errmsg) > 0) &
             call ferror("struct_vibrations",errmsg,faterr)

       elseif (equal(word,'calcq')) then
          ! One q-point on the CALCQ line, or a list read from the
          ! input until ENDCALCQ. Only ENDCALCQ closes the list: a bare
          ! END would be ambiguous with the one closing the VIBRATIONS
          ! environment.
          nq = 0
          if (allocated(qlist)) deallocate(qlist) ! CALCQ can be given more than once
          if (allocated(qprint)) deallocate(qprint)
          allocate(qlist(3,10),qprint(10))
          qfile = ""
          doappend = .false.

          ! a q-point on the CALCQ line itself
          lp0 = lp
          if (get3(line,lp,q)) then
             call addq(q,.true.)
          else
             lp = lp0
          end if

          ! options on the CALCQ line
          do while (.true.)
             mode = lgetword(line,lp)
             if (len_trim(mode) == 0) exit
             if (equal(mode,'file')) then
                qfile = getword(line,lp)
                if (len_trim(qfile) == 0) &
                   call ferror('struct_vibrations','FILE needs a file name in CALCQ',faterr,line,syntax=.true.)
             elseif (equal(mode,'append')) then
                doappend = .true.
             else
                call ferror('struct_vibrations','unknown keyword in CALCQ: ' // trim(mode),&
                   faterr,line,syntax=.true.)
             end if
          end do

          ! the list of q-points, unless one was given on the CALCQ line
          if (nq == 0) then
             do while (getline(uin,sline,ucopy=ucopy))
                lp = 1
                mode = lgetword(sline,lp)
                if (equal(mode,'endcalcq')) then
                   exit
                elseif (len_trim(mode) == 0) then
                   cycle
                elseif (equal(mode,'line')) then
                   ! a segment of a band path: two ends and the number of points
                   ok = get3(sline,lp,q0)
                   ok = ok .and. get3(sline,lp,q1)
                   ok = ok .and. eval_next(np,sline,lp)
                   if (.not.ok) &
                      call ferror('struct_vibrations','syntax is LINE q0x q0y q0z q1x q1y q1z npoints',&
                         faterr,sline,syntax=.true.)
                   np = max(np,2)
                   do k = 1, np
                      call addq(q0 + (q1 - q0) * real(k-1,8) / real(np-1,8),.false.)
                   end do
                elseif (equal(mode,'mesh')) then
                   ! a uniform grid, optionally shifted
                   ok = eval_next(nk(1),sline,lp)
                   ok = ok .and. eval_next(nk(2),sline,lp)
                   ok = ok .and. eval_next(nk(3),sline,lp)
                   if (.not.ok) &
                      call ferror('struct_vibrations','syntax is MESH n1 n2 n3 [SHIFT s1 s2 s3]',&
                         faterr,sline,syntax=.true.)
                   if (any(nk <= 0)) &
                      call ferror('struct_vibrations','the MESH divisions must be positive',&
                         faterr,sline,syntax=.true.)
                   qshift = 0d0
                   mode = lgetword(sline,lp)
                   if (equal(mode,'shift')) then
                      if (.not.get3(sline,lp,qshift)) &
                         call ferror('struct_vibrations','error reading SHIFT in MESH',faterr,sline,syntax=.true.)
                   elseif (len_trim(mode) > 0) then
                      call ferror('struct_vibrations','unknown keyword in MESH: ' // trim(mode),&
                         faterr,sline,syntax=.true.)
                   end if
                   do i1 = 1, nk(1)
                      do i2 = 1, nk(2)
                         do i3 = 1, nk(3)
                            q = (real((/i1,i2,i3/)-1,8) + qshift) / real(nk,8)
                            call addq(q,.false.)
                         end do
                      end do
                   end do
                else
                   ! a single q-point; the Q keyword is optional
                   if (.not.equal(mode,'q')) lp = 1
                   if (.not.get3(sline,lp,q)) &
                      call ferror('struct_vibrations','error reading a q-point in CALCQ (the list of &
                         &q-points is closed by ENDCALCQ)',faterr,sline,syntax=.true.)
                   call addq(q,.true.)
                end if
             end do
          end if

          ! the eigenvectors of a long list can be a lot of memory; the arrays
          ! grow by doubling, so the peak is twice what the list itself needs
          if (doappend) then
             i = s%c%vib%nqpt + nq
          else
             i = nq
          end if
          if (2d0 * real(i,8) * 144d0 * real(s%c%ncel,8)**2 > 2d9) &
             call ferror('struct_vibrations','the eigenvectors of this many q-points require more than &
                &2 Gb of memory',faterr)

          ! calculate the frequencies and eigenvectors, replacing the
          ! old ones unless APPEND was given
          if (.not.doappend) call s%c%vib%end(keepfc2=.true.)
          nq0 = s%c%vib%nqpt
          if (verbose .and. nq > 0) &
             write (uout,'("+ Frequencies and eigenvectors at ",A," q-points (CALCQ)")') string(nq)
          do i = 1, nq
             call s%c%vib%calculate_q(s%c,qlist(:,i),errmsg)
             if (len_trim(errmsg) > 0) &
                call ferror("struct_vibrations",errmsg,faterr)
             if (verbose .and. qprint(i)) &
                call s%c%vib%print_freq(s%c,nq0+i)
          end do

          ! a summary of the q-points that were not printed one by one
          if (verbose .and. nq > 0 .and. any(.not.qprint(1:nq))) then
             fmin = huge(1d0)
             fmax = -huge(1d0)
             nimag = 0
             do i = 1, nq
                if (qprint(i)) cycle
                fmin = min(fmin,minval(s%c%vib%freq(:,nq0+i)))
                fmax = max(fmax,maxval(s%c%vib%freq(:,nq0+i)))
                nimag = nimag + count(s%c%vib%freq(:,nq0+i) < 0d0)
             end do
             write (uout,'("  Number of q-points calculated but not listed: ",A)') &
                string(count(.not.qprint(1:nq)))
             write (uout,'("  Frequency range of those (cm^-1): ",A," to ",A)') &
                string(fmin,'f',12,4), string(fmax,'f',12,4)
             write (uout,'("  Number of imaginary (negative) frequencies in those: ",A)') &
                string(nimag)
          end if

          ! write the frequencies to a file, if asked to
          if (len_trim(qfile) > 0) then
             call s%c%vib%write_freq(s%c,qfile,verbose,errmsg)
             if (len_trim(errmsg) > 0) &
                call ferror("struct_vibrations",errmsg,faterr)
          end if

       elseif (equal(word,'print')) then
          mode = lgetword(line,lp)
          if (equal(mode,'summary')) then
             call s%c%vib%print_summary()
          else
             call ferror('struct_vibrations','only PRINT SUMMARY is available while VIBRATIONS is being &
                &reimplemented',faterr,syntax=.true.)
          end if

       elseif (equal(word,'thermo')) then
          ! Thermodynamic properties in the harmonic approximation. The
          ! frequencies come from a mesh calculated here (MESH), or from
          ! the ones already stored, which is what makes this work for a
          ! molecule or a gamma-only cell.
          domesh = .false.
          docomm = .false.
          rkthermo = -1d0
          nk = 0
          qshift = 0d0
          tmin = 0d0
          tmax = 1000d0
          tstep = 10d0
          cutoff = 0d0 ! cm^-1; only zero (below thermo_epszero) or negative modes are left out
          qfile = ""
          dosfile = ""
          dropfile = ""
          dodos = .false.
          sigma = -1d0 ! negative: use the tetrahedron method
          npts = 500
          nt = 0
          doxdebye = .true.
          xdasked = .false.
          xdnp0 = -1
          xdne0 = -1
          ptdo = .false.
          ptfile = ""
          if (allocated(tlist)) deallocate(tlist)
          allocate(tlist(10))

          ! a single temperature on the THERMO line
          lp0 = lp
          if (eval_next(rdum,line,lp)) then
             nt = 1
             tlist(1) = rdum
          else
             lp = lp0
          end if

          do while (.true.)
             mode = lgetword(line,lp)
             if (len_trim(mode) == 0) exit
             if (equal(mode,'mesh')) then
                ok = eval_next(nk(1),line,lp)
                ok = ok .and. eval_next(nk(2),line,lp)
                ok = ok .and. eval_next(nk(3),line,lp)
                if (.not.ok) then
                   call ferror('struct_vibrations','syntax is MESH n1 n2 n3 in THERMO',faterr,line,syntax=.true.)
                elseif (any(nk <= 0)) then
                   call ferror('struct_vibrations','the MESH divisions must be positive',faterr,line,syntax=.true.)
                else
                   domesh = .true.
                end if
             elseif (equal(mode,'rklength').or.equal(mode,'rk')) then
                ! the mesh from a length (bohr), with the rule of VASP
                ! (nk = max(1,int(rk*|b|+0.5)), |b| without 2pi)
                if (.not.eval_next(rkthermo,line,lp)) &
                   call ferror('struct_vibrations','error reading RKLENGTH in THERMO',faterr,line,syntax=.true.)
                if (rkthermo <= 0d0) &
                   call ferror('struct_vibrations','RKLENGTH must be positive',faterr,line,syntax=.true.)
             elseif (equal(mode,'commensurate')) then
                ! the wave vectors commensurate with the supercell, where
                ! the dynamical matrix is exact
                docomm = .true.
             elseif (equal(mode,'shift')) then
                if (.not.get3(line,lp,qshift)) &
                   call ferror('struct_vibrations','error reading SHIFT in THERMO',faterr,line,syntax=.true.)
             elseif (equal(mode,'tmin')) then
                if (.not.eval_next(tmin,line,lp)) &
                   call ferror('struct_vibrations','error reading TMIN in THERMO',faterr,line,syntax=.true.)
             elseif (equal(mode,'tmax')) then
                if (.not.eval_next(tmax,line,lp)) &
                   call ferror('struct_vibrations','error reading TMAX in THERMO',faterr,line,syntax=.true.)
             elseif (equal(mode,'tstep')) then
                if (.not.eval_next(tstep,line,lp)) &
                   call ferror('struct_vibrations','error reading TSTEP in THERMO',faterr,line,syntax=.true.)
                if (tstep <= 0d0) &
                   call ferror('struct_vibrations','TSTEP must be positive',faterr,line,syntax=.true.)
             elseif (equal(mode,'temperature').or.equal(mode,'temperatures')) then
                nt = 0
                do while (.true.)
                   lp0 = lp
                   if (.not.eval_next(rdum,line,lp)) then
                      lp = lp0
                      exit
                   end if
                   nt = nt + 1
                   if (nt > size(tlist,1)) call realloc(tlist,2*nt)
                   tlist(nt) = rdum
                end do
                if (nt == 0) &
                   call ferror('struct_vibrations','TEMPERATURE needs at least one value',faterr,line,syntax=.true.)
             elseif (equal(mode,'cutoff')) then
                if (.not.eval_next(cutoff,line,lp)) then
                   call ferror('struct_vibrations','error reading CUTOFF in THERMO',faterr,line,syntax=.true.)
                elseif (cutoff < 0d0) then
                   call ferror('struct_vibrations','CUTOFF must not be negative',faterr,line,syntax=.true.)
                end if
             elseif (equal(mode,'file')) then
                qfile = getword(line,lp)
                if (len_trim(qfile) == 0) &
                   call ferror('struct_vibrations','FILE needs a file name in THERMO',faterr,line,syntax=.true.)
             elseif (equal(mode,'discarded')) then
                ! every mode left out (at or below the cutoff), to a file
                dropfile = getword(line,lp)
                if (len_trim(dropfile) == 0) &
                   call ferror('struct_vibrations','DISCARDED needs a file name in THERMO',faterr,line,syntax=.true.)
             elseif (equal(mode,'partition')) then
                ptdo = .true.
             elseif (equal(mode,'partfile')) then
                ptfile = getword(line,lp)
                if (len_trim(ptfile) == 0) &
                   call ferror('struct_vibrations','PARTFILE needs a file name in THERMO',faterr,line,syntax=.true.)
                ptdo = .true.
             elseif (equal(mode,'dos')) then
                dodos = .true.
             elseif (equal(mode,'dosfile')) then
                dosfile = getword(line,lp)
                if (len_trim(dosfile) == 0) &
                   call ferror('struct_vibrations','DOSFILE needs a file name in THERMO',faterr,line,syntax=.true.)
                dodos = .true.
             elseif (equal(mode,'sigma')) then
                if (.not.eval_next(sigma,line,lp)) then
                   call ferror('struct_vibrations','error reading SIGMA in THERMO',faterr,line,syntax=.true.)
                elseif (sigma <= 0d0) then
                   call ferror('struct_vibrations','SIGMA must be positive',faterr,line,syntax=.true.)
                end if
                dodos = .true.
             elseif (equal(mode,'xdebye')) then
                ! with two integers, the size of the model is fixed;
                ! without them, it is chosen automatically (the default)
                doxdebye = .true.
                xdasked = .true.
                lp0 = lp
                if (isinteger(idum,line,lp)) then
                   xdnp0 = idum
                   if (.not.isinteger(xdne0,line,lp)) then
                      call ferror('struct_vibrations','XDEBYE takes two integers: the number of &
                         &polynomial coefficients and the number of Einstein terms',faterr,line,syntax=.true.)
                      return
                   end if
                   if (xdnp0 < 0 .or. xdne0 < 0) then
                      call ferror('struct_vibrations','the XDEBYE numbers must not be negative',&
                         faterr,line,syntax=.true.)
                      return
                   end if
                else
                   lp = lp0
                end if
             elseif (equal(mode,'noxdebye')) then
                doxdebye = .false.
                xdasked = .true.
             elseif (equal(mode,'tetrahedra').or.equal(mode,'tetrahedron')) then
                sigma = -1d0
                dodos = .true.
             elseif (equal(mode,'npts')) then
                if (.not.eval_next(npts,line,lp)) &
                   call ferror('struct_vibrations','error reading NPTS in THERMO',faterr,line,syntax=.true.)
                if (npts < 2) &
                   call ferror('struct_vibrations','NPTS must be at least 2',faterr,line,syntax=.true.)
             else
                call ferror('struct_vibrations','unknown keyword in THERMO: ' // trim(mode),&
                   faterr,line,syntax=.true.)
             end if
          end do

          ! the list of temperatures
          if (nt == 0) then
             if (tmax < tmin) &
                call ferror('struct_vibrations','TMAX must not be lower than TMIN',faterr,line,syntax=.true.)
             if ((tmax - tmin) / tstep > 1d6) &
                call ferror('struct_vibrations','more than a million temperatures in THERMO; increase TSTEP',&
                   faterr,line,syntax=.true.)
             nt = int((tmax - tmin) / tstep + 1d-10) + 1
             if (nt > size(tlist,1)) call realloc(tlist,nt)
             do i = 1, nt
                tlist(i) = tmin + real(i-1,8) * tstep
             end do
          end if
          if (any(tlist(1:nt) < 0d0)) &
             call ferror('struct_vibrations','the temperatures must not be negative',faterr,line,syntax=.true.)

          ! the sampling: MESH, RKLENGTH or COMMENSURATE, at most one
          if (rkthermo > 0d0) then
             if (domesh) &
                call ferror('struct_vibrations','give either MESH or RKLENGTH in THERMO, not both',&
                   faterr,line,syntax=.true.)
             call s%c%get_kpoints(rkthermo,nk)
             domesh = .true.
          end if
          if (docomm .and. domesh) &
             call ferror('struct_vibrations','COMMENSURATE cannot be combined with MESH or RKLENGTH in THERMO',&
                faterr,line,syntax=.true.)
          if (.not.domesh .and. any(abs(qshift) > 1d-10)) &
             call ferror('struct_vibrations','SHIFT needs a MESH or RKLENGTH in THERMO',faterr,line,syntax=.true.)
          if (dodos .and..not.domesh) &
             call ferror('struct_vibrations','THERMO DOS needs a MESH',faterr,line,syntax=.true.)
          if ((docomm .or. domesh) .and..not.s%c%vib%hasfc2) &
             call ferror('struct_vibrations','THERMO MESH, RKLENGTH and COMMENSURATE need force constants &
                &(LOAD_FC2 or READ_FORCES)',faterr)
          if (ptdo .and. (s%c%ismolecule .or..not.(docomm .or. domesh))) &
             call ferror('struct_vibrations','THERMO PARTITION needs a crystal and a MESH, RKLENGTH or &
                &COMMENSURATE sampling (the modes come from the force constants)',faterr,line,syntax=.true.)

          ! The frequencies: sampled here on a mesh or at the commensurate
          ! wave vectors, or the ones stored. The stored set carries no
          ! weights, so it can only be used when it is a single q-point: a
          ! molecule, or a gamma-only calculation of a crystal. Anything
          ! else is THERMO MESH or COMMENSURATE.
          nrigid = 0
          if (docomm) then
             if (ptdo) then
                call s%c%vib%commensurate_freqs(s%c,tfreq,tqpt,errmsg,proj=ptproj,pdim=ptsum)
             else
                call s%c%vib%commensurate_freqs(s%c,tfreq,tqpt,errmsg)
             end if
             if (len_trim(errmsg) > 0) &
                call ferror("struct_vibrations",errmsg,faterr)
             if (allocated(wq)) deallocate(wq)
             allocate(wq(size(tfreq,2)))
             wq = 1
          elseif (domesh) then
             if (ptdo) then
                call s%c%vib%mesh_freqs(s%c,nk,qshift,tfreq,errmsg,wq=wq,nirr=nirr,nopmesh=nopmesh,nopfc2=nopfc2,&
                   qpt=tqpt,proj=ptproj,pdim=ptsum)
             else
                call s%c%vib%mesh_freqs(s%c,nk,qshift,tfreq,errmsg,wq=wq,nirr=nirr,nopmesh=nopmesh,nopfc2=nopfc2,&
                   qpt=tqpt)
             end if
             if (len_trim(errmsg) > 0) &
                call ferror("struct_vibrations",errmsg,faterr)
          else
             if (.not.s%c%vib%hasvibs .or. s%c%vib%nqpt < 1) &
                call ferror('struct_vibrations','no frequencies available for THERMO; give a MESH or &
                   &load them first',faterr)
             if (s%c%vib%nqpt > 1) &
                call ferror('struct_vibrations','THERMO on stored frequencies needs a single q-point (a &
                   &molecule, or a gamma-only calculation); ' // string(s%c%vib%nqpt) // ' q-points are &
                   &stored and they carry no weights, so they cannot be averaged. Use THERMO MESH',faterr)
             if (allocated(tfreq)) deallocate(tfreq)
             allocate(tfreq(s%c%vib%nfreq,1))
             tfreq(:,1) = s%c%vib%freq(1:s%c%vib%nfreq,1)
             if (allocated(tqpt)) deallocate(tqpt)
             allocate(tqpt(3,1))
             tqpt(:,1) = s%c%vib%qpt(:,1)
             if (allocated(wq)) deallocate(wq)
             allocate(wq(1))
             wq = 1

             ! the rigid-body modes of a molecule are not vibrations; a
             ! reader that keeps all 3N modes (QE, phonopy, CRYSTAL,
             ! CASTEP) leaves them in at a few tens of cm^-1 of either
             ! sign, well above the cutoff, so they have to be taken out
             ! by construction: the lowest |nu| ones are removed from the
             ! list, and do not enter the counts of modes left out
             if (s%c%ismolecule .and. s%c%vib%nfreq == 3*s%c%ncel) then
                nrigid = rigid_modes(s%c)
                call drop_lowest(tfreq,nrigid)
             end if
          end if
          nqt = size(tfreq,2)

          ! the modes left out by construction, whatever their value: in a
          ! crystal, the three acoustic modes at every q-point equivalent
          ! to gamma, if the list has all 3N modes (some readers keep only
          ! the modes the file prints; the rigid modes of a molecule are
          ! already removed)
          if (allocated(nlowq)) deallocate(nlowq)
          allocate(nlowq(nqt))
          nlowq = 0
          if (.not.s%c%ismolecule .and. size(tfreq,1) == 3*s%c%ncel) then
             do i = 1, nqt
                if (all(abs(tqpt(:,i) - nint(tqpt(:,i))) < 1d-8)) nlowq(i) = 3
             end do
          end if

          ! the sampling, for the record in the output and in the table file
          if (docomm) then
             sampling = "the " // string(nqt) // " wave vectors commensurate with the supercell, S (rows) ="
             do i = 1, 3
                sampling = sampling // " " // string(s%c%vib%fc2_smat(i,1)) // " " //&
                   string(s%c%vib%fc2_smat(i,2)) // " " // string(s%c%vib%fc2_smat(i,3))
                if (i < 3) sampling = sampling // " /"
             end do
          elseif (domesh) then
             sampling = "mesh " // string(nk(1)) // " " // string(nk(2)) // " " // string(nk(3)) //&
                ", shift " // string(qshift(1),'f',decimal=4) // " " // string(qshift(2),'f',decimal=4) //&
                " " // string(qshift(3),'f',decimal=4)
             if (rkthermo > 0d0) sampling = sampling // ", from RKLENGTH " // string(rkthermo,'f',decimal=4)
          else
             sampling = "the stored frequencies at q = " // string(tqpt(1,1),'f',decimal=6) // " " //&
                string(tqpt(2,1),'f',decimal=6) // " " // string(tqpt(3,1),'f',decimal=6)
          end if
          if (s%c%vib%hasborn .and. (docomm .or. domesh)) then
             sampling = sampling // "; dipole-dipole correction (BORN) on"
          elseif (docomm .or. domesh) then
             sampling = sampling // "; dipole-dipole correction (BORN) off"
          end if

          ! the number of formula units in the cell
          nz = s%c%formula_units()

          if (verbose) then
             write (uout,'("+ Thermodynamic properties in the harmonic approximation (THERMO)")')
             if (docomm) then
                write (uout,'("  Brillouin zone sampling: the ",A," wave vectors commensurate with the &
                   &supercell (exact dynamical matrix, equal weights)")') string(nqt)
             elseif (domesh) then
                if (rkthermo > 0d0) &
                   write (uout,'("  Mesh from RKLENGTH = ",A," bohr")') string(rkthermo,'f',decimal=4)
                if (all(abs(qshift) < 1d-10)) then
                   write (uout,'("  Brillouin zone sampling: ",3(A," "),"gamma-centered mesh")') &
                      (string(nk(k)),k=1,3)
                else
                   write (uout,'("  Brillouin zone sampling: ",3(A," "),"mesh, shifted by ",&
                      &3(A," "),"of a mesh step")') (string(nk(k)),k=1,3),&
                      (string(qshift(k),'f',8,4),k=1,3)
                end if
                write (uout,'("  Number of q-points: ",A," (",A," irreducible)")') string(nqt), string(nirr)
                if (nopmesh < nopfc2) &
                   write (uout,'("  Note: the mesh does not have the full symmetry of the force constants &
                      &(only ",A," of ",A," operations map it onto itself)")') string(nopmesh), string(nopfc2)
             else
                write (uout,'("  Using the frequencies stored at the single q-point")')
                write (uout,'("  Number of q-points: ",A)') string(nqt)
             end if
             write (uout,'("  Cutoff frequency (cm^-1): ",A)') string(cutoff,'f',decimal=4)
             write (uout,'("  Formula units in the cell (Z): ",A)') string(nz)
             if (nrigid > 0) &
                write (uout,'("  Rigid-body modes of the molecule left out (lowest |nu|): ",A)') string(nrigid)
          end if

          ! the zero-point energy and the mode counts do not depend on the
          ! temperature, so report them before the table
          call s%c%vib%calculate_thermo(0d0,cutoff,zpe,fvib,svib,cv,nusedm,ntotm,nimagm,freqo=tfreq,wq=wq,&
             nneg=nnegm,nqbad=nqbadm,fmin=fminm,cuteff=cuteffm,nlow=nlowq)
          if (nusedm == 0) &
             call ferror('struct_vibrations','no modes above the cutoff were available for THERMO',faterr)
          havexd = .false.
          if (verbose) call thermo_header(uout)

          ! the modes left out, one by one
          if (len_trim(dropfile) > 0) then
             call s%c%vib%write_dropped(dropfile,cuteffm,tfreq,tqpt,errmsg,wq=wq,nlow=nlowq)
             if (len_trim(errmsg) > 0) &
                call ferror("struct_vibrations",errmsg,faterr)
             if (verbose) &
                write (uout,'("+ Modes left out written to: ",A)') trim(dropfile)
          end if

          ! the properties, temperature by temperature; the temperatures
          ! are independent, so they run in parallel, and each sum is
          ! serial, so the result does not depend on the number of
          ! threads. The scalar results are private: after the loop,
          ! zpe and the counts keep the values of the call above, and
          ! fvib, svib and cv are meaningless (use fvibl, svibl, cvl).
          if (allocated(fvibl)) deallocate(fvibl,svibl,cvl)
          allocate(fvibl(nt),svibl(nt),cvl(nt))
          if (allocated(ptfl)) deallocate(ptfl)
          if (ptdo) allocate(ptfl(3,nt))
          !$omp parallel do private(zpe,fvib,svib,cv,nusedm,ntotm,nimagm)
          do i = 1, nt
             if (ptdo) then
                call s%c%vib%calculate_thermo(tlist(i),cutoff,zpe,fvib,svib,cv,nusedm,ntotm,nimagm,freqo=tfreq,&
                   wq=wq,nlow=nlowq,proj=ptproj,fpart=ptfl(:,i))
             else
                call s%c%vib%calculate_thermo(tlist(i),cutoff,zpe,fvib,svib,cv,nusedm,ntotm,nimagm,freqo=tfreq,&
                   wq=wq,nlow=nlowq)
             end if
             fvibl(i) = fvib
             svibl(i) = svib
             cvl(i) = cv
          end do
          !$omp end parallel do
          if (verbose) then
             do i = 1, nt
                call thermo_row(uout,i,.false.)
             end do
          end if

          ! the partition of the free energy, by the projections of the
          ! modes on the acoustic, translational and external subspaces
          if (ptdo) then
             ! sum rules: at every q, the projections add up to the
             ! dimensions of the subspaces, ptsum = (3, nt, ne) from
             ! rigid_basis; no external subspace without molecules
             ptmol = (ptsum(3) > 0)
             ptdev = 0d0
             do i = 1, nqt
                if (wq(i) == 0) cycle
                ptdev = max(ptdev,maxval(abs(sum(ptproj(:,:,i),2) - real(ptsum,8))))
             end do
             if (verbose) then
                write (uout,*)
                call part_header(uout,.false.)
                do i = 1, nt
                   call part_row(uout,i,.false.)
                end do
             end if
             if (len_trim(ptfile) == 0) ptfile = trim(fileroot) // "_partition.dat"
             lu = fopen_write(ptfile,errstop=.false.)
             if (lu < 0) &
                call ferror('struct_vibrations','could not open the PARTITION file for writing: ' // trim(ptfile),&
                   faterr)
             call part_header(lu,.true.)
             do i = 1, nt
                call part_row(lu,i,.true.)
             end do
             call fclose(lu)
             if (verbose) &
                write (uout,'("+ Partition of the free energy written to: ",A)') trim(ptfile)
          end if

          ! Fit the free energy to the extended Debye-Einstein model:
          ! its parameters are what gibbs2 needs to run a quasiharmonic
          ! calculation from these results (TMODEL DEBYE_EXTENDED).
          if (doxdebye .and. (verbose .or. len_trim(qfile) > 0)) then
             xdf0 = zpe / hartokjmol
             call xdebye_select(nt,tlist,fvibl/hartokjmol,s%c%ncel,xdf0,tfreq,wq,verbose,&
                xdnp,xdne,xdpar,xdr2,xddf,errmsg,xdnp0,xdne0)
             if (len_trim(errmsg) > 0) then
                ! the fit runs by default, so a THERMO that cannot be fitted
                ! (a single temperature, no NLOPT) only says so if it was asked for
                if (verbose .and. xdasked) &
                   write (uout,'("+ No extended Debye-Einstein fit: ",A)') trim(errmsg)
                errmsg = ""
             else
                havexd = .true.
                xdline = xdebye_line(xdf0,xdnp,xdne,xdpar)
                xddfkj = xddf * real(s%c%ncel,8) * hartokjmol

                ! the model on the same temperatures, for the table and
                ! to see how well it reproduces S and Cv, which were not fitted
                if (verbose .or. len_trim(qfile) > 0) then
                   if (allocated(xdfl)) deallocate(xdfl,xdsl,xdcvl)
                   allocate(xdfl(nt),xdsl(nt),xdcvl(nt))
                   xddsmax = 0d0
                   xddcvmax = 0d0
                   do i = 1, nt
                      call xdebye_eval(tlist(i),s%c%ncel,xdf0,xdnp,xdne,xdpar,xdfv,xdsv,xdcvv)
                      xdfl(i) = xdfv * hartokjmol
                      xdsl(i) = xdsv * hartokjmol * 1d3
                      xdcvl(i) = xdcvv * hartokjmol * 1d3
                      xddsmax = max(xddsmax,abs(xdsl(i) - svibl(i)))
                      xddcvmax = max(xddcvmax,abs(xdcvl(i) - cvl(i)))
                   end do
                end if

                if (verbose) then
                   write (uout,'("  Quality of the fit: r2 = ",A,", max|dF| = ",A," kJ/mol")') &
                      string(xdr2,'f',decimal=10), string(xddfkj,'e',decimal=4)
                   write (uout,'("  The model also reproduces (not fitted): max|dS| = ",A,&
                      &", max|dCv| = ",A," J/K/mol")') string(xddsmax,'e',decimal=4),&
                      string(xddcvmax,'e',decimal=4)
                   call xdebye_gibbs2(uout,"+ ","  ")
                end if
             end if
          end if

          ! the table file
          if (len_trim(qfile) > 0) then
             lu = fopen_write(qfile,errstop=.false.)
             if (lu < 0) &
                call ferror('struct_vibrations','could not open the THERMO file for writing: ' // trim(qfile),faterr)
             write (lu,'("# Thermodynamic properties in the harmonic approximation, calculated by critic2")')
             call thermo_header(lu)
             do i = 1, nt
                call thermo_row(lu,i,havexd)
             end do
             call fclose(lu)
             if (verbose) &
                write (uout,'("+ Thermodynamic properties written to: ",A)') trim(qfile)
          end if

          ! the phonon density of states from the same sampling
          if (dodos .and. domesh .and. allocated(tfreq)) then
             if (len_trim(dosfile) == 0) dosfile = "critic2_dos.dat"
             call s%c%vib%write_dos(s%c,dosfile,nk,qshift,sigma,npts,verbose,errmsg,freqo=tfreq,wq=wq)
             if (len_trim(errmsg) > 0) &
                call ferror("struct_vibrations",errmsg,faterr)
          end if

       elseif (equal(word,'write_fc2')) then
          sline = line(lp:)
          call s%c%vib%write_fc2(s%c,sline,.true.,errmsg)
          if (len_trim(errmsg) > 0) &
             call ferror("struct_vibrations",errmsg,faterr,line,syntax=.true.)

       else
          call ferror('struct_vibrations','unknown or not yet reimplemented VIBRATIONS keyword: ' //&
             trim(word),faterr,syntax=.true.)
       end if
       if (oneline) exit ! one-line form: a single sub-command, no END
    end do

    ! wrap up
    if (verbose) &
       write (uout,*)

  contains

    !> Header of the THERMO table, written to unit u: the zero-point
    !> energy, the mode counts, the units and the column names. Uses the
    !> zpe, nusedm, ntotm, nimagm and nz of the host.
    subroutine thermo_header(u)
      integer, intent(in) :: u

      write (u,'("# sampling: ",A)') sampling
      write (u,'("# ZPE (kJ/mol) = ",A," per cell, ",A," per formula unit (Z = ",A,")")') &
         string(zpe,'f',decimal=7), string(zpe/real(nz,8),'f',decimal=7), string(nz)
      write (u,'("# modes integrated = ",A," of ",A,"; imaginary modes left out = ",A)') &
         string(nusedm), string(ntotm), string(nimagm)
      ! the modes left out, counted over the whole q-point sampling:
      ! dropped (at or below the cutoff actually applied, plus, in a
      ! crystal, the three acoustic modes at gamma, which are always left
      ! out), below0 (below zero), imag (below -max(cutoff,1) cm^-1),
      ! qbad of nq q-points carrying any of them (wbad, their fraction),
      ! and the lowest frequency fmin (cm^-1); the acoustic modes at
      ! gamma enter none of the last four
      write (u,'("# left out: cutoff=",A," dropped=",A," below0=",A," imag=",A," qbad=",A," nq=",A,&
         &" wbad=",A," fmin=",A)') string(cuteffm,'f',decimal=4), string(ntotm-nusedm), string(nnegm),&
         string(nimagm), string(nqbadm), string(nqt), string(real(nqbadm,8)/real(max(nqt,1),8),'e',decimal=6),&
         string(fminm,'f',decimal=4)
      write (u,'("# T in K; Fvib in kJ/mol; Svib and Cv in J/K/mol; columns 2-4 per unit cell, &
         &columns 5-7 per formula unit")')
      if (havexd) then
         write (u,'("# Columns 8-10 are the extended Debye-Einstein model fitted to Fvib, per unit &
            &cell and in the units of columns 2-4.")')
         write (u,'("# Model: ",A," polynomial coefficients, ",A," Einstein terms; r2 = ",A,", &
            &max|dF| = ",A," kJ/mol")') string(xdnp), string(xdne), string(xdr2,'f',decimal=10),&
            string(xddfkj,'e',decimal=4)
         call xdebye_gibbs2(u,"# ","# ")
         write (u,'("#      T          Fvib/cell        Svib/cell         Cv/cell        &
            &Fvib/Z           Svib/Z            Cv/Z          Ffit/cell        Sfit/cell        Cvfit/cell")')
      else
         write (u,'("#      T          Fvib/cell        Svib/cell         Cv/cell        &
            &Fvib/Z           Svib/Z            Cv/Z")')
      end if

    end subroutine thermo_header

    !> Row i of the THERMO table, written to unit u. With dofit, the
    !> columns of the fitted model are appended.
    subroutine thermo_row(u,i,dofit)
      integer, intent(in) :: u, i
      logical, intent(in) :: dofit

      character(len=:), allocatable :: aux

      aux = string(tlist(i),'f',10,3,ioj_right) // " " //&
         string(fvibl(i),'f',16,7,ioj_right) // " " // string(svibl(i),'f',16,7,ioj_right) // " " //&
         string(cvl(i),'f',16,7,ioj_right) // " " // string(fvibl(i)/real(nz,8),'f',16,7,ioj_right) //&
         " " // string(svibl(i)/real(nz,8),'f',16,7,ioj_right) // " " //&
         string(cvl(i)/real(nz,8),'f',16,7,ioj_right)
      if (dofit) &
         aux = aux // " " // string(xdfl(i),'f',16,7,ioj_right) // " " //&
         string(xdsl(i),'f',16,7,ioj_right) // " " // string(xdcvl(i),'f',16,7,ioj_right)
      write (u,'(A)') aux

    end subroutine thermo_row

    !> Header of the table of the partition of the free energy, written
    !> to unit u; isfile for the PARTITION file, which also has the
    !> sampling and the translational/librational/internal columns.
    subroutine part_header(u,isfile)
      integer, intent(in) :: u
      logical, intent(in) :: isfile

      if (isfile) then
         write (u,'("# Partition of the vibrational free energy by the character of the modes, calculated by &
            &critic2")')
         write (u,'("# sampling: ",A)') sampling
      else
         write (u,'("+ Partition of the vibrational free energy by the character of the modes (PARTITION)")')
      end if
      if (ptmol) then
         write (u,'("# Each mode is split by its projections on the acoustic waves (P_A), the rigid translations &
            &of the molecules (P_T),")')
         write (u,'("# and their rigid translations and rotations (external, P_E): F_A = sum P_A g_F, &
            &F_Eo = sum (P_E-P_A) g_F,")')
         write (u,'("# F_I = sum (1-P_E) g_F, over the modes of the THERMO table (F_A + F_Eo + F_I = Fvib).")')
         write (u,'("# Sum rules at every q-point: sum P_A = ",A,", sum P_T = ",A,", sum P_E = ",A,&
            &" (largest deviation ",A,")")') string(ptsum(1)), string(ptsum(2)), string(ptsum(3)),&
            string(ptdev,'e',decimal=2)
      else
         write (u,'("# No discrete molecules, so there is no external subspace: each mode is split by its &
            &projection on the")')
         write (u,'("# acoustic waves (P_A): F_A = sum P_A g_F, F_O = sum (1-P_A) g_F, over the modes of the &
            &THERMO table (F_A + F_O = Fvib).")')
         write (u,'("# Sum rule at every q-point: sum P_A = ",A," (largest deviation ",A,")")') &
            string(ptsum(1)), string(ptdev,'e',decimal=2)
      end if
      write (u,'("# T in K; free energies in kJ/mol; Ftot = Fvib of the THERMO table")')
      if (ptmol) then
         if (isfile) then
            write (u,'("# columns 2-5 per unit cell, 6-9 per formula unit (Z = ",A,"); columns 10-12 per unit &
               &cell: translational F_T = sum P_T g_F,")') string(nz)
            write (u,'("# librational F_L = sum (P_E-P_T) g_F, and internal F_I (F_T + F_L + F_I = Fvib)")')
            write (u,'("#      T          Ftot/cell          FA/cell         FEo/cell          FI/cell        &
               &Ftot/Z             FA/Z            FEo/Z             FI/Z          FT/cell          FL/cell          &
               &FI/cell")')
         else
            write (u,'("# columns 2-5 per unit cell, 6-9 per formula unit (Z = ",A,")")') string(nz)
            write (u,'("#      T          Ftot/cell          FA/cell         FEo/cell          FI/cell        &
               &Ftot/Z             FA/Z            FEo/Z             FI/Z")')
         end if
      else
         write (u,'("# columns 2-4 per unit cell, 5-7 per formula unit (Z = ",A,")")') string(nz)
         write (u,'("#      T          Ftot/cell          FA/cell          FO/cell        Ftot/Z             FA/Z    &
            &         FO/Z")')
      end if

    end subroutine part_header

    !> Row i of the table of the partition of the free energy, written
    !> to unit u; isfile adds the translational/librational/internal
    !> columns.
    subroutine part_row(u,i,isfile)
      integer, intent(in) :: u, i
      logical, intent(in) :: isfile

      character(len=:), allocatable :: aux
      real*8 :: x(4)
      integer :: j, nx

      if (ptmol) then
         nx = 4
         x = (/fvibl(i), ptfl(1,i), ptfl(3,i) - ptfl(1,i), fvibl(i) - ptfl(3,i)/)
      else
         nx = 3
         x(1:3) = (/fvibl(i), ptfl(1,i), fvibl(i) - ptfl(1,i)/)
      end if
      aux = string(tlist(i),'f',10,3,ioj_right)
      do j = 1, nx
         aux = aux // " " // string(x(j),'f',16,7,ioj_right)
      end do
      do j = 1, nx
         aux = aux // " " // string(x(j)/real(nz,8),'f',16,7,ioj_right)
      end do
      if (isfile .and. ptmol) &
         aux = aux // " " // string(ptfl(2,i),'f',16,7,ioj_right) // " " //&
         string(ptfl(3,i) - ptfl(2,i),'f',16,7,ioj_right) // " " // string(fvibl(i) - ptfl(3,i),'f',16,7,ioj_right)
      write (u,'(A)') aux

    end subroutine part_row

    !> How to use the fitted model in gibbs2, written to unit u; pre1
    !> prefixes the first line and pre the rest.
    subroutine xdebye_gibbs2(u,pre1,pre)
      integer, intent(in) :: u
      character*(*), intent(in) :: pre1, pre

      write (u,'(A,"Parameters for gibbs2 (TMODEL DEBYE_EXTENDED ",A," ",A,"), to be used with Z = 1 &
         &and ",A," atoms")') pre1, string(xdnp), string(xdne), string(s%c%ncel)
      write (u,'(A,"per cell: the zero-point energy (Ha), the Debye temperature, the polynomial &
         &coefficients,")') pre
      write (u,'(A,"the Einstein weights and the Einstein temperatures.")') pre
      write (u,'(A,"xx # ",A)') pre, xdline

    end subroutine xdebye_gibbs2

    !> Number of rigid-body modes of the molecule c: 3 for an atom, 5 for
    !> a linear molecule, 6 otherwise.
    function rigid_modes(c)
      use crystalmod, only: crystal
      type(crystal), intent(in) :: c
      integer :: rigid_modes

      integer :: i, iref
      real*8 :: v(3), w(3), cr(3)

      if (c%ncel <= 1) then
         rigid_modes = 3
         return
      end if
      rigid_modes = 5
      ! linear if every atom lies on the line through the first two
      ! distinct atoms
      iref = 0
      do i = 2, c%ncel
         v = c%atcel(i)%r - c%atcel(1)%r
         if (norm2(v) > 1d-6) then
            iref = i
            exit
         end if
      end do
      if (iref == 0) return
      do i = 2, c%ncel
         w = c%atcel(i)%r - c%atcel(1)%r
         cr(1) = v(2)*w(3) - v(3)*w(2)
         cr(2) = v(3)*w(1) - v(1)*w(3)
         cr(3) = v(1)*w(2) - v(2)*w(1)
         if (norm2(cr) > 1d-6 * norm2(v)) then
            rigid_modes = 6
            return
         end if
      end do

    end function rigid_modes

    !> Remove the n entries of the single-column frequency list f with
    !> the smallest absolute value, so that THERMO neither integrates
    !> them nor counts them among the modes left out.
    subroutine drop_lowest(f,n)
      real*8, allocatable, intent(inout) :: f(:,:)
      integer, intent(in) :: n

      integer :: i
      logical, allocatable :: keep(:)

      allocate(keep(size(f,1)))
      keep = .true.
      do i = 1, min(n,size(f,1))
         keep(minloc(abs(f(:,1)),1,mask=keep)) = .false.
      end do
      f = reshape(pack(f(:,1),keep),(/count(keep),1/))

    end subroutine drop_lowest


    !> Read three reals (a q-point, a shift) at position lp of sl. Returns
    !> .false. if any of them is missing, in which case lp is meaningless
    !> and the caller must restore it if it wants to try something else.
    function get3(sl,lp,x)
      character*(*), intent(in) :: sl
      integer, intent(inout) :: lp
      real*8, intent(out) :: x(3)
      logical :: get3

      integer :: k

      get3 = .true.
      do k = 1, 3
         get3 = get3 .and. eval_next(x(k),sl,lp)
      end do

    end function get3

    !> Add one q-point to the CALCQ list, growing it as needed. pr is
    !> .true. for the points to be printed one by one (those the user
    !> wrote out) and .false. for the ones generated by LINE or MESH,
    !> which are only summarized.
    subroutine addq(qv,pr)
      real*8, intent(in) :: qv(3)
      logical, intent(in) :: pr

      nq = nq + 1
      if (nq > size(qlist,2)) then
         call realloc(qlist,3,2*nq)
         call realloc(qprint,2*nq)
      end if
      qlist(:,nq) = qv
      qprint(nq) = pr

    end subroutine addq

  end subroutine struct_vibrations

  !! The rest of the VIBRATIONS keyword (PRINT FC2/FREQ/EIGENVECTOR, CALCQ,
  !! THERMO, SOUND_VELOCITIES, PHONON_RATTLE) is kept commented out below
  !! while the keyword is being reimplemented one piece at a time. The
  !! second-order force constants are now stored in the cell-compact layout
  !! fc2(3,3,ncel,nsat), so all of this code needs to be revisited.
  !!
!!  module subroutine struct_vibrations(s,line,verbose)
!!    use crystalmod, only: crystal
!!    use crystalseedmod, only: crystalseed
!!    use global, only: eval_next, iunitname0, iunit, iunit_ang, dunit0, fileroot
!!    use tools_io, only: uout, lgetword, getword, ferror, faterr, equal, isreal, isinteger,&
!!       uin, ucopy, getline, string, ioj_right, ioj_left
!!    use tools_math, only: good_lebedev, select_lebedev
!!    use types, only: realloc
!!    use param, only: ivformat_unknown, bohrtoa, fourpi
!!    type(system), intent(inout) :: s
!!    character*(*), intent(in) :: line
!!    logical, intent(in) :: verbose
!!
!!    character(len=:), allocatable :: filename, word, mode, sline, errmsg, pre, post, root
!!    integer :: idx, npad
!!    integer :: lp, lpo, idq, ifreq, npts, n(3)
!!    real*8 :: dist, eps, disteps, fc2eps, q(3), q1(3), q2(3), tini, tend, t
!!    real*8 :: zpe, fvib, svib, cv, vs(3), fac, vsavg(3), temp
!!    logical :: ok, environ, cartesian
!!    integer :: nq, i, j, k, fini, fend, nstruct
!!    real*8, allocatable :: qlist(:,:), wlist(:)
!!    real*8, allocatable :: xleb(:), yleb(:), zleb(:), wleb(:)
!!    logical :: didlebedev, didother, calcavg
!!    type(crystalseed) :: seed
!!    type(crystal) :: caux
!!
!!    ! header
!!    if (verbose) &
!!       write (uout,'("* VIBRATIONS: operations with vibrational frequencies and modes")')
!!
!!    ! checks
!!    if (.not.s%isinit) &
!!       call ferror('struct_vibrations','System is not initialized',faterr)
!!    if (.not.s%c%isinit) &
!!       call ferror('struct_vibrations','A structure is required for VIBRATIONS',faterr)
!!
!!    ! parse the line
!!    lp = 1
!!    word = lgetword(line,lp)
!!    if (equal(word,'load')) then
!!       ! load a vibrations file
!!       filename = getword(line,lp)
!!       if (verbose) &
!!          write (uout,'("  Loading vibrations file: ",A)') trim(filename)
!!       sline = line(lp:)
!!
!!       call s%c%vib%read_file(s%c,filename,sline,ivformat_unknown,errmsg)
!!       if (len_trim(errmsg) > 0) &
!!          call ferror("struct_vibrations",errmsg,faterr)
!!
!!    elseif (equal(word,'clear')) then
!!       call s%c%vib%end()
!!
!!    elseif (equal(word,'print')) then
!!       ! print information from the stored vibration data: get the mode and initialize
!!       mode = lgetword(line,lp)
!!       disteps = huge(1d0)
!!       fc2eps = 0d0
!!       environ = .false.
!!       cartesian = .false.
!!
!!       ! parse the options
!!       do while (.true.)
!!          lpo = lp
!!          word = lgetword(line,lp)
!!          if (equal(word,'disteps')) then
!!             ok = eval_next(disteps,line,lp)
!!             if (.not.ok) &
!!                call ferror('struct_vibrations','Error reading DISTEPS',faterr,syntax=.true.)
!!          elseif (equal(word,'fc2eps')) then
!!             ok = eval_next(fc2eps,line,lp)
!!             if (.not.ok) &
!!                call ferror('struct_vibrations','Error reading FC2EPS',faterr,syntax=.true.)
!!          elseif (equal(word,'environ')) then
!!             environ = .true.
!!          elseif (equal(word,'cartesian')) then
!!             cartesian = .true.
!!          else
!!             lp = lpo
!!             exit
!!          end if
!!       end do
!!
!!       ! execute the print
!!       if (equal(mode,'summary')) then
!!          call s%c%vib%print_summary()
!!       elseif (equal(mode,'fc2')) then
!!          call s%c%vib%print_fc2(s%c,disteps,fc2eps,environ)
!!       elseif (equal(mode,'freq').or.equal(mode,'frequency').or.equal(mode,'frequencies')) then
!!          call readq()
!!          if (idq <= 0) &
!!             call ferror('vibrations_print_freq','q-point not found; use PRINT SUMMARY',faterr)
!!          call s%c%vib%print_freq(s%c,idq)
!!       elseif (equal(mode,'eigenvector').or.equal(mode,'eigenvectors')) then
!!          if (.not.isinteger(ifreq,line,lp)) &
!!             call ferror('struct_vibrations','Error reading freq index in PRINT EIGENVECTOR',faterr,syntax=.true.)
!!          call readq()
!!          if (idq <= 0) &
!!             call ferror('vibrations_print_freq','q-point not found; use PRINT SUMMARY',faterr)
!!          call s%c%vib%print_eigenvector(s%c,ifreq,idq,cartesian)
!!       else
!!          call ferror('vibrations_print_freq','unknown keyword in PRINT SUMMARY',faterr,syntax=.true.)
!!       end if
!!    elseif (equal(word,'calcq')) then
!!       nq = 0
!!       allocate(qlist(3,10))
!!
!!       ! read the initial and final frequency to print
!!       fini = -1
!!       fend = -1
!!       ok = isinteger(fini,line,lp)
!!       ok = ok .and. isinteger(fend,line,lp)
!!
!!       do while (getline(uin,sline,ucopy=ucopy))
!!          lp = 1
!!          word = lgetword(sline,lp)
!!          if (equal(word,'end').or.equal(word,'endvibration').or.equal(word,'endvibrations')) then
!!             exit
!!          elseif (equal(word,'q')) then
!!             ok = isreal(q(1),sline,lp)
!!             ok = ok.and.isreal(q(2),sline,lp)
!!             ok = ok.and.isreal(q(3),sline,lp)
!!             if (.not.ok) call ferror('struct_vibrations','error reading CALCQ/Q',faterr)
!!             nq = nq + 1
!!             if (nq > size(qlist,2)) call realloc(qlist,3,2*nq)
!!             qlist(:,nq) = q
!!          elseif (equal(word,'line')) then
!!             ok = isreal(q1(1),sline,lp)
!!             ok = ok.and.isreal(q1(2),sline,lp)
!!             ok = ok.and.isreal(q1(3),sline,lp)
!!             ok = ok.and.isreal(q2(1),sline,lp)
!!             ok = ok.and.isreal(q2(2),sline,lp)
!!             ok = ok.and.isreal(q2(3),sline,lp)
!!             ok = ok.and.isinteger(npts,sline,lp)
!!             if (.not.ok) call ferror('struct_vibrations','error reading CALCQ/LINE',faterr)
!!             do i = 1, npts
!!                q = q1 + real(i-1,8) / real(max(npts-1,1),8) * (q2 - q1)
!!                nq = nq + 1
!!                if (nq > size(qlist,2)) call realloc(qlist,3,2*nq)
!!                qlist(:,nq) = q
!!             end do
!!          elseif (equal(word,'mesh')) then
!!             ok = isinteger(n(1),sline,lp)
!!             ok = ok.and.isinteger(n(2),sline,lp)
!!             ok = ok.and.isinteger(n(3),sline,lp)
!!             if (.not.ok) call ferror('struct_vibrations','error reading CALCQ/MESH',faterr)
!!             do i = 1, n(1)
!!                do j = 1, n(2)
!!                   do k = 1, n(3)
!!                      q = (/real(i-1,8)/real(n(1),8), real(j-1,8)/real(n(2),8), real(k-1,8)/real(n(3),8)/)
!!                      nq = nq + 1
!!                      if (nq > size(qlist,2)) call realloc(qlist,3,2*nq)
!!                      qlist(:,nq) = q
!!                   end do
!!                end do
!!             end do
!!          else
!!             ! this must be a q, wihtout the q
!!             lp = 1
!!             ok = isreal(q(1),sline,lp)
!!             ok = ok.and.isreal(q(2),sline,lp)
!!             ok = ok.and.isreal(q(3),sline,lp)
!!             if (.not.ok) call ferror('struct_vibrations','error reading CALCQ/Q',faterr)
!!             nq = nq + 1
!!             if (nq > size(qlist,2)) call realloc(qlist,3,2*nq)
!!             qlist(:,nq) = q
!!          end if
!!       end do
!!
!!       ! calculate the frequencies and eigenvectors
!!       call s%c%vib%end(keepfc2=.true.)
!!       if (fini > 0 .and. fend > 0) then
!!          write (uout,'("+ Calculation of frequencies at points in reciprocal space (CALCQ)")')
!!          write (uout,'("# id      -----     q (fractional)   -----       ----  q (Cartesian,",A,"^-1)&
!!             & ----       frequencies (cm^-1)")') iunitname0(iunit)
!!
!!          if (iunit == iunit_ang) then
!!             fac = 1d0/bohrtoa
!!          else
!!             fac = 1d0
!!          end if
!!       end if
!!       do i = 1, nq
!!          call s%c%vib%calculate_q(s%c,qlist(:,i))
!!          if (fini > 0 .and. fend > 0) then
!!             q = s%c%rx2rc(qlist(:,i))
!!             write (uout,'(999(A,X))') string(i,5,ioj_left),&
!!                (string(qlist(j,i),'f',12,8,4),j=1,3),&
!!                (string(q(j) * fac,'f',12,8,4),j=1,3),&
!!                (string(s%c%vib%freq(j,s%c%vib%nqpt),'f',12,4,5),j=fini,fend)
!!          end if
!!       end do
!!
!!    elseif (equal(word,'fc2')) then
!!
!!       word = lgetword(line,lp)
!!       if (equal(word,'acoustic_sum_rules')) then
!!          call s%c%vib%apply_acoustic(s%c,verbose=.true.)
!!
!!       elseif (equal(word,'write')) then
!!          word = getword(line,lp)
!!          call s%c%vib%write_fc2(s%c,word,verbose=.true.)
!!
!!       elseif (equal(word,'trim')) then
!!          ok = eval_next(dist,line,lp)
!!          if (.not.ok) call ferror('struct_vibrations','FC2 TRIM needs distance',faterr)
!!          dist = dist / dunit0(iunit)
!!          call s%c%vib%trim_fc2(s%c,dist,verbose=.true.)
!!
!!       elseif (equal(word,'zero')) then
!!          ok = eval_next(eps,line,lp)
!!          if (.not.ok) call ferror('struct_vibrations','FC2 ZERO needs eps',faterr)
!!          call s%c%vib%zero_fc2(s%c,eps,verbose=.true.)
!!
!!       else
!!          call ferror('struct_vibrations','Unknown keyword: ' // word,faterr,syntax=.true.)
!!       end if
!!
!!    elseif (equal(word,'sound_velocities')) then
!!
!!       ! check we have the FC2 to calculate the sound velocities
!!       if (.not.s%c%vib%hasfc2.or..not.allocated(s%c%vib%fc2)) &
!!          call ferror('struct_vibrations','SOUND_VELOCITIES requires FC2',faterr)
!!
!!       ! parse initial line
!!       word = lgetword(line,lp)
!!       cartesian = (equal(word,'cartesian'))
!!
!!       ! parse coordinate block
!!       didlebedev = .false.
!!       didother = .false.
!!       nq = 0
!!       allocate(qlist(3,10),wlist(10))
!!       do while (getline(uin,sline,ucopy=ucopy))
!!          lp = 1
!!          word = lgetword(sline,lp)
!!          if (equal(word,'end').or.equal(word,'endvibration').or.equal(word,'endvibrations')) then
!!             exit
!!          elseif (equal(word,'q')) then
!!             didother = .true.
!!             ok = isreal(q(1),sline,lp)
!!             ok = ok.and.isreal(q(2),sline,lp)
!!             ok = ok.and.isreal(q(3),sline,lp)
!!             if (.not.ok) call ferror('struct_vibrations','error reading SOUND_VELOCITIES/Q',faterr)
!!
!!             if (.not.cartesian) q = s%c%rx2rc(q)
!!             nq = nq + 1
!!             if (nq > size(qlist,2)) then
!!                call realloc(qlist,3,2*nq)
!!                call realloc(wlist,2*nq)
!!             end if
!!             qlist(:,nq) = q
!!             wlist(nq) = 1d0
!!          elseif (equal(word,'lebedev')) then
!!             if (didlebedev) didother = .true.
!!             didlebedev = .true.
!!             ok = isinteger(npts,sline,lp)
!!             if (.not.ok) call ferror('struct_vibrations','error reading SOUND_VELOCITIES/LEBEDEV',faterr)
!!             call good_lebedev(npts)
!!
!!             ! write (uout,'("  Adding Lebedev mesh: ",A)') string(npts)
!!             allocate(xleb(npts),yleb(npts),zleb(npts),wleb(npts))
!!             call select_lebedev(npts,xleb,yleb,zleb,wleb)
!!             if (nq + npts > size(qlist,2)) then
!!                call realloc(qlist,3,nq + npts + 1)
!!                call realloc(wlist,nq + npts + 1)
!!             end if
!!             do i = 1, npts
!!                qlist(1,nq+i) = xleb(i)
!!                qlist(2,nq+i) = yleb(i)
!!                qlist(3,nq+i) = zleb(i)
!!                wlist(nq+i) = wleb(i)
!!             end do
!!             deallocate(xleb,yleb,zleb,wleb)
!!             nq = nq + npts
!!          else
!!             ! this must be a q, wihtout the q
!!             didother = .true.
!!             lp = 1
!!             ok = isreal(q(1),sline,lp)
!!             ok = ok.and.isreal(q(2),sline,lp)
!!             ok = ok.and.isreal(q(3),sline,lp)
!!             if (.not.ok) call ferror('struct_vibrations','error reading SOUND_VELOCITIES/Q',faterr)
!!             if (.not.cartesian) q = s%c%rx2rc(q)
!!             nq = nq + 1
!!             if (nq > size(qlist,2)) then
!!                call realloc(qlist,3,2*nq)
!!                call realloc(wlist,2*nq)
!!             end if
!!             qlist(:,nq) = q
!!             wlist(nq) = 1d0
!!          end if
!!       end do
!!       calcavg = (didlebedev.and..not.didother)
!!
!!       ! check we have the FC2 to calculate the sound velocities
!!       if (nq <= 0) &
!!          call ferror('struct_vibrations','No directions given in SOUND_VELOCITIES',faterr)
!!
!!       ! header
!!       write (uout,'("+ Calculation of sound velocities in reciprocal space directions (SOUND_VELOCITIES)")')
!!
!!       ! prepare for the calculation of sound velocities
!!       call s%c%vib%calculate_vs_prepare(s%c,qlist(:,1),vs,.true.)
!!
!!       ! print sound velocities to output
!!       vsavg = 0d0
!!       write (uout,'("+ Sound velocities")')
!!       write (uout,'("# id    -----     q (fractional)   -----        ----  q (Cartesian,",A,"^-1)&
!!          & ----    ----- sound velocities (m/s)  -----")') iunitname0(iunit)
!!       if (iunit == iunit_ang) then
!!          fac = 1d0/bohrtoa
!!       else
!!          fac = 1d0
!!       end if
!!       do i = 1, nq
!!          call s%c%vib%calculate_vs(s%c,qlist(:,i),vs)
!!          q = s%c%rc2rx(qlist(:,i))
!!          q = q / norm2(q)
!!          write (uout,'(99(A,X))') string(i,5,ioj_left), (string(q(j),'f',12,8,4),j=1,3),&
!!             (string(qlist(j,i) * fac,'f',12,8,4),j=1,3), (string(vs(j),'f',12,3),j=1,3)
!!          if (calcavg) then
!!             vsavg = vsavg + wlist(i) * vs
!!          end if
!!       end do
!!       if (calcavg) then
!!          vsavg = vsavg / fourpi
!!          write (uout,'("# Average sound velocities (m/s) = ",3(A,X))') (string(vsavg(j),'f',12,3),j=1,3)
!!       end if
!!       write (uout,*)
!!
!!    elseif (equal(word,'phonon_rattle')) then
!!       ! number of structures and temperature
!!       ok = isinteger(nstruct,line,lp)
!!       ok = isreal(temp,line,lp)
!!       if (.not.ok) &
!!          call ferror('struct_vibrations','Error reading options in PHONON_RATTLE',faterr,syntax=.true.)
!!       if (nstruct <= 0) &
!!          call ferror('struct_vibrations','Need positive NSTRUCT in PHONON_RATTLE',faterr,syntax=.true.)
!!       if (temp < 0) &
!!          call ferror('struct_vibrations','Need positive TEMP in PHONON_RATTLE',faterr,syntax=.true.)
!!
!!       ! optional parameters
!!       if (s%c%ismolecule) then
!!          root = trim(fileroot) // "-*.xyz"
!!       else
!!          root = trim(fileroot) // "-*.in"
!!       end if
!!       idx = index(root,'*')
!!       word = lgetword(line,lp)
!!       if (equal(word,"root")) then
!!          root = getword(line,lp)
!!          idx = index(root,'*')
!!          if (idx == 0) then
!!             call ferror('struct_vibrations','ROOT must contain a * character',faterr,line,syntax=.true.)
!!             return
!!          end if
!!       end if
!!
!!       ! naming
!!       pre = root(:idx-1)
!!       post = root(idx+1:)
!!       npad = ceiling(log10(nstruct+0.1d0))
!!
!!       ! create nstruct structures
!!       do i = 1, nstruct
!!          call s%c%vib%phonon_rattle(s%c,temp,seed)
!!
!!          filename = pre // string(i,npad,pad0=.true.) // post
!!          call caux%struct_new(seed,errmsg)
!!          if (len_trim(errmsg) > 0) then
!!             call ferror('struct_drivers',errmsg,faterr,syntax=.true.)
!!             return
!!          end if
!!          call caux%write_any_file(filename,errmsg)
!!          if (len_trim(errmsg) > 0) &
!!             call ferror("struct_vibrations",errmsg,faterr)
!!       end do
!!    end if
!!
!!    ! wrap up
!!    if (verbose) &
!!       write (uout,*)
!!
!!  contains
!!    !> Read a q-point, either from coordinates or from ID. Returns idq = -1
!!    !> if not found.
!!    subroutine readq()
!!      real*8, parameter :: eps = 1d-3
!!      integer :: i
!!
!!      idq = -1
!!      lpo = lp
!!      ok = eval_next(q(1),line,lp)
!!      ok = ok .and. eval_next(q(2),line,lp)
!!      ok = ok .and. eval_next(q(3),line,lp)
!!      if (ok) then
!!         do i = 1, s%c%vib%nqpt
!!            if (all(abs(q - s%c%vib%qpt(:,i)) < eps)) then
!!               idq = i
!!               return
!!            end if
!!         end do
!!      else
!!         lp = lpo
!!         ok = isinteger(idq,line,lp)
!!         if (.not.ok) idq = -1
!!      end if
!!
!!    end subroutine readq
!!  end subroutine struct_vibrations

  !> Try to determine the molecular cell from the crystal geometry
  module subroutine struct_molcell(s,line)
    use systemmod, only: system
    use global, only: rborder_def, eval_next, dunit0, iunit
    use tools_io, only: ferror, faterr, uout, string

    type(system), intent(inout) :: s
    character*(*), intent(in) :: line

    integer :: i, j, lp
    real*8 :: xmin(3), xmax(3), rborder, raux
    logical :: ok

    if (.not.s%c%ismolecule) then
       call ferror('struct_molcell','MOLCELL works with MOLECULE, not CRYSTAL.',faterr,syntax=.true.)
       return
    end if
    if (any(abs(s%c%bb-90d0) > 1d-5)) then
       call ferror('struct_molcell','MOLCELL only allowed for orthogonal cells.',faterr,syntax=.true.)
       return
    end if

    ! defaults
    rborder = rborder_def

    ! read optional border input
    lp = 1
    ok = eval_next(raux,line,lp)
    if (ok) rborder = raux / dunit0(iunit)

    ! find the encompassing cube
    xmin = 1d40
    xmax = -1d30
    do i = 1, s%c%ncel
       do j = 1, 3
          xmin(j) = min(xmin(j),s%c%at(i)%x(j))
          xmax(j) = max(xmax(j),s%c%at(i)%x(j))
       end do
    end do

    ! apply the border
    do j = 1, 3
       xmin(j) = max(xmin(j) - rborder / s%c%aa(j),0d0)
       xmax(j) = min(xmax(j) + rborder / s%c%aa(j),1d0)
       s%c%molborder(j) = min(xmin(j),1d0-xmax(j))
    end do

    ! some output
    write (uout,'("* MOLCELL: set up a molecular cell")')
    write (uout,'("+ Limit of the molecule within the cell (cryst coords):")')
    write (uout,'("  a axis: ",A," -> ",A)') trim(string(s%c%molborder(1),'f',10,4)), trim(string(1d0-s%c%molborder(1),'f',10,4))
    write (uout,'("  b axis: ",A," -> ",A)') trim(string(s%c%molborder(2),'f',10,4)), trim(string(1d0-s%c%molborder(2),'f',10,4))
    write (uout,'("  c axis: ",A," -> ",A)') trim(string(s%c%molborder(3),'f',10,4)), trim(string(1d0-s%c%molborder(3),'f',10,4))

  end subroutine struct_molcell

  !> Calculate the Effective Coordination Number (ECON).
  module subroutine struct_econ(s)
    use citations, only: cite_print, cite_econ_2016, cite_econ_1979
    use systemmod, only: system
    use crystalmod, only: econ_weight, econ_wmin
    use global, only: iunitname0, dunit0, iunit
    use tools_io, only: uout, string, ioj_left, ioj_right, ferror, faterr
    use types, only: realloc
    type(system), intent(inout) :: s

    integer :: i, j, k
    integer, allocatable :: eid(:), icn(:)
    real*8, allocatable :: dist(:)
    real*8, allocatable :: econij(:,:), ndij(:,:)
    real*8, allocatable :: econij_noit(:,:), ndij_noit(:,:)
    character(len=:), allocatable :: str, namestr
    integer, allocatable :: ncoord(:)
    integer, allocatable :: idxcoord(:,:)

    if (s%c%ismolecule) then
       call ferror('struct_econ','ECON only available for crystals',faterr,syntax=.true.)
       return
    end if

    allocate(econij(0:s%c%nspc,s%c%nneq),econij_noit(0:s%c%nspc,s%c%nneq))
    allocate(ndij(0:s%c%nspc,s%c%nneq),ndij_noit(0:s%c%nspc,s%c%nneq))
    allocate(ncoord(s%c%nneq),idxcoord(10,s%c%nneq))

    ! ECoN and integer coordination number of the non-equivalent atoms
    do i = 1, s%c%nneq
       call s%c%econ_atom(s%c%at(i)%x,econij(:,i),econij_noit(:,i),ndij(:,i),ndij_noit(:,i),&
          eid,dist)

       ! integer coordination number: the atoms with a weight of at least econ_wmin
       icn = pack(eid,econ_weight(dist,ndij(0,i)) >= econ_wmin)
       ncoord(i) = size(icn)
       if (ncoord(i) > size(idxcoord,1)) call realloc(idxcoord,2*ncoord(i),s%c%nneq)
       idxcoord(1:ncoord(i),i) = s%c%atcel(icn)%idx
    end do

    ! write the output
    write (uout, '("* ECON")')
    write (uout, '("+ Effective Coordination Number (ECoN), per-species")')
    call cite_print((/cite_econ_2016,cite_econ_1979/),comment=.true.)
    write (uout, '("# nid = non-equivalent atom ID. name = atomic name (symbol)")')
    write (uout, '("# spc = atomic species (* means all species)")')
    write (uout, '("# econ = effective coordination number species spc around non-equivalent")')
    write (uout, '("#        atom nid (iterative variant)")')
    write (uout, '("# 1econ = effective coordination number species spc around non-equivalent")')
    write (uout, '("#         atom nid (non-iterative variant using the shortest bond length))")')
    write (uout, '("# nd = mean weighted distance (",A,"), Eq. 3 in Nespolo, iterative variant. ")') iunitname0(iunit)
    write (uout, '("# 1nd = mean weighted distance (",A,"), non-iterative variant. ")') iunitname0(iunit)
    write (uout, '("# nid->spc   name(nid)->name(spc)     econ      1econ       nd         1nd")')
    do i = 1, s%c%nneq
       do j = 0, s%c%nspc
          if (j == 0) then
             str = "*   "
             namestr = "*      "
          else
             str = string(j,length=4,justify=ioj_left)
             namestr = string(s%c%spc(j)%name,length=7,justify=ioj_left)
          end if

          write (uout,'(A," -> ",A,A," -> ",99(A," "))') string(i,length=4,justify=ioj_right), str,&
             string(s%c%at(i)%name,length=9,justify=ioj_right), namestr,&
             string(econij(j,i),'f',length=10,decimal=4,justify=ioj_right),&
             string(econij_noit(j,i),'f',length=10,decimal=4,justify=ioj_right),&
             string(ndij(j,i)*dunit0(iunit),'f',length=10,decimal=4,justify=ioj_right),&
             string(ndij_noit(j,i)*dunit0(iunit),'f',length=10,decimal=4,justify=ioj_right)
       end do
    end do
    write (uout,*)

    write (uout, '("+ Integer coordination numbers from ECON")')
    write (uout, '("# Id/Name = non-equivalent atom. nd = mean weighted distance (",A,")")') iunitname0(iunit)
    write (uout, '("# CN = coordination number. The CN atoms in the environment at the end.")')
    write (uout,'("# Id      Name       nd     CN    Coordination environment")')
    do i = 1, s%c%nneq
       str = ""
       do k = 1, ncoord(i)
          str = trim(str) // " " // s%c%at(idxcoord(k,i))%name
       end do
       write (uout,'(4(A," "),"  ",A)') string(i,length=4,justify=ioj_right),&
          string(s%c%at(i)%name,length=9,justify=ioj_right),&
          string(ndij(0,i)*dunit0(iunit),'f',length=10,decimal=4,justify=ioj_right),&
          string(ncoord(i),length=4,justify=ioj_right), string(str)
    end do
    write (uout,*)

    deallocate(econij,ndij,econij_noit,ndij_noit)

  end subroutine struct_econ

  !> Identify atoms by their coordinates
  module subroutine struct_identify(s,line0,lp)
    use systemmod, only: system
    use global, only: iunit, iunit_bohr, iunit_ang, iunitname0, dunit0, &
       eval_next
    use tools_io, only: lgetword, getword, getline, equal, ferror,&
       faterr, uin, ucopy, uout, string, ioj_left, ioj_center, fopen_read,&
       lower
    use param, only: bohrtoa
    use types, only: realloc
    type(system), intent(in) :: s
    character*(*), intent(in) :: line0
    integer, intent(inout) :: lp

    logical :: ok
    character(len=:), allocatable :: line, word, lword
    real*8 :: x0(3), xmin(3), xmax(3), x0out(3)
    real*8, allocatable :: pointlist(:,:)
    integer :: i, j, n, idx
    logical :: found, doenv

    integer :: ldunit, unit, mm
    integer, parameter :: unit_au = 1
    integer, parameter :: unit_ang = 2
    integer, parameter :: unit_x = 3

    real*8, parameter :: eps = 1d-4

    ! default units
    if (s%c%ismolecule) then
       if (iunit == iunit_bohr) then
          ldunit = unit_au
       elseif (iunit == iunit_ang) then
          ldunit = unit_ang
       end if
    else
       ldunit = unit_x
    endif

    ! parse the first word
    doenv = .true.
    word = getword(line0,lp)
    lword = lower(word)
    if (equal(lword,'angstrom') .or.equal(lword,'ang')) then
       ldunit = unit_ang
    elseif (equal(lword,'bohr') .or.equal(lword,'au')) then
       ldunit = unit_au
    elseif (equal(lword,'cryst')) then
       ldunit = unit_x
    elseif (len_trim(lword) > 0) then
       doenv = .false.
    endif

    ! read the input coordinates
    allocate(pointlist(3,10))
    n = 0
    if (doenv) then
       word = getword(line0,lp)
       lword = lower(word)
       if (len_trim(lword) > 0) then
          call ferror('struct_identify','Unkwnon extra keyword',faterr,line0,syntax=.true.)
          return
       end if

       lp = 1
       ok = getline(uin,line,ucopy=ucopy)
       if (ok) then
          lword = lgetword(line,lp)
       else
          lword = ""
          lp = 1
       end if
       do while (ok.and..not.equal(lword,'endidentify').and..not.equal(lword,'end'))
          lp = 1
          ok = eval_next (x0(1), line, lp)
          ok = ok .and. eval_next (x0(2), line, lp)
          ok = ok .and. eval_next (x0(3), line, lp)
          if (ok) then
             ! this is a point, parse the last word
             lword = lgetword(line,lp)
             if (equal(lword,'angstrom') .or.equal(lword,'ang')) then
                unit = unit_ang
             elseif (equal(lword,'bohr') .or.equal(lword,'au')) then
                unit = unit_au
             elseif (equal(lword,'cryst')) then
                unit = unit_x
             else
                unit = ldunit
             endif

             if (unit == unit_ang) then
                x0 = s%c%c2x(x0 / bohrtoa - s%c%molx0)
             elseif (unit == unit_au) then
                x0 = s%c%c2x(x0 - s%c%molx0)
             endif
             n = n + 1
             if (n > size(pointlist,2)) then
                call realloc(pointlist,3,2*n)
             end if
             pointlist(:,n) = x0
          else
             ! this is an xyz file
             call readxyz()
          endif

          ! read next line
          lp = 1
          ok = getline(uin,line,ucopy=ucopy)
          if (ok) then
             lword = lgetword(line,lp)
          else
             line = ""
             lp = 1
          end if
       enddo
       lword = lgetword(line,lp)
       if (len_trim(lword) > 0) then
          call ferror('struct_identify','Unkwnon extra keyword',faterr,line,syntax=.true.)
          return
       end if
    else
       call readxyz()
    endif

    xmin = 1d40
    xmax = -1d40
    found = .false.
    ! identify the atoms
    write(uout,'("* IDENTIFY: match input coordinates to atoms or CPs in the structure")')
    if (.not.s%c%ismolecule) then
       write(uout,'("# (x,y,z) is the position in crystallographic coordinates ")')
    else
       write(uout,'("# (x,y,z) is the position in Cartesian coordinates (",A,")")') &
          iunitname0(iunit)
    end if
    write(uout,'("# id        x             y             z     mult name  ncp  cp")')

    do i = 1, n
       x0 = pointlist(:,i)
       x0out = x0
       if (s%c%ismolecule) x0out = (s%c%x2c(x0)+s%c%molx0) * dunit0(iunit)
       idx = s%f(s%iref)%identify_cp(x0,eps)
       mm = s%c%get_mult(x0)
       if (idx > 0) then
          write (uout,'(99(A," "))') string(i,length=4,justify=ioj_left), &
             (string(x0out(j),'f',length=13,decimal=8,justify=4),j=1,3), &
             string(mm,length=3,justify=ioj_center), &
             string(s%f(s%iref)%cpcel(idx)%name,length=5,justify=ioj_center), &
             string(s%f(s%iref)%cpcel(idx)%idx,length=4,justify=ioj_center), &
             string(idx,length=4,justify=ioj_center)
          do j = 1, 3
             xmin(j) = min(xmin(j),x0(j))
             xmax(j) = max(xmax(j),x0(j))
             found = .true.
          end do
       else
          write (uout,'(99(A," "))') string(i,length=4,justify=ioj_left), &
             (string(x0out(j),'f',length=13,decimal=8,justify=4),j=1,3), &
             string(mm,length=3,justify=ioj_center), &
             string(" --- not found --- ")
       endif
    end do
    deallocate(pointlist)

    if (found) then
       if (.not.s%c%ismolecule) then
          write(uout,'("#")')
          write(uout,'("+ Cube, x0 (cryst): ",3(A," "))') (string(xmin(j),'f',decimal=8),j=1,3)
          write(uout,'("+ Cube, x1 (cryst): ",3(A," "))') (string(xmax(j),'f',decimal=8),j=1,3)
          xmin = s%c%c2x(s%c%x2c(xmin) - 2)
          xmax = s%c%c2x(s%c%x2c(xmax) + 2)
          write(uout,'("+ Cube + 2 bohr, x0 (cryst): ",3(A," "))') (string(xmin(j),'f',decimal=8),j=1,3)
          write(uout,'("+ Cube + 2 bohr, x1 (cryst): ",3(A," "))') (string(xmax(j),'f',decimal=8),j=1,3)
          xmin = s%c%c2x(s%c%x2c(xmin) - 3)
          xmax = s%c%c2x(s%c%x2c(xmax) + 3)
          write(uout,'("+ Cube + 5 bohr, x0 (cryst): ",3(A," "))') (string(xmin(j),'f',decimal=8),j=1,3)
          write(uout,'("+ Cube + 5 bohr, x1 (cryst): ",3(A," "))') (string(xmax(j),'f',decimal=8),j=1,3)
       else
          xmin = s%c%x2c(xmin)+s%c%molx0
          xmax = s%c%x2c(xmax)+s%c%molx0
          write(uout,'("+ Cube, x0 (",A,"): ",3(A," "))') iunitname0(iunit), (string(xmin(j)*dunit0(iunit),'f',decimal=8),j=1,3)
          write(uout,'("+ Cube, x1 (",A,"): ",3(A," "))') iunitname0(iunit), (string(xmax(j)*dunit0(iunit),'f',decimal=8),j=1,3)
       end if
    end if
    write(uout,*)

  contains
    !> Read an xyz file and add the coordinates to pointlist
    subroutine readxyz()
      use types, only: realloc
      use tools_io, only: fclose

      integer :: lu, nat, i
      real*8 :: x0(3)
      character*20 :: atsym

      lu = fopen_read(word)
      read(lu,*) nat
      read(lu,*)
      do i = 1, nat
         read(lu,*) atsym, x0
         x0 = s%c%c2x(x0 / bohrtoa - s%c%molx0)
         n = n + 1
         if (n > size(pointlist,2)) then
            call realloc(pointlist,3,2*n)
         end if
         pointlist(:,n) = x0
      end do
      call fclose(lu)
    end subroutine readxyz

  end subroutine struct_identify

  !> Write a .mols file for neighcrys. Works even if Z' > 1 or if
  !> there are more than two molecules.
  module subroutine struct_makemols_neighcrys(line0,lp)
    use systemmod, only: system
    use tools_math, only: det3, cross
    use tools_io, only: getword, ferror, faterr, string, getline_raw, fopen_read, fclose, &
       fopen_write
    use types, only: realloc
    character*(*), intent(in) :: line0
    integer, intent(inout) :: lp

    character(len=:), allocatable :: errmsg
    character(len=:), allocatable :: file, line, line2
    logical :: laux, ok, isfs
    integer :: lu, i, j
    integer :: ncel, nmol, nmol2, idum, idax(3)
    integer, allocatable :: imap(:), idmol(:), iz(:)
    real*8, allocatable :: xx(:,:)
    real*8 :: rmat(3,3), xv(3), xnn
    character*10 :: cdum
    character*15, allocatable :: atlbl(:)

    real*8, parameter :: eps = 1d-6

    ! read the molecules in from the fort.21 file
    file = getword(line0,lp)
    inquire(file=file,exist=laux)
    if (.not.laux) &
       call ferror("makemols_neighcrys","file not found: " // string(file),faterr)

    ncel = 0
    nmol = 0
    lu = fopen_read(file)
    main: do while (getline_raw(lu,line))
       if (trim(line) == " Equivalent basis atoms") then
          ! default error message
          errmsg = "Unexpected error or end of line reading Equivalent basis atoms block"

          ! skip four lines
          ok = getline_raw(lu,line)
          ok = ok.and.getline_raw(lu,line)
          ok = ok.and.getline_raw(lu,line)
          ok = ok.and.getline_raw(lu,line)
          if (.not.ok) goto 999

          ! allocate space for the atomic information
          allocate(imap(10),idmol(10),iz(10),atlbl(10))

          ! read the atomic information and check against the loaded structure
          do while (.true.)
             ok = getline_raw(lu,line)
             if (.not.ok) goto 999
             if (len_trim(line) == 0) exit

             ncel = ncel + 1
             if (ncel > size(imap,1)) then
                call realloc(imap,2*ncel)
                call realloc(idmol,2*ncel)
                call realloc(iz,2*ncel)
                call realloc(atlbl,2*ncel)
             end if
             read(line,*,err=999,end=999) idum, iz(ncel), atlbl(ncel), cdum, idmol(ncel)
          end do
          if (ncel == 0) &
             call ferror("makemols_neighcrys","no atoms found in the fort.21 file",faterr)

          ! keep reading until we find the "crystallographic" keyword
          isfs = .false.
          do while (.true.)
             ok = getline_raw(lu,line)
             if (.not.ok) goto 999
             if (index(line,"foreshortened") > 0) isfs = .true.
             if (index(line,"crystallographic") > 0) exit
          end do

          ! reallocate and allocate coordinates
          call realloc(imap,ncel)
          call realloc(idmol,ncel)
          call realloc(iz,ncel)
          call realloc(atlbl,ncel)
          allocate(xx(3,ncel))

          ! read the coordinates
          errmsg = "Unexpected error or end of line reading the coordinates block"
          ncel = 0
          do while (.true.)
             ok = getline_raw(lu,line)
             if (.not.ok) goto 999
             if (len_trim(line) == 0) exit
             ok = ok .and. getline_raw(lu,line2)
             if (.not.ok) goto 999
             if (isfs) then
                ok = ok .and. getline_raw(lu,line2)
                if (.not.ok) goto 999
             end if

             ncel = ncel + 1
             if (ncel > size(imap,1)) then
                errmsg = "Too many atoms in coordinates block"
                goto 999
             end if
             read(line,*,err=999,end=999) idum, cdum, xx(:,ncel)
          end do

          ! we are done with this file
          nmol = maxval(idmol)
          exit main
       end if
    end do main
    call fclose(lu)
    errmsg = ""
    if (ncel == 0) &
       call ferror("makemols_neighcrys","no atoms found in the fort.21 file",faterr)
    if (nmol == 0) &
       call ferror("makemols_neighcrys","no molecules found in the fort.21 file",faterr)

    ! read the mols file
    file = getword(line0,lp)
    if (len_trim(file) == 0) then
       errmsg = "A name for the mols file is required"
       goto 999
    end if

    ! count the actual number of molecules
    nmol2 = 0
    do i = 1, nmol
       if (any(idmol(1:ncel) == i)) nmol2 = nmol2 + 1
    end do
    if (nmol2 == 0) &
       call ferror("makemols_neighcrys","no inequivalent molecules found in the fort.21 file",faterr)

    ! write the mols file
    lu = fopen_write(file)
    write (lu,'("MOLX ",A)') string(nmol2)
    do i = 1, nmol
       if (all(idmol(1:ncel) /= i)) cycle
       idax = 0
       do j = 1, ncel
          if (idmol(j) /= i) cycle

          if (idax(1) == 0) then
             idax(1) = j
             rmat(:,1) = xx(:,j)
          elseif (idax(2) == 0) then
             xnn = norm2(xx(:,j) - xx(:,idax(1)))
             if (xnn < eps) cycle
             idax(2) = j
             rmat(:,2) = (xx(:,j) - xx(:,idax(1))) / xnn
          else
             xnn = norm2(xx(:,j) - xx(:,idax(1)))
             if (xnn < eps) cycle
             rmat(:,3) = (xx(:,j) - xx(:,idax(1))) / xnn
             xv = cross(rmat(:,2),rmat(:,3))
             if (norm2(xv) >= eps) then
                idax(3) = j
                exit
             end if
          end if
       end do

       if (any(idax == 0)) then
          ! ! the molecule must be linear
          ! ! find any third atom in the system that is not collinear
          ! do j = 1, ncel
          !    if (idmol(j) == i) cycle
          !    xnn = norm2(xx(:,j) - xx(:,idax(1)))
          !    if (xnn < eps) cycle
          !    rmat(:,3) = (xx(:,j) - xx(:,idax(1))) / xnn
          !    xv = cross(rmat(:,2),rmat(:,3))
          !    if (norm2(xv) >= eps) then
          !       idax(3) = j
          !       exit
          !    end if
          ! end do
          call ferror("makemols_neighcrys","cannot be applied to a linear molecule",faterr)
       end if

       write (lu,'("X LINE  ",A," ",A," 1")') trim(atlbl(idax(1))), trim(atlbl(idax(2)))
       write (lu,'("Y PLANE ",A," ",A," 1"," ",A," 1")') &
          trim(atlbl(idax(1))), trim(atlbl(idax(2))), trim(atlbl(idax(3)))
    end do
    write (lu,'("ENDS")')
    call fclose(lu)

    return
999 continue

    call ferror('struct_makemols_neighcrys',errmsg,faterr,line,syntax=.true.)
    return

  end subroutine struct_makemols_neighcrys

  !> Put the atoms of one molecule in the same order as another.
  module subroutine struct_molreorder(line,lp)
    use systemmod, only: sy
    use crystalmod, only: crystal
    use crystalseedmod, only: crystalseed
    use tools, only: qcksort
    use tools_math, only: rmsd_walker, umeyama_graph_matching,&
       ullmann_graph_matching
    use tools_io, only: getword, string, ferror, faterr, lower, equal, uout, string
    use types, only: realloc
    character*(*), intent(in) :: line
    integer, intent(inout) :: lp

    type(crystal) :: cref, cx
    type(crystal), allocatable :: c(:)
    type(crystalseed) :: seed
    character*1024 :: fname(2)
    character(len=:), allocatable :: word, lword, wfile, msg
    integer :: i, n, is, ns, nat
    real*8 :: rms1, rms2, rmsmin, q1(3,3), q2(3,3), xcm1(3), xcm2(3), xnew(3)
    integer, allocatable :: isuse(:), isperm(:,:)
    integer, allocatable :: cidxorig(:,:)
    real*8, allocatable :: x1(:,:), x2(:,:), rmsd(:)
    logical, allocatable :: isinv(:)
    real*8, allocatable :: dref(:,:), ddg(:,:), ddh(:,:), mrot(:,:,:)
    logical :: moveatoms, doinv, umeyama
    integer, allocatable :: iz1(:), iz2(:), ncon1(:), ncon2(:), idcon1(:,:), idcon2(:,:), list(:,:)
    integer :: mcon, nlist
    character(len=:), allocatable :: errmsg

    integer, parameter :: isuse_valid = 0
    integer, parameter :: isuse_different_nat = 1
    integer, parameter :: isuse_incompatible_z = 2
    integer, parameter :: isuse_permutation_not_found = 3

    write(uout,'("* MOLREORDER: reorder the atoms in a molecule or a molecular crystal")')

    ! read the input
    ns = 0
    wfile = ""
    moveatoms = .false.
    doinv = .false.
    umeyama = .false.
    do while(.true.)
       word = getword(line,lp)
       lword = lower(word)
       if (equal(lword,'write')) then
          wfile = getword(line,lp)
       elseif (equal(lword,'moveatoms')) then
          moveatoms = .true.
       elseif (equal(lword,'inv')) then
          doinv = .true.
       elseif (equal(lword,'umeyama')) then
          umeyama = .true.
       elseif (equal(lword,'ullmann')) then
          umeyama = .false.
       elseif (len_trim(word) == 0) then
          exit
       else
          ns = ns + 1
          if (ns > 2) &
             call ferror("struct_molreorder","cannot order more than two structures",faterr)
          fname(ns) = word
       end if
    end do
    if (ns /= 2) &
       call ferror("struct_molreorder","need two structures to order",faterr)

    ! get the reference structure and check it is a molecule
    if (trim(fname(1)) == ".") then
       cref = sy%c
    else
       call struct_crystal_input(fname(1),-1,.false.,.false.,cr0=cref)
    end if
    if (.not.cref%isinit) &
       call ferror("struct_molreorder","could not load structure" // string(fname(1)),faterr)
    if (.not.cref%ismolecule) &
       call ferror("struct_molreorder","the first structure is not a molecule",faterr)
    if (cref%nmol > 1) &
       call ferror("struct_molreorder","the first structure contains more than one molecule",faterr)

    ! get the other structure (do not guess the symmetry)
    if (trim(fname(2)) == ".") then
       cx = sy%c
    else
       call struct_crystal_input(fname(2),-1,.false.,.false.,cr0=cx)
    end if
    if (.not.cx%isinit) &
       call ferror("struct_molreorder","could not load structure" // string(fname(2)),faterr)
    if (.not.cx%ismolecule) then
       if (.not.cx%ismol3d) &
          call ferror("struct_molreorder","the target structure is not a molecular crystal",faterr)
       call cx%wholemols(errmsg)
       if (len_trim(errmsg) > 0) then
          call ferror("struct_molreorder",errmsg,faterr,syntax=.true.)
          return
       end if
       if (any(cx%idxmol(1:cx%nmol) < 0)) &
          call ferror("struct_molreorder","the target structure must have whole molecules",faterr)
    end if

    ! read the fragments from cx into structures
    ns = cx%nmol
    allocate(c(ns))
    do i = 1, ns
       call seed%from_fragment(cx%mol(i),.true.)
       seed%border = 0d0
       call c(i)%struct_new(seed,errmsg)
       if (len_trim(errmsg) > 0) then
          call ferror('struct_drivers',errmsg,faterr,syntax=.true.)
          return
       end if
    end do

    ! allocate the use and permutation arrays
    allocate(isuse(ns),isperm(cref%ncel,ns))
    isuse = isuse_valid

    ! check that the number of atoms are equal
    do i = 1, ns
       if (cref%ncel /= c(i)%ncel) isuse(i) = isuse_different_nat
    end do
    nat = cref%ncel

    ! allocate some work space
    allocate(rmsd(ns),x1(3,nat),x2(3,nat),isinv(ns))

    ! make the mapping between structure+atom and the original cidx
    ! sort because the from_fragment routine also sorts
    allocate(cidxorig(nat,ns))
    do is = 1, ns
       if (isuse(is) /= isuse_valid) cycle
       do i = 1, nat
          cidxorig(i,is) = cx%mol(is)%at(i)%cidx
       end do
       call qcksort(cidxorig(:,is))
    end do

    ! calculate the permutations (isperm) with the appropriate method.
    ! if the permutation is not found, deactivate the structure.
    if (umeyama) then
       ! use the umeyama method
       allocate(dref(nat,nat),ddg(nat,nat),ddh(nat,nat))
       call cref%distmatrix(dref,conn=.true.)
       do is = 1, ns
          if (isuse(is) /= isuse_valid) cycle
          ddg = dref
          call c(is)%distmatrix(ddh,conn=.true.)
          call umeyama_graph_matching(nat,ddg,ddh,isperm(:,is))
          if (any(cref%spc(cref%at(1:nat)%is)%z /= c(is)%spc(c(is)%at(isperm(1:nat,is))%is)%z)) &
             isuse(is) = isuse_incompatible_z
       end do
       deallocate(dref,ddg,ddh)
    else
       ! use the ullmann method
       ! obtain the maximum number of bonds per atom
       mcon = 0
       do i = 1, cref%ncel
          mcon = max(mcon,cref%nstar(i)%ncon)
       end do
       do is = 1, ns
          if (isuse(is) /= isuse_valid) cycle
          do i = 1, c(is)%ncel
             mcon = max(mcon,c(is)%nstar(i)%ncon)
          end do
       end do

       ! allocate work space and prepare reference arrays
       allocate(iz1(nat),ncon1(nat),idcon1(mcon,nat),iz2(nat),ncon2(nat),idcon2(mcon,nat))
       idcon1 = 0
       do i = 1, nat
          iz1(i) = cref%spc(cref%atcel(i)%is)%z
          ncon1(i) = cref%nstar(i)%ncon
          idcon1(1:ncon1(i),i) = cref%nstar(i)%idcon(1:ncon1(i))
       end do

       ! run over all target structures
       do is = 1, ns
          if (isuse(is) /= isuse_valid) cycle

          ! arrays for the target structure
          idcon2 = 0
          do i = 1, nat
             iz2(i) = c(is)%spc(c(is)%atcel(i)%is)%z
             ncon2(i) = c(is)%nstar(i)%ncon
             idcon2(1:ncon2(i),i) = c(is)%nstar(i)%idcon(1:ncon2(i))
          end do

          ! run ullmann to get the list of candidates
          call ullmann_graph_matching(iz1,ncon1,idcon1,iz2,ncon2,idcon2,nlist,list)
          if (nlist == 0) then
             isuse(is) = isuse_permutation_not_found
          else
             ! select the candidate with the lowest rms
             rmsmin = huge(1d0)
             do i = 1, nlist
                call calculate_rms(is,list(:,i),.false.,rms1,q1)
                if (rms1 < rmsmin) then
                   isperm(:,is) = list(:,i)
                   rmsmin = rms1
                end if
                if (doinv) then
                   call calculate_rms(is,list(:,i),.true.,rms1,q1)
                   if (rms1 < rmsmin) then
                      isperm(:,is) = list(:,i)
                      rmsmin = rms1
                   end if
                end if
             end do
          end if
       end do

       ! wrap up
       deallocate(iz1,ncon1,idcon1,iz2,ncon2,idcon2)
    end if

    ! Get the rmsd from walker. If moveatoms, also save the rotation.
    if (moveatoms) allocate(mrot(3,3,ns))
    rmsd = huge(1d0)
    isinv = .false.
    do is = 1, ns
       if (isuse(is) /= isuse_valid) cycle

       call calculate_rms(is,isperm(:,is),.false.,rms1,q1)
       isinv(is) = .false.
       if (doinv) then
          call calculate_rms(is,isperm(:,is),.true.,rms2,q2)
          if (rms2 < rms1) then
             isinv(is) = .true.
             rms1 = rms2
             q1 = q2
          end if
       end if
       rmsd(is) = rms1
       if (moveatoms) mrot(:,:,is) = q1
    end do
    deallocate(x1,x2)

    ! report on the results
    write (uout,'("+ Reference structure: ",A)') cref%origin_label()
    write (uout,'("+ Target structure: ",A)') string(fname(2))
    if (cx%ismolecule) then
       write (uout,'("  The target structure is a molecule with ",A," fragments.")') string(ns)
    else
       write (uout,'("  The target structure is a molecular crystal with ",A," fragments.")') string(ns)
    end if
    if (umeyama) then
       write (uout,'("+ Method: umeyama")')
    else
       write (uout,'("+ Method: ullmann")')
    end if
    write (uout,'("# List of reordered structures (",A,")")') string(ns)
    write (uout,'("#id -- Reorder result --")')
    do is = 1, ns
       if (isuse(is) == isuse_different_nat) then
          msg = "the target and reference structures have different number of atoms"
       elseif (isuse(is) == isuse_incompatible_z) then
          msg = "the target and reference structures have different atomic types"
       elseif (isuse(is) == isuse_permutation_not_found) then
          msg = "ullmann could not find an appropriate permutation for the atomic sequence"
       else
          msg = ""
          do i = 1, nat
             msg = msg // " " // string(isperm(i,is))
          end do
       end if
       if (isuse(is) /= isuse_valid) then
          write (uout,'(" ",A," skipped (",A,")")') string(is,2), string(msg)
       else
          write (uout,'(" ",A," success (rmse=",A,",inv=",A,",perm=",A,")")') &
             string(is,2), trim(string(rmsd(is),'e',decimal=4)), string(isinv(is)), string(msg)
       end if
    end do
    write (uout,*)
    deallocate(rmsd,isinv)

    ! write the final structure
    if (len_trim(wfile) > 0 .and. all(isuse == isuse_valid)) then
       write (uout,'("* WRITE file: ",A/)') string(wfile)

       xcm1 = cref%mol(1)%cmass(.false.)

       call cx%makeseed(seed,.false.)
       n = 0
       do is = 1, ns
          xcm2 = cx%mol(is)%cmass(.false.)
          do i = 1, nat
             n = n + 1
             if (moveatoms) then
                xnew = cref%mol(1)%at(i)%r - xcm1
                xnew = matmul(mrot(:,:,is),xnew)
                xnew = xnew + xcm2
                xnew = cx%c2x(xnew)
             else
                xnew = cx%atcel(cidxorig(isperm(i,is),is))%x
             end if
             seed%x(:,n) = xnew
             seed%is(n) = cx%atcel(cidxorig(isperm(i,is),is))%is
             seed%atname(n) = cx%at(cx%atcel(cidxorig(isperm(i,is),is))%idx)%name
          end do
       end do

       call cx%struct_new(seed,errmsg)
       if (len_trim(errmsg) > 0) then
          call ferror('struct_drivers',errmsg,faterr,syntax=.true.)
          return
       end if
       call cx%wholemols(errmsg)
       if (len_trim(errmsg) > 0) then
          call ferror("struct_molreorder",errmsg,faterr,syntax=.true.)
          return
       end if
       call cx%write_any_file(wfile,errmsg)
       if (len_trim(errmsg) > 0) &
          call ferror("struct_molreorder",errmsg,faterr)
    end if
    deallocate(isperm,cidxorig,isuse,c)

  contains

    ! Calculate the rms between the reference molecule and the target
    ! molecule is using permutation isperm. If inv, invert the
    ! coordinates of the target molecule. Returns the rmsd and,
    ! possibly, the rotation matrix. Requires nat and having x1 and x2
    ! allocated.
    subroutine calculate_rms(is,isperm,inv,rms,mrot)
      integer, intent(in) :: is
      integer, intent(in) :: isperm(nat)
      logical, intent(in) :: inv
      real*8, intent(out) :: rms
      real*8, optional, intent(out) :: mrot(3,3)

      integer :: i
      real*8 :: q(3,3)

      if (present(mrot)) mrot = 0d0
      rms = huge(1d0)
      if (isuse(is) /= isuse_valid) return

      do i = 1, nat
         x1(:,i) = cref%at(i)%r
         x2(:,i) = c(is)%at(isperm(i))%r
      end do
      if (inv) x2 = -x2
      rms = rmsd_walker(x1,x2,q)
      if (present(mrot)) mrot = q

    end subroutine calculate_rms

  end subroutine struct_molreorder

  !> Move the atoms in a molecular crystal to match the atomic
  !> positions of the given molecules.
  module subroutine struct_molmove(line,lp)
    use crystalmod, only: crystal
    use crystalseedmod, only: crystalseed
    use fragmentmod, only: fragment
    use tools_math, only: rmsd_walker, umeyama_graph_matching
    use tools_io, only: getword, string, ferror, faterr, lower, equal, uout, string
    use types, only: realloc
    character*(*), intent(in) :: line
    integer, intent(inout) :: lp

    integer :: i, j, n, ns, nat, idmin
    type(crystal) :: cini, caux, cfin
    character*1024, allocatable :: fname(:)
    character(len=:), allocatable :: word, errmsg
    type(fragment), allocatable :: mol(:)
    type(crystalseed) :: seed
    real*8 :: rms, q1(3,3), xcm1(3), xcm2(3), xnew(3), dmin, dd
    real*8, allocatable :: x1(:,:), x2(:,:)
    integer, allocatable :: idx(:)
    logical, allocatable :: used(:)

    write(uout,'("* MOLMOVE: move the atoms in a molecule or a molecular crystal")')

    ! read the input
    ns = 0
    allocate(fname(10))
    do while (.true.)
       word = getword(line,lp)
       if (len_trim(word) == 0) exit

       ns = ns + 1
       if (ns > size(fname,1)) call realloc(fname,2*ns)
       fname(ns) = word
    end do
    if (ns < 3) &
       call ferror("struct_molmove","need more than two structures",faterr)

    ! write some output
    write (uout,'("+ Target structure: ",A)') string(fname(ns-1))
    do i = 1, ns - 2
    end do

    ! read the target
    call struct_crystal_input(fname(ns-1),-1,.false.,.false.,cr0=cini)
    if (cini%ismolecule.or..not.cini%ismol3d) &
       call ferror("struct_molmove","MOLMOVE can only be applied to molecular crystals (missing files?)",faterr)
    if (cini%nmol /= ns-2) &
       call ferror("struct_molmove","wrong number of molecules",faterr)

    ! read the fragments
    allocate(mol(ns-2))
    do i = 1, ns-2
       call struct_crystal_input(fname(i),1,.false.,.false.,cr0=caux)
       if (.not.caux%ismolecule.or.caux%nmol /= 1) &
          call ferror("struct_molmove","all fragments must be single molecules",faterr)
       mol(i) = caux%mol(1)
       do j = 1, caux%mol(1)%nat
          mol(i)%at(j)%r = mol(i)%at(j)%r + caux%molx0
       end do
    end do

    ! identify the molecules
    allocate(idx(cini%nmol),used(cini%nmol))
    used = .false.
    do i = 1, cini%nmol
       xcm1 = cini%mol(i)%cmass(.false.)

       dmin = 1d40
       do j = 1, cini%nmol
          if (used(j)) cycle
          xcm2 = mol(j)%cmass(.false.)
          dd = dot_product(xcm1-xcm2,xcm1-xcm2)
          if (dd < dmin) then
             dmin = dd
             idmin = j
          end if
       end do
       idx(i) = idmin
       used(idmin) = .true.
    end do
    deallocate(used)

    ! build the final structure
    call cini%makeseed(seed,.false.)
    n = 0
    do i = 1, cini%nmol
       ! check
       if (cini%mol(i)%nat /= mol(idx(i))%nat) &
          call ferror("struct_molmove","for molecule "//string(i)// " the number of atoms do not match",faterr)

       ! calculate the rotation matrix
       nat = cini%mol(i)%nat
       allocate(x1(3,nat),x2(3,nat))
       do j = 1, nat
          if (cini%spc(cini%mol(i)%at(j)%is)%z /= mol(idx(i))%spc(mol(idx(i))%at(j)%is)%z) &
             call ferror("struct_molmove","for molecule "//string(i)//" atom number "//&
             string(j)//" does not match",faterr)

          x1(:,j) = cini%mol(i)%at(j)%r
          x2(:,j) = mol(idx(i))%at(j)%r
       end do
       rms = rmsd_walker(x1,x2,q1)
       deallocate(x1,x2)

       ! some output
       xcm1 = mol(idx(i))%cmass(.false.)
       xcm2 = cini%mol(i)%cmass(.false.)
       write (uout,'("  Molecule ",A,": ",A," with rms = ",A," bohr, d(cm) = ",A," bohr")') string(i), &
          string(fname(idx(i))), string(rms,'f',decimal=4), string(norm2(xcm1-xcm2),'f',decimal=4)

       ! move the atoms and put them in the seed
       do j = 1, nat

          xnew = mol(idx(i))%at(j)%r - xcm1
          xnew = matmul(q1,xnew)
          xnew = xnew + xcm2
          xnew = cini%c2x(xnew)

          n = n + 1
          seed%x(:,n) = xnew
          seed%is(n) = cini%mol(i)%at(j)%is
       end do
    end do
    deallocate(mol,idx)

    ! write the final structure
    write (uout,'("+ Final structure: ",A)') string(fname(ns))
    write (uout,*)
    call cfin%struct_new(seed,errmsg)
    if (len_trim(errmsg) > 0) then
       call ferror('struct_drivers',errmsg,faterr,syntax=.true.)
       return
    end if
    call cfin%write_any_file(fname(ns),errmsg)
    if (len_trim(errmsg) > 0) &
       call ferror("struct_molmove",errmsg,faterr)
    deallocate(fname)

  end subroutine struct_molmove

  !> Calculate k-point grid to a certain Rk using VASP's recipe.
  module subroutine struct_kpoints(s,line)
    use crystalmod, only: kpoints_rkmax_def
    use tools_io, only: lgetword, equal, isreal, ferror, faterr, string, uout,&
       ioj_right
    type(system), intent(in) :: s
    character*(*), intent(in) :: line

    integer :: lp, nk(3), i, j
    real*8 :: rk, rkmax
    real*8, allocatable :: rk1(:), rk2(:)
    integer, allocatable :: nka(:,:)
    character(len=:), allocatable :: word
    logical :: ok

    rk = -1d0
    rkmax = kpoints_rkmax_def
    lp = 1
    do while (.true.)
       word = lgetword(line,lp)
       if (len_trim(word) == 0) then
          exit
       elseif (equal(word,"rkmax")) then
          ok = isreal(rkmax,line,lp)
          if (.not.ok) then
             call ferror('struct_kpoints','Syntax error in KPOINTS/RKMAX',faterr,syntax=.true.)
             return
          end if
       elseif (isreal(rk,word)) then
          exit
       else
          call ferror('struct_kpoints','Unknown keyword in KPOINTS: ' // word,faterr,syntax=.true.)
          return
       endif
    end do

    write (uout,'("* KPOINTS: calculate dimensions of uniform k-point grid.")')
    write (uout,*)
    if (rk > 0d0) then
       call s%c%get_kpoints(rk,nk)
       write (uout,'("+ Rk = ",A," | kpts = ",3(A," "))') string(rk,'f',decimal=1),&
          (string(nk(i)),i=1,3)
    elseif (rkmax > 0d0) then
       write (uout,'("# ---  Rk  ---   -- kpts --")')
       call s%c%get_kpoints_ranges(rkmax,rk1,rk2,nka)
       do j = 1, size(rk1,1)
          write (uout,'(A," -> ",A,"    ",3(A," "))') string(rk1(j),'f',5,1,ioj_right), &
             string(rk2(j),'f',5,1,ioj_right), (string(nka(i,j),2),i=1,3)
       end do
    end if
    write (uout,*)

  end subroutine struct_kpoints

  !> Calculate and print information about the Brilloun zone.
  module subroutine struct_bz(s,line)
    use citations, only: cite_print, cite_hinuma_2017
    use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr, c_loc
    use global, only: iunitname0, iunit, dunit0
    use tools_math, only: matinv, cellpar_from_metric, det3
    use tools_io, only: uout, faterr, ferror, string, ioj_right, ioj_center, lgetword,&
       equal, ioj_left, warning
    use tools, only: delaunay_reduction
    type(system), intent(in) :: s
    character*(*), intent(in) :: line

    interface
       ! The definitions and documentation for these functions are in doqhull.c
       subroutine runqhull_voronoi_step1(n,xstar,nf,nv,mnfv,ctx,ier) bind(c)
         use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr
         integer(c_int), value :: n
         real(c_double) :: xstar(3,n)
         integer(c_int) :: nf, nv, mnfv
         type(c_ptr) :: ctx
         integer(c_int) :: ier
       end subroutine runqhull_voronoi_step1
       subroutine runqhull_voronoi_step2(nf,nv,mnfv,ivws,xvws,nfvws,fvws,ctx) bind(c)
         use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr
         integer(c_int), value :: nf, nv, mnfv
         integer(c_int) :: ivws(nf)
         real(c_double) :: xvws(3,nv)
         integer(c_int) :: nfvws(mnfv)
         integer(c_int) :: fvws(mnfv)
         type(c_ptr), value :: ctx
       end subroutine runqhull_voronoi_step2
    end interface

    real*8 :: m_x2c_r(3,3), m_c2x_r(3,3), g(3,3), aa(3), bb(3), rmat(3,4), rdel(3,3)
    real*8 :: xstar(3,14), bz_ineighc(3,14), x0(3)
    integer :: i, j, n
    integer(c_int), allocatable :: ivws(:)
    real(c_double), allocatable :: xvws(:,:)
    integer :: bz_nf, bz_nv, bz_mnfv, bz_nside(14), bz_ineighx(3,14)
    integer, allocatable :: bz_iside(:,:)
    real*8, allocatable :: bz_x(:,:)
    type(c_ptr), target :: ctx
    integer(c_int) :: ier

    real*8, parameter :: eps_dnorm = 1d-5 !< minimum lattice vector length
    character*2, parameter :: lvecname(3) = (/"a*","b*","c*"/)

    integer :: lp, spgnum, itab, ntab
    logical :: dospecial, issuper
    character(len=:), allocatable :: word, errmsg, str
    character(len=3) :: ext
    character(len=8), allocatable :: lbl(:)
    real*8, allocatable :: xk(:,:), xkp(:,:), xw(:,:)
    real*8 :: mkp(3,3)
    integer, allocatable :: ipath(:,:)

    ! parse the options
    dospecial = .false.
    lp = 1
    do while (.true.)
       word = lgetword(line,lp)
       if (equal(word,"special")) then
          dospecial = .true.
       elseif (len_trim(word) > 0) then
          call ferror('struct_bz','Unknown extra keyword in BZ: ' // word,faterr,syntax=.true.)
          return
       else
          exit
       end if
    end do
    if (dospecial .and. s%c%ismolecule) then
       call ferror('struct_bz','BZ SPECIAL requires a crystal',faterr,syntax=.true.)
       return
    end if

    ! header
    write (uout,'("* BZ: calculate Brillouin-Zone geometry.")')

    ! find the reduced cell in reciprocal space
    m_x2c_r = transpose(s%c%m_x2c)
    call matinv(m_x2c_r,3)
    m_c2x_r = transpose(s%c%m_x2c)
    call delaunay_reduction(m_x2c_r,rmat,rbas=rdel)

    ! cell lengths and angles
    g = matmul(transpose(m_x2c_r),m_x2c_r)
    call cellpar_from_metric(g,aa,bb)

    ! construct star of lattice vectors -> use Delaunay reduction
    ! see 9.1.8 in ITC.
    n = 14
    xstar(:,1)  = rmat(:,1)
    xstar(:,2)  = rmat(:,2)
    xstar(:,3)  = rmat(:,3)
    xstar(:,4)  = rmat(:,4)
    xstar(:,5)  = rmat(:,1)+rmat(:,2)
    xstar(:,6)  = rmat(:,1)+rmat(:,3)
    xstar(:,7)  = rmat(:,2)+rmat(:,3)
    xstar(:,8)  = -(rmat(:,1))
    xstar(:,9)  = -(rmat(:,2))
    xstar(:,10) = -(rmat(:,3))
    xstar(:,11) = -(rmat(:,4))
    xstar(:,12) = -(rmat(:,1)+rmat(:,2))
    xstar(:,13) = -(rmat(:,1)+rmat(:,3))
    xstar(:,14) = -(rmat(:,2)+rmat(:,3))
    do i = 1, 14
       xstar(:,i) = matmul(m_x2c_r,xstar(:,i))
       if (norm2(xstar(:,i)) < eps_dnorm) &
          call ferror("wigner","Lattice vector too short. Please, check the unit cell definition.",faterr)
    end do

    call runqhull_voronoi_step1(n,xstar,bz_nf,bz_nv,bz_mnfv,ctx,ier)
    if (ier /= 0) &
       call ferror("struct_bz","qhull failed to compute the Brillouin-Zone geometry.",faterr)
    allocate(ivws(bz_nf),bz_iside(bz_mnfv,bz_nf),xvws(3,bz_nv))
    bz_nside = 0
    call runqhull_voronoi_step2(bz_nf,bz_nv,bz_mnfv,ivws,xvws,bz_nside(1:bz_nf),bz_iside,ctx)

    if (allocated(bz_x)) deallocate(bz_x)
    allocate(bz_x(3,bz_nv))
    do i = 1, bz_nv
       bz_x(:,i) = matmul(m_c2x_r,xvws(:,i))
    end do

    bz_ineighc = 0
    bz_ineighx = 0
    do i = 1, bz_nf
       bz_ineighc(:,i) = xstar(:,ivws(i))
       bz_ineighx(:,i) = nint(matmul(m_c2x_r,xstar(:,ivws(i))))
    end do
    deallocate(ivws,xvws)

    write (uout,'("+ Reciprocal lattice vectors (",A,"^-1)")') iunitname0(iunit)
    do i = 1, 3
       write (uout,'("    ",A,": ",3(A," "))') lvecname(i),&
          (string(m_x2c_r(j,i)/dunit0(iunit),'f',length=16,decimal=10,justify=5),j=1,3)
    end do
    write (uout,'("  Reciprocal lattice parameters (bohr^-1): ",3(A,"  "))') &
       string(aa(1),'f',decimal=6), string(aa(2),'f',decimal=6), string(aa(3),'f',decimal=6)
    write (uout,'("  Reciprocal lattice angles (degrees): ",3(A,"  "))') &
       string(bb(1),'f',decimal=3), string(bb(2),'f',decimal=3), string(bb(3),'f',decimal=3)
    write (uout,*)

    write (uout,'("+ Vertex of the BZ in reciprocal cryst. coords. (",A,")")') string(bz_nv)
    write (uout,'("# id = vertex ID. xyz = vertex cryst. coords. d = vertex distance to origin (",A,"^-1).")') iunitname0(iunit)
    write (uout,'(5("  ",A))') string("id",length=3,justify=ioj_right),&
       string("x",length=11,justify=ioj_center),&
       string("y",length=11,justify=ioj_center),&
       string("z",length=11,justify=ioj_center),&
       string("d ("//iunitname0(iunit)//"^-1)",length=14,justify=ioj_center)
    do i = 1, bz_nv
       x0 = matmul(m_x2c_r,bz_x(:,i))
       write (uout,'(5("  ",A))') string(i,length=3,justify=ioj_right), &
          (string(bz_x(j,i),'f',length=11,decimal=6,justify=4),j=1,3), &
          string(norm2(x0)/dunit0(iunit),'f',length=14,decimal=8,justify=4)
    enddo
    write (uout,*)

    write (uout,'("+ Faces of the BZ cell (",A,")")') string(bz_nf)
    write (uout,'("# Face ID: vertexID1 vertexID2 ...")')
    do i = 1, bz_nf
       write (uout,'("  ",A,": ",999(A," "))') string(i,length=2,justify=ioj_right), &
          (string(bz_iside(j,i),length=2),j=1,bz_nside(i))
    end do
    write (uout,*)

    write (uout,'("+ Lattice vectors for the BZ neighbors")')
    write (uout,'("# FaceID: Voronoi lattice vector (cryst. coords.)")')
    do i = 1, bz_nf
       write (uout,'("  ",A,": ",99(A," "))') string(i,length=2,justify=ioj_right), &
          (string(bz_ineighx(j,i),length=2,justify=ioj_right),j=1,3)
    end do
    write (uout,*)

    ! special k-points and band path
    if (dospecial) then
       call s%c%special_kpoints(ext,spgnum,lbl,xk,xkp,mkp,ipath,issuper,errmsg)
       if (len_trim(errmsg) > 0) then
          call ferror('struct_bz','Cannot calculate the special k-points: ' // errmsg,faterr)
          return
       end if
       write (uout,'("+ Special k-points")')
       call cite_print((/cite_hinuma_2017/),comment=.true.)
       write (uout,'("  Space group number: ",A)') string(spgnum)
       write (uout,'("  Extended Bravais lattice: ",A)') ext
       if (issuper) &
          call ferror('struct_bz','The lattice of this crystal is a superlattice of the one found &
          &by spglib: the special k-points refer to the Brillouin zone of the latter',warning)
       write (uout,*)

       ! one table if the reciprocal cell of the crystal is primitive,
       ! another in the primitive reciprocal cell of HPKOT otherwise
       ntab = merge(1,2,nint(abs(det3(mkp))) == 1)
       do itab = 1, ntab
          if (itab == 1) then
             write (uout,'("+ Special k-points in the reciprocal cell of the crystal")')
             xw = xk
          else
             write (uout,'("+ Special k-points in the primitive reciprocal cell")')
             write (uout,'("# Primitive reciprocal lattice vectors (reciprocal cryst. coords. of the crystal)")')
             do i = 1, 3
                write (uout,'("    ",A,": ",3(A," "))') lvecname(i),&
                   (string(mkp(j,i),'f',length=11,decimal=6,justify=4),j=1,3)
             end do
             xw = xkp
          end if
          write (uout,'("# xyz = point cryst. coords. d = point distance to origin (",A,"^-1).")') iunitname0(iunit)
          write (uout,'(5("  ",A))') string("label",length=8,justify=ioj_left),&
             string("x",length=11,justify=ioj_center),&
             string("y",length=11,justify=ioj_center),&
             string("z",length=11,justify=ioj_center),&
             string("d ("//iunitname0(iunit)//"^-1)",length=14,justify=ioj_center)
          do i = 1, size(lbl,1)
             x0 = matmul(m_x2c_r,xk(:,i))
             write (uout,'(5("  ",A))') string(lbl(i),length=8,justify=ioj_left), &
                (string(xw(j,i),'f',length=11,decimal=6,justify=4),j=1,3), &
                string(norm2(x0)/dunit0(iunit),'f',length=14,decimal=8,justify=4)
          end do
          write (uout,*)
       end do

       write (uout,'("+ Suggested band path (",A," segments)")') string(size(ipath,2))
       str = trim(lbl(ipath(1,1)))
       do i = 1, size(ipath,2)
          if (i > 1) then
             if (ipath(1,i) /= ipath(2,i-1)) &
                str = str // " | " // trim(lbl(ipath(1,i)))
          end if
          str = str // "-" // trim(lbl(ipath(2,i)))
       end do
       write (uout,'("  ",A)') str
       write (uout,*)
    end if

  end subroutine struct_bz

  !> Tools for editing and processing 1D x-ray powder diffraction
  !> patterns.
  module subroutine struct_xrpd(line0)
    use citations, only: cite_print, cite_gpwdf_2024, cite_xrpd_bg_2001
    use crystalmod, only: david_sivia_calculate_background, xrpd_peaklist, xrpd_th2_max
    use global, only: fileroot
    use tools_io, only: uout, getword, lgetword, equal, ferror, faterr, isinteger, string,&
       file_read_xy, fopen_write, fclose, isreal
    use tools_math, only: interp1
    use types, only: realloc
    character*(*), intent(in) :: line0

    character(len=:), allocatable :: word, lword, xyfile, file, amorfile, errmsg
    integer :: lp, nknot, n, lu, i, nadj, na, nbroad
    logical :: ok
    real*8, allocatable :: x(:), y(:), yout(:), yfit(:), xa(:), ya(:), yamor(:)
    real*8 :: ymax_peakdetect, rms, lambda, fpol, fwhmmax, fbroad, scale0, scale, xeps, sigma, noise
    logical :: lambdaset, fpolset, dropbroad, nocounts
    type(xrpd_peaklist) :: p, pin

    integer, parameter :: nknot_def = 20

    ! header
    write (uout,'("* XRPD: processing of X-ray powder diffraction data")')

    lp = 1
    word = lgetword(line0,lp)
    if (equal(word,"background")) then
       ! background fit using David-Sivia's method
       !   BACKGROUND file-xy.s file-newxy.s [nknot.i] [NOCOUNTS] [NOISE sigma.r]
       !              [AMORPHOUS file-amor-xy.s] [SCALE s.r]
       write (uout,'("+ BACKGROUND: Fitting background to experimental XRPD data")')
       call cite_print((/cite_xrpd_bg_2001/),comment=.true.)

       ! read file names and header
       xyfile = getword(line0,lp)
       write (uout,'("  Reading the pattern from file: ",A)') trim(xyfile)
       file = getword(line0,lp)
       write (uout,'("  Writting background to file: ",A)') trim(file)
       ok = isinteger(nknot,line0,lp)
       if (.not.ok) nknot = nknot_def
       write (uout,'("  Number of knots: ",A)') string(nknot)
       amorfile = ""
       scale0 = -1d0
       nocounts = .false.
       noise = -1d0
       do while (.true.)
          lword = lgetword(line0,lp)
          if (equal(lword,"nocounts")) then
             nocounts = .true.
             ok = .true.
          elseif (equal(lword,"noise")) then
             ok = isreal(noise,line0,lp)
             if (ok) ok = (noise > 0d0)
          elseif (equal(lword,"amorphous")) then
             amorfile = getword(line0,lp)
             ok = (len_trim(amorfile) > 0)
          elseif (equal(lword,"scale")) then
             ok = isreal(scale0,line0,lp)
             if (ok) ok = (scale0 >= 0d0)
          elseif (len_trim(lword) > 0) then
             ok = .false.
          else
             exit
          end if
          if (.not.ok) then
             call ferror('struct_xrpd','wrong value or unknown keyword: ' // lword,faterr,line0,syntax=.true.)
             return
          end if
       end do
       if (scale0 >= 0d0 .and. len_trim(amorfile) == 0) then
          call ferror('struct_xrpd','SCALE requires AMORPHOUS',faterr,line0,syntax=.true.)
          return
       end if

       ! read the pattern
       call file_read_xy(xyfile,n,x,y,errmsg)
       if (len_trim(errmsg) > 0) &
          call ferror('struct_xrpd',errmsg,faterr)
       if (n < 3) &
          call ferror('struct_xrpd','not enough points in the pattern: ' // trim(xyfile),faterr)
       if (any(x(2:n) < x(1:n-1))) &
          call ferror('struct_xrpd','the 2*theta in the pattern must be in increasing order: ' // trim(xyfile),faterr)

       if (len_trim(amorfile) > 0) then
          ! read the pattern of the amorphous reference and interpolate
          ! it to the angles of the pattern
          write (uout,'("  Reading the amorphous reference from file: ",A)') trim(amorfile)
          call file_read_xy(amorfile,na,xa,ya,errmsg)
          if (len_trim(errmsg) > 0) &
             call ferror('struct_xrpd',errmsg,faterr)
          xeps = 1d-6 * (x(n) - x(1))
          if (na < 2) &
             call ferror('struct_xrpd','not enough points in the amorphous reference: ' // trim(amorfile),faterr)
          if (any(xa(2:na) <= xa(1:na-1))) &
             call ferror('struct_xrpd','the 2*theta in the amorphous reference must be in increasing order: ' //&
                trim(amorfile),faterr)
          if (xa(1) > x(1) + xeps .or. xa(na) < x(n) - xeps) &
             call ferror('struct_xrpd','the amorphous reference does not cover the 2*theta range of the pattern',faterr)
          allocate(yamor(n))
          do i = 1, n
             yamor(i) = interp1(na,xa,ya,x(i))
          end do
       end if

       ! calculate the background; with a reference, scaled reference
       ! plus spline (yamor is absent if not allocated)
       yout = david_sivia_calculate_background(n,x,y,errmsg,nknot=nknot,yamor=yamor,scale0=scale0,scale=scale,&
          nocounts=nocounts,noise0=noise,sigma=sigma)
       if (len_trim(errmsg) > 0) &
          call ferror('struct_xrpd',errmsg,faterr)
       if (sigma < 0d0) then
          write (uout,'("  Standard deviation of the intensities: their square root (counts; see NOCOUNTS otherwise)")')
       elseif (noise > 0d0) then
          write (uout,'("  Standard deviation of the intensities: given, ",A)') string(sigma,'e',decimal=4)
       else
          write (uout,'("  Standard deviation of the intensities: estimated from the pattern",A,", ",A)') &
             trim(merge(" minus the scaled reference","                           ",allocated(yamor))),&
             string(sigma,'e',decimal=4)
          if (.not.nocounts) &
             write (uout,'("  (NOCOUNTS applied: the pattern has zero or negative intensities)")')
       end if
       if (allocated(yamor)) &
          write (uout,'("  Scale factor of the amorphous reference (",A,"): ",A)') &
             trim(merge("given ","fitted",scale0 >= 0d0)), string(scale,'e',decimal=6)

       ! write the background to the file
       lu = fopen_write(file)
       write (lu,'("## x  yobs-ybackground  ybackground  yobs")')
       do i = 1, n
          write (lu,'(4(A," "))') string(x(i),'f',decimal=10),&
             string(y(i)-yout(i),'e',decimal=10), string(yout(i),'e',decimal=10),&
             string(y(i),'e',decimal=10)
       end do
       call fclose(lu)

    elseif (equal(word,"fit")) then
       ! fit an experimental XRPD profile
       !   FIT file-xy.s [ymax_peakdetect.r] [nadj.i] [LAMBDA l.r] [FPOL fpol.r]
       !       [FWHMMAX w.r] [DROPBROAD]

       ! header
       write (uout,'("+ FIT: Fitting a peak profile to experimental XRPD data")')
       call cite_print((/cite_gpwdf_2024/),comment=.true.)

       ! read the input options
       file = getword(line0,lp)
       ymax_peakdetect = -huge(1d0)
       nadj = 2
       ok = isreal(ymax_peakdetect,line0,lp)
       if (ok) then
          ok = isinteger(nadj,line0,lp)
          if (nadj /= 1 .and. nadj /= 2) &
             call ferror('struct_xrpd','Number of adjacent points (NADJ) must be 1 or 2',faterr)
       end if
       if (.not.read_options()) return

       ! run the peak fit
       write (uout,'("  Reading the pattern from file: ",A)') trim(file)
       call p%from_profile_file(file,rms,errmsg,.true.,ymax_peakdetect,nadj,xorig=x,yorig=y,ycalc=yfit,&
          lambda0=lambda,fwhmmax0=fwhmmax,dropbroad0=dropbroad,nbroad=nbroad,fbroad=fbroad)
       if (len_trim(errmsg) > 0) &
          call ferror('struct_xrpd',errmsg,faterr)
       call set_radiation()
       call print_broad()

       ! write the profile to disk
       file = trim(fileroot) // "_fit.dat"
       write (uout,'("  Writing original and fitted profile to file: ",A)') trim(file)
       lu = fopen_write(file)
       write (lu,'("## x yorig ycalc")')
       do i = 1, size(x,1)
          write (lu,'(3(A," "))') string(x(i),'f',decimal=10), string(y(i),'f',decimal=10),&
             string(yfit(i),'f',decimal=10)
       end do
       call fclose(lu)

       ! final list of peaks to disk
       file = trim(fileroot) // ".peaks"
       write (uout,'("+ List of peaks written to file: ",A)') file
       call p%write(file)
    elseif (equal(word,"refit")) then
       ! refit an experimental XRPD profile with a user-provided peaks file
       !   REFIT file-xy.s file.peaks [LAMBDA l.r] [FPOL fpol.r] [FWHMMAX w.r] [DROPBROAD]

       ! read file names and header
       write (uout,'("+ REFIT: refit a powder pattern with a user-provided peaks file")')
       call cite_print((/cite_gpwdf_2024/),comment=.true.)
       xyfile = getword(line0,lp)
       write (uout,'("  Reading the pattern from file: ",A)') trim(xyfile)
       file = getword(line0,lp)
       if (len_trim(xyfile) == 0 .or. len_trim(file) == 0) then
          call ferror('struct_xrpd','REFIT needs the pattern and the peaks file names',faterr,line0,syntax=.true.)
          return
       end if
       write (uout,'("  Reading the peaks from file: ",A)') trim(file)
       if (.not.read_options()) return

       ! read the peaks file; the wavelength and polarization in the
       ! file are used and kept unless given in the input
       call pin%from_peaks_file(file,errmsg)
       if (len_trim(errmsg) > 0) &
          call ferror('struct_xrpd',errmsg,faterr)
       if (.not.lambdaset .and. pin%havelambda) lambda = pin%lambda

       ! fit the pattern
       call p%from_profile_file(xyfile,rms,errmsg,pkinput=pin,xorig=x,&
          yorig=y,ycalc=yfit,lambda0=lambda,fwhmmax0=fwhmmax,dropbroad0=dropbroad,nbroad=nbroad,fbroad=fbroad)
       if (len_trim(errmsg) > 0) &
          call ferror('struct_xrpd',errmsg,faterr)
       p%havelambda = pin%havelambda
       p%lambda = pin%lambda
       p%havefpol = pin%havefpol
       p%fpol = pin%fpol
       call set_radiation()
       write (uout,'("  2*theta range of the pattern used in the fit: ",A," ",A)') &
          string(x(1),'f',decimal=4), string(x(size(x,1)),'f',decimal=4)
       i = 0
       if (lambda > 0d0) i = count(pin%th2(1:pin%npeak) >= xrpd_th2_max(lambda))
       if (i > 0) &
          write (uout,'("  Input peaks beyond the highest 2*theta observable at the reference wavelength, not used: ",A)') &
             string(i)
       call print_broad()

       ! write the profile to disk
       file = trim(fileroot) // "_fit.dat"
       write (uout,'("  Writing original and fitted profile to file: ",A)') trim(file)
       lu = fopen_write(file)
       write (lu,'("## x yorig ycalc")')
       do i = 1, size(x,1)
          write (lu,'(3(A," "))') string(x(i),'f',decimal=10), string(y(i),'f',decimal=10),&
             string(yfit(i),'f',decimal=10)
       end do
       call fclose(lu)

       ! final list of peaks to disk
       file = trim(fileroot) // ".peaks"
       write (uout,'("+ List of peaks written to file: ",A)') file
       call p%write(file)
    else
       call ferror("struct_xrpd","unknown keyword in XRPD: " // word,faterr)
    end if
    write (uout,*)

  contains
    !> Read the optional keywords of FIT and REFIT at the end of the
    !> input line: LAMBDA and FPOL (wavelength in angstrom and
    !> polarization of the radiation used to measure the pattern),
    !> FWHMMAX (maximum FWHM of a peak), and DROPBROAD (leave the
    !> components with the maximum FWHM out of the list). Returns
    !> false if there is an error in the input.
    function read_options() result(ok)
      logical :: ok

      character(len=:), allocatable :: lword

      ok = .true.
      lambdaset = .false.
      fpolset = .false.
      lambda = -1d0
      fpol = -1d0
      fwhmmax = -1d0
      dropbroad = .false.
      do while (.true.)
         lword = lgetword(line0,lp)
         if (equal(lword,"lambda")) then
            ok = isreal(lambda,line0,lp)
            if (ok) ok = (lambda > 0d0)
            lambdaset = .true.
         elseif (equal(lword,"fpol")) then
            ok = isreal(fpol,line0,lp)
            if (ok) ok = (fpol >= 0d0 .and. fpol <= 1d0)
            fpolset = .true.
         elseif (equal(lword,"fwhmmax")) then
            ok = isreal(fwhmmax,line0,lp)
            if (ok) ok = (fwhmmax > 0d0)
         elseif (equal(lword,"dropbroad")) then
            dropbroad = .true.
         elseif (len_trim(lword) > 0) then
            ok = .false.
         else
            exit
         end if
         if (.not.ok) then
            call ferror('struct_xrpd','wrong value or unknown keyword: ' // lword,faterr,line0,syntax=.true.)
            return
         end if
      end do

    end function read_options

    !> Write the number of components of the fit whose FWHM is at the
    !> maximum (broad) and the area they carry.
    subroutine print_broad()

      if (nbroad == 0) return
      write (uout,'("  Components with the maximum FWHM (broad): ",A," (",A,"% of the area)")') &
         string(nbroad), string(100d0*fbroad,'f',decimal=1)
      if (dropbroad) &
         write (uout,'("  The broad components are not written to the list of peaks.")')

    end subroutine print_broad

    !> Save the wavelength and polarization given in the input in the
    !> list of peaks, to be written to the peaks file.
    subroutine set_radiation()

      if (lambdaset) then
         p%havelambda = .true.
         p%lambda = lambda
         write (uout,'("  Wavelength (ang): ",A)') string(lambda,'f',decimal=6)
      end if
      if (fpolset) then
         p%havefpol = .true.
         p%fpol = fpol
         write (uout,'("  Polarization factor: ",A)') string(fpol,'f',decimal=4)
      end if

    end subroutine set_radiation

  end subroutine struct_xrpd

end submodule proc
