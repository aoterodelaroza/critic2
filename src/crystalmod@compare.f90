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

! Comparison of crystal and molecular structures
submodule (crystalmod) compare
  implicit none

  !xx! private procedures
  ! subroutine compare_addmsg(cmp,str,iswarn)
  ! function compare_cancelled(errmsg,n) result(cancelled)
  ! subroutine compare_check_discard(cmp,i,ndis,nleft,errmsg)
  ! subroutine common_value(have,val,x,ok)
  ! subroutine merge_equal_peaks(p)
  ! subroutine crystal_match_atoms(c,noh,bas,dvec,n,u,iz,imap,errmsg)

  integer, parameter :: compare_npts = 10001 ! number of points in the powder and rdf profiles
  real*8, parameter :: compare_rend0 = 25d0 ! default final distance in the rdf (bohr)
  integer, parameter :: compare_amd_imax = 100 ! length of the AMD vector
  real*8, parameter :: compare_emd_discardp = 0.1d0 ! emd: discard signals below this intensity (highest I is 100)
  real*8, parameter :: compare_triangle_alpha = 1d0 ! width of the triangle in powder and rdf
  integer, parameter :: compare_msg_counter = 50 ! write a progress message every this many structures
  character(len=*), parameter :: compare_cancelmsg = "the comparison was cancelled"
  real*8, parameter :: crystal_match_exact = 1d-3 ! match of two crystals: an rms (bohr) that is not improved on
  real*8, parameter :: crystal_match_mirror = 0.9d0 ! a mirror image is taken if its rms is below this fraction of the other
  real*8, parameter :: crystal_match_same = 1d-3 ! atoms of a cell closer than this (bohr) are the same atom of the lattice
  integer, parameter :: crystal_match_maxsuper = 8 ! a supercell has at most this many primitive cells
  integer, parameter :: crystal_match_maxgrid = 32 ! the grid of the search for the nearest atoms has at most this many cells along each vector

contains

  !> Set up the comparison of the structures in c. If peaksfile is
  !> present, the structures for which peaksfile is not blank are
  !> lists of diffraction peaks read from that file, and the
  !> corresponding element of c is not used. If peaks is also present,
  !> the lists in it that have peaks are used instead of reading the
  !> file, whose name is then only the label of the list (and can be
  !> blank). Decide the comparison method if it is not given or not
  !> valid, remove the hydrogens from the structures in c if cmp%noh
  !> and, in the methods that use powder diffraction patterns, read
  !> the lists of peaks and find the radiation and the 2*theta range
  !> (radiation). The options in cmp are not modified: the values
  !> used in the comparison are returned in the corresponding _used
  !> fields. Returns non-empty errmsg on error.
  module subroutine compare_setup(cmp,c,errmsg,peaksfile,peaks)
    use crystalseedmod, only: crystalseed
    use tools_io, only: string
    use param, only: maxzat0
    class(struct_comparison), intent(inout) :: cmp
    type(crystal), intent(inout) :: c(:)
    character(len=:), allocatable, intent(out) :: errmsg
    character*(*), intent(in), optional :: peaksfile(:)
    type(xrpd_peaklist), intent(in), optional :: peaks(:)

    integer :: i, is, iz, ns, ndis, ndrop, nl
    logical :: lzc, ok, havelam
    integer, allocatable :: zcount1(:), zcount2(:)
    real*8 :: tshift, pad
    type(crystalseed) :: seed
    type(vstring) :: lines(5)

    ! initialize
    errmsg = ""
    cmp%nmsg = 0
    ns = size(c,1)
    cmp%ns = ns
    cmp%imethod_used = cmp%imethod
    cmp%th2ini_used = cmp%th2ini
    cmp%xend_used = cmp%xend
    cmp%lambda_used = cmp%lambda
    cmp%fpol_used = cmp%fpol
    cmp%isreflambda = .true.
    cmp%pklambda_common = .false.
    cmp%xinir = -1d0
    cmp%xendr = -1d0
    if (allocated(cmp%ispeaks)) deallocate(cmp%ispeaks)
    if (allocated(cmp%pklambda)) deallocate(cmp%pklambda)
    if (allocated(cmp%label)) deallocate(cmp%label)
    if (allocated(cmp%pk)) deallocate(cmp%pk)
    if (allocated(cmp%t)) deallocate(cmp%t)
    if (allocated(cmp%f)) deallocate(cmp%f)
    if (allocated(cmp%fx)) deallocate(cmp%fx)
    if (allocated(cmp%nf)) deallocate(cmp%nf)
    if (allocated(cmp%singleatom)) deallocate(cmp%singleatom)
    if (allocated(cmp%diff)) deallocate(cmp%diff)
    if (allocated(cmp%tdiff)) deallocate(cmp%tdiff)
    if (allocated(cmp%irepeat)) deallocate(cmp%irepeat)
    allocate(cmp%ispeaks(ns),cmp%label(ns))
    cmp%ispeaks = .false.
    if (present(peaksfile)) then
       if (size(peaksfile,1) < ns) then
          errmsg = 'inconsistent number of structures and peaks files'
          return
       end if
       if (present(peaks)) then
          if (size(peaks,1) < ns) then
             errmsg = 'inconsistent number of structures and lists of peaks'
             return
          end if
       end if
       do i = 1, ns
          cmp%ispeaks(i) = (len_trim(peaksfile(i)) > 0)
          if (present(peaks)) cmp%ispeaks(i) = cmp%ispeaks(i) .or. (peaks(i)%npeak > 0)
       end do
    end if

    ! check the input
    if (ns < 2) then
       errmsg = 'At least 2 structures are needed for the comparison'
       return
    end if
    if (cmp%lambda <= 0d0 .or. cmp%alpha < 0d0 .or. cmp%sigma < 0d0 .or. cmp%alpha + cmp%sigma <= 0d0 .or.&
       cmp%fpol < 0d0 .or. cmp%fpol > 1d0) then
       errmsg = 'invalid LAMBDA, ALPHA, SIGMA, or FPOL'
       return
    end if
    do i = 1, ns
       if (cmp%ispeaks(i)) cycle
       if (.not.c(i)%isinit) then
          errmsg = 'structure ' // string(i) // ' is not initialized'
          return
       end if
    end do
    if (any(cmp%ispeaks)) then
       if (cmp%ismol) then
          errmsg = 'reading peaks files only allowed for crystals'
          return
       end if
       if (cmp%imethod /= icompare_emd .and. cmp%imethod /= icompare_powder .and.&
          cmp%imethod /= icompare_gpwdf .and. cmp%imethod /= icompare_default) then
          errmsg = 'reading peaks files only allowed for GPWDF, EMD, and POWDER'
          return
       end if
    end if

    if (cmp%ismol) then
       do i = 1, ns
          if (.not.c(i)%ismolecule) then
             errmsg = 'structure ' // string(i) // ' is a crystal: it cannot be compared as a molecule'
             return
          end if
       end do
    end if

    ! strip the hydrogens (first: the method for molecules depends on
    ! the atoms that are compared)
    if (cmp%noh) then
       do i = 1, ns
          if (cmp%ispeaks(i)) cycle
          call c(i)%makeseed(seed,.true.)
          call seed%strip_hydrogens()
          call c(i)%struct_new(seed,errmsg)
          if (len_trim(errmsg) > 0) return
          if (cmp%ismol .and. c(i)%ncel == 0) then
             errmsg = 'molecule ' // string(i) // ' has no atoms other than hydrogens'
             return
          end if
       end do
       errmsg = ""
    end if

    ! decide on the method, if it is not already set to a valid value
    if (cmp%ismol) then
       ! get the Z count for the first molecule (ghost atoms have Z = 0)
       allocate(zcount1(0:maxzat0),zcount2(0:maxzat0))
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

       ! rdf if the atom counts are not the same, otherwise ullmann is
       ! the default, and it replaces the methods that use diffraction
       ! patterns (a molecule has none)
       if (.not.lzc) then
          cmp%imethod_used = icompare_rdf
       elseif (cmp%imethod_used == icompare_default .or. cmp%imethod_used == icompare_powder .or.&
          cmp%imethod_used == icompare_gpwdf .or. cmp%imethod_used == icompare_emd) then
          cmp%imethod_used = icompare_ullmann
       end if
    else
       if (cmp%imethod_used /= icompare_rdf .and. cmp%imethod_used /= icompare_amd .and.&
          cmp%imethod_used /= icompare_emd .and. cmp%imethod_used /= icompare_powder)&
          cmp%imethod_used = icompare_gpwdf
    end if

    ! labels for the structures
    do i = 1, ns
       if (cmp%ispeaks(i)) then
          cmp%label(i)%s = trim(peaksfile(i))
          if (len(cmp%label(i)%s) == 0) cmp%label(i)%s = "list of peaks " // string(i)
       else
          cmp%label(i)%s = c(i)%origin_label()
       end if
    end do

    ! the search for the cell (of a crystal given as a structure: a
    ! list of peaks is the reference of its pairs)
    if (cmp%imethod_used == icompare_gpwdf .and. cmp%vcmode /= xrpd_vcmode_sp) then
       if (cmp%vcmode /= xrpd_vcmode_local .and. cmp%vcmode /= xrpd_vcmode_global) then
          errmsg = 'invalid search for the cell in the variable-cell comparison'
       elseif (.not.gaussian_compare_available()) then
          errmsg = 'the variable-cell comparison needs critic2 compiled with the nlopt library'
       end if
       if (len_trim(errmsg) > 0) return
    end if

    ! defaults and checks for each method
    if (cmp%imethod_used == icompare_rdf) then
       if (cmp%sigma <= 0d0) then
          errmsg = 'SIGMA must be positive in the RDF comparison'
          return
       end if
       if (cmp%xend_used < 0d0) cmp%xend_used = compare_rend0
       if (cmp%xend_used <= compare_triangle_alpha) then
          errmsg = 'XEND must be larger than ' // string(compare_triangle_alpha,'f',decimal=1) //&
             ' bohr in the RDF comparison'
          return
       end if
       ! the step of the RDF grid must be smaller than the width of the triangle
       if (cmp%xend_used >= compare_triangle_alpha * real(compare_npts-1,8)) then
          errmsg = 'XEND must be smaller than ' // string(compare_triangle_alpha * real(compare_npts-1,8),'f',decimal=1) //&
             ' bohr in the RDF comparison'
          return
       end if
    end if
    if (cmp%imethod_used /= icompare_gpwdf .and. cmp%imethod_used /= icompare_powder .and.&
       cmp%imethod_used /= icompare_emd) return

    ! the rest is for the methods that use powder diffraction patterns
    if (cmp%imethod_used == icompare_powder .and. cmp%sigma <= 0d0) then
       errmsg = 'SIGMA must be positive in the POWDER comparison'
       return
    end if

    ! read the lists of peaks
    allocate(cmp%pk(ns))
    do i = 1, ns
       if (.not.cmp%ispeaks(i)) cycle
       ok = present(peaks)
       if (ok) ok = (peaks(i)%npeak > 0)
       if (ok) then
          ! (a list given by the caller; the comparison needs it sorted)
          cmp%pk(i) = peaks(i)
          call cmp%pk(i)%sort()
       else
          call cmp%pk(i)%from_peaks_file(peaksfile(i),errmsg)
       end if
       if (len_trim(errmsg) > 0) then
          errmsg = "error reading pattern " // string(i) // " from file " //&
             trim(peaksfile(i)) // ": " // errmsg
          return
       end if
       if (cmp%pk(i)%npeak == 0) then
          errmsg = "no peaks in pattern " // string(i) // ": " // cmp%label(i)%s
          return
       end if
    end do
    errmsg = ""

    ! the radiation and the 2*theta range
    call cmp%radiation(errmsg)
    if (len_trim(errmsg) > 0) return
    if (.not.cmp%isreflambda) &
       call compare_addmsg(cmp,"# Wavelength (ang): " // string(cmp%lambda_used,'f',decimal=6))
    if (.not.cmp%isreflambda .or. cmp%th2ini >= 0d0 .or. any(cmp%ispeaks)) then
       call compare_addmsg(cmp,"# Initial and final 2*theta: " // string(cmp%th2ini_used,'f',decimal=4) //&
          " " // string(cmp%xend_used,'f',decimal=4))
    end if
    if (.not.cmp%isreflambda .and. cmp%imethod_used == icompare_gpwdf) then
       call xrpd_kernel_info("# ",cmp%alpha,cmp%sigma,cmp%lambda_used,&
          0.5d0*(cmp%th2ini_used+cmp%xend_used),nl,lines)
       do i = 1, nl
          call compare_addmsg(cmp,lines(i)%s)
       end do
    end if
    havelam = any(cmp%pk%havelambda .and. cmp%ispeaks)

    ! The lists of peaks: convert to the angles at the reference
    ! wavelength and remove the peaks outside the range (in powder,
    ! keep those with tails inside the range).
    tshift = cmp%sigma * sqrt(-2d0 * log(1d-25)) ! peak tails in powder
    pad = 1d-10
    if (cmp%imethod_used == icompare_powder) pad = tshift
    do i = 1, ns
       if (.not.cmp%ispeaks(i)) cycle
       if (abs(cmp%pklambda(i) - cmp%lambda_used) > xrpd_lambda_eps) then
          call compare_addmsg(cmp,"# Wavelength (ang) of pattern " // string(i) // " (" // cmp%label(i)%s //&
             "): " // string(cmp%pklambda(i),'f',decimal=6))
       elseif (.not.cmp%lambdaset .and. .not.cmp%pk(i)%havelambda .and. havelam) then
          call compare_addmsg(cmp,"# Wavelength (ang) of pattern " // string(i) // " (" // cmp%label(i)%s //&
             "), not given in the file: " // string(cmp%pklambda(i),'f',decimal=6))
       end if
       call cmp%pk(i)%change_lambda(cmp%pklambda(i),xrpd_lambda_def,ndis)
       call cmp%pk(i)%restrict(cmp%xinir-pad,cmp%xendr+pad,ndrop)
       if (ndis + ndrop > 0) &
          call compare_addmsg(cmp,"# Peaks outside the 2*theta range in pattern " // string(i) // " (" //&
             cmp%label(i)%s // "), not compared: " // string(ndis+ndrop))
       if (cmp%pk(i)%npeak == 0) then
          errmsg = "no peaks in the 2*theta range in pattern " // string(i) // ": " // cmp%label(i)%s
          return
       end if
    end do

  end subroutine compare_setup

  !> Find the radiation and the 2*theta range of a comparison with
  !> powder diffraction patterns, from the options in cmp and its
  !> lists of peaks, still at their own wavelengths (cmp%ispeaks and
  !> cmp%pk, both with cmp%ns elements). Returns the wavelength and
  !> polarization of the calculated patterns (lambda_used, fpol_used),
  !> the wavelength of each list (pklambda), whether the lists set
  !> lambda_used because they share it (pklambda_common), the 2*theta
  !> range at lambda_used (th2ini_used, xend_used) and at the
  !> reference wavelength (xinir, xendr), or non-empty errmsg if the
  !> range is not valid: the wavelengths are returned then too. Its
  !> warnings are added to the messages of cmp. This is part of
  !> setup. It can also be called by itself, to know them before a
  !> comparison: of each list, only its wavelength, its polarization
  !> and its 2*theta range are used (its limits or, if it has none,
  !> its first and last peaks: the list must be sorted).
  module subroutine compare_radiation(cmp,errmsg)
    use tools_io, only: string
    class(struct_comparison), intent(inout) :: cmp
    character(len=:), allocatable, intent(out) :: errmsg

    integer :: i, ns
    logical :: ok, havefiles, th2iniset, xendset, cut
    logical, allocatable :: have(:)
    real*8, allocatable :: lami(:), val(:)
    real*8 :: lamf, fpolf, xa, xb, xar, xbr, xar0, xbr0
    real*8 :: th2ini, xend, lambda, fpol

    errmsg = ""
    ns = cmp%ns
    th2ini = cmp%th2ini
    xend = cmp%xend
    lambda = cmp%lambda
    fpol = cmp%fpol
    cmp%pklambda_common = .false.
    cmp%xinir = -1d0
    cmp%xendr = -1d0
    havefiles = any(cmp%ispeaks)
    allocate(lami(ns))

    ! Radiation. The wavelength (lambda) and polarization (fpol) of
    ! the calculated patterns are, in order of preference: the values
    ! given by the user, the values in the peaks files if they all
    ! have the same, the defaults. The angles in a list of peaks are
    ! at the wavelength given by the user or, if it is not given, the
    ! wavelength in its file or, if it has none, lambda.
    ! (the values are copied: a component of the list of patterns is
    ! not a contiguous array)
    lamf = -1d0
    if (.not.cmp%lambdaset) then
       have = cmp%pk%havelambda .and. cmp%ispeaks
       val = cmp%pk%lambda
       call common_value(have,val,lamf,ok)
       if (lamf > 0d0 .and. ok) lambda = lamf
       cmp%pklambda_common = (lamf > 0d0 .and. ok)
       if (.not.ok) &
          call compare_addmsg(cmp,"# The peaks files have different wavelengths: using the default for the rest.")
    end if
    if (.not.cmp%fpolset) then
       have = cmp%pk%havefpol .and. cmp%ispeaks
       val = cmp%pk%fpol
       call common_value(have,val,fpolf,ok)
       if (fpolf >= 0d0 .and. ok) fpol = fpolf
       if (.not.ok) &
          call compare_addmsg(cmp,"# The peaks files have different polarizations: using the default.")
    end if
    lami = lambda
    if (.not.cmp%lambdaset) then
       where (cmp%pk%havelambda .and. cmp%ispeaks) lami = cmp%pk%lambda
    end if
    cmp%isreflambda = (abs(lambda - xrpd_lambda_def) < xrpd_lambda_eps)
    cmp%pklambda = lami
    cmp%lambda_used = lambda
    cmp%fpol_used = fpol

    ! The patterns are compared using the angles of the reflections
    ! at the reference wavelength, so the peak widths have the same
    ! meaning regardless of the wavelength. The 2*theta range at the
    ! reference wavelength (xinir to xendr) is, in order of
    ! preference: the th2ini and xend given by the user (angles at
    ! lambda), the range common to all the lists of peaks (their
    ! limits or, if they have none, their first and last peaks plus a
    ! margin), the default range. With th2clamp, the range given by
    ! the user is cut to that of the lists. The reflections that are not
    ! observable at the reference wavelength (d < lambda_ref/2) are
    ! not compared.
    th2iniset = (th2ini >= 0d0)
    xendset = (xend >= 0d0)
    if (th2iniset) then
       call xrpd_th2_change_lambda(th2ini,lambda,xrpd_lambda_def,cmp%xinir)
       if (cmp%xinir < 0d0) then
          errmsg = 'invalid 2*theta range'
          return
       end if
    end if
    if (xendset) then
       xb = xrpd_th2_max(lambda)
       if (xend > xb) then
          xend = xb
          call compare_addmsg(cmp,'XEND reduced to ' // string(xend,'f',decimal=4) //&
             ': reflections with d < ' // string(0.5d0*xrpd_lambda_def,'f',decimal=4) //&
             ' ang are not compared',.true.)
       end if
       call xrpd_th2_change_lambda(xend,lambda,xrpd_lambda_def,cmp%xendr)
       if (cmp%xendr < 0d0) cmp%xendr = 180d0
    end if
    cut = .false.
    if (havefiles .and. (cmp%th2clamp .or. cmp%xinir < 0d0 .or. cmp%xendr < 0d0)) then
       xar0 = 0d0
       xbr0 = 180d0
       do i = 1, ns
          if (.not.cmp%ispeaks(i)) cycle
          call cmp%pk(i)%get_range(lami(i),xa,xb)
          call xrpd_th2_change_lambda(xa,lami(i),xrpd_lambda_def,xar)
          call xrpd_th2_change_lambda(xb,lami(i),xrpd_lambda_def,xbr)
          if (xar < 0d0) xar = 180d0
          if (xbr < 0d0) xbr = 180d0
          xar0 = max(xar0,xar)
          xbr0 = min(xbr0,xbr)
       end do
       ! (an angle that is cut is not the one given any more: the
       ! angle at lambda comes from it, below)
       if (cmp%xinir < 0d0) then
          cmp%xinir = xar0
       elseif (cmp%th2clamp .and. xar0 > cmp%xinir) then
          cmp%xinir = xar0
          th2iniset = .false.
          cut = .true.
       end if
       if (cmp%xendr < 0d0) then
          cmp%xendr = xbr0
       elseif (cmp%th2clamp .and. xbr0 < cmp%xendr) then
          cmp%xendr = xbr0
          xendset = .false.
          cut = .true.
       end if
    end if
    if (cmp%xinir < 0d0) cmp%xinir = xrpd_th2ini_def
    if (cmp%xendr < 0d0) cmp%xendr = xrpd_th2end_def

    ! the range at lambda, for the calculated patterns
    if (.not.th2iniset) then
       call xrpd_th2_change_lambda(cmp%xinir,xrpd_lambda_def,lambda,th2ini)
       if (th2ini < 0d0) then
          errmsg = 'wavelength too long for the 2*theta range'
          return
       end if
    end if
    if (.not.xendset) then
       call xrpd_th2_change_lambda(cmp%xendr,xrpd_lambda_def,lambda,xend)
       if (xend < 0d0) then
          xend = 180d0
          call xrpd_th2_change_lambda(xend,lambda,xrpd_lambda_def,cmp%xendr)
       end if
    end if
    if (cmp%xinir >= cmp%xendr .or. th2ini >= xend) then
       if (cut) then
          errmsg = 'the 2*theta range does not overlap that of the lists of peaks'
       elseif (havefiles .and. .not.(th2iniset .or. xendset)) then
          errmsg = 'the 2*theta ranges of the peaks files do not overlap'
       else
          errmsg = 'invalid 2*theta range'
       end if
       return
    end if
    cmp%th2ini_used = th2ini
    cmp%xend_used = xend

  end subroutine compare_radiation

  !> Calculate the functions used in the comparison for each of the
  !> structures in c (the same list as in setup): diffraction peaks
  !> (gpwdf, emd), diffraction or rdf profiles (powder, rdf) or AMD
  !> vectors (amd). Nothing is done in the molecular methods (sorted,
  !> umeyama, ullmann). If verbose, write the progress to the output.
  !> Returns non-empty errmsg on error, or if the calculation is
  !> cancelled (the GUI, see abort_poll in global).
  module subroutine compare_descriptors(cmp,c,errmsg,verbose)
    use global, only: abort_poll, abort_requested, progress_start, progress_step
    use tools_math, only: synthetic_powder
    use tools_io, only: uout, string
    use types, only: realloc
    use param, only: pi
    class(struct_comparison), intent(inout) :: cmp
    type(crystal), intent(inout) :: c(:)
    character(len=:), allocatable, intent(out) :: errmsg
    logical, intent(in), optional :: verbose

    logical :: verb
    integer :: i, j, k, n, ns, ncount, ierr, ndis
    integer, allocatable :: ndisv(:)
    real*8 :: tini, tend, nor, tshift, xinil, xendl, h
    real*8, allocatable :: t(:), ih(:), th2p(:), ip(:), xaux(:)

    ! (emd: the peaks of a calculated pattern)
    type emd_peaks
       real*8, allocatable :: th2(:), ip(:)
       character(len=:), allocatable :: errmsg
    end type emd_peaks
    type(emd_peaks), allocatable :: epk(:)
    character(len=:), allocatable :: lerrs
    type(vstring) :: lerrmsg

    ! initialize
    errmsg = ""
    cmp%nmsg = 0
    ns = cmp%ns
    verb = .false.
    if (present(verbose)) verb = verbose
    if (allocated(cmp%t)) deallocate(cmp%t)
    if (allocated(cmp%f)) deallocate(cmp%f)
    if (allocated(cmp%fx)) deallocate(cmp%fx)
    if (allocated(cmp%nf)) deallocate(cmp%nf)
    if (allocated(cmp%singleatom)) deallocate(cmp%singleatom)
    if (cmp%imethod_used == icompare_gpwdf .or. cmp%imethod_used == icompare_powder .or.&
       cmp%imethod_used == icompare_rdf .or. cmp%imethod_used == icompare_emd .or.&
       cmp%imethod_used == icompare_amd) call progress_start(ns,"structures")

    if (cmp%imethod_used == icompare_gpwdf) then
       ! gpwdf: calculate all the peak lists
       allocate(ndisv(ns))
       ndisv = 0
       ncount = 0
       ierr = 0
       lerrmsg%s = ""
       !$omp parallel do private(lerrs) schedule(dynamic)
       do i = 1, ns
          if (abort_poll()) cycle
          if (verb) then
             !$omp critical (ncount_)
             ncount = ncount + 1
             if (mod(ncount-1,compare_msg_counter) == 0) &
                write (uout,'("  ... calculating pattern ",A," of ",A,".")') string(ncount), string(ns)
             !$omp end critical (ncount_)
          end if

          ! the lists read from files are already in the range and at
          ! the reference wavelength
          call progress_step()
          if (cmp%ispeaks(i)) cycle

          call cmp%pk(i)%from_crystal(c(i),cmp%th2ini_used,cmp%xend_used,cmp%lambda_used,cmp%fpol_used,.false.,.false.,lerrs)
          if (len(lerrs) > 0) then
             ! report the first pattern that fails
             !$omp critical (errmsg_)
             if (ierr == 0 .or. i < ierr) then
                ierr = i
                lerrmsg%s = "error calculating pattern " // string(i) // " (" // cmp%label(i)%s // "): " // lerrs
             end if
             !$omp end critical (errmsg_)
             cycle
          end if

          ! angles at the reference wavelength; the reflections that
          ! are not observable are removed
          call cmp%pk(i)%change_lambda(cmp%lambda_used,xrpd_lambda_def,ndisv(i))
       end do
       !$omp end parallel do
       if (abort_requested) then
          errmsg = compare_cancelmsg
          return
       end if
       if (len_trim(lerrmsg%s) > 0) then
          errmsg = lerrmsg%s
          return
       end if
       do i = 1, ns
          if (cmp%ispeaks(i)) cycle
          call compare_check_discard(cmp,i,ndisv(i),cmp%pk(i)%npeak,errmsg)
          if (len_trim(errmsg) > 0) return
       end do

       ! one peak for the reflections at the same angle (the symmetry
       ! equivalents): the same cross-correlation, in fewer terms
       do i = 1, ns
          call merge_equal_peaks(cmp%pk(i))
       end do

    elseif (cmp%imethod_used == icompare_powder .or. cmp%imethod_used == icompare_rdf) then
       ! powder and rdf: calculate the profiles
       allocate(cmp%f(compare_npts,ns),cmp%singleatom(ns),t(compare_npts))
       cmp%singleatom = -1

       if (cmp%imethod_used == icompare_powder .and. .not.cmp%isreflambda) then
          ! range for the peak calculation at lambda: include the
          ! peaks outside the range whose tails are inside
          tshift = cmp%sigma * sqrt(-2d0 * log(1d-25))
          call xrpd_th2_change_lambda(max(cmp%xinir-tshift,1d-2),xrpd_lambda_def,cmp%lambda_used,xinil)
          call xrpd_th2_change_lambda(min(cmp%xendr+tshift,180d0),xrpd_lambda_def,cmp%lambda_used,xendl)
          if (xendl < 0d0) xendl = 180d0
       end if

       ncount = 0
       ierr = 0
       lerrmsg%s = ""
       !$omp parallel do private(tini,tend,nor,n,xaux,lerrs) firstprivate(t,ih,th2p,ip) schedule(dynamic)
       do i = 1, ns
          if (abort_poll()) cycle
          call progress_step()
          if (verb) then
             !$omp critical (ncount_)
             ncount = ncount + 1
             if (mod(ncount-1,compare_msg_counter) == 0) &
                write (uout,'("  ... calculating pattern ",A," of ",A,".")') string(ncount), string(ns)
             !$omp end critical (ncount_)
          end if

          if (cmp%imethod_used == icompare_rdf) then
             if (c(i)%ismolecule .and. c(i)%ncel == 1) then
                ! a single atom has no RDF: compare the atomic numbers
                cmp%singleatom(i) = c(i)%spc(c(i)%atcel(1)%is)%z
             else
                call c(i)%rdf(0d0,cmp%xend_used,cmp%sigma,.false.,compare_npts,t,ih)
                cmp%f(:,i) = ih
             end if
             cycle
          end if

          ! the powder diffraction pattern, with the angles at the
          ! reference wavelength
          lerrs = ""
          if (cmp%ispeaks(i)) then
             ! the peaks are already at the reference wavelength
             n = cmp%pk(i)%npeak
             call synthetic_powder(cmp%xinir,cmp%xendr,compare_npts,cmp%sigma,cmp%pk(i)%th2(1:n),&
                cmp%pk(i)%ip(1:n),t,ih)
          elseif (cmp%isreflambda) then
             call c(i)%powder(0,cmp%th2ini_used,cmp%xend_used,cmp%lambda_used,cmp%fpol_used,npts=compare_npts,sigma=cmp%sigma,&
                ishard=.false.,t=t,ih=ih,errmsg=lerrs)
          else
             ! peaks at lambda, then the profile with the angles at
             ! the reference wavelength
             call c(i)%powder(1,xinil,xendl,cmp%lambda_used,cmp%fpol_used,th2p=th2p,ip=ip,errmsg=lerrs)
             if (len(lerrs) == 0) then
                n = size(th2p,1)
                allocate(xaux(n))
                call xrpd_th2_change_lambda(th2p * 180d0 / pi,cmp%lambda_used,xrpd_lambda_def,xaux)
                where (xaux < 0d0) ip = 0d0
                call synthetic_powder(cmp%xinir,cmp%xendr,compare_npts,cmp%sigma,xaux,ip,t,ih)
                deallocate(xaux)
             end if
          end if
          if (len(lerrs) > 0) then
             ! report the first pattern that fails
             !$omp critical (errmsg_)
             if (ierr == 0 .or. i < ierr) then
                ierr = i
                lerrmsg%s = "error calculating pattern " // string(i) // " (" // cmp%label(i)%s // "): " // lerrs
             end if
             !$omp end critical (errmsg_)
             cycle
          end if

          ! normalize the integral of abs(ih)
          tini = ih(1)**2
          tend = ih(compare_npts)**2
          nor = (2d0 * sum(ih(2:compare_npts-1)**2) + tini + tend) * (cmp%xendr - cmp%xinir) / 2d0 /&
             real(compare_npts-1,8)
          if (.not.(nor > 0d0)) then
             ! report the first pattern that fails
             !$omp critical (errmsg_)
             if (ierr == 0 .or. i < ierr) then
                ierr = i
                lerrmsg%s = "no intensity in the 2*theta range in pattern " // string(i) // ": " // cmp%label(i)%s
             end if
             !$omp end critical (errmsg_)
             cycle
          end if
          cmp%f(:,i) = ih / sqrt(nor)
       end do
       !$omp end parallel do
       if (abort_requested) then
          errmsg = compare_cancelmsg
          return
       end if
       if (ierr > 0) then
          errmsg = lerrmsg%s
          return
       end if

       ! the grid
       call move_alloc(t,cmp%t)
       if (cmp%imethod_used == icompare_powder) then
          h = (cmp%xendr - cmp%xinir) / real(compare_npts-1,8)
          do i = 1, compare_npts
             cmp%t(i) = cmp%xinir + real(i-1,8) * h
          end do
       else
          h = cmp%xend_used / real(compare_npts-1,8)
          do i = 1, compare_npts
             cmp%t(i) = real(i-1,8) * h
          end do
       end if

    elseif (cmp%imethod_used == icompare_emd) then
       ! emd: calculate the peaks, with intensities that sum to one
       allocate(cmp%nf(ns),cmp%fx(100,ns),cmp%f(100,ns))

       ! the peaks of the calculated patterns, in parallel
       allocate(epk(ns))
       !$omp parallel do private(lerrs) schedule(dynamic)
       do i = 1, ns
          if (abort_poll()) cycle
          call progress_step()
          if (cmp%ispeaks(i)) cycle
          call c(i)%powder(0,cmp%th2ini_used,cmp%xend_used,cmp%lambda_used,cmp%fpol_used,npts=compare_npts,&
             sigma=cmp%sigma,ishard=.false.,th2p=epk(i)%th2,ip=epk(i)%ip,discardp=compare_emd_discardp,errmsg=lerrs)
          epk(i)%errmsg = lerrs
       end do
       !$omp end parallel do
       if (abort_requested) then
          errmsg = compare_cancelmsg
          return
       end if

       ! the rest, in order
       do i = 1, ns
          if (cmp%ispeaks(i)) then
             ! already in the range and at the reference wavelength
             n = cmp%pk(i)%npeak
             th2p = cmp%pk(i)%th2(1:n)
             ip = cmp%pk(i)%ip(1:n)
          else
             if (len(epk(i)%errmsg) > 0) then
                errmsg = "error calculating pattern " // string(i) // " (" // cmp%label(i)%s // "): " //&
                   epk(i)%errmsg
                return
             end if
             call move_alloc(epk(i)%th2,th2p)
             call move_alloc(epk(i)%ip,ip)
             n = size(ip,1)
             th2p(1:n) = th2p(1:n) * 180d0 / pi
          end if

          ! calculated patterns: angles at the reference wavelength;
          ! drop the reflections that are not observable
          ndis = 0
          if (.not.cmp%ispeaks(i) .and. .not.cmp%isreflambda .and. n > 0) then
             allocate(xaux(n))
             call xrpd_th2_change_lambda(th2p(1:n),cmp%lambda_used,xrpd_lambda_def,xaux)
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
          call compare_check_discard(cmp,i,ndis,n,errmsg)
          if (len_trim(errmsg) > 0) return
          if (n > compare_emd_maxpeaks) then
             errmsg = "too many diffraction peaks for EMD (" // string(n) // ", more than " //&
                string(compare_emd_maxpeaks) // ") in structure " // string(i) //&
                "; use a narrower 2theta range or another method"
             return
          end if

          ! normalize: the EMD compares distributions with the same
          ! total intensity
          nor = sum(ip(1:n))
          if (.not.(nor > 0d0)) then
             errmsg = "no intensity in pattern " // string(i) // ": " // cmp%label(i)%s
             return
          end if
          if (any(ip(1:n) < 0d0)) then
             errmsg = "negative intensities in pattern " // string(i) // ": " // cmp%label(i)%s
             return
          end if
          ip(1:n) = ip(1:n) / nor

          ! write it down
          if (n > size(cmp%fx,1)) then
             call realloc(cmp%fx,2*n,ns)
             call realloc(cmp%f,2*n,ns)
          end if
          cmp%nf(i) = n
          cmp%fx(1:n,i) = th2p(1:n)
          cmp%f(1:n,i) = ip(1:n)
       end do

    elseif (cmp%imethod_used == icompare_amd) then
       ! amd: calculate the vectors
       allocate(cmp%f(compare_amd_imax,ns))
       !$omp parallel do schedule(dynamic)
       do i = 1, ns
          if (abort_poll()) cycle
          call progress_step()
          call c(i)%amd(compare_amd_imax,cmp%f(:,i))
       end do
       !$omp end parallel do
       if (abort_requested) then
          errmsg = compare_cancelmsg
          return
       end if
    end if

  end subroutine compare_descriptors

  !> Calculate the difference between every pair of structures in c
  !> (the same list as in setup and descriptors) in cmp%diff. If
  !> cmp%epsreduce > 0, the structures closer than this value to a
  !> previous structure are marked as repeated in cmp%irepeat and not
  !> compared with the rest. If cmp%seta and cmp%setb are allocated
  !> (one flag per structure), only the pairs with one structure in
  !> seta and the other in setb are compared, the rest of cmp%diff
  !> is zero, and epsreduce is not used. gpwdf with cmp%vcmode other
  !> than xrpd_vcmode_sp: the difference of a pair is the lowest
  !> found by a search (gaussian_compare, with the cmp%vc_* options)
  !> for the cell of one of its two crystals, with the other as it
  !> is; the crystal that is not changed is the one in setb or, with
  !> no sets or if both orientations qualify, the one that comes
  !> first, and the searches run in parallel. If verbose, write the
  !> progress to the output. Returns non-empty errmsg on error, or if
  !> the calculation is cancelled (the GUI, see abort_poll in global);
  !> the molecular methods can only be cancelled between pairs of
  !> molecules.
  module subroutine compare_matrix(cmp,c,errmsg,verbose)
    use global, only: abort_poll, abort_requested, progress_start, progress_step
    use tools_math, only: triangle_convolve, emd, umeyama_vectors
    use tools_io, only: uout, string
    class(struct_comparison), intent(inout) :: cmp
    type(crystal), intent(in) :: c(:)
    character(len=:), allocatable, intent(out) :: errmsg
    logical, intent(in), optional :: verbose

    logical :: verb, doreduce, ok, hassets, toomany
    integer :: i, j, k, ns, ib, nbatch, np, npair, ierr, ndone, nd
    integer :: k0, k1, nb, ia
    integer*8 :: tk0, tk1, tkrate
    logical, allocatable :: ina(:), inb(:)
    integer, allocatable :: ipair(:,:), plist(:,:)
    real*8 :: xnorm2, h, d, d11, d22
    real*8, allocatable :: xnorm(:), tg(:), ip(:)
    character(len=:), allocatable :: lerrs
    type(vstring) :: lerrmsg
    type(xrpd_peaklist), allocatable :: pl(:)

    ! pairs of molecules in each parallel block of a row
    integer, parameter :: molblock = 32
    ! molecules whose Umeyama eigenvectors are calculated between cancel polls
    integer, parameter :: umvblock = 256
    ! at most this many numbers in the cache of Umeyama eigenvectors (1 GB)
    real*8, parameter :: umvmaxmem = 1.25d8

    ! (the Umeyama eigenvectors of one molecule)
    type umeyama_vec
       real*8, allocatable :: u(:,:)
    end type umeyama_vec
    type(umeyama_vec), allocatable :: uvec(:)

    ! initialize
    errmsg = ""
    cmp%nmsg = 0
    ns = cmp%ns
    verb = .false.
    if (present(verbose)) verb = verbose
    if (allocated(cmp%diff)) deallocate(cmp%diff)
    if (allocated(cmp%tdiff)) deallocate(cmp%tdiff)
    if (allocated(cmp%irepeat)) deallocate(cmp%irepeat)
    allocate(cmp%diff(ns,ns),cmp%irepeat(ns))
    cmp%diff = 0d0
    cmp%irepeat = 0
    if (cmp%savetime .and. cmp%imethod_used == icompare_ullmann) then
       allocate(cmp%tdiff(ns,ns))
       cmp%tdiff = 0._4
    end if
    ! the pairs that are compared: all, or one structure of each set
    hassets = allocated(cmp%seta) .or. allocated(cmp%setb)
    allocate(ina(ns),inb(ns))
    ina = .true.
    inb = .true.
    npair = ns * (ns - 1) / 2
    if (hassets) then
       ok = allocated(cmp%seta) .and. allocated(cmp%setb)
       if (ok) ok = (size(cmp%seta,1) == ns .and. size(cmp%setb,1) == ns)
       if (.not.ok) then
          errmsg = "the two sets of structures to compare are not given for all the structures"
          return
       end if
       ina = cmp%seta
       inb = cmp%setb
       npair = 0
       do i = 1, ns
          npair = npair + rowpairs(i)
       end do
       if (npair == 0) then
          errmsg = "no pairs of structures to compare: the two sets have no two different structures"
          return
       end if
    end if
    doreduce = (cmp%epsreduce > 0d0 .and. .not.hassets)
    call progress_start(npair,"pairs")

    if (cmp%imethod_used == icompare_gpwdf .and. cmp%vcmode /= xrpd_vcmode_sp) then
       ! gpwdf, variable cell: one search for each pair, for the cell
       ! of its second crystal that makes its pattern match the
       ! pattern of the first best. The first crystal of a pair is
       ! the one in setb or, with no sets or if both orientations
       ! qualify, the one that comes first in the list. A list of
       ! peaks is always the first of its pairs, and the crystal is
       ! compared with it at the wavelength of the list (pklambda);
       ! two lists are compared as they are.
       ! (the patterns of the crystals in their own cells, at the
       ! wavelength of the comparison; the lists of peaks, back at
       ! their own wavelength, for the search)
       allocate(pl(ns))
       ierr = 0
       lerrmsg%s = ""
       !$omp parallel do private(lerrs) schedule(dynamic)
       do i = 1, ns
          if (abort_poll()) cycle
          if (cmp%ispeaks(i)) then
             pl(i) = cmp%pk(i)
             call pl(i)%change_lambda(xrpd_lambda_def,cmp%pklambda(i))
             cycle
          end if
          call pl(i)%from_crystal(c(i),cmp%th2ini_used,cmp%xend_used,cmp%lambda_used,cmp%fpol_used,&
             .false.,.false.,lerrs)
          if (len_trim(lerrs) > 0) then
             ! report the first pattern that fails
             !$omp critical (errmsg_)
             if (ierr == 0 .or. i < ierr) then
                ierr = i
                lerrmsg%s = "error calculating pattern " // string(i) // " (" // cmp%label(i)%s // "): " // lerrs
             end if
             !$omp end critical (errmsg_)
          end if
       end do
       !$omp end parallel do
       if (abort_requested) then
          errmsg = compare_cancelmsg
          return
       end if
       if (ierr > 0) then
          errmsg = lerrmsg%s
          return
       end if

       ! The pairs are compared in batches, each in parallel: one
       ! batch with all the pairs or, to find the repeated structures,
       ! one for each structure with those after it that are not
       ! repeated.
       nbatch = merge(ns-1,1,doreduce)
       allocate(ipair(2,merge(ns-1,npair,doreduce)))
       do ib = 1, nbatch
          if (compare_cancelled(errmsg,0)) return
          np = 0
          if (doreduce) then
             if (cmp%irepeat(ib) == 0) then
                do j = ib+1, ns
                   if (cmp%irepeat(j) > 0) cycle
                   np = np + 1
                   ipair(:,np) = vcpair(ib,j)
                end do
             end if
             call progress_step(ns-ib-np)
          else
             do i = 1, ns
                do j = i+1, ns
                   if (.not.dopair(i,j)) cycle
                   np = np + 1
                   ipair(:,np) = vcpair(i,j)
                end do
             end do
          end if

          ierr = 0
          ndone = 0
          lerrmsg%s = ""
          !$omp parallel private(i,j,d,lerrs,nd,d11,d22)
          !$omp do schedule(dynamic)
          do k = 1, np
             ! (no more searches after a cancel or an error)
             !$omp atomic read
             nd = ierr
             if (.not.abort_poll() .and. nd == 0) then
                i = ipair(1,k)
                j = ipair(2,k)
                if (cmp%ispeaks(j)) then
                   ! two lists of peaks: no cell to search for
                   call crosscorr_gaussian(cmp%pk(i),cmp%pk(i),cmp%alpha,cmp%sigma,d11,lerrs,.false.)
                   call crosscorr_gaussian(cmp%pk(j),cmp%pk(j),cmp%alpha,cmp%sigma,d22,lerrs,.false.)
                   call crosscorr_gaussian(cmp%pk(i),cmp%pk(j),cmp%alpha,cmp%sigma,d,lerrs,.false.)
                   if (d11 > 0d0 .and. d22 > 0d0) then
                      d = 1d0 - d / sqrt(d11 * d22)
                   else
                      d = 1d0
                   end if
                else
                   call gaussian_compare(c(j),pl(i),cmp%vcmode,d,lerrs,verbose0=.false.,alpha0=cmp%alpha,&
                      lambda0=merge(cmp%pklambda(i),cmp%lambda_used,cmp%ispeaks(i)),fpol0=cmp%fpol_used,&
                      maxfeval0=cmp%vc_maxfeval,besteps0=cmp%vc_besteps,max_elong_def0=cmp%vc_max_elong,&
                      max_ang_def0=cmp%vc_max_ang,sigma0=cmp%sigma,noprogress0=.true.)
                end if
                call progress_step()
                if (len_trim(lerrs) > 0) then
                   ! report the first pair that fails
                   !$omp critical (errmsg_)
                   if (ierr == 0 .or. k < ierr) then
                      !$omp atomic write
                      ierr = k
                      lerrmsg%s = "error comparing structures " // string(i) // " and " // string(j) // ": " // lerrs
                   end if
                   !$omp end critical (errmsg_)
                else
                   cmp%diff(i,j) = max(d,0d0)
                   cmp%diff(j,i) = cmp%diff(i,j)
                   ! (the one that comes later in the list is the repeated one)
                   if (doreduce .and. cmp%diff(i,j) < cmp%epsreduce) cmp%irepeat(max(i,j)) = min(i,j)
                end if
             end if
             !$omp atomic update
             ndone = ndone + 1
          end do
          !$omp end do nowait
          ! Only the main thread sees a cancel request (abort_poll),
          ! and a search is long: it keeps polling while the other
          ! threads finish theirs, instead of waiting for them.
          !$omp master
          do
             !$omp atomic read
             nd = ndone
             if (nd >= np) exit
             if (abort_poll()) cycle
          end do
          !$omp end master
          !$omp end parallel
          if (abort_requested) then
             errmsg = compare_cancelmsg
             return
          end if
          if (len_trim(lerrmsg%s) > 0) then
             errmsg = lerrmsg%s
             return
          end if
       end do

    elseif (cmp%imethod_used == icompare_gpwdf) then
       ! gpwdf: self-correlation
       allocate(xnorm(ns))
       lerrmsg%s = ""
       !$omp parallel do private(lerrs) schedule(dynamic)
       do i = 1, ns
          call crosscorr_gaussian(cmp%pk(i),cmp%pk(i),cmp%alpha,cmp%sigma,xnorm(i),lerrs,.false.)
          if (len_trim(lerrs) > 0) then
             !$omp critical (errmsg_)
             lerrmsg%s = lerrs
             !$omp end critical (errmsg_)
          end if
       end do
       !$omp end parallel do
       if (len_trim(lerrmsg%s) > 0) then
          errmsg = "error calculating Gaussian crosscorrelation"
          return
       end if
       xnorm = sqrt(abs(xnorm))

       ! calculate the overlap between diffraction patterns
       do i = 1, ns
          if (verb .and. mod(i-1,compare_msg_counter) == 0) &
             write (uout,'("  ... comparing pattern ",A," of ",A,".")') string(i), string(ns)
          if (compare_cancelled(errmsg,rowpairs(i))) return
          if (cmp%irepeat(i) > 0) cycle

          lerrmsg%s = ""
          !$omp parallel do private(xnorm2,lerrs) schedule(dynamic)
          do j = i+1, ns
             if (.not.dopair(i,j)) cycle
             if (cmp%irepeat(j) > 0) cycle
             call crosscorr_gaussian(cmp%pk(i),cmp%pk(j),cmp%alpha,cmp%sigma,xnorm2,lerrs,.false.)
             if (allocated(lerrs)) then
                if (len_trim(lerrs) > 0) then
                   !$omp critical (errmsg_)
                   lerrmsg%s = lerrs
                   !$omp end critical (errmsg_)
                end if
             end if
             if (xnorm(i) > 0d0 .and. xnorm(j) > 0d0) then
                cmp%diff(i,j) = max(1d0 - xnorm2 / xnorm(i) / xnorm(j),0d0)
             else
                ! no reflections in the range
                cmp%diff(i,j) = 1d0
             end if
             cmp%diff(j,i) = cmp%diff(i,j)
             if (doreduce .and. cmp%diff(i,j) < cmp%epsreduce) cmp%irepeat(j) = i
          end do
          !$omp end parallel do
          if (len_trim(lerrmsg%s) > 0) then
             errmsg = "error calculating Gaussian crosscorrelation"
             return
          end if
       end do

    elseif (cmp%imethod_used == icompare_powder .or. cmp%imethod_used == icompare_rdf) then
       ! powder and rdf: self-correlation
       if (cmp%imethod_used == icompare_powder) then
          h = (cmp%xendr - cmp%xinir) / real(compare_npts-1,8)
       else
          ! the RDF grid goes from 0 to xend
          h = cmp%xend_used / real(compare_npts-1,8)
       end if
       if (compare_triangle_alpha / h >= real(compare_npts,8)) then
          errmsg = "the range of the comparison must be wider than " //&
             string(compare_triangle_alpha,'f',decimal=1)
          return
       end if

       ! the cross-correlation with triangle weight is the dot
       ! product with the pattern convolved with the triangle
       allocate(xnorm(ns),tg(compare_npts))
       xnorm = 0d0
       !$omp parallel do firstprivate(tg) schedule(dynamic)
       do i = 1, ns
          if (cmp%singleatom(i) < 0) then
             call triangle_convolve(h,cmp%f(:,i),compare_triangle_alpha,tg)
             xnorm(i) = dot_product(cmp%f(:,i),tg)
          end if
       end do
       !$omp end parallel do
       do i = 1, ns
          if (cmp%singleatom(i) < 0 .and. .not.(xnorm(i) > 0d0)) then
             errmsg = "the pattern is zero in the comparison range for structure " //&
                string(i) // ": " // cmp%label(i)%s
             return
          end if
       end do
       xnorm = sqrt(abs(xnorm))

       ! calculate the overlap between the patterns
       do i = 1, ns
          if (verb .and. mod(i-1,compare_msg_counter) == 0) &
             write (uout,'("  ... comparing pattern ",A," of ",A,".")') string(i), string(ns)
          if (compare_cancelled(errmsg,rowpairs(i))) return
          ! (nothing to compare this structure with: no convolution)
          if (cmp%irepeat(i) > 0 .or. rowpairs(i) == 0) cycle
          if (cmp%singleatom(i) < 0) call triangle_convolve(h,cmp%f(:,i),compare_triangle_alpha,tg)
          !$omp parallel do schedule(dynamic)
          do j = i+1, ns
             if (.not.dopair(i,j)) cycle
             if (cmp%irepeat(j) > 0) cycle
             if (cmp%singleatom(i) >= 0 .and. cmp%singleatom(j) >= 0) then
                if (cmp%singleatom(i) == cmp%singleatom(j)) then
                   cmp%diff(i,j) = 0d0
                else
                   cmp%diff(i,j) = 1d0
                end if
             else if (cmp%singleatom(i) >= 0 .or. cmp%singleatom(j) >= 0) then
                cmp%diff(i,j) = 1d0
             else
                cmp%diff(i,j) = max(1d0 - dot_product(tg,cmp%f(:,j)) / xnorm(i) / xnorm(j),0d0)
             end if
             cmp%diff(j,i) = cmp%diff(i,j)
             if (doreduce .and. cmp%diff(i,j) < cmp%epsreduce) cmp%irepeat(j) = i
          end do
          !$omp end parallel do
       end do

    elseif (cmp%imethod_used == icompare_emd) then
       ! emd: the distance between the diffraction patterns
       do i = 1, ns
          if (compare_cancelled(errmsg,rowpairs(i))) return
          if (cmp%irepeat(i) > 0) cycle
          do j = i+1, ns
             if (.not.dopair(i,j)) cycle
             if (cmp%irepeat(j) > 0) cycle
             cmp%diff(i,j) = emd(1,cmp%nf(i),cmp%fx(1:cmp%nf(i),i),cmp%f(1:cmp%nf(i),i),&
                cmp%nf(j),cmp%fx(1:cmp%nf(j),j),cmp%f(1:cmp%nf(j),j),1)
             if (cmp%diff(i,j) < 0d0) then
                select case (nint(cmp%diff(i,j)))
                case (-1)
                   errmsg = "too many diffraction peaks for EMD (more than " // string(compare_emd_maxpeaks) // ") in structure " //&
                      string(merge(i,j,cmp%nf(i) > cmp%nf(j))) // "; use a narrower 2theta range or another method"
                case (-2)
                   errmsg = "out of memory in EMD, structures " // string(i) // " and " // string(j)
                case (-4)
                   errmsg = "the EMD algorithm did not converge for structures " // string(i) // " and " //&
                      string(j) // "; use a narrower 2theta range or another method"
                case default
                   errmsg = "the EMD algorithm failed for structures " // string(i) // " and " // string(j)
                end select
                return
             end if
             cmp%diff(j,i) = cmp%diff(i,j)
             if (doreduce .and. cmp%diff(i,j) < cmp%epsreduce) cmp%irepeat(j) = i
          end do
       end do

    elseif (cmp%imethod_used == icompare_amd) then
       ! amd: the norm of the difference between the vectors
       allocate(ip(compare_amd_imax))
       do i = 1, ns
          if (compare_cancelled(errmsg,rowpairs(i))) return
          if (cmp%irepeat(i) > 0) cycle
          do j = i+1, ns
             if (.not.dopair(i,j)) cycle
             if (cmp%irepeat(j) > 0) cycle
             ip = abs(cmp%f(:,i)-cmp%f(:,j))
             if (cmp%amd_norm == 0) then
                cmp%diff(i,j) = maxval(ip)
             elseif (cmp%amd_norm == 1) then
                cmp%diff(i,j) = sum(ip)
             else
                cmp%diff(i,j) = norm2(ip)
             end if
             cmp%diff(j,i) = cmp%diff(i,j)
             if (doreduce .and. cmp%diff(i,j) < cmp%epsreduce) cmp%irepeat(j) = i
          end do
       end do

    else
       ! molecules (sorted, umeyama, ullmann): the rms of the atomic
       ! positions. Setup has made sure that the atom counts are the
       ! same.
       ! (the pairs that are calculated go into a list that is run
       ! in blocks, in parallel; a cancel is seen between blocks,
       ! because a pair can take long. All the pairs at once, or one
       ! row at a time with reduce: in row i, irepeat(j) changes only
       ! in pair (i,j).)
       ! (Umeyama: the eigenvectors of each molecule, once)
       ! (only the molecules that are compared, and only if they fit in
       ! umvmaxmem; otherwise each pair calculates its own)
       nd = 0
       do k = 1, ns
          if (ina(k) .or. inb(k)) nd = nd + 1
       end do
       if (cmp%imethod_used == icompare_umeyama .and. nd > 0) then
          if (real(nd,8) * real(c(1)%ncel,8)**2 <= umvmaxmem) allocate(uvec(ns))
       end if
       if (allocated(uvec)) then
          ! (its own progress count, then the pairs again)
          call progress_start(nd,"molecules")
          do k0 = 1, ns, umvblock
             if (compare_cancelled(errmsg,0)) return
             !$omp parallel do schedule(dynamic)
             do k = k0, min(k0 + umvblock - 1,ns)
                if (.not.ina(k) .and. .not.inb(k)) cycle
                call c(k)%distmatrix(uvec(k)%u,conn=.true.)
                call umeyama_vectors(c(k)%ncel,uvec(k)%u)
                call progress_step()
             end do
             !$omp end parallel do
          end do
          call progress_start(npair,"pairs")
       end if

       ! (with reduce, the pairs of one row)
       allocate(plist(2,max(merge(ns,npair,doreduce),1)))
       nb = 0
       do i = 1, ns
          if (cmp%irepeat(i) > 0) then
             call progress_step(rowpairs(i))
          else
             ! (the repeated structures are not calculated)
             k0 = nb
             do j = i+1, ns
                if (.not.dopair(i,j) .or. cmp%irepeat(j) > 0) cycle
                nb = nb + 1
                plist(:,nb) = (/i,j/)
             end do
             call progress_step(rowpairs(i) - (nb - k0))
          end if
          if (.not.doreduce .and. i < ns) cycle

          k0 = 1
          do while (k0 <= nb)
             k1 = min(k0 + molblock - 1,nb)
             if (compare_cancelled(errmsg,k1-k0+1)) return
             ndone = 0
             ierr = 0
             !$omp parallel private(ia,j,nd,tk0,tk1,tkrate,toomany)
             !$omp do schedule(dynamic)
             do k = k0, k1
                ia = plist(1,k)
                j = plist(2,k)
                call system_clock(tk0,tkrate)
                if (allocated(uvec)) then
                   call compare_molecule_pair(c(ia),c(j),cmp%imethod_used,cmp%diff(ia,j),&
                      ug=uvec(ia)%u,uh=uvec(j)%u,toomany=toomany)
                else
                   call compare_molecule_pair(c(ia),c(j),cmp%imethod_used,cmp%diff(ia,j),toomany=toomany)
                end if
                if (toomany) then
                   ! report the first pair that fails
                   !$omp critical (errmsg_)
                   if (ierr == 0 .or. k < ierr) ierr = k
                   !$omp end critical (errmsg_)
                end if
                cmp%diff(j,ia) = cmp%diff(ia,j)
                if (allocated(cmp%tdiff)) then
                   call system_clock(tk1)
                   cmp%tdiff(ia,j) = real(real(tk1 - tk0,8) / real(max(tkrate,1_8),8),4)
                   cmp%tdiff(j,ia) = cmp%tdiff(ia,j)
                end if
                if (doreduce .and. cmp%diff(ia,j) < cmp%epsreduce) cmp%irepeat(j) = ia
                !$omp atomic update
                ndone = ndone + 1
             end do
             !$omp end do nowait
             ! (graph matching can be long and stops on a cancel: the
             ! main thread, the only one that sees it, keeps polling
             ! while the others finish their pairs)
             !$omp master
             do
                !$omp atomic read
                nd = ndone
                if (nd >= k1 - k0 + 1) exit
                if (abort_poll()) cycle
             end do
             !$omp end master
             !$omp end parallel
             if (abort_requested) then
                errmsg = compare_cancelmsg
                return
             end if
             if (ierr > 0) then
                errmsg = "too many equivalent atomic sequences (more than " // string(compare_ullmann_maxlist) //&
                   ") in the Ullmann matching of structures " // string(plist(1,ierr)) // " and " //&
                   string(plist(2,ierr)) // ": use the UMEYAMA method"
                return
             end if
             k0 = k1 + 1
          end do
          nb = 0
          ! (the later rows do not use molecule i)
          if (allocated(uvec)) then
             if (allocated(uvec(i)%u)) deallocate(uvec(i)%u)
          end if
       end do
    end if

  contains
    !> Whether structures i0 and j0 are compared: all the pairs, or
    !> those with one structure in each set.
    function dopair(i0,j0)
      integer, intent(in) :: i0, j0
      logical :: dopair

      dopair = (ina(i0) .and. inb(j0)) .or. (ina(j0) .and. inb(i0))

    end function dopair

    !> Variable cell: the pair of structures i0 and j0 with the
    !> reference first and the crystal whose cell is searched for
    !> second. A list of peaks is the reference; of two crystals, the
    !> one in setb or, if both orientations qualify, i0.
    function vcpair(i0,j0) result(pair)
      integer, intent(in) :: i0, j0
      integer :: pair(2)

      if (cmp%ispeaks(i0)) then
         pair = (/i0,j0/)
      elseif (cmp%ispeaks(j0)) then
         pair = (/j0,i0/)
      elseif (ina(j0) .and. inb(i0)) then
         pair = (/i0,j0/)
      else
         pair = (/j0,i0/)
      end if

    end function vcpair

    !> Number of pairs of structure i0 with the structures after it
    !> that are compared.
    function rowpairs(i0) result(n)
      integer, intent(in) :: i0
      integer :: n

      integer :: j0

      n = ns - i0
      if (.not.hassets) return
      n = 0
      do j0 = i0+1, ns
         if (dopair(i0,j0)) n = n + 1
      end do

    end function rowpairs

  end subroutine compare_matrix

  !> Return the function that represents structure i in the
  !> comparison, for plotting, after the descriptors stage: a curve
  !> (x,y), a list of sticks at the peaks (xs,ys), or both; the
  !> arrays of what the method does not have, or cannot give for this
  !> structure, come back with zero size. gpwdf: the peaks broadened
  !> with the Gaussian of the comparison (not if its width is zero),
  !> and the peaks as sticks that reach the top of an isolated peak
  !> (one stick for the reflections at the same angle); the points
  !> of the curve are not equally spaced if the peaks are narrow.
  !> powder and rdf: the profile. The square of these three
  !> curves integrates to one (the patterns, against the angle at the
  !> reference wavelength). emd: the peaks, with intensities that sum
  !> to one (one stick for the reflections at the same angle). amd:
  !> the vector, with x the number of the neighbor.
  !> Units: the diffraction angles are 2*theta in degrees at the
  !> wavelength of the comparison (lambda_used); the distances are in
  !> bohr.
  module subroutine compare_curve(cmp,i,x,y,xs,ys)
    use tools, only: mergesort
    use param, only: pi
    class(struct_comparison), intent(in) :: cmp
    integer, intent(in) :: i
    real*8, allocatable, intent(inout) :: x(:), y(:)
    real*8, allocatable, intent(inout) :: xs(:), ys(:)

    integer :: k, l, m, n, nx, klo
    real*8 :: h, nor, d, cut, s2
    integer, allocatable :: io(:)
    real*8, allocatable :: xa(:)

    ! a Gaussian is taken as zero beyond this many times its width
    real*8, parameter :: peakcut = 7d0
    ! reflections closer than this fraction of the width are one peak
    real*8, parameter :: peakmerge = 0.1d0
    ! the points added to the curve on each peak that is narrow for
    ! the step between points, in units of the width
    real*8, parameter :: peakoff(13) = (/-4d0,-3d0,-2d0,-1.5d0,-1d0,-0.5d0,0d0,&
       0.5d0,1d0,1.5d0,2d0,3d0,4d0/)

    ! nothing to plot, unless said otherwise
    if (allocated(x)) deallocate(x)
    if (allocated(y)) deallocate(y)
    if (allocated(xs)) deallocate(xs)
    if (allocated(ys)) deallocate(ys)
    allocate(x(0),y(0),xs(0),ys(0))
    if (i < 1 .or. i > cmp%ns) return

    if (cmp%imethod_used == icompare_gpwdf) then
       if (.not.allocated(cmp%pk)) return
       n = cmp%pk(i)%npeak
       if (n == 0) return

       ! the peaks, at the reference wavelength: the reflections too
       ! close to tell them apart with this width are one peak
       xs = cmp%pk(i)%th2(1:n)
       ys = cmp%pk(i)%ip(1:n)
       call merge_sticks(peakmerge * cmp%sigma)
       n = size(xs,1)

       if (cmp%sigma > 0d0) then
          ! the points of the profile: the range of the comparison
          ! and, if the peaks are narrow for its step, some more on
          ! each peak, so all of them are drawn with their height
          h = (cmp%xendr - cmp%xinir) / real(compare_npts-1,8)
          nx = compare_npts
          if (cmp%sigma < 3d0 * h) nx = nx + size(peakoff,1) * n
          allocate(xa(nx))
          do k = 1, compare_npts
             xa(k) = cmp%xinir + real(k-1,8) * h
          end do
          nx = compare_npts
          if (cmp%sigma < 3d0 * h) then
             do k = 1, n
                do l = 1, size(peakoff,1)
                   d = xs(k) + peakoff(l) * cmp%sigma
                   if (d > cmp%xinir .and. d < cmp%xendr) then
                      nx = nx + 1
                      xa(nx) = d
                   end if
                end do
             end do
          end if
          allocate(io(nx))
          do k = 1, nx
             io(k) = k
          end do
          call mergesort(xa,io,1,nx)
          x = xa(io(1:nx))
          deallocate(xa,io,y)

          ! the profile: at each point, the peaks that are near it
          allocate(y(nx))
          s2 = cmp%sigma * cmp%sigma
          cut = peakcut * cmp%sigma
          klo = 1
          do m = 1, nx
             do while (klo < n)
                if (xs(klo) >= x(m) - cut) exit
                klo = klo + 1
             end do
             y(m) = 0d0
             do k = klo, n
                d = xs(k) - x(m)
                if (d > cut) exit
                y(m) = y(m) + ys(k) * exp(-d * d / (2d0 * s2))
             end do
          end do

          ! normalize the profile and the sticks with it: the integral
          ! of the square of the profile from the overlap between peaks
          nor = 0d0
          do k = 1, n
             nor = nor + ys(k) * ys(k)
             do l = k+1, n
                d = xs(l) - xs(k)
                if (d > 2d0 * cut) exit
                nor = nor + 2d0 * ys(k) * ys(l) * exp(-d * d / (4d0 * s2))
             end do
          end do
          nor = nor * cmp%sigma * sqrt(pi)
          if (nor > 0d0) then
             y = y / sqrt(nor)
             ys = ys / sqrt(nor)
          end if
          call to_lambda(x)
       end if
       call to_lambda(xs)

    elseif (cmp%imethod_used == icompare_powder .or. cmp%imethod_used == icompare_rdf) then
       if (.not.allocated(cmp%t) .or. .not.allocated(cmp%f)) return
       if (cmp%imethod_used == icompare_rdf) then
          ! a single atom has no rdf
          if (cmp%singleatom(i) >= 0) return
       end if
       n = size(cmp%t,1)
       x = cmp%t
       y = cmp%f(:,i)
       if (cmp%imethod_used == icompare_powder) then
          ! (already normalized)
          call to_lambda(x)
       elseif (n > 1) then
          nor = sqnorm(y,x(2) - x(1))
          if (nor > 0d0) y = y / sqrt(nor)
       end if

    elseif (cmp%imethod_used == icompare_emd) then
       if (.not.allocated(cmp%nf)) return
       n = cmp%nf(i)
       xs = cmp%fx(1:n,i)
       ys = cmp%f(1:n,i)
       call merge_sticks(0d0)
       call to_lambda(xs)

    elseif (cmp%imethod_used == icompare_amd) then
       if (.not.allocated(cmp%f)) return
       n = size(cmp%f,1)
       x = (/(real(k,8),k=1,n)/)
       y = cmp%f(:,i)
    end if

  contains
    !> Put the sticks (xs,ys) in order of angle and make one of those
    !> that are within tol of each other, or at the same angle (the
    !> equivalent reflections): the sum of their intensities, at
    !> their average angle.
    subroutine merge_sticks(tol)
      real*8, intent(in) :: tol

      integer :: k, l, m, n
      real*8 :: tot
      integer, allocatable :: io(:)
      real*8, allocatable :: xm(:), ym(:)

      real*8, parameter :: tolmin = 1d-8 ! the same angle (degrees)

      n = size(xs,1)
      if (n == 0) return
      allocate(io(n),xm(n),ym(n))
      do k = 1, n
         io(k) = k
      end do
      call mergesort(xs,io,1,n)
      m = 0
      k = 1
      do while (k <= n)
         l = k
         do while (l < n)
            if (xs(io(l+1)) - xs(io(k)) > max(tol,tolmin)) exit
            l = l + 1
         end do
         m = m + 1
         tot = sum(ys(io(k:l)))
         xm(m) = xs(io(k))
         if (tot > 0d0) xm(m) = sum(xs(io(k:l)) * ys(io(k:l))) / tot
         ym(m) = tot
         k = l + 1
      end do
      xs = xm(1:m)
      ys = ym(1:m)

    end subroutine merge_sticks

    !> Integral of y**2 on a grid with step h (trapezoidal rule).
    function sqnorm(y,h) result(nor)
      real*8, intent(in) :: y(:), h
      real*8 :: nor

      integer :: n

      n = size(y,1)
      nor = (2d0 * sum(y(2:n-1)**2) + y(1)**2 + y(n)**2) * h / 2d0

    end function sqnorm

    !> Change the angles in th2 from the reference wavelength to the
    !> wavelength of the comparison.
    subroutine to_lambda(th2)
      real*8, intent(inout) :: th2(:)

      real*8, allocatable :: aux(:)

      if (cmp%isreflambda) return
      allocate(aux(size(th2,1)))
      call xrpd_th2_change_lambda(th2,xrpd_lambda_def,cmp%lambda_used,aux)
      ! (a reflection at the very end of the range)
      where (aux < 0d0) aux = 180d0
      th2 = aux

    end subroutine to_lambda

  end subroutine compare_curve

  !> Compare molecules c1 and c2, which must have the same number of
  !> atoms of each element. Find the atomic sequence of c2 that
  !> matches c1 with method imethod: the same sequence
  !> (icompare_sorted, and any other value), Umeyama's graph matching
  !> (icompare_umeyama) or Ullmann's graph matching (icompare_ullmann,
  !> in which case a sequence with low rms is chosen). Then,
  !> find the translation and rotation that bring the two molecules
  !> into closest agreement and return the root mean square of the
  !> atomic positions in rms (bohr). If perm is present, return the
  !> atomic sequence: atom i of c1 corresponds to atom perm(i) of
  !> c2. If mrot is present, return the rotation matrix (see
  !> rmsd_walker). If xfit1 or xfit2 are present, return the
  !> positions of the atoms of one molecule after it is moved onto
  !> the other with that translation and rotation (Cartesian, bohr,
  !> in the frame of the molecule it is moved onto: with its molx0):
  !> xfit1(:,i) is atom i of c1 moved onto c2, and xfit2(:,i) is atom
  !> i of c2 moved onto c1. If the two molecules have different
  !> number of atoms or Ullmann's method finds no matching sequence,
  !> rms is huge, perm is zero, mrot is the identity, and xfit1 and
  !> xfit2 have no atoms. The same happens if the atoms paired by
  !> Umeyama's method or in the same order are not of the same element,
  !> and if Ullmann's method finds more than compare_ullmann_maxlist
  !> sequences (toomany, if present, is true then).
  !> ug and uh: the Umeyama eigenvectors of the two molecules, if they
  !> were calculated before (distmatrix with conn, then umeyama_vectors).
  module subroutine compare_molecule_pair(c1,c2,imethod,rms,perm,mrot,xfit1,xfit2,ug,uh,toomany)
    use tools_math, only: rmsd_walker, umeyama_graph_matching, umeyama_match
    use param, only: eye
    type(crystal), intent(in) :: c1, c2
    integer, intent(in) :: imethod
    real*8, intent(out) :: rms
    integer, allocatable, intent(inout), optional :: perm(:)
    real*8, intent(out), optional :: mrot(3,3)
    real*8, allocatable, intent(inout), optional :: xfit1(:,:), xfit2(:,:)
    real*8, intent(in), optional :: ug(:,:), uh(:,:)
    logical, intent(out), optional :: toomany

    integer :: k, n
    logical :: usevec
    real*8 :: rms2, q(3,3), xcm1(3), xcm2(3)
    integer, allocatable :: isperm(:)
    integer, allocatable :: iz1(:), iz2(:)
    real*8, allocatable :: x1(:,:), x2(:,:), ddg(:,:), ddh(:,:)

    ! initialize
    n = c1%ncel
    rms = huge(1d0)
    if (present(toomany)) toomany = .false.
    if (present(mrot)) mrot = eye
    if (present(perm)) then
       if (allocated(perm)) deallocate(perm)
       allocate(perm(n))
       perm = 0
    end if
    if (present(xfit1)) then
       if (allocated(xfit1)) deallocate(xfit1)
       allocate(xfit1(3,0))
    end if
    if (present(xfit2)) then
       if (allocated(xfit2)) deallocate(xfit2)
       allocate(xfit2(3,0))
    end if
    if (c2%ncel /= n) return

    ! the atomic coordinates of the first molecule
    allocate(isperm(n),x1(3,n),x2(3,n),iz1(n),iz2(n))
    do k = 1, n
       x1(:,k) = c1%atcel(k)%r + c1%molx0
       iz1(k) = c1%spc(c1%atcel(k)%is)%z
       iz2(k) = c2%spc(c2%atcel(k)%is)%z
    end do

    if (imethod == icompare_umeyama) then
       ! (pairing atoms of the same element if possible)
       usevec = present(ug) .and. present(uh)
       if (usevec) usevec = (size(ug,1) == n .and. size(uh,1) == n)
       if (usevec) then
          call umeyama_match(n,ug,uh,isperm,iz1,iz2)
       else
          call c1%distmatrix(ddg,conn=.true.)
          call c2%distmatrix(ddh,conn=.true.)
          call umeyama_graph_matching(n,ddg,ddh,isperm,iz1,iz2)
       end if
       do k = 1, n
          x2(:,k) = c2%atcel(isperm(k))%r + c2%molx0
       end do
       rms = rmsd_walker(x1,x2,mrot)

    elseif (imethod == icompare_ullmann) then
       ! the sequence compatible with the bonds with the lowest rms
       call compare_molecule_ullmann(c1,c2,isperm,rms,toomany=toomany)
       if (present(mrot) .and. all(isperm > 0)) then
          do k = 1, n
             x2(:,k) = c2%atcel(isperm(k))%r + c2%molx0
          end do
          rms2 = rmsd_walker(x1,x2,mrot)
       end if

    else
       do k = 1, n
          isperm(k) = k
          x2(:,k) = c2%atcel(k)%r + c2%molx0
       end do
       rms = rmsd_walker(x1,x2,mrot)
    end if

    ! the atoms paired must be of the same element (no match
    ! otherwise): the same order does not check it, and Umeyama's
    ! method pairs different elements only if the molecules have
    ! different atoms
    if (all(isperm > 0)) then
       do k = 1, n
          if (iz1(k) /= iz2(isperm(k))) then
             rms = huge(1d0)
             isperm = 0
             if (present(mrot)) mrot = eye
             exit
          end if
       end do
    end if
    if (present(perm)) perm = isperm

    ! each molecule moved onto the other: the rotation takes the first
    ! one, about its center, onto the second (rmsd_walker)
    if ((present(xfit1) .or. present(xfit2)) .and. n > 0 .and. all(isperm > 0)) then
       do k = 1, n
          x2(:,k) = c2%atcel(isperm(k))%r + c2%molx0
       end do
       rms2 = rmsd_walker(x1,x2,q)
       xcm1 = sum(x1,2) / real(n,8)
       xcm2 = sum(x2,2) / real(n,8)
       if (present(xfit1)) then
          deallocate(xfit1)
          allocate(xfit1(3,n))
          do k = 1, n
             xfit1(:,k) = matmul(q,x1(:,k) - xcm1) + xcm2
          end do
       end if
       if (present(xfit2)) then
          deallocate(xfit2)
          allocate(xfit2(3,n))
          do k = 1, n
             xfit2(:,isperm(k)) = matmul(transpose(q),x2(:,k) - xcm2) + xcm1
          end do
       end if
    end if

  end subroutine compare_molecule_pair

  !> Find how crystal c2 lies on crystal c1 (the reference): the
  !> correspondence between their lattices, the shift of the origin
  !> and the pairing of their atoms for which the atoms of c2, taken
  !> into the lattice of c1, are closest to the atoms of c1.
  !>
  !> The two crystals are compared in primitive cells of their
  !> lattices (centering vectors of the crystals), which must have the
  !> same atoms (number and elements), without the hydrogens if noh.
  !> The bases of the lattice of c2 whose vectors have the lengths of
  !> a reduced basis of c1 within the relative tolerance ltol, with
  !> the same angles between them within atol (degrees), are found.
  !> Each of them takes the lattice of c2 onto that of c1, with some
  !> strain if the two cells are not the same.
  !>
  !> If one primitive cell has a whole number of times the atoms of
  !> the other (up to crystal_match_maxsuper times: one crystal is a
  !> distorted supercell of the other, or has a centering that is not
  !> known), the crystal with fewer atoms is compared in the cells of
  !> that many of its primitive cells (supercells) that have the shape
  !> of the cell of the other: the bases looked for are those of the
  !> sublattices of that index of its lattice, and a sublattice is
  !> what the map takes onto the lattice of the other crystal. The
  !> match is then between the atoms of a primitive cell of the larger
  !> crystal and those of the supercell.
  !>
  !> For each correspondence between the lattices, the shift
  !> that puts an atom of the least abundant element of c2 on each of
  !> the atoms of that element of c1 is tried: the atoms of the same
  !> element are paired (the nearest ones, or the assignment with the
  !> least sum of squared distances if two atoms have the same nearest
  !> one), the shift becomes the one with the least rms for that
  !> pairing, and the match is good if no pair is farther than stol
  !> times the cubic root of the volume per atom of c1. The distances
  !> are those in the lattice of c1 (bohr). The match with the lowest
  !> rms is returned. A match that takes c2 to its mirror image is
  !> looked for only if the others give no rms under
  !> crystal_match_exact, and it is the result only if its rms is
  !> clearly lower (crystal_match_mirror).
  !>
  !> If a match is found, ok is true and the routine returns: rms and
  !> dmax, the root mean square and the largest of the distances
  !> between paired atoms (bohr); fmat and tvec, the map that takes
  !> the Cartesian coordinates of c2 (x2, bohr, as c2%atcel(:)%r) to
  !> those of c1, x1 = fmat x2 + tvec, and its lattice onto the lattice
  !> of c1; and mirror, whether that map has a reflection. If perm is
  !> present, perm(i) is the atom of the cell of c2 that is paired
  !> with atom i of the cell of c1 (0 for a hydrogen that was left
  !> out); lvec(:,i), if present, is the lattice vector of its image
  !> that the map takes next to that atom (in the cell of c2: the
  !> image is at c2%atcel(perm(i))%x + lvec(:,i)); and dist(i), if
  !> present, is the distance between the two (bohr). With a supercell
  !> of c1, the atoms of its cell are a part of those matched: the
  !> rms and dmax are those of all of them. nsuper, if present, is
  !> zero if the two primitive cells have the same atoms, the number
  !> of primitive cells of c2 in its supercell (positive), or minus the
  !> number of those of c1 in its supercell. If no match is found (or
  !> the search is cancelled, see abort_poll in global), ok is false,
  !> the map is the identity, and errmsg, if present, has the reason.
  module subroutine compare_crystal_pair(c1,c2,ok,rms,dmax,fmat,tvec,mirror,perm,lvec,dist,errmsg,noh,&
     ltol,atol,stol,nsuper)
    use global, only: abort_poll
    use tools, only: mergesort, delaunay_reduction
    use tools_math, only: matinv, det3, munkres, idet3
    use param, only: eye, pi
    type(crystal), intent(in) :: c1, c2
    logical, intent(out) :: ok
    real*8, intent(out) :: rms, dmax
    real*8, intent(out) :: fmat(3,3), tvec(3)
    logical, intent(out) :: mirror
    integer, allocatable, intent(inout), optional :: perm(:)
    integer, allocatable, intent(inout), optional :: lvec(:,:)
    real*8, allocatable, intent(inout), optional :: dist(:)
    character(len=:), allocatable, intent(out), optional :: errmsg
    logical, intent(in), optional :: noh
    real*8, intent(in), optional :: ltol, atol, stol
    integer, intent(out), optional :: nsuper

    logical :: noh_, cancelled, okc, f(3), rep1, rep2
    integer :: jbest, iq, m, nsup, npass
    real*8 :: finv(3,3), y(3), dbest
    real*8 :: ltol_, atol_, stol_
    integer :: i, j, k, n, n1, n2, i1, i2, i3, ia, ib, ic, ipass, ncand, nlv, nblk, irare, nmax(3)
    integer :: idet, nm(3,3), ibest(2)
    real*8 :: b1(3,3), b2(3,3), dv1(3,7), dv2(3,7), bt(3,3), bs(3,3), bsi(3,3), lt(3), angt(3)
    real*8 :: bref(3,3), brefi(3,3), dvr(3,7), dvh(7), tc(3,crystal_match_maxsuper)
    real*8 :: stola, stol2, rin2, rmax, v(3), va(3), vb(3), vc(3), vlen, la, lb, lc, ang, sc
    real*8 :: xn(3,3), tau(3), rmsc, dmaxc, brms(2), bdmax(2), btau(3,2)
    integer, allocatable :: iz1(:), iz2(:), imap1(:), imap2(:), blk(:,:), izb(:)
    integer, allocatable :: lv(:,:), cmat(:,:,:), iord(:), near(:), bnear(:,:), iaux3(:,:,:)
    logical, allocatable :: lvf(:,:), cimp(:), laux1(:), used(:)
    real*8, allocatable :: u1(:,:), u2(:,:), ur(:,:), w(:,:), cscore(:), raux1(:)
    character(len=:), allocatable :: msg

    ! no match until one is found
    ok = .false.
    rms = huge(1d0)
    dmax = huge(1d0)
    fmat = eye
    tvec = 0d0
    mirror = .false.
    if (present(perm)) then
       if (allocated(perm)) deallocate(perm)
       allocate(perm(c1%ncel))
       perm = 0
    end if
    if (present(lvec)) then
       if (allocated(lvec)) deallocate(lvec)
       allocate(lvec(3,c1%ncel))
       lvec = 0
    end if
    if (present(dist)) then
       if (allocated(dist)) deallocate(dist)
       allocate(dist(c1%ncel))
       dist = 0d0
    end if
    if (present(errmsg)) errmsg = ""
    if (present(nsuper)) nsuper = 0

    ! the options
    noh_ = .false.
    if (present(noh)) noh_ = noh
    ltol_ = crystal_match_ltol_def
    if (present(ltol)) ltol_ = ltol
    atol_ = crystal_match_atol_def
    if (present(atol)) atol_ = atol
    stol_ = crystal_match_stol_def
    if (present(stol)) stol_ = stol

    if (c1%ismolecule .or. c2%ismolecule) then
       call nomatch("the two structures must be crystals")
       return
    end if

    ! the atoms in a primitive cell of each crystal, sorted by element,
    ! in a reduced basis of its lattice
    call crystal_match_atoms(c1,noh_,b1,dv1,n1,u1,iz1,imap1,msg)
    if (len(msg) == 0) call crystal_match_atoms(c2,noh_,b2,dv2,n2,u2,iz2,imap2,msg)
    if (len(msg) > 0) then
       call nomatch(msg)
       return
    end if
    if (n1 == 0 .or. n2 == 0) then
       call nomatch("a crystal has no atoms to compare")
       return
    end if

    ! the same atoms in both, or in a whole number (nsup) of cells of the
    ! crystal that has fewer: c1 (rep1) or c2 (rep2) is repeated
    rep1 = (n1 < n2)
    rep2 = (n2 < n1)
    n = max(n1,n2)
    nsup = n / min(n1,n2)
    if (nsup * min(n1,n2) /= n .or. nsup > crystal_match_maxsuper) then
       call nomatch("the cells of the two crystals have different numbers of atoms")
       return
    end if
    allocate(izb(n))
    if (rep1) then
       izb = iz2(1:n)
    else
       izb = iz1(1:n)
    end if
    do k = 1, n
       j = (k - 1) / nsup + 1
       if (rep1) then
          okc = (iz1(j) == izb(k))
       else
          okc = (iz2(j) == izb(k))
       end if
       if (.not.okc) then
          call nomatch("the two crystals have different composition")
          return
       end if
    end do

    ! the blocks of atoms of the same element, and the smallest one
    allocate(blk(2,n))
    nblk = 0
    do k = 1, n
       if (k > 1) then
          if (izb(k) == izb(k-1)) then
             blk(2,nblk) = k
             cycle
          end if
       end if
       nblk = nblk + 1
       blk(:,nblk) = k
    end do
    irare = minloc(blk(2,1:nblk) - blk(1,1:nblk),1)

    ! the basis whose shape is looked for (bt: that of the crystal with
    ! more atoms, c1 unless it is the one repeated) among the vectors
    ! of the lattice of the other crystal (basis bs); and the tolerance
    ! for the atoms
    if (rep1) then
       bt = b2
       bs = b1
    else
       bt = b1
       bs = b2
    end if
    bsi = bs
    call matinv(bsi,3)
    do i = 1, 3
       lt(i) = norm2(bt(:,i))
    end do
    angt(1) = angle(bt(:,2),bt(:,3))
    angt(2) = angle(bt(:,1),bt(:,3))
    angt(3) = angle(bt(:,1),bt(:,2))
    stola = stol_ * (abs(det3(b1)) / real(n1,8))**(1d0/3d0)
    stol2 = stola * stola

    ! the lattice in which the atoms are matched (basis bref, with its
    ! Delaunay vectors) and the atoms of c1 in it (ur): the lattice of
    ! c1, or a sublattice of it for each of its supercells (set_candidate)
    allocate(ur(3,n),w(3,n))
    if (.not.rep1) then
       bref = b1
       dvr = dv1
       call set_frame()
       ur = u1(:,1:n)
    else
       w = u2(:,1:n)
    end if

    ! the lattice vectors (basis bs) that have the length of a vector
    ! of the basis bt
    rmax = maxval(lt) * (1d0 + ltol_)
    do i = 1, 3
       nmax(i) = ceiling(rmax * norm2(bsi(i,:)))
    end do
    nlv = 0
    allocate(lv(3,product(2*nmax+1)),lvf(3,product(2*nmax+1)))
    do i1 = -nmax(1), nmax(1)
       do i2 = -nmax(2), nmax(2)
          do i3 = -nmax(3), nmax(3)
             if (i1 == 0 .and. i2 == 0 .and. i3 == 0) cycle
             v = matmul(bs,real((/i1,i2,i3/),8))
             vlen = norm2(v)
             f = (abs(vlen - lt) <= ltol_ * lt)
             if (.not.any(f)) cycle
             nlv = nlv + 1
             lv(:,nlv) = (/i1,i2,i3/)
             lvf(:,nlv) = f
          end do
       end do
    end do

    ! the triples of those vectors with the angles of the basis bt that
    ! are a basis of the lattice, or of a sublattice of index nsup (a
    ! supercell): each is a correspondence between the two lattices
    ncand = 0
    allocate(cmat(3,3,50),cscore(50),cimp(50))
    do ia = 1, nlv
       if (.not.lvf(1,ia)) cycle
       va = matmul(bs,real(lv(:,ia),8))
       la = (norm2(va) - lt(1)) / lt(1)
       do ib = 1, nlv
          if (.not.lvf(2,ib) .or. ib == ia) cycle
          vb = matmul(bs,real(lv(:,ib),8))
          ang = angle(va,vb) - angt(3)
          if (abs(ang) > atol_ * pi / 180d0) cycle
          lb = (norm2(vb) - lt(2)) / lt(2)
          sc = la*la + lb*lb + ang*ang
          do ic = 1, nlv
             if (.not.lvf(3,ic) .or. ic == ia .or. ic == ib) cycle
             nm(:,1) = lv(:,ia)
             nm(:,2) = lv(:,ib)
             nm(:,3) = lv(:,ic)
             idet = idet3(nm)
             if (abs(idet) /= nsup) cycle
             vc = matmul(bs,real(lv(:,ic),8))
             ang = angle(va,vc) - angt(2)
             if (abs(ang) > atol_ * pi / 180d0) cycle
             lc = ang*ang
             ang = angle(vb,vc) - angt(1)
             if (abs(ang) > atol_ * pi / 180d0) cycle
             lc = lc + ang*ang + ((norm2(vc) - lt(3)) / lt(3))**2

             ncand = ncand + 1
             if (ncand > size(cscore,1)) then
                allocate(iaux3(3,3,2*ncand),raux1(2*ncand),laux1(2*ncand))
                iaux3(:,:,1:ncand-1) = cmat(:,:,1:ncand-1)
                raux1(1:ncand-1) = cscore(1:ncand-1)
                laux1(1:ncand-1) = cimp(1:ncand-1)
                call move_alloc(iaux3,cmat)
                call move_alloc(raux1,cscore)
                call move_alloc(laux1,cimp)
             end if
             cmat(:,:,ncand) = nm
             cscore(ncand) = sc + lc
             ! (the two bases are right-handed: crystal_match_atoms)
             cimp(ncand) = (idet < 0)
          end do
       end do
    end do
    if (ncand == 0) then
       call nomatch("the lattices of the two crystals do not match")
       return
    end if

    ! try them from the closest in shape to the farthest: first those
    ! without a reflection, then the others
    allocate(iord(ncand))
    do i = 1, ncand
       iord(i) = i
    end do
    call mergesort(cscore,iord,1,ncand)
    allocate(near(n),bnear(n,2),used(n))
    brms = huge(1d0)
    bdmax = huge(1d0)
    btau = 0d0
    ibest = 0
    cancelled = .false.
    ! (if either crystal has an improper symmetry operation, it is its
    ! own mirror image, and the correspondences with a reflection find
    ! nothing new)
    npass = 2
    if (has_improper(c1) .or. has_improper(c2)) npass = 1
    passes: do ipass = 1, npass
       do ic = 1, ncand
          k = iord(ic)
          if (cimp(k) .neqv. (ipass == 2)) cycle

          ! the atoms of the two crystals in the lattice of the match
          call set_candidate(k,okc)
          if (.not.okc) cycle

          ! the shifts that put the first atom of the least abundant
          ! element on each of the atoms of that element of the reference
          do j = blk(1,irare), blk(2,irare)
             cancelled = abort_poll()
             if (cancelled) exit passes
             tau = ur(:,j) - w(:,blk(1,irare))
             call try_shift(tau,okc,rmsc,dmaxc)
             if (.not.okc .or. rmsc >= brms(ipass)) cycle
             brms(ipass) = rmsc
             bdmax(ipass) = dmaxc
             btau(:,ipass) = tau
             bnear(:,ipass) = near
             ibest(ipass) = k
             if (rmsc < crystal_match_exact) exit passes
          end do
       end do
    end do passes
    if (cancelled) then
       call nomatch(compare_cancelmsg)
       return
    end if

    ! the match: the one without a reflection, unless the one with it
    ! is clearly better
    ipass = 1
    if (ibest(1) == 0 .or. brms(2) < crystal_match_mirror * brms(1)) ipass = 2
    if (ibest(ipass) == 0) then
       call nomatch("the atoms of the two crystals do not match")
       return
    end if
    call set_candidate(ibest(ipass),okc)
    if (.not.okc) then
       call nomatch("the atoms of the two crystals do not match")
       return
    end if
    ok = .true.
    rms = brms(ipass)
    dmax = bdmax(ipass)
    mirror = (ipass == 2)
    if (present(nsuper)) then
       if (rep2) nsuper = nsup
       if (rep1) nsuper = -nsup
    end if

    ! the map between the Cartesian coordinates of the two crystals: the
    ! basis of c2 (of its supercell) goes to the basis of the lattice of
    ! the match, then the shift
    xn = b2
    if (.not.rep1) xn = matmul(b2,real(cmat(:,:,ibest(ipass)),8))
    call matinv(xn,3)
    fmat = matmul(bref,xn)
    tvec = matmul(bref,btau(:,ipass))

    ! the pairs, for the atoms of the cell of c1: the atom of the cell
    ! of c2 that is the one paired or a lattice translation of it, and
    ! its image, that the map takes nearest
    if (present(perm) .or. present(lvec) .or. present(dist)) then
       finv = fmat
       call matinv(finv,3)
       do i = 1, c1%ncel
          if (imap1(i) == 0) cycle
          ! (the atom in the list of c1: in a supercell, the copy that
          ! is at the position of this one)
          iq = imap1(i)
          if (rep1) then
             y = matmul(brefi,c1%atcel(i)%r)
             iq = 0
             do m = (imap1(i) - 1) * nsup + 1, imap1(i) * nsup
                v = y - ur(:,m)
                v = matmul(bref,v - nint(v))
                if (dot_product(v,v) < crystal_match_same * crystal_match_same) then
                   iq = m
                   exit
                end if
             end do
             if (iq == 0) cycle
          end if
          k = bnear(iq,ipass)
          if (rep2) k = (k - 1) / nsup + 1
          y = matmul(c2%m_c2x,matmul(finv,c1%atcel(i)%r - tvec))
          dbest = huge(1d0)
          jbest = 0
          do j = 1, c2%ncel
             if (imap2(j) /= k) cycle
             v = y - c2%atcel(j)%x
             v = matmul(fmat,matmul(c2%m_x2c,v - nint(v)))
             if (dot_product(v,v) < dbest) then
                dbest = dot_product(v,v)
                jbest = j
             end if
          end do
          if (present(perm)) perm(i) = jbest
          if (present(lvec)) lvec(:,i) = nint(y - c2%atcel(jbest)%x)
          if (present(dist)) dist(i) = norm2(minimage(ur(:,iq) - w(:,bnear(iq,ipass)) - btau(:,ipass)))
       end do
    end if

  contains

    !> Whether crystal c has a symmetry operation with a reflection
    !> (inversion, mirror plane, rotoinversion).
    function has_improper(c)
      type(crystal), intent(in) :: c
      logical :: has_improper

      integer :: io

      has_improper = .false.
      if (c%neqv < 1 .or. c%neqv > size(c%rotm,3)) return
      do io = 1, c%neqv
         if (det3(c%rotm(1:3,1:3,io)) < 0d0) then
            has_improper = .true.
            return
         end if
      end do

    end function has_improper

    !> No match: the reason, for the caller.
    subroutine nomatch(str)
      character*(*), intent(in) :: str

      if (present(errmsg)) errmsg = str

    end subroutine nomatch

    !> Angle between two vectors (radians).
    function angle(x1,x2)
      real*8, intent(in) :: x1(3), x2(3)
      real*8 :: angle

      angle = acos(max(min(dot_product(x1,x2) / (norm2(x1) * norm2(x2)),1d0),-1d0))

    end function angle

    !> For the lattice in which the atoms are matched (basis bref and
    !> Delaunay vectors dvr): the inverse of its basis and the half
    !> squared lengths of its Delaunay vectors (a vector shorter than
    !> half the shortest of them is the shortest of its lattice
    !> translations).
    subroutine set_frame()
      integer :: mm

      brefi = bref
      call matinv(brefi,3)
      do mm = 1, 7
         dvh(mm) = 0.5d0 * dot_product(dvr(:,mm),dvr(:,mm))
      end do
      rin2 = 0.5d0 * minval(dvh)

    end subroutine set_frame

    !> Set the atoms of the two crystals for the correspondence kc
    !> between their lattices (cmat(:,:,kc)): the atoms of c2 (w) in
    !> the basis of its lattice that corresponds to the basis of c1,
    !> with those of all the cells of its supercell, if it has one; or,
    !> if the supercell is of c1, the lattice of the match (the
    !> sublattice of c1 with the basis of the supercell) and the atoms
    !> of c1 in it (ur). okk is false if this cannot be done.
    subroutine set_candidate(kc,okk)
      integer, intent(in) :: kc
      logical, intent(out) :: okk

      integer :: jj, mm, nt, t1, t2, t3, lo(3), hi(3)
      real*8 :: xi(3,3), ft(3), rmat(3,4)
      character(len=:), allocatable :: emsg

      okk = .true.
      xi = real(cmat(:,:,kc),8)
      call matinv(xi,3)
      if (nsup == 1) then
         do jj = 1, n
            w(:,jj) = matmul(xi,u2(:,jj))
         end do
         return
      end if

      ! the lattice vectors inside the supercell, one for each of its cells
      do jj = 1, 3
         lo(jj) = sum(min(cmat(jj,:,kc),0))
         hi(jj) = sum(max(cmat(jj,:,kc),0))
      end do
      nt = 0
      do t1 = lo(1), hi(1)
         do t2 = lo(2), hi(2)
            do t3 = lo(3), hi(3)
               ft = matmul(xi,real((/t1,t2,t3/),8))
               if (any(ft < -1d-6) .or. any(ft > 1d0 - 1d-6)) cycle
               nt = nt + 1
               if (nt <= nsup) tc(:,nt) = real((/t1,t2,t3/),8)
            end do
         end do
      end do
      okk = (nt == nsup)
      if (.not.okk) return

      if (rep2) then
         do jj = 1, n2
            do mm = 1, nsup
               w(:,(jj-1)*nsup+mm) = matmul(xi,u2(:,jj) + tc(:,mm))
            end do
         end do
      else
         bref = matmul(b1,real(cmat(:,:,kc),8))
         call delaunay_reduction(bref,rmat,errmsg=emsg)
         okk = (len(emsg) == 0)
         if (.not.okk) return
         do mm = 1, 4
            dvr(:,mm) = matmul(bref,rmat(:,mm))
         end do
         dvr(:,5) = dvr(:,1) + dvr(:,2)
         dvr(:,6) = dvr(:,1) + dvr(:,3)
         dvr(:,7) = dvr(:,2) + dvr(:,3)
         call set_frame()
         do jj = 1, n1
            do mm = 1, nsup
               ur(:,(jj-1)*nsup+mm) = matmul(xi,u1(:,jj) + tc(:,mm))
            end do
         end do
      end if

    end subroutine set_candidate

    !> The shortest of the lattice translations (lattice of the match)
    !> of the vector with coordinates x in the basis bref, in Cartesian
    !> coordinates (bohr). The vector to the nearest integers is moved
    !> into the Voronoi cell of the lattice with the Delaunay vectors,
    !> which are the ones that bound it.
    function minimage(x) result(y)
      real*8, intent(in) :: x(3)
      real*8 :: y(3)

      integer :: m
      real*8 :: p
      logical :: again

      y = matmul(bref,x - nint(x))
      if (dot_product(y,y) <= rin2) return
      again = .true.
      do while (again)
         again = .false.
         do m = 1, 7
            p = dot_product(y,dvr(:,m))
            if (p > dvh(m) * (1d0 + 1d-12)) then
               y = y - dvr(:,m)
               again = .true.
            elseif (p < -dvh(m) * (1d0 + 1d-12)) then
               y = y + dvr(:,m)
               again = .true.
            end if
         end do
      end do

    end function minimage

    !> Pair the atoms of the two crystals with c2 shifted by ts (basis
    !> bref; the atoms of c1 and c2 in that basis are in ur and w) and
    !> find the shift with the least rms for those pairs, which
    !> replaces ts. Returns the pairs in near (the atom of c2 for each
    !> atom of the reference), the rms and the largest distance (bohr),
    !> and whether this is a match (okt): every atom has its pair, no
    !> farther than the tolerance.
    !>
    !> The nearest atoms are looked for in a grid of the cell of the
    !> lattice of the match, with cells no thinner than the tolerance:
    !> an atom closer than the tolerance is in the grid cell of the atom
    !> of the reference or in one of the 26 around it. A farther one is
    !> not a match either way. Without room for a grid of at least
    !> 3x3x3 cells, all the atoms of the same element are tried.
    subroutine try_shift(ts,okt,rmst,dmaxt)
      real*8, intent(inout) :: ts(3)
      logical, intent(out) :: okt
      real*8, intent(out) :: rmst, dmaxt

      integer :: ibl, kk, jj, jbest, nb, k0, ng(3), ig(3), jg(3), idc, ncell, l1, l2, l3
      real*8 :: d2, dbest, y(3), ym(3), p(3)
      logical :: bij, grid
      real*8, allocatable :: cost(:,:)
      integer, allocatable :: as(:), head(:,:), nxt(:)

      okt = .false.
      rmst = huge(1d0)
      dmaxt = huge(1d0)

      ! the grid: the atoms of c2, shifted, in its cells (about two
      ! atoms per cell at most)
      nb = min(crystal_match_maxgrid,max(3,nint((0.5d0 * n)**(1d0/3d0))))
      do jj = 1, 3
         ng(jj) = int(min(1d0 / (norm2(brefi(jj,:)) * stola),real(nb,8)))
      end do
      grid = all(ng >= 3)
      if (grid) then
         ncell = product(ng)
         allocate(head(0:ncell-1,nblk),nxt(n))
         head = 0
         do ibl = 1, nblk
            do jj = blk(1,ibl), blk(2,ibl)
               idc = gridcell(w(:,jj) + ts,ng)
               nxt(jj) = head(idc,ibl)
               head(idc,ibl) = jj
            end do
         end do
      end if

      ! the nearest atom of the same element to each atom of the
      ! reference: not a match if it is too far
      used = .false.
      bij = .true.
      do ibl = 1, nblk
         do kk = blk(1,ibl), blk(2,ibl)
            dbest = huge(1d0)
            jbest = 0
            if (grid) then
               p = ur(:,kk) - floor(ur(:,kk))
               ig = min(int(p * ng),ng-1)
               do l1 = -1, 1
                  do l2 = -1, 1
                     do l3 = -1, 1
                        jg = modulo(ig + (/l1,l2,l3/),ng)
                        jj = head(jg(1) + ng(1) * (jg(2) + ng(2) * jg(3)),ibl)
                        do while (jj > 0)
                           y = minimage(ur(:,kk) - w(:,jj) - ts)
                           d2 = dot_product(y,y)
                           if (d2 < dbest) then
                              dbest = d2
                              jbest = jj
                           end if
                           jj = nxt(jj)
                        end do
                     end do
                  end do
               end do
            else
               do jj = blk(1,ibl), blk(2,ibl)
                  y = minimage(ur(:,kk) - w(:,jj) - ts)
                  d2 = dot_product(y,y)
                  if (d2 < dbest) then
                     dbest = d2
                     jbest = jj
                  end if
               end do
            end if
            if (dbest > stol2) return
            near(kk) = jbest
            if (used(jbest)) bij = .false.
            used(jbest) = .true.
         end do
      end do

      ! two atoms have the same nearest atom: the pairs with the least
      ! sum of squared distances, by element
      if (.not.bij) then
         do ibl = 1, nblk
            k0 = blk(1,ibl) - 1
            nb = blk(2,ibl) - k0
            allocate(cost(nb,nb),as(nb))
            do kk = 1, nb
               do jj = 1, nb
                  y = minimage(ur(:,k0+kk) - w(:,k0+jj) - ts)
                  cost(jj,kk) = dot_product(y,y)
               end do
            end do
            call munkres(nb,cost,as)
            do kk = 1, nb
               if (cost(as(kk),kk) > stol2) return
               near(k0+kk) = k0 + as(kk)
            end do
            deallocate(cost,as)
         end do
      end if

      ! the shift with the least rms for these pairs: the mean of the
      ! vectors between them
      ym = 0d0
      do kk = 1, n
         ym = ym + minimage(ur(:,kk) - w(:,near(kk)) - ts)
      end do
      ts = ts + matmul(brefi,ym) / real(n,8)
      rmst = 0d0
      dmaxt = 0d0
      do kk = 1, n
         y = minimage(ur(:,kk) - w(:,near(kk)) - ts)
         d2 = dot_product(y,y)
         rmst = rmst + d2
         dmaxt = max(dmaxt,d2)
      end do
      rmst = sqrt(rmst / real(n,8))
      dmaxt = sqrt(dmaxt)
      okt = (dmaxt <= stola)

    end subroutine try_shift

    !> The cell of the grid of try_shift (ngr cells along each vector of
    !> the basis bref) that has the point x (coordinates in that basis).
    function gridcell(x,ngr) result(idc)
      real*8, intent(in) :: x(3)
      integer, intent(in) :: ngr(3)
      integer :: idc

      real*8 :: pp(3)
      integer :: ic(3)

      pp = x - floor(x)
      ic = min(int(pp * ngr),ngr-1)
      idc = ic(1) + ngr(1) * (ic(2) + ngr(2) * ic(3))

    end function gridcell

  end subroutine compare_crystal_pair

  !> Match the atoms of molecules c1 and c2 with Ullmann's graph
  !> matching (the bonds must be the same) and return the sequence with
  !> a low rms of the atomic positions: atom k of c1 corresponds
  !> to atom perm(k) of c2 (size(perm) = c1%ncel), and rms is the rms
  !> (bohr) after the best rotation and translation. If perminv and
  !> rmsinv are given, the same for c2 with its coordinates inverted
  !> (x -> -x), from the same graph search. If the molecules cannot be
  !> matched, rms is huge and perm is zero.
  !> The terminal atoms (one bond, to an atom with more than one) are
  !> not permuted in the graph search, which would multiply the
  !> sequences by the permutations of the equal terminal atoms of each
  !> atom (the hydrogens of a methyl). Only the other atoms (the core)
  !> are matched, labelled with their element and the elements of
  !> their terminal atoms. For each match of the core, the molecules
  !> are fitted on the core, the terminal atoms of each core atom are
  !> paired with the closest ones of its match, and the fit and the
  !> pairing are repeated with all the atoms until the pairing does
  !> not change. This is a local search: for very different
  !> conformations, the rms can be a little higher than the lowest over
  !> all the sequences. If the core cannot fix the rotation (fewer than
  !> three atoms, or on a line in either molecule), all the sequences
  !> are tried and the rms is the lowest. The search polls for a
  !> cancel (abort_poll); if cancelled, the molecules are not matched.
  !> Neither are they if the graph search finds more than
  !> compare_ullmann_maxlist sequences (atoms with no bonds, or many
  !> equal fragments: their number grows as a factorial); toomany, if
  !> present, is true in that case.
  module subroutine compare_molecule_ullmann(c1,c2,perm,rms,perminv,rmsinv,toomany)
    use tools_math, only: rmsd_walker, ullmann_graph_matching, munkres, eigsym
    use tools, only: qcksort
    use global, only: abort_poll, abort_requested
    type(crystal), intent(in) :: c1, c2
    integer, intent(out) :: perm(:)
    real*8, intent(out) :: rms
    integer, intent(out), optional :: perminv(:)
    real*8, intent(out), optional :: rmsinv
    logical, intent(out), optional :: toomany

    integer :: i, k, n, nc, mcon, maxl, nlist, ncol
    real*8 :: cmc1(3), cma1(3), cma2(3)
    logical :: ok, doinv, full
    integer, allocatable :: iz1(:), iz2(:), ncon1(:), ncon2(:), idcon1(:,:), idcon2(:,:)
    integer, allocatable :: ic1(:), ic2(:), pos1(:), pos2(:), col1(:), col2(:)
    integer, allocatable :: ncc1(:), ncc2(:), idc1(:,:), idc2(:,:)
    integer, allocatable :: sig1(:,:), sig2(:,:), tsig(:,:), list(:,:), p(:), pold(:)
    logical, allocatable :: leaf1(:), leaf2(:)
    real*8, allocatable :: x1(:,:), x2(:,:), y2(:,:)

    ! the core must be farther than this from a line (bohr^2, second
    ! largest variance of the positions: about 0.3 bohr)
    real*8, parameter :: core_lintol = 1d-1

    ! initialize
    n = c1%ncel
    doinv = present(perminv) .and. present(rmsinv)
    if (present(toomany)) toomany = .false.
    call nomatch()
    if (c2%ncel /= n .or. n == 0) return

    ! positions, atomic numbers and bonds
    mcon = 1
    do k = 1, n
       mcon = max(mcon,c1%nstar(k)%ncon,c2%nstar(k)%ncon)
    end do
    call mol_graph(c1,x1,iz1,ncon1,idcon1)
    call mol_graph(c2,x2,iz2,ncon2,idcon2)

    ! the terminal atoms and the core
    call molecule_leaves(c1,leaf1)
    call molecule_leaves(c2,leaf2)
    nc = count(.not.leaf1)
    ok = (nc == count(.not.leaf2) .and. nc >= 3 .and. nc < n)
    if (ok) then
       ! (the cores of both molecules are not on a line)
       ic1 = pack((/(k,k=1,n)/),.not.leaf1)
       ic2 = pack((/(k,k=1,n)/),.not.leaf2)
       ok = (line_variance(x1,ic1) >= core_lintol)
       if (ok) ok = (line_variance(x2,ic2) >= core_lintol)
    end if
    if (.not.ok) then
       ! all the sequences of the atoms compatible with the bonds
       call ullmann_graph_matching(iz1,ncon1,idcon1,iz2,ncon2,idcon2,nlist,list,abort_poll,&
          compare_ullmann_maxlist,full)
       if (present(toomany)) toomany = full
       call best_full(perm,rms)
       if (doinv) then
          x2 = -x2
          call best_full(perminv,rmsinv)
       end if
       if (abort_requested) call nomatch()
       return
    end if

    ! position of the core atoms in the core
    cmc1 = sum(x1(:,ic1),2) / real(nc,8)
    allocate(pos1(n),pos2(n))
    pos1 = 0
    pos2 = 0
    do i = 1, nc
       pos1(ic1(i)) = i
       pos2(ic2(i)) = i
    end do

    ! labels of the core atoms: the element and the elements of the
    ! terminal atoms (sorted), as a color for the graph matching
    maxl = 0
    do i = 1, nc
       maxl = max(maxl,count(leaf1(idcon1(1:ncon1(ic1(i)),ic1(i)))))
       maxl = max(maxl,count(leaf2(idcon2(1:ncon2(ic2(i)),ic2(i)))))
    end do
    call core_signature(ic1,iz1,ncon1,idcon1,leaf1,sig1)
    call core_signature(ic2,iz2,ncon2,idcon2,leaf2,sig2)
    allocate(tsig(0:maxl,2*nc),col1(nc),col2(nc))
    ncol = 0
    do i = 1, nc
       col1(i) = color(sig1(:,i))
       col2(i) = color(sig2(:,i))
    end do

    ! the bonds between core atoms
    allocate(ncc1(nc),ncc2(nc),idc1(mcon,nc),idc2(mcon,nc))
    call core_bonds(ic1,pos1,ncon1,idcon1,ncc1,idc1)
    call core_bonds(ic2,pos2,ncon2,idcon2,ncc2,idc2)

    ! all the matches of the core
    call ullmann_graph_matching(col1,ncc1,idc1,col2,ncc2,idc2,nlist,list,abort_poll,&
       compare_ullmann_maxlist,full)
    if (present(toomany)) toomany = full

    ! complete each match with the terminal atoms and keep the best
    allocate(p(n),pold(n),y2(3,n))
    cma1 = sum(x1,2) / real(n,8)
    call best_core(perm,rms)
    if (doinv) then
       x2 = -x2
       call best_core(perminv,rmsinv)
    end if
    if (abort_requested) call nomatch()

  contains
    !> The molecules are not matched: no sequence, huge rms.
    subroutine nomatch()

      perm = 0
      rms = huge(1d0)
      if (doinv) then
         perminv = 0
         rmsinv = huge(1d0)
      end if

    end subroutine nomatch

    !> Positions, atomic numbers and bonds of molecule c.
    !> Second largest variance of the positions x(:,idx): small if the
    !> atoms are on a line.
    function line_variance(x,idx) result(var)
      real*8, intent(in) :: x(:,:)
      integer, intent(in) :: idx(:)
      real*8 :: var

      integer :: i, j, m
      real*8 :: cm(3), cov(3,3), ev(3)

      m = size(idx,1)
      cm = sum(x(:,idx),2) / real(m,8)
      cov = 0d0
      do i = 1, m
         do j = 1, 3
            cov(:,j) = cov(:,j) + (x(:,idx(i)) - cm) * (x(j,idx(i)) - cm(j))
         end do
      end do
      cov = cov / real(m,8)
      ! (eigenvalues in ascending order)
      call eigsym(cov,3,ev)
      var = ev(2)

    end function line_variance

    subroutine mol_graph(c,x,iz,ncon,idcon)
      type(crystal), intent(in) :: c
      real*8, allocatable, intent(inout) :: x(:,:)
      integer, allocatable, intent(inout) :: iz(:), ncon(:), idcon(:,:)

      integer :: k

      allocate(x(3,n),iz(n),ncon(n),idcon(mcon,n))
      idcon = 0
      do k = 1, n
         x(:,k) = c%atcel(k)%r + c%molx0
         iz(k) = c%spc(c%atcel(k)%is)%z
         ncon(k) = c%nstar(k)%ncon
         idcon(1:ncon(k),k) = c%nstar(k)%idcon(1:ncon(k))
      end do

    end subroutine mol_graph

    !> The sequence in list with the lowest rms, if lower than rbest.
    subroutine best_full(pbest,rbest)
      integer, intent(inout) :: pbest(:)
      real*8, intent(inout) :: rbest

      integer :: l
      real*8 :: rms2

      do l = 1, nlist
         if (abort_poll()) return
         rms2 = rmsd_walker(x1,x2(:,list(:,l)))
         if (rms2 < rbest) then
            rbest = rms2
            pbest = list(:,l)
         end if
      end do

    end subroutine best_full

    !> Complete each match of the core in list with the terminal atoms
    !> and keep the sequence with the lowest rms, if lower than rbest.
    !> Then try the other orders of the terminal atoms of each atom
    !> in the best sequence (a local search: the pairing by distance
    !> can stop in a sequence that is not the best).
    subroutine best_core(pbest,rbest)
      integer, intent(inout) :: pbest(:)
      real*8, intent(inout) :: rbest

      integer :: i, j, l, m, iround
      integer :: l1(maxl), ord(maxl)
      real*8 :: rms2, q(3,3), cm2(3)
      logical :: improved, ok
      integer, allocatable :: ptry(:)

      ! (the center of all the atoms: x2 changes sign for the inverse)
      cma2 = sum(x2,2) / real(n,8)
      do l = 1, nlist
         if (abort_poll()) return
         p = 0
         do i = 1, nc
            p(ic1(i)) = ic2(list(i,l))
         end do

         ! fit on the core; then pair the terminal atoms and fit all the
         ! atoms until the pairing does not change
         rms2 = rmsd_walker(x1(:,ic1),x2(:,p(ic1)),q)
         cm2 = sum(x2(:,p(ic1)),2) / real(nc,8)
         call refine(p,q,cmc1,cm2,rms2)
         if (rms2 < rbest) then
            rbest = rms2
            pbest = p
         end if
      end do
      if (all(pbest == 0)) return

      ! local search: the other orders of the terminal atoms of each
      ! core atom (2 to 4 of them), keeping the elements paired
      allocate(ptry(n))
      do iround = 1, 5
         improved = .false.
         do i = 1, nc
            m = 0
            do j = 1, ncon1(ic1(i))
               if (.not.leaf1(idcon1(j,ic1(i)))) cycle
               m = m + 1
               l1(m) = idcon1(j,ic1(i))
            end do
            if (m < 2 .or. m > 4) cycle
            ord(1:m) = (/(j,j=1,m)/)
            do while (next_order(ord(1:m)))
               ptry = pbest
               ok = .true.
               do j = 1, m
                  ptry(l1(j)) = pbest(l1(ord(j)))
                  if (iz1(l1(j)) /= iz2(ptry(l1(j)))) ok = .false.
               end do
               if (.not.ok) cycle
               ! (the new order, then its fit with the terminal
               ! atoms paired again)
               rms2 = rmsd_walker(x1,x2(:,ptry),q)
               if (rms2 < rbest * (1d0 - 1d-10)) then
                  rbest = rms2
                  pbest = ptry
                  improved = .true.
               end if
               cm2 = cma2
               call refine(ptry,q,cma1,cm2,rms2)
               if (rms2 < rbest * (1d0 - 1d-10)) then
                  rbest = rms2
                  pbest = ptry
                  improved = .true.
               end if
            end do
         end do
         if (.not.improved) exit
      end do

    end subroutine best_core

    !> Pair the terminal atoms (pair_leaves) of the sequence p with
    !> the second molecule moved onto the first by the fit q (centers
    !> cm1 and cm2), then fit all the atoms and repeat until the pairing
    !> does not change. Returns the sequence in p and its rms in rms2.
    subroutine refine(p,q,cm1,cm2,rms2)
      integer, intent(inout) :: p(:)
      real*8, intent(inout) :: q(3,3)
      real*8, intent(in) :: cm1(3)
      real*8, intent(inout) :: cm2(3)
      real*8, intent(out) :: rms2

      integer :: k, it
      real*8 :: c1(3)

      c1 = cm1
      pold = 0
      do it = 1, 10
         ! (the rotation takes the first molecule, about its center,
         ! onto the second: the second moved onto the first)
         do k = 1, n
            y2(:,k) = matmul(transpose(q),x2(:,k) - cm2) + c1
         end do
         call pair_leaves(p)
         if (all(p == pold)) exit
         pold = p
         rms2 = rmsd_walker(x1,x2(:,p),q)
         c1 = cma1
         cm2 = cma2
      end do
      p = pold

    end subroutine refine

    !> The next order of ord in lexicographic order; false (and ord
    !> unchanged) if it is the last one.
    function next_order(ord) result(ok)
      integer, intent(inout) :: ord(:)
      logical :: ok

      integer :: i, j, m, t

      m = size(ord,1)
      ok = .false.
      i = m - 1
      do while (i >= 1)
         if (ord(i) < ord(i+1)) exit
         i = i - 1
      end do
      if (i < 1) return
      j = m
      do while (ord(j) <= ord(i))
         j = j - 1
      end do
      t = ord(i)
      ord(i) = ord(j)
      ord(j) = t
      ord(i+1:m) = ord(m:i+1:-1)
      ok = .true.

    end function next_order

    !> The label of each core atom: the atomic number, then the atomic
    !> numbers of its terminal atoms, from lowest to highest, and zero.
    subroutine core_signature(ic,iz,ncon,idcon,leaf,sig)
      integer, intent(in) :: ic(:), iz(:), ncon(:), idcon(:,:)
      logical, intent(in) :: leaf(:)
      integer, allocatable, intent(inout) :: sig(:,:)

      integer :: i, j, m, k

      allocate(sig(0:maxl,size(ic,1)))
      sig = 0
      do i = 1, size(ic,1)
         k = ic(i)
         sig(0,i) = iz(k)
         m = 0
         do j = 1, ncon(k)
            if (.not.leaf(idcon(j,k))) cycle
            m = m + 1
            sig(m,i) = iz(idcon(j,k))
         end do
         if (m > 1) call qcksort(sig(1:m,i))
      end do

    end subroutine core_signature

    !> The color of a label: its position in the table of labels
    !> (added if it is not there).
    function color(s)
      integer, intent(in) :: s(0:maxl)
      integer :: color

      do color = 1, ncol
         if (all(tsig(:,color) == s)) return
      end do
      ncol = ncol + 1
      tsig(:,ncol) = s
      color = ncol

    end function color

    !> The bonds between core atoms, with core indices.
    subroutine core_bonds(ic,pos,ncon,idcon,ncc,idc)
      integer, intent(in) :: ic(:), pos(:), ncon(:), idcon(:,:)
      integer, intent(out) :: ncc(:), idc(:,:)

      integer :: i, j, k

      ncc = 0
      idc = 0
      do i = 1, size(ic,1)
         k = ic(i)
         do j = 1, ncon(k)
            if (pos(idcon(j,k)) == 0) cycle
            ncc(i) = ncc(i) + 1
            idc(ncc(i),i) = pos(idcon(j,k))
         end do
      end do

    end subroutine core_bonds

    !> Pair the terminal atoms of each core atom of the first molecule
    !> with those of its match (p) in the second, by the lowest sum of
    !> squared distances, with the second molecule at y2.
    subroutine pair_leaves(p)
      integer, intent(inout) :: p(:)

      integer :: i, j, k, k1, k2, m, m2
      integer :: l1(maxl), l2(maxl), as(maxl)

      ! (pairs of different elements cost more than any of equal ones)
      real*8, parameter :: penalty = 1d6

      do i = 1, nc
         k1 = ic1(i)
         k2 = p(k1)
         m = 0
         do j = 1, ncon1(k1)
            if (.not.leaf1(idcon1(j,k1))) cycle
            m = m + 1
            l1(m) = idcon1(j,k1)
         end do
         if (m == 0) cycle
         m2 = 0
         do j = 1, ncon2(k2)
            if (.not.leaf2(idcon2(j,k2))) cycle
            m2 = m2 + 1
            l2(m2) = idcon2(j,k2)
         end do
         if (m == 1) then
            p(l1(1)) = l2(1)
            cycle
         end if
         ! (row: terminal atom of the second molecule; column: of the
         ! first; as(column) = row)
         block
           real*8 :: cost(m,m)
           do j = 1, m
              do k = 1, m
                 cost(k,j) = sum((x1(:,l1(j)) - y2(:,l2(k)))**2)
                 if (iz1(l1(j)) /= iz2(l2(k))) cost(k,j) = cost(k,j) + penalty
              end do
           end do
           call munkres(m,cost,as(1:m))
         end block
         do j = 1, m
            p(l1(j)) = l2(as(j))
         end do
      end do

    end subroutine pair_leaves

  end subroutine compare_molecule_ullmann

  !> Find the terminal atoms of molecule c (leaf): the atoms with a
  !> single bond, to an atom with more than one. The atoms with mask
  !> true and their bonds are ignored (they are never terminal).
  module subroutine molecule_leaves(c,leaf,mask)
    type(crystal), intent(in) :: c
    logical, allocatable, intent(inout) :: leaf(:)
    logical, intent(in), optional :: mask(:)

    integer :: j, k, jn
    logical :: gone(c%ncel)
    integer :: deg(c%ncel)

    if (allocated(leaf)) deallocate(leaf)
    allocate(leaf(c%ncel))
    gone = .false.
    if (present(mask)) gone = mask(1:c%ncel)
    do k = 1, c%ncel
       deg(k) = count(.not.gone(c%nstar(k)%idcon(1:c%nstar(k)%ncon)))
    end do
    leaf = .false.
    do k = 1, c%ncel
       if (gone(k) .or. deg(k) /= 1) cycle
       do j = 1, c%nstar(k)%ncon
          jn = c%nstar(k)%idcon(j)
          if (.not.gone(jn)) leaf(k) = (deg(jn) > 1)
       end do
    end do

  end subroutine molecule_leaves

  !xx! private procedures

  !> Add a message for the user (str) to the list of messages in
  !> cmp. If iswarn is present and true, the message is a warning.
  subroutine compare_addmsg(cmp,str,iswarn)
    use types, only: realloc
    class(struct_comparison), intent(inout) :: cmp
    character*(*), intent(in) :: str
    logical, intent(in), optional :: iswarn

    if (.not.allocated(cmp%msg)) then
       allocate(cmp%msg(10),cmp%msgwarn(10))
    elseif (cmp%nmsg + 1 > size(cmp%msg,1)) then
       call realloc(cmp%msg,2*cmp%nmsg+2)
       call realloc(cmp%msgwarn,2*cmp%nmsg+2)
    end if
    cmp%nmsg = cmp%nmsg + 1
    cmp%msg(cmp%nmsg)%s = str
    cmp%msgwarn(cmp%nmsg) = .false.
    if (present(iswarn)) cmp%msgwarn(cmp%nmsg) = iswarn

  end subroutine compare_addmsg

  !> Poll for a cancel request (abort_poll). If the calculation was
  !> cancelled, set errmsg and return true; otherwise count n steps
  !> (default 1) of progress. Not for OpenMP loops.
  function compare_cancelled(errmsg,n) result(cancelled)
    use global, only: abort_poll, progress_step
    character(len=:), allocatable, intent(inout) :: errmsg
    integer, intent(in), optional :: n
    logical :: cancelled

    cancelled = abort_poll()
    if (cancelled) then
       errmsg = compare_cancelmsg
    else
       call progress_step(n)
    end if

  end function compare_cancelled

  !> Add a warning to the messages in cmp if ndis peaks with d <
  !> lambda_ref/2 were discarded from pattern i, and return an error
  !> message if no peaks are left (nleft).
  subroutine compare_check_discard(cmp,i,ndis,nleft,errmsg)
    use tools_io, only: string
    class(struct_comparison), intent(inout) :: cmp
    integer, intent(in) :: i, ndis, nleft
    character(len=:), allocatable, intent(out) :: errmsg

    errmsg = ""
    if (ndis > 0) &
       call compare_addmsg(cmp,"discarded " // string(ndis) // " peaks with d < " //&
          string(0.5d0*xrpd_lambda_def,'f',decimal=4) // " ang in pattern " // string(i),.true.)
    if (nleft <= 0) &
       errmsg = "no peaks in pattern " // string(i) // ": " // cmp%label(i)%s

  end subroutine compare_check_discard

  !> Common value (x) of the elements of val for which have is true,
  !> used for the radiation in the peaks files. Returns x = -1 if
  !> there are none, and ok = .false. if they are not all equal.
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

  !> Merge the consecutive peaks of p (sorted by angle) that are at
  !> the same angle into one, with the sum of their intensities. Only
  !> the angles and the intensities of the list are kept.
  subroutine merge_equal_peaks(p)
    type(xrpd_peaklist), intent(inout) :: p

    integer :: i, k

    real*8, parameter :: eps = 1d-8 ! same angle (degrees)

    if (p%npeak <= 1) return
    k = 1
    do i = 2, p%npeak
       if (abs(p%th2(i) - p%th2(k)) < eps) then
          p%ip(k) = p%ip(k) + p%ip(i)
       else
          k = k + 1
          p%th2(k) = p%th2(i)
          p%ip(k) = p%ip(i)
       end if
    end do
    if (k == p%npeak) return
    p%npeak = k
    p%havehvec = .false.
    p%havegradients = .false.
    p%havepeakshape = .false.
    if (allocated(p%hvec)) deallocate(p%hvec)
    if (allocated(p%th2g)) deallocate(p%th2g)
    if (allocated(p%ipg)) deallocate(p%ipg)
    if (allocated(p%fwhm)) deallocate(p%fwhm)
    if (allocated(p%cgau)) deallocate(p%cgau)

  end subroutine merge_equal_peaks

  !> For the match of two crystals (compare_crystal_pair): the atoms
  !> of crystal c in a primitive cell of its lattice (the lattice of
  !> its cell and its centering vectors), without the hydrogens if
  !> noh. Returns a right-handed reduced basis of the lattice as the
  !> columns of bas (Cartesian, bohr); the seven Delaunay vectors of
  !> the lattice in dvec (Cartesian); the number of atoms n; their
  !> coordinates in the basis (u) and their atomic numbers (iz),
  !> sorted by atomic number; and, for each atom of the cell of c,
  !> the atom of the list it is or is a lattice translation of (imap;
  !> 0 for a hydrogen left out). errmsg is not empty if the lattice
  !> cannot be reduced.
  subroutine crystal_match_atoms(c,noh,bas,dvec,n,u,iz,imap,errmsg)
    use tools, only: primitive_lattice, delaunay_reduction, mergesort
    use tools_math, only: matinv, det3
    type(crystal), intent(in) :: c
    logical, intent(in) :: noh
    real*8, intent(out) :: bas(3,3)
    real*8, intent(out) :: dvec(3,7)
    integer, intent(out) :: n
    real*8, allocatable, intent(inout) :: u(:,:)
    integer, allocatable, intent(inout) :: iz(:), imap(:)
    character(len=:), allocatable, intent(out) :: errmsg

    integer :: i, k, izi
    logical :: okp, found
    real*8 :: pm(3,3), rmat(3,4), rbas(3,3), basi(3,3), x(3), d(3)
    integer, allocatable :: iord(:), irev(:)

    errmsg = ""
    n = 0
    if (allocated(u)) deallocate(u)
    if (allocated(iz)) deallocate(iz)
    if (allocated(imap)) deallocate(imap)
    allocate(u(3,c%ncel),iz(c%ncel),imap(c%ncel))
    imap = 0

    ! a primitive basis of the lattice (the cell, if none is found),
    ! its Delaunay vectors, and the reduced basis made of the shortest
    ! of them (the first basis, if they do not give one)
    okp = .false.
    pm = c%m_x2c
    if (c%ncv > 1) call primitive_lattice(c%m_x2c,c%ncv,c%cen,pm,okp)
    call delaunay_reduction(pm,rmat,rbas,errmsg)
    if (len(errmsg) > 0) then
       errmsg = "the lattice of a crystal could not be reduced"
       return
    end if
    do i = 1, 4
       dvec(:,i) = matmul(pm,rmat(:,i))
    end do
    dvec(:,5) = dvec(:,1) + dvec(:,2)
    dvec(:,6) = dvec(:,1) + dvec(:,3)
    dvec(:,7) = dvec(:,2) + dvec(:,3)
    bas = pm
    if (abs(abs(det3(rbas)) - 1d0) < 1d-6) bas = matmul(pm,rbas)
    if (det3(bas) < 0d0) bas = -bas
    basi = bas
    call matinv(basi,3)

    ! the atoms of the cell that are not a lattice translation of
    ! another one
    do i = 1, c%ncel
       izi = c%spc(c%atcel(i)%is)%z
       if (noh .and. izi == 1) cycle
       x = matmul(basi,c%atcel(i)%r)
       x = x - floor(x)
       found = .false.
       if (okp) then
          do k = 1, n
             if (iz(k) /= izi) cycle
             d = x - u(:,k)
             d = matmul(bas,d - nint(d))
             found = (dot_product(d,d) < crystal_match_same * crystal_match_same)
             if (found) then
                imap(i) = k
                exit
             end if
          end do
       end if
       if (found) cycle
       n = n + 1
       u(:,n) = x
       iz(n) = izi
       imap(i) = n
    end do
    if (n == 0) return

    ! sort them by atomic number
    allocate(iord(n),irev(n))
    do i = 1, n
       iord(i) = i
    end do
    call mergesort(iz,iord,1,n)
    u(:,1:n) = u(:,iord)
    iz(1:n) = iz(iord)
    do i = 1, n
       irev(iord(i)) = i
    end do
    do i = 1, c%ncel
       if (imap(i) > 0) imap(i) = irev(imap(i))
    end do

  end subroutine crystal_match_atoms

end submodule compare
