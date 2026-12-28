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

!> Quadrature schemes and integration-related tools.
submodule (integration) proc
  use param, only: mmlen
  implicit none

  !xx! private procedures
  ! subroutine int_output_header(bas,res)
  ! subroutine int_output_fields(bas,res)
  ! subroutine intgrid_check(s,errmsg)
  ! subroutine int_reorder_gridout(ff,bas)
  ! subroutine intgrid_fields(s,bas,res)
  ! subroutine intgrid_hirshfeld_fields(s,bas,res,lspan)
  ! subroutine intgrid_hirshfeld_overlap(s,bas,res,lspan)
  ! subroutine intgrid_deloc(s,bas,res)
  ! subroutine write_sijchk(sijfname,nbnd,nbndw,nlat,nmo,nlattot,nspin,nattr,sijtype,kpt,occ,sij)
  ! subroutine write_sijrestart(sijfname,nbnd,nbndw,nwan,nmo,nspin,nattr,sijtype,is,ibnd1,ibnd2,sij)
  ! function read_sijrestart(sijfname,nbnd,nbndw,nwan,nmo,nspin,nattr,sijtype,is,ibnd1,ibnd2,sij) result(valid)
  ! subroutine write_fachk(fafname,nbnd,nbndw,nlat,nmo,nlattot,nspin,nattr,sijtype,fa)
  ! function read_chk_header(fname,nbnd,nbndw,nlat,nmo,nlattot,nspin,nattr,sijtype) result(haschk)
  ! subroutine read_sijchk_body(sijfname,kpt,occ,sij)
  ! subroutine read_fachk_body(fafname,fa)
  ! subroutine calc_sij_wannier(s,bas,fid,wancut,useu,restart,natt1,iatt,ilvec,idg1,luevc,luevc_ibnd,sij)
  ! subroutine calc_sij_psink(s,bas,fid,restart,natt1,iatt,ilvec,idg1,sij)
  ! subroutine calc_fa_wannier(res,nmo,nbnd,nlat,nattr,nspin,di3)
  ! subroutine calc_di3_wannier(res,nmo,nbnd,nlat,nattr,nspin,atom1,atom2)
  ! subroutine calc_fa_psink(res,nmo,nbnd,nlat,nattr,nspin,kpt,occ)
  ! subroutine calc_di3_psink(res,nmo,nbnd,nlat,nattr,nspin,kpt,occ,atom1,atom2)
  ! subroutine find_sij_translations(res,nmo,nbnd,nlat,nlattot)
  ! subroutine check_sij_sanity(res,nspin,nmo,nbnd,nlat,nlattot)
  ! function quadpack_f(x,unit,xnuc) result(res)
  ! subroutine int_output_deloc(bas,res)
  ! subroutine int_output_hirshfeld_overlap(bas,res)
  ! subroutine int_gridbasins(s,bas)
  ! subroutine int_cubew(s,bas)
  ! subroutine unpackidx(idx,io,jo,ko,bo,nmo,nbnd,nlat)
  ! subroutine packidx(io,jo,ko,bo,idx,nmo,nbnd,nlat)

  ! distance for the assignment of maxima to atoms in YT and BADER
  ! (bohr). Without non-nuclear maxima, the maxima farther than
  ! ratom_def0 from their atom are the far maxima of the output: those
  ! that would be attractors with them.
  real*8, parameter :: ratom_def0 = 1d0 ! default with non-nuclear maxima
  real*8, parameter :: ratom_all = 1d40 ! no non-nuclear maxima: every maximum goes to its nearest atom

contains

  !> Driver for the integration in grids
  module subroutine intgrid_driver(line)
    use hirshfeld, only: hirsh_option
    use systemmod, only: sy, itype_mpoles
    use global, only: eval_next, dunit0, iunit, abort_requested
    use tools_io, only: ferror, faterr, lgetword, equal, isexpression_or_word, uout,&
       isinteger, getword
    use types, only: basindat, int_result

    character*(*), intent(in) :: line

    character(len=:), allocatable :: word, jsonfile, errmsg
    integer :: i, idum, idum2, imtype
    integer :: lp, lp2
    logical :: ok, nonnm, noatoms, setdocelatom
    real*8 :: ratom_def
    type(int_result), allocatable :: res(:)
    type(basindat) :: bas

    ! only grids
    call intgrid_check(sy,errmsg)
    if (len(errmsg) > 0) then
       call ferror("intgrid_driver",errmsg,faterr,line,syntax=.true.)
       return
    end if

    ! method and header
    lp = 1
    word = lgetword(line,lp)
    if (equal(word,"yt")) then
       imtype = imtype_yt
    elseif (equal(word,"bader")) then
       imtype = imtype_bader
    elseif (equal(word,"isosurface")) then
       imtype = imtype_isosurface
    elseif (equal(word,"hirshfeld")) then
       imtype = imtype_hirshfeld
    elseif (equal(word,"voronoi")) then
       imtype = imtype_voronoi
    else
       call ferror("intgrid_driver","wrong method",faterr,line,syntax=.true.)
       return
    endif
    call intgrid_init(sy,bas,imtype)
    if (bas%imtype == imtype_isosurface) then
       word = lgetword(line,lp)
       if (equal(word,'higher')) then
          bas%higher = .true.
       elseif (equal(word,'lower')) then
          bas%higher = .false.
       else
          call ferror("intgrid_driver","ISOSURFACE must be followed by HIGHER or LOWER",faterr,line,syntax=.true.)
          return
       end if
       ok = eval_next(bas%isov,line,lp)
       if (.not.ok) then
          call ferror("intgrid_driver","ISOSURFACE HIGHER/LOWER must be followed by the contour value",faterr,line,syntax=.true.)
          return
       end if
    end if

    ! parse the input
    jsonfile = ""
    ratom_def = ratom_def0
    nonnm = .true.
    noatoms = .false.
    setdocelatom = .false.
    bas%docelatom = .false.
    do while(.true.)
       word = lgetword(line,lp)
       if (bas%imtype == imtype_hirshfeld) then
          call hirsh_option(word,line,lp,bas%hirsh_iter,bas%hirsh_tol,bas%hirsh_maxit,ok)
          if (ok) cycle
       end if
       if (equal(word,"nnm") .and. (bas%imtype == imtype_bader .or. bas%imtype == imtype_yt)) then
          nonnm = .false.
       elseif (equal(word,"noatoms") .and. (bas%imtype == imtype_bader .or. bas%imtype == imtype_yt)) then
          noatoms = .true.
       elseif (equal(word,"ratom") .and. (bas%imtype == imtype_bader .or. bas%imtype == imtype_yt)) then
          nonnm = .false.
          ok = eval_next(ratom_def,line,lp)
          if (.not.ok) then
             call ferror("intgrid_driver","wrong RATOM keyword",faterr,line,syntax=.true.)
             return
          end if
          ratom_def = ratom_def / dunit0(iunit)
       elseif (equal(word,"wcube") .and. bas%imtype /= imtype_voronoi) then
          bas%wcube = .true.
       elseif (equal(word,"basins") .and. bas%imtype /= imtype_hirshfeld) then
          lp2 = lp
          word = lgetword(line,lp)
          if (equal(word,"obj")) then
             bas%basinfmt = "obj"
          elseif (equal(word,"ply")) then
             bas%basinfmt = "ply"
          elseif (equal(word,"off")) then
             bas%basinfmt = "off"
          else
             lp = lp2
             bas%basinfmt = "obj"
          end if
          ok = isinteger(bas%ndrawbasin,line,lp)
          if (.not.ok) &
             bas%ndrawbasin = 0
       elseif (equal(word,"discard") .and.&
          (bas%imtype == imtype_bader .or. bas%imtype == imtype_yt .or. bas%imtype == imtype_isosurface)) then
          ok = isexpression_or_word(bas%expr,line,lp)
          if (.not. ok) then
             call ferror("intgrid_driver","wrong DISCARD keyword",faterr,line,syntax=.true.)
             return
          end if
       elseif (equal(word,"only") .and. (bas%imtype /= imtype_isosurface)) then
          setdocelatom = .true.
          do while (.true.)
             lp2 = lp
             ok = isinteger(idum,line,lp)
             if (.not.ok) then
                lp = lp2
                exit
             end if
             if (idum < 0 .or. idum > sy%f(sy%iref)%ncpcel) then
                call ferror("intgrid_driver","Invalid complete CP list nuclear ID",faterr,line,syntax=.true.)
                return
             end if
             bas%docelatom(idum) = .true.
          end do
       elseif (equal(word,"only_range") .and. (bas%imtype /= imtype_isosurface)) then
          setdocelatom = .true.
          ok = isinteger(idum,line,lp)
          ok = ok .and. isinteger(idum2,line,lp)
          if (.not.ok) then
             call ferror("intgrid_driver","Invalid syntax in ONLY_RANGE",faterr,line,syntax=.true.)
             return
          end if
          if (idum < 0 .or. idum > sy%f(sy%iref)%ncpcel .or. idum2 < 0 .or. idum2 > sy%f(sy%iref)%ncpcel) then
             call ferror("intgrid_driver","Invalid complete CP list nuclear ID",faterr,line,syntax=.true.)
             return
          end if
          do i = idum, idum2
             bas%docelatom(i) = .true.
          end do
       elseif (equal(word,"json") .and. (bas%imtype /= imtype_isosurface)) then
          jsonfile = getword(line,lp)
          if (len_trim(jsonfile) == 0) then
             call ferror("intgrid_driver","Invalid JSON file",faterr,line,syntax=.true.)
             return
          end if
       elseif (len_trim(word) > 0) then
          call ferror("intgrid_driver","Unknown extra keyword: " // word,faterr,line,syntax=.true.)
          return
       else
          exit
       end if
    end do
    if (.not.setdocelatom) then
       bas%docelatom = .true.
    end if

    ! distance for atom assignment
    if (noatoms) then
       bas%atexist = .false.
       bas%ratom = ratom_def
    elseif (nonnm) then
       bas%atexist = .true.
       bas%ratom = ratom_all
    else
       bas%atexist = .true.
       bas%ratom = ratom_def
    end if

    ! the hirshfeld integration does not calculate multipoles (it
    ! leaves them out)
    if (bas%imtype == imtype_hirshfeld) then
       if (any(sy%propi(1:sy%npropi)%used .and. sy%propi(1:sy%npropi)%itype == itype_mpoles)) then
          call ferror("intgrid_driver","multipoles not implemented with hirshfeld",faterr,line,syntax=.true.)
          return
       end if
    end if

    ! run the integration
    call intgrid_compute(sy,bas,res,errmsg)
    if (abort_requested) return
    if (len(errmsg) > 0) then
       call ferror("intgrid_driver",errmsg,faterr,line,syntax=.true.)
       return
    end if

    ! header for integration output
    write (uout,*)
    call int_output_header(bas,res)

    ! output integrated scalar field properties
    call int_output_fields(bas,res)

    ! output multipoles
    call int_output_multipoles(bas,res)

    ! output localization and delocalization indices
    call int_output_deloc(bas,res)

    ! output hirshfeld overlap populations
    call int_output_hirshfeld_overlap(bas,res)

    ! write the json file
    if (len(jsonfile) > 0) then
       call int_output_json(jsonfile,bas,res,errmsg)
       if (len(errmsg) > 0) then
          call ferror("intgrid_driver",errmsg,faterr)
          return
       end if
    end if

    ! clean up
    deallocate(res)

  end subroutine intgrid_driver

  !> Set the options in bas to the defaults of a grid integration of
  !> type imtype (imtype_*) in system s: all the atoms are integrated,
  !> the maxima are assigned to the nearest atom, and no files are
  !> written. The reference field of s must be a valid field.
  module subroutine intgrid_init(s,bas,imtype)
    use hirshfeld, only: hirsh_tol_def, hirsh_maxit_def
    use systemmod, only: system
    use types, only: basindat
    type(system), intent(in) :: s
    type(basindat), intent(out) :: bas
    integer, intent(in) :: imtype

    bas%imtype = imtype
    bas%atexist = .true.
    bas%ratom = ratom_all
    bas%ndrawbasin = -1
    bas%basinfmt = "obj"
    bas%expr = ""
    bas%wcube = .false.
    allocate(bas%docelatom(0:s%f(s%iref)%ncpcel))
    bas%docelatom = .true.
    bas%hirsh_iter = .false.
    bas%hirsh_tol = hirsh_tol_def
    bas%hirsh_maxit = hirsh_maxit_def
    bas%higher = .true.
    bas%isov = 0d0
    bas%n = 0
    bas%nattr = 0

  end subroutine intgrid_init

  !> Run a grid integration (YT, BADER, isosurface, Hirshfeld or
  !> Voronoi) in system s. The basins are those of the reference field
  !> of s, which must be a grid, and the integrated properties are
  !> those in its list of integrable properties. On input, bas has the
  !> method and its options (see intgrid_init for the defaults). On
  !> output, bas has the attractors and the assignment of the grid
  !> nodes to them, and res(1:npropi) the integrated properties; the
  !> results of a previous run in bas are discarded. The progress of
  !> the calculation is written to uout. If the calculation cannot be
  !> run or fails, return a non-empty errmsg. If it is cancelled
  !> (abort_requested), return with incomplete results. The weight
  !> cubes (bas%wcube) and the basin plots (bas%ndrawbasin) are
  !> written to files named after the root and stop the program if
  !> they cannot be written.
  module subroutine intgrid_compute(s,bas,res,errmsg)
    use citations, only: cite_print, cite_bader_2006, cite_bader_2007, cite_bader_2009, cite_yt_2011
    use hirshfeld, only: hirsh_grid, voronoi_grid
    use bader, only: bader_integrate
    use yt, only: yt_integrate, yt_isosurface, ytdata_clean
    use systemmod, only: system
    use global, only: iunit, iunitname0, dunit0, abort_requested
    use tools_io, only: uout, string
    use types, only: basindat, int_result
    type(system), intent(inout) :: s
    type(basindat), intent(inout) :: bas
    type(int_result), allocatable, intent(out) :: res(:)
    character(len=:), allocatable, intent(out) :: errmsg

    real*8, allocatable :: faux(:,:,:)
    integer :: lspan(3)

    ! discard the results of a previous run
    call ytdata_clean(bas%yt)
    bas%nattr = 0
    bas%nfar = 0
    if (allocated(bas%far)) deallocate(bas%far)
    if (allocated(bas%f)) deallocate(bas%f)
    if (allocated(bas%xattr)) deallocate(bas%xattr)
    if (allocated(bas%idg)) deallocate(bas%idg)
    if (allocated(bas%icp)) deallocate(bas%icp)

    ! check the system and the options
    if (.not.allocated(bas%expr)) bas%expr = ""
    call intgrid_check(s,errmsg)
    if (len(errmsg) > 0) return
    if (bas%imtype /= imtype_bader .and. bas%imtype /= imtype_yt .and.&
       bas%imtype /= imtype_isosurface .and. bas%imtype /= imtype_hirshfeld .and.&
       bas%imtype /= imtype_voronoi) then
       errmsg = "unknown grid integration method"
       return
    end if
    if (.not.allocated(bas%docelatom)) then
       errmsg = "the list of atoms to integrate is not set"
       return
    end if
    if (lbound(bas%docelatom,1) /= 0 .or. ubound(bas%docelatom,1) < s%f(s%iref)%ncpcel) then
       errmsg = "the list of atoms to integrate is not consistent with the reference field"
       return
    end if
    if (.not.bas%atexist .and. (bas%imtype == imtype_hirshfeld .or. bas%imtype == imtype_voronoi)) then
       errmsg = "the attractors of a Hirshfeld or Voronoi integration are the atoms"
       return
    end if

    ! number of grid points
    bas%n = s%f(s%iref)%grid%n

    ! without non-nuclear maxima, note the maxima that are far from
    ! the atom they are given to
    bas%rfar = huge(1d0)
    if (bas%atexist .and. bas%ratom >= ratom_all) bas%rfar = ratom_def0

    ! prepare the array for the basin field
    allocate(bas%f(bas%n(1),bas%n(2),bas%n(3)))
    if (s%f(s%iref)%usecore .and. (bas%imtype == imtype_yt .or. bas%imtype == imtype_bader)) then
       ! yt,bader with usecore -> augment with core
       call s%c%promolecular_array3(faux,s%f(s%iref)%grid%n,s%f(s%iref)%zpsp)
       if (abort_requested) then
          call cleanup()
          return
       end if
       bas%f = s%f(s%iref)%grid%f + faux
    elseif (bas%imtype == imtype_isosurface .and..not.bas%higher) then
       ! isosurface lower -> minus the reference field and minus the
       ! contour value, which is restored after the integration
       bas%f = -s%f(s%iref)%grid%f
       bas%isov = -bas%isov
    elseif (bas%imtype == imtype_hirshfeld) then
       ! hirshfeld -> the promolecular density, calculated in
       ! intgrid_hirshfeld_fields
       continue
    else
       ! rest -> reference field
       bas%f = s%f(s%iref)%grid%f
    end if

    ! call the integration method
    if (bas%imtype == imtype_bader) then
       write (uout,'("* Henkelman et al. integration ")')
       call cite_print((/cite_bader_2006,cite_bader_2007,cite_bader_2009/))
       write (uout,'("+ Distance for atomic assignment (",A,"): ",A)') iunitname0(iunit),&
          string(max(bas%ratom,0d0),'e',decimal=4)
       if (len_trim(bas%expr) > 0) &
          write (uout,'("+ Discard attractor expression: ",A)') trim(bas%expr)
       call bader_integrate(s,bas,s%iref,errmsg)
    elseif (bas%imtype == imtype_yt) then
       write (uout,'("* Yu-Trinkle integration ")')
       call cite_print((/cite_yt_2011/))
       write (uout,'("+ Distance for atomic assignment (",A,"): ",A)') iunitname0(iunit),&
          string(max(bas%ratom,0d0),'e',decimal=4)
       if (len_trim(bas%expr) > 0) &
          write (uout,'("+ Discard attractor expression: ",A)') trim(bas%expr)
       call yt_integrate(s,bas,errmsg)
    elseif (bas%imtype == imtype_isosurface) then
       write (uout,'("* Isosurface integration ")')
       if (bas%higher) then
          write (uout,'("+ Integrated regions with reference field HIGHER than ",A)') string(bas%isov,'e',8,4)
       else
          write (uout,'("+ Integrated regions with reference field LOWER than ",A)') string(-bas%isov,'e',8,4)
       end if
       if (len_trim(bas%expr) > 0) &
          write (uout,'("+ Discard expression: ",A)') trim(bas%expr)
       call yt_isosurface(s,bas,errmsg)
       if (.not.bas%higher) bas%isov = -bas%isov
    elseif (bas%imtype == imtype_hirshfeld) then
       write (uout,'("* Hirshfeld integration ")')
       call hirsh_grid(s,bas)
    elseif (bas%imtype == imtype_voronoi) then
       write (uout,'("* Voronoi integration ")')
       call voronoi_grid(s,bas)
    endif
    if (abort_requested .or. len(errmsg) > 0) then
       call cleanup()
       return
    end if
    if (bas%imtype == imtype_bader) then
       write (uout,'("+ Attractors in BADER: ",A)') string(bas%nattr)
    elseif (bas%imtype == imtype_yt) then
       write (uout,'("+ Attractors in YT: ",A)') string(bas%nattr)
    end if

    ! Reorder the attractors
    call int_reorder_gridout(s%f(s%iref),bas)
    if (bas%imtype == imtype_yt .or. bas%imtype == imtype_bader) then
       write (uout,'("+ Attractors after reordering: ",A)') string(bas%nattr)
       call far_maxima()
       write (uout,*)
    end if

    ! Write weight cubes (hirshfeld: after the promolecular density)
    if (bas%imtype /= imtype_hirshfeld) call int_cubew(s,bas)

    ! Basins plotting
    call int_gridbasins(s,bas)

    ! Prepare for the calculation of properties
    allocate(res(s%npropi))
    write (uout,'("+ Integrating atomic properties"/)')

    ! Integrate scalar fields and multipoles
    if (bas%imtype == imtype_hirshfeld) then
       call intgrid_hirshfeld_fields(s,bas,res,lspan)
    else
       call intgrid_fields(s,bas,res)
    end if
    if (abort_requested) then
       call cleanup()
       return
    end if
    if (bas%imtype == imtype_hirshfeld) call int_cubew(s,bas)

    ! localization and delocalization indices
    if (bas%imtype == imtype_bader .or. bas%imtype == imtype_yt) then
       call intgrid_deloc(s,bas,res)
    elseif (bas%imtype == imtype_hirshfeld) then
       call intgrid_hirshfeld_overlap(s,bas,res,lspan)
    end if

    ! clean up
    call cleanup()

  contains
    !> Sort the maxima that were given to an atom from farther than
    !> bas%rfar (the far maxima, bas%far) by decreasing value of the
    !> field, the equal ones in the order they were found, and write
    !> the ones with the highest values to the output.
    subroutine far_maxima()
      use tools, only: mergesort
      use tools_io, only: ioj_center, ioj_left
      use types, only: farmax

      integer, parameter :: mshow = 10 ! write at most this many

      integer :: i, j, n
      integer, allocatable :: io(:)
      type(farmax), allocatable :: aux(:)
      real*8 :: x(3)

      n = bas%nfar
      if (n == 0) return
      allocate(io(n),aux(n))
      do i = 1, n
         io(i) = i
      end do
      call mergesort(-bas%far(1:n)%f,io,1,n)
      aux = bas%far(io)
      call move_alloc(aux,bas%far)

      write (uout,'("+ Maxima farther than ",A," ",A," from every atom, given to the nearest atom: ",A)') &
         string(bas%rfar*dunit0(iunit),'f',decimal=4), iunitname0(iunit), string(n)
      write (uout,'("  They may be non-nuclear maxima (NNM keyword). Highest field values:")')
      if (.not.s%c%ismolecule) then
         write (uout,'("# Position (cryst. coords.), field value (f), nearest atom and distance (d, ",A,")")') &
            iunitname0(iunit)
      else
         write (uout,'("# Position (",A,"), field value (f), nearest atom and distance (d, ",A,")")') &
            iunitname0(iunit), iunitname0(iunit)
      end if
      write (uout,'("#",3(A,1X),A,2X,A,1X,A)') string("x",12,ioj_center), string("y",12,ioj_center),&
         string("z",12,ioj_center), string("f",14,ioj_center), string("atom",11,ioj_center), string("d",10,ioj_center)
      do i = 1, min(n,mshow)
         if (.not.s%c%ismolecule) then
            x = bas%far(i)%x
         else
            x = (s%c%x2c(bas%far(i)%x) + s%c%molx0) * dunit0(iunit)
         end if
         write (uout,'(1X,3(A,1X),A,2X,A,1X,A,1X,A)') (string(x(j),'f',12,8,ioj_center),j=1,3),&
            string(bas%far(i)%f,'e',14,6,ioj_center), string(bas%far(i)%id,4,ioj_left),&
            string(s%c%spc(s%c%atcel(bas%far(i)%id)%is)%name,6,ioj_center),&
            string(bas%far(i)%d*dunit0(iunit),'f',10,4,ioj_center)
      end do

    end subroutine far_maxima

    !> Free the data for the YT weights and the basin field.
    subroutine cleanup()

      call ytdata_clean(bas%yt)
      if (allocated(bas%f)) deallocate(bas%f)

    end subroutine cleanup
  end subroutine intgrid_compute

  !> Check whether a grid integration can be run in system s: its
  !> reference field must be a grid that spans the cell and there must
  !> be at least one integrable property. If it cannot, return a non-empty errmsg.
  subroutine intgrid_check(s,errmsg)
    use systemmod, only: system
    use fieldmod, only: type_grid
    type(system), intent(in) :: s
    character(len=:), allocatable, intent(out) :: errmsg

    errmsg = ""
    if (.not.s%isinit) then
       errmsg = "system not initialized"
    elseif (.not.allocated(s%c)) then
       errmsg = "system does not have crystal"
    elseif (.not.s%goodfield(s%iref)) then
       errmsg = "reference field not initialized"
    elseif (s%f(s%iref)%type /= type_grid) then
       errmsg = "BADER/YT/ISOSURFACE/HIRSHFELD/VORONOI can only be used with grids"
    elseif (s%f(s%iref)%grid%partial) then
       errmsg = "the grid of the reference field must span the whole cell"
    elseif (s%npropi <= 0) then
       errmsg = "no integrable properties"
    end if

  end subroutine intgrid_check

  !> Do a radial numerical quadrature on the given ray, between the
  !> selected radii and return the properties. The r^2 factor is
  !> included.
  module subroutine int_radialquad(x,theta,phi,r0,rend,lprop,abserr,neval,iaserr,ierr)
    use systemmod, only: sy
    use quadpack, only: dqags, dqng, dqag
    use global, only: int_radquad_type, int_gauleg, int_radquad_nr, int_qags, &
       int_radquad_relerr, int_qng, int_radquad_abserr, int_qag, int_iasprec
    use tools_math, only: gauleg
    real*8, intent(in) :: x(3)  !< The center of the basin (cartesian coords)
    real*8, intent(in) :: theta !< Polar angle of the ray
    real*8, intent(in) :: phi   !< Azimuthal angle or the ray
    real*8, intent(in) :: r0    !< Left limit of the radial interval
    real*8, intent(in) :: rend  !< Right limit of the radial interval
    real*8, intent(out) :: lprop(sy%npropi) !< The integrated properties
    real*8, intent(out) :: abserr !< Estimated absolute error
    integer, intent(out) :: neval !< Number of evaluations of grdall
    real*8, intent(out) :: iaserr(sy%npropi) !< Estimated IAS precision error
    integer, intent(out) :: ierr

    integer :: k, isign
    real*8 :: unit(3), xaux(3), r1, r2
    real*8, dimension(sy%npropi) :: atprop
    integer :: ier
    ! quadpack internals
    integer, parameter :: limit = 10000
    integer, parameter :: lenw = 4*limit
    integer :: iwork(limit)
    real*8 :: work(lenw)
    integer :: last, key
    ! radial integration
    real*8, allocatable :: rpoints(:), rweights(:)

    unit = (/ sin(theta) * cos(phi),&
              sin(theta) * sin(phi),&
              cos(theta) /)
    ierr = 0

    if (rend > r0) then
       r1 = r0
       r2 = rend
       isign = 1
    else
       r1 = rend
       r2 = r0
       isign = -1
    end if

    select case(INT_radquad_type)
    case (INT_gauleg)
       ! allocate and set radial nodes
       allocate(rpoints(INT_radquad_nr),rweights(INT_radquad_nr))
       call gauleg(r1,r2,rpoints,rweights,INT_radquad_nr)

       ! do the quadrature
       lprop = 0d0
       do k = 1, INT_radquad_nr
          xaux = x + rpoints(k) * unit
          call sy%grdall(xaux,atprop)
          lprop = lprop + rpoints(k)**2 * rweights(k) * atprop
       end do
       lprop = lprop * isign
       abserr = 0d0
       neval = INT_radquad_nr

       ! deallocate
       deallocate(rpoints,rweights)

    case (INT_qags)
       call dqags(quadpack_f,unit,x,r0,rend,INT_radquad_abserr,&
          INT_radquad_relerr,lprop,abserr,neval,&
          ier,limit,lenw,last,iwork,work)
       ierr = max(ierr,ier)

    case (INT_qng)
       call dqng(quadpack_f,unit,x,r0,rend,INT_radquad_abserr,&
          INT_radquad_relerr,lprop,abserr,neval,ier)
       ierr = max(ierr,ier)

    case (INT_qag)
       if (INT_radquad_nr >= 30) then
          key = 6
       else if (INT_radquad_nr >= 25) then
          key = 5
       else if (INT_radquad_nr >= 20) then
          key = 4
       else if (INT_radquad_nr >= 15) then
          key = 3
       else if (INT_radquad_nr >= 10) then
          key = 2
       else
          key = 1
       end if
       call dqag(quadpack_f,unit,x,r0,rend,INT_radquad_abserr,&
          INT_radquad_relerr,key,lprop,abserr,neval,&
          ier,limit,lenw,last,iwork,work)
       ierr = max(ierr,ier)
    end select

    ! IAS precision error
    xaux = x + rend * unit
    call sy%grdall(xaux,atprop)
    iaserr = abs(atprop * rend**2 * INT_iasprec)
    neval = neval + 1

  end subroutine int_radialquad

  !> Sum the gauss-legendre 2d (ntheta * nphi) quadrature. The srf
  !> minisurface contains the rays generated by gauleg_nodes, with
  !> radii corresponding to the IAS. ntheta and nphi. The resulting
  !> integrated properties are returned in the lprop vector. abserr is
  !> the integrated error of the radial quadrature. iaserr is the error
  !> caused by IAS inaccuracies.  neval is the number of evaluations of
  !> grdall used. rbeta is a reference radius (beta-sphere).
  module subroutine gauleg_mquad(srf,ntheta,nphi,rbeta,lprop,abserr,neval,iaserr)
    use global, only: abort_poll
    use systemmod, only: sy
    use surface, only: minisurf
    use tools_math, only: gauleg
    use tools_io, only: ferror, warning, uout
    use param, only: pi
    type(minisurf), intent(inout) :: srf !< Surface representing the basin
    integer, intent(in) :: ntheta !< Number of polar points
    integer, intent(in) :: nphi   !< Number of azimuthal points
    real*8, intent(in) :: rbeta   !< Beta-spehre radius
    real*8, intent(out) :: lprop(sy%npropi) !< Properties vector
    real*8, intent(out) :: abserr !< Integrated radial quad. error
    integer, intent(out) :: neval !< Number of evaluations
    real*8, intent(out) :: iaserr(sy%npropi) !< Integrated IAS precision error

    integer :: i, j, v, leval
    real*8 :: rprop(sy%npropi)
    real*8 :: rerr, riaserr(sy%npropi)
    integer :: realnphi, ierr, err, vidx(ntheta,nphi+1)
    ! Sums of the rays with the same polar angle
    real*8, allocatable :: pprop(:,:), piaserr(:,:), perr(:)
    integer, allocatable :: nneval(:), lerr(:)
    ! Nodes and weights
    real*8, allocatable, dimension(:) :: tpoints
    real*8, allocatable, dimension(:) :: tweights
    real*8, allocatable, dimension(:) :: ppoints
    real*8, allocatable, dimension(:) :: pweights

    allocate(tpoints(ntheta),tweights(ntheta))
    allocate(ppoints(nphi+1),pweights(nphi+1))
    ppoints = 0d0
    pweights = 0d0

    ! initialize
    neval = 0
    lprop = 0d0
    abserr = 0d0
    iaserr = 0d0
    err = 0

    ! set theta-nodes
    call gauleg(0d0,pi,tpoints,tweights,ntheta)

    ! fill idx array
    v = 0
    do i = 1, ntheta
       do j = 1, int(nphi*abs(sin(tpoints(i))))+1
          v = v + 1
          vidx(i,j) = v
       end do
    end do

    allocate(pprop(sy%npropi,ntheta),piaserr(sy%npropi,ntheta),perr(ntheta))
    allocate(nneval(ntheta),lerr(ntheta))
    pprop = 0d0
    piaserr = 0d0
    perr = 0d0
    nneval = 0
    lerr = 0
    !$omp parallel do private(realnphi,v,rprop,rerr,leval,riaserr,ierr) &
    !$omp firstprivate(ppoints,pweights) schedule(dynamic)
    do i = 1, ntheta
       ! a cancelled calculation (the GUI): the caller stops
       if (abort_poll()) cycle
       realnphi = int(nphi*abs(sin(tpoints(i))))+1
       call gauleg(0d0,2d0*pi,ppoints,pweights,realnphi)
       do j = 1, realnphi
          v = vidx(i,j)
          call int_radialquad(srf%n,srf%th(v),srf%ph(v),rbeta,srf%r(v),&
             rprop,rerr,leval,riaserr,ierr)
          pprop(:,i) = pprop(:,i) + rprop * pweights(j)
          perr(i) = perr(i) + rerr * pweights(j)
          piaserr(:,i) = piaserr(:,i) + riaserr * pweights(j)
          nneval(i) = nneval(i) + leval
          lerr(i) = max(lerr(i),ierr)
       end do
    end do
    !$omp end parallel do

    ! sum over the polar angle, in order: the result does not depend
    ! on the number of threads
    do i = 1, ntheta
       lprop = lprop + sin(tpoints(i)) * tweights(i) * pprop(:,i)
       iaserr = iaserr + sin(tpoints(i)) * tweights(i) * piaserr(:,i)
       abserr = abserr + sin(tpoints(i)) * tweights(i) * perr(i)
       neval = neval + nneval(i)
       err = max(err,lerr(i))
    end do
    deallocate(tpoints,tweights,ppoints,pweights)

    if (err /= 0) then
       call ferror('gauleg_mquad','Radial integration had non-zero error code',warning)
       write (uout,'(a,I2)') " ier = ", err
       write (uout,'(a)') " Check the routine documentation for more info."
    end if

  end subroutine gauleg_mquad

  !> Sum the Lebedev 2d quadrature with npts points. The srf
  !> minisurface contains the rays generated by lebedev_nodes, with
  !> radii corresponding to the IAS. ntheta and nphi. The resulting
  !> integrated properties are returned in the lprop vector. abserr is
  !> the integrated error of the radial quadrature. iaserr is the error
  !> caused by IAS inaccuracies.  neval is the number of evaluations of
  !> grdall used. rbeta is a reference radius (beta-sphere).
  module subroutine lebedev_mquad(srf,npts,rbeta,lprop,abserr,neval,iaserr)
    use global, only: abort_poll
    use systemmod, only: sy
    use surface, only: minisurf
    use tools_math, only: select_lebedev
    use tools_io, only: uout, ferror, warning
    type(minisurf), intent(inout) :: srf !< Surface representing the basin
    integer, intent(in) :: npts   !< Number of points
    real*8, intent(in) :: rbeta   !< Beta-spehre radius
    real*8, intent(out) :: lprop(sy%npropi) !< Properties vector
    real*8, intent(out) :: abserr !< Integrated radial quad. error
    integer, intent(out) :: neval !< Number of evaluations
    real*8, intent(out) :: iaserr(sy%npropi) !< Integrated IAS precision error

    integer :: i
    integer :: err
    ! Integrals along each ray
    real*8, allocatable :: rprop(:,:), riaserr(:,:), rerr(:)
    integer, allocatable :: leval(:), ierr(:)
    ! Nodes and weights
    real*8 :: xleb(5810)
    real*8 :: yleb(5810)
    real*8 :: zleb(5810)
    real*8 :: wleb(5810)

    call select_lebedev(npts,xleb,yleb,zleb,wleb)

    neval = 0
    lprop = 0d0
    abserr = 0d0
    iaserr = 0d0
    err = 0

    allocate(rprop(sy%npropi,npts),riaserr(sy%npropi,npts),rerr(npts),leval(npts),ierr(npts))
    rprop = 0d0
    riaserr = 0d0
    rerr = 0d0
    leval = 0
    ierr = 0
    !$omp parallel do
    do i = 1, npts
       ! a cancelled calculation (the GUI): the caller stops
       if (abort_poll()) cycle
       call int_radialquad(srf%n,srf%th(i),srf%ph(i),rbeta,srf%r(i),&
          rprop(:,i),rerr(i),leval(i),riaserr(:,i),ierr(i))
    end do
    !$omp end parallel do

    ! sum over the rays, in order: the result does not depend on the
    ! number of threads
    do i = 1, npts
       lprop = lprop + rprop(:,i) * wleb(i)
       iaserr = iaserr + riaserr(:,i) * wleb(i)
       abserr = abserr + rerr(i) * wleb(i)
       neval = neval + leval(i)
       err = max(err,ierr(i))
    end do

    if (err /= 0) then
       call ferror('lebedev_mquad','Radial integration had non-zero error code',warning)
       write (uout,'(a,I2)') " ier = ", err
       write (uout,'(a)') " Check the routine documentation for more info."
    end if

  end subroutine lebedev_mquad

  !xx! private procedures

  !> Write the header for the integration results section to the output. Includes
  !> a list of properties integrated in the basins. bas = integration driver
  !> data, res(1:npropi) = results. If nomol0, prevent the output of molecular
  !> properties. If usesym0, use multiplicities.
  module subroutine int_output_header(bas,res,nomol0,usesym0)
    use systemmod, only: sy, itype_v, itype_expr, itype_mpoles, itype_names,&
       itype_deloc_psink, itype_deloc_wnr
    use global, only: iunitname0, iunit, dunit0
    use tools_io, only: uout, string, ioj_left, ioj_center, ioj_right
    use types, only: basindat, int_result
    type(basindat), intent(in) :: bas
    type(int_result), intent(in) :: res(:)
    logical, intent(in), optional :: nomol0
    logical, intent(in), optional :: usesym0

    integer :: i, j, k, fid, id(3)
    character(len=:), allocatable :: saux, label, cini, itaux
    character(len=:), allocatable :: sncp, scp, sname, sz, smult
    real*8 :: x(3), xcm(3)
    integer, allocatable :: idxmol(:,:)
    logical :: nomol, usesym

    nomol = .false.
    if (present(nomol0)) nomol = nomol0
    usesym = .false.
    if (present(usesym0)) usesym = usesym0

    ! List of integrable properties accepted/rejected and why some
    ! were rejected
    if (bas%imtype == imtype_isosurface) then
       write (uout,'("* List of properties integrated in the isosurface regions")')
    elseif (bas%imtype == imtype_hirshfeld .or. bas%imtype == imtype_voronoi) then
       write (uout,'("* List of integrated atomic properties")')
    else
       write (uout,'("* List of properties integrated in the attractor basins")')
    end if
    write (uout,'("+ The ""Label"" entries will be used to identify the integrable property")')
    write (uout,'("  in the tables of integrated atomic properties. The entries with")')
    write (uout,'("  an ""x"" will not be integrated.")')
    write (uout,'("# id    Label      fid  Field       Additional")')
    do i = 1, sy%npropi
       fid = sy%propi_field(i)
       if (.not.res(i)%done) then
          label = "--inactive--"
          cini = "x "
          if (len_trim(res(i)%reason) > 0) then
             saux = "Reason: " // string(res(i)%reason)
          else
             saux = ""
          end if
       else
          label = sy%propi(i)%prop_name
          cini = "  "
       end if
       if (sy%propi(i)%itype == itype_v) then
          if (res(i)%done) saux = ""
          itaux = "--"
       elseif (sy%propi(i)%itype == itype_expr) then
          if (res(i)%done) saux = "expr = " // string(sy%propi(i)%expr)
          itaux = "--"
       elseif (sy%propi(i)%itype == itype_mpoles) then
          if (res(i)%done) saux = "Lmax = " // string(sy%propi(i)%lmax)
          itaux = string(fid)
       elseif (sy%propi(i)%itype == itype_deloc_wnr .or. sy%propi(i)%itype == itype_deloc_psink) then
          if (res(i)%done .and. sy%propi(i)%di3) then
             if (sy%propi(i)%di3_atom1 < 0 .or. sy%propi(i)%di3_atom1 > bas%nattr) then
                saux = " 3-center indices calculated "
             elseif (sy%propi(i)%di3_atom2(1) < 0 .or. sy%propi(i)%di3_atom2(1) > bas%nattr) then
                saux = " 3-center indices calculated for attractor " // string(sy%propi(i)%di3_atom1) // " "
             else
                saux = " 3-center indices calculated for attractor pair " // string(sy%propi(i)%di3_atom1) //&
                   "," // string(sy%propi(i)%di3_atom2(1)) // "+(" //&
                   string(sy%propi(i)%di3_atom2(2)) // "," //&
                   string(sy%propi(i)%di3_atom2(3)) // "," //&
                   string(sy%propi(i)%di3_atom2(4)) // ") "
             end if
          end if
          itaux = string(fid)
       else
          if (res(i)%done) saux = ""
          itaux = string(fid)
       end if

       write (uout,'(A2,99(A," "))') cini, string(i,4,ioj_left), string(label,12,ioj_center), &
          string(itaux,2,ioj_right), string(itype_names(sy%propi(i)%itype),12,ioj_left),&
          string(saux)
    end do
    write (uout,*)

    ! key
    write (uout,'("* Key for the interpretation of table headings")')
    if (bas%imtype == imtype_isosurface) then
       write (uout,'("# Id = isosurface identifier")')
       if (bas%higher) then
          write (uout,'("# Position = region maximum position")')
          write (uout,'("# Field = value of the reference field at the maximum")')
       else
          write (uout,'("# Position = region minimum position")')
          write (uout,'("# Field = value of the reference field at the minimum")')
       end if
       write (uout,'("# Volume = volume of the isosurface region.")')
       write (uout,'("# Pop (population) = the reference field integrated in the isosurface region.")')
       write (uout,'("# Lap = Laplacian of the reference field integrated in the isosurface region.")')
       write (uout,'("# $xxx = field xxx integrated in the isosurface region.")')
    else
       write (uout,'("# Id = attractor identifier")')
       write (uout,'("# cp/at = critical point/atom from the complete CP/atom list")')
       write (uout,'("# (lvec) = lattice translation from CP/atom to the main cell''s representative")')
       write (uout,'("# ncp/nat = critical point/atom from the non-equivalent CP/atom list")')
       write (uout,'("# Name = atomic name")')
       write (uout,'("# Z = atomic number")')
       write (uout,'("# Position = attractor position")')
       write (uout,'("# Mol = molecule identifier (see corresponding table above)")')
       write (uout,'("# Volume = volume of the reference field basins.")')
       write (uout,'("# Pop (population) = the reference field integrated in its own basins.")')
       write (uout,'("# Lap = Laplacian of the reference field integrated in the reference field basins.")')
       write (uout,'("# $xxx = field xxx integrated in the basins of the reference field.")')
    end if
    write (uout,*)

    if (bas%imtype == imtype_isosurface) then
       ! isosurface output
       if (bas%higher) then
          write (uout,'("* List of isosurface regions and associated maxima")')
       else
          write (uout,'("* List of isosurface regions and associated minima")')
       end if
       if (.not.sy%c%ismolecule) then
          write (uout,'("# Id           Position (cryst.)                 Field")')
       else
          write (uout,'("# Id           Position (",A,")                  Field")') iunitname0(iunit)
       endif
       do i = 1, bas%nattr
          if (.not.sy%c%ismolecule) then
             x = bas%xattr(:,i)
          else
             x = (sy%c%x2c(bas%xattr(:,i)) + sy%c%molx0) * dunit0(iunit)
          endif
          id = nint(bas%xattr(:,i) * sy%f(sy%iref)%grid%n)
          id = modulo(id,sy%f(sy%iref)%grid%n) + 1
          write (uout,'("  ",99(A," "))') string(i,4,ioj_left), (string(x(j),'f',12,7,4),j=1,3), &
             string(sy%f(sy%iref)%grid%f(id(1),id(2),id(3)),'e',14,7)
       end do
       write (uout,*)
    else
       ! YT/BADER/HIRSHFELD/VORONOI output

       ! List of attractors and positions
       write (uout,'("* List of attractors integrated")')
       if (.not.sy%c%ismolecule) then
          write (uout,'("# Id   cp   ncp   Name  Z   mult           Position (cryst.) ")')
       else
          write (uout,'("# Id   cp   ncp   Name  Z   mult           Position (",A,") ")') iunitname0(iunit)
       endif
       do i = 1, bas%nattr
          call assign_strings(i,bas%icp(i),usesym,scp,sncp,sname,smult,sz)
          if (.not.sy%c%ismolecule) then
             x = bas%xattr(:,i)
          else
             x = (sy%c%x2c(bas%xattr(:,i)) + sy%c%molx0) * dunit0(iunit)
          endif
          write (uout,'("  ",99(A," "))') string(i,4,ioj_left), scp, sncp, sname, sz, &
             smult, (string(x(j),'f',12,7,4),j=1,3)
       end do
       write (uout,*)

       ! List of molecules and positions
       if (.not.nomol .and. .not.sy%c%ismolecule .and. all(sy%c%mol(1:sy%c%nmol)%discrete)) then
          allocate(idxmol(2,bas%nattr))
          ! Assign attractors to molecules
          idxmol = 0
          do i = 1, bas%nattr
             jlo: do j = 1, sy%c%nmol
                do k = 1, sy%c%mol(j)%nat
                   if (bas%icp(i) == sy%c%mol(j)%at(k)%cidx) then
                      idxmol(1,i) = j
                      idxmol(2,i) = k
                      exit jlo
                   end if
                end do
             end do jlo
          end do

          ! List of molecules and associated attractors
          write (uout,'("* List of molecules integrated")')
          write (uout,'("+ Id   at (lvec)   nat    Name  Z              Position (cryst.) ")')
          do i = 1, sy%c%nmol
             xcm = sy%c%mol(i)%cmass()
             xcm = sy%c%c2x(xcm)
             ! name the molecule
             write (uout,'("# Molecule ",A," with ",A," atoms at ",3(A," "))') string(i), &
                string(sy%c%mol(i)%nat), (string(xcm(j),'f',10,6,3),j=1,3)

             ! Atomic composition
             do j = 1, bas%nattr
                if (idxmol(1,j) /= i) cycle
                call assign_strings(j,bas%icp(j),usesym,scp,sncp,sname,smult,sz)
                x = sy%c%mol(idxmol(1,j))%at(idxmol(2,j))%x
                write (uout,'(A," ",A,"(",2(A," "),A,")"," ",99(A," "))') &
                   string(j,4,ioj_left), scp, (string(sy%c%mol(idxmol(1,j))%at(idxmol(2,j))%lvec(k),2,ioj_right),k=1,3),&
                   sncp, sname, sz, (string(x(k),'f',12,7,4),k=1,3)
             end do
          end do
          write (uout,*)
          deallocate(idxmol)
       end if
    end if

  end subroutine int_output_header

  !> Write to output the result of integrating scalar fields in the
  !> atomic basins. bas = integration driver data, res(1:npropi) =
  !> results. If nomol0, prevent the output of molecular
  !> properties. If usesym0, use multiplicities.
  module subroutine int_output_fields(bas,res,nomol0,usesym0)
    use systemmod, only: sy
    use tools_io, only: uout, string, ioj_left, ioj_center
    use types, only: basindat, int_result, out_field
    type(basindat), intent(in) :: bas
    type(int_result), intent(in) :: res(:)
    logical, intent(in), optional :: nomol0
    logical, intent(in), optional :: usesym0

    integer, parameter :: ncols = 5

    integer :: i, j, k
    integer :: ip, iplast, ipmax
    integer :: nacprop(ncols)
    real*8 :: sump(sy%npropi), xmult
    character(len=:), allocatable :: sncp, scp, sname, sz, smult
    integer, allocatable :: idxmol(:,:)
    logical :: nomol, usesym

    nomol = .false.
    if (present(nomol0)) nomol = nomol0
    usesym = .false.
    if (present(usesym0)) usesym = usesym0

    ! Integrated scalar fields, atomic properties
    if (bas%imtype == imtype_isosurface) then
       write (uout,'("* Integrated isosurface regions")')
    else
       write (uout,'("* Integrated atomic properties")')
    end if
    write (uout,'("# (See key above for interpretation of column headings.)")')
    iplast = 0
    do ip = 0, (count(res(1:sy%npropi)%outmode == out_field)-1)/ncols
       ! show only the properties that have been done
       nacprop = 0
       ipmax = 0
       do i = iplast+1, sy%npropi
          if (res(i)%done .and. res(i)%outmode == out_field) then
             ipmax = ipmax + 1
             nacprop(ipmax) = i
          end if
          if (ipmax == ncols) exit
       end do
       if (ipmax == 0) exit
       iplast = nacprop(ipmax)

       ! Table header for this set of properties
       write (uout,'("# Integrable properties ",A," to ",A)') string(nacprop(1)), string(nacprop(ipmax))
       if (bas%imtype == imtype_isosurface) then
          write (uout,'("# Id   ",5(A," "))') &
             (string(sy%propi(nacprop(j))%prop_name,15,ioj_center),j=1,ipmax)
       else
          write (uout,'("# Id   cp   ncp   Name  Z   mult ",5(A," "))') &
             (string(sy%propi(nacprop(j))%prop_name,15,ioj_center),j=1,ipmax)
       end if

       ! Table rows
       sump = 0d0
       do i = 1, bas%nattr
          if (.not.bas%docelatom(bas%icp(i))) cycle
          call assign_strings(i,bas%icp(i),usesym,scp,sncp,sname,smult,sz)
          if (bas%icp(i) > 0 .and. usesym) then
             xmult = sy%f(sy%iref)%cp(sy%f(sy%iref)%cpcel(bas%icp(i))%idx)%mult
          else
             xmult = 1
          endif
          ! add to the sum
          do j = 1, ipmax
             sump(nacprop(j)) = sump(nacprop(j)) + res(nacprop(j))%psum(i) * xmult
          end do
          ! table entry
          if (bas%imtype == imtype_isosurface) then
             write (uout,'("  ",99(A," "))') string(i,4,ioj_left),&
                (string(res(nacprop(j))%psum(i),'e',15,8,4),j=1,ipmax)
          else
             write (uout,'("  ",99(A," "))') string(i,4,ioj_left), scp, sncp, sname, sz, smult, &
                (string(res(nacprop(j))%psum(i),'e',15,8,4),j=1,ipmax)
          end if
       end do
       if (bas%imtype == imtype_isosurface) then
          write (uout,'(7("-"),99(A))') ("----------------",j=1,ipmax)
          write (uout,'("  Sum  ",99(A," "))') &
             (string(sump(nacprop(j)),'e',15,8,4),j=1,ipmax)
       else
          write (uout,'(32("-"),99(A))') ("----------------",j=1,ipmax)
          write (uout,'("  Sum                           ",99(A," "))') &
             (string(sump(nacprop(j)),'e',15,8,4),j=1,ipmax)
       end if
       write (uout,*)
    end do

    if (bas%imtype /= imtype_isosurface .and. .not.nomol .and. .not.sy%c%ismolecule .and.&
       all(sy%c%mol(1:sy%c%nmol)%discrete)) then
       allocate(idxmol(2,bas%nattr))
       ! Assign attractors to molecules
       idxmol = 0
       do i = 1, bas%nattr
          jlo: do j = 1, sy%c%nmol
             do k = 1, sy%c%mol(j)%nat
                if (bas%icp(i) == sy%c%mol(j)%at(k)%cidx) then
                   idxmol(1,i) = j
                   idxmol(2,i) = k
                   exit jlo
                end if
             end do
          end do jlo
       end do

       ! List of integrated properties in the molecules
       write (uout,'("* Integrated molecular properties")')
       write (uout,'("# (See key above for interpretation of column headings.)")')
       iplast = 0
       do ip = 0, (count(res(1:sy%npropi)%outmode == out_field)-1)/ncols
          ! show only the properties that have been done
          nacprop = 0
          ipmax = 0
          do i = iplast+1, sy%npropi
             if (res(i)%done .and. res(i)%outmode == out_field) then
                ipmax = ipmax + 1
                nacprop(ipmax) = i
             end if
             if (ipmax == ncols) exit
          end do
          if (ipmax == 0) exit
          iplast = nacprop(ipmax)

          ! Table header for this set of properties
          write (uout,'("# Integrable properties ",A," to ",A)') string(nacprop(1)), string(nacprop(ipmax))
          write (uout,'("# Mol ",5(A," "))') (string(sy%propi(nacprop(j))%prop_name,15,ioj_center),j=1,ipmax)

          ! Table rows
          do k = 1, sy%c%nmol+1
             if (k == sy%c%nmol+1 .and. all(idxmol > 0)) cycle
             sump = 0d0
             do i = 1, bas%nattr
                if (.not.bas%docelatom(bas%icp(i))) cycle
                if (idxmol(1,i) /= mod(k,sy%c%nmol+1)) cycle
                ! add to the sum
                if (bas%icp(i) > 0 .and. usesym) then
                   xmult = sy%f(sy%iref)%cp(sy%f(sy%iref)%cpcel(bas%icp(i))%idx)%mult
                else
                   xmult = 1
                endif
                do j = 1, ipmax
                   sump(nacprop(j)) = sump(nacprop(j)) + res(nacprop(j))%psum(i) * xmult
                end do
             end do
             ! table entry
             if (k < sy%c%nmol+1) then
                write (uout,'("  ",99(A," "))') string(k,4,ioj_left), (string(sump(nacprop(j)),'e',15,8,4),j=1,ipmax)
             else
                write (uout,'("  ",99(A," "))') "????", (string(sump(nacprop(j)),'e',15,8,4),j=1,ipmax)
             end if
          end do
          write (uout,*)
       end do
       deallocate(idxmol)
    end if

  end subroutine int_output_fields

  !> The attractors coming out of YT and BADER are not in order
  !> compatible with the crystal structure. Reorder them, including
  !> the weights of the YT. On output, gives the identity of the
  !> attractors (icp) in the complete CP list. bas contains the
  !> integration information. Others: just set up the icp array
  !> and exit.
  subroutine int_reorder_gridout(ff,bas)
    use fieldmod, only: field, type_grid
    use tools_io, only: ferror, faterr
    use types, only: realloc, basindat
    use param, only: icrd_crys
    type(field), intent(inout) :: ff
    type(basindat), intent(inout) :: bas

    integer :: i, j, i1, i2, i3
    integer, allocatable :: assigned(:), inew(:)
    integer :: nn, nid, nattr0
    real*8 :: dist
    real*8, allocatable :: xattr(:,:)

    if (ff%type /= type_grid) &
       call ferror("int_reorder_gridout","BADER/YT/ISOSURFACE/... can only be used with grids",faterr)

    if (bas%imtype == imtype_isosurface) then
       ! isosurfaces not associated to atoms
       if (allocated(bas%icp)) deallocate(bas%icp)
       allocate(bas%icp(bas%nattr))
       bas%icp = 0
       return
    elseif (bas%imtype == imtype_hirshfeld .or. bas%imtype == imtype_voronoi) then
       ! hirshfeld and voronoi always associated to atoms
       if (allocated(bas%icp)) deallocate(bas%icp)
       allocate(bas%icp(bas%nattr))
       do i = 1, bas%nattr
          bas%icp(i) = i
       end do
       return
    end if

    ! reorder the maxima and assign maxima to atoms according to ratom
    if (allocated(bas%icp)) deallocate(bas%icp)
    allocate(bas%icp(bas%nattr),xattr(3,bas%nattr),assigned(bas%nattr))
    bas%icp = 0
    assigned = 0
    nattr0 = bas%nattr
    ! assign attractors to atoms
    if (bas%atexist) then
       do i = 1, nattr0
          nid = ff%c%identify_atom(bas%xattr(:,i),icrd_crys,distmax=bas%ratom)
          if (nid > 0) then
             assigned(i) = nid
          else
             ! maybe the closest point is a known nnm
             call ff%nearest_cp(bas%xattr(:,i),nid,dist,type=ff%typnuc)
             if (dist < bas%ratom) then
                assigned(i) = nid
             end if
          end if
       end do
    end if
    ! create the new known attractors in the correct order (inew is
    ! the new attractor of each critical point) and give the attractors
    ! found their new attractor
    allocate(inew(ff%ncpcel))
    inew = 0
    do i = 1, nattr0
       if (assigned(i) > 0) inew(assigned(i)) = 1
    end do
    bas%nattr = 0
    do i = 1, ff%ncpcel
       if (inew(i) == 0) cycle
       bas%nattr = bas%nattr + 1
       bas%icp(bas%nattr) = i
       xattr(:,bas%nattr) = ff%cpcel(i)%x
       inew(i) = bas%nattr
    end do
    do i = 1, nattr0
       if (assigned(i) > 0) assigned(i) = inew(assigned(i))
    end do
    deallocate(inew)
    ! the rest are their own nnm, add them to the CP list, accumulate
    ! using a radius equal to ratom.
    do i = 1, nattr0
       if (assigned(i) > 0) cycle
       bas%nattr = bas%nattr + 1
       assigned(i) = bas%nattr
       bas%icp(bas%nattr) = 0

       nn = 1
       xattr(:,bas%nattr) = bas%xattr(:,i)
       do j = i+1, nattr0
          if (assigned(j) > 0) cycle
          if (ff%c%are_lclose(bas%xattr(:,i),bas%xattr(:,j),bas%ratom)) then
             nn = nn + 1
             assigned(j) = bas%nattr
          end if
       end do
       call ff%addcp(ff%c%x2c(xattr(:,bas%nattr)),1d-2,1d-1,2d-1,huge(1d0),ff%typnuc)
    end do

    ! update the idg
    do i3 = 1, size(bas%idg,3)
       do i2 = 1, size(bas%idg,2)
          do i1 = 1, size(bas%idg,1)
             i = bas%idg(i1,i2,i3)
             if (i >= 1 .and. i <= nattr0) bas%idg(i1,i2,i3) = assigned(i)
          end do
       end do
    end do

    ! the new basin of the interior points, in the data for the YT weights
    if (allocated(bas%yt%ibasin)) then
       do j = 1, bas%yt%nn
          i = bas%yt%ibasin(j)
          if (i >= 1 .and. i <= nattr0) bas%yt%ibasin(j) = assigned(i)
       end do
    end if
    deallocate(assigned)

    if (allocated(bas%xattr)) deallocate(bas%xattr)
    call realloc(xattr,3,bas%nattr)
    call move_alloc(xattr,bas%xattr)

  end subroutine int_reorder_gridout

  !> Integrate scalar fields in atomic basins. bas = integration driver
  !> data, res(1:npropi) = results.
  subroutine intgrid_fields(s,bas,res)
    use global, only: abort_poll, progress_start, progress_set
    use yt, only: yt_weights, yt_sum_field
    use systemmod, only: system, itype_v, itype_f, itype_fval, itype_gmod, &
       itype_lap, itype_lapval, itype_mpoles, itype_expr
    use grid3mod, only: grid3
    use fieldmod, only: type_grid
    use tools_math, only: tosphere, genrlm_real
    use tools_io, only: uout, string
    use types, only: basindat, int_result, out_mpoles, out_field
    use param, only: ifformat_as_ft_lap, ifformat_as_ft_grad
    type(system), intent(inout) :: s
    type(basindat), intent(in) :: bas
    type(int_result), intent(inout) :: res(:)

    integer :: i1, i2, i3
    integer :: k, m, fid, ntot, lmax, ix
    real*8, allocatable :: fint(:,:,:), w(:,:,:), rrlm(:), mpole(:,:)
    type(grid3) :: faux
    logical :: ok, fillgrd
    logical :: plmask(s%npropi)
    real*8 :: lprop(s%npropi), x(3), x2(3), padd, p(3), dv(3), r
    real*8 :: tp(2)
    character(len=:), allocatable :: errmsg

    errmsg = ""
    ntot = bas%n(1)*bas%n(2)*bas%n(3)
    call progress_start(s%npropi,"properties")
    do k = 1, s%npropi
       ! a cancelled calculation (the GUI): the caller stops
       if (abort_poll()) return
       call progress_set(k - 1)
       if (res(k)%done) cycle
       if (.not.s%propi(k)%used) cycle
       if (s%propi(k)%itype == itype_v) then
          ! integrate the basin volume
          if (allocated(res(k)%psum)) deallocate(res(k)%psum)
          allocate(res(k)%psum(bas%nattr))
          write (uout,'("+ Integrated property (number ",A,"): ",A)') string(k), string(s%propi(k)%prop_name)

          ! the volume of all basins
          call sum_basins(res(k)%psum)
          res(k)%outmode = out_field
       elseif (s%propi(k)%itype == itype_f.or.s%propi(k)%itype == itype_fval.or.&
          s%propi(k)%itype == itype_gmod.or.s%propi(k)%itype == itype_lap .or.&
          s%propi(k)%itype == itype_lapval.or.s%propi(k)%itype == itype_expr.or.&
          s%propi(k)%itype == itype_mpoles) then
          ! integrate scalar fields other than volume
          fid = s%propi_field(k)
          if (.not.s%goodfield(fid)) then
             res(k)%reason = "unknown or invalid field"
             cycle
          end if
          if (s%propi(k)%itype == itype_expr) then
             ! an expression that cannot be evaluated is not integrated
             x = 0d0
             padd = s%eval(s%propi(k)%expr,errmsg,x)
             if (len_trim(errmsg) > 0) then
                res(k)%reason = "error in the expression: " // trim(errmsg)
                cycle
             end if
          end if
          write (uout,'("+ Integrated property (number ",A,"): ",A)') string(k), string(s%propi(k)%prop_name)

          if (.not.allocated(fint)) &
             allocate(fint(bas%n(1),bas%n(2),bas%n(3)))

          ! copy the grid if it is available (and it spans the cell)
          fillgrd = .false.
          ok = (s%f(fid)%type == type_grid)
          if (ok) ok = all(s%f(fid)%grid%n == bas%n) .and. .not.s%f(fid)%grid%partial
          if (ok) then
             if (s%propi(k)%itype == itype_fval .or.&
                s%propi(k)%itype == itype_f.and..not.s%f(fid)%usecore.or.&
                s%propi(k)%itype == itype_mpoles.and..not.s%f(fid)%usecore) then
                fint = s%f(fid)%grid%f
             elseif (s%propi(k)%itype == itype_lapval .or.&
                s%propi(k)%itype == itype_lap.and..not.s%f(fid)%usecore) then
                call faux%fft(s%f(fid)%grid,ifformat_as_ft_lap)
                fint = faux%f
             elseif (s%propi(k)%itype == itype_gmod.and..not.s%f(fid)%usecore) then
                call faux%fft(s%f(fid)%grid,ifformat_as_ft_grad)
                fint = faux%f
             else
                fillgrd = .true.
             end if
             call faux%end()
          else
             fillgrd = .true.
          endif

          ! otherwise generate the field on the grid
          if (fillgrd) then
             plmask = .false.
             plmask(k) = .true.
             !$omp parallel do private(x,x2,lprop)
             do i1 = 1, bas%n(1)
                x(1) = real(i1-1,8) / bas%n(1)
                do i2 = 1, bas%n(2)
                   ! a cancelled calculation (the GUI): skip the rest
                   if (abort_poll()) cycle
                   x(2) = real(i2-1,8) / bas%n(2)
                   do i3 = 1, bas%n(3)
                      x(3) = real(i3-1,8) / bas%n(3)
                      x2 = s%c%x2c(x)
                      call s%grdall(x2,lprop,plmask)
                      fint(i1,i2,i3) = lprop(k)
                   end do
                end do
             end do
             !$omp end parallel do
             if (abort_poll()) return
          end if

          if (.not.s%propi(k)%itype == itype_mpoles) then
             ! all types of integration except for multipoles
             if (allocated(res(k)%psum)) deallocate(res(k)%psum)
             allocate(res(k)%psum(bas%nattr))

             ! integrate the scalar field in all basins
             call sum_basins(res(k)%psum,fint)
             res(k)%outmode = out_field
          else
             ! multipoles
             ! allocate temporary space
             lmax = s%propi(k)%lmax
             allocate(rrlm((lmax+1)*(lmax+1)))
             rrlm = 0d0

             ! allocate result space
             if (allocated(res(k)%mpole)) deallocate(res(k)%mpole)
             allocate(res(k)%mpole((lmax+1)*(lmax+1),bas%nattr))
             res(k)%mpole = 0d0

             if (bas%imtype == imtype_yt) then
                ! the weights of one basin at a time
                if (.not.allocated(w)) allocate(w(bas%n(1),bas%n(2),bas%n(3)))
                !$omp parallel do private(p,dv,r,tp,w) firstprivate(rrlm)
                do m = 1, bas%nattr
                   ! a cancelled calculation (the GUI): skip the rest
                   if (abort_poll()) cycle
                   if (.not.bas%docelatom(bas%icp(m))) cycle
                   call yt_weights(bas%yt,m,w)
                   do i1 = 1, bas%n(1)
                      if (abort_poll()) exit
                      do i2 = 1, bas%n(2)
                         do i3 = 1, bas%n(3)
                            if (abs(w(i1,i2,i3)) < 1d-15) cycle
                            p = real((/i1-1,i2-1,i3-1/),8)
                            dv = p/real(bas%n,8) - bas%xattr(:,m)
                            call s%c%shortest(dv,r)
                            call tosphere(dv,r,tp)
                            call genrlm_real(lmax,r,tp,rrlm)

                            res(k)%mpole(:,m) = res(k)%mpole(:,m) + rrlm * fint(i1,i2,i3) * w(i1,i2,i3)
                         end do
                      end do
                   end do
                end do
                !$omp end parallel do
             else
                ! calculate the multipoles, with bader and isosurface
                allocate(mpole(size(rrlm,1),bas%nattr))
                mpole = 0d0
                !$omp parallel do private(p,ix,dv,r,tp) firstprivate(rrlm) reduction(+:mpole)
                do i1 = 1, bas%n(1)
                   p(1) = real(i1-1,8)
                   do i2 = 1, bas%n(2)
                      ! a cancelled calculation (the GUI): skip the rest
                      if (abort_poll()) cycle
                      p(2) = real(i2-1,8)
                      do i3 = 1, bas%n(3)
                         p(3) = real(i3-1,8)
                         ix = bas%idg(i1,i2,i3)
                         if (ix < 1) cycle
                         dv = p/real(bas%n,8) - bas%xattr(:,ix)
                         call s%c%shortest(dv,r)
                         call tosphere(dv,r,tp)
                         call genrlm_real(lmax,r,tp,rrlm)

                         mpole(:,ix) = mpole(:,ix) + rrlm * fint(i1,i2,i3)
                      end do
                   end do
                end do
                !$omp end parallel do
                call move_alloc(mpole,res(k)%mpole)
             endif
             if (abort_poll()) return
             res(k)%outmode = out_mpoles
             res(k)%mpole = res(k)%mpole * s%c%omega / real(ntot,8)
             deallocate(rrlm)
          end if
       else
          ! none of the above
          cycle
       end if
       res(k)%done = .true.
       res(k)%reason = ""
    end do

    ! clean up
    if (allocated(fint)) deallocate(fint)
    if (allocated(w)) deallocate(w)

  contains
    !> Integrate the grid field f in all the basins with one pass
    !> over the grid: psum(i) is the sum of f over the points of
    !> basin i (with their weights, in YT) times the volume of a grid
    !> point, and zero for a basin that is not integrated. If f is
    !> not given, psum has the volumes of the basins.
    subroutine sum_basins(psum,f)
      real*8, intent(out) :: psum(:)
      real*8, intent(in), optional :: f(:,:,:)

      integer :: j1, j2, j3, id

      if (bas%imtype == imtype_yt) then
         call yt_sum_field(bas%yt,psum,f)
      else
         psum = 0d0
         do j3 = 1, bas%n(3)
            do j2 = 1, bas%n(2)
               do j1 = 1, bas%n(1)
                  id = bas%idg(j1,j2,j3)
                  if (id < 1 .or. id > bas%nattr) cycle
                  if (present(f)) then
                     psum(id) = psum(id) + f(j1,j2,j3)
                  else
                     psum(id) = psum(id) + 1d0
                  end if
               end do
            end do
         end do
      end if
      do id = 1, bas%nattr
         if (bas%docelatom(bas%icp(id))) then
            psum(id) = psum(id) * s%c%omega / real(ntot,8)
         else
            psum(id) = 0d0
         end if
      end do

    end subroutine sum_basins

  end subroutine intgrid_fields

  !> Integrate scalar fields with the Hirshfeld weights of the atoms,
  !> for hirshfeld integration only: one pass over the grid calculates
  !> the promolecular density for the reference populations
  !> bas%hirsh_n (in bas%f on output) and the sums of the properties.
  !> bas = integration driver data, res(1:npropi) = results. On
  !> output, lspan is the largest difference between the lattice
  !> vectors of two atoms in the environment of a grid point, in each
  !> direction (for intgrid_hirshfeld_overlap).
  subroutine intgrid_hirshfeld_fields(s,bas,res,lspan)
    use hirshfeld, only: hirsh_cutoffs, hirsh_rho
    use systemmod, only: system, itype_v, itype_f, itype_fval, itype_gmod, &
       itype_lap, itype_lapval, itype_mpoles, itype_expr
    use crystalmod, only: nearcand
    use grid3mod, only: grid3
    use fieldmod, only: type_grid
    use global, only: abort_poll, progress_start, progress_step
    use tools_io, only: uout, string
    use types, only: basindat, int_result, out_field, realloc
    use param, only: ifformat_as_ft_lap, ifformat_as_ft_grad, icrd_crys, VSMALL
    type(system), intent(inout) :: s
    type(basindat), intent(inout) :: bas
    type(int_result), intent(inout) :: res(:)
    integer, intent(out) :: lspan(3)

    integer :: i, k, l, fid
    integer :: i1, i2, i3, ia, ib, nrun, ub(3)
    type(grid3) :: faux
    logical :: ok, fillgrd
    character(len=:), allocatable :: errmsg
    logical :: plmask(s%npropi)
    real*8 :: lprop(s%npropi), x(3), x2(3), x0(3), xa(3), xb(3)
    real*8 :: pro, fac, tosum
    integer :: nmap
    integer, allocatable :: idmap(:)
    real*8, allocatable :: fmap(:,:,:,:)
    integer :: nat
    integer, allocatable :: nid(:), lvec(:,:)
    real*8, allocatable :: dist(:), rcutmax(:,:), rhoat(:)
    real*8, allocatable :: psuml(:,:)
    type(nearcand) :: cand

    lspan = 0

    if (bas%imtype /= imtype_hirshfeld) return

    ! prepare results of integrable properties
    nmap = 0
    allocate(idmap(s%npropi))
    idmap = 0
    do k = 1, s%npropi
       if (res(k)%done.or..not.s%propi(k)%used) cycle
       if (s%propi(k)%itype == itype_v) then
          ! volume
          if (allocated(res(k)%psum)) deallocate(res(k)%psum)
          allocate(res(k)%psum(bas%nattr))
          res(k)%psum = 0d0
          res(k)%outmode = out_field
          write (uout,'("+ Integrated property (number ",A,"): ",A)') string(k), string(s%propi(k)%prop_name)

       elseif (s%propi(k)%itype == itype_mpoles) then
          ! multipoles: not implemented, left out
          res(k)%reason = "Hirshfeld does not calculate multipoles"
          cycle

       elseif (s%propi(k)%itype == itype_f.or.s%propi(k)%itype == itype_fval.or.&
          s%propi(k)%itype == itype_gmod.or.s%propi(k)%itype == itype_lap .or.&
          s%propi(k)%itype == itype_lapval.or.s%propi(k)%itype == itype_expr) then
          ! other scalar fields

          ! check it is a good field
          fid = s%propi_field(k)
          if (.not.s%goodfield(fid)) then
             res(k)%reason = "unknown or invalid field"
             cycle
          end if
          if (s%propi(k)%itype == itype_expr) then
             ! an expression that cannot be evaluated is not integrated
             x = 0d0
             tosum = s%eval(s%propi(k)%expr,errmsg,x)
             if (len_trim(errmsg) > 0) then
                res(k)%reason = "error in the expression: " // trim(errmsg)
                cycle
             end if
          end if

          ! create space for the grid
          nmap = nmap + 1
          idmap(k) = nmap
          if (.not.allocated(fmap)) then
             allocate(fmap(bas%n(1),bas%n(2),bas%n(3),1))
          else
             call realloc(fmap,bas%n(1),bas%n(2),bas%n(3),nmap)
          end if

          ! copy the grid if it is available (and it spans the cell)
          fillgrd = .false.
          ok = (s%f(fid)%type == type_grid)
          if (ok) ok = all(s%f(fid)%grid%n == bas%n) .and. .not.s%f(fid)%grid%partial
          if (ok) then
             if (s%propi(k)%itype == itype_fval .or.&
                s%propi(k)%itype == itype_f.and..not.s%f(fid)%usecore.or.&
                s%propi(k)%itype == itype_mpoles.and..not.s%f(fid)%usecore) then
                fmap(:,:,:,nmap) = s%f(fid)%grid%f
             elseif (s%propi(k)%itype == itype_lapval .or.&
                s%propi(k)%itype == itype_lap.and..not.s%f(fid)%usecore) then
                call faux%fft(s%f(fid)%grid,ifformat_as_ft_lap)
                fmap(:,:,:,nmap) = faux%f
             elseif (s%propi(k)%itype == itype_gmod.and..not.s%f(fid)%usecore) then
                call faux%fft(s%f(fid)%grid,ifformat_as_ft_grad)
                fmap(:,:,:,nmap) = faux%f
             else
                fillgrd = .true.
             end if
             call faux%end()
          else
             fillgrd = .true.
          endif

          ! otherwise generate the field on the grid
          if (fillgrd) then
             plmask = .false.
             plmask(k) = .true.
             !$omp parallel do private(x,x2,lprop)
             do i1 = 1, bas%n(1)
                x(1) = real(i1-1,8) / bas%n(1)
                do i2 = 1, bas%n(2)
                   ! a cancelled calculation (the GUI): skip the rest
                   if (abort_poll()) cycle
                   x(2) = real(i2-1,8) / bas%n(2)
                   do i3 = 1, bas%n(3)
                      x(3) = real(i3-1,8) / bas%n(3)
                      x2 = s%c%x2c(x)
                      call s%grdall(x2,lprop,plmask)
                      !$omp critical (write)
                      fmap(i1,i2,i3,nmap) = lprop(k)
                      !$omp end critical (write)
                   end do
                end do
             end do
             !$omp end parallel do
             if (abort_poll()) return
          end if

          ! set up the result space
          if (allocated(res(k)%psum)) deallocate(res(k)%psum)
          allocate(res(k)%psum(bas%nattr))
          res(k)%psum = 0d0
          res(k)%outmode = out_field
          write (uout,'("+ Integrated property (number ",A,"): ",A)') string(k), string(s%propi(k)%prop_name)
       else
          cycle
       end if
    end do

    ! calculate the cutoffs
    call hirsh_cutoffs(s%c,bas%hirsh_n,rcutmax)

    ! per-thread accumulator
    allocate(psuml(bas%nattr,s%npropi))
    psuml = 0d0

    ! run over grid points: the atoms near the points of a run of
    ! the first index come from one search (near_candidates)
    ub = 0
    nrun = s%c%near_run_length(bas%n(1))
    call progress_start(bas%n(3)*bas%n(2),"lines")
    !$omp parallel do private(x0,xa,xb,ib,nat,pro,fac,tosum) firstprivate(nid,dist,lvec,rhoat,cand) &
    !$omp reduction(+:psuml) reduction(max:ub) schedule(dynamic)
    do i3 = 1, bas%n(3)
       do i2 = 1, bas%n(2)
          ! a cancelled calculation (the GUI): skip the rest
          if (abort_poll()) cycle
          do ia = 1, bas%n(1), nrun
             ib = min(ia+nrun-1,bas%n(1))
             xa = real((/ia,i2,i3/)-1,8) / real(bas%n,8)
             xb = real((/ib,i2,i3/)-1,8) / real(bas%n,8)
             call s%c%near_candidates(xa,xb,icrd_crys,cand,up2dsp=rcutmax)
             if (allocated(rhoat)) then
                if (size(rhoat,1) < cand%n) deallocate(rhoat)
             end if
             if (.not.allocated(rhoat)) allocate(rhoat(max(2*cand%n,64)))
             do i1 = ia, ib
                x0 = real((/i1,i2,i3/)-1,8) / real(bas%n,8)
                call s%c%near_from_candidates(cand,x0,icrd_crys,nat,nid,dist,lvec)

                ! the densities of the atoms and the promolecular density
                pro = 0d0
                do i = 1, nat
                   rhoat(i) = hirsh_rho(s%c,bas%hirsh_n,nid(i),dist(i))
                   pro = pro + rhoat(i)
                end do
                bas%f(i1,i2,i3) = pro
                fac = 1d0 / max(pro,VSMALL)
                if (nat > 0) then
                   do i = 1, 3
                      ub(i) = max(ub(i),maxval(lvec(i,1:nat)) - minval(lvec(i,1:nat)))
                   end do
                end if

                ! run over atoms in the environment
                do i = 1, nat
                   if (.not.bas%docelatom(bas%icp(nid(i)))) cycle
                   tosum = fac * rhoat(i)

                   ! add result
                   do l = 1, s%npropi
                      if (res(l)%done.or..not.s%propi(l)%used) cycle
                      if (s%propi(l)%itype == itype_v) then
                         ! volume
                         psuml(nid(i),l) = psuml(nid(i),l) + tosum
                      elseif (idmap(l) > 0) then
                         psuml(nid(i),l) = psuml(nid(i),l) + tosum * fmap(i1,i2,i3,idmap(l))
                      end if
                   end do
                end do ! i
             end do ! i1
          end do ! ia
          call progress_step()
       end do ! i2
    end do ! i3
    !$omp end parallel do
    if (abort_poll()) return
    lspan = ub

    ! wrap up
    do l = 1, s%npropi
       if (res(l)%done.or..not.s%propi(l)%used) cycle
       if (.not.allocated(res(l)%psum)) cycle
       res(l)%psum = (res(l)%psum + psuml(:,l)) * s%c%omega / product(bas%n)

       res(l)%done = .true.
       res(l)%reason = ""
    end do
    deallocate(psuml)

  end subroutine intgrid_hirshfeld_fields

  !> Calculate Hirshfeld overlap populations (bond orders):
  !>   B_AB = int wA * wB * rho(r) dr
  !> Only for grids. bas = integration driver data, with the
  !> promolecular density in bas%f; res(1:npropi) = results; lspan =
  !> the largest difference between the lattice vectors of two atoms
  !> in the environment of a grid point (both from
  !> intgrid_hirshfeld_fields).
  subroutine intgrid_hirshfeld_overlap(s,bas,res,lspan)
    use hirshfeld, only: hirsh_cutoffs, hirsh_rho
    use systemmod, only: system, itype_hirshfeld_ovpop
    use crystalmod, only: nearcand
    use fieldmod, only: type_grid
    use global, only: abort_poll, progress_start, progress_step
    use tools_io, only: uout, string
    use types, only: basindat, int_result, realloc, out_hirsh_ovpop, field_evaluation_avail, scalar_value
    use param, only: icrd_crys, VSMALL
    type(system), intent(inout) :: s
    type(basindat), intent(in) :: bas
    type(int_result), intent(inout) :: res(:)
    integer, intent(in) :: lspan(3)

    integer :: i, j, k, l, m, i1, i2, i3, ia, ib, fid, nrun
    logical :: ok
    integer, allocatable :: idmap(:), lmap(:)
    real*8, allocatable :: fmap(:,:,:,:)
    real*8 :: x(3), x2(3), x0(3), xa(3), xb(3), tosum
    real*8 :: fac, rpair
    integer :: lb(3), ub(3), nat, lt(3), nmap, ns, k1, k2
    integer, allocatable :: nid(:), lvec(:,:), nid0(:), lvec0(:,:)
    integer, allocatable :: islot(:,:,:,:,:), slot(:,:)
    real*8, allocatable :: dist(:), rcutmax(:,:), rhoat(:), opl(:,:)
    type(nearcand) :: cand
    type(field_evaluation_avail) :: request
    type(scalar_value) :: fres

    ! only for hirshfeld integration
    if (bas%imtype /= imtype_hirshfeld) return

    ! prepare results of integrable properties
    nmap = 0
    allocate(idmap(s%npropi))
    idmap = 0
    do l = 1, s%npropi
       if (res(l)%done) cycle
       if (.not.s%propi(l)%used) cycle
       if (s%propi(l)%itype /= itype_hirshfeld_ovpop) cycle

       ! check it is a good field
       fid = s%propi_field(l)
       if (.not.s%goodfield(fid)) then
          res(l)%reason = "unknown or invalid field"
          cycle
       end if

       ! create space for the grid
       nmap = nmap + 1
       idmap(l) = nmap
       if (.not.allocated(fmap)) then
          allocate(fmap(bas%n(1),bas%n(2),bas%n(3),1))
       else
          call realloc(fmap,bas%n(1),bas%n(2),bas%n(3),nmap)
       end if

       ! copy the grid if it is available. The overlap populations are
       ! those of the field without its core density, like the
       ! populations of the atoms (a core density is not integrable on
       ! a grid).
       ok = (s%f(fid)%type == type_grid)
       if (ok) ok = all(s%f(fid)%grid%n == bas%n) .and. .not.s%f(fid)%grid%partial
       if (ok) then
          fmap(:,:,:,nmap) = s%f(fid)%grid%f
       else
          ! otherwise generate the field on the grid (its value:
          ! grdall does not know this property and gives zero)
          call request%field_only()
          !$omp parallel do private(x,x2,fres)
          do i1 = 1, bas%n(1)
             x(1) = real(i1-1,8) / bas%n(1)
             do i2 = 1, bas%n(2)
                ! a cancelled calculation (the GUI): skip the rest
                if (abort_poll()) cycle
                x(2) = real(i2-1,8) / bas%n(2)
                do i3 = 1, bas%n(3)
                   x(3) = real(i3-1,8) / bas%n(3)
                   x2 = s%c%x2c(x)
                   call s%f(fid)%grd(x2,request,fres)
                   fmap(i1,i2,i3,nmap) = fres%fval
                end do
             end do
          end do
          !$omp end parallel do
          if (abort_poll()) return
       end if

       ! prepare the output array
       if (allocated(res(l)%hirsh_op)) deallocate(res(l)%hirsh_op)
       allocate(res(l)%hirsh_op(bas%nattr,bas%nattr,0:0,0:0,0:0))
       res(l)%hirsh_op = 0d0
       write (uout,'("+ Integrated property (number ",A,"): ",A)') string(l), string(s%propi(l)%prop_name)
    end do

    ! nothing to do without overlap properties
    if (nmap == 0) return

    ! the property of each grid
    allocate(lmap(nmap))
    do l = 1, s%npropi
       if (idmap(l) > 0) lmap(idmap(l)) = l
    end do

    ! calculate the cutoffs
    call hirsh_cutoffs(s%c,bas%hirsh_n,rcutmax)

    ! The lattice vector between the two atoms of a pair is within the
    ! span of the environments of the grid points, in both senses:
    ! allocate the results with those bounds.
    ub = lspan
    lb = -ub
    do l = 1, s%npropi
       if (idmap(l) == 0) cycle
       if (allocated(res(l)%hirsh_op)) deallocate(res(l)%hirsh_op)
       allocate(res(l)%hirsh_op(bas%nattr,bas%nattr,lb(1):ub(1),lb(2):ub(2),lb(3):ub(3)))
       res(l)%hirsh_op = 0d0
    end do

    ! Number the pairs of atoms that can overlap: each atom with the
    ! atoms around it up to twice the longest cutoff (two atoms in the
    ! environment of a point are not farther apart). The threads add
    ! to their own list of pairs, instead of to the results.
    allocate(islot(bas%nattr,bas%nattr,lb(1):ub(1),lb(2):ub(2),lb(3):ub(3)),slot(5,64))
    islot = 0
    ns = 0
    rpair = 2d0 * maxval(rcutmax(:,2)) * (1d0 + 1d-6) + 1d-6
    do i = 1, s%c%ncel
       call s%c%list_near_atoms(s%c%atcel(i)%x,icrd_crys,.false.,nat,eid=nid0,lvec=lvec0,up2d=rpair)
       do j = 1, nat
          lt = lvec0(:,j)
          if (any(abs(lt) > ub)) cycle
          if (islot(i,nid0(j),lt(1),lt(2),lt(3)) /= 0) cycle
          ns = ns + 1
          if (ns > size(slot,2)) call realloc(slot,5,2*ns)
          islot(i,nid0(j),lt(1),lt(2),lt(3)) = ns
          slot(:,ns) = (/i,nid0(j),lt(1),lt(2),lt(3)/)
       end do
    end do

    ! run over grid points
    nrun = s%c%near_run_length(bas%n(1))
    call progress_start(bas%n(3)*bas%n(2),"lines (overlap populations)")
    !$omp parallel private(x0,xa,xb,ib,nat,fac,lt,tosum,k1,k2,opl) firstprivate(nid,dist,lvec,rhoat,cand)
    allocate(opl(max(ns,1),nmap))
    opl = 0d0
    !$omp do schedule(dynamic)
    do i3 = 1, bas%n(3)
       do i2 = 1, bas%n(2)
          ! a cancelled calculation (the GUI): skip the rest
          if (abort_poll()) cycle
          do ia = 1, bas%n(1), nrun
             ib = min(ia+nrun-1,bas%n(1))
             xa = real((/ia,i2,i3/)-1,8) / real(bas%n,8)
             xb = real((/ib,i2,i3/)-1,8) / real(bas%n,8)
             call s%c%near_candidates(xa,xb,icrd_crys,cand,up2dsp=rcutmax)
             if (allocated(rhoat)) then
                if (size(rhoat,1) < cand%n) deallocate(rhoat)
             end if
             if (.not.allocated(rhoat)) allocate(rhoat(max(2*cand%n,64)))
             do i1 = ia, ib
                x0 = real((/i1,i2,i3/)-1,8) / real(bas%n,8)
                call s%c%near_from_candidates(cand,x0,icrd_crys,nat,nid,dist,lvec)
                if (nat == 0) cycle

                fac = 1d0 / max(bas%f(i1,i2,i3) * bas%f(i1,i2,i3),VSMALL)

                ! atomic densities at this point
                do i = 1, nat
                   rhoat(i) = hirsh_rho(s%c,bas%hirsh_n,nid(i),dist(i))
                end do

                ! run over pairs of atoms in the environment; an atom
                ! with zero density adds nothing
                do i = 1, nat
                   if (rhoat(i) == 0d0) cycle
                   do j = i, nat
                      if (rhoat(j) == 0d0) cycle
                      if (.not.bas%docelatom(bas%icp(nid(i))).and..not.bas%docelatom(bas%icp(nid(j)))) cycle
                      lt = lvec(:,j) - lvec(:,i)
                      tosum = fac * rhoat(i) * rhoat(j)

                      ! the pair and its reverse
                      k1 = islot(nid(i),nid(j),lt(1),lt(2),lt(3))
                      k2 = k1
                      if (i /= j) k2 = islot(nid(j),nid(i),-lt(1),-lt(2),-lt(3))
                      if (k1 > 0 .and. k2 > 0) then
                         do m = 1, nmap
                            opl(k1,m) = opl(k1,m) + tosum * fmap(i1,i2,i3,m)
                            if (i /= j) opl(k2,m) = opl(k2,m) + tosum * fmap(i1,i2,i3,m)
                         end do
                      else
                         ! a pair that is not in the list (there should
                         ! be none): add it to the results
                         !$omp critical (hirsh_op)
                         do m = 1, nmap
                            res(lmap(m))%hirsh_op(nid(i),nid(j),lt(1),lt(2),lt(3)) = &
                               res(lmap(m))%hirsh_op(nid(i),nid(j),lt(1),lt(2),lt(3)) + tosum * fmap(i1,i2,i3,m)
                            if (i /= j) then
                               res(lmap(m))%hirsh_op(nid(j),nid(i),-lt(1),-lt(2),-lt(3)) = &
                                  res(lmap(m))%hirsh_op(nid(j),nid(i),-lt(1),-lt(2),-lt(3)) + tosum * fmap(i1,i2,i3,m)
                            end if
                         end do
                         !$omp end critical (hirsh_op)
                      end if
                   end do ! j
                end do ! i
             end do ! i1
          end do ! ia
          call progress_step()
       end do ! i2
    end do ! i3
    !$omp end do

    ! add the pairs of this thread to the results
    !$omp critical (hirsh_op)
    do m = 1, nmap
       do k = 1, ns
          res(lmap(m))%hirsh_op(slot(1,k),slot(2,k),slot(3,k),slot(4,k),slot(5,k)) = &
             res(lmap(m))%hirsh_op(slot(1,k),slot(2,k),slot(3,k),slot(4,k),slot(5,k)) + opl(k,m)
       end do
    end do
    !$omp end critical (hirsh_op)
    deallocate(opl)
    !$omp end parallel
    if (abort_poll()) return

    ! wrap up
    do l = 1, s%npropi
       if (idmap(l) == 0) cycle
       res(l)%hirsh_op(:,:,:,:,:) = res(l)%hirsh_op(:,:,:,:,:) * s%c%omega / product(bas%n)

       res(l)%done = .true.
       res(l)%reason = ""
       res(l)%outmode = out_hirsh_ovpop
    end do

  end subroutine intgrid_hirshfeld_overlap

  !> Calculate localization and delocalization indices using
  !> grids. bas = integration driver data, res(1:npropi) = results.
  subroutine intgrid_deloc(s,bas,res)
    use bader, only: bader_remap
    use yt, only: yt_remap
    use systemmod, only: system, itype_deloc_wnr, itype_deloc_psink, itype_deloc_sijchk, itype_deloc_fachk
    use fieldmod, only: type_grid, type_wfn
    use crystalmod, only: crystal
    use global, only: fileroot
    use tools_io, only: uout, string, fclose
    use tools_math, only: matinv
    use types, only: basindat, realloc, int_result, out_deloc, sijtype_wnr, sijtype_psink,&
       sijtype_unknown
    type(system), intent(inout) :: s
    type(basindat), intent(in) :: bas
    type(int_result), intent(inout) :: res(:)

    integer :: j, l, natt1
    logical :: calcsij, ok
    integer :: luevc(2), luevc_ibnd(2)
    integer :: fid
    integer :: nlat(3), nbnd, nbndw(2), nlattot, nmo, nspin, nattn
    integer, allocatable :: iatt(:), ilvec(:,:), idg1(:,:,:)
    character(len=:), allocatable :: sijfname, fafname
    real*8, allocatable :: kpt(:,:), occ(:,:,:)
    integer :: isijtype

    ! only for bader integration
    if (bas%imtype /= imtype_bader .and. bas%imtype /= imtype_yt) return

    ! run over all integrable properties
    do l = 1, s%npropi
       if (res(l)%done) cycle
       if (.not.s%propi(l)%used) cycle
       if (s%propi(l)%itype /= itype_deloc_wnr.and.s%propi(l)%itype /= itype_deloc_psink.and.&
          s%propi(l)%itype /= itype_deloc_sijchk.and.s%propi(l)%itype /= itype_deloc_fachk) cycle
       write (uout,'("+ Integrated property (number ",A,"): ",A)') string(l), string(s%propi(l)%prop_name)

       ! check consistency of the field, if applicable
       ! assign checkpoints
       if (s%propi(l)%itype == itype_deloc_wnr .or. s%propi(l)%itype == itype_deloc_psink) then
          fid = s%propi_field(l)
          if (.not.s%goodfield(fid)) then
             res(l)%reason = "unknown or invalid field"
             cycle
          end if
          sijfname = trim(s%f(fid)%file) // "-sij"
          fafname = trim(s%f(fid)%file) // "-fa"
       else
          sijfname = trim(fileroot) // ".chk-sij"
          fafname = trim(fileroot) // ".chk-fa"
       end if

       ! set the type of the sij matrix
       if (s%propi(l)%itype == itype_deloc_wnr) then
          res(l)%sijtype = sijtype_wnr
      elseif (s%propi(l)%itype == itype_deloc_psink) then
          res(l)%sijtype = sijtype_psink
       else
          res(l)%sijtype = sijtype_unknown
       end if

       ! maybe we can read the Fa information and jump to the end
       if (s%propi(l)%itype == itype_deloc_fachk) then
          if (read_chk_header(s%propi(l)%fachkfile,nbnd,nbndw,nlat,nmo,nlattot,nspin,natt1,res(l)%sijtype)) then
             if (natt1 == bas%nattr) then
                write (uout,'("# Reading Fa checkpoint file: ",A)') string(s%propi(l)%fachkfile)
                if (allocated(res(l)%fa)) deallocate(res(l)%fa)
                allocate(res(l)%fa(bas%nattr,bas%nattr,nlattot,nspin))
                call read_fachk_body(s%propi(l)%fachkfile,res(l)%fa)
                goto 999
             else
                res(l)%reason = "inconsistent number of attractors in Fa checkpoint"
                cycle
             end if
          else
             res(l)%reason = "Fa checkpoint file not found"
             cycle
          end if
       else if ((s%propi(l)%itype == itype_deloc_wnr .or. s%propi(l)%itype == itype_deloc_psink).and.&
          s%propi(l)%fachk .and..not.s%propi(l)%di3) then
          ! If DI3 calculation is requested, we need to read/calculate the Sij anyway
          if (read_chk_header(fafname,nbnd,nbndw,nlat,nmo,nlattot,nspin,natt1,isijtype)) then
             fid = s%propi(l)%fid

             ok = (s%propi(l)%itype == itype_deloc_psink) .or. all(nbndw == s%f(fid)%grid%qe%nbndw)
             ok = ok .and. all(nlat == s%f(fid)%grid%qe%nk)
             ok = ok .and. (nlattot == s%f(fid)%grid%qe%nks)
             ok = ok .and. (nspin == s%f(fid)%grid%qe%nspin)
             ok = ok .and. (nbnd == s%f(fid)%grid%qe%nbnd)
             ok = ok .and. (natt1 == bas%nattr)
             ok = ok .and. (isijtype == res(l)%sijtype)
             if (ok) then
                write (uout,'("# Reading Fa checkpoint file: ",A)') string(fafname)
                if (allocated(res(l)%fa)) deallocate(res(l)%fa)
                allocate(res(l)%fa(bas%nattr,bas%nattr,nlattot,nspin))
                call read_fachk_body(fafname,res(l)%fa)
                goto 999
             end if
          end if
       end if

       ! maybe we can read the Sij information and bypass the Sij calculation
       calcsij = .true.
       if (s%propi(l)%itype == itype_deloc_sijchk) then
          ! read the sij from a checkpoint file (without the corresponding field)
          if (read_chk_header(s%propi(l)%sijchkfile,nbnd,nbndw,nlat,nmo,nlattot,nspin,natt1,res(l)%sijtype)) then
             if (natt1 == bas%nattr) then
                write (uout,'("# Reading Sij checkpoint file: ",A)') string(s%propi(l)%sijchkfile)
                if (allocated(res(l)%sijc)) deallocate(res(l)%sijc)
                allocate(res(l)%sijc(nmo,nmo,bas%nattr,nspin),kpt(3,nlattot),occ(nbnd,nlattot,nspin))
                call read_sijchk_body(s%propi(l)%sijchkfile,kpt,occ,res(l)%sijc)
                res(l)%nlat = nlat
                res(l)%nspin = nspin
                calcsij = .false.
             else
                res(l)%reason = "inconsistent number of attractors in Sij checkpoint"
                cycle
             end if
          else
             res(l)%reason = "Sij checkpoint file not found"
             cycle
          end if
       elseif ((s%propi(l)%itype == itype_deloc_wnr .or. s%propi(l)%itype == itype_deloc_psink).and.&
          s%propi(l)%sijchk) then
          if (read_chk_header(sijfname,nbnd,nbndw,nlat,nmo,nlattot,nspin,natt1,isijtype)) then
             fid = s%propi(l)%fid

             ok = (s%propi(l)%itype == itype_deloc_psink) .or. all(nbndw == s%f(fid)%grid%qe%nbndw)
             ok = ok .and. all(nlat == s%f(fid)%grid%qe%nk)
             ok = ok .and. (nlattot == s%f(fid)%grid%qe%nks)
             ok = ok .and. (nspin == s%f(fid)%grid%qe%nspin)
             ok = ok .and. (nbnd == s%f(fid)%grid%qe%nbnd)
             ok = ok .and. (natt1 == bas%nattr)
             ok = ok .and. (isijtype == res(l)%sijtype)
             if (ok) then
                write (uout,'("# Reading Sij checkpoint file: ",A)') string(sijfname)
                if (allocated(res(l)%sijc)) deallocate(res(l)%sijc)

                ! read the sij checkpoint body and check the kpts and occs
                allocate(res(l)%sijc(nmo,nmo,bas%nattr,nspin))
                allocate(kpt(3,nlattot),occ(nbnd,nlattot,nspin))
                call read_sijchk_body(sijfname,kpt,occ,res(l)%sijc)
                ok = ok .and. all(abs(kpt - s%f(fid)%grid%qe%kpt) < 1d-4)
                ok = ok .and. all(abs(occ - s%f(fid)%grid%qe%occ) < 1d-4)
                if (ok) calcsij = .false.
             end if
          end if
       end if ! s%propi(l)%itype == itype_deloc, etc.

       ! assign values to some integers and check consistency of the input field
       if (s%propi(l)%itype == itype_deloc_wnr .or.s%propi(l)%itype == itype_deloc_psink) then
          ! check consistency of the input field
          if (s%f(fid)%type /= type_grid) then
             if (s%f(fid)%type /= type_wfn) &
                res(l)%reason = "cannot calculate delocalization indices with non-grid fields"
             cycle
          end if
          if (.not.s%f(fid)%grid%isqe) then
             res(l)%reason = "QE data not available for this field"
             cycle
          end if
          if (s%propi(l)%itype == itype_deloc_wnr.and..not.s%f(fid)%grid%iswan.and.s%propi(l)%useu) then
             res(l)%reason = "Wannier rotation data not available for this field"
             cycle
          end if
          if (.not.all(s%f(fid)%grid%n == bas%n)) then
             res(l)%reason = "Wannier and reference grids have different number of points"
             cycle
          end if
          if (s%propi(l)%itype == itype_deloc_psink.and.any(s%f(fid)%grid%qe%nk == 0)) then
             res(l)%reason = "Cannot use a pwc from open_grid.x or gamma tricks with psink"
             cycle
          end if
          if (product(s%f(fid)%grid%qe%nk) /= s%f(fid)%grid%qe%nks) then
             res(l)%reason = "Cannot use a pwc with k-point symmetry"
             cycle
          end if
          if (allocated(s%f(fid)%grid%qe%spread)) then
             if (s%propi(l)%useu .and. any(s%f(fid)%grid%qe%spread < 0d0)) then
                res(l)%reason = "Cannot use the U when Wannier functions have negative spread"
                cycle
             end if
          end if

          ! assign integers
          nbnd = s%f(fid)%grid%qe%nbnd
          nlat = s%f(fid)%grid%qe%nk
          nlattot = s%f(fid)%grid%qe%nks
          nspin = s%f(fid)%grid%qe%nspin
          nmo = nlattot * nbnd
          nbndw = s%f(fid)%grid%qe%nbndw
       end if

       !!! calculate Sij !!!
       if (calcsij) then
          ! write header
          write (uout,'("# Calculating atomic overlap matrices")')

          ! Recalculate the number of attractors without cell translation symmetry.
          ! Calculate basin spreads.
          write (uout,'(99(A," "))') "  Attractors before remapping =", string(bas%nattr)
          if (bas%imtype == imtype_bader) then
             call bader_remap(s,bas,nattn,idg1,ilvec,iatt)
          else
             call yt_remap(s,bas,nattn,ilvec,iatt)
          end if
          write (uout,'(99(A," "))') "  Attractors after remapping =", string(nattn)

          ! allocate the sij
          if (allocated(res(l)%sijc)) deallocate(res(l)%sijc)
          allocate(res(l)%sijc(nmo,nmo,bas%nattr,nspin))
          res(l)%sijc = 0d0

          ! write out some info
          write (uout,'(99(A," "))') "  Number of bands (nbnd) =", string(nbnd)
          write (uout,'(99(A," "))') "  ... lattice translations (nlat) =", (string(nlat(j)),j=1,3)
          write (uout,'(99(A," "))') "  ... unique grid functions (nbnd x nlat) =", string(nlattot)
          write (uout,'(99(A," "))') "  ... spin channels =", string(nspin)
          if (s%propi(l)%itype == itype_deloc_wnr) then
             write (uout,'(99(A," "))') "  Calculating overlaps using Wannier functions (wan)"
             if (s%propi(l)%wancut > 0d0 .and. s%propi(l)%useu) then
                write (uout,'(99(A," "))') "  Discarding overlaps if (spr(w1)+spr(w2)) * cutoff > d(cen(w1),cen(w2)), cutoff = ",&
                   string(s%propi(l)%wancut,'f',5,2)
             else
                write (uout,'(99(A," "))') "  Discarding no overlaps."
             end if
          elseif (s%propi(l)%itype == itype_deloc_psink) then
             write (uout,'(99(A," "))') "  Calculating overlaps using Bloch states (psink)"
          end if
          if (s%propi(l)%di3) then
             write (uout,'(99(A," "))') "  Calculating three-center delocalization indices"
          end if
          if (s%propi(l)%sijrestart) &
             write (uout,'(99(A," "))') "  Restart file read/written: ", trim(s%f(fid)%file) // "-sijrestart"

          if (s%propi(l)%itype == itype_deloc_wnr) then
             !!! using wannier functions !!!
             ! prepare the transformed files
             luevc = -1
             luevc_ibnd = 0
             write (uout,'(99(A," "))') "  Writing temporary evc files..."
             call s%f(fid)%grid%rotate_qe_evc(luevc,luevc_ibnd,s%propi(l)%useu)

             ! calculate overlaps
             write (uout,'(99(A," "))') "# Calculating overlaps..."
             call calc_sij_wannier(s,bas,fid,s%propi(l)%wancut,s%propi(l)%useu,s%propi(l)%sijrestart,&
                nattn,iatt,ilvec,idg1,luevc,luevc_ibnd,res(l)%sijc)

             ! close the rotated evc scratch files
             if (luevc(1) >= 0) call fclose(luevc(1))
             if (luevc(2) >= 0) call fclose(luevc(2))

          elseif (s%propi(l)%itype == itype_deloc_psink) then
             !!! using bloch functions !!!
             write (uout,'(99(A," "))') "# Calculating overlaps..."
             call calc_sij_psink(s,bas,fid,s%propi(l)%sijrestart,nattn,iatt,ilvec,idg1,res(l)%sijc)

          end if
          deallocate(iatt,ilvec)
          if (allocated(idg1)) deallocate(idg1)

          ! write the checkpoint
          if (s%propi(l)%sijchk) then
             write (uout,'("# Writing Sij checkpoint file: ",A)') trim(sijfname)
             call write_sijchk(sijfname,nbnd,nbndw,nlat,nmo,nlattot,nspin,bas%nattr,res(l)%sijtype,&
                s%f(fid)%grid%qe%kpt,s%f(fid)%grid%qe%occ,res(l)%sijc)
          end if
       end if ! calcsij

       ! calculate the Sij translation mappings
       if (s%propi(l)%itype == itype_deloc_wnr .or. &
          s%propi(l)%itype == itype_deloc_sijchk .and. res(l)%sijtype == sijtype_wnr) then
          write (uout,'(99(A," "))') "# Calculating translation mappings..."
          call find_sij_translations(res(l),nmo,nbnd,nlat,nlattot)
       end if

       ! ! check the sanity of the Sij matrix
       ! write (uout,'(99(A," "))') "# Checking the sanity of the Sij matrix..."
       ! call check_sij_sanity(res(l),s%f(fid)%grid%qe,nspin,nmo,nbnd,nlat,nlattot)

       !!! calculate Fa !!!
       write (uout,'("# Calculating Fa")')

       ! calculate the fa
       if (allocated(res(l)%fa)) deallocate(res(l)%fa)
       if (res(l)%sijtype == sijtype_wnr) then
          call calc_fa_wannier(res(l),nmo,nbnd,nlat,bas%nattr,nspin)
       elseif (res(l)%sijtype == sijtype_psink) then
          call calc_fa_psink(res(l),nmo,nbnd,nlat,bas%nattr,nspin,s%f(fid)%grid%qe%kpt,s%f(fid)%grid%qe%occ)
       end if

       ! write (*,*) "Check Fa...", sum(res(l)%fa(:,:,:,:))
       ! write (*,*) "Atomic charges..."
       ! do i = 1, bas%nattr
       !    write (*,*) i, sum(res(l)%fa(i,:,:,:)), sum(res(l)%fa(:,i,:,:))
       ! end do
       ! write (*,*) "Spin charges..."
       ! do is = 1, nspin
       !    do i = 1, bas%nattr
       !       write (*,*) i, sum(res(l)%fa(i,:,:,is)), sum(res(l)%fa(:,i,:,is))
       !    end do
       ! end do

       ! write the checkpoint file
       if (s%propi(l)%fachk) then
          write (uout,'("# Writing Fa checkpoint file: ",A)') trim(fafname)
          call write_fachk(fafname,nbnd,nbndw,nlat,nmo,nlattot,nspin,bas%nattr,res(l)%sijtype,res(l)%fa)
       end if

       ! calculate three-body DIs, if requested
       if (s%propi(l)%di3) then
          write (uout,'("# Calculating three-atom delocalization indices")')
          if (res(l)%sijtype == sijtype_wnr) then
             call calc_di3_wannier(res(l),nmo,nbnd,nlat,bas%nattr,nspin,&
                s%propi(l)%di3_atom1,s%propi(l)%di3_atom2)
          else
             call calc_di3_psink(res(l),nmo,nbnd,nlat,bas%nattr,nspin,&
                s%f(fid)%grid%qe%kpt,s%f(fid)%grid%qe%occ,&
                s%propi(l)%di3_atom1,s%propi(l)%di3_atom2)
          end if
       end if

       ! finished the Sij and Fa successfully
999    continue

       ! deallocate
       if (allocated(res(l)%sijc)) deallocate(res(l)%sijc)
       if (allocated(res(l)%sij_wnr_imap)) deallocate(res(l)%sij_wnr_imap)

       ! wrap up
       res(l)%done = .true.
       res(l)%reason = ""
       res(l)%outmode = out_deloc
       res(l)%nlat = nlat
       res(l)%nspin = nspin
   end do ! l = 1, s%npropi

  end subroutine intgrid_deloc

  !> Write the Sij checkpoint file (DI integration).
  subroutine write_sijchk(sijfname,nbnd,nbndw,nlat,nmo,nlattot,nspin,nattr,sijtype,&
     kpt,occ,sij)
    use tools_io, only: fopen_write, fclose, ferror, faterr
    character(len=*), intent(in) :: sijfname
    integer, intent(in) :: nbnd, nbndw(2), nlat(3), nmo, nlattot, nspin, nattr, sijtype
    real*8, intent(in) :: kpt(3,nlattot)
    real*8, intent(in) :: occ(nbnd,nlattot,nspin)
    complex*16, intent(in) :: sij(:,:,:,:)

    integer :: lu

    lu = fopen_write(sijfname,"unformatted")
    if (lu < 0) goto 999
    write (lu,err=999) nbnd, nbndw, nlat, nmo, nlattot, nspin, nattr, sijtype
    write (lu,err=999) kpt
    write (lu,err=999) occ
    write (lu,err=999) sij
    call fclose(lu)

    return
999 continue
    call ferror("write_sijchk","error writing sijchk file",faterr)

  end subroutine write_sijchk

  !> Write the Sij restart file (DI integration).
  subroutine write_sijrestart(sijfname,nbnd,nbndw,nwan,nmo,nspin,nattr,sijtype,is,ibnd1,ibnd2,sij)
    use tools_io, only: fopen_write, fclose, ferror, faterr
    character(len=*), intent(in) :: sijfname
    integer, intent(in) :: nbnd, nbndw(2), nwan(3), nmo, nspin, nattr, sijtype
    integer, intent(in) :: is, ibnd1, ibnd2
    complex*16, intent(in) :: sij(:,:,:,:)

    integer :: lu

    lu = fopen_write(sijfname,"unformatted")
    if (lu < 0) goto 999
    write (lu,err=999) nbnd, nbndw, nwan, nmo, nspin, nattr, sijtype
    write (lu,err=999) is, ibnd1, ibnd2
    write (lu,err=999) sij
    call fclose(lu)

    return
999 continue
    call ferror("write_sijrestart","error writing sij restart file",faterr)

  end subroutine write_sijrestart

  !> Read the Sij restart file (DI integration). Returns true if
  !> usable. If the file is valid, also return the spin and band
  !> indices for the last calculated band pair as well as the current
  !> sij.
  function read_sijrestart(sijfname,nbnd,nbndw,nwan,nmo,nspin,nattr,sijtype,is,ibnd1,ibnd2,sij) result(valid)
    use tools_io, only: fopen_read, fclose
    character(len=*), intent(in) :: sijfname
    integer, intent(in) :: nbnd, nbndw(2), nwan(3), nmo, nspin, nattr, sijtype
    integer, intent(out) :: is, ibnd1, ibnd2
    complex*16, intent(inout) :: sij(:,:,:,:)
    logical :: valid

    integer :: lu
    integer :: nbnd_, nbndw_(2), nwan_(3), nmo_, nspin_, nattr_, sijtype_

    is = -1
    ibnd1 = -1
    ibnd2 = -1
    valid = .true.
    lu = fopen_read(sijfname,"unformatted",errstop=.false.)
    if (lu < 0) goto 999
    read (lu,err=999,end=999) nbnd_, nbndw_, nwan_, nmo_, nspin_, nattr_, sijtype_
    valid = (nbnd_ == nbnd) .and. all(nbndw_ == nbndw) .and. all(nwan_ == nwan) .and.&
       (nmo_ == nmo) .and. (nspin_ == nspin) .and. (nattr_ == nattr) .and.&
       (sijtype_ == sijtype)
    if (valid) then
       read (lu,err=999,end=999) is, ibnd1, ibnd2
       read (lu,err=999) sij
    end if
    call fclose(lu)

    return
999 continue
    if (lu > 0) call fclose(lu)
    valid = .false.

  end function read_sijrestart

  !> Write the Fa checkpoint file (DI integration).
  subroutine write_fachk(fafname,nbnd,nbndw,nlat,nmo,nlattot,nspin,nattr,sijtype,fa)
    use tools_io, only: fopen_write, fclose, ferror, faterr
    character(len=*), intent(in) :: fafname
    integer, intent(in) :: nbnd, nbndw(2), nlat(3), nmo, nlattot, nspin, nattr, sijtype
    real*8, intent(in) :: fa(:,:,:,:)

    integer :: lu

    lu = fopen_write(fafname,"unformatted")
    if (lu < 0) goto 999
    write (lu,err=999) nbnd, nbndw, nlat, nmo, nlattot, nspin, nattr, sijtype
    write (lu,err=999) fa
    call fclose(lu)

    return
999 continue
    call ferror("write_fachk","error writing fachk file",faterr)

  end subroutine write_fachk

  !> Read the header for the Sij/Fa checkpoint file (DI
  !> integration). If found and read, return .true.
  function read_chk_header(fname,nbnd,nbndw,nlat,nmo,nlattot,nspin,nattr,sijtype) result(haschk)
    use tools_io, only: fopen_read, fclose
    character(len=*), intent(in) :: fname
    integer, intent(out) :: nbnd, nbndw(2), nlat(3), nmo, nlattot, nspin, nattr, sijtype
    logical :: haschk

    integer :: lu

    inquire(file=fname,exist=haschk)
    if (.not.haschk) return
    lu = fopen_read(fname,"unformatted",errstop=.false.)
    if (lu < 0) goto 999
    read (lu,err=999,end=999) nbnd, nbndw, nlat, nmo, nlattot, nspin, nattr, sijtype
    call fclose(lu)
    return

999 continue
    if (lu > 0) call fclose(lu)
    haschk = .false.

  end function read_chk_header

  !> Read the body of the Sij checkpoint file (DI integration).
  subroutine read_sijchk_body(sijfname,kpt,occ,sij)
    use tools_io, only: fopen_read, fclose, ferror, faterr
    character(len=*), intent(in) :: sijfname
    real*8, intent(inout) :: kpt(:,:)
    real*8, intent(inout) :: occ(:,:,:)
    complex*16, intent(inout) :: sij(:,:,:,:)

    integer :: lu

    lu = fopen_read(sijfname,"unformatted")
    if (lu < 0) goto 999
    read (lu,err=999,end=999)
    read (lu,err=999,end=999) kpt
    read (lu,err=999,end=999) occ
    read (lu,err=999) sij
    call fclose(lu)

    return
999 continue
    call ferror("read_sijchk_body","error reading sijchk file",faterr)

  end subroutine read_sijchk_body

  !> Read the body of the Fa checkpoint file (DI integration).
  subroutine read_fachk_body(fafname,fa)
    use tools_io, only: fopen_read, fclose, ferror, faterr
    character(len=*), intent(in) :: fafname
    real*8, intent(inout) :: fa(:,:,:,:)

    integer :: lu

    lu = fopen_read(fafname,"unformatted")
    if (lu < 0) goto 999
    read (lu,err=999,end=999)
    read (lu,err=999) fa
    call fclose(lu)

    return
999 continue
    call ferror("read_fachk_body","error reading fachk file",faterr)

  end subroutine read_fachk_body

  !> Calculate the atomic overlap matrices (sij) from the complex
  !> Wannier functions in field fid, with the basins of the grid
  !> integration bas (bader/yt): natt1 remapped attractors, iatt =
  !> attractor mapping, ilvec = attractor lattice vector, idg1 = grid
  !> assignment to attractors in Bader. luevc are the two scratch
  !> files for the rotated evc and luevc_ibnd are the band pointers in
  !> those files.
  subroutine calc_sij_wannier(s,bas,fid,wancut,useu,restart,natt1,iatt,ilvec,idg1,luevc,luevc_ibnd,sij)
    use systemmod, only: system
    use yt, only: yt_weights
    use crystalmod, only: crystal
    use crystalseedmod, only: crystalseed
    use tools_io, only: ferror, faterr, uout, string
    use types, only: sijtype_wnr, basindat
    type(system), intent(inout) :: s
    type(basindat), intent(in) :: bas
    integer, intent(in) :: fid
    real*8, intent(in) :: wancut
    logical, intent(in) :: useu
    logical, intent(in) :: restart
    integer, intent(in) :: natt1
    integer, intent(in) :: iatt(natt1)
    integer, intent(in) :: ilvec(3,natt1)
    integer, intent(in), allocatable :: idg1(:,:,:)
    integer, intent(in) :: luevc(2)
    integer, intent(inout) :: luevc_ibnd(2)
    complex*16, intent(out) :: sij(:,:,:,:)
    character(len=:), allocatable :: errmsg_sn

    integer :: i, is, ibnd1, ibnd2, is_restart, ibnd1_restart, ibnd2_restart
    integer :: imo, imo1, ia, ja, ka, iba, ilata, jmo, jmo1, ib, jb, kb, ibb, ilatb
    integer :: n(3), nbnd, nbndw(2), nwan(3), nlat, nmo, nspin
    integer :: ncalc, m1, m2, m3, p(3)
    real*8 :: d0, d2, x(3), xs(3)
    logical :: okrestart
    type(crystalseed) :: ncseed
    type(crystal) :: nc
    logical, allocatable :: lovrlp(:,:,:,:,:,:)
    complex*16, allocatable :: psic(:,:,:), psic2(:,:,:)
    complex*16 :: padd
    complex*16, allocatable :: f1(:,:,:,:), f2(:,:,:,:)
    real*8, allocatable :: w(:,:,:)
    logical, allocatable :: wmask(:,:,:)
    character(len=:), allocatable :: restartname

    sij = 0d0
    n = s%f(s%iref)%grid%n
    nwan = s%f(fid)%grid%qe%nk
    nlat = s%f(fid)%grid%qe%nks
    nspin = s%f(fid)%grid%qe%nspin
    nbnd = s%f(fid)%grid%qe%nbnd
    nbndw = s%f(fid)%grid%qe%nbndw
    nmo = nlat * nbnd
    restartname = trim(s%f(fid)%file) // "-sijrestart"

    ! build the supercell
    ncseed%isused = .true.
    do i = 1, 3
       ncseed%m_x2c(:,i) = s%c%m_x2c(:,i) * nwan(i)
    end do
    ncseed%useabr = 2
    ncseed%nat = 0
    ncseed%havesym = 0
    ncseed%findsym = 0
    ncseed%ismolecule = s%c%ismolecule
    call nc%struct_new(ncseed,errmsg_sn)
    if (len_trim(errmsg_sn) > 0) &
       call ferror('integration',errmsg_sn,faterr)

    ! restart
    if (restart) then
       okrestart = read_sijrestart(restartname,nbnd,nbndw,nwan,nmo,nspin,natt1,sijtype_wnr,&
          is_restart,ibnd1_restart,ibnd2_restart,sij)
       if (okrestart) then
          write (uout,'("    Restarting at band (",A,",",A,") of total ",A,". Spin ",A,"/",A)') &
             string(ibnd1_restart), string(ibnd2_restart), string(nbndw(is_restart)), string(is_restart),&
             string(nspin)
       else
          sij = 0d0
       end if
    else
       okrestart = .false.
       is_restart = -1
       ibnd1_restart = -1
       ibnd2_restart = -1
    end if

    if (any(n /= s%f(fid)%grid%n)) &
       call ferror("calc_sij_wannier","inconsistent grid sizes",faterr)
    allocate(psic(n(1),n(2),n(3)))
    allocate(f1(n(1),n(2),n(3),nlat))
    allocate(f2(n(1),n(2),n(3),nlat))
    allocate(lovrlp(0:nwan(1)-1,0:nwan(2)-1,0:nwan(3)-1,0:nwan(1)-1,0:nwan(2)-1,0:nwan(3)-1))

    ! the big loop
    if (bas%imtype == imtype_yt) &
       allocate(w(n(1),n(2),n(3)),wmask(n(1),n(2),n(3)),psic2(n(1),n(2),n(3)))
    do is = 1, nspin
       if (okrestart .and. is < is_restart) cycle
       do ibnd1 = 1, nbndw(is)
          if (okrestart .and. is == is_restart .and. ibnd1 < ibnd1_restart) cycle
          ! first wannier function
          call s%f(fid)%grid%get_qe_wnr(s%c%omega,ibnd1,is,luevc,luevc_ibnd,f1)

          do ibnd2 = ibnd1, nbndw(is)
             if (okrestart .and. is == is_restart .and. ibnd1 == ibnd1_restart .and. ibnd2 <= ibnd2_restart) cycle
             ! second wannier function
             if (ibnd1 == ibnd2) then
                f2 = f1
             else
                call s%f(fid)%grid%get_qe_wnr(s%c%omega,ibnd2,is,luevc,luevc_ibnd,f2)
             endif

             ! lovrlp
             lovrlp = .true.
             if (wancut > 0d0 .and. useu) then
                d0 = (s%f(fid)%grid%qe%spread(ibnd1,is)+s%f(fid)%grid%qe%spread(ibnd2,is)) * wancut
                do imo = 1, nmo
                   call unpackidx(imo,ia,ja,ka,iba,nmo,nbnd,nwan)
                   if (iba /= ibnd1) cycle
                   do jmo = 1, nmo
                      call unpackidx(jmo,ib,jb,kb,ibb,nmo,nbnd,nwan)
                      if (ibb /= ibnd2) cycle
                      x = (s%f(fid)%grid%qe%center(:,ibnd1,is) + (/ia,ja,ka/)&
                         - (s%f(fid)%grid%qe%center(:,ibnd2,is) + (/ib,jb,kb/))) / real(nwan,8)
                      call nc%shortest(x,d2)
                      if (d2 > d0) &
                         lovrlp(ia,ja,ka,ib,jb,kb) = .false.
                   end do
                end do
             end if

             ncalc = 0
             if (bas%imtype == imtype_bader) then
                ! bader integration
                psic = 0d0
                !$omp parallel do private(ia,ja,ka,iba,ib,jb,kb,ibb,padd,imo1,jmo1,ilata,ilatb) firstprivate(psic)
                do imo = 1, nmo
                   call unpackidx(imo,ia,ja,ka,iba,nmo,nbnd,nwan)
                   if (iba /= ibnd1) cycle
                   ilata = 1 + ka + nwan(3) * (ja + nwan(2) * ia)
                   do jmo = 1, nmo
                      call unpackidx(jmo,ib,jb,kb,ibb,nmo,nbnd,nwan)
                      if (ibb /= ibnd2) cycle
                      if (.not.lovrlp(ia,ja,ka,ib,jb,kb)) cycle
                      ilatb = 1 + kb + nwan(3) * (jb + nwan(2) * ib)

                      psic = conjg(f1(:,:,:,ilata)) * f2(:,:,:,ilatb)
                      do i = 1, natt1
                         if (.not.bas%docelatom(iatt(i))) cycle
                         padd = sum(psic,idg1==i)
                         call packidx(ia-ilvec(1,i),ja-ilvec(2,i),ka-ilvec(3,i),iba,imo1,nmo,nbnd,nwan)
                         call packidx(ib-ilvec(1,i),jb-ilvec(2,i),kb-ilvec(3,i),ibb,jmo1,nmo,nbnd,nwan)
                         !$omp critical (add)
                         ncalc = ncalc + 1
                         sij(imo1,jmo1,iatt(i),is) = sij(imo1,jmo1,iatt(i),is) + padd
                         if (ibnd1 /= ibnd2) then
                            sij(jmo1,imo1,iatt(i),is) = sij(jmo1,imo1,iatt(i),is) + conjg(padd)
                         end if
                         !$omp end critical (add)
                      end do ! natt1
                   end do ! jmo
                end do ! imo
                !$omp end parallel do
             else
                ! yt integration
                psic = 0d0
                psic2 = 0d0
                w = 0d0
                wmask = .false.
                !$omp parallel do private(p,x,xs,d2,ia,ja,ka,iba,ib,jb,kb,ibb,padd,imo1,jmo1,ilata,ilatb)&
                !$omp firstprivate(psic,psic2,w,wmask)
                do i = 1, natt1
                   if (.not.bas%docelatom(iatt(i))) cycle
                   call yt_weights(bas%yt,iatt(i),w)
                   wmask = .false.
                   do m3 = 1, n(3)
                      do m2 = 1, n(2)
                         do m1 = 1, n(1)
                            if (abs(w(m1,m2,m3)) < 1d-15) cycle
                            p = (/m1,m2,m3/)
                            x = real(p-1,8) / n - bas%xattr(:,iatt(i))
                            xs = x
                            call s%c%shortest(xs,d2)
                            p = nint(x - s%c%c2x(xs))
                            wmask(m1,m2,m3) = all(p == ilvec(:,i))
                         end do
                      end do
                   end do

                   psic2 = 0d0
                   do imo = 1, nmo
                      call unpackidx(imo,ia,ja,ka,iba,nmo,nbnd,nwan)
                      if (iba /= ibnd1) cycle
                      ilata = 1 + ka + nwan(3) * (ja + nwan(2) * ia)
                      where (wmask)
                         psic2 = conjg(f1(:,:,:,ilata)) * w
                      end where

                      do jmo = 1, nmo
                         call unpackidx(jmo,ib,jb,kb,ibb,nmo,nbnd,nwan)
                         if (ibb /= ibnd2) cycle
                         if (.not.lovrlp(ia,ja,ka,ib,jb,kb)) cycle
                         ilatb = 1 + kb + nwan(3) * (jb + nwan(2) * ib)
                         where (wmask)
                            psic =  psic2 * f2(:,:,:,ilatb)
                         end where

                         padd = sum(psic,wmask)
                         call packidx(ia-ilvec(1,i),ja-ilvec(2,i),ka-ilvec(3,i),iba,imo1,nmo,nbnd,nwan)
                         call packidx(ib-ilvec(1,i),jb-ilvec(2,i),kb-ilvec(3,i),ibb,jmo1,nmo,nbnd,nwan)
                         !$omp critical (add)
                         ncalc = ncalc + 1
                         sij(imo1,jmo1,iatt(i),is) = sij(imo1,jmo1,iatt(i),is) + padd
                         if (ibnd1 /= ibnd2) then
                            sij(jmo1,imo1,iatt(i),is) = sij(jmo1,imo1,iatt(i),is) + conjg(padd)
                         end if
                         !$omp end critical (add)
                      end do ! jmo
                   end do ! imo
                end do ! i = 1, natt1
                !$omp end parallel do
             end if ! bas%imtype == bader/yt


             if (restart) &
                call write_sijrestart(restartname,nbnd,nbndw,nwan,nmo,nspin,natt1,sijtype_wnr,is,ibnd1,ibnd2,sij)
             write (uout,'("    Bands (",A,",",A,") of total ",A,". Spin ",A,"/",A,". Overlaps: ",A,"/",A)') &
                string(ibnd1), string(ibnd2), string(nbndw(is)), string(is), string(nspin),&
                string(ncalc), string(natt1*nlat*nlat)
          end do ! ibnd2
       end do ! ibnd1
    end do ! is

    ! clean up
    deallocate(f1,f2,psic,lovrlp)
    if (bas%imtype == imtype_yt) &
       deallocate(w,wmask,psic2)

    ! scale
    sij = sij * s%c%omega / (n(1)*n(2)*n(3))

  end subroutine calc_sij_wannier

  !> Calculate the atomic overlap matrices (sij) from the Bloch
  !> functions in field fid, with the basins of the grid integration
  !> bas (bader/yt): natt1 remapped attractors, iatt = attractor
  !> mapping, ilvec = attractor lattice vector, idg1 = grid assignment
  !> to attractors in Bader (not allocated in YT).
  subroutine calc_sij_psink(s,bas,fid,restart,natt1,iatt,ilvec,idg1,sij)
    use systemmod, only: system
    use yt, only: yt_weights
    use crystalmod, only: crystal
    use tools_io, only: ferror, faterr, uout, string, fopen_read, fclose
    use types, only: sijtype_psink, basindat
    use param, only: tpi, img
    type(system), intent(inout) :: s
    type(basindat), intent(in) :: bas
    integer, intent(in) :: fid
    logical, intent(in) :: restart
    integer, intent(in) :: natt1
    integer, intent(in) :: iatt(natt1)
    integer, intent(in) :: ilvec(3,natt1)
    integer, intent(in), allocatable :: idg1(:,:,:)
    complex*16, intent(out) :: sij(:,:,:,:)

    integer :: n(3), is, ik, ibnd, ik1, ibnd1, ik2, ibnd2, nks, nbnd, nspin
    integer :: imo1, imo2, nmo, nbndw(2)
    integer :: i, m1, m2, m3, p(3), nlat(3)
    real*8 :: x(3), xs(3), d2, kdif(3)
    complex*16, allocatable :: psi1(:,:,:), psi2(:,:,:), psic(:,:,:), evcall(:,:,:,:), rseq(:)
    real*8, allocatable :: w(:,:,:)
    logical, allocatable :: wmask(:,:,:)
    integer :: luc, ireg
    logical :: okrestart
    integer :: is_restart, imo1_restart, idum
    character(len=:), allocatable :: restartname

    ! initialize
    sij = 0d0
    n = s%f(s%iref)%grid%n
    nlat = s%f(fid)%grid%qe%nk
    nks = s%f(fid)%grid%qe%nks
    nspin = s%f(fid)%grid%qe%nspin
    nbnd = s%f(fid)%grid%qe%nbnd
    nbndw = s%f(fid)%grid%qe%nbndw
    nmo = nks * nbnd
    restartname = trim(s%f(fid)%file) // "-sijrestart"

    ! check consistency
    if (any(n /= s%f(fid)%grid%n)) &
       call ferror("calc_sij_psink","inconsistent grid sizes",faterr)

    ! open the pwc file
    luc = fopen_read(s%f(fid)%grid%qe%fpwc,form="unformatted")

    ! skip the header of the pwc file
    if (s%f(fid)%grid%qe%gamma_only) then
       ireg = 18
    else
       ireg = 17
    end if

    ! read all the evc from the pwc file and close it
    allocate(evcall(maxval(s%f(fid)%grid%qe%ngk(1:nks)),nbnd,nks,nspin))
    evcall = 0d0
    do i = 1, ireg
       read (luc)
    end do
    do is = 1, nspin
       do ik = 1, nks
          do ibnd = 1, nbnd
             read (luc) evcall(1:s%f(fid)%grid%qe%ngk(ik),ibnd,ik,is)
          end do
       end do
    end do
    call fclose(luc)

    ! allocate work space
    allocate(psi1(n(1),n(2),n(3)),psi2(n(1),n(2),n(3)),rseq(n(1)*n(2)*n(3)))

    ! restart
    if (restart) then
       okrestart = read_sijrestart(restartname,nbnd,nbndw,nlat,nmo,nspin,natt1,sijtype_psink,&
          is_restart,imo1_restart,idum,sij)
       if (okrestart) then
          ibnd1 = modulo(imo1_restart-1,nbnd) + 1
          ik1 = (imo1_restart-1) / nbnd + 1
          write (uout,'("    Restarting at state k=",A," n=",A," of total (k=",A,",n=",A,"). Spin ",A,"/",A)') &
             string(ik1), string(ibnd1), string(nks), string(nbndw(is_restart)), string(is_restart), string(nspin)
       else
          sij = 0d0
       end if
    else
       okrestart = .false.
       is_restart = -1
       imo1_restart = -1
    end if

    ! the big loop
    if (bas%imtype == imtype_yt) &
       allocate(w(n(1),n(2),n(3)),wmask(n(1),n(2),n(3)),psic(n(1),n(2),n(3)))
    do is = 1, nspin
       if (okrestart .and. is < is_restart) cycle
       do imo1 = 1, nmo
          if (okrestart .and. is == is_restart .and. imo1 <= imo1_restart) cycle
          ibnd1 = modulo(imo1-1,nbnd) + 1
          ik1 = (imo1-1) / nbnd + 1
          if (ibnd1 > nbndw(is)) cycle

          rseq = 0d0
          rseq(s%f(fid)%grid%qe%nl(s%f(fid)%grid%qe%igk_k(1:s%f(fid)%grid%qe%ngk(ik1),ik1))) = &
             evcall(1:s%f(fid)%grid%qe%ngk(ik1),ibnd1,ik1,is)
          psi1 = reshape(rseq,shape(psi1))
          call cfftnd(3,n,+1,psi1)

          !$omp parallel do private(ibnd2,ik2,kdif,p,x,xs,d2) &
          !$omp             firstprivate(rseq,psi2,psic,w,wmask)
          do imo2 = imo1, nmo
             ibnd2 = modulo(imo2-1,nbnd) + 1
             ik2 = (imo2-1) / nbnd + 1
             if (ibnd2 > nbndw(is)) cycle

             rseq = 0d0
             rseq(s%f(fid)%grid%qe%nl(s%f(fid)%grid%qe%igk_k(1:s%f(fid)%grid%qe%ngk(ik2),ik2))) = &
                evcall(1:s%f(fid)%grid%qe%ngk(ik2),ibnd2,ik2,is)
             psi2 = reshape(rseq,shape(psi2))
             call cfftnd(3,n,+1,psi2)

             psic = conjg(psi1) * psi2
             kdif = s%f(fid)%grid%qe%kpt(:,ik1) - s%f(fid)%grid%qe%kpt(:,ik2)
             do m3 = 1, n(3)
                do m2 = 1, n(2)
                   do m1 = 1, n(1)
                      psic(m1,m2,m3) = psic(m1,m2,m3) * exp(-tpi*img*(&
                         kdif(1)*(real(m1-1,8)/real(n(1),8))+&
                         kdif(2)*(real(m2-1,8)/real(n(2),8))+&
                         kdif(3)*(real(m3-1,8)/real(n(3),8))))
                   end do
                end do
             end do

             if (bas%imtype == imtype_bader) then
                do i = 1, natt1
                   if (bas%docelatom(iatt(i))) then
                      sij(imo1,imo2,iatt(i),is) = sij(imo1,imo2,iatt(i),is) + &
                         sum(psic,idg1==i) * exp(tpi*img*(kdif(1)*ilvec(1,i)+kdif(2)*ilvec(2,i)+kdif(3)*ilvec(3,i)))
                   end if
                end do ! natt1
             else
                ! yt integration
                w = 0d0
                wmask = .false.
                do i = 1, natt1
                   if (.not.bas%docelatom(iatt(i))) cycle
                   call yt_weights(bas%yt,iatt(i),w)
                   wmask = .false.
                   do m3 = 1, n(3)
                      do m2 = 1, n(2)
                         do m1 = 1, n(1)
                            if (abs(w(m1,m2,m3)) < 1d-15) cycle
                            p = (/m1,m2,m3/)
                            x = real(p-1,8) / n - bas%xattr(:,iatt(i))
                            xs = x
                            call s%c%shortest(xs,d2)
                            p = nint(x - s%c%c2x(xs))
                            wmask(m1,m2,m3) = all(p == ilvec(:,i))
                         end do
                      end do
                   end do

                   where (wmask)
                      psi2 = w * psic
                   end where

                   sij(imo1,imo2,iatt(i),is) = sij(imo1,imo2,iatt(i),is) + &
                      sum(psi2,wmask) * exp(tpi*img*(kdif(1)*ilvec(1,i)+kdif(2)*ilvec(2,i)+kdif(3)*ilvec(3,i)))
                end do
             end if ! bas%imtype == bader/yt
          end do ! imo2
          !$omp end parallel do
          write (uout,'("    State k=",A," n=",A," of total (k=",A,",n=",A,"). Spin ",A,"/",A)') &
             string(ik1), string(ibnd1), string(nks), string(nbndw(is)), string(is), string(nspin)
          if (restart) &
             call write_sijrestart(restartname,nbnd,nbndw,nlat,nmo,nspin,natt1,sijtype_psink,is,imo1,-1,sij)
       end do ! imo1
    end do ! is

    ! clean up
    deallocate(evcall,psi1,psi2)
    if (allocated(w)) deallocate(w)
    if (allocated(wmask)) deallocate(wmask)
    if (allocated(psic)) deallocate(psic)

    ! other half of the sij matrix
    do is = 1, nspin
       do imo1 = 1, nmo
          do imo2 = imo1+1, nmo
             sij(imo2,imo1,:,is) = conjg(sij(imo1,imo2,:,is))
          end do
       end do
    end do

    ! scale
    sij = sij / (n(1)*n(2)*n(3))

  end subroutine calc_sij_psink

  !> Calculate the Fa matrix from the Sij matrix, wannier version
  subroutine calc_fa_wannier(res,nmo,nbnd,nlat,nattr,nspin)
    use types, only: int_result
    type(int_result), intent(inout) :: res
    integer, intent(in) :: nmo, nbnd, nlat(3), nattr, nspin

    integer :: iat_a, iat_b, rat_b, nlattot
    integer :: is, imo, jmo, ia, ja, ka, iba, ib, jb, kb, ibb
    real*8 :: fac

    real*8, allocatable :: faloc(:,:,:)
    logical, allocatable :: useovrlp(:,:,:)
    real*8, parameter :: ovrlp_thr = 1d-50

    ! number of lattice vectors
    nlattot = nlat(1)*nlat(2)*nlat(3)

    ! flag which overlaps will be used
    allocate(useovrlp(nmo,nmo,nspin))
    useovrlp = .true.
    do is = 1, nspin
       do imo = 1, nmo
          do jmo = imo, nmo
             useovrlp(imo,jmo,is) = (maxval(abs(res%sijc(imo,jmo,:,is))) >= ovrlp_thr)
          end do
       end do
    end do

    ! calculate Fa matrix. Accumulate directly into a thread-local array (reduction)
    allocate(res%fa(nattr,nattr,nlat(1)*nlat(2)*nlat(3),nspin))
    allocate(faloc(nattr,nattr,nlattot))
    res%fa = 0d0
    do is = 1, nspin
       faloc = 0d0
       !$omp parallel do private(ia,ja,ka,iba,ib,jb,kb,ibb,fac) reduction(+:faloc)
       do imo = 1, nmo
          call unpackidx(imo,ia,ja,ka,iba,nmo,nbnd,nlat)
          do jmo = imo, nmo
             call unpackidx(jmo,ib,jb,kb,ibb,nmo,nbnd,nlat)
             if (.not.useovrlp(imo,jmo,is)) cycle

             if (imo == jmo) then
                fac = 1d0
             else
                fac = 2d0
             end if
             do iat_a = 1, nattr
                do iat_b = 1, nattr
                   do rat_b = 1, nlattot
                      faloc(iat_a,iat_b,rat_b) = faloc(iat_a,iat_b,rat_b) + &
                         fac * real(res%sijc(jmo,imo,iat_a,is) * &
                         res%sijc(res%sij_wnr_imap(imo,rat_b),res%sij_wnr_imap(jmo,rat_b),iat_b,is),8)
                   end do
                end do
             end do
          end do
       end do
       !$omp end parallel do
       res%fa(:,:,:,is) = faloc
    end do
    deallocate(faloc)

  end subroutine calc_fa_wannier

  !> Calculate the three-body DIs, wannier version
  subroutine calc_di3_wannier(res,nmo,nbnd,nlat,nattr,nspin,atom1,atom2)
    use types, only: int_result
    type(int_result), intent(inout) :: res
    integer, intent(in) :: nmo, nbnd, nlat(3), nattr, nspin
    integer, intent(in) :: atom1, atom2(4)

    integer :: i, j, k, n
    integer :: iat_a, iat_b, iat_c, rat_b, rat_c
    integer :: iat_a_ini, iat_a_end, iat_b_ini, iat_b_end, rat_b_ini, rat_b_end
    integer :: is, imo, jmo, kmo, ia, ja, ka, iba, ib, jb, kb, ibb
    integer :: ic, jc, kc, icc, nlattot
    real*8 :: fac

    real*8, allocatable :: f3loc(:,:,:,:,:)
    logical, allocatable :: useovrlp(:,:,:)
    real*8, parameter :: ovrlp_thr = 1d-50

    ! number of lattice vectors
    nlattot = nlat(1)*nlat(2)*nlat(3)

    ! set limits for the sums
    iat_a_ini = 1
    iat_a_end = nattr
    if (atom1 > 0 .and. atom1 <= nattr) then
       iat_a_ini = atom1
       iat_a_end = atom1
    end if
    iat_b_ini = 1
    iat_b_end = nattr
    rat_b_ini = 1
    rat_b_end = nlattot
    if (atom2(1) > 0 .and. atom2(1) <= nattr) then
       iat_b_ini = atom2(1)
       iat_b_end = atom2(1)
       n = 0
       loopi: do i = 0, nlat(1)-1
          do j = 0, nlat(2)-1
             do k = 0, nlat(3)-1
                n = n + 1
                if (i == modulo(atom2(2),nlat(1)) .and. j == modulo(atom2(3),nlat(2)) .and.&
                   k == modulo(atom2(4),nlat(3))) then
                   rat_b_ini = n
                   rat_b_end = n
                   exit loopi
                end if
             end do
          end do
       end do loopi
    end if

    ! flag which overlaps will be used
    allocate(useovrlp(nmo,nmo,nspin))
    useovrlp = .true.
    do is = 1, nspin
       do imo = 1, nmo
          do jmo = imo, nmo
             useovrlp(imo,jmo,is) = (maxval(abs(res%sijc(imo,jmo,:,is))) >= ovrlp_thr)
          end do
       end do
    end do

    ! three-atom indices. Accumulate directly into a thread-local array (reduction)
    allocate(res%fa3(nattr,nattr,nlattot,nattr,nlattot,nspin))
    allocate(f3loc(nattr,nattr,nlattot,nattr,nlattot))
    res%fa3 = 0d0
    do is = 1, nspin
       f3loc = 0d0
       !$omp parallel do private(ia,ja,ka,iba,ib,jb,kb,ibb,ic,jc,kc,icc,fac) reduction(+:f3loc)
       do imo = 1, nmo
          call unpackidx(imo,ia,ja,ka,iba,nmo,nbnd,nlat)
          do jmo = 1, nmo
             call unpackidx(jmo,ib,jb,kb,ibb,nmo,nbnd,nlat)
             if (.not.useovrlp(imo,jmo,is)) cycle
             do kmo = 1, nmo
                call unpackidx(jmo,ic,jc,kc,icc,nmo,nbnd,nlat)
                if (.not.useovrlp(imo,kmo,is)) cycle
                if (.not.useovrlp(jmo,kmo,is)) cycle

                do iat_a = iat_a_ini, iat_a_end
                   do iat_b = iat_b_ini, iat_b_end
                      do rat_b = rat_b_ini, rat_b_end
                         do iat_c = 1, nattr
                            do rat_c = 1, nlattot
                               f3loc(iat_a,iat_b,rat_b,iat_c,rat_c) = f3loc(iat_a,iat_b,rat_b,iat_c,rat_c) + &
                                  real(res%sijc(imo,kmo,iat_a,is) * &
                                  res%sijc(res%sij_wnr_imap(jmo,rat_b),res%sij_wnr_imap(imo,rat_b),iat_b,is) * &
                                  res%sijc(res%sij_wnr_imap(kmo,rat_c),res%sij_wnr_imap(jmo,rat_c),iat_c,is),8) + &
                                  real(res%sijc(imo,kmo,iat_a,is) * &
                                  res%sijc(res%sij_wnr_imap(kmo,rat_b),res%sij_wnr_imap(jmo,rat_b),iat_b,is) * &
                                  res%sijc(res%sij_wnr_imap(jmo,rat_c),res%sij_wnr_imap(imo,rat_c),iat_c,is),8)
                            end do ! rat_c
                         end do ! iat_c
                      end do ! rat_b
                   end do ! iat_b
                end do ! iat_a
             end do ! kmo
          end do ! jmo
       end do ! imo
       !$omp end parallel do
       res%fa3(:,:,:,:,:,is) = f3loc
    end do ! is
    res%fa3 = 0.5d0 * res%fa3
    deallocate(f3loc)

    write (*,*) "xx checking individual values of DI3"
    do is = 1, nspin
       do iat_a = iat_a_ini, iat_a_end
          do iat_b = iat_b_ini, iat_b_end
             do rat_b = rat_b_ini, rat_b_end
                do iat_c = 1, nattr
                   do rat_c = 1, nlattot
                      write (*,'("is=",I1," A:",I2," B:",I2,"/",I2," C:",I2,"/",I2," = ",F15.8)') &
                         is, iat_a, iat_b, rat_b, iat_c, rat_c, res%fa3(iat_a,iat_b,rat_b,iat_c,rat_c,is)
                   end do
                end do
             end do
          end do
       end do
    end do
    write (*,*) "fin"

    ! write (*,*) "xx checking consistency between fa and fa3"
    ! do is = 1, nspin
    !    do iat_a = iat_a_ini, iat_a_end
    !       do iat_b = iat_b_ini, iat_b_end
    !          do rat_b = rat_b_ini, rat_b_end
    !             write (*,'(I3," ",I3," ",I3," ",4(F20.12," "))') iat_a, iat_b, rat_b,&
    !                abs(res%fa(iat_a,iat_b,rat_b,is)-sum(res%fa3(iat_a,iat_b,rat_b,:,:,is))),&
    !                abs(res%fa(iat_a,iat_b,rat_b,is)/sum(res%fa3(iat_a,iat_b,rat_b,:,:,is))),&
    !                abs(res%fa(iat_a,iat_b,rat_b,is)),sum(res%fa3(iat_a,iat_b,rat_b,:,:,is))
    !          end do
    !       end do
    !    end do
    ! end do
    ! stop 1

  end subroutine calc_di3_wannier

  !> Calculate the Fa matrix from the Sij matrix, psink version
  subroutine calc_fa_psink(res,nmo,nbnd,nlat,nattr,nspin,kpt,occ)
    use types, only: int_result
    use param, only: tpi, img
    type(int_result), intent(inout) :: res
    integer, intent(in) :: nmo, nbnd, nlat(3), nattr, nspin
    real*8, intent(in) :: kpt(:,:), occ(:,:,:)

    integer :: i, j, is, k, ia, ja, ka, imo1, ik1, ibnd1, imo2, ik2, ibnd2
    real*8 :: kdif(3), fspin
    integer :: nlattot

    ! set the spin multiplier
    if (nspin == 1) then
       fspin = 2d0
    else
       fspin = 1d0
    end if

    nlattot = nlat(1)*nlat(2)*nlat(3)
    allocate(res%fa(nattr,nattr,nlattot,nspin))
    res%fa = 0d0
    do is = 1, nspin
       !$omp parallel do collapse(2) private(k,imo1,ibnd1,ik1,imo2,ibnd2,ik2,kdif)
       do i = 1, nattr
          do j = 1, nattr

             k = 0
             do ia = 0, nlat(1)-1
                do ja = 0, nlat(2)-1
                   do ka = 0, nlat(3)-1
                      k = k + 1

                      do imo1 = 1, nmo
                         ibnd1 = modulo(imo1-1,nbnd) + 1
                         ik1 = (imo1-1) / nbnd + 1
                         do imo2 = 1, nmo
                            ibnd2 = modulo(imo2-1,nbnd) + 1
                            ik2 = (imo2-1) / nbnd + 1

                            kdif = kpt(:,ik2) - kpt(:,ik1)
                            res%fa(i,j,k,is) = res%fa(i,j,k,is) + occ(ibnd1,ik1,is) * occ(ibnd2,ik2,is) * &
                               real(res%sijc(imo2,imo1,i,is) * res%sijc(imo1,imo2,j,is) * &
                               exp(tpi*img*(kdif(1)*ia+kdif(2)*ja+kdif(3)*ka)),8)
                         end do ! imo2 = imo1, nmo
                      end do ! imo1 = 1, nmo
                   end do ! ka = 0, nlat(3)-1
                end do ! ja = 0, nlat(2)-1
             end do ! ia = 0, nlat(1)-1
          end do ! j = 1, nattr
       end do ! i = 1, nattr
       !$omp end parallel do
    end do ! is = 1, nspin

    res%fa = res%fa / (fspin*fspin)

  end subroutine calc_fa_psink

  !> Calculate the Fa matrix from the Sij matrix, psink version
  subroutine calc_di3_psink(res,nmo,nbnd,nlat,nattr,nspin,kpt,occ,atom1,atom2)
    use types, only: int_result
    use param, only: tpi, img
    type(int_result), intent(inout) :: res
    integer, intent(in) :: nmo, nbnd, nlat(3), nattr, nspin
    real*8, intent(in) :: kpt(:,:), occ(:,:,:)
    integer, intent(in) :: atom1, atom2(4)

    integer :: i, j, is, k, n
    real*8 :: kdifb(3), kdifc(3), fspin, pfac, rtmp, ofac
    integer :: nlattot
    integer :: imo, jmo, kmo
    integer :: ibnd, jbnd, kbnd, ik, jk, kk
    integer :: iat_a, iat_b, iat_c, rat_b, rat_c
    integer :: iat_a_ini, iat_a_end, iat_b_ini, iat_b_end, rat_b_ini, rat_b_end

    real*8, allocatable :: f3loc(:,:,:,:,:)
    logical, allocatable :: useovrlp(:,:,:)
    real*8, parameter :: ovrlp_thr = 1d-50

    real*8, allocatable :: lvec(:,:)

    ! number of lattice vectors
    nlattot = nlat(1)*nlat(2)*nlat(3)

    ! set limits for the sums
    iat_a_ini = 1
    iat_a_end = nattr
    if (atom1 > 0 .and. atom1 <= nattr) then
       iat_a_ini = atom1
       iat_a_end = atom1
    end if
    iat_b_ini = 1
    iat_b_end = nattr
    rat_b_ini = 1
    rat_b_end = nlattot
    if (atom2(1) > 0 .and. atom2(1) <= nattr) then
       iat_b_ini = atom2(1)
       iat_b_end = atom2(1)
       n = 0
       loopi: do i = 0, nlat(1)-1
          do j = 0, nlat(2)-1
             do k = 0, nlat(3)-1
                n = n + 1
                if (i == modulo(atom2(2),nlat(1)) .and. j == modulo(atom2(3),nlat(2)) .and.&
                   k == modulo(atom2(4),nlat(3))) then
                   rat_b_ini = n
                   rat_b_end = n
                   exit loopi
                end if
             end do
          end do
       end do loopi
    end if

    ! list of lattice vectors
    allocate(lvec(3,nlattot))
    nlattot = 0
    do i = 0, nlat(1)-1
       do j = 0, nlat(2)-1
          do k = 0, nlat(3)-1
             nlattot = nlattot + 1
             lvec(1,nlattot) = real(i,8)
             lvec(2,nlattot) = real(j,8)
             lvec(3,nlattot) = real(k,8)
          end do
       end do
    end do

    ! flag which overlaps will be used
    allocate(useovrlp(nmo,nmo,nspin))
    useovrlp = .true.
    do is = 1, nspin
       do imo = 1, nmo
          do jmo = imo, nmo
             useovrlp(imo,jmo,is) = (maxval(abs(res%sijc(imo,jmo,:,is))) >= ovrlp_thr)
          end do
       end do
    end do

    ! three-atom index calculation. Accumulate into a thread-local array (reduction)
    allocate(res%fa3(nattr,nattr,nlattot,nattr,nlattot,nspin))
    allocate(f3loc(nattr,nattr,nlattot,nattr,nlattot))
    res%fa3 = 0d0
    do is = 1, nspin
       f3loc = 0d0
       !$omp parallel do private(ibnd,ik,jbnd,jk,kbnd,kk,kdifb,kdifc,pfac,rtmp,ofac) reduction(+:f3loc)
       do imo = 1, nmo
          ibnd = modulo(imo-1,nbnd) + 1
          ik = (imo-1) / nbnd + 1
          do jmo = 1, nmo
             if (.not.useovrlp(imo,jmo,is)) cycle
             jbnd = modulo(jmo-1,nbnd) + 1
             jk = (jmo-1) / nbnd + 1
             do kmo = 1, nmo
                if (.not.useovrlp(imo,kmo,is)) cycle
                if (.not.useovrlp(jmo,kmo,is)) cycle
                kbnd = modulo(kmo-1,nbnd) + 1
                kk = (kmo-1) / nbnd + 1

                ! occupation factor is constant over the atom/lattice sums; fold
                ! it in so we can accumulate straight into the reduction array
                ofac = occ(ibnd,ik,is) * occ(jbnd,jk,is) * occ(kbnd,kk,is)
                do iat_a = iat_a_ini, iat_a_end
                   do iat_b = iat_b_ini, iat_b_end
                      do rat_b = rat_b_ini, rat_b_end
                         do iat_c = 1, nattr
                            do rat_c = 1, nlattot
                               kdifb = kpt(:,ik) - kpt(:,jk)
                               kdifc = kpt(:,jk) - kpt(:,kk)
                               pfac = kdifb(1)*lvec(1,rat_b)+kdifb(2)*lvec(2,rat_b)+kdifb(3)*lvec(3,rat_b) +&
                                  kdifc(1)*lvec(1,rat_c)+kdifc(2)*lvec(2,rat_c)+kdifc(3)*lvec(3,rat_c)
                               rtmp = real(res%sijc(imo,kmo,iat_a,is)*res%sijc(jmo,imo,iat_b,is)*res%sijc(kmo,jmo,iat_c,is)*&
                                  exp(tpi*img*pfac),8)

                               kdifb = kpt(:,jk) - kpt(:,kk)
                               kdifc = kpt(:,jk) - kpt(:,ik)
                               pfac = kdifb(1)*lvec(1,rat_b)+kdifb(2)*lvec(2,rat_b)+kdifb(3)*lvec(3,rat_b) +&
                                  kdifc(1)*lvec(1,rat_c)+kdifc(2)*lvec(2,rat_c)+kdifc(3)*lvec(3,rat_c)
                               rtmp = rtmp + real(res%sijc(imo,kmo,iat_a,is)*res%sijc(kmo,jmo,iat_b,is)*res%sijc(jmo,imo,iat_c,is)*&
                                  exp(tpi*img*pfac),8)

                               f3loc(iat_a,iat_b,rat_b,iat_c,rat_c) = f3loc(iat_a,iat_b,rat_b,iat_c,rat_c) + rtmp * ofac
                            end do ! rat_c
                         end do ! iat_c
                      end do ! rat_b
                   end do ! iat_b
                end do ! iat_a
             end do ! kmo = 1, nmo
          end do ! jmo = 1, nmo
       end do ! imo = 1, nmo
       !$omp end parallel do
       res%fa3(:,:,:,:,:,is) = f3loc
    end do ! is = 1, nspin
    deallocate(f3loc)

    ! set the spin multiplier
    if (nspin == 1) then
       fspin = 2d0
    else
       fspin = 1d0
    end if
    res%fa3 = 0.5d0 * res%fa3 / (fspin*fspin*fspin)

    ! do is = 1, nspin
    !    do iat_a = iat_a_ini, iat_a_end
    !       do iat_b = iat_b_ini, iat_b_end
    !          do rat_b = rat_b_ini, rat_b_end
    !             do iat_c = 1, nattr
    !                do rat_c = 1, nlattot
    !                   write (*,'("is=",I1," A:",I2," B:",I2,"/",I2," C:",I2,"/",I2," = ",F15.8)') &
    !                      is, iat_a, iat_b, rat_b, iat_c, rat_c, res%fa3(iat_a,iat_b,rat_b,iat_c,rat_c,is)
    !                end do
    !             end do
    !          end do
    !       end do
    !    end do
    ! end do
    ! write (*,*) "fin"

    ! write (*,*) "xx checking consistency between fa and fa3"
    ! do is = 1, nspin
    !    do iat_a = iat_a_ini, iat_a_end
    !       do iat_b = iat_b_ini, iat_b_end
    !          do rat_b = rat_b_ini, rat_b_end
    !             write (*,'(I3," ",I3," ",I3," ",4(F20.12," "))') iat_a, iat_b, rat_b,&
    !                abs(res%fa(iat_a,iat_b,rat_b,is)-sum(res%fa3(iat_a,iat_b,rat_b,:,:,is))),&
    !                abs(res%fa(iat_a,iat_b,rat_b,is)/sum(res%fa3(iat_a,iat_b,rat_b,:,:,is))),&
    !                abs(res%fa(iat_a,iat_b,rat_b,is)),sum(res%fa3(iat_a,iat_b,rat_b,:,:,is))
    !          end do
    !       end do
    !    end do
    ! end do
    ! stop 1

  end subroutine calc_di3_psink

  ! Calculate the information necessary to relate Sij^{A+R} to Sij^A.
  ! This information is different if Sij is calculated in terms of
  ! wannier functions (i,j=nR) or bloch functions (i,j=nk).
  subroutine find_sij_translations(res,nmo,nbnd,nlat,nlattot)
    use types, only: int_result, sijtype_wnr
    type(int_result), intent(inout) :: res
    integer, intent(in) :: nmo, nbnd, nlat(3), nlattot

    integer :: imo, ia, ja, ka, iba, k, ic, jc, kc, idx(3)

    if (res%sijtype /= sijtype_wnr) return

    ! translations for Sij from wannier functions

    ! Wannier functions:
    !     S_{nR,n'R'}^{A+R''} = S_{nR-R'',n'R'-R''}^{A}
    ! !! S(imo,1) translated by lattice vector k is S(imap(imo,k),1) !!
    if (allocated(res%sij_wnr_imap)) deallocate(res%sij_wnr_imap)
    allocate(res%sij_wnr_imap(nmo,nlattot))
    do imo = 1, nmo
       call unpackidx(imo,ia,ja,ka,iba,nmo,nbnd,nlat)
       k = 0
       do ic = 0, nlat(1)-1
          do jc = 0, nlat(2)-1
             do kc = 0, nlat(3)-1
                k = k + 1
                idx = (/ia-ic, ja-jc, ka-kc/)
                idx = modulo(idx,nlat)
                call packidx(idx(1),idx(2),idx(3),iba,res%sij_wnr_imap(imo,k),nmo,nbnd,nlat)
             end do
          end do
       end do
    end do

  end subroutine find_sij_translations

  ! Check the sanity of the sij matrix using the orthogonality and
  ! number of electron relations.
  subroutine check_sij_sanity(res,qe,nspin,nmo,nbnd,nlat,nlattot)
    use types, only: int_result, sijtype_wnr
    use grid3mod, only: qedat
    use param, only: tpi, img
    type(int_result), intent(in) :: res
    type(qedat), intent(in) :: qe
    integer, intent(in) :: nspin, nmo, nbnd, nlat(3), nlattot

    integer :: is, imo, jmo, k, l1, l2, l3
    integer :: ik1, ibnd1, ik2, ibnd2
    real*8 :: fspin, kdif(3), delta(3)
    complex*16 :: asum, saux

    ! set the spin multiplier
    if (nspin == 1) then
       fspin = 2d0
    else
       fspin = 1d0
    end if

    if (res%sijtype == sijtype_wnr) then
       ! checking sij from wannier functions

       ! sum_AR Sij^(A+R) = delta_ij
       do is = 1, nspin
          do imo = 1, nmo
             do jmo = 1, nmo
                asum = 0d0
                do k = 1, nlattot
                   asum = asum + sum(res%sijc(res%sij_wnr_imap(imo,k),res%sij_wnr_imap(jmo,k),:,is))
                end do
                write (*,*) is, imo, jmo, asum
             end do
          end do
       end do

       ! sum_i sum_A Sii^A = N
       do is = 1, nspin
          asum = 0d0
          do imo = 1, nmo
             asum = asum + sum(res%sijc(imo,imo,:,is))
          end do
          write (*,*) is, asum * fspin
       end do
    else
       ! sum_AR Sij^(A+R) = delta_ij
       do is = 1, nspin
          imo = 0
          do ik1 = 1, nlattot
             do ibnd1 = 1, nbnd
                imo = imo + 1

                jmo = 0
                do ik2 = 1, nlattot
                   do ibnd2 = 1, nbnd
                      jmo = jmo + 1

                      kdif = qe%kpt(:,ik2) - qe%kpt(:,ik1)

                      saux = 0d0
                      do l1 = 1, nlat(1)
                         do l2 = 1, nlat(2)
                            do l3 = 1, nlat(3)
                               delta = real((/l1,l2,l3/)-1,8)
                               saux = saux + exp(tpi*img*(kdif(1)*l1+kdif(2)*l2+kdif(3)*l3))
                            end do
                         end do
                      end do
                      saux = saux

                      asum = sum(res%sijc(imo,jmo,:,is)) * saux / real(nlat(1)*nlat(2)*nlat(3),8)
                      write (*,*) is, imo, jmo, asum
                   end do
                end do
             end do
          end do
       end do

       ! sum_i sum_A Sii^A = N
       do is = 1, nspin
          asum = 0d0
          imo = 0
          do ik1 = 1, nlattot
             do ibnd1 = 1, nbnd
                imo = imo + 1
                asum = asum + qe%occ(ibnd1,ik1,is) * sum(res%sijc(imo,imo,:,is))
             end do
          end do
          write (*,*) is, asum
       end do
    end if

  end subroutine check_sij_sanity

  !> Dummy function for quadpack integration
  function quadpack_f(x,unit,xnuc) result(res)
    use systemmod, only: sy

    real*8, intent(in) :: x
    real*8, intent(in) :: unit(3)
    real*8, intent(in) :: xnuc(3)
    real*8 :: res(sy%npropi)

    real*8 :: xaux(3)

    xaux = xnuc + x * unit
    call sy%grdall(xaux,res)
    res = res * x * x

  end function quadpack_f

  !> Write calculated multipole moments to the output. bas =
  !> integration driver data, res(1:npropi) = results.
  module subroutine int_output_multipoles(bas,res)
    use systemmod, only: sy
    use tools_io, only: uout, string, ioj_left, ioj_center
    use types, only: basindat, int_result, out_mpoles
    type(basindat), intent(in) :: bas
    type(int_result), intent(in) :: res(:)

    integer :: i, j, k, l, nn, lmax
    character(len=:), allocatable :: lbl
    character(len=:), allocatable :: sncp, scp, sname, sz, smult

    if (bas%imtype == imtype_isosurface) return

    do l = 1, sy%npropi
       if (.not.res(l)%done .or. res(l)%outmode /= out_mpoles) cycle
       write (uout,'("* Basin multipole moments (using real solid harmonics)")')
       write (uout,'("+ Integrated property (number ",A,"): ",A)') string(l), string(sy%propi(l)%prop_name)
       write (uout,'("+ The calculated multipoles are: ")')
       write (uout,'("    Q_lm^A = int_A rho(r) * Rlm(r) dr ")')
       write (uout,'("  where the integral is over the basin of A, and Rlm is a real solid harmonic.")')
       write (uout,'("  The coordinates are referred to the attractor of the A basin. All quantities")')
       write (uout,'("  in atomic units.")')
       write (uout,*)

       ! pretty output
       lmax = sy%propi(l)%lmax
       nn = (lmax+1)**2/5
       if (mod((lmax+1)**2,5) /= 0) nn = nn + 1
       do i = 1, nn
          ! header
          lbl = "# Id   cp   ncp   Name  Z   "
          do j = (i-1)*5+1,min(5*i,(lmax+1)**2)
             lbl = lbl // " " // string(int_multipole_label(j),15,justify=ioj_center)
          end do
          write (uout,'(A)') lbl

          ! body
          do j = 1, bas%nattr
             if (.not.bas%docelatom(bas%icp(j))) cycle
             call assign_strings(j,bas%icp(j),.false.,scp,sncp,sname,smult,sz)
             write (uout,'("  ",99(A," "))') &
                string(j,4,ioj_left), scp, sncp, sname, sz, &
                (string(res(l)%mpole((i-1)*5+1+k,j),'e',15,8,4),k=0,min(4,size(res(l)%mpole,1)-(i-1)*5-1))
          enddo
          if (i < nn) then
             write (uout,*)
          else
             write (uout,'(32("-"),99(A))') ("----------------",j=1,5)
          end if
       end do
       write (uout,*)
    end do

  end subroutine int_output_multipoles

  !> The label of multipole number i in the order of the real solid
  !> harmonics (genrlm_real, tools_math: l from zero and, for each l,
  !> the cosine harmonics from m = l to 0 and then the sine harmonics
  !> from m = 1 to l): the polynomial up to l = 2, and C(l,m) or
  !> S(l,m) from there.
  module function int_multipole_label(i) result(lbl)
    use tools_io, only: string
    integer, intent(in) :: i
    character(len=:), allocatable :: lbl

    integer :: l, m

    character(len=16), parameter :: lowlbl(9) = (/&
       "1               ","x               ","z               ","y               ",&
       "sq(3)/2(x^2-y^2)","sq(3)xz         ","(3z^2-r^2)/2    ","sq(3)yz         ",&
       "sq(3)xy         "/)

    if (i >= 1 .and. i <= size(lowlbl)) then
       lbl = trim(lowlbl(i))
       return
    end if
    l = 0
    do while ((l+1)*(l+1) < i)
       l = l + 1
    end do
    m = i - 1 - l*l - l
    if (m <= 0) then
       lbl = "C(" // string(l) // "," // string(abs(m)) // ")"
    else
       lbl = "S(" // string(l) // "," // string(m) // ")"
    end if

  end function int_multipole_label

  !> Output the delocalization indices.  bas = integration driver
  !> data, res(1:npropi) = results.
  subroutine int_output_deloc(bas,res)
    use crystalmod, only: crystal
    use crystalseedmod, only: crystalseed
    use global, only: iunit, iunitname0, dunit0
    use tools, only: qcksort
    use tools_io, only: uout, string, ioj_left, ioj_right, fopen_read,&
       fopen_write, fclose, ferror, faterr
    use types, only: basindat, int_result, out_deloc
    type(basindat), intent(in) :: bas
    type(int_result), intent(in) :: res(:)
    character(len=:), allocatable :: errmsg_sn

    integer :: i, j, k, l, m, n, jo, ko, kk
    integer :: fid, natt, nlat(3), nspin, nlattot
    real*8 :: fspin, xli, xnn, r1(3), r2(3), asum, d2, raux, sfac
    real*8, allocatable :: dimol(:,:,:,:,:), limol(:), namol(:)
    real*8, allocatable :: dist(:), diout(:), xcm(:,:), diout_i(:), diout_o(:)
    logical, allocatable :: diout_ioprint1(:), diout_ioprint2(:)
    integer, allocatable :: io(:), ilvec(:,:), ilat(:), idat(:), idxmol(:,:)
    integer :: ia, ja
    integer :: ic, jc, kc, lvec1(3), lvec2(3), lvec3(3)
    character(len=:), allocatable :: sncp, scp, sname, sz, smult
    type(crystal) :: cr1
    type(crystalseed) :: ncseed
    logical :: di3, ok
    real*8 :: di3aux, daux

    if (bas%imtype == imtype_isosurface) return

    do l = 1, sy%npropi
       if (.not.res(l)%done) cycle
       if (res(l)%outmode /= out_deloc) cycle

       write (uout,'("* Localization and delocalization indices")')

       ! header
       fid = sy%propi(l)%fid
       write (uout,'("+ Integrated property (number ",A,"): ",A)') string(l), string(sy%propi(l)%prop_name)

       ! some integers for the run
       nlat = res(l)%nlat
       nspin = res(l)%nspin
       nlattot = nlat(1)*nlat(2)*nlat(3)
       natt = bas%nattr

       ! spin factor
       if (nspin == 1) then
          fspin = 2d0
       else
          fspin = 1d0
       end if

       ! localization indices
       write (uout,'("+ Localization (LI) and total population (N)")')
       write (uout,'("# Id   cp   ncp   Name  Z       LI(A)           N(A)")')
       do i = 1, natt
          if (.not.bas%docelatom(bas%icp(i))) cycle
          call assign_strings(i,bas%icp(i),.false.,scp,sncp,sname,smult,sz)
          xli = sum(abs(res(l)%fa(i,i,1,:))) * fspin
          xnn = sum(abs(res(l)%fa(i,:,:,:))) * fspin
          write (uout,'("  ",99(A," "))') string(i,4,ioj_left), scp, sncp, sname, sz, &
             string(xli,'f',15,8,4), string(xnn,'f',12,8,4)
       end do
       write (uout,*)

       ! build the supercell
       ncseed%isused = .true.
       do i = 1, 3
          ncseed%m_x2c(:,i) = sy%c%m_x2c(:,i) * nlat(i)
       end do
       ncseed%useabr = 2
       ncseed%nat = 0
       ncseed%havesym = 0
       ncseed%findsym = 0
       ncseed%ismolecule = sy%c%ismolecule
       call cr1%struct_new(ncseed,errmsg_sn)
       if (len_trim(errmsg_sn) > 0) &
          call ferror('integration',errmsg_sn,faterr)

       ! header
       di3 = sy%propi(l)%di3
       write (uout,'("+ Delocalization indices")')
       write (uout,'("  Each block gives information about a single atom in the main cell.")')
       write (uout,'("  First line: localization index. Next lines: delocalization index")')
       write (uout,'("  with all atoms in the environment. Last line: sum of LI + 0.5 * DIs,")')
       write (uout,'("  equal to the atomic population. Distances are in ",A,".")') iunitname0(iunit)
       if (di3) then
          write (uout,'("  Three-center: 3c(in) contribution to DI(AB) = sum of N(ABC) with C=A,B.")')
          write (uout,'("  3c(in) contribution to LI(A) = N(AAA). 3c(out) contribution = the DI or LI")')
          write (uout,'("  minus the 3c(in).")')
       end if
       write (uout,*)
       allocate(dist(natt*nlattot),io(natt*nlattot),diout(natt*nlattot),ilvec(3,natt*nlattot),idat(natt*nlattot))

       ! prepare for the di3 output
       ! diout_ioprint1 = print inner and outer contribution to DI3, filtered with di3_atom1
       ! diout_ioprint2 = same, but filtered with di3_atom2
       if (di3) then
          allocate(diout_i(natt*nlattot),diout_o(natt*nlattot),diout_ioprint1(natt),diout_ioprint2(natt*nlattot))
          k = 0
          m = 0
          do ic = 0, nlat(1)-1
             do jc = 0, nlat(2)-1
                do kc = 0, nlat(3)-1
                   k = k + 1
                   do j = 1, natt
                      m = m + 1
                      ok = sy%propi(l)%di3_atom2(1) < 0 .or. sy%propi(l)%di3_atom2(1) > natt .or.&
                         (sy%propi(l)%di3_atom2(1) == j) .and.&
                         ic == modulo(sy%propi(l)%di3_atom2(2),nlat(1)) .and.&
                         jc == modulo(sy%propi(l)%di3_atom2(3),nlat(2)) .and.&
                         kc == modulo(sy%propi(l)%di3_atom2(4),nlat(3))
                      diout_ioprint2(m) = ok
                   end do
                end do
             end do
          end do
          if (sy%propi(l)%di3_atom1 < 0 .or. sy%propi(l)%di3_atom1 > natt) then
             diout_ioprint1 = .true.
          else
             diout_ioprint1 = .false.
             diout_ioprint1(sy%propi(l)%di3_atom1) = .true.
          end if
       end if

       ! two-body indices table
       do i = 1, natt
          if (.not.bas%docelatom(bas%icp(i))) cycle
          call assign_strings(i,bas%icp(i),.false.,scp,sncp,sname,smult,sz)
          write (uout,'("# Attractor ",A," (cp=",A,", ncp=",A,", name=",A,", Z=",A,") at: ",3(A,"  "))') &
             string(i), trim(scp), trim(sncp), trim(adjustl(sname)), trim(sz), (trim(string(bas%xattr(j,i),'f',12,7)),j=1,3)
          ok = di3
          if (ok) ok = diout_ioprint1(i)
          if (ok) then
             write (uout,'("# Id   cp   ncp   Name  Z    Latt. vec.     &
               &----  Cryst. coordinates ----       Distance        LI/DI        3c(in)       3c(out)")')
          else
             write (uout,'("# Id   cp   ncp   Name  Z    Latt. vec.     &
               &----  Cryst. coordinates ----       Distance        LI/DI")')
          end if

          ! Precompute the localization/delocalization indices for this atom and
          ! calculate location and distance information. Obtain inner and outer
          ! contributions to DI3, if requested.
          dist = 0d0
          k = 0
          m = 0
          do ic = 0, nlat(1)-1
             do jc = 0, nlat(2)-1
                do kc = 0, nlat(3)-1
                   k = k + 1
                   do j = 1, natt
                      m = m + 1
                      io(m) = m
                      r1 = (bas%xattr(:,j) + (/ic,jc,kc/) - bas%xattr(:,i)) / real(nlat,8)
                      call cr1%shortest(r1,d2)
                      dist(m) = d2 * dunit0(iunit)
                      sfac = 1d0
                      if (dist(m) < 1d-5) sfac = 0.5d0

                      diout(m) = 2d0 * sum(res(l)%fa(i,j,k,:)) * fspin * sfac
                      if (di3) then
                         if (diout_ioprint1(i).and.diout_ioprint2(m)) then
                            if (j == i .and. k == 1) then
                               diout_i(m) = sum(res(l)%fa3(i,j,k,i,1,:))
                            else
                               diout_i(m) = sum(res(l)%fa3(i,j,k,i,1,:)) + sum(res(l)%fa3(i,j,k,j,k,:))
                            end if
                            diout_o(m) = sum(res(l)%fa3(i,j,k,:,:,:)) - diout_i(m)
                            diout_i(m) = diout_i(m) * 2d0 * fspin * sfac
                            diout_o(m) = diout_o(m) * 2d0 * fspin * sfac
                         end if
                      end if
                      idat(m) = j
                      ilvec(:,m) = nint(bas%xattr(:,i) + cr1%c2x(r1) * nlat - bas%xattr(:,j))
                   end do
                end do
             end do
          end do

          ! sort by increasing distance and output for this atom
          call qcksort(dist,io,1,natt*nlattot)

          asum = 0d0
          do m = 1, natt*nlattot
             j = io(m)
             if (.not.bas%docelatom(bas%icp(idat(j)))) cycle
             if (dist(j) < 1d-5) then
                ok = di3
                if (ok) ok = diout_ioprint1(i).and.diout_ioprint2(j)
                if (ok) then
                   write (uout,'("  Localization index",71("."),3(A," "))') string(diout(j),'f',12,8,4),&
                      string(diout_i(j),'f',12,8,4), string(diout_o(j),'f',12,8,4)
                else
                   write (uout,'("  Localization index",71("."),A)') string(diout(j),'f',12,8,4)
                end if
                asum = asum + diout(j)
             else
                call assign_strings(j,bas%icp(idat(j)),.false.,scp,sncp,sname,smult,sz)
                r1 = bas%xattr(:,idat(j)) + ilvec(:,j)
                ok = di3
                if (ok) ok = diout_ioprint1(i).and.diout_ioprint2(j)
                if (ok) then
                   write (uout,'("  ",99(A," "))') string(j,4,ioj_left), scp, sncp, sname, sz,&
                      (string(ilvec(k,j),3,ioj_right),k=1,3), (string(r1(k),'f',12,7,4),k=1,3),&
                      string(dist(j),'f',12,7,4), string(diout(j),'f',12,8,4),&
                      string(diout_i(j),'f',12,8,4), string(diout_o(j),'f',12,8,4)
                else
                   write (uout,'("  ",99(A," "))') string(j,4,ioj_left), scp, sncp, sname, sz,&
                      (string(ilvec(k,j),3,ioj_right),k=1,3), (string(r1(k),'f',12,7,4),k=1,3),&
                      string(dist(j),'f',12,7,4), string(diout(j),'f',12,8,4)
                end if
                asum = asum + 0.5d0 * diout(j)
             end if
          end do
          write (uout,'("  Total (atomic population)",64("."),A)') string(asum,'f',12,8,4)
          write (uout,*)
       end do

       ! three-body indices
       if (di3) then
          allocate(ilat(natt*nlattot))
          write (uout,'("* Three-center delocalization indices")')
          write (uout,'("  Each block shows the three-center contribution N(ABC) to each calculated")')
          write (uout,'("  localization and delocalization indices, sorted by distance to atom A.")')
          write (uout,'("  Distances are in ",A,".")') iunitname0(iunit)
          write (uout,*)

          do i = 1, natt
             if (.not.bas%docelatom(bas%icp(i))) cycle
             if (.not.diout_ioprint1(i)) cycle
             call assign_strings(i,bas%icp(i),.false.,scp,sncp,sname,smult,sz)
             write (uout,'("+ Three-center decomposition of delocalization indices related to:")')
             write (uout,'("+ Attractor ",A," (cp=",A,", ncp=",A,", name=",A,", Z=",A,") at: (",2(A,","),A,")")') &
                string(i), trim(scp), trim(sncp), trim(adjustl(sname)), trim(sz),&
                (trim(string(bas%xattr(k,i),'f',decimal=7)),k=1,3)
             write (uout,*)

             ! Sort the second atom by distance to i
             ! calculate location and distance information. Obtain inner and outer
             ! contributions to DI3, if requested.
             dist = 0d0
             k = 0
             m = 0
             do ic = 0, nlat(1)-1
                do jc = 0, nlat(2)-1
                   do kc = 0, nlat(3)-1
                      k = k + 1
                      do j = 1, natt
                         m = m + 1
                         io(m) = m
                         r1 = (bas%xattr(:,j) + (/ic,jc,kc/) - bas%xattr(:,i)) / real(nlat,8)
                         call cr1%shortest(r1,d2)
                         dist(m) = d2 * dunit0(iunit)
                         idat(m) = j
                         ilvec(:,m) = nint(bas%xattr(:,i) + cr1%c2x(r1) * nlat - bas%xattr(:,j))
                         ilat(m) = k
                      end do
                   end do
                end do
             end do
             call qcksort(dist,io,1,natt*nlattot)

             ! run over the second atom
             do m = 1, natt*nlattot
                jo = io(m)
                if (.not.bas%docelatom(bas%icp(idat(jo)))) cycle
                if (.not.diout_ioprint2(m)) cycle

                ! write A again
                call assign_strings(i,bas%icp(i),.false.,scp,sncp,sname,smult,sz)
                write (uout,'("# A: Attractor ",A," (cp=",A,", ncp=",A,", name=",A,", Z=",A,") at: (",2(A,","),A,")")') &
                   string(i), trim(scp), trim(sncp), trim(adjustl(sname)), trim(sz),&
                   (trim(string(bas%xattr(k,i),'f',decimal=7)),k=1,3)

                ! write B
                call assign_strings(jo,bas%icp(idat(jo)),.false.,scp,sncp,sname,smult,sz)
                write (uout,'("# B: Attractor ",A," (cp=",A,", ncp=",A,", name=",A,", Z=",A,") &
                   &at: (",2(A,","),A,")")') &
                   string(idat(jo)), trim(scp), trim(sncp), trim(adjustl(sname)), trim(sz),&
                   (trim(string(bas%xattr(kk,idat(jo)) + ilvec(kk,jo),'f',decimal=7)),kk=1,3)
                write (uout,'("# C: each row in the following table.")')

                if (dist(jo) < 1d-5) then
                   sfac = 0.5d0
                   write (uout,'("# A same as B, LI =",A)') string(diout(jo),'f',decimal=8)
                else
                   sfac = 1d0
                   write (uout,'("# dist(AB) = ",A,", DI = ",A)') &
                      string(dist(jo),'f',decimal=7), string(diout(jo),'f',decimal=8)
                end if

                ! run over the third atom
                write (uout,'("# Id   cp   ncp   Name  Z    Latt. vec.     &
                   &----  Cryst. coordinates ----        dist(AB)     dist(AC)     N(ABC)")')
                do n = 1, natt*nlattot
                   ko = io(n)
                   if (.not.bas%docelatom(bas%icp(idat(ko)))) cycle
                   call assign_strings(ko,bas%icp(idat(ko)),.false.,scp,sncp,sname,smult,sz)
                   r1 = bas%xattr(:,idat(ko)) + ilvec(:,ko)
                   r2 = (bas%xattr(:,idat(jo)) + ilvec(:,jo) - r1) / real(nlat,8)
                   call cr1%shortest(r2,d2)
                   daux = d2 * dunit0(iunit)
                   di3aux = 2d0 * sum(res(l)%fa3(i,idat(jo),ilat(jo),idat(ko),ilat(ko),:)) * fspin * sfac
                   write (uout,'("  ",99(A," "))') string(idat(ko),4,ioj_left), scp, sncp, sname, sz,&
                      (string(ilvec(kk,ko),3,ioj_right),kk=1,3), (string(r1(kk),'f',12,7,4),kk=1,3),&
                      string(dist(ko),'f',12,7,4),&
                      string(daux,'f',12,7,4),&
                      string(di3aux,'f',12,8,4)
                end do
                asum = 2d0 * sum(res(l)%fa3(i,idat(jo),ilat(jo),:,:,:)) * fspin * sfac
                write (uout,'("  Total (2-center LI/DI)",80("."),A)') string(asum,'f',12,8,4)
                write (uout,*)
             end do ! m = 1, natt*nlattot
          end do ! i = 1, natt
       end if

       ! Integrated molecular LI/DI
       if (.not.sy%c%ismolecule .and. all(sy%c%mol(1:sy%c%nmol)%discrete)) then
          allocate(idxmol(2,natt))
          ! Assign attractors to molecules
          idxmol = 0
          do i = 1, natt
             jlo: do j = 1, sy%c%nmol
                do k = 1, sy%c%mol(j)%nat
                   if (bas%icp(i) == sy%c%mol(j)%at(k)%cidx) then
                      idxmol(1,i) = j
                      idxmol(2,i) = k
                      exit jlo
                   end if
                end do
             end do jlo
          end do

          ! assign DIs to molecules
          allocate(dimol(sy%c%nmol,sy%c%nmol,0:nlat(1)-1,0:nlat(2)-1,0:nlat(3)-1),limol(sy%c%nmol),namol(sy%c%nmol))
          dimol = 0d0
          limol = 0d0
          namol = 0d0
          do i = 1, natt
             if (.not.bas%docelatom(bas%icp(i))) cycle
             ia = idxmol(1,i)
             if (ia == 0) cycle
             limol(ia) = limol(ia) + sum(abs(res(l)%fa(i,i,1,:))) * fspin
             namol(ia) = namol(ia) + sum(abs(res(l)%fa(i,:,:,:))) * fspin
             lvec1 = sy%c%mol(ia)%at(idxmol(2,i))%lvec
             k = 0
             m = 0
             do ic = 0, nlat(1)-1
                do jc = 0, nlat(2)-1
                   do kc = 0, nlat(3)-1
                      k = k + 1
                      do j = 1, natt
                         if (.not.bas%docelatom(bas%icp(j))) cycle
                         m = m + 1
                         if (idxmol(1,j) == 0) cycle
                         if (i == j .and. k == 1) cycle
                         ja = idxmol(1,j)
                         if (ja == 0) cycle
                         lvec2 = sy%c%mol(ja)%at(idxmol(2,j))%lvec
                         lvec3 = lvec1 - lvec2 + (/ic,jc,kc/)
                         lvec3 = modulo(lvec3,nlat)
                         raux = 2d0 * sum(abs(res(l)%fa(i,j,k,:))) * fspin
                         if (ia == ja .and. all(lvec3 == 0)) then
                            limol(ia) = limol(ia) + 0.5d0 * raux
                         else
                            dimol(ia,ja,lvec3(1),lvec3(2),lvec3(3)) = &
                               dimol(ia,ja,lvec3(1),lvec3(2),lvec3(3)) + raux
                         endif
                      end do
                   end do
                end do
             end do
          end do

          ! localization indices
          write (uout,'("* Integrated molecular properties")')
          write (uout,'("+ Localization indices")')
          write (uout,'("# Mol       LI(A)           N(A)")')
          do i = 1, sy%c%nmol
             write (uout,'("  ",99(A," "))') &
                string(i,4,ioj_left), string(limol(i),'f',15,8,4), string(namol(i),'f',12,8,4)
          end do
          write (uout,*)

          ! centers of mass
          allocate(xcm(3,sy%c%nmol))
          do i = 1, sy%c%nmol
             xcm(:,i) = sy%c%mol(i)%cmass()
             xcm(:,i) = sy%c%c2x(xcm(:,i))
          end do

          write (uout,'("+ Delocalization indices")')
          do i = 1, sy%c%nmol
             ! name the molecule
             write (uout,'("# Molecule ",A," with ",A," atoms at ",3(A," "))') string(i), string(sy%c%mol(i)%nat),&
                (string(xcm(j,i),'f',10,6,3),j=1,3)
             write (uout,'("# Mol   Latt. vec.    ---- Center of mass (cryst) ----      Distance      LI/DI")')

             m = 0
             do ic = 0, nlat(1)-1
                do jc = 0, nlat(2)-1
                   do kc = 0, nlat(3)-1
                      do j = 1, sy%c%nmol
                         m = m + 1
                         io(m) = m
                         r1 = (xcm(:,j) + (/ic,jc,kc/) - xcm(:,i)) / real(nlat,8)
                         call cr1%shortest(r1,d2)
                         dist(m) = d2 * dunit0(iunit)
                         diout(m) = dimol(i,j,ic,jc,kc)
                         idat(m) = j
                         ilvec(:,m) = nint(xcm(:,i) + cr1%c2x(r1) * nlat - xcm(:,j))
                      end do
                   end do
                end do
             end do

             ! sort by increasing distance and output for this molecule
             call qcksort(dist,io,1,sy%c%nmol*nlattot)
             asum = 0d0
             do m = 1, sy%c%nmol*nlattot
                j = io(m)
                if (dist(j) < 1d-5) then
                   write (uout,'("  Localization index",51("."),A)') string(limol(i),'f',12,8,4)
                   asum = asum + limol(i)
                else
                   r1 = xcm(:,idat(j)) + ilvec(:,j)
                   write (uout,'("  ",99(A," "))') string(idat(j),4,ioj_left), &
                      (string(ilvec(k,j),3,ioj_right),k=1,3), (string(r1(k),'f',12,7,4),k=1,3),&
                      string(dist(j),'f',12,7,4), string(diout(j),'f',12,8,4)
                   asum = asum + 0.5d0 * diout(j)
                end if
             end do
             write (uout,'("  Total (atomic population)",44("."),A)') string(asum,'f',12,8,4)
             write (uout,*)
          end do
          deallocate(dimol,limol,namol,idxmol,xcm)
       end if

       ! clean up
       call cr1%end()
       deallocate(dist,io,diout,ilvec,idat)
       if (allocated(ilat)) deallocate(ilat)
       if (allocated(diout_i)) deallocate(diout_i)
       if (allocated(diout_o)) deallocate(diout_o)
       if (allocated(diout_ioprint1)) deallocate(diout_ioprint1)
       if (allocated(diout_ioprint2)) deallocate(diout_ioprint2)
    end do

  end subroutine int_output_deloc

  !> Output the Hirshfeld overlap populations. bas = integration
  !> driver data, res(1:npropi) = results.
  subroutine int_output_hirshfeld_overlap(bas,res)
    use global, only: iunit, iunitname0, dunit0
    use tools, only: mergesort
    use tools_io, only: uout, string
    use tools_io, only: ioj_left, ioj_right
    use types, only: basindat, int_result, out_hirsh_ovpop
    type(basindat), intent(in) :: bas
    type(int_result), intent(in) :: res(:)

    integer :: i, j, k, l, m, n
    integer :: fid
    real*8, allocatable :: dist(:), ovout(:)
    integer, allocatable :: io(:), ilvec(:,:), idat(:)
    real*8 :: x1(3), x2(3), asum
    integer :: ic, jc, kc
    character(len=:), allocatable :: sncp, scp, sname, sz, smult
    logical :: hascycled

    real*8, parameter :: epsthr = 1d-8 ! threshold for showing population

    if (bas%imtype == imtype_isosurface) return

    do l = 1, sy%npropi
       if (.not.res(l)%done) cycle
       if (res(l)%outmode /= out_hirsh_ovpop) cycle

       write (uout,'("* Hirshfeld overlap populations (bond orders)")')

       ! header
       fid = sy%propi(l)%fid
       write (uout,'("+ Integrated property (number ",A,"): ",A)') string(l), string(sy%propi(l)%prop_name)

       ! header
       write (uout,'("  Each block gives information about a single atom in the main cell.")')
       write (uout,'("  Each line gives the overlap population (bond order) with all atoms")')
       write (uout,'("  in the environment that have a significant contribution (> ",A)') string(epsthr,'e',decimal=2)
       write (uout,'("  Last line: sum of all overlaps, must equal the Hirshfeld population.")')
       write (uout,'("  Distances are in ",A,".")') iunitname0(iunit)
       write (uout,*)

       ! (the most pairs of an atom: every atom in every lattice vector)
       n = bas%nattr * size(res(l)%hirsh_op,3) * size(res(l)%hirsh_op,4) * size(res(l)%hirsh_op,5)
       allocate(dist(n),io(n),ovout(n),ilvec(3,n),idat(n))

       ! two-body indices table
       do i = 1, bas%nattr
          if (.not.bas%docelatom(bas%icp(i))) cycle
          call assign_strings(i,bas%icp(i),.false.,scp,sncp,sname,smult,sz)
          write (uout,'("# Atom ",A," (cp=",A,", ncp=",A,", name=",A,", Z=",A,") at: ",3(A,"  "))') &
             string(i), trim(scp), trim(sncp), trim(adjustl(sname)), trim(sz), (trim(string(bas%xattr(j,i),'f',12,7)),j=1,3)
          write (uout,'("# Id   cp   ncp   Name  Z    Latt. vec.     &
             &----  Cryst. coordinates ----       Distance        Overlap")')

          ! Organize the data we will present in the table, for sorting
          n = 0
          do j = 1, bas%nattr
             do ic = lbound(res(l)%hirsh_op,3), ubound(res(l)%hirsh_op,3)
                do jc = lbound(res(l)%hirsh_op,4), ubound(res(l)%hirsh_op,4)
                   do kc = lbound(res(l)%hirsh_op,5), ubound(res(l)%hirsh_op,5)
                      if (res(l)%hirsh_op(i,j,ic,jc,kc) > epsthr) then
                         n = n + 1
                         x1 = bas%xattr(:,i)
                         x2 = bas%xattr(:,j) + (/ic,jc,kc/)
                         dist(n) = sy%c%distance(x1,x2)
                         io(n) = n
                         ovout(n) = res(l)%hirsh_op(i,j,ic,jc,kc)
                         idat(n) = j
                         ilvec(:,n) = (/ic,jc,kc/)
                      end if
                   end do
                end do
             end do
          end do

          ! sort by increasing distance and output for this atom. The
          ! pairs at the same distance, to the digits in the table,
          ! keep their order (atom and lattice vector).
          call mergesort(anint(dist(1:n) * dunit0(iunit) * 1d7),io,1,n)

          ! write the table
          hascycled = .false.
          asum = 0d0
          do m = 1, n
             j = io(m)
             if (i == bas%icp(idat(j)).and..not.sy%propi(l)%hirsh_show_self_overlaps) then
                hascycled = .true.
                cycle
             end if
             if (ovout(j) < sy%propi(l)%hirsh_cutoff) then
                hascycled = .true.
                cycle
             end if
             call assign_strings(idat(j),bas%icp(idat(j)),.false.,scp,sncp,sname,smult,sz)
             x1 = bas%xattr(:,idat(j)) + ilvec(:,j)
             write (uout,'("  ",99(A," "))') string(idat(j),4,ioj_left), scp, sncp, sname, sz,&
                (string(ilvec(k,j),3,ioj_right),k=1,3), (string(x1(k),'f',12,7,4),k=1,3),&
                string(dist(j)*dunit0(iunit),'f',12,7,4), string(ovout(j),'f',12,8,4)
             asum = asum + ovout(j)
          end do
          if (.not.hascycled) &
             write (uout,'("  Total (Hirshfeld population)",61("."),A)') string(asum,'f',12,8,4)
          write (uout,*)
       end do ! i

       ! clean up
       deallocate(dist,io,ovout,ilvec,idat)
    end do ! l

  end subroutine int_output_hirshfeld_overlap

  !> Write a JSON file containing the structure, the reference field
  !> details, and the results of the grid integration (bas and res)
  !> in the global system. If str is present, return the text of the
  !> JSON document in it and write no file. If the file cannot be
  !> written, return a non-empty errmsg.
  module subroutine int_output_json(file,bas,res,errmsg,str)
    use json_module, only: json_core, json_value
    use systemmod, only: sy, itype_v, itype_mpoles, itype_expr, itype_names
    use tools_io, only: uout, string
    use types, only: basindat, int_result, out_field
    character*(*), intent(in) :: file
    type(basindat), intent(in) :: bas
    type(int_result), intent(in) :: res(:)
    character(len=:), allocatable, intent(out) :: errmsg
    character(len=:), allocatable, intent(inout), optional :: str

    integer :: fid, nprop
    integer :: i, j, k, l
    character(len=:), allocatable :: sncp, scp, sname, sz, smult
    real*8 :: x(3), xcm(3)
    integer, allocatable :: idxmol(:,:), nacprop(:)
    real*8, allocatable :: sump(:), xres(:)
    type(json_core) :: json
    type(json_value), pointer :: p, o1, a1, o2, a2, o3

    errmsg = ""
    if (present(str)) str = ""
    if (bas%imtype == imtype_isosurface) return

    ! open and write some info about the structure and the reference field
    if (.not.present(str)) &
       write (uout,'("* WRITE JSON file: ",A/)') string(file)

    call json%initialize()
    call json%create_object(p,'')
    call json%add(p,'units','bohr')
    call sy%c%struct_write_json(json,p)
    call sy%f(sy%iref)%write_json(json,p)

    ! the JSON report, beginning
    call json%create_object(o1,'integration')
    call json%add(p,o1)
    if (bas%imtype == imtype_yt) then
       call json%add(o1,'type','yt')
    elseif (bas%imtype == imtype_bader) then
       call json%add(o1,'type','bader')
    elseif (bas%imtype == imtype_hirshfeld) then
       call json%add(o1,'type','hirshfeld')
    elseif (bas%imtype == imtype_voronoi) then
       call json%add(o1,'type','voronoi')
    end if
    call json%add(o1,'grid_npoints',bas%n)

    ! list of properties
    nprop = count(res(1:sy%npropi)%done .and. res(1:sy%npropi)%outmode == out_field)
    allocate(nacprop(nprop))
    call json%add(o1,'number_of_properties',nprop)
    call json%create_array(a1,'properties')
    call json%add(o1,a1)
    l = 0
    do i = 1, sy%npropi
       fid = sy%propi(i)%fid
       if (.not.res(i)%done) cycle
       if (.not.res(i)%outmode == out_field) cycle
       l = l + 1
       nacprop(l) = i

       call json%create_object(o2,'')
       call json%add(a1,o2)
       call json%add(o2,'id',i)
       call json%add(o2,'label',trim(sy%propi(i)%prop_name))
       if (sy%propi(i)%itype == itype_expr) then
          call json%add(o2,'expression',trim(sy%propi(i)%expr))
       elseif (sy%propi(i)%itype == itype_mpoles) then
          call json%add(o2,'field_id',fid)
          call json%add(o2,'lmax',sy%propi(i)%lmax)
       elseif (sy%propi(i)%itype /= itype_v) then
          call json%add(o2,'field_id',fid)
       end if
       call json%add(o2,'field_name',trim(itype_names(sy%propi(i)%itype)))
       nullify(o2)
    end do
    nullify(a1)

    ! List of attractors
    call json%add(o1,'number_of_attractors',bas%nattr)
    call json%create_array(a1,'attractors')
    call json%add(o1,a1)
    allocate(xres(nprop))
    do i = 1, bas%nattr
       call assign_strings(i,bas%icp(i),.false.,scp,sncp,sname,smult,sz)
       x = bas%xattr(:,i)
       call json%create_object(o2,'')
       call json%add(a1,o2)
       call json%add(o2,'id',i)
       call json%add(o2,'cell_cp',trim(scp))
       call json%add(o2,'nonequivalent_cp',trim(sncp))
       call json%add(o2,'name',trim(adjustl(sname)))
       call json%add(o2,'atomic_number',trim(sz))
       call json%add(o2,'fractional_coordinates',x)

       xres = 0d0
       do j = 1, nprop
          xres(j) = res(nacprop(j))%psum(i)
       end do
       call json%add(o2,'integrals',xres)
       nullify(o2)
    end do
    nullify(a1)
    deallocate(xres)

    ! list of molecules and positions
    if (.not.sy%c%ismolecule .and. all(sy%c%mol(1:sy%c%nmol)%discrete)) then
       allocate(idxmol(2,bas%nattr))
       ! assign attractors to molecules
       idxmol = 0
       do i = 1, bas%nattr
          jlo: do j = 1, sy%c%nmol
             do k = 1, sy%c%mol(j)%nat
                if (bas%icp(i) == sy%c%mol(j)%at(k)%cidx) then
                   idxmol(1,i) = j
                   idxmol(2,i) = k
                   exit jlo
                end if
             end do
          end do jlo
       end do

       allocate(sump(nprop))
       do k = 1, sy%c%nmol
          do i = 1, bas%nattr
             if (idxmol(1,i) /= k) cycle
          end do
       end do

       ! list of molecules and associated attractors
       call json%add(o1,'number_of_molecules',sy%c%nmol)
       call json%create_array(a1,'molecules')
       call json%add(o1,a1)

       do i = 1, sy%c%nmol
          xcm = sy%c%mol(i)%cmass()
          xcm = sy%c%c2x(xcm)

          call json%create_object(o2,'')
          call json%add(a1,o2)

          call json%add(o2,'id',i)
          call json%add(o2,'center_of_mass',xcm)
          call json%add(o2,'number_of_atoms',sy%c%mol(i)%nat)

          call json%create_array(a2,'atoms')
          call json%add(o2,a2)
          l = 0
          sump = 0d0
          do j = 1, bas%nattr
             if (idxmol(1,j) /= i) cycle
             l = l + 1
             call assign_strings(j,bas%icp(j),.false.,scp,sncp,sname,smult,sz)
             x = sy%c%mol(idxmol(1,j))%at(idxmol(2,j))%x

             call json%create_object(o3,'')
             call json%add(a2,o3)
             call json%add(o3,'id',l)
             call json%add(o3,'attractor_id',j)
             call json%add(o3,'cell_cp',trim(scp))
             call json%add(o3,'lvec',sy%c%mol(idxmol(1,j))%at(idxmol(2,j))%lvec)
             call json%add(o3,'nonequivalent_cp',trim(sncp))
             call json%add(o3,'name',trim(sname))
             call json%add(o3,'atomic_number',trim(sz))
             call json%add(o3,'fractional_coordinates',x)
             do k = 1, nprop
                sump(k) = sump(k) + res(nacprop(k))%psum(j)
             end do
          end do
          call json%add(o2,'integrals',sump)
          nullify(a2)
          nullify(o2)
       end do
       nullify(a1)
       deallocate(nacprop,idxmol,sump)
    end if

    ! integration options
    call json%add(o1,'noatoms',.not.bas%atexist)
    if (len_trim(bas%expr) > 0) &
       call json%add(o1,'discard',trim(bas%expr))
    call json%add(o1,'ratom',bas%ratom)

    ! print to the string or to the file and finish
    if (present(str)) then
       call json%serialize(p,str)
    else
       call json%print(p,file)
    end if
    if (json%failed()) errmsg = "error writing JSON file"
    call json%destroy(p)

  end subroutine int_output_json

  !> Assign strings for attractor i. icp is the CP identifier for the
  !> attractor. usesym controls whether the multiplicity will be
  !> written to the output. The output strings are scp (the cell CP
  !> identifier, or -- if not a CP attractor), sncp (the
  !> non-equivalent CP identifier, or -- if not a CP attractor), sname
  !> (the name of the CP), smult (CP multiplicity), and sz (atomic
  !> number, if the CP is an atom).
  subroutine assign_strings(i,icp,usesym,scp,sncp,sname,smult,sz)
    use systemmod, only: sy
    use tools_io, only: string, ioj_left, ioj_center
    integer, intent(in) :: i
    integer, intent(in) :: icp
    logical, intent(in) :: usesym
    character(len=:), allocatable, intent(out) :: sncp, scp, sname, sz, smult

    integer :: idx

    if (icp > 0) then
       ! this is a cp
       idx = sy%f(sy%iref)%cpcel(icp)%idx
       scp = string(icp,4,ioj_left)
       sncp = string(idx,4,ioj_left)
       sname = string(sy%f(sy%iref)%cp(idx)%name,6,ioj_center)
       smult = string(sy%f(sy%iref)%cp(idx)%mult,4,ioj_center)
       if (sy%f(sy%iref)%cp(idx)%isnuc) then
          sz = string(sy%c%spc(sy%c%at(idx)%is)%z,2,ioj_left)
       else
          sz = "--"
       endif
    else
       ! this is an unknown nnm
       scp = " -- "
       sncp = " -- "
       sname = "  ??  "
       smult = string(1,4,ioj_center)
       sz = "--"
    end if
    if (.not.usesym) smult = " -- "

  end subroutine assign_strings

  !> Plot the atomic basins found by YT or BADER to graphical files.
  !> bas = integration driver data.
  subroutine int_gridbasins(s,bas)
    use yt, only: yt_weights
    use systemmod, only: system
    use global, only: fileroot
    use graphics, only: grhandle
    use tools, only: triangulate_points
    use tools_math, only: m_x2c_from_cellpar, matinv
    use tools_io, only: string, uout, ferror, noerr, faterr, string
    use types, only: realloc, basindat
    type(system), intent(inout) :: s
    type(basindat), intent(in) :: bas

    character(len=:), allocatable :: str
    integer :: i, j, i1, i2, i3, n(3), q(3), p(3)
    real*8 :: d2, x(3), xd(3), xrhotmp
    real*8, allocatable :: w(:,:,:)
    integer, allocatable :: idg0(:,:,:)
    type(grhandle) :: gr
    integer :: nvert, nf
    real*8, allocatable :: xvert(:,:), xrho(:)
    integer, allocatable :: iface(:,:)
    integer :: ier

    if (bas%ndrawbasin < 0) return
    if (bas%imtype == imtype_hirshfeld) return

    ! prepare wigner-seitz tetrahedra
    do i = 1, 3
       n(i) = size(bas%idg,i)
    end do

    ! output
    write (uout,'("+ Basins written to ",A,"_basins-*.",A/)') trim(fileroot), bas%basinfmt

    ! write the unit cell
    str = trim(fileroot) // "_basins-cell." // bas%basinfmt
    call s%c%write_3dmodel(str,bas%basinfmt,(/1,1,1/),.true.,.false.,s%c%ismol3d,&
       .true.,.true.,-1d0,(/0d0,0d0,0d0/),-1d0,(/0d0,0d0,0d0/))

    ! prepare the idg array
    allocate(idg0(n(1),n(2),n(3)))
    idg0 = 0
    if (bas%imtype == imtype_yt) then
       allocate(w(n(1),n(2),n(3)))
       do i = 1, bas%nattr
          call yt_weights(bas%yt,i,w)
          where(w >= 0.5d0)
             idg0 = i
          end where
       end do
       deallocate(w)
    else
       idg0 = bas%idg
    endif

    ! write the basins
    allocate(xvert(3,10),xrho(10))
    do i = 1, bas%nattr
       if (bas%ndrawbasin > 0 .and. bas%ndrawbasin /= i) cycle

       nvert = 0
       !$omp parallel do private(p,q,x,xd,d2,xrhotmp)
       do i1 = 1, n(1)
          do i2 = 1, n(2)
             do i3 = 1, n(3)
                if (idg0(i1,i2,i3) /= i) cycle

                ! is this point on the border of the basin?
                p = (/i1,i2,i3/)
                do j = 1, s%f(s%iref)%grid%nvec
                   q = modulo(p + s%f(s%iref)%grid%vec(:,j) - 1,n) + 1
                   if (idg0(q(1),q(2),q(3)) /= i) then
                      ! move the point to the WS of the attractor and convert to Cartesian
                      x = real(p-1,8) / n
                      xd = x - bas%xattr(:,i)
                      call s%c%shortest(xd,d2)
                      x = s%c%x2c(bas%xattr(:,i)) + xd
                      xrhotmp = bas%f(q(1),q(2),q(3))

                      ! add to the list of basin points
                      !$omp critical (addvertex)
                      nvert = nvert + 1
                      if (nvert > size(xvert,2)) then
                         call realloc(xvert,3,2*nvert)
                         call realloc(xrho,2*nvert)
                      end if
                      xvert(:,nvert) = x
                      xrho(nvert) = xrhotmp
                      !$omp end critical (addvertex)
                   end if
                end do
             end do
          end do
       end do
       !$omp end parallel do

       if (nvert > 0) then
          ! run qhull
          x = s%c%x2c(bas%xattr(:,i))
          call triangulate_points(x,xvert(:,1:nvert),iface,ier)
          if (ier /= 0) &
             call ferror("int_gridbasins","qhull failed to triangulate the basin surface.",faterr)
          nf = size(iface,2)

          ! write the triangulation to a file
          str = trim(fileroot) // "_basins-" // string(i) // "." // bas%basinfmt
          call gr%open(bas%basinfmt,str)
          if (bas%imtype == imtype_isosurface) then
             call gr%triangulation(nvert,xvert,nf,iface)
          else
             call gr%triangulation(nvert,xvert,nf,iface,xrho)
          end if
          call gr%close()
          deallocate(iface)
       else
          call ferror("int_gridbasins","Basin " // string(i) // " has zero volume.",noerr)
       end if
    end do
    deallocate(idg0,xvert,xrho)

  end subroutine int_gridbasins

  !> Write cube files with the integration weights.  bas = integration
  !> driver data.
  subroutine int_cubew(s,bas)
    use hirshfeld, only: hirsh_weights
    use systemmod, only: system
    use yt, only: yt_weights
    use global, only: fileroot
    use tools_io, only: uout, string
    use types, only: basindat
    type(system), intent(inout) :: s
    type(basindat), intent(in) :: bas

    real*8, allocatable :: w(:,:,:)
    character(len=:), allocatable :: file
    integer :: i

    if (.not.bas%wcube) return
    allocate(w(bas%n(1),bas%n(2),bas%n(3)))
    do i = 1, bas%nattr
       if (bas%imtype == imtype_yt) then
          call yt_weights(bas%yt,i,w)
       elseif (bas%imtype == imtype_hirshfeld) then
          call hirsh_weights(s,bas,i,w)
       else
          w = 0d0
          where (bas%idg == i)
             w = 1d0
          end where
       endif
       file = trim(fileroot) // "_wcube_" // string(i,2,pad0=.true.) // ".cube"
       call s%c%writegrid_cube(w,file,.false.,.false.)
    end do
    write (uout,'("+ Weights written to ",A,"_wcube_*.cube"/)') trim(fileroot)

    if (bas%imtype /= imtype_yt .and. bas%imtype /= imtype_hirshfeld) then
       w = bas%idg
       file = trim(fileroot) // "_wcube_all.cube"
       call s%c%writegrid_cube(w,file,.false.,.false.)
       write (uout,'("+ All weights written to ",A,"_wcube_*.cube"/)') trim(fileroot)
    end if

    deallocate(w)

  end subroutine int_cubew

  !> Unpacking routine for use in delocalization index calculations.
  subroutine unpackidx(idx,io,jo,ko,bo,nmo,nbnd,nlat)
    integer, intent(in) :: idx, nmo, nbnd, nlat(3)
    integer, intent(out) :: io, jo, ko, bo

    integer :: iaux

    ! unpack
    iaux = modulo(idx-1,nmo)
    bo = modulo(iaux,nbnd)
    iaux = (idx-1 - bo) / nbnd
    ko = modulo(iaux,nlat(3))
    iaux = (iaux - ko) / nlat(3)
    jo = modulo(iaux,nlat(2))
    iaux = (iaux - jo) / nlat(2)
    io = modulo(iaux,nlat(1))
    bo = bo + 1

  end subroutine unpackidx

  !> Packing routine for use in delocalization index calculations.
  subroutine packidx(io,jo,ko,bo,idx,nmo,nbnd,nlat)
    integer, intent(in) :: io, jo, ko, bo, nmo, nbnd, nlat(3)
    integer, intent(out) :: idx

    integer :: zio, zjo, zko

    ! transformed indices
    zio = modulo(io,nlat(1))
    zjo = modulo(jo,nlat(2))
    zko = modulo(ko,nlat(3))

    ! translate and pack
    idx = bo + nbnd * (zko + nlat(3) * (zjo + nlat(2) * zio))

  end subroutine packidx

end submodule proc
