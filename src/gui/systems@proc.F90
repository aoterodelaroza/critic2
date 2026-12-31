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

submodule (systems) proc
  use types, only: thread_info
  use global, only: new_uid
  implicit none

  ! the last revision given to the geometry or bonding of a system
  ! (sysconf%rev_geometry/rev_rebond); new revisions are always above it
  integer :: rev_last = 0

  !xx! private procedures
  ! function initialization_thread_worker(arg)
  ! subroutine seed_from_highlighted(sysc,seed,nat,iat,molecule)
  ! subroutine clipboard_anchor(sysc,nat,iat,ianchor,iattach,xdir)
  ! subroutine seed_make_molecule(seed)
  ! function formula_label(seed)
  ! function fmtcount(x)
  ! function atoms_prefix_hash(isys,n)
  ! function field_key(isys,ifield)
  ! subroutine capture_objects(sysc)
  ! subroutine undo_save_objects(sysc)
  ! function cen_axis(xcen)
  ! subroutine undo_step(sysc,idir,errmsg)
  ! subroutine objstate_move(a,b)
  ! subroutine md_drop_stale(sysc)
  ! function is_scene_file(file)
  ! subroutine atprop_species_electrons(isys,is,jq,zv,guess)

  ! degenerate-distance threshold shared by the geometry helpers (bohr)
  real*8, parameter :: eps_dzero = 1d-10

  ! tolerance for finding a critical point measurement anchor by its
  ! position (bohr; cp_anchor_make, cp_anchor_resolve)
  real*8, parameter :: eps_cpanchor = 1d-3

  ! the electrons a density has to lack, against the atomic numbers of
  ! its atoms, to be taken for a valence density (atprop_charges_unset):
  ! less than the two electrons of the smallest core
  real*8, parameter :: atprop_core_deficit = 1.5d0

contains

  !> Launch the initialization threads, which will go over all systems
  !> trying to initialize them.
  module subroutine launch_initialization_thread()
    use interfaces_threads, only: thrd_create, thrd_success
    use gui_main, only: force_quit_threads
    integer :: i, idum

    force_quit_threads = .false.
#ifdef _THREADS
    ! A second set of threads would share the thread_ti (LUs and
    ! active flag) of the running ones. The running threads pick up
    ! new systems, but they may be past their last pass: launch again
    ! when they are done.
    if (are_threads_running()) then
       init_launch_pending = .true.
       return
    end if

    ! join the threads of the previous launch (they have finished)
    call kill_initialization_thread()

    init_launch_pending = .false.
    do i = 1, nthread
       ! active before the thread exists, so are_threads_running does
       ! not miss a thread that has not started yet
       thread_ti(i)%active = .true.
       idum = thrd_create(c_loc(thread(i)), c_funloc(initialization_thread_worker), c_loc(thread_ti(i)))
       thread_joinable(i) = (idum == thrd_success)
       thread_ti(i)%active = thread_joinable(i)
    end do
#else
    idum = initialization_thread_worker(c_loc(thread_ti(1)))
    call finish_loaded_systems()
#endif

  end subroutine launch_initialization_thread

  !> Force the initialization threads to quit and wait for them to
  !> finish before returning.
  module subroutine kill_initialization_thread()
    use interfaces_threads, only: wrap_thrd_join
    use gui_main, only: force_quit_threads
    integer :: i
    integer(c_int) :: res, idum

#ifdef _THREADS
    ! a launch requested while they ran is dropped: the caller
    ! relaunches when it wants them back
    init_launch_pending = .false.
    force_quit_threads = .true.
    do i = 1, nthread
       if (.not.thread_joinable(i)) cycle
       idum = wrap_thrd_join(c_loc(thread(i)),res)
       thread_joinable(i) = .false.
       thread_ti(i)%active = .false.
    end do
    force_quit_threads = .false.
#endif

  end subroutine kill_initialization_thread

  !> Finish the systems whose data an initialization thread has
  !> loaded: build the scene, post the first geometry change, apply
  !> the settings of the scene file and seed the undo history. This
  !> runs in the main thread (top of the frame), which draws and
  !> snapshots the scenes, so it never sees a scene half-built.
  module subroutine finish_loaded_systems()
    use interfaces_threads, only: thrd_success, mtx_trylock, mtx_unlock
    integer :: i
    integer(c_int) :: idum

    do i = 1, nsys
       if (.not.sysc(i)%loaded .or. sysc(i)%status /= sys_initializing) cycle
#ifdef _THREADS
       ! the worker holds the lock until after it sets the flag: taking
       ! it orders the worker's writes before the reads below (if it is
       ! still busy, try again in the next frame)
       if (.not.c_associated(sysc(i)%thread_lock)) cycle
       if (mtx_trylock(sysc(i)%thread_lock) /= thrd_success) cycle
#endif
       sysc(i)%loaded = .false.

       ! the data is ready
       sysc(i)%status = sys_ready

       ! initialize the scene and build the initial draw list; the
       ! reciprocal-space scene of an earlier system in this slot is
       ! gone, and is initialized when first shown
       call sysc(i)%sc%init(i)
       call sysc(i)%sck%end()

       ! post the first geometry change
       call sysc(i)%post_event(lastchange_geometry,keepfields=.true.)

       ! the settings of the scene file the system came from
       call scene_file_apply(i)

       ! this system has been initialized
       sysc(i)%status = sys_init

       ! seed the undo/redo history with the initial geometry (must
       ! come after the status is set, since undo_capture only records
       ! systems that are sys_init)
       call sysc(i)%undo_reset()
#ifdef _THREADS
       idum = mtx_unlock(sysc(i)%thread_lock)
#endif
    end do

  end subroutine finish_loaded_systems

  ! Returns .true. if there are any initialization threads running
  module function are_threads_running()
    logical :: are_threads_running

    are_threads_running = any(thread_ti(1:nthread)%active)

  end function are_threads_running

  ! Re-write the seed names from the full-path names. Each system is
  ! shown with only its file name (last path component) unless that would
  ! collide with another system's name; in that case, the minimum number
  ! of parent directories needed to tell the clashing systems apart is
  ! prepended, using the same number for all systems with that file
  ! name. Renamed systems keep their user-given name and are ignored.
  module subroutine system_shorten_names()
    use tools_io, only: string
    use param, only: dirsep

    integer :: i, a, b, np, d, ndup, si
    integer, allocatable :: plist(:), dmin(:)
    logical :: unique
    character(len=:), allocatable :: fni, fnj, bni

    ! collect the participating systems (non-empty and not renamed)
    allocate(plist(nsys))
    np = 0
    do i = 1, nsys
       if (sysc(i)%status > sys_empty .and..not.sysc(i)%renamed) then
          np = np + 1
          plist(np) = i
       end if
    end do

    ! for each system, find the shortest run of trailing path components
    ! that is unique among the other (non-duplicate) participating systems
    allocate(dmin(np))
    do a = 1, np
       i = plist(a)
       fni = trim(sysc(i)%fullname)
       d = 0
       do
          d = d + 1
          si = laststart(fni,d) ! start of this system's last d components
          unique = .true.
          do b = 1, np
             if (b == a) cycle
             fnj = trim(sysc(plist(b))%fullname)
             if (fnj == fni) cycle ! an exact duplicate, handled below
             ! not unique if the last d path components coincide
             if (fni(si:) == fnj(laststart(fnj,d):)) then
                unique = .false.
                exit
             end if
          end do
          if (unique .or. si == 1) then
             ! si == 1: the whole path is already used (should only happen
             ! for exact duplicates); the duplicate pass disambiguates
             dmin(a) = d
             exit
          end if
       end do
    end do

    ! systems sharing a file name all use the same depth (the largest
    ! any of them needs), so that the shown parent directories are
    ! consistent across the group
    do a = 1, np
       i = plist(a)
       fni = trim(sysc(i)%fullname)
       bni = basekey(fni)
       d = dmin(a)
       do b = 1, np
          if (dmin(b) <= d) cycle
          if (bni == basekey(trim(sysc(plist(b))%fullname))) d = dmin(b)
       end do
       sysc(i)%seed%name = fni(laststart(fni,d):)
    end do

    ! exact duplicates (same full-path name, e.g. from Duplicate or reload)
    ! cannot be told apart by the path: append a counter
    do a = 1, np
       i = plist(a)
       ndup = 0
       do b = 1, a-1
          if (trim(sysc(plist(b))%fullname) == trim(sysc(i)%fullname)) ndup = ndup + 1
       end do
       if (ndup > 0) &
          sysc(i)%seed%name = trim(sysc(i)%seed%name) // " (" // string(ndup+1) // ")"
    end do

  contains
    !> Starting character index of the last d path components of str
    !> (the part after the d-th dirsep counted from the end; 1 if str has
    !> fewer than d components).
    integer function laststart(str,d)
      character(len=*), intent(in) :: str
      integer, intent(in) :: d
      integer :: p, c
      laststart = 1
      c = 0
      do p = len_trim(str), 1, -1
         if (str(p:p) == dirsep) then
            c = c + 1
            if (c == d) then
               laststart = p + 1
               return
            end if
         end if
      end do
    end function laststart

    !> File name of a full-path name: the last path component without
    !> the "|block" suffix of systems read from multi-structure files.
    function basekey(str)
      character(len=*), intent(in) :: str
      character(len=:), allocatable :: basekey
      integer :: p
      basekey = str(laststart(str,1):)
      p = index(basekey,"|")
      if (p > 0) basekey = basekey(1:p-1)
    end function basekey
  end subroutine system_shorten_names

  !> .true. if slot i holds a group header: an entry that heads a
  !> collapsed group of systems but is not a system itself.
  module function is_group_header(i)
    integer, intent(in) :: i
    logical :: is_group_header

    is_group_header = .false.
    if (i < 1 .or. i > nsys) return
    is_group_header = (sysc(i)%status == sys_group)

  end function is_group_header

  !> The system that heads the group slot i belongs to, or zero if it
  !> belongs to no group. A master (real or header) heads itself.
  module function group_master(i)
    integer, intent(in) :: i
    integer :: group_master

    group_master = 0
    if (i < 1 .or. i > nsys) return
    if (sysc(i)%status == sys_empty) return
    if (sysc(i)%collapse < 0) then
       group_master = i
    elseif (sysc(i)%collapse > 0) then
       group_master = sysc(i)%collapse
    end if

  end function group_master

  !> .true. if slot i belongs to a group of systems that are SCF steps
  module function group_is_scf(i)
    integer, intent(in) :: i
    logical :: group_is_scf

    integer :: im

    im = group_master(i)
    group_is_scf = .false.
    if (im > 0) group_is_scf = (sysc(im)%status /= sys_group)

  end function group_is_scf

  !> Number of systems in the group headed by slot i (not counting i
  !> itself if it is a group header).
  module function group_nmembers(i)
    integer, intent(in) :: i
    integer :: group_nmembers

    group_nmembers = 0
    if (i < 1 .or. i > nsys) return
    group_nmembers = count(sysc(1:nsys)%collapse == i .and. sysc(1:nsys)%status /= sys_empty)

  end function group_nmembers

  !> Make room in the system list for at least nsys entries, moving the
  !> initialization thread out of the way while the arrays are moved.
  module subroutine grow_system_list()
    use windows, only: regenerate_window_pointers
    use systemmod, only: sy
    type(system), allocatable :: syaux(:)
    type(sysconf), allocatable :: syscaux(:)
    logical :: isrun
    integer :: i, isy

    if (nsys <= size(sys,1)) return

    ! The global current-system pointer points into sys(:) while the
    ! input console runs commands, and a command that loads systems can
    ! land here in the middle of that. Note which system it is on: the
    ! move below invalidates the pointer, and it cannot be recovered
    ! afterwards because the array it pointed into is gone. (In the
    ! command-line version sy points into sy_ instead, and no system
    ! matches, so the pointer is left alone.)
    isy = 0
    do i = 1, size(sys,1)
       if (associated(sy,sys(i))) then
          isy = i
          exit
       end if
    end do

    ! stop the initialization if it's running
    isrun = are_threads_running()
    if (isrun) &
       call kill_initialization_thread()

    allocate(syaux(2*nsys))
    syaux(1:size(sys,1)) = sys
    call move_alloc(syaux,sys)

    allocate(syscaux(2*nsys))
    syscaux(1:size(sysc,1)) = sysc
    call move_alloc(syscaux,sysc)

    ! put the global current-system pointer back on the same system
    if (isy > 0) sy => sys(isy)

    ! refresh system and window pointers
    call regenerate_system_pointers()
    call regenerate_window_pointers()

    ! start or restart initializations
    if (isrun) &
       call launch_initialization_thread()

  end subroutine grow_system_list

  !> Create a group header: an entry that occupies a slot in the
  !> system list and heads a collapsed group of systems, but is not a
  !> system itself. Returns its index in idx.
  module subroutine add_group_master(label,parentname,idx)
    use gui_main, only: reuse_mid_empty_systems
    character(len=*), intent(in) :: label, parentname
    integer, intent(out) :: idx

    integer :: i

    ! take a slot the same way add_systems_from_seeds does, so the header
    ! ends up next to the systems it heads instead of in some earlier hole
    idx = 0
    if (reuse_mid_empty_systems) then
       do i = 1, nsys
          if (sysc(i)%status == sys_empty) then
             idx = i
             exit
          end if
       end do
    end if
    if (idx == 0) then
       do i = nsys, 1, -1
          if (sysc(i)%status /= sys_empty) then
             idx = i
             exit
          end if
       end do
       idx = idx + 1
       nsys = max(nsys,idx)
       if (nsys > size(sys,1)) call grow_system_list()
    end if

    call sysc(idx)%seed%end()
    if (allocated(sysc(idx)%highlight_rgba)) deallocate(sysc(idx)%highlight_rgba)
    if (allocated(sysc(idx)%highlight_rgba_transient)) deallocate(sysc(idx)%highlight_rgba_transient)
    if (allocated(sysc(idx)%highlight_rgba_transient_acc)) deallocate(sysc(idx)%highlight_rgba_transient_acc)
    sysc(idx)%id = idx
    ! the label is used as given: it is what the tree shows for the group
    sysc(idx)%seed%name = "(" // label // ") " // parentname
    sysc(idx)%group_label = label
    sysc(idx)%group_parent = parentname
    sysc(idx)%status = sys_group
    sysc(idx)%uid = new_uid()
    sysc(idx)%collapse = -1
    sysc(idx)%hidden = .false.
    sysc(idx)%showfields = .false.
    sysc(idx)%tselected = .false.
    sysc(idx)%renamed = .true.
    sysc(idx)%idseed = 0
    sysc(idx)%has_field = .false.
    sysc(idx)%has_vib = .false.
    sysc(idx)%fullname = sysc(idx)%seed%name

  end subroutine add_group_master

  !> Add systems from the given seeds. If collapse is present and
  !> true, reorder to make the last system be first and collapse the
  !> other seeds in the tree view. If iafield, load a field from that
  !> seed. If iavib, load vibrational data from that seed. If forceidx
  !> is present, force the system to be in the provided index. If
  !> scenefile is present, the systems take its settings (one seed,
  !> from scene_file_load).
  module subroutine add_systems_from_seeds(nseed,seed,collapse,iafield,iavib,forceidx,idlist,&
     noselect,imaster,scenefile)
    use utils, only: file_name_abs
    use grid1mod, only: grid1_register_ae
    use gui_main, only: reuse_mid_empty_systems
    use windows, only: regenerate_window_pointers, win, iwin_tree
    use interfaces_glfw, only: glfwGetTime
    use interfaces_threads, only: allocate_mtx, mtx_init, mtx_plain, memory_fence
    use crystalseedmod, only: crystalseed
    use global, only: symprec
    use tools_io, only: uout
    use types, only: realloc
    use param, only: atmcov0
    integer, intent(in) :: nseed
    type(crystalseed), allocatable, intent(in) :: seed(:)
    logical, intent(in), optional :: collapse
    integer, intent(in), optional :: iafield, iavib
    integer, intent(in), optional :: forceidx
    integer, allocatable, intent(out), optional :: idlist(:)
    logical, intent(in), optional :: noselect
    integer, intent(in), optional :: imaster
    type(scene_pending), intent(in), optional :: scenefile

    logical :: noselect_
    integer :: i, j, nid, idum
    integer :: iafield_, iavib_, forceidx_
    integer :: iseed, iseed_, idx
    character(len=:), allocatable :: errmsg
    logical :: collapse_
    integer, allocatable :: id(:)

    if (nseed == 0) then
       write (uout,'("WARNING : Could not read structures.")')
       return
    end if

    ! initialize
    errmsg = ""
    collapse_ = .false.
    if (present(collapse)) collapse_ = collapse
    iafield_ = 0
    if (present(iafield)) iafield_ = iafield
    iavib_ = 0
    if (present(iavib)) iavib_ = iavib
    forceidx_ = -1
    if (present(forceidx)) forceidx_ = forceidx

    ! find contiguous IDs for the new systems
    if (nseed == 1 .and. forceidx_ > 0) then
       allocate(id(nseed))
       id(1) = forceidx_
    else
       allocate(id(nseed))
       if (reuse_mid_empty_systems) then
          ! may reuse old IDs
          nid = 0
          do i = 1, nsys
             if (sysc(i)%status == sys_empty) then
                nid = nid + 1
                id(nid) = i
                if (nid == nseed) exit
             else
                nid = 0
             end if
          end do
          do i = nid+1, nseed
             id(i) = nsys + i - nid
          end do
       else
          ! append IDs at the end, discard empty systems
          nid = 0
          do i = nsys, 1, -1
             if (sysc(i)%status /= sys_empty) then
                nid = i
                exit
             end if
          end do
          do i = 1, nseed
             id(i) = nid + i
          end do
       end if
    end if

    ! increment and reallocate if necessary
    nsys = max(nsys,id(nseed))
    if (nsys > size(sys,1)) call grow_system_list()

    do iseed = 1, nseed
       ! re-order if collapse to have the final structure be first, flag them
       if (collapse_) then
          iseed_ = mod(iseed,nseed)+1
       else
          iseed_ = iseed
       end if

       ! make a new system for this seed
       idx = id(iseed_)
       sys(idx)%isinit = .false.
       sysc(idx)%id = idx
       sysc(idx)%seed = seed(iseed)
       sysc(idx)%idseed = iseed
       sysc(idx)%has_field = .false.
       sysc(idx)%has_vib = .false.
       sysc(idx)%renamed = .false.
       sysc(idx)%showfields = .false.
       sysc(idx)%tselected = .false.
       sysc(idx)%md_backend = -1
       sysc(idx)%md_eamfile = ""
       sysc(idx)%md_nstep_frame = 1
       sysc(idx)%highlight_border = 0._c_float
       if (allocated(sysc(idx)%highlight_rgba)) deallocate(sysc(idx)%highlight_rgba)
       if (allocated(sysc(idx)%highlight_rgba_transient)) deallocate(sysc(idx)%highlight_rgba_transient)
       if (allocated(sysc(idx)%highlight_rgba_transient_acc)) deallocate(sysc(idx)%highlight_rgba_transient_acc)
       ! measurement anchors of a previous system in this slot
       sysc(idx)%ncpanc = 0
       if (allocated(sysc(idx)%cpanc)) deallocate(sysc(idx)%cpanc)
       if (allocated(sysc(idx)%atsig)) deallocate(sysc(idx)%atsig)
       ! atomic properties and sigma-holes of a previous system in this slot
       sysc(idx)%atprop = atprop_sysdata()
       if (allocated(sysc(idx)%sighole)) deallocate(sysc(idx)%sighole)
       ! scene file settings for a previous system in this slot
       if (allocated(sysc(idx)%scenefile)) deallocate(sysc(idx)%scenefile)
       if (allocated(sysc(idx)%scenesrc)) deallocate(sysc(idx)%scenesrc)

       ! write down the full name
       sysc(idx)%fullname = file_name_abs(sysc(idx)%seed%name)

       ! identity
       sysc(idx)%uid = new_uid()
       if (present(imaster)) then
          ! every system of the batch hangs from the group header, which
          ! starts collapsed
          sysc(idx)%collapse = imaster
          sysc(idx)%hidden = .true.
       elseif (collapse_.and.iseed_ == 1) then
          ! master
          sysc(idx)%collapse = -1
          sysc(idx)%hidden = .false.
       elseif (collapse_) then
          ! dependent
          sysc(idx)%collapse = id(1)
          sysc(idx)%hidden = .true.
       else
          ! independent
          sysc(idx)%collapse = 0
          sysc(idx)%hidden = .false.
       end if

       ! initialize the mutex
#ifdef _THREADS
       if (.not.c_associated(sysc(idx)%thread_lock)) then
          sysc(idx)%thread_lock = allocate_mtx()
          idum = mtx_init(sysc(idx)%thread_lock,mtx_plain)
       end if
#endif

       ! register all all-electron densities (global - should not
       ! be done by threads because agrid and cgrid are common)
       do j = 1, seed(iseed)%nspc
          call grid1_register_ae(seed(iseed)%spc(j)%z)
       end do

       ! set the iafield
       if (iseed == iafield_) sysc(idx)%has_field = .true.

       ! set the iafield
       if (iseed == iavib_) sysc(idx)%has_vib = .true.

       ! the bonding settings: the defaults, not those of a previous
       ! system in this slot
       sysc(idx)%atmcov = atmcov0
       sysc(idx)%bondfactor = bondfactor_def
       sysc(idx)%bonddelta = bonddelta_def
       if (allocated(sysc(idx)%bondallowed)) deallocate(sysc(idx)%bondallowed)

       ! set the symmetry epsilon
       sysc(idx)%symeps = symprec

       ! the settings of a scene file
       if (present(scenefile)) then
          sysc(idx)%renamed = scenefile%renamed
          if (scenefile%symeps > 0d0) sysc(idx)%symeps = scenefile%symeps
          if (scenefile%bondfactor > 0d0) sysc(idx)%bondfactor = scenefile%bondfactor
          if (scenefile%bonddelta >= 0d0) sysc(idx)%bonddelta = scenefile%bonddelta
          if (allocated(scenefile%atmcov)) sysc(idx)%atmcov = scenefile%atmcov
          if (allocated(scenefile%bondallowed)) sysc(idx)%bondallowed = scenefile%bondallowed
          sysc(idx)%scenefile = scenefile
          if (allocated(scenefile%file)) sysc(idx)%scenesrc = scenefile%file
       end if

       ! redo everything
       call sysc(idx)%post_event(lastchange_geometry)

       ! initialization status: the system is complete, and the
       ! initialization thread may take it from here (the fence makes
       ! the system visible to it before the status)
       sysc(idx)%loaded = .false.
       call memory_fence()
       sysc(idx)%status = sys_loaded_not_init
    end do

    ! Select the first new system in the tree, unless noselect
    noselect_ = .false.
    if (present(noselect)) noselect_ = noselect
    if (.not.noselect_ .and. allocated(win)) then
       if (iwin_tree > 0 .and. iwin_tree <= size(win)) then
          win(iwin_tree)%forceselect = id(1)
          win(iwin_tree)%isys = id(1)
          win(iwin_tree)%timelast_assign = glfwGetTime()
       end if
    end if

    ! return the IDs of the new systems if requested
    if (present(idlist)) then
       idlist = id
    end if
    deallocate(id)

  end subroutine add_systems_from_seeds

  !> Add systems by reading them from a file, passed by name. mol = 1
  !> read as crystal, 0 read as molecule, -1 autodetect. isformat,
  !> force file format if /= 0. If forceidx is present, force the
  !> system to be in the provided index.
  module subroutine add_systems_from_name(name,mol,isformat,readlastonly,rborder,molcubic,&
     forceidx)
    use crystalseedmod, only: crystalseed, read_seeds_from_file
    use tools_io, only: uout
    character(len=*), intent(in) :: name
    integer, intent(in) :: mol
    integer, intent(in) :: isformat
    logical, intent(in) :: readlastonly
    real*8, intent(in) :: rborder
    logical, intent(in) :: molcubic
    integer, intent(in), optional :: forceidx

    integer :: i, nseed
    type(crystalseed), allocatable :: seed(:)
    integer :: iafield, iavib
    logical :: collapse
    character(len=:), allocatable :: errmsg

    ! a scene file
    errmsg = ""
    if (is_scene_file(name)) then
       call scene_file_load(name,errmsg)
       if (len_trim(errmsg) > 0) goto 999
       return
    end if

    ! read all seeds from the file
    nseed = 0
    allocate(seed(1))
    call read_seeds_from_file(name,mol,isformat,readlastonly,nseed,seed,collapse,errmsg,&
       iafield,iavib)
    if (len_trim(errmsg) > 0 .or. nseed == 0) goto 999

    ! set the border and molcubic
    do i = 1, nseed
       seed(i)%border = rborder
       seed(i)%cubic = molcubic
    end do

    ! add the systems
    call add_systems_from_seeds(nseed,seed,collapse,iafield,iavib,forceidx=forceidx)

    return
999 continue
    write (uout,'("WARNING : Could not read structures from: ",A)') trim(name)
    write (uout,'("WARNING : ",A/)') trim(errmsg)

  end subroutine add_systems_from_name

  ! Remove system with index idx and leave behind a sys_empty spot. If
  ! master and collapsed, kill all dependents. If master and extended,
  ! make all dependents master.
  module subroutine remove_system(idx,kill_dependents_if_extended)
    integer, intent(in) :: idx
    logical, intent(in), optional :: kill_dependents_if_extended

    logical :: reinit

    ! the initialization threads may be working on this system (they
    ! hold its lock), so stop them while it goes away
    reinit = are_threads_running()
    if (reinit) call kill_initialization_thread()
    call remove_system_now(idx,kill_dependents_if_extended)
    if (reinit) call launch_initialization_thread()

  end subroutine remove_system

  !> Remove system idx, with the initialization threads stopped (see
  !> remove_system).
  recursive subroutine remove_system_now(idx,kill_dependents_if_extended)
    use interfaces_threads, only: deallocate_mtx
    integer, intent(in) :: idx
    logical, intent(in), optional :: kill_dependents_if_extended

    integer :: i, imaster, icol
    logical :: kdie

    kdie = .false.
    if (idx < 1 .or. idx > nsys) return
    if (present(kill_dependents_if_extended)) kdie = kill_dependents_if_extended

    ! a group header is not a system: closing it closes the systems it
    ! heads, and it disappears with them
    if (sysc(idx)%status == sys_group) then
       ! free the slot first, so that the last member removed does not come
       ! back here to clean up a header that is already going away
       icol = sysc(idx)%collapse
       call sysc(idx)%seed%end()
       sysc(idx)%status = sys_empty
       sysc(idx)%collapse = 0
       sysc(idx)%hidden = .false.
       sysc(idx)%showfields = .false.
       sysc(idx)%tselected = .false.
       sysc(idx)%renamed = .false.
       if (allocated(sysc(idx)%group_label)) deallocate(sysc(idx)%group_label)
       if (allocated(sysc(idx)%group_parent)) deallocate(sysc(idx)%group_parent)

       ! as for a collapsed calculation: a closed group takes its members
       ! with it, an open one only stops being a group
       do i = 1, nsys
          if (sysc(i)%status == sys_empty .or. sysc(i)%collapse /= idx) cycle
          if (icol == -1 .or. kdie) then
             call remove_system_now(i)
          else
             sysc(i)%collapse = 0
          end if
       end do
       return
    end if
    imaster = sysc(idx)%collapse

    if (.not.ok_system(idx,sys_loaded_not_init)) return
    call sys(idx)%end()
    call sysc(idx)%seed%end()
    sysc(idx)%md_run = .false.
    call sysc(idx)%md%free()
    sysc(idx)%atprop = atprop_sysdata()
    if (allocated(sysc(idx)%sighole)) deallocate(sysc(idx)%sighole)
#ifdef _THREADS
    if (c_associated(sysc(idx)%thread_lock)) then
       call deallocate_mtx(sysc(idx)%thread_lock)
       sysc(idx)%thread_lock = c_null_ptr
    end if
#endif
    sysc(idx)%status = sys_empty
    sysc(idx)%loaded = .false.
    sysc(idx)%hidden = .false.
    sysc(idx)%showfields = .false.
    sysc(idx)%tselected = .false.
    call sysc(idx)%post_event(lastchange_geometry)

    if (sysc(idx)%collapse == -1 .or. kdie) then
       ! kill all dependents if collapsed
       do i = 1, nsys
          if (sysc(i)%status /= sys_empty .and. sysc(i)%collapse == idx) &
             call remove_system_now(i)
       end do
    else
       ! make all dependents their own master if extended
       do i = 1, nsys
          if (sysc(i)%status /= sys_empty .and. sysc(i)%collapse == idx) &
             sysc(i)%collapse = 0
       end do
    end if

    ! a group header with nothing left to head goes away too
    if (imaster > 0) then
       if (sysc(imaster)%status == sys_group) then
          if (group_nmembers(imaster) == 0) call remove_system_now(imaster)
       end if
    end if

  end subroutine remove_system_now

  !> Remove systems given by indices idx.
  module subroutine remove_systems(idx)
    integer, intent(in) :: idx(:)

    integer :: k
    logical :: reinit

    ! stop the initialization threads once for all of them
    reinit = are_threads_running()
    if (reinit) call kill_initialization_thread()
    do k = 1, size(idx,1)
       call remove_system_now(idx(k))
    end do
    if (reinit) call launch_initialization_thread()

  end subroutine remove_systems

  !> Re-read the system from file name of system idx (a system read
  !> from a scene file reads the scene again; an in-memory system is
  !> rebuilt from its initial seed)
  module subroutine reread_system_from_file(idx)
    use crystalseedmod, only: crystalseed, read_seeds_from_file, realloc_crystalseed
    use tools_io, only: uout
    use param, only: isformat_r_from_library, isformat_r_derived
    integer, intent(in) :: idx

    character(len=:), allocatable :: file, errmsg
    logical :: exist
    integer :: isformat, mol, iafield, iavib, nseed, icol, idseed
    integer*8 :: uid
    type(crystalseed), allocatable :: seed(:)
    type(scene_pending) :: pend
    logical :: collapse, ihid, renamed, derived, scene
    character(len=:), allocatable :: fullname, name, scenesrc

    ! the seed is available
    if (.not.ok_system(idx,sys_loaded_not_init)) return

    ! save the seed info
    if (sysc(idx)%seed%ismolecule) then
       mol = 1
    else
       mol = 0
    end if
    isformat = sysc(idx)%seed%isformat
    icol = sysc(idx)%collapse
    ihid = sysc(idx)%hidden
    renamed = sysc(idx)%renamed
    fullname = sysc(idx)%fullname
    name = sysc(idx)%seed%name
    idseed = sysc(idx)%idseed

    ! derived (in-memory) systems are not backed by a file: keep a copy of
    ! the initial seed and rebuild the system from it
    derived = (isformat == isformat_r_derived)
    scene = allocated(sysc(idx)%scenesrc)
    iafield = 0
    iavib = 0
    allocate(seed(1))
    if (scene) then
       ! a system read from a scene file: read the scene again, with
       ! its fields and objects (if this fails, rebuild it from the
       ! initial seed, like other in-memory systems)
       call scene_file_read(sysc(idx)%scenesrc,seed,pend,errmsg)
       if (len_trim(errmsg) > 0) then
          write (uout,'("WARNING : Could not read the scene again from: ",A)') sysc(idx)%scenesrc
          write (uout,'("WARNING : ",A)') trim(errmsg)
          write (uout,'("WARNING : Restoring the structure only."/)')
          scene = .false.
          scenesrc = sysc(idx)%scenesrc
          if (allocated(seed)) deallocate(seed)
          allocate(seed(1))
          seed(1) = sysc(idx)%seed
       end if
    elseif (derived) then
       seed(1) = sysc(idx)%seed
    else
       ! make sure the file exists
       if (isformat == isformat_r_from_library) then
          file = sysc(idx)%seed%libname
       else
          file = sysc(idx)%seed%file
          if (len_trim(file) == 0) return
          inquire(file=file,exist=exist)
          if (.not.exist) return
       end if
    end if

    ! re-read the seeds from file (derived and scene systems already
    ! have the seed), before the system goes: if this fails, it stays
    ! as it was
    if (.not.derived) then
       errmsg = ""
       nseed = 0
       if (isformat == isformat_r_from_library) then
          call seed(1)%read_library(file,exist)
          if (.not.exist) return
       else
          call read_seeds_from_file(file,mol,isformat,.false.,nseed,seed,collapse,errmsg,&
             iafield,iavib)
          if (len_trim(errmsg) > 0 .or. nseed == 0) return
          ! the file must still have the structure the system was read from
          if (idseed < 1 .or. idseed > nseed) return

          ! move the relevant seed to the first position
          if (nseed > 1) then
             seed(1) = seed(idseed)
             call realloc_crystalseed(seed,1)
          end if
       end if
    end if

    ! the initialization threads may be working on this system, and
    ! they must not take it before it is restored below (relaunched
    ! at the end)
    if (are_threads_running()) call kill_initialization_thread()

    ! terminate the system, including any interactive dynamics (it
    ! keeps its unique identifier: it is the same system, read again)
    uid = sysc(idx)%uid
    call sys(idx)%end()
    call sysc(idx)%seed%end()
    sysc(idx)%md_run = .false.
    call sysc(idx)%md%free()
    sysc(idx)%status = sys_empty
    sysc(idx)%loaded = .false.

    ! add the system again
    if (scene) then
       call add_systems_from_seeds(1,seed,.false.,iafield,iavib,idx,scenefile=pend)
    else
       call add_systems_from_seeds(1,seed,.false.,iafield,iavib,idx)
    end if
    sysc(idx)%uid = uid
    sysc(idx)%collapse = icol
    sysc(idx)%hidden = ihid
    sysc(idx)%renamed = renamed
    sysc(idx)%fullname = fullname
    if (renamed) sysc(idx)%seed%name = name
    if (allocated(scenesrc)) sysc(idx)%scenesrc = scenesrc
    sysc(idx)%idseed = idseed

    ! initialize
    call launch_initialization_thread()
    call system_shorten_names()

  end subroutine reread_system_from_file

  !> Duplicate the given system.
  module subroutine duplicate_system(idx)
    use crystalseedmod, only: crystalseed
    use param, only: isformat_r_derived
    integer, intent(in) :: idx

    type(crystalseed), allocatable :: seed(:)

    if (.not.ok_system(idx,sys_loaded_not_init)) return
    allocate(seed(1))
    seed(1) = sysc(idx)%seed

    ! the copy is an in-memory system, not the file the original came
    ! from: saving it must ask for a file name, and restoring it rebuilds
    ! it from this seed instead of re-reading that file
    seed(1)%file = ""
    seed(1)%isformat = isformat_r_derived

    call add_systems_from_seeds(1,seed)
    call launch_initialization_thread()

  end subroutine duplicate_system

  ! Add a new system containing a molecule with no atoms
  module subroutine add_system_empty_molecule()
    use crystalseedmod, only: crystalseed
    use param, only: isformat_r_from_input

    type(crystalseed), allocatable :: seed(:)

    real*8, parameter :: box0 = 50d0 ! initial box side (bohr); re-fitted on the first atom add

    allocate(seed(1))
    seed(1)%isused = .true.
    seed(1)%ismolecule = .true.
    seed(1)%isformat = isformat_r_from_input
    seed(1)%useabr = 1
    seed(1)%aa = box0
    seed(1)%bb = 90d0
    seed(1)%name = "new molecule"
    call add_systems_from_seeds(1,seed)
    call launch_initialization_thread()

  end subroutine add_system_empty_molecule

  ! Whether the system idx can be written back to the file it was read
  ! from (write_system): it is initialized, it has a file (a system
  ! generated in memory has none) and the format of that file is not an
  ! output. The other systems go through Save As instead.
  module function can_write_system(idx)
    use param, only: isformat_write_from_read, isformat_w_unknown
    integer, intent(in) :: idx
    logical :: can_write_system

    can_write_system = .false.
    if (.not.ok_system(idx,sys_init)) return
    if (len_trim(sysc(idx)%seed%file) == 0) return
    can_write_system = (isformat_write_from_read(sysc(idx)%seed%isformat) /= isformat_w_unknown)

  end function can_write_system

  ! Write the system idx to the same file it was read from. Only for
  ! the systems that can_write_system accepts.
  module subroutine write_system(idx)
    use tools_io, only: uout
    use param, only: isformat_write_from_read
    integer, intent(in) :: idx

    integer :: iwformat
    character(len=:), allocatable :: errmsg, file

    if (.not.can_write_system(idx)) return
    file = trim(sysc(idx)%seed%file)
    iwformat = isformat_write_from_read(sysc(idx)%seed%isformat)

    ! write the file
    call sys(idx)%c%write_any_file(file,errmsg,iwformat=iwformat)
    if (len_trim(errmsg) > 0) then
       write (uout,'("WARNING : Could not write structure: ",A)') trim(file)
       write (uout,'("WARNING : ",A/)') trim(errmsg)
    else
       write (uout,'("Saved structure file: ",A/)') trim(file)
    end if

  end subroutine write_system

  !> This routine regenerates all pointers to the sytsems in the
  !> sys(:) and sysc(:) structures and components. It is used when an
  !> array size is exceeded and move_alloc needs to be used to
  !> allocate more memory.
  module subroutine regenerate_system_pointers()
    use fieldmod, only: type_wfn, type_pi, type_dftb, type_elk, type_grid, type_fhiaims

    integer :: i, j

    ! refresh pointers in the systems after the move_alloc; field 0 is
    ! the promolecular density, and it points at the crystal too
    do i = 1, nsys
       do j = 0, sys(i)%nf
          sys(i)%f(j)%sptr = c_loc(sys(i))
          sys(i)%f(j)%c => sys(i)%c

          ! reallocate environments; clean this up when that part changes
          if (sys(i)%f(j)%type == type_wfn) then
             sys(i)%f(j)%wfn%cptr = c_loc(sys(i)%c)
          elseif (sys(i)%f(j)%type == type_pi) then
             sys(i)%f(j)%pi%cptr = c_loc(sys(i)%c)
          elseif (sys(i)%f(j)%type == type_dftb) then
             sys(i)%f(j)%dftb%cptr = c_loc(sys(i)%c)
          elseif (sys(i)%f(j)%type == type_fhiaims) then
             sys(i)%f(j)%fhiaims%cptr = c_loc(sys(i)%c)
          elseif (sys(i)%f(j)%type == type_elk) then
             sys(i)%f(j)%elk%cptr = c_loc(sys(i)%c)
          elseif (sys(i)%f(j)%type == type_grid) then
             sys(i)%f(j)%grid%cptr = c_loc(sys(i)%c)
          end if
       end do
    end do

  end subroutine regenerate_system_pointers

  !> Point the reference sr to the system in slot id (none if the slot
  !> is out of range or empty).
  module subroutine sys_ref_set(sr,id)
    class(sys_ref), intent(inout) :: sr
    integer, intent(in) :: id

    sr%id = 0
    sr%uid = 0
    if (.not.ok_system(id,sys_loaded_not_init)) return
    sr%id = id
    sr%uid = sysc(id)%uid

  end subroutine sys_ref_set

  !> The slot of the system the reference sr was set to, if it is
  !> still there and has at least status level; else 0.
  module function sys_ref_get(sr,level) result(id)
    class(sys_ref), intent(in) :: sr
    integer, intent(in) :: level
    integer :: id

    id = 0
    if (sr%ok(level)) id = sr%id

  end function sys_ref_get

  !> True if the system the reference sr was set to is still there,
  !> with at least status level.
  module function sys_ref_ok(sr,level) result(ok)
    class(sys_ref), intent(in) :: sr
    integer, intent(in) :: level
    logical :: ok

    ok = (sr%uid > 0)
    if (ok) ok = ok_system(sr%id,level,uid=sr%uid)

  end function sys_ref_ok

  !> True if the reference sr points to the system now in slot id (not
  !> to another one that was there before), with at least status level
  !> (default: sys_loaded_not_init).
  module function sys_ref_is(sr,id,level) result(is)
    class(sys_ref), intent(in) :: sr
    integer, intent(in) :: id
    integer, intent(in), optional :: level
    logical :: is

    is = (sr%id == id)
    if (.not.is) return
    if (present(level)) then
       is = sr%ok(level)
    else
       is = sr%ok(sys_loaded_not_init)
    end if

  end function sys_ref_is

  !> True if the references sr and other point to the same system, by
  !> identifier (two references to the same empty slot are the same
  !> too, as in field_ref and rep_ref).
  module function sys_ref_same(sr,other) result(same)
    class(sys_ref), intent(in) :: sr
    type(sys_ref), intent(in) :: other
    logical :: same

    same = (sr%uid == other%uid .and. (sr%uid > 0 .or. sr%id == other%id))

  end function sys_ref_same

  !> Seconds per point of evaluating request on field ifield of system
  !> isys with the current parallelism: the cost the field has
  !> measured, or measured now if there is none and measure is set
  !> (field%cost_per_point; over a representative domain, not any
  !> particular region). Negative if the system is not ready, the field
  !> is not good, or the cost is unknown.
  !> Load grid g (grid order; crystallographic origin x0, edge
  !> vectors x2cl as in load_grid_from_array3) as a new field of
  !> system isys, named "<generated>, grid: " // name, and return its
  !> slot. The field has no file: a scene file records it by its
  !> recipe, if any.
  module function load_grid_field(isys,name,g,x0,x2cl) result(id)
    integer, intent(in) :: isys
    character(len=*), intent(in) :: name
    real*8, intent(in) :: g(:,:,:)
    real*8, intent(in) :: x0(3), x2cl(3,3)
    integer :: id

    id = sys(isys)%getfieldnum()
    call sys(isys)%f(id)%load_grid_from_array3(sys(isys)%c,id,"<generated>, grid: " // name,g,x0,x2cl)
    sys(isys)%f(id)%file = "<generated>"
    sys(isys)%f(id)%sptr = c_loc(sys(isys))

  end function load_grid_field

  !> Replace the values of grid field id of system isys by g (moved
  !> in; field%replace_grid_data), as new data of the field: the ghost
  !> fields built on it are renewed too. ok is false, and nothing
  !> changes, if the field is not a grid of those dimensions.
  module function replace_grid_field(isys,id,g) result(ok)
    integer, intent(in) :: isys, id
    real*8, allocatable, intent(inout) :: g(:,:,:)
    logical :: ok

    ok = .false.
    if (.not.sys(isys)%goodfield(id)) return
    call sys(isys)%f(id)%replace_grid_data(g,ok)
    if (.not.ok) return
    ! (not the file it may have been read from, in a scene)
    sys(isys)%f(id)%file = "<generated>"
    call sys(isys)%fieldset_changed()

  end function replace_grid_field

  module function field_cost(isys,ifield,measure,request) result(secs)
    use types, only: field_evaluation_avail
    integer, intent(in) :: isys, ifield
    logical, intent(in) :: measure
    type(field_evaluation_avail), intent(in) :: request
    real*8 :: secs

    secs = -1d0
    if (.not.ok_system(isys,sys_init)) return
    if (.not.sys(isys)%goodfield(ifield)) return
    secs = sys(isys)%f(ifield)%cost_per_point(request,measure)

  end function field_cost

  !> Note that the atomic properties of system isys (the results or
  !> the charges) changed: what is drawn from them (labels) is made
  !> again.
  module subroutine atprop_touch(isys)
    integer, intent(in) :: isys

    integer :: irev

    if (isys < 1 .or. isys > nsys) return
    !$omp atomic capture
    rev_last = rev_last + 1
    irev = rev_last
    !$omp end atomic
    sysc(isys)%atprop%rev = irev
    ! (without results nothing is drawn from them)
    if (sysc(isys)%atprop%r%done) call sysc(isys)%post_event(lastchange_buildlists)

  end subroutine atprop_touch

  !> Whether system isys has atomic properties calculated for the
  !> geometry it has now.
  module function atprop_current(isys) result(ok)
    integer, intent(in) :: isys
    logical :: ok

    ok = ok_system(isys,sys_ready)
    if (ok) ok = sysc(isys)%atprop%r%done .and. sysc(isys)%atprop%r%rev == sysc(isys)%rev_geometry

  end function atprop_current

  !> The property of the atomic properties of system isys (a column of
  !> its results) that is the number of electrons, from which the
  !> charges are calculated: among those that are a field or an
  !> expression, the one with the name chosen (atprop%qname) or, if
  !> there is none, the first that is a field. Zero if there is none,
  !> the results are not those of this geometry, or the regions are not
  !> atoms or basins.
  module function atprop_charge_column(isys) result(jq)
    use systemmod, only: itype_f, itype_fval, itype_expr
    integer, intent(in) :: isys
    integer :: jq

    integer :: j, it, iauto

    jq = 0
    if (.not.atprop_current(isys)) return
    associate(ap => sysc(isys)%atprop)
      if (ap%r%ireg == atprop_reg_iso) return
      iauto = 0
      do j = 1, ap%r%nprop
         it = ap%r%pitype(j)
         if (it /= itype_f .and. it /= itype_fval .and. it /= itype_expr) cycle
         if (iauto == 0 .and. it /= itype_expr) iauto = j
         if (len_trim(ap%qname) > 0 .and. ap%r%pname(j) == ap%qname) then
            jq = j
            return
         end if
      end do
      jq = iauto
    end associate

  end function atprop_charge_column

  !> The charge of region i of the atomic properties of system isys,
  !> with the electrons in column jq of the results: the electrons of
  !> the neutral atom of its species (none if the region is not an
  !> atom) less the electrons integrated in it. The electrons of the
  !> neutral atom are those of atprop_species_electrons. The results
  !> have to be those of this geometry, and i and jq in range.
  module function atprop_region_charge(isys,i,jq) result(q)
    integer, intent(in) :: isys, i, jq
    real*8 :: q

    integer :: is
    real*8 :: zv
    logical :: guess

    associate(ap => sysc(isys)%atprop)
      q = -ap%r%val(i,jq)
      is = ap%r%is(i)
      if (is < 1 .or. is > size(ap%r%zdef,1)) return
      call atprop_species_electrons(isys,is,jq,zv,guess)
      q = q + zv
    end associate

  end function atprop_region_charge

  !> Whether the charges of the atomic properties of system isys, with
  !> the electrons in column jq of its results, cannot be given yet:
  !> the electrons of the neutral atom of some atom of the cell are a
  !> guess (the atomic number for lack of anything else, see
  !> atprop_species_electrons), and the electrons integrated are fewer
  !> than those of the neutral atoms of the cell by more than a core,
  !> as they are in a valence density. The atoms are those of the
  !> cell, not those of the regions: an atom may have no region (no
  !> maximum of a valence density). Never with the regions of some of
  !> the atoms (no total to compare with). The results have to be
  !> those of this geometry, and jq in range.
  module function atprop_charges_unset(isys,jq) result(unset)
    integer, intent(in) :: isys, jq
    logical :: unset

    integer :: i, is
    real*8 :: zv, nexp
    logical :: guess, anyguess

    unset = .false.
    associate(r => sysc(isys)%atprop%r)
      if (r%partial) return
      nexp = 0d0
      anyguess = .false.
      do i = 1, sys(isys)%c%ncel
         is = sys(isys)%c%atcel(i)%is
         if (is < 1 .or. is > size(r%zdef,1)) cycle
         call atprop_species_electrons(isys,is,jq,zv,guess)
         nexp = nexp + zv
         anyguess = anyguess .or. guess
      end do
      unset = anyguess .and. (nexp - sum(r%val(1:r%nattr,jq)) > atprop_core_deficit)
    end associate

  end function atprop_charges_unset

  !> The atomic properties of system isys that can be shown on its
  !> atoms, in names: the charge (atprop_charge_name), if there is a
  !> property with the electrons, and the properties of the results.
  !> None if the results are not those of this geometry or the regions
  !> are not atoms or basins.
  module subroutine atprop_names(isys,names)
    integer, intent(in) :: isys
    character(len=10), allocatable, intent(inout) :: names(:)

    if (allocated(names)) deallocate(names)
    allocate(names(0))
    if (.not.atprop_current(isys)) return
    associate(r => sysc(isys)%atprop%r)
      if (r%ireg == atprop_reg_iso) return
      if (atprop_charge_column(isys) > 0) names = (/character(len=10) :: atprop_charge_name/)
      names = (/names,r%pname(1:r%nprop)/)
    end associate

  end subroutine atprop_names

  !> The value of the atomic property name (one of atprop_names) on
  !> each atom of the cell of system isys, in val, and whether the
  !> atom has one, in has (it has not if the property is not in the
  !> results, the results are not those of this geometry, the atom
  !> is not one of their regions, or it is the charge and the charges
  !> cannot be given, atprop_charges_unset). Both are allocated to the
  !> number of atoms in the cell.
  module subroutine atprop_atom_values(isys,name,val,has)
    integer, intent(in) :: isys
    character(len=*), intent(in) :: name
    real*8, allocatable, intent(inout) :: val(:)
    logical, allocatable, intent(inout) :: has(:)

    integer :: i, j, jq, iat, ncel
    logical :: ischarge

    if (allocated(val)) deallocate(val)
    if (allocated(has)) deallocate(has)
    ncel = 0
    if (ok_system(isys,sys_ready)) ncel = sys(isys)%c%ncel
    allocate(val(ncel),has(ncel))
    val = 0d0
    has = .false.
    if (.not.atprop_current(isys)) return

    associate(r => sysc(isys)%atprop%r)
      if (r%ireg == atprop_reg_iso) return

      ! the column
      jq = 0
      ischarge = (trim(name) == atprop_charge_name)
      if (ischarge) then
         jq = atprop_charge_column(isys)
         ! (no charges without the electrons of the neutral atoms)
         if (jq > 0) then
            if (atprop_charges_unset(isys,jq)) return
         end if
      else
         do j = 1, r%nprop
            if (trim(r%pname(j)) == trim(name)) then
               jq = j
               exit
            end if
         end do
      end if
      if (jq == 0) return

      ! the regions that are atoms
      do i = 1, r%nattr
         iat = r%icp(i)
         if (r%is(i) < 1 .or. iat < 1 .or. iat > ncel) cycle
         if (ischarge) then
            val(iat) = atprop_region_charge(isys,i,jq)
         else
            val(iat) = r%val(i,jq)
         end if
         has(iat) = .true.
      end do
    end associate

  end subroutine atprop_atom_values

  !> Check that the system ID is sane and has at least the requested
  !> initialization level. If uid is given, the system must be the one
  !> with that unique identifier (not another one in its slot).
  module function ok_system(isys,level,uid)
    use interfaces_threads, only: memory_fence
    integer, intent(in) :: isys, level
    integer*8, intent(in), optional :: uid
    logical :: ok_system

    ok_system = (isys >= 1 .and. isys <= nsys)
    if (ok_system) ok_system = (sysc(isys)%status >= level)
    if (ok_system .and. present(uid)) ok_system = (sysc(isys)%uid == uid)

    ! the status may have been set by an initialization thread: read
    ! the system after it (pairs with the fence before the store)
    call memory_fence()

  end function ok_system

  !> The scene the main views show for system isys: the real-space one,
  !> or the reciprocal-space one (kspace, crystals only), initialized
  !> the first time it is asked for. Null if the system is not
  !> initialized.
  module function main_scene(isys,kspace) result(sc)
    use scenes, only: space_recip
    integer, intent(in) :: isys
    logical, intent(in) :: kspace
    type(scene), pointer :: sc

    nullify(sc)
    if (.not.ok_system(isys,sys_init)) return
    if (kspace .and. .not.sys(isys)%c%ismolecule) then
       sc => sysc(isys)%sck
       if (sc%isinit == 0) call sc%init(isys,space_recip)
    else
       sc => sysc(isys)%sc
    end if

  end function main_scene

  !> Calculate the special k-points of the system (sysc%skp) if they
  !> have not been calculated for its current geometry revision.
  module subroutine update_skpoints(sysc)
    use global, only: symprec
    class(sysconf), intent(inout) :: sysc

    real*8 :: mkp(3,3), osp
    real*8, allocatable :: xkp(:,:)

    if (sysc%skp%rev == sysc%rev_geometry) return
    sysc%skp = skpoints_cache()
    if (.not.ok_system(sysc%id,sys_init)) then
       ! not stamped: calculated again once the system is initialized
       sysc%skp%errmsg = "system not initialized"
       return
    end if
    sysc%skp%rev = sysc%rev_geometry

    ! at the symmetry tolerance of the system (recalc_symmetry)
    osp = symprec
    symprec = sysc%symeps
    call sys(sysc%id)%c%special_kpoints(sysc%skp%ext,sysc%skp%spgnum,sysc%skp%lbl,sysc%skp%xk,&
       xkp,mkp,sysc%skp%ipath,sysc%skp%issuper,sysc%skp%errmsg,sysc%skp%xkeq,sysc%skp%ieq)
    symprec = osp

  end subroutine update_skpoints

  !> Measurement anchor for the critical point icel (index in the
  !> complete CP list) of field ifield of system isys, in the image at
  !> lattice vector lvec from cpcel(icel)%x: idx(1) = -k, where k is
  !> the entry of sysc%cpanc that identifies the CP by content (reused
  !> if the CP is already there), and idx(2:4) the lattice vector.
  !> Returns idx = 0 if the CP does not exist.
  module function cp_anchor_make(isys,ifield,icel,lvec) result(idx)
    integer, intent(in) :: isys, ifield, icel
    integer, intent(in) :: lvec(3)
    integer :: idx(4)

    integer :: k, typ
    real*8 :: x(3)

    idx = 0
    if (.not.ok_system(isys,sys_ready)) return
    if (.not.sys(isys)%goodfield(ifield)) return
    if (icel < 1 .or. icel > sys(isys)%f(ifield)%ncpcel) return
    x = sys(isys)%f(ifield)%cpcel(icel)%x
    typ = sys(isys)%f(ifield)%cp(sys(isys)%f(ifield)%cpcel(icel)%idx)%typ
    k = cp_anchor_add(isys,ifield,typ,x,icel)
    if (k == 0) return
    idx(1) = -k
    idx(2:4) = lvec - nint(sysc(isys)%cpanc(k)%x - x)

  end function cp_anchor_make

  !> The entry of sysc%cpanc for the critical point of type typ at
  !> fractional position x of field ifield of system isys: the entry
  !> for the same CP if there is one (compared by content), else a new
  !> one. If icel (the CP's index in the complete CP list) is given, a
  !> new entry caches it; otherwise the CP is looked for when the
  !> anchor is first resolved, and need not be in the list yet.
  !> Returns k = 0 if the system or the field do not exist.
  module function cp_anchor_add(isys,ifield,typ,x,icel) result(k)
    integer, intent(in) :: isys, ifield, typ
    real*8, intent(in) :: x(3)
    integer, intent(in), optional :: icel
    integer :: k

    real*8 :: d
    character(len=mlen) :: key
    type(cp_anchor_entry), allocatable :: aux(:)

    k = 0
    if (.not.ok_system(isys,sys_ready)) return
    if (.not.sys(isys)%goodfield(ifield)) return
    key = field_key(isys,ifield)

    ! an entry for the same CP, compared by content (resolving every
    ! entry would re-find all of them after each lastchange_cplist)
    do k = 1, sysc(isys)%ncpanc
       associate(e => sysc(isys)%cpanc(k))
         if (e%typ /= typ .or. e%fkey /= key) cycle
         if (.not.sys(isys)%c%are_lclose(e%x,x,eps_cpanchor,d)) cycle
         return
       end associate
    end do

    ! a new entry
    if (.not.allocated(sysc(isys)%cpanc)) allocate(sysc(isys)%cpanc(10))
    if (sysc(isys)%ncpanc >= size(sysc(isys)%cpanc)) then
       allocate(aux(2*sysc(isys)%ncpanc))
       aux(1:sysc(isys)%ncpanc) = sysc(isys)%cpanc(1:sysc(isys)%ncpanc)
       call move_alloc(aux,sysc(isys)%cpanc)
    end if
    sysc(isys)%ncpanc = sysc(isys)%ncpanc + 1
    k = sysc(isys)%ncpanc
    sysc(isys)%cpanc(k) = cp_anchor_entry(ifield=ifield,fkey=key,typ=typ,x=x)
    if (present(icel)) then
       sysc(isys)%cpanc(k)%icel = icel
       sysc(isys)%cpanc(k)%keytime = sysc(isys)%timelastchange_cplist
    end if

  end function cp_anchor_add

  !> Find the critical point named by the first entry i1 (< 0) of a
  !> measurement anchor of system isys: its field (ifield), its index in
  !> the complete CP list (icel), and the lattice vector (loff) from
  !> cpcel(icel)%x to the position stored in the anchor entry. The CP is
  !> found by content (field file, CP type, and position), so it
  !> survives a new CP search or a rebuilt list; the result is cached
  !> until the next lastchange_cplist event. Returns .false. if the CP
  !> is not in the list (or its field is gone).
  module function cp_anchor_resolve(isys,i1,ifield,icel,loff) result(ok)
    integer, intent(in) :: isys, i1
    integer, intent(out) :: ifield, icel, loff(3)
    logical :: ok

    integer :: k, j, jf
    real*8 :: d, dmin

    ifield = -1
    icel = 0
    loff = 0
    ok = .false.
    if (i1 >= 0 .or. .not.ok_system(isys,sys_ready)) return
    k = -i1
    if (k > sysc(isys)%ncpanc) return

    associate(e => sysc(isys)%cpanc(k))
      ! the field: the same slot if it still holds the same field (same
      ! file, so a rename keeps it), else a field from the same file
      jf = -1
      if (sys(isys)%goodfield(e%ifield)) then
         if (field_key(isys,e%ifield) == e%fkey) jf = e%ifield
      end if
      if (jf < 0) then
         do j = 0, sys(isys)%nf
            if (.not.sys(isys)%goodfield(j)) cycle
            if (field_key(isys,j) /= e%fkey) cycle
            jf = j
            exit
         end do
      end if
      if (jf < 0) return
      if (jf /= e%ifield) then
         e%ifield = jf
         e%keytime = -1d0
      end if

      associate(f => sys(isys)%f(jf))
        ! find the CP again if the list may have changed
        if (e%keytime /= sysc(isys)%timelastchange_cplist) then
           e%keytime = sysc(isys)%timelastchange_cplist
           e%icel = 0
           dmin = eps_cpanchor
           do j = 1, f%ncpcel
              if (f%cp(f%cpcel(j)%idx)%typ /= e%typ) cycle
              ! the closest CP of the same type within eps (are_lclose
              ! only succeeds for d < dmin)
              if (.not.sys(isys)%c%are_lclose(e%x,f%cpcel(j)%x,dmin,d)) cycle
              dmin = d
              e%icel = j
              e%loff = nint(e%x - f%cpcel(j)%x)
           end do
        end if
        if (e%icel < 1 .or. e%icel > f%ncpcel) return
      end associate

      ifield = jf
      icel = e%icel
      loff = e%loff
      ok = .true.
    end associate

  end function cp_anchor_resolve

  !> Fractional coordinates xf of the measurement anchor idx(1:4) of
  !> system isys: a cell atom (idx(1) > 0) or a critical point (idx(1)
  !> < 0, see cp_anchor_make), plus the lattice vector idx(2:4).
  !> Returns .false. if the anchor names no atom or CP of the system.
  !> For an atom, if stamp (anchor_stamp when the anchor was set) is
  !> given, the cell atom list must also still start with the atoms it
  !> had then (atoms appended since are fine; deleted or reordered
  !> ones are not); a critical point is found by content.
  module function anchor_xfrac(isys,idx,xf,stamp) result(ok)
    integer, intent(in) :: isys
    integer, intent(in) :: idx(4)
    real*8, intent(out) :: xf(3)
    integer*8, intent(in), optional :: stamp
    logical :: ok

    integer :: ifield, icel, loff(3), n

    xf = 0d0
    if (idx(1) < 0) then
       ok = cp_anchor_resolve(isys,idx(1),ifield,icel,loff)
       if (ok) xf = sys(isys)%f(ifield)%cpcel(icel)%x + loff + idx(2:4)
    else
       ok = ok_system(isys,sys_ready)
       if (ok) ok = (idx(1) >= 1 .and. idx(1) <= sys(isys)%c%ncel)
       if (ok .and. present(stamp)) then
          ! the stamp is n * 2**32 + (hash of the first n cell atoms)
          n = int(stamp / stamp_base)
          ok = (n >= idx(1) .and. n <= sys(isys)%c%ncel)
          if (ok) ok = (mod(stamp,stamp_base) == atoms_prefix_hash(isys,n))
       end if
       if (ok) xf = sys(isys)%c%atcel(idx(1))%x + idx(2:4)
    end if

  end function anchor_xfrac

  !> Identity stamp to store with the measurement anchor idx(1:4) of
  !> system isys (see anchor_xfrac): for an atom, the number of cell
  !> atoms n and the hash of their atomic numbers, as n * 2**32 + hash;
  !> 0 for a critical point (found by content) or an anchor that names
  !> nothing.
  module function anchor_stamp(isys,idx) result(stamp)
    integer, intent(in) :: isys
    integer, intent(in) :: idx(4)
    integer*8 :: stamp

    integer :: n

    stamp = 0
    if (idx(1) < 1 .or. .not.ok_system(isys,sys_ready)) return
    n = sys(isys)%c%ncel
    if (idx(1) <= n) stamp = n * stamp_base + atoms_prefix_hash(isys,n)

  end function anchor_stamp

  !> Reload field ifield of system isys from its source file, this
  !> time reading the virtual orbitals (fchk and molden files). The
  !> reloaded field replaces the old one in the same slot, keeping its
  !> name and the system's reference field selection. On error, errmsg
  !> is non-empty and the old field is untouched.
  module subroutine reload_field_with_virtuals(isys,ifield,errmsg)
    use wfn_private, only: molden_type_psi4, molden_type_orca, molden_type_xtb, molden_type_pyscf
    use tools_io, only: quoteword
    use types, only: cp_type, cp_gpath
    integer, intent(in) :: isys
    integer, intent(in) :: ifield
    character(len=:), allocatable, intent(out) :: errmsg

    integer :: idnew, irefsave, typnuc, ncp, ncpcel
    logical :: usecore, numerical, exact, fcp_deferred
    integer, allocatable :: zpsp(:)
    type(cp_type), allocatable :: cp(:), cpcel(:)
    type(cp_gpath), allocatable :: cpgp(:,:)
    character(len=:), allocatable :: name, file, lstr, loadcmd, optcmd
    character(len=mlen), allocatable :: loadfiles(:)

    errmsg = ""
    if (.not.ok_system(isys,sys_init)) then
       errmsg = "invalid system"
       return
    end if
    if (.not.sys(isys)%goodfield(ifield)) then
       errmsg = "invalid field"
       return
    end if
    file = trim(sys(isys)%f(ifield)%file)
    if (len_trim(file) == 0) then
       errmsg = "the field does not come from a file"
       return
    end if
    name = trim(sys(isys)%f(ifield)%name)
    irefsave = sys(isys)%iref

    ! the load options that are not part of the file name, so the
    ! reloaded field is the same field plus the virtual orbitals: the
    ! molden dialect changes how the file is read (it is re-stated
    ! explicitly, whether the user chose it or it was auto-detected),
    ! and the rest are field options applied after the load
    lstr = quoteword(file) // " readvirtual"
    if (sys(isys)%f(ifield)%wfn%molden_type == molden_type_psi4) then
       lstr = lstr // " psi4"
    elseif (sys(isys)%f(ifield)%wfn%molden_type == molden_type_orca) then
       lstr = lstr // " orca"
    elseif (sys(isys)%f(ifield)%wfn%molden_type == molden_type_xtb) then
       lstr = lstr // " xtb"
    elseif (sys(isys)%f(ifield)%wfn%molden_type == molden_type_pyscf) then
       lstr = lstr // " pyscf"
    end if
    usecore = sys(isys)%f(ifield)%usecore
    numerical = sys(isys)%f(ifield)%numerical
    exact = sys(isys)%f(ifield)%exact
    typnuc = sys(isys)%f(ifield)%typnuc
    if (allocated(sys(isys)%f(ifield)%zpsp)) zpsp = sys(isys)%f(ifield)%zpsp

    ! load the file into a new slot
    call sys(isys)%load_field_string(lstr,.false.,idnew,errmsg)
    if (has_errmsg(errmsg)) return
    if (.not.sys(isys)%goodfield(idnew)) then
       errmsg = "could not reload the field"
       return
    end if

    ! how the field was made, to make it again (scene files)
    call move_alloc(sys(isys)%f(ifield)%loadcmd,loadcmd)
    call move_alloc(sys(isys)%f(ifield)%loadfiles,loadfiles)
    call move_alloc(sys(isys)%f(ifield)%optcmd,optcmd)

    ! the virtual orbitals do not change the density, so the critical
    ! points (searched or read from a checkpoint) are kept
    ncp = sys(isys)%f(ifield)%ncp
    ncpcel = sys(isys)%f(ifield)%ncpcel
    fcp_deferred = sys(isys)%f(ifield)%fcp_deferred
    call move_alloc(sys(isys)%f(ifield)%cp,cp)
    call move_alloc(sys(isys)%f(ifield)%cpcel,cpcel)
    call move_alloc(sys(isys)%f(ifield)%cpgp,cpgp)

    ! move the new field into the original slot, restoring the name and
    ! the options that did not come from the file, and drop the extra slot
    ! (same field, same identity: it keeps its unique identifier)
    call sys(isys)%field_copy(idnew,ifield,keepuid=.true.)
    sys(isys)%f(ifield)%name = name
    sys(isys)%f(ifield)%usecore = usecore
    sys(isys)%f(ifield)%numerical = numerical
    sys(isys)%f(ifield)%exact = exact
    sys(isys)%f(ifield)%typnuc = typnuc
    if (allocated(zpsp)) sys(isys)%f(ifield)%zpsp = zpsp
    ! the field is made again as before, now with the virtual orbitals
    if (allocated(loadcmd)) then
       if (allocated(loadfiles)) then
          call sys(isys)%f(ifield)%set_recipe(loadcmd // " readvirtual",loadfiles)
       else
          call sys(isys)%f(ifield)%set_recipe(loadcmd // " readvirtual")
       end if
    end if
    call move_alloc(optcmd,sys(isys)%f(ifield)%optcmd)
    call move_alloc(cp,sys(isys)%f(ifield)%cp)
    call move_alloc(cpcel,sys(isys)%f(ifield)%cpcel)
    call move_alloc(cpgp,sys(isys)%f(ifield)%cpgp)
    sys(isys)%f(ifield)%ncp = ncp
    sys(isys)%f(ifield)%ncpcel = ncpcel
    sys(isys)%f(ifield)%fcp_deferred = fcp_deferred
    call sys(isys)%unload_field(idnew)

    ! the reference does not normally move (load_field_string only sets
    ! it if the system has none), but restore it if it did. This is
    ! conditional because set_reference resets the integrable and
    ! point-property lists, which are the user's to keep
    if (sys(isys)%iref /= irefsave) &
       call sys(isys)%set_reference(irefsave,.false.)

    ! the CP list is kept, but it went through another slot
    call sysc(isys)%post_event(lastchange_cplist)

  end subroutine reload_field_with_virtuals

  !> Return .true. if the (optional) errmsg is present and non-empty.
  function has_errmsg(errmsg)
    character(len=:), allocatable, intent(in), optional :: errmsg
    logical :: has_errmsg

    has_errmsg = .false.
    if (present(errmsg)) has_errmsg = (len_trim(errmsg) > 0)

  end function has_errmsg

  !> Set the time for last change at level level and at the levels it
  !> implies (geometry -> rebond, cplist; rebond -> buildlists; cplist
  !> -> buildlists; buildlists -> render). If keepfields is present and
  !> true, do not reset the associated fields. label says what changed
  !> the geometry or the bonds, for the undo history.
  module subroutine post_event(sysc,level,keepfields,nocapture,keepsel,label)
    use interfaces_glfw, only: glfwGetTime
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: level
    logical, intent(in), optional :: keepfields
    logical, intent(in), optional :: nocapture
    logical, intent(in), optional :: keepsel
    character(len=*), intent(in), optional :: label

    real*8 :: time
    logical :: keepfields_, nocapture_, keepsel_, isgeom, isrebond
    integer :: irev

    keepfields_ = .false.
    if (present(keepfields)) keepfields_ = keepfields
    nocapture_ = .false.
    if (present(nocapture)) nocapture_ = nocapture
    keepsel_ = .false.
    if (present(keepsel)) keepsel_ = keepsel

    isgeom = (level == lastchange_geometry)
    isrebond = (level == lastchange_rebond .or. isgeom)

    ! a change of the objects not in the undo history yet goes in before
    ! the geometry or the bonds move on (its state has the geometry of
    ! the one before it)
    if (isrebond .and. sysc%undo_dirty) call capture_objects(sysc)

    time = glfwGetTime()
    sysc%timelastchange_render = time
    if (level /= lastchange_render) sysc%timelastchange_buildlists = time
    if (isrebond) sysc%timelastchange_rebond = time
    ! rev_last is atomic: the initialization threads post events too
    if (isrebond) then
       !$omp atomic capture
       rev_last = rev_last + 1
       irev = rev_last
       !$omp end atomic
       sysc%rev_rebond = irev
    end if
    if (isgeom) then
       !$omp atomic capture
       rev_last = rev_last + 1
       irev = rev_last
       !$omp end atomic
       sysc%rev_geometry = irev
    end if
    if (level == lastchange_cplist .or. isgeom) sysc%timelastchange_cplist = time
    if (isgeom) then
       if (.not.keepfields_) &
          call sys(sysc%id)%reset_fields()
       if (.not.keepfields_ .and. ok_system(sysc%id,sys_init)) &
          call sys(sysc%id)%c%vib%end()
       if (.not.keepsel_) then
          call sysc%highlight_clear(.true.)
          call sysc%highlight_clear(.false.)
       end if
       sysc%timelastchange_geometry = time
    end if

    ! record in the undo/redo history
    if (isrebond .and. .not.nocapture_ .and. ok_system(sysc%id,sys_init)) then
       if (present(label)) then
          call sysc%undo_capture(time,label)
       elseif (isgeom) then
          call sysc%undo_capture(time,undo_label_geometry)
       else
          call sysc%undo_capture(time,"Recalculate bonds")
       end if
    end if

  end subroutine post_event

  !> Recompute the bonds/connectivity for this system using its
  !> configured bonding parameters, then signal the
  !> scene/representations to refresh.
  module subroutine rebond(sysc)
    class(sysconf), intent(inout) :: sysc

    call sys(sysc%id)%c%rebond(sysc%atmcov,sysc%bondfactor,bonddelta=sysc%bonddelta,&
       allowed=sysc%bondallowed)
    call sysc%post_event(lastchange_rebond,label="Recalculate bonds")

  end subroutine rebond

  !> Start (or resume) the MD/relaxation run for this system in the
  !> given mode (md_dynamics/md_relax). errmsg is non-empty on
  !> failure.
  module subroutine md_start(sysc,mode,errmsg)
    use interfaces_glfw, only: glfwGetTime
    use energy, only: ff_eam
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: mode
    character(len=:), allocatable, intent(out) :: errmsg

    integer :: id
    logical :: needinit

    errmsg = ""
    id = sysc%id
    if (.not.ok_system(id,sys_init)) return

    ! init, also on rebond or on a change of EAM potential
    call sysc%md_resolve_eamfile()
    needinit = .not.sysc%md%ready
    if (.not.needinit) needinit = sysc%md%cl%backend /= sysc%md_backend
    if (.not.needinit) needinit = sysc%md%nat /= sys(id)%c%ncel
    if (.not.needinit) needinit = sysc%timelastchange_rebond > sysc%md_time
    if (.not.needinit .and. sysc%md_backend == ff_eam) then
       needinit = .true.
       if (allocated(sysc%md%cl%eam%file)) needinit = sysc%md%cl%eam%file /= sysc%md_eamfile
    end if
    if (needinit) then
       call sysc%md%init(sys(id)%c,backend=sysc%md_backend,mode=mode,&
          eamfile=sysc%md_eamfile,errmsg=errmsg)
       if (len_trim(errmsg) > 0) return
    end if
    call sysc%md_set_mode(mode)
    ! every run starts with all atoms free; a caller that holds some of them
    ! fixed (the builder's relaxation) sets its mask after this
    call sysc%md%set_frozen()
    ! a user-started run always stops on convergence (continuous runs,
    ! e.g. the water-cluster demo, clear autostop after starting)
    sysc%md%autostop = .true.
    sysc%md_run = .true.
    sysc%md_time = glfwGetTime()

  end subroutine md_start

  !> Resolve the EAM potential requested for this system (md_eamfile):
  !> an empty choice, or a catalogue potential that no longer covers
  !> the system because its atoms changed, becomes the first covering
  !> catalogue entry -- the default eam_setup would pick -- or empty if
  !> there is none. A file of the user's own is kept as it is (it fails
  !> at setup with its own message). The potential picker and md_start
  !> both go through here, so they agree.
  module subroutine md_resolve_eamfile(sysc)
    use energy, only: ff_eam, eam_catalog_list
    use types, only: vstring
    class(sysconf), intent(inout) :: sysc

    integer :: id, i, n, icat, idef
    type(vstring), allocatable :: names(:), paths(:)
    logical, allocatable :: covers(:)

    id = sysc%id
    if (sysc%md_backend /= ff_eam) return
    if (.not.ok_system(id,sys_init)) return

    call eam_catalog_list(sys(id)%c,n,names,paths,covers)
    icat = 0
    idef = 0
    do i = 1, n
       if (icat == 0 .and. paths(i)%s == sysc%md_eamfile) icat = i
       if (idef == 0 .and. covers(i)) idef = i
    end do
    if (icat > 0) then
       if (covers(icat)) return
    elseif (len_trim(sysc%md_eamfile) > 0) then
       return
    end if
    if (idef > 0) then
       sysc%md_eamfile = paths(idef)%s
    else
       sysc%md_eamfile = ""
    end if

  end subroutine md_resolve_eamfile

  !> Advance the MD/relaxation run on this system by one step, if one
  !> is active. Stops the run if the structure was modified externally
  !> since the last step, if the force evaluation fails, or if the
  !> relaxation converged.
  module subroutine md_advance(sysc,errmsg)
    use interfaces_glfw, only: glfwGetTime
    class(sysconf), intent(inout) :: sysc
    character(len=:), allocatable, intent(inout) :: errmsg

    integer :: id, k
    real(c_double) :: tstep

    errmsg = ""

    id = sysc%id
    if (.not.sysc%md_run .or. .not.sysc%md%ready) return
    if (.not.ok_system(id,sys_init)) return

    if (sysc%md%nat /= sys(id)%c%ncel .or.&
       sysc%timelastchange_rebond > sysc%md_time) then
       ! the structure was changed under the run (console command, geometry
       ! window, undo, rebond, ...): stop it. md%r is stale, so the run
       ! cannot resume
       call md_drop_stale(sysc)
       if (sysc%timelastchange_geometry <= sysc%md_time) then
          ! rebond-only trigger: the mutator did not rebuild the crystal, but
          ! the run had moved the atoms with display-only updates — rebuild
          ! now, keeping the just-recomputed bonds
          call sys(id)%c%rebuild_after_move(copybonding=.true.,errmsg=errmsg)
          sysc%sc%nextbuildlists_fixcam = .true.
          ! the edit failed: do not record a geometry change over a structure
          ! that was not actually modified (it would capture a bad undo state)
          if (len_trim(errmsg) > 0) return
          call sysc%post_event(lastchange_geometry)
       end if
       return
    end if

    ! several steps per frame let a slow process (a demo melting a metal)
    ! run at a useful pace; the display only needs the last one. The batch
    ! is also given a wall-time budget: on a large system a high step count
    ! would otherwise freeze the interface for seconds at a time, with no
    ! way to lower it again
    tstep = glfwGetTime()
    do k = 1, max(sysc%md_nstep_frame,1)
       call sysc%md%step(sys(id)%c)
       if (.not.sysc%md%ready) exit
       if (glfwGetTime() - tstep > md_frame_budget) exit
    end do
    sysc%sc%nextbuildlists_fixcam = .true.
    ! nocapture: per-frame snapshots would clobber the pre-run undo state;
    ! md_stop posts one capturing event at the end of the run. keepsel: a
    ! step moves the atoms but never changes the atom list, so the selection
    ! stays valid -- and the relaxation reads it to know what to hold fixed
    call sysc%post_event(lastchange_geometry,nocapture=.true.,keepsel=.true.)
    sysc%md_time = glfwGetTime()

    ! stop the run if the relaxation converged (unless it is a continuous
    ! run, e.g. the water-cluster demo) or if the force evaluation failed
    if (.not.sysc%md%ready .or. (sysc%md%autostop .and. sysc%md%converged())) &
       call sysc%md_stop(errmsg)

  end subroutine md_advance

  !> Put the atoms back where the run started (does nothing without
  !> a run). If atoms were added or removed while the run was stopped,
  !> its positions belong to another structure: the run is dropped
  !> instead (md%ready is then false).
  module subroutine md_reset(sysc)
    class(sysconf), intent(inout) :: sysc

    integer :: id

    id = sysc%id
    if (.not.sysc%md%ready) return
    if (.not.ok_system(id,sys_init)) return
    if (sysc%md%nat /= sys(id)%c%ncel) then
       call md_drop_stale(sysc)
       return
    end if
    call sysc%md%reset(sys(id)%c)

  end subroutine md_reset

  !> Change the mode (md_dynamics/md_relax) of the run.
  module subroutine md_set_mode(sysc,mode)
    use dynamics, only: md_relax
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: mode

    if (sysc%md%ready .and. mode == md_relax .and. sysc%md%mode /= md_relax) &
       sysc%md%v = 0d0
    sysc%md%mode = mode

  end subroutine md_set_mode

  !> Stop the MD/relaxation run and rebuild the structure from the
  !> current positions.
  module subroutine md_stop(sysc,errmsg)
    class(sysconf), intent(inout) :: sysc
    character(len=:), allocatable, intent(inout) :: errmsg

    errmsg = ""

    sysc%md_run = .false.
    if (.not.ok_system(sysc%id,sys_init)) return
    if (.not.sysc%md%ready .and. .not.allocated(sysc%md%r)) return
    ! the run only moved atoms: keep the bonding, as the move modes do
    ! (an explicit Rebond recomputes it)
    call sys(sysc%id)%c%rebuild_after_move(copybonding=.true.,errmsg=errmsg)
    sysc%sc%nextbuildlists_fixcam = .true.
    ! the edit failed: do not record a geometry change over a structure
    ! that was not actually modified (it would capture a bad undo state)
    if (len_trim(errmsg) > 0) return
    ! keepsel, as in md_advance: the run moved the atoms and left the atom
    ! list alone, so the selection survives it and a resumed relaxation
    ! holds the same atoms fixed
    call sysc%post_event(lastchange_geometry,keepsel=.true.,label="Run dynamics")

  end subroutine md_stop

  !> Reset the undo/redo history for this system: discard all saved states
  !> and re-seed the history with the current geometry (if the system is
  !> initialized). Called when a system is first initialized or reloaded.
  module subroutine undo_reset(sysc)
    class(sysconf), intent(inout) :: sysc

    sysc%undo_n = 0
    sysc%undo_icur = 0
    sysc%undo_ibase = 1
    sysc%undo_objpre = scene_objstate()
    sysc%undo_dirty = .false.
    ! seed the history with the current geometry (undo_capture is a no-op if
    ! the system is not yet initialized); the time is irrelevant here
    call sysc%undo_capture(0d0,"")
    ! the next edit must start a new entry, not coalesce with the seed
    sysc%undo_lasttime = -1d30

  end subroutine undo_reset

  !> Capture the current geometry as a new state in the undo/redo history.
  !> time is the current GLFW time, used to coalesce rapid consecutive
  !> captures (a continuous drag produces one capture per frame) into a
  !> single history entry. Discards any redo states ahead of the current.
  !> The objects of the new state stay unsaved until an object edit saves them
  !> (undo_frame_begin): the scene still has the styles of the previous
  !> geometry.
  module subroutine undo_capture(sysc,time,label)
    class(sysconf), intent(inout) :: sysc
    real*8, intent(in) :: time
    character(len=*), intent(in) :: label

    integer :: isys, islot
    logical :: copysym, coalesce

    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return

    ! coalesce consecutive captures (frames of an interactive drag) by
    ! overwriting the current top state instead of appending a new one
    ! (an object capture resets the time, so never into its state)
    coalesce = (sysc%undo_icur >= 1) .and. ((time - sysc%undo_lasttime) < undo_coalesce_time)
    call undo_push(sysc,coalesce)

    ! save the current geometry into the (possibly new) top slot, inheriting
    ! both the symmetry (when available) and the bonding, so that restoring
    ! recovers the exact same system
    islot = undo_slot(sysc,sysc%undo_icur)
    copysym = (.not.sys(isys)%c%ismolecule .and. sys(isys)%c%spgavail)
    call sys(isys)%c%makeseed(sysc%undo_seed(islot),copysym=copysym,copybonding=.true.)
    sysc%undo_isobj(islot) = .false.
    if (.not.coalesce) sysc%undo_label(islot) = label
    sysc%undo_obj(islot) = scene_objstate()
    sysc%undo_objpre = scene_objstate()
    sysc%undo_lasttime = time

  end subroutine undo_capture

  !> The geometry change just posted gave the cell a new origin: the
  !> main scene is translated by shift (Cartesian, bohr) at its next
  !> build, so the atoms stay where they are on the screen (the build
  !> has to be one with nextbuildlists_fixcam), and the same
  !> translation goes with the state of the undo history, which takes
  !> it back on undo and makes it again on redo.
  module subroutine view_shift(sysc,shift)
    class(sysconf), intent(inout) :: sysc
    real*8, intent(in) :: shift(3)

    integer :: islot

    sysc%sc%nextbuildlists_shift = sysc%sc%nextbuildlists_shift + shift
    if (allocated(sysc%undo_shift) .and. sysc%undo_icur >= 1) then
       islot = undo_slot(sysc,sysc%undo_icur)
       sysc%undo_shift(:,islot) = sysc%undo_shift(:,islot) + shift
    end if

  end subroutine view_shift

  !> The labels of what the next undo (lundo) and redo (lredo) take
  !> back: a pending change of the objects that goes in the history
  !> first, or the states they step over (empty if there is none, so
  !> they say whether undo and redo do anything).
  module subroutine undo_labels(sysc,lundo,lredo)
    class(sysconf), intent(in) :: sysc
    character(len=:), allocatable, intent(out) :: lundo, lredo

    logical :: pending

    lundo = ""
    lredo = ""
    ! a change that will go in the history first (if the objects before it
    ! are known)
    pending = sysc%undo_dirty .and. sysc%undo_icur >= 1
    if (pending) pending = allocated(sysc%undo_objpre%rep) .or.&
       allocated(sysc%undo_obj(undo_slot(sysc,sysc%undo_icur))%rep)
    if (pending) then
       lundo = trim(sysc%undo_dirty_label)
    elseif (sysc%can_undo()) then
       lundo = trim(sysc%undo_label(undo_slot(sysc,sysc%undo_icur)))
    end if
    if (sysc%can_redo() .and. .not.pending) &
       lredo = trim(sysc%undo_label(undo_slot(sysc,sysc%undo_icur+1)))

  end subroutine undo_labels

  !> Note that the user changed the objects of the main scene (any
  !> window): the change goes to the undo history as a new state when
  !> it ends, at the end of the frame (undo_frame_end), or right away if
  !> the history or the geometry is about to move. Unless gesture is
  !> false (a key), the widget active now, if any (a drag, a color
  !> picker, a text box), is the gesture: its frames make one state,
  !> captured when it is released.
  module subroutine undo_note_objects(sysc,label,gesture)
    use interfaces_cimgui, only: igGetActiveID
    class(sysconf), intent(inout) :: sysc
    character(len=*), intent(in) :: label
    logical, intent(in), optional :: gesture

    if (.not.ok_system(sysc%id,sys_init)) return
    sysc%undo_dirty_label = label
    sysc%undo_dirty = .true.
    sysc%undo_dirty_id = 0
    if (present(gesture)) then
       if (.not.gesture) return
    end if
    sysc%undo_dirty_id = igGetActiveID()

  end subroutine undo_note_objects

  !> At the start of a frame, before the windows change anything: save
  !> the objects of the main scene as those before an edit that may
  !> follow (undo_objpre), unless a change is waiting for its capture,
  !> a run is moving the atoms, or busy (an operation of the object
  !> editing mode in progress, which keeps its own state until it
  !> changes the objects). They are copied only if they may have
  !> changed since the last copy: the scene was built since, or waits
  !> for a build (every change to the objects asks for one).
  module subroutine undo_frame_begin(sysc,busy)
    class(sysconf), intent(inout) :: sysc
    logical, intent(in) :: busy

    if (.not.ok_system(sysc%id,sys_init)) return
    if (sysc%undo_dirty .or. sysc%md_run .or. busy) return
    if (allocated(sysc%undo_objpre%rep)) then
       if (sysc%undo_objpre%gen == sysc%sc%gen .and. sysc%undo_objpre%nbuild == sysc%sc%nbuild .and.&
          .not.sysc%sc%forcebuildlists) return
    end if
    call sysc%sc%objects_save(sysc%undo_objpre)

  end subroutine undo_frame_begin

  !> At the end of a frame: capture a change of the objects noted by
  !> undo_note_objects, unless the widget that made it is still active
  !> (a drag not released yet) or busy (an operation of the object
  !> editing mode in progress, whatever its bind).
  module subroutine undo_frame_end(sysc,busy)
    use interfaces_cimgui, only: igGetActiveID
    class(sysconf), intent(inout) :: sysc
    logical, intent(in) :: busy

    if (.not.sysc%undo_dirty .or. busy) return
    if (sysc%undo_dirty_id /= 0 .and. igGetActiveID() == sysc%undo_dirty_id) return
    call capture_objects(sysc)

  end subroutine undo_frame_end

  !> Restore the previous state from the undo history.
  module subroutine undo(sysc,errmsg)
    class(sysconf), intent(inout) :: sysc
    character(len=:), allocatable, intent(inout) :: errmsg

    call undo_step(sysc,-1,errmsg)

  end subroutine undo

  !> Restore the next state from the redo history.
  module subroutine redo(sysc,errmsg)
    class(sysconf), intent(inout) :: sysc
    character(len=:), allocatable, intent(inout) :: errmsg

    call undo_step(sysc,1,errmsg)

  end subroutine redo

  !> .true. if there is a previous state to undo to.
  module function can_undo(sysc)
    class(sysconf), intent(in) :: sysc
    logical :: can_undo

    can_undo = (sysc%undo_icur > 1)

  end function can_undo

  !> .true. if there is a next state to redo to.
  module function can_redo(sysc)
    class(sysconf), intent(in) :: sysc
    logical :: can_redo

    can_redo = (sysc%undo_icur < sysc%undo_n)

  end function can_redo

  !> Capture the objects of the main scene as a new state in the undo
  !> history, after a change noted by undo_note_objects. The objects
  !> before it (undo_objpre, or those of the current state if none)
  !> go to the current state; an edit with the objects before it
  !> unknown is not captured, since its undo would do nothing. If the
  !> geometry moved since the current state without a state of its own
  !> (the frames of a run), it gets one first, so that the state of the
  !> objects has the geometry of the one before it.
  subroutine capture_objects(sysc)
    use interfaces_glfw, only: glfwGetTime
    class(sysconf), intent(inout) :: sysc

    integer :: islot
    type(scene_objstate) :: pre

    sysc%undo_dirty = .false.
    if (.not.ok_system(sysc%id,sys_init)) return
    if (sysc%undo_icur < 1) return

    ! a state for the geometry, if it moved without one
    if (any(sysc%undo_rev(:,undo_slot(sysc,sysc%undo_icur)) /= (/sysc%rev_geometry,sysc%rev_rebond/))) then
       call objstate_move(sysc%undo_objpre,pre)
       sysc%undo_lasttime = -1d30
       call sysc%undo_capture(glfwGetTime(),undo_label_geometry)
       call objstate_move(pre,sysc%undo_objpre)
    end if

    ! the objects before the edit, to the current state
    islot = undo_slot(sysc,sysc%undo_icur)
    if (allocated(sysc%undo_objpre%rep)) then
       call objstate_move(sysc%undo_objpre,sysc%undo_obj(islot))
    elseif (.not.allocated(sysc%undo_obj(islot)%rep)) then
       return
    end if

    ! the objects now, in a new state
    call undo_push(sysc,.false.)
    islot = undo_slot(sysc,sysc%undo_icur)
    sysc%undo_isobj(islot) = .true.
    sysc%undo_label(islot) = sysc%undo_dirty_label
    call sysc%sc%objects_save(sysc%undo_obj(islot))

    ! a geometry capture right after this must not coalesce with it
    sysc%undo_lasttime = -1d30

  end subroutine capture_objects

  !> Save the objects of the main scene in the current state of the
  !> undo history, if there is one.
  subroutine undo_save_objects(sysc)
    class(sysconf), intent(inout) :: sysc

    if (sysc%undo_icur >= 1) call sysc%sc%objects_save(sysc%undo_obj(undo_slot(sysc,sysc%undo_icur)))

  end subroutine undo_save_objects

  !> Go one state back (idir = -1) or forward (+1) in the undo history,
  !> after capturing a change of the objects not in it yet. States of the
  !> objects that cannot be brought back (saved from a scene since reset)
  !> are passed over.
  subroutine undo_step(sysc,idir,errmsg)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: idir
    character(len=:), allocatable, intent(inout) :: errmsg

    logical :: done

    errmsg = ""
    if (sysc%undo_dirty) call capture_objects(sysc)
    do while (merge(sysc%can_undo(),sysc%can_redo(),idir < 0))
       sysc%undo_icur = sysc%undo_icur + idir
       call undo_restore(sysc,sysc%undo_icur-idir,errmsg,done)
       if (done .or. len_trim(errmsg) > 0) exit
    end do

  end subroutine undo_step

  !> Move the saved objects a into b (a is left unsaved): the object
  !> copies are moved, the rest (small) is copied.
  subroutine objstate_move(a,b)
    use representations, only: representation
    type(scene_objstate), intent(inout) :: a, b

    integer, allocatable :: islot(:)
    type(representation), allocatable :: rep(:)

    call move_alloc(a%islot,islot)
    call move_alloc(a%rep,rep)
    b = a
    call move_alloc(islot,b%islot)
    call move_alloc(rep,b%rep)

  end subroutine objstate_move

  !> Open a new top state in the undo history (or reuse the current
  !> one, if coalesce), dropping any redo states ahead of the current
  !> and, if the history is full, the oldest state, and stamp it with
  !> the revisions of the system. The caller fills the rest of the top
  !> slot. Helper for the captures.
  subroutine undo_push(sysc,coalesce)
    class(sysconf), intent(inout) :: sysc
    logical, intent(in) :: coalesce

    integer :: i0, i1

    if (.not.allocated(sysc%undo_seed)) then
       allocate(sysc%undo_seed(undo_maxdepth),sysc%undo_obj(undo_maxdepth),&
          sysc%undo_isobj(undo_maxdepth),sysc%undo_rev(2,undo_maxdepth),sysc%undo_label(undo_maxdepth),&
          sysc%undo_shift(3,undo_maxdepth))
       sysc%undo_isobj = .false.
       sysc%undo_label = ""
       sysc%undo_shift = 0d0
    end if

    ! drop any redo states ahead of the current one
    sysc%undo_n = sysc%undo_icur
    if (.not.coalesce) then
       ! drop the oldest state if the history is full by advancing the base
       ! of the ring buffer; the new state then reuses the freed (oldest)
       ! slot. The new oldest state takes its geometry if it has none
       ! (object edit)
       if (sysc%undo_n >= undo_maxdepth) then
          i0 = undo_slot(sysc,1)
          i1 = undo_slot(sysc,2)
          if (sysc%undo_isobj(i1)) then
             sysc%undo_seed(i1) = sysc%undo_seed(i0)
             sysc%undo_isobj(i1) = .false.
          end if
          sysc%undo_ibase = modulo(sysc%undo_ibase,undo_maxdepth) + 1
          sysc%undo_n = undo_maxdepth - 1
       end if
       sysc%undo_n = sysc%undo_n + 1
       sysc%undo_icur = sysc%undo_n
       sysc%undo_shift(:,undo_slot(sysc,sysc%undo_icur)) = 0d0
    end if
    sysc%undo_rev(:,undo_slot(sysc,sysc%undo_icur)) = (/sysc%rev_geometry,sysc%rev_rebond/)

  end subroutine undo_push

  !> Go to the current state of the undo history from the adjacent
  !> state ifrom, and refresh the scene. Helper for undo/redo: between
  !> the two, the later one says what changed. An object edit brings
  !> the objects of the main scene back (the geometry and the fields
  !> are left alone; done is false if they cannot be brought back); a
  !> geometry change rebuilds the crystal structure from the seed of
  !> the latest state that has one, posting with nocapture so it is not
  !> itself recorded as a new history entry, goes back to the geometry
  !> and bonding revisions of the state, and brings back its objects,
  !> if it has them saved (the rebuild resets the styles and the Display
  !> masks made for other revisions; no object ends, unless the change
  !> is between a molecule and a crystal: then the objects saved with
  !> the state left and not with this one end, as the unit cell of
  !> molecule_to_crystal does).
  subroutine undo_restore(sysc,ifrom,errmsg,done)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: ifrom
    character(len=:), allocatable, intent(inout) :: errmsg
    logical, intent(out) :: done

    integer :: isys, icur, j
    logical :: wasmol

    errmsg = ""
    done = .true.
    isys = sysc%id
    icur = sysc%undo_icur
    if (.not.ok_system(isys,sys_init)) return

    if (sysc%undo_isobj(undo_slot(sysc,max(icur,ifrom)))) then
       call sysc%sc%objects_restore(sysc%undo_obj(undo_slot(sysc,icur)),&
          sysc%undo_obj(undo_slot(sysc,ifrom)),done)
    else
       j = icur
       do while (j > 1 .and. sysc%undo_isobj(undo_slot(sysc,j)))
          j = j - 1
       end do
       wasmol = sys(isys)%c%ismolecule
       call sys(isys)%c%struct_new(sysc%undo_seed(undo_slot(sysc,j)),errmsg=errmsg)
       if (len_trim(errmsg) > 0) return
       ! the view stays where it is, as when the change was made: with
       ! the translation of the later of the two states, back or forth
       sysc%sc%nextbuildlists_fixcam = .true.
       if (icur < ifrom) then
          sysc%sc%nextbuildlists_shift = sysc%sc%nextbuildlists_shift - sysc%undo_shift(:,undo_slot(sysc,ifrom))
       else
          sysc%sc%nextbuildlists_shift = sysc%sc%nextbuildlists_shift + sysc%undo_shift(:,undo_slot(sysc,icur))
       end if
       call sysc%post_event(lastchange_geometry,nocapture=.true.)

       ! the geometry is that of the state again, and so are its revisions:
       ! its saved objects are current, the styles made since are not
       sysc%rev_geometry = sysc%undo_rev(1,undo_slot(sysc,icur))
       sysc%rev_rebond = sysc%undo_rev(2,undo_slot(sysc,icur))
       if (wasmol .neqv. sys(isys)%c%ismolecule) then
          call sysc%sc%objects_restore(sysc%undo_obj(undo_slot(sysc,icur)),&
             sysc%undo_obj(undo_slot(sysc,ifrom)))
       else
          call sysc%sc%objects_restore(sysc%undo_obj(undo_slot(sysc,icur)))
       end if
    end if

    ! force the next edit to start a new history entry instead of coalescing
    ! with (overwriting) the state we just restored; the objects before an
    ! edit are saved again
    sysc%undo_lasttime = -1d30
    sysc%undo_objpre = scene_objstate()

  end subroutine undo_restore

  !> Map a logical history index j (1:undo_n) to its physical slot in the
  !> undo_seed ring buffer, accounting for the moving base pointer.
  pure function undo_slot(sysc,j)
    class(sysconf), intent(in) :: sysc
    integer, intent(in) :: j
    integer :: undo_slot

    undo_slot = modulo(sysc%undo_ibase - 1 + (j - 1),undo_maxdepth) + 1

  end function undo_slot

  !> Highlight atoms in the system. If transient, accumulate the
  !> highlighted atoms for this frame: calls from several windows add
  !> up, and the result is displayed and reset by the end-of-frame
  !> commit (highlight_transient_commit). Add atoms with indices idx of
  !> the given type (atlisttype_*) and color rgba.
  module subroutine highlight_atoms(sysc,transient,idx,type,rgba)
    class(sysconf), intent(inout) :: sysc
    logical, intent(in) :: transient
    integer, intent(in) :: idx(:)
    integer, intent(in) :: type
    real(c_float), intent(in) :: rgba(:,:)

    integer :: nat, iat
    real(c_float), allocatable :: highlight_aux(:,:)
    logical :: changed
    integer, allocatable :: imask(:)

    ! input checks
    if (sysc%status < sys_init) return
    nat = sys(sysc%id)%c%ncel
    if (nat <= 0) return

    ! check the size of the highlight arrays, allocate if not already done
    if (.not.transient) then
       if (allocated(sysc%highlight_rgba)) then
          if (size(sysc%highlight_rgba,2) /= nat) deallocate(sysc%highlight_rgba)
       end if
       if (.not.allocated(sysc%highlight_rgba)) then
          allocate(sysc%highlight_rgba(4,nat))
          sysc%highlight_rgba = -1._c_float
          call sysc%post_event(lastchange_render)
       end if
    else
       if (allocated(sysc%highlight_rgba_transient_acc)) then
          if (size(sysc%highlight_rgba_transient_acc,2) /= nat) &
             deallocate(sysc%highlight_rgba_transient_acc)
       end if
       if (.not.allocated(sysc%highlight_rgba_transient_acc)) then
          allocate(sysc%highlight_rgba_transient_acc(4,nat))
          sysc%highlight_rgba_transient_acc = -1._c_float
       end if
    end if

    ! save a copy of the current persistent highlight (transient change
    ! detection happens at the end-of-frame commit)
    if (.not.transient) then
       allocate(highlight_aux(4,nat))
       highlight_aux = sysc%highlight_rgba
    end if

    ! highlight the atoms
    call sysc%attype_celatom_mask(type,idx,imask=imask)
    do iat = 1, nat
       if (imask(iat) == 0) cycle

       if (.not.transient) then
          sysc%highlight_rgba(:,iat) = rgba(:,imask(iat))
       else
          sysc%highlight_rgba_transient_acc(:,iat) = rgba(:,imask(iat))
       end if
    end do

    ! for persistent highlights, set the time for render if the highlight
    ! has changed
    if (.not.transient) then
       changed = any(sysc%highlight_rgba /= highlight_aux)
       if (changed) then
          call sysc%post_event(lastchange_render)
       end if
    end if

  end subroutine highlight_atoms

  !> Clear highlights in the system. If transient, clear the
  !> highlighted atoms in the transient list. If idx and type are
  !> present, clear atoms with indices idx of the given atlisttype.
  module subroutine highlight_clear(sysc,transient,idx,type)
    class(sysconf), intent(inout) :: sysc
    logical, intent(in) :: transient
    integer, intent(in), optional :: idx(:)
    integer, intent(in), optional :: type

    integer :: nat, iat
    logical :: changed
    real(c_float), allocatable :: highlight_aux(:,:)
    integer, allocatable :: imask(:)

    ! input checks
    if (sysc%status < sys_init) return

    ! transient: discard both the displayed and the accumulated arrays
    if (transient) then
       changed = .false.
       if (allocated(sysc%highlight_rgba_transient)) then
          changed = any(sysc%highlight_rgba_transient >= 0._c_float)
          deallocate(sysc%highlight_rgba_transient)
       end if
       if (allocated(sysc%highlight_rgba_transient_acc)) &
          deallocate(sysc%highlight_rgba_transient_acc)
       if (changed) then
          call sysc%post_event(lastchange_render)
       end if
       return
    end if

    ! more input checks
    nat = sys(sysc%id)%c%ncel
    if (nat <= 0) return

    ! check the size of the highlight array, allocate if not already done
    if (allocated(sysc%highlight_rgba)) then
       if (size(sysc%highlight_rgba,2) /= nat) deallocate(sysc%highlight_rgba)
    end if
    if (.not.allocated(sysc%highlight_rgba)) then
       allocate(sysc%highlight_rgba(4,nat))
       sysc%highlight_rgba = -1._c_float
       call sysc%post_event(lastchange_render)
    end if

    ! clear highlights
    if (present(idx) .and. present(type)) then
       ! save a copy of the current highlight
       allocate(highlight_aux(4,nat))
       highlight_aux = sysc%highlight_rgba

       ! clear the highlight for the atoms with the given ids/type
       call sysc%attype_celatom_mask(type,idx,imask=imask)
       do iat = 1, nat
          if (imask(iat) /= 0) sysc%highlight_rgba(:,iat) = -1._c_float
       end do
       changed = any(sysc%highlight_rgba /= highlight_aux)
    else
       changed = any(sysc%highlight_rgba >= 0._c_float)
       sysc%highlight_rgba = -1._c_float
    end if

    ! set highlighted and time for render
    if (changed) then
       call sysc%post_event(lastchange_render)
    end if

  end subroutine highlight_clear

  !> Commit the transient highlights accumulated during this frame:
  !> make them the displayed transient highlights, post a render event
  !> if they changed, and reset the accumulator. Called once per frame
  !> from the main loop.
  module subroutine highlight_transient_commit(sysc)
    class(sysconf), intent(inout) :: sysc

    logical :: changed

    if (allocated(sysc%highlight_rgba_transient_acc)) then
       ! compare the accumulated highlights against the displayed ones
       if (allocated(sysc%highlight_rgba_transient)) then
          if (size(sysc%highlight_rgba_transient,2) ==&
             size(sysc%highlight_rgba_transient_acc,2)) then
             changed = any(sysc%highlight_rgba_transient /= sysc%highlight_rgba_transient_acc)
          else
             changed = .true.
          end if
       else
          changed = any(sysc%highlight_rgba_transient_acc >= 0._c_float)
       end if

       ! display the accumulated highlights and reset the accumulator
       if (changed) then
          sysc%highlight_rgba_transient = sysc%highlight_rgba_transient_acc
          call sysc%post_event(lastchange_render)
       end if
       sysc%highlight_rgba_transient_acc = -1._c_float
    elseif (allocated(sysc%highlight_rgba_transient)) then
       ! no accumulator: clear the displayed highlights, if any
       changed = any(sysc%highlight_rgba_transient >= 0._c_float)
       deallocate(sysc%highlight_rgba_transient)
       if (changed) then
          call sysc%post_event(lastchange_render)
       end if
    end if

  end subroutine highlight_transient_commit

  !> Select (persistent highlight) all cell atoms in the system.
  module subroutine highlight_all(sysc)
    use gui_main, only: ColorHighlightSelectScene
    class(sysconf), intent(inout) :: sysc

    integer :: i, nat
    integer, allocatable :: iat(:)

    if (sysc%status < sys_init) return
    nat = sys(sysc%id)%c%ncel
    if (nat <= 0) return

    allocate(iat(nat))
    do i = 1, nat
       iat(i) = i
    end do
    call sysc%highlight_atoms(.false.,iat,atlisttype_ncel_frac,&
       spread(ColorHighlightSelectScene,2,nat))

  end subroutine highlight_all

  !> Invert the persistent selection of all cell atoms in the system. Atoms
  !> currently selected become unselected and vice versa.
  module subroutine highlight_invert(sysc)
    use gui_main, only: ColorHighlightSelectScene
    class(sysconf), intent(inout) :: sysc

    integer :: i, nat, nsel, nuns
    integer, allocatable :: sel(:), uns(:)

    if (sysc%status < sys_init) return
    nat = sys(sysc%id)%c%ncel
    if (nat <= 0) return

    ! split the cell atoms into selected and unselected
    call sysc%highlighted_atom_list(nsel,sel)
    allocate(uns(nat))
    nuns = 0
    do i = 1, nat
       if (.not.any(sel(1:nsel) == i)) then
          nuns = nuns + 1
          uns(nuns) = i
       end if
    end do

    if (nsel > 0) &
       call sysc%highlight_clear(.false.,sel(1:nsel),atlisttype_ncel_frac)
    if (nuns > 0) &
       call sysc%highlight_atoms(.false.,uns(1:nuns),atlisttype_ncel_frac,&
          spread(ColorHighlightSelectScene,2,nuns))

  end subroutine highlight_invert

  !> Return the list of highlighted (selected) cell atoms. On output, nat is the
  !> number of selected atoms and iat(1:nat) their cell-atom indices. iat is
  !> allocated to ncel; only the first nat entries are meaningful. Returns
  !> nat = 0 if the system is not initialized or has no selection.
  module subroutine highlighted_atom_list(sysc,nat,iat)
    class(sysconf), intent(in) :: sysc
    integer, intent(out) :: nat
    integer, allocatable, intent(inout) :: iat(:)

    integer :: i, ncel

    nat = 0
    if (sysc%status < sys_init) return
    ncel = sys(sysc%id)%c%ncel
    if (ncel <= 0) return

    if (allocated(iat)) then
       if (size(iat,1) < ncel) deallocate(iat)
    end if
    if (.not.allocated(iat)) allocate(iat(ncel))

    if (.not.allocated(sysc%highlight_rgba)) return
    do i = 1, min(ncel,size(sysc%highlight_rgba,2))
       if (any(sysc%highlight_rgba(:,i) >= 0._c_float)) then
          nat = nat + 1
          iat(nat) = i
       end if
    end do

  end subroutine highlighted_atom_list

  !> Create a new system containing only the highlighted (selected)
  !> atoms of this system. By default the new system preserves the
  !> parent type (crystal or molecule). If forcemolecule is present
  !> and true, the selection is always turned into a non-periodic
  !> molecule.
  module subroutine new_system_from_highlighted(sysc,forcemolecule)
    use crystalseedmod, only: crystalseed
    use param, only: isformat_r_derived
    class(sysconf), intent(inout) :: sysc
    logical, intent(in), optional :: forcemolecule

    integer :: nat, id
    integer, allocatable :: iat(:)
    type(crystalseed), allocatable :: seed(:)
    logical :: molecule

    ! consistency checks
    id = sysc%id
    if (.not.ok_system(id,sys_init)) return

    ! whether to force the new system to be a molecule
    molecule = .false.
    if (present(forcemolecule)) molecule = forcemolecule

    ! build the seed with the selected atoms; no-op if nothing is selected
    allocate(seed(1))
    call seed_from_highlighted(sysc,seed(1),nat,iat,molecule)
    if (nat == 0) return
    seed(1)%name = trim(sysc%seed%name) // " (selection)"

    ! derived system
    seed(1)%file = ""
    seed(1)%isformat = isformat_r_derived

    ! create the new system (add_systems_from_seeds selects it in the tree)
    call add_systems_from_seeds(1,seed)
    call launch_initialization_thread()

  end subroutine new_system_from_highlighted

  !> Copy the selected atoms to the clipboard. A molecule is copied as
  !> Cartesian coordinates; a crystal keeps its lattice, so the
  !> fragment can be rebuilt in the periodic frame it came from. Does
  !> nothing if no atoms are selected.
  module subroutine copy_highlighted(sysc)
    use crystalseedmod, only: crystalseed
    class(sysconf), intent(inout) :: sysc

    integer :: nat, id, ianchor, iattach
    integer, allocatable :: iat(:)
    real*8 :: xdir(3)
    type(crystalseed) :: seed

    ! consistency checks
    id = sysc%id
    if (.not.ok_system(id,sys_init)) return

    ! build the seed with the selected atoms; keep the old clipboard if none
    call seed_from_highlighted(sysc,seed,nat,iat,sys(id)%c%ismolecule)
    if (nat == 0) return

    ! calculate where the fragment attaches
    call clipboard_anchor(sysc,nat,iat,ianchor,iattach,xdir)

    ! fill the clipboard
    sysclip%seed = seed
    sysclip%label = formula_label(seed)
    sysclip%haslattice = (seed%useabr > 0)
    sysclip%ianchor = ianchor
    sysclip%iattach = iattach
    sysclip%xdir = xdir
    sysclip%isfilled = .true.

  end subroutine copy_highlighted

  !> Empty the clipboard, releasing the copied atoms.
  module subroutine clipboard_clear()

    call sysclip%seed%end()
    sysclip%isfilled = .false.
    sysclip%haslattice = .false.
    sysclip%ianchor = 0
    sysclip%iattach = 0
    sysclip%xdir = (/1d0,0d0,0d0/)
    sysclip%label = ""

  end subroutine clipboard_clear

  !> Create a new system from the atoms in the clipboard: a molecule if
  !> molecule is true, a crystal otherwise. Pasting as a crystal
  !> requires the clipboard to carry a lattice (i.e. the atoms were
  !> copied from a crystal). Does nothing if the clipboard is empty.
  module subroutine paste_clipboard(molecule)
    use crystalseedmod, only: crystalseed
    use tools_math, only: m_x2c_from_cellpar
    use tools_io, only: ferror, warning
    use param, only: isformat_r_derived
    logical, intent(in) :: molecule

    integer :: i, ier
    type(crystalseed), allocatable :: seed(:)
    real*8 :: x2c(3,3)

    ! consistency checks
    if (.not.sysclip%isfilled) return
    if (.not.molecule .and. .not.sysclip%haslattice) return

    allocate(seed(1))
    seed(1) = sysclip%seed

    if (molecule) then
       ! atoms copied from a crystal are in fractional coordinates: put them in
       ! absolute Cartesian (bohr) before the cell is dropped
       if (seed(1)%useabr > 0) then
          if (seed(1)%useabr == 1) then
             x2c = m_x2c_from_cellpar(seed(1)%aa,seed(1)%bb,ier)
             if (ier /= 0) then
                call ferror('paste_clipboard','invalid cell parameters in the copied fragment',warning)
                return
             end if
          else
             x2c = seed(1)%m_x2c
          end if
          do i = 1, seed(1)%nat
             seed(1)%x(:,i) = matmul(x2c,seed(1)%x(:,i))
          end do
       end if
       call seed_make_molecule(seed(1))
    end if

    ! derived system
    seed(1)%name = "clipboard (" // sysclip%label // ")"
    seed(1)%file = ""
    seed(1)%isformat = isformat_r_derived

    ! create the new system (add_systems_from_seeds selects it in the tree)
    call add_systems_from_seeds(1,seed)
    call launch_initialization_thread()

  end subroutine paste_clipboard

  !> Cut the selected atoms of this system: copy them to the clipboard
  !> and then remove them from the system. Does nothing if no atoms are
  !> selected.
  module subroutine cut_highlighted(sysc,errmsg)
    class(sysconf), intent(inout) :: sysc
    character(len=:), allocatable, intent(inout) :: errmsg

    errmsg = ""
    call sysc%copy_highlighted()
    call sysc%edit_highlighted_atoms(remove=.true.,errmsg=errmsg)

  end subroutine cut_highlighted

  !> Remove, merge or duplicate the highlighted atoms in the system.
  module subroutine edit_highlighted_atoms(sysc,remove,merge,duplicate,errmsg)
    class(sysconf), intent(inout) :: sysc
    logical, intent(in), optional :: remove, merge, duplicate
    character(len=:), allocatable, intent(inout) :: errmsg

    integer :: nat, id
    integer, allocatable :: iat(:)
    character(len=:), allocatable :: lab

    errmsg = ""
    lab = "Edit atoms"
    if (present(remove)) then
       if (remove) lab = "Delete atoms"
    end if
    if (present(merge)) then
       if (merge) lab = "Merge atoms"
    end if
    if (present(duplicate)) then
       if (duplicate) lab = "Duplicate atoms"
    end if

    ! consistency checks
    id = sysc%id
    if (.not.ok_system(id,sys_init)) return

    ! nothing to do if no atom is highlighted (the highlight array may not even
    ! be allocated, e.g. when the Delete key is pressed with only a
    ! transient/symmetry highlight)
    call sysc%highlighted_atom_list(nat,iat)
    if (nat == 0) return

    ! remove/merge/duplicate the atoms; a removal keeps the bonding of
    ! the surviving atoms (copybonding is absent when remove is)
    call sys(id)%c%edit_atom_list(nat,iat(1:nat),remove,merge,duplicate,errmsg=errmsg,&
       copybonding=remove)
    if (has_errmsg(errmsg)) return

    ! the geometry has changed
    ! the edit failed: do not record a geometry change over a structure
    ! that was not actually modified (it would capture a bad undo state)
    if (len_trim(errmsg) > 0) return
    call sysc%post_event(lastchange_geometry,label=lab)

  end subroutine edit_highlighted_atoms

  !> Remove, merge or duplicate the highlighted species in the system.
  module subroutine edit_highlighted_species(sysc,selected,remove,merge,duplicate,errmsg)
    use crystalseedmod, only: crystalseed
    use types, only: species
    class(sysconf), intent(inout) :: sysc
    logical, intent(in) :: selected(:)
    logical, intent(in), optional :: remove, merge, duplicate
    character(len=:), allocatable, intent(inout) :: errmsg

    type(crystalseed) :: seed
    integer :: i, nat, id, ipres, nspc
    integer, allocatable :: iat(:), map(:)
    logical :: remove_, merge_, duplicate_
    type(species), allocatable :: spc(:)

    errmsg = ""

    ! check input options
    remove_ = .false.
    merge_ = .false.
    duplicate_ = .false.
    ipres = 0
    if (present(remove)) then
       remove_ = remove
       if (remove_) ipres = ipres + 1
    end if
    if (present(merge)) then
       merge_ = merge
       if (merge_) ipres = ipres + 1
    end if
    if (present(duplicate)) then
       duplicate_ = duplicate
       if (duplicate_) ipres = ipres + 1
    end if
    if (ipres == 0) return
    if (ipres > 1) then
       errmsg = 'more than one of merge/remove/duplicate'
       return
    end if

    ! consistency checks
    id = sysc%id
    if (.not.ok_system(id,sys_init)) return
    if (size(selected,1) /= sys(id)%c%nspc) return

    ! remove/merge the highlighted atoms
    if (remove_ .or. merge_) then
       call sysc%highlighted_atom_list(nat,iat)
       ! a merge with no atoms selected changes nothing, and the geometry
       ! event below would reset the loaded fields over an unchanged
       ! structure. A removal still has the species themselves to drop
       if (merge_ .and. nat == 0) return

       ! remove/merge/duplicate the atoms; a removal keeps the bonding
       ! of the surviving atoms
       if (nat > 0) then
          call sys(id)%c%edit_atom_list(nat,iat(1:nat),remove,merge,duplicate,errmsg=errmsg,&
             copybonding=remove_)
          if (has_errmsg(errmsg)) return
       end if
    end if

    if (remove_ .or. duplicate_) then
       ! make seed from this crystal (the atom set does not change here,
       ! so the bonding is carried through the species edit)
       call sys(id)%c%makeseed(seed,copysym=.false.,copybonding=.true.)

       if (remove_) then
          ! remove the species
          allocate(spc(count(.not.selected)),map(sys(id)%c%nspc))
          map = 0
          nspc = 0
          do i = 1, sys(id)%c%nspc
             if (.not.selected(i)) then
                nspc = nspc + 1
                spc(nspc) = sys(id)%c%spc(i)
                map(i) = nspc
             end if
          end do
       elseif (duplicate_) then
          ! duplicate the species
          allocate(spc(sys(id)%c%nspc+count(selected)),map(sys(id)%c%nspc))
          map = 0
          nspc = 0
          do i = 1, sys(id)%c%nspc
             nspc = nspc + 1
             spc(nspc) = sys(id)%c%spc(i)
             map(i) = nspc
             if (selected(i)) then
                nspc = nspc + 1
                spc(nspc) = sys(id)%c%spc(i)
             end if
          end do
       end if

       ! remap the species in the seed
       seed%nspc = nspc
       seed%spc = spc
       do i = 1, seed%nat
          seed%is(i) = map(seed%is(i))
       end do

       ! build the new crystal
       call sys(id)%c%struct_new(seed,errmsg=errmsg)
       if (len_trim(errmsg) > 0) then
          errmsg = "Could not rebuild the structure after editing the species: " // errmsg
          return
       end if
    end if

    ! the geometry has changed
    call sysc%post_event(lastchange_geometry,label="Change species")

  end subroutine edit_highlighted_species

  ! Show a simple combo using the allowed atom types. Type is the
  ! initial and final atom type in the combo.
  module function attype_combo_simple(sysc,label,type,allowed,units,sameline)
    use utils, only: iw_combo_simple
    class(sysconf), intent(inout) :: sysc
    character(len=*), intent(in) :: label
    integer, intent(inout) :: type
    integer, intent(in) :: allowed(:)
    logical, intent(in), optional :: units, sameline
    logical :: attype_combo_simple

    character(len=:), allocatable :: strcombo
    logical :: allowedin(atlisttype_NUM)
    integer :: i, id, icombo, icount, itype
    integer :: decode(0:atlisttype_NUM-1)
    logical :: units_

    ! consistency checks and initialize
    attype_combo_simple = .false.
    id = sysc%id
    if (.not.ok_system(id,sys_init)) return
    units_ = .true.
    if (present(units)) units_ = units

    ! build the allowed mask
    allowedin = .false.
    do i = 1, size(allowed,1)
       allowedin(allowed(i)) = .true.
    end do

    ! deactivate the unallowed types
    if (sys(id)%c%ismolecule) then
       allowedin(atlisttype_nneq) = .false.
       allowedin(atlisttype_ncel_frac) = .false.
    end if

    ! if the input type is not allowed, reset it
    itype = -1
    if (.not.allowedin(type)) then
       if (sys(id)%c%ismolecule) then
          if (allowedin(atlisttype_ncel_ang)) then
             itype = atlisttype_ncel_ang
          elseif (allowedin(atlisttype_ncel_bohr)) then
             itype = atlisttype_nneq
          end if
       else
          if (allowedin(atlisttype_ncel_frac)) then
             itype = atlisttype_ncel_frac
          elseif (allowedin(atlisttype_ncel_ang)) then
             itype = atlisttype_ncel_ang
          elseif (allowedin(atlisttype_ncel_ang)) then
             itype = atlisttype_nneq
          end if
       end if
    else
       itype = type
    end if
    if (itype < 0) then
       do i = 1, size(allowedin,1)
          if (allowedin(i)) then
             itype = i
             exit
          end if
       end do
    end if
    if (itype < 0) return

    ! build the combo string
    strcombo = ""
    if (allowedin(atlisttype_species)) strcombo = strcombo // "Species" // c_null_char
    if (allowedin(atlisttype_nneq)) strcombo = strcombo // "Symmetry unique" // c_null_char
    if (.not.sys(id)%c%ismolecule .and. allowedin(atlisttype_ncel_frac)) &
       strcombo = strcombo // "Fractional" // c_null_char
    if (allowedin(atlisttype_ncel_bohr)) then
       if (units_) then
          strcombo = strcombo // "Cartesian (bohr)" // c_null_char
       else
          strcombo = strcombo // "Cartesian" // c_null_char
       end if
    end if
    if (allowedin(atlisttype_ncel_ang)) then
       if (units_) then
          strcombo = strcombo // "Cartesian (Å)" // c_null_char
       else
          strcombo = strcombo // "Cartesian" // c_null_char
       end if
    end if
    if (allowedin(atlisttype_nmol)) strcombo = strcombo // "Molecules" // c_null_char
    strcombo = strcombo // c_null_char // c_null_char

    ! encode the combo
    icombo = -1
    icount = -1
    do i = 1, size(allowedin,1)
       if (allowedin(i)) then
          icount = icount + 1
          decode(icount) = i
          if (itype == i) icombo = icount
       end if
    end do

    ! the actual combo
    call iw_combo_simple(label,strcombo,icombo,changed=attype_combo_simple,sameline=sameline)

    ! decode the combo
    type = decode(icombo)

  end function attype_combo_simple

  ! For the given atom type, return the number of entities (atoms,
  ! species, molecules, etc.)
  module function attype_number(sysc,type)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: type
    integer :: attype_number

    integer :: isys

    ! initialize
    attype_number = 0
    isys = sysc%id

    ! get the atom number
    if (type == atlisttype_species) then
       attype_number = sys(isys)%c%nspc
    elseif (type == atlisttype_nneq) then
       attype_number = sys(isys)%c%nneq
    elseif (type == atlisttype_nmol) then
       attype_number = sys(isys)%c%nmol
    else
       attype_number = sys(isys)%c%ncel
    end if

  end function attype_number

  ! For the given atom type, return the ID of the corresponding
  ! atomic species. If this cannot be satisfied (e.g. type is nmol),
  ! return zero.
  module function attype_species(sysc,type,id)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: type
    integer, intent(in) :: id
    integer :: attype_species

    integer :: isys

    ! initialize
    attype_species = 0
    isys = sysc%id

    ! get the species ID
    if (type == atlisttype_species) then
       attype_species = id
    elseif (type == atlisttype_nneq) then
       attype_species = sys(isys)%c%at(id)%is
    elseif (type /= atlisttype_nmol) then
       attype_species = sys(isys)%c%atcel(id)%is
    end if

  end function attype_species

  ! For the given atom type, set the corresponding atomic species.
  module subroutine set_attype_species(sysc,type,id,is,copybonding,errmsg)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: type
    integer, intent(in) :: id
    integer, intent(in) :: is
    logical, intent(in), optional :: copybonding
    character(len=:), allocatable, intent(inout) :: errmsg

    integer :: isys, i, nat
    integer, allocatable :: iat(:)
    logical :: copybonding_

    errmsg = ""

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return
    copybonding_ = .false.
    if (present(copybonding)) copybonding_ = copybonding

    ! initialize
    allocate(iat(sys(isys)%c%ncel))
    nat = 0

    ! pick the atoms of row id, however the caller's table is grouped (a whole
    ! species, a whole non-equivalent orbit, a molecule, or one cell atom)
    do i = 1, sys(isys)%c%ncel
       if (sysc%attype_celatom_to_id(type,i) == id) then
          nat = nat + 1
          iat(nat) = i
       end if
    end do

    ! nothing to move: not an edit, and the geometry event below would reset
    ! the loaded fields and the vibrations over an unchanged structure
    if (nat == 0) return

    ! execute
    call sys(isys)%c%change_atom_species(nat,iat,is,copybonding=copybonding_,errmsg=errmsg)

    ! the geometry has changed
    ! the edit failed: do not record a geometry change over a structure
    ! that was not actually modified (it would capture a bad undo state)
    if (len_trim(errmsg) > 0) return
    call sysc%post_event(lastchange_geometry,label="Change species")

  end subroutine set_attype_species

  ! For the given atom type, return the corresponding atom name.
  module function attype_name(sysc,type,id)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: type
    integer, intent(in) :: id
    character(len=:), allocatable :: attype_name

    integer :: isys

    ! initialize
    attype_name = ""
    isys = sysc%id

    ! get the atom name
    if (type == atlisttype_species) then
       attype_name = trim(sys(isys)%c%spc(id)%name)
    elseif (type == atlisttype_nneq) then
       attype_name = trim(sys(isys)%c%at(id)%name)
    elseif (type /= atlisttype_nmol) then
       attype_name = trim(sys(isys)%c%at(sys(isys)%c%atcel(id)%idx)%name)
    end if

  end function attype_name

  ! For the given atom type, set the corresponding atom name.
  module subroutine set_attype_name(sysc,type,id,str)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: type
    integer, intent(in) :: id
    character(len=*), intent(in) :: str

    integer :: isys

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return

    if (type == atlisttype_species) then
       sys(isys)%c%spc(id)%name = str
    elseif (type == atlisttype_nneq) then
       sys(isys)%c%at(id)%name = str
    elseif (type /= atlisttype_nmol) then
       sys(isys)%c%at(sys(isys)%c%atcel(id)%idx)%name = str
    end if

    ! the geometry has changed
    call sysc%post_event(lastchange_geometry,label="Rename atoms")

  end subroutine set_attype_name

  ! For the given atom type and id, set the site occupancy to occ. The
  ! occupancy lives on the non-equivalent atom, so a change in the cell list
  ! applies to all symmetry-equivalent atoms.
  module subroutine set_attype_occupancy(sysc,type,id,occ)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: type
    integer, intent(in) :: id
    real*8, intent(in) :: occ

    integer :: isys

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return

    ! occupancy is clamped to (0,1] (0 would be a vacancy, rejected by seed_check)
    if (type == atlisttype_nneq) then
       sys(isys)%c%at(id)%occ = min(max(occ,1d-10),1d0)
    elseif (type /= atlisttype_species .and. type /= atlisttype_nmol) then
       sys(isys)%c%at(sys(isys)%c%atcel(id)%idx)%occ = min(max(occ,1d-10),1d0)
    else
       return
    end if

    ! update the partial-occupancy flag
    call sys(isys)%c%set_haveocc()

    ! the geometry has changed
    call sysc%post_event(lastchange_geometry,label="Change occupancy")

  end subroutine set_attype_occupancy

  ! For the given atom type and id, return the site occupancy. The occupancy
  ! lives on the non-equivalent atom, reached directly (nneq) or via the
  ! complete-list index (cell lists).
  module function attype_occupancy(sysc,type,id)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: type
    integer, intent(in) :: id
    real*8 :: attype_occupancy

    integer :: isys

    attype_occupancy = 1d0
    isys = sysc%id
    if (type == atlisttype_nneq) then
       attype_occupancy = sys(isys)%c%at(id)%occ
    elseif (type /= atlisttype_species .and. type /= atlisttype_nmol) then
       attype_occupancy = sys(isys)%c%at(sys(isys)%c%atcel(id)%idx)%occ
    end if

  end function attype_occupancy

  ! For the given atom type and id, return the list of occupants of a mixed
  ! site ("Ta 0.500 / Mg 0.250 / Na 0.250"), or an empty string if not mixed.
  module function attype_mixed(sysc,type,id)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: type
    integer, intent(in) :: id
    character(len=:), allocatable :: attype_mixed

    integer :: isys, ineq

    attype_mixed = ""
    isys = sysc%id
    if (type == atlisttype_nneq) then
       ineq = id
    elseif (type /= atlisttype_species .and. type /= atlisttype_nmol) then
       ineq = sys(isys)%c%atcel(id)%idx
    else
       return
    end if
    attype_mixed = sys(isys)%c%mix_string(ineq,decimal=3)

  end function attype_mixed

  ! For the given atom type, return the corresponding atomic
  ! coordinates.
  module function attype_coordinates(sysc,type,id)
    use param, only: bohrtoa
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: type
    integer, intent(in) :: id
    real*8 :: attype_coordinates(3)

    integer :: isys

    ! initialize
    attype_coordinates = 0d0
    isys = sysc%id

    ! get the atom name
    if (type == atlisttype_nneq) then
       attype_coordinates = sys(isys)%c%at(id)%x
    elseif (type == atlisttype_ncel_frac) then
       attype_coordinates = sys(isys)%c%atcel(id)%x
    elseif (type == atlisttype_ncel_bohr) then
       if (sys(isys)%c%ismolecule) then
          attype_coordinates = sys(isys)%c%atcel(id)%r + sys(isys)%c%molx0
       else
          attype_coordinates = sys(isys)%c%atcel(id)%r
       end if
    elseif (type == atlisttype_ncel_ang) then
       if (sys(isys)%c%ismolecule) then
          attype_coordinates = (sys(isys)%c%atcel(id)%r + sys(isys)%c%molx0) * bohrtoa
       else
          attype_coordinates = sys(isys)%c%atcel(id)%r * bohrtoa
       end if
    end if

  end function attype_coordinates

  ! For the given atom type, return the decimals with which to
  ! represent the atomic coordinates.
  module function attype_coordinates_decimals(sysc,type)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: type
    integer :: attype_coordinates_decimals

    if (type == atlisttype_nneq .or. type == atlisttype_ncel_frac) then
       attype_coordinates_decimals = 6
    else
       attype_coordinates_decimals = 4
    end if

  end function attype_coordinates_decimals

  ! For the given atom type, return the units of the atomic coordinates
  ! ("Å", "bohr", or "fractional"), for use in column headers and labels.
  module function attype_coordinates_units(sysc,type)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: type
    character(len=:), allocatable :: attype_coordinates_units

    if (type == atlisttype_ncel_ang) then
       attype_coordinates_units = "Å"
    elseif (type == atlisttype_ncel_bohr) then
       attype_coordinates_units = "bohr"
    else
       attype_coordinates_units = "fractional"
    end if

  end function attype_coordinates_units

  ! If mask is present, return a logical mask of length equal to the
  ! number of atoms in the cell, with .true. if the atom matches one
  ! of the given ids for the corresponding atom type. If imask is
  ! present, return a mask of length equal to the number of atoms in the
  ! cell. For a given element i in the mask, imask(i) is zero if this is
  ! not one of the atoms in ids for the corresponding type. If it is,
  ! imask(i) has type ids(imask(i)).
  module subroutine attype_celatom_mask(sysc,type,ids,mask,imask)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: type
    integer, intent(in) :: ids(:)
    logical, allocatable, intent(inout), optional :: mask(:)
    integer, allocatable, intent(inout), optional :: imask(:)

    integer :: nat, i, j, id
    logical :: ok

    ! initialize
    if (present(mask)) then
       if (allocated(mask)) deallocate(mask)
    end if
    if (present(imask)) then
       if (allocated(imask)) deallocate(imask)
    end if

    ! consistency checks
    id = sysc%id
    if (.not.ok_system(id,sys_init)) return

    ! initialize mask
    nat = sys(id)%c%ncel
    if (nat <= 0) return
    if (present(mask)) then
       allocate(mask(nat))
       mask = .false.
    end if
    if (present(imask)) then
       allocate(imask(nat))
       imask = 0
    end if

    do i = 1, size(ids,1)
       do j = 1, nat
          if (type == atlisttype_species) then
             ok = sys(id)%c%atcel(j)%is == ids(i)
          elseif (type == atlisttype_nneq) then
             ok = sys(id)%c%atcel(j)%idx == ids(i)
          elseif (type == atlisttype_nmol) then
             ok = sys(id)%c%idatcelmol(1,j) == ids(i)
          else
             ok = (j == ids(i))
          end if
          if (ok) then
             if (present(mask)) mask(j) = .true.
             if (present(imask)) imask(j) = i
          end if
       end do
    end do

  end subroutine attype_celatom_mask

  ! Given the celatom number id, return the corresponding id
  ! corresponding to the given type.
  module function attype_celatom_to_id(sysc,type,id)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: type
    integer, intent(in) :: id
    integer :: attype_celatom_to_id

    integer :: isys

    ! initialize
    attype_celatom_to_id = 0
    isys = sysc%id
    if (id < 1 .or. id > sys(isys)%c%ncel) return

    if (type == atlisttype_species) then
       attype_celatom_to_id = sys(isys)%c%atcel(id)%is
    elseif (type == atlisttype_nneq) then
       attype_celatom_to_id = sys(isys)%c%atcel(id)%idx
    elseif (type == atlisttype_nmol) then
       attype_celatom_to_id = sys(isys)%c%idatcelmol(1,id)
    else
       attype_celatom_to_id = id
    end if

  end function attype_celatom_to_id

  !> Whether the cell atoms iat(:) make up whole groups of the atom-list
  !> type type: every cell atom in the group of one of them is in iat
  !> too. A style grouped by type then changes for exactly these atoms
  !> by changing the rows of their groups.
  module function attype_rows_whole(sysc,type,iat) result(ok)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: type
    integer, intent(in) :: iat(:)
    logical :: ok

    integer :: i
    integer, allocatable :: id(:)
    logical, allocatable :: intarget(:), touched(:)

    ! one cell atom per group
    ok = (type == atlisttype_ncel_frac .or. type == atlisttype_ncel_bohr .or.&
       type == atlisttype_ncel_ang)
    if (ok) return

    ! the group of every cell atom, and the cell atoms of the target
    id = sysc%attype_celatom_ids(type)
    if (size(id,1) == 0) return
    allocate(intarget(size(id,1)))
    intarget = .false.
    do i = 1, size(iat,1)
       if (iat(i) >= 1 .and. iat(i) <= size(id,1)) intarget(iat(i)) = .true.
    end do

    ! the groups the target touches, and whether any of their atoms is
    ! left out of it
    allocate(touched(maxval(id)))
    touched = .false.
    do i = 1, size(id,1)
       if (intarget(i)) touched(id(i)) = .true.
    end do
    ok = .not.any(touched(id) .and. .not.intarget)

  end function attype_rows_whole

  !> The groups of the atom-list type type that the cell atoms iat(:)
  !> belong to, each once.
  module function attype_rows(sysc,type,iat) result(irow)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: type
    integer, intent(in) :: iat(:)
    integer, allocatable :: irow(:)

    integer :: i, n, id
    logical, allocatable :: seen(:)

    allocate(irow(size(iat,1)),seen(sysc%attype_number(type)))
    seen = .false.
    n = 0
    do i = 1, size(iat,1)
       id = sysc%attype_celatom_to_id(type,iat(i))
       if (id <= 0 .or. id > size(seen,1)) cycle
       if (seen(id)) cycle
       seen(id) = .true.
       n = n + 1
       irow(n) = id
    end do
    irow = irow(1:n)

  end function attype_rows

  !> The group of the atom-list type type that each cell atom belongs
  !> to (empty if the system is not initialized).
  module function attype_celatom_ids(sysc,type) result(id)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: type
    integer, allocatable :: id(:)

    integer :: i

    if (.not.ok_system(sysc%id,sys_init)) then
       allocate(id(0))
       return
    end if
    allocate(id(sys(sysc%id)%c%ncel))
    do i = 1, size(id,1)
       id(i) = sysc%attype_celatom_to_id(type,i)
    end do

  end function attype_celatom_ids

  !> The atom-list type of the cell atoms that the tables and styles of
  !> this system use: fractional coordinates in a crystal, Cartesian
  !> (angstrom) in a molecule.
  module function attype_celatom_type(sysc) result(type)
    class(sysconf), intent(inout) :: sysc
    integer :: type

    type = atlisttype_ncel_frac
    if (sys(sysc%id)%c%ismolecule) type = atlisttype_ncel_ang

  end function attype_celatom_type

  ! Given the identifier id belonging to type typein, return the only
  ! ID corresponding to type type that matches it. Example: if given
  ! non-equivalent atom ID 3, return the species ID of the species
  ! corresponding to that atom. If the result is ambiguous, return
  ! 0. Example of ambiguous result: return the non-equivalent atom ID
  ! corresponding to species 3.
  module function attype_type_id_to_id(sysc,typein,id,typeout)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: typein
    integer, intent(in) :: id
    integer, intent(in) :: typeout
    integer :: attype_type_id_to_id

    ! initialize and return the same ID if the types are equal
    attype_type_id_to_id = 0
    if (typein == typeout) then
       attype_type_id_to_id = id
       return
    end if
    if (typeout == atlisttype_species) then
       attype_type_id_to_id = sysc%attype_species(typein,id)
    elseif (typein == atlisttype_ncel_frac.or.typein == atlisttype_ncel_bohr.or.&
       typein == atlisttype_ncel_ang) then
       if (typeout == atlisttype_nneq) then
          attype_type_id_to_id = sys(sysc%id)%c%atcel(id)%idx
       elseif (typeout == atlisttype_nmol) then
          attype_type_id_to_id = sys(sysc%id)%c%idatcelmol(1,id)
       else
          attype_type_id_to_id = id
       end if
    end if

  end function attype_type_id_to_id

  !> Add atom of the given atom type with species is and coordinates
  !> x. If is <= 0, add the species with Z = abs(is) to the system.
  module subroutine attype_add_atom(sysc,type,is,x,errmsg)
    use global, only: iunit_bohr, iunit_fractional
    use param, only: bohrtoa
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: type
    integer, intent(in) :: is
    real*8, intent(in) :: x(3)
    character(len=:), allocatable, intent(inout) :: errmsg

    integer :: isys
    real*8 :: x_(3)

    errmsg = ""

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return

    ! initialize
    x_ = x

    ! add the atom
    if (type == atlisttype_nneq) then
       call sys(isys)%c%add_atom(is,x_,iunit_fractional,.true.,copybonding=.true.,errmsg=errmsg)
    elseif (type == atlisttype_ncel_frac) then
       call sys(isys)%c%add_atom(is,x_,iunit_fractional,.false.,copybonding=.true.,errmsg=errmsg)
    elseif (type == atlisttype_ncel_bohr) then
       if (sys(isys)%c%ismolecule) x_ = x - sys(isys)%c%molx0
       call sys(isys)%c%add_atom(is,x_,iunit_bohr,.false.,copybonding=.true.,errmsg=errmsg)
    elseif (type == atlisttype_ncel_ang) then
       if (sys(isys)%c%ismolecule) then
          x_ = x/bohrtoa - sys(isys)%c%molx0
       else
          x_ = x/bohrtoa
       end if
       call sys(isys)%c%add_atom(is,x_,iunit_bohr,.false.,copybonding=.true.,errmsg=errmsg)
    end if

    ! the geometry has changed
    ! the edit failed: do not record a geometry change over a structure
    ! that was not actually modified (it would capture a bad undo state)
    if (len_trim(errmsg) > 0) return
    call sysc%post_event(lastchange_geometry,label="Add atom")

  end subroutine attype_add_atom

  !> Reorder the atoms in the system for the given atom types using
  !> the permutation iord.
  module subroutine attype_reorder(sysc,type,iord,errmsg)
    class(sysconf), intent(inout) :: sysc
    character(len=:), allocatable, intent(inout) :: errmsg
    integer, intent(in) :: type
    integer, intent(in) :: iord(:)

    integer :: isys

    errmsg = ""

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return

    ! reorder
    if (type == atlisttype_nneq) then
       call sys(isys)%c%reorder_atoms(iord,.true.,errmsg)
    elseif (type == atlisttype_species) then
       call sys(isys)%c%reorder_species(iord,errmsg)
    elseif (type == atlisttype_nmol) then
       call sys(isys)%c%reorder_molecules(iord,errmsg)
    else
       call sys(isys)%c%reorder_atoms(iord,.false.,errmsg)
    end if
    if (len_trim(errmsg) > 0) return

    ! the geometry has changed
    call sysc%post_event(lastchange_geometry,label="Reorder atoms")

  end subroutine attype_reorder

  !> Swap two of the atoms in the system with IDs i1 and i2 for the
  !> given atom type.
  module subroutine attype_swap_atoms(sysc,type,i1,i2,errmsg)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: type
    integer, intent(in) :: i1, i2
    character(len=:), allocatable, intent(inout) :: errmsg

    integer :: isys, ntype, i
    integer, allocatable :: iord(:)

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return

    ! get the number of entities
    ntype = sysc%attype_number(type)
    if (i1 < 1 .or. i1 > ntype .or. i2 < 1 .or. i2 > ntype) return

    ! build the permutation
    allocate(iord(ntype))
    do i = 1, ntype
       iord(i) = i
    end do
    iord(i2) = i1
    iord(i1) = i2

    errmsg = ""

    ! reorder
    call sysc%attype_reorder(type,iord,errmsg)
    deallocate(iord)

  end subroutine attype_swap_atoms

  !> Swap the two molecular fragments in the system with IDs i1 and i2.
  module subroutine swap_molecules(sysc,i1,i2,errmsg)
    class(sysconf), intent(inout) :: sysc
    character(len=:), allocatable, intent(inout) :: errmsg
    integer, intent(in) :: i1, i2

    integer :: isys, nmol, i
    integer, allocatable :: iperm(:)

    errmsg = ""

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return

    ! check the molecule IDs are in range
    nmol = sys(isys)%c%nmol
    if (i1 < 1 .or. i1 > nmol .or. i2 < 1 .or. i2 > nmol) return

    ! build the permutation that swaps the two molecules
    allocate(iperm(nmol))
    do i = 1, nmol
       iperm(i) = i
    end do
    iperm(i2) = i1
    iperm(i1) = i2

    ! reorder the molecules and signal the geometry change
    call sys(isys)%c%reorder_molecules(iperm,errmsg)
    deallocate(iperm)
    if (len_trim(errmsg) > 0) return
    call sysc%post_event(lastchange_geometry,label="Swap molecules")

  end subroutine swap_molecules

  ! For the atom identifier id corresponding to the given atom type,
  ! set the atomic position(s) in the system.
  module subroutine set_atom_position(sysc,type,id,x,forcewyc,copybonding,errmsg)
    use global, only: iunit_bohr, iunit_fractional
    use param, only: bohrtoa
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: type
    integer, intent(in) :: id
    real*8, intent(in) :: x(3)
    logical, intent(in) :: forcewyc
    logical, intent(in), optional :: copybonding
    character(len=:), allocatable, intent(inout) :: errmsg

    integer :: isys, leqv, i, ichange
    real*8 :: x_(3)
    character*3 :: pg
    real*8 :: xd(3), xdo(3), lrotm(3,3,48), ravg(3,3)
    logical :: copybonding_

    real*8, parameter :: tighteps = 1d-7

    errmsg = ""

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return

    ! initialize
    x_ = x
    copybonding_ = .false.
    if (present(copybonding)) copybonding_ = copybonding

    ! move the atom
    if (type == atlisttype_nneq) then
       if (forcewyc) then
          ! calculate the symmetrizing matrix
          pg = sys(isys)%c%sitesymm(sys(isys)%c%at(id)%x,tighteps,leqv,lrotm)
          ravg = 0d0
          do i = 1, leqv
             ravg = ravg + lrotm(:,:,i)
          end do
          ravg = ravg / leqv

          ! calculate and project the displacement vector (fractional) onto the symmetry element
          xd = x - sys(isys)%c%at(id)%x
          xd = xd - nint(xd)

          ! identify which coordinate has changed
          ichange = -1
          xdo = xd
          if (count(abs(xdo) < tighteps) == 2) then
             do i = 1, 3
                if (abs(xdo(i)) > tighteps) then
                   ichange = i
                   exit
                end if
             end do
          end if

          ! calculate the transformed difference
          xd = matmul(ravg,xd)

          ! if no displacements, do nothing
          if (norm2(xd) < tighteps) return

          ! scale to have the correct number on the relevant coordinate
          if (ichange > 0 .and. abs(xd(ichange)) > tighteps) &
             xd = xd / xd(ichange) * xdo(ichange)

          ! apply the displacement
          x_ = sys(isys)%c%at(id)%x + xd
       end if

       ! displace
       call sys(isys)%c%move_atom(id,x_,iunit_fractional,.true.,.false.,copybonding=copybonding_,errmsg=errmsg)
    elseif (type == atlisttype_ncel_frac) then
       call sys(isys)%c%move_atom(id,x_,iunit_fractional,.false.,.false.,copybonding=copybonding_,errmsg=errmsg)
    elseif (type == atlisttype_ncel_bohr) then
       if (sys(isys)%c%ismolecule) &
          x_ = x - sys(isys)%c%molx0
       call sys(isys)%c%move_atom(id,x_,iunit_bohr,.false.,.false.,copybonding=copybonding_,errmsg=errmsg)
    elseif (type == atlisttype_ncel_ang) then
       if (sys(isys)%c%ismolecule) then
          x_ = x/bohrtoa - sys(isys)%c%molx0
       else
          x_ = x/bohrtoa
       end if
       call sys(isys)%c%move_atom(id,x_,iunit_bohr,.false.,.false.,copybonding=copybonding_,errmsg=errmsg)
    end if

    ! the geometry has changed
    ! the edit failed: do not record a geometry change over a structure
    ! that was not actually modified (it would capture a bad undo state)
    if (len_trim(errmsg) > 0) return
    call sysc%post_event(lastchange_geometry,label="Move atom")

  end subroutine set_atom_position

  ! For the molecule identifier id corresponding to the given molecule
  ! coordinate type, rigidly translate the fragment so that its center
  ! of mass is at position x.
  module subroutine set_molecule_position(sysc,type,id,x,copybonding,errmsg)
    use global, only: iunit_bohr, iunit_fractional
    use param, only: bohrtoa
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: type
    integer, intent(in) :: id
    real*8, intent(in) :: x(3)
    logical, intent(in), optional :: copybonding
    character(len=:), allocatable, intent(inout) :: errmsg

    integer :: isys
    real*8 :: x_(3)
    logical :: copybonding_

    errmsg = ""

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return

    ! move the molecule (units interpreted in the internal frame, as for move_atom)
    x_ = x
    copybonding_ = .false.
    if (present(copybonding)) copybonding_ = copybonding
    if (type == atlisttype_ncel_frac) then
       call sys(isys)%c%move_molecule(id,x_,iunit_fractional,.false.,copybonding=copybonding_,errmsg=errmsg)
    elseif (type == atlisttype_ncel_bohr) then
       if (sys(isys)%c%ismolecule) &
          x_ = x - sys(isys)%c%molx0
       call sys(isys)%c%move_molecule(id,x_,iunit_bohr,.false.,copybonding=copybonding_,errmsg=errmsg)
    elseif (type == atlisttype_ncel_ang) then
       if (sys(isys)%c%ismolecule) then
          x_ = x/bohrtoa - sys(isys)%c%molx0
       else
          x_ = x/bohrtoa
       end if
       call sys(isys)%c%move_molecule(id,x_,iunit_bohr,.false.,copybonding=copybonding_,errmsg=errmsg)
    end if

    ! the geometry changed
    ! the edit failed: do not record a geometry change over a structure
    ! that was not actually modified (it would capture a bad undo state)
    if (len_trim(errmsg) > 0) return
    call sysc%post_event(lastchange_geometry,label="Move molecule")

  end subroutine set_molecule_position

  ! Rigidly rotate molecule id about its center of mass so that the
  ! Euler angles (ZYZ, radians) of its standard orientation become euler.
  module subroutine set_molecule_rotation(sysc,id,euler,copybonding,errmsg)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: id
    real*8, intent(in) :: euler(3)
    logical, intent(in), optional :: copybonding
    character(len=:), allocatable, intent(inout) :: errmsg

    integer :: isys
    logical :: copybonding_

    errmsg = ""

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return

    ! rotate the molecule
    copybonding_ = .false.
    if (present(copybonding)) copybonding_ = copybonding
    call sys(isys)%c%rotate_molecule(id,euler=euler,copybonding=copybonding_,errmsg=errmsg)

    ! the geometry has changed
    ! the edit failed: do not record a geometry change over a structure
    ! that was not actually modified (it would capture a bad undo state)
    if (len_trim(errmsg) > 0) return
    call sysc%post_event(lastchange_geometry,label="Rotate molecule")

  end subroutine set_molecule_rotation

  ! For the atom identifier id corresponding to the given atom type,
  ! set the atomic number and the name of the corresponding species.
  module subroutine set_atomic_number(sysc,type,id,iz,setatomnames,copybonding)
    use tools_io, only: nameguess
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: type
    integer, intent(in) :: id
    integer, intent(in) :: iz
    logical, intent(in), optional :: setatomnames
    logical, intent(in), optional :: copybonding

    integer :: isys, ispc, i
    logical :: setatomnames_, copybonding_

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return

    ! optional arguments
    setatomnames_ = .false.
    if (present(setatomnames)) setatomnames_ = setatomnames
    copybonding_ = .false.
    if (present(copybonding)) copybonding_ = copybonding

    ! set the atomic number
    ispc = sysc%attype_species(type,id)
    sys(isys)%c%spc(ispc)%z = iz
    sys(isys)%c%spc(ispc)%name = nameguess(iz,.true.)

    ! reset the atom names
    if (setatomnames_) then
       do i = 1, sys(isys)%c%nneq
          if (sys(isys)%c%at(i)%is == ispc) then
             sys(isys)%c%at(i)%name = sys(isys)%c%spc(ispc)%name
          end if
       end do
    end if

    ! the geometry has changed. The new element has covalent radii of its
    ! own, so the connectivity computed for the old one is only meaningful
    ! if the caller asked to keep it
    call sysc%post_event(lastchange_geometry,label="Change element")
    if (.not.copybonding_) call sysc%rebond()

  end subroutine set_atomic_number

  !> Add atomic species with atomic number iz to the system.
  module subroutine add_species(sysc,iz)
    use tools_io, only: nameguess
    use types, only: realloc
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: iz

    integer :: ispc, isys

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return

    ! add the species
    sys(isys)%c%nspc = sys(isys)%c%nspc + 1
    call realloc(sys(isys)%c%spc,sys(isys)%c%nspc)
    ispc = sys(isys)%c%nspc
    sys(isys)%c%spc(ispc)%z = iz
    sys(isys)%c%spc(ispc)%name = nameguess(iz,.true.)

    ! the geometry has changed
    call sysc%post_event(lastchange_geometry,label="Add species")

  end subroutine add_species

  ! Remove the bond between cell atoms iat1 and iat2 (iat2 at lattice vector
  ! lvec relative to iat1) by editing the connectivity in place. Posts a rebond
  ! event (not a geometry change), so fields and selections remain valid.
  module subroutine remove_bond(sysc,iat1,iat2,lvec)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: iat1, iat2
    integer, intent(in) :: lvec(3)

    integer :: isys

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return

    ! remove the bond from the connectivity and signal a rebond
    call sys(isys)%c%remove_bond(iat1,iat2,lvec)
    call sysc%post_event(lastchange_rebond,label="Remove bond")

  end subroutine remove_bond

  ! Set the bond order (0=dashed, 1=single, 2=double, 3=triple) of the bond
  ! between cell atoms iat1 and iat2 (iat2 at lattice vector lvec relative to
  ! iat1). Posts a rebond event (not a geometry change).
  module subroutine set_bond_order(sysc,iat1,iat2,lvec,order)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: iat1, iat2
    integer, intent(in) :: lvec(3)
    integer, intent(in) :: order

    integer :: isys

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return

    ! set the bond order in the connectivity and signal a rebond
    call sys(isys)%c%set_bond_order(iat1,iat2,lvec,order)
    call sysc%post_event(lastchange_rebond,label="Change bond order")

  end subroutine set_bond_order

  ! Add a bond between cell atoms iat1 and iat2 + lvec with the given
  ! bond order by editing the connectivity in place. Posts a rebond
  ! event.
  module subroutine add_bond(sysc,iat1,iat2,lvec,order)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: iat1, iat2
    integer, intent(in) :: lvec(3)
    integer, intent(in) :: order

    integer :: isys

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return

    ! add the bond to the connectivity and signal a rebond
    call sys(isys)%c%add_bond(iat1,iat2,lvec,order)
    call sysc%post_event(lastchange_rebond,label="Add bond")

  end subroutine add_bond

  ! Increase (mode = 1) or decrease (mode = 2) the valence of cell
  ! atom icel. Changes the number of hydrogens bonded to icel. In both
  ! cases the mobile substituents of icel (those whose only bonded
  ! neighbor is icel) are repositioned, keeping their bond distances,
  ! so their bond directions are maximally separated from each other
  ! and from the remaining (fixed) substituents. Posts a geometry
  ! change event.
  module subroutine change_valence(sysc,icel,mode,errmsg)
    use global, only: iunit_bohr
    use tools_math, only: cross, perpendicular
    use types, only: substituent
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: icel, mode
    character(len=:), allocatable, intent(inout) :: errmsg

    integer :: isys, i, j, nsub, nvalid, nfix, nmob, nmv, z0, ish, ihdel
    real*8 :: r0(3), u1(3), usum(3), uh(3), v(3), dh, vnorm(3)
    real*8, allocatable :: ufix(:,:), umob(:,:), dmob(:), tvmob(:,:), uall(:,:)
    integer, allocatable :: nbmob(:)
    type(substituent), allocatable :: sub(:)
    logical :: coplanar

    real*8, parameter :: eps_sum = 1d-6 ! degenerate anti-sum threshold
    real*8, parameter :: eps_coplanar = 0.1d0 ! coplanarity threshold (~6 degrees)

    errmsg = ""

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return
    if (icel < 1 .or. icel > sys(isys)%c%ncel) return

    ! position and atomic number of the clicked atom
    r0 = sys(isys)%c%atcel(icel)%r
    z0 = sys(isys)%c%spc(sys(isys)%c%atcel(icel)%is)%z

    ! Classify the substituents of icel as mobile (terminal: their only
    ! bonded neighbor is icel) or fixed; all geometry is read before
    ! any edit because every edit rebuilds the structure. In decrease
    ! mode, the first terminal hydrogen found is earmarked for removal
    ! instead.
    call sys(isys)%c%substituents(icel,nsub,sub)
    allocate(ufix(3,max(nsub,1)),umob(3,nsub+1),dmob(nsub+1),tvmob(3,nsub+1),nbmob(nsub+1))
    allocate(uall(3,max(nsub,1)))
    nvalid = 0
    nfix = 0
    nmob = 0
    ihdel = 0
    usum = 0d0
    u1 = 0d0
    do j = 1, nsub
       nvalid = nvalid + 1
       if (nvalid == 1) u1 = sub(j)%u
       uall(:,nvalid) = sub(j)%u
       if (sub(j)%terminal) then
          if (mode == 2 .and. ihdel == 0 .and. sub(j)%z == 1) then
             ! the hydrogen to be removed does not enter the direction sets
             ihdel = sub(j)%id
             nvalid = nvalid - 1
             cycle
          end if
          nmob = nmob + 1
          umob(:,nmob) = sub(j)%u
          dmob(nmob) = sub(j)%dist
          tvmob(:,nmob) = sub(j)%tv
          nbmob(nmob) = sub(j)%id
       else
          nfix = nfix + 1
          ufix(:,nfix) = sub(j)%u
       end if
       usum = usum + sub(j)%u
    end do

    if (mode == 1) then
       ! detect a coplanar substituent set
       vnorm = 0d0
       do i = 1, nvalid-1
          do j = i+1, nvalid
             v = cross(uall(:,i),uall(:,j))
             if (norm2(v) > norm2(vnorm)) vnorm = v
          end do
       end do
       coplanar = .false.
       if (norm2(vnorm) > eps_sum) then
          vnorm = vnorm / norm2(vnorm)
          coplanar = all(abs(matmul(vnorm,uall(:,1:nvalid))) < eps_coplanar)
       end if

       ! initial guess for the new hydrogen direction
       if (nvalid == 0) then
          ! no valid substituents, in the z direction
          uh = (/0d0,0d0,1d0/)
       elseif (coplanar) then
          if (norm2(usum) < eps_sum) then
             ! coplanar with zero average direction: along the normal
             uh = vnorm
          else
             ! coplanar: along the normal minus the average direction
             uh = -usum / norm2(usum) + vnorm
             uh = uh / norm2(uh)
          end if
       elseif (norm2(usum) < eps_sum) then
          ! zero average direction: along an arbitrary direction
          uh = perpendicular(u1)
       else
          ! along the average direction
          uh = -usum / norm2(usum)
       end if

       ! relax the mobile directions plus the new hydrogen
       nmv = nmob + 1
       umob(:,nmv) = uh
       if (nvalid > 0) call spread_directions(nfix,ufix,nmv,umob)

       ! move the mobile substituents in place first, then add the hydrogen
       call apply_moves()
       ish = sys(isys)%c%identify_spc("H")
       if (ish == 0) ish = -1 ! no H species: have add_atom create one (Z = 1)
       dh = sysc%atmcov(z0) + sysc%atmcov(1)
       ! the hydrogen bonds to the atom it was added to and to nothing
       ! else: the rest of the system keeps the bonds it has
       call sys(isys)%c%add_atom(ish,r0 + dh * umob(:,nmv),iunit_bohr,.false.,&
          copybonding=.true.,bondto=icel,bondx=r0,errmsg=errmsg)
    else
       ! no terminal hydrogen bonded to this atom: nothing to do
       if (ihdel == 0) return

       ! relax the remaining mobile directions
       if (nmob > 0) call spread_directions(nfix,ufix,nmob,umob)
       call apply_moves()
       call sys(isys)%c%edit_atom_list(1,(/ihdel/),remove=.true.,errmsg=errmsg,&
          copybonding=.true.)
       if (has_errmsg(errmsg)) return
    end if

    ! post the geometry change
    ! the edit failed: do not record a geometry change over a structure
    ! that was not actually modified (it would capture a bad undo state)
    if (len_trim(errmsg) > 0) return
    call sysc%post_event(lastchange_geometry,label="Change valence")

  contains
    ! Overwrite (in-place) the positions of the nmob mobile substituents.
    subroutine apply_moves()
      integer :: i
      real*8, allocatable :: rnew(:,:)

      if (nmob == 0) return
      allocate(rnew(3,sys(isys)%c%ncel))
      do i = 1, sys(isys)%c%ncel
         rnew(:,i) = sys(isys)%c%atcel(i)%r
      end do
      do i = 1, nmob
         rnew(:,nbmob(i)) = r0 + dmob(i) * umob(:,i) - tvmob(:,i)
      end do
      call sys(isys)%c%update_positions(rnew)
    end subroutine apply_moves

    ! Distribute unit vectors on the sphere so they are maximally
    ! separated from each other: the nfix vectors in ufix are kept fixed
    ! and the nmob vectors in umob are relaxed by
    ! minimizing a Thomson-style 1/r pair repulsion with tangent-plane
    ! projected gradient steps.
    subroutine spread_directions(nfix,ufix,nmob,umob)
      integer, intent(in) :: nfix, nmob
      real*8, intent(in) :: ufix(3,nfix)
      real*8, intent(inout) :: umob(3,nmob)

      integer :: it, i, j
      real*8 :: f(3,nmob), d(3), dn, gmax

      integer, parameter :: maxit = 500
      real*8, parameter :: step = 0.05d0
      real*8, parameter :: conv = 1d-6
      real*8, parameter :: dmin2 = 1d-16

      do it = 1, maxit
         ! forces on the mobile points from all other points, projected
         ! onto the tangent plane of the sphere
         gmax = 0d0
         do i = 1, nmob
            f(:,i) = 0d0
            do j = 1, nfix
               d = umob(:,i) - ufix(:,j)
               dn = max(dot_product(d,d),dmin2)
               f(:,i) = f(:,i) + d / (dn * sqrt(dn))
            end do
            do j = 1, nmob
               if (j == i) cycle
               d = umob(:,i) - umob(:,j)
               dn = max(dot_product(d,d),dmin2)
               f(:,i) = f(:,i) + d / (dn * sqrt(dn))
            end do
            f(:,i) = f(:,i) - dot_product(f(:,i),umob(:,i)) * umob(:,i)
            gmax = max(gmax,norm2(f(:,i)))
         end do
         if (gmax < conv) exit

         ! simultaneous displacement-clamped update, back onto the sphere
         do i = 1, nmob
            umob(:,i) = umob(:,i) + step * f(:,i) / max(1d0,norm2(f(:,i)))
            umob(:,i) = umob(:,i) / norm2(umob(:,i))
         end do
      end do

    end subroutine spread_directions

  end subroutine change_valence

  !> Remove cell atom icel together with its mobile hydrogen
  !> substituents (hydrogens whose only bonded neighbor is icel), then
  !> post a geometry-change event.
  module subroutine remove_atom_hydrogens(sysc,icel)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: icel

    integer :: isys, nat
    integer, allocatable :: iat(:)

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return
    if (icel < 1 .or. icel > sys(isys)%c%ncel) return

    call atom_with_hydrogens(isys,icel,nat,iat)
    call remove_atom_list(sysc,nat,iat)

  end subroutine remove_atom_hydrogens

  !> Remove cell atom icel and its terminal hydrogen substituents If
  !> doing so breaks the molecule, keep only one of the disconnected
  !> pieces: a periodically extended piece if there is any, otherwise
  !> the largest.
  module subroutine trim_branch(sysc,icel)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: icel

    integer :: isys, i, j, ncel, nat, ncomp, imax, nmemb, nmax, imol0
    integer, allocatable :: iat(:), icomp(:), imem(:), mid(:), mlvec(:,:)
    logical, allocatable :: skip(:), discrete(:)
    logical :: better

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return
    if (icel < 1 .or. icel > sys(isys)%c%ncel) return
    ncel = sys(isys)%c%ncel

    ! the atoms a plain removal would take out
    call atom_with_hydrogens(isys,icel,nat,iat)
    if (.not.allocated(sys(isys)%c%nstar) .or. .not.allocated(sys(isys)%c%idatcelmol)) then
       call remove_atom_list(sysc,nat,iat)
       return
    end if
    allocate(skip(ncel))
    skip = .false.
    skip(iat(1:nat)) = .true.
    allocate(icomp(ncel),imem(ncel),discrete(ncel))

    ! Connected components of the atoms that would be left. A component
    ! reached at two different lattice translations extends
    ! periodically, so it is not a discrete fragment. Only the molecule
    ! the clicked atom belongs to can come apart, so the walk is
    ! confined to it and the molecules that were already separate are
    ! left alone.
    imol0 = sys(isys)%c%idatcelmol(1,icel)
    do i = 1, ncel
       if (.not.skip(i)) skip(i) = (sys(isys)%c%idatcelmol(1,i) /= imol0)
    end do
    icomp = 0
    imem = 0
    ncomp = 0
    imax = 0
    nmax = 0
    do i = 1, ncel
       if (skip(i) .or. icomp(i) > 0) cycle
       ncomp = ncomp + 1
       call sys(isys)%c%walk_component(i,(/0,0,0/),imem,nmemb,mid,mlvec,&
          discrete(ncomp),skipatom=skip)
       do j = 1, nmemb
          icomp(mid(j)) = ncomp
       end do

       ! The piece that stays: a periodically extended one if there is
       ! any (those can never be removed, so keeping a discrete piece
       ! instead of one of them would trim nothing), otherwise the
       ! largest. Ties go to the lowest cell-atom index.
       if (imax == 0) then
          better = .true.
       elseif (discrete(imax) .and. .not.discrete(ncomp)) then
          better = .true.
       elseif (discrete(imax) .neqv. discrete(ncomp)) then
          better = .false.
       else
          better = (nmemb > nmax)
       end if
       if (better) then
          imax = ncomp
          nmax = nmemb
       end if
    end do

    ! add the atoms of every other discrete piece to the removal list
    do i = 1, ncel
       if (icomp(i) == 0 .or. icomp(i) == imax) cycle
       if (.not.discrete(icomp(i))) cycle
       nat = nat + 1
       iat(nat) = i
    end do

    call remove_atom_list(sysc,nat,iat)

  end subroutine trim_branch

  !> Create a bond between two picked atoms, each given as a cell atom
  !> index plus the lattice vector of the picked image (idx(1) and
  !> idx(2:4)). With removeh and if both atoms are non-hydrogen, the
  !> terminal hydrogen best aligned with the new bond is deleted from
  !> each of them first, whenever it has one; otherwise nothing but the
  !> connectivity changes. Returns a non-empty errmsg on failure.
  module subroutine create_bond(sysc,idx1,idx2,removeh,errmsg)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: idx1(4), idx2(4)
    logical, intent(in) :: removeh
    character(len=:), allocatable, intent(out) :: errmsg

    integer :: isys, i1, i2, lvec(3), idel(2), ndel
    real*8 :: r1(3), r2(3), u(3), d

    errmsg = ""

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return
    i1 = idx1(1)
    i2 = idx2(1)
    if (i1 < 1 .or. i1 > sys(isys)%c%ncel .or. i2 < 1 .or. i2 > sys(isys)%c%ncel) return
    lvec = idx2(2:4) - idx1(2:4)
    if (i1 == i2 .and. all(lvec == 0)) then
       errmsg = "An atom cannot be bonded to itself"
       return
    end if

    ! refuse a bond that is already there
    if (sys(isys)%c%find_bond(i1,i2,lvec) > 0) then
       errmsg = "These two atoms are already bonded"
       return
    end if

    ! direction of the new bond, from the first atom to the second
    r1 = sys(isys)%c%atcel(i1)%r
    r2 = sys(isys)%c%atcel(i2)%r + sys(isys)%c%x2c(dble(lvec))
    u = r2 - r1
    d = norm2(u)
    if (d < eps_dzero) then
       errmsg = "The two atoms are at the same position"
       return
    end if
    u = u / d

    ! the terminal hydrogens to delete: the one pointing at the partner
    ! on each atom, and only if both atoms are non-hydrogen
    ndel = 0
    if (removeh .and. sys(isys)%c%spc(sys(isys)%c%atcel(i1)%is)%z /= 1 .and.&
       sys(isys)%c%spc(sys(isys)%c%atcel(i2)%is)%z /= 1) then
       idel(1) = best_terminal_h(isys,i1,u)
       idel(2) = best_terminal_h(isys,i2,-u)
       ! bonding an atom to its own image can pick the same hydrogen twice
       if (idel(2) == idel(1)) idel(2) = 0
       ndel = count(idel > 0)
       idel(1:ndel) = pack(idel,idel > 0)
    end if

    ! Bond first, then delete the hydrogens: the removal carries the
    ! connectivity (including the new bond) through the rebuild
    if (ndel > 0) then
       call sys(isys)%c%add_bond(i1,i2,lvec,1)
       call sys(isys)%c%edit_atom_list(ndel,idel(1:ndel),remove=.true.,errmsg=errmsg,&
          copybonding=.true.)
       if (has_errmsg(errmsg)) then
          ! the bond was still created: post the connectivity change
          call sysc%post_event(lastchange_rebond,label="Create bond")
          return
       end if
       ! the atom list changed, so the geometry event supersedes the rebond
       ! the edit failed: do not record a geometry change over a structure
       ! that was not actually modified (it would capture a bad undo state)
       if (len_trim(errmsg) > 0) return
       call sysc%post_event(lastchange_geometry,label="Create bond")
    else
       call sysc%add_bond(i1,i2,lvec,1)
    end if

  end subroutine create_bond

  !> Add nat atoms with atomic numbers zat and Cartesian coordinates x
  !> to this system in a single rebuild. The added atoms are attached to
  !> the rest by the bonds in newbonds (see replace_atoms_fragment); with
  !> newbonds absent, by the ones a distance search finds.
  module subroutine add_atoms_fragment(sysc,nat,zat,x,newbonds,newbondx,errmsg)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: nat
    integer, intent(in) :: zat(nat)
    real*8, intent(in) :: x(3,nat)
    integer, intent(in), optional :: newbonds(:,:)
    real*8, intent(in), optional :: newbondx(:,:)
    character(len=:), allocatable, intent(inout) :: errmsg

    errmsg = ""

    if (.not.ok_system(sysc%id,sys_init)) return
    if (nat <= 0) return

    call sys(sysc%id)%c%add_fragment(nat,zat,x,copybonding=.true.,newbonds=newbonds,&
       newbondx=newbondx,errmsg=errmsg)
    ! the edit failed: do not record a geometry change over a structure
    ! that was not actually modified (it would capture a bad undo state)
    if (len_trim(errmsg) > 0) return
    call sysc%post_event(lastchange_geometry,label="Add fragment")

  end subroutine add_atoms_fragment

  !> Delete the ndel cell atoms in idel and add nadd atoms with atomic
  !> numbers zat and Cartesian coordinates x to this system in a single
  !> rebuild. The added atoms bring their internal bonding in nstar0 and
  !> attach to the rest with the bonds in newbonds: newbonds(:,i) =
  !> (added atom, pre-edit index of the atom it bonds to), a complete
  !> list, so an empty newbonds attaches the fragment to nothing. With
  !> newbonds absent, the bonds a distance search finds are used instead.
  module subroutine replace_atoms_fragment(sysc,ndel,idel,nadd,zat,x,nstar0,newbonds,newbondx,errmsg)
    use types, only: neighstar
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: ndel
    integer, intent(in) :: idel(ndel)
    integer, intent(in) :: nadd
    integer, intent(in) :: zat(nadd)
    real*8, intent(in) :: x(3,nadd)
    type(neighstar), intent(in), optional :: nstar0(nadd)
    integer, intent(in), optional :: newbonds(:,:)
    real*8, intent(in), optional :: newbondx(:,:)
    character(len=:), allocatable, intent(inout) :: errmsg

    errmsg = ""

    if (.not.ok_system(sysc%id,sys_init)) return
    if (ndel <= 0 .and. nadd <= 0) return
    ! refuse to remove every atom in the system
    if (nadd <= 0 .and. ndel >= sys(sysc%id)%c%ncel) return

    call sys(sysc%id)%c%replace_fragment(ndel,idel,nadd,zat,x,copybonding=.true.,&
       nstar0=nstar0,newbonds=newbonds,newbondx=newbondx,errmsg=errmsg)
    ! the edit failed: do not record a geometry change over a structure
    ! that was not actually modified (it would capture a bad undo state)
    if (len_trim(errmsg) > 0) return
    call sysc%post_event(lastchange_geometry,label="Replace atoms")

  end subroutine replace_atoms_fragment

  ! For the atom identifier id corresponding to the given atom type,
  ! set the atomic position(s) in the system.
  module subroutine reread_geometry_from_file(sysc,errmsg)
    use crystalseedmod, only: crystalseed, read_seeds_from_file, realloc_crystalseed
    use param, only: isformat_r_from_library, isformat_r_derived
    class(sysconf), intent(inout) :: sysc
    character(len=:), allocatable, intent(inout) :: errmsg

    integer :: isys
    character(len=:), allocatable :: file
    logical :: exist
    integer :: isformat, mol, nseed
    type(crystalseed), allocatable :: seed(:)
    logical :: collapse

    errmsg = ""

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return

    ! derived systems
    if (sysc%seed%isformat == isformat_r_derived) then
       call sys(isys)%c%struct_new(sysc%seed,errmsg=errmsg)
       if (len_trim(errmsg) > 0) return
       call sysc%post_event(lastchange_geometry,label="Reload geometry")
       call sysc%undo_reset()
       return
    end if

    ! make sure the file exists
    if (sysc%seed%ismolecule) then
       mol = 1
    else
       mol = 0
    end if
    isformat = sysc%seed%isformat
    if (isformat == isformat_r_from_library) then
       file = sysc%seed%libname
    else
       file = sysc%seed%file
       if (len_trim(file) == 0) return
       inquire(file=file,exist=exist)
       if (.not.exist) return
    end if

    ! re-read the seeds from file
    errmsg = ""
    nseed = 0
    allocate(seed(1))
    if (isformat == isformat_r_from_library) then
       call seed(1)%read_library(file,exist)
       if (.not.exist) return
    else
       call read_seeds_from_file(file,mol,isformat,.false.,nseed,seed,collapse,errmsg)
       if (len_trim(errmsg) > 0 .or. nseed == 0) return

       ! move the relevant seed to the first position
       if (nseed > 1) then
          seed(1) = seed(sysc%idseed)
          call realloc_crystalseed(seed,1)
       end if
    end if

    ! reset the geometry from the seed
    call sys(isys)%c%struct_new(seed(1),errmsg=errmsg)
    if (len_trim(errmsg) > 0) return

    ! the geometry has changed
    call sysc%post_event(lastchange_geometry,label="Reload geometry")

    ! the structure was reloaded from file: start a fresh undo history
    call sysc%undo_reset()

  end subroutine reread_geometry_from_file

  ! Change the unit cell of the system to have cell lengths aa (bohr)
  ! and angles bb (degree). If forcewyc, force the system to keep
  ! symemtry.
  module subroutine move_cell(sysc,aa,bb,forcewyc,copybonding,errmsg)
    use crystalmod, only: pointgroup_info
    use tools_math, only: m_x2c_from_cellpar, cellpar_from_metric
    class(sysconf), intent(inout) :: sysc
    real*8, intent(in) :: aa(3), bb(3)
    logical, intent(in) :: forcewyc
    logical, intent(in), optional :: copybonding
    character(len=:), allocatable, intent(inout) :: errmsg

    integer :: isys
    real*8 :: aa_(3), bb_(3)
    logical :: copybonding_
    integer :: leqv, i, n, ier
    real*8 :: g(3,3), gavg(3,3), da
    real*8, allocatable :: rotm(:,:,:)

    real*8, parameter :: tighteps = 1d-7
    real*8, parameter :: epsconv = 1d-7
    integer, parameter :: maxstep = 200

    errmsg = ""

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return
    if (sys(isys)%c%ismolecule) return

    aa_ = aa
    bb_ = bb
    if (forcewyc .and. sys(isys)%c%spgavail) then
       ! calculate the point group operations
       call sys(isys)%c%pointgroup(leqv,rotm)

       ! iteratively find a set of cell parameters that satisfies the user's input
       n = 0
       da = 1d30
       do while (da > epsconv)
          n = n + 1
          if (n > maxstep) exit
          g = m_x2c_from_cellpar(aa_,bb_,ier)
          if (ier /= 0) then
             errmsg = "invalid cell parameters"
             return
          end if
          g = matmul(transpose(g),g)

          ! calculate the symmetrizing matrix
          gavg = 0d0
          do i = 1, leqv
             gavg = gavg + matmul(transpose(rotm(:,:,i)),matmul(g,rotm(:,:,i)))
          end do
          gavg = gavg / leqv

          call cellpar_from_metric(gavg,aa_,bb_)

          if (abs(aa(1) - sys(isys)%c%aa(1)) > tighteps) then
             da = abs(aa(1) - aa_(1))
             aa_(1) = aa(1)
          elseif (abs(aa(2) - sys(isys)%c%aa(2)) > tighteps) then
             da = abs(aa(2) - aa_(2))
             aa_(2) = aa(2)
          elseif (abs(aa(3) - sys(isys)%c%aa(3)) > tighteps) then
             da = abs(aa(3) - aa_(3))
             aa_(3) = aa(3)
          elseif (abs(bb(1) - sys(isys)%c%bb(1)) > tighteps) then
             da = abs(bb(1) - bb_(1))
             bb_(1) = bb(1)
          elseif (abs(bb(2) - sys(isys)%c%bb(2)) > tighteps) then
             da = abs(bb(2) - bb_(2))
             bb_(2) = bb(2)
          elseif (abs(bb(3) - sys(isys)%c%bb(3)) > tighteps) then
             da = abs(bb(3) - bb_(3))
             bb_(3) = bb(3)
          end if
       end do

       ! do nothing if a cell could not be found
       if (da > epsconv) return
    end if

    ! move the unit cell
    copybonding_ = .false.
    if (present(copybonding)) copybonding_ = copybonding
    call sys(isys)%c%move_cell_all(aa_,bb_,copybonding=copybonding_,errmsg=errmsg)

    ! the geometry has changed
    ! the edit failed: do not record a geometry change over a structure
    ! that was not actually modified (it would capture a bad undo state)
    if (len_trim(errmsg) > 0) return
    call sysc%post_event(lastchange_geometry,label="Change cell")

  end subroutine move_cell

  !> Transform the unit cell to a standardized/reduced cell. mode is one
  !> of the celltransform_* constants (standard, primitive, primstd,
  !> niggli, delaunay). refine applies only to the standardized cells and
  !> refines the atomic positions to their ideal symmetric locations.
  module subroutine transform_cell(sysc,mode,refine,errmsg,keepcell)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: mode
    logical, intent(in) :: refine
    character(len=:), allocatable, intent(inout) :: errmsg
    logical, intent(in), optional :: keepcell

    integer :: isys
    real*8 :: x0(3,3)
    logical :: keepcell_

    errmsg = ""
    keepcell_ = .false.
    if (present(keepcell)) keepcell_ = keepcell

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return
    if (sys(isys)%c%ismolecule) return

    ! apply the transformation
    x0 = 0d0
    select case (mode)
    case (celltransform_standard)
       x0 = sys(isys)%c%cell_standard(.false.,.false.,refine,errmsg=errmsg,keepcell=keepcell_)
    case (celltransform_primitive)
       x0 = sys(isys)%c%cell_standard(.true.,.false.,refine,errmsg=errmsg)
    case (celltransform_primstd)
       x0 = sys(isys)%c%cell_standard(.true.,.true.,refine,errmsg=errmsg)
    case (celltransform_niggli)
       x0 = sys(isys)%c%cell_standard(.true.,.true.,.false.,errmsg=errmsg)
       if (.not.has_errmsg(errmsg)) x0 = sys(isys)%c%cell_niggli(errmsg=errmsg)
    case (celltransform_delaunay)
       x0 = sys(isys)%c%cell_standard(.true.,.true.,.false.,errmsg=errmsg)
       if (.not.has_errmsg(errmsg)) x0 = sys(isys)%c%cell_delaunay(errmsg=errmsg)
    case default
       return
    end select
    if (has_errmsg(errmsg)) return

    ! the geometry has changed (only if the cell actually changed)
    if (any(abs(x0) > 1d-5)) &
       call sysc%post_event(lastchange_geometry,label="Transform cell")

  end subroutine transform_cell

  !> Transform the unit cell using an arbitrary 3x3 transformation matrix
  !> x0 (lattice vectors of the new cell in the old setting, crystallographic
  !> coordinates) and origin shift t0 (fractional). If doinv, use the inverse
  !> of x0 as the transformation matrix. label is the name of the edit
  !> in the undo history (default: Transform cell).
  module subroutine transform_cell_matrix(sysc,x0,t0,doinv,errmsg,label)
    use tools_math, only: matinv
    class(sysconf), intent(inout) :: sysc
    real*8, intent(in) :: x0(3,3), t0(3)
    logical, intent(in) :: doinv
    character(len=:), allocatable, intent(inout) :: errmsg
    character(len=*), intent(in), optional :: label

    integer :: isys
    real*8 :: x0_(3,3)

    errmsg = ""

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return
    if (sys(isys)%c%ismolecule) return

    x0_ = x0
    if (doinv) call matinv(x0_,3)

    ! apply the transformation, keeping the bonding whenever the
    ! transformation allows it
    call sys(isys)%c%newcell(x0_,t0,errmsg=errmsg,copybonding=.true.)
    if (has_errmsg(errmsg)) return

    ! the geometry has changed
    ! the edit failed: do not record a geometry change over a structure
    ! that was not actually modified (it would capture a bad undo state)
    if (len_trim(errmsg) > 0) return
    if (present(label)) then
       call sysc%post_event(lastchange_geometry,label=label)
    else
       call sysc%post_event(lastchange_geometry,label="Transform cell")
    end if

  end subroutine transform_cell_matrix

  !> Set the vacuum along the crystallographic axis iaxis to vac
  !> (bohr), with the slab at position ipos (vacpos_*) in the new
  !> cell. orthogonal = make the axis perpendicular to the other two;
  !> keepmol = keep the molecules whole; docut = cut the cell at the
  !> fractional coordinate cut along the axis (otherwise, at the
  !> largest gap); copybonding = keep the bonds that do not cross the
  !> cut. See crystal%set_vacuum. changed says whether the structure
  !> was rebuilt (not if it failed, or if the cell and the slab were
  !> already as asked).
  module subroutine set_vacuum(sysc,iaxis,vac,ipos,orthogonal,keepmol,docut,cut,copybonding,errmsg,changed)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: iaxis
    real*8, intent(in) :: vac
    integer, intent(in) :: ipos
    logical, intent(in) :: orthogonal, keepmol, docut
    real*8, intent(in) :: cut
    logical, intent(in) :: copybonding
    character(len=:), allocatable, intent(inout) :: errmsg
    logical, intent(out) :: changed

    integer :: isys

    errmsg = ""
    changed = .false.

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return

    if (docut) then
       call sys(isys)%c%set_vacuum(iaxis,vac,ipos,orthogonal,keepmol,cut=cut,copybonding=copybonding,&
          errmsg=errmsg,changed=changed)
    else
       call sys(isys)%c%set_vacuum(iaxis,vac,ipos,orthogonal,keepmol,copybonding=copybonding,errmsg=errmsg,&
          changed=changed)
    end if

    ! if it failed or there was nothing to do, no geometry change is recorded
    if (has_errmsg(errmsg) .or. .not.changed) return
    call sysc%post_event(lastchange_geometry,label="Set vacuum")

  end subroutine set_vacuum

  !> Move the origin of the cell. itype is one of the origin_*
  !> constants of crystalmod (the cell atom id, the center of mass, the
  !> centering of the atoms, the closest inversion center). The bonding
  !> is kept. See crystal%cell_origin. Along the axes that have vacuum,
  !> the main view of the system keeps the atoms where they are on the
  !> screen (see view_shift; the caller holds the camera of the main
  !> scene).
  module subroutine shift_origin(sysc,itype,id,errmsg)
    use crystalmod, only: origin_inversion
    use representations, only: display_cell_window
    use display, only: rep_display
    use param, only: eye
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: itype
    integer, intent(in) :: id
    character(len=:), allocatable, intent(inout) :: errmsg

    integer :: isys
    real*8 :: t(3), xwin(3)

    real*8, parameter :: epsnull = 1d-10 ! no translation

    errmsg = ""

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return

    ! the translation; nothing to do if it is a lattice vector
    call sys(isys)%c%cell_origin(itype,id,t,errmsg)
    if (has_errmsg(errmsg)) return
    if (all(abs(t - nint(t)) < epsnull)) then
       if (itype == origin_inversion) errmsg = "The origin is already at an inversion center"
       return
    end if
    xwin = display_cell_window(isys,sysc%sc%disp,rep_display())
    call sysc%transform_cell_matrix(eye,t,.false.,errmsg,label="Move origin")
    if (has_errmsg(errmsg)) return

    ! along an axis with vacuum the view draws the slab in the cell
    ! that starts in the middle of the vacuum, which moves with the
    ! origin: the view moves by the same amount, so that the atoms
    ! stay where they are on the screen
    xwin = xwin - display_cell_window(isys,sysc%sc%disp,rep_display())
    if (any(abs(xwin) > epsnull)) call sysc%view_shift(matmul(sys(isys)%c%m_x2c,xwin))

  end subroutine shift_origin

  !> Make a crystal of this molecule, in place: the box of the
  !> molecule becomes the unit cell, with the atoms where they are and
  !> the same bonds. The main scene of the system shows the unit cell
  !> and the atoms on the cell border, as it does in a crystal, with
  !> the camera reset to show the whole cell; undo takes that back
  !> with the structure.
  module subroutine molecule_to_crystal(sysc,errmsg)
    use crystalseedmod, only: crystalseed
    use representations, only: reptype_unitcell, repflavor_unitcell_basic
    class(sysconf), intent(inout) :: sysc
    character(len=:), allocatable, intent(inout) :: errmsg

    integer :: isys
    type(crystalseed) :: seed, seedmol
    character(len=:), allocatable :: errmsg2

    errmsg = ""

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return
    if (.not.sys(isys)%c%ismolecule) return

    ! save the objects of the molecule's scene in the current undo
    ! state (capturing first an object edit still pending), so that
    ! undo can take away the unit cell added below
    if (sysc%undo_dirty) call capture_objects(sysc)
    call undo_save_objects(sysc)

    ! the same structure, as a crystal (the seed has the molecular box
    ! as the cell and the atoms in crystallographic coordinates); the
    ! molecule again if the crystal cannot be built
    call sys(isys)%c%makeseed(seedmol,copysym=.false.,copybonding=.true.)
    seed = seedmol
    seed%ismolecule = .false.
    call sys(isys)%c%struct_new(seed,errmsg=errmsg)
    if (has_errmsg(errmsg)) then
       errmsg = "Could not rebuild the structure as a crystal: " // errmsg
       call sys(isys)%c%struct_new(seedmol,errmsg=errmsg2)
       return
    end if

    ! the scene was made for a molecule
    call sysc%sc%set_kind_shown(reptype_unitcell,repflavor_unitcell_basic,.true.)
    sysc%sc%disp%border = .true.
    sysc%sc%forceresetcam = .true.

    ! the geometry has changed, in a state of its own in the undo
    ! history (never merged with a change made just before); the
    ! objects of the crystal's scene are saved in it, so that redo
    ! brings the unit cell back
    sysc%undo_lasttime = -1d30
    call sysc%post_event(lastchange_geometry,label="Molecule to crystal")
    call undo_save_objects(sysc)

  end subroutine molecule_to_crystal

  !> The number of periods of the lattice that the cell spans along
  !> each of its axes: the lattice translations along the axis that
  !> are shorter than the cell vector (the centering vectors with no
  !> component along the other two), plus one. One if the symmetry of
  !> the system is not known (crystal%havesym is zero), and in a
  !> molecule.
  module function cell_periods(sysc) result(nper)
    class(sysconf), intent(in) :: sysc
    integer :: nper(3)

    integer :: isys, i, j

    nper = 1
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return
    if (sys(isys)%c%ismolecule) return

    do j = 2, sys(isys)%c%ncv
       i = cen_axis(sys(isys)%c%cen(:,j))
       if (i > 0) nper(i) = nper(i) + 1
    end do

  end function cell_periods

  !> Make the cell span n periods of the lattice along its axis iaxis
  !> (see cell_periods), keeping the other two axes and the origin:
  !> more periods than it has repeat the cell, fewer cut it. The
  !> bonding is kept if the new cell is a whole number of the old ones.
  module subroutine cell_repeat(sysc,iaxis,n,errmsg)
    use param, only: eye
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: iaxis
    integer, intent(in) :: n
    character(len=:), allocatable, intent(inout) :: errmsg

    integer :: isys, j, jbest, nper(3)
    real*8 :: x0(3,3), r, f, d, dbest

    errmsg = ""
    if (iaxis < 1 .or. iaxis > 3 .or. n < 1) return
    nper = sysc%cell_periods()
    if (n == nper(iaxis)) return

    ! the new cell vector in terms of the old ones: a number of whole
    ! cells or, if it is not, whole cells plus the centering vector
    ! along the axis that makes up the rest. The centering vector is
    ! used as it is, off the axis by the noise of the symmetry search,
    ! because that is the lattice translation crystal%newcell accepts.
    x0 = eye
    r = real(n,8) / real(nper(iaxis),8)
    if (mod(n,nper(iaxis)) == 0) then
       x0(iaxis,iaxis) = r
    else
       isys = sysc%id
       jbest = 0
       dbest = huge(1d0)
       do j = 2, sys(isys)%c%ncv
          if (cen_axis(sys(isys)%c%cen(:,j)) /= iaxis) cycle
          f = sys(isys)%c%cen(iaxis,j) - floor(sys(isys)%c%cen(iaxis,j))
          d = abs(f - (r - floor(r)))
          if (d < dbest) then
             dbest = d
             jbest = j
          end if
       end do
       if (jbest == 0) return
       x0(:,iaxis) = sys(isys)%c%cen(:,jbest) - nint(sys(isys)%c%cen(:,jbest))
       x0(iaxis,iaxis) = floor(r) + sys(isys)%c%cen(iaxis,jbest) - floor(sys(isys)%c%cen(iaxis,jbest))
    end if
    call sysc%transform_cell_matrix(x0,(/0d0,0d0,0d0/),.false.,errmsg,label="Repeat cell")

  end subroutine cell_repeat

  !> The axis of the cell (1 to 3) along which the centering vector
  !> xcen runs: the only one along which its component is not a whole
  !> number. Zero if there is none, or more than one.
  function cen_axis(xcen) result(iaxis)
    real*8, intent(in) :: xcen(3)
    integer :: iaxis

    logical :: off(3)

    real*8, parameter :: eps = 1d-4 ! in crystallographic coordinates

    iaxis = 0
    off = (abs(xcen - nint(xcen)) >= eps)
    if (count(off) == 1) iaxis = findloc(off,.true.,1)

  end function cen_axis

  !> Passthrough to crystal%cell_nice_list and cell_nice_select: search
  !> the supercells of increasing size up to inice times the input
  !> cell. All the distinct sublattices found are returned in cand: the
  !> nc(n) cells of size n are cand(ic0(n)+1:ic0(n)+nc(n)), sorted by
  !> decreasing niceness, or by decreasing reach if doreach. ibest(n) is
  !> the index in cand of the cell chosen for size n (0 if there is
  !> none): the nicest (or the one with the longest reach), or with
  !> mindisp the best among those with the fewest phonon displacements.
  !> On error, the arrays are left unallocated and errmsg is set.
  module subroutine cell_nice_list(sysc,inice,doreach,mindisp,nc,ic0,cand,ibest,errmsg)
    use crystalmod, only: nice_cell
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: inice
    logical, intent(in) :: doreach, mindisp
    integer, allocatable, intent(out) :: nc(:), ic0(:), ibest(:)
    type(nice_cell), allocatable, intent(out) :: cand(:)
    character(len=:), allocatable, intent(inout) :: errmsg

    integer :: n, ib
    integer :: isys

    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return
    if (sys(isys)%c%ismolecule) return

    call sys(isys)%c%cell_nice_list(inice,nc,ic0,cand,errmsg,doreach=doreach)
    if (.not.has_errmsg(errmsg)) then
       allocate(ibest(inice))
       ibest = 0
       do n = 1, inice
          if (nc(n) < 1) cycle
          call sys(isys)%c%cell_nice_select(cand(ic0(n)+1:ic0(n)+nc(n)),merge(1,0,mindisp),ib,errmsg,&
             doreach=doreach)
          if (has_errmsg(errmsg)) exit
          if (ib > 0) ibest(n) = ic0(n) + ib
       end do
    end if
    if (has_errmsg(errmsg)) then
       if (allocated(nc)) deallocate(nc)
       if (allocated(ic0)) deallocate(ic0)
       if (allocated(cand)) deallocate(cand)
       if (allocated(ibest)) deallocate(ibest)
    end if

  end subroutine cell_nice_list

  !> Fill in the number of phonon displacements and independent atoms
  !> (crystal%disp_count) of the supercell candidates in cand that do
  !> not have them yet (ndisp = -1). If the count of a candidate fails,
  !> its two numbers are set to -2, so that it is not shown or counted
  !> again, and errmsg is set.
  module subroutine cell_nice_count(sysc,cand,errmsg)
    use crystalmod, only: nice_cell
    class(sysconf), intent(inout) :: sysc
    type(nice_cell), intent(inout) :: cand(:)
    character(len=:), allocatable, intent(inout) :: errmsg

    integer :: k, isys, smat(3,3)

    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return
    if (sys(isys)%c%ismolecule) return

    do k = 1, size(cand,1)
       if (cand(k)%ndisp /= -1) cycle
       smat = transpose(cand(k)%m)
       call sys(isys)%c%disp_count(smat,cand(k)%ndisp,cand(k)%nindep,errmsg)
       if (has_errmsg(errmsg)) then
          cand(k)%ndisp = -2
          cand(k)%nindep = -2
          return
       end if
    end do

  end subroutine cell_nice_count

  !> Recalculate the crystal symmetry using the tolerance stored in
  !> sysc%symeps, then post a geometry-change event.
  module subroutine recalc_symmetry(sysc,errmsg)
    use global, only: symprec
    class(sysconf), intent(inout) :: sysc
    character(len=:), allocatable, intent(inout) :: errmsg

    integer :: isys
    real*8 :: osp

    errmsg = ""

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return
    if (sys(isys)%c%ismolecule) return

    ! recalculate the symmetry at the chosen tolerance
    osp = symprec
    symprec = sysc%symeps
    call sys(isys)%c%calcsym(.false.,errmsg)
    symprec = osp
    if (len_trim(errmsg) > 0) return

    ! the symmetry (and the non-equivalent atom list) has changed
    call sysc%post_event(lastchange_geometry,label="Recalculate symmetry")

  end subroutine recalc_symmetry

  !> Clear the crystal symmetry (revert to P1), then post a
  !> geometry-change event.
  module subroutine clear_symmetry(sysc)
    class(sysconf), intent(inout) :: sysc

    integer :: isys

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return
    if (sys(isys)%c%ismolecule) return

    ! clear the symmetry
    call sys(isys)%clearsym()

    ! the symmetry (and the non-equivalent atom list) has changed
    call sysc%post_event(lastchange_geometry,label="Clear symmetry")

  end subroutine clear_symmetry

  !> Delete the symmetry operations flagged in del and rebuild the crystal with
  !> the largest subgroup avoiding them, then post a geometry-change event.
  module subroutine reduce_symmetry(sysc,del,errmsg)
    class(sysconf), intent(inout) :: sysc
    logical, intent(in) :: del(:)
    character(len=:), allocatable, intent(inout) :: errmsg

    integer :: isys

    errmsg = ""

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return
    if (sys(isys)%c%ismolecule) return

    ! reduce the symmetry to the largest subgroup avoiding the deleted operations
    call sys(isys)%c%reduce_symmetry(del,errmsg)
    if (len_trim(errmsg) > 0) return

    ! the symmetry (and the non-equivalent atom list) has changed
    call sysc%post_event(lastchange_geometry,label="Reduce symmetry")

  end subroutine reduce_symmetry

  !> Refine the geometry to the ideal symmetry positions
  module subroutine refine_symmetry(sysc,errmsg)
    use global, only: symprec
    class(sysconf), intent(inout) :: sysc
    character(len=:), allocatable, intent(inout) :: errmsg

    integer :: isys
    real*8 :: osp

    errmsg = ""

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return

    if (sys(isys)%c%ismolecule) then
       ! molecules: symmetrize the atomic positions with the point group
       if (.not.sys(isys)%c%pg%avail) then
          call sys(isys)%c%calcmolsym(sys(isys)%c%pg,errmsg)
          if (len_trim(errmsg) > 0) then
             call sys(isys)%c%pg%clear()
             return
          end if
       end if
       call sys(isys)%c%symmetrize_molecule(errmsg)
       if (len_trim(errmsg) > 0) return
       ! recompute the point group so it is consistent with the symmetrized positions
       call sys(isys)%c%calcmolsym(sys(isys)%c%pg,errmsg)
       if (len_trim(errmsg) > 0) call sys(isys)%c%pg%clear()
       errmsg = ""
       call sysc%post_event(lastchange_geometry,label="Refine symmetry")
    else
       ! crystals: use spglib and keep original cell
       ! refine at the chosen tolerance, keeping the original cell
       ! (transform_cell posts the event)
       osp = symprec
       symprec = sysc%symeps
       call sysc%transform_cell(celltransform_standard,.true.,errmsg,keepcell=.true.)
       symprec = osp
    end if

  end subroutine refine_symmetry

  !> Re-assign atomic types so the asymmetric unit contains whole
  !> molecules, then post a geometry-change event. Only valid for a 3d
  !> molecular crystal.
  module subroutine wholemols_op(sysc,errmsg)
    class(sysconf), intent(inout) :: sysc
    character(len=:), allocatable, intent(inout) :: errmsg

    integer :: isys

    errmsg = ""

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return
    if (sys(isys)%c%ismolecule) return
    if (.not.sys(isys)%c%ismol3d) then
       errmsg = "Whole Molecules can only be applied to a molecular crystal"
       return
    end if

    ! apply wholemols
    call sys(isys)%c%wholemols(errmsg)
    if (len_trim(errmsg) > 0) return

    ! the non-equivalent atom list has changed
    call sysc%post_event(lastchange_geometry,label="Make molecules whole")

  end subroutine wholemols_op

  !> Scan the space group as a function of the symmetry
  !> tolerance. Returns, for each of a logarithmic series of
  !> tolerances (eps), the international symbol (sym) and the space
  !> group number (num). The system's symmetry is not modified.
  module subroutine spg_analysis(sysc,eps,sym,num)
    use global, only: symprec
    use spglib, only: SpglibDataset
    class(sysconf), intent(inout) :: sysc
    real*8, allocatable, intent(inout) :: eps(:)
    character(len=11), allocatable, intent(inout) :: sym(:)
    integer, allocatable, intent(inout) :: num(:)

    integer :: isys, i, n
    real*8 :: osp
    type(SpglibDataset) :: spg
    character(len=:), allocatable :: errmsg

    real*8, parameter :: spmin = 1d-10
    real*8, parameter :: factor = 10d0
    integer, parameter :: nstep = 11

    if (allocated(eps)) deallocate(eps)
    if (allocated(sym)) deallocate(sym)
    if (allocated(num)) deallocate(num)

    ! consistency checks
    isys = sysc%id
    if (.not.ok_system(isys,sys_init)) return
    if (sys(isys)%c%ismolecule) return

    ! scan the tolerance range, recording the space group at each step
    osp = symprec
    allocate(eps(nstep),sym(nstep),num(nstep))
    n = 0
    symprec = spmin / factor
    do i = 1, nstep
       symprec = symprec * factor
       call sys(isys)%c%spglib_wrap(spg,.false.,errmsg)
       if (len_trim(errmsg) == 0) then
          n = n + 1
          eps(n) = symprec
          sym(n) = spg%international_symbol
          num(n) = spg%spacegroup_number
       end if
    end do
    symprec = osp

    ! trim to the number of successful steps
    if (n == 0) then
       deallocate(eps,sym,num)
    elseif (n < nstep) then
       eps = eps(1:n)
       sym = sym(1:n)
       num = num(1:n)
    end if

  end subroutine spg_analysis

  !> The values of field id of system isys or, with expr, of that
  !> expression of the fields of the system (id is not used), at the
  !> points x (3,n; Cartesian, in the frame of the cell), and whether
  !> each point has a value: it is in the domain of the field (the
  !> field of a crystal is evaluated in the whole space), or the
  !> expression can be evaluated there. val and ok come back not
  !> allocated if the field is not there or the expression cannot be
  !> evaluated at any of the points, and then errmsg says why not for
  !> the expression (it is empty otherwise). The points are evaluated
  !> in parallel: not to be called from several threads.
  module subroutine field_values_at(isys,id,x,val,ok,errmsg,expr)
    use arithmetic, only: pretokenize, token
    use types, only: vstring
    integer, intent(in) :: isys, id
    real*8, intent(in) :: x(:,:)
    real*8, allocatable, intent(out) :: val(:)
    logical, allocatable, intent(out) :: ok(:)
    character(len=:), allocatable, intent(out) :: errmsg
    character(len=*), intent(in), optional :: expr

    integer :: j, n
    logical :: periodic
    real*8 :: t
    real*8, allocatable :: lval(:)
    logical, allocatable :: lok(:)
    character(len=:), allocatable :: lexpr
    type(vstring) :: lerrs
    type(token), allocatable :: toklist(:)
    type(system), pointer :: syptr

    errmsg = ""
    n = size(x,2)
    allocate(lval(n),lok(n))
    if (present(expr)) then
       ! the expression is read once and the list of its tokens used
       ! at every point: reading it per point would be most of the cost
       lexpr = trim(expr)
       if (len(lexpr) == 0) then
          errmsg = "Empty expression"
          return
       end if
       syptr => sys(isys)
       call pretokenize(lexpr,toklist,errmsg,c_loc(syptr))
       if (len_trim(errmsg) > 0) return
       errmsg = ""
       ! (the private error string is in a vstring: gfortran
       ! mishandles private deferred-length character variables)
       !$omp parallel do private(lerrs) schedule(dynamic)
       do j = 1, n
          lerrs%s = ""
          lval(j) = sys(isys)%eval(lexpr,lerrs%s,x(:,j),toklist)
          lok(j) = (len_trim(lerrs%s) == 0)
       end do
       !$omp end parallel do
       ! one that is well formed but cannot be evaluated (a field that
       ! is not there, an operator without its operand) fails at every
       ! point, and the first says why; one that fails at some of them
       ! has no value there
       if (n > 0 .and. .not.any(lok)) then
          t = sys(isys)%eval(lexpr,errmsg,x(:,1),toklist)
          return
       end if
    else
       if (.not.sys(isys)%goodfield(id)) return
       periodic = .not.sys(isys)%c%ismolecule
       associate(f => sys(isys)%f(id))
         !$omp parallel do schedule(dynamic)
         do j = 1, n
            lval(j) = f%grd0(x(:,j),periodic=periodic,valid=lok(j))
         end do
         !$omp end parallel do
       end associate
    end if
    call move_alloc(lval,val)
    call move_alloc(lok,ok)

  end subroutine field_values_at

  !> What the values that field_values_at gives for field id of
  !> system isys, or for an expression (isexpr; id is not used), are
  !> the values of, to tell when they are old: the data of the field
  !> (its cuid, positive); or the generation of the fields of the
  !> system, as a negative number below -1 (which callers use for
  !> none), because the fields that an expression uses are not known
  !> and any change in them makes its values old. The keys of the two
  !> kinds never match.
  module function field_values_key(isys,id,isexpr) result(key)
    integer, intent(in) :: isys, id
    logical, intent(in) :: isexpr
    integer*8 :: key

    if (isexpr) then
       key = -2_8 - sys(isys)%fieldgen
    else
       key = sys(isys)%field_cuid(id)
    end if

  end function field_values_key

  !xx! private procedures

  !> Drop the run of the system because the structure was changed
  !> under it: its positions are stale, and clearing ready makes the
  !> next md_start begin a new run.
  subroutine md_drop_stale(sysc)
    class(sysconf), intent(inout) :: sysc

    sysc%md_run = .false.
    sysc%md%ready = .false.
    sysc%md%errmsg = "Run stopped: the structure was modified"

  end subroutine md_drop_stale

  !> True if the file name has the extension of a scene file (.scene,
  !> in any case).
  function is_scene_file(file)
    use tools_io, only: lower
    character*(*), intent(in) :: file
    logical :: is_scene_file

    character(len=*), parameter :: ext = ".scene"
    integer :: n

    n = len_trim(file)
    is_scene_file = .false.
    if (n <= len(ext)) return
    is_scene_file = (lower(file(n-len(ext)+1:n)) == ext)

  end function is_scene_file

  !> Hash of the atomic numbers of the first n cell atoms of system
  !> isys, in order (0 <= hash < 2**31). Moving atoms keeps it;
  !> deleting or reordering any of the first n atoms changes it, and
  !> restoring the same list (undo) restores it. The hashes of all
  !> prefixes are cached in sysc and recomputed after each geometry
  !> change.
  function atoms_prefix_hash(isys,n) result(h)
    integer, intent(in) :: isys, n
    integer*8 :: h

    integer :: i

    integer*8, parameter :: hmod = 2147483629_8 ! prime below 2**31
    integer*8, parameter :: hmul = 1000003_8

    if (sysc(isys)%atsig_time /= sysc(isys)%timelastchange_geometry .or.&
       .not.allocated(sysc(isys)%atsig)) then
       if (allocated(sysc(isys)%atsig)) deallocate(sysc(isys)%atsig)
       allocate(sysc(isys)%atsig(0:sys(isys)%c%ncel))
       sysc(isys)%atsig(0) = 0
       do i = 1, sys(isys)%c%ncel
          sysc(isys)%atsig(i) = mod(sysc(isys)%atsig(i-1) * hmul + &
             sys(isys)%c%spc(sys(isys)%c%atcel(i)%is)%z + 1,hmod)
       end do
       sysc(isys)%atsig_time = sysc(isys)%timelastchange_geometry
    end if
    h = sysc(isys)%atsig(n)

  end function atoms_prefix_hash

  !> Identity of field ifield of system isys for the CP measurement
  !> anchors: the file it was read from (unchanged by a rename, and the
  !> same if the file is loaded again), or its name if it has none (as
  !> in field%chk_cps_file, a file starting with "<" is not a file).
  function field_key(isys,ifield) result(key)
    integer, intent(in) :: isys, ifield
    character(len=mlen) :: key

    key = sys(isys)%f(ifield)%file
    if (len_trim(key) == 0 .or. index(key,"<") == 1) key = sys(isys)%f(ifield)%name

  end function field_key

  ! Thread worker: run over all systems and initialize the ones that are not locked
  function initialization_thread_worker(arg) bind(c)
    use gui_main, only: force_quit_threads
    use interfaces_threads, only: thrd_success, mtx_unlock, mtx_trylock, memory_fence
    use tools_io, only: string, uout, quoteword
    use param, only: isformat_r_crystal, isformat_r_fchk, isformat_r_gaussian, ivformat_crystal_out,&
       ivformat_gaussian_log, ivformat_gaussian_fchk, ivformat_unknown
    type(c_ptr), value :: arg
    integer(c_int) :: initialization_thread_worker
    type(thread_info), pointer :: ti

    integer :: i
    integer(c_int) :: idum
    integer :: iff, ivformat
    logical :: again
    character(len=:), allocatable :: errmsg, str

    ! written by the main thread (kill_initialization_thread); the volatile
    ! attribute must be repeated here so the poll below is not optimized away
    volatile :: force_quit_threads

    ! recover the thread info pointer (ti%active was set by the launcher)
    call c_f_pointer(arg,ti)

    ! run over the systems until a pass finds none left to initialize,
    ! so systems added while the thread runs are picked up too
    again = .true.
    do while (again .and. .not.force_quit_threads)
       again = .false.
       ! nsys may run ahead of the array while it grows (grow_system_list
       ! stops this thread before reallocating)
       do i = 1, min(nsys,size(sysc,1))
          ! check if they want us to quit
          if (force_quit_threads) exit

          ! only uninitialized and not hidden; the status is stored after
          ! the system and its lock are set up (pairs with that fence)
          if (sysc(i)%status /= sys_loaded_not_init) cycle
          call memory_fence()
          if (sysc(i)%hidden) cycle
#ifdef _THREADS
          ! try to grab the lock for this system
          if (.not.c_associated(sysc(i)%thread_lock)) cycle
          idum = mtx_trylock(sysc(i)%thread_lock)
          if (idum /= thrd_success) cycle
#endif
          ! check again, in case another thread got here first
          if (sysc(i)%status == sys_loaded_not_init.and..not.sysc(i)%hidden) then
             again = .true.
             sysc(i)%status = sys_initializing
             ! load the seed
             call sys(i)%new_from_seed(sysc(i)%seed,errmsg,ti=ti)
             if (len_trim(errmsg) > 0) then
                write (uout,'("!! Warning !! Could not build system: ",A)') string(i)
                write (uout,'("!! Warning !! Error message: ",A)') trim(errmsg)
             end if

             ! load any fields
             if (sysc(i)%has_field) then
                ! quoted so a path with blanks survives the LOAD tokenizer;
                ! honor the read-the-virtuals preference (a no-op for
                ! formats without virtual orbitals)
                str = quoteword(sysc(i)%seed%file)
                if (always_read_virtuals) str = str // " readvirtual"
                call sys(i)%load_field_string(str,.false.,iff,errmsg,ti=ti,readchk=.true.,&
                   autointerp=.true.)
                if (len_trim(errmsg) > 0) then
                   write (uout,'("!! Warning !! Could not read field for system: ",A)') string(i)
                   write (uout,'("!! Warning !! Error message: ",A)') trim(errmsg)
                end if
             end if

             ! the fields of the scene file the system came from
             call scene_file_load_fields(i,ti)

             ! load vibration data
             if (sysc(i)%has_vib) then
                if (sysc(i)%seed%isformat == isformat_r_crystal) then
                   ivformat = ivformat_crystal_out
                elseif (sysc(i)%seed%isformat == isformat_r_gaussian) then
                   ivformat = ivformat_gaussian_log
                elseif (sysc(i)%seed%isformat == isformat_r_fchk) then
                   ivformat = ivformat_gaussian_fchk
                else
                   ivformat = ivformat_unknown
                end if
                call sys(i)%c%vib%read_file(sys(i)%c,sysc(i)%seed%file,"",ivformat,errmsg,ti=ti)
                if (len_trim(errmsg) > 0) then
                   write (uout,'("!! Warning !! Could not read vibration data for system: ",A)') string(i)
                   write (uout,'("!! Warning !! Error message: ",A)') trim(errmsg)
                end if
             end if

             ! all data is in place: the main thread builds the scene
             ! and finishes the system (finish_loaded_systems), because
             ! it draws and snapshots the scenes. The fence makes the
             ! data visible to it before the flag.
             call memory_fence()
             sysc(i)%loaded = .true.
          end if

#ifdef _THREADS
          ! unlock
          idum = mtx_unlock(sysc(i)%thread_lock)
#endif
       end do
    end do
    initialization_thread_worker = 0
    ti%active = .false.

  end function initialization_thread_worker

  !> Build a seed holding only the selected (highlighted) atoms of
  !> system sysc, and return how many there were (zero if nothing is
  !> selected). iat(1:nat) comes back with the ascending cell indices of
  !> the selection, so seed atom i is cell atom iat(i). The seed inherits
  !> the lattice of the parent system. If molecule is true it is turned
  !> into a non-periodic molecule with absolute Cartesian coordinates
  !> instead.
  subroutine seed_from_highlighted(sysc,seed,nat,iat,molecule)
    use crystalseedmod, only: crystalseed
    use types, only: realloc
    type(sysconf), intent(inout) :: sysc
    type(crystalseed), intent(inout) :: seed
    integer, intent(out) :: nat
    integer, allocatable, intent(inout) :: iat(:)
    logical, intent(in) :: molecule

    integer :: i, id
    integer, allocatable :: imap(:), lshift(:,:)

    ! list the selected cell atoms; no-op if nothing is selected
    id = sysc%id
    call sysc%highlighted_atom_list(nat,iat)
    if (nat == 0) return

    ! build a seed from the crystal, then keep only the selected atoms
    call sys(id)%c%makeseed(seed,copysym=.false.)
    call realloc(seed%x,3,nat)
    call realloc(seed%is,nat)
    call realloc(seed%atname,nat)
    ! site occupancies and mixed-site occupants, for disordered structures
    if (allocated(seed%occ)) call realloc(seed%occ,nat)
    if (allocated(seed%mix)) call realloc(seed%mix,nat)
    do i = 1, nat
       if (molecule) then
          ! absolute Cartesian (bohr) coordinates for a molecule seed
          seed%x(:,i) = sys(id)%c%atcel(iat(i))%r + sys(id)%c%molx0
       else
          ! keep a molecule selected across a cell boundary in one piece
          seed%x(:,i) = sys(id)%c%atcel(iat(i))%x + cell_unwrap_lvec(id,iat(i))
       end if
       seed%is(i) = sys(id)%c%atcel(iat(i))%is
       seed%atname(i) = sys(id)%c%at(sys(id)%c%atcel(iat(i))%idx)%name
       if (allocated(seed%occ)) &
          seed%occ(i) = sys(id)%c%at(sys(id)%c%atcel(iat(i))%idx)%occ
       if (allocated(seed%mix)) &
          seed%mix(i) = sys(id)%c%at(sys(id)%c%atcel(iat(i))%idx)%mix
    end do
    seed%nat = nat

    ! carry the bonding between the selected atoms into the seed (bonds
    ! to unselected atoms are dropped), correcting the bond lattice
    ! vectors for the same unwrap applied to the positions above
    if (allocated(sys(id)%c%nstar)) then
       allocate(imap(sys(id)%c%ncel),lshift(3,sys(id)%c%ncel))
       imap = 0
       lshift = 0
       do i = 1, nat
          imap(iat(i)) = i
          if (.not.molecule) lshift(:,iat(i)) = cell_unwrap_lvec(id,iat(i))
       end do
       call sys(id)%c%bonds_subset(imap,seed%nstar,lshift)
       seed%havebonds = .true.
    end if

    ! turn the seed into a non-periodic molecule if requested
    if (molecule) call seed_make_molecule(seed)

  end subroutine seed_from_highlighted

  !> Choose the anchor atom and the attachment direction for a copied
  !> selection. nat and iat describe the selection (iat(i) is the cell
  !> atom that became seed atom i); ianchor and iattach come back as
  !> seed indices (iattach = 0 if there is no placeholder) and xdir as
  !> a unit vector in Cartesian bohr.
  subroutine clipboard_anchor(sysc,nat,iat,ianchor,iattach,xdir)
    use param, only: maxzat
    type(sysconf), intent(in) :: sysc
    integer, intent(in) :: nat
    integer, intent(in) :: iat(:)
    integer, intent(out) :: ianchor, iattach
    real*8, intent(out) :: xdir(3)

    integer :: i, k, ia, j, id, ncel, icase, zi, zj
    integer :: lvec(3)
    integer, allocatable :: iseed(:), ishift(:,:)
    real*8 :: v(3), d, xcm(3)
    logical :: inside
    logical :: found(4)
    integer :: abest(4), tbest(4), jbest(4), lbest(3,4)
    real*8 :: dbest(4), vbest(3,4)


    ! defaults: a valid anchor and a unit direction, so a fragment with no
    ! bonding information can still be placed
    ianchor = 1
    iattach = 0
    xdir = (/1d0,0d0,0d0/)
    if (nat <= 0) return
    id = sysc%id
    if (.not.ok_system(id,sys_init)) return
    ncel = sys(id)%c%ncel

    ! map cell atom -> seed atom, which doubles as the membership test
    allocate(iseed(ncel),ishift(3,nat))
    iseed = 0
    do i = 1, nat
       if (iat(i) >= 1 .and. iat(i) <= ncel) iseed(iat(i)) = i
       ishift(:,i) = cell_unwrap_lvec(id,iat(i))
    end do

    ! scan the bonds of the selected atoms, keeping the best candidate of each
    ! case. Bonding may be unavailable (a system built without an environment),
    ! in which case every case comes up empty and the fallback below applies;
    ! copying must not rebond, as that would modify the system being copied.
    found = .false.
    dbest = huge(1d0)
    abest = 0
    tbest = 0
    jbest = 0
    lbest = 0
    if (allocated(sys(id)%c%nstar)) then
       if (size(sys(id)%c%nstar,1) >= ncel) then
          do i = 1, nat
             ia = iat(i)
             if (ia < 1 .or. ia > ncel) cycle
             zi = sys(id)%c%spc(sys(id)%c%atcel(ia)%is)%z
             ! ghost species and critical-point pseudo-atoms are never anchors
             if (zi <= 0 .or. zi > maxzat) cycle
             do k = 1, sys(id)%c%nstar(ia)%ncon
                ! a bond the user has marked as dashed is not a real bond
                if (allocated(sys(id)%c%nstar(ia)%ordcon)) then
                   if (sys(id)%c%nstar(ia)%ordcon(k) == 0) cycle
                end if
                j = sys(id)%c%nstar(ia)%idcon(k)
                if (j < 1 .or. j > ncel) cycle
                zj = sys(id)%c%spc(sys(id)%c%atcel(j)%is)%z
                if (zj <= 0 .or. zj > maxzat) cycle
                lvec = sys(id)%c%nstar(ia)%lcon(:,k)

                ! the bond vector, following the neighbour into its own image
                v = sys(id)%c%atcel(j)%r + sys(id)%c%x2c(dble(lvec)) - sys(id)%c%atcel(ia)%r
                d = norm2(v)
                if (d < eps_dzero) cycle

                ! classify this bond
                ! the neighbour is inside when it is selected and the bond does
                ! not leave the fragment's own frame; a bond that merely wraps
                ! around the cell inside one molecule is internal
                inside = .false.
                if (iseed(j) > 0) inside = all(lvec == ishift(:,iseed(j)) - ishift(:,i))
                if (.not.inside) then
                   if (zi > 1 .and. zj > 1) then
                      icase = 1
                   elseif (zi > 1) then
                      icase = 2
                   elseif (zj > 1) then
                      icase = 3
                   else
                      cycle
                   end if
                elseif (zi > 1 .and. zj == 1) then
                   ! only the non-H end is a candidate, so each internal bond
                   ! is considered once
                   icase = 4
                else
                   cycle
                end if

                ! keep the shortest, breaking ties on the cell indices and then
                ! on the lattice vector, so that the answer does not depend on
                ! the order the bonds happen to be stored in
                if (found(icase)) then
                   if (d > dbest(icase) + eps_dzero) cycle
                   if (abs(d - dbest(icase)) <= eps_dzero) then
                      if (ia > abest(icase)) cycle
                      if (ia == abest(icase)) then
                         if (j > jbest(icase)) cycle
                         if (j == jbest(icase) .and. &
                            .not.lvec_lower(lvec,lbest(:,icase))) cycle
                      end if
                   end if
                end if
                found(icase) = .true.
                dbest(icase) = d
                abest(icase) = ia
                jbest(icase) = j
                lbest(:,icase) = lvec
                vbest(:,icase) = v / d
                if (icase == 4) then
                   tbest(icase) = iseed(j)
                else
                   tbest(icase) = 0
                end if
             end do
          end do
       end if
    end if

    ! take the first case that produced a candidate
    do icase = 1, 4
       if (.not.found(icase)) cycle
       ianchor = iseed(abest(icase))
       iattach = tbest(icase)
       xdir = vbest(:,icase)
       return
    end do

    ! nothing is bonded: anchor the first atom and point away from the rest
    ianchor = 1
    iattach = 0
    if (nat > 1) then
       xcm = 0d0
       do i = 2, nat
          xcm = xcm + sys(id)%c%atcel(iat(i))%r
       end do
       xcm = xcm / real(nat-1,8)
       v = sys(id)%c%atcel(iat(1))%r - xcm
       d = norm2(v)
       if (d > eps_dzero) xdir = v / d
    end if

  contains
    !> Whether lattice vector l1 comes before l2 lexicographically. Used
    !> only to break ties between equal-length bonds to different images
    !> of the same neighbour.
    pure function lvec_lower(l1,l2)
      integer, intent(in) :: l1(3), l2(3)
      logical :: lvec_lower

      integer :: i

      lvec_lower = .false.
      do i = 1, 3
         if (l1(i) /= l2(i)) then
            lvec_lower = (l1(i) < l2(i))
            return
         end if
      end do

    end function lvec_lower

  end subroutine clipboard_anchor

  !> Lattice vector that unwraps cell atom i into the whole molecule
  !> it belongs to.
  function cell_unwrap_lvec(id,i)
    integer, intent(in) :: id, i
    integer :: cell_unwrap_lvec(3)

    integer :: imol

    cell_unwrap_lvec = 0
    if (sys(id)%c%ismolecule) return
    if (.not.allocated(sys(id)%c%idatcelmol) .or. .not.allocated(sys(id)%c%mol)) return
    imol = sys(id)%c%idatcelmol(1,i)
    if (imol < 1 .or. imol > sys(id)%c%nmol) return
    if (.not.sys(id)%c%mol(imol)%discrete) return
    cell_unwrap_lvec = sys(id)%c%mol(imol)%at(sys(id)%c%idatcelmol(2,i))%lvec

  end function cell_unwrap_lvec

  !> Turn a seed into a non-periodic molecule: drop the cell and the
  !> symmetry and use the default molecular box. The coordinates in the
  !> seed must already be absolute Cartesian (bohr).
  subroutine seed_make_molecule(seed)
    use crystalseedmod, only: crystalseed
    use global, only: rborder_def
    use types, only: neighstar, nstar_subset
    type(crystalseed), intent(inout) :: seed

    integer :: i
    integer, allocatable :: imap(:)
    type(neighstar), allocatable :: nsaux(:)

    seed%ismolecule = .true.
    seed%useabr = 0
    seed%havesym = 0
    seed%neqv = 0
    seed%ncv = 0
    seed%havex0 = .false.
    seed%molx0 = 0d0
    seed%border = rborder_def
    seed%cubic = .false.

    ! there is no lattice anymore: drop the bonds that cross to another
    ! periodic image
    if (seed%havebonds) then
       allocate(imap(seed%nat))
       do i = 1, seed%nat
          imap(i) = i
       end do
       call nstar_subset(seed%nstar,imap,nsaux,droppbc=.true.)
       call move_alloc(nsaux,seed%nstar)
    end if

  end subroutine seed_make_molecule

  !> Empirical formula of the atoms in this seed, in the form (F)n
  !> where F is the formula reduced by the greatest common divisor of
  !> the species counts and n is the number of times it is repeated.
  !> The parentheses and the count are dropped when n is one.
  function formula_label(seed)
    use crystalseedmod, only: crystalseed
    use tools_math, only: gcd
    use tools_io, only: string
    type(crystalseed), intent(in) :: seed
    character(len=:), allocatable :: formula_label

    integer :: i, k, n
    real*8, allocatable :: count(:)
    integer, allocatable :: icount(:)
    real*8 :: small

    real*8, parameter :: eps = 1d-4

    formula_label = ""
    if (seed%nat == 0 .or. seed%nspc == 0) return

    ! number of atoms of each species, weighted by the site occupancies. A
    ! mixed site contributes a fraction to each of its occupants.
    allocate(count(seed%nspc))
    count = 0d0
    do i = 1, seed%nat
       if (allocated(seed%mix)) then
          do k = 1, seed%mix(i)%nocc
             count(seed%mix(i)%is(k)) = count(seed%mix(i)%is(k)) + seed%mix(i)%occ(k)
          end do
       elseif (seed%is(i) >= 1 .and. seed%is(i) <= seed%nspc) then
          count(seed%is(i)) = count(seed%is(i)) + 1d0
       end if
    end do

    if (all(abs(count - nint(count)) < eps)) then
       ! whole-atom counts: reduce by their greatest common divisor, so that
       ! the repeat count n is the number of times the formula appears
       allocate(icount(seed%nspc))
       icount = nint(count)
       n = gcd(icount,seed%nspc)
       if (n <= 0) n = 1
       do i = 1, seed%nspc
          if (icount(i) == 0) cycle
          formula_label = formula_label // trim(seed%spc(i)%name)
          if (icount(i)/n > 1) &
             formula_label = formula_label // string(icount(i)/n)
       end do
       if (n > 1) &
          formula_label = "(" // formula_label // ")" // string(n)
    else
       ! fractional occupancies: no integer repeat count, so normalize by the
       ! smallest nonzero count and report the fractions
       small = minval(count,mask=(count > eps))
       if (small <= 0d0) small = 1d0
       do i = 1, seed%nspc
          if (count(i) < eps) cycle
          formula_label = formula_label // trim(seed%spc(i)%name) // &
             fmtcount(count(i)/small)
       end do
    end if

  end function formula_label

  !> Format an occupancy-weighted atom count for the clipboard label:
  !> dropped if it is one, an integer if it is whole, and otherwise up to
  !> three decimals with the trailing zeros removed.
  function fmtcount(x)
    use tools_io, only: string
    real*8, intent(in) :: x
    character(len=:), allocatable :: fmtcount

    integer :: i

    real*8, parameter :: eps = 1d-4

    if (abs(x - 1d0) < eps) then
       fmtcount = ""
    elseif (abs(x - nint(x)) < eps) then
       fmtcount = string(nint(x))
    else
       fmtcount = string(x,'f',decimal=3)
       do i = len(fmtcount), 1, -1
          if (fmtcount(i:i) /= "0") exit
          fmtcount = fmtcount(1:i-1)
       end do
       if (len(fmtcount) > 0) then
          if (fmtcount(len(fmtcount):len(fmtcount)) == ".") &
             fmtcount = fmtcount(1:len(fmtcount)-1)
       end if
    end if

  end function fmtcount

  !> Return cell atom icel in system isys together with its mobile
  !> hydrogen substituents (hydrogens whose only bonded neighbor is
  !> icel).  Returns nat indices in iat, allocated to hold every cell
  !> atom so the caller can append to the list.
  subroutine atom_with_hydrogens(isys,icel,nat,iat)
    use types, only: substituent
    integer, intent(in) :: isys, icel
    integer, intent(out) :: nat
    integer, allocatable, intent(inout) :: iat(:)

    integer :: j, nsub
    type(substituent), allocatable :: sub(:)

    if (allocated(iat)) deallocate(iat)
    allocate(iat(sys(isys)%c%ncel))
    nat = 1
    iat(1) = icel
    call sys(isys)%c%substituents(icel,nsub,sub)
    do j = 1, nsub
       if (sub(j)%z /= 1 .or. .not.sub(j)%terminal) cycle
       ! each neighbor once: in a crystal the same cell atom may appear
       ! as a neighbor with several lattice translations
       if (any(iat(1:nat) == sub(j)%id)) cycle
       nat = nat + 1
       iat(nat) = sub(j)%id
    end do

  end subroutine atom_with_hydrogens

  !> Cell index of the terminal hydrogen on cell atom ia whose bond
  !> direction is best aligned with the unit vector udir, or 0 if the
  !> atom has none. A terminal hydrogen is a hydrogen whose only bonded
  !> neighbor is ia.
  function best_terminal_h(isys,ia,udir)
    use types, only: substituent
    integer, intent(in) :: isys, ia
    real*8, intent(in) :: udir(3)
    integer :: best_terminal_h

    integer :: k, nsub
    real*8 :: dotp, dotmax
    type(substituent), allocatable :: sub(:)

    best_terminal_h = 0
    dotmax = -2d0 ! below any dot product of two unit vectors
    call sys(isys)%c%substituents(ia,nsub,sub)
    do k = 1, nsub
       if (sub(k)%z /= 1 .or. .not.sub(k)%terminal) cycle
       dotp = dot_product(sub(k)%u,udir)
       if (dotp > dotmax) then
          best_terminal_h = sub(k)%id
          dotmax = dotp
       end if
    end do

  end function best_terminal_h

  !> Remove the nat cell atoms in iat from this system and post the
  !> geometry change. Does nothing if that would empty the system.
  subroutine remove_atom_list(sysc,nat,iat)
    class(sysconf), intent(inout) :: sysc
    integer, intent(in) :: nat
    integer, intent(in) :: iat(nat)

    character(len=:), allocatable :: errmsg

    ! refuse to remove every atom in the system
    if (nat >= sys(sysc%id)%c%ncel) return

    call sys(sysc%id)%c%edit_atom_list(nat,iat,remove=.true.,errmsg=errmsg,&
       copybonding=.true.)
    if (has_errmsg(errmsg)) return

    ! the edit failed: do not record a geometry change over a structure
    ! that was not actually modified (it would capture a bad undo state)
    if (len_trim(errmsg) > 0) return
    call sysc%post_event(lastchange_geometry,label="Delete atoms")

  end subroutine remove_atom_list

  !> The electrons of the neutral atom of species is of system isys
  !> for column jq of the results of its atomic properties (zv): those
  !> of the calculation, or those the user gave for that species, if
  !> they were given for the species the system has now (as the
  !> atomic properties window takes them). guess = they are the
  !> atomic number for lack of anything else: nobody gave them, they
  !> are not a pseudopotential charge, and nothing says the field has
  !> all the electrons. is and jq have to be in the range of the
  !> results.
  subroutine atprop_species_electrons(isys,is,jq,zv,guess)
    integer, intent(in) :: isys, is, jq
    real*8, intent(out) :: zv
    logical, intent(out) :: guess

    associate(ap => sysc(isys)%atprop)
      zv = ap%r%zdef(is,jq)
      guess = ap%r%zdefguess(is,jq)
      if (allocated(ap%zval) .and. allocated(ap%zsrc) .and. allocated(ap%zspc) .and. is <= sys(isys)%c%nspc) then
         if (size(ap%zval) == sys(isys)%c%nspc .and. size(ap%zsrc) == size(ap%zval) .and.&
            size(ap%zspc) == size(ap%zval)) then
            if (ap%zsrc(is) /= atprop_zsrc_default .and. ap%zspc(is) == sys(isys)%c%spc(is)%z) then
               zv = ap%zval(is)
               guess = .false.
            end if
         end if
      end if
    end associate

  end subroutine atprop_species_electrons

end submodule proc
