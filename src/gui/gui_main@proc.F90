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

submodule (gui_main) proc
  use iso_c_binding
  use types, only: thread_info
  implicit none

  ! opengl & shader version
  integer, parameter :: opengl_version_major = 3
  integer, parameter :: opengl_version_minor = 3

  ! gui title
  character(len=*,kind=c_char), parameter :: gui_title = "critic2 GUI"//c_null_char

  ! whether a popup or menu was open at the end of the last frame
  logical :: popup_open_lastframe = .false.

  ! hint appended to OpenGL/driver-related fatal errors. These failures are
  ! almost always a graphics-driver or remote-session problem rather than a
  ! critic2 bug, and (with the message box on Windows) this text tells the
  ! user what to check. char(10) is a newline for the message box.
#ifdef _WIN32
  character(len=*), parameter :: gl_fail_hint = char(10)//char(10)//&
     "critic2 requires OpenGL 3.3. This usually fails when the graphics driver is "//&
     "missing or outdated, or when running over Remote Desktop or in a virtual "//&
     "machine without GPU acceleration."//char(10)//char(10)//&
     "Try the software-rendering version instead: the ""critic2 (software rendering)"" "//&
     "shortcut, or bin-mesa\critic2-gui.exe."
#else
  character(len=*), parameter :: gl_fail_hint = char(10)//char(10)//&
     "critic2 requires OpenGL 3.3. This usually fails when the graphics driver is "//&
     "missing or outdated, or when running over Remote Desktop or in a virtual "//&
     "machine without GPU acceleration. Please update your graphics drivers and try again."
#endif

  ! the dockspace ID
  integer(c_int) :: iddock = 0

  ! rebuild the default dock layout in the next frame (Windows > Reset Layout)
  logical :: reset_layout = .false.

  ! how an error reported by the glfw error callback is handled: fatal (the
  ! default, during the start-up), a warning in the output, silently
  ! ignored, or a message on the terminal (in the main loop, where a glfw
  ! error must not end the session, and a warning would go to the output
  ! console).
  integer, parameter :: glfwerr_fatal = 0
  integer, parameter :: glfwerr_warn = 1
  integer, parameter :: glfwerr_ignore = 2
  integer, parameter :: glfwerr_report = 3
  integer :: glfw_errmode = glfwerr_fatal

  ! the progress (done, total) that cancel_hook drew last in the
  ! progress bar of the running job, to draw it only when it changes
  integer :: job_progress_last(2) = -1

  !xx! private procedures
  ! subroutine render_draw_data()
  ! subroutine cancel_hook()
  ! subroutine load_dropped_files()
  ! function has_saved_settings(iw)
  ! subroutine process_arguments()
  ! subroutine process_cancel_bind()
  ! subroutine process_close_bind()
  ! subroutine show_main_menu()
  ! function initialization_thread_worker(arg)

contains

  ! Start the critic2 GUI.
  module subroutine gui_start()
    use interfaces_threads, only: deallocate_mtx, memory_fence
    use interfaces_cimgui
    use interfaces_glfw
    use interfaces_opengl3
    use interfaces_stb
    use systems, only: sys, sysc, nsys, launch_initialization_thread, system_shorten_names,&
       thread, thread_ti, nthread, are_threads_running, kill_initialization_thread,&
       init_launch_pending, finish_loaded_systems
    use shaders, only: shaders_init, shaders_end
    use shapes, only: shapes_init, shapes_end
    use icons, only: icons_init, icons_end
    use windows, only: nwin, win, wintype_tree, wintype_view, wintype_console_input,&
       wintype_console_output, wintype_about, wintype_help, iwin_tree, iwin_view,&
       iwin_console_input, iwin_console_output, iwin_about, iwin_help,&
       stack_create_window, stack_realloc_maybe, wpurp_view_main, windows_init,&
       read_output_uout, objedit_busy
    use global, only: critic_home, abort_requested
    use c_interface_module, only: f_c_string_dup, C_string_free
    use tools_io, only: string, freserve, ferror, warning
    use param, only: dirsep
    integer(c_int) :: idum, ileft, iright
    integer(c_int) :: iwinw, iwinh, monx, mony, monw, monh, iwsw, iwsh, ifbw, ifbh
    real(c_float) :: treeratio, cscx, cscy, fbratio
    type(ImFont), pointer :: fnt
    character(len=64) :: envval
    integer :: ios
    type(c_ptr) :: monitor
    type(c_funptr) :: fdum
    type(c_ptr) :: ptrc
    logical(c_bool) :: ldum, show_demo_window, show_implot_demo_window
    logical :: reinit, jobran
    character(kind=c_char,len=:), allocatable, target :: strc, file
    integer :: i, j, saveinpcon
    logical :: firstpass, shown
    character(len=:), allocatable :: errmsg
    type(GLFWimage), target :: icon

    integer, parameter :: initial_nsys = 20

#ifdef _WIN32
    ! If a bundled Mesa opengl32.dll sits next to this executable (the
    ! bin-mesa software-rendering build), force Mesa's software rasterizer.
    ! Implemented in c_utils/utils.c.
    interface
       subroutine guiForceSoftwareGLIfBundled() bind(c,name="guiForceSoftwareGLIfBundled")
       end subroutine guiForceSoftwareGLIfBundled
    end interface
#endif

    ! whether there is a console to write to (launched from a shell)
    stdout_console = (guiStdoutIsConsole() /= 0)

    ! initialize the sys arrays
    nsys = 0
    allocate(sys(initial_nsys),sysc(initial_nsys))

    ! initialize threads: each brings its own LUs, reserved so that
    ! the main thread's falloc does not take them
    if (allocated(thread)) deallocate(thread)
    allocate(thread(nthread),thread_ti(nthread))
    do i = 1, nthread
       thread_ti(i)%id = i
       thread(i) = c_null_ptr
       do j = 1, size(thread_ti(i)%lu,1)
          thread_ti(i)%lu(j) = freserve()
       end do
    end do

#ifdef _WIN32
    ! In the bin-mesa build (a bundled Mesa opengl32.dll sits next to the exe),
    ! force Mesa's software rasterizer so the GUI renders without a GPU. No-op in
    ! the native bin build (no opengl32.dll next to the exe -> the system driver
    ! is used). Must run before the OpenGL context is created.
    call guiForceSoftwareGLIfBundled()
#endif

    ! Initialize glfw
    fdum = glfwSetErrorCallback(c_funloc(error_callback))
    if (glfwInit() == 0) &
       call gui_fatal_startup('gui_start','Failed to initialize GLFW')
    ! Wayland does not give window positions, which the multi-viewports
    ! need: glfwGetWindowPos is an error there
    viewports_available = (glfw_platform_is_wayland() == 0)
    glfw_errmode = glfwerr_warn
    call glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, opengl_version_major)
    call glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, opengl_version_minor)
    call glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE)
    call glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GL_TRUE)
    glfw_errmode = glfwerr_fatal
    ! call glfwWindowHint(GLFW_SAMPLES, ms_samples) ! activate multisampling

    ! create the window hidden and reveal it only once the first properly
    ! laid-out frame has been rendered
    call glfwWindowHint(GLFW_VISIBLE, GLFW_FALSE)

    ! set up window: open at 80% of the primary monitor work area (screen
    ! minus taskbar), clamped to a minimum and to fit the work area. Fall
    ! back to a fixed size if the monitor cannot be queried.
    iwinw = 1280
    iwinh = 720
    monw = 0
    monh = 0
    monitor = glfwGetPrimaryMonitor()
    if (c_associated(monitor)) then
       call glfwGetMonitorWorkarea(monitor,monx,mony,monw,monh)
       if (monw > 0 .and. monh > 0) then
          ! 80% of the work area, at least 800x600, but never larger than
          ! the work area (fit wins, so the window stays fully on-screen)
          iwinw = min(max(nint(0.8_c_float * monw,c_int),800),monw)
          iwinh = min(max(nint(0.8_c_float * monh,c_int),600),monh)
       end if
    end if
    strc = gui_title
    rootwin = glfwCreateWindow(iwinw, iwinh, c_loc(strc), c_null_ptr, c_null_ptr)
    if (.not.c_associated(rootwin)) &
       call gui_fatal_startup('gui_start','Failed to create the GUI window.'//gl_fail_hint)
    ! center the window in the work area; not supported under Wayland (the
    ! compositor places the window), so ignore the error there
    glfw_errmode = glfwerr_ignore
    if (monw > 0 .and. monh > 0) &
       call glfwSetWindowPos(rootwin, monx + (monw-iwinw)/2, mony + (monh-iwinh)/2)
    glfw_errmode = glfwerr_fatal
    fdum = glfwSetDropCallback(rootwin,c_funloc(drop_callback))
    call glfwMakeContextCurrent(rootwin)
    call glfwSwapInterval(1) ! enable vsync

    ! HiDPI content scale. On Windows the window/framebuffer are in physical
    ! pixels, so the UI font and style sizes are multiplied by this factor to
    ! render at the correct size and stay crisp on scaled (e.g. 150%) displays.
    ! On macOS (and Wayland) the window is in logical points and ImGui already
    ! maps them to the larger framebuffer, so the part of the content scale
    ! that the framebuffer/window ratio accounts for is divided out (a Retina
    ! display gives 2/2 = 1). A scale of 1.0 leaves the baked font size and
    ! style untouched.
    uiscale = 1._c_float
    call glfwGetWindowContentScale(rootwin, cscx, cscy)
    if (cscx > 0._c_float) uiscale = cscx
    fbratio = 1._c_float
    call glfwGetWindowSize(rootwin, iwsw, iwsh)
    call glfwGetFramebufferSize(rootwin, ifbw, ifbh)
    if (iwsw > 0 .and. ifbw > iwsw) fbratio = real(ifbw,c_float) / real(iwsw,c_float)
    uiscale = uiscale / fbratio
    ! manual override, e.g. to enlarge the UI on a display GLFW reports as
    ! unscaled (or to test HiDPI): CRITIC2_UI_SCALE=1.5
    call get_environment_variable("CRITIC2_UI_SCALE",envval,status=ios)
    if (ios == 0 .and. len_trim(envval) > 0) then
       read (envval,*,iostat=ios) cscx
       if (ios == 0 .and. cscx > 0._c_float) uiscale = cscx
    end if

    ! set GUI icon
    file = trim(critic_home) // dirsep // "assets" // dirsep // "critic2_icon.png" // c_null_char
    icon%pixels = stbi_load(c_loc(file), icon%width, icon%height, idum, 4)
    if (.not.c_associated(icon%pixels)) &
       call gui_fatal_startup('gui_start','Could not find GUI assets: have you set CRITIC_HOME?')
    ! not supported under Wayland (the icon comes from the .desktop file)
    glfw_errmode = glfwerr_ignore
    call glfwSetWindowIcon(rootwin, 1, c_loc(icon))
    glfw_errmode = glfwerr_fatal
    call stbi_image_free(icon%pixels)

    ! set up ImGui context
    ptrc = igCreateContext(c_null_ptr)
    if (.not.c_associated(ptrc)) &
       call gui_fatal_startup('gui_start','Failed to create ImGui context')
    ptrc = ipCreateContext()
    if (.not.c_associated(ptrc)) &
       call gui_fatal_startup('gui_start','Failed to create ImPlot context')

    ! initialize gl3w
    idum = gl3wInit()
    if (idum /= 0) &
       call gui_fatal_startup('gui_start','Failed to initialize OpenGL (gl3w).'//gl_fail_hint)
    if (gl3wIsSupported(opengl_version_major,opengl_version_minor) == 0) &
       call gui_fatal_startup('gui_start','OpenGL version ' // &
       string(opengl_version_major) // '.' // string(opengl_version_minor) // ' not supported.'//gl_fail_hint)

    ! set glfw options
    glfw_errmode = glfwerr_warn
    call glfwSetInputMode(rootwin, GLFW_STICKY_KEYS, 1)
    glfw_errmode = glfwerr_fatal

    ! set opengl options
    call glEnable(GL_DEPTH_TEST)
    call glEnable(GL_CULL_FACE)
    call glDisable(GL_BLEND)
    call glEnable(GL_MULTISAMPLE)

    ! the backends install their multi-viewport handlers only if
    ! ViewportsEnable is set when they are initialized; the flag is set
    ! or cleared every frame from multi_viewports
    ptrc = igGetIO()
    call c_f_pointer(ptrc,io)
    if (viewports_available) &
       io%configflags = ior(io%configflags,ImGuiConfigFlags_ViewportsEnable)

    ! set up backend and renderer; the backend creates the standard mouse
    ! cursors, some of which may be missing from the cursor theme
    glfw_errmode = glfwerr_warn
    ldum = ImGui_ImplGlfw_InitForOpenGL(rootwin, .true._c_bool)
    glfw_errmode = glfwerr_fatal
    if (.not.ldum)&
       call gui_fatal_startup('gui_start','Failed to initialize ImGui (GLFW for OpenGL)')
    strc = shader_version
    ldum = ImGui_ImplOpenGL3_Init(c_loc(strc))
    if (.not.ldum)&
       call gui_fatal_startup('gui_start','Failed to initialize ImGui (OpenGL)')

    ! get the ImGUI IO interface and enable docking
    ptrc = igGetIO()
    call c_f_pointer(ptrc,io)
    ptrc = io%Fonts
    call c_f_pointer(ptrc,fonts)
    io%MouseDrawCursor = .false. ! let the system draw the cursor
    io%configflags = ior(io%configflags,ImGuiConfigFlags_DockingEnable) ! activate docking
    io%configflags = ior(io%configflags,ImGuiConfigFlags_DpiEnableScaleFonts)
    io%configflags = ior(io%configflags,ImGuiConfigFlags_NavEnableKeyboard)
    ! ImGui does not read or write the layout on its own: it is read
    ! once below (layout_load) and written only from the Windows menu
    ! (layout_save)
    io%inifilename = c_null_ptr

    ! the GUI font is rasterized at framebuffer resolution and scaled back
    ! to window units, so it stays crisp when the framebuffer is larger than
    ! the window (Retina)
    font_normal = ImFontAtlas_AddFontFromMemoryCompressedBase85TTF(io%fonts,font_dejavu_base85_ptr,&
       fontbakesize*uiscale*fbratio,c_null_ptr,c_loc(font_ranges))
    call c_f_pointer(font_normal,fnt)
    fnt%Scale = 1._c_float / fbratio
    font_large = ImFontAtlas_AddFontFromMemoryCompressedBase85TTF(io%fonts,font_dejavu_base85_ptr,&
       fontbakesize_large*uiscale,c_null_ptr,c_loc(font_ranges))

    ! bold font if using freetype
#ifdef IMGUI_ENABLE_FREETYPE
    fonts%FontBuilderFlags = ImGuiFreeTypeBuilderFlags_Bold
#endif

    ! get the ImGui context pointer and the main viewport
    ptrc = igGetCurrentContext()
    call c_f_pointer(ptrc,g)
    ptrc = igGetMainViewport()
    call c_f_pointer(ptrc,mainvwp)

    ! set the initial ImGui style
    call igStyleColorsDark(c_null_ptr)
    g%Style%FrameRounding = 3._c_float
    g%Style%Colors(ImGuiCol_TabActive+1) = g%Style%Colors(ImGuiCol_TabHovered+1)
    ! a collapsed window shows its title bar opaque, as an inactive one
    g%Style%Colors(ImGuiCol_TitleBgCollapsed+1) = g%Style%Colors(ImGuiCol_TitleBg+1)

    ! scale the style (padding, spacing, rounding, ...) to the display for
    ! HiDPI; no-op at 1.0 so non-scaled displays are unaffected
    if (abs(uiscale - 1._c_float) > 1.e-4_c_float) &
       call ImGuiStyle_ScaleAllSizes(igGetStyle(), uiscale)

    ! Parse the command line and read as many systems as possible
    call process_arguments()
    call system_shorten_names()

    ! set default UI settings, then the user's
    call set_default_ui_settings()
    call settings_load()

    ! create buffers for objects and compile and link shaders
    call shapes_init()
    call icons_init()
    call shaders_init()
    call windows_init()

    ! initialize the window stack with the toggle-able windows
    iwin_tree = stack_create_window(wintype_tree,.true.,permanent=.true.)
    iwin_view = stack_create_window(wintype_view,.true.,purpose=wpurp_view_main,permanent=.true.)
    iwin_console_input = stack_create_window(wintype_console_input,.true.,permanent=.true.)
    iwin_console_output = stack_create_window(wintype_console_output,.true.,permanent=.true.)
    iwin_about = stack_create_window(wintype_about,.false.,permanent=.true.)
    iwin_help = stack_create_window(wintype_help,.false.,permanent=.true.)

    ! the window layout saved by the user, if any
    call layout_load()


    ! start initializing the systems from the command line
    call launch_initialization_thread()

    ! main loop: from here on, an error of glfw is reported and the
    ! GUI carries on
    glfw_errmode = glfwerr_report
    show_demo_window = .false.
    show_implot_demo_window = .false.
    firstpass = .true.
    shown = .false.
    jobran = .false.
    do while (glfwWindowShouldClose(rootwin) == 0)
       ! a launch of the initialization threads requested while they were busy
       if (init_launch_pending) call launch_initialization_thread()

       ! the statuses set by the initialization threads: this frame reads
       ! the systems after them (pairs with the fence before the store)
       call memory_fence()

       ! build the scenes of the systems the threads have loaded
       call finish_loaded_systems()

       ! windows outside the main window (toggled in the preferences);
       ! before polling, because the backend converts the mouse positions
       ! of the events by it
       if (multi_viewports .and. viewports_available) then
          io%configflags = ior(io%configflags,ImGuiConfigFlags_ViewportsEnable)
       else
          io%configflags = iand(io%configflags,not(ImGuiConfigFlags_ViewportsEnable))
       end if

       ! poll events, and load the files dropped during a cancellable job
       call glfwPollEvents()
       if (ndropped > 0 .and. .not.in_cancellable_job) call load_dropped_files()

       ! an Esc pressed during a blocking job (which may not have been
       ! able to cancel it) is not a key bind event now (GLFW_STICKY_KEYS
       ! keeps it as pressed until queried)
       if (jobran) then
          if (glfw_any_window_key(GLFW_KEY_ESCAPE,0) /= 0) &
             esc_swallow = max(esc_swallow,esc_swallow_frames)
          jobran = .false.
       end if

       ! start the ImGui frame
       call ImGui_ImplOpenGL3_NewFrame()
       call ImGui_ImplGlfw_NewFrame()
       call igNewFrame()

       ! the Esc that cancelled a blocking job is not a key bind event:
       ! wait until it is released, plus a few frames for the queued
       ! input events to reach imgui
       if (esc_swallow > 0) then
          if (igIsKeyDown(ImGuiKey_Escape)) then
             esc_swallow = 2
          else
             esc_swallow = esc_swallow - 1
          end if
       end if

       ! calculate default font size
       strc = "A" // c_null_char
       call igCalcTextSize(fontsize,c_loc(strc),c_null_ptr,.false._c_bool,-1._c_float)

       ! process the global cancel and close keybindings
       call process_cancel_bind()
       call process_close_bind()

       ! show main menu
       call show_main_menu()

       ! show main dockspace
       iddock = igDockSpaceOverViewport(igGetMainViewport(),&
          ior(ImGuiDockNodeFlags_PassthruCentralNode,ImGuiDockNodeFlags_AutoHideTabBar),&
          c_null_ptr)

       ! maybe reallocate the window stack
       call stack_realloc_maybe()

       ! advance any running interactive dynamics once per system per frame
       do i = 1, nsys
          call sysc(i)%md_advance(errmsg)
          if (len_trim(errmsg) > 0) &
             call ferror('gui_start','interactive dynamics: '//trim(errmsg),warning)
       end do

       ! the objects of the systems in main views, as they are before the
       ! windows change them, for the undo history
       do i = 1, nwin
          if (.not.win(i)%isinit .or. win(i)%type /= wintype_view) cycle
          if (.not.win(i)%ismain) cycle
          if (win(i)%isys < 1 .or. win(i)%isys > nsys) cycle
          call sysc(win(i)%isys)%undo_frame_begin(objedit_busy(win(i)%isys))
       end do

       ! process the window stack
       do i = 1, nwin
          call win(i)%draw()
       end do

       ! Reap the transient representations that were not re-armed
       ! during the window draws above (the main-view scenes and the
       ! private scenes of the alternate views)
       do i = 1, nsys
          call sysc(i)%sc%reap_transient_representations()
          call sysc(i)%sck%reap_transient_representations()
       end do
       do i = 1, nwin
          if (.not.win(i)%isinit .or. win(i)%type /= wintype_view) cycle
          if (win(i)%ismain) cycle
          if (associated(win(i)%sc)) call win(i)%sc%reap_transient_representations()
          if (associated(win(i)%scother)) call win(i)%scother%reap_transient_representations()
       end do

       ! first pass: use the dock builder routines to place the
       ! windows, unless the layout file had them; then start on the
       ! tree tab and the view, as in the default layout. Also when the
       ! user resets the layout.
       ! https://github.com/ocornut/imgui/issues/2109
       if (firstpass) then
          reset_layout = .not.(has_saved_settings(iwin_tree) .or. has_saved_settings(iwin_view))
          if (.not.reset_layout) then
             call igSetWindowFocus_Str(c_loc(win(iwin_tree)%name))
             call igSetWindowFocus_Str(c_loc(win(iwin_view)%name))
          end if
       end if
       if (reset_layout) then
          reset_layout = .false.
          call igDockBuilderRemoveNodeChildNodes(iddock)
          ! initial tree width: enough for the icon/ID columns plus a
          ! typical file name (~30 chars), in font-size units so it tracks
          ! the font scale; capped so it is never a sliver or more than a
          ! third of the window
          treeratio = 0.3_c_float
          if (io%DisplaySize%x > 0._c_float) &
             treeratio = min(0.33_c_float,max(0.13_c_float,44 * fontsize%x / io%DisplaySize%x))
          ileft = igDockBuilderSplitNode(iddock, ImGuiDir_Left, treeratio, idum, iright)
          ! ibottom = igDockBuilderSplitNode(iright, ImGuiDir_Down, 0.3_c_float, idum, idum2)

          call igDockBuilderDockWindow(c_loc(win(iwin_tree)%name), ileft)
          call igDockBuilderDockWindow(c_loc(win(iwin_view)%name), iright)
          call igDockBuilderDockWindow(c_loc(win(iwin_console_input)%name), ileft)
          call igDockBuilderDockWindow(c_loc(win(iwin_console_output)%name), ileft)
          call igDockBuilderFinish(ileft)
          call igDockBuilderFinish(iright)
          call igDockBuilderFinish(iddock)
          win(iwin_console_input)%isopen = .true.
          win(iwin_console_output)%isopen = .true.
          call igSetWindowFocus_Str(c_loc(win(iwin_view)%name))
       end if

       ! show demo window
       if (show_demo_window) &
          call igShowDemoWindow(show_demo_window)

       ! show implot demo window
       if (show_implot_demo_window) &
          call ipShowDemoWindow(show_implot_demo_window)

       ! if there are commands to run from the input console, set up the modal
       if (force_run_commands > 0) then
          call win(iwin_console_input)%block_gui_ci(force_run_commands == 2)
       end if

       ! a window's blocking job: its overlay goes up in this frame
       if (pending_block_window > 0 .and. pending_block_window <= nwin) then
          if (win(pending_block_window)%isopen) then
             call win(pending_block_window)%block_draw()
          else
             pending_block_window = 0
          end if
       end if

       ! rendering
       call igRender()
       call render_draw_data()

       ! windows outside the main window: the backend renders each in its
       ! own context, then the main context is restored. Called every
       ! frame, also with ViewportsEnable off (imgui checks it).
       call igUpdatePlatformWindows()
       call igRenderPlatformWindowsDefault(c_null_ptr,c_null_ptr)
       call glfwMakeContextCurrent(rootwin)

       ! swap buffers
       call glfwSwapBuffers(rootwin)

       ! reveal the window once the layout has settled
       if (.not.shown .and. .not.firstpass) then
          call glfwShowWindow(rootwin)
          shown = .true.
       end if

       ! run commands from the input console (Esc cancels the run;
       ! with all systems, the systems after the cancelled one too)
       if (force_run_commands > 0) then
          call begin_cancellable()
          if (force_run_commands == 1) then
             call win(iwin_console_input)%run_commands_ci()
          else
             saveinpcon = win(iwin_console_input)%isys
             do i = 1, nsys
                win(iwin_console_input)%isys = i
                call win(iwin_console_input)%run_commands_ci()
                if (abort_requested) exit
             end do
             win(iwin_console_input)%isys = saveinpcon
          end if
          if (end_cancellable()) continue
          force_run_commands = 0
          jobran = .true.
       end if

       ! run the window's blocking job, now that its overlay is on the
       ! screen, with the initialization threads stopped; its output
       ! goes to the output console
       if (pending_block_window > 0) then
          i = pending_block_window
          pending_block_window = 0
          if (i <= nwin) then
             if (win(i)%isopen) then
                reinit = are_threads_running()
                if (reinit) call kill_initialization_thread()
                call win(i)%block_run()
                ldum = read_output_uout(.true.)
                if (reinit) call launch_initialization_thread()
                jobran = .true.
             end if
          end if
       end if

       ! commit the transient highlights accumulated by the windows this
       ! frame, and the changes of the objects to the undo history (those
       ! whose widget was released)
       do i = 1, nsys
          call sysc(i)%highlight_transient_commit()
          call sysc(i)%undo_frame_end(objedit_busy(i))
       end do

       ! record whether a popup or menu is open, for the cancel bind
       popup_open_lastframe = igIsPopupOpen_Str(c_null_ptr,ImGuiPopupFlags_AnyPopup)

       firstpass = .false.
    end do

    ! stop the initialization threads before their systems go away (a
    ! cancellable job ended by closing the window relaunches them)
    call kill_initialization_thread()

    ! save the user preferences (the layout is saved only from the
    ! Windows menu)
    call settings_save()

    ! cleanup windows
    do i = 1, nwin
       call win(i)%end()
    end do

    ! cleanup
    call shapes_end()
    call icons_end()
    call shaders_end()
    call ImGui_ImplOpenGL3_Shutdown()
    call ImGui_ImplGlfw_Shutdown()
    call ipDestroyContext(c_null_ptr)
    call igDestroyContext(c_null_ptr)

    ! cleanup mutexes
#ifdef _THREADS
    do i = 1, nsys
       if (c_associated(sysc(i)%thread_lock)) call deallocate_mtx(sysc(i)%thread_lock)
    end do
#endif

    ! terminate
    glfw_errmode = glfwerr_ignore
    call glfwDestroyWindow(rootwin)
    call glfwTerminate()
    glfw_errmode = glfwerr_fatal

  contains
    ! typedef void(* GLFWerrorfun) (int, const char *)
    subroutine error_callback(error,description) bind(c)
      use c_interface_module, only: c_f_string_alloc, c_strlen
      use tools_io, only: ferror, faterr, string, warning
      use iso_fortran_env, only: error_unit
      integer(c_int), value :: error
      type(c_ptr), intent(in), value :: description

      character(len=:), allocatable :: msg

      if (glfw_errmode == glfwerr_ignore) return

      call c_f_string_alloc(description,msg)
      msg = "GLFW error (" // string(error) // "): " // trim(msg)
      if (glfw_errmode == glfwerr_warn) then
         call ferror('glfw',msg,warning)
      elseif (glfw_errmode == glfwerr_report) then
         write (error_unit,'(A)') msg
         flush(error_unit)
      else
         call ferror('glfw',msg//gl_fail_hint,faterr)
      end if

    end subroutine error_callback
    ! void drop_callback(GLFWwindow* window, int count, const char* paths[])
    subroutine drop_callback(window,count,ipaths) bind(c)
      use c_interface_module, only: c_f_string_alloc
      type(c_ptr), value :: window
      integer(c_int), value :: count
      type(c_ptr), intent(in) :: ipaths(count)

      integer :: i
      character(kind=c_char,len=:), allocatable :: file
      type(dropped_file), allocatable :: aux(:)

      ! queue the files; they are loaded now, or after the cancellable
      ! job (this callback can run in the middle of it, from cancel_hook)
      if (count < 1) return
      if (.not.allocated(dropped_files)) allocate(dropped_files(max(count,4)))
      if (ndropped + count > size(dropped_files)) then
         allocate(aux(2*(ndropped+count)))
         aux(1:ndropped) = dropped_files(1:ndropped)
         call move_alloc(aux,dropped_files)
      end if
      do i = 1, count
         call c_f_string_alloc(ipaths(i),file)
         ndropped = ndropped + 1
         dropped_files(ndropped)%name = file
      end do
      if (.not.in_cancellable_job) call load_dropped_files()

    end subroutine drop_callback
  end subroutine gui_start

  !> Start a blocking job that can be cancelled with Esc: AUTO and
  !> the other calculations that check abort_requested call
  !> cancel_hook periodically. Close with end_cancellable.
  module subroutine begin_cancellable()
    use interfaces_glfw, only: glfw_any_window_key, glfwSwapInterval, GLFW_KEY_ESCAPE
    use global, only: abort_requested, abort_hook, progress_start
    use systems, only: are_threads_running, kill_initialization_thread

    integer(c_int) :: idum

    ! The initialization threads stand down during the job: the abort
    ! hook processes the window events and must never run in them, they
    ! would see the job's cancel request, and the job's progress is
    ! global. Waits for the system being initialized, if any.
    job_stopped_init = are_threads_running()
    if (job_stopped_init) call kill_initialization_thread()

    ! clear the sticky-key state of an earlier Esc (GLFW_STICKY_KEYS),
    ! and the progress of an earlier job
    ! (in every OS window: the keyboard is in the focused one)
    idum = glfw_any_window_key(GLFW_KEY_ESCAPE,1)
    abort_requested = .false.
    call progress_start(0,"")
    job_progress_last = -1
    abort_hook => cancel_hook
    in_cancellable_job = .true.

    ! no vsync while the progress is drawn: a swap would block the
    ! master thread, which also does its share of the calculation
    call glfwSwapInterval(0)

  end subroutine begin_cancellable

  !> End a blocking job started with begin_cancellable. Returns
  !> whether the job was cancelled; if it was, the Esc key binds are
  !> ignored for a while (the same Esc reaches imgui afterwards).
  module function end_cancellable() result(cancelled)
    use interfaces_glfw, only: glfwSwapInterval
    use global, only: abort_requested, abort_hook
    use systems, only: launch_initialization_thread
    logical :: cancelled

    cancelled = abort_requested
    abort_hook => null()
    abort_requested = .false.
    in_cancellable_job = .false.
    job_progress_on = .false.
    call glfwSwapInterval(1)
    if (cancelled) esc_swallow = esc_swallow_frames

    ! restart the initialization threads stopped by begin_cancellable
    if (job_stopped_init) call launch_initialization_thread()
    job_stopped_init = .false.

  end function end_cancellable

  !> The abort_hook of a cancellable job (called every ~0.1 s, in the
  !> main thread): process the window events, cancel the job if Esc
  !> is pressed or the main window is being closed, and show the
  !> progress of the job (progress_done/progress_total) in the
  !> overlay's progress bar (job_progress_rect). The OS window that
  !> holds the overlay (the main window, or its own one when a
  !> detached window covers the middle of the main window) is its
  !> last frame drawn again (its draw data are still valid: no frame
  !> is started during the job) with the bar on top. The Esc key is
  !> fixed: it does not follow the rebinding of BIND_CANCEL.
  subroutine cancel_hook()
    use iso_c_binding, only: c_associated, c_f_pointer
    use interfaces_cimgui, only: own_progress_bar_drawdata, ImGui_ImplOpenGL3_RenderDrawData,&
       igGetDrawData, igGetMainViewport, ImGuiViewport
    use interfaces_glfw, only: glfwPollEvents, glfwGetKey, glfwWindowShouldClose,&
       glfwGetFramebufferSize, glfwSwapBuffers, glfwMakeContextCurrent, glfw_any_window_key,&
       GLFW_KEY_ESCAPE
    use global, only: abort_requested, progress_done, progress_total, progress_what
    use tools_io, only: string

    integer(c_int) :: display_w, display_h
    integer :: ndone, ntot
    character(kind=c_char,len=:), allocatable, target :: text
    type(c_ptr) :: glwin, dd
    type(ImGuiViewport), pointer :: vp

    call glfwPollEvents()
    if (glfw_any_window_key(GLFW_KEY_ESCAPE,0) /= 0 .or. glfwWindowShouldClose(rootwin) /= 0) then
       !$omp atomic write
       abort_requested = .true.
    end if

    ! the progress, drawn only if it changed and the window is visible
    ! (a minimized window has no framebuffer)
    if (.not.job_progress_on) return
    !$omp atomic read
    ndone = progress_done
    ntot = progress_total
    if (ntot <= 0 .or. (ndone == job_progress_last(1) .and. ntot == job_progress_last(2))) return

    ! the OS window of the overlay and its draw data
    glwin = rootwin
    dd = igGetDrawData()
    if (c_associated(job_progress_vp)) then
       if (.not.c_associated(job_progress_vp,igGetMainViewport())) then
          call c_f_pointer(job_progress_vp,vp)
          glwin = vp%PlatformHandle
          dd = vp%DrawData
          if (.not.c_associated(glwin) .or. .not.c_associated(dd)) return
       end if
    end if
    call glfwGetFramebufferSize(glwin,display_w,display_h)
    if (display_w <= 0 .or. display_h <= 0) return
    job_progress_last = (/ndone,ntot/)
    text = string(ndone) // " / " // string(ntot) // " " // trim(progress_what) // c_null_char
    if (.not.c_associated(glwin,rootwin)) call glfwMakeContextCurrent(glwin)
    call render_draw_data(glwin,dd)
    call ImGui_ImplOpenGL3_RenderDrawData(own_progress_bar_drawdata(job_progress_rect(1),&
       job_progress_rect(2),job_progress_rect(3),job_progress_rect(4),&
       real(ndone,c_float)/real(ntot,c_float),c_loc(text),dd))
    call glfwSwapBuffers(glwin)
    if (.not.c_associated(glwin,rootwin)) call glfwMakeContextCurrent(rootwin)

  end subroutine cancel_hook

  !> Draw the draw data of the last ImGui frame (igRender) on the
  !> cleared framebuffer, without swapping: those of the main window,
  !> or dd on OS window glwin (whose GL context is current).
  subroutine render_draw_data(glwin,dd)
    use interfaces_cimgui, only: igGetDrawData, ImGui_ImplOpenGL3_RenderDrawData
    use interfaces_glfw, only: glfwGetFramebufferSize
    use interfaces_opengl3, only: glViewport, glClearColor, glClear, GL_COLOR_BUFFER_BIT
    type(c_ptr), intent(in), optional :: glwin, dd

    integer(c_int) :: display_w, display_h

    if (present(glwin)) then
       call glfwGetFramebufferSize(glwin,display_w,display_h)
    else
       call glfwGetFramebufferSize(rootwin,display_w,display_h)
    end if
    call glViewport(0,0,display_w,display_h)
    call glClearColor(ColorRootBg(1),ColorRootBg(2),ColorRootBg(3),ColorRootBg(4))
    call glClear(GL_COLOR_BUFFER_BIT)
    if (present(dd)) then
       call ImGui_ImplOpenGL3_RenderDrawData(dd)
    else
       call ImGui_ImplOpenGL3_RenderDrawData(igGetDrawData())
    end if

  end subroutine render_draw_data

  !> Load the files dropped on the window (dropped_files) as new
  !> systems.
  subroutine load_dropped_files()
    use systems, only: add_systems_from_name, launch_initialization_thread,&
       system_shorten_names
    use global, only: rborder_def
    use param, only: isformat_r_unknown

    integer :: i, n

    n = ndropped
    ndropped = 0
    do i = 1, n
       call add_systems_from_name(dropped_files(i)%name,-1,isformat_r_unknown,.false.,rborder_def,.false.)
    end do
    call launch_initialization_thread()
    call system_shorten_names()

  end subroutine load_dropped_files

  !> Report a fatal error during GUI start-up and terminate.
  module subroutine gui_fatal_startup(routine,message)
    use interfaces_glfw, only: glfwDestroyWindow, glfwTerminate
    use tools_io, only: ferror, faterr
    character*(*), intent(in) :: routine
    character*(*), intent(in) :: message

    ! do not let the GLFW error callback report anything on the way out
    glfw_errmode = glfwerr_ignore
    if (c_associated(rootwin)) call glfwDestroyWindow(rootwin)
    rootwin = c_null_ptr
    call glfwTerminate()

    call ferror(routine,message,faterr)

  end subroutine gui_fatal_startup

  !> Reset all user interface settings to their default values
  module subroutine set_default_ui_settings()
    use keybindings, only: set_default_keybindings

    call set_default_interface_settings()
    call set_default_keybindings()
    call set_default_color_settings()
    call set_default_reader_settings()

  end subroutine set_default_ui_settings

  !> Reset the interface settings (only) to their default values
  module subroutine set_default_interface_settings()
    use representations, only: iso_defaultlevel, iso_level_def

    io%FontGlobalScale = 1._c_float
    tooltip_enabled = .true.
    toolbar_labels = .true.
    multi_viewports = .true.
    tooltip_delay = 0.5_c_float
    tooltip_wrap_factor = 40._c_float
    tree_select_updates_inpcon = .true.
    tree_select_updates_view = .true.
    iso_defaultlevel = iso_level_def

  end subroutine set_default_interface_settings

  !> Reset the interface colors (only) to their default values
  module subroutine set_default_color_settings()
    use param, only: JMLcol, maxzat

    ColorTableCellBg = ColorTableCellBg_def
    ColorFieldSelected = ColorFieldSelected_def
    ColorTableHighlightRow = ColorTableHighlightRow_def
    ColorTableSelectedBorder = ColorTableSelectedBorder_def
    ColorHighlightScene = ColorHighlightScene_def
    ColorHighlightSelectScene = ColorHighlightSelectScene_def
    ColorMeasureSelect = ColorMeasureSelect_def
    ColorElement = real(JMLcol,c_float) / 255._c_float
    ! the critical points take the colors of the CLI pseudo-elements Xn, Xb, Xr, Xc
    ColorCP = real(JMLcol(:,maxzat+1:maxzat+4),c_float) / 255._c_float
    ColorGpath = (/0.85_c_float,0.45_c_float,0.10_c_float/)

  end subroutine set_default_color_settings

  !> Reset the file reader settings (only) to their default values
  module subroutine set_default_reader_settings()
    use systems, only: always_read_virtuals, always_read_virtuals_def

    always_read_virtuals = always_read_virtuals_def

  end subroutine set_default_reader_settings

  !> Show the contents of the tools menu for system isys. The caller is
  !> responsible for opening and closing the menu/popup. Child windows
  !> created by the menu items are given idparent as their parent
  !> window. ttshown is the tooltip flag. If launchgeometry is present,
  !> the geometry window is not created here; instead, launchgeometry is
  !> set to .true. and the caller is responsible for creating it.
  module subroutine show_tools_menu(isys,idparent,ttshown,launchgeometry)
    use interfaces_cimgui, only: igSeparator, igEndMenu
    use systems, only: sys, sysc, nsys, sys_init, sys_empty, sys_group, ok_system
    use windows, only: stack_create_window, wintype_geometry,&
       wintype_vibrations, wintype_dynamics, wintype_builder, wintype_extract,&
       wintype_rattle, wintype_mo, wintype_voids, wintype_kpoints, wintype_environ, wintype_cp,&
       wintype_gpaths, wintype_point, wintype_line, wintype_cube, wintype_nci, wintype_compare, win,&
       wintype_powder, wintype_stm, wintype_atprop, wintype_sigmahole, why_sys, why_noscene,&
       why_nocrys, why_nomol
    use utils, only: iw_tooltip, iw_menuitem, iw_beginmenu
    use representations, only: reptype_slice, repflavor_slice, reptype_isosurface,&
       repflavor_isosurface, reptype_kpath, repflavor_kpath
    use keybindings, only: BIND_GEOMETRY, BIND_RECALC_BONDS, BIND_BUILDER
    use types, only: field_evaluation_avail, fieldeval_category_mo
    use fieldmod, only: type_wfn
    integer, intent(in) :: isys
    integer, intent(in) :: idparent
    logical, intent(inout) :: ttshown
    logical, intent(inout), optional :: launchgeometry

    integer(c_int) :: idum
    integer :: i
    logical :: enabled, ok, okmep
    character(len=:), allocatable :: whysys, why, whymep

    type(field_evaluation_avail) :: av

    ! most of the tools need the system of the view
    enabled = ok_system(isys,sys_init)
    whysys = why_sys(isys,why_noscene)

    ! recalculate the bonds
    if (iw_menuitem("Recalculate Bonds",BIND_RECALC_BONDS,enabled=enabled)) &
       call sysc(isys)%rebond()
    call iw_tooltip("Recompute the bonds/connectivity for this system",ttshown,why=whysys)

    ! view/edit the geometry
    ok = iw_menuitem("View/Edit Geometry...",BIND_GEOMETRY,enabled=enabled)
    if (present(launchgeometry)) then
       launchgeometry = launchgeometry .or. ok
    elseif (ok) then
       idum = stack_create_window(wintype_geometry,.true.,idparent=idparent,orraise=-1)
    end if
    call iw_tooltip("View and edit the atomic positions, bonds, symmetry...",ttshown,why=whysys)

    ! builder
    if (iw_menuitem("Builder...",BIND_BUILDER,enabled=enabled)) &
       idum = stack_create_window(wintype_builder,.true.,idparent=idparent,orraise=-1)
    call iw_tooltip("Tools to modify the structure in the view",ttshown,why=whysys)

    ! extract a cluster as a new molecular system
    if (iw_menuitem("Extract Molecule(s)...",enabled=enabled)) &
       idum = stack_create_window(wintype_extract,.true.,idparent=idparent,orraise=-1)
    call iw_tooltip("Cut a finite piece of this system and load it as one&
       & or more new molecular systems",ttshown,why=whysys)

    call igSeparator()

    ! Tools -> Dynamics
    if (iw_beginmenu("Dynamics",enabled=enabled)) then
       ! vibrations
       if (iw_menuitem("Vibrations...")) &
          idum = stack_create_window(wintype_vibrations,.true.,idparent=idparent,orraise=-1)
       call iw_tooltip("Display an animation showing the atomic vibrations for this system",ttshown)

       ! interactive dynamics
       if (iw_menuitem("Dynamics...")) &
          idum = stack_create_window(wintype_dynamics,.true.,idparent=idparent,orraise=-1)
       call iw_tooltip("Run an interactive molecular-dynamics simulation: animate the system at a &
          &given temperature and drag atoms with the mouse",ttshown)

       ! generate rattled/sampled structures from this one
       if (iw_menuitem("Rattle Structure...")) &
          idum = stack_create_window(wintype_rattle,.true.,idparent=idparent,orraise=-1)
       call iw_tooltip("Generate new systems by displacing the atoms&
          & randomly or by sampling a molecular-dynamics run",ttshown)
       call igEndMenu()
    end if
    call iw_tooltip("",ttshown,why=whysys)

    ! Tools -> Structure Analysis
    if (iw_beginmenu("Structure Analysis",enabled=enabled)) then
       ! the neighbors of one atom (ENVIRON, ECON, COORD)
       if (iw_menuitem("Atomic Environments...")) &
          idum = stack_create_window(wintype_environ,.true.,idparent=idparent,orraise=-1)
       call iw_tooltip("List the neighbors of an atom, with their distances, coordination and&
          & ECoN weights",ttshown)

       ! compare the systems in the tree with each other (COMPARE):
       ! one window, which does not belong to a view
       if (iw_menuitem("Compare Structures...")) &
          idum = stack_create_window(wintype_compare,.true.,orraise=-1)
       call iw_tooltip("Compare the crystals or molecules selected in the tree with each&
          & other",ttshown)

       ! measure the empty space in the crystal
       ok = .not.sys(isys)%c%ismolecule
       if (iw_menuitem("Crystal Voids...",enabled=ok)) &
          idum = stack_create_window(wintype_voids,.true.,idparent=idparent,orraise=-1)
       call iw_tooltip("Measure the volume of the empty space (voids) in this crystal",ttshown,why=why_nocrys)

       ! dimensions of a uniform k-point grid (KPOINTS)
       if (iw_menuitem("K-Point Grid...",enabled=ok)) &
          idum = stack_create_window(wintype_kpoints,.true.,idparent=idparent,orraise=-1)
       call iw_tooltip("Calculate the dimensions of a uniform k-point grid from a length&
          & parameter",ttshown,why=why_nocrys)

       ! the path through k-points of a band structure: the k-path
       ! object of the reciprocal-space scene of the view (made if
       ! there is none), and its editor
       if (iw_menuitem("K-Path Selection...",enabled=ok)) &
          call win(idparent)%add_rep_and_edit(reptype_kpath,repflavor_kpath,reuse=.true.)
       call iw_tooltip("Choose the path through k-points for a band structure calculation,&
          & starting from the path suggested for this crystal, and write it in the format of&
          & an electronic structure code. The view switches to reciprocal space",ttshown,why=why_nocrys)
       call igEndMenu()
    end if
    call iw_tooltip("",ttshown,why=whysys)

    ! Tools -> Simulated Experiments: what an instrument would record,
    ! to compare with measurements
    if (iw_beginmenu("Simulated Experiments")) then
       ! the powder diffraction patterns of the crystals in the tree
       ! (POWDER) and those read from files: one window, which does
       ! not belong to a view. It opens with no system loaded, for
       ! the patterns from files, but not if there are systems and
       ! all of them are molecules (a system that is not loaded yet
       ! may be a crystal)
       ok = .true.
       do i = 1, nsys
          if (sysc(i)%status == sys_empty .or. sysc(i)%status == sys_group) cycle
          ok = .not.ok_system(i,sys_init)
          if (.not.ok) ok = .not.sys(i)%c%ismolecule
          if (ok) exit
       end do
       if (iw_menuitem("Powder Diffraction...",enabled=ok)) &
          idum = stack_create_window(wintype_powder,.true.,orraise=-1)
       call iw_tooltip("Plot the powder diffraction patterns of the crystals in the tree&
          & and of patterns read from files",ttshown,why="none of the systems loaded is a crystal")
       ! the scanning tunneling microscopy image of a slab (STM)
       ok = enabled
       why = whysys
       if (enabled) then
          ok = .not.sys(isys)%c%ismolecule
          why = why_nocrys
       end if
       if (iw_menuitem("STM Image...",enabled=ok)) &
          idum = stack_create_window(wintype_stm,.true.,idparent=idparent,orraise=-1)
       call iw_tooltip("Simulate the scanning tunneling microscopy image of a slab from its local&
          & density of states, at constant current or constant height",ttshown,why=why)
       call igEndMenu()
    end if

    call igSeparator()

    ! Tools -> Field Plots
    if (iw_beginmenu("Field Plots",enabled=enabled)) then
       ! properties of the fields at a point (POINT)
       if (iw_menuitem("Point Properties...")) &
          idum = stack_create_window(wintype_point,.true.,idparent=idparent,orraise=-1)
       call iw_tooltip("Calculate the value, gradient, Hessian, and other properties of&
          & the fields of this system at a point",ttshown)

       ! profiles of the fields along a line (LINE)
       if (iw_menuitem("Line Profile...")) &
          idum = stack_create_window(wintype_line,.true.,idparent=idparent,orraise=-1)
       call iw_tooltip("Plot the values of fields of this system, their derivatives, or&
          & arithmetic expressions along a line between two points",ttshown)

       ! maps of the fields on a plane (PLANE): a plane map object of
       ! the view, and its editor (as Draw > Fields > Plane Map)
       if (iw_menuitem("Plane Map...")) &
          call win(idparent)%add_rep_and_edit(reptype_slice,repflavor_slice)
       call iw_tooltip("Map the values of a field of this system, one of its derivatives,&
          & or an arithmetic expression on a plane, as colors and contour lines, as an&
          & object of the view",ttshown)

       ! isosurfaces of the fields: an isosurface object of the view,
       ! and its editor (as Draw > Fields > Isosurface)
       if (iw_menuitem("Isosurface...")) &
          call win(idparent)%add_rep_and_edit(reptype_isosurface,repflavor_isosurface)
       call iw_tooltip("Draw isosurfaces of a field of this system, one of its derivatives,&
          & or an arithmetic expression, as an object of the view",ttshown)

       ! grids of the fields written to a file (CUBE)
       if (iw_menuitem("Calculate Grid...")) &
          idum = stack_create_window(wintype_cube,.true.,idparent=idparent,orraise=-1)
       call iw_tooltip("Calculate the values of a field of this system, one of its derivatives,&
          & an arithmetic expression, or a wavefunction on a grid, and write them to a cube,&
          & XSF, or VASP file",ttshown)
       call igEndMenu()
    end if
    call iw_tooltip("",ttshown,why=whysys)

    ! Tools -> Bonding Analysis
    if (iw_beginmenu("Bonding Analysis",enabled=enabled)) then
       ! non-covalent interaction plots (NCIPLOT)
       if (iw_menuitem("NCI Plot...")) &
          idum = stack_create_window(wintype_nci,.true.,idparent=idparent,orraise=-1)
       call iw_tooltip("Make a non-covalent interactions plot (NCI plot): calculate the reduced&
          & density gradient and the signed density of a field on a grid and plot the&
          & isosurfaces of the former colored by the latter",ttshown)

       ! molecular orbitals and sigma-holes: enabled only if the
       ! reference field of the system can calculate the orbitals and
       ! the electrostatic potential (a wavefunction of a molecule
       ! with the data for the molecular integrals)
       ok = sys(isys)%goodfield(sys(isys)%iref)
       okmep = .false.
       why = "the reference field of the system is not available"
       whymep = why
       if (ok) then
          call sys(isys)%f(sys(isys)%iref)%eval_avail(av)
          ok = av%avail(fieldeval_category_mo)
          why = "the reference field of the system has no molecular orbitals"
          if (.not.sys(isys)%c%ismolecule) then
             whymep = why_nomol
          elseif (sys(isys)%c%ncel < 2) then
             whymep = "the molecule has a single atom"
          elseif (sys(isys)%f(sys(isys)%iref)%type /= type_wfn) then
             whymep = "the reference field of the system is not a molecular wavefunction"
          elseif (.not.allocated(sys(isys)%f(sys(isys)%iref)%wfn%cint)) then
             whymep = "the wavefunction that is the reference field was read without its basis set"
          else
             okmep = .true.
          end if
       end if

       ! sigma-holes of an atom (SIGMAHOLE)
       if (iw_menuitem("Sigma-Holes...",enabled=okmep)) &
          idum = stack_create_window(wintype_sigmahole,.true.,idparent=idparent,orraise=-1)
       call iw_tooltip("Find the sigma-holes of an atom in a molecule: the maxima of the&
          & electrostatic potential on an isosurface of the electron density, opposite to one of&
          & its bonds, from the wavefunction that is the reference field",ttshown,why=whymep)
       if (iw_menuitem("Molecular Orbitals...",enabled=ok)) &
          idum = stack_create_window(wintype_mo,.true.,idparent=idparent,orraise=-1)
       call iw_tooltip("Display the molecular orbitals of the reference field for this system",ttshown,why=why)
       call igEndMenu()
    end if
    call iw_tooltip("",ttshown,why=whysys)

    ! Tools -> QTAIM
    if (iw_beginmenu("QTAIM",enabled=enabled)) then
       ! critical points of a field (AUTO)
       if (iw_menuitem("Critical Points...")) &
          idum = stack_create_window(wintype_cp,.true.,idparent=idparent,orraise=-1)
       call iw_tooltip("Find the critical points of a field of this system and inspect them",ttshown)

       ! gradient paths of a field (FLUXPRINT)
       if (iw_menuitem("Trace Gradient Paths...")) &
          idum = stack_create_window(wintype_gpaths,.true.,idparent=idparent,orraise=-1)
       call iw_tooltip("Trace gradient paths of a field of this system from points or critical points&
          & and show them in the view",ttshown)
       call igEndMenu()
    end if
    call iw_tooltip("",ttshown,why=whysys)

    ! Tools -> Integration
    if (iw_beginmenu("Integration",enabled=enabled)) then
       ! properties integrated in the atomic basins (YT, BADER)
       if (iw_menuitem("Atomic Properties...")) &
          idum = stack_create_window(wintype_atprop,.true.,idparent=idparent,orraise=-1)
       call iw_tooltip("Integrate the electron population and other properties in the atomic basins&
          & of the reference field of this system",ttshown)
       call igEndMenu()
    end if
    call iw_tooltip("",ttshown,why=whysys)

  end subroutine show_tools_menu

  !xx! private procedures

  ! Whether the layout file had the settings of window iw.
  function has_saved_settings(iw)
    use interfaces_cimgui, only: igFindWindowSettings, igImHashStr
    use windows, only: win
    integer, intent(in) :: iw
    logical :: has_saved_settings

    has_saved_settings = c_associated(igFindWindowSettings(igImHashStr(c_loc(win(iw)%name),0_c_size_t,0_c_int)))

  end function has_saved_settings

  ! Process the command-line arguments. Skip the options and load the files.
  subroutine process_arguments()
    use systems, only: add_systems_from_name
    use global, only: rborder_def
    use param, only: isformat_r_unknown
    integer :: argc
    integer :: i
    character(len=1024) :: argv

    argc = command_argument_count()
    do i = 1, argc
       call getarg(i,argv)
       argv = adjustl(argv)
       if (argv(1:1) == "-") cycle ! skip options
       call add_systems_from_name(argv,-1,isformat_r_unknown,.false.,rborder_def,.false.)
    end do

  end subroutine process_arguments

  ! Process the global cancel keybinding (BIND_CANCEL)
  subroutine process_cancel_bind()
    use windows, only: win, nwin, wintype_builder, vm_is_owned,&
       view_target_window, it_none, it_edit
    use systems, only: sysc, ok_system, sys_init
    use keybindings, only: is_bind_event, BIND_CANCEL
    use tools_io, only: ferror, warning
    character(len=:), allocatable :: errmsg

    integer :: i, iv, isys

    if (.not.is_bind_event(BIND_CANCEL,norepeat=.true.)) return

    ! do nothing if a popup or menu was open last frame: the same key
    ! press was used by imgui to close it
    if (popup_open_lastframe) return

    ! choose the target view; do nothing if an unrelated window is focused
    iv = view_target_window(strict=.true.)
    if (iv == 0) return

    ! 1) stop a running dynamics/relaxation on the viewed system
    isys = win(iv)%isys
    if (ok_system(isys,sys_init)) then
       if (sysc(isys)%md_run) then
          call sysc(isys)%md_stop(errmsg)
          if (len_trim(errmsg) > 0) &
             call ferror('process_cancel_bind','could not stop the dynamics run: '//trim(errmsg),warning)
          win(iv)%forcerender = .true.
          return
       end if
    end if

    ! 2) exit a window-forced pick mode
    if (vm_is_owned(win(iv)%viewmode)) then
       call win(iv)%viewmode_exit_forced()
       return
    end if

    ! 3) in a builder of this view: revert the distance/angle/dihedral
    !    being edited (same as its Revert button) and stop the session,
    !    or else close the cell tool on display (the tools that have a
    !    panel and no view mode)
    do i = 1, nwin
       if (.not.win(i)%isinit .or. .not.win(i)%isopen) cycle
       if (win(i)%type /= wintype_builder) cycle
       if (win(i)%anchor_view() /= iv) cycle
       if (win(i)%edit_kind /= 0) then
          call win(i)%edit_revert()
          call win(i)%edit_stop()
          return
       elseif (win(i)%builder_tool > it_edit) then
          win(i)%builder_tool = it_none
          return
       end if
    end do

    ! 4) clear the measurement selection
    if (associated(win(iv)%sc)) then
       if (win(iv)%sc%nmsel > 0) then
          win(iv)%sc%nmsel = 0
          win(iv)%sc%msel = 0
          win(iv)%forcerender = .true.
          return
       end if
    end if

    ! 5) deselect all atoms in the viewed system
    if (ok_system(isys,sys_init)) then
       if (allocated(sysc(isys)%highlight_rgba)) then
          if (any(sysc(isys)%highlight_rgba >= 0._c_float)) then
             call sysc(isys)%highlight_clear(.false.)
             win(iv)%forcerender = .true.
          end if
       end if
    end if

  end subroutine process_cancel_bind

  ! Process the close-dialog keybinding (BIND_CLOSE_FOCUSED_DIALOG)
  ! when no closable window is focused: close the still-open window
  ! that was focused most recently (each window's own draw routine
  ! handles the bind when it is focused).
  subroutine process_close_bind()
    use windows, only: win, nwin, wintype_view, wintype_about, wintype_help
    use keybindings, only: is_bind_event, BIND_CLOSE_FOCUSED_DIALOG

    integer :: i, ibest
    real*8 :: tbest

    if (.not.is_bind_event(BIND_CLOSE_FOCUSED_DIALOG,norepeat=.true.)) return

    ! do nothing if a popup or menu was open last frame (popups are
    ! not tracked windows, so no window appears focused while one is up)
    if (popup_open_lastframe) return

    ! find the most recently focused open closable window; if one is
    ! focused right now, its own draw routine handles the bind
    ibest = 0
    tbest = -1d0
    do i = 1, nwin
       if (.not.win(i)%isinit .or. .not.win(i)%isopen) cycle
       ! skip permanent windows (tree, main view, consoles) except the
       ! about and help windows, which are permanent but closable
       if (win(i)%permanent .and. win(i)%type /= wintype_about .and. win(i)%type /= wintype_help) cycle
       if (win(i)%focused()) return

       ! alternate views close with this bind only when focused: closing
       ! one from the fallback would silently destroy its scene and camera
       if (win(i)%type == wintype_view) cycle
       if (win(i)%timelast_focused > tbest) then
          tbest = win(i)%timelast_focused
          ibest = i
       end if
    end do

    ! close it
    if (ibest > 0) win(ibest)%isopen = .false.

  end subroutine process_close_bind

  ! Show the main menu
  subroutine show_main_menu()
    use interfaces_cimgui
    use systems, only: sysc, nsys, sys_init, ok_system, are_threads_running, duplicate_system,&
       add_system_empty_molecule, reread_system_from_file, remove_system,&
       kill_initialization_thread, can_write_system, write_system, sysclip, paste_clipboard, clipboard_clear
    use windows, only: win, objedit_cancel_views, iwin_tree, iwin_view, iwin_console_input, wintype_display,&
       iwin_console_output, iwin_about, help_open, stack_create_window, wintype_dialog,&
       wpurp_dialog_openfiles, wpurp_dialog_openfieldfiles, wpurp_dialog_savescenefile, wpurp_dialog_saveobjfile,&
       wintype_new_struct, wintype_new_struct_library,&
       wintype_preferences, wintype_view, wpurp_view_alternate, wintype_load_field,&
       wintype_about, wintype_geometry, wintype_water_cluster, wintype_melting, wintype_exportimage,&
       wintype_saveas, wintype_save_multiple, wintype_builder, paste_clipboard_fragment,&
       view_target_window, why_sys, why_if, why_noscene, why_loadingall, why_nosystems
    use utils, only: iw_beginmenu, igIsItemHovered_delayed, iw_tooltip, iw_text, iw_calcwidth, iw_menuitem, iw_button
    use keybindings, only: BIND_QUIT, BIND_OPEN, BIND_CLOSE, BIND_REOPEN, BIND_NEW,&
       BIND_NEW_MOLECULE, BIND_GEOMETRY, BIND_SAVE, BIND_EXPORT_NOW, BIND_EDITSELECT_SELECT_ALL,&
       BIND_CANCEL, BIND_EDITSELECT_REMOVE, BIND_UNDO, BIND_REDO, BIND_REDO_ALT, BIND_COPY_SELECTION,&
       BIND_CUT_SELECTION, BIND_PASTE, BIND_MANUAL, BIND_EXPORT_IMAGE, BIND_TOGGLE_TREE,&
       BIND_TOGGLE_INPCON, BIND_TOGGLE_OUTCON, BIND_SAVE_AS, BIND_BUILDER,&
       BIND_PREFERENCES, get_bind_keyname, is_bind_event
    use interfaces_glfw, only: GLFW_TRUE, glfwSetWindowShouldClose
    use tools_io, only: string, ferror, warning
    use param, only: critic2_url

    ! enum for the dialog types that can be launched from the menu
    integer, parameter :: d_open = 1
    integer, parameter :: d_close = 2
    integer, parameter :: d_reopen = 3
    integer, parameter :: d_new = 4
    integer, parameter :: d_newlib = 5
    integer, parameter :: d_preferences = 6
    integer, parameter :: d_geometry = 7
    integer, parameter :: d_save = 8
    integer, parameter :: d_export_now = 9
    integer, parameter :: D_TOTAL = 9

    character(kind=c_char,len=:), allocatable, target :: str1, str2
    character(len=:), allocatable :: errmsg
    integer(c_int) :: idum
    logical :: launchquit, launchnewmol, launch(D_TOTAL), isysok, isysvok, ok
    logical :: nothreads
    character(len=:), allocatable :: lundo, lredo, whytree, whytreent, whyview

    ! the reasons an entry is disabled, for its tooltip
    character(len=*), parameter :: why_notree = "no system is selected in the tree"
    character(len=*), parameter :: why_noclip = "the clipboard is empty"
    integer :: isys, isysv, iv

    logical, save :: ttshown = .false. ! tooltip flag

    ! isys is the tree selected system, isysv is the view selected system
    isys = win(iwin_tree)%isys
    isysok = ok_system(isys,sys_init)
    ! actions that add, replace or sweep systems wait for the initialization
    ! threads, exactly as the equivalent entries in the tree do
    nothreads = .not.are_threads_running()
    isysv = win(iwin_view)%isys
    isysvok = ok_system(isysv,sys_init)
    whytree = why_sys(isys,why_notree)
    whytreent = why_if(isysok,why_loadingall,whytree)
    whyview = why_sys(isysv,why_noscene)

    ! keybindings
    !! menu key bindings
    launch(d_open) = is_bind_event(BIND_OPEN)
    launch(d_close) = isysok .and. is_bind_event(BIND_CLOSE)
    launch(d_reopen) = isysok .and. nothreads .and. is_bind_event(BIND_REOPEN)
    launch(d_new) = is_bind_event(BIND_NEW)
    launch(d_newlib) = .false.
    launch(d_preferences) = is_bind_event(BIND_PREFERENCES,norepeat=.true.)
    launch(d_geometry) = isysvok .and. is_bind_event(BIND_GEOMETRY)
    launch(d_save) = isysok .and. is_bind_event(BIND_SAVE)
    launch(d_export_now) = isysvok .and. is_bind_event(BIND_EXPORT_NOW)
    launchquit = is_bind_event(BIND_QUIT)
    launchnewmol = is_bind_event(BIND_NEW_MOLECULE,norepeat=.true.)

    !! undo/redo the geometry or the objects of the view-selected system
    if (isysvok .and. is_bind_event(BIND_UNDO)) then
       call sysc(isysv)%undo(errmsg)
       call objedit_cancel_views(isysv)
       call report_errmsg("undo")
    end if
    if (isysvok .and. (is_bind_event(BIND_REDO) .or. is_bind_event(BIND_REDO_ALT))) then
       call sysc(isysv)%redo(errmsg)
       call objedit_cancel_views(isysv)
       call report_errmsg("redo")
    end if

    !! copy or cut the selected atoms of the view-selected system to the clipboard.
    if (isysvok .and. .not.io%WantTextInput) then
       if (is_bind_event(BIND_COPY_SELECTION,norepeat=.true.)) &
          call sysc(isysv)%copy_highlighted()
       if (is_bind_event(BIND_CUT_SELECTION,norepeat=.true.)) then
          call sysc(isysv)%cut_highlighted(errmsg)
          call report_errmsg("cut selection")
          sysc(isysv)%sc%nextbuildlists_fixcam = .true.
       end if
    end if

    !! show/hide the permanent windows
    if (is_bind_event(BIND_TOGGLE_TREE,norepeat=.true.)) &
       win(iwin_tree)%isopen = .not.win(iwin_tree)%isopen
    if (is_bind_event(BIND_TOGGLE_INPCON,norepeat=.true.)) &
       win(iwin_console_input)%isopen = .not.win(iwin_console_input)%isopen
    if (is_bind_event(BIND_TOGGLE_OUTCON,norepeat=.true.)) &
       win(iwin_console_output)%isopen = .not.win(iwin_console_output)%isopen

    !! open the manual in the browser
    if (is_bind_event(BIND_MANUAL,norepeat=.true.)) then
       str2 = critic2_url // c_null_char
       call openLink(c_loc(str2))
    end if

    !! open the export-to-image dialog on the view the bindings act upon
    if (isysvok .and. is_bind_event(BIND_EXPORT_IMAGE,norepeat=.true.)) &
       idum = stack_create_window(wintype_exportimage,.true.,idparent=view_target_window(),&
       orraise=-1)

    !! open the save-as dialog on the view the bindings act upon
    if (isysvok .and. is_bind_event(BIND_SAVE_AS,norepeat=.true.)) &
       idum = stack_create_window(wintype_saveas,.true.,idparent=view_target_window(),&
       orraise=-1)

    !! open the builder on the view the bindings act upon
    if (isysvok .and. is_bind_event(BIND_BUILDER,norepeat=.true.)) &
       idum = stack_create_window(wintype_builder,.true.,idparent=view_target_window(),&
       orraise=-1)

    ! start the menu
    if (igBeginMainMenuBar()) then
       ! File
       if (iw_beginmenu("File")) then
          ! File -> New
          ok = iw_menuitem("New...",BIND_NEW)
          launch(d_new) = launch(d_new) .or. ok
          call iw_tooltip("Create a new structure from scratch",ttshown)

          ! File -> New from library
          launch(d_newlib) = iw_menuitem("New from Library...")
          call iw_tooltip("Create a new structure from the critic2 library",ttshown)

          ! File -> New Molecule
          ok = iw_menuitem("New Molecule",BIND_NEW_MOLECULE)
          launchnewmol = launchnewmol .or. ok
          call iw_tooltip("Create a new molecule with no atoms",ttshown)

          ! File -> Open
          ok = iw_menuitem("Open...",BIND_OPEN)
          launch(d_open) = launch(d_open) .or. ok
          call iw_tooltip("Read molecular or crystal structures from external file(s)",ttshown)

         ! File -> Duplicate
          if (iw_menuitem("Duplicate",enabled=(isysok .and. nothreads))) &
             call duplicate_system(isys)
          call iw_tooltip("Create a copy of this system",ttshown,why=whytreent)

          ! File -> Reopen from file
          ok = iw_menuitem("Restore",BIND_REOPEN,enabled=(isysok .and. nothreads))
          launch(d_reopen) = launch(d_reopen) .or. ok
          call iw_tooltip("Restore the system to the original geometry it had when it was first opened",ttshown,&
             why=whytreent)

          ! File -> Close
          ok = iw_menuitem("Close",BIND_CLOSE,enabled=isysok)
          launch(d_close) = launch(d_close) .or. ok
          call iw_tooltip("Close the current system",ttshown,why=whytree)

          ! File -> Separator
          call igSeparator()

          ! File -> Export to PNG
          ok = iw_menuitem("Export to PNG",BIND_EXPORT_NOW,enabled=isysvok)
          launch(d_export_now) = (launch(d_export_now) .or. ok) .and. isysvok
          call iw_tooltip("Export an image for the current system.&
             & Creates a PNG file with the same base name as the source file.",ttshown,why=whyview)

          ! File -> Export to Image
          if (iw_menuitem("Export to Image...",BIND_EXPORT_IMAGE,enabled=isysvok)) &
             idum = stack_create_window(wintype_exportimage,.true.,idparent=view_target_window(),&
             orraise=-1)
          call iw_tooltip("Export the current view to an image file (png)",ttshown,why=whyview)

          ! File -> Export to 3D model
          if (iw_menuitem("Export to 3D Model...",enabled=isysvok)) then
             iv = view_target_window()
             idum = stack_create_window(wintype_dialog,.true.,wpurp_dialog_saveobjfile,&
                isys=win(iv)%isys,idparent=iv,orraise=-1)
          end if
          call iw_tooltip("Export the objects of the current view to a 3D model file&
             & (Wavefront obj, with the colors in an mtl file). Text, 2D drawings,&
             & legends and bars are not exported",ttshown,why=whyview)

          ! File -> Save
          ok = iw_menuitem("Save",BIND_SAVE,enabled=isysok)
          launch(d_save) = (launch(d_save) .or. ok) .and. isysok
          call iw_tooltip("Save the current system to the file it was read from, if that is an input&
             & file; otherwise (output files, systems with no file), open the Save As window",ttshown,why=whytree)

          ! File -> Save as
          if (iw_menuitem("Save As...",BIND_SAVE_AS,enabled=isysvok)) &
             idum = stack_create_window(wintype_saveas,.true.,idparent=view_target_window(),&
             orraise=-1)
          call iw_tooltip("Write the structure of the current system to a file in a chosen format",ttshown,why=whyview)

          ! File -> Save multiple
          if (iw_menuitem("Save Multiple...",enabled=(nsys > 0 .and. nothreads))) &
             idum = stack_create_window(wintype_save_multiple,.true.,idparent=iwin_tree,orraise=-1)
          call iw_tooltip("Write the structures of several systems in the tree to files&
             & in a chosen format",ttshown,why=why_if(nsys > 0,why_loadingall,why_nosystems))

          ! File -> Save scene
          if (iw_menuitem("Save Scene...",enabled=isysvok)) &
             idum = stack_create_window(wintype_dialog,.true.,wpurp_dialog_savescenefile,isys=isysv,&
             orraise=-1)
          call iw_tooltip("Save the current system as it is shown (structure, fields, objects,&
             & Display, and camera) to a scene file; opening the scene file recreates it",ttshown,why=whyview)

          ! File -> Separator
          call igSeparator()

          ! File -> Load Field
          if (iw_menuitem("Load Field...",enabled=isysok)) &
             idum = stack_create_window(wintype_load_field,.true.,isys=isys,orraise=-1)
          call iw_tooltip("Load a scalar field for the current system",ttshown,why=whytree)

          ! File -> Load Fields from Files
          if (iw_menuitem("Load Fields from Files...",enabled=isysok)) &
             idum = stack_create_window(wintype_dialog,.true.,wpurp_dialog_openfieldfiles,isys=isys)
          call iw_tooltip("Choose one or more files and load a scalar field for the current system&
             & from each, with the default options (Load Field... has all the options)",ttshown,why=whytree)

          ! File -> Separator
          call igSeparator()

          ! File -> Demonstrations
          if (iw_beginmenu("Demonstrations")) then
             if (iw_menuitem("Water Cluster")) &
                idum = stack_create_window(wintype_water_cluster,.true.,idparent=iwin_view,orraise=-1)
             call iw_tooltip("Interactive game: relax a cluster of water molecules with the TIP4P model",ttshown)
             if (iw_menuitem("Metal Melting")) &
                idum = stack_create_window(wintype_melting,.true.,idparent=iwin_view,orraise=-1)
             call iw_tooltip("Interactive demonstration: melt and refreeze a metal slab or nanoparticle, &
                &or sinter two nanoparticles together, with an embedded-atom potential",ttshown)
             call igEndMenu()
          end if

          ! File -> Separator
          call igSeparator()

          ! File -> Quit
          ok = iw_menuitem("Quit",BIND_QUIT)
          launchquit = launchquit .or. ok
          call iw_tooltip("Quit critic2",ttshown)

          call igEndMenu()
       else
          ttshown = .false.
       end if

       ! Edit
       if (iw_beginmenu("Edit")) then
          ! what undo and redo of the view-selected system take back (they
          ! do nothing if there is none)
          lundo = ""
          lredo = ""
          if (isysvok) call sysc(isysv)%undo_labels(lundo,lredo)

          ! Edit -> Undo
          if (iw_menuitem(trim("Undo " // lundo) // "###menuundo",BIND_UNDO,enabled=(len(lundo) > 0))) then
             call sysc(isysv)%undo(errmsg)
             call objedit_cancel_views(isysv)
             call report_errmsg("undo")
          end if
          call iw_tooltip("Undo the last change to the geometry or the objects of this system",&
             ttshown,why=why_if(isysvok,"there is nothing to undo",whyview))

          ! Edit -> Redo
          if (iw_menuitem(trim("Redo " // lredo) // "###menuredo",enabled=(len(lredo) > 0),&
             shortcut_text=trim(get_bind_keyname(BIND_REDO)) // ", " // trim(get_bind_keyname(BIND_REDO_ALT)))) then
             call sysc(isysv)%redo(errmsg)
             call objedit_cancel_views(isysv)
             call report_errmsg("redo")
          end if
          call iw_tooltip("Redo the last undone change to the geometry or the objects of this &
             &system",ttshown,why=why_if(isysvok,"there is nothing to redo",whyview))

          ! Edit -> Separator
          call igSeparator()

          ! Edit -> Cut selection
          if (iw_menuitem("Cut",BIND_CUT_SELECTION,enabled=isysvok)) then
             call sysc(isysv)%cut_highlighted(errmsg)
             call report_errmsg("cut selection")
             sysc(isysv)%sc%nextbuildlists_fixcam = .true.
          end if
          call iw_tooltip("Copy the selected atoms to the clipboard and remove them from the system",ttshown,&
             why=whyview)

          ! Edit -> Copy selection
          if (iw_menuitem("Copy",BIND_COPY_SELECTION,enabled=isysvok)) &
             call sysc(isysv)%copy_highlighted()
          call iw_tooltip("Copy the selected atoms to the clipboard",ttshown,why=whyview)

          ! Edit -> Paste, only while the cursor is over a view
          if (iw_menuitem("Paste",BIND_PASTE,enabled=(sysclip%isfilled .and. isysvok))) then
             call paste_clipboard_fragment(isysv,iwin_view,(/0._c_float,0._c_float/),0,&
                atcenter=.true.)
             sysc(isysv)%sc%nextbuildlists_fixcam = .true.
          end if
          call iw_tooltip("Paste the clipboard fragment at the mouse position",ttshown,&
             why=why_if(isysvok,why_noclip,whyview))

          ! Edit -> Paste as...
          if (iw_beginmenu("Paste as...",enabled=sysclip%isfilled)) then
             if (iw_menuitem("New Molecule")) &
                call paste_clipboard(.true.)
             call iw_tooltip("Paste the clipboard as a new system, a molecule",ttshown)

             if (iw_menuitem("New Crystal",enabled=sysclip%haslattice)) &
                call paste_clipboard(.false.)
             call iw_tooltip("Paste the clipboard as a new system, a crystal",ttshown,&
                why="the atoms in the clipboard do not come from a crystal")

             call igEndMenu()
          end if
          call iw_tooltip("",ttshown,why=why_noclip)

          ! Edit -> Remove selection
          if (iw_menuitem("Remove Selection",BIND_EDITSELECT_REMOVE,enabled=isysvok)) then
             call sysc(isysv)%edit_highlighted_atoms(remove=.true.,errmsg=errmsg)
             call report_errmsg("remove selection")
             sysc(isysv)%sc%nextbuildlists_fixcam = .true.
          end if
          call iw_tooltip("Remove the selected atoms from the system",ttshown,why=whyview)

          ! Edit -> Separator
          call igSeparator()

          ! Edit -> Select All
          if (iw_menuitem("Select All",BIND_EDITSELECT_SELECT_ALL,enabled=isysvok)) &
             call sysc(isysv)%highlight_all()
          call iw_tooltip("Select all atoms in the view",ttshown,why=whyview)

          ! Edit -> Select None
          if (iw_menuitem("Select None",BIND_CANCEL,enabled=isysvok)) &
             call sysc(isysv)%highlight_clear(.false.)
          call iw_tooltip("Clear the atom selection in the view",ttshown,why=whyview)

          ! Edit -> Invert Selection
          if (iw_menuitem("Invert Selection",enabled=isysvok)) &
             call sysc(isysv)%highlight_invert()
          call iw_tooltip("Toggle the selection of every atom in the view",ttshown,why=whyview)

          ! Edit -> Separator
          call igSeparator()

          ! Edit -> New from Selection
          if (iw_menuitem("System from Selection",enabled=isysvok)) &
             call sysc(isysv)%new_system_from_highlighted()
          call iw_tooltip("Create a new system from the selected atoms",ttshown,why=whyview)

          ! Edit -> Molecule from Selection
          if (iw_menuitem("Molecule from Selection",enabled=isysvok)) &
             call sysc(isysv)%new_system_from_highlighted(forcemolecule=.true.)
          call iw_tooltip("Create a new molecule from the selected atoms",ttshown,why=whyview)

          ! Edit -> Separator
          call igSeparator()

          ! Edit -> Reset Preferences
          if (iw_menuitem("Reset Preferences")) call settings_reset()
          call iw_tooltip("Reset all preferences, including the key bindings, to their default values",ttshown)

          ! Edit -> Preferences...
          ok = iw_menuitem("Preferences...",BIND_PREFERENCES)
          launch(d_preferences) = launch(d_preferences) .or. ok
          call iw_tooltip("Change the user interface settings and key bindings",ttshown)

          call igEndMenu()
       else
          ttshown = .false.
       end if

       ! Windows
       if (iw_beginmenu("Windows")) then
          ! Windows -> Tree
          if (iw_menuitem("Tree",BIND_TOGGLE_TREE,selected=logical(win(iwin_tree)%isopen))) &
             win(iwin_tree)%isopen = .not.win(iwin_tree)%isopen
          call iw_tooltip("Toggle the display of the tree window",ttshown)

          ! Windows -> Main View
          if (iw_menuitem("Main View",selected=logical(win(iwin_view)%isopen))) &
             win(iwin_view)%isopen = .not.win(iwin_view)%isopen
          call iw_tooltip("Toggle the display of the main view window",ttshown)

          ! Windows -> Input Console
          if (iw_menuitem("Input Console",BIND_TOGGLE_INPCON,selected=logical(win(iwin_console_input)%isopen))) &
             win(iwin_console_input)%isopen = .not.win(iwin_console_input)%isopen
          call iw_tooltip("Toggle the display of the input console window",ttshown)

          ! Windows -> Output Console
          if (iw_menuitem("Output Console",BIND_TOGGLE_OUTCON,selected=logical(win(iwin_console_output)%isopen))) &
             win(iwin_console_output)%isopen = .not.win(iwin_console_output)%isopen
          call iw_tooltip("Toggle the display of the output console window",ttshown)

          ! Windows -> Separator
          call igSeparator()

          ! Windows -> Display selection of the main view
          if (iw_menuitem("Display Settings",enabled=logical(win(iwin_view)%isopen))) &
             idum = stack_create_window(wintype_display,.true.,idparent=iwin_view,orraise=-1)
          call iw_tooltip("Select the part of the system displayed in the main view",ttshown,&
             why="the main view is closed")

          ! Windows -> Alternate view
          if (iw_menuitem("New View Window")) &
             idum = stack_create_window(wintype_view,.true.,purpose=wpurp_view_alternate)
          call iw_tooltip("Open a new view window in addition to the main view",ttshown)

          ! Windows -> Separator
          call igSeparator()

          ! Windows -> Save layout
          if (iw_menuitem("Save Layout",enabled=persist_settings)) call layout_save()
          call iw_tooltip("Save the position of the windows and which of them are open, &
             &to be used every time the program starts",ttshown,&
             why="saving the layout was disabled with -d")

          ! Windows -> Reset layout
          if (iw_menuitem("Reset Layout")) then
             win(layout_windows())%isopen = .true.
             reset_layout = .true.
          end if
          call iw_tooltip("Dock the tree, view, and console windows in their default positions",ttshown)

          call igEndMenu()
       else
          ttshown = .false.
       end if

       ! Tools menu
       if (iw_beginmenu("Tools")) then
          call show_tools_menu(isysv,iwin_view,ttshown,launchgeometry=launch(d_geometry))
          call igEndMenu()
       else
          ttshown = .false.
       end if

       ! Help
       if (iw_beginmenu("Help")) then
          ! Help -> Help Topics
          if (iw_menuitem("Help Topics...")) call help_open("index")
          call iw_tooltip("Open the help window: a topic for each tool window of the GUI, with the "//&
             "link to the manual and the references to cite",ttshown)

          ! Help -> Critic2 Manual
          if (iw_menuitem("Critic2 Manual...",BIND_MANUAL)) then
             str2 = critic2_url // c_null_char
             call openLink(c_loc(str2))
          end if
          call iw_tooltip("Visit the critic2 website for more information about the program",ttshown)

          ! Help -> About
          if (iw_menuitem("About...")) then
             if (win(iwin_about)%isopen) then
                call igSetWindowFocus_Str(c_loc(win(iwin_about)%name))
             else
                call win(iwin_about)%init(wintype_about,.true.,iwin_about)
             end if
          end if
          call igEndMenu()
       else
          ttshown = .false.
       end if

       ! right-aligned status: the clipboard contents, and the frame rate in
       ! debug builds only
       str1 = ""
       if (sysclip%isfilled) &
          str1 = "Clipboard: " // sysclip%label
#ifdef DEBUG
       str2 = string(1000._c_float / io%Framerate,'f',decimal=3) // " ms/frame (" // &
          string(io%Framerate,'f',decimal=1) // " FPS)"
       call igSetCursorPosX(iw_calcwidth(len(str2) + len(str1) + 2,0,from_end=.true.))
       call iw_text(str2,alignframe=.true.)
       if (len(str1) > 0) then
          if (iw_button(str1,sameline=.true.)) call clipboard_clear()
          call iw_tooltip("Contents of the clipboard. Click to empty",ttshown)
       end if
#else
       if (len(str1) > 0) then
          call igSetCursorPosX(iw_calcwidth(len(str1),0,from_end=.true.))
          if (iw_button(str1)) call clipboard_clear()
          call iw_tooltip("Contents of the clipboard. Click to empty",ttshown)
       end if
#endif
    end if
    call igEndMainMenuBar()

    ! process launches
    if (launch(d_new)) &
       idum = stack_create_window(wintype_new_struct,.true.,orraise=-1)
    if (launchnewmol) &
       call add_system_empty_molecule()
    if (launch(d_newlib)) &
       idum = stack_create_window(wintype_new_struct_library,.true.,orraise=-1)
    if (launch(d_preferences)) &
       idum = stack_create_window(wintype_preferences,.true.,orraise=-1)
    if (launch(d_open)) &
       idum = stack_create_window(wintype_dialog,.true.,wpurp_dialog_openfiles,orraise=-1)
    if (isysok) then
       if (launch(d_reopen)) &
          call reread_system_from_file(isys)
       if (launch(d_close)) &
          call remove_system(isys)
       if (launch(d_save)) then
          ! save to the original file; if there is none (a system generated
          ! in memory) or it cannot be written back (an output file), do
          ! Save As instead
          if (can_write_system(isys)) then
             call write_system(isys)
          else
             idum = stack_create_window(wintype_saveas,.true.,idparent=view_target_window(),&
                orraise=-1)
          end if
       end if
       if (launch(d_export_now)) &
          call win(iwin_view)%export_to_png_simple()
    end if

    if (launch(d_geometry).and.isysvok) then
       idum = stack_create_window(wintype_geometry,.true.,idparent=iwin_view,orraise=-1)
    end if
    if (launchquit) then
       if (are_threads_running()) &
          call kill_initialization_thread()
       call glfwSetWindowShouldClose(rootwin, GLFW_TRUE)
    end if

  contains
    !> Report a failed menu or keybinding action in the output console and
    !> clear the message. These actions have no window of their own to show
    !> an error in, so the console is their sink.
    subroutine report_errmsg(what)
      character*(*), intent(in) :: what

      if (.not.allocated(errmsg)) return
      if (len_trim(errmsg) > 0) &
         call ferror('show_main_menu',trim(what) // ": " // trim(errmsg),warning)
      errmsg = ""

    end subroutine report_errmsg

  end subroutine show_main_menu

end submodule proc
