set(SOURCES
  cimgui/cimgui.cpp cimgui/cimguiwrapper.cpp

  imgui/imgui_impl_glfw.cpp imgui/imgui_impl_opengl3.cpp
  imgui/imgui.cpp imgui/imgui_demo.cpp imgui/imgui_draw.cpp
  imgui/imgui_tables.cpp imgui/imgui_widgets.cpp
  imgui/glfwwrapper.cpp

  implot/implot.cpp implot/implot_demo.cpp implot/implot_items.cpp implot/cimplot.cpp
  implot/implotwrapper.cpp

  tinycthread/tinycthread.c tinycthread/tinycwrapper.c

  stb/stb.c

  filedialog/ImGuiFileDialog.cpp filedialog/filedialogwrapper.cpp

  interfaces_cimgui.f90 interfaces_glfw.f90
  interfaces_opengl3.f90 interfaces_threads.f90 interfaces_stb.f90

  c_utils/utils.c

  imgui_own_widgets/imgui_own_widgets.cpp

  opengl/openglwrapper.c opengl/gl3w.c

  systems.f90 systems@proc.F90 systems@scenefile.f90 systems@atprop.f90 systems@sighole.f90
  gui_main.f90 gui_main@proc.F90 gui_main@settings.F90
  keybindings.f90 keybindings@proc.f90 commands.f90 commands@proc.f90
  windows.f90 windows@proc.f90 windows@tree.f90 windows@view.f90 windows@dialog.f90
  windows@ci.f90 windows@co.f90 windows@new_struct.f90 windows@new_struct_library.f90
  windows@geometry.f90 windows@treeplot.f90 windows@scfplot.f90
  windows@load_field.f90 windows@preferences.f90 windows@exportimage.f90 windows@saveas.f90
  windows@save_multiple.f90
  windows@extract.f90
  windows@rattle.f90 windows@voids.f90 windows@kpoints.f90 windows@sigmahole.f90 windows@compare.f90 windows@powder.f90 windows@environ.f90 windows@cp.f90 windows@gpaths.f90 windows@point.f90 windows@line.f90 windows@editrep_plane.f90 windows@cube.f90 windows@stm.f90 windows@atprop.f90 windows@nci.f90 windows@display.f90
  windows@vibrations.f90 windows@mo.f90 windows@dynamics.f90 windows@editrep.f90 windows@view_objedit.f90 windows@about.f90 windows@help.f90
  windows@builder.f90 windows@water_cluster.f90 windows@melting.f90
  utils.f90 utils@proc.f90 utils@math.f90
  templates.f90 templates@proc.f90
  shapes.f90 shapes@proc.f90
  icons.f90 icons@proc.f90
  shaders.f90 shaders@proc.f90
  scenes.f90 scenes@proc.f90 scenes@obj.f90
  representations.f90 representations@proc.f90 representations@planar.f90
  representations@iso.f90 representations@styles.f90 representations@json.f90 representations@plane.f90
  display.f90 display@proc.f90 jsonxfer.f90 jsonxfer@proc.f90
  )

## freetype
if (FREETYPE_FOUND)
  set(SOURCES ${SOURCES} imgui/imgui_freetype.cpp)
endif()

add_library(fgui OBJECT ${SOURCES})

## shared definitions and include directories (HAVE_*, _WIN32, ...)
target_link_libraries(fgui PRIVATE critic2_defs)

## ImGuiFileDialog includes its bundled dirent shim as "filedialog/dirent.h"
## on Windows, which requires this directory on the include path
target_include_directories(fgui PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")

## GLFW, OpenGL, and the dynamic linking library; PUBLIC so they
## propagate to the targets that link fgui
target_link_libraries(fgui PUBLIC ${GLFW3_LIBRARY} OpenGL::GL ${CMAKE_DL_LIBS})
if (GLFW3_INCLUDE_DIR)
  target_include_directories(fgui PRIVATE "${GLFW3_INCLUDE_DIR}")
endif()

## X11: see the GLFW_X11_FOUND check in the top-level CMakeLists.txt
if (GLFW_X11_FOUND)
  target_compile_definitions(fgui PRIVATE CRITIC2_GLFW_X11)
  target_include_directories(fgui PRIVATE "${X11_INCLUDE_DIR}")
  target_link_libraries(fgui PUBLIC "${X11_LIBRARIES}")
endif()

## On macOS, gl3w.c loads GL entry points through the CoreFoundation bundle
## API (CFBundleGetFunctionPointerForName, ...), so CoreFoundation must be
## linked explicitly; the OpenGL framework does not pull it in.
if (APPLE)
  target_link_libraries(fgui PUBLIC "-framework CoreFoundation")
endif()

## threads (tinycthread)
if (USE_GUI_THREADS)
  target_compile_definitions(fgui PRIVATE _THREADS)
  target_link_libraries(fgui PUBLIC Threads::Threads)
  ## On Windows/MinGW, force tinycthread's POSIX (winpthreads) backend instead
  ## of raw Win32 CreateThread, so its worker threads are real pthreads that
  ## match libgfortran's winpthreads thread model. libwinpthread is already a
  ## runtime dependency. The macros must reach every translation unit that
  ## includes tinycthread.h, so they are set on the whole target.
  if (WIN32)
    target_compile_definitions(fgui PRIVATE _TTHREAD_POSIX_ _TTHREAD_PLATFORM_DEFINED_)
  endif()
endif()

## freetype
if (FREETYPE_FOUND)
  target_compile_definitions(fgui PRIVATE IMGUI_ENABLE_FREETYPE)
  set_property(SOURCE cimgui/cimgui.cpp APPEND PROPERTY COMPILE_DEFINITIONS CIMGUI_FREETYPE)
  target_link_libraries(fgui PUBLIC ${FREETYPE_LIBRARIES})
  if (FREETYPE_INCLUDE_DIRS)
    target_include_directories(fgui PRIVATE "${FREETYPE_INCLUDE_DIRS}")
  endif()
endif()
