## libcint: molecular integrals over Gaussian functions.
## https://github.com/sunqm/libcint (Apache License 2.0, see LICENSE)
##
## This is a subset of libcint 6.2.1 with the files unmodified: the sources
## needed for the one-electron (overlap, kinetic, nuclear attraction, 1/r) and
## two-electron repulsion integrals that critic2 calls through the Fortran
## interface, plus their headers. In the libcint distribution they are in
## src/, src/autocode/ (intor1.c) and include/ (cint.h.in). To update, copy
## the same files from the new version and set cint_VERSION below.
set(cint_VERSION "6.2.1")

set(SOURCES c2f.c cart2sph.c cint1e.c cint2e.c cint_bas.c eigh.c fblas.c
  find_roots.c fmt.c g1e.c g1e_grids.c g2c2e.c g2e.c g3c1e.c g3c2e.c
  intor1.c misc.c optimizer.c rys_roots.c rys_wheeler.c
  )

## The roots of the Rys polynomials are calculated in quadruple precision if
## libquadmath is available and in long double otherwise.
include(CheckCSourceCompiles)
include(CMakePushCheckState)
cmake_push_check_state(RESET)
set(CMAKE_REQUIRED_LIBRARIES quadmath)
check_c_source_compiles("
#include <quadmath.h>
int main() {
fabsq(1);
}
" CINT_HAVE_QUADMATH)
cmake_pop_check_state()

## variables for the #cmakedefine lines of the two headers (expl and sqrtl
## are C99); those not set here (64-bit integer interface, range-separated
## Coulomb integrals) stay off
set(HAVE_EXPL ON)
set(HAVE_SQRTL ON)
set(HAVE_QUADMATH_H ${CINT_HAVE_QUADMATH})
configure_file(cint_config.h.in "${CMAKE_CURRENT_BINARY_DIR}/cint_config.h")
configure_file(cint.h.in "${CMAKE_CURRENT_BINARY_DIR}/cint.h")

add_library(cint OBJECT ${SOURCES})
target_include_directories(cint PRIVATE "${CMAKE_CURRENT_BINARY_DIR}")
if (CINT_HAVE_QUADMATH)
  target_link_libraries(cint PUBLIC quadmath)
endif()

## the Fortran entry points (cint1e_ovlp_sph_, cint2e_sph_, ...) critic2 calls
target_compile_definitions(cint PRIVATE WITH_FORTRAN WITH_CINT2_INTERFACE)

## libcint declares old-style function pointers (int (*f)()), which gcc >= 15
## rejects under its default -std=gnu23
set_target_properties(cint PROPERTIES C_STANDARD 99 C_EXTENSIONS ON)

## third-party code: no warnings
if (CMAKE_C_COMPILER_ID MATCHES "GNU|Clang|Intel")
  target_compile_options(cint PRIVATE -w)
endif()

## keep this vendored code optimized even in Debug builds
c2_optimize_vendored(cint C)
