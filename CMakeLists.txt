cmake_minimum_required(VERSION 3.16)
project(millrace LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

option(MILLRACE_WERROR "Treat warnings as errors" OFF)
option(MILLRACE_SANITIZE "Build with AddressSanitizer and UBSan" OFF)

add_library(millrace STATIC
  src/solid.cpp
  src/pressure.cpp
  src/sim.cpp
  src/gridsolver.cpp
  src/image.cpp
  src/scenes.cpp)
target_include_directories(millrace PUBLIC include)
# No fused multiply-add: results must not depend on the target's FMA support.
target_compile_options(millrace PUBLIC -ffp-contract=off -Wall -Wextra)
if(MILLRACE_WERROR)
  target_compile_options(millrace PUBLIC -Werror)
  if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    # GCC derives these four from its optimiser and reports false positives
    # inside libstdc++ containers; keep them visible but do not fail on them.
    target_compile_options(millrace PUBLIC -Wno-error=array-bounds -Wno-error=stringop-overflow
      -Wno-error=maybe-uninitialized -Wno-error=restrict)
  endif()
endif()
if(MILLRACE_SANITIZE)
  target_compile_options(millrace PUBLIC -fsanitize=address,undefined,float-cast-overflow -fno-sanitize-recover=all -fno-omit-frame-pointer)
  target_link_options(millrace PUBLIC -fsanitize=address,undefined,float-cast-overflow)
endif()

add_executable(millrace_cli src/main.cpp)
set_target_properties(millrace_cli PROPERTIES OUTPUT_NAME millrace)
target_link_libraries(millrace_cli PRIVATE millrace)

add_executable(millrace_bench bench/bench.cpp)
target_link_libraries(millrace_bench PRIVATE millrace)

enable_testing()
add_executable(millrace_tests
  tests/main.cpp
  tests/test_image.cpp
  tests/test_transfer.cpp
  tests/test_pressure.cpp
  tests/test_hydrostatic.cpp
  tests/test_angular.cpp
  tests/test_taylor_green.cpp
  tests/test_dam_break.cpp
  tests/test_determinism.cpp
  tests/test_robust.cpp)
target_link_libraries(millrace_tests PRIVATE millrace)
foreach(group image transfer pressure hydrostatic angular taylor_green dam_break determinism robust)
  add_test(NAME ${group} COMMAND millrace_tests ${group})
endforeach()
