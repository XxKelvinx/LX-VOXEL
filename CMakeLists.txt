cmake_minimum_required(VERSION 3.16)
project(LX_VOXEL VERSION 0.65.3 LANGUAGES C CXX)

# Release is the normal, reproducible configuration for a fresh checkout.
if(NOT CMAKE_CONFIGURATION_TYPES AND NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build configuration" FORCE)
endif()

option(LXVOXEL_NATIVE "Optimize for the build machine ISA" OFF)
option(LXVOXEL_BUILD_TESTS "Build supported platform integration tests" OFF)
option(LXVOXEL_BUILD_SHARED "Build reusable LX-VOXEL decoder library" ON)
option(LXVOXEL_SINGLE_THREAD "Build encoder for one-thread execution (no worker threads)" ON)
option(LXVOXEL_LIBJXL "Encoder, mux and player: covers to and from JPEG XL with libjxl (downloaded unless found)" ON)
option(LXVOXEL_LIBJXL_SHARED "libjxl as shared libraries next to the tools (one copy instead of one in every tool)" OFF)
option(LXVOXEL_LIBJXL_SMALL "libjxl for the baseline instruction set only (much smaller, covers convert a little slower)" OFF)
option(LXVOXEL_STATIC_RUNTIME "MinGW: the C++ runtime inside every program (no DLLs besides Windows); OFF: the runtime DLLs, copied next to the tools once" ON)
option(LXVOXEL_STRIP "GCC/Clang Release builds: leave the symbol tables out of the programs and libraries" ON)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(MSVC)
  # windows.h must not define min and max (std::min / std::max); utf-8 sources; one C runtime for libjxl and the tools
  add_compile_definitions(NOMINMAX _CRT_SECURE_NO_WARNINGS)
  add_compile_options(/utf-8)
endif()

# MinGW: runtime linked into every program, or (LXVOXEL_STATIC_RUNTIME=OFF) its DLLs once next to the tools
set(LXVOXEL_MINGW_STATIC "")
if(WIN32 AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  if(LXVOXEL_STATIC_RUNTIME)
    set(LXVOXEL_MINGW_STATIC -static -static-libgcc -static-libstdc++)
  else()
    get_filename_component(_lxvoxel_gcc_bin "${CMAKE_CXX_COMPILER}" DIRECTORY)
    find_program(LXVOXEL_STRIP_TOOL NAMES strip HINTS "${_lxvoxel_gcc_bin}")
    foreach(dll libstdc++-6.dll libgcc_s_seh-1.dll libwinpthread-1.dll)
      find_file(_lxvoxel_rt_${dll} ${dll} HINTS "${_lxvoxel_gcc_bin}" NO_DEFAULT_PATH)
      if(NOT _lxvoxel_rt_${dll})
        message(FATAL_ERROR "LXVOXEL_STATIC_RUNTIME=OFF: ${dll} not found next to the compiler")
      endif()
      if(LXVOXEL_STRIP AND LXVOXEL_STRIP_TOOL)
        execute_process(COMMAND "${LXVOXEL_STRIP_TOOL}" -o "${CMAKE_CURRENT_BINARY_DIR}/${dll}" "${_lxvoxel_rt_${dll}}")
      else()
        file(COPY "${_lxvoxel_rt_${dll}}" DESTINATION "${CMAKE_CURRENT_BINARY_DIR}")
      endif()
      install(FILES "${CMAKE_CURRENT_BINARY_DIR}/${dll}" DESTINATION bin)
    endforeach()
  endif()
endif()

# Release programs carry no symbol tables (about 2 MB of every MinGW program); the code is the same
if(LXVOXEL_STRIP AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang" AND NOT MSVC AND NOT APPLE)
  add_link_options($<$<CONFIG:Release>:-s>)
endif()

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
include(CompilerOptions)
find_package(Threads REQUIRED)

add_library(lxvoxel_internal INTERFACE)
target_include_directories(lxvoxel_internal INTERFACE
  "${CMAKE_CURRENT_SOURCE_DIR}/src"
  "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(lxvoxel_internal INTERFACE Threads::Threads)
# MinGW: M_PI needs _USE_MATH_DEFINES.
if(WIN32)
  target_compile_definitions(lxvoxel_internal INTERFACE _USE_MATH_DEFINES)
endif()
# Compile-time removal of old environment-tuned research pathways.
if(NOT MSVC)
  target_compile_options(lxvoxel_internal INTERFACE -include "${CMAKE_CURRENT_SOURCE_DIR}/src/release_defaults.hpp")
else()
  target_compile_options(lxvoxel_internal INTERFACE /FI"${CMAKE_CURRENT_SOURCE_DIR}/src/release_defaults.hpp")
endif()

# v0.65: the .voxel container (packets, tracks, covers) lives with the metadata: encoder and decoder both use it.
add_library(lxvoxel_metadata STATIC src/metadata/metadata.cpp src/container/container.cpp src/container/cover.cpp)
set_target_properties(lxvoxel_metadata PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_link_libraries(lxvoxel_metadata PUBLIC lxvoxel_internal)
if(WIN32)
  target_link_libraries(lxvoxel_metadata PUBLIC ws2_32)
endif()

# LXSRC (src/io/lxsrc): spectral resampler in front of the encoder. Plain C, own library without the codec's
# forced includes; deterministic build (no FMA contraction, no fast-math), as its "det" target.
add_library(lxvoxel_lxsrc STATIC src/io/lxsrc/lxsrc.c src/io/lxsrc/lxfft.c)
target_compile_definitions(lxvoxel_lxsrc PRIVATE LXSRC_F32)   # 32-bit is plenty for the codec (~135 dB)
if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
  target_compile_options(lxvoxel_lxsrc PRIVATE -O3 -ffp-contract=off -std=gnu11)
elseif(MSVC)
  target_compile_options(lxvoxel_lxsrc PRIVATE /std:c11 /fp:precise)   # C11 for restrict; /fp:precise contracts nothing
endif()

# Input of the encoder: FLAC, WAV and AIFF are decoded by the code in src/io itself (no library, no operating-system
# decoder), so every platform reads the same files.
add_library(lxvoxel_audio_input STATIC src/io/audio_input.cpp src/io/flac_decoder.cpp src/io/wav_aiff.cpp)
target_link_libraries(lxvoxel_audio_input PUBLIC lxvoxel_internal)
target_link_libraries(lxvoxel_audio_input PRIVATE lxvoxel_lxsrc)
if(WIN32)
  if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/windows/property-handler/lxvoxel_property_handler.cpp")
    add_library(lxvoxel-property-handler SHARED
      windows/property-handler/lxvoxel_property_handler.cpp)
  target_link_libraries(lxvoxel-property-handler PRIVATE propsys shlwapi ole32 windowscodecs gdi32)
    set_target_properties(lxvoxel-property-handler PROPERTIES PREFIX "")
    if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
      target_link_options(lxvoxel-property-handler PRIVATE -static -static-libgcc -static-libstdc++)   # loaded into Explorer, where the runtime DLLs are not found
    endif()
  endif()
endif()

# Production ISA set: x86 SSE4.1 baseline + AVX2/FMA fast path, or ARM NEON.
string(TOLOWER "${CMAKE_SYSTEM_PROCESSOR}" LXVOXEL_ARCH)
set(LXVOXEL_X86 OFF)
set(LXVOXEL_ARM OFF)
if(LXVOXEL_ARCH MATCHES "x86_64|amd64|i[3-6]86")
  set(LXVOXEL_X86 ON)
elseif(LXVOXEL_ARCH MATCHES "aarch64|arm64|^arm")
  set(LXVOXEL_ARM ON)
else()
  message(FATAL_ERROR "LX-VOXEL supports production builds on x86 (SSE4.1/AVX2+FMA) and ARM (NEON) only")
endif()

if(LXVOXEL_X86)
  add_library(lxvoxel_encoder_sse41 OBJECT src/encoder/main.cpp)
  target_link_libraries(lxvoxel_encoder_sse41 PRIVATE lxvoxel_internal)
  target_compile_definitions(lxvoxel_encoder_sse41 PRIVATE
    LXVOXEL_ENCODER_VARIANT=1
    LXVOXEL_ENCODER_ENTRY=lxvoxel_encoder_sse41_main)
  if(LXVOXEL_SINGLE_THREAD)
    target_compile_definitions(lxvoxel_encoder_sse41 PRIVATE LXVOXEL_SINGLE_THREAD=1)
  endif()
  lxvoxel_apply_sse41_optimizations(lxvoxel_encoder_sse41)

  add_library(lxvoxel_encoder_avx2 OBJECT src/encoder/main.cpp)
  target_link_libraries(lxvoxel_encoder_avx2 PRIVATE lxvoxel_internal)
  target_compile_definitions(lxvoxel_encoder_avx2 PRIVATE
    LXVOXEL_ENCODER_VARIANT=1
    LXVOXEL_ENCODER_ENTRY=lxvoxel_encoder_avx2_main)
  if(LXVOXEL_SINGLE_THREAD)
    target_compile_definitions(lxvoxel_encoder_avx2 PRIVATE LXVOXEL_SINGLE_THREAD=1)
  endif()
  lxvoxel_apply_avx2_optimizations(lxvoxel_encoder_avx2)

  # v0.55: the AVX2 objects get their own copies of the out-of-line header functions (COMDAT); without this the
  # linker keeps the SSE4.1 copy for both paths (see cmake/lx_isolate_isa.py). MinGW only; else the plain objects.
  set(LXVOXEL_ENCODER_AVX2_OBJ $<TARGET_OBJECTS:lxvoxel_encoder_avx2>)
  set(LXVOXEL_DECODER_AVX2_OBJ $<TARGET_OBJECTS:lxvoxel_decoder_avx2>)
  if(MINGW AND CMAKE_OBJCOPY AND CMAKE_OBJDUMP)
    find_package(Python3 COMPONENTS Interpreter)
    if(Python3_FOUND)
      foreach(part encoder decoder)
        string(TOUPPER "${part}" PART)
        set(_iso "${CMAKE_CURRENT_BINARY_DIR}/lxvoxel_${part}_avx2_isa.obj")
        add_custom_command(OUTPUT "${_iso}"
          COMMAND "${Python3_EXECUTABLE}" -I "${CMAKE_CURRENT_SOURCE_DIR}/cmake/lx_isolate_isa.py"
                  "${CMAKE_OBJDUMP}" "${CMAKE_OBJCOPY}" "$<TARGET_OBJECTS:lxvoxel_${part}_avx2>" "${_iso}" _lxisa_avx2
          DEPENDS lxvoxel_${part}_avx2 "$<TARGET_OBJECTS:lxvoxel_${part}_avx2>" "${CMAKE_CURRENT_SOURCE_DIR}/cmake/lx_isolate_isa.py"
          VERBATIM)
        set_source_files_properties("${_iso}" PROPERTIES EXTERNAL_OBJECT TRUE GENERATED TRUE)
        set(LXVOXEL_${PART}_AVX2_OBJ "${_iso}")
      endforeach()
    endif()
  endif()

  set(LXVOXEL_ENCODER_OBJECTS
    $<TARGET_OBJECTS:lxvoxel_encoder_sse41>
    ${LXVOXEL_ENCODER_AVX2_OBJ})

  add_library(lxvoxel_decoder_sse41 OBJECT src/decoder/decoder_core.cpp)
  set_target_properties(lxvoxel_decoder_sse41 PROPERTIES POSITION_INDEPENDENT_CODE ON)
  target_link_libraries(lxvoxel_decoder_sse41 PRIVATE lxvoxel_internal lxvoxel_metadata)
  target_compile_definitions(lxvoxel_decoder_sse41 PRIVATE LXVOXEL_DECODER_ENTRY=decode_stream_sse41)
  lxvoxel_apply_sse41_optimizations(lxvoxel_decoder_sse41)

  add_library(lxvoxel_decoder_avx2 OBJECT src/decoder/decoder_core.cpp)
  set_target_properties(lxvoxel_decoder_avx2 PROPERTIES POSITION_INDEPENDENT_CODE ON)
  target_link_libraries(lxvoxel_decoder_avx2 PRIVATE lxvoxel_internal lxvoxel_metadata)
  target_compile_definitions(lxvoxel_decoder_avx2 PRIVATE LXVOXEL_DECODER_ENTRY=decode_stream_avx2)
  lxvoxel_apply_avx2_optimizations(lxvoxel_decoder_avx2)
  # Bit exactness with LX-VOXEL v0.57: its AVX2 decoder was one much larger function, and GCC's inlining budget grows
  # with the size of the caller.  The FMA-contracted results depend on which DSP helpers are inlined; with this budget
  # the smaller decoder inlines the same ones (any value from 225 to beyond 1000 gives identical output).
  if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    target_compile_options(lxvoxel_decoder_avx2 PRIVATE --param=large-function-growth=400)
  endif()

  set(LXVOXEL_DECODER_OBJECTS
    $<TARGET_OBJECTS:lxvoxel_decoder_sse41>
    ${LXVOXEL_DECODER_AVX2_OBJ})
else()
  add_library(lxvoxel_encoder_neon OBJECT src/encoder/main.cpp)
  target_link_libraries(lxvoxel_encoder_neon PRIVATE lxvoxel_internal)
  target_compile_definitions(lxvoxel_encoder_neon PRIVATE
    LXVOXEL_ENCODER_VARIANT=1
    LXVOXEL_ENCODER_ENTRY=lxvoxel_encoder_neon_main)
  if(LXVOXEL_SINGLE_THREAD)
    target_compile_definitions(lxvoxel_encoder_neon PRIVATE LXVOXEL_SINGLE_THREAD=1)
  endif()
  lxvoxel_apply_neon_optimizations(lxvoxel_encoder_neon)
  set(LXVOXEL_ENCODER_OBJECTS $<TARGET_OBJECTS:lxvoxel_encoder_neon>)

  add_library(lxvoxel_decoder_neon OBJECT src/decoder/decoder_core.cpp)
  set_target_properties(lxvoxel_decoder_neon PROPERTIES POSITION_INDEPENDENT_CODE ON)
  target_link_libraries(lxvoxel_decoder_neon PRIVATE lxvoxel_internal lxvoxel_metadata)
  target_compile_definitions(lxvoxel_decoder_neon PRIVATE LXVOXEL_DECODER_ENTRY=decode_stream_neon)
  lxvoxel_apply_neon_optimizations(lxvoxel_decoder_neon)
  set(LXVOXEL_DECODER_OBJECTS $<TARGET_OBJECTS:lxvoxel_decoder_neon>)
endif()

if(LXVOXEL_LIBJXL)
  include(libjxl)
endif()

add_executable(lxvoxel-enc tools/encoder_cli.cpp src/dsp/huge_alloc.cpp ${LXVOXEL_ENCODER_OBJECTS})
target_link_libraries(lxvoxel-enc PRIVATE lxvoxel_internal lxvoxel_metadata lxvoxel_audio_input lxvoxel_decoder_core)
if(TARGET lxvoxel_cover_jxl)
  target_link_libraries(lxvoxel-enc PRIVATE lxvoxel_cover_jxl)
endif()
if(WIN32)
  target_link_libraries(lxvoxel-enc PRIVATE shell32)
endif()
if(WIN32 AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  target_link_options(lxvoxel-enc PRIVATE -municode ${LXVOXEL_MINGW_STATIC})
endif()
lxvoxel_apply_portable_optimizations(lxvoxel-enc)
# The encoder decodes its own core stream for INF analysis; decode_stream keeps large arrays on the stack.
# Windows gives a thread 1 MiB by default, so both command-line tools reserve 256 MiB (virtual, not committed).
if(WIN32 AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  target_link_options(lxvoxel-enc PRIVATE -Wl,--stack,268435456)
elseif(MSVC)
  target_link_options(lxvoxel-enc PRIVATE /STACK:268435456)
endif()

add_library(lxvoxel_decoder_core STATIC
  src/decoder/dispatch.cpp
  src/container/lx_track.cpp
  src/container/stream.cpp
  ${LXVOXEL_DECODER_OBJECTS})
set_target_properties(lxvoxel_decoder_core PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_link_libraries(lxvoxel_decoder_core PUBLIC lxvoxel_internal lxvoxel_metadata)
lxvoxel_apply_portable_optimizations(lxvoxel_decoder_core)

if(LXVOXEL_BUILD_SHARED)
  add_library(lxvoxel SHARED src/api/lxvoxel_c.cpp)
  target_compile_definitions(lxvoxel PRIVATE LXVOXEL_SHARED LXVOXEL_BUILDING_DLL)
  target_link_libraries(lxvoxel PRIVATE lxvoxel_decoder_core)
  target_include_directories(lxvoxel PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
  set_target_properties(lxvoxel PROPERTIES OUTPUT_NAME "lxvoxel" PREFIX "")
  if(WIN32 AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    target_link_options(lxvoxel PRIVATE ${LXVOXEL_MINGW_STATIC})
  endif()
  lxvoxel_apply_optimizations(lxvoxel)
endif()

add_executable(lxvoxel-dec tools/decoder_cli.cpp src/dsp/huge_alloc.cpp)
target_link_libraries(lxvoxel-dec PRIVATE lxvoxel_decoder_core)
if(WIN32 AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  target_link_options(lxvoxel-dec PRIVATE -municode ${LXVOXEL_MINGW_STATIC})
endif()
lxvoxel_apply_optimizations(lxvoxel-dec)
if(WIN32 AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  target_link_options(lxvoxel-dec PRIVATE -Wl,--stack,268435456)
elseif(MSVC)
  target_link_options(lxvoxel-dec PRIVATE /STACK:268435456)
endif()

# v0.65 container tools: album/playlist mux, live server, player (Windows)
add_executable(lxvoxel-mux tools/mux_cli.cpp src/dsp/huge_alloc.cpp)
if(TARGET lxvoxel_cover_jxl)
  target_link_libraries(lxvoxel-mux PRIVATE lxvoxel_cover_jxl)
endif()
add_executable(lxvoxel-serve tools/serve_cli.cpp src/dsp/huge_alloc.cpp)
set(LXVOXEL_CONTAINER_TOOLS lxvoxel-mux lxvoxel-serve)
if(WIN32)
  add_executable(lxvoxel-play tools/play_cli.cpp src/dsp/huge_alloc.cpp)
  target_link_libraries(lxvoxel-play PRIVATE winmm windowscodecs ole32 shlwapi gdi32 user32)
  if(TARGET lxvoxel_cover_jxl)
    target_link_libraries(lxvoxel-play PRIVATE lxvoxel_cover_jxl)
  endif()
  list(APPEND LXVOXEL_CONTAINER_TOOLS lxvoxel-play)
endif()
foreach(t ${LXVOXEL_CONTAINER_TOOLS})
  target_link_libraries(${t} PRIVATE lxvoxel_decoder_core)
  lxvoxel_apply_optimizations(${t})
  if(WIN32 AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    target_link_options(${t} PRIVATE -municode ${LXVOXEL_MINGW_STATIC})
  endif()
endforeach()
if(TARGET lxvoxel-play)
  if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    target_link_options(lxvoxel-play PRIVATE -Wl,--stack,268435456)
  elseif(MSVC)
    target_link_options(lxvoxel-play PRIVATE /STACK:268435456)
  endif()
endif()

include(CheckIPOSupported)
check_ipo_supported(RESULT LXVOXEL_IPO_SUPPORTED OUTPUT LXVOXEL_IPO_ERROR)
if(LXVOXEL_IPO_SUPPORTED AND CMAKE_BUILD_TYPE STREQUAL "Release")
  set_property(TARGET lxvoxel-enc lxvoxel-dec lxvoxel_decoder_core lxvoxel_metadata lxvoxel_audio_input PROPERTY INTERPROCEDURAL_OPTIMIZATION TRUE)
  if(TARGET lxvoxel)
    set_property(TARGET lxvoxel PROPERTY INTERPROCEDURAL_OPTIMIZATION TRUE)
  endif()
endif()

if(LXVOXEL_BUILD_TESTS)
  enable_testing()
  if(UNIX AND NOT WIN32)
    add_test(NAME lxvoxel-smoke COMMAND bash "${CMAKE_CURRENT_SOURCE_DIR}/tests/smoke.sh")
    set_tests_properties(lxvoxel-smoke PROPERTIES ENVIRONMENT "ENC=$<TARGET_FILE:lxvoxel-enc>;DEC=$<TARGET_FILE:lxvoxel-dec>")
  endif()
  if(WIN32 AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_property_handler.cpp")
    add_executable(lxvoxel-test-property-handler tests/test_property_handler.cpp)
    target_link_libraries(lxvoxel-test-property-handler PRIVATE propsys shlwapi ole32 gdi32)
    if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
      target_link_options(lxvoxel-test-property-handler PRIVATE -municode)
    endif()
  endif()
endif()

# Public headers and command-line applications follow the conventional codec layout.
# The DLL is optional; the stand-alone decoder is always available.
include(GNUInstallDirs)
install(TARGETS lxvoxel-enc lxvoxel-dec ${LXVOXEL_CONTAINER_TOOLS}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
if(TARGET lxvoxel)
  install(TARGETS lxvoxel
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})
  install(DIRECTORY include/lxvoxel/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/lxvoxel
    FILES_MATCHING PATTERN "*.h")
endif()
