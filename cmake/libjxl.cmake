# libjxl for the encoder, lxvoxel-mux and lxvoxel-play (LXVOXEL_LIBJXL): covers are stored as JPEG XL only (JPEG
# through lossless JPEG recompression, PNG and BMP coded losslessly), and the player decodes them. Linked
# statically; the decoder library and the C API do not use it. A local tree with its submodules
# (LXVOXEL_LIBJXL_SOURCE_DIR, needs third_party/highway and third_party/skcms) is used when present, otherwise
# CMake downloads the libjxl release with the submodules it needs. -DLXVOXEL_LIBJXL=OFF builds without it.
# -DLXVOXEL_LIBJXL_SHARED=ON builds libjxl as shared libraries next to the tools instead (the Windows release does).
set(LXVOXEL_LIBJXL_SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/external/libjxl" CACHE PATH "libjxl source tree")
if(NOT EXISTS "${LXVOXEL_LIBJXL_SOURCE_DIR}/third_party/highway/CMakeLists.txt")
  include(FetchContent)
  FetchContent_Declare(lxvoxel_libjxl
    GIT_REPOSITORY https://github.com/libjxl/libjxl.git
    GIT_TAG v0.11.1
    GIT_SHALLOW TRUE
    GIT_SUBMODULES third_party/highway third_party/skcms third_party/brotli)
  FetchContent_GetProperties(lxvoxel_libjxl)
  if(NOT lxvoxel_libjxl_POPULATED)
    FetchContent_Populate(lxvoxel_libjxl)
  endif()
  set(LXVOXEL_LIBJXL_SOURCE_DIR "${lxvoxel_libjxl_SOURCE_DIR}")
endif()

set(BUILD_TESTING OFF CACHE BOOL "" FORCE)
set(BUILD_SHARED_LIBS OFF CACHE BOOL "" FORCE)
# LXVOXEL_LIBJXL_SHARED: libjxl alone becomes shared (its own targets read this normal variable; highway stays static
# inside it); the LX-VOXEL libraries name their type and are not affected
set(BUILD_SHARED_LIBS ${LXVOXEL_LIBJXL_SHARED})
foreach(opt TOOLS DOXYGEN MANPAGES BENCHMARK EXAMPLES JNI SJPEG OPENEXR VIEWERS TCMALLOC PLUGINS FUZZERS DEVTOOLS
            JPEGLI COVERAGE)
  set(JPEGXL_ENABLE_${opt} OFF CACHE BOOL "" FORCE)
endforeach()
set(JPEGXL_ENABLE_TRANSCODE_JPEG ON CACHE BOOL "" FORCE)   # lossless JPEG recompression
set(JPEGXL_ENABLE_SKCMS ON CACHE BOOL "" FORCE)
set(JPEGXL_BUNDLE_LIBPNG OFF CACHE BOOL "" FORCE)
set(JPEGXL_ENABLE_JPEGLI_LIBJPEG OFF CACHE BOOL "" FORCE)
# libjxl keeps its own flags: the LX-VOXEL release defaults are not forced into it
set(_lxvoxel_c_flags "${CMAKE_C_FLAGS}")
set(_lxvoxel_cxx_flags "${CMAKE_CXX_FLAGS}")
if(MINGW)
  # GCC on Windows does not align the stack to 32 bytes for AVX values; the aligned moves it emits crash in
  # libjxl's AVX2/AVX-512 paths. The assembler turns them into unaligned moves (same speed on current CPUs).
  string(APPEND CMAKE_C_FLAGS " -Wa,-muse-unaligned-vector-move")
  string(APPEND CMAKE_CXX_FLAGS " -Wa,-muse-unaligned-vector-move")
endif()
if(LXVOXEL_LIBJXL_SMALL)
  # one instruction set (the compiler's baseline) instead of highway's runtime dispatch over SSE2 ... AVX-512:
  # a fraction of the size, a little slower on covers, which are small
  string(APPEND CMAKE_C_FLAGS " -DHWY_COMPILE_ONLY_STATIC=1")
  string(APPEND CMAKE_CXX_FLAGS " -DHWY_COMPILE_ONLY_STATIC=1")
endif()
add_subdirectory("${LXVOXEL_LIBJXL_SOURCE_DIR}" libjxl EXCLUDE_FROM_ALL)
unset(BUILD_SHARED_LIBS)
set(CMAKE_C_FLAGS "${_lxvoxel_c_flags}")
set(CMAKE_CXX_FLAGS "${_lxvoxel_cxx_flags}")

if(LXVOXEL_LIBJXL_SHARED)
  # the shared libraries land next to the tools (a program finds its DLLs in its own folder) and are installed with them
  set(_lxvoxel_jxl_libs jxl jxl_threads jxl_cms)
  foreach(t ${_lxvoxel_jxl_libs})
    set_target_properties(${t} PROPERTIES
      RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
      LIBRARY_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
    if(WIN32 AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
      target_link_options(${t} PRIVATE ${LXVOXEL_MINGW_STATIC})   # the runtime as the tools have it
    endif()
  endforeach()
  include(GNUInstallDirs)
  install(TARGETS ${_lxvoxel_jxl_libs}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR})
endif()

# object library: its start-up registration must be linked even though nothing calls it by name
add_library(lxvoxel_cover_jxl OBJECT src/container/cover_jxl.cpp src/container/picture_decode.cpp)
target_link_libraries(lxvoxel_cover_jxl PUBLIC lxvoxel_internal jxl jxl_threads)
if(NOT LXVOXEL_LIBJXL_SHARED)
  target_compile_definitions(lxvoxel_cover_jxl PUBLIC JXL_STATIC_DEFINE JXL_THREADS_STATIC_DEFINE)
endif()
