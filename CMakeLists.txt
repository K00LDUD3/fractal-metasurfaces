cmake_minimum_required(VERSION 3.20)

project(fractal_metasurfaces
    VERSION 0.1.0
    LANGUAGES CXX
)

if(NOT TARGET Exigence::exigence)
    set(EXIGENCE_DIR "" CACHE PATH "Path to local Exigence checkout")
    if(NOT EXIGENCE_DIR OR NOT EXISTS "${EXIGENCE_DIR}/CMakeLists.txt")
        message(FATAL_ERROR
            "Exigence::exigence target not found. Build from the parent Exigence workspace "
            "with -DEXIGENCE_BUILD_INITIATIVES=ON or pass -DEXIGENCE_DIR=/path/to/Exigence.")
    endif()
    set(EXIGENCE_BUILD_TESTS OFF CACHE BOOL "" FORCE)
    set(EXIGENCE_BUILD_SANDBOX OFF CACHE BOOL "" FORCE)
    set(EXIGENCE_BUILD_INITIATIVES OFF CACHE BOOL "" FORCE)
    add_subdirectory("${EXIGENCE_DIR}" exigence_build EXCLUDE_FROM_ALL)
endif()

add_executable(fractal_metasurfaces
    src/main.cpp
)

target_include_directories(fractal_metasurfaces
    PRIVATE
        "${CMAKE_CURRENT_SOURCE_DIR}/src"
)

target_link_libraries(fractal_metasurfaces
    PRIVATE
        Exigence::exigence
)

target_compile_features(fractal_metasurfaces PRIVATE cxx_std_20)
set_target_properties(fractal_metasurfaces PROPERTIES
    CXX_EXTENSIONS OFF
)

target_compile_options(fractal_metasurfaces
    PRIVATE
        $<$<CXX_COMPILER_ID:GNU,Clang>:-Wall -Wextra -Wpedantic>
)
