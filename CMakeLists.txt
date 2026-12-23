cmake_minimum_required(VERSION 3.16)

# When included as an ESP-IDF component (via idf_component.yml, components/, or
# EXTRA_COMPONENT_DIRS), register with idf_component_register() and return before
# defining standalone CMake project/install targets. Guard on COMPONENT_DIR matching
# this directory so add_subdirectory() from another ESP-IDF component still gets the
# standard CMake library targets below.
if(ESP_PLATFORM AND DEFINED COMPONENT_DIR)
    get_filename_component(_mcu_geo_comp_dir "${COMPONENT_DIR}" REALPATH)
    get_filename_component(_mcu_geo_cur_dir "${CMAKE_CURRENT_LIST_DIR}" REALPATH)
    if(_mcu_geo_comp_dir STREQUAL _mcu_geo_cur_dir)
        set(_mcu_geo_idf_srcs "")
        if(NOT CMAKE_BUILD_EARLY_EXPANSION)
            if(CONFIG_MCU_GEO_MOD_WMM2025_COARSE)
                list(APPEND _mcu_geo_idf_srcs "src/wmm2025_coarse.c")
            endif()
            if(CONFIG_MCU_GEO_MOD_WMM2025_SWEET)
                list(APPEND _mcu_geo_idf_srcs "src/wmm2025_sweet.c")
            endif()
            if(CONFIG_MCU_GEO_MOD_WMM2025_LOSSLESS)
                list(APPEND _mcu_geo_idf_srcs "src/wmm2025_lossless.c")
            endif()
            if(CONFIG_MCU_GEO_MOD_MAG_ELEMENTS)
                list(APPEND _mcu_geo_idf_srcs "src/mcu_geo_mag_elements.c")
            endif()
            if(CONFIG_MCU_GEO_MOD_EGM2008_TINY)
                list(APPEND _mcu_geo_idf_srcs "src/egm2008_tiny.c")
            endif()
            if(CONFIG_MCU_GEO_MOD_EGM2008_SH)
                list(APPEND _mcu_geo_idf_srcs "src/egm2008_sh.c")
            endif()
            if(CONFIG_MCU_GEO_MOD_EGM2008_DCT15)
                list(APPEND _mcu_geo_idf_srcs "src/egm2008_dct15.c")
            endif()
            if(CONFIG_MCU_GEO_MOD_EGM2008_DCT32)
                list(APPEND _mcu_geo_idf_srcs "src/egm2008_dct32.c")
            endif()
            if(CONFIG_MCU_GEO_MOD_TERRAIN)
                list(APPEND _mcu_geo_idf_srcs "src/terrain.c")
            endif()
            if(CONFIG_MCU_GEO_MOD_WGS84)
                list(APPEND _mcu_geo_idf_srcs "src/wgs84.c")
            endif()
            if(CONFIG_MCU_GEO_MOD_ISA)
                list(APPEND _mcu_geo_idf_srcs "src/isa.c")
            endif()
            if(CONFIG_MCU_GEO_MOD_GNSS_TIME)
                list(APPEND _mcu_geo_idf_srcs "src/gnss_time.c")
            endif()
        endif()
        idf_component_register(
            SRCS ${_mcu_geo_idf_srcs}
            INCLUDE_DIRS "include"
            PRIV_INCLUDE_DIRS "src"
        )
        if(NOT CMAKE_BUILD_EARLY_EXPANSION AND _mcu_geo_idf_srcs)
            target_compile_features(${COMPONENT_LIB} PRIVATE c_std_11)
            target_compile_definitions(${COMPONENT_LIB} PRIVATE
                MCU_GEO_NO_LIBM=$<IF:$<BOOL:${CONFIG_MCU_GEO_NO_LIBM}>,1,0>
                MCU_GEO_NO_HW_SQRT=$<IF:$<BOOL:${CONFIG_MCU_GEO_NO_HW_SQRT}>,1,0>
                MCU_GEO_FAST_UNALIGNED_LE=$<IF:$<BOOL:${CONFIG_MCU_GEO_FAST_UNALIGNED_LE}>,1,0>
                MCU_GEO_WMM_NORM_LUT=$<IF:$<BOOL:${CONFIG_MCU_GEO_WMM_NORM_LUT}>,1,0>
                MCU_GEO_NO_BUILTIN_CTZ=$<IF:$<BOOL:${CONFIG_MCU_GEO_NO_BUILTIN_CTZ}>,1,0>
            )
            target_compile_options(${COMPONENT_LIB} PRIVATE
                -Wall -Wextra -Wshadow -Wundef
                -Wconversion -Wno-sign-conversion -Wdouble-promotion
                -fno-math-errno -fno-trapping-math
            )
        endif()
        return()
    endif()
endif()

# The version is written once, in include/mcu_geo.h.
include(${CMAKE_CURRENT_LIST_DIR}/cmake/ReadVersion.cmake)
read_version(${CMAKE_CURRENT_LIST_DIR}/include/mcu_geo.h MCU_GEO mcu_geo_version mcu_geo_version_prerelease)
project(mcu_geo VERSION ${mcu_geo_version} LANGUAGES C)

set(_mcu_geo_standalone OFF)
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
    set(_mcu_geo_standalone ON)
endif()
set(_mcu_geo_default_build_tests OFF)
if(_mcu_geo_standalone AND NOT CMAKE_CROSSCOMPILING)
    set(_mcu_geo_default_build_tests ON)
endif()

include(GNUInstallDirs)

option(MCU_GEO_NO_LIBM "Build without libm/libc math dependencies" ON)
option(MCU_GEO_NO_HW_SQRT "Use software Newton-Raphson sqrtf instead of hardware sqrt" OFF)
option(MCU_GEO_FAST_UNALIGNED_LE "Allow unaligned 32-bit bitstream loads on little-endian targets" OFF)
option(MCU_GEO_WMM_NORM_LUT "Precompute WMM2025 Schmidt normalization sqrt LUT in flash" OFF)
option(MCU_GEO_NO_BUILTIN_CTZ "Use portable software bit-loop ctz32 instead of __builtin_ctz" OFF)
option(MCU_GEO_BUILD_TESTS "Build mcu-geo C unit tests (and CMake coverage target)" "${_mcu_geo_default_build_tests}")
option(MCU_GEO_INSTALL "Generate install rules and a mcu_geo CMake package" "${_mcu_geo_standalone}")
option(MCU_GEO_ENABLE_TEST_HOOKS "Expose internal defensive-guard test hooks for coverage verification" OFF)
option(MCU_GEO_COVERAGE "Enable Clang source-based code coverage (including MC/DC)" OFF)
option(MCU_GEO_COVERAGE_MCDC "Enable MC/DC instrumentation (-fcoverage-mcdc) when MCU_GEO_COVERAGE=ON" ON)
option(MCU_GEO_COVERAGE_HTML "Generate interactive HTML coverage report in the CMake coverage target" ON)

set(_mcu_geo_coverage_compile_options "")
set(_mcu_geo_coverage_link_options "")

function(_mcu_geo_find_llvm_tool out_var tool_name)
    if(DEFINED ${out_var} AND EXISTS "${${out_var}}")
        return()
    endif()
    set(_hints "")
    execute_process(
        COMMAND "${CMAKE_C_COMPILER}" --version
        OUTPUT_VARIABLE _cc_ver_out
        ERROR_QUIET
        RESULT_VARIABLE _cc_ver_rc
    )
    if(_cc_ver_rc EQUAL 0 AND _cc_ver_out MATCHES "InstalledDir:[ \t]*([^\r\n]+)")
        string(STRIP "${CMAKE_MATCH_1}" _installed_dir)
        if(EXISTS "${_installed_dir}")
            list(APPEND _hints "${_installed_dir}")
        endif()
    endif()
    get_filename_component(_clang_dir "${CMAKE_C_COMPILER}" DIRECTORY)
    if(NOT (APPLE AND _clang_dir STREQUAL "/usr/bin"))
        list(APPEND _hints "${_clang_dir}")
    endif()

    string(REGEX MATCH "^[0-9]+" _clang_major "${CMAKE_C_COMPILER_VERSION}")
    set(_names "${tool_name}")
    if(_clang_major)
        list(PREPEND _names "${tool_name}-${_clang_major}")
    endif()

    if(_hints)
        find_program(${out_var}
            NAMES ${_names}
            HINTS ${_hints}
            NO_DEFAULT_PATH
        )
    endif()
    if(NOT ${out_var} AND APPLE)
        execute_process(
            COMMAND xcrun --find "${tool_name}"
            OUTPUT_VARIABLE _xcrun_tool
            OUTPUT_STRIP_TRAILING_WHITESPACE
            ERROR_QUIET
            RESULT_VARIABLE _xcrun_rc
        )
        if(_xcrun_rc EQUAL 0 AND EXISTS "${_xcrun_tool}")
            set(${out_var} "${_xcrun_tool}" CACHE FILEPATH "Path to ${tool_name}" FORCE)
        endif()
    endif()
    if(NOT ${out_var})
        find_program(${out_var} NAMES ${_names})
    endif()
endfunction()

if(MCU_GEO_COVERAGE)
    if(NOT CMAKE_C_COMPILER_ID MATCHES "Clang")
        message(FATAL_ERROR
            "MCU_GEO_COVERAGE requires Clang or AppleClang (detected C compiler: ${CMAKE_C_COMPILER_ID})")
    endif()
    list(APPEND _mcu_geo_coverage_compile_options
        -O0
        -g
        -fprofile-instr-generate
        -fcoverage-mapping
    )
    list(APPEND _mcu_geo_coverage_link_options -fprofile-instr-generate)
    if(MCU_GEO_COVERAGE_MCDC)
        include(CheckCCompilerFlag)
        set(_mcu_geo_saved_req_flags "${CMAKE_REQUIRED_FLAGS}")
        set(_mcu_geo_saved_req_link_opts "${CMAKE_REQUIRED_LINK_OPTIONS}")
        set(CMAKE_REQUIRED_FLAGS "${CMAKE_REQUIRED_FLAGS} -fprofile-instr-generate -fcoverage-mapping")
        list(APPEND CMAKE_REQUIRED_LINK_OPTIONS "-fprofile-instr-generate")
        check_c_compiler_flag("-fcoverage-mcdc" MCU_GEO_HAVE_COVERAGE_MCDC)
        set(CMAKE_REQUIRED_FLAGS "${_mcu_geo_saved_req_flags}")
        set(CMAKE_REQUIRED_LINK_OPTIONS "${_mcu_geo_saved_req_link_opts}")
        if(NOT MCU_GEO_HAVE_COVERAGE_MCDC)
            message(FATAL_ERROR
                "MCU_GEO_COVERAGE_MCDC=ON requires Clang >= 18 with -fcoverage-mcdc support")
        endif()
        list(APPEND _mcu_geo_coverage_compile_options -fcoverage-mcdc)
    endif()
    _mcu_geo_find_llvm_tool(MCU_GEO_LLVM_PROFDATA llvm-profdata)
    _mcu_geo_find_llvm_tool(MCU_GEO_LLVM_COV llvm-cov)
endif()

set(_mcu_geo_math_lib "")
if(NOT MCU_GEO_NO_LIBM AND NOT MSVC)
    find_library(MCU_GEO_LIBM m)
    if(MCU_GEO_LIBM)
        set(_mcu_geo_math_lib "${MCU_GEO_LIBM}")
    elseif(UNIX OR CMAKE_CROSSCOMPILING)
        set(_mcu_geo_math_lib m)
    endif()
endif()

function(mcu_geo_configure_target target)
    target_compile_features(${target} PRIVATE c_std_11)
    target_include_directories(${target} PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
    )
    target_compile_definitions(${target} PRIVATE
        MCU_GEO_NO_LIBM=$<IF:$<BOOL:${MCU_GEO_NO_LIBM}>,1,0>
        MCU_GEO_NO_HW_SQRT=$<IF:$<BOOL:${MCU_GEO_NO_HW_SQRT}>,1,0>
        MCU_GEO_FAST_UNALIGNED_LE=$<IF:$<BOOL:${MCU_GEO_FAST_UNALIGNED_LE}>,1,0>
        MCU_GEO_WMM_NORM_LUT=$<IF:$<BOOL:${MCU_GEO_WMM_NORM_LUT}>,1,0>
        MCU_GEO_NO_BUILTIN_CTZ=$<IF:$<BOOL:${MCU_GEO_NO_BUILTIN_CTZ}>,1,0>
    )
    if(_mcu_geo_math_lib)
        target_link_libraries(${target} PUBLIC ${_mcu_geo_math_lib})
    endif()
    if(NOT MSVC)
        target_compile_options(${target} PRIVATE
            -Wall -Wextra -Wshadow -Wundef
            -Wconversion -Wno-sign-conversion -Wdouble-promotion
            -ffunction-sections -fdata-sections
            -fno-math-errno -fno-trapping-math
        )
    endif()
    if(_mcu_geo_coverage_compile_options)
        target_compile_options(${target} PRIVATE ${_mcu_geo_coverage_compile_options})
    endif()
    if(_mcu_geo_coverage_link_options)
        get_target_property(_mcu_geo_target_type ${target} TYPE)
        if(_mcu_geo_target_type STREQUAL "EXECUTABLE")
            target_link_options(${target} PRIVATE ${_mcu_geo_coverage_link_options})
        else()
            target_link_options(${target} INTERFACE ${_mcu_geo_coverage_link_options})
        endif()
    endif()
endfunction()

# Compact navigation subset: lossless WMM2025 + derived elements + EGM2008 DCT-15.
add_library(mcu_geo_nav STATIC
    src/wmm2025_lossless.c
    src/mcu_geo_mag_elements.c
    src/egm2008_dct15.c
)
add_library(mcu_geo::nav ALIAS mcu_geo_nav)
set_target_properties(mcu_geo_nav PROPERTIES EXPORT_NAME nav)
mcu_geo_configure_target(mcu_geo_nav)

# Standalone MGT1 compressed WGS84 HAE terrain elevation decoder.
add_library(mcu_geo_terrain STATIC
    src/terrain.c
)
add_library(mcu_geo::terrain ALIAS mcu_geo_terrain)
set_target_properties(mcu_geo_terrain PROPERTIES EXPORT_NAME terrain)
mcu_geo_configure_target(mcu_geo_terrain)

# Standalone WGS84 ellipsoid, coordinates, ECEF/NED, gravity & geodesics.
add_library(mcu_geo_wgs84 STATIC
    src/wgs84.c
)
add_library(mcu_geo::wgs84 ALIAS mcu_geo_wgs84)
set_target_properties(mcu_geo_wgs84 PROPERTIES EXPORT_NAME wgs84)
mcu_geo_configure_target(mcu_geo_wgs84)

# Standalone ISA atmosphere, barometric altitude / QNH & compressible airspeed.
add_library(mcu_geo_isa STATIC
    src/isa.c
)
add_library(mcu_geo::isa ALIAS mcu_geo_isa)
set_target_properties(mcu_geo_isa PROPERTIES EXPORT_NAME isa)
mcu_geo_configure_target(mcu_geo_isa)

# Standalone pure-integer GNSS / UTC / TAI / GPS / civil-date & WMM decimal-year time.
add_library(mcu_geo_gnss_time STATIC
    src/gnss_time.c
)
add_library(mcu_geo::gnss_time ALIAS mcu_geo_gnss_time)
set_target_properties(mcu_geo_gnss_time PROPERTIES EXPORT_NAME gnss_time)
mcu_geo_configure_target(mcu_geo_gnss_time)

# Full library containing all WMM2025, EGM2008, MGT1 terrain, WGS84, ISA, and GNSS time modules.
add_library(mcu_geo STATIC
    src/mcu_geo_mag_elements.c
    src/wmm2025_coarse.c
    src/wmm2025_sweet.c
    src/wmm2025_lossless.c
    src/egm2008_tiny.c
    src/egm2008_sh.c
    src/egm2008_dct15.c
    src/egm2008_dct32.c
    src/terrain.c
    src/wgs84.c
    src/isa.c
    src/gnss_time.c
)
add_library(mcu_geo::mcu_geo ALIAS mcu_geo)
mcu_geo_configure_target(mcu_geo)

if(MCU_GEO_INSTALL)
    include(CMakePackageConfigHelpers)
    install(TARGETS
        mcu_geo
        mcu_geo_nav
        mcu_geo_terrain
        mcu_geo_wgs84
        mcu_geo_isa
        mcu_geo_gnss_time
        EXPORT mcu_geoTargets
        ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}"
        LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}"
    )
    install(FILES include/mcu_geo.h DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")
    install(FILES LICENSE DESTINATION "${CMAKE_INSTALL_DATADIR}/licenses/mcu_geo")

    set(mcu_geo_cmake_dir "${CMAKE_INSTALL_LIBDIR}/cmake/mcu_geo")
    install(EXPORT mcu_geoTargets
        NAMESPACE mcu_geo::
        DESTINATION "${mcu_geo_cmake_dir}"
    )
    configure_package_config_file(cmake/mcu_geoConfig.cmake.in
        "${CMAKE_CURRENT_BINARY_DIR}/mcu_geoConfig.cmake"
        INSTALL_DESTINATION "${mcu_geo_cmake_dir}"
    )
    # Compiled static archives are architecture-specific, so do not mark ARCH_INDEPENDENT.
    write_basic_package_version_file(
        "${CMAKE_CURRENT_BINARY_DIR}/mcu_geoBasicConfigVersion.cmake"
        VERSION "${PROJECT_VERSION}"
        COMPATIBILITY SameMajorVersion
    )
    # A pre-release does not pass for its release (cmake/ConfigVersion.cmake.in).
    set(package_name mcu_geo)
    set(package_version "${PROJECT_VERSION}")
    set(package_prerelease "${mcu_geo_version_prerelease}")
    configure_file(cmake/ConfigVersion.cmake.in
        "${CMAKE_CURRENT_BINARY_DIR}/mcu_geoConfigVersion.cmake"
        @ONLY
    )
    install(FILES
        "${CMAKE_CURRENT_BINARY_DIR}/mcu_geoConfig.cmake"
        "${CMAKE_CURRENT_BINARY_DIR}/mcu_geoBasicConfigVersion.cmake"
        "${CMAKE_CURRENT_BINARY_DIR}/mcu_geoConfigVersion.cmake"
        DESTINATION "${mcu_geo_cmake_dir}"
    )
endif()

if(MCU_GEO_BUILD_TESTS)
    enable_testing()
    add_executable(test_mcu_geo tests/test_mcu_geo.c)
    target_compile_features(test_mcu_geo PRIVATE c_std_11)
    target_compile_definitions(test_mcu_geo PRIVATE
        MCU_GEO_NO_LIBM=$<IF:$<BOOL:${MCU_GEO_NO_LIBM}>,1,0>
        MCU_GEO_NO_HW_SQRT=$<IF:$<BOOL:${MCU_GEO_NO_HW_SQRT}>,1,0>
        MCU_GEO_FAST_UNALIGNED_LE=$<IF:$<BOOL:${MCU_GEO_FAST_UNALIGNED_LE}>,1,0>
        MCU_GEO_WMM_NORM_LUT=$<IF:$<BOOL:${MCU_GEO_WMM_NORM_LUT}>,1,0>
        MCU_GEO_NO_BUILTIN_CTZ=$<IF:$<BOOL:${MCU_GEO_NO_BUILTIN_CTZ}>,1,0>
    )
    if(NOT MSVC)
        target_compile_options(test_mcu_geo PRIVATE
            -Wall -Wextra -Wshadow -Wundef
            -Wconversion -Wno-sign-conversion -Wdouble-promotion
            -fno-math-errno -fno-trapping-math
        )
    endif()
    # Whole-archive link mcu_geo when coverage or test hooks are enabled so every library TU
    # under src/ is present in coverage mapping even if unreferenced by tests.
    if(MCU_GEO_COVERAGE OR MCU_GEO_ENABLE_TEST_HOOKS)
        target_compile_definitions(mcu_geo PRIVATE MCU_GEO_ENABLE_TEST_HOOKS=1)
        target_compile_definitions(test_mcu_geo PRIVATE MCU_GEO_ENABLE_TEST_HOOKS=1)
        if(MCU_GEO_COVERAGE)
            target_compile_options(test_mcu_geo PRIVATE -O0 -g)
        endif()
        if(CMAKE_VERSION VERSION_GREATER_EQUAL 3.24)
            target_link_libraries(test_mcu_geo PRIVATE "$<LINK_LIBRARY:WHOLE_ARCHIVE,mcu_geo>")
            set_property(TARGET test_mcu_geo PROPERTY LINK_LIBRARY_OVERRIDE "WHOLE_ARCHIVE,mcu_geo")
        elseif(APPLE)
            add_dependencies(test_mcu_geo mcu_geo)
            target_link_libraries(test_mcu_geo PRIVATE
                "-Wl,-force_load,$<TARGET_FILE:mcu_geo>"
                mcu_geo::mcu_geo
            )
        else()
            target_link_libraries(test_mcu_geo PRIVATE
                "-Wl,--whole-archive"
                mcu_geo
                "-Wl,--no-whole-archive"
            )
        endif()
    else()
        target_link_libraries(test_mcu_geo PRIVATE mcu_geo::mcu_geo)
    endif()

    set(_mcu_geo_ctest_cases
        test_mag_elements_octants
        test_mag_validity
        test_wmm2025_vectors
        test_wmm2025_sweet_accuracy
        test_egm2008_edge_cases
        test_wgs84
        test_isa
        test_gnss_time
        test_sparse_entry
        test_terrain
        test_terrain_validation_mcdc
        test_terrain_coords_and_predictors
        test_terrain_bitstream_and_hdrs
        test_terrain_modes_and_base
        test_terrain_api_and_faults
    )
    foreach(_case IN LISTS _mcu_geo_ctest_cases)
        add_test(NAME "${_case}" COMMAND test_mcu_geo "${_case}")
        if(MCU_GEO_COVERAGE)
            set_tests_properties("${_case}" PROPERTIES
                ENVIRONMENT "LLVM_PROFILE_FILE=${CMAKE_BINARY_DIR}/coverage/profraw/${_case}-%p.profraw"
            )
        endif()
    endforeach()
    if(MCU_GEO_COVERAGE)
        if(MCU_GEO_LLVM_PROFDATA AND MCU_GEO_LLVM_COV)
            add_custom_target(coverage
                COMMAND "${CMAKE_COMMAND}"
                    "-DRUNNER=$<TARGET_FILE:test_mcu_geo>"
                    "-DSOURCE_DIR=${PROJECT_SOURCE_DIR}"
                    "-DOUT_DIR=${CMAKE_BINARY_DIR}/coverage"
                    "-DLLVM_PROFDATA=${MCU_GEO_LLVM_PROFDATA}"
                    "-DLLVM_COV=${MCU_GEO_LLVM_COV}"
                    "-DMCDC=$<BOOL:${MCU_GEO_COVERAGE_MCDC}>"
                    "-DNO_HTML=$<NOT:$<BOOL:${MCU_GEO_COVERAGE_HTML}>>"
                    "-DPROJECT_TITLE=sfwa/mcu-geo"
                    -P "${PROJECT_SOURCE_DIR}/cmake/run_coverage.cmake"
                DEPENDS test_mcu_geo
                USES_TERMINAL
                COMMENT "Running mcu-geo tests and generating Clang coverage (MC/DC) report"
            )
        else()
            message(WARNING
                "MCU_GEO_COVERAGE=ON but llvm-profdata or llvm-cov was not found; "
                "the `coverage` target will not be created. Set MCU_GEO_LLVM_PROFDATA "
                "and MCU_GEO_LLVM_COV if installed in a non-standard location.")
        endif()
    endif()
endif()
