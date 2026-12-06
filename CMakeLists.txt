cmake_minimum_required(VERSION 3.16)
project(mcu_geo VERSION 0.1.0 LANGUAGES C)

option(MCU_GEO_NO_LIBM "Build without libm/libc math dependencies" ON)
option(MCU_GEO_NO_HW_SQRT "Use software Newton-Raphson sqrtf instead of hardware sqrt" OFF)
option(MCU_GEO_FAST_UNALIGNED_LE "Allow unaligned 32-bit bitstream loads on little-endian targets" OFF)
option(MCU_GEO_WMM_NORM_LUT "Precompute WMM2025 Schmidt normalization sqrt LUT in flash" OFF)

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
        $<INSTALL_INTERFACE:include>
    )
    target_compile_definitions(${target} PRIVATE
        MCU_GEO_NO_LIBM=$<IF:$<BOOL:${MCU_GEO_NO_LIBM}>,1,0>
        MCU_GEO_NO_HW_SQRT=$<IF:$<BOOL:${MCU_GEO_NO_HW_SQRT}>,1,0>
        MCU_GEO_FAST_UNALIGNED_LE=$<IF:$<BOOL:${MCU_GEO_FAST_UNALIGNED_LE}>,1,0>
        MCU_GEO_WMM_NORM_LUT=$<IF:$<BOOL:${MCU_GEO_WMM_NORM_LUT}>,1,0>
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
endfunction()

# Compact navigation subset: lossless WMM2025 + derived elements + EGM2008 DCT-15.
add_library(mcu_geo_nav STATIC
    src/wmm2025_lossless.c
    src/mcu_geo_mag_elements.c
    src/egm2008_dct15.c
)
add_library(mcu_geo::nav ALIAS mcu_geo_nav)
mcu_geo_configure_target(mcu_geo_nav)

# Standalone MGT1 compressed WGS84 HAE terrain elevation decoder.
add_library(mcu_geo_terrain STATIC
    src/terrain.c
)
add_library(mcu_geo::terrain ALIAS mcu_geo_terrain)
mcu_geo_configure_target(mcu_geo_terrain)

# Full library containing all WMM2025, EGM2008, and MGT1 terrain decoders.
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
)
add_library(mcu_geo::mcu_geo ALIAS mcu_geo)
mcu_geo_configure_target(mcu_geo)
