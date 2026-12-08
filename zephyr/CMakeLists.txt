# SPDX-License-Identifier: MIT

if(CONFIG_SFWA_MCU_GEO)
    zephyr_include_directories(../include)
    zephyr_library_named(sfwa_mcu_geo)
    zephyr_library_include_directories(../src)

    zephyr_library_sources_ifdef(CONFIG_SFWA_MCU_GEO_WMM2025_COARSE ../src/wmm2025_coarse.c)
    zephyr_library_sources_ifdef(CONFIG_SFWA_MCU_GEO_WMM2025_SWEET ../src/wmm2025_sweet.c)
    zephyr_library_sources_ifdef(CONFIG_SFWA_MCU_GEO_WMM2025_LOSSLESS ../src/wmm2025_lossless.c)
    zephyr_library_sources_ifdef(CONFIG_SFWA_MCU_GEO_MAG_ELEMENTS ../src/mcu_geo_mag_elements.c)
    zephyr_library_sources_ifdef(CONFIG_SFWA_MCU_GEO_EGM2008_TINY ../src/egm2008_tiny.c)
    zephyr_library_sources_ifdef(CONFIG_SFWA_MCU_GEO_EGM2008_SH ../src/egm2008_sh.c)
    zephyr_library_sources_ifdef(CONFIG_SFWA_MCU_GEO_EGM2008_DCT15 ../src/egm2008_dct15.c)
    zephyr_library_sources_ifdef(CONFIG_SFWA_MCU_GEO_EGM2008_DCT32 ../src/egm2008_dct32.c)
    zephyr_library_sources_ifdef(CONFIG_SFWA_MCU_GEO_TERRAIN ../src/terrain.c)
    zephyr_library_sources_ifdef(CONFIG_SFWA_MCU_GEO_WGS84 ../src/wgs84.c)
    zephyr_library_sources_ifdef(CONFIG_SFWA_MCU_GEO_ISA ../src/isa.c)
    zephyr_library_sources_ifdef(CONFIG_SFWA_MCU_GEO_GNSS_TIME ../src/gnss_time.c)

    zephyr_library_compile_definitions(
        MCU_GEO_NO_LIBM=$<IF:$<BOOL:${CONFIG_SFWA_MCU_GEO_NO_LIBM}>,1,0>
        MCU_GEO_NO_HW_SQRT=$<IF:$<BOOL:${CONFIG_SFWA_MCU_GEO_NO_HW_SQRT}>,1,0>
        MCU_GEO_FAST_UNALIGNED_LE=$<IF:$<BOOL:${CONFIG_SFWA_MCU_GEO_FAST_UNALIGNED_LE}>,1,0>
        MCU_GEO_WMM_NORM_LUT=$<IF:$<BOOL:${CONFIG_SFWA_MCU_GEO_WMM_NORM_LUT}>,1,0>
        MCU_GEO_NO_BUILTIN_CTZ=$<IF:$<BOOL:${CONFIG_SFWA_MCU_GEO_NO_BUILTIN_CTZ}>,1,0>
    )
    zephyr_library_compile_options(-fno-math-errno -fno-trapping-math)
endif()
