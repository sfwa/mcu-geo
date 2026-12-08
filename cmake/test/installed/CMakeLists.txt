cmake_minimum_required(VERSION 3.16)
project(mcu_geo_installed_consumer LANGUAGES C)

find_package(mcu_geo REQUIRED CONFIG)

if(mcu_geo_VERSION_PRERELEASE STREQUAL "")
    find_package(mcu_geo ${mcu_geo_VERSION_MAJOR}.${mcu_geo_VERSION_MINOR} REQUIRED CONFIG)
else()
    # A pre-release must not satisfy a request for its own release version.
    find_package(mcu_geo ${mcu_geo_VERSION} QUIET CONFIG)
    if(mcu_geo_FOUND)
        message(FATAL_ERROR "Pre-release ${mcu_geo_VERSION}-${mcu_geo_VERSION_PRERELEASE} must not satisfy find_package(mcu_geo ${mcu_geo_VERSION})")
    endif()
    find_package(mcu_geo REQUIRED CONFIG)
endif()

add_executable(consumer_installed ../main.c)
target_link_libraries(consumer_installed PRIVATE mcu_geo::mcu_geo)

add_executable(consumer_installed_nav ../main.c)
target_link_libraries(consumer_installed_nav PRIVATE mcu_geo::nav)

enable_testing()
add_test(NAME consumer_installed COMMAND consumer_installed)
add_test(NAME consumer_installed_nav COMMAND consumer_installed_nav)
