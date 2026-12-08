cmake_minimum_required(VERSION 3.16)
project(mcu_geo_consumer LANGUAGES C)

add_subdirectory(../.. mcu_geo)

add_executable(consumer_full main.c)
target_link_libraries(consumer_full PRIVATE mcu_geo::mcu_geo)

add_executable(consumer_nav main.c)
target_link_libraries(consumer_nav PRIVATE mcu_geo::nav)

enable_testing()
add_test(NAME consumer_full COMMAND consumer_full)
add_test(NAME consumer_nav COMMAND consumer_nav)
