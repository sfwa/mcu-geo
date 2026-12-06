# Generates Clang source-based code coverage reports (including MC/DC) for sfwa/mcu-geo.
# Invoked by the CMake `coverage` target when MCU_GEO_COVERAGE=ON.

foreach(_var IN ITEMS RUNNER SOURCE_DIR OUT_DIR LLVM_PROFDATA LLVM_COV)
    if(NOT DEFINED ${_var} OR "${${_var}}" STREQUAL "")
        message(FATAL_ERROR "run_coverage.cmake: missing required -D${_var}=...")
    endif()
endforeach()

if(NOT DEFINED PROJECT_TITLE OR "${PROJECT_TITLE}" STREQUAL "")
    set(PROJECT_TITLE "sfwa/mcu-geo")
endif()

set(_profraw_dir "${OUT_DIR}/profraw")
set(_profraw_file "${_profraw_dir}/mcu_geo.profraw")
set(_profdata_file "${OUT_DIR}/coverage.profdata")
set(_html_dir "${OUT_DIR}/html")

file(REMOVE_RECURSE "${_profraw_dir}" "${_html_dir}")
file(MAKE_DIRECTORY "${_profraw_dir}")

# 1. Execute the test runner to collect raw profile counters.
execute_process(
    COMMAND "${CMAKE_COMMAND}" -E env "LLVM_PROFILE_FILE=${_profraw_file}" "${RUNNER}"
    RESULT_VARIABLE _rc
)
if(NOT _rc EQUAL 0)
    message(FATAL_ERROR "Coverage test runner failed with exit code ${_rc}")
endif()

if(NOT EXISTS "${_profraw_file}")
    message(FATAL_ERROR "Expected raw profile data not created: ${_profraw_file}")
endif()

# 2. Index raw profile data.
execute_process(
    COMMAND "${LLVM_PROFDATA}" merge -sparse "${_profraw_file}" -o "${_profdata_file}"
    RESULT_VARIABLE _rc
)
if(NOT _rc EQUAL 0)
    message(FATAL_ERROR "llvm-profdata merge failed with exit code ${_rc}")
endif()

# 3. Collect library sources and implementation headers in deterministic alphabetical order.
file(GLOB _cov_files
    "${SOURCE_DIR}/src/*.c"
    "${SOURCE_DIR}/src/*.h"
)
list(SORT _cov_files)
if(NOT _cov_files)
    message(FATAL_ERROR "No library source/header files found under ${SOURCE_DIR}/src")
endif()

set(_report_flags --show-branch-summary)
set(_show_flags --show-line-counts-or-regions --show-branches=count --show-branch-summary)
if(MCDC)
    list(APPEND _report_flags --show-mcdc-summary)
    list(APPEND _show_flags --show-mcdc --show-mcdc-summary)
endif()

set(_demangle_flags "")
if(DEFINED CXXFILT AND NOT "${CXXFILT}" STREQUAL "" AND EXISTS "${CXXFILT}")
    list(APPEND _demangle_flags "-Xdemangler=${CXXFILT}")
endif()

# 4. File summary report (printed to stdout and saved to report.txt; fail on any llvm-cov warning).
execute_process(
    COMMAND "${LLVM_COV}" report
        "-instr-profile=${_profdata_file}"
        ${_report_flags}
        "${RUNNER}"
        --
        ${_cov_files}
    OUTPUT_VARIABLE _report_out
    ERROR_VARIABLE _report_err
    RESULT_VARIABLE _rc
)
if(NOT _rc EQUAL 0)
    message(FATAL_ERROR "llvm-cov report failed (exit ${_rc}):\n${_report_err}")
endif()
if(NOT "${_report_err}" STREQUAL "")
    message(FATAL_ERROR "llvm-cov report emitted warnings:\n${_report_err}")
endif()
file(WRITE "${OUT_DIR}/report.txt" "${_report_out}")
message(STATUS "\n${_report_out}")

# 5. Per-function summary report (saved to functions.txt).
execute_process(
    COMMAND "${LLVM_COV}" report
        "-instr-profile=${_profdata_file}"
        --show-functions
        ${_report_flags}
        ${_demangle_flags}
        "${RUNNER}"
        --
        ${_cov_files}
    OUTPUT_VARIABLE _fn_out
    ERROR_VARIABLE _fn_err
    RESULT_VARIABLE _rc
)
if(NOT _rc EQUAL 0)
    message(FATAL_ERROR "llvm-cov report --show-functions failed (exit ${_rc}):\n${_fn_err}")
endif()
if(NOT "${_fn_err}" STREQUAL "")
    message(FATAL_ERROR "llvm-cov report --show-functions emitted warnings:\n${_fn_err}")
endif()
file(WRITE "${OUT_DIR}/functions.txt" "${_fn_out}")

# 6. Machine-readable summary JSON and full coverage JSON export.
execute_process(
    COMMAND "${LLVM_COV}" export
        -format=text
        --summary-only
        "-instr-profile=${_profdata_file}"
        "${RUNNER}"
        --
        ${_cov_files}
    OUTPUT_FILE "${OUT_DIR}/summary.json"
    ERROR_VARIABLE _exp_sum_err
    RESULT_VARIABLE _rc
)
if(NOT _rc EQUAL 0)
    message(FATAL_ERROR "llvm-cov export --summary-only failed (exit ${_rc}):\n${_exp_sum_err}")
endif()
if(NOT "${_exp_sum_err}" STREQUAL "")
    message(FATAL_ERROR "llvm-cov export --summary-only emitted warnings:\n${_exp_sum_err}")
endif()

execute_process(
    COMMAND "${LLVM_COV}" export
        -format=text
        "-instr-profile=${_profdata_file}"
        "${RUNNER}"
        --
        ${_cov_files}
    OUTPUT_FILE "${OUT_DIR}/coverage.json"
    ERROR_VARIABLE _exp_err
    RESULT_VARIABLE _rc
)
if(NOT _rc EQUAL 0)
    message(FATAL_ERROR "llvm-cov export failed (exit ${_rc}):\n${_exp_err}")
endif()
if(NOT "${_exp_err}" STREQUAL "")
    message(FATAL_ERROR "llvm-cov export emitted warnings:\n${_exp_err}")
endif()

# 7. Annotated text report (line counts, branches, and MC/DC truth tables).
execute_process(
    COMMAND "${LLVM_COV}" show
        -format=text
        --use-color=false
        "-instr-profile=${_profdata_file}"
        ${_show_flags}
        ${_demangle_flags}
        "${RUNNER}"
        --
        ${_cov_files}
    OUTPUT_FILE "${OUT_DIR}/mcdc.txt"
    ERROR_VARIABLE _show_err
    RESULT_VARIABLE _rc
)
if(NOT _rc EQUAL 0)
    message(FATAL_ERROR "llvm-cov show (text) failed (exit ${_rc}):\n${_show_err}")
endif()
if(NOT "${_show_err}" STREQUAL "")
    message(FATAL_ERROR "llvm-cov show (text) emitted warnings:\n${_show_err}")
endif()

# 8. Interactive HTML report (unless -DNO_HTML=ON).
if(NOT NO_HTML)
    file(MAKE_DIRECTORY "${_html_dir}")
    execute_process(
        COMMAND "${LLVM_COV}" show
            -format=html
            "-output-dir=${_html_dir}"
            "-project-title=${PROJECT_TITLE}"
            "-instr-profile=${_profdata_file}"
            ${_show_flags}
            ${_demangle_flags}
            "${RUNNER}"
            --
            ${_cov_files}
        ERROR_VARIABLE _html_err
        RESULT_VARIABLE _rc
    )
    if(NOT _rc EQUAL 0)
        message(FATAL_ERROR "llvm-cov show (html) failed (exit ${_rc}):\n${_html_err}")
    endif()
    if(NOT "${_html_err}" STREQUAL "")
        message(FATAL_ERROR "llvm-cov show (html) emitted warnings:\n${_html_err}")
    endif()
endif()

message(STATUS "Coverage outputs written to ${OUT_DIR}:")
message(STATUS "  Summary table : ${OUT_DIR}/report.txt")
message(STATUS "  Functions     : ${OUT_DIR}/functions.txt")
message(STATUS "  Summary JSON  : ${OUT_DIR}/summary.json")
message(STATUS "  Full JSON     : ${OUT_DIR}/coverage.json")
message(STATUS "  MC/DC text    : ${OUT_DIR}/mcdc.txt")
if(NOT NO_HTML)
    message(STATUS "  HTML report   : ${_html_dir}/index.html")
endif()
