# sfwa/mcu-geo — Integration & Safety Manual (Pre-Qualification / AC 20-148)

> **Pre-Qualification Notice:** This library is **not** standalone DO-178C certified.
> It is developed with pre-qualification engineering artifacts (requirements traceability,
> coding standards, 100% statement/branch/MC/DC structural coverage, static stack and
> resource bounds, data/control coupling analysis, and SHA-256 configuration indices)
> to reduce the baseline-upgrade effort when integrated into a certified avionics system
> under DO-178C §12.1 / FAA AC 20-148.

## Scope & Pre-Qualification Boundary

`sfwa/mcu-geo` is a self-contained, zero-heap, zero-static-RAM C11 geospatial and
navigation math library designed for resource-constrained 32-bit microcontrollers
(ARM Cortex-M0+/M3/M4F/M7) and host avionics tooling.

The public API is declared in `include/mcu_geo.h` and implemented across 12 independent
translation units under `src/`:

- **WMM2025 geomagnetic field (epoch 2025.0–2030.0):**
  - `src/wmm2025_coarse.c` (`mcu_geo_wmm2025_coarse`)
  - `src/wmm2025_sweet.c` (`mcu_geo_wmm2025_sweet`)
  - `src/wmm2025_lossless.c` (`mcu_geo_wmm2025_lossless`)
  - `src/mcu_geo_mag_elements.c` (`mcu_geo_mag_elements`, `mcu_geo_mag_elements_valid`, `mcu_geo_wmm2025_params_valid`)
- **EGM2008 geoid undulation (HAE ↔ MSL):**
  - `src/egm2008_tiny.c` (`mcu_geo_egm2008_tiny`)
  - `src/egm2008_sh.c` (`mcu_geo_egm2008_sh`)
  - `src/egm2008_dct15.c` (`mcu_geo_egm2008_dct15`)
  - `src/egm2008_dct32.c` (`mcu_geo_egm2008_dct32`)
- **MGT1 compressed WGS84 HAE terrain elevation tiles:**
  - `src/terrain.c` (`mcu_geo_terrain_verify_crc*`, `mcu_geo_terrain_open*`, `mcu_geo_terrain_hae*`, `mcu_geo_terrain_block_max*`, `mcu_geo_terrain_box_max_e7_m`, `mcu_geo_terrain_decode_*`)
- **WGS84 ellipsoid, ECEF/LLA/NED transforms, radii, gravity, and geodesics:**
  - `src/wgs84.c` (`mcu_geo_lla_*`, `mcu_geo_dlon_*`, `mcu_geo_e7/e8/deg*`, `mcu_geo_wrap_*`, `mcu_geo_wgs84_*`)
- **ISA standard atmosphere, barometric altitude / QNH, air density, and compressible airspeed:**
  - `src/isa.c` (`mcu_geo_isa_*`, `mcu_geo_isa76_*`, `mcu_geo_air_density_kg_m3`, `mcu_geo_pow_two_sevenths_m1`, `mcu_geo_airspeed_*`, `mcu_geo_eas_to_tas_mps`, `mcu_geo_tas_to_eas_mps`, `mcu_geo_speed_of_sound_mps`)
- **Pure-integer GNSS / UTC / TAI / GPS-week / civil-date and WMM2025 decimal-year time:**
  - `src/gnss_time.c` (`mcu_geo_days_from_civil`, `mcu_geo_civil_from_days`, `mcu_geo_civil_to_utc_us`, `mcu_geo_gps_to_*`, `mcu_geo_ubx_leap_to_dronecan`, `mcu_geo_gnss_to_utc_us`, `mcu_geo_wmm2025_utc_us_to_decimal_year`)

**Upstream pre-qualification boundary:**
- Upstream provides requirements specifications (`spec/reqs/*.toml`), bidirectional
  traceability (`@implements` / `@verifies` / `rtm.json`), 100% Clang statement/branch/MC/DC
  structural coverage across all 6 compile-time switch configurations, static resource and
  call-graph stack bounds (`resources.json`), data/control coupling analysis (`coupling.json`),
  deactivated-code audit (`do332.json`), MISRA-C:2012 static analysis (`misra.json`), bare-metal
  Cortex-M7 QEMU verification (`target_svr.json`), and a hashed Pre-Qualification Data Package.
- Python helper/generator scripts under `tools/` (e.g. `tools/generate_tables.py`,
  `tools/encode_terrain.py`, `tools/benchmark.py`) are offline development utilities and are
  **outside** the on-device pre-qualification boundary.
- The system integrator owns flight-hardware execution, system-level safety assessment,
  WMM epoch currency management (2025.0–2030.0), terrain database provisioning/integrity
  management, and DO-330 tool qualification or independent review.

## Target Environment & Compiler Constraints

- **Language standard:** ISO/IEC 9899:2011 (C11). C++ callers are supported via `extern "C"`.
- **Mandatory compiler flags for on-device Cortex-M builds:**
  - `-std=c11 -ffreestanding -fno-math-errno -fno-trapping-math`
  - `-ffunction-sections -fdata-sections` (with `-Wl,--gc-sections` at link time)
  - `-Wdouble-promotion -Wall -Wextra -Wshadow -Wundef -Werror`
  - For ARM Cortex-M7 single-precision FPU: `-mcpu=cortex-m7 -mthumb -mfpu=fpv5-sp-d16 -mfloat-abi=hard -O2`
  - For firmware with `CCR.UNALIGN_TRP = 1`: build with `-DMCU_GEO_FAST_UNALIGNED_LE=0` (default)
    and `-mno-unaligned-access`.
- **Recommended production build switches:**
  - `-DMCU_GEO_NO_LIBM=1` (CMake default): eliminates all `<math.h>` / `libm` and `libc` external
    symbol dependencies, using built-in IEEE-754 single-precision approximations and single-instruction
    hardware `vsqrt.f32` / `fsqrt` / `sqrtss` (or software Newton-Raphson with `-DMCU_GEO_NO_HW_SQRT=1`).
  - `-DMCU_GEO_ENABLE_TEST_HOOKS` **MUST NOT** be defined in production flight builds.
- **Architecture & numeric assumptions:**
  - IEEE-754 binary32 (`float`) and two's-complement fixed-width integers (`stdint.h`).
  - MGT1 terrain buffers and windowed storage buffers use little-endian 32-bit word layout.
  - Zero double-precision floating-point arithmetic is used in library code (verified via the
    `no-double-softfloat` symbol profile on Cortex-M7).

## Execution, Concurrency & Timing Assumptions

- **Zero mutable global/static state:** Every library translation unit has `.data == 0` and
  `.bss == 0` (enforced by `[resources]` and `[coupling] forbid_mutable_globals = true`).
- **Reentrancy & thread/ISR safety:**
  - All stateless evaluators (WMM2025, EGM2008, WGS84, ISA, GNSS time, and memory-mapped
    MGT1 terrain queries where `tile->read_fn == NULL`) are fully reentrant and safe for
    concurrent calls across threads or ISRs provided output structs are not aliased.
  - **Windowed MGT1 terrain handles (`read_fn != NULL`)** mutate their caller-owned
    `win_buf` scratch cache on reads and are therefore **not** concurrently reentrant on the
    same `mcu_geo_terrain_t` / `win_buf` instance. Each concurrent task must own an
    independent handle and `win_buf`, or serialize access externally.
- **Deterministic bounded execution:** All loops have static compile-time or header-validated
  finite upper bounds. Zero recursion exists anywhere in the call graph (`forbid_recursion = true`).
- **Time-source assumptions:**
  - `mcu_geo_wmm2025_utc_us_to_decimal_year()` expects Unix UTC microseconds since
    1970-01-01T00:00:00Z, clamps out-of-range timestamps to `[2025.0, 2030.0]`, and returns
    `MCU_GEO_WMM2025_FALLBACK_YEAR` (`2026.0f`) when `utc_us == 0`.
  - Callers supplying GNSS timestamps must provide valid leap-second metadata per UBX or
    DroneCAN Fix2 conventions before relying on UTC conversions.
  - `mcu_geo_civil_to_utc_us()` returns `0` for a date or time that does not exist, such as
    31 April, but accepts second 60 in any minute. A UTC time of `0` means "no time" in all of
    these functions.

## Memory & Resource Guarantees

- **Heap policy:** **Zero dynamic allocation** (`malloc`, `calloc`, `realloc`, `free`, `_sbrk`, etc.
  are forbidden and enforced via `forbidden_profiles = ["zero-heap", "no-double-softfloat", "no-libm"]`).
- **Static RAM policy:** **0 bytes** `.data`, **0 bytes** `.bss`, **0 bytes** `.noinit`
  (enforced via `max_data_bytes = 0`, `max_bss_bytes = 0`, `max_ram_bytes = 0`).
- **Static stack and call-graph bounds (`-fstack-usage -fcallgraph-info=su`):**
  - Zero dynamic stack allocations / VLAs (`forbid_dynamic_stack = true`) and zero recursion
    (`forbid_recursion = true`).
  - Exact per-function frame sizes, worst-case static call-path stack depth, and allocatable
    ELF Flash/RAM totals are captured in `resources.json` / `resources.md` on every build.
  - **External callback stack contract (`[resources.external_stack_bounds]` & `[resources.indirect_call_targets]`):**
    In windowed MGT1 reader mode, `terrain_read_chk` (and its inlined caller
    `terrain_next_block`),
    `terrain_win_peek25`, `terrain_open_reader_common`, and `mcu_geo_terrain_verify_crc_reader`
    invoke the caller-supplied `mcu_geo_terrain_read_fn` callback. The integrator **MUST** ensure that
    any registered `mcu_geo_terrain_read_fn` implementation uses at most **256 bytes** of
    worst-case call-path stack (or re-verify the system call-path stack budget with the
    actual callback stack usage).
  - Bare-metal Cortex-M7 QEMU execution (`target_svr.json`) additionally measures the runtime
    stack high-water mark via `0xA5A5A5A5` stack painting with `DIV_0_TRP=1` and `UNALIGN_TRP=1`.

## Input Validation & Defensive Preconditions

- **Pointer preconditions:**
  - Terrain public APIs (`mcu_geo_terrain_*`) explicitly check for `NULL` pointers, misaligned
    buffers (`((uintptr_t)buf & 3U) != 0U`), undersized buffers/windows, invalid header fields,
    and corrupted bitstreams, returning `false` on any violation.
  - The ISA-76 functions require non-NULL, distinct output objects. The optional
    offsets pointer may be NULL for standard conditions.
  - Pointer output parameters on WMM2025 (`out`), magnetic elements (`field`, `out`), WGS84
    (`p`, `lla`, `origin`, `out`, `rm_out`, `rn_out`, `lat2_e7_out`, `lon2_e7_out`, `out_xyz`),
    and GNSS time (`year_out`, `month_out`, `day_out`, `utc_us_out`) **MUST** be non-NULL
    (except `bearing_deg_out` in `mcu_geo_wgs84_distance_bearing_e7`, which may be `NULL`).
- **Numeric domain handling:**
  - Non-finite (`NaN`/`Inf`) and out-of-range inputs are handled defensively in validation,
    ISA, WGS84 conversion/wrapping/destination, and terrain float wrappers; callers should
    check `mcu_geo_wmm2025_params_valid()` and `mcu_geo_mag_elements_valid()` before using
    WMM2025 outputs for heading/navigation solutions (especially inside the polar blackout zone
    `H < 2000 nT` or caution zone `H < 6000 nT`).
  - The WMM2025 models, the EGM2008 models and `mcu_geo_wgs84_radii_m` clamp the latitude to
    [-90, 90] deg and return NaN for a NaN latitude, so a bad latitude shows in the result. A NaN
    or infinite longitude counts as 0 and does not show.
  - `mcu_geo_wgs84_distance_bearing_e7` loses accuracy near the antipode of the first point: the
    bearing error reaches about 4 deg 150 km from it, 15 deg 75 km from it and 90 deg close in, and
    the distance error 23 km. Callers should not steer by that bearing within 200 km of the
    antipode.
  - `mcu_geo_wgs84_destination_e7` returns the start point for a non-finite input or a distance
    beyond 1e9 m (25 laps of the Earth). It reports no error, so callers that could pass one should
    check first.
  - `mcu_geo_wgs84_ecef_q10_offset_ned_m` returns a point outside the ECEF shell for an NED offset
    that is not finite or ends far from the Earth; `mcu_geo_wgs84_is_ecef_q10()` rejects that point.
    `mcu_geo_wgs84_lla_e8_offset_ned_m` returns latitude, longitude and height 0 for such an offset,
    which looks like a real place, so callers that could pass one should check first.
  - Untrusted or removable-storage MGT1 terrain tiles **MUST** be verified with
    `mcu_geo_terrain_verify_crc()` or `mcu_geo_terrain_verify_crc_reader()` at mount/provisioning
    time before trusting O(1) point or TAWS block-max queries.
  - For windowed MGT1 tiles, `win_buf` must be 4-byte aligned, at least
    `MCU_GEO_TERRAIN_MIN_WINDOW_BYTES` (64 B), dedicated exclusively to one handle, and valid
    for the entire lifetime of that `mcu_geo_terrain_t`.

## Known Limitations, Deviations & Open Problem Reports

- **MISRA-C:2012 static analysis:**
  - Enforced in `strict` mode (0 undeviated findings permitted); all 9 audited Required/Advisory
    deviations (`DEV-MISRA-001`–`DEV-MISRA-010`; 008 is retired, 0 Mandatory deviations) are tracked with
    rationale, mitigation, and sign-off in `docs/misra_deviations.toml` with
    `fail_on_stale_deviations = true`.
  - Open-source `cppcheck --addon=misra` checks a subset of MISRA C:2012 rules (~131 rules,
    0 directives) and caps DO-178C `A-5.4` at `PARTIAL`; full `A-5.4` credit requires a
    dedicated MISRA C:2012 checker emitting SARIF 2.1.0 / JSON (`external-c2012`) or formal
    manual code review.
- **Structural coverage policy:**
  - Statement (region/line), decision/branch, and MC/DC coverage are measured under Clang
    (`-fcoverage-mcdc`) using `per-instantiation-v2` counting rules across all 6 build-switch
    configurations (`no-libm`, `libm`, `no-libm-fast-le`, `no-libm-soft-sqrt`, `no-libm-wmm-lut`,
    `no-libm-soft-ctz`), requiring 100.00% (`missed == 0`) on every metric.
  - All compile-time `#if`/`#ifdef` switches and platform guards are documented and audited
    in `docs/deactivated_code.toml` per DO-178C §6.4.4.3.d.
- **Model validity & numerical bounds:**
  - WMM2025 tables are valid strictly for epoch **2025.0–2030.0** and HAE **-1 km to +850 km**.
  - The three-layer `mcu_geo_isa76_*` model clamps geometric altitude to
    **−2,000 to 32,000 m**, temperature offset to **±50 K** and adjusted
    sea-level pressure to **50–120 kPa**. It uses a 6,356,766 m geopotential
    radius. The caller supplies altitude in the intended vertical datum.
    A WGS84 ellipsoid height may require a geoid correction first.
  - The two-layer and the three-layer model both use g₀ = 9.80665 m/s² and the ICAO gas constant
    287.05287 J/(kg·K). The 1976 standard implies 287.05307, so the three-layer pressure is
    lower than its tables by 1.1 ppm at 11 km and 3.4 ppm at 32 km. Float32 rounding adds up to
    2 ppm. The two-layer model holds its 500 km pressure and density above that altitude, so
    they never reach zero.
  - State evaluation and state bounds replace each nonfinite input with zero
    before clamping. Log-density derivatives use the lower layer at each
    transition and return zero outside the altitude domain or for nonfinite
    altitude. Gradient bounds include both sides of a transition and all
    clamped tails in the interval. A nonfinite endpoint requests the full
    gradient range including zero. Offsets are constant over each interval.
  - Bounds include float32 margins of 2 ppm for temperature and sound speed,
    5 ppm for pressure and density, and 10 ppm for nonzero gradient limits.
    They enclose model outputs. Account separately for atmospheric variability,
    altitude errors and uncertainty in the day offsets.
  - For the local WGS84 tangent approximation, supply finite metre offsets
    within the local frame. The nominal correction uses the mean Earth radius.
    The upper bound uses the minimum surface curvature radius `a(1−e²)`.
    It bounds only the quadratic term at the ellipsoid surface. Bound
    higher-order terms, height dependence and quantisation separately or use
    the direct inverse when actual ellipsoid height is required.
  - ISA pressure-to-altitude (`mcu_geo_isa_pressure_to_alt_m`) models the ISA troposphere
    (`5 kPa < static_pa < 150 kPa`, `50 kPa < ref_pa < 120 kPa`); above 11 km use
    `mcu_geo_isa_pressure_pa` / `mcu_geo_isa_density_ratio`.
  - Compressible airspeed (`mcu_geo_airspeed_tas_mps`) uses the subsonic Saint-Venant
    isentropic relation (valid for Mach < 1).
  - `mcu_geo_airspeed_variance_mps2` returns 1000 (m/s)², its largest value, if the
    differential-pressure variance is NaN or infinite. Zero and negative values count as
    0.25 Pa², which gives a small airspeed variance, so do not pass 0 for an unknown variance.
    A static pressure or temperature variance that is NaN or infinite counts as zero.
  - Open Problem Reports are captured in the QDP `OPR.json` / `OPR.md` snapshot from GitHub Issues.

## Integrator Verification Responsibilities

- Execute requirements-based verification (normal-range and robustness tests) on the flight
  target processor under the exact flight compiler flags and linker script (DO-178C §6.4.3).
- Verify system-level requirements allocation from aircraft/system HLRs down to `sfwa/mcu-geo`
  component HLRs/LLRs (`spec/reqs/*.toml`) and perform independent requirements, design, and
  code reviews as required by the system DAL.
- Verify whole-image Flash/RAM footprint, WCET, and call-path stack depth (including any
  integrator-supplied `mcu_geo_terrain_read_fn` callback) on the linked flight binary.
- Perform Level A source-to-object-code verification (DO-178C §6.4.4.2.b) where applicable.
- Qualify verification tools per DO-330 (TQL-5) or perform independent manual verification of
  tool outputs; produce PSAC, SAS, SCI, and independent SQA records.
