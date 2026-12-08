# Contributing to mcu-geo

Thank you for helping. A contribution needs three things, and the maintainers
do the rest:

1. **A clear explanation** in the pull request: what changes, why, and how it
   was checked.
2. **Regression and coverage verification** that fits the change. Library
   sources under `include/` and `src/` are maintained at **100%
   region/line/branch/MC/DC coverage**, strict **MISRA-C:2012**, and
   bidirectional requirements traceability (`@implements` / `@verifies`) via
   `sfwa/qa`.
3. **Documentation** for anything a user can see: the README,
   [`docs/safety_manual.md`](docs/safety_manual.md), or header comments, as
   fits.

The pull request template asks for a one-line changelog entry and what you
think the change does to compatibility. A best guess is fine. The maintainers
classify changes, maintain [CHANGELOG.md](CHANGELOG.md), and cut releases
([RELEASING.md](RELEASING.md)). You do not need to edit the changelog or
choose a version in a normal pull request.

## Build and test

```sh
# Host unit, Makefile, and Python generator tests
python3 tests/test_suite.py --host-only --require-generator-tests

# CMake build and tests (zero-libm default)
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure

# Bare-metal Cortex-M builds and QEMU tests (requires arm-none-eabi-gcc + qemu-system-arm)
python3 tests/test_suite.py --arm-only
```

Every `src/*.c` translation unit must keep zero static mutable RAM (`.data ==
0`, `.bss == 0`), zero heap allocation, and zero undefined symbols on
Cortex-M4F and Cortex-M7 when built with `MCU_GEO_NO_LIBM=1`.

## Numerical and resource changes

If your change can alter any evaluator's output, conservative TAWS clearance
bound, Cortex-M flash/stack footprint, or instruction count, note it in the
pull request along with the measured delta (`make bench`). The maintainers
record numerical and size deltas in the release notes.

## Interfaces

The interfaces covered by the
[compatibility contract](RELEASING.md#the-compatibility-contract) cannot change
incompatibly outside a major release. If your change needs to alter a public
signature or the MGT1 binary tile format incompatibly, open an issue first.
