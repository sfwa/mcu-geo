## What and why

<!-- What does this change, why, and how did you check it? -->

## Changelog entry

<!--
One line for CHANGELOG.md, written for a user of the library, or "None" for a
change no user can see (tests, CI, internal refactoring). The maintainers
edit and place it.
-->

## Compatibility

<!--
Your best guess; the maintainers make the final classification
(RELEASING.md). Tick one.
-->

- [ ] No user-visible change
- [ ] Compatible fix or improvement (patch)
- [ ] Compatible addition or deprecation (minor)
- [ ] Needs downstream code or tile-format adaptation (major)

Can this move any evaluator output (WMM2025, EGM2008, MGT1 terrain, WGS84,
ISA/airspeed, or GNSS time), or change Cortex-M flash/stack/instruction
figures? If so, which models and configurations are affected, by how much,
and how was it checked?

<!-- "No", or the details. -->

## Checks

- [ ] Host and ARM tests pass (`python3 tests/test_suite.py`)
- [ ] `sfwa/qa` gates pass (100% MC/DC coverage, strict MISRA-C:2012, traceability, Cortex-M7 QEMU)
- [ ] User-visible changes are documented (README, `docs/safety_manual.md`, or header comments)
