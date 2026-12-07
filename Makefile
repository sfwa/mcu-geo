# sfwa/mcu-geo.  make | make NO_LIBM=1 | make config-lib | make arm | make test | make coverage | make bench
CC ?= cc
PYTHON ?= python3
TOOLCHAIN ?= $(wildcard $(CURDIR)/../.toolchains/arm-none-eabi/bin)
CROSS ?= $(if $(TOOLCHAIN),$(TOOLCHAIN)/,)arm-none-eabi-
ARM_CC := $(CROSS)gcc
ARM_AR := $(CROSS)ar
ARM_SIZE := $(CROSS)size

NO_LIBM ?= 0
NO_HW_SQRT ?= 0
FAST_UNALIGNED_LE ?= 0
WMM_NORM_LUT ?= 0
NO_BUILTIN_CTZ ?= 0
COVERAGE ?= 0
COVERAGE_MCDC ?= 1
OPT ?= $(if $(filter 1,$(COVERAGE)),-O0 -g,-Oz)
BUILD ?= build/host
COVERAGE_BUILD ?= build/coverage
COVERAGE_CC ?= clang
COVERAGE_ARGS ?=
WMM ?=
EGM2008 ?=

MODEL_CFLAGS := -Iinclude \
	-DMCU_GEO_NO_LIBM=$(NO_LIBM) \
	-DMCU_GEO_NO_HW_SQRT=$(NO_HW_SQRT) \
	-DMCU_GEO_FAST_UNALIGNED_LE=$(FAST_UNALIGNED_LE) \
	-DMCU_GEO_WMM_NORM_LUT=$(WMM_NORM_LUT) \
	-DMCU_GEO_NO_BUILTIN_CTZ=$(NO_BUILTIN_CTZ)

COVERAGE_CFLAGS := $(if $(filter 1,$(COVERAGE)),-fprofile-instr-generate -fcoverage-mapping$(if $(filter 1,$(COVERAGE_MCDC)), -fcoverage-mcdc,),)

COMMON_CFLAGS := -std=c11 -Wall -Wextra -Wshadow -Wundef \
	-Wconversion -Wno-sign-conversion -Wdouble-promotion -Werror \
	-ffunction-sections -fdata-sections -fno-math-errno -fno-trapping-math

CFLAGS ?= $(OPT) $(COMMON_CFLAGS)
EFFECTIVE_HOST_CFLAGS := $(MODEL_CFLAGS)$(if $(COVERAGE_CFLAGS), $(COVERAGE_CFLAGS),) $(CFLAGS) $(EXTRA_CFLAGS)

ARM_CPU ?= cortex-m7
ARM_FPU ?= fpv5-sp-d16
ARM_FLOAT_ABI ?= hard
ARM_FPU_FLAG := $(if $(ARM_FPU),-mfpu=$(ARM_FPU),)
ARM_TARGET_CFLAGS := -mcpu=$(ARM_CPU) -mthumb $(ARM_FPU_FLAG) -mfloat-abi=$(ARM_FLOAT_ABI)
ARM_CFLAGS ?= $(OPT) $(COMMON_CFLAGS)
EFFECTIVE_ARM_CFLAGS := $(ARM_TARGET_CFLAGS) $(MODEL_CFLAGS) $(ARM_CFLAGS) $(EXTRA_CFLAGS)

DATA_ARGS := $(if $(WMM),--wmm "$(WMM)") $(if $(EGM2008),--egm2008 "$(EGM2008)")

SRCS := \
	src/mcu_geo_mag_elements.c \
	src/wmm2025_coarse.c \
	src/wmm2025_sweet.c \
	src/wmm2025_lossless.c \
	src/egm2008_tiny.c \
	src/egm2008_sh.c \
	src/egm2008_dct15.c \
	src/egm2008_dct32.c \
	src/terrain.c \
	src/wgs84.c \
	src/isa.c \
	src/gnss_time.c

# Hash (compiler, model defs, flags) literally via single-quote escaping without $(strip ...)
# so quotes, repeated spaces inside quoted names, and shell metacharacters stay distinct.
SQUOTE := '
ESC_SQUOTE := '\''

HOST_FLAGS_SIG := $(CC)|$(EFFECTIVE_HOST_CFLAGS)
HOST_CFG_ID := $(shell printf '%s' '$(subst $(SQUOTE),$(ESC_SQUOTE),$(HOST_FLAGS_SIG))' | cksum | awk '{print $$1"-"$$2}')
HOST_CFG_DIR := $(BUILD)/cfg-$(HOST_CFG_ID)
HOST_CFG_LIB := $(HOST_CFG_DIR)/libmcu_geo.a
OBJS := $(patsubst src/%.c,$(HOST_CFG_DIR)/%.o,$(SRCS))
DEPS := $(OBJS:.o=.d)

ARM_BUILD ?= build/$(ARM_CPU)
ARM_FLAGS_SIG := $(ARM_CC)|$(EFFECTIVE_ARM_CFLAGS)
ARM_CFG_ID := $(shell printf '%s' '$(subst $(SQUOTE),$(ESC_SQUOTE),$(ARM_FLAGS_SIG))' | cksum | awk '{print $$1"-"$$2}')
ARM_CFG_DIR := $(ARM_BUILD)/cfg-$(ARM_CFG_ID)
ARM_CFG_LIB := $(ARM_CFG_DIR)/libmcu_geo.a
ARM_OBJS := $(patsubst src/%.c,$(ARM_CFG_DIR)/%.o,$(SRCS))
ARM_DEPS := $(ARM_OBJS:.o=.d)

.PHONY: all config-lib publish-host arm arm-config-lib publish-arm \
	print-config-lib print-arm-config-lib test coverage bench generate clean

all: $(BUILD)/libmcu_geo.a

config-lib: $(HOST_CFG_LIB)

print-config-lib:
	@printf '%s\n' '$(HOST_CFG_LIB)'

$(HOST_CFG_DIR)/%.o: src/%.c
	@mkdir -p $(@D)
	$(CC) $(EFFECTIVE_HOST_CFLAGS) -MMD -MP -MF $(@:.o=.d).tmp.$$$$ -MT $@ -c $< -o $@.tmp.$$$$ && \
	  mv -f $(@:.o=.d).tmp.$$$$ $(@:.o=.d) && mv -f $@.tmp.$$$$ $@

$(HOST_CFG_LIB): $(OBJS)
	@mkdir -p $(@D)
	@tmp="$@.tmp.$$$$"; rm -f "$$tmp" && $(AR) rcs "$$tmp" $(OBJS) && mv -f "$$tmp" "$@"

publish-host: $(HOST_CFG_LIB)
	@$(PYTHON) tools/publish_archive.py '$(subst $(SQUOTE),$(ESC_SQUOTE),$(BUILD))' '$(subst $(SQUOTE),$(ESC_SQUOTE),$(HOST_CFG_LIB))' '$(HOST_CFG_ID)'

$(BUILD)/libmcu_geo.a: publish-host

arm: $(ARM_BUILD)/libmcu_geo.a
	@$(ARM_SIZE) $(ARM_OBJS)

arm-config-lib: $(ARM_CFG_LIB)
	@$(ARM_SIZE) $(ARM_OBJS)

print-arm-config-lib:
	@printf '%s\n' '$(ARM_CFG_LIB)'

$(ARM_CFG_DIR)/%.o: src/%.c
	@mkdir -p $(@D)
	$(ARM_CC) $(EFFECTIVE_ARM_CFLAGS) -MMD -MP -MF $(@:.o=.d).tmp.$$$$ -MT $@ -c $< -o $@.tmp.$$$$ && \
	  mv -f $(@:.o=.d).tmp.$$$$ $(@:.o=.d) && mv -f $@.tmp.$$$$ $@

$(ARM_CFG_LIB): $(ARM_OBJS)
	@mkdir -p $(@D)
	@tmp="$@.tmp.$$$$"; rm -f "$$tmp" && $(ARM_AR) rcs "$$tmp" $(ARM_OBJS) && mv -f "$$tmp" "$@"

publish-arm: $(ARM_CFG_LIB)
	@$(PYTHON) tools/publish_archive.py '$(subst $(SQUOTE),$(ESC_SQUOTE),$(ARM_BUILD))' '$(subst $(SQUOTE),$(ESC_SQUOTE),$(ARM_CFG_LIB))' '$(ARM_CFG_ID)'

$(ARM_BUILD)/libmcu_geo.a: publish-arm

test:
	$(PYTHON) tests/test_suite.py

coverage:
	$(PYTHON) tools/coverage.py --cc "$(COVERAGE_CC)" --out-dir "$(COVERAGE_BUILD)" $(COVERAGE_ARGS)

bench:
	$(PYTHON) tools/benchmark.py $(DATA_ARGS)

generate:
	$(PYTHON) tools/generate_tables.py $(DATA_ARGS)

clean:
	rm -rf build

-include $(DEPS)
-include $(ARM_DEPS)
