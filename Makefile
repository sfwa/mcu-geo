# sfwa/mcu-geo.  make | make NO_LIBM=1 | make arm | make test | make bench
CC ?= cc
PYTHON ?= python3
TOOLCHAIN ?= $(wildcard $(CURDIR)/../.toolchains/arm-none-eabi/bin)
CROSS ?= $(if $(TOOLCHAIN),$(TOOLCHAIN)/,)arm-none-eabi-
ARM_CC := $(CROSS)gcc
ARM_AR := $(CROSS)ar
ARM_SIZE := $(CROSS)size

NO_LIBM ?= 0
NO_HW_SQRT ?= 0
OPT ?= -Oz
BUILD ?= build/host
WMM ?=
EGM2008 ?=

COMMON_CFLAGS := -std=c11 -Iinclude -Wall -Wextra -Wshadow -Wundef \
	-Wconversion -Wno-sign-conversion -Wdouble-promotion -Werror \
	-ffunction-sections -fdata-sections -fno-math-errno -fno-trapping-math \
	-MMD -MP -DMCU_GEO_NO_LIBM=$(NO_LIBM) -DMCU_GEO_NO_HW_SQRT=$(NO_HW_SQRT)

CFLAGS := $(OPT) $(COMMON_CFLAGS) $(EXTRA_CFLAGS)

ARM_CPU ?= cortex-m7
ARM_FPU ?= fpv5-sp-d16
ARM_FLOAT_ABI ?= hard
ARM_FPU_FLAG := $(if $(ARM_FPU),-mfpu=$(ARM_FPU),)
ARM_CFLAGS := -mcpu=$(ARM_CPU) -mthumb $(ARM_FPU_FLAG) -mfloat-abi=$(ARM_FLOAT_ABI) \
	$(OPT) $(COMMON_CFLAGS) $(EXTRA_CFLAGS)

DATA_ARGS := $(if $(WMM),--wmm "$(WMM)") $(if $(EGM2008),--egm2008 "$(EGM2008)")

SRCS := \
	src/mcu_geo_mag_elements.c \
	src/wmm2025_coarse.c \
	src/wmm2025_sweet.c \
	src/wmm2025_lossless.c \
	src/egm2008_tiny.c \
	src/egm2008_sh.c \
	src/egm2008_dct15.c \
	src/egm2008_dct32.c

OBJS := $(patsubst src/%.c,$(BUILD)/%.o,$(SRCS))
DEPS := $(OBJS:.o=.d)
HOST_FLAGS_STAMP := $(BUILD)/.flags
HOST_FLAGS_SIG := $(strip $(CC) $(CFLAGS))
HOST_FLAGS_OLD := $(strip $(shell cat $(HOST_FLAGS_STAMP) 2>/dev/null))
ifneq ($(HOST_FLAGS_OLD),$(HOST_FLAGS_SIG))
HOST_FLAGS_REBUILD := FORCE
endif

ARM_BUILD := build/$(ARM_CPU)
ARM_OBJS := $(patsubst src/%.c,$(ARM_BUILD)/%.o,$(SRCS))
ARM_DEPS := $(ARM_OBJS:.o=.d)
ARM_FLAGS_STAMP := $(ARM_BUILD)/.flags
ARM_FLAGS_SIG := $(strip $(ARM_CC) $(ARM_CFLAGS))
ARM_FLAGS_OLD := $(strip $(shell cat $(ARM_FLAGS_STAMP) 2>/dev/null))
ifneq ($(ARM_FLAGS_OLD),$(ARM_FLAGS_SIG))
ARM_FLAGS_REBUILD := FORCE
endif

.PHONY: all arm test bench generate clean FORCE

all: $(BUILD)/libmcu_geo.a

FORCE:

$(HOST_FLAGS_STAMP): $(HOST_FLAGS_REBUILD)
	@mkdir -p $(@D)
	@printf '%s\n' "$(HOST_FLAGS_SIG)" > $@

$(BUILD)/%.o: src/%.c $(HOST_FLAGS_STAMP) $(HOST_FLAGS_REBUILD)
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) -c $< -o $@

$(BUILD)/libmcu_geo.a: $(OBJS)
	rm -f $@
	$(AR) rcs $@ $^

arm: $(ARM_BUILD)/libmcu_geo.a
	@$(ARM_SIZE) $(ARM_OBJS)

$(ARM_FLAGS_STAMP): $(ARM_FLAGS_REBUILD)
	@mkdir -p $(@D)
	@printf '%s\n' "$(ARM_FLAGS_SIG)" > $@

$(ARM_BUILD)/%.o: src/%.c $(ARM_FLAGS_STAMP) $(ARM_FLAGS_REBUILD)
	@mkdir -p $(@D)
	$(ARM_CC) $(ARM_CFLAGS) -c $< -o $@

$(ARM_BUILD)/libmcu_geo.a: $(ARM_OBJS)
	rm -f $@
	$(ARM_AR) rcs $@ $^

test:
	$(PYTHON) tests/test_suite.py

bench:
	$(PYTHON) tools/benchmark.py $(DATA_ARGS)

generate:
	$(PYTHON) tools/generate_tables.py $(DATA_ARGS)

clean:
	rm -rf build

-include $(DEPS)
-include $(ARM_DEPS)
