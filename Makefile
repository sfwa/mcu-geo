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

COMMON_CFLAGS := -std=c11 -Iinclude -Wall -Wextra -Wshadow -Wundef \
	-Wconversion -Wno-sign-conversion -Wdouble-promotion -Werror \
	-ffunction-sections -fdata-sections -fno-math-errno -fno-trapping-math \
	-DMCU_GEO_NO_LIBM=$(NO_LIBM) -DMCU_GEO_NO_HW_SQRT=$(NO_HW_SQRT)

CFLAGS := $(OPT) $(COMMON_CFLAGS) $(EXTRA_CFLAGS)

ARM_CPU ?= cortex-m7
ARM_FPU ?= fpv5-sp-d16
ARM_CFLAGS := -mcpu=$(ARM_CPU) -mthumb -mfpu=$(ARM_FPU) -mfloat-abi=hard $(OPT) $(COMMON_CFLAGS) $(EXTRA_CFLAGS)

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
ARM_BUILD := build/$(ARM_CPU)
ARM_OBJS := $(patsubst src/%.c,$(ARM_BUILD)/%.o,$(SRCS))

.PHONY: all arm test bench generate clean

all: $(BUILD)/libmcu_geo.a

$(BUILD)/%.o: src/%.c include/mcu_geo.h src/mcu_geo_internal.h
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) -c $< -o $@

$(BUILD)/libmcu_geo.a: $(OBJS)
	$(AR) rcs $@ $^

arm: $(ARM_BUILD)/libmcu_geo.a
	@$(ARM_SIZE) $(ARM_OBJS)

$(ARM_BUILD)/%.o: src/%.c include/mcu_geo.h src/mcu_geo_internal.h
	@mkdir -p $(@D)
	$(ARM_CC) $(ARM_CFLAGS) -c $< -o $@

$(ARM_BUILD)/libmcu_geo.a: $(ARM_OBJS)
	$(ARM_AR) rcs $@ $^

test:
	$(PYTHON) tests/test_suite.py

bench:
	$(PYTHON) tools/benchmark.py

generate:
	$(PYTHON) tools/generate_tables.py

clean:
	rm -rf build
