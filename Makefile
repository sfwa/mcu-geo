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
FAST_UNALIGNED_LE ?= 0
OPT ?= -Oz
BUILD ?= build/host
WMM ?=
EGM2008 ?=

COMMON_CFLAGS := -std=c11 -Iinclude -Wall -Wextra -Wshadow -Wundef \
	-Wconversion -Wno-sign-conversion -Wdouble-promotion -Werror \
	-ffunction-sections -fdata-sections -fno-math-errno -fno-trapping-math \
	-MMD -MP -DMCU_GEO_NO_LIBM=$(NO_LIBM) -DMCU_GEO_NO_HW_SQRT=$(NO_HW_SQRT) \
	-DMCU_GEO_FAST_UNALIGNED_LE=$(FAST_UNALIGNED_LE)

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

# Isolate objects, dependency files, and archives per exact (compiler, flags) signature so
# concurrent builds never mix objects across configurations, then publish the top-level
# archive and active-config marker atomically under a per-directory lock.
HOST_FLAGS_SIG := $(strip $(CC) $(CFLAGS))
HOST_CFG_ID := $(shell printf '%s' "$(HOST_FLAGS_SIG)" | cksum | awk '{print $$1"-"$$2}')
HOST_CFG_DIR := $(BUILD)/cfg-$(HOST_CFG_ID)
OBJS := $(patsubst src/%.c,$(HOST_CFG_DIR)/%.o,$(SRCS))
DEPS := $(OBJS:.o=.d)
HOST_ACTIVE_CFG := $(strip $(shell cat $(BUILD)/.active 2>/dev/null))
ifneq ($(HOST_ACTIVE_CFG),$(HOST_CFG_ID))
HOST_PUBLISH_FORCE := FORCE
endif

ARM_BUILD := build/$(ARM_CPU)
ARM_FLAGS_SIG := $(strip $(ARM_CC) $(ARM_CFLAGS))
ARM_CFG_ID := $(shell printf '%s' "$(ARM_FLAGS_SIG)" | cksum | awk '{print $$1"-"$$2}')
ARM_CFG_DIR := $(ARM_BUILD)/cfg-$(ARM_CFG_ID)
ARM_OBJS := $(patsubst src/%.c,$(ARM_CFG_DIR)/%.o,$(SRCS))
ARM_DEPS := $(ARM_OBJS:.o=.d)
ARM_ACTIVE_CFG := $(strip $(shell cat $(ARM_BUILD)/.active 2>/dev/null))
ifneq ($(ARM_ACTIVE_CFG),$(ARM_CFG_ID))
ARM_PUBLISH_FORCE := FORCE
endif

.PHONY: all arm test bench generate clean FORCE

all: $(BUILD)/libmcu_geo.a

FORCE:

$(HOST_CFG_DIR)/%.o: src/%.c
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) -MF $(@:.o=.d).tmp.$$$$ -MT $@ -c $< -o $@.tmp.$$$$ && \
	  mv -f $(@:.o=.d).tmp.$$$$ $(@:.o=.d) && mv -f $@.tmp.$$$$ $@

$(BUILD)/libmcu_geo.a: $(OBJS) $(HOST_PUBLISH_FORCE)
	@mkdir -p $(@D) $(HOST_CFG_DIR)
	@tmp="$(HOST_CFG_DIR)/libmcu_geo.a.tmp.$$$$"; \
	  rm -f "$$tmp" && $(AR) rcs "$$tmp" $(OBJS) && mv -f "$$tmp" "$(HOST_CFG_DIR)/libmcu_geo.a"
	@lock="$(BUILD)/.lock"; \
	  i=0; while ! mkdir "$$lock" 2>/dev/null; do \
	    i=$$((i + 1)); [ "$$i" -lt 600 ] || { echo "Timed out waiting for $$lock" >&2; exit 1; }; \
	    sleep 0.05 2>/dev/null || sleep 1; \
	  done; \
	  trap 'rmdir "$$lock" 2>/dev/null || true' EXIT INT TERM; \
	  pub="$@.tmp.$$$$"; \
	  cp "$(HOST_CFG_DIR)/libmcu_geo.a" "$$pub" && mv -f "$$pub" "$@" && \
	  printf '%s\n' "$(HOST_CFG_ID)" > "$(BUILD)/.active.tmp.$$$$" && \
	  mv -f "$(BUILD)/.active.tmp.$$$$" "$(BUILD)/.active"

arm: $(ARM_BUILD)/libmcu_geo.a
	@$(ARM_SIZE) $(ARM_OBJS)

$(ARM_CFG_DIR)/%.o: src/%.c
	@mkdir -p $(@D)
	$(ARM_CC) $(ARM_CFLAGS) -MF $(@:.o=.d).tmp.$$$$ -MT $@ -c $< -o $@.tmp.$$$$ && \
	  mv -f $(@:.o=.d).tmp.$$$$ $(@:.o=.d) && mv -f $@.tmp.$$$$ $@

$(ARM_BUILD)/libmcu_geo.a: $(ARM_OBJS) $(ARM_PUBLISH_FORCE)
	@mkdir -p $(@D) $(ARM_CFG_DIR)
	@tmp="$(ARM_CFG_DIR)/libmcu_geo.a.tmp.$$$$"; \
	  rm -f "$$tmp" && $(ARM_AR) rcs "$$tmp" $(ARM_OBJS) && mv -f "$$tmp" "$(ARM_CFG_DIR)/libmcu_geo.a"
	@lock="$(ARM_BUILD)/.lock"; \
	  i=0; while ! mkdir "$$lock" 2>/dev/null; do \
	    i=$$((i + 1)); [ "$$i" -lt 600 ] || { echo "Timed out waiting for $$lock" >&2; exit 1; }; \
	    sleep 0.05 2>/dev/null || sleep 1; \
	  done; \
	  trap 'rmdir "$$lock" 2>/dev/null || true' EXIT INT TERM; \
	  pub="$@.tmp.$$$$"; \
	  cp "$(ARM_CFG_DIR)/libmcu_geo.a" "$$pub" && mv -f "$$pub" "$@" && \
	  printf '%s\n' "$(ARM_CFG_ID)" > "$(ARM_BUILD)/.active.tmp.$$$$" && \
	  mv -f "$(ARM_BUILD)/.active.tmp.$$$$" "$(ARM_BUILD)/.active"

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
