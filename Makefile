# sfwa/mcu-geo.  make | make NO_LIBM=1 | make config-lib | make arm | make test | make bench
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
	-DMCU_GEO_NO_LIBM=$(NO_LIBM) -DMCU_GEO_NO_HW_SQRT=$(NO_HW_SQRT) \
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

# Hash (compiler, flags) literally via single-quote escaping so quotes, spaces, and shell
# metacharacters in CFLAGS/EXTRA_CFLAGS are never reinterpreted.
SQUOTE := '
ESC_SQUOTE := '\''

HOST_FLAGS_SIG := $(strip $(CC) $(CFLAGS))
HOST_CFG_ID := $(shell printf '%s' '$(subst $(SQUOTE),$(ESC_SQUOTE),$(HOST_FLAGS_SIG))' | cksum | awk '{print $$1"-"$$2}')
HOST_CFG_DIR := $(BUILD)/cfg-$(HOST_CFG_ID)
HOST_CFG_LIB := $(HOST_CFG_DIR)/libmcu_geo.a
OBJS := $(patsubst src/%.c,$(HOST_CFG_DIR)/%.o,$(SRCS))
DEPS := $(OBJS:.o=.d)

ARM_BUILD := build/$(ARM_CPU)
ARM_FLAGS_SIG := $(strip $(ARM_CC) $(ARM_CFLAGS))
ARM_CFG_ID := $(shell printf '%s' '$(subst $(SQUOTE),$(ESC_SQUOTE),$(ARM_FLAGS_SIG))' | cksum | awk '{print $$1"-"$$2}')
ARM_CFG_DIR := $(ARM_BUILD)/cfg-$(ARM_CFG_ID)
ARM_CFG_LIB := $(ARM_CFG_DIR)/libmcu_geo.a
ARM_OBJS := $(patsubst src/%.c,$(ARM_CFG_DIR)/%.o,$(SRCS))
ARM_DEPS := $(ARM_OBJS:.o=.d)

.PHONY: all config-lib publish-host arm arm-config-lib publish-arm \
	print-config-lib print-arm-config-lib test bench generate clean

all: $(BUILD)/libmcu_geo.a

config-lib: $(HOST_CFG_LIB)

print-config-lib:
	@printf '%s\n' '$(HOST_CFG_LIB)'

$(HOST_CFG_DIR)/%.o: src/%.c
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) -MMD -MP -MF $(@:.o=.d).tmp.$$$$ -MT $@ -c $< -o $@.tmp.$$$$ && \
	  mv -f $(@:.o=.d).tmp.$$$$ $(@:.o=.d) && mv -f $@.tmp.$$$$ $@

$(HOST_CFG_LIB): $(OBJS)
	@mkdir -p $(@D)
	@tmp="$@.tmp.$$$$"; rm -f "$$tmp" && $(AR) rcs "$$tmp" $(OBJS) && mv -f "$$tmp" "$@"

publish-host: $(HOST_CFG_LIB)
	@mkdir -p $(BUILD)
	@lock="$(BUILD)/.lock"; \
	  i=0; while ! mkdir "$$lock" 2>/dev/null; do \
	    i=$$((i + 1)); [ "$$i" -lt 600 ] || { echo "Timed out waiting for $$lock" >&2; exit 1; }; \
	    sleep 0.05 2>/dev/null || sleep 1; \
	  done; \
	  trap 'rmdir "$$lock" 2>/dev/null || true' EXIT INT TERM; \
	  cur=$$(cat "$(BUILD)/.active" 2>/dev/null || true); \
	  if [ "$$cur" != "$(HOST_CFG_ID)" ] || [ ! -f "$(BUILD)/libmcu_geo.a" ] || ! cmp -s "$(HOST_CFG_LIB)" "$(BUILD)/libmcu_geo.a"; then \
	    pub="$(BUILD)/libmcu_geo.a.tmp.$$$$"; \
	    cp "$(HOST_CFG_LIB)" "$$pub" && mv -f "$$pub" "$(BUILD)/libmcu_geo.a" && \
	    printf '%s\n' "$(HOST_CFG_ID)" > "$(BUILD)/.active.tmp.$$$$" && \
	    mv -f "$(BUILD)/.active.tmp.$$$$" "$(BUILD)/.active"; \
	  fi

$(BUILD)/libmcu_geo.a: publish-host

arm: $(ARM_BUILD)/libmcu_geo.a
	@$(ARM_SIZE) $(ARM_OBJS)

arm-config-lib: $(ARM_CFG_LIB)
	@$(ARM_SIZE) $(ARM_OBJS)

print-arm-config-lib:
	@printf '%s\n' '$(ARM_CFG_LIB)'

$(ARM_CFG_DIR)/%.o: src/%.c
	@mkdir -p $(@D)
	$(ARM_CC) $(ARM_CFLAGS) -MMD -MP -MF $(@:.o=.d).tmp.$$$$ -MT $@ -c $< -o $@.tmp.$$$$ && \
	  mv -f $(@:.o=.d).tmp.$$$$ $(@:.o=.d) && mv -f $@.tmp.$$$$ $@

$(ARM_CFG_LIB): $(ARM_OBJS)
	@mkdir -p $(@D)
	@tmp="$@.tmp.$$$$"; rm -f "$$tmp" && $(ARM_AR) rcs "$$tmp" $(ARM_OBJS) && mv -f "$$tmp" "$@"

publish-arm: $(ARM_CFG_LIB)
	@mkdir -p $(ARM_BUILD)
	@lock="$(ARM_BUILD)/.lock"; \
	  i=0; while ! mkdir "$$lock" 2>/dev/null; do \
	    i=$$((i + 1)); [ "$$i" -lt 600 ] || { echo "Timed out waiting for $$lock" >&2; exit 1; }; \
	    sleep 0.05 2>/dev/null || sleep 1; \
	  done; \
	  trap 'rmdir "$$lock" 2>/dev/null || true' EXIT INT TERM; \
	  cur=$$(cat "$(ARM_BUILD)/.active" 2>/dev/null || true); \
	  if [ "$$cur" != "$(ARM_CFG_ID)" ] || [ ! -f "$(ARM_BUILD)/libmcu_geo.a" ] || ! cmp -s "$(ARM_CFG_LIB)" "$(ARM_BUILD)/libmcu_geo.a"; then \
	    pub="$(ARM_BUILD)/libmcu_geo.a.tmp.$$$$"; \
	    cp "$(ARM_CFG_LIB)" "$$pub" && mv -f "$$pub" "$(ARM_BUILD)/libmcu_geo.a" && \
	    printf '%s\n' "$(ARM_CFG_ID)" > "$(ARM_BUILD)/.active.tmp.$$$$" && \
	    mv -f "$(ARM_BUILD)/.active.tmp.$$$$" "$(ARM_BUILD)/.active"; \
	  fi

$(ARM_BUILD)/libmcu_geo.a: publish-arm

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
