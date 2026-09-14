# burkardt-modern — Build & Test
#
# Build original and modern versions, run regression tests
#
# Usage:
#   make all        Build everything
#   make original   Build original sources only
#   make modern     Build modern sources only
#   make test       Regression test: modern == original
#   make bench      Benchmark original vs modern

# NOTE: plain 'FC ?= gfortran' NEVER fires — make PREDEFINES FC=f77 as a
# built-in default, so ?= sees it 'set' and the build dies with 'f77: No
# such file'. Detect the built-in and replace it; a user-exported FC or
# 'make FC=...' still wins.
ifeq ($(origin FC),default)
FC = gfortran
endif

# Original: compile as-is (Fortran 90 compat)
FFLAGS_ORIG = -O2 -fPIC -std=legacy -fall-intrinsics -fno-underscoring -cpp

# CPU floor (2026-09-13). On x86 hosts, build for x86-64-v3 = AVX2 + BMI2 +
# FMA: Intel Haswell 2013+ / AMD Excavator-Zen+. -march=native baked the build
# machine's AVX-512 into x86 objects, which SIGILL on CPUs without it. Every
# other architecture keeps -march=native exactly as before -- the ARM floor is
# not decided yet. This Makefile has no target variable, so the host arch is
# the oracle; override with `make UNAME_M=...`.
UNAME_M ?= $(shell uname -m)
ifneq (,$(filter x86_64 AMD64 i686,$(UNAME_M)))
CPU_FLOOR = -march=x86-64-v3
else
CPU_FLOOR = -march=native
endif

# Modern: Fortran 2018 + parallelism
FFLAGS_MOD = -O2 $(CPU_FLOOR) -fPIC -std=f2018 -fall-intrinsics \
             -fopenmp -fno-underscoring -cpp

ORIG_SRC = $(shell find src/original -name "*.f90" | sort)
MOD_SRC  = $(shell find src/modern -name "*.f90" 2>/dev/null | sort)

ORIG_OBJ = $(patsubst src/original/%.f90,build/original/%.o,$(ORIG_SRC))
MOD_OBJ  = $(patsubst src/modern/%.f90,build/modern/%.o,$(MOD_SRC))

.PHONY: all original modern test bench clean

all: original modern

original: $(ORIG_OBJ)
	@echo "=== Original: $(words $(ORIG_OBJ)) objects built ==="

modern: $(MOD_OBJ)
	@echo "=== Modern: $(words $(MOD_OBJ)) objects built ==="

build/original/%.o: src/original/%.f90
	@mkdir -p $(dir $@)
	$(FC) $(FFLAGS_ORIG) -c $< -o $@

build/modern/%.o: src/modern/%.f90
	@mkdir -p $(dir $@)
	$(FC) $(FFLAGS_MOD) -c $< -o $@

test:
	@echo "Running regression tests..."
	@cd src/tests && bash run_tests.sh

bench:
	@echo "benchmarks not yet implemented — the regression suite (make test)"
	@echo "verifies modern==original numerically; timing comparisons welcome."
	@exit 1

clean:
	rm -rf build/
