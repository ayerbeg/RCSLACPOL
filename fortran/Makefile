# RCSLACPOL (Fortran) -- see README.md
#
#   make                 build the program build/rcslacpol (2021 structure-function models)
#   make MODELS=2012     build the 2012 program in build-2012/ (same targets: lib, test, ...)
#   make lib             build/librcslacpol_fortran.a: every routine, the main program's entry
#                        point renamed rcslacpol_fortran_main (to call the routines from C/C++)
#   make test            quick tests (about 3 minutes); make test-all: every case (about 1.5 h)
#   make DATADIR=/path   compile another default folder for the data tables
#   make clean           remove the build folders

ifeq ($(origin FC),default)
  FC = gfortran
endif
# The options of the original build: -fno-automatic is essential (the code relies on local
# variables keeping their values between calls).
FFLAGS ?= -ffixed-line-length-none -fno-automatic -std=legacy -O2 -funroll-loops
DATADIR ?= $(CURDIR)/data
# Model set: 2021 (default; newSFs.f of S. Kuhn, 1/19/2026, with the package fixes) or 2012
# (newSFs_2012.f, the program of 2012; the 2021-only files are left out).
MODELS ?= 2021
ifeq ($(MODELS),2012)
  BUILD = build-2012
  SRCS = $(filter-out src/newSFs.f src/F1F207.f src/f1f221redux.f src/sek_2021.f,$(wildcard src/*.f))
else ifeq ($(MODELS),2021)
  BUILD = build
  SRCS = $(filter-out src/newSFs_2012.f,$(wildcard src/*.f))
else
  $(error MODELS must be 2021 or 2012)
endif
OBJS = $(patsubst src/%.f,$(BUILD)/%.o,$(SRCS))

all: $(BUILD)/rcslacpol

$(BUILD)/rcslacpol: $(OBJS)
	$(FC) -o $@ $^

$(BUILD)/%.o: src/%.f $(wildcard src/*.inc) | $(BUILD)
	$(FC) -c $(FFLAGS) -Isrc -I$(BUILD) $< -o $@

# The default data folder is written into build/datadir.inc; it is rewritten when DATADIR changes.
$(BUILD)/datafile.o: $(BUILD)/datadir.inc
OLD_DATADIR := $(shell cut -d"'" -f2 $(BUILD)/datadir.inc 2>/dev/null | tail -n 1)
ifneq ($(OLD_DATADIR),$(DATADIR))
  .PHONY: $(BUILD)/datadir.inc
endif
$(BUILD)/datadir.inc: | $(BUILD)
	printf "      CHARACTER*(*) DEFDIR\n      PARAMETER (DEFDIR='%s')\n" "$(DATADIR)" > $@

lib: $(BUILD)/librcslacpol_fortran.a

$(BUILD)/librcslacpol_fortran.a: $(OBJS)
	objcopy --redefine-sym main=rcslacpol_fortran_main $(BUILD)/rcslacpol.o $(BUILD)/rcslacpol_nomain.o
	ar rcs $@ $(BUILD)/rcslacpol_nomain.o $(filter-out $(BUILD)/rcslacpol.o,$(OBJS))

$(BUILD):
	mkdir -p $@

test: all
	RCSLACPOL_MODELS=$(MODELS) RCSLACPOL_EXE=$(CURDIR)/$(BUILD)/rcslacpol tests/run_tests.sh quick

test-all: all
	RCSLACPOL_MODELS=$(MODELS) RCSLACPOL_EXE=$(CURDIR)/$(BUILD)/rcslacpol tests/run_tests.sh all

clean:
	rm -rf build build-2012

.PHONY: all lib test test-all clean
