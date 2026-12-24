# MoCHII Makefile — adapted from MoCafe_v2.00/Makefile.  Build:  make -> MoCHII.x
#                          make DEBUG=1    ->  bounds/traceback build
#************* Choose Compiler *************
UNAME = $(shell uname)

ifeq ($(UNAME), Linux)
    FC      = mpiifort
    ifeq (, $(shell which ifort))
        FC  = mpiifx
    endif
    ifeq (, $(shell which mpiifx))
        FC  = mpif90
    endif
endif
ifeq ($(F90), mpif90)
    FC      = mpif90
endif
ifeq ($(F90), mpiifx)
    FC      = mpiifx
endif
ifeq ($(F90), mpiifort)
    FC      = mpiifort
endif

#---------------------------
SRCDIR  = src
MAIN    = main
FLAGS   = -cpp -DMPI
DEBUG   = 0
HDF5    = 1

# SEDust dust-emission library.  Self-contained under SEDust/; rebuild with
#   cd SEDust/sed && ./build_lib.sh
SEDUST_LIBDIR ?= SEDust/sed/lib
FLAGS      += -I$(SEDUST_LIBDIR)
SEDUST_LIB  = $(SEDUST_LIBDIR)/libsedust.a

# HDF5 installation prefix (set when HDF5=1).  The Fortran interface
# (hdf5.mod) is readable only by the compiler that built it, so each
# compiler family has its own build; mpif90 wraps gfortran.
ifeq ($(FC), mpif90)
   HDF5_PREFIX ?= /opt/hdf5_gfortran
else
   HDF5_PREFIX ?= /opt/hdf5_intel
endif

ifneq ($(HDF5), 0)
   FLAGS    += -DHDF5 -I$(HDF5_PREFIX)/include
   HDF5_LIBS = $(HDF5_PREFIX)/lib/libhdf5_fortran.a $(HDF5_PREFIX)/lib/libhdf5.a -lsz -ldl -lz
endif

ifeq ($(FC), $(filter $(FC), mpiifort mpiifx))
    FFLAGS  = -ipo -O3 -no-prec-div -fp-model fast=2 $(FLAGS) $(Fextra)
    MODFLAG = -module $(SRCDIR)
    OMPFLAG = -qopenmp
    LAPACK  = -qmkl=sequential
else ifeq ($(FC), mpif90)
    FFLAGS  = -O3 -ffpe-summary=none $(FLAGS) $(EXTRAFLAG)
    MODFLAG = -J$(SRCDIR) -I$(SRCDIR)
    OMPFLAG = -fopenmp
    LAPACK  = -llapack -lblas
endif

ifeq ($(DEBUG), 1)
   ifeq ($(FC), $(filter $(FC), mpiifort mpiifx))
      FFLAGS  = -check all,noarg_temp_created -fpe0 -debug all -traceback -g -O0 $(FLAGS)
   else
      FFLAGS  = -O0 -fimplicit-none -Wall -Wextra -fcheck=all -fbacktrace $(FLAGS)
   endif
endif

# libsedust.a reads the SEDust optics products as HDF5, so it must come
# BEFORE the HDF5 libraries: a static archive resolves left to right, and
# it is libsedust that needs those symbols.  The other order leaves ~100
# undefined references.  A text-only archive (HDF5=0 ./build_lib.sh) needs
# none of them and links either way.
# LAPACK: dgesv for the level populations (nlevel_mod::level_populations).
LDFLAGS = $(extra) $(FFLAGS) -lcfitsio -L/usr/local/lib $(SEDUST_LIB) $(HDF5_LIBS) $(OMPFLAG) $(LAPACK)
#*********************************************************************
.SUFFIXES: .f .f90 .o

$(SRCDIR)/%.o: $(SRCDIR)/%.f90
	$(FC) $(FFLAGS) $(OMPFLAG) $(MODFLAG) -c -o $@ $<

# The lock of a cell is written in C (acquire/release operations, pause).
C_OBJECTS = $(SRCDIR)/cell_lock_add.o
CFLAGS = -O3 -std=gnu99
$(C_OBJECTS): $(SRCDIR)/%.o: $(SRCDIR)/%.c
	$(CC) $(CFLAGS) -c -o $@ $<

OBJS	= \
	define.o \
	random_mt.o \
	qmc_mod.o \
	energy_sampler_mod.o \
	utility.o \
	photon_schedule_mod.o \
	grain_model_mod.o \
	grid_array_mod.o \
	rank_sum_mod.o \
	cell_blocks_mod.o \
	mathlib.o \
	fitsio_mod.o \
	hdf5io_mod.o \
	iofile_mod.o \
	leaf_image_mod.o \
	read_mod.o \
	physics_amr_mod.o \
	octree_mod.o \
	clump_mod.o \
	clump_population_mod.o \
	read_generic_amr.o \
	sed_mod.o \
	cellinfo_mod.o \
	ion_band_mod.o \
	jtally_mod.o \
	dust_ir_band_mod.o \
	photo_xsec.o \
	photoelectron_degradation_mod.o \
	recomb_mod.o \
	milne_recomb_spectrum_mod.o \
	hei_twophoton_mod.o \
	hydrogenic_twophoton_mod.o \
	hydrogenic_recombination_mod.o \
	gaunt.o \
	gaunt_vh14_mod.o \
	free_free_mod.o \
	recomb_continuum_mod.o \
	nlevel_mod.o \
	level_population_table_mod.o \
	metal_h_impact_mod.o \
	nlevel_cooling_mod.o \
	cooling_mod.o \
	gas_state_mod.o \
	ion_stage_equilibrium_mod.o \
	metal_ionization_potential_mod.o \
	species_mod.o \
	gas_opacity_mod.o \
	ion_packet_mod.o \
	hei_metastable_mod.o \
	ion_score_mod.o \
	raytrace_clump.o \
	raytrace_amr.o \
	ion_peel_mod.o \
	grid_mod_amr.o \
	amr_refine_mod.o \
	dust_temp_mod.o \
	grain_size_bins_mod.o \
	grain_photoelectric_mod.o \
	gas_grain_collision_mod.o \
	sedust_mod.o \
	dust_emis_transport_mod.o \
	hei_cascade_mod.o \
	heii_cascade_mod.o \
	hei_recombination_photons_mod.o \
	heii_recombination_photons_mod.o \
	diffuse_mod.o \
	nebcont_mod.o \
	sh95_mod.o \
	lines_mod.o \
	gas_rates_mod.o \
	ion_balance_mod.o \
	thermal_mod.o \
	ionizing_field_mod.o \
	setup.o \
	fixed_point_distance_mod.o \
	previous_state_mod.o \
	main.o

OBJECTS = $(patsubst %.o, $(SRCDIR)/%.o, $(OBJS))

# Compiler settings are part of every object. In particular, an IPO object
# cannot be mixed into a native debug link. Preserve the timestamp when the
# settings are unchanged so ordinary incremental builds remain incremental.
BUILD_CONFIG = $(SRCDIR)/.build_configuration
$(BUILD_CONFIG): FORCE
	@printf '%s\n' '$(FC)' '$(FFLAGS)' '$(MODFLAG)' '$(OMPFLAG)' '$(CC)' '$(CFLAGS)' > $@.tmp
	@if cmp -s $@.tmp $@; then rm -f $@.tmp; else mv $@.tmp $@; fi

$(OBJECTS) $(C_OBJECTS): $(BUILD_CONFIG)

FORCE:

# Module dependencies.  src/Makefile.dep lists, for every object, the objects
# that define the modules it USEs (tools/fortran_module_dependencies.py), and
# is regenerated whenever a source changes.  So `make MoCHII.x` recompiles
# exactly what an edit reaches -- a new component of params_type in
# define.f90 rebuilds every object that sees par, which the earlier
# dependency-free incremental build did not (it linked objects compiled
# against the old layout) -- and `make -j` orders itself.  `make` alone
# still cleans and rebuilds everything, the MoCafe default.
SRCS = $(OBJECTS:.o=.f90)

$(SRCDIR)/Makefile.dep: $(SRCS) tools/fortran_module_dependencies.py
	python3 tools/fortran_module_dependencies.py $(SRCDIR) > $@


default: clean
	$(MAKE) MoCHII.x

# The SEDust archive is linked in, so a rebuilt archive must relink the
# executable; objects compiled against its modules are rebuilt by `make`
# (clean + full build) after a change of the SEDust module interfaces.
MoCHII.x: $(OBJECTS) $(C_OBJECTS) $(SEDUST_LIB)
	$(FC) -o $@ $(OBJECTS) $(C_OBJECTS) $(LDFLAGS)

clean:
	# Module files belong in $(SRCDIR) (set by MODFLAG); remove stale legacy
	# root-level modules as well so an old manual build cannot shadow them.
	rm -f $(SRCDIR)/*.o $(SRCDIR)/*.mod *.mod MoCHII.x

.PHONY: default clean FORCE

# Last, so that no rule of the generated file becomes the default goal.
.DEFAULT_GOAL := default
include $(SRCDIR)/Makefile.dep
