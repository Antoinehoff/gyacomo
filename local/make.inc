################################################################
#
# Section I: Compiler options
#
################################################################

#Default optimization level (O=optimized, g=debug)
OPTLEVEL = O

F90FLAGS =
CFLAGS =

ifeq ($(OPTLEVEL), O) #optimized
     ifeq ($(COMPTYPE), i) #intel
     	  F90FLAGS += -O3 -xHOST
     endif
     ifeq ($(COMPTYPE), g) #gnu
     	  F90FLAGS += -ffree-line-length-0 -O3
     endif
     ifeq ($(COMPTYPE), c) #cray
     	  F90FLAGS +=
     endif
endif


ifeq ($(OPTLEVEL), g) #debug
     ifeq ($(COMPTYPE), i) #intel
     	  F90FLAGS += -g -traceback -CB
     endif
     ifeq ($(COMPTYPE), g) #gnu
     	  F90FLAGS += -ffree-line-length-0 -g -fbacktrace -fcheck=all -pedantic -Wall
     endif
     ifeq ($(COMPTYPE), c) #cray
     	  F90FLAGS += -g -O0
     endif
endif


ifeq ($(USEOPENMP), 1)
     ifeq ($(COMPTYPE), i) #intel
     	  F90FLAGS += -qopenmp
	  CFLAGS   += -qopenmp
     endif
     ifeq ($(COMPTYPE), g) #gnu
     	  F90FLAGS += -fopenmp
	  CFLAGS   += -fopenmp
     endif
endif


################################################################
#
# Section II: Libraries and where to find them
#
################################################################

IDIRS := -I$(FUTILS_DIR)/include/$(OPTLEVEL)

# hdf5.mod: the split output (src/output_io_mod.f90) calls HDF5 directly
ifdef HDF5
  IDIRS += -I$(HDF5)/include
else
  IDIRS += -I$(HDF5_LIB)/../include
endif

LIBS  := -lfutils -lhdf5_fortran -lhdf5 -lz -ldl -lpthread

ifdef HDF5
  LDIRS := -L$(FUTILS_DIR)/lib/$(OPTLEVEL) -L$(HDF5)/lib
else
  LDIRS := -L$(FUTILS_DIR)/lib/$(OPTLEVEL) -L$(HDF5_LIB)
endif


# Add Multiple-Precision Library
LIBS += -lfm

# Add FFTW3 local lib
ifdef FFTW3DIR
      LIBS  += -lfftw3 -lfftw3_mpi
      # single_precision fftw
      LIBS  += -lfftw3f -lfftw3f_mpi
      LDIRS += -L$(FFTW3DIR)/lib
      IDIRS += -I$(FFTW3DIR)/include
endif

# Add lapack local lib
ifdef LAPACKDIR
      LIBS  += -llapack -lblas
      LDIRS += -L$(LAPACKDIR)
endif

# FM library
ifdef FMDIR
      LDIRS += -L$(FMDIR)/lib
      IDIRS += -I$(FMDIR)/mod
endif
################################################################
#
# Section V: Set up inclusion of modules and libraries during
#            compiling / linking phase
#
################################################################

#Flag for finding external modules in MODDIR
ifeq ($(COMPTYPE), i) #intel
     EXTMOD    = -module $(MODDIR)
endif
ifeq ($(COMPTYPE), g) #gnu
     EXTMOD    = -J $(MODDIR)
endif
ifeq ($(COMPTYPE), c) #cray
     EXTMOD    = -em -J $(MODDIR)
endif

#Flag for finding external libraries in LDIR
ifeq ($(ENVTYPE), Linux) #Linux env.
     EXTLIBS   = $(LDIRS) -Wl,--start-group $(LIBS) -Wl,--end-group
endif
ifeq ($(ENVTYPE), Marconi) #Linux env.
     EXTLIBS   = $(LDIRS) -Wl,--start-group $(LIBS) -Wl,--end-group
endif
ifeq ($(ENVTYPE), MacOS) #MacOS (tested for Sonoma 14)
     EXTLIBS   = $(LDIRS) $(LIBS)
endif

#Flag for finding external include files
EXTINC    = $(IDIRS)
