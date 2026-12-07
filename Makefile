#/*
# * BRAINS
# * (B)LR (R)everberation-mapping (A)nalysis (I)n AGNs with (N)ested (S)ampling
# * Yan-Rong Li, liyanrong@ihep.ac.cn
# * Thu, Aug 4, 2016
# */

SHELL=/bin/bash

CC       = mpicc
OPTIMIZE = -O3 -march=native -mtune=native -Wall -finline-functions -fcommon -std=c11
#OPTIMIZE += -DDebug

# include spectro-astrometry analysis
#OPTIMIZE += -DSpecAstro

# get GIT description
GITCHECK := $(shell git 2>/dev/null)
ifneq ($(strip $(GITCHECK)),)
	GITREPO := $(shell git rev-parse --is-inside-work-tree 2>/dev/null)
	ifneq ($(findstring true, $(GITREPO)),)
		GIT_VERSION := $(shell git describe --abbrev=6 --dirty --always --tags)
		OPTIMIZE += -DGITVERSION=\"$(GIT_VERSION)\"
	    
		GIT_DATE := $(firstword $(shell git --no-pager show --date=short --format="%ad" --name-only))
		OPTIMIZE += -DGITDATE=\"$(GIT_DATE)\"
	endif
endif

# test pkg-config or pkgconf
PKGCONF = 
ifneq ($(shell which pkgconf),)
  PKGCONF = pkgconf 
else ifneq ($(shell which pkg-config),)
  PKGCONF = pkg-config
else 
  $(error "pkgconf is not installed on the system.")
endif

# test MKLROOT environment variable
ifdef MKLROOT
    MKL_AVAILABLE = yes
    MKL_INCLUDE = $(MKLROOT)/include
    MKL_LIB = $(MKLROOT)/lib/intel64
    OPTIMIZE += -DIntelMKL
else
    MKL_AVAILABLE = no
endif

#------------target system---------
#SYSTEM="Darwin"
#SYSTEM="Linux"
#SYSTEM="Cluster"
#SYSTEM="TianheII"
SYSTEM="Linux+MKL"

ifeq ($(SYSTEM), "Linux")
NCORE      :=$(shell grep -c ^processor /proc/cpuinfo)
GSL_INCL    = $(shell $(PKGCONF) --cflags gsl) 
GSL_LIBS    = $(filter-out -lgslcblas, $(shell $(PKGCONF) --libs gsl))
LAPACK_INCL = -I/usr/include/lapacke
LAPACK_LIBS = -L/usr/lib64 -llapacke -llapack -lblas
DNEST_INCL  = -I /home/liyropt/Projects/GIT/CDNest/
DNEST_LIBS  = -L /home/liyropt/Projects/GIT/CDNest -ldnest
FFTW_INCL   = $(shell $(PKGCONF) --cflags fftw3) 
FFTW_LIBS   = $(shell $(PKGCONF) --libs fftw3) 

MPICHINCL     = $(shell $(PKGCONF) --cflags mpich) 
MPICHLIB      = $(shell $(PKGCONF) --libs mpich) 
endif

ifeq ($(SYSTEM), "Cluster")
GSL_INCL = -I/sharefs/mbh/user/liyanrong/soft/gsl/include
GSL_LIBS = -L/sharefs/mbh/user/liyanrong/soft/gsl/lib  -lgsl -lgslcblas -lm
MPICHLIB = -L/sharefs/mbh/user/liyanrong/soft/mpich3/lib -lmpich
MPIINCL  = -I/sharefs/mbh/user/liyanrong/soft/mpich3/include
LAPACK_INCL = -I/sharefs/mbh/user/liyanrong/soft/lapack/include
LAPACK_LIBS = -L/sharefs/mbh/user/liyanrong/soft/lapack/lib -llapacke -llapack -lblas -lgfortran
FFTW_INCL = -I/sharefs/mbh/user/liyanrong/soft/fftw/include
FFTW_LIBS = -L/sharefs/mbh/user/liyanrong/soft/fftw/lib -lfftw3

DNEST_INCL  = -I /sharefs/mbh/user/liyanrong/GIT/DNest/
DNEST_LIBS  = -L /sharefs/mbh/user/liyanrong/GIT/DNest -ldnest
endif

ifeq ($(SYSTEM), "TianheII")
GSL_INCL =
GSL_LIBS = -lgsl -lgslcblas -lm
MPICHLIB = -lmpich
MPIINCL  =
LAPACK_INCL = -I/HOME/ihep_yrli_1/BIGDATA/soft/lapack/include
LAPACK_LIBS = -L/HOME/ihep_yrli_1/BIGDATA/soft/lapack/lib -llapacke -llapack -lblas -lgfortran
FFTW_INCL =
FFTW_LIBS = -lfftw3

DNEST_INCL  = -I /HOME/ihep_yrli_1/BIGDATA/soft/DNest/
DNEST_LIBS  = -L /HOME/ihep_yrli_1/BIGDATA/soft/DNest -ldnest
endif

ifeq ($(SYSTEM), "Linux+MKL")
GSL_INCL    = $(shell $(PKGCONF) --cflags gsl) 
GSL_LIBS    = $(shell $(PKGCONF) --libs gsl) 

FFTW_INCL   = $(shell $(PKGCONF) --cflags fftw3) 
FFTW_LIBS   = $(shell $(PKGCONF) --libs fftw3) 

DNEST_INCL  = -I /home/liyropt/Projects/GIT/CDNest/
DNEST_LIBS  = -L /home/liyropt/Projects/GIT/CDNest -ldnest

ifdef MKL_AVAILABLE
LAPACK_INCL = -I$(MKL_INCLUDE)
LAPACK_LIBS = -L$(MKL_LIB) -lmkl_intel_ilp64 -lmkl_intel_thread -lmkl_core \
          -liomp5 -lpthread -lm -ldl

# remove cblas interface from gsl
GSL_LIBS    = $(filter-out -lgslcblas, $(shell $(PKGCONF) --libs gsl))
else
LAPACK_INCL = -I/sharefs/mbh/user/liyanrong/soft/lapack/include
LAPACK_LIBS = -L/sharefs/mbh/user/liyanrong/soft/lapack/lib -llapacke -llapack -lblas -lgfortran
endif

endif

EXEC     = brains
ANAL     = ./analysis
SRC      = ./src
OBJS     = $(SRC)/main.o $(SRC)/allvars.o $(SRC)/read.o $(SRC)/run.o     \
           $(SRC)/dnest_con.o $(SRC)/reconstruct_con.o $(SRC)/init.o     \
           $(SRC)/mathfun.o $(SRC)/dnest_line1d.o $(SRC)/dnest_line2d.o  \
           $(SRC)/dnest_lp.o  $(SRC)/reconstruct_lp.o                    \
           $(SRC)/reconstruct_line1d.o  $(SRC)/reconstruct_line2d.o      \
           $(SRC)/transfun.o $(SRC)/smooth_fftw.o $(SRC)/nrutil.o        \
           $(SRC)/system.o  $(SRC)/sim.o $(SRC)/help.o $(SRC)/version.o  \
           $(SRC)/blr_models.o $(SRC)/command_line.o                     \
           $(SRC)/user_blr_model.o   $(SRC)/user_transfun.o              \
           $(SRC)/reconstruct_sa.o   $(SRC)/dnest_sa.o                   \
           $(SRC)/specastro.o $(SRC)/dnest_sa1d.o $(SRC)/dnest_sa2d.o    \
           $(SRC)/reconstruct_sa1d.o  $(SRC)/reconstruct_sa2d.o          \
           $(SRC)/sarm.o  $(SRC)/reconstruct_sarm.o  $(SRC)/dnest_sarm.o \
           $(SRC)/sa_gravity.o  $(SRC)/blr_range.o   $(SRC)/mygetopt.o
 
INCL     = Makefile $(SRC)/allvars.h $(SRC)/proto.h $(SRC)/dnest_con.h   \
           $(SRC)/dnest_line1d.h  $(SRC)/dnest_line2d.h $(SRC)/nrutil.h  \
           $(SRC)/dnest_lp.h                                             \
           $(SRC)/blr_models.h   $(SRC)/brains.h $(SRC)/version.h        \
           $(SRC)/command_line.h  $(SRC)/user_blr_model.h                \
           $(SRC)/user_transfun.h  $(SRC)/dnest_sa.h $(SRC)/dnest_sa1d.h \
           $(SRC)/dnest_sa2d.h  $(SRC)/mathfun.h  $(SRC)/dnest_sarm.h    \
           $(SRC)/sa_gravity.h  $(SRC)/mygetopt.h

OPTIONS  = $(OPTIMIZE)
CFLAGS   = $(OPTIONS) $(LAPACK_INCL) $(MPICHINCL) $(DNEST_INCL) $(FFTW_INCL) $(GSL_INCL)
LIBS     = $(LAPACK_LIBS) $(MPICHLIB) $(DNEST_LIBS) $(FFTW_LIBS) $(GSL_LIBS)

$(EXEC):$(OBJS)
	$(CC) $(OBJS) $(LIBS) -o $@
	
	# install plotting interface
	cd $(ANAL) && python -m pip install --no-build-isolation .
$(OBJS): $(INCL)

clean:
	rm -f $(OBJS) $(EXEC)
