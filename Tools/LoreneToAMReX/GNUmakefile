GRTECLYN_HOME ?= $(firstword $(wildcard \
    $(realpath ../../../GRTeclyn) \
    $(realpath ../../../../GRTeclyn)))
GRETE_HOME     = $(realpath ../..)

# Layout: <GRETE_ROOT>/{amrex,GRTeclyn,LORENE,grete/GRETE}
# From Examples/BNS that is three levels up.
GRETE_ROOT ?= $(realpath ../../..)

include $(GRTECLYN_HOME)/Tools/GNUMake/Make.defaults

EBASE = LoreneToAMReX
# Distinct name: VPATH includes Examples/BNS, whose own tmp_build_dir
# would otherwise satisfy (and suppress) this build's generated headers.
TMP_BUILD_DIR = tmp_build_lorene_to_amrex

AMREX_HOME ?= $(firstword $(wildcard \
    $(realpath ../../../amrex) \
    $(realpath ../../../../amrex)))
USE_RPATH = TRUE

include $(GRTECLYN_HOME)/Tools/GNUMake/Make.defs

include $(AMREX_HOME)/Src/Base/Make.package
include $(AMREX_HOME)/Src/Boundary/Make.package
include $(AMREX_HOME)/Src/AmrCore/Make.package
include $(AMREX_HOME)/Src/Amr/Make.package

GRTECLYN_SOURCE = $(GRTECLYN_HOME)/Source
GRETE_SOURCE    = $(GRETE_HOME)/Source

src_dirs := $(GRTECLYN_SOURCE)/BlackHoles \
            $(GRTECLYN_SOURCE)/CCZ4 \
            $(GRTECLYN_SOURCE)/Grids \
            $(GRTECLYN_SOURCE)/GRTeclynCore \
            $(GRTECLYN_SOURCE)/IO \
            $(GRTECLYN_SOURCE)/Maths \
            $(GRTECLYN_SOURCE)/Matter \
            $(GRTECLYN_SOURCE)/ParticleInterpolator \
            $(GRTECLYN_SOURCE)/Tagging \
            $(GRETE_SOURCE)/GRMHD \
            $(GRETE_HOME)/Examples/BNS

# GRTeclyn's current source tree does not provide Source/*/Make.package
# manifests. Follow its example GNUmakefiles and discover files directly.
CEXE_sources += $(notdir $(foreach dir, $(src_dirs), $(wildcard $(dir)/*.cpp)))
CEXE_headers += $(notdir $(foreach dir, $(src_dirs), $(wildcard $(dir)/*.hpp)))
CEXE_headers += $(notdir $(foreach dir, $(src_dirs), $(wildcard $(dir)/*.impl.hpp)))
VPATH_LOCATIONS += $(src_dirs)
INCLUDE_LOCATIONS += $(realpath .) $(src_dirs)

# --- LORENE (required here) -----------------------------------------
LORENE_HOME ?= $(GRETE_ROOT)/LORENE
ifeq ($(wildcard $(LORENE_HOME)/Lib/liblorene.a),)
  $(error LoreneToAMReX needs LORENE: set LORENE_HOME (expects $$LORENE_HOME/Lib/liblorene.a))
endif
# Note: AMReX/GRTeclyn GNUMake honours CPPFLAGS / LDFLAGS in its compile
# and link recipes (Tools/GNUMake/Make.rules); it has no *_SPECIAL hooks.
CPPFLAGS           += -DHAVE_LORENE
CXXFLAGS           += -fopenmp
INCLUDE_LOCATIONS  += $(LORENE_HOME)/Export/C++/Include \
                      $(LORENE_HOME)/C++/Include
LIBRARY_LOCATIONS  += $(LORENE_HOME)/Lib \
                      $(if $(FFTW_HOME),$(FFTW_HOME)/lib) \
                      $(if $(GSL_HOME),$(GSL_HOME)/lib)
LIBRARIES          += -llorene_export -llorene -llorenef77 \
                      -llapack -lblas -lfftw3 -lgsl -lgslcblas -lgfortran
LDFLAGS            += -fopenmp
# ---------------------------------------------------------------------

include $(GRTECLYN_HOME)/Tools/GNUMake/Make.rules
