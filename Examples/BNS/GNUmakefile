GRTECLYN_HOME ?= $(firstword $(wildcard \
    $(realpath ../../../GRTeclyn) \
    $(realpath ../../../../GRTeclyn)))
GRETE_HOME     = $(realpath ../..)

# Layout: <GRETE_ROOT>/{amrex,GRTeclyn,LORENE,grete/GRETE}
# From Examples/BNS that is three levels up.
GRETE_ROOT ?= $(realpath ../../..)

include $(GRTECLYN_HOME)/Tools/GNUMake/Make.defaults

EBASE = BNS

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
            $(realpath .)

# GRTeclyn's current source tree does not provide Source/*/Make.package
# manifests. Follow its example GNUmakefiles and discover files directly.
CEXE_sources += $(notdir $(foreach dir, $(src_dirs), $(wildcard $(dir)/*.cpp)))
CEXE_headers += $(notdir $(foreach dir, $(src_dirs), $(wildcard $(dir)/*.hpp)))
CEXE_headers += $(notdir $(foreach dir, $(src_dirs), $(wildcard $(dir)/*.impl.hpp)))
VPATH_LOCATIONS += $(src_dirs)
INCLUDE_LOCATIONS += $(realpath .) $(src_dirs)

# --- LORENE ------------------------------------------------------------
# This executable does not link LORENE: it evolves from an
# initial-data checkpoint written once by Tools/LoreneToAMReX
# (amr.restart = <chk dir>), so it builds wherever AMReX/GRTeclyn build
# (GPU builds included). See README.md.
# ---------------------------------------------------------------------

include $(GRTECLYN_HOME)/Tools/GNUMake/Make.rules
