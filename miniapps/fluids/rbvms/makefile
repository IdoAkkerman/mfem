# Copyright (c) 2010-2026, Lawrence Livermore National Security, LLC. Produced
# at the Lawrence Livermore National Laboratory. All Rights reserved. See files
# LICENSE and NOTICE for details. LLNL-CODE-806117.
#
# This file is part of the MFEM library. For more information and source code
# availability visit https://mfem.org.
#
# MFEM is free software; you can redistribute it and/or modify it under the
# terms of the BSD-3 license. We welcome feedback and contributions, see file
# CONTRIBUTING.md for details.

# Use the MFEM build directory
MFEM_DIR ?= ../../..
MFEM_BUILD_DIR ?= ../../..
MFEM_INSTALL_DIR ?= ../../../mfem
SRC = $(if $(MFEM_DIR:../..=),$(MFEM_DIR)/miniapps/fluids/rbvms/,)
CONFIG_MK = $(or $(wildcard $(MFEM_BUILD_DIR)/config/config.mk),\
   $(wildcard $(MFEM_INSTALL_DIR)/share/mfem/config.mk))

MFEM_LIB_FILE = mfem_is_not_built
-include $(CONFIG_MK)

RBVMS_COMMON_SRC = integrator.cpp
RBVMS_COMMON_OBJ = $(RBVMS_COMMON_SRC:.cpp=.o)

COMMON_LIB = -L$(MFEM_BUILD_DIR)/miniapps/common -lmfem-common

# If MFEM_SHARED is set, add the ../common rpath
COMMON_LIB += $(if $(MFEM_SHARED:YES=),,\
   $(MFEM_XLINKER)-rpath,$(abspath $(MFEM_BUILD_DIR)/miniapps/common))

SEQ_MINIAPPS = rbvms rbvms_qf_test
PAR_MINIAPPS = prbvms

ifeq ($(MFEM_USE_MPI),NO)
   MINIAPPS = $(SEQ_MINIAPPS)
else
   MINIAPPS = $(PAR_MINIAPPS) $(SEQ_MINIAPPS)
endif

.SUFFIXES:
.SUFFIXES: .o .cpp .mk
.PHONY: all lib-common clean clean-build clean-exec
# Keeping the *.o files fixes an issue with the MacOS version of 'make'.
.PRECIOUS: %.o

# Remove built-in rules
%: %.cpp
%.o: %.cpp

%: %.o $(RBVMS_COMMON_OBJ)
	$(MFEM_CXX) $(MFEM_LINK_FLAGS) $^ -o $@ $(MFEM_LIBS) $(COMMON_LIB)

%.o: $(SRC)%.cpp $(MFEM_LIB_FILE) $(CONFIG_MK) | lib-common
	$(MFEM_CXX) $(MFEM_FLAGS) -c $< -o $@

all: $(MINIAPPS)

# Rule for building lib-common
lib-common:
	$(MAKE) -C $(MFEM_BUILD_DIR)/miniapps/common

PAR_TEST_EXECS =
SEQ_TEST_EXECS = rbvms_qf_test
# Short lid-driven cavity run with the libCEED path (/cpu/self backend)
ifeq ($(MFEM_USE_CEED),YES)
   SEQ_TEST_EXECS += rbvms
endif
RBVMS_CEED_ARGS = -m ../../../data/square-nurbs.mesh --strong-bdr 1 -p 2 \
   -r 1 -o 2 -s 21 -dt 0.01 -tf 0.03 -d ceed-cpu -ceed -jac 1 -pc 0
MFEM_TESTS = TEST_EXECS
include $(MFEM_TEST_MK)

RUN_MPI = $(MFEM_MPIEXEC) $(MFEM_MPIEXEC_NP) $(MFEM_MPI_NP)

# Pointwise tangents of qf_rbvms.h vs. finite differences
rbvms_qf_test-test-seq: rbvms_qf_test
	@$(call mfem-test,$<,, RBVMS miniapp)

rbvms-test-seq: rbvms
	@$(call mfem-test,$<,, RBVMS miniapp (libCEED),$(RBVMS_CEED_ARGS),SKIP-NO-VIS)

# Generate an error message if the MFEM library is not built and exit
$(MFEM_LIB_FILE):
	$(error The MFEM library is not built)

clean: clean-build clean-exec

clean-build:
	rm -f *.o *~ $(MINIAPPS)
	rm -rf *.dSYM *.TVD.*breakpoints

clean-exec:
	@rm -rf tgv_out*.txt *_output ParaView Navier_Bifurcation_*
