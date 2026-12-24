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

# Reproduction of Shakib, Hughes & Johan (1991) and Hauke & Hughes (1998),
# see PLAN.md.

add_mfem_miniapp(shakib_qf_test
  MAIN shakib_qf_test.cpp
  EXTRA_SOURCES integrator.cpp
  EXTRA_HEADERS qf_shakib.h qf_shakib_ceed.h integrator.hpp
  LIBRARIES mfem)

add_test(NAME shakib_qf_test COMMAND $<TARGET_FILE:shakib_qf_test>)

add_mfem_miniapp(shakib
  MAIN shakib.cpp
  EXTRA_SOURCES integrator.cpp
  EXTRA_HEADERS qf_shakib.h qf_shakib_ceed.h integrator.hpp cases.hpp
  LIBRARIES mfem)

add_mfem_miniapp(shakib-s1
  MAIN shakib-s1.cpp
  EXTRA_HEADERS qf_shakib.h
  LIBRARIES mfem)
add_test(NAME shakib_s1 COMMAND $<TARGET_FILE:shakib-s1> -nmax 256 -o shakib_s1_test)

# Smoke test: S2 (1D Mach-2 shock, entropy variables, DC-Quad), 20 pseudo-steps;
# fails unless the steady residual has dropped by 1e3.
add_test(NAME shakib_S2_np${MFEM_MPI_NP}
  COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} ${MFEM_MPI_NP} $<TARGET_FILE:shakib>
  -case S2 -dc quad -dcz 0 -cfl 10 -ts 20 -vs -1 -pe 0 -o shakib_smoke -check 1e-3)

if (MFEM_USE_CEED)
  # libCEED path of the volume integrator on /cpu/self (only in libCEED
  # builds): S2 as the smoke test above, with the matrix-free Jacobian and
  # GMRES without a preconditioner; and the operator check (residual and
  # Jacobian action vs. the CPU integrator; U set, -crows 0: all three
  # constraint maps).
  add_test(NAME shakib_ceed_S2_np2
    COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 2 $<TARGET_FILE:shakib>
    -case S2 -dc quad -dcz 0 -cfl 10 -ts 20 -vs -1 -pe 0 -o shakib_ceed_smoke
    -check 1e-3 -d ceed-cpu -ceed -pc -1 -kdim 300 -lit 3000)
  add_test(NAME shakib_ceed_check_np2
    COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 2 $<TARGET_FILE:shakib>
    -case S5 -vars U -crows 0 -dc quad -dcz 0 -cfl 10 -d ceed-cpu -check-ceed)
endif()
