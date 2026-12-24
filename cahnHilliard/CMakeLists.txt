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

# Cahn-Hilliard reproduction (Gomez, Calo, Bazilevs, Hughes, CMAME 2008)

# Pointwise tangent of qf_cahn_hilliard.h vs. finite differences (serial)
add_mfem_miniapp(ch_qf_test
  MAIN ch_qf_test.cpp
  EXTRA_HEADERS qf_cahn_hilliard.h
  LIBRARIES mfem)

if (MFEM_USE_MPI)
  add_mfem_miniapp(cahn-hilliard
    MAIN cahn-hilliard.cpp
    EXTRA_SOURCES integrator.cpp monitor.cpp
    EXTRA_HEADERS integrator.hpp monitor.hpp qf_cahn_hilliard.h
      qf_cahn_hilliard_ceed.h
    LIBRARIES mfem)

  set(CH_SCRIPTS run_common.sh run_ch1.sh run_ch2.sh run_ch3.sh run_ch45.sh run_ch8.sh
      run_ch67.sh ch_post.py ceed_cmp.sh ceed_cmp.py)
  foreach(FILE_ ${CH_SCRIPTS})
    if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/${FILE_})
      configure_file(${FILE_} ${FILE_} COPYONLY)
    endif()
  endforeach()

  if (MFEM_ENABLE_TESTING)
    add_test(NAME ch_qf_test COMMAND $<TARGET_FILE:ch_qf_test>)
    # Element Jacobian vs. finite differences (parallel, small mesh)
    add_test(NAME cahn-hilliard-jac_np2
      COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:cahn-hilliard> -n 8 -a 300 -check-jac
      ${MPIEXEC_POSTFLAGS})
    # Smoke test: a few adaptive steps on 16^2; the energy must decrease
    add_test(NAME cahn-hilliard-smoke_np${MFEM_MPI_NP}
      COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} ${MFEM_MPI_NP}
      ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:cahn-hilliard> -n 16 -a 300 -ms 30 -no-pv
      -out ch_smoke -spd 0
      ${MPIEXEC_POSTFLAGS})
    set_tests_properties(cahn-hilliard-smoke_np${MFEM_MPI_NP} PROPERTIES
      PASS_REGULAR_EXPRESSION "monotone decay")
    if (MFEM_USE_CEED)
      # libCEED path on /cpu/self: residual and Jacobian action vs. the CPU
      # integrator, and a short run (matrix-free Jacobian, no preconditioner)
      add_test(NAME cahn-hilliard-ceed-check_np2
        COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:cahn-hilliard> -n 8 -a 300 -dev ceed-cpu -check-ceed
        ${MPIEXEC_POSTFLAGS})
      add_test(NAME cahn-hilliard-ceed-smoke_np2
        COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:cahn-hilliard> -n 16 -a 300 -ms 10 -no-pv
        -out ch_ceed_smoke -spd 0 -dev ceed-cpu -ceed -pc 0
        ${MPIEXEC_POSTFLAGS})
      set_tests_properties(cahn-hilliard-ceed-smoke_np2 PROPERTIES
        PASS_REGULAR_EXPRESSION "monotone decay")
    endif()
  endif()
endif()
