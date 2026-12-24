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

# Isothermal NSK reproduction (Gomez, Hughes, Nogueira, Calo, CMAME 2010)

# Pointwise tangent of qf_kdvns.h vs. finite differences (serial)
add_mfem_miniapp(kd_qf_test
  MAIN kd_qf_test.cpp
  EXTRA_HEADERS qf_kdvns.h
  LIBRARIES mfem)

if (MFEM_USE_MPI)
  add_mfem_miniapp(kdvns
    MAIN kdvns.cpp
    EXTRA_SOURCES integrator.cpp monitor.cpp
    EXTRA_HEADERS integrator.hpp monitor.hpp solvers.hpp qf_kdvns.h
      qf_kdvns_ceed.h
    LIBRARIES mfem)

  set(KD_SCRIPTS run_common.sh run_k0.sh run_k1.sh run_k2.sh run_k34.sh
      kd_post.py ceed_cmp.sh ceed_cmp.py)
  foreach(FILE_ ${KD_SCRIPTS})
    if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/${FILE_})
      configure_file(${FILE_} ${FILE_} COPYONLY)
    endif()
  endforeach()

  if (MFEM_ENABLE_TESTING)
    add_test(NAME kd_qf_test COMMAND $<TARGET_FILE:kd_qf_test>)
    # Element Jacobian vs. finite differences (parallel, small mesh)
    add_test(NAME kdvns-jac_np2
      COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:kdvns> -ic 1 -n 8 -check-jac
      ${MPIEXEC_POSTFLAGS})
    # Smoke test: a few adaptive steps of K1 on 32^2; the energy must decrease
    add_test(NAME kdvns-smoke_np${MFEM_MPI_NP}
      COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} ${MFEM_MPI_NP}
      ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:kdvns> -ic 1 -n 32 -ms 15 -no-pv -spd 0 -out kd_smoke
      ${MPIEXEC_POSTFLAGS})
    set_tests_properties(kdvns-smoke_np${MFEM_MPI_NP} PROPERTIES
      PASS_REGULAR_EXPRESSION "monotone decay")
    if (MFEM_USE_CEED)
      # libCEED path on /cpu/self: residual and Jacobian action vs. the CPU
      # integrator, then a short run (matrix-free Jacobian, no
      # preconditioner)
      add_test(NAME kdvns-ceed-check_np2
        COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:kdvns> -ic 1 -n 8 -dev ceed-cpu -check-ceed
        ${MPIEXEC_POSTFLAGS})
      add_test(NAME kdvns-ceed-smoke_np2
        COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:kdvns> -ic 1 -n 16 -ms 8 -no-pv -spd 0
        -out kd_ceed_smoke -dev ceed-cpu -ceed -pc 0
        ${MPIEXEC_POSTFLAGS})
      set_tests_properties(kdvns-ceed-smoke_np2 PROPERTIES
        PASS_REGULAR_EXPRESSION "monotone decay")
    endif()
  endif()
endif()
