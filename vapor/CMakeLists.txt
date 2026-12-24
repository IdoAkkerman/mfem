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

# Thermal NSK reproduction (Liu, Landis, Gomez, Hughes, CMAME 2015)

# Pointwise physics of qf_vapor.h vs. finite differences (serial)
add_mfem_miniapp(vapor_qf_test
  MAIN vapor_qf_test.cpp
  EXTRA_HEADERS qf_vapor.h
  LIBRARIES mfem)

if (MFEM_USE_MPI)
  add_mfem_miniapp(vapor
    MAIN vapor.cpp
    EXTRA_SOURCES integrator.cpp monitor.cpp
    EXTRA_HEADERS integrator.hpp monitor.hpp qf_vapor.h qf_vapor_ceed.h
      mms.hpp
    LIBRARIES mfem)

  file(GLOB VAPOR_SCRIPTS RELATIVE ${CMAKE_CURRENT_SOURCE_DIR}
       ${CMAKE_CURRENT_SOURCE_DIR}/*.sh ${CMAKE_CURRENT_SOURCE_DIR}/*.py)
  foreach(FILE_ ${VAPOR_SCRIPTS})
    configure_file(${FILE_} ${FILE_} COPYONLY)
  endforeach()

  if (MFEM_ENABLE_TESTING)
    add_test(NAME vapor_qf_test COMMAND $<TARGET_FILE:vapor_qf_test>)
    # Assembled Jacobian vs. finite differences: periodic 1D and walls in 2D
    add_test(NAME vapor-jac-1d_np2
      COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:vapor> -p bubbles -n 64 -check-jac
      ${MPIEXEC_POSTFLAGS})
    add_test(NAME vapor-jac-2d_np2
      COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:vapor> -p boil -n 16 -We 2000 -check-jac
      ${MPIEXEC_POSTFLAGS})
    # Smoke test: two bubbles on a coarse 1D mesh; the entropy must decrease
    add_test(NAME vapor-smoke_np${MFEM_MPI_NP}
      COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} ${MFEM_MPI_NP}
      ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:vapor> -p bubbles -n 400 -We 400 -dt 1e-2 -tf 0.3
      -out vapor_smoke
      ${MPIEXEC_POSTFLAGS})
    set_tests_properties(vapor-smoke_np${MFEM_MPI_NP} PROPERTIES
      PASS_REGULAR_EXPRESSION "monotone entropy decay")
    # Closed 2D box (no-slip, adiabatic walls): the entropy must decrease
    add_test(NAME vapor-walls-2d_np2
      COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:vapor> -p tgrad -n 16 -We 500 -Re 100 -adiab -dt 1e-2
      -ms 5 -out vapor_walls
      ${MPIEXEC_POSTFLAGS})
    set_tests_properties(vapor-walls-2d_np2 PROPERTIES
      PASS_REGULAR_EXPRESSION "monotone entropy decay")
    if (MFEM_USE_CEED)
      # libCEED path on /cpu/self: residual and Jacobian action vs. the CPU
      # integrator (2D walls), and a short 1D run with the matrix-free
      # Jacobian and no preconditioner
      add_test(NAME vapor-ceed-check_np2
        COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:vapor> -p boil -n 8 -We 2000 -dev ceed-cpu -check-ceed
        ${MPIEXEC_POSTFLAGS})
      add_test(NAME vapor-ceed-smoke_np2
        COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:vapor> -p bubbles -n 100 -We 400 -dt 1e-2 -ms 5
        -out vapor_ceed_smoke -dev ceed-cpu -ceed -pc 0
        ${MPIEXEC_POSTFLAGS})
      set_tests_properties(vapor-ceed-smoke_np2 PROPERTIES
        PASS_REGULAR_EXPRESSION "monotone entropy decay")
    endif()
  endif()
endif()
