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

add_mfem_miniapp(rbvms-ls
  MAIN rbvms-ls.cpp
  EXTRA_SOURCES integrator.cpp dist_solver.cpp
  EXTRA_HEADERS integrator.hpp dist_solver.hpp qf_rbvms_ls.h qf_rbvms_ls_ceed.h
                ../tudship-util.hpp
  LIBRARIES mfem)

add_mfem_miniapp(rbvms-ls-hdiv
  MAIN rbvms-ls-hdiv.cpp
  EXTRA_SOURCES integrator_hdiv.cpp dist_solver.cpp
  EXTRA_HEADERS integrator_hdiv.hpp dist_solver.hpp qf_rbvms_ls_hdiv.h
                qf_rbvms_ls_hdiv_ceed.h ../tudship-util.hpp
  LIBRARIES mfem)

add_mfem_miniapp(rbvms-ls-hdiv-split
  MAIN rbvms-ls-hdiv-split.cpp
  EXTRA_SOURCES integrator_hdiv.cpp dist_solver.cpp split_output.cpp
  EXTRA_HEADERS integrator_hdiv.hpp dist_solver.hpp split_output.hpp
                qf_rbvms_ls_hdiv.h qf_rbvms_ls_hdiv_ceed.h ../tudship-util.hpp
  LIBRARIES mfem)

add_mfem_miniapp(rbvms-ls-hdiv-sharp
  MAIN rbvms-ls-hdiv-sharp.cpp
  EXTRA_SOURCES integrator_hdiv_sharp.cpp integrator_hdiv.cpp dist_solver.cpp
                split_output.cpp
  EXTRA_HEADERS integrator_hdiv_sharp.hpp integrator_hdiv.hpp dist_solver.hpp
                split_output.hpp qf_rbvms_ls_hdiv.h qf_rbvms_ls_hdiv_ceed.h
                ../tudship-util.hpp
  LIBRARIES mfem)

add_custom_command(OUTPUT "${PROJECT_BINARY_DIR}/buildInfo.hpp"
                   COMMAND /bin/bash "${PROJECT_SOURCE_DIR}/buildInfo.sh" "${PROJECT_BINARY_DIR}/buildInfo.hpp"
                   COMMENT "Getting git info")

add_custom_target(buildInfo
    DEPENDS "${PROJECT_BINARY_DIR}/buildInfo.hpp"
)

add_dependencies(rbvms-tudship buildInfo)

set(rbvms_ls_FILES
    README.md
    dambreak.geo
    dambreak.c
    dambreak.sh
    ldc.c
    mms.c
)

set(COPY_OUTPUTS)

foreach(FILE_ ${rbvms_ls_FILES})
    set(SRC "${CMAKE_CURRENT_SOURCE_DIR}/${FILE_}")
    set(DST "${CMAKE_CURRENT_BINARY_DIR}/${FILE_}")

    add_custom_command(
        OUTPUT "${DST}"
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
                "${SRC}" "${DST}"
        DEPENDS "${SRC}"
        COMMENT "Copying ${FILE_}"
        VERBATIM
    )

    list(APPEND COPY_OUTPUTS "${DST}")
endforeach()

add_custom_target(rbvms-ls-files ALL
    DEPENDS ${COPY_OUTPUTS}
)

add_dependencies(rbvms-ls rbvms-ls-files)
add_dependencies(rbvms-ls-hdiv rbvms-ls-files)
add_dependencies(rbvms-ls-hdiv-split rbvms-ls-files)
add_dependencies(rbvms-ls-hdiv-sharp rbvms-ls-files)

# Checks of the pointwise physics (qf_rbvms_ls.h) and of the refactored
# integrators against the original code
add_mfem_miniapp(rbvms_ls_test
  MAIN test/rbvms_ls_test.cpp
  EXTRA_SOURCES integrator.cpp dist_solver.cpp test/ref_integrator.cpp
  EXTRA_HEADERS integrator.hpp dist_solver.hpp qf_rbvms_ls.h
                test/ref_integrator.hpp
  LIBRARIES mfem)

# libCEED path vs CPU path: residual and Jacobian action at random states
add_mfem_miniapp(rbvms_ls_ceed_test
  MAIN test/rbvms_ls_ceed_test.cpp
  EXTRA_SOURCES integrator.cpp dist_solver.cpp
  EXTRA_HEADERS integrator.hpp dist_solver.hpp qf_rbvms_ls.h
                qf_rbvms_ls_ceed.h
  LIBRARIES mfem)

# Checks of the pointwise physics of the H(div) solvers (qf_rbvms_ls_hdiv.h)
# and of the refactored H(div) integrators against the original code
add_mfem_miniapp(rbvms_ls_hdiv_test
  MAIN test/rbvms_ls_hdiv_test.cpp
  EXTRA_SOURCES integrator_hdiv.cpp integrator_hdiv_sharp.cpp dist_solver.cpp
                test/ref_integrator_hdiv.cpp test/ref_integrator_hdiv_sharp.cpp
  EXTRA_HEADERS integrator_hdiv.hpp integrator_hdiv_sharp.hpp dist_solver.hpp
                qf_rbvms_ls_hdiv.h qf_rbvms_ls_hdiv_ceed.h
                test/ref_integrator_hdiv.hpp test/ref_integrator_hdiv_sharp.hpp
  LIBRARIES mfem)

# libCEED path of rbvms-ls-hdiv vs CPU path: residual and Jacobian action
add_mfem_miniapp(rbvms_ls_hdiv_ceed_test
  MAIN test/rbvms_ls_hdiv_ceed_test.cpp
  EXTRA_SOURCES integrator_hdiv.cpp dist_solver.cpp
  EXTRA_HEADERS integrator_hdiv.hpp dist_solver.hpp qf_rbvms_ls_hdiv.h
                qf_rbvms_ls_hdiv_ceed.h
  LIBRARIES mfem)

# Case library of the dambreak (used by the sample run)
add_library(rbvms-ls-dambreak SHARED dambreak_lib.cpp)
set_target_properties(rbvms-ls-dambreak PROPERTIES OUTPUT_NAME dambreak PREFIX "")
target_link_libraries(rbvms-ls-dambreak m)
add_dependencies(rbvms-ls rbvms-ls-dambreak)
add_dependencies(rbvms-ls-hdiv rbvms-ls-dambreak)

if (MFEM_ENABLE_TESTING)
   add_test(NAME rbvms_ls_test
            COMMAND $<TARGET_FILE:rbvms_ls_test> -d ${PROJECT_SOURCE_DIR}/data)
   add_test(NAME rbvms_ls_hdiv_test
            COMMAND $<TARGET_FILE:rbvms_ls_hdiv_test> -d ${PROJECT_SOURCE_DIR}/data)
   if (MFEM_USE_CEED)
      add_test(NAME rbvms_ls_ceed_test
               COMMAND $<TARGET_FILE:rbvms_ls_ceed_test> -d ceed-cpu
               -dd ${PROJECT_SOURCE_DIR}/data)
      add_test(NAME rbvms_ls_hdiv_ceed_test
               COMMAND $<TARGET_FILE:rbvms_ls_hdiv_ceed_test> -d ceed-cpu
               -dd ${PROJECT_SOURCE_DIR}/data)
      # Short H(div) dambreak with the libCEED path (/cpu/self), checked
      # against the CPU path before every step (-cc, exit code 2 if not)
      add_test(NAME rbvms-ls-hdiv-dambreak-ceed
               COMMAND $<TARGET_FILE:rbvms-ls-hdiv>
               -l $<TARGET_FILE:rbvms-ls-dambreak>
               -m ${PROJECT_SOURCE_DIR}/data/square-nurbs.mesh -r 2 -o 1
               --slip-bdr 1 -s 45 -dt 0.01 -tf 0.02 -dtv 0.1 -nsk0 1
               -pc 0 -lt 1e-8 -li 1000 -kd 1000 -d ceed-cpu -ceed -cc)
      # Short dambreak with the libCEED path (/cpu/self)
      add_test(NAME rbvms-ls-dambreak-ceed
               COMMAND $<TARGET_FILE:rbvms-ls>
               -l $<TARGET_FILE:rbvms-ls-dambreak>
               -m ${PROJECT_SOURCE_DIR}/data/square-nurbs.mesh -r 2 -o 1
               --normal-bdr 1 -s 45 -dt 0.01 -tf 0.02 -dtv 0.1
               -nsk0 1 -nsk1 0 -lt 1e-6 -li 1000 -kd 1000
               -d ceed-cpu -ceed -jac 1 -pc 0)
   endif()
   if (MFEM_USE_MPI)
      # Short dambreak (README case, 2 steps on a coarser mesh)
      add_test(NAME rbvms-ls-dambreak_np${MFEM_MPI_NP}
               COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} ${MFEM_MPI_NP}
               ${MPIEXEC_PREFLAGS} $<TARGET_FILE:rbvms-ls>
               -l $<TARGET_FILE:rbvms-ls-dambreak>
               -m ${PROJECT_SOURCE_DIR}/data/square-nurbs.mesh -r 3 -o 1
               --normal-bdr 1 -s 45 -dt 0.01 -tf 0.02 -dtv 0.1
               -nsk0 1 -nsk1 0 -lt 1e-6
               ${MPIEXEC_POSTFLAGS})
      # Short H(div) dambreak (README case, 2 steps on a coarser mesh)
      add_test(NAME rbvms-ls-hdiv-dambreak_np${MFEM_MPI_NP}
               COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} ${MFEM_MPI_NP}
               ${MPIEXEC_PREFLAGS} $<TARGET_FILE:rbvms-ls-hdiv>
               -l $<TARGET_FILE:rbvms-ls-dambreak>
               -m ${PROJECT_SOURCE_DIR}/data/square-nurbs.mesh -r 3 -o 1
               --slip-bdr 1 -s 45 -dt 0.01 -tf 0.02 -dtv 0.1 -nsk0 1
               ${MPIEXEC_POSTFLAGS})
   endif()
endif()
