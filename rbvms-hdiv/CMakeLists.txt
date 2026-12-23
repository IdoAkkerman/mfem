# This file is part of the RBVMS application. For more information and source
# code availability visit https://idoakkerman.github.io/
#
# RBVMS is free software; you can redistribute it and/or modify it under the
# terms of the BSD-3 license.

add_mfem_miniapp(rbvms-hdiv
  MAIN rbvms-hdiv.cpp
  EXTRA_SOURCES integrator.cpp
  EXTRA_HEADERS integrator.hpp problems.hpp mesh_util.hpp qf_rbvms_hdiv.h
                qf_rbvms_hdiv_ceed.h ../tudship-util.hpp
  LIBRARIES mfem)
add_dependencies(rbvms-hdiv buildInfo)

# Pointwise tangents and element Jacobians vs finite differences
add_mfem_miniapp(rbvms_hdiv_test
  MAIN rbvms_hdiv_test.cpp
  EXTRA_SOURCES integrator.cpp
  EXTRA_HEADERS integrator.hpp mesh_util.hpp qf_rbvms_hdiv.h
                qf_rbvms_hdiv_ceed.h
  LIBRARIES mfem)

# Centerline profiles of a lid-driven cavity solution (rbvms or rbvms-hdiv)
add_mfem_miniapp(ldc_sample
  MAIN ldc_sample.cpp
  LIBRARIES mfem)

add_custom_command(TARGET rbvms-hdiv POST_BUILD
                   COMMAND ${CMAKE_COMMAND} -E copy_if_different
                   ${CMAKE_CURRENT_SOURCE_DIR}/README.md README.md
                   COMMENT "copy: README.md")

if (MFEM_ENABLE_TESTING)
   add_test(NAME rbvms_hdiv_test
            COMMAND $<TARGET_FILE:rbvms_hdiv_test> -dd ${PROJECT_SOURCE_DIR}/data)
   # Short lid-driven cavity run (3 steps) with the finite-difference check
   # of the Jacobian
   add_test(NAME rbvms-hdiv-ldc_np${MFEM_MPI_NP}
            COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} ${MFEM_MPI_NP}
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:rbvms-hdiv>
            -m ${PROJECT_SOURCE_DIR}/data/square-nurbs.mesh -r 3 -o 1
            -p 1 -wbc 1 -dt 0.1 -tf 0.3 -fdc 1e-6
            ${MPIEXEC_POSTFLAGS})
   if (MFEM_USE_CEED)
      # The libCEED path on /cpu/self (no preconditioner), pressure order 2
      # with the viscous Hessian term; before each step the residual and the
      # Jacobian action are compared with the CPU evaluation (-cc)
      add_test(NAME rbvms-hdiv-ldc-ceed_np2
               COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 2
               ${MPIEXEC_PREFLAGS} $<TARGET_FILE:rbvms-hdiv>
               -m ${PROJECT_SOURCE_DIR}/data/square-nurbs.mesh -r 2 -o 2
               -p 1 -wbc 1 -dt 0.1 -tf 0.2 -d ceed-cpu -ceed -pc 0 -cc
               ${MPIEXEC_POSTFLAGS})
   endif()
endif()
