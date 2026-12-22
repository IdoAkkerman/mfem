// Copyright (c) 2010-2026, Lawrence Livermore National Security, LLC. Produced
// at the Lawrence Livermore National Laboratory. All Rights reserved. See files
// LICENSE and NOTICE for details. LLNL-CODE-806117.
//
// This file is part of the MFEM library. For more information and source code
// availability visit https://mfem.org.
//
// MFEM is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license. We welcome feedback and contributions, see file
// CONTRIBUTING.md for details.

// Main of pceed_tests: the [Parallel] tests of the ceed/ directory, with a
// libCEED device (option --device, default ceed-cpu).

#define CATCH_CONFIG_NOSTDOUT
#define CATCH_CONFIG_RUNNER
#include "mfem.hpp"
#include "catch.hpp"
#include <fstream>

#ifndef MFEM_USE_MPI
#error "This test should be disabled without MFEM_USE_MPI!"
#endif

namespace Catch
{
std::ofstream null_stream;
std::ostream& cout() { return mfem::Mpi::Root() ? std::cout : null_stream; }
std::ostream& cerr() { return mfem::Mpi::Root() ? std::cerr : null_stream; }
std::ostream& clog() { return mfem::Mpi::Root() ? std::clog : null_stream; }
}

int main(int argc, char *argv[])
{
   mfem::Mpi::Init();
   mfem::Hypre::Init();
   Catch::Session session;
   std::string device_str("ceed-cpu");
   using namespace Catch::clara;
   auto cli = session.cli()
              | Opt(device_str, "device_string")
              ["--device"]
              ("CEED device string (default: ceed-cpu)");
   session.cli(cli);
   int result = session.applyCommandLine(argc, argv);
   if (result != 0) { return result; }
   auto cfg = session.configData();
   cfg.testsOrTags.push_back("[Parallel]");
   session.useConfigData(cfg);
   mfem::Device device(device_str.c_str());
   if (!mfem::Mpi::Root()) { mfem::out.Disable(); }
   return session.run();
}
