// This file is part of the RBVMS application. For more information and source
// code availability visit https://idoakkerman.github.io/
//
// RBVMS is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license.
//------------------------------------------------------------------------------
//
// Builds the dambreak case library (dambreak.c) with the C++ compiler, for the
// CMake sample run. The functions keep their C names (extern "C"), so that
// rbvms-ls can load them with -l.

#include <math.h>
#include <stdio.h>

extern "C"
{
#include "dambreak.c"
}
