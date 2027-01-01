//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2017 Jeongnim Kim and QMCPACK developers.
//
// File developed by: William F Godoy, godoywf@ornl.gov, Oak Ridge National Laboratory
//
// File created by: William F Godoy, godoywf@ornl.gov, Oak Ridge National Laboratory
//////////////////////////////////////////////////////////////////////////////////////

#ifndef QMCPLUSPLUS_RUNTIMEOPTIONS_H__
#define QMCPLUSPLUS_RUNTIMEOPTIONS_H__

#include "config.h"

namespace qmcplusplus
{

enum class Precision
{
  FP64,
  FP32
};

// Simple struct that tracks runtime options for the project:
// - complex
// - precision
struct RuntimeOptions
{
  bool is_complex;
  Precision precision;

  // Default constructor follows current compile-time options
  RuntimeOptions()
      : is_complex(
#ifdef QMC_COMPLEX
            true
#else
            false
#endif
            ),
        precision(
#ifdef MIXED_PRECISION
            Precision::FP32
#else
            Precision::FP64
#endif
        )
  {}
};

} // namespace qmcplusplus

#endif
