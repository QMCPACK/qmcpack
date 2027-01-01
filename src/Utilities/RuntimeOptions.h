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

#include <string>
#include <string_view>
#include "config.h"
#include "Message/UniformCommunicateError.h"
#include "Utilities/ModernStringUtils.hpp"
#include "OutputManager.h"

namespace qmcplusplus
{

// Simple struct that tracks (@TODO: future) runtime options for the project:
// - mixed precision,
// - complex
struct RuntimeOptions
{
  bool is_complex;
  bool is_mixed_precision;

  // Default constructor follows current compile-time options
  // @TODO: remove this at the end of the complex/mixed precision integrations
  RuntimeOptions()
      : is_complex(
#ifdef QMC_COMPLEX
            true
#else
            false
#endif
            ),
        is_mixed_precision(
#ifdef MIXED_PRECISION
            true
#else
            false
#endif
        )
  {}

  /** Resolve whether to use FP32 for a feature given its optional local XML precision attribute.
   *  If local_precision is empty, returns is_mixed_precision (global setting or build default).
   *  Otherwise, local_precision overrides the global setting ("fp32" or "fp64", plus optional
   *  legacy aliases "single"/"float"/"double"). In MIXED_PRECISION builds, FP64 is overridden to FP32.
   */
  bool useFP32(const std::string& local_precision,
               std::string_view context  = "",
               bool allow_legacy_aliases = false) const
  {
    const std::string prec = lowerCase(local_precision);
    if (prec.empty())
      return is_mixed_precision;

    bool requested_fp32 = false;
    if (prec == "fp32" || (allow_legacy_aliases && (prec == "single" || prec == "float")))
      requested_fp32 = true;
    else if (prec == "fp64" || (allow_legacy_aliases && prec == "double"))
      requested_fp32 = false;
    else
    {
      std::string msg;
      if (!context.empty())
        msg = std::string(context) + ": ";
      msg += "precision must be 'fp32' or 'fp64'";
      if (allow_legacy_aliases)
        msg += " (or legacy 'single'/'float'/'double')";
      msg += ", got '" + local_precision + "'.";
      throw UniformCommunicateError(msg);
    }

#if defined(MIXED_PRECISION)
    if (!requested_fp32)
    {
      app_log() << "  MIXED_PRECISION=1: overwriting "
                << (context.empty() ? std::string("precision") : std::string(context) + " precision") << " from '"
                << local_precision << "' to fp32." << std::endl;
      return true;
    }
#endif
    return requested_fp32;
  }
};

} // namespace qmcplusplus

#endif
