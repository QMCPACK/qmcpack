//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2026 QMCPACK developers.
//
// File developed by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//
// File created by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//////////////////////////////////////////////////////////////////////////////////////

#ifndef QMCPLUSPLUS_SCOPEDSTREAMFORMAT_H
#define QMCPLUSPLUS_SCOPEDSTREAMFORMAT_H

#include <ios>
#include <ostream>

namespace qmcplusplus
{

/** RAII guard that saves a std::ostream's formatting state and restores it on scope exit. */
class ScopedStreamFormat
{
public:
  explicit ScopedStreamFormat(std::ostream& stream)
      : stream_(stream), flags_(stream.flags()), precision_(stream.precision()), fill_(stream.fill())
  {}

  ScopedStreamFormat(const ScopedStreamFormat&)            = delete;
  ScopedStreamFormat& operator=(const ScopedStreamFormat&) = delete;

  ~ScopedStreamFormat()
  {
    stream_.flags(flags_);
    stream_.precision(precision_);
    stream_.fill(fill_);
  }

private:
  std::ostream& stream_;
  std::ios_base::fmtflags flags_;
  std::streamsize precision_;
  char fill_;
};

} // namespace qmcplusplus

#endif
