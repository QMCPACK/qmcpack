//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//////////////////////////////////////////////////////////////////////////////////////

#ifndef QMCPLUSPLUS_INPUT_SECTION_HDF_H
#define QMCPLUSPLUS_INPUT_SECTION_HDF_H

#include "InputSection.h"
#include "hdf/hdf_archive.h"
#include "hdf/hdf_boolean.h"

namespace qmcplusplus
{
/// Write the effective input value alongside a flag recording whether the XML supplied it.
/// Use for sections whose defaults are assigned in the estimator after XML parsing.
template<class T>
void writeInputParameter(hdf_archive& file, const InputSection& section, const std::string& key, const T& value)
{
  file.write(value, key);
  file.write(hdf_bool_enum{section.has(key)}, "_provenance/" + key);
}
} // namespace qmcplusplus
#endif
