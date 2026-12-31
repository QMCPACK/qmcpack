//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//////////////////////////////////////////////////////////////////////////////////////

#ifndef QMCPLUSPLUS_HDF_BOOLEAN_H
#define QMCPLUSPLUS_HDF_BOOLEAN_H

#include "hdf_dataproxy.h"

namespace qmcplusplus
{
/// Opt in to the scalar FALSE/TRUE enum recognized by h5py. Plain bool still writes an integer.
struct hdf_bool_enum
{
  bool value;
};

template<>
struct h5data_proxy<hdf_bool_enum>
{
  explicit h5data_proxy(const hdf_bool_enum&) {}

  bool write(const hdf_bool_enum& data, hid_t group, const std::string& name, hid_t xfer_plist) const
  {
    if (group < 0)
      return true;

    const hid_t type       = H5Tenum_create(H5T_NATIVE_UCHAR);
    const unsigned char no = 0, yes = 1, stored = data.value ? yes : no;
    if (H5Tenum_insert(type, "FALSE", &no) < 0 || H5Tenum_insert(type, "TRUE", &yes) < 0)
    {
      H5Tclose(type);
      return false;
    }

    const hid_t space = H5Screate(H5S_SCALAR);
    hid_t dataset     = H5Dopen(group, name.c_str(), H5P_DEFAULT);
    if (dataset < 0)
      dataset = H5Dcreate(group, name.c_str(), type, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    const bool success = dataset >= 0 && H5Dwrite(dataset, type, space, H5S_ALL, xfer_plist, &stored) >= 0;
    if (dataset >= 0)
      H5Dclose(dataset);
    H5Sclose(space);
    H5Tclose(type);
    return success;
  }
};
} // namespace qmcplusplus
#endif
