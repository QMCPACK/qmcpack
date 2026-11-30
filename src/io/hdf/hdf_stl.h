//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2024 QMCPACK developers.
//
// File developed by: Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Peter W. Doak, doakpw@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


#ifndef QMCPLUSPLUS_HDF_STL_INTERFACE_H
#define QMCPLUSPLUS_HDF_STL_INTERFACE_H

#include <vector>
#include <sstream>
#include <bitset>

namespace qmcplusplus
{
/** specialization for std::vector<T>
 *
 * Used with any T with a proper h5_space_type, e.g., intrinsic, TinyVector<T,D>, Tensor<T,D>
 */
template<typename T>
struct h5data_proxy<std::vector<T>> : public h5_space_type<T, 1>
{
  using FileSpace = h5_space_type<T, 1>;
  using FileSpace::dims;
  using FileSpace::get_address;
  using data_type = std::vector<T>;

  inline h5data_proxy(const data_type& a) { dims[0] = a.size(); }

  inline bool read(data_type& ref, hid_t grp, const std::string& aname, hid_t xfer_plist = H5P_DEFAULT)
  {
    if (!checkShapeConsistency<T>(grp, aname, FileSpace::rank, dims))
      ref.resize(dims[0]);
    return h5d_read(grp, aname, get_address(ref.data()), xfer_plist);
  }

  inline bool write(const data_type& ref, hid_t grp, const std::string& aname, hid_t xfer_plist = H5P_DEFAULT) const
  { return h5d_write(grp, aname.c_str(), FileSpace::rank, dims, get_address(ref.data()), xfer_plist); }

  inline bool write(const data_type& ref,
                    hid_t grp,
                    const std::string& aname,
                    const std::vector<hsize_t>& dvec,
                    hid_t xfer_plist) const
  { return h5d_write(grp, aname.c_str(), dvec.size(), dvec.data(), get_address(ref.data()), xfer_plist); }

  inline bool append(const data_type& ref,
                     hid_t grp,
                     const std::string& aname,
                     hsize_t& current_append_index,
                     hid_t xfer_plist = H5P_DEFAULT)
  {
    constexpr hsize_t rank = FileSpace::rank + 1;
    std::array<hsize_t, FileSpace::rank + 1> my_dims;
    // this is the dimension we are appending.
    my_dims[0]    = 1;
    int dim_index = 1;
    for (auto dim : dims)
    {
      my_dims[dim_index] = dim;
      ++dim_index;
    }
    return h5d_append(grp, aname.c_str(), current_append_index, rank, my_dims.data(), get_address(ref.data()), 1,
                      xfer_plist);
  }
};

/** specialization for std::vector<bool>
 *
 * Used with bool which doesn't have a h5 datatype we can use.
 */
template<>
struct h5data_proxy<std::vector<bool>> : public h5_space_type<char, 1>
{
  using FileSpace = h5_space_type<char, 1>;
  using FileSpace::dims;
  using FileSpace::get_address;
  using data_type = std::vector<bool>;

  inline h5data_proxy(const data_type& a) { dims[0] = a.size(); }

  inline bool read(data_type& ref, hid_t grp, const std::string& aname, hid_t xfer_plist = H5P_DEFAULT)
  {
    std::vector<char> temp_char_vec;
    if (!checkShapeConsistency<char>(grp, aname, FileSpace::rank, dims))
      temp_char_vec.resize(dims[0]);
    h5d_read(grp, aname, get_address(temp_char_vec.data()), xfer_plist);
    ref.resize(dims[0]);
    std::transform(temp_char_vec.begin(), temp_char_vec.end(), ref.begin(), [](auto& cval) { return cval > 0; });
    return true;
  }

  inline bool write(const data_type& ref, hid_t grp, const std::string& aname, hid_t xfer_plist = H5P_DEFAULT) const
  {
    std::vector<char> temp_char_vec(ref.size());
    std::transform(ref.begin(), ref.end(), temp_char_vec.begin(), [](bool bval) { return bval ? 1 : 0; });
    return h5d_write(grp, aname.c_str(), FileSpace::rank, dims, get_address(temp_char_vec.data()), xfer_plist);
  }

  inline bool write(const data_type& ref,
                    hid_t grp,
                    const std::string& aname,
                    const std::vector<hsize_t>& dvec,
                    hid_t xfer_plist) const
  {
    std::vector<char> temp_char_vec(ref.size());
    std::transform(ref.begin(), ref.end(), temp_char_vec.begin(), [](bool bval) { return bval ? 1 : 0; });
    return h5d_write(grp, aname.c_str(), dvec.size(), dvec.data(), get_address(temp_char_vec.data()), xfer_plist);
  }
};

/** specialization for std::bitset<N>
 */
template<std::size_t N>
struct h5data_proxy<std::bitset<N>>
{
  using data_type = std::bitset<N>;

  h5data_proxy(const data_type& a) {}

  inline bool read(data_type& ref, hid_t grp, const std::string& aname, hid_t xfer_plist = H5P_DEFAULT)
  {
    unsigned long c = ref.to_ulong();
    h5data_proxy<unsigned long> hc(c);
    if (hc.read(ref, grp, aname, xfer_plist))
    {
      ref = c;
      return true;
    }
    else
      return false;
  }

  inline bool write(const data_type& ref, hid_t grp, const std::string& aname, hid_t xfer_plist = H5P_DEFAULT) const
  {
    unsigned long c = ref.to_ulong();
    h5data_proxy<unsigned long> hc(c);
    return hc.write(ref, grp, aname, xfer_plist);
  }
};


/** A single fixed-length string element or a legacy array of native characters. */
template<>
struct h5data_proxy<std::string>
{
  using data_type = std::string;

  h5data_proxy(const data_type& a) {}

  inline bool read(data_type& ref, hid_t grp, const std::string& aname, hid_t xfer_plist = H5P_DEFAULT)
  {
    hid_t dataset = H5Dopen(grp, aname.c_str(), H5P_DEFAULT);
    if (dataset < 0)
      return false;
    hid_t datatype = H5Dget_type(dataset);
    if (datatype < 0)
    {
      H5Dclose(dataset);
      return false;
    }
    hid_t dataspace = H5Dget_space(dataset);
    if (dataspace < 0)
    {
      H5Tclose(datatype);
      H5Dclose(dataset);
      return false;
    }

    const hssize_t element_count = H5Sget_simple_extent_npoints(dataspace);
    H5Sclose(dataspace);

    hsize_t size = 0;
    if (element_count > 0 && H5Tequal(datatype, H5T_NATIVE_CHAR) > 0)
      size = element_count;
    else if (element_count == 1 && H5Tget_class(datatype) == H5T_STRING && H5Tis_variable_str(datatype) == 0)
      size = H5Tget_size(datatype);

    if (size == 0 || size > ref.max_size())
    {
      H5Tclose(datatype);
      H5Dclose(dataset);
      return false;
    }
    ref.resize(size);
    herr_t ret = H5Dread(dataset, datatype, H5S_ALL, H5S_ALL, xfer_plist, ref.data());
    H5Tclose(datatype);
    H5Dclose(dataset);
    return ret >= 0;
  }

  inline bool write(const data_type& ref, hid_t grp, const std::string& aname, hid_t xfer_plist = H5P_DEFAULT) const
  {
    hid_t str80 = H5Tcopy(H5T_C_S1);
    if (str80 < 0)
      return false;
    if (H5Tset_size(str80, ref.size()) < 0)
    {
      H5Tclose(str80);
      return false;
    }
    hsize_t dim = 1;

    herr_t ret = -1;
    hid_t h1   = H5Dopen(grp, aname.c_str(), H5P_DEFAULT);
    if (h1 < 0) // missing create one
    {
      hid_t dataspace = H5Screate_simple(1, &dim, NULL);
      if (dataspace < 0)
      {
        H5Tclose(str80);
        return false;
      }
      hid_t dataset = H5Dcreate(grp, aname.c_str(), str80, dataspace, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
      if (dataset < 0)
      {
        H5Sclose(dataspace);
        H5Tclose(str80);
        return false;
      }
      ret = H5Dwrite(dataset, str80, H5S_ALL, H5S_ALL, xfer_plist, ref.data());
      H5Sclose(dataspace);
      H5Dclose(dataset);
    }
    else
    {
      ret = H5Dwrite(h1, str80, H5S_ALL, H5S_ALL, xfer_plist, ref.data());
      H5Dclose(h1);
    }
    H5Tclose(str80);
    return ret >= 0;
  }
};

/// Specialization for vector of strings
template<>
struct h5data_proxy<std::vector<std::string>>
{
  using data_type = std::vector<std::string>;

  h5data_proxy(const data_type& a) {}

  inline bool read(data_type& ref, hid_t grp, const std::string& aname, hid_t xfer_plist = H5P_DEFAULT)
  {
    hid_t datatype = H5Tcopy(H5T_C_S1);
    if (datatype < 0)
      return false;
    if (H5Tset_size(datatype, H5T_VARIABLE) < 0)
    {
      H5Tclose(datatype);
      return false;
    }
    hid_t dataset = H5Dopen(grp, aname.c_str(), H5P_DEFAULT);
    std::vector<char*> char_list;
    herr_t ret = -1;
    if (dataset >= 0)
    {
      hsize_t dim_out = 0;
      hid_t dataspace = H5Dget_space(dataset);
      if (dataspace < 0)
      {
        H5Dclose(dataset);
        H5Tclose(datatype);
        return false;
      }
      if (H5Sget_simple_extent_ndims(dataspace) != 1 || H5Sget_simple_extent_dims(dataspace, &dim_out, nullptr) != 1 ||
          dim_out > char_list.max_size())
      {
        H5Sclose(dataspace);
        H5Dclose(dataset);
        H5Tclose(datatype);
        return false;
      }

      if (dim_out == 0)
      {
        H5Sclose(dataspace);
        H5Dclose(dataset);
        H5Tclose(datatype);
        return true;
      }

      char_list.resize(dim_out);
      ret = H5Dread(dataset, datatype, H5S_ALL, H5S_ALL, xfer_plist, char_list.data());

      if (ret >= 0)
      {
        for (std::size_t i = 0; i < dim_out; i++)
          ref.push_back(char_list[i]);
      }

      if (H5Dvlen_reclaim(datatype, dataspace, xfer_plist, char_list.data()) < 0)
        ret = -1;

      H5Sclose(dataspace);
      H5Dclose(dataset);
    }
    H5Tclose(datatype);

    return ret >= 0;
  }

  inline bool write(const data_type& ref, hid_t grp, const std::string& aname, hid_t xfer_plist = H5P_DEFAULT) const
  {
    // See the section in the HDF user's manual on datatypes,
    // particularly the subsection on strings.
    // (e.g. http://davis.lbl.gov/Manuals/HDF5-1.8.7/UG/11_Datatypes.html)
    // and stackoverflow
    // https://stackoverflow.com/questions/6184817/hdf5-inserting-a-set-of-strings-in-a-dataset
    hid_t datatype = H5Tcopy(H5T_C_S1);
    if (datatype < 0)
      return false;
    if (H5Tset_size(datatype, H5T_VARIABLE) < 0)
    {
      H5Tclose(datatype);
      return false;
    }
    hsize_t dim = ref.size();

    // Create vector of pointers to the actual string data
    std::vector<const char*> char_list;
    for (std::size_t i = 0; i < ref.size(); i++)
      char_list.push_back(ref[i].data());

    hid_t h1   = H5Dopen(grp, aname.c_str(), H5P_DEFAULT);
    herr_t ret = -1;
    if (h1 < 0) // missing create one
    {
      hid_t dataspace = H5Screate_simple(1, &dim, NULL);
      if (dataspace < 0)
      {
        H5Tclose(datatype);
        return false;
      }
      hid_t dataset = H5Dcreate(grp, aname.c_str(), datatype, dataspace, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
      if (dataset < 0)
      {
        H5Sclose(dataspace);
        H5Tclose(datatype);
        return false;
      }
      ret = H5Dwrite(dataset, datatype, H5S_ALL, H5S_ALL, xfer_plist, char_list.data());
      H5Sclose(dataspace);
      H5Dclose(dataset);
    }
    else
    {
      ret = H5Dwrite(h1, datatype, H5S_ALL, H5S_ALL, xfer_plist, char_list.data());
      H5Dclose(h1);
    }

    H5Tclose(datatype);
    return ret >= 0;
  }
};

template<>
struct h5data_proxy<std::ostringstream>
{
  using data_type = std::ostringstream;

  h5data_proxy(const data_type& a) {}

  inline bool read(data_type& ref, hid_t grp, char* name, hid_t xfer_plist = H5P_DEFAULT) { return false; }

  inline bool write(const data_type& ref, hid_t grp, const std::string& aname, hid_t xfer_plist = H5P_DEFAULT) const
  {
    std::string clone(ref.str());
    h5data_proxy<std::string> proxy(clone);
    return proxy.write(clone, grp, aname);
  }
};

} // namespace qmcplusplus
#endif
