//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2023 QMCPACK developers.
//
// File developed by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//
// File created by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//
//////////////////////////////////////////////////////////////////////////////////////


#include "OMPDeviceManager.h"
#include <stdexcept>
#include <string>
#include <omp.h>
#include "config.h"
#include "OutputManager.h"
#include "Common/determineDefaultDeviceNum.h"

namespace qmcplusplus
{

OMPDeviceManager::OMPDeviceManager(int& default_device_num, int& num_devices, int local_rank, int local_size)
    : omp_default_device_num(-1), omp_device_count(omp_get_num_devices())
{
  if (num_devices == 0)
    num_devices = omp_device_count;
  else if (num_devices != omp_device_count)
  {
    std::string msg = "Inconsistent number of OpenMP devices with the previous record! Previously " +
        std::to_string(num_devices) + ", now " + std::to_string(omp_device_count) + ".";
    // The OpenMP runtime only counts the devices that can run the offload code in the binary.
    if (omp_device_count < num_devices)
      msg += " Check that QMC_GPU_ARCHS used to build this binary covers the GPUs of this node.";
    throw std::runtime_error(msg);
  }
  if (omp_device_count > local_size)
    app_warning() << "More OpenMP devices than the number of MPI ranks. "
                  << "Some devices will be left idle.\n"
                  << "There is potential performance issue with the GPU affinity.\n";
  if (num_devices > 0)
  {
    omp_default_device_num = determineDefaultDeviceNum(omp_device_count, local_rank, local_size);
    if (default_device_num < 0)
      default_device_num = omp_default_device_num;
    else if (default_device_num != omp_default_device_num)
      throw std::runtime_error("Inconsistent assigned OpenMP devices with the previous record!");
    omp_set_default_device(omp_default_device_num);
  }
}

void OMPDeviceManager::printInfo() const
{
  app_summary() << "  OpenMP target offload to accelerators build option is enabled" << std::endl;
#if defined(QMC_OFFLOAD_MEM_ASSOCIATED)
  app_log() << "    Using omp_target_associate_ptr for memory mapping" << std::endl;
#endif
}

} // namespace qmcplusplus
