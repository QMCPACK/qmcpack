//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2016 Jeongnim Kim and QMCPACK developers.
//
// File developed by: Ken Esler, kpesler@gmail.com, University of Illinois at Urbana-Champaign
//                    Miguel Morales, moralessilva2@llnl.gov, Lawrence Livermore National Laboratory
//                    Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Ye Luo, yeluo@anl.gov, Argonne National Laboratory
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


#include "CostFunction.h"
#include "OhmmsPETE/OhmmsVectorOperators.h"
#include "Particle/MCWalkerConfiguration.h"
#include "OhmmsData/AttributeSet.h"
#include "OhmmsData/ParameterSet.h"
#include "OhmmsData/XMLParsingString.h"
#include "Message/CommOperators.h"
#include "Message/UniformCommunicateError.h"
#include "OhmmsData/Libxml2Doc.h"
#include <array>

#include "Particle/MCSample.h"
#include "Particle/SampleStack.h"
#include "QMCDrivers/WFOpt/CostFunctionCrowdData.h"
#include "Concurrency/ParallelExecutor.hpp"
#include "Platforms/CPU/BLAS.hpp"
#include "Utilities/FairDivide.h"
#include <algorithm>
#include <stdexcept>

namespace qmcplusplus
{
CostFunction::CostFunction(ParticleSet& w,
                                               TrialWaveFunction& psi,
                                               QMCHamiltonian& h,
                                               SampleStack& samples,
                                               const std::vector<int>& walkers_per_crowd,
                                               Communicate& comm)
    : MPIObjectBase(comm),
      reportH5(false),
      CI_Opt(false),
      W(w),
      Psi(psi),
      H(h),
      PowerE(2),
      NumSamples(0),
      w_en(0.9),
      w_var(0.1),
      w_abs(0.0),
      w_w(0.0),
      MaxWeight(1e6),
      w_beta(0.0),
      vmc_or_dmc(2.0),
      needGrads(true),
      targetExcitedStr("no"),
      targetExcited(false),
      omega_shift(0.0),
      msg_stream(nullptr),
      m_wfPtr(nullptr),
      m_doc_out(nullptr),
      samples_(samples),
      walkers_per_crowd_(walkers_per_crowd),
      check_config_timer_(createGlobalTimer("CostFunction::checkConfigurations", timer_level_medium)),
      corr_sampling_timer_(createGlobalTimer("CostFunction::correlatedSampling", timer_level_medium)),
      fill_timer_(createGlobalTimer("CostFunction::fillOverlapHamiltonianMatrices", timer_level_medium)),
      do_override_output(true)

{
  if (std::any_of(walkers_per_crowd_.begin(), walkers_per_crowd_.end(), [](int count) { return count < 0; }))
    throw std::runtime_error("CostFunction crowd capacities must not be negative.");

  // Exclude empty sampling crowds so optimization samples are assigned only to crowds
  // that can evaluate them; otherwise samples are skipped but still counted in normalization.
  walkers_per_crowd_.erase(std::remove(walkers_per_crowd_.begin(), walkers_per_crowd_.end(), 0),
                           walkers_per_crowd_.end());
  if (walkers_per_crowd_.empty())
    throw std::runtime_error("CostFunction requires at least one active crowd.");

  //default: don't check fo MinNumWalkers
  MinNumWalkers = 0.3;
  SumValue.resize(SUM_INDEX_SIZE, 0.0);

  app_log() << " Using CostFunction::CostFunction" << std::endl;
}


/** Clean up the vector */
CostFunction::~CostFunction()
{
  delete_iter(dLogPsi.begin(), dLogPsi.end());
  delete_iter(d2LogPsi.begin(), d2LogPsi.end());
  if (m_doc_out != nullptr)
    xmlFreeDoc(m_doc_out);
}

void CostFunction::GradCost(std::vector<Return_rt>& PGradient,
                                      const std::vector<Return_rt>& PM,
                                      Return_rt FiniteDiff)
{
  const auto num_opt_vars = opt_vars.size();
  for (int j = 0; j < num_opt_vars; j++)
    opt_vars[j] = PM[j];
  if (FiniteDiff > 0)
  {
    QMCTraits::RealType dh = 1.0 / (2.0 * FiniteDiff);
    for (int i = 0; i < num_opt_vars; i++)
    {
      // + FiniteDiff
      opt_vars[i] = PM[i] + FiniteDiff;
      correlatedSampling(false);
      auto CostPlus = computedCost();
      // - FiniteDiff
      opt_vars[i] = PM[i] - FiniteDiff;
      correlatedSampling(false);
      auto CostMinus = computedCost();
      // calculate gradient
      PGradient[i] = (CostPlus - CostMinus) * dh;
      opt_vars[i]  = PM[i]; // revert parameter change
    }
  }
  else
  {
    //evaluate new local energies and derivatives
    EffectiveWeight effective_weight = correlatedSampling(true);
    //Estimators::accumulate has been called by correlatedSampling
    curAvg_w = SumValue[SUM_E_WGT] / SumValue[SUM_WGT];
    //    Return_t curAvg2_w = curAvg_w*curAvg_w;
    curVar_w = SumValue[SUM_ESQ_WGT] / SumValue[SUM_WGT] - curAvg_w * curAvg_w;
    std::vector<Return_rt> EDtotals(num_opt_vars, 0.0);
    std::vector<Return_rt> EDtotals_w(num_opt_vars, 0.0);
    std::vector<Return_rt> E2Dtotals_w(num_opt_vars, 0.0);
    std::vector<Return_rt> URV(num_opt_vars, 0.0);
    std::vector<Return_rt> HD_avg(num_opt_vars, 0.0);
    Return_rt wgtinv   = 1.0 / SumValue[SUM_WGT];
    Return_rt delE_bar = 0;
    {
      for (int iw = 0; iw < rank_local_num_samples_; iw++)
      {
        const Return_rt* restrict saved = RecordsOnNode_[iw];
        Return_rt weight                = saved[REWEIGHT] * wgtinv;
        Return_rt eloc_new              = saved[ENERGY_NEW];
        delE_bar += weight * std::pow(std::abs(eloc_new - EtargetEff), PowerE);
        const Return_rt* HDsaved = HDerivRecords_[iw];
        for (int pm = 0; pm < num_opt_vars; pm++)
          HD_avg[pm] += HDsaved[pm];
      }
    }
    myComm.allreduce(HD_avg);
    myComm.allreduce(delE_bar);
    for (int pm = 0; pm < num_opt_vars; pm++)
      HD_avg[pm] *= 1.0 / static_cast<Return_rt>(NumSamples);
    {
      for (int iw = 0; iw < rank_local_num_samples_; iw++)
      {
        const Return_rt* restrict saved = RecordsOnNode_[iw];
        Return_rt weight                = saved[REWEIGHT] * wgtinv;
        Return_rt eloc_new              = saved[ENERGY_NEW];
        Return_rt delta_l               = (eloc_new - curAvg_w);
        bool ltz(true);
        if (eloc_new - EtargetEff < 0)
          ltz = false;
        Return_rt delE           = std::pow(std::abs(eloc_new - EtargetEff), PowerE);
        Return_rt ddelE          = PowerE * std::pow(std::abs(eloc_new - EtargetEff), PowerE - 1);
        const Return_t* Dsaved   = DerivRecords_[iw];
        const Return_rt* HDsaved = HDerivRecords_[iw];
        for (int pm = 0; pm < num_opt_vars; pm++)
        {
          //From Toulouse J. Chem. Phys. 126, 084102 (2007), this is H_0j+H_j0, which are independent
          //estimates of 1/2 the energy gradient g.  So g1+g2 is an estimate of g.
          EDtotals_w[pm] += weight * (HDsaved[pm] + 2.0 * std::real(Dsaved[pm]) * delta_l);
          URV[pm] += 2.0 * (eloc_new * HDsaved[pm] - curAvg * HD_avg[pm]);
          if (ltz)
            EDtotals[pm] += weight * (2.0 * std::real(Dsaved[pm]) * (delE - delE_bar) + ddelE * HDsaved[pm]);
          else
            EDtotals[pm] += weight * (2.0 * std::real(Dsaved[pm]) * (delE - delE_bar) - ddelE * HDsaved[pm]);
        }
      }
    }
    myComm.allreduce(EDtotals);
    myComm.allreduce(EDtotals_w);
    myComm.allreduce(URV);
    Return_rt smpinv = 1.0 / static_cast<Return_rt>(NumSamples);
    {
      for (int iw = 0; iw < rank_local_num_samples_; iw++)
      {
        const Return_rt* restrict saved = RecordsOnNode_[iw];
        Return_rt weight                = saved[REWEIGHT] * wgtinv;
        Return_rt eloc_new              = saved[ENERGY_NEW];
        Return_rt delta_l               = (eloc_new - curAvg_w);
        Return_rt sigma_l               = delta_l * delta_l;
        const Return_t* Dsaved          = DerivRecords_[iw];
        const Return_rt* HDsaved        = HDerivRecords_[iw];
        for (int pm = 0; pm < num_opt_vars; pm++)
        {
          E2Dtotals_w[pm] +=
              weight * 2.0 * (std::real(Dsaved[pm]) * (sigma_l - curVar_w) + delta_l * (HDsaved[pm] - EDtotals_w[pm]));
        }
      }
    }
    myComm.allreduce(E2Dtotals_w);
    for (int pm = 0; pm < num_opt_vars; pm++)
      URV[pm] *= smpinv;
    for (int j = 0; j < num_opt_vars; j++)
    {
      PGradient[j] = 0.0;
      if (std::abs(w_var) > 1.0e-10)
        PGradient[j] += w_var * E2Dtotals_w[j];
      if (std::abs(w_en) > 1.0e-10)
        PGradient[j] += w_en * EDtotals_w[j];
      if (std::abs(w_w) > 1.0e-10)
        PGradient[j] += w_w * URV[j];
      if (std::abs(w_abs) > 1.0e-10)
        PGradient[j] += w_abs * EDtotals[j];
    }
  }
}

void CostFunction::getConfigurations(const std::string& aroot)
{
  auto components = H.getTWFDependentComponents();
  app_log() << " Found " << components.size() << " wavefunction dependent components in the Hamiltonian";
  if (components.size())
    for (const OperatorBase& component : components)
      app_log() << " '" << component.getName() << "'";
  app_log() << "." << std::endl;

  rank_local_num_samples_ = samples_.getNumSamples();

  if (dLogPsi.size() != rank_local_num_samples_)
  {
    delete_iter(dLogPsi.begin(), dLogPsi.end());
    delete_iter(d2LogPsi.begin(), d2LogPsi.end());
    int nptcl = W.getTotalNum();
    dLogPsi.resize(rank_local_num_samples_);
    d2LogPsi.resize(rank_local_num_samples_);
    for (int i = 0; i < rank_local_num_samples_; ++i)
      dLogPsi[i] = new ParticleGradient(nptcl);
    for (int i = 0; i < rank_local_num_samples_; ++i)
      d2LogPsi[i] = new ParticleLaplacian(nptcl);
  }
}

/** Compute number of batches and final batch size given the number of samples
   *   and a batch size.
   * \param[in] sample_size number of samples to process.
   * \param[in] batch_size process samples in batch_size at a time (typically the number of walkers in a crowd).
   * \param[out] num_batches number of batches to use.
   * \param[out] final_batch_size the last batch size.  May be smaller than batch_size
   *             if the number of samples is not a multiple of the batch size.
   *
   * There may be cases where the batch size is zero. One cause is when the number of walkers per
   *  rank is less than the number of crowds.
   */
void compute_batch_parameters(int sample_size, int batch_size, int& num_batches, int& final_batch_size)
{
  if (batch_size == 0)
    num_batches = 0;
  else
    num_batches = sample_size / batch_size;

  final_batch_size = batch_size;
  if (batch_size != 0 && sample_size % batch_size != 0)
  {
    num_batches += 1;
    final_batch_size = sample_size % batch_size;
  }
}

/** evaluate everything before optimization */
void CostFunction::checkConfigurations(EngineHandle& handle)
{
  ScopedTimer tmp_timer(check_config_timer_);

  RealType et_tot = 0.0;
  RealType e2_tot = 0.0;

  // Ensure number of samples did not change after getConfigurations
  assert(rank_local_num_samples_ == samples_.getNumSamples());

  const auto num_opt_vars = opt_vars.size();
  if (RecordsOnNode_.size1() == 0)
  {
    RecordsOnNode_.resize(rank_local_num_samples_, SUM_INDEX_SIZE);
    if (needGrads)
    {
      DerivRecords_.resize(rank_local_num_samples_, num_opt_vars);
      HDerivRecords_.resize(rank_local_num_samples_, num_opt_vars);
    }
  }
  else if (RecordsOnNode_.size1() != rank_local_num_samples_)
  {
    RecordsOnNode_.resize(rank_local_num_samples_, SUM_INDEX_SIZE);
    if (needGrads)
    {
      DerivRecords_.resize(rank_local_num_samples_, num_opt_vars);
      HDerivRecords_.resize(rank_local_num_samples_, num_opt_vars);
    }
  }
  //    synchronize the random number generator with the node
  (*MoverRng[0]) = (*RngSaved[0]);
  H.setRandomGenerator(MoverRng[0]);


  // Create crowd-local storage for evaluation
  outputManager.pause();
  const size_t opt_num_crowds = walkers_per_crowd_.size();
  std::vector<std::unique_ptr<CostFunctionCrowdData>> opt_eval(opt_num_crowds);
  for (int i = 0; i < opt_num_crowds; i++)
    opt_eval[i] = std::make_unique<CostFunctionCrowdData>(walkers_per_crowd_[i], W, Psi, H, *MoverRng[0]);
  outputManager.resume();


  // TODO - walkers per crowd may not be evenly divided, so the samples per crowd
  //        might need to be divided differently for better load balancing.

  // Divide samples among the crowds
  std::vector<int> samples_per_crowd_offsets(opt_num_crowds + 1);
  FairDivide(rank_local_num_samples_, opt_num_crowds, samples_per_crowd_offsets);

  handle.prepareSampling(num_opt_vars, rank_local_num_samples_);
  // lambda to execute on each crowd
  auto evalOptConfig = [](int crowd_id, UPtrVector<CostFunctionCrowdData>& opt_crowds,
                          const std::vector<int>& samples_per_crowd_offsets, const std::vector<int>& walkers_per_crowd,
                          std::vector<ParticleGradient*>& gradPsi, std::vector<ParticleLaplacian*>& lapPsi,
                          Matrix<Return_rt>& RecordsOnNode, Matrix<Return_t>& DerivRecords,
                          Matrix<Return_rt>& HDerivRecords, const SampleStack& samples, OptVariables& optVars,
                          bool needGrads, EngineHandle& handle) {
    CostFunctionCrowdData& opt_data = *opt_crowds[crowd_id];

    const int local_samples = samples_per_crowd_offsets[crowd_id + 1] - samples_per_crowd_offsets[crowd_id];
    int num_batches;
    int final_batch_size;

    compute_batch_parameters(local_samples, walkers_per_crowd[crowd_id], num_batches, final_batch_size);

    for (int inb = 0; inb < num_batches; inb++)
    {
      const int current_batch_size = inb == num_batches - 1 ? final_batch_size : walkers_per_crowd[crowd_id];

      const int base_sample_index = inb * walkers_per_crowd[crowd_id] + samples_per_crowd_offsets[crowd_id];

      auto wf_list_no_leader = opt_data.get_wf_list(current_batch_size);
      auto p_list_no_leader  = opt_data.get_p_list(current_batch_size);
      auto h_list_no_leader  = opt_data.get_h_list(current_batch_size);
      const RefVectorWithLeader<ParticleSet> p_list(p_list_no_leader[0], p_list_no_leader);
      const RefVectorWithLeader<TrialWaveFunction> wf_list(wf_list_no_leader[0], wf_list_no_leader);
      const RefVectorWithLeader<QMCHamiltonian> h_list(h_list_no_leader[0], h_list_no_leader);

      ResourceCollectionTeamLock<ParticleSet> mw_pset_lock(opt_data.getSharedResource().pset_res, p_list);
      ResourceCollectionTeamLock<TrialWaveFunction> twfs_res_lock(opt_data.getSharedResource().twf_res, wf_list);
      ResourceCollectionTeamLock<QMCHamiltonian> hams_res_lock(opt_data.getSharedResource().ham_res, h_list);

      auto ref_dLogPsi  = convertPtrToRefVectorSubset(gradPsi, base_sample_index, current_batch_size);
      auto ref_d2LogPsi = convertPtrToRefVectorSubset(lapPsi, base_sample_index, current_batch_size);

      // Load samples into the crowd data
      for (int ib = 0; ib < current_batch_size; ib++)
      {
        samples.loadSample(p_list[ib], base_sample_index + ib);

        // Set the RNG used in QMCHamiltonian.  This is used to offset the grid
        // during spherical integration in the non-local pseudopotential.
        // The RNG state gets reset to the same starting point in correlatedSampling
        // to use the same grid offsets in the correlated sampling values.
        // Currently this code sets the RNG to the same state for every configuration
        // on this node.  Every configuration of electrons is different, and so in
        // theory using the same spherical integration grid should not be a problem.
        // If this needs to be changed, one possibility is to advance the RNG state
        // differently for each configuration.  Make sure the same initialization is
        // performed in correlatedSampling.
        *opt_data.get_rng_ptr_list()[ib] = opt_data.get_rng_save();
        h_list[ib].setRandomGenerator(opt_data.get_rng_ptr_list()[ib].get());
      }

      // Compute distance tables.
      ParticleSet::mw_update(p_list);

      // Log psi and prepare for difference the log psi
      opt_data.zero_log_psi();

      TrialWaveFunction::mw_evaluateDeltaLogSetup(wf_list, p_list, opt_data.get_log_psi_fixed(),
                                                  opt_data.get_log_psi_opt(), ref_dLogPsi, ref_d2LogPsi);

      std::vector<QMCHamiltonian::FullPrecRealType> energy_list;
      if (needGrads)
      {
        // Compute parameter derivatives of the wavefunction
        const size_t nparams = optVars.size();
        RecordArray<Return_t> dlogpsi_array(current_batch_size, nparams);
        RecordArray<Return_t> dhpsioverpsi_array(current_batch_size, nparams);

        energy_list = QMCHamiltonian::mw_evaluateValueAndDerivatives(h_list, wf_list, p_list, optVars, dlogpsi_array,
                                                                     dhpsioverpsi_array);

        handle.takeSample(energy_list, dlogpsi_array, dhpsioverpsi_array, base_sample_index);

        for (int ib = 0; ib < current_batch_size; ib++)
        {
          const int is = base_sample_index + ib;
          for (int j = 0; j < nparams; j++)
          {
            //dlogpsi is in general complex if psi is complex.
            DerivRecords[is][j] = dlogpsi_array[ib][j];
            //but E_L and d E_L/dc are real if c is real.
            HDerivRecords[is][j] = std::real(dhpsioverpsi_array[ib][j]);
          }
          RecordsOnNode[is][LOGPSI_FIXED] = opt_data.get_log_psi_fixed()[ib];
          RecordsOnNode[is][LOGPSI_FREE]  = opt_data.get_log_psi_opt()[ib];
        }
      }
      else
      { // Energy
        energy_list = QMCHamiltonian::mw_evaluate(h_list, wf_list, p_list);
      }
      for (int ib = 0; ib < current_batch_size; ib++)
      {
        const int is = base_sample_index + ib;
        auto etmp    = energy_list[ib];
        opt_data.get_e0() += etmp;
        opt_data.get_e2() += etmp * etmp;

        RecordsOnNode[is][ENERGY_NEW]   = etmp;
        RecordsOnNode[is][ENERGY_TOT]   = etmp;
        RecordsOnNode[is][REWEIGHT]     = 1.0;
        RecordsOnNode[is][ENERGY_FIXED] = etmp;

        const auto twf_dependent_components = h_list[ib].getTWFDependentComponents();
        for (const OperatorBase& component : twf_dependent_components)
          RecordsOnNode[is][ENERGY_FIXED] -= component.getValue();
      }
    }
  };

  ParallelExecutor<> crowd_tasks;
  crowd_tasks(opt_num_crowds, evalOptConfig, opt_eval, samples_per_crowd_offsets, walkers_per_crowd_, dLogPsi, d2LogPsi,
              RecordsOnNode_, DerivRecords_, HDerivRecords_, samples_, opt_vars, needGrads, handle);
  // Sum energy values over crowds
  for (int i = 0; i < opt_eval.size(); i++)
  {
    et_tot += opt_eval[i]->get_e0();
    e2_tot += opt_eval[i]->get_e2();
  }

  //     app_log() << "  VMC Efavg = " << eft_tot/static_cast<Return_t>(wPerNode[NumThreads]) << std::endl;
  //Need to sum over the processors
  std::vector<Return_rt> etemp(3);
  etemp[0] = et_tot;
  etemp[1] = static_cast<Return_rt>(rank_local_num_samples_);
  etemp[2] = e2_tot;
  // Sum energy values over nodes
  myComm.allreduce(etemp);
  Etarget    = static_cast<Return_rt>(etemp[0] / etemp[1]);
  NumSamples = static_cast<int>(etemp[1]);
  app_log() << "  VMC Eavg = " << Etarget << std::endl;
  app_log() << "  VMC Evar = " << etemp[2] / etemp[1] - Etarget * Etarget << std::endl;
  app_log() << "  Total weights = " << etemp[1] << std::endl;

  handle.finishSampling();

  app_log().flush();
  setTargetEnergy(Etarget);


  //collect SumValue for computedCost
  SumValue[SUM_WGT]       = etemp[1];
  SumValue[SUM_WGTSQ]     = etemp[1];
  SumValue[SUM_E_WGT]     = etemp[0];
  SumValue[SUM_ESQ_WGT]   = etemp[2];
  SumValue[SUM_E_BARE]    = etemp[0];
  SumValue[SUM_ESQ_BARE]  = etemp[2];
  SumValue[SUM_ABSE_BARE] = 0.0;
}

void CostFunction::checkConfigurationsSR(EngineHandle& handle)
{
  ScopedTimer tmp_timer(check_config_timer_);

  RealType et_tot = 0.0;
  RealType e2_tot = 0.0;

  // Ensure number of samples did not change after getConfigurations
  assert(rank_local_num_samples_ == samples_.getNumSamples());

  const auto num_opt_vars = opt_vars.size();
  if (RecordsOnNode_.size1() == 0)
  {
    RecordsOnNode_.resize(rank_local_num_samples_, SUM_INDEX_SIZE);
    if (needGrads)
      DerivRecords_.resize(rank_local_num_samples_, num_opt_vars);
  }
  else if (RecordsOnNode_.size1() != rank_local_num_samples_)
  {
    RecordsOnNode_.resize(rank_local_num_samples_, SUM_INDEX_SIZE);
    if (needGrads)
      DerivRecords_.resize(rank_local_num_samples_, num_opt_vars);
  }
  //    synchronize the random number generator with the node
  (*MoverRng[0]) = (*RngSaved[0]);
  H.setRandomGenerator(MoverRng[0]);


  // Create crowd-local storage for evaluation
  outputManager.pause();
  const size_t opt_num_crowds = walkers_per_crowd_.size();
  std::vector<std::unique_ptr<CostFunctionCrowdData>> opt_eval(opt_num_crowds);
  for (int i = 0; i < opt_num_crowds; i++)
    opt_eval[i] = std::make_unique<CostFunctionCrowdData>(walkers_per_crowd_[i], W, Psi, H, *MoverRng[0]);
  outputManager.resume();


  // TODO - walkers per crowd may not be evenly divided, so the samples per crowd
  //        might need to be divided differently for better load balancing.

  // Divide samples among the crowds
  std::vector<int> samples_per_crowd_offsets(opt_num_crowds + 1);
  FairDivide(rank_local_num_samples_, opt_num_crowds, samples_per_crowd_offsets);

  handle.prepareSampling(num_opt_vars, rank_local_num_samples_);
  // lambda to execute on each crowd
  auto evalOptConfig = [](int crowd_id, UPtrVector<CostFunctionCrowdData>& opt_crowds,
                          const std::vector<int>& samples_per_crowd_offsets, const std::vector<int>& walkers_per_crowd,
                          std::vector<ParticleGradient*>& gradPsi, std::vector<ParticleLaplacian*>& lapPsi,
                          Matrix<Return_rt>& RecordsOnNode, Matrix<Return_t>& DerivRecords, const SampleStack& samples,
                          OptVariables& optVars, bool needGrads, EngineHandle& handle) {
    CostFunctionCrowdData& opt_data = *opt_crowds[crowd_id];

    const int local_samples = samples_per_crowd_offsets[crowd_id + 1] - samples_per_crowd_offsets[crowd_id];
    int num_batches;
    int final_batch_size;

    compute_batch_parameters(local_samples, walkers_per_crowd[crowd_id], num_batches, final_batch_size);

    for (int inb = 0; inb < num_batches; inb++)
    {
      const int current_batch_size = inb == num_batches - 1 ? final_batch_size : walkers_per_crowd[crowd_id];

      const int base_sample_index = inb * walkers_per_crowd[crowd_id] + samples_per_crowd_offsets[crowd_id];

      auto wf_list_no_leader = opt_data.get_wf_list(current_batch_size);
      auto p_list_no_leader  = opt_data.get_p_list(current_batch_size);
      auto h_list_no_leader  = opt_data.get_h_list(current_batch_size);
      const RefVectorWithLeader<ParticleSet> p_list(p_list_no_leader[0], p_list_no_leader);
      const RefVectorWithLeader<TrialWaveFunction> wf_list(wf_list_no_leader[0], wf_list_no_leader);
      const RefVectorWithLeader<QMCHamiltonian> h_list(h_list_no_leader[0], h_list_no_leader);

      ResourceCollectionTeamLock<ParticleSet> mw_pset_lock(opt_data.getSharedResource().pset_res, p_list);
      ResourceCollectionTeamLock<TrialWaveFunction> twfs_res_lock(opt_data.getSharedResource().twf_res, wf_list);
      ResourceCollectionTeamLock<QMCHamiltonian> hams_res_lock(opt_data.getSharedResource().ham_res, h_list);

      auto ref_dLogPsi  = convertPtrToRefVectorSubset(gradPsi, base_sample_index, current_batch_size);
      auto ref_d2LogPsi = convertPtrToRefVectorSubset(lapPsi, base_sample_index, current_batch_size);

      // Load samples into the crowd data
      for (int ib = 0; ib < current_batch_size; ib++)
      {
        samples.loadSample(p_list[ib], base_sample_index + ib);

        // Set the RNG used in QMCHamiltonian.  This is used to offset the grid
        // during spherical integration in the non-local pseudopotential.
        // The RNG state gets reset to the same starting point in correlatedSampling
        // to use the same grid offsets in the correlated sampling values.
        // Currently this code sets the RNG to the same state for every configuration
        // on this node.  Every configuration of electrons is different, and so in
        // theory using the same spherical integration grid should not be a problem.
        // If this needs to be changed, one possibility is to advance the RNG state
        // differently for each configuration.  Make sure the same initialization is
        // performed in correlatedSampling.
        *opt_data.get_rng_ptr_list()[ib] = opt_data.get_rng_save();
        h_list[ib].setRandomGenerator(opt_data.get_rng_ptr_list()[ib].get());
      }

      // Compute distance tables.
      ParticleSet::mw_update(p_list);

      // Log psi and prepare for difference the log psi
      opt_data.zero_log_psi();

      TrialWaveFunction::mw_evaluateDeltaLogSetup(wf_list, p_list, opt_data.get_log_psi_fixed(),
                                                  opt_data.get_log_psi_opt(), ref_dLogPsi, ref_d2LogPsi);

      std::vector<QMCHamiltonian::FullPrecRealType> energy_list;
      if (needGrads)
      {
        // Compute parameter derivatives of the wavefunction
        const size_t nparams = optVars.size();
        RecordArray<Return_t> dlogpsi_array(current_batch_size, nparams);
        RecordArray<Return_t> dhpsioverpsi_array(current_batch_size, nparams);

        // get energy_list
        energy_list = QMCHamiltonian::mw_evaluate(h_list, wf_list, p_list);
        // get dlogpsi from TWF
        TrialWaveFunction::mw_evaluateParameterDerivativesWF(wf_list, p_list, optVars, dlogpsi_array);

        handle.takeSample(energy_list, dlogpsi_array, dhpsioverpsi_array, base_sample_index);

        for (int ib = 0; ib < current_batch_size; ib++)
        {
          const int is = base_sample_index + ib;
          for (int j = 0; j < nparams; j++)
            DerivRecords[is][j] = dlogpsi_array[ib][j];
          RecordsOnNode[is][LOGPSI_FIXED] = opt_data.get_log_psi_fixed()[ib];
          RecordsOnNode[is][LOGPSI_FREE]  = opt_data.get_log_psi_opt()[ib];
        }
      }
      else
      { // Energy
        energy_list = QMCHamiltonian::mw_evaluate(h_list, wf_list, p_list);
      }
      for (int ib = 0; ib < current_batch_size; ib++)
      {
        const int is = base_sample_index + ib;
        auto etmp    = energy_list[ib];
        opt_data.get_e0() += etmp;
        opt_data.get_e2() += etmp * etmp;

        RecordsOnNode[is][ENERGY_NEW]   = etmp;
        RecordsOnNode[is][ENERGY_TOT]   = etmp;
        RecordsOnNode[is][REWEIGHT]     = 1.0;
        RecordsOnNode[is][ENERGY_FIXED] = etmp;

        const auto twf_dependent_components = h_list[ib].getTWFDependentComponents();
        for (const OperatorBase& component : twf_dependent_components)
          RecordsOnNode[is][ENERGY_FIXED] -= component.getValue();
      }
    }
  };

  ParallelExecutor<> crowd_tasks;
  crowd_tasks(opt_num_crowds, evalOptConfig, opt_eval, samples_per_crowd_offsets, walkers_per_crowd_, dLogPsi, d2LogPsi,
              RecordsOnNode_, DerivRecords_, samples_, opt_vars, needGrads, handle);
  // Sum energy values over crowds
  for (int i = 0; i < opt_eval.size(); i++)
  {
    et_tot += opt_eval[i]->get_e0();
    e2_tot += opt_eval[i]->get_e2();
  }

  //     app_log() << "  VMC Efavg = " << eft_tot/static_cast<Return_t>(wPerNode[NumThreads]) << std::endl;
  //Need to sum over the processors
  std::vector<Return_rt> etemp(3);
  etemp[0] = et_tot;
  etemp[1] = static_cast<Return_rt>(rank_local_num_samples_);
  etemp[2] = e2_tot;
  // Sum energy values over nodes
  myComm.allreduce(etemp);
  Etarget    = static_cast<Return_rt>(etemp[0] / etemp[1]);
  NumSamples = static_cast<int>(etemp[1]);
  app_log() << "  VMC Eavg = " << Etarget << std::endl;
  app_log() << "  VMC Evar = " << etemp[2] / etemp[1] - Etarget * Etarget << std::endl;
  app_log() << "  Total weights = " << etemp[1] << std::endl;

  handle.finishSampling();

  app_log().flush();
  setTargetEnergy(Etarget);


  //collect SumValue for computedCost
  SumValue[SUM_WGT]       = etemp[1];
  SumValue[SUM_WGTSQ]     = etemp[1];
  SumValue[SUM_E_WGT]     = etemp[0];
  SumValue[SUM_ESQ_WGT]   = etemp[2];
  SumValue[SUM_E_BARE]    = etemp[0];
  SumValue[SUM_ESQ_BARE]  = etemp[2];
  SumValue[SUM_ABSE_BARE] = 0.0;
}


void CostFunction::resetPsi(bool final_reset) { resetOptimizableObjects(Psi, opt_vars); }

CostFunction::EffectiveWeight CostFunction::correlatedSampling(bool needGrad)
{
  ScopedTimer tmp_timer(corr_sampling_timer_);

  resetPsi();

  {
    // synchronize the random number generator with the node
    (*MoverRng[0]) = (*RngSaved[0]);
    H.setRandomGenerator(MoverRng[0]);
  }

  // Ensure number of samples did not change after getConfiguration
  assert(rank_local_num_samples_ == samples_.getNumSamples());

  const size_t opt_num_crowds = walkers_per_crowd_.size();
  // Divide samples among crowds
  std::vector<int> samples_per_crowd_offsets(opt_num_crowds + 1);
  FairDivide(rank_local_num_samples_, opt_num_crowds, samples_per_crowd_offsets);

  // Create crowd-local storage for evaluation
  outputManager.pause();
  std::vector<std::unique_ptr<CostFunctionCrowdData>> opt_eval(opt_num_crowds);
  for (int i = 0; i < opt_num_crowds; i++)
    opt_eval[i] = std::make_unique<CostFunctionCrowdData>(walkers_per_crowd_[i], W, Psi, H, *MoverRng[0]);
  outputManager.resume();


  // lambda to execute on each crowd
  auto evalOptCorrelated =
      [](int crowd_id, UPtrVector<CostFunctionCrowdData>& opt_crowds, const std::vector<int>& samples_per_crowd_offsets,
         const std::vector<int>& walkers_per_crowd, std::vector<ParticleGradient*>& gradPsi,
         std::vector<ParticleLaplacian*>& lapPsi, Matrix<Return_rt>& RecordsOnNode, Matrix<Return_t>& DerivRecords,
         Matrix<Return_rt>& HDerivRecords, const SampleStack& samples, const OptVariables& optVars,
         bool compute_all_from_scratch, Return_rt vmc_or_dmc, bool needGrad) {
        CostFunctionCrowdData& opt_data = *opt_crowds[crowd_id];

        const int local_samples = samples_per_crowd_offsets[crowd_id + 1] - samples_per_crowd_offsets[crowd_id];

        int num_batches;
        int final_batch_size;
        compute_batch_parameters(local_samples, walkers_per_crowd[crowd_id], num_batches, final_batch_size);

        for (int inb = 0; inb < num_batches; inb++)
        {
          const int current_batch_size = inb == num_batches - 1 ? final_batch_size : walkers_per_crowd[crowd_id];

          const int base_sample_index = inb * walkers_per_crowd[crowd_id] + samples_per_crowd_offsets[crowd_id];

          auto p_list_no_leader  = opt_data.get_p_list(current_batch_size);
          auto wf_list_no_leader = opt_data.get_wf_list(current_batch_size);
          auto h0_list_no_leader = opt_data.get_h0_list(current_batch_size);
          const RefVectorWithLeader<ParticleSet> p_list(p_list_no_leader[0], p_list_no_leader);
          const RefVectorWithLeader<TrialWaveFunction> wf_list(wf_list_no_leader[0], wf_list_no_leader);
          const RefVectorWithLeader<QMCHamiltonian> h0_list(h0_list_no_leader[0], h0_list_no_leader);

          ResourceCollectionTeamLock<ParticleSet> mw_pset_lock(opt_data.getSharedResource().pset_res, p_list);
          ResourceCollectionTeamLock<TrialWaveFunction> twfs_res_lock(opt_data.getSharedResource().twf_res, wf_list);
          ResourceCollectionTeamLock<QMCHamiltonian> hams_res_lock(opt_data.get_h0_res(), h0_list);

          // Load this batch of samples into the crowd data
          for (int ib = 0; ib < current_batch_size; ib++)
          {
            samples.loadSample(p_list[ib], base_sample_index + ib);
            // Copy the saved RNG state
            *opt_data.get_rng_ptr_list()[ib] = opt_data.get_rng_save();
            h0_list[ib].setRandomGenerator(opt_data.get_rng_ptr_list()[ib].get());
          }

          // Update distance tables, etc for the loaded sample positions
          ParticleSet::mw_update(p_list, true);

          // Evaluate difference in log psi

          std::vector<std::unique_ptr<ParticleSet::ParticleGradient>> dummyG_ptr_list;
          std::vector<std::unique_ptr<ParticleSet::ParticleLaplacian>> dummyL_ptr_list;
          RefVector<ParticleSet::ParticleGradient> dummyG_list;
          RefVector<ParticleSet::ParticleLaplacian> dummyL_list;
          if (compute_all_from_scratch)
          {
            int nptcl = gradPsi[0]->size();
            dummyG_ptr_list.reserve(current_batch_size);
            dummyL_ptr_list.reserve(current_batch_size);
            for (int i = 0; i < current_batch_size; i++)
            {
              dummyG_ptr_list.emplace_back(std::make_unique<ParticleGradient>(nptcl));
              dummyL_ptr_list.emplace_back(std::make_unique<ParticleLaplacian>(nptcl));
            }
            dummyG_list = convertUPtrToRefVector(dummyG_ptr_list);
            dummyL_list = convertUPtrToRefVector(dummyL_ptr_list);
          }
          opt_data.zero_log_psi();

          TrialWaveFunction::mw_evaluateDeltaLog(wf_list, p_list, opt_data.get_log_psi_opt(), dummyG_list, dummyL_list,
                                                 compute_all_from_scratch);

          for (int ib = 0; ib < current_batch_size; ib++)
          {
            const int is = base_sample_index + ib;
            wf_list[ib].G += *gradPsi[is];
            wf_list[ib].L += *lapPsi[is];
            // This is needed to get the KE correct in QMCHamiltonian::mw_evaluate below
            p_list[ib].G += *gradPsi[is];
            p_list[ib].L += *lapPsi[is];
            Return_rt weight = vmc_or_dmc * (opt_data.get_log_psi_opt()[ib] - RecordsOnNode[is][LOGPSI_FREE]);
            RecordsOnNode[is][REWEIGHT] = weight;
            // move to opt_data
            opt_data.get_wgt() += weight;
          }

          if (needGrad)
          {
            // Parameter derivatives
            const size_t nparams = optVars.size();
            RecordArray<Return_t> dlogpsi_array(current_batch_size, nparams);
            RecordArray<Return_t> dhpsioverpsi_array(current_batch_size, nparams);

            // Energy
            auto energy_list = QMCHamiltonian::mw_evaluateValueAndDerivatives(h0_list, wf_list, p_list, optVars,
                                                                              dlogpsi_array, dhpsioverpsi_array);

            for (int ib = 0; ib < current_batch_size; ib++)
            {
              const int is                  = base_sample_index + ib;
              auto etmp                     = energy_list[ib];
              RecordsOnNode[is][ENERGY_NEW] = etmp + RecordsOnNode[is][ENERGY_FIXED];
              for (int j = 0; j < nparams; j++)
              {
                //In general, dlogpsi is complex.
                DerivRecords[is][j] = dlogpsi_array[ib][j];
                //However, E_L is always real, and so d E_L/dc is real, provided c is real.
                HDerivRecords[is][j] = std::real(dhpsioverpsi_array[ib][j]);
              }
            }
          }
          else
          {
            // Just energy needed if no gradients
            auto energy_list = QMCHamiltonian::mw_evaluate(h0_list, wf_list, p_list);
            for (int ib = 0; ib < current_batch_size; ib++)
            {
              const int is                  = base_sample_index + ib;
              auto etmp                     = energy_list[ib];
              RecordsOnNode[is][ENERGY_NEW] = etmp + RecordsOnNode[is][ENERGY_FIXED];
            }
          }
        }
      };

  //if we have more than KE depending on TWF, TWF must be fully recomputed.
  const bool compute_all_from_scratch = H.getTWFDependentComponents().size() > 1;
  ParallelExecutor<> crowd_tasks;
  crowd_tasks(opt_num_crowds, evalOptCorrelated, opt_eval, samples_per_crowd_offsets, walkers_per_crowd_, dLogPsi,
              d2LogPsi, RecordsOnNode_, DerivRecords_, HDerivRecords_, samples_, opt_vars, compute_all_from_scratch,
              vmc_or_dmc, needGrad);

  // Sum weights over crowds
  Return_rt wgt_tot       = 0.0;
  Return_rt inv_n_samples = 1.0 / (samples_.getNumSamples() * myComm.size());
  for (int i = 0; i < opt_eval.size(); i++)
    wgt_tot += opt_eval[i]->get_wgt() * inv_n_samples;

  //this is MPI barrier
  OHMMS::Controller->barrier();
  //collect the total weight for normalization and apply maximum weight
  myComm.allreduce(wgt_tot);
  Return_rt wgtnorm = (wgt_tot == 0) ? 0 : wgt_tot;
  wgt_tot           = 0.0;
  {
    for (int iw = 0; iw < rank_local_num_samples_; iw++)
    {
      Return_rt* restrict saved = RecordsOnNode_[iw];
      saved[REWEIGHT] =
          std::min(std::exp(saved[REWEIGHT] - wgtnorm), std::numeric_limits<Return_rt>::max() * (RealType)0.1);
      wgt_tot += inv_n_samples * saved[REWEIGHT];
    }
  }
  myComm.allreduce(wgt_tot);

  wgtnorm = (wgt_tot == 0) ? 1 : 1.0 / wgt_tot;
  wgt_tot = 0.0;
  {
    for (int iw = 0; iw < rank_local_num_samples_; iw++)
    {
      Return_rt* restrict saved = RecordsOnNode_[iw];
      saved[REWEIGHT]           = std::min(saved[REWEIGHT] * wgtnorm, MaxWeight);
      wgt_tot += inv_n_samples * saved[REWEIGHT];
    }
  }
  myComm.allreduce(wgt_tot);
  //    app_log()<<"After Purge"<<wgt_tot<<" "<< std::endl;
  for (int i = 0; i < SumValue.size(); i++)
    SumValue[i] = 0.0;
  {
    for (int iw = 0; iw < rank_local_num_samples_; iw++)
    {
      const Return_rt* restrict saved = RecordsOnNode_[iw];
      //      Return_t weight=saved[REWEIGHT]*wgt_tot;
      Return_rt eloc_new = saved[ENERGY_NEW];
      Return_rt delE     = std::pow(std::abs(eloc_new - EtargetEff), PowerE);
      SumValue[SUM_E_BARE] += eloc_new;
      SumValue[SUM_ESQ_BARE] += eloc_new * eloc_new;
      SumValue[SUM_ABSE_BARE] += delE;
      SumValue[SUM_E_WGT] += eloc_new * saved[REWEIGHT];
      SumValue[SUM_ESQ_WGT] += eloc_new * eloc_new * saved[REWEIGHT];
      SumValue[SUM_ABSE_WGT] += delE * saved[REWEIGHT];
      SumValue[SUM_WGT] += saved[REWEIGHT];
      SumValue[SUM_WGTSQ] += saved[REWEIGHT] * saved[REWEIGHT];
    }
  }
  //collect everything
  myComm.allreduce(SumValue);
  return inv_n_samples * SumValue[SUM_WGT] * SumValue[SUM_WGT] / SumValue[SUM_WGTSQ];
}


// Construct the overlap and Hamiltonian matrices for the linear method
// A sum over samples.  Inputs are
//   DerivRecords - derivative of log psi ( d ln (psi) / dp = 1/psi * d psi / dp )
//   HDerivRecords - derivative of Hamiltonian
//   RecordsOnNode - energies and weights (for reweighting)
//   SumValue - sums of energies and weights
// Outputs
//   Left - Hamiltonian matrix
//   Right - overlap matrix
//

CostFunction::Return_rt CostFunction::fillOverlapHamiltonianMatrices(Matrix<Return_rt>& Left,
                                                                                         Matrix<Return_rt>& Right)
{
  ScopedTimer tmp_timer(fill_timer_);

  Right = 0.0;
  Left  = 0.0;

  curAvg_w            = SumValue[SUM_E_WGT] / SumValue[SUM_WGT];
  Return_rt curAvg2_w = SumValue[SUM_ESQ_WGT] / SumValue[SUM_WGT];
  RealType V_avg      = curAvg2_w - curAvg_w * curAvg_w;
  std::vector<Return_t> D_avg(getNumParams(), 0.0);
  Return_rt wgtinv = 1.0 / SumValue[SUM_WGT];

  for (int iw = 0; iw < rank_local_num_samples_; iw++)
  {
    const Return_rt* restrict saved = RecordsOnNode_[iw];
    Return_rt weight                = saved[REWEIGHT] * wgtinv;
    const Return_t* Dsaved          = DerivRecords_[iw];
    for (int pm = 0; pm < getNumParams(); pm++)
    {
      D_avg[pm] += Dsaved[pm] * weight;
    }
  }

  myComm.allreduce(D_avg);

  for (int iw = 0; iw < rank_local_num_samples_; iw++)
  {
    const Return_rt* restrict saved = RecordsOnNode_[iw];
    Return_rt weight                = saved[REWEIGHT] * wgtinv;
    Return_rt eloc_new              = saved[ENERGY_NEW];
    const Return_t* Dsaved          = DerivRecords_[iw];
    const Return_rt* HDsaved        = HDerivRecords_[iw];

    size_t opt_num_crowds = walkers_per_crowd_.size();
    std::vector<int> params_per_crowd(opt_num_crowds + 1);
    FairDivide(getNumParams(), opt_num_crowds, params_per_crowd);


    auto constructMatrices = [](int crowd_id, std::vector<int>& crowd_ranges, int numParams, const Return_t* Dsaved,
                                const Return_rt* HDsaved, Return_rt weight, Return_rt eloc_new, RealType V_avg,
                                std::vector<Return_t>& D_avg, RealType b2, RealType curAvg_w, Matrix<Return_rt>& Left,
                                Matrix<Return_rt>& Right) {
      int local_pm_start = crowd_ranges[crowd_id];
      int local_pm_end   = crowd_ranges[crowd_id + 1];

      for (int pm = local_pm_start; pm < local_pm_end; pm++)
      {
        Return_t wfe   = (HDsaved[pm] + (Dsaved[pm] - D_avg[pm]) * eloc_new) * weight;
        Return_t wfd   = (Dsaved[pm] - D_avg[pm]) * weight;
        Return_t vterm = HDsaved[pm] * (eloc_new - curAvg_w) +
            (Dsaved[pm] - D_avg[pm]) * eloc_new * (eloc_new - RealType(2.0) * curAvg_w);
        //                 Variance
        Left(0, pm + 1) += b2 * std::real(vterm) * weight;
        Left(pm + 1, 0) += b2 * std::real(vterm) * weight;
        //                 Hamiltonian
        Left(0, pm + 1) += (1 - b2) * std::real(wfe);
        Left(pm + 1, 0) += (1 - b2) * std::real(wfd) * eloc_new;
        for (int pm2 = 0; pm2 < numParams; pm2++)
        {
          //                Hamiltonian
          Left(pm + 1, pm2 + 1) +=
              std::real((1 - b2) * std::conj(wfd) * (HDsaved[pm2] + (Dsaved[pm2] - D_avg[pm2]) * eloc_new));
          //                Overlap
          RealType ovlij = std::real(std::conj(wfd) * (Dsaved[pm2] - D_avg[pm2]));
          Right(pm + 1, pm2 + 1) += ovlij;
          //                Variance
          RealType varij = weight *
              std::real((HDsaved[pm] - RealType(2.0) * std::conj(Dsaved[pm] - D_avg[pm]) * eloc_new) *
                        (HDsaved[pm2] - RealType(2.0) * (Dsaved[pm2] - D_avg[pm2]) * eloc_new));
          Left(pm + 1, pm2 + 1) += b2 * (varij + V_avg * ovlij);
        }
      }
    };

    ParallelExecutor<> crowd_tasks;
    crowd_tasks(opt_num_crowds, constructMatrices, params_per_crowd, getNumParams(), Dsaved, HDsaved, weight, eloc_new,
                V_avg, D_avg, w_beta, curAvg_w, Left, Right);
  }
  myComm.allreduce(Right);
  myComm.allreduce(Left);
  Left(0, 0)  = (1 - w_beta) * curAvg_w + w_beta * V_avg;
  Right(0, 0) = 1.0;

  return 1.0;
}

CostFunction::Return_rt CostFunction::fillHamVec(std::vector<Return_rt>& ham)
{
  ScopedTimer tmp_timer(fill_timer_);

  std::fill(ham.begin(), ham.end(), 0.0);

  curAvg_w = SumValue[SUM_E_WGT] / SumValue[SUM_WGT];
  std::vector<Return_t> D_avg(getNumParams(), 0.0);
  Return_rt wgtinv = 1.0 / SumValue[SUM_WGT];

  for (int iw = 0; iw < rank_local_num_samples_; iw++)
  {
    const Return_rt* restrict saved = RecordsOnNode_[iw];
    Return_rt weight                = saved[REWEIGHT] * wgtinv;
    const Return_t* Dsaved          = DerivRecords_[iw];
    for (int pm = 0; pm < getNumParams(); pm++)
    {
      D_avg[pm] += Dsaved[pm] * weight;
    }
  }

  myComm.allreduce(D_avg);

  for (int iw = 0; iw < rank_local_num_samples_; iw++)
  {
    const Return_rt* restrict saved = RecordsOnNode_[iw];
    Return_rt weight                = saved[REWEIGHT] * wgtinv;
    Return_rt eloc_new              = saved[ENERGY_NEW];
    const Return_t* Dsaved          = DerivRecords_[iw];

    size_t opt_num_crowds = walkers_per_crowd_.size();
    std::vector<int> params_per_crowd(opt_num_crowds + 1);
    FairDivide(getNumParams(), opt_num_crowds, params_per_crowd);


    auto constructMatrices = [](int crowd_id, std::vector<int>& crowd_ranges, int numParams, const Return_t* Dsaved,
                                Return_rt weight, Return_rt eloc_new, std::vector<Return_t>& D_avg, RealType curAvg_w,
                                std::vector<Return_rt>& ham) {
      int local_pm_start = crowd_ranges[crowd_id];
      int local_pm_end   = crowd_ranges[crowd_id + 1];

      for (int pm = local_pm_start; pm < local_pm_end; pm++)
      {
        Return_t wfd = (Dsaved[pm] - D_avg[pm]) * weight;
        ham[pm + 1] += std::real(wfd) * eloc_new;
      }
    };

    ParallelExecutor<> crowd_tasks;
    crowd_tasks(opt_num_crowds, constructMatrices, params_per_crowd, getNumParams(), Dsaved, weight, eloc_new, D_avg,
                curAvg_w, ham);
  }
  myComm.allreduce(ham);
  ham[0] = curAvg_w;

  return 1.0;
}

void CostFunction::calcOvlParmVec(const std::vector<Return_rt>& param, std::vector<Return_rt>& ovlParmVec)
{
  ScopedTimer tmp_timer(fill_timer_);

  std::fill(ovlParmVec.begin(), ovlParmVec.end(), 0.0);

  std::vector<Return_t> D_avg(getNumParams(), 0.0);
  Return_rt wgtinv = 1.0 / SumValue[SUM_WGT];

  for (int iw = 0; iw < rank_local_num_samples_; iw++)
  {
    const Return_rt* restrict saved = RecordsOnNode_[iw];
    Return_rt weight                = saved[REWEIGHT] * wgtinv;
    const Return_t* Dsaved          = DerivRecords_[iw];
    for (int pm = 0; pm < getNumParams(); pm++)
      D_avg[pm] += Dsaved[pm] * weight;
  }

  myComm.allreduce(D_avg);

  std::vector<Return_t> prod(rank_local_num_samples_, 0.0);
  for (int iw = 0; iw < rank_local_num_samples_; iw++)
  {
    const Return_rt* restrict saved = RecordsOnNode_[iw];
    Return_rt weight                = saved[REWEIGHT] * wgtinv;
    const Return_t* Dsaved          = DerivRecords_[iw];
    for (int pm = 0; pm < getNumParams(); pm++)
      prod[iw] += (Dsaved[pm] - D_avg[pm]) * param[pm];
  }


  for (int iw = 0; iw < rank_local_num_samples_; iw++)
  {
    const Return_rt* restrict saved = RecordsOnNode_[iw];
    Return_rt weight                = saved[REWEIGHT] * wgtinv;
    const Return_t* Dsaved          = DerivRecords_[iw];

    size_t opt_num_crowds = walkers_per_crowd_.size();
    std::vector<int> params_per_crowd(opt_num_crowds + 1);
    FairDivide(getNumParams(), opt_num_crowds, params_per_crowd);

    auto constructMatrices = [](int crowd_id, std::vector<int>& crowd_ranges, int numParams, const Return_t* Dsaved,
                                Return_rt weight, std::vector<Return_t>& D_avg, const Return_t prod,
                                std::vector<Return_rt>& ovlParmVec) {
      int local_pm_start = crowd_ranges[crowd_id];
      int local_pm_end   = crowd_ranges[crowd_id + 1];

      for (int pm = local_pm_start; pm < local_pm_end; pm++)
      {
        Return_t wfd = (Dsaved[pm] - D_avg[pm]) * weight;
        ovlParmVec[pm] += std::real(std::conj(wfd) * prod);
      }
    };

    ParallelExecutor<> crowd_tasks;
    crowd_tasks(opt_num_crowds, constructMatrices, params_per_crowd, getNumParams(), Dsaved, weight, D_avg, prod[iw],
                ovlParmVec);
  }
  myComm.allreduce(ovlParmVec);
}

void CostFunction::getMinSRData(Vector<Return_rt>& ham, Matrix<Return_rt>& derivMat)
{
  ScopedTimer tmp_timer(fill_timer_);

  std::fill(ham.begin(), ham.end(), 0.0);
  std::fill(derivMat.begin(), derivMat.end(), 0.0);

  //calculate averages
  Return_rt eavg   = SumValue[SUM_E_WGT] / SumValue[SUM_WGT];
  std::vector<Return_t> derivAvg(getNumParams(), 0.0);
  Return_rt wgtinv = 1.0 / SumValue[SUM_WGT];
  for (int iw = 0; iw < rank_local_num_samples_; iw++)
  {
    const Return_rt* restrict saved = RecordsOnNode_[iw];
    Return_rt weight                = saved[REWEIGHT] * wgtinv;
    const Return_t* Dsaved          = DerivRecords_[iw];
    for (int pm = 0; pm < getNumParams(); pm++)
      derivAvg[pm] += Dsaved[pm] * weight;
  }
  myComm.allreduce(derivAvg);

  //set these up in row major layout
  std::vector<Return_rt> localDerivDiffs(rank_local_num_samples_ * getNumParams());
  std::vector<Return_rt> localEnergyDiffs(rank_local_num_samples_);
  for (int iw = 0; iw < rank_local_num_samples_; iw++)
  {
    const Return_rt* restrict saved = RecordsOnNode_[iw];
    const Return_t* Dsaved          = DerivRecords_[iw];
    Return_rt eloc                  = saved[ENERGY_NEW];
    for (int pm = 0; pm < getNumParams(); pm++)
      localDerivDiffs[iw * getNumParams() + pm] = std::sqrt(wgtinv) * std::real(Dsaved[pm] - derivAvg[pm]);
    localEnergyDiffs[iw] = -std::sqrt(wgtinv) * (eloc - eavg);
  }

  // gather is a no-op without MPI, so copy directly when running on a single rank
  if (myComm.size() == 1)
  {
    std::copy(localEnergyDiffs.begin(), localEnergyDiffs.end(), ham.begin());
    std::copy(localDerivDiffs.begin(), localDerivDiffs.end(), derivMat.begin());
    return;
  }

  std::vector<Return_rt> hamVec(getNumSamples());
  //gather local energies into global energies
  myComm.gather(localEnergyDiffs, hamVec);
  std::copy(hamVec.begin(), hamVec.end(), ham.begin());

  //gather local derivs into global derivs
  std::vector<Return_rt> derivVec(getNumSamples() * getNumParams());
  myComm.gather(localDerivDiffs, derivVec);
  std::copy(derivVec.begin(), derivVec.end(), derivMat.begin());
}

void CostFunction::constructDerivativeMatrices(Vector<Return_rt>& ham,
                                               Matrix<Return_rt>& derivMat,
                                               Matrix<Return_rt>& hamDerivMat)
{
  ScopedTimer tmp_timer(fill_timer_);

  const int num_params = getNumParams();
  ham.resize(rank_local_num_samples_);
  derivMat.resize(rank_local_num_samples_, num_params);
  hamDerivMat.resize(rank_local_num_samples_, num_params);

  Return_rt eavg       = SumValue[SUM_E_WGT] / SumValue[SUM_WGT];
  std::vector<Return_t> derivAvg(num_params, 0.0);
  Return_rt wgtinv = 1.0 / SumValue[SUM_WGT];

  for (int iw = 0; iw < rank_local_num_samples_; iw++)
  {
    const Return_rt* restrict saved = RecordsOnNode_[iw];
    Return_rt weight                = saved[REWEIGHT] * wgtinv;
    const Return_t* Dsaved          = DerivRecords_[iw];
    for (int pm = 0; pm < num_params; pm++)
      derivAvg[pm] += Dsaved[pm] * weight;
  }
  myComm.allreduce(derivAvg);

  for (int iw = 0; iw < rank_local_num_samples_; iw++)
  {
    const Return_rt* restrict saved = RecordsOnNode_[iw];
    const Return_t* Dsaved          = DerivRecords_[iw];
    const Return_rt* HDsaved        = HDerivRecords_[iw];
    Return_rt eloc                  = saved[ENERGY_NEW];
    Return_rt weight                = saved[REWEIGHT] * wgtinv;

    size_t opt_num_crowds = walkers_per_crowd_.size();
    std::vector<int> params_per_crowd(opt_num_crowds + 1);
    FairDivide(getNumParams(), opt_num_crowds, params_per_crowd);

    auto build = [](int crowd_id, std::vector<int>& crowd_ranges, int num_params, int iw, const Return_t* Dsaved,
                    const Return_rt* HDsaved, Return_rt weight, Return_rt eloc,
                    std::vector<Return_t>& derivAvg, Matrix<Return_rt>& derivMat, Matrix<Return_rt>& hamDerivMat)
    {
      int local_pm_start = crowd_ranges[crowd_id];
      int local_pm_end   = crowd_ranges[crowd_id + 1];

      for (int pm = local_pm_start; pm < local_pm_end; pm++)
      {
        derivMat(iw, pm)    = std::sqrt(weight) * std::real(Dsaved[pm] - derivAvg[pm]);
        hamDerivMat(iw, pm) = std::sqrt(weight) * (HDsaved[pm] + eloc * derivMat(iw, pm));
      }
    };
    ParallelExecutor<> crowd_tasks;
    crowd_tasks(opt_num_crowds, build, params_per_crowd, num_params, iw, Dsaved, HDsaved, weight, eloc, derivAvg, derivMat, hamDerivMat);
    ham[iw] = 2.0 * std::sqrt(weight) * (eloc - eavg);
  }
}

void CostFunction::setRng(RefVector<RandomBase<FullPrecRealType>> r)
{
  if (MoverRng.size() < r.size())
  {
    MoverRng.resize(r.size());
    RngSaved.resize(r.size());
  }
  for (int ip = 0; ip < r.size(); ++ip)
    MoverRng[ip] = &r[ip].get();
  for (int ip = 0; ip < r.size(); ++ip)
    RngSaved[ip] = r[ip].get().makeClone();
}

void CostFunction::setTargetEnergy(Return_rt et)
{
  //evaluate effective target energy
  EtargetEff = Etarget = et;
  //     app_log() << "Effective Target Energy = " << EtargetEff << std::endl;
  //     app_log() << "Cost Function = " << w_en << "*<E> + "
  //     << w_var << "*<Var> + " << w_w << "*<Var(unreweighted)> " << std::endl;
  //if(UseWeight)
  //app_log() << "Correlated sampling is used." << std::endl;
  //else
  //app_log() << "Weight is set to one." << std::endl;
  //     if (msg_stream)
  //       {
  //         *msg_stream << "  Total number of walkers          = " << NumSamples << std::endl;
  //         *msg_stream << "  Effective Target Energy = " << EtargetEff << std::endl;
  //         *msg_stream << "  Cost Function = " << w_en << "*<E> + " << w_var << "*<Var> + " << w_w << "*<Var(unreweighted)> " << std::endl;
  //         *msg_stream << "  Optimization report = ";
  //         *msg_stream << "cost, walkers, eavg/wgt, eavg/walkers, evar/wgt, evar/walkers, evar_abs\n";
  //         *msg_stream << "  Optimized variables = " << opt_vars.name(0);
  //         for (int i=1; i<opt_vars.size(); ++i) *msg_stream << "," << opt_vars.name(i) ;
  //         *msg_stream << std::endl;
  //       }
}


void CostFunction::printEstimates()
{
  app_log() << "      Current ene:     " << curAvg_w << std::endl;
  app_log() << "      Current var:     " << curVar_w << std::endl;
  app_log() << "      Current ene_urw:     " << curAvg << std::endl;
  app_log() << "      Current var_urw: " << curVar << std::endl;
}

CostFunction::Return_rt CostFunction::computedCost()
{
  //   Assumes the Sums have been computed all ready
  //Estimators::accumulate has been called by correlatedSampling
  curAvg_w         = SumValue[SUM_E_WGT] / SumValue[SUM_WGT];
  curVar_w         = SumValue[SUM_ESQ_WGT] / SumValue[SUM_WGT] - curAvg_w * curAvg_w;
  Return_rt wgtinv = 1.0 / static_cast<Return_rt>(NumSamples);
  // app_log() << "wgtinv = " << wgtinv << std::endl;
  curAvg     = SumValue[SUM_E_BARE] * wgtinv;
  curVar     = SumValue[SUM_ESQ_BARE] * wgtinv - curAvg * curAvg;
  curVar_abs = SumValue[SUM_ABSE_WGT] / SumValue[SUM_WGT];
  // app_log() << "curVar     = " << curVar
  //     << "   curAvg     = " << curAvg << std::endl;
  // app_log() << "SumValue[SUM_WGT] = " << SumValue[SUM_WGT] << std::endl;
  // app_log() << "SumValue[SUM_WGTSQ] = " << SumValue[SUM_WGTSQ] << std::endl;
  // app_log() << "SumValue[SUM_ABSE_WGT] = " << SumValue[SUM_ABSE_WGT] << std::endl;
  // app_log() << "SumValue[SUM_E_WGT] = " << SumValue[SUM_E_WGT] << std::endl;
  // app_log() << "SumValue[SUM_ESQ_WGT] = " << SumValue[SUM_ESQ_WGT] << std::endl;
  CostValue             = 0.0;
  const Return_rt small = 1.0e-10;
  if (std::abs(w_abs) > small)
    CostValue += w_abs * curVar_abs;
  if (std::abs(w_var) > small)
    CostValue += w_var * curVar_w;
  if (std::abs(w_en) > small)
    CostValue += w_en * curAvg_w;
  if (std::abs(w_w) > small)
    CostValue += w_w * curVar;
  return CostValue;
}

void CostFunction::reportParameters()
{
  //final reset
  resetPsi(true);
  if (!myComm.rank())
  {
    // Pretty print the wave function parameters.
    *msg_stream << "  Updated wave function parameters:\n";
    opt_vars.print(*msg_stream, 4 /* left padding spaces */, true);
    *msg_stream << std::endl;

    std::string vp_fname(RootName + ".vp.h5");
    *msg_stream << "  Updated wavefunction vp file " << vp_fname << std::endl;
    hdf_archive hout;
    opt_vars.writeToHDF(vp_fname, hout);

    UniqueOptObjRefs opt_obj_refs = Psi.extractOptimizableObjectRefs();
    for (auto opt_obj : opt_obj_refs)
      opt_obj.get().writeVariationalParameters(hout);

    std::string newxml = RootName + ".opt.xml";
    *msg_stream << "  Updated wavefunction xml file " << newxml << std::endl;
    updateXmlNodes();
    xmlSaveFormatFile(newxml.c_str(), m_doc_out, 1);
  }
}
/** This function stores optimized CI coefficients in HDF5 
  * Other parameters (Jastors, orbitals), can also be stored to H5 from this function
  * This function should be called before reportParameters()
  * Since it is needed to call updateXmlNodes() and xmlSaveFormatFile()
  * While it is possible to call updateXmlNodes() from WFOptDriver.cpp 
  * It is not clean to call xmlSaveFormatFile() from WFOptDriver.cpp 
  *
  * @param opt_vars.size() opt_vars.name(i) opt_vars[i]
  * 
  * opt_vars.size(): contains the total number of Optimized variables (not Only CI coeff)
  * opt_vars.name(i): the tag of the optimized variable. To store we use the name of the variable 
  * opt_vars[i]: The new value of the optimized variable 
*/
void CostFunction::reportParametersH5()
{
  if (!myComm.rank())
  {
    int ci_size = 0;
    std::vector<OptVariables::real_type> CIcoeff;
    for (int i = 0; i < opt_vars.size(); i++)
    {
      std::array<char, 128> Coeff;
      if (std::snprintf(Coeff.data(), Coeff.size(), "CIcoeff_%d", ci_size + 1) < 0)
        throw std::runtime_error("Error generating fileroot");
      if (opt_vars.name(i) != Coeff.data())
      {
        if (ci_size > 0)
          break;
        else
          continue;
      }

      CIcoeff.push_back(opt_vars[i]);
      ci_size++;
    }
    if (ci_size > 0)
    {
      CI_Opt = true;
      newh5  = RootName + ".opt.h5";
      *msg_stream << "  <Ci Coeffs saved in opt_coeffs=\"" << newh5 << "\">" << std::endl;
      hdf_archive hout;
      hout.create(newh5, H5F_ACC_TRUNC);
      hout.push("MultiDet", true);
      hout.write(ci_size, "NbDet");
      hout.write(CIcoeff, "Coeff");
      hout.close();
    }
  }
}


/** Parses the xml input file for parameter definitions for the wavefunction optimization.
 * @param q current xmlNode
 * @return true if successful
 *
 * Must provide a list of the id's of the variables to be optimized. Other available elements
 <ul>
 <li> mcwalkerset->file: name of configuration file
 <li> optimize->method: method of optimization, right now only
 congjugate gradient
 <li> cost->weight: either weight for the energy term, default 1.0,
 or weight for the variance, default 1.0
 <li> tolerance: for conjugate gradient, default 1e-8
 <li> stepsize: for conjugate gradient, default 0.01
 <li> epsilon: for conjugate gradient, default 1e-6
 </ul>
 */
bool CostFunction::put(xmlNodePtr q)
{
  std::string includeNonlocalH;
  std::string computeNLPPderiv;
  std::string GEVType;
  astring variational_subset_str;
  ParameterSet m_param;
  m_param.add(MinNumWalkers, "minwalkers");
  m_param.add(MaxWeight, "maxWeight");
  m_param.add(includeNonlocalH, "nonlocalpp", {}, TagStatus::DEPRECATED);
  m_param.add(computeNLPPderiv, "use_nonlocalpp_deriv", {}, TagStatus::DEPRECATED);
  m_param.add(w_beta, "beta");
  m_param.add(GEVType, "GEVMethod", {}, TagStatus::DEPRECATED);
  m_param.add(targetExcitedStr, "targetExcited");
  m_param.add(omega_shift, "omega");
  m_param.add(do_override_output, "output_vp_override", {true});
  m_param.add(variational_subset_str, "variational_subset");
  m_param.put(q);

  if (!includeNonlocalH.empty())
    app_warning() << "'nonlocalpp' no more affects any part of the execution. Please remove it from your input file."
                  << std::endl;
  if (!computeNLPPderiv.empty())
    app_warning()
        << "'use_nonlocalpp_deriv' no more affects any part of the execution. Please remove it from your input file."
        << std::endl;

  targetExcitedStr = lowerCase(targetExcitedStr);
  targetExcited    = (targetExcitedStr == "yes");

  variational_subset_names = convertStrToVec<std::string>(variational_subset_str.s);

  // app_log() << "  CostFunction::put " << std::endl;
  // m_param.get(app_log());

  // parse "cost"
  std::vector<xmlNodePtr> cset;
  processChildren(q, [&](const std::string& cname, const xmlNodePtr element) {
    if (cname == "cost")
      cset.push_back(element);
  });

  UniqueOptObjRefs opt_obj_refs = extractOptimizableObjects(Psi);
  app_log() << " TrialWaveFunction \"" << Psi.getName() << "\" has " << opt_obj_refs.size()
            << " optimizable objects:" << std::endl;
  for (OptimizableObject& obj : opt_obj_refs)
    app_log() << "   '" << obj.getName() << "'" << (obj.isOptimized() ? " optimized" : " fixed") << std::endl;

  //build optimizables from the wavefunction
  opt_vars.clear();
  for (OptimizableObject& obj : opt_obj_refs)
    if (obj.isOptimized())
      obj.checkInVariablesExclusive(opt_vars);
  opt_vars.resetIndex();
  app_log() << " Variational subset selects " << opt_vars.size() << " parameters." << std::endl;

  //synchronize opt_vars
  InitVariables = opt_vars;
  //get the indices
  Psi.checkOutVariables(opt_vars);

  if (const auto num_opt_vars = opt_vars.size(); num_opt_vars == 0)
    throw UniformCommunicateError("CostFunction::put No valid optimizable variables are found.");
  else
    app_log() << " In total " << num_opt_vars << " parameters being optimized after applying constraints." << std::endl;
  //     app_log() << "<active-optimizables> " << std::endl;
  //     opt_vars.print(app_log());
  //     app_log() << "</active-optimizables>" << std::endl;
  if (msg_stream)
    msg_stream->setf(std::ios::scientific, std::ios::floatfield);
  resetPsi();
  //     Psi.reportStatus(app_log());
  //set the cost function
  if (cset.empty())
  {
    if (msg_stream)
      *msg_stream << " Using Default Cost Function: Cost = <|E-E_ff|^2>" << std::endl;
  }
  else
    resetCostFunction(cset);
  //maybe overwritten but will try out
  EtargetEff = Etarget;
  return true;
}

void CostFunction::resetCostFunction(std::vector<xmlNodePtr>& cset)
{
  for (int i = 0; i < cset.size(); i++)
  {
    std::string pname;
    OhmmsAttributeSet pAttrib;
    pAttrib.add(pname, "name");
    pAttrib.put(cset[i]);
    if (pname == "energy")
      putContent(w_en, cset[i]);
    else if ((pname == "variance") || (pname == "unreweightedvariance"))
      putContent(w_w, cset[i]);
    else if (pname == "difference")
      putContent(w_abs, cset[i]);
    else if ((pname == "reweightedVariance") || (pname == "reweightedvariance"))
      putContent(w_var, cset[i]);
  }
}


void CostFunction::updateXmlNodes()
{
  if (m_doc_out == NULL) //first time, create a document tree and get parameters and attributes to be updated
  {
    m_doc_out          = xmlNewDoc((const xmlChar*)"1.0");
    xmlNodePtr qm_root = xmlNewNode(NULL, BAD_CAST "qmcsystem");
    xmlNodePtr wf_root = xmlAddChild(qm_root, xmlCopyNode(m_wfPtr, 1));
    xmlDocSetRootElement(m_doc_out, qm_root);
    xmlXPathContextPtr acontext = xmlXPathNewContext(m_doc_out);

    if (do_override_output)
    {
      std::ostringstream vp_filename;
      vp_filename << RootName << ".vp.h5";

      OhmmsXPathObject vp_file_nodes("//override_variational_parameters", acontext);
      if (vp_file_nodes.empty())
      {
        // Element is not present. Create a new one.
        xmlNodePtr vp_file_node = xmlNewNode(NULL, BAD_CAST "override_variational_parameters");
        xmlSetProp(vp_file_node, BAD_CAST "href", BAD_CAST vp_filename.str().c_str());
        xmlAddChild(wf_root, vp_file_node);
      }
      else
      {
        // Element is present. Rewrite the href attribute.
        for (int iparam = 0; iparam < vp_file_nodes.size(); iparam++)
        {
          xmlSetProp(vp_file_nodes[iparam], BAD_CAST "href", BAD_CAST vp_filename.str().c_str());
        }
      }
    }

    //check var
    xmlXPathObjectPtr result = xmlXPathEvalExpression((const xmlChar*)"//var", acontext);
    for (int iparam = 0; iparam < result->nodesetval->nodeNr; iparam++)
    {
      xmlNodePtr cur = result->nodesetval->nodeTab[iparam];
      std::string aname(getXMLAttributeValue(cur, "id"));
      if (aname.empty())
        continue;
      if (auto oit = opt_vars.find(aname); oit != opt_vars.end())
        paramNodes[aname] = cur;
    }
    xmlXPathFreeObject(result);
    //check radfunc
    result = xmlXPathEvalExpression((const xmlChar*)"//radfunc", acontext);
    for (int iparam = 0; iparam < result->nodesetval->nodeNr; iparam++)
    {
      xmlNodePtr cur = result->nodesetval->nodeTab[iparam];
      std::string aname(getXMLAttributeValue(cur, "id"));
      if (aname.empty())
        continue;
      if (xmlAttrPtr aptr = xmlHasProp(cur, (const xmlChar*)"exponent"); aptr != nullptr)
      {
        std::string expID = aname + "_E";
        if (auto oit = opt_vars.find(expID); oit != opt_vars.end())
          attribNodes[expID] = std::pair<xmlNodePtr, std::string>(cur, "exponent");
      }
      std::string cID = aname + "_C";
      if (xmlAttrPtr aptr = xmlHasProp(cur, (const xmlChar*)"contraction"); aptr != nullptr)
        if (auto oit = opt_vars.find(cID); oit != opt_vars.end())
          attribNodes[cID] = std::pair<xmlNodePtr, std::string>(cur, "contraction");
    }
    xmlXPathFreeObject(result);
    //check ci
    result = xmlXPathEvalExpression((const xmlChar*)"//ci", acontext);
    for (int iparam = 0; iparam < result->nodesetval->nodeNr; iparam++)
    {
      xmlNodePtr cur = result->nodesetval->nodeTab[iparam];
      std::string aname(getXMLAttributeValue(cur, "id"));
      if (aname.empty())
        continue;
      xmlAttrPtr aptr = xmlHasProp(cur, (const xmlChar*)"coeff");
      OptVariables::iterator oit(opt_vars.find(aname));
      if (xmlAttrPtr aptr = xmlHasProp(cur, (const xmlChar*)"coeff"); aptr != NULL)
        if (auto oit = opt_vars.find(aname); oit != opt_vars.end())
          attribNodes[aname] = std::pair<xmlNodePtr, std::string>(cur, "coeff");
    }
    xmlXPathFreeObject(result);
    //check csf
    result = xmlXPathEvalExpression((const xmlChar*)"//csf", acontext);
    for (int iparam = 0; iparam < result->nodesetval->nodeNr; iparam++)
    {
      xmlNodePtr cur = result->nodesetval->nodeTab[iparam];
      std::string aname(getXMLAttributeValue(cur, "id"));
      if (aname.empty())
        continue;
      if (xmlAttrPtr aptr = xmlHasProp(cur, (const xmlChar*)"coeff"); aptr != nullptr)
        if (auto oit = opt_vars.find(aname); oit != opt_vars.end())
          attribNodes[aname] = std::pair<xmlNodePtr, std::string>(cur, "coeff");
    }
    xmlXPathFreeObject(result);
    if (CI_Opt)
    {
      //check multidet
      result = xmlXPathEvalExpression((const xmlChar*)"//detlist", acontext);
      for (int iparam = 0; iparam < result->nodesetval->nodeNr; iparam++)
      {
        xmlNodePtr cur = result->nodesetval->nodeTab[iparam];
        xmlSetProp(cur, (const xmlChar*)"opt_coeffs", (const xmlChar*)newh5.c_str());
      }
      xmlXPathFreeObject(result);
    }

    addCoefficients(acontext, "//coefficient");
    addCoefficients(acontext, "//coefficients");
    addCJParams(acontext, "//jastrow");
    xmlXPathFreeContext(acontext);
  }
  for (const auto& [pname, pptr] : paramNodes)
  {
    //FIXME real value is forced here to makde sure that the code builds
    Return_rt v = std::real(opt_vars[pname]);
    getContent(v, pptr);
  }
  for (const auto& [aname, attrib] : attribNodes)
  {
    std::ostringstream vout;
    vout.setf(std::ios::scientific, std::ios::floatfield);
    vout.precision(16);
    vout << opt_vars[aname];
    xmlSetProp(attrib.first, (const xmlChar*)attrib.second.c_str(), (const xmlChar*)vout.str().c_str());
  }
  for (const auto& [cname, cptr] : coeffNodes)
  {
    std::string rname(cname);
    OhmmsAttributeSet cAttrib;
    std::string datatype("none");
    std::string aname("0");
    cAttrib.add(datatype, "type");
    cAttrib.add(aname, "id");
    cAttrib.put(cptr);
    if (datatype == "Array")
    {
      //
      aname.append("_");
      std::vector<Return_rt> c;
      for (const auto& [name, value] : opt_vars)
      {
        if (name.find(aname) == 0)
        {
          //FIXME real value is forced here to makde sure that the code builds
          c.push_back(std::real(value));
        }
      }
      xmlNodePtr contentPtr = cptr;
      if (xmlNodeIsText(contentPtr->children))
        contentPtr = contentPtr->children;
      getContent(c, contentPtr);
    }
    // counting jastrow variables
    else if (rname.find("cj_") == 0)
    {
      printCJParams(cptr, rname);
    }
    else
    {
      xmlNodePtr cur = cptr->children;
      while (cur != NULL)
      {
        std::string childName((const char*)(cur->name));
        if (childName == "lambda")
        {
          int i = 0;
          int j = -1;
          OhmmsAttributeSet pAttrib;
          pAttrib.add(i, "i");
          pAttrib.add(j, "j");
          pAttrib.put(cur);
          std::string lambda_id = rname + "_" + std::to_string(i);
          if (j >= 0)
            lambda_id += "_" + std::to_string(j);
          OptVariables::iterator vTarget(opt_vars.find(lambda_id));
          if (vTarget != opt_vars.end())
          {
            std::ostringstream vout;
            vout.setf(std::ios::scientific, std::ios::floatfield);
            vout.precision(16);
            vout << (*vTarget).second;
            xmlSetProp(cur, (const xmlChar*)"c", (const xmlChar*)vout.str().c_str());
          }
        }
        cur = cur->next;
      }
    }
  }
}

/** add coefficient or coefficients
 * @param acontext context from which xpath cname is searched
 * @param cname xpath
 */
void CostFunction::addCoefficients(xmlXPathContextPtr acontext, const char* cname)
{
  xmlXPathObjectPtr result = xmlXPathEvalExpression((const xmlChar*)cname, acontext);
  for (int iparam = 0; iparam < result->nodesetval->nodeNr; iparam++)
  {
    xmlNodePtr cur = result->nodesetval->nodeTab[iparam];
    OhmmsAttributeSet cAttrib;
    std::string aname("0");
    std::string optimize("yes");
    std::string datatype("none");
    cAttrib.add(aname, "id");
    cAttrib.add(aname, "name");
    cAttrib.add(datatype, "type");
    cAttrib.add(optimize, "optimize");
    cAttrib.put(cur);
    if (aname[0] == '0')
      continue;
    if (datatype == "Array")
    {
      if (optimize == "yes")
        coeffNodes[aname] = cur;
    }
    else
    {
      //check if any optimizables contains the id of coefficients
      bool notlisted = true;
      OptVariables::iterator oit(opt_vars.begin()), oit_end(opt_vars.end());
      while (notlisted && oit != oit_end)
      {
        const std::string& oname((*oit).first);
        notlisted = (oname.find(aname) >= oname.size());
        ++oit;
      }
      if (!notlisted)
      {
        coeffNodes[aname] = cur;
      }
    }
  }
  xmlXPathFreeObject(result);
}

void CostFunction::addCJParams(xmlXPathContextPtr acontext, const char* cname)
{
  xmlXPathObjectPtr result = xmlXPathEvalExpression((const xmlChar*)cname, acontext);
  for (int iparam = 0; iparam < result->nodesetval->nodeNr; iparam++)
  {
    // check that we're in a counting jastrow tag space
    xmlNodePtr cur = result->nodesetval->nodeTab[iparam];
    OhmmsAttributeSet cAttrib;
    std::string aname("none");
    std::string atype("none");
    cAttrib.add(aname, "name");
    cAttrib.add(atype, "type");
    cAttrib.put(cur);
    if (atype == "Counting")
    {
      // iterate through children
      xmlNodePtr cur2 = cur->xmlChildrenNode;
      int Fnum        = 0;
      bool Ftag_found = false;
      // find the <var name="F" /> tag, save the location
      while (cur2 != NULL)
      {
        std::string tname2((const char*)cur2->name);
        OhmmsAttributeSet cAttrib2;
        std::string aname2("none");
        std::string aopt2("yes");
        std::string ref_id("g0");
        cAttrib2.add(aname2, "name");
        cAttrib2.add(aopt2, "opt");
        cAttrib2.add(ref_id, "reference_id");
        cAttrib2.put(cur2);
        // find the <var name="F" /> tags and register the tag location first
        if (tname2 == "var" && aname2 == "F" && (aopt2 == "yes" || aopt2 == "true"))
        {
          coeffNodes["cj_F"] = cur2;
          Ftag_found         = true;
        }
        cur2 = cur2->next;
      }

      // count the total number of registered F matrix variables
      OptVariables::iterator oit(opt_vars.begin()), oit_end(opt_vars.end());
      for (; oit != oit_end; ++oit)
      {
        const std::string& oname((*oit).first);
        if (oname.find("F_") == 0)
          ++Fnum;
      }
      ++Fnum;

      // F variable tag isn't found; build the tag.
      if (!Ftag_found)
      {
        xmlNodeAddContent(cur, (const xmlChar*)"\n      ");
        xmlNodePtr F_tag = xmlNewChild(cur, NULL, (const xmlChar*)"var", NULL);
        xmlSetProp(F_tag, (const xmlChar*)"name", (const xmlChar*)"F");
        xmlSetProp(F_tag, (const xmlChar*)"opt", (const xmlChar*)"true");
        xmlNodeSetContent(F_tag, (const xmlChar*)" ");
        coeffNodes["cj_F"] = F_tag;
        xmlNodeAddContent(cur, (const xmlChar*)"\n    ");
      }

      cur2 = cur->xmlChildrenNode;
      while (cur2 != NULL)
      {
        std::string tname2((const char*)cur2->name);
        OhmmsAttributeSet cAttrib2;
        std::string aname2("none");
        std::string atype2("normalized_gaussian");
        std::string aopt2("yes");
        std::string ref_id("g0");
        cAttrib2.add(aname2, "name");
        cAttrib2.add(atype2, "type");
        cAttrib2.add(aopt2, "opt");
        cAttrib2.add(ref_id, "reference_id");
        cAttrib2.put(cur2);
        // find <region /> tag
        if (tname2 == "region" && (aopt2 == "true" || aopt2 == "yes") && Fnum != 0)
        {
          // if type is voronoi, reconstruct the tag structure
          if (atype2 == "voronoi")
          {
            // set property to normalized_gaussian, add reference, remove source
            xmlUnsetProp(cur, (const xmlChar*)"source");
            xmlSetProp(cur2, (const xmlChar*)"type", (const xmlChar*)"normalized_gaussian");
            xmlSetProp(cur2, (const xmlChar*)"reference_id", (const xmlChar*)ref_id.c_str());
            // remove existing children
            xmlNodePtr child = cur2->xmlChildrenNode;
            while (child != NULL)
            {
              xmlUnlinkNode(child);
              child = cur2->xmlChildrenNode;
            }
            // get Fdim
            int Fdim = (std::sqrt(1 + 8 * Fnum) - 1) / 2;
            for (int i = 0; i < Fdim; ++i)
            {
              std::ostringstream os;
              os << "g" << i;
              std::string gid = os.str();
              std::string opt = (gid != ref_id) ? "true" : "false";

              // create function tag, set id
              xmlNodeAddContent(cur2, (const xmlChar*)"\n        ");
              xmlNodePtr function_tag = xmlNewChild(cur2, NULL, (const xmlChar*)"function", NULL);
              xmlNewProp(function_tag, (const xmlChar*)"id", (const xmlChar*)gid.c_str());
              xmlNodeAddContent(function_tag, (const xmlChar*)"\n          ");
              // create A tag
              xmlNodePtr A_tag = xmlNewChild(function_tag, NULL, (const xmlChar*)"var", NULL);
              xmlNodeAddContent(function_tag, (const xmlChar*)"\n          ");
              xmlNewProp(A_tag, (const xmlChar*)"name", (const xmlChar*)"A");
              xmlNewProp(A_tag, (const xmlChar*)"opt", (const xmlChar*)opt.c_str());
              os.str("");
              if (gid == ref_id)
              {
                os << std::setprecision(6) << std::scientific;
                os << InitVariables.find(gid + "_A_xx")->second << " " << InitVariables.find(gid + "_A_xy")->second
                   << " " << InitVariables.find(gid + "_A_xz")->second << " "
                   << InitVariables.find(gid + "_A_yy")->second << " " << InitVariables.find(gid + "_A_yz")->second
                   << " " << InitVariables.find(gid + "_A_zz")->second;
              }
              else
                os << " ";
              xmlNodeSetContent(A_tag, (const xmlChar*)(os.str().c_str()));

              // create B tag
              xmlNodePtr B_tag = xmlNewChild(function_tag, NULL, (const xmlChar*)"var", NULL);
              xmlNodeAddContent(function_tag, (const xmlChar*)"\n          ");
              xmlNewProp(B_tag, (const xmlChar*)"name", (const xmlChar*)"B");
              xmlNewProp(B_tag, (const xmlChar*)"opt", (const xmlChar*)opt.c_str());
              os.str("");
              if (gid == ref_id)
              {
                os << std::setprecision(6) << std::scientific;
                os << InitVariables.find(gid + "_B_x")->second << " " << InitVariables.find(gid + "_B_y")->second << " "
                   << InitVariables.find(gid + "_B_z")->second;
              }
              else
                os << " ";
              xmlNodeSetContent(B_tag, (const xmlChar*)(os.str().c_str()));

              // create C tag
              xmlNodePtr C_tag = xmlNewChild(function_tag, NULL, (const xmlChar*)"var", NULL);
              xmlNodeAddContent(function_tag, (const xmlChar*)"\n        ");
              xmlNewProp(C_tag, (const xmlChar*)"name", (const xmlChar*)"C");
              xmlNewProp(C_tag, (const xmlChar*)"opt", (const xmlChar*)opt.c_str());
              os.str("");
              if (gid == ref_id)
              {
                os << std::setprecision(6) << std::scientific;
                os << InitVariables.find(gid + "_C")->second;
              }
              else
                os << " ";
              xmlNodeSetContent(C_tag, (const xmlChar*)(os.str().c_str()));
            }
            xmlNodeAddContent(cur2, (const xmlChar*)"\n      ");
          }

          // register the optimizable variables for each function
          // find <function /> tags
          xmlNodePtr cur3 = cur2->xmlChildrenNode;
          while (cur3 != NULL)
          {
            std::string tname3((const char*)cur3->name);
            OhmmsAttributeSet cAttrib3;
            std::string fid("none");
            cAttrib3.add(fid, "id");
            cAttrib3.put(cur3);
            // for each function tag, register coeffNodes[gid_A/B/C] as each variable location
            if (tname3 == "function")
            {
              // find <var name="A/B/C" /> tags
              xmlNodePtr cur4 = cur3->xmlChildrenNode;
              while (cur4 != NULL)
              {
                std::string tname4((const char*)cur4->name);
                OhmmsAttributeSet cAttrib4;
                std::string aname4("none");
                std::string aopt4("false");
                cAttrib4.add(aname4, "name");
                cAttrib4.add(aopt4, "opt");
                cAttrib4.put(cur4);
                if (tname4 == "var" && (aopt4 == "true" || aopt4 == "yes"))
                {
                  std::string varname = "cj_" + fid + "_" + aname4;
                  bool notlisted      = true;
                  OptVariables::iterator oit(opt_vars.begin()), oit_end(opt_vars.end());
                  while (notlisted && oit != oit_end)
                  {
                    const std::string& oname((*oit).first);
                    notlisted = (oname.find(varname.substr(3)) >= oname.size());
                    ++oit;
                  }
                  if (!notlisted)
                  {
                    coeffNodes[varname] = cur4;
                  }
                }
                cur4 = cur4->next;
              }
            }
            cur3 = cur3->next;
          }
        }
        cur2 = cur2->next;
      }
    }
  }
  xmlXPathFreeObject(result);
}


void CostFunction::printCJParams(xmlNodePtr cur, std::string& rname)
{
  OptVariables::iterator vit(opt_vars.begin());
  // F matrix variables
  if (rname.find("cj_F") < rname.size())
  {
    // get a vector of pairs with f matrix names, values
    std::vector<Return_rt> f_vals;
    for (auto vit = opt_vars.begin(); vit != opt_vars.end(); ++vit)
    {
      if ((*vit).first.find("F_") == 0)
      {
        Return_rt fval = std::real(vit->second);
        f_vals.push_back(fval);
      }
    }
    // manually add final element = 0
    f_vals.push_back(0);
    // get the dimensions of the f matrix
    int Fdim = (std::sqrt(1 + 8 * f_vals.size()) - 1) / 2;
    std::ostringstream os;
    std::string pad_str = std::string(14, ' ');
    os << std::endl;
    os << std::setprecision(6) << std::scientific;
    // print out the values with the proper indentation
    auto fit = f_vals.begin();
    for (int i = 0; i < Fdim; ++i)
    {
      os << pad_str;
      for (int j = 0; j < Fdim; ++j)
      {
        if (j < i)
          os << pad_str; //print blank
        else             // print value
        {
          os << "  " << (*fit);
          ++fit;
        }
      }
      // line break
      if (i < Fdim - 1)
        os << std::endl;
    }
    // assign to tag
    xmlNodePtr cur2 = cur->children;
    xmlNodeSetContent(cur2, (const xmlChar*)(os.str().c_str()));
    xmlNodeAddContent(cur2, (const xmlChar*)"\n      ");
  }
  // gaussian function parameters A, B, C
  else
  {
    std::string var_prefix = rname.substr(3);
    std::vector<Return_rt> vals;

    for (auto vit = opt_vars.begin(); vit != opt_vars.end(); ++vit)
    {
      if (vit->first.find(var_prefix) == 0)
      {
        Return_rt val = std::real(vit->second);
        vals.push_back(val);
      }
    }
    std::ostringstream os;
    os << std::setprecision(6) << std::scientific;
    for (int i = 0; i < vals.size(); ++i)
    {
      os << vals[i];
      if (i < vals.size() - 1)
        os << " ";
    }
    xmlNodePtr cur2 = cur->children;
    xmlNodeSetContent(cur2, (const xmlChar*)(os.str().c_str()));
  }
}

bool CostFunction::isEffectiveWeightValid(EffectiveWeight effective_weight) const
{
  app_log() << "Effective weight of all the samples measured by correlated sampling is " << effective_weight
            << std::endl;
  if (effective_weight < MinNumWalkers)
  {
    app_warning() << "    Smaller than the user specified threshold \"minwalkers\" = " << MinNumWalkers << std::endl
                  << "  If this message appears frequently. You might have to be cautious. " << std::endl
                  << "  Find info about parameter \"minwalkers\" in the user manual!" << std::endl;
    return false;
  }

  return true;
}

UniqueOptObjRefs CostFunction::extractOptimizableObjects(TrialWaveFunction& psi) const
{
  const auto& names(variational_subset_names);
  // survey all the optimizable objects
  const auto opt_obj_refs = psi.extractOptimizableObjectRefs();
  // check if input names are valid
  for (auto& name : names)
    if (std::find_if(opt_obj_refs.begin(), opt_obj_refs.end(),
                     [&name](const OptimizableObject& obj) { return name == obj.getName(); }) == opt_obj_refs.end())
    {
      std::ostringstream msg;
      msg << "Variational subset entry '" << name << "' doesn't exist in the trial wavefunction which contains";
      for (OptimizableObject& obj : opt_obj_refs)
        msg << " '" << obj.getName() << "'";
      msg << "." << std::endl;
      throw UniformCommunicateError(msg.str());
    }

  for (OptimizableObject& obj : opt_obj_refs)
    obj.setOptimization(names.empty() || std::find_if(names.begin(), names.end(), [&obj](const std::string& name) {
                                           return name == obj.getName();
                                         }) != names.end());
  return opt_obj_refs;
}

void CostFunction::resetOptimizableObjects(TrialWaveFunction& psi, const OptVariables& opt_variables) const
{
  const auto opt_obj_refs = extractOptimizableObjects(psi);
  for (OptimizableObject& obj : opt_obj_refs)
    if (obj.isOptimized())
      obj.resetParametersExclusive(opt_variables);
}

} // namespace qmcplusplus
