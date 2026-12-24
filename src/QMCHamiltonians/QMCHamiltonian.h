//////////////////////////////////////////////////////////////////////////////////////
// This file is distributed under the University of Illinois/NCSA Open Source License.
// See LICENSE file in top directory for details.
//
// Copyright (c) 2022 QMCPACK developers.
//
// File developed by: Ken Esler, kpesler@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeremy McMinnis, jmcminis@gmail.com, University of Illinois at Urbana-Champaign
//                    Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//                    Jaron T. Krogel, krogeljt@ornl.gov, Oak Ridge National Laboratory
//                    Mark A. Berrill, berrillma@ornl.gov, Oak Ridge National Laboratory
//                    Peter W. Doak, doakpw@ornl.gov, Oak Ridge National Laboratory
//
// File created by: Jeongnim Kim, jeongnim.kim@gmail.com, University of Illinois at Urbana-Champaign
//////////////////////////////////////////////////////////////////////////////////////


/**@file QMCHamiltonian.h
 *@brief Declaration of QMCHamiltonian
 */
#ifndef QMCPLUSPLUS_HAMILTONIAN_H
#define QMCPLUSPLUS_HAMILTONIAN_H

#include <string_view>

#include <ResourceHandle.h>

#include "QMCHamiltonians/L2Potential.h"
#include "Configuration.h"
#include "QMCDrivers/WalkerProperties.h"
#include "QMCHamiltonians/OperatorBase.h"
#include "QMCWaveFunctions/TWFFastDerivWrapper.h"
#include "Utilities/Resource.h"
#if !defined(REMOVE_TRACEMANAGER)
#include "Estimators/TraceManager.h"
#endif
#include "QMCWaveFunctions/OrbitalSetTraits.h"

namespace qmcplusplus
{
class MCWalkerConfiguration;
class HamiltonianFactory;

/**  Collection of Local Energy Operators
 *
 * Note that QMCHamiltonian is not derived from QMCHmailtonianBase.
 */
class QMCHamiltonian
{
  friend class HamiltonianFactory;

public:
  using Return_t         = OperatorBase::Return_t;
  using PosType          = OperatorBase::PosType;
  using TensorType       = OperatorBase::TensorType;
  using RealType         = OperatorBase::RealType;
  using ValueType        = OperatorBase::ValueType;
  using FullPrecRealType = QMCTraits::FullPrecRealType;
  using PropertySetType  = OperatorBase::PropertySetType;
  using BufferType       = OperatorBase::BufferType;
  using Walker_t         = OperatorBase::Walker_t;
  using WP               = WalkerProperties::Indexes;
  using ValueMatrix      = SPOSet::ValueMatrix;
  using GradMatrix       = SPOSet::GradMatrix;
  enum
  {
    DIM = OHMMS_DIM
  };

  ///constructor
  QMCHamiltonian(const std::string& aname = "psi0");

  ///destructor
  ~QMCHamiltonian();

  ///add an operator
  void addOperator(std::unique_ptr<OperatorBase>&& h, const std::string& aname, bool physical = true);

  ///record the name-type pair of an operator
  void addOperatorType(const std::string& name, const std::string& type);

  ///return type of named H element or fail
  const std::string& getOperatorType(const std::string& name);

  ///return the number of Hamiltonians
  inline int size() const { return H.size(); }

  ///return the total number of Hamiltonians (physical + aux)
  inline int total_size() const { return H.size() + auxH.size(); }

  /** return i-th OperatorBase
   * @param i index of the OperatorBase
   * @return H[i]
   */
  OperatorBase* getComponent(int i) const { return H[i].get(); }

  /** return components, auxH not included, depending on TWF.
   */
  RefVector<OperatorBase> getTWFDependentComponents();

  /** return auxH components depending on TWF, filtered by property/collectable mode.
   */
  RefVector<OperatorBase> getAuxTWFDependentComponents(bool do_properties = true, bool do_collectables = true) const;

#if !defined(REMOVE_TRACEMANAGER)
  ///initialize trace data
  void initialize_traces(TraceManager& tm, ParticleSet& P);

  ///collect walker trace data
  void collect_walker_traces(Walker_t& walker, int step);

  ///finalize trace data
  void finalize_traces();
#endif

  /**
   * \defgroup Functions to get/put observables
   */
  /**@{*/
  /** add each term to the PropertyList for averages
   * @param plist a set of properties to which this Hamiltonian add the observables
   */
  //void addObservables(PropertySetType& plist);

  /** add each term to P.PropertyList and P.mcObservables
   * @param P particle set to which observables are added
   * @return the number of observables
   */
  int addObservables(ParticleSet& P);

  /** register obsevables so that their averages can be dumped to hdf5
   * @param h5desc has observable_helper for each h5 group
   * @param gid h5 group id to which the observable groups are added.
   */
  void registerObservables(std::vector<ObservableHelper>& h5desc, hdf_archive& file) const;
  /** register collectables so that their averages can be dumped to hdf5
   * @param h5desc has observable_helper for each h5 group
   * @param gid h5 group id to which the observable groups are added.
   *
   * Add observable_helper information for the data stored in ParticleSet::mcObservables.
   */
  void registerCollectables(std::vector<ObservableHelper>& h5desc, hdf_archive& file) const;

  /** Listener Registration
   *  This must be called on a QMCHamiltonian that has acquired multiwalker resources
   */
  static void mw_registerKineticListener(QMCHamiltonian& ham_leader, ListenerVector<RealType> listener);
  static void mw_registerLocalEnergyListener(QMCHamiltonian& ham_leader, ListenerVector<RealType> listener);
  static void mw_registerLocalPotentialListener(QMCHamiltonian& ham_leader, ListenerVector<RealType> listener);
  static void mw_registerLocalIonPotentialListener(QMCHamiltonian& ham_leader, ListenerVector<RealType> listener);

  /** Some Hamiltonian components need to be informed that they are in a per particle reporting
   *  situation so additional state can be added either to them or the objects they are strongly coupled with.
   *
   *  This includes evalation of hamiltonian components constants on a per particle basis and informing a components
   *  attached particle set that it needs to store per particle values for StructFact. This is a reason that the
   *  coupling between Hamiltonian components and particle sets can strong and must be correct.
   *
   *  This is not desirable and hopefully this state transformation message can be removed.
   */
  void informOperatorsOfListener();

  ///return true if
  inline bool hasPhysicalNLPP() const { return hasPhysicalNLPP_; }
  ///retrun the starting index
  inline int startIndex() const { return myIndex; }
  ///return the size of observables
  inline int sizeOfObservables() const { return Observables.size(); }
  ///return the size of collectables
  inline int sizeOfCollectables() const { return numCollectables; }
  ///return the value of the i-th observable
  inline RealType getObservable(int i) const { return Observables.Values[i]; }
  ///return the value of the observable with a set name if it exists
  inline int getObservable(std::string Oname) const
  {
    int rtval(-1);
    for (int io = 0; io < Observables.size(); io++)
    {
      if (Observables.Names[io] == Oname)
        return io;
    }
    return rtval;
  }
  ///return the name of the i-th observable
  inline std::string getObservableName(int i) const { return Observables.Names[i]; }

  /** save the values of Hamiltonian elements to the Properties
   *
   *  This creates a hard dependence on Walker using WalkerProperties to index its Properties.
   *  It also assumes no one else is sticking things into Walker's Properties and that
   *  It can access into it as if it were a raw FullPrecRealType array.
   *  
   */
  template<class IT, typename = std::enable_if_t<std::is_same<std::add_pointer<FullPrecRealType>::type, IT>::value>>
  inline void saveProperty(IT first)
  {
    first[WP::LOCALPOTENTIAL] = LocalEnergy - KineticEnergy;
    copy(Observables.begin(), Observables.end(), first + myIndex);
  }
  /**@}*/

  template<class IT, typename = std::enable_if_t<std::is_same<std::add_pointer<FullPrecRealType>::type, IT>::value>>
  inline void setProperty(IT first)
  {
    //       LocalEnergy=first[WP::LOCALENERGY];
    //       KineticEnergy=LocalEnergy-first[LOCALPOTENTIAL];
    copy(first + myIndex, first + myIndex + Observables.size(), Observables.begin());
  }

  void updateSource(ParticleSet& s);

  ////return the LocalEnergy \f$=\sum_i H^{qmc}_{i}\f$
  inline FullPrecRealType getLocalEnergy() { return LocalEnergy; }
  ////return the LocalPotential \f$=\sum_i H^{qmc}_{i} - KE\f$
  inline FullPrecRealType getLocalPotential() { return LocalEnergy - KineticEnergy; }
  inline FullPrecRealType getKineticEnergy() { return KineticEnergy; }
  void auxHevaluate(TrialWaveFunction& psi, ParticleSet& P);
  void auxHevaluate(TrialWaveFunction& psi, ParticleSet& P, Walker_t& ThisWalker);
  void auxHevaluate(TrialWaveFunction& psi,
                    ParticleSet& P,
                    Walker_t& ThisWalker,
                    bool do_properties,
                    bool do_collectables);
  void rejectedMove(ParticleSet& P, Walker_t& ThisWalker);

  /** set PRIMARY bit of all the components
   */
  inline void setPrimary(bool primary)
  {
    for (int i = 0; i < H.size(); i++)
      H[i]->getUpdateMode().set(OperatorBase::PRIMARY, primary);
  }

  /** evaluate Local Energy
   * @param P ParticleSet
   * @return the local energy
   *
   * P.R, psi.getG() and psi.getL() are used to evaluate the LocalEnergy.
   */
  FullPrecRealType evaluate(TrialWaveFunction& psi, ParticleSet& P);

  /** evaluate Local Energy deterministically.  Defaults to evaluate(P) for operators 
   * without a stochastic component. For the nonlocal PP, the quadrature grid is not rerandomized.  
   * @param P ParticleSet
   * @return Local energy. 
   */
  FullPrecRealType evaluateDeterministic(TrialWaveFunction& psi, ParticleSet& P);
  /** batched version of evaluate for LocalEnergy 
   *
   *  Encapsulation is ignored for ham_list hamiltonians method uses its status as QMCHamiltonian to break encapsulation.
   *  ParticleSet is also updated.
   *  Bugs could easily be created by accessing this scope.
   *  This should be set to static and fixed.
   */
  static std::vector<QMCHamiltonian::FullPrecRealType> mw_evaluate(
      const RefVectorWithLeader<QMCHamiltonian>& ham_list,
      const RefVectorWithLeader<TrialWaveFunction>& wf_list,
      const RefVectorWithLeader<ParticleSet>& p_list);

  /** evaluate Local energy with Toperators updated.
   * @param P ParticleSEt
   * @return Local energy
   */
  FullPrecRealType evaluateWithToperator(TrialWaveFunction& psi, ParticleSet& P);

  /** batched version of evaluate Local energy with Toperators updated.
   */
  static std::vector<QMCHamiltonian::FullPrecRealType> mw_evaluateWithToperator(
      const RefVectorWithLeader<QMCHamiltonian>& ham_list,
      const RefVectorWithLeader<TrialWaveFunction>& wf_list,
      const RefVectorWithLeader<ParticleSet>& p_list);


  /** evaluate energy and derivatives wrt to the variables
   * @param P ParticleSet
   * @param optvars current optimiable variables
   * @param dlogpsi \f$\partial \ln \Psi({\bf R})/\partial \alpha \f$
   * @param dhpsioverpsi \f$\partial(\hat{h}\Psi({\bf R})/\Psi({\bf R})) /\partial \alpha \f$
   * @param compute_deriv if true, compute dhpsioverpsi of the non-local potential component
   */
  FullPrecRealType evaluateValueAndDerivatives(TrialWaveFunction& psi,
                                               ParticleSet& P,
                                               const OptVariables& optvars,
                                               Vector<ValueType>& dlogpsi,
                                               Vector<ValueType>& dhpsioverpsi);

  static std::vector<QMCHamiltonian::FullPrecRealType> mw_evaluateValueAndDerivatives(
      const RefVectorWithLeader<QMCHamiltonian>& ham_list,
      const RefVectorWithLeader<TrialWaveFunction>& wf_list,
      const RefVectorWithLeader<ParticleSet>& p_list,
      const OptVariables& optvars,
      RecordArray<ValueType>& dlogpsi,
      RecordArray<ValueType>& dhpsioverpsi);

  /** evaluate local energy and derivatives w.r.t ionic coordinates, but deterministically.  
  * @param P target particle set (electrons)
  * @param ions source particle set (ions)
  * @param psi Trial wave function
  * @param hf_terms  Re [(dH)Psi]/Psi
  * @param pulay_terms Re [(H-E_L)dPsi]/Psi 
  * @param wf_grad  Re (dPsi/Psi)
  * @return Local Energy.
  */
  void evaluateIonDerivsFast(ParticleSet& P,
                             ParticleSet& ions,
                             TrialWaveFunction& psi_in,
                             TWFFastDerivWrapper& psi_wrapper,
                             ParticleSet::ParticlePos& dedr,
                             ParticleSet::ParticlePos& wf_grad);

  /** evaluate local energy derivatives with respect to strain using the fast derivative pathway
   * @param P target particle set (electrons)
   * @param psi_in Trial wave function
   * @param psi_wrapper fast derivative wrapper
   * @param dEdStrain fast-derivative contribution to d/dε (H Psi / Psi)
   * @param wf_strain_grad d/dε log(Psi)
   * @param update_particleset call P.update() first.  Callers evaluating from the auxiliary-Hamiltonian
   *        stage of a driver step, where H.evaluate has just used P's distance tables and structure
   *        factor, can pass false to skip a full redundant recomputation of both.
   */
  void evaluateStrainDerivsFast(ParticleSet& P,
                                TrialWaveFunction& psi_in,
                                TWFFastDerivWrapper& psi_wrapper,
                                Tensor<RealType, OHMMS_DIM>& dEdStrain,
                                Tensor<RealType, OHMMS_DIM>& wf_strain_grad,
                                bool update_particleset = true);

  /** Multi-walker version of evaluateStrainDerivsFast.
   *
   * There is no batched/offload implementation of the strain fast-derivative path yet, so this is the
   * seam where one can be added. It currently falls back to calling the single-walker host
   * implementation once per walker, so results are identical to evaluateStrainDerivsFast.
   * Every walker must have its own TWFFastDerivWrapper (TrialWaveFunction::getOrCreateTWFFastDerivWrapper).
   *
   * @param ham_list per-walker Hamiltonians
   * @param wf_list per-walker trial wave functions
   * @param p_list per-walker electron particle sets
   * @param dEdStrain_list per-walker output, see evaluateStrainDerivsFast
   * @param wf_strain_grad_list per-walker output, see evaluateStrainDerivsFast
   */
  static void mw_evaluateStrainDerivsFast(const RefVectorWithLeader<QMCHamiltonian>& ham_list,
                                          const RefVectorWithLeader<TrialWaveFunction>& wf_list,
                                          const RefVectorWithLeader<ParticleSet>& p_list,
                                          const RefVector<Tensor<RealType, OHMMS_DIM>>& dEdStrain_list,
                                          const RefVector<Tensor<RealType, OHMMS_DIM>>& wf_strain_grad_list);

  /** Evaluate the electron gradient of the local energy.
  * @param psi Trial Wave Function
  * @param P electron particle set
  * @param EGrad an Nelec x 3 real array which corresponds to d/d[r_i]_j E_L
  * @param A finite difference step size if applicable.  Default is to use finite diff with delta=1e-5.
  * @return EGrad.  Function itself returns nothing.
  */
  void evaluateElecGrad(TrialWaveFunction& psi, ParticleSet& P, ParticleSet::ParticlePos& EGrad, RealType delta = 1e-5);

  /** evaluate local energy and derivatives w.r.t ionic coordinates without randomizing the quadrature point grid.
  * @param P target particle set (electrons)
  * @param ions source particle set (ions)
  * @param psi Trial wave function
  * @param hf_terms  Re [(dH)Psi]/Psi
  * @param pulay_terms Re [(H-E_L)dPsi]/Psi 
  * @param wf_grad  Re (dPsi/Psi)
  */
  void evaluateIonDerivs(ParticleSet& P,
                         ParticleSet& ions,
                         TrialWaveFunction& psi,
                         ParticleSet::ParticlePos& hf_terms,
                         ParticleSet::ParticlePos& pulay_terms,
                         ParticleSet::ParticlePos& wf_grad);

  /** make non local moves
   * @param P particle set
   * @return the number of accepted moves
   */
  int makeNonLocalMoves(TrialWaveFunction& psi, ParticleSet& P, NonLocalTOperator& move_op);

  /** determine if L2 potential is present
   */
  bool has_L2() const { return l2_ptr != nullptr; }

  /** compute D matrix and K vector for L2 potential propagator
    * @param r single particle coordinate
    * @param D diffusion matrix (outputted)
    * @param K drift modification vector (outputted)
    */
  void computeL2DK(ParticleSet& P, int iel, TensorType& D, PosType& K)
  {
    if (l2_ptr != nullptr)
      l2_ptr->evaluateDK(P, iel, D, K);
  }

  /** compute D matrix for L2 potential propagator
    * @param r single particle coordinate
    * @param D diffusion matrix (outputted)
    */
  void computeL2D(ParticleSet& P, int iel, TensorType& D)
  {
    if (l2_ptr != nullptr)
      l2_ptr->evaluateD(P, iel, D);
  }

  static void mw_computeL2DK(const RefVectorWithLeader<QMCHamiltonian>& ham_list,
                             const RefVectorWithLeader<ParticleSet>& p_list,
                             int iel,
                             std::vector<TensorType>& diffusion_tensors,
                             std::vector<PosType>& drift_corrections);

  static void mw_computeL2D(const RefVectorWithLeader<QMCHamiltonian>& ham_list,
                            const RefVectorWithLeader<ParticleSet>& p_list,
                            int iel,
                            std::vector<TensorType>& diffusion_tensors);

  static std::vector<int> mw_makeNonLocalMoves(const RefVectorWithLeader<QMCHamiltonian>& ham_list,
                                               const RefVectorWithLeader<TrialWaveFunction>& wf_list,
                                               const RefVectorWithLeader<ParticleSet>& p_list,
                                               NonLocalTOperator& move_op);
  /** evaluate energy 
   * @param P quantum particleset
   * @param free_nlpp if true, non-local PP is a variable
   * @return KE + NonLocal potential
   */
  FullPrecRealType evaluateVariableEnergy(TrialWaveFunction& psi, ParticleSet& P, bool free_nlpp);

  /** return an average value of the LocalEnergy
   *
   * Introduced to get a collective value
   */
  FullPrecRealType getEnsembleAverage();

  const std::string& getName() const { return myName; }

  bool get(std::ostream& os) const;

  void setRandomGenerator(RandomBase<FullPrecRealType>* rng);

  /// accumulate local energy and update Observables and PropertyList
  static void updateComponent(OperatorBase& op, QMCHamiltonian& ham, ParticleSet& pset);
  /// extract kinetic and potential energies.
  static void updateKinetic(QMCHamiltonian& ham, ParticleSet& pset);

  /// initialize a shared resource and hand it to a collection
  void createResource(ResourceCollection& collection) const;
  /** acquire external resource
   * Note: use RAII ResourceCollectionLock whenever possible
   */
  static void acquireResource(ResourceCollection& collection, const RefVectorWithLeader<QMCHamiltonian>& ham_list);
  /** release external resource
   * Note: use RAII ResourceCollectionLock whenever possible
   */
  static void releaseResource(ResourceCollection& collection, const RefVectorWithLeader<QMCHamiltonian>& ham_list);

  /** return a clone */
  std::unique_ptr<QMCHamiltonian> makeClone(ParticleSet& qp, TrialWaveFunction& psi) const;

private:
  static constexpr std::array<std::string_view, 8> available_quantities_{"weight", "LocalEnergy", "LocalPotential",
                                                                         "Vq",     "Vc",          "Vqq",
                                                                         "Vqc",    "Vcc"};

  ///starting index
  int myIndex;
  ///starting index
  int numCollectables;
  ///Current Local Energy
  FullPrecRealType LocalEnergy;
  ///Current Kinetic Energy
  FullPrecRealType KineticEnergy;
  ///Current Local Energy for the proposed move
  FullPrecRealType NewLocalEnergy;
  ///getName is in the way
  const std::string myName;
  ///vector of Hamiltonian components
  std::vector<std::unique_ptr<OperatorBase>> H;
  ///true if H contains NLPP
  bool hasPhysicalNLPP_;
  ///pointer to L2Potential
  L2Potential* l2_ptr;
  ///vector of Hamiltonians
  std::vector<std::unique_ptr<OperatorBase>> auxH;
  /// Total timer for H evaluation
  NewTimer& ham_timer_;
  /// Total timer for H evaluation
  NewTimer& eval_vals_derivs_timer_;
  /// Total timer for H ion deriv evaluation;
  NewTimer& eval_ion_derivs_fast_timer_;
  /// timers for the fast strain-derivative (ACStress) path
  NewTimer& strain_total_timer_;
  NewTimer& strain_setup_timer_;
  NewTimer& strain_jastrow_timer_;
  NewTimer& strain_orbital_timer_;
  NewTimer& strain_opB_timer_;
  NewTimer& strain_direct_timer_;
  /// timers for H components
  std::vector<std::reference_wrapper<NewTimer>> my_timers_;
  ///types of component operators
  std::map<std::string, std::string> operator_types;
  ///data
  PropertySetType Observables;
  /** reset Observables and counters
   * @param start starting index within PropertyList
   * @param ncollects number of collectables
   */
  void resetObservables(int start, int ncollects);

  void reportToListeners();
  // helper function for extracting a list of Hamiltonian components from a list of QMCHamiltonian::H.
  static RefVectorWithLeader<OperatorBase> extract_HC_list(const RefVectorWithLeader<QMCHamiltonian>& ham_list, int id);

#if !defined(REMOVE_TRACEMANAGER)
  ///traces variables
  TraceRequest request;
  bool streaming_position;
  Array<TraceInt, 1>* id_sample;
  Array<TraceInt, 1>* pid_sample;
  Array<TraceInt, 1>* step_sample;
  Array<TraceInt, 1>* gen_sample;
  Array<TraceInt, 1>* age_sample;
  Array<TraceInt, 1>* mult_sample;
  Array<TraceReal, 1>* weight_sample;
  Array<TraceReal, 2>* position_sample;
#endif

  /// multiwalker shared resource
  struct QMCHamiltonianMultiWalkerResource;
  ResourceHandle<QMCHamiltonianMultiWalkerResource> mw_res_handle_;
};
} // namespace qmcplusplus
#endif
