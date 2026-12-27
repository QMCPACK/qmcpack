.. _chap:features:

Features of QMCPACK
===================

Note that besides direct use, most features are also available via Nexus, an advanced workflow tool to automate all aspects of QMC
calculation from initial DFT calculations through to final analysis. Use of Nexus is highly recommended for research calculations
due to the greater ease of use and increased reproducibility.

Real-space Monte Carlo
----------------------

The following list contains the main production-level features of QMCPACK for real-space Monte Carlo. If you do not see a specific
feature that you are interested in, check the remainder of this manual or ask if that specific feature can be made available.

-  Variational Monte Carlo (VMC).

-  Diffusion Monte Carlo (DMC).

-  Reptation Monte Carlo.

-  Single and multideterminant Slater Jastrow wavefunctions.

-  Wavefunction updates using optimized multideterminant algorithm of
   Clark et al.

-  Backflow wavefunctions.

-  One, two, and three-body Jastrow factors.

-  Excited state calculations via flexible occupancy assignment of
   Slater determinants.

-  All electron and nonlocal pseudopotential calculations.

-  Casula T-moves for variational evaluation of nonlocal
   pseudopotentials (non-size-consistent and size-consistent variants).

-  Spin-orbit coupling from relativistic pseudopotentials following the 
   approach of Melton, Bennett, and Mitas.

-  Support for twist boundary conditions and calculations on metals.

-  Wavefunction optimization using the “linear method” of Umrigar and
   coworkers, with an arbitrary mix of variance and energy in the objective
   function.


-  Gaussian, Slater, plane-wave, and real-space spline basis sets for
   orbitals.

-  Interface and conversion utilities for plane-wave wavefunctions from
   Quantum ESPRESSO (Plane-Wave Self-Consistent Field package [PWSCF]).

-  Interface and conversion utilities for Gaussian-basis wavefunctions
   from GAMESS, PySCF, and QP2. Many more are supported via the molden format and molden2qmc.

-  Easy extension and interfacing to other electronic structure codes
   via standardized XML and HDF5 inputs.

-  MPI parallelism, with scaling to millions of cores.

-  Fully threaded on CPUs using OpenMP.

-  Highly efficient vectorized CPU code tailored for modern architectures. :cite:`IPCC_SC17`

-  OpenMP-offload-based performance portable GPU implementation. Fully supports NVIDIA, AMD, and Intel GPUs.
   GPU and CPU execution can be mixed and matched.

-  Analysis tools for minimal environments (Perl only) through to
   Python-based environments with graphs produced via matplotlib (included with Nexus).
