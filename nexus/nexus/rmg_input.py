from __future__ import annotations

from copy import deepcopy

import numpy as np

from . import numpy_extensions as npe
from .developer import DevBase, FileFormatError, NexusError, obj
from .physical_system import PhysicalSystem
from .pseudoset import PseudoSet, pp_elem_label
from .simulation import SimulationInput
from .structure import Structure, generate_structure
from .unit_converter import convert


from pathlib import Path

type ValT = bool | int | float | str | obj | dict | list | tuple | np.ndarray


class RmgInputSettings(DevBase):
    enforce_min_value = True
    enforce_max_value = True
    enforce_allowed   = True
    check_on_write    = True
#end class RmgInputSettings


# Raw input specification synchronized with RMG's
# docs/Input-File-Options.md.  The following free-form string keys use
# structured Nexus readers/writers and are marked as formatted here:
#     pseudopotential
#       Key type : string -> formatted
#     Hubbard_U
#       Key type : string -> formatted
#     kpoints
#       Key type : string -> formatted
#     kpoints_bandstructure
#       Key type : string -> formatted

raw_input_spec = '''
Control options

    Key name:     AFM
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  If true, anti-feromagnetic will be forced by symmetry operation if
                  possible.

    Key name:     BerryPhase
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  turn on/off Berry Phase calcualtion

    Key name:     BerryPhaseCycle
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    1
    Max value:    10
    Default:      1
    Description:  Berry Phase loop without updating rho and potentials

    Key name:     BerryPhaseDirection
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    0
    Max value:    2
    Default:      2
    Description:  Berry Phase direction: it will be efield direction when efield is
                  non zero

    Key name:     STM_bias
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "-1.0 1.0"
    Allowed:
    Description:  Bias (in unit of Volt) for STM calculation

    Key name:     STM_height
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "2.0 4.0"
    Allowed:
    Description:  Height range for STM calculation

    Key name:     a_length
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    unlimited
    Default:      0.000000e+00
    Description:  First lattice constant.

    Key name:     adaptive_cmix
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    10.000000
    Default:      0.000000e+00
    Description:  Manual setting for the adaptive interpolation parameter.

    Key name:     afd_cfac
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    10.000000
    Default:      0.000000e+00
    Description:  Manual setting for the adaptive finite differencing parameter.

    Key name:     b_length
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    unlimited
    Default:      0.000000e+00
    Description:  Second lattice constant.

    Key name:     c_length
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    unlimited
    Default:      0.000000e+00
    Description:  Third lattice constant.

    Key name:     calculation_mode
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "Quench Electrons"
    Allowed:      "NSCF" "Constant Temperature And Energy" "Constant Volume And
                  Energy" "Dimer Relax" "TDDFT" "Relax Structure" "Constant Pressure
                  And Energy" "Quench Electrons" "Plot" "Psi Plot" "Band Structure
                  Only" "STM" "NEB Relax" "Exx Only"
    Description:  Type of calculation to perform.

    Key name:     cell_relax
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  flag to control unit cell relaxation

    Key name:     coalesce_factor
    Required:     no
    Key type:     integer
    Expert:       Yes
    Experimental: No
    Min value:    1
    Max value:    16
    Default:      4
    Description:  Grid coalescing factor.

    Key name:     coalesce_states
    Required:     no
    Key type:     boolean
    Expert:       Yes
    Experimental: No
    Default:      "false"
    Description:  Flag indicating whether or not to coalesce states.

    Key name:     compressed_infile
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "true"
    Description:  Flag indicating whether or not parallel restart wavefunction file
                  uses compressed format.

    Key name:     compressed_outfile
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "true"
    Description:  Flag indicating whether or not parallel output wavefunction file
                  uses compressed format.

    Key name:     davidson_1stage_ortho
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "true"
    Description:  Flag that improves davidson convergence for hard cases. Defaults
                  to true but can be disabled for well behaved systems enabling
                  higher performance.

    Key name:     davidson_2stage_ortho
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: Yes
    Default:      "false"
    Description:  Flag to futher improve davidson convergence for hard cases.
                  Experimental.

    Key name:     description
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      ""
    Allowed:
    Description:  Description of the run.

    Key name:     drho_precond_type
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "Resta"
    Allowed:      "Kerker" "Resta"
    Description:  Density mixing preconditioner method. Resta or Kerker are
                  supported.

    Key name:     energy_convergence_criterion
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    1.000000e-20
    Max value:    1.000000e-07
    Default:      1.000000e-10
    Description:  The RMS value of the estimated change in the total energy per step
                  where we assume self consistency has been achieved.

    Key name:     energy_output_units
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "Hartrees"
    Allowed:      "Rydbergs" "Hartrees"
    Description:  Units to be used when writing energy values to the output file.
                  Hartrees or Rydbergs are available.

    Key name:     epsg_guard
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    1.000000e-05
    Default:      1.000000e-07
    Description:  GGA guard value for low density regions.

    Key name:     exx_integrals_filepath
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "afqmc_rmg"
    Allowed:
    Description:  File/path for exact exchange integrals.

    Key name:     exx_mode
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "Local fft"
    Allowed:      "Local fft" "Distributed fft"
    Description:  FFT mode for exact exchange computations.

    Key name:     exxdiv_treatment
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "gygi-baldereschi"
    Allowed:      "none" "gygi-baldereschi"
    Description:  Exact exchange method for handling exx divergence at G=0.

    Key name:     freeze_ldaU_steps
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    1
    Max value:    2147483647
    Default:      500
    Description:  freeze the ldaU occupations ns_occ after this step.

    Key name:     gpu_managed_memory
    Required:     no
    Key type:     boolean
    Expert:       Yes
    Experimental: No
    Default:      "false"
    Description:  Some AMD and Nvidia GPUs support managed gou memory which is
                  useful when GPU memory limits are exceeded.

    Key name:     input_tddft_file
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "Waves/wave_tddft.out"
    Allowed:
    Description:  Input file/path to read wavefunctions and other binary data from
                  on a restart.

    Key name:     input_wave_function_file
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "Waves/wave.out"
    Allowed:
    Description:  Input file/path to read wavefunctions and other binary data from
                  on a restart.

    Key name:     interpolation_type
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "FFT"
    Allowed:      "FFT" "prolong" "Cubic Polynomial"
    Description:  Interpolation method for transferring data between the potential
                  grid and the wavefunction grid. Mostly for diagnostic purposes.

    Key name:     lambda_max
    Required:     no
    Key type:     double
    Expert:       Yes
    Experimental: No
    Min value:    1.000000
    Max value:    100.000000
    Default:      3.000000
    Description:  Chebyshev smoothing parameter. Don't change unless you know what
                  you're doing.

    Key name:     lambda_min
    Required:     no
    Key type:     double
    Expert:       Yes
    Experimental: No
    Min value:    0.000000e+00
    Max value:    2.000000
    Default:      0.300000
    Description:  Chebyshev smoothing parameter. Don't change unless you know what
                  you're doing.

    Key name:     max_exx_steps
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    1
    Max value:    2147483647
    Default:      100
    Description:  Maximum number of self consistent steps to perform with hybrid
                  functionals.

    Key name:     max_scf_steps
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    0
    Max value:    2147483647
    Default:      100
    Description:  Maximum number of self consistent steps to perform. Inner loop for
                  hybrid functionals.

    Key name:     noncollinear
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  If set true, noncollinear calculation.

    Key name:     nvme_orbitals
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  Flag indicating whether or not orbitals should be mapped to disk.

    Key name:     nvme_orbitals_filepath
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "Orbitals/"
    Allowed:
    Description:  File/path for runtime disk storage of orbitals.

    Key name:     nvme_weights
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  Flag indicating whether or not projector weights should be mapped
                  to disk.

    Key name:     nvme_weights_filepath
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "Weights/"
    Allowed:
    Description:  File/path for disk storage of projector weights.

    Key name:     nvme_work
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  Flag indicating whether or not work arrays should be mapped to
                  disk.

    Key name:     nvme_work_filepath
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "Work/"
    Allowed:
    Description:  File/path for disk storage of workspace.

    Key name:     omp_threads_per_node
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    0
    Max value:    64
    Default:      0
    Description:  Number of Open MP threads each MPI process will use. A value of 0
                  selects automatic setting.

    Key name:     output_tddft_file
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "Waves/wave_tddft.out"
    Allowed:
    Description:  Output file/path to store wavefunctions and other binary data.

    Key name:     output_wave_function_file
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "Waves/wave.out"
    Allowed:
    Description:  Output file/path to store wavefunctions and other binary data.

    Key name:     pseudo_dir
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "."
    Allowed:
    Description:  Directory where pseudopotentials are stored.

    Key name:     qfunction_filepath
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "Qfunctions/"
    Allowed:
    Description:  File/path for runtime disk storage of qfunctions.

    Key name:     qmc_nband
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    0
    Max value:    2147483647
    Default:      0
    Description:  The number of band used in rmg-qmcpack interface.

    Key name:     read_serial_restart
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  Directs RMG to read from serial restart files. Normally used when
                  changing the sprocessor topology used during a restart run

    Key name:     rms_convergence_criterion
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    1.000000e-03
    Default:      1.000000e-07
    Description:  The RMS value of the change in the total potential from step to
                  step where we assume self consistency has been achieved.

    Key name:     semilocal_projectors
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    6
    Max value:    40
    Default:      10
    Description:  Controls the number of semilocal projectors.

    Key name:     spinorbit
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  If set true, spinorbit coupling calculation.

    Key name:     start_mode
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "LCAO Start"
    Allowed:      "Modified LCAO Start" "Restart TDDFT" "Start TDDFT" "FIREBALL
                  Start" "Gaussian Start" "LCAO Start" "Restart From File" "Random
                  Start"
    Description:  Type of run.

    Key name:     stress
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  flag to control stress cacluation

    Key name:     stress_convergence_criterion
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    50.000000
    Default:      0.500000
    Description:  The stress criteria

    Key name:     system_charge
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    -unlimited
    Max value:    unlimited
    Default:      0.000000e+00
    Description:  Number of excess holes in the system (useful for doped systems).
                  Example: 2 means system is missing two electrons

    Key name:     time_reversal
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "true"
    Description:  if false, no k -> -k symmetry

    Key name:     use_energy_correction
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: Yes
    Default:      "false"
    Description:  Experimental energy correction term

    Key name:     vdw_corr
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "None"
    Allowed:      "DFT-D3" "Grimme-D2" "DFT-D2" "None"
    Description:  Type of vdw correction

    Key name:     vdwdf_grid_type
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "Fine"
    Allowed:      "Fine" "Coarse"
    Description:  Type of grid to use when computing vdw-df correlation.

    Key name:     vdwdf_kernel_filepath
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "vdW_kernel_table"
    Allowed:
    Description:  File/path for vdW_kernel_table data.

    Key name:     verbose
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  Flag for writing out extra information

    Key name:     wannier90
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  set up informations for wannier90 interface

    Key name:     wannier90_scdm_mu
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    -unlimited
    Max value:    unlimited
    Default:      0.000000e+00
    Description:  when wannier90 is used to build wannier functions, the energy
                  window parameter

    Key name:     write_data_period
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    -5
    Max value:    50000
    Default:      -1
    Description:  How often to write checkpoint files during the initial quench in
                  units of SCF steps. During structural relaxations of molecular
                  dynamics checkpoints are written each ionic step.

    Key name:     write_qmcpack_restart
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  If true then a QMCPACK restart file is written as well as a serial
                  restart file.

    Key name:     write_qmcpack_restart_localized
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  If true then a QMCPACK restart file for localized orbitals

    Key name:     write_serial_restart
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  RMG normally writes parallel restart files. These require that
                  restarts have the same processor topology. If write_serial_restart
                  = "true" then RMG will also write a serial restart file that can
                  be used with a different processor topology

Cell parameter options

    Key name:     atomic_coordinate_type
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "Absolute"
    Allowed:      "Absolute" "Cell Relative"
    Description:  Flag indicated whether or not atomic coordinates are absolute or
                  cell relative.

    Key name:     bravais_lattice_type
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "None"
    Allowed:      "Orthorhombic Primitive" "Monoclinic Primitive" "Tetragonal
                  Primitive" "Hexagonal Primitive" "Cubic Body Centered" "Triclinic
                  Primitive" "Cubic Face Centered" "Cubic Primitive" "None"
    Description:  Bravais Lattice Type.

    Key name:     cell_movable
    Required:     no
    Key type:     integer array
    Expert:       No
    Experimental: No
    Default:      "0 0 0 0 0 0 0 0 0 "
    Description:  9 numbers to control cell relaxation

    Key name:     crds_units
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "Bohr"
    Allowed:      "Angstrom" "Bohr"
    Description:  Units for the atomic coordinates.

    Key name:     frac_symmetry
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "true"
    Description:  For supercell calculation, one can disable the fractional
                  translation symmetry

    Key name:     grid_spacing
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    unlimited
    Default:      0.350000
    Description:  Approximate grid spacing (bohr).

    Key name:     kpoint_distribution
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    -2147483647
    Max value:    2147483647
    Default:      -1
    Description:  This option affects kpoint parallelization. If there are M MPI
                  procs then N = M/kpoint_distribution procs are assigned to each
                  kpoint. M must be evenly divisible by kpoint_distribution.

    Key name:     kpoint_is_shift
    Required:     no
    Key type:     integer array
    Expert:       No
    Experimental: No
    Default:      "0 0 0 "
    Description:  Three-D layout of the kpoint shift.

    Key name:     kpoint_mesh
    Required:     no
    Key type:     integer array
    Expert:       No
    Experimental: No
    Default:      "1 1 1 "
    Description:  Three-D layout of the kpoint mesh.

    Key name:     kpoint_units
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "Reciprocal lattice"
    Allowed:      "2pi/alat" "Reciprocal lattice"
    Description:  kpoint units for reading kpoint

    Key name:     lattice_units
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "Bohr"
    Allowed:      "Alat" "Angstrom" "Bohr"
    Description:  Units for the lattice vectors

    Key name:     lattice_vector
    Required:     no
    Key type:     double array
    Expert:       No
    Experimental: No
    Default:      "0 0 0 0 0 0 0 0 0 "
    Description:  The simulation cell may be specified using either lattice vectors,
                  a0, a1, a2 or by lattice constants and a bravais lattice type. If
                  lattice vectors are used they should be entered as a 3x3 matrix.

    Key name:     ldos_end_grid
    Required:     no
    Key type:     integer array
    Expert:       No
    Experimental: No
    Default:      "-1 -1 -1 "
    Description:  a ending grid point for ldos caclualtion

    Key name:     ldos_start_grid
    Required:     no
    Key type:     integer array
    Expert:       No
    Experimental: No
    Default:      "-1 -1 -1 "
    Description:  a grid point for starting ldos caclualtion

    Key name:     potential_grid_refinement
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    1
    Max value:    4
    Default:      2
    Description:  Ratio of the potential grid density to the wavefunction grid
                  density. For example if the wavefunction grid is (72,72,72) and
                  potential_grid_refinement = "2" then the potential grid would be
                  (144,144,144). The default value is 2 but it may sometimes be
                  beneficial to adjust this. (For USPP the minimum value is also 2
                  and it cannot be set lower. NCPP can be set to 1).

    Key name:     processor_grid
    Required:     no
    Key type:     integer array
    Expert:       No
    Experimental: No
    Default:      "1 1 1 "
    Description:  Three-D (x,y,z) layout of the MPI processes.

    Key name:     sts_end_grid
    Required:     no
    Key type:     integer array
    Expert:       No
    Experimental: No
    Default:      "-1 -1 -1 "
    Description:  a ending grid point for sts caclualtion

    Key name:     sts_start_grid
    Required:     no
    Key type:     integer array
    Expert:       No
    Experimental: No
    Default:      "-1 -1 -1 "
    Description:  a grid point for starting sts caclualtion

    Key name:     use_symmetry
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    0
    Max value:    2
    Default:      2
    Description:  0: never use symmetry, 1: always use symmetry,

    Key name:     wavefunction_grid
    Required:     no
    Key type:     integer array
    Expert:       No
    Experimental: No
    Default:      "1 1 1 "
    Description:  Three-D (x,y,z) dimensions of the grid the wavefunctions are
                  defined on.

Pseudopotential related options

    Key name:     all_electron_parm
    Required:     no
    Key type:     integer
    Expert:       Yes
    Experimental: Yes
    Min value:    1
    Max value:    12
    Default:      4
    Description:  Gygi all electron parameter.

    Key name:     atomic_orbital_type
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "delocalized"
    Allowed:      "delocalized" "localized"
    Description:  Atomic Orbital Type. Choices are localized and delocalized.

    Key name:     energy_cutoff_parameter
    Required:     no
    Key type:     double
    Expert:       Yes
    Experimental: No
    Min value:    0.600000
    Max value:    1.000000
    Default:      0.800000
    Description:

    Key name:     filter_factor
    Required:     no
    Key type:     double
    Expert:       Yes
    Experimental: No
    Min value:    0.060000
    Max value:    1.000000
    Default:      1.000000
    Description:  Filtering factor.

    Key name:     internal_pseudo_type
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "sg15"
    Allowed:      "all_electron" "nc_standard" "nc_accuracy" "sg15" "ultrasoft"
    Description:  Internal pseudopotential type. Choices are sg15, ultrasoft,
                  nc_accuracy or all_electron

    Key name:     localize_localpp
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "true"
    Description:  The local potential associated with a particular ion also decays
                  rapidly in real-space with increasing r. As with beta projectors
                  truncating the real-space representation for large cells can lead
                  to significant computational savings with a small loss of accuracy
                  but it should be set to false for small cells.

    Key name:     localize_projectors
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "true"
    Description:  The Beta function projectors for a particular ion decay rapidly in
                  real-space with increasing r. For large cells truncating the
                  real-space representation of the projector can lead to significant
                  computational savings with a small loss of accuracy. For smaller
                  cells the computational cost is the same for localized or
                  delocalized projectors so it is better to set localize_projectors
                  to false.

    Key name:     max_nlradius
    Required:     no
    Key type:     double
    Expert:       Yes
    Experimental: No
    Min value:    2.000000
    Max value:    10000.000000
    Default:      10000.000000
    Description:  maximum radius for non-local projectors

    Key name:     max_qradius
    Required:     no
    Key type:     double
    Expert:       Yes
    Experimental: No
    Min value:    2.000000
    Max value:    10000.000000
    Default:      10000.000000
    Description:  maximum radius for qfunc in ultra-pseudopotential

    Key name:     min_nlradius
    Required:     no
    Key type:     double
    Expert:       Yes
    Experimental: No
    Min value:    1.000000
    Max value:    10000.000000
    Default:      2.000000
    Description:  minimum radius for non-local projectors

    Key name:     min_qradius
    Required:     no
    Key type:     double
    Expert:       Yes
    Experimental: No
    Min value:    1.000000
    Max value:    10000.000000
    Default:      2.000000
    Description:  minimum radius for qfunc in ultra-pseudopotential

    Key name:     projector_expansion_factor
    Required:     no
    Key type:     double
    Expert:       Yes
    Experimental: No
    Min value:    0.500000
    Max value:    3.000000
    Default:      1.000000
    Description:  When using localized projectors the radius can be adjusted with
                  this parameter.

    Key name:     pseudopotential
    Required:     no
    Key type:     formatted
    Expert:       No
    Experimental: No
    Default:      ""
    Allowed:
    Description:  External pseudopotentials may be specfied with this input key. The
                  format uses the atomic symbol followed by the pseudopotential file
                  name. pseudopotential = "Ni Ni.UPF O O.UPF"

    Key name:     use_bessel_projectors
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: Yes
    Default:      "false"
    Description:  When a semi-local pseudopotential is being used projectors will be
                  generated using Bloechl's procedure with Bessel functions as the
                  basis set if this is true.

Kohn Sham solver options

    Key name:     davidson_max_steps
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    5
    Max value:    20
    Default:      8
    Description:  Maximum number of iterations for davidson diagonalization.

    Key name:     davidson_multiplier
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    0
    Max value:    6
    Default:      0
    Description:  The davidson solver expands the eigenspace with the maximum
                  expansion factor being set by the value of davidson_multiplier.
                  Larger values often lead to faster convergence but because the
                  computational cost of the davidson diagonalization step scales as
                  the cube of the number of eigenvectors the optimal value based on
                  the fastest time to solution depends on the number of orbitals. If
                  not specified explicitly or set to 0 RMG uses the following
                  algorithm to set the value.

                  Number of orbitals <= 600 davidson_multiplier= "4"
                  600 < Number of orbitals <= 900 davidson_multiplier = "3"
                  Number of orbitals > 900 davidson_multiplier = "2"

                  For very large problems the N^3 scaling makes even a factor of 2
                  prohibitively costly and the multigrid solver is a better choice.

    Key name:     davidson_premg
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    0
    Max value:    8
    Default:      0
    Description:  If the davidson solver is selected this parameter controls the
                  number of multigrid steps to use before enabling davidson.

    Key name:     kohn_sham_coarse_time_step
    Required:     no
    Key type:     double
    Expert:       Yes
    Experimental: No
    Min value:    0.000000e+00
    Max value:    1.200000
    Default:      1.000000
    Description:  Time step to use in the kohn-sham multigrid solver on the coarse
                  levels.

    Key name:     kohn_sham_fd_order
    Required:     no
    Key type:     integer
    Expert:       Yes
    Experimental: No
    Min value:    6
    Max value:    12
    Default:      8
    Description:  RMG uses finite differencing to represent the kinetic energy
                  operator and the accuracy of the representation is controllable by
                  the kohn_sham_fd_order parameter. The default is 8 and is fine for
                  most purposes but higher accuracy is obtainable with 10th or 12th
                  order at the cost of some additional computational expense.

    Key name:     kohn_sham_mg_levels
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    -1
    Max value:    6
    Default:      -1
    Description:  Number of multigrid levels to use in the kohn-sham multigrid
                  preconditioner.

    Key name:     kohn_sham_mg_timestep
    Required:     no
    Key type:     double
    Expert:       Yes
    Experimental: No
    Min value:    0.000000e+00
    Max value:    2.000000
    Default:      1.000000
    Description:  timestep for multigrid correction.

    Key name:     kohn_sham_mucycles
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    1
    Max value:    6
    Default:      3
    Description:  Number of mu (also known as W) cycles to use in the kohn-sham
                  multigrid preconditioner.

    Key name:     kohn_sham_post_smoothing
    Required:     no
    Key type:     integer
    Expert:       Yes
    Experimental: No
    Min value:    0
    Max value:    5
    Default:      1
    Description:  Number of global grid post-smoothing steps to perform after a
                  multigrid preconditioner iteration.

    Key name:     kohn_sham_pre_smoothing
    Required:     no
    Key type:     integer
    Expert:       Yes
    Experimental: No
    Min value:    1
    Max value:    5
    Default:      2
    Description:  Number of global grid pre-smoothing steps to perform before a
                  multigrid preconditioner iteration.

    Key name:     kohn_sham_solver
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "davidson"
    Allowed:      "davidson" "multigrid"
    Description:  RMG supports a pure multigrid Kohn-Sham solver as well as a
                  multigrid preconditioned davidson solver. The davidson solver is
                  usually better for smaller problems with the pure multigrid solver
                  often being a better choice for very large problems.

    Key name:     kohn_sham_time_step
    Required:     no
    Key type:     double
    Expert:       Yes
    Experimental: No
    Min value:    0.000000e+00
    Max value:    2.000000
    Default:      0.660000
    Description:  Smoothing timestep to use on the fine grid in the the kohn-sham
                  multigrid preconditioner.

    Key name:     prolong_order
    Required:     no
    Key type:     integer
    Expert:       Yes
    Experimental: No
    Min value:    0
    Max value:    12
    Default:      10
    Description:  Debug option that controls interpolation order used to form the
                  charge density and to compute the kinetic component of stress. If
                  a value of 0 is selected then an FFT will be used.

    Key name:     unoccupied_tol_factor
    Required:     no
    Key type:     double
    Expert:       Yes
    Experimental: No
    Min value:    1.000000
    Max value:    100000.000000
    Default:      1000.000000
    Description:  When using the Davidson Kohn-Sham solver unoccupied states are
                  converged to a less stringent tolerance than occupied orbitals
                  with the ratio set by this parameter.

    Key name:     use_block_diag
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: Yes
    Default:      "false"
    Description:  Flag indicating whether or not to use block diagonalization.

    Key name:     use_rmm_diis
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "true"
    Description:  Flag indicating whether or not to use the RMM-DIIS algorithm in
                  the mulgrid solver.

Exchange correlation options

    Key name:     exchange_correlation_type
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "AUTO_XC"
    Allowed:      "hartree-fock" "VDW-DF" "vdw-df" "gaupbe" "HSE" "PBE0" "mgga tb09"
                  "TB09" "VDW-DF-CX" "optbk88" "AUTO_XC" "BLYP" "hse" "tb09" "GGA
                  BLYP" "GGA XB CP" "ev93" "GGA XP CP" "Q2D" "pbe0" "PW91" "pbe"
                  "bp" "vdw-df-c09" "optb86b" "pbesol" "pw91" "b86bpbe" "BP" "blyp"
                  "PBE" "pz" "PZ" "LDA" "hcth" "revpbe" "m06l" "REVPBE" "vdw-df-cx"
                  "pw86pbe" "B3LYP" "PW86PBE" "PBESOL" "sla+pw+pbe+vdw1" "sogga"
                  "q2d" "MGGA TB09" "GGA PBE" "wc" "tpss" "HCTH" "b3lyp" "olyp"
    Description:  Most pseudopotentials specify the exchange correlation type they
                  were generated with and the default value of AUTO_XC means that
                  the type specified in the pseudopotial is what RMG will use. That
                  can be overridden by specifying a value here.

    Key name:     exx_convergence_criterion
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    1.000000e-12
    Max value:    1.000000e-06
    Default:      1.000000e-09
    Description:  Convergence criterion for the EXX delta from step to step where we
                  assume EXX consistency has been achieved.

    Key name:     exx_fraction
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    -1.000000
    Max value:    1.000000
    Default:      -1.000000
    Description:  when hybrid functional is used, the fraction of Exx

    Key name:     vexx_fft_threshold
    Required:     no
    Key type:     double
    Expert:       Yes
    Experimental: No
    Min value:    1.000000e-14
    Max value:    0.100000
    Default:      1.000000e-14
    Description:  The value for the EXX delta where we switch from single to double
                  precision ffts. Single precision ffts are generally accurate
                  enough.

    Key name:     x_gamma_extrapolation
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "true"
    Description:  if set true, use exx extrapolation to gamma

Orbital occupation options

    Key name:     MP_order
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    0
    Max value:    5
    Default:      2
    Description:  Order of Methefessel Paxton occupation.

    Key name:     dos_broading
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    1.000000
    Default:      0.100000
    Description:  For DOS with Gaussian broading method

    Key name:     dos_method
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "tetrahedra"
    Allowed:      "Gaussian" "tetrahedra"
    Description:  tetrahedra or gauss smearing method for DOS calculation

    Key name:     occupation_electron_temperature_eV
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    2.000000
    Default:      0.040000
    Description:  Target electron temperature when not using fixed occupations.

    Key name:     occupation_number_mixing
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    1.000000
    Default:      1.000000
    Description:  Mixing parameter for orbital occupations when not using fixed
                  occupations.

    Key name:     occupations_type
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "Fermi Dirac"
    Allowed:      "Tetrahedron" "MethfesselPaxton" "Cold Smearing" "Error Function"
                  "Gaussian" "Fermi Dirac" "Fixed"
    Description:  RMG supports several different ways of specifying orbital
                  occupations. For a spin polarized system one may specify the
                  occupations for up and down separately. In the case of a non-zero
                  electronic temperature these will be adjusted as the calculation
                  proceeds based on this setting.

    Key name:     states_count_and_occupation
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      ""
    Allowed:
    Description:  Occupation string for states. Format for a system with 240
                  electrons and 20 unoccupied states would be. "120 2.0 20 0.0"

    Key name:     states_count_and_occupation_spin_down
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      ""
    Allowed:
    Description:  Occupation string for spin down states. Format is the same as for
                  states_count_and_occupation. Total number of states must match
                  spin up occupation string.

    Key name:     states_count_and_occupation_spin_up
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      ""
    Allowed:
    Description:  Occupation string for spin up states. Format is the same as for
                  states_count_and_occupation. Total number of states must match
                  spin down occupation string.

    Key name:     tetra_method
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "Bloechl"
    Allowed:      "Optimized" "Linear" "Bloechl"
    Description:  tetrahedron method to use

    Key name:     unoccupied_states_per_kpoint
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    -2147483647
    Max value:    2147483647
    Default:      -1
    Description:  The number of unoccupied orbitals. A value that is 15-20% of the
                  number of occupied orbitals generally works well.

Charge density mixing options

    Key name:     charge_broyden_order
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    1
    Max value:    12
    Default:      10
    Description:  Number of previous steps to use when Broyden mixing is used to
                  update the charge density.

    Key name:     charge_density_mixing
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    1.000000
    Default:      0.500000
    Description:  Proportion of the current charge density to replace with the new
                  density after each scf step when linear mixing is used.

    Key name:     charge_mixing_type
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "Auto"
    Allowed:      "Broyden" "Auto" "Pulay" "Linear"
    Description:  RMG supports Broyden, Pulay and Linear mixing When the davidson
                  Kohn-Sham solver is selected Broyden or Pulay are preferred. For
                  the multigrid solver Broyden is usually the best choice.

    Key name:     charge_pulay_Gspace
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "true"
    Description:  if set true, charge density mixing the residual in G space

    Key name:     charge_pulay_order
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    1
    Max value:    10
    Default:      5
    Description:  Number of previous steps to use when Pulay mixing is used to
                  update the charge density.

    Key name:     charge_pulay_refresh
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    1
    Max value:    2147483647
    Default:      100
    Description:  charge Pulay mixing reset steps.

    Key name:     drho_precond
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "true"
    Description:  if set true, charge density residual is preconded with
                  q^2/(q^2+q0^2)

    Key name:     drho_precond_q0
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    10.000000
    Default:      0.250000
    Description:  Kerker type preconditioning the charge density residual by
                  q^2/(q^2+q0^2) See Kresse and Furthmueller, Computational
                  Materials Science 6 (1996) 15-50

    Key name:     ldau_mixing
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    1.000000
    Default:      1.000000
    Description:  Proportion of the current ldau occupation to replace with the new
                  ones after each scf step when linear mixing is used.

    Key name:     ldau_mixing_type
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "Linear"
    Allowed:      "Broyden" "Auto" "Pulay" "Linear"
    Description:  RMG supports Pulay and Linear mixing for DFT+U occupation mixing

    Key name:     ldau_pulay_order
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    1
    Max value:    10
    Default:      5
    Description:  Number of previous steps to use when Pulay mixing is used to
                  update the ldau occupation .

    Key name:     ldau_pulay_refresh
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    1
    Max value:    2147483647
    Default:      100
    Description:  ldau pulay mixing reset steps

    Key name:     ldau_pulay_scale
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    1.000000
    Default:      1.000000
    Description:

    Key name:     potential_acceleration_constant_step
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    4.000000
    Default:      1.000000
    Description:  When set to a non-zero value this parameter causes RMG to perform
                  a band by band update of the self-consistent potential during the
                  course of an SCF step when the multigrid kohn_sham_solver is
                  chosen. This means that updates to the lower energy orbitals are
                  incorporated into the SCF potential seen by the higher energy
                  orbitals as soon as they are computed. This can lead to faster
                  convergence and better stability for many systems. The option
                  should only be used with Linear mixing. Even when the davidson
                  solver is chosen this parameter may be used since the first few
                  steps with davidson usually uses the multigrid solver.

    Key name:     resta_beta
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    1000.000000
    Default:      0.000000e+00
    Description:  Beta parameter for resta charge density preconditioning. The
                  default value of 0.0 means the value should be autmatically
                  determined.

Relaxation and Molecular dynamics options

    Key name:     dynamic_time_counter
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    0
    Max value:    0
    Default:      0
    Description:

    Key name:     dynamic_time_delay
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    5
    Max value:    5
    Default:      5
    Description:

    Key name:     force_grad_order
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    0
    Max value:    12
    Default:      8
    Description:  Atomic forces may be computed to varying degrees of accuracy
                  depending on the requirements of a specific problem. A value of 0
                  implies highest accuracy which is obtained by using FFTs in place
                  of finite differencing.

    Key name:     ionic_time_step
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    unlimited
    Default:      50.000000
    Description:  Ionic time step for use in molecular dynamics and structure
                  optimizations.

    Key name:     ionic_time_step_decrease
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    1.000000
    Default:      0.500000
    Description:  Factor by which ionic timestep is decreased when dynamic timesteps
                  are enabled.

    Key name:     ionic_time_step_increase
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    1.000000
    Max value:    3.000000
    Default:      1.100000
    Description:  Factor by which ionic timestep is increased when dynamic timesteps
                  are enabled.

    Key name:     max_ionic_time_step
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    150.000000
    Default:      150.000000
    Description:  Maximum ionic time step to use for molecular dynamics or
                  structural optimizations.

    Key name:     max_md_steps
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    0
    Max value:    2147483647
    Default:      100
    Description:  Maximum number of molecular dynamics steps to perform.

    Key name:     md_integration_order
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "5th Beeman-Velocity Verlet"
    Allowed:      "5th Beeman-Velocity Verlet" "3rd Beeman-Velocity Verlet" "2nd
                  Velocity Verlet"
    Description:  Integration order for molecular dynamics.

    Key name:     md_nose_oscillation_frequency_THz
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    unlimited
    Default:      15.590000
    Description:

    Key name:     md_number_of_nose_thermostats
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    5
    Max value:    5
    Default:      5
    Description:  Number of Nose thermostats to use during Constant Volume and
                  Temperature MD.

    Key name:     md_randomize_velocity
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "true"
    Description:  The initial ionic velocities for a molecular dyanamics run are
                  randomly initialized to the target temperature.

    Key name:     md_temperature
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    unlimited
    Default:      300.000000
    Description:  Target MD Temperature.

    Key name:     md_temperature_control
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "Nose Hoover Chains"
    Allowed:      "Anderson Rescaling" "Nose Hoover Chains"
    Description:  Type of temperature control method to use in molecular dynamics.

    Key name:     relax_dynamic_timestep
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  Flag indicating whether or not to use dynamic timesteps in
                  relaxation mode.

    Key name:     relax_mass
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "Atomic"
    Allowed:      "Equal" "Atomic"
    Description:  Mass to use for structural relaxation, either atomic masses, or
                  the mass of carbon for all atoms.

    Key name:     relax_max_force
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    unlimited
    Default:      2.500000e-03
    Description:  Force value at which an ionic relaxation is considered to be
                  converged.

    Key name:     relax_method
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "LBFGS"
    Allowed:      "LBFGS" "MD Min" "Quick Min" "FIRE" "Fast Relax"
    Description:  Type of relaxation method to use for structural optimizations.

    Key name:     renormalize_forces
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "true"
    Description:  Flag indicating whether or not to renormalize forces.

    Key name:     tddft_frequency
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    unlimited
    Default:      0.200000
    Description:  TDDFT frequency for use in TDDFT vector potential mode

    Key name:     tddft_time_step
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    unlimited
    Default:      0.200000
    Description:  TDDFT time step for use in TDDFT mode

Diagonalization options

    Key name:     extra_random_lcao_states
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    0
    Max value:    2147483647
    Default:      0
    Description:  LCAO (Linear Combination of Atomic Orbitals) is the default
                  startup method for RMG. The atomic orbitals are obtained from the
                  pseudpotentials but in some cases better convergence may be
                  obtained by adding extra random wavefunctions in addition to the
                  atomic orbitals.

    Key name:     folded_spectrum
    Required:     no
    Key type:     boolean
    Expert:       Yes
    Experimental: No
    Default:      "false"
    Description:  When the number of eigenvectors is large using folded_spectrum is
                  substantially faster than standard diagonalization. It also tends
                  to converge better for metallic systems. It works with the
                  multigrid kohn_sham_solver but not the davidson solver.

    Key name:     folded_spectrum_iterations
    Required:     no
    Key type:     integer
    Expert:       Yes
    Experimental: No
    Min value:    0
    Max value:    20
    Default:      2
    Description:  Number of folded spectrum iterations to perform.

    Key name:     folded_spectrum_width
    Required:     no
    Key type:     double
    Expert:       Yes
    Experimental: No
    Min value:    0.100000
    Max value:    1.000000
    Default:      0.300000
    Description:  Submatrix width to use as a fraction of the full spectrum. The
                  folded spectrum width ranges from 0.10 to 1.0. For insulators and
                  semiconductors a value of 0.3 is appropriate. For metals values
                  between 0.15 to 0.2 tend to be better. The default value is 0.3

    Key name:     initial_diagonalization
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "true"
    Description:  Perform initial subspace diagonalization.

    Key name:     period_of_diagonalization
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    0
    Max value:    2147483647
    Default:      1
    Description:  Diagonalization period (per scf step). Mainly for debugging and
                  should not be changed for production.

    Key name:     scalapack_block_factor
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    4
    Max value:    2147483647
    Default:      64
    Description:  Block size to use with scalapack. Optimal value is dependent on
                  matrix size and system hardware.

    Key name:     subdiag_driver
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "auto"
    Allowed:      "auto" "rocsolver" "elpa" "cusolver" "magma" "scalapack" "lapack"
    Description:  Driver type used for subspace diagonalization of the eigenvectors.

    Key name:     subdiag_groups
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    1
    Max value:    16
    Default:      1
    Description:  Number of scalapack or elpa groups.

Performance related options

    Key name:     fd_allocation_limit
    Required:     no
    Key type:     integer
    Expert:       Yes
    Experimental: No
    Min value:    1024
    Max value:    262144
    Default:      65536
    Description:  Allocation sizes in finite difference routines less than this
                  value are stack rather than heap based.

    Key name:     mpi_queue_mode
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "true"
    Description:  Use mpi queue mode.

    Key name:     non_local_block_size
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    64
    Max value:    40000
    Default:      512
    Description:  Block size to use when applying the non-local and S operators. A
                  value at least as large as the number of wavefunctions produces
                  better performance but requires more memory.

    Key name:     preconditioner_threshold
    Required:     no
    Key type:     double
    Expert:       Yes
    Experimental: No
    Min value:    1.000000e-09
    Max value:    0.100000
    Default:      0.100000
    Description:  The RMS value of the change in the total potential where we switch
                  the preconditioner from single to double precision.

    Key name:     require_huge_pages
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: Yes
    Default:      "false"
    Description:  If set RMG assumes that sufficient huge pages are available. Bad
                  things may happen if this is not true.

    Key name:     rmg_threads_per_node
    Required:     no
    Key type:     integer
    Expert:       Yes
    Experimental: No
    Min value:    0
    Max value:    64
    Default:      0
    Description:  Number of Multigrid/Davidson threads each MPI process will use. A
                  value of 0 means set automatically.

    Key name:     spin_manager_thread
    Required:     no
    Key type:     boolean
    Expert:       Yes
    Experimental: No
    Default:      "true"
    Description:  When mpi_queue_mode is enabled the manager thread spins instead of
                  sleeping.

    Key name:     spin_worker_threads
    Required:     no
    Key type:     boolean
    Expert:       Yes
    Experimental: No
    Default:      "true"
    Description:  When mpi_queue_mode is enabled the worker threads spin instead of
                  sleeping.

    Key name:     state_block_size
    Required:     no
    Key type:     integer
    Expert:       Yes
    Experimental: No
    Min value:    1
    Max value:    2147483647
    Default:      64
    Description:  State block size used in nlforce. Larger values require more
                  memory but can

    Key name:     use_alt_zgemm
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  Flag indicating whether or not to use alternate zgemm
                  implementation.

    Key name:     use_async_allreduce
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "true"
    Description:  RMG uses MPI_Allreduce function calls in several places and for
                  large problems these can account for a significant fraction of the
                  total run time. In most cases using the asynchronous MPI versions
                  of the functions is faster but this is not true for all platforms
                  and in that casesetting this flag to false can improve
                  performance.

    Key name:     use_hwloc
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  Use internal hwloc setup if available. If both this and use_numa
                  are true hwloc takes precedence.

    Key name:     use_numa
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "true"
    Description:  Numa stands for Non Uniform Memory Access and means that the main
                  memory of a computer is organized into seperate distinct banks.
                  Each bank is then attached to a CPU core or group of cores and
                  while all cores can normally access all banks the access speed is
                  faster for directly attached banks. Ensuring that individual CPU
                  cores mostly access memory in banks they are directly attached to
                  can have a large impact on performance. Process mapping that does
                  this can normally be done when jobs are submitted and run via
                  arguments to mpirun/mpiexec but if this is not done RMG will
                  attempt to provide an optimal mapping if use_numa is set to true.

LDAU options

    Key name:     Hubbard_U
    Required:     no
    Key type:     formatted
    Expert:       No
    Experimental: No
    Default:      ""
    Allowed:
    Description:  Hubbard U parameter for each atomic species using the format
                  Hubbard_U="Ni 6.5 3d 0.0 0.0 0.0"

    Key name:     ldaU_mode
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "None"
    Allowed:      "Simple" "None"
    Description:  Type of lda+u implementation.

    Key name:     ldaU_radius
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    1.000000
    Max value:    12.000000
    Default:      9.000000
    Description:  Max radius of atomic orbitals to be used in LDA+U projectors.

TDDFT related options

    Key name:     restart_tddft
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  restart TDDFT

    Key name:     tddft_gpu
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "true"
    Description:  use gpu for ELYDYN or not

    Key name:     tddft_mode
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "electric field"
    Allowed:      "vector potential" "point charge" "electric field"
    Description:  TDDFT mode

    Key name:     tddft_noscf
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  TDDFT run read data directly from the last scf job

    Key name:     tddft_qgau
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    unlimited
    Default:      1.000000
    Description:  Gaussian parameter for point charge to Gaussian charge

    Key name:     tddft_qpos
    Required:     no
    Key type:     double array
    Expert:       No
    Experimental: No
    Default:      "0 0 0 "
    Description:  cartesian coordinate of the point charge for tddft

    Key name:     tddft_start_state
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    0
    Max value:    2147483647
    Default:      0
    Description:  the starting state to use in tddft dynamics

    Key name:     tddft_steps
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    0
    Max value:    2147483647
    Default:      2000
    Description:  Maximum number of tddft steps to perform.

Poisson solver options

    Key name:     hartree_max_sweeps
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    5
    Max value:    100
    Default:      10
    Description:  Maximum number of hartree iterations to perform per scf step.

    Key name:     hartree_min_sweeps
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    0
    Max value:    5
    Default:      5
    Description:  Minimum number of hartree iterations to perform per scf step.

    Key name:     hartree_rms_ratio
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    1000.000000
    Max value:    unlimited
    Default:      100000.000000
    Description:  Ratio between target RMS for get_vh and RMS total potential.

    Key name:     poisson_coarse_time_step
    Required:     no
    Key type:     double
    Expert:       Yes
    Experimental: No
    Min value:    0.400000
    Max value:    1.000000
    Default:      0.800000
    Description:  Time step to use in the poisson multigrid solver on the coarse
                  levels.

    Key name:     poisson_coarsest_steps
    Required:     no
    Key type:     integer
    Expert:       Yes
    Experimental: No
    Min value:    10
    Max value:    100
    Default:      25
    Description:  Number of smoothing steps to use on the coarsest level in the
                  hartree multigrid solver.

    Key name:     poisson_finest_time_step
    Required:     no
    Key type:     double
    Expert:       Yes
    Experimental: No
    Min value:    0.400000
    Max value:    1.000000
    Default:      1.000000
    Description:  Time step to use in the poisson multigrid solver on the finest
                  level.

    Key name:     poisson_mg_levels
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    -1
    Max value:    6
    Default:      -1
    Description:  Number of multigrid levels to use in the hartree multigrid solver.

    Key name:     poisson_mucycles
    Required:     no
    Key type:     integer
    Expert:       Yes
    Experimental: No
    Min value:    1
    Max value:    4
    Default:      3
    Description:  Number of mu (also known as W) cycles to use in the hartree
                  multigrid solver.

    Key name:     poisson_post_smoothing
    Required:     no
    Key type:     integer
    Expert:       Yes
    Experimental: No
    Min value:    1
    Max value:    6
    Default:      1
    Description:  Number of global hartree grid post-smoothing steps to perform
                  after a multigrid iteration.

    Key name:     poisson_pre_smoothing
    Required:     no
    Key type:     integer
    Expert:       Yes
    Experimental: No
    Min value:    1
    Max value:    6
    Default:      2
    Description:  Number of global hartree grid pre-smoothing steps to perform
                  before a multigrid iteration.

    Key name:     poisson_solver
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "pfft"
    Allowed:      "pfft" "multigrid"
    Description:  poisson solver.



    Key name:     charge_analysis_period
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    0
    Max value:    500
    Default:      10
    Description:  How often to perform and write out charge analysis.

    Key name:     output_rho_xsf
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  Generate xsf format for electronic density.

    Key name:     write_eigvals_period
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    1
    Max value:    100
    Default:      5
    Description:  How often to output eigenvalues in units of scf steps.

    Key name:     write_orbital_overlaps
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  If true the orbital overlap matrix from successive MD steps is
                  written.

    Key name:     write_pdos
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  Flag to write partial density of states.

    Key name:     write_pseudopotential_plots
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  Flag to indicate whether or not to write pseudopotential plots.

Testing options

    Key name:     test_bond_length
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    20.000000
    Default:      nan
    Description:  Expected dimer bond length for testing.

    Key name:     test_bond_length_tolerance
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    1.000000e-04
    Max value:    0.100000
    Default:      1.000000e-03
    Description:  Test bond length tolerance.

    Key name:     test_energy
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    -1000000000.000000
    Max value:    1000000000.000000
    Default:      nan
    Description:  Expected final energy for testing.

    Key name:     test_energy_tolerance
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    1.000000e-08
    Max value:    1.000000e-04
    Default:      1.000000e-07
    Description:  Test final energy tolerance.

    Key name:     test_steps
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    0
    Max value:    1000
    Default:      0
    Description:  Expected number of scf steps for testing.

    Key name:     test_steps_tolerance
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    0
    Max value:    10
    Default:      1
    Description:  Test scf steps tolerance.

Miscellaneous options

    Key name:     E_POINTS
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    1
    Max value:    2147483647
    Default:      201
    Description:  number of E points for ldos and sts calculation

    Key name:     Emax
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    -100.000000
    Max value:    100.000000
    Default:      0.000000e+00
    Description:

    Key name:     Emin
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    -100.000000
    Max value:    100.000000
    Default:      -6.000000
    Description:

    Key name:     ExxCholMax
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    1
    Max value:    64
    Default:      8
    Description:  maximum number of Exx integral cholesky vectors

    Key name:     ExxIntCholosky
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "true"
    Description:  if set true, Exx integrals are Cholesky factorized to 3-index

    Key name:     adaptive_convergence
    Required:     no
    Key type:     boolean
    Expert:       Yes
    Experimental: No
    Default:      "false"
    Description:  Parameters that control initial SCF convergence are adaptively
                  modified. Affected parameters include density mixing and
                  preconditioning and electron temperature.

    Key name:     alt_laplacian
    Required:     no
    Key type:     boolean
    Expert:       Yes
    Experimental: No
    Default:      "true"
    Description:  Flag indicating whether or not to use alternate laplacian weights
                  for some operators.

    Key name:     boundary_condition_type
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "Periodic"
    Allowed:      "Periodic"
    Description:  Boundary condition type Only periodic is currently implemented.

    Key name:     charge_analysis
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "Voronoi"
    Allowed:      "Voronoi" "None"
    Description:  Type of charge analysis to use. Only Voronoi deformation density
                  is currently available.

    Key name:     cube_pot
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  if set true, total potential is printed out in cube format

    Key name:     cube_rho
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  if set true, charge density is printed out in cube format

    Key name:     cube_states_list
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      ""
    Allowed:
    Description:  plot the states listed here

    Key name:     cube_vh
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  if set true, hatree potential is printed out in cube format

    Key name:     dftd3_version
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    2
    Max value:    6
    Default:      3
    Description:  Grimme's DFT-D3 versions,

    Key name:     dipole_correction
    Required:     no
    Key type:     integer array
    Expert:       No
    Experimental: No
    Default:      "0 0 0 "
    Description:  (1,1,1) for molecule, dipole correction in all directions.

    Key name:     dipole_moment
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  Turns on calculation of dipole moment for the entire cell.

    Key name:     ecutrho
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    10000.000000
    Default:      0.000000e+00
    Description:  ecut for rho in unit of Ry.

    Key name:     ecutwfc
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    10000.000000
    Default:      0.000000e+00
    Description:  ecut for wavefunctions in unit of Ry.

    Key name:     electric_field
    Required:     no
    Key type:     double array
    Expert:       No
    Experimental: No
    Default:      "0 0 0 "
    Description:  Components of the electric field in reciprocal lattice direction
                  and unit of Ha/bohr.

    Key name:     electric_field_tddft
    Required:     no
    Key type:     double array
    Expert:       No
    Experimental: No
    Default:      "0 0 0 "
    Description:  the electric field for TDDFT in reciprocal lattice direction and
                  unit of Ha/bohr

    Key name:     equal_initial_density
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  Specifies whether to set initial up and down density to be equal.

    Key name:     exx_int_flag
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  If set true, calculate the exact exchange integrals.

    Key name:     fast_density
    Required:     no
    Key type:     boolean
    Expert:       Yes
    Experimental: No
    Default:      "false"
    Description:  Use a faster but less accurate method to generate the charge
                  density from the electronic wavefunctions. As the cutoff
                  (grid-density) increases this method improves in accuracy. This
                  option should be set to false if you receive warnings about
                  negative charge densities after interpolation.

    Key name:     freeze_occupied
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: Yes
    Default:      "false"
    Description:  Flag indicating whether or not to freeze the density and occupied
                  orbitals after a restart.

    Key name:     gw_residual_convergence_criterion
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: Yes
    Min value:    1.000000e-14
    Max value:    4.000000e-04
    Default:      1.000000e-06
    Description:  The max value of the residual for unoccupied orbitals when
                  performing a GW calculation.

    Key name:     gw_residual_fraction
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: Yes
    Min value:    0.000000e+00
    Max value:    1.000000
    Default:      0.900000
    Description:  The residual value specified by gw_residual_convergence_criterion
                  is applied to this fraction of the total spectrum.

    Key name:     kohn_sham_ke_fft
    Required:     no
    Key type:     boolean
    Expert:       Yes
    Experimental: No
    Default:      "false"
    Description:  Special purpose flag which will force use of an FFT for the
                  kinetic energy operator.

    Key name:     kpoints
    Required:     yes
    Key type:     formatted
    Expert:       No
    Experimental: No
    Default:      ""
    Allowed:
    Description:  Normally kpoints are specified using the kpoint_mesh and
                  kpoint_is_shift options but one can also enter a list of kpoints
                  and their weights with this option. If kpoint_mesh is not
                  specified or this is a bandstructure calculation this is required
                  otherwise it is optional.

    Key name:     kpoints_bandstructure
    Required:     no
    Key type:     formatted
    Expert:       No
    Experimental: No
    Default:      ""
    Allowed:
    Description:  List of kpoints to use in a bandstructure calculation. For more
                  detailed information look at the github wiki page on kpoint
                  calculations.

    Key name:     lcao_use_empty_orbitals
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  Some pseudopotentials contain unbound atomic orbitals and this
                  flag indicates whether or not they should be used for LCAO starts.

    Key name:     md_steps_offset
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    0
    Max value:    0
    Default:      0
    Description:

    Key name:     num_wanniers
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    0
    Max value:    2147483647
    Default:      0
    Description:  number of wannier functions to be used in wannier90

    Key name:     rmg2bgw
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: Yes
    Default:      "false"
    Description:  Write wavefunction in G-space to BerkeleyGW WFN file.

    Key name:     scf_steps_offset
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    0
    Max value:    0
    Default:      0
    Description:

    Key name:     sqrt_interpolation
    Required:     no
    Key type:     boolean
    Expert:       Yes
    Experimental: No
    Default:      "false"
    Description:  Flag indicating whether or not to use square root technique for
                  density interpolation.

    Key name:     total_scf_steps_offset
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    0
    Max value:    0
    Default:      0
    Description:

    Key name:     use_cmix
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: Yes
    Default:      "true"
    Description:  Use adaptive interpolation can improve energies/forces for some
                  but not all systems.

    Key name:     use_cpdgemr2d
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "true"
    Description:  if set to true, we use Cpdgemr2d to change matrix distribution

    Key name:     use_gpu_fd
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: Yes
    Default:      "false"
    Description:  Use gpus for kohn-sham orbital finite differencing. Depending on
                  the balance of hardware characteristics this can provide a
                  significant speedup but individual testing is required.
                  Experimental.

    Key name:     vxc_diag_nmax
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    1
    Max value:    10000
    Default:      1
    Description:  Maximum band index for diagonal Vxc matrix elements.

    Key name:     vxc_diag_nmin
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    1
    Max value:    10000
    Default:      1
    Description:  Minimum band index for diagonal Vxc matrix elements.

    Key name:     wannier90_scdm
    Required:     no
    Key type:     integer
    Expert:       No
    Experimental: No
    Min value:    -2147483647
    Max value:    2
    Default:      0
    Description:  use scdm method to set the trial wannier functions

    Key name:     wannier90_scdm_sigma
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    unlimited
    Default:      1.000000
    Description:  when wannier90 is used to build wannier functions, the energy
                  window parameter

    Key name:     z_average_output_mode
    Required:     no
    Key type:     string
    Expert:       No
    Experimental: No
    Default:      "None"
    Allowed:      "wave functions" "potential and charge density" "None"
    Description:  z_average_output_mode.

'''

# Keywords read by RMG but not (yet) listed in docs/Input-File-Options.md.
# batch_*, exx_energy_convergence_criterion, exx_qpoint_mesh, exx_vexx_mixing,
# max_run_seconds and tot_magnetization follow Input/ReadCommon.cpp of RMG develop.
undocumented_options = '''
Undocumented options

    Key name:     atoms
    Required:     no
    Key type:     formatted
    Expert:       No
    Experimental: No

    Key name:     batch_density
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  Interpolate the orbitals to the density grid and accumulate the
                  density for all occupied states at once. Default true for SYCL
                  builds and false otherwise.

    Key name:     batch_preconditioner
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"
    Description:  Apply the Davidson multigrid preconditioner to all unconverged
                  states at once. Default true for SYCL builds and false otherwise.

    Key name:     exx_energy_convergence_criterion
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    1.000000e-02
    Default:      0.000000e+00
    Description:  Optional EXX exit criterion in Ha on |f1 - (f0+f2)/2|, where f0, f1
                  and f2 are the Fock energies of the previous and current orbitals
                  (the quantity Quantum ESPRESSO calls dexx). 0 disables it.

    Key name:     exx_qpoint_mesh
    Required:     no
    Key type:     integer array
    Expert:       No
    Experimental: No
    Default:      "0 0 0 "
    Description:  q-point mesh for the exact exchange sum (QE nqx1 nqx2 nqx3). Each
                  entry must divide the corresponding kpoint_mesh entry. 0 0 0 uses
                  the full kpoint mesh.

    Key name:     exx_vexx_mixing
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    1.000000e-02
    Max value:    1.000000
    Default:      1.000000
    Description:  Fraction of the new exchange potential used at each EXX outer step
                  with k-points: vexx = a*vexx_new + (1-a)*vexx_old. 1 replaces it
                  (no damping). Smaller values damp the outer loop.

    Key name:     max_run_seconds
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    unlimited
    Default:      0.000000e+00
    Description:  Wall time in seconds after which an electronic quench stops at the
                  end of the current scf step, writes its restart files and exits,
                  so that it can be continued with start_mode="Restart From File"
                  (QE max_seconds). 0 means no limit.

    Key name:     tot_magnetization
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    -1.000000e+04
    Max value:    1.000000e+04
    Default:      -1.000000e+04
    Description:  Fixed total magnetization (number of up minus down electrons) for a
                  spin polarized calculation with smeared occupations; each spin gets
                  its own Fermi level. The default -10000 leaves the magnetization
                  free.

'''

legacy_options = '''
Legacy options

    Key name:     filter_dpot
    Required:     no
    Key type:     boolean
    Expert:       Yes
    Experimental: No
    Default:      "false"

    Key name:     charge_broyden_scale
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    1.000000
    Default:      0.500000

    Key name:     charge_pulay_scale
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    1.000000
    Default:      0.500000

    Key name:     electric_field_magnitude
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No
    Min value:    0.000000e+00
    Max value:    unlimited
    Default:      0.000000e+00

    Key name:     electric_field_vector
    Required:     no
    Key type:     double array
    Expert:       No
    Experimental: No
    Default:      "Not done yet"

    Key name:     laplacian_autocoeff
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"

    Key name:     laplacian_offdiag
    Required:     no
    Key type:     boolean
    Expert:       No
    Experimental: No
    Default:      "false"

'''

deprecated_options = '''
Deprecated options

    Key name:     alpha
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No

    Key name:     beta
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No

    Key name:     gamma
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No

    Key name:     length_units
    Required:     no
    Key type:     string
    Allowed:      "Angstrom" "Bohr"
    Expert:       No
    Experimental: No

    Key name:     projector_mixing
    Required:     no
    Key type:     double
    Expert:       No
    Experimental: No

'''

raw_input_spec += undocumented_options
raw_input_spec += legacy_options
raw_input_spec += deprecated_options



def read_string(v: str) -> str:
    return v.strip().strip('"')
#end def read_string

truefalse_read = {'"true"':True,'"false"':False,'true':True,'false':False}
def read_boolean(v: str) -> bool:
    return truefalse_read[v.lower()]
#end def read_boolean

def read_integer(v: str) -> int:
    return int(v.strip().strip('"'))
#end def read_integer

def read_double(v: str) -> float:
    return float(v.strip().strip('"'))
#end def read_double

def read_integer_array(v: str) -> np.ndarray:
    return np.array(v.strip().strip('"').split(),dtype=int)
#end def read_integer_array

def read_double_array(v: str) -> np.ndarray:
    return np.array(v.strip().strip('"').split(),dtype=float)
#end def read_double_array


def write_string(v: str) -> str:
    return '"'+v.strip()+'"'
#end def write_string

truefalse_write = {True:'"true"',False:'"false"'}
def write_boolean(v: bool) -> str:
    return truefalse_write[v]
#end def write_boolean

def write_integer(v: int) -> str:
    return f'"{v}"'
#end def write_integer

double_fmt = '{: 16.8f}'
double_fmt_exp = '{: 16.8e}'
def write_double(v: float) -> str:
    vs = double_fmt.format(v).strip()
    if abs((float(vs)-v))>1e-6*abs(v):
        vs = double_fmt_exp.format(v).strip()
    #end if
    return '"'+vs+'"'
#end def write_double

def write_integer_array(v: np.ndarray) -> str:
    s = '"'
    if isinstance(v,np.ndarray):
        v = v.flatten()
    #end if
    for i in v:
        s+=f'{i} '
    #end for
    return s[:-1]+'"'
#end def write_integer_array

def write_double_array(v: np.ndarray) -> str:
    s = '"'
    if isinstance(v,np.ndarray):
        v = v.flatten()
    #end if
    for d in v:
        s+=double_fmt.format(d).strip()+' '
    #end for
    return s[:-1]+'"'
#end def write_double_array


rmg_value_types = obj({
    'string'        : (str  , np.bytes_),
    'boolean'       : (bool , np.bool_  ),
    'integer'       : (int  , np.int_   ),
    'double'        : (float, np.float64 ),
    'integer array' : (tuple,list,np.ndarray),
    'double array'  : (tuple,list,np.ndarray),
    })

read_functions = obj({
    'string'        : read_string,
    'boolean'       : read_boolean,
    'integer'       : read_integer,
    'double'        : read_double,
    'integer array' : read_integer_array,
    'double array'  : read_double_array,
    })

write_functions = obj({
    'string'        : write_string,
    'boolean'       : write_boolean,
    'integer'       : write_integer,
    'double'        : write_double,
    'integer array' : write_integer_array,
    'double array'  : write_double_array,
    })

rmg_array_dtypes = obj({
    'integer array' : int,
    'double array'  : float,
    })


class RmgKeyword(DevBase):
    def __init__(self, key_spec: str, section_name: str) -> None:
        self.key_name     = None
        self.key_type     = None
        self.default      = None
        self.allowed      = None
        self.min_value    = None
        self.max_value    = None
        self.required     = None
        self.expert       = None
        self.experimental = None
        self.description  = None

        self.value_type   = None
        self.array_dtype  = None
        self.section_name = section_name

        spec = obj()
        name  = None
        value = None
        for line in key_spec.strip().splitlines():
            field_name = None
            if ':' in line:
                field_name = line.split(':',1)[0].strip().lower().replace(' ','_')
            # Colons can also occur in descriptions (e.g. "Example: ...").
            # Only start a new field for names understood by this class.
            if field_name in self:
                if name is not None:
                    spec[name] = value
                #end if
                name,value = line.split(':',1)
                name  = field_name
                value = value.strip()
            else:
                value += ' '+line.strip()
            #end if
        #end for
        if name is not None:
            spec[name] = value
        else:
            msg = (
                'Invalid keyword specification text received.\n'
                'No field names are present.\n'
                f'Invalid spec: {key_spec}'
                )
            raise ValueError(msg)
        #end if

        for name,value in spec.items():
            if name not in self:
                kname = 'unknown'
                if 'key_name' in spec:
                    kname = spec.key_name
                #end if
                msg = (
                    'Unrecognized keyword specification field.\n'
                    f'Keyword: {kname}\n'
                    f'Field name: {name}\n'
                    f'Field value: {value}'
                    )
                raise ValueError(msg)
            #end if
            self[name] = value
        #end for

        if self.key_name is None:
            msg = (
                'Invalid keyword specification received.\n'
                'Key name must be defined.\n'
                f'Invalid spec: {key_spec}'
                )
            raise ValueError(msg)
        #end if
        if self.key_type is None:
            msg = (
                'Invalid keyword specification received.\n'
                'Key type must be defined.\n'
                f'Invalid spec: {key_spec}'
                )
            raise ValueError(msg)
        #end if

        if self.key_type=='formatted':
            return
        #end if

        if self.key_type not in read_functions:
            msg = f'Read function has not been implemented for key type "{self.key_type}".'
            raise NotImplementedError(msg)
        #end if
        if self.key_type not in write_functions:
            msg = f'Write function has not been implemented for key type "{self.key_type}".'
            raise NotImplementedError(msg)
        #end if

        read_function = read_functions[self.key_type]

        yesno = dict(yes=True,no=False)
        if self.required is None:
            self.required = False
        else:
            self.required = yesno[self.required.lower()]
        #end if
        if self.expert is None:
            self.expert = False
        else:
            self.expert = yesno[self.expert.lower()]
        #end if
        if self.experimental is None:
            self.experimental = False
        else:
            self.experimental = yesno[self.experimental.lower()]
        #end if
        if self.min_value is not None:
            if 'unlimited' in self.min_value:
                self.min_value = None
            else:
                self.min_value = self.read(self.min_value)
            #end if
        #end if
        if self.max_value is not None:
            if 'unlimited' in self.max_value:
                self.max_value = None
            else:
                self.max_value = self.read(self.max_value)
            #end if
        #end if
        if self.default is not None and self.default!='"Not done yet"':
            self.default = self.read(self.default)
        #end if
        if self.allowed is not None:
            tokens = []
            i1 = -1
            i2 = -1
            for i,c in enumerate(self.allowed):
                if c=='"':
                    if i1==-1:
                        i1 = i
                    else:
                        i2 = i
                        tokens.append(self.read(self.allowed[i1:i2+1]))
                        i1 = -1
                        i2 = -1
                    #end if
                #end if
            #end for
            self.allowed = set(tokens)
            if len(self.allowed)==0:
                self.allowed = None
            #end if
        #end if

        self.value_type = rmg_value_types[self.key_type]
        if self.key_type in rmg_array_dtypes:
            self.array_dtype  = rmg_array_dtypes[self.key_type]
        #end if

    #end def __init__


    def read(self, value: str) -> ValT:
        return read_functions[self.key_type](value)
    #end def read


    def write(self, value: ValT) -> str:
        return write_functions[self.key_type](value)
    #end def write

    def assign(
        self,
        value : bool | int | float | str | bytes | list | tuple | np.ndarray,
        ) -> ValT:
        if not isinstance(value,self.value_type):
            msg = (
                f'cannot assign RMG keyword "{self.key_name}".\n'
                'Invalid type encountered.\n'
                f'Type encoutered: {value.__class__.__name__}\n'
                f'Type(s) expected: {self.value_type}'
                )
            raise TypeError(msg)
        #end if
        if self.array_dtype is not None:
            return np.array(value,dtype=self.array_dtype)
        else:
            return value
        #end if
    #end def assign


    def valid(
        self,
        value   : ValT,
        *,
        message : bool = False,
        ) -> bool | tuple[bool, str]:
        msg   = ''
        if not isinstance(value,self.value_type):
            msg += f'Keyword "{self.key_name}" has the wrong type.\n  Type expected: {self.key_type}\n  Type provided: {value.__class__.__name__}\n'
        else:
            if RmgInputSettings.enforce_min_value:
                if self.min_value is not None and value<self.min_value:
                    msg += f'Value for keyword "{self.key_name}" is smaller than allowed.\n  Minimum value allowed: {self.min_value}\n  Value provided: {value}\n'
                #end if
            #end if
            if RmgInputSettings.enforce_max_value:
                if self.max_value is not None and value>self.max_value:
                    self.warn(f'Value for keyword "{self.key_name}" is larger than allowed.\n  Maximum value allowed: {self.max_value}\n  Value provided: {value}\n')
                #end if
            #end if
            if RmgInputSettings.enforce_allowed:
                if self.allowed is not None and value not in self.allowed:
                    msg += f'Value for keyword "{self.key_name}" is not allowed.\n  Value provided: {value}\n  Allowed values: {sorted(self.allowed)}'
                #end if
            #end if
        #end if
        if not message:
            return len(msg)==0
        else:
            return len(msg)==0,msg
        #end if
    #end def valid
#end class RmgKeyword



class FormattedRmgKeyword(RmgKeyword):
    def read(self, value: str) -> ValT:
        raise NotImplementedError
    #end def read
    def write(self, value: ValT) -> str:
        raise NotImplementedError
    #end def write
    def assign(self, value: ValT) -> ValT:
        raise NotImplementedError
    #end def assign

    def valid(
        self,
        value   : ValT,
        *,
        message : bool = False,
        ) -> bool | tuple[bool, str]:
        valid = self.valid_no_msg(value)
        if not message:
            return valid
        else:
            return valid,f'Data for keyword "{self.key_name}" is invalid.\nInvalid value: {value}'
        #end if
    #end def valid
    def valid_no_msg(self, value: obj) -> bool:
        raise NotImplementedError
    #end def valid_no_msg
#end class FormattedRmgKeyword



class FormattedTableRmgKeyword(FormattedRmgKeyword):
    array_options  = None
    array_types    = None
    exclude_fields = frozenset()
    def assign(self, value: str | dict | obj) -> str | dict | obj:
        if isinstance(value,str):
            return value
        elif isinstance(value,(dict,obj)):
            for k,v in value.items():
                if isinstance(v,(tuple,list)):
                    value[k] = np.array(v)
                #end if
            #end for
            return value
        else:
            msg = (
                f'cannot assign RMG keyword "{self.key_name}".\n'
                'Invalid type encountered.\n'
                f'Type encoutered: {value.__class__.__name__}\n'
                'Type(s) expected: str,dict,obj'
                )
            raise TypeError(msg)
        #end if
    #end def assign

    def valid_no_msg(self, value: obj) -> bool:
        cls = self.__class__
        if not isinstance(value,obj):
            return False
        #end if
        keys = set(value.keys())-set(cls.exclude_fields)
        match = False
        for key_set in cls.array_options:
            if keys==key_set:
                match = True
                break
            #end if
        #end if
        if not match:
            return False
        #end if
        lengths = [len(value[k]) for k in keys]
        if lengths[0]==0:
            return False
        #end if
        if len(set(lengths))!=1:
            return False
        #end if
        for k in keys:
            v = value[k]
            if not isinstance(v,np.ndarray):
                return False
            elif not isinstance(v.flatten()[0],cls.array_types[k]):
                return False
            #end if
        #end for
        return True
    #end def valid_no_msg
#end class FormattedTableRmgKeyword



class PseudopotentialKeyword(FormattedTableRmgKeyword):
    array_options = (
        frozenset({'species','pseudos'}),
        )
    array_types   = obj(
        species = rmg_value_types.string,
        pseudos = rmg_value_types.string,
        )

    def read(
        self,
        value : str,
        ) -> ValT:
        d = np.array(value.split(),dtype=str)
        npe.reshape_inplace(d, (len(d)//2, 2))
        species = d[:,0].flatten()
        pseudos = d[:,1].flatten()
        return obj(species=species,pseudos=pseudos)
    #end def read

    def write(self, value: ValT) -> str:
        v = value
        s = '"\n'
        for (sp,p) in zip(v.species,v.pseudos):
            s += f'{sp:<4} {p}\n'
        #end for
        s += '"'
        return s
    #end def write
#end class PseudopotentialKeyword



class KpointsKeyword(FormattedTableRmgKeyword):
    array_options = (
        frozenset({'kpoints','weights'}),
        )
    array_types   = obj(
        kpoints = rmg_value_types.double,
        weights = rmg_value_types.double,
        )

    def read(
        self,
        value : str,
        ) -> ValT:
        d = np.array(value.split(),dtype=float)
        npe.reshape_inplace(d, (len(d)//4, 4))
        kpoints = d[:,:3]
        weights = d[:,-1].flatten()
        return obj(kpoints=kpoints,weights=weights)
    #end def read

    def write(self, value: ValT) -> str:
        v = value
        s = '"\n'
        for (kp,w) in zip(v.kpoints,v.weights):
            s += f'{kp[0]: 16.12f} {kp[1]: 16.12f} {kp[2]: 16.12f} {w: 16.12f}\n'
        #end for
        s += '"'
        return s
    #end def write
#end class KpointsKeyword



class KpointsBandstructureKeyword(FormattedTableRmgKeyword):
    array_options = (
        frozenset({'kpoints','counts','labels'}),
        )
    array_types   = obj(
        kpoints = rmg_value_types.double,
        counts  = rmg_value_types.integer,
        labels  = rmg_value_types.string,
        )

    def read(
        self,
        value : str,
        ) -> ValT:
        d = np.array(value.split(),dtype=str)
        npe.reshape_inplace(d, (len(d)//5, 5))
        kpoints = np.array(d[:,:3],dtype=float)
        counts  = np.array(d[:,3],dtype=int).flatten()
        labels  = d[:,-1].flatten()
        return obj(kpoints=kpoints,counts=counts,labels=labels)
    #end def read

    def write(self, value: ValT) -> str:
        v = value
        s = '"\n'
        for (kp,c,l) in zip(v.kpoints,v.counts,v.labels):
            s += f'{kp[0]: 16.12f} {kp[1]: 16.12f} {kp[2]: 16.12f}  {c:>3}  {l}\n'
        #end for
        s += '"'
        return s
    #end def write
#end class KpointsBandstructureKeyword



class AtomsKeyword(FormattedTableRmgKeyword):

    formats = ('basic','movable','movable_moment','moment','spin_ratio','full_spin')

    array_options = (
        frozenset({'atoms','positions'}),
        frozenset({'atoms','positions','movable'}),
        frozenset({'atoms','positions','moments'}),
        frozenset({'atoms','positions','movable','moments'}),
        frozenset({'atoms','positions','movable','spin_ratio'}),
        frozenset({'atoms','positions','movable','spin_ratio','spin_theta','spin_phi'}),
        )
    array_types   = obj(
        atoms      = rmg_value_types.string,
        positions  = rmg_value_types.double,
        movable    = rmg_value_types.boolean,
        moments    = rmg_value_types.double,
        spin_ratio = rmg_value_types.double,
        spin_theta = rmg_value_types.double,
        spin_phi   = rmg_value_types.double,
        )
    exclude_fields = frozenset({'format'})


    def read(self, value: str) -> obj:
        # check if input data is empty
        value = value.strip()
        if len(value)==0:
            msg = 'No data provided for "atoms".'
            raise FileFormatError(msg)
        #end if

        # determine the number of values per line
        if '\n' in value:
            first,rest = value.split('\n',1)
        else:
            first = value
        #end if
        nvals = len(first.split())

        # initial array parse of value table
        d = np.array(value.split(),dtype=str)
        npe.reshape_inplace(d, (len(d)//nvals, nvals))

        # extract universal atom labels and positions
        atom_labels = d[:,0]
        atom_labels = atom_labels.flatten()
        positions   = np.array(d[:,1:4],dtype=float)

        # extract remaining data and determine format
        v = obj(
            format    = None,
            atoms     = atom_labels,
            positions = positions,
            )

        boolset = {'0','1'}
        invalid_format = False
        if nvals==4:
            v.format = 'basic'
        elif nvals==5:
            if len(set(d[:,4])-boolset)==0:
                v.movable = np.array(d[:,4],dtype=bool)
                v.format  = 'movable'
            else:
                try:
                    v.moments = np.array(d[:,4],dtype=float)
                    v.format  = 'moment'
                except:
                    invalid_format = True
                #end try
            #end if
        elif nvals==6:
            try:
                v.movable = np.array(d[:,4],dtype=bool)
                v.moments = np.array(d[:,5],dtype=float)
                v.format  = 'movable_moment'
            except:
                invalid_format = True
            #end try
        elif nvals==8:
            try:
                assert(len(set(d[:,4:7].flatten())-boolset)==0)
                v.movable    = np.array(d[:,4:7],dtype=bool)
                v.spin_ratio = np.array(d[:,7],dtype=float)
                v.format     = 'spin_ratio'
            except:
                invalid_format = True
            #end try
        elif nvals==10:
            try:
                assert(len(set(d[:,4:7].flatten())-boolset)==0)
                v.movable    = np.array(d[:,4:7],dtype=bool)
                v.spin_ratio = np.array(d[:,7],dtype=float)
                v.spin_theta = np.array(d[:,8],dtype=float)
                v.spin_phi   = np.array(d[:,9],dtype=float)
                v.format     = 'full_spin'
            except:
                invalid_format = True
            #end try
        #end if

        if invalid_format:
            msg = (
                'Failed to read atoms data.\n'
                'Please check the formatting:\n'
                f'{value}'
                )
            raise FileFormatError(msg)
        elif v.format is None or v.format not in AtomsKeyword.formats:
            msg = (
                'Failed to read atoms data.\n'
                'This is a developer error.\n'
                'Please contact the developers.'
                )
            raise NexusError(msg)
        #end if

        return v
    #end def read

    def write(self, value: ValT) -> str:
        v = value
        s = '"\n'
        if v.format=='basic':
            for (a,p) in zip(v.atoms,v.positions):
                s += f'{a:<4} {p[0]: 16.12f} {p[1]: 16.12f} {p[2]: 16.12f}\n'
            #end for
        elif v.format=='movable':
            for (a,p,m) in zip(v.atoms,v.positions,v.movable):
                s += f'{a:<4} {p[0]: 16.12f} {p[1]: 16.12f} {p[2]: 16.12f}  {int(m)}\n'
            #end for
        elif v.format=='moment':
            for (a,p,m) in zip(v.atoms,v.positions,v.moments):
                s += f'{a:<4} {p[0]: 16.12f} {p[1]: 16.12f} {p[2]: 16.12f}  {m: 6.4f}\n'
            #end for
        elif v.format=='movable_moment':
            for (a,p,mv,mo) in zip(v.atoms,v.positions,v.movable,v.moments):
                s += f'{a:<4} {p[0]: 16.12f} {p[1]: 16.12f} {p[2]: 16.12f}  {int(mv)}  {mo: 6.4f}\n'
            #end for
        elif v.format=='spin_ratio':
            for (a,p,m,sr) in zip(v.atoms,v.positions,v.movable,v.spin_ratio):
                s += f'{a:<4} {p[0]: 16.12f} {p[1]: 16.12f} {p[2]: 16.12f} {int(m[0])} {int(m[1])} {int(m[2])} {sr: 6.4f}\n'
            #end for
        elif v.format=='full_spin':
            for (a,p,m,sr,st,sp) in zip(v.atoms,v.positions,v.movable,v.spin_ratio,v.spin_theta,v.spin_phi):
                s += f'{a:<4} {p[0]: 16.12f} {p[1]: 16.12f} {p[2]: 16.12f} {int(m[0])} {int(m[1])} {int(m[2])} {sr: 6.4f} {st: 6.2f} {sp: 6.2f}\n'
            #end for
        else:
            msg = (
                'Invalid atoms format encountered on write.\n'
                f'Invalid format: {v.format}\n'
                f'Valid options are: {self.formats}'
                )
            raise ValueError(msg)
        #end if
        s += '"'
        return s
    #end def write
#end class AtomsKeyword



class HubbardUKeyword(RmgKeyword):
    def read(self, value: str) -> obj:
        v = obj()
        text = read_string(value).strip()
        if len(text)==0:
            return v
        # RMG treats each line as one species record.  Older inputs containing
        # only "species U" remain supported for backward compatibility.
        for line in text.splitlines():
            tokens = line.split()
            if len(tokens)==2:
                species,u = tokens
                v[species] = float(u)
            elif 3<=len(tokens)<=6:
                species,u,orbital = tokens[:3]
                record = obj(U=float(u),orbital=orbital)
                if len(tokens)>3:
                    record.J = np.array(tokens[3:],dtype=float)
                #end if
                v[species] = record
            else:
                msg = (
                    'Invalid Hubbard_U record encountered.\n'
                    'Expected: species U orbital [J0 [J1 [J2]]]\n'
                    f'Invalid record: {line}'
                    )
                raise ValueError(msg)
            #end if
        #end for
        return v
    #end def read

    def write(self, value: ValT) -> str:
        lines = []
        for a in sorted(value.keys()):
            v = value[a]
            if isinstance(v,rmg_value_types.double):
                lines.append(f'{a} {v}')
            else:
                line = f'{a} {v.U} {v.orbital}'
                if 'J' in v:
                    line += ''.join(f' {j}' for j in v.J)
                #end if
                lines.append(line)
            #end if
        #end for
        if any(not isinstance(value[a],rmg_value_types.double) for a in value.keys()):
            return '"\n{}\n"'.format('\n'.join(lines))
        else:
            return write_string(' '.join(lines))
        #end if
    #end def write
    def assign(self, value: str | dict | obj) -> obj:
        if isinstance(value,str):
            return self.read(value)
        elif isinstance(value,(dict,obj)):
            assigned = obj()
            for species,record in value.items():
                if isinstance(record,rmg_value_types.double):
                    assigned[species] = record
                elif isinstance(record,(tuple,list)):
                    if not 2<=len(record)<=5:
                        msg = (
                            f'Invalid Hubbard_U record for species "{species}".\n'
                            'Expected: (U, orbital[, J0[, J1[, J2]]])\n'
                            f'Invalid record: {record}'
                            )
                        raise ValueError(msg)
                    #end if
                    assigned[species] = obj(U=record[0],orbital=record[1])
                    if len(record)>2:
                        assigned[species].J = np.array(record[2:],dtype=float)
                    #end if
                elif isinstance(record,(dict,obj)):
                    assigned[species] = obj(deepcopy(record))
                    if 'J' in assigned[species]:
                        assigned[species].J = np.array(assigned[species].J,dtype=float)
                    #end if
                else:
                    msg = (
                        f'Invalid Hubbard_U record for species "{species}".\n'
                        f'Invalid record: {record}'
                        )
                    raise ValueError(msg)
                #end if
            #end for
            return assigned
        else:
            msg = (
                f'cannot assign RMG keyword "{self.key_name}".\n'
                'Invalid type encountered.\n'
                f'Type encoutered: {value.__class__.__name__}\n'
                'Type(s) expected: str,dict,obj'
                )
            raise TypeError(msg)
        #end if
    #end def assign

    def valid(
        self,
        value   : ValT,
        *,
        message : bool = False,
        ) -> bool | tuple[bool, str]:
        valid = True
        for k,v in value.items():
            if not isinstance(k,rmg_value_types.string):
                valid = False
                break
            elif isinstance(v,rmg_value_types.double):
                continue
            elif not isinstance(v,(dict,obj)) or set(v.keys()) not in ({'U','orbital'},{'U','orbital','J'}):
                valid = False
                break
            elif not isinstance(v.U,rmg_value_types.double) or not isinstance(v.orbital,rmg_value_types.string):
                valid = False
                break
            elif 'J' in v:
                if not isinstance(v.J,np.ndarray) or not 1<=v.J.size<=3 or not np.issubdtype(v.J.dtype,np.floating):
                    valid = False
                    break
                #end if
            #end if
        #end for
        if not message:
            return valid
        else:
            return valid,f'Data for keyword "{self.key_name}" is invalid.\nInvalid value: {value}'
        #end if
    #end def valid
#end class HubbardUKeyword


formatted_keywords = obj(
    pseudopotential       = PseudopotentialKeyword,
    kpoints               = KpointsKeyword,
    kpoints_bandstructure = KpointsBandstructureKeyword,
    atoms                 = AtomsKeyword,
    Hubbard_U             = HubbardUKeyword,
    )



class RmgInputSpec(DevBase):
    def __init__(self) -> None:
        spec = raw_input_spec.strip()

        blocks = spec.split('\n\n')

        self.section_order    = []
        self.section_labels   = obj()
        self.section_contents = obj()
        self.keywords         = obj()

        section  = None
        sec_cont = None
        for b in blocks:
            if ':' not in b:
                b = b.strip().lower()
                if b.endswith('options'):
                    sec_cont = []
                    section  = b.replace(' options','').strip().replace('  ',' ').replace(' ','_')
                    self.section_order.append(section)
                    self.section_labels[section]   = b
                    self.section_contents[section] = sec_cont
                #end if
            else:
                k = RmgKeyword(b,section)
                if k.key_type=='formatted':
                    if k.key_name not in formatted_keywords:
                        msg = f'unrecognized formatted keyword: "{k.key_name}"'
                        raise KeyError(msg)
                    #end if
                    k = formatted_keywords[k.key_name](b,section)
                #end if
                self.keywords[k.key_name] = k
                sec_cont.append(k.key_name)
            #end if
        #end for
    #end def __init__
#end class RmgInputSpec

input_spec = RmgInputSpec()


class RmgCalcModes(DevBase):
    def __init__(self) -> None:
        self.full_calc = obj(
            scf         = 'Quench Electrons',
            nscf        = 'NSCF',
            exx         = 'Exx Only',
            neb         = 'NEB Relax',
            band        = 'Band Structure Only',
            relax       = 'Relax Structure',
            dimer_relax = 'Dimer Relax',
            md_PE       = 'Constant Pressure And Energy',
            md_TE       = 'Constant Temperature And Energy',
            md_VE       = 'Constant Volume And Energy',
            tddft       = 'TDDFT',
            plot        = 'Plot',
            psi_plot    = 'Psi Plot',
            stm         = 'STM',
            )

        self.short_calc = obj()
        for k,v in self.full_calc.items():
            self.short_calc[v] = k
        #end for
        self.full_calc_modes  = set(self.full_calc.values())
        self.short_calc_modes = set(self.short_calc.values())
    #end def __init__
    def is_full_mode(self, mode: str) -> bool:
        return mode in self.full_calc_modes
    #end def is_full_mode
    def is_short_mode(self, mode: str) -> bool:
        return mode in self.short_calc_modes
    #end def is_short_mode

    def full_mode(self, short_mode: str) -> str | None:
        mode = None
        if short_mode in self.full_calc:
            mode = self.full_calc[short_mode]
        #end if
        return mode
    #end def full_mode

    def short_mode(self, full_mode: str) -> str | None:
        mode = None
        if full_mode in self.short_calc:
            mode = self.short_calc[full_mode]
        #end if
        return mode
    #end def short_mode
    def mode_match(
        self,
        text  : str,
        *,
        short : bool = False,
        ) -> str | None:
        mode = None
        text = text.lower()
        for full_mode in self.full_calc_modes:
            if full_mode.lower() in text:
                if not short:
                    mode = full_mode
                else:
                    mode = self.short_mode(full_mode)
                #end if
                break
            #end if
        #end for
        return mode
    #end def mode_match

#end class RmgCalcModes

rmg_modes = RmgCalcModes()







class RmgInput(SimulationInput):
    def __init__(self, filepath: str | Path | None = None) -> None:
        if filepath is not None:
            self.read(filepath)
        #end if
    #end def __init__


    @property
    def run_mode(self) -> str | None:
        """Return the short run mode corresponding to ``calculation_mode``."""
        mode = None
        if 'calculation_mode' in self:
            mode = rmg_modes.short_mode(self.calculation_mode)
        #end if
        return mode
    #end def run_mode

    def assign(self, **values: ValT) -> None:
        unrecognized = []
        for k,v in values.items():
            if k in input_spec.keywords:
                if isinstance(v,(str,np.bytes_)):
                    self[k] = input_spec.keywords[k].read(v)
                else:
                    self[k] = input_spec.keywords[k].assign(v)
                #end if
            else:
                unrecognized.append(k)
            #end if
        #end for
        if len(unrecognized)>0:
            unrec = obj({k:values[k] for k in unrecognized})
            msg = (
                'Unrecognized keywords encountered during assignment.\n'
                f'Unrecognized keywords: {sorted(unrecognized)}\n'
                'Corresponding values:\n'
                f'{unrec}'
                )
            raise KeyError(msg)
        #end if
    #end def assign


    def read_text(self, contents: str, filepath: str | None = None) -> None:
        # remove comments and whitespace
        text = ''
        for line in contents.splitlines():
            i = line.find('#')
            if i!=-1:
                line = line[:i]
            #end if
            ls = line.strip()
            if len(ls)>0:
                text += ls+'\n'
            #end if
        #end for
        text = text.strip()

        # separate keywords and values
        values = obj()
        whitespace = ' \t\n'
        icur = 0
        k = 'some key'
        while k is not None:
            k  = None
            ie = text.find('=',icur)
            if ie!=-1:
                k   = text[icur:ie].strip()
                iv1 = text.find('"',ie)
                if iv1!=-1:
                    iv2 = text.find('"',iv1+1)
                    if iv2!=-1:
                        v         = text[iv1+1:iv2]
                        values[k] = v
                        icur      = iv2+1
                    #end if
                #end if
            #end if
        #end while

        # read the keyword values, checking for unrecognized ones
        self.assign(**values)
    #end def read_text


    def write_text(self, filepath: str | Path | None = None) -> str:
        if RmgInputSettings.check_on_write:
            self.check_valid()
        #end if
        text = ''
        for section_name in input_spec.section_order:
            present = False
            for k in input_spec.section_contents[section_name]:
                if k in self:
                    if not present:
                        text += '\n\n# '+input_spec.section_labels[section_name]+'\n\n'
                        present = True
                    #end if
                    kw = input_spec.keywords[k]
                    text += f'{kw.key_name:<22} = {kw.write(self[k])}\n'
                #end if
            #end for
        #end for
        return text.lstrip()
    #end def write_text


    def check_valid(
        self,
        *,
        exit : bool = True,
        ) -> bool:
        msg = ''
        allowed = set(input_spec.keywords.keys())
        present = set(self.keys())
        unrecognized = present-allowed
        if len(unrecognized)>0:
            msg += (
                'Unrecognized keywords encountered.\n'
                f'  Unrecognized keywords: {sorted(unrecognized)}\n'
                f'  Valid keywords are: {sorted(allowed)}\n'
                )
        #end if
        recognized = present-unrecognized
        for k in sorted(recognized):
            kval,m = input_spec.keywords[k].valid(self[k],message=True)
            if not kval:
                msg += m+'\n'
            #end if
        #end if
        if len(msg)>0 and exit:
            msg = (
                'Input is invalid.\n'
                'Please see messages below for specific issues.\n'
                +msg
                )
            raise ValueError(msg)

        #end if
        return len(msg)==0
    #end def check_valid


    def is_valid(self) -> bool:
        return self.check_valid(exit=False)
    #end def is_valid

    def return_structure(
        self,
        units : str = 'B',
        ) -> Structure:
        axes       = self.lattice_vector        if 'lattice_vector'        in self else None
        axes_unit  = self.lattice_units         if 'lattice_units'         in self else 'bohr'
        lattice    = self.bravais_lattice_type  if 'bravais_lattice_type' in self else 'orthorhombic primitive'
        a          = self.a_length              if 'a_length'              in self else 0.0
        b          = self.b_length              if 'b_length'              in self else 0.0
        c          = self.c_length              if 'c_length'              in self else 0.0

        coord_type = self.atomic_coordinate_type if 'atomic_coordinate_type' in self else 'absolute'
        coord_unit = self.crds_units             if 'crds_units'             in self else 'bohr'
        atom_data  = self.atoms                  if 'atoms'                  in self else obj()
        atoms      = atom_data.get('atoms',None)
        positions  = atom_data.get('positions',None)

        unit_dict = dict(angstrom='A',bohr='B')
        coord_unit = unit_dict[coord_unit.lower()]
        axes_unit  = unit_dict[axes_unit.lower()]

        if axes is not None:
            axes = np.array(axes,dtype=float)
        else:
            lattice_orig = lattice
            lattice = lattice.lower()
            if lattice=='cubic primitive':
                axes = np.diag((a,a,a))
            elif lattice=='tetragonal primitive':
                axes = np.diag((a,a,c))
            elif lattice=='orthorhombic primitive':
                axes = np.diag((a,b,c))
            elif lattice=='cubic body centered':
                axes = 0.5*a*np.array([[ 1, 1,-1],
                                       [-1, 1, 1],
                                       [ 1,-1, 1]],dtype=float)
            elif lattice=='cubic face centered':
                axes = 0.5*a*np.array([[ 1, 1, 0],
                                       [ 0, 1, 1],
                                       [ 1, 0, 1]],dtype=float)
            elif lattice=='hexagonal primitive':
                axes = np.array([[   a,              0, 0],
                                 [-a/2, np.sqrt(3)/2*a, 0],
                                 [   0,              0, c]],dtype=float)
            else:
                # cubic body centered, hexagonal primitive not yet supported
                msg = (
                    'Structure extraction failed.\n'
                    f'Lattice type "{lattice_orig}" is currently unsupported.'
                    )
                raise NotImplementedError(msg)
            #end if
        #end if
        axes = convert(axes,axes_unit,units)

        if atoms is None or positions is None:
            msg = (
                'Structure extraction failed.\n'
                'Either atoms or positions could not be obtained.'
                )
            raise RuntimeError(msg)
        #end if
        atoms     = np.array(atoms,dtype=object)
        positions = np.array(positions,dtype=float)
        if coord_type.lower()=='cell relative':
            positions = np.dot(positions,axes)
        else:
            positions = convert(positions,coord_unit,units)
        #end if

        s = generate_structure(
            units = units,
            axes  = axes,
            elem  = atoms,
            pos   = positions,
            )

        return s
    #end def return_structure
#end class RmgInput



def generate_rmg_input(**kwargs: object) -> RmgInput:
    selector = kwargs.pop('input_type','generic')
    if selector=='generic':
        return generate_any_rmg_input(**kwargs)
    else:
        msg = f'Input type "{selector}" has not been implemented for RMG input generation.'
        raise NotImplementedError(msg)
    #end if
#end def generate_rmg_input



generate_any_defaults = obj(
    none  = obj(),
    basic = obj(
        use_folded             = True,
        virtual_frac           = 0.20,
        ),
    #qmc   = obj(
    #    use_folded             = True,
    #    ),
    )
def generate_any_rmg_input(**kwargs: object) -> RmgInput:

    # set default values
    defaults = kwargs.pop('defaults','basic')
    kw = obj(**kwargs)
    for k,v in generate_any_defaults[defaults].items():
        if k not in kw:
            kw[k] = v

    # extract keywords not appearing in RMG input file
    text            = kw.pop('text'           , None   )
    wf_grid_spacing = kw.pop('wf_grid_spacing', None   )
    pseudos         = kw.pop('pseudos'        , None   )
    system          = kw.pop('system'         , None   )
    copy_system     = kw.pop('copy_system'    , True   )
    use_folded      = kw.pop('use_folded'     , False  )
    virtual_frac    = kw.pop('virtual_frac'   , None   )
    spin_polarized  = kw.pop('spin_polarized' , None   )
    default_units   = kw.pop('default_units'  , 'bohr' )

    default_units = dict(
        a        = 'angstrom',
        b        = 'bohr',
        angstrom = 'angstrom',
        bohr     = 'bohr'
        )[default_units.lower()]

    rmg_units_map = obj(
        angstrom = 'Angstrom',
        bohr     = 'Bohr',
        alat     = 'Alat',
        a        = 'Angstrom',
        b        = 'Bohr',
        )

    # generate RMG input
    ri = RmgInput()
    if text is not None:
        ri.read_text(text)
    #end if
    ri.assign(**kw)

    # incorporate pseudopotentials details provided via "pseudos"
    if isinstance(system, PhysicalSystem) and system.pseudos is not None:
        if pseudos is not None and len(pseudos) > 0:
            msg = "Can not pass explicit pseudos when they are bound to a PhysicalSystem!"
            raise ValueError(msg)
        pseudos = PseudoSet.get_pseudos(
            pseudos = system.pseudos,
            system = system,
            code = "rmg",
        )
    elif pseudos is not None:
        pseudos = PseudoSet.get_pseudos(
            pseudos = pseudos,
            system = system,
            code = "rmg",
            )

    if pseudos is not None:
        species = []
        pps     = []
        for ppname in pseudos:
            label,element = pp_elem_label(ppname,guard=True)
            species.append(element)
            pps.append(ppname)
        #end for
        ri.pseudopotential = obj(
            species = np.array(species),
            pseudos = np.array(pps),
            )
    #end if

    # incorporate system details, if provided
    if system is not None:

        # add system details
        if copy_system:
            system = deepcopy(system)
        #end if
        if use_folded:
            system = system.get_smallest()
        #end if
        system.check_folded_system()

        # set atomic species, positions, magnetic moments and mobility
        if 'atomic_coordinate_type' not in ri:
            ri.atomic_coordinate_type = 'Absolute'
        #end if
        if 'crds_units' not in ri:
            cu = default_units

        else:
            cu = ri.crds_units.lower()
        #end if
        if cu=='angstrom':
            system.change_units('A')
        elif cu=='bohr':
            system.change_units('B')
        else:
            msg = (
                'Invalid crds_units.\n'
                'Expected "Angstrom" or "Bohr".\n'
                f'Received: {cu}'
                )
            raise ValueError(msg)
        #end if
        rmg_length_units = rmg_units_map[cu]
        if 'crd_units' not in ri and 'atomic_coordinate_type' in ri and ri.atomic_coordinate_type=='Absolute':
            ri.crd_units = rmg_length_units
        #end if
        s = system.structure
        elem = np.array(s.elem)
        act = ri.atomic_coordinate_type.lower()
        if act=='absolute':
            pos = s.pos.copy()
        elif act=='cell relative':
            pos = s.pos_unit().copy()
        else:
            msg = (
                'Invalid atomic_coordinate_type.\n'
                'Expected "Absolute" or "Cell Relative".\n'
                f'Received: {act}'
                )
            raise ValueError(msg)

        #end if
        movable = None
        if s.frozen is not None:
            movable = ~s.is_frozen()
        #end if
        moments = None
        if s.mag is not None:
            moments = np.array(s.mag,dtype=float)
        #end if
        if movable is not None and moments is not None:
            ri.atoms = obj(
                format = 'movable_moment',
                atoms     = elem,
                positions = pos,
                movable   = movable,
                moments   = moments,
                )
        elif movable is not None:
            ri.atoms = obj(
                format = 'movable',
                atoms     = elem,
                positions = pos,
                movable   = movable,
                )
        else:
            ri.atoms = obj(
                format = 'basic',
                atoms     = elem,
                positions = pos,
                )
        #end if

        # set lattice vectors
        if 'a_length' not in ri:
            ri.lattice_units  = rmg_length_units
            ri.lattice_vector = s.axes.copy()
        #end if

        # set kpoints
        if len(s.kpoints)>0 and 'kpoint_mesh' not in ri:
            kpu = s.kpoints_unit()
            ri.kpoints = obj(
                kpoints = kpu.copy(),
                weights = s.kweights.copy(),
                )
            if 'kpoint_is_shift' in ri:
                del ri.kpoint_is_shift
            #end if
            # RMG reads the kpoints list only if an entry of kpoint_mesh is
            # below 1 (with its default mesh, 1 1 1, it runs at Gamma only)
            # and symmetry is off
            if len(kpu)>1 or not np.allclose(kpu[0],0.0):
                ri.assign(kpoint_mesh=(-1,-1,-1))
                if 'use_symmetry' not in ri:
                    ri.assign(use_symmetry=0)
                elif ri.use_symmetry!=0:
                    msg = (
                        'RMG reads a list of k-points only with use_symmetry=0.\n'
                        f'Received use_symmetry={ri.use_symmetry} with the k-points of the system.\n'
                        'Remove use_symmetry, or set kpoint_mesh to use an RMG k-point mesh.'
                        )
                    raise ValueError(msg)
                #end if
            #end if
        #end if

        # set wavefunction grid
        if wf_grid_spacing is not None:
            wf_grid = []
            for a in system.structure.axes:
                g = int(np.ceil(np.linalg.norm(a)/wf_grid_spacing))
                wf_grid.append(g)
            #end for
            ri.assign(wavefunction_grid=wf_grid)
        #end if

        if spin_polarized is None and 'noncollinear' not in ri:
            spin_polarized = system.spin_polarized_orbitals()
        elif spin_polarized is None and 'noncollinear' in ri:
            if not ri.noncollinear:
                spin_polarized = system.spin_polarized_orbitals()
            #end if
        #end if

        # set occupations
        has_states = False
        has_states |= 'states_count_and_occupation' in ri
        has_states |= 'states_count_and_occupation_up' in ri and 'states_count_and_occupation_down' in ri
        if not has_states and virtual_frac is not None:
            states_keys = [
                'states_count_and_occupation',
                'states_count_and_occupation_up',
                'states_count_and_occupation_down',
                ]
            for k in states_keys:
                if k in ri:
                    del ri[k]
                #end if
            #end for
            nup,ndn = system.n_up, system.n_down
            nvirt = int(np.ceil(virtual_frac*max(nup,ndn)))
            nptot = max(nup,ndn) + nvirt
            nup_virt = nptot-nup
            ndn_virt = nptot-ndn
            if nup==ndn and not spin_polarized:
                occ_up = f'{nup} 2.0 {nup_virt} 0.0'
                ri.states_count_and_occupation = occ_up
            else:
                occ_up = f'{nup} 1.0 {nup_virt} 0.0'
                occ_dn = f'{ndn} 1.0 {ndn_virt} 0.0'
                ri.states_count_and_occupation_spin_up   = occ_up
                ri.states_count_and_occupation_spin_down = occ_dn
            #end if
        #end if

    #end if

    if spin_polarized is not None and spin_polarized:
        if 'states_count_and_occupation_spin_up' not in ri:
            msg = 'System is spin polarized, but occupations not provided for up and down spins.'
            raise ValueError(msg)
        #end if
    #end if

    return ri
#end def generate_any_rmg_input
