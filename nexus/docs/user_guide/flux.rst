Flux and Eldorado
=================

Nexus supports Flux batch allocations with ``flux batch``, application launch
with ``flux run``, monitoring with ``flux jobs``, and cancellation with
``flux cancel``. 

Machine configuration
---------------------

``nexus.machines.FluxMachine`` implements the scheduler interface.
It owns the scheduler-specific state mapping, launcher options, submission
filenames and quoting, submission error handling, job-ID conversion, queue
monitoring, and cancellation. New Flux machines can inherit these behaviors
without changing ``Supercomputer``'s scheduler dispatch.
``nexus.machines.Eldorado`` specializes it for Sandia's MI300A machine, with
``.output`` and ``.error`` output naming. 

Eldorado, currently the only example of a FluxMachine, is registered as ``eldorado`` with 384 compute nodes, each containing
four MI300As, 96 CPU cores (24 per MI300A), and 512 GiB of memory. Nexus allows
up to 1000 concurrent submitted jobs and imposes no queue or walltime limits;
the scheduler still enforces any site policies. An account/bank is required for every job,
either through ``account`` on the job or a machine default in ``machine_info``.
Nexus writes this as ``#FLUX: --bank=<account>``.

Below is an example nexus block for running on Eldorado, where all the necessary quirks of 
running on this machine is captured in the presub. 

.. code-block:: python

   from nexus import job, settings

   settings(machine='eldorado')

   qmc_job = job(
       account='YOUR_BANK',
       nodes=16,
       threads=21,
       hours=24,
       presub='''
   module reset
   modules=(PrgEnv-amd cray-fftw cray-hdf5-parallel cray-python amd/6.4.3 rocm/6.4.3 cmake/3.29.2)
   for module_name in "${modules[@]}"; do
     if [[ "$module_name" == PrgEnv-* ]]; then
       module swap "PrgEnv-${PE_ENV,,}" "$module_name"
       unset HIP_PATH
     else
       module load "$module_name"
     fi
   done
   export LD_LIBRARY_PATH="${CRAY_LD_LIBRARY_PATH:?}:${LD_LIBRARY_PATH:-}"
   export LIBOMPTARGET_AMDGPU_MAX_ASYNC_COPY_BYTES=0
   if [ ! -d qmc_rocblas ]; then
     mkdir qmc_rocblas
     cp -rs "$ROCM_PATH"/lib/rocblas/library/* qmc_rocblas
     rm -f qmc_rocblas/*-xnack-*
   fi
   export ROCBLAS_TENSILE_LIBPATH="$PWD/qmc_rocblas"
   export HSA_XNACK=1
   ''',
   )

The job example mirrors ``run.flux``'s rank/thread layout. Select modules and
workarounds for your build.
``threads`` sets ``OMP_NUM_THREADS`` after ``presub``. Use ``postsub`` for
commands after the application, or ``template`` for a complete custom script.

Submission and monitoring
-------------------------

Nexus writes ``<job-name>.flux`` and submits it as
``flux batch <job-name>.flux``. The script requests the node count and walltime
without adding batch ``--exclusive``, relying on Eldorado's allocation policy.
On Eldorado, the application
launches with ``flux run -N <nodes> -n <4 * nodes> -x`` by default: one MPI
rank per GPU. No ``-c`` or binding options are added, as all binding is handled internally by mpibind. 
``threads`` only sets ``OMP_NUM_THREADS``; an explicit ``processes_per_node`` overrides the rank
default. The generic ``FluxMachine`` class also supplies ``-c <threads>``.
Output paths, an optional
``queue``, ``account`` (as ``--bank``), and ``constraint`` (as
``--requires``) are included in ``#FLUX:`` directives. Additional batch and
launcher options can be supplied via ``sub_options`` and ``run_options``.
GPU resource/binding options should be supplied explicitly in those options
when required by the site. Slurm-specific fields such as ``qos`` and
``reservation`` are not translated to Flux options.

Flux's printable job IDs are converted to decimal with
``flux job id --to=dec`` so submission, monitoring, and restarted Nexus runs
use consistent IDs. Monitoring uses ``flux jobs --json -a -c 0`` to
include inactive jobs and avoid the default result limit. A failed query or
malformed response raises an error without marking tracked jobs finished.
Inactive or missing jobs finish Nexus's scheduler tracking; this does not
imply application success, which simulation output analysis determines.

