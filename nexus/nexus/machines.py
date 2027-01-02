##################################################################
##  (c) Copyright 2015-  by Jaron T. Krogel                     ##
##################################################################


#====================================================================#
#  machines.py                                                       #
#    Representations of local machine environments including         #
#    workstations and supercomputers and the jobs that will be       #
#    executed on them.                                               #
#                                                                    #
#  Content summary:                                                  #
#    Job                                                             #
#      Class to represent a generic simulation job.                  #
#                                                                    #
#    Machine                                                         #
#      Represents a generic machine.                                 #
#      Base class for specific machine types.                        #
#                                                                    #
#    Workstation                                                     #
#      Represents a workstation with a fixed number of cores.        #
#                                                                    #
#    InteractiveCluster                                              #
#      Represents a supercomputer in interactive mode.               #
#      Similar to a workstation with many cores.                     #
#                                                                    #
#    Supercomputer                                                   #
#      Represents a generic supercomputer with a batch queue.        #
#      Base class for specific supercomputers.                       #
#      See Jaguar, Kraken, Golub, OIC5, Hopper, Edison, BlueWatersXE,#
#        BlueWatersXK, Titan, EOS, Vesta, Cetus, Mira, Lonestar,     #
#        Matisse, Komodo, and Amos                                   #
#                                                                    #
#    cpu_count                                                       #
#      Function to return the number of cores on the local machine.  #
#                                                                    #
#    Options                                                         #
#      Class representing command line options for a simulation job, #
#      including arguments to the simulation executable,             #
#      the run launcher (aprun/mpirun, etc), and the job submitter   #
#      (e.g. qsub).                                                  #
#                                                                    #
#====================================================================#


from __future__ import annotations

import importlib.machinery
import importlib.util
import json
import os
import platform
import subprocess
from copy import deepcopy
from pathlib import Path
from shlex import quote
from socket import gethostname
from subprocess import CalledProcessError, Popen
from types import MappingProxyType, ModuleType
from typing import ClassVar, TYPE_CHECKING

import numpy as np

from .developer import DevBase, NexusError, obj, warn
from .execute import execute
from .nexus_base import NexusCore, nexus_config
from .utilities import path_string

if TYPE_CHECKING:
    from .simulation import Simulation

def our_load_source(modname: str, filename: str) -> ModuleType:
    """" Replacement for the deprecated imp.load_source function"""
    loader = importlib.machinery.SourceFileLoader(modname, filename)
    spec = importlib.util.spec_from_file_location(modname, filename, loader=loader)
    module = importlib.util.module_from_spec(spec)
    # The module is always executed and not cached in sys.modules.
    # Uncomment the following line to cache the module.
    # sys.modules[module.__name__] = module
    loader.exec_module(module)
    return module


def get_cpu_cores() -> int:
    """Get the number of physical CPU cores, defaulting to logical if not available.

    This function makes calls to ``lscpu`` on Linux and ``sysctl`` on MacOS.
    If these commands fail, it will default to :py:func:`os.cpu_count()`, which returns
    the number of logical processors in the system. This may be up to twice as
    much as the number of physical cores.
    """
    n_cores = os.cpu_count() # Set ahead of time so it is never unbound
    try:
        sysname = platform.system()
        match sysname:
            case "Linux":
                query = subprocess.run(
                    ["lscpu", "-p=Core,Socket"],
                    capture_output=True,
                    check=True,
                    )
                output = query.stdout.decode().strip().splitlines()
                # set will automatically remove duplicate entries.
                # Anything that remains is the list of physical cores.
                output = {i for i in output if not i.startswith("#")}
                n_cores = len(output)
            case "Darwin":
                query = subprocess.run(
                    ["sysctl", "-n", "hw.physicalcpu"],
                    capture_output=True,
                    check=True,
                    )
                n_cores = int(query.stdout.decode().strip())
            case _:
                warn(
                   f"Operating system '{sysname}' not recognized by Nexus.\n"
                    "Could not get number of physical CPU cores, defaulting to logical..."
                   )

    except CalledProcessError as err:
        warn(
            "Could not get number of physical CPU cores, defaulting to logical...\n"
           f"Error is:\n{err}"
            )

    return n_cores


class Options(DevBase):
    def __init__(self, **kwargs: object) -> None:
        self.add(**kwargs)
    #end def __init__
    def add(self, **kwargs: object) -> None:
        for k,v in kwargs.items():
            self[k] = v
    #end def add

    def read(self, options: str | list[str] | dict[str, object] | obj) -> None:
        if isinstance(options,(dict,obj)):
            self.add(**options)
        elif isinstance(options,list):
            for o in options:
                if not isinstance(o,str):
                    msg = 'each option must be a string'
                    raise TypeError(msg)
                #end if
                self[str(len(self))] = o
            #end for
        elif isinstance(options,str):
            self[str(len(self))] = options
        else:
            msg = 'invalid type provided to Options'
            raise TypeError(msg)
        #end if
    #end def read

    def write(self) -> str:
        s = ''
        for k in sorted(self.keys()):
            s += ' '+str(self[k])
        #end for
        return s
    #end def write
#end class Options



job_defaults_assign = obj(
    name               = 'jobname',
    type               = None,
    directory          = None,
    subdir             = None,
    app_name           = None, # name of/path to application
    app_command        = None, # command used to launch application
    app_props          = None,
    full_command       = None, # custom command including e.g. mpirun
    outfile            = None,
    errfile            = None,
    env                = None,
    user_env           = True, # import user environment
    presub             = '',   # shell text executed just prior to submission
    postsub            = '',   # shell text executed just after submission
    queue              = None,
    bundled_jobs       = None,
    relative           = False,
    cores              = None, # number of cores for the job
    nodes              = None, # number of nodes for the job
    threads            = 1,    # number of openmp threads for the job
    hyperthreads       = None,
    ppn                = None,
    gpus               = None, # number of gpus per node
    serial             = False, # run job serially, no mpi
    local              = False, # run job locally, no queue submission
    days               = 0,
    hours              = 0,
    minutes            = 0,
    seconds            = 0,
    subfile            = None,
    grains             = None,
    procs              = None,
    processes          = None,
    processes_per_proc = None,
    processes_per_node = None,
    account            = None,
    email              = None,
    constraint         = None, # slurm specific, Cori
    core_spec          = None, # slurm specific, Cori
    switches           = None, # slurm specific, SuperMUC-NG
    alloc_flags        = None, # lsf specific, Summit
    filesystems        = None, # pbs specific
    qos                = None,
    group_list         = None,
    default_cpus_per_task = False, # optionally bypass typical nexus processing for supermucng
    ntasks_per_core    = None,
    cpus_per_task      = None,
    template           = None,
    reservation        = None,
    )

    # these are not assigned directly
job_defaults_nonassign = obj(
    fake               = False,
    app                = None, # name of/path to application
    machine            = None,
    options            = None,
    app_flags          = None,
    app_options        = None,
    run_options        = None,
    sub_options        = None,
    skip_machine       = False,
    )

job_defaults = obj({**job_defaults_assign,**job_defaults_nonassign})

class Job(NexusCore):
    """Describe the resources and execution settings for a Nexus simulation.

    Jobs are normally supplied through the :func:`job` alias when creating a
    simulation.  During simulation initialization, Nexus copies the job,
    assigns simulation-specific paths and output files, supplies an
    application command when needed, and lets the selected machine complete
    the resource and scheduler settings.

    Parameters
    ----------
    name : str, default='jobname'
        Scheduler job name.
    app, app_name : str or pathlib.Path, optional
        Executable name or path.  ``app`` is the usual user-facing alias for
        ``app_name``.  If neither an application nor ``app_command`` is
        supplied, the simulation generator can provide the executable.
    app_command : str, optional
        Complete application command.  When provided, it overrides the
        command normally constructed from the application name and simulation
        input.
    machine : str, optional
        Registered machine name.  If omitted, the machine selected through
        :func:`settings` is used.
    cores : int, optional
        Total CPU cores to request.  On workstations this determines the MPI
        rank count; on batch machines it is converted to a node request when
        necessary.
    nodes : int, optional
        Number of whole nodes to request on a batch machine.  The machine
        derives remaining resource quantities from its node definition.
    threads : int, default=1
        OpenMP threads per process.  Nexus sets ``OMP_NUM_THREADS`` and,
        where possible, derives the MPI process count from ``cores`` and this
        value.
    processes : int, optional
        Total MPI process count.  On supercomputers this is normally a
        derived value: ``nodes * processes_per_node`` when
        ``processes_per_node`` is supplied, or ``floor(cores / threads)``
        otherwise.  Prefer ``cores``, ``nodes``, ``threads``, and, when a
        manual layout is needed, ``processes_per_node`` over setting this
        field directly.
    processes_per_node : int, optional
        MPI processes (ranks) per allocated node.  This is the primary
        process-layout override for batch machines.  When provided, a
        supercomputer sets ``processes`` to ``nodes * processes_per_node``;
        otherwise it derives the per-node rank count from the requested cores
        and threads.  Choose a value for which
        ``processes_per_node * threads`` fits the available cores on each
        node, and follow any machine-specific CPU or GPU limits.  Scheduler
        headers and launchers commonly use it as ``--ntasks-per-node``,
        ``-N``, ``--ppn``, or an equivalent option.
    processes_per_proc : int, optional
        MPI processes per physical processor package (typically a socket).
        Nexus derives this as ``processes / (nodes * procs_per_node)`` only
        when the division is exact; otherwise the value is ``None``.  It is
        primarily an output describing the finalized layout.  Some ``aprun``
        machine classes use the derived value for their ``-S`` launcher
        option, so it should generally not be set directly.
    ppn : int, optional
        Machine-specific processes- or cores-per-node setting.  The generic
        supercomputer path defaults it to the machine's ``cores_per_node``;
        consult the selected machine class before overriding it.
    serial : bool, default=False
        Run without an MPI launcher when there is one process.  Threaded
        serial jobs can still use ``threads`` greater than one.
    local : bool, default=False
        Execute locally instead of submitting to the machine queue.  This is
        independent of ``serial``.
    hours, minutes, seconds, days : int, default=0
        Requested walltime.  Values are normalized before a machine writes
        its scheduler-specific time format.
    queue : str, optional
        Queue or scheduler partition.
    account : str, optional
        Allocation or project account.  Required by machines whose
        ``requires_account`` setting is true.
    qos, constraint, reservation, filesystems : str, optional
        Scheduler- or machine-specific resource fields.
    gpus : int, optional
        GPU request, interpreted according to the selected machine's
        conventions.
    outfile, errfile, subfile : str or pathlib.Path, optional
        Standard-output, standard-error, and submission-file names.
    directory, subdir : str or pathlib.Path, optional
        Local run and submission directories.
    env : mapping, optional
        Environment variables for the job.  Supercomputers write these as
        exports in the submission file; workstations pass them to the local
        process environment.
    presub, postsub : str, default=''
        Shell text placed immediately before or after the run command.
    app_options, app_flags : str, sequence of str, or mapping, optional
        Options appended after the application command.  ``app_flags`` is an
        alias for ``app_options``.
    run_options, options : str, sequence of str, or mapping, optional
        Options appended after the machine launcher.  ``options`` is an alias
        for ``run_options``.
    sub_options : str, sequence of str, or mapping, optional
        Options appended after the scheduler submission launcher.
    full_command : str, optional
        Complete run command.  When set, Nexus does not construct a launcher
        and application command.
    template : str, optional
        Complete submission-file text.  When set, Nexus writes this text
        instead of generating a scheduler header and run command.
    user_env : bool, default=True
        Request that scheduler submission preserve the user environment when
        the machine supports that control.
    skip_machine : bool, default=False
        Bypass machine processing.  Intended for tests and narrowly scoped
        debugging rather than normal user scripts.

    Attributes
    ----------
    init_info : obj
        Copy of the keyword arguments supplied at construction, before
        defaults and aliases are resolved.
    machine : str or None
        Name of the selected registered machine.
    name, app_name, app_command : str or None
        Scheduler name, application name, and finalized application command.
    directory, subdir, abs_dir, abs_subdir : str or None
        Requested and resolved local and submission directories.  The
        ``abs_*`` attributes are assigned during simulation initialization.
    outfile, errfile, subfile : str or None
        Standard-output, standard-error, and submission file names.
    app_props : list
        Application properties supplied by the simulation or user.
    full_command, template : str or None
        User-provided complete run command or submission-file text.
    presub, postsub : str
        Shell text written immediately before or after the run command.
    bundled_jobs, relative : sequence of Job or None, bool
        Optional bundled jobs and whether their commands use relative paths.
    cores, nodes, threads : int or None
        Requested or finalized total CPU cores, node count, and OpenMP threads
        per process.
    processes, processes_per_node, processes_per_proc : int or None
        Finalized total MPI ranks and their node- and processor-package-level
        decomposition.
    procs, grains, tot_cores, ppn : int or None
        Machine-derived processor-package count, allocation granularity,
        allocated core capacity, and machine-specific per-node setting.
    app_options, run_options, sub_options : Options
        Options appended to the application command, run launcher, and
        submission launcher, respectively.
    env : dict or None
        Final environment variables for the job, including
        ``OMP_NUM_THREADS`` after machine processing.
    queue, account, qos, constraint, reservation, filesystems : str or None
        Scheduler and machine-specific allocation settings.
    gpus, cpus_per_task, ntasks_per_core : int or None
        Optional accelerator and scheduler resource settings.
    days, hours, minutes, seconds : int
        Normalized walltime components.
    serial, local, user_env : bool
        Execution and environment-preservation controls.
    batch_mode : bool
        Whether the selected machine is currently running in batch mode.
    internal_id, system_id : int or str or None
        Nexus-assigned job identifier and scheduler-assigned identifier.
    status : int
        Current lifecycle state, one of the values in ``Job.states``.
    submitted, finished, successful, crashed, overtime : bool
        Submission and completion-status flags.
    fake_job, user_app_command : bool
        Flags indicating a fake job and whether ``app_command`` was provided
        directly by the user.

    Notes
    -----
    The selected machine validates and finalizes resource layout, launcher
    options, and scheduler headers.  Machine-specific classes can assign
    defaults for fields such as ``queue`` or ``constraint`` and can interpret
    GPU and scheduler options differently.  Reusable ``Job`` objects are
    safe as simulation templates because Nexus copies them during simulation
    creation.

    Examples
    --------
    A workstation MPI job can specify only the required resources and
    application.

    >>> job(cores=16, app='pw.x')

    A hybrid MPI/OpenMP batch job can request nodes, threads, walltime, and
    scheduler metadata.

    >>> job(machine='frontier', account='ABC123', nodes=2, threads=4,
    ...     hours=1, app='qmcpack')
    """

    machine = None #default machine if none is specified in settings

    states = obj(
        none      = 0,
        waiting   = 1,
        submitted = 2,
        running   = 3,
        finished  = 4
        )
    state_names = obj({v:k for k,v in states.items()})

    job_count = 0


    @staticmethod
    def restore_default_settings() -> None:
        Job.machine = None
    #end def restore_default_settings


    @staticmethod
    def generate_jobid() -> int:
        Job.job_count += 1
        return Job.job_count
    #end def generate_jobid


    @classmethod
    def zero_time(cls) -> obj:
        time = obj(days=0,hours=0,minutes=0,seconds=0)
        return time
    #end def zero_time

    def __init__(self, **kwargs: object) -> None:
        # guard against invalid keys
        invalid = set(kwargs.keys())-set(job_defaults.keys())
        if len(invalid)>0:
            msg = (
                'Invalid job arguments provided.\n'
                f'Invalid arguments: {sorted(invalid)}\n'
                f'Valid options are: {list(job_defaults.keys())}'
                )
            raise ValueError(msg)
        # rewrap keyword arguments
        kw = obj(**kwargs)
        # Ensure no pathlib.Path objects are stored
        path_arguments = (
            "directory",
            "subdir",
            "outfile",
            "errfile",
            "subfile",
            )
        for arg in path_arguments:
            if arg in kw:
                kw[arg] = path_string(kw[arg])

        # Theoretically a bash alias can have invalid filename characters,
        # so we treat app_name with some more special logic.
        if "app_name" in kw:
            if isinstance(kw.app_name, Path):
                kw.app_name = path_string(kw.app_name)
            elif not isinstance(kw.app_name, str):
                msg = "app_name must be a str or Path object!"
                raise TypeError(msg)

        # save information used to initialize job object
        self.init_info = deepcopy(kw)

        # set defaults
        for k,v in job_defaults.items():
            if k not in kw:
                kw[k] = v

        # extract keywords not assigned
        app          = kw.pop('app')
        machine      = kw.pop('machine')
        options      = kw.pop('options')
        app_flags    = kw.pop('app_flags')
        app_options  = kw.pop('app_options')
        run_options  = kw.pop('run_options')
        sub_options  = kw.pop('sub_options')
        env          = kw.pop('env')
        fake         = kw.pop('fake')
        skip_machine = kw.pop('skip_machine')

        # assign keywords
        self.update(**kw)

        # assign fake job
        self.fake_job           = fake

        # check template
        if self.template is not None and not isinstance(self.template,str):
            msg = (
                'template must be a string\n'
                f'Received type: {self.template.__class__.__name__}'
                )
            raise TypeError(msg)
        #end if

        # initialize other internal variables
        self.app_options        = Options()
        self.run_options        = Options()
        self.sub_options        = Options()
        self.env                = None
        self.internal_id        = None
        self.system_id          = None
        self.tot_cores          = None
        self.identifier         = None
        self.submitted          = False
        self.status             = self.states.none
        self.crashed            = False
        self.overtime           = False
        self.successful         = False
        self.finished           = False

        self.user_app_command = self.app_command is not None

        if app is not None:
            self.app_name = app
        #end if
        if app_options is not None:
            self.app_options.read(app_options)
        #end if
        if run_options is not None:
            self.run_options.read(run_options)
        #end if
        if sub_options is not None:
            self.sub_options.read(sub_options)
        #end if
        if app_flags is not None:
            self.app_options.read(app_flags)
        #end if
        if options is not None:
            self.run_options.read(options)
        #end if

        if self.app_props is None:
            self.app_props = []
        #end if

        if self.serial:
            self.cores = 1
            self.nodes = None
        #end if

        if skip_machine:
            self.machine = machine
        else:
            if machine is not None:
                self.machine = machine
            #end if
            if env is not None:
                self.set_environment(**env)
            #end if
            #check that the machine exists and have it complete the job info
            self.process()

            machine = self.get_machine()
            self.batch_mode = machine.in_batch_mode()

            if self.bundled_jobs is not None and not machine.batch_capable:
                msg = f'running batched/bundled jobs on {machine.name} is either not possible or not yet implemented, sorry.'
                raise NotImplementedError(msg)
            #end if
        #end if

        self.normalize_time()

    #end def __init__

    def get_machine(self) -> Machine:
        return Machine.get(self.machine)
    #end def get_machine

    def process(self, machine: Machine | None = None) -> None:
        if self.template is not None:
            return
        #end if
        if machine is None:
            machine = self.get_machine()
        #end if
        machine.process_job(self)
    #end def process


    # test needed
    def process_options(self, machine: Machine | None = None) -> None:
        if self.template is not None:
            return
        #end if
        if machine is None:
            machine = self.get_machine()
        #end if
        machine.process_job_options(self)
    #end def process_options


    # test needed
    def initialize(self, sim: Simulation) -> None:
        self.set_id()
        self.identifier = sim.identifier
        machine = self.get_machine()
        if machine.prefixed_output:
            sim.outfile = sim.identifier + machine.outfile_extension
            sim.errfile = sim.identifier + machine.errfile_extension
        #end if
        if self.directory is None:
            self.directory = sim.locdir
            self.abs_dir   = os.path.abspath(sim.locdir)
        elif self.abs_dir is None:
            self.abs_dir = os.path.abspath(self.directory)
        #end if
        if self.subdir is None:
            if machine.local_directory is not None:
                self.subdir = os.path.join(machine.local_directory,nexus_config.runs,sim.path)
                self.abs_subdir = self.subdir
            else:
                self.subdir = self.directory
                self.abs_subdir = self.abs_dir
            #end if
        #end if
        if self.app_name is None:
            app_name = sim.app_name
        else:
            app_name = self.app_name
        #end if
        if app_name is not None and '/' not in app_name:
            ads = machine.app_directories
            ad  = machine.app_directory
            new_app_name = None
            if ads is not None and self.app_name in ads:
                new_app_name = os.path.join(ads[self.app_name],app_name)
            elif ad is not None:
                new_app_name = os.path.join(ad,app_name)
            #end if
            if new_app_name is not None:
                self.app_name = new_app_name
            #end if
        #end if
        sim.set_app_name(app_name)
        self.update(
            name    = sim.identifier,
            simid   = sim.simid,
            outfile = sim.outfile,
            errfile = sim.errfile
            )
        if self.app_command is None:
            self.app_command = sim.app_command()
        #end if
        if self.app_props is None:
            self.app_props   = list(sim.app_props)
        #end if
        # ensure job is processed properly by this initialization stage
        self.process()
    #end def initialize


    # test needed
    def renew_app_command(self, sim: Simulation) -> None:
        if not self.user_app_command:
            self.app_command = sim.app_command()
        #end if
    #end def renew_app_command


    def set_id(self) -> None:
        self.internal_id = Job.generate_jobid()
    #end def set_id


    # remove?
    def set_processes(self) -> None:
        if self.processes is None:
            msg = 'processes should have been set before now\ncontact the developers and have them fix this'
            raise NexusError(msg)
            self.processes = int(np.ceil(float(self.cores)/self.threads))
        #end if
    #end def set_processes


    def set_environment(
        self,
        *,
        limited_env : bool = False,
        clear_env   : bool = False,
        **env       : int | str,
        ) -> None:
        machine = self.get_machine()
        if isinstance(machine,Supercomputer):
            limited_env = True
        #end if
        if self.env is None:
            self.env = os.environ.copy()
            if limited_env:
                self.env.clear()
            #end if
        #end if
        if clear_env:
            self.env.clear()
        #end if
        for n,v in env.items():
            self.env[n]=str(v)
        #end for
    #end def set_environment


    def divert_out_err(self) -> None:
        self.identifier += '_divert'
    #end def divert_out_err


    def get_time(self) -> obj:
        time = obj(
            days    = self.days,
            hours   = self.hours,
            minutes = self.minutes,
            seconds = self.seconds
            )
        return time
    #end def get_time


    def max_time(self, time: obj) -> obj:
        t  = time.seconds + 60*(time.minutes+60*(time.hours+24*time.days))
        ts = self.seconds + 60*(self.minutes+60*(self.hours+24*self.days))
        if ts>t:
            time.days    = self.days
            time.hours   = self.hours
            time.minutes = self.minutes
            time.seconds = self.seconds
        #end if
        return time
    #end def max_time


    def serial_only(self) -> bool:
        return 'serial' in self.app_props and len(self.app_props)==1
    #end if


    # remove?
    def determine_end_status(self, status: int) -> None:
        if not nexus_config.generate_only:
            self.successful = False # not really implemented yet
        #end if
    #end def determine_end_status


    # test needed
    def write(
        self,
        *,
        file : bool = False,
        ) -> str:
        machine = self.get_machine()
        return machine.write_job(self,file=file)
    #end def write


    # test needed
    def submit(self) -> None:
        machine = self.get_machine()
        machine.add_job(self)
        self.submitted = True
    #end def submit


    # test needed
    def reenter_queue(self) -> None:
        machine = self.get_machine()
        machine.requeue_job(self)
    #end def reenter_queue


    def run_command(
        self,
        launcher : str | None = None,
        *,
        redirect : bool       = False,
        serial   : bool       = False,
        ) -> str:
        if self.template is not None:
            return ''
        #end if
        machine = self.get_machine()
        if launcher is None:
            launcher = machine.app_launcher
        #end if
        c = ''
        if self.bundled_jobs is None:
            if self.full_command is not None:
                c = self.full_command
            else:
                if self.app_command is None:
                    msg = 'app_command has not been provided'
                    raise ValueError(msg)
                #end if
                if launcher=='runjob':
                    separator = ' : '
                else:
                    separator = ' '
                #end if
                if self.serial and self.processes==1:
                    c = ''
                else:
                    c = launcher + self.run_options.write() + separator
                #end if
                c+=self.app_command+self.app_options.write()
                if redirect:
                    c+=' >'+self.outfile+' 2>'+self.errfile
                    if not serial:
                        c+='&'
                    #end if
                elif machine.redirect_output and self.outfile is not None:
                    c+=' >'+self.outfile+' 2>'+self.errfile
                #end if
            #end if
        elif machine.special_bundling:
            c+='\n'
            c+=machine.specialized_bundle_commands(self,launcher,serial)
        elif self.relative:
            cdir = self.abs_subdir
            c+='\n'
            for job in self.bundled_jobs:
                c+='\ncd '+os.path.relpath(job.abs_subdir,cdir)+'\n'
                c+=job.run_command(launcher,redirect=True,serial=serial)+'\n'
                cdir = job.abs_subdir
            #end for
            c+='\nwait\n'
        else:
            c+='\n'
            for job in self.bundled_jobs:
                c+='\ncd '+job.abs_subdir+'\n'
                c+=job.run_command(launcher,redirect=True,serial=serial)+'\n'
            #end for
            c+='\nwait\n'
        #end if
        return c
    #end def run_command


    def pbs_walltime(self) -> str:
        walltime=\
            str(int(self.hours   )).zfill(2)+':'\
            +str(int(self.minutes)).zfill(2)+':'\
            +str(int(self.seconds)).zfill(2)
        if self.days!=0:
            walltime = str(self.days)+':'+walltime
        #end if
        return walltime
    #end def pbs_walltime


    def sbatch_walltime(self) -> str:
        walltime=\
            str(int(24*self.days+self.hours)).zfill(2)+':'\
            +str(int(self.minutes)).zfill(2)+':'\
            +str(int(self.seconds)).zfill(2)
        return walltime
    #end def sbatch_walltime


    def ll_walltime(self) -> str:
        walltime=\
            str(int(24*self.days+self.hours)).zfill(2)+':'\
            +str(int(self.minutes)).zfill(2)+':'\
            +str(int(self.seconds)).zfill(2)
        return walltime
    #end def ll_walltime


    def lsf_walltime(self) -> str:
        walltime=\
            str(int(24*self.days+self.hours)).zfill(2)+':'\
            +str(int(self.minutes)).zfill(2)
        return walltime
    #end def lsf_walltime


    def normalize_time(self) -> None:
        t = self.total_seconds()
        d = int(t/(24*3600))
        t -= d*24*3600
        h = int(t/3600)
        t -= h*3600
        m = int(t/60)
        t -= m*60
        s = int(t)
        self.days    = d
        self.hours   = h
        self.minutes = m
        self.seconds = s
    #end def normalize_time


    def total_seconds(self) -> int:
        return self.seconds+60*(self.minutes+60*(self.hours+24*self.days))
    #end def total_seconds


    def total_minutes(self) -> int:
        return int(self.total_seconds()/60)
    #end def total_minutes


    def total_hours(self) -> int:
        return int(self.total_seconds()/3600)
    #end def total_hours


    def total_days(self) -> int:
        return int(self.total_seconds()/(24*3600))
    #end def total_days


    def clone(self) -> Job:
        job = deepcopy(self)
        job.set_id()
        return job
    #end def clone


    def serial_clone(self) -> Job:
        kw = deepcopy(self.init_info)
        kw.serial=True
        return Job(**kw)
    #end def serial_clone


    def split_nodes(self, n: int) -> tuple[Job, Job]:
        run_options = self.run_options
        if not isinstance(n,int):
            msg = (
                'cannot split job by nodes\n'
                'requested split value must be an integer\n'
                f'received type: {n.__class__.__name__}\n'
                f'with value: {n}'
                )
            raise TypeError(msg)
        elif n<1 or n>=self.nodes:
            msg = (
                'cannot split job by nodes\n'
                f'requested split must be in the range [1,{self.nodes})\n'
                f'requested split: {n}'
                )
            raise ValueError(msg)
        #end if
        m = self.get_machine()
        if m.app_launcher=='srun':
            msg = f'splitting jobs by nodes is not currently supported on machine "{m.name}" (SLURM)'
            raise NotImplementedError(msg)
        #end if
        job1 = self.clone()
        job2 = self.clone()
        job1.nodes = n
        job2.nodes = self.nodes - n
        m.process_job(job1)
        m.process_job(job2)
        return job1,job2
    #end def split_nodes
#end class Job




class Machine(NexusCore):

    machines: ClassVar[dict] = dict()

    modes = obj(
        none        = 0,
        interactive = 1,
        batch       = 2
        )
    mode = modes.none

    batch_capable       = False
    requires_account    = False
    executable_subfile  = False
    redirect_output     = False
    query_with_username = False
    special_bundling    = False

    prefixed_output    = False
    outfile_extension  = None
    errfile_extension  = None

    allow_warnings = True
    queue_configs = None

    @staticmethod
    def get_hostname() -> str:
        hostname = gethostname()
        if '.' in hostname:
            machine_name = hostname.split('.')[0]
        else:
            machine_name = hostname
        #end if
        return machine_name.lower()
    #end def get_hostname


    @staticmethod
    def exists(machine_name: str) -> bool:
        return machine_name in Machine.machines
    #end def exists

    @staticmethod
    def is_unique(machine: Machine) -> bool:
        return id(machine)==id(Machine.machines[machine.name])
    #end def is_unique


    @staticmethod
    def add(machine: Machine) -> None:
        if not isinstance(machine,Machine):
            msg = 'attempted to add non-machine instance'
            raise TypeError(msg)
        #end if
        if 'name' not in machine:
            msg = 'attempted to add a machine without a name'
            raise ValueError(msg)
        #end if
        name = machine.name
        if name not in Machine.machines:
            Machine.machines[name] = machine
        else:
            msg = f'attempted to create machine {name}, but it already exists'
            raise RuntimeError(msg)
        #end if
    #end def add

    @staticmethod
    def get(machine_name: str) -> Machine:
        if isinstance(machine_name,str):
            machine_name = machine_name.lower()
        else:
            msg = 'machine name must be a string, you provided a '+machine_name.__class__.__name__
            raise TypeError(msg)
        #end if
        if Machine.exists(machine_name):
            machine = Machine.machines[machine_name]
        else:
            machs = sorted(Machine.machines.keys())
            msg = (
                'attempted to get machine '+machine_name+', but it is unknown\n'
                'known options are '+str(machs)
                )
            raise KeyError(msg)
        #end if
        return machine
    #end def get

    def warn(self, *args: str, **kwargs: object) -> None:
        if Machine.allow_warnings:
            NexusCore.warn(self,*args,**kwargs)
        #end if
    #end def warn


    def validate(self) -> None:
        if Machine.exists(self.name):
            if not Machine.is_unique(self):
                msg = (
                    'duplicate instance of machine '+self.name+' encountered\n'
                    '  this is either a developer error, or you have created a duplicate machine'
                    )
                raise NexusError(msg)
            #end if
        else:
            msg = f'machine {self.name} id {id(self)} was created without calling Machine.__init__() and is therefore invalid'
            raise NexusError(msg)
        #end if
    #end def validate


    def in_batch_mode(self) -> bool:
        return self.mode==self.modes.batch
    #end def in_batch_mode

    def query_queue(self) -> obj | None:
        raise NotImplementedError
    #end def query_queue
    def submit_jobs(self) -> None:
        raise NotImplementedError
    #end def submit_jobs

    # update all job information, must be idempotent
    def process_job(self, job: Job) -> None:
        raise NotImplementedError
    #end def process_job
    def process_job_options(self, job: Job) -> None:
        raise NotImplementedError
    #end def process_job_options
    def write_job(
        self,
        job  : Job,
        *,
        file : bool = False,
        ) -> str:
        raise NotImplementedError
    #end def write_job
    def submit_job(self, job: Job) -> None:
        raise NotImplementedError
    #end def submit_job
    def specialized_bundle_commands(
        self,
        job      : Job,
        launcher : str,
        serial   : bool,
        ) -> str:
        raise NotImplementedError
    #end def specialized_bundle_commands

    def __init__(self, name: str, queue_size: int = 0) -> None:
        # deferred type change for Machine.machines (protects testing)
        if isinstance(Machine.machines,dict):
            Machine.machines = obj(**Machine.machines)

        self.name = name
        self.queue_size = queue_size
        self.processes = obj()
        self.jobs = obj()
        self.waiting = set()
        self.running = set()
        self.finished= set()

        #user defined variables
        self.account         = None
        self.user            = None
        self.local_directory = None
        self.app_directory   = None
        self.app_directories = None

        if not isinstance(name,str):
            msg = (
                'machine name must be a string\n'
                'you provided '+str(name)
                )
            raise TypeError(msg)
        #end if

        Machine.add(self)
    #end def __init__


    def restore_default_settings(self) -> None:
        self.account         = None
        self.user            = None
        self.local_directory = None
        self.app_directory   = None
        self.app_directories = None
    #end def restore_default_settings


    def add_job(self, job: Job) -> None:
        if isinstance(job,Job):
            if job.template is None:
                self.process_job(job)
            #end if
            self.write_job(job)
            jid = job.internal_id
            self.jobs[jid] = job
            job.status = job.states.waiting
            self.waiting.add(jid)
            #self.write_job_states('add_job')
        else:
            msg = 'add_job received non-Job instance '+job.__class__.__name__
            raise TypeError(msg)
        #end if
    #end def add_job


    def requeue_job(self, job: Job) -> None:
        pass
    #end def requeue_job


    allowed_user_info = frozenset({'account','local_directory','app_directory','app_directories'})
    def incorporate_user_info(
        self,
        infoin : dict[str, object] | obj,
        ) -> None:
        info = obj(**infoin)
        vars = set(info.keys())
        invalid = vars-self.allowed_user_info
        if len(invalid)>0:
            msg = (
                'invalid inputs encountered in incorporate_user_info\n'
                f'allowed inputs: {list(self.allowed_user_info)}\n'
                f'  invalid inputs: {list(invalid)}'
                )
            raise ValueError(msg)
        #end if
        if 'app_directories' in info:
            ad = info.app_directories
            if not isinstance(ad,dict) and not isinstance(ad,obj):
                msg = (
                    'app_directories must be of type dict or obj\n'
                    'you provided '+ad.__class__.__name__
                    )
                raise TypeError(msg)
            #end if
        #end if
        for k,v in info.items():
            self[k] = v
    #end def incorporate_user_info
#end class Machine




class Workstation(Machine):

    mode = Machine.modes.interactive

    batch_capable = False

    def __init__(
        self,
        name                : int | str  = 'workstation',
        cores               : int | None = None,
        app_launcher        : str        = 'mpirun',
        process_granularity : int        = 1,
        ) -> None:
        Machine.__init__(self,name)
        self.app_launcher = app_launcher
        if cores is None:
            self.cores = get_cpu_cores()
        else:
            self.cores = cores
        #end if
        self.queue_size = cores
        self.process_granularity = process_granularity
    #end def __init__


    def process_job(self, job: Job) -> None:
        if job.serial_only():
            job.cores=1
        elif job.cores is None:
            if job.processes is not None:
                job.cores = job.processes*job.threads
            else:
                job.cores = self.cores
            #end if
        #end if
        job.processes = max(1,int(np.floor(float(job.cores)/job.threads)))
        grains = int(np.ceil(float(job.cores)/self.process_granularity))
        if abs(grains-1-float(job.cores)/self.process_granularity)<1e-6:
            grains-=1
        #end if
        job.grains = grains
        job.cores = grains*self.process_granularity

        self.process_job_options(job)
    #end def process_job


    def process_job_options(self, job: Job) -> None:
        job.run_options.add(np='-np '+str(job.processes))
    #end def process_job_options


    def write_job_states(self, title: str = '') -> None:
        self.nxs_print(title,n=2)
        n=3
        self.nxs_print(f'{self.__class__.__name__} {self.name} {id(self)} job states',n=n )
        self.nxs_print('processes',n=n+1)
        for process in self.processes:
            job = process.job
            self.nxs_print(f'{job.internal_id:>4} {job.name:>10} {job.simid:>4} {job.directory}',n=n+2)
        #end for
        self.nxs_print('jobs',n=n+1)
        jobids = list(self.jobs.keys())
        jobids.sort()
        for jobid in jobids:
            job = self.jobs[jobid]
            self.nxs_print(f'{job.internal_id:>4} {job.name:>10} {job.simid:>4} {job.directory}',n=n+2)
        #end for
        self.nxs_print('waiting',n=n+1)
        jobids = list(self.waiting)
        jobids.sort()
        for jobid in jobids:
            job = self.jobs[jobid]
            self.nxs_print(f'{job.internal_id:>4} {job.name:>10} {job.simid:>4} {job.directory}',n=n+2)
        #end for
        self.nxs_print('running',n=n+1)
        jobids = list(self.running)
        jobids.sort()
        for jobid in jobids:
            job = self.jobs[jobid]
            self.nxs_print(f'{job.internal_id:>4} {job.name:>10} {job.simid:>4} {job.directory}',n=n+2)
        #end for
        self.nxs_print('finished',n=n+1)
        jobids = list(self.finished)
        jobids.sort()
        for jobid in jobids:
            job = self.jobs[jobid]
            self.nxs_print(f'{job.internal_id:>4} {job.name:>10} {job.simid:>4} {job.directory}',n=n+2)
        #end for
        self.nxs_print('end job states',n=1)
    #end def write_job_states


    def query_queue(self) -> None:
        #self.write_job_states('query queue')
        self.validate()
        done = []
        for pid,process in self.processes.items():
            if nexus_config.generate_only or not nexus_config.monitor:
                qpid,status = pid,0
            else:
                qpid,status = os.waitpid(pid,os.WNOHANG)
            #end if
            if pid==qpid:
                job = process.job
                job.status = job.states.finished
                job.finished = True
                job.determine_end_status(status)
                iid = job.internal_id
                self.running.remove(iid)
                self.finished.add(iid)
                done.append(pid)
                if not nexus_config.generate_only:
                    job.out.close()
                    job.err.close()
                #end if
            #end if
        #end for
        for pid in done:
            del self.processes[pid]
        #end for
    #end def query_queue


    def submit_jobs(self) -> None:
        cores_used = 0
        for process in self.processes.values():
            cores_used += process.job.cores
        #end for
        cores_available = self.cores-cores_used

        core_req = []
        job_req  = []
        for iid in self.waiting:
            job = self.jobs[iid]
            job_req.append(job)
            core_req.append(job.cores)
        #end for
        core_req = np.array(core_req,dtype=int)

        # The following line does not work correctly under Numpy 1.10 or greater.
        # It should create an ndarray of Job objects from a list of Job objects.
        # Instead it creates nested ndarray's with inner type of bool
        #job_req  = np.array(job_req ,dtype=object)

        job_req_tmp = job_req
        job_req  = np.empty(len(job_req_tmp) ,dtype=object)
        for idx,job in enumerate(job_req_tmp):
            job_req[idx] = job
        #end for

        order    = core_req.argsort()
        job_req  = job_req[order]

        for job in job_req:
            if job.cores>self.cores and not nexus_config.generate_only:
                msg = (
                    'job '+str(job.internal_id)+' is too large to run on this machine\n'
                    'cores requested: '+str(job.cores)+'\n'
                    'machine cores: '+str(self.cores)
                    )
                raise ValueError(msg)
            #end if
            if job.cores<=cores_available:
                iid = job.internal_id
                self.waiting.remove(iid)
                self.running.add(iid)
                self.submit_job(job)
                cores_available-=job.cores
            elif job.cores>self.cores:
                msg = (
                    'job requested more cores than are present on '+self.name+'\n'
                    f'cores requested: {job.cores}\n'
                    f'cores present: {self.cores}'
                    )
                raise ValueError(msg)
            else:
                break
            #end if
        #end for
    #end def submit_jobs


    def job_command(self, job: Job, pad: str | None = None) -> str:
        command = 'export OMP_NUM_THREADS='+str(job.threads)+'\n'
        if len(job.presub)>0:
            command += job.presub+'\n'
        #end if
        if job.serial is not None:
            command += job.run_command(self.app_launcher,serial=job.serial)
        else:
            command += job.run_command(self.app_launcher)
        #end if
        if len(job.postsub)>0:
            command += job.postsub+'\n'
        #end if
        if pad is not None:
            command = ('\n'+command).replace('\n','\n  '+pad)
        #end if
        return command
    #end def job_command


    def write_job(
        self,
        job  : Job,
        *,
        file : bool = False,
        ) -> str:
        c = self.job_command(job)
        return c
    #end def write_job


    def requeue_job(self, job: Job) -> None:
        if isinstance(job,Job):
            jid = job.internal_id
            self.process_job(job)
            self.jobs[jid] = job
            job.status = job.states.waiting
            self.waiting.add(jid)
        else:
            msg = 'requeue_job received non-Job instance '+type(job).__name__
            raise TypeError(msg)
        #end if
    #end def requeue_job


    def submit_job(self, job: Job) -> None:
        pad = self.enter(job.directory,msg=f"(Sim #{job.simid})")
        command = self.job_command(job,pad=pad)
        job.status = job.states.running
        process = obj()
        process.job = job
        if nexus_config.generate_only:
            self.nxs_print(pad+'Would have executed:\n'+command.strip("\n"))
            job.system_id = job.internal_id
        else:
            if nexus_config.monitor:
                self.nxs_print(pad+'Executing:\n'+command.strip("\n"))
                job.out = open(job.outfile,'w')
                job.err = open(job.errfile,'w')
                p = Popen(command,env=job.env,stdout=job.out,stderr=job.err,shell=True)
                process.popen = p
                job.system_id = p.pid
            else:
                command+=' >'+job.outfile+' 2>'+job.errfile+'&'
                self.nxs_print(pad+'Executing:\n'+command.strip("\n"))
                os.system(command)
                job.system_id = job.internal_id
            #end if
        #end if
        self.processes[job.system_id] = process
        self.leave()
    #end def submit_job
#end class Workstation




# test needed
class InteractiveCluster(Workstation):
    def __init__(
        self,
        *args    : Supercomputer | str | int | float,
        **kwargs : str | int | float,
        ) -> None:
        if len(args)==0 or not isinstance(args[0],Supercomputer):
            self.init_from_args(*args,**kwargs)
        else:
            super = args[0]
            cores = args[1]
            self.init_from_supercomputer(super,cores)
        #end if
        Machine.__init__(self,self.name,self.queue_size)
    #end def __init__

    def init_from_args(
        self,
        name                : str          = 'icluster',
        nodes               : int | None   = None,
        procs_per_node      : int | None   = None,
        cores_per_proc      : int | None   = None,
        process_granularity : int | None   = None,
        ram_per_node        : float | None = None,
        app_launcher        : str | None   = None,
        ) -> None:
        self.name           = name
        self.nodes          = nodes
        self.procs_per_node = procs_per_node
        self.cores_per_proc = cores_per_proc
        self.process_granularity = process_granularity
        self.ram_per_node   = ram_per_node
        self.app_launcher   = app_launcher

        self.cores_per_node = self.cores_per_proc*self.procs_per_node
        if process_granularity is None:
            self.process_granularity = self.cores_per_node
        #end if

        self.procs = self.procs_per_node*self.nodes
        self.cores = self.cores_per_proc*self.procs
        self.ram   = self.ram_per_node*self.nodes

        self.queue_size = self.cores
    #end def init_from_args

    def init_from_supercomputer(
        self,
        super : Supercomputer,
        cores : int,
        ) -> None:
        nodes = cores//super.cores_per_node
        if cores-nodes*super.cores_per_node!=0:
            msg = (
                'interactive cores corresponds to a fractional number of nodes\n'
                '  cores '+str(cores)+'\n'
                '  cores per node '+str(super.cores_per_node)
                )
            raise ValueError(msg)
        #end if
        self.init_from_args(super.name+'_interactive',nodes,super.procs_per_node,
                            super.cores_per_proc,super.cores_per_node,
                            super.ram_per_node,super.app_launcher)
    #end def init_from_supercomputer


    def process_job(self, job: Job) -> None:
        job.cores = min(job.cores,self.cores)

        Workstation.process_job(self,job)

        job.nodes = job.grains
        job.procs = job.nodes*self.procs_per_node

        if np.mod(job.processes,job.nodes)!=0:
            job.processes_per_node = None
        else:
            job.processes_per_node = job.processes//job.nodes
        #end if

        if np.mod(job.processes,job.procs)!=0:
            job.processes_per_proc = None
        else:
            job.processes_per_proc = job.processes//job.procs
        #end if
    #end def process_job
#end class InteractiveCluster




class Supercomputer(Machine):
    mode = Machine.modes.batch
    name = 'supercomputer'

    batch_capable = False #only set to true for specific machines

    aprun_options = frozenset({'n','d'})

    required_inputs = (
        'nodes',
        'procs_per_node',
        'cores_per_proc',
        'ram_per_node',
        'queue_size',
        'app_launcher',
        'sub_launcher',
        'queue_querier',
        'job_remover'
        )
    def __init__(
        self,
        nodes          : int | None   = None,
        procs_per_node : int | None   = None,
        cores_per_proc : int | None   = None,
        ram_per_node   : float | None = None,
        queue_size     : int          = 0,
        app_launcher   : str | None   = None,
        sub_launcher   : str | None   = None,
        queue_querier  : str | None   = None,
        job_remover    : str | None   = None,
        name           : str | None   = None,
        ) -> None:
        if name is None:
            if self.name is not None:
                name = self.name
            else:
                name = self.__class__.__name__.lower()
            #end if
        #end if
        Machine.__init__(self,name)
        self.nodes          = nodes          #  # of nodes
        self.procs_per_node = procs_per_node #  # of processors/sockets on a node
        self.cores_per_proc = cores_per_proc #  # of cores on a processor/socket
        self.ram_per_node   = ram_per_node
        self.queue_size     = queue_size
        self.app_launcher   = app_launcher
        self.sub_launcher   = sub_launcher
        self.queue_querier  = queue_querier
        self.job_remover    = job_remover

        for var in Supercomputer.required_inputs:
            if self[var] is None:
                msg = 'input variable '+var+' is required to initialize Supercomputer object.'
                raise NexusError(msg)
            #end if
        #end for

        self.cores_per_node = self.cores_per_proc*self.procs_per_node

        self.procs = self.procs_per_node*self.nodes
        self.cores = self.cores_per_proc*self.procs
        self.ram   = self.ram_per_node*self.nodes

        # 'complete' is the only actively used status so far
        #   At least one queue state should correspond to 'complete',
        #   though even this is not strictly necessary.
        #   In general if a pid is missing from the queue,
        #   that job is assumed to be complete.

        self.system_queue = obj()
        self.initialize_job_states()
    #end def __init__


    def initialize_job_states(self) -> None:
        if self.queue_querier=='qstat':
            self.job_states=dict(E = 'exiting',
                                 H = 'held',
                                 Q = 'queued',
                                 R = 'running',
                                 S = 'suspended',
                                 T = 'transferring',
                                 W = 'waiting',
                                 C = 'complete',
                                 F = 'complete',
                                 B = 'has_subjob',
                                 M = 'moved_to_another_server',
                                 U = 'user_suspended',
                                 X = 'subjob_completed',
                                 )
        elif self.queue_querier=='qstata':
            #already gives status as queued, running, etc.
            pass
        elif  self.queue_querier=='squeue':
            self.job_states=dict(CG = 'exiting',
                                 TO = 'timeout',
                                 CA = 'failed',
                                 F = 'failed',
                                 NF = 'node_fail',
                                 PD = 'waiting',
                                 R = 'running',
                                 S = 'suspended',
                                 CD = 'complete',
                                 RD = 'held',
                                 BF = 'failed',
                                 CF = 'configuring',
                                 DL = 'deadline',
                                 OOM= 'out_of_memory',
                                 PR = 'preempted',
                                 RF = 'requeue_fed',
                                 RH = 'requeue_hold',
                                 RQ = 'requeued',
                                 RS = 'resizing',
                                 RV = 'revoked',
                                 SI = 'signaling',
                                 SE = 'special_exit',
                                 SO = 'stage_out',
                                 ST = 'stopped',
                                 )
        elif self.queue_querier=='sacct':
            self.job_states=dict(CANCELLED = 'failed',  #long form
                                 COMPLETED = 'complete',
                                 COMPLETING = 'exiting',
                                 CONFIGURING = 'waiting',
                                 FAILED = 'failed',
                                 PREMEEMPTED = 'failed',
                                 PENDING = 'waiting',
                                 NODE_FAIL = 'failed',
                                 RESIZING = 'resizing',
                                 RUNNING = 'running',
                                 SUSPENDED = 'suspended',
                                 TIMEOUT = 'failed',
                                 CA = 'failed',        #short form
                                 CD = 'complete',
                                 CG = 'exiting',
                                 CF = 'waiting',
                                 F = 'failed',
                                 PR = 'failed',
                                 PD = 'waiting',
                                 NF = 'failed',
                                 RS = 'resizing',
                                 R = 'running',
                                 S = 'suspended',
                                 TO = 'failed'
                                 )
        elif self.queue_querier=='llq':
            self.job_states=dict(I  = 'idle',
                                 NQ = 'not_queued',
                                 H  = 'user_hold',
                                 S  = 'system_hold',
                                 HS = 'user_system_hold',
                                 D  = 'deferred',
                                 R  = 'running',
                                 P  = 'pending',
                                 ST = 'starting',
                                 C  = 'complete',
                                 CA = 'canceled',
                                 E  = 'preempted',
                                 EP = 'preempt_pending',
                                 MP = 'resume_pending',
                                 )
        elif self.queue_querier=='bjobs':
            self.job_states=dict(PEND  = 'pending',
                                 RUN   = 'running',
                                 DONE  = 'complete',
                                 EXIT  = 'failed',
                                 PSUSP = 'suspended',
                                 USUSP = 'suspended',
                                 SSUSP = 'suspended',
                                 )
        elif self.queue_querier=='test_query':
            pass
        else:
            msg = 'ability to query queue with '+self.queue_querier+' has not yet been implemented'
            raise NotImplementedError(msg)
        #end if

    #end def initialize_job_states


    # test needed
    def interactive_representation(
        self,
        cores : int,
        ) -> InteractiveCluster:
        return InteractiveCluster(self,cores)
    #end def interactive_representation


    # test needed
    def requeue_job(self, job: Job) -> None:
        if isinstance(job,Job):
            jid = job.internal_id
            pid = job.system_id
            self.process_job(job)
            self.jobs[jid] = job
            if pid is None:
                self.waiting.add(jid)
            elif not nexus_config.dynamic:
                self.running.add(jid)
                process = obj(job=job)
                self.processes[pid] = process
            else:
                # If a workstation job is requeued
                # then it is waking from interruption
                # and should be resubmitted from the top
                job.status = job.states.running
                job.status = job.states.waiting
                self.waiting.add(jid)
        else:
            msg = 'requeue_job received non-Job instance '+job.__class__.__name__
            raise TypeError(msg)
        #end if
    #end def requeue_job


    def process_job(self, job: Job) -> None:
        if job.fake_job:
            return
        #end if

        self.pre_process_job(job)

        job.subfile = self.submission_file(job)
        no_cores = job.cores is None
        no_nodes = job.nodes is None
        if no_cores and no_nodes:
            msg = (
                'job did not specify cores or nodes\n'
                'At least one must be provided'
                )
            raise ValueError(msg)
        elif no_cores:
            job.cores = self.cores_per_node*job.nodes
        elif no_nodes:
            job.nodes = int(np.ceil(float(job.cores)/self.cores_per_node))
            if abs(job.nodes-1-float(job.cores)/self.cores_per_node)<1e-6:
                job.nodes-=1
            #end if
        else:
            job.cores = min(job.cores,job.nodes*self.cores_per_node)
        #end if
        if job.processes_per_node is not None:
            job.processes = job.nodes*job.processes_per_node
        else:
            job.processes = max(1,int(float(job.cores)/job.threads))
        #end if
        job.tot_cores = job.nodes*self.cores_per_node
        job.procs = job.nodes*self.procs_per_node

        if np.mod(job.processes,job.nodes)!=0:
            job.processes_per_node = None
        else:
            job.processes_per_node = job.processes//job.nodes
        #end if

        if np.mod(job.processes,job.procs)!=0:
            job.processes_per_proc = None
        else:
            job.processes_per_proc = job.processes//job.procs
        #end if

        if job.ppn is None:
            job.ppn = self.cores_per_node
        #end if

        if job.account is None:
            if self.account is not None:
                job.account = self.account
            elif self.requires_account:
                msg = 'account not specified for job on '+self.name
                raise ValueError(msg)
            #end if
        #end if
        self.post_process_job(job)

        job.set_environment(OMP_NUM_THREADS=job.threads)

        self.process_job_options(job)
    #end def process_job


    def process_job_options(self, job: Job) -> None:
        launcher = self.app_launcher
        if launcher=='mpirun':
            job.run_options.add(np='-np '+str(job.processes))
        elif launcher=='mpiexec':
            job.run_options.add(n='-n '+str(job.processes))
        elif launcher=='aprun':
            if 'n' in self.aprun_options:
                job.run_options.add(n='-n '+str(job.processes))
            #end if
            if 'd' in self.aprun_options and job.threads>1:
                job.run_options.add(d='-d '+str(job.threads))
            #end if
            if 'N' in self.aprun_options and job.processes_per_node is not None:
                job.run_options.add(N='-N '+str(job.processes_per_node))
            #end if
            if 'S' in self.aprun_options and job.processes_per_proc is not None:
                job.run_options.add(S='-S '+str(job.processes_per_proc))
            #end if
        elif launcher=='runjob':
            #bypass setup_environment
            if job.env is not None:
                envs='--envs'
                for name,value in job.env.items():
                    envs+=f' {name}={value}'
                #end for
                job.env = None
            elif 'envs' in job.run_options:
                envs = job.run_options.envs
            else:
                msg = 'failed to set env options for runjob'
                raise RuntimeError(msg)
            #end if
            job.run_options.add(
                np       = '--np '+str(job.processes),
                p        = '-p '+str(job.processes_per_node),
                xlocargs = '$LOCARGS',
                verbose  = '--verbose=INFO',
                envs     = envs
                )
        elif launcher=='srun':  # Amos contribution from Ryan McAvoy
            pass
        elif launcher=='ibrun': # Lonestar contribution from Paul Young
            job.run_options.add(
            np	= '-n '+str(job.processes),
            p	= '-o '+str(0),
            )
        elif launcher=='jsrun': # Summit
            pass # Summit class takes care of this in post_process_job
        elif launcher=='lrun': # Lassen
            pass # Lassen class takes care of this in post_process_job
        else:
            msg = launcher+' is not yet implemented as an application launcher'
            raise NotImplementedError(msg)
        #end if
    #end def process_job_options


    def pre_process_job(self, job: Job) -> None:
        pass
    #end def pre_process_job


    def post_process_job(self, job: Job) -> None:
        pass
    #end def post_process_job


    def query_queue(self, out: str | None = None) -> obj:
        self.system_queue.clear()
        if self.query_with_username and self.user is None:
            msg = (
                f'querying queue on machine "{self.name}" requires user name\n'
                'please provide username via the "user" keyword in settings'
                )
            raise RuntimeError(msg)
        #end if
        if self.queue_querier=='qstat':
            if out is None:
                out,err,rc = execute('qstat -a')
            #end if
            lines = out.splitlines()
            for line in lines:
                tokens=line.split()
                if len(tokens)>0:
                    if '.' in tokens[0]:
                        spid = tokens[0].split('.')[0]
                    else:
                        spid = tokens[0]
                    #endif
                    if spid.isdigit() and len(tokens)==11:
                        pid = int(spid)
                        jid,uname,queue,jname,sessid,nodes,tasks,mem,rtime,status,etime = tokens
                        if status in self.job_states:
                            self.system_queue[pid] = self.job_states[status]
                        else:
                            msg = 'job state '+status+' is unrecognized'
                            raise RuntimeError(msg)
                        #end if
                    #end if
                #end if
            #end for
        elif self.queue_querier=='qstata':
            if out is None:
                out,err,rc = execute('qstat')
            #end if
            lines = out.splitlines()
            for line in lines:
                tokens=line.split()
                if len(tokens)>0:
                    if '.' in tokens[0]:
                        spid = tokens[0].split('.')[0]
                    else:
                        spid = tokens[0]
                    #endif
                    if spid.isdigit() and len(tokens)==6:
                        pid = int(spid)
                        jid,uname,wtime,nodes,status,loc = tokens
                        self.system_queue[pid] = status
                    #end if
                #end if
            #end for
        elif self.queue_querier=='squeue': # contributed by Ryan McAvoy
            if out is None:
                if isinstance(self.user,bool) and self.user==False:
                    extra = ''
                elif self.user is not None:
                    extra = f' -u {self.user}'
                else:
                    extra = ' --user=$USER'
                #end if
                out,err,rc = execute('squeue'+extra)
            #end if
            lines = out.splitlines()
            for line in lines:
                tokens=line.split()
                if len(tokens)>0:
                    if '.' in tokens[0]:
                        spid = tokens[0].split('.')[0]
                    else:
                        spid = tokens[0]
                    #endif
                    if spid.isdigit():
                        pid = int(spid)
                        status = None
                        jid,loc,name,uname,status,wtime,nodes,reason = tokens[:8]
                        if status is not None:
                            if status in self.job_states:
                                self.system_queue[pid] = self.job_states[status]
                            else:
                                msg = 'job state '+status+' is unrecognized'
                                raise RuntimeError(msg)
                            #end if
                        #end if
                    #end if
                #end if
            #end for
        elif self.queue_querier=='sacct': # contributed by Ryan McAvoy
            if out is None:
                out,err,rc = execute('sacct')
            #end if
            lines = out.splitlines()
            for line in lines:
                tokens=line.split()
                if len(tokens)>0:
                    if '.' in tokens[0]:
                        spid = tokens[0].split('.')[0]
                    else:
                        spid = tokens[0]
                    #endif
                    if spid.isdigit() and len(tokens)==6:  #if account is empty, only 6 tokens.

                        pid = int(spid)
                        jid,name,loc,cores,status,exit_code = tokens
                        status = status.split('+')[0]  ## get rid of '+' in the end
                        if status in self.job_states:
                            self.system_queue[pid] = self.job_states[status]
                        else:
                            msg = 'job state '+status+' is unrecognized'
                            raise RuntimeError(msg)
                        #end if
                    elif spid.isdigit() and len(tokens)==7:

                        pid = int(spid)
                        jid,name,loc,uname,cores,status,exit_code = tokens
                        status = status.split('+')[0]  ## get rid of '+' in the end
                        if status in self.job_states:
                            self.system_queue[pid] = self.job_states[status]
                        else:
                            msg = 'job state '+status+' is unrecognized'
                            raise RuntimeError(msg)
                        #end if
                    #end if
                #end if
            #end for
        elif self.queue_querier=='llq':
            if out is None:
                out,err,rc = execute('sacct')
            #end if
            lines = out.splitlines()
            for line in lines:
                tokens=line.split()
                if len(tokens)>0:
                    if '.' in tokens[0]:
                        spid = tokens[0].split('.')[1]
                    else:
                        spid = tokens[0]
                    #endif
                    if spid.isdigit() and (len(tokens)==7 or len(tokens)==8):
                        pid = int(spid)
                        if len(tokens)==7:
                            jid,owner,subdate,subtime,status,pri,class_ = tokens
                        elif len(tokens)==8:
                            jid,owner,subdate,subtime,status,pri,class_,running_on = tokens
                        #end if
                        if status in self.job_states:
                            self.system_queue[pid] = self.job_states[status]
                        else:
                            msg = 'job state '+status+' is unrecognized'
                            raise RuntimeError(msg)
                        #end if
                    #end if
                #end if
            #end for
        elif self.queue_querier=='bjobs':
            if out is None:
                out,err,rc = execute('bjobs')
            #end if
            lines = out.splitlines()
            for line in lines:
                tokens=line.split()
                if len(tokens)>0:
                    spid = tokens[0]
                    if spid.isdigit() and len(tokens)==8:
                        pid = int(spid)
                        jid,uname,status,slots,queue,start,finish,jname = tokens
                        if status in self.job_states:
                            self.system_queue[pid] = self.job_states[status]
                        else:
                            msg = 'job state '+status+' is unrecognized'
                            raise RuntimeError(msg)
                        #end if
                    #end if
                #end if
            #end for
        elif self.queue_querier=='test_query': # for testing
            # pretend that all jobs have finished
            for pid in self.processes.keys():
                self.system_queue[pid] = 'complete'
            #end for
        else:
            msg = 'ability to query queue with '+self.queue_querier+' has not yet been implemented'
            raise NotImplementedError(msg)
        #end if
        return self.update_processes()
    #end def query_queue


    def update_processes(self) -> obj:
        done = []
        for pid,process in self.processes.items():
            if pid not in self.system_queue or self.system_queue[pid]=='complete' or nexus_config.generate_only:
                job = process.job
                job.status = job.states.finished
                job.finished = True
                iid = job.internal_id
                self.running.remove(iid)
                self.finished.add(iid)
                done.append(pid)
            #end if
        #end for
        for pid in done:
            del self.processes[pid]
        #end for
        return self.system_queue
    #end def update_processes


    def submit_jobs(self) -> None:
        nprocesses_running = len(self.processes)
        queue_slots_available = self.queue_size-nprocesses_running
        remove = []
        for iid in self.waiting:
            if queue_slots_available>0:
                remove.append(iid)
                self.running.add(iid)
                job = self.jobs[iid]
                self.submit_job(job)
                queue_slots_available -= 1
            else:
                break
            #end if
        #end for
        for iid in remove:
            self.waiting.remove(iid)
        #end for
    #end def submit_jobs


    def submit_job(self, job: Job) -> None:
        pad = self.enter(job.directory,msg=job.internal_id)
        if job.subfile is None:
            msg = 'submission file not specified for job'
            raise AttributeError(msg, name="subfile", obj=job)
        elif not os.path.exists(job.subfile):
            msg = (
                'job submission file was not written prior to submission\n'
                '  submission file: '+os.path.join(job.directory,job.subfile)
                )
            raise FileNotFoundError(msg)
        #end if
        command = self.sub_command(job)
        if nexus_config.generate_only:
            self.nxs_print(pad+'Would have executed:  '+command)
            job.status = job.states.running
            process = obj()
            process.job = job
            self.processes[job.internal_id] = process
        else:
            self.nxs_print(pad+'Executing:  '+command)
            job.status = job.states.running
            process = obj()
            process.job = job
            output = self.execute_submission(command)
            pid = self.read_process_id(output)
            if pid is None:
                msg = (
                    'process id could not be determined from submission output\n'
                    '  output:\n'+output
                    )
                raise RuntimeError(msg)
            else:
                self.nxs_print(pad+f'  pid: {pid}')
            #end if
            #pid = 'fakepid_'+str(job.internal_id)
            job.system_id = pid
            self.processes[pid] = process
        #end if
        self.leave()
    #end def submit_job


    def execute_submission(self, command: str) -> str:
        out,err,rc = execute(command)
        return out+'\n'+err
    #end def execute_submission


    def sub_command(self, job: Job) -> str:
        return self.sub_launcher+job.sub_options.write()+' '+job.subfile
    #end def sub_command

    def remove_job(self, job: Job) -> None:
        if self.job_remover=='qdel':
            command = 'qdel '+str(job.system_id)
        elif self.job_remover=='scancel':
            command = 'scancel '+str(job.system_id)
        else:
            msg = 'ability to remove job using '+self.job_remover+' has not yet been implemented'
            raise NotImplementedError(msg)
        #endif
        os.system(command)
    #end def remove_job


    def setup_environment(self, job: Job) -> str:
        env = ''
        if job.env is not None:
            for name,val in job.env.items():
                env +=f'export {name}={val}\n'
            #end for
        #end if
        return env
    #end def setup_environment


    def submission_file(self, job: Job) -> str:
        return job.name+'.'+self.sub_launcher+'.in'
    #end def submission_file


    def write_job(
        self,
        job  : Job,
        *,
        file : bool = False,
        ) -> str:
        job.subfile = self.submission_file(job)
        if job.template is None:
            env = self.setup_environment(job)
            command = job.run_command(self.app_launcher,serial=job.serial)

            c = self.write_job_header(job)+'\n'
            if len(job.presub)>0:
                c+=job.presub+'\n'
            #end if
            c+=env
            c+=command+'\n'
            if len(job.postsub)>0:
                c+=job.postsub+'\n'
            #end if
        else:
            c = job.template
        #end if
        if file:
            filepath = os.path.join(job.directory,job.subfile)
            with open(filepath,'w') as fobj:
                fobj.write(c)

            if self.executable_subfile:
                os.system('chmod +x '+filepath)
            #end if
        #end if
        return c
    #end def write_job

    def write_job_header(self, job: Job) -> str:
        raise NotImplementedError
    #end def write_job_header

    @staticmethod
    def walltime_to_seconds(walltime_str: str) -> int:
        """
        Convert walltime string to total seconds
        Handles formats: 'dd:hh:mm:ss', 'hh:mm:ss', 'mm:ss', 'seconds'
        """
        try:
            parts = walltime_str.split(':')
            seconds = 0
            if len(parts) == 4:    # dd:hh:mm:ss
                seconds += int(parts[0]) * 24 * 3600  # days
                seconds += int(parts[1]) * 3600       # hours
                seconds += int(parts[2]) * 60         # minutes
                seconds += int(parts[3])              # seconds
            elif len(parts) == 3:  # hh:mm:ss
                seconds += int(parts[0]) * 3600       # hours
                seconds += int(parts[1]) * 60         # minutes
                seconds += int(parts[2])              # seconds
            elif len(parts) == 2:  # mm:ss
                seconds += int(parts[0]) * 60         # minutes
                seconds += int(parts[1])              # seconds
            elif len(parts) == 1:  # seconds only
                seconds += int(parts[0])
            else:
                raise ValueError(f"Invalid walltime format: {walltime_str}, accepted formats: 'dd:hh:mm:ss', 'hh:mm:ss', 'mm:ss', 'seconds'")
            return seconds
        except (ValueError, IndexError) as e:
            raise ValueError(f"Failed to parse walltime '{walltime_str}': {str(e)}")
        #end try
    #end def walltime_to_seconds
    @staticmethod
    def seconds_to_walltime(seconds: int) -> str:
        """
        Convert total seconds to walltime string
        Handles formats: 'dd:hh:mm:ss', 'hh:mm:ss', 'mm:ss', 'seconds'
        """
        days = seconds // 86400
        hours = (seconds % 86400) // 3600
        minutes = (seconds % 3600) // 60
        seconds = seconds % 60
        return f"{days}:{hours:02d}:{minutes:02d}:{seconds:02d}"
    #end def seconds_to_walltime

    def validate_queue_config(self, job: Job) -> bool:
        """Validate job against queue configuration constraints

        Returns
        -------
        bool
            ``True`` if valid, raises an error with detailed message if invalid

        Examples
        --------
        Queue config format

        >>> queue_configs = {
        ...     'default': 'queue_name',
        ...     'queue_name': {
        ...         'min_nodes'     : minimum number of nodes,
        ...         'max_nodes'     : maximum number of nodes,
        ...         'max_walltime'      : maximum walltime in hours,
        ...         'cores_per_node': cores per node,
        ...         'ram_per_node'  : RAM per node in GB,
        ...         'constraints'   : {
        ...             'knl': {
        ...                 'max_nodes': knl specific max nodes,
        ...                 'max_time': knl specific max time,
        ...                 ...
        ...             },
        ...             'haswell': {...},
        ...             'gpu': {...},
        ...             'cpu': {...}
        ...         }
        ...     }
        ... }
        """
        if self.queue_configs is None:
            return True
        #end if

        # Use only warnings here, as smaller computers may not have a queue
        if job.queue is None:
            if 'default' in self.queue_configs:
                job.queue = self.queue_configs['default']
                self.warn(f'No default queue is specified. Using default queue {job.queue}')
            else:
                # No queue or default queue is specified
                self.warn('No queue or default queue is specified.')
                return True
            #end if
        #end if

        # Check if queue exists
        if job.queue not in self.queue_configs:
            # Queue is defined but config is not available
            self.warn(f'Queue "{job.queue}" is not available. Available queues: {list(self.queue_configs.keys())}')
            return False
        else:
            # Queue is defined and config is available
            config = self.queue_configs[job.queue]
        #end if


        errors = []

        # Get constraint-specific config if applicable
        constraint_config = None
        if hasattr(job, 'constraint') and job.constraint is not None:
            if 'constraints' in config and job.constraint in config['constraints']:
                constraint_config = config['constraints'][job.constraint]
            else:
                valid_constraints = list(config.get('constraints', {}).keys())
                if valid_constraints:
                    errors.append(f'Invalid constraint "{job.constraint}". Valid constraints for queue {job.queue}: {valid_constraints}')
                #end if
            #end if
        #end if

        # Use constraint specific config if available, otherwise use base config
        active_config = constraint_config if constraint_config is not None else config

        # Validate nodes
        if 'min_nodes' in active_config and job.nodes < active_config['min_nodes']:
            errors.append('Number of nodes ({}) is below minimum ({}) for queue {}'.format(
                job.nodes, active_config['min_nodes'], job.queue))
        #end if
        if 'max_nodes' in active_config and job.nodes > active_config['max_nodes']:
            errors.append('Number of nodes ({}) exceeds maximum ({}) for queue {}'.format(
                job.nodes, active_config['max_nodes'], job.queue))
        #end if

        # Validate cores per node
        if 'cores_per_node' in active_config and hasattr(job, 'processes_per_node'):
            if job.processes_per_node > active_config['cores_per_node']:
                errors.append('Processes per node ({}) exceeds cores per node ({}) for queue {}'.format(
                    job.processes_per_node, active_config['cores_per_node'], job.queue))
            #end if
        #end if

        # Validate memory
        if 'ram_per_node' in active_config and hasattr(job, 'ram_per_node'):
            if job.ram_per_node > active_config['ram_per_node']:
                errors.append('RAM per node ({} GB) exceeds maximum ({} GB) for queue {}'.format(
                    job.ram_per_node, active_config['ram_per_node'], job.queue))
            #end if
        #end if

        # Validate walltime
        if 'max_time' in active_config:
            job.total_hours = job.days*24 + job.hours + job.minutes/60.0 + job.seconds/3600.0
            if job.total_hours > active_config['max_time']:
                errors.append('Walltime ({} hours) exceeds maximum ({} hours) for queue {}'.format(
                    job.total_hours, active_config['max_time'], job.queue))
            #end if
        #end if

        # Validate GPU requirements if specified
        if 'gpus_per_node' in active_config and hasattr(job, 'gpus_per_node'):
            if job.gpus_per_node > active_config['gpus_per_node']:
                errors.append('GPUs per node ({}) exceeds maximum ({}) for queue {}'.format(
                    job.gpus_per_node, active_config['gpus_per_node'], job.queue))
            #end if
        #end if

        # Report all validation errors
        if errors:
            msg = (
                'Queue validation failed for queue {}:\n'
                '  {}'.format(
                    job.queue, '\n  '.join(errors)
                    )
                )
            raise NexusError(msg)
        #end if

        return True
    #end def validate_queue_config

    def read_process_id(self, output: str) -> int | None:
        pid = None
        lines = output.splitlines()
        if self.sub_launcher=='llsubmit': # specialization for load leveler (SuperMUC)
            for line in lines:
                if 'llsubmit: The job' in line and '"' in line:
                    spid = line.split('"')[1].split('.')[1].strip()
                    if spid.isdigit():
                        pid = int(spid)
                        break
                    #end if
                #end if
            #end for
        else:  # most other machines follow the pattern below
            for line in lines:
                ls = line.strip()
                if ls.isdigit():
                    pid = int(ls)
                    break
                elif '.' in line:
                    spid = line.split('.')[0]
                    if spid.isdigit():
                        pid = int(spid)
                        break
                    #end if
                elif ' ' in line: # specialized for Amos?
                    spid = line.split(' ')[-1]
                    if spid.isdigit():
                        pid = int(spid)
                        break
                    #end if
                #end if
            #end for
        #end if
        return pid
    #end def read_process_id

#end class Supercomputer


class FluxMachine(Supercomputer):
    """Represent a batch machine using the Flux scheduler.

    This class supplies Flux-specific state mappings, launcher options,
    submission filenames and quoting, submission error handling, job-ID
    conversion, monitoring, and cancellation. New Flux machines can inherit
    these behaviors without changing :class:`Supercomputer`'s scheduler
    dispatch. See :class:`Eldorado` for a registered machine and site-specific
    setup examples.

    Parameters
    ----------
    nodes : int
        Total number of compute nodes on the machine.
    procs_per_node : int
        Number of processors or sockets per node.
    cores_per_proc : int
        Number of CPU cores per processor or socket.
    ram_per_node : int or float
        Memory per node, in the same units used by other Nexus machines.
    queue_size : int, default=1000
        Maximum number of concurrent submitted jobs tracked by Nexus.
    **kwargs
        Additional :class:`Supercomputer` constructor arguments, such as
        ``name``. The default commands are ``flux run``, ``flux batch``,
        ``flux jobs``, and ``flux cancel``.

    Notes
    -----
    Flux must be available in the environment where Nexus runs, and that
    environment must be connected to the system Flux instance. A job's
    ``presub`` commands run inside the allocation, not before Nexus invokes
    Flux. Use ``postsub`` for commands after the application, or ``template``
    for a complete custom script.

    Nexus writes ``<job-name>.flux`` and submits it with
    ``flux batch <job-name>.flux``. The script requests the node count and
    walltime without adding batch ``--exclusive``. The generic launcher is
    ``flux run -N <nodes> -n <processes> -c <threads> -x``; subclasses can
    override the launcher options for their site's resource and binding rules.
    Output paths, optional ``queue``, ``account`` (as ``--bank``), and
    ``constraint`` (as ``--requires``) are included in ``#FLUX:`` directives.
    Additional batch and launcher options can be supplied through
    ``sub_options`` and ``run_options``. GPU resource or binding options should
    be supplied explicitly when required by the site. Slurm-specific fields
    such as ``qos`` and ``reservation`` are not translated to Flux options.

    Printable Flux job IDs are converted to decimal with
    ``flux job id --to=dec``, so submission, monitoring, and restarted Nexus
    runs use consistent IDs. Monitoring uses ``flux jobs --json -a -c 0`` to
    include inactive jobs and avoid the default result limit. A failed query
    or malformed response raises an error without marking tracked jobs
    finished. Inactive or missing jobs finish Nexus's scheduler tracking; this
    does not imply application success, which simulation output analysis
    determines. ``generate_only=True`` writes scripts without invoking Flux.
    """

    name = 'flux'
    batch_capable = True

    def __init__(
        self,
        nodes          : int,
        procs_per_node : int,
        cores_per_proc : int,
        ram_per_node   : float,
        queue_size     : int = 1000,
        **kwargs       : str | None,
        ) -> None:
        launchers = dict(
            app_launcher = 'flux run',
            sub_launcher = 'flux batch',
            queue_querier = 'flux jobs',
            job_remover = 'flux cancel',
            )
        launchers.update(kwargs)
        super().__init__(nodes,procs_per_node,cores_per_proc,ram_per_node,
                         queue_size,**launchers)
    #end def __init__


    def initialize_job_states(self) -> None:
        self.job_states = {
            1: 'waiting', 2: 'waiting', 4: 'waiting', 8: 'queued',
            16: 'running', 32: 'exiting', 64: 'complete',
            'NEW': 'waiting', 'DEPEND': 'waiting', 'PRIORITY': 'waiting',
            'SCHED': 'queued', 'RUN': 'running', 'CLEANUP': 'exiting',
            'INACTIVE': 'complete',
            }
    #end def initialize_job_states


    def process_job_options(self, job: Job) -> None:
        job.run_options.add(
            N = '-N '+str(job.nodes),
            n = '-n '+str(job.processes),
            c = '-c '+str(job.threads),
            x = '-x',
            )
    #end def process_job_options


    def submission_file(self, job: Job) -> str:
        return job.name+'.flux'
    #end def submission_file


    def sub_command(self, job: Job) -> str:
        return self.sub_launcher+job.sub_options.write()+' '+quote(job.subfile)
    #end def sub_command


    def execute_submission(self, command: str) -> str:
        out,err,rc = execute(command)
        output = out+'\n'+err
        if rc!=0:
            raise RuntimeError('Flux batch submission failed:\n'+output)
        #end if
        return output
    #end def execute_submission


    def submit_job(self, job: Job) -> None:
        directory = os.getcwd()
        status = job.status
        try:
            super().submit_job(job)
        except Exception:
            job.status = status
            self.running.discard(job.internal_id)
            raise
        finally:
            os.chdir(directory)
        #end try
    #end def submit_job


    def read_process_id(self, output: str) -> int | None:
        for line in output.splitlines():
            token = line.strip()
            if token.isdigit():
                return int(token)
            elif token.startswith(('f','ƒ')) and len(token.split())==1:
                out,err,rc = execute('flux job id --to=dec '+quote(token))
                if rc==0 and out.strip().isdigit():
                    return int(out.strip())
                #end if
            #end if
        #end for
        return None
    #end def read_process_id


    def query_queue(self, out: str | None = None) -> obj:
        if self.query_with_username and self.user is None:
            msg = (
                f'querying queue on machine "{self.name}" requires user name\n'
                'please provide username via the "user" keyword in settings'
                )
            raise RuntimeError(msg)
        #end if
        if out is None and nexus_config.generate_only:
            out = '{"jobs":[]}'
        #end if
        if out is None:
            command = 'flux jobs --json -a -c 0'
            if self.query_with_username:
                command += ' -u '+quote(self.user)
            #end if
            out,err,rc = execute(command)
            if rc!=0:
                raise RuntimeError('Flux queue query failed: '+err)
            #end if
        #end if
        records = json.loads(out)['jobs']
        if not isinstance(records,list):
            raise ValueError('jobs must be a list')
        #end if
        queue = obj()
        for record in records:
            pid = record['id']
            if not isinstance(pid,int) or isinstance(pid,bool):
                raise ValueError('Flux JSON job IDs must be integers')
            #end if
            queue[pid] = self.job_states[record['state']]
        #end for
        self.system_queue.clear()
        self.system_queue.update(queue)
        return self.update_processes()
    #end def query_queue


    def remove_job(self, job: Job) -> None:
        command = self.job_remover+' '+quote(str(job.system_id))
        out,err,rc = execute(command)
        if rc!=0:
            raise RuntimeError('Flux job cancellation failed: '+err)
        #end if
    #end def remove_job


    def write_job_header(self, job: Job) -> str:
        header = '#!/bin/bash\n'
        header += '#FLUX: --job-name='+quote(job.name)+'\n'
        header += '#FLUX: -N '+str(job.nodes)+'\n'
        header += '#FLUX: -t '+str(job.total_seconds())+'s\n'
        if job.outfile is not None:
            header += '#FLUX: --output='+quote(job.outfile)+'\n'
        #end if
        if job.errfile is not None:
            header += '#FLUX: --error='+quote(job.errfile)+'\n'
        #end if
        if job.queue is not None:
            header += '#FLUX: --queue='+quote(job.queue)+'\n'
        #end if
        if job.account is not None:
            header += '#FLUX: --bank='+quote(job.account)+'\n'
        #end if
        if job.constraint is not None:
            header += '#FLUX: --requires='+quote(job.constraint)+'\n'
        #end if
        return header
    #end def write_job_header
#end class FluxMachine


class Eldorado(FluxMachine):
    """Represent Sandia's MI300A Eldorado machine using Flux.

    The registered ``eldorado`` machine has 384 compute nodes, each containing
    four MI300As, 96 CPU cores (24 per MI300A), and 512 GiB of memory. Nexus
    allows up to 1000 concurrent submitted jobs and imposes no queue or
    walltime limits; the scheduler still enforces any site policies.
    Output and error files use the ``.output`` and ``.error`` extensions.
    See :class:`FluxMachine` for shared submission, monitoring, and
    cancellation behavior.

    Notes
    -----
    An account/bank is required for every job, either through ``account`` on
    the job or a machine default in ``machine_info``. Nexus writes this as
    ``#FLUX: --bank=<account>``.

    Parallel jobs launch with ``flux run -N <nodes> -n <4 * nodes> -x`` by
    default: one MPI rank per GPU. No ``-c`` or binding options are added;
    binding is handled by the site's mpibind setup. ``threads`` sets
    ``OMP_NUM_THREADS`` after ``presub``, and an explicit
    ``processes_per_node`` overrides the rank default. Serial jobs use one
    process on one node and run the application without the Flux launcher.

    Modules, ROCm variables, and temporary library workarounds are not
    hardcoded into the machine class, as these change as the machine gets upgrades. However, 
    due to the complexity of getting a successful build an example is shown below.

    We also note that even though there are nominally 24 CPU cores per MI300A, we should only request at most 21 threads 
    since 3 are reserved by the system. 

    The example below assumes you've built QMCPACK with USM support. 

    Examples
    --------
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
    """

    name = 'eldorado'
    requires_account = True
    gpu_machine = True
    gpus_per_node = 4
    prefixed_output = True
    outfile_extension = '.output'
    errfile_extension = '.error'

    def pre_process_job(self, job: Job) -> None:
        if job.processes_per_node is None:
            job.processes_per_node = 1 if job.serial else self.gpus_per_node
        #end if
    #end def pre_process_job


    def process_job_options(self, job: Job) -> None:
        job.run_options.add(
            N = '-N '+str(job.nodes),
            n = '-n '+str(job.processes),
            x = '-x',
            )
    #end def process_job_options
#end class Eldorado



# Load local class for local cluster's setting from ~/.nexus/local.py
# The following is an example of this file (see machines.py for more examples):
'''
from machines import Supercomputer
class Clustername(Supercomputer):
    name = 'clustername'
    requires_account = False
    batch_capable    = True
    def write_job_header(self,job):
        if job.queue is None:
            job.queue='batch'
        #end if
        c= '#!/bin/bash\n'
        c+='#PBS -l nodes={0}:ppn={1}\n'.format(job.nodes,job.ppn)
        c+='#PBS -l walltime='+job.pbs_walltime()+'\n'
        c+='#PBS -N '+job.name +'\n'
        c+='#PBS -o '+job.outfile+'\n'
        c+='#PBS -e '+job.errfile+'\n'
        c+='#PBS -V\n'
        c+='#PBS -q '+job.queue+'\n'
        c+=' \n '
        return c
    #end def write_job_header
#end class Clustername
#            nodes sockets cores ram qslots  qlaunch  qsubmit     qstatus   qdelete
Clustername(      4,   1,    16,   24,    4, 'mpirun',     'qsub',   'qstat',    'qdel')
'''
try:
    our_load_source('*',os.path.expanduser('~/.nexus/local_machines.py'))
except IOError:
    pass
except:
    raise
#end try

#Decommissioned
class Kraken(Supercomputer):

    name = 'kraken'

    requires_account = True

    def write_job_header(self, job: Job) -> str:
        c='#!/bin/bash\n'
        c+='#PBS -A '+str(job.account)+'\n'
        c+='#PBS -N '+str(job.name)+'\n'
        c+='#PBS -l walltime='+job.pbs_walltime()+'\n'
        c+='#PBS -l size='+str(job.tot_cores)+'\n'
        c+='#PBS -o '+job.outfile+'\n'
        c+='#PBS -e '+job.errfile+'\n'
        if job.user_env:
            c+='#PBS -V\n'
        #end if
        c+='''
cd $PBS_O_WORKDIR
export MPICH_PTL_SEND_CREDITS=-1
export MPICH_MAX_SHORT_MSG_SIZE=1024
export MPICH_PTL_UNEX_EVENTS=800000
export MPICH_UNEX_BUFFER_SIZE=16M
export MPI_MSGS_PER_PROC=32768
'''
        return c
    #end def write_job_header
#end class Kraken


#Decommissioned
class Jaguar(Supercomputer):
    name = 'jaguar'

    requires_account = True

    def write_job_header(self, job: Job) -> str:
        if job.queue is None:
            job.queue='batch'
        #end if
        c='#!/bin/bash\n'
        c+='#PBS -A '+str(job.account)+'\n'
        c+='#PBS -q '+job.queue+'\n'
        c+='#PBS -N '+str(job.name)+'\n'
        c+='#PBS -l walltime='+job.pbs_walltime()+'\n'
        c+='#PBS -l size='+str(job.tot_cores)+'\n'
        c+='#PBS -l gres=widow2%widow3\n'
        c+='#PBS -o '+job.outfile+'\n'
        c+='#PBS -e '+job.errfile+'\n'
        if job.user_env:
            c+='#PBS -V\n'
        #end if
        c+='''
echo $PBS_O_WORKDIR
cd $PBS_O_WORKDIR
export MPICH_PTL_SEND_CREDITS=-1
export MPICH_MAX_SHORT_MSG_SIZE=1024
export MPICH_PTL_UNEX_EVENTS=800000
export MPICH_UNEX_BUFFER_SIZE=16M
export MPI_MSGS_PER_PROC=32768
'''
        return c
    #end def write_job_header
#end class Jaguar



#Unknown
class Golub(Supercomputer):
    name = 'golub'
    def write_job_header(self, job: Job) -> str:
        if job.queue is None:
            job.queue='secondary'
        #end if
        c=''
        c+='#PBS -q '+job.queue+'\n'
        c+='#PBS -N '+job.name+'\n'
        c+=f'#PBS -l nodes={job.nodes}:ppn={job.ppn}\n'
        c+='#PBS -l walltime='+job.pbs_walltime()+'\n'
        c+='#PBS -e '+job.errfile+'\n'
        c+='#PBS -o '+job.outfile+'\n'
        if job.user_env:
            c+='#PBS -V\n'
        #end if
        c+='''
cd ${PBS_O_WORKDIR}

'''
        return c
    #end def write_job_header
#end class Golub



# Decommissioned
class OIC5(Supercomputer):

    name = 'oic5'
    batch_capable = True

    def write_job_header(self, job: Job) -> str:
        if job.queue is None:
            job.queue = 'mstqmc13q'
        #end if

        ppn = job.processes_per_node
        #ppn = 32/job.threads
        #if ppn*job.threads!=32:
        #    self.error('ppn is not being set properly for OIC5\n  perhaps the number of threads requested does not evenly divide the 32 cores\n  you requested {0} threads'.format(job.threads))
        ##end if

        c='#!/bin/bash\n'
        c+='#PBS -q '+job.queue+'\n'
        c+='#PBS -N '+str(job.name)+'\n'
        c+='#PBS -l walltime='+job.pbs_walltime()+'\n'
        c+=f'#PBS -l nodes={job.nodes}:ppn={ppn}\n'
        c+='#PBS -W x=\"NACCESSPOLICY:SINGLEJOB\"\n'
        c+='#PBS -o '+job.outfile+'\n'
        c+='#PBS -e '+job.errfile+'\n'
        if job.user_env:
            c+='#PBS -V\n'
        #end if
        c+='''
echo $PBS_O_WORKDIR
cd $PBS_O_WORKDIR
'''
        return c
    #end def write_job_header


    def read_process_id(self, output: str) -> int | None:
        pid = None
        lines = output.splitlines()
        for line in lines:
            if 'oic.ornl.gov' in line:
                spid = line.split('.')[0]
                if spid.isdigit():
                    pid = int(spid)
                #end if
            #end if
        #end for
        return pid
    #end def read_process_id
#end class OIC5




class NerscMachine(Supercomputer):
    batch_capable = True

    def write_job_header(self, job: Job) -> str:
        if job.queue is None:
            job.queue = 'regular'
        #end if
        c='#!/bin/bash\n'
        c+='#SBATCH -p '+job.queue+'\n'
        c+='#SBATCH -J '+str(job.name)+'\n'
        c+='#SBATCH -t '+job.sbatch_walltime()+'\n'
        c+='#SBATCH -N '+str(job.nodes)+'\n'
        c+=f'#SBATCH --ntasks-per-node={job.processes_per_node}\n'
        c+=f'#SBATCH --cpus-per-task={job.threads}\n'
        c+='#SBATCH -o '+job.outfile+'\n'
        c+='#SBATCH -e '+job.errfile+'\n'
        if job.user_env:
            c+='#SBATCH --export=ALL\n'   # equiv to PBS -V
        else:
            c+='#SBATCH --export=NONE\n'
        #end if
        c+='''
echo $SLURM_SUBMIT_DIR
cd $SLURM_SUBMIT_DIR
'''
        return c
    #end def write_job_header
#end class NerscMachine

#Decommissioned
class Cori(NerscMachine):
    name = 'cori'

    def pre_process_job(self, job: Job) -> None:
        if job.queue is None:
            job.queue = 'regular'
        #end if
        if job.constraint is None:
            job.constraint = 'knl'
        #end if
        # account for dual nature of Cori
        if 'knl' in job.constraint:
            self.nodes          = 9688
            self.procs_per_node = 1
            self.cores_per_node = 68
            self.ram_per_node   = 96
        elif 'haswell' in job.constraint:
            self.nodes = 2388
            self.procs_per_node = 2
            self.cores_per_node = 32
            self.ram_per_node   = 128
        elif 'amd' in job.constraint:
            self.nodes = 20
            self.procs_per_node = 2
            self.cores_per_node = 32
            self.ram_per_node   = 2048
        else:
            msg = (
                'SLURM input "constraint" must contain either "knl", "haswell", or "amd" on Cori\n'
                f'you provided: {job.constraint}'
                )
            raise ValueError(msg)
        #end if
        if job.core_spec is not None:
            self.cores_per_node -= job.core_spec
        #end if
    #end def pre_process_job

    def write_job_header(self, job: Job) -> str:
        self.pre_process_job(job) # sync machine view with job
        if 'knl' in job.constraint:
            hyperthreads   = 4
        elif 'haswell' in job.constraint:
            hyperthreads   = 2
        elif 'amd' in job.constraint:
            hyperthreads   = 2
        else:
            msg = (
                'SLURM input "constraint" must contain either "knl", "haswell" or "amd" on Cori\n'
                f'you provided: {job.constraint}'
                )
            raise ValueError(msg)
        #end if
        cpus_per_task = int(np.floor(float(self.cores_per_node)/job.processes_per_node))*hyperthreads
        c='#!/bin/bash\n'
        if job.account is not None:
            c+= '#SBATCH -A '+job.account+'\n'
        #end if
        c+='#SBATCH -p '+job.queue+'\n'
        c+='#SBATCH -C '+str(job.constraint)+'\n'
        c+='#SBATCH -J '+str(job.name)+'\n'
        c+='#SBATCH -t '+job.sbatch_walltime()+'\n'
        c+='#SBATCH -N '+str(job.nodes)+'\n'
        c+=f'#SBATCH --tasks-per-node={job.processes_per_node}\n'
        c+=f'#SBATCH --cpus-per-task={cpus_per_task}\n'
        c+='#SBATCH -o '+job.outfile+'\n'
        c+='#SBATCH -e '+job.errfile+'\n'
        if job.user_env:
            c+='#SBATCH --export=ALL\n'   # equiv to PBS -V
        else:
            c+='#SBATCH --export=NONE\n'
        #end if
        c+='''
echo $SLURM_SUBMIT_DIR
cd $SLURM_SUBMIT_DIR
'''
        if job.threads>1:
            c+='''
export OMP_PROC_BIND=true
export OMP_PLACES=threads
'''
        #end if
        return c
    #end def write_job_header
#end class Cori



# Active
class Perlmutter(NerscMachine):
    name = 'perlmutter'

    def pre_process_job(self, job: Job) -> None:
        # Set default queue and node type
        if job.queue is None:
            job.queue = 'regular'
        #end if
        if job.constraint is None:
            job.constraint = 'cpu'
        #end if
        # Account for dual nature of Perlmutter
        if 'cpu' in job.constraint:
            self.nodes          = 3072
            self.procs_per_node = 2
            self.cores_per_node = 128
            self.ram_per_node   = 512
        elif 'gpu' in job.constraint:
            self.nodes          = 1536
            self.procs_per_node = 1
            self.cores_per_node = 64
            self.ram_per_node   = 256
            self.gpus_per_node  = 4
        else:
            msg = (
                'SLURM input "constraint" must contain either "cpu" or "gpu" on Perlmutter\n'
                f'you provided: {job.constraint}'
                )
            raise ValueError(msg)
        #end if
    #end def pre_process_job

    def write_job_header(self, job: Job) -> str:
        self.pre_process_job(job) # sync machine view with job

        # Check if the user gave reasonable processes_per_node
        if 'cpu' in job.constraint:
            if job.processes_per_node > self.cores_per_node:
                msg = (
                    'processes_per_node can not be greater than logical CPUs per node (256)\n'
                    f'you provided: {job.processes_per_node}'
                    )
                raise ValueError(msg)
            #end if
        elif 'gpu' in job.constraint:
            if job.processes_per_node > self.gpus_per_node:
                msg = (
                    'processes_per_node can not be greater than GPUs per node (4)\n'
                    f'you provided: {job.processes_per_node}'
                    )
                raise ValueError(msg)
            #end if
            # Also check if the user forgot to include '_g' in the account name for GPU jobs
            if '_g' not in job.account:
                job.account = job.account + '_g'
            #end if
        #end if

        # Check if the user gave reasonable queue inputs
        # See https://docs.nersc.gov/jobs/policy/#perlmutter-cpu and https://docs.nersc.gov/jobs/policy/#perlmutter-gpu
        if job.queue == 'debug':
            base_partition = 1
            max_partition = 8
            max_time = 0.5
        elif job.queue == 'regular':
            base_partition = 1
            max_partition = self.nodes
            max_time = 48
        elif job.queue == 'preempt':
            base_partition = 1
            max_partition = 128
            max_time = 48
        elif job.queue == 'overrun':
            base_partition = 1
            max_partition = self.nodes
            max_time = 48
        else:
            msg = 'The requested queue is not implemented.'
            raise NotImplementedError(msg)
        #end if
        job.total_hours = job.days*24 + job.hours + job.minutes/60.0 + job.seconds/3600.0
        if job.total_hours > max_time:
            msg = (
                f'The maximum runtime on {job.queue} queue should not be more than {max_time} hours\n'
                f'  you requested: {job.total_hours} hours'
                )
            raise ValueError(msg)
        #end if
        if job.nodes<base_partition:
            msg = (
                f'The number of nodes on {job.queue} queue should not be less than {base_partition}\n'
                f'  you requested: {job.nodes}'
                )
            raise ValueError(msg)
        elif job.nodes>max_partition:
            msg = (
                f'The number of nodes on {job.queue} queue should not be more than {max_partition}\n'
                f'  you requested: {job.nodes}'
                )
            raise ValueError(msg)
        #end if

        # Use the user cpus_per_task if specified. If not specified, then use available cpus for each process
        if job.cpus_per_task is not None:
            cpus_per_task = job.cpus_per_task
        else:
            hyperthreads = 2 # Both CPU and GPU nodes use the same AMD EPYC 7763 (Milan) CPUs
            cpus_per_task = int(np.floor(float(self.cores_per_node)/job.processes_per_node))*hyperthreads
        #end if

        c='#!/bin/bash\n'
        if job.account is not None:
            c+= '#SBATCH -A '+job.account+'\n'
        #end if
        c+='#SBATCH -C '+str(job.constraint)+'\n'
        c+='#SBATCH -q '+job.queue+'\n'
        c+='#SBATCH -t '+job.sbatch_walltime()+'\n'
        c+='#SBATCH -N '+str(job.nodes)+'\n'
        c+=f'#SBATCH --ntasks-per-node={job.processes_per_node}\n'
        c+='#SBATCH -c '+str(cpus_per_task)+'\n'
        c+='#SBATCH -J '+str(job.name)+'\n'
        c+='#SBATCH -o '+job.outfile+'\n'
        c+='#SBATCH -e '+job.errfile+'\n'

        if job.email is not None:
            c+='#SBATCH --mail-type=ALL\n'
            c+=f'#SBATCH --mail-user={job.email}\n'

        if 'gpu' in job.constraint:
            gpus_per_task = int(np.floor(float(self.gpus_per_node)/job.processes_per_node))
            c+=f'#SBATCH --gpus-per-task={gpus_per_task}\n'
        #end if

        if job.user_env:
            c+='#SBATCH --export=ALL\n'   # equiv to PBS -V
        else:
            c+='#SBATCH --export=NONE\n'
        #end if
        c+='''
echo $SLURM_SUBMIT_DIR
cd $SLURM_SUBMIT_DIR
'''
        if (job.threads>1) and ('cpu' in job.constraint):
            c+='''
export OMP_PROC_BIND=true
export OMP_PLACES=threads
'''
        #end if
        if 'gpu' in job.constraint:
            c+='''
export SLURM_CPU_BIND="cores"
'''
        #end if
        return c
    #end def write_job_header
#end class Perlmutter



# Active
class BlueWatersXK(Supercomputer):

    name = 'bluewaters_xk'
    requires_account = False
    batch_capable    = True

    def write_job_header(self, job: Job) -> str:
        c='#!/bin/bash\n'
        c+='#PBS -N '+str(job.name)+'\n'
        c+='#PBS -l walltime='+job.pbs_walltime()+'\n'
        c+=f'#PBS -l nodes={job.nodes}:ppn={job.ppn}:xk\n'
        c+='#PBS -o '+job.outfile+'\n'
        c+='#PBS -e '+job.errfile+'\n'
        if job.user_env:
            c+='#PBS -V\n'
        #end if
        c+='''
echo $PBS_O_WORKDIR
cd $PBS_O_WORKDIR
'''
        return c
    #end def write_job_header
#end class BlueWatersXK



# Active
class BlueWatersXE(Supercomputer):

    name = 'bluewaters_xe'
    requires_account = False
    batch_capable    = True

    def write_job_header(self, job: Job) -> str:
        c='#!/bin/bash\n'
        c+='#PBS -N '+str(job.name)+'\n'
        c+='#PBS -l walltime='+job.pbs_walltime()+'\n'
        c+=f'#PBS -l nodes={job.nodes}:ppn={job.ppn}:xe\n'
        c+='#PBS -o '+job.outfile+'\n'
        c+='#PBS -e '+job.errfile+'\n'
        if job.user_env:
            c+='#PBS -V\n'
        #end if
        c+='''
echo $PBS_O_WORKDIR
cd $PBS_O_WORKDIR
'''
        return c
    #end def write_job_header
#end class BlueWatersXE



#Decommissioned
class Titan(Supercomputer):

    name = 'titan'
    requires_account = True
    batch_capable    = True

    def write_job_header(self, job: Job) -> str:
        if job.queue is None:
            job.queue = 'batch'
        #end if
        c= '#!/bin/bash\n'
        c+=f'#PBS -A {job.account}\n'
        c+=f'#PBS -q {job.queue}\n'
        c+=f'#PBS -N {job.name}\n'
        c+=f'#PBS -o {job.outfile}\n'
        c+=f'#PBS -e {job.errfile}\n'
        c+=f'#PBS -l walltime={job.pbs_walltime()}\n'
        c+=f'#PBS -l nodes={job.nodes}\n'
        #c+='#PBS -l gres=widow3\n'
        c+='#PBS -l gres=atlas1\n'
        if job.user_env:
            c+='#PBS -V\n'
        #end if
        c+='''
echo $PBS_O_WORKDIR
cd $PBS_O_WORKDIR
'''
        return c
    #end def write_job_header
#end class Titan


# Active
class EOS(Supercomputer):

    name = 'eos'
    requires_account = True
    batch_capable    = True

    def post_process_job(self, job: Job) -> None:
        if job.threads>1:
            if job.threads<=8:
                job.run_options.add(ss='-ss')
            #end if
            job.run_options.add(cc='-cc numa_node')
        #end if
    #end def post_process_job


    def write_job_header(self, job: Job) -> str:
        if job.queue is None:
            job.queue = 'batch'
        #end if
        c= '#!/bin/bash\n'
        c+=f'#PBS -A {job.account}\n'
        c+=f'#PBS -q {job.queue}\n'
        c+=f'#PBS -N {job.name}\n'
        c+=f'#PBS -o {job.outfile}\n'
        c+=f'#PBS -e {job.errfile}\n'
        c+=f'#PBS -l walltime={job.pbs_walltime()}\n'
        c+=f'#PBS -l nodes={job.nodes}\n'
        c+='#PBS -l gres=atlas1\n'
        if job.user_env:
            c+='#PBS -V\n'
        #end if
        c+='''
echo $PBS_O_WORKDIR
cd $PBS_O_WORKDIR
'''
        return c
    #end def write_job_header
#end class EOS



class ALCF_Machine(Supercomputer):
    requires_account   = True
    batch_capable      = True
    executable_subfile = True

    prefixed_output    = True
    outfile_extension  = '.output'
    errfile_extension  = '.error'

    base_partition = None

    def post_process_job(self, job: Job) -> None:
        job.sub_options.add(
            env  = '--env BG_SHAREDMEMSIZE=32',
            mode = '--mode script'
            )
        #if job.processes<job.nodes: # seems like a good idea, but breaks idempotency
        #    job.processes_per_node=1
        ##end if
        if job.nodes<self.base_partition:
            self.warn(f'!!! ATTENTION !!!\n  number of nodes on {self.name} should not be less than {self.base_partition}\n  you requested: {job.nodes}')
        else:
            partition = np.log(float(job.nodes)/self.base_partition)/np.log(2.)
            if abs(partition-int(partition))>1e-6:
                self.warn(f'!!! ATTENTION !!!\n  number of nodes on {self.name} must be {self.base_partition} times a power of two\n  you requested: {job.nodes}\n  nearby valid node count: {self.base_partition*2**int(np.round(partition))}')
            #end if
        #end if
        valid_ppn = (1,2,4,8,16,32,64)
        if job.processes_per_node is None:
            self.warn(f'job may not run properly\nplease specify processes_per_node in each job to be launched with runjob on {self.name}')
        elif job.processes_per_node not in valid_ppn:
            self.warn(f'job may not run properly\nprocesses_per_node is not a valid value for {self.name}\nprocesses_per_node provided: {job.processes_per_node}\nvalid options are: {valid_ppn}')
        #end if
    #end def post_process_job

    def write_job_header(self, job: Job) -> str:
        if job.queue is None:
            job.queue = 'default'
        #end if
        c= '#!/bin/bash\n'
        c+=f'#COBALT -q {job.queue}\n'
        c+=f'#COBALT -A {job.account}\n'
        c+=f'#COBALT -n {job.nodes}\n'
        c+=f'#COBALT -t {job.total_minutes()}\n'
        c+=f'#COBALT -O {job.identifier}\n'
        c+='\nLOCARGS="--block $COBALT_PARTNAME ${COBALT_CORNER:+--corner} $COBALT_CORNER ${COBALT_SHAPE:+--shape} $COBALT_SHAPE"\n'
        c+='echo "Cobalt location args: $LOCARGS" >&2\n\n'
        return c
    #end def write_job_header
#end class ALCF_Machine

# Decommissioned
class Vesta(ALCF_Machine):
    name = 'vesta'
    base_partition = 32
#end class Vesta

# Decommissioned
class Cetus(ALCF_Machine):
    name = 'cetus'
    base_partition = 128
#end class Cetus

# Decommissioned
class Mira(ALCF_Machine):
    name = 'mira'
    base_partition = 512
#end class Mira


# Active
class Cooley(Supercomputer):
    name = 'cooley'
    requires_account   = True
    batch_capable      = True
    executable_subfile = True

    prefixed_output    = True
    outfile_extension  = '.output'
    errfile_extension  = '.error'

    def post_process_job(self, job: Job) -> None:
        #if job.processes_per_node is None and job.threads!=1:
        #    self.error('threads must be 1,2,3,4,6, or 12 on Cooley\nyou provided: {0}'.format(job.threads))
        ##end if

        #job.run_options.add(
            #f   = '-f $COBALT_NODEFILE',
            #ppn = '-ppn {0}'.format(job.processes_per_node),
            #)
        return
    #end def post_process_job

    def write_job_header(self, job: Job) -> str:
        if job.queue is None:
            job.queue = 'default'
        #end if
        c= '#!/bin/bash\n'
        c+=f'#COBALT -q {job.queue}\n'
        c+=f'#COBALT -A {job.account}\n'
        c+=f'#COBALT -n {job.nodes}\n'
        c+=f'#COBALT -t {job.total_minutes()}\n'
        c+=f'#COBALT -O {job.identifier}\n'
        return c
    #end def write_job_header
#end class Cooley

# Active
class Theta(Supercomputer):
    name = 'theta'
    requires_account   = True
    batch_capable      = True
    executable_subfile = True

    prefixed_output    = True
    outfile_extension  = '.output'
    errfile_extension  = '.error'

    def post_process_job(self, job: Job) -> None:
        if job.hyperthreads is None:
            job.hyperthreads = 1
        #end if
        job.run_options.add(
            N  = f'-N {job.processes_per_node}',
            cc = '-cc depth',
            d  = f'-d {job.threads}',
            j  = f'-j {job.hyperthreads}',
            e  = f'-e OMP_NUM_THREADS={job.threads}',
            )
    #end def post_process_job

    def write_job_header(self, job: Job) -> str:
        if job.queue is None:
            job.queue = 'default'
        #end if
        c= '#!/bin/bash\n'
        c+=f'#COBALT -q {job.queue}\n'
        c+=f'#COBALT -A {job.account}\n'
        c+=f'#COBALT -n {job.nodes}\n'
        c+=f'#COBALT -t {job.total_minutes()}\n'
        c+=f'#COBALT -O {job.identifier}\n'
        c+='#COBALT --attrs mcdram=cache:numa=quad\n'
        return c
    #end def write_job_header
#end class Theta


# Active
class Lonestar(Supercomputer):  # Lonestar contribution from Paul Young

    name = 'lonestar' # will be converted to lowercase anyway
    requires_account = False
    batch_capable    = True

    def write_job_header(self, job: Job) -> str:
        if job.queue is None:
            job.queue = 'batch'
        #end if
        c= '#!/bin/bash\n'
        #c+='#$ -A {0}\n'.format(job.account)
        c+=f'#$ -q {job.queue}\n'
        c+=f'#$ -N {job.name}\n'
        c+=f'#$ -o {job.outfile}\n'
        c+=f'#$ -e {job.errfile}\n'
        c+=f'#$ -l h_rt={job.pbs_walltime()}\n'
        c+=f'#$ -pe 12way {job.nodes*12}\n'
        c+='#$ -cwd\n'
        if job.user_env:
            c+='#$ -V\n'
        #end if
        return c
    #end def write_job_header


    def read_process_id(self, output: str) -> int | None:
        pid = None
        lines = output.splitlines()

        for line in lines:
            if 'Your job' in line:
                spid = line.split(' ')[2]
                if spid.isdigit():
                    pid = int(spid)
                #end if
            #end if
        #end for
        return pid
    #end def read_process_id
#end class Lonestar



class ICMP_Machine(Supercomputer): # ICMP and Amos contributions from Ryan McAvoy
    batch_capable      = True
    executable_subfile = True

    prefixed_output    = True
    outfile_extension  = '.output'
    errfile_extension  = '.error'

    def write_job_header(self, job: Job) -> str:
        if job.queue is None:
            job.queue = 'defq'
        #end if
        c= '#!/bin/bash -x\n'
        c+='#SBATCH --export=ALL\n'
        c+=f'#SBATCH -J {job.identifier}\n'
        c+=f'#SBATCH -p {job.queue}\n'
        c+=f'#SBATCH -o {job.outfile}\n'
        c+=f'#SBATCH -e {job.errfile}\n'
        c+=f'#SBATCH --nodes {job.nodes}\n'
        c+=f'#SBATCH --ntasks-per-node={job.processes_per_node}\n'
        c+=f'#SBATCH --cpus-per-task={job.threads}\n'
        c+=f'#SBATCH -t {str(job.hours+24*job.days).zfill(2)}:{str(job.minutes).zfill(2)}:{str(job.seconds).zfill(2)}\n'
        return c
    #end def write_job_header
#end class ICMP_Machine

# Unknown
class Komodo(ICMP_Machine):
    name = 'komodo'
#end class Komodo
# Unknown
class Matisse(ICMP_Machine):
    name = 'matisse'
#end class Matisse


# Active
class Amos(Supercomputer):
    name = 'amos'

    #requires_account   = True
    batch_capable      = True
    executable_subfile = True

    prefixed_output    = True
    outfile_extension  = '.output'
    errfile_extension  = '.error'

    def write_job_header(self, job: Job) -> str:
        if job.queue is None:
            job.queue = 'debug'
        #end if
        if job.queue == 'debug':
            base_partition = 1
            max_partition = 32
            max_time =1
        elif job.queue == 'small':
            base_partition = 1
            max_partition = 64
            max_time =24
        elif job.queue == 'medium':
            base_partition = 128
            max_partition = 512
            max_time =12
        elif job.queue == 'large':
            base_partition = 1024
            max_partition = 2048
            max_time =6
        elif job.queue == 'verylarge':
            base_partition = 3072
            max_partition = 4096
            max_time =6
        #end if
        job.total_hours = job.days*24 + job.hours + job.minutes/60.0 + job.seconds/3600.0
        if job.total_hours > max_time:
            self.warn(f'!!! ATTENTION !!!\n  the maximum runtime on {job.queue} should not be more than {max_time}\n  you requested: {job.total_hours}')
            job.hours   = max_time
            job.minutes =0
            job.seconds =0
        #end if
        if job.nodes<base_partition:
            self.warn(f'!!! ATTENTION !!!\n  number of nodes in {job.queue} should not be less than {base_partition}\n  you requested: {job.nodes}')
        elif job.nodes>max_partition:
            self.warn(f'!!! ATTENTION !!!\n  number of nodes in {job.queue} should not be more than {max_partition}\n  you requested: {job.nodes}')
        else:
            if job.queue != 'verylarge':
                partition = np.log(float(job.nodes)/base_partition)/np.log(2.)
                if abs(partition-int(partition))>1e-6:
                    self.warn(f'!!! ATTENTION !!!\n  number of nodes on {self.name} must be {base_partition} times a power of two\n  you requested: {job.nodes}\n  nearby valid node count: {base_partition*2**int(np.round(partition))}')
            elif job.nodes != 3072 and job.nodes != 4096:
                self.warn(f'!!! ATTENTION !!!\n  number of nodes on {self.name} must be 3072 or 4096 you requested {job.nodes}')
            #end if
        #end if

        c= '#!/bin/bash -x\n'
        c+='#SBATCH --export=ALL\n'
        #c+=#SBATCH -D /gpfs/sb/data/<project>/<user>/
        c+=f'#SBATCH -J {job.identifier}\n'
        c+=f'#SBATCH -p {job.queue}\n'
        c+=f'#SBATCH -o {job.outfile}\n'
        c+=f'#SBATCH -e {job.errfile}\n'
        c+=f'#SBATCH --nodes {job.nodes}\n'
        c+=f'#SBATCH --ntasks-per-node={job.processes_per_node}\n'
        c+=f'#SBATCH --cpus-per-task={job.threads}\n'
        c+=f'#SBATCH -t {str(job.hours+24*job.days).zfill(2)}:{str(job.minutes).zfill(2)}:{str(job.seconds).zfill(2)}\n'
        # c+='#SBATCH --mail-type=ALL'
        # c+='#SBATCH --mail-user=<{0}>'

        return c
    #end def write_job_header
#end class Amos


class SnlMachine(Supercomputer):
    requires_account     = True
    batch_capable        = True
    gpu_machine          = False
    reservation_required = False

    prefixed_output    = True
    outfile_extension  = '.output'
    errfile_extension  = '.error'

    def write_job_header(self, job: Job) -> str:
        if job.queue is None:
            job.queue='batch'
        #end if

        cpus_per_task = int(np.floor(float(self.cores_per_node)/job.processes_per_node))

        if job.qos == 'long':
            max_time = 96
        elif 'short' in job.queue:
            max_time = 4
        else:
            max_time = 48
        #end if

        job.total_hours = job.days*24 + job.hours + job.minutes/60.0 + job.seconds/3600.0
        if job.total_hours > max_time:   # warn if job will take more than 48 hrs.
            if job.qos == 'long':
                self.warn(f'!!! ATTENTION !!!\n  the maximum runtime on {job.queue} should not be more than {max_time} with --qos=\'long\'\n  you requested: {job.total_hours}')
            elif 'short' in job.queue:
                self.warn(f'!!! ATTENTION !!!\n  the maximum runtime on {job.queue} should not be more than {max_time} with -p short[,batch]\n  you requested: {job.total_hours}')
            else:
                self.warn(f'!!! ATTENTION !!!\n  the maximum runtime on {job.queue} should not be more than {max_time}\n  you requested: {job.total_hours}')
            #end if
            job.hours   = max_time
            job.minutes = 0
            job.seconds = 0
        #end if

        if self.gpu_machine:
            if job.processes_per_node > self.gpus_per_node:
                self.warn(f'!!! ATTENTION !!!\n  the number of processes per node {job.processes_per_node} should not be more than the number of gpus available {self.gpus_per_node}\n  Adjusting the number of tasks per node accordingly')
                job.processes_per_node = self.gpus_per_node


        c='#!/bin/bash\n'
        c+='#SBATCH -p '+str(job.queue)+'\n'
        c+='#SBATCH --job-name '+str(job.name)+'\n'
        c+='#SBATCH --account='+str(job.account)+'\n'
        c+='#SBATCH --ntasks='+str(job.nodes * job.processes_per_node)+'\n'
        c+='#SBATCH --ntasks-per-node='+str(job.processes_per_node)+'\n'
        if job.cpus_per_task is None:
            c+=f'#SBATCH --cpus-per-task={job.threads}\n'
        else:
            c+=f'#SBATCH --cpus-per-task={job.cpus_per_task}\n'
        if self.gpu_machine:
            c+='#SBATCH --gpus-per-task=1\n'
        c+='#SBATCH --hint=nomultithread\n'
        c+=f'#SBATCH -t {str(job.hours+24*job.days).zfill(2)}:{str(job.minutes).zfill(2)}:{str(job.seconds).zfill(2)}\n'
        c+=f'#SBATCH -o {job.outfile}\n'
        c+=f'#SBATCH -e {job.errfile}\n'
        if job.qos:
            c+=f'#SBATCH --qos={job.qos}\n'
        if self.reservation_required:
            assert job.reservation is not None
            c+=f'#SBATCH --reservation={job.reservation}\n'
        c+='\n'
        return c
    #end def write_job_header
#end class SnlMachine
#Unknown
class Eclipse(SnlMachine):
    name = 'eclipse'
#end class Eclipse
#Unknown
class Attaway(SnlMachine):
    name = 'attaway'
#end class Attaway
#Unknown
class Manzano(SnlMachine):
    name = 'manzano'
#end class Manzano
#Unknown
class Ghost(SnlMachine):
    name = 'ghost'
#end class Ghost
#Unknown
class Amber(SnlMachine):
    name = 'amber'
#end class Amber
#Unknown
class Solo(SnlMachine):
    name = 'solo'
#end class Solo
#Unknown
class Flight(SnlMachine):
    name = 'flight'
    reservation_required = True
#end class Flight
class Hops(SnlMachine):
    name          = 'hops'
    gpu_machine   = True
    gpus_per_node = 4
#end class Hops


# Active
# machines at LRZ  https://www.lrz.de/english/
class SuperMUC(Supercomputer):
    name = 'supermuc'
    requires_account    = False
    batch_capable       = True
    query_with_username = False

    def write_job_header(self, job: Job) -> str:
        if job.queue is None:
            job.queue = 'general'
        #end if
        if job.type is None:
            job.type = 'MPICH'
        else:
            job.type = job.type.lower()
            if job.type=='mpich':
                job.type=job.type.upper()
            #end if
        #end if
        ibm   = job.type=='parallel'
        intel = job.type=='MPICH'
        omp   = isinstance(job.threads,int) and job.threads>1
        if not ibm and not intel:
            msg = (
                'the only types of MPI supported are "parallel" and "MPICH"\n'
                f'received MPI with type: {job.type}'
                )
            raise ValueError(msg)
        #end if
        c ='#!/bin/bash\n'
        c+=f'#@ job_name         = {job.name}\n'
        c+=f'#@ job_type         = {job.type}\n'
        c+=f'#@ class            = {job.queue}\n'
        c+=f'#@ node             = {job.nodes}\n'
        if job.nodes<512:
            icmin = 1
            icmax = 1
        else:
            icmin = int(job.nodes//512)+1
            icmax = icmin+1
        #end if
        c+=f'#@ island_count     = {icmin},{icmax}\n'
        if intel and omp:
            c+=f'#@ tasks_per_node   = {job.processes_per_node}\n'
        else:
            c+=f'#@ total_tasks      = {job.processes}\n'
        #end if
        c+=f'#@ wall_clock_limit = {job.ll_walltime()}\n'
        c+='#@ network.MPI      = sn_all,not_shared,us\n'
        c+=f'#@ initialdir       = {job.abs_dir}\n'
        c+=f'#@ output           = {job.outfile}\n'
        c+=f'#@ error            = {job.errfile}\n'
        c+='#@ energy_policy_tag = my_energy_tag\n'
        c+='#@ minimize_time_to_solution = yes\n'
        if job.email is None:
            c+='#@ notification     = never\n'
        else:
            c+='#@ notification     = always\n'
            c+=f'#@ notify_user      = {job.email}\n'
        #end if
        c+='#@ queue\n'
        c+='. /etc/profile\n'
        c+='. /etc/profile.d/modules.sh\n'
        if ibm and omp:
            c+='export MP_SINGLE_THREAD=no\n'
            c+=f'export MP_TASK_AFFINITY=core:{job.threads}\n'
        elif intel and not omp:
            c+='module unload mpi.ibm\n'
            c+='module load mpi.intel\n'
        elif intel and omp:
            c+='module unload mpi.ibm\n'
            c+='module load mpi.intel\n'
            c+=f'export OMP_NUM_THREADS={job.threads}\n'
            #c+='module load mpi_pinning/hybrid_blocked\n'
        #end if
        return c
    #end def write_job_header
#end class SuperMUC


# Active
class SuperMUC_NG(Supercomputer):
    name                = 'supermucng'
    requires_account    = True
    batch_capable       = True
    query_with_username = True

    def write_job_header(self, job: Job) -> str:
        if job.queue is None:
            job.queue = 'general'
        #end if
        if job.hyperthreads is None:
            job.hyperthreads = job.processes_per_node//48
            if job.hyperthreads==0:
                job.hyperthreads=None
            #end if
        #end if
        if job.constraint is None:
            job.contraint = 'scratch&work'
        #end if
        c ='#!/bin/bash\n'
        c+=f'#SBATCH --account={job.account}\n'
        c+=f'#SBATCH --partition={job.queue}\n'
        c+=f'#SBATCH -J {job.name}\n'
        c+=f'#SBATCH --time={job.sbatch_walltime()}\n'
        c+=f'#SBATCH -o ./{job.outfile}\n'
        c+=f'#SBATCH -e ./{job.errfile}\n'
        if job.switches is not None:
            c+=f'#SBATCH --switches={job.switches}\n'
        #end if
        c+=f'#SBATCH --nodes={job.nodes}\n'
        c+=f'#SBATCH --ntasks-per-node={job.processes_per_node}\n'
        if job.ntasks_per_core is not None:
            c+=f'#SBATCH --ntasks-per-core={job.ntasks_per_core}\n'
        elif job.hyperthreads is not None:
            c+=f'#SBATCH --ntasks-per-core={job.hyperthreads}\n'
        #end if
        if not job.default_cpus_per_task:
            if job.cpus_per_task is None:
                c+=f'#SBATCH --cpus-per-task={job.threads}\n'
            else:
                c+=f'#SBATCH --cpus-per-task={job.cpus_per_task}\n'
            #end if
        #end if
        c+='#SBATCH -D ./\n'
        c+='#SBATCH --no-requeue\n'
        if job.constraint is not None:
            c+=f'#--constraint="{job.constraint}"\n'
        #end if
        if job.email is not None:
            c+='#SBATCH --mail-type=ALL\n'
            c+=f'#SBATCH --mail-user={job.email}\n'
        #end if
        c+='#SBATCH --export=NONE\n'
        if job.user_env:
            c+='#SBATCH --get-user-env\n'
        #end if
        return c
    #end def write_job_header
#end class SuperMUC_NG


# Decommissioned
class Stampede2(Supercomputer):
    name = 'stampede2'

    requires_account   = True
    batch_capable      = True
    #executable_subfile = True

    prefixed_output    = True
    outfile_extension  = '.output'
    errfile_extension  = '.error'

    def write_job_header(self, job: Job) -> str:
        if job.queue is None:
            job.queue='normal'
        #end if

        if job.queue == 'development':
            max_nodes = 16
            max_time = 2
        elif job.queue == 'normal':
            max_nodes = 256
            max_time = 48
        elif job.queue == 'large':
            max_nodes = 2048
            max_time = 48
        elif job.queue == 'long':
            max_nodes = 32
            max_time = 96
        elif job.queue == 'flat_quadrant':
            max_nodes = 24
            max_time = 48
        elif job.queue == 'skx-dev':
            max_nodes = 4
            max_time = 2
        elif job.queue == 'skx-normal':
            max_nodes = 128
            max_time = 48
        elif job.queue == 'skx-large':
            max_nodes = 868
            max_time = 48
        #end if

        if 'skx' in job.queue:
            max_processes_per_node = 48
        else:
            max_processes_per_node = 68
        #end if
        job.total_hours = job.days*24 + job.hours + job.minutes/60.0 + job.seconds/3600.0
        if job.total_hours > max_time:
            self.warn(f'!!! ATTENTION !!!\n  the maximum runtime on {job.queue} should not be more than {max_time}\n  you requested: {job.total_hours}')
            job.hours   = max_time
            job.minutes =0
            job.seconds =0
        #end if

        if job.nodes > max_nodes:
            self.warn(f'!!! ATTENTION !!!\n  the maximum nodes on {job.queue} should not be more than {max_nodes}\n  you requested: {job.nodes}')
            job.nodes = max_nodes
        #end if

        if job.processes_per_node > max_processes_per_node:
            self.warn(f'!!! ATTENTION !!!\n  the maximum number of processes per node on {job.queue} should not be more than {max_processes_per_node}\n  you requested: {job.processes_per_node}')
            job.processes_per_node = max_processes_per_node
        #end if

        c='#!/bin/bash\n'
        c+='#SBATCH --job-name '+str(job.name)+'\n'
        c+='#SBATCH --account='+str(job.account)+'\n'
        c+='#SBATCH -N '+str(job.nodes)+'\n'
        c+=f'#SBATCH --ntasks-per-node={job.processes_per_node}\n'
        c+=f'#SBATCH --cpus-per-task={job.threads}\n'
        c+=f'#SBATCH -t {str(job.hours+24*job.days).zfill(2)}:{str(job.minutes).zfill(2)}:{str(job.seconds).zfill(2)}\n'
        c+=f'#SBATCH -o {job.outfile}\n'
        c+=f'#SBATCH -e {job.errfile}\n'
        c+=f'#SBATCH -p {job.queue}\n'
        c+='\n'
        return c
    #end def write_job_header
#end class Stampede2


# Decommissioned
# CADES at ORNL
class CadesMoab(Supercomputer):
    name = 'cades_moab'
    requires_account = True
    batch_capable    = True

    def post_process_job(self, job: Job) -> None:
        ppn = job.processes_per_node
        if job.threads>1 and ppn is not None and ppn>1:
            processes_per_socket = int(np.floor(job.processes_per_node/2))
            job.run_options.add(npersocket=f'--npersocket {processes_per_socket}')
        #end if
    #end def post_process_job

    def write_job_header(self, job: Job) -> str:
        if job.queue is None:
            job.queue = 'skylake'
        #end if
        if job.qos is None:
            job.qos = 'std'
        #end if
        if job.group_list is None:
            job.group_list = 'cades-'+job.account
        #end if
        c= '#!/bin/bash\n'
        c+=f'#PBS -A {job.account}\n'
        c+=f'#PBS -W group_list={job.group_list}\n'
        c+=f'#PBS -q {job.queue}\n'
        c+=f'#PBS -N {job.name}\n'
        c+=f'#PBS -o {job.outfile}\n'
        c+=f'#PBS -e {job.errfile}\n'
        c+=f'#PBS -l qos={job.qos}\n' # This could be qos=burst as well, but then it can be cancelled by others
        c+=f'#PBS -l walltime={job.pbs_walltime()}\n'
        c+=f'#PBS -l nodes={job.nodes}:ppn={job.ppn}\n'
        c+='''
echo $PBS_O_WORKDIR
cd $PBS_O_WORKDIR
'''
        return c
    #end def write_job_header
#end class CadesMoab


# Active
class CadesSlurm(Supercomputer):
    name = 'cades'
    requires_account = True
    batch_capable    = True

    def write_job_header(self, job: Job) -> str:
        if job.queue is None:
            job.queue = 'skylake'
        #end if

        c  = '#!/bin/bash\n'
        c += f'#SBATCH -A {job.account}\n'
        c += f'#SBATCH -p {job.queue}\n'
        c += f'#SBATCH -J {job.name}\n'
        c += f'#SBATCH -t {job.sbatch_walltime()}\n'
        c += f'#SBATCH -N {job.nodes}\n'
        c += f'#SBATCH --ntasks-per-node={job.processes_per_node}\n'
        c += f'#SBATCH --cpus-per-task={job.threads}\n'
        c += '#SBATCH --mem=0\n' # required on Cades
        c += '#SBATCH -o '+job.outfile+'\n'
        c += '#SBATCH -e '+job.errfile+'\n'
        c += '#SBATCH --exclusive\n'
        if job.user_env:
            c += '#SBATCH --export=ALL\n'   # equiv to PBS -V
        else:
            c += '#SBATCH --export=NONE\n'
        #end if

        return c
    #end def write_job_header
#end class CadesSlurm


# Active
# Inti at ORNL
class Inti(Supercomputer):
    name = 'inti'
    requires_account = False
    batch_capable    = True

    def write_job_header(self, job: Job) -> str:
        if job.queue is None:
            job.queue = 'QMCREGULAR'
        #end if

        c  = '#!/bin/bash\n'
        # c += '#SBATCH -A {}\n'.format(job.account)
        c += f'#SBATCH -p {job.queue}\n'
        c += f'#SBATCH -J {job.name}\n'
        c += f'#SBATCH -t {job.sbatch_walltime()}\n'
        c += f'#SBATCH -N {job.nodes}\n'
        c += f'#SBATCH --ntasks-per-node={job.processes_per_node}\n'
        c += f'#SBATCH --cpus-per-task={job.threads}\n'
        c += '#SBATCH --mem=0\n' # required on Cades
        c += '#SBATCH -o '+job.outfile+'\n'
        c += '#SBATCH -e '+job.errfile+'\n'
        c += '#SBATCH --exclusive\n'
        if job.user_env:
            c += '#SBATCH --export=ALL\n'   # equiv to PBS -V
        else:
            c += '#SBATCH --export=NONE\n'
        #end if

        return c
    #end def write_job_header
#end class Inti


# Active
# Baseline at ORNL https://docs.cades.olcf.ornl.gov/baseline_user_guide/baseline_user_guide.html
class Baseline(Supercomputer):
    name = 'baseline'
    requires_account = True
    batch_capable    = True
    queue_configs=MappingProxyType({
        'default': 'batch_cnms',
        'batch': {
            'max_nodes': 138,
            'max_walltime': '24:00:00',
            },
        'batch_low_memory': {
            'max_nodes': 68,
            'max_walltime': '24:00:00',
            },
        'batch_high_memory': {
            'max_nodes': 70,
            'max_walltime': '24:00:00',
            },
        'batch_ccsi': {
            'max_nodes': 20,
            'max_walltime': '24:00:00',
            },
        'batch_cnms': {
            'max_nodes': 20,
            'max_walltime': '24:00:00',
            },
        'gpu_acmhs': {
            'max_nodes': 1,
            'max_walltime': '24:00:00',
            }
        })

    def write_job_header(self, job: Job) -> str:
        self.validate_queue_config(job)

        c  = '#!/bin/bash\n'
        c += f'#SBATCH -A {job.account}\n'
        c += f'#SBATCH -p {job.queue}\n'
        c += f'#SBATCH -J {job.name}\n'
        c += f'#SBATCH -t {job.sbatch_walltime()}\n'
        c += f'#SBATCH -N {job.nodes}\n'
        c += f'#SBATCH --ntasks-per-node={job.processes_per_node}\n'
        c += f'#SBATCH --cpus-per-task={job.threads}\n'
        c += '#SBATCH -o '+job.outfile+'\n'
        c += '#SBATCH -e '+job.errfile+'\n'
        if job.user_env:
            c += '#SBATCH --export=ALL\n'   # equiv to PBS -V
        else:
            c += '#SBATCH --export=NONE\n'
        #end if

        return c
    #end def write_job_header
#end class Baseline

class Frontier(Supercomputer):
    name = 'frontier'
    requires_account = True
    batch_capable    = True

    queue_configs = MappingProxyType({
        'default': 'batch',
        'batch': {
            'max_nodes': 9664,
            'max_walltime': '12:00:00',
            },
        'extended': {
            'max_nodes': 1894,
            'max_walltime': '24:00:00',
            },
        'debug': {
            'max_nodes': 1,
            'max_walltime': '01:00:00',
            }
        })

    def pre_process_job(self, job: Job) -> None:
        # Set default queue and node type
        if job.queue is None:
            job.queue = 'batch'
        #end if
        if job.constraint is None:
            job.constraint = 'cpu'
        #end if
        # Account for dual nature of Frontier
        if 'cpu' in job.constraint:
            self.cores_per_node = 56
        elif 'gpu' in job.constraint:
            self.cores_per_node = 56
            self.gpus_per_node  = 8
        else:
            msg = (
                'SLURM input "constraint" must contain either "cpu" or "gpu" on Frontier\n'
                f'you provided: {job.constraint}'
                )
            raise ValueError(msg)
        #end if
    #end def pre_process_job


    def post_process_job(self, job: Job) -> None:
        job.run_options.add(
            cpu_bind='--cpu-bind=threads',
            threads_per_core=f'--threads-per-core=1'
        )
        if 'gpu' in job.constraint:
            gpus_per_task = int(np.floor(float(self.gpus_per_node)/job.processes_per_node))
            job.run_options.add(
                gpu_bind='--gpu-bind=closest',
                gpus_per_task=f'--gpus-per-task={gpus_per_task}'
                )
        #end if
        job.run_options.add(
            N=f'-N {job.nodes}',
            n=f'-n {job.processes}',
            c=f'-c {job.threads}',

            )

    def write_job_header(self, job: Job) -> str:
        self.validate_queue_config(job)
        if job.queue is None:
            job.queue = 'batch'
        elif job.queue == 'debug':
            job.qos = 'debug'
            job.queue = 'batch'
        #end if

        c = '#!/bin/sh\n'
        c += f'#SBATCH -A {job.account}\n'
        c += f'#SBATCH -p {job.queue}\n'
        c += f'#SBATCH -J {job.name}\n'
        c += f'#SBATCH -t {job.sbatch_walltime()}\n'
        c += f'#SBATCH -N {job.nodes}\n'
        c += '#SBATCH -S 8\n' # Uses default low-noise mode layout(default), reduces number of cores from 64 to 56.
        c += '#SBATCH --threads-per-core=1\n' # Physical cores only, no hyperthreading.
        c += f'#SBATCH -o {job.name}.out\n'
        c += f'#SBATCH -e {job.name}.err\n'
        if job.qos:
            c+=f'#SBATCH -q {job.qos}\n'
        return c


#end class Frontier


# Active
# BESMS is at ORNL
class Besms(Supercomputer):
    name = 'besms'
    requires_account = True
    batch_capable    = True
    # Using sinfo to get the queue configs
    queue_configs=MappingProxyType({
        'default': 't92',
        't92': {
            'max_nodes': 10,
            'max_walltime': '672:00:00',
            },
        't92-burst': {
            'max_nodes': 25,
            'max_walltime': '672:00:00',
            },
        'burst': {
            'max_nodes': 166,
            'max_walltime': '48:00:00',
        },
    })
    def write_job_header(self, job: Job) -> str:
        self.validate_queue_config(job)

        c  = '#!/bin/bash\n'
        c += f'#SBATCH -A {job.account}\n'
        c += f'#SBATCH -p {job.queue}\n'
        c += f'#SBATCH -J {job.name}\n'
        c += f'#SBATCH -t {job.sbatch_walltime()}\n'
        c += f'#SBATCH -N {job.nodes}\n'
        c += f'#SBATCH --ntasks-per-node={job.processes_per_node}\n'
        c += f'#SBATCH --cpus-per-task={job.threads}\n'
        c += '#SBATCH -o '+job.outfile+'\n'
        c += '#SBATCH -e '+job.errfile+'\n'
        c += '#SBATCH --mem=350G\n'
        c += '#SBATCH --exclusive\n'

        if job.user_env:
            c += '#SBATCH --export=ALL\n'   # equiv to PBS -V
        else:
            c += '#SBATCH --export=NONE\n'
        #end if

        return c
    #end def write_job_header
#end class Baseline

# Decommissioned
# Summit at ORNL
class Summit(Supercomputer):

    name = 'summit'
    requires_account = True
    batch_capable    = True

    def post_process_job(self, job: Job) -> None:
        # add the options only if the user has not supplied options
        if len(job.run_options)==0:
            opt = obj(
                launch_dist = '-d packed',
                bind        = '-b rs',
                )
            if job.gpus is None:
                job.gpus = 6 # gpus to use per node
            #end if
            if job.alloc_flags is None:
                job.alloc_flags = 'smt1'
            #end if
            if job.gpus==0:
                if job.processes%2==0:
                    resource_sets_per_node = 2
                else:
                    resource_sets_per_node = 1
                #end if
                nrs   = job.nodes*resource_sets_per_node
                pprs  = job.processes_per_node//resource_sets_per_node
                gpurs = 0
            else:
                ppn = job.processes_per_node
                if ppn is None:
                    self.warn('job may not run properly on Summit\nat least one mpi process should be present for each node\nplease check the generated bsub file for correctness')
                    ppn = 0
                #end if
                if ppn%job.gpus!=0:
                    self.warn(f'job may not run properly on Summit\nprocesses per node should divide evenly into number of gpus requested\nprocesses per node requested: {job.processes_per_node}\ngpus per node requested: {job.gpus}\nplease check the generated bsub file for correctness')
                #end if
                resource_sets_per_node = job.gpus
                nrs   = job.nodes*resource_sets_per_node
                pprs  = ppn//resource_sets_per_node
                gpurs = 1
            #end if
            data = dict(
                resource_sets= f'-n {nrs}',
                rs_per_node  = f'-r {resource_sets_per_node}',
                tasks_per_rs = f'-a {pprs}',
                cpus_per_rs  = f'-c {pprs*job.threads}',
                gpus_per_rs  = f'-g {gpurs}',
                )
            for k,v in data.items():
                opt[k] = v
            job.run_options.add(**opt)
        #end if
    #end def post_process_job


    def write_job_header(self, job: Job) -> str:
        c ='#!/bin/bash\n'
        c+=f'#BSUB -P {job.account}\n'
        if job.queue is not None:
            c+=f'#BSUB -q {job.queue}\n'
        #end if
        c+=f'#BSUB -J {job.name}\n'
        c+=f'#BSUB -o {job.outfile}\n'
        c+=f'#BSUB -e {job.errfile}\n'
        c+=f'#BSUB -W {job.lsf_walltime()}\n'
        c+=f'#BSUB -nnodes {job.nodes}\n'
        if job.alloc_flags is not None:
            c+=f'#BSUB -alloc_flags "{job.alloc_flags}"\n'
        #end if
        return c
    #end def write_job_header


    def read_process_id(self, output: str) -> int | None:
        pid = None
        tokens = output.split()
        for t in tokens:
            if t.startswith('<'):
                spid = t.strip('<>').strip()
                if spid.isdigit():
                    pid = int(spid)
                    break
                #end if
            #end if
        #end for
        return pid
    #end def read_process_id
#end class Summit

# Unknown
## Added 28/11/2019 by A Zen
class Rhea(Supercomputer):

    name = 'rhea'
    requires_account   = True
    batch_capable      = True
    #executable_subfile = True
    prefixed_output    = True
    outfile_extension  = '.output'
    errfile_extension  = '.error'

    def post_process_job(self, job: Job) -> None:
        job.run_options.add(
            N=f'-N {job.nodes}',
            n=f'-n {job.processes}',
            )
        if job.threads>1:
            job.run_options.add(
                c = f'-c {job.threads}',
                )
            if 'cpu_bind' not in job.run_options:
                if job.processes_per_node==self.cores_per_node:
                    cpu_bind = '--cpu-bind=threads'
                else:
                    cpu_bind = '--cpu-bind=cores'
                #end if
                job.run_options.add(
                    cpu_bind = cpu_bind
                    )
            #end if
        #end if
    #end def post_process_job

    def write_job_header(self, job: Job) -> str:
        if job.queue is None:
            job.queue='batch'
        #end if
        base_partition = None
        max_partition = 384
        if job.nodes <= 16:
            max_time = 48
        elif job.nodes <= 64:
            max_time = 36
        else:
            max_time = 3
        job.total_hours = job.days*24 + job.hours + job.minutes/60.0 + job.seconds/3600.0
        if job.total_hours > max_time:   # warn if job will take more than 96 hrs.
            self.warn(f'!!! ATTENTION !!!\n  the maximum runtime on {job.queue} should not be more than {max_time}\n  you requested: {job.total_hours}')
            job.hours   = max_time
            job.minutes =0
            job.seconds =0
        #end if

        c='#!/bin/bash\n'
        c+='#SBATCH --job-name '+str(job.name)+'\n'
        c+='#SBATCH --account='+str(job.account)+'\n'
        c+='#SBATCH -N '+str(job.nodes)+'\n'
        c+=f'#SBATCH -t {str(job.hours+24*job.days).zfill(2)}:{str(job.minutes).zfill(2)}:{str(job.seconds).zfill(2)}\n'
        c+=f'#SBATCH -o {job.outfile}\n'
        c+=f'#SBATCH -e {job.errfile}\n'
        if job.email is not None:
            c+=f'#SBATCH --mail-user {job.email}\n'
            c+='#SBATCH --mail-type ALL\n'
            #c+='#SBATCH --mail-type FAIL\n'
        #end if
        c+='\n'
        c+='cd $SLURM_SUBMIT_DIR\n'
        c+='\n'
        c+='echo JobID : $SLURM_JOBID \n'
        c+='echo Number of nodes requested: $SLURM_JOB_NUM_NODES \n'
        c+='echo List of nodes assigned to the job: $SLURM_NODELIST \n'
        c+='\n'
        return c
    #end def write_job_header
#end class Rhea

# Active
# Leonardo BOOSTER at CINECA
## Added 24/11/2025 by A Zen
class Leonardo(Supercomputer):

    name             = 'leonardo'
    requires_account = True
    batch_capable    = True
    prefixed_output  = True
    outfile_extension = '.out'
    errfile_extension = '.err'

    # QOS on Booster (boost_usr_prod)
    # https://docs.hpc.cineca.it/hpc/leonardo.html#file-systems-and-data-managment
    # parallel partition: boost_usr_prod
    # GPUs: up to 4 gpus per node
    booster_qos = MappingProxyType({
        'normal': {
            'max_nodes' : 64,
            'min_nodes' : 1,
            'max_hours' : 24.0,
            },
        'boost_qos_dbg': {
            'max_nodes' : 4,
            'min_nodes' : 1,
            'max_hours' : 0.5,   # 30 minuti
            },
        'boost_qos_bprod': {
            'min_nodes' : 65,
            'max_nodes' : 256,
            'max_hours' : 24.0,
            },
        'boost_qos_lprod': {
            'min_nodes' : 1,
            'max_nodes' : 8,
            'max_hours' : 96.0,  # 4 giorni
        },
    })
    # serial partition: lrd_all_serial
    # No GPUs, Hyperthreading x 2, Budget Free, 30800 MB RAM
    serial_partition  = 'lrd_all_serial'
    serial_max_cores  = 4      # 4 core max
    serial_max_hours  = 4.0    # 4 ore

    def post_process_job(self, job: Job) -> None:
        """
        Adjust srun options based on job properties (nodes, processes, threads).
        This is called after the Job object is created and before writing the script.
        """

        # Base srun options: total nodes and total MPI processes
        job.run_options.add(
            N=f'-N {job.nodes}',
            n=f'-n {job.processes}',
            )

        # If OpenMP threads are requested, set -c and cpu binding
        if job.threads > 1:
            job.run_options.add(
                c=f'-c {job.threads}',
                )

            # Only add cpu_bind if not already specified by the user
            if 'cpu_bind' not in job.run_options:
                if job.processes_per_node == self.cores_per_node:
                    # If all cores are used per node, bind by threads
                    cpu_bind = '--cpu-bind=threads'
                else:
                    # Otherwise, bind by cores (more standard)
                    cpu_bind = '--cpu-bind=cores'
                # end if
                job.run_options.add(cpu_bind=cpu_bind)
            # end if
        # end if
    # end def post_process_job

    def write_job_header(self, job: Job) -> str:
        """
        Write the SLURM job script header according to:
          - Booster partition (boost_usr_prod) and its QoS table
          - Serial partition lrd_all_serial for light tests

        Any violation of queue rules (nodes/time/cores/QoS) results in a RuntimeError.
        """

        # Determine if we are using the serial partition.
        # We trigger this mode by setting job.queue = 'lrd_all_serial' in the Job.
        serial_mode = (job.queue == 'serial')

        # Compute total requested hours from days/hours/minutes/seconds
        job.total_hours = (
            job.days * 24
            + job.hours
            + job.minutes / 60.0
            + job.seconds / 3600.0
            )

        if serial_mode:
            # ===== SERIAL MODE: lrd_all_serial =====
            partition = self.serial_partition

            # lrd_all_serial: it is a serial partition, 1 node only
            if job.nodes != 1:
                raise RuntimeError(
                    f'The serial queue (partition=lrd_all_serial) allows exactly 1 node, '
                    f'but job.nodes={job.nodes}.'
                    )

            # Check total cores (processes_per_node * threads)
            ppn = getattr(job, 'processes_per_node', None)
            threads = job.threads if job.threads is not None else 1

            if ppn is not None:
                total_cores = ppn * threads
                if total_cores > self.serial_max_cores:
                    raise RuntimeError(
                        f'The serial queue (partition=lrd_all_serial) allows at most {self.serial_max_cores} cores, '
                        f'but you requested {total_cores} (ppn={ppn}, threads={threads}).'
                        )
            # end if

            # Enforce serial walltime limit
            if job.total_hours > self.serial_max_hours:
                raise RuntimeError(
                    f'Requested runtime ({job.total_hours:.2f} h) exceeds '
                    f'lrd_all_serial limit ({self.serial_max_hours:.2f} h).'
                    )

        else:
            # ===== BOOSTER MODE: boost_usr_prod with QoS table =====
            partition = 'boost_usr_prod'

            # Default QoS if not specified: "normal"
            if job.queue is None:
                job.queue = 'normal'

            # Get QoS rules; if unknown, raise error
            qos_rules = self.booster_qos.get(job.queue)
            if qos_rules is None:
                raise RuntimeError(
                    f'Unknown QoS "{job.queue}" for machine "leonardo". '
                    f'Valid QoS: {", ".join(self.booster_qos.keys())}.'
                    )
            # end if

            min_nodes = qos_rules.get('min_nodes', 1)
            max_nodes = qos_rules.get('max_nodes', None)
            max_hours = qos_rules['max_hours']

            # Enforce node limits
            if job.nodes < min_nodes:
                raise RuntimeError(
                    f'Requested nodes ({job.nodes}) < min ({min_nodes}) '
                    f'for QoS {job.queue}.'
                    )
            # end if

            if max_nodes is not None and job.nodes > max_nodes:
                raise RuntimeError(
                    f'Requested nodes ({job.nodes}) > max ({max_nodes}) '
                    f'for QoS {job.queue}.'
                    )
            # end if

            # Enforce walltime limit
            if job.total_hours > max_hours:
                raise RuntimeError(
                    f'Requested runtime ({job.total_hours:.2f} h) exceeds '
                    f'limit ({max_hours:.2f} h) for QoS {job.queue}.'
                    )
            # end if
        # end if serial_mode

        # ===== Common SLURM header =====
        c  = '#!/bin/bash\n'
        c += f'#SBATCH --job-name={job.name}\n'
        c += f'#SBATCH --account={job.account}\n'
        c += f'#SBATCH --partition={partition}\n'
        c += f'#SBATCH --nodes={job.nodes}\n'
        c += f'#SBATCH --time={job.hours + 24 * job.days:02d}:{job.minutes:02d}:{job.seconds:02d}\n'
        c += f'#SBATCH --output={job.outfile}\n'
        c += f'#SBATCH --error={job.errfile}\n'

        # For Booster mode, add QoS (for "normal" usually no explicit --qos is needed)
        if (not serial_mode) and job.queue is not None and job.queue != 'normal':
            c += f'#SBATCH --qos={job.queue}\n'
        # end if

        # SLURM task and thread configuration (if provided in the Job)
        if getattr(job, 'processes_per_node', None) is not None:
            c += f'#SBATCH --ntasks-per-node={job.processes_per_node}\n'
        # end if
        if job.threads is not None and job.threads > 0:
            c += f'#SBATCH --cpus-per-task={job.threads}\n'
        # end if

        # GPU resources: do NOT request GPUs in serial mode
        if (not serial_mode) and getattr(job, 'gpus_per_node', None) is not None:
            c += f'#SBATCH --gres=gpu:{job.gpus_per_node}\n'
        # end if

        # Set memory per node/cpu (units GiB)
        if getattr(job,'memory_per_node',None) is not None:
            if job.memory_per_node > 0:
                c += f'#SBATCH --mem={job.memory_per_node}G\n'
            elif type(job.memory_per_node) is str:
                c += f'#SBATCH --mem={job.memory_per_node}\n'
        elif getattr(job,'mem_per_cpu',None) is not None:
            if job.memory_per_cpu > 0:
                c += f'#SBATCH --mem-per-cpu={job.mem_per_cpu}G\n'
            elif type(job.memory_per_cpu) is str:
                c += f'#SBATCH --mem-per-cpu={job.mem_per_cpu}\n'
        else: # use all the memory of the node
            c += f'#SBATCH --mem=0\n'
        # end if

        # Additional flags
        if getattr(job,'sbatch_flags',None) is not None:
            if type( job.sbatch_flags ) is str:
                c += f'#SBATCH {job.sbatch_flags}\n'
            elif type( job.sbatch_flags ) is list or type( job.sbatch_flags ) is tuple:
                for s in job.sbatch_flags:
                    if type(s) is str:
                        c += f'#SBATCH {s}\n'
        # end if

        # Mail notifications (if requested)
        if job.email is not None:
            c += f'#SBATCH --mail-user={job.email}\n'
            c += '#SBATCH --mail-type=ALL\n'
        # end if

        c += '\ncd $SLURM_SUBMIT_DIR\n\n'
        c += 'echo "JobID : $SLURM_JOBID"\n'
        c += 'echo "Number of nodes requested: $SLURM_JOB_NUM_NODES"\n'
        c += 'echo "List of nodes assigned to the job: $SLURM_NODELIST"\n\n'

        return c
    # end def write_job_header

# end class Leonardo


# Active
# Andes at ORNL
## Added 19/03/2021 by A Zen
class Andes(Supercomputer):

    name = 'andes'
    requires_account   = True
    batch_capable      = True
    #executable_subfile = True
    prefixed_output    = True
    outfile_extension  = '.output'
    errfile_extension  = '.error'

    def post_process_job(self, job: Job) -> None:
        if job.threads>1:
            job.run_options.add(
                c = f'-c {job.threads}',
                )
            if 'cpu_bind' not in job.run_options:
                if job.processes_per_node==self.cores_per_node:
                    cpu_bind = '--cpu-bind=threads'
                else:
                    cpu_bind = '--cpu-bind=cores'
                #end if
                job.run_options.add(
                    cpu_bind = cpu_bind
                    )
            #end if
        #end if
        job.run_options.add(
            N=f'-N {job.nodes}',
            n=f'-n {job.processes}',
            )
    #end def post_process_job

    def write_job_header(self, job: Job) -> str:
        if job.queue is None:
            job.queue='batch'
        #end if
        base_partition = None
        max_partition = 384
        if job.nodes <= 16:
            max_time = 48
        elif job.nodes <= 64:
            max_time = 36
        else:
            max_time = 3
        job.total_hours = job.days*24 + job.hours + job.minutes/60.0 + job.seconds/3600.0
        if job.total_hours > max_time:   # warn if job will take more than 96 hrs.
            self.warn(f'!!! ATTENTION !!!\n  the maximum runtime on {job.queue} should not be more than {max_time}\n  you requested: {job.total_hours}')
            job.hours   = max_time
            job.minutes =0
            job.seconds =0
        #end if

        c='#!/bin/bash\n'
        c+='#SBATCH --job-name '+str(job.name)+'\n'
        c+='#SBATCH --account='+str(job.account)+'\n'
        c+='#SBATCH -N '+str(job.nodes)+'\n'
        c+=f'#SBATCH -t {str(job.hours+24*job.days).zfill(2)}:{str(job.minutes).zfill(2)}:{str(job.seconds).zfill(2)}\n'
        c+=f'#SBATCH -o {job.outfile}\n'
        c+=f'#SBATCH -e {job.errfile}\n'
        if job.email is not None:
            c+=f'#SBATCH --mail-user {job.email}\n'
            c+='#SBATCH --mail-type ALL\n'
            #c+='#SBATCH --mail-type FAIL\n'
        #end if
        c+='\n'
        c+='cd $SLURM_SUBMIT_DIR\n'
        c+='\n'
        c+='echo JobID : $SLURM_JOBID \n'
        c+='echo Number of nodes requested: $SLURM_JOB_NUM_NODES \n'
        c+='echo List of nodes assigned to the job: $SLURM_NODELIST \n'
        c+='\n'
        return c
    #end def write_job_header
#end class Andes


# Riker CPU partition at OLCF
# https://docs.olcf.ornl.gov/systems/riker_user_guide.html
class Riker(Supercomputer):
    name = 'riker'
    requires_account = True
    batch_capable = True
    prefixed_output = True
    outfile_extension = '.output'
    errfile_extension = '.error'

    def post_process_job(self, job: Job) -> None:
        job.run_options.add(
            N = f'-N {job.nodes}',
            n = f'-n {job.processes}',
            c = f'-c {job.threads}',
            )
        if 'cpu_bind' not in job.run_options:
            job.run_options.add(cpu_bind='--cpu-bind=cores')
        #end if
    #end def post_process_job

    def write_job_header(self, job: Job) -> str:
        if job.queue is None:
            job.queue = 'batch'
        #end if
        if job.queue!='batch' or job.gpus not in (None,0):
            raise ValueError('Riker supports CPU jobs in the batch partition only')
        #end if
        if not 1 <= job.nodes <= self.nodes:
            raise ValueError(f'Riker batch jobs require 1 to {self.nodes} nodes')
        #end if
        max_time_hours = 48 if job.nodes<=8 else 36 if job.nodes<=64 else 3
        total_seconds = ((job.days*24+job.hours)*60+job.minutes)*60+job.seconds
        if total_seconds > max_time_hours*3600:
            raise ValueError(f'Riker batch jobs on {job.nodes} nodes have a {max_time_hours} hour walltime limit')
        #end if
        max_tasks_per_node = (job.processes+job.nodes-1)//job.nodes
        if max_tasks_per_node*job.threads > self.cores_per_node:
            raise ValueError('Riker CPU jobs cannot request more than 128 cores per node')
        #end if

        c = '#!/bin/bash\n'
        c+=f'#SBATCH --job-name {job.name}\n'
        c+=f'#SBATCH --account={job.account}\n'
        c+=f'#SBATCH --partition={job.queue}\n'
        c+=f'#SBATCH -N {job.nodes}\n'
        # Riker shares nodes: reserve the same ranks and threads as the job step.
        # Memory is assigned by Slurm in proportion to the requested CPU cores.
        c+=f'#SBATCH --ntasks={job.processes}\n'
        if job.processes_per_node is not None:
            c+=f'#SBATCH --ntasks-per-node={job.processes_per_node}\n'
        #end if
        c+=f'#SBATCH --cpus-per-task={job.threads}\n'
        c+=f'#SBATCH -t {job.sbatch_walltime()}\n'
        c+=f'#SBATCH -o {job.outfile}\n'
        c+=f'#SBATCH -e {job.errfile}\n'
        if job.email is not None:
            c+=f'#SBATCH --mail-user {job.email}\n'
            c+='#SBATCH --mail-type ALL\n'
        #end if
        c+='\ncd $SLURM_SUBMIT_DIR\n\n'
        return c
    #end def write_job_header
#end class Riker

# Active
## Added 05/04/2022 by A Zen
class Archer2(Supercomputer):
    # https://docs.archer2.ac.uk/user-guide/hardware/

    name = 'archer2'
    requires_account   = True
    batch_capable      = True
    #executable_subfile = True
    prefixed_output    = True
    outfile_extension  = '.output'
    errfile_extension  = '.error'

    def post_process_job(self, job: Job) -> None:
        job.run_options.add(
            distribution='--distribution=block:block',
            hint='--hint=nomultithread',
            N=f'-N {job.nodes}',
            n=f'-n {job.processes}',
            )
        if job.threads>1:
            job.run_options.add(
                c = f'-c {job.threads}',
                )
#           if 'cpu_bind' not in job.run_options:
#               if job.processes_per_node==self.cores_per_node:
#                   cpu_bind = '--cpu-bind=threads'
#               else:
#                   cpu_bind = '--cpu-bind=cores'
#               #end if
#               job.run_options.add(
#                   cpu_bind = cpu_bind
#                   )
            #end if
        #end if
    #end def post_process_job

    def write_job_header(self, job: Job) -> str:
        if job.qos is None:
            job.qos='standard'
        #end if
        base_partition = None
        if job.qos == 'long':
            max_time = 48
            max_partition = 64
        elif 'short' in job.qos:
            max_time = 20.0/60.0
            max_partition = 32
        else:
            max_time = 24
            max_partition = 1024
        #end if
        job.total_hours = job.days*24 + job.hours + job.minutes/60.0 + job.seconds/3600.0
        if job.total_hours > max_time:
            self.warn(f'!!! ATTENTION !!!\n  the maximum runtime on {job.queue} should not be more than {max_time}\n  you requested: {job.total_hours}')
            job.hours   = max_time
            job.minutes =0
            job.seconds =0
        #end if
        if job.nodes > max_partition:
            self.warn(f'!!! ATTENTION !!!\n  the maximum nodes on {job.queue} should not be more than {max_partition}\n  you requested: {job.nodes}')
            job.nodes   = max_partition
        #end if

        c='#!/bin/bash\n'
        c+='#SBATCH --job-name '+str(job.name)+'\n'
        c+='#SBATCH --account='+str(job.account)+'\n'
        c+='#SBATCH -N '+str(job.nodes)+'\n'
        c+=f'#SBATCH --ntasks-per-node={job.processes_per_node}\n'
        c+=f'#SBATCH --cpus-per-task={job.threads}\n'
        c+=f'#SBATCH -t {str(job.hours+24*job.days).zfill(2)}:{str(job.minutes).zfill(2)}:{str(job.seconds).zfill(2)}\n'
        c+=f'#SBATCH -o {job.outfile}\n'
        c+=f'#SBATCH -e {job.errfile}\n'
        c+='#SBATCH --partition=standard\n'
        c+=f'#SBATCH --qos={job.qos}\n'
        if job.email is not None:
            c+=f'#SBATCH --mail-user {job.email}\n'
            c+='#SBATCH --mail-type ALL\n'
            #c+='#SBATCH --mail-type FAIL\n'
        #end if
        c+='\n'
        #c+='cd $SLURM_SUBMIT_DIR\n'
        #c+='\n'
        c+='echo JobID : $SLURM_JOBID\n'
        c+='echo Number of nodes requested: $SLURM_JOB_NUM_NODES\n'
        c+='echo List of nodes assigned to the job: $SLURM_NODELIST\n'
        c+='\n'
        return c
    #end def write_job_header
#end class Archer2

# Unknown
class Tomcat3(Supercomputer):
    name             = 'tomcat3'
    requires_account = False
    batch_capable    = True
    redirect_output  = True

    def write_job_header(self, job: Job) -> str:
        if job.queue is None:
            job.queue = 'tomcat'
        #end if
        c = '#!/bin/bash -l\n'
        c+=f'#SBATCH -J {job.name}\n'
        c+=f'#SBATCH -N {job.nodes}\n'
        c+=f'#SBATCH -t {job.sbatch_walltime()}\n'
        c+=f'#SBATCH -p {job.queue}\n'
        if job.email is not None:
            c+=f'#SBATCH --mail-user {job.email}\n'
            c+='#SBATCH --mail-type ALL\n'
        #end if
        c+='#. /home/rcohen/.bashrc\n'
        if len(job.presub)==0:
            c+='unalias cd; source /mnt/beegfs/intel/parallel_studio_xe_2019.3.062/bin/psxevars.sh\n'
            c+='ulimit -a\n'
        #end if
        return c
    #end def write_job_header
#end class Tomcat3


# Active
# Polaris at ANL
class Polaris(Supercomputer):
    name = 'polaris'
    requires_account = True
    batch_capable    = True
    special_bundling = True

    def post_process_job(self, job: Job) -> None:
        if len(job.run_options)==0:
            opt = obj(
                ppn     = f'--ppn {job.processes_per_node}',
                depth   = f'--depth={job.threads}',
                cpubind = '--cpu-bind depth',
                threads = f'--env OMP_NUM_THREADS={job.threads}',
                )
            job.run_options.add(**opt)
        #end if
    #end def post_process_job

    def write_job_header(self, job: Job) -> str:
        if job.queue is None:
            job.queue = 'prod'
        #end if
        if job.filesystems is None:
            job.filesystems = 'home:eagle:grand'
        #end if
        c= '#!/bin/sh\n'
        c+=f'#PBS -l select={job.nodes}:system=polaris\n'
        c+='#PBS -l place=scatter\n'
        c+=f'#PBS -l filesystems={job.filesystems}\n'
        c+=f'#PBS -l walltime={job.pbs_walltime()}\n'
        c+=f'#PBS -A {job.account}\n'
        c+=f'#PBS -q {job.queue}\n'
        c+=f'#PBS -N {job.name}\n'
        c+='#PBS -k doe\n'
        c+=f'#PBS -o {job.outfile}\n'
        c+=f'#PBS -e {job.errfile}\n'
        c+='\n'
        c+='cd ${PBS_O_WORKDIR}\n'

        return c
    #end def write_job_header
    def specialized_bundle_commands(
        self,
        job      : Job,
        launcher : str,
        serial   : bool,
        ) -> str:
        c = ''
        j0 = job.bundled_jobs[0]
        c+=f'split --lines={j0.nodes} --numeric-suffixes=1 --suffix-length=3 $PBS_NODEFILE local_hostfile.\n'
        c+='\n'
        lhfiles = ['local_hostfile.'+str(n+1).zfill(3) for n in range(len(job.bundled_jobs))]
        for j,lh in zip(job.bundled_jobs,lhfiles):
            c+=f'cp {lh} {j.abs_subdir}\n'
        #end for
        for j,lh in zip(job.bundled_jobs,lhfiles):
            j.run_options.add(hostfile='--hostfile '+lh)
            c+='\ncd '+j.abs_subdir+'\n'
            c+=j.run_command(launcher,redirect=True,serial=serial)+'\n'
        #end for
        c+='\nwait\n'
        return c
    #end def specialized_bundle_commands
#end class Polaris

# Active
# Aurora at ANL
class Aurora(Supercomputer):
    name = 'aurora'
    requires_account = True
    batch_capable    = True
    special_bundling = True

    def pre_process_job(self, job: Job) -> None:
        # Set default queue and node type
        if job.queue is None:
            job.queue = 'prod'
        #end if
        if job.filesystems is None:
            job.filesystems = 'flare'
        #end if
        if job.constraint is None:
            job.constraint = 'cpu'
        #end if
        # Account for dual nature of Perlmutter
        if 'cpu' in job.constraint:
            self.procs_per_node = 2
            self.cores_per_node = 102
            self.ram_per_node   = 1024
        elif 'gpu' in job.constraint:
            self.procs_per_node = 1
            self.cores_per_node = 102
            self.ram_per_node   = 768
            self.gpus_per_node  = 6
        else:
            msg = 'CPU or GPU constraint must be specified for Aurora'
            raise ValueError(msg)
        #end if
    #end def pre_process_job

    def post_process_job(self, job: Job) -> None:
        if len(job.run_options)==0:
            if 'cpu' in job.constraint:
                threads = f'--env OMP_NUM_THREADS={job.threads} --env OMP_PLACES=cores'
                cpubind = '--cpu-bind depth'
            elif 'gpu' in job.constraint:
                threads = f'--env OMP_NUM_THREADS={job.threads}'
                cpubind = '--cpu-bind=list'
                ind = 1
                for _ in range(job.processes_per_node):
                    cpubind += f':{ind}-{ind + job.threads - 1}'
                    if ind + 2*(job.threads - 1) > 53 and ind < 53:
                        ind = 53
                    else:
                        ind += job.threads
                # end for

            else:
                msg = 'CPU or GPU constraint must be specified for Aurora'
                raise ValueError(msg)
            #end if

            opt = obj(
                ppn     = f'--ppn {job.processes_per_node}',
                depth   = f'--depth={job.threads}',
                cpubind = cpubind,
                threads = threads,
                # affinity= '/soft/tools/mpi_wrapper_utils/gpu_tile_compact.sh',
                )
            job.run_options.add(**opt)
        #end if
    #end def post_process_job

    def write_job_header(self, job: Job) -> str:
        c= '#!/bin/sh\n'
        c+=f'#PBS -l select={job.nodes}\n'
        c+='#PBS -l place=scatter\n'
        c+=f'#PBS -l filesystems={job.filesystems}\n'
        c+=f'#PBS -l walltime={job.pbs_walltime()}\n'
        c+=f'#PBS -A {job.account}\n'
        c+=f'#PBS -q {job.queue}\n'
        c+=f'#PBS -N {job.name}\n'
        c+='#PBS -k doe\n'
        c+=f'#PBS -o {job.outfile}\n'
        c+=f'#PBS -e {job.errfile}\n'
        c+='\n'
        c+='cd ${PBS_O_WORKDIR}\n'
        if 'gpu' in job.constraint:
            c+='export MPICH_GPU_SUPPORT_ENABLED=1\n'
        return c
    #end def write_job_header
    def specialized_bundle_commands(
        self,
        job      : Job,
        launcher : str,
        serial   : bool,
        ) -> str:
        c = ''
        j0 = job.bundled_jobs[0]
        c+=f'split --lines={j0.nodes} --numeric-suffixes=1 --suffix-length=3 $PBS_NODEFILE local_hostfile.\n'
        c+='\n'
        lhfiles = ['local_hostfile.'+str(n+1).zfill(3) for n in range(len(job.bundled_jobs))]
        for j,lh in zip(job.bundled_jobs,lhfiles):
            c+=f'cp {lh} {j.abs_subdir}\n'
        #end for
        for j,lh in zip(job.bundled_jobs,lhfiles):
            j.run_options.add(hostfile='--hostfile '+lh)
            c+='\ncd '+j.abs_subdir+'\n'
            c+=j.run_command(launcher,redirect=True,serial=serial)+'\n'
        #end for
        c+='\nwait\n'
        return c
    #end def specialized_bundle_commands
#end class Aurora

# Active
# Improv at ANL (LCRC)
class Improv(Supercomputer):
    name = 'improv'
    requires_account = True
    batch_capable    = True

    def post_process_job(self, job: Job) -> None:
        if len(job.run_options)==0:
            opt = obj(
                mapby   = f'--map-by ppr:{job.processes_per_proc}:package',
                bindto = '--bind-to socket',
                )
            job.run_options.add(**opt)
        #end if
        if job.threads>1 and job.env is None:
            job.set_environment(
                OMP_PLACES    = 'cores',
                OMP_PROC_BIND = 'close',
                )
        #end if

    #end def post_process_job

    def write_job_header(self, job: Job) -> str:
        if job.queue is None:
            job.queue = 'compute'
        #end if
        c= '#!/bin/bash -l\n'
        if job.threads>1:
            c+=f'#PBS -l select={job.nodes}:ncpus=128:mpiprocs={job.processes_per_node}:ompthreads={job.threads}\n'
        else:
            c+=f'#PBS -l select={job.nodes}:ncpus=128:mpiprocs={job.processes}\n'
        #end if
        c+=f'#PBS -l walltime={job.pbs_walltime()}\n'
        c+=f'#PBS -A {job.account}\n'
        c+=f'#PBS -q {job.queue}\n'
        c+=f'#PBS -N {job.name}\n'
        c+='#PBS -k doe\n'
        c+=f'#PBS -o {job.outfile}\n'
        c+=f'#PBS -e {job.errfile}\n'
        c+='\n'
        c+='cd ${PBS_O_WORKDIR}\n'
        return c
    #end def write_job_header
#end class Improv


# Active
# Kagayaki at JAIST
## Added 05/04/2023 by Tom Ichibha
class Kagayaki(Supercomputer):
    name = 'kagayaki'
    requires_account = False
    batch_capable    = True
    special_bundling = False

    def process_job_options(self, job: Job) -> None:
        # job.run_options.add(nodefile='-machinefile $PBS_NODEFILE', np='-np '+str(job.processes))
        opt = obj(
            nodefile='-machinefile $PBS_NODEFILE',
            omp='-x OMP_NUM_THREADS',
            np=f'-np {job.processes}',
            )
        job.run_options.add(**opt)

    def write_job_header(self, job: Job) -> str:
        ppn = 16 if job.queue in {'Default', 'SINGLE', 'LONG', 'DEFAULT'} else 128
        c=''
        c+='#!/bin/bash\n'
        if (job.queue is not None):
            c+='#PBS -q ' + job.queue + '\n'
        c+='#PBS -N ' + job.name + '\n'
        c+='#PBS -o ' + job.outfile +'\n'
        c+='#PBS -e ' + job.errfile + '\n'
        c+=f'#PBS -l select={job.nodes}:ncpus={ppn}:mpiprocs={ppn}\n'
        c+='cd $PBS_O_WORKDIR\n'
        c+='export OMP_NUM_THREADS=' + str(job.threads) + '\n'
        return c
    #end def write_job_header
#end class Kagayaki


# Active
# Kestrel at NREL
class Kestrel(Supercomputer):
    name = 'kestrel'
    requires_account = True
    batch_capable    = True

    def write_job_header(self, job: Job) -> str:
        if job.queue is None:
            job.queue = 'regular'
        #end if
        c='#!/bin/bash\n'
        c+='#SBATCH -A '+job.account+'\n'
        c+='#SBATCH -p '+job.queue+'\n'
        c+='#SBATCH -J '+str(job.name)+'\n'
        c+='#SBATCH -t '+job.sbatch_walltime()+'\n'
        c+='#SBATCH -N '+str(job.nodes)+'\n'
        c+=f'#SBATCH --ntasks-per-node={job.processes_per_node}\n'
        c+=f'#SBATCH --cpus-per-task={job.threads}\n'
        c+='#SBATCH -o '+job.outfile+'\n'
        c+='#SBATCH -e '+job.errfile+'\n'
        if job.user_env:
            c+='#SBATCH --export=ALL\n'   # equiv to PBS -V
        else:
            c+='#SBATCH --export=NONE\n'
        #end if
        c+='''
echo $SLURM_SUBMIT_DIR
cd $SLURM_SUBMIT_DIR
'''
        return c
    #end def write_job_header
#end class Kestrel


# Active
# Lassen at LLNL
class Lassen(Supercomputer):

    name = 'lassen'
    requires_account = True
    batch_capable    = True

    def post_process_job(self, job: Job) -> None:
        # add the options only if the user has not supplied options
        if len(job.run_options)==0:
            opt = obj(
                nodes = f'-N {job.nodes}',
                tasks = f'-T {job.processes_per_node}',
                )
            if job.threads>1:
                opt.threads = f'--threads={job.threads}'
            #end if
            if job.gpus is None:
                job.gpus = 4# gpus to use per node
            #end if
            #if job.alloc_flags is None:
            #    job.alloc_flags = 'smt1'
            ##end if
            if job.gpus==0:
                pass
            else:
                opt.mgpu = '-M "-gpu"'
            #end if
            job.run_options.add(**opt)
        #end if
    #end def post_process_job

    def write_job_header(self, job: Job) -> str:
        c ='#!/bin/bash\n'
        c+=f'#BSUB -G {job.account}\n'
        if job.queue is not None:
            c+=f'#BSUB -q {job.queue}\n'
        #end if
        c+=f'#BSUB -J {job.name}\n'
        c+=f'#BSUB -o {job.outfile}\n'
        c+=f'#BSUB -e {job.errfile}\n'
        c+=f'#BSUB -W {job.lsf_walltime()}\n'
        c+=f'#BSUB -nnodes {job.nodes}\n'
        #if job.alloc_flags is not None:
        #    c+='#BSUB -alloc_flags "{0}"\n'.format(job.alloc_flags)
        ##end if
        return c
    #end def write_job_header

    def read_process_id(self, output: str) -> int | None:
        pid = None
        tokens = output.split()
        for t in tokens:
            if t.startswith('<'):
                spid = t.strip('<>').strip()
                if spid.isdigit():
                    pid = int(spid)
                    break
                #end if
            #end if
        #end for
        return pid
    #end def read_process_id
#end class Lassen


# Ruby at LLNL
class Ruby(Supercomputer):
    name = 'ruby'
    requires_account = True
    batch_capable    = True

    def write_job_header(self, job: Job) -> str:
        if job.queue is None:
            job.queue = 'regular'
        #end if
        c='#!/bin/bash\n'
        c+='#SBATCH -A '+job.account+'\n'
        c+='#SBATCH -p '+job.queue+'\n'
        c+='#SBATCH -J '+str(job.name)+'\n'
        c+='#SBATCH -t '+job.sbatch_walltime()+'\n'
        c+='#SBATCH -N '+str(job.nodes)+'\n'
        c+=f'#SBATCH --ntasks-per-node={job.processes_per_node}\n'
        c+=f'#SBATCH --cpus-per-task={job.threads}\n'
        c+='#SBATCH -o '+job.outfile+'\n'
        c+='#SBATCH -e '+job.errfile+'\n'
        if job.user_env:
            c+='#SBATCH --export=ALL\n'
        else:
            c+='#SBATCH --export=NONE\n'
        #end if
        c+='''
echo $SLURM_SUBMIT_DIR
cd $SLURM_SUBMIT_DIR
'''
        return c
    #end def write_job_header
#end class Ruby





#Known machines
#  workstations
for cores in range(1,128+1):
    Workstation('ws'+str(cores),cores,'mpirun'),
#end for
#  supercomputers and clusters
#            nodes sockets cores ram qslots  qlaunch  qsubmit     qstatus    qdelete
Leonardo(     3456,   1,    32,  512, 1000,   'srun',   'sbatch',  'squeue', 'scancel')
Jaguar(      18688,   2,     8,   32,  100,  'aprun',     'qsub',   'qstat',    'qdel')
Kraken(       9408,   2,     6,   16,  100,  'aprun',     'qsub',   'qstat',    'qdel')
Golub(          512,  2,     6,   32, 1000, 'mpirun',     'qsub',   'qstat',    'qdel')
OIC5(           28,   2,    16,  128, 1000, 'mpirun',     'qsub',   'qstat',    'qdel')
Cori(         9688,   1,    68,   96,  100,   'srun',   'sbatch',  'squeue', 'scancel')
BlueWatersXK( 3072,   1,    16,   32,  100,  'aprun',     'qsub',   'qstat',    'qdel')
BlueWatersXE(22640,   2,    16,   64,  100,  'aprun',     'qsub',   'qstat',    'qdel')
Titan(       18688,   1,    16,   32,  100,  'aprun',     'qsub',   'qstat',    'qdel')
EOS(           744,   2,     8,   64, 1000,  'aprun',     'qsub',   'qstat',    'qdel')
Vesta(        2048,   1,    16,   16,   10, 'runjob',     'qsub',  'qstata',    'qdel')
Cetus(        1024,   1,    16,   16,   10, 'runjob',     'qsub',  'qstata',    'qdel')
Mira(        49152,   1,    16,   16,   10, 'runjob',     'qsub',  'qstata',    'qdel')
Cooley(        126,   2,     6,  384,   10, 'mpirun',     'qsub',  'qstata',    'qdel')
Theta(        4392,   1,    64,  192, 1000,  'aprun',     'qsub',  'qstata',    'qdel')
Lonestar(    22656,   2,     6,   12,  128,  'ibrun',     'qsub',   'qstat',    'qdel')
Matisse(        20,   2,     8,   64,    2, 'mpirun',   'sbatch',   'sacct', 'scancel')
Komodo(         24,   2,     6,   48,    2, 'mpirun',   'sbatch',   'sacct', 'scancel')
Amos(         5120,   1,    16,   16,  128,   'srun',   'sbatch',   'sacct', 'scancel')
Eclipse(      1488,   2,    18,  128, 1000,   'srun',   'sbatch',  'squeue', 'scancel')
Attaway(      1488,   2,    18,  192, 1000,   'srun',   'sbatch',  'squeue', 'scancel')
Manzano(      1488,   2,    24,  192, 1000,   'srun',   'sbatch',  'squeue', 'scancel')
Ghost(         740,   2,    18,  128, 1000,   'srun',   'sbatch',  'squeue', 'scancel')
Amber(        1496,   2,    56,  256, 1000,   'srun',   'sbatch',  'squeue', 'scancel')
Solo(          374,   2,    18,  128, 1000,   'srun',   'sbatch',  'squeue', 'scancel')
Flight(        744,   2,    56,  256, 1000,   'srun',   'sbatch',  'squeue', 'scancel')
Hops(           64,   2,    56,  256, 1000,   'srun',   'sbatch',  'squeue', 'scancel')
SuperMUC(      512,   1,    28,  256,    8,'mpiexec', 'llsubmit',     'llq','llcancel')
Stampede2(    4200,   1,    68,   96,   50,  'ibrun',   'sbatch',  'squeue', 'scancel')
CadesMoab(     156,   2,    18,  128,  100, 'mpirun',     'qsub',   'qstat',    'qdel')
CadesSlurm(    156,   2,    18,  128,  100, 'mpirun',   'sbatch',  'squeue', 'scancel')
Summit(       4608,   2,    21,  512,  100,  'jsrun',     'bsub',   'bjobs',   'bkill')
Rhea(          512,   2,     8,  128, 1000,   'srun',   'sbatch',  'squeue', 'scancel')
Andes(         704,   2,    16,  256, 1000,   'srun',   'sbatch',  'squeue', 'scancel')
Riker(         128,   2,    64, 2200,    4,   'srun',   'sbatch',  'squeue', 'scancel')
Tomcat3(         8,   1,    64,  192, 1000, 'mpirun',   'sbatch',   'sacct', 'scancel')
SuperMUC_NG(  6336,   1,    48,   96, 1000,'mpiexec',   'sbatch',   'sacct', 'scancel')
Archer2(      5860,   2,    64,  512, 1000,   'srun',   'sbatch',  'squeue', 'scancel')
Polaris(       560,   1,    32,  512,    8,'mpiexec',     'qsub',   'qstat',    'qdel')
Kagayaki(      240,   2,    64,  512,   20, 'mpirun',     'qsub',   'qstat',    'qdel')
Perlmutter(   3072,   2,   128,  512, 5000,   'srun',   'sbatch',  'squeue', 'scancel')
Improv(        825,   2,    64,  256,  100, 'mpirun',     'qsub',   'qstat',    'qdel')
Lassen(        756,   2,    21,  512,  100,   'lrun',     'bsub',   'bjobs',   'bkill')
Ruby(         1480,   2,    28,  192,  100,   'srun',   'sbatch',  'squeue', 'scancel')
Kestrel(      2144,   2,    52,  256,  100,   'srun',   'sbatch',  'squeue', 'scancel')
Inti(           13,   2,    64,  256,  100,   'srun',   'sbatch',  'squeue', 'scancel')
Baseline(      128,   2,    64,  512,  100,   'srun',   'sbatch',  'squeue', 'scancel')
Besms(         166,   2,    96,  768, 1000,   'srun',   'sbatch',  'squeue', 'scancel')
Frontier(     9856,   4,    14,   64,   30,   'srun',   'sbatch',  'squeue', 'scancel')
Aurora(      10624,   2,   102,  512, 1000,'mpiexec',     'qsub',   'qstat',    'qdel')
Eldorado(      384,   4,    24,  512, 1000)

#machine accessor functions
get_machine_name = Machine.get_hostname
get_machine      = Machine.get

#rename Job with lowercase
job=Job
