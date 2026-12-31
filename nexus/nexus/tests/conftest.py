"""Shared workflow fixtures that restore global state and stop owned processes."""

import subprocess
from copy import deepcopy
from types import SimpleNamespace

import pytest

from ..machines import Job, Machine, Workstation
from ..nexus_base import nexus_config
from ..project_manager import ProjectManager
from ..simulation import Simulation

# Show missing and incorrect dependency values in shared DAG checks.
pytest.register_assert_rewrite(f'{__package__}.workflow_support')


@pytest.fixture
def workflow_context(tmp_path, monkeypatch):
    # Polling behavior is independent of forced whole-interpreter collection.
    monkeypatch.setattr('gc.collect', lambda: 0)
    # Logging handlers own locks/streams and must be restored by identity.
    config = {name: (nexus_config.main_log_handler if name == 'main_log_handler'
                     else deepcopy(getattr(nexus_config, name)))
              for name in type(nexus_config).__slots__}
    old_sims = Simulation.all_sims
    old_directories = deepcopy(Simulation.sim_directories)
    old_count = Simulation.sim_count
    old_job_count = Job.job_count
    Simulation.clear_all_sims()
    machine = Workstation('workflow_test_ws4', 4, 'mpirun')
    monkeypatch.setattr(ProjectManager, 'machine', machine)
    monkeypatch.setattr(Job, 'machine', machine.name)
    nexus_config.restore_defaults()
    nexus_config.local_directory  = str(tmp_path)
    nexus_config.remote_directory = str(tmp_path)
    nexus_config.sleep            = 0.005
    nexus_config.quiet            = True
    context = SimpleNamespace(root=tmp_path, machine=machine, event_log=tmp_path/'events.jsonl')
    try:
        yield context
    finally:
        for process in list(machine.processes.values()):
            child = process.popen if 'popen' in process else None
            if child is not None and child.poll() is None:
                child.terminate()
                try:
                    child.wait(timeout=2)
                except subprocess.TimeoutExpired:
                    child.kill()
                    child.wait(timeout=2)
        Machine.machines.pop(machine.name)
        for name, value in config.items():
            setattr(nexus_config, name, value)
        Simulation.clear_all_sims()
        Simulation.all_sims = old_sims
        Simulation.sim_directories.update(old_directories)
        Simulation.sim_count = old_count
        Job.job_count        = old_job_count
#end def workflow_context
