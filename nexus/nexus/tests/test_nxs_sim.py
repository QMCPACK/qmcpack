import datetime as dt
import pickle
import shutil
import sys
from pathlib import Path

import pytest

from ..nexus_base import NexusUnpickler, nexus_config
from ..testing import clear_all_sims, execute
from . import TEST_DIR, NexusTestOrder, isolate_nexus_core
from .test_simulation_module import TEST_FILES, get_sim

pytestmark = pytest.mark.order(NexusTestOrder.NXS_SIM)

EXE = TEST_DIR.parent / "bin/nxs-sim"

@isolate_nexus_core
def test_sim(tmp_path):
    nexus_config.local_directory  = str(tmp_path)
    nexus_config.remote_directory = str(tmp_path)
    nexus_config.file_locations = nexus_config.file_locations + [str(tmp_path)]

    nexus_config.runs    = ''
    nexus_config.results = ''

    sim = get_sim()

    sim.create_directories()

    sim.save_image()

    simp_path = (tmp_path / sim.imlocdir / 'sim.p').resolve()
    assert(simp_path.is_file())


    # initial simulation state
    command = sys.executable+f' {EXE} show {simp_path}'

    out,err,rc = execute(command)

    out_ref = f'''
./{simp_path.relative_to(Path.cwd(), walk_up=True)}
  created_directories: True
  got_dependencies:    False
  setup:               False
  sent_files:          False
  submitted:           False
  finished:            False
  failed:              False
  got_output:          False
  analyzed:            False
  exited_queue:        False
  timed_out:           False
'''

    assert(out.strip() == out_ref.strip())


    # final simulation state
    command = sys.executable+f' {EXE} complete {simp_path}'
    out,err,rc = execute(command)

    command = sys.executable+f' {EXE} show {simp_path}'
    out,err,rc = execute(command)

    out_ref = f'''
./{simp_path.relative_to(Path.cwd(), walk_up=True)}
  created_directories: True
  got_dependencies:    True
  setup:               True
  sent_files:          True
  submitted:           True
  finished:            True
  failed:              False
  got_output:          True
  analyzed:            True
  exited_queue:        True
  timed_out:           True
'''

    assert(out.strip() == out_ref.strip())


    # intermediate simulation state 1
    command = sys.executable+f' {EXE} reset {simp_path}'
    out,err,rc = execute(command)

    command = sys.executable+f' {EXE} set setup sent_files submitted {simp_path}'
    out,err,rc = execute(command)

    command = sys.executable+f' {EXE} show {simp_path}'
    out,err,rc = execute(command)

    out_ref = f'''
./{simp_path.relative_to(Path.cwd(), walk_up=True)}
  created_directories: False
  got_dependencies:    False
  setup:               True
  sent_files:          True
  submitted:           True
  finished:            False
  failed:              False
  got_output:          False
  analyzed:            False
  exited_queue:        False
  timed_out:           False
        '''

    assert(out.strip() == out_ref.strip())

    # intermediate simulation state 2
    command = sys.executable+f' {EXE} complete {simp_path}'
    out,err,rc = execute(command)

    command = sys.executable+f' {EXE} unset got_output analyzed {simp_path}'
    out,err,rc = execute(command)

    command = sys.executable+f' {EXE} show {simp_path}'
    out,err,rc = execute(command)

    out_ref = f'''
./{simp_path.relative_to(Path.cwd(), walk_up=True)}
  created_directories: True
  got_dependencies:    True
  setup:               True
  sent_files:          True
  submitted:           True
  finished:            True
  failed:              False
  got_output:          False
  analyzed:            False
  exited_queue:        True
  timed_out:           True
'''

    assert(out.strip() == out_ref.strip())

    clear_all_sims()
#end def test_sim


@isolate_nexus_core
def test_sim_clears_timestamps(tmp_path):
    nexus_config.local_directory  = str(tmp_path)
    nexus_config.remote_directory = str(tmp_path)
    nexus_config.file_locations = [*nexus_config.file_locations, str(tmp_path)]

    nexus_config.runs    = ""
    nexus_config.results = ""

    sim = get_sim()

    sim.create_directories()
    assert("created_directories" in sim.timestamps)
    initial_created_dirs = dt.datetime.fromisoformat(
        sim.timestamps["created_directories"]
    )

    sim.save_image()

    simp_path = (tmp_path / sim.imlocdir / "sim.p").resolve()
    assert(simp_path.is_file())


    # Show initial sim state
    command = f"{sys.executable} {EXE} show {simp_path}"

    out, *_ = execute(command)

    out_ref = f"""
./{simp_path.relative_to(Path.cwd(), walk_up=True)}
  created_directories: True
  got_dependencies:    False
  setup:               False
  sent_files:          False
  submitted:           False
  finished:            False
  failed:              False
  got_output:          False
  analyzed:            False
  exited_queue:        False
  timed_out:           False
"""

    assert(out.strip() == out_ref.strip())

    # Set some flags to True
    flags = ("created_directories", "setup", "sent_files", "submitted")
    command = (
        f"{sys.executable} {EXE} set -v {simp_path} {' '.join(flags)}"
    )
    out, *_ = execute(command)

    out_ref = f"""
Loading sim images:
  ./{simp_path.relative_to(Path.cwd(), walk_up=True)}
Done!

./{simp_path.relative_to(Path.cwd(), walk_up=True)}
  created_directories: True -> True
  setup:               False -> True (and adding timestamp)
  sent_files:          False -> True (and adding timestamp)
  submitted:           False -> True (and adding timestamp)
Changes completed.
"""

    assert(out.strip() == out_ref.strip())

    # Make sure timestamps were actually set
    sim.load_image(simp_path)

    assert(set(sim.timestamps.keys()) == set(flags))
    assert(all(i is not None for i in sim.timestamps.values()))

    # Make sure the original timestamp was not touched
    new_created_dirs = dt.datetime.fromisoformat(
        sim.timestamps["created_directories"]
    )
    assert(new_created_dirs == initial_created_dirs)

    initial_submitted = dt.datetime.fromisoformat(sim.timestamps["submitted"])

    # Set some flags to False
    flags = ("created_directories", "setup", "sent_files")
    command = (
        f"{sys.executable} {EXE} unset -v {simp_path} {' '.join(flags)}"
    )
    out, *_ = execute(command)

    out_ref = f"""
Loading sim images:
  ./{simp_path.relative_to(Path.cwd(), walk_up=True)}
Done!

./{simp_path.relative_to(Path.cwd(), walk_up=True)}
  created_directories: True -> False (and removing timestamp)
  setup:               True -> False (and removing timestamp)
  sent_files:          True -> False (and removing timestamp)
Changes completed.
"""

    sim.load_image(simp_path)

    # We want to make sure we've removed all appropriate timestamps
    assert(set(sim.timestamps.keys()) == {"submitted"})
    assert(all(i is not None for i in sim.timestamps.values()))

    # Make sure the original timestamp was not touched
    new_submitted = dt.datetime.fromisoformat(sim.timestamps["submitted"])
    assert(initial_submitted == new_submitted)
#end def test_sim_clears_timestamps


@isolate_nexus_core
def test_sim_handles_old_pickles(tmp_path):
    sim = get_sim()

    simp_path = Path(shutil.copy(TEST_FILES["old_sim_image"], tmp_path / "sim.p"))

    with open(simp_path, "rb") as pkl:
        old_pkl = vars(NexusUnpickler(pkl).load())

    assert("timestamps" not in old_pkl)

    # Show initial sim state
    command = f"{sys.executable} {EXE} show {simp_path}"

    out, *_ = execute(command)

    out_ref = f"""
./{simp_path.relative_to(Path.cwd(), walk_up=True)}
  created_directories: None
  got_dependencies:    None
  setup:               True
  sent_files:          True
  submitted:           True
  finished:            True
  failed:              False
  got_output:          True
  analyzed:            True
  exited_queue:        None
  timed_out:           None
"""

    assert(out.strip() == out_ref.strip())

    # Set some flags to True to cause timestamps to get added
    flags = ("created_directories", "setup", "sent_files", "submitted")
    command = (
        f"{sys.executable} {EXE} set -v {simp_path} {' '.join(flags)}"
    )
    out, *_ = execute(command)

    out_ref = f"""
Loading sim images:
  ./{simp_path.relative_to(Path.cwd(), walk_up=True)}
Done!

./{simp_path.relative_to(Path.cwd(), walk_up=True)}
  Image is missing timestamps, adding...
  created_directories: None -> True (and adding timestamp)
  setup:               True -> True (and adding timestamp)
  sent_files:          True -> True (and adding timestamp)
  submitted:           True -> True (and adding timestamp)
Changes completed.
"""

    assert(out.strip() == out_ref.strip())

    # Make sure timestamps were actually set
    with open(simp_path, "rb") as pkl:
        modified_pkl = NexusUnpickler(pkl).load()

    assert(isinstance(modified_pkl, dict))

    assert("timestamps" in modified_pkl)
    assert(set(modified_pkl["timestamps"].keys()) == set(flags))
    assert(all(i is not None for i in modified_pkl["timestamps"].values()))
