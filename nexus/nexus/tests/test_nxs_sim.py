import sys
from pathlib import Path

import pytest

from ..nexus_base import nexus_config
from ..testing import clear_all_sims, execute
from . import TEST_DIR, NexusTestOrder, isolate_nexus_core
from .test_simulation_module import get_sim

pytestmark = pytest.mark.order(NexusTestOrder.NXS_SIM)


@isolate_nexus_core
def test_sim(tmp_path):
    nexus_config.local_directory  = str(tmp_path)
    nexus_config.remote_directory = str(tmp_path)
    nexus_config.file_locations = nexus_config.file_locations + [str(tmp_path)]

    nexus_config.runs    = ''
    nexus_config.results = ''

    exe = TEST_DIR.parent / "bin/nxs-sim"

    sim = get_sim()

    sim.create_directories()

    sim.save_image()

    simp_path = (tmp_path / sim.imlocdir / 'sim.p').resolve()
    assert(simp_path.is_file())


    # initial simulation state
    command = sys.executable+f' {exe} show -q {simp_path}'

    out,err,rc = execute(command)

    out_ref = f'''
./{simp_path.relative_to(Path.cwd(), walk_up=True)}
  setup:      False
  sent_files: False
  submitted:  False
  finished:   False
  failed:     False
  got_output: False
  analyzed:   False
'''

    assert(out.strip() == out_ref.strip())


    # final simulation state
    command = sys.executable+f' {exe} complete -q {simp_path}'
    out,err,rc = execute(command)

    command = sys.executable+f' {exe} show -q {simp_path}'
    out,err,rc = execute(command)

    out_ref = f'''
./{simp_path.relative_to(Path.cwd(), walk_up=True)}
  setup:      True
  sent_files: True
  submitted:  True
  finished:   True
  failed:     False
  got_output: True
  analyzed:   True
'''

    assert(out.strip() == out_ref.strip())


    # intermediate simulation state 1
    command = sys.executable+f' {exe} reset -q {simp_path}'
    out,err,rc = execute(command)

    command = sys.executable+f' {exe} set -q setup sent_files submitted {simp_path}'
    out,err,rc = execute(command)

    command = sys.executable+f' {exe} show -q {simp_path}'
    out,err,rc = execute(command)

    out_ref = f'''
./{simp_path.relative_to(Path.cwd(), walk_up=True)}
  setup:      True
  sent_files: True
  submitted:  True
  finished:   False
  failed:     False
  got_output: False
  analyzed:   False
        '''

    assert(out.strip() == out_ref.strip())

    # intermediate simulation state 2
    command = sys.executable+f' {exe} complete -q {simp_path}'
    out,err,rc = execute(command)

    command = sys.executable+f' {exe} unset -q got_output analyzed {simp_path}'
    out,err,rc = execute(command)

    command = sys.executable+f' {exe} show -q {simp_path}'
    out,err,rc = execute(command)

    out_ref = f'''
./{simp_path.relative_to(Path.cwd(), walk_up=True)}
  setup:      True
  sent_files: True
  submitted:  True
  finished:   True
  failed:     False
  got_output: False
  analyzed:   False
'''

    assert(out.strip() == out_ref.strip())

    clear_all_sims()
#end def test_sim
