"""Preparation and execution of local workflows."""

import json
from collections import Counter
from pathlib import Path

import pytest

from ..nexus_base import SimStage, nexus_config
from . import NexusTestOrder
from .workflow_support import make_sim, read_starts, run_project

pytestmark = pytest.mark.order(NexusTestOrder.PROJECT_MANAGER)


def test_setup_chain(workflow_context):
    """During setup the upstream calculation has no output yet for a consumer to read."""
    a = make_sim(workflow_context, 'A', 5)
    b = make_sim(workflow_context, 'B', 3, [(a, 'value', 'artifact')])
    nexus_config.stages = SimStage.setup
    manager = run_project(workflow_context, [a, b])
    assert not a.failed and not b.failed, 'Preparation requested an unavailable runtime result'
    assert len(manager.progressing_cascades) == 0, \
        'Setup must finish without waiting for calculations that have not run'
    assert all(sim.setup and not sim.submitted for sim in (a, b))
    assert not workflow_context.event_log.exists()
    assert all((Path(sim.locdir)/sim.infile).is_file() for sim in (a, b))
#end def test_setup_chain


@pytest.mark.parametrize('stage_spelling', ['string', 'flag'])
def test_generate_only(workflow_context, monkeypatch, stage_spelling):
    """Prepare deferred dependencies without claiming that the calculation ran."""
    from .. import run_project as public_run_project
    from .. import settings
    context = workflow_context
    monkeypatch.chdir(context.root)
    settings(
             machine          = context.machine.name,
             local_directory  = str(context.root),
             remote_directory = str(context.root),
             command_line     = False,
             quiet            = True,
             stages           = 'setup' if stage_spelling == 'string' else SimStage.setup,
             generate_only    = True
             )
    a = make_sim(context, 'A', 5)
    b = make_sim(context, 'B', 3, [(a, 'value', 'artifact')])
    public_run_project()
    assert all(sim.setup and not sim.failed and not sim.submitted for sim in (a, b)), \
        'Generation must prepare the entire chain without submitting it'
    assert all(sim.sent_files == (stage_spelling == 'flag') for sim in (a, b))
    assert all((Path(sim.locdir)/sim.infile).is_file() for sim in (a, b))
    assert not context.event_log.exists()
    assert len(context.machine.waiting) == 0 and len(context.machine.processes) == 0
#end def test_generate_only


@pytest.mark.parametrize('stage_spelling', ['string', 'flag'])
def test_setup_then_run(workflow_context, monkeypatch, stage_spelling):
    """Setup must leave the graph runnable in the same Python process."""
    from .. import run_project as public_run_project
    from .. import settings
    context = workflow_context
    monkeypatch.chdir(context.root)
    settings(
             machine          = context.machine.name,
             local_directory  = str(context.root),
             remote_directory = str(context.root),
             command_line     = False,
             quiet            = True,
             stages           = 'setup' if stage_spelling == 'string' else SimStage.setup,
             generate_only    = False,
             sleep            = 0.005,
             timeout          = 5
             )
    selected = nexus_config.stages
    a = make_sim(context, 'A', 5)
    b = make_sim(context, 'B', 3, [(a, 'value', 'artifact')])
    get_result = a.get_result
    def ready_result(*args, **kwargs):
        assert a.finished and a.analyzed, 'Preparation fetched a result before its producer ran'
        return get_result(*args, **kwargs)
    monkeypatch.setattr(a, 'get_result', ready_result)
    public_run_project()
    assert nexus_config.stages == selected and not nexus_config.generate_only, \
        'A setup pass must not leave subsequent execution in generation mode'
    assert all(sim.setup and not sim.failed and not sim.submitted for sim in (a, b))
    assert not context.event_log.exists()
    assert all(sim.sent_files == (stage_spelling == 'flag') for sim in (a, b))
    nexus_config.stages = SimStage.all
    public_run_project()
    for sim in (a, b):
        assert sim.completed() and not sim.failed, \
            f'{sim.identifier} must remain runnable after a setup-only pass'
    assert read_starts(context) == Counter(A=1, B=1)
    assert json.loads(b.result_path().read_text())['value'] == 13, \
        'The prepared input must be updated with the producer result before B runs'
#end def test_setup_then_run
