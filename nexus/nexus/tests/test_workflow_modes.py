"""Preparation and execution of local workflows."""

import json
import sys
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


@pytest.mark.parametrize('field', ['block', 'block_subcascade'])
@pytest.mark.parametrize('saved,current', [(False, True), (True, False)])
@pytest.mark.parametrize('image_format', ['dictionary', 'legacy_object'])
def test_saved_controls(workflow_context, field, saved, current, image_format):
    """The current script decides which nodes are blocked on resume."""
    import pickle
    from types import SimpleNamespace

    simulation = make_sim(workflow_context, 'A', 5)
    simulation.create_directories()
    simulation[field] = saved
    simulation.save_image()
    image = Path(simulation.imlocdir) / simulation.sim_image
    if image_format == 'legacy_object':
        with image.open('rb') as stream:
            fields = pickle.load(stream)
        with image.open('wb') as stream:
            pickle.dump(SimpleNamespace(**fields), stream)
    simulation[field] = current
    simulation.finished = True
    simulation.load_image()
    assert simulation[field] is current, \
        f"The current script's {field} setting must override the saved value"
    assert simulation.finished is False, 'Execution state must still load normally'
#end def test_saved_controls


@pytest.mark.parametrize('disabled', [True, False])
def test_startup_reports(workflow_context, monkeypatch, disabled):
    """Shared scripts and missing package metadata must not block startup."""
    from importlib import metadata
    from logging.handlers import RotatingFileHandler
    from unittest.mock import Mock

    from .. import settings
    root = workflow_context.root
    monkeypatch.setattr(sys, 'argv', [str(root/'example.py')])
    (root/'example.nexus.log').write_text('previous run\n')
    rotate = Mock(side_effect=PermissionError('read-only script directory'))
    monkeypatch.setattr(RotatingFileHandler, 'doRollover', rotate)
    monkeypatch.setattr(metadata, 'version', Mock(side_effect=metadata.PackageNotFoundError))
    settings(
        machine         = workflow_context.machine.name,
        disable_logging = disabled,
        command_line    = False,
        )
    assert rotate.call_count == (0 if disabled else 1), \
        'Disabled logging must not touch existing logs'
#end def test_startup_reports
