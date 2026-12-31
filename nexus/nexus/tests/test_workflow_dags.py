"""Static workflow graphs and result transfer."""

import json
import random
import re
from collections import Counter
from pathlib import Path

import pytest

from ..developer import NexusError
from ..project_manager import ProjectManager
from ..simulation import Simulation
from . import NexusTestOrder
from ..machines import job
from .workflow_support import (
    WorkflowInput, WorkflowSimulation, exercise_graph, make_sim, read_starts, run_project,
)


pytestmark = pytest.mark.order(NexusTestOrder.PROJECT_MANAGER)


SHAPES = {
    'independent': {'A': [], 'B': [], 'C': []},
    'chain': {'A': [], 'B': ['A'], 'C': ['B'], 'D': ['C']},
    'fan_out': {'A': [], 'B': ['A'], 'C': ['A'], 'D': ['A']},
    'fan_in': {'A': [], 'B': [], 'C': [], 'D': ['A', 'B', 'C']},
    'diamond': {'A': [], 'B': ['A'], 'C': ['A'], 'D': ['B', 'C']},
    'unequal_shortcut': {'A': [], 'B': ['A'], 'C': ['A'], 'E': ['C'], 'D': ['A', 'B', 'E']},
    'overlapping_roots': {'A': [], 'B': [], 'C': ['A'], 'D': ['A', 'B'], 'E': ['B'], 'F': ['C', 'D', 'E']},
    'disconnected': {'A': [], 'B': ['A'], 'C': [], 'D': ['C'], 'E': ['C'], 'F': ['D', 'E']},
}


@pytest.mark.parametrize('shape', SHAPES)
def test_named_result_dag(workflow_context, shape):
    """Check data flow through each edge and repeat the run without new launches."""
    exercise_graph(workflow_context, SHAPES[shape])
#end def test_named_result_dag


def combined_graph():
    graph = {}
    profiles = {'A': [2, 4, 4, 4, 4, 4, 4, 1],
                'B': [1, 4, 4, 4, 4, 4, 4, 1],
                'C': [1, 3, 4, 3, 4, 3, 4, 1]}
    # Interleave construction across components, rather than creating three
    # separate projects and mistaking that for simultaneous graph coverage.
    for level in range(8):
        for component, widths in profiles.items():
            for offset in range(widths[level]):
                label = f'{component}{level}_{offset}'
                if level == 0:
                    parents = []
                elif level == 7:
                    parents = [f'{component}{level-1}_{j}' for j in range(widths[level-1])]
                else:
                    indices = sorted({offset % widths[level-1], (offset+1) % widths[level-1]})
                    parents = [f'{component}{level-1}_{j}' for j in indices]
                graph[label] = parents
    return graph
#end def combined_graph


def test_independent_failure(workflow_context):
    """Only consumers of the failed node should stop."""
    context = workflow_context
    bad = make_sim(context, 'bad', 1, fail=True)
    blocked = make_sim(context, 'blocked', 2, [(bad, 'value')])
    good = make_sim(context, 'good', 3)
    consumer = make_sim(context, 'consumer', 4, [(good, 'artifact')])
    run_project(context, [bad, blocked, good, consumer])
    assert bad.failed and bad.finished
    assert not blocked.submitted and not blocked.setup, \
        'A failed producer must keep its consumer from running on missing data'
    assert good.completed() and consumer.completed(), \
        'Healthy work in a separate graph must finish despite a failure elsewhere'
    assert json.loads(consumer.result_path().read_text())['value'] == 7
    assert read_starts(context) == Counter(bad=1, good=1, consumer=1)
#end def test_independent_failure


def test_graph_overlap(workflow_context):
    """Independent components should run concurrently on available cores."""
    context = workflow_context
    graph = combined_graph()
    roots = {label for label, parents in graph.items() if len(parents) == 0}
    assert len(graph) == 76 and len(roots) == 4
    depths = {}
    for label, parents in graph.items():
        assert all(parent[0] == label[0] for parent in parents)
        depths[label] = 0 if len(parents) == 0 else 1 + max(depths[p] for p in parents)
    assert {c: max(d for label, d in depths.items() if label[0] == c)
            for c in 'ABC'} == dict.fromkeys('ABC', 7)
    release = context.root/'release_roots'
    observed = []
    def release_after_all_roots_start():
        if len(observed) > 0 or not context.event_log.exists():
            return
        events = [json.loads(line) for line in context.event_log.read_text().splitlines()]
        by_label = {event['label']: event for event in events}
        if roots <= by_label.keys():
            # Only the four roots can be running until the gate opens.
            assert len({by_label[label]['pid'] for label in roots}) == len(roots)
            active = [p for p in context.machine.processes.values()
                      if p.popen.poll() is None]
            assert len(active) == len(roots), 'All four root jobs must overlap'
            assert not release.exists()
            observed.append(sorted(roots))
            release.touch()
    try:
        exercise_graph(context, graph,
                       mixed_control = True,
                       root_gate     = release,
                       on_progress   = release_after_all_roots_start
                       )
        assert observed == [sorted(roots)], \
            'All four roots should start before any is released, across independent graphs'
    finally:
        release.touch()
#end def test_graph_overlap


def test_ordering_edge(workflow_context):
    """An 'other' dependency orders execution without passing data."""
    context = workflow_context
    a = make_sim(context, 'A', 2)
    release = context.root/'release_A'
    a.input.gate = str(release)
    b = make_sim(context, 'B', 3, [(a, 'other')])
    named = make_sim(context, 'named', 5, [(a, 'value')])
    joined = make_sim(context, 'joined', 13, [(b, 'value', 'artifact'), (named, 'artifact')])
    independent = make_sim(context, 'independent', 11)
    def release_after_independent_finishes():
        if not release.exists() and independent.completed():
            assert not a.finished
            assert not b.setup and not b.submitted, \
                'An ordering-only dependency must still delay B until A finishes'
            # The independent job can finish before A records its start.
            launched = read_starts(context)
            if 'A' in launched:
                assert launched == Counter(A=1, independent=1)
                release.touch()
    try:
        run_project(context, [a, b, named, joined, independent],
                    on_progress=release_after_independent_finishes)
        assert release.exists()
        assert json.loads(b.result_path().read_text())['value'] == 3
        assert json.loads(joined.result_path().read_text())['value'] == 26
        written = json.loads((Path(b.locdir)/b.infile).read_text())
        assert written['scalar_inputs'] == written['artifact_inputs'] == {}, \
            "An 'other' edge orders execution without introducing input data"
    finally:
        release.touch()
#end def test_ordering_edge


class CommandWorkflowSimulation(WorkflowSimulation):
    renew_app_command = True

    def app_command(self):
        received = sum(self.input.scalar_inputs.values())
        return 'env NEXUS_COMMAND_PAYLOAD=' + str(received) + ' ' + super().app_command()


def test_command_refresh(workflow_context):
    """Use the command generated after incorporating the dependency."""
    context = workflow_context
    producer = make_sim(context, 'A', 17)
    consumer = CommandWorkflowSimulation(
        identifier   = 'B',
        path         = 'B',
        job          = job(machine=context.machine.name, cores=1, serial=True),
        input        = WorkflowInput('B', 3, context.event_log),
        dependencies = [(producer, 'value')]
        )
    assert 'NEXUS_COMMAND_PAYLOAD=0 ' in consumer.job.app_command
    run_project(context, [producer, consumer])
    actual = json.loads(consumer.result_path().read_text())
    assert actual['value'] == 20
    assert actual['command_value'] == '17', \
        'Refresh the launch command after incorporating the producer result'
    assert read_starts(context) == Counter(A=1, B=1)
#end def test_command_refresh


def test_default_selection(workflow_context):
    """Extending a completed workflow should run only the new consumer."""
    from .. import run_project as public_run_project
    context = workflow_context
    a = make_sim(context, 'A', 2)
    b = make_sim(context, 'B', 3, [(a, 'value')])
    public_run_project()
    assert a.completed() and b.completed()
    c = make_sim(context, 'C', 7, [(a, 'value'), (b, 'artifact')])
    public_run_project()
    public_run_project()
    assert c.completed()
    assert json.loads(c.result_path().read_text())['value'] == 14
    assert read_starts(context) == Counter(A=1, B=1, C=1), \
        'Extending the graph must not rerun completed producers'
#end def test_default_selection


def stress_graph(depth, width, seed):
    rng = random.Random(seed)
    graph = {}
    for level in range(depth+1):
        for component, root_count in [('A', 2), ('B', 1), ('C', 1)]:
            size = root_count if level == 0 else (1 if level == depth else width)
            for offset in range(size):
                label = f'{component}{level}_{offset}'
                if level == 0:
                    parents = []
                else:
                    previous = root_count if level == 1 else width
                    indices = list(range(previous)) if level == depth else sorted({offset%previous, (offset+1)%previous})
                    parents = [f'{component}{level-1}_{index}' for index in indices]
                    if level > 2 and rng.random() < 0.2:
                        shortcut = f'{component}{rng.randrange(level-1)}_0'
                        if shortcut not in parents: parents.append(shortcut)
                    rng.shuffle(parents)
                graph[label] = parents
    return graph
#end def stress_graph


@pytest.mark.parametrize('depth,width,seed', [(7, 4, 101), (10, 5, 202), (12, 5, 303)])
def test_reconvergent_graph(workflow_context, monkeypatch, depth, width, seed):
    """Repeated splits and joins create many paths to the same node. Processing each
    path can multiply the work.
    """
    graph = stress_graph(depth, width, seed)
    simulations = {}
    for label, parents in graph.items():
        simulations[label] = make_sim(workflow_context, label, len(simulations)+1,
                                    [(simulations[parent], 'artifact') for parent in parents])
    calls = Counter()
    reset_calls = 0
    original = Simulation.reset_wait_ids
    def counted_reset(sim):
        nonlocal reset_calls
        reset_calls += 1
        assert reset_calls <= 500_000, 'Bounded traversal stress exceeded its reset-operation budget'
        return original(sim)
    monkeypatch.setattr(Simulation, 'reset_wait_ids', counted_reset)
    manager = ProjectManager(); manager.add_simulations(list(simulations.values()))
    seen = set()
    def observe(sim):
        label = sim.identifier
        assert set(graph[label]) <= seen, \
            f'{label} was visited before all producers {graph[label]} were ready'
        seen.add(label); calls[label] += 1
    manager.traverse_cascades(observe)
    assert calls == Counter({label: 1 for label in graph}), \
        'Reconverging paths must not cause repeated visits to the same simulation'
    report = {'seed': seed, 'depth': depth, 'width': width, 'roots': 4, 'components': 3,
            'nodes': len(graph), 'edges': sum(map(len, graph.values())),
            'operation_calls': sum(calls.values()), 'reset_calls': reset_calls, 'graph': graph}
    (workflow_context.root/'traversal_stress.json').write_text(json.dumps(report, indent=2)+'\n')
    assert not workflow_context.event_log.exists()
#end def test_reconvergent_graph


@pytest.mark.parametrize('shape', ['self', 'rootless_cycle', 'reachable_cycle', 'disconnected_cycle'])
def test_cycles(workflow_context, shape):
    """Reject the whole graph before any independent root can start."""
    a = make_sim(workflow_context, 'A', 2)
    b = make_sim(workflow_context, 'B', 3)
    if shape == 'self':
        a.depends(a, 'value')
    elif shape == 'rootless_cycle':
        a.depends(b, 'artifact')
        b.depends(a, 'artifact')
    elif shape == 'disconnected_cycle':
        a.depends(b, 'artifact')
        b.depends(a, 'artifact')
        make_sim(workflow_context, 'independent', 11)
    else:
        c = make_sim(workflow_context, 'C', 5, [(b, 'artifact')])
        b.depends(a, 'value')
        b.depends(c, 'artifact')
    manager = ProjectManager()
    manager.add_simulations()
    error = None
    try:
        manager.init_cascades()
    except Exception as caught:
        error = caught
    assert error is not None, 'Invalid cyclic workflow was silently accepted'
    assert not isinstance(error, RecursionError), 'Graph validation overflowed Python recursion'
    assert re.search(r'cycle|cyclic|self.?depend', str(error), re.I) is not None, str(error)
    assert len(workflow_context.machine.waiting) == 0
    assert not workflow_context.event_log.exists()
#end def test_cycles


@pytest.mark.parametrize('call_style', [
    'no_arguments',
    'subset_list', 'subset_positional', 'all_list', 'all_positional', 'empty_list',
])
def test_public_selection(workflow_context, call_style):
    """An explicit selection must include upstream and independent work too."""
    import warnings

    from .. import run_project as public_run_project
    a = make_sim(workflow_context, 'A', 2)
    b = make_sim(workflow_context, 'B', 3, [(a, 'value', 'artifact')])
    independent = make_sim(workflow_context, 'independent', 11)
    arguments = {'no_arguments': (), 'empty_list': ([],), 'subset_list': ([b],),
                 'subset_positional': (b,), 'all_list': ([a, b, independent],),
                 'all_positional': (a, b, independent)}[call_style]
    with warnings.catch_warnings(record=True) as recorded:
        warnings.simplefilter('always')
        public_run_project(*arguments)
    for sim in (a, b, independent):
        assert sim.completed() and not sim.failed, \
            f'run_project({call_style}) must also finish {sim.identifier} in the full graph'
    assert read_starts(workflow_context) == {'A': 1, 'B': 1, 'independent': 1}
    for sim, expected in [(a, 2), (b, 7), (independent, 11)]:
        assert json.loads(sim.result_path().read_text())['value'] == expected, \
            f'{sim.identifier} received incorrect data when run_project used {call_style}'
    deprecated = [item for item in recorded if issubclass(item.category, DeprecationWarning)]
    assert bool(deprecated) == (call_style != 'no_arguments')
    if deprecated:
        assert any('run_project' in str(item.message) for item in deprecated)
#end def test_public_selection


def test_input_exception(workflow_context, monkeypatch):
    """Report the node that failed to write its input, even during upstream progress."""
    a = make_sim(workflow_context, 'A', 2)
    b = make_sim(workflow_context, 'B', 3, [(a, 'artifact')])
    independent = make_sim(workflow_context, 'independent', 11)
    def fail_input(filepath=None):
        raise RuntimeError('Injected failure while writing B input')
    monkeypatch.setattr(b.input, 'write_text', fail_input)
    run_project(workflow_context, [a, b, independent])
    assert independent.completed() and not independent.failed, \
        'An input error in B must leave the independent graph free to finish'
    assert a.finished and a.result_path().exists()
    assert b.failed, 'The failing downstream node was not marked failed'
    assert not a.failed, 'A healthy completed ancestor inherited its consumer error'
    assert read_starts(workflow_context) == {'A': 1, 'independent': 1}
#end def test_input_exception


def test_descendant_cycle(workflow_context):
    """Checking only the explicitly registered nodes can miss a cycle reached during
    recursive traversal.
    """
    a = make_sim(workflow_context, 'root', 2)
    b = make_sim(workflow_context, 'B', 3, [(a, 'artifact')])
    c = make_sim(workflow_context, 'C', 5, [(b, 'artifact')])
    b.depends(c, 'artifact')
    manager = ProjectManager()
    manager.add_simulations(a)
    with pytest.raises(NexusError, match='Cyclic simulation dependencies') as error:
        manager.init_cascades()
    assert 'B' in str(error.value) and 'C' in str(error.value)
    assert not workflow_context.event_log.exists()
    assert len(workflow_context.machine.waiting) == 0
#end def test_descendant_cycle


def test_failed_join(workflow_context):
    """A failed input must not strand the join or leave a permanent block."""
    context = workflow_context
    def graph(fail):
        bad = make_sim(context, 'bad', 1, fail=fail)
        healthy = make_sim(context, 'healthy', 3)
        independent = make_sim(context, 'independent', 7)
        joined = make_sim(context, 'joined', 11, [(bad, 'artifact'), (healthy, 'artifact')])
        return bad, healthy, independent, joined

    bad, healthy, independent, joined = graph(True)
    manager = run_project(context, [bad, healthy, independent, joined])
    assert bad.failed and not joined.submitted
    assert healthy.completed() and independent.completed()
    assert len(manager.progressing_cascades) == 0, 'The failed join kept Nexus polling'
    assert not joined.block and not joined.block_subcascade
    assert read_starts(context) == Counter(bad=1, healthy=1, independent=1)

    # Remove only the failed checkpoint, then rebuild the script with a corrected input.
    (Path(bad.imlocdir)/bad.sim_image).unlink()
    Simulation.clear_all_sims()
    simulations = graph(False)
    run_project(context, simulations)
    assert all(sim.completed() for sim in simulations)
    assert json.loads(simulations[-1].result_path().read_text())['value'] == 15
    assert read_starts(context) == Counter(bad=2, healthy=1, independent=1, joined=1), \
        'Only the repaired producer and its waiting consumer should run on resume'
#end def test_failed_join


def test_blocked_join(workflow_context):
    """A blocked input must not leave a healthy root polling forever."""
    context = workflow_context
    blocked = make_sim(context, 'blocked', 1); blocked.block = True
    healthy = make_sim(context, 'healthy', 3)
    joined = make_sim(context, 'joined', 11, [(blocked, 'artifact'), (healthy, 'artifact')])
    manager = ProjectManager(); manager.add_simulations(blocked, healthy, joined)
    manager.run_project()
    assert healthy.completed()
    assert not blocked.submitted and not joined.submitted
    assert len(manager.progressing_cascades) == 0, \
        'Nexus must stop polling once the remaining work is blocked'
    assert read_starts(context) == Counter(healthy=1)
#end def test_blocked_join


def test_missing_log_directory(workflow_context, capsys):
    """Keep the original error when the log directory does not exist yet."""
    context = workflow_context
    simulation = make_sim(context, 'A', 5)
    directory = Path(simulation.locdir)
    directory.parent.mkdir(parents=True)
    directory.write_text('existing user file\n')
    manager = ProjectManager()
    manager.add_simulations(simulation)
    error = None
    try:
        manager.run_project()
    except OSError as caught:
        error = caught
    assert directory.read_text() == 'existing user file\n', \
        'Reporting a directory creation error must preserve the existing user file'
    assert not context.event_log.exists()
    assert len(context.machine.processes) == 0 and len(context.machine.waiting) == 0
    if error is not None:
        assert isinstance(error, FileExistsError), 'Log creation replaced the original directory error'
        assert 'cannot create directory' in str(error)
    else:
        output = capsys.readouterr()
        assert simulation.failed and simulation.finished
        assert 'cannot create directory' in output.out + output.err
#end def test_missing_log_directory


@pytest.mark.parametrize('failure', ['open', 'write'])
def test_log_failure(workflow_context, monkeypatch, capsys, failure):
    """An error writing the log can mask the exception the user needs to fix."""
    from unittest.mock import mock_open

    from ..simulation import sim_err_handler
    simulation = make_sim(workflow_context, 'A', 5)
    unavailable_log = mock_open()
    if failure == 'open':
        unavailable_log.side_effect = PermissionError('log permission denied')
    else:
        unavailable_log.return_value.write.side_effect = OSError('log disk full')
    monkeypatch.setattr('builtins.open', unavailable_log)
    with sim_err_handler(simulation):
        raise RuntimeError('original simulation failure')
    captured = capsys.readouterr()
    assert 'RuntimeError: original simulation failure' in captured.err
    assert 'Unable to write simulation log' in captured.err
    assert simulation.failed and simulation.finished
#end def test_log_failure


def test_optional_files(workflow_context, capsys):
    """Unwritable logs and snapshots must leave the dependency chain runnable."""
    root = workflow_context.root/'runs'
    (root/'A/A.nexus.log').mkdir(parents=True)
    (root/'B/sim_B/input.p').mkdir(parents=True)
    exercise_graph(workflow_context, SHAPES['chain'])
    errors = capsys.readouterr().err
    assert 'A.nexus.log' in errors and 'input.p' in errors
    assert (root/'C/C.nexus.log').stat().st_size > 0, \
        'Losing one log must not disable reporting for other simulations'
#end def test_optional_files


def test_lost_console(workflow_context, monkeypatch):
    """Disconnecting a progress display must not stop the workflow monitor."""
    import sys
    from unittest.mock import Mock

    from ..nexus_base import nexus_config
    nexus_config.quiet = False
    stream = Mock()
    stream.flush.side_effect = BrokenPipeError('reader exited')
    monkeypatch.setattr(sys, 'stdout', stream)
    exercise_graph(workflow_context, {'A': [], 'B': ['A']})
    assert stream.flush.call_count == 1, 'Stop writing to the disconnected display'
#end def test_lost_console
