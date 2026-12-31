"""Static workflow graphs and result transfer."""

import json
from collections import Counter
from pathlib import Path

import pytest

from . import NexusTestOrder
from .workflow_support import exercise_graph, make_sim, read_starts, run_project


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
            for label in roots:
                process = Path('/proc')/str(by_label[label]['pid'])
                assert process.exists() and (process/'stat').read_text().split()[2] != 'Z'
                assert b'workflow_worker.py' in (process/'cmdline').read_bytes()
            assert {label[0] for label in roots} == set('ABC')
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
