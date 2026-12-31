"""Observable non-scientific simulations for static workflow regression tests."""

import json
import shlex
import sys
import time
from collections import Counter
from pathlib import Path
from types import SimpleNamespace

from ..machines import job
from ..project_manager import ProjectManager
from ..simulation import Simulation, SimulationAnalyzer, SimulationInput


class WorkflowInput(SimulationInput):
    def __init__(self, label='', seed=0, event_log='', fail=False, gate=''):
        self.label           = label
        self.seed            = seed
        self.event_log       = str(event_log)
        self.fail            = fail
        self.gate            = str(gate)
        self.scalar_inputs   = {}
        self.artifact_inputs = {}

    def is_valid(self):
        return isinstance(self.seed, int)

    def write_text(self, filepath=None):
        fields = ('label', 'seed', 'event_log', 'fail', 'scalar_inputs', 'artifact_inputs', 'gate')
        return json.dumps({key: self[key] for key in fields}, sort_keys=True) + '\n'

    def read_text(self, text, filepath=None):
        for key, value in json.loads(text).items():
            self[key] = value


class WorkflowAnalyzer(SimulationAnalyzer):
    def __init__(self, sim):
        self.result_file        = str(sim.result_path())
        self.application_failed = sim.failed

    def analyze(self):
        # A failed application is a supported analyzer input, not an injected
        # analyzer exception that would obscure failure-isolation tests.
        self.result = None if self.application_failed else json.loads(Path(self.result_file).read_text())


class WorkflowSimulation(Simulation):
    input_type             = WorkflowInput
    analyzer_type          = WorkflowAnalyzer
    generic_identifier     = 'workflow'
    application            = sys.executable
    application_properties = frozenset({'serial'})
    application_results    = frozenset({'value', 'artifact'})

    def result_path(self):
        return Path(self.locdir).resolve() / (self.identifier + '.result.json')

    def app_command(self):
        worker = Path(__file__).with_name('workflow_worker.py')
        return shlex.join([self.app_name, str(worker), self.infile, self.identifier + '.result.json'])

    def check_result(self, result_name, sim):
        return result_name in self.application_results

    def get_result(self, result_name, sim):
        if result_name == 'value':
            return SimpleNamespace(value=self.load_analyzer_image().result['value'])
        if result_name == 'artifact':
            return SimpleNamespace(path=str(self.result_path()))
        raise ValueError(result_name)

    def incorporate_result(self, result_name, result, sim):
        if result_name == 'value':
            self.input.scalar_inputs[sim.identifier] = result.value
        elif result_name == 'artifact':
            self.input.artifact_inputs[sim.identifier] = result.path
        else:
            raise ValueError(result_name)

    def check_sim_status(self):
        # The complete JSON result is independent application-completion
        # evidence, including when its controller was absent at process exit.
        try:
            result = json.loads(self.result_path().read_text())
            complete = isinstance(result, dict) and 'value' in result
        except (FileNotFoundError, json.JSONDecodeError):
            complete = False
        self.finished = self.job.finished or complete
        self.failed   = self.finished and not complete

    def get_output_files(self):
        return [self.result_path().name] if self.result_path().exists() else []


def make_sim(context, label, seed, dependencies=(), fail=False):
    return WorkflowSimulation(
        identifier   = label,
        path         = label,
        job          = job(machine=context.machine.name, cores=1, serial=True),
        input        = WorkflowInput(label, seed, context.event_log, fail=fail),
        dependencies = list(dependencies),
        )
#end def make_sim


def unfinished_work(simulations):
    names = {sim.simid: sim.identifier for sim in simulations}
    pending = []
    for sim in simulations:
        if not sim.completed():
            waiting = [names.get(i, i) for i in sorted(sim.wait_ids)]
            pending.append(f'{sim.identifier} waiting for {waiting}, '
                           f'setup={sim.setup}, sent_files={sim.sent_files}, '
                           f'submitted={sim.submitted}, process_id={sim.process_id}, '
                           f'finished={sim.finished}, failed={sim.failed}, '
                           f'got_output={sim.got_output}, analyzed={sim.analyzed}')
    return '\n'.join(pending) or 'All simulations report completion'
#end def unfinished_work


def run_project(context, simulations, on_progress=None):
    manager = ProjectManager()
    manager.add_simulations(simulations)
    original = manager.progress_cascades
    deadline = time.monotonic() + 30

    def bounded_progress():
        if time.monotonic() > deadline:
            raise TimeoutError(f'Workflow timed out\n{unfinished_work(simulations)}')
        original()
        if on_progress is not None:
            on_progress()

    manager.progress_cascades = bounded_progress
    manager.run_project()
    return manager
#end def run_project


def read_starts(context):
    return Counter(json.loads(line)['label'] for line in context.event_log.read_text().splitlines())
#end def read_starts


def exercise_graph(context, graph, mixed_control=False, root_gate=None, on_progress=None):
    simulations = {}
    expected = {}
    edge_types = {}
    for index, (label, parents) in enumerate(graph.items(), 1):
        dependencies = []
        expected[label] = index
        for parent_index, parent in enumerate(parents):
            # Includes analyzer-backed scalars, actual JSON artifacts, and two
            # distinct results from one producer; expectations use the spec.
            results = ('value', 'artifact') if parent_index == 0 else ('artifact',)
            dependencies.append((simulations[parent], *results))
            expected[label] += len(results) * expected[parent]
            edge_types[parent, label] = results
        if mixed_control and label in ('A7_0', 'C7_0'):
            control = label[0] + '1_0'
            dependencies.append((simulations[control], 'other'))
        simulations[label] = make_sim(context, label, index, dependencies)
        if len(parents) == 0 and root_gate is not None:
            simulations[label].input.gate = str(root_gate)

    manager = run_project(context, list(simulations.values()), on_progress=on_progress)
    assert len(manager.progressing_cascades) == 0, \
        'The manager returned with active workflow branches'
    for label, sim in simulations.items():
        assert sim.completed(), unfinished_work(simulations.values())
        result = json.loads(sim.result_path().read_text())
        written_input = json.loads((Path(sim.locdir)/sim.infile).read_text())
        # Identify the broken dependency before checking the combined result.
        expected_scalars = {p: expected[p] for p in graph[label]
                            if 'value' in edge_types[p, label]}
        expected_artifacts = {p: str(simulations[p].result_path()) for p in graph[label]
                              if 'artifact' in edge_types[p, label]}
        assert written_input['scalar_inputs'] == expected_scalars, \
            f'{label} needs scalar results from {list(expected_scalars)} before launch'
        assert result['scalar_inputs'] == written_input['scalar_inputs'], \
            f'{label} ran with different scalar inputs than Nexus wrote'
        assert written_input['artifact_inputs'] == expected_artifacts, \
            f'{label} needs files from {list(expected_artifacts)} before launch'
        artifacts = result['artifact_inputs']
        paths = {p: item['path'] for p, item in artifacts.items()}
        values = {p: item['value'] for p, item in artifacts.items()}
        assert paths == expected_artifacts, \
            f'{label} read different result files than Nexus supplied'
        assert values == {p: expected[p] for p in expected_artifacts}, \
            f'{label} read incorrect upstream values from its input files'
        assert result['value'] == expected[label], \
            f'Incorrect result for {label} with upstream inputs from {graph[label]}'
    expected_starts = Counter({label: 1 for label in graph})
    assert read_starts(context) == expected_starts, \
        'Each calculation must run once even when several branches depend on it'
    run_project(context, list(simulations.values()))
    assert read_starts(context) == expected_starts, \
        'Reopening a completed graph must not repeat any calculations'
    return simulations, expected
#end def exercise_graph
