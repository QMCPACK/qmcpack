"""Actual derived-class dependency methods with small controlled artifacts.

No scientific executable is invoked. Vasp uses the repository's recorded
POSCAR; charge/HDF5 files below carry test data and do not represent validated
scientific wavefunctions. Tests exercise wiring, incorporation, and inputs."""

import shutil
from pathlib import Path
from xml.etree import ElementTree

import h5py
import numpy as np
import pytest

from ..machines import job
from ..nexus_base import nexus_config
from ..pwscf import generate_pwscf
from ..pwscf_input import PwscfInput
from ..testing import value_eq
from . import NexusTestOrder, create_pseudo_files, isolate_nexus_core
from .test_pwscf_simulation import get_system
from .test_qmcpack_converter_simulations import get_pw2qmcpack_sim
from .test_qmcpack_simulation import get_qmcpack_sim
from .test_vasp_input import c_potcar_text
from .test_vasp_simulation import setup_vasp_sim

pytestmark = pytest.mark.order(NexusTestOrder.QMCPACK_SIMULATION)


def configure(root):
    nexus_config.local_directory  = str(root)
    nexus_config.remote_directory = str(root)
    nexus_config.runs             = ''
    nexus_config.results          = ''
    nexus_config.quiet            = True
#end def configure


def pwscf(label, **kwargs):
    sync = kwargs.pop('sync_from_scf', None)
    directory = kwargs.pop('path', label)
    simulation = generate_pwscf(
                          identifier = label,
                          path       = directory,
                          job        = job(machine='ws1', cores=1),
                          system     = get_system(),
                          pseudos    = ['C.BFD.upf'],
                          ecutwfc    = 20,
                          **kwargs
                          )
    if sync is not None:
        simulation.sync_from_scf = sync
    return simulation
#end def pwscf


@isolate_nexus_core
def test_vasp_structure(tmp_path):
    """Pass the relaxed VASP structure independently to two PWscf consumers."""
    configure(tmp_path)
    create_pseudo_files(tmp_path, ['C.POTCAR', 'C.BFD.upf'], [c_potcar_text, ''])
    producer_directory = tmp_path/'relax'
    producer_directory.mkdir()
    producer = setup_vasp_sim(producer_directory, identifier='relax', copy_files=True)
    shutil.copyfile(producer_directory/'diamond_POSCAR', producer_directory/'relax.CONTCAR')
    first = pwscf('first_structure_consumer')
    second = pwscf('second_structure_consumer')
    # Expected positions come from the recorded fixture's documented diamond
    # lattice, independently of either subclass's result/incorporation method.
    expected_first_position = np.zeros(3)
    expected_second_position = np.full(3, 0.8925)
    for consumer in (first, second):
        consumer.depends(producer, 'structure')
        assert producer.check_result('structure', consumer)
        consumer.create_directories()
        consumer.get_dependencies()
        consumer.write_inputs()
        written = PwscfInput(Path(consumer.locdir)/consumer.infile)
        structure = written.return_structure()
        structure.change_units('A')
        assert written.system.nat == 16
        assert np.isfinite(structure.pos[:2]).all()
        assert value_eq(structure.pos[0], expected_first_position, atol=1e-7, rtol=1e-7)
        assert value_eq(structure.pos[1], expected_second_position, atol=1e-7, rtol=1e-7), \
            f'Preserve the relaxed geometry and units in {consumer.identifier}'
    first.system.structure.pos[0] += 0.25
    original = producer.get_result('structure', second).structure
    for structure in (second.system.structure, original):
        assert np.isfinite(structure.pos[0]).all()
        assert value_eq(structure.pos[0], expected_first_position, atol=1e-8), \
            'Editing one consumer must not change the producer or another consumer'
#end def test_vasp_structure


def charge_density_case(tmp_path, hdf5_density):
    configure(tmp_path)
    create_pseudo_files(tmp_path, ['C.BFD.upf'])
    producer = pwscf('scf', calculation='scf')
    saved = Path(producer.locdir)/producer.input.control.outdir/'pwscf.save'
    saved.mkdir(parents=True)
    name = 'charge-density.hdf5' if hdf5_density else 'charge-density.dat'
    if hdf5_density:
        with h5py.File(saved/name, 'w') as output:
            output['test_density'] = [2.0, 7.0]
    else:
        (saved/name).write_text('controlled density 2 7\n')
        (saved/'spin-polarization.dat').write_text('controlled spin 1 0\n')
    for label in ('nscf_left', 'nscf_right'):
        consumer = pwscf(label, calculation='nscf', sync_from_scf=False)
        consumer.depends(producer, 'charge_density')
        consumer.create_directories()
        consumer.get_dependencies()
        consumer.got_dependencies = False
        consumer.get_dependencies()
        target = Path(consumer.locdir)/consumer.input.control.outdir/'pwscf.save'/name
        assert target.is_symlink(), \
            f'{label} must link the SCF density even after repeated dependency processing'
        assert target.resolve() == (saved/name).resolve()
        if hdf5_density:
            with h5py.File(target, 'r') as received:
                np.testing.assert_array_equal(received['test_density'][...], [2.0, 7.0])
        else:
            assert target.read_text() == 'controlled density 2 7\n'
            assert target.with_name('spin-polarization.dat').read_text() == 'controlled spin 1 0\n', \
                'A binary density transfer must include its spin polarization'
#end def charge_density_case


@isolate_nexus_core
def test_binary_density(tmp_path):
    charge_density_case(tmp_path, hdf5_density=False)
#end def test_binary_density


@isolate_nexus_core
def test_hdf5_density(tmp_path):
    charge_density_case(tmp_path, hdf5_density=True)
#end def test_hdf5_density


@isolate_nexus_core
def test_orbital_fanout(tmp_path):
    """A correct in-memory dependency is insufficient if the written input still points
    to stale orbitals.
    """
    configure(tmp_path)
    producer = get_pw2qmcpack_sim(identifier='converter', path='converter')
    artifact = Path(producer.locdir)/'pwscf_output'/'pwscf.pwscf.h5'
    artifact.parent.mkdir(parents=True)
    with h5py.File(artifact, 'w') as output:
        output['workflow_test_provenance'] = [17, 23]
    for label in ('vmc_left', 'vmc_right'):
        consumer = get_qmcpack_sim(identifier=label, path=label)
        consumer.depends(producer, 'orbitals')
        consumer.create_directories()
        consumer.get_dependencies()
        destination = Path(consumer.locdir)/consumer.infile
        consumer.input.write(destination)
        written = ElementTree.parse(destination)
        builder = written.find('.//sposet_builder')
        assert builder.attrib['type'] == 'bspline'
        relative = builder.attrib['href']
        assert relative != 'MISSING.h5'
        referenced = (destination.parent/relative).resolve()
        assert referenced == artifact.resolve(), \
            f"{label} must reference the converter's orbital file from its own directory"
        with h5py.File(referenced, 'r') as received:
            np.testing.assert_array_equal(received['workflow_test_provenance'][...], [17, 23])
#end def test_orbital_fanout


@isolate_nexus_core
def test_incomplete_output(tmp_path):
    """A crashed calculation can create all expected files without ever writing a
    completion marker.
    """
    from datetime import datetime, timedelta
    configure(tmp_path)
    create_pseudo_files(tmp_path, ['C.BFD.upf'])
    sim = pwscf('abrupt_application_exit', calculation='scf')
    sim.create_directories()
    (Path(sim.locdir)/sim.outfile).write_text('Application began initialization\n')
    (Path(sim.locdir)/sim.errfile).write_text('External launcher exited unexpectedly\n')
    sim.job.finished            = True
    nexus_config.timeout        = 1
    sim.timestamps.exited_queue = (datetime.now().astimezone()-timedelta(minutes=10)).isoformat()
    sim.check_status()
    # Current status handling starts its countdown on the first poll.
    # A second ordinary poll must enforce the already-expired grace budget.
    sim.check_status()
    assert sim.failed and sim.finished, 'Departed application remains unfinished beyond its grace budget'
    assert not sim.got_output and not sim.analyzed, \
        'Incomplete output must not advance to analysis after the timeout'
#end def test_incomplete_output


@isolate_nexus_core
def test_late_output(tmp_path):
    """Allow output to arrive after queue departure within the grace period."""
    from datetime import datetime
    configure(tmp_path)
    create_pseudo_files(tmp_path, ['C.BFD.upf'])
    sim = pwscf('delayed_output', calculation='scf')
    sim.create_directories()
    output = Path(sim.locdir)/sim.outfile
    output.write_text('Application began initialization\n')
    (Path(sim.locdir)/sim.errfile).touch()
    sim.job.finished            = True
    sim.timestamps.exited_queue = datetime.now().astimezone().isoformat()
    sim.check_status()
    assert not sim.finished and not sim.failed, \
        'Give delayed files time to arrive before reporting a failed calculation'
    output.write_text('Application began initialization\nJOB DONE.\n')
    sim.check_status()
    assert sim.finished and not sim.failed, \
        'Complete output arriving during the grace period should allow continuation'
#end def test_late_output


@isolate_nexus_core
def test_jastrow_transfer(tmp_path):
    """Write the Jastrow chosen by the analyzer into each consumer input."""
    from ..qmcpack import Qmcpack, generate_qmcpack
    from ..qmcpack_analyzer import QmcpackAnalysisRequest
    from ..qmcpack_input import QmcpackInput
    from . import TEST_DIR
    configure(tmp_path)
    create_pseudo_files(tmp_path, ['C.BFD.xml'])
    recorded = TEST_DIR/'test_qmcpack_analyzer_files/diamond_gamma/opt'
    optimizer = Qmcpack(
                     identifier = 'opt',
                     path       = 'optimization',
                     job        = job(machine='ws1', cores=1),
                     system     = get_system(),
                     input      = QmcpackInput(recorded/'opt.in.xml')
                     )
    optimizer.create_directories()
    shutil.copytree(recorded, optimizer.locdir, dirs_exist_ok=True)
    optimizer.analysis_request = QmcpackAnalysisRequest(
        source        = str(Path(optimizer.locdir)/optimizer.infile),
        equilibration = 5
        )
    optimizer.finished = True  # recorded completed application, no executable run
    optimizer.analyze()
    assert optimizer.analyzed
    assert optimizer.check_result('jastrow', None)
    analyzer = optimizer.load_analyzer_image()
    assert analyzer.results.optimization.optimal_file == 'opt.s003.opt.xml'
    chosen = Path(optimizer.locdir)/'opt.s003.opt.xml'
    expected = {item.attrib['id']: np.fromstring(item.text, sep=' ')
              for item in ElementTree.parse(chosen).findall('.//jastrow//coefficients')}
    assert len(expected) > 0
    for label in ('jastrow_left', 'jastrow_right'):
        consumer = generate_qmcpack(
                     identifier = label,
                     path       = label,
                     job        = job(machine='ws1', cores=1),
                     system     = get_system(),
                     pseudos    = ['C.BFD.xml'],
                     jastrows   = []
                     )
        consumer.depends(optimizer, 'jastrow')
        consumer.create_directories()
        consumer.get_dependencies()
        destination = Path(consumer.locdir)/consumer.infile
        consumer.input.write(destination)
        actual = {item.attrib['id']: np.fromstring(item.text, sep=' ')
                for item in ElementTree.parse(destination).findall('.//jastrow//coefficients')}
        assert actual.keys() == expected.keys(), \
            f'{label} must receive every Jastrow component from the selected optimum'
        for key in expected:
            assert np.isfinite(actual[key]).all()
            assert value_eq(actual[key], expected[key], rtol=1e-8, atol=1e-10), \
                f'{label} must use optimized coefficients for {key} in the written input'
#end def test_jastrow_transfer


@isolate_nexus_core
def test_density_path_spaces(tmp_path):
    configure(tmp_path)
    create_pseudo_files(tmp_path, ['C.BFD.upf'])
    producer = pwscf('scf', path='source with spaces', calculation='scf')
    source = Path(producer.locdir)/producer.input.control.outdir/'pwscf.save/charge-density.hdf5'
    source.parent.mkdir(parents=True)
    with h5py.File(source, 'w') as data: data['test_density'] = [17.0, 23.0]
    consumer = pwscf('nscf', path='consumer with spaces', calculation='nscf', sync_from_scf=False)
    consumer.depends(producer, 'charge_density')
    consumer.create_directories()
    consumer.get_dependencies()
    target = Path(consumer.locdir)/consumer.input.control.outdir/'pwscf.save/charge-density.hdf5'
    assert target.is_symlink(), 'Dependency incorporation did not create the charge-density link'
    assert target.resolve() == source.resolve()
    with h5py.File(target, 'r') as received:
        np.testing.assert_array_equal(received['test_density'][...], [17.0, 23.0])
#end def test_density_path_spaces


@isolate_nexus_core
def test_binary_path_spaces(tmp_path):
    charge_density_case(tmp_path / 'workflow with spaces', hdf5_density=False)
#end def test_binary_path_spaces


@pytest.mark.parametrize('existing', ['file', 'different_link'])
def test_density_conflict(tmp_path, existing):
    """A file or unrelated link at the destination must survive a failed transfer."""
    @isolate_nexus_core
    def check(tmp_path):
        configure(tmp_path)
        create_pseudo_files(tmp_path, ['C.BFD.upf'])
        producer = pwscf('scf', calculation='scf')
        source = Path(producer.locdir) / producer.input.control.outdir / 'pwscf.save/charge-density.dat'
        source.parent.mkdir(parents=True)
        source.write_bytes(b'producer density')
        consumer = pwscf('nscf', calculation='nscf', sync_from_scf=False)
        consumer.depends(producer, 'charge_density')
        consumer.create_directories()
        target = Path(consumer.locdir) / consumer.input.control.outdir / 'pwscf.save/charge-density.dat'
        target.parent.mkdir(parents=True)
        if existing == 'file':
            target.write_bytes(b'existing user density')
        else:
            unrelated = tmp_path / 'unrelated-density.dat'
            unrelated.write_bytes(b'existing user density')
            target.symlink_to(unrelated)
        directory = Path.cwd()
        with pytest.raises(FileExistsError):
            consumer.get_dependencies()
        assert Path.cwd() == directory
        assert target.read_bytes() == b'existing user density', \
            'A density dependency must not overwrite existing user data'
        assert target.is_symlink() == (existing == 'different_link')
    check(tmp_path)
#end def test_density_conflict
