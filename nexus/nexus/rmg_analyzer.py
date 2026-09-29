##################################################################
##  (c) Copyright 2020-  by Jaron T. Krogel                     ##
##################################################################


from __future__ import annotations

import os
import re
from copy import deepcopy
from glob import glob
from itertools import pairwise
from types import MappingProxyType

import numpy as np

from .developer import DevBase, dotdict, obj
from .generic import NexusError
from .numerics import simstats
from .rmg_input import RmgInput
from .simulation import Simulation, SimulationAnalyzer
from .structure import Structure, generate_structure
from .unit_converter import UnitConverter, convert
from .utilities import path_string

from pathlib import Path

type CellEvents    = list[int | float | str | tuple[int, np.ndarray]]
type IonRecords    = tuple[str | list[obj | np.float64] | np.ndarray, str | obj]
type QuantitiesArg = tuple[str | None] | tuple[str, str]
type QueryRet      = bool | float | np.ndarray | Structure | None
type OutputFileRet = (
    tuple[float | str | list[str] | np.float64 | np.ndarray | None, str]
    )



def as_float(text: str) -> float | None:
    """Convert a finite RMG-formatted number to a float when possible."""
    try:
        value = float(text.lower().replace('d','e'))
    except (AttributeError,ValueError):
        return None
    return value if np.isfinite(value) else None
#end def as_float


def normalize_line(line: str) -> str:
    """Collapse whitespace in an output line."""
    return ' '.join(line.split())
#end def normalize_line


def line_numbers(line: str) -> np.ndarray:
    """Return all finite, whitespace-delimited RMG numbers in a line."""
    values = []
    for token in line.replace(',',' ').split():
        value = as_float(token.strip('()[]{}'))
        if value is not None:
            values.append(value)
    return np.array(values,dtype=float)
#end def line_numbers


class RmgOutData(DevBase):
    """Read an RMG output file and collect results appropriate to its run mode.

    Parameters
    ----------
    filepath : str or os.PathLike
        Path to the RMG log output file.

    Attributes
    ----------
    path : str
        Directory containing the output file.
    abspath : str
        Absolute path to the output directory.
    outfile_name : str
        Name of the RMG output file.
    input : RmgInput or None
        Parsed control input when the referenced input file is available.
    setup_info : obj
        Parsed setup sections and derived setup data. Derived members include
        ``run_mode``, the initial ``structure``, ``cell`` volume information,
        and crystal and Cartesian ``k_points`` with optional weights.
    run_mode : str, tuple, or None
        Short RMG calculation mode: ``"scf"``, ``"nscf"``, ``"band"``,
        ``"exx"``, ``"relax"``, ``"md_VE"``, ``"md_TE"``, ``"tddft"``,
        ``"stm"``, or ``"neb"``. Input/output disagreement is represented by
        ``(input_mode, output_mode)``.
    input_run_mode, output_run_mode : str or None
        Calculation modes independently identified from the referenced input
        and the output log.
    reader_mode : str or None
        Mode used to select the structured reader stack. Output-log data take
        precedence over referenced-input data for this purpose.
    run_mode_detected : bool
        Whether a mode was available to select the structured reader stack.
    convergence : obj or None
        Electronic and ionic convergence indicators and event counts.
    timing : obj or None
        Total, per-step, and section-resolved timing data in seconds.
    energies : obj or None
        Energy data with ``history``, ``units``, ``final``, ``final_units``,
        ``direct``, and ``direct_units`` members.
    electronic : obj or None
        Fermi energies, band edges, gaps, k-points, eigenvalues, and
        occupations, charge, magnetization, force, volume, and per-atom energy
        data when reported.
    scf : obj or None
        SCF energy components, iteration indices, residuals, and timing data.
    ions : obj or None
        Detailed ionic ``steps``; cell, position, force, charge,
        magnetization, and maximum-force histories; associated units; and a
        ``structure_history`` constructed with the cell reported for each step.
    stress : obj or None
        Stress-tensor and hydrostatic-pressure histories, their units, and the
        final pressure.
    bands : obj or None
        Spin-indexed band-path distances and band energies read from companion
        band-structure files.
    md : obj or None
        Molecular-dynamics step, energy, temperature, and displacement arrays.
    md_stats : obj or None
        Statistical summaries for the molecular-dynamics arrays.
    tddft : obj or None
        Time-dependent energy changes and spin-resolved dipole histories read
        from companion files.
    neb : obj or None
        NEB controller and parallel settings, input and final path structures,
        reaction coordinate, image energies and barriers, and local-image
        histories. ``final_images`` contains ordered final structures,
        positions, cells, atoms, units, and source files when available.
    produced_files : obj or None
        Paths to recognized QMCPACK restart, EXX integral, or STM files.

    Notes
    -----
    All result members are initialized to ``None``. ``convergence`` and
    ``timing`` apply to all supported modes. ``energies``,
    ``scf``, ``ions``, and ``stress`` apply to SCF, NSCF, relaxation, molecular
    dynamics, TDDFT, and NEB modes. ``electronic`` also applies to band mode.
    ``bands``, ``md`` and ``md_stats``, ``tddft``, and ``neb`` are specific to
    their corresponding modes. ``produced_files`` applies to SCF, EXX, and STM.
    A member remains ``None`` when its data cannot be obtained. History arrays
    are ordered as they occur in the output. When no run mode can be detected,
    all readers are attempted permissively. When a mode is detected, only the
    corresponding structured reader stack is attempted. Readers skip absent or
    malformed records they recognize, but unexpected reader exceptions are not
    suppressed.

    Independently identified input and output modes are normally stored as a
    single string. A disagreement is retained as
    ``(input_mode, output_mode)`` rather than terminating parsing. The expected
    SCF input associated with an NEB image calculation is represented as
    ``"neb"``.

    Raises
    ------
    TypeError
        If ``filepath`` is not a string or path-like object.
    FileNotFoundError
        If ``filepath`` does not exist.
    IsADirectoryError
        If ``filepath`` does not identify a regular file.
    """

    # This pattern represents RMG numbers embedded in records whose structural
    # punctuation must also be recognized. Splitting those records on whitespace
    # would not reliably separate signed values, brackets, and optional exponents.
    # Match a signed integer or decimal with an optional E- or D-exponent.
    # Example: -1.2345D+02
    number_pattern = r'[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][-+]?\d+)?'

    def __init__(
        self,
        filepath : str | Path,
        input    : RmgInput | None = None,
        ) -> None:
        """Initialize the parsed data by reading an RMG output file."""
        if isinstance(filepath,os.PathLike):
            filepath = path_string(filepath)
        if not isinstance(filepath,(str,os.PathLike)):
            provided_type = type(filepath).__name__
            msg = (
                'invalid type provided for filepath\n'
                'Type expected: str or os.PathLike\n'
                f'Type provided: {provided_type}'
                )
            raise TypeError(msg)
        if not os.path.exists(filepath):
            msg = (
                'RMG log output file does not exist.\n'
                f'Path provided: {filepath}'
                )
            raise FileNotFoundError(msg)
        elif not os.path.isfile(filepath):
            msg = (
                'Path provided for RMG log output is not a file.\n'
                f'Path provided: {filepath}'
                )
            raise IsADirectoryError(msg)
        path,outfile_name = os.path.split(filepath)
        self.path         = path
        self.abspath      = os.path.abspath(path)
        self.outfile_name = outfile_name
        self.input        = input
        self.setup_info   = obj(
            run_mode  = None,
            structure = None,
            cell      = None,
            k_points  = None,
            files     = None,
            )
        self.input_run_mode  = None
        self.output_run_mode = None
        self.reader_mode     = None
        self.run_mode        = None
        self.run_mode_detected = False
        self.convergence     = None
        self.timing          = None
        self.energies        = None
        self.scf             = None
        self.ions            = None
        self.stress          = None
        self.electronic      = None
        self.bands           = None
        self.md              = None
        self.md_stats        = None
        self.tddft           = None
        self.neb             = None
        self.produced_files  = None

        with open(filepath,'r',errors='replace') as output_file:
            lines = output_file.read().splitlines()

        self.read_setup_info(lines)

        electronic_modes = {'scf','nscf','relax','md_VE','md_TE','tddft','neb'}
        eigenvalue_modes = electronic_modes|{'band'}
        supported_modes  = eigenvalue_modes|{'exx','stm'}
        mode = self.reader_mode
        self.run_mode_detected = mode is not None

        if mode is None:
            self.read_convergence(lines)
            self.read_timing(lines)
            self.read_energies(lines)
            self.read_scf(lines)
            self.read_ions(lines)
            self.read_stress(lines)
            self.read_electronic(lines)
            self.read_md(lines)
            self.read_band()
            self.read_tddft()
            self.read_neb(lines)
            self.read_produced_files()
        else:
            if mode in supported_modes:
                self.read_convergence(lines)
                self.read_timing(lines)
            if mode in electronic_modes:
                self.read_energies(lines)
                self.read_scf(lines)
                self.read_ions(lines)
                self.read_stress(lines)
            if mode in eigenvalue_modes:
                self.read_electronic(lines)
            if mode in {'md_VE','md_TE'}:
                self.read_md(lines)
            if mode=='band':
                self.read_band()
            if mode=='tddft':
                self.read_tddft()
            if mode=='neb':
                self.read_neb(lines)
            if mode in {'scf','exx','stm'}:
                self.read_produced_files()
    #end def __init__


    def read_setup_info(self, lines: list[str]) -> None:
        """Read setup sections, the run mode, and the initial structure.

        Binds ``setup_info`` to an ``obj`` containing normalized setup blocks
        and derived grid, lattice, ion, k-point, and structure data. When the
        referenced control file is available, also binds ``input``.

        Parameters
        ----------
        lines : list of str
            Complete RMG log split into lines.
        """
        setup_info = obj(
            run_mode  = None,
            structure = None,
            cell      = None,
            k_points  = None,
            files     = None,
            )
        self.setup_info = setup_info
        position_heading = 'initial ionic positions and displacements'

        def process_name(text: str) -> str:
            """Convert an RMG setup label to a normalized member name."""
            # Parenthetical annotations can occur inside a label with meaningful
            # text on either side. Delimiter splitting would discard one side,
            # while tokenization cannot identify the full annotation reliably.
            # Remove parenthetical annotations from setup labels.
            # Example: Grid Points (Linear Anisotropy: 1.000)
            text = re.sub(r'\([^)]*\)','',text)
            name = '_'.join(text.strip().lower().split())
            return name.replace('/','_').replace('-','_')
        #end def process_name

        # Parse the indented setup report into named persistent sections.
        sections      = obj()
        current       = None
        files         = None
        grid_points   = None
        lattice_setup = None
        in_setup      = False
        section_added = False
        for raw_line in lines:
            stripped = raw_line.strip()
            if not in_setup:
                if stripped.lower()!='files':
                    continue
                in_setup = True
            if normalize_line(stripped).lower().startswith(position_heading):
                break
            if len(stripped)==0:
                continue
            if not raw_line[0].isspace():
                section_name  = process_name(stripped.rstrip(':'))
                section_added = False
                if section_name=='files':
                    current = obj(
                        control_input_file = None,
                        data_output_file   = None,
                        )
                    files = current
                elif section_name=='grid_points':
                    current = obj(
                        equivalent_energy_cutoffs = None,
                        units                     = None,
                        )
                    grid_points = current
                elif section_name=='lattice_setup':
                    current       = obj()
                    lattice_setup = current
                else:
                    current = obj()
                continue
            if current is None or ':' not in stripped:
                continue
            if not section_added and section_name!='k_points':
                sections[section_name] = current
                section_added = True
            label,value = stripped.split(':',1)
            name  = process_name(label)
            value = value.strip()
            units = None

            # Convert simple Boolean, integer, and floating-point fields.
            upper_value = value.upper()
            number      = as_float(value)
            if upper_value in {'ON','OFF'}:
                value = upper_value=='ON'
            elif number is not None:
                is_integer = (
                    number.is_integer()
                    and not any(c in value.lower() for c in '.e')
                    )
                value = int(number) if is_integer else number
            else:
                # Convert numeric sequences, separating a trailing unit label.
                tokens = value.replace(',',' ').split()
                if len(tokens)>1 and as_float(tokens[-1]) is None:
                    numeric = [as_float(token) for token in tokens[:-1]]
                    if None not in numeric:
                        units  = tokens[-1]
                        tokens = tokens[:-1]
                values = [as_float(token) for token in tokens]
                if (
                    (len(values)>1 or units is not None and len(values)>0)
                    and None not in values
                    ):
                    value = np.array(values,dtype=float)
            current[name] = value
            if units is not None:
                current.units = units
        setup_info.update(sections)

        # Read the calculation mode from the run setup block.
        run_modes = []
        mode_precedence = {
            'scf'   : 0,
            'nscf'  : 1,
            'band'  : 1,
            'exx'   : 1,
            'stm'   : 1,
            'relax' : 2,
            'md_VE' : 2,
            'md_TE' : 2,
            'tddft' : 2,
            'neb'   : 3,
            }
        for line in lines:
            label,separator,value = normalize_line(line).partition(':')
            if len(separator)==0 or label.strip().lower()!='calculation type':
                continue
            mode_words = tuple(
                word.strip('.,:;()[]{}')
                for word in value.lower().replace('-',' ').split()
                )
            mode_pairs = {
                mode_words[i:i+2] for i in range(len(mode_words)-1)
                }
            if ('quench','electrons') in mode_pairs:
                run_mode = 'scf'
            elif 'nscf' in mode_words:
                run_mode = 'nscf'
            elif ('band','structure') in mode_pairs:
                run_mode = 'band'
            elif 'exx' in mode_words and any(
                word.startswith('integral') for word in mode_words
                ):
                run_mode = 'exx'
            elif (
                ('structure','optimization') in mode_pairs
                or ('relax','structure') in mode_pairs
                ):
                run_mode = 'relax'
            elif 'neb' in mode_words or ('nudged','elastic') in mode_pairs:
                run_mode = 'neb'
            elif (
                'cve' in mode_words
                or ('constant','volume') in mode_pairs
                and 'energy' in mode_words
                ):
                run_mode = 'md_VE'
            elif (
                'cvt' in mode_words
                or ('constant','temperature') in mode_pairs
                and 'energy' in mode_words
                ):
                run_mode = 'md_TE'
            elif 'tddft' in mode_words or ('time','dependent') in mode_pairs:
                run_mode = 'tddft'
            elif (
                'stm' in mode_words
                and (('charge','density') in mode_pairs or len(mode_words)==1)
                ):
                run_mode = 'stm'
            else:
                run_mode = None
            if run_mode is not None:
                run_modes.append(run_mode)
        run_mode = (
            max(run_modes,key=lambda mode:mode_precedence[mode])
            if len(run_modes)>0 else None
            )
        self.output_run_mode = run_mode
        self.reader_mode     = run_mode
        self.run_mode        = run_mode
        setup_info.run_mode  = run_mode

        # Read the lattice vectors used to construct the input structure.
        axes      = {}
        axis_unit = None
        for line in lines:
            label,separator,value = normalize_line(line).partition(':')
            if len(separator)==0:
                continue
            label_words = label.lower().split()
            if len(label_words)!=3 or label_words[1:]!=['basis','vector']:
                continue
            axis = label_words[0]
            if axis not in {'x','y','z'}:
                continue
            tokens = value.split()
            if len(tokens)<3:
                continue
            values = [as_float(token) for token in tokens[:3]]
            if any(v is None for v in values):
                continue
            axes[axis] = values
            if len(tokens)>=4:
                axis_unit = tokens[3].strip(',;')

        position_tables = []
        i = 0
        # Read each initial-position table, retaining its reported units.
        while i<len(lines):
            line = normalize_line(lines[i]).lower()
            if not line.startswith(position_heading) or '(' not in line:
                i += 1
                continue
            units = line.split('(')[-1].partition(')')[0].strip()
            if units not in {'bohr','angstrom'}:
                i += 1
                continue
            if units=='bohr':
                units = 'B'
            else:
                units = 'A'
            atoms     = []
            positions = []
            i += 1
            while i<len(lines):
                line = lines[i]
                if len(line.strip())==0 and len(atoms)>0:
                    break
                tokens     = line.split()
                atom       = tokens[0] if len(tokens)>0 else ''
                valid_atom = (
                    len(atom)>0
                    and atom[0].isalpha()
                    and all(c.isalnum() or c=='_' for c in atom)
                    and atom.lower()!='species'
                    )
                values = []
                if len(tokens)>=4:
                    values = [as_float(token) for token in tokens[1:4]]
                if valid_atom and len(values)==3 and None not in values:
                    atoms.append(atom)
                    positions.append(values)
                i += 1
            if len(atoms)>0:
                position_tables.append(
                    obj(
                        units     = units,
                        atoms     = np.array(atoms,dtype=object),
                        positions = np.array(positions,dtype=float),
                        ),
                    )

        if grid_points is not None:
            grid         = []
            grid_pe      = []
            grid_spacing = []
            for direction in ('x','y','z'):
                if direction not in grid_points:
                    break
                text   = normalize_line(str(grid_points[direction]))
                lower  = text.lower()
                values = []
                for label in ('total','per pe','spacing'):
                    start = lower.find(label)
                    if start<0:
                        break
                    remainder = text[start+len(label):].lstrip(' :')
                    tokens    = remainder.split()
                    value     = as_float(tokens[0]) if len(tokens)>0 else None
                    if value is None:
                        break
                    values.append(value)
                if len(values)!=3:
                    break
                grid.append(values[0])
                grid_pe.append(values[1])
                grid_spacing.append(values[2])
            if len(grid)==3:
                grid_points.grid         = np.array(grid,dtype=int)
                grid_points.grid_pe      = np.array(grid_pe,dtype=int)
                grid_points.grid_spacing = np.array(grid_spacing,dtype=float)
                grid_points.grid_units   = 'a0'
            cutoffs = grid_points.equivalent_energy_cutoffs
            if cutoffs is not None:
                cutoff_values = line_numbers(str(cutoffs))
                if len(cutoff_values)>=2:
                    grid_points.ecut        = cutoff_values[0]
                    grid_points.ecut_charge = cutoff_values[1]
                    grid_points.ecut_units  = grid_points.units

        if set(axes)=={'x','y','z'} and len(position_tables)>0:
            ion_positions = next(
                (table for table in position_tables if table.units=='B'),
                position_tables[0],
                )
            setup_info.ion_positions = ion_positions
            aunits        = 'B' if axis_unit in {None,'a0','B','bohr'} else 'A'
            reported_axes = np.array(
                [axes[c] for c in ('x','y','z')],
                dtype=float,
                )
            axes_array = convert(reported_axes,aunits,'B')
            positions  = convert(ion_positions.positions,ion_positions.units,'B')
            valid      = (
                axes_array.shape==(3,3)
                and positions.ndim==2
                and positions.shape[1:]==(3,)
                and len(ion_positions.atoms)==len(positions)
                )
            if valid:
                setup_info.structure = generate_structure(
                    units = 'B',
                    axes  = axes_array,
                    elem  = ion_positions.atoms,
                    pos   = positions,
                    )
                if lattice_setup is not None:
                    lattice_setup.axes = reported_axes

        kpoints  = []
        kweights = []
        # Read crystal k-points and attach them to the input structure.
        for i,line in enumerate(lines):
            header_words = {
                word.strip('.,:;()[]{}').lower() for word in line.split()
                }
            if not {'kx','ky','kz','weight','crystal'}<=header_words:
                continue
            for row_line in lines[i+1:]:
                tokens = row_line.split()
                values = []
                if len(tokens)>=4:
                    values = [as_float(token) for token in tokens[:4]]
                if len(values)!=4 or None in values:
                    if len(kpoints)>0:
                        break
                    continue
                kpoints.append(values[:3])
                kweights.append(values[3])
            break
        if len(kpoints)>0:
            kpoints  = np.array(kpoints,dtype=float)
            kweights = np.array(kweights,dtype=float)
            setup_info.k_points = obj(
                crystal        = kpoints,
                cartesian      = None,
                weights        = kweights,
                cartesian_units = '1/a0',
                )
            if setup_info.structure is not None:
                setup_info.structure.add_kpoints(
                    kpoints,
                    kweights,
                    recenter  = False,
                    cell_unit = True,
                    )

        if self.input is None and files is not None and files.control_input_file is not None:
            control_file = str(files.control_input_file)
            filepaths    = (
                os.path.join(self.path,control_file),
                os.path.join(self.path,os.path.basename(control_file)),
                os.path.join(os.path.dirname(self.path),control_file),
                )
            filepath = next(
                (path for path in filepaths if os.path.isfile(path)),None)
            if filepath is not None:
                try:
                    self.input = RmgInput(filepath)
                except (NexusError,OSError,TypeError,ValueError):
                    pass

        input_run_mode       = self.input.run_mode if self.input is not None else None
        self.input_run_mode  = input_run_mode
        self.reader_mode     = run_mode if run_mode is not None else input_run_mode
        if run_mode is None:
            reconciled_mode = input_run_mode
        elif input_run_mode is None or input_run_mode==run_mode:
            reconciled_mode = run_mode
        elif run_mode=='neb' and input_run_mode=='scf':
            reconciled_mode = run_mode
        else:
            reconciled_mode = (input_run_mode,run_mode)
        self.run_mode       = reconciled_mode
        setup_info.run_mode = reconciled_mode

        structure = setup_info.structure
        if setup_info.k_points is None and (
            self.reader_mode=='band'
            and self.input is not None
            and 'kpoints_bandstructure' in self.input
            ):
            band_path = self.input.kpoints_bandstructure
            endpoints = np.asarray(band_path.kpoints,dtype=float)
            counts    = np.asarray(band_path.counts,dtype=int)
            valid     = (
                endpoints.ndim==2
                and endpoints.shape[1:]==(3,)
                and len(endpoints)==len(counts)
                and len(endpoints)>0
                and np.all(counts>=0)
                )
            if valid:
                path_kpoints = [endpoints[0]]
                for index in range(1,len(endpoints)):
                    count = counts[index]
                    if count>0:
                        path_kpoints.extend(
                            np.linspace(
                                endpoints[index-1],
                                endpoints[index],
                                count+1,
                                )[1:],
                            )
                setup_info.k_points = obj(
                    crystal         = np.array(path_kpoints,dtype=float),
                    cartesian       = None,
                    weights         = None,
                    cartesian_units = '1/a0',
                    )
        if structure is not None:
            setup_info.cell = obj(
                volume       = abs(np.linalg.det(structure.axes)),
                volume_units = 'a0^3',
                )
            if setup_info.k_points is not None:
                kpoints = setup_info.k_points
                if kpoints.crystal is not None and len(kpoints.crystal)>0:
                    kpoints.cartesian = np.dot(
                        kpoints.crystal,
                        structure.kaxes,
                        )
        self.setup_info = setup_info
    #end def read_setup_info

    def read_convergence(self, lines: list[str]) -> None:
        """Read electronic and ionic convergence messages.

        Binds ``convergence`` to an ``obj`` containing nullable status values
        and electronic success and failure counts.

        Parameters
        ----------
        lines : list of str
            Complete RMG log split into lines.
        """
        electronic_successes = 0
        electronic_failures  = 0
        ionic_converged      = None
        for line in lines:
            text         = normalize_line(line).lower()
            not_achieved = (
                'not achieved' in text or 'not been achieved' in text)
            electronic_failure = (
                'potential convergence' in text
                and not_achieved
                or 'convergence criterion' in text
                and 'not met' in text
                )
            electronic_success = (
                'potential convergence' in text
                and 'achieved' in text
                and not electronic_failure
                )
            ionic_failure = (
                'force convergence' in text
                and not_achieved
                )
            ionic_success = (
                'force convergence' in text
                and 'achieved' in text
                and not ionic_failure
                )
            if electronic_failure:
                electronic_failures += 1
            elif electronic_success:
                electronic_successes += 1
            elif ionic_failure:
                ionic_converged = False
            elif ionic_success:
                ionic_converged = True
        electronic_converged = None
        if electronic_successes+electronic_failures>0:
            electronic_converged = (
                electronic_successes>0 and electronic_failures==0)
        if electronic_converged is not None or ionic_converged is not None:
            self.convergence = obj(
                electronic_converged = electronic_converged,
                electronic_successes = electronic_successes,
                electronic_failures  = electronic_failures,
                ionic_converged      = ionic_converged,
                )
    #end def read_convergence


    def read_timing(self, lines: list[str]) -> None:
        """Read total, per-step, and section-resolved timing information.

        Binds ``timing`` to an ``obj`` measured in seconds, with individual
        timing rows stored under ``timing.sections``.

        Parameters
        ----------
        lines : list of str
            Complete RMG log split into lines.
        """
        # Timing labels contain a variable number of words and can themselves
        # contain digits, while the two trailing numeric fields accept D-exponents,
        # infinity, and NaN. Token positions cannot distinguish these cases safely.
        # Match a numbered timing section followed by total and per-step times.
        # Example: 1-TOTAL 3.00 0.50
        time_value = r'(?:'+self.number_pattern+r'|inf|nan)'
        pattern    = re.compile(
            r'^\s*(\d+\s*-\s*.*?)\s+('+time_value+r')\s+('+time_value+r')'
            r'(?:\s+.*)?$',
            re.IGNORECASE,
            )
        timing   = None
        sections = obj()
        for line in lines:
            match = pattern.match(line)
            if match is None:
                continue
            name                    = normalize_line(match.group(1))
            prefix,separator,suffix = name.partition('-')
            if len(separator)>0:
                name = prefix.strip()+'-'+suffix.strip()
            total    = float(match.group(2).lower().replace('d','e'))
            per_step = float(match.group(3).lower().replace('d','e'))
            key_text = ''.join(
                character if character.isascii() and character.isalnum() else ' '
                for character in name.lower()
                )
            key = '_'.join(key_text.split())
            sections[key] = obj(total=total,per_step=per_step)
            if name.lower()=='1-total':
                timing = obj(
                    total    = total,
                    per_step = per_step,
                    units    = 's',
                    )
        if timing is not None:
            timing.sections = sections
            self.timing     = timing
    #end def read_timing


    def read_energies(self, lines: list[str]) -> None:
        """Read eigenvalue-sum and direct total-energy histories.

        Binds ``energies`` to an ``obj`` containing the history arrays and
        their units, as well as the final eigenvalue-sum energy and its units.

        Parameters
        ----------
        lines : list of str
            Complete RMG log split into lines.
        """
        values       = []
        units        = []
        direct       = []
        direct_units = []
        for line in lines:
            text         = normalize_line(line)
            lower        = text.lower()
            label         = None
            target_values = None
            target_units  = None
            if 'final total energy from eig sum' in lower:
                label         = 'final total energy from eig sum'
                target_values = values
                target_units  = units
            elif 'final total energy from direct' in lower:
                label         = 'final total energy from direct'
                target_values = direct
                target_units  = direct_units
            if label is None:
                continue
            remainder = text[lower.index(label)+len(label):].lstrip()
            if len(remainder)==0 or remainder[0] not in {':','='}:
                continue
            tokens = remainder[1:].split()
            if len(tokens)==0:
                continue
            value = as_float(tokens[0])
            if value is None:
                continue
            target_values.append(value)
            target_units.append(
                tokens[1].strip(',;') if len(tokens)>=2 else None,
                )
        if len(values)>0 or len(direct)>0:
            energies = obj(
                history      = None,
                units        = None,
                final        = None,
                final_units  = None,
                direct       = None,
                direct_units = None,
                )
            if len(values)>0:
                energies.history     = np.array(values,dtype=float)
                energies.units       = np.array(units,dtype=object)
                energies.final       = energies.history[-1]
                energies.final_units = energies.units[-1] or 'Ha'
            if len(direct)>0:
                energies.direct       = np.array(direct,dtype=float)
                energies.direct_units = np.array(direct_units,dtype=object)
            self.energies = energies
    #end def read_energies


    def read_scf(self, lines: list[str]) -> None:
        """Read SCF energy components, iteration indices, residuals, and times.

        Binds ``scf`` to an ``obj`` containing NumPy histories. Energies are
        in Hartree and times are in seconds.

        Parameters
        ----------
        lines : list of str
            Complete RMG log split into lines.
        """
        component_names = {
            'eigenvalue sum'  : 'eigenvalue_sum',
            'ion_ion'         : 'ion_ion',
            'electrostatic'   : 'electrostatic',
            'vxc'             : 'vxc',
            'exc'             : 'exc',
            'total energy'    : 'total_energy',
            'estimated error' : 'estimated_error',
            }
        values = dotdict(
            eigenvalue_sum  = [],
            ion_ion         = [],
            electrostatic   = [],
            vxc             = [],
            exc             = [],
            total_energy    = [],
            estimated_error = [],
            )

        # Detailed summaries contain an optional subset of multiword fields in
        # varying order, and some labels include brackets. Positional splitting
        # would couple parsing to the current order and fail when fields are absent.
        # Match fields within a detailed SCF-iteration summary.
        # Example: quench: [md: 0/2 scf: 3/20 step time: 0.20 RMS[dV]: 2e-5]
        detail_pattern = re.compile(
            r'\bmd\s*:\s*(?P<md>\d+)\s*/|'
            r'\bscf\s*:\s*(?P<scf>\d+)\s*/|'
            r'\bstep\s+time\s*:\s*(?P<step>'+self.number_pattern+r')|'
            r'\bscf\s+time\s*:\s*(?P<time>'+self.number_pattern+r')|'
            r'\brms\s*\[\s*dv\s*\]\s*:\s*(?P<rms>[^\]\s]+)',
            re.IGNORECASE,
            )
        md_steps   = []
        scf_steps  = []
        step_times = []
        scf_times  = []
        rms_dv     = []
        for line in lines:
            text = normalize_line(line)

            # Energy component records have a fixed prefix and one of two
            # delimiters, making direct line parsing independent of spacing.
            if text.startswith('@@'):
                component       = text[2:].strip()
                delimiter_sites = [
                    site for site in (component.find(':'),component.find('='))
                    if site>=0
                    ]
                if len(delimiter_sites)>0:
                    delimiter_site = min(delimiter_sites)
                    label          = component[:delimiter_site].strip().lower()
                    name           = component_names.get(label)
                    tokens         = component[delimiter_site+1:].split()
                    if name is not None and len(tokens)>0:
                        token = tokens[0]
                        value = np.nan if token.strip('*')=='' else as_float(token)
                        if value is not None:
                            values[name].append(value)

            summary_label,separator,_ = text.partition(':')
            if len(separator)==0 or summary_label.lower()!='quench':
                continue
            details = dotdict(
                md   = None,
                scf  = None,
                step = None,
                time = None,
                rms  = None,
                )
            for match in detail_pattern.finditer(line):
                details[match.lastgroup] = match.group(match.lastgroup)
            md_steps.append(int(details.md) if details.md is not None else -1)
            scf_steps.append(int(details.scf) if details.scf is not None else -1)
            step_times.append(
                as_float(details.step) if details.step is not None else np.nan,
                )
            scf_times.append(
                as_float(details.time) if details.time is not None else np.nan,
                )
            rms = as_float(details.rms) if details.rms is not None else None
            rms_dv.append(rms if rms is not None else np.nan)

        if len(values.total_energy)>0:
            scf = obj()
            for name,array in values.items():
                scf[name] = np.array(array,dtype=float)
            scf.md_steps     = np.array(md_steps,dtype=int)
            scf.scf_steps    = np.array(scf_steps,dtype=int)
            scf.step_times   = np.array(step_times,dtype=float)
            scf.scf_times    = np.array(scf_times,dtype=float)
            scf.rms_dv       = np.array(rms_dv,dtype=float)
            scf.energy_units = 'Ha'
            scf.time_units   = 's'
            self.scf         = scf
    #end def read_scf


    def read_ions(self, lines: list[str]) -> None:
        """Read ionic records, cells, and trajectory-level structures."""
        records,structures = self.read_ion_records(
            lines,
            self.setup_info.structure,
            )
        if len(records)==0:
            return
        ions = obj(
            steps             = obj(dict(enumerate(records))),
            cell_history      = None,
            cell_units        = None,
            position_history  = None,
            position_units    = 'a0',
            forces            = None,
            force_units       = 'Ha/a0',
            charges           = None,
            magnetizations    = None,
            max_forces        = None,
            structure_history = None,
            )
        if all(record.cell is not None for record in records):
            ions.cell_history = np.array(
                [record.cell for record in records],
                dtype=float,
                )
            ions.cell_units = 'a0'
        if len({len(record.atoms) for record in records})==1:
            ions.position_history = np.array(
                [record.positions for record in records],
                dtype=float,
                )
            ions.forces = np.array(
                [record.forces for record in records],
                dtype=float,
                )
            ions.charges = np.array(
                [record.charges for record in records],
                dtype=float,
                )
            ions.magnetizations = np.array(
                [record.magnetizations for record in records],
                dtype=float,
                )
            ions.max_forces = np.array(
                [np.linalg.norm(record.forces,axis=1).max()
                 for record in records],
                dtype=float,
                )
            if len(structures)==len(records):
                ions.structure_history = structures
        self.ions = ions
    #end def read_ions


    def read_stress(self, lines: list[str]) -> None:
        """Parse stress tensors and derive hydrostatic pressures.

        Binds ``stress`` to an ``obj`` containing tensor and pressure histories,
        their shared unit label, and the final hydrostatic pressure.

        Parameters
        ----------
        lines : list of str
            Complete RMG log split into lines.
        """
        tensors = []
        for i,line in enumerate(lines):
            normalized = normalize_line(line).lower()
            # Match the heading for a total stress tensor reported in kbar.
            # Example: stress total in unit of kbar
            if 'stress total' not in normalized or 'kbar' not in normalized:
                continue
            rows = []
            j    = i+1
            while j<len(lines) and len(rows)<3:
                row_line = lines[j]
                j += 1
                if len(row_line.strip())==0:
                    continue
                values = []
                for token in row_line.replace(',',' ').split():
                    value = as_float(token)
                    if value is None:
                        break
                    values.append(value)
                if len(values)<3:
                    if len(rows)>0:
                        rows = []
                        break
                    continue
                if len(values)>=4 and int(values[0])==len(rows)+1:
                    values = values[1:]
                rows.append(values[:3])
            if len(rows)==3:
                tensors.append(rows)
        if len(tensors)>0:
            tensors   = np.array(tensors,dtype=float)
            pressures = -np.trace(tensors,axis1=1,axis2=2)/3.0
            self.stress = obj(
                tensors          = tensors,
                units            = 'kbar',
                pressure_history = pressures,
                pressure         = pressures[-1],
                )
    #end def read_stress


    def read_electronic(self, lines: list[str]) -> None:
        """Parse electronic quantities exposed by ``RmgAnalyzer``.

        Binds ``electronic`` to an ``obj`` containing Fermi energies, band
        edges, gaps, charge and magnetization values, summed forces, per-atom
        volume and energy, k-point-major eigenvalues and occupations, and
        k-points.

        Parameters
        ----------
        lines : list of str
            Complete RMG log split into lines.
        """
        def assigned_value(text: str, lower: str, *labels: object) -> float | None:
            """Return a numeric value following a labeled assignment."""
            for label in labels:
                index = lower.find(label)
                if index<0:
                    continue
                remainder = text[index+len(label):].lstrip()
                if len(remainder)==0 or remainder[0] not in {':','='}:
                    continue
                tokens = remainder[1:].split()
                if len(tokens)==0:
                    continue
                value = as_float(tokens[0].strip(',;'))
                if value is not None:
                    return value
            return None
        #end def assigned_value

        data = obj(
            fermi_energies          = [],
            valence_band_maxima     = [],
            conduction_band_minima  = [],
            band_gaps               = [],
            total_charges           = [],
            total_magnetizations    = [],
            absolute_magnetizations = [],
            sum_forces              = [],
            volume_per_atom         = [],
            energy_per_atom         = [],
            kpoints_crystal         = None,
            kpoints                 = None,
            eigenvalues             = None,
            occupations             = None,
            )

        # Each row can contain several value/occupation pairs with arbitrary
        # whitespace inside and outside the brackets. Plain token positions are
        # therefore unstable and cannot preserve the pair boundaries safely.
        # Match one eigenvalue followed by its bracketed occupation.
        # Example: -6.4238 [2.000]
        npat         = self.number_pattern
        pair_pattern = re.compile(
            r'('+npat+r')\s*\[\s*('+npat+r')\s*\]',
            re.IGNORECASE,
            )
        datasets = []
        dataset  = dotdict()
        kpoint   = None
        spin     = 'none'
        # Collect scalar results and candidate eigenvalue tables in one pass.
        for line in lines:
            text  = normalize_line(line)
            lower = text.lower()
            fermi = assigned_value(text,lower,'fermi energy')
            vbm   = assigned_value(text,lower,'valence band maximum')
            cbm   = assigned_value(
                text,
                lower,
                'conduction band minimum',
                'conduction band minumm',
                )
            gap                    = assigned_value(text,lower,'band gap')
            total_charge           = assigned_value(
                text,
                lower,
                'total charge in supercell',
                )
            total_magnetization    = assigned_value(
                text,
                lower,
                'total magnetization',
                )
            absolute_magnetization = assigned_value(
                text,
                lower,
                'absolute magnetization',
                )
            if fermi is not None:
                data.fermi_energies.append(fermi)
            elif vbm is not None and cbm is not None:
                data.valence_band_maxima.append(vbm)
                data.conduction_band_minima.append(cbm)
            elif gap is not None:
                data.band_gaps.append(gap)
            elif total_charge is not None:
                data.total_charges.append(total_charge)
            elif total_magnetization is not None:
                data.total_magnetizations.append(total_magnetization)
            elif absolute_magnetization is not None:
                data.absolute_magnetizations.append(absolute_magnetization)
            elif lower.startswith('sum force'):
                values = line_numbers(text.partition('=')[2])
                if len(values)>=3:
                    data.sum_forces.append(values[:3])
            elif 'volume and energy per atom' in lower:
                values = line_numbers(text.partition('=')[2])
                if len(values)>=2:
                    data.volume_per_atom.append(values[0])
                    data.energy_per_atom.append(values[1])

            if 'kohn sham eigenvalues' in lower and 'k-point' in lower:
                kpoint_start = lower.rfind('k-point')+len('k-point')
                kpoint_text  = text[kpoint_start:]
                index_text,separator,coordinates_text = kpoint_text.partition(']')
                if len(separator)==0 or '[' not in index_text:
                    continue
                try:
                    index = int(index_text.rsplit('[',1)[1].strip())
                except ValueError:
                    continue
                coordinate_tokens = coordinates_text.lstrip(' :').split()
                coordinates       = [as_float(v) for v in coordinate_tokens[:3]]
                if len(coordinates)!=3 or None in coordinates:
                    continue
                if index in dataset:
                    datasets.append(dataset)
                    dataset = dotdict()
                dataset[index] = dotdict(
                    kpoint   = np.array(coordinates,dtype=float),
                    channels = dotdict(),
                    )
                kpoint = index
                spin   = 'none'
                continue
            if kpoint is None:
                continue
            if 'spin up' in lower:
                spin = 'up'
                continue
            elif 'spin down' in lower:
                spin = 'down'
                continue
            row_prefix,row_separator,row_text = line.lstrip().partition(']')
            if (
                len(row_separator)==0
                or not row_prefix.lower().startswith('[kpt')
                ):
                continue
            pairs = pair_pattern.findall(row_text)
            if len(pairs)==0:
                continue
            channels = dataset[kpoint].channels
            eigs,occs = channels.setdefault(spin,[[],[]])
            for eigenvalue,occupation in pairs:
                eigenvalue = as_float(eigenvalue)
                occupation = as_float(occupation)
                if eigenvalue is not None and occupation is not None:
                    eigs.append(eigenvalue)
                    occs.append(occupation)

        for name,values in data.items():
            if values is not None:
                data[name] = np.array(values,dtype=float)
        data.energy_units          = 'eV'
        data.magnetization_units   = 'Bohr mag/cell'
        data.sum_force_units       = 'Ha/a0'
        data.energy_per_atom_units = 'eV'

        if len(dataset)>0:
            datasets.append(dataset)
        # Retain the final complete table with consistent spin and band counts.
        expected_kpoints = None
        if self.setup_info.k_points is not None:
            expected_kpoints = len(self.setup_info.k_points.crystal)
        for candidate in reversed(datasets):
            indices = sorted(candidate)
            if indices!=list(range(len(indices))):
                continue
            if expected_kpoints is not None and len(indices)!=expected_kpoints:
                continue
            spin_channels = set()
            for record in candidate.values():
                spin_channels.update(record.channels)
            if spin_channels=={'none'}:
                spins = ['none']
            elif spin_channels=={'up','down'}:
                spins = ['up','down']
            else:
                continue
            channels = [
                candidate[index].channels.get(spin)
                for index in indices for spin in spins
                ]
            if any(
                channel is None
                or len(channel[0])==0
                or len(channel[0])!=len(channel[1])
                for channel in channels
                ):
                continue
            if len({len(channel[0]) for channel in channels})!=1:
                continue
            data.kpoints_crystal = np.array(
                [candidate[i].kpoint for i in indices],
                dtype=float,
                )
            data.eigenvalues = np.array(
                [[candidate[i].channels[spin][0] for spin in spins]
                 for i in indices],
                dtype=float,
                )
            data.occupations = np.array(
                [[candidate[i].channels[spin][1] for spin in spins]
                 for i in indices],
                dtype=float,
                )
            if spins==['none']:
                data.eigenvalues = data.eigenvalues[:,0,:]
                data.occupations = data.occupations[:,0,:]
            if self.setup_info.structure is not None:
                data.kpoints = np.dot(
                    data.kpoints_crystal,
                    self.setup_info.structure.kaxes,
                    )
            break

        nfound = sum(v.size for v in data.values() if isinstance(v,np.ndarray))
        if nfound>0:
            self.electronic = data
    #end def read_electronic


    def read_md(self, lines: list[str]) -> None:
        """Read molecular-dynamics records and compute summary statistics."""
        records = []
        for line in lines:
            tokens = line.split()
            if (
                len(tokens)<7
                or not tokens[0].upper().startswith(('@CVE','@CVT'))
                ):
                continue
            values = [as_float(token) for token in tokens[1:7]]
            if None not in values:
                records.append(values)
        if len(records)==0:
            return
        values  = np.array(records,dtype=float)
        self.md = obj(
            step              = values[:,0].astype(int),
            potential_energy  = values[:,1],
            kinetic_energy    = values[:,2],
            total_energy      = values[:,3],
            temperature       = values[:,4],
            displacement      = values[:,5],
            energy_units      = 'Ha',
            temperature_units = 'K',
            )
        statistics = obj()
        for name,data in self.md.items():
            if isinstance(data,np.ndarray):
                mean,var,error,kappa = simstats(data)
                statistics[name]     = obj(
                    mean  = mean,
                    var   = var,
                    error = error,
                    kappa = kappa,
                    )
        self.md_stats = statistics
    #end def read_md


    def read_band(self) -> None:
        """Read spin-resolved band structures from companion data files."""
        prefix  = self.outfile_name.removesuffix('.log')
        pattern = os.path.join(
            self.path,
            prefix+'_spin*.bandstructure.dat',
            )
        bands = obj()
        for filepath in sorted(glob(pattern)):
            filename = os.path.basename(filepath)
            suffix   = '.bandstructure.dat'
            stem     = filename.removesuffix(suffix)
            base,separator,spin_text = stem.rpartition('_spin')
            if (
                filename==stem
                or len(separator)==0
                or len(base)==0
                or not spin_text.isdigit()
                ):
                continue
            groups = []
            group  = []
            with open(filepath,'r') as band_file:
                for line in band_file:
                    if '&&' in line:
                        if len(group)>0:
                            groups.append(np.array(group,dtype=float))
                            group = []
                        continue
                    tokens = line.replace(',',' ').split()
                    values = []
                    if len(tokens)>=2:
                        values = [as_float(token) for token in tokens[:2]]
                    if len(values)==2 and None not in values:
                        group.append(values)
            if len(group)>0:
                groups.append(np.array(group,dtype=float))
            if len(groups)>0 and len({len(group) for group in groups})==1:
                bands[int(spin_text)] = obj(
                    distance = groups[0][:,0],
                    energies = np.array(
                        [group[:,1] for group in groups],
                        dtype=float,
                        ),
                    energy_units = 'eV',
                    filepath     = filepath,
                    )
        if len(bands)>0:
            self.bands = bands
    #end def read_band


    def read_tddft(self) -> None:
        """Read TDDFT energy and spin-resolved dipole time series."""
        prefix       = self.outfile_name.removesuffix('.log')
        energy_file  = os.path.join(self.path,prefix+'_totalE')
        dipole_files = sorted(
            glob(os.path.join(
                self.path,
                prefix+'_spin*_dipole.dat',
                )),
            )
        tddft = obj()
        if os.path.isfile(energy_file):
            rows = []
            with open(energy_file,'r') as data_file:
                for line in data_file:
                    if line.lstrip().startswith('&&'):
                        continue
                    tokens = line.replace(',',' ').split()
                    values = []
                    if len(tokens)>=5:
                        values = [as_float(token) for token in tokens[:5]]
                    if len(values)==5 and None not in values:
                        rows.append(values)
            if len(rows)>0:
                values = np.array(rows,dtype=float)
                tddft.energy = obj(
                    time                  = values[:,0],
                    kinetic_pseudo_change = values[:,1],
                    hartree_change        = values[:,2],
                    xc_change             = values[:,3],
                    total_energy_change   = values[:,4],
                    energy_units          = 'Ha',
                    filepath              = energy_file,
                    )
        dipoles = obj()
        for filepath in dipole_files:
            rows         = []
            field        = None
            ground_state = None
            with open(filepath,'r') as data_file:
                for line in data_file:
                    lower = normalize_line(line).lower()
                    if 'electric field' in lower:
                        values = line_numbers(line.partition(':')[2])
                        if len(values)>=3:
                            field = values[:3]
                    elif 'dipole at' in lower:
                        values = line_numbers(line.partition(':')[2])
                        if len(values)>=3:
                            ground_state = values[:3]
                    elif not line.lstrip().startswith('&&'):
                        tokens = line.replace(',',' ').split()
                        values = []
                        if len(tokens)>=4:
                            values = [as_float(token) for token in tokens[:4]]
                        if len(values)==4 and None not in values:
                            rows.append(values)
            if len(rows)>0:
                filename = os.path.basename(filepath)
                suffix   = '_dipole.dat'
                stem     = filename.removesuffix(suffix)
                _,separator,spin_text = stem.rpartition('_spin')
                valid_spin = (
                    filename!=stem
                    and len(separator)>0
                    and spin_text.isdigit()
                    )
                if valid_spin:
                    spin = int(spin_text)
                else:
                    spin = len(dipoles)
                values = np.array(rows,dtype=float)
                dipoles[spin] = obj(
                    time           = values[:,0],
                    dipole         = values[:,1:4],
                    electric_field = field,
                    ground_state   = ground_state,
                    filepath       = filepath,
                    )
        if len(dipoles)>0:
            tddft.dipoles = dipoles
        if len(tddft)>0:
            self.tddft = tddft
    #end def read_tddft


    def read_neb(self, lines: list[str]) -> None:
        """Read NEB controller, path, energy, and final-image data.

        Final reported image geometries are collected in ``final_images`` in
        path order. Its position and cell arrays are in bohr and remain ``None``
        unless every image supplies compatible data.
        """
        def read_assignments(filepath: str) -> dict[str, str]:
            """Read quoted, possibly multiline controller assignments."""
            values = {}
            with open(filepath,'r') as control_file:
                control_lines = control_file.read().splitlines()
            index = 0
            while index<len(control_lines):
                line = control_lines[index]
                index += 1
                if '=' not in line:
                    continue
                key,value = line.split('=',1)
                key   = key.strip()
                value = value.strip()
                if len(key)==0 or len(value)==0:
                    continue
                quote = value[0] if value[0] in {'"',"'"} else None
                if quote is None:
                    values[key] = value
                else:
                    value = value[1:]
                    if value.endswith(quote):
                        values[key] = value[:-1]
                        continue
                    parts = [value]
                    while index<len(control_lines):
                        part = control_lines[index]
                        index += 1
                        if quote in part:
                            parts.append(part.split(quote,1)[0])
                            break
                        parts.append(part)
                    values[key] = ('\n').join(parts)
            return values
        #end def read_assignments

        def as_int(value: str) -> int | None:
            """Convert a controller value to an integer when possible."""
            try:
                return int(value)
            except (TypeError,ValueError):
                return None
        #end def as_int

        def final_energy(filepath: str) -> float | None:
            """Return the last final eigenvalue-sum energy in Hartree."""
            value = None
            units = None
            try:
                with open(filepath,'r') as output_file:
                    energy_lines = output_file.read().splitlines()
            except (OSError,UnicodeError):
                return None
            for line in energy_lines:
                text  = normalize_line(line)
                lower = text.lower()
                label = next((
                    candidate for candidate in (
                        'final total energy from eig sum',
                        'final total energy from eigenvalue sum',
                        )
                    if candidate in lower
                    ),None)
                if label is None:
                    continue
                remainder = text[lower.index(label)+len(label):].lstrip()
                if len(remainder)==0 or remainder[0] not in {':','='}:
                    continue
                tokens = remainder[1:].split()
                if len(tokens)<2:
                    continue
                candidate        = as_float(tokens[0].strip('.,:;()[]{}'))
                candidate_units  = tokens[1].strip('.,:;()[]{}')
                normalized_units = {
                    'ev' : 'eV',
                    'ha' : 'Ha',
                    'ry' : 'Ry',
                    }.get(candidate_units.lower())
                if candidate is not None and normalized_units is not None:
                    value = candidate
                    units = normalized_units
            if value is None or units is None:
                return None
            try:
                return convert(value,units,'Ha')
            except (KeyError,TypeError,ValueError):
                return None
        #end def final_energy

        neb = obj(
            controller_file           = None,
            calculation_mode          = None,
            spin_polarized            = None,
            num_intermediate_images   = None,
            num_images                = None,
            images_per_node           = None,
            max_steps                 = None,
            spring_constant           = None,
            spring_constant_units     = 'Ha/B^2',
            initial_input_file        = None,
            final_input_file          = None,
            image_directories         = None,
            image_input_files         = None,
            image_log_files           = None,
            image_mpi_processes       = None,
            input_structures          = None,
            final_images              = None,
            reaction_coordinate       = None,
            reaction_coordinate_units = 'B',
            energies                  = None,
            relative_energies         = None,
            energy_units              = 'Ha',
            forward_barrier           = None,
            reverse_barrier           = None,
            barrier_image_index       = None,
            parallel                  = None,
            local_image               = None,
            )

        constrained_images = []
        neb_calls          = 0
        for line in lines:
            text  = normalize_line(line)
            lower = text.lower()
            if neb.parallel is None:
                words = ''.join(
                    character if character.isalnum() else ' '
                    for character in lower
                    ).split()
                total_index = next((
                    index for index,word in enumerate(words)
                    if word=='total'
                       and (index>=1 and words[index-1]=='images' or index>=2 and words[index-2:index]==['image','s'])
                    ),None)
                per_index = next((
                    index for index,word in enumerate(words)
                    if word=='per'
                       and index+1<len(words)
                       and words[index+1]=='node'
                    ),None)
                mpi_index = next((
                    index for index,word in enumerate(words)
                    if word=='mpi'
                       and index+2<len(words)
                       and words[index+1] in {'process','processes'}
                       and words[index+2]=='image'
                    ),None)
                layout_indices = (total_index,per_index,mpi_index)
                layout_values  = []
                if 'rmg initialization' in lower and None not in layout_indices:
                    for index in layout_indices:
                        value = next((
                            as_float(word) for word in reversed(words[:index])
                            if as_float(word) is not None
                            ),None)
                        layout_values.append(value)
                if (
                    len(layout_values)==3
                    and None not in layout_values
                    and all(value.is_integer() for value in layout_values)
                    ):
                    neb.parallel = obj(
                        num_intermediate_images = int(layout_values[0]),
                        images_per_node         = int(layout_values[1]),
                        mpi_processes_per_image = int(layout_values[2]),
                        )
            if 'neb call' in lower:
                neb_calls += 1
            label = 'entering constrained forces for image'
            if label in lower:
                remainder = text[lower.index(label)+len(label):].lstrip(' :')
                tokens    = remainder.split()
                value = None
                if len(tokens)>0:
                    value = as_float(tokens[0].strip('.,:;()[]{}'))
                if value is not None and value.is_integer():
                    constrained_images.append(int(value))

        local_index = None
        if len(constrained_images)>0:
            local_index = constrained_images[-1]
        energy         = None
        energy_units   = None
        energy_history = None
        if self.energies is not None:
            energy         = self.energies.final
            energy_units   = self.energies.final_units
            energy_history = self.energies.history
        position_history  = None
        position_units    = None
        cell_history      = None
        cell_units        = None
        force_history     = None
        force_units       = None
        max_force_history = None
        structure_history = None
        if self.ions is not None:
            position_history  = self.ions.position_history
            position_units    = self.ions.position_units
            cell_history      = self.ions.cell_history
            cell_units        = self.ions.cell_units
            force_history     = self.ions.forces
            force_units       = self.ions.force_units
            max_force_history = self.ions.max_forces
            structure_history = self.ions.structure_history
        neb.local_image = obj(
            index                   = local_index,
            neb_calls               = neb_calls,
            constrained_force_calls = np.array(
                constrained_images,
                dtype=int,
                ),
            energy            = energy,
            energy_units      = energy_units,
            energy_history    = energy_history,
            position_history  = position_history,
            position_units    = position_units,
            cell_history      = cell_history,
            cell_units        = cell_units,
            force_history     = force_history,
            force_units       = force_units,
            max_force_history = max_force_history,
            structure_history = structure_history,
            )

        controller_candidates = (
            os.path.join(self.path,'ctrl_init.dat'),
            os.path.join(os.path.dirname(self.path),'ctrl_init.dat'),
            )
        controller_file = next((
            os.path.abspath(filepath)
            for filepath in controller_candidates
            if os.path.isfile(filepath)
            ),None)
        if controller_file is None:
            self.neb = neb
            return

        neb.controller_file = controller_file
        try:
            control = read_assignments(controller_file)
        except (OSError,UnicodeError):
            control = {}
        controller_path = os.path.dirname(controller_file)

        nintermediate               = as_int(control.get('num_images'))
        neb.num_intermediate_images = nintermediate
        if nintermediate is not None:
            neb.num_images = nintermediate+2
        neb.calculation_mode = control.get('calculation_mode')
        neb.images_per_node  = as_int(control.get('image_per_node'))
        neb.max_steps        = as_int(control.get('max_neb_steps'))
        neb.spring_constant  = as_float(control.get('neb_spring_constant'))
        spin_polarized       = control.get('spin_polarization')
        if spin_polarized is not None:
            spin_polarized = spin_polarized.strip().lower()
            if spin_polarized in {'true','yes','1','false','no','0'}:
                neb.spin_polarized = spin_polarized in {'true','yes','1'}

        initial_file = control.get('input_file_initial_image')
        final_file   = control.get('input_file_final_image')
        if initial_file is not None:
            neb.initial_input_file = os.path.abspath(
                os.path.join(
                    controller_path,
                    initial_file,
                    ),
                )
        if final_file is not None:
            neb.final_input_file = os.path.abspath(
                os.path.join(
                    controller_path,
                    final_file,
                    ),
                )

        image_directories   = []
        image_input_files   = []
        image_mpi_processes = []
        image_info          = control.get('image_infos')
        if image_info is not None:
            for line in image_info.splitlines():
                tokens = line.split()
                if len(tokens)<2:
                    continue
                directory = os.path.abspath(
                    os.path.join(
                        controller_path,
                        tokens[0],
                        ),
                    )
                image_directories.append(directory)
                image_input_files.append(os.path.join(directory,tokens[1]))
                image_mpi_processes.append(
                    as_int(tokens[2]) if len(tokens)>=3 else None,
                    )
        if len(image_directories)>0:
            neb.image_directories   = image_directories
            neb.image_mpi_processes = np.array(
                image_mpi_processes,
                dtype=object,
                )

        ordered_input_files = []
        if neb.initial_input_file is not None:
            ordered_input_files.append(neb.initial_input_file)
        ordered_input_files.extend(image_input_files)
        if neb.final_input_file is not None:
            ordered_input_files.append(neb.final_input_file)
        if len(ordered_input_files)>0:
            neb.image_input_files = ordered_input_files

        input_structures = []
        for filepath in ordered_input_files:
            structure = None
            if os.path.isfile(filepath):
                try:
                    structure = RmgInput(filepath).return_structure('B')
                except (NexusError,KeyError,TypeError,ValueError):
                    pass
            input_structures.append(structure)
        if any(structure is not None for structure in input_structures):
            neb.input_structures = input_structures
        if (
            len(input_structures)>0
            and all(structure is not None for structure in input_structures)
            ):
            coordinate       = [0.0]
            valid_coordinate = True
            for previous,current in pairwise(input_structures):
                if previous.pos.shape!=current.pos.shape:
                    valid_coordinate = False
                    break
                coordinate.append(
                    coordinate[-1]+np.linalg.norm(current.pos-previous.pos),
                    )
            if valid_coordinate:
                neb.reaction_coordinate = np.array(coordinate,dtype=float)

        image_logs = []
        for filepath in ordered_input_files:
            pattern = os.path.join(
                os.path.dirname(filepath),
                os.path.basename(filepath)+'.*.log',
                )
            image_logs.append(max(glob(pattern),default=None))
        if len(image_logs)>0:
            neb.image_log_files = image_logs

            final_records    = []
            final_structures = []
            for index,filepath in enumerate(image_logs):
                record    = None
                structure = None
                initial_structure = None
                if index<len(input_structures):
                    initial_structure = input_structures[index]
                if filepath is not None:
                    try:
                        with open(filepath,'r') as output_file:
                            image_lines = output_file.read().splitlines()
                    except (OSError,UnicodeError):
                        image_lines = []
                    records,structures = self.read_ion_records(
                        image_lines,
                        initial_structure,
                        )
                    if len(records)>0:
                        record = records[-1]
                        structure = structures.get(len(records)-1,None)
                final_records.append(record)
                final_structures.append(structure)

            final_images = obj(
                structures     = final_structures,
                positions      = None,
                position_units = None,
                cells          = None,
                cell_units     = None,
                atoms          = None,
                source_files   = image_logs,
                )
            complete = (
                len(final_records)>0
                and all(record is not None for record in final_records)
                )
            if complete:
                atom_counts = {len(record.atoms) for record in final_records}
                if len(atom_counts)==1:
                    final_images.positions = np.array(
                        [record.positions for record in final_records],
                        dtype=float,
                        )
                    final_images.position_units = 'a0'
                    final_images.atoms = np.array(
                        [record.atoms for record in final_records],
                        dtype=object,
                        )
                if all(record.cell is not None for record in final_records):
                    final_images.cells = np.array(
                        [record.cell for record in final_records],
                        dtype=float,
                        )
                    final_images.cell_units = 'a0'
            neb.final_images = final_images

        energies = np.full(len(ordered_input_files),np.nan,dtype=float)
        if len(energies)>0:
            initial_energy     = as_float(control.get('totale_initial_image'))
            final_image_energy = as_float(control.get('totale_final_image'))
            if initial_energy is not None:
                energies[0] = initial_energy
            if final_image_energy is not None:
                energies[-1] = final_image_energy
            for index,filepath in enumerate(image_logs[1:-1],start=1):
                if filepath is not None:
                    value = final_energy(filepath)
                    if value is not None:
                        energies[index] = value
            if np.any(np.isfinite(energies)):
                neb.energies = energies
            if np.all(np.isfinite(energies)):
                barrier_index           = int(np.argmax(energies))
                neb.relative_energies   = energies-energies[0]
                neb.forward_barrier     = energies[barrier_index]-energies[0]
                neb.reverse_barrier     = energies[barrier_index]-energies[-1]
                neb.barrier_image_index = barrier_index

        self.neb = neb
    #end def read_neb


    def read_produced_files(self) -> None:
        """Locate recognized files produced by EXX, STM, and SCF runs.

        Binds ``produced_files`` to an ``obj`` containing the QMCPACK restart
        path when the file exists.
        """
        produced_files = obj()
        mode = self.reader_mode
        if mode=='exx' or mode is None:
            files = sorted(
                glob(os.path.join(
                    self.path,
                    '*exx*integral*.h5',
                    )),
                )
            if len(files)>0:
                produced_files.exx_integrals = files
        if mode=='stm' or mode is None:
            files = sorted(glob(os.path.join(self.path,'STM','*.stm')))
            cubes = sorted(glob(os.path.join(self.path,'STM','*.cube')))
            if len(files)>0:
                produced_files.stm = files
            if len(cubes)>0:
                produced_files.stm_cube = cubes
        files = self.setup_info.files
        if (
            (mode=='scf' or mode is None)
            and files is not None
            and files.data_output_file is not None
            ):
            qmcpack_file = os.path.join(
                self.path,
                str(files.data_output_file)+'.h5',
                )
            if os.path.isfile(qmcpack_file):
                produced_files.qmcpack_restart = qmcpack_file
        if len(produced_files)>0:
            self.produced_files = produced_files
    #end def read_produced_files
    def read_cell_events(
        self,
        lines             : list[str],
        initial_structure : Structure | None = None,
        ) -> CellEvents:
        """Return line-indexed lattice cells reported in an RMG output."""
        events        = []
        pending       = {}
        pending_units = 'B'
        row_mode      = False

        def set_units(text: str) -> str | None:
            """Return cell units identified in a heading or row."""
            lower = text.lower()
            if 'angstrom' in lower:
                return 'A'
            if 'bohr' in lower or 'a0' in lower:
                return 'B'
            return None
        #end def set_units

        def add_cell(index: int) -> None:
            """Add a complete pending cell in bohr."""
            nonlocal pending
            if set(pending)!={0,1,2}:
                return
            cell = np.array([pending[i] for i in range(3)],dtype=float)
            events.append((index,convert(cell,pending_units,'B')))
            pending = {}
        #end def add_cell

        for index,line in enumerate(lines):
            text  = normalize_line(line)
            lower = text.lower()
            if (
                'lattice setup' in lower
                or 'lattice vectors' in lower
                or 'cell vectors' in lower
                ):
                units = set_units(lower)
                if units is not None:
                    pending_units = units
                pending  = {}
                row_mode = 'vectors' in lower
                continue

            label,separator,value = text.partition(':')
            label_words = label.lower().split()
            if (
                len(separator)>0
                and len(label_words)==3
                and label_words[1:]==['basis','vector']
                and label_words[0] in {'x','y','z'}
                ):
                tokens = value.split()
                values = [as_float(token) for token in tokens[:3]]
                if len(values)==3 and None not in values:
                    axis = {'x':0,'y':1,'z':2}[label_words[0]]
                    pending[axis] = values
                    units = set_units(value)
                    if units is not None:
                        pending_units = units
                    add_cell(index)
                continue

            tokens = text.replace(',',' ').split()
            is_cell_row = len(tokens)>0 and tokens[0].upper()=='@CELL'
            if not is_cell_row and not row_mode:
                continue
            if is_cell_row:
                tokens = tokens[1:]
            values = [as_float(token.strip('()[]{}')) for token in tokens]
            axis   = len(pending)
            if len(values)>=4 and values[0] in {1.0,2.0,3.0}:
                axis   = int(values[0])-1
                values = values[1:]
            if len(values)>=3 and None not in values[:3] and axis in {0,1,2}:
                pending[axis] = values[:3]
                add_cell(index)
                if len(pending)==0:
                    row_mode = False

        if initial_structure is not None:
            initial_cell = np.asarray(initial_structure.axes,dtype=float)
            if len(events)==0 or not np.allclose(events[0][1],initial_cell):
                events.insert(0,(-1,initial_cell))
        return events
    #end def read_cell_events

    def read_ion_records(
        self,
        lines             : list[str],
        initial_structure : Structure | None = None,
        ) -> IonRecords:
        """Return ionic records and structures without binding analyzer data."""
        records     = []
        structures  = obj()
        cell_events = self.read_cell_events(lines,initial_structure)
        index       = 0
        while index<len(lines):
            header_index  = index
            header_tokens = lines[index].split()
            is_header     = (
                len(header_tokens)>=3
                and header_tokens[0].upper()=='@ION'
                and header_tokens[1].lower()=='ion'
                and header_tokens[2].lower()=='species'
                )
            if not is_header:
                index += 1
                continue
            atoms          = []
            positions      = []
            charges        = []
            magnetizations = []
            forces         = []
            movable        = []
            index += 1
            while index<len(lines):
                tokens = lines[index].split()
                if len(tokens)==0 or tokens[0].upper()!='@ION':
                    break
                index += 1
                if len(tokens)<14:
                    continue
                values = [as_float(value) for value in tokens[3:14]]
                if None in values:
                    continue
                move_values = values[8:11]
                if not all(value.is_integer() for value in move_values):
                    continue
                atoms.append(tokens[2])
                positions.append(values[:3])
                charges.append(values[3])
                magnetizations.append(values[4])
                forces.append(values[5:8])
                movable.append([int(value) for value in move_values])
            if len(atoms)==0:
                continue
            cell = next((
                event_cell for event_index,event_cell in reversed(cell_events)
                if event_index<header_index
                ),None)
            record = obj(
                atoms          = np.array(atoms,dtype=object),
                cell           = cell,
                cell_units     = 'a0' if cell is not None else None,
                positions      = np.array(positions,dtype=float),
                position_units = 'a0',
                charges        = np.array(charges,dtype=float),
                magnetizations = np.array(magnetizations,dtype=float),
                forces         = np.array(forces,dtype=float),
                force_units    = 'Ha/a0',
                movable        = np.array(movable,dtype=int),
                )
            records.append(record)
            if cell is not None:
                structure = generate_structure(
                    units = 'B',
                    axes  = cell,
                    elem  = record.atoms,
                    pos   = record.positions,
                    )
                if initial_structure is not None:
                    structure.add_kpoints(
                        initial_structure.kpoints,
                        initial_structure.kweights,
                        recenter=False,
                        )
                structures[len(records)-1] = structure
        return records,structures
    #end def read_ion_records


#end class RmgOutData



class RmgAnalyzer(SimulationAnalyzer):
    """Analyze an RMG simulation or log output file.

    Parameters
    ----------
    input : Simulation, RmgInput, str, os.PathLike, or None, optional
        RMG simulation, parsed input, input-file path, or directory in which
        an input can be discovered.
    outfile : str, os.PathLike, or None, optional
        Path to RMG log output. Relative paths are resolved below ``path``.
    analyze : bool, default=False
        If ``True``, parse the RMG output during initialization.
    path : str, os.PathLike, or None, optional
        Base directory for relative paths and log-output discovery.
    strict : bool, default=True
        Require the configured log output to be a regular file when analysis
        begins. Top-level run types discovered from the referenced input and
        output log must also agree. If ``False``, a missing or non-file path
        completes analysis with empty results and run-type disagreement is
        retained as a tuple.
    required : str, iterable of str, or None, optional
        Query quantities whose absence should raise ``RuntimeError`` instead
        of returning ``None``.

    Attributes
    ----------
    path : str or None
        Directory containing the RMG log output file.
    abspath : str or None
        Absolute path to the output directory.
    outfile_name : str or None
        Name of the RMG log output file.
    info : obj
        General analyzer metadata.
    input : RmgInput or None
        RMG input reconstructed from the referenced control file when it is
        available.
    run_mode : str, tuple, or None
        Short RMG calculation mode determined during analysis: ``"scf"``,
        ``"nscf"``, ``"band"``, ``"exx"``, ``"relax"``, ``"md_VE"``,
        ``"md_TE"``, ``"tddft"``, ``"stm"``, or ``"neb"``. Disagreement
        between a referenced input and output log is represented by
        ``(input_mode, output_mode)``.
    results : RmgOutData, obj, or None
        Parsed setup and mode-specific RMG output data, an empty result object
        after permissive missing-file analysis, or ``None`` before analysis.
    required : set of str
        Validated query quantities subject to required-data behavior.
    analysis_state : {'not_analyzed', 'analyzing', 'analyzed'}
        Current analysis lifecycle state.
    source_status : obj
        Diagnostic referenced-input and output-log states.

    Methods
    -------
    initial_structure(units='A') : Structure or None
        Input atomic structure in Angstrom (``'A'``) or bohr (``'B'``).
    energy(units='Ha') : float or None
        Final eigenvalue-sum energy in ``'eV'``, ``'Ha'``, or ``'Ry'``.
        Available for electronic, ionic, molecular-dynamics, TDDFT, and NEB
        calculations, but not band, EXX, or STM calculations.
    kpoints(units='B') : numpy.ndarray or None
        Cartesian k-points in inverse Angstrom or inverse bohr with shape
        ``(nkpoints, 3)``. The unit argument is ``'A'`` or ``'B'``. Electronic
        output data are preferred over setup data when both are available.
    kweights() : numpy.ndarray or None
        Dimensionless k-point weights with shape ``(nkpoints,)``.
    eigenvalues(units='eV') : numpy.ndarray or None
        Kohn--Sham eigenvalues in ``'eV'``, ``'Ha'``, or ``'Ry'``. The
        leading dimension has length ``nkpoints``; remaining dimensions
        represent spin, when present, and bands. Band calculations are read
        from their spin-resolved companion files.
    occupations() : numpy.ndarray or None
        Dimensionless Kohn--Sham occupations. The leading dimension has
        length ``nkpoints``; remaining dimensions represent spin, when
        present, and bands.
    Ef(units='eV') : float or None
        Final Fermi energy in ``'eV'``, ``'Ha'``, or ``'Ry'``.
    Evbm(units='eV') : float or None
        Final reported valence-band maximum in selected energy units.
    Ecbm(units='eV') : float or None
        Final reported conduction-band minimum in selected energy units.
    band_gap(units='eV') : float or None
        Final reported electronic band gap in selected energy units.
    fractional_occs(tol=1e-3) : bool or None
        Whether any occupation is farther than ``tol`` from both empty and
        full occupation.
    relaxed_structure(units='A') : Structure or None
        Final structure from the ionic history of a relaxation or local NEB
        image, in Angstrom (``'A'``) or bohr (``'B'``).
    forces(units='eV/A') : numpy.ndarray or None
        Final ionic forces with shape ``(natoms, 3)``. Available units are
        ``'eV/A'``, ``'Ry/B'``, and ``'Ha/B'``.
    stress(units='GPa') : numpy.ndarray or None
        Final stress tensor with shape ``(3, 3)``. Available units are
        ``'Pa'``, ``'bar'``, ``'kbar'``, ``'Mbar'``, ``'GPa'``, ``'atm'``,
        ``'eV/A^3'``, ``'Ha/Bohr^3'``, and ``'Ry/Bohr^3'``.
    pressure(units='GPa') : float or None
        Final hydrostatic pressure in the units accepted by ``stress``.
    require(*quantities)
        Add query quantities to the required-data policy without parsing.
    available(*quantities) : bool
        Report whether every named quantity is currently queryable.

    Notes
    -----
    Initial structures and setup k-points are queryable for every supported
    mode. Eigenvalues additionally support band mode. Energy, occupations,
    band-edge quantities, forces, stress, and pressure apply to SCF, NSCF,
    relaxation, molecular-dynamics, TDDFT, and NEB modes. Relaxed structures
    apply to relaxation and NEB modes. Parsed data are returned even when
    unusual for the identified mode. Otherwise, a query returns ``None`` when
    applicable data were not parsed unless the quantity is required. Calling
    a query before analysis or for a definitively unsupported mode raises
    ``RuntimeError``. Supplying unsupported units raises ``ValueError``.

    Raises
    ------
    TypeError
        If an input or path argument has an unsupported type.
    FileNotFoundError
        During strict analysis, if the configured output path does not exist.
    IsADirectoryError
        During strict analysis, if the configured output path is not a file.
    ValueError
        If a query receives unsupported units or a quantity name is invalid.
    """

    all_modes = frozenset({
        'scf','nscf','band','exx','relax','md_VE','md_TE','tddft','stm','neb',
        })
    electronic_modes = frozenset({
        'scf','nscf','relax','md_VE','md_TE','tddft','neb',
        })
    eigenvalue_modes = electronic_modes|{'band'}
    relaxation_modes = frozenset({'relax','neb'})
    quantity_names   = frozenset({
        'initial_structure','energy','kpoints','kweights','eigenvalues',
        'occupations','Ef','Evbm','Ecbm','band_gap','fractional_occs',
        'relaxed_structure','forces','stress','pressure',
        })
    pressure_units   = MappingProxyType({
        'Pa'        : 1e8,
        'bar'       : 1e3,
        'kbar'      : 1.0,
        'Mbar'      : 1e-3,
        'GPa'       : 1e-1,
        'atm'       : 1e8/UnitConverter.atm,
        'eV/A^3'    : 1e8*UnitConverter.A**3/UnitConverter.eV,
        'Ha/Bohr^3' : 1e8*UnitConverter.B**3/UnitConverter.Ha,
        'Ry/Bohr^3' : 1e8*UnitConverter.B**3/UnitConverter.Ry,
        })


    def _require_analyzed(self, quantity: str) -> None:
        """Require completed analysis unless a private query is in progress."""
        if self._query_depth>0:
            return
        if self.analysis_state!='analyzed':
            msg = f'RMG quantity "{quantity}" is unavailable because output has not been analyzed'
            raise RuntimeError(msg)
    #end def _require_analyzed


    def _unavailable(self, quantity: str, modes: frozenset[str]) -> None:
        """Apply unsupported and required-quantity policy to absent data."""
        if self._query_depth>0:
            return
        if isinstance(self.run_mode,str) and self.run_mode not in modes:
            msg = f'RMG quantity "{quantity}" is not supported for run mode "{self.run_mode}"'
            raise RuntimeError(msg)
        if quantity in self.required:
            msg = f'required RMG quantity "{quantity}" is not available'
            raise RuntimeError(msg)
    #end def _unavailable

    def _query_value(
        self,
        quantity : str,
        *args    : int | str,
        ) -> QueryRet:
        """Return a query value without applying public missing-data policy."""
        self._query_depth += 1
        try:
            return getattr(self,quantity)(*args)
        finally:
            self._query_depth -= 1
    #end def _query_value


    def _validate_quantities(
        self,
        quantities : QuantitiesArg,
        ) -> QuantitiesArg | None:
        """Validate quantity names atomically and return them as a tuple."""
        names = tuple(quantities)
        unknown = [
            name for name in names
            if not isinstance(name,str) or name not in self.quantity_names
            ]
        if len(unknown)>0:
            names_text = ', '.join(repr(name) for name in unknown)
            msg = f'unknown RMG quantity name(s): {names_text}'
            raise ValueError(msg)
        return names
    #end def _validate_quantities


    def require(self, *quantities: str) -> None:
        """Add query quantities to the required-data policy.

        Parameters
        ----------
        *quantities : str
            Case-sensitive names from :attr:`quantity_names`.

        Returns
        -------
        None

        Notes
        -----
        This method only updates :attr:`required`. It does not parse files,
        reanalyze existing results, or check current availability.
        """
        names = self._validate_quantities(quantities)
        self.required.update(names)
    #end def require


    def available(self, *quantities: str | None) -> bool | None:
        """Return whether all named query quantities are available.

        Parameters
        ----------
        *quantities : str
            Case-sensitive names from :attr:`quantity_names`.

        Returns
        -------
        bool
            ``True`` only when every named query returns a value other than
            ``None``. With no names, returns ``True``.

        Raises
        ------
        RuntimeError
            If analysis has not completed.
        ValueError
            If any quantity name is invalid.

        Notes
        -----
        Required-data and run-mode-applicability errors are suppressed for
        this check. The method never parses or reanalyzes data.
        """
        names = self._validate_quantities(quantities)
        if self.analysis_state!='analyzed':
            raise RuntimeError('RMG output has not been analyzed')
        return all(self._query_value(name) is not None for name in names)
    #end def available

    def initial_structure(self, units: str = 'A') -> Structure | None:
        """Return the initial structure.

        Parameters
        ----------
        units : {'A', 'B'}, default='A'
            Requested length unit: Angstrom or bohr.

        Returns
        -------
        Structure or None
            Structure with axes ``(3, 3)`` and positions ``(natoms, 3)``, or ``None``.
        """
        if units not in {'A','B'}:
            msg = 'initial_structure units must be one of: A, B'
            raise ValueError(msg)
        self._require_analyzed('initial_structure')
        if self.results.setup_info.structure is None:
            return self._unavailable('initial_structure',self.all_modes)
        structure = deepcopy(self.results.setup_info.structure)
        structure.change_units(units)
        return structure
    #end def initial_structure


    def energy(self, units: str = 'Ha') -> float | None:
        """Return the final total energy.

        Parameters
        ----------
        units : {'eV', 'Ha', 'Ry'}, default='Ha'
            Requested energy unit.

        Returns
        -------
        float or None
            Final total energy, or ``None``.
        """
        if units not in {'eV','Ha','Ry'}:
            msg = 'energy units must be one of: eV, Ha, Ry'
            raise ValueError(msg)
        self._require_analyzed('energy')
        energies = self.results.energies
        if energies is None:
            return self._unavailable('energy',self.electronic_modes)
        value        = energies.final
        source_units = energies.final_units
        if value is None or source_units is None:
            return self._unavailable('energy',self.electronic_modes)
        try:
            return float(convert(value,source_units,units))
        except (KeyError,TypeError,ValueError):
            return self._unavailable('energy',self.electronic_modes)
    #end def energy


    def kpoints(self, units: str = 'B') -> np.ndarray | None:
        """Return Cartesian k-points.

        Parameters
        ----------
        units : {'A', 'B'}, default='B'
            Reciprocal length unit, inverse Angstrom or inverse bohr.

        Returns
        -------
        numpy.ndarray or None
            Float array of shape ``(nkpoints, 3)``, or ``None``.
        """
        if units not in {'A','B'}:
            msg = 'kpoints units must be one of: A, B'
            raise ValueError(msg)
        self._require_analyzed('kpoints')
        electronic = self.results.electronic
        if electronic is not None and electronic.kpoints is not None:
            kpoints = electronic.kpoints
        else:
            kpoint_data = self.results.setup_info.k_points
            if kpoint_data is None or kpoint_data.cartesian is None:
                return self._unavailable('kpoints',self.all_modes)
            kpoints = kpoint_data.cartesian
        return kpoints*convert(1.0,units,'B')
    #end def kpoints


    def kweights(self) -> np.ndarray | None:
        """Return k-point integration weights.

        Returns
        -------
        numpy.ndarray or None
            One-dimensional float array with shape ``(nkpoints,)``, or ``None``.
        """
        self._require_analyzed('kweights')
        kpoint_data = self.results.setup_info.k_points
        if kpoint_data is None or kpoint_data.weights is None:
            return self._unavailable('kweights',self.all_modes)
        return kpoint_data.weights
    #end def kweights


    def eigenvalues(self, units: str = 'eV') -> np.ndarray | None:
        """Return Kohn--Sham eigenvalues.

        Parameters
        ----------
        units : {'eV', 'Ha', 'Ry'}, default='eV'
            Requested energy unit.

        Returns
        -------
        numpy.ndarray or None
            Float array shaped ``(nkpoints, nbands)`` or
            ``(nkpoints, 2, nbands)`` for collinear spin, or ``None``.
        """
        if units not in {'eV','Ha','Ry'}:
            msg = 'eigenvalues units must be one of: eV, Ha, Ry'
            raise ValueError(msg)
        self._require_analyzed('eigenvalues')
        bands = self.results.bands
        if bands is not None:
            spin_values = []
            for spin in sorted(bands.keys()):
                values = np.asarray(bands[spin].energies,dtype=float).T
                if values.ndim!=2:
                    return self._unavailable('eigenvalues',self.eigenvalue_modes)
                spin_values.append(values)
            if len(spin_values)==0:
                return self._unavailable('eigenvalues',self.eigenvalue_modes)
            shape = spin_values[0].shape
            if any(values.shape!=shape for values in spin_values):
                return self._unavailable('eigenvalues',self.eigenvalue_modes)
            if len(spin_values)==1:
                eigenvalues = spin_values[0]
            else:
                eigenvalues = np.stack(spin_values,axis=1)
            return convert(eigenvalues,'eV',units)
        electronic = self.results.electronic
        if electronic is None or electronic.eigenvalues is None:
            return self._unavailable('eigenvalues',self.eigenvalue_modes)
        return convert(electronic.eigenvalues,'eV',units)
    #end def eigenvalues


    def occupations(self) -> np.ndarray | None:
        """Return Kohn--Sham occupations.

        Returns
        -------
        numpy.ndarray or None
            Dimensionless float array with the shape returned by
            :meth:`eigenvalues`, or ``None``.
        """
        self._require_analyzed('occupations')
        electronic = self.results.electronic
        if electronic is None or electronic.occupations is None:
            return self._unavailable('occupations',self.electronic_modes)
        return electronic.occupations
    #end def occupations


    def Ef(self, units: str = 'eV') -> float | None:
        """Return the final Fermi energy.

        Parameters
        ----------
        units : {'eV', 'Ha', 'Ry'}, default='eV'
            Requested energy unit.

        Returns
        -------
        float or None
            Fermi energy, or ``None``.
        """
        if units not in {'eV','Ha','Ry'}:
            msg = 'Ef units must be one of: eV, Ha, Ry'
            raise ValueError(msg)
        self._require_analyzed('Ef')
        electronic = self.results.electronic
        if electronic is None or len(electronic.fermi_energies)==0:
            return self._unavailable('Ef',self.electronic_modes)
        return float(convert(electronic.fermi_energies[-1],'eV',units))
    #end def Ef


    def Evbm(self, units: str = 'eV') -> float | None:
        """Return the valence-band maximum.

        Parameters
        ----------
        units : {'eV', 'Ha', 'Ry'}, default='eV'
            Requested energy unit.

        Returns
        -------
        float or None
            Valence-band maximum, or ``None``.
        """
        if units not in {'eV','Ha','Ry'}:
            msg = 'Evbm units must be one of: eV, Ha, Ry'
            raise ValueError(msg)
        self._require_analyzed('Evbm')
        electronic = self.results.electronic
        if electronic is None or len(electronic.valence_band_maxima)==0:
            return self._unavailable('Evbm',self.electronic_modes)
        return float(convert(electronic.valence_band_maxima[-1],'eV',units))
    #end def Evbm


    def Ecbm(self, units: str = 'eV') -> float | None:
        """Return the conduction-band minimum.

        Parameters
        ----------
        units : {'eV', 'Ha', 'Ry'}, default='eV'
            Requested energy unit.

        Returns
        -------
        float or None
            Conduction-band minimum, or ``None``.
        """
        if units not in {'eV','Ha','Ry'}:
            msg = 'Ecbm units must be one of: eV, Ha, Ry'
            raise ValueError(msg)
        self._require_analyzed('Ecbm')
        electronic = self.results.electronic
        if electronic is None or len(electronic.conduction_band_minima)==0:
            return self._unavailable('Ecbm',self.electronic_modes)
        return float(convert(electronic.conduction_band_minima[-1],'eV',units))
    #end def Ecbm


    def band_gap(self, units: str = 'eV') -> float | None:
        """Return the final band gap.

        Parameters
        ----------
        units : {'eV', 'Ha', 'Ry'}, default='eV'
            Requested energy unit.

        Returns
        -------
        float or None
            Fundamental band gap, or ``None``.
        """
        if units not in {'eV','Ha','Ry'}:
            msg = 'band_gap units must be one of: eV, Ha, Ry'
            raise ValueError(msg)
        self._require_analyzed('band_gap')
        electronic = self.results.electronic
        if electronic is None or len(electronic.band_gaps)==0:
            return self._unavailable('band_gap',self.electronic_modes)
        return float(convert(electronic.band_gaps[-1],'eV',units))
    #end def band_gap


    def fractional_occs(self, tol: float = 1e-3) -> bool | None:
        """Determine whether any occupation is fractional.

        Parameters
        ----------
        tol : float, default=1e-3
            Absolute tolerance for identifying empty and full occupations.

        Returns
        -------
        bool or None
            ``True`` for a fractional occupation, or ``None`` if unavailable.
        """
        self._require_analyzed('fractional_occs')
        occupations = self._query_value('occupations')
        if occupations is None:
            return self._unavailable('fractional_occs',self.electronic_modes)
        full_occupation = 2.0 if occupations.ndim==2 else 1.0
        empty = np.isclose(
            occupations,
            0.0,
            rtol = 0.0,
            atol = tol,
            )
        full = np.isclose(
            occupations,
            full_occupation,
            rtol = 0.0,
            atol = tol,
            )
        return bool(np.any(~(empty|full)))
    #end def fractional_occs

    def relaxed_structure(self, units: str = 'A') -> Structure | None:
        """Return the final ionic structure.

        Parameters
        ----------
        units : {'A', 'B'}, default='A'
            Requested length unit: Angstrom or bohr.

        Returns
        -------
        Structure or None
            Final structure with axes ``(3, 3)`` and positions
            ``(natoms, 3)``, or ``None``.
        """
        if units not in {'A','B'}:
            msg = 'relaxed_structure units must be one of: A, B'
            raise ValueError(msg)
        self._require_analyzed('relaxed_structure')
        ions = self.results.ions
        if ions is None:
            return self._unavailable('relaxed_structure',self.relaxation_modes)
        structures = ions.structure_history
        if structures is None or len(structures)==0:
            return self._unavailable('relaxed_structure',self.relaxation_modes)
        structure = deepcopy(structures[max(structures.keys())])
        structure.change_units(units)
        return structure
    #end def relaxed_structure


    def forces(self, units: str = 'eV/A') -> np.ndarray | None:
        """Return final ionic forces.

        Parameters
        ----------
        units : {'eV/A', 'Ry/B', 'Ha/B'}, default='eV/A'
            Requested energy-per-length unit.

        Returns
        -------
        numpy.ndarray or None
            Float array of shape ``(natoms, 3)``, or ``None``.
        """
        if units not in {'eV/A','Ry/B','Ha/B'}:
            msg = 'forces units must be one of: eV/A, Ry/B, Ha/B'
            raise ValueError(msg)
        self._require_analyzed('forces')
        ions = self.results.ions
        if ions is None:
            return self._unavailable('forces',self.electronic_modes)
        forces = ions.forces
        if forces is None:
            return self._unavailable('forces',self.electronic_modes)
        energy_units,length_units = units.split('/')
        factor = (
            convert(1.0,'Ha',energy_units)/convert(1.0,'B',length_units))
        forces = np.asarray(forces,dtype=float)
        if forces.ndim!=3 or forces.shape[-1]!=3:
            return self._unavailable('forces',self.electronic_modes)
        return forces[-1]*factor
    #end def forces


    def stress(self, units: str = 'GPa') -> np.ndarray | None:
        """Return the final stress tensor.

        Parameters
        ----------
        units : {'Pa', 'bar', 'kbar', 'Mbar', 'GPa', 'atm', 'eV/A^3', 'Ha/Bohr^3', 'Ry/Bohr^3'}, default='GPa'
            Requested pressure or energy-density unit.

        Returns
        -------
        numpy.ndarray or None
            Float array of shape ``(3, 3)``, or ``None``.
        """
        if units not in self.pressure_units:
            supported = ', '.join(sorted(self.pressure_units))
            msg       = f'stress units must be one of: {supported}'
            raise ValueError(msg)
        self._require_analyzed('stress')
        stress = self.results.stress
        if stress is None or stress.tensors is None:
            return self._unavailable('stress',self.electronic_modes)
        tensors = np.asarray(stress.tensors,dtype=float)
        if tensors.ndim!=3 or tensors.shape[1:]!=(3,3):
            return self._unavailable('stress',self.electronic_modes)
        return tensors[-1]*self.pressure_units[units]
    #end def stress


    def pressure(self, units: str = 'GPa') -> float | None:
        """Return final hydrostatic pressure.

        Parameters
        ----------
        units : {'Pa', 'bar', 'kbar', 'Mbar', 'GPa', 'atm', 'eV/A^3', 'Ha/Bohr^3', 'Ry/Bohr^3'}, default='GPa'
            Requested pressure or energy-density unit.

        Returns
        -------
        float or None
            Final hydrostatic pressure, or ``None``.
        """
        if units not in self.pressure_units:
            supported = ', '.join(sorted(self.pressure_units))
            msg       = f'pressure units must be one of: {supported}'
            raise ValueError(msg)
        self._require_analyzed('pressure')
        stress = self.results.stress
        if stress is None or stress.pressure is None:
            return self._unavailable('pressure',self.electronic_modes)
        return float(stress.pressure*self.pressure_units[units])
    #end def pressure


    def _empty_results(self) -> obj:
        """Return an empty result container for permissive file handling."""
        return obj(
            setup_info = obj(
                run_mode  = None,
                structure = None,
                cell      = None,
                k_points  = None,
                files     = None,
                ),
            convergence    = None,
            timing         = None,
            energies       = None,
            scf            = None,
            ions           = None,
            stress         = None,
            electronic     = None,
            bands          = None,
            md             = None,
            md_stats       = None,
            tddft          = None,
            neb            = None,
            produced_files = None,
            )
    #end def _empty_results


    def _input_file(self) -> tuple:
        """Resolve an explicitly requested RMG input file."""
        if isinstance(self.input,RmgInput):
            return None,'parsed'
        if self.infile_name is not None:
            filepath = os.path.join(self.path,self.infile_name)
            status = 'found' if os.path.isfile(filepath) else 'missing'
            return filepath,status
        if not self.input_requested:
            return None,'omitted'
        if self.path is None:
            return None,'missing'
        candidates = []
        for pattern in ('input','*.in'):
            candidates.extend(glob(os.path.join(self.path,pattern)))
        candidates = sorted(set(candidates))
        if len(candidates)==1:
            return candidates[0],'found'
        if len(candidates)>1:
            return candidates,'ambiguous'
        return None,'missing'
    #end def _input_file


    def _output_file(
        self,
        ) -> OutputFileRet:
        """Resolve the RMG log-output file."""
        if self.path is None:
            return None,'missing'
        if self.outfile_name is not None:
            filepath = os.path.join(self.path,self.outfile_name)
            if os.path.isfile(filepath):
                status = 'found'
            elif os.path.exists(filepath):
                status = 'not_file'
            else:
                status = 'missing'
            return filepath,status
        candidates = sorted(glob(os.path.join(self.path,'*.log')))
        if len(candidates)==1:
            return candidates[0],'found'
        if len(candidates)>1:
            return candidates,'ambiguous'
        return None,'missing'
    #end def _output_file


    def __init__(
        self,
        input    : str | RmgInput | None = None,
        outfile  : str | Path | None     = None,
        *,
        analyze  : bool                  = False,
        path     : str | Path | None     = None,
        strict   : bool | int            = True,
        required : int | str | None      = None,
        ) -> None:
        """Initialize an RMG output analyzer.

        Parameters
        ----------
        input : Simulation, RmgInput, str, or os.PathLike, optional
            RMG simulation, parsed input, input-file path, or directory in
            which an input file can be discovered.
        outfile : str or os.PathLike, optional
            Log-output path.  Relative paths are resolved below ``path``.
        analyze : bool, default=False
            Perform analysis during construction.
        path : str or os.PathLike, optional
            Base directory for relative paths and log-file discovery.
        strict : bool, default=True
            Require supplied files, reject ambiguous discovery, require a log
            output, and require parsed top-level run types to agree.
        required : str or iterable of str, optional
            Quantity names whose query functions must raise when unavailable.
        """
        if isinstance(input,os.PathLike):
            input = path_string(input)
        if isinstance(outfile,os.PathLike):
            outfile = path_string(outfile)
        if isinstance(path,os.PathLike):
            path = path_string(path)

        if not isinstance(strict,bool):
            raise TypeError('strict must be a bool')
        if input is not None and not isinstance(
            input,(Simulation,RmgInput,str,os.PathLike)
            ):
            raise TypeError('input must be a Simulation, RmgInput, path, or None')
        for name,value in (('outfile',outfile),('path',path)):
            if value is not None and not isinstance(value,(str,os.PathLike)):
                raise TypeError(f'{name} must be a path or None')
        if required is None:
            required = ()
        elif isinstance(required,str):
            required = (required,)
        else:
            try:
                required = tuple(required)
            except TypeError as error:
                raise TypeError('required must be a quantity name or iterable') from error

        self.path         = None
        self.abspath      = None
        self.infile_name  = None
        self.outfile_name = None
        self.info         = obj()
        self.input        = None
        self.run_mode     = None
        self.results      = None
        self.strict       = strict
        self.input_requested   = input is not None
        self.outfile_requested = outfile is not None
        self.required     = set()
        self.analysis_state = 'not_analyzed'
        self.source_status  = obj(input='not_analyzed',out='not_analyzed')
        self._query_depth   = 0
        self.require(*required)

        if isinstance(input,Simulation):
            sim = input
            path = sim.locdir if path is None else path
            if outfile is None:
                outfile = sim.outfile
            input = sim.input
            self.input_requested   = True
            self.outfile_requested = True
        if input is not None and isinstance(input,(str,os.PathLike)):
            input_path = os.fspath(input)
            if path is not None and not os.path.isabs(input_path):
                input_path = os.path.join(os.fspath(path),input_path)
            input_path = os.path.abspath(input_path)
            if os.path.isdir(input_path):
                path  = input_path
                input = None
            else:
                if path is None:
                    path = os.path.dirname(input_path)
                input = input_path
        if path is None and outfile is not None:
            outfile_path = os.path.abspath(os.fspath(outfile))
            path         = os.path.dirname(outfile_path)
            outfile      = outfile_path
        if path is not None:
            self.path    = os.path.abspath(os.fspath(path))
            self.abspath = self.path
        if isinstance(input,RmgInput):
            self.input = input
        elif input is not None:
            base_path = self.path if self.path is not None else os.curdir
            self.infile_name = os.path.relpath(os.fspath(input),base_path)
        if outfile is not None:
            outfile_path = os.fspath(outfile)
            if not os.path.isabs(outfile_path):
                base_path = self.path if self.path is not None else os.curdir
                outfile_path = os.path.join(base_path,outfile_path)
            base_path = self.path if self.path is not None else os.curdir
            self.outfile_name = os.path.relpath(outfile_path,base_path)

        if analyze:
            self.analyze()
    #end def __init__


    def analyze(self) -> None:
        """Parse the configured RMG output into an ``RmgOutData`` instance."""
        self.results        = None
        self.run_mode       = None
        input_data          = self.input
        self.analysis_state = 'analyzing'
        self.source_status  = obj(
            input = 'parsed' if isinstance(input_data,RmgInput) else 'omitted',
            out   = 'missing',
            )
        try:
            errors = []
            input_file,input_status = self._input_file()
            self.source_status.input = input_status
            if input_status=='found':
                input_data = RmgInput(input_file)
                self.input = input_data
                self.source_status.input = 'parsed'
            elif self.strict and self.input_requested:
                if input_status=='ambiguous':
                    paths = '\n'.join(input_file)
                    errors.append(f'multiple RMG input files were found\n{paths}')
                elif not isinstance(input_data,RmgInput):
                    errors.append('RMG input file is not available')

            filepath,output_status = self._output_file()
            self.source_status.out = output_status
            if self.strict and output_status=='ambiguous':
                paths = '\n'.join(filepath)
                errors.append(f'multiple RMG output files were found\n{paths}')
            elif self.strict and output_status=='not_file':
                errors.append(
                    'Path provided for RMG log output is not a file.\n'
                    f'Path provided: {filepath}'
                    )
            elif self.strict and output_status=='missing':
                errors.append('RMG log output file does not exist')
            if len(errors)>0:
                message = '\n\n'.join(errors)
                if any('multiple ' in error for error in errors):
                    error_type = RuntimeError
                elif output_status=='not_file':
                    error_type = IsADirectoryError
                else:
                    error_type = FileNotFoundError
                raise error_type(message)

            if output_status!='found':
                if self.strict:
                    raise FileNotFoundError('RMG log output file does not exist')
                self.results = self._empty_results()
                self.analysis_state = 'analyzed'
                return

            results = RmgOutData(filepath,input=input_data)
            self.results  = results
            self.run_mode = results.run_mode
            self.input    = results.input
            self.source_status.out = 'parsed'
            files = results.setup_info.files
            if self.input is not None:
                self.source_status.input = 'parsed'
            elif files is not None and files.control_input_file is not None:
                self.source_status.input = 'missing'
            if self.strict and isinstance(self.run_mode,tuple):
                input_mode,output_mode = self.run_mode
                msg = (
                    'RMG top-level run types disagree.\n'
                    f'input: {input_mode}\n'
                    f'output: {output_mode}'
                    )
                raise RuntimeError(msg)
            self.analysis_state = 'analyzed'
        except Exception:
            self.analysis_state = 'not_analyzed'
            raise
    #end def analyze

#end class RmgAnalyzer
