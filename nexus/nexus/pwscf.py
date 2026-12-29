##################################################################
##  (c) Copyright 2015-  by Jaron T. Krogel                     ##
##################################################################


#====================================================================#
#  pwscf.py                                                          #
#    Nexus interface to the PWSCF simulation code.                   #
#                                                                    #
#  Content summary:                                                  #
#    Pwscf                                                           #
#      Simulation class for PWSCF.                                   #
#                                                                    #
#    generate_pwscf                                                  #
#      User-facing function to create Pwscf simulation objects.      #
#                                                                    #
#====================================================================#


from __future__ import annotations

import os
import shutil
from copy import deepcopy
from pathlib import Path

import numpy as np

from .developer import NexusError, obj
from .error_keys import find_error_keys
from .execute import execute
from .nexus_base import nexus_config
from .physical_system import PhysicalSystem
from .pseudoset import PseudoSet
from .pwscf_analyzer import PwscfAnalyzer
from .pwscf_input import PwscfInput, generate_pwscf_input
from .simulation import DynamicProcess, Simulation
from .structure import Structure

unique_vdw_functionals = (
    'optb86b-vdw',
    'vdw-df3', # optB88+vdW
    'vdw-df',
    'vdw-df2',
    'rev-vdw-df2',
    'vdw-df-c09',
    'vdw-df2-c09',
    'rvv10',
    )
repeat_vdw_functionals = (
    'vdw-df4', # 'optB86b-vdW'
    )
unique_functionals = (
    'revpbe',
    'pw86pbe',
    'b86bpbe',
    'pbe0',
    'hse',
    'gaup',
    'pbesol',
    'pbeq2d',
    'optbk88',
    'optb86b',
    'pbe',
    'wc',
    'b3lyp',
    'pbc',
    'bp',
    'pw91',
    'hcth',
    'olyp',
    'tpss',
    'oep',
    'hf',
    'blyp',
    'lda',
    'sogga',
    'm06l',
    'ev93',
    *unique_vdw_functionals
    )
repeat_functionals = (
    'q2d', # pbeq2d
    'pz', # lda
    *repeat_vdw_functionals
    )

vdw_functionals     = frozenset(unique_vdw_functionals+repeat_vdw_functionals)
allowed_functionals = frozenset(unique_functionals+repeat_functionals)



class Pwscf(Simulation):
    input_type = PwscfInput
    analyzer_type = PwscfAnalyzer
    generic_identifier = 'pwscf'
    application = 'pw.x'
    application_properties = frozenset({'serial','mpi'})
    application_results    = frozenset({'charge_density','orbitals','structure','restart'})

    supports_restarts = True # supports restartable, but not force restart yet

    # dynamic workflow support
    allowed_requirements = ('none','structure','charge_density','orbitals')

    #def propagate_identifier(self):
    #    self.input.control.prefix = self.identifier
    ##end def propagate_identifier

    def __init__(self, **sim_args: object) -> None:
        group_atoms   = sim_args.pop('group_atoms',False)
        sync_from_scf = sim_args.pop('sync_from_scf',True)
        Simulation.__init__(self,**sim_args)
        self.sync_from_scf = False
        calc = None
        cont = self.input.control
        if 'calculation' in cont:
            calc = cont.calculation
        if calc=='nscf':
            self.sync_from_scf = sync_from_scf
        #end if
        if group_atoms and isinstance(self.system,PhysicalSystem):
            self.warn('requested grouping by atomic species, but pwscf does not group atoms anymore!')
            #self.system.structure.group_atoms()
        #end if
    #end def __init__


    def write_prep(self) -> None:
        #make sure the output directory exists
        outdir = os.path.join(self.locdir,self.input.control.outdir)
        if not os.path.exists(outdir):
            os.makedirs(outdir)
        #end if
        if 'input_dft' in self.input.system:
            functional = self.input.system.input_dft.lower()
            if '+' not in functional and functional not in allowed_functionals:
                self.warn(f'functional "{functional}" is unknown to pwscf')
            #end if
    #end def write_prep


    def check_result(self, result_name: str, sim: Simulation) -> bool:
        input = self.input
        control = input.control
        if result_name=='charge_density' or result_name=='restart':
            calculating_result = True
        elif result_name=='orbitals':
            calculating_result = 'calculation' not in control or 'scf' in control.calculation.lower()
        elif result_name=='structure':
            calculating_result = 'calculation' in control and 'relax' in control.calculation.lower()
        else:
            calculating_result = False
        #end if
        return calculating_result
    #end def check_result


    def get_result(self, result_name: str, sim: Simulation) -> obj:
        result = obj()
        input = self.input
        control = input.control
        prefix = 'pwscf'
        outdir = './'
        if 'prefix' in control:
            prefix = control.prefix
        #end if
        if 'outdir' in control:
            outdir = control.outdir
        #end if
        if outdir.startswith('./'):
            outdir = outdir[2:]
        #end if
        if result_name=='charge_density' or result_name=='restart':
            result.locdir   = self.locdir
            result.outdir   = os.path.join(self.locdir,outdir)
            result_save_outdir = os.path.join(self.locdir,outdir,prefix+'.save')
            if os.path.exists(os.path.join(result_save_outdir,'charge-density.hdf5')):
                result.location = os.path.join(result_save_outdir,'charge-density.hdf5')
                chg_dens_format = 'hdf5'
            else:
                result.location = os.path.join(result_save_outdir,'charge-density.dat')
                chg_dens_format = 'dat'

            if chg_dens_format == 'dat':
                result.spin_location = os.path.join(result_save_outdir,'spin-polarization.dat')
            elif chg_dens_format == 'hdf5':
                result.spin_location = None
        elif result_name=='orbitals':
            result.location = os.path.join(self.locdir,outdir,prefix+'.wfc1')
        elif result_name=='structure':
            pa = self.load_analyzer_image()
            structs = pa.results_out.relax_structures
            struct  = structs[len(structs)-1]
            pos   = struct.positions
            atoms = struct.atoms
            if 'celldm(1)' in self.input.system:
                scale = self.input.system['celldm(1)']
            else:
                scale = 1.0
            #end if
            pos   = scale*np.array(pos)

            structure = deepcopy(self.system.structure)
            structure.change_units('B')
            structure.pos = pos
            structure.set_elem(atoms)
            if 'axes' in struct:
                structure.axes = struct.axes.copy()
            #end if
            result.structure = structure
        else:
            msg = 'ability to get result '+result_name+' has not been implemented'
            raise NotImplementedError(msg)
        #end if
        return result
    #end def get_result


    def incorporate_result(
        self,
        result_name : str,
        result      : obj,
        sim         : Simulation,
        ) -> None:
        if result_name=='charge_density':
            c = self.input.control
            res_path = os.path.abspath(result.locdir)
            loc_path = os.path.abspath(self.locdir)
            if res_path==loc_path:
                pass # don't need to do anything if in same directory
            elif self.sync_from_scf: # rsync output into nscf dir
                outdir = os.path.join(self.locdir,c.outdir)
                command = f'rsync -av {result.outdir}/* {outdir}/'
                if not os.path.exists(outdir):
                    os.makedirs(outdir)
                #end if
                sync_record = os.path.join(outdir,'nexus_sync_record')
                if not os.path.exists(sync_record):
                    print(f'    Running rsync for the {outdir} directory. This might take a while.')
                    execute(command)
                    print(f'    Completed rsync for the {outdir} directory.')
                    with open(sync_record,'w') as f:
                        f.write('\n')
                #end if
            else: # attempt to use symbolic links instead
                link_loc = os.path.join(self.locdir,c.outdir,c.prefix+'.save')
                cd_loc = result.location
                cd_rel = os.path.relpath(cd_loc,link_loc)
                sp_loc = result.spin_location

                cwd = os.getcwd()
                if not os.path.exists(link_loc):
                    os.makedirs(link_loc)
                #end if

                os.chdir(link_loc)
                if cd_rel.endswith('charge-density.hdf5'):
                    os.system('ln -s '+cd_rel+' charge-density.hdf5')
                elif cd_rel.endswith('charge-density.dat'):
                    sp_rel = os.path.relpath(sp_loc,link_loc)
                    os.system('ln -s '+cd_rel+' charge-density.dat')
                    os.system('ln -s '+sp_rel+' spin-polarization.dat')
                else:
                    raise FileNotFoundError(f'charge-density.dat or charge-density.hdf5 not found in {result_save_outdir}')
                os.chdir(cwd)

            #end if
        elif result_name=='structure':
            relstruct = deepcopy(result.structure)
            relstruct.change_units('B')
            self.system.structure = relstruct
            self.system.remove_folded()

            input = self.input
            preserve_kp = 'k_points' in input and 'specifier' in input.k_points and (input.k_points.specifier=='automatic' or input.k_points.specifier=='gamma')
            if preserve_kp:
                kp = deepcopy(input.k_points)
            #end if
            input.incorporate_system(self.system)
            if preserve_kp:
                input.k_points = kp
            #end if
        elif result_name=='restart':
            c = self.input.control
            if('startingwfc' in self.input.electrons and self.input.electrons.startingwfc != 'file'):
                msg = (
                    "Exiting. User has specified startingwfc='"+self.input.electrons.startingwfc+"'.\n"
                    "This value will be overwritten when incorporating result 'restart'.\n"
                    "Please fix conflict."
                    )
                raise ValueError(msg)
            #end if
            if('startingpot' in self.input.electrons and self.input.electrons.startingpot != 'file'):
                msg = (
                    "Exiting. User has specified startingpot='"+self.input.electrons.startingpot+"'.\n"
                    "This value will be overwritten when incorporating result 'restart'.\n"
                    "Please fix conflict."
                    )
                raise ValueError(msg)
            #end if
            c.restart_mode='restart'
            res_path = os.path.abspath(result.locdir)
            loc_path = os.path.abspath(self.locdir)
            if res_path==loc_path:
                pass # don't need to do anything if in same directory
            else: # rsync output into new scf dir
                outdir = os.path.join(self.locdir,c.outdir)
                command = f'rsync -av {result.outdir}/* {outdir}/'
                if not os.path.exists(outdir):
                    os.makedirs(outdir)
                #end if
                sync_record = os.path.join(outdir,'nexus_sync_record')
                if not os.path.exists(sync_record):
                    print(f'    Running rsync for the {outdir} directory. This might take a while.')
                    execute(command)
                    print(f'    Completed rsync for the {outdir} directory.')
                    with open(sync_record,'w') as f:
                        f.write('\n')

                #end if
            #end if
        elif result_name == 'hubbard_parameters':
            self.input.incorporate_hubbard(result)
        else:
            msg = 'ability to incorporate result '+result_name+' has not been implemented'
            raise NotImplementedError(msg)
        #end if
    #end def incorporate_result


    def check_sim_status(self) -> None:
        output_text = self.outfile_text()
        errfile = os.path.join(self.locdir, self.errfile)
        out_err_found, out_err_lines = find_error_keys(
            output_text,
            mpi=True,
            pwscf=True,
            return_lines=True,
            )

        err_err_found, err_err_lines = find_error_keys(
            errfile,
            mpi=True,
            pwscf=True,
            return_lines=True,
            )

        if err_err_found:
            self.logger.error(f"Error detected in stderr ({errfile})")
            # This might happen at the end of a run even if it succeeds.
            # We can't actually know if it really indicates a failure.
            self.failed = any(
                "cleaning up processes" not in line.lower()
                for line in err_err_lines
                )

        restartable = False
        if out_err_found: # No sense checking if we didn't find anything
            self.logger.error(
                f"Error detected in stdout ({os.path.join(self.locdir, self.outfile)})"
            )
            output_errs = "".join(out_err_lines)
            not_converged    = 'convergence NOT achieved'  in output_errs
            error_in_routine = 'Error in routine' in output_errs
        else:
            not_converged = False
            error_in_routine = False

        # Not really an error since it's intended behavior
        time_exceeded    = 'Maximum CPU time exceeded' in output_text
        user_stop        = 'Program stopped by user request' in output_text
        restartable      = not_converged or time_exceeded or user_stop
        failed = (
            not_converged
            or time_exceeded
            or user_stop
            or error_in_routine
            or self.failed
            )
        self.failed = failed

        run_finished  = 'JOB DONE' in output_text
        restart = run_finished and self.restartable and restartable
        self.finished = run_finished
        if restart:
            self.logger.info("Run finished before converging and is restartable")
            self.save_attempt()
            self.input.control.restart_mode = 'restart'
            self.reset_indicators()
        elif not run_finished:
            self.logger.warning("Run finished before converging and is not restartable")
        #end if
    #end def check_sim_status


    def get_output_files(self) -> list:
        output_files = []
        return output_files
    #end def get_output_files


    def app_command(self) -> str:
        return self.app_name+' -input '+self.infile
    #end def app_command


    # dynamic workflow support

    def fill_produces(self) -> None:
        calc = 'scf'
        if 'calculation' in self.input.control:
            calc = self.input.control.calculation.lower()

        # charge density
        if calc=='scf':
            self.produces.add('charge_density')
            self.produces.add('energy')

        # orbitals
        if calc=='nscf':
            self.produces.add('orbitals')
        elif calc=='scf':
            k_points = self.input.k_points
            nkpoints = 1
            if 'grid' in k_points and k_points.grid==(1,1,1):
                nkpoints = 1
            elif 'kpoints' in self.input.k_points:
                nkpoints = len(self.input.k_points.kpoints)
            nosym = True
            if 'nosym' in self.input.system:
                nosym = self.input.system.nosym
            if nkpoints==1 or not nosym:
                self.produces.add('orbitals')

        # structure
        if 'relax' in calc:
            self.produces.add('structure')
            self.produces.add('energy')
    #end def fill_produces


    def fill_products(self) -> None:
        if not self.filled_products:
            self.filled_products = True
        else:
            msg = (
                'fill_products must be called only once.\n'
                'This is likely a developer error.'
                )
            raise NexusError(msg)
        if len(self.produces)==0:
            return
        analyzer = self.load_analyzer_image()
        input    = analyzer.input
        if 'energy' in self.produces:
            self.products.energy = analyzer.results_out.E
        if 'charge_density' in self.produces:
            outdir = input.control.outdir
            path   = os.path.join(self.locdir,outdir)
            self.products.charge_density = path
        if 'orbitals' in self.produces:
            outdir = input.control.outdir
            path   = os.path.join(self.locdir,outdir)
            self.products.orbitals = path
        if 'structure' in self.produces:
            pa = analyzer
            structs = pa.results_out.relax_structures
            struct  = deepcopy(structs[len(structs)-1])
            pos     = struct.positions
            atoms   = struct.atoms
            if 'celldm(1)' in self.input.system:
                scale = self.input.system['celldm(1)']
            else:
                scale = 1.0
            pos = scale*np.array(pos)
            structure = deepcopy(self.system.structure)
            structure.change_units('B')
            structure.set_pos(pos)
            structure.set_elem(atoms)
            if 'axes' in struct:
                structure._set_axes(struct.axes)
            self.products.structure = structure
    #end def fill_products


    def receive_charge_density(self, charge_density_path: str | Path) -> None:
        if not os.path.isdir(charge_density_path):
            msg = (
                'charge density path is not a directory.\n'
                f'Path provided: {charge_density_path}'
                )
            raise NotADirectoryError(msg)
        c = self.input.control
        res_path = os.path.realpath(charge_density_path)
        loc_path = os.path.realpath(self.locdir)
        if res_path==loc_path:
            return # don't need to do anything if in same directory
        outdir = os.path.join(self.locdir,c.outdir)
        # try shutil copytree, should be ok if never copying over
        #command = 'rsync -av {0}/* {1}/'.format(res_path,outdir)
        if not os.path.exists(outdir):
            os.makedirs(outdir)
        sync_record = os.path.join(outdir,'nexus_sync_record')
        if not os.path.exists(sync_record):
            print(f'    Copying directory: {outdir}\n      this might take a while')
            #execute(command)
            shutil.copytree(res_path, outdir, dirs_exist_ok=True)
            print('      directory copy complete')
            # fix "permission denied" on some systems
            execute('chmod -R a+rw '+outdir)
            with open(sync_record,'w') as f:
                f.write('\n')
    #end def recieve_charge_density

    def receive_structure(self, struct: Structure) -> None:
        struct.change_units('B')
        self.system.structure = struct
        self.system.remove_folded()
        input = self.input
        preserve_kp = 'k_points' in input and 'specifier' in input.k_points and (input.k_points.specifier=='automatic' or input.k_points.specifier=='gamma')
        if preserve_kp:
            kp = deepcopy(input.k_points)
        input.incorporate_system(self.system)
        if preserve_kp:
            input.k_points = kp
    #end def receive_structure

#end class Pwscf


def generate_pwscf(**kwargs: object) -> Pwscf | DynamicProcess:

    if nexus_config.dynamic:
        dp,dyn_args = DynamicProcess.check_first_gen(kwargs)
        if dp is not None:
            return dp

    pseudos = kwargs.get('pseudos')
    system = kwargs.get('system')
    if isinstance(system, PhysicalSystem) and system.pseudos is not None:
        if pseudos is not None:
            msg = "Can not pass explicit pseudos when they are bound to a PhysicalSystem!"
            raise ValueError(msg)
        pseudos = PseudoSet.get_pseudos(
            pseudos = system.pseudos,
            system = system,
            code = "pwscf",
        )
        kwargs['files'] = list(kwargs.get('files',[])) + list(pseudos.values())
        if 'input' in kwargs:
            # Guard so that the mutual exclusion of `pseudos` and a system with pseudos
            # does not get triggered in the input generator
            kwargs['pseudos'] = pseudos
    else:
        pseudos = PseudoSet.get_pseudos(
            pseudos = pseudos,
            system = system,
            code = "pwscf",
        )
        kwargs['pseudos'] = pseudos
        kwargs['files'] = list(kwargs.get('files',[])) + list(pseudos.values())
    #end if

    sim_args,inp_args = Pwscf.separate_inputs(kwargs)

    if 'input' not in sim_args:
        input_type = inp_args.pop('input_type','generic')
        sim_args.input = generate_pwscf_input(input_type,**inp_args)
    #end if
    pwscf = Pwscf(**sim_args)

    if nexus_config.dynamic:
        pwscf = DynamicProcess(sim=pwscf,**dyn_args)

    return pwscf
#end def generate_pwscf
