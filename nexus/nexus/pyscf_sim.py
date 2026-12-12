##################################################################
##  (c) Copyright 2018-  by Jaron T. Krogel                     ##
##################################################################


#====================================================================#
#  pyscf_sim.py                                                      #
#    Nexus interface for the PySCF simulation framework.             #
#                                                                    #
#  Content summary:                                                  #
#    Pyscf                                                           #
#      Simulation class for PySCF                                    #
#                                                                    #
#    generate_pyscf                                                  #
#      User-facing function to generate Pyscf simulation objects.    #
#====================================================================#


from __future__ import annotations

import os
import textwrap

from .developer import obj
from .pyscf_analyzer import PyscfAnalyzer
from .pyscf_input import PyscfInput, generate_pyscf_input
from .simulation import Simulation

from pathlib import Path



class Pyscf(Simulation):
    input_type         = PyscfInput
    analyzer_type      = PyscfAnalyzer
    generic_identifier = 'pyscf'
    infile_extension   = '.py'
    application        = 'python3'
    application_properties = frozenset({'serial','mpi'})
    application_results    = frozenset({'orbitals','wavefunction'})


    def check_result(self, result_name: str, sim: Simulation) -> bool | None:
        calculating_result = False
        if result_name=='orbitals':
            conv_requested  = self.input.save_qmc
            prefix_provided = self.input.prefix is not None
            calculating_result = conv_requested and prefix_provided
        elif result_name=='wavefunction':
            calculating_result = self.input.checkpoint
        #end if
        return calculating_result
    #end def check_result


    def get_result(self, result_name: str, sim: Simulation) -> obj | None:
        result = obj()
        if result_name=='orbitals':
            inp = self.input
            if 'kpoints' not in inp or inp.kpoints is None:
                h5_file = inp.prefix+'.h5'
            else:
                h5_file = inp.prefix+'.twistnum_000.h5'
                if inp.tiled_kpoints is not None:
                    kpoints = inp.tiled_kpoints
                else:
                    kpoints = inp.kpoints
                #end if
                result.kpoints = kpoints.copy()
                result.orb_files = [f'{inp.prefix}.twistnum_{str(n).zfill(3)}.h5' for n in range(len(kpoints))]
            #end if
            result.h5_file  = os.path.join(self.locdir,h5_file)
            result.location = self.locdir
        elif result_name=='wavefunction':
            result.chkfile = os.path.join(self.locdir,self.input.chkfile)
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
        not_implemented = False
        if not_implemented:
            msg = 'ability to incorporate result '+result_name+' has not been implemented'
            raise NotImplementedError(msg)
        #end if
    #end def incorporate_result


    def check_sim_status(self) -> None:
        self.failed = False
        errors = self.errfile_text()
        pyscf_errors = [
            "NotConvergedError",        # pyscf/pyscf/geomopt/geometric_solver.py
            "BasisNotFoundError",       # pyscf/pyscf/lib/exceptions.py
            "PointGroupSymmetryError",  # pyscf/pyscf/lib/exceptions.py
            "WfnSymmetryError",         # pyscf/pyscf/lib/exceptions.py
            "LinearDependencyError",    # pyscf/pyscf/lib/exceptions.py
            "ProcessRuntimeError",      # pyscf/pyscf/lib/misc.py
            "ThreadRuntimeError",       # pyscf/pyscf/lib/misc.py
            "XCSplitError",             # pyscf/pyscf/mcpdft/_libxc.py
            "BatchSizeError",           # pyscf/pyscf/mp/dfmp2_native.py
            "KPointSymmetryError",      # pyscf/pyscf/pbc/lib/kpts_helper.py
            "RotationAxisNotFound",     # pyscf/pyscf/symm/geom.py
            ]
        err_start = "Traceback (most recent call last):"
        if err_start in errors:
            self.failed = True
        else:
            for pyscf_err in pyscf_errors:
                if pyscf_err in errors:
                    self.failed = True

        if self.failed:
            error_txt = textwrap.indent(errors, "  ", lambda _: True)
            self.nxs_print(
                "\n"
                "PySCF run failed!\n"
                "Error File Contents:\n\n"
               f"{error_txt}\n",
                n=4
                )

        self.finished = self.job.finished
    #end def check_sim_status


    def get_output_files(self) -> list:
        output_files = []
        return output_files
    #end def get_output_files


    def app_command(self) -> str:
        app_command = self.app_name+' '+self.infile
        return app_command
    #end def app_command

#end class Pyscf


def generate_pyscf(**kwargs: object) -> Pyscf:
    sim_args,inp_args = Pyscf.separate_inputs(kwargs)

    if 'input' not in sim_args:
        if 'input_type' in inp_args:
            input_type = inp_args.input_type
            del inp_args.input_type
        #end if
        if 'prefix' not in inp_args and 'identifier' in sim_args:
            inp_args['prefix'] = sim_args['identifier']
        #end if
        sim_args.input = generate_pyscf_input(**inp_args)
    #end if
    py = Pyscf(**sim_args)

    return py
#end def generate_pyscf
