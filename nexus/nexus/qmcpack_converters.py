##################################################################
##  (c) Copyright 2015-  by Jaron T. Krogel                     ##
##################################################################


#====================================================================#
#  qmcpack_converters.py                                             #
#    Nexus interfaces for orbital converter tools of QMCPACK:        #
#    pw2qmcpack and convert4qmc                                      #
#                                                                    #
#  Content summary:                                                  #
#    generate_pw2qmcpack                                             #
#      User-facing function to create pw2qmcpack simulation objects. #
#                                                                    #
#    generate_pw2qmcpack_input                                       #
#      User-facing funcion to create input for pw2qmcpack.           #
#                                                                    #
#    Pw2qmcpack                                                      #
#      Simulation class for pw2qmcpack.                              #
#                                                                    #
#    Pw2qmcpackInput                                                 #
#      SimulationInput class for pw2qmcpack.                         #
#                                                                    #
#    Pw2qmcpackAnalyzer                                              #
#      SimulationAnalyzer class for pw2qmcpack.                      #
#                                                                    #
#                                                                    #
#    Convert4qmcInput                                                #
#      Class representing command line interface of convert4qmc.     #
#                                                                    #
#    Convert4qmcAnalyzer                                             #
#      Placeholder class for output analysis.                        #
#                                                                    #
#    Convert4qmc                                                     #
#      Class representing convert4qmc instance.                      #
#                                                                    #
#    generate_convert4qmc_input                                      #
#      Function to generate arbitrary convert4qmc input.             #
#                                                                    #
#    generate_convert4qmc                                            #
#      Function to generate Convert4qmc simulation object.           #
#                                                                    #
#====================================================================#


from __future__ import annotations

import os
from types import MappingProxyType
from typing import NoReturn
import numpy as np
from .developer import obj, FileFormatError
from .nexus_base import nexus_config
from .simulation import Simulation, SimulationInput, SimulationAnalyzer
from .simulation import DynamicProcess
from .pwscf import Pwscf
from .gamess import Gamess
from .pyscf_sim import Pyscf
from .quantum_package import QuantumPackage
from .unit_converter import convert
from .hdfreader import read_hdf

from pathlib import Path

type Energies = list[int | float] | np.ndarray
type H5IntArg = list[int] | tuple[int, ...] | np.ndarray
type AfqmcArg = bool | float | str | tuple[int, int]



# read/write functions associated with pw2qmcpack only
def read_str(sv: str) -> str:
    return sv.strip('"').strip("'")
#end def read_str
def read_int(sv: str) -> int:
    return int(sv)
#end def read_int

def read_float(sv: str) -> float:
    return float(sv.replace('d','e').replace('D','e'))
#end def read_float

bconv = {'.true.':True,'.false.':False}
def read_bool(sv: str) -> bool:
    return bconv[sv]
#end def read_bool

def write_str(val: str) -> str:
    return "'"+val+"'"
#end def write_str
def write_int(val: int) -> str:
    return str(val)
#end def write_int
def write_float(val: float) -> str:
    return str(val)
#end def write_float

def write_bool(val: bool) -> str:
    return '.'+str(val).lower()+'.'
#end def write_bool

readval={str:read_str,int:read_int,float:read_float,bool:read_bool}
writeval={str:write_str,int:write_int,float:write_float,bool:write_bool}

def get_path(
    o     : dict | obj,
    path  : str,
    value : object = None,
    ) -> object:
    """Retrieve a value from a nested dict-like object by slash-delimited path."""
    for key in path.split('/'):
        if key not in o:
            return value
        o = o[key]
    return o



class Pw2qmcpackInput(SimulationInput):
    ints   = ()
    floats = ()
    strs   = ('outdir','prefix')
    bools  = ('write_psir',)

    var_types = dict()  # noqa: RUF012
    for v in ints:
        var_types[v]=int
    #end for
    for v in floats:
        var_types[v]=float
    #end for
    for v in strs:
        var_types[v]=str
    #end for
    for v in bools:
        var_types[v]=bool
    #end for
    var_types: MappingProxyType[str, type] = MappingProxyType(var_types)
    allowed = frozenset(ints+floats+strs+bools)

    def read_text(self, contents: str, filepath: str | None = None) -> None:
        lines = contents.split('\n')
        inside = False
        for l in lines:
            if inside:
                tokens = l.split(',')
                for t in tokens:
                    ts = t.strip()
                    if ts!='' and ts!='/':
                        name,value = ts.split('=')
                        name = name.strip()
                        value= value.strip()
                        if name in self.allowed:
                            vtype = self.var_types[name]
                            value = readval[vtype](value)
                            sobj[name]=value
                        else:
                            msg = 'encountered unknown variable: '+name
                            raise FileFormatError(msg)
                        #end if
                    #end if
                #end for
            #end if
            if '&' in l:
                inside=True
                section = l.lstrip('&').lower()
                sobj = obj()
                self[section]=sobj
            elif l.strip()=='/':
                inside=False
            #end if
        #end for
    #end def read_text


    def write_text(self, filepath: str | Path | None = None) -> str:
        contents = ''
        for sname,section in self.items():
            contents+='&'+sname+'\n'
            for name,value in section.items():
                vtype = type(value)
                contents += '  '+name+' = '+writeval[vtype](value)+'\n'
            #end for
            contents+='/\n'
        #end for
        return contents
    #end def write_text


    def __init__(
        self,
        filepath : str | Path | None = None,
        **vars   : bool | str,
        ) -> None:
        if filepath is not None:
            self.read(filepath)
        else:
            inputpp = obj()
            for name,value in vars.items():
                inputpp[name] = value
            #end for
            self.inputpp = inputpp
        #end if
    #end def __init__
#end class Pw2qmcpackInput


def generate_pw2qmcpack_input(
    prefix     : str  = 'pwscf',
    outdir     : str  = 'pwscf_output',
    *,
    write_psir : bool = False,
    ) -> Pw2qmcpackInput:
    pw = Pw2qmcpackInput(
        prefix     = prefix,
        outdir     = outdir,
        write_psir = write_psir
        )
    return pw
#end def generate_pw2qmcpack_input


def read_eshdf_eig_data(
    filename : str | Path,
    Ef_list  : Energies,
    ) -> obj:
    def h5int(i: H5IntArg) -> int:
        return np.array(i,dtype=int)[0]
    #end def h5int

    h        = read_hdf(filename,view=True)
    axes     = np.array(h.supercell.primitive_vectors)
    kaxes    = 2*np.pi*np.linalg.inv(axes).T
    nk       = h5int(h.electrons.number_of_kpoints)
    ns       = h5int(h.electrons.number_of_spins)
    if (len(Ef_list) == 1 and ns == 2):
        # Using the same E_fermi for up and down electrons
        E_fermi = Ef_list[0]
        Ef_list = np.array([E_fermi, E_fermi])
    elif len(Ef_list) != ns:
        msg = 'Ef "%s" must have same length as nspin=%d' % (str(Ef_list), ns)
        raise ValueError(msg)
    data     = obj()
    for k in range(nk):
        kp = h.electrons['kpoint_'+str(k)]
        for s, Ef in zip(range(ns), Ef_list):
            E_fermi = Ef+1e-8
            eig_s = []
            path = f'electrons/kpoint_{k}/spin_{s}'
            spin = get_path(h,path)
            eig = convert(np.array(spin.eigenvalues),'Ha','eV')
            nst = h5int(spin.number_of_states)
            for st in range(nst):
                e = eig[st]
                if e<E_fermi:
                    eig_s.append(e)
                #end if
            #end for
            data[k,s] = obj(
                kpoint = np.array(kp.reduced_k),
                eig    = np.array(eig_s),
                )
        #end for
    #end for
    res = obj(
        orbfile  = filename,
        axes     = axes,
        kaxes    = kaxes,
        nkpoints = nk,
        nspins   = ns,
        data     = data,
        )
    return res
#end def read_eshdf_eig_data

def gcta_occupation(
    wfh5   : obj,
    ntwist : int,
    ) -> list[list[int]]:
  nspin = wfh5.nspins
  nk = wfh5.nkpoints
  nprim = nk//ntwist
  assert nprim*ntwist == nk
  nelecs_at_twist = []
  for itwist in range(ntwist):
    iks = range(itwist, nk, ntwist)
    # calculate nelec for each spin
    nelecs = []
    for ispin in range(nspin):
      nl = [len(wfh5.data[ik, ispin].eig) for ik in iks]
      nup = sum(nl)
      nelecs.append(nup)
      if nspin == 1:
        nelecs.append(nup)
    nelecs_at_twist.append(nelecs)
  return nelecs_at_twist
#end gcta_occupation


class Pw2qmcpackAnalyzer(SimulationAnalyzer):
    def __init__(self, arg0: str | Path | Simulation) -> None:
        if isinstance(arg0,Simulation):
            sim = arg0
            self.infile = sim.infile
            prefix = sim.input.inputpp.prefix
            outdir = sim.input.inputpp.outdir
            self.dir = sim.locdir
            self.h5file = os.path.join(sim.locdir,outdir,prefix+'.pwscf.h5')
        else:
            self.infile = arg0
        #end if
    #end def __init__
    def analyze(self, Ef_list: Energies | None = None) -> None:
      if Ef_list is not None:
        self.wfh5 = read_eshdf_eig_data(self.h5file, Ef_list)
      #end if
    #end def analyze
    def get_result(self, result_name: str) -> NoReturn:
        raise NotImplementedError
    #end def get_result
#end class Pw2qmcpackAnalyzer


class Pw2qmcpack(Simulation):
    input_type = Pw2qmcpackInput
    analyzer_type = Pw2qmcpackAnalyzer
    generic_identifier = 'pw2qmcpack'
    application = 'pw2qmcpack.x'
    application_properties = frozenset({'serial'})
    application_results    = frozenset({'orbitals','gc_occupation'})

    # dynamic workflow support
    allowed_requirements = ('orbitals',)

    def check_result(self, result_name: str, sim: Simulation) -> bool:
        calculating_result = False
        if result_name=='orbitals':
            calculating_result = True
        elif result_name=='gc_occupation':
            calculating_result = True
        #end if
        return calculating_result
    #end def check_result


    def get_result(self, result_name: str, sim: Simulation) -> obj | None:
        result = obj()
        inputpp = self.input.inputpp
        prefix = 'pwscf'
        outdir = './'
        if 'prefix' in inputpp:
            prefix = inputpp.prefix
        #end if
        if 'outdir' in inputpp:
            outdir = inputpp.outdir
        #end if
        if outdir.startswith('./'):
            outdir = outdir[2:]
        #end if
        if result_name=='orbitals':
            result.h5file   = os.path.join(self.locdir,outdir,prefix+'.pwscf.h5')
            result.ptcl_xml = os.path.join(self.locdir,outdir,prefix+'.ptcl.xml')
            result.wfs_xml  = os.path.join(self.locdir,outdir,prefix+'.wfs.xml')
        elif result_name=='gc_occupation':
            pass  # defer to Qmcpack.incorporate_result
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
        implemented = True
        if result_name=='orbitals':
            if isinstance(sim,Pwscf):
                pwin = sim.input.control
                p2in = self.input.inputpp
                pwprefix = 'pwscf'
                p2prefix = 'pwscf'
                pwoutdir = './'
                p2outdir = './'
                if 'prefix' in pwin:
                    pwprefix = pwin.prefix
                #end if
                if 'prefix' in p2in:
                    p2prefix = p2in.prefix
                #end if
                if 'outdir' in pwin:
                    pwoutdir = pwin.outdir
                #end if
                if 'outdir' in p2in:
                    p2outdir = p2in.outdir
                #end if
                if pwoutdir.startswith('./'):
                    pwoutdir = pwoutdir[2:]
                #end if
                if p2outdir.startswith('./'):
                    p2outdir = p2outdir[2:]
                #end if
                pwdir = os.path.abspath(os.path.join(sim.locdir ,pwoutdir))
                p2dir = os.path.abspath(os.path.join(self.locdir,p2outdir))
                msg = ""
                if pwdir!=p2dir:
                    msg += (
                        'to use orbitals, '+self.generic_identifier+' must have the same outdir as pwscf\n'
                        '  pwscf outdir: '+pwdir+'\n'
                        '  '+self.generic_identifier+' outdir: '+p2dir+'\n'
                        )
                #end if
                if pwprefix!=p2prefix:
                    msg += (
                        'to use orbitals, '+self.generic_identifier+' must have the same prefix as pwscf\n'
                        '  pwscf prefix: '+pwprefix+'\n'
                        '  '+self.generic_identifier+' prefix: '+p2prefix+"\n"
                        )
                #end if
                if len(msg) > 0:
                    msg = (
                        self.generic_identifier+' cannot use orbitals from pwscf:\n'
                        f'{msg}'
                        )
                    raise RuntimeError(msg)
                #end if
            else:
                implemented = False
            #end if
        else:
            implemented = False
        #end if
        if not implemented:
            msg = f'ability to incorporate result "{result_name}" from {type(sim).__name__} has not been implemented'
            raise NotImplementedError(msg)
        #end if
    #end def incorporate_result


    def check_sim_status(self) -> None:
        outfile = os.path.join(self.locdir,self.outfile)
        with open(outfile, "r") as fobj:
            output = fobj.read()
        inputpp = self.input.inputpp
        prefix = 'pwscf'
        outdir = './'
        if 'prefix' in inputpp:
            prefix = inputpp.prefix
        #end if
        if 'outdir' in inputpp:
            outdir = inputpp.outdir
        #end if
        if outdir.startswith('./'):
            outdir = outdir[2:]
        #end if
        h5file   = os.path.join(self.locdir,outdir,prefix+'.pwscf.h5')
        ptcl_xml = os.path.join(self.locdir,outdir,prefix+'.ptcl.xml')
        wfs_xml  = os.path.join(self.locdir,outdir,prefix+'.wfs.xml')
        must_exist = [h5file,ptcl_xml,wfs_xml]

        files_exist = True
        for file in must_exist:
            files_exist = files_exist and os.path.exists(file)
        #end for
        outfin = True
        #outfin = outfin and 'esh5 create' in output
        #outfin = outfin and 'Creating electrons' in output
        outfin = outfin and 'npw=' in output
        outfin = outfin and 'ik=' in output

        outfin = outfin or 'JOB DONE' in output

        success = files_exist and outfin

        #self.finished = success and self.job.finished

        # pw2qmcpack has too many variants to assess completion based on log output
        #   assume (optimistically) that job completion indicates success
        self.finished = files_exist and self.job.finished
    #end def check_sim_status


    def get_output_files(self) -> list:
        output_files = []
        return output_files
    #end def get_output_files


    def app_command(self) -> str:
        return self.app_name+'<'+self.infile
    #end def app_command


    # dynamic workflow support

    def fill_produces(self) -> None:
        self.produces.add('orbitals')
    #end def fill_produces


    def fill_products(self) -> None:
        inputpp = self.input.inputpp
        prefix = 'pwscf'
        outdir = './'
        if 'prefix' in inputpp:
            prefix = inputpp.prefix
        if 'outdir' in inputpp:
            outdir = inputpp.outdir
        if outdir.startswith('./'):
            outdir = outdir[2:]
        orb_file = os.path.join(self.locdir,outdir,prefix+'.pwscf.h5')
        self.products.orbitals = orb_file
    #end def fill_products


    def receive_orbitals(self, orb_path: str | Path) -> None:
        # This just checks if output paths match.
        # Otherwise running pw2qmcpack will fail.
        orbdir = os.path.realpath(orb_path)
        if not os.path.isdir(orb_path):
            msg = (
                'orbitals path is not a directory.\n'
                f'Path provided: {orb_path}'
                )
            raise NotADirectoryError(msg)
        savedir = None
        for d in os.listdir(orbdir):
            if d.endswith('.save'):
                savedir = d
                break
        if savedir is None or not os.path.exists(os.path.join(orbdir,savedir)):
            msg = (
                '.save directory does not exist at provided orbitals path.\n'
                f'Path provided: {orb_path}'
                )
            raise FileNotFoundError(msg)
        prefix = savedir.rsplit('.',1)
        p2in   = self.input.inputpp
        if prefix!=p2in.prefix:
            msg = (
                'pw2qmcpack must have same prefix as pwscf run\n'
                f'pwscf prefix: {prefix}\n'
                f'pw2qmcpack prefix: {p2in.prefix}'
                )
            raise ValueError(msg)
        p2dir = os.path.realpath(os.path.join(self.locdir,p2in.outdir))
        if p2dir!=orbdir:
            msg = (
                'pwscf orbital location does not match pw2qmcpack.\n'
                f'pwscf location: {orbdir}\n'
                f'pw2qmcpack location: {p2dir}'
                )
            raise RuntimeError(msg)
    #end def receive_orbitals

#end class Pw2qmcpack



def generate_pw2qmcpack(**kwargs: object) -> Pw2qmcpack:

    if nexus_config.dynamic:
        dp,dyn_args = DynamicProcess.check_first_gen(kwargs)
        if dp is not None:
            return dp

    sim_args,inp_args = Simulation.separate_inputs(kwargs)

    if 'input' not in sim_args:
        sim_args.input = generate_pw2qmcpack_input(**inp_args)
    #end if
    pw2qmcpack = Pw2qmcpack(**sim_args)

    if nexus_config.dynamic:
        pw2qmcpack = DynamicProcess(sim=pw2qmcpack,**dyn_args)

    return pw2qmcpack
#end def generate_pw2qmcpack










class Convert4qmcInput(SimulationInput):

    input_codes = (
        'pyscf',
        'qp',
        'gaussian',
        'casino',
        'vsvb',
        'gamess',
        'gamess_ascii',
        'gamess_fmo',
        'gamess_xml'
        )

    input_order = (
        *input_codes,
        'prefix',
        'hdf5',
        'add_cusp',
        'psi_tag',
        'ion_tag',
        'no_jastrow',
        'production',
        'orbitals',
        'multidet',
        'gridtype',
        'first',
        'last',
        'size',
        'ci',
        'read_initial_guess',
        'target_state',
        'natural_orbitals',
        'threshold',
        'opt_det_coeffs',
        'zero_ci',
        'add_3body_J'
        )

    input_aliases = obj(
        pyscf              = 'pyscf',
        qp                 = 'QP',
        gaussian           = 'gaussian',
        casino             = 'casino',
        vsvb               = 'VSVB',
        gamess             = 'gamess',
        gamess_ascii       = 'gamess',
        gamess_fmo         = 'gamessFMO',
        gamess_xml         = 'gamesxml', # not a typo
        prefix             = 'prefix',
        hdf5               = 'hdf5',
        add_cusp           = 'addCusp',
        psi_tag            = 'psi_tag',
        ion_tag            = 'ion_tag',
        no_jastrow         = 'nojastrow',
        production         = 'production',
        orbitals           = 'orbitals',
        multidet           = 'multidet',
        gridtype           = 'gridtype',
        first              = 'first',
        last               = 'last',
        size               = 'size',
        ci                 = 'ci',
        read_initial_guess = 'readInitialGuess',
        target_state       = 'TargetState',
        natural_orbitals   = 'NaturalOrbitals',
        threshold          = 'threshold',
        opt_det_coeffs     = 'optDetCoeffs',
        zero_ci            = 'zeroCi',
        add_3body_J        = 'add3BodyJ',
        )

    input_types = obj(
        app_name           = str, # executable name
        pyscf              = str, # file path
        qp                 = str, # file path
        gaussian           = str, # file path
        casino             = str, # file path
        vsvb               = str, # file path
        gamess             = str, # file path
        gamess_ascii       = str, # file path
        gamess_fmo         = str, # file path
        gamess_xml         = str, # file path
        prefix             = str, # any name
        hdf5               = bool,
        add_cusp           = bool,
        psi_tag            = str, # wavefunction tag
        ion_tag            = str, # particeset tag
        no_jastrow         = bool,
        production         = bool,
        orbitals           = str,
        multidet           = str,
        gridtype           = str,
        first              = float,
        last               = float,
        size               = int,
        ci                 = str, # file path
        read_initial_guess = int,
        target_state       = int,
        natural_orbitals   = int,
        threshold          = float,
        opt_det_coeffs     = bool,
        zero_ci            = bool,
        add_3body_J        = bool,
        )

    input_defaults = obj(
        app_name           = 'convert4qmc',
        pyscf              = None, # input codes
        qp                 = None,
        gaussian           = None,
        casino             = None,
        vsvb               = None,
        gamess             = None,
        gamess_ascii       = None,
        gamess_fmo         = None,
        gamess_xml         = None,
        prefix             = None, # general options
        hdf5               = False,
        add_cusp           = False,
        psi_tag            = None,
        ion_tag            = None,
        no_jastrow         = False,
        production         = False,
        orbitals           = None,
        multidet           = None,
        gridtype           = None,
        first              = None,
        last               = None,
        size               = None,
        ci                 = None, # gamess specific below
        read_initial_guess = None,
        target_state       = None,
        natural_orbitals   = None,
        threshold          = None,
        opt_det_coeffs     = False,
        zero_ci            = False,
        add_3body_J        = False,# deprecated
        )

    def __init__(self, **kwargs: object) -> None:
        # check that only allowed keyword inputs are provided
        invalid = set(kwargs.keys())-set(self.input_types.keys())
        if len(invalid)>0:
            msg = (
                'invalid inputs encountered\n'
                f'invalid keywords: {sorted(invalid)}\n'
                f'valid keyword inputs are: {sorted(self.input_types.keys())}'
                )
            raise ValueError(msg)
        #end if

        # assign inputs
        self.update(**kwargs)

        # assign default values
        for k,v in self.input_defaults.items():
            if k not in self:
                self[k] = v

        # check that all keyword inputs are valid
        self.check_valid()
    #end def __init__


    def check_valid(
        self,
        *,
        exit : bool = True,
        ) -> bool:
        valid = True
        # check that all inputs have valid types and assign them
        for k,v in self.items():
            if v is not None and not isinstance(v,self.input_types[k]):
                valid = False
                if exit:
                    msg = (
                        f'keyword input {k} must be of type {self.input_types[k].__name__}\n'
                        f'you provided a value of type {type(v).__name__}\n'
                        'please revise your input and try again'
                        )
                    raise TypeError(msg)
                #end if
                break
            #end if
        #end for
        return valid
    #end def check_valid


    def set_app_name(self, app_name: str) -> None:
        self.app_name = app_name
    #end def set_app_name


    def input_code(self) -> str | None:
        input_code = None
        for k in self.input_codes:
            if k in self and self[k] is not None:
                if input_code is not None:
                    input_code = None
                    break
                else:
                    input_code = self[k]
                #end if
            #end if
        #end for
        return input_code
    #end def input_code


    def has_input_code(self) -> bool:
        return self.input_code() is not None
    #end def has_input_code


    def app_command(self) -> str:
        self.check_valid()
        c = self.app_name
        for k in self.input_order:
            if k in self:
                v = self[k]
                n = self.input_aliases[k]
                if isinstance(v,bool):
                    if v:
                        c += f' -{n}'
                    #end if
                elif v is not None:
                    c += f' -{n} {str(v)}'
                #end if
            #end if
        #end for
        return c
    #end def app_command


    def read(self, filepath: str | Path | None) -> None:
        pass
    #end def read


    def write_text(self, filepath: str | Path | None = None) -> str | None:
        return self.app_command()
    #end def write_text


    def output_files(self) -> tuple[str, str]:
        prefix = 'sample'
        if self.prefix is not None:
            prefix = self.prefix
        #end if
        wfn_file  = prefix+'.Gaussian-G2.xml'
        ptcl_file = prefix+'.Gaussian-G2.ptcl.xml'
        return wfn_file,ptcl_file
    #end def output_files
#end class Convert4qmcInput



def generate_convert4qmc_input(**kwargs: bool | int | str) -> Convert4qmcInput:
    return Convert4qmcInput(**kwargs)
#end def generate_convert4qmc_input



class Convert4qmcAnalyzer(SimulationAnalyzer):
    def __init__(self, arg0: str | Path | Simulation) -> None:
        if isinstance(arg0,Simulation):
            self.infile = arg0.infile
        else:
            self.infile = arg0
        #end if
    #end def __init__

    def analyze(self) -> None:
        pass
    #end def analyze
#end class Convert4qmcAnalyzer



class Convert4qmc(Simulation):
    input_type             = Convert4qmcInput
    analyzer_type          = Convert4qmcAnalyzer
    generic_identifier     = 'convert4qmc'
    application            = 'convert4qmc'
    application_properties = frozenset({'serial'})
    application_results    = frozenset({'orbitals','particles','determinantset'})
    renew_app_command      = True
    def __init__(self, *args: object, **kwargs: object) -> None:
        Simulation.__init__(self,*args,**kwargs)
        self.input_code = None
    #end def __init__

    def set_app_name(self, app_name: str) -> None:
        self.app_name = app_name
        self.input.set_app_name(app_name)
    #end def set_app_name


    def propagate_identifier(self) -> None:
        pass
        #self.input.prefix = self.identifier
    #end def propagate_identifier


    def get_prefix(self) -> str:
        input = self.input
        prefix = 'sample'
        if input.prefix is not None:
            prefix = input.prefix
        #end if
        return prefix
    #end def get_prefix


    def list_output_files(self) -> tuple[str, str]:
        # try to support both pre and post v3.3.0 convert4qmc
        prefix = self.get_prefix()
        wfn_file  = prefix+'.Gaussian-G2.xml'
        ptcl_file = prefix+'.Gaussian-G2.ptcl.xml'
        if not os.path.exists(os.path.join(self.locdir,ptcl_file)):
            if self.input.no_jastrow:
                wfn_file  = prefix+'.wfnoj.xml'
            else:
                wfn_file  = prefix+'.wfj.xml'
            #end if
            ptcl_file = prefix+'.structure.xml'
        #end if
        return wfn_file,ptcl_file
    #end def list_output_files


    def check_result(self, result_name: str, sim: Simulation) -> bool:
        calculating_result = result_name in self.application_results
        return calculating_result
    #end def check_result


    def get_result(self, result_name: str, sim: Simulation) -> obj:
        result = obj()
        input = self.input
        wfn_file,ptcl_file = self.list_output_files()
        if result_name=='orbitals':
            result.location = os.path.join(self.locdir,wfn_file)
            orbfile = self.get_prefix()+'.orbs.h5'
            result.orbfile = os.path.join(self.locdir,orbfile)
        elif result_name=='particles':
            result.location = os.path.join(self.locdir,ptcl_file)
        elif result_name=='determinantset':
            result.location = os.path.join(self.locdir,wfn_file)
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
        implemented = True
        input = self.input
        if isinstance(sim,Gamess):
            self.input_code = 'gamess'
            if result_name=='orbitals':
                orbpath = os.path.relpath(result.location,self.locdir)
                if result.scftyp=='mcscf':
                    input.gamess_ascii = orbpath
                    input.ci           = orbpath
                elif result.scftyp=='none': # cisd, etc
                    input.gamess_ascii = orbpath
                    input.ci           = orbpath
                    if result.mos>0:
                        input.read_initial_guess = result.mos
                    elif result.norbitals>0:
                        input.read_initial_guess = result.norbitals
                    #end if
                else:
                    input.gamess_ascii = orbpath
                #end if
                self.job.app_command = input.app_command()
            else:
                implemented = False
            #end if
        elif isinstance(sim,Pyscf):
            self.input_code = 'pyscf'
            if result_name=='orbitals':
                orbpath = os.path.relpath(result.h5_file,self.locdir)
                input.orbitals = orbpath
            else:
                implemented = False
            #end if
        elif isinstance(sim,QuantumPackage):
            self.input_code = 'qp'
            if result_name=='orbitals':
                orbpath = os.path.relpath(result.outfile,self.locdir)
                input.orbitals = orbpath
            else:
                implemented = False
            #end if
        else:
            implemented = False
        #end if
        if not implemented:
            msg = f'ability to incorporate result "{result_name}" from {type(sim).__name__} has not been implemented'
            raise NotImplementedError(msg)
        #end if
    #end def incorporate_result


    def check_sim_status(self) -> None:
        with open(os.path.join(self.locdir,self.outfile), "r") as out:
            output = out.read()
        #errors = open(os.path.join(self.locdir,self.errfile),'r').read()

        # Recent versions of convert4qmc no longer produce the orbs.h5 file.
        # Instead, the file produced directly by e.g. Pyscf is used instead.
        # Therefore, make a symlink to the previously produced file in
        # place of the orbs.h5 file.
        orbs     = self.input.orbitals
        finished = self.job.finished
        h5_orbs  = orbs is not None and orbs.endswith('.h5')
        if finished and h5_orbs:
            orbfile     = self.get_prefix()+'.orbs.h5'
            orbfilepath = os.path.join(self.locdir,orbfile)
            h5_orbs_missing = not os.path.exists(orbfilepath)
            if h5_orbs_missing:
                cwd = os.getcwd()
                os.chdir(self.locdir)
                os.system(f'ln -s {orbs} {orbfile}')
                os.chdir(cwd)
            #end if
        #end if

        success = 'QMCGaussianParserBase::dump' in output
        for filename in self.list_output_files():
            success &= os.path.exists(os.path.join(self.locdir,filename))
        #end for

        self.failed = not success
        self.finished = self.job.finished
    #end def check_sim_status


    def get_output_files(self) -> list:
        output_files = []
        return output_files
    #end def get_output_files


    def app_command(self) -> str | None:
        return self.input.app_command()
    #end def app_command
#end class Convert4qmc


def generate_convert4qmc(**kwargs: object) -> Convert4qmc:
    sim_args,inp_args = Simulation.separate_inputs(kwargs)
    if 'identifier' in sim_args and 'prefix' not in inp_args:
        inp_args.prefix = sim_args.identifier
    #end if

    if 'input' not in sim_args:
        sim_args.input = generate_convert4qmc_input(**inp_args)
    #end if
    convert4qmc = Convert4qmc(**sim_args)

    return convert4qmc
#end def generate_convert4qmc




class Convertpw4qmcInput(SimulationInput):
    def __init__(self, data_file: str | Path | None = None) -> None:
        self.data_file=data_file
    #end def __init__

    def read(self, filepath: str | Path | None) -> None:
        pass
    #end def read

    def write(self, filepath: str | Path | None) -> None:
        pass

#end class Convertpw4qmcInput
def generate_convertpw4qmc_input(**kwargs: object) -> Convertpw4qmcInput:
    return Convertpw4qmcInput(**kwargs)
#end def genreate_convertpw4qmc_input

class Convertpw4qmcAnalyzer(SimulationAnalyzer):
    def __init__(self, arg0: str | Path | Simulation) -> None:
        if isinstance(arg0,Simulation):
            self.infile = arg0.infile
        else:
            self.infile = arg0
        #end if
    #end def __init__

    def analyze(self) -> None:
        pass
    #end def analyze
#end class Convertpw4qmcAnalyzer


class Convertpw4qmc(Simulation):
    input_type             = Convertpw4qmcInput
    analyzer_type          = Convertpw4qmcAnalyzer
    generic_identifier     = 'convertpw4qmc'
    application            = 'convertpw4qmc'
    application_properties = frozenset({'serial'})
    application_results    = frozenset({'orbitals'})
    renew_app_command      = True

    def set_app_name(self, app_name: str) -> None:
        self.app_name = app_name
    #end def set_app_name

    def propagate_identifier(self) -> None:
        pass
    #end def propagate_identifier

    def set_files(self) -> None:
        # no input file
        self.infile = None
        if self.outfile is None:
            self.outfile = self.identifier + self.outfile_extension
        #end if
        if self.errfile is None:
            self.errfile = self.identifier + self.errfile_extension
        #end if
    #end def set_files

    def check_result(self, result_name: str, sim: Simulation) -> bool:
        return result_name=='orbitals'
    #end def check_result

    def get_result(self, result_name: str, sim: Simulation) -> obj:
        result = obj()
        input = self.input
        if result_name=='orbitals':
            wfn_file = 'eshdf.h5'
            orbfile = os.path.join(self.locdir,wfn_file)
            result.location = orbfile
            result.h5file = orbfile
        else:
            msg = 'ability to get result '+result_name+' has not been implemented'
            raise NotImplementedError(msg)
        #end if
        return result
    #end def get_result

    def get_output_files(self) -> list:
        output_files = []
        return output_files
    #end def get_output_files

    def app_command(self) -> str:
        app_name  = self.app_name
        data_file = self.input.data_file
        command = f'{app_name} {data_file}'
        return command
    #end def app_command

    def incorporate_result(
        self,
        result_name : str,
        result      : obj,
        sim         : Simulation,
        ) -> None:
        implemented = True
        if result_name=='orbitals':
            if isinstance(sim,Pwscf):
                pwin = sim.input.control
                pwprefix = 'pwscf'
                p2prefix = 'pwscf'
                pwoutdir = './'
                p2outdir = './'
                if 'prefix' in pwin:
                    pwprefix = pwin.prefix
                #end if
                if 'outdir' in pwin:
                    pwoutdir = pwin.outdir
                #end if
                if pwoutdir.startswith('./'):
                    pwoutdir = pwoutdir[2:]
                #end if
                pwsdir = os.path.abspath(os.path.join(sim.locdir ,pwoutdir, pwprefix+'.save'))
                charge_density_h5 = os.path.join(pwsdir, 'charge-density.hdf5')
                data_file_schema  = os.path.join(pwsdir, 'data-file-schema.xml')
                msg = ""
                if not os.path.exists(data_file_schema):
                    msg += 'to use orbitals, '+self.generic_identifier+' must have data-file-schema.xml file'
                #end if
                if not os.path.exists(charge_density_h5):
                    msg += (
                        'to use orbitals, '+self.generic_identifier+' must have charge-density.h5 file.\n'
                        'Need to rebuild QE with hdf5 support'
                        )
                #end if
                if len(msg) > 0:
                    msg = (
                        self.generic_identifier+' cannot use orbitals from pwscf:\n'
                        f'{msg}'
                        )
                    raise RuntimeError(msg)
                #end if
                if self.input.data_file is None:
                    self.input.data_file = data_file_schema
            else:
                implemented = False
            #end if
        else:
            implemented = False
        #end if
        if not implemented:
            msg = f'ability to incorporate result "{result_name}" from {type(sim).__name__} has not been implemented'
            raise NotImplementedError(msg)
        #end if
    #end def incorporate_result

    def check_sim_status(self) -> None:
        h5file   = os.path.join(self.locdir,'eshdf.h5')
        must_exist = [h5file]

        files_exist = True
        for file in must_exist:
            files_exist = files_exist and os.path.exists(file)
        #end for
        success = files_exist

        self.finished = files_exist and self.job.finished
    #end def check_sim_status
#end class Convertpw4qmc


def generate_convertpw4qmc(**kwargs: object) -> Convertpw4qmc:
    sim_args,inp_args = Simulation.separate_inputs(kwargs)

    if 'input' not in sim_args:
        sim_args.input = generate_convertpw4qmc_input(**inp_args)
    #end if
    sim = Convertpw4qmc(**sim_args)

    return sim
#end def generate_convertpw4qmc



class PyscfToAfqmcInput(SimulationInput):

    input_order = (
        'help',
        'input',
        'output',
        'wavefunction',
        'qmcpack_input',
        'cholesky_threshold',
        'kpoint',
        'gdf',
        'ao',
        'cas',
        'disable_ham',
        'num_dets',
        'real_ham',
        'verbose'
        )

    input_flags = obj(
        help               = 'h',
        input              = 'i',
        output             = 'o',
        wavefunction       = 'w',
        qmcpack_input      = 'q',
        cholesky_threshold = 't',
        kpoint             = 'k',
        gdf                = 'g',
        ao                 = 'a',
        cas                = 'c',
        disable_ham        = 'd',
        num_dets           = 'n',
        real_ham           = 'r',
        verbose            = 'v',
        )

    input_types = obj(
        app_name           = str,
        help               = bool,
        input              = str,
        output             = str,
        wavefunction       = str,
        qmcpack_input      = str,
        cholesky_threshold = float,
        kpoint             = bool,
        gdf                = bool,
        ao                 = bool,
        cas                = tuple,
        disable_ham        = bool,
        num_dets           = int,
        real_ham           = int,
        verbose            = bool,
        )

    input_defaults = obj(
        app_name           = 'pyscf_to_afqmc.py',
        help               = False,
        input              = None,
        output             = None,
        wavefunction       = None,
        qmcpack_input      = None,
        cholesky_threshold = None,
        kpoint             = False,
        gdf                = False,
        ao                 = False,
        cas                = None,
        disable_ham        = False,
        num_dets           = None,
        real_ham           = None,
        verbose            = False,
        )

    def __init__(self, **kwargs: object) -> None:
        # reassign inputs provided via short flag names
        for k,v in PyscfToAfqmcInput.input_flags.items():
            if v in kwargs:
                kwargs[k] = kwargs.pop(v)
            #end if
        #end for

        # check that only allowed keyword inputs are provided
        invalid = set(kwargs.keys())-set(self.input_types.keys())
        if len(invalid)>0:
            msg = (
                'invalid inputs encountered\n'
                f'invalid keywords: {sorted(invalid)}\n'
                f'valid keyword inputs are: {sorted(self.input_types.keys())}'
                )
            raise ValueError(msg)
        #end if

        # assign inputs
        self.update(**kwargs)

        # assign default values
        for k,v in self.input_defaults.items():
            if k not in self:
                self[k] = v

        # check that all keyword inputs are valid
        self.check_valid()
    #end def __init__


    def check_valid(
        self,
        *,
        exit : bool = True,
        ) -> bool:
        valid = True
        # check that all inputs have valid types and assign them
        for k,v in self.items():
            if v is not None and not isinstance(v,self.input_types[k]):
                valid = False
                if exit:
                    msg = (
                        f'keyword input "{k}" must be of type "{self.input_types[k].__name__}"\n'
                        f'you provided a value of type "{type(v).__name__}"\n'
                        'please revise your input and try again'
                        )
                    raise TypeError(msg)
                #end if
                break
            #end if
        #end for
        if 'cas' in self and self.cas is not None:
            if len(self.cas)!=2:
                valid = False
                if exit:
                    msg = (
                        'keyword input "cas" must contain only two elements\n'
                        f'number of elements provided: {len(self.cas)}\n'
                        f'value provided: {self.cas}'
                        )
                    raise ValueError(msg)
                #end if
            #end if
            noninteger = False
            for v in self.cas:
                noninteger |= not isinstance(v,int)
            #end for
            if noninteger:
                valid = False
                if exit:
                    msg = (
                        'keyword input "cas" must contain two integers\n'
                        f'value provided: {self.cas}'
                        )
                    raise TypeError(msg)
                #end if
            #end if
        #end if
        return valid
    #end def check_valid


    def is_valid(self) -> bool:
        return self.check_valid(exit=False)
    #end def is_valid


    def set_app_name(self, app_name: str) -> None:
        self.app_name = app_name
    #end def set_app_name


    def app_command(self) -> str:
        self.check_valid()
        c = self.app_name
        for k in self.input_order:
            if k in self:
                v = self[k]
                n = self.input_flags[k]
                if isinstance(v,bool):
                    if v:
                        c += f' -{n}'
                    #end if
                elif isinstance(v,tuple):
                    vs = ''
                    for tv in v:
                        vs += f'{tv},'
                    #end for
                    c += f' -{n} {vs[:-1]}'
                elif v is not None:
                    c += f' -{n} {str(v)}'
                #end if
            #end if
        #end for
        return c
    #end def app_command


    def read(self, filepath: str | Path | None) -> None:
        pass
    #end def read


    def write_text(self, filepath: str | Path | None = None) -> str | None:
        return self.app_command()
    #end def write_text
#end class PyscfToAfqmcInput



def generate_pyscf_to_afqmc_input(
    **kwargs : AfqmcArg,
    ) -> PyscfToAfqmcInput:
    return PyscfToAfqmcInput(**kwargs)
#end def generate_pyscf_to_afqmc_input



class PyscfToAfqmcAnalyzer(SimulationAnalyzer):
    def __init__(self, arg0: str | Path | Simulation) -> None:
        if isinstance(arg0,Simulation):
            self.infile = arg0.infile
        else:
            self.infile = arg0
        #end if
    #end def __init__

    def analyze(self) -> None:
        pass
    #end def analyze
#end class PyscfToAfqmcAnalyzer



class PyscfToAfqmc(Simulation):
    input_type             = PyscfToAfqmcInput
    analyzer_type          = PyscfToAfqmcAnalyzer
    generic_identifier     = 'pyscf2afqmc'
    application            = 'pyscf_to_afqmc.py'
    application_properties = frozenset({'serial'})
    application_results    = frozenset({'wavefunction','hamiltonian'})
    renew_app_command      = True


    def set_app_name(self, app_name: str) -> None:
        self.app_name = app_name
        self.input.set_app_name(app_name)
    #end def set_app_name


    def check_result(self, result_name: str, sim: Simulation) -> bool:
        calculating_result = False
        if result_name=='wavefunction':
            calculating_result = self.input.output is not None
        elif result_name=='hamiltonian':
            calculating_result = self.input.output is not None
        #end if
        return calculating_result
    #end def check_result


    def get_result(self, result_name: str, sim: Simulation) -> obj:
        result = obj()
        input = self.input
        if result_name in {'wavefunction','hamiltonian'}:
            result.h5_file = os.path.join(self.locdir,input.output)
            if input.qmcpack_input is not None:
                result.xml = os.path.join(self.locdir,input.qmcpack_input)
            #end if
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
        implemented = True
        input = self.input
        if isinstance(sim,Pyscf):
            if result_name=='wavefunction':
                chkfile = os.path.relpath(result.chkfile,self.locdir)
                input.input = chkfile
            else:
                implemented = False
            #end if
        else:
            implemented = False
        #end if
        if not implemented:
            msg = f'ability to incorporate result "{result_name}" from {type(sim).__name__} has not been implemented'
            raise NotImplementedError(msg)
        #end if
    #end def incorporate_result


    def check_sim_status(self) -> None:
        with open(os.path.join(self.locdir,self.outfile), "r") as out:
            output = out.read()

        success = '# Finished.' in output
        success &= os.path.exists(os.path.join(self.locdir,self.input.output))

        self.failed = not success
        self.finished = self.job.finished
    #end def check_sim_status


    def get_output_files(self) -> list:
        output_files = []
        return output_files
    #end def get_output_files


    def app_command(self) -> str | None:
        return self.input.app_command()
    #end def app_command
#end class PyscfToAfqmc


def generate_pyscf_to_afqmc(**kwargs: object) -> PyscfToAfqmc:
    sim_args,inp_args = Simulation.separate_inputs(kwargs)
    if 'identifier' in sim_args:
        if 'output' not in inp_args:
            inp_args.output = f'{sim_args.identifier}.afqmc.h5'
        #end if
        if 'qmcpack_input' not in inp_args:
            inp_args.qmcpack_input = f'{sim_args.identifier}.afqmc.xml'
        #end if
    #end if

    if 'input' not in sim_args:
        sim_args.input = generate_pyscf_to_afqmc_input(**inp_args)
    #end if
    sim = PyscfToAfqmc(**sim_args)

    return sim
#end def generate_pyscf_to_afqmc
