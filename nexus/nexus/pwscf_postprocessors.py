##################################################################
##  (c) Copyright 2016-  by Jaron T. Krogel                     ##
##################################################################


#====================================================================#
#  pwscf_postprocessors.py                                           #
#    Nexus interfaces for PWSCF postprocessing tools:                #
#    pp.x, dos.x, bands.x, projwfc.x, cppp.x, pw_export.x            #
#                                                                    #
#  Content summary:                                                  #
#    generate_pp                                                     #
#      User-facing function to create pp simulation objects.         #
#                                                                    #
#    generate_pp_input                                               #
#      User-facing function to create input for pp.                  #
#                                                                    #
#    PP                                                              #
#      Simulation class for pp.                                      #
#                                                                    #
#    PPInput                                                         #
#      SimulationInput class for pp.                                 #
#                                                                    #
#                                                                    #
#    generate_dos                                                    #
#      User-facing function to create dos simulation objects.        #
#                                                                    #
#    generate_dos_input                                              #
#      User-facing function to create input for dos.                 #
#                                                                    #
#    Dos                                                             #
#      Simulation class for dos.                                     #
#                                                                    #
#    DosInput                                                        #
#      SimulationInput class for dos.                                #
#                                                                    #
#                                                                    #
#    generate_bands                                                  #
#      User-facing function to create bands simulation objects.      #
#                                                                    #
#    generate_bands_input                                            #
#      User-facing function to create input for bands.               #
#                                                                    #
#    Bands                                                           #
#      Simulation class for bands.                                   #
#                                                                    #
#    BandsInput                                                      #
#      SimulationInput class for bands.                              #
#                                                                    #
#                                                                    #
#    generate_projwfc                                                #
#      User-facing function to create projwfc simulation objects.    #
#                                                                    #
#    generate_projwfc_input                                          #
#      User-facing function to create input for projwfc.             #
#                                                                    #
#    Projwfc                                                         #
#      Simulation class for projwfc.                                 #
#                                                                    #
#    ProjwfcInput                                                    #
#      SimulationInput class for projwfc.                            #
#                                                                    #
#    ProjwfcAnalyzer                                                 #
#      SimulationAnalyzer class for projwfc.                         #
#                                                                    #
#                                                                    #
#    generate_cppp                                                   #
#      User-facing function to create cppp simulation objects.       #
#                                                                    #
#    generate_cppp_input                                             #
#      User-facing function to create input for cppp.                #
#                                                                    #
#    Cppp                                                            #
#      Simulation class for cppp.                                    #
#                                                                    #
#    CpppInput                                                       #
#      SimulationInput class for cppp.                               #
#                                                                    #
#                                                                    #
#    generate_pwexport                                               #
#      User-facing function to create pwexport simulation objects.   #
#                                                                    #
#    generate_pwexport_input                                         #
#      User-facing function to create input for pwexport.            #
#                                                                    #
#    Pwexport                                                        #
#      Simulation class for pwexport.                                #
#                                                                    #
#    PwexportInput                                                   #
#      SimulationInput class for pwexport.                           #
#                                                                    #
#                                                                    #
#    NamelistInput                                                   #
#      Generic SimulationInput class to handle Fortran namelists.    #
#      Base class for all *Input classes listed above.               #
#                                                                    #
#    PostProcessSimulation                                           #
#      Generic Simulation class for all PWSCF postprocessing tools.  #
#      Base class for all *Simulation classes listed above.          #
#                                                                    #
#    generate_ppsim                                                  #
#      Generic simulation object generator function.                 #
#                                                                    #
#====================================================================#


from __future__ import annotations

import os

from pathlib import Path

from .developer import DevBase, FileFormatError, NexusError, obj
from .fileio import TextFile
from .simulation import NullSimulationAnalyzer, Simulation, SimulationAnalyzer, SimulationInput

booldict = {'.true.':True,'.false.':False}
def readval(val: str) -> bool | int | float | str | None:
    if val in booldict:
        v = booldict[val]
    else:
        try:
            v = int(val)
        except:
            try:
                v = float(val.replace('d','e').replace('D','e'))
            except:
                if ' ' in val or ',' in val:
                    v = None # fail, no array handling yet
                else:
                    v = val.strip('"').strip("'")
                #end if
            #end try
        #end try
    #end if
    return v
#end def readval


def writeval(val: bool | int | float | str) -> str | None:
    if isinstance(val,bool):
        if val:
            sval = '.true.'
        else:
            sval = '.false.'
        #end if
    elif isinstance(val,str):
        sval =  "'"+val+"'"
    elif isinstance(val,int):
        sval = str(val)
    elif isinstance(val,float):
        sval = str(val).replace('e','d')
    else:
        sval = None # fail, no array handling yet
    #end if
    return sval
#end def writeval



class Namelist(DevBase):
    @classmethod
    def class_init(cls) -> None:
        if not hasattr(cls,'namelist'):
            cls.namelist = 'unknown'
        if not hasattr(cls,'names'):
            cls.names = []
        cls.name_set = set(cls.names)
    #end def class_init

    def __init__(self, text: list[str] | None = None, **vals: object) -> None:
        if text is not None:
            self.read_text(text)
        #end if
        if len(vals)>0:
            self.assign_values('initialization',**vals)
        #end if
    #end def __init__

    def check_names(
        self,
        label : str,
        names : list[str] | tuple[str, ...] | set[str] | frozenset[str],
        ) -> None:
        cls = self.__class__
        if len(cls.name_set)>0:
            invalid = set(names)-cls.name_set
            if len(invalid)>0:
                msg = (
                    f'invalid names encountered in namelist during {label}\n'
                    f'namelist name: {self.namelist}\n'
                    f'invalid names: {sorted(invalid)}\n'
                    f'valid options are: {cls.names}'
                    )
                raise FileFormatError(msg)
            #end if
        #end if
    #end def check_names


    def assign_values(self, label: str, **vals: bool | str) -> None:
        self.check_names(label,vals.keys())
        for name,value in vals.items():
            self[name] = value
        #end for
    #end def assign_values


    def read_text(self, text: str | list[str]) -> None:
        cls = self.__class__
        if isinstance(text,str):
            lines = text.split()
        elif isinstance(text,list):
            lines = text
        else:
            msg = (
                'read_text only accepts string or list inputs for text\n'
                f'encountered invalid type for text: {text.__class__.__name__}'
                )
            raise TypeError(msg)
        #end if
        if len(lines)>0:
            if lines[0].strip().startswith('&'):
                lines = lines[1:]
            #end if
            if lines[-1].strip().endswith('/'):
                lines = lines[:-1]
            #end if
        #end if
        vals = obj()
        for line in lines:
            tokens = line.split(',')
            for t in tokens:
                t = t.strip()
                if len(t)==0:
                    continue
                #end if
                name,value = t.split('=')
                name  = name.strip()
                value = value.strip()
                v = readval(value)
                if v is not None:
                    vals[name] = v
                else:
                    msg = (
                        'namelist read failed\n'
                        f'namelist name: {self.namelist}\n'
                        f'variable name: {name}\n'
                        f'variable value: {value}'
                        )
                    raise FileFormatError(msg)
                #end if
            #end for
        #end for
        self.assign_values('read',**vals)
    #end def read_text


    def write_text(self) -> str:
        cls = self.__class__
        has_namelist = 'namelist' in self
        if has_namelist:
            namelist = self.namelist
            del self.namelist
        else:
            namelist = cls.namelist
        #end if
        self.check_names('write',self.keys())
        text = '&'+namelist+'\n'
        for name,value in self.items():
            v = writeval(value)
            if v is not None:
                text += f'  {name} = {v}\n'
            else:
                msg = (
                    'namelist write failed\n'
                    f'namelist name: {namelist}\n'
                    f'variable name: {name}\n'
                    f'variable value: {value}'
                    )
                raise RuntimeError(msg)
            #end if
        #end for
        text += '/\n'
        if has_namelist:
            self.namelist = namelist
        #end if
        return text
    #end def write_text
#end class Namelist



class NamelistInput(SimulationInput):
    @classmethod
    def class_init(cls) -> None:
        if not hasattr(cls,'namelists'):
            cls.namelists = []
        if not hasattr(cls,'namelist_classes'):
            cls.namelist_classes = obj()
        cls.namelist_set = set(cls.namelists)
        cls.name_map     = obj()
        for namelist_name,namelist_cls in cls.namelist_classes.items():
            for name in namelist_cls.names:
                cls.name_map[name] = namelist_name
            #end for
        #end for
    #end def class_init

    def __init__(self, filepath: Path | None = None, **vals: object) -> None:
        if filepath is not None:
            self.read(filepath)
            return
        #end if
        cls = self.__class__
        if len(cls.namelists)==0:
            msg = 'cannot initialize this input class as no namelists have been assigned it'
            raise NexusError(msg)
        #end if
        for name,value in vals.items():
            if name in cls.name_map:
                namelist_name = cls.name_map[name]
                if namelist_name not in self:
                    namelist = cls.namelist_classes[namelist_name]()
                    self[namelist_name] = namelist
                else:
                    namelist = self[namelist_name]
                #end if
                namelist[name] = value
            else:
                msg = (
                    'encountered invalid variable name during initialization\n'
                    f'invalid variable name: {name}\n'
                    f'this variable does not belong to any of the following namelists: {cls.namelists}'
                    )
                raise ValueError(msg)
            #end if
        #end for
    #end def __init__


    def read_text(self, text: str | list[str], filepath: str | None = None) -> None:
        cls      = self.__class__
        lines    = text.split('\n')
        inside   = False
        name     = None
        nl_lines = []
        for l in lines:
            ls = l.strip()
            if inside:
                nl_lines.append(l)
            #end if
            if ls.startswith('&'):
                inside=True
                name = ls[1:].lower()
            elif ls.endswith('/'):
                inside=False
                if len(cls.namelist_classes)==0:
                    self[name] = Namelist(nl_lines)
                elif name in cls.namelist_classes:
                    self[name] = cls.namelist_classes[name](nl_lines)
                else:
                    msg = (
                        'encountered invalid namelist during read\n'
                        f'invalid namelist: {name}\n'
                        f'valid namelists are: {cls.namelists}'
                        )
                    if filepath is not None:
                        msg += f'\nfilepath: {filepath}'
                    #end if
                    raise FileFormatError(msg)
                #end if
            #end if
        #end for
    #end def read_text


    def write_text(self, filepath: str | Path | None = None) -> str:
        cls = self.__class__
        text = ''
        for name in self.keys():
            if name not in cls.namelist_set:
                msg = (
                    'encountered invalid namelist during write\n'
                    f'invalid namelist: {name}\n'
                    f'valid namelists are: {cls.namelists}'
                    )
                if filepath is not None:
                    msg += f'\nfilepath: {filepath}'
                #end if
                raise RuntimeError(msg)
            #end if
        #end for
        for name in cls.namelists:
            if name in self:
                namelist = self[name]
                text += namelist.write_text()+'\n'
            #end if
        #end for
        return text
    #end def write_text
#end class NamelistInput



class PostProcessSimulation(Simulation):
    analyzer_type = NullSimulationAnalyzer

    def check_result(self, result_name: str, sim: Simulation) -> bool:
        return False
    #end def check_result

    def app_command(self) -> str:
        return self.app_name+'<'+self.infile
    #end def app_command

    def check_sim_status(self) -> None:
        self.finished = True
    #end def check_sim_status

    def get_output_files(self) -> list:
        return []
    #end def get_output_files
#end class PostProcessSimulation


def generate_ppsim(
    gen_input : type[NamelistInput] | None         = None,
    Sim       : type[PostProcessSimulation] | None = None,
    **kwargs  : object,
    ) -> PostProcessSimulation:
    sim_args,inp_args = Simulation.separate_inputs(kwargs)
    if 'input' not in sim_args:
        sim_args.input = gen_input(**inp_args)
    #end if
    sim = Sim(**sim_args)
    return sim
#end def generate_ppsim




class PPInputppNamelist(Namelist):
    namelist = 'inputpp'
    names    = ('prefix','outdir','filplot','plot_num','spin_component',
                'sample_bias','kpoint','kband','lsign','emin','emax')
#end class PPInputppNamelist

class PPPlotNamelist(Namelist):
    namelist = 'plot'
    names    = ('nfile','filepp','weight','iflag','output_format',
                'fileout','interpolation','e1','e2','e3','x0',
                'nx','ny','nz','radius')
#end class PPPlotNamelist


class PPInput(NamelistInput):
    namelists = ('inputpp','plot')
    namelist_classes = obj(
        inputpp = PPInputppNamelist,
        plot    = PPPlotNamelist,
        )
#end class PPInput


PPAnalyzer = NullSimulationAnalyzer


class PP(PostProcessSimulation):
    input_type         = PPInput
    generic_identifier = 'pp'
    application        = 'pp.x'
#end class PP


generate_pp_input = PPInput
def generate_pp(**kwargs: object) -> PP:
    return generate_ppsim(PPInput,PP,**kwargs)
#end def generate_pp




class DosNamelist(Namelist):
    namelist = 'dos'
    names = ('prefix','outdir','ngauss','degauss',
             'Emin','Emax','DeltaE','fildos')
#end class DosNamelist


class DosInput(NamelistInput):
    namelists = ('dos',)
    namelist_classes = obj(
        dos = DosNamelist,
        )
#end class DosInput


DosAnalyzer = NullSimulationAnalyzer


class Dos(PostProcessSimulation):
    input_type         = DosInput
    generic_identifier = 'dos'
    application        = 'dos.x'
#end class Dos


generate_dos_input = DosInput
def generate_dos(**kwargs: object) -> Dos:
    return generate_ppsim(DosInput,Dos,**kwargs)
#end def generate_dos




class BandsNamelist(Namelist):
    namelist = 'bands'
    names = ('prefix','outdir','filband','spin_component',
             'lsigma','lp','filp','lsym','no_overlap','plot_2d',
             'firstk','lastk')
#end class BandsNamelist


class BandsInput(NamelistInput):
    namelists = ('bands',)
    namelist_classes = obj(
        bands = BandsNamelist,
        )
#end class BandsInput


BandsAnalyzer = NullSimulationAnalyzer


class Bands(PostProcessSimulation):
    input_type         = BandsInput
    generic_identifier = 'bands'
    application        = 'bands.x'
#end class Bands


generate_bands_input = BandsInput
def generate_bands(**kwargs: object) -> Bands:
    return generate_ppsim(BandsInput,Bands,**kwargs)
#end def generate_bands




class ProjwfcNamelist(Namelist):
    namelist = 'projwfc'
    names = ('ngauss','degauss','Emin','Emax','deltaE',
             'prefix','outdir','fildos','filproj','filpdos',
             'lsym','pawproj','lwrite_overlaps','lbinary_data')
#end class ProjwfcNamelist


class ProjwfcInput(NamelistInput):
    namelists = ('projwfc',)
    namelist_classes = obj(
        projwfc = ProjwfcNamelist,
        )
#end class ProjwfcInput


class ProjwfcAnalyzer(SimulationAnalyzer):
    def __init__(
        self,
        arg0    : str | Path | Simulation | None = None,
        outfile : str | Path | None              = None,
        *,
        analyze : bool                           = False,
        warn    : bool                           = False,
        strict  : bool                           = False,
        ) -> None:
        self.info = obj(
            outfile     = outfile,
            warn        = warn,
            strict      = strict,
            initialized = False,
            )

        if isinstance(arg0,Simulation):
            sim = arg0
            path    = sim.locdir
            infile  = sim.infile
            outfile = sim.outfile
            infile_path = os.path.join(path,infile)
        elif arg0 is not None:
            infile_path = arg0
            path,infile = os.path.split(infile_path)
            if outfile is None:
                outfile = infile.rsplit('.',1)[0]+'.out'
            #end if
        else:
            return
        #end if

        self.input = ProjwfcInput(infile_path)

        self.info.update(
            path        = path,
            infile      = infile,
            outfile     = outfile,
            initialized = True,
            )

        if analyze:
            self.analyze()
        #end if
    #end def __init__


    def analyze(self) -> None:
        operations = [
            ('open_log'   ,ProjwfcAnalyzer.open_log),
            ('read_states',ProjwfcAnalyzer.read_states),
            ('read_lowdin',ProjwfcAnalyzer.read_lowdin),
            ('close_log'  ,ProjwfcAnalyzer.close_log),
            ]
        if self.info.strict:
            for name,op in operations:  # noqa: B007
                op(self)
            #end for
        else:
            failures = []
            for name,op in operations:
                try:
                    op(self)
                except:
                    failures.append(name)
                #end try
            #end for
            if len(failures)>0 and self.info.warn:
                self.warn(f'analysis failed, some data will not be available\noperations failed: {failures}')
            #end if
        #end if
    #end def analyze


    def open_log(self) -> None:
        logfile = os.path.join(self.info.path,self.info.outfile)
        self.log = TextFile(logfile)
    #end def open_log

    def read_states(self) -> None:
        log = self.log
        log.seek('state #')
        nstates  = 0
        elem_ind = set()
        elem     = []
        while True:
            line = log.readline()
            tokens = line.replace('(',' ').replace(')',' ').split()
            if not (len(tokens)>0 and tokens[0]=='state'):
                break
            #end if
            ei,e = tokens[4],tokens[5]
            if ei not in elem_ind:
                elem.append(e)
                elem_ind.add(ei)
            #end if
            nstates += 1
        #end while
        self.states = obj(nstates=nstates,elem=elem)
    #end def read_states

    def read_lowdin(self) -> None:
        log = self.log
        log.seek('Lowdin Charges')
        lowdin = obj()
        has_ud = False
        nmax = len(self.states.elem)*20
        n  = 0
        ls = ''
        cur_atom = -1
        while n<nmax and not ls.startswith('Spilling'):
            n+=1
            ls = log.readline().strip()
            if ls.startswith('Atom'):
                astr,ls = ls.split(':')
                cur_atom = int(astr.split('#')[1])-1
                if cur_atom not in lowdin:
                    lowdin[cur_atom] = obj(tot=obj(),up=obj(),down=obj())
                #end if
                lc = lowdin[cur_atom]
            #end if
            if 'tot' in ls:
                lc_comp = lc.tot
            elif 'up' in ls:
                lc_comp = lc.up
            elif 'down' in ls:
                lc_comp = lc.down
            else:
                continue
            #end if
            tokens = ls.replace(' ','').rstrip(',').split(',')
            for t in tokens:
                name,value = t.split('=')
                if 'spin' in name:
                    has_ud = True
                    name = 'charge'
                elif 'charge' in name:
                    name = 'charge'
                #end if
                lc_comp[name] = float(value)
            #end for
        #end while
        if has_ud:
            for lc in lowdin.values():
                u = lc.up
                d = lc.down
                lc.pol = obj()
                for k,uv in u.items():
                    dv = d[k]
                    lc.tot[k] = uv + dv
                    lc.pol[k] = uv - dv
                #end for
            #end for
        else:
            for lc in lowdin.values():
                del lc.up
                del lc.down
            #end for
        #end if
        self.lowdin = lowdin
    #end def read_lowdin
    def write_lowdin(
        self,
        filepath : str | Path | None = None,
        sum      : bool | None       = None,
        tot      : bool | None       = None,
        pol      : bool | None       = None,
        up       : bool | None       = None,
        down     : bool | None       = None,
        *,
        all      : bool              = True,
        long     : bool              = False,
        ) -> str:
        if tot is None:
            tot = all
        #end if
        if pol is None:
            pol = all
        #end if
        if up is None:
            up = all
        #end if
        if down is None:
            down = all
        #end if
        if sum is None:
            sum = all
        #end if
        sections = [('tot',tot),('pol',pol),('up',up),('down',down)]
        elem=None
        if 'states' in self:
            elem = self.states.elem
        #end if
        lowdin = self.lowdin
        text   = ''
        if sum:
            nelec = '?'
            npol  = '?'
            if len(lowdin)>0:
                if 'tot' in lowdin[0]:
                    nelec = 0
                    for lc in lowdin.values():
                        nelec += lc.tot.charge
                    #end for
                #end if
                if 'pol' in lowdin[0]:
                    npol = 0
                    for lc in lowdin.values():
                        npol += lc.pol.charge
                    #end for
                #end if
            #end if
            text += f'nup+ndn = {nelec}\n'
            text += f'nup-ndn = {npol}\n'
            text += '\n'
        #end if
        lvals  = 'spdfg'
        for q,qwrite in sections:
            if qwrite and len(lowdin)>0 and q in lowdin[0]:
                text+=q+'\n'
                for n in range(len(lowdin)):
                    lc = lowdin[n][q]
                    if elem is None:
                        text += f'  {n:>3}  {lc.charge: 3.2f}  '
                    else:
                        text += f'  {n:>3}  {elem[n]:>2}  {lc.charge: 3.2f}  '
                    #end if
                    if not long:
                        for l in lvals:
                            if l in lc:
                                text += f'{l}({lc[l]: 3.2f})'
                            #end if
                        #end for
                    else:
                        for l in lvals:
                            if l in lc:
                                lset = []
                                for k in lc.keys():
                                    if k.startswith(l) and (len(k)>1 or k=='s'):
                                        lset.append(k)
                                    #end if
                                #end for
                                for k in sorted(lset):
                                    text += f'{k}({lc[k]: 3.2f})'
                                #end for
                            #end if
                        #end for
                    #end if
                    text+='\n'
                #end for
                text+='\n'
            #end if
        #end for
        if filepath is not None:
            with open(filepath, "w") as f:
                f.write(text)
        #end if
        return text
    #end def write_lowdin

    def close_log(self) -> None:
        if 'log' in self:
            del self.log
        #end if
    #end def close_log

#end class ProjwfcAnalyzer


class Projwfc(PostProcessSimulation):
    input_type         = ProjwfcInput
    analyzer_type      = ProjwfcAnalyzer
    generic_identifier = 'projwfc'
    application        = 'projwfc.x'
    def post_analyze(self, analyzer: ProjwfcAnalyzer) -> None:
        # try to write lowdin output data file
        try:
            lowdin_file = self.identifier+'.lowdin'
            filepath = os.path.join(self.locdir,lowdin_file)
            analyzer.write_lowdin(filepath)
            analyzer.write_lowdin(filepath+'_long',long=True)
        except:
            pass
        #end try
    #end def post_analyze
#end class Projwfc


def generate_projwfc_input(
    prefix : str = 'pwscf',
    outdir : str = 'pwscf_output',
    **vals : bool,
    ) -> ProjwfcInput:
    pp = ProjwfcInput(
        prefix = prefix,
        outdir = outdir,
        **vals
        )
    return pp
#end def generate_projwfc_input

def generate_projwfc(**kwargs: object) -> Projwfc:
    return generate_ppsim(generate_projwfc_input,Projwfc,**kwargs)
#end def generate_projwfc




class CpppInputppNamelist(Namelist):
    namelist = 'inputpp'
    names = ('prefix','fileout','output','outdir','lcharge',
             'lforces','ldynamics','lpdb','lrotation',
             'ns1','ns2','ns3','np1','np2','np3','nframes','ndr',
             'atomic_number','charge_density','state','lbinary')
#end class CpppInputppNamelist


class CpppInput(NamelistInput):
    namelists = ('inputpp',)
    namelist_classes = obj(
        inputpp = CpppInputppNamelist,
        )
#end class CpppInput


CpppAnalyzer = NullSimulationAnalyzer


class Cppp(PostProcessSimulation):
    input_type         = CpppInput
    generic_identifier = 'cppp'
    application        = 'cppp.x'
#end class Cppp


generate_cppp_input = CpppInput
def generate_cppp(**kwargs: object) -> Cppp:
    return generate_ppsim(CpppInput,Cppp,**kwargs)
#end def generate_cppp




class PwexportInputppNamelist(Namelist):
    namelist = 'inputpp'
    names = ('prefix','outdir','pseudo_dir','psfile',
             'single_file','ascii','pp_file','uspp_spsi')
#end class PwexportInputppNamelist


class PwexportInput(NamelistInput):
    namelists = ('inputpp',)
    namelist_classes = obj(
        inputpp = PwexportInputppNamelist,
        )
#end class PwexportInput


PwexportAnalyzer = NullSimulationAnalyzer


class Pwexport(PostProcessSimulation):
    input_type         = PwexportInput
    generic_identifier = 'pwexport'
    application        = 'pw_export.x'
#end class Pwexport


generate_pwexport_input = PwexportInput
def generate_pwexport(**kwargs: object) -> Pwexport:
    return generate_ppsim(PwexportInput,Pwexport,**kwargs)
#end def generate_pwexport




class HpNamelist(Namelist):
    namelist = 'inputhp'
    names = ('prefix', 'outdir', 'max_seconds', 'nq1', 'nq2', 'nq3', 'skip_equivalence_q',
             'determine_num_pert_only', 'find_atpert', 'docc_thr', 'skip_type', 'equiv_type',
             'perturb_only_atom', 'start_q', 'last_q', 'sum_pertq', 'compute_hp', 'conv_thr_chi',
             'thresh_init', 'ethr_nscf', 'niter_max', 'alpha_mix(i)', 'nmix', 'num_neigh', 'lmin',
             'rmax', 'dist_thr')
#end class HpNamelist


class HpInput(NamelistInput):
    namelists = ('inputhp',)
    namelist_classes = obj(
        inputhp = HpNamelist,
        )
#end class HpInput


class HpAnalyzer(SimulationAnalyzer):
    def __init__(
        self,
        arg0    : str | Path | Simulation | None = None,
        outfile : str | Path | None              = None,
        *,
        analyze : bool                           = False,
        warn    : bool                           = False,
        strict  : bool                           = False,
        ) -> None:
        self.info = obj(
            outfile     = outfile,
            warn        = warn,
            strict      = strict,
            initialized = False,
            )

        if isinstance(arg0,Simulation):
            sim = arg0
            path    = sim.locdir
            infile  = sim.infile
            outfile = sim.outfile
            infile_path = os.path.join(path,infile)
        elif arg0 is not None:
            infile_path = arg0
            path,infile = os.path.split(infile_path)
            if outfile is None:
                outfile = infile.rsplit('.',1)[0]+'.out'
            #end if
        else:
            return
        #end if

        self.input = HpInput(infile_path)

        self.info.update(
            path        = path,
            infile      = infile,
            outfile     = outfile,
            initialized = True,
            )

        if analyze:
            self.analyze()
        #end if
    #end def __init__


    def analyze(self) -> None:
        operations = [
            ('open_hubbard_dat'   ,HpAnalyzer.open_hubbard_dat),
            ('read_hubbard_dat'   ,HpAnalyzer.read_hubbard_dat),
            ('close_hubbard_dat'  ,HpAnalyzer.close_hubbard_dat),
            ]
        if self.info.strict:
            for name,op in operations:  # noqa: B007
                op(self)
            #end for
        else:
            failures = []
            for name,op in operations:
                try:
                    op(self)
                except:
                    failures.append(name)
                #end try
            #end for
            if len(failures)>0 and self.info.warn:
                self.warn(f'analysis failed, some data will not be available\noperations failed: {failures}')
            #end if
        #end if
    #end def analyze


    def open_hubbard_dat(self) -> None:
        logfile = os.path.join(self.info.path,"HUBBARD.dat")
        self.hubbard_dat = TextFile(logfile)
    #end def open_hubbard_dat

    def read_hubbard_dat(self) -> None:
        log = self.hubbard_dat
        log.seek('# Copy this data in the pw.x input file for DFT+Hubbard calculations')
        result = ''
        while True:
            line = log.readline()
            result += line
            if not (len(line)>0):
                break
            #end if
        #end while
        self.hubbard_parameters = result
    #end def read_hubbard_dat

    def close_hubbard_dat(self) -> None:
        if 'hubbard_dat' in self:
            del self.hubbard_dat
        #end if
    #end def close_hubbard_dat

#end class ProjwfcAnalyzer


class Hp(PostProcessSimulation):
    input_type         = HpInput
    analyzer_type      = HpAnalyzer
    generic_identifier = 'hp'
    application        = 'hp.x'
    application_results = frozenset({'hubbard_parameters'})

    def check_result(self, result_name: str, sim: Simulation) -> bool:
        calculating_result = False
        if result_name=='hubbard_parameters':
            calculating_result = True
        #end if
        return calculating_result
    #end def check_result

    def get_result(self, result_name: str, sim: Simulation) -> obj:
        result = obj()
        prefix = 'pwscf'
        outdir = './'
        if result_name == 'hubbard_parameters':
            pa = self.load_analyzer_image()
            result = pa.hubbard_parameters
        else:
            msg = 'ability to get result '+result_name+' has not been implemented'
            raise NotImplementedError(msg)
        #end if
        return result
    #end def get_result



#end class Projwfc

def generate_hp_input(
    prefix : str = 'pwscf',
    outdir : str = 'pwscf_output',
    **vals : object,
    ) -> HpInput:
    pp = HpInput(
        prefix = prefix,
        outdir = outdir,
        **vals
        )
    return pp
#end def generate_projwfc_input

def generate_hp(**kwargs: object) -> Hp:
    return generate_ppsim(generate_hp_input,Hp,**kwargs)
#end def generate_projwfc






namelist_classes = [
    Namelist               , NamelistInput,
    ProjwfcNamelist        , ProjwfcInput,
    PPInputppNamelist      , PPPlotNamelist, PPInput,
    DosNamelist            , DosInput,
    BandsNamelist          , BandsInput,
    CpppInputppNamelist    , CpppInput,
    PwexportInputppNamelist, PwexportInput,
    HpNamelist             , HpInput,
    ]
for cls in namelist_classes:
    cls.class_init()
#end for




if __name__=='__main__':
    pi = generate_projwfc_input(
        prefix = 'pwscf',
        outdir = 'pwscf_output',
        )
    print(pi)
    print(pi.write())

#end if
