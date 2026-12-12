##################################################################
##  (c) Copyright 2015-  by Jaron T. Krogel                     ##
##################################################################

"""Classes for reading pseudopotential data and converting pseudopotentials between file formats."""
from __future__ import annotations

import os
import re
from copy import deepcopy
from types import MappingProxyType

import numpy as np

from .basisset import GaussianBasisSet, process_gaussian_text
from .developer import DevBase, FileFormatError, NotAnElementError, obj
from .execute import execute
from .fileio import TextFile
from .periodic_table import Elements
from .pseudoset import pp_elem_label
from .testing import object_eq
from .unit_converter import convert
from .utilities import path_string
from .xmlreader import readxml

from pathlib import Path
from typing import NoReturn


class Pseudopotential(DevBase):

    requires_format = False
    formats = None

    def __init__(
        self,
        filepath : str | Path | None = None,
        format   : str | None        = None,
        ) -> None:
        self.element = None
        self.core    = None
        self.Zval    = None
        self.Zcore   = None
        if filepath is not None:
            self.read(filepath,format)
        #end if
    #end def __init__


    def transfer_core_from(self, other: Pseudopotential) -> None:
        self.element = other.element
        self.core    = other.core
        self.Zval    = other.Zval
        self.Zcore   = other.Zcore
    #end def transfer_core_from


    def read(
        self,
        filepath : str | Path,
        format   : str | None = None,
        ) -> None:
        filepath = path_string(filepath)
        if self.requires_format:
            if format is None:
                msg = (
                    f'format keyword must be specified to read file {filepath}\n'
                    f'valid options are: {self.formats}'
                    )
                raise ValueError(msg)
            elif format not in self.formats:
                msg = (
                    f'incorrect format requested: {format}\n'
                    f'valid options are: {self.formats}'
                    )
                raise ValueError(msg)
            #end if
        #end if
        if not os.path.exists(filepath):
            msg = f'cannot read {filepath}, file does not exist'
            raise FileNotFoundError(msg)
        #end if
        self.element = pp_elem_label(os.path.split(filepath)[1])[0]
        with open(filepath, "r") as f:
            text = f.read()
        self.read_text(text,format,filepath=filepath)
    #end def read


    def write(
        self,
        filepath : str | Path | None = None,
        format   : str | None        = None,
        ) -> str:
        if self.requires_format:
            if format is None:
                msg = (
                    f'format keyword must be specified to write file {filepath}\n'
                    f'valid options are: {self.formats}'
                    )
                raise ValueError(msg)
            elif format not in self.formats:
                msg = (
                    f'incorrect format requested: {format}\n'
                    f'valid options are: {self.formats}'
                    )
                raise ValueError(msg)
            #end if
        #end if
        text = self.write_text(format)
        if filepath is not None:
            with open(filepath, "w") as f:
                f.write(text)
        #end if
        return text
    #end def write

    def read_text(
        self,
        text     : str,
        format   : str | None        = None,
        filepath : str | Path | None = None,
        ) -> None:
        raise NotImplementedError
    #end def read_text
    def write_text(self, format: str | None = None) -> str:
        raise NotImplementedError
    #end def write_text
    def convert(self, format: str) -> NoReturn:
        raise NotImplementedError
    #end def convert
    def plot(
        self,
        r    : np.ndarray | None = None,
        *,
        show : bool              = True,
        ) -> None:
        raise NotImplementedError
    #end def plot
#end class Pseudopotential



class SemilocalPP(Pseudopotential):
    l_channels   = tuple('spdfghiklmnoqrtuvwxyz')
    channel_colors = obj(s='g',p='r',d='b',f='m',g='c',
                         h='g',i='r',j='b',k='m',l='c',
                         m='g',n='r',o='b',q='m',r='c',
                         t='g',u='r',v='b',w='m',x='c',
                         y='g',z='r',
                         L2='k')

    numeric        = False
    interpolatable = True

    formats = ('qmcpack','casino')

    channel_indices = obj()
    for i,c in enumerate(l_channels):
        channel_indices[c] = i
    #end for
    channel_indices.L2 = -1

    def __init__(
        self,
        filepath : Path | None        = None,
        format   : str | None         = None,
        name     : str | None         = None,
        src      : SemilocalPP | None = None,
        ) -> None:
        self.name = name
        self.rcut = None
        self.lmax = None
        self.local = None
        if self.numeric:
            self.r = None
        #end if
        self.rcut_L2 = None
        self.components = obj()
        Pseudopotential.__init__(self,filepath,format)
        if src is not None:
            self.transfer_core_from(src)
        #end if
    #end def __init__


    # test needed
    def transfer_core_from(self, other: SemilocalPP) -> None:
        self.name  = other.name
        self.rcut  = other.rcut
        self.lmax  = other.lmax
        self.local = other.local
        if self.numeric and other.numeric:
            self.r = other.r
        #end if
        Pseudopotential.transfer_core_from(self,other)
    #end def transfer_core_from


    def read(self, filepath: Path, format: str | None = None) -> None:
        Pseudopotential.read(self,filepath,format)
        if self.rcut is None:
            self.update_rcut()
        #end if
    #end def read


    def has_component(self, l: str) -> bool:
        return l in self.components
    #end def has_component


    # test needed
    def set_component(
        self,
        l     : str,
        v     : obj | np.ndarray,
        *,
        guard : bool = False,
        ) -> None:
        if guard and l in self.components:
            msg = (
                'cannot set requested component potential\n'
                'requested potential is already present\n'
                f'requested potential: {l}'
                )
            raise ValueError(msg)
        #end if
        self.components[l] = v
    #end def set_component


    def get_component(
        self,
        l     : str,
        *,
        guard : bool = False,
        ) -> obj | np.ndarray | None:
        v = None
        if l in self.components:
            v = self.components[l]
        elif guard:
            msg = (
                'cannot get requested component potential\n'
                'requested potential is not present\n'
                f'requested potential: {l}\n'
                f'potentials present: {list(self.components.keys())}'
                )
            raise KeyError(msg)
        #end if
        return v
    #end def get_component


    # test needed
    def remove_component(
        self,
        l     : str,
        *,
        guard : bool = False,
        ) -> None:
        if l in self.components:
            del self.components[l]
        elif guard:
            msg = (
                'cannot remove requested component potential\n'
                'requested potential is not present\n'
                f'requested potential: {l}\n'
                f'potentials present: {list(self.components.keys())}'
                )
            raise KeyError(msg)
        #end if
    #end def remove_component


    def has_local(self) -> bool:
        return self.local in self.components
    #end def has_local


    def has_nonlocal(self, l: str | None = None) -> bool:
        vnl = self.get_nonlocal()
        if l is None:
            return len(vnl)>0
        else:
            return l in vnl
        #end if
    #end def has_nonlocal


    def has_L2(self) -> bool:
        return 'L2' in self.components
    #end def has_L2


    def get_local(self) -> obj | np.ndarray:
        return self.get_component(self.local,guard=True)
    #end def get_local


    def get_nonlocal(self, l: str | None = None) -> obj | np.ndarray:
        vnl = obj()
        for lc,vc in self.components.items():
            if lc!=self.local and lc!='L2':
                vnl[lc] = vc
            #end if
        #end for
        if l is None:
            return vnl
        elif l in vnl:
            return vnl[l]
        else:
            msg = (
                'cannot get nonlocal potential\n'
                'requested potential is not nonlocal\n'
                f'requested potential: {l}\n'
                f'nonlocal potentials present: {list(vnl.keys())}'
                )
            raise KeyError(msg)
        #end if
    #end def get_nonlocal


    # test needed
    def get_L2(self) -> obj | np.ndarray:
        return self.get_component('L2',guard=True)
    #end def get_L2


    # test needed
    def add_local(self, l: str, v: obj | np.ndarray) -> None:
        self.set_component(l,v,guard=True)
        self.local = l
    #end def add_local


    # test needed
    def add_nonlocal(self, l: str, v: obj | np.ndarray) -> None:
        if l==self.local:
            self.promote_local()
        #end if
        self.set_component(l,v,guard=True)
    #end def add_nonlocal


    # test needed
    def add_L2(self, v: obj | np.ndarray) -> None:
        self.set_component('L2',v,guard=True)
    #end def add_L2


    # test needed
    def remove_local(self) -> None:
        self.remove_component(self.local,guard=True)
        self.local = None
    #end def remove_local


    # test needed
    def remove_nonlocal(self, l: str | None = None) -> None:
        vnl = self.get_nonlocal()
        if l is None:
            for l in vnl.keys():
                self.remove_component(l,guard=True)
            #end for
        elif l in vnl:
            self.remove_component(l,guard=True)
        else:
            msg = (
                'cannot remove nonlocal potential\n'
                'requested potential is not present\n'
                f'requested potential: {l}\n'
                f'nonlocal potentials present: {list(vnl.keys())}'
                )
            raise KeyError(msg)
        #end if
    #end def remove_nonlocal


    # test needed
    def remove_L2(self) -> None:
        self.remove_component('L2',guard=True)
    #end def remove_L2


    def assert_numeric(self, loc: str) -> None:
        if not self.numeric:
            msg = (
                f'failing at {loc}\n'
                f'{loc} is only supported for numerical pseudopotential formats'
                )
            raise AssertionError(msg)
        #end if
    #end def assert_numeric


    # test needed
    def change_local(self, local: str) -> None:
        self.assert_numeric('change_local')
        if local==self.local:
            return
        #end if
        if self.has_component('L2'):
            msg = (
                'cannot change local channel\n'
                'L2 potential is present'
                )
            raise ValueError(msg)
        elif not self.has_component(self.local):
            msg = (
                'cannot change local potential\n'
                'current local potential is not present\n'
                f'current local potential: {self.local}\n'
                f'potentials present: {list(self.components.keys())}'
                )
            raise KeyError(msg)
        elif not self.has_component(local):
            msg = (
                'cannot change local potential\n'
                'requested local potential is not present\n'
                f'requested local potential: {local}\n'
                f'potentials present: {list(self.components.keys())}'
                )
            raise KeyError(msg)
        #end if
        vcs = self.components
        vloc = vcs[self.local]
        # get the l channels
        vls = obj()
        for l,vc in self.components.items():
            if l==self.local:
                vls[l] = vloc
            else:
                vls[l] = vc+vloc
            #end if
        #end for
        # from l channels, reconstruct nonlocal components
        vcs.clear()
        vloc = vls[local]
        for l in vls.keys():
            if l==local:
                vcs[l] = vloc
            else:
                vcs[l] = vls[l]-vloc
            #end if
        #end for
        self.local = local
    #end def change_local


    # test needed
    def promote_local(self) -> None:
        found = False
        for l in self.l_channels:
            if l not in self.components:
                found = True
                break
            #end if
        #end for
        if not found:
            msg = 'could not promote local channel'
            raise ValueError(msg)
        #end if
        vloc = self.components[self.local]
        del self.components[self.local]
        self.local = l
        self.components[self.local] = vloc
    #end def promote_local


    # test needed
    # ensure that v_l=<l|vpp|l>==v, while v_l' remains unchanged
    def set_channel(self, l: str, v: np.ndarray) -> None:
        self.assert_numeric('set_channel')
        if not self.has_local():
            msg = (
                'cannot enforce channel matching via set_channel\n'
                'the local potential is missing and must be present\n'
                f'requested channel: {l}'
                )
            raise KeyError(msg)
        #end if
        if l==self.local:
            self.promote_local()
        #end if
        vloc = self.get_local()
        vnl  = self.get_nonlocal()
        if self.has_L2():
            vL2 = self.get_L2()
        else:
            vL2 = 0*vloc
        #end if
        li = self.channel_indices[l]
        vl = vloc + li*(li+1)*vL2
        self.components[l] = v-vl
    #end def set_channel


    # test needed
    def expand_L2(self, lmax: str) -> None:
        self.assert_numeric('expand_L2')
        if lmax not in self.channel_indices:
            msg = (
                f'cannot expand L2 up to angular momentum "{lmax}"\n'
                f'valid options for lmax are: {self.l_channels}'
                )
            raise KeyError(msg)
        #end if
        limax = self.channel_indices[lmax]
        vps = obj()
        for li in range(limax+1):
            l = self.l_channels[li]
            vps[l] = self.evaluate_channel(l=l,rpow=1)
        #end for
        if self.has_L2():
            self.remove_L2()
        #end if
        self.components[self.local] = vps[self.local]
        for l,v in vps.items():
            if l!=self.local:
                self.set_channel(l,v)
            #end if
        #end for
    #end def expand_L2


    # test needed
    def angular_channels(self) -> list[str]:
        channels = []
        for l in self.l_channels:
            if l in self.components:
                channels.append(l)
            #end if
        #end for
        return channels
    #end def angular_channels


    # evaluate r*potential based on a potential component object
    #  component representation is specific to each derived class
    def evaluate_comp_rV(
        self,
        r     : np.ndarray | None,
        l     : str,
        vcomp : obj | np.ndarray,
        ) -> np.ndarray:
        raise NotImplementedError
    #end def evaluate_comp_rV


    def find_r_rng(
        self,
        r    : np.ndarray | None,
        rmin : float,
        ) -> tuple[np.ndarray, np.ndarray | None] | tuple[None, None]:
        if r is None and self.numeric and not self.interpolatable:
            r = self.r
        #end if
        rng = None
        if rmin>1e-12:
            rng = r>rmin
            r = r[rng]
        #end if
        return r,rng
    #end def find_r_rng


    # evaluate potential based on a potential component object
    #  local, nonlocal, and L2 are all represented by separate component objects
    def evaluate_comp(
        self,
        r     : np.ndarray | None,
        l     : str,
        vcomp : obj | np.ndarray,
        rpow  : int   = 0,
        rmin  : float = 0,
        *,
        rret  : bool  = True,
        ) -> np.ndarray | tuple[np.ndarray, np.ndarray]:
        v = self.evaluate_comp_rV(r,l,vcomp)
        r,rng = self.find_r_rng(r,rmin)
        if rng is not None:
            v = v[rng]
        #end if
        if rpow!=1:
            v = r**(rpow-1)*v
        #end if
        if rret:
            return r,v
        else:
            return v
        #end if
    #end def evaluate_comp


    # evaluate the local component potential only
    def evaluate_local(
        self,
        r    : np.ndarray | None = None,
        rpow : int               = 0,
        rmin : float             = 0,
        *,
        rret : bool              = False,
        ) -> np.ndarray | tuple[np.ndarray, np.ndarray]:
        l = self.local
        if not self.has_component(l):
            msg = (
                'cannot evaluate local potential\n'
                'local potential is not present'
                )
            raise KeyError(msg)

        #end if
        vcomp = self.get_component(l)
        ret = self.evaluate_comp(
            r     = r,
            l     = l,
            vcomp = vcomp,
            rpow  = rpow,
            rmin  = rmin,
            rret  = rret,
            )
        return ret
    #end def evaluate_local


    # evaluate a nonlocal component potential
    def evaluate_nonlocal(
        self,
        r    : np.ndarray | None = None,
        l    : str | None        = None,
        rpow : int               = 0,
        rmin : float             = 0,
        *,
        rret : bool              = False,
        ) -> np.ndarray | tuple[np.ndarray, np.ndarray]:
        if l==self.local:
            msg = (
                'called evaluate_nonlocal requesting local potential\n'
                f'the l index of the local potential is: {self.local}'
                )
            raise ValueError(msg)
        elif l=='L2':
            msg = 'called evaluate_nonlocal requesting L2 potential'
            raise ValueError(msg)
        elif l is None:
            msg = 'called evaluate_nonlocal without specifying the angular channel'
            raise ValueError(msg)
        elif not self.has_component(l):
            msg = (
                'cannot evaluate non-local potential\n'
                'local potential is not present\n'
                f'requested potential: {l}'
                )
            raise KeyError(msg)
        #end if
        vcomp = self.get_component(l)
        ret = self.evaluate_comp(
            r     = r,
            l     = l,
            vcomp = vcomp,
            rpow  = rpow,
            rmin  = rmin,
            rret  = rret,
            )
        return ret
    #end def evaluate_nonlocal


    # test needed
    # evaluate the L2 component potential
    def evaluate_L2(
        self,
        r    : np.ndarray | None = None,
        rpow : int               = 0,
        rmin : float             = 0,
        *,
        rret : bool              = False,
        ) -> np.ndarray | tuple[np.ndarray, np.ndarray]:
        l = 'L2'
        if not self.has_component(l):
            msg = (
                'cannot evaluate L2 potential\n'
                'L2 potential is not present'
                )
            raise KeyError(msg)
        #end if
        vcomp = self.get_component(l)
        ret = self.evaluate_comp(r,l,vcomp,rpow,rmin,rret)
        return ret
    #end def evaluate_L2


    # evaluate semilocal potential components in isolation
    def evaluate_component(
        self,
        r        : np.ndarray | None = None,
        l        : str | None        = None,
        rpow     : int               = 0,
        rmin     : float             = 0,
        *,
        rret     : bool              = False,
        optional : bool              = False,
        ) -> np.ndarray | tuple[np.ndarray, np.ndarray]:
        vcomp = self.get_component(l)
        if vcomp is not None:
            return self.evaluate_comp(r,l,vcomp,rpow,rmin,rret)
        elif optional:
            z = 0*self.evaluate_local(r,rpow,rmin,rret=False)
            if rret:
                return z,z
            else:
                return z
            #end if
        else:
            msg = (
                'requested evaluation of non-existent component\n'
                f'component requested: {l}'
                )
            raise KeyError(msg)
        #end if
    #end def evaluate_component


    # evaluate angular momentum channel of full potential
    def evaluate_channel(
        self,
        r          : np.ndarray | None = None,
        l          : str | None        = None,
        rpow       : int               = 0,
        rmin       : float             = 0,
        *,
        rret       : bool              = False,
        with_local : bool              = True,
        with_L2    : bool              = True,
        ) -> np.ndarray | tuple[np.ndarray | None, np.ndarray]:
        if l not in self.l_channels:
            msg = (
                'evaluate_channel must be called with a valid angular momentum label\n'
                'valid options are l=s,p,d,f,...\n'
                f'you provided: l={l}'
                )
            raise KeyError(msg)
        #end if
        eval_any = False
        loc_present = self.has_component(self.local)
        l_present   = self.has_component(l)
        L2_present  = self.has_component('L2')
        if (l==self.local or with_local) and loc_present:
            vloc = self.evaluate_local(r,rpow,rmin)
            eval_any = True
        else:
            vloc = 0
        #end if
        if with_L2 and L2_present:
            l_int = self.channel_indices[l]
            vL2 = self.evaluate_L2(r,rpow,rmin)*l_int*(l_int+1)
            eval_any = True
        else:
            vL2 = 0
        #end if
        if l!=self.local and l_present:
            vnonloc = self.evaluate_nonlocal(r,l,rpow,rmin)
            eval_any = True
        else:
            vnonloc = 0
        #end if
        if rret or not eval_any:
            r,rng = self.find_r_rng(r,rmin)
        #end if
        if eval_any:
            v = vloc+vL2+vnonloc
        else:
            v = 0*r
        #end if
        if rret:
            return r,v
        else:
            return v
        #end if
    #end def evaluate_channel


    # similar to evaluate_channel but with defaults appropriate for QMCPACK
    def numeric_channel(
        self,
        l          : str | None = None,
        rmin       : float      = 0.,
        rmax       : float      = 10.,
        npts       : int        = 10001,
        rpow       : int        = 0,
        *,
        with_local : bool       = True,
        with_L2    : bool       = True,
        ) -> tuple[np.ndarray, np.ndarray]:
        if self.numeric and not self.interpolatable:
            r = None
        else:
            r = np.linspace(rmin,rmax,npts)
        #end if
        if l=='L2':
            r,v = self.evaluate_L2(r,rpow,rmin,rret=True)
        else:
            r,v = self.evaluate_channel(r,l,rpow,rmin,rret=True,with_local=with_local,with_L2=with_L2)
        #end if
        return r,v
    #end def numeric_channel


    def update_rcut(
        self,
        tol      : float = 1e-5,
        *,
        optional : bool  = False,
        ) -> float | None:
        if not optional or self.rcut is None:
            self.rcut = self.find_rcut(tol=tol,with_L2=False)
        #end if
        has_vL2 = self.has_component('L2')
        if has_vL2 and (not optional or self.rcut_L2 is None):
            self.rcut_L2 = self.find_rcut(tol=tol,with_L2=True)
        #end if
        return self.rcut
    #end def update_rcut


    def find_rcut(
        self,
        tol     : float = 1e-5,
        *,
        with_L2 : bool  = False,
        ) -> float:
        vnl = self.get_nonlocal()
        if with_L2 and self.has_L2():
            vnl.L2 = self.get_L2()
        #end if
        if len(vnl)==0:
            rmax = 10.
            return rmax
        #end if
        channels = list(vnl.keys())
        rv = obj()
        # add a zero potential
        l = channels[0]
        rvl = self.numeric_channel(l,rmin=0.01,with_local=False,with_L2=l=='L2')
        rv[l] = rvl
        rv['0'] = rvl[0],0*rvl[1]
        for l in channels[1:]:
            rv[l] = self.numeric_channel(l,rmin=0.01,with_local=False,with_L2=l=='L2')
        #end for
        r    = None
        vmin = None
        vmax = None
        for rc, vc in rv.values():
            if r is None:
                r = rc
                vmin = np.array(vc)
                vmax = np.array(vc)
            elif len(rc)!=len(r):
                msg = 'numeric representation of channels do not match in length'
                raise RuntimeError(msg)
            else:
                vmin = np.minimum(vmin,vc)
                vmax = np.maximum(vmax,vc)
            #end if
        #end for
        vspread = vmax-vmin
        rcut = r[-1]
        nr = len(r)
        for i in range(nr):
            n = nr-1-i
            if vspread[n]>tol:
                rcut = r[n]
                break
            #end if
        #end for

        #figure()
        #plot(r,vspread,'k-')
        #plot([rcut,rcut],[0,vspread[1:].max()],'k--')
        #title('rcut = {0}'.format(rcut))
        #show()

        return rcut
    #end def find_rcut


    def plot(
        self,
        r          : np.ndarray | None = None,
        *,
        show       : bool              = True,
        fig        : bool              = True,
        linestyle  : str               = '-',
        channels   : list[str] | None  = None,
        with_local : bool              = False,
        rmin       : float             = 0.01,
        rmax       : float             = 5.0,
        title      : str | None        = None,
        metric     : str | None        = None,
        color      : str | None        = None,
        ) -> None:
        import matplotlib.pyplot as plt
        if channels is None:
            channels = self.l_channels
        #end if
        if fig:
            plt.figure()
        #end if
        if r is None and self.numeric:
            r = self.r
        elif r is None:
            r = np.linspace(rmin,rmax,1000)
        #end if
        rin = r
        color_in = color
        for c in channels:
            r = rin
            color = color_in
            if c in self.components:
                if color is None:
                    color = self.channel_colors[c]
                #end if
                lab = c
                if c==self.local:
                    lab = self.local+' loc'
                #end if
                if self.name is not None:
                    lab = self.name+' '+lab
                #end if
                v = self.evaluate_channel(r,c,with_local=with_local,rmin=rmin-1e-12)
                rng = r>rmin-1e-12
                r = r[rng]
                if metric=='r2':
                    v = r**2*v
                    if c==self.local:
                        v += self.Zval*r
                    #end if
                elif metric is not None:
                    msg = (
                        f'invalid metric for plotting: {metric}\n'
                        'valid options are: r2'
                        )
                    raise ValueError(msg)
                #end if
                plt.plot(r,v,color+linestyle,label=lab)
            #end for
        #end for
        if fig:
            if title is None:
                title = f'Semilocal {self.element} PP ({self.core} core)'
            #end if
            plt.title(title)
            plt.ylabel('channel potentials (Ha)')
            plt.xlabel('r (Bohr)')
            plt.legend()
        #end if
        if show:
            plt.show()
        #end if
    #end def plot


    def plot_components(
        self,
        r         : np.ndarray | None = None,
        *,
        show      : bool              = True,
        fig       : bool              = True,
        linestyle : str               = '-',
        rmin      : float             = 0.01,
        rmax      : float             = 5.0,
        title     : str | None        = None,
        metric    : str | None        = None,
        color     : str | None        = None,
        rpow      : int               = 0,
        ) -> None:
        import matplotlib.pyplot as plt
        channels = list(self.l_channels)+['L2']
        if fig:
            plt.figure(tight_layout=True)
        #end if
        if r is None and self.numeric:
            r = self.r
            #r = None
        elif r is None:
            r = np.linspace(rmin,rmax,1000)
        #end if
        rin = r
        color_in = color
        for c in channels:
            r = rin
            color = color_in
            channel = self.get_component(c)
            if channel is not None:
                if color is None:
                    color = self.channel_colors[c]
                #end if
                lab = c
                if c==self.local:
                    lab += ' loc'
                elif c!='L2':
                    lab += '-'+self.local
                #end if
                if self.name is not None:
                    lab = self.name+' '+lab
                #end if
                v = self.evaluate_component(r,c,rpow,rmin-1e-12)
                rng = r>rmin-1e-12
                r = r[rng]
                if metric=='r2':
                    v = r**2*v
                    if c==self.local:
                        v += self.Zval*r
                    #end if
                elif metric is not None:
                    msg = (
                        f'invalid metric for plotting: {metric}\n'
                        'valid options are: r2'
                        )
                    raise ValueError(msg)
                #end if
                plt.plot(r,v,color+linestyle,label=lab)
            #end for
        #end for
        if fig:
            if title is None:
                title = f'Semilocal {self.element} PP ({self.core} core)'
            #end if
            plt.title(title)
            plt.ylabel('component potentials (Ha)')
            plt.xlabel('r (Bohr)')
            plt.legend()
        #end if
        if show:
            plt.show()
        #end if
    #end def plot_components


    def plot_channels(
        self,
        r          : np.ndarray | None = None,
        channels   : list[str] | None  = None,
        *,
        show       : bool              = True,
        fig        : bool              = True,
        linestyle  : str               = '-',
        rmin       : float             = 0.01,
        rmax       : float             = 5.0,
        title      : str | None        = None,
        metric     : str | None        = None,
        color      : str | None        = None,
        rpow       : int               = 0,
        with_local : bool              = True,
        with_L2    : bool              = True,
        ) -> None:
        import matplotlib.pyplot as plt
        if channels is None:
            channels = list(self.l_channels)
        #end if
        if fig:
            plt.figure(tight_layout=True)
        #end if
        if r is None and self.numeric:
            r = self.r
            #r = None
        elif r is None:
            r = np.linspace(rmin,rmax,1000)
        #end if
        rin = r
        color_in = color
        if not self.has_component('L2'):
            loc_label = self.local
            for c in channels:
                if c not in self.components:
                    loc_label+=c
                #end if
            #end for
            for c in channels:
                r = rin
                color = color_in
                if self.has_component(c):
                    if color is None:
                        color = self.channel_colors[c]
                    #end if
                    lab = c
                    if c==self.local:
                        lab = loc_label
                    #end if
                    if self.name is not None:
                        lab = self.name+' '+lab
                    #end if
                    v = self.evaluate_channel(
                        r          = r,
                        l          = c,
                        rpow       = rpow,
                        rmin       = rmin-1e-12,
                        rret       = False,
                        with_local = with_local,
                        with_L2    = with_L2,
                        )
                    rng = r>rmin-1e-12
                    r = r[rng]
                    if metric=='r2':
                        v = r**2*v
                    elif metric is not None:
                        msg = (
                            f'invalid metric for plotting: {metric}\n'
                            'valid options are: r2'
                            )
                        raise ValueError(msg)
                    #end if
                    plt.plot(r,v,color+linestyle,label=lab)
                #end for
            #end for
        else:
            for c in channels:
                r = rin
                color = color_in
                if color is None:
                    color = self.channel_colors[c]
                #end if
                lab = c
                if self.name is not None:
                    lab = self.name+' '+lab
                #end if
                v = self.evaluate_channel(
                    r          = r,
                    l          = c,
                    rpow       = rpow,
                    rmin       = rmin-1e-12,
                    rret       = False,
                    with_local = with_local,
                    with_L2    = with_L2,
                    )
                rng = r>rmin-1e-12
                r = r[rng]
                if metric=='r2':
                    v = r**2*v
                elif metric is not None:
                    msg = (
                        f'invalid metric for plotting: {metric}\n'
                        'valid options are: r2'
                        )
                    raise ValueError(msg)
                #end if
                plt.plot(r,v,color+linestyle,label=lab)
            #end for
        #end if
        if fig:
            if title is None:
                title = f'Semilocal {self.element} PP angular channels ({self.core} core)'
            #end if
            plt.title(title)
            plt.ylabel('channels')
            plt.xlabel('r')
            plt.legend()
        #end if
        if show:
            plt.show()
        #end if
    #end def plot_channels


    def plot_positive_definite(
        self,
        r         : np.ndarray | None = None,
        *,
        show      : bool              = True,
        fig       : bool              = True,
        linestyle : str               = '-',
        rmin      : float             = 0.01,
        rmax      : float             = 5.0,
        title     : str | None        = None,
        color     : str               = 'k',
        ) -> None:
        import matplotlib.pyplot as plt
        if not self.has_L2():
            msg = 'positive definite condition only applies to L2 potentials'
            raise RuntimeError(msg)
        #end if
        if fig:
            plt.figure(tight_layout=True)
        #end if
        if r is None and self.numeric:
            r = self.r
        elif r is None:
            r = np.linspace(rmin,rmax,1000)
        #end if
        vL2 = self.evaluate_L2(r,0,rmin-1e-12)
        rng = r>rmin-1e-12
        r = r[rng]
        b = vL2*(2*r**2)
        plt.plot(r,1+b,color+linestyle,label='1+b')
        plt.plot(r,0*r,'r-')
        if fig:
            if title is None:
                title = f'L2 positive definite condition {self.element} PP ({self.core} core)'
            #end if
            plt.title(title)
            plt.ylabel('1+b > 0')
            plt.xlabel('r (Bohr)')
            plt.legend()
        #end if
        if show:
            plt.show()
        #end if
    #end def plot_positive_definite


    def plot_L2(
        self,
        *,
        show      : bool              = True,
        fig       : bool              = True,
        r         : np.ndarray | None = None,
        rmin      : float             = 0.01,
        rmax      : float             = 5.0,
        linestyle : str               = '-',
        title     : str | None        = None,
        color     : str | None        = None,
        ) -> None:
        import matplotlib.pyplot as plt
        color_in = color
        if fig:
            plt.figure(tight_layout=True)
        #end if
        if r is None and self.numeric:
            r = self.r
        elif r is None:
            r = np.linspace(rmin,rmax,1000)
        #end if
        rin=r
        vs = self.evaluate_channel(r,'s',with_local=True,rmin=rmin-1e-12)
        for c in self.l_channels[1:]:
            r = rin
            if c in self.components:
                if color_in is None:
                    color = self.channel_colors[c]
                #end if
                v = self.evaluate_channel(r,c,with_L2=False,rmin=rmin-1e-12)
                rng = r>rmin-1e-12
                r = r[rng]
                l = self.channel_indices[c]
                vL2 = (v-vs)/(l*(l+1))
                plt.plot(r,vL2,color+linestyle,label=f'(v{c}-vs)/(l(l+1))')
            #end if
        #end for
        if fig:
            plt.xlim([0,rmax])
            if title is None:
                title = f'Semilocal {self.element} PP ({self.core} core)'
            #end if
            plt.title(title)
            plt.ylabel('vL2 for channels above s')
            plt.xlabel('r')
            plt.legend()
            if show:
                plt.show()
            #end if
        #end if
    #end def plot_L2


    def plot_nonlocal_polar(
        self,
        *,
        show   : bool  = True,
        lmax   : int   = 10,
        rmin   : float = 0.01,
        rmax   : float = 2.0,
        nr     : int   = 100,
        nt     : int   = 100,
        levels : int   = 100,
        label  : str   = '',
        ) -> None:
        import matplotlib.pyplot as plt
        from scipy.special import eval_legendre as legendre

        tlabel = label
        rpow = 1

        # update rcut, if needed
        if self.rcut is None:
            self.update_rcut()
        #end if
        rc = self.rcut

        # get legendre polynomials
        th = np.linspace(0.0,2*np.pi,nt)
        cos = np.cos(th)
        sin = np.sin(th)
        Pl  = obj()
        Pli = obj()
        for li in range(lmax):
            pl_i =  (2*li+1)/(4*np.pi)*legendre(li,cos)
            Pli[li] = pl_i
            if li<len(self.l_channels):
                l = self.l_channels[li]
                Pl[l] = pl_i
            #end if
        #end for

        # set the colormap and centre the colorbar
        import matplotlib.colors as colors
        class MidNorm(colors.Normalize):
            def __init__(
                self,
                vmin     : float | None = None,
                vmax     : float | None = None,
                midpoint : float | None = None,
                *,
                clip     : bool         = False,
                ) -> None:
                self.midpoint = midpoint
                colors.Normalize.__init__(self, vmin, vmax, clip)
            #end def __init__
            def __call__(
                self,
                value : float | np.ndarray,
                clip  : bool | None = None,
                ) -> np.ma.MaskedArray:
                x, y = [self.vmin, self.midpoint, self.vmax], [0, 0.5, 1]
                return np.ma.masked_array(np.interp(value, x, y), np.isnan(value))
            #end def __call__
        #end class MidNorm

        # select a subset of the radial points
        r = None
        vl = obj()
        vnl = self.get_nonlocal()
        if self.numeric and not self.interpolatable:
            for l in vnl.keys():
                rf,vf = self.evaluate_nonlocal(l=l,rpow=rpow,rret=True)
                if r is None:
                    drf = rf[1]-rf[0]
                    dr  = rmax/nr
                    ndrf = int(np.round(np.ceil(dr/drf)))
                    dr  = drf*ndrf
                    rmax = nr*dr + 0.1*drf
                    rng = rf<rmax
                    r = rf[rng][::ndrf]
                #end if
                vl[l] = vf[rng][::ndrf]
            #end for
        else:
            msg = 'plot_polar does not yet support non-numeric potentials'
            raise NotImplementedError(msg)
        #end if

        # plot the radial potentials
        plt.figure()
        vmin = 1e99
        vmax = -1e99
        for l in self.l_channels:
            if l in vl:
                color = self.channel_colors[l]
                v = vl[l]
                plt.plot(r,v,color+'-',label='v'+l)
                vmin = min(v.min(),vmin)
                vmax = max(v.max(),vmax)
            #end if
        #end for
        plt.plot([rc,rc],[vmin,vmax],'k--',lw=2)
        plt.xlim([-0.1*rc,1.1*rc])
        plt.xlabel('r (Bohr)')
        plt.ylabel('V NL (Ha)')
        plt.title((tlabel+'  NL channels').strip())
        plt.legend()

        # function for a single polar plot
        def plot_V(V: np.ndarray, label: str) -> None:
            vmin = V.min()
            vmax = V.max()
            vm = max(np.abs(vmin),np.abs(vmax))
            vmin = -vm
            vmax = vm
            lev = np.linspace(vmin,vmax,levels)

            fig = plt.figure(tight_layout=True)
            ax = fig.add_subplot(111)
            ax.set_xlabel('x')
            ax.set_ylabel('z')
            ax.set_aspect('equal','box')
            fig.tight_layout()

            plt.xlim(lim)
            plt.ylim(lim)

            cmap = plt.cm.get_cmap('seismic')

            mid_norm = MidNorm(vmin,vmax,0.0)

            cs = ax.contourf(X,Z,V,levels=lev,cmap=cmap,
                             norm=mid_norm)
            cs.set_clim(vmin,vmax)
            plt.plot(rc*cos,rc*sin,'k--',lw=2)

            fig.colorbar(cs, ax=ax, shrink=0.9)

            plt.title((tlabel+f'  V {label}').strip())
        #end def plot_V

        # make a polar plot of each non-local component
        R,COS = np.array(np.meshgrid(r,cos,indexing='ij'))
        Z = R*COS
        R,SIN = np.array(np.meshgrid(r,sin,indexing='ij'))
        X = R*SIN
        lim = [-1.1*rc,1.1*rc]
        VSUM = None
        for l in self.l_channels:
            if l in vl:
                VL,PL = np.array(np.meshgrid(vl[l],Pl[l],indexing='ij'))
                V = VL*PL

                if VSUM is None:
                    VSUM = V.copy()
                else:
                    VSUM += V
                #end if

                plot_V(V,'NL '+l)
            #end if
        #end for

        # plot the total non-local operator
        plot_V(VSUM,'NL sum')

        # plot approximation to L2 operator, if present
        if self.has_L2():
            vL2 = self.evaluate_L2(rpow=rpow)
            vL2 = vL2[rng][::ndrf]
            VL2SUM = None
            for li in range(1,lmax):
                #print('V L2 {} of {}'.format(li,lmax))
                v = li*(li+1)*vL2
                VL,PL = np.array(np.meshgrid(v,Pli[li],indexing='ij'))
                V = VL*PL
                if VL2SUM is None:
                    VL2SUM = V.copy()
                else:
                    VL2SUM += V
                #end if
                #plot_V(V,'L2 '+str(li))
            #end for
            plot_V(VL2SUM,f'L2 sum (Lmax={lmax})')
        #end if

        if show:
            plt.show()
        #end if

    #end def plot_nonlocal_polar


    def write_qmcpack(self, filepath: Path | None = None) -> str:
        self.update_rcut(tol=1e-5,optional=True)

        channels = self.angular_channels()

        symbol        = self.element
        atomic_number = self.Zcore+self.Zval
        zval          = self.Zval
        creator       = 'Nexus'
        npots_down    = len(channels)
        l_local       = self.channel_indices[self.local]
        if l_local == -1:
            msg = f'Local channel, {self.local}, not coded.'
            raise RuntimeError(msg)
        #end if


        rmin = 1e99
        rmax = -1e99
        npts = 0
        vps = obj()
        for l in channels:
            r,v = self.numeric_channel(l,rpow=1,with_local=True,with_L2=False)
            rmin   = min(rmin,r.min())
            rmax   = max(rmax,r.max())
            npts   = len(r)
            vps[l] = v
        #end for

        header = f'''<?xml version="1.0" encoding="UTF-8"?>
<pseudo version="0.5">
  <header symbol="{symbol}" atomic-number="{atomic_number}" zval="{zval}" relativistic="unknown"
   polarized="unknown" creator="{creator}" flavor="unknown"
   core-corrections="unknown" xc-functional-type="unknown"
   xc-functional-parametrization="unknown"/>
'''

        grid = f'  <grid type="linear" units="bohr" ri="{rmin}" rf="{rmax}" npts="{npts}"/>\n'
        L2 = ''
        if self.has_component('L2'):
            dpad = '\n      '
            L2 += f'  <L2 units="hartree" format="r*V" cutoff="{self.rcut_L2}">\n'
            L2 += '    <radfunc>\n'
            L2 += '    '+grid
            L2 += '      <data>'
            r,v = self.numeric_channel('L2',rpow=1)
            n=0
            for d in v:
                if n%3==0:
                    L2 += dpad
                #end if
                L2 += f' {d:22.14e}'
                n+=1
            #end for
            L2 = L2.rstrip()+'\n'
            L2 += '      </data>\n'
            L2 += '    </radfunc>\n'
            L2 += '  </L2>\n'
        #end if
        semilocal =   f'  <semilocal units="hartree" format="r*V" npots-down="{npots_down}" npots-up="0" l-local="{l_local}">\n'
        dpad = '\n        '
        for l in self.l_channels:
            if l in vps:
                semilocal+=f'    <vps principal-n="0" l="{l}" spin="-1" cutoff="{self.rcut}" occupation="unknown">\n'
                semilocal+='      <radfunc>\n'
                semilocal+='      '+grid
                semilocal+='        <data>'
                v = vps[l]
                n=0
                for d in v:
                    if n%3==0:
                        semilocal+=dpad
                    #end if
                    semilocal+=f' {d:22.14e}'
                    n+=1
                #end for
                semilocal = semilocal.rstrip()+'\n'
                semilocal+='        </data>\n'
                semilocal+='      </radfunc>\n'
                semilocal+='    </vps>\n'
            #end if
        #end for
        semilocal+='  </semilocal>\n'
        footer = '</pseudo>\n'

        text = header+grid+L2+semilocal+footer

        if filepath is not None:
            with open (filepath, "w") as f:
                f.write(text)
        #end if
        return text
    #end def write_qmcpack


    def write_casino(self, filepath: str | Path | None = None) -> str:
        if self.has_component('L2'):
            msg = (
                'cannot write potential in CASINO format\n'
                'an L2 term is present, but this is not supported by CASINO'
                )
            raise RuntimeError(msg)
        #end if

        channels = self.angular_channels()

        name          = self.name
        symbol        = self.element
        atomic_number = self.Zcore+self.Zval
        zval          = float(self.Zval)
        l_local       = 'spdfgi'.find(self.local)

        if name is None:
            name = f'{symbol} pseudopotential converted by Nexus'
        #end if

        rmin = 1e99
        rmax = -1e99
        npts = 0
        vps = obj()
        for l in channels:
            r,v = self.numeric_channel(l,rpow=1,with_local=True,with_L2=False)
            rmin   = min(rmin,r.min())
            rmax   = max(rmax,r.max())
            npts   = len(r)
            vps[l] = v
        #end for

        header = f'''{name}
Atomic number and pseudo-charge
  {atomic_number} {zval}
Energy units (rydberg/hartree/ev):
  hartree
Angular momentum of local component (0=s,1=p,2=d..)
  {l_local}
NLRULE override (1) VMC/DMC (2) config gen (0 ==> input/default value)
  0 0
Number of grid points
  {npts}
'''

        grid = 'R(i) in atomic units\n'
        for d in r:
            grid += f'  {d:20.14e}\n'
        #end for

        channels = ''
        for l in self.l_channels:
            if l in vps:
                channels += 'r*potential (L={0}) in Ha\n'.format('spdfgi'.find(l))
                v = vps[l]
                for d in v:
                    channels += f'  {d:20.14e}\n'
                #end for
            #end if
        #end for
        text = header+grid+channels

        if filepath is not None:
            with open(filepath,'w') as fobj:
                fobj.write(text)
        #end if
        return text
    #end def write_casino

#end class SemilocalPP





class GaussianPP(SemilocalPP):
    requires_format = True
    formats = SemilocalPP.formats + ('gaussian','gamess','crystal','numhf')

    @staticmethod
    def process_float(s: str) -> float:
        return float(s.replace('D','e').replace('d','e'))
    #end def process_float

    def __init__(
        self,
        filepath : str | Path | None  = None,
        format   : str | None         = None,
        name     : str | None         = None,
        src      : SemilocalPP | None = None,
        ) -> None:
        self.basis = None
        SemilocalPP.__init__(self,filepath,format,name,src)
    #end def __init__


    # test needed for gaussian and crystal
    def read_text(
        self,
        text     : str,
        format   : str | None = None,
        filepath : str | None = None,
        ) -> None:
        lines,basis_lines = process_gaussian_text(text,format)

        format=format.lower()
        channels = []
        basis    = None
        # need lmax, element, and Zcore
        if format=='gamess':
            i=0
            name,type,Zcore,lmax = lines[i].split(); i+=1
            Zcore = int(Zcore)
            lmax  = int(lmax)
            element = pp_elem_label(name)[0]
            while i<len(lines):
                n = int(lines[i]); i+=1
                terms = []
                for j in range(n):  # noqa: B007
                    coeff,rpow,expon = lines[i].split(); i+=1
                    terms.append((float(coeff),int(rpow),float(expon)))
                #end for
                channels.append(terms)
            #end while
        elif format=='gaussian':
            i=0
            element,token = lines[i].split(); i+=1
            label,lmax,Zcore = lines[i].split(); i+=1
            lmax = int(lmax)
            Zcore = int(Zcore)
            while i<len(lines):
                i+=1 # skip comment line
                n = int(lines[i]); i+=1
                terms = []
                for j in range(n):  # noqa: B007
                    rpow,expon,coeff = lines[i].split(); i+=1
                    terms.append((float(coeff),int(rpow),float(expon)))
                #end for
                channels.append(terms)
            #end while
        elif format=='crystal':
            i = 0
            conv_atomic_number,nshells = lines[i].split(); i+=1
            if len(conv_atomic_number)==1:
                atomic_number = int(conv_atomic_number)
            else:
                atomic_number = int(conv_atomic_number[-2:])
            #end if
            element = Elements(atomic_number).symbol
            if 'input' not in lines[i].lower():
                msg = 'INPUT must be present for crystal pseudpotential read'
                raise FileFormatError(msg)
            #end if
            i+=1
            tokens = lines[i].split()
            Zval = int(float(tokens[0])); i+=1
            Zcore = atomic_number-Zval
            nterms = np.array(tokens[1:],dtype=int)
            lmax = 0
            if nterms[0]==0:
                lmax+=1
                channels.append([(0.0,2,1.0)])
                nterms = nterms[1:]
            #end if
            for nt in nterms:
                lmax += 1
                terms = []
                for n in range(nt):  # noqa: B007
                    expon,coeff,rpow = lines[i].split(); i+=1
                    terms.append((float(coeff),int(rpow)+2,float(expon)))
                #end for
                channels.append(terms)
            #end for
            lmax-=1
        elif format=='atomscf':
            #i=0
            #self.name = lines[i].strip(); i+=1
            i=1 # skip title line
            element = 'Rn' # text does not contain element (must be corrected downstream)
            lmax    = -1
            Zcore = int(lines[i].strip()); i+=1
            while i<len(lines):
                n = int(lines[i]); i+=1
                terms = []
                for j in range(n):  # noqa: B007
                    rpow,expon,coeff = lines[i].split(); i+=1
                    terms.append((float(coeff),int(rpow),float(expon)))
                #end for
                channels.append(terms)
                lmax+=1
            #end while
            # PPs in atomscf input are s,p,d,f, etc
            #  rather than, e.g. f,s-f,p-f,d-f
            #  so rearrange into form similar to f,s-f,p-f,d-f
            loc = channels.pop()
            for l in range(lmax):
                c = channels[l]
                channels[l] = c[0:len(c)-len(loc)]
            #end for
            channels = [loc] + channels
        elif format=='numhf':
            name = None
            i=0
            Zval,lmax = lines[i].split(); i+=1
            Zval = int(Zval)
            lmax = int(lmax)-1
            element = self.element
            Zcore = int(Elements(element).atomic_number)-Zval
            ns =  [int(n) for n in lines[i].split()]; i+=1
            while i<len(lines):
                for n in ns:
                    terms = []
                    for j in range(n):  # noqa: B007
                        rpow,expon,coeff = lines[i].split(); i+=1
                        terms.append((float(coeff),int(rpow),float(expon)))
                    #end for
                    channels.append(terms)
                #end for
            #end while
            # Bring local channel to front
            channels.insert(0,channels.pop())
        else:
            msg = f'ability to read file format {format} has not been implemented'
            raise NotImplementedError(msg)
        #end if

        if basis_lines is not None:
            bs = GaussianBasisSet()
            bs.read_lines(basis_lines,format)
            basis = bs.basis
        #end if

        if not Elements.is_element(element):
            if not Elements.is_element(self.element):
                msg = 'cannot identify element for pseudopotential file '+path_string(filepath)
                raise NotAnElementError(msg)
            #end if
        else:
            self.element = element
        #end if
        Zatom = Elements(element).atomic_number
        Zval = Zatom-Zcore
        if Zcore==0:
            core = None
        else:
            core = Elements(Zcore).symbol
        #end if
        self.update(
            core    = core,
            Zval    = Zval,
            Zcore   = Zcore,
            lmax    = lmax
            )
        for c in range(len(channels)):
            if c==0:
                #cname = 'loc'
                cname = self.l_channels[lmax]
                self.local = cname
            else:
                cname = self.l_channels[c-1]
            #end if
            channel = obj()
            terms = channels[c]
            for t in range(len(terms)):
                coeff,rpow,expon = terms[t]
                channel[t] = obj(coeff=coeff,rpow=rpow,expon=expon)
            #end for
            self.components[cname] = channel
        #end for
        self.basis = basis
        if len(self.components)!=self.lmax+1:
            msg = 'number of channels is not lmax+1!'
            raise RuntimeError(msg)
        #end if
    #end def read_text


    # test needed for crystal
    def write_text(
        self,
        format : str | None                          = None,
        occ    : dict[str, list[float]] | obj | None = None,
        ) -> str:
        text = ''
        format = format.lower()
        if format=='qmcpack':
            return self.write_qmcpack()
        elif format=='casino':
            return self.write_casino()
        #end if
        channel_order = [self.local]
        for c in self.l_channels:
            if c in self.components and c!=self.local:
                channel_order.append(c)
            #end if
        #end for
        basis = self.basis
        if basis is not None:
            bs = GaussianBasisSet()
            bs.basis = basis
            basis = bs
        #end if
        if format=='gamess':
            if basis is not None:
                text += f'{self.element} {self.Zcore+self.Zval} 0. 0. 0.\n'
                text += basis.write_text(format)
                text += '\n'
            #end if
            text += f'{self.element}-PP GEN {self.Zcore} {self.lmax}\n'
            for c in channel_order:
                channel = self.components[c]
                text += f'{len(channel)}\n'
                for i in sorted(channel.keys()):
                    g = channel[i]
                    text += f'{g.coeff:12.8f} {g.rpow} {g.expon:12.8f}\n'
                #end for
            #end for
            text += '\n'
        elif format=='gaussian':
            if basis is not None:
                text += f'{self.element} 0\n'
                text += basis.write_text(format)
                text += '\n'
            #end if
            text += f'{self.element} 0\n'
            text += f'{self.element}_PP {self.lmax} {self.Zcore}\n'
            for c in channel_order:
                channel = self.components[c]
                text += f'{c} channel\n'
                text += f'{len(channel)}\n'
                for i in sorted(channel.keys()):
                    g = channel[i]
                    text += f'{g.rpow} {g.expon:12.8f} {g.coeff:12.8f}\n'
                #end for
            #end for
            text += '\n'
        elif format=='crystal':
            if basis is not None:
                conv_atomic_number = 200 + Elements(self.element).atomic_number
                text+=f'{conv_atomic_number} {basis.size()}\n'
                btext = basis.write_text(format,occ=occ)
            else:
                btext = ''
            #end if
            text += 'INPUT\n'
            tline = f'{int(self.Zval)}'
            channels = []
            cloc = self.components[channel_order[0]]
            if len(cloc)==1 and abs(cloc[0].coeff)<1e-8:
                tline += ' 0'
            else:
                tline += f' {len(cloc)}'
                channels.append(cloc)
            #end if
            ccount = 1
            for c in channel_order[1:]:
                channel = self.components[c]
                tline += f' {len(channel)}'
                channels.append(channel)
                ccount += 1
            #end for
            for i in range(6-ccount): # crystal14 goes up to g (hence the 6)  # noqa: B007
                tline += ' 0'
            #end for
            text += tline+'\n'
            for channel in channels:
                for i in sorted(channel.keys()):
                    g = channel[i]
                    text += f'{g.expon} {g.coeff} {g.rpow-2}\n'
                #end for
            #end for
            text += btext
        elif format=='atomscf':
            text += f'{self.element} core potential\n'
            text += f'{self.Zcore}\n'
            local_channel = self.components[self.local]
            for c in self.l_channels:
                if c in self.components:
                    channel = self.components[c]
                    if c!=self.local:
                        text += f'{len(channel)+len(local_channel)}\n'
                    else:
                        text += f'{len(channel)}\n'
                    #end if
                    for i in sorted(channel.keys()):
                        g = channel[i]
                        text += f'{g.rpow} {g.expon:12.8f} {g.coeff:12.8f}\n'
                    #end for
                    if c!=self.local:
                        channel = local_channel
                        for i in sorted(channel.keys()):
                            g = channel[i]
                            text += f'{g.rpow} {g.expon:12.8f} {g.coeff:12.8f}\n'
                        #end for
                    #end if
                #end if
            #end for
            text += '\n'
        elif format=='numhf':
            channel_order = self.l_channels[:self.lmax+1]
            text += f'{self.Zval} {len(self.components)}\n'
            for c in channel_order:
                text += f'{len(self.components[c])} '
            #end for
            text = text[:-1]+'\n'
            for c in channel_order:
                comp = self.components[c]
                for i in sorted(comp.keys()):
                    g = comp[i]
                    text += f'{g.rpow} {g.expon:12.8f} {g.coeff:12.8f}\n'
                #end for
            #end for
        else:
            msg = f'ability to write file format {format} has not been implemented'
            raise NotImplementedError(msg)
        #end if
        return text
    #end def write_text


    # test needed
    def get_basis(self) -> GaussianBasisSet | None:
        bs = None
        if self.basis is not None:
            bs = GaussianBasisSet()
            bs.basis = deepcopy(self.basis)
        #end if
        return bs
    #end def get_basis


    def set_basis(self, bs: GaussianBasisSet) -> None:
        self.basis = bs.basis
    #end def set_basis


    # test needed
    def uncontract(self) -> None:
        if self.basis is not None:
            bs = GaussianBasisSet()
            bs.basis = deepcopy(self.basis)
            bs.uncontract()
            self.basis = bs.basis
        #end if
    #end def uncontract


    # test needed
    def write_basis(
        self,
        filepath : str | Path | None = None,
        format   : str | None        = None,
        ) -> str | None:
        basis = self.get_basis()
        text = ''
        if basis is not None:
            if format=='gamess':
                text += f'{self.element} {self.Zcore+self.Zval} 0. 0. 0.\n'
                text += basis.write_text(format)
                text += '\n'
            elif format=='gaussian':
                text += f'{self.element} 0\n'
                text += basis.write_text(format)
                text += '\n'
            else:
                msg = f'ability to write basis for file format {format} has not been implemented'
                raise NotImplementedError(msg)
            #end if
        #end if
        if filepath is not None:
            with open(filepath,'w') as fobj:
                fobj.write(text)
        #end if
        return text
    #end def write_basis


    def evaluate_comp_rV(
        self,
        r     : np.ndarray | None,
        l     : str,
        vcomp : obj,
        ) -> np.ndarray:
        r = np.array(r)
        v = np.zeros(r.shape)
        if l==self.local or l is None:
            v += -self.Zval
        #end if
        for g in vcomp.values():
            if g.rpow==1:
                v += g.coeff * np.exp(-g.expon*r**2)
            else:
                v += g.coeff * r**(g.rpow-1) * np.exp(-g.expon*r**2)
            #end if
        #end for
        return v
    #end def evaluate_comp_rV


    # test needed
    def ppconvert(
        self,
        outfile : str,
        ref     : str,
        extra   : str | None = None,
        ) -> None:
        of = outfile.lower()
        if of.endswith('.xml'):
            opts = '--xml'
        elif of.endswith('.upf'):
            opts = '--log_grid --upf'
        else:
            msg = (
                f'output file format unrecognized for {outfile}\n'
                'valid extensions are .xml and .upf'
                )
            raise ValueError(msg)
        #end if
        tmpfile = 'tmp.gamess'
        self.write(tmpfile,'gamess')
        if extra is not None:
            command = f'ppconvert --gamess_pot {tmpfile} --s_ref "{ref}" --p_ref "{ref}" --d_ref "{ref}" {extra} {opts} {outfile}'
        else:
            command = f'ppconvert --gamess_pot {tmpfile} --s_ref "{ref}" --p_ref "{ref}" --d_ref "{ref}" {opts} {outfile}'
        execute(command,verbose=True)
        os.system('rm '+tmpfile)
    #end def ppconvert


    # test needed
    def append_to_component(
        self,
        l     : int,
        coeff : float,
        expon : float,
        rpow  : int,
        ) -> None:
        '''
        This function is used to append a term to a Gaussian ECP component.
        l: the angular ccomponent that the Gaussian term will be appended to
        coeff, expon, rpow: the coefficient, exponent, and r-power of the Gaussian term
        '''
        if l>self.lmax:
            msg = f'component {l} not present in PP.'
            raise KeyError(msg)
        #end if
        chan_labels = ['s','p','d','f','g','h','i','j']
        comp = self.components[chan_labels[l]]
        comp[len(comp)] = obj(coeff=coeff,expon=expon,rpow=rpow)
    #end def append_to_component


    # test needed
    def scale_component(self, l: int, scale: float) -> None:
        '''
        This function is used to scale a Gaussian ECP component by a factor.
        l: the angular component that is scaled.
        scale: the scaling factor
        '''
        if l>self.lmax:
            msg = f'component {l} not present in PP.'
            raise KeyError(msg)
        #end if
        chan_labels = ['s','p','d','f','g','h','i','j']
        for term in self.components[chan_labels[l]].values():
            term.coeff*=scale
        #end for
    #end def scale_component


    # test needed
    def simplify(self) -> None:
        '''This function simplifies the Gaussian ECP.

        The simplificactions are as follows:

        1. Remove all terms with coefficients that are equal to zero -- unless only one term exists.
        2. Within each component, look for terms that have matching exponents and r-powers, if any are
           present, then sum their coefficicents to make a single term. If the coefficients sum to
           zero, then remove the terms (unless that leaves the component empty)
        '''
        dec=16
        # Remove terms with coefficients equivalent to zero
        #chan_labels = ['s','p','d','f','g','h','i','k']
        chan_labels = list(self.l_channels)
        remove = []
        for l in np.arange(self.lmax+1):
            comp_l = self.components[chan_labels[l]]
            for term_idx,k in enumerate(comp_l.keys()): # TODO: Is this enumerate needed?
                term = comp_l[term_idx]
                if abs(term.coeff)<1e-12 and len(comp_l)>1:
                    remove.append((chan_labels[l],term_idx))
                #end if
            #end for
        #end for
        for r in remove:
            self.components[r[0]].pop(r[1])
        #end for
        comps = deepcopy(self.components)
        for l in np.arange(self.lmax+1):
            comps[chan_labels[l]] = obj()
            cl = self.components[chan_labels[l]]
            for k in cl.keys():
                comp_l = comps[chan_labels[l]]
                comp_l[len(comp_l)] = cl[k]
            #end for
        #end for
        self.components = deepcopy(comps)
        comps = deepcopy(self.components)
        for l in np.arange(self.lmax+1):
            terms = []
            comps[chan_labels[l]] = obj()
            cl = self.components[chan_labels[l]]
            for k in cl.keys():
                term = cl[k]
                terms.append([term[k] for k in sorted(term.keys())])
            #end for
            terms = np.array(terms)
            like_terms = []
            if len(terms)>1:
                rpows  = terms[:,2]
                expons = terms[:,1]
                coeffs = terms[:,0]
                for ex_idx,ex in enumerate(expons.round(decimals=dec)):
                    if any(ex_idx in subl for subl in like_terms):
                        continue
                    #end if
                    match = np.argwhere(expons.round(decimals=dec)==ex)
                    if len(match)>1:
                        match = match.flatten()
                        unique_pows = np.unique(rpows[match].round(decimals=dec))
                        if len(unique_pows)==1:
                            like_terms.append(match.tolist())
                        else:
                            for uv in unique_pows:
                                uv_count = rpows[match].round(decimals=dec).tolist().count(uv)
                                if uv_count>1:
                                    m = match[rpows[match].round(decimals=dec)==uv][0]
                                    if any(m in subl for subl in like_terms):
                                        continue
                                    else:
                                        like_terms.append(match[rpows[match].round(decimals=dec)==uv].tolist())
                                    #end if
                                #end if
                            #end for
                        #end if
                    #end if
                #end for
            #end if
            # update comps
            comps[chan_labels[l]] = obj()
            added = []
            comp_l = self.components[chan_labels[l]]
            for term_idx,k in enumerate(comp_l.keys()):
                term = comp_l[k]
                if any(term_idx in subl for subl in like_terms):
                    if term_idx in added:
                        continue
                    else:
                        for mlist in like_terms:
                            if term_idx in mlist and term_idx not in added:
                                coeff = 0.0
                                mod_term = deepcopy(term)
                                for ti in mlist:
                                    coeff += self.components[chan_labels[l]][ti].coeff
                                #end for
                                if abs(coeff)>1e-12:
                                    mod_term.coeff = coeff
                                    cl = comps[chan_labels[l]]
                                    cl[len(cl)] = mod_term
                                #end if
                                added.extend(mlist)
                            #end if
                        #end for
                    #end if
                else:
                    cl = comps[chan_labels[l]]
                    cl[len(cl)] = term
                    added.append(term_idx)
                #end if
            #end for
            if len(comps[chan_labels[l]])==0:
                # All terms cancelled. Add placeholder
                plcehldr = deepcopy(self.components['s'][0])
                plcehldr.coeff = 0.0
                plcehldr.rpow = 2
                plcehldr.expon = 1.0
                cl = comps[chan_labels[l]]
                cl[len(cl)] = plcehldr
        #end for
        self.components = deepcopy(comps)
    #end def simplify


    # test needed
    def is_truncated_L2(self) -> bool:
        '''
        Determine if the Gaussian ECP's channels follow an L2 relationship.
        '''
        # CHECK IF THIS WORKS FOR lmax=1 !!!!!!
        # Only checked for lmax=2 and higher
        p1 = deepcopy(self)
        p1.simplify()
        p2 = deepcopy(self)
        p2.transform_to_truncated_L2(keep='s p',lmax=p2.lmax)
        p2.simplify()
        return object_eq(p2,p1)
    #end def is_truncated_L2


    # test needed
    def get_unboundedness(
        self,
        db  : float,
        dbs : float,
        ) -> float:
        '''
        This function quantifies how unbounded a truncated L2 potential is.
        This is done by constructing a function that corrects VL2 in the unbounded region.
        Then integrating the difference between VL2 and the correcting function.
        '''
        if not self.is_truncated_L2():
            msg = 'The PP must be in the truncated L2 form.'
            raise RuntimeError(msg)
        #end if
        import math
        def poly(
            x : float | np.ndarray,
            c : list[float] | tuple[float, ...] | np.ndarray,
            ) -> float | np.ndarray:
            val=0
            for ci,cv in enumerate(c):
                val+=cv*x**ci
            return val
        #end def
        def Rs(
            x  : float,
            dx : float,
            s  : float,
            c  : list[float] | tuple[float, ...] | np.ndarray,
            ) -> float:
            if x+1-s<-dx:
                return 0-(1-s)
            elif x+1-s>dx:
                return x
            else:
                return poly(x+1-s,c)-(1-s)
        #end def
        A=[]
        for i in range(8):
            row=[]
            for j in range(8):
                if i<4:
                    if j-i<0:
                        dcoeff=0
                        dpower=0
                    else:
                        dcoeff=math.factorial(j)/math.factorial(j-i)
                        dpower=j-i
                    #end if
                    row.append(dcoeff*db**dpower)
                else:
                    if j-(i-4)<0:
                        dcoeff=0
                        dpower=0
                    else:
                        dcoeff=math.factorial(j)/math.factorial(j-(i-4))
                        dpower=j-(i-4)
                    #end if
                    row.append(dcoeff*(-db)**dpower)
                #end if
            #end for
            A.append(row)
        #end for

        A = np.array(A)
        b = np.array([db,1]+[0]*6)
        c = np.linalg.inv(A).dot(b)

        ng=3000
        gmin=0.02
        gmax=0.85
        r = np.linspace( gmin, gmax, ng )


        # PP
        v = []
        for l in ['s','p']:
            vtmp = []
            for ri in r:
                vtmp.append(self.evaluate_component(r=ri,l=l))
            #for
            v.append(vtmp)
        #for
        v=np.array(v)

        # 2*r^2*VL2
        if self.lmax>1:
            f = r*r*(v[1]-v[0])
        elif self.lmax==1:
            f = -r*r*v[0]
        else:
            msg = 'Not sure what to do with fully local potential.'
            raise RuntimeError(msg)
        #end if

        # 2*r^2*V'L2
        fp = [Rs(fr,db,dbs,c) for fr in f]

        unboundedness = 0
        for fi,fx in enumerate(f):
            unboundedness+=(fp[fi]-fx)*(gmax-gmin)/ng
        #end for

        return unboundedness
    #end def get_unboundedness


    # test needed
    def make_L2_bounded(
        self,
        db    : float,
        dbs   : float,
        exps0 : list[float] | tuple[float, ...] | np.ndarray | None = None,
        *,
        plot  : bool                                                = False,
        ) -> None:
        '''
        For a truncated L2 potential, this function constructs a correction to VL2 in the unbounded region.
        Then the correction is fit to a set of Gaussian primitives that are provided in the array 'exps0'.
        The fitted Gaussian primitives are then appended to the ECP, resulting in a bounded truncated L2 potential.
        '''
        if not self.is_truncated_L2():
            msg = 'The PP must be in the truncated L2 form.'
            raise RuntimeError(msg)
        #end if
        if exps0 is None:
            msg = 'Please provide a set of exponents to be used for correction.'
            raise ValueError(msg)
        import math
        def poly(
            x : float | np.ndarray,
            c : list[float] | tuple[float, ...] | np.ndarray,
            ) -> float | np.ndarray:
            val=0
            for ci,cv in enumerate(c):
                val+=cv*x**ci
            return val
        #end def
        def Rs(
            x  : float,
            dx : float,
            s  : float,
            c  : list[float] | tuple[float, ...] | np.ndarray,
            ) -> float:
            if x+1-s<-dx:
                return 0-(1-s)
            elif x+1-s>dx:
                return x
            else:
                return poly(x+1-s,c)-(1-s)
        #end def
        class fitClass:

            def __init__(self) -> None:
                pass
            def gauss_correction(
                self,
                x  : np.ndarray,
                c1 : float,
                c2 : float,
                c3 : float,
                ) -> np.ndarray:
                val = 0
                for ci,c in enumerate([c1,c2,c3]):
                    val+=x**2.*c*np.exp(-self.exps[ci]*x**2.)
                #end for
                return val
            #end def
            def gauss_correction_2_param(
                self,
                x  : np.ndarray,
                c1 : float,
                c2 : float,
                ) -> np.ndarray:
                val = 0
                for ci,c in enumerate([c1,c2]):
                    val+=x**2.*c*np.exp(-self.exps[ci]*x**2.)
                #end for
                return val
            #end def
            def gauss_correction_1_param(
                self,
                x  : np.ndarray,
                c1 : float,
                ) -> np.ndarray:
                val = 0
                for ci,c in enumerate([c1]):
                    val+=x**2.*c*np.exp(-self.exps[ci]*x**2.)
                #end for
                return val
            #end def

        #end class

        A=[]
        for i in range(8):
            row=[]
            for j in range(8):
                if i<4:
                    if j-i<0:
                        dcoeff=0
                        dpower=0
                    else:
                        dcoeff=math.factorial(j)/math.factorial(j-i)
                        dpower=j-i
                    #end if
                    row.append(dcoeff*db**dpower)
                else:
                    if j-(i-4)<0:
                        dcoeff=0
                        dpower=0
                    else:
                        dcoeff=math.factorial(j)/math.factorial(j-(i-4))
                        dpower=j-(i-4)
                    #end if
                    row.append(dcoeff*(-db)**dpower)
                #end if
            #end for
            A.append(row)
        #end for

        A = np.array(A)
        b = np.array([db,1]+[0]*6)
        c = np.linalg.inv(A).dot(b)

        ng=3000
        gmin=0.02
        gmax=0.85
        r = np.linspace( gmin, gmax, ng )


        # PP
        v = []
        for l in ['s','p']:
            vtmp = []
            for ri in r:
                vtmp.append(self.evaluate_component(r=ri,l=l))
            #for
            v.append(vtmp)
        #for
        v=np.array(v)

        # 2*r^2*VL2
        if self.lmax>1:
            f = r*r*(v[1]-v[0])
        elif self.lmax==1:
            f = -r*r*v[0]
        else:
            msg = 'Not sure what to do with fully local potential.'
            raise RuntimeError(msg)
        #end if

        # 2*r^2*V'L2
        fp = [Rs(fr,db,dbs,c) for fr in f]

        unboundedness = 0
        for fi,fx in enumerate(f):
            unboundedness+=(fp[fi]-fx)*(gmax-gmin)/ng
        #end for
        #print('\npseudopotential undoundedness: ',undoundedness)
        from scipy.optimize import curve_fit

        fit_instance = fitClass()
        fit_instance.exps=exps0
        if len(exps0)==1:
            popt, pcov = curve_fit(fit_instance.gauss_correction_1_param, r, f-fp)
        elif len(exps0)==2:
            popt, pcov = curve_fit(fit_instance.gauss_correction_2_param, r, f-fp)
        elif len(exps0)==3:
            popt, pcov = curve_fit(fit_instance.gauss_correction, r, f-fp)
        else:
            msg = 'Number of correction primitives not coded.'
            raise NotImplementedError(msg)
        #end if

        if plot:
            import matplotlib.pyplot as plt

            plt.plot(r, fp, 'g-', label='fp')

            plt.xlabel('r (bohr)')
            plt.ylabel('$2r^2v_{L^2}$')

            if len(exps0)==1:
                plt.plot(r, f-fit_instance.gauss_correction_1_param(r, *popt), 'r-',label='f-corr')
            elif len(exps0)==2:
                plt.plot(r, f-fit_instance.gauss_correction_2_param(r, *popt), 'r-',label='f-corr')
            elif len(exps0)==3:
                plt.plot(r, f-fit_instance.gauss_correction(r, *popt), 'r-',label='f-corr')
            #end if

            plt.plot(r, f, 'b-',label='f')
            plt.plot(r, [-1]*len(r), 'k-',label=None)
            plt.legend()
            plt.show()
        #end if
        for expon_idx,expon in enumerate(exps0):
            cs = self.components.s
            cs[len(cs)] = obj(coeff=1.0*popt[expon_idx],expon=expon,rpow=2)
        #end if
        self.transform_to_truncated_L2(keep='s p',lmax=self.lmax)
        self.simplify()

    #end def make_L2_bounded


    # test needed
    def transform_to_truncated_L2(
        self,
        keep    : str | None        = None,
        lmax    : int | None        = None,
        outfile : str | Path | None = None,
        *,
        inplace : bool              = True,
        ) -> None:
        '''
        This function transforms a Gaussian ECP into a truncated L2 form, i.e., a form
        for which all channels follow an L2 relationship. For a semi-local ECP, this
        transformation can have a significant negative impact on transferability. For
        an ECP that is already in a trucnated L2 form, the transformation has no affect.
        '''
        ##############################################################################
        # WARNING: ONLY PERFORM THIS TRANSFORMATION IF YOU KNOW WHAT YOU ARE DOING.
        #          TRANSFERABILITY IS GENERALLY REDUCED SEVERELY AFTER TRANSFORM.
        ##############################################################################
        comps = list(self.components.keys())
        if keep is None or lmax is None:
            msg = "parameters 'keep' and 'lmax' must be specified."
            raise ValueError(msg)
        #end if
        chan_labels = ['s','p','d','f','g','h','i','j']
        keep_chans = keep.split()
        # Are the labels recognized?
        if keep_chans[0] not in chan_labels or keep_chans[1] not in chan_labels:
            msg = 'Requested channel to keep is not recognized'
            raise ValueError(msg)
        #end if
        # Does the original potential contain the requested channels?
        if keep_chans[0] not in comps or keep_chans[1] not in comps:
            msg = 'Cannot keep channel that is not already present'
            raise ValueError(msg)
        #end if
        ## Are the requested 'keep' channels different?
        if chan_labels.index(keep_chans[0]) == chan_labels.index(keep_chans[1]):
            msg = 'The two channels must be different.'
            raise ValueError(msg)
        #end if
        keep_l_vals = []
        keep_l_vals.append(chan_labels.index(keep_chans[0]))
        keep_l_vals.append(chan_labels.index(keep_chans[1]))
        keep_l_vals.sort()
        # Is one of the channels the local channel?
        if keep_l_vals[0]==self.lmax or keep_l_vals[1]==self.lmax:
            keep_local=True
        else:
            keep_local=False
        #end if
        old_lmax = self.lmax
        old_local = self.local
        self.lmax  = lmax
        self.local = chan_labels[lmax]
        if not keep_local:

            lm = keep_l_vals[0]
            ln = keep_l_vals[1]

            self.components[chan_labels[lmax]] = self.components[old_local]
            fctr = lm*(lm+1)-lmax*(lmax+1)
            fctr = float(fctr)/(lm*(lm+1)-ln*(ln+1))
            for term in self.components[chan_labels[ln]]:
                self.append_to_component(lmax,fctr*term.coeff,term.expon,term.rpow)
            #end for
            fctr = lmax*(lmax+1)-ln*(ln+1)
            fctr = float(fctr)/(lm*(lm+1)-ln*(ln+1))
            for term in self.components[chan_labels[lm]]:
                self.append_to_component(lmax,fctr*term.coeff,term.expon,term.rpow)
            #end for

            vm_comp = deepcopy(self.components[chan_labels[lm]])
            vn_comp = deepcopy(self.components[chan_labels[ln]])
            for l in np.arange(lmax):
                fctr = l*(l+1)-lmax*(lmax+1)
                fctr = float(fctr)/(lm*(lm+1)-ln*(ln+1))
                self.components[chan_labels[l]] = obj()
                for term in vm_comp:
                    self.append_to_component(l,coeff=fctr*term.coeff,expon=term.expon,rpow=term.rpow)
                #end for
                for term in vn_comp:
                    self.append_to_component(l,coeff=-fctr*term.coeff,expon=term.expon,rpow=term.rpow)
                #end for
            #end for

        else:

            lloc = keep_l_vals[1]
            lm = keep_l_vals[0]

            fctr = lmax*(lmax+1)-lloc*(lloc+1)
            fctr = float(fctr)/(lm*(lm+1)-lloc*(lloc+1))
            self.components[chan_labels[lmax]] = self.components[chan_labels[lloc]]
            for term in self.components[chan_labels[lm]]:
                self.append_to_component(lmax,fctr*term.coeff,term.expon,term.rpow)
            #end for

            vm_comp = deepcopy(self.components[chan_labels[lm]])
            for l in np.arange(lmax):
                fctr = l*(l+1)-lmax*(lmax+1)
                fctr = float(fctr)/(lm*(lm+1)-lloc*(lloc+1))
                self.components[chan_labels[l]] = obj()
                for k in vm_comp.keys():
                    term = vm_comp[k]
                    self.append_to_component(l,coeff=fctr*term.coeff,expon=term.expon,rpow=term.rpow)
                #end for
            #end for

        #end if

        self.simplify()

    #end def transform_to_truncated_L2
#end class GaussianPP





class QmcpackPP(SemilocalPP):
    requires_format = False
    numeric         = True
    interpolatable  = False

    def read(self, filepath: Path, format: str | None = None) -> None:
        if not os.path.exists(filepath):
            msg = f'cannot read {filepath}, file does not exist'
            raise FileNotFoundError(msg)
        #end if

        x = readxml(filepath,contract_names=True)
        x.convert_numeric()
        x.condense()
        x.remove_hidden()
        pp = x.pseudo

        h = pp.header
        self.element = h.symbol
        self.Zval    = h.zval
        self.Zcore   = h.atomic_number-h.zval
        if self.Zcore==0:
            self.core = '0'
        else:
            self.core = Elements(self.Zcore).symbol
        #end if

        g = pp.grid
        if g.type=='linear':
            self.rmin = g.ri
            self.rmax = g.rf
            self.r = np.linspace(g.ri,g.rf,g.npts)
        else:
            msg = 'functionality for '+g.type+' grids has not yet been implemented'
            raise NotImplementedError(msg)
        #end if
        if 'l2' in pp:
            l2 = pp.l2
            if l2.format!='r*V':
                msg = (
                    f'unrecognized potential format: {l2.format}\n'
                    'the only supported format is r*V'
                    )
                raise ValueError(msg)
            #end if
            if isinstance(l2.radfunc.data,str):
                # fix edge case: no spaces between written floats
                text = l2.radfunc.data
                text = re.sub(r'(?<!e)-', ' -', text)
                l2.radfunc.data = np.array(text.split(),dtype=float)
            self.components.L2 = l2.radfunc.data.copy()
        #end if
        sl = pp.semilocal
        if sl.format!='r*V':
            msg = (
                f'unrecognized potential format: {l2.format}\n'
                'the only supported format is r*V'
                )
            raise ValueError(msg)
        #end if
        lloc = self.l_channels[sl.l_local]
        self.local = lloc
        vps = sl.vps
        if not isinstance(vps,list):
            vps = [vps]
        #end if
        self.lmax = len(vps)-1
        for vp in vps:
            self.components[vp.l] = vp.radfunc.data.copy()
        #end for
        for l in self.angular_channels():
            if l!=self.local:
                self.components[l] -= self.components[self.local]
            #end if
        #end for
    #end def read


    def evaluate_comp_rV(
        self,
        r     : np.ndarray | None,
        l     : str,
        vcomp : np.ndarray,
        ) -> np.ndarray:
        if r is not None:
            if len(r)==len(self.r) and abs( (r[1:]-self.r[1:])/self.r[1:] ).max()<1e-6:
                r = self.r
            else:
                msg = (
                    'ability to interpolate at arbitrary r has not been implemented\n'
                    'calling evaluate_channel() without specifying r will return the potential on a default grid'
                    )
                raise ValueError(msg)
            #end if
        else:
            r = self.r
        #end if
        v = vcomp.copy()
        return v
    #end def evaluate_comp_rV


    def v_at_zero(self, l: str) -> float:
        #r = self.r
        #v = self.get_component(l)/r
        #vz = (v[1]*r[2]**2-v[2]*r[1]**2)/(r[2]**2-r[1]**2)
        r = self.r[1:3]
        v = self.get_component(l)[1:3]/r
        vz = (v[0]*r[1]**2-v[1]*r[0]**2)/(r[1]**2-r[0]**2)
        return vz
    #end def v_at_zero
#end class QmcpackPP




class CasinoPP(SemilocalPP):
    requires_format = False
    numeric         = True
    interpolatable  = False

    unitmap = MappingProxyType(dict(rydberg='Ry',hartree='Ha',ev='eV'))

    def read(self, filepath: Path, format: str | None = None) -> None:
        filepath = path_string(filepath)
        if not os.path.exists(filepath):
            msg = f'cannot read {filepath}, file does not exist'
            raise FileNotFoundError(msg)
        #end if
        # open the file
        file = TextFile(filepath)
        # read scalar values at the top
        Zatom,Z = file.readtokensf('Atomic number and pseudo-charge',int,float)
        if Zatom > Elements.num_elements():
            msg = 'element {0} is not in the periodic table'
            raise NotAnElementError(msg)
        #end if
        element = Elements(Zatom).symbol
        units = file.readtokensf('Energy units',str)
        if units not in self.unitmap:
            msg = f'units {units} unrecognized from casino PP file {filepath}'
            raise FileFormatError(msg)
        #end if
        lloc = file.readtokensf('Angular momentum of local component',int)
        lloc = self.l_channels[lloc]
        ngrid = file.readtokensf('Number of grid points',int)
        # read the radial grid
        file.seek('R(i)',1)
        file.readline()
        r = np.empty((ngrid,),dtype=float)
        for ir in range(ngrid):
            r[ir] = float(file.readline())
        #end for
        # read each channel, convert to hartree units
        lmax  = -1
        lvals = []
        lpots = []
        while(file.seek('pot',1)!=-1):
            lmax += 1
            potline = file.readline() # read the r*potential line
            eqloc = potline.find('=')
            if eqloc==-1:
                msg = f'"=" not found in potential line\nline: {potline}'
                raise FileFormatError(msg)
            #end if
            l = self.l_channels[int(potline[eqloc+1])] # get the l value
            lvals.append(l)
            v = np.empty((ngrid,),dtype=float)
            for ir in range(ngrid):
                v[ir] = float(file.readline())
            #end for
            lpots.append(convert(v,self.unitmap[units],'Ha'))
        #end while
        file.close()
        # fill in SemilocalPP class data obtained from read
        self.element = element
        self.Zval    = int(Z)
        self.Zcore   = Zatom-self.Zval
        if self.Zcore==0:
            self.core = '0'
        else:
            self.core = Elements(self.Zcore).symbol
        #end if
        self.lmax  = lmax
        self.local = lloc
        self.r     = r
        for i in range(len(lpots)):
            self.components[lvals[i]] = lpots[i]
        #end for
        for l in self.angular_channels():
            if l!=self.local:
                self.components[l] -= self.components[self.local]
            #end if
        #end for
    #end def read_file


    def evaluate_comp_rV(
        self,
        r     : np.ndarray | None,
        l     : str,
        vcomp : np.ndarray,
        ) -> np.ndarray:
        if r is not None:
            if len(r)==len(self.r) and abs( (r[1:]-self.r[1:])/self.r[1:] ).max()<1e-6:
                r = self.r
            else:
                msg = (
                    'ability to interpolate at arbitrary r has not been implemented\n'
                    'calling evaluate_channel() without specifying r will return the potential on a default grid'
                    )
                raise NotAnElementError(msg)
            #end if
        else:
            r = self.r
        #end if
        v = vcomp.copy()
        return v
    #end def evaluate_comp_rV

#end class CasinoPP
