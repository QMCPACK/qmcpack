##################################################################
##  (c) Copyright 2015-  by Jaron T. Krogel                     ##
##################################################################


from __future__ import annotations

import os
from copy import deepcopy
from pathlib import Path
from types import MappingProxyType
import numpy as np
from .periodic_table import Elements

type PrimSel  = int | list[int] | tuple[int, ...] | np.ndarray
type Channels = list[str] | tuple[str, ...] | set[str]
type Num      = int | float | np.int64 | np.float64
type Int      = int | np.int64
type Occ      = dict[str, list[Num]] | obj | None
type KeepMap  = dict[str, int] | obj
from .developer import DevBase, obj, nxs_print, NexusError
from .fileio import TextFile
from .utilities import path_string, to_str

type ProcessGauRet = (
    list[str]
    | tuple[bool | list[str] | np.ndarray | None, list[str] | Elements | None]
    | None
    )



# container class for available basis set files
class BasisSets(DevBase):
    def __init__(self, *basissets: list[BasisFile | Path]) -> None:
        if len(basissets)==1 and isinstance(basissets[0],list):
            basissets = basissets[0]
        #end if
        bsfiles = []
        bss     = []
        msg = ""
        for bs in basissets:
            if isinstance(bs,BasisFile):
                bss.append(bs)
            elif isinstance(bs,(str, Path)):
                bsfiles.append(bs)
            else:
                msg += 'expected BasisFile type or filepath, got '+str(type(bs))+"\n"
            #end if
        #end for
        if len(msg) > 0:
            msg = (
                'cannot create Basissets object\n'
                f'{msg}'
                )
            raise TypeError(msg)
        #end if

        if len(bss)>0:
            self.addbs(bss)
        #end if
        if len(bsfiles)>0:
            self.readbs(bsfiles)
        #end if
    #end def __init__


    def addbs(self, *basissets: list[BasisFile | Path]) -> None:
        if len(basissets)==1 and isinstance(basissets[0],list):
            basissets = basissets[0]
        #end if
        for bs in basissets:
            self[bs.filename] = bs
        #end for
    #end def addbs


    def readbs(self, *bsfiles: list[BasisFile | Path]) -> None:
        if len(bsfiles)==1 and isinstance(bsfiles[0],list):
            bsfiles = bsfiles[0]
        #end if
        bss = []
        nxs_print('')
        nxs_print('  Basissets')
        for filepath in bsfiles:
            filepath_str = str(filepath)
            nxs_print('    reading basis: '+filepath_str)
            ext = filepath_str.split('.')[-1].lower()
            if ext=='gms_bas' or ext=='bas':
                bs = gamessBasisFile(filepath_str)
            else:
                bs = BasisFile(filepath_str)
            #end if
            bss.append(bs)
        #end for
        nxs_print('')
        self.addbs(bss)
    #end def readbs


    # test needed
    def bases_by_atom(self, *bsfiles: str) -> obj:
        bss = obj()
        for bsfile in bsfiles:
            if bsfile in self:
                bs = self[bsfile]
                bss[bs.element_label] = bs
            else:
                msg = (
                    'basis file not found\n'
                    f'missing file: {bsfile}'
                    )
                raise FileNotFoundError(msg)
            #end if
        #end for
        return bss
    #end def bases_by_atom
#end class BasisSets


class BasisFile(DevBase):
    def __init__(self, filepath: str | Path | None = None) -> None:
        self.element       = None
        self.element_label = None
        self.filename      = None
        self.location      = None
        if filepath is not None:
            filepath = path_string(filepath)
            self.filename = os.path.basename(filepath)
            self.location = os.path.realpath(filepath)
            elem_label = self.filename.split('.')[0]
            is_elem, elem = Elements.is_element(elem_label, return_element=True)
            if not is_elem:
                msg = (
                    f'cannot determine element for basis file: {filepath}\n'
                    'basis file names must be prefixed by an atomic symbol or label\n'
                    '(e.g. Si, Si1, etc)'
                    )
                raise RuntimeError(msg)
            #end if
            self.element = elem.symbol
            self.element_label = elem_label
        #end if
    #end def __init__
    def cleaned_text(self) -> str | None:
        raise NotImplementedError
    #end def cleaned_text
#end class BasisFile


class gaussBasisFile(BasisFile):
    angular_terms = 'spdfghiklmn'
    def __init__(self, filepath: str | Path | None = None) -> None:
        BasisFile.__init__(self,filepath)
        self.text = None
        if filepath is not None:
            self.read(filepath)
        #end if
    #end def __init__

    def cleaned_text(self) -> str | None:
        if self.text is None:
            msg = (
                'text requested prior to read\n'
                f'file: {self.location}'
                )
            raise NexusError(msg)
        #end if
        return self.text
    #end def cleaned_text

    def read(self, filepath: str | Path | None = None) -> None:
        if filepath is None:
            filepath = self.location
        #end if
        if not os.path.exists(filepath):
            msg = f'file does not exist: {filepath}'
            raise FileNotFoundError(msg)
        #end if
        file = TextFile(filepath)
        self.read_file(file)
        file.close()
    #end def read
    def read_file(self, file: TextFile) -> None:
        raise NotImplementedError
    #end def read_file
#end class gaussBasisFile


class gamessBasisFile(gaussBasisFile):
    def read_file(self, file: TextFile) -> None:
        dstart = file.find('$DATA')
        estart = file.find('$END')
        if dstart!=-1:
            file.seek(dstart)
            file.readline()
            cur = file.tell()
            tokens = file.readtokens()
            if len(tokens)==2 and tokens[0].lower() in self.angular_terms and tokens[1].isdigit():
                file.seek(cur) # skip atom header line
            #end if
            if estart==-1:
                estart = file.size()
            #end if
            self.text = to_str(file[file.tell():estart].strip())
        else:
            lines = to_str(file[:]).splitlines()
            blines = []
            for line in lines:
                ls = line.strip()
                if len(ls)>0 and ls[0]!='!' and ls[0]!='#':
                    blines.append(line)
                #end if
            #end for
            if len(blines)>0:
                tokens = blines[0].split()
                if not (len(tokens)==2 and tokens[0].lower() in self.angular_terms and tokens[1].isdigit()):
                    blines = blines[1:] # skip atom header line
                #end if
            #end if
            text = ''
            for line in blines:
                text += line + '\n'
            #end for
            self.text = text.strip()
        #end if
    #end def read_file
#end class gamessBasisFile


def process_gaussian_text(
    text             : str,
    format           : str,
    *,
    pp               : bool = True,
    basis            : bool = True,
    preserve_spacing : bool = False,
    ) -> ProcessGauRet:
    if format=='gamess' or format=='gaussian' or format=='atomscf':
        rawlines = text.splitlines()
        sections = []
        last_empty = True
        for rline in rawlines:
            line = rline.strip()
            if (not line.startswith('!')) and (not line.startswith('#')) and (not line.startswith('*')) and len(line)>0 and line!='$DATA' and line!='$END':
                if last_empty:
                    lines = []
                    sections.append(lines)
                #end if
                if preserve_spacing:
                    lines.append(rline)
                else:
                    lines.append(line)
                #end if
                last_empty = False
            else:
                last_empty = True
            #end if
        #end for
        del lines
        if len(sections)==2:
            basis_lines = sections[0]
            pp_lines    = sections[1]
        elif pp:
            basis_lines = None
            pp_lines    = sections[0]
        elif basis:
            basis_lines = sections[0]
            pp_lines    = None
        #end if
    elif format=='crystal':
        rawlines = text.splitlines()
        pp_lines = []
        basis_lines = []
        foundpp = False
        for line in rawlines:
            if not foundpp:
                foundpp = len(line.split())==5
            #end if
            if not foundpp:
                pp_lines.append(line)
            else:
                basis_lines.append(line)
            #end if
        #end for
        if len(pp_lines)==0:
            pp_lines = None
        #end if
        if len(basis_lines)==0:
            basis_lines = None
        #end if
    elif format=='numhf':
        rawlines = text.splitlines()
        pp_lines = []
        basis_lines = None
        foundpp = False
        for line in rawlines:
            if not foundpp:
                foundpp = len(line.split())==2
            #end if
            if foundpp:
                pp_lines.append(line)
            #end if
        #end for
    else:
        msg = f'{format} format is unknown'
        raise NotImplementedError(msg)
    #end if
    if pp and basis:
        return pp_lines,basis_lines
    elif pp:
        return pp_lines
    elif basis:
        return basis_lines
    else:
        msg = 'must request pp or basis'
        raise ValueError(msg)
    #end if
#end def process_gaussian_text


class GaussianBasisSet(DevBase):
    lset_full = tuple('spdfghijk')
    lstyles = obj(s='g-',p='r-',d='b-',f='m-',g='c-',h='k-',i='g-.',j='r-.',k='b-.')
    formats = ('gaussian', 'gamess')

    crystal_lmap = MappingProxyType({0:'s',1:'sp',2:'p',3:'d',4:'f'})
    crystal_lmap_reverse = MappingProxyType(dict(s=0,sp=1,p=2,d=3,f=4))
    @staticmethod
    def process_float(s: str) -> float:
        return float(s.replace('D','e').replace('d','e'))
    #end def process_float

    def __init__(
        self,
        filepath : str | Path | None = None,
        format   : str | None        = None,
        ) -> None:
        self.name  = None
        self.basis = obj()
        if filepath is not None:
            self.read(filepath,format)
        #end if
    #end def __init__

    def read(
        self,
        filepath : str | Path,
        format   : str | None = None,
        ) -> None:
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
        if not os.path.exists(filepath):
            msg = f'cannot read {filepath}, file does not exist'
            raise FileNotFoundError(msg)
        #end if
        #self.name = split_delims(os.path.split(filepath)[1])[0]
        self.name = os.path.split(filepath)[1].split('.')[0]
        with open(filepath, "r") as f:
            text = f.read()
        self.read_text(text,format)
    #end def read

    def write(
        self,
        filepath : str | Path | None = None,
        format   : str | None        = None,
        ) -> str:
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
        text = self.write_text(format)
        if filepath is not None:
            with open(filepath,'w') as fobj:
                fobj.write(text)
        #end if
        return text
    #end def write


    def read_text(self, text: str, format: str | None = None) -> None:
        basis_lines = process_gaussian_text(text,format,pp=False)
        self.read_lines(basis_lines,format)
    #end def read_text


    def read_lines(self, basis_lines: list[str], format: str | None = None) -> None:
        basis = self.basis
        basis.clear()
        if format=='gamess':
            i=1
            while i<len(basis_lines):
                tokens = basis_lines[i].split(); i+=1
                ltext = tokens[0].lower()
                ngauss = int(tokens[1])
                scale  = np.array(tokens[2:],dtype=float)
                bterms = obj()
                for j in range(ngauss):  # noqa: B007
                    index,expon,coeff = basis_lines[i].split(); i+=1
                    expon = GaussianBasisSet.process_float(expon)
                    coeff = GaussianBasisSet.process_float(coeff)
                    bterms[len(bterms)] = obj(expon=expon,coeff=coeff)
                #end for
                basis[len(basis)] = obj(l=ltext,scale=scale,terms=bterms)
            #end while
        #end if
        elif format=='gaussian':
            i=1
            while i<len(basis_lines):
                tokens = basis_lines[i].split(); i+=1
                ltext = tokens[0].lower()
                ngauss = int(tokens[1])
                scale  = np.array(tokens[2:],dtype=float)
                bterms = obj()
                for j in range(ngauss):  # noqa: B007
                    expon,coeff = basis_lines[i].split(); i+=1
                    expon = GaussianBasisSet.process_float(expon)
                    coeff = GaussianBasisSet.process_float(coeff)
                    bterms[len(bterms)] = obj(expon=expon,coeff=coeff)
                #end for
                basis[len(basis)] = obj(l=ltext,scale=scale,terms=bterms)
            #end while
        elif format=='crystal':
            i=0
            while i<len(basis_lines):
                tokens = basis_lines[i].split(); i+=1
                if len(tokens)!=5:
                    msg = 'could not parse crystal basisset, input may be misformatted'
                    raise RuntimeError(msg)
                #end if
                basis_type    =   int(tokens[0])
                l_type        =   int(tokens[1])
                ngauss        =   int(tokens[2])
                formal_charge = float(tokens[3])
                scale         = np.array([tokens[4]],dtype=float)
                ltext = GaussianBasisSet.crystal_lmap[l_type]
                if ltext!='sp':
                    bterms = obj()
                    for j in range(ngauss):  # noqa: B007
                        expon,coeff = basis_lines[i].split(); i+=1
                        expon = GaussianBasisSet.process_float(expon)
                        coeff = GaussianBasisSet.process_float(coeff)
                        bterms[len(bterms)] = obj(expon=expon,coeff=coeff)
                    #end for
                    basis[len(basis)] = obj(l=ltext,scale=scale,terms=bterms)
                else: # sp has shared exponent for s and p, split them now
                    sterms = obj()
                    pterms = obj()
                    for j in range(ngauss):  # noqa: B007
                        expon,scoeff,pcoeff = basis_lines[i].split(); i+=1
                        expon = GaussianBasisSet.process_float(expon)
                        scoeff = GaussianBasisSet.process_float(scoeff)
                        pcoeff = GaussianBasisSet.process_float(pcoeff)
                        sterms[len(sterms)] = obj(expon=expon,coeff=scoeff)
                        pterms[len(sterms)] = obj(expon=expon,coeff=pcoeff)
                    #end for
                    basis[len(basis)] = obj(l='s',scale=scale,terms=sterms)
                    basis[len(basis)] = obj(l='p',scale=scale,terms=pterms)
                #end if
            #end while
        else:
            msg = f'ability to read file format {format} has not been implemented'
            raise NotImplementedError(msg)
        #end if
        # sort the basis in s,p,d,f,... order
        self.lsort()
    #end def read_lines

    def write_text(
        self,
        format : str | None = None,
        occ    : Occ        = None,
        ) -> str:
        text = ''
        format = format.lower()
        if format=='gamess':
            #text += '{0} {1} 0. 0. 0.\n'.format(self.element,self.Zcore+self.Zval)
            for ib in range(len(self.basis)):
                b = self.basis[ib]
                line = f'{b.l} {len(b.terms)}'
                for s in b.scale:
                    line += f' {s}'
                #end for
                text += line + '\n'
                for it in range(len(b.terms)):
                    t = b.terms[it]
                    text += f'{it+1:<4} {t.expon:12.8E} {t.coeff: 12.8E}\n'
                #end for
            #end for
        elif format=='gaussian':
            #text += '{0} 0\n'.format(self.element)
            for ib in range(len(self.basis)):
                b = self.basis[ib]
                line = f'{b.l} {len(b.terms)}'
                for s in b.scale:
                    line += f' {s}'
                #end for
                text += line + '\n'
                for it in range(len(b.terms)):
                    t = b.terms[it]
                    text += f'{t.expon:12.8E} {t.coeff: 12.8E}\n'
                #end for
            #end for
        elif format=='crystal':
            if occ is not None:
                lcounts = dict(s=0,p=0,d=0,f=0)
            #end if
            for ib in range(len(self.basis)):
                b = self.basis[ib]
                if b.l not in self.crystal_lmap_reverse:
                    msg = f'{b.l} channels cannot be handled by crystal'
                    raise NotImplementedError(msg)
                #end if
                Zf = 0
                if occ is not None and b.l in occ and lcounts[b.l]<len(occ[b.l]):
                    Zf = occ[b.l][lcounts[b.l]]
                    lcounts[b.l]+=1
                #end if
                lnum = self.crystal_lmap_reverse[b.l]
                line = f'0 {lnum} {len(b.terms)} {Zf} {b.scale[0]}'
                text += line + '\n'
                for it in range(len(b.terms)):
                    t = b.terms[it]
                    text += f'{t.expon:12.8E} {t.coeff: 12.8E}\n'
                #end for
            #end for
        else:
            msg = f'ability to write file format {format} has not been implemented'
            raise NotImplementedError(msg)
        #end if
        return text
    #end def write_text


    # test needed
    def size(self) -> int:
        return len(self.basis)
    #end def size


    # test needed
    def lset(self) -> set:
        lset = set()
        for bf in self.basis:
            lset.add(bf.l)
        #end for
        return lset
    #end def lset


    # test needed
    def lcount(self) -> int:
        return len(self.lset())
    #end def lcount


    # test needed
    def lbasis(self) -> obj:
        lbasis = obj()
        for n in range(len(self.basis)):
            bf = self.basis[n]
            l  = bf.l
            if l not in lbasis:
                lbasis[l] = obj()
            #end if
            lbasis[l][len(lbasis[l])] = bf
        #end for
        return lbasis
    #end def lbasis


    # test needed
    def lsort(self) -> None:
        lbasis = self.lbasis()
        self.basis.clear()
        for l in self.lset_full:
            if l in lbasis:
                lbas = lbasis[l]
                for n in range(len(lbas)):
                    bf = lbas[n]
                    self.basis[len(self.basis)] = bf
                #end for
            #end if
        #end for
    #end def lsort


    # test needed
    def uncontracted(self) -> bool:
        all_uncon = True
        for bf in self.basis:
            all_uncon &= len(bf.terms)==1
        #end for
        return all_uncon
    #end def uncontracted


    # test needed
    def contracted(self) -> bool:
        return not self.uncontracted()
    #end def contracted


    # test needed
    def uncontract(self, tol: float = 1e-3) -> None:
        if self.uncontracted():
            return
        #end if
        lbasis = self.lbasis()
        self.basis.clear()
        for l in self.lset_full:
            if l in lbasis:
                exponents = []
                lbas = lbasis[l]
                for n in range(len(lbas)):
                    uterms = lbas[n].terms
                    for i in range(len(uterms)):
                        expon = uterms[i].expon
                        if len(exponents)==0:
                            exponents = np.array([expon],dtype=float)
                        elif abs(exponents-expon).min()>tol:
                            exponents = np.array(list(exponents)+[expon],dtype=float)
                        #end if
                    #end for
                #end for
                for expon in exponents:
                    cterms = obj()
                    cterms[0] = obj(expon=expon,coeff=1.0)
                    bf = obj(l=l,scale=np.array([1.0]),terms=cterms)
                    self.basis[len(self.basis)] = bf
                #end for
            #end if
        #end for
    #end def uncontract


    # test needed
    def contracted_basis_size(self) -> str:
        bcount = obj()
        for bf in self.basis:
            l = bf.l
            if l not in bcount:
                bcount[l]=0
            #end if
            bcount[l] += 1
        #end for
        bs = ''
        for l in self.lset_full:
            if l in bcount:
                bs += str(bcount[l])+l
            #end if
        #end for
        return bs
    #end def contracted_basis_size


    # test needed
    def uncontracted_basis_size(self) -> str:
        if self.uncontracted():
            return self.contracted_basis_size()
        #end if
        uc = deepcopy(self)
        uc.uncontract()
        return uc.contracted_basis_size()
    #end def uncontracted_basis_size


    # test needed
    def basis_size(self) -> str:
        us = self.uncontracted_basis_size()
        cs = self.contracted_basis_size()
        return f'({us})/[{cs}]'
    #end def basis_size


    # test needed
    def prim_expons(self) -> obj:
        if self.contracted():
            msg = 'cannot find primitive gaussian expons because basis is contracted'
            raise NexusError(msg)
        #end if
        lbasis = self.lbasis()
        gexpon = obj()
        for l,lbas in lbasis.items():
            e = []
            for n in range(len(lbas)):
                e.append(lbas[n].terms[0].expon)
            #end for
            gexpon[l] = np.array(e,dtype=float)
        #end for
        return gexpon
    #end def prim_expons


    # test needed
    def prim_widths(self) -> obj:
        if self.contracted():
            msg = 'cannot find primitive gaussian widths because basis is contracted'
            raise NexusError(msg)
        #end if
        lbasis = self.lbasis()
        gwidth = obj()
        for l,lbas in lbasis.items():
            w = []
            for n in range(len(lbas)):
                w.append(1./np.sqrt(2.*lbas[n].terms[0].expon))
            #end for
            gwidth[l] = np.array(w,dtype=float)
        #end for
        return gwidth
    #end def prim_widths


    # test needed
    def remove_prims(
        self,
        comp         : str | None     = None,
        keep         : KeepMap | None = None,
        **lselectors : PrimSel,
        ) -> None:
        lbasis = self.lbasis()
        if comp is not None:
            gwidths = self.prim_widths()
        #end if
        for l,lsel in lselectors.items():
            if l not in lbasis:
                msg = f'cannot remove basis functions from channel {l}, channel not present'
                raise KeyError(msg)
            #end if
            lbas = lbasis[l]
            if isinstance(lsel,float):
                rcut = lsel
                less = False
                if comp=='<':
                    less = True
                elif comp=='>':
                    less = False
                elif comp is None:
                    msg = 'comp argument must be provided (< or >)'
                    raise ValueError(msg)
                else:
                    msg = f'comp must be < or >, you provided: {comp}'
                    raise ValueError(msg)
                #end if
                gw = gwidths[l]
                iw = np.arange(len(gw))
                nkeep = 0
                if keep is not None and l in keep:
                    nkeep = keep[l]
                #end if
                if less:
                    rem = iw[gw<rcut]
                    for i in range(len(rem)-nkeep):
                        del lbas[rem[i]]
                    #end for
                else:
                    rem = iw[gw>rcut]
                    for i in range(nkeep,len(rem)):
                        del lbas[rem[i]]
                    #end for
                #end if
            elif isinstance(lsel,int):
                if comp=='<':
                    if lsel>len(lbas):
                        msg = f'cannot remove {lsel} basis functions from channel {l} as it only has {len(lbas)}'
                        raise NexusError(msg)
                    #end if
                    for i in range(lsel):
                        del lbas[i]
                    #end for
                elif comp=='>':
                    if lsel>len(lbas):
                        msg = f'cannot remove {lsel} basis functions from channel {l} as it only has {len(lbas)}'
                        raise NexusError(msg)
                    #end if
                    for i in range(len(lbas)-lsel,len(lbas)):
                        del lbas[i]
                    #end for
                else:
                    if lsel>=len(lbas):
                        msg = f'cannot remove basis function {lsel} from channel {l} as it only has {len(lbas)}'
                        raise NexusError(msg)
                    #end if
                    del lbas[lsel]
                #end if
            else:
                for ind in lsel:
                    del lbas[ind]
                #end for
            #end if
        #end for
        self.basis.clear()
        for l in self.lset_full:
            if l in lbasis:
                lbas = lbasis[l]
                for k in sorted(lbas.keys()):
                    self.basis[len(self.basis)] = lbas[k]
                #end for
            #end if
        #end for
    #end def remove_prims


    # test needed
    def remove_small_prims(self, **keep: object) -> None:
        lsel = obj()
        for l,lbas in self.lbasis().items():
            if l in keep:
                lsel[l] = len(lbas)-keep[l]
            #end if
        #end for
        self.remove_prims(comp='<',**lsel)
    #end def remove_small_prims


    # test needed
    def remove_large_prims(self, **keep: object) -> None:
        lsel = obj()
        for l,lbas in self.lbasis().items():
            if l in keep:
                lsel[l] = len(lbas)-keep[l]
            #end if
        #end for
        self.remove_prims(comp='>',**lsel)
    #end def remove_large_prims


    # test needed
    def remove_small_prims_rel(
        self,
        other  : GaussianBasisSet,
        **keep : object,
        ) -> None:
        gwidths = other.prim_widths()
        lsel = obj()
        for l,gw in gwidths.items():
            lsel[l] = gw.min()
        #end for
        self.remove_prims(comp='<',keep=keep,**lsel)
    #end def remove_small_prims_rel


    # test needed
    def remove_large_prims_rel(
        self,
        other  : GaussianBasisSet,
        **keep : object,
        ) -> None:
        gwidths = other.prim_widths()
        lsel = obj()
        for l,gw in gwidths.items():
            lsel[l] = gw.max()
        #end for
        self.remove_prims(comp='>',keep=keep,**lsel)
    #end def remove_large_prims_rel


    # test needed
    def remove_channels(self, llist: Channels) -> None:
        lbasis = self.lbasis()
        for l in llist:
            if l in lbasis:
                del lbasis[l]
            #end if
        #end for
        self.basis.clear()
        for l in self.lset_full:
            if l in lbasis:
                lbas = lbasis[l]
                for n in range(len(lbas)):
                    bf = lbas[n]
                    self.basis[len(self.basis)] = bf
                #end for
            #end if
        #end for
    #end def remove_channels


    # test needed
    def incorporate(
        self,
        other  : GaussianBasisSet,
        tol    : float = 1e-3,
        *,
        unique : bool  = False,
        ) -> None:
        uncontracted = self.uncontracted() and other.uncontracted()
        lbasis       = self.lbasis()
        lbasis_other = other.lbasis()
        if uncontracted:
            gwidths       = self.prim_widths()
            gwidths_other = other.prim_widths()
        #end if
        self.basis.clear()
        if not unique: # simple, direct merge of basis sets
            for l in self.lset_full:
                if l in lbasis:
                    lbas = lbasis[l]
                    for n in range(len(lbas)):
                        bf = lbas[n]
                        self.basis[len(self.basis)] = bf
                    #end for
                #end if
                if l in lbasis_other:
                    lbas = lbasis_other[l]
                    for n in range(len(lbas)):
                        bf = lbas[n]
                        self.basis[len(self.basis)] = bf
                    #end for
                #end if
            #end for
        else: # merge uncontracted basis sets preserving order
            for l in self.lset_full:
                primitives = []
                widths     = []
                orig_widths = np.array([])
                if l in lbasis:
                    primitives.extend(list(lbasis[l].values()))
                    widths.extend(gwidths[l])
                    orig_widths = gwidths[l]
                #end if
                if l in lbasis_other:
                    prims = list(lbasis_other[l].values())
                    owidths = gwidths_other[l]
                    for n in range(len(prims)):
                        w = owidths[n]
                        if len(orig_widths)==0 or abs(orig_widths-w).min()>tol:
                            primitives.append(prims[n])
                            widths.append(w)
                        #end if
                    #end if
                #end if
                primitives = np.array(primitives,dtype=object)[np.array(widths).argsort()]
                for bf in primitives:
                    self.basis[len(self.basis)] = bf
                #end for
            #end for
        #end if
    #end def incorporate

    def plot(
        self,
        r     : np.ndarray | None = None,
        rmin  : float             = 0.01,
        rmax  : float             = 8.0,
        *,
        show  : bool              = True,
        fig   : bool              = True,
        sep   : bool              = False,
        prim  : bool              = False,
        style : str | None        = None,
        fmt   : str | None        = None,
        nsub  : Int | None        = None,
        ) -> None:
        import matplotlib.pyplot as plt
        if r is None:
            r = np.linspace(rmin,rmax,1000)
        #end if
        if not prim:
            ptitle = f'{self.name} {self.basis_size()} basis'
        else:
            ptitle = f'{self.name} {self.basis_size()} primitives'
        #end if
        if fig:
            plt.figure()
        #end if
        r2 = r**2
        lcount = self.lcount()
        if nsub is not None:
            lcount = max(lcount,nsub)
        #end if
        lbasis = self.lbasis()
        lc = 0
        for l in self.lset_full:
            if l in lbasis:
                lc+=1
                if sep:
                    plt.subplot(lcount,1,lc)
                    plt.ylabel(l)
                    if lc==1:
                        plt.title(ptitle)
                    #end if
                #end if
                lstyle=self.lstyles[l]
                if style is not None:
                    lstyle = lstyle[0]+style
                #end if
                if fmt is not None:
                    lstyle=fmt
                #end if
                lbas = lbasis[l]
                for n in range(len(lbas)):
                    bf = lbas[n]
                    br = np.zeros(r.shape)
                    s  = bf.scale[0]
                    for pf in bf.terms:
                        c =  pf.coeff
                        a = -pf.expon*s**2
                        pr = np.exp(a*r2)
                        if not prim:
                            br += c*pr
                        else:
                            plt.plot(r,pr,lstyle,label=l)
                        #end if
                    #end for
                    if not prim:
                        plt.plot(r,br,lstyle,label=l)
                    #end if
                #end for
            #end if
        #end for
        if fig:
            if not sep:
                if self.name is not None:
                    plt.title(ptitle)
                #end if
                plt.ylabel('basis functions')
                plt.legend()
            #end if
            plt.xlabel('r')
            if show:
                plt.show()
            #end if
        #end if
    #end def plot


    def plot_primitives(self) -> None:
        pass
    #end def plot_primitives

    def plot_prim_widths(
        self,
        *,
        show    : bool       = True,
        fig     : bool       = True,
        sep     : bool       = False,
        style   : str        = 'o',
        fmt     : str | None = None,
        nsub    : Int | None = None,
        semilog : bool       = True,
        label   : bool       = True,
        ) -> None:
        import matplotlib.pyplot as plt
        if self.contracted():
            msg = 'cannot plot primitive gaussian widths because basis is contracted'
            raise NexusError(msg)
        #end if
        ptitle = f'{self.name} {self.basis_size()} primitive widths'
        if fig:
            plt.figure()
        #end if
        pwidths = self.prim_widths()
        lcount = self.lcount()
        if nsub is not None:
            lcount = max(lcount,nsub)
        #end if
        lbasis = self.lbasis()
        lc = 0
        for l in self.lset_full:
            if l in lbasis:
                lwidths = pwidths[l]
                lc+=1
                if sep:
                    plt.subplot(lcount,1,lc)
                    plt.ylabel(l)
                    if lc==1:
                        plt.title(ptitle)
                    #end if
                #end if
                lstyle=self.lstyles[l]
                if style is not None:
                    lstyle = lstyle[0]+style
                #end if
                if fmt is not None:
                    lstyle=fmt
                #end if
                if semilog:
                    plotter = plt.semilogy
                else:
                    plotter = plt.plot
                #end if
                plotter(list(range(len(lwidths))),lwidths,lstyle,label=l)
            #end if
        #end for
        if label:
            if not sep:
                if self.name is not None:
                    plt.title(ptitle)
                #end if
                plt.ylabel('primitive widths')
                plt.legend()
            #end if
            plt.xlabel('primitive index')
        #end if
        if show:
            plt.show()
        #end if
    #end def plot_prim_widths
#end class GaussianBasisSet
