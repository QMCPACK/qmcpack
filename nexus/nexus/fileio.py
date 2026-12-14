##################################################################
##  (c) Copyright 2015-  by Jaron T. Krogel                     ##
##################################################################


#====================================================================#
#  fileio.py                                                         #
#    Support for I/O with various file formats.  Currently this only #
#    contains a generic file I/O class for XSF files.  In the future #
#    generic XML and HDF5 support should go here.  Input only        #
#    interfaces to these formats can be found in hdfreader.py and    #
#    xmlreader.py.                                                   #
#                                                                    #
#  Content summary:                                                  #
#    XsfFile                                                         #
#      Represents generic XSF, AXSF, and BXSF files.                 #
#      Can read/write arbitrary files of these formats.              #
#      Useful for atomic structure and electronic density I/O.       #
#                                                                    #
#====================================================================#


from __future__ import annotations

import mmap
import os
from collections.abc import Iterator
from copy import deepcopy
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
from numpy.linalg import det, norm

from . import numpy_extensions as npe
from .developer import DevBase, FileFormatError, NotAnElementError, obj
from .periodic_table import Elements
from .unit_converter import convert
from .utilities import path_string, to_str

if TYPE_CHECKING:
    from .structure import Structure

class TextFile(DevBase):
    # interface to mmap files
    # see Python 2 documentation for mmap

    def __init__(self, filepath: str | Path | None = None) -> None:
        self.mm = None
        self.f  = None
        if filepath is not None:
            filepath = path_string(filepath)
            self.open(filepath)
        #end if
    #end def __init__

    def open(self, filepath: str) -> None:
        filepath = path_string(filepath)
        if not os.path.exists(filepath):
            msg = f'cannot open non-existent file: {filepath}'
            raise FileNotFoundError(msg)
        #end if
        f = open(filepath,'r')
        fno = f.fileno()
        #fno = os.open(filepath,os.O_RDONLY)
        self.f = f
        self.mm = mmap.mmap(fno,0,prot=mmap.PROT_READ)
    #end def open
    def __iter__(self) -> Iterator[str]:
        for line in self.f:
            yield line
        #end for
    #end def __iter__

    def __getitem__(self, slc: slice) -> bytes:
        return self.mm[slc]
    #end def __getitem__

    def lines(self) -> list[str]:
        return self.read().splitlines()
    #end def lines

    def tokens(self) -> list[str]:
        return self.read().split()
    #end def tokens

    def readtokens(self, s: str | None = None) -> list[str]:
        return self.readline(s).split()
    #end def readtokens

    def readtokensf(
        self,
        s        : str | None = None,
        *formats : type[int | float | str],
        ) -> int | float | str | list[int | float | str]:
        if s is not None:
            self.seek(s)
        #end if
        self.mm.readline()
        line = to_str(self.mm.readline())
        stokens = line.split()
        all_same = False
        if len(formats)==1 and len(stokens)>1:
            format = formats[0]
            all_same = True
        elif len(formats)>len(stokens):
            msg = (
                'formatted line read failed\n'
                'number of tokens and provided number of formats do not match\n'
                f'line: {line}\n'
                f'number of tokens: {len(stokens)}\n'
                f'number of formats provided: {len(formats)}'
                )
            raise FileFormatError(msg)
        #end if
        tokens = []
        if all_same:
            for stoken in stokens:
                tokens.append(format(stoken))
            #end for
        else:
            for format,stoken in zip(formats,stokens):
                tokens.append(format(stoken))
            #end for
        #end if
        if len(tokens)==1:
            return tokens[0]
        else:
            return tokens
        #end if
    #end def readtokensf

    # extended mmap interface below
    def close(self) -> None:
        r = self.mm.close()
        self.f.close()
        return r
    #end def close

    def seek(
        self,
        pos    : int | str,
        whence : int        = 0,
        start  : int | None = None,
        end    : int | None = None,
        ) -> int | None:
        if isinstance(pos,str):
            pos = pos.encode('ASCII')
            if whence!=2 and start is None:
                if whence==0:
                    start = 0
                elif whence==1:
                    start = self.mm.tell()
                else:
                    msg = (
                        'relative positioning must be either 0 (begin), 1 (current), or 2 (end)\n'
                        f'you provided: {whence}'
                        )
                    raise ValueError(msg)
                #end if
            #end if
            if whence!=2:
                if end is not None:
                    pos = self.mm.find(pos,start,end)
                else:
                    pos = self.mm.find(pos,start)
                #end if
            else:
                if end is not None:
                    pos = self.mm.rfind(pos,start,end)
                else:
                    pos = self.mm.rfind(pos,start)
                #end if
            #end if
            if pos!=-1:
                return self.mm.seek(pos,0)
            else:
                return -1
            #end if
        else:
            return self.mm.seek(pos,whence)
        #end if
    #end def seek

    def readline(self, s: str | None = None) -> str:
        if s is not None:
            self.seek(s)
        #end if
        return to_str(self.mm.readline())
    #end def readline
    def read(self, num: int | None = None) -> str | None:
        if num is None:
            return to_str(self.mm[:])
        else:
            return to_str(self.mm.read(num))
        #end if
    #end def read


    # unchanged mmap interface below
    def find(self, *a: str, **kw: object) -> int:
        args = []
        for v in a:
            if isinstance(v,str):
                args.append(v.encode('ASCII'))
            else:
                args.append(a)
            #end if
        #end for
        return self.mm.find(*args,**kw)
    #end def find
    def flush(self, *a: object, **kw: object) -> None:
        return self.mm(*a,**kw)
    #end def flush
    def move(
        self,
        dest  : int,
        src   : int,
        count : int,
        ) -> None:
        return self.mm.move(dest,src,count)
    #end def move
    def read_byte(self) -> int:
        return self.mm.read_byte()
    #end def read_byte
    def resize(self, newsize: int) -> None:
        return self.mm.resize(newsize)
    #end def resize
    def rfind(self, *a: object, **kw: object) -> int:
        args = []
        for v in a:
            if isinstance(v,str):
                args.append(v.encode('ASCII'))
            else:
                args.append(a)
            #end if
        #end for
        return self.mm.rfind(*args,**kw)
    #end def rfind
    def size(self) -> int:
        return self.mm.size()
    #end def size

    def tell(self) -> int:
        return self.mm.tell()
    #end def tell
    def write(self, string: bytes) -> int:
        return self.mm.write(string)
    #end def write
    def write_byte(self, byte: int) -> None:
        return self.mm.write_byte(byte)
    #end def write_byte
#end class TextFile



class StandardFile(DevBase):

    sftype = ''

    def __init__(self, filepath: str | bytes | Path | None = None) -> None:
        if filepath is None:
            pass
        elif isinstance(filepath, str | bytes | Path):
            filepath = path_string(filepath)
            self.read(filepath)
        else:
            msg = f'unsupported input: {filepath}'
            raise ValueError(msg)
        #end if
    #end def __init__


    def read(self, filepath: str) -> None:
        if not os.path.exists(filepath):
            msg = (
                'read failed\n'
                f'file does not exist: {filepath}'
                )
            raise FileNotFoundError(msg)
        #end if
        with open(filepath, "r") as f:
            self.read_text(f.read())

        self.check_valid('read failed')
    #end def read


    def write(self, filepath: str | Path | None = None) -> str:
        self.check_valid('write failed')
        text = self.write_text()
        if filepath is not None:
            with open(filepath, "w") as f:
                f.write(text)
        #end if
        return text
    #end def write


    def is_valid(self) -> bool:
        return len(self.validity_checks())==0
    #end def is_valid


    def check_valid(self, header: str | None = None) -> None:
        messages = self.validity_checks()
        if len(messages)>0:
            msg = ''
            if header is not None:
                msg += header+'\n'
            #end if
            msg += f'not a valid {self.sftype} file, see below for details\n'
            for m in messages:
                msg+=m+'\n'
            #end for
            raise FileFormatError(msg)
        #end if
    #end def check_valid


    def validity_checks(self) -> list:
        messages = []
        return messages
    #end def validity_checks

    def read_text(self, text: str) -> None:
        raise NotImplementedError
    #end def read_text

    def write_text(self) -> str:
        raise NotImplementedError
    #end def write_text

#end class StandardFile



class XsfFile(StandardFile):

    sftype = 'xsf'

    filetypes     = frozenset({'xsf','axsf','bxsf'})
    periodicities = frozenset({'molecule','polymer','slab','crystal'})
    dimensions    = obj(molecule=0,polymer=1,slab=2,crystal=3)

    # ATOMS  are in units of Angstrom, only provided for 'molecule'
    # forces are in units of Hatree/Angstrom
    # each section should be followed by a blank line

    def __init__(
        self,
        filepath : str | Path | None = None,
        order    : str | None        = None,
        ) -> None:
        self.filetype    = None
        self.periodicity = None
        self.order       = None
        if order is not None:
            if order!='F' and order!='C':
                msg = (
                    'order must by C or F\n'
                    f'you provided: {order}'
                    )
                raise ValueError(msg)
            #end if
            self.order = order
        #end if
        StandardFile.__init__(self,filepath)
    #end def __init__

    def add_to_image(
        self,
        image : int | None,
        name  : str,
        value : np.ndarray,
        ) -> None:
        if image is None:
            self[name] = value
        else:
            if 'images' not in self:
                self.images = obj()
            #end if
            if image not in self.images:
                self.images[image] = obj()
            #end if
            self.images[image][name] = value
        #end if
    #end def add_to_image


    # test needed for axsf and bxsf
    def read_text(self, text: str, order: str | None = None) -> None:
        if order is not None:
            if order!='F' and order!='C':
                msg = (
                    'order must by C or F\n'
                    f'you provided: {order}'
                    )
                raise ValueError(msg)
            #end if
            self.order = order
        elif self.order is not None:
            order = self.order
        else:
            order = 'F'
        #end if
        lines = text.splitlines()
        i=0
        self.filetype = 'xsf'
        while(i<len(lines)):
            line = lines[i].strip().lower()
            if len(line)>0 and line[0]!='#':
                tokens = line.split()
                keyword = tokens[0]
                image = None
                if len(tokens)==2:
                    image = int(tokens[1])
                #end if
                if keyword in self.periodicities:
                    self.periodicity = keyword
                elif keyword=='animsteps':
                    self.animsteps = int(tokens[1])
                    self.filetype = 'axsf'
                elif keyword=='primvec':
                    primvec = np.array((lines[i+1]+' '+
                                     lines[i+2]+' '+
                                     lines[i+3]).split(),dtype=float)
                    npe.reshape_inplace(primvec, (3, 3))
                    self.add_to_image(image,'primvec',primvec)
                    i+=3
                elif keyword=='convvec':
                    convvec = np.array((lines[i+1]+' '+
                                     lines[i+2]+' '+
                                     lines[i+3]).split(),dtype=float)
                    npe.reshape_inplace(convvec, (3, 3))
                    self.add_to_image(image,'convvec',convvec)
                    i+=3
                elif keyword=='atoms':
                    if self.periodicity is None:
                        self.periodicity='molecule'
                    #end if
                    i+=1
                    tokens = lines[i].strip().split()
                    elem  = []
                    pos   = []
                    force = []
                    natoms = 0
                    while len(tokens)==4 or len(tokens)==7:
                        natoms+=1
                        elem.append(tokens[0])
                        pos.extend(tokens[1:4])
                        if len(tokens)==7:
                            force.extend(tokens[4:7])
                        #end if
                        i+=1
                        tokens = lines[i].strip().split()
                    #end while
                    elem = np.array(elem,dtype=int)
                    pos  = np.array(pos,dtype=float)
                    npe.reshape_inplace(pos, (natoms, 3))
                    self.add_to_image(image,'elem',elem)
                    self.add_to_image(image,'pos',pos)
                    if len(force)>0:
                        force = np.array(force,dtype=float)
                        npe.reshape_inplace(force, (natoms, 3))
                        self.add_to_image(image,'force',force)
                    #end if
                    i-=1
                elif keyword=='primcoord':
                    natoms = int(lines[i+1].split()[0])
                    elem  = []
                    pos   = []
                    force = []
                    for iat in range(natoms):
                        tokens = lines[i+2+iat].split()
                        elem.append(tokens[0])
                        pos.extend(tokens[1:4])
                        if len(tokens)==7:
                            force.extend(tokens[4:7])
                        #end if
                    #end for
                    try:
                        elem = np.array(elem,dtype=int)
                    except:
                        elem = np.array(elem,dtype=str)
                    #end try
                    pos  = np.array(pos,dtype=float)
                    npe.reshape_inplace(pos, (natoms, 3))
                    self.add_to_image(image,'elem',elem)
                    self.add_to_image(image,'pos',pos)
                    if len(force)>0:
                        force = np.array(force,dtype=float)
                        npe.reshape_inplace(force, (natoms, 3))
                        self.add_to_image(image,'force',force)
                    #end if
                    i+=natoms+1
                elif keyword.startswith('begin_block_datagrid'):
                    if keyword.endswith('2d'):
                        d=2
                    elif keyword.endswith('3d'):
                        d=3
                    else:
                        msg = 'dimension of datagrid could not be identified: '+line
                        raise FileFormatError(msg)
                    #end if
                    i+=1
                    block_identifier = lines[i].strip().lower()
                    if 'data' not in self:
                        self.data = obj()
                    #end if
                    if d not in self.data:
                        self.data[d] = obj()
                    #end if
                    if block_identifier not in self.data[d]:
                        self.data[d][block_identifier]=obj()
                    #end if
                    data = self.data[d][block_identifier]

                    line = ''
                    while not line.startswith('end_block_datagrid'):
                        line = lines[i].strip().lower()
                        if line.startswith('begin_datagrid') or line.startswith('datagrid_'):
                            grid_identifier = line.replace(f'begin_datagrid_{d}d_','')
                            grid   = np.array(lines[i+1].split(),dtype=int)[:d]
                            corner = np.array(lines[i+2].split(),dtype=float)
                            if d==2:
                                cell   = np.array((lines[i+3]+' '+
                                                lines[i+4]).split(),dtype=float)
                                i+=5
                            elif d==3:
                                cell   = np.array((lines[i+3]+' '+
                                                lines[i+4]+' '+
                                                lines[i+5]).split(),dtype=float)
                                i+=6
                            #end if
                            npe.reshape_inplace(cell, (d, 3))
                            dtokens = []
                            line = lines[i].strip().lower()
                            while not line.startswith('end_datagrid'):
                                dtokens.extend(line.split())
                                i+=1
                                line = lines[i].strip().lower()
                            #end while
                            grid_data = np.array(dtokens,dtype=float)
                            grid_data=np.reshape(grid_data,grid,order=order)
                            data[grid_identifier] = obj(
                                grid   = grid,
                                corner = corner,
                                cell   = cell,
                                values = grid_data
                                )
                        #end if
                        i+=1
                    #end while
                elif keyword=='begin_info':
                    self.info = obj()
                    while line.lower()!='end_info':
                        line = lines[i].strip()
                        if len(line)>0 and line[0]!='#' and ':' in line:
                            k,v = line.split(':')
                            self.info[k.strip()] = v.strip()
                        #end if
                        i+=1
                    #end while
                elif keyword.startswith('begin_block_bandgrid'):
                    self.filetype = 'bxsf'
                    if keyword.endswith('2d'):
                        d=2
                    elif keyword.endswith('3d'):
                        d=3
                    else:
                        msg = 'dimension of bandgrid could not be identified: '+line
                        raise FileFormatError(msg)
                    #end if
                    i+=1
                    block_identifier = lines[i].strip().lower()
                    if 'band' not in self:
                        self.band = obj()
                    #end if
                    if d not in self.band:
                        self.band[d] = obj()
                    #end if
                    if block_identifier not in self.band[d]:
                        self.band[d][block_identifier]=obj()
                    #end if
                    band = self.band[d][block_identifier]

                    line = ''
                    while not line.startswith('end_block_bandgrid'):
                        line = lines[i].strip().lower()
                        if line.startswith('begin_bandgrid'):
                            grid_identifier = line.replace(f'begin_bandgrid_{d}d_','')
                            nbands = int(lines[i+1].strip())
                            grid   = np.array(lines[i+2].split(),dtype=int)[:d]
                            corner = np.array(lines[i+3].split(),dtype=float)
                            if d==2:
                                cell   = np.array((lines[i+4]+' '+
                                                lines[i+5]).split(),dtype=float)
                                i+=6
                            elif d==3:
                                cell   = np.array((lines[i+4]+' '+
                                                lines[i+5]+' '+
                                                lines[i+6]).split(),dtype=float)
                                i+=7
                            #end if
                            npe.reshape_inplace(cell, (d, 3))
                            bands = obj()
                            line = lines[i].strip().lower()
                            while not line.startswith('end_bandgrid'):
                                if line.startswith('band'):
                                    band_index = int(line.split(':')[1].strip())
                                    bands[band_index] = []
                                else:
                                    bands[band_index].extend(line.split())
                                #end if
                                i+=1
                                line = lines[i].strip().lower()
                            #end while
                            for bi,bv in bands.items():
                                bands[bi] = np.array(bv,dtype=float)
                                npe.reshape_inplace(bands[bi], tuple(grid))
                            #end for
                            band[grid_identifier] = obj(
                                grid   = grid,
                                corner = corner,
                                cell   = cell,
                                bands  = bands
                                )
                        #end if
                        i+=1
                    #end while
                else:
                    msg = f'invalid keyword encountered: {keyword}'
                    raise FileFormatError(msg)
                #end if
            #end if
            i+=1
        #end while
    #end def read_text


    # test needed for axsf and bxsf
    def write_text(self) -> str:
        c=''
        if self.filetype=='xsf':    # only write structure/datagrid if present
            if self.periodicity=='molecule' and 'elem' in self:
                c += self.write_coord()
            elif 'primvec' in self:
                c += f' {self.periodicity.upper()}\n'
                c += self.write_vec('primvec',self.primvec)
                if 'convvec' in self:
                    c += self.write_vec('convvec',self.convvec)
                #end if
                if 'elem' in self:
                    c+= self.write_coord()
                #end if
            #end if
            if 'data' in self:
                c += self.write_data()
            #end if
        elif self.filetype=='axsf': # only write image structures
            c += f' ANIMSTEPS {self.animsteps}\n'
            if self.periodicity!='molecule':
                c += f' {self.periodicity.upper()}\n'
            #end if
            if 'primvec' in self:
                c += self.write_vec('primvec',self.primvec)
            #end if
            if 'convvec' in self:
                c += self.write_vec('convvec',self.convvec)
            #end if
            for i in range(1,len(self.images)+1):
                image = self.images[i]
                if 'primvec' in image:
                    c += self.write_vec('primvec',image.primvec,i)
                #end if
                if 'convvec' in image:
                    c += self.write_vec('convvec',image.convvec,i)
                #end if
                c += self.write_coord(image,i)
            #end for
        elif self.filetype=='bxsf': # only write bandgrid
            c += self.write_band()
        #end if
        return c
    #end def write_text

    def write_coord(
        self,
        image : obj | None = None,
        index : int | str  = '',
        ) -> str:
        if image is None:
            s = self
        else:
            s = image
        #end if
        c = ''
        if self.periodicity=='molecule':
            c += f' ATOMS {index}\n'
        else:
            c += f' PRIMCOORD {index}\n'
            c += f'   {len(s.elem)} 1\n'
        if 'force' not in s:
            for i in range(len(s.elem)):
                r = s.pos[i]
                c += f'   {s.elem[i]:>3} {r[0]:12.8f} {r[1]:12.8f} {r[2]:12.8f}\n'
            #end for
        else:
            for i in range(len(s.elem)):
                r = s.pos[i]
                f = s.force[i]
                c += f'   {s.elem[i]:>3} {r[0]:12.8f} {r[1]:12.8f} {r[2]:12.8f}  {f[0]:12.8f} {f[1]:12.8f} {f[2]:12.8f}\n'
            #end for
        #end if
        return c
    #end def write_coord


    def write_vec(
        self,
        name  : str,
        vec   : np.ndarray,
        index : int | str = '',
        ) -> str:
        c = f' {name.upper()} {index}\n'
        for v in vec:
            c += f'   {v[0]:12.8f} {v[1]:12.8f} {v[2]:12.8f}\n'
        #end for
        return c
    #end def write_vec


    def write_data(self) -> str:
        c = ''
        ncols = 4
        data = self.data
        for d in sorted(data.keys()):
            bdg_xd = data[d]       # all block datagrids 2 or 3 D
            for bdgk in sorted(bdg_xd.keys()):
                c += f' BEGIN_BLOCK_DATAGRID_{d}D\n'
                c += f'   {bdgk}\n'
                bdg = bdg_xd[bdgk] # single named block data grid
                for dgk in sorted(bdg.keys()):
                    c += f'   BEGIN_DATAGRID_{d}D_{dgk}\n'
                    dg = bdg[dgk]  # single named data grid
                    if d==2:
                        c += '     {0} {1}\n'.format(*dg.grid)
                    elif d==3:
                        c += '     {0} {1} {2}\n'.format(*dg.grid)
                    #end if
                    c += '   {0:14.8E} {1:14.8E} {2:14.8E}\n'.format(*dg.corner)
                    for v in dg.cell:
                        c += '   {0:14.8E} {1:14.8E} {2:14.8E}\n'.format(*v)
                    #end for
                    c = c[:-1]
                    n=0
                    for v in dg.values.ravel(order='F'):
                        if n%ncols==0:
                            c += '\n    '
                        #end if
                        c += f' {v:14.8E}'
                        n+=1
                    #end for
                    c += f'\n   END_DATAGRID_{d}D_{dgk}\n'
                #end for
                c += f' END_BLOCK_DATAGRID_{d}D\n'
            #end for
        #end for
        return c
    #end def write_data


    def write_band(self) -> str:
        c = ''
        ncols = 4
        band = self.band
        for d in sorted(band.keys()):
            bdg_xd = band[d]       # all block bandgrids 2 or 3 D
            for bdgk in sorted(bdg_xd.keys()):
                c += f' BEGIN_BLOCK_BANDGRID_{d}D\n'
                c += f'   {bdgk}\n'
                bdg = bdg_xd[bdgk] # single named block band grid
                for dgk in sorted(bdg.keys()):
                    c += f'   BEGIN_BANDGRID_{d}D_{dgk}\n'
                    dg = bdg[dgk]  # single named band grid
                    if d==2:
                        c += '     {0} {1}\n'.format(*dg.grid)
                    elif d==3:
                        c += '     {0} {1} {2}\n'.format(*dg.grid)
                    #end if
                    c += '   {0:12.8e} {1:12.8e} {2:12.8e}\n'.format(*dg.corner)
                    for v in dg.cell:
                        c += '   {0:12.8e} {1:12.8e} {2:12.8e}\n'.format(*v)
                    #end for
                    for bi in sorted(dg.bands.keys()):
                        c += f'   BAND:  {bi}'
                        n=0
                        for v in dg.bands[bi].ravel():
                            if n%ncols==0:
                                c += '\n    '
                            #end if
                            c += f' {v:12.8e}'
                            n+=1
                        #end for
                        c += '\n'
                    #end for
                    c += f'   END_BANDGRID_{d}D_{dgk}\n'
                #end for
                c += f' END_BLOCK_BANDGRID_{d}D\n'
            #end for
        #end for
        return c
    #end def write_band


    def dimension(self) -> int | None:
        if self.periodicity in self.dimensions:
            return self.dimensions[self.periodicity]
        else:
            return None
        #end if
    #end def dimension


    def initialized(self) -> bool:
        return self.filetype is not None
    #end def initialized


    def has_animation(self) -> bool:
        return self.filetype=='axsf' and 'animsteps' in self
    #end def has_animation


    def has_bands(self) -> bool:
        return self.filetype=='bxsf' and 'band' in self and 'info' in self
    #end def has_bands


    def has_structure(self) -> bool:
        hs = self.filetype=='xsf'
        hs &= 'elem' in self and 'pos' in self
        d = self.dimension()
        if d!=0:
            hs &= 'primvec' in self
        #end if
        return hs
    #end def has_structure


    def has_data(self) -> bool:
        return self.filetype=='xsf' and 'data' in self
    #end def has_data


    def validity_checks(self) -> list[str]:
        ha = self.has_animation()
        hb = self.has_bands()
        hs = self.has_structure()
        hd = self.has_data()
        v = ha or hb or hs or hd
        if v:
            return []
        else:
            return [(
                'xsf file must have animation, bands, structure, or data\n'
                'the current file is missing all of these'
                )]
        #end if
    #end def validity_checks


    # test needed
    def incorporate_structure(self, structure: Structure) -> None:
        s = deepcopy(structure)
        s.change_units('A')
        s.recenter()
        elem = []
        for e in s.elem:
            is_elem, e = Elements.is_element(e, return_element=True)
            if is_elem:
                elem.append(e.atomic_number)
            else:
                elem.append(0)
            #end if
        #end for
        self.filetype    = 'xsf'
        self.periodicity = 'crystal' # assumed
        self.primvec     = s.axes
        self.elem        = np.array(elem,dtype=int)
        self.pos         = s.pos
    #end def incorporate_structure


    def add_density(
        self,
        cell      : np.ndarray,
        density   : np.ndarray,
        name      : str                                             = 'density',
        corner    : np.ndarray | None                               = None,
        grid      : list[int] | tuple[int, ...] | np.ndarray | None = None,
        *,
        centered  : bool                                            = False,
        add_ghost : bool                                            = False,
        ) -> None:
        if corner is None:
            corner = np.zeros((3,),dtype=float)
        #end if
        if grid is None:
            grid = density.shape
        #end if
        grid    = np.array(grid,dtype=int)
        corner  = np.array(corner,dtype=float)
        cell    = np.array(cell  ,dtype=float)
        density = np.array(density,dtype=float)
        npe.reshape_inplace(density, tuple(grid))

        if centered: # shift corner by half a grid cell to center it
            dc = 0.5/grid
            dc = np.dot(dc,cell)
            corner += dc
        #end if

        if add_ghost: # add ghost points to make a 'general' xsf grid
            g = grid  # this is an extra shell of points in PBC
            d = density
            grid = g+1
            density = np.zeros(tuple(grid),dtype=float)
            density[:g[0],:g[1],:g[2]] = d[:,:,:] # volume copy
            density[   -1,:g[1],:g[2]] = d[0,:,:] # face copies
            density[:g[0],   -1,:g[2]] = d[:,0,:]
            density[:g[0],:g[1],   -1] = d[:,:,0]
            density[   -1,   -1,:g[2]] = d[0,0,:] # edge copies
            density[   -1,:g[1],   -1] = d[0,:,0]
            density[:g[0],   -1,   -1] = d[:,0,0]
            density[   -1,   -1,   -1] = d[0,0,0] # corner copy
            npe.reshape_inplace(density, tuple(grid))
        #end if

        self.data = obj()
        self.data[3] = obj()
        self.data[3][name] = obj()
        self.data[3][name][name] = obj(
            grid   = grid,
            corner = corner,
            cell   = cell,
            values = density
            )
    #end def add_density


    def get_density(self) -> obj:
        def first(d: obj) -> obj:
            return d[min(d.keys())]
        return first(first(first(self.data)))
    #end def get_density


    # test needed
    def change_units(self, in_unit: str, out_unit: str) -> None:
        fac = 1.0/convert(1.0,in_unit,out_unit)**3
        density = self.get_density()
        density.values *= fac
        if 'values_noghost' in density:
            density.values_noghost *= fac
        #end if
    #end def change_units


    # test needed
    def remove_ghost(self, density: obj | None = None) -> np.ndarray:
        if density is None:
            density = self.get_density()
        #end if
        if 'values_noghost' in density:
            return density.values_noghost
        #end if
        data = density.values

        # remove the ghost cells
        d = data
        g = np.array(d.shape,dtype=int)-1
        data = np.zeros(tuple(g),dtype=float)
        data[:,:,:] = d[:g[0],:g[1],:g[2]]
        density.values_noghost = data
        return data
    #end def remove_ghost


    # test needed
    def norm(
        self,
        density : obj | None = None,
        *,
        vnorm   : bool       = True,
        ) -> float:
        if density is None:
            density = self.get_density()
        #end if
        if 'values_noghost' not in density:
            self.remove_ghost(density)
        #end if
        data = density.values_noghost
        if vnorm:
            dV = det(density.cell)/data.size
        else:
            dV = 1.0
        #end if
        return data.ravel().sum()*dV
    #end def norm


    # test needed
    def line_data(
        self,
        dim     : int,
        density : obj | None = None,
        ) -> tuple[float, float]:
        if density is None:
            density = self.get_density()
        #end if
        if 'values_noghost' not in density:
            self.remove_ghost(density)
        #end if
        data = density.values_noghost
        dV = det(density.cell)/data.size
        dr = norm(density.cell[dim])/data.shape[dim]
        ndim = 3
        permute = dim!=0
        if permute:
            r = list(range(0,ndim))
            r.pop(dim)
            permutation = tuple([dim]+r)
            data = data.transpose(permutation)
        #end if
        s = data.shape
        npe.reshape_inplace(data, (s[0], s[1]*s[2]))
        line_data = data.sum(1)*dV/dr
        r_data = density.corner[dim] + dr*np.arange(len(line_data),dtype=float)
        return r_data,line_data
    #end def line_data


    def line_plot(self, dim: int, filepath: str | Path) -> None:
        r,d = self.line_data(dim)
        np.savetxt(filepath,np.array(list(zip(r,d))))
    #end def line_plot

    # test needed
    def interpolate_plane(
        self,
        r1         : list[float] | tuple[float, ...] | np.ndarray,
        r2         : list[float] | tuple[float, ...] | np.ndarray,
        r3         : list[float] | tuple[float, ...] | np.ndarray,
        density    : obj | None = None,
        meshsize   : int        = 50,
        fill_value : float      = 0,
        ) -> tuple[
            np.ndarray, np.ndarray, np.ndarray,
            np.ndarray, np.ndarray, np.ndarray,
            ]:
        if density is None:
            density = self.get_density()
        #end if

        dens_values = np.array(density.values)

        # Construct crystal meshgrid for dens
        da = 1./(density.grid[0]-1)
        db = 1./(density.grid[1]-1)
        dc = 1./(density.grid[2]-1)

        cry_corner = np.matmul(density.corner,np.linalg.inv(density.cell))
        a0  = cry_corner[0]
        b0  = cry_corner[1]
        c0  = cry_corner[2]

        ra = np.arange(a0, density.grid[0]*da, da)
        rb = np.arange(b0, density.grid[1]*db, db)
        rc = np.arange(c0, density.grid[2]*dc, dc)

        [mra, mrb, mrc] = np.meshgrid(ra, rb, rc)

        # 3d Interpolation on crystal coordinates
        from scipy.interpolate import RegularGridInterpolator
        g = RegularGridInterpolator((ra,rb,rc), dens_values, bounds_error=False,fill_value=fill_value)

        # Construct cartesian meshgrid for dens
        mrx,mry,mrz = np.array([mra,mrb,mrc]).T.dot(density.cell).T

        # First construct a basis (x'^,y'^,z'^) where z'^ is normal to the plane formed from ra, rb, and rc
        zph = np.cross((r2-r3),(r1-r3))
        zph = zph/np.linalg.norm(zph)
        yph = r2-r3
        yph = yph/np.linalg.norm(yph)
        xph = np.cross(yph,zph)

        # Positions in (x'^,y'^,z'^) basis
        rp1 = np.dot(r1,np.linalg.inv((xph,yph,zph)))
        rp2 = np.dot(r2,np.linalg.inv((xph,yph,zph)))
        rp3 = np.dot(r3,np.linalg.inv((xph,yph,zph)))

        # Meshgrid in (x'^,y'^,z'^) basis
        mrxp,mryp,mrzp = np.array([mrx,mry,mrz]).T.dot(np.linalg.inv([xph,yph,zph])).T

        # Generate mesh in (x'^,y'^,z'^) basis. Ensure all points are in cell.
        xp_min = np.amin(mrxp)
        xp_max = np.amax(mrxp)
        yp_min = np.amin(mryp)
        yp_max = np.amax(mryp)


        rpx = np.arange(xp_min,xp_max,(xp_max-xp_min)/meshsize)
        rpy = np.arange(yp_min,yp_max,(yp_max-yp_min)/meshsize)
        mrpx, mrpy = np.meshgrid(rpx,rpy)

        slice_dens = []
        for xpi in np.arange(xp_min,xp_max,(xp_max-xp_min)/meshsize):
            yline = []
            for ypi in np.arange(yp_min,yp_max,(yp_max-yp_min)/meshsize):
                # xpi,ypi,rp1[2] to crystal coords
                rcry = np.matmul( np.dot((xpi,ypi,rp1[2]),(xph,yph,zph)) , np.linalg.inv(density.cell))
                yline.extend(g(rcry))
                #end if
            #end for
            slice_dens.append(yline)
        #end for
        slice_dens = np.array(slice_dens).T

        # return the following...
        # slice_dens: density on slice
        # mrpx, mrpy: meshgrid for x',y' coordinates parallel to slice, i.e., (x'^,y'^) basis
        # rp1, rp2, rp3: Input positions in (x'^,y'^,z'^) basis
        return slice_dens, mrpx, mrpy, rp1, rp2, rp3
    #end def coordinatesToSlice
#end class XsfFile



class PoscarFile(StandardFile):

    sftype = 'POSCAR'

    def __init__(self, filepath: str | Path | None = None) -> None:
        self.description = None
        self.scale       = None
        self.axes        = None
        self.elem        = None
        self.elem_count  = None
        self.coord       = None
        self.pos         = None
        self.dynamic     = None
        self.vel_coord   = None
        self.vel         = None
        StandardFile.__init__(self,filepath)
    #end def __init__


    def assign_defaults(self) -> None:
        if self.description is None:
            self.description = 'System cell and coordinates'
        #end if
    #end def assign_defaults


    def validity_checks(self) -> list[str]:
        msgs = []
        if self.description is None:
            msgs.append('description is missing')
        elif not isinstance(self.description,str):
            msgs.append('description must be text')
        #end if
        if self.scale is None:
            msgs.append('scale is missing')
        elif not isinstance(self.scale,(float,int)):
            msgs.append('scale must be a real number')
        elif self.scale<0:
            msgs.append('scale must be greater than zero')
        #end if
        if self.axes is None:
            msgs.append('axes is missing')
        elif not isinstance(self.axes,np.ndarray):
            msgs.append('axes must be an array')
        elif self.axes.shape!=(3,3):
            msgs.append(f'axes must be a 3x3 array, shape provided is {self.axes.shape}')
        elif not isinstance(self.axes[0,0],float):
            msgs.append('axes must be an array of real numbers')
        #end if
        natoms = -1
        if self.elem_count is None:
            msgs.append('elem_count is missing')
        elif not isinstance(self.elem_count,np.ndarray):
            msgs.append('elem_count must be an array')
        elif len(self.elem_count)==0:
            msgs.append('elem_count array must contain at least one entry')
        elif not isinstance(self.elem_count[0],(int,np.int_)):
            msgs.append('elem_count must be an array of integers')
        else:
            if (self.elem_count<1).sum()>0:
                msgs.append('all elem_count entries must be greater than zero')
            #end if
            natoms = self.elem_count.sum()
        #end if
        if self.elem is not None: # presence depends on vasp version
            if not isinstance(self.elem,np.ndarray):
                msgs.append('elem must be an array')
            elif isinstance(self.elem_count,np.ndarray) and len(self.elem)!=len(self.elem_count):
                msgs.append('elem and elem_count arrays must be the same length')
            elif not isinstance(self.elem[0],str):
                msgs.append('elem must be an array of text')
            else:
                for e in self.elem:
                    iselem, e = Elements.is_element(e, return_element=True)
                    if not iselem:
                        msgs.append(f'elem entry "{e}" is not an element')
                    #end if
                #end for
            #end for
        #end if
        if self.coord is None:
            msgs.append('coord is missing')
        elif not isinstance(self.coord,str):
            msgs.append('coord must be text')
        #end if
        if self.pos is None:
            msgs.append('pos is missing')
        elif not isinstance(self.pos,np.ndarray):
            msgs.append('pos must be an array')
        elif natoms>0 and self.pos.shape!=(natoms,3):
            msgs.append(f'pos must be a {natoms}x3 array, shape provided is {self.pos.shape}')
        elif natoms>0 and not isinstance(self.pos[0,0],float):
            msgs.append('pos must be an array of real numbers')
        #end if
        if self.dynamic is not None: # dynamic is optional
            if not isinstance(self.dynamic,np.ndarray):
                msgs.append('dynamic must be an array')
            elif natoms>0 and self.dynamic.shape!=(natoms,3):
                msgs.append(f'dynamic must be a {natoms}x3 array, shape provided is {self.dynamic.shape}')
            elif natoms>0 and not isinstance(self.dynamic[0,0],bool):
                msgs.append('dynamic must be an array of booleans (true/false)')
            #end if
        #end if
        if self.vel_coord is not None: # velocities are optional
            if not isinstance(self.vel_coord,str):
                msgs.append('vel_coord must be text')
            #end if
        #end if
        if self.vel is not None: # velocities are optional
            if not isinstance(self.vel,np.ndarray):
                msgs.append('vel must be an array')
            elif natoms>0 and self.vel.shape!=(natoms,3):
                msgs.append(f'vel must be a {natoms}x3 array, shape provided is {self.vel.shape}')
            elif natoms>0 and not isinstance(self.vel[0,0],float):
                msgs.append('vel must be an array of real numbers')
            #end if
        #end if
        return msgs
    #end def validity_checks


    def read_text(self, text: str) -> None:
        read_poscar_chgcar(self,text)
    #end def read_text


    def write_text(self) -> str:
        text = ''
        if self.description is None:
            text += 'System cell and coordinates\n'
        else:
            text += self.description+'\n'
        #end if
        text += f' {self.scale}\n'
        for a in self.axes:
            text += ' {0:20.14f} {1:20.14f} {2:20.14f}\n'.format(*a)
        #end for
        if self.elem is not None:
            for e in self.elem:
                iselem, e = Elements.is_element(e, return_element=True)
                if not iselem:
                    msg = f'{e} is not an element'
                    raise NotAnElementError(msg)
                #end if
                text += e.symbol+' '
            #end for
            text += '\n'
        #end if
        for ec in self.elem_count:
            text += f' {ec}'
        #end for
        text += '\n'
        if self.dynamic is not None:
            text += 'selective dynamics\n'
        #end if
        text += self.coord+'\n'
        if self.dynamic is None:
            for p in self.pos:
                text += ' {0:20.14f} {1:20.14f} {2:20.14f}\n'.format(*p)
            #end for
        else:
            bm = self.bool_map
            for i in range(len(self.pos)):
                p = self.pos[i]
                d = self.dynamic[i]
                text += f' {p[0]:20.14f} {p[1]:20.14f} {p[2]:20.14f}  {bm[d[0]]}  {bm[d[1]]}  {bm[d[2]]}\n'
            #end for
        #end if
        if self.vel is not None:
            text += self.vel_coord+'\n'
            for v in self.vel:
                text += ' {0:20.14f} {1:20.14f} {2:20.14f}\n'.format(*v)
            #end for
        #end if
        return text
    #end def write_text


    def incorporate_xsf(self, xsf: XsfFile) -> None:
        if 'primvec' in xsf:
            axes = xsf.primvec.copy()
        #end if
        if 'convvec' in xsf:
            axes = xsf.convvec.copy()
        #end if
        elem = xsf.elem.copy()
        pos  = xsf.pos.copy()

        species        = []
        species_counts = []
        elem_indices   = []

        spec_set = set()
        for i in range(len(elem)):
            e = elem[i]
            if e not in spec_set:
                spec_set.add(e)
                species.append(e)
                species_counts.append(0)
                elem_indices.append([])
            #end if
            sindex = species.index(e)
            species_counts[sindex] += 1
            elem_indices[sindex].append(i)
        #end for

        elem_order = []
        for elem_inds in elem_indices:
            elem_order.extend(elem_inds)
        #end for

        pos = pos[elem_order]

        species_ind = species
        species = []
        for i in species_ind:
            species.append(Elements(i).symbol)
        #end for

        self.scale      = 1.0
        self.axes       = axes
        self.elem       = np.array(species,dtype=str)
        self.elem_count = np.array(species_counts,dtype=int)
        self.coord      = 'cartesian'
        self.pos        = pos

        self.assign_defaults()
    #end def incorporate_xsf
#end class PoscarFile



class ChgcarFile(StandardFile):

    sftype = 'CHGCAR'

    def __init__(self, filepath: str | Path | None = None) -> None:
        self.poscar         = None
        self.grid           = None
        self.charge_density = None
        self.spin_density   = None
        StandardFile.__init__(self,filepath)
    #end def __init__


    def validity_checks(self) -> list[str]:
        msgs = []
        if self.poscar is None:
            msgs.append('poscar elements are missing')
        elif not isinstance(self.poscar,PoscarFile):
            msgs.append('poscar is not an instance of PoscarFile')
        else:
            msgs.extend(self.poscar.validity_checks())
        #end if
        if self.grid is None:
            msgs.append('grid is missing')
        elif not isinstance(self.grid,np.ndarray):
            msgs.append('grid must be an array')
        elif len(self.grid)!=3 or self.grid.size!=3:
            msgs.append('grid must have 3 entries')
        elif not isinstance(self.grid[0],(int,np.int_)):
            msgs.append('grid must be an array of integers')
        elif (self.grid<1).sum()>0:
            msgs.append('all grid entries must be greater than zero')
        #end if
        if self.grid is not None:
            ng = self.grid.prod()
        #end if
        if self.charge_density is None:
            msgs.append('charge_density is missing')
        elif not isinstance(self.charge_density,np.ndarray):
            msgs.append('charge_density must be an array')
        elif len(self.charge_density)!=ng:
            msgs.append(f'charge_density must have {ng} entries ({len(self.charge_density)} present by length)')
        elif self.charge_density.size!=ng:
            msgs.append(f'charge_density must have {ng} entries ({self.charge_density.size} present by size)')
        elif not isinstance(self.charge_density[0],float):
            msgs.append('charge_density must be an array of real numbers')
        #end if
        if self.spin_density is not None: # spin density is optional
            if not isinstance(self.spin_density,np.ndarray):
                msgs.append('spin_density must be an array')
            elif len(self.spin_density)!=ng:
                msgs.append(f'spin_density must have {ng} entries ({len(self.spin_density)} present)')
            elif self.spin_density.size!=ng and self.spin_density.shape!=(ng,3):
                msgs.append(f'non-collinear spin_density must be a {ng}x3 array, shape provided: {self.spin_density.shape}')
            elif not isinstance(self.spin_density.ravel()[0],float):
                msgs.append('spin_density must be an array of real numbers')
            #end if
        #end if
        return msgs
    #end def validity_checks


    def read_text(self, text: str) -> None:
        read_poscar_chgcar(self,text)
    #end def read_text


    def write_text(self) -> str:
        text = self.poscar.write_text()
        text+= '\n {0} {1} {2}\n'.format(*self.grid)
        densities = [self.charge_density]
        if self.spin_density is not None:
            if self.spin_density.size==self.charge_density.size:
                densities.append(self.spin_density)
            else:
                for i in range(3):
                    densities.append(self.spin_density[:,i])
                #end for
            #end if
        #end if
        n=0
        for dens in densities:
            for d in dens:
                text += f'{d:20.12E}'
                n+=1
                if n%5==0:
                    text+='\n'
                #end if
            #end for
        #end for
        return text
    #end def write_text


    def incorporate_xsf(self, xsf: XsfFile) -> None:
        poscar = PoscarFile()
        poscar.incorporate_xsf(xsf)
        density = deepcopy(xsf.remove_ghost())
        self.poscar         = poscar
        self.grid           = np.array(density.shape,dtype=int)
        self.charge_density = density.ravel(order='F')
        self.check_valid()
    #end def incorporate_xsf
#end class ChgcarFile



def read_poscar_chgcar(host: PoscarFile | ChgcarFile, text: str) -> None:
    is_poscar = isinstance(host,PoscarFile)
    is_chgcar = isinstance(host,ChgcarFile)
    if not is_poscar and not is_chgcar:
        msg = (
            'read_poscar_chgcar must be used in conjunction with PoscarFile or ChgcarFile objects only\n'
            f'encountered object of type: {host.__class__.__name__}'
            )
        raise TypeError(msg)
    #end if

    # read lines and remove fortran comments
    raw_lines = text.splitlines()
    lines = []
    for line in raw_lines:
        # remove fortran comments
        cloc1 = line.find('!')
        cloc2 = line.find('#')
        has1  = cloc1!=-1
        has2  = cloc2!=-1
        if has1 or has2:
            if has1 and has2:
                cloc = min(cloc1,cloc2)
            elif has1:
                cloc = cloc1
            else:
                cloc = cloc2
            #end if
            line = line[:cloc]
        #end if
        lines.append(line.strip())
    #end for

    # extract file information
    nlines = len(lines)
    min_lines = 8
    if nlines<min_lines:
        msg = (
            f'file {host.filepath} must have at least {min_lines} lines\n'
            f'only {nlines} lines found'
            )
        raise FileFormatError(msg)
    #end if
    description = lines[0]
    dim = 3
    scale = float(lines[1].strip())
    axes = np.empty((dim,dim))
    axes[0] = np.array(lines[2].split(),dtype=float)
    axes[1] = np.array(lines[3].split(),dtype=float)
    axes[2] = np.array(lines[4].split(),dtype=float)
    tokens = lines[5].split()
    if tokens[0].isdigit():
        counts = np.array(tokens,dtype=int)
        elem   = None
        lcur   = 6
    else:
        elem   = np.array(tokens,dtype=str)
        counts = np.array(lines[6].split(),dtype=int)
        lcur   = 7
    #end if

    if lcur<len(lines) and len(lines[lcur])>0:
        c = lines[lcur].lower()[0]
        lcur+=1
    else:
        msg = f'file {host.filepath} is incomplete (missing positions)'
        raise FileFormatError(msg)
    #end if
    selective_dynamics = c=='s'
    if selective_dynamics: # Selective dynamics
        if lcur<len(lines) and len(lines[lcur])>0:
            c = lines[lcur].lower()[0]
            lcur+=1
        else:
            msg = f'file {host.filepath} is incomplete (missing positions)'
            raise FileFormatError(msg)
        #end if
    #end if
    cartesian = c=='c' or c=='k'
    if cartesian:
        coord = 'cartesian'
    else:
        coord = 'direct'
    #end if
    npos = counts.sum()
    if lcur+npos>len(lines):
        msg = f'file {host.filepath} is incomplete (missing positions)'
        raise FileFormatError(msg)
    #end if
    spos = []
    for i in range(npos):
        spos.append(lines[lcur+i].split())
    #end for
    lcur += npos
    spos = np.array(spos)
    pos  = np.array(spos[:,0:3],dtype=float)
    if selective_dynamics:
        dynamic = np.array(spos[:,3:6],dtype=str)
        dynamic = dynamic=='T'
    else:
        dynamic = None
    #end if
    def is_empty(
        lines : list[str],
        start : int | None = None,
        end   : int | None = None,
        ) -> bool:
        if start is None:
            start = 0
        #end if
        if end is None:
            end = len(lines)
        #end if
        is_empty = True
        for line in lines[start:end]:
            is_empty &= len(line)==0
        #end for
        return is_empty
    #end def is_empty

    # velocities may be present for poscar
    #   assume they are not for chgcar
    if is_poscar and lcur<len(lines) and not is_empty(lines,lcur):
        cline = lines[lcur].lower()
        lcur+=1
        if lcur+npos>len(lines):
            msg = f'file {host.filepath} is incomplete (missing velocities)'
            raise FileFormatError(msg)
        #end if
        cartesian = len(cline)>0 and (cline[0]=='c' or cline[0]=='k')
        if cartesian:
            vel_coord = 'cartesian'
        else:
            vel_coord = 'direct'
        #end if
        svel = []
        for i in range(npos):
            svel.append(lines[lcur+i].split())
        #end for
        lcur += npos
        vel = np.array(svel,dtype=float)
    else:
        vel_coord = None
        vel = None
    #end if

    # grid data is present for chgcar
    if is_chgcar:
        lcur+=1
        if lcur<len(lines) and len(lines[lcur])>0:
            grid = np.array(lines[lcur].split(),dtype=int)
            lcur+=1
        else:
            msg = f'file {host.filepath} is incomplete (missing grid)'
            raise FileFormatError(msg)
        #end if
        if lcur<len(lines):
            ng = grid.prod()
            density = []
            for line in lines[lcur:]:
                density.extend(line.split())
            #end for
            if len(density)>0:
                def is_float(val: str) -> bool:
                    try:
                        _ = float(val)
                        return True
                    except:
                        return False
                    #end try
                #end def is_float
                # remove anything but the densities (e.g. augmentation charges)
                n=0
                while is_float(density[n]):
                    n+=ng
                    if n+ng>=len(density):
                        break
                    #end if
                #end while
                density = np.array(density[:n],dtype=float)
            else:
                msg = f'file {host.filepath} is incomplete (missing density)'
                raise FileFormatError(msg)
            #end if
            if density.size%ng!=0:
                msg = (
                    'number of density data entries is not a multiple of the grid\n'
                    f'grid shape: {grid}\n'
                    f'grid size: {ng}\n'
                    f'density size: {density.size}'
                    )
                raise FileFormatError(msg)
            #end if
            ndens = density.size//ng
            if ndens==1:
                charge_density = density
                spin_density   = None
            elif ndens==2:
                charge_density = density[:ng]
                spin_density   = density[ng:]
            elif ndens==4:
                charge_density = density[:ng]
                spin_density   = np.empty((ng,3),dtype=float)
                for i in range(3):
                    spin_density[:,i] = density[(i+1)*ng:(i+2)*ng]
                #end for
            else:
                msg = (
                    'density data must be present for one of the following situations\n'
                    '  1) charge density only (1 density)\n'
                    '  2) charge and collinear spin densities (2 densities)\n'
                    '  3) charge and non-collinear spin densities (4 densities)\n'
                    f'number of densities found: {ndens}'
                    )
                raise FileFormatError(msg)
            #end if
        else:
            msg = f'file {host.filepath} is incomplete (missing density)'
            raise FileFormatError(msg)
        #end if
    #end if

    if is_poscar:
        poscar = host
    elif is_chgcar:
        poscar = PoscarFile()
    #end if

    poscar.update(
        description = description,
        scale       = scale,
        axes        = axes,
        elem        = elem,
        elem_count  = counts,
        coord       = coord,
        pos         = pos,
        dynamic     = dynamic,
        vel_coord   = vel_coord,
        vel         = vel
        )

    if is_chgcar:
        host.update(
            poscar         = poscar,
            grid           = grid,
            charge_density = charge_density,
            spin_density   = spin_density,
            )
    #end if
#end def read_poscar_chgcar
