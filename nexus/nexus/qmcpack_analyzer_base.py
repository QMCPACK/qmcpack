##################################################################
##  (c) Copyright 2015-  by Jaron T. Krogel                     ##
##################################################################


#====================================================================#
#  qmcpack_analyzer_base.py                                          #
#    Data object and analyzer base classes for QmcpackAnalyzer.      #
#    Maintains data global to these classes.                         #
#                                                                    #
#  Content summary:                                                  #
#    QAobject                                                        #
#      Base class for all QMCPACK analyzer components.               #
#      Exposes settings options to the user.                         #
#                                                                    #
#    Checks                                                          #
#      Class to assess overall validity based on stored results of   #
#      many checks (boolean values). Only use so far is to validate  #
#      the structure of Trace files. See qmcpack_method_analyzers.py.#
#                                                                    #
#    Plotter                                                         #
#      Wrapper class for mayavi visualization of isosurfaces and     #
#      surface slices. Previously used to visualize energy densities.#
#      See qmcpack_quantity_analyzers.py and spacegrid.py.           #
#                                                                    #
#    QAdata                                                          #
#      Represents stored data from QMCPACK's output files.           #
#      Classification marks it as a target for potential merging,    #
#      e.g. twist averaging.                                         #
#                                                                    #
#    QAHDFdata                                                       #
#      Specialization of QAdata for data from HDF files.             #
#                                                                    #
#    QAanalyzer                                                      #
#      Base class for analyzer classes. Analyzers load and analyze   #
#      data. Base class functionality includes recursive traversal   #
#      of nested analyzer object structures for loading and          #
#      analyzing data.                                               #
#                                                                    #
#====================================================================#


from __future__ import annotations

import numpy as np

from .developer import DevBase, obj
from .hdfreader import HDFgroup
from .numerics import surface_normals

type Num      = int | float | np.integer | np.floating
type Contours = int | list[Num]
type Dims     = tuple[int, int, int] | list[int] | np.ndarray


class Plotter(DevBase):
    def __init__(self) -> None:
        self.initialized = False
    #end def __init__

    def ensure_init(self) -> None:
        if not self.initialized:
            from enthought.mayavi import mlab
            from enthought.tvtk.api import tvtk
            self.mlab = mlab
            self.tvtk = tvtk

            self.show   = mlab.show
            self.plot3d = mlab.plot3d
            self.mesh   = mlab.mesh

            self.initialized = True
        #end if
    #end def ensure_init
    def isosurface(
        self,
        points     : np.ndarray,
        scalars    : np.ndarray,
        contours   : Contours,
        dimensions : Dims,
        name       : str = 'val',
        ) -> None:
        self.ensure_init()
        mlab = self.mlab
        tvtk = self.tvtk
        sg=tvtk.StructuredGrid(dimensions=dimensions,points=points)
        sg.point_data.scalars = scalars
        sg.point_data.scalars.name = name
        d = mlab.pipeline.add_dataset(sg)
        iso = mlab.pipeline.iso_surface(d)
        if isinstance(contours,int):
            iso.contour.number_of_contours = contours
        elif isinstance(contours,list):
            iso.contour.auto_contours = False
            iso.contour.contours = contours
        else:
            msg = (
                'isosurface contours must be an int or list\n'
                '  a '+str(type(contours))+' was provided instead'
                )
            raise TypeError(msg)
        #end if
    #end def isosurface
    def surface_slice(
        self,
        x       : np.ndarray,
        y       : np.ndarray,
        z       : np.ndarray,
        scalars : np.ndarray,
        options : obj | None = None,
        ) -> None:
        scale = 1.0
        opacity= 1.0
        if options is not None:
            if 'norm_height' in options:
                scale = options.norm_height/abs(scalars.max())
            if 'scale' in options:
                scale = options.scale
            if 'opacity' in options:
                opacity = options.opacity
        #end if
        self.ensure_init()

        self.mesh(x,y,z,opacity=.2)
        surfnorm = scale*surface_normals(x,y,z)
        xs=x.copy()
        ys=y.copy()
        zs=z.copy()
        xs[...] = x[...] + surfnorm[...,0]*scalars[...]
        ys[...] = y[...] + surfnorm[...,1]*scalars[...]
        zs[...] = z[...] + surfnorm[...,2]*scalars[...]
        self.mesh(xs,ys,zs,scalars=scalars,opacity=opacity)
    #end def surface_slice
#end class Plotter



class QAobj_base(DevBase):
    pass
#end class QAobj_base


class QAobject(QAobj_base):

    _global = obj()
    _global.dynamic_methods_objects=[]

    plotter = Plotter()

    opt_methods = frozenset({'opt','linear','cslinear'})

    def __init__(self) -> None:
        return
    #end def __init__

    @staticmethod
    def condense_name(name: str) -> str:
        return name.strip().lower().replace(' ','_').replace('-','_').replace('__','_')
    #end def condense_name


    def _register_dynamic_methods(self) -> None:
        QAobject._global.dynamic_methods_objects.append(self)
    #end def _register_dynamic_methods

    def _unlink_dynamic_methods(self) -> None:
        for o in QAobject._global.dynamic_methods_objects:
            o._unset_dynamic_methods()
        #end for
    #end def _unlink_dynamic_methods

    def _relink_dynamic_methods(self) -> None:
        for o in QAobject._global.dynamic_methods_objects:
            o._reset_dynamic_methods()
        #end for
    #end def _relink_dynamic_methods


    _allowed_settings = frozenset({'optimize'})
    _default_settings = obj(
        #optimize = 'variance'
        optimize = 'lastcost'
        #optimize = 'energy_within_variance_tol'  # also ewvt
        )
    for k,v in _default_settings.items():
        setattr(QAobj_base,k,v)
    @classmethod
    def settings(cls, **kwargs: object) -> None:
        vars = set(kwargs.keys())
        invalid = vars-cls._allowed_settings
        if len(invalid)>0:
            allowed = list(cls._allowed_settings)
            allowed.sort()
            invalid = list(invalid)
            invalid.sort()
            msg = (
                'attempted to set unknown variables\n'
                f'  unknown variables: {invalid}\n'
                f'  valid options are: {allowed}'
                )
            raise ValueError(msg)
        #end if
        for k,v in kwargs.items():
            setattr(QAobj_base,k,v)
    #end settings
#end class QAobject



class Checks(DevBase):
    def __init__(self, label: str = '') -> None:
        self._label = label
        self._exclusions = set()
    #end def __init__
    def exclude(self, value: object) -> None:
        self._exclusions.add(value)
    #end def exclude

    def valid(self) -> bool:
        valid = True
        for name,value in self.items():
            if not (isinstance(name,str) and name.startswith('_')):
                if value not in self._exclusions:
                    valid = valid and value
                #end if
            #end if
        #end if
        self._valid = valid
        return valid
    #end def valid

    def write(self, pad: str = '') -> None:
        pad2 = pad+'  '
        if '_valid' not in self:
            self.valid()
        #end if
        valid = self._valid
        if valid:
            self.nxs_print(pad+self._label+' is valid')
        else:
            self.nxs_print(pad+self._label+' is invalid')
            for name,value in self.items():
                if not (isinstance(name,str) and name.startswith('_')):
                    if value in self._exclusions:
                        self.nxs_print(pad2+name+' could not be checked')
                    elif value:
                        self.nxs_print(pad2+name+' is valid')
                    else:
                        self.nxs_print(pad2+name+' is invalid')
                    #end if
                #end if
            #end for
        #end if
    #end def write
#end class Checks




class QAinformation(obj):
    pass
#end class QAinformation



class QAdata(QAobject):
    def zero(self) -> None:
        for value in self.values():
            value[:] = 0
        #end for
        #self.sum()
    #end def zero

    def minsize(self, other: QAdata) -> None:
        for name,value in self.items():
            if name in other:
                self[name] = np.resize(value,np.minimum(value.shape,other[name].shape))
            else:
                msg = name+' not found in minsize partner'
                raise KeyError(msg)
            #end if
        #end for
        #self.sum()
    #end def minsize

    def accumulate(self, other: QAdata) -> None:
        for name,value in self.items():
            if name in other:
                value += other[name][0:len(value)]
            else:
                msg = name+' not found in accumulate partner'
                raise KeyError(msg)
            #end if
        #end for
        #self.sum()
    #end def accumulate

    def normalize(self, normalization: int) -> None:
        for value in self.values():
            value/=normalization
        #end for
        #self.sum()
    #end def normalize


    def sum(self) -> None:
        s = 0
        for value in self.values():
            s+=value.sum()
        #end for
        print(f'                sum = {s}')
    #end def sum
#end class QAdata



class QAHDFdata(QAdata):
    def zero(self) -> None:
        for value in self.values():
            if isinstance(value,HDFgroup):
                value.zero('value','value_squared')
            #end if
        #end for
    #end def zero

    def minsize(self, other: QAdata) -> None:
        for name,value in self.items():
            if isinstance(value,HDFgroup):
                if name in other and isinstance(other[name],HDFgroup):
                    value.minsize(other[name],'value','value_squared')
                else:
                    msg = name+' not found in minsize partner'
                    raise KeyError(msg)
                #end if
            #end if
        #end for
    #end def minsize

    def accumulate(self, other: QAdata) -> None:
        for name,value in self.items():
            if isinstance(value,HDFgroup):
                if name in other and isinstance(other[name],HDFgroup):
                    value.accumulate(other[name],'value','value_squared')
                else:
                    msg = name+' not found in accumulate partner'
                    raise KeyError(msg)
                #end if
            #end if
        #end for
    #end def accumulate

    def normalize(self, normalization: int) -> None:
        for value in self.values():
            if isinstance(value,HDFgroup):
                value.normalize(normalization,'value','value_squared')
            #end if
        #end for
    #end def normalize
#end class QAHDFdata




class QAanalyzer(QAobject):

    verbose_vlog = False

    capabilities = None
    request      = None
    run_info     = None
    method_info  = None

    opt_methods = frozenset({'opt','linear','cslinear'})
    vmc_methods = frozenset({'vmc','vmc_batch'})
    dmc_methods = frozenset({'dmc','dmc_batch'})


    def __init__(self, nindent: int = 0) -> None:
        self.info = QAinformation(
            initialized = False,
            data_loaded = False,
            analyzed    = False,
            failed      = False,
            nindent     = nindent
            )
        self.vlog('building '+self.__class__.__name__)
    #end def __init__

    def subindent(self) -> int:
        return self.info.nindent+1
    #end def indent

    def vlog(self, msg: str, n: int = 0) -> None:
        if QAanalyzer.verbose_vlog:
            self.nxs_print(msg,n=self.info.nindent+n)
        #end if
    #end def vlog
    def reset_indicators(
        self,
        initialized : bool | None = None,
        data_loaded : bool | None = None,
        analyzed    : bool | None = None,
        ) -> None:
        if initialized is not None:
            self.info.initialized = initialized
        #end if
        if data_loaded is not None:
            self.info.data_loaded = data_loaded
        #end if
        if analyzed is not None:
            self.info.analyzed = analyzed
        #end if
    #end def reset_indicators
    def init_sub_analyzers(self) -> None:
        raise NotImplementedError
    #end def init_sub_analyzers

    def load_data_local(self) -> None:
        pass
    #end def load_data_local

    def remove_data_local(self) -> None:
        if 'data' in self:
            del self.data
        #end if
    #end def remove_data_local

    def analyze_local(self) -> None:
        pass
    #end def analyze_local

    def set_global_info(self) -> None:
        pass
    #end def set_global_info

    def unset_global_info(self) -> None:
        pass
    #end def unset_global_info

    #def traverse(self,function,block_name=None,callpost=True,**kwargs):
    #    if not callpost:
    #        cls.__dict__[func_name](self,**kwargs)
    #    #end if
    #    if block_name is None or not self.info[block_name]:
    #        for name,value in self.items():
    #            if isinstance(value,QAanalyzer):
    #                value.traverse(value,func_name,block_name,callpost,**kwargs)
    #            elif isinstance(value,QAanalyzerCollection):
    #                for n,v in value.items():
    #                    if isinstance(v,QAanalyzer):
    #                        v.traverse(v,func_name,block_name,callpost,**kwargs)
    #                    #end if
    #                #end for
    #            #end if
    #        #end for
    #    #end if
    #    if block_name is not None:
    #        self.info[block_name] = True
    #    #end if
    #    if callpost:
    #        cls.__dict__[func_name](self,**kwargs)
    #    #end if
    ##end def traverse
    def propagate_indicators(self, **kwargs: object) -> None:
        self.reset_indicators(**kwargs)
        for value in self.values():
            if isinstance(value,QAanalyzer):
                value.propagate_indicators(**kwargs)
            elif isinstance(value,QAanalyzerCollection):
                for v in value.values():
                    if isinstance(v,QAanalyzer):
                        v.propagate_indicators(**kwargs)
                    #end if
                #end for
            #end if
        #end for
    #end def propagate_indicators

    def load_data(self) -> None:
        if not self.info.data_loaded:
            self.vlog('loading '+self.__class__.__name__+' data',n=1)
            self.load_data_local()
            self.info.data_loaded = True
        #end if
        for value in self.values():
            if isinstance(value,QAanalyzer):
                value.load_data()
            elif isinstance(value,QAanalyzerCollection):
                for v in value.values():
                    if isinstance(v,QAanalyzer):
                        v.load_data()
                    #end if
                #end for
            #end if
        #end for
    #end def load_data

    def analyze(
        self,
        *,
        force : bool = False,
        ) -> None:
        self.set_global_info()
        if not self.info.data_loaded:
            self.load_data_local()
            self.info.data_loaded = True
        #end if
        for value in self.values():
            if isinstance(value,QAanalyzer):
                value.analyze(force=force)
            elif isinstance(value,QAanalyzerCollection):
                for v in value.values():
                    if isinstance(v,QAanalyzer):
                        v.analyze(force=force)
                    #end if
                #end for
            #end if
        #end for
        if not self.info.analyzed or force:
            self.vlog(f'analyzing {self.__class__.__name__} data',n=1)
            self.analyze_local()
            self.info.analyzed = True
        #end if
        self.unset_global_info()
    #end def analyze


    def remove_data(self) -> None:
        self.vlog('removing '+self.__class__.__name__+' data',n=1)
        names = list(self.keys())
        for name in names:
            if isinstance(self[name],QAdata):
                del self[name]
            #end if
        #end for
        for value in self.values():
            if isinstance(value,QAanalyzer):
                value.remove_data()
            elif isinstance(value,QAanalyzerCollection):
                for v in value.values():
                    if isinstance(v,QAanalyzer):
                        v.remove_data()
                    #end if
                #end for
            #end if
        #end for
    #end def remove_data


    def zero_data(self) -> None:
        self.vlog('zeroing '+self.__class__.__name__+' data',n=1)
        for value in self.values():
            if isinstance(value,QAdata):
                value.zero()
            #end if
        #end if
        for value in self.values():
            if isinstance(value,QAanalyzer):
                value.zero_data()
            elif isinstance(value,QAanalyzerCollection):
                for v in value.values():
                    if isinstance(v,QAanalyzer):
                        v.zero_data()
                    #end if
                #end for
            #end if
        #end for
    #end def zero_data


    def minsize_data(self, other: QAanalyzer) -> None:
        self.vlog('minsizing '+self.__class__.__name__+' data',n=1)
        for name,value in self.items():
            if isinstance(value,QAdata):
                if name in other and isinstance(other[name],value.__class__):
                    value.minsize(other[name])
                else:
                    msg = 'data '+name+' not found in minsize_data partner'
                    raise KeyError(msg)
                #end if
            #end if
        #end if
        for name,value in self.items():
            if isinstance(value,QAanalyzer):
                if name in other and isinstance(other[name],value.__class__):
                    ovalue = other[name]
                else:
                    msg = 'analyzer '+name+' not found in minsize_data partner'
                    raise KeyError(msg)
                #end if
                value.minsize_data(ovalue)
            elif isinstance(value,QAanalyzerCollection):
                if name in other and isinstance(other[name],QAanalyzerCollection):
                    ovalue = other[name]
                else:
                    msg = 'collection '+name+' not found in minsize_data partner'
                    raise KeyError(msg)
                #end if
                for n,v in value.items():
                    if isinstance(v,QAanalyzer):
                        if n in ovalue and isinstance(ovalue[n],v.__class__):
                            ov = ovalue[n]
                        else:
                            msg = 'analyzer '+n+' not found in minsize_data partner collection '+name
                            raise KeyError(msg)
                        #end if
                        v.minsize_data(ov)
                    #end if
                #end for
            #end if
        #end for
    #end def minsize_data


    def accumulate_data(self, other: QAanalyzer) -> None:
        self.vlog('accumulating '+self.__class__.__name__+' data',n=1)
        for name,value in self.items():
            if isinstance(value,QAdata):
                if name in other and isinstance(other[name],value.__class__):
                    value.accumulate(other[name])
                else:
                    msg = 'data '+name+' not found in accumulate_data partner'
                    raise KeyError(msg)
                #end if
            #end if
        #end if
        for name,value in self.items():
            if isinstance(value,QAanalyzer):
                if name in other and isinstance(other[name],value.__class__):
                    ovalue = other[name]
                else:
                    msg = 'analyzer '+name+' not found in accumulate_data partner'
                    raise KeyError(msg)
                #end if
                value.accumulate_data(ovalue)
            elif isinstance(value,QAanalyzerCollection):
                if name in other and isinstance(other[name],QAanalyzerCollection):
                    ovalue = other[name]
                else:
                    msg = 'collection '+name+' not found in accumulate_data partner'
                    raise KeyError(msg)
                #end if
                for n,v in value.items():
                    if isinstance(v,QAanalyzer):
                        if n in ovalue and isinstance(ovalue[n],v.__class__):
                            ov = ovalue[n]
                        else:
                            msg = 'analyzer '+n+' not found in accumulate_data partner collection '+name
                            raise KeyError(msg)
                        #end if
                        v.accumulate_data(ov)
                    #end if
                #end for
            #end if
        #end for
    #end def accumulate_data


    def normalize_data(self, normalization: int) -> None:
        self.vlog('normalizing '+self.__class__.__name__+' data',n=1)
        for value in self.values():
            if isinstance(value,QAdata):
                value.normalize(normalization)
            #end if
        #end if
        for value in self.values():
            if isinstance(value,QAanalyzer):
                value.normalize_data(normalization)
            elif isinstance(value,QAanalyzerCollection):
                for v in value.values():
                    if isinstance(v,QAanalyzer):
                        v.normalize_data(normalization)
                    #end if
                #end for
            #end if
        #end for
    #end def normalize_data

#end class QAanalyzer



class QAanalyzerCollection(QAobject):
    pass
#end class QAanalyzerCollection
