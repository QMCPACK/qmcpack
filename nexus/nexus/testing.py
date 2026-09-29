from __future__ import annotations


from pathlib import Path

type Num         = int | float | np.float64 | np.int64
type TextDiffRet = bool | np.bool_ | tuple[bool | np.bool_, dict, dict]

try:
    import numpy as np
    if np.lib.NumpyVersion(np.__version__) >= '2.0.0b1':
        np.set_printoptions(legacy="1.25")
    numpy_available = True
except:
    numpy_available = False
#end try

from .developer import obj


def_atol =  0.0
def_rtol = 1e-6


# determine if two floats differ
def float_diff(
    v1   : Num,
    v2   : Num,
    atol : float = def_atol,
    rtol : float = def_rtol,
    ) -> bool | np.bool_:
    return np.abs(v1-v2)>atol+rtol*np.abs(v2)
#end def float_diff


# determine if two values differ
def value_diff(
    v1           : object,
    v2           : object,
    atol         : float = def_atol,
    rtol         : float = def_rtol,
    *,
    int_as_float : bool  = False,
    ) -> bool | np.bool_:
    diff = False
    v1_bool  = isinstance(v1,(bool,np.bool_))
    v2_bool  = isinstance(v2,(bool,np.bool_))
    v1_int   = isinstance(v1,(int,np.int_)) and not v1_bool
    v2_int   = isinstance(v2,(int,np.int_)) and not v2_bool
    v1_float = isinstance(v1,(float,np.float64))
    v2_float = isinstance(v2,(float,np.float64))
    v1_str   = isinstance(v1,(str,np.bytes_))
    v2_str   = isinstance(v2,(str,np.bytes_))
    if id(v1)==id(v2):
        pass
    elif int_as_float and (v1_int or v1_float) and (v2_int or v2_float):
        diff = float_diff(v1,v2,atol=atol,rtol=rtol)
    elif v1_float and v2_float:
        diff = float_diff(v1,v2,atol=atol,rtol=rtol)
    elif v1_int and v2_int:
        diff = v1!=v2
    elif (v1_bool or v1_str) and (v2_bool or v2_str):
        diff = v1!=v2
    elif not isinstance(v1,type(v2)) or not isinstance(v2,type(v1)):
        diff = True
    elif isinstance(v1,(list,tuple)):
        v1 = np.array(v1,dtype=object).ravel()
        v2 = np.array(v2,dtype=object).ravel()
        if len(v1)!=len(v2):
            diff = True
        else:
            for vv1,vv2 in zip(v1,v2):
                diff |= value_diff(vv1,vv2,atol,rtol,int_as_float=int_as_float)
            #end for
        #end if
    elif isinstance(v1,np.ndarray):
        v1 = v1.ravel()
        v2 = v2.ravel()
        if len(v1)!=len(v2):
            diff = True
        else:
            for vv1,vv2 in zip(v1,v2):
                diff |= value_diff(vv1,vv2,atol,rtol,int_as_float=int_as_float)
            #end for
        #end if
    elif isinstance(v1,dict):
        k1 = v1.keys()
        k2 = v2.keys()
        if set(k1)!=set(k2):
            diff = True
        else:
            for k in k1:
                diff |= value_diff(v1[k],v2[k],atol,rtol,int_as_float=int_as_float)
            #end for
        #end if
    elif isinstance(v1,set):
        diff = v1!=v2
    elif v1 is None and v2 is None:
        diff = False
    elif hasattr(v1,'__len__') and hasattr(v2,'__len__') and len(v1)==0 and len(v2)==0:
        pass
    else:
        diff = True # unsupported types
    #end if
    return diff
#end def value_diff



def dict_serialize(
    d         : dict | obj,
    serial    : dict | obj | None             = None,
    path      : str | None                    = None,
    dict_type : type[dict] | type[obj] | None = None,
    ) -> dict | obj | None:
    # serialize a dict-like object (flat string_path-value mapping)
    if dict_type is None:
        dict_type = d.__class__
    first = serial is None
    if first:
        serial = dict_type()
        path = ''
    for k,v in d.items():
        p = path+str(k)
        if hasattr(v,'items') and callable(getattr(v,'items')) and not isinstance(v,type):
            if len(v)==0:
                serial[p]=dict_type()
            else:
                dict_serialize(v,serial,p+'/',dict_type)
        else:
            serial[p]=v
    if first:
        return serial
#end def dict_serialize



# determine if two objects differ
def object_diff(
    o1           : dict | obj,
    o2           : dict | obj,
    atol         : float = def_atol,
    rtol         : float = def_rtol,
    *,
    int_as_float : bool  = False,
    full         : bool  = False,
    bypass       : bool  = False,
    ) -> bool | tuple[bool, dict[str, np.ndarray], dict[str, np.ndarray]]:
    diff1 = dict()
    diff2 = dict()
    if not bypass:
        o1 = dict_serialize(o1,dict_type=dict)
        o2 = dict_serialize(o2,dict_type=dict)
    #end if
    keys1 = set(o1.keys())
    keys2 = set(o2.keys())
    ku1   = keys1 - keys2
    ku2   = keys2 - keys1
    km    = keys1 & keys2
    for k in ku1:
        diff1[k] = o1[k]
    #end for
    for k in ku2:
        diff2[k] = o2[k]
    #end for
    for k in km:
        v1 = o1[k]
        v2 = o2[k]
        if value_diff(v1,v2,atol,rtol,int_as_float=int_as_float):
            diff1[k] = v1
            diff2[k] = v2
        #end if
    #end for
    diff = len(diff1)!=0 or len(diff2)!=0
    if not full:
        return diff
    else:
        return diff,diff1,diff2
    #end if
#end def object_diff


# determine if two text blocks differ
def read_text_value(s: str) -> float | str:
    v = s
    try:
        vi = int(s)
    except:
        try:
            v = float(s)
        except:
            pass
        #end try
    #end try
    return v
#end def read_text_value

def read_text_tokens(t: str) -> list[float | str]:
    tokens = []
    for v in t.split():
        tokens.append(read_text_value(v))
    #end for
    return tokens
#end def read_text_tokens

def text_diff(
    t1           : str,
    t2           : str,
    atol         : float = def_atol,
    rtol         : float = def_rtol,
    *,
    int_as_float : bool  = False,
    full         : bool  = False,
    by_line      : bool  = False,
    ) -> TextDiffRet:
    t1 = t1.replace(',',' , ')
    t2 = t2.replace(',',' , ')
    tokens1 = read_text_tokens(t1)
    tokens2 = read_text_tokens(t2)
    diff = value_diff(tokens1,tokens2,atol,rtol,int_as_float=int_as_float)
    if not full:
        return diff
    elif not by_line:
        diff1 = dict()
        diff2 = dict()
        nmin = min(len(tokens1),len(tokens2))
        for n,(v1,v2) in enumerate(zip(tokens1[:nmin],tokens2[:nmin])):
            if value_diff(v1,v2,atol,rtol,int_as_float=int_as_float):
                diff1[n] = v1
                diff2[n] = v2
            #end if
        #end for
        if len(tokens1)>len(tokens2):
            for n,v in enumerate(tokens1[nmin:]):
                diff1[nmin+n] = v
                diff2[nmin+n] = None
            #end for
        elif len(tokens2)>len(tokens1):
            for n,v in enumerate(tokens2[nmin:]):
                diff1[nmin+n] = None
                diff2[nmin+n] = v
            #end for
        #end if
        return diff,diff1,diff2
    else:
        diff1 = dict()
        diff2 = dict()
        lines1 = t1.splitlines()
        lines2 = t2.splitlines()
        nmin = min(len(lines1),len(lines2))
        for n,(l1,l2) in enumerate(zip(lines1[:nmin],lines2[:nmin])):
            tokens1 = read_text_tokens(l1)
            tokens2 = read_text_tokens(l2)
            if value_diff(tokens1,tokens2,atol,rtol,int_as_float=int_as_float):
                diff1[n] = l1
                diff2[n] = l2
            #end if
        #end for
        if len(lines1)>len(lines2):
            for n,l in enumerate(lines1[nmin:]):
                diff1[nmin+n] = l
                diff2[nmin+n] = None
            #end for
        elif len(lines2)>len(lines1):
            for n,l in enumerate(lines2[nmin:]):
                diff1[nmin+n] = None
                diff2[nmin+n] = l
            #end for
        #end if
        return diff,diff1,diff2
    #end if
#end def text_diff


# print the difference between two objects
def print_diff(
    o1           : object,
    o2           : object,
    atol         : float = def_atol,
    rtol         : float = def_rtol,
    *,
    int_as_float : bool  = False,
    text         : bool  = False,
    by_line      : bool  = False,
    ) -> None: # used in debugging, not actual tests
    from .developer import obj
    hline = '========== {} =========='
    print(hline.format('left object'))
    print(o1)
    print(hline.format('right object'))
    print(o2)
    if not text:
        diff,diff1,diff2 = object_diff(o1,o2,atol,rtol,int_as_float,full=True)
    else:
        diff,diff1,diff2 = text_diff(o1,o2,atol,rtol,int_as_float,full=True,by_line=by_line)
    #end if
    d1 = obj(diff1)
    d2 = obj(diff2)
    print(hline.format('left diff'))
    print(sorted(d1.keys()))
    print(d1)
    print(hline.format('right diff'))
    print(sorted(d2.keys()))
    print(d2)
#end def print_diff


# check for value equality and if different, print the difference
def check_value_eq(v1: set[Path], v2: set[Path], **kwargs: object) -> bool:
    verbose = kwargs.pop('verbose',False)
    same = value_eq(v1,v2,**kwargs)
    if not same and (verbose or global_data['verbose']):
        print('\nValues differ, please see below for details')
        hline = '========== {} =========='
        print()
        print(hline.format('left value'))
        print(v1)
        print()
        print(hline.format('right value'))
        print(v2)
        print()
    #end if
    return same
#end def check_value_eq


# check for object equality and if different, print the difference
def check_object_eq(
    o1       : dict | obj,
    o2       : dict | obj,
    **kwargs : object,
    ) -> bool:
    verbose = kwargs.pop('verbose',False)
    same = object_eq(o1,o2,**kwargs)
    if not same and (verbose or global_data['verbose']):
        print('\nObjects differ, please see below for details')
        print_diff(o1,o2)
    #end if
    return same
#end def check_object_eq



# additional convenience functions to use value_diff and object_diff
value_neq = value_diff
def value_eq(
    v1           : object,
    v2           : object,
    atol         : float = def_atol,
    rtol         : float = def_rtol,
    *,
    int_as_float : bool  = False,
    ) -> bool:
    return not value_neq(v1,v2,atol,rtol,int_as_float=int_as_float)
#end def value_eq

object_neq = object_diff
def object_eq(*args: object, **kwargs: object) -> bool:
    return not object_neq(*args,**kwargs)
#end def object_eq

text_neq = text_diff
def text_eq(*args: str, **kwargs: float) -> bool:
    return not text_neq(*args,**kwargs)
#end def text_eq


# declare test failure
#   useful inside try/except blocks
def failed(msg: str = 'Test failed.') -> None:
    assert False,msg
#end def failed


class FailedTest(Exception):
    pass
#end class FailedTest


global_data = dict(
    verbose       = False,
    job_ref_table = False,
    )


def clear_all_sims() -> None:
    from .simulation import Simulation
    Simulation.clear_all_sims()
#end def clear_all_sims



def check_final_state() -> None:
    from .simulation import Simulation

    assert(Simulation.sim_count==0)
    assert(len(Simulation.all_sims)==0)
    assert(len(Simulation.sim_directories)==0)
#end def check_final_state



def execute(command: str) -> tuple[str, str, int] | None:
    from .execute import execute as nexus_execute
    import os
    # for python exe's, restrict pythonpath to this nexus repo
    ct = command.split()
    if len(ct)>0 and ct[0].strip('3').endswith('python'):
        pypath = os.path.abspath(os.path.join(__file__,'..','..'))
        command = 'PYTHONPATH='+pypath+' '+command
    out,err,rc = nexus_execute(command)
    if rc!=0:
        msg = f'''Executed system command failed.

Command:
========
{command}

stdout:
=======
{out}

stderr:
=======
{err}

Return code:
============
{rc}

'''
        failed(msg)
    #end if
    return out,err,rc
#end def execute
