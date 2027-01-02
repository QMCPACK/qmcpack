##################################################################
##  (c) Copyright 2015-  by Jaron T. Krogel                     ##
##################################################################


#====================================================================#
#  developer.py                                                      #
#    Defines developer environment.  Supplies base class for generic #
#    development (Nexus or beyond)                                   #
#                                                                    #
#  Content summary:                                                  #
#    log, warn,                                                      #
#      Function interface to logging and warning handling.           #
#                                                                    #
#    DevBase                                                         #
#      Base class inheriting generic abilities for obj, etc.         #
#      Allows for unimplemented functions.                           #
#                                                                    #
#====================================================================#


from __future__ import annotations

import traceback
from collections.abc import Iterator
from typing import NoReturn

from .debug import ci, interact  # noqa: F401
from .developer_tools import DevBase as _DevBase
from .developer_tools import _pp_repr, _pp_str, dotdict, load, obj, save  # noqa: F401
from .developer_tools import sorted_py2 as sorted_generic  # noqa: F401
from .generic import FileFormatError, NexusError, NotAnElementError, error, message, nxs_print, warn  # noqa: F401  # noqa: F401


def deprecation_error() -> NoReturn:
    msg = (
        'A now-deprecated member function of obj has been called.\n'
        'Please report this issue to the Nexus developers immediately.\n'
        )
    highlight = '='*79
    stack = ''.join(traceback.format_stack()[:-1])
    report = (
        f'\n{highlight}\n{msg}\n{highlight}\n'
        f'{highlight}\nTraceback (most recent call last):\n{stack}{highlight}\n'
        f'{highlight}\n{msg}\n{highlight}'
        )
    raise RuntimeError(report)
#end def deprecation_error


class DevBaseNexus(_DevBase):

    # change from default iteration over values to keys, blow up
    def __iter__(self) -> Iterator[str]: deprecation_error()

    # change from deepcopy to shallow copy, blow up
    def copy(self) -> DevBaseNexus | None: deprecation_error()

    def nxs_print(self, *a: object, **kw: object) -> None:
        nxs_print(*a,**kw)

    def warn(self, msg: str, indent: str = '    ') -> None:
        warn(
            msg,
            indent,
            warn_type = 'class',
            cls       = type(self).__qualname__,
            )

    def error(
        self,
        msg    : str,
        *,
        header : str | None = None,
        ) -> None:
        if header is None:
            header = type(self).__name__
        error(msg, header)

#end class DevBaseNexus



def to_obj(d: dict | obj | _DevBase) -> obj:
    o = obj()
    for k,v in d.items():
        if hasattr(v,'__dict__'):
            o[k] = to_obj(v)
        else:
            o[k] = v
    return o
#end def to_obj

DevBase = DevBaseNexus
