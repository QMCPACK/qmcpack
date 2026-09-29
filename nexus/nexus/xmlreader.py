##################################################################
##  (c) Copyright 2015-  by Jaron T. Krogel                     ##
##################################################################


#====================================================================#
#  xmlreader.py                                                      #
#    Provides support for reading general XML files and converting   #
#    contents to numeric form, where appropriate.  Based on the      #
#    expat XML parser.                                               #
#                                                                    #
#  Content summary:                                                  #
#    XMLreader                                                       #
#      Class reads an XML file, converting it into a structured      #
#      object format.                                                #
#                                                                    #
#    readxml                                                         #
#      Function interface to XMLreader                               #
#                                                                    #
#    XMLelement                                                      #
#      Class represents a single XML element                         #
#                                                                    #
#====================================================================#


from __future__ import annotations

from xml.parsers import expat
import keyword
import re
import os
import numpy as np
from .developer import DevBase, obj, FileFormatError
from .utilities import path_string, valid_variable_name

from pathlib import Path

type ValT = bool | int | float | str | np.ndarray



def parse_string(
    s     : str,
    delim : str | None = None,
    ) -> ValT:
    if not isinstance(s, str):
        msg = f"This function only parses strings, but was passed {type(s).__name__}!"
        raise TypeError(msg)

    # Check if number
    try:
        return int(s)
    except ValueError:
        try:
            return float(s)
        except ValueError:
            pass
    #end try

    # Check if bool
    if s.lower() in {"true", "false"}:
        return s.lower() == "true" # return True if s=="true" else False
    #end if

    # Check if number array
    try:
        return np.array(s.split(delim), int)
    except ValueError:
        try:
            return np.array(s.split(delim), float)
        except ValueError:
            return s
    #end try
#end def parse_string

def find_pair(
    s     : str,
    pairs : list[str] | tuple[str, str],
    start : int        = 0,
    end   : int | None = None,
    ) -> tuple[int, int]:
    if end is None:
        end = len(s)

    left_pair = pairs[0]
    right_pair  = pairs[1]

    start_loc = s.find(left_pair, start, end)
    if start_loc == -1:
        return -1, -1
    #end if
    end_loc   = s.find(right_pair, start_loc + len(left_pair), end)
    if end_loc == -1:
        return start_loc, end_loc

    return start_loc, end_loc+len(right_pair)


def remove_pair_sections(s: str, pair: tuple[str, str]) -> str:
    sc = s
    ir = 0
    while ir != -1:
        il, ir = find_pair(sc, pair)
        sc = sc.replace(sc[il:ir], "")
    #end while
    return sc
#end def remove_pair_sections


def remove_empty_lines(s: str) -> str:
    """Remove any lines with only whitespace present."""
    sr = ""
    lines = s.splitlines()
    for line in lines:
        if line.strip() != "":
            sr += line+"\n"
        #end if
    #end for
    return sr
#end def remove_empty lines


class XMLelement(DevBase):
    def _escape_name(self, name: str) -> str:
        if name in self._escape_names:
            name=name+'_'
        #end if
        return name
    #end def escape_name
    def _set_parent(self, parent: XMLelement | None) -> None:
        self._parent=parent
    #end def set_parent

    def _add_xmlattribute(self, name: str, attribute: str) -> None:
        self._attributes[name]=attribute
    #end def add_attribute

    def _add_element(self, name: str, element: XMLelement) -> None:
        element._name=name
        self._elements[name]=element
    #end def add_element

    def _add_text(self, name: str, text: str) -> None:
        self._texts[name]=text
    #end def add_text

    def _to_string(self) -> str:
        s=''
        if len(self._attributes)>0:
            s+='  attributes:\n'
            for k,v in self._attributes.items():
                s+= '    '+k+' = '+str(v)+'\n'
            #end for
        #end if
        if len(self._elements)>0:
            s+= '  elements:\n'
            for k in self._elements.keys():
                s+= '    '+k+'\n'
            #end for
        #end if
        if len(self._texts)>0:
            s+= '  texts:\n'
            for k in self._texts.keys():
                s+= '    '+k+'\n'
            #end for
        #end if
        return s
    #end def _to_string

#    def __str__(self):
#        return self._to_string()
#    #end def __str__
#
#    def __repr__(self):
#        return self._to_string()
#    #end def __repr__

    def __init__(self) -> None:
        self._name=''
        self._parent=None
        self._elements=obj()
        self._texts=obj()
        self._attributes=obj()
        self._element_counts=obj()
        self._ntexts=0

        self._escape_names=None
        #self._escape_names=set(dict(getmembers(self)).keys()) | set(keyword.kwlist)
        self._escape_names=set(keyword.kwlist)
    #end def __init__


    # test needed
    def condense(self) -> None:
        for elem in self._elements.values():
            if isinstance(elem,XMLelement):
                elem.condense()
            #end if
        #end if
        cnames = []
        for name in self._elements.keys():
            if name[-1]=='1' and not name[-2].isdigit():
                cnames.append(name[:-1])
            #end if
        #end if
        for cname in cnames:
            cmax = 1
            for name in self._elements.keys():
                ns = name.split(cname)
                if len(ns)==2 and ns[1].isdigit():
                    cmax = max(cmax,int(ns[1]))
                #end if
            #end if
            names = set()
            for n in range(1,cmax+1):
                name = cname+str(n)
                names.add(name)
            #end for
            not_present = names-set(self._elements.keys())
            if len(not_present)==0:
                collection = []
                for n in range(1,cmax+1):
                    name = cname+str(n)
                    collection.append(self._elements[name])
                    del self._elements[name]
                    del self[name]
                #end for
                self._elements[cname] = collection
                self[cname] = collection
            #end if
        #end for
    #end def condense


    # test needed
    def convert_numeric(self) -> None:
        for name,attr in self._attributes.items():
            self[name] = parse_string(attr)
        #end for
        if 'text' in self:
            self.value = parse_string(self.text)
            del self.text
        #end if
        texts = []
        for name,elem in self._elements.items():
            if isinstance(elem,XMLelement):
                if 'text' in elem and len(elem._attributes)==0 and len(elem._elements)==0:
                    self[name] = parse_string(elem.text)
                    texts.append(name)
                else:
                    elem.convert_numeric()
                #end if
            #end if
        #end if
        for name in texts:
            self._elements[name] = self[name]
        #end for
    #end def convert_numeric


    def remove_hidden(self) -> None:
        for elem in self._elements.values():
            if isinstance(elem,XMLelement):
                elem.remove_hidden()
            elif isinstance(elem,list):
                for e in elem:
                    if isinstance(e,XMLelement):
                        e.remove_hidden()
                    #end if
                #end for
            #end if
        #end for
        remove = []
        for name in self.keys():
            if str(name)[0]=='_':
                remove.append(name)
            #end if
        #end for
        for name in remove:
            del self[name]
        #end for
    #end def remove_hidden
#end class XMLelement



'''
  class XMLReader
    reads an xml file and creates a dynamic object out of its contents
'''
class XMLreader(DevBase):
    def __init__(
        self,
        fpath           : str | Path | None     = None,
        *,
        element_joins   : list[str] | None      = None,
        element_aliases : dict[str, str] | None = None,
        strip_prefix    : str | None            = None,
        xml             : str | None            = None,
        contract_names  : bool                  = False,
        warn            : bool                  = True,
        ) -> None:
        if element_joins is None:
            element_joins = []
        if element_aliases is None:
            element_aliases = {}

        fpath = path_string(fpath)
        #assign values
        self.fpath=fpath
        if fpath is None:
            self.base_path = None
        else:
            self.base_path = os.path.split(fpath)[0]
        #end if
        self.element_joins = set(element_joins)
        self.element_aliases = element_aliases
        self.contract_names = contract_names
        self.strip_prefix = strip_prefix
        self.warn = warn

        #create the parser
        self.parser = expat.ParserCreate()
        self.parser.buffer_text = True
        self.parser.StartElementHandler  = self.found_element_start
        self.parser.EndElementHandler    = self.found_element_end
        self.parser.CharacterDataHandler = self.found_text
        self.parser.AttlistDeclHandler   = self.found_attribute
        #self.parser.returns_unicode = 0

        #read in xml file
        if xml is None:
            with open(fpath, "r") as fobj:
                self.xml = fobj.read()
        else:
            self.xml = xml
        #end if
        #remove all comments
        pair = ('<!--', '-->')
        self.xml = remove_pair_sections(self.xml,pair)
        #process includes
        while self.xml.find('<include')!=-1:
            self.include_files()
            self.xml = remove_pair_sections(self.xml,pair)
        #end while
        self.xml = remove_empty_lines(self.xml)
        #print self.xml

        #parse the xml and build the dynamic object
        self.nlevels=1
        self.ilevel=0
        self.pad=''
        #  Set the current xml element
        self.obj = XMLelement()
        self.cur=[self.obj]
        self.parser.Parse(self.xml,True)  # noqa: FBT003

        #the expat parser is troublesome in that it
        # -does not have typical class members
        # -is unpickleable
        # therefore it is removed after the dynamic object is built
        del self.parser
    #end def __init__

    # test needed
    def include_files(self) -> None:
        pair = ('<include', '/>')
        qpair = ('<?', '?>')
        ir = 0
        while ir != -1:
            il, ir = find_pair(self.xml, pair, ir)
            if ir != -1:
                cont = self.xml[il:ir].strip(pair[0]).rstrip(pair[1])
                fname = cont.split('=',1)[1].strip().strip('"')
                with open(os.path.join(self.base_path,fname), "r") as fobj:
                    fcont = fobj.read()
                fcont = remove_pair_sections(fcont,qpair)
                self.xml = self.xml.replace(self.xml[il:ir],fcont)
            #end if
        #end while
    #end def include_files

    def increment_level(self) -> None:
        self.ilevel+=1
        self.nlevels = max(self.ilevel+1,self.nlevels)
        if self.ilevel+1==self.nlevels:
            self.cur.append(None)
        #end if
        self.pad = self.ilevel*'  '
    #end def increment_level

    def decrement_level(self) -> None:
        self.ilevel-=1
        self.pad = self.ilevel*'  '
    #end def decrement_level

    def found_element_start(self, ename: str, attributes: dict[str, str]) -> None:
        cur = self.cur[self.ilevel]
        if ename in self.element_aliases.keys():
            if self.element_aliases[ename].find('attributes')!=-1:
                msg = 'an alternative to exec is needed'
                raise NotImplementedError(msg)
                #exec('name = '+self.element_aliases[ename])
            else:
                name = self.element_aliases[ename]
            #end if
        else:
            name=ename
        #end if

        #alter the name if it is a python keyword
        name = cur._escape_name(name)

        if self.contract_names:
            name = name.lower().replace('-','_')
        #end if
        if self.strip_prefix is not None:
            if name.startswith(self.strip_prefix):
                name = name.split(self.strip_prefix)[1]
            #end if
        #end if

        # joinable = in joins and no attributes
        # if in elements and joinable: don't add
        # else if not in elements and joinable: add unnumbered
        # else if not in elements: add unnumbered
        # else: add numbered, if number==1: rename first element
        joinable = name in self.element_joins and len(list(attributes.keys()))==0
        epattern = re.compile(name+r'\d+')
        in_elements=False
        for k in cur._elements.keys():
            if epattern.match(k) or k==name:
                in_elements=True
            #end if
        #end for
        #in_elements = name in cur._elements.keys()
        if in_elements and joinable:
            #check if there is a previous unjoinable element w/ same name
            if len(cur._elements[name]._attributes)!=0:
                #rename the prior element as a numbered one
                nelements=cur._element_counts[name]
                if nelements==1:
                    #it should be the first one
                    newname = name+str(1)
                    cur[newname]=cur[name]
                    cur._add_element(newname,cur[newname])
                    del  cur._elements[name]
                    del cur[name]
                else:
                    msg = (
                        'prior unjoinable element is not the first\n'
                        'this should be impossible'
                        )
                    raise FileFormatError(msg)
                #end if
                #add the joinable element as unnumbered
                # later joinable elements will be joined to this one
                cur[name] = XMLelement()
                cur._add_element(name,cur[name])
            #end if
        elif not in_elements:
            #add unnumbered
            cur[name] = XMLelement()
            cur._add_element(name,cur[name])
            cur._element_counts[name]=1
        else:
            #add in a numbered way
            nelements=cur._element_counts[name]
            if nelements==1:
                #rename the first element
                newname = name+str(1)
                cur[newname]=cur[name]
                cur._add_element(newname,cur[newname])
                del  cur._elements[name]
                del cur[name]
            #end if
            nelements+=1
            newname = name + str(nelements)
            cur[newname] = XMLelement()
            cur._add_element(newname,cur[newname])
            cur._element_counts[name]=nelements
            name = newname
        #end if
        cur._elements[name]._parent = cur  #mark change
        self.increment_level()
        self.cur[self.ilevel] = cur._elements[name]
        cur = self.cur[self.ilevel]
        for kraw,v in attributes.items():
            if self.contract_names:
                k = kraw.lower().replace('-','_')
            else:
                k = kraw
            #end if

            # Check for variables containing invalid characters
            if valid_variable_name(k):
                kname = cur._escape_name(k)
                cur[kname] = v
                cur._add_xmlattribute(kname,cur[kname])
            else:
                if self.warn:
                    print('xmlreader warning: attribute '+k+' is not a valid variable name and has been ignored')
                #end if
            #end if
        #end for
    #end def found_element_start

    def found_element_end(self, name: str) -> None:
        self.cur[self.ilevel]=None
        self.decrement_level()
    #end def found_element_end

    def found_text(self, rawtext: str) -> None:
        text = rawtext.strip()
        if text!='':
            cur = self.cur[self.ilevel]
            if cur._ntexts>0:
                cur.text+='\n'+text
            else:
                cur.text = text
                cur._add_text('text',cur.text)
                cur._ntexts+=1
            #end if
        #end if
    #end def found_text
    def found_attribute(
        self,
        ename    : str,
        aname    : str,
        atype    : str,
        default  : str | None,
        required : bool,
        ) -> None:
        pass
    #end def found_attribute
#end class XMLreader


def readxml(
    fpath           : Path | None           = None,
    *,
    element_joins   : list[str] | None      = None,
    element_aliases : dict[str, str] | None = None,
    contract_names  : bool                  = False,
    strip_prefix    : str | None            = None,
    warn            : bool                  = True,
    xml             : str | None            = None,
    ) -> XMLelement:
    xr = XMLreader(
        fpath           = fpath,
        element_joins   = element_joins,
        element_aliases = element_aliases,
        strip_prefix    = strip_prefix,
        xml             = xml,
        contract_names  = contract_names,
        warn            = warn,
        )
    return xr.obj
#end def readxml
