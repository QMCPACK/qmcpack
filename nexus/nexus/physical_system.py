##################################################################
##  (c) Copyright 2015-  by Jaron T. Krogel                     ##
##################################################################


#====================================================================#
#  physical_system.py                                                #
#    Representations of particles collected together in complete     #
#    systems.                                                        #
#                                                                    #
#  Content summary:                                                  #
#    PhysicalSystem                                                  #
#      Class representing electrons+ions for a simulation.           #
#                                                                    #
#    generate_physical_system                                        #
#      User function to create arbitrary physical systems.           #
#                                                                    #
#====================================================================#
from __future__ import annotations

from __future__ import annotations

import os
from copy import deepcopy
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

from .developer import DevBase, NexusError, obj, warn
from .periodic_table import Elements
from .structure import Structure, generate_structure, read_structure

if TYPE_CHECKING:
    from .pseudoset import PseudoSet, PseudoSetCollection


class PhysicalSystem(DevBase):

    ghost_aliases = ("Xx",)

    def __init__(
        self,
        structure  : Structure | None                       = None,
        net_charge : float                                  = 0,
        net_spin   : int | float | str                      = 0,
        pseudos    : PseudoSetCollection | PseudoSet | None = None,
        **valency  : int,
        ) -> None:
        if not (pseudos is None or len(valency) == 0):
            msg = "Can not pass both `pseudos` and `valency` to PhysicalSystem!"
            raise ValueError(msg)

        self.pseudized = False
        if structure is None:
            self.structure = Structure()
        else:
            self.structure = structure
        #end if

        self.folded_system = None
        if self.structure.has_folded():
            if self.structure.is_tiled():
                vratio = structure.volume()/structure.folded_structure.volume()
                ncells = int(round(vratio))
                if abs(vratio-ncells)>1e-4:
                    msg = 'volume of system does not divide evenly into folded system'
                    raise NexusError(msg)
                #end if
                if net_charge%ncells!=0:
                    msg = 'net charge of system does not divide evenly into folded system'
                    raise RuntimeError(msg)
                #end if
                if isinstance(net_spin,str):
                    net_spin_fold = net_spin
                elif net_spin%ncells!=0:
                    msg = 'net_spin of system does not divide evenly into folded system'
                    raise RuntimeError(msg)
                else:
                    net_spin_fold = net_spin//ncells
                #end if
                net_charge_fold = net_charge//ncells
            elif not self.structure.has_axes(): # folded molecule
                # net charge/spin are not physically meaningful
                # for a point group folded molecule
                # set them to safe values; they will not be used later
                net_charge_fold = 0
                net_spin_fold   = 'low'
            else:
                msg = (
                    'folded structure is not correctly integrated with full structure\n'
                    'folded physical system cannot be constructed'
                    )
                raise NexusError(msg)
            #end if

            self.folded_system = PhysicalSystem(
                structure  = structure.folded_structure,
                net_charge = net_charge_fold,
                net_spin   = net_spin_fold,
                pseudos    = pseudos,
                **valency
                )
        #end if

        if len(valency) > 0:
            self.pseudize(**valency)
            self.pseudos = pseudos
        elif pseudos is not None:
            self.update_pseudos(pseudos)
        else:
            self.valency = None
            self.pseudos = pseudos
        self.net_charge = net_charge
        self.net_spin   = net_spin

        self.check_folded_system()
    #end def __init__


    def pseudize(self, **valency: int) -> None:
        for ion in valency:
            if ion not in self.ion_labels:
                msg = f"'{ion}' is not in the physical system"
                raise ValueError(msg)

        self.valency = obj(**valency)
        self.pseudized = True
    #end def pseudize


    def check_folded_system(
        self,
        *,
        exit    : bool = True,
        message : bool = False,
        ) -> bool | tuple[bool, str]:
        msg = ''
        sys_folded    = self.folded_system is not None
        struct_folded = self.structure.folded_structure is not None
        if sys_folded!=struct_folded:
            msg += (
                'folding of physical system and structure is not consistent\n'
                f'system folded: {sys_folded}\n'
                f'structure folded: {struct_folded}\n'
                )
        #end if
        if sys_folded and id(self.structure.folded_structure)!=id(self.folded_system.structure):
            msg += (
                'structure of folded system and folded structure are distinct\n'
                'this is not allowed and may be a developer error'
                )
        #end if
        success = len(msg)==0
        if not success and exit:
            raise NexusError(msg)
        #end if
        if not message:
            return success
        else:
            return success,msg
        #end if
    #end def check_folded_system


    def check_consistent(
        self,
        tol     : float = 1e-8,
        *,
        exit    : bool  = True,
        message : bool  = False,
        ) -> bool | tuple[bool, str]:
        fs,fm = self.check_folded_system(exit=False,message=True)
        cs,cm = self.structure.check_consistent(tol,exit=False,message=True)
        msg = ''
        if not fs:
            msg += fm+'\n'
        #end if
        if not cs:
            msg += cm+'\n'
        #end if
        consistent = len(msg)==0
        if not consistent and exit:
            raise RuntimeError(msg)
        #end if
        if not message:
            return consistent
        else:
            return consistent,msg
        #end if
    #end def check_consistent


    def is_valid(self) -> bool:
        return self.check_consistent(exit=False)
    #end def is_valid


    def change_units(self, units: str) -> None:
        self.structure.change_units(units,folded=False)
        if self.folded_system is not None:
            self.folded_system.change_units(units)
        #end if
    #end def change_units


    def group_atoms(self) -> None:
        self.structure.group_atoms(folded=False)
        if self.folded_system is not None:
            self.folded_system.group_atoms()
        #end if
    #end def group_atoms


    def rename(
        self,
        *,
        folded       : bool = True,
        **name_pairs : int | str,
        ) -> None:
        self.structure.rename(folded=False,**name_pairs)
        if self.pseudized:
            for old,new in name_pairs.items():
                if old in self.valency:
                    if new not in self.valency:
                        self.valency[new] = self.valency[old]
                    #end if
                    del self.valency[old]
                #end if
            #end for
        #end if
        if self.folded_system is not None and folded:
            self.folded_system.rename(folded=folded,**name_pairs)
        #end if
    #end def rename

    def copy(self) -> PhysicalSystem:
        cp = deepcopy(self)
        if self.folded_system is not None and self.structure.folded_structure is not None:
            del cp.folded_system.structure
            cp.folded_system.structure = cp.structure.folded_structure
        #end if
        return cp
    #end def copy


    def load(self, filepath: Path) -> None:
        DevBase.load(self,filepath)
        if not hasattr(self, "pseudos"):
            self.pseudos = None
        if self.folded_system is not None and self.structure.folded_structure is not None:
            del self.folded_system.structure
            self.folded_system.structure = self.structure.folded_structure
            self.folded_system.pseudos = self.pseudos
        #end if
    #end def load

    def tile(
        self,
        *td      : list[list[int]],
        **kwargs : bool | float | str | None,
        ) -> PhysicalSystem:
        extensive = True
        net_spin  = None
        if 'extensive' in kwargs:
            extensive = kwargs['extensive']
        #end if
        if 'net_spin' in kwargs:
            net_spin = kwargs['net_spin']
        #end if
        supercell = self.structure.tile(*td)
        supercell.remove_folded()
        if extensive:
            ncells = int(round(supercell.volume()/self.structure.volume()))
            net_charge = ncells*self.net_charge
            if net_spin is None:
                net_spin = ncells*self.net_spin
            #end if
        else:
            net_charge = self.net_charge
            if net_spin is None:
                net_spin   = self.net_spin
            #end if
        #end if
        system = deepcopy(self)
        if self.pseudos is None:
            supersystem = PhysicalSystem(
                structure  = supercell,
                net_charge = net_charge,
                net_spin   = net_spin,
                **self.valency
                )
        else:
            supersystem = PhysicalSystem(
                structure  = supercell,
                net_charge = net_charge,
                net_spin   = net_spin,
                pseudos    = self.pseudos,
                )
        supersystem.folded_system = system
        supersystem.structure.set_folded(system.structure)
        return supersystem
    #end def tile


    def has_folded(self) -> bool:
        return self.folded_system is not None
    #end def has_folded


    def remove_folded_system(self) -> None:
        self.folded_system = None
        self.structure.remove_folded_structure()
    #end def remove_folded_system


    def remove_folded(self) -> None:
        self.remove_folded_system()
    #end def remove_folded


    def get_smallest(self) -> PhysicalSystem:
        if self.has_folded():
            return self.folded_system
        else:
            return self
        #end if
    #end def get_smallest


    def is_magnetic(self) -> bool:
        return self.net_spin!=0 or self.structure.is_magnetic()
    #end def is_magnetic


    def spin_polarized_orbitals(self) -> bool:
        return self.is_magnetic()
    #end def spin_polarized_orbitals


    # test needed
    def large_Zeff_elem(self, Zmin: float) -> list[str]:
        elem = []
        for atom,Zeff in self.valency.items():
            if Zeff>Zmin:
                elem.append(atom)
            #end if
        #end for
        return elem
    #end def large_Zeff_elem


    # test needed
    def ae_pp_species(self) -> tuple[set, set]:
        species = set(self.structure.elem)
        if self.pseudized:
            pp_species = set(self.valency.keys())
            ae_species = species-pp_species
        else:
            pp_species = set()
            ae_species = species
        #end if
        return ae_species,pp_species
    #end def ae_pp_species


    def kf_rpa(self) -> np.ndarray:
      nelecs = (self.n_up, self.n_down)
      volume = self.structure.volume()
      kvol1 = (2*np.pi)**3/volume  # k-space volume per particle
      kfs = [(3*nelec*kvol1/(4*np.pi))**(1./3) for nelec in nelecs]
      return np.array(kfs)
    #end def kf_rpa


    def update_pseudos(
        self,
        pseudos : PseudoSet | PseudoSetCollection,
        ) -> None:
        from .pseudoset import PseudoSet, PseudoSetCollection  # Here to avoid circular imports
        if isinstance(pseudos, PseudoSet):
            self.pseudos = PseudoSetCollection(
                **{code: pseudos for code in pseudos.codes}
            )
        elif isinstance(pseudos, PseudoSetCollection):
            self.pseudos = pseudos
        else:
            msg = (
                "Argument `pseudos` must be either a PseudoSet or a PseudoSetCollection\n"
                f"but has type {type(pseudos).__name__}!"
            )
            raise TypeError(msg)

        all_same, msg = self.pseudos.check_same_Zeff(elements=self.structure)
        if not all_same:
            raise RuntimeError(msg)

        pseudo_valency = self.pseudos.get_Zeff(self.structure)
        if self.pseudized:
            msg = ""
            for elem, current_valency in self.valency.items():
                if (new_valency := pseudo_valency[elem]) != current_valency:
                    msg += (
                        f"The Z-valence for '{elem}' does not match the value in the provided pseudos!\n"
                        f"    Existing: {current_valency}\n"
                        f"    Provided: {new_valency}\n"
                    )
            if len(msg) > 0:
                msg = f"\n{msg}"
                raise RuntimeError(msg)
        else:
            self.pseudize(**pseudo_valency)
    #end def update_pseudos


    @property
    def n_elec(self) -> int | float:
        ions = self.structure.elem.tolist()
        tot_charge = 0
        for ion in ions:
            if self.valency is not None:
                if ion in self.valency:
                    tot_charge += self.valency[ion]
                else:
                    _, element = Elements.is_element(ion, return_element=True)
                    tot_charge += element.atomic_number
            else:
                _, element = Elements.is_element(ion, return_element=True)
                tot_charge += element.atomic_number

        return tot_charge - self.net_charge

    @property
    def n_up(self) -> int | float:
        return (self.n_elec + self.net_spin) // 2

    @property
    def n_down(self) -> int | float:
        return (self.n_elec - self.net_spin) // 2

    @property
    def n_species(self) -> int:
        return len(set(self.structure.elem))

    @property
    def n_ions(self) -> int:
        return len(self.structure.elem)

    @property
    def ion_labels(self) -> set[str | Elements]:
        return set(self.structure.elem)
    @property
    def Zeff(self) -> dict[str | Elements, int] | obj:
        if self.valency is not None:
            return self.valency

        Zeff = {}
        for ion in self.ion_labels:
            _, element = Elements.is_element(ion, return_element=True)
            Zeff[ion] = element.atomic_number

        return Zeff
#end class PhysicalSystem


ps_defaults = dict(
    type='crystal',
    kshift = (0,0,0),
    net_charge=0,
    net_spin=0,
    pretile=None,
    tiling=None,
    tiled_spin=None,
    extensive=True
    )
def generate_physical_system(**kwargs: object) -> PhysicalSystem:
    for var,val in ps_defaults.items():
        if var not in kwargs:
            kwargs[var] = val
        #end if
    #end for
    type = kwargs['type']
    if type=='atom' or type=='dimer' or type=='trimer':
        del kwargs['kshift']
        del kwargs['tiling']
        #if not 'units' in kwargs:
        #    kwargs['units'] = 'B'
        ##end if
        tiling = None
    else:
        tiling = kwargs['tiling']
    #end if

    if 'structure' in kwargs:
        s = kwargs['structure']
        is_str = isinstance(s,str)
        if is_str or isinstance(s, Path):
            if os.path.exists(s):
                if 'elem' in kwargs:
                    s = read_structure(s,elem=kwargs['elem'])
                else:
                    s = read_structure(s)
                #end if
                if 'axes' in kwargs:
                    s.reset_axes(kwargs['axes'])
                #end if
                kwargs['structure'] = s
            else:
                slow = s.lower()
                format = None
                if '.' in slow:
                    format = slow.rsplit('.')[1]
                elif 'poscar' in slow:
                    format = 'poscar'
                #end if
                is_path = '/' in s
                is_file = format in set('xyz xsf poscar cif fhi-aims'.split())
                if is_path or is_file:
                    msg = (
                        'user provided structure file does not exist\n'
                        'structure file path: '+s
                        )
                    raise FileNotFoundError(msg)
                #end if
            #end if
        #end if
    #end if

    generation_info = obj(**deepcopy(kwargs))

    net_charge = kwargs['net_charge']
    net_spin   = kwargs['net_spin']
    tiled_spin = kwargs['tiled_spin']
    extensive  = kwargs['extensive']
    pseudos    = kwargs.pop('pseudos', None)
    del kwargs['net_spin']
    del kwargs['net_charge']
    del kwargs['tiled_spin']
    del kwargs['extensive']
    if 'particles' in kwargs:
        warn("The keyword `particles` is no longer valid. Please remove from your scripts!")
        del kwargs['particles']

    pretile = kwargs['pretile']
    del kwargs['pretile']
    valency = dict()
    remove = []
    for var in kwargs:
        #if var in Matter.elements:
        if Elements.is_element(var):
            valency[var] = kwargs[var]
            remove.append(var)
        #end if
    #end if
    generation_info.valency = deepcopy(valency)
    for var in remove:
        del kwargs[var]
    #end for

    if pretile is None:
        structure = generate_structure(**kwargs)
    else:
        for d in range(len(pretile)):
            if tiling[d]%pretile[d]!=0:
                msg = (
                    'pretile does not divide evenly into tiling\n'
                    f'  tiling provided: {tiling}\n'
                    f'  pretile provided: {pretile}'
                    )
                raise ValueError(msg)
            #end if
        #end for
        tiling = tuple(np.array(tiling)//np.array(pretile))
        kwargs['tiling'] = pretile
        pre = generate_structure(**kwargs)
        pre.remove_folded_structure()
        structure = pre.tile(tiling)
    #end if
    if isinstance(tiling, tuple):
        tiling_mat = np.diag(tiling)
    elif tiling is None:
        tiling_mat = np.eye(3)
    else:
        tiling_mat = tiling

    if not np.array_equal(tiling_mat, np.eye(3)) and structure.has_folded():
        # Has some supercell tiling
        fps = PhysicalSystem(
            structure  = structure.folded_structure,
            net_charge = net_charge,
            net_spin   = net_spin,
            pseudos    = pseudos,
            **valency
            )
        structure.remove_folded()
        folded_structure = fps.structure
        if extensive:
            ncells = int(round(structure.volume()/folded_structure.volume()))
            net_charge = ncells*net_charge
            if not isinstance(net_spin,str):
                net_spin   = ncells*net_spin
            #end if
        #end if
        if tiled_spin is not None:
            net_spin = tiled_spin
        #end if
        ps = PhysicalSystem(
            structure  = structure,
            net_charge = net_charge,
            net_spin   = net_spin,
            pseudos    = pseudos,
            **valency
            )
        structure.set_folded(folded_structure)
        ps.folded_system = fps
    else:
        # No supercell tiling
        ps = PhysicalSystem(
            structure  = structure,
            net_charge = net_charge,
            net_spin   = net_spin,
            pseudos    = pseudos,
            **valency
            )
    #end if

    ps.generation_info = generation_info

    return ps
#end def generate_physical_system



# test needed
def ghost_atoms(*particles: object) -> None:
    for particle in particles:
        PhysicalSystem.ghost_aliases.append(particle)
#end def ghost_atoms
