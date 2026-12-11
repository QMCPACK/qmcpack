import pytest
from . import NexusTestOrder
pytestmark = pytest.mark.order(NexusTestOrder.STRUCTURE)


from copy import deepcopy
import numpy as np
from . import TEST_DIR
from .. import testing
from ..testing import value_eq as value_eq_orig
from ..testing import object_eq as object_eq_orig
from ..testing import object_diff as object_diff_orig
from ..structure import Structure, Crystal
from ..testing import text_eq
from .. import numpy_extensions as npe
from ..structure import generate_atom_structure, generate_dimer_structure, generate_trimer_structure


struct_atol = 1e-10

def value_eq(*args,**kwargs):
    if 'atol' not in kwargs:
        kwargs['atol'] = struct_atol
    #end if
    return value_eq_orig(*args,**kwargs)
#end def value_eq

def object_eq(*args,**kwargs):
    if 'atol' not in kwargs:
        kwargs['atol'] = struct_atol
    #end if
    return object_eq_orig(*args,**kwargs)
#end def object_eq

def object_diff(*args,**kwargs):
    if 'atol' not in kwargs:
        kwargs['atol'] = struct_atol
    #end if
    return object_diff_orig(*args,**kwargs)
#end def object_diff


TEST_FILES = {
    'La2CuO4_ICSD69312.cif': TEST_DIR / "test_structure_files/La2CuO4_ICSD69312.cif",
    'coronene.xyz': TEST_DIR / "test_structure_files/coronene.xyz",
    }

for file in TEST_FILES.values():
    assert(file.exists()), f"Test file not found! {file}"

reference_inputs     = dict()
reference_structures = dict()
generated_structures = dict()
crystal_structures   = dict()

def sub_obj(s,keys):
    from ..developer import obj
    return obj({k:s[k] for k in keys})

def structure_diff(s1,s2):
    keys = ('units','elem','pos','axes','kpoints','kweights','kaxes')
    o1 = sub_obj(s1,keys)
    o2 = sub_obj(s2,keys)
    return object_diff(o1,o2,full=True)
#end def structure_diff


def structure_same(s1,s2):
    import numpy as np
    keys = ('units','elem','axes','kpoints','kweights','kaxes','frozen','mag')
    o1 = sub_obj(s1,keys)
    o2 = sub_obj(s2,keys)
    osame = object_eq(o1,o2)
    psame = value_eq(s1.pos,s2.pos)
    if osame and not psame and len(s1.pos)==len(s2.pos):
        if s1.all_periodic() and s2.all_periodic():
            # wrap points around box edges
            u1 = s1.pos_unit()
            u1[np.abs(u1-1.0)<1e-10] = 0.0
            u2 = s2.pos_unit()
            u2[np.abs(u2-1.0)<1e-10] = 0.0
            psame = value_eq(u1,u2)
            if not psame:
                # ensure nearest neighbors have zero min image distance
                nt,dt = s1.neighbor_table(s1.pos,s2.pos,distances=True)
                dsame = np.abs(dt[:,0]).max()<1e-10
                # ensure species of nearest neighbors match
                esame = True
                for i,j in enumerate(nt[:,0]):
                    esame &= s1.elem[i]==s2.elem[j]
                #end for
                psame = esame and dsame
            #end if
        #end if
    #end if
    return osame and psame
#end def structure_same


def get_reference_inputs():
    from ..developer import obj
    if len(reference_inputs)==0:
        ref_in = obj()
        ref_in.diamond_prim = obj(
            units = 'A',
            axes  = [[1.785, 1.785, 0.   ],
                     [0.   , 1.785, 1.785],
                     [1.785, 0.   , 1.785]],
            elem  = ['C','C'],
            pos   = [[0.    , 0.    , 0.    ],
                     [0.8925, 0.8925, 0.8925]],
            )
        ref_in.diamond_conv = obj(
            units = 'A',
            axes  = [[3.57, 0   , 0.  ],
                     [0.  , 3.57, 0.  ],
                     [0   , 0.  , 3.57]],
            elem  = ['C','C','C','C','C','C','C','C'],
            pos   = [[0.0000, 0.0000, 0.0000],
                     [0.8925, 0.8925, 0.8925],
                     [0.0000, 1.7850, 1.7850],
                     [0.8925, 2.6775, 2.6775],
                     [1.7850, 0.0000, 1.7850],
                     [2.6775, 0.8925, 2.6775],
                     [1.7850, 1.7850, 0.0000],
                     [2.6775, 2.6775, 0.8925]],
            )
        ref_in.diamond_64 = obj(
            structure = 'diamond',
            cell      = 'prim',
            tiling    = [[ 2, -2,  2],
                         [ 2,  2, -2],
                         [-2,  2,  2]],
            )
        ref_in.wurtzite_prim = obj(
            units = 'A',
            axes  = [[ 3.350, 0.00000000, 0.00],
                     [-1.675, 2.90118510, 0.00],
                     [ 0.000, 0.00000000, 5.22]],
            elem  = ['Zn','O','Zn','O'],
            pos   = [[0.00000000e+00, 0.00000000e+00, 3.26250000e+00],
                     [0.00000000e+00, 0.00000000e+00, 0.00000000e+00],
                     [1.67500000e+00, 9.67061701e-01, 6.52500000e-01],
                     [1.67500000e+00, 9.67061701e-01, 2.61000000e+00]],
            )
        ref_in.oxygen_prim = obj(
            units = 'A',
            axes  = [[ 2.70150000e+00, -1.71450000e+00,  0.00000000e+00],
                     [ 2.70150000e+00,  1.71450000e+00,  0.00000000e+00],
                     [-3.43801471e+00,  0.00000000e+00,  3.74799291e+00]],
            elem  = ['O','O'],
            pos   = [[ 0.,    0.,     0.575],
                     [ 0.,    0.,    -0.575]],
            )
        ref_in.CuO_prim = obj(
            units = 'A',
            axes  = [[ 2.34150000e+00, -1.71100000e+00, 0.00000000e+00],
                     [ 2.34150000e+00,  1.71100000e+00, 0.00000000e+00],
                     [-8.49894838e-01,  0.00000000e+00, 5.05708046e+00]],
            elem  = ['Cu','O','Cu','O'],
            pos   = [[ 1.17075   ,  0.8555  ,  0.        ],
                     [-0.21247371,  1.430396,  1.26427011],
                     [ 0.74580258,  2.5665  ,  2.52854023],
                     [ 1.70407887,  0.280604,  3.79281034]],
            )
        ref_in.Ca2CuO3_prim = obj(
            units = 'A',
            axes  = [[ 1.885,  1.625, -6.115],
                     [-1.885,  1.625,  6.115],
                     [ 1.885, -1.625,  6.115]],
            elem  = ['Cu','O','O','O','Ca','Ca'],
            pos   = [[0.000, 0.000,  0.000],
                     [1.885, 0.000,  0.000],
                     [0.000, 0.000,  1.960],
                     [0.000, 0.000, 10.270],
                     [0.000, 0.000,  4.290],
                     [0.000, 0.000,  7.940]],
            )
        ref_in.La2CuO4_prim = obj(
            units = 'A',
            axes  = [[ 1.9045,  1.9045, -6.5845],
                     [-1.9045,  1.9045,  6.5845],
                     [ 1.9045, -1.9045,  6.5845]],
            elem  = ['Cu','O','O','O','O','La','La'],
            pos   = [[ 0.      ,  0.      ,  0.      ],
                     [ 0.95225 ,  0.95225 , -3.29225 ],
                     [-0.95225 ,  0.95225 ,  3.29225 ],
                     [ 0.346619, -0.346619,  1.198379],
                     [-0.346619,  0.346619, -1.198379],
                     [ 0.689429, -0.689429,  2.383589],
                     [-0.689429,  0.689429, -2.383589]],
            )
        ref_in.graphene_prim = obj(
            units = 'A',
            axes  = [[ 2.462, 0.00000000,  0.00],
                     [-1.231, 2.13215454,  0.00],
                     [ 0.000, 0.00000000, 15.00]],
            elem  = ['C','C'],
            pos   = [[0.   , 0.        , 0. ],
                     [1.231, 0.71071818, 0. ]],
            )
        for k,v in ref_in.items():
            reference_inputs[k] = v
        #end for
    #end if
    return obj(reference_inputs)
#end def get_reference_inputs


def get_reference_structures():
    from ..developer import obj
    from ..structure import Structure
    if len(reference_structures)==0:
        ref_in = get_reference_inputs()
        ref = reference_structures
        for name,inputs in ref_in.items():
            if 'cell' not in inputs:
                ref[name] = Structure(**inputs)
            #end if
        #end for
    #end if
    return obj(reference_structures)
#end def get_reference_structures


def get_generated_structures():
    from ..developer import obj
    from ..structure import generate_structure
    if len(generated_structures)==0:
        ref_in = get_reference_inputs()
        gen = generated_structures
        for name,inputs in ref_in.items():
            gen[name] = generate_structure(**inputs)
        #end for
    #end if
    return obj(generated_structures)
#end def get_generated_structures


def get_crystal_structures():
    from ..developer import obj
    from ..structure import Crystal,generate_structure
    if len(crystal_structures)==0:
        crys = crystal_structures
        for (latt,cell) in Crystal.known_crystals.keys():
            s = generate_structure(structure=latt,cell=cell)
            crys[latt+'_'+cell] = s
        #end for
    #end if
    return obj(crystal_structures)
#end def get_crystal_structures


def example_structure_h4():
    # hydrogen at rs=1.31
    from ..structure import Structure
    natom = 4
    alat = 3.3521298178767225
    axes = alat*np.eye(3)
    elem = ['H']*natom
    pos = np.array([
      [0, 0, 0], [alat/2., 0, 0], [0, alat/2, 0], [0, 0, alat/2]
      ])
    s1 = Structure(axes=axes, elem=elem, pos=pos, units='B')
    return s1
#end def example_structure_h4


def test_empty_init():
    from ..structure import Structure
    from ..structure import generate_structure
    s1 = Structure()
    s2 = generate_structure('empty')
    assert(object_eq(s1,s2))
#end def test_empty_init



def test_reference_inputs():
    ref_in = get_reference_inputs()
    assert(len(ref_in)>0)
#end def test_reference_inputs



def test_direct_init():
    ref = get_reference_structures()
    assert(len(ref)>0)
#end def test_direct_init



def test_generate_init():
    ref = get_reference_structures()
    gen = get_generated_structures()
    assert(len(gen)>0)

    for name,s in ref.items():
        assert(structure_same(s,gen[name]))
    #end for
#end def test_generate_init



def test_crystal_init():
    ref = get_reference_structures()
    crys = get_crystal_structures()
    assert(len(crys)>0)

    for name,s in ref.items():
        assert(structure_same(s,crys[name]))
    #end for
#end def test_crystal_init



def test_change_units():
    import numpy as np
    ref = get_reference_structures()
    s = deepcopy(ref.diamond_conv)
    assert(value_eq(s.pos[-1],np.array([2.6775,2.6775,0.8925])))
    s.change_units('B')
    assert(value_eq(s.pos[-1],np.array([5.05974172,5.05974172,1.68658057])))
#end def test_change_units



def test_rotate():
    import numpy as np
    ref = get_reference_structures()
    s0 = deepcopy(ref.CuO_prim)
    s1 = deepcopy(ref.CuO_prim)

    # Test the various parameter choices in the case that rp is given
    # Perform rotation taking x-axis to x-axis (original positions should be found)
    s1.rotate('x','x')
    assert(value_eq(s1.pos,s0.pos))
    assert(value_eq(s1.axes,s0.axes))
    assert(value_eq(s1.kaxes,s0.kaxes))
    # Perform active rotation taking x-coords to y-coords
    s1.rotate([1,0,0],[0,1,0])
    assert(value_eq(s1.pos,np.array([-s0.pos[:,1],s0.pos[:,0],s0.pos[:,2]]).T))
    assert(value_eq(s1.axes,np.array([-s0.axes[:,1],s0.axes[:,0],s0.axes[:,2]]).T))
    assert(value_eq(s1.kaxes,np.array([-s0.kaxes[:,1],s0.kaxes[:,0],s0.kaxes[:,2]]).T))
    # Perform passive rotation taking x-axis to y-axis (original positions should be found)
    s1.rotate('x','y',passive=True)
    assert(value_eq(s1.pos,s0.pos))
    assert(value_eq(s1.axes,s0.axes))
    assert(value_eq(s1.kaxes,s0.kaxes))
    # Perform active rotation about z-axis by an angle pi/2
    s1.rotate('z',np.pi/2.0)
    assert(value_eq(s1.pos,np.array([-s0.pos[:,1],s0.pos[:,0],s0.pos[:,2]]).T))
    assert(value_eq(s1.axes,np.array([-s0.axes[:,1],s0.axes[:,0],s0.axes[:,2]]).T))
    assert(value_eq(s1.kaxes,np.array([-s0.kaxes[:,1],s0.kaxes[:,0],s0.kaxes[:,2]]).T))
    # Perform active rotation taking y-coords to x-coords (original positions should be found)
    s1.rotate('y',[1,0,0])
    assert(value_eq(s1.pos[-1],s0.pos[-1]))
    assert(value_eq(s1.axes[-1],s0.axes[-1]))
    assert(value_eq(s1.kaxes[-1],s0.kaxes[-1]))
    # Perform active rotation taking a0-coords to a2-coords
    s1.rotate(s0.axes[0],s0.axes[2])
    assert(value_eq(s1.pos[-1],np.array([-2.15536928,3.46035669,0.86507139])))
    assert(value_eq(s1.axes[-1],np.array([-3.91292278,3.02549423,-1.35344154])))
    assert(value_eq(s1.kaxes[-1],np.array([-0.90768302,0.83458438,-0.15254555])))
    # Perform active rotation taking a2-coords to a0-coords (original positions should be found)
    s1.rotate('a2','a0')
    assert(value_eq(s1.pos,s0.pos))
    assert(value_eq(s1.axes,s0.axes))
    assert(value_eq(s1.kaxes,s0.kaxes))

    # Test the case where rp is not given
    # Perform active rotation taking a2-coords to a0-coords
    R = [[0.2570157723433977, 0.6326366344635742,-0.7305571719594085],
         [0.4370696746690278, 0.5981289557203555, 0.6717230469572912],
         [0.8619240060767753,-0.4919478031900122,-0.12277771249328594]]
    s1.rotate(R)
    assert(value_eq(s1.pos[-1],np.array([-2.15536928,3.46035669,0.86507139])))
    assert(value_eq(s1.axes[-1],np.array([-3.91292278,3.02549423,-1.35344154])))
    assert(value_eq(s1.kaxes[-1],np.array([-0.90768302,0.83458438,-0.15254555])))

    # A final test which places the structure back into its original form
    # Perform passive rotation taking a2-coords to a0-coords (original positions should be found)
    s1.rotate([-0.5871158698555267, -0.8034668669004766, -0.09867091342903483],1.7050154439645373,passive=True)
    assert(value_eq(s1.pos,s0.pos))
    assert(value_eq(s1.axes,s0.axes))
    assert(value_eq(s1.kaxes,s0.kaxes))

#end def test_change_units



def test_diagonal_tiling():
    ref = get_reference_structures()
    diag_tilings = [
        (1, 1, 1),
        (1, 2, 3),
        (1, 2, 4),
        (1, 3, 1),
        (1, 3, 2),
        (1, 3, 3),
        (1, 5, 3),
        (1, 5, 5),
        (1, 5, 6),
        (2, 1, 2),
        (2, 1, 3),
        (2, 2, 2),
        (2, 3, 1),
        (2, 3, 2),
        (2, 3, 3),
        (2, 4, 4),
        (2, 5, 1),
        (2, 5, 2),
        (2, 5, 3),
        (3, 1, 1),
        (3, 1, 2),
        (3, 1, 3),
        (3, 2, 1),
        (3, 2, 3),
        (3, 3, 6),
        (4, 6, 4),
        (5, 5, 1),
        (5, 5, 5),
        (6, 2, 6),
        (6, 3, 1),
        (6, 3, 6),
        (6, 4, 6),
        (6, 6, 4),
        ]
    for s in ref.values():
        for tvec in diag_tilings:
            st = s.tile(tvec)
            st.check_tiling()
        #end for
    #end for
#end test diagonal_tiling



def test_matrix_tiling():
    ref = get_reference_structures()
    matrix_tilings = [
        (-3,-2, 0,-2,-2,-3, 3, 2,-1),
        (-3,-1, 3, 0, 1, 1,-3, 3,-3),
        (-3, 0,-2,-3, 0, 3, 2,-3, 0),
        (-3, 1, 0,-3, 3,-3, 0,-2, 1),
        (-2,-1, 2, 3,-3,-3,-2, 2,-2),
        (-2, 0, 3,-2, 1,-1,-3, 0, 1),
        (-2, 1,-3,-3, 0, 3, 2, 0, 3),
        (-2, 2,-3,-1, 0, 1,-1,-2, 3),
        (-1, 3, 2,-3, 2,-2, 3,-3,-1),
        (-1, 3, 3,-3, 3, 0,-3,-1, 1),
        ( 0,-1,-2, 2, 3, 1, 3,-2, 0),
        ( 0, 1, 3,-2, 3, 1, 2, 1, 2),
        ( 0, 3,-1,-1,-1, 2, 2, 3, 2),
        ( 1,-3,-3,-3, 3, 0,-2, 2,-2),
        ( 1,-2, 2, 1, 1, 1, 3, 2,-1),
        ( 1, 0, 1,-3, 2, 1, 1, 2,-2),
        ( 1, 2, 1,-2, 1,-1,-2, 3, 2),
        ( 1, 2, 1, 2, 1,-1, 3, 2, 2),
        ( 1, 2, 2,-2, 1, 0, 1, 0,-1),
        ( 1, 2, 2, 1, 0, 1,-3, 0,-2),
        ( 1, 3,-1, 0, 1,-2, 1, 0, 2),
        ( 1, 3, 0,-1, 0,-3, 2, 0, 2),
        ( 1, 3, 0, 0,-2,-2,-1,-1, 1),
        ( 1, 3, 1,-3, 2, 0, 0, 0, 2),
        ( 2,-3, 0, 2, 2,-3,-1,-2, 0),
        ( 2,-2, 1, 3, 3,-2,-2, 1,-3),
        ( 2,-1, 2,-1, 0,-3, 2, 0, 1),
        ( 2,-1, 2, 0,-2, 0,-2, 0, 0),
        ( 2,-1, 3, 2, 1, 2, 1,-1,-3),
        ( 2, 1, 2, 0,-3,-2,-2,-3,-1),
        ( 2, 2, 1,-3,-2,-3, 2,-1,-2),
        ( 2, 3,-3, 1, 3, 1, 2,-2,-1),
        ( 3,-3, 0, 1,-2, 3, 2, 1, 1),
        ( 3,-2, 3, 3,-3,-3, 0, 0,-1),
        ( 3,-1, 2,-3, 2,-2, 3, 2,-1),
        ( 3, 0,-3, 0, 2,-1, 3,-2,-1),
        ( 3, 0, 2, 3,-2,-3,-3,-2, 1),
        ( 3, 1, 1,-2,-1,-3, 3, 1, 0),
        ( 3, 2,-3,-2, 2, 1, 1, 0,-1),
        ( 3, 2,-2,-1,-3,-1, 3, 3, 2),
        ( 3, 2, 3,-1, 2, 2, 0,-1, 0),
        ( 3, 3,-1, 0,-3, 2,-3,-1, 0),
        ( 3, 3, 1,-3,-2,-3, 2,-3, 3),
        ( 3, 3, 1, 1,-2, 2, 2,-2, 0),
        ]
    #for name in sorted(ref.keys()):
    for name in ['diamond_prim']:
        s = ref[name]
        npass = 0
        for tmat in matrix_tilings:
            tmat = np.array(tmat,dtype=int)
            npe.reshape_inplace(tmat, (3, 3))
            st = s.tile(tmat)
            st.check_tiling()
        #end for
    #end for
#end def test_matrix_tiling



def test_gen_molecule():
    """
    Create an H2O molecule.
    """
    from ..structure import generate_structure

    h2o = generate_structure(
        elem  = ['O','H','H'],
        pos   = [[0.000000, 0.000000, 0.000000],
                 [0.000000,-0.757160, 0.586260],
                 [0.000000, 0.757160, 0.586260]],
        units = 'A', # Angstroms
        )

    # print important internal attributes
    assert(tuple(h2o.elem)==tuple('OHH'))
    assert(value_eq(h2o.pos[2,2],0.586260))
    assert(h2o.units=='A')
#end def demo_h2o_gen



def test_gen_diamond_direct():
    """
    Create a conventional cell of diamond directly.
    """
    import numpy as np
    from ..structure import generate_structure

    diamond = generate_structure(
        units = 'A',
        axes  = [[3.57, 0.00, 0.00],
                 [0.00, 3.57, 0.00],
                 [0.00, 0.00, 3.57]],
        elem  = 8*['C'],
        posu  = [[0.00, 0.00, 0.00],
                 [0.25, 0.25, 0.25],
                 [0.00, 0.50, 0.50],
                 [0.25, 0.75, 0.75],
                 [0.50, 0.00, 0.50],
                 [0.75, 0.25, 0.75],
                 [0.50, 0.50, 0.00],
                 [0.75, 0.75, 0.25]],
        )

    assert(diamond.units=='A')
    assert(tuple(diamond.bconds)==tuple('ppp'))
    assert(value_eq(diamond.axes,3.57*np.eye(3)))
    assert(value_eq(list(diamond.center),3*[1.785]))
    assert(value_eq(diamond.kaxes,1.75999588*np.eye(3)))
    assert(list(diamond.elem)==8*['C'])
    assert(value_eq(tuple(diamond.pos[-1]),(2.6775,2.6775,0.8925)))
    assert(len(diamond.kpoints)==0)
    assert(len(diamond.kweights)==0)
    assert(diamond.frozen is None)
    assert(diamond.folded_structure is None)
#end def test_gen_diamond_direct



def test_gen_diamond_lattice():
    """
    Create a conventional cell of diamond from lattice information.
    """
    from ..structure import generate_structure

    diamond = generate_structure(
        lattice   = 'cubic',        # cubic tetragonal orthorhombic rhombohedral
                                    # hexagonal triclinic monoclinic
        cell      = 'conventional', # primitive, conventional
        centering = 'F',            # P A B C I R F
        constants = 3.57,           # a,b,c,alpha,beta,gamma
        units     = 'A',            # A or B
        atoms     = 'C',            # species in primitive cell
        basis     = [[0,0,0],       # basis vectors (optional)
                     [.25,.25,.25]],
        )

    ref = generate_structure(
        units = 'A',
        axes  = [[3.57, 0.00, 0.00],
                 [0.00, 3.57, 0.00],
                 [0.00, 0.00, 3.57]],
        elem  = 8*['C'],
        posu  = [[0.00, 0.00, 0.00],
                 [0.25, 0.25, 0.25],
                 [0.00, 0.50, 0.50],
                 [0.25, 0.75, 0.75],
                 [0.50, 0.00, 0.50],
                 [0.75, 0.25, 0.75],
                 [0.50, 0.50, 0.00],
                 [0.75, 0.75, 0.25]],
        )

    assert(structure_same(diamond,ref))

#end def test_gen_diamond_lattice



def test_gen_graphene():
    """
    Create a graphene cell using stored information.
    """
    from ..structure import generate_structure

    graphene = generate_structure(
        structure = 'graphene',
        cell      = 'prim',
        )

    ref = generate_structure(
        units = 'A',
        axes  = [[ 2.46200000e+00,  0.00000000e+00,  0.00000000e+00],
                 [-1.23100000e+00,  2.13215454e+00,  0.00000000e+00],
                 [ 9.18485099e-16,  1.59086286e-15,  1.50000000e+01]],
        elem  = ['C','C'],
        pos   = [[0.   ,      0.        , 0.        ],
                 [1.231,      0.71071818, 0.        ]],
        )

    assert(structure_same(graphene,ref))
#end def test_gen_graphene


def test_gen_atom():
    ref_axes = np.array([
        [4, 0, 0],
        [0, 4, 0],
        [0, 0, 4],
        ], dtype=float)
    ref_background_charge = 0
    ref_bconds = ["p", "p", "p"]
    ref_center = np.array([2, 2, 2], dtype=float)
    ref_dim = 3
    ref_elem = ["He"]
    ref_kaxes = np.array([
        [1.57079633, 0.00000000, 0.00000000],
        [0.00000000, 1.57079633, 0.00000000],
        [0.00000000, 0.00000000, 1.57079633],
        ], dtype=float)
    ref_kpoints = np.array([
        [0.00000000, 0.00000000, 0.00000000],
        [0.78539816, 0.00000000, 0.00000000],
        [0.00000000, 0.78539816, 0.00000000],
        [0.78539816, 0.78539816, 0.00000000],
        [0.00000000, 0.00000000, 0.78539816],
        [0.78539816, 0.00000000, 0.78539816],
        [0.00000000, 0.78539816, 0.78539816],
        [0.78539816, 0.78539816, 0.78539816],
        ])
    ref_kweights = np.array([1, 1, 1, 1, 1, 1, 1, 1], dtype=float)
    ref_pos = np.array([
        [2.000, 2.000, 2.000],
        ], dtype=float)
    ref_scale = 1.0
    ref_units = "A"

    structure = generate_atom_structure(
        atom       = "He",
        units      = "A",
        Lbox       = 4.0,
        kgrid      = [2, 2, 2],
        bconds     = ["p", "p", "p"],
        )

    np.testing.assert_allclose(structure.pos,      ref_pos)
    np.testing.assert_allclose(structure.axes,     ref_axes)
    np.testing.assert_allclose(structure.center,   ref_center)
    np.testing.assert_allclose(structure.kaxes,    ref_kaxes)
    np.testing.assert_allclose(structure.kpoints,  ref_kpoints)
    np.testing.assert_allclose(structure.kweights, ref_kweights)
    assert(structure.elem.tolist()     == ref_elem)
    assert(structure.dim               == ref_dim)
    assert(structure.bconds.tolist()   == ref_bconds)
    assert(structure.scale             == ref_scale)
    assert(structure.units             == ref_units)
    assert(structure.background_charge == ref_background_charge)
#end def test_gen_atom


def test_gen_dimer():
    ref_axes = np.array([
        [4, 0, 0],
        [0, 4, 0],
        [0, 0, 4],
        ], dtype=float)
    ref_background_charge = 0
    ref_bconds = ["p", "p", "p"]
    ref_center = np.array([2, 2, 2], dtype=float)
    ref_dim = 3
    ref_elem = ["O", "O"]
    ref_kaxes = np.array([
        [1.57079633, 0.00000000, 0.00000000],
        [0.00000000, 1.57079633, 0.00000000],
        [0.00000000, 0.00000000, 1.57079633],
        ], dtype=float)
    ref_kpoints = np.array([
        [0.00000000, 0.00000000, 0.00000000],
        [0.78539816, 0.00000000, 0.00000000],
        [0.00000000, 0.78539816, 0.00000000],
        [0.78539816, 0.78539816, 0.00000000],
        [0.00000000, 0.00000000, 0.78539816],
        [0.78539816, 0.00000000, 0.78539816],
        [0.00000000, 0.78539816, 0.78539816],
        [0.78539816, 0.78539816, 0.78539816],
        ])
    ref_kweights = np.array([1, 1, 1, 1, 1, 1, 1, 1], dtype=float)
    ref_pos = np.array([
        [1.375, 2.000, 2.000],
        [2.625, 2.000, 2.000],
        ], dtype=float)
    ref_scale = 1.0
    ref_units = "A"

    structure = generate_dimer_structure(
        dimer      = ["O", "O"],
        units      = "A",
        separation = 1.25,
        Lbox       = 4.0,
        kgrid      = [2, 2, 2],
        bconds     = ["p", "p", "p"],
        )

    np.testing.assert_allclose(structure.pos,      ref_pos)
    np.testing.assert_allclose(structure.axes,     ref_axes)
    np.testing.assert_allclose(structure.center,   ref_center)
    np.testing.assert_allclose(structure.kaxes,    ref_kaxes)
    np.testing.assert_allclose(structure.kpoints,  ref_kpoints)
    np.testing.assert_allclose(structure.kweights, ref_kweights)
    assert(structure.elem.tolist()     == ref_elem)
    assert(structure.dim               == ref_dim)
    assert(structure.bconds.tolist()   == ref_bconds)
    assert(structure.scale             == ref_scale)
    assert(structure.units             == ref_units)
    assert(structure.background_charge == ref_background_charge)
#end def test_gen_dimer


def test_gen_trimer():
    ref_axes = np.array([
        [4, 0, 0],
        [0, 4, 0],
        [0, 0, 4],
        ], dtype=float)
    ref_background_charge = 0
    ref_bconds = ["p", "p", "p"]
    ref_center = np.array([2, 2, 2], dtype=float)
    ref_dim = 3
    ref_elem = ["O", "H", "H"]
    ref_kaxes = np.array([
        [1.57079633, 0.00000000, 0.00000000],
        [0.00000000, 1.57079633, 0.00000000],
        [0.00000000, 0.00000000, 1.57079633],
        ], dtype=float)
    ref_kpoints = np.array([
        [0.00000000, 0.00000000, 0.00000000],
        [0.78539816, 0.00000000, 0.00000000],
        [0.00000000, 0.78539816, 0.00000000],
        [0.78539816, 0.78539816, 0.00000000],
        [0.00000000, 0.00000000, 0.78539816],
        [0.78539816, 0.00000000, 0.78539816],
        [0.00000000, 0.78539816, 0.78539816],
        [0.78539816, 0.78539816, 0.78539816],
        ])
    ref_kweights = np.array([1, 1, 1, 1, 1, 1, 1, 1], dtype=float)
    ref_pos = np.array([
        [1.62519, 1.51592618, 2.0000],
        [2.62519, 1.51592618, 2.0000],
        [1.37481, 2.48407382, 2.0000],
        ], dtype=float)
    ref_scale = 1.0
    ref_units = "A"

    structure = generate_trimer_structure(
        trimer     = ["O", "H", "H"],
        units      = "A",
        separation = [1.0, 1.0],
        angle      = 104.5,
        Lbox       = 4.0,
        kgrid      = [2, 2, 2],
        )

    np.testing.assert_allclose(structure.pos,      ref_pos)
    np.testing.assert_allclose(structure.axes,     ref_axes)
    np.testing.assert_allclose(structure.center,   ref_center)
    np.testing.assert_allclose(structure.kaxes,    ref_kaxes)
    np.testing.assert_allclose(structure.kpoints,  ref_kpoints)
    np.testing.assert_allclose(structure.kweights, ref_kweights)
    assert(structure.elem.tolist()     == ref_elem)
    assert(structure.dim               == ref_dim)
    assert(structure.bconds.tolist()   == ref_bconds)
    assert(structure.scale             == ref_scale)
    assert(structure.units             == ref_units)
    assert(structure.background_charge == ref_background_charge)
#end def test_gen_trimer


def test_read_write(tmp_path):
    """
    Write/read conventional diamond cell to/from XYZ, XSF, and POSCAR formats.
    """
    from ..structure import generate_structure, read_structure

    d8 = generate_structure(
        structure = 'diamond',
        cell      = 'conv',
        )

    # Write an XYZ file
    xyz_file = tmp_path / 'diamond8.xyz'
    d8.write(xyz_file)

    # Write an XSF file
    xsf_file = tmp_path / 'diamond8.xsf'
    d8.write(xsf_file)

    # Write a POSCAR file
    poscar_file = tmp_path / 'diamond8.POSCAR'
    d8.write(poscar_file)

    # Read an XYZ file
    d8_xyz = read_structure(xyz_file) # no cell info
    assert(value_eq(d8_xyz.elem,d8.elem))
    assert(value_eq(d8_xyz.pos,d8.pos))

    # Read an XSF file
    d8_xsf = read_structure(xsf_file)
    assert(structure_same(d8_xsf,d8))

    # Read a POSCAR file
    d8_poscar = read_structure(poscar_file)

    assert(structure_same(d8_poscar,d8))
#end def test_read_write



def test_read_cif():
    """
    Read La2CuO4 structure from a CIF file.
    """
    _ = pytest.importorskip("cif2cell")
    _ = pytest.importorskip("CifFile")
    from ..structure import read_structure,generate_structure

    # Read from CIF file
    s = read_structure(str(TEST_FILES['La2CuO4_ICSD69312.cif']))

    ref = generate_structure(
        units = 'A',
        axes  = [[ 2.665,   0.    , -6.5525],
                 [ 0.   ,   5.4126,  0.    ],
                 [ 2.665,   0.    ,  6.5525]],
        elem  = 'La La La La Cu Cu O O O O O O O O'.split(),
        pos   = [[ 2.665 ,      5.37038172, -1.8071795 ],
                 [ 2.665 ,      2.74851828,  4.7453205 ],
                 [ 2.665 ,      2.66408172, -4.7453205 ],
                 [ 2.665 ,      0.04221828,  1.8071795 ],
                 [ 0.    ,      0.        ,  0.        ],
                 [ 2.665 ,      2.7063    ,  0.        ],
                 [ 1.3325,      1.35315   , -0.128429  ],
                 [ 3.9975,      4.05945   ,  0.128429  ],
                 [ 3.9975,      1.35315   , -0.128429  ],
                 [ 1.3325,      4.05945   ,  0.128429  ],
                 [ 2.665 ,      0.23490684, -4.1398695 ],
                 [ 2.665 ,      2.47139316,  2.4126305 ],
                 [ 2.665 ,      2.94120684, -2.4126305 ],
                 [ 2.665 ,      5.17769316,  4.1398695 ]],
        )

    assert(structure_same(s,ref))

#end def test_read_cif



def test_bounding_box():
    import numpy as np
    from ..structure import generate_structure,read_structure

    h2o = generate_structure(
        elem  = ['O','H','H'],
        pos   = [[0.000000, 0.000000, 0.000000],
                 [0.000000,-0.757160, 0.586260],
                 [0.000000, 0.757160, 0.586260]],
        units = 'A', # Angstroms
        )

    # add a box by hand to the water molecule
    h2o_diy = deepcopy(h2o)
    h2o_diy.set_axes(8.0*np.eye(3))
    assert(value_eq(h2o_diy.axes,8.*np.eye(3)))

    # automatically add a bounding box to the water molecule
    h2o_auto = deepcopy(h2o)
    h2o_auto.bounding_box(box='cubic',minsize=8.0)
    assert(value_eq(h2o_auto.axes,8.*np.eye(3)))
    assert(value_eq(tuple(h2o_auto.pos[-1]),(4.,4.75716,4.29313)))


    s = read_structure(TEST_FILES['coronene.xyz'])

    # make a bounding box that is at least 5 A from the nearest atom
    s.bounding_box(mindist=5.0)

    ref_axes = np.array(
        [[16.4035,  0.    ,  0.    ],
         [ 0.    , 16.3786,  0.    ],
         [ 0.    ,  0.    , 10.    ]])

    assert(value_eq(s.axes,ref_axes))
    assert(value_eq(s.pos[:,2].min(),5.0))
    assert(value_eq(s.pos[:,2].max(),5.0))

#end def test_bounding_box



def test_opt_tiling():
    import numpy as np
    from ..structure import generate_structure

    dprim = generate_structure(
        structure = 'diamond',
        cell      = 'prim',
        )

    dopt = dprim.tile_opt(4)

    tmatrix_ref = np.array([[ 1, -1,  1],
                            [ 1,  1, -1],
                            [-1,  1,  1]])
    assert(value_eq(dopt.tmatrix,tmatrix_ref))
    assert(len(dopt.elem)==4*len(dprim.elem))
    assert(value_eq(dopt.axes,3.57*np.eye(3)))
#end def test_opt_tiling


def test_opt_tiling_mask():
    import numpy as np
    from ..structure import optimal_tilematrix

    axes = np.eye(3).tolist()
    reference = ((1, 1, 0), (0, 1, 0), (0, 0, 1))
    search = dict(dn=0,nc=1,Tref=reference)
    for mask in (
        [True, True, False],
        [list(row) for row in reference],
        reference,
        np.array(reference,dtype=bool),
        ):
        matrix,radius = optimal_tilematrix(axes,1.1,mask=mask,**search)
        np.testing.assert_array_equal(matrix,reference)
        assert radius == pytest.approx(0.5)

    with pytest.raises(RuntimeError,match='cells that passed the filter: 0'):
        optimal_tilematrix(axes,1,mask=np.eye(3,dtype=bool),**search)
    with pytest.raises(ValueError,match='mask must contain 3 entries'):
        optimal_tilematrix(axes,1,mask=[True, False],**search)
#end def test_opt_tiling_mask



def test_primitive_search():
    """
    Find the primitive cell given a supercell.
    """
    _ = pytest.importorskip("spglib")
    _ = pytest.importorskip("seekpath")
    from ..structure import generate_structure

    d2 = generate_structure(
        structure = 'diamond',
        cell      = 'prim',
        )

    tmatrix = [[ 2, -2,  2],
               [ 2,  2, -2],
               [-2,  2,  2]]

    d64 = d2.tile(tmatrix)

    # Remove all traces of the 2 atom cell, supercell is all that remains
    d64.remove_folded()
    del d2

    # Find the primitive cell from the supercell
    dprim = d64.primitive()

    tmatrix = d64.tilematrix(dprim)

    axes_ref = np.array([[0.   , 1.785, 1.785],
                         [1.785, 0.   , 1.785],
                         [1.785, 1.785, 0.   ]])
    tmatrix_ref = np.array([[-2,  2,  2],
                            [ 2, -2,  2],
                            [ 2,  2, -2]])

    assert(value_eq(dprim.axes,axes_ref))
    assert(value_eq(tmatrix,tmatrix_ref))

#end def test_primitive_search



def test_unit_coords():
    """
    Get atomic positions in unit coordinates.
    """
    import numpy as np
    from ..structure import generate_structure

    s = generate_structure(
        structure = 'diamond',
        cell      = 'prim',
        tiling    = (2,2,2),
        )

    upos_ref = np.array([
        [ 0.000, 0.000, 0.000 ],
        [ 0.125, 0.125, 0.125 ],
        [ 0.500, 0.000, 0.000 ],
        [ 0.625, 0.125, 0.125 ],
        [ 0.000, 0.500, 0.000 ],
        [ 0.125, 0.625, 0.125 ],
        [ 0.500, 0.500, 0.000 ],
        [ 0.625, 0.625, 0.125 ],
        [ 0.000, 0.000, 0.500 ],
        [ 0.125, 0.125, 0.625 ],
        [ 0.500, 0.000, 0.500 ],
        [ 0.625, 0.125, 0.625 ],
        [ 0.000, 0.500, 0.500 ],
        [ 0.125, 0.625, 0.625 ],
        [ 0.500, 0.500, 0.500 ],
        [ 0.625, 0.625, 0.625 ]])

    upos = s.pos_unit()

    upos[np.abs(upos-1.0)<1e-10] = 0.0

    assert(value_eq(upos,upos_ref))

#end def test_unit_coords



def test_monkhorst_pack_kpoints():
    """
    Add k-points according to Monkhorst-Pack grid.
    """
    import numpy as np
    from ..developer import obj
    from ..structure import generate_structure

    g11 = generate_structure(
        structure = 'graphene',
        cell      = 'prim',
        )

    g44g_gen = generate_structure(
        structure = 'graphene',
        cell      = 'prim',
        tiling    = (4,4,1),
        kgrid     = (2,2,1),
        kshift    = (0,0,0),
        )

    g44s_gen = generate_structure(
        structure = 'graphene',
        cell      = 'prim',
        tiling    = (4,4,1),
        kgrid     = (2,2,1),
        kshift    = (0.5,0.5,0),
        )

    g44g_ukp_ref = np.array([
        [0.0, 0.0, 0.0],
        [0.5, 0.0, 0.0],
        [0.0, 0.5, 0.0],
        [0.5, 0.5, 0.0]])

    g44s_ukp_ref = np.array([
        [0.25, 0.25, 0.00],
        [0.75, 0.25, 0.00],
        [0.25, 0.75, 0.00],
        [0.75, 0.75, 0.00]])

    g11g_ukp_ref = np.array([
        [ 0.000, 0.000, 0.000 ],
        [ 0.125, 0.000, 0.000 ],
        [ 0.000, 0.125, 0.000 ],
        [ 0.125, 0.125, 0.000 ],
        [ 0.250, 0.000, 0.000 ],
        [ 0.375, 0.000, 0.000 ],
        [ 0.250, 0.125, 0.000 ],
        [ 0.375, 0.125, 0.000 ],
        [ 0.500, 0.000, 0.000 ],
        [ 0.625, 0.000, 0.000 ],
        [ 0.500, 0.125, 0.000 ],
        [ 0.625, 0.125, 0.000 ],
        [ 0.750, 0.000, 0.000 ],
        [ 0.875, 0.000, 0.000 ],
        [ 0.750, 0.125, 0.000 ],
        [ 0.875, 0.125, 0.000 ],
        [ 0.000, 0.250, 0.000 ],
        [ 0.125, 0.250, 0.000 ],
        [ 0.000, 0.375, 0.000 ],
        [ 0.125, 0.375, 0.000 ],
        [ 0.250, 0.250, 0.000 ],
        [ 0.375, 0.250, 0.000 ],
        [ 0.250, 0.375, 0.000 ],
        [ 0.375, 0.375, 0.000 ],
        [ 0.500, 0.250, 0.000 ],
        [ 0.625, 0.250, 0.000 ],
        [ 0.500, 0.375, 0.000 ],
        [ 0.625, 0.375, 0.000 ],
        [ 0.750, 0.250, 0.000 ],
        [ 0.875, 0.250, 0.000 ],
        [ 0.750, 0.375, 0.000 ],
        [ 0.875, 0.375, 0.000 ],
        [ 0.000, 0.500, 0.000 ],
        [ 0.125, 0.500, 0.000 ],
        [ 0.000, 0.625, 0.000 ],
        [ 0.125, 0.625, 0.000 ],
        [ 0.250, 0.500, 0.000 ],
        [ 0.375, 0.500, 0.000 ],
        [ 0.250, 0.625, 0.000 ],
        [ 0.375, 0.625, 0.000 ],
        [ 0.500, 0.500, 0.000 ],
        [ 0.625, 0.500, 0.000 ],
        [ 0.500, 0.625, 0.000 ],
        [ 0.625, 0.625, 0.000 ],
        [ 0.750, 0.500, 0.000 ],
        [ 0.875, 0.500, 0.000 ],
        [ 0.750, 0.625, 0.000 ],
        [ 0.875, 0.625, 0.000 ],
        [ 0.000, 0.750, 0.000 ],
        [ 0.125, 0.750, 0.000 ],
        [ 0.000, 0.875, 0.000 ],
        [ 0.125, 0.875, 0.000 ],
        [ 0.250, 0.750, 0.000 ],
        [ 0.375, 0.750, 0.000 ],
        [ 0.250, 0.875, 0.000 ],
        [ 0.375, 0.875, 0.000 ],
        [ 0.500, 0.750, 0.000 ],
        [ 0.625, 0.750, 0.000 ],
        [ 0.500, 0.875, 0.000 ],
        [ 0.625, 0.875, 0.000 ],
        [ 0.750, 0.750, 0.000 ],
        [ 0.875, 0.750, 0.000 ],
        [ 0.750, 0.875, 0.000 ],
        [ 0.875, 0.875, 0.000 ]])

    g11s_ukp_ref = np.array([
        [ 0.0625, 0.0625, 0.0000 ],
        [ 0.1875, 0.0625, 0.0000 ],
        [ 0.0625, 0.1875, 0.0000 ],
        [ 0.1875, 0.1875, 0.0000 ],
        [ 0.3125, 0.0625, 0.0000 ],
        [ 0.4375, 0.0625, 0.0000 ],
        [ 0.3125, 0.1875, 0.0000 ],
        [ 0.4375, 0.1875, 0.0000 ],
        [ 0.5625, 0.0625, 0.0000 ],
        [ 0.6875, 0.0625, 0.0000 ],
        [ 0.5625, 0.1875, 0.0000 ],
        [ 0.6875, 0.1875, 0.0000 ],
        [ 0.8125, 0.0625, 0.0000 ],
        [ 0.9375, 0.0625, 0.0000 ],
        [ 0.8125, 0.1875, 0.0000 ],
        [ 0.9375, 0.1875, 0.0000 ],
        [ 0.0625, 0.3125, 0.0000 ],
        [ 0.1875, 0.3125, 0.0000 ],
        [ 0.0625, 0.4375, 0.0000 ],
        [ 0.1875, 0.4375, 0.0000 ],
        [ 0.3125, 0.3125, 0.0000 ],
        [ 0.4375, 0.3125, 0.0000 ],
        [ 0.3125, 0.4375, 0.0000 ],
        [ 0.4375, 0.4375, 0.0000 ],
        [ 0.5625, 0.3125, 0.0000 ],
        [ 0.6875, 0.3125, 0.0000 ],
        [ 0.5625, 0.4375, 0.0000 ],
        [ 0.6875, 0.4375, 0.0000 ],
        [ 0.8125, 0.3125, 0.0000 ],
        [ 0.9375, 0.3125, 0.0000 ],
        [ 0.8125, 0.4375, 0.0000 ],
        [ 0.9375, 0.4375, 0.0000 ],
        [ 0.0625, 0.5625, 0.0000 ],
        [ 0.1875, 0.5625, 0.0000 ],
        [ 0.0625, 0.6875, 0.0000 ],
        [ 0.1875, 0.6875, 0.0000 ],
        [ 0.3125, 0.5625, 0.0000 ],
        [ 0.4375, 0.5625, 0.0000 ],
        [ 0.3125, 0.6875, 0.0000 ],
        [ 0.4375, 0.6875, 0.0000 ],
        [ 0.5625, 0.5625, 0.0000 ],
        [ 0.6875, 0.5625, 0.0000 ],
        [ 0.5625, 0.6875, 0.0000 ],
        [ 0.6875, 0.6875, 0.0000 ],
        [ 0.8125, 0.5625, 0.0000 ],
        [ 0.9375, 0.5625, 0.0000 ],
        [ 0.8125, 0.6875, 0.0000 ],
        [ 0.9375, 0.6875, 0.0000 ],
        [ 0.0625, 0.8125, 0.0000 ],
        [ 0.1875, 0.8125, 0.0000 ],
        [ 0.0625, 0.9375, 0.0000 ],
        [ 0.1875, 0.9375, 0.0000 ],
        [ 0.3125, 0.8125, 0.0000 ],
        [ 0.4375, 0.8125, 0.0000 ],
        [ 0.3125, 0.9375, 0.0000 ],
        [ 0.4375, 0.9375, 0.0000 ],
        [ 0.5625, 0.8125, 0.0000 ],
        [ 0.6875, 0.8125, 0.0000 ],
        [ 0.5625, 0.9375, 0.0000 ],
        [ 0.6875, 0.9375, 0.0000 ],
        [ 0.8125, 0.8125, 0.0000 ],
        [ 0.9375, 0.8125, 0.0000 ],
        [ 0.8125, 0.9375, 0.0000 ],
        [ 0.9375, 0.9375, 0.0000 ]])

    # Perform a 4x4 tiling of the primitive cell
    g44 = g11.tile(4,4,1)

    # Add a Gamma-centered 2x2 Monkhorst-Pack grid
    g44g = deepcopy(g44)
    g11g = g44g.folded_structure

    g44g.add_kmesh(kgrid=(2,2,1),kshift=(0,0,0))
    assert(structure_same(g44g,g44g_gen))
    assert(structure_same(g11g,g44g_gen.folded_structure))
    assert(len(g44g.kpoints)==4)
    assert(len(g11g.kpoints)==64)
    assert(value_eq(g44g.kpoints_unit(),g44g_ukp_ref))
    assert(value_eq(g11g.kpoints_unit(),g11g_ukp_ref))

    # Add a shifted 2x2 Monkhorst-Pack grid
    g44s = deepcopy(g44)
    g11s = g44s.folded_structure

    g44s.add_kmesh(kgrid=(2,2,1),kshift=(0.5,0.5,0))
    assert(structure_same(g44s,g44s_gen))
    assert(structure_same(g11s,g44s_gen.folded_structure))
    assert(len(g44s.kpoints)==4)
    assert(len(g11s.kpoints)==64)
    assert(value_eq(g44s.kpoints_unit(),g44s_ukp_ref))
    assert(value_eq(g11s.kpoints_unit(),g11s_ukp_ref))

    # Get the mapping between supercell and primitive cell k-points
    kmap_ref = obj({
        0 : {0,32,4,48,8,60,12,44,16,40,20,56,24,52,28,36},
        1 : {1,61,5,49,9,13,45,17,37,25,53,41,57,33,29,21},
        2 : {2,50,54,6,26,10,62,34,14,18,46,22,58,38,42,30},
        3 : {35,3,51,7,63,23,47,15,27,43,19,11,55,39,59,31},
        })

    kmap = g44s.kmap()
    assert(object_eq(kmap,kmap_ref))

#end def test_monkhorst_pack_kpoints



def test_symm_kpoints():
    """
    Add symmetrized Monkhorst-Pack kpoints.
    """
    _ = pytest.importorskip("spglib")
    from ..structure import generate_structure

    # Note: this demo requires spglib

    g44 = generate_structure(
        structure  = 'graphene',
        cell       = 'prim',
        tiling     = (4,4,1),
        kgrid      = (4,4,1),
        kshift     = (0,0,0),
        symm_kgrid = True,
        )

    g11 = g44.folded_structure

    g44_kw_ref = np.array([1,6,3,6],dtype=float)

    g44_ukp_ref = np.array([
        [ 0.00, 0.00, 0.00 ],
        [ 0.25, 0.00, 0.00 ],
        [ 0.50, 0.00, 0.00 ],
        [ 0.25, 0.25, 0.00 ]])

    g11_ukp_ref = np.array([
        [ 0.0000, 0.0000, 0.0000 ],
        [ 0.0625, 0.0000, 0.0000 ],
        [ 0.1250, 0.0000, 0.0000 ],
        [ 0.0625, 0.0625, 0.0000 ],
        [ 0.2500, 0.0000, 0.0000 ],
        [ 0.3125, 0.0000, 0.0000 ],
        [ 0.3750, 0.0000, 0.0000 ],
        [ 0.3125, 0.0625, 0.0000 ],
        [ 0.5000, 0.0000, 0.0000 ],
        [ 0.5625, 0.0000, 0.0000 ],
        [ 0.6250, 0.0000, 0.0000 ],
        [ 0.5625, 0.0625, 0.0000 ],
        [ 0.7500, 0.0000, 0.0000 ],
        [ 0.8125, 0.0000, 0.0000 ],
        [ 0.8750, 0.0000, 0.0000 ],
        [ 0.8125, 0.0625, 0.0000 ],
        [ 0.0000, 0.2500, 0.0000 ],
        [ 0.0625, 0.2500, 0.0000 ],
        [ 0.1250, 0.2500, 0.0000 ],
        [ 0.0625, 0.3125, 0.0000 ],
        [ 0.2500, 0.2500, 0.0000 ],
        [ 0.3125, 0.2500, 0.0000 ],
        [ 0.3750, 0.2500, 0.0000 ],
        [ 0.3125, 0.3125, 0.0000 ],
        [ 0.5000, 0.2500, 0.0000 ],
        [ 0.5625, 0.2500, 0.0000 ],
        [ 0.6250, 0.2500, 0.0000 ],
        [ 0.5625, 0.3125, 0.0000 ],
        [ 0.7500, 0.2500, 0.0000 ],
        [ 0.8125, 0.2500, 0.0000 ],
        [ 0.8750, 0.2500, 0.0000 ],
        [ 0.8125, 0.3125, 0.0000 ],
        [ 0.0000, 0.5000, 0.0000 ],
        [ 0.0625, 0.5000, 0.0000 ],
        [ 0.1250, 0.5000, 0.0000 ],
        [ 0.0625, 0.5625, 0.0000 ],
        [ 0.2500, 0.5000, 0.0000 ],
        [ 0.3125, 0.5000, 0.0000 ],
        [ 0.3750, 0.5000, 0.0000 ],
        [ 0.3125, 0.5625, 0.0000 ],
        [ 0.5000, 0.5000, 0.0000 ],
        [ 0.5625, 0.5000, 0.0000 ],
        [ 0.6250, 0.5000, 0.0000 ],
        [ 0.5625, 0.5625, 0.0000 ],
        [ 0.7500, 0.5000, 0.0000 ],
        [ 0.8125, 0.5000, 0.0000 ],
        [ 0.8750, 0.5000, 0.0000 ],
        [ 0.8125, 0.5625, 0.0000 ],
        [ 0.0000, 0.7500, 0.0000 ],
        [ 0.0625, 0.7500, 0.0000 ],
        [ 0.1250, 0.7500, 0.0000 ],
        [ 0.0625, 0.8125, 0.0000 ],
        [ 0.2500, 0.7500, 0.0000 ],
        [ 0.3125, 0.7500, 0.0000 ],
        [ 0.3750, 0.7500, 0.0000 ],
        [ 0.3125, 0.8125, 0.0000 ],
        [ 0.5000, 0.7500, 0.0000 ],
        [ 0.5625, 0.7500, 0.0000 ],
        [ 0.6250, 0.7500, 0.0000 ],
        [ 0.5625, 0.8125, 0.0000 ],
        [ 0.7500, 0.7500, 0.0000 ],
        [ 0.8125, 0.7500, 0.0000 ],
        [ 0.8750, 0.7500, 0.0000 ],
        [ 0.8125, 0.8125, 0.0000 ]])

    assert(value_eq(g44.kweights,g44_kw_ref))
    assert(value_eq(g44.kpoints_unit(),g44_ukp_ref))
    assert(value_eq(g11.kpoints_unit(),g11_ukp_ref))

#end def test_symm_kpoints


def test_count_kshells():
    s1 = example_structure_h4()
    kf = 1.465
    kcut = 5*kf
    nksh = s1.count_kshells(kcut)
    assert(nksh==13)
#end def test_count_kshells



def test_rinscribe():
    from ..structure import generate_structure
    s = generate_structure(
        structure = 'graphene',
        cell      = 'prim',
        tiling    = (4,4,1),
        )
    ri = s.rinscribe()
    assert(value_eq(float(ri),4.2643090882345795))
#end def test_rinscribe



def test_rwigner():
    from ..structure import generate_structure
    s = generate_structure(
        structure = 'graphene',
        cell      = 'prim',
        tiling    = (4,4,1),
        )
    rw = s.rwigner()
    assert(value_eq(float(rw),4.924))
#end def test_rwigner



def test_volume():
    gen = get_generated_structures()
    d64 = gen.diamond_64
    assert(value_eq(d64.volume(),363.994344))
#end def test_volume



def test_madelung():
    _ = pytest.importorskip("scipy")
    gen = get_generated_structures()
    d64 = gen.diamond_64
    assert(value_eq(d64.madelung(),-0.210284756321))
#end def test_madelung



def test_makov_payne():
    _ = pytest.importorskip("scipy")
    gen = get_generated_structures()
    d64 = gen.diamond_64
    assert(value_eq(d64.makov_payne(q=1,eps=5.68),0.0185109820705))
    assert(value_eq(d64.makov_payne(q=2,eps=5.68),0.074043928282))
#end def test_makov_payne



def test_min_image_distances():
    """
    Compute minimum image distances between nearest neighbors.
    """
    import numpy as np
    from ..structure import generate_structure
    from .. import numpy_extensions as npe

    g = generate_structure(
        structure = 'graphene',
        cell      = 'prim',
        tiling    = (4,4,1),
        )

    # Get the neighbor (index) table, along with sorted distance
    # and displacement tables.
    nt,dt,vt = g.neighbor_table(distances=True,vectors=True)

    # Restrict to 3 nearest neighbors (not including self at index 0)
    nt = nt[:,1:4]
    dt = dt[:,1:4]
    vt = vt[:,1:4]

    nt_ref = np.array(
        [
            [ 1,  7, 31],
            [ 0,  2, 10],
            [ 1,  3, 25],
            [ 2,  4, 12],
            [ 3,  5, 27],
            [ 4,  6, 14],
            [ 5,  7, 29],
            [ 0,  6,  8],
            [ 7,  9, 15],
            [ 8, 10, 18],
            [ 1,  9, 11],
            [10, 12, 20],
            [ 3, 11, 13],
            [12, 14, 22],
            [ 5, 13, 15],
            [ 8, 14, 16],
            [15, 17, 23],
            [16, 18, 26],
            [ 9, 17, 19],
            [18, 20, 28],
            [11, 19, 21],
            [20, 22, 30],
            [13, 21, 23],
            [16, 22, 24],
            [23, 25, 31],
            [ 2, 24, 26],
            [17, 25, 27],
            [ 4, 26, 28],
            [19, 27, 29],
            [ 6, 28, 30],
            [21, 29, 31],
            [ 0, 24, 30],
            ]
        )

    for nti,nti_ref in zip(nt,nt_ref):
        assert(set(nti)==set(nti_ref))
    #end for

    dist = dt.ravel()
    assert(value_eq(dist.min(),1.42143636))
    assert(value_eq(dist.max(),1.42143636))

    vec = vt.ravel()
    npe.reshape_inplace(vec, (np.prod(dt.shape), 3))
    vdist = np.linalg.norm(vec,axis=1)
    assert(value_eq(vdist,dist))

#end def test_min_image_distances



def test_freeze():
    """
    Freeze sets of atoms to prevent relaxation.
    """
    from ..structure import generate_structure

    g = generate_structure(
        structure = 'graphene',
        cell      = 'prim',
        tiling    = (6,6,1),
        )
    g.recenter((0,0,0))

    # Select atoms to be frozen
    outer_atoms = np.sqrt((g.pos**2).sum(1)) > 3.2

    # Freeze the atoms
    g.freeze(outer_atoms)

    # Get a mask array identifying the frozen atoms
    frozen = g.is_frozen()

    assert((frozen==outer_atoms).all())

#end def test_freeze



def test_embed():
    """
    Embed a "relaxed" structure in a larger pristine cell.
    """
    _ = pytest.importorskip("scipy")
    import numpy as np
    from ..structure import generate_structure
    from .. import numpy_extensions as npe

    center = (0,0,0)

    g = generate_structure(
        structure = 'graphene',
        cell      = 'prim',
        tiling    = (4,4,1),
        )
    g.recenter(center)

    # Represent the "relaxed" cell
    gr = deepcopy(g)
    npos = len(gr.pos)
    dr = gr.min_image_vectors(center)
    npe.reshape_inplace(dr, (npos, 3))
    r = np.linalg.norm(dr,axis=1)
    dilation = 2*r*np.exp(-r)
    for i in range(npos):
        if r[i]>0:
            gr.pos[i] += dilation[i]/r[i]*dr[i]
        #end if
    #end for

    # Represent the unrelaxed large cell
    gl = generate_structure(
        structure = 'graphene',
        cell      = 'rect',
        tiling    = (8,4,1),
        )
    gl.recenter(center)

    # Embed the relaxed cell in the large unrelaxed cell
    ge = deepcopy(gl)
    ge.embed(gr)

    assert(len(ge.elem)==len(gl.elem))
    assert(len(ge.pos)==len(gl.pos))

    # check that the large local distortion made in the small cell
    # is present in the large cell after embedding
    rnn_max_ref = 2.1076122431022664

    # Check small cell distortion max distance
    rnn_max = np.linalg.norm(gr.pos[0]-gr.pos[1])
    assert(value_eq(rnn_max,rnn_max_ref))

    # Check large cell distortion max distance
    rnn_max = np.linalg.norm(ge.pos[0]-ge.pos[1])
    assert(value_eq(rnn_max,rnn_max_ref))
#end def test_embed



def test_interpolate():
    """
    Interpolate between two "relaxed" structures for NEB initialization.
    """
    import numpy as np
    from ..structure import generate_structure

    g = generate_structure(
        structure = 'graphene',
        cell      = 'prim',
        tiling    = (4,4,1),
        )
    g11 = g.folded_structure

    # Make chromium atom positions (pretend like they are above the surface)
    npos = np.dot((1./3,2./3,0),g11.axes)
    npos1 = npos+3*g11.axes[0]
    npos2 = npos1+g11.axes[0]+g11.axes[1]

    # "Relaxed" structure with additional atom on one ring
    gr1 = deepcopy(g)
    gr1.add_atoms(['Cr'],[npos1])

    # "Relaxed" structure with additional atom on neighboring ring
    gr2 = deepcopy(g)
    gr2.add_atoms(['Cr'],[npos2])
    gr2.recenter()

    # Interpolate between the two structures within min. image convention
    spath = gr1.interpolate(gr2,10)

    Cr_positions_ref = np.array([
        [ 7.386     ,  1.42143636,  0.        ],
        [ 7.49790909,  1.61526859,  0.        ],
        [ 7.60981818,  1.80910083,  0.        ],
        [ 7.72172727,  2.00293306,  0.        ],
        [ 7.83363636,  2.19676529,  0.        ],
        [ 7.94554545,  2.39059752,  0.        ],
        [ 8.05745455,  2.58442975,  0.        ],
        [ 8.16936364,  2.77826198,  0.        ],
        [-1.56672727,  2.97209421,  0.        ],
        [-1.45481818,  3.16592644,  0.        ],
        [-1.34290909,  3.35975868,  0.        ],
        [-1.231     ,  3.55359091,  0.        ]])

    Cr_positions = []
    for gr in spath:
        Cr_positions.append(gr.pos[-1])
    #end for
    Cr_positions = np.array(Cr_positions)

    assert(value_eq(Cr_positions,Cr_positions_ref))

#end def test_interpolate


# @pytest.mark.skip(reason="Incorrect code in `check_point_group_operations`")
# def test_point_group_operations():
#     _ = pytest.importorskip("spglib")
#     from ..structure import generate_structure,Crystal

#     nrotations = dict(
#         Ca2CuO3    =  8,
#         CaO        = 48,
#         Cl2Ca2CuO2 = 16,
#         CuO        =  2,
#         CuO2_plane = 16,
#         La2CuO4    =  2,
#         NaCl       = 48,
#         ZnO        =  6,
#         calcium    = 48,
#         copper     = 48,
#         diamond    = 24,
#         graphene   = 12,
#         oxygen     =  4,
#         rocksalt   = 48,
#         wurtzite   =  6,
#         )

#     for struct,cell in sorted(Crystal.known_crystals.keys()):
#         if cell!='prim':
#             continue
#         #end if

#         s = generate_structure(
#             structure = struct,
#             cell      = cell,
#             )

#         rotations = s.point_group_operations()
#         assert(struct in nrotations)
#         assert(len(rotations)==nrotations[struct])

#         valid = s.check_point_group_operations(rotations,exit=False)
#         assert(valid)
#     #end for

# #end def test_point_group_operations



def test_rmg_transform():
    _ = pytest.importorskip("spglib")
    _ = pytest.importorskip("seekpath")
    from numpy import array
    from ..developer import obj
    from ..structure import generate_structure

    ref = obj({
        ('Ca2CuO3', 'conv') : obj(
            R          = array([[ 8.62068966e-01,  0.00000000e+00,  0.00000000e+00],
                                [-5.27865000e-17,  1.16000000e+00,  0.00000000e+00],
                                [-5.27865000e-17, -7.10295144e-17,  1.00000000e+00]]),
            bv         = 'orthorhombic_P',
            tmatrix    = None,
            rmg_inputs = obj(
                a_length             = 3.2500000000000004,
                b_length             = 3.7700000000000005,
                bravais_lattice_type = 'Orthorhombic Primitive',
                c_length             = 12.23,
                length_units         = 'Angstrom',
                ),
            ),
        ('Ca2CuO3', 'prim') : obj(
            R          = array([[ 1.38777878e-17,  1.00000000e+00, -7.13693767e-18],
                                [ 2.77555756e-17,  3.61249492e-17,  3.76307692e+00],
                                [ 2.65739984e-01, -5.79633098e-18, -2.39520632e-17]]),
            bv         = 'orthorhombic_P',
            tmatrix    = array([[0, 1, 1],
                                [1, 0, 1],
                                [1, 1, 0]]),
            rmg_inputs = obj(
                a_length             = 3.2500000000000004,
                b_length             = 3.77,
                bravais_lattice_type = 'Orthorhombic Primitive',
                c_length             = 12.23,
                length_units         = 'Angstrom',
                ),
            ),
        ('CaO', 'conv') : obj(
            R          = array([[ 1.000000e+00,  0.000000e+00,  0.000000e+00],
                                [-6.123234e-17,  1.000000e+00,  0.000000e+00],
                                [-6.123234e-17, -6.123234e-17,  1.000000e+00]]),
            bv         = 'cubic_P',
            tmatrix    = None,
            rmg_inputs = obj(
                a_length             = 4.81,
                b_length             = 4.81,
                bravais_lattice_type = 'Cubic Primitive',
                c_length             = 4.81,
                length_units         = 'Angstrom',
                ),
            ),
        ('CaO', 'prim') : obj(
            R          = array([[-1.28679696e-17,  1.00000000e+00,  1.28679696e-17],
                                [ 1.28679696e-17,  1.28679696e-17,  1.00000000e+00],
                                [ 1.00000000e+00, -1.28679696e-17, -1.28679696e-17]]),
            bv         = 'cubic_F',
            tmatrix    = None,
            rmg_inputs = obj(
                a_length             = 4.81,
                b_length             = 4.81,
                bravais_lattice_type = 'Cubic Face Centered',
                c_length             = 4.81,
                length_units         = 'Angstrom',
                ),
            ),
        ('Cl2Ca2CuO2', 'afm') : obj(
            R          = array([[ 0.70710678,  0.70710678,  0.        ],
                                [-0.70710678,  0.70710678,  0.        ],
                                [ 0.        ,  0.        ,  1.        ]]),
            bv         = 'tetragonal_P',
            tmatrix    = None,
            rmg_inputs = obj(
                a_length             = 5.471592272821505,
                b_length             = 5.471592272821505,
                bravais_lattice_type = 'Tetragonal Primitive',
                c_length             = 15.049999999999999,
                length_units         = 'Angstrom',
                ),
            ),
        ('Cl2Ca2CuO2', 'prim') : obj(
            R          = array([[-1.99922127e-16,  1.00000000e+00,  1.13566145e-16],
                                [ 1.84864975e-17, -1.84864975e-17,  3.88989403e+00],
                                [ 2.57076412e-01,  1.87078112e-18, -1.25038407e-17]]),
            bv         = 'tetragonal_P',
            tmatrix    = array([[0, 1, 1],
                                [1, 0, 1],
                                [1, 1, 0]]),
            rmg_inputs = obj(
                a_length             = 3.8689999999999998,
                b_length             = 3.869,
                bravais_lattice_type = 'Tetragonal Primitive',
                c_length             = 15.05,
                length_units         = 'Angstrom',
                ),
            ),
        ('CuO', 'conv') : obj(
            R          = None,
            bv         = 'monoclinic_P',
            tmatrix    = None,
            rmg_inputs = obj(
                ),
            ),
        ('ZnO', 'conv') : obj(
            R          = array([[ 1.00000000e+00,  0.00000000e+00,  0.00000000e+00],
                                [-2.51021563e-16,  1.00000000e+00,  0.00000000e+00],
                                [-6.12323400e-17, -1.06057524e-16,  1.00000000e+00]]),
            bv         = 'hexagonal_P',
            tmatrix    = None,
            rmg_inputs = obj(
                a_length             = 3.349999999999999,
                b_length             = 3.349999999999999,
                bravais_lattice_type = 'Hexagonal Primitive',
                c_length             = 5.22,
                length_units         = 'Angstrom',
                ),
            ),
        })

    res = obj()
    for struct,cell in ref.keys():
        s = generate_structure(
            structure = struct,
            cell      = cell,
            )
        st,rmg_inputs,R,tmatrix,bv = s.rmg_transform(
            allow_tile    = True,
            allow_general = True,
            all_results   = True,
            )
        res[struct,cell] = obj(
            rmg_inputs = rmg_inputs,
            R          = R,
            tmatrix    = tmatrix,
            bv         = bv,
            )
    #end for

    assert(testing.check_object_eq(res,ref,atol=1e-12))
#end def test_rmg_transform


def test_group_atoms():
    from nexus.structure import Structure

    unordered_elem = ["H", "N", "C", "H", "C", "O", "H", "H", "O", "H"]
    ordered_elem = ["C", "C", "H", "H", "H", "H", "H", "N", "O", "O"]

    structure = Structure(
        axes = np.array([
            [6.00000, 0.00000, 0.00000],
            [0.00000, 6.00000, 0.00000],
            [0.00000, 0.00000, 6.00000],
            ], dtype=np.float64),
        elem = unordered_elem,
        pos = np.array([
            [ 0.711045, 1.361274, 3.966292],
            [ 1.848745, 2.865874, 3.041292],
            [ 0.679145, 1.977474, 3.067692],
            [ 1.827545, 3.514674, 3.813792],
            [-0.580355, 2.805074, 3.070592],
            [-0.510755, 4.011174, 3.052592],
            [ 2.706445, 2.334474, 3.038892],
            [ 0.690245, 1.335874, 2.186592],
            [-1.779455, 2.202274, 3.093292],
            [-2.558655, 2.774774, 3.094192],
            ], dtype=np.float64),
        units="A",
        )

    np.testing.assert_array_equal(structure.elem, unordered_elem)

    structure.group_atoms()
    np.testing.assert_array_equal(structure.elem, ordered_elem)


def test_rename():
    from nexus.structure import Structure

    original_elem = ["N", "C", "C", "O", "O", "H", "H", "H", "H", "H"]

    structure = Structure(
        axes = np.array([
            [6.00000, 0.00000, 0.00000],
            [0.00000, 6.00000, 0.00000],
            [0.00000, 0.00000, 6.00000],
            ], dtype=np.float64),
        elem = original_elem,
        pos = np.array([
            [ 1.848745, 2.865874, 3.041292],
            [ 0.679145, 1.977474, 3.067692],
            [-0.580355, 2.805074, 3.070592],
            [-0.510755, 4.011174, 3.052592],
            [-1.779455, 2.202274, 3.093292],
            [ 1.827545, 3.514674, 3.813792],
            [ 2.706445, 2.334474, 3.038892],
            [ 0.690245, 1.335874, 2.186592],
            [ 0.711045, 1.361274, 3.966292],
            [-2.558655, 2.774774, 3.094192],
            ], dtype=np.float64),
        units="A",
        )

    np.testing.assert_array_equal(structure.elem, original_elem)

    new_elem = ["La", "Np", "Np", "Te", "Te", "Ag", "Ag", "Ag", "Ag", "Ag"]
    structure.rename(
        folded=True,
        N = "La",
        C = "Np",
        O = "Te",
        H = "Ag",
        )

    np.testing.assert_array_equal(structure.elem, new_elem)


def test_reset_axes():
    from nexus.structure import Structure

    original_axes = np.array([
        [6.00000, 0.00000, 0.00000],
        [0.00000, 6.00000, 0.00000],
        [0.00000, 0.00000, 6.00000],
        ], dtype=np.float64)

    original_kaxes = np.array([
        [1.0471975511965976, 0.0, 0.0],
        [0.0, 1.0471975511965976, 0.0],
        [0.0, 0.0, 1.0471975511965976],
        ], dtype=np.float64)

    original_center = np.array([3.0, 3.0, 3.0], dtype=np.float64)

    structure = Structure(
        axes = original_axes,
        elem = ["N", "C", "C", "O", "O", "H", "H", "H", "H", "H"],
        pos = np.array([
            [ 1.848745, 2.865874, 3.041292],
            [ 0.679145, 1.977474, 3.067692],
            [-0.580355, 2.805074, 3.070592],
            [-0.510755, 4.011174, 3.052592],
            [-1.779455, 2.202274, 3.093292],
            [ 1.827545, 3.514674, 3.813792],
            [ 2.706445, 2.334474, 3.038892],
            [ 0.690245, 1.335874, 2.186592],
            [ 0.711045, 1.361274, 3.966292],
            [-2.558655, 2.774774, 3.094192],
            ], dtype=np.float64),
        units="A",
        )

    np.testing.assert_array_equal(structure.axes, original_axes)
    np.testing.assert_array_equal(structure.kaxes, original_kaxes)
    np.testing.assert_array_equal(structure.center, original_center)

    new_axes = np.array([
        [12.00000,  0.00000,  0.00000],
        [ 0.00000, 12.00000,  0.00000],
        [ 0.00000,  0.00000, 12.00000],
        ], dtype=np.float64)

    new_kaxes = np.array([
        [0.5235987755982988, 0.0, 0.0],
        [0.0, 0.5235987755982988, 0.0],
        [0.0, 0.0, 0.5235987755982988],
        ], dtype=np.float64)

    new_center = np.array([6.0, 6.0, 6.0], dtype=np.float64)

    structure.reset_axes(new_axes)

    np.testing.assert_allclose(structure.axes, new_axes)
    np.testing.assert_allclose(structure.kaxes, new_kaxes)
    np.testing.assert_allclose(structure.center, new_center)


def test_reset_axes_none():
    from nexus.structure import Structure

    original_axes = np.array([
        [6.00000, 0.00000, 0.00000],
        [0.00000, 6.00000, 0.00000],
        [0.00000, 0.00000, 6.00000],
        ], dtype=np.float64)

    original_kaxes = np.array([
        [7.0, 0.0, 0.0],
        [0.0, 7.0, 0.0],
        [0.0, 0.0, 7.0],
        ], dtype=np.float64)

    original_center = np.array([400.0, 400.0, 400.0], dtype=np.float64)

    structure = Structure(
        axes = original_axes,
        elem = ["N", "C", "C", "O", "O", "H", "H", "H", "H", "H"],
        pos = np.array([
            [ 1.848745, 2.865874, 3.041292],
            [ 0.679145, 1.977474, 3.067692],
            [-0.580355, 2.805074, 3.070592],
            [-0.510755, 4.011174, 3.052592],
            [-1.779455, 2.202274, 3.093292],
            [ 1.827545, 3.514674, 3.813792],
            [ 2.706445, 2.334474, 3.038892],
            [ 0.690245, 1.335874, 2.186592],
            [ 0.711045, 1.361274, 3.966292],
            [-2.558655, 2.774774, 3.094192],
            ], dtype=np.float64),
        units="A",
        center = original_center,
        )

    structure.kaxes = original_kaxes

    np.testing.assert_array_equal(structure.axes, original_axes)
    np.testing.assert_array_equal(structure.kaxes, original_kaxes)
    np.testing.assert_array_equal(structure.center, original_center)

    ref_kaxes = np.array([
        [1.0471975511965976, 0.0, 0.0],
        [0.0, 1.0471975511965976, 0.0],
        [0.0, 0.0, 1.0471975511965976],
        ], dtype=np.float64)

    ref_center = np.array([3.0, 3.0, 3.0], dtype=np.float64)

    structure.reset_axes(axes = None)

    np.testing.assert_allclose(structure.axes, original_axes)
    np.testing.assert_allclose(structure.kaxes, ref_kaxes)
    np.testing.assert_allclose(structure.center, ref_center)

def test_write_axes():
    from nexus.structure import Structure

    structure = Structure(
        axes = np.array([
            [6.00000,  0.00000,   0.00000],
            [0.00000, 12.00000,   0.00000],
            [0.00000,  0.00000, 300.00000],
            ], dtype=np.float64),
        elem = ["N", "C", "C", "O", "O", "H", "H", "H", "H", "H"],
        pos = np.array([
            [ 1.848745, 2.865874, 3.041292],
            [ 0.679145, 1.977474, 3.067692],
            [-0.580355, 2.805074, 3.070592],
            [-0.510755, 4.011174, 3.052592],
            [-1.779455, 2.202274, 3.093292],
            [ 1.827545, 3.514674, 3.813792],
            [ 2.706445, 2.334474, 3.038892],
            [ 0.690245, 1.335874, 2.186592],
            [ 0.711045, 1.361274, 3.966292],
            [-2.558655, 2.774774, 3.094192],
            ], dtype=np.float64),
        units="A",
        )

    ref_write_axes = (
        "  6.00000000   0.00000000   0.00000000\n"
        "  0.00000000  12.00000000   0.00000000\n"
        "  0.00000000   0.00000000 300.00000000\n"
        )
    calc_write_axes = structure.write_axes()
    assert(text_eq(calc_write_axes, ref_write_axes))


def test_corners():
    from nexus.structure import Structure

    structure = Structure(
        axes = np.array([
            [7.00000,  0.00000,  0.00000],
            [0.00000, 14.00000,  0.00000],
            [0.00000,  0.00000, 35.00000],
            ], dtype=np.float64),
        elem = ["N", "C", "C", "O", "O", "H", "H", "H", "H", "H"],
        pos = np.array([
            [ 1.848745, 2.865874, 3.041292],
            [ 0.679145, 1.977474, 3.067692],
            [-0.580355, 2.805074, 3.070592],
            [-0.510755, 4.011174, 3.052592],
            [-1.779455, 2.202274, 3.093292],
            [ 1.827545, 3.514674, 3.813792],
            [ 2.706445, 2.334474, 3.038892],
            [ 0.690245, 1.335874, 2.186592],
            [ 0.711045, 1.361274, 3.966292],
            [-2.558655, 2.774774, 3.094192],
            ], dtype=np.float64),
        units="A",
        )

    ref_corners = [
        [0.0,  0.0,  0.0],
        [7.0,  0.0,  0.0],
        [0.0, 14.0,  0.0],
        [0.0,  0.0, 35.0],
        [7.0, 14.0,  0.0],
        [0.0, 14.0, 35.0],
        [7.0,  0.0, 35.0],
        [7.0, 14.0, 35.0],
        ]

    np.testing.assert_allclose(structure.corners(), ref_corners)


def test_locate():
    # Glycine
    structure = Structure(
        axes = np.array([
            [6.00000, 0.00000, 0.00000],
            [0.00000, 6.00000, 0.00000],
            [0.00000, 0.00000, 6.00000],
            ], dtype=float),
        elem = ["N", "C", "C", "O", "O", "H", "H", "H", "H", "H"],
        pos = np.array([
            [ 1.848745, 2.865874, 3.041292],
            [ 0.679145, 1.977474, 3.067692],
            [-0.580355, 2.805074, 3.070592],
            [-0.510755, 4.011174, 3.052592],
            [-1.779455, 2.202274, 3.093292],
            [ 1.827545, 3.514674, 3.813792],
            [ 2.706445, 2.334474, 3.038892],
            [ 0.690245, 1.335874, 2.186592],
            [ 0.711045, 1.361274, 3.966292],
            [-2.558655, 2.774774, 3.094192],
            ], dtype=float),
        units="A",
        )

    other_structure = Structure(
        axes = np.array([
            [6.00000, 0.00000, 0.00000],
            [0.00000, 6.00000, 0.00000],
            [0.00000, 0.00000, 6.00000],
            ], dtype=float),
        )

    atoms_inside_cell  = structure.locate(other_structure)
    atoms_outside_cell = structure.locate(other_structure, invert=True)

    assert(set(atoms_inside_cell)  == {0, 1, 5, 6, 7, 8})
    assert(set(atoms_outside_cell) == {9, 2, 3, 4})

    mask_array = np.array([True, True, True, False, False, False, False, False, False, False])

    selected_atoms = structure.locate(mask_array)
    unselected_atoms = structure.locate(mask_array, invert=True)

    assert(set(selected_atoms)   == {0, 1, 2})
    assert(set(unselected_atoms) == {3, 4, 5, 6, 7, 8, 9})

    selected_atoms = structure.locate(1)
    unselected_atoms = structure.locate(1, invert=True)

    assert(set(selected_atoms)   == {1})
    assert(set(unselected_atoms) == {0, 2, 3, 4, 5, 6, 7, 8, 9})

    selected_atoms = structure.locate([0, 1, 2])
    unselected_atoms = structure.locate([0, 1, 2], invert=True)

    assert(set(selected_atoms)   == {0, 1, 2})
    assert(set(unselected_atoms) == {3, 4, 5, 6, 7, 8, 9})

    selected_atoms = structure.locate("O")
    unselected_atoms = structure.locate("O", invert=True)

    assert(set(selected_atoms)   == {3, 4})
    assert(set(unselected_atoms) == {0, 1, 2, 5, 6, 7, 8, 9})

    selected_atoms = structure.locate(["O", "C"])
    unselected_atoms = structure.locate(["O", "C"], invert=True)

    assert(set(selected_atoms)   == {1, 2, 3, 4})
    assert(set(unselected_atoms) == {0, 5, 6, 7, 8, 9})

    # Select Nitrogen and the Hydrogens attached to it
    selected_atoms = structure.locate("N", radii=1.100)
    unselected_atoms = structure.locate("N", invert=True, radii=1.100)

    assert(set(selected_atoms)   == {0, 5, 6})
    assert(set(unselected_atoms) == {1, 2, 3, 4, 7, 8, 9})

    # Select Nitrogen and the Hydrogens attached to it
    # as well as the Oxygens and acidic Hydrogen
    selected_atoms = structure.locate(["N", "O"], radii=[1.100, 1.100, 1.100])
    unselected_atoms = structure.locate(["N", "O"], invert=True, radii=[1.100, 1.100, 1.100])

    assert(set(selected_atoms)   == {0, 3, 4, 5, 6, 9})
    assert(set(unselected_atoms) == {1, 2, 7, 8})


def test_replace_by_positions():
    from ..periodic_table import Elements

    structure = Structure(
        elem = ['H', 'He', 'Li'],
        pos  = np.array([[0., 0., 0.], [1., 0., 0.], [2., 0., 0.]]),
        )
    structure.replace(
        ((0., 0., 0.), (2., 0., 0.)),
        pos=((0., 1., 0.), (2., 2., 0.)),
        )
    np.testing.assert_array_equal(structure.elem, ['H', 'He', 'Li'])
    np.testing.assert_array_equal(
        structure.pos,
        [[0., 1., 0.], [1., 0., 0.], [2., 2., 0.]],
        )
    structure.replace(
        np.array([[1., 0., 0.]]),
        elem=('Be',),
        pos=((1., 1., 0.),),
        radii=(0.1,),
        )
    structure.replace(Elements.Beryllium,elem=('C',),pos=((1., 2., 0.),))
    np.testing.assert_array_equal(structure.elem, ['H', 'C', 'Li'])
    np.testing.assert_array_equal(structure.pos[1], [1., 2., 0.])


def test_replace_with_structure_and_index_array():
    target = Structure(
        elem = ['H', 'He', 'Li'],
        pos  = np.array([[0., 0., 0.], [1., 0., 0.], [2., 0., 0.]]),
        )
    source = Structure(elem=['C'],pos=np.array([[3., 0., 0.]]))

    target.replace(np.array([0, 2]),elem=source)

    np.testing.assert_array_equal(target.elem, ['He', 'C'])
    np.testing.assert_array_equal(target.pos, [[1., 0., 0.], [3., 0., 0.]])


def test_locate_periodic():
    conv_prim_locate_ref = {0, 1}
    conv_conv_locate_ref = {0, 1, 2, 3, 4, 5, 6, 7}

    diamond_conv = Crystal(lattice="diamond", cell="conv")

    diamond_2x2x2 = diamond_conv.tile(2,2,2)

    diamond_prim = Crystal(lattice="diamond", cell="prim")

    located_atoms = diamond_conv.locate(diamond_prim)
    assert(set(located_atoms) == conv_prim_locate_ref)

    located_atoms = diamond_2x2x2.locate(diamond_prim)
    assert(set(located_atoms) == conv_prim_locate_ref)

    located_atoms = diamond_2x2x2.locate(diamond_conv)
    assert(set(located_atoms) == conv_conv_locate_ref)
    located_atoms = diamond_2x2x2.locate(diamond_conv)
    assert(set(located_atoms) == conv_conv_locate_ref)


def test_reorder_atom_data():
    structure = Structure(
        axes   = np.diag([2.0,3.0,4.0]),
        elem   = ['H','He','Li'],
        pos    = [[0,0,0],[1,0,0],[2,0,0]],
        mag    = [10,20,30],
        vel    = [[1,0,0],[2,0,0],[3,0,0]],
        frozen = [[True,False,False],
                  [False,True,False],
                  [False,False,True]],
        units  = 'A',
        )
    structure.kpoints = np.array(
        [[0.0,0.0,0.0],[0.1,0.0,0.0],[0.2,0.0,0.0]]
        )
    structure.kweights = np.array([1.0,2.0,3.0])
    structure.atom_ids = np.array([100,200,300])
    axes = structure.axes.copy()
    kpoints = structure.kpoints.copy()
    kweights = structure.kweights.copy()

    structure.reorder([2,0,1])

    assert(np.array_equal(structure.elem,['Li','H','He']))
    assert(np.array_equal(structure.pos[:,0],[2,0,1]))
    assert(np.array_equal(structure.mag,[30,10,20]))
    assert(np.array_equal(structure.vel[:,0],[3,1,2]))
    assert(np.array_equal(
        structure.frozen,
        [[False,False,True],
         [True,False,False],
         [False,True,False]],
        ))
    assert(np.array_equal(structure.atom_ids,[300,100,200]))
    assert(np.array_equal(structure.axes,axes))
    assert(np.array_equal(structure.kpoints,kpoints))
    assert(np.array_equal(structure.kweights,kweights))
#end def test_reorder_atom_data
