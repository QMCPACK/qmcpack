##################################################################
##  (c) Copyright 2015-  by Jaron T. Krogel                     ##
##################################################################


#====================================================================#
#  numerics.py                                                       #
#    A collection of useful numerical functions, currently           #
#    including specialized curve fitting, statistical analysis,      #
#    and spatial analysis.                                           #
#                                                                    #
#  Content summary:                                                  #
#    morse_spect_fit                                                 #
#      Return a Morse potential fit from experimental data           #
#      (eqm. radius, vib. frequency, w_eX_e).                        #
#                                                                    #
#    morse_fit                                                       #
#      Perform a Morse potential fit of simulation data.             #
#      If the data are stochastic, return fits with error bars.      #
#                                                                    #
#    For the morse-related functions listed, see documentation below #
#      morse_freq                                                    #
#      morse_w                                                       #
#      morse_wX                                                      #
#      morse_E0                                                      #
#      morse_En                                                      #
#      morse_zero_point                                              #
#      morse_harmfreq                                                #
#      morse_harmonic_potential                                      #
#                                                                    #
#    jackknife                                                       #
#      Perform jack-knife statistical analysis accepting an          #
#      arbitrary function of N-dimensional simulation data.          #
#      Can be used to obtain error bars of fit parameters,           #
#      eigenvalues, and other statistical results that depend on     #
#      the input data in a non-linear fashion.                       #
#                                                                    #
#    ndgrid                                                          #
#      Function to construct an arbitrary N-dimensional grid.        #
#      Similar to ndgrid from MATLAB.                                #
#                                                                    #
#    simstats                                                        #
#      Compute statistics of N-dimensional Monte Carlo simulation    #
#      data, including mean, variance, error, and autocorrelation.   #
#                                                                    #
#    simplestats                                                     #
#      Compute error assuming uncorrelated data.                     #
#                                                                    #
#    equilibration_length                                            #
#      Estimate equilibration point of Monte Carlo time series data  #
#      using a heuristic algorithm.                                  #
#                                                                    #
#    ttest                                                           #
#      Implementation of Student's T-test                            #
#                                                                    #
#    surface_normals                                                 #
#      Compute vectors normal to a parametric surface.               #
#                                                                    #
#    simple_surface                                                  #
#      Create a parametric surface in Cartesian, cylindrical, or     #
#      spherical coordinates.                                        #
#                                                                    #
#    func_fit                                                        #
#      Perform a fit to an arbitrary function using an arbitrary     #
#      cost metric (e.g. least squares).                             #
#                                                                    #
#    distance_table                                                  #
#      Calculate all N^2 pair distances for a set of N points.       #
#                                                                    #
#    nearest_neighbors                                               #
#      Find k nearest neighbors of N points using a fast algorithm.  #
#                                                                    #
#    voronoi_neighbors                                               #
#      Find nearest neighbors in the Voronoi sense, that is for      #
#      each point, find the points whose Voronoi polyhedra contact   #
#      the Voronoi polyhedron of that point.                         #
#                                                                    #
#    convex_hull                                                     #
#      Find the convex hull of a set of points in N dimensions.      #
#                                                                    #
#====================================================================#


from __future__ import annotations

import importlib
from collections.abc import Callable
import inspect
import sys

import numpy as np
from numpy import cos, exp, pi, sin, sqrt
from numpy.linalg import norm

from .developer import obj
from .periodic_table import Elements
from .unit_converter import convert

type CostFunc    = Callable[
    [
        np.ndarray,
        np.ndarray,
        np.ndarray,
        Callable[[np.ndarray, np.ndarray], float | np.ndarray],
        ],
    float,
    ]
type JackFunc    = Callable[
    ...,
    np.ndarray | list[float | np.ndarray] | tuple[float | np.ndarray, ...],
    ]
type AuxSpec     = (
    Callable[..., float | np.ndarray]
    | tuple[Callable[..., float | np.ndarray]]
    | tuple[Callable[..., float | np.ndarray], list[object] | None]
    | tuple[
        Callable[..., float | np.ndarray],
        list[object] | None,
        dict[str, object] | None,
        ]
    | tuple[
        Callable[..., float | np.ndarray],
        list[object] | None,
        dict[str, object] | None,
        int | str | None,
        ]
    )


# cost functions
def least_squares(
    p         : np.ndarray,
    x         : np.ndarray,
    y         : np.ndarray,
    f         : Callable[[np.ndarray, np.ndarray], float | np.ndarray],
    ) -> float:  return ((f(p,x)-y)**2).sum()
def absmin(
    p         : np.ndarray,
    x         : np.ndarray,
    y         : np.ndarray,
    f         : Callable[[np.ndarray, np.ndarray], float | np.ndarray],
    ) -> float:   return np.abs(f(p,x)-y).sum()
def madmin(
    p         : np.ndarray,
    x         : np.ndarray,
    y         : np.ndarray,
    f         : Callable[[np.ndarray, np.ndarray], float | np.ndarray],
    ) -> float:   return np.abs(f(p,x)-y).max()

cost_functions = obj(
    least_squares = least_squares,
    absmin        = absmin,
    madmin        = madmin,
    )

# curve fit based on fmin from scipy
def curve_fit(
    x         : np.ndarray,
    y         : np.ndarray,
    f         : Callable[[np.ndarray, np.ndarray], float | np.ndarray],
    p0        : np.ndarray,
    cost      : str | CostFunc = 'least_squares',
    optimizer : str            = 'fmin',
    ) -> np.ndarray:
    if isinstance(cost,str):
        if cost not in cost_functions:
            msg = (
                f'"{cost}" is an invalid cost function\n'
                f'valid options are: {sorted(cost_functions.keys())}'
                )
            raise ValueError(msg)
        #end if
        cost = cost_functions[cost]
    #end if
    if optimizer=='fmin':
        from scipy.optimize import fmin
        p = fmin(cost,p0,args=(x,y,f),maxiter=10000,maxfun=10000,disp=0)
    else:
        msg = 'optimizers other than fmin are not supported yet'
        raise NotImplementedError(msg)
    #end if
    return p
#end def curve_fit


# morse potential
def morse(
    p : tuple[float, float, float, float],
    r : float | np.ndarray,
    ) -> float | np.ndarray:
    # V(r) = De ((1-e^-a(r-re))^2 - 1) + E_infinity
    return p[2]*((1-exp(-(r-p[0])/p[1]))**2-1)+p[3]
def morse_re(
    p : tuple[float, float, float, float],
    ) -> float:
    return p[0] # equilibrium separation
def morse_a(
    p : tuple[float, float, float, float],
    ) -> float:
    return 1./p[1] # 'a' parameter, related to well width
def morse_De(
    p : tuple[float, float, float, float],
    ) -> float:
    return p[2] # 'De' parameter, related to well depth
def morse_Einf(
    p : tuple[float, float, float, float],
    ) -> float:
    return p[3] # potential energy at infinite separation
def morse_width(
    p : tuple[float, float, float, float],
    ) -> float:
    return p[1] # well width
def morse_depth(
    p : tuple[float, float, float, float],
    ) -> float:
    return morse_De(p) # well depth
def morse_Ee(
    p : tuple[float, float, float, float],
    ) -> float:
    return morse_Einf(p)-morse_De(p) # potential energy at equilibrium
def morse_k(
    p : tuple[float, float, float, float],
    ) -> float:
    # force constant k = d2V/dr2(r=re), Vh=1/2 k r^2
    return 2*morse_De(p)*morse_a(p)**2
def morse_params(
    re    : float,
    a     : float,
    De    : float,
    E_inf : float,
    ) -> tuple[float, float, float, float]:
    return re, 1./a, De, E_inf # return p given standard inputs

# morse_reduced_mass gives the reduced mass in Hartree units
#   m1 and m2 are masses or atomic symbols
def morse_reduced_mass(
    m1 : float | str,
    m2 : float | str | None = None,
    ) -> float:
    amu_me = convert(1., "amu", "me")
    if isinstance(m1,str):
        m1 = Elements(m1).atomic_weight * amu_me
    #end if
    if m2 is None:
        m2 = m1
    elif isinstance(m2,str):
        m2 = Elements(m2).atomic_weight * amu_me
    #end if
    m = 1./(1./m1+1./m2) # reduced mass
    return m
#end def morse_reduced_mass

# morse_freq returns anharmonic frequency in 1/cm if curve is in Hartree units
def morse_freq(
    p  : tuple[float, float, float, float],
    m1 : str,
    m2 : str | None = None,
    ) -> float:
    alpha = 7.2973525698e-3           # fine structure constant
    c     = 1./alpha                  # speed of light, hartree units
    m     = morse_reduced_mass(m1,m2) # reduced mass
    lam   = 2*pi*c*sqrt(m/morse_k(p)) # wavelength
    freq  = 1./(convert(lam,'B','m')*100)
    return freq
#end def morse_freq

# w = \omega_e or frequency in 1/cm
def morse_w(
    p  : tuple[float, float, float, float],
    m1 : str,
    m2 : str | None = None,
    ) -> float:
    return morse_freq(p,m1,m2)
#end def morse_w

# wX = \omega_e\Chi_e spectroscopic constant in 1/cm
def morse_wX(
    p  : tuple[float, float, float, float],
    m1 : float | str,
    m2 : float | str | None = None,
    ) -> float:
    ocm   = 1./(convert(1.0,'B','m')*100) # 1/Bohr to 1/cm
    alpha = 7.2973525698e-3               # fine structure constant
    m     = morse_reduced_mass(m1,m2)     # reduced mass
    wX = (alpha*morse_a(p)**2)/(4*pi*m)
    return wX
#end def morse_wX

# ground state energy (Hartree units in and out, neglects E_infinity)
#   true ground state (or binding) energy is E0-E_infinity
def morse_E0(
    p  : tuple[float, float, float, float],
    m1 : str,
    m2 : str | None = None,
    ) -> float:
    m  = morse_reduced_mass(m1,m2)
    E0 = .5*sqrt(morse_k(p)/m) - morse_a(p)**2/(8*m) + morse_Ee(p)
    return E0
#end def morse_E0

# energy of nth vibrational level (Hartree units in and out, neglects E_infinity)
def morse_En(
    p  : tuple[float, float, float, float],
    n  : int,
    m1 : str,
    m2 : str | None = None,
    ) -> float:
    m  = morse_reduced_mass(m1,m2)
    En = sqrt(morse_k(p)/m)*(n+.5) - morse_a(p)**2/(2*m)*(n+.5)**2 + morse_Ee(p)
    return En
#end def morse_En

# morse_zero_point gives the zero point energy (always positive)
def morse_zero_point(
    p  : tuple[float, float, float, float],
    m1 : str,
    m2 : str | None = None,
    ) -> float:
    return morse_E0(p,m1,m2)-morse_Ee(p)
#end def morse_zero_point

# morse_harmfreq returns the harmonic frequency (Hartree units in and out)
def morse_harmfreq(
    p  : tuple[float, float, float, float],
    m1 : str,
    m2 : str | None = None,
    ) -> float:
    m     = morse_reduced_mass(m1,m2)
    hfreq = sqrt(morse_k(p)/m)
    return hfreq
#end def morse_harmfreq

# morse_harmonic evaluates the harmonic oscillator fit to the morse potential
def morse_harmonic_potential(
    p : tuple[float, float, float, float],
    r : float | np.ndarray,
    ) -> float | np.ndarray:
    return .5*morse_k(p)*(r-morse_re(p))**2 - morse_De(p)
#end def morse_harmonic_potential

# morse_spect_fit returns the morse fit starting from spectroscopic parameters
#   spect. params. are equilibrium bond length, vibration frequency, and wX parameter
#   input units are Angstrom for re and 1/cm for w and wX
#   m1 and m2 are masses in Hartree units, only one need be provided
#   outputted fit is in Hartree units
def morse_spect_fit(
    re   : float,
    w    : float,
    wX   : float,
    m1   : float | str,
    m2   : float | str | None = None,
    Einf : float              = 0.0,
    ) -> tuple[float, float, float, float]:
    alpha = 7.2973525698e-3            # fine structure constant
    m     = morse_reduced_mass(m1,m2)  # reduced mass
    ocm_to_oB = 1./convert(.01,'m','B')# conversion from 1/cm to 1/Bohr
    w    *= ocm_to_oB                  # convert from 1/cm to 1/Bohr
    wX   *= ocm_to_oB                  # convert from 1/cm to 1/Bohr
    re    = convert(re,'A','B')        # convert from Angstrom to Bohr
    a     = sqrt(4*pi*m*wX/alpha)      # get the 'a' parameter
    De    = (pi*w**2)/(2*alpha*wX)     # get the 'De' parameter
    p     = morse_params(re,a,De,Einf) # get the internal fit parameters
    return p
#end def morse_spect_fit


def morse_rDw_fit(
    re    : float,
    De    : float,
    w     : float,
    m1    : str,
    m2    : str | None = None,
    Einf  : float      = 0.0,
    Dunit : str        = 'eV',
    ) -> tuple[float, float, float, float]:
    alpha = 7.2973525698e-3            # fine structure constant
    m     = morse_reduced_mass(m1,m2)  # reduced mass
    ocm_to_oB = 1./convert(.01,'m','B')# conversion from 1/cm to 1/Bohr
    w    *= ocm_to_oB                  # convert from 1/cm to 1/Bohr
    re    = convert(re,'A','B')        # convert from Angstrom to Bohr
    De    = convert(De,Dunit,'Ha')     # convert from input energy unit
    wX    = (pi*w**2)/(2*alpha*De)     # get wX
    a     = sqrt(4*pi*m*wX/alpha)      # get the 'a' parameter
    p     = morse_params(re,a,De,Einf) # get the internal fit parameters
    return p
#end def morse_rDw_fit


# morse_fit computes a morse potential fit to r,E data
#  fitting through means, E is one dimensional
#    pf    = morse_fit(r,E)                           returns fitted parameters
#  jackknife statistical fits, E is two dimensional with blocks as first dimension
#    pf,pmean,perror = morse_fit(r,E,jackknife=True)  returns jackknife estimates of parameters
def morse_fit(
    r         : np.ndarray,
    E         : np.ndarray | list[float] | list[list[float]],
    p0        : tuple[float, float, float, float] | None = None,
    *,
    jackknife : bool                                     = False,
    cost      : CostFunc                                 = least_squares,
    auxfuncs  : obj | None                               = None,
    auxres    : obj | None                               = None,
    capture   : obj | None                               = None,
    ) -> np.ndarray | tuple[np.ndarray, np.ndarray, np.ndarray]:
    if isinstance(E,(list,tuple)):
        E = np.array(E,dtype=float)
    #end if

    Edata = None
    if len(E)!=E.size and len(E.shape)==2:
        Edata = E
        E     = Edata.mean(axis=0)
    #end if

    pp = None
    if p0 is None:
        # make a simple quadratic fit to get initial guess for morse fit
        pp = np.polyfit(r,E,2)
        r0   = -pp[1]/(2*pp[0])
        E0   = pp[2]+.5*pp[1]*r0
        d2E  = 2*pp[0]
        Einf = E[-1] #0.0
        #  r_eqm, pot_width, E_bind, E_infinity
        p0 = r0,sqrt(2*(Einf-E0)/d2E),Einf-E0,Einf
    #end if

    calc_aux = auxfuncs is not None and auxres is not None
    capture_results = capture is not None
    jcapture    = None
    jauxcapture = None
    if capture_results:
        jcapture    = obj()
        jauxcapture = obj()
        capture.r         = r
        capture.E         = E
        capture.p0        = p0
        capture.jackknife = jackknife
        capture.cost = cost
        capture.auxfuncs  = auxfuncs
        capture.auxres    = auxres
        capture.Edata     = Edata
        capture.pp        = pp
    elif calc_aux:
        jcapture = obj()
    #end if

    # get an optimized morse fit of the means
    pf = curve_fit(r,E,morse,p0,cost)

    # obtain jackknife (mean+error) estimates of fitted parameters and/or fitted curves
    pmean  = None
    perror = None
    if jackknife:
        if Edata is None:
            msg = 'cannot perform jackknife fit because blocked data was not provided (only the means are present)'
            raise ValueError(msg)
        #end if
        pmean,perror = numerics_jackknife(data     = Edata,
                                          function = curve_fit,
                                          args     = [r,None,morse,pf,cost],
                                          position = 1,
                                          capture  = jcapture)
        # compute auxiliary jackknife quantities, if desired (e.g. morse_freq, etc)
        if calc_aux:
            psamples = jcapture.jsamples
            for auxname,auxfunc in auxfuncs.items():
                auxcap = None
                if capture_results:
                    auxcap = obj()
                    jauxcapture[auxname] = auxcap
                #end if
                auxres[auxname] = jackknife_aux(psamples,auxfunc,capture=auxcap)
            #end for
        #end if
    #end if

    if capture_results:
        capture.pmean  = pmean
        capture.perror = perror
        capture.jcapture     = jcapture
        capture.jauxcapture  = jauxcapture
    #end if

    # return desired results
    if not jackknife:
        return pf
    else:
        return pf,pmean,perror
    #end if
#end def morse_fit


# morse_fit_fine: fit data to a morse potential and interpolate on a fine grid
#   compute direct jackknife variations in the fitted curves
#   by using morse as an auxiliary jackknife function
def morse_fit_fine(
    r         : np.ndarray,
    E         : np.ndarray,
    p0        : tuple[float, float, float, float] | None = None,
    rfine     : np.ndarray | None                        = None,
    *,
    both      : bool                                     = False,
    jackknife : bool                                     = False,
    cost      : CostFunc                                 = least_squares,
    capture   : obj | None                               = None,
    ) -> (
        np.ndarray
        | tuple[np.ndarray, np.ndarray]
        | tuple[np.ndarray, np.ndarray, np.ndarray]
        | tuple[
            np.ndarray, np.ndarray, np.ndarray,
            np.ndarray, np.ndarray, np.ndarray,
            ]
        ):
    if rfine is None:
        rfine = np.linspace(r.min(),r.max(),400)
    #end if
    auxfuncs = obj(
        Efine = (morse,[None,rfine])
        )
    auxres = obj()

    res = morse_fit(
        r         = r,
        E         = E,
        p0        = p0,
        jackknife = jackknife,
        cost      = cost,
        auxfuncs  = auxfuncs,
        auxres    = auxres,
        capture   = capture,
        )

    if not jackknife:
        pf = res
    else:
        pf,pmean,perror = res
    #end if

    Efine = morse(pf,rfine)

    if not jackknife:
        if not both:
            return Efine
        else:
            return pf,Efine
        #end if
    else:
        Emean,Eerror = auxres.Efine
        if not both:
            return Efine,Emean,Eerror
        else:
            return pf,pmean,perror,Efine,Emean,Eerror
        #end if
    #end if
#end def morse_fit_fine


# equation of state
def murnaghan(
    p : tuple[float, float, float, float],
    V : float | np.ndarray,
    ) -> float | np.ndarray:
    return p[0] + p[2] / p[3] * V * ((p[1] / V) ** p[3] / (p[3] - 1) + 1) - p[1] * p[2] / (p[3] - 1)
def birch(
    p : tuple[float, float, float, float],
    V : float | np.ndarray,
    ) ->float | np.ndarray:
    return p[0] + 9 * p[1] * p[2] / 16 * ((p[1] / V) ** (2.0 / 3) - 1) ** 2 * (
        2 + (p[3] - 4) * ((p[1] / V) ** (2.0 / 3) - 1)
        )

def vinet(
    p : tuple[float, float, float, float],
    V : float | np.ndarray,
    ) -> float | np.ndarray:
    return p[0] + 2 * p[1] * p[2] / (p[3] - 1) ** 2 * (
        2
        - (2 + 3 * (p[3] - 1) * ((V / p[1]) ** (1.0 / 3) - 1))
        * exp(-1.5 * (p[3] - 1) * ((V / p[1]) ** (1.0 / 3) - 1))
        )
def murnaghan_pressure(
    p : tuple[float, float, float, float],
    V : float | np.ndarray,
    ) -> float | np.ndarray:
    return p[1] / p[2] * ((p[0] / V) ** p[2] - 1)
def birch_pressure(
    p : tuple[float, float, float, float],
    V : float | np.ndarray,
    ) -> float | np.ndarray:
    return (
        1.5
        * p[1]
        * (p[0] / V) ** (5.0 / 3)
        * ((p[0] / V) ** (2.0 / 3) - 1)
        * (1.0 + 0.75 * (p[2] - 1) * ((p[0] / V) ** (2.0 / 3) - 1))
        )
def vinet_pressure(
    p : tuple[float, float, float, float],
    V : float | np.ndarray,
    ) -> float | np.ndarray:
    return (
        3.0
        * p[1]
        * (1.0 - (V / p[0]) ** (1.0 / 3))
        * (p[0] / V) ** (2.0 / 3)
        * exp(1.5 * (p[2] - 1) * (1.0 - (V / p[0]) ** (1.0 / 3)))
        )


eos_funcs = obj(
    murnaghan = murnaghan,
    birch     = birch,
    vinet     = vinet,
    )

def eos_Einf(p: tuple[float, float, float, float]) -> float:
    return p[0] # energy at infinite separation
def eos_V(p: tuple[float, float, float, float]) -> float:
    return p[1] # equilibrium volume
def eos_B(p: tuple[float, float, float, float]) -> float:
    return p[2] # bulk modulus
def eos_Bp(p: tuple[float, float, float, float]) -> float:
    return p[3] # B prime

eos_param_tmp = obj(
    Einf = eos_Einf,
    V    = eos_V,
    B    = eos_B,
    Bp   = eos_Bp,
    )
eos_param_funcs = obj(
    murnaghan = eos_param_tmp,
    birch     = eos_param_tmp,
    vinet     = eos_param_tmp,
    )

def eos_eval(
    p    : tuple[float, float, float, float],
    V    : float | np.ndarray,
    type : str = 'vinet',
    ) -> float | np.ndarray:
    if type not in eos_funcs:
        msg = (
            '"{0}" is not a valid EOS type\n'
            'valid options are: {1}'.format(sorted(eos_funcs.keys()))
            )
        raise ValueError(msg)
    #end if
    return eos_funcs[type](p,V)
#end def eos_eval


def eos_param(
    p     : tuple[float, float, float, float],
    param : str,
    type  : str = 'vinet',
    ) -> float:
    if type not in eos_param_funcs:
        msg = (
            '"{0}" is not a valid EOS type\n'
            'valid options are: {1}'.format(sorted(eos_param_funcs.keys()))
            )
        raise ValueError(msg)
    #end if
    eos_pfuncs = eos_param_funcs[type]
    if param not in eos_pfuncs:
        msg = (
            f'"{param}" is not an available parameter for a {type} fit\n'
            f'available parameters are: {sorted(eos_pfuncs.keys())}'
            )
        raise ValueError(msg)
    #end if
    return eos_pfuncs[param](p)
#end def eos_param

def eos_fit(
    V         : np.ndarray | list[float],
    E         : np.ndarray | list[float] | list[list[float]],
    type      : str            = 'vinet',
    p0        : tuple[float, float, float, float] | None  = None,
    cost      : str | CostFunc = 'least_squares',
    *,
    jackknife : bool           = False,
    auxfuncs  : obj | None     = None,
    auxres    : obj | None     = None,
    capture   : obj | None     = None,
    ) -> np.ndarray | tuple[np.ndarray, np.ndarray, np.ndarray]:
    if isinstance(V,(list,tuple)):
        V = np.array(V,dtype=float)
    #end if
    if isinstance(E,(list,tuple)):
        E = np.array(E,dtype=float)
    #end if
    Edata = None
    if len(E)!=E.size and len(E.shape)==2:
        Edata = E
        E     = Edata.mean(axis=0)
    #end if
    if type not in eos_funcs:
        msg = (
            '"{0}" is not a valid EOS type\n'
            'valid options are: {1}'.format(sorted(eos_funcs.keys()))
            )
        raise ValueError(msg)
    #end if
    eos_func = eos_funcs[type]

    if p0 is None:
        pp = np.polyfit(V,E,2)
        V0   = -pp[1]/(2*pp[0])
        B0   = -pp[1]
        Bp0  = 0.0
        Einf = E[-1]
        p0 = Einf,V0,B0,Bp0
    #end if

    calc_aux = auxfuncs is not None and auxres is not None
    capture_results = capture is not None
    jcapture    = None
    jauxcapture = None
    if capture_results:
        jcapture    = obj()
        jauxcapture = obj()
        capture.V         = V
        capture.E         = E
        capture.p0        = p0
        capture.jackknife = jackknife
        capture.cost = cost
        capture.auxfuncs  = auxfuncs
        capture.auxres    = auxres
        capture.Edata     = Edata
        capture.pp        = pp
    elif calc_aux:
        jcapture = obj()
    #end if

    # get an optimized fit of the means
    pf = curve_fit(V,E,eos_func,p0,cost)
    pmean = None
    perror = None
    if jackknife:
        if Edata is None:
            msg = 'cannot perform jackknife fit because blocked data was not provided (only the means are present)'
            raise ValueError(msg)
        #end if
        pmean,perror = numerics_jackknife(data     = Edata,
                                          function = curve_fit,
                                          args     = [V,None,vinet,pf,cost],
                                          position = 1,
                                          capture  = jcapture)
        # compute auxiliary jackknife quantities, if desired
        if calc_aux:
            psamples = jcapture.jsamples
            # determine equilibrium volume first
            assert('minimum_x' in auxfuncs.keys())

            auxname = 'minimum_x'
            auxcap = None
            if capture_results:
                auxcap = obj()
                jauxcapture[auxname] = auxcap
            #end if
            auxfunc = auxfuncs[auxname]
            auxres[auxname] = jackknife_aux(psamples,auxfunc,capture=auxcap)
            eq_vol = auxres[auxname][0]
            auxfuncs.pop(auxname)
            for auxname,auxfunc in auxfuncs.items():
                num_variables = len(inspect.getargspec(auxfunc).args)
                if num_variables > 1:
                    # Assume that the second variable is volume for the pressure fits
                    def auxfunc_p(p: np.ndarray) -> float | np.ndarray:
                        return auxfunc(p, eq_vol)
                else:
                    auxfunc_p = auxfunc
                #end if
                auxcap = None
                if capture_results:
                    auxcap = obj()
                    jauxcapture[auxname] = auxcap
                #end if
                auxres[auxname] = jackknife_aux(psamples,auxfunc_p,capture=auxcap)
            #end for
        #end if
    #end if
    if capture_results:
        capture.pmean  = pmean
        capture.perror = perror
        capture.jcapture     = jcapture
        capture.jauxcapture  = jauxcapture
    #end if

    # return desired results
    if not jackknife:
        return pf
    else:
        return pf,pmean,perror
    #end if
#end def eos_fit




#==============#
#  Statistics  #
#==============#

# jackknife
#   data: a multi-dimensional array with blocks as the first dimension
#         nblocks = data.shape[0]
#   function: a function that takes an array for one block (e.g. data[0])
#             and returns an array or a tuple/list of scalars and arrays
#             ret = function(*args,**kwargs)
#   args: a list-like object of positional input arguments
#   kwargs: a dict-like object of keyword input arguments
#   position: location to place input_array in input arguments
#             if integer, will be placed in args:   args[position] = input_array
#             if string , will be placed in kwargs: kwargs[position] = input_array
#   capture: an object that will contain most jackknife info upon exit
def jackknife(
    data     : np.ndarray,
    function : JackFunc,
    args     : list[object] | None      = None,
    kwargs   : dict[str, object] | None = None,
    position : int | str | None         = None,
    capture  : obj | None               = None,
    ) -> (
        tuple[float, float]
        | tuple[np.ndarray, np.ndarray]
        | tuple[list[int | float], list[int | float]]
        ):
    capture_results = capture is not None
    if capture_results:
        capture.data         = data
        capture.function     = function
        capture.args         = args
        capture.kwargs       = kwargs
        capture.position     = position
        capture.jdata        = []
        capture.jsamples     = []
    #end if
    # check the requested argument position
    argpos,kwargpos,args,kwargs,position = check_jackknife_inputs(args,kwargs,position)

    # obtain sums of the jackknife samples
    nblocks = data.shape[0]
    nb = float(nblocks)
    jnorm   = 1./(nb-1.)
    data_sum = data.sum(axis=0)
    array_return = False
    for b in range(nblocks):
        jdata = jnorm*(data_sum-data[b])
        if argpos:
            args[position] = jdata
        elif kwargpos:
            kwargs[position] = jdata
        #end if
        jsample = function(*args,**kwargs)
        if b==0:
            # determine the return type from the first sample
            # and initialize the jackknife sums
            array_return = isinstance(jsample,np.ndarray)
            if array_return:
                jsum  = jsample.copy()
                jsum2 = jsum**2
            else:
                jsum  = []
                jsum2 = []
                for jval in jsample:
                    jsum.append(jval)
                    jsum2.append(jval**2)
                #end for
            #end if
        else:
            # accumulate the jackknife sums
            if array_return:
                jsum  += jsample
                jsum2 += jsample**2
            else:
                for c in range(len(jsample)):
                    jsum[c]  += jsample[c]
                    jsum2[c] += jsample[c]**2
                #end for
            #end if
        #end if
        if capture_results:
            capture.jdata.append(jdata)
            capture.jsamples.append(jsample)
        #end if
    #end for
    # get the jackknife mean and error
    if array_return:
        jmean = jsum/nb
        jerror = sqrt( (nb-1.)/nb*(jsum2-jsum**2/nb) )
    else:
        jmean  = []
        jerror = []
        for c in range(len(jsum)):
            jval  = jsum[c]
            jval2 = jsum2[c]
            jm = jval/nb
            je = sqrt( (nb-1.)/nb*(jval2-jval**2/nb) )
            jmean.append(jm)
            jerror.append(je)
        #end for
    #end if
    if capture_results:
        capture.data_sum     = data_sum
        capture.nblocks      = nblocks
        capture.array_return = array_return
        capture.jsum         = jsum
        capture.jsum2        = jsum2
        capture.jmean        = jmean
        capture.jerror       = jerror
    #end if
    return jmean,jerror
#end def jackknife
numerics_jackknife = jackknife


# test needed
# get jackknife estimate of auxiliary quantities
#   jsamples is a subset of jsamples data computed by jackknife above
#   auxfunc is an additional function to get a jackknife sample of a derived quantity
def jackknife_aux(
    jsamples : list[np.ndarray],
    auxfunc  : AuxSpec,
    args     : list[object] | None      = None,
    kwargs   : dict[str, object] | None = None,
    position : int | str | None         = None,
    capture  : obj | None               = None,
    ) -> tuple[float, float] | tuple[np.ndarray, np.ndarray]:
    # unpack the argument list if compressed
    if not inspect.isfunction(auxfunc):
        if len(auxfunc)==1:
            auxfunc = auxfunc[0]
        elif len(auxfunc)==2:
            auxfunc,args = auxfunc
        elif len(auxfunc)==3:
            auxfunc,args,kwargs = auxfunc
        elif len(auxfunc)==4:
            auxfunc,args,kwargs,position = auxfunc
        else:
            msg = f'between 1 and 4 fields (auxfunc,args,kwargs,position) can be packed into original auxfunc input, received {len(auxfunc)}'
            raise ValueError(msg)
        #end if
    #end if

    # check the requested argument position
    argpos,kwargpos,args,kwargs,position = check_jackknife_inputs(args,kwargs,position)

    capture_results = capture is not None
    if capture_results:
        capture.auxfunc  = auxfunc
        capture.args     = args
        capture.kwargs   = kwargs
        capture.position = position
        capture.jdata    = []
        capture.jsamples = []
    #end if

    nblocks = len(jsamples)
    nb      = float(nblocks)
    for b in range(nblocks):
        jdata = jsamples[b]
        if argpos:
            args[position] = jdata
        elif kwargpos:
            kwargs[position] = jdata
        #end if
        jsample = auxfunc(*args,**kwargs)
        if b==0:
            jsum  = jsample.copy()
            jsum2 = jsum**2
        else:
            jsum  += jsample
            jsum2 += jsample**2
        #end if
        if capture_results:
            capture.jdata.append(jdata)
            capture.jsamples.append(jsample)
        #end if
    #end for
    jmean = jsum/nb
    jerror = sqrt( (nb-1.)/nb*(jsum2-jsum**2/nb) )

    if capture_results:
        capture.nblocks = nblocks
        capture.jsum    = jsum
        capture.jsum2   = jsum2
        capture.jmean   = jmean
        capture.jerror  = jerror
    #end if

    return jmean,jerror
#end def jackknife_aux

def check_jackknife_inputs(
    args     : list[object] | None,
    kwargs   : dict[str, object] | None,
    position : int | str | None,
    ) -> tuple[bool, bool, list[object], dict[str, object], int | str]:
    argpos   = False
    kwargpos = False
    if position is not None:
        if isinstance(position,int):
            argpos = True
        elif isinstance(position,str):
            kwargpos = True
        else:
            msg = f'position must be an integer or keyword, received: {position}'
            raise TypeError(msg)
        #end if
    elif args is None and kwargs is None:
        args     = [None]
        argpos   = True
        position = 0
    elif kwargs is None and position is None:
        argpos   = True
        position = 0
    else:
        msg = 'function argument position for input data must be provided'
        raise ValueError(msg)
    #end if
    if args is None:
        args = []
    #end if
    if kwargs is None:
        kwargs = dict()
    #end if
    return argpos,kwargpos,args,kwargs,position
#end def check_jackknife_inputs









########################################################################
############   ndgrid
########################################################################

# retrieved from
#   http://www.mailinglistarchive.com/html/matplotlib-users@lists.sourceforge.net/2010-05/msg00055.html

#"""
#n-dimensional gridding like Matlab's NDGRID
#
#Typical usage:
#>>> x, y, z = [0, 1], [2, 3, 4], [5, 6, 7, 8]
#>>> X, Y, Z = ndgrid(x, y, z)
#
#See ?ndgrid for details.
#"""
def ndgrid(
    *args    : list[int | float] | tuple[int | float, ...] | np.ndarray,
    **kwargs : object,
    ) -> list[np.ndarray] | np.ndarray:
    """n-dimensional gridding like Matlab's NDGRID

    Parameters
    ----------
    *args
        An arbitrary number of numerical sequences, e.g. lists, arrays, or tuples.

        The i-th dimension of the i-th output argument has copies of the i-th
        input argument.
    same_dtype : bool, default False, kwargs
        If False (default), the result is an ``ndarray``.

        If True, the result is a lists of ``ndarrays``, possibly with
        different dtype. This can save space if some ``*args`` have a
        smaller dtype than others.

    Examples
    --------
    Typical usage

    >>> x, y, z = [0, 1], [2, 3, 4], [5, 6, 7, 8]
    >>> X, Y, Z = ndgrid(x, y, z) # unpacking the returned ndarray into X, Y, Z

    Each of X, Y, Z has shape [len(v) for v in x, y, z].

    >>> X.shape == Y.shape == Z.shape == (2, 3, 4)
    True
    >>> X
    array([[[0, 0, 0, 0],
            [0, 0, 0, 0],
            [0, 0, 0, 0]],
           [[1, 1, 1, 1],
            [1, 1, 1, 1],
            [1, 1, 1, 1]]])
    >>> Y
    array([[[2, 2, 2, 2],
            [3, 3, 3, 3],
            [4, 4, 4, 4]],
           [[2, 2, 2, 2],
            [3, 3, 3, 3],
            [4, 4, 4, 4]]])
    >>> Z
    array([[[5, 6, 7, 8],
            [5, 6, 7, 8],
            [5, 6, 7, 8]],
           [[5, 6, 7, 8],
            [5, 6, 7, 8],
            [5, 6, 7, 8]]])

    With an unpacked argument list:

    >>> V = [[0, 1], [2, 3, 4]]
    >>> ndgrid(*V) # an array of two arrays with shape (2, 3)
    array([[[0, 0, 0],
            [1, 1, 1]],
           [[2, 3, 4],
            [2, 3, 4]]])

    For input vectors of different data types, same_dtype=False makes ndgrid()
    return a list of arrays with the respective dtype.

    >>> ndgrid([0, 1], [1.0, 1.1, 1.2], same_dtype=False)
    [array([[0, 0, 0], [1, 1, 1]]),
     array([[ 1. ,  1.1,  1.2], [ 1. ,  1.1,  1.2]])]

    Default is to return a single array.

    >>> ndgrid([0, 1], [1.0, 1.1, 1.2])
    array([[[ 0. ,  0. ,  0. ], [ 1. ,  1. ,  1. ]],
           [[ 1. ,  1.1,  1.2], [ 1. ,  1.1,  1.2]]])
    """
    same_dtype = kwargs.get("same_dtype", True)
    V = [np.array(v) for v in args] # ensure all input vectors are arrays
    shape = [len(v) for v in args] # common shape of the outputs
    result = []
    for i, v in enumerate(V):
        # reshape v so it can broadcast to the common shape
        # http://docs.scipy.org/doc/numpy/user/basics.broadcasting.html
        zero = np.zeros(shape, dtype=v.dtype)
        thisshape = np.ones_like(shape)
        thisshape[i] = shape[i]
        result.append(zero + v.reshape(thisshape))
    if same_dtype:
        return np.array(result) # converts to a common dtype
    else:
        return result # keeps separate dtype for each output

#if __name__ == "__main__":
#    import doctest
#    doctest.testmod(optionflags=doctest.NORMALIZE_WHITESPACE)


########################################################################
############   End ndgrid
########################################################################

def simstats(
    x   : np.ndarray,
    dim : int | None = None,
    ) -> (
        tuple[float, float, float, float]
        | tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]
        ):
    shape = x.shape
    ndim  = len(shape)
    if dim is None:
        dim=ndim-1
    #end if
    permute = dim!=ndim-1
    reshape = ndim>2
    nblocks = shape[dim]
    if permute:
        r = list(range(ndim))
        r.pop(dim)
        r.append(dim)
        permutation = tuple(r)
        r = list(range(ndim))
        r.pop(ndim-1)
        r.insert(dim,ndim-1)
        invperm     = tuple(r)
        x=x.transpose(permutation)
        shape = tuple(np.array(shape)[np.array(permutation)])
        dim = ndim-1
    #end if
    if reshape:
        nvars = np.prod(shape[0:dim])
        x=x.reshape(nvars,nblocks)
        rdim=dim
        dim=1
    else:
        nvars = shape[0]
    #end if

    mean  = x.mean(dim)
    var   = x.var(dim)

    N=nblocks

    if ndim==1:
        i=0
        tempC=0.5
        kappa=0.0
        mtmp=mean
        if np.abs(var)<1e-15:
            kappa = 1.0
        else:
            ovar=1.0/var
            while (tempC>0 and i<(N-1)):
                kappa=kappa+2.0*tempC
                i=i+1
                #tempC=corr(i,x,mean,var)
                tempC = ovar/(N-i)*np.sum((x[0:N-i]-mtmp)*(x[i:N]-mtmp))
            #end while
            if kappa == 0.0:
                kappa = 1.0
            #end if
        #end if
        Neff=(N+0.0)/(kappa+0.0)
        if (Neff == 0.0):
            Neff = 1.0
        #end if
        error=sqrt(var/Neff)
    else:
        error = np.zeros(mean.shape,dtype=mean.dtype)
        kappa = np.zeros(mean.shape,dtype=mean.dtype)
        for v in range(nvars):
            i=0
            tempC=0.5
            kap=0.0
            vtmp = var[v]
            mtmp = mean[v]
            if np.abs(vtmp)<1e-15:
                kap = 1.0
            else:
                ovar   = 1.0/vtmp
                while (tempC>0 and i<(N-1)):
                    i += 1
                    kap += 2.0*tempC
                    tempC = ovar/(N-i)*np.sum((x[v,0:N-i]-mtmp)*(x[v,i:N]-mtmp))
                #end while
                if kap == 0.0:
                    kap = 1.0
                #end if
            #end if
            Neff=(N+0.0)/(kap+0.0)
            if (Neff == 0.0):
                Neff = 1.0
            #end if
            kappa[v]=kap
            error[v]=sqrt(vtmp/Neff)
        #end for
    #end if

    if reshape:
        x     =     x.reshape(shape)
        mean  =  mean.reshape(shape[0:rdim])
        var   =   var.reshape(shape[0:rdim])
        error = error.reshape(shape[0:rdim])
        kappa = kappa.reshape(shape[0:rdim])
    #end if
    if permute:
        x=x.transpose(invperm)
    #end if

    return (mean,var,error,kappa)
#end def simstats


def simplestats(
    x    : np.ndarray,
    dim  : int | None = None,
    *,
    full : bool       = False,
    ) -> (
        tuple[float, float]
        | tuple[np.ndarray, np.ndarray]
        | tuple[float, float, float, float]
        | tuple[np.ndarray, np.ndarray, np.ndarray, float]
        ):
    if dim is None:
        dim=len(x.shape)-1
    #end if
    osqrtN = 1.0/sqrt(1.0*x.shape[dim])
    mean   = x.mean(dim)
    var    = x.var(dim)
    error  = sqrt(var)*osqrtN
    if not full:
        return (mean,error)
    else:
        return (mean,var,error,1.0)
    #end if
#end def simplestats

def equilibration_length(
    x              : np.ndarray,
    tail           : float  = .5,
    *,
    plot           : bool   = False,
    xlim           : tuple[float, float] | None = None,
    bounces        : int    = 2,
    random         : bool   = True,
    seed_from_hash : bool   = True,
    ) -> int:
    if seed_from_hash:
        np.random.seed(hash(tuple(x))%(2**32))
    #end if
    bounces = max(1,bounces)
    eqlen = 0
    nx = len(x)
    xt = x[int((1.-tail)*nx+.5):]
    nxt = len(xt)
    if nxt<10:
        return eqlen
    #end if
    #mean  = xh.mean()
    #sigma = sqrt(xh.var())
    xs = np.array(xt)
    xs.sort()
    mean  = xs[int(.5*(nxt-1)+.5)]
    sigma = (np.abs(xs[int((.5-.341)*nxt+.5)]-mean)+np.abs(xs[int((.5+.341)*nxt+.5)]-mean))/2
    crossings = bounces*[0,0]
    bounce = None
    if np.abs(x[0]-mean)>sigma:
        s = -np.sign(x[0]-mean)
        ncrossings = 0
        for i in range(nx):
            dist = s*(x[i]-mean)
            if dist>sigma and dist<5*sigma:
                crossings[ncrossings]=i
                s*=-1
                ncrossings+=1
                if ncrossings==2*bounces:
                    break
                #end if
            #end if
        #end for
        bounce = crossings[-2:]
        bounce[1] = max(bounce[1],bounce[0])
        #print len(x),crossings,crossings[1]-crossings[0]+1
        if random:
            eqlen = bounce[0]+np.random.randint(bounce[1]-bounce[0]+1)
        else:
            eqlen = (bounce[0]+bounce[1])//2
        #end if
    #end if
    if plot:
        xlims = xlim
        del plot,xlim
        from matplotlib.pyplot import figure, plot, show, xlim
        figure()
        ix = np.arange(nx)
        plot(ix,x,'b.-')
        plot([0,nx],[mean,mean],'k-')
        plot([0,nx],[mean+sigma,mean+sigma],'r-')
        plot([0,nx],[mean-sigma,mean-sigma],'r-')
        plot(ix[crossings],x[crossings],'r.')
        if bounce is not None:
            plot(ix[bounce],x[bounce],'ro')
        #end if
        plot([ix[eqlen],ix[eqlen]],[x.min(),x.max()],'g-')
        plot(ix[eqlen],x[eqlen],'go')
        if xlims is not None:
            xlim(xlims)
        #end if
        show()
    #end if
    return eqlen
#end def equilibration_length



# probability that two means are from the same distribution
def ttest(
    m1 : float,
    e1 : float,
    n1 : int,
    m2 : float,
    e2 : float,
    n2 : int,
    ) -> float:
    from scipy.special import betainc
    m1 = float(m1)
    e1 = float(e1)
    m2 = float(m2)
    e2 = float(e2)
    v1 = e1**2
    v2 = e2**2
    t  = (m1-m2)/sqrt(v1+v2)
    nu = (v1+v2)**2/(v1**2/(n1-1)+v2**2/(n2-1))
    x = nu/(nu+t**2)
    p = betainc(nu/2,.5,x)
    return p
#end def ttest



# test needed
def surface_normals(
    x : np.ndarray,
    y : np.ndarray,
    z : np.ndarray,
    ) -> np.ndarray:
    nu,nv = x.shape
    normals = np.empty((nu,nv,3))
    mi=nu-1
    mj=nv-1
    v1 = np.empty((3,))
    v2 = np.empty((3,))
    v3 = np.empty((3,))
    dr = np.empty((3,))
    dr[0] = x[0,0]-x[1,0]
    dr[1] = y[0,0]-y[1,0]
    dr[2] = z[0,0]-z[1,0]
    drtol = 1e-4
    for i in range(nu):
        for j in range(nv):
            iedge = i==0 or i==mi
            jedge = j==0 or j==mj
            if iedge:
                dr[0] = x[0,j]-x[mi,j]
                dr[1] = y[0,j]-y[mi,j]
                dr[2] = z[0,j]-z[mi,j]
                if norm(dr)<drtol:
                    im = mi-1
                    ip = 1
                elif i==0:
                    im=i
                    ip=i+1
                elif i==mi:
                    im=i-1
                    ip=i
                #end if
            else:
                im=i-1
                ip=i+1
            #end if
            if jedge:
                dr[0] = x[i,0]-x[i,mj]
                dr[1] = y[i,0]-y[i,mj]
                dr[2] = z[i,0]-z[i,mj]
                if norm(dr)<drtol:
                    jm = mj-1
                    jp = 1
                elif j==0:
                    jm=j
                    jp=j+1
                elif j==mj:
                    jm=j-1
                    jp=j
                #end if
            else:
                jm=j-1
                jp=j+1
            #end if
            v1[0] = x[ip,j]-x[im,j]
            v1[1] = y[ip,j]-y[im,j]
            v1[2] = z[ip,j]-z[im,j]
            v2[0] = x[i,jp]-x[i,jm]
            v2[1] = y[i,jp]-y[i,jm]
            v2[2] = z[i,jp]-z[i,jm]
            v3 = np.cross(v1,v2)
            onorm = 1./norm(v3)
            normals[i,j,:]=v3[:]*onorm
        #end for
    #end for
    return normals
#end def surface_normals


# test needed
simple_surface_coords = [{'x','y','z'},{'r','phi','z'},{'r','phi','theta'}]
simple_surface_min = {'x':-1.00000000001,'y':-1.00000000001,'z':-1.00000000001,'r':-0.00000000001,'phi':-0.00000000001,'theta':-0.00000000001}
def simple_surface(
    origin : np.ndarray,
    axes   : np.ndarray,
    grid   : dict[str, np.ndarray],
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    matched=False
    gk = set(grid.keys())
    for c in range(3):
        if gk==simple_surface_coords[c]:
            matched=True
            coord=c
        #end if
    #end for
    if not matched:
        print('Error in simple_surface: invalid coordinate system provided')
        print('  provided coordinates:',gk)
        print('  permitted coordinates:')
        for c in range(3):
            print('               ',simple_surface_coords[c])
        #end for
        sys.exit()
    #end if
    for k,v in grid.items():
        if min(v)<simple_surface_min[k]:
            print('Error in simple surface: '+k+' cannot be less than '+str(simple_surface_min[k]))
            print('   actual minimum: '+str(min(v)))
            sys.exit()
        #end if
        if max(v)>1.00000000001:
            print('Error in simple surface: '+k+' cannot be more than 1')
            print('   actual maximum: '+str(max(v)))
            sys.exit()
        #end if
    #end if
    u=np.empty((3,))
    r=np.empty((3,))
    if coord==0:
        xl = grid['x']
        yl = grid['y']
        zl = grid['z']
        dim = (len(xl),len(yl),len(zl))
        npoints = np.prod(dim)
        points = np.empty((npoints,3))
        n=0
        for i in range(dim[0]):
            for j in range(dim[1]):
                for k in range(dim[2]):
                    r[0] = xl[i]
                    r[1] = yl[j]
                    r[2] = zl[k]
                    points[n,:] = np.dot(axes,r) + origin
                    n+=1
                #end for
            #end for
        #end for
    elif coord==1:
        rl   = grid['r']
        phil = 2.*pi*grid['phi']
        zl   = grid['z']
        dim = (len(rl),len(phil),len(zl))
        npoints = np.prod(dim)
        points = np.empty((npoints,3))
        n=0
        for i in range(dim[0]):
            for j in range(dim[1]):
                for k in range(dim[2]):
                    u[0] = rl[i]
                    u[1] = phil[j]
                    u[2] = zl[k]
                    r[0] = u[0]*cos(u[1])
                    r[1] = u[0]*sin(u[1])
                    r[2] = u[2]
                    points[n,:] = np.dot(axes,r) + origin
                    n+=1
                #end for
            #end for
        #end for
    elif coord==2:
        rl     = grid['r']
        phil   = 2.*pi*grid['phi']
        thetal = pi*grid['theta']
        dim = (len(rl),len(phil),len(thetal))
        if dim[0]==1:
            sgn = -1. #this is to 'fix' surface normals
            #sgn = 1. #this is to 'fix' surface normals
        else:
            sgn = 1.
        #end if
        npoints = np.prod(dim)
        points = np.empty((npoints,3))
        n=0
        for i in range(dim[0]):
            for j in range(dim[1]):
                for k in range(dim[2]):
                    u[0] = rl[i]
                    u[1] = phil[j]
                    u[2] = thetal[k]
                    r[0] = sgn*u[0]*sin(u[2])*cos(u[1])
                    r[1] = sgn*u[0]*sin(u[2])*sin(u[1])
                    r[2] = sgn*u[0]*cos(u[2])
                    points[n,:] = np.dot(axes,r) + origin
                    n+=1
                #end for
            #end for
        #end for
    #end if

    if min(dim)!=1:
        print('Error in simple_surface: minimum dimension must be 1')
        print('   actual minimum dimension:',str(min(dim)))
        sys.exit()
    #end if

    dm = []
    for d in dim:
        if d>1:
            dm.append(d)
        #end if
    #end for
    dm=tuple(dm)

    x = points[:,0].reshape(dm)
    y = points[:,1].reshape(dm)
    z = points[:,2].reshape(dm)

    return x,y,z
#end def simple_surface



# test needed
#def least_squares(p, x, y, f): return ((f(p,x)-y)**2).sum()
def func_fit(
    x                : np.ndarray,
    y                : np.ndarray,
    fitting_function : Callable[[np.ndarray, np.ndarray], float | np.ndarray],
    p0               : np.ndarray,
    cost             : CostFunc = least_squares,
    ) -> np.ndarray:
    from scipy.optimize import fmin
    f = fitting_function
    p = fmin(cost,p0,args=(x,y,f),maxiter=10000,maxfun=10000)
    return p
#end def func_fit


def distance_table(
    p1       : np.ndarray,
    p2       : np.ndarray,
    ordering : int = 0,
    ) -> np.ndarray | tuple[np.ndarray, np.ndarray]:
    n1 = len(p1)
    n2 = len(p2)
    same = id(p1)==id(p2)
    if not isinstance(p1,np.ndarray):
        p1=np.array(p1,dtype=float)
    #end if
    if same:
        p2 = p1
    elif not isinstance(p2,np.ndarray):
        p2=np.array(p2,dtype=float)
    #end if
    dt = np.zeros((n1,n2),dtype=float)
    for i1 in range(n1):
        for i2 in range(n2):
            dt[i1,i2] = norm(p1[i1]-p2[i2])
        #end for
    #end for
    if ordering==0:
        return dt
    else:
        if ordering==1:
            n=n1
        elif ordering==2:
            n=n2
            dt=dt.T
        else:
            msg = (
                'ordering must be 1 or 2,\n'
                'you provided '+str(ordering)
                )
            raise ValueError(msg)
        #end if
        order = np.empty(dt.shape,dtype=int)
        for i in range(n):
            o = dt[i].argsort()
            order[i] = o
            dt[i,:]  = dt[i,o]
        #end for
        return dt,order
    #end if
#end def distance_table



def nearest_neighbors(
    n                : int,
    points           : np.ndarray,
    qpoints          : np.ndarray | None = None,
    *,
    return_distances : bool              = False,
    slow             : bool              = False,
    ) -> np.ndarray | tuple[np.ndarray, np.ndarray]:
    extra = 0
    if qpoints is None:
        qpoints=points
        if len(points)>1:
            extra=1
        elif return_distances:
            return np.array([]),np.array([])
        else:
            return np.array([])
        #end if
    #end if
    if n>len(qpoints)-extra:
        msg = (
            'requested more than the total number of neighbors\n'
            f'maximum is: {len(qpoints)-extra}\n'
            f'you requested: {n}\n'
            'exiting.'
            )
        raise ValueError(msg)
    #end if
    slow = slow or importlib.util.find_spec("scipy") is None
    if not slow:
        from scipy.spatial import KDTree
        kt = KDTree(points)
        dist,ind = kt.query(qpoints,n+extra)
    else:
        dtable,order = distance_table(points,qpoints,ordering=2)
        dist = dtable[:,0:n+extra]
        ind  = order[:,0:n+extra]
    #end if
    if extra==0 and n==1 and not slow:
        nn = np.atleast_2d(ind).T
    else:
        nn = ind[:,extra:]
    #end if
    if not return_distances:
        return nn
    else:
        return nn,dist
    #end if
#end def nearest_neighbors



def voronoi_neighbors(points: np.ndarray) -> np.ndarray:
    from scipy.spatial import Voronoi
    vor = Voronoi(points)
    neighbor_pairs = vor.ridge_points
    return neighbor_pairs
#end def voronoi_neighbors



def convex_hull(
    points    : np.ndarray,
    dimension : int | None   = None,
    tol       : float | None = None,
    ) -> list[int]:
    from scipy.spatial import Delaunay
    if dimension is None:
        npts,dimension = points.shape
    #end if
    d1 = dimension+1
    tri = Delaunay(points,qhull_options='QJ')
    all_inds = np.empty((d1,),dtype=bool)
    all_inds[:] = True
    verts = []
    have_tol = tol is not None
    for ni in range(len(tri.neighbors)):
        n = tri.neighbors[ni]
        ns = list(n)
        if -1 in ns:
            i = ns.index(-1)
            inds = all_inds.copy()
            inds[i] = False
            try:
                v = tri.simplices[ni]
            except:
                v = tri.vertices[ni]
            #end try
            if have_tol:
                iv = list(range(d1))
                iv.pop(i)
                c = points[v[iv[1]]]
                a = points[v[i]]-c
                b = points[v[iv[0]]]-c
                bn = norm(b)
                d = norm(a-np.dot(a,b)/(bn*bn)*b)
                if d<tol:
                    inds[i]=True
                #end if
            #end if
            verts.extend(v[inds])
        #end if
    #end for
    verts = list(set(verts))
    return verts
#end def convex_hull



def layers_1d(
    xpoints     : np.ndarray,
    tol         : float,
    xmin        : float | None = None,
    xmax        : float | None = None,
    *,
    merge       : bool         = True,
    periodic    : bool         = False,
    full_return : bool         = False,
    ) -> obj | tuple[obj, float, float]:

    # Update inputs to be consistent with periodic merge, if requested
    if merge and periodic:
        if xmax is None:
            msg = '"xmax" must be provided.'
            raise ValueError(msg)
        elif xmin is None:
            xmin = 0.0
        #end if
    #end if

    # Setup a virtual fine grid along x with grid cell width of tol
    if xmin is None:
        xmin = xpoints.min()
    #end if
    if xmax is None:
        xmax = xpoints.max()
    #end if
    nbins = np.uint64(np.round(np.ceil((xmax-xmin+tol)/tol)))
    dx    = (xmax-xmin+tol)/nbins

    # Find the points belonging to each grid cell/layer
    layers = obj()
    for i,x in enumerate(xpoints):
        n = np.uint64(x/dx)
        if n not in layers:
            layers[n] = obj(ilist=[i],xsum=x,nsum=1)
        else:
            l = layers[n]
            l.ilist.append(i)
            l.xsum += x
            l.nsum += 1
        #end if
    #end for

    # Find the mean of each set of points
    for l in layers.values():
        l.xmean = l.xsum/l.nsum
    #end for

    # Merge neighboring layers if the means are within the tolerance
    if merge:
        lprev = None
        for n in sorted(layers.keys()):
            l = layers[n]
            if lprev is not None and np.abs(l.xmean-lprev.xmean)<tol:
                lprev.ilist.extend(l.ilist)
                lprev.xsum += l.xsum
                lprev.nsum += l.nsum
                lprev.xmean = lprev.xsum/lprev.nsum
                del layers[n]
            else:
                lprev = l
            #end if
        #end for

        # Merge around periodic boundary
        if periodic:
            nleft  = 0
            nright = nbins-1
            if nleft in layers and nright in layers:
                ll = layers[nleft]
                lr = layers[nright]
                L  = xmax-xmin
                if np.abs(ll.xmean + L - lr.xmean)<tol:
                    ll.ilist.extend(lr.ilist)
                    ll.xsum += lr.xsum
                    ll.nsum += lr.nsum
                    ll.xmean = ll.xsum/ll.nsum
                    del layers[nright]
                #end if
            #end if
        #end if
    #end if

    if not full_return:
        return layers
    else:
        return layers,xmin,xmax
    #end if
#end def layers_1d


def layer_means_1d(
    xpoints     : np.ndarray,
    tol         : float,
    *,
    full_return : bool = False,
    ) -> np.ndarray | tuple[np.ndarray, float, float]:
    # Get layer data
    layers,xmin,xmax = layers_1d(xpoints,tol,full_return=True)

    # Extract and sort layer means
    xlayers = np.empty((len(layers),),dtype=float)
    i = 0
    for n in sorted(layers.keys()):
        l = layers[n]
        xlayers[i] = l.xmean
        i += 1
    #end for
    xlayers.sort()

    if not full_return:
        return xlayers
    else:
        return xlayers,xmin,xmax
    #end if
#end def layer_means_1d


def index_by_layer_1d(
    xpoints     : np.ndarray,
    tol         : float,
    *,
    uniform     : bool = True,
    check       : bool = True,
    full_return : bool = False,
    ) -> np.ndarray | tuple[np.ndarray, float, float]:
    # Get layer means
    xlayer,xmin,xmax = layer_means_1d(xpoints,tol,full_return=True)

    # Get layer separations
    dxlayer = xlayer[1:]-xlayer[:-1]

    # Find appropriate layer separation for indexing
    if uniform:
        dxmin   = dxlayer.min()
        dxmax   = dxlayer.max()
        if np.abs(dxmax-dxmin)>2*tol:
            msg = (
                'Could not determine layer separation.\n'
                'Layers are not evenly spaced.\n'
                f'Min layer spacing: {dxmin}\n'
                f'Max layer spacing: {dxmax}\n'
                f'Spread   : {dxmax-dxmin}\n'
                f'Tolerance: {2*tol}'
                )
            raise RuntimeError(msg)
        #end if
        dx = dxlayer.mean()
    else:
        dx = dxlayer.min()
    #end if

    # Find indices for each layer
    ipoints = np.array(np.around((xpoints-xmin)/dx),dtype=int)

    # Check the layer indices, if requested
    if check:
        if np.abs(ipoints*dx+xmin-xpoints).max()>3*tol: # Tolerance accounts for merge
            msg = 'Layer indexing failed.'
            raise RuntimeError(msg)
        #end if
    #end if

    if not full_return:
        return ipoints
    else:
        return ipoints,xmin,xmax
    #end if
#end def index_by_layer
