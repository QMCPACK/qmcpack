##################################################################
##  (c) Copyright 2015-  by Jaron T. Krogel                     ##
##################################################################


#====================================================================#
#  qmcpack_result_analyzers.py                                       #
#    Analyzer classes for results of multi-step processes carried    #
#    out by QMCPACK.  This includes basic analysis of wavefunction   #
#    optimization and DMC timestep studies.                          #
#                                                                    #
#  Content summary:                                                  #
#    ResultAnalyzer                                                  #
#      Empty base class to distinguish result analyzers from other   #
#      types.                                                        #
#                                                                    #
#    OptimizationAnalyzer                                            #
#      Supports analysis of optimization convergence, including      #
#      plots of energy and variance vs. series and plots detailing   #
#      the convergence of bspline Jastrows.                          #
#                                                                    #
#    TimestepStudyAnalyzer                                           #
#      Supports basic plotting and reporting of DMC timestep study   #
#      data.                                                         #
#                                                                    #
#====================================================================#


from __future__ import annotations

from copy import deepcopy

import numpy as np

from .developer import obj
from .qmcpack_analyzer_base import QAanalyzer, QAanalyzerCollection, QAobject
from .qmcpack_input import QmcpackInput
from .unit_converter import convert



class ResultAnalyzer(QAanalyzer):
    pass
#end class ResultAnalyzer


class OptimizationAnalyzer(ResultAnalyzer):
    def __init__(
        self,
        input           : QmcpackInput,
        opts            : QAanalyzerCollection,
        energy_weight   : float | None = None,
        variance_weight : float | None = None,
        nindent         : int          = 0,
        ) -> None:
        QAanalyzer.__init__(self,nindent=nindent)

        self.opts  = opts
        self.energy_weight = energy_weight
        self.variance_weight = variance_weight


        ew,vw = energy_weight,variance_weight
        if ew is None or vw is None:
            opts_in = []
            for qmc in input.simulation.calculations:
                if qmc.method in self.opt_methods:
                    opts_in.append(qmc)
                #end if
            #end for
            optin = opts_in[-1] #take cost info from the last optimization section
            curv,crv,ce = optin.get(['unreweightedvariance','reweightedvariance','energy'])
            if curv is None and crv is None and ce is None:
                if optin.minmethod.lower().startswith('oneshift'):
                    ce  = 1.0 # energy-only for oneshift
                    crv = 0.0
                else:
                    ce  = 0.9 # qmcpack defaults
                    crv = 0.1
                #end if
            #end if
            if vw is None:
                vw = 0
                if crv is not None:
                    vw += crv
                #end if
                if curv is not None:
                    vw += curv
                #end if
            #end if
            if ew is None:
                ew = 0
                if ce is not None:
                    ew = ce
                #end if
            #end if
        #end if

        if self.optimize=='lastcost':
            self.optimize = ew,vw
        #end if

    #end def __init__


    def init_sub_analyzers(self) -> None:
        pass
    #end def init_sub_analyzers

    def analyze_local(self) -> None:
        input = QAanalyzer.run_info.input
        self.info.system = QAanalyzer.run_info.system
        opts  = obj(self.opts)
        ew    = self.energy_weight
        vw    = self.variance_weight

        Efail        = 1e6
        Vfail        = 1e3
        EVratio_fail = 0.30
        EVratio_soft_fail = 0.15

        #save the energies and variances of opt iterations
        res = obj()
        variance_present = False
        any_complete = False
        all_complete = True
        unstable = False
        any_stable = False
        for s,opt in opts.items():
            if s==0:
                continue
            #end if
            complete = opt.info.complete
            any_complete |= complete
            all_complete &= complete
            if complete:
                fail = False
                le = opt.scalars.LocalEnergy
                en     = le.mean
                enerr  = le.error
                fail |= abs(en)>Efail
                if 'LocalEnergyVariance' in opt.scalars:
                    variance_present = True
                    lev = opt.scalars.LocalEnergyVariance
                    va    = lev.mean
                    vaerr = lev.error
                    fail |= abs(va)>Vfail or abs(va/en)>EVratio_fail
                #end if
                if not fail:
                    any_stable = True
                    sres = obj()
                    sres.en    = en
                    sres.enerr = enerr
                    if variance_present:
                        sres.va    = va
                        sres.vaerr = vaerr
                    #end if
                    res[s] = sres
                #end if
                unstable|=fail
            #end if
        #end for
        unstable |= not any_complete

        nseries = len(res)
        en    = np.zeros((nseries,),dtype=float)
        enerr = np.zeros((nseries,),dtype=float)
        va    = np.zeros((nseries,),dtype=float)
        vaerr = np.zeros((nseries,),dtype=float)

        series = np.array(sorted(res.keys()),dtype=int)
        i = 0
        for s in series:
            sres = res[s]
            en[i]    = sres.en
            enerr[i] = sres.enerr
            if variance_present:
                va[i]    = sres.va
                vaerr[i] = sres.vaerr
            #end if
            i+=1
        #end for


        self.update(
            any_complete   = any_complete,
            all_complete   = all_complete,
            unstable       = unstable,
            series         = series,
            energy         = en,
            energy_error   = enerr,
            variance       = va,
            variance_error = vaerr,
            )


        #find the optimal coefficients
        optimize = self.optimize
        if variance_present and optimize=='variance':
            ew = 0.0
            vw = 1.0
        elif optimize=='energy':
            ew = 1.0
            vw = 0.0
        elif optimize=='energy_within_variance_tol' or optimize=='ewvt':
            pass
        elif optimize=='last':
            pass
        elif isinstance(optimize,(tuple,list)) and len(optimize)==2:
            ew,vw = optimize
        else:
            msg = (
                'selection for optimization is invalid\n'
                f'optimize setting: {optimize}\n'
                'valid options are: energy, variance, energy_within_variance_tol, or a length 2 tuple containing the cost of energy and variance, e.g. (.5,.5)'
                )
            raise ValueError(msg)
        #end if

        self.failed = True
        self.optimal_series = None
        self.optimal_file   = None
        self.optimal_wavefunction = None
        if any_stable:
            if optimize=='energy_within_variance_tol' or optimize=='ewvt':
                indices = np.arange(len(series),dtype=int)
                vartol  = 0.2
                vmin    = va.min()
                vind    = indices[abs(va-vmin)/vmin<vartol]
                index   = vind[en[vind].argmin()]
                opt_series = series[index]
            elif optimize=='last':
                index = len(en)-1
                opt_series = series[index]
            else:
                cost = en*ew+va*vw
                index = cost.argmin()
                opt_series = series[index]
            #end if
            failed = abs(en[index])>Efail or abs(va[index])>Vfail or abs(va[index]/en[index])>EVratio_soft_fail

            self.failed = failed
            # In QMCPACK series the optimal parameters are off by 1 index
            opt_series -= 1
            self.optimal_series = opt_series
            self.optimal_file = opts[opt_series].info.files.opt
            self.optimal_wavefunction = deepcopy(opts[opt_series].wavefunction.info.wfn_xml)
        #end if
    #end def analyze_local


    def summarize(
        self,
        units    : str         = 'eV',
        norm     : float | str = 1.,
        *,
        energy   : bool        = True,
        variance : bool        = True,
        header   : bool        = True,
        ) -> None:
        if isinstance(norm,str):
            norm = norm.replace('_',' ').replace('-',' ')
            if norm=='per atom':
                norm = len(self.info.system.structure.elem)
            else:
                msg = (
                    'norm must be a number or "per atom"\n'
                    ' you provided '+norm
                    )
                raise ValueError(msg)
            #end if
        #end if
        econv = convert(1.0,'Ha',units)/norm
        en    = econv*self.energy
        enerr = econv*self.energy_error
        va    = econv**2*self.variance
        vaerr = econv**2*self.variance_error
        emax = en.max()
        vmax = va.max()
        if header:
            print('Optimization summary:')
            print('====================')
        #end if
        if energy:
            if header:
                print(f'  Energies ({units}):')
            #end if
            for i in range(len(en)):
                print(f'    {i:>2}    {en[i]-emax:9.6f} +/-{enerr[i]:9.6f}')
            #end for
            print(f'    ref {emax:9.6f}')
        #end if
        if variance:
            if header:
                print(f'  Variances ({units}^2):')
            #end if
            for i in range(len(en)):
                print(f'    {i:>2}    {va[i]:9.6f} +/- {vaerr[i]:9.6f}')
            #end for
        #end if
    #end def summarize


    def plot_opt_convergence(
        self,
        title    : str | None = None,
        *,
        saveonly : bool       = False,
        ) -> None:
        if title is None:
            ts = 'Optimization: Energy/Variance Convergence'
        else:
            ts = title
        #end if
        from matplotlib.pyplot import (
            errorbar,
            figure,
            plot,
            subplot,
            title,
            xlabel,
            xlim,
            xticks,
            ylabel,
        )

        opt = self.opts
        nopt = len(opt)
        if nopt==0:
            return
        #end if

        en    = self.energy
        enerr = self.energy_error
        va    = self.variance
        vaerr = self.variance_error

        #plot energy and variance
        figure()
        r = list(range(nopt))
        subplot(3,1,1)
        errorbar(r,en,enerr,fmt='b')
        ylabel('Energy (Ha)')
        title(ts)
        xticks([])
        xlim([r[0]-.5,r[-1]+.5])
        subplot(3,1,2)
        errorbar(r,va,vaerr,fmt='r')
        ylabel('Var. ($Ha^2$)')
        xticks([])
        xlim([r[0]-.5,r[-1]+.5])
        subplot(3,1,3)
        plot(r,abs(np.sqrt(va)/en),'k')
        ylabel('Var.^(1/2)/|En.|')
        xlabel('Optimization attempts')
        xticks(r)
        xlim([r[0]-.5,r[-1]+.5])
    #end def plot_opt_convergence


    def plot_jastrow_convergence(
        self,
        title    : str | None = None,
        *,
        saveonly : bool       = False,
        optconv  : bool       = True,
        ) -> None:
        if title is None:
            tsin = None
        else:
            tsin = title
        #end if
        from matplotlib.pyplot import figure, subplot, title, xlabel, ylabel

        opt = self.opts
        nopt = len(opt)
        if nopt==0:
            return
        #end if

        if optconv:
            self.plot_opt_convergence(saveonly=saveonly)
        #end if

        #plot Jastrow functions
        w = opt[0].wavefunction
        jtypes = w.jastrow_types
        order = QAobject()
        for jt in jtypes:
            if jt in w:
                order[jt] = list(w[jt].__dict__.keys())
                order[jt].sort()
            #end if
        #end for
        cs = np.array([1.,0,0])
        ce = np.array([0,0,1.])
        for jt in jtypes:
            if jt in w:
                figure()
                nsubplots = len(order[jt])
                n=0
                for o in order[jt]:
                    n+=1
                    subplot(nsubplots,1,n)
                    if n==1:
                        if tsin is None:
                            ts = 'Optimization: '+jt+' Convergence'
                        else:
                            ts = tsin
                        #end if
                        title(ts)
                    #end if
                    for i in range(len(opt)):
                        f = float(i)/len(opt)
                        c = f*ce + (1-f)*cs
                        J = opt[i].wavefunction[jt][o]
                        J.plot(color=c)
                    #end for
                    ylabel(o)
                #end for
                xlabel('r (Bohr)')
            #end if
        #end for
    #end def plot_jastrow_convergence


#end class OptimizationAnalyzer






class TimestepStudyAnalyzer(ResultAnalyzer):
    def __init__(
        self,
        dmc     : QAanalyzerCollection,
        nindent : int = 0,
        ) -> None:
        QAanalyzer.__init__(self,nindent=nindent)
        self.update(
            dmc = dmc,
            timesteps = [],
            energies  = [],
            errors    = []
            )
    #end def __init__

    def init_sub_analyzers(self) -> None:
        pass
    #end def init_sub_analyzers

    def analyze_local(self) -> None:
        timesteps = []
        energies  = []
        errors    = []
        for dmc in self.dmc.values():
            timesteps.append(dmc.info.method_input.timestep)
            energies.append(dmc.scalars.LocalEnergy.mean)
            errors.append(dmc.scalars.LocalEnergy.error)
        #end for
        timesteps = np.array(timesteps)
        energies  = np.array(energies)
        errors    = np.array(errors)
        order = timesteps.argsort()
        self.timesteps = timesteps[order]
        self.energies  = energies[order]
        self.errors    = errors[order]
    #end def analyze_local

    def summarize(
        self,
        units  : str  = 'eV',
        *,
        header : bool = True,
        ) -> None:
        timesteps = self.timesteps
        energies  = convert(self.energies.copy(),'Ha',units)
        errors    = convert(self.errors.copy(),'Ha',units)
        Esmall = energies[0]
        if header:
            print('Timestep study summary:')
            print('======================')
        #end if
        for i in range(len(timesteps)):
            ts,E,Eerr = timesteps[i],energies[i],errors[i]
            print(f'    {ts:>6.4f}   {E-Esmall:>6.4f} +/- {Eerr:>6.4f}')
        #end for
    #end def summarize

    def plot_timestep_convergence(self) -> None:
        from matplotlib.pyplot import (
            errorbar,
            figure,
            plot,
            rcParams,
            savefig,
            text,
            title,
            xlabel,
            xlim,
            xticks,
            ylabel,
        )

        params = {'legend.fontsize':14,'figure.facecolor':'white','figure.subplot.hspace':0.,
          'axes.labelsize':16,'xtick.labelsize':14,'ytick.labelsize':14}
        rcParams.update(params)


        timesteps = self.timesteps
        energies  = convert(self.energies.copy(),'Ha','eV')
        errors    = convert(self.errors.copy(),'Ha','eV')
        Esmall = energies[0]

        figure()
        tsrange = [0,1.1*timesteps[-1]]
        plot(tsrange,[0,0],'k-')
        errorbar(timesteps,energies-Esmall,errors,fmt='k.')
        text(np.array(tsrange).mean(),0,f'{Esmall:6.4f} eV')
        xticks(timesteps)
        xlim(tsrange)
        xlabel('Timestep (Ha)')
        ylabel('Total Energy (eV)')
        title('DMC Timestep Convergence')

        savefig('TimestepConvergence.png',format='png',bbox_inches ='tight',pad_inches=1)
    #end def plot_timestep_convergence
#end class TimestepStudyAnalyzer
