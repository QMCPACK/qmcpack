##################################################################
##  (c) Copyright 2015-  by Jaron T. Krogel                     ##
##################################################################


#====================================================================#
#  project_manager.py                                                #
#    Supports the active management of simulation cascades           #
#    (workflows) at the heart of Nexus functionality.                #
#                                                                    #
#  Content summary:                                                  #
#    ProjectManager                                                  #
#      Class actively manages simulation workflows.                  #
#      Works closely with Simulation, Machine, and Job objects.      #
#                                                                    #
#====================================================================#


import datetime as dt
import gc
from graphlib import CycleError, TopologicalSorter
import os
import sys
import time
from typing import ClassVar, Literal, TextIO

from . import memory
from .developer import NexusError, obj
from .machines import Job, Machine
from .nexus_base import (
    NexusCore, ShowStatusMode, dynamic_storage, is_terminal, nexus_config,
)
from .simulation import Simulation, sim_err_handler, sim_log_handler


def color_status_result(result: Literal['SUCCESS','FAILURE'] | str,logfile: TextIO) -> str:
    """Apply a green or red background to terminal status results."""
    if result not in {'SUCCESS','FAILURE'}:
        return result
    #end if
    if 'NO_COLOR' in os.environ:
        return result
    #end if
    if not is_terminal(logfile):
        return result
    #end if
    if result=='SUCCESS':
        background = '\033[42m' # green background
    else:
        background = '\033[41m' # red background
    #end if
    return background+result+'\033[0m'
#end def color_status_result


def trivial(sim,*args,**kwargs):
    pass
#end def trivial


class ProjectManager(NexusCore):

    machine = None

    @staticmethod
    def restore_default_settings():
        ProjectManager.machine = None
    #end def restore_default_settings

    def __init__(self):
        self.simulations = obj()
        self.cascades = obj()
        self.progressing_cascades = obj()
        self.report_memory = True
    #end def __init__


    def add_simulations(self,*simulations):
        if len(simulations)==0:
            self.add_simulations(Simulation.all_sims)
        #end if
        if len(simulations)>0 and not isinstance(simulations[0],Simulation):
            simulations = simulations[0]
        #end if
        for sim in simulations:
            if not sim.fake():
                if len(sim.dependencies)==0:
                    self.add_cascade(sim)
                #end if
                self.simulations[sim.simid]=sim
            #end if
        #end for
    #end def add_simulations


    def add_cascade(self,cascade):
        cid = cascade.simid
        self.cascades[cid]=cascade
        self.progressing_cascades[cid]=cascade
    #end def add_cascade


    def run_project(self,*,status=False,status_only=False):
        start_time = dt.datetime.now().astimezone()
        self.nxs_print(
            f"\nProject Starting ({start_time.strftime('%Y-%m-%d %T %Z')})\n"
        )
        self.init_cascades()
        status_only = status_only or nexus_config.status_only
        status = status or status_only or nexus_config.status is not ShowStatusMode.none
        if status:
            self.write_simulation_status()
            if status_only:
                return
            #end if
        #end if
        self.nxs_print('\nStarting runs:\n'+30*'~',n=1)
        if nexus_config.dependent_modes in nexus_config.effective_stages:
            if nexus_config.monitor:
                while len(self.progressing_cascades)>0:
                    if not nexus_config.quiet:
                        self.nxs_print(
                            self.progress_line(start_time),
                            n        = 1,
                            progress = True,
                            )
                    NexusCore.wrote_something = False
                    self.machine.query_queue()
                    self.progress_cascades()
                    self.machine.submit_jobs()
                    self.update_process_ids()
                    time.sleep(nexus_config.sleep)
                    if NexusCore.wrote_something:
                        if nexus_config.progress_tty:
                            self.nxs_print("\n")
                        else:
                            self.nxs_print()
                    #end if
                #end while
            elif len(self.progressing_cascades)>0:
                self.machine.query_queue()
                self.progress_cascades()
                self.machine.submit_jobs()
                self.update_process_ids()
            #end if
        else:
            self.progress_cascades()
        #end if
        end_time = dt.datetime.now().astimezone()
        self.nxs_print(f"Project Finished ({end_time.strftime('%Y-%m-%d %T %Z')})")
        runtime = end_time - start_time
        self.nxs_print(f"Total Runtime: {runtime}")
    #end def run_project


    def init_cascades(self):
        self.validate_cascades()
        self.screen_fake_sims()
        self.resolve_file_collisions()
        self.propagate_blockages()
        self.nxs_print('Loading cascade images...',n=1)
        if nexus_config.load_images:
            self.load_cascades()
        else:
            # Reusing a manager for another stage starts from its graph roots,
            # while retaining the simulation objects.
            self.progressing_cascades = self.cascades.copy()
            self.nxs_print('Cascades',n=1)
        #end if
        for c in self.progressing_cascades.values():
            self.nxs_print(f'Cascade {c.simid} checking in.',n=2)
        #end for
        self.nxs_print()
        self.check_dependencies()
    #end def init_cascades


    def validate_cascades(self):
        """Reject cycles before any recursive traversal or filesystem changes."""
        # A cycle can have no root, so walking from roots alone can miss it.
        simulations = dict(self.simulations)
        simulations.update(self.cascades)
        pending = list(simulations.values())
        graph = {}
        while len(pending)>0:
            sim = pending.pop()
            if sim.simid in graph:
                continue
            #end if
            simulations[sim.simid] = sim
            graph[sim.simid] = {dep.sim.simid for dep in sim.dependencies.values()}
            pending.extend(dep.sim for dep in sim.dependencies.values())
            pending.extend(sim.dependents.values())
        #end while
        try:
            TopologicalSorter(graph).prepare()
        except CycleError as error:
            cycle = error.args[1]
            path = ' -> '.join(f'{simulations[sid].identifier} ({sid})' for sid in cycle)
            raise NexusError(f'Cyclic simulation dependencies: {path}') from error
        #end try
    #end def validate_cascades


    def screen_fake_sims(self):
        def collect_fake(sim,fake):
            if sim.fake():
                fake.append(sim)
            #end if
        #end def collect_fake
        fake = []
        self.traverse_cascades(collect_fake,fake)
        if len(fake)>0:
            msg = (
                'Fake/temporary simulation objects detected in cascade\n'
                'This is a developer error\n'
                'List of fake sims and directories:\n'
                )
            for sim in fake:
                msg +=f'  {sim.simid:>8}  {sim.locdir}\n'
            #end for
            raise NexusError(msg)
        #end if
    #end def screen_fake_sims


    def resolve_file_collisions(self):
        self.nxs_print('Checking for file collisions...',n=1)
        entry_order = obj()
        def set_entry_order(sim,entry_order):
            locdir = sim.locdir
            if locdir not in entry_order:
                entry_order[locdir] = [sim]
            else:
                entry_order[locdir].append(sim)
            #end if
        #end def set_entry_order
        self.traverse_cascades(set_entry_order,entry_order)
        any_collisions = False
        collpath = ''
        for path,simlist in entry_order.items():
            if len(simlist)>1:
                #raise an error if any in/out/err files will collide
                filespace = dict()
                for sim in simlist:
                    if not sim.allow_overlapping_files:
                        files = [sim[k] for k in ('infile','outfile','errfile')]
                        for f in files:
                            if f not in filespace:
                                filespace[f] = [sim]
                            else:
                                filespace[f].append(sim)
                            #end if
                        #end for
                    #end if
                #end for
                for f,sims in filespace.items():
                    if len(sims)>1 and f is not None:
                        any_collisions = True
                        msg = f"Collision: file '{f}' is overwritten by "
                        for sim in sims:
                            msg += f"'{sim.identifier} {sim.simid}',"
                        #end for
                        self.nxs_print(msg[:-1],n=2)
                        collpath += f"  {path}\n"
                    #end if
                #end for
            #end if
        #end for
        if any_collisions:
            msg = (
                'File collisions found in directory\n'
                f'{collpath}'
                '  Set a unique identifier for each simulation'
                )
            raise FileExistsError(msg)
        else:
            self.nxs_print("No file collisions found.\n", n=2)
    #end def resolve_file_collisions


    def propagate_blockages(self):
        def collect_blocked(sim,blocked):
            if sim.block or sim.block_subcascade:
                blocked.append(sim)
            #end if
        #end def collect_blocks
        blocked=[]
        self.traverse_cascades(collect_blocked,blocked)
        for sim in blocked:
            sim.block_dependents(block_self=False)
        #end for
    #end def propagate_blockages


    def load_cascades(self):
        cascades = obj()
        progressing_cascades = obj()
        for cascade in self.cascades.values():
            rc = cascade.reconstruct_cascade()
            cascades[rc.simid] = rc
            progressing_cascades[rc.simid] = rc
        #end for
        self.cascades = cascades
        self.progressing_cascades = progressing_cascades
    #end def load_cascades


    def check_dependencies(self):
        self.nxs_print('Checking cascade dependencies...',n=1)
        result = obj()
        result.dependencies_satisfied = True
        self.traverse_cascades(Simulation.check_dependencies,result)
        if result.dependencies_satisfied:
            self.nxs_print('All simulation dependencies satisfied.',n=2)
        else:
            msg = 'Some simulation dependecies are not satisfied.'
            raise RuntimeError(msg)
        #end if
    #end def check_dependencies


    def traverse_cascades(self,operation=trivial,*args,**kwargs):
        for cascade in self.cascades.values():
            cascade.reset_wait_ids()
        #end for
        for cascade in self.cascades.values():
            cascade.traverse_cascade(operation,*args,**kwargs)
        #end for
    #end def traverse_cascades


    def write_simulation_status(self):
        status = nexus_config.status
        self.nxs_print('\nCascade Status:',n=1)
        self.nxs_print('setup, sent_files, submitted, finished, got_output, analyzed, failed',n=2)
        all_sids = set()
        for sim in self.simulations.values():
            add = False
            if status is ShowStatusMode.active:
                add = sim.active()
            elif status is ShowStatusMode.ready:
                add = sim.ready()
            elif status is ShowStatusMode.failed:
                add = sim.failed
            else:
                add = True
            #end if
            if add:
                all_sids.add(sim.simid)
            #end if
        #end for
        sids = set()
        for isim in sorted(all_sids):
            sim = self.simulations[isim]
            if not sim.bundled:
                if status is ShowStatusMode.active and not sim.active():
                    continue
                #end if
                self.status_line(sim)
                sids.add(sim.simid)
                if sim.is_bundle:
                    for s in sim.sims:
                        self.status_line(s)
                        sids.add(s.simid)
                    #end for
                #end if
            #end if
        #end for
        sids = all_sids-sids
        if len(sids)>0:
            self.nxs_print('==== Sims missed, part of bundles? ====',n=2)
            for isim in sorted(sids):
                sim = self.simulations[isim]
                self.status_line(sim)
            #end for
        #end if
        if len(all_sids)==0:
            self.nxs_print('(No simulations present)',n=2)
        #end if
        self.nxs_print('setup, sent_files, submitted, finished, got_output, analyzed, failed',n=2)
    #end def write_simulation_status


    def status_line(self,sim,extra=''):
        indicators = ('setup','sent_files','submitted','finished','got_output','analyzed')
        stats = tuple([sim[k] for k in indicators])
        status = ''
        for stat in stats:
            status+=str(int(stat))
        #end for
        if sim.process_id is None:
            pid = '------'
        else:
            pid = sim.process_id
        #end if
        result = ''
        # Analysis can still reveal a scientific failure after the job finishes.
        if sim.failed:
            result = 'FAILURE'
        elif sim.completed():
            result = 'SUCCESS'
        result = color_status_result(result,sys.stdout)
        sline = f'{status}  {result:<7}  {pid:<8}  {sim.identifier:<6}  {sim.locdir}'
        self.nxs_print(sline,extra,n=2)
    #end def status_line


    def progress_line(self, start_time: dt.datetime) -> str:
        now = dt.datetime.now().astimezone()
        elapsed_time = (now - start_time).total_seconds()
        msg = f"{now.strftime('%b %d %H:%M')} - Elapsed time {elapsed_time:.1f} s"
        if self.report_memory:
            try:
                self_mem, child_mem = memory.resident(children=True)
            except (OSError, ValueError, RecursionError):
                # Progress reporting must not interrupt job monitoring.
                self.report_memory = False
                msg += " - Memory unavailable"
            else:
                msg += (f" - Memory {self_mem / 1024.0**2:3.2f} MB (Nexus) - "
                        f"{child_mem / 1024.0**2:3.2f} MB (Subprocesses)")
        return msg
    #end def progress_line


    def progress_cascades(self):
        gc.collect()
        finished = []
        progressing_cascades = self.progressing_cascades
        for cascade in progressing_cascades.values():
            # Use error and log handlers to redirect output and prevent total crashes
            with sim_err_handler(sim=cascade), sim_log_handler(sim=cascade):
                cascade.reset_wait_ids()
        #end for
        for cid,cascade in progressing_cascades.items():
            # Use error and log handlers to redirect output and prevent total crashes
            with sim_err_handler(sim=cascade), sim_log_handler(sim=cascade):
                if not cascade.bundled or cascade.bundler.finished:
                    cascade.progress()

        # A shared consumer can become unreachable when a different root fails.
        inactive_simids = self.failed_dependency_closure()
        for cid,cascade in progressing_cascades.items():
            with sim_err_handler(sim=cascade), sim_log_handler(sim=cascade):
                cascade.check_subcascade(inactive_simids)
                if cascade.subcascade_finished:
                    finished.append(cid)
        #end for
        for cid in finished:
            del progressing_cascades[cid]
        #end for
    #end def progress_cascades


    def failed_dependency_closure(self):
        """Return failed nodes and their descendants without changing controls."""
        pending = list(self.simulations.values()) + list(self.cascades.values())
        visited = set()
        failed = []
        while len(pending)>0:
            sim = pending.pop()
            if sim.simid in visited:
                continue
            visited.add(sim.simid)
            if sim.failed:
                failed.append(sim)
            pending.extend(sim.dependents.values())
            if sim.is_bundle:
                pending.extend(sim.sims)
        # A failed input leaves a join waiting forever. Keep this decision local
        # to this run so a repaired input can unblock the join on resume.
        inactive = set()
        while len(failed)>0:
            sim = failed.pop()
            if sim.simid in inactive:
                continue
            inactive.add(sim.simid)
            failed.extend(sim.dependents.values())
            if sim.bundled:
                # A dependency on the entire bundle needs all members. Keep
                # the owner active to finish the healthy members' branches.
                failed.extend(sim.bundler.dependents.values())
        return inactive
    #end def failed_dependency_closure


    def update_process_ids(self):
        for sim in self.simulations.values():
            sim.update_process_id()
        #end for
    #end def update_process_ids


    # test needed
    def write_sim_dependencies(self,idkey=None):
        for simid in sorted(self.simulations.keys()):
            sim = self.simulations[simid]
            if idkey is None or sim.identifier==idkey:
                self.nxs_print(f'\n{sim.identifier} {simid} {sim.locdir}')
                for did in sorted(sim.dependencies.keys()):
                    dep = sim.dependencies[did]
                    dsim  = dep.sim
                    names = dep.result_names
                    self.nxs_print(f'  {dsim.identifier} {dsim.simid} {names} {dsim.locdir}')
                #end for
            #end if
        #end for
    #end def write_sim_dependencies


    # test needed
    def write_cascade_dependents(self):
        self.nxs_print('Cascade dependents:',n=1)
        for cascade in self.cascades:
            cascade.reset_wait_ids()
        #end for
        for cascade in self.cascades:
            self.nxs_print(cascade.__class__.__name__+' '+str(cascade.simid),n=2)
            cascade.write_dependents(n=2)
        #end for
    #end def write_cascade_dependents
#end class ProjectManager




class DynamicWorkflowManager(NexusCore):
    '''Replacement for ProjectManager for dynamic workflows'''

    # all dynamic processes encountered
    all_dp: ClassVar[set]   = set() # all dp found via add_new_dyn_procs
    all_sims: ClassVar[set] = set() # all sims associated w/ dp

    def __init__(self):
        # dynamic processes by status
        self.untouched_dp = obj() # newly minted, perform initial setup
        self.blocked_dp   = obj() # blocked by the user, do nothing
        self.active_dp    = obj() # actively progressing through run stages
        self.finished_dp  = obj() # system or batch process no longer running
        self.succeeded_dp = obj() # may have failed if detection is faulty
        self.failed_dp    = obj() # known to have failed
        self.machine = Machine.get(Job.machine)
        self.add_new_dyn_procs()
    #end def __init__


    def add_new_dyn_procs(self):
        new_dps = dynamic_storage.dynamic_process_ids-self.all_dp
        if len(new_dps)>0:
            for dpid in new_dps:
                dp = dynamic_storage.dynamic_processes[dpid]
                self.all_dp.add(dpid)
                self.untouched_dp[dpid] = dp
                sim = dp.sim
                self.all_sims.add(sim.simid)
                if len(sim.dependencies)>0 or len(sim.dependents)>0:
                    msg = (
                        'encountered simulation with explicit dependencies, but these are not allowed in dynamic workflows.\n'
                        f'Simulation id: {sim.simid}\n'
                        f'Simulation directory: {sim.locdir}'
                        )
                    raise ValueError(msg)
        # screen for simulations not associated with dyn process
        all_sims = dynamic_storage.simulation_ids
        rogue_sims = all_sims-self.all_sims
        if len(rogue_sims)>0:
            msg = (
                'encountered simulations not associated with any dynamic process.\n'
                'Simulation ids: {}\n'
                'Simulation directories:'
                )
            paths = [all_sims[simid].locdir for simid in rogue_sims]
            for p in sorted(paths):
                msg += '\n'+p
            msg += (
                '\nThis is likely a developer error.\n'
                'Please contact the developers.'
                )
            raise NexusError(msg)
    #end def add_new_dyn_procs


    def poll(self,sleep=None):
        if sleep is None:
            sleep = nexus_config.sleep

        # find and add newly created dynamic process objects
        self.add_new_dyn_procs()

        # update the machine queue for currently running jobs
        self.machine.query_queue()

        # setup new sims
        rem = []
        for dp in self.untouched_dp.values():
            sim = dp.sim
            assert len(sim.dependencies)==0
            assert len(sim.dependents)==0
            if sim.block:
                self.blocked_dp[dp.dpid] = dp
                del self.untouched_dp[dp.dpid]
                continue
            if not sim.created_directories:
                sim.create_directories()
            if not sim.setup:
                sim.write_inputs()
            if not sim.sent_files:
                sim.send_files()
            self.active_dp[dp.dpid] = dp
            rem.append(dp.dpid)
        for dpid in rem:
            del self.untouched_dp[dpid]

        # manage active sims
        rem = []
        for dp in self.active_dp.values():
            #if not dp.requirements_met():
            #    self.error('Requirements not met for simulation execution.\nSimulation type:      {}\nSimulation id:        {}\nSimulation directory: {}\nDynamic process id:   {}\nUnmet requirements:   {}'.format(sim.__class__.__name__,sim.simid,sim.locdir,dp.dpid,dp.unmet_reqs))
            sim = dp.sim
            assert len(sim.dependencies)==0
            assert len(sim.dependents)==0
            if len(dp.unmet_reqs)>0:
                continue
            if not sim.finished:
                sim.submit()
            if sim.finished:
                if not sim.got_output:
                    sim.get_output()
                if not sim.analyzed:
                    sim.analyze()
                self.finished_dp[dp.dpid] = dp
                if sim.failed:
                    self.failed_dp[dp.dpid] = dp
                else:
                    self.succeeded_dp[dp.dpid] = dp
                rem.append(dp.dpid)
        for dpid in rem:
            del self.active_dp[dpid]

        # submit jobs on the machine and store machine pid in sim
        self.machine.submit_jobs()
        for dp in self.active_dp.values():
            dp.sim.update_process_id()

        # wait until next poll
        time.sleep(sleep)
    #end def poll

#end class DynamicWorkflowManager




def workflow_manager(**kw):
    if not hasattr(workflow_manager,'first'):
        workflow_manager.first = True
    else:
        workflow_manager.first = False
    if not nexus_config.dynamic:
        msg = (
            'workflow_manager is only compatible with dynamic workflows.\n'
            'If you intend to use dynamic workflows, please set dynamic=True in settings.'
            )
        raise RuntimeError(msg)
    elif not workflow_manager.first:
        msg = 'function "workflow_manager" should only be called once'
        raise NexusError(msg)
    wm = DynamicWorkflowManager(**kw)
    return wm
#end def workflow_manager
