.. _sim-tools:

Simulation Tools
================

Nexus provides two primary tools for working with a simulation, :py:mod:`nxs-redo` and :py:mod:`nxs-sim`.
These are used to back up and reset an already-completed simulation and modify a simulation's status, respectively.

.. _nxs-redo:

``nxs-redo``
------------

``nxs-redo`` is used when you want to restart an existing simulation run but keep the old files. Consider the following directory structure:

.. code-block:: text

    nxs-redo-example
    ├── nexus_script.py
    ├── pseudopotentials
    │   ├── h_pbesol_v1.4.uspp.F.UPF
    │   └── o_pbesol_v1.2.uspp.F.UPF
    └── runs
        ├── water_relax
        │   ├── h_pbesol_v1.4.uspp.F.UPF
        │   ├── o_pbesol_v1.2.uspp.F.UPF
        │   ├── relax_output
        │   ├── sim_water_relax
        │   │   ├── input.p
        │   │   └── sim.p
        │   ├── water_relax.in
        │   ├── water_relax.struct.xsf
        │   └── water_relax.struct.xyz
        └── water_scf
            ├── h_pbesol_v1.4.uspp.F.UPF
            ├── o_pbesol_v1.2.uspp.F.UPF
            ├── scf_output
            ├── sim_water_scf
            │   ├── input.p
            │   └── sim.p
            ├── water_scf.in
            ├── water_scf.struct.xsf
            └── water_scf.struct.xyz

    9 directories, 17 files


With this, when we are in the ``nxs-redo-example`` directory, we can use ``nxs-redo`` to "reset" each simulation directory.

Here we will use the ``-n`` option to preview a dry run of ``nxs-redo``:

.. code-block:: bash

    > nxs-redo -n ./runs/*
    Backing up attempted sim runs...

      Backing up files in /tmp/nxs-redo-example/runs/water_relax
        Would have created backup of 7 files in:
          /tmp/nxs-redo-example/runs/water_relax/attempt1

      Backing up files in /tmp/nxs-redo-example/runs/water_scf
        Would have created backup of 7 files in:
          /tmp/nxs-redo-example/runs/water_scf/attempt1

    Backup Complete!

We can confirm that this is the desired behavior, and proceed now with a real run.

.. code-block:: bash

    > nxs-redo -v ./runs/*
    Backing up attempted sim runs...

      Backing up files in /tmp/nxs-redo-example/runs/water_relax
        Creating backup of 7 files in:
          /tmp/nxs-redo-example/runs/water_relax/attempt1
      Done!

      Backing up files in /tmp/nxs-redo-example/runs/water_scf
        Creating backup of 7 files in:
          /tmp/nxs-redo-example/runs/water_scf/attempt1
      Done!

    Backup Complete!
    > tree .
    .
    ├── nexus_script.py
    ├── pseudopotentials
    │   ├── h_pbesol_v1.4.uspp.F.UPF
    │   └── o_pbesol_v1.2.uspp.F.UPF
    └── runs
        ├── water_relax
        │   └── attempt1
        │       ├── h_pbesol_v1.4.uspp.F.UPF
        │       ├── o_pbesol_v1.2.uspp.F.UPF
        │       ├── relax_output
        │       ├── sim_water_relax
        │       │   ├── input.p
        │       │   └── sim.p
        │       ├── water_relax.in
        │       ├── water_relax.struct.xsf
        │       └── water_relax.struct.xyz
        └── water_scf
            └── attempt1
                ├── h_pbesol_v1.4.uspp.F.UPF
                ├── o_pbesol_v1.2.uspp.F.UPF
                ├── scf_output
                ├── sim_water_scf
                │   ├── input.p
                │   └── sim.p
                ├── water_scf.in
                ├── water_scf.struct.xsf
                └── water_scf.struct.xyz

    11 directories, 17 files

Now, we can safely re-run ``nexus_script.py`` without fear of touching the previous run.

.. tip::

    If you want more control over the files given to ``nxs-redo``, you can explicitly list the files you want to back up:

    .. code-block:: bash

        > nxs-redo -v ./runs/water_scf

    or you can provide a file with a list of directory names:

    .. code-block:: bash

        > echo "./runs/water_relax" > file.txt
        > nxs-redo -v file.txt


.. _nxs-sim:

``nxs-sim``
-----------

``nxs-sim`` has several subcommands useful for modifying the status of a saved simulation image file or creating backups of a simulation image file.

* ``nxs-sim show sim.p`` (:ref:`ref <nxs-sim-show>`)
    * Show the selected simulation status indicators.
* ``nxs-sim showall sim.p`` (:ref:`ref <nxs-sim-showall>`)
    * Show all simulation properties.
* ``nxs-sim complete sim.p`` (:ref:`ref <nxs-sim-complete>`)
    * Set simulation status flags to indicate it is completed.
* ``nxs-sim reset sim.p`` (:ref:`ref <nxs-sim-reset>`)
    * Set simulation status flags to indicate it has not started.
* ``nxs-sim set sim.p`` (:ref:`ref <nxs-sim-set>`)
    * Set provided simulation status flags to ``True``.
* ``nxs-sim unset sim.p`` (:ref:`ref <nxs-sim-unset>`)
    * Set provided simulation status flags to ``False``.
* ``nxs-sim backup sim.p`` (:ref:`ref <nxs-sim-backup>`)
    * Create a backup of a simulation image file named ``backup_sim.p``.
* ``nxs-sim restore sim.p`` (:ref:`ref <nxs-sim-restore>`)
    * Restore a backup of a simulation image file from a ``backup_sim.p``, overwriting the existing ``sim.p`` file if it exists.

See the sections below for usage examples. These are provided with verbosity enabled (``--verbose/-v``) to show more information about the operations being performed.

Below is an overview of the status flags that are modifiable through use of ``nxs-sim``.
They are organized in the roughly the same order as the output from running a Nexus script with the ``--status-only`` option enabled.
Note that the flags ``created_directories``, ``got_dependencies``, ``exited_queue``, and ``timed_out`` are not part of the ``--status-only`` output, but are still available to modify.

.. dropdown:: Output of ``--status-only``
    :color: info
    :icon: code-square

    .. code-block::

          Cascade Status:
            setup, sent_files, submitted, finished, got_output, analyzed, failed
            111111  SUCCESS  57010     relax  /tmp/runs/relax
            111111  FAILURE  57624     scf  /tmp/runs/scf
            000000           ------    chg_dens  /tmp/runs/scf/chg_dens
            setup, sent_files, submitted, finished, got_output, analyzed, failed

.. tab-set::

    .. tab-item:: setup

        The ``setup`` flag indicates that simulation's input file(s) has/have been written.

    .. tab-item:: sent_files

        The ``sent_files`` flag indicates that any required files (e.g. pseudopotentials) have been copied to the simulation directory.
        If for some reason the files were improperly copied to the simulation directory, you can use the :ref:`nxs-sim-unset` command to set this flag to ``False`` and have Nexus retry file transfer.

    .. tab-item:: submitted

        The ``submitted`` flag indicates that a simulation has been submitted to Nexus's internal queue.
        If a simulation should be re-tried using the existing input files, you can use the :ref:`nxs-sim-unset` command to set this flag to ``False``, which will cause Nexus to resubmit it.

        .. important::
            This flag **does not** indicate that a simulation has been submitted to an external queue manager (e.g. SLURM) or that it has been started on a workstation.

    .. tab-item:: finished

        The ``finished`` flag indicates that a simulation has been run or submitted to the queue manager and has stopped running.
        If you encounter a situation where Nexus thinks a simulation has not finished but in reality it has, you can set this flag with the :ref:`nxs-sim-set` command to force post-run analysis and subcascade progression to occur.

        .. important::
            This should not be taken to indicate that a simulation was successful, just that it is no longer actively running or queued.

    .. tab-item:: got_output

        The ``got_output`` flag indicates that any files created by a simulation (commonly the input, output, and error files) have been copied to the results directory (by default this is the same directory the simulation is run in).

    .. tab-item:: analyzed

        The ``analyzed`` flag indicates that the simulation's analyzer has been created and its analyze method called.
        If you wish to re-run/retry the analysis of a simulation, you can use the :ref:`nxs-sim-unset` command to set it to ``False``.

        .. important::
            This flag does not indicate whether or not the analysis was successful, just that the analyzer was called.

    .. tab-item:: failed

        The ``failed`` flag indicates whether or not a simulation has failed, and gates any dependent simulations.
        If a simulation was marked as failed but the results are still useable and parseable by Nexus, you can use the :ref:`nxs-sim-unset` command to set this flag to ``False`` to allow dependent simulations to proceed.

        .. important::
            Due to ambiguity surrounding failure status for the various programs that Nexus supports, this flag may or may not be accurate.

    .. tab-item:: created_directories

        The ``created_directories`` flag indicates that simulation's run directory and image directory has been created.

    .. tab-item:: got_dependencies

        The ``got_dependencies`` flag indicates that any dependencies that the simulation has have been collected.

    .. tab-item:: exited_queue

        The ``exited_queue`` flag indicates that simulation has finished running or is no longer present in the scheduler queue.

    .. tab-item:: timed_out

        The ``timed_out`` flag indicates that the simulation has finished running or is no longer present in the scheduler queue, but none of the post-run checks for success/failure have not been able to run. This is often due to missing output and error files, which can occur due to bugs from the running program or could be delayed due to a very slow file system.


.. _nxs-sim-commands:

Subcommands
^^^^^^^^^^^

All examples here assume the following directory structure:

.. code-block:: text

    .
    └── runs
        ├── water_relax
        │   └── sim_water_relax
        │       └── sim.p
        └── water_scf
            └── sim_water_scf
                └── sim.p

    6 directories, 2 files

.. _nxs-sim-show:

``show``
""""""""

Show the selected simulation status indicators.

.. dropdown:: Example
    :color: info
    :icon: code-square

    .. code-block:: bash

        > nxs-sim show -v setup failed finished runs/*/sim_*/sim.p
        Loading sim images:
          ./runs/water_relax/sim_water_relax/sim.p
          ./runs/water_scf/sim_water_scf/sim.p
        Done!

        ./runs/water_relax/sim_water_relax/sim.p
          setup:    True
          failed:   False
          finished: True

        ./runs/water_scf/sim_water_scf/sim.p
          setup:    True
          failed:   False
          finished: True

.. _nxs-sim-showall:

``showall``
"""""""""""

Show all simulation properties.

.. dropdown:: Example
    :color: info
    :icon: code-square

    .. code-block:: bash

        > nxs-sim showall -v runs/water_scf/sim_water_scf/sim.p
        Loading sim images:
          ./runs/water_scf/sim_water_scf/sim.p
        Done!

        ./runs/water_scf/sim_water_scf/sim.p
          analyzed:            True
          analyzer_image:      'analyzer.p'
          app_name:            'pw.x'
          app_props:           ['mpi', 'serial']
          block:               False
          block_subcascade:    False
          created_directories: True
          errfile:             'water_scf.err'
          exited_queue:        True
          failed:              False
          files:               {...}
          finished:            True
          got_dependencies:    True
          got_output:          True
          identifier:          'water_scf'
          image_dir:           'sim_water_scf'
          imlocdir:            './runs/water_scf/sim_water_scf'
          imremdir:            './runs/water_scf/sim_water_scf'
          imresdir:            './runs/water_scf/sim_water_scf'
          infile:              'water_scf.in'
          input_image:         'input.p'
          locdir:              './runs/water_scf'
          outfile:             'water_scf.out'
          outputs:             None
          path:                'water_scf'
          process_id:          3080365
          remdir:              './runs/water_scf'
          resdir:              './runs/water_scf'
          sent_files:          True
          setup:               True
          sim_image:           'sim.p'
          subcascade_finished: False
          submitted:           True
          timed_out:           False
          timestamps:          {...}

.. _nxs-sim-complete:

``complete``
""""""""""""

Set simulation status flags to indicate it is completed.

.. dropdown:: Example
    :color: info
    :icon: code-square

    .. code-block:: bash

        > nxs-sim complete -v runs/water_relax/sim_water_relax/sim.p
        Loading sim images:
          ./runs/water_relax/sim_water_relax/sim.p
        Done!

        ./runs/water_relax/sim_water_relax/sim.p
          created_directories: False -> True (and adding timestamp)
          got_dependencies:    False -> True (and adding timestamp)
          setup:               False -> True (and adding timestamp)
          sent_files:          False -> True (and adding timestamp)
          submitted:           False -> True (and adding timestamp)
          finished:            False -> True (and adding timestamp)
          got_output:          False -> True (and adding timestamp)
          analyzed:            False -> True (and adding timestamp)
          exited_queue:        False -> True (and adding timestamp)
        Changes completed.

.. _nxs-sim-reset:

``reset``
"""""""""

Reset all simulation status flags.

.. dropdown:: Example
    :color: info
    :icon: code-square

    .. code-block:: bash

        > nxs-sim reset -v runs/water_relax/sim_water_relax/sim.p
        Loading sim images:
          ./runs/water_relax/sim_water_relax/sim.p
        Done!

        ./runs/water_relax/sim_water_relax/sim.p
          created_directories: True -> False (and removing timestamp)
          got_dependencies:    True -> False (and removing timestamp)
          setup:               True -> False (and removing timestamp)
          sent_files:          True -> False (and removing timestamp)
          submitted:           True -> False (also setting sim.process_id to None and removing timestamp)
          finished:            True -> False (and removing timestamp)
          failed:              True -> False (and removing timestamp)
          got_output:          True -> False (and removing timestamp)
          analyzed:            True -> False (and removing timestamp)
          exited_queue:        True -> False (and removing timestamp)
          timed_out:           False -> False
        Changes completed.

.. _nxs-sim-set:

``set``
"""""""

Set the specified simulation status flags to ``True``.

.. dropdown:: Example
    :color: info
    :icon: code-square

    .. code-block:: bash

        > nxs-sim set -v setup sent_files submitted runs/water_*/sim_*/sim.p
        Loading sim images:
          ./runs/water_relax/sim_water_relax/sim.p
          ./runs/water_scf/sim_water_scf/sim.p
        Done!

        ./runs/water_relax/sim_water_relax/sim.p
          setup:      False -> True (and adding timestamp)
          sent_files: False -> True (and adding timestamp)
          submitted:  False -> True (and adding timestamp)
        ./runs/water_scf/sim_water_scf/sim.p
          setup:      False -> True (and adding timestamp)
          sent_files: False -> True (and adding timestamp)
          submitted:  False -> True (and adding timestamp)
        Changes completed.

.. _nxs-sim-unset:

``unset``
"""""""""

Set the specified simulation status flags to ``False``. The opposite of ``set``

.. dropdown:: Example
    :color: info
    :icon: code-square

    .. code-block:: bash

        > nxs-sim unset -v setup sent_files submitted runs/water_*/sim_*/sim.p
        Loading sim images:
          ./runs/water_relax/sim_water_relax/sim.p
          ./runs/water_scf/sim_water_scf/sim.p
        Done!

        ./runs/water_relax/sim_water_relax/sim.p
          setup:      True -> False (and removing timestamp)
          sent_files: True -> False (and removing timestamp)
          submitted:  True -> False (also setting sim.process_id to None and removing timestamp)
        ./runs/water_scf/sim_water_scf/sim.p
          setup:      True -> False (and removing timestamp)
          sent_files: True -> False (and removing timestamp)
          submitted:  True -> False (also setting sim.process_id to None and removing timestamp)
        Changes completed.

.. _nxs-sim-backup:

``backup``
""""""""""

Make a backup of the specified simulation image file at ``sim_backup.p``.

.. dropdown:: Example
    :color: info
    :icon: code-square

    .. code-block:: bash

        > nxs-sim backup -v runs/water_*/sim_*/sim.p
        Loading sim images:
          ./runs/water_relax/sim_water_relax/sim.p
          ./runs/water_scf/sim_water_scf/sim.p
        Done!

        Creating backup of ./runs/water_relax/sim_water_relax/sim.p
        Creating backup of ./runs/water_scf/sim_water_scf/sim.p
        > tree .
        .
        └── runs
            ├── water_relax
            │   └── sim_water_relax
            │       ├── backup_sim.p
            │       └── sim.p
            └── water_scf
                └── sim_water_scf
                    ├── backup_sim.p
                    └── sim.p

        6 directories, 4 files

.. _nxs-sim-restore:

``restore``
"""""""""""

Take a backup of the specified simulation image file at ``sim_backup.p``
and copy it back to ``sim.p``.

.. dropdown:: Example
    :color: info
    :icon: code-square

    .. code-block:: bash

        > tree .
        .
        └── runs
            ├── water_relax
            │   └── sim_water_relax
            │       ├── backup_sim.p
            │       └── sim.p
            └── water_scf
                └── sim_water_scf
                    ├── backup_sim.p
                    └── sim.p

        6 directories, 4 files
        > nxs-sim restore -v runs/water_*/sim_*/sim.p
        Loading sim images:
          ./runs/water_relax/sim_water_relax/sim.p
          ./runs/water_scf/sim_water_scf/sim.p
        Done!

        Restoring backup of ./runs/water_relax/sim_water_relax/sim.p
        Restoring backup of ./runs/water_scf/sim_water_scf/sim.p
