.. _input-overview:

Input file overview
===================

This chapter introduces XML as it is used in the QMCPACK input file.  The focus is on the XML file format itself and the general structure of the input file rather than an exhaustive discussion of all keywords and structure elements.

QMCPACK uses XML to represent structured data in its input file.  Instead of text blocks like

::

  begin project
    id     = vmc
    series = 0
  end project

  begin vmc
    move     = pbyp
    blocks   = 200
    steps    =  10
    timestep = 0.4
  end vmc

QMCPACK input looks like

.. code-block:: xml

  <project id="vmc" series="0">
  </project>

  <qmc method="vmc" move="pbyp">
     <parameter name="blocks"  >  200 </parameter>
     <parameter name="steps"   >   10 </parameter>
     <parameter name="timestep">  0.4 </parameter>
  </qmc>

XML elements start with ``<element_name>``, end with ``</element_name>}``, and can be nested within each other to denote substructure (the trial wavefunction is composed of a Slater determinant and a Jastrow factor, which are each further composed of :math:`...`).  ``id`` and ``series`` are attributes of the ``<project/>`` element.  XML attributes are generally used to represent simple values, like names, integers, or real values.  Similar functionality is also commonly provided by ``<parameter/>`` elements like those previously shown.

The overall structure of the input file reflects different aspects of the QMC simulation: the simulation cell, particles, trial wavefunction, Hamiltonian, and QMC run parameters.  A condensed version of the actual input file is shown as follows:

.. code-block:: xml

  <?xml version="1.0"?>
  <simulation>

  <project id="my_vmc" series="0">
    <!-- ... -->
  </project>

  <qmcsystem>

    <simulationcell>
      <!-- ... -->
    </simulationcell>

    <particleset name="e">
      <!-- ... -->
    </particleset>

    <particleset name="ion0">
      <!-- ... -->
    </particleset>

    <wavefunction name="psi0">
      <!-- Additional attributes and elements omitted. -->
      <determinantset>
        <slaterdeterminant>
          <!-- ... -->
        </slaterdeterminant>
      </determinantset>
      <jastrow type="One-Body">
        <!-- ... -->
      </jastrow>
      <jastrow type="Two-Body">
        <!-- ... -->
      </jastrow>
    </wavefunction>

    <hamiltonian name="h0">
      <!-- Additional attributes omitted. -->
      <pairpot type="coulomb" name="ElecElec"/>
      <pairpot type="coulomb" name="IonIon"/>
      <pairpot type="pseudo" name="PseudoPot">
        <!-- ... -->
      </pairpot>
    </hamiltonian>

   </qmcsystem>

   <qmc method="vmc" move="pbyp">
     <parameter name="warmupSteps">   20 </parameter>
     <parameter name="blocks"     >  200 </parameter>
     <parameter name="steps"      >   10 </parameter>
     <parameter name="timestep"   >  0.4 </parameter>
   </qmc>

  </simulation>

This simplified schematic omits attributes and elements for details such as the axes of the simulation cell, the number of up and down electrons, positions of atomic species, external orbital files, starting Jastrow parameters, and external pseudopotential files.

Project
-------

The ``<project>`` tag uses the ``id`` and ``series`` attributes.
The value of ``id`` is the first part of the prefix for output file names. Common choices include the name of the material, molecule, or science project.

Output file names also contain the series number, starting at the value given by the
``series`` tag.  After every ``<qmc>`` section, the series value will increment, giving each section a unique prefix.

For the input file shown previously, the output files will start with ``vmc.s000``, for example, ``vmc.s000.scalar.dat``.
If there were another ``<qmc>`` section in the input file, the corresponding output files would use the prefix ``vmc.s001``.

The ``<project>`` tag accepts additional control parameters (using the ``<parameter/>`` tag) that can set time limits, specify the driver version, and select the global floating-point precision.

Time limits
~~~~~~~~~~~
Drivers check against the project-level ``max_seconds`` parameter (default: 360,000 seconds, or 100 hours) and make efforts to stop execution cleanly at the end of a block before reaching the maximum time:

.. code-block:: xml

  <project id="my_vmc" series="0">
    <parameter name="max_seconds"> 3600 </parameter>
  </project>

Input ``<loop>`` elements also honor the ``max_seconds`` parameter in ``<project>``. Before starting a new iteration, QMCPACK checks
the time remaining since application startup against the average walltime of completed iterations of that loop. The estimate
includes a 10% margin and 30 seconds for shutdown. If there is insufficient time, QMCPACK reports the reason and finalizes without
running the next iteration or any later QMC sections.

In addition, a file named by the project ``id`` plus ``.STOP``, in this case ``my_vmc.STOP``, stops QMCPACK execution on the fly cleanly at the end of the current block once being found in the working directory. The file is automatically deleted upon detection so it does not interfere with restarted simulations.


.. _driver-version-parameter:

Driver version
~~~~~~~~~~~~~~
The ``driver_version`` parameter selects between the current performance-portable batched drivers and the previous drivers (now referred to as the 'legacy drivers').
The values for this parameter are ``legacy`` or ``batch`` (alternately, ``batched``). The default for this parameter is ``batch``. Note that wavefunction optimization is only supported by the batched driver.


.. _precision-parameter:

Global precision
~~~~~~~~~~~~~~~~
The ``precision`` parameter sets the default runtime floating-point precision for all components that support precision selection (B-spline SPOs, Slater determinants, B-spline Jastrow factors, and periodic AA Coulomb offload).
Valid values are ``fp64`` and ``fp32``:

.. code-block:: xml

  <project id="my_vmc" series="0">
    <parameter name="precision">fp32</parameter>
  </project>

In full-precision builds (``QMC_MIXED_PRECISION=OFF``), the default is ``fp64``; setting ``fp32`` enables single-precision evaluation across supported features without needing a separate mixed-precision build.
A local ``precision`` attribute on an individual XML element (e.g., ``<slaterdeterminant precision="fp64">``) overrides this global setting.
In mixed-precision builds (``QMC_MIXED_PRECISION=ON``), the default is ``fp32`` and any ``fp64`` request is overridden to ``fp32``.


Random number initialization
----------------------------

The random number generator state is initialized from the ``random`` element using the ``seed`` attribute:

.. code-block:: xml

  <random seed="1000"/>

If the random element is not present, or the seed value is negative, the seed will be generated from the current time.

To initialize the many independent random number generators (one per thread and MPI process), the seed value is used (modulo 1024) as a starting index into a list of prime numbers.
Entries in this offset list of prime numbers are then used as the seed for the random generator on each thread and process.

If checkpointing is enabled, the random number state is written to an HDF file whenever checkpoint files are written (suffix: ``.random.h5``).
This file will be read if the ``mcwalkerset`` tag is present to perform a restart.
For more information, see the ``checkpoint`` element in the QMC methods :ref:`qmcmethods` and :ref:`checkpoint-files` on checkpoint and restart files.
