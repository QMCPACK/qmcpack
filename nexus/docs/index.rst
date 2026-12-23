.. NEXUS documentation documentation master file, created by
   sphinx-quickstart on Mon Jul 13 18:25:36 2020.
   You can adapt this file completely to your liking, but it should at least
   contain the root `toctree` directive.

:html_theme.sidebar_secondary.remove:

####################
The Nexus User Guide
####################

:Release: |release|
:Date: |today|

**Helpful Links**:
`GitHub <https://github.com/QMCPACK/qmcpack>`_ |
`Report an Issue <https://github.com/QMCPACK/qmcpack/issues>`_

Nexus is a Python package for orchestrating workflows of atomistic and quantum-mechanical calculations on local workstations through
to leadership-class supercomputers, and analyzing the results. It supports both periodic solid-state and molecular systems, with
particular emphasis on quantum Monte Carlo (QMC) calculations and QMCPACK. Workflows based solely on quantum chemical methods
(PySCF, GAMESS, Quantum Package) or density functional theory (Quantum ESPRESSO, RMG, VASP) are also fully supported. Nexus
differentiates itself by supporting arbitrary combinations of methods and codes, ease of use, and by its lightweight nature and
minimal dependencies.

.. toctree::
   :hidden:

   user_guide/index
   api_docs/index
   extra_reading/index
   code-style


.. grid:: 2
    :gutter: 2 3 4 4

    .. grid-item-card::
        :text-align: center

        .. card-header::

            **Getting Started**

        New user guide for Nexus

        .. card-footer::

            .. button-ref:: user_guide/index
                :ref-type: doc
                :expand:
                :color: secondary
                :click-parent:

                To the User Guide

    .. grid-item-card::
        :text-align: center

        .. card-header::

            **API Documentation**

        API Documentation for Nexus

        .. card-footer::

            .. button-ref:: api_docs/index
                :ref-type: doc
                :expand:
                :color: secondary
                :click-parent:

                To the API Docs


.. grid:: 2
    :gutter: 2 3 4 4

    .. grid-item-card::
        :text-align: center

        .. card-header::

            **Extra Reading**

        Recommended reading for those who are new to Python or QMC practice.

        .. card-footer::

            .. button-ref:: extra_reading/index
                :ref-type: doc
                :expand:
                :color: secondary
                :click-parent:

                To the Extra Reading

    .. grid-item-card::
        :text-align: center

        .. card-header::

            **Contributing to Nexus**

        Guidelines for those who wish to contribute to Nexus

        .. card-footer::

            .. button-ref:: code-style
                :ref-type: doc
                :expand:
                :color: secondary
                :click-parent:

                To the Contributor Guide


Supported Code APIs
===================

.. card::
    :margin: 3

    .. button-ref:: qmcpack-api
        :ref-type: ref
        :color: primary
        :expand:
        :click-parent:

        QMCPACK

.. grid:: 2
    :gutter: 1

    .. grid-item::

        .. grid:: 1 1 1 1
            :gutter: 3

            .. grid-item-card:: 

                .. button-ref:: espresso-api
                    :ref-type: ref
                    :color: primary
                    :expand:
                    :click-parent:

                    Quantum ESPRESSO

            .. grid-item-card:: 

                .. button-ref:: vasp-api
                    :ref-type: ref
                    :color: primary
                    :expand:
                    :click-parent:

                    VASP

            .. grid-item-card:: 

                .. button-ref:: quantum_package-api
                    :ref-type: ref
                    :color: primary
                    :expand:
                    :click-parent:

                    Quantum Package

    .. grid-item::

        .. grid:: 1 1 1 1
            :gutter: 3

            .. grid-item-card:: 

                .. button-ref:: pyscf-api
                    :ref-type: ref
                    :color: primary
                    :expand:
                    :click-parent:

                    PySCF

            .. grid-item-card:: 

                .. button-ref:: gamess-api
                    :ref-type: ref
                    :color: primary
                    :expand:
                    :click-parent:

                    GAMESS

            .. grid-item-card:: 
                
                .. button-ref:: rmg-api
                    :ref-type: ref
                    :color: primary
                    :expand:
                    :click-parent:

                    RMG

.. `homepage <https://qmcpack.org/>`__
.. `homepage <https://www.quantum-espresso.org/>`__
.. `homepage <https://pyscf.org/>`__
.. `homepage <https://www.vasp.at/>`__
.. `homepage <https://www.msg.chem.iastate.edu/gamess/documentation.html>`__
.. `homepage <https://quantumpackage.github.io/qp2/>`__
.. `homepage <http://www.rmgdft.org/>`__