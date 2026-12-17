.. _getting_started:


***************
Getting Started
***************

MICA2 can be used in two ways:

* The executable binary ``mica2``, which is configured through a parameter file;
* The Python package ``pymica``, which is configured through the ``setup()``
  method of a model object.

Both versions share the same C core and therefore produce the same output files.
This page covers the installation, the running of both versions, the input data
format, the output files, and the auxiliary plotting scripts. See
:ref:`python_label` for a Python walk-through and :ref:`api` for the
reference of the Python interface.

.. _installing-docdir:

Third-party package dependence
===============================

  * **MPICH** --- an MPI implementation library, available at http://www-unix.mcs.anl.gov/mpi/mpich. 
    
    Note that in some cases, the package **hwloc** is not automatically installed when installing mpich. One needs to install it 
    and its development package **hwloc-devel** to use mpi.

    There is another popular MPI library `OpenMPI <https://www.open-mpi.org/>`_. If one sticks to OpenMPI, make sure to use the same 
    MPI library between compiling and running MICA.

  * **GSL** --- the GNU Scientific Library, downloaded at http://www.gnu.org/software/gsl

  * **LAPACKE** --- the C-interface of LAPACK, downloaded at http://www.netlib.org/lapack/

  * **OpenBLAS** --- the optimized BLAS library, downloaded at https://www.openblas.net/

  * **CMake** --- the compilation tool, downloaded at https://cmake.org/download/

Note that one does not need to compile the above packages from the source code. Using package managers will be more convenient.

- On Linux system, there are package managers that can install the above libraries conveniently. 
  If so, use them, e.g., for Fedora/Redhat distribution 

  .. code-block:: bash 

    dnf install mpich mpich-devel hwloc hwloc-devel gsl gsl-devel lapack lapack-devel openblas-devel

  and for Debian/Ubuntu distribution

  .. code-block:: bash

    sudo apt install mpich libmpich-dev libhwloc-dev libgsl-dev liblapack-dev liblapacke-dev libopenblas-dev pkg-config

  In this case, the libraries usually are installed in the standard environment path. Otherwise, if any of the above 
  libraries is not installed in standard locations in your system, the compiling configurations below may need slight adjustments.

- On MacOS, one can use `homebrew <https://brew.sh>`_ package manager to install the required packages

  .. code-block:: bash 
    
    brew install mpich hwloc gsl lapack openblas

  To make lapack and hwloc findable by pkgconfig, export the paths of ``lapack.pc`` and ``hwloc.pc`` to the 
  environment ``PKG_CONFIG_PATH``. For example, if lapack is installed at ``/opt/homebrew/opt/lapack`` and 
  hwloc is installed at ``/opt/homebrew/opt/hwloc``, then execute the commands

  .. code-block:: bash

    export PKG_CONFIG_PATH=/opt/homebrew/opt/lapack/lib/pkgconfig:$PKG_CONFIG_PATH
    export PKG_CONFIG_PATH=/opt/homebrew/opt/hwloc/lib/pkgconfig:$PKG_CONFIG_PATH
  
  or put the above commands into ``.bashrc``. If the above commands do not work, one can also add the paths to 
  the environments ``LDFLAGS`` and ``CFLAGS`` in the terminal 

  .. code-block:: bash 
    
    export LDFLAGS=-L/opt/homebrew/opt/lapack/lib:$LDFLAGS
    export CPPFLAGS=-I/opt/homebrew/opt/lapack/include:$CPPFLAGS
    
    export LDFLAGS=-L/opt/homebrew/opt/hwloc/lib:$LDFLAGS
    export CPPFLAGS=-I/opt/homebrew/opt/hwloc/include:$CPPFLAGS

For Intel CPUs, the Intel OneAPI MKL library provides optimized interfaces to LAPACKE and BLAS libraries. Using MKL library can improve
the running speed and it is therefore highly recommended. MICA automatically checks the system environment variable ``MKLROOT`` to 
determine whether MKL library has been installed. If yes, MICA will by default use the interfaces of the MKL library; if not, the original 
LAPACKE and BLAS libraries will be used. See :ref:`oneapi-installation` or the official documentation 
`Intel OneAPI MKL <https://www.intel.com/content/www/us/en/docs/onemkl/get-started-guide/2025-0/overview.html>`_
for the installation. Please keep in mind that one needs to source the MKL's variable in ``bashrc``, 
so as to let it be callable from MICA.

For the Python version ``pymica``, the following Python packages are additionally required and can be installed with ``pip``:

  * ``cython`` --- compiles the extension module;
  * ``numpy`` and ``mpi4py`` --- required at run time;
  * ``pkgconfig`` --- used by ``setup.py`` to locate MPI, GSL, LAPACKE and OpenBLAS, so that the ``.pc`` files of these libraries must be found by ``pkg-config``;
  * ``matplotlib`` (and ``pandas`` for loading the posterior sample) --- required by the plotting and post-processing utilities.

Compiling
=============================

Executable Binary Version: ``mica2``
------------------------------------

Edit CMake compiling configurations to be consistent with your system if necessary, using the command

.. code-block:: bash

  ccmake .

This opens a curses-based interface of CMake where the configurations can be edited. **If this is your first installation, 
the interface might be empty:** type ``c`` to do the initial configuring. After the configuration is done, press ``g`` to 
generate the makefiles and exit. Please refer to 
`CMake <https://cmake.org/cmake/help/book/mastering-cmake/index.html>`_ for more details about the usage of the CMake interface.

After this step, compile the package with the command

.. code-block:: bash

   make

This creates an executable file ``mica2``. On a multi-core machine, use ``make -j`` to speed up the compilation.

If your system does not have the latest CMake, you can use the Makefile provided in the package to do compiling. 
First edit the configurations in ``Makefile_old`` to be consistent with your system's setting, and then execute 
the command 

.. code-block:: bash

   make -f Makefile_old


Python Callable Version: ``pymica``
-----------------------------------

The Python package `mpi4py <https://pypi.org/project/mpi4py/>`_ is required. Install it using ``pip``

.. code-block:: bash 

  python -m pip install mpi4py

Note that ``pip`` keeps previously built wheel files on its cache for future reuse. 
If you want to reinstall the mpi4py package using a different or updated MPI implementation, 
you have to either first remove the cached wheel file with

.. code-block:: bash 
  
  python -m pip cache remove mpi4py

or ask ``pip`` to disable the cache:

.. code-block:: bash 
  
  python -m pip install --no-cache-dir mpi4py

Now install the build dependencies and MICA itself with the commands

.. code-block:: bash 

  python -m pip install cython numpy pkgconfig matplotlib pandas

  # build and install the extension module
  python -m pip install . 
  # or, equivalently
  python setup.py install --user

This generates a Python package ``pymica`` and installs it to the user's Python package sites. 
The extension module is compiled with the C compiler defined by the environment variable ``CC``. 
If ``CC`` is not set, ``mpicc`` is used by default, and the MPI, GSL, LAPACKE and OpenBLAS libraries 
are located through ``pkg-config``. If any of them is installed outside the default search path, set 
``PKG_CONFIG_PATH`` accordingly (see above).

In the folder ``tests/python``, the Python script ``example.py`` shows how to use ``pymica``.

Running with Binary Version
=============================

First create two subdirectories ``data/`` and ``param`` in the current working directory. All the output files will be placed 
into ``data/``. The subdirectory ``param`` is used to place options for CDNest. ``mica2`` terminates with an error message 
if either of the two directories is missing.

To run the package in a parallel computer/cluster, use the following command, e.g.: 

.. code-block:: bash

   mpiexec -n 6 ./mica2 param/param  # here use 6 cores, change it to the numbers you want

where ``param`` is the parameter file, stored in the directory ``param/``.
This will also generate CDNest option files ``OPTIONSCON`` and ``OPTIONS1D`` in the subdirectory ``param/``.

The full calling sequence is 

.. code-block:: bash

   mpiexec -n <ncpus> ./mica2 [options] PARAMFILE [OPTIONS1D] [OPTIONSCON]

where the two optional files ``OPTIONS1D`` and ``OPTIONSCON`` are the CDNest option files for the time-delay 
analysis and for the continuum reconstruction, respectively. The available options are:

.. list-table::
   :header-rows: 1
   :widths: 18 82

   * - Option
     - Description
   * - (none)
     - Full run: reconstruct the continuum, measure the time delays, and post-process the results.
   * - ``-p``
     - Post-processing only. The posterior sample and the reconstructed light curves are regenerated 
       from an existing run, without running the sampler again. The continuum stage is skipped as well.
   * - ``-d``
     - The same as ``-p``, and in addition the line light curves are decomposed into the individual 
       transfer-function components, which produces ``data/pline.txt_xx_compyy``.
   * - ``-r``
     - Resume from a previous run. See :doc:`resume` for the preparation of the snapshot files.
   * - ``-n``
     - Write the list of parameters and their prior ranges to ``data/para_names.txt_xx`` and exit.
       Use this option if one needs to know the meaning and the order of the parameters in the posterior sample.
   * - ``-s``
     - Only calculate the posterior sample, and skip the reconstruction of the light curves.
   * - ``-l PRIORFILE``
     - Load parameter prior ranges from ``PRIORFILE``. See :ref:`para_prior_label` for the format of this file.
   * - ``-v``
     - Print the version and exit.
   * - ``-e``
     - Developer option: write the covariance functions of the model into ``data/`` for validation.

If the results are not as good as expected, one may want to modify options for Markov-chain Monte Carlo sampling.
There are two ways. The first way is directly editing the parameter file (such as ``param/param`` in the above; see below).
The second way is editing the above generated option file ``OPTIONS1D`` and transfer it to ``mica2`` in the command line as

.. code-block:: bash

  mpiexec -n 6 ./mica2 param/param param/OPTIONS1D # here use 6 cores, change it to the numbers you want

where ``OPTIONS1D`` is an options file stored in the directory ``param/``, 
see :ref:`cdnest_label` for the detail. Note that the CDNest option files are only created when they are 
not supplied on the command line.

Parameter File
=============================

A typical parameter file looks like::

  #
  # lines starting with "#" are regarded as comments and are neglected
  # if want to turn on the line, remove the beginning "#"
  # note that some options are optional
  
  #==============================================================
  
  FileDir                   ./
  DataFile                  data/IRAS_year5.txt

  TypeModel                 0                # 0: general model
                                             # 1: pmap, photometric RM
                                             # 2: vmap, use a virtual driving light curve
                                             # 3: mmap, mixture of TF types
                                             # 4: nmap, null model 
                                             # default: 0

  TypeTF                    0                # 0: Gaussian
                                             # 1: Top-hat
                                             # 2: Gamma function (k=2)
                                             # 3: Exponential
                                             # default: 0
  
  StrTypeTFMix              30               # string for the TF types of mixture mode (mmap)
                                             # e.g., "02": gaussian-gamma; "20": gamma-gaussian
                                             # valid if TypeModel == 3 (mmap), which requires
                                             # at least two digits in a range of 0-3

  MaxNumberSaves            1000             # number of MCMC sampling steps
                                             # default: 2000

  FlagUniformVarParams      0                # whether each dataset has the same variability parameters
                                             # default: 0

  FlagUniformTranFuns       0                # whether each dataset has the same line parameters.
                                             # 0: no; 1: yes, share all TF parameters;
                                             # 2: share only the lag and the width, but not the amplitude.
                                             # note that different lines have different parameters.
                                             # valid only if TypeModel == 0
                                             # default: 0

  FlagLongtermTrend         0                # Longterm trend in light curves, use a polynomial to fit 
                                             # input the order of the polynomial, e.g.,
                                             # 0, constant  (default)
                                             # 1, linear line 
                                             # 2, conic line
                                             # Use the default if you do not know this.

  LagLimitLow               0.0              # lower limit of the range of time lag to be explored
  LagLimitUpp               300.0            # upper limit of the range of time lag to be explored
                                             # if negative, MICA sets it to half of the
                                             # maximum time span of the data

  #WidthLimitLow            1.0              # lower and upper limit of lag width
  #WidthLimitUpp            50.0             # by default, MICA determines the limits automatically.
                                             # if unsatisfactory, turn on these options.

  FlagLagPositivity         0                # whether force Gaussians overall located at non-negative lags
                                             # 0: no;  1: yes
                                             # requires LagLimitLow >= 0 and TypeTF <= 1
                                             # default: 0

  FlagNegativeResp          1                # whether turn on negative response
                                             # 0, no; 1, yes
                                             # valid only if TypeModel == 0
                                             # default: 0

  NumCompLow                2                # lower limit of number of Gaussians/tophats
  NumCompUpp                2                # upper limit of number of Gaussians/tophats
                                             # default: 1, 1

  FlagDrvLCSysErr           0                # 0, not include systematic error of driving light curve; 1, include
  FlagRespLCSysErr          0                # 0, not include systematic error of response light curve; 1, include
                                             # default: 0, 0
  
  NumPointRec              200               # number of points in reconstruction for each light curve
                                             # note: a too large number causes very slow reconstruction
                                             # default: 200
  
  TimeRecLowExt            0                 # extend time range of reconstruction
  TimeRecUppExt            0                 # if denote the original time range as [t1, t2]
                                             # then the options lead to [t1+TimeRecLowExt, t2+TimeRecUppExt]
                                             # default: 0, 0
  
  #StrWidthPrior           [1:10:5:20]       # width priors if the default priors not good enough
                                             # format: [width1_1:width1_2:width2_1:width2_2...]
                                             # "WidthLimitLow" and "WidthLimitUpp" no longer applicable 
                                             # default: None

  TypeLagPrior              1                # type of lag prior for each Gaussians/tophats.
                                             # default: 0
                                             # 0,  limit0 < lag0 < lag1 < lag2 <... < limit1
                                             #
                                             # 1,  limit0 + 0*width < lag0 < limit0 + 1*width
                                             #     limit0 + 1*width < lag1 < limit0 + 2*width
                                             #     ...
                                             #     width = (limit1 - limit0)/num_comp
                                             #
                                             # 2,  lags fixed at specific values, no limit on Gaussian sigma/tophat width
                                             #     lag0 = limit0 + 0*dlag
                                             #     lag1 = limit0 + 1*dlag
                                             #     ...
                                             #     dlag = (limit1 - limit0)/(num_comp-1)
                                             #     
                                             # 3,  lags fixed at specific values
                                             #     Gaussian sigma ranges at (dlag/2, dlag), tophat width=dlag/2
                                             #     lag0 = limit0 + 0*dlag
                                             #     lag1 = limit0 + 1*dlag
                                             #     ...
                                             #     dlag = (limit1 - limit0)/(num_comp-1)
                                             #     better to set a large number of components
                                             #
                                             # 4,  user specified with "StrLagPrior"
                                             # see the documentation for the types of lag priors

  StrLagPrior             [0:10:10:50]       # valid if TypeLagPrior==4
                                             # format: [lag1_1:lag1_2:lag2_1:lag2_2...]
                                             # "LagLimitLow" and "LagLimitUpp" no longer applicable
                                             # mandatory for pmap mode

  StrRatioPrior           [1.0e-3:1.0]       # the response ratio of 2nd to 1st component
                                             # valid if TypeModel == 1 (pmap)
                                             # format: [ratio_1:ratio_2]
                                             # default: [1.0e-3:1.0]
  
  FlagGap                 0                  # whether include seasonal gap
                                             # 0: no; 1: yes.
                                             # default: 0

  #StrGapPrior            [182.6:140.0]      # gap priors if the default priors are not good enough
                                             # valid when FlagGap == 1
                                             # format: [gap_center_set1:gap_width_set1:gap_center_set2:gap_width_set2...]
                                             # gap_center_set1: gap center for 1st dataset (+n*year will also be included)
                                             # gap_width_set1:  gap width for 1st dataset
                                             # default: None
  #==================================================================
  # options for cdnest sampling
  # use the default values or do not turn them on IF NOT familiar with them
  
  # PTol                     0.1             # likelihood tolerance in loge
  # NumberParticles          1               # number of particles
  # NewLevelIntervalFactor   2               # new level interval
  # SaveIntervalFactor       2               # particular saving interval
  # ThreadStepsFactor        10              # thread steps before communications between cores
  # MaxNumberLevels          0               # maximum number of levels; unlimited for 0
  # BacktrackingLength       10.0            # backforward tracking length (lambda)
  # StrengthEqualPush        100.0           # strength to force equal push (beta)
  
  #===================================================================

see :ref:`cdnest_label` for the detail of CDNest options. The physical meaning
of the transfer-function and prior related options is discussed in :doc:`tf`,
:doc:`prior`, :doc:`detrend`, :doc:`gap`, :ref:`nega_resp_label`,
:ref:`prm_label` and :ref:`vrm_label`. The Python version writes a complete
parameter file to ``param/param_input`` after ``setup()``, which can be used
as a starting point.

Consistency checks and automatic adjustments
--------------------------------------------

``mica2`` validates the parameter file and aborts with an error message if an option is inconsistent. In addition, 
some options are adjusted automatically:

  * ``TypeLagPrior = 0`` is forced when ``NumCompUpp = 1``, since the ordering of the lags is meaningless for a single component.
  * ``TypeLagPrior = 2`` or ``3`` requires at least three components.
  * ``FlagNegativeResp = 1`` is only allowed for ``TypeModel = 0``, and it switches ``TypeLagPrior`` from 0 to 1 if necessary.
  * ``FlagLagPositivity = 1`` requires ``LagLimitLow >= 0`` and is refused for gamma and exponential transfer functions; 
    in these two cases set ``LagLimitLow > 0`` instead.
  * ``FlagUniformTranFuns`` other than 0 is only allowed for ``TypeModel = 0``.
  * Negative ``LagLimitUpp`` is replaced by half of the maximum time span of the input data.
  * ``TypeModel = 1`` (pmap) requires at least two components and a valid ``StrLagPrior``.
  * ``TypeModel = 2`` (vmap) requires zero continuum points in every dataset (see `Data Format`_).
  * ``TypeModel = 3`` (mmap) requires ``StrTypeTFMix`` with at least two digits in a range of 0-3.
  * ``TypeModel = 4`` (nmap) ignores the options related to the transfer function; all light curves in the data file 
    are treated as continuum light curves.

Running with Python Version
=============================
In Python environment, import MICA and other necessary packages as 

.. code-block:: python

  from mpi4py import MPI
  import numpy as np
  import matplotlib.pyplot as plt
  import pymica

Then initialize MPI environment as 

.. code-block:: python

  # initiate MPI
  comm = MPI.COMM_WORLD
  rank = comm.Get_rank()

Unlike the binary version, ``pymica`` creates the subdirectories ``data/`` and ``param/`` 
automatically in the current working directory.

There are five model classes, corresponding to ``TypeModel`` 0 to 4:

  * ``pymica.gmodel()`` --- general model, one driving continuum light curve and one or more line light curves;
  * ``pymica.pmap()`` --- photometric reverberation mapping with two photometric light curves;
  * ``pymica.vmap()`` --- reverberation mapping with a virtual driving light curve;
  * ``pymica.mmap()`` --- mixture of transfer-function types;
  * ``pymica.nmap()`` --- null model, used to test the significance of the reverberation signal.

If one did not create the formatted data file (see below), one could directly load the light curves 
and feed them to MICA as  

.. code-block:: python

  if rank == 0:
    con = np.loadtxt("cont.txt")
    line= np.loadtxt("line.txt")

    # make a data dict 
    data_input = {"set1":[con, line]}

    # if multiple datasets, e.g., 
    #data_input = {"set1":[con1, line1], "set2":[con2, line2]}

    # if a dataset has multiple lines, e.g.,
    #data_input = {"set1":[con, line1, line2]}

    # for vmap, the virtual light curve is an empty array, e.g.,
    #data_input = {"set1":[np.empty(0), lc1, lc2]}

    # for nmap, the response light curve is absent, e.g.,
    #data_input = {"set1":[con, None]}
  else:
    data_input = None 

  data_input = comm.bcast(data_input, root=0)

  #create a model
  #there are two ways
  #1) one way from the param file

  #model = pymica.gmodel(param_file="param/param_input")

  #2) the other way is through the setup function
  
  # type: gmodel(), pmap(), vmap(), mmap(), nmap()
  model = pymica.gmodel()

  # type: gaussian, tophat, gamma, exp
  model.setup(data=data_input, type_tf='gaussian', lag_limit=[0, 100], number_component=[1, 1], max_num_saves=2000)

If one already has created the formatted data file (see below), one can directly input the file name as 

.. code-block:: python

  model.setup(data_file="file_name", type_tf='gaussian', lag_limit=[0, 100], number_component=[1, 1], max_num_saves=2000)

The full arguments of the ``setup`` function of the general model look like

.. code-block:: python

  model.setup(data_file=None, data=None,
              type_tf='gaussian', max_num_saves=2000, 
              flag_uniform_var_params=False, flag_uniform_tranfuns=False,
              flag_trend=0, flag_lag_posivity=False, flag_negative_resp=False,
              lag_limit=[0, 100], number_component=[1, 1],
              width_limit=None, type_lag_prior=0, lag_prior=None,
              width_prior=None, flag_gap=False, gap_prior=None,
              flag_drvlc_sys_err=False, flag_resplc_sys_err=False,
              nd_rec=200, trec_ext=[0, 0],
              num_particles=1, thread_steps_factor=1, 
              new_level_interval_factor=1, save_interval_factor=1,
              lam=10, beta=100, ptol=0.1, 
              max_num_levels=0)

The meaning of these arguments is the same as in the binary version (see `Parameter File`_), and most of them 
are optional and need not be specified. The arguments of the other model classes are listed in :ref:`api`.

After the above initialization, execute the following steps 

.. code-block:: python
  
  #run mica
  model.run()

  #posterior run, only re-generate posterior samples, do not run MCMC
  # model.post_run()

  #do decomposition for the cases of multiple components 
  # model.decompose()

  # plot results
  if rank == 0:
    
    # plot results, doshow controls whether showing the results on screen
    model.plot_results(doshow=True, tf_lag_range=None, hist_lag_range=None, show_pmax=True) 
    model.post_process()  # generate plots for the properties of MCMC sampling 

    # get the full sample 
    # sample is a list, each element contains an array of posterior samples
    # sample[0] is for the case of number_component[0]
    # sample[1] is for the case of number_component[1] 
    # ...
    sample = model.get_posterior_sample()

To resume from a previous run, first call ``model.prepare()`` to copy the saved snapshots and then 
``model.restart()``; see :doc:`resume` and :ref:`api`.

See :ref:`python_label` and :ref:`api` for a detailed guideline of the Python interface.

Data Format
==============================

``mica2`` reads data files with a format as::

  # 1
  # 171:269
  56690.6100           3.4270          0.0640     % continuum, 171 points
  56691.5400           3.5450          0.0650
  ...
  56864.8600           4.3310          0.0740
  56865.9200           4.7080          0.0780

  56698.3570           2.1900          0.0560     % line, 269 points
  56699.5590           2.2000          0.0580
  ...
  56830.1490           2.3000          0.0650
  56830.4200           2.2900          0.0660

The first line starting with "#" specifies the number of datasets. Here one dataset contains one continuum light curve (the driving source) and several line light curves (at least one). The second line starting with "#" specifies the numbers of points in light curves of continuum and lines, which are separated by ":". 

The next follows data of light curves, going by datasets. For each dataset, the first block is continuum light curve and then line light curves successively. In each data block, the three columns are time, flux, and error, respectively. **Blocks/datasets are separated by a blank line.**

In the above example, there is one dataset and it contains 171 points in continuum light curve and 269 points in one line light curve. If your data have 2 datasets, the first dataset has 2 line light curves while the second dataset has one light curve, the data file should be formatted as::
  
  # 2
  # 171:130:90
  # 150:122
  56690.6100           3.4270          0.0640     % continuum of 1st dataset, 171 points
  56691.5400           3.5450          0.0650
  ...
  56864.8600           4.3310          0.0740
  56865.9200           4.7080          0.0780

  56698.3570           2.1900          0.0560     % 1st line of 1st dataset, 130 points
  56699.5590           2.2000          0.0580
  ...
  56830.1490           2.3000          0.0650
  56830.4200           2.2900          0.0660

  56698.3570           2.1900          0.0560     % 2nd line of 1st dataset, 90 points
  56699.5590           2.2000          0.0580
  ...
  56830.1490           2.3000          0.0650
  56830.4200           2.2900          0.0660

  56690.6100           3.4270          0.0640     % continuum of 2nd dataset, 150 points
  56691.5400           3.5450          0.0650
  ...
  56864.8600           4.3310          0.0740
  56865.9200           4.7080          0.0780

  56698.3570           2.1900          0.0560     % line of 2nd dataset, 122 points
  56699.5590           2.2000          0.0580
  ...
  56830.1490           2.3000          0.0650
  56830.4200           2.2900          0.0660

As you can see, the numbers of lines in each dataset do not need to be the same.

Special cases
-------------

The data format of the three special modes differs slightly from the one above.

**Photometric RM** (``TypeModel = 1``, pmap). Each dataset contains two photometric light curves, 
the first one being the driving band that is assumed to be free of line emission. For example, 
``# 85:42`` means 85 points in the driving band and 42 points in the second band.

**Virtual RM** (``TypeModel = 2``, vmap). There is no driving light curve, so the number of continuum 
points must be zero and only line light curves are given::

  # 1
  # 0:85:42

**Null model** (``TypeModel = 4``, nmap). Every light curve in the data file is treated as a continuum 
light curve, and each light curve becomes one dataset, so a header like ``# 85:42`` produces two 
continuum datasets with 85 and 42 points, respectively. In addition, if a line light curve is declared 
with zero points, MICA2 automatically switches to this null model.

If necessary, the utility ``pymica.utility.format_mica()`` can be used to convert a set of light curves 
into the above format, see :ref:`format`.

Output
=================================

Files written by ``mica2``
--------------------------

``mica2`` outputs the following main files in the folder ``data/``. The postfix "_xx" means the number of components.

  * **posterior_sample1d.txt_xx**

    posterior sample for parameters. 
    The order of parameters in posterior sample file is arranged as: 

    (systematic error of drvlc, sigmad, taud) * number of datasets

    (systematic error of resplc, (component amplitude, centroid, sigma) * number of components * number of resplc datasets) * number of datasets

    sigmad, taud, component amplitude and sigma are in logarithm scale; systematic errors (x) are dimensionless, 
    defined as  x = log(1+err/err_data), where err is the real systematic error and err_data is the mean measurement error of the data.
    Use the option ``-n`` (or ``model.print_para_names()`` in Python) to write the parameter names and priors to 
    ``para_names.txt_xx``.

  * **posterior_sample_info1d.txt_xx**

    additional information (e.g. the likelihood) of each posterior sample, which is used to locate the 
    maximum-likelihood sample.

  * **pall.txt_xx**

    reconstruction of datasets, with the same format as the input data.

  * **pall_each.txt_xx**

    reconstruction of the line light curves for every posterior sample, with the same format as the input data.
  
  * **pline.txt_xx_compyy** (applicable with the ``-d`` option)
    
    decomposed light curves for each component, with the same format as the input data. **yy** (a number) indicates which component.
    Note that the continuum light curve is not decomposed and only line light curves are decomposed. 

  * **pcon.txt** and **trend_con.txt**

    reconstruction of the driving continuum light curve from the continuum modelling, and the coefficients of the 
    long-term trend of each dataset.

  * **trend.txt_xx**

    coefficients of the long-term trend used in the time-delay analysis, if ``FlagLongtermTrend`` is enabled.

  * **para_names.txt_xx**
    
    parameters and their priors, written by the ``-n`` option.

  * **evidence.txt**
    
    Bayesian evidence for each number of components explored.

  * **evidence_con.txt**

    Bayesian evidence of the continuum modelling.

  * **levels1d.txt_xx**, **sample1d.txt_xx**, **weights1d.txt_xx**, **restart_dnest1d.txt_xx_ss**

    raw CDNest output of the time-delay analysis; ``ss`` is the number of saved steps of the snapshot 
    used to resume a run (see :doc:`resume`).

In the end of running, ``mica2`` prints the obtained Bayesian evidence for each number of components explored.

Files produced by the Python scripts
------------------------------------

  * **fig_xx.pdf** --- reconstructed light curves and transfer functions, produced by ``plotfig.py`` 
    (or ``model.plot_results()``);

  * **cdnest_xx.pdf** --- statistics of the MCMC sampling, produced by ``postprocess.py`` 
    (or ``model.post_process()``);

  * **fig_line_decomp_xx.pdf** --- decomposition of the transfer function, produced by ``plotdecomp.py`` 
    (or ``model.plot_decomp()``).

Posterior sample
========================
The posterior sample of parameters is output to ``posterior_sample1d.txt_xx`` in the ``data`` folder. 
One can manually read in the file and then compute statistics to obtain the time lags and 
other properties of the transfer functions. For instance

.. code-block:: python

  # the leading comment line of the file is ignored by np.loadtxt
  sample = np.loadtxt("data/posterior_sample1d.txt_1")

The Python version ``pymica`` provides functions to load the posterior sample and to extract the 
time lags and widths of a given response light curve

.. code-block:: python

  # full posterior sample; a list with one array per number of components
  sample = model.get_posterior_sample()

  # posterior sample of the time lags of the "line" in the dataset "set"
  timelag = model.get_posterior_sample_timelag(set=0, line=0)

  # posterior sample of the widths of the "line" in the dataset "set"
  width = model.get_posterior_sample_width(set=0, line=0)

  # the arrays are indexed as [number of components][sample, component]
  plt.plot(timelag[0][:, 0])
  plt.plot(timelag[0][:, 1])
  plt.show()

In addition, the utility function ``get_posterior_sample()`` loads the sample into a Pandas table 
with named columns

.. code-block:: python
  
  from pymica import utility 
  # load the posterior sample for number of components = 1
  sample = utility.get_posterior_sample(num_comp=1, fdir="./")
  # this returns a Pandas table.
  print(sample.columns)

The names of the columns are taken from the parameter-name file, which is written by the ``-n`` option 
(or ``model.print_para_names()``).

Plotting
========================
There are two Python scripts in the package that can be used to plot the results. 
The script **plotfig.py** plots the reconstructed light curves, the time-lag posteriors and 
the transfer functions. Run it with 

.. code-block:: bash

  python plotfig.py --param param/param

This will generate a PDF file **fig_xx.pdf** in the subdirectory **data/**. Use the following command 
to print help information about this script.  

.. code-block:: bash

  python plotfig.py --help

The output looks like,

.. code-block:: bash 

  usage: python plotfig.py [options]

  options:
    -h, --help            show this help message and exit
    --param PARAM         parameter file
    --resp_input RESP_INPUT
                          str, a file storing input response function
    --tf_lag_range TF_LAG_RANGE [TF_LAG_RANGE ...]
                          time lag range for the transfer function, e.g., --tf_lag_range 0 100
    --hist_lag_range HIST_LAG_RANGE [HIST_LAG_RANGE ...]
                          time lag range for the histograms, e.g., --hist_lag_range 0 100
    --hist_bins HIST_BINS [HIST_BINS ...]
                          number of bins for the histograms, e.g., --hist_bins 20
    --show_gap            whether show seasonal gaps, e.g., --show_gap
    --show_pmax           whether show the results of the maximum posterior point, e.g., --show_pmax
    --time_shift TIME_SHIFT
                          time shift applied to all light curves, e.g., --time_shift 5000.0
    --labels LABELS [LABELS ...]
                          labels for light curves shown on the figure, e.g., --labels=['U','B']


For example, if one wants to adjust the starting time of the light curves, use the option as 

.. code-block:: bash

  python plotfig.py --param param/param --time_shift -50000  # this will subtract 50000 from the time  
                                                             # of all light curves for plotting

The script **plotdecomp.py** plots the decomposition of the transfer function into the individual components, 
which requires the run with the ``-d`` option

.. code-block:: bash

  python plotdecomp.py --param param/param

This generates the file **fig_line_decomp_xx.pdf** in the subdirectory **data/**.

.. note::
  Note that these plotting scripts have been incorporated into the Python version ``pymica``. 
  The functions ``plot_results()`` and ``plot_decomp()`` in ``pymica`` have exactly the same functionality 
  as the above scripts. See :ref:`python_label` and :ref:`api` for more details. 

Testing
========================
To test ``mica2``, change to the subdirectory ``tests/`` and there are several suites of tests to guide the usage of ``mica2``. 
See :ref:`tests_label` for more details.
