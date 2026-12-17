.. _api:

Python API Reference
====================

``pymica`` is the Python interface of MICA2. It is a Cython extension module
(``python/pymica/pymica.pyx``) that wraps the C routines of MICA2 and exposes
five model classes. All heavy computations are carried out in C; Python is only
used to prepare the parameter set, to write the input files, and to start the
MCMC sampling.

The package is imported as

.. code:: python

  from mpi4py import MPI
  import pymica

  comm = MPI.COMM_WORLD
  rank = comm.Get_rank()

Every model follows the same workflow:

1. create a model instance, optionally from an existing parameter file;
2. configure the model with :meth:`setup` (not needed if a parameter file
   was supplied to the constructor);
3. run the sampler with :meth:`run`;
4. inspect the results with the plotting methods and the posterior-sample
   accessors.

A minimal example is

.. code:: python

  if rank == 0:
    con = np.loadtxt("cont.txt")   # columns: time, flux, error
    line = np.loadtxt("line.txt")
    data_input = {"set1": [con, line]}
  else:
    data_input = None

  data_input = comm.bcast(data_input, root=0)

  model = pymica.gmodel()
  model.setup(data=data_input, type_tf='gaussian', lag_limit=[0, 100],
              number_component=[1, 1], max_num_saves=2000)

  model.run()

  if rank == 0:
    model.plot_results(doshow=True, show_pmax=True)
    model.post_process()


Models
------

.. list-table::
   :header-rows: 1
   :widths: 22 12 66

   * - Class
     - ``TypeModel``
     - Description
   * - :class:`pymica.gmodel`
     - 0
     - General model: one driving light curve and one or more
       response light curves in each dataset.
   * - :class:`pymica.pmap`
     - 1
     - Photometric reverberation mapping. The transfer function consists of two
       fixed components, one for the continuum reverberation and one for the
       reverberation of the broad emission line, whose relative response is
       controlled by a ratio prior.
   * - :class:`pymica.vmap`
     - 2
     - Reverberation mapping using a virtual driving light curve.
   * - :class:`pymica.mmap`
     - 3
     - Mixture of transfer-function types: each component
       can adopt a different transfer-function type.
   * - :class:`pymica.nmap`
     - 4
     - Null model: only the continuum variability is modelled. It is used to
       test the significance of the reverberation signal.

Notes on the runtime environment
--------------------------------

* **MPI.** MPI is required. Each model object must be constructed on *all* MPI
  processes, since the constructor initializes the MPI environment of the C
  code. Light curves fed through the ``data`` argument must be broadcast from
  rank 0 to all processes by the user (see the example above). All file output
  is produced by rank 0.
* **Directories.** Upon construction, rank 0 creates the directories ``./data``
  and ``./param`` in the current working directory if they do not exist.
  All input and output files of MICA2 are relative to this working directory.
* **Parameter file.** :meth:`setup` writes the complete parameter set to
  ``param/param_input``, i.e. every run leaves a human-readable record of the
  configuration that can be re-used through the ``param_file`` argument of the
  constructors.

Data input
----------

There are two ways to feed light curves into a model.

**Dictionary input (``data``).** A Python dictionary whose keys are arbitrary
dataset names and whose values are lists of two-dimensional arrays. The first
array of every list is the driving light curve; the remaining arrays
are the response light curves of that dataset. Each array has the columns
``time``, ``flux`` and ``error`` and the same number of columns must be used
for all arrays. The light curves are written to ``data/data_input.txt``.

.. code:: python

  # a single dataset with one line
  data = {"set1": [con, line]}

  # two datasets; each with one line
  data = {"set1": [con1, line1], "set2": [con2, line2]}

  # one dataset with two lines
  data = {"set1": [con, line1, line2]}

An entry may be ``None`` to indicate that a light curve is absent, for example
``{"set1": [con, None]}`` for the null model :class:`pymica.nmap`, which has no
response light curve.

**File input (``data_file``).** The name of a data file in the format described
in :ref:`format`; the dimensions of the data are read from the header of
that file.

Exactly one of ``data`` and ``data_file`` has to be given; otherwise a
``ValueError`` is raised.


.. _api_common_setup:

Shared setup options
--------------------

The following options appear in the ``setup`` method of two or more model
classes; unless stated otherwise, the meaning is identical everywhere. Options
that are specific to one class are documented in the corresponding class
section.

***Data***

``data_file`` : str, optional
  Name of a formatted data file. Mutually exclusive with ``data``.

``data`` : dict, optional
  Light curves as described in `Data input`_. Mutually exclusive with
  ``data_file``.

***Transfer function***

``type_tf`` : str, optional
  Type of the transfer function. Accepted values are ``'gaussian'`` (TypeTF 0),
  ``'tophat'`` (1), ``'gamma'`` (2) and ``'exp'`` (3). A string of digits, e.g.
  ``'02'``, selects a mixture model in which the *i*-th character gives the
  transfer-function type of the *i*-th component (only meaningful for
  :class:`pymica.mmap`). Default: ``'gaussian'``.

``number_component`` : int or list of int, optional
  Number of Gaussian/top-hat components. A single integer is used for both the
  lower and the upper limit; a list ``[low, upper]`` makes MICA2 run the
  analysis for every number of components in ``[low, upper]``. Default:
  ``[1, 1]``.

``lag_limit`` : list of float, optional
  Lower and upper limit of the explored time lags in days, e.g. ``[0, 100]``.
  A negative upper limit makes MICA2 derive it automatically from the time span
  of the data (half of the maximum span). Default: ``[0, 100]``.

``width_limit`` : list, optional
  Lower and upper limit of the lag width. An element may be ``None`` to leave
  the corresponding limit to MICA2. Default: ``None`` (limits set
  automatically).

``type_lag_prior`` : int, optional
  Type of the lag prior: 0 (ordered lags), 1 (equal bins), 2 (fixed lags, free
  widths), 3 (fixed lags, widths in :math:`[\Delta T/2, \Delta T]`) and
  4 (user-specified ranges). See :doc:`prior` for details. Default: 0.

``lag_prior`` : list of list of float, optional
  Explicit lag ranges per component, e.g. ``[[0, 10], [10, 50]]``. If the upper
  number of components is larger than one, ``type_lag_prior`` is switched to 4
  automatically; for a single component the value is ignored and the lag range
  is taken from ``lag_limit``. Default: ``None``.

``width_prior`` : list of list of float, optional
  Explicit width ranges per component, e.g. ``[[1, 10], [5, 20]]``. When given,
  ``width_limit`` is no longer applicable. Default: ``None``.

``flag_lag_posivity`` : bool, optional
  If ``True``, all components are forced to be located at non-negative lags.
  Default: ``False``.

``flag_negative_resp`` : bool, optional
  If ``True``, negative responses are allowed. Default: ``False``. This option
  is not available for :class:`pymica.pmap` and :class:`pymica.vmap`.

***Multiple datasets***

``flag_uniform_var_params`` : bool, optional
  If ``True``, all datasets share the same continuum variability parameters;
  otherwise each dataset has its own set. Default: ``False``.

``flag_uniform_tranfuns`` : bool or int, optional
  If ``False`` (0), every response light curve has its own transfer-function
  parameters. If ``True`` (1), response light curves with the same index share
  the same transfer-function parameters across datasets. The integer value 2
  (supported by :class:`pymica.gmodel` and :class:`pymica.mmap`) shares only the
  lag and the width of the components, while the responsivity is kept
  independent for each dataset. Default: ``False``.

***Systematic errors and reconstruction***

``flag_drvlc_sys_err`` : bool, optional
  Include an additional systematic error in the driving light curve. Default:
  ``False``.

``flag_resplc_sys_err`` : bool, optional
  Include an additional systematic error in the response light curves.
  Default: ``False``.

``nd_rec`` : int, optional
  Number of points in the reconstructed light curves. A too large value makes
  the reconstruction slow. Default: 200.

``trec_ext`` : list of float, optional
  Extension of the reconstructed time range; if the original range is
  ``[t1, t2]``, the reconstruction covers ``[t1 + trec_ext[0],
  t2 + trec_ext[1]]``. Default: ``[0, 0]``.

``flag_trend`` : int, optional
  Order of the polynomial used to model a long-term trend: 0 (constant, i.e. no
  trend), 1 (linear), 2 (quadratic). Default: 0.

***Data gaps***

``flag_gap`` : bool, optional
  If ``True``, seasonal gaps are taken into account in the likelihood.
  Default: ``False``.

``gap_prior`` : list of list of float, optional
  Gap center and width for each dataset, e.g. ``[[182.6, 140.0]]``. Only used
  when ``flag_gap`` is ``True``; ``None`` leaves the gaps to be inferred.
  Default: ``None``.

***CDNest sampling options***

``num_particles`` : int, optional
  Number of particles. Default: 1.

``thread_steps_factor`` : int, optional
  Number of thread steps before the threads communicate with each other.
  Default: 1.

``new_level_interval_factor`` : int, optional
  New level interval. Default: 1.

``save_interval_factor`` : int, optional
  Particle saving interval. Default: 1.

``lam`` : float, optional
  Backtracking length (:math:`\lambda`). Default: 10.

``beta`` : float, optional
  Strength to force equal push (:math:`\beta`). Default: 100.

``ptol`` : float, optional
  Likelihood tolerance in :math:`\log e`. Default: 0.1.

``max_num_levels`` : int, optional
  Maximum number of levels; 0 means unlimited. Default: 0.

``max_num_saves`` : int, optional
  Number of MCMC sampling steps. Default: 2000.

These options are only relevant for experts; see :ref:`cdnest_label`.


pymica.gmodel
-------------

.. py:class:: pymica.gmodel(param_file=None)

  General reverberation-mapping model (``TypeModel = 0``). The transfer
  function of each response light curve is described by a family of Gaussians
  or top-hats, and the driving continuum variability is modelled by a damped
  random walk.

  :param param_file: name of a parameter file written by MICA2, e.g.
    ``"param/param_input"``. If given, the parameter set and the data
    dimensions are loaded from that file and :meth:`setup` is not required.
    If ``None``, the model has to be configured through :meth:`setup`.
  :type param_file: str, optional
  :raises ValueError: if ``param_file`` is not a string.

  .. code:: python

    model = pymica.gmodel()
    model.setup(data=data_input, type_tf='gaussian', lag_limit=[0, 100],
                number_component=[1, 1], flag_uniform_var_params=False)

    model.run()

  .. py:method:: setup(data_file=None, data=None, type_tf='gaussian', max_num_saves=2000, flag_uniform_var_params=False, flag_uniform_tranfuns=False, flag_trend=0, flag_lag_posivity=False, flag_negative_resp=False, lag_limit=[0, 100], number_component=[1, 1], width_limit=None, flag_drvlc_sys_err=False, flag_resplc_sys_err=False, nd_rec=200, trec_ext=[0, 0], type_lag_prior=0, lag_prior=None, width_prior=None, flag_gap=False, gap_prior=None, num_particles=1, thread_steps_factor=1, new_level_interval_factor=1, save_interval_factor=1, lam=10, beta=100, ptol=0.1, max_num_levels=0)

    Configure the model and write the parameter set to
    ``param/param_input``. All parameters are described in
    `Shared setup options`_.

    :raises ValueError: if neither ``data`` nor ``data_file`` is given, if
      ``type_tf``, ``flag_lag_posivity``, ``flag_negative_resp``,
      ``flag_uniform_var_params`` or ``flag_uniform_tranfuns`` is not
      recognized, or if a prior file was loaded with :meth:`set_priors` and
      more than one number of components is requested.

  Methods inherited from the base class are listed in
  `Methods shared by all models`_. The sampler runs the continuum stage and
  then the line stage.


pymica.pmap
-----------

.. py:class:: pymica.pmap()

  Photometric reverberation-mapping model (``TypeModel = 1``). The transfer
  function is made of exactly two components: the first one accounts for the
  reverberation of the continuum band, the second one for the reverberation of
  the broad emission line, with a response ratio relative to the first
  component. See :ref:`prm_label`.

  The number of components is fixed to two and cannot be changed.

  .. code:: python

    model = pymica.pmap()
    model.setup(data=data_input, type_tf='gaussian',
                lag_prior=[[-5, 5], [5, 500]], ratio_prior=[[1.0e-3, 1.0]])
    model.run()

  .. py:method:: setup(data_file=None, data=None, type_tf='gaussian', max_num_saves=2000, flag_trend=0, flag_lag_posivity=False, flag_drvlc_sys_err=False, flag_resplc_sys_err=False, nd_rec=200, trec_ext=[0, 0], lag_prior=None, ratio_prior=None, width_limit=None, width_prior=None, flag_gap=False, gap_prior=None, num_particles=1, thread_steps_factor=1, new_level_interval_factor=1, save_interval_factor=1, lam=10, beta=100, ptol=0.1, max_num_levels=0)

    Configure the model. Options shared with the other models are described in
    `Shared setup options`_; ``lag_prior`` is mandatory here.

    :param lag_prior: lag ranges of the two components, the first one being
      the continuum component, e.g. ``[[-5, 5], [5, 500]]``. The lag prior type
      is set to 4 automatically.
    :type lag_prior: list of list of float
    :param ratio_prior: range of the response ratio of the second to the first
      component, e.g. ``[[1.0e-3, 1.0]]``; a single pair may be given without
      the outer list. Default: ``None`` (MICA2 uses ``[1.0e-3, 1.0]``).
    :type ratio_prior: list of list of float, optional
    :raises ValueError: if ``lag_prior`` is not given or if one of the shared
      options is invalid.

  The sampler runs the continuum stage and then the photometric stage.


pymica.vmap
-----------

.. py:class:: pymica.vmap(param_file=None)

  Reverberation-mapping model based on a virtual driving light curve
  (``TypeModel = 2``). See :ref:`vrm_label`.

  :param param_file: name of a MICA2 parameter file; if given, the parameter
    set and the data dimensions are loaded from it.
  :type param_file: str, optional
  :raises ValueError: if ``param_file`` is not a string.

  .. py:method:: setup(data_file=None, data=None, type_tf='gaussian', max_num_saves=2000, flag_uniform_var_params=False, flag_uniform_tranfuns=False, flag_trend=0, flag_lag_posivity=False, lag_limit=[0, 100], number_component=[1, 1], width_limit=None, flag_drvlc_sys_err=False, flag_resplc_sys_err=False, nd_rec=200, trec_ext=[0, 0], type_lag_prior=0, lag_prior=None, width_prior=None, flag_gap=None, gap_prior=None, num_particles=1, thread_steps_factor=1, new_level_interval_factor=1, save_interval_factor=1, lam=10, beta=100, ptol=0.1, max_num_levels=0)

    Configure the model; the options are those of `Shared setup options`_.
    Negative responses are not supported by this model.

    :raises ValueError: if neither ``data`` nor ``data_file`` is given or if
      one of the options is invalid.

  The sampler runs the virtual reverberation-mapping stage only.


pymica.mmap
-----------

.. py:class:: pymica.mmap(param_file=None)

  Mixture model of transfer-function types (``TypeModel = 3``): each
  Gaussian/top-hat component may use a different transfer-function type, so
  that e.g. a Gaussian plus a gamma function can be fitted simultaneously.

  :param param_file: name of a MICA2 parameter file; if given, the parameter
    set and the data dimensions are loaded from it.
  :type param_file: str, optional
  :raises ValueError: if ``param_file`` is not a string.

  .. code:: python

    model = pymica.mmap()
    # '02': the first component is a Gaussian, the second one a gamma function
    model.setup(data=data_input, type_tf='02', lag_limit=[0, 100],
                number_component=[2, 2])
    model.run()

  .. py:method:: setup(data_file=None, data=None, type_tf='00', max_num_saves=2000, flag_uniform_var_params=False, flag_uniform_tranfuns=False, flag_trend=0, flag_lag_posivity=False, flag_negative_resp=False, lag_limit=[0, 100], number_component=[2, 2], width_limit=None, flag_drvlc_sys_err=False, flag_resplc_sys_err=False, nd_rec=200, trec_ext=[0, 0], type_lag_prior=0, lag_prior=None, width_prior=None, flag_gap=False, gap_prior=None, num_particles=1, thread_steps_factor=1, new_level_interval_factor=1, save_interval_factor=1, lam=10, beta=100, ptol=0.1, max_num_levels=0)

    Configure the model. The options are those of `Shared setup options`_,
    except that ``type_tf`` defaults to ``'00'`` and ``number_component``
    defaults to ``[2, 2]``. A digit string such as ``'20'`` assigns the
    transfer-function type to each component in order.

    :raises ValueError: if neither ``data`` nor ``data_file`` is given or if
      one of the options is invalid.

  The sampler runs the continuum stage and then the mixture-model stage.


pymica.nmap
-----------

.. py:class:: pymica.nmap(param_file=None)

  Null model (``TypeModel = 4``): only the continuum variability is modelled,
  i.e. the response light curves are absent. Comparing the evidence of this
  model with the one of a reverberation model tests the significance of the
  detected reverberation signal.

  :param param_file: name of a MICA2 parameter file; if given, the parameter
    set and the data dimensions are loaded from it.
  :type param_file: str, optional
  :raises ValueError: if ``param_file`` is not a string.

  .. code:: python

    model = pymica.nmap()
    model.setup(data={"set1": [con, None]})
    model.run()

  .. py:method:: setup(data_file=None, data=None, flag_trend=0, max_num_saves=2000, flag_drvlc_sys_err=False, nd_rec=200, trec_ext=[0, 0], flag_uniform_var_params=False, num_particles=1, thread_steps_factor=1, new_level_interval_factor=1, save_interval_factor=1, lam=10, beta=100, ptol=0.1, max_num_levels=0)

    Configure the model. Only the subset of `Shared setup options`_ that is
    relevant for the continuum is accepted; the long-term trend is not used for
    the null model. When ``data`` is used, every dataset must still provide two
    entries, the response light curve being ``None``.

    :raises ValueError: if neither ``data`` nor ``data_file`` is given or if
      one of the options is invalid.

  In addition to the methods below, this class also provides
  :meth:`~pymica.basis.plot_results`.

  .. py:method:: get_evidence()

    :returns: a dictionary with the key ``'logz'`` holding the logarithm of the
      Bayesian evidence of the null model.
    :rtype: dict


Methods shared by all models
----------------------------

The methods of this section are defined in the internal base class
:class:`pymica.basis` and are available in all five model classes. They are
documented once here; model-specific behaviour is noted in each description.

.. py:class:: pymica.basis

  Base class of :class:`pymica.gmodel`, :class:`pymica.pmap`,
  :class:`pymica.vmap`, :class:`pymica.mmap` and :class:`pymica.nmap`. It is not
  meant to be instantiated directly.

  The constructor sets up the MPI environment of the C code, applies the default
  parameters, and creates the directories ``./data`` and ``./param`` on rank 0.

.. py:method:: run()

  Run the MCMC sampling and write the results into the ``data`` directory.
  The exact stages depend on the model:

  * :class:`pymica.gmodel` and :class:`pymica.mmap`: continuum stage followed by
    the line stage;
  * :class:`pymica.pmap`: continuum stage followed by the photometric stage;
  * :class:`pymica.vmap`: virtual reverberation-mapping stage;
  * :class:`pymica.nmap`: continuum stage only.

  Posterior samples, figures (``data/fig_K.pdf``) and the CDNest diagnostics
  are produced as described in :ref:`getting_started`.

.. py:method:: post_run()

  Re-generate the posterior sample and the plots from an existing run without
  running the sampler again. Useful after changing only post-processing
  related options.

.. py:method:: decompose()

  Run the decomposition and assign the individual components of the transfer
  function. Only meaningful when the number of components is larger than one.
  For :class:`pymica.nmap` the method prints a message and returns immediately.

.. py:method:: restart()

  Resume a run from the saved state in ``data/restart_dnest1d.txt_K``. The
  continuum stage is restarted first, followed by the line stage if the model
  has one.

.. py:method:: print_para_names()

  Print the names of the parameters. For :class:`pymica.nmap` the method prints
  a message and returns immediately, since the null model has no line
  parameters.

.. py:method:: get_evidence()

  :returns: a dictionary mapping ``'logz_<K>'`` to the logarithm of the
    Bayesian evidence obtained for ``K`` components, e.g.
    ``{'logz_1': -123.4, 'logz_2': -120.1}`` when ``number_component=[1, 2]``.
  :rtype: dict

  The keys are constructed from the number of components, so the number of
  entries equals ``number_component[1] - number_component[0] + 1``. For
  :class:`pymica.nmap` the dictionary contains the single key ``'logz'``.

.. py:method:: plot_results(doshow=True, resp_input=None, tf_lag_range=None, hist_lag_range=None, hist_bins=None, show_pmax=False, show_gap=False, labels=None, time_shift=0.0)

  Plot the reconstructed light curves, the time-lag posteriors and the
  transfer function for every number of components that was analyzed. The
  figures are written to ``data/fig_K.pdf``.

  :param doshow: if ``True``, the figures are also displayed on screen.
  :type doshow: bool, optional
  :param resp_input: name of a file storing the input response function, which
    is overplotted on the transfer-function panels. The file must contain two
    columns, lag and response.
  :type resp_input: str, optional
  :param tf_lag_range: lower and upper limit of the lag axis of the
    transfer-function panels. Default: ``None`` (automatically determined).
  :type tf_lag_range: list of float, optional
  :param hist_lag_range: lower and upper limit of the lag axis of the
    histograms. Default: ``None``.
  :type hist_lag_range: list of float, optional
  :param hist_bins: number of histogram bins. Default: ``None``.
  :type hist_bins: int, optional
  :param show_pmax: if ``True``, mark the maximum-likelihood sample in the
    transfer-function and lag panels.
  :type show_pmax: bool, optional
  :param show_gap: if ``True``, the seasonal gaps are indicated in the light
    curve panels. When a ``gap_prior`` was given to :meth:`setup`, only the
    gaps listed there are marked.
  :type show_gap: bool, optional
  :param labels: text labels drawn in the panels. ``labels[0]`` belongs to the
    continuum panel and ``labels[j]`` to the *j*-th response light curve; a
    list of strings is treated as the labels of one dataset.
  :type labels: list, optional
  :param time_shift: value in days added to all times on the plotted axes.
  :type time_shift: float, optional

.. py:method:: plot_decomp(doshow=True, resp_input=None)

  Plot the decomposition of the transfer function into its individual
  components. The figures are written to the ``data`` directory.

  :param doshow: if ``True``, the figures are also displayed on screen.
  :type doshow: bool, optional
  :param resp_input: name of a file storing the input response function, which
    is overplotted for comparison.
  :type resp_input: str, optional

.. py:method:: post_process(temperature=1.0)

  Generate the posterior samples and the CDNest diagnostic figures from the
  saved particles. This writes ``data/posterior_sample1d.txt_K``, which is the
  file read by :meth:`get_posterior_sample`,
  :meth:`get_posterior_sample_timelag` and :meth:`get_posterior_sample_width`,
  and produces ``data/cdnest_K.pdf``. For :class:`pymica.nmap` only the
  continuum sample is processed.

  :param temperature: temperature used to re-weight the posterior samples.
    Default: 1.0.
  :type temperature: float, optional

.. py:method:: get_posterior_sample()

  Read the full posterior sample from ``data/posterior_sample1d.txt_K``.

  :returns: a list of two-dimensional arrays, one per number of components.
    Each array has the shape ``(n_samples, n_parameters)``; the order of the
    parameters is the order printed by :meth:`print_para_names`.
  :rtype: list of :class:`numpy.ndarray`

  .. note::

    :meth:`post_process` (or :meth:`post_run`) has to be executed first,
    otherwise the required file does not exist.

.. py:method:: get_posterior_sample_timelag(set=0, line=0)

  Read the posterior sample of the time lags of one response light curve.

  :param set: index of the dataset, starting from 0. Default: 0.
  :type set: int, optional
  :param line: index of the response light curve inside the dataset, starting
    from 0. Default: 0.
  :type line: int, optional
  :returns: a list of two-dimensional arrays, one per number of components.
    Each array has the shape ``(n_samples, K)``, where ``K`` is the number of
    components, and contains the time lags of the ``K`` components.
  :rtype: list of :class:`numpy.ndarray`
  :raises ValueError: if ``set`` or ``line`` is negative or exceeds the number
    of datasets or response light curves read from the data file.

.. py:method:: get_posterior_sample_width(set=0, line=0)

  Read the posterior sample of the widths of one response light curve.

  :param set: index of the dataset, starting from 0. Default: 0.
  :type set: int, optional
  :param line: index of the response light curve inside the dataset, starting
    from 0. Default: 0.
  :type line: int, optional
  :returns: a list of two-dimensional arrays, one per number of components.
    Each array has the shape ``(n_samples, K)``, where ``K`` is the number of
    components.
  :rtype: list of :class:`numpy.ndarray`
  :raises ValueError: if ``set`` or ``line`` is negative or exceeds the number
    of datasets or response light curves read from the data file.

.. py:method:: prepare(last_steps=None)

  Prepare the files needed to resume an interrupted run, by copying
  ``data/restart_dnest1d.txt_K_<last_steps>`` to ``data/restart_dnest1d.txt_K``
  for every number of components ``K``. After calling this method, continue
  with :meth:`restart`.

  :param last_steps: number of saved steps of the snapshot to be used. If
    ``None``, it is derived from the number of lines of
    ``data/sample1d.txt_K``.
  :type last_steps: int, optional
  :raises ValueError: if the requested snapshot does not exist.

.. py:method:: set_priors(prior_file=None)

  Load a prior file. It is applied by the next call of :meth:`setup`, and only
  a single number of components is supported in that case.

  :param prior_file: name of the prior file.
  :type prior_file: str
  :raises ValueError: if ``prior_file`` is not a string.

.. py:method:: print_parset()

  Write the current parameter set to ``param/param_input``. This method is
  called at the end of :meth:`setup`, so a parameter file is always available
  after a run and can be reused through the ``param_file`` argument of the
  constructors.
