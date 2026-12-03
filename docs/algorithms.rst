.. _algorithms:

Algorithms
==========

Summary of Available Algorithms
-------------------------------

+-----------------------------+------------------+-----------------+---------------------------------------------------------------------------+
| Algorithm                   | Class            | Parallelization | Applications                                                              |
+=============================+==================+=================+===========================================================================+
| `Differential Evolution`_   | Population-based | Synchronous or  | General-purpose parameter fitting                                         |
|                             |                  | Asynchronous    |                                                                           |
+-----------------------------+------------------+-----------------+---------------------------------------------------------------------------+
| `Scatter Search`_           | Population-based | Synchronous     | General-purpose parameter fitting, especially difficult problems with high| 
|                             |                  |                 | dimensions or many local minima                                           |
+-----------------------------+------------------+-----------------+---------------------------------------------------------------------------+
| `Particle Swarm`_           | Population-based | Asynchronous    | Fitting models with high variability in runtime                           | 
+-----------------------------+------------------+-----------------+---------------------------------------------------------------------------+
| `Metropolis-Hastings MCMC`_ | Metropolis       | Independent     | Finding probability distributions of parameters (deprecated)              |
|                             | sampling         | Markov Chains   |                                                                           |
+-----------------------------+------------------+-----------------+---------------------------------------------------------------------------+
| `Simulated Annealing`_      | Metropolis       | Independent     | Problem-specific applications (deprecated)                                |
|                             | sampling         | Markov Chains   |                                                                           |
+-----------------------------+------------------+-----------------+---------------------------------------------------------------------------+
| `Parallel Tempering`_       | Metropolis       | Synchronized    | Finding probability distributions in challenging probablity landscapes    |
|                             | sampling         | Markov Chains   | (deprecated)                                                              |
+-----------------------------+------------------+-----------------+---------------------------------------------------------------------------+
| `Simplex`_                  | Local search     | Synchronous     | Local optimization, or refinement of a result from another algorithm.     |
+-----------------------------+------------------+-----------------+---------------------------------------------------------------------------+
| `Powell`_                   | Local search     | Synchronous     | Local optimization, or refinement of a result from another algorithm.     |
+-----------------------------+------------------+-----------------+---------------------------------------------------------------------------+
| `CMA-ES`_                   | Population-based | Synchronous     | Global or local optimization, or refinement; robust on ill-conditioned    |
|                             |                  |                 | objectives.                                                               |
+-----------------------------+------------------+-----------------+---------------------------------------------------------------------------+
| `Adaptive MCMC`_            | Metropolis       | Independent     | Finding probability distributions in challenging probablity landscapes    |
|                             | sampling         | Markov Chains   |                                                                           |
+-----------------------------+------------------+-----------------+---------------------------------------------------------------------------+
| `DREAM`_                    | Hybrid           | Synchronous     | Finding probability distributions with accelerated convergence            |
|                             | Population /     |                 |                                                                           |
|                             | Metropolis       |                 |                                                                           |
+-----------------------------+------------------+-----------------+---------------------------------------------------------------------------+


In addition to the population-based and Metropolis samplers in the table above,
PyBNF provides gradient-based optimizers (``trf``, ``lbfgs``, ``gntr``) and
profile-likelihood analysis — see :ref:`Gradient-based optimization
<alg-gradient>` — the :ref:`Hamiltonian Monte Carlo (NUTS) <alg-hmc>` and
:ref:`Preconditioned DREAM <alg-p_dream>` samplers, the :ref:`Liu–West filter <alg-lwf>`
for forecasting count data that arrive one interval at a time, and :ref:`model checking
<alg-check>`. Information criteria and posterior export are covered under
:ref:`Model selection and posterior analysis <model_selection>`.

General implementation features for all algorithms
--------------------------------------------------

All algorithms in PyBNF keep track of a list of parameter sets (a "population"), and over the course of the simulation, submit new parameter sets to run on the simulator. Algorithms periodically output the file ``sorted_params.txt`` containing the best parameter sets found so far, and the corresponding objective function values. 

.. _param-init:

Initialization
^^^^^^^^^^^^^^

The initial population of parameter sets is generated based on the keys specified for each free parameter: ``uniform_var``, ``loguniform_var``, ``normal_var`` or ``lognormal_var``. The value of the parameter in each new random parameter set is drawn from the specified probability distribution. PyBNF ships a broad catalog of prior distribution families beyond these four — see :ref:`priors`.

The ``latin_hypercube`` option for initialization is enabled by default. This option only affects initialization of ``uniform_var``\ s and ``loguniform_var``\ s. When enabled, instead of drawing an independent random value for each starting parameter set, the starting parameter sets are generated with Latin hypercube sampling, which ensures a roughly even distribution of the parameter sets throughout the search space. 

.. _objective:

Objective functions
^^^^^^^^^^^^^^^^^^^

All algorithms use an objective function to evaluate the quality of fit for each parameter set. The objective function is set with the ``objfunc`` key. The following options are available. Note that :math:`y_i` are the experimental data points and :math:`a_i` are the simulated data points. The summation is over all experimental data points; a point recorded as ``nan`` is missing data, not an observation, and is skipped (see the :ref:`exp file <exp-file>`).

    * Chi squared (``obj_func = chi_sq``): :math:`f(y, a) =  \sum_i \frac{(y_i - a_i)^2}{2 \sigma_i^2}` , where :math:`\sigma_i` is the standard deviation of point :math:`y_i`, which must be specified in the :ref:`exp file <exp-file>`.
    * Sum of squares (``obj_func = sos``): :math:`f(y, a) =  \sum_i (y_i - a_i)^2`
    * Sum of differences (``obj_func = sod``): :math:`f(y, a) =  \sum_i |y_i - a_i|`
    * Normalized sum of squares (``obj_func = norm_sos``): :math:`f(y, a) =  \sum_i \frac{(y_i - a_i)^2}{y_i^2}`
    * Average-normalized sum of squares (``obj_func = ave_norm_sos``): :math:`f(y, a) =  \sum_i \frac{(y_i - a_i)^2}{\bar{y}^2}`, where :math:`\bar{y}` is the average of the measured values in data column :math:`y` -- the ``nan`` (missing) entries of a sparse column are left out of it, as they are of the summation.
    
If you include any :ref:`constraints <con-file>` in your fit, the constraints add extra terms to the objective function. 

Changing parameter values
^^^^^^^^^^^^^^^^^^^^^^^^^

All algorithms perform changes to parameter values as the fitting proceeds. The way these changes are calculated depends on the type of parameter. 

``loguniform_var``\ s and ``lognormal_var``\ s are moved in logarithmic space (base 10) throughout the entire fitting run. 

``uniform_var``\ s and ``loguniform_var``\ s avoid moving outside the defined initialization range. If a move is attempted that would take the parameter outside the bounds, the parameter value is reflected over the boundary, back within bounds. This feature can be disabled by appending ``U`` to the end of the variable definition (e.g. ``uniform_var = x__FREE 10 30 U``)


.. _alg-de:

Differential Evolution
----------------------

Algorithm
^^^^^^^^^
A population of individuals (points in parameter space) are iteratively evaluated with an objective function.  Parent individuals from the current iteration are selected to form new individuals in the next iteration.  The new individual's parameters are derived by combining parameters from the parents. New individuals are accepted into the population if they have an objective value lower than that of a member of the current population.

Parallelization
^^^^^^^^^^^^^^^
Three versions of differential evolution are available: All run in parallel, but they differ in their level of synchronicity.

Asynchronous differential evolution (``job_type = ade``) never allows processors to sit idle. One new simulation is started every time a simulation completes. This version is the best choice when a large number of processors are available.

Synchronous differential evolution (``job_type = de``) consists of discrete iterations. In each iteration, n simulations are run in parallel, but all must complete before moving on to the next iteration. 

Island-based differential evolution [Penas2015]_ is partially asynchronous algorithm. To use this version, set ``job_type = de`` and set a value greater than 1 for the ``islands`` key. In this version, the current population consists of m islands. Each island is able to move on to the next iteration even if other islands are still in progress. If m is set to the number of available processors, then processors will never sit idle. Note however that this might still underperform compared to the synchronous algorithm run on the same number of processors. 

Implementation details
^^^^^^^^^^^^^^^^^^^^^^

We maintain a list of ``population_size`` current parameter sets, and in each iteration, ``population_size`` new parameter sets are proposed. The method to propose a new parameter set is specified by the config key ``de_strategy``. The default setting ``rand1`` works best for most problems, and runs as follows: We choose 3 random parameter sets p1, p2, and p3 in the current population. For each free parameter P, the new parameter set is assigned the value p1[P] + ``mutation_factor`` * (p2[P]-p3[P]) with probability ``mutation_rate``. Otherwise it keeps p1[P], or, with ``de_cross_with_target = 1``, the value held by the parameter set it will replace, the one with the same index in the current population, as published differential evolution does (see :ref:`alg-de-target`). The new parameter set replaces the parameter set with the same index in the current population if it has a lower objective value. 

With ``de_strategy`` of ``best1`` or ``best2``, we force the above p1 to be the parameter set with the lowest objective value. With ``de_strategy`` of ``all1`` or ``all2``, we force p1 to be the parameter set at the same index we are proposing to replace. The ``best`` strategy results in fast convergence to what is likely only a local optimum. The ``all`` strategy converges more slowly, and prevents the entire population from converging to the same value. However, there is still a risk of each member of the population becoming stuck in its own local minimum. For the ``de_strategy``\ s ending in ``2``, we instead choose a total of 5 parameter sets, p1 through p5, and set the new parameter value as p1[P] + ``mutation_factor`` * (p2[P]-p3[P] + p4[P]-p5[P]). Because these are drawn as distinct parameter sets, a ``2`` strategy needs a ``population_size`` of at least 5, where the ``1`` strategies need only 3 (per island, for the island-based version); a smaller ``population_size`` is increased to that minimum with a warning.

Asynchronous version
""""""""""""""""""""

The asynchronous version of the algorithm is identical to the sychronous algorithm, except that whenever a simulation completes, a new parameter set is immediately proposed based on the current population. Therefore, the random parameter sets p1, p2, and p3 might come from different iteration numbers.

.. _alg-island:

Island-based version
""""""""""""""""""""

In the island-based version of the algorithm [Penas2015]_, the population is divided into ``num_islands`` islands, which each follow the above update procedure independently. Every ``migrate_every`` iterations, a migration step occurs in which ``num_to_migrate`` individuals from each island are transferred randomly to others (according to a random permutation of the islands, keeping the number of individuals on each island constant). The migration step does not require synchronization of the islands; it is performed when the last island reaches the appropriate iteration number, regardless of whether other islands are already further along.

.. _alg-de-copies:

Candidates that copy their base
"""""""""""""""""""""""""""""""

Nothing in the procedure above guarantees that any parameter is mutated. Each is left as it is with probability 1 - ``mutation_rate``, so the new parameter set is an exact copy of p1 one time in eight at the default rate on a model with three free parameters, and one time in sixty-four on six. Under the default ``stochastic_seed`` policy a simulation's seed comes from the parameter values, so a copy runs the same simulations as p1 and scores exactly the same, and it replaces the member at its index whenever p1 is the better of the two, although nothing was searched. In the asynchronous version the copy can itself be p1 for the very next proposal, so copies build further copies. The population drifts toward a single parameter set, and once every member is that set every difference between members is zero, nothing further can happen, and the convergence test below stops the run.

With ``de_force_mutation`` on, the default under ``edition = 2`` and always the case when the mutation settings are learned, one parameter chosen at random is mutated whatever the coins say, which is the guarantee binomial crossover makes in the published method, so that the new parameter set differs from p1 in at least that parameter. That alone is not quite enough when the unmutated values are p1's. Under the ``rand`` and ``best`` strategies a new parameter set replaces a different member, so after a replacement two members share p1's values, and p2 and p3 come to agree on many parameters, where their difference is zero. When the difference does not move the parameter chosen, the choice is made again among the parameters it does move, each equally likely. If it moves none (p2 and p3 are the same parameter set, or under a ``2`` strategy the two differences cancel), other members are drawn in their place, up to as many times as the population has members. A candidate can then be a copy only when nearly every other member is one parameter set. Crossed with the target (below), the value a parameter is moved to must also differ from the target's, so the new parameter set is a copy of neither p1 nor its target. The legacy edition keeps the original procedure, and ``de_force_mutation`` sets it either way.

.. _alg-de-target:

Crossing with the target
""""""""""""""""""""""""

Published differential evolution builds a new parameter set around the one it will replace, its *target*: a mutated parameter takes p1[P] + ``mutation_factor`` * (p2[P]-p3[P]), and an unmutated one keeps the target's own value. PyBNF's original procedure keeps p1's value instead. Under the ``all`` strategies p1 is the target and the two agree, but under ``rand`` and ``best`` a winning parameter set puts p1's unmutated values into a second member. Values spread through the population, and once every member holds the same value of a parameter no difference between members can move it again: the other parameters converge around it and the fit stalls short of the optimum. Under ``best``, where every new parameter set is built from the best member, it happens quickly.

With ``de_cross_with_target = 1`` unmutated parameters keep the target's values, so a value is copied into another member only where p2 and p3 already share it. On a noise-free three-parameter test objective, every ``best1`` fit crossed with the target converged onto the optimum, where 9 of 10 crossed with p1 ended with a parameter no member could move, and it did as well on a correlated, ill-conditioned one and on a narrow curved valley. It is nevertheless off by default, under every edition, because on real models the measurements did not agree: on the stochastic recovery benchmark it did no better with fixed settings (better with learned ones), and on two of the tutorial's ODE models it did worse, one ending further from the documented values on 17 of 21 seeds and the other converging more often into a second, slightly worse basin.

Convergence
"""""""""""

A run finishes either at ``max_iterations`` or when the population has converged to
roughly the same objective value. Convergence is measured over the *finite* members only,
so a failed simulation (scored as infinity) can neither trigger nor block the stop.

How the threshold is read depends on where it comes from. By default ``de_tolfun`` is
unset and the run uses ``stop_tolerance``, which is a **dimensionless ratio**: on a
positive objective the run stops once the spread between the best and worst member falls
to that fraction of the best member. Reading it that way is what keeps one value
meaningful across fits whose objectives differ by many orders of magnitude. On an
objective that is not positive a ratio means nothing, and reading one there is what made
an all-negative likelihood population look converged and stop the run after generation 0
before #561, so the same number is read there as an **absolute range** of the objective.

Setting ``de_tolfun`` states the threshold as an absolute range in your objective's own
units, on every objective. Use it when you know that scale and want to name the spread you
will accept. Do not set it to a value borrowed from ``stop_tolerance``: the two carry
different units, and a ratio's magnitude read as a range is far looser than intended on any
fit whose objective is below 1 (see #648).

In an island run, convergence is assessed only once every island has completed at least one
iteration, so a single finished island cannot stop the whole search before the others have
run.

.. _alg-de-adapt:

Learning the mutation settings
""""""""""""""""""""""""""""""

``mutation_rate`` and ``mutation_factor`` decide how a candidate is built, and neither has a
value that is right for every model: an objective whose parameters act independently wants
few of them changed at a time, one whose parameters are strongly correlated wants most of
them changed together, and early exploration and late refinement want different step sizes.
With ``de_adapt_mutation = 1`` the run learns both during the search, following the
success-history adaptation of SHADE [Tanabe2013]_.

The run keeps a memory of ``de_adapt_memory`` (rate, factor) pairs, every entry starting at
the configured pair. Each new candidate draws its own pair around one entry chosen at random:
the rate from a normal distribution of spread 0.1, clipped to [0, 1]; the factor from a
Cauchy distribution of the same spread, capped at 1 and drawn again while it is not positive.
A candidate that scores strictly better than the parameter set it was crossed with (see
below) is a success, and its pair is remembered together with how much it improved. When a
generation ends (for ``ade``, when a population's worth of simulations has completed), the
successes since the last generation are folded into the next memory entry: the rate as their
mean weighted by improvement, the factor as the weighted Lehmer mean, which favours the larger
factors because a small step succeeds more often but by less. A generation with no success
leaves the memory as it was. Settings that have been working recently are therefore drawn
more often, and the learned values move with the search.

A success is judged against the parameter set the mutant was crossed with, the one whose
values the candidate keeps where it is not mutated, since that is what the settings were
applied to. With ``de_cross_with_target = 1`` that is the target, the parameter set the
candidate will replace (see :ref:`alg-de-target`), which is SHADE's own rule. By default it
is p1, which under the ``rand`` and ``best`` strategies is not the set the candidate competes
with; judging such a candidate against the set it competes with would reward it for merely
copying a better member, which teaches the run that a rate near zero is best and thins the
population out into copies of its best members. When the settings are learned,
``de_force_mutation`` is always on (see :ref:`alg-de-copies`), since a learned rate can sit
near 0, where most candidates would otherwise be exact copies. The population-size
reduction of [Tanabe2014]_ is not adopted; it is a separate idea, and it interacts with how
many processors a run keeps busy.

``de`` keeps one memory per island; ``ade`` keeps one. Each start of a multi-start run learns
afresh. At the end of the run PyBNF reports the memory's mean rate and factor next to the pair
the run started from, so a later fit can use them as fixed settings if that is preferred; at
verbosity 2 the same pair is printed with each iteration's population summary.

Applications
^^^^^^^^^^^^
In our experience, differential evolution tends to be a good general-purpose algorithm.

The asynchronous version has similar advantages to `Particle Swarm`_.

Multi-start for multimodal search
"""""""""""""""""""""""""""""""""
A single run collapses its population into one basin, so on a multimodal objective it
returns only a local minimum. Setting ``n_starts > 1`` runs that many independent
searches -- each a fresh random / Latin-hypercube population, each to convergence or
``max_iterations`` -- one after another, and keeps the best fit over all of them. It is
the general-purpose analog of the gradient optimizers' multi-start, and applies the same
way to `Scatter Search`_ and `Particle Swarm`_ (``n_starts`` is honored by ``de``, its
asynchronous variant ``ade``, ``ss``, and ``pso``). ``n_starts = 1`` (the default) is a
single run. For ``cmaes`` the equivalent knob is its own ``cmaes_restarts`` (IPOP/BIPOP
restart).

A fit with more than one start writes ``Results/multistart_summary.txt``, one row per start
sorted by objective value from best to worst, and prints a short version of it at the end of
the run. That is how you tell a search whose starts all agreed from one whose starts all
landed somewhere different, which is the difference between an answer worth believing and
the least bad of several poor ones. See :ref:`the per-start summary <multistart_summary>`.

.. _alg-ss:

Scatter Search
--------------

Algorithm
^^^^^^^^^
Scatter Search [Glover2000]_ functions similarly to differential evolution, but maintains a smaller current population than the number of available processors. In each iteration, every possible pair of individuals are combined to propose a new individual.

Parallelization
^^^^^^^^^^^^^^^
In a scatter search run of population size n, each iteration requires n\*(n-1) independent simulations that can all be run in parallel. Scatter search requires synchronization at the end of each iteration, waiting for all simulations to complete before moving to the next iteration. 

Implementation details
^^^^^^^^^^^^^^^^^^^^^^
The PyBNF implementation follows the outline presented in the introduction of [Penas2017]_ and uses the recombination method described in [Egea2009]_.

We maintain a reference set of ``population_size`` individuals, recommended to be a small number (~ 9-18). The first reference set is half the best of the initial population by objective value and half its most diverse members, each chosen as the candidate farthest from the nearest member already in the set (Glover's template; under the legacy edition the second half is a random sample, see ``ss_diverse_by_distance``). Each newly proposed parameter set is based on a "parent" parameter set and a "helper" parameter set, both from the current reference set. In each iteration, we consider all possible parent-helper combinations, for a total of n\*(n-1) parameter sets. The new parameter set depends on the rank of the parent and helper (call them :math:`p_i` and :math:`h_i`) when the reference set is sorted from best to worst. 

Then we apply a series of formulas to choose the next parameter value.

Improvement method
^^^^^^^^^^^^^^^^^^
Glover's template refines the candidates combination produces with a local search. Under
``edition = 2`` (``ss_local_search``), the best child a round accepts into the reference
set starts a Nelder-Mead simplex search, the same one ``job_type = sim`` runs, which runs
alongside the rounds that follow and, when it finishes, replaces the member it started from
if it improved on it, else the worst member if it beats that, else is archived. Following
Egea and colleagues, three filters keep the search from running on every candidate: a
cadence (``ss_local_every``), a concurrency cap (``ss_local_max_running``), and a distance
filter against refinements already started or found. It is off under noise handling.

Stochastic models
^^^^^^^^^^^^^^^^^
Scatter search decides everything by ranking, and a stochastic simulation gives a
different objective value every run, so a reference member whose recorded score was a
lucky draw could never be beaten by an honest child and was eventually retired into the
archive of local minima as one it never was. When a model is stochastic the reference set
therefore holds an estimate and an uncertainty per member rather than a single value: each
member is ranked on the mean of its draws, the draw-to-draw spread of the objective is pooled
across the fit, and a decision the spread leaves in doubt, a child against its parent or
two neighbours whose rank gap sets a step size, is not made until both sides have been
simulated again at fresh seeds (up to ``ss_noise_max_draws`` draws each). A member counted
stuck is drawn again as well, so its recorded value cannot stay lucky. Scatter search
waits for every simulation of a round before building the next, and for a stochastic model
the spread in running times is wide, so toward the end of a round processors would sit idle
waiting for the slowest simulation; they are given those same draws early instead, so the
idle time is spent where a draw is worth most (``ss_fill_idle`` turns just that off).
``ss_noise_handling`` turns all of this off.
A deterministic model makes every decision on single draws, as before.

Two settings change how the deferral is paid for, both off by default, since holding a
contest open is what this costs: while it is open the parent goes on seeding the next
round's combinations, and the re-draws come out of the same simulation budget as the
search. ``ss_noise_optimistic`` gives the slot to whichever side of an open contest leads
on the mean, right away, so the next round is built from the leading point; the draws
continue and hand the slot back if they settle the other way. ``ss_noise_redraw_budget``
caps the re-draws one round queues for the orderings it cannot settle and spends them on
the decisions whose objective gap and rank in the reference set say a wrong call would cost
most.

Let :math:`\alpha` = -1 if :math:`h_i>p_i` or 1 if :math:`p_i<h_i`, let :math:`\beta = (|h_i-p_i|-1) / (n-2)`, let :math:`d = \textrm{helper}[P] - \textrm{parent}[P]` for some parameter P. 

Then the in the new parameter set, :math:`P = \textrm{parent}[P] + \textrm{rand\_uniform}(-d * (1 + \alpha * \beta), d * (1 - \alpha * \beta))`

Intuitively what we do here is perturb P on the order of d (which acts as a measure of the variability of P in the population). If the parent is better than the helper, we keep P closer to the parent, and if the helper is better, we shift it closer to the helper. 

The proposed new parameter set is accepted if it achieves a lower objective value than its parent.

If a parent goes ``local_min_limit`` iterations without being replaced by a new parameter set, it is assumed to be stuck in a local minimum, and is replaced with a new random parameter set. The random parameter set is drawn from a "reserve queue", which is initialized at the start of the fitting run to contain ``reserve_size`` Latin hypercube distributed samples. The reserve queue ensures that each time we take a new random parameter set, we are sampling a part of parameter space that we have not sampled previously. 


Applications
^^^^^^^^^^^^
We find scatter search is also a good general-purpose fitting algorithm. It performs especially well on fitting problems that are difficult due to a search space that is high dimensional or contains many local minima. 

.. _alg-pso: 

Particle Swarm
--------------

Algorithm
^^^^^^^^^
In particle swarm optimization, each parameter set is represented by a particle moving through parameter space at some velocity. The acceleration of each particle is set in a way that moves it toward more favorable areas of parameter space: the acceleration has contributions pointing toward both the best parameter set seen so far by the individual particle, and the global best parameter set seen by any particle in the population. 

Parallelization
^^^^^^^^^^^^^^^
Particle swarm optimization in PyBNF is an asynchronous, parallel algorithm. As soon as one simulation completes, that particle can calculate its next parameter set and begin a new simulation. Processors will never remain idle.

Implementation details
^^^^^^^^^^^^^^^^^^^^^^
The PyBNF implementation is based on the description in [Moraes2015]_. Each particle keeps track of its current position, velocity, and the best parameter set it has seen during the run. 

After each simulation completes, the velocity of the particle is updated according to the formula :math:`v_{i+1} = w*v_i + c_1*u_1*(x_i-x_{\textrm{min}}) + c_2*u_2*(x_i-x_{\textrm{globalmin}})`. The constants in the above formula may be set with config keys: *w* is ``particle_weight``, :math:`c_1` is ``cognitive``, and :math:`c_2` is ``social``. :math:`x_i` is the current particle position, :math:`v_i` is the current velocity, :math:`v_{i+1}` is the updated velocity, :math:`x_{\textrm{min}}` is the best parameter set this particle has seen, and :math:`x_{\textrm{globalmin}}` is the best parameter set any particle has seen. :math:`u_1` and :math:`u_2` are uniform random numbers in the range [0,1]. Following the velocity update, the position of the particle is updated by adding its current velocity. 

We apply a special treatment if a ``uniform_var`` or ``loguniform_var`` moves outside of the specified box constraints. As with other algorithms, the particle position is reflected back inside the boundaries. In addition, the component of the velocity corresponding to the parameter that moved out of bounds is set to zero, to prevent the particle from immediately crossing the same boundary again. 

.. _pso-adaptive:

An optional feature (discussed in [Moraes2015]_) allows the particle weight *w* to vary over the course of the simulation. In the original algorithm descirption, *w* was called "inertia weight", but when *w* takes a value less than 1, it can be thought of as friction - a force that decelerates particles regardless of the objective function evaluations. The idea is to reduce *w* (increase friction) over the course of the fitting run, to make the particles come to a stop at a good objective value by the end of the run. 

When using the adaptive friction feature, *w* starts at ``particle_weight``, and approaches ``particle_weight_final`` by the end of the simulation. The value of *w* changes based on how many iterations we deem "unproductive" according to the following criterion: An iteration is unproductive if the global best objective function obj_min changes by less than ``adaptive_abs_tol`` + ``adaptive_rel_tol`` \* obj_min, where ``adaptive_abs_tol`` and ``adaptive_rel_tol`` can be set in the config. Then, we keep track of N, the total number of unproductive iterations so far. At each iteration we set *w* = ``particle_weight`` + (``particle_weight_final`` - ``particle_weight``) \* N / (N + ``adaptive_n_max``). As can be seen in the above formula, the config key ``adaptive_n_max`` sets the number of unproductive iterations it takes to reach halfway between ``particle_weight`` and ``particle_weight_final``.

Applications
^^^^^^^^^^^^
Particle swarm optimization tends to be the best-performing algorithm for problems that benefit from asynchronicity, namely, models for which the runtime per simulation can vary greatly depending on the parameter set. Models simulated by SSA or NFsim often fall into this category. In these cases, synchronous algorithms would cause some cores to remain idle while slow-running simulations complete on other cores, whereas asynchronous algorithms like particle swarm  allow you to use all cores at all times. 

.. _alg-mcmc:

Metropolis-Hastings MCMC
------------------------

Algorithm
^^^^^^^^^
Metropolis-Hastings Markov chain Monte Carlo (MCMC) is a Bayesian sampling method. The free parameters are taken to be random variables with 
unknown probability distributions, and the algorithm samples points in parameter space are sampled with a frequency
proportional to the probability of the parameter set given the data. The result is a probability
distribution over parameter space that expresses the probability of each possible parameter set. With this algorithm, we
obtain not just a point estimate of the best fit, but a means to quantify the uncertainty in each parameter value.

When running this algorithm in PyBNF, it is assumed that the objective function is a *likelihood* function, that is, the objective function value gives the negative log probability of the data given the parameter set. There is a solid mathematical basis for making this assumption when the **chi-squared objective function** is used. It is not recommended to use this algorithm with different objective function, or an objective function that includes qualitative data.

PyBNF outputs additional files containing this probability distribution information. The files in ``Results/Histograms/`` give histograms of the marginal probability distributions for each free parameter. The files ``credible##.txt`` (e.g., ``credible95.txt``) use the marginal histogram for each parameter to calculate a *credible interval* - an interval in which the parameter value is expected to fall with the specified probability (e.g. 95%).  Finally, ``samples.txt`` contains all parameter sets sampled over the course of the fitting run, allowing the user to perform further custom analysis on the sampled probability distribution. 

Parallelization
^^^^^^^^^^^^^^^
Metropolis-Hastings is not an inherently parallel algorithm. In the Markov chain, we need to know the current state before proposing the next one. However, PyBNF supports running several independent Markov chains by specifying the number of chains with the ``population_size`` key. All samples from all parallel chains are pooled to obtain a better estimate of the final posterior probability distribution. 

Note that each chain must independently go through the burn-in period, but after the burn-in, your rate of sampling will be improved proportional to the number of parallel chains in your run. 

Implementation details
^^^^^^^^^^^^^^^^^^^^^^
Our implementation is described in [Kozer2013]_. We start at a random point in parameter space, and make a step of size ``step_size`` to move to a new location in parameter space. We take the value of the objective function to be the negative log probability of the data given the parameter set (the *likelihood* in Bayesian statistics).  We assume a prior distribution based on the parameter definitions in the config file -- a uniform, loguniform, normal, or lognormal distribution, depending on the config key used. Priors are evaluated with ``scipy.stats``; normal and lognormal priors therefore include the distribution normalization constant in reported log-probability values. This constant cancels in Metropolis acceptance ratios. Note: If a uniform or loguniform prior is used, the prior does not affect the result other than to confine the distribution within the specified range. If a normal or lognormal prior is used, the prior does affect the probability of accepting each proposed move, and therefore the choice of prior affects the final sampled probability distribution.

The Bayesian *posterior* distribution -- the probability of the parameters given the data -- is given by the product of the above likelihood and prior. We use the value of the posterior to determine whether to accept the proposed move. 

Moves are accepted according to the Metropolis criterion. If a move increases the value of the posterior, it is always accepted. If it decreases the value of the posterior, it is accepted with probability :math:`e^{- \beta \Delta F}`, where :math:`\Delta F` is the change in the posterior, and :math:`\beta` represents the inverse "temperature" at which the Metropolis sampling occurs. To generate the true posterior distribution, :math:`\beta` should be set to 1. The sampled distribution becomes more broad with smaller :math:`\beta` and more narrow with a larger :math:`\beta`. 


Applications
^^^^^^^^^^^^
Metropolis-Hastings is the simplest method available in PyBNF to generate a probability distribution in parameter space. 

.. _alg-sa:

Simulated Annealing
-------------------

Algorithm
^^^^^^^^^
Simulated annealing is another Markov chain-based algorithm, but our goal is not to find a full probability distribution, just find the optimal parameter set. To do so, we start the Markov chain at a high temperature, where unfavorable moves are accepted frequently, and gradually reduce the temperature over the course of the simulation. The idea is that we will explore parameter space broadly at the start of the fitting run, and become more confined to the optimal region of parameter space as the run proceeds. 

Parallelization
^^^^^^^^^^^^^^^
Simulated annealing is not an inherently parallel algorithm. The trajectory is a Markov chain in which we need to know the current state before proposing the next one. However, PyBNF supports running several independent simulated annealing chains in parallel. By running many chains simulatenously, we have a better chance that one of the chains achieves a good final fit. 

Implementation details
^^^^^^^^^^^^^^^^^^^^^^
The Markov chain is implemented in the same way as described above for the Markov chain Monte Carlo algorithm, incorporating both the objective function value and the prior distribution to calculate the posterior probability density. 

The difference is in the Metropolis criterion for acceptance of a proposed move. Here, a move that decreases the value of the posterior is accepted with probability :math:`e^{- \beta \Delta F}`, where :math:`\beta` decreases over the course of the fitting run. 

Applications
^^^^^^^^^^^^
We have not found any problems for which simulated annealing is better than the other available algorithms, but provide the functionality with the hope that it proves useful for some specific problems. 

.. _alg-pt:

Parallel Tempering
------------------

Algorithm
^^^^^^^^^
Parallel tempering is a more sophisticated version of Markov chain Monte Carlo (MCMC). We run several Markov chains in parallel at different temperatures. At specified iterations during the run, there is an opportunity to exchange replicates between the different temperatures. Only the samples recorded at the lowest temperature count towards our final probability distribution, but the presence of the higher temperature replicates makes it easier to escape local minima and explore the full parameter space. 

When running parallel tempering, PyBNF outputs files containing probability distribution information, the same as with Metropolis-Hastings MCMC.

Like Metropolis-Hastings, it is recommended to only use parallel tempering with the **chi-squared objective function**. 

Parallelization
^^^^^^^^^^^^^^^
The replicates are run in parallel. Synchronization is required at every iteration in which we attempt replica exchange. 

Implementation details
^^^^^^^^^^^^^^^^^^^^^^
The PyBNF implementation is based on the description in [Gupta2018a]_. Markov chains are run by the same method as in Metropolis-Hastings, except that the value of :math:`\beta` in the acceptance probability :math:`e^{- \beta \Delta F}` varies between replicas. 

Every ``exchange_every`` iterations, we attempt replica exchange. We propose moves that consist of swapping two replicas between adjacent temperatures. Moves are accepted with probability :math:`\min (1, e^{\Delta \beta \Delta F})` where :math:`\Delta \beta` is the change in :math:`\beta` = 1/Temperature, and :math:`\Delta F` is the difference in the objective values of the replicas. In other words, moves that transfer a lower-objective replica to a lower temperature (higher :math:`\beta`) are always accepted, and those that transfer a higher-objective replica to a lower temperature are accepted with a Metropolis-like probability based on the extent of objective difference. 

The list of :math:`\beta`\ s used is customizable with the ``beta`` or ``beta_range`` key. The number of replicas per temperature is also customizable. To maintain detailed balance, it is required that each temperature contains the same number of replicas. 


Applications
^^^^^^^^^^^^
Like conventional Metropolis-Hastings MCMC, the goal of parallel tempering is to provide a distribution of possible parameter values rather than a single point estimate. 

Compared to Metropolis-Hastings MCMC, parallel tempering offers a trade-off: Parallel tempering generates fewer samples per unit CPU time (because most of the processors run higher temperature simulations that don't sample the distribution of interest), but traverses parameter space more efficiently, making each sample more valuable. The decision between parallel tempering and Metropolis-Hastings therefore depends on the nature of your parameter space: parallel tempering is expected to perform better when the space is complex, with many local minima that make it challenging to explore. 



.. _alg-am:

Adaptive MCMC
------------------

Algorithm
^^^^^^^^^
Adaptive Markov chain Monte Carlo (MCMC) is a Bayesian sampling method. The Bayesian method is described in further detail under the Metropolis-Hasting definition.
When running this algorithm in PyBNF, it is assumed that the objective function is a likelihood function, that is, the objective function value gives the negative log probability of the data given the parameter set. It is recommended that the Chi-squared or negative binomial or their dynamic versions are used with this algorithm.
The output when using the adaptive MCMC in PyBNF consists of the posterior from each chain and a file containing parameters from all chains saved in the ‘/Results/AMCMC/Run’ folder.

Parallelization
^^^^^^^^^^^^^^^
Like Metropolis-Hastings, Adaptive MCMC is not an inherently parallel algorithm. Like the Metropolis-Hastings algorithm PyBNF supports running several independent Markov chains using the populations_size key.
Note as stated in the Metropolis-Hastings description each chain must independently go through the burn-in period, but after the burn-in, your rate of sampling will be improved proportional to the number of parallel chains in your run.

Implementation details
^^^^^^^^^^^^^^^^^^^^^^
The implementation algorithm can be found in Andrieu and Thoms, Stat Comput 18: 343–373 (2008). The algorithm uses a random walk like MCMC during the training period. While in the training period data is collected to determine the covariance of the posterior. Once the training phase is completed real time on the fly calculation of the diffusivity and covariance is performed for the remaining iterations.
Note: as stated in the Metropolis-Hastings description if a uniform or loguniform prior is used, the prior does not affect the result other than to confine the distribution within the specified range. If a normal or lognormal prior is used, the prior does affect the probability of accepting each proposed move, and therefore the choice of prior affects the final sampled probability distribution.

A proposed move that would take a ``uniform_var`` or ``loguniform_var`` outside its box is rejected, not reflected back inside as the optimizers and Metropolis-Hastings do. The posterior is zero outside the box, so such a move is rejected with certainty: the chain stays where it is for that iteration, and no simulation is run for it. Reflection is not used here because it keeps the sampled distribution exact only for a proposal without correlations between parameters, and the proposal this algorithm adapts to is a correlated one. These rejections count as iterations toward ``max_iterations`` and as rejections in the acceptance rate that the step size is tuned against, so when the posterior presses against a bound the run performs fewer simulations than iterations, and the step shortens until 23.4% of all proposals, those leaving the box included, are accepted (the rate the adaptation aims for). At ``verbosity = 2`` the acceptance rate is printed together with the number of proposals that left the box.


.. _alg-dream:


DREAM
-----

Algorithm
^^^^^^^^^
**D**\ iffe\ **R**\ ential **E**\ volution **A**\ daptive **M**\ etropolis (DREAM), described in [Vrugt2016]_, is an
MCMC approach for estimating the joint probability distribution of a model's free parameters.  DREAM combines features
from traditional Bayesian MCMC (e.g. the Metropolis-Hastings acceptance criterion) and differential evolution (parameter
recombination).  DREAM accelerates convergence of the MCMC and facilitates sampling of multimodal distributions.

PyBNF implements the DREAM(ZS) variant, which draws proposal donors from a growing external archive of past states
rather than from the current chain population.  This allows efficient sampling with as few as 3--5 chains regardless
of the number of parameters.

Variants and how to invoke them
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

PyBNF's DREAM is a **single engine with two orthogonal configuration axes** — the
*proposal operator* (the ``proposal`` key) and the *evaluation protocol* (the
``n_try`` key) — so the DREAM-family variants are configuration points rather than
separate algorithms. The named variants are the products of the two axes:

.. list-table::
   :header-rows: 1
   :widths: 26 12 34 28

   * - Variant
     - Published?
     - How to invoke
     - Reference
   * - DREAM(ZS)
     - yes
     - ``job_type = dream`` (defaults ``proposal = de``, ``n_try = 1``)
     - [terBraak2008]_, [Vrugt2016]_
   * - MT-DREAM(ZS)
     - yes
     - ``job_type = dream``, ``n_try = k`` (:math:`k > 1`)
     - [Laloy2012]_
   * - DREAM(KZS)
     - yes
     - ``job_type = dream``, ``proposal = kalman``
     - [Zhang2020]_
   * - P-DREAM (Preconditioned DREAM)
     - no (PyBNF)
     - ``job_type = p_dream`` (equivalently ``dream`` with ``proposal = whitened``)
     - preconditioning after [Haario2001]_
   * - MT-P-DREAM
     - no (PyBNF)
     - ``proposal = whitened``, ``n_try = k`` (:math:`k > 1`)
     - —

The first three are published variants — all present in Vrugt's reference
`DREAM-Suite <https://github.com/jaspervrugt/DREAM-Suite>`_. The last two are
PyBNF's own: **P-DREAM** applies the adaptive-covariance preconditioning idea of
[Haario2001]_ to DREAM(ZS)'s differential-evolution proposal (a distinct proposal
operator, described under :ref:`Preconditioned DREAM <alg-p_dream>` below, not a
re-tuning of existing keys), and **MT-P-DREAM** is the multi-try protocol composed
over that preconditioned operator. The ``kalman`` operator is single-try only, so
``proposal = kalman`` with ``n_try > 1`` is rejected at startup.

Independently of ``proposal``, a **snooker** update ([terBraak2008]_) is mixed in
each generation at probability ``snooker_prob`` (see *Proposal mechanisms* below)
and composes with every proposal operator.

Parallelization
^^^^^^^^^^^^^^^
DREAM uses parallel MCMC chains evaluated synchronously in generations.  After all chains in a generation are evaluated,
the Metropolis-Hastings acceptance criterion is applied, and new proposals are generated for the next generation.

Proposal mechanisms
^^^^^^^^^^^^^^^^^^^
Under the default ``proposal = de`` operator, DREAM mixes two update types each generation, selected randomly with
probability controlled by the ``snooker_prob`` configuration key (default 0.1 for snooker, remainder for parallel
direction). (The ``proposal`` key selects the base, non-snooker operator — ``de``, ``whitened``, or ``kalman``, per
*Variants and how to invoke them* above; the snooker mix-in composes with all of them. The ``whitened`` and ``kalman``
operators replace the parallel-direction update below with their own; see :ref:`Preconditioned DREAM <alg-p_dream>` and
*Kalman-inspired proposal* below.)

**Parallel direction update.** The proposal for chain :math:`X` on iteration :math:`i` is:

.. math::

   X_{i+1} = X_i + \zeta + (1 + \lambda)\,\gamma \sum_{j=1}^{\delta}\left(Z_{a_j} - Z_{b_j}\right)

where :math:`Z_{a_j}` and :math:`Z_{b_j}` are pairs of states drawn from the external archive, :math:`\delta` is the
number of chain pairs (``delta``, default 1), :math:`\zeta \sim \mathcal{N}(0, \sigma_\zeta)` is a small normal
perturbation, :math:`\lambda \sim \mathcal{U}(-\lambda_0, \lambda_0)` is a uniform perturbation, and :math:`\gamma` is
the jump rate.  By default, :math:`\gamma` is set adaptively to :math:`2.38/\sqrt{2\delta d'}` where :math:`d'` is the
number of dimensions selected by the crossover mask (this can be overridden by setting ``step_size`` explicitly).
With probability ``gamma_prob`` (default 0.1), a mode jump is performed by setting :math:`\gamma = 1` and updating all
dimensions.

**Snooker update** ([terBraak2008]_). Projects archive points onto the line through the current chain state and a
reference archive point, then jumps along that axis with :math:`\gamma_s \sim \mathcal{U}(1.2, 2.2)`.  The acceptance
criterion includes a Hastings correction factor :math:`\left(\|X_p - Z_c\| / \|X - Z_c\|\right)^{d-1}` to maintain
detailed balance.

Multi-try (MT-DREAM(ZS))
^^^^^^^^^^^^^^^^^^^^^^^^^
With ``n_try = k > 1`` ([Laloy2012]_), each chain draws :math:`k` candidate proposals per generation instead of one,
selects one in proportion to its posterior importance weight, and accepts it over the current state with a multiple-try
Metropolis ratio evaluated against a :math:`(k-1)`-point reference set drawn from the winner (the :math:`k`-th reference
is the current state) — :math:`2k-1` evaluations per chain per generation. Multiple tries per generation raise the
per-generation acceptance rate and help parameter-rich or strongly correlated posteriors mix. ``n_try = 1`` (the
default) is the classic single-try engine. Multi-try composes with the ``de`` and ``whitened`` proposals and with the
snooker update.

Kalman-inspired proposal (DREAM(KZS))
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
Setting ``proposal = kalman`` ([Zhang2020]_) steers each proposal toward the data during an initial burn-in window,
using a Kalman gain built from the archive's parameter-to-model-output cross-covariance:

.. math::

   X_p = X_i + (1 + \lambda)\, K\, \left(d - f(X_i) + \varepsilon\right) + \zeta,
   \qquad K = C_{ZY}\left(C_{YY} + R\right)^{-1}

where :math:`d` is the observed data, :math:`f(X_i)` the current model output, :math:`C_{ZY}` and :math:`C_{YY}` the
parameter–output and output–output covariances estimated from an ensemble drawn from the archive,
:math:`R = \mathrm{diag}(\sigma^2)` the Gaussian measurement covariance, and :math:`\varepsilon \sim \mathcal{N}(0, R)`
a perturbed-observations draw. This accelerates burn-in on informative, mildly non-linear problems. The Kalman jump
deliberately breaks detailed balance, so it is confined to the first ``kalman_burnin_frac`` (default 0.3) of
``burn_in``; after the window the chain reverts to the ``de`` proposal for a reversible sampling phase. Because it forms
:math:`R` from a Gaussian measurement model, ``proposal = kalman`` requires a linear-scale Gaussian likelihood objective
(``chi_sq`` or ``chi_sq_dynamic``) and ``n_try = 1``; any other objective or ``n_try > 1`` is rejected at startup.

Subspace sampling
^^^^^^^^^^^^^^^^^
DREAM incorporates subspace sampling in parameter space via a crossover mechanism.  A set of crossover probabilities
is defined by ``crossover_number`` (default 3), giving values :math:`\{1/n_\mathrm{CR}, 2/n_\mathrm{CR}, \ldots, 1\}`.
One value is drawn each iteration and determines which parameters are updated.  During the first half of burn-in, the
crossover selection probabilities are adapted based on the standardized Euclidean distance traveled by each crossover
value, then frozen for the remainder of the run.

ZS archive
^^^^^^^^^^
The external archive is initialized with ``archive_size`` random draws from the prior (default :math:`10d` where
:math:`d` is the number of parameters).  Every ``archive_thin_rate`` generations (default 10), the current chain states
are appended to the archive.  This constitutes diminishing adaptation, ensuring ergodicity.

Convergence diagnostics
^^^^^^^^^^^^^^^^^^^^^^^
Every 10 iterations, the rank-normalized split-:math:`\hat{R}` statistic is computed and reported
([Vehtari2021]_).  This diagnostic splits each chain in half, rank-normalizes the values to normal scores, and
computes :math:`\hat{R}` on both the ranked and folded (absolute deviation from median) values.  The maximum across
location and scale :math:`\hat{R}` is reported for each parameter.  Values near 1.0 indicate convergence; values above
1.01 suggest the chains have not yet mixed.

If ``rhat_threshold`` is set to a positive value (e.g. 1.05), the algorithm will automatically stop sampling once all
parameters have :math:`\hat{R}` below the threshold. It is checked only once the run has recorded a draw (for
``am``, once a draw has also reached ``combined_params.txt``, after ``burn_in + adaptive``), so a stop never leaves
``samples.txt`` empty.

Outlier chain detection
^^^^^^^^^^^^^^^^^^^^^^^
During burn-in, outlier chains are detected every 10 iterations and reset to copies of randomly selected non-outlier
chains.  Two detection methods are available via the ``outlier_method`` key:

- ``iqr`` (default): Flags chains whose mean log-posterior (over the last 50% of history) falls below
  :math:`Q_{25} - 2 \cdot \mathrm{IQR}`.
- ``grubbs``: Applies the Grubbs test at significance level :math:`\alpha = 0.01` to detect a single minimum outlier.


.. _alg-p_dream:


Preconditioned DREAM
--------------------

Algorithm
^^^^^^^^^
Preconditioned DREAM (``job_type = p_dream``, equivalently ``job_type = dream``
with ``proposal = whitened``) is :ref:`DREAM(ZS) <alg-dream>` with its proposals
computed in a covariance-whitened parameter space. The preconditioning transform
is estimated from the sampled history and adapted as sampling proceeds (after a
``precondition_adapt``-iteration warmup during which plain DREAM proposals are
used), so the differential-evolution donor moves are scaled and rotated to the
geometry of a correlated posterior rather than the raw parameter axes. On
posteriors with strong parameter correlations this markedly improves mixing over
plain DREAM; on well-conditioned posteriors it reduces to DREAM(ZS).

This is PyBNF's own construction rather than a published, named DREAM variant: it
applies the adaptive-covariance idea of [Haario2001]_ (adaptive Metropolis) to
DREAM(ZS)'s differential-evolution proposal. It is a distinct proposal *operator*
— it replaces the parallel-direction update with a whitened one — not merely a
combination of existing configuration keys.

Parallelization
^^^^^^^^^^^^^^^
As with :ref:`DREAM <alg-dream>`, the chains advance synchronously: one generation
of all chains is proposed and scored together, and the shared ZS archive and the
preconditioning estimate are updated between generations.

Applications
^^^^^^^^^^^^
Sampling posteriors with strongly correlated parameters, where an axis-aligned or
isotropic proposal mixes slowly.


.. _alg-hmc:


Hamiltonian Monte Carlo (NUTS)
------------------------------

Algorithm
^^^^^^^^^
Hamiltonian Monte Carlo (HMC), via the No-U-Turn Sampler (NUTS) [Hoffman2014]_, is a
**gradient-based** Bayesian sampler. Where the other samplers propose moves blindly and accept or
reject them, HMC follows the gradient of the log-posterior, so it mixes far more efficiently on
correlated, curved, or high-dimensional posteriors. PyBNF drives NUTS through the
`blackjax <https://blackjax-devs.github.io/blackjax/>`_ library and uses HMC as a **reference
sampler** — a gradient-quality yardstick against which the gradient-free samplers (``am`` /
``dream`` / ``p_dream``) are benchmarked on hard geometries.

HMC needs a differentiable log-density, so it runs **only on a closed-form analytical objective**:
a built-in target (``objective = banana, …``) or an inline ``objective = expression`` (see
:ref:`Analytical and user-defined objectives <analytical_objectives>`), including a data-bound
curve fit. It does **not** run on a simulator (BNGL / SBML) model, nor on ``objective = callable``
(a general Python callable is not differentiable); those cases raise a clear error pointing back to
the gradient-free samplers. Select it with ``job_type = hmc`` (requires :ref:`edition <edition>`
``>= 2``).

The same closed-form objective is automatically differentiated with `JAX <https://jax.dev>`_:
the expression compiled for the score path is also lambdified to a JAX function whose gradient
``jax.grad`` produces exactly, so the sampler and the score path can never drift. The full prior
catalog composes — each family contributes a JAX log-density — and constrained parameters
(positive, bounded, log-scaled) are sampled through an unconstraining bijection, so NUTS explores an
unbounded space and never hits a support wall.

Each chain runs an independent NUTS run with window adaptation (dual-averaging step size + mass
matrix) over ``num_warmup`` steps, then keeps ``num_samples`` near-independent draws; the draws are
written in the standard samples format, so the convergence diagnostics, the credible-interval
output, and the :ref:`ArviZ bridge <output_inference_data>` all apply unchanged.

Parallelization
^^^^^^^^^^^^^^^
``population_size`` sets the number of independent chains. Each analytical NUTS chain is a tight
in-process numeric loop, so the chains run as independent blackjax runs rather than through the
per-evaluation dask dispatch the simulator samplers use.

Reliability
^^^^^^^^^^^
Alongside the rank-normalized split-:math:`\hat{R}` and bulk/tail ESS shared with the other samplers
([Vehtari2021]_), HMC reports the **number of divergent transitions** per chain — a NUTS-specific
signal that the integrator could not traverse a region (too sharp a curvature for the tuned step
size). A nonzero divergence count, like a high :math:`\hat{R}`, means the draws are not yet
trustworthy: tighten ``target_accept`` (e.g. to 0.95, which shrinks the step size) and re-run.

Installation
^^^^^^^^^^^^
HMC needs the optional gradient stack (JAX + blackjax)::

    pip install pybnf[jax]

The gradient-free samplers need no extra. Requires Python with JAX support.


.. _alg-lwf:


Liu–West filter
---------------

Algorithm
^^^^^^^^^
The Liu–West filter (``job_type = lwf``) forecasts count data that arrive one interval at a time
from a mechanistic model. Instead of refitting at each new row, it carries a weighted population of
particles, each with a value of every free parameter and its own model state: a bootstrap filter
[Gordon1993]_ whose free parameters move by the kernel of Liu and West [LiuWest2001]_. It starts
from a prior draw (a Latin hypercube over the bounded parameters under the default
``initialization = lh``), each particle at its initial state at :math:`t = 0`, and assimilates row
:math:`k`, at :math:`t_k`, in four steps.

1. **Move** each free parameter :math:`j` that the kernel moves, in every particle :math:`i`:

   .. math::

      x'_{ij} = a_j x_{ij} + (1 - a_j)\, m_j + h_j (L z_i)_j, \qquad a_j = \sqrt{1 - h_j^2}

   with :math:`m` and :math:`L L^\top` the weighted mean and covariance, :math:`z_i` standard
   normal, and :math:`h_j` ``lwf_jitter`` (default 0.15) or the parameter's
   ``lwf_parameter_jitter``. :math:`x` is the logit of the position in the box for a parameter with
   reflecting bounds on both sides under ``lwf_bounds = logit`` (the default), else the sampling
   space value, folded back into the box. Each variance is floored at :math:`10^{-12}` times its
   variance over the initial population, and a covariance that cannot be factored gives
   independent noise, with a warning. A parameter that acts only through the initial state is
   never moved; the run summary names it.
2. **Integrate** each particle's carried state over :math:`[t_{k-1}, t_k]`, with :math:`t_0 = 0`.
   The segments integrate at bngsim's default tolerances, as an ordinary edition-2 fit of the same
   configuration does; a ``model:`` line's ``atol:`` or ``rtol:`` is refused.
3. **Weigh** each particle by the term an ordinary fit of the same configuration scores for the
   row, the negative binomial with the increase of the cumulative column as its mean and the
   particle's dispersion :math:`r_i`:
   :math:`w_i \leftarrow w_i \, p\left(y_k \mid C_i(t_k) - C_i(t_{k-1}),\ r_i\right)`. A particle
   that fails to integrate, or predicts no increase against a positive count, gets weight 0; a
   ``nan`` row is integrated over but not scored. The row's log evidence,
   :math:`\log \sum_i w_i\, p_i` with the weights before the row, is recorded.
4. **Resample** systematically [Kitagawa1996]_ [Carpenter1999]_ when the **weight ESS**,
   :math:`1 / \sum_i w_i^2` [Kong1994]_, falls below ``lwf_resample_threshold`` (default 0.5)
   times ``lwf_particles`` (default 4000).

After the last row, each particle of an equal-weight resample is integrated
``lwf_forecast_intervals`` (default 4) steps on, its parameters held, and a count is drawn for each
step from the same negative binomial. If no particle can explain a row, the run writes its outputs
through the last row it assimilated, with no forecast, and stops with an error naming the row.

.. _alg-lwf-sample:

A forecasting sample, not a posterior
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
Because :math:`a_j^2 + h_j^2 = 1`, the move keeps each moved parameter's weighted mean and variance
in its working space (barring the floor, the independent-noise fallback and the fold), so the kernel
adds no spread of its own. The move is nonetheless a transition: a particle keeps the state its
earlier parameter values produced, so the weights are those of a model whose free parameters drift
by the kernel at every row. That drift is an assumption of the model the filter samples, not a
mechanism that makes the population follow a change in the process. The output is therefore a
**forecasting sample** of that model, not the posterior of fixed parameters that :ref:`am <alg-am>`
samples: its spread does not shrink toward that posterior as particles are added, and its log
evidence cannot be compared with a fixed-parameter model's. Every output file and the run summary
say so. :math:`h` is a **modelling choice**, how fast the free parameters may drift, not a numerical
setting whose effect fades with more particles; :math:`h = 0` is refused.

Outputs
^^^^^^^
Under ``Results/LWF/``, each file saying at its top that it is a forecasting sample:

* ``parameters.txt``: an equal-weight resample after the last row assimilated, in own units;
* ``parameters_by_row.txt``: weighted means and 2.5, 50 and 97.5 percent quantiles after each row;
* ``predicted_counts.txt``: the expected count at each row along each written particle's lineage;
* ``weight_ess.txt``: per row, the weight ESS, whether it resampled, particle counts, log evidence;
* ``forecasts.txt``: a forecast count per written particle and forecast interval;
* ``summary.txt``: the run summary, which is also printed.

Parallelization
^^^^^^^^^^^^^^^
One run integrates in the PyBNF process, since an update needs every weight before it resamples, so
PyBNF starts no cluster. ``lwf_independent_runs = N`` filters :math:`N` **independent runs**, each
from its own prior draw on its own random streams (run 0 is the single run), as tasks on a local
cluster of one worker per run, at most the CPUs the job holds (``parallel_count`` lowers it),
writing byte for byte what the same runs write in sequence, under ``Results/LWF/run_<r>/``. The combined files stack each run's
equal-weight resample in run order, whatever its log evidence, when every run reached the same row.
``-t``, ``-s`` and the cluster keys are refused.

.. _alg-lwf-continue:

Random streams, the state file and continuation
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
Every draw comes from ``random_seed`` through a stream keyed on the independent run, the purpose
and the row's time, never on its position, so the same seed writes the same files and appending
rows leaves earlier updates unchanged. After its prior draw and every row, each run writes a
**state file** (``lwf_state_file``, by default ``lwf_state.npz`` in ``output_dir``, ``_<r>`` before
the extension for run :math:`r` of several) holding the particles, their states and weights, the
history, the rows assimilated and a fingerprint of everything that shapes the arithmetic. Each
write is renamed over the old file, so an interrupted write leaves the previous state whole.

When a new row arrives, append it to the data and run again with ``lwf_continue = 1`` and ``-o``:
each run assimilates only the rows after those its state file holds, and writes byte for byte what
an uninterrupted run writes. This is also the remedy after a wall-time stop, and after a degenerate
update once the row is corrected, unless another run already assimilated that row. With no
``random_seed`` line it continues with the seed the state file holds. Before any run starts, a
continuation is refused, naming the cause, when a state file is missing, unreadable, damaged or of
another run, when its fingerprint differs (the PyBNF version, the bngsim version and its build
commit where the install publishes one, model, priors, noise model, jitter, particles, seed and
more, but not ``lwf_forecast_intervals``), or when a row it
assimilated has changed or is gone. ``-r`` is refused.

.. _alg-lwf-budget:

Wall-time budget
^^^^^^^^^^^^^^^^
``wall_time_fit`` is checked before each row. A row in progress is finished first, and the stopped
run still draws its forecast, so the budget may be overrun by one row, ``lwf_particles`` segment
integrations, plus the forecast, ``lwf_forecast_intervals`` times ``lwf_particles`` segments per
independent run; each segment is bounded by ``wall_time_sim`` (one hour unless the key is written;
``wall_time_sim = 0`` removes the bound). When the budget is
spent, the run writes what an uninterrupted run writes, through its last assimilated row, with the
forecast starting at that row rather than at the end of the data; ``Results/stop_reason.txt`` says
why it stopped (ADR-0093), and ``main()`` records the phase as ``wall_time_expired`` in
``Results/method_chain.json``. ``lwf_continue = 1`` then finishes the job.

What it refuses
^^^^^^^^^^^^^^^
Everything a configuration declares that the filter does not honour is refused by name at load:

* edition 1, and anything but one ``.bngl`` model on the bngsim ``.net`` path;
* a model file whose actions are not only its network definition, refused at load by the edition-2
  rule before the filter runs (ADR-0152);
* anything but one ODE time-course ``experiment:`` line with one data file of one data column;
* conditions, mutants, pre-equilibration, constraints, measurement models, ``normalization``,
  ``time_error`` and ``postprocess``, and the analytical-objective keys ``expression``,
  ``callable`` and ``data``;
* any observation model but ``neg_bin`` at ``location = mean`` on the cumulative column, with the
  dispersion fitted or fixed (the :ref:`key reference <lwf_keys>`), since the forecast draws counts
  from the negative binomial parameterized by its mean; a fixed dispersion outside 1e-6 to 1e12,
  or a fitted one whose prior reaches below 0 or above 1e12, since the forecast draw is wrong far
  outside that range; and ``neg_bin_r`` unless ``objective = neg_bin`` reads it;
* a job with no free parameter, in which every particle is the same model;
* a prior with finite support but no reflecting bounds; start points, ``initial_value`` and
  ``starting_params``, since the initial population must be a prior draw for the weights to be
  likelihood times prior
  (``initialization_distribution`` is reported as unused for the same reason);
* ``population_size`` other than 1, and ``parallel_count`` with one run or below 1;
* ``refine`` or ``bootstrap`` set to anything but 0, which ``main()`` would act on,
  ``noise_profiling`` or ``linear_profiling`` set to anything but 0, since the filter profiles
  nothing, and the cluster keys, since Independent Runs use the local cluster;
* ``lwf_jitter`` when no parameter would use it: every moved parameter has its own
  ``lwf_parameter_jitter`` line, or the kernel moves none;
* rows not one step apart, the first one step after :math:`t = 0` (a missing one is a ``nan`` row),
  and a count below 0 or not finite.

A global key the filter does not read, ``save_best_data`` or ``max_iterations`` say, is reported as
unused and ignored, as under any job type (ADR-0014).

Applications
^^^^^^^^^^^^
Forecasting a growing count series from a mechanistic model; lesson
`50_liu_west_filter <https://github.com/lanl/PyBNF/tree/main/examples/tutorial/50_liu_west_filter>`__
is a worked example. To estimate parameters or their uncertainty, use an optimizer or MCMC.


.. _alg-sim:

Simplex
-------

Algorithm
^^^^^^^^^
Simplex is a local search algorithm that operates solely on objective evaluations at single points (i.e. it does not require calculation of gradients). The algorithm maintains a set on N+1 points in N-dimensional parameter space, which are thought of as defining an N-dimensional solid called a *simplex*. Individual points may be reflected through the lower-dimensional solid defined by the other N points, to obtain a local improvement in objective function value. The simplex algorithm has been nicknamed the "amoeba" algorithm because the simplex crawls through parameter space similar to an amoeba, extending protrusions in favorable directions.

Parallelization
^^^^^^^^^^^^^^^
The PyBNF Simplex implementation is parallel and synchronous. Synchronization is required at the end of every iteration. Parallelization is achieved by simultaneously evaluating a subset of the N+1 points in the simplex, where N is the number of free parameters. One simplex evaluates min(``population_size``, N-1) points per iteration -- never fewer than 1 -- so a single search can take advantage of at most that many processors. Running several starts concurrently with ``n_starts`` multiplies it: ``n_starts`` x min(``population_size``, N-1) points are in flight at once. 


Implementation details
^^^^^^^^^^^^^^^^^^^^^^
PyBNF implements the parallelized Simplex algorithm described in [Lee2007]_. 

The initial simplex consists of N+1 points chosen deterministically based on the specified step size (set with the ``simplex_step`` and ``simplex_log_step`` keys, or for individual parameters with the ``var`` and ``log_var`` keys). One point of the simplex is the specified starting point for the search. The other N points are obtained by adding the step size to one parameter, and leaving the other N-1 parameters at the starting values.


.. figure:: simplex.png
   :width: 200px
   :align: center
   :figclass: align-center

   Illustration of the simplex algorithm, modifying point P on a 3-point simplex in 2 dimensions

Each iteration, we operate on the k worst points in the simplex, where k is min(``population_size``, N-1). For each point P, we  consider the hyperplane defined by the other N points in the simplex (blue line). Let d be the distance from P to the hyperplane. We evaluate point P\ :sub:`1` obtained by reflecting P through the hyperplane, to a distance of d \* ``simplex_reflect`` on the other side. Depending on the resulting objective value, we try another point in the second phase of the iteration. Three cases are possible.

1) The new point is better than the current global minimum: We try a second point continuing in the same direction for a distance of d \* ``simplex_expansion`` away from the hyperplane (P\ :sub:`2,1`).
2) The new point is worse than the global minimum, but better than the next worst point in the simplex: We don't try a second point.
3) The new point is worse than the next worst point in the simplex: We try a second point moving closer to the hyperplane. If P was better than P\ :sub:`1`, we try a point a distance of d \* ``simplex_contraction`` from the hyperplane in the direction of P (P\ :sub:`2,3a`). If P\ :sub:`1` was better than P, we instead try the same distance from the hyperplane in the direction of P\ :sub:`1` (P\ :sub:`2,3b`).

In all cases, P in the simplex is set to the best choice among P, P\ :sub:`1`, or whichever second point we tried.

If in a given iteration, all k points resulted in Case 3 and did not update to P\ :sub:`2,3a` or P\ :sub:`2,3b`, the iteration did not effectively change the state of the simplex. Then, we contract the simplex towards the best point: We set each point P to ``simplex_contract`` \* P0 + (1 - ``simplex_contract``) \* P, where P0 is the best point in the simplex.

Applications
^^^^^^^^^^^^
Local optimization with the simplex algorithm is useful for improving on an already known good solution. In PyBNF, the most common application is to apply the simplex algorithm to the best-fit result obtained from one of the other algorithms. You can automatically refine your final result with the simplex algorithm by setting the ``refine`` key to 1, and setting simplex config keys in addition to the config for your main algorithm.

It is also possible to run the Simplex algorithm on its own, using a custom starting point. In this case, you should use the ``var`` and ``log_var`` keys to specify your known starting point.


.. _refinement:

Refinement (choosing a local optimizer)
---------------------------------------
PyBNF offers two groups of local optimizers for the post-fit polish step
(``refine = 1``). Set ``refine_method`` to choose one; only the chosen optimizer's
config keys are read. Each also runs standalone as its own ``job_type``.

**Derivative-free**, usable with any model: `Simplex`_ (``sim``, the default,
backward-compatible), `Powell`_ (``powell``), and `CMA-ES`_ (``cmaes``). Started
standalone from a single point given with the ``var`` / ``logvar`` keys. CMA-ES
additionally runs standalone as a *global* optimizer over a bounded ``uniform_var``
/ ``loguniform_var`` box (see `CMA-ES`_).

**Gradient-based**, for models that supply sensitivities: ``gntr``
(Fisher/Gauss-Newton trust region), ``lbfgs`` (L-BFGS-B), ``trf`` (trust-region
least-squares), and ``ms`` (multiple shooting). Searching globally and then polishing
with one of these is usually the quickest way to converge an ODE model, since each
step uses the exact derivative of the objective instead of inferring curvature from
objective values alone. Which models and objectives are supported, and what happens
when one is not, is covered under :ref:`Gradient-based optimization <alg-gradient>`.

The derivative-free three need only objective values, which suits PyBNF's
black-box, often-noisy simulator objectives. As rough guidance:

* **Simplex** — the long-standing default; a robust, low-overhead amoeba search.
* **Powell** — conjugate-direction line minimization; often converges faster than
  Simplex on smooth, well-behaved objectives.
* **CMA-ES** — adapts a full covariance model of the search distribution, so it is
  the most robust of the three on ill-conditioned or rotated (correlated)
  objectives, at the cost of more evaluations per step. Being population-based, it
  also parallelizes across the whole generation.
* **A gradient method** (``gntr``, ``lbfgs``, ``trf``, ``ms``) — the fastest polish
  when the model supplies sensitivities, since it converges on curvature computed
  from derivatives rather than estimated from objective values. Not available for
  models or objectives outside the gradient path.


.. _alg-powell:

Powell
------

Algorithm
^^^^^^^^^
Powell's method is a derivative-free local optimizer that minimizes the objective
by a sequence of one-dimensional line minimizations along a set of search
directions (initially the coordinate axes). After each cycle of line searches it
may replace one direction with the net direction of the cycle's progress, building
up *conjugate* directions that give quadratic convergence on a quadratic bowl
([Powell1964]_; see also [NumericalRecipes]_). PyBNF performs each line
minimization by **bracketing** the minimum (geometric expansion from
``±powell_step``) and refining it with **Brent's method** (parabolic interpolation
with a golden-section fallback) to ``powell_line_tol``. This follows long, curved,
non-quadratic valleys and adapts its step length, where a single fixed-step
parabola would stall. The line search is confined to the parameter box, so when
refining a bounded fit a minimum that lies past a bound is found on the boundary.

Parallelization
^^^^^^^^^^^^^^^
Powell is fundamentally serial — each line-search evaluation depends on the
previous, so the bracketing + Brent search runs one objective evaluation at a
time. (CMA-ES is the derivative-free optimizer that evaluates a whole generation
in parallel.) The search runs in the parameter sampling space (log-scaled for log
parameters), so a step is geometric for a log parameter.

Applications
^^^^^^^^^^^^
Use Powell to refine an already-good solution (``refine = 1`` with
``refine_method = powell``), or standalone (``job_type = powell``) from a starting
point given with the ``var`` / ``logvar`` keys. Tune ``powell_step`` (initial
bracketing step), ``powell_line_tol`` (1-D line-minimum precision),
``powell_stop_tol`` (per-cycle convergence), and ``powell_max_iterations`` (cycle
budget; defaults to ``max_iterations``).


.. _alg-cmaes:

CMA-ES
------

Algorithm
^^^^^^^^^
The Covariance Matrix Adaptation Evolution Strategy ([Hansen2001]_) is a
derivative-free, population-based optimizer. Each generation it samples
``population_size`` candidate parameter sets from a multivariate normal
distribution and, from the best of them, updates the distribution's mean, overall
step size, and full covariance matrix. Adapting the covariance lets the search
stretch and rotate to match the local objective geometry, which makes CMA-ES
notably robust on ill-conditioned and correlated problems.

Parallelization
^^^^^^^^^^^^^^^
Synchronous and population-based: every candidate in a generation is evaluated in
parallel, then the distribution is updated. Like the other start-point optimizers
it searches in the parameter sampling space (log-scaled for log parameters).

Applications
^^^^^^^^^^^^
Use CMA-ES to refine a result (``refine = 1`` with ``refine_method = cmaes``) or
standalone (``job_type = cmaes``). Standalone, it accepts either of two starts:

* a single starting **point** given with the ``var`` / ``logvar`` keys (local
  search, like Simplex and Powell); or
* a bounded **box** given with the ``uniform_var`` / ``loguniform_var`` keys —
  its *global-start* mode. CMA-ES begins at the box center (or, if you name one,
  at the :ref:`start_point <start_point>`) and seeds its covariance with the
  per-coordinate box widths, so the first generation spans the
  whole box; candidates are reflected back into the box. Because covariance
  adaptation makes CMA-ES one of the strongest general-purpose black-box global
  optimizers, this is the recommended way to run it as a primary search (the
  ergonomics of ``de`` / ``pso``, with covariance adaptation). Use ``var`` /
  ``logvar`` only with a single value per parameter, and ``uniform_var`` /
  ``loguniform_var`` only with bounds — do not mix the two.

The population size is ``population_size`` (at least 4) and the generation budget
is ``max_iterations``. ``cmaes_sigma0`` sets the initial step size — in point-start
mode an absolute step in the sampling space, in box mode a fraction of each box
width — and ``cmaes_stop_tol`` the convergence threshold on the search
distribution's spread. As a refiner the start is always the injected best fit.

Restart for multimodal search
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
A single CMA-ES run descends into the one basin its start lands in, so on a
multimodal objective it reaches only a local minimum. Setting ``cmaes_restarts >
0`` (global-start / box mode only) turns on the standard multimodal-CMA-ES
**restart**: each time a run *finishes* by converging or reaching its optional
``cmaes_run_maxgen`` cap — as distinct from spending the whole ``max_iterations``
budget — CMA-ES reinitializes from a fresh random point with a rescaled population and
keeps searching, keeping the best fit across all runs. That point is drawn exactly the way
a population algorithm draws its initial parameter sets, so
:ref:`initialization_distribution <initialization_distribution>` governs it: from each
parameter's prior by default, or uniformly over each parameter's bounds with
``initialization_distribution = bounds``. With an informative prior the two differ sharply
— a restart drawn from the prior stays near its mode, which is rarely what a restart is
wanted for — so set ``bounds`` when you want restarts to cover the declared box.
``cmaes_restart_strategy = ipop`` grows the population geometrically each
restart (a progressively broader global search, [AugerHansen2005]_);
``cmaes_restart_strategy = bipop`` interleaves that with a small-population regime,
balancing broad and fine-grained search across the budget ([Hansen2009]_). This is
the recommended setting for a primary global search over a multimodal landscape.

Stochastic models
^^^^^^^^^^^^^^^^^
CMA-ES reads only the ordering of its population, and a stochastic simulation gives a
different objective value every run, so when that noise is comparable to the real
differences between candidates the ordering is partly random. When a model is stochastic
CMA-ES therefore measures how reliable each generation's ranking is
([HansenNiederberger2009]_): it runs a few of the generation's candidates again at fresh
seeds and compares how far they move in the ranking with how far pure noise would move
them. While the ranking is unreliable it simulates every
candidate more times, ranks each on its average, and holds the step size up instead of
letting the noise shrink it; when the ranking is reliable it drops the extra simulations
again. ``cmaes_noise_handling`` turns this off and ``cmaes_noise_max_evals`` caps the
simulations per candidate. A deterministic model never re-simulates anything. The reported
best fit is then settled by the end-of-fit confirmation stage
(:ref:`best_fit_confirmation`), which re-runs the top parameter sets.
Set ``cmaes_run_maxgen`` to bound every individual run (initial and restarted) to a
fixed number of generations. Reaching that cap yields to the next restart while one
remains, ensuring a run that keeps making slow progress in one basin cannot monopolize
the global ``max_iterations`` budget. It is unset by default, preserving the existing
unbounded-per-run behavior; BIPOP small runs keep their own automatic, possibly smaller,
evaluation-balancing cap.

A run also finishes when it stops improving: ``cmaes_tolfun`` is the stagnation
tolerance, the smallest range of the best objective across the last
``10 + ceil(30 × (number of parameters) / population_size)`` generations that still
counts as progress. Because it measures the objective and ``cmaes_stop_tol`` measures a
step in parameter space, the two have no common scale — set ``cmaes_tolfun`` to the
objective improvement per window you consider alive, and leave ``cmaes_stop_tol`` at the
convergence step you actually mean. Unset, ``cmaes_tolfun`` is derived from the objective spread PyBNF measures across the
first generation's population, so one default means the same thing on problems whose
objectives differ by many decades, and the run logs the value it chose (#653).


.. _alg-gradient:


Gradient-based optimization
---------------------------

For edition-2 fits of ODE-network models, PyBNF offers three gradient-based
optimizers driven by exact forward parameter sensitivities:

* ``job_type = trf`` — a trust-region least-squares method (Trust-Region
  Reflective), for objectives that are a sum of squared residuals;
* ``job_type = lbfgs`` — a quasi-Newton method (L-BFGS-B) that minimizes a scalar
  objective from its analytic gradient; and
* ``job_type = gntr`` — a general-objective Fisher/Gauss-Newton trust-region method
  that gives ``trf``'s trust-region step quality for the general-NLL objectives ``trf``
  refuses (an estimated noise scale, the Laplace / count families, constrained fits),
  using an expected-Fisher Hessian built from the same sensitivities.

All three converge far faster than the metaheuristics near a good fit, and the same
sensitivity machinery drives profile-likelihood identifiability analysis
(``job_type = profile_likelihood``), :ref:`optimal experimental design
<experimental_design>` (``job_type = design``, which says what to measure next), and
:ref:`multiple shooting <multiple_shooting>`
(``job_type = ms``) — which changes the fit's *transcription* rather than its search,
cutting each time course into segments joined by continuity constraints so that a long
horizon stops hiding the answer from every optimizer. These methods, the noise families and
constraints they support, and the capability gate that decides when a gradient fit
is possible are documented in full on the :ref:`gradient-based fitting
<gradient_fitting>` page.


.. _alg-check:


Model checking
--------------

``job_type = check`` (``fit_type = check`` in the legacy edition) is a first-class checking
method rather than a search: it evaluates the objective value and constraint
satisfaction for a given set of parameter values without exploring parameter
space. Use it to verify that a model satisfies a set of qualitative properties
(:ref:`constraints <con-file>` / BPSL) or to score a specific parameter set — a
quick way to test a candidate fit or validate a model against its specification.
See the `model-checking tutorial lesson
<https://github.com/lanl/PyBNF/tree/main/examples/tutorial/46_model_checking>`__
for a worked example. A check simulates its BNGL models with BNG2.pl, whatever
:ref:`bngl_backend <bngl_backend>` says, so a network-free experiment, which BNG2.pl cannot run
as PyBNF writes it, is refused when the configuration loads. To score such a model, run a
one-generation fit with no free parameters under BNGsim instead (``job_type = de``,
``population_size = 4``, ``max_iterations = 1``, ``bngl_backend = bngsim``).


.. _model_selection:


Model selection and posterior analysis
--------------------------------------

Beyond a single best fit, PyBNF supports comparing models and characterizing
posteriors.

**Information criteria.** From a fit's maximized log-likelihood PyBNF computes the
Akaike Information Criterion (AIC), the Bayesian Information Criterion (BIC), and
the small-sample-corrected AIC (AICc), using the *full* normalized log-likelihood
(including the noise-model normalizer):

.. math::

   \mathrm{AIC} = 2k - 2\ln L, \qquad
   \mathrm{BIC} = k\ln n - 2\ln L, \qquad
   \mathrm{AICc} = \mathrm{AIC} + \frac{2k(k+1)}{n-k-1},

where :math:`k` is the number of free parameters and :math:`n` the number of data
points. Ranking competing models by AIC is the basis of the model-selection
tutorial lesson.

:math:`n` counts the **scored** measurements. A measurement is not scored when its
value is ``nan`` (missing data) or when it lies outside its noise model's
*observation domain* -- today only a negative count under ``neg_bin``, which has no
negative-binomial probability but does occur in real surveillance data (a downward
revision of a cumulative total makes a negative daily increment). Such measurements
contribute nothing to the objective, are left out of :math:`n` and :math:`\ln L`, and
are off the LOO/WAIC observation axis; the fit reports how many it excluded, per
observable.

For a stochastic model, one simulation of the best fit is a draw rather than an exact
answer, so :math:`\ln L` from a single simulation is a noisy number and an AIC built on it
would change from one run to the next for the same parameter set. At the end of such a fit
the best fit is therefore simulated ``best_fit_replicates`` times, the same number of runs
the :ref:`best-fit confirmation stage <best_fit_confirmation>` uses, and :math:`\ln L` is
the mean over those runs. ``Results/information_criteria.txt`` says how many simulations
were run (``replicates_requested``), how many of them produced a usable log-likelihood and
so went into the mean (``replicates``), and how far those spread
(``log_likelihood_standard_error``); AIC, BIC and AICc each carry twice that standard error,
so two models whose AIC values differ by less than it have not been told apart. When the two
counts differ the file says how many runs produced nothing, since the mean is then over the
runs that worked and the comparison between two models is made on those means. The mean of the log-likelihoods is the same average
the confirmation stage reports for the objective value, so the two files describe the same
parameter set the same way. It is a lower bound on the log marginal likelihood, and the
reported spread says how far below it could be.

**ArviZ / LOO / WAIC.** A completed MCMC run can be exported as an ArviZ
``InferenceData`` object by setting
:ref:`output_inference_data <output_inference_data>` ``= 1`` (needs the optional
``arviz`` extra, ``pip install pybnf[arviz]``). The posterior then plugs into the
ArviZ / bayesplot ecosystem for trace, rank, forest, and pair plots and for
convergence diagnostics (R-hat, bulk/tail ESS). When the run also records the
per-observation log-likelihood, the exported object carries a ``log_likelihood``
group, so leave-one-out cross-validation (``az.loo``) and the widely-applicable
information criterion (``az.waic``) can be computed directly.


.. [AugerHansen2005] Auger, A.; Hansen, N. A Restart CMA Evolution Strategy with Increasing Population Size. 2005 IEEE Congress on Evolutionary Computation (CEC) 2005, 2, 1769–1776.
.. [Carpenter1999] Carpenter, J.; Clifford, P.; Fearnhead, P. Improved Particle Filter for Nonlinear Problems. IEE Proc. Radar Sonar Navig. 1999, 146 (1), 2–7. https://doi.org/10.1049/ip-rsn:19990255
.. [Egea2009] Egea, J. A.; Balsa-Canto, E.; García, M.-S. G.; Banga, J. R. Dynamic Optimization of Nonlinear Processes with an Enhanced Scatter Search Method. Ind. Eng. Chem. Res. 2009, 48 (9), 4388–4401.
.. [Glover2000] Glover, F.; Laguna, M.; Martí, R. Fundamentals of Scatter Search and Path Relinking. Control Cybern. 2000, 29 (3), 652–684.
.. [Gordon1993] Gordon, N. J.; Salmond, D. J.; Smith, A. F. M. Novel Approach to Nonlinear/Non-Gaussian Bayesian State Estimation. IEE Proc. F 1993, 140 (2), 107–113. https://doi.org/10.1049/ip-f-2.1993.0015
.. [Hoffman2014] Hoffman, M. D.; Gelman, A. The No-U-Turn Sampler: Adaptively Setting Path Lengths in Hamiltonian Monte Carlo. J. Mach. Learn. Res. 2014, 15 (1), 1593–1623.
.. [Hansen2001] Hansen, N.; Ostermeier, A. Completely Derandomized Self-Adaptation in Evolution Strategies. Evol. Comput. 2001, 9 (2), 159–195.
.. [Hansen2009] Hansen, N. Benchmarking a BI-Population CMA-ES on the BBOB-2009 Function Testbed. Proceedings of the 11th Annual Conference Companion on Genetic and Evolutionary Computation (GECCO) 2009, 2389–2396.
.. [HansenNiederberger2009] Hansen, N.; Niederberger, A. S. P.; Guzzella, L.; Koumoutsakos, P. A Method for Handling Uncertainty in Evolutionary Optimization With an Application to Feedback Control of Combustion. IEEE Trans. Evol. Comput. 2009, 13 (1), 180–197. https://doi.org/10.1109/TEVC.2008.924423
.. [Haario2001] Haario, H.; Saksman, E.; Tamminen, J. An Adaptive Metropolis Algorithm. Bernoulli 2001, 7 (2), 223–242.
.. [Gupta2018a] Gupta, S.; Hainsworth, L.; Hogg, J. S.; Lee, R. E. C.; Faeder, J. R. Evaluation of Parallel Tempering to Accelerate Bayesian Parameter Estimation in Systems Biology. 2018 26th Euromicro International Conference on Parallel, Distributed and Network-based Processing (PDP) 2018, 690–697.
.. [Kitagawa1996] Kitagawa, G. Monte Carlo Filter and Smoother for Non-Gaussian Nonlinear State Space Models. J. Comput. Graph. Stat. 1996, 5 (1), 1–25. https://doi.org/10.1080/10618600.1996.10474692
.. [Kong1994] Kong, A.; Liu, J. S.; Wong, W. H. Sequential Imputations and Bayesian Missing Data Problems. J. Am. Stat. Assoc. 1994, 89 (425), 278–288. https://doi.org/10.1080/01621459.1994.10476469
.. [Kozer2013] Kozer, N.; Barua, D.; Orchard, S.; Nice, E. C.; Burgess, A. W.; Hlavacek, W. S.; Clayton, A. H. A. Exploring Higher-Order EGFR Oligomerisation and Phosphorylation—a Combined Experimental and Theoretical Approach. Mol. BioSyst. Mol. BioSyst 2013, 9 (9), 1849–1863.
.. [Laloy2012] Laloy, E.; Vrugt, J. A. High-Dimensional Posterior Exploration of Hydrologic Models Using Multiple-Try DREAM(ZS) and High-Performance Computing. Water Resour. Res. 2012, 48 (1), W01526.
.. [Lee2007] Lee, D.; Wiswall, M. A Parallel Implementation of the Simplex Function Minimization Routine. Comput. Econ. 2007, 30 (2), 171–187.
.. [LiuWest2001] Liu, J.; West, M. Combined Parameter and State Estimation in Simulation-Based Filtering. In Sequential Monte Carlo Methods in Practice; Doucet, A., de Freitas, N., Gordon, N., Eds.; Springer: New York, 2001; pp 197–223. https://doi.org/10.1007/978-1-4757-3437-9_10
.. [Moraes2015] Moraes, A. O. S.; Mitre, J. F.; Lage, P. L. C.; Secchi, A. R. A Robust Parallel Algorithm of the Particle Swarm Optimization Method for Large Dimensional Engineering Problems. Appl. Math. Model. 2015, 39 (14), 4223–4241.
.. [Penas2015] Penas, D. R.; González, P.; Egea, J. A.; Banga, J. R.; Doallo, R. Parallel Metaheuristics in Computational Biology: An Asynchronous Cooperative Enhanced Scatter Search Method. Procedia Comput. Sci. 2015, 51 (1), 630–639.
.. [Penas2017] Penas, D. R.; González, P.; Egea, J. A.; Doallo, R.; Banga, J. R. Parameter Estimation in Large-Scale Systems Biology Models: A Parallel and Self-Adaptive Cooperative Strategy. BMC Bioinformatics 2017, 18 (1), 52.
.. [Powell1964] Powell, M. J. D. An Efficient Method for Finding the Minimum of a Function of Several Variables without Calculating Derivatives. Comput. J. 1964, 7 (2), 155–162.
.. [NumericalRecipes] Press, W. H.; Teukolsky, S. A.; Vetterling, W. T.; Flannery, B. P. Numerical Recipes: The Art of Scientific Computing, 3rd ed.; Cambridge University Press, 2007 (§10.7, Powell's method).
.. [Tanabe2013] Tanabe, R.; Fukunaga, A. Success-History Based Parameter Adaptation for Differential Evolution. 2013 IEEE Congress on Evolutionary Computation 2013, 71–78.
.. [Tanabe2014] Tanabe, R.; Fukunaga, A. S. Improving the Search Performance of SHADE Using Linear Population Size Reduction. 2014 IEEE Congress on Evolutionary Computation 2014, 1658–1665.
.. [terBraak2008] ter Braak, C. J. F.; Vrugt, J. A. Differential Evolution Markov Chain with Snooker Updater and Fewer Chains. Stat. Comput. 2008, 18 (4), 435–446.
.. [Vehtari2021] Vehtari, A.; Gelman, A.; Simpson, D.; Carpenter, B.; Bürkner, P.-C. Rank-Normalization, Folding, and Localization: An Improved R-hat for Assessing Convergence of MCMC. Bayesian Anal. 2021, 16 (2), 667–718.
.. [Vrugt2016] Vrugt, J. A. Markov Chain Monte Carlo Simulation Using the DREAM Software Package: Theory, Concepts, and MATLAB Implementation. Environ. Model. Softw. 2016, 75, 273–316.
.. [Zhang2020] Zhang, J.; Vrugt, J. A.; Shi, X.; Lin, G.; Wu, L.; Zeng, L. Improving Simulation Efficiency of MCMC for Inverse Modeling of Hydrologic Systems with a Kalman-Inspired Proposal Distribution. Water Resour. Res. 2020, 56 (3), e2019WR025474.
