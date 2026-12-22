.. _petab:

PEtab interoperability
======================

`PEtab <https://petab.readthedocs.io>`__ is a community standard for specifying
parameter-estimation problems for systems-biology models: a ``problem.yaml`` that
ties together a model with tables of parameters, observables, measurements, and
experimental conditions. PyBNF reads and writes **PEtab version 2** problems, so a
problem authored in another tool can be imported, fit with any PyBNF fit type, and
exported back — and a fit set up in PyBNF can be published as a standard PEtab
problem.

Crucially, PyBNF speaks PEtab v2 for **BNGL models as well as SBML** ones. It
registers a BNGL model loader with libpetab (see :ref:`petab_bngl_loader` below),
so a PEtab problem may declare ``language: bngl`` and point at a ``.bngl`` file
where a standard problem would point at SBML.

Installation
------------

The core import/export path is dependency-free for problems whose observables are
bare model outputs. Problems that use an arithmetic ``observableFormula`` (or the
PEtab math grammar) additionally need the optional ``petab`` extra::

  pip install 'pybnf[petab]'

Everything below is available from the ``pybnf.petab`` package.

Importing a PEtab problem
-------------------------

``pybnf.petab.import_job()`` converts a PEtab problem into a ready-to-run PyBNF
job. It reads the problem's tables and model, reconstructs each experiment's data,
and writes a new-era (**edition-2**) job into ``out_dir``: the ``.exp`` data files,
a copy of the model that is verbatim except for the marked fixed-parameter overrides
described below (edition-2 binds free parameters by id, so the model needs no
re-instrumentation), and one or more ``.conf`` files::

  from pybnf.petab import import_job

  import_job('problem.yaml', 'imported/', job_type='de')

Then run the emitted configuration with the ``pybnf`` command line::

  pybnf -c imported/imported_de.conf

The *problem* — parameters and priors, observables and noise, measurements, and
conditions/experiments — is recovered exactly. A table split over several files (more
than one entry under a ``*_files`` key of ``problem.yaml``) is read in full: the files
are concatenated in list order, as libpetab reads them, and an id defined in two places
(a parameter, observable, condition, experiment, or mapping id) is refused with an error
naming the id and the files. ``problem.yaml`` is read without a YAML library; it accepts
indented or column-0 ``- file`` lists and the one-line ``[a.tsv, b.tsv]`` form, and any
other shape (a single file name where a list belongs, a key PEtab v2 does not define, a
key given twice) is refused rather than skipped. The *run recipe* is supplied by the
caller: ``job_type`` selects the search method (or ``'all'`` to emit one
``imported_<job_type>.conf`` per registered optimizer and sampler), ``method``
(default ``'ode'``) sets the per-experiment simulation method, ``method_overrides``
sets it per experiment, and ``settings`` overrides the required algorithm settings.

In a PEtab problem the tables define the protocol, and the model file only the model. A
BNGL model is therefore held to the rule an edition-2 job holds it to: its actions may be
only its network definition, ``generate_network`` and ``setOption`` (and the declarations
``substanceUnits`` and ``version``), each as the only statement on its line. A model that
carries anything else, such as a leftover ``simulate`` from running BioNetGen directly, a
``setParameter``, or a ``setModelName``, is refused before any file is written, with an
error naming the model file and the line (#969). Delete leftover simulations, and move
a parameter or species change into the condition table or into the model itself.

A condition that sets a species amount, such as a wash or a bolus, is exported through the
PEtab mapping table, which must name the species exactly as BioNetGen writes it in the
generated network. BioNetGen does not keep the name as a job may write it: ``Lig(s~u,b)@c``
becomes ``@c::Lig(b,s~u)``, and a fixed species keeps its ``$`` (``@c::$Buf()``). So the
exporter asks BNG2.pl for each name, which means that exporting such a job needs BioNetGen
(``BNGPATH`` or ``bng_command``). A species that BNG2.pl cannot read is refused by name, and
so is one that is not a seed species (see below).

.. _petab_bngl_rules:

What a problem may name in a BNGL model
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Some facts about a BNGL model are known only once its reaction network is generated: which
species exist, and what BioNetGen calls them. Generating the network can be slow, may never
finish for a rule set whose network has no bound, and BNG2.pl stops it at ``max_iter``
without a message. So a PEtab problem with a BNGL model is held to four rules that can be
checked without the network. The export and the import refuse a problem that breaks one,
naming each name they cannot accept and what to write instead (ADR-0155).

1. **Data are compared only to observables and functions**, which BioNetGen writes to its
   ``.gdat`` file. A PyBNF fit reads only that file, so an exported problem follows the
   rule. The import refuses an ``observableFormula``, a ``noiseFormula``, or an
   ``observableParameters`` or ``noiseParameters`` value that refers to the mapping-table
   alias of a species. For the amount of a species, add a ``Species`` observable whose
   pattern is the species name, such as ``Species B_free @c::$B(a)``, and refer to it.
2. **A species in the mapping table is a seed species**, written exactly as BioNetGen
   writes it. To set the amount of a species that only the reaction rules make, add it to
   the seed species with an amount of 0. Importing a problem whose mapping table names a
   species needs BioNetGen, which reads the seed species' names. It never generates the
   network. When the name writes a seed species another way, the message gives BioNetGen's
   name for it.
3. **A compartment is not a condition target.** BioNetGen cannot change the size of a
   compartment. Give the size by a parameter (``c 3 V``) and set ``V`` instead. A PyBNF
   fit cannot yet run such a condition correctly. On bngsim the value is dropped with only
   a log line (`#1109 <https://github.com/lanl/PyBNF/issues/1109>`_), and the BNG2.pl
   backend cannot simulate a model with compartments
   (`#1110 <https://github.com/lanl/PyBNF/issues/1110>`_).
4. **A parameter defined by other parameters** (``kb 2*kp``) **is algebraic.** BioNetGen
   computes it again whenever ``kp`` changes, and setting it would replace its expression.
   It cannot be a condition target, a swept parameter, a fitted parameter of an exported
   job, or a row of the parameters table. Set or fit ``kp``, or give ``kb`` a number. A
   parameter whose value is an expression of numbers only, such as ``6.022e23*1``, is a
   constant and is not affected.

.. _petab_fixed_parameters:

Fixed parameters (``estimate = false``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A row of the ``parameters`` table with ``estimate = false`` fixes that parameter at the
row's ``nominalValue``, and PEtab gives the table precedence over the model file: every
PEtab tool (libpetab, AMICI, pyPESTO) simulates with the table's value, whatever the model
file says. A common way to fix a parameter is to flip its ``estimate`` to ``false`` and set
a ``nominalValue``, leaving the model file alone. PyBNF's importer applies that value in one
of two ways:

- **A model parameter** (a BNGL ``begin parameters`` entry, or an SBML global
  ``<parameter>``) is written into PyBNF's *copy* of every model that declares it. If the
  model file already has that number, the copy is byte-identical. If it has a different
  number, a BNGL expression of numbers, or (SBML) no value, that one line or start tag is
  rewritten to the table's value and marked with a comment such as
  ``v3 10  # PEtab parameters.tsv: estimate=false, nominalValue 10 (model file: 3)``.
  Each such override is also listed in the imported ``.conf``'s header and printed on the
  console, one line per override. Your source files are never modified. Because the value
  lives in the model copy, everything that reads the model's value sees it: the simulation,
  every experiment whose condition leaves the parameter alone, and an ``observableFormula``
  that names the parameter.
- **Any other fixed parameter** (a noise level, a scale, a constant used only in the
  tables) has no home in the model and is substituted where the tables use it: in an
  ``observableFormula``, as a fixed noise level, or as a condition's ``targetValue``.

The import refuses, naming the parameter, where it cannot apply the value faithfully: a
fixed row with no ``nominalValue`` (PEtab v2 requires one); a fixed row that names a model
entity other than a parameter, such as a species, a compartment, a BNGL observable or an SBML
rule target (PEtab's own validator rejects these rows); an SBML parameter whose value an
initial assignment, an event assignment or an algebraic rule also sets; and a BNGL parameter
that the model file's own actions set (``setParameter``, or a parameter scan). In the last two
cases writing the value into the model would not give the parameter the table's value for the
whole simulation. (A BNGL model whose actions do more than define its network is refused
before this, by the rule above. A ``setParameter`` inside a ``begin protocol`` block does not
count: nothing in an imported job runs the block.) An SBML
parameter declared ``constant="false"`` that nothing assigns is accepted, since nothing can
change it. The import also refuses to edit a copy that would be written over its source: the
copy goes to the model's ``location`` under ``out_dir``, which is the source file itself when
``out_dir`` is the problem's own directory, or when a location such as ``../models/m.bngl``
leads from ``out_dir`` back to it. Import into another directory. A row, fixed or estimated,
for a BNGL parameter defined by other parameters is refused as well, since PEtab does not
allow it in the table at all (:ref:`rule 4 <petab_bngl_rules>`).

Every row, fixed or estimated, must name something PEtab allows in the parameters table: a
parameter of a model of the problem, or a parameter the other tables introduce. That is a name
in an ``observableFormula`` or ``noiseFormula`` that is not a model entity, a parameter id in
the measurements table's ``observableParameters`` or ``noiseParameters``, or a name in a
condition's ``targetValue``. The import refuses any other row, as libpetab-python does (its
lint reports most as "Extraneous parameter(s) in parameter table"), and says what its id is: a
species, an observable or another model entity; an SBML parameter that an assignment rule, a
rate rule or an event assignment sets (an estimated row of one that a rule sets is allowed when
another table names it, as libpetab-python allows it, but a fixed row of it is not; one that
only event assignments set never is); a target of a condition, whose value the condition gives;
a placeholder, whose value the measurements table gives; a mapping-table alias of a model
entity, which PEtab does not allow; ``time``; or nothing in the problem, a typo such as ``V3``
for ``v3``, in which case the error names the closest parameter. One error lists every such
row. A formula is read as written: a name in it counts even where it cancels (``A + 0 *
scale``), which libpetab-python reads after simplifying and leaves out. An override token in
the measurements table names the parameter libpetab-python's parser reduces it to (``(sd)``,
``+sd`` and ``sd + 0`` name ``sd``; ``2*sd`` and a number name none); without the ``petab``
extra only a bare id, or one in parentheses, names a parameter, so a row named only through
``+sd`` is then refused.

The exporter never writes an ``estimate = false`` row. A parameter a PyBNF job does not fit
stays in the exported model at the model file's value, which is exactly what PEtab uses for a
parameter absent from the table. So re-exporting an imported job writes the edited model and
no fixed row, which is the same PEtab problem, and importing it again changes nothing.

Exporting a PyBNF job
---------------------

``pybnf.petab.export_job()`` is the inverse: it writes the PyBNF job at
``conf_path`` out as a PEtab v2 problem (a ``problem.yaml``, the parameter,
observable, measurement, condition, and experiment tables, and a copy of the
model) in ``out_dir``::

  from pybnf.petab import export_job

  export_job('fit.conf', 'exported/')

The export is fit-preserving: re-importing the emitted problem reproduces the same
free parameters, priors, noise models, and data. Both free-parameter spellings are
read — the positional ``<family>_var`` line and the edition-2 ``parameter:`` record —
so a truncated prior, which only the record can state, exports and round-trips like any
other. PEtab v2 requires bounds on every estimated parameter, so a prior with no bounds, such
as ``normal_var = k 0.25 0.05``, is written with its natural range as its bounds: ``-inf`` to
``inf``, or ``0`` to ``inf`` for a prior on positive values (gamma, exponential, chi-square,
Rayleigh, log-normal and log-laplace). Bounds at the edge of that range leave the prior
unchanged. Anything PEtab v2 cannot express raises ``NotImplementedError`` naming the
boundary; nothing is dropped quietly. Two worth knowing before you export, because both
concern a job that otherwise looks perfectly exportable:

- a ``U``-tagged ``uniform_var``/``loguniform_var``, whose box constrains only the initial
  draw. PEtab's bounds are hard, so the job is refused rather than silently constrained.
- a ``time_error`` clause, which integrates each observation over a prior on its true
  sampling time. A PEtab measurement carries one exact ``time``, so the job is refused
  rather than silently exported as an exact-time fit.

A dose-response experiment with a ``measurement_params:`` file is refused as well. PEtab can
express it, but the export writes per-row values for a time course only.

A PEtab problem may define an observable that has no measurements. The import writes no
``noise_model`` line for it, because the fitter refuses a line that names no data column. If
the problem estimates a parameter that only such an observable's ``noiseFormula`` uses, the
import refuses it by name, because no data can determine its value.

A fitted parameter that every experiment sets to a value of its own, by a condition that sets
it to a number (``kr = 0``) or by a dose-response that scans it, is refused too (a
``PybnfError`` naming the parameter and what sets it). No simulation runs at its fitted value,
and PEtab allows in the parameters table only ids that the problem uses. (An observable or
noise formula that names the parameter reads its fitted value in the fitter, but the model's
value, which every condition sets, in the exported problem; give such a formula a fit parameter
of its own.) Fix the parameter, or add an experiment that runs at the fitted value. Before,
such a job exported a problem that libpetab-python refuses (an unused ``<p>__REF`` row, or a
condition target in the parameters table), and PyBNF's import read it back to the same job. A
dose-response over a fitted parameter beside such an experiment exports: the dose conditions
set the parameter, and its estimate is written as ``<p>__REF``, which the other experiments'
conditions set it to, and which a condition value that names the parameter (``A0 = kr``) names
instead. The test is whether some exported condition names ``<p>__REF``, so two cases pass it
although no simulation of the job runs at the fitted value: a parameter that only a
pre-equilibration sets, which the export re-pins to ``<p>__REF`` for the measured phase while
the fitter keeps the pre-equilibration's value (a known difference of the export), and, in a
job of several models, a parameter whose only setter is a dose-response of the one model that
has it, while another model's experiments are pinned to ``<p>__REF``. The import refuses the
condition value ``A0 = kr__REF``, as before: read back as ``A0 = kr``, it would make ``kr``
free also in a simulation that PEtab runs at the model's ``kr``, and telling the two problems
apart needs the whole problem. So PyBNF does not re-import its own export of that shape.
Before, the export wrote ``A0 = kr``, which libpetab-python refuses but PyBNF's import read
back to the same job; that round trip is lost, in exchange for a valid PEtab problem.

Job-wide settings and the model's own actions are checked too. ``noise_location = mean``
on an ``lnnormal`` fit is refused like a ``location = mean`` field (on a linear Gaussian or
Laplace the mean is the median, so either spelling exports), and a ``postprocess`` script is
refused because PEtab cannot run a Python transform of the prediction. A BNGL model is
exported as the model the fit ran. In an edition-2 job the model file defines the model and
the conf defines the protocol, so a model's actions may be only its network definition,
``generate_network`` and ``setOption`` (and the declarations ``substanceUnits`` and
``version``), each as the only statement on its line. The export keeps ``setOption`` where it
stands and writes the network definition back: the model's own ``generate_network`` line, or
the one the job's ``generate_network`` key synthesizes. A model carrying any other action,
whether a leftover ``simulate``, a ``setParameter`` or a ``setModelName``, is refused by the
same check the fit runs when the job loads, with the same message naming the model file and
the line (#969). Delete leftover simulations and file writes, and move a parameter or species
change into a ``condition:`` or into the model itself. A job that also binds data the legacy
way (``model = b.bngl : b.exp``) is refused too, naming the model and its data: the fit scores
that data with the model's own actions as its protocol, which PEtab cannot carry.

PEtab v2 also requires identifiers to be globally unique within a problem, and
libpetab-python 0.11.0 counts the names the model declares among them. PyBNF does not require
that of a job's names, so the export refuses a job whose names would break the rule, naming each
id and the names it is written for. A job's names become these ids:

- the model's id is its file name without the extension;
- an experiment's id is its name, written when it is pre-equilibrated, applies a condition, or
  when a condition changes a fitted parameter; dose ``i`` of a dose-response is
  ``<name>_<i>``;
- a condition's id is ``cond_<name>``, written when an experiment applies the condition and it
  is not ``perturbations: none``; that of dose ``i`` is ``cond_<experiment>_<i>``;
- an observable's id is ``obs_<name>`` for a model observable, ``func_<name>`` for a model
  function, and a measurement model's own name.

The check also covers the ids the exporter adds: the base condition ``cond_wildtype``, the
parameter ``<p>__REF`` for a fitted parameter that a condition or a dose-response sets, the
noise and observable placeholders, and the ids that map a species condition onto the model.

So an experiment that applies a condition and is named like its model file is refused, as is a
model parameter named ``cond_<condition>``. Rename one of the two names. The export does not
rename an id itself: the re-imported job would then carry a name the original did not have.

A BNGL function line with a line label or an index (``lab: f() = ...``, ``1 f() = ...``)
declares the function ``f`` to BioNetGen, but libpetab-python 0.11.0 finds no function on it,
and the export reads it as libpetab-python does: ``f`` is not checked as a model name, and a data
column named ``f``, or an inlined function that calls ``f``, is refused. To export such a
model, remove everything before the function's name on that line. On a function line with
neither ``()`` nor ``=`` (``f 1``) libpetab-python finds no function either, but the export
reads ``f``, as before: there it can refuse a name ``f`` that libpetab-python would accept, and a
data column named ``f`` (when functions are not inlined; inlined, it is refused, as ``f`` has no
body to inline) or an inlined function that calls ``f`` gives a problem libpetab-python's lint
refuses. A measurement-model or noise formula from the configuration is written as given, so one
that names a function libpetab-python cannot find gives such a problem too. A parameter line is
read as BioNetGen reads it, so on one with a label libpetab-python 0.11.0 reads otherwise
(``lab : k 1``, ``_l: k 1``, ``1 lab: k 1``) the export checks ``k`` where libpetab-python reads
a parameter named by the label or none: there it can refuse a name ``k`` that libpetab-python
would accept and miss a name ``lab`` that it refuses, and a job that fits ``k`` gives a problem
libpetab-python's lint refuses. Text after a form feed, a vertical tab, a next-line character
(U+0085) or a line separator (U+2028) inside a comment is read as part of the comment, as
BioNetGen reads it, and the character is kept in the written model; libpetab-python 0.11.0
ends the line there and reads that text as a model line, so the export does not check a name
in it, and a job with an experiment or another id of that name gives a problem
libpetab-python refuses. In an SBML model, the names checked are the ids of its SBML core
elements; ids on elements of SBML packages (``fbc``,
``layout``, ...), and on the layout a Level 2 model keeps in an annotation, are left to a PEtab
reader's own check.

.. _petab_bngl_loader:

The BNGL model loader
---------------------

``petab`` (libpetab-python) loads ``language: bngl`` models natively since 0.9.0,
through the ``BnglModel`` loader PyBNF contributed upstream
(PEtab-dev/libpetab-python#508). PEtab's own validator (``petab.v2.lint`` /
``petablint``) therefore checks a BNGL-model problem with no PyBNF code
involved::

  from petab.v2 import Problem
  from petab.v2.lint import lint_problem

  report = lint_problem(Problem.from_yaml("petab/problem.yaml"))

The model-level check shells out to ``BNG2.pl --check`` when a BioNetGen is on
``BNGPATH`` or ``PATH`` and degrades to "valid" when none is, so validation never
falsely fails for lack of a backend. The ``register_bngl()`` shim that taught
older petab releases the same loader was retired together with the
``petab >= 0.9`` floor of the ``pybnf[petab]`` extra. See the lint-clinic lesson
below.

What round-trips
----------------

The adapter maps PEtab constructs onto PyBNF's native objects (and back), so the
following all survive an import and an export:

- **Parameters and priors** — the ``parameters`` table becomes PyBNF free
  parameters, with ``estimate``/scale and a ``priorDistribution`` mapping onto the
  corresponding prior family. A ``nominalValue`` on an estimated row becomes a
  :ref:`start_point <start_point>` line, so the imported fit starts from the problem's own
  published point instead of the box centre; delete the line to start from the centre. A
  ``nominalValue`` outside the row's own ``lowerBound``/``upperBound`` is a configuration
  error rather than a silently relocated start. The export writes the same fact back: a
  ``start_point`` line becomes that parameter's ``nominalValue``, and a parameter with no
  declared start writes an empty cell. The column is written even when the job declares
  no start at all, because PEtab 2.0 requires it. An out-of-box ``start_point``, which
  PEtab has no way to state, is refused at export rather than written as a bound, and so is
  a start point that is not positive on a log-scaled parameter, as the fit refuses it. A fixed
  (``estimate = false``) model parameter comes in as its value in the imported model copy
  and goes back out in the model, not as a table row (see
  :ref:`petab_fixed_parameters`).
- **Observables and noise** — the ``observables`` table's noise half becomes a
  per-observable ``(noise model, noise-parameter source)``. Noise may be a fixed
  value, a data ``_SD`` column, or an estimated parameter, and it can vary by
  measurement row. A column-mean sigma (``ave_norm_sos`` or ``column_mean``) is the
  mean of each experiment's own data. When an observable's experiments have different
  means, each measurement row carries its own experiment's mean in
  ``noiseParameters``. The import restores ``column_mean`` only when every value
  equals its experiment's mean.
- **Observable and noise parameters** — a constant-per-observable
  ``observableParameters`` scale/offset is substituted in, and the Boehm-style
  ``sd_*`` pattern (a parameter id in the ``noiseParameters`` column, e.g.
  ``sd_pSTAT5A_rel``) imports as an estimated noise parameter. Row-varying bindings
  are retained per measurement, including distinct tokens for replicate rows at the
  same observable and time.
- **Measurement models** — an arithmetic ``observableFormula`` (a scale, a ratio,
  a log, a sum of species) becomes an edition-2 measurement model
  (``observable: <id>, formula: <expr>``) evaluated after simulation, rather than by
  editing the model (ADR-0036). This is the path that uses the ``pybnf[petab]``
  extra.
- **Conditions and experiments** — the ``conditions``/``experiments`` tables become
  PyBNF conditions and multi-phase protocols. A **dose-response** problem (one
  swept parameter per condition, measured at a fixed time) round-trips as a
  parameter scan, with a measurement time of ``inf`` meaning steady state, and a
  **pre-equilibration** phase round-trips as such. An equilibration to steady state is a
  leading period at time ``-inf``; a fixed-duration one (``equil_t_end: T``) is a leading
  period at time ``-T``. The fixed-duration form is refused for a model that reads the
  simulation time, because PEtab runs that period from ``-T`` to 0 while PyBNF runs it from 0
  to ``T``. An exported dose-response whose
  conditions also pin a fit-and-perturbed parameter (``p = p__REF``) comes back as
  one conditioned experiment per dose instead. For a steady-state scan the fit is
  the same and only the shape of the job differs. A fixed-endpoint (``t_end:``)
  scan of that kind does not yet load after re-import: each dose becomes a time
  course with a single measurement time, which the simulator refuses. Replicate measurements at a dose
  import as replicate ``.exp`` files, as a time course's do. A dose applied after a
  pre-equilibration imports as a pre-equilibrated scan, including the
  ``experiment__<pre>___<sim>`` experiments that ``petab1to2`` writes from a v1
  ``preequilibrationConditionId``. An experiment that applies two conditions at the
  same time is refused on import. The condition name ``wildtype`` is reserved: the
  exporter writes its own base condition as ``cond_wildtype``, so a condition of that
  name is refused on export.
- **Equilibrating the model as is** — a ``time = -inf`` period with a blank
  ``conditionId`` (PEtab v2's "the model as is") imports as ``preequilibrate:`` a
  synthesized ``condition: unperturbed, perturbations: none`` (``unperturbed_2``, … when
  the name is taken, and one per model in a multi-model job), and a condition whose rows
  only re-pin fit parameters at their own values (``p = p__REF``) imports as a ``none``
  condition under its own name. On a ``-inf`` period the exporter's ``cond_wildtype``
  follows the same rule: made only of such pins it becomes the synthesized ``none``
  condition, and with a real target it imports as ``preequilibrate: cond_wildtype``. The
  export is the inverse: a ``perturbations: none``
  pre-equilibration writes a blank ``-inf`` ``conditionId``, or the synthesized base
  condition ``cond_wildtype`` when fit-and-perturbed parameters must be re-pinned there,
  and a ``none`` measured ``condition:`` exports exactly as an omitted one. A blank
  ``conditionId`` on a measured period stays "no condition" (ADR-0150). Where PEtab's
  reading of such a period differs from the model as is, the import refuses it, naming the
  experiment and the parameter: a blank ``-inf`` period, or a first period whose condition
  only re-pins, that leaves a parameter estimated through ``p__REF`` unset (PEtab runs it at
  the model file's value), and a pins-only condition after an earlier period changed what it
  pins (PEtab restores the estimate). A ``none``
  pre-equilibration with ``equil_t_end:`` exports as a blank ``-T`` period, which the
  importer does not read back yet.

Tutorial lessons
----------------

The tutorial (:ref:`tutorial`) works several PEtab round-trips end to end:

- `12. PEtab round-trip <https://github.com/lanl/PyBNF/tree/main/examples/tutorial/12_petab_roundtrip>`__
  — export, import, and validate a PEtab v2 problem.
- `13. PEtab lint clinic <https://github.com/lanl/PyBNF/tree/main/examples/tutorial/13_petab_lint_clinic>`__
  — a gallery of broken problems, watching the linter catch each mistake.
- `14. Observable layer <https://github.com/lanl/PyBNF/tree/main/examples/tutorial/14_observable_layer>`__
  — measurement models via ``observableFormula``.
- `15. PEtab priors <https://github.com/lanl/PyBNF/tree/main/examples/tutorial/15_petab_priors>`__
  — how each PEtab ``priorDistribution`` imports.
- `20. PEtab observable parameters <https://github.com/lanl/PyBNF/tree/main/examples/tutorial/20_petab_observable_parameters>`__
  — per-observable gains and noise (the Boehm ``sd_*`` pattern).
- `29. PEtab protocols <https://github.com/lanl/PyBNF/tree/main/examples/tutorial/29_petab_protocols>`__
  — dose-response and pre-equilibration through PEtab.
- `33. SBML PEtab <https://github.com/lanl/PyBNF/tree/main/examples/tutorial/33_sbml_petab>`__
  — import a standard SBML PEtab problem and fit it through bngsim.
- `34. PEtab observableFormula <https://github.com/lanl/PyBNF/tree/main/examples/tutorial/34_petab_observable_formula>`__
  — an arithmetic ``observableFormula`` in a PEtab table, and its round-trip.

Further reading
---------------

- The `PEtab documentation and specification <https://petab.readthedocs.io>`__.
- `libpetab-python <https://github.com/PEtab-dev/libpetab-python>`__, the reference
  Python library PyBNF builds on.
- :ref:`API reference <petab_module>` — the :py:mod:`pybnf.petab` module
  docstrings for the importer, exporter, and per-table adapters.
