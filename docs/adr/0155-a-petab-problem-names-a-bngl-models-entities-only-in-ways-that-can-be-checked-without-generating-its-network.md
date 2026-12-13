# A PEtab problem names a BNGL model's entities only in ways that can be checked without generating its network

## Status

Accepted (2026-12-12), for #1108. It changes the PEtab v2 exporter and importer
(`pybnf/petab/`). It amends ADR-0063 (the mapping table names only seed species, and the
exporter no longer generates the network to find a name) and ADR-0149 (a fixed
parameters-table row may not name a BNGL parameter defined by other parameters).

## The problem

Some questions about a BNGL model can be answered only after its reaction network is
generated: which species exist, and what BioNetGen calls each one. Generating the network can
be slow, may never finish for a rule set whose network has no bound, and BNG2.pl stops it at
`max_iter` without a message. A PEtab problem that can be checked only that way cannot be
checked by a linter, and the result of the check can depend on how far the generation got.

PyBNF's exporter generated the network when a condition set a species that only the rules
make. The importer did not check what the tables named at all. Four things passed:

- A `noiseFormula` or a `noiseParameters` value that named the mapping-table alias of a
  species was imported. In the formula the alias stayed an unbound symbol. In
  `noiseParameters` it became an estimated noise parameter, so the fit estimated a sigma
  named after a species.
- A mapping-table entry that named no seed species was imported as a species condition.
- A compartment was exported, and imported, as a condition target. BNG2.pl cannot change a
  compartment's size: `setParameter("cyt",2)` aborts with "Parameter cyt not defined", and
  `setVolume` dies in `BNGModel.pm`. The PyBNF fit on bngsim refuses it too, but only at
  simulation time.
- A parameter defined by other parameters (`kb 2*kp`) was exported as a condition target or
  a parameters-table entry, and a fixed row for it was imported by replacing its expression
  with the number. BNG2.pl computes such a parameter again whenever one it refers to
  changes, so PEtab treats it as algebraic, and neither place may hold it.

## The decision

A PEtab problem with a BNGL model follows four rules. The exporter and the importer refuse a
problem that breaks one, with a `PybnfError` that names each offending name and says what to
write instead. They are refusals, not warnings, because a problem that breaks them either
cannot be checked or does not mean what it says.

1. **Data are compared only to observables and functions**, what BioNetGen writes to its
   `.gdat` file, never to a species (`.cdat`). A PyBNF fit already reads only the `.gdat`
   file, so the exporter meets the rule by construction. The importer refuses an
   `observableFormula`, a `noiseFormula`, or an `observableParameters` or `noiseParameters`
   value that refers to a mapping-table alias of a species. The message suggests a `Species`
   observable whose pattern is the species name, under a name no table or model uses. A
   test checks with BNG2.pl that such an observable has the species' `.cdat` amounts.
2. **A species the mapping table names is a seed species**, written exactly as BioNetGen
   writes it (`@c::A(b,s~u)`, and `@c::$B(a)` for a fixed one, with the `$` after the
   compartment prefix). BNG2.pl reads the names with `skip_actions`, from the model's seed
   species, and never generates the network (`pybnf/petab/_bng_species.py`).
   - Export: a species that only the rules make is refused, and the message says to add it
     to the seed species with an amount of 0. That changes nothing else: the network is the
     same, and the species starts at 0 as it did.
   - Import: a mapping to a name that is not a seed species is refused. When BNG2.pl's own
     lookup finds the seed species the name writes another way, the message gives
     BioNetGen's name. A species that conditions set is checked in each model whose
     measured experiments apply those conditions. Any other is checked in every BNGL
     model, and must be a seed species of one.
3. **A compartment is not a condition target.** Both refuse it, directly or through a
   mapping alias, and the message suggests giving the size by a parameter and setting that
   parameter. A compartment of an SBML model is unaffected.
4. **A parameter defined by other parameters is algebraic.** The exporter refuses one as a
   condition target, a swept parameter, or a free parameter (which would be a
   parameters-table row). The importer refuses one as a condition target (directly or through
   an alias) and as a parameters-table row, estimated, fixed, or the exporter's `<p>__REF`
   surrogate. A parameter whose value is a number, or an expression of numbers only
   (`6.022e23*1`, `exp(1)`), is a constant and is unaffected. ADR-0149's replacement of its
   value still applies.

A parameter is derived when its right-hand side refers to any name other than a built-in
function it calls (`pybnf._bngl_expr.referenced_names`). That is the rule BNG2.pl's XML
(`writeXML({evaluate_expressions=>0})`) applies: such a parameter is `ConstantExpression`,
or, when it refers to a parameter defined below it, a function. The classification is made
in Python, so neither the exporter nor the importer needs BioNetGen for it. A test compares
it with BNG2.pl's XML on a model of awkward names (`inf`, `e3`, `E` beside `3E+2`, a
redefinition, a forward reference) and on the 21 models of the BNGL corpus under
`tests/petab_fixtures/`, 8 of which have 62 derived parameters among them.
`PYBNF_BNGL_CORPUS` adds an external corpus. On a local library of 55 more models, 9 of them
with 52 derived parameters, it agreed on every parameter.

BioNetGen is needed only when the mapping table names a species, as before for the
exporter. The importer now needs it then too, and says how to point at it.

## Checked, path by path

- **Export and import.** Both apply rules 2 to 4. Rule 1 needs no export check (see above).
- **Every backend.** The rules are about the PEtab files, so they apply whichever backend
  runs the job: BNG2.pl, bngsim with a `.net` model, bngsim network-free, RoadRunner, and
  bngsim SBML or Antimony. A network-free model gains most from rule 2: its network may
  have no bound. Rules 2 to 4 do not apply to an SBML model. A mapping to an SBML entity is
  left to that model.
- **Conditions, scans and pre-equilibration.** The exporter checks every condition,
  including a pre-equilibration, a wash, and a condition no experiment applies (as it
  already refused an unknown target there), and the swept parameter of a plain and of a
  pre-equilibrated dose-response, since each dose becomes a condition. The importer checks
  every row of the condition table as written, before it drops the synthesized base
  condition or rebuilds a scan.
- **Mutants and `job_type`.** A legacy `mutant` cannot be exported (ADR-0028), and the
  importer writes only `condition:` lines. The checks run before anything depends on the
  `job_type`, so every `job_type` sees them, gradient-based ones included.
- **The fit itself.** A PyBNF fit of a job that breaks rules 2 to 4 is not changed here.
  Both BNGL backends compute a derived parameter again when a condition changes one it
  refers to (checked), so the exported problem means what the fit did. A compartment as a
  condition target fails during a fit on bngsim. Checking a condition target when the fit's
  configuration loads is #838. Two fit bugs found in review bear on rule 3 and are not fixed
  here. On bngsim a condition that sets the parameter sizing a compartment, the remedy rule
  3 gives, is dropped with only a log line, because BNG2.pl wrote the volume factor into the
  rate constants as a number (#1109). BioNetGen itself honours it, so the rule and its
  remedy stand. On the BNG2.pl backend every compartmental model fails, whatever its
  conditions, because the `.net` file PyBNF reads back has no compartments block (#1110).
