# The RoadRunner backend writes every value as an initial value and starts every action from `resetAll()`, so a fitted value reaches every run

## Status

Proposed (2026-12-08). Fixes #829, #837 and #924. It changes `SbmlModelNoTimeout` in
`pybnf/pset.py`, the default SBML backend, and through it `SbmlModel`, its timeout variant.
It amends the RoadRunner line of ADR-0151's "Checked, path by path" and the RoadRunner line
of ADR-0094's "Scope".

## The problem

The RoadRunner backend wrote a fitted parameter with `setattr(runner, p, v)`, a condition
with `setattr` on the value it read back with `getattr`, and a scan point the same way, then
called `reset()` before each action. `setattr` sets a parameter's *current* value, and
`reset()` re-initializes the floating species and nothing that depends on a parameter's
initial value. Checked on RoadRunner 2.7.0, 2.9.2, 2.10.0 and 2.12.0, that loses the
written value in four ways:

- **A derived parameter (#829).** `reset()` does not evaluate the initialAssignments again,
  so with `P = 3*k` every fitted `k` simulated with the file's `k`. A compartment whose
  size an initialAssignment sets kept the file's size the same way. A compartment whose
  size an assignment rule sets did take the new size, but each species in it kept the
  amount the file's size gave it, so it started at its concentration scaled by old size /
  new size.
- **A rate-rule parameter (#829).** `reset()` sets a rate-rule variable back to its initial
  value, which the write never touched, so the fitted starting value was lost.
- **A boundary species (#924).** The species path wrote `init([S])`, but `reset()` leaves a
  boundary species at the value it holds, so every fit, condition and scan of `S` ran at the
  file's value. The saved best-fit SBML file carried the file's value too.
- **An event-changed parameter (#837).** `reset()` does not restore a parameter an event
  set. With an event that sets `kdeg = 1` at t = 5, every action after the first, every
  scan point after the first and every condition started from `kdeg = 1`, and a relative
  condition (`kdeg * 2`) scaled the event's value. A fit of two identical time courses made
  at `kdeg = 0.2` ended at objective 107.51; with this change it ends at 1.2e-6.

The remedies the issues suggest conflict. `reset(SelectionRecord.ALL)` from #829 puts a
fitted floating species back to the file's value, which breaks #924's species path.

## The decision

1. **Every value is written as an initial value.** A fitted value, a condition's value and a
   scan point are written as `init(x)` for a parameter and `init([S])` for a species (a
   concentration, as before), through `runner.model`. Every run then starts from
   `resetAll()`, which sets each species, parameter and compartment to its initial value
   and evaluates the initialAssignments again. A relative condition acts on the value the
   run would otherwise start from: the fitted value, the file's value, or what an
   initialAssignment gives.
2. **Every action of every mutant starts from a freshly prepared runner.** Preparing is
   `resetToOrigin()` (which discards every write through `runner.model`), the PSet,
   `resetAll()`, then each mutation followed by `resetAll()`, so a mutation that reads a
   value derived from an earlier one reads it updated. Nothing is undone and a scanned value
   is not written back, so no run can leave state for the next. Each scan point is written
   and followed by `resetAll()`.
3. **A symbol an initialAssignment defines takes the condition's value.** RoadRunner refuses
   a `runner.model` write to such a symbol. The write goes through the runner itself
   (`runner['init(P)'] = v`), which removes the assignment from that runner, so the value
   replaces the assignment as a PEtab v2 condition does; #865 asks the bngsim backend for
   the same. `resetToOrigin()` does not put the assignment back (on 2.9.2 and later the
   symbol keeps the last value written that way; on 2.7.0 it becomes 0), so the module
   records, for each cached runner, the symbols whose assignment it lost. A cached runner is
   reused only by a model that writes every such symbol at the start of every run, as it
   does its free parameters; otherwise it is rebuilt. Once a runner has lost an assignment,
   later writes to that symbol go through `runner.model` again: about 1 µs against about
   270 µs for the runner-level write. On RoadRunner 2.9.2 and later the runner-level write
   edits the model's SBML and compiles it again, which discards every value the run wrote
   through `runner.model` before it. On 2.7.0 it leaves the parameters listed after another
   initialAssignment target reading and running shifted values (with a fitted kf = 3 and a
   condition Q = 2, kf ran at the file's 1 and kz at 1.0 instead of 0.01). So the
   run keeps a log of the initial values it has written; after each runner-level write it
   calls `resetToOrigin()`, which keeps the assignment removed and clears the shift, and
   writes them all again.
4. **A preparation that fails records what it removed before raising**, so the next
   evaluation in the same worker does not start from a value written in place of an
   assignment.
5. **A species in a compartment that an initialAssignment or an assignment rule sizes
   keeps its concentration.** `resetAll()` evaluates the compartment's assignment again but
   keeps each species' initial amount, which RoadRunner fixed at the size the compartment had
   when the model loaded or the value was written. With `c = V` and a fitted V, a species
   given by `initialConcentration` would start at that concentration scaled by old size /
   new size. So after `resetAll()` the concentration of each such species (the value this
   run wrote, or else the file's) is written again at the new size, and the model is reset
   once more. A species given by `initialAmount`, or by an initialAssignment of its own,
   keeps its amount, as SBML defines, unless the run wrote its concentration. A species an
   assignment rule defines is left out: the rule gives its value at every time, and
   RoadRunner refuses a write to its initial value. A model with no compartment sized this
   way skips the step.
6. **A model in which a delayed event can be triggered at t = 0 is refused at load.** An
   event whose trigger has `initialValue="false"` fires at t = 0 when its trigger is true
   then, and it can trigger a delayed event at t = 0: itself, or another event whose trigger
   a value it assigns turns true. RoadRunner often fires such a delayed event from the model
   file's values instead of the run's (in a model whose event adds a fitted amount at t = 2,
   on 2.7.0, 2.10.0 and 2.12.0). In RoadRunner alone this happens in the first run after a
   load or a `resetToOrigin()`, in a share of runs that varies from process to process, and
   no combination of RoadRunner's resets prevents it on every version checked; RoadRunner has
   no call that clears a pending event. Where the delayed event is the one with
   `initialValue="false"`, only the first action of an evaluation started that way before
   this change (the second time course and both runs under a condition were right in all
   2,160 runs measured); with decision 2 every action and condition can be wrong, about half
   of runs on 2.12.0, and on 2.7.0 and 2.10.0 none or all of a process's runs. Where an
   event without a delay triggers it, lanl main was wrong in all 96 runs checked on each of
   2.10.0 and 2.12.0. Under CVODE nothing else fires at t = 0: a trigger with
   `initialValue="true"` fires only when it turns true, and only an assignment at t = 0 can
   turn it true then (for Euler and Gillespie see decision 7). So
   `SbmlModelNoTimeout` raises a `PybnfError` when it loads a model that has an event whose
   trigger has `initialValue="false"` and an event with a delay, the same event or another,
   naming each. It points to `sbml_backend = bngsim`, which ran both models right in all 96
   runs checked of each (bngsim 0.19.0), or to `initialValue="true"` where no such trigger
   can be true at t = 0. The refusal reads attributes, not the triggers' values at t = 0,
   which depend on the fitted values, so it also refuses models in which no delayed event is
   triggered at t = 0, which RoadRunner runs right (a delayed event triggered at t = 1: 0
   wrong of 192 runs on each of 2.7.0, 2.10.0 and 2.12.0). A Level 2 trigger has no
   `initialValue` and RoadRunner runs it as `initialValue="true"` (2.7.0 and 2.12.0), so a
   Level 2 model such as `examples/yeast_cell_cycle` is not refused. An event without a
   delay that fires at t = 0 uses the run's values on 2.7.0, 2.10.0 and 2.12.0, so a model
   without a delayed event is not refused either. Nor is a delay that is the number 0 (a
   single `<cn>` whose value is 0, as COPASI writes): RoadRunner runs it as no delay. With an
   `initialValue="false"` event whose trigger is true at t = 0 and a zero delay, alone or
   triggered by an undelayed event, every run was right in four processes each on 2.7.0,
   2.10.0 and 2.12.0 (96 runs a process). Any other delay counts, whatever it evaluates to.
7. **A model with a delayed event gets a fresh runner for every run, and runs only under
   CVODE.** RoadRunner keeps a delayed event that is still pending when a run ends, and no
   reset removes it: `reset()`, `resetAll()`, `resetToOrigin()`,
   `reset(SelectionRecord.ALL)` and `model.reset()` all leave it, on 2.7.0, 2.9.2, 2.10.0 and
   2.12.0. On a reused runner it fires in the next run, of the same evaluation or the next,
   at its own due time and with the earlier run's values. With a delayed event triggered at
   a fitted time `ton` (delay 4), a time course to t = 8 after one to t = 3 was wrong in 23
   of 24 evaluations on 2.12.0, on lanl main and with decisions 1 to 6 alike; a trigger the
   next evaluation switches off, and an event a scan point leaves pending before a time
   course, were wrong in every evaluation checked. Only a fresh build starts without one. So
   `_load_runner` builds a runner for every run of a model with a delayed event (as decision
   6 counts one) and never caches it, and a scan of such a model builds one for each point.
   All three cases above are then right in every evaluation on 2.7.0, 2.10.0 and 2.12.0. A
   build's cost grows with the model: in process CPU time on 2.12.0, a median of 1.6 ms for
   `tests/bngl_files/raf.xml` (6 species, 6 reactions), 3.7 ms for
   `examples/raf_sbml/Romano2014.xml` (21 species, 31 reactions) and 9.1 ms for
   `examples/yeast_cell_cycle/yeast.xml` (44 species, 32 of them floating, and 39 reactions), for RoadRunner's build
   alone. Through PyBNF a one-species model took 1.80 to 2.06 ms per evaluation of two time
   courses, against 0.13 to 0.14 ms on main. A model without a delayed event keeps the cached
   runner. The delayed events are recorded at load. A model pickled before they were (a fit
   resumed from an older backup) gets them, with the other records a load makes, from one
   fresh build while it is unpickled (`__setstate__`; a backup holds each model twice, so
   two builds a model when it loads), so the copies each evaluation makes
   inherit them, and it is checked then as a load checks it: a model this backend now
   refuses stops the resumed fit while its backup loads, before any simulation, with or
   without `wall_time_sim`, and the message adds that a saved fit keeps the settings of the
   configuration file it started with, so a remedy that changes a setting needs a new fit,
   while an edit to the model file takes effect when the fit resumes, because the model is
   built from its file as it is unpickled. Under the Euler and Gillespie integrators a fresh runner does not help:
   RoadRunner then fires an event whose trigger has `initialValue="true"` and is true at
   t = 0 on a freshly built runner, with or without a delay, so a delayed event of that kind
   would be wrong in every run (on main, in the first run on each built runner), and on a
   reused runner a pending delayed event carries over (Euler, a scan point before a time course: 7 of 20 evaluations wrong
   on main, 2.12.0, where the same model's control was right in all 20). So
   `SbmlModelNoTimeout` refuses a model with a delayed event under
   `sbml_integrator = euler` or `gillespie`, or with an action whose method is `ssa`,
   naming the delayed events and pointing to CVODE.

## Checked, path by path

Checked through PyBNF on RoadRunner 2.12.0 and, for most items below, also on 2.7.0 and
2.10.0; with RoadRunner calls alone on 2.9.2. libroadrunner 2.5.0, the CI floor, was not
tested locally.

- **Time courses**: the uniform grid, explicit points (ADR-0028), `t_start`, the t=0-only
  observation (#510), which reads the state `resetAll()` produced, and the steady state
  (ADR-0086). When `steadyState()` fails, as it does for every model with an event, the
  fallback integrates to `time`. A failed `steadyState()` can switch on conserved-moiety
  analysis and compile the model again, which discards the run's written values. On 2.7.0 a
  value written into that model afterwards reads back but is not integrated when a parameter
  an initialAssignment defines comes before it in the file, the same defect as after the
  runner-level write of decision 3. So the fallback calls `resetToOrigin()`, as every
  evaluation does at its start, which clears that without compiling again, then writes the
  run's values again before its `resetAll()`. The analysis stays on in that cached runner;
  later evaluations on it start from their own values.
- **Compartments**: a compartment an initialAssignment or an assignment rule sizes from a
  fitted, conditioned or scanned parameter, holding species given by concentration, by
  amount, by their own initialAssignment, by a rate rule, by an assignment rule, and as
  boundary species. A size set through a chain of rules and initialAssignments, a second
  compartment sized from the first, and a compartment with no `size` attribute. A rate-rule
  compartment; an event that changes a compartment.
- **Parameter scans**: of a parameter, a species (labels keep the `_0` suffix), an
  initialAssignment input and an initialAssignment target.
- **Conditions**: absolute and relative operators, and parameter-valued conditions
  (ADR-0076). A species perturbation is still refused by `Mutation.mutate`.
- **Events**: an event that changes a parameter (#837) or a compartment; an event
  without a delay that fires at t = 0, and a delayed event with `initialValue="true"` whose
  trigger is true from the start, which never fires, both closed form over 24 evaluations;
  the refusal of decision 6, of a delayed event that another event triggers at t = 0 among
  them, and the bngsim backend on the refused models. Events whose trigger's state at t = 0
  the fitted values decide. A delayed event still pending when a run ends, after an
  evaluation's last action, a short action before a long one, and a scan point before a
  time course: with decision 7 it does not reach the next run (all evaluations right on
  2.7.0, 2.10.0 and 2.12.0); without it, it does, on lanl main too.
- **Integrators**: `cvode`, `euler` and `gillespie` are set per action, after the run's
  writes. A write through the runner itself crashes the process on RoadRunner 2.7.0 and
  2.10.0 once the runner holds an Euler integrator, whichever integrator is selected, and on
  2.5.0 it raises `Solver::getValue: invalid key: absolute_tolerance` while Gillespie is
  selected. So the integrator is selected after `_prepare_runner`'s writes, and in a scan
  after the first point's write, the only one there that can go through the runner itself.
  A cached runner that holds an integrator other than CVODE is rebuilt, unless every
  initialAssignment target the model may write (a free parameter, a condition's symbol, a
  scan's parameter) is already removed from it. Two identical stochastic actions in one
  evaluation still draw different trajectories, as do two evaluations. A model with a
  delayed event runs only under CVODE (decision 7).
- **Best-fit files**: `model_text`, `save` and `save_all` prepare a runner the same way, so
  `getCurrentSBML()` writes the fitted values as the initial values, and the file, loaded in
  a fresh RoadRunner, simulates the fitted model.
- **`SbmlModel`** runs the same `execute` in its subprocess. Pickling and `copy.deepcopy`
  carry the new attributes; a model pickled before these attributes existed gets them from
  one fresh build while it is unpickled, and is checked then for decisions 6 and 7. Backups
  written by lanl main and resumed with `pybnf -r`: a model without an event and one with a
  delayed event under CVODE resume and finish; one under Euler, with the configuration file
  changed to CVODE, stops with the refusal while the backup loads, with and without
  `wall_time_sim`.
- **Unchanged**: the bngsim SBML and Antimony backends, which build each experiment's engine
  from a template, and multiple shooting and gradient routing, which use only those.

## Consequences

- Fits on the RoadRunner backend that fit an initialAssignment input (a compartment size
  among them), the input of a compartment size an assignment rule sets, a rate-rule
  parameter's initial value or a boundary species, or that have an event changing a
  parameter, now simulate the model that was fitted. The objectives of these fits change.
- A model with an event whose trigger has `initialValue="false"` and an event with a delay
  no longer loads on the RoadRunner backend (decision 6). It loads on
  `sbml_backend = bngsim`, or with `initialValue="true"` when no such trigger can be true at
  t = 0. A delay that is the number 0 does not count.
- A model with a delayed event is built for every run on the RoadRunner backend, from about
  2 ms a run on a small model to about 10 ms on one with about 40 species, and no longer loads there
  under the Euler or Gillespie integrator or with an `ssa` action (decision 7). No model in
  the repository has a delay other than 0.
- A fit whose free parameter an initialAssignment defines keeps the fitted value, and a
  condition on one of the assignment's inputs leaves it alone, as before.
- Cost per evaluation, in process CPU time on RoadRunner 2.12.0: on
  `tests/bngl_files/raf.xml` with two time courses, a 10-point scan and two conditions
  (nine runs), 5.40 to 5.48 ms before and 5.52 to 5.63 ms after. On a one-species model
  with three time courses whose free parameter is an initialAssignment's input, 0.37 ms
  before and 0.40 ms after; when the free parameter is the assignment's target, 0.35 ms
  before and 0.37 ms after. A condition or scan on an initialAssignment target that is not
  a free parameter rebuilds the runner for the next run, about 3.8 ms on `raf.xml`. On a
  two-species model with an event, a steady-state action that takes the fallback and a time
  course, 0.17 to 0.18 ms before and 0.19 to 0.20 ms after.

## Not fixed here

Each of these gives a wrong result, or ends the run, before and after this change and is
left for an issue of its own.

- **On RoadRunner 2.7.0, a steady state that converges** uses conserved-moiety totals that
  do not follow the run's species values, on a new runner as on a reused one. With
  A <-> B, A(0) = 2 and B(0) = 0 in the file, fitting A(0) = 8 and kf = 3 gives B = 1.5,
  the file's total times kf / (kf + kr), where B = 8 kf / (kf + kr) = 6.0. 2.10.0 and
  2.12.0 give 6.0.
- **On RoadRunner 2.9.2 and 2.10.0, a steady state** runs a written parameter that is
  listed after an initialAssignment target in the file at the file's value: `steadyState()`
  puts it back. With `P = 3*kk` and only `kd`, listed after `P`, fitted, the steady state of
  X is 9.0 for every `kd` where 4.5 / `kd` is right. lanl main gives the same, and carries it
  into the time course after the steady state. 2.7.0 and 2.12.0 are right.
- **With the Euler integrator, a steady-state action** crashes the process on 2.7.0 in every
  run checked and on 2.10.0 in some runs and not others, on lanl main too: in the fallback
  integration for a steady state RoadRunner's solver does not reach, and in a time course
  before or after a steady state it reaches. 2.12.0 finishes; there main's fallback result is
  wrong and this change's is right.
- **A write to an assignment-rule target**, as a free parameter or a condition, raises
  RoadRunner's `RuntimeError` instead of a PyBNF error naming the cause.
- **With the Euler integrator on RoadRunner 2.7.0 and 2.10.0, an event** takes effect one
  output step late: a trigger `time >= 1.5` with output every 1 shows the change at t = 3,
  not t = 2, on lanl main too. 2.12.0 shows it at t = 2.
- **Under the Euler and Gillespie integrators, an event without a delay (or with a delay of
  0) whose trigger has `initialValue="true"` and is true at t = 0** fires in the first run on
  each freshly built runner: the first run of each process, and with `SbmlModel`
  (`wall_time_sim`) the first action of every evaluation. On lanl main too. Decision 7
  refuses only the delayed events, which a fresh runner for every run would make wrong in
  every run.
- **With the RK4 integrator, no event fires**, with or without a delay, on 2.7.0, 2.10.0 and
  2.12.0, on lanl main too. A delayed event therefore cannot be left pending under RK4, and
  decision 7 does not refuse it.
- **A model file edited between saving a fit and resuming it**: a model pickled with its
  records keeps them, so if its file gains a delayed event after the fit was saved, the
  resumed fit reuses the cached runner and a delayed event left pending by one run fires in
  the next (2.7.0, 2.10.0 and 2.12.0), as it does on lanl main for any model with one. A
  model pickled before the records existed reads them from its file as it is unpickled and
  is right.

## Alternatives rejected

- **`reset(SelectionRecord.ALL)`** (#829's suggestion): it restores floating species from
  the model file too, which discards a fitted species initial value.
- **`resetAll()` with the old current-value writes**: `resetAll()` sets every parameter
  back to its initial value, which the `setattr` writes never set, so every fitted value
  would be lost.
- **One runner per mutant, with undo and scan write-back** (the old structure with
  initial-value writes): undoing a write to an initialAssignment target would fix the
  symbol at its old value instead of restoring the assignment.
- **Dropping every runner that lost an assignment**: correct, but a fit whose free parameter
  an initialAssignment defines would rebuild the runner for every action of every
  evaluation, 2.31 ms against 0.36 ms per evaluation on the one-species model above.
