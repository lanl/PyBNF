# The PEtab observableFormula expression layer is built; the exporter inlines a function body so the synthesizer has a round-trip oracle (issue #407)

**Status: Implemented (decision 2026-06-20; implemented 2026-06-20).** The reversible
translator (`pybnf/petab/formula.py`), the exporter's `inline_functions` mode, and the
importer's function synthesis are in place, with both oracle layers green (the syntactic
round trip in `tests/test_petab_formula.py` and the bngsim semantic round trip under
`-m recovery`). Supersedes the *deferral* in ADR-0033 (the bare-name analysis and the
per-measurement placeholder deferral in ADR-0033 still stand; only its "defer the
expression layer for want of an oracle" conclusion is overturned). The
expression `observableFormula` is built as a **reversible translator pair** on the existing
asset seam, and the exporter **generates its own oracle** by inlining a BNGL function body
into `observableFormula` — so the synthesizer is graded by the same byte-equal
`export → import → re-export` round trip every other importer chunk relied on (ADR-0032),
with no upstream problem and no SBML required.

## Context

ADR-0033 drew a clean boundary — a **bare-name** `observableFormula` passes through with no
translator (`import_.py::_observable_id_to_column`), an **expression** raises
`NotImplementedError` — and deferred the expression layer for two stated reasons: (1) "no
oracle," because the exporter only ever emits a bare name (it keeps the function in the model
and references it by name, ADR-0025), so there was no round trip to grade a synthesizer
against; and (2) the genuinely hard `observableParameters`/`noiseParameters` per-measurement
placeholders, which have no PyBNF analogue.

Two things have changed the calculus since:

1. **The bare-name-only stance is a PyBNF *authoring convention*, not a PEtab rule.** A BNGL
   function does not *have* to live in the model; PEtab v2 lets **any** problem — BNGL
   included — define a measurement model as an arbitrary `observableFormula` expression over
   model entities. A perfectly valid, externally-authored BNGL v2 problem can hand PyBNF
   `observableFormula = (100*pApB + 200*pApA*specC17) / (...)`. Refusing it is refusing
   conformant PEtab, not refusing an SBML-only feature.

2. **It is the prerequisite for *every* real problem, BNGL or SBML.** The BNGL-native
   importer now fits end to end (ADR-0028 Chunks 0–6, ADR-0034). The one remaining
   read-path `NotImplementedError` that bites real, externally-authored problems is the
   expression formula. SBML problems define their observables **entirely** as expressions
   (the Boehm tutorial proves it — SBML carries no observables of its own), so SBML import
   imports *nothing* without this layer. The translation is model-language-agnostic; built
   once, it serves the BNGL importer today and the SBML adapter later.

The "no oracle" objection is therefore **self-imposed**: the exporter *chose* to emit only
bare names. Lift that choice and the oracle exists.

## Decision

**Build the expression `observableFormula` layer as a reversible translator pair, and have
the exporter generate the oracle that grades it.** Concretely:

- **Exporter (oracle side).** Teach `_bngl.parse_model` to capture each global function's
  **body** (today it captures only `function_names`), and give the exporter an
  *opt-in inlining mode* in which a fitted **function** column emits its body as the
  `observableFormula` (`<body>`) instead of the bare name. The default export stays
  bare-name (model-faithful, lossless, dependency-free) — inlining is the path the
  round-trip oracle drives and that a user wanting a model-portable problem can request. A
  fitted **observable** column always stays bare (an observable is a model species/group,
  not an algebraic expression).
- **Importer (synthesizer side).** When `observableFormula` is an expression,
  `_observable_id_to_column` no longer raises: it (1) validates every free symbol against
  the BNGL entity namespace `_bngl.parse_model` already exposes (parameters ∪ observables ∪
  functions; an unknown symbol is an **error**, never a silent free parameter), (2)
  translates the PEtab math expression into a BNGL function body, and (3) **synthesizes**
  `begin functions`/`<observableId>() = <body>` into the model text before it is written,
  mapping the `.exp` column to `<observableId>`. The model is no longer carried byte-verbatim
  on this path — it gains a targeted `begin functions` edit (the same *kind* of edit ADR-0032
  once made for `__FREE`, before ADR-0034 removed that one).
- **The translator is one reversible pair on the shared seam**, mirroring every other asset
  mapper in `pybnf/petab/`: BNGL-function-body → PEtab-math (export) and PEtab-math →
  BNGL-function-body (import). The hard semantic part — operator precedence, `^`/`**`,
  `log`/`ln`/`exp`/`sqrt` spellings — is written once and run both directions.
- **`petab`/`sympy` is the optional runtime extra `pybnf[petab]`**, pulled in **only** on the
  expression path. PEtab math is a specified, `sympy`-backed grammar (`petab.math`); we
  translate via its parsed tree rather than a fragile string pass-through (ADR-0033 §"Why
  defer" warned exactly against the string approach). The bare-name path stays
  dependency-free and simulator-free; an expression import with `petab` absent raises a clear
  "install `pybnf[petab]`" error, not an `ImportError`.

## The oracle (what makes this gradable)

Two layers, weakest-to-strongest:

1. **Syntactic round trip (fast tier, no simulator).** Start from a BNGL model whose
   measurement model is a function `f() = <body>`. Export **with inlining** →
   `observableFormula = <expr>`. Import → synthesize `g() = <body′>`. Re-export with inlining
   → `<expr′>`. Grade `<body> ≡ <body′>` and `<expr> ≡ <expr′>` (sympy-normalized equality,
   not bytes — the translators are mutually inverse *up to* normalization). This grades the
   translator **pair** against itself — the exporter-first discipline of ADR-0025/0032,
   now available to this chunk because the exporter emits the expression.
2. **Semantic round trip (recovery tier, bngsim).** Simulate the original model and the
   import-synthesized model and assert the observable column is identical. This catches a
   self-consistent-but-wrong translator pair (the failure mode a purely syntactic oracle
   misses). Runs in the opt-in `-m recovery` tier.

## MVP scope (what ships in this chunk)

Inherited from ADR-0033 §"MVP scope," now built rather than deferred — **arithmetic over
existing model entities, no placeholders**:

- Free-symbol validation against the `_bngl` namespace.
- PEtab-math ↔ BNGL-function-body translation via `petab.math`/`sympy`.
- `begin functions` synthesis + column mapping on import; opt-in body inlining on export.
- Both oracle layers above, with at least one crafted multi-operator fixture (a quotient of
  sums like Boehm's, exercised in the *BNGL* scope so it needs no SBML).

## The deferral that remains (unchanged from ADR-0033)

PEtab's `observableParameters`/`noiseParameters` **per-measurement placeholders**
(`observableParameter1_*` / `noiseParameter1_*` substituted per measurement row for
scale/offset or a per-point noise value) have **no direct PyBNF analogue** (PyBNF noise is
per-observable, and there is no per-measurement observable scale/offset). The MVP **excludes**
them; the existing boundary raises stand:

- `import_.py::_observable_id_to_column` — an expression with an observable-parameter
  placeholder still raises (a placeholder is not a model entity, so symbol validation rejects
  it with a message pointing here).
- `measurements.py::read_measurement_table` — a non-numeric `noiseParameters` (a parameter
  id / placeholder, as in Boehm) still raises `NotImplementedError`.

Lifting placeholders is a later ADR. Importing Boehm specifically therefore needs **both**
this layer *and* the placeholder layer *and* the SBML adapter; this chunk delivers the first
and the largest shared piece.

## Why this, not SBML, is next (the sequencing call)

The fitter **already simulates SBML** (`config.py` routes `.xml` to `SbmlModel` /
`BngsimSbmlModel` via RoadRunner/bngsim, and those bind free parameters *by id* — exactly the
contract ADR-0034 adopted for new-era BNGL). So the SBML *model* adapter is mostly lifting
`import_.py::_require_bngl_model` and copying the `.xml` verbatim — cheap, and best done
**after** this layer, because (a) SBML observables are 100% expressions, so SBML import is
inert until the formula layer exists, and (b) deferring SBML keeps the `python-libsbml`
dependency weight off the critical path until it is actually exercised.

## Boundaries (in code, each pointing here)

- `_bngl.py` — `parse_model` gains a `function_bodies` (name → body) mapping alongside
  `function_names`; the bare-name path ignores it.
- `pybnf/petab/observables.py::petab_observable_row` — gains the ability to emit a function
  body as `observable_formula` under the exporter's inlining mode.
- `pybnf/petab/import_.py::_observable_id_to_column` — routes an expression to the translator
  + synthesizer instead of raising; an unknown symbol or a placeholder still raises here.
- A new translator module (e.g. `pybnf/petab/formula.py`) — the reversible
  PEtab-math ↔ BNGL-function-body pair, `petab`/`sympy` imported lazily.

### Implementation notes (confirmed 2026-06-20)

- **Math grammar import path:** `petab.v2.math` (the v2-specific grammar) — `sympify_petab`
  (string → sympy tree) and the `PetabStrPrinter` we subclass both live there. `petab.math`
  is a v1 alias of the same symbols; we use the v2 path.
- **Both directions parse via `sympify_petab(..., evaluate=False)`** (so the written
  structure is preserved) and serialize with **printers we own** — a `PetabStrPrinter`
  subclass for the forward (export-inline) direction and a `sympy.StrPrinter` subclass for
  the reverse (import-synthesis) direction. BNGL math differs from sympy's default on the
  `^` power operator, the `ln`/`log10`/`log2`/`sqrt` spellings, and BNGL's zero-arg `func()`
  reference convention; the PEtab side needs a fix on top of petab's own printer (below).
- **Why we own *both* printers, not `petab_math_str`:** petab 0.8.x's `petab_math_str`
  serializes a one-half power (a `sqrt`) as the precedence-unsafe `z ^ 1/2`, which re-parses
  as `(z^1)/2 = z/2` — a *silent* corruption of the measurement model that petab's own
  validator still accepts (`z ^ 1/2` is valid PEtab math, it just means the wrong thing).
  Our forward printer overrides `_print_Pow` to parenthesize a non-integer rational exponent
  (`z ^ (1/2)`), which petab parses correctly and the validator accepts; the reverse printer
  is precedence-safe by construction. Only `sqrt` (sympy's `Rational(1/2)` exponent) triggers
  it — written powers like `z^(1/2)`/`z^0.5` floatify and parenthesize fine.
- **Standing tripwire (`formula._assert_round_trips`):** the export direction re-parses its
  own emitted string and refuses (raises) any serialization that does not evaluate equal to
  the source expression at several distinct positive sample points — numeric, not symbolic,
  because petab floatifies literals so a correct `sqrt` round trips as a `1.0/2.0` Float
  exponent that `simplify`/`equals` call undecidable. So even a *future* serializer defect
  (not just the known `sqrt` one) surfaces as a loud refusal, never a silent wrong formula —
  what makes "a wrong observableFormula is worse than a refused one" enforceable.
- **BNGL function references** (`f()` for a global function) are bridged by a bounded,
  anchored rename of the *known* function names (export side strips `f()`→`f`; the BNGL
  printer re-appends `()` for a function-kind symbol) — not a general math tokenizer, which
  stays the job of `sympify_petab`.

## Consequences

- The importer reads conformant **BNGL** v2 problems with expression observables — not just
  PyBNF's own bare-name exports — with oracle backing, advancing "reads the ecosystem"
  honestly rather than by self-round-trip alone.
- The exporter can emit a model-portable problem (the function inlined into the table) for
  consumers that cannot read a BNGL function in the model.
- `petab`/`sympy` enters as an *optional runtime extra*; core and the bare-name path stay
  dependency-free (ADR-0019).
- The SBML model adapter becomes a small, well-scoped follow-on rather than a parallel build.
- See ADR-0025 (exporter-first; a function is the measurement model), ADR-0026 (the BNGL
  model adapter + entity namespaces), ADR-0032 (importer read path + the round-trip
  discipline), ADR-0033 (the boundary this supersedes; placeholder deferral stands), and
  ADR-0034 (bind-by-id; the verbatim-carry this chunk edits on the expression path).

## Addendum (2026-09-25): the inlined body is read with BioNetGen's grammar, and the tripwire checks it against BioNetGen (#908)

The export direction parsed a BNGL function body with PEtab's grammar (`sympify_petab`, after
renaming `g()` to `g`). BNGL is not PEtab math, and two differences changed the number with no
error: BNGL attaches a unary sign to the operand it precedes, so `-k^2` is `(-k)^2`, where
PEtab reads `-(k^2)`; and BNGL folds `^` left to right, so `a^b^c` is `(a^b)^c`, where PEtab
reads `a^(b^c)`. The tripwire could not see either, because it compared PEtab's parse of the
body with PEtab's parse of the output, and a body misread in the first place passes that.
Other differences failed loudly but wrongly: a comparison used as a number, `if()`, `asin`,
`_pi()`, `sum`/`avg`, a three-argument `min`, `obsA()`, and the literals `.5` and `5.`.

**Decision.** `pybnf/petab/_bngl_math.py` parses the body with BioNetGen's grammar
(`Perl2/Expression.pm`: one unary sign per operand, a sign folded into a numeric literal,
binary operators folded left to right in the order `^`, `* /`, `+ -`, comparisons,
`&& ||`), prints the tree as PEtab math with explicit parentheses wherever the grammars could
disagree, and turns BNGL's numeric comparisons and `if()` into `piecewise`. The tripwire for
this direction is now `formula._assert_matches_bngl`: it evaluates the tree with BioNetGen's
semantics in floating point and the emitted formula as the measurement layer would (numpy),
at fixed pseudo-random points, and refuses on any disagreement or when no point can be
checked. `_assert_round_trips` stays for the PEtab-to-PEtab rewrites, whose input is PEtab.

The reading that decides a fitted value is the simulators', not BNG2.pl's parser: BNG2.pl
writes the body into the `.net`/XML file and `run_network`, NFsim and bngsim evaluate that
text. They agree with the parser everywhere but two places. A negative literal as the base
of `^`: `-2^x` and `(-2)^x` both reach the network file as `-2^x` and are evaluated as
`-(2^x)`, while the parser means `(-2)^x`. And `if(c, a, b)`: `run_network` takes `a` only
when `c` exceeds 0.5, bngsim, NFsim and the parser whenever `c` is nonzero, which agree only
when `c` is a comparison or `&&`/`||`. Both constructs are refused (`NotImplementedError`;
the second unless `c` is a comparison or a logical expression), as are
constructs with no exact PEtab reading PyBNF can import back (`rint`, `time()`, `mratio`,
`TFUN`/`tfun`, a function or observable called with arguments). `**`, `~=`, `!` and `~` are
accepted by BNG2.pl but no simulator compiles them, so a body using one is refused as
malformed (`PybnfError`). The oracle is a table of BNG2.pl's own function values in
`tests/test_petab_formula.py`, re-derived from a live BNG2.pl when one is on `PATH`.

**Relation to #681.** `_bngl_math.py` does not import `_bngl_expr.py`, the parameters-block
evaluator #681 planned to delete once libpetab carried its port, so that deletion would need no
change here. (Update, 2026-12-10: #681 was closed without the deletion; the evaluator stays.) The two read the same grammar for different consumers: a parameter is evaluated by
BNG2.pl's Perl (where `**` works and `-2^2` is 4), a function by a simulator reading the network
file. The randomized differential test that checks this translator against that evaluator
lives in `tests/test_petab_bngl_expr.py`.

This supersedes, for the export direction only, the implementation notes above that say both
directions parse via `sympify_petab` and that `f()` references are bridged by a bounded rename.
