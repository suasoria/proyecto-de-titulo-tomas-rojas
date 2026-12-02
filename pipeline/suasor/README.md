# `suasor` — dual-layer circuit runners + metaheuristic optimizer

Extracted from `pipeline/orchestrator.ipynb` (SUA-27) so the same code can be driven from a
notebook cell, a script, or a search loop that calls it hundreds of times.

```
suasor/
  config.py       tool paths (wolframscript, ClassicDSD, CRNSimulator.m), timeouts, preflight()
  runners.py      Layer 1 / Layer 2 runners, trace comparison, truth-table checks
  orchestrate.py  run_circuit() / run_all() / run_truth_table() - one circuit end to end
  search.py       PROBLEM-AGNOSTIC search core
  massaction.py   in-process stiff ODE integrator for compiled networks (stdlib; numpy optional)
  thermo.py       NUPACK 4.0.2 wrapper: DNA energies of explicit multi-strand structures
  kinetics.py     Multistrand 2.2 wrapper: displacement rates for finalists only
  oracles/
    seesaw_and.py   oracle plugin #1: seesaw AND gate parameter search
    seesaw_leak.py  oracle plugin #2: leak reduction under a truth-table constraint
pipeline/
  optimize_seesaw_and.py    driver for oracle #1
  optimize_seesaw_leak.py   driver for oracle #2
  test_suasor.py            78 checks, no simulators needed
  fixtures/                 recorded simulator output the tests stand on
circuits/seesaw_and/
  leak_model.json           which dsd.dna domains form each wire, which wires are searchable,
                            which compiled species take part in each leak route
```

The dependency arrow runs one way and is enforced by a test:

```
oracles/*  ->  search  (+ runners, config, massaction, thermo)
search     ->  stdlib only
massaction ->  stdlib only (uses numpy if it happens to be installed)
thermo     ->  NUPACK 4.0.2, imported lazily; nothing else in the package needs it
kinetics   ->  Multistrand 2.2, imported lazily; imported by NOTHING in the package
               (a test enforces this: one call per estimate costs seconds to minutes)
```

`pipeline/test_suasor.py` asserts that `search.py` imports nothing of ours, and drives the
search core with a Rosenbrock oracle that has no chemistry in it at all.

## The search core (`search.py`)

| piece | role |
| --- | --- |
| `Param(name, low, high, log=False, unit="")` | one tunable knob; `log=True` for quantities spanning decades (rate constants), so steps are multiplicative |
| `ParamSpace([Param, ...])` | the candidate representation: `sample()`, `clip()`, `mutate()` |
| `Candidate = dict[str, Any]` | a candidate is just a dict — trivially serialisable and loggable |
| `Eval(score, solved, detail)` | `score` is maximised; `solved` is the problem's own verdict; `detail` is logged verbatim |
| `Oracle` (Protocol) | the plug-in contract: a `.space`, a `.name`, and `evaluate(candidate) -> Eval` |
| `IntParam(name, low, high)` | an integer knob (a length, a count) |
| `ChoiceParam(name, choices)` | one of a fixed set of values |
| `SeqParam(name, length, alphabet, fixed=, valid=)` | a string knob. `valid` is a predicate the oracle supplies; the core only ever returns strings it accepts and never learns what they mean |
| `ParamSpace(params, constraint=)` | `constraint` is a predicate on a whole candidate, for conditions that couple knobs |
| `random_search(...)` | uniform sampling at a given budget: the control for every search result |
| `hill_climb(...)` | stochastic hill climbing, adaptive step size, optional random restarts (`patience`) |
| `anneal(...)` | simulated annealing, geometric cooling from `t_hot` to `t_cold` |
| `Trajectory` / `Step` | every evaluation in order; tracks `best` (by score), `solution` (best *satisfying* candidate) and `first_solved_at` separately |

`best` and `solution` are deliberately distinct. A continuous fitness is a proxy for the
verdict, not the verdict, so an almost-there candidate can outscore a marginally
satisfying one — `traj.answer` returns the solution when there is one, else the best score.

## Writing the next oracle

To add a leakage-reduction or efficiency objective, write one class. Nothing in
`search.py` changes.

```python
from suasor.search import Eval, Param, ParamSpace

class MyOracle:
    name = "my_circuit/leakage"

    def __init__(self):
        self.space = ParamSpace([
            Param("k_leak",  1e-9, 1e-5, log=True, unit="/nM/s"),
            Param("c_gate", 10.0, 250.0,           unit="nM"),
        ])

    def evaluate(self, candidate) -> Eval:
        ...                       # run the simulator(s) however this problem needs
        return Eval(score=-leak,  # higher is better
                    solved=leak < budget,
                    detail={"leak_nM": leak})
```

Then `hill_climb(MyOracle())` or `anneal(MyOracle())` works immediately.

Three things worth copying from `oracles/seesaw_and.py`:

1. **Auto-discover the knobs** from the compiled model rather than hard-coding them, so the
   search space cannot drift out of sync with the circuit. `seesaw_and` derives its knobs
   from `ClassicDSD --text`: each distinct rate literal becomes one knob (rates sharing a
   literal share a physical origin, so they stay tied), and each concentration that is
   invariant across truth-table cases becomes one knob.
2. **Exclude what defines the problem.** The seesaw oracle refuses to tune the input
   concentrations — they are the truth table's independent variable, and a search allowed
   to move them would "solve" the problem by changing the question.
3. **Make the score continuous and the verdict discrete.** Score with signed margins so
   there is gradient-like signal; decide `solved` with the same predicate the rest of the
   pipeline uses (`runners.classify()`), never with the score.

### Score shaping, the part that took the most iteration

For a multi-case objective, `min(margins)` is the intuitive score and a poor one: only the
worst case has any gradient, so repairing one of three broken cases earns nothing. A plain
sum or mean is worse in the other direction — in the seesaw AND, case 11's margin reaches
+8 band-widths and will happily pay for violations in the other three. What works:

```
score = sum_i min(m_i, 1.0) + 0.05 * min_i m_i
```

Every failing case contributes its own gradient; capping each term at one band-width stops
an over-satisfied case from buying a violation; the small `min` term keeps widening the
worst-case noise margin once everything else has saturated.

## Gotcha: Wolfram scientific notation

`runners.rate_to_wolfram()` exists because ClassicDSD `--text` emits .NET float literals
(`5E-05`) and **`E` is Euler's number in Wolfram** — `5E-05` evaluates to `5*E - 5` =
8.5914, and lowercase `e` is no better. Only `*^` works. Interpolating a rate or
concentration into a `.wls` without this conversion silently runs a different model: it was
making every auto-derived toehold rate ~172,000x too large, which is what the
"NDSolve vs Oslo disagree" note in `circuits/seesaw_and/cases.json` was really recording.
`test_suasor.py` has a regression test.

## The leak oracle (`oracles/seesaw_leak.py`)

Added 2026-11-13. The module docstring is the reference; this is the map.

A candidate is a set of design decisions: the 3-nt toehold core, the five 15-nt
recognition domains of the AND gate's wires, and the five complex concentrations. No rate
constant is a knob. One evaluation does this:

1. checks the sequence design criteria (`DesignCriteria`);
2. computes, with NUPACK 4.0.2 at 20 C (12.5 mM Mg2+, 0.05 M Na+), the toehold binding energy, the extended threshold
   toehold energy, the toehold accessibility of every free signal strand, and the free
   energies of the intermediates of zero-toehold displacement for each leak route;
3. turns those into rate constants, anchored so that the published sequences reproduce
   the published constants exactly;
4. integrates the compiled network plus the leak reaction for the four truth-table cases
   and a blank case with no input (`massaction`, or Layer 1 with `backend="wolfram"`);
5. scores `log10(leak_ref / leak)` if the candidate is feasible, and a penalty below every
   feasible score if it is not. Feasible means the truth table is met and each case keeps
   90 % of the reference design's margin in that case.

```
python pipeline/optimize_seesaw_leak.py                      # control + two searches + confirm
python pipeline/optimize_seesaw_leak.py --attribute          # plus one search per knob group
python pipeline/optimize_seesaw_leak.py --tune concentrations
python pipeline/optimize_seesaw_leak.py --reference outputs/opt_.../trajectory_recover.json
python pipeline/optimize_seesaw_leak.py --backend wolfram --max-evals 60
```

`confirm()` re-runs the winner through Layer 1 (full model, if `wolframscript` exists) and
through Layer 2 (the designed network compiled by ClassicDSD from a rewritten `dsd.dna`).

What the leak numbers are: predictions of a model in which leak is the published
fuel-gate leak constant scaled by an equilibrium-energy surrogate. Multistrand, the
kinetic check, runs only on finalists and is never called from the search loop. Read the MAPPING NOTES in the module docstring before quoting a number.

## Running without Windows, and other environment switches

| variable | effect |
| --- | --- |
| `SUASOR_PROJECT_ROOT` | project root, if the package is not at `<root>/pipeline/suasor` |
| `SUASOR_WOLFRAMSCRIPT` | path to `wolframscript` |
| `SUASOR_CLASSIC_DSD` | path to `ClassicDSD.exe` |

On a machine that cannot execute `ClassicDSD.exe`, `config.classic_dsd_cmd()` falls back to
`dotnet ClassicDSD.dll` and sets `DOTNET_ROLL_FORWARD=Major` so a newer runtime can host the
netcoreapp3.1 build. On Windows with the .exe present nothing changes.

`cases.json` of `seesaw_and` now has `crn_gates: true`: Layer 1 gates the verdict and must
agree numerically with Layer 2 (`cross_layer` check). If Layer 1 cannot run, the verdict is
FAIL unless `require_layer1=False` is passed to `run_circuit()` / `run_all()`.
