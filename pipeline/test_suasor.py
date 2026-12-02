"""Self-contained checks for the suasor search core, the in-process integrator, both
oracles and the two bugs fixed in SUA-27.

Run:  python pipeline/test_suasor.py

No Wolfram, no ClassicDSD, no pytest - these tests must stay fast and tool-free so they
can run before touching the simulators. The point of the first group is to prove the
claim the architecture makes: the search core drives a problem that has nothing to do with
DNA circuits, using only ParamSpace + Oracle.

Groups 6 and 7 stand in for the simulators with two fixtures recorded from them:
fixtures/seesaw_and_compiled.json (what ClassicDSD --text prints for the seesaw AND gate)
and fixtures/layer1_reference_evals.json (what Layer 1 returned for 80 parameter sets).
Group 8 needs NUPACK 4.0.2 and is skipped, loudly, without it.
"""
from __future__ import annotations

import math
import random
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from suasor.runners import rate_to_float, rate_to_wolfram  # noqa: E402
from suasor.search import (ChoiceParam, Eval, IntParam, Param, ParamSpace,  # noqa: E402
                           SeqParam, anneal, hill_climb, random_search)

FAILURES: list[str] = []


def check(cond: bool, label: str) -> None:
    print(f"  [{'PASS' if cond else 'FAIL'}] {label}")
    if not cond:
        FAILURES.append(label)


# =============================================================================
# 1. A non-DNA oracle: the search core must not care what it is optimising
# =============================================================================

class RosenbrockOracle:
    """Maximise -Rosenbrock(x, y) with a log-scaled third knob. Nothing chemical here.

    The classic Rosenbrock banana: a narrow curved valley, so coordinate-wise steps make
    slow progress and the search has to move two knobs together - the same pathology real
    parameter couplings cause.
    """
    name = "test/rosenbrock"

    def __init__(self, tol: float = 0.5):
        self.space = ParamSpace([
            Param("x", -2.0, 2.0),
            Param("y", -1.0, 3.0),
            Param("scale", 1e-3, 1e3, log=True, unit="dimensionless"),
        ])
        self.tol = tol
        self.calls = 0

    def evaluate(self, c) -> Eval:
        self.calls += 1
        x, y, s = c["x"], c["y"], c["scale"]
        f = (1 - x) ** 2 + 100 * (y - x * x) ** 2 + (math.log10(s)) ** 2
        return Eval(score=-f, solved=f < self.tol,
                    detail={"f": round(f, 5), "x": x, "y": y})


print("1. problem-agnostic search core (no DNA anywhere)")
o = RosenbrockOracle()
t = hill_climb(o, max_evals=4000, sigma=0.08, seed=3, patience=250)
check(t.solved, f"hill_climb solves a non-DNA oracle ({len(t.steps)} evals, "
                f"f={t.answer[1].detail['f']})")
check(t.answer[1].detail["f"] < o.tol, "hill_climb's reported answer really satisfies it")

o2 = RosenbrockOracle()
t2 = anneal(o2, max_evals=4000, sigma=0.1, t_hot=5.0, t_cold=0.001, seed=3)
check(t2.solved, f"anneal solves the same oracle ({len(t2.steps)} evals, "
                 f"f={t2.answer[1].detail['f']})")
check(o.calls == len(t.steps),
      "oracle is called exactly once per recorded evaluation (no hidden evaluations)")

# The architectural claim: the core depends on nothing of ours. Check the import
# statements, not the prose - the module docstring naturally names the domain it is
# deliberately independent of.
import ast  # noqa: E402

import suasor.search as _s  # noqa: E402

_tree = ast.parse(Path(_s.__file__).read_text(encoding="utf-8"))
_imported = set()
for _n in ast.walk(_tree):
    if isinstance(_n, ast.Import):
        _imported.update(a.name.split(".")[0] for a in _n.names)
    elif isinstance(_n, ast.ImportFrom):
        _imported.add((_n.module or "").split(".")[0] if _n.level == 0 else "<relative>")
check(_imported <= {"json", "math", "random", "time", "dataclasses", "pathlib", "typing",
                    "__future__"},
      f"suasor/search.py imports stdlib only, nothing of ours (imports: {sorted(_imported)})")
check("<relative>" not in _imported,
      "suasor/search.py has no relative imports (no dependency on runners/config/oracles)")


# =============================================================================
# 2. ParamSpace behaviour
# =============================================================================

print("\n2. candidate representation")
sp = ParamSpace([Param("lin", 0.0, 10.0), Param("lg", 1e-6, 1e-2, log=True)])
rng = random.Random(0)
samples = [sp.sample(rng) for _ in range(400)]
check(all(0.0 <= c["lin"] <= 10.0 and 1e-6 <= c["lg"] <= 1e-2 for c in samples),
      "sample() respects bounds")
lg = sorted(c["lg"] for c in samples)
decades = [sum(1 for v in lg if 10 ** -(d + 1) <= v < 10 ** -d) for d in (2, 3, 4, 5)]
check(min(decades) > 40, f"log params sample log-uniformly across decades ({decades})")
check(sp.clip({"lin": 99.0, "lg": 1e-12}) == {"lin": 10.0, "lg": 1e-6}, "clip() clamps to bounds")
try:
    sp.clip({"lin": 1.0})
    _clip_raised = False
except ValueError as e:
    _clip_raised = "lg" in str(e)
check(_clip_raised, "clip() rejects a candidate missing a knob, naming it")
mutated = [sp.mutate({"lin": 5.0, "lg": 1e-4}, rng) for _ in range(400)]
n_changed = [sum(1 for k in ("lin", "lg") if m[k] != {"lin": 5.0, "lg": 1e-4}[k])
             for m in mutated]
check(set(n_changed) <= {1, 2} and n_changed.count(2) > 20,
      "mutate() moves 1 knob usually and >1 sometimes")
check(all(0.0 <= m["lin"] <= 10.0 and 1e-6 <= m["lg"] <= 1e-2 for m in mutated),
      "mutate() stays in bounds")


# =============================================================================
# 3. Regression: a solving candidate must not be lost to a higher-scoring failure
# =============================================================================

print("\n3. regression - solution tracking vs best-by-score")


class TrickOracle:
    """Evaluation 1 solves with score 1.0; evaluation 2 scores 2.0 but does not solve.

    A continuous fitness is only a proxy for the verdict, so this ordering is possible and
    the trajectory has to keep the solution rather than the top score.
    """
    name = "test/trick"

    def __init__(self):
        self.space = ParamSpace([Param("a", 0.0, 1.0)])
        self.n = 0

    def evaluate(self, c) -> Eval:
        self.n += 1
        if self.n == 2:
            return Eval(score=1.0, solved=True, detail={"tag": "the solution"})
        if self.n == 3:
            return Eval(score=2.0, solved=False, detail={"tag": "higher score, unsolved"})
        return Eval(score=0.0, solved=False, detail={"tag": "start"})


tr = TrickOracle()
t3 = hill_climb(tr, start={"a": 0.5}, max_evals=4, seed=0, stop_when_solved=False)
check(t3.solved, "trajectory reports solved when any evaluation solved")
check(t3.best_eval.score == 2.0, "best_eval is still the highest score")
check(t3.solution_eval is not None and t3.solution_eval.detail["tag"] == "the solution",
      "solution_eval is the solving candidate")
check(t3.answer[1].detail["tag"] == "the solution",
      "answer returns the solution, not the higher-scoring failure")
tr2 = TrickOracle()
tr2.n = 5  # never solves
t4 = hill_climb(tr2, start={"a": 0.5}, max_evals=3, seed=0)
check(not t4.solved and t4.answer[1] is t4.best_eval,
      "with no solution, answer falls back to best-by-score")


# =============================================================================
# 4. Regression: Wolfram scientific notation (the 172,000x rate bug)
# =============================================================================

print("\n4. regression - ClassicDSD .NET float literals -> Wolfram")
cases = {
    "5E-05": ("5*^-5", 5e-05),
    "(0.002 + 5E-05)": ("(0.002 + 5*^-5)", 0.00205),
    "1E-08": ("1*^-8", 1e-08),
    "26": ("26", 26.0),
    "0.0003": ("0.0003", 0.0003),
    "5e-05": ("5*^-5", 5e-05),
}
for tok, (want_wl, want_f) in cases.items():
    check(rate_to_wolfram(tok) == want_wl,
          f"rate_to_wolfram({tok!r}) == {want_wl!r} (got {rate_to_wolfram(tok)!r})")
    check(abs(rate_to_float(tok) - want_f) <= abs(want_f) * 1e-12,
          f"rate_to_float({tok!r}) == {want_f}")
check("E" not in rate_to_wolfram("5E-05"),
      "no bare 'E' survives conversion (Wolfram would read it as Euler's number)")
check(rate_to_wolfram("1E+15") == "1*^15" and rate_to_float("1E+15") == 1e15,
      "a '+' exponent sign is dropped, not passed to Wolfram ('1E+15' -> '1*^15')")


# =============================================================================
# 5. Non-real knobs: integers, choices, strings with predicates
# =============================================================================

print("\n5. integer, choice and string knobs (still no DNA in the core)")
rng = random.Random(11)
ip = IntParam("n", 3, 9)
iv = [ip.perturb(6, 0.15, rng) for _ in range(300)]
check(all(isinstance(v, int) and 3 <= v <= 9 for v in iv) and 6 not in iv,
      "IntParam.perturb stays in bounds and always moves")
check(all(ip.perturb(9, 0.15, rng) < 9 for _ in range(50)),
      "IntParam.perturb steps back from a bound instead of sticking to it")
cp = ChoiceParam("c", ("x", "y", "z"))
check(all(cp.perturb("x", 0.1, rng) in ("y", "z") for _ in range(50)),
      "ChoiceParam.perturb picks a different choice")

# A string knob whose meaning the core cannot know: no 'bb' allowed, ends fixed.
no_bb = lambda v: "bb" not in v                                     # noqa: E731
sq = SeqParam("s", 10, "ab", fixed=((0, "a"), (9, "a")), valid=no_bb)
sv = [sq.sample(rng) for _ in range(200)]
check(all(len(v) == 10 and v[0] == "a" and v[9] == "a" and no_bb(v) for v in sv),
      "SeqParam.sample honours fixed positions and the validity predicate")
mv, cur = [], sv[0]
for _ in range(300):
    cur = sq.perturb(cur, 0.2, rng)
    mv.append(cur)
check(all(v[0] == "a" and v[9] == "a" and no_bb(v) for v in mv) and len(set(mv)) > 20,
      "SeqParam.perturb only produces acceptable strings, and does move")
for bad_v, why in (("abab", "wrong length"), ("abcabababa", "outside alphabet"),
                   ("bbabababaa", "fixed position")):
    try:
        sq.clip(bad_v)
        ok_ = False
    except ValueError:
        ok_ = True
    check(ok_, f"SeqParam.clip rejects a string that is not in the space ({why})")

# a constraint that couples two knobs
differ = lambda c: sum(x != y for x, y in zip(c["p"], c["q"])) >= 4   # noqa: E731
sp2 = ParamSpace([SeqParam("p", 8, "ab"), SeqParam("q", 8, "ab"), IntParam("k", 0, 5)],
                 constraint=differ)
cs = [sp2.sample(rng) for _ in range(100)]
check(all(differ(c) for c in cs), "ParamSpace.sample honours a whole-candidate constraint")
cur = cs[0]
ok_ = True
for _ in range(300):
    cur = sp2.mutate(cur, rng, sigma=0.3)
    ok_ = ok_ and differ(cur)
check(ok_, "ParamSpace.mutate honours it too")
check(json_ok := (lambda j: all("type" in e for e in j))(sp2.as_json()),
      "every knob type serialises itself for the trajectory")


class StringOracle:
    """Find a hidden string under a constraint. A sequence problem with no chemistry."""
    name = "test/hidden-string"
    target = "abbaabab" + "baababba"

    def __init__(self):
        self.space = ParamSpace([SeqParam("p", 8, "ab"), SeqParam("q", 8, "ab")],
                                constraint=differ)

    def evaluate(self, c) -> Eval:
        got = c["p"] + c["q"]
        hits = sum(x == y for x, y in zip(got, self.target))
        return Eval(score=float(hits), solved=hits == 16, detail={"hits": hits})


so = StringOracle()
ts_ = hill_climb(so, max_evals=1500, sigma=0.15, seed=4, patience=200)
check(ts_.solved, f"hill_climb solves a string-valued oracle ({len(ts_.steps)} evals)")
tr_ = random_search(RosenbrockOracle(), max_evals=50, seed=1)
check(len(tr_.steps) == 50 and tr_.algorithm == "random_search"
      and tr_.best_eval.score == max(s_.score for s_ in tr_.steps),
      "random_search evaluates exactly its budget and reports the best sample")


# =============================================================================
# 6. The in-process integrator against known answers and against Layer 1
# =============================================================================

print("\n6. in-process mass-action integrator (suasor.massaction)")
import json  # noqa: E402

from suasor import massaction as ma  # noqa: E402
from suasor.runners import parse_dsd_text_output  # noqa: E402

FIX = Path(__file__).resolve().parent / "fixtures"

r1 = ma.integrate([ma.Reaction((("A", 1),), (("B", 1),), 0.3)], {"A": 2.0}, 10.0)
check(r1.ok and abs(r1.final["A"] - 2.0 * math.exp(-3.0)) < 1e-5,
      f"first-order decay matches the closed form (A={r1.final['A']:.7f})")
# A + B <-> C at equilibrium: [C]/([A][B]) = kf/kr, with A0 = B0 = 1
r2 = ma.integrate([ma.Reaction((("A", 1), ("B", 1)), (("C", 1),), 5.0),
                   ma.Reaction((("C", 1),), (("A", 1), ("B", 1)), 2.0)],
                  {"A": 1.0, "B": 1.0}, 200.0)
a_eq = (-2.0 + math.sqrt(4.0 + 4 * 5.0 * 2.0)) / (2 * 5.0)
check(abs(r2.final["A"] - a_eq) < 1e-5 and abs(r2.final["A"] + r2.final["C"] - 1.0) < 1e-6,
      "reversible binding reaches the analytic equilibrium and conserves mass")
# stiff: fast pre-equilibrium feeding a slow step, 9 decades between rate constants
r3 = ma.integrate([ma.Reaction((("A", 1),), (("B", 1),), 1e4),
                   ma.Reaction((("B", 1),), (("A", 1),), 1e4),
                   ma.Reaction((("B", 1),), (("C", 1),), 1e-5)],
                  {"A": 1.0}, 1e5, outputs=[0.0, 5e4, 1e5], record=["C"])
c_exact = 1.0 - math.exp(-0.5e-5 * 1e5)
check(r3.ok and abs(r3.final["C"] - c_exact) < 1e-5,
      f"stiff system (rates 1e4 and 1e-5) integrates to the right answer in {r3.steps} steps")
check(len(r3.trace) == 3 and abs(r3.trace[1]["C"] - (1.0 - math.exp(-0.25))) < 1e-4,
      "output at requested times comes from the continuous extension")

comp = json.loads((FIX / "seesaw_and_compiled.json").read_text(encoding="utf-8"))["cases"]
ref = json.loads((FIX / "layer1_reference_evals.json").read_text(encoding="utf-8"))
crn = {c: parse_dsd_text_output(t) for c, t in comp.items()}
RA = {"5E-05": "k_toehold_bind", "26": "k_toehold_unbind", "(0.002 + 5E-05)": "k_threshold"}
CA = {"thresholdL": "c_threshold", "gateL": "c_gate_sum", "gateLU1": "c_gate_out",
      "signalU2": "c_fuel", "reporter": "reporter_conc"}


def _seesaw_final(cand, case, **kw):
    c = crn[case]
    rx = ma.reactions_from_crn(c["reactions"], lambda tok: cand[RA[tok]])
    y0 = {sp_: (cand[CA[sp_]] if sp_ in CA else rate_to_float(a)) for sp_, a in c["concs"]}
    r = ma.integrate(rx, y0, float(c["t_end"]), **kw)
    return r.final[c["output_species"]] if r.ok else None


worst, n_cmp = 0.0, 0
for smp in ref["samples"][::4]:
    for case in ("00", "01", "10", "11"):
        y = _seesaw_final(smp["candidate"], case)
        w = smp["finals"]["yout_" + case]
        worst = max(worst, abs(y - w) / (abs(w) + 1e-3) if y is not None else 1.0)
        n_cmp += 1
check(worst < 1e-4, f"agrees with Layer 1 (Wolfram NDSolve) on {n_cmp} stored simulations "
                    f"of the seesaw AND gate (worst relative difference {worst:.1e})")
stock_s = next(s_ for s_ in ref["samples"] if s_["tag"] == "reference_stock")
y_py = _seesaw_final(stock_s["candidate"], "11", use_numpy=False)
check(abs(y_py - stock_s["finals"]["yout_11"]) < 1e-3,
      f"the pure-Python linear algebra path gives the same answer (y11={y_py:.5f})")


# =============================================================================
# 7. First oracle without its tools: nothing changed for Layer 1
# =============================================================================

print("\n7. first oracle - behaviour preserved by the refactor")
import hashlib  # noqa: E402
import tempfile  # noqa: E402

from suasor.oracles import SeesawAndOracle  # noqa: E402

_tmp = Path(tempfile.mkdtemp(prefix="suasor_test_"))
o1 = SeesawAndOracle(work_dir=_tmp / "o1", backend="python", compiled_text=comp,
                     keep_all_evals=False)
check(len(o1.space) == 8 and set(o1.space.names) == set(RA.values()) | set(CA.values()),
      "the eight knobs are discovered from the compiled network as before")
# md5 of the Wolfram script the oracle wrote for the published parameters on
# 2026-09-28 (outputs/opt_seesaw_and_20260928_175027/reference_stock/crn.wls), the run
# whose Layer-1 and Layer-2 results agree to five decimal places.
check(hashlib.md5(o1._wls(o1.stock_candidate()).encode()).hexdigest()
      == "5bf9e642f5dccd1fa392043a64b00e2a",
      "the Layer-1 script for the published parameters is byte-identical to the "
      "validated one")
ev1 = o1.evaluate(o1.stock_candidate())
check(ev1.solved and abs(ev1.detail["min_margin"] - 0.7841) < 2e-4,
      f"python backend: published design passes with worst margin "
      f"{ev1.detail['min_margin']} (Layer 1 recorded 0.7841)")
broken = {**o1.stock_candidate(), "c_threshold": 15.0, "k_threshold": 1e-4,
          "c_gate_out": 190.0, "k_toehold_bind": 6e-4, "reporter_conc": 25.0}
evb = o1.evaluate(broken)
# Layer 1 recorded this start as 1,1,1,1 with every output pinned at the 25 nM of
# reporter (outputs/opt_seesaw_and_20260910_223758/trajectory_recover.json, score -11.2).
check(not evb.solved and evb.detail["table"] == "1111" and abs(evb.score + 11.2) < 1e-3
      and all(abs(r_["y"] - 25.0) < 1e-3 for r_ in evb.detail["cases"]),
      f"python backend: the deliberately broken start reads {evb.detail['table']} with "
      f"score {evb.score:.2f}, as Layer 1 recorded it")


# =============================================================================
# 8. Leak oracle (needs NUPACK 4.0.2)
# =============================================================================

print("\n8. leak oracle (suasor.oracles.seesaw_leak)")
from suasor import thermo  # noqa: E402

if not thermo.available():
    print("  [SKIP] NUPACK is not importable in this interpreter - group 8 not run.")
    print("         Install NUPACK 4.0.2.x as described in SETUP_ARCH.md, section 4.")
else:
    from suasor.oracles.seesaw_leak import (DesignCriteria, SeesawLeakOracle,  # noqa: E402
                                            find_fuel_gate_leak, longest_common_run,
                                            _max_periodic)

    print(f"  NUPACK {thermo.version()}")
    th = thermo.Thermo(20.0)
    top = "CATTCCTACATTTCA"
    e_dup = th.eval_pairs([top, thermo.revcomp(top)], [((0, i), (1, 14 - i)) for i in range(15)])
    check(-25.0 < e_dup < -10.0,
          f"a 15-bp DNA duplex has a sensible nearest-neighbour energy ({e_dup:.2f} kcal/mol)")
    check(th.eval_pairs([top, thermo.revcomp(top)], []) == 0.0
          and 0.0 < th.prob_unpaired(top, 5, 8) <= 1.0,
          "open structure has zero energy; unpaired probability is a probability")
    try:
        th.eval_pairs(["AAAA", "TTTT"], [((0, 0), (1, 0)), ((0, 1), (1, 1))])
        ok_ = False
    except ValueError:
        ok_ = True
    check(ok_, "a crossing (non-nested) structure is rejected instead of mis-scored")

    crit = DesignCriteria()
    check(longest_common_run("CACCACCAAACTTCA", "CATCACCACTATACA") == 6,
          "longest common run of two published wires is 6 nt")
    check(not crit.domain_ok("CATTTTTTTTTTTCA") and crit.domain_ok("CATTCCTACATTTCA"),
          "run-length criterion rejects the poly-T fuel domain, accepts a wire")

    lk = find_fuel_gate_leak(crn["11"]["reactions"], "gateLU1", "signalU2")
    check((lk["gate_invader"], lk["released"]) == ("sp9", "sp13"),
          f"fuel-gate leak found from the catalytic cycle: gateLU1 + signalU2 <-> "
          f"{lk['gate_invader']} + {lk['released']}")
    try:
        find_fuel_gate_leak(crn["11"]["reactions"], "gateL", "signalU2")
        ok_ = False
    except RuntimeError:
        ok_ = True
    check(ok_, "a gate/fuel pair with no catalytic cycle is refused")

    ol = SeesawLeakOracle(work_dir=_tmp / "leak", compiled_text=comp)
    refc, refd = ol.reference_candidate(), ol.reference_eval.detail
    check(refd["rates"] == {"k_toehold_unbind": 26.0, "k_toehold_bind": 5e-05,
                            "k_threshold": 0.00205}
          and refd["k_leak"] == {"fuel_gate_X23": 1e-09},
          "published sequences reproduce the published rate constants exactly")
    check(refd["feasible"] and not ol.reference_eval.solved and refd["leak_ratio"] == 1.0,
          f"reference is feasible, not solved, leak {refd['leak_nM']:.4f} nM in the blank case")
    check(not ol.design_violations(refc) and len(ol.criteria.notes) == 2,
          f"published wires satisfy the criteria once relaxed ({', '.join(ol.criteria.notes)})")
    # leak in the blank case is linear in the leak rate constant while leak is small
    ol2 = SeesawLeakOracle(work_dir=_tmp / "leak2", compiled_text=comp, k_leak_ref=2e-9)
    lin = ol2.reference_eval.detail["leak_nM"] / refd["leak_nM"]
    check(abs(lin - 2.0) < 0.02, f"doubling k_leak doubles blank-case output (x{lin:.4f})")
    # the designed network with leak switched off reproduces the first oracle
    ol._leak_off = True
    nl = ol.simulate(refc, None)["finals"]
    ol._leak_off = False
    check(abs(nl["yout_11"] - stock_s["finals"]["yout_11"]) < 5e-3 and nl["yout_blank"] < 1e-9,
          "with leak switched off the model is the first oracle's, and the blank case is 0")

    strong = ol.derive({**refc, "toe": "CCC"})
    weak = ol.derive({**refc, "toe": "TAT"})
    check(strong["rates"]["k_toehold_unbind"] < 26.0 < weak["rates"]["k_toehold_unbind"],
          "a stronger toehold dissociates more slowly, a weaker one faster")
    check(ol.derive({**refc, "X22": "CATTCCTACATAACA"})["rates"]["k_threshold"] <= 0.00205,
          "the threshold rate is capped at its published (saturated) value")

    rng = random.Random(5)
    cur, ok_ = refc, True
    for _ in range(200):
        cur = ol.space.mutate(cur, rng, sigma=0.2)
        ok_ = ok_ and not ol.design_violations(cur)
    check(ok_, "200 successive mutations all satisfy the design criteria")
    check(all(not ol.design_violations(ol.space.sample(rng)) for _ in range(30)),
          "random samples satisfy the design criteria")
    check(all(cur[w][:2] == "CA" and cur[w][-2:] == "CA" for w in ol.searchable),
          "clamps are never mutated")

    bad = ol.evaluate({**refc, "c_threshold": 10.0})
    good = ol.evaluate({**refc, "c_fuel": 80.0})
    check(not bad.detail["feasible"] and bad.score < -100 and not bad.solved,
          f"under-dosing the threshold breaks the truth table ({bad.detail['table']}) and "
          f"scores below every feasible candidate")
    check(good.detail["feasible"] and good.detail["leak_ratio"] < 1.0 and good.score > 0,
          f"less fuel leaks less and stays feasible (leak x{good.detail['leak_ratio']})")
    lowon = ol.evaluate({**refc, "c_gate_out": 30.0})
    check(lowon.detail["table_ok"] and not lowon.detail["feasible"],
          "a design that still reads 0001 but has lost its ON level is NOT feasible")

    w = ol._wls(refc)
    check("revrxn[gateLU1cblank + signalU2cblank, sp9cblank + sp13cblank, 1*^-9, 1*^-9]" in w
          and 'FINAL\\tyout_blank' in w and not re.search(r"\d[eE]-?\d", w),
          "the Layer-1 script carries the leak reaction, the blank case and no bare exponent")
    prog = ol.dsd_program(refc, {"A": "ON", "B": "OFF"})
    check("@@" not in prog and "gateL(50.0, X23, X48)" in prog
          and "def shorttoeholdunbind = 26.0" in prog and "seesawAND2I1O(X22" not in prog,
          "the Layer-2 program is rewritten with explicit rates and concentrations")

    tl = hill_climb(ol, start=refc, max_evals=40, sigma=0.15, seed=2, shrink_on_fail=0.9,
                    stop_when_solved=False)
    feas = [s_ for s_ in tl.steps if s_.detail.get("feasible")]
    bestf = max(feas, key=lambda s_: s_.score)
    check(bestf.detail["leak_ratio"] < 1.0
          and all(m >= f - 1e-9 for m, f in zip([r["margin"] for r in bestf.detail["cases"]],
                                                ol.margin_floors)),
          f"40 evaluations of hill climbing reduce leak (x{bestf.detail['leak_ratio']}) with "
          f"every case above its margin floor")
    check(tl.solution is None or tl.solution_eval.detail["feasible"],
          "a reported solution is always feasible")
    check("periodicity rejects a two-base repeat",
      not DesignCriteria().domain_ok("CAACACACACACACA"))
    check("periodicity admits the published domain",
      DesignCriteria().domain_ok("CACCACCAAACTTCA"))
    check("periodicity counts period 3",
      _max_periodic("CACCACCAAACTTCA") == 8)



# =============================================================================
# 9. Multistrand wrapper (kinetics): wiring, not simulation
# =============================================================================

print("\n9. kinetic check (suasor.kinetics)")
from suasor import kinetics  # noqa: E402

# The architectural claim: the kinetic check is reachable from nowhere in the search.
# A Multistrand estimate costs seconds to minutes; one call inside the loop would end
# the search. Checked on the import graph, not by trusting the docstring.
def _imports_kinetics(path: Path) -> bool:
    """True if this module imports suasor.kinetics anywhere, at any indentation."""
    for _n in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
        if isinstance(_n, ast.Import):
            if any(a.name.split(".")[-1] == "kinetics" for a in _n.names):
                return True
        elif isinstance(_n, ast.ImportFrom):
            if (_n.module or "").split(".")[-1] == "kinetics" \
                    or any(a.name == "kinetics" for a in _n.names):
                return True
    return False


_kin_users = [str(_f) for _f in
              (Path("suasor/search.py"), Path("suasor/thermo.py"),
               Path("suasor/oracles/seesaw_leak.py"), Path("suasor/oracles/seesaw_and.py"),
               Path("suasor/massaction.py"), Path("suasor/runners.py"),
               Path("suasor/__init__.py"), Path("suasor/oracles/__init__.py"))
              if _imports_kinetics(_f)]
check(not _kin_users,
      f"nothing in the search core, thermo, the oracles, the integrator, the runners or "
      f"the package __init__ imports suasor.kinetics"
      f"{'' if not _kin_users else ': ' + ', '.join(_kin_users)}")

_ktree = ast.parse(Path("suasor/kinetics.py").read_text(encoding="utf-8"))
_ktop = set()
for _n in ast.walk(_ktree):
    if isinstance(_n, ast.Import) and isinstance(getattr(_n, "col_offset", 1), int) \
            and _n.col_offset == 0:
        _ktop.update(a.name.split(".")[0] for a in _n.names)
    elif isinstance(_n, ast.ImportFrom) and _n.col_offset == 0:
        _ktop.add((_n.module or "").split(".")[0] if _n.level == 0 else "<relative>")
check(_ktop <= {"json", "math", "platform", "sys", "time", "dataclasses", "pathlib",
                "__future__"},
      f"suasor/kinetics.py imports multistrand lazily, not at module level "
      f"(top-level imports: {sorted(_ktop)})")
check("<relative>" not in _ktop,
      "suasor/kinetics.py has no module-level import of the rest of suasor either")

# Settings and complex specs are checked before a simulation is started, because a
# mistake found after a long run costs a long run.
for _bad, _why in ((dict(mode="nonsense"), "an unknown simulation mode"),
                   (dict(rate_model="nonsense"), "an unknown rate parameter set"),
                   (dict(dangles="most"), "an unknown dangles setting"),
                   (dict(trials=0), "zero trajectories")):
    try:
        kinetics.RunSettings(**_bad)
        ok_ = False
    except ValueError:
        ok_ = True
    check(ok_, f"RunSettings rejects {_why}")

try:
    kinetics.ComplexSpec(("a", "b"), "((((")
    ok_ = False
except ValueError:
    ok_ = True
check(ok_, "ComplexSpec rejects a structure whose strand count does not match its names")
try:
    kinetics.ComplexSpec(("a",), "..").lengths_ok({"a": "ACGT"})
    ok_ = False
except ValueError:
    ok_ = True
check(ok_, "a structure segment that is shorter than its strand is refused")

# The energy model must be the one suasor.thermo uses, or the comparison of the two is
# not a comparison of the same landscape.
check(kinetics.assert_matches_thermo(kinetics.RunSettings())
      and (kinetics.MATERIAL, f"{kinetics.DANGLES}-nupack3",
           kinetics.SODIUM_M, kinetics.MAGNESIUM_M)
      == (thermo.MATERIAL, thermo.ENSEMBLE, thermo.SODIUM_M, thermo.MAGNESIUM_M),
      f"the default kinetic settings match suasor.thermo ({thermo.MATERIAL}, "
      f"{thermo.ENSEMBLE}, {thermo.SODIUM_M:g} M Na+, {thermo.MAGNESIUM_M * 1000:g} mM Mg2+)")
try:
    kinetics.assert_matches_thermo(kinetics.RunSettings(dangles="all"))
    ok_ = False
except RuntimeError:
    ok_ = True
check(ok_, "a kinetic setting that disagrees with the proxy's energy model is refused")

_w = kinetics.RunSettings(rate_model="DNA23Metropolis", temperature_c=20.0).warnings()
check(any("25" in x and "extrapolat" in x for x in _w)
      and not kinetics.RunSettings(rate_model="DNA23Metropolis",
                                   temperature_c=25.0).warnings(),
      "running a 25 C rate set at the circuit's 20 C is reported as an extrapolation")

_s, _start, _succ = kinetics.toehold_displacement_reaction("TCTCCA", "CATTCCTACATTTCA")
for _spec in list(_start) + [_succ]:
    _spec.lengths_ok(_s)
check(_s["bot"] == "TGGAGATGAAATGTAGGAATG" and len(_s["inv"]) == 21
      and _succ.structure == "(" * 21 + "+" + ")" * 21,
      "the validation reaction is built consistently (invader, substrate, success state)")
check(kinetics.available() == (kinetics.version() is not None),
      f"Multistrand reports itself consistently (version {kinetics.version()})")

# The leak route of the seesaw gate: the geometry must be the one the proxy scores, and
# the route must really be zero-toehold, or the kinetic number answers another question.
_lk = crn and ol.model["leak_routes"][0]
_d = ol.design_ref
_s2, _st2, _su2, _fa2 = kinetics.leak_route_reaction(
    toehold=_d.toe, node=_d.wire(_lk["node"]), bound_right=_d.wire(_lk["bound_right"]),
    invader_right=_d.wire(_lk["invader_right"]))
_paired = len(_d.wire(_lk["node"])) + len(_d.toe)
check(_s2["bot"] == thermo.revcomp(_d.toe + _d.wire(_lk["node"]) + _d.toe)
      and _s2["incumbent"] == _d.signal(_lk["node"], _lk["bound_right"])
      and _s2["invader"] == _d.signal(_lk["node"], _lk["invader_right"]),
      "the kinetic leak route uses the same three strands as the thermodynamic proxy")
check(_st2[0].structure == "(" * _paired + "." * 15 + "+" + ")" * _paired + "." * len(_d.toe)
      and _su2.strands == ("invader", "bot") and _fa2.strands == ("invader",),
      f"the gate's {_paired} base pairs are closed, its {len(_d.toe)}-nt toehold is open, "
      f"and success means the invader has replaced the incumbent")
_motif = kinetics.toehold_entry_motif(_d.toe, _d.wire(_lk["node"]))
check(_motif not in _s2["invader"] and _motif in _d.signal("X22", _lk["node"]),
      f"the fuel cannot enter through the open toehold but the designed input can, "
      f"which is what makes this route a zero-toehold leak (motif {_motif})")
try:
    kinetics.leak_route_reaction(_d.toe, _d.wire(_lk["node"]),
                                 _d.wire(_lk["bound_right"]), _motif)
    ok_ = False
except ValueError:
    ok_ = True
check(ok_, "an invader that COULD use the open toehold is refused, not silently "
           "reported as a leak rate")

_b0 = kinetics.suggest_trials(0, 20_000)
_b1 = kinetics.suggest_trials(25, 10_000)
check(_b0["trials_needed_at_least"] > 20_000 and "no success" in _b0["note"]
      and _b1["trials_needed"] == 10_000 and abs(_b1["relative_error_now"] - 0.2) < 1e-9,
      "the trial-budget arithmetic reports a bound with no successes and a requirement "
      "with them")

if not kinetics.available():
    print("  [SKIP] Multistrand is not importable - the two simulation checks below "
          "are not run.")
else:
    # One short deterministic run: it pins the documented reproducibility claim and
    # proves the whole path works. No Boltzmann sampling, so it must be bit-identical.
    _s3, _st3, _su3 = kinetics.toehold_displacement_reaction("TCTCCA", "CATTCCTACATTTCA")
    _set3 = kinetics.RunSettings(trials=30, temperature_c=25.0, seed=4242,
                                 boltzmann=False)
    _r3 = [kinetics.rate_estimate(_s3, _st3, _su3, settings=_set3, verbose=False)
           for _ in range(2)]
    check(_r3[0]["counts"] == _r3[1]["counts"]
          and _r3[0]["rate"]["value"] == _r3[1]["rate"]["value"],
          f"without Boltzmann sampling a seeded run is bit-identical "
          f"({_r3[0]['counts']['forward']}/{_r3[0]['counts']['total']} productive, "
          f"k1 {_r3[0]['rate']['value']:.3g} /M/s)")
    check("statistical only" in
          kinetics.RunSettings(boltzmann=True).describe()["reproducibility"]
          and "bit-identical" in _r3[0]["settings"]["reproducibility"],
          "every record says which kind of reproducibility it has")

# =============================================================================

print("\n" + "=" * 60)
if FAILURES:
    print(f"{len(FAILURES)} FAILURE(S):")
    for f in FAILURES:
        print("  -", f)
    raise SystemExit(1)
print("all checks passed")
