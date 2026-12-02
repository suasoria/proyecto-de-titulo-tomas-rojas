"""SUA-27 demonstration: metaheuristic parameter search on the seesaw AND gate.

Shows the problem-agnostic search core in suasor.search driving the first oracle plugin
(suasor.oracles.seesaw_and) to a parameter set that passes the AND truth table on all four
cases in Layer 1 - starting from parameters that demonstrably do NOT pass.

Phases, each independently logged:

  reference   the published ("stock") parameters, evaluated once. Reported for comparison
              only; never used as a search start, or the demo would prove nothing.
  control     N uniform random candidates, no search. Part of this parameter box does
              satisfy the truth table, so "the search reached SOLVED" is only evidence
              when set against the hit rate and margin that guessing achieves.
  recover     random-restart hill climbing from a DELIBERATELY BROKEN start: five of the
              eight knobs moved far from the published values, giving the truth table
              1,1,1,1 (see PERTURBATION below for what each one does).
  discover    simulated annealing from a RANDOM point in the parameter space.

Both searches run their full evaluation budget rather than stopping at the first
satisfying candidate: the trajectory records where the truth table was first met
(first_solved_at) and then keeps maximising the worst-case noise margin, which is where a
continuous objective earns its keep over a pass/fail one.

Usage
-----
  python pipeline/optimize_seesaw_and.py                     # both searches + control
  python pipeline/optimize_seesaw_and.py --demo recover      # just the perturbed start
  python pipeline/optimize_seesaw_and.py --seed 3 --max-evals 150 --baseline 0

Artifacts land in outputs/opt_seesaw_and_<timestamp>/ : one subdirectory per evaluation
holding the exact .wls that was run and its stdout, plus trajectory_<phase>.json and
summary.json.
"""
from __future__ import annotations

import argparse
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from suasor.oracles import SeesawAndOracle          # noqa: E402
from suasor.runners import _ts                       # noqa: E402
from suasor.search import Eval, anneal, hill_climb, print_trajectory  # noqa: E402

# A deliberately broken parameter set: five of the eight knobs moved a long way, in
# directions that fight each other, so no single coordinate step can repair it.
#   c_threshold  60 -> 15     threshold node under-dosed (1.2x -> 0.3x): a single input is
#                             no longer absorbed, so 01 and 10 leak through as 1
#   k_threshold  /20          and what threshold there is absorbs far too slowly
#   c_gate_out   50 -> 190    output node over-dosed, amplifying the leak
#   k_bind       x12          every toehold binds too fast, eroding the gate's selectivity
#   reporter     75 -> 25     reporter under-dosed, capping the ON level near the hi band
# Together these give the truth table 1,1,1,1: every case, 00 included, saturates the
# under-dosed reporter at 25 nM (score -11.2).
# CORRECTED 2026-11-13. This comment, the module docstring and Section 5.4 of the
# Informe de Avance said 0,1,1,1. The recorded Layer-1 output of this exact start
# (outputs/opt_seesaw_and_20260910_223758/trajectory_recover.json, evaluation 0) is
# 1,1,1,1, and the in-process integrator reproduces it (test_suasor.py, group 7).
PERTURBATION = {
    "c_threshold": 15.0,
    "k_threshold": 1.0e-4,
    "c_gate_out": 190.0,
    "k_toehold_bind": 6.0e-4,
    "reporter_conc": 25.0,
}


def _progress(oracle, tag):
    def _p(step):
        d = step.detail
        ys = " ".join(f"{r['y']:>7.2f}" if r["y"] is not None else "      X"
                      for r in d.get("cases", []))
        print(f"  {tag} [{step.i:3d}]{'*' if step.accepted else ' '} "
              f"score={step.score:8.3f} best={step.best_score:8.3f} "
              f"table={d.get('table', '????')} y=[{ys}]"
              f"{'   <-- SOLVED' if step.solved else ''}")
    return _p


def report(oracle, traj, phase: str) -> dict:
    print_trajectory(traj, oracle.space)
    print()
    s0 = traj.steps[0]
    oracle.print_case_table(Eval(score=s0.score, solved=s0.solved, detail=s0.detail),
                            f"START of '{phase}' (evaluation 0)")
    print()
    answer, best_ev = traj.answer
    oracle.print_case_table(best_ev, f"CONVERGED point of '{phase}' "
                                     f"({'solution found within' if traj.solved else 'best of'} "
                                     f"{len(traj.steps)} evaluations)")
    print("\n      parameters:")
    for p in oracle.space.params:
        s, b = oracle.stock[p.name], answer[p.name]
        ratio = b / s if s else float("inf")
        print(f"        {p.name:18} {b:>12.6g} {p.unit:6}  "
              f"(published {s:>10.6g}, x{ratio:.3g})")
    path = traj.save(oracle.work_dir / f"trajectory_{phase}.json")
    print(f"\n      trajectory -> {path}")
    return {"phase": phase, "algorithm": traj.algorithm, "seed": traj.seed,
            "evaluations": len(traj.steps), "seconds": round(traj.seconds, 1),
            "solved": traj.solved,
            "start_score": traj.steps[0].score if traj.steps else None,
            "start_table": traj.steps[0].detail.get("table") if traj.steps else None,
            "first_solved_at": traj.first_solved_at,
            "best_score": best_ev.score, "best_table": best_ev.detail.get("table"),
            "best_min_margin": best_ev.detail.get("min_margin"),
            "best": answer, "trajectory_file": str(path)}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--demo", choices=["recover", "discover", "both"], default="both")
    ap.add_argument("--circuit", default="seesaw_and",
                    help="directory name under circuits/ (default seesaw_and)")
    ap.add_argument("--max-evals", type=int, default=250)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--sigma", type=float, default=0.15)
    ap.add_argument("--baseline", type=int, default=40,
                    help="control: evaluate N uniform random candidates (0 to skip)")
    ap.add_argument("--patience", type=int, default=20,
                    help="hill climbing: random-restart after this many stale evaluations")
    args = ap.parse_args(argv)

    oracle = SeesawAndOracle(circuit=args.circuit)
    print("=" * 78)
    print("SUA-27  metaheuristic parameter search  -  seesaw AND gate, Layer 1 (CRNSimulator)")
    print("=" * 78)
    print(oracle.describe_problem())
    print(f"\nartifacts: {oracle.work_dir}")

    summary = {"timestamp": _ts(), "work_dir": str(oracle.work_dir),
               "oracle": oracle.name, "args": vars(args), "phases": []}

    # ---- reference: the published parameters (NOT a search start) -----------
    print("\n" + "-" * 78)
    print("REFERENCE  published parameters, evaluated once for comparison only")
    print("-" * 78)
    stock_ev = oracle.evaluate(oracle.stock_candidate(), label="reference_stock")
    oracle.print_case_table(stock_ev, "published (stock) parameter set")
    summary["reference_stock"] = {"score": stock_ev.score, "solved": stock_ev.solved,
                                  "table": stock_ev.detail.get("table"),
                                  "min_margin": stock_ev.detail.get("min_margin"),
                                  "candidate": oracle.stock_candidate()}

    # ---- control: uniform random sampling -----------------------------------
    # The honest baseline for "the search works". Some of this 8-knob box does satisfy the
    # truth table, so a search that merely reaches SOLVED has not necessarily beaten
    # guessing - what it has to beat is the baseline's hit rate and, more importantly, the
    # margin of the parameter sets it finds.
    if args.baseline:
        print("\n" + "-" * 78)
        print(f"CONTROL  {args.baseline} uniform random candidates, no search")
        print("-" * 78)
        rng = random.Random(args.seed + 9000)
        hits, best_margin, best_ev_b = 0, None, None
        for j in range(args.baseline):
            ev = oracle.evaluate(oracle.space.sample(rng), label=f"baseline{j:03d}")
            if ev.solved:
                hits += 1
                m = ev.detail.get("min_margin")
                if best_margin is None or m > best_margin:
                    best_margin, best_ev_b = m, ev
            print(f"  base [{j:3d}]  score={ev.score:8.3f} table={ev.detail.get('table','?')}"
                  f"{'   PASSES' if ev.solved else ''}")
        rate = hits / args.baseline
        print(f"\n  random sampling: {hits}/{args.baseline} candidates pass "
              f"({rate:.0%}); best worst-case margin "
              f"{'n/a' if best_margin is None else format(best_margin, '.4f')}")
        summary["baseline"] = {"n": args.baseline, "hits": hits, "hit_rate": rate,
                              "best_min_margin": best_margin}

    # ---- phase 1: recover from a deliberately broken parameter set ----------
    if args.demo in ("recover", "both"):
        start = {**oracle.stock_candidate(), **PERTURBATION}
        print("\n" + "-" * 78)
        print("PHASE 'recover'  hill climbing from DELIBERATELY BROKEN parameters")
        print(f"  perturbation: " + ", ".join(
            f"{k} {oracle.stock[k]:g} -> {v:g}" for k, v in PERTURBATION.items()))
        print("-" * 78)
        traj = hill_climb(oracle, start=start, max_evals=args.max_evals,
                          sigma=args.sigma, seed=args.seed, shrink_on_fail=0.9,
                          patience=args.patience, stop_when_solved=False,
                          on_step=_progress(oracle, "rec"))
        summary["phases"].append(report(oracle, traj, "recover"))

    # ---- phase 2: discover from a random point ------------------------------
    if args.demo in ("discover", "both"):
        print("\n" + "-" * 78)
        print(f"PHASE 'discover'  simulated annealing from a RANDOM point (seed {args.seed})")
        print("-" * 78)
        traj = anneal(oracle, start=None, max_evals=args.max_evals, sigma=0.2,
                      t_hot=1.0, t_cold=0.01, seed=args.seed, stop_when_solved=False,
                      on_step=_progress(oracle, "dis"))
        summary["phases"].append(report(oracle, traj, "discover"))

    # ---- verdict ------------------------------------------------------------
    print("\n" + "=" * 78)
    print("SUMMARY")
    print("=" * 78)
    if "baseline" in summary:
        b = summary["baseline"]
        print(f"  control: uniform random sampling passes {b['hits']}/{b['n']} "
              f"({b['hit_rate']:.0%}), best worst-case margin "
              f"{'n/a' if b['best_min_margin'] is None else format(b['best_min_margin'], '.3f')}")
        print()
    print(f"  {'phase':10} {'algorithm':12} {'evals':>6} {'1st ok':>7} {'start':>16} "
          f"{'converged':>16} {'margin':>7}")
    for ph in summary["phases"]:
        print(f"  {ph['phase']:10} {ph['algorithm']:12} {ph['evaluations']:>6} "
              f"{str(ph.get('first_solved_at')):>7} "
              f"{str(ph['start_table']) + '/' + format(ph['start_score'], '.2f'):>16} "
              f"{str(ph['best_table']) + '/' + format(ph['best_score'], '.2f'):>16} "
              f"{format(ph['best_min_margin'], '.3f') if ph['best_min_margin'] is not None else 'n/a':>7}"
              f"   {'PASSES all 4 cases' if ph['solved'] else 'did not solve'}")
    searches = [p for p in summary["phases"] if p["phase"] in ("recover", "discover")]
    n_solved = sum(p["solved"] for p in searches)
    summary["verdict"] = "PASS" if searches and n_solved == len(searches) else "FAIL"
    print(f"\n  {n_solved}/{len(searches)} searches converged to a passing parameter set "
          f"-> {summary['verdict']}")
    sp = oracle.work_dir / "summary.json"
    sp.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"  summary -> {sp}")
    return 0 if summary["verdict"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
