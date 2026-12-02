"""Leak reduction on the seesaw AND gate: the search core driving the leak oracle.

Takes a working gate (the published design, or a parameter set found by
optimize_seesaw_and.py) and searches its design decisions for a variant that releases
less output with no input present, while every truth-table case keeps at least 90 % of
the noise margin the gate started with. See suasor/oracles/seesaw_leak.py for what a
candidate is, how leak is computed from sequence, and what the numbers can support.

Phases, each logged independently:

  reference   the gate being improved, evaluated once: its leak and margins define the
              target and the constraint for everything after it.
  control     N uniform random candidates, no search. What guessing achieves at the
              same cost, in feasibility rate and in leak.
  improve     hill climbing that STARTS FROM the reference gate. Legitimate here, unlike
              in the first oracle: the reference does not satisfy this oracle.
  discover    simulated annealing from a random point of the space, which has to find
              the feasible region before it can reduce anything.
  attribute   (--attribute) three short searches that tune one group of decisions
              each, to show where a reduction comes from.
  confirm     the best feasible candidate re-run through Layer 1 and Layer 2, when
              those tools are installed.

Usage
-----
  python pipeline/optimize_seesaw_leak.py
  python pipeline/optimize_seesaw_leak.py --max-evals 150 --seed 3 --baseline 0
  python pipeline/optimize_seesaw_leak.py --tune sequences,toehold
  python pipeline/optimize_seesaw_leak.py --reference outputs/opt_.../trajectory_recover.json
  python pipeline/optimize_seesaw_leak.py --backend wolfram --max-evals 60

Artifacts land in outputs/leak_seesaw_and_<timestamp>/ : trajectory_<phase>.json,
summary.json, reference/ and confirm/ directories. Per-evaluation directories are
written only with --keep-evals.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from suasor import config, thermo                                  # noqa: E402
from suasor.oracles import SeesawLeakOracle                        # noqa: E402
from suasor.runners import _ts                                     # noqa: E402
from suasor.search import (anneal, hill_climb, print_trajectory,   # noqa: E402
                           random_search)


def _progress(tag: str):
    def _p(step):
        d = step.detail
        print(f"  {tag} [{step.i:3d}]{'*' if step.accepted else ' '} "
              f"score={step.score:9.4f} best={step.best_score:9.4f} "
              f"table={d.get('table', '????')} leak={d.get('leak_ratio', float('nan')):7.4f}x "
              f"margin={d.get('min_margin')}"
              f"{'  feasible' if d.get('feasible') else ''}"
              f"{'  <-- SOLVED' if step.solved else ''}", flush=True)
    return _p


def _best_feasible(traj):
    """(candidate, detail, score) of the best feasible evaluation of a trajectory, or
    None. `solved` needs the target ratio as well, so a run can end feasible-and-better
    without being solved; that candidate is still the one worth reporting."""
    best = None
    for s in traj.steps:
        if s.detail.get("feasible") and (best is None or s.score > best.score):
            best = s
    return None if best is None else (best.candidate, best.detail, best.score)


def _spearman(a: list[float], b: list[float]) -> float | None:
    n = len(a)
    if n < 3:
        return None

    def rank(v):
        idx = sorted(range(n), key=lambda i: v[i])
        r = [0.0] * n
        i = 0
        while i < n:                      # average ranks over ties
            j = i
            while j + 1 < n and v[idx[j + 1]] == v[idx[i]]:
                j += 1
            for k in range(i, j + 1):
                r[idx[k]] = (i + j) / 2.0
            i = j + 1
        return r

    ra, rb = rank(a), rank(b)
    ma, mb = sum(ra) / n, sum(rb) / n
    cov = sum((x - ma) * (y - mb) for x, y in zip(ra, rb))
    va = sum((x - ma) ** 2 for x in ra)
    vb = sum((y - mb) ** 2 for y in rb)
    return None if va == 0 or vb == 0 else cov / (va * vb) ** 0.5


def report(oracle, traj, phase: str) -> dict:
    print_trajectory(traj, oracle.space)
    bf = _best_feasible(traj)
    row = {"phase": phase, "algorithm": traj.algorithm, "seed": traj.seed,
           "evaluations": len(traj.steps), "seconds": round(traj.seconds, 1),
           "solved": traj.solved, "first_solved_at": traj.first_solved_at,
           "n_feasible": sum(1 for s in traj.steps if s.detail.get("feasible")),
           "start_leak_ratio": traj.steps[0].detail.get("leak_ratio"),
           "start_feasible": traj.steps[0].detail.get("feasible")}
    if bf is None:
        print(f"\n    '{phase}': no feasible candidate in {len(traj.steps)} evaluations")
        row.update({"best": None})
    else:
        cand, d, score = bf
        print(f"\n    best feasible candidate of '{phase}':")
        print(f"      leak {d['leak_nM']:.5g} nM = {d['leak_ratio']:.4f} x reference "
              f"({d['leak_decades_gained']:+.3f} decades), worst margin {d['min_margin']}")
        ref = oracle.reference_candidate()
        for p in oracle.space.params:
            changed = cand[p.name] != ref[p.name]
            print(f"        {p.describe(cand[p.name]):42}"
                  + (f"  (reference {ref[p.name]})" if changed else "  (unchanged)"))
        print(f"      derived: toe={d['toe']} k_unbind={d['rates']['k_toehold_unbind']:g} "
              f"k_bind={d['rates']['k_toehold_bind']:g} k_thr={d['rates']['k_threshold']:g} "
              f"k_leak={d['k_leak']}")
        row.update({"best": cand, "best_score": score, "best_detail": d})
    path = traj.save(oracle.work_dir / f"trajectory_{phase}.json")
    print(f"      trajectory -> {path}")
    row["trajectory_file"] = str(path)
    return row


def load_reference(path: str) -> dict:
    """A first-oracle candidate from a JSON file: either the candidate itself or a
    trajectory_*.json / summary whose 'solution' (or 'best') holds it."""
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    for key in ("solution", "best", "candidate"):
        if isinstance(data.get(key), dict):
            return data[key]
    return data


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--circuit", default="seesaw_and",
                    help="directory name under circuits/ (default seesaw_and)")
    ap.add_argument("--max-evals", type=int, default=300)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--sigma", type=float, default=0.15)
    ap.add_argument("--tune", default="sequences,toehold,concentrations",
                    help="comma-separated subset of sequences,toehold,concentrations")
    ap.add_argument("--demo", choices=["improve", "discover", "both"], default="both")
    ap.add_argument("--baseline", type=int, default=60,
                    help="control: evaluate N uniform random candidates (0 to skip)")
    ap.add_argument("--reference", default=None,
                    help="JSON with a first-oracle candidate (a found gate) to improve; "
                         "default is the published design")
    ap.add_argument("--margin-keep", type=float, default=0.9,
                    help="each case must keep this fraction of its reference margin")
    ap.add_argument("--target-ratio", type=float, default=0.5,
                    help="'solved' means leak <= this fraction of the reference leak")
    ap.add_argument("--kinetic-model", choices=["barrier", "plateau"], default="barrier")
    ap.add_argument("--backend", choices=["python", "wolfram"], default="python")
    ap.add_argument("--attribute", action="store_true",
                    help="also run one short search per group of decisions")
    ap.add_argument("--keep-evals", action="store_true",
                    help="write a directory per evaluation")
    ap.add_argument("--no-confirm", action="store_true")
    ap.add_argument("--compiled-fixture", action="store_true",
                    help="build the network from pipeline/fixtures/seesaw_and_compiled.json "
                         "instead of calling ClassicDSD (only valid while "
                         "circuits/seesaw_and/dsd.dna is unchanged)")
    args = ap.parse_args(argv)

    tune = tuple(t.strip() for t in args.tune.split(",") if t.strip())
    reference = load_reference(args.reference) if args.reference else None
    work_dir = config.OUTPUTS_DIR / f"leak_{args.circuit}_{_ts()}"

    compiled = None
    if args.compiled_fixture:
        fx = Path(__file__).resolve().parent / "fixtures" / "seesaw_and_compiled.json"
        compiled = json.loads(fx.read_text(encoding="utf-8"))["cases"]
        print("NOTE: network taken from the recorded ClassicDSD output in fixtures/, "
              "not compiled now.")

    def make(tune_groups, wd):
        return SeesawLeakOracle(circuit=args.circuit, work_dir=wd, tune=tune_groups, reference=reference,
                                compiled_text=compiled,
                                margin_keep=args.margin_keep,
                                target_ratio=args.target_ratio,
                                kinetic_model=args.kinetic_model, backend=args.backend,
                                keep_all_evals=args.keep_evals)

    oracle = make(tune, work_dir)
    print("=" * 78)
    print("Leak reduction  -  seesaw AND gate  -  sequence-level oracle on NUPACK")
    print("=" * 78)
    print(oracle.describe_problem())
    print(f"\nartifacts: {oracle.work_dir}")
    summary = {"timestamp": _ts(), "work_dir": str(oracle.work_dir), "oracle": oracle.name,
               "args": vars(args), "thermo": oracle.seq_thermo.th.describe(),
               "criteria_relaxations": list(oracle.criteria.notes), "phases": []}

    print("\n" + "-" * 78)
    print("REFERENCE  the gate being improved")
    print("-" * 78)
    oracle.print_case_table(oracle.reference_eval, "reference design, leak in the model")
    rd = oracle.reference_eval.detail
    summary["reference"] = {"candidate": oracle.reference_candidate(),
                            "leak_nM": rd["leak_nM"], "min_margin": rd["min_margin"],
                            "margin_floors": oracle.margin_floors, "cases": rd["cases"],
                            "rates": rd["rates"], "k_leak": rd["k_leak"]}

    if args.baseline:
        print("\n" + "-" * 78)
        print(f"CONTROL  {args.baseline} uniform random candidates, no search")
        print("-" * 78)
        traj = random_search(oracle, max_evals=args.baseline, seed=args.seed + 9000,
                             on_step=_progress("ctl"))
        row = report(oracle, traj, "control")
        row["feasible_rate"] = row["n_feasible"] / max(1, row["evaluations"])
        summary["phases"].append(row)

    if args.demo in ("improve", "both"):
        print("\n" + "-" * 78)
        print("PHASE 'improve'  hill climbing from the reference gate")
        print("-" * 78)
        traj = hill_climb(oracle, start=oracle.reference_candidate(),
                          max_evals=args.max_evals, sigma=args.sigma, seed=args.seed,
                          shrink_on_fail=0.9, stop_when_solved=False,
                          on_step=_progress("imp"))
        summary["phases"].append(report(oracle, traj, "improve"))

    if args.demo in ("discover", "both"):
        print("\n" + "-" * 78)
        print(f"PHASE 'discover'  simulated annealing from a random point (seed {args.seed})")
        print("-" * 78)
        # Score units: decades of leak inside the feasible region, and a wall of -100
        # outside it. t_hot=0.05 lets the walk give up about a tenth of a decade early
        # on and never accept a step out of the feasible region once it is inside.
        traj = anneal(oracle, start=None, max_evals=args.max_evals, sigma=0.2,
                      t_hot=0.05, t_cold=0.001, seed=args.seed, stop_when_solved=False,
                      on_step=_progress("dis"))
        summary["phases"].append(report(oracle, traj, "discover"))

    if args.attribute:
        for group in ("sequences", "toehold", "concentrations"):
            print("\n" + "-" * 78)
            print(f"ATTRIBUTION  tuning only: {group}")
            print("-" * 78)
            sub = make((group,), work_dir / f"attr_{group}")
            n = min(args.max_evals, 27 if group == "toehold" else args.max_evals)
            traj = hill_climb(sub, start=sub.reference_candidate(), max_evals=n,
                              sigma=args.sigma, seed=args.seed, shrink_on_fail=0.9,
                              stop_when_solved=False, on_step=_progress(group[:3]))
            summary["phases"].append(report(sub, traj, f"only_{group}"))

    # ---- the answer, and what stands behind it -------------------------------
    searches = [p for p in summary["phases"]
                if p["phase"] in ("improve", "discover") and p.get("best")]
    best = max(searches, key=lambda p: p["best_score"]) if searches else None
    if best:
        summary["answer"] = {"phase": best["phase"], "candidate": best["best"],
                             "leak_ratio": best["best_detail"]["leak_ratio"],
                             "min_margin": best["best_detail"]["min_margin"]}
        # Sensitivity of the leak ranking to the kinetic reading of the landscape: the
        # same feasible designs ranked by both variants. Agreement between two
        # surrogates built on one energy model is not validation; disagreement would
        # be a warning.
        seen, designs = set(), []
        for ph in summary["phases"]:
            tf = ph.get("trajectory_file")
            if not tf or ph["phase"] not in ("improve", "discover", "control"):
                continue
            for st in json.loads(Path(tf).read_text(encoding="utf-8"))["steps"]:
                d = oracle._design(st["candidate"])
                if d not in seen:
                    seen.add(d)
                    designs.append(d)
        if "sequences" in oracle.tune or "toehold" in oracle.tune:
            from suasor.oracles.seesaw_leak import SeesawThermo
            other = SeesawThermo(oracle.model, kinetic_model=(
                "plateau" if args.kinetic_model == "barrier" else "barrier"))
            route = oracle.routes[0]
            designs = designs[:400]
            a = [oracle.seq_thermo.leak_conductance(d, route) for d in designs]
            b = [other.leak_conductance(d, route) for d in designs]
            rho = _spearman(a, b)
            summary["proxy_sensitivity"] = {"designs": len(designs), "spearman": rho,
                                            "models": [args.kinetic_model,
                                                       other.kinetic_model]}

        if not args.no_confirm:
            print("\n" + "-" * 78)
            print("CONFIRM  best feasible candidate in the other layers")
            print("-" * 78)
            rep = oracle.confirm(best["best"], label="confirm")
            summary["confirm"] = rep
            l1, l2 = rep["layer1"], rep["layer2"]
            if "finals" in l1:
                print(f"  Layer 1 (Wolfram): finals {l1['finals']}")
                print(f"     max relative difference vs in-process integrator: "
                      f"{l1.get('max_rel_diff_vs_python')}")
            else:
                print(f"  Layer 1 (Wolfram): not run - {l1.get('why')}")
            if "cases" in l2:
                print(f"  Layer 2 (ClassicDSD), designed network, truth table "
                      f"{'OK' if l2['truth_table_ok'] else 'FAILED'}:")
                for r in l2["cases"]:
                    print(f"     {r['case']} expect {r['expect']}  y={r['y']}  "
                          f"logical={r['logical']}  {'ok' if r['ok'] else 'MISMATCH'}")
                print(f"     max relative difference vs in-process integrator with leak "
                      f"switched off: {l2.get('max_rel_diff_vs_python_without_leak')}")
            else:
                print(f"  Layer 2 (ClassicDSD): not run - {l2.get('why')}")

    print("\n" + "=" * 78)
    print("SUMMARY")
    print("=" * 78)
    print(f"  reference: leak {rd['leak_nM']:.5g} nM in the blank case, worst margin "
          f"{rd['min_margin']}")
    print(f"  {'phase':16} {'algorithm':14} {'evals':>6} {'feasible':>9} "
          f"{'best leak':>11} {'margin':>7}")
    for ph in summary["phases"]:
        bd = ph.get("best_detail")
        print(f"  {ph['phase']:16} {ph['algorithm']:14} {ph['evaluations']:>6} "
              f"{ph['n_feasible']:>9} "
              f"{(format(bd['leak_ratio'], '.4f') + 'x') if bd else 'n/a':>11} "
              f"{bd['min_margin'] if bd else 'n/a':>7}"
              f"{'   SOLVED' if ph['solved'] else ''}")
    if "proxy_sensitivity" in summary and summary["proxy_sensitivity"]["spearman"] is not None:
        ps = summary["proxy_sensitivity"]
        print(f"\n  leak ranking, {ps['models'][0]} vs {ps['models'][1]} reading of the "
              f"landscape, {ps['designs']} designs: Spearman {ps['spearman']:.3f}")
    ok = bool(best) and best["best_detail"]["leak_ratio"] < 1.0
    l2 = summary.get("confirm", {}).get("layer2", {})
    if "truth_table_ok" in l2:
        ok = ok and l2["truth_table_ok"]
    summary["verdict"] = "PASS" if ok else "FAIL"
    print(f"\n  verdict: {summary['verdict']}  (a feasible candidate with less leak than "
          f"the reference{', logic confirmed in Layer 2' if 'truth_table_ok' in l2 else ''})")
    print("  Reminder: leak numbers come from an equilibrium-energy surrogate that has "
          "not been checked\n  against base-pair-level kinetics. They rank designs under "
          "the model; they are predictions.")
    sp = oracle.work_dir / "summary.json"
    sp.write_text(json.dumps(summary, indent=2, default=str), encoding="utf-8")
    print(f"  summary -> {sp}")
    return 0 if summary["verdict"] == "PASS" else 1


if __name__ == "__main__":
    if not thermo.available():
        thermo.require()
    raise SystemExit(main())
