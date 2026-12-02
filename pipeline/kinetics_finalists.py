"""The kinetic check on the finalists: Multistrand against the NUPACK proxy.

This is step 5 of DEFINITIVE_RUN.md. It takes the designs a search produced, builds the
fuel-gate leak route of each as a base-pair-level reaction, and estimates its rate with
Multistrand. The question it answers is a RANKING question:

    does the proxy's ordering of the finalists survive a kinetic simulation?

Absolute agreement is not expected and is not claimed. The proxy's k_leak is anchored on
the published 1 /M/s constant; Multistrand knows nothing about that anchor.

The run is deliberately in two stages, because a zero-toehold leak is a rare event and a
rate from a handful of successful trajectories is not a measurement:

    --probe            a few thousand trajectories per design. Reports how many
                       successes it saw and what a usable estimate would cost. Run this
                       FIRST and read the budget before committing.
    --trials N         the real estimate, N trajectories per design.
    --dry-run          build and print the reactions, run nothing. No Multistrand.

Usage
-----
  # what will be simulated, without simulating (no Multistrand needed)
  python pipeline/kinetics_finalists.py --dry-run

  # stage 1: measure the success rate, get the budget
  python pipeline/kinetics_finalists.py --probe --probe-trials 20000 \
      --runs outputs/leak_seesaw_and_*/

  # stage 2: the estimate, once the budget is known to be affordable
  python pipeline/kinetics_finalists.py --trials 10000 \
      --runs outputs/leak_seesaw_and_*/

Finalist selection (--runs): from each search directory, the best feasible candidate of
its trajectory files. Plus the published reference, and --controls middling feasible
designs, which are the control arm of the comparison: if the kinetic check cannot tell a
good design from a middling one, the proxy is not tracking anything, and that is a
result worth having.

Every estimate is written as its own JSON record, like every other evaluation record in
this project, plus one summary.json for the comparison.
"""
from __future__ import annotations

import argparse
import glob
import json
import math
import statistics
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from suasor import kinetics                                           # noqa: E402
from suasor.oracles.seesaw_leak import SeesawLeakOracle               # noqa: E402


def _ts() -> str:
    return time.strftime("%Y%m%d_%H%M%S")


# =============================================================================
# Finalist selection
# =============================================================================

def collect_candidates(run_dirs: list) -> list:
    """Every feasible candidate of every trajectory file in these run directories."""
    out = []
    for d in run_dirs:
        for tf in sorted(Path(d).glob("trajectory_*.json")):
            try:
                data = json.loads(tf.read_text(encoding="utf-8"))
            except Exception as e:
                print(f"  ! skipping {tf}: {type(e).__name__}: {e}")
                continue
            phase = tf.stem.replace("trajectory_", "")
            for st in data.get("steps", []):
                det = st.get("detail") or {}
                if det.get("feasible") and det.get("leak_ratio") is not None:
                    out.append({"candidate": st["candidate"],
                                "leak_ratio": det["leak_ratio"],
                                "min_margin": det.get("min_margin"),
                                "k_leak": det.get("k_leak"),
                                "source": f"{Path(d).name}/{phase}#{st.get('i')}",
                                "seed": data.get("seed")})
    return out


def choose_finalists(cands: list, route_key, n_best: int = 5,
                     n_controls: int = 3) -> list:
    """The best design per seed, plus middling feasible designs as controls.

    Designs are deduplicated by their LEAK ROUTE, not by the whole candidate: the route
    involves only the toehold and three of the wires, so two candidates that differ
    elsewhere (in another wire, or in a concentration) give Multistrand exactly the same
    reaction and there is no point simulating both. The proxy's leak ratio is likewise a
    function of the route alone.
    """
    best_by_seed: dict = {}
    for c in cands:
        s = c.get("seed")
        if s not in best_by_seed or c["leak_ratio"] < best_by_seed[s]["leak_ratio"]:
            best_by_seed[s] = c
    chosen, seen = [], set()
    for c in sorted(best_by_seed.values(), key=lambda x: x["leak_ratio"]):
        if len(chosen) >= n_best:
            break
        k = route_key(c["candidate"])
        if k not in seen:
            seen.add(k)
            chosen.append({**c, "role": "best"})

    rest = [c for c in cands if route_key(c["candidate"]) not in seen]
    if rest and n_controls:
        med = statistics.median(c["leak_ratio"] for c in rest)
        rest.sort(key=lambda x: abs(x["leak_ratio"] - med))
        n_added = 0
        for c in rest:
            if n_added >= n_controls:
                break
            k = route_key(c["candidate"])
            if k not in seen:
                seen.add(k)
                chosen.append({**c, "role": "control"})
                n_added += 1
    return chosen


# =============================================================================
# One design -> one leak reaction
# =============================================================================

def reaction_for(oracle: SeesawLeakOracle, candidate: dict, route: dict) -> tuple:
    """The leak route of this candidate, as Multistrand complexes."""
    d = oracle._design(candidate)
    return kinetics.leak_route_reaction(
        toehold=d.toe, node=d.wire(route["node"]),
        bound_right=d.wire(route["bound_right"]),
        invader_right=d.wire(route["invader_right"]))


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--runs", nargs="*", default=None,
                   help="search output directories (default: outputs/leak_seesaw_and_*)")
    p.add_argument("--dry-run", action="store_true",
                   help="build and print the reactions, run no simulation")
    p.add_argument("--probe", action="store_true",
                   help="short runs to measure the success rate and report the budget")
    p.add_argument("--probe-trials", type=int, default=20000)
    p.add_argument("--trials", type=int, default=10000)
    p.add_argument("--n-best", type=int, default=5)
    p.add_argument("--controls", type=int, default=3)
    p.add_argument("--mode", default="first_step_leak", choices=kinetics.MODES)
    p.add_argument("--rate-model", default="DNA23Arrhenius", choices=kinetics.RATE_MODELS)
    p.add_argument("--temperature", type=float, default=kinetics.TEMPERATURE_C)
    p.add_argument("--seed", type=int, default=12345)
    p.add_argument("--sim-time", type=float, default=1.0)
    p.add_argument("--out", default=None)
    p.add_argument("--compiled-fixture", action="store_true",
                   help="build the network from the stored fixture instead of calling "
                        "ClassicDSD")
    a = p.parse_args(argv)

    run_dirs = a.runs if a.runs else sorted(glob.glob(str(ROOT.parent / "outputs"
                                                          / "leak_seesaw_and_*")))
    print("=" * 78)
    print("Kinetic check on the finalists  -  Multistrand against the NUPACK proxy")
    print("=" * 78)

    compiled = None
    if a.compiled_fixture:
        compiled = json.loads((ROOT / "fixtures" / "seesaw_and_compiled.json")
                              .read_text(encoding="utf-8"))["cases"]
        print("  NOTE: network taken from the recorded ClassicDSD output in fixtures/, "
              "not compiled now.")
    oracle = SeesawLeakOracle(work_dir=None, compiled_text=compiled)
    route = oracle.model["leak_routes"][0]
    print(f"  proxy          : NUPACK, {oracle.seq_thermo.th.describe()['parameters']}, "
          f"{oracle.seq_thermo.th.temperature_c:g} C")
    print(f"  leak route     : {route['name']}  (node {route['node']}, bound "
          f"{route['bound_right']}, invader {route['invader_right']})")

    cands = collect_candidates(run_dirs) if run_dirs else []
    print(f"  search outputs : {len(run_dirs)} directory(ies), "
          f"{len(cands)} feasible candidate(s)")
    finalists = [{"candidate": oracle.reference_candidate(),
                  "leak_ratio": 1.0, "role": "reference", "source": "published",
                  "seed": None,
                  "k_leak": oracle.reference_eval.detail.get("k_leak")}]
    def route_key(cand: dict) -> tuple:
        """The strands the leak route actually depends on."""
        s, _, _, _ = reaction_for(oracle, cand, route)
        return (s["incumbent"], s["bot"], s["invader"])

    ref_key = route_key(finalists[0]["candidate"])
    cands = [c for c in cands if route_key(c["candidate"]) != ref_key]
    finalists += choose_finalists(cands, route_key, a.n_best, a.controls)
    print(f"  finalists      : {len(finalists)} "
          f"({sum(1 for f in finalists if f['role'] == 'best')} best, "
          f"{sum(1 for f in finalists if f['role'] == 'control')} control, 1 reference)")
    if len(finalists) == 1:
        print("\n  Only the reference is available: no search output was found. Run the "
              "searches of DEFINITIVE_RUN.md section 2 first, or pass --runs.")

    st = kinetics.RunSettings(
        mode=a.mode, rate_model=a.rate_model, temperature_c=a.temperature,
        trials=(a.probe_trials if a.probe else a.trials), seed=a.seed,
        simulation_time=a.sim_time)
    print(f"  kinetics       : {st.mode}, {st.rate_model}, {st.temperature_c:g} C, "
          f"{st.trials:,} trajectories/design"
          f"{'  (PROBE)' if a.probe else ''}")
    for w in st.warnings():
        print(f"  WARNING: {w}")

    out_dir = Path(a.out) if a.out else (ROOT.parent / "outputs"
                                         / f"kinetics_finalists_{_ts()}")
    rows = []
    print("\n" + "-" * 78)
    for i, f in enumerate(finalists):
        strands, start, success, failure = reaction_for(oracle, f["candidate"], route)
        label = f"{i:02d}_{f['role']}"
        print(f"{label}   proxy leak ratio {f['leak_ratio']:.4f}   from {f['source']}")
        print(f"     incumbent {strands['incumbent']}")
        print(f"     bot       {strands['bot']}   (open toehold: "
              f"{strands['bot'][-len(oracle._design(f['candidate']).toe):]})")
        print(f"     invader   {strands['invader']}")
        print(f"     gate      {start[0].structure}")
        if a.dry_run:
            rows.append({**{k: f[k] for k in ("role", "source", "leak_ratio")},
                         "label": label, "strands": strands,
                         "start": [s.structure for s in start],
                         "success": success.structure})
            continue
        rec = kinetics.rate_estimate(strands, start, success, failure, settings=st,
                                     out_dir=out_dir, label=label, verbose=False)
        c, r = rec["counts"], rec["rate"]
        rows.append({"label": label, "role": f["role"], "source": f["source"],
                     "proxy_leak_ratio": f["leak_ratio"],
                     "proxy_k_leak": f.get("k_leak"),
                     "kinetic_k1_per_M_s": r["value"],
                     "ci95": [r.get("ci95_low"), r.get("ci95_high")],
                     "successes": c.get("forward"), "trials": c.get("total"),
                     "upper_bound_per_M_s": r.get("upper_bound_per_M_s"),
                     "budget": rec.get("budget"), "seconds": rec["seconds"]})
        b = rec.get("budget") or {}
        if c.get("forward"):
            print(f"     k1 = {r['value']:.3g} /M/s  CI "
                  f"[{r.get('ci95_low', float('nan')):.3g}, "
                  f"{r.get('ci95_high', float('nan')):.3g}]   "
                  f"{c['forward']}/{c['total']} productive   {rec['seconds']:.0f} s")
            if b.get("trials_needed", 0) > st.trials:
                print(f"     for {b['target_successes']} successes: "
                      f"{b['trials_needed']:,} trials "
                      f"({b['estimated_hours_10_threads']:.1f} h on 10 threads)")
        else:
            print(f"     no productive trajectory in {c['total']:,} trials; "
                  f"rate below about {r.get('upper_bound_per_M_s', float('nan')):.3g} /M/s"
                  f"   {rec['seconds']:.0f} s")
            print(f"     {b.get('note', '')}")

    summary = {"timestamp": _ts(), "mode": "dry-run" if a.dry_run
               else ("probe" if a.probe else "estimate"),
               "settings": st.describe(), "route": route,
               "proxy": oracle.seq_thermo.th.describe(),
               "run_dirs": [str(x) for x in run_dirs], "rows": rows}

    measured = [r for r in rows if not a.dry_run and r.get("successes")]
    if len(measured) > 1:
        a_ = [r["proxy_leak_ratio"] for r in measured]
        b_ = [r["kinetic_k1_per_M_s"] for r in measured]
        summary["spearman_proxy_vs_kinetic"] = _spearman(a_, b_)
        print("\n" + "-" * 78)
        print(f"  rank agreement, proxy leak ratio vs Multistrand k1, "
              f"{len(measured)} designs: Spearman "
              f"{summary['spearman_proxy_vs_kinetic']:.3f}")
        print("  (a positive correlation is the claim; it is the ranking that is being "
              "tested, not the absolute rate)")
    elif not a.dry_run:
        print("\n  Too few designs produced a measurable rate to compare rankings. "
              "That is a budget result, not a model result: see the per-design note.")

    if not a.dry_run:
        out_dir.mkdir(parents=True, exist_ok=True)
        sp = out_dir / "summary.json"
        sp.write_text(json.dumps(summary, indent=2, default=str), encoding="utf-8")
        print(f"\n  records -> {out_dir}")
    else:
        print("\n  dry run: nothing was simulated.")
    return 0


def _spearman(a: list, b: list) -> float:
    def rk(x):
        order = sorted(range(len(x)), key=lambda i: x[i])
        r = [0.0] * len(x)
        for k, i in enumerate(order):
            r[i] = float(k)
        return r
    ra, rb = rk(a), rk(b)
    n = len(a)
    if n < 2:
        return float("nan")
    return 1 - 6 * sum((x - y) ** 2 for x, y in zip(ra, rb)) / (n * (n * n - 1))


if __name__ == "__main__":
    raise SystemExit(main())
