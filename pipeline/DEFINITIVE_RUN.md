# The definitive run: what it takes to claim leak reduction

Written 2026-12-01, after the NUPACK migration (Phases 1-3) and the Multistrand wrapper
(Phase 4). Settings below are the ones decided on 2026-12-01; nothing here has been run
except the validation of section 4.

The claim this run is meant to support, stated so that it can fail:

> On the Qian & Winfree seesaw AND gate, changing only design decisions (the 3-nt
> toehold core, the five 15-nt recognition domains, the five complex concentrations)
> reduces the predicted leak by a factor F, while every truth-table case keeps at least
> 90 % of the noise margin of the published design. The reduction is larger than what
> random guessing achieves at the same cost, it survives both readings of the leak
> landscape, and the kinetic check on the finalists agrees with the proxy's ranking.

Everything below is the evidence for that sentence. Each step says what would refute it.

---

## 0. The settings, decided

| Setting | Value | Why |
| --- | --- | --- |
| Simulation mode | `first_step_leak` | First-step simulation with Multistrand's rare-event statistics: same k1 over the same trial count, but it resamples successes binomially with the trial count fixed, which is the right estimator when a success is rare. |
| Trajectories | probe first, then 10,000 per design | A zero-toehold leak may need far more; the probe decides (section 5). |
| Rate parameter set | `DNA23Arrhenius` | Has explicit per-context temperature dependence, so it is defensible at the circuit's 20 C. `DNA23Metropolis` is fitted at 25 C only. |
| Finalists | 9: reference + 5 best (one per seed) + 3 controls | The controls are the point: if the kinetic check cannot separate good designs from middling ones, the proxy is not tracking anything. |
| Energy model | `dna04-nupack3`, `some-nupack3`, 20 C, 0.05 M Na+, 12.5 mM Mg2+ | Identical in NUPACK and Multistrand; `assert_matches_thermo()` fails the run if they ever drift apart. |

Everything is built and tested. The one number still unknown is the trajectory budget
for the leak routes, and that is what the probe in section 5 measures.

---

## 1. Freeze the environment, with the suite passing

```bash
cd ~/research/ClaudeAccesible          # wherever the project now lives
source .venv/bin/activate
python -m pip freeze > pipeline/requirements-lock.txt
python -c "import nupack, multistrand; print(nupack.__version__, multistrand.__version__)"
cd pipeline && python test_suasor.py   # must end with "all checks passed"
```

Expected: NUPACK 4.0.2.1, Multistrand 2.2, all nine groups passing. Group 8 runs the leak
oracle on NUPACK; group 9 checks the kinetic wrapper, including that nothing in the search
path imports it. **If group 9 fails, stop**: a Multistrand call inside the search loop
would make every timing figure in the thesis meaningless.

Commit the lock file. It is the record of the exact versions behind every number.

## 2. The searches, with a control and several seeds

One seed is an anecdote. Run five, and run the control arm at the same budget, so that
"the search found something" is separable from "the space is full of good points".

```bash
cd ~/research/ClaudeAccesible
for s in 1 2 3 4 5; do
  python pipeline/optimize_seesaw_leak.py \
      --max-evals 400 --seed $s --baseline 400 \
      --demo both --kinetic-model barrier \
      --attribute --keep-evals
done
```

* `--baseline 400` is the control: 400 uniform random candidates, no search, same cost.
* `--demo both` runs hill climbing from the published design (*improve*) and annealing
  from a random point (*discover*). The second is the harder test: it has to find the
  feasible region before it can reduce anything.
* `--attribute` adds one short search per knob group, which is what tells you whether
  the reduction comes from sequence, from the toehold, or merely from concentrations.
  Expect concentrations to do much of the work; say so if they do.
* `--keep-evals` writes a directory per evaluation: the audit trail, and a few hundred MB
  per seed.

Each run writes `outputs/leak_seesaw_and_<timestamp>/summary.json`, recording the NUPACK
settings, the criteria relaxations, every phase and the confirmation.

Expected wall time: about 0.25 s per evaluation, so roughly 400 s per phase and under an
hour per seed including the control and attribution runs.

**What would refute the claim here:** the control arm matching the searches, the
*discover* phase never reaching feasibility, or the reduction vanishing when the
concentration knobs are removed (`--tune sequences,toehold`).

## 3. Does the claim survive the other reading of the landscape?

The leak conductance can be read two ways (`barrier`, the default, and `plateau`). Under
ViennaRNA these agreed closely (Spearman 0.80). Under NUPACK they agree much less (0.30
on random designs, 0.44 on a short search trajectory). **A conclusion that holds under
only one reading is not a conclusion.**

```bash
for s in 1 2 3; do
  python pipeline/optimize_seesaw_leak.py \
      --max-evals 400 --seed $s --baseline 0 --demo improve \
      --kinetic-model plateau
done
```

Then, for the best design found under `barrier`, report its leak ratio under `plateau`
and vice versa. If a design that looks 3x better under one reading is no better under the
other, the honest claim is about the concentrations, with sequence effects reported as
model-dependent.

## 4. The kinetic tool is validated (done, 2026-12-01)

This was the control on the tool itself: a case whose answer is known from experiment.
Run at 25 C with `DNA23Metropolis`, the temperature that rate set was fitted at and that
the published measurements were made at, so it tests the wrapper and not an
extrapolation.

```bash
cd pipeline
python -m suasor.kinetics --lengths 0,1,2,3,4,5,6,7 --trials 2000 \
       --temperature 25 --rate-model DNA23Metropolis \
       --out ../outputs/kinetics_validation_25C
```

Result (2,000 trajectories per point, ~5 minutes total):

| Toehold | k1 (/M/s) | 95 % interval | Productive |
| --- | --- | --- | --- |
| 0 nt | none | upper bound 1.2e4 | 0 / 2000 |
| 1 nt | none | upper bound 1.4e4 | 0 / 2000 |
| 2 nt | 2.0e4 | 0 - 5.0e4 | 3 / 2000 |
| 3 nt | 3.0e4 | 0 - 7.5e4 | 3 / 2000 |
| 4 nt | 3.8e5 | 2.5 - 5.2e5 | 31 / 2000 |
| 5 nt | 2.35e6 | 1.97 - 2.73e6 | 141 / 2000 |
| 6 nt | 4.22e6 | 3.68 - 4.77e6 | 225 / 2000 |
| 7 nt | 5.40e6 | 4.78 - 6.01e6 | 239 / 2000 |

Against Zhang & Winfree 2009 (JACS 131:17303): the plateau is 4.2e6 at 6 nt and 5.4e6 at
7 nt, inside the published 1e6-1e7 band, and the step from 6 to 7 nt is +28 % against
+80 % from 5 to 6, so the plateau sets in at about 6 nt as published. The rise spans 2.4
decades over the lengths with a measurable rate. Two honest limits: the 2 and 3 nt points
rest on three productive trajectories each and their intervals include zero, and the 0
and 1 nt upper bounds (~1e4 /M/s) sit well above the published ~1-1e2 /M/s, so they are
consistent with the literature without demonstrating it. Reaching the full six-decade
span would need far more trajectories at short toeholds — the same cost problem as the
leak itself.

Worth repeating at the circuit's own conditions, to see what the extrapolation costs:

```bash
python -m suasor.kinetics --lengths 0,2,4,6,7 --trials 2000 \
       --temperature 20 --rate-model DNA23Arrhenius \
       --out ../outputs/kinetics_validation_20C
```

## 5. The kinetic check on the finalists

Two stages, because a rate from a handful of successful trajectories is not a
measurement. **Run the probe first and read its budget before committing.**

```bash
# what will be simulated, without simulating (no Multistrand needed)
python pipeline/kinetics_finalists.py --dry-run

# stage 1: measure the success rate per design, get the budget
python pipeline/kinetics_finalists.py --probe --probe-trials 20000

# stage 2: the estimate, once the budget is known to be affordable
python pipeline/kinetics_finalists.py --trials 10000
```

The driver selects the finalists itself from `outputs/leak_seesaw_and_*`: the best
feasible design per seed, three middling feasible designs as controls, and the published
reference. Designs are deduplicated by their **leak route**, not by the whole candidate:
the route involves only the toehold and three wires, so two candidates differing
elsewhere give Multistrand the same reaction. Every design gets its own JSON record, plus
one `summary.json` with the rank comparison.

**What the reaction is.** The gate is the bottom strand `revcomp(t + X23 + t)` with the
incumbent `<X23 t X48>` closing 18 base pairs and the 3-nt toehold open; the fuel
`<X23 t F>` is free in solution. Success means the complex {bottom, fuel} exists, i.e.
the incumbent has been released. Success and failure are matched by strand composition,
so no particular displaced structure is assumed.

**Why this is genuinely a zero-toehold leak**, which is worth a sentence in the thesis
because it is the crux of the whole leak model: a strand can invade through the gate's
open toehold only if it contains `t + X23` — the toehold immediately 5' of the node
domain. The designed input `<X22 t X23>` does contain it, which is the circuit working.
The fuel `<X23 t F>` does not, because its toehold sits 3' of the node domain. So the
fuel can only enter bluntly, from either end of the 18-bp helix, with no toehold. That
asymmetry is why the published fuel-gate leak constant is ~1 /M/s instead of a
toehold-mediated 1e4-1e6 /M/s. `leak_route_reaction()` checks this and refuses to run
an invader that could use the open toehold, rather than returning a fast rate labelled
"leak".

**Expect this to be expensive, possibly inconclusive.** In the validation above a 0-nt
toehold gave no success in 2,000 trajectories. If the leak's per-collision success
probability is 1e-5 to 1e-7, then ~25 successes needs roughly 1e6 to 1e8 trajectories:
6 hours to 25 days on one thread, roughly 40 minutes to 4 days across 10 of your 12. The
probe reports exactly this arithmetic per design. If the budget is unaffordable, the
honest outcomes are an upper bound per design, or a comparison at fewer successes with
the uncertainty stated. **Do not report a leak ranking from a handful of successful
trajectories.**

The comparison that matters is **relative**: does the proxy's ordering of the finalists
survive in the kinetic estimate? Absolute agreement is not expected and is not claimed —
the proxy is anchored on the published 1 /M/s constant, which Multistrand knows nothing
about.

**What would refute the claim:** the kinetic estimate reversing the proxy's ordering, or
ranking the control designs level with the best ones.

## 6. Confirm the logic in the other layers

`confirm()` runs at the end of each driver run (unless `--no-confirm`) and re-runs the
best feasible candidate through Layer 1 (Wolfram, the full model including leak and the
blank case) and Layer 2 (ClassicDSD, the designed network compiled from a rewritten
`dsd.dna`, truth table only, because ClassicDSD's own leak semantics reject this
circuit). Check in each `summary.json`:

* `confirm.layer1.max_rel_diff_vs_python` — the in-process integrator against Wolfram
  NDSolve. It was 1.3e-5 across 80 stored simulations; anything above about 1e-3 needs
  explaining before any number is quoted.
* `confirm.layer2.truth_table_ok` — the winner still computes AND when an independent
  compiler builds the network.

If `wolframscript` is not on PATH, Layer 1 is reported as not run. A thesis claim should
not rest on a single integrator, so run at least the winner with Wolfram available.

## 7. What to write down

1. Versions: NUPACK 4.0.2.1, Multistrand 2.2, and `requirements-lock.txt`.
2. The energy model, once, as both tools report it: `dna04-nupack3`, `some-nupack3`,
   20 C, 0.05 M Na+, 12.5 mM Mg2+. State that 0.05 M sodium is NUPACK's lower limit for
   its DNA salt correction, not a measured property of the seesaw buffer, and that the
   Mg2+ is the buffer's 12.5 mM.
3. That accessibility is a joint unpaired probability computed by adaptive suboptimal
   enumeration to a tolerance of 0.005, after the product of per-base probabilities was
   tried and rejected (it underestimated by up to a factor of 3.7).
4. Leak reduction per seed, the control arm's best, and the attribution per knob group.
5. Both readings of the landscape (section 3), including the disagreement.
6. The toehold-length validation (section 4) as the evidence that the kinetic tool is
   wired up correctly, with its own limits.
7. The finalist kinetic check (section 5): trajectory counts, the rank correlation, and
   plainly whether it was conclusive.
8. **Reproducibility, as measured.** Multistrand's seed makes a run bit-identical only
   with Boltzmann sampling off. With it on — which is the physical setting, and the one
   used — each start state comes from NUPACK's `sample()`, which 4.0.2 gives no way to
   seed. Repeats of a 200-trajectory estimate gave 21 to 27 productive collisions, which
   is counting noise around 26 and inside the reported interval. So report the seed, and
   say that the estimates are reproducible statistically rather than exactly, and that
   the way to tighten one is more trajectories. Every record carries this under
   `settings.reproducibility`.
9. The provisional status of the energy-to-rate mapping. It is anchored so the published
   sequences reproduce the published constants exactly, which is a calibration, not a
   validation. Nothing in this project measures a leak rate; every leak number is a
   prediction of this model.

## 8. The honest caveats, in one place

* The rate constants of a candidate are the published constants scaled by sequence
  factors. The leak factor in particular is an equilibrium-energy surrogate for a
  kinetic quantity.
* The reference leak constant (1 /M/s) was fitted over one sequence set and is assumed
  to describe the published sequences of this gate.
* The published sequence set does not satisfy the stated design criteria; two bounds are
  relaxed to admit it, and `summary.json` records which.
* `DNA23Metropolis` is fitted at 25 C and has no temperature dependence of its own. At
  20 C an Arrhenius set is the defensible choice; `RunSettings.warnings()` says so in
  every record.
* Multistrand estimates with Boltzmann sampling are not bit-reproducible (item 8 above).
* The NUPACK proxy and Multistrand share one energy model by construction, but their
  kinetics are different models. Agreement is evidence; disagreement is information, not
  a bug to tune away.
* `multistrand.experiment.threewayDisplacement` is unusable with Boltzmann sampling (it
  reuses a sampled complex in a stop condition, which Multistrand rejects). The
  complexes are therefore built in `suasor.kinetics`; the installed packages are not
  modified.
