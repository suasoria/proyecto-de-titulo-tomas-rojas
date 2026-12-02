# Commands for the three outstanding runs

All paths relative to the pipeline root. Figures assume the Arch box and the
project virtualenv.

## 1. Layer 1 confirmation (Appendix C, item 1 of the remaining work)

Do this on Arch, not Windows. The confirmation re-derives the candidate's rate
constants from its sequences before Layer 1 sees the network, so it needs
NUPACK as well as the Wolfram Engine, and NUPACK is why the project moved off
Windows in the first place. Installing `wolframscript` next to the engine you
already have a licence for is the shorter path.

```sh
# check the engine is reachable; this is the exact thing that failed on 1 Dec
wolframscript -code '1+1'                 # expect 2
which wolframscript

# replay only the confirmation stage on the five definitive runs
python confirm_layer1.py \
    outputs/leak_seesaw_and_20261201_131355 \
    outputs/leak_seesaw_and_20261201_132218 \
    outputs/leak_seesaw_and_20261201_133055 \
    outputs/leak_seesaw_and_20261201_133922 \
    outputs/leak_seesaw_and_20261201_134759
```

Expect a relative difference near 1e-5 against the in-process integrator, in
line with the 80 stored comparisons. Anything above 1e-3 needs explaining
before the numbers are quoted, which is the rule Section 6.1 states.

If you would rather not add a script, the same thing comes from re-running one
seed end to end with the engine present, at about twelve minutes a seed:

```sh
python optimize_seesaw_leak.py --seed 1 --demo both --max-evals 400 \
    --attribute --baseline 400
```

## 2. Periodicity criterion and re-run

Apply the four edits in `periodicity_criterion.md`, then:

```sh
python test_suasor.py                     # groups 8 and 9 must still pass

for s in 1 2 3 4 5; do
  python optimize_seesaw_leak.py --seed $s --demo both --max-evals 400 \
      --attribute --baseline 400
done
```

About an hour. What to read off: the leak ratio of each seed against 0.060 to
0.088, and the domains-only arm against 0.266 to 0.289. If the domains-only
figure moves little, the periodicity was incidental to the reduction; if it
moves toward 1, the domain contribution was an artefact of what the criteria
forgot to forbid, and Section 6.7 and Section 7.5 both change.

## 3. Second gate, for the generality appendix

The seesaw OR gate is the same molecules as the AND gate with the threshold at
0.6 of the standard concentration instead of 1.2, which is `c_threshold` at
30 nM instead of 60 nM. It is the cheapest second circuit available and it is
a different logical function, which is what the appendix needs.

```sh
cp -r circuits/seesaw_and circuits/seesaw_or
```

In `circuits/seesaw_or` (already done in the repo), change two things: in
`dsd.dna`, the top-level process calls `seesawOR2I1O` (threshold `6*N`, which is
30 nM) instead of `seesawAND2I1O` (`12*N`, 60 nM), and in `cases.json` the
expected column goes from 0,0,0,1 to 0,1,1,1. `--circuit` takes the directory
name under `circuits/`, not a path. Then:

```sh
# correctness objective on the new gate
python optimize_seesaw_and.py --circuit seesaw_or \
    --seed 1 --demo both --max-evals 250 --baseline 40

# leak objective on the new gate
python optimize_seesaw_leak.py --circuit seesaw_or \
    --seed 1 --demo both --max-evals 400 --attribute --baseline 400
```

Two things are worth checking before the appendix is written. The leak route
finder locates the species by the shape of the catalytic cycle, so confirm it
finds the same route in the OR network. And the OR gate has three ON cases
against the AND gate's one, so the margin floors bind differently and the
constraint may be tighter than on the AND gate; if the searches struggle,
that is a result and not a bug.
