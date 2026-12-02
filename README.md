# suasor: dual-layer simulation and leak-reduction search for DNA strand-displacement circuits

Code and results for an undergraduate thesis. The pipeline simulates DNA strand-displacement
circuits at two levels of abstraction and searches their design space for lower leak:

- **Layer 1, the chemical reaction network.** Wolfram Engine with
  [CRNSimulator](https://github.com/david-soloveichik/CRNSimulator).
- **Layer 2, the strand-displacement model.** ClassicDSD, the command-line build of Visual DSD
  from Microsoft's [crn-engine](https://github.com/microsoft/crn-engine).
- **Thermodynamics.** [NUPACK](https://nupack.org) 4.0.2 supplies the energies behind the leak
  model used inside the search loop.
- **Kinetics.** [Multistrand](https://github.com/DNA-and-Natural-Algorithms-Group/multistrand)
  2.2 is used only to check the finalist designs, never inside the search.

The main case study is the Qian & Winfree (2011) seesaw AND gate. The search reduces its
predicted leak while every truth-table case keeps at least 90 % of the published design's
noise margin. The seesaw OR gate serves as a second circuit.

## Repository layout

```
circuits/            circuit definitions, one directory per circuit
  and/                 crn.wls, dsd.dna and a reference trace (regression fixture)
  zhang_and_gate/      dsd.dna (Zhang et al., Science 2007)
  seesaw_and/          dsd.dna, cases.json (truth table), leak_model.json
  seesaw_or/           same molecules as seesaw_and, threshold at 30 nM instead of 60 nM
pipeline/
  suasor/              Python package: runners, search core, oracles, NUPACK/Multistrand wrappers
                       (pipeline/suasor/README.md documents its architecture)
  test_suasor.py       self-contained test suite, 9 groups
  optimize_seesaw_and.py   correctness search (parameter recovery and discovery)
  optimize_seesaw_leak.py  leak-reduction search under the truth-table constraint
  kinetics_finalists.py    Multistrand check of the finalists
  orchestrator.ipynb   notebook that drives both layers end to end
  fixtures/            recorded simulator output that the tests rely on
  requirements-lock.txt    exact Python package versions behind every result
  DEFINITIVE_RUN.md    protocol for the definitive leak runs, with what would refute the claim
  commands.md          commands for the follow-up runs (Layer 1 confirmation, OR gate)
outputs/             every run reported in the thesis, one timestamped directory per run
```

`crn-engine/` and `CRNSimulator/` are **not** part of this repository. Clone them into the
project root yourself, as described below. The code finds them at these fixed paths:

```
<project root>/
  circuits/  outputs/  pipeline/
  crn-engine/      <- git clone of microsoft/crn-engine
  CRNSimulator/    <- git clone of david-soloveichik/CRNSimulator
  .venv/           <- Python virtual environment
```

## Replication

These steps were tested on Arch Linux, where the thesis results were produced; the ClassicDSD
binary itself was built on Windows (see step 2). On another Linux distribution, replace the
`pacman` commands with your package manager's equivalents.

| Component | Version used | Why it is pinned |
| --- | --- | --- |
| Python | 3.12 | NUPACK 4.0.2 ships no wheels for newer Pythons |
| NUPACK | 4.0.2.1 | Multistrand 2.2 is tested against 4.0.2; 4.1 changes the default DNA parameters |
| Multistrand | 2.2 (commit `94c58ab`) | |
| crn-engine | commit `2d47020` | ClassicDSD targets `netcoreapp3.1` |
| CRNSimulator | commit `a50170a` | |
| .NET | runtime 10 (runs the 3.1 build with `DOTNET_ROLL_FORWARD=Major`, which suasor sets itself) | |
| Wolfram Engine | any version with `wolframscript` | |

### 0. System packages

```sh
sudo pacman -Syu
sudo pacman -S --needed base-devel git uv unzip dotnet-sdk dotnet-runtime
```

`base-devel` provides the C++ compiler that builds Multistrand. `uv` provides Python 3.12
alongside the system Python.

### 1. This repository and the two external ones

```sh
git clone <URL of this repository> suasor
cd suasor

git clone https://github.com/microsoft/crn-engine.git crn-engine
git -C crn-engine checkout 2d470206e8929e5719d473919e926c4d536d181a

git clone https://github.com/david-soloveichik/CRNSimulator.git CRNSimulator
git -C CRNSimulator checkout a50170a37cd73879871d793bf70dfeaa3243212d
```

Both clones must sit directly in the project root, next to `circuits/` and `pipeline/`.

### 2. Build ClassicDSD (Layer 2)

suasor expects the build output at:

```
crn-engine/ClassicDSD/ClassicDSDCLI/bin/Debug/netcoreapp3.1/ClassicDSD.dll
```

crn-engine's own README describes the full build, which targets Windows and Visual Studio with
the .NET Core 2.1 and 3.1 SDKs. The binary used for the thesis was built that way on Windows,
then run on Linux as `dotnet ClassicDSD.dll`. Only the command-line project is needed, and on
Linux the attempt is:

```sh
cd crn-engine
dotnet tool restore
dotnet paket restore
dotnet build -c Debug ClassicDSD/ClassicDSDCLI/ClassicDSDCLI.fsproj
cd ..
```

If the Linux build fails, build it on Windows following crn-engine's README and copy the
`bin/Debug/netcoreapp3.1/` folder into place. If you put the build somewhere else, set
`SUASOR_CLASSIC_DSD` to the path of `ClassicDSD.exe` (the `.dll` beside it is what actually
runs).

### 3. Wolfram Engine (Layer 1)

1. Create a free Wolfram ID and get the free Wolfram Engine licence for developers.
2. Install the engine with the official Linux installer from wolfram.com, or from the AUR
   package `wolframengine`.
3. Activate it once. Each activation on a new machine counts against the free licence.

```sh
wolframscript -activate
wolframscript -code '1+1'     # must print 2
which wolframscript           # suasor looks for it on PATH
```

If `wolframscript` is not on `PATH`, set `SUASOR_WOLFRAMSCRIPT` to its full path.

### 4. Python environment with NUPACK and Multistrand

Run everything from the project root.

**Python 3.12 and the virtual environment:**

```sh
uv python install 3.12
uv venv --python 3.12 --seed .venv
source .venv/bin/activate          # fish: source .venv/bin/activate.fish
python --version                   # must print 3.12.x
python -m pip install -U pip
```

**NUPACK 4.0.2.x.** It is not on PyPI. Register at [nupack.org](https://nupack.org), download
the **4.0.2.x** zip (not 4.1), and unzip it, for example into `~/Downloads`. Then:

```sh
python -m pip install -U nupack -f ~/Downloads/nupack-4.0.2.1/package
python -m pip show nupack                  # Version: 4.0.2.1
python -m pytest -v --pyargs nupack        # NUPACK's own validation suite
```

If pip reports no matching wheel, the zip has no build for Python 3.12 on your platform.

**Multistrand 2.2**, built from source at the commit used for the thesis:

```sh
mkdir -p ~/src
git clone https://github.com/DNA-and-Natural-Algorithms-Group/multistrand.git ~/src/multistrand
git -C ~/src/multistrand checkout 94c58ab565644e66bf25a09ab5e38306de4f8476
python -m pip install ~/src/multistrand
(cd ~/src/multistrand && python -m pytest)    # Multistrand's own tests
```

**Everything else**, at the exact recorded versions. The lock file names NUPACK and Multistrand
by local paths, so leave those two lines out:

```sh
grep -vE '^(nupack|multistrand)' pipeline/requirements-lock.txt > /tmp/requirements.txt
python -m pip install -r /tmp/requirements.txt
python -c "import nupack, multistrand; print(nupack.__version__, multistrand.__version__)"
```

### 5. Run the test suite

```sh
cd pipeline
python test_suasor.py
```

It runs nine groups of checks. None of them needs Wolfram or ClassicDSD, because groups 6 and
7 use recorded output from `fixtures/`. The run must end with:

```
all checks passed
```

Groups 8 (leak oracle, NUPACK) and 9 (kinetic wrapper, Multistrand) print `[SKIP]` if their
package is not importable. **A run with skips does not count as passing for replication.**
Group 9 also verifies that Multistrand is never imported by the search loop. If it fails,
the timing figures are invalid.

### 6. Check that every tool is reachable

Still in `pipeline/`:

```sh
python -c "from suasor import config; print(config.preflight())"
```

All four lines must show `[OK ]` (wolframscript, ClassicDSD, CRNSimulator.m, circuits/) and the
last line must be `True`. Section 2 of `orchestrator.ipynb` runs the same check and also
reports the installed .NET runtimes.

### 7. Reproduce the results

Each run writes a new timestamped directory under `outputs/`. The scripts locate the project
root themselves, so they can be run from the root or from `pipeline/`. The commands below run
from the project root with the virtual environment active.

| `outputs/` prefix | What it is | How to produce it |
| --- | --- | --- |
| `and_*`, `zhang_and_gate_*`, `seesaw_and_*` | both layers on the validation circuits | `orchestrator.ipynb`, sections 8–11, or the command below |
| `opt_seesaw_and_*`, `opt_seesaw_or_*` | correctness search (recover and discover) | `optimize_seesaw_and.py` |
| `leak_seesaw_and_*`, `leak_seesaw_or_*` | leak-reduction search | `optimize_seesaw_leak.py` |
| `kinetics_validation_25C` | Multistrand checked against Zhang & Winfree (2009) | `python -m suasor.kinetics` |
| `kinetics_finalists_*` | kinetic check of the finalist designs | `kinetics_finalists.py` |

**Validation circuits (both layers):**

```sh
cd pipeline
python -c "from suasor import run_all; run_all(['and', 'zhang_and_gate', 'seesaw_and'])"
cd ..
```

**Correctness search on the seesaw AND and OR gates:**

```sh
python pipeline/optimize_seesaw_and.py --seed 1 --demo both --max-evals 250 --baseline 40
python pipeline/optimize_seesaw_and.py --circuit seesaw_or --seed 1 --demo both \
    --max-evals 250 --baseline 40
```

**Definitive leak runs: five seeds, a random-search control at equal cost, and attribution by
knob group.** Each seed takes under an hour.

```sh
for s in 1 2 3 4 5; do
  python pipeline/optimize_seesaw_leak.py \
      --max-evals 400 --seed $s --baseline 400 \
      --demo both --kinetic-model barrier --attribute --keep-evals
done
```

**The same claim under the other reading of the leak landscape:**

```sh
for s in 1 2 3; do
  python pipeline/optimize_seesaw_leak.py \
      --max-evals 400 --seed $s --baseline 0 --demo improve --kinetic-model plateau
done
```

**Leak search on the OR gate:**

```sh
python pipeline/optimize_seesaw_leak.py --circuit seesaw_or \
    --seed 1 --demo both --max-evals 400 --attribute --baseline 400
```

**Validating the kinetic tool (about 5 minutes):**

```sh
cd pipeline
python -m suasor.kinetics --lengths 0,1,2,3,4,5,6,7 --trials 2000 \
    --temperature 25 --rate-model DNA23Metropolis --out ../outputs/kinetics_validation_25C
cd ..
```

**Kinetic check on the finalists.** Run the probe first and read the trajectory budget it
reports before committing to stage 2, which can take hours to days.

```sh
python pipeline/kinetics_finalists.py --dry-run                     # list the finalists, no simulation
python pipeline/kinetics_finalists.py --probe --probe-trials 20000  # measure success rates and budget
python pipeline/kinetics_finalists.py --trials 10000                # the estimate
```

`pipeline/DEFINITIVE_RUN.md` gives the reasoning behind every setting, the expected numbers,
and the result that would refute each claim. `pipeline/commands.md` covers the follow-up runs.

### What to expect when comparing numbers

- Every search takes `--seed`, so a run repeated with the same seed and the same package
  versions should give the same candidates.
- Multistrand runs with Boltzmann sampling are reproducible only statistically. Each kinetic
  record states which kind of reproducibility it has.
- Layer 1 (Wolfram) and the in-process integrator should agree to a relative difference of
  about 1e-5. Investigate any difference above 1e-3 before quoting a number.
- Keep NUPACK at 4.0.2. With 4.1 the energy model differs, and the NUPACK–Multistrand
  comparison stops being like for like.

## Environment variables

| Variable | Effect |
| --- | --- |
| `SUASOR_PROJECT_ROOT` | project root, if the package is not at `<root>/pipeline/suasor` |
| `SUASOR_WOLFRAMSCRIPT` | path to `wolframscript` |
| `SUASOR_CLASSIC_DSD` | path to `ClassicDSD.exe` (the `.dll` beside it is run through `dotnet`) |

## External software

None of these tools is redistributed here. Each is subject to its own licence.

- **crn-engine / Visual DSD** — Microsoft Research, <https://github.com/microsoft/crn-engine>
- **CRNSimulator** — David Soloveichik, <https://github.com/david-soloveichik/CRNSimulator>
- **NUPACK** — <https://nupack.org> (free registration required)
- **Multistrand** — <https://github.com/DNA-and-Natural-Algorithms-Group/multistrand>
- **Wolfram Engine** — <https://www.wolfram.com/engine/> (free licence for developers)

## Licence

The code and results in this repository are released under the MIT License; see `LICENSE`.
It does not cover the external software listed above.
