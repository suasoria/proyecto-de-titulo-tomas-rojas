"""Base-pair-level kinetics through Multistrand 2.2: the check on finalists.

suasor.thermo is the equilibrium proxy used INSIDE the search loop. This module is the
kinetic check that runs AFTERWARDS, on a handful of finalists. It is deliberately not
reachable from the search:

    search.py  imports nothing of ours and never sees this module
    thermo.py  does not import it
    the leak oracle's evaluate()/derive() path does not import it

A Multistrand estimate costs seconds to minutes per reaction, against about 0.25 s for a
whole leak-oracle evaluation, so calling it from the loop would end the search.

What it gives
-------------
rate_estimate() runs one displacement reaction and returns a rate constant with a
bootstrap confidence interval, the trajectory counts behind it, and the exact settings
used. The record is written to disk as JSON, like every other evaluation record in this
project.

Energy model
------------
The defaults match suasor.thermo exactly, so the proxy and the kinetic check describe
the same energy landscape:

    parameters   dna04-nupack3   (Multistrand always loads this file; NUPACK side must
                                  use the same one)
    ensemble     some-nupack3    (Multistrand dangles = "some")
    salt         0.05 M Na+, 12.5 mM Mg2+
    temperature  20 C, the circuit temperature

assert_matches_thermo() checks these against suasor.thermo at run time and raises if
they have drifted apart.

CAUTION, temperature. Multistrand's rate parameter sets are fitted at a reference
temperature: DNA23Metropolis at 25 C, the Arrhenius sets with explicit per-context
temperature dependence. Running the Metropolis set at 20 C extrapolates a two-parameter
fit outside the data it was fitted to; the Arrhenius sets are the defensible choice away
from 25 C. RunSettings records which set was used, and warnings() says what is being
extrapolated.

Rate conventions
----------------
mode "first_step": Multistrand starts each trajectory from a Boltzmann-sampled collision
and classifies it as productive or not. k1 is the effective bimolecular rate constant of
productive collisions, in /M/s, which is the quantity the seesaw rate constants are
expressed in. k_eff at a concentration is also reported.

mode "first_step_leak" (the choice for leak routes): the same simulation, with
Multistrand's FirstStepLeakRate statistics. Same k1 formula over the same trial count,
but it keeps only the successful trajectories in memory and resamples them binomially
with the trial count held fixed, which behaves better than the ordinary first-step
resampler when a success is rare — the regime a zero-toehold leak lives in. It also
reports a second success channel (k1Alt) if the stop conditions define one.

mode "first_passage": each trajectory runs to completion from the joined state and the
rate follows from the mean first passage time. Simpler, but it needs a join
concentration and it cannot separate a productive collision from an unproductive one.

REPRODUCIBILITY, measured rather than assumed. `seed` sets Multistrand's own trajectory
PRNG, and with boltzmann=False two runs of the same settings are bit-identical, within a
process and across processes. With boltzmann=True they are NOT: Multistrand draws each
start state from NUPACK's sample(), which in 4.0.2 accepts no seed, so those draws cannot
be fixed. Measured on 200 trajectories of the validation reaction, repeated runs gave
21 to 27 productive collisions, which is ordinary counting noise around 26 and well
inside the reported confidence interval. So a Boltzmann estimate is reproducible
statistically, not exactly, and the way to tighten it is more trajectories, not a seed.
Report the seed anyway: it pins everything except the start states. describe() records
this under "reproducibility".

Multistrand and NUPACK are used as installed packages. Nothing here modifies, patches,
vendors or copies code from either. One consequence: the helper
multistrand.experiment.threewayDisplacement cannot be used with Boltzmann sampling,
because it reuses a sampled complex inside a stop condition and Multistrand rejects
that. The complexes are therefore built here, with separate objects for the stop
conditions.
"""
from __future__ import annotations

import json
import math
import platform
import sys
import time
from dataclasses import asdict, dataclass, field
from pathlib import Path

# The energy-model settings, kept equal to suasor.thermo's by assert_matches_thermo().
TEMPERATURE_C = 20.0
SODIUM_M = 0.05
MAGNESIUM_M = 0.0125
DANGLES = "some"                     # -> some-nupack3, suasor.thermo's ENSEMBLE
MATERIAL = "dna04-nupack3"           # the file Multistrand loads; NUPACK must match

RATE_MODELS = ("DNA23Metropolis", "DNA23Arrhenius", "DNA29Arrhenius")
RATE_MODEL_REFERENCE_C = {"DNA23Metropolis": 25.0, "DNA23Arrhenius": None,
                          "DNA29Arrhenius": None}
MODES = ("first_step", "first_step_leak", "first_passage")

_MS = None
_IMPORT_ERROR: str | None = None


def _load():
    global _MS, _IMPORT_ERROR
    if _MS is None and _IMPORT_ERROR is None:
        try:
            import multistrand  # type: ignore
            from multistrand import concurrent, objects, options, system  # noqa: F401
            _MS = multistrand
        except Exception as e:          # ImportError, or a C++ extension that won't load
            _IMPORT_ERROR = f"{type(e).__name__}: {e}"
    return _MS


def available() -> bool:
    """True if the Multistrand Python package and its extension import."""
    return _load() is not None


def version() -> str | None:
    ms = _load()
    return getattr(ms, "__version__", None) if ms else None


def require():
    """Return the multistrand module or raise with an actionable message."""
    ms = _load()
    if ms is None:
        raise RuntimeError(
            "Multistrand is not importable in this interpreter "
            f"({_IMPORT_ERROR}). Install it into the same environment that runs suasor "
            "(see SETUP_ARCH.md, section 5). Note that importing it from inside the "
            "multistrand source directory fails, because its concurrent.py shadows the "
            "standard library's.")
    return ms


# =============================================================================
# Settings
# =============================================================================

@dataclass(frozen=True)
class RunSettings:
    """Everything that decides what a Multistrand estimate means.

    mode            "first_step", "first_step_leak" (the same simulation with
                    rare-event statistics, for leak routes) or "first_passage"
    rate_model      which fitted elementary-step rate set: see RATE_MODELS
    trials          trajectories per estimate
    seed            PRNG seed of Multistrand's trajectory sampler. It makes a run
                    bit-identical ONLY when boltzmann is False. See REPRODUCIBILITY in
                    the module docstring: the Boltzmann start states come from NUPACK's
                    sampler, which 4.0.2 gives no way to seed.
    simulation_time cap on simulated seconds per trajectory
    join_concentration  needed by "first_passage" and by k_eff, in M
    bootstrap_n     resamples for the confidence interval
    boltzmann       start each trajectory from a Boltzmann-sampled structure of the
                    start complexes (what makes a first-step estimate physical)
    """
    mode: str = "first_step"
    rate_model: str = "DNA23Metropolis"
    trials: int = 1000
    seed: int = 12345
    simulation_time: float = 1.0
    temperature_c: float = TEMPERATURE_C
    sodium: float = SODIUM_M
    magnesium: float = MAGNESIUM_M
    dangles: str = DANGLES
    join_concentration: float = 50e-9
    bootstrap_n: int = 1000
    boltzmann: bool = True

    def __post_init__(self):
        if self.mode not in MODES:
            raise ValueError(f"mode must be one of {MODES}, got {self.mode!r}")
        if self.rate_model not in RATE_MODELS:
            raise ValueError(f"rate_model must be one of {RATE_MODELS}, "
                             f"got {self.rate_model!r}")
        if self.dangles not in ("none", "some", "all"):
            raise ValueError(f"dangles must be none/some/all, got {self.dangles!r}")
        if self.trials < 1:
            raise ValueError("trials must be at least 1")

    def warnings(self) -> list[str]:
        """What this combination of settings is extrapolating or assuming."""
        out = []
        ref = RATE_MODEL_REFERENCE_C.get(self.rate_model)
        if ref is not None and abs(self.temperature_c - ref) > 0.5:
            out.append(
                f"{self.rate_model} is fitted at {ref:g} C and has no temperature "
                f"dependence of its own; running it at {self.temperature_c:g} C "
                f"extrapolates it. An Arrhenius rate set is the defensible choice away "
                f"from {ref:g} C.")
        if not self.boltzmann:
            out.append("Boltzmann sampling of the start states is off: trajectories all "
                       "begin from the same structure, which biases a first-step rate.")
        if self.mode == "first_passage":
            out.append("first_passage mode cannot separate productive from unproductive "
                       "collisions; its rate depends on join_concentration "
                       f"({self.join_concentration:g} M).")
        return out

    def describe(self) -> dict:
        return {"engine": "Multistrand", "version": version(),
                "parameters": MATERIAL, "ensemble": f"{self.dangles}-nupack3",
                **asdict(self),
                "rate_model_reference_c": RATE_MODEL_REFERENCE_C.get(self.rate_model),
                "reproducibility": (
                    "statistical only: Boltzmann start states come from NUPACK's "
                    "sample(), which 4.0.2 cannot seed, so repeats vary within the "
                    "confidence interval" if self.boltzmann else
                    "bit-identical for this seed (no Boltzmann sampling)"),
                "warnings": self.warnings()}


def assert_matches_thermo(settings: RunSettings) -> dict:
    """Check these settings against suasor.thermo's, so that the kinetic check and the
    equilibrium proxy cannot silently describe different energy landscapes.

    suasor.thermo is imported here, inside the function, on purpose: this module must
    stay importable, and must stay unused, without it.
    """
    from . import thermo                      # local import by design, see docstring
    want = {"material": thermo.MATERIAL, "ensemble": thermo.ENSEMBLE,
            "sodium": thermo.SODIUM_M, "magnesium": thermo.MAGNESIUM_M}
    got = {"material": MATERIAL, "ensemble": f"{settings.dangles}-nupack3",
           "sodium": settings.sodium, "magnesium": settings.magnesium}
    bad = {k: (got[k], want[k]) for k in want if got[k] != want[k]}
    if bad:
        raise RuntimeError(
            "Multistrand and suasor.thermo would use different energy models: "
            + "; ".join(f"{k}: kinetics {g!r} vs thermo {w!r}" for k, (g, w) in bad.items())
            + ". Objective 5 compares the two, which only means something if they agree.")
    return {"checked_against_thermo": want}


# =============================================================================
# Complexes
# =============================================================================

@dataclass(frozen=True)
class ComplexSpec:
    """One complex of a reaction: which strands, in order, and its structure.

    strands    strand names, in the order they appear in the structure
    structure  dot-paren with '+' between strands, e.g. "((((+))))" or "(+.)"
    name       optional label for the record
    """
    strands: tuple
    structure: str
    name: str = ""

    def __post_init__(self):
        n = self.structure.count("+") + 1
        if n != len(self.strands):
            raise ValueError(f"{self.name or 'complex'}: structure has {n} strand(s) but "
                             f"{len(self.strands)} name(s) were given")

    def lengths_ok(self, strands: dict) -> None:
        for nm, part in zip(self.strands, self.structure.split("+")):
            if nm not in strands:
                raise ValueError(f"{self.name or 'complex'}: unknown strand {nm!r}")
            if len(strands[nm]) != len(part):
                raise ValueError(
                    f"{self.name or 'complex'}: strand {nm!r} is {len(strands[nm])} nt "
                    f"but its structure segment is {len(part)} characters")


def _complex(ms_objects, strands: dict, spec: ComplexSpec, boltzmann: int = 0):
    """A multistrand Complex for this spec. Fresh Strand/Domain objects every call, so a
    complex used in a stop condition never shares state with a sampled start complex."""
    sl = []
    for nm in spec.strands:
        dom = ms_objects.Domain(name=f"d_{nm}", sequence=strands[nm])
        sl.append(ms_objects.Strand(name=nm, domains=[dom]))
    c = ms_objects.Complex(strands=sl, structure=spec.structure,
                           name=spec.name or None)
    if boltzmann:
        c.boltzmann_sample = True
        c.boltzmann_count = boltzmann
    return c


# =============================================================================
# One estimate
# =============================================================================

def rate_estimate(strands: dict, start: list, success: ComplexSpec,
                  failure: ComplexSpec | None = None,
                  settings: RunSettings | None = None,
                  out_dir: Path | str | None = None, label: str = "rate",
                  check_thermo: bool = True, verbose: bool = True) -> dict:
    """Estimate the rate constant of one displacement reaction.

    strands   {name: sequence}, all 5'->3'
    start     the start complexes (for a bimolecular reaction: the gate and the invader)
    success   the complex that means the reaction happened
    failure   the complex that means the collision was unproductive (first_step mode;
              defaults to the invader alone, dissociated)
    out_dir   where the JSON record is written (one file, <label>.json)

    Returns the record: rate with confidence interval, counts, settings, warnings.
    """
    st = settings or RunSettings()
    ms = require()
    from multistrand.concurrent import (Bootstrap, FirstPassageRate, FirstStepLeakRate,
                                        FirstStepRate)
    from multistrand.objects import StopCondition
    from multistrand.options import Literals, Options
    from multistrand.system import SimSystem
    import multistrand.objects as ms_objects

    for spec in list(start) + [success] + ([failure] if failure else []):
        spec.lengths_ok(strands)
    checked = assert_matches_thermo(st) if check_thermo else {}

    dangles = {"none": Literals.dangles_none, "some": Literals.dangles_some,
               "all": Literals.dangles_all}[st.dangles]
    mode = (Literals.first_passage_time if st.mode == "first_passage"
            else Literals.first_step)
    o = Options(simulation_mode=mode, num_simulations=st.trials,
                simulation_time=st.simulation_time,
                temperature=273.15 + st.temperature_c, dangles=dangles,
                sodium=st.sodium, magnesium=st.magnesium)
    getattr(o, st.rate_model)()
    o.initial_seed = st.seed
    o.join_concentration = st.join_concentration
    o.output_interval = -1
    if verbose is False:
        o.verbosity = 0

    nb = st.trials if st.boltzmann else 0
    o.start_state = [_complex(ms_objects, strands, s, nb) for s in start]
    stops = [StopCondition(Literals.success,
                           [(_complex(ms_objects, strands, success),
                             Literals.dissoc_macrostate, 0)])]
    if st.mode in ("first_step", "first_step_leak"):
        if failure is None:
            inv = start[-1]
            failure = ComplexSpec(inv.strands, inv.structure, name="failure")
            failure.lengths_ok(strands)
        stops.append(StopCondition(Literals.failure,
                                   [(_complex(ms_objects, strands, failure),
                                     Literals.dissoc_macrostate, 0)]))
    o.stop_conditions = stops

    t0 = time.perf_counter()
    SimSystem(o).start()
    seconds = time.perf_counter() - t0
    results = o.interface.results

    rec: dict = {
        "label": label, "reaction": {
            "strands": dict(strands),
            "start": [asdict(s) for s in start],
            "success": asdict(success),
            "failure": asdict(failure) if failure else None},
        "settings": st.describe(), **checked,
        "seconds": round(seconds, 3), "trials_run": len(results),
        "python": sys.version.split()[0], "host": platform.node(),
        "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
    }

    if st.mode in ("first_step", "first_step_leak"):
        # FirstStepLeakRate counts the FULL dataset first and only then drops the
        # failures, so nTotal is the true trial count and k1 has the same meaning in
        # both. Both must therefore be built from the complete results list.
        r = (FirstStepLeakRate(dataset=results) if st.mode == "first_step_leak"
             else FirstStepRate(dataset=results))
        n_f, n_r = int(r.nForward), int(r.nReverse)
        rec["counts"] = {"forward": n_f, "reverse": n_r, "total": int(r.nTotal),
                         "forward_alt": int(r.nForwardAlt),
                         "timeout": int(r.nTotal) - n_f - n_r - int(r.nForwardAlt)}
        rec["rate"] = {"quantity": "k1, effective bimolecular rate constant of "
                                   "productive collisions", "unit": "/M/s",
                       "value": float(r.k1())}
        if int(r.nForwardAlt):
            rec["rate"]["k1_alt_channel_per_M_s"] = float(r.k1Alt())
        if n_f:
            if st.mode == "first_step":
                rec["rate"]["k2_unimolecular_per_s"] = float(r.k2())
                rec["rate"]["k1_unproductive_per_M_s"] = float(r.k1Prime())
                rec["rate"]["k_eff_per_M_s"] = float(r.kEff(st.join_concentration))
            try:
                b = Bootstrap(r, N=st.bootstrap_n, computek1=True)
                lo, hi = (float(x) for x in b.ninetyFivePercentiles())
                rec["rate"].update({"ci95_low": lo, "ci95_high": hi,
                                    "log10_std": float(b.logStd()),
                                    "uncertainty": "bootstrap, "
                                                   f"{st.bootstrap_n} resamples"})
            except Exception as e:                  # bootstrap is not load-bearing
                rec["rate"]["uncertainty_error"] = f"{type(e).__name__}: {e}"
        else:
            rec["rate"].update({
                "uncertainty": "no productive trajectory in this many trials",
                "upper_bound_per_M_s": _no_success_bound(results, st),
                "note": "the value is Multistrand's floor for 'no success', not a rate"})
        rec["budget"] = suggest_trials(n_f, int(r.nTotal))
    else:
        r = FirstPassageRate(dataset=results)
        times = [float(x.time) for x in results if x.tag == Literals.success]
        rec["counts"] = {"completed": len(times), "total": len(results)}
        rec["rate"] = {"quantity": "k_eff from the mean first passage time",
                       "unit": "/M/s", "value": float(r.kEff(st.join_concentration)),
                       "mean_first_passage_s": (sum(times) / len(times) if times
                                                else None)}
        if times:
            se = (_stdev(times) / math.sqrt(len(times))) if len(times) > 1 else 0.0
            rec["rate"].update({"mfpt_standard_error_s": se,
                                "uncertainty": "standard error of the mean first "
                                               "passage time"})
    rec["trajectories"] = [{"tag": str(x.tag), "time_s": float(x.time),
                            "collision_rate": float(getattr(x, "collision_rate", 0.0))}
                           for x in results]
    if out_dir is not None:
        d = Path(out_dir)
        d.mkdir(parents=True, exist_ok=True)
        (d / f"{label}.json").write_text(json.dumps(rec, indent=2, default=str),
                                         encoding="utf-8")
        rec["record_file"] = str(d / f"{label}.json")
    return rec


def _stdev(xs: list) -> float:
    m = sum(xs) / len(xs)
    return math.sqrt(sum((x - m) ** 2 for x in xs) / (len(xs) - 1))


def _no_success_bound(results, st: RunSettings) -> float | None:
    """With no productive trajectory, the mean collision rate and the trial count give a
    rough one-sided bound: fewer than about 3 successes in N trials at 95 %."""
    rates = [float(getattr(x, "collision_rate", 0.0)) for x in results]
    rates = [r for r in rates if r > 0]
    if not rates or not results:
        return None
    return 3.0 * (sum(rates) / len(rates)) / len(results)


# =============================================================================
# Validation: rate against toehold length
# =============================================================================

def toehold_displacement_reaction(toehold: str, branch: str) -> tuple:
    """The textbook three-way displacement used for validation.

    Incumbent `top` is bound to `bot` over the branch-migration domain; the invader
    carries the same domain plus a toehold that is complementary to the free part of
    `bot`. Success is the invader fully bound; failure is the invader free again.

        top:      5'-branch-3'                 incumbent
        inv:      5'-branch-toehold-3'         invader
        bot:      complement of inv            substrate

    Returns (strands, start, success).
    """
    strands = {"top": branch, "inv": branch + toehold,
               "bot": _revcomp(branch + toehold)}
    t = len(toehold)
    start = [ComplexSpec(("top", "bot"), "(" * len(branch) + "+" + "." * t
                         + ")" * len(branch), name="gate"),
             ComplexSpec(("inv",), "." * len(strands["inv"]), name="invader")]
    success = ComplexSpec(("bot", "inv"), "(" * len(strands["bot"]) + "+"
                          + ")" * len(strands["inv"]), name="displaced")
    return strands, start, success


_COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")


def _revcomp(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


# =============================================================================
# The seesaw fuel-gate leak route
# =============================================================================

def toehold_entry_motif(toehold: str, node: str) -> str:
    """The sequence a strand must contain to invade the gate THROUGH its open toehold.

    The gate's bottom strand is revcomp(t + node + t). Its open toehold is the last
    three bases, and the stretch continuing from it into the incumbent's territory is
    revcomp(t + node). So a strand binds there continuously only if it contains
    `t + node` as a substring: the toehold immediately 5' of the node domain.

    The designed input <upstream t node> does contain it; that is the circuit working.
    The fuel <node t F> does not, because its toehold sits 3' of the node domain. That
    asymmetry is what makes the fuel's invasion a zero-toehold (blunt) reaction, and it
    is why the published fuel-gate leak constant is ~1 /M/s rather than a
    toehold-mediated 1e4-1e6 /M/s.
    """
    return toehold + node


def leak_route_reaction(toehold: str, node: str, bound_right: str,
                        invader_right: str, allow_toehold_entry: bool = False) -> tuple:
    """The fuel-gate leak of one seesaw route, as Multistrand complexes.

    Geometry, identical to oracles.seesaw_leak.SeesawThermo (same strands, same pairs):

        bot        revcomp(t + node + t), 2*len(t) + len(node) nt
        incumbent  <node t bound_right>, paired over node+t, bound_right dangling
        invader    <node t invader_right>, free in solution (the fuel)

        gate       [incumbent, bot]: node+t paired; the bottom's last len(t) bases are
                   the open toehold, which the invader cannot use (see
                   toehold_entry_motif)
        success    the invader has taken the incumbent's place: the complex {bot,
                   invader} exists, which means the incumbent has been released
        failure    the invader is free again

    Success and failure are matched by strand composition (Multistrand's
    dissoc_macrostate), not by exact structure, so no particular displaced structure is
    assumed.

    Raises unless `allow_toehold_entry` if the invader could in fact enter through the
    open toehold, because then the estimate would be a toehold-mediated rate and not
    this leak at all.

    Returns (strands, start, success, failure).
    """
    tl = len(toehold)
    paired = len(node) + tl
    bot = _revcomp(toehold + node + toehold)
    incumbent = node + toehold + bound_right
    invader = node + toehold + invader_right
    motif = toehold_entry_motif(toehold, node)
    if motif in invader and not allow_toehold_entry:
        raise ValueError(
            "this invader contains the toehold-entry motif "
            f"{motif!r}, so it can invade the gate through its open toehold. The "
            "estimate would then be a toehold-mediated displacement rate, not the "
            "zero-toehold leak this route is supposed to describe. Pass "
            "allow_toehold_entry=True only if that is deliberately what you want.")
    strands = {"incumbent": incumbent, "bot": bot, "invader": invader}
    start = [ComplexSpec(("incumbent", "bot"),
                         "(" * paired + "." * len(bound_right) + "+"
                         + ")" * paired + "." * tl, name="gate_output"),
             ComplexSpec(("invader",), "." * len(invader), name="fuel")]
    success = ComplexSpec(("invader", "bot"),
                          "(" * paired + "." * len(invader_right) + "+"
                          + ")" * paired + "." * tl, name="gate_fuel")
    failure = ComplexSpec(("invader",), "." * len(invader), name="fuel_free")
    return strands, start, success, failure


def suggest_trials(successes: int, trials: int, target_successes: int = 25,
                   seconds_per_trial: float = 0.022) -> dict:
    """From a probe run, the budget a usable estimate would need.

    A rate from a handful of successful trajectories is not a measurement; this is the
    arithmetic that says how far away one is. With no success at all, the estimate is a
    one-sided statement about the trial count, not an extrapolation.
    """
    out: dict = {"probe_successes": successes, "probe_trials": trials,
                 "target_successes": target_successes}
    if successes == 0:
        out.update({
            "success_rate_upper_95": 3.0 / trials,
            "trials_needed_at_least": int(target_successes * trials / 3.0),
            "note": "no success in the probe: the rate per collision is below about "
                    f"{3.0 / trials:.2g}, and a usable estimate needs at least "
                    f"{int(target_successes * trials / 3.0):,} trials -- possibly far "
                    "more. Decide the budget before launching, not after."})
    else:
        p = successes / trials
        need = int(math.ceil(target_successes / p))
        out.update({"success_rate": p, "trials_needed": need,
                    "estimated_hours_1_thread": need * seconds_per_trial / 3600.0,
                    "estimated_hours_10_threads": need * seconds_per_trial / 36000.0,
                    "relative_error_now": 1.0 / math.sqrt(successes)})
    return out


def toehold_length_scan(lengths=(0, 1, 2, 3, 4, 5, 6, 7),
                        toehold: str = "TCTCCATGTC",
                        branch: str = "CATTCCTACATTTCA",
                        settings: RunSettings | None = None,
                        out_dir: Path | str | None = None,
                        verbose: bool = True) -> dict:
    """Rate of toehold-mediated displacement against toehold length.

    The published behaviour (Zhang & Winfree 2009, JACS 131:17303) is a rise of several
    orders of magnitude from 0 to about 6 nt, then a plateau around 1e6-1e7 /M/s. This
    is the check that the wrapper is wired up correctly, run before any leak use.

    The toehold of length L is the first L nucleotides of `toehold`.
    """
    st = settings or RunSettings()
    rows = []
    for L in lengths:
        strands, start, success = toehold_displacement_reaction(toehold[:L], branch)
        label = f"toehold_{L:02d}nt"
        rec = rate_estimate(strands, start, success, settings=st, out_dir=out_dir,
                            label=label, verbose=verbose)
        rows.append({"toehold_nt": L, "toehold": toehold[:L],
                     "k1_per_M_s": rec["rate"]["value"],
                     "ci95": [rec["rate"].get("ci95_low"), rec["rate"].get("ci95_high")],
                     "forward": rec["counts"].get("forward"),
                     "total": rec["counts"].get("total", rec["counts"].get("completed")),
                     "upper_bound_per_M_s": rec["rate"].get("upper_bound_per_M_s"),
                     "seconds": rec["seconds"]})
        if verbose:
            r = rows[-1]
            ci = ("" if r["ci95"][0] is None
                  else f"  CI [{r['ci95'][0]:.3g}, {r['ci95'][1]:.3g}]")
            print(f"  toehold {L:2d} nt  k1 = {r['k1_per_M_s']:.3g} /M/s{ci}"
                  f"   {r['forward']}/{r['total']} productive   {r['seconds']:.1f} s")
    with_rate = [r for r in rows if r["forward"]]
    out = {"rows": rows, "settings": st.describe(), "branch": branch,
           "expectation": "rises by orders of magnitude from 0 to about 6 nt, then "
                          "plateaus around 1e6-1e7 /M/s (Zhang & Winfree 2009)",
           "span_decades": (math.log10(max(r["k1_per_M_s"] for r in with_rate)
                                       / min(r["k1_per_M_s"] for r in with_rate))
                            if len(with_rate) > 1 else None)}
    if out_dir is not None:
        d = Path(out_dir)
        d.mkdir(parents=True, exist_ok=True)
        (d / "toehold_scan.json").write_text(json.dumps(out, indent=2, default=str),
                                             encoding="utf-8")
        out["record_file"] = str(d / "toehold_scan.json")
    return out


# =============================================================================
# CLI: validation only
# =============================================================================

def main(argv=None) -> int:
    import argparse
    p = argparse.ArgumentParser(
        description="Multistrand wrapper for suasor: validation of the kinetic check. "
                    "Runs the toehold-length scan, whose answer is known.")
    p.add_argument("--lengths", default="0,1,2,3,4,5,6,7")
    p.add_argument("--trials", type=int, default=1000)
    p.add_argument("--mode", default="first_step", choices=MODES)
    p.add_argument("--rate-model", default="DNA23Metropolis", choices=RATE_MODELS)
    p.add_argument("--temperature", type=float, default=TEMPERATURE_C)
    p.add_argument("--seed", type=int, default=12345)
    p.add_argument("--sim-time", type=float, default=1.0)
    p.add_argument("--out", default=None, help="directory for the JSON records")
    a = p.parse_args(argv)
    if not available():
        require()
    st = RunSettings(mode=a.mode, rate_model=a.rate_model, trials=a.trials,
                     seed=a.seed, temperature_c=a.temperature,
                     simulation_time=a.sim_time)
    print(f"Multistrand {version()}  {st.rate_model}  {st.mode}  "
          f"{st.trials} trials/point  {st.temperature_c:g} C  "
          f"{st.sodium:g} M Na+  {st.magnesium * 1000:g} mM Mg2+")
    for w in st.warnings():
        print(f"  WARNING: {w}")
    out = toehold_length_scan(lengths=[int(x) for x in a.lengths.split(",")],
                              settings=st, out_dir=a.out)
    span = out["span_decades"]
    print(f"\n  span over the lengths with a measurable rate: "
          f"{span:.2f} decades" if span else "\n  no span (too few successes)")
    print(f"  expectation: {out['expectation']}")
    if a.out:
        print(f"  records -> {out['record_file']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
