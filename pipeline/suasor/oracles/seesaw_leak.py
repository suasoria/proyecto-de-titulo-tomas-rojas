"""Oracle plugin #2 - leak reduction on the seesaw AND gate, without breaking its logic.

Problem
-------
Take a working seesaw AND design (the published one, or a parameter set found by
oracles.seesaw_and) and change its design decisions so that it releases less output
when no input is present, while it still computes AND with at least the noise margin it
started with.

What a candidate is
-------------------
The design decisions, not the kinetics:

  toe                 the 3-nt core of the universal toehold (string over A, C, T)
  X5 X9 X22 X23 X48   the 15-nt recognition domains of the circuit's wires (strings
                      over A, C, T with the two-nucleotide clamps held fixed)
  c_*                 the concentrations of the gate, threshold, fuel and reporter
                      complexes (nM), the same five knobs the first oracle tunes

Which of the three groups is searched is chosen with `tune=`. No rate constant is a
knob. In particular the leak rate constant is not one: a search allowed to set it would
reduce leak by lowering a number (technical_decisions.md, Decision 2).

What an evaluation computes
---------------------------
1. Design criteria. Every sequence the search core hands over already satisfies the
   criteria of DesignCriteria (the core draws and mutates strings through predicates
   this module supplies); the evaluation re-checks and records them.

2. Sequence -> energies, with NUPACK 4.0.2 (suasor.thermo), at the circuit temperature:
     dG_toe   binding free energy of the toehold, incoming signal on gate
     dG_thr   binding free energy of the extended threshold toehold
     access   probability that the toehold of each free signal strand is unpaired
              (joint probability, adaptive suboptimal enumeration, see suasor.thermo)
     leak conductance of each leak route, from the free energies of the intermediate
              states of zero-toehold displacement entered from either end of the helix

3. Energies -> rate constants. PROVISIONAL mapping, anchored on the reference design
   so that the reference sequences reproduce the reference rate constants exactly:
     k_unbind    = k_unbind_ref    * exp(+(dG_toe - dG_toe_ref) / RT)
     k_bind      = k_bind_ref      * access / access_ref
     k_threshold = k_threshold_ref * min(1, exp(-(dG_thr - dG_thr_ref) / RT))
     k_leak      = k_leak_ref      * conductance / conductance_ref
   See MAPPING NOTES below for what each line assumes.

4. Kinetics. The network ClassicDSD compiles from dsd.dna, with these rate constants
   and the candidate's concentrations, plus one reversible leak reaction per route
   (gate:output + fuel <-> gate:fuel + output, rate k_leak both ways, the fuel-gate
   leak of Qian & Winfree 2011). Five simulations: the four truth-table cases and a
   BLANK case with both inputs at zero.

5. Score and verdict.
     leak_nM     reporter signal at the end of the blank case: output released with no
                 input present, which is the definition of leak
     margins     the first oracle's signed noise margins on the four truth-table cases
     feasible    the truth table is met AND each case keeps at least its margin
                 floor (default: 90 % of the reference design's margin in that case,
                 so the ON level is protected as well as the OFF levels)
     score       feasible:    log10(leak_ref / leak) + tie_weight * min(worst margin, 1)
                 infeasible:  -100 - 10 * (total margin shortfall below the floor)
     solved      feasible AND leak <= target_ratio * leak_ref

   The problem is posed as constrained, not multi-objective: function is a constraint
   with a continuous penalty so the search can find its way back into the feasible
   region, and leak is the only objective inside it. An infeasible candidate always
   scores below every feasible one.

MAPPING NOTES (read before trusting a number)
---------------------------------------------
* k_unbind: toehold dissociation is taken to scale with exp(dG/RT) of the toehold
  duplex, the standard two-state assumption (Zhang & Winfree 2009).
* k_threshold: the published value is the maximum hybridisation rate, so a stronger
  extended toehold cannot make it faster (the min(1, ...)); a weaker one slows it
  exponentially.
* k_leak: zero-toehold displacement is modelled as a one-dimensional walk over the
  states "invader has k base pairs, incumbent has lost k", entered from the left or the
  right end of the helix. The rate of such a walk is a series of resistances,
  k^-1 ~ sum_k exp(B_k / RT), and the two ends add as parallel paths. B_k is the
  NUPACK free energy of the top of step k: the structure in which the incumbent's
  next pair is already open and the invader's has not formed (kinetic_model="barrier",
  the default), or simply the higher of the two states the step joins
  (kinetic_model="plateau"). Only the RATIO to the reference design is used, so the
  attempt frequency cancels. How far sequence moves k_leak under the NUPACK energies,
  and how closely the two variants agree, is to be re-measured (see the Phase 3 report
  of the NUPACK migration). This is an equilibrium-energy surrogate for a kinetic
  quantity. Nothing here has yet been checked against a base-pair-level kinetic
  simulation; Multistrand is reserved for finalists and is never called from this
  oracle. A ranking produced by this oracle is a ranking of opportunity for leak under
  this model, not a measured leak rate.
* The reference k_leak is the published constant, fitted over one sequence set. Using
  it as the anchor assumes that constant describes the reference sequences of THIS gate.

Simulation backend
------------------
backend="python" (default here) integrates in-process with suasor.massaction, so a
search needs neither Wolfram nor a licence. backend="wolfram" runs every evaluation
through Layer 1 exactly as the first oracle does. confirm() re-runs one candidate
through whichever of Layer 1 and Layer 2 is installed.
"""
from __future__ import annotations

import json
import math
import re
from dataclasses import dataclass, replace
from pathlib import Path

from .. import config, thermo
from ..runners import _out_value, classify, run_dsd
from ..search import Candidate, Eval, Param, ParamSpace, SeqParam
from .seesaw_and import (CONC_ALIASES, CONC_BOUNDS, DEFAULT_CONC_BOUNDS, RATE_ALIASES,
                         SeesawAndOracle, _species_in)


# =============================================================================
# Sequence design criteria (Qian & Winfree 2011; Seminario, Appendix A)
# =============================================================================

def longest_common_run(a: str, b: str) -> int:
    """Length of the longest substring shared by a and b (any offset)."""
    best = 0
    prev = [0] * (len(b) + 1)
    for i in range(1, len(a) + 1):
        cur = [0] * (len(b) + 1)
        for j in range(1, len(b) + 1):
            if a[i - 1] == b[j - 1]:
                cur[j] = prev[j - 1] + 1
                if cur[j] > best:
                    best = cur[j]
        prev = cur
    return best


def _max_run(seq: str, ch: str) -> int:
    return max((len(m.group(0)) for m in re.finditer(re.escape(ch) + "+", seq)), default=0)

def _max_periodic(seq: str, max_period: int = 4) -> int:
    """Longest stretch of `seq` that repeats with a period of at most
    `max_period`. A perfect (CA)n repeat of length L scores L."""
    best = 0
    for p in range(1, max_period + 1):
        run = p
        for i in range(p, len(seq)):
            run = run + 1 if seq[i] == seq[i - p] else p
            best = max(best, run)
    return best

@dataclass(frozen=True)
class DesignCriteria:
    """The domain-level sequence criteria, as numbers.

    alphabet          three-letter code for top strands
    max_run_at        longest allowed run of A, and of T
    max_run_c         longest allowed run of C
    c_min, c_max      allowed C fraction of a recognition domain
    min_pair_diff     minimum fraction of positions at which two domains differ
    max_common_run    longest substring two domains may share, in nucleotides
    max_periodic: int = 8              # longest stretch repeating with period <= 4
    """
    alphabet: str = "ACT"
    max_run_at: int = 4
    max_run_c: int = 3
    c_min: float = 0.30
    c_max: float = 0.70
    min_pair_diff: float = 0.30
    max_common_run: int = 5            # 35 % of a 15-nt domain, rounded down
    max_periodic: int = 8              # longest stretch repeating with period <= 4
    notes: tuple = ()

    def domain_violations(self, seq: str) -> list[str]:
        v = []
        if set(seq) - set(self.alphabet):
            v.append(f"symbols outside {self.alphabet}")
        if _max_run(seq, "A") > self.max_run_at:
            v.append(f"run of A > {self.max_run_at}")
        if _max_run(seq, "T") > self.max_run_at:
            v.append(f"run of T > {self.max_run_at}")
        if _max_run(seq, "C") > self.max_run_c:
            v.append(f"run of C > {self.max_run_c}")
        cf = seq.count("C") / len(seq)
        if not (self.c_min - 1e-9 <= cf <= self.c_max + 1e-9):
            v.append(f"C fraction {cf:.2f} outside [{self.c_min:.2f}, {self.c_max:.2f}]")
        per = _max_periodic(seq)
        if per > self.max_periodic:
            v.append(f"periodic stretch of {per} nt (> {self.max_periodic})")
        return v

    def domain_ok(self, seq: str) -> bool:
        return not self.domain_violations(seq)

    def pair_violations(self, a: str, b: str) -> list[str]:
        v = []
        diff = sum(x != y for x, y in zip(a, b)) / len(a)
        if diff < self.min_pair_diff - 1e-9:
            v.append(f"only {diff:.2f} of positions differ (< {self.min_pair_diff:.2f})")
        run = longest_common_run(a, b)
        if run > self.max_common_run:
            v.append(f"common run of {run} nt (> {self.max_common_run})")
        return v

    def set_violations(self, domains: dict[str, str]) -> list[str]:
        out = []
        names = sorted(domains)
        for nm in names:
            out += [f"{nm}: {x}" for x in self.domain_violations(domains[nm])]
        for i, a in enumerate(names):
            for b in names[i + 1:]:
                out += [f"{a}/{b}: {x}" for x in self.pair_violations(domains[a], domains[b])]
        return out

    def set_ok(self, domains: dict[str, str]) -> bool:
        return not self.set_violations(domains)

    def relaxed_to(self, domains: dict[str, str]) -> "DesignCriteria":
        """These criteria, loosened just enough that `domains` satisfies them.

        The published sequence set does not meet the criteria as literally stated (two
        of its wires differ at 27 % of positions, two share a 6-nt run). A search that
        starts from that set needs a space that contains it, so each bound the
        reference breaks is moved to the reference's own worst value and the change is
        recorded in `notes`. Bounds the reference meets are left as stated.
        """
        names = sorted(domains)
        c = self
        notes = []
        run_a = max(max(_max_run(domains[n], "A"), _max_run(domains[n], "T")) for n in names)
        run_c = max(_max_run(domains[n], "C") for n in names)
        cfs = [domains[n].count("C") / len(domains[n]) for n in names]
        diffs = [sum(x != y for x, y in zip(domains[a], domains[b])) / len(domains[a])
                 for i, a in enumerate(names) for b in names[i + 1:]]
        runs = [longest_common_run(domains[a], domains[b])
                for i, a in enumerate(names) for b in names[i + 1:]]
        pers = max(_max_periodic(domains[n]) for n in names)
        if run_a > c.max_run_at:
            notes.append(f"max_run_at {c.max_run_at} -> {run_a}")
            c = replace(c, max_run_at=run_a)
        if run_c > c.max_run_c:
            notes.append(f"max_run_c {c.max_run_c} -> {run_c}")
            c = replace(c, max_run_c=run_c)
        if min(cfs) < c.c_min:
            notes.append(f"c_min {c.c_min:.2f} -> {min(cfs):.2f}")
            c = replace(c, c_min=min(cfs))
        if max(cfs) > c.c_max:
            notes.append(f"c_max {c.c_max:.2f} -> {max(cfs):.2f}")
            c = replace(c, c_max=max(cfs))
        if diffs and min(diffs) < c.min_pair_diff:
            notes.append(f"min_pair_diff {c.min_pair_diff:.2f} -> {min(diffs):.2f}")
            c = replace(c, min_pair_diff=min(diffs))
        if runs and max(runs) > c.max_common_run:
            notes.append(f"max_common_run {c.max_common_run} -> {max(runs)}")
            c = replace(c, max_common_run=max(runs))
        if pers > c.max_periodic:
            notes.append(f"max_periodic {c.max_periodic} -> {pers}")
            c = replace(c, max_periodic=pers)
        return replace(c, notes=self.notes + tuple(notes))


# =============================================================================
# The sequence-level model of one seesaw design
# =============================================================================

@dataclass(frozen=True)
class Design:
    """Toehold core plus the wires' recognition domains, all 5'->3' top-strand
    sequences. Hashable, so thermodynamic results can be cached per design."""
    toe: str
    wires: tuple            # tuple of (wire name, sequence), sorted by name

    def wire(self, name: str) -> str:
        return dict(self.wires)[name]

    def signal(self, left: str, right: str) -> str:
        """The signal strand <left t right>."""
        return self.wire(left) + self.toe + self.wire(right)


class SeesawThermo:
    """Sequence -> energies for a seesaw design, through suasor.thermo.Thermo.

    Geometry used throughout. A gate for node N holding the signal <N t R> is the
    bottom strand revcomp(t N t) with the top strand paired over N and the right t;
    the left t* is the open toehold. `template` below is t N t read 5'->3' along the
    top, so template position p pairs with bottom position len-1-p.
    """

    def __init__(self, model: dict, temperature_c: float | None = None,
                 kinetic_model: str = "barrier"):
        if kinetic_model not in ("barrier", "plateau"):
            raise ValueError(f"kinetic_model must be 'barrier' or 'plateau', "
                             f"got {kinetic_model!r}")
        self.kinetic_model = kinetic_model
        self.model = model
        self.th = thermo.Thermo(temperature_c if temperature_c is not None
                                else float(model.get("temperature_c", 20.0)))
        self.RT = self.th.RT
        self._cache: dict = {}

    # -- single quantities ---------------------------------------------------

    def toehold_dg(self, d: Design, incoming_left: str, node: str, bound_right: str) -> float:
        """Free energy gained when the incoming signal <incoming_left t node> pairs its
        toehold with the open toehold of the gate for `node` (bound signal untouched)."""
        tl = len(d.toe)
        tmpl = d.toe + d.wire(node) + d.toe
        n = len(tmpl)
        bot = thermo.revcomp(tmpl)
        bound = d.signal(node, bound_right)
        inc = d.signal(incoming_left, node)
        base = [((0, p - tl), (1, n - 1 - p)) for p in range(tl, n)]
        e0 = self.th.eval_pairs([bound, bot], base)
        off = len(d.wire(incoming_left))
        e1 = self.th.eval_pairs([bound, bot, inc],
                                base + [((1, n - 1 - p), (2, off + p)) for p in range(tl)])
        return e1 - e0

    def threshold_dg(self, d: Design) -> float:
        """Free energy gained when <incoming_left t node> pairs with the extended
        toehold of the threshold complex (last `extension_nt` of incoming_left, plus t)."""
        m = self.model["threshold"]
        ext = int(m.get("extension_nt", 4))
        left, node = d.wire(m["incoming_left"]), d.wire(m["node"])
        tl = len(d.toe)
        tmpl = left[-ext:] + d.toe + node
        n = len(tmpl)
        bot = thermo.revcomp(tmpl)
        inc = left + d.toe + node
        h = ext + tl
        base = [((0, p - h), (1, n - 1 - p)) for p in range(h, n)]
        e0 = self.th.eval_pairs([node, bot], base)
        off = len(left) - ext
        e1 = self.th.eval_pairs([node, bot, inc],
                                base + [((1, n - 1 - p), (2, off + p)) for p in range(h)])
        return e1 - e0

    def accessibility(self, d: Design) -> float:
        """Smallest probability, over the circuit's free signal strands, that the
        toehold of the strand is unpaired at equilibrium (joint probability,
        suasor.thermo.Thermo.prob_unpaired)."""
        lo = None
        for left, right in self.model["signal_strands"]:
            s = d.signal(left, right)
            a = len(d.wire(left))
            p = self.th.prob_unpaired(s, a, a + len(d.toe))
            lo = p if lo is None else min(lo, p)
        return lo if lo is not None else 1.0

    def leak_landscape(self, d: Design, route: dict) -> dict:
        """Free energies along zero-toehold displacement for one route (kcal/mol,
        relative to the intact gate with the invader free).

        The invader <node t invader_right> shares node+t with the bound signal
        <node t bound_right>, m base pairs in all. Entered from one end of the helix:

          state k     (k = 1..m-1)  invader holds k base pairs, incumbent has lost k
          barrier k   (k = 0..m-1)  incumbent has lost k+1, invader still holds k: the
                                    incumbent's next pair is open and the invader's has
                                    not formed yet. This is the top of step k -> k+1,
                                    and barrier 0 is the fraying that lets the invader
                                    nucleate.

        Returned as {"left": {"states": [...], "barriers": [...]}, "right": {...}}.
        """
        tl = len(d.toe)
        node = d.wire(route["node"])
        tmpl = d.toe + node + d.toe
        n = len(tmpl)
        m = n - tl                                  # paired positions: tl .. n-1
        bot = thermo.revcomp(tmpl)
        bound = d.signal(route["node"], route["bound_right"])
        inv = d.signal(route["node"], route["invader_right"])
        e0 = self.th.eval_pairs([bound, bot],
                                [((0, p - tl), (1, n - 1 - p)) for p in range(tl, n)])

        def left(k_inv: int, k_lost: int) -> float:
            pairs = [((0, p - tl), (1, n - 1 - p)) for p in range(tl + k_lost, n)]
            pairs += [((1, n - 1 - p), (2, p - tl)) for p in range(tl, tl + k_inv)]
            return self.th.eval_pairs([bound, bot, inv], pairs) - e0

        def right(k_inv: int, k_lost: int) -> float:
            pairs = [((0, p - tl), (1, n - 1 - p)) for p in range(n - k_inv, n)]
            pairs += [((1, n - 1 - p), (2, p - tl)) for p in range(tl, n - k_lost)]
            return self.th.eval_pairs([inv, bot, bound], pairs) - e0

        out = {}
        for name, fn in (("left", left), ("right", right)):
            out[name] = {"states": [fn(k, k) for k in range(1, m)],
                         "barriers": [fn(k, k + 1) for k in range(0, m)]}
        return out

    def leak_conductance(self, d: Design, route: dict) -> float:
        """Relative rate of zero-toehold displacement along one route (dimensionless).

        Each end of the helix is a series of resistances, one per step of the walk, and
        the two ends are parallel paths:

            conductance = sum_ends 1 / sum_k exp(B_k / RT)

        kinetic_model "barrier" (default): B_k is the free energy of barrier k, so a
        step through a strongly stacked pair is slower than one through a weak pair.
        kinetic_model "plateau": B_k = max(G_k, G_k+1) over the states only (Metropolis
        steps), which ignores the opening cost and is nearly sequence-independent.
        See the module docstring, MAPPING NOTES.
        """
        ls = self.leak_landscape(d, route)
        total = 0.0
        for end in ("left", "right"):
            if self.kinetic_model == "plateau":
                g = ls[end]["states"] + [0.0]
                tops = [max(g[i], g[i + 1]) for i in range(len(g) - 1)]
            else:
                tops = ls[end]["barriers"]
            total += 1.0 / sum(math.exp(b / self.RT) for b in tops)
        return total

    # -- everything for one design, cached -----------------------------------

    def quantities(self, d: Design) -> dict:
        q = self._cache.get(d)
        if q is None:
            ctx = self.model["toehold_contexts"]
            toes = [self.toehold_dg(d, c["incoming_left"], c["node"], c["bound_right"])
                    for c in ctx]
            q = {"dG_toe": sum(toes) / len(toes),
                 "dG_thr": self.threshold_dg(d),
                 "access": self.accessibility(d),
                 "leak": {r["name"]: self.leak_conductance(d, r)
                          for r in self.model["leak_routes"]}}
            if len(self._cache) > 50_000:
                self._cache.clear()
            self._cache[d] = q
        return q


# =============================================================================
# Finding the leak reaction in the compiled network
# =============================================================================

def find_fuel_gate_leak(reactions: list[dict], gate: str, invader: str) -> dict:
    """Locate, in a compiled seesaw network, the species of the fuel-gate leak
    reaction  gate + invader <-> gate_invader + released.

    ClassicDSD names intermediate species sp<N>, and the numbers change with the
    program, so the species are found from the shape of the catalytic cycle instead of
    being written down:

        gate + W   <->  I1  <->  X + released        (W: the signal that opens the gate)
        X + invader <-> I2  <->  gate_invader + W    (the fuel frees W again)

    The leak reaction is the net of that cycle without W. Raises if the cycle is not
    there, which means the declared gate/invader pair is not a catalytic gate.
    """
    rev = [(frozenset(_species_in(r["lhs"])), frozenset(_species_in(r["rhs"])))
           for r in reactions if r["kind"] == "revrxn"]
    both = rev + [(b, a) for a, b in rev]

    def step(lhs: frozenset) -> list[frozenset]:
        return [b for a, b in both if a == lhs]

    found = []
    for a, i1 in both:
        if gate not in a or len(a) != 2 or len(i1) != 1:
            continue
        (w,) = a - {gate}
        for prod in step(i1):
            if len(prod) != 2 or prod == a:
                continue
            for x in prod:
                (released,) = prod - {x}
                for i2 in step(frozenset({x, invader})):
                    if len(i2) != 1:
                        continue
                    for prod2 in step(i2):
                        if len(prod2) == 2 and w in prod2 and prod2 != frozenset({x, invader}):
                            (gi,) = prod2 - {w}
                            found.append({"gate": gate, "invader": invader,
                                          "gate_invader": gi, "released": released,
                                          "opened_by": w})
    uniq = {json.dumps(f, sort_keys=True) for f in found}
    if len(uniq) != 1:
        raise RuntimeError(f"expected exactly one catalytic cycle for gate {gate!r} and "
                           f"invader {invader!r} in the compiled network, found {len(uniq)}")
    return json.loads(uniq.pop())


# =============================================================================
# The oracle
# =============================================================================

_DOM = re.compile(r"^dom\s+(\w+)\s*=\s*\{seq\s*=\s*([ACGT]+)", re.M)


class SeesawLeakOracle(SeesawAndOracle):
    """See module docstring. Satisfies suasor.search.Oracle."""

    name = "seesaw_and/leak"

    def __init__(self, circuit: str = "seesaw_and", work_dir: Path | None = None,
                 tune: tuple = ("sequences", "toehold", "concentrations"),
                 reference: Candidate | None = None,
                 margin_keep: float = 0.9, margin_floor: float | None = None,
                 target_ratio: float = 0.5, k_leak_ref: float | None = None,
                 criteria: DesignCriteria | None = None, kinetic_model: str = "barrier",
                 tie_weight: float = 0.05, margin_cap: float = 1.0,
                 fail_score: float = -1000.0, keep_all_evals: bool = False,
                 backend: str = "python", compiled_text: dict | None = None,
                 rtol: float = 1e-5, atol: float = 1e-8):
        """tune          which design decisions the search may change; any subset of
                         ("sequences", "toehold", "concentrations")
        reference     a first-oracle candidate (three rate constants, five
                      concentrations) describing the gate to improve. Default: the
                      published parameters. Its rate constants are attributed to the
                      published sequences; its concentrations are the starting ones.
        margin_keep   feasibility floor of each truth-table case, as a fraction of the
                      reference design's margin IN THAT CASE (ignored if margin_floor
                      is given)
        margin_floor  one absolute floor in band widths, applied to every case
        kinetic_model "barrier" or "plateau": how the leak landscape becomes a rate,
                      see SeesawThermo.leak_conductance
        target_ratio  `solved` requires leak <= target_ratio * reference leak
        k_leak_ref    leak rate constant of the reference design, /nM/s. Default: the
                      value in the circuit's leak_model.json
        """
        bad = set(tune) - {"sequences", "toehold", "concentrations"}
        if bad or not tune:
            raise ValueError(f"tune must be a non-empty subset of sequences/toehold/"
                             f"concentrations, got {tune!r}")
        self.tune = tuple(tune)
        self._reference_in = dict(reference) if reference else None
        self._criteria_in = criteria or DesignCriteria()
        self.margin_keep = margin_keep
        self.target_ratio = target_ratio
        self._k_leak_ref_in = k_leak_ref
        self._floor_in = margin_floor
        self.kinetic_model = kinetic_model
        super().__init__(circuit=circuit, work_dir=work_dir, tie_weight=tie_weight,
                         margin_cap=margin_cap, fail_score=fail_score,
                         keep_all_evals=keep_all_evals, backend=backend,
                         compiled_text=compiled_text, rtol=rtol, atol=atol)
        # reference design: evaluated once, it defines leak_ref and the margin floors
        self.margin_floors: list[float] | None = None
        self.leak_ref = None
        ref_ev = self.evaluate(self.reference_candidate(), label="reference")
        if not ref_ev.detail.get("table_ok"):
            raise RuntimeError("the reference design does not satisfy the truth table "
                               f"with leak in the model: {ref_ev.detail.get('cases')}")
        self.reference_eval = ref_ev
        self.leak_ref = ref_ev.detail["leak_nM"]
        self.margin_ref = ref_ev.detail["min_margin"]
        ref_margins = [r["margin"] for r in ref_ev.detail["cases"]]
        if self._floor_in is not None:
            self.margin_floors = [float(self._floor_in)] * len(ref_margins)
        else:
            # one floor per case: each case keeps margin_keep of ITS OWN reference
            # margin, so the ON level cannot be traded away just because the ON case
            # started with far more margin than the OFF cases
            self.margin_floors = [self.margin_keep * m for m in ref_margins]
        self.n_evals = 0
        # re-score the reference now that the floor and leak_ref exist
        self.reference_eval = self.evaluate(self.reference_candidate(), label="reference")
        self.n_evals = 0

    # -- setup ---------------------------------------------------------------

    def _build_space(self) -> None:
        """Runs at the end of SeesawAndOracle.__init__, after the network is compiled."""
        super()._build_space()            # the first oracle's knobs: rate/conc maps, stock
        self.rate_role = {lit: RATE_ALIASES[lit][0] for lit in self.rate_knob
                          if lit in RATE_ALIASES}
        missing = [lit for lit in self.rate_knob if lit not in RATE_ALIASES]
        if missing:
            raise RuntimeError(f"compiled rate literal(s) {missing} have no known "
                               f"physical role; the leak oracle cannot derive them "
                               f"from sequence")
        self.ref_params: Candidate = dict(self.stock)
        if self._reference_in:
            unknown = set(self._reference_in) - set(self.stock)
            if unknown:
                raise ValueError(f"reference has unknown knob(s) {sorted(unknown)}")
            self.ref_params.update(self._reference_in)

        # sequences
        self.model = json.loads((self.circuit_dir / "leak_model.json")
                                .read_text(encoding="utf-8"))
        dna = (self.circuit_dir / "dsd.dna").read_text(encoding="utf-8")
        dom = dict(_DOM.findall(dna))
        self.toe_ref = dom[self.model["toehold_domain"]]
        self.wire_domains = {w: tuple(parts) for w, parts in self.model["wires"].items()}
        self.wires_ref = {w: "".join(dom[p] for p in parts)
                          for w, parts in self.wire_domains.items()}
        self.searchable = list(self.model["searchable_wires"])
        self.k_leak_ref = (self._k_leak_ref_in if self._k_leak_ref_in is not None
                           else float(self.model["k_leak_ref_per_nM_s"]))

        ref_domains = {w: self.wires_ref[w] for w in self.searchable}
        self.criteria = self._criteria_in.relaxed_to(ref_domains)

        # leak routes: species found from the compiled network, not hard-coded
        self.routes = []
        for r in self.model["leak_routes"]:
            sp = find_fuel_gate_leak(self.reactions, r["gate_species"], r["invader_species"])
            self.routes.append({**r, "species": sp})

        # thermodynamics of the reference design
        self.seq_thermo = SeesawThermo(self.model, kinetic_model=self.kinetic_model)
        self.RT = self.seq_thermo.RT
        self.design_ref = self._design({})
        self.q_ref = self.seq_thermo.quantities(self.design_ref)

        # the search space
        params: list = []
        clamp5 = self.model["clamp"]["five_prime"]
        clamp3 = self.model["clamp"]["three_prime"]
        if "toehold" in self.tune:
            params.append(SeqParam("toe", len(self.toe_ref), self.criteria.alphabet))
        if "sequences" in self.tune:
            for w in self.searchable:
                L = len(self.wires_ref[w])
                fixed = tuple([(i, ch) for i, ch in enumerate(clamp5)]
                              + [(L - len(clamp3) + i, ch) for i, ch in enumerate(clamp3)])
                params.append(SeqParam(w, L, self.criteria.alphabet, fixed=fixed,
                                       valid=self.criteria.domain_ok))
        if "concentrations" in self.tune:
            for sp in sorted(self.fixed_concs):
                alias, unit = CONC_ALIASES.get(sp, (f"c_{sp}", "nM"))
                low, high = CONC_BOUNDS.get(alias, DEFAULT_CONC_BOUNDS)
                val = self.ref_params[alias]
                params.append(Param(alias, min(low, val), max(high, val), unit=unit))
        self.space = ParamSpace(params, constraint=self._space_constraint)

    def _space_constraint(self, c: Candidate) -> bool:
        """Cross-domain criteria: the conditions that involve two wires at once."""
        if "sequences" not in self.tune:
            return True
        doms = {w: c[w] for w in self.searchable}
        names = sorted(doms)
        for i, a in enumerate(names):
            for b in names[i + 1:]:
                if self.criteria.pair_violations(doms[a], doms[b]):
                    return False
        return True

    # -- candidates ----------------------------------------------------------

    def reference_candidate(self) -> Candidate:
        """The reference design expressed in this oracle's space: published sequences,
        reference concentrations. A legitimate search start here, unlike in the first
        oracle: it does not satisfy this oracle (its leak is, by definition, not below
        target_ratio of itself)."""
        c: Candidate = {}
        for p in self.space.params:
            if p.name == "toe":
                c["toe"] = self.toe_ref
            elif p.name in self.wires_ref:
                c[p.name] = self.wires_ref[p.name]
            else:
                c[p.name] = self.ref_params[p.name]
        return c

    def _design(self, c: Candidate) -> Design:
        wires = dict(self.wires_ref)
        for w in self.searchable:
            if w in c:
                wires[w] = c[w]
        return Design(toe=c.get("toe", self.toe_ref), wires=tuple(sorted(wires.items())))

    def derive(self, c: Candidate) -> dict:
        """Sequence-derived quantities and the rate constants they imply."""
        d = self._design(c)
        q = self.seq_thermo.quantities(d)
        ref, RT = self.q_ref, self.RT
        acc = q["access"] / ref["access"] if ref["access"] > 0 else 1.0
        rates = {
            "k_toehold_unbind": self.ref_params["k_toehold_unbind"]
            * math.exp((q["dG_toe"] - ref["dG_toe"]) / RT),
            "k_toehold_bind": self.ref_params["k_toehold_bind"] * acc,
            "k_threshold": self.ref_params["k_threshold"]
            * min(1.0, math.exp(-(q["dG_thr"] - ref["dG_thr"]) / RT)),
        }
        k_leak = {nm: self.k_leak_ref * q["leak"][nm] / ref["leak"][nm] for nm in q["leak"]}
        return {"design": d, "dG_toe": q["dG_toe"], "dG_thr": q["dG_thr"],
                "access": q["access"], "rates": rates, "k_leak": k_leak,
                "leak_conductance_ratio": {nm: q["leak"][nm] / ref["leak"][nm]
                                           for nm in q["leak"]}}

    # -- hooks of SeesawAndOracle ---------------------------------------------

    def rate_value(self, cand: Candidate, literal: str) -> float:
        return self.derive(cand)["rates"][self.rate_role[literal]]

    def conc_value(self, cand: Candidate, species: str) -> float:
        alias = self.conc_knob[species]
        return cand[alias] if alias in cand else self.ref_params[alias]

    def extra_reactions(self, cand: Candidate) -> list[dict]:
        if getattr(self, "_leak_off", False):       # confirm(): designed network only
            return []
        k = self.derive(cand)["k_leak"]
        out = []
        for r in self.routes:
            sp = r["species"]
            out.append({"kind": "revrxn",
                        "lhs": f"{sp['gate']} + {sp['invader']}",
                        "rhs": f"{sp['gate_invader']} + {sp['released']}",
                        "kf": k[r["name"]], "kr": k[r["name"]]})
        return out

    def sim_cases(self) -> list[dict]:
        cases = super().sim_cases()
        cases.append({"name": "blank", "expect": 0,
                      "inputs": {sp: 0 for sp in self.input_species}})
        return cases

    # -- evaluation ----------------------------------------------------------

    def design_violations(self, cand: Candidate) -> list[str]:
        d = self._design(cand)
        return self.criteria.set_violations({w: d.wire(w) for w in self.searchable})

    def evaluate(self, candidate: Candidate, trace_case: str | None = None,
                 label: str | None = None) -> Eval:
        self.n_evals += 1
        tag = re.sub(r"[^A-Za-z0-9._-]", "_", label) if label else f"eval{self.n_evals:04d}"
        run_dir = self.work_dir / tag
        keep = self.keep_all_evals or self.backend == "wolfram" or label is not None
        if keep:
            run_dir.mkdir(parents=True, exist_ok=True)
            (run_dir / "candidate.json").write_text(json.dumps(candidate, indent=2),
                                                    encoding="utf-8")

        der = self.derive(candidate)
        violations = self.design_violations(candidate)
        res = self.simulate(candidate, run_dir, trace_case)
        finals = res.get("finals") or {}
        rows, margins = self.margins(finals)
        leak = finals.get("yout_blank")

        detail = {
            "cases": rows, "run_dir": str(run_dir) if keep else None,
            "seconds": res.get("seconds"), "notes": res.get("notes") or [],
            "backend": res.get("backend"),
            "toe": der["design"].toe,
            "dG_toe": round(der["dG_toe"], 3), "dG_thr": round(der["dG_thr"], 3),
            "access": round(der["access"], 4),
            "rates": {k: float(f"{v:.6g}") for k, v in der["rates"].items()},
            "k_leak": {k: float(f"{v:.6g}") for k, v in der["k_leak"].items()},
            "k_leak_ratio": {k: round(v, 4) for k, v in der["leak_conductance_ratio"].items()},
            "criteria_violations": violations,
        }
        if any(m is None for m in margins) or leak is None:
            detail["error"] = "simulation produced no final value for some case"
            detail["table_ok"] = False
            return Eval(score=self.fail_score, solved=False, detail=detail)

        min_m = min(margins)
        table_ok = all(r["ok"] for r in rows)
        floors = self.margin_floors or [-math.inf] * len(margins)
        shortfall = sum(max(0.0, f - m) for f, m in zip(floors, margins))
        feasible = table_ok and shortfall == 0.0 and not violations
        leak = max(leak, 1e-300)
        detail.update({
            "leak_nM": float(f"{leak:.6g}"), "min_margin": round(min_m, 4),
            "table": "".join(str(r["logical"]) if r["logical"] is not None else "?"
                             for r in rows),
            "table_ok": table_ok, "feasible": feasible,
            "margin_floors": None if self.margin_floors is None
            else [round(f, 4) for f in self.margin_floors],
        })
        if keep:
            (run_dir / "eval.json").write_text(json.dumps(detail, indent=2), encoding="utf-8")
        if self.leak_ref is None:                     # the reference's own first pass
            return Eval(score=0.0, solved=False, detail=detail)

        ratio = leak / self.leak_ref
        gain = -math.log10(ratio)
        detail["leak_ratio"] = float(f"{ratio:.5g}")
        detail["leak_decades_gained"] = round(gain, 4)
        if feasible:
            score = gain + self.tie_weight * min(min_m, self.margin_cap)
        else:
            if not table_ok and shortfall == 0.0:      # floor below zero: still infeasible
                shortfall = sum(max(0.0, -m) for m in margins) + 1e-6
            score = -100.0 - 10.0 * shortfall - (10.0 if violations else 0.0)
        solved = feasible and ratio <= self.target_ratio
        if not math.isfinite(score):
            return Eval(score=self.fail_score, solved=False, detail=detail)
        return Eval(score=score, solved=solved, detail=detail)

    # -- confirmation in the other layers --------------------------------------

    def dsd_program(self, cand: Candidate, case_subs: dict) -> str:
        """A Visual DSD program for this candidate: dsd.dna with the candidate's
        sequences, the toehold rate constants its sequences imply, and its
        concentrations. Leak reactions are NOT in it (ClassicDSD's own leak semantics
        reject this circuit), so Layer 2 confirms the logic, not the leak number."""
        der = self.derive(cand)
        d, rates = der["design"], der["rates"]
        txt = (self.circuit_dir / "dsd.dna").read_text(encoding="utf-8")

        def sub(pattern: str, repl: str, text: str) -> str:
            new, n = re.subn(pattern, repl, text, count=1, flags=re.M)
            if n != 1:
                raise RuntimeError(f"dsd.dna: could not rewrite {pattern!r}")
            return new

        fast = rates["k_threshold"] - rates["k_toehold_bind"]
        if fast <= 0:
            raise RuntimeError("k_threshold <= k_toehold_bind: this candidate cannot be "
                               "expressed with ClassicDSD's additive toehold rates")
        txt = sub(r"^directive toeholds\s+\S+\s+(\S+)", rf"directive toeholds {fast!r} \1", txt)
        txt = sub(r"^def shorttoeholdunbind\s*=.*$",
                  f"def shorttoeholdunbind = {rates['k_toehold_unbind']!r}", txt)
        txt = sub(r"^def shorttoeholdbind\s*=.*$",
                  f"def shorttoeholdbind = {rates['k_toehold_bind']!r}", txt)
        td = self.model["toehold_domain"]
        txt = sub(rf"^(dom {td}\s*=\s*\{{seq = )[ACGT]+", rf"\g<1>{d.toe}", txt)
        for w in self.searchable:
            seq, pos = d.wire(w), 0
            for part in self.wire_domains[w]:
                m = re.search(rf"^dom {part}\s*=\s*\{{seq = ([ACGT]+)", txt, flags=re.M)
                ln = len(m.group(1))
                txt = sub(rf"^(dom {part}\s*=\s*\{{seq = )[ACGT]+",
                          rf"\g<1>{seq[pos:pos + ln]}", txt)
                pos += ln
        # top-level process with explicit concentrations instead of the macro's N-multiples
        head, sep, _ = txt.rpartition("( signal(@@A@@")
        if not sep:
            raise RuntimeError("dsd.dna: top-level process not found")
        c = {alias: self.conc_value(cand, sp) for sp, alias in self.conc_knob.items()}
        top = ("( signal(@@A@@, X5, X22)\n| signal(@@B@@, X9, X22)\n"
               f"| gateL({c['c_gate_sum']!r}, X22, X23)\n"
               f"| thresholdL({c['c_threshold']!r}, X22, X23)\n"
               f"| gateL({c['c_gate_out']!r}, X23, X48)\n"
               f"| signal({c['c_fuel']!r}, X23, F)\n"
               f"| reporter({c['reporter_conc']!r}, X48, yout) )\n")
        txt = head + top
        for k, v in case_subs.items():
            txt = txt.replace(f"@@{k}@@", str(v))
        return txt

    def confirm(self, cand: Candidate, label: str = "confirm",
                layer1: bool | None = None, layer2: bool | None = None) -> dict:
        """Re-run one candidate outside the search's own integrator.

        Layer 1 (Wolfram/CRNSimulator): the full model including the leak reactions and
        the blank case. Layer 2 (ClassicDSD): the designed network compiled from a
        rewritten dsd.dna, truth table only. A layer whose tool is not installed is
        reported as not run. Returns a dict that also holds the in-process numbers.
        """
        out_dir = self.work_dir / re.sub(r"[^A-Za-z0-9._-]", "_", label)
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / "candidate.json").write_text(json.dumps(cand, indent=2), encoding="utf-8")
        rep: dict = {"dir": str(out_dir)}
        py = self.simulate(cand, out_dir, backend="python")
        rep["python"] = py["finals"]

        if layer1 is None:
            layer1 = config.have_wolfram()
        if layer1:
            l1dir = out_dir / "layer1"
            l1dir.mkdir(exist_ok=True)
            w = self.simulate(cand, l1dir, backend="wolfram")
            rep["layer1"] = {"finals": w["finals"], "notes": w["notes"]}
            if w["finals"]:
                rep["layer1"]["max_rel_diff_vs_python"] = max(
                    abs(w["finals"][k] - py["finals"][k]) / (abs(py["finals"][k]) + 1e-3)
                    for k in w["finals"] if k in py["finals"])
        else:
            rep["layer1"] = {"ran": False, "why": "wolframscript not found"}

        if layer2 is None:
            layer2 = config.have_classic_dsd()
        if layer2:
            rows, ok = [], True
            for case in self.cases:
                cdir = out_dir / "layer2" / case["name"]
                cdir.mkdir(parents=True, exist_ok=True)
                (cdir / "dsd.dna").write_text(self.dsd_program(cand, case["subs"]),
                                              encoding="utf-8")
                r = run_dsd(cdir, cdir)
                v = _out_value(r.get("trace"), r.get("trace_header") or [], None)
                lg = classify(v, self.hi, self.lo)
                rows.append({"case": case["name"], "expect": case["expect"], "y": v,
                             "logical": lg, "ok": lg == case["expect"],
                             "notes": r.get("notes")})
                ok = ok and lg == case["expect"]
            # The same designed network, leak switched off, in the in-process
            # integrator: two independent compilations and two integrators should
            # give the same numbers.
            self._leak_off = True
            try:
                noleak = self.simulate(cand, out_dir, backend="python")["finals"]
            finally:
                self._leak_off = False
            diffs = [abs(r["y"] - noleak[f"yout_{r['case']}"])
                     / (abs(noleak[f"yout_{r['case']}"]) + 1e-3)
                     for r in rows if r["y"] is not None]
            rep["layer2"] = {"truth_table_ok": ok, "cases": rows,
                             "python_without_leak": noleak,
                             "max_rel_diff_vs_python_without_leak":
                                 max(diffs) if diffs else None,
                             "note": "designed network only; leak reactions are not in "
                                     "the Layer-2 model"}
        else:
            rep["layer2"] = {"ran": False, "why": "ClassicDSD not found"}
        (out_dir / "confirm.json").write_text(json.dumps(rep, indent=2), encoding="utf-8")
        return rep

    # -- reporting -----------------------------------------------------------

    def describe_problem(self) -> str:
        ref = self.reference_eval.detail
        lines = [f"oracle          : {self.name}",
                 f"circuit dir     : {self.circuit_dir}",
                 f"backend         : {self.backend}   thermodynamics: NUPACK "
                 f"{thermo.version()} ({self.seq_thermo.th.material}, "
                 f"{self.seq_thermo.th.ensemble}) at {self.seq_thermo.th.temperature_c:g} C, "
                 f"{self.seq_thermo.th.sodium:g} M Na+, "
                 f"{self.seq_thermo.th.magnesium * 1000:g} mM Mg2+",
                 f"tuned           : {', '.join(self.tune)}",
                 f"leak routes     : " + "; ".join(
                     f"{r['name']}: {r['species']['gate']} + {r['species']['invader']} <-> "
                     f"{r['species']['gate_invader']} + {r['species']['released']}"
                     for r in self.routes),
                 f"k_leak ref      : {self.k_leak_ref:g} /nM/s",
                 f"reference leak  : {ref['leak_nM']:.6g} nM of reporter signal in the "
                 f"blank case after {self.t_end} s",
                 f"reference margin: {self.margin_ref:.4f} band widths (worst case)",
                 f"feasible if     : truth table met and margins >= "
                 + ", ".join(f"{c['name']}:{f:.3f}"
                             for c, f in zip(self.cases, self.margin_floors)),
                 f"solved if       : feasible and leak <= {self.target_ratio:g} x reference",
                 f"design criteria : " + (", ".join(self.criteria.notes)
                                          if self.criteria.notes else "as stated")
                 + ("  (relaxed to admit the reference set)" if self.criteria.notes else ""),
                 f"knobs           : {len(self.space)}"]
        refc = self.reference_candidate()
        for p in self.space.params:
            lines.append(f"   {p.describe(refc[p.name])}")
        return "\n".join(lines)

    def print_case_table(self, ev: Eval, title: str = "") -> None:
        super().print_case_table(ev, title)
        d = ev.detail
        if "leak_nM" in d:
            print(f"      leak={d['leak_nM']:.5g} nM  ratio={d.get('leak_ratio')}  "
                  f"feasible={d.get('feasible')}  k_leak={d['k_leak']}")
            print(f"      toe={d['toe']}  dG_toe={d['dG_toe']}  dG_thr={d['dG_thr']}  "
                  f"rates={d['rates']}")
