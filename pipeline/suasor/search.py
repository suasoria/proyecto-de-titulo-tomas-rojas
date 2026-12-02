"""Problem-agnostic metaheuristic search core.

Nothing in this module knows about DNA, CRNs, Wolfram or ClassicDSD. It knows three
things:

  * ParamSpace  - the candidate representation: named knobs plus mutate/sample/clip
                  operations on dicts. A knob is real-valued (Param), an integer
                  (IntParam), one of a fixed set of values (ChoiceParam) or a string over
                  an alphabet (SeqParam). What a string MEANS, and which strings are
                  acceptable, is supplied by the oracle as a predicate; this module only
                  knows how to draw and mutate strings that the predicate accepts.
  * Oracle      - a protocol: `.space` (a ParamSpace) and `.evaluate(candidate) -> Eval`.
                  `Eval.score` is maximised; `Eval.solved` says whether the candidate
                  meets the problem's own definition of success.
  * hill_climb / anneal - search loops that only ever call `space.mutate()` and
                  `oracle.evaluate()`, and record every step in a Trajectory.
  * random_search - uniform sampling at the same evaluation budget: the control every
                  search result has to be read against.

To plug in a new problem (leakage reduction, efficiency, ...) write a new Oracle. The
loops below do not change.
"""
from __future__ import annotations

import json
import math
import random
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Iterable, Protocol

# A candidate is just a dict of knob name -> value. Keeping it a plain dict (rather than a
# class) means oracles can serialise, hash and log candidates with no ceremony. Values are
# floats for Param, ints for IntParam, strings for SeqParam, anything JSON-serialisable
# for ChoiceParam.
Candidate = dict[str, Any]


# =============================================================================
# Candidate representation
# =============================================================================

@dataclass(frozen=True)
class Param:
    """One tunable knob.

    name    identifier used as the candidate dict key
    low     inclusive lower bound
    high    inclusive upper bound
    log     True for quantities that span orders of magnitude (rate constants): mutation
            and sampling then happen in log10 space, so a step is multiplicative
    unit    free-text, for logging only
    """
    name: str
    low: float
    high: float
    log: bool = False
    unit: str = ""

    def clip(self, v: float) -> float:
        return min(self.high, max(self.low, v))

    def sample(self, rng: random.Random) -> float:
        if self.log:
            return 10.0 ** rng.uniform(math.log10(self.low), math.log10(self.high))
        return rng.uniform(self.low, self.high)

    def perturb(self, v: float, sigma: float, rng: random.Random) -> float:
        """Gaussian step of relative size `sigma` (1.0 = one full bound-range sigma).

        For log params the step is in decades, so sigma=0.1 over a 4-decade range is a
        ~2.5x multiplicative jitter; for linear params it is a fraction of the range.
        """
        if self.log:
            lo, hi = math.log10(self.low), math.log10(self.high)
            nv = math.log10(v) + rng.gauss(0.0, sigma * (hi - lo))
            return self.clip(10.0 ** nv)
        return self.clip(v + rng.gauss(0.0, sigma * (self.high - self.low)))


    def describe(self, v: Any) -> str:
        return f"{self.name}={v:.4g}" + (f" {self.unit}" if self.unit else "")

    def as_json(self) -> dict:
        return {"name": self.name, "type": "real", "low": self.low, "high": self.high,
                "log": self.log, "unit": self.unit}


@dataclass(frozen=True)
class IntParam:
    """An integer knob on [low, high] inclusive (a length, a count).

    perturb() moves by a rounded Gaussian step of relative size `sigma`, and by at least
    one unit, so a small sigma still changes the value.
    """
    name: str
    low: int
    high: int
    unit: str = ""

    def clip(self, v: Any) -> int:
        return int(min(self.high, max(self.low, round(v))))

    def sample(self, rng: random.Random) -> int:
        return rng.randint(self.low, self.high)

    def perturb(self, v: Any, sigma: float, rng: random.Random) -> int:
        if self.high == self.low:
            return self.low
        step = int(round(rng.gauss(0.0, sigma * (self.high - self.low))))
        if step == 0:
            step = rng.choice((-1, 1))
        nv = self.clip(v + step)
        if nv == v:                      # pushed against a bound: step the other way
            nv = self.clip(v - step)
        return nv

    def describe(self, v: Any) -> str:
        return f"{self.name}={v}" + (f" {self.unit}" if self.unit else "")

    def as_json(self) -> dict:
        return {"name": self.name, "type": "int", "low": self.low, "high": self.high,
                "unit": self.unit}


@dataclass(frozen=True)
class ChoiceParam:
    """A knob that takes one of a fixed, unordered set of values."""
    name: str
    choices: tuple
    unit: str = ""

    def clip(self, v: Any) -> Any:
        if v not in self.choices:
            raise ValueError(f"{self.name}: {v!r} is not one of {self.choices}")
        return v

    def sample(self, rng: random.Random) -> Any:
        return rng.choice(self.choices)

    def perturb(self, v: Any, sigma: float, rng: random.Random) -> Any:
        others = [c for c in self.choices if c != v]
        return rng.choice(others) if others else v

    def describe(self, v: Any) -> str:
        return f"{self.name}={v}"

    def as_json(self) -> dict:
        return {"name": self.name, "type": "choice", "choices": list(self.choices),
                "unit": self.unit}


@dataclass(frozen=True)
class SeqParam:
    """A string knob: `length` symbols over `alphabet`, some positions optionally fixed.

    fixed    {position: symbol} for positions the search may not change
    valid    optional predicate on the whole string. sample() and perturb() only ever
             return strings it accepts. The predicate belongs to the oracle: this class
             has no idea what the symbols stand for.

    perturb() substitutes symbols at m free positions, m drawn uniformly from
    1..ceil(sigma * free positions), so sigma keeps its meaning as a relative step size.
    If no acceptable mutant is found in `tries` attempts the value is returned unchanged.
    """
    name: str
    length: int
    alphabet: str = "ACGT"
    fixed: tuple = ()                    # tuple of (position, symbol) pairs; hashable
    valid: Callable[[str], bool] | None = None
    tries: int = 200
    unit: str = ""

    @property
    def free(self) -> list[int]:
        fx = {p for p, _ in self.fixed}
        return [i for i in range(self.length) if i not in fx]

    def _ok(self, v: str) -> bool:
        return self.valid is None or bool(self.valid(v))

    def clip(self, v: Any) -> str:
        """Sequences cannot be clamped, so this validates instead and raises on a string
        that is not a member of the space."""
        if not isinstance(v, str) or len(v) != self.length:
            raise ValueError(f"{self.name}: need a string of length {self.length}, "
                             f"got {v!r}")
        bad = [ch for ch in v if ch not in self.alphabet]
        if bad:
            raise ValueError(f"{self.name}: symbols {sorted(set(bad))} are outside "
                             f"the alphabet {self.alphabet!r}")
        for pos, sym in self.fixed:
            if v[pos] != sym:
                raise ValueError(f"{self.name}: position {pos} is fixed to {sym!r}, "
                                 f"got {v[pos]!r}")
        return v

    def _apply_fixed(self, chars: list[str]) -> list[str]:
        for pos, sym in self.fixed:
            chars[pos] = sym
        return chars

    def sample(self, rng: random.Random) -> str:
        for _ in range(max(self.tries, 1) * 20):
            v = "".join(self._apply_fixed([rng.choice(self.alphabet)
                                           for _ in range(self.length)]))
            if self._ok(v):
                return v
        raise RuntimeError(f"{self.name}: no acceptable string found by sampling; the "
                           f"validity predicate may be unsatisfiable")

    def perturb(self, v: str, sigma: float, rng: random.Random) -> str:
        free = self.free
        if not free:
            return v
        m_max = max(1, min(len(free), math.ceil(sigma * len(free))))
        for _ in range(self.tries):
            chars = list(v)
            for pos in rng.sample(free, rng.randint(1, m_max)):
                chars[pos] = rng.choice([a for a in self.alphabet if a != chars[pos]])
            nv = "".join(chars)
            if self._ok(nv):
                return nv
        return v

    def describe(self, v: Any) -> str:
        return f"{self.name}={v}"

    def as_json(self) -> dict:
        return {"name": self.name, "type": "seq", "length": self.length,
                "alphabet": self.alphabet, "fixed": [list(f) for f in self.fixed],
                "unit": self.unit}


class ParamSpace:
    """An ordered collection of knobs, with sample / mutate / clip over candidate dicts.

    constraint  optional predicate on a WHOLE candidate, for conditions that involve more
                than one knob (two strings that must differ enough, say). sample() and
                mutate() only return candidates it accepts. Like SeqParam.valid it is
                supplied by the oracle and is opaque here.
    """

    def __init__(self, params: Iterable[Any],
                 constraint: Callable[[Candidate], bool] | None = None,
                 tries: int = 200):
        self.params: list[Any] = list(params)
        self.by_name: dict[str, Any] = {p.name: p for p in self.params}
        if len(self.by_name) != len(self.params):
            raise ValueError("duplicate parameter names in ParamSpace")
        self.constraint = constraint
        self.tries = tries
        self.stalled = 0          # mutate() calls that found no acceptable neighbour

    def _ok(self, c: Candidate) -> bool:
        return self.constraint is None or bool(self.constraint(c))

    def __len__(self) -> int:
        return len(self.params)

    @property
    def names(self) -> list[str]:
        return [p.name for p in self.params]

    def sample(self, rng: random.Random) -> Candidate:
        """A uniformly random candidate (log-uniform for log params) that satisfies the
        space constraint, by rejection."""
        for _ in range(max(self.tries, 1) * 20):
            c = {p.name: p.sample(rng) for p in self.params}
            if self._ok(c):
                return c
        raise RuntimeError("no candidate satisfying the space constraint was found by "
                           "sampling; the constraint may be unsatisfiable")

    def clip(self, c: Candidate) -> Candidate:
        """Clamp every knob to its bounds. Raises if the candidate is missing a knob -
        an incomplete start point would otherwise fail much later, inside the oracle."""
        missing = [p.name for p in self.params if p.name not in c]
        if missing:
            raise ValueError(f"candidate is missing knob(s) {missing}; "
                             f"this space needs {self.names}")
        return {k: self.by_name[k].clip(v) if k in self.by_name else v for k, v in c.items()}

    def mutate(self, c: Candidate, rng: random.Random, sigma: float = 0.15,
               n_knobs: int | None = None) -> Candidate:
        """Perturb `n_knobs` randomly chosen knobs.

        n_knobs=None (the default) draws the count per step: 1 knob 60% of the time, 2
        knobs 25%, 3 knobs 15%. Pure coordinate steps are efficient but cannot cross a
        ridge that requires two knobs to move together, which real parameter couplings
        (a rate and the concentration it acts on) routinely do. Pass an int to force it.
        """
        if n_knobs is None:
            r = rng.random()
            k = 1 if r < 0.6 else (2 if r < 0.85 else 3)
        else:
            k = n_knobs
        k = max(1, min(k, len(self.params)))
        for _ in range(max(self.tries, 1) if self.constraint else 1):
            out = dict(c)
            for p in rng.sample(self.params, k):
                out[p.name] = p.perturb(out[p.name], sigma, rng)
            if self._ok(out):
                return out
        # No acceptable neighbour: hand back the incumbent. The search spends one
        # evaluation on a candidate it has already seen, and `stalled` records it.
        self.stalled += 1
        return dict(c)

    def describe(self, c: Candidate) -> str:
        return "  ".join(p.describe(c[p.name]) for p in self.params)

    def as_json(self) -> list[dict]:
        return [p.as_json() for p in self.params]


# =============================================================================
# Oracle protocol
# =============================================================================

@dataclass
class Eval:
    """The result of scoring one candidate.

    score    higher is better; the search maximises it. May be -inf for a failed run.
    solved   True if this candidate meets the problem's own success criterion (for a
             truth-table oracle: every case classified correctly). The search can stop
             early on it, but never uses it to steer.
    detail   free-form, logged verbatim into the trajectory (per-case values, margins,
             error strings, wall time...).
    """
    score: float
    solved: bool = False
    detail: dict[str, Any] = field(default_factory=dict)


class Oracle(Protocol):
    """What a problem must provide. Implementations live in suasor.oracles.*"""

    name: str
    space: ParamSpace

    def evaluate(self, candidate: Candidate) -> Eval:
        ...


# =============================================================================
# Trajectory logging
# =============================================================================

@dataclass
class Step:
    i: int                      # evaluation index (0 = the starting point)
    candidate: Candidate
    score: float
    solved: bool
    accepted: bool              # did the search move here?
    best_score: float           # best-so-far after this step
    kind: str = "step"          # "start" | "step" | "restart"
    detail: dict[str, Any] = field(default_factory=dict)
    seconds: float = 0.0


@dataclass
class Trajectory:
    """Every evaluation the search made, in order, plus the winner.

    Two different "winners" are tracked, because they are not always the same candidate:

      best / best_eval          highest score seen. This is what the search itself climbs.
      solution / solution_eval  highest-scoring candidate that satisfied the oracle
                                (Eval.solved), or None if the search never found one.

    A continuous fitness is a proxy for the verdict, not the verdict, so an almost-there
    candidate can outscore a marginally-satisfying one. When a search has found a solution,
    that is the answer to report - see `answer`.
    """
    algorithm: str
    oracle: str
    space: list[dict]
    seed: int
    steps: list[Step] = field(default_factory=list)
    best: Candidate | None = None
    best_eval: Eval | None = None
    solution: Candidate | None = None
    solution_eval: Eval | None = None
    solved: bool = False
    first_solved_at: int | None = None   # evaluation index of the FIRST solving candidate
    seconds: float = 0.0

    @property
    def answer(self) -> tuple[Candidate | None, Eval | None]:
        """(candidate, eval) to report: the solution if one was found, else best-by-score."""
        if self.solution is not None:
            return self.solution, self.solution_eval
        return self.best, self.best_eval

    def to_dict(self) -> dict:
        return {
            "algorithm": self.algorithm,
            "oracle": self.oracle,
            "seed": self.seed,
            "space": self.space,
            "solved": self.solved,
            "first_solved_at": self.first_solved_at,
            "seconds": round(self.seconds, 1),
            "evaluations": len(self.steps),
            "best": self.best,
            "best_score": None if self.best_eval is None else self.best_eval.score,
            "best_detail": None if self.best_eval is None else self.best_eval.detail,
            "solution": self.solution,
            "solution_score": None if self.solution_eval is None else self.solution_eval.score,
            "solution_detail": None if self.solution_eval is None else self.solution_eval.detail,
            "steps": [{"i": s.i, "kind": s.kind, "score": s.score, "solved": s.solved,
                       "accepted": s.accepted, "best_score": s.best_score,
                       "seconds": round(s.seconds, 1), "candidate": s.candidate,
                       "detail": s.detail}
                      for s in self.steps],
        }

    def save(self, path: Path) -> Path:
        path.write_text(json.dumps(self.to_dict(), indent=2), encoding="utf-8")
        return path

    def improvements(self) -> list[Step]:
        """Just the steps that set a new best score - the story of the run."""
        out, best = [], -math.inf
        for s in self.steps:
            if s.score > best:
                best = s.score
                out.append(s)
        return out


# =============================================================================
# Search loops
# =============================================================================

def _record(traj: Trajectory, i: int, cand: Candidate, ev: Eval, accepted: bool,
            best_score: float, kind: str, seconds: float,
            on_step: Callable[[Step], None] | None) -> Step:
    if ev.solved:
        if traj.first_solved_at is None:
            traj.first_solved_at = i
        if traj.solution_eval is None or ev.score > traj.solution_eval.score:
            traj.solution, traj.solution_eval = dict(cand), ev
    st = Step(i=i, candidate=cand, score=ev.score, solved=ev.solved, accepted=accepted,
              best_score=best_score, kind=kind, detail=ev.detail, seconds=seconds)
    traj.steps.append(st)
    if on_step:
        on_step(st)
    return st


def hill_climb(oracle: Oracle,
               start: Candidate | None = None,
               max_evals: int = 60,
               sigma: float = 0.15,
               n_knobs: int | None = None,
               seed: int = 0,
               stop_when_solved: bool = True,
               shrink_on_fail: float = 1.0,
               patience: int | None = None,
               on_step: Callable[[Step], None] | None = None) -> Trajectory:
    """Stochastic hill climbing with optional random restarts.

    Mutate the incumbent, accept strict improvements only.

    shrink_on_fail < 1.0 multiplies sigma after each rejected move and resets it on an
    accepted one - a cheap adaptive step size. Leave at 1.0 for plain hill climbing. The
    step size is floored at sigma/10 so a long run of rejections cannot shrink it to
    nothing and stall the search.

    patience: if set, abandon the incumbent after this many consecutive non-improving
    evaluations and restart from a fresh random candidate (random-restart hill climbing).
    Plain hill climbing cannot leave a local optimum or a plateau - and plateaus are common
    when an oracle's score saturates, e.g. a knob driven to its bound that makes several
    objectives collapse onto the same value. The best-so-far is kept across restarts, and
    restart points are recorded in the trajectory with kind="restart".
    """
    rng = random.Random(seed)
    traj = Trajectory(algorithm="hill_climb", oracle=oracle.name,
                      space=oracle.space.as_json(), seed=seed)
    t_start = time.time()

    cur = oracle.space.clip(dict(start)) if start else oracle.space.sample(rng)
    t0 = time.time()
    cur_ev = oracle.evaluate(cur)
    traj.best, traj.best_eval = dict(cur), cur_ev
    _record(traj, 0, dict(cur), cur_ev, True, cur_ev.score, "start", time.time() - t0, on_step)

    if cur_ev.solved and stop_when_solved:
        traj.solved = True
        traj.seconds = time.time() - t_start
        return traj

    sig = sigma
    stale = 0
    i = 1
    while i < max_evals:
        if patience is not None and stale >= patience:
            cand, kind = oracle.space.sample(rng), "restart"
        else:
            cand, kind = oracle.space.mutate(cur, rng, sigma=sig, n_knobs=n_knobs), "step"
        t0 = time.time()
        ev = oracle.evaluate(cand)
        if kind == "restart":
            cur, cur_ev, accepted, sig, stale = cand, ev, True, sigma, 0
        else:
            accepted = ev.score > cur_ev.score
            if accepted:
                cur, cur_ev, sig, stale = cand, ev, sigma, 0
            else:
                sig = max(sigma * 0.1, sig * shrink_on_fail)
                stale += 1
        if ev.score > traj.best_eval.score:
            traj.best, traj.best_eval = dict(cand), ev
        _record(traj, i, cand, ev, accepted, traj.best_eval.score, kind,
                time.time() - t0, on_step)
        if ev.solved and stop_when_solved:
            break
        i += 1

    traj.solved = traj.solution is not None
    traj.seconds = time.time() - t_start
    return traj


def anneal(oracle: Oracle,
           start: Candidate | None = None,
           max_evals: int = 80,
           sigma: float = 0.2,
           n_knobs: int | None = None,
           t_hot: float = 1.0,
           t_cold: float = 0.01,
           seed: int = 0,
           stop_when_solved: bool = True,
           on_step: Callable[[Step], None] | None = None) -> Trajectory:
    """Simulated annealing with a geometric cooling schedule.

    Uphill moves are always taken; a downhill move of size d is taken with probability
    exp(-d / T), T falling geometrically from t_hot to t_cold across the budget. Score
    units are the oracle's, so t_hot should be on the order of a "small" score difference.
    """
    rng = random.Random(seed)
    traj = Trajectory(algorithm="anneal", oracle=oracle.name,
                      space=oracle.space.as_json(), seed=seed)
    t_start = time.time()

    cur = oracle.space.clip(dict(start)) if start else oracle.space.sample(rng)
    t0 = time.time()
    cur_ev = oracle.evaluate(cur)
    traj.best, traj.best_eval = dict(cur), cur_ev
    _record(traj, 0, dict(cur), cur_ev, True, cur_ev.score, "start", time.time() - t0, on_step)

    if cur_ev.solved and stop_when_solved:
        traj.solved = True
        traj.seconds = time.time() - t_start
        return traj

    n = max(1, max_evals - 1)
    cool = (t_cold / t_hot) ** (1.0 / n)
    temp = t_hot
    for i in range(1, max_evals):
        cand = oracle.space.mutate(cur, rng, sigma=sigma, n_knobs=n_knobs)
        t0 = time.time()
        ev = oracle.evaluate(cand)
        d = ev.score - cur_ev.score
        accepted = d > 0 or (math.isfinite(ev.score)
                             and rng.random() < math.exp(d / max(temp, 1e-12)))
        if accepted:
            cur, cur_ev = cand, ev
        if ev.score > traj.best_eval.score:
            traj.best, traj.best_eval = dict(cand), ev
        _record(traj, i, cand, ev, accepted, traj.best_eval.score, "step",
                time.time() - t0, on_step)
        temp *= cool
        if ev.solved and stop_when_solved:
            break

    traj.solved = traj.solution is not None
    traj.seconds = time.time() - t_start
    return traj


def random_search(oracle: Oracle,
                  max_evals: int = 60,
                  seed: int = 0,
                  stop_when_solved: bool = False,
                  on_step: Callable[[Step], None] | None = None) -> Trajectory:
    """Uniform random sampling, no search: the control.

    Draws `max_evals` independent candidates from the space and evaluates each. A search
    result means something only against what guessing achieves at the same number of
    evaluations, so this returns the same Trajectory type the searches do and can be
    read with the same code.
    """
    rng = random.Random(seed)
    traj = Trajectory(algorithm="random_search", oracle=oracle.name,
                      space=oracle.space.as_json(), seed=seed)
    t_start = time.time()
    for i in range(max_evals):
        cand = oracle.space.sample(rng)
        t0 = time.time()
        ev = oracle.evaluate(cand)
        is_best = traj.best_eval is None or ev.score > traj.best_eval.score
        if is_best:
            traj.best, traj.best_eval = dict(cand), ev
        _record(traj, i, cand, ev, is_best, traj.best_eval.score,
                "start" if i == 0 else "step", time.time() - t0, on_step)
        if ev.solved and stop_when_solved:
            break
    traj.solved = traj.solution is not None
    traj.seconds = time.time() - t_start
    return traj


# =============================================================================
# Console reporting (generic - prints whatever the oracle put in Eval.detail)
# =============================================================================

def step_printer(space: ParamSpace, detail_keys: Iterable[str] = ()) -> Callable[[Step], None]:
    """An on_step callback that prints one line per evaluation."""
    keys = list(detail_keys)

    def _p(s: Step) -> None:
        mark = "*" if s.accepted else " "
        extra = "  ".join(f"{k}={s.detail.get(k)}" for k in keys if k in s.detail)
        solved = "  SOLVED" if s.solved else ""
        print(f"  [{s.i:3d}]{mark} score={s.score:9.4f}  best={s.best_score:9.4f}  "
              f"{extra}{solved}")

    return _p


def print_trajectory(traj: Trajectory, space: ParamSpace, every: int = 0) -> None:
    """Human-readable start -> intermediate -> converged summary."""
    print(f"\n=== {traj.algorithm} on {traj.oracle} (seed {traj.seed}) ===")
    print(f"    {len(traj.steps)} evaluations in {traj.seconds:.0f}s  "
          f"-> {'SOLVED' if traj.solved else 'not solved'}")
    if traj.first_solved_at is not None:
        print(f"    first satisfying candidate at evaluation {traj.first_solved_at}")
    imps = traj.improvements()
    print(f"\n    improvements ({len(imps)}):")
    print(f"    {'eval':>5} {'score':>10}  parameters")
    for s in imps:
        print(f"    {s.i:>5} {s.score:>10.4f}  {space.describe(s.candidate)}")
    if every:
        print(f"\n    every {every}th evaluation:")
        for s in traj.steps[::every]:
            print(f"    {s.i:>5} {s.score:>10.4f}  {'acc' if s.accepted else '   '}  "
                  f"best={s.best_score:.4f}")
