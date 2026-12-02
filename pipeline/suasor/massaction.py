"""In-process mass-action kinetics: an ODE integrator for compiled reaction networks.

Why this exists
---------------
Layer 1 (Wolfram Engine + CRNSimulator) costs about one second of engine start-up per
evaluation, allows one licensed kernel at a time, and is absent on any machine without
a Wolfram installation. The leak oracle scores every candidate on five simulations of a
~20-species network, thousands of times per search. This module integrates the same
mass-action ODEs inside the Python process, so an evaluation needs no external tool.

It is NOT a replacement for Layer 1 as the record of a result. It is a third integrator
that has to agree with the other two: test_suasor.py checks it against stored Layer-1
finals (pipeline/fixtures/layer1_reference_evals.json), and the leak driver re-runs the
winning candidate through Layer 1 and Layer 2 when those tools are present.

Method
------
The seesaw networks are stiff (toehold dissociation at 26 /s next to leak at 1e-9 /nM/s
over 36,000 s), so an explicit method is not usable. This is the linearly implicit
Rosenbrock (2,3) pair of Shampine & Reichelt (the method behind MATLAB's ode23s):
second order, L-stable, one linear factorisation per step, an embedded third-order error
estimate for step-size control, and a continuous extension for output at fixed times.
The Jacobian is exact, because mass-action rate laws differentiate in closed form.

Only the Python standard library is required. If numpy is importable the linear solves
use it, which is roughly 20x faster on a 20-species network; the algorithm, the step
controller and the tolerances are identical either way.
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from typing import Callable, Iterable, Sequence

try:                                    # optional accelerator, never required
    import numpy as _np
except Exception:                       # pragma: no cover - depends on the machine
    _np = None

HAVE_NUMPY = _np is not None

# A reaction term is (species name, stoichiometric coefficient).
Term = tuple[str, int]


@dataclass(frozen=True)
class Reaction:
    """One irreversible mass-action reaction: reactants -> products at rate constant k.

    Rate = k * prod([X]^s) over the reactants. Units are whatever the caller uses
    consistently; the seesaw models use nM and seconds.
    """
    reactants: tuple[Term, ...]
    products: tuple[Term, ...]
    k: float
    label: str = ""


@dataclass
class Result:
    """Outcome of one integration.

    final   species -> concentration at t_end
    times   output times (empty unless `outputs` was requested)
    trace   list of {species: value} rows, one per output time, for `record` species
    steps   accepted steps; rejected  rejected steps
    ok      False if the step size collapsed or the step budget ran out
    note    human-readable reason when not ok
    """
    final: dict[str, float]
    times: list[float] = field(default_factory=list)
    trace: list[dict[str, float]] = field(default_factory=list)
    steps: int = 0
    rejected: int = 0
    ok: bool = True
    note: str = ""


# =============================================================================
# Building a network from the shapes the rest of the package already uses
# =============================================================================

_TERM = re.compile(r"(?:(\d+)\s+)?([A-Za-z][A-Za-z0-9]*)$")


def parse_side(side: str) -> tuple[Term, ...]:
    """'2 sp5 + Output' -> (('sp5', 2), ('Output', 1)). '0' or '' -> ()."""
    out: list[Term] = []
    for t in side.split("+"):
        t = t.strip()
        if not t or t == "0":
            continue
        m = _TERM.match(t)
        if not m:
            raise ValueError(f"cannot parse reaction term {t!r} in {side!r}")
        out.append((m.group(2), int(m.group(1) or 1)))
    return tuple(out)


def reactions_from_crn(crn_reactions: Iterable[dict],
                       rate: Callable[[str], float]) -> list[Reaction]:
    """Expand the reaction dicts of runners.parse_dsd_text() into irreversible Reactions.

    `rate` maps a raw rate token ('5E-05', '(0.002 + 5E-05)') to a number. Passing
    runners.rate_to_float reproduces the compiled network; an oracle passes its own
    lookup to substitute candidate-specific rate constants.
    """
    out: list[Reaction] = []
    for r in crn_reactions:
        lhs, rhs = parse_side(r["lhs"]), parse_side(r["rhs"])
        out.append(Reaction(lhs, rhs, float(rate(r["kf"])), "fwd"))
        if r["kind"] == "revrxn":
            out.append(Reaction(rhs, lhs, float(rate(r["kr"])), "rev"))
    return out


# =============================================================================
# Right-hand side and Jacobian
# =============================================================================

class _System:
    """Index-compiled network: f(y) and the dense Jacobian df/dy."""

    def __init__(self, reactions: Sequence[Reaction], species: Sequence[str] | None = None):
        names: list[str] = list(species) if species else []
        seen = set(names)
        for r in reactions:
            for nm, _ in r.reactants + r.products:
                if nm not in seen:
                    seen.add(nm)
                    names.append(nm)
        self.names = names
        self.index = {nm: i for i, nm in enumerate(names)}
        self.n = len(names)
        # per reaction: (k, [(idx, s)...] reactants, [(idx, net change)...])
        self.rx: list[tuple[float, list[tuple[int, int]], list[tuple[int, int]]]] = []
        for r in reactions:
            if r.k == 0.0:
                continue
            reac = [(self.index[nm], s) for nm, s in r.reactants]
            net: dict[int, int] = {}
            for nm, s in r.reactants:
                net[self.index[nm]] = net.get(self.index[nm], 0) - s
            for nm, s in r.products:
                net[self.index[nm]] = net.get(self.index[nm], 0) + s
            self.rx.append((r.k, reac, [(i, d) for i, d in net.items() if d != 0]))

    def f(self, y: list[float]) -> list[float]:
        out = [0.0] * self.n
        for k, reac, net in self.rx:
            v = k
            for i, s in reac:
                v *= y[i] if s == 1 else y[i] ** s
            if v != 0.0:
                for i, d in net:
                    out[i] += d * v
        return out

    def jac(self, y: list[float]) -> list[list[float]]:
        n = self.n
        J = [[0.0] * n for _ in range(n)]
        for k, reac, net in self.rx:
            for a, (j, sj) in enumerate(reac):
                # d(rate)/d(y_j) = k * s_j * y_j^(s_j-1) * prod(other reactants)
                dv = k * sj * (1.0 if sj == 1 else y[j] ** (sj - 1))
                for b, (i, s) in enumerate(reac):
                    if b != a:
                        dv *= y[i] if s == 1 else y[i] ** s
                if dv != 0.0:
                    for i, d in net:
                        J[i][j] += d * dv
        return J


# =============================================================================
# Linear algebra: numpy when present, plain lists otherwise
# =============================================================================

def _lu_factor(A: list[list[float]]):
    """In-place LU with partial pivoting. Returns (LU, perm)."""
    n = len(A)
    perm = list(range(n))
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(A[r][c]))
        if A[p][c] == 0.0:
            raise ZeroDivisionError("singular iteration matrix")
        if p != c:
            A[c], A[p] = A[p], A[c]
            perm[c], perm[p] = perm[p], perm[c]
        piv = A[c][c]
        rowc = A[c]
        for r in range(c + 1, n):
            rowr = A[r]
            if rowr[c] != 0.0:
                m = rowr[c] / piv
                rowr[c] = m
                for j in range(c + 1, n):
                    rowr[j] -= m * rowc[j]
    return A, perm


def _lu_solve(lu, b: list[float]) -> list[float]:
    A, perm = lu
    n = len(A)
    x = [b[perm[i]] for i in range(n)]
    for i in range(n):
        row = A[i]
        s = x[i]
        for j in range(i):
            s -= row[j] * x[j]
        x[i] = s
    for i in range(n - 1, -1, -1):
        row = A[i]
        s = x[i]
        for j in range(i + 1, n):
            s -= row[j] * x[j]
        x[i] = s / row[i]
    return x


def _make_solver(J: list[list[float]], hd: float, use_numpy: bool):
    """Return solve(b) for W x = b, with W = I - hd*J."""
    n = len(J)
    if use_numpy:
        W = -hd * _np.asarray(J, dtype=float)
        W[_np.diag_indices(n)] += 1.0
        Winv = _np.linalg.inv(W)      # n ~ 20: one inverse then three mat-vecs per step

        def solve(b):
            return (Winv @ _np.asarray(b, dtype=float)).tolist()
        return solve
    W = [[-hd * v for v in row] for row in J]
    for i in range(n):
        W[i][i] += 1.0
    lu = _lu_factor(W)
    return lambda b: _lu_solve(lu, b)


# =============================================================================
# The integrator
# =============================================================================

_D = 1.0 / (2.0 + math.sqrt(2.0))
_E32 = 6.0 + math.sqrt(2.0)


def integrate(reactions: Sequence[Reaction], y0: dict[str, float], t_end: float,
              rtol: float = 1e-6, atol: float = 1e-9,
              outputs: Sequence[float] | None = None,
              record: Sequence[str] | None = None,
              max_steps: int = 200_000, use_numpy: bool | None = None) -> Result:
    """Integrate the mass-action ODEs of `reactions` from t=0 to t_end.

    y0       initial concentrations; species absent from it start at 0
    rtol     relative tolerance on each species per step
    atol     absolute tolerance, in concentration units (nM in the seesaw models)
    outputs  optional increasing times in [0, t_end] at which to record `record`
    record   species to record at `outputs` (default: all)
    """
    sysm = _System(reactions, species=list(y0))
    n = sysm.n
    y = [float(y0.get(nm, 0.0)) for nm in sysm.names]
    if use_numpy is None:
        use_numpy = HAVE_NUMPY
    rec = list(record) if record is not None else list(sysm.names)
    rec_idx = [sysm.index[nm] for nm in rec if nm in sysm.index]
    rec_nm = [nm for nm in rec if nm in sysm.index]
    outs = list(outputs) if outputs else []
    res = Result(final={})
    oi = 0
    while oi < len(outs) and outs[oi] <= 0.0:
        res.times.append(outs[oi])
        res.trace.append({nm: y[i] for nm, i in zip(rec_nm, rec_idx)})
        oi += 1

    t = 0.0
    F0 = sysm.f(y)
    # First step: small against both the horizon and the fastest initial rate of change.
    scale = max((abs(F0[i]) / (atol + rtol * abs(y[i])) for i in range(n)), default=0.0)
    h = min(t_end * 1e-3, 0.1 / scale if scale > 0 else t_end * 1e-3)
    h = max(h, t_end * 1e-14)
    hmin = t_end * 1e-15

    while t < t_end:
        if res.steps + res.rejected >= max_steps:
            res.ok, res.note = False, f"step budget {max_steps} exhausted at t={t:.6g}"
            break
        if t + h > t_end:
            h = t_end - t
        try:
            solve = _make_solver(sysm.jac(y), h * _D, use_numpy)
        except Exception:               # singular W: shrink and retry
            h *= 0.25
            res.rejected += 1
            if h < hmin:
                res.ok, res.note = False, f"singular iteration matrix at t={t:.6g}"
                break
            continue
        k1 = solve(F0)
        ymid = [y[i] + 0.5 * h * k1[i] for i in range(n)]
        F1 = sysm.f(ymid)
        k2 = solve([F1[i] - k1[i] for i in range(n)])
        k2 = [k2[i] + k1[i] for i in range(n)]
        ynew = [y[i] + h * k2[i] for i in range(n)]
        F2 = sysm.f(ynew)
        k3 = solve([F2[i] - _E32 * (k2[i] - F1[i]) - 2.0 * (k1[i] - F0[i])
                    for i in range(n)])
        err = 0.0
        for i in range(n):
            e = abs(h / 6.0 * (k1[i] - 2.0 * k2[i] + k3[i]))
            e /= atol + rtol * max(abs(y[i]), abs(ynew[i]))
            if e > err:
                err = e
        if not math.isfinite(err):
            err = 1e30
        if err <= 1.0:
            tnew = t + h
            # continuous extension for any output times inside (t, tnew]
            while oi < len(outs) and outs[oi] <= tnew + 1e-12 * t_end:
                s = min(1.0, max(0.0, (outs[oi] - t) / h))
                c1 = s * (1.0 - s) / (1.0 - 2.0 * _D)
                c2 = s * (s - 2.0 * _D) / (1.0 - 2.0 * _D)
                res.times.append(outs[oi])
                res.trace.append({nm: y[i] + h * (c1 * k1[i] + c2 * k2[i])
                                  for nm, i in zip(rec_nm, rec_idx)})
                oi += 1
            t, y, F0 = tnew, ynew, F2
            res.steps += 1
            h *= min(5.0, max(0.2, 0.9 * err ** (-1.0 / 3.0))) if err > 0 else 5.0
        else:
            res.rejected += 1
            h *= max(0.1, 0.9 * err ** (-1.0 / 3.0))
            if h < hmin:
                res.ok, res.note = False, f"step size collapsed at t={t:.6g}"
                break

    res.final = {nm: y[i] for i, nm in enumerate(sysm.names)}
    return res
