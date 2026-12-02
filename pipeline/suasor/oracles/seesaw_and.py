"""Oracle plugin #1 - gate discovery / parameter search on the seesaw AND circuit.

Problem
-------
circuits/seesaw_and/ is the Qian & Winfree 2011 two-input seesaw AND motif. cases.json
defines the truth table (00/01/10/11 -> 0/0/0/1) with hi/lo bands on the reporter's final
concentration. This oracle asks: for a given set of rate constants and strand
concentrations, does the compiled Layer-1 CRN reproduce that truth table, and by how much
margin?

The published ("stock") parameter set passes, so it must never be used as a starting
point - a demonstration has to start from randomised or deliberately broken parameters and
show the search finding its own way back into the passing region. stock_candidate() is
provided for reference/comparison only.

NB: getting this oracle to agree with Layer 2 required fixing runners.rate_to_wolfram() -
ClassicDSD --text emits .NET floats like '5E-05', which Wolfram reads as 5*E - 5 = 8.59.
That bug, not an NDSolve-vs-Oslo stiffness disagreement, was behind the Layer-1 mismatch
noted in cases.json.

Candidate
---------
The tunable numeric parameters of the compiled Layer-1 CRN, auto-discovered rather than
hard-coded:

  * every distinct rate literal in the compiled network becomes one knob (rates that share
    a literal came from the same physical parameter - toehold bind, toehold unbind,
    threshold absorption - so they stay tied);
  * every initial concentration that is the SAME across all four truth-table cases becomes
    one knob (gates, threshold, fuel, reporter).

Deliberately NOT tunable: the two input concentrations (they vary per case - they are the
truth table's independent variable, and letting the search touch them would be cheating),
and the simulation end time.

Fitness
-------
Continuous signed margin, not pass/fail. Per case, with y = final reporter concentration:

    expect 1 :  m = (y  - hi) / scale
    expect 0 :  m = (lo -  y) / scale

so m >= 0 exactly when suasor.runners.classify() agrees with the expected logical value
(margins are in units of the hi-lo band width, so m = 1 means "right by a whole band").

    score = sum_i min(m_i, margin_cap) + tie_weight * min_i m_i

Summing gives every failing case its own gradient; capping each term stops an
over-satisfied case (case 11's margin reaches +8) from paying for a violation elsewhere.
`solved` is the real verdict and is computed with classify(), the same function the
notebook's truth table uses - the score only steers, it never decides.

Cost
----
One evaluation = one wolframscript process that solves all four cases: the species of each
case are suffixed (gateLc00, gateLc01, ...) so one Wolfram session can hold four
independent systems, which pays the ~1 s engine startup once instead of four times.
Measured ~1.3 s per evaluation, so a 250-evaluation search takes about 5 minutes.

Every evaluation's exact .wls, its stdout and its candidate.json are kept under
work_dir/<eval tag>/, so any point on any trajectory can be re-run by hand.
"""
from __future__ import annotations

import json
import math
import re
import shutil
import time
from pathlib import Path

from .. import massaction
from ..config import CIRCUITS_DIR, CRN_PKG_TOKEN, OUTPUTS_DIR
from ..runners import (_ts, classify, parse_dsd_text, parse_dsd_text_output,
                       rate_to_float, run_crn)
from ..search import Candidate, Eval, Param, ParamSpace

# --- friendly names for this circuit's knobs ---------------------------------
# Keyed by the literal / species name that ClassicDSD --text emits. Anything not listed
# still becomes a knob, just with a generated name - the search does not care.
RATE_ALIASES = {
    "5E-05": ("k_toehold_bind", "/nM/s"),    # shorttoeholdbind
    "26": ("k_toehold_unbind", "/s"),        # shorttoeholdunbind
    "(0.002 + 5E-05)": ("k_threshold", "/nM/s"),  # threshold absorption (long toehold)
}
CONC_ALIASES = {
    "thresholdL": ("c_threshold", "nM"),   # thresholdL(12*N) in seesawAND2I1O
    "gateL": ("c_gate_sum", "nM"),         # gateL(20*N) summation node X22
    "gateLU1": ("c_gate_out", "nM"),       # gateL(10*N) output node X48
    "signalU2": ("c_fuel", "nM"),          # signal(20*N) fuel strand
    "reporter": ("reporter_conc", "nM"),   # reporter(15*N)
}

# Bounds. Rates are log-scaled (two decades either side of the published value); the
# concentrations are linear in nM over a range a bench protocol could actually mix.
RATE_BOUNDS = {
    "k_toehold_bind": (5e-7, 5e-3),
    "k_toehold_unbind": (0.26, 260.0),
    "k_threshold": (2e-5, 2e-1),
}
CONC_BOUNDS = {
    "c_threshold": (5.0, 250.0),
    "c_gate_sum": (10.0, 250.0),
    "c_gate_out": (10.0, 250.0),
    "c_fuel": (0.0, 250.0),
    "reporter_conc": (10.0, 250.0),
}
DEFAULT_RATE_BOUNDS = (1e-7, 1e3)
DEFAULT_CONC_BOUNDS = (0.0, 250.0)

_CASE_SUFFIX = {"00": "c00", "01": "c01", "10": "c10", "11": "c11"}


def _wl_num(v: float) -> str:
    """Format a Python float as a Wolfram literal.

    Wolfram has no 'e'/'E' exponent syntax - 'E' is Euler's number and 'e' an undefined
    symbol, so '5e-05' would silently evaluate to 5*e - 5. The only correct form is '*^'.
    """
    s = f"{v:.10g}"
    m = re.fullmatch(r"([-+]?[\d.]+)[eE]([-+]?\d+)", s)
    return f"{m.group(1)}*^{int(m.group(2))}" if m else s


def _species_in(side: str) -> list[str]:
    """Species names in an additive Wolfram term list ('2 sp5 + Output')."""
    out = []
    for t in side.split("+"):
        t = t.strip()
        if not t or t == "0":
            continue
        m = re.match(r"(?:\d+\s+)?([A-Za-z][A-Za-z0-9]*)$", t)
        if m:
            out.append(m.group(1))
    return out


def _suffix_side(side: str, species: set[str], suffix: str) -> str:
    """Append `suffix` to every species token in an additive term list."""
    def sub(m):
        return m.group(0) + suffix if m.group(0) in species else m.group(0)
    return re.sub(r"[A-Za-z][A-Za-z0-9]*", sub, side)


class SeesawAndOracle:
    """See module docstring. Satisfies suasor.search.Oracle."""

    name = "seesaw_and/crn_truth_table"

    def __init__(self, circuit: str = "seesaw_and", work_dir: Path | None = None,
                 tie_weight: float = 0.05, margin_cap: float = 1.0,
                 fail_score: float = -1000.0, keep_all_evals: bool = True,
                 backend: str = "wolfram", compiled_text: dict | None = None,
                 rtol: float = 1e-6, atol: float = 1e-9):
        """keep_all_evals=False deletes each evaluation's directory once it has been read,
        keeping only the trajectory JSON - for long runs where thousands of .wls/stdout
        pairs are not worth the disk. Default True: the audit trail is the point.

        backend        "wolfram" (default, unchanged): each evaluation is one
                       wolframscript process, Layer 1 proper. "python": the same network
                       is integrated in-process by suasor.massaction - no engine start-up,
                       no licence, no external tool.
        compiled_text  {case name: stdout of `ClassicDSD --text`} to build the network
                       from a saved dump instead of calling ClassicDSD (tests, machines
                       without the tool). Default None: compile with ClassicDSD.
        rtol, atol     tolerances of the in-process integrator (python backend only).
        """
        if backend not in ("wolfram", "python"):
            raise ValueError(f"backend must be 'wolfram' or 'python', got {backend!r}")
        self.backend = backend
        self.compiled_text = compiled_text
        self.rtol, self.atol = rtol, atol
        self.circuit_dir = CIRCUITS_DIR / circuit
        self.cases_cfg = json.loads((self.circuit_dir / "cases.json").read_text(encoding="utf-8"))
        self.hi = float(self.cases_cfg["high"])
        self.lo = float(self.cases_cfg["low"])
        self.scale = max(self.hi - self.lo, 1e-9)
        self.tie_weight = tie_weight
        self.margin_cap = margin_cap
        self.fail_score = fail_score
        self.keep_all_evals = keep_all_evals
        self.n_evals = 0

        self.work_dir = work_dir or (OUTPUTS_DIR / f"opt_{circuit}_{_ts()}")
        self.work_dir.mkdir(parents=True, exist_ok=True)

        self._compile_cases()
        self._build_space()

    # -- setup ---------------------------------------------------------------

    def _compile_cases(self) -> None:
        """Compile each truth-table case's .dna to a CRN once, via ClassicDSD --text.

        The topology is identical across cases; only the two input concentrations differ,
        which is how the input species are identified (rather than assumed).
        """
        tmpl = (self.circuit_dir / "dsd.dna").read_text(encoding="utf-8")
        stage = self.work_dir / "compiled"
        stage.mkdir(exist_ok=True)
        self.cases: list[dict] = []
        for case in self.cases_cfg["cases"]:
            inst = tmpl
            for k, v in case["subs"].items():
                inst = inst.replace(f"@@{k}@@", str(v))
            leftover = re.findall(r"@@\w+@@", inst)
            if leftover:
                raise RuntimeError(f"case {case['name']}: unsubstituted tokens {leftover}")
            dna = stage / f"{case['name']}.dna"
            dna.write_text(inst, encoding="utf-8")
            if self.compiled_text is not None:
                crn = parse_dsd_text_output(self.compiled_text[case["name"]])
            else:
                crn = parse_dsd_text(dna)
            self.cases.append({"name": case["name"], "expect": case["expect"],
                               "subs": case["subs"], "crn": crn})

        ref = self.cases[0]["crn"]
        self.t_end = ref["t_end"]
        self.output_species = ref["output_species"]
        self.reactions = ref["reactions"]

        # every species mentioned anywhere, for the per-case renaming
        self.species: set[str] = set()
        for r in self.reactions:
            self.species.update(_species_in(r["lhs"]))
            self.species.update(_species_in(r["rhs"]))
        for c in self.cases:
            for sp, _ in c["crn"]["concs"]:
                self.species.add(sp)
        self.species.add(self.output_species)

        # concentrations that vary across cases are the inputs -> not tunable
        per_case = {c["name"]: dict(c["crn"]["concs"]) for c in self.cases}
        all_sp = sorted({sp for d in per_case.values() for sp in d})
        self.input_species = sorted(
            sp for sp in all_sp
            if len({per_case[c["name"]].get(sp) for c in self.cases}) > 1)
        self.fixed_concs = {sp: per_case[self.cases[0]["name"]][sp]
                            for sp in all_sp if sp not in self.input_species}
        self.case_inputs = {c["name"]: {sp: per_case[c["name"]][sp]
                                        for sp in self.input_species}
                            for c in self.cases}

        # sanity: topology must really be identical across cases
        for c in self.cases[1:]:
            if c["crn"]["reactions"] != self.reactions:
                raise RuntimeError("compiled reaction topology differs between truth-table "
                                   "cases - the single-script evaluator assumes it does not")

    def _build_space(self) -> None:
        """Auto-discover the knobs: distinct rate literals + case-invariant concentrations."""
        params: list[Param] = []
        self.rate_knob: dict[str, str] = {}   # compiled literal -> knob name
        self.conc_knob: dict[str, str] = {}   # species name -> knob name
        self.stock: Candidate = {}

        literals: list[str] = []
        for r in self.reactions:
            for key in ("kf", "kr"):
                lit = r.get(key)
                if lit is not None and lit not in literals:
                    literals.append(lit)

        for i, lit in enumerate(literals):
            alias, unit = RATE_ALIASES.get(lit, (f"k_rate{i + 1}", ""))
            low, high = RATE_BOUNDS.get(alias, DEFAULT_RATE_BOUNDS)
            val = rate_to_float(lit)
            low, high = min(low, val), max(high, val)
            params.append(Param(alias, low, high, log=True, unit=unit))
            self.rate_knob[lit] = alias
            self.stock[alias] = val

        for sp, amt in sorted(self.fixed_concs.items()):
            alias, unit = CONC_ALIASES.get(sp, (f"c_{sp}", "nM"))
            low, high = CONC_BOUNDS.get(alias, DEFAULT_CONC_BOUNDS)
            val = rate_to_float(str(amt))
            low, high = min(low, val), max(high, val)
            params.append(Param(alias, low, high, log=False, unit=unit))
            self.conc_knob[sp] = alias
            self.stock[alias] = val

        self.space = ParamSpace(params)

    # -- the published ("stock") parameter set --------------------------------

    def stock_candidate(self) -> Candidate:
        """The values ClassicDSD compiled from the published .dna. NOT a solution to this
        oracle - see the module docstring."""
        return dict(self.stock)

    # -- hooks a derived oracle overrides ------------------------------------
    # The first oracle reads every rate and concentration straight from the candidate.
    # An oracle whose candidate is something else (sequences, say) overrides these four
    # methods and inherits compilation, both simulation backends and the margin maths.

    def rate_value(self, cand: Candidate, literal: str) -> float:
        """Numeric value of the compiled rate token `literal` for this candidate."""
        return cand[self.rate_knob[literal]]

    def conc_value(self, cand: Candidate, species: str) -> float:
        """Initial concentration of a case-invariant species for this candidate."""
        return cand[self.conc_knob[species]]

    def extra_reactions(self, cand: Candidate) -> list[dict]:
        """Reactions to add to the compiled network, as parse_dsd_text-style dicts with
        NUMERIC kf/kr: {"kind", "lhs", "rhs", "kf": float, "kr": float | None}."""
        return []

    def sim_cases(self) -> list[dict]:
        """Cases to simulate: [{"name", "expect", "inputs": {species: amount}}]. The
        truth-table cases by default; a derived oracle may append more."""
        return [{"name": c["name"], "expect": c["expect"],
                 "inputs": self.case_inputs[c["name"]]} for c in self.cases]

    # -- evaluation ----------------------------------------------------------

    def _wls(self, cand: Candidate, trace_case: str | None = None) -> str:
        """One Wolfram script holding all four cases as independent species sets."""
        blocks = [f'Get["{CRN_PKG_TOKEN}"];',
                  "(* suasor optimizer: seesaw AND, four truth-table cases in one session. *)",
                  f"tEnd = {self.t_end};"]
        extra = self.extra_reactions(cand)
        for case in self.sim_cases():
            cn = case["name"]
            sx = _CASE_SUFFIX.get(cn, "c" + re.sub(r"[^A-Za-z0-9]", "", cn))
            lines = []
            for r in self.reactions:
                lhs = _suffix_side(r["lhs"], self.species, sx)
                rhs = _suffix_side(r["rhs"], self.species, sx)
                kf = _wl_num(self.rate_value(cand, r["kf"]))
                if r["kind"] == "revrxn":
                    kr = _wl_num(self.rate_value(cand, r["kr"]))
                    lines.append(f"  CRNSimulator`revrxn[{lhs}, {rhs}, {kf}, {kr}]")
                else:
                    lines.append(f"  CRNSimulator`rxn[{lhs}, {rhs}, {kf}]")
            for r in extra:
                lhs = _suffix_side(r["lhs"], self.species, sx)
                rhs = _suffix_side(r["rhs"], self.species, sx)
                if r["kind"] == "revrxn":
                    lines.append(f"  CRNSimulator`revrxn[{lhs}, {rhs}, {_wl_num(r['kf'])}, "
                                 f"{_wl_num(r['kr'])}]   (* added by the oracle *)")
                else:
                    lines.append(f"  CRNSimulator`rxn[{lhs}, {rhs}, {_wl_num(r['kf'])}]"
                                 f"   (* added by the oracle *)")
            for sp, amt in sorted(self.fixed_concs.items()):
                lines.append(f"  CRNSimulator`conc[{sp}{sx}, "
                             f"{_wl_num(self.conc_value(cand, sp))}]")
            for sp, amt in sorted(case["inputs"].items()):
                lines.append(f"  CRNSimulator`conc[{sp}{sx}, {amt}]   (* input, fixed *)")
            out = f"{self.output_species}{sx}"
            blocks.append(f"(* ---- case {cn} (expect {case['expect']}) ---- *)\n"
                          f"rsys{sx} = {{\n" + ",\n".join(lines) + "\n};\n"
                          f"sol{sx} = CRNSimulator`SimulateRxnsys[rsys{sx}, tEnd];\n"
                          f'Print["FINAL\\tyout_{cn}\\t", ({out}[tEnd] /. sol{sx})];')
            if trace_case == cn:
                blocks.append(f'Print["TRACE_HEADER\\tTime\\tyout"];\n'
                              f'Do[Print["TRACE\\t", N[tt], "\\t", ({out}[tt] /. sol{sx})], '
                              f"{{tt, 0, tEnd, tEnd/50}}];")
        return "\n".join(blocks) + "\n"

    def network(self, cand: Candidate, case: dict) -> tuple[list, dict]:
        """(reactions, initial concentrations) of one case as suasor.massaction input:
        the compiled network with this candidate's rates and concentrations, plus
        extra_reactions(). The same model _wls() writes for Wolfram."""
        rx = massaction.reactions_from_crn(
            self.reactions, lambda tok: self.rate_value(cand, tok))
        rx += massaction.reactions_from_crn(self.extra_reactions(cand), float)
        y0 = {sp: float(self.conc_value(cand, sp)) for sp in sorted(self.fixed_concs)}
        for sp, amt in case["inputs"].items():
            y0[sp] = rate_to_float(str(amt))
        return rx, y0

    def simulate(self, candidate: Candidate, run_dir: Path | None = None,
                 trace_case: str | None = None, backend: str | None = None) -> dict:
        """Final output concentration of every case for this candidate.

        Returns {"finals": {"yout_<case>": value}, "seconds", "notes", "backend"} with
        the same `finals` keys from either backend, so evaluate() does not care which
        integrator ran. With the wolfram backend `run_dir` must be given; it receives
        crn.wls and the tool output exactly as before.
        """
        backend = backend or self.backend
        if backend == "wolfram":
            (run_dir / "crn.wls").write_text(self._wls(candidate, trace_case),
                                             encoding="utf-8")
            res = run_crn(run_dir, run_dir)
            return {"finals": res.get("finals") or {}, "seconds": res.get("seconds"),
                    "notes": res.get("notes") or [], "backend": "wolfram",
                    "trace": res.get("trace")}
        t0 = time.time()
        finals, notes, trace = {}, [], None
        t_end = float(self.t_end)
        for case in self.sim_cases():
            rx, y0 = self.network(candidate, case)
            outs = ([t_end * i / 50 for i in range(51)]
                    if trace_case == case["name"] else None)
            r = massaction.integrate(rx, y0, t_end, rtol=self.rtol, atol=self.atol,
                                     outputs=outs, record=[self.output_species])
            if not r.ok:
                notes.append(f"case {case['name']}: integrator failed ({r.note})")
                continue
            finals[f"yout_{case['name']}"] = r.final.get(self.output_species, 0.0)
            if outs:
                trace = [{"Time": t, "yout": row[self.output_species]}
                         for t, row in zip(r.times, r.trace)]
        return {"finals": finals, "seconds": round(time.time() - t0, 3), "notes": notes,
                "backend": "python", "trace": trace}

    def margins(self, finals: dict) -> tuple[list[dict], list]:
        """Per truth-table case: the row that goes into Eval.detail and the signed noise
        margin in band widths (None if the case has no final value). m >= 0 exactly when
        runners.classify() agrees with the expected logical value."""
        rows, margins = [], []
        for case in self.cases:
            cn = case["name"]
            y = finals.get(f"yout_{cn}")
            logical = classify(y, self.hi, self.lo)
            if y is None:
                m = None
            elif case["expect"] == 1:
                m = (y - self.hi) / self.scale
            else:
                m = (self.lo - y) / self.scale
            rows.append({"case": cn, "expect": case["expect"],
                         "y": None if y is None else round(y, 5),
                         "logical": logical, "ok": logical == case["expect"],
                         "margin": None if m is None else round(m, 4)})
            margins.append(m)
        return rows, margins

    def evaluate(self, candidate: Candidate, trace_case: str | None = None,
                 label: str | None = None) -> Eval:
        self.n_evals += 1
        tag = re.sub(r"[^A-Za-z0-9._-]", "_", label) if label else f"eval{self.n_evals:04d}"
        run_dir = self.work_dir / tag
        if self.backend == "wolfram" or self.keep_all_evals:
            run_dir.mkdir(parents=True, exist_ok=True)
            (run_dir / "candidate.json").write_text(json.dumps(candidate, indent=2),
                                                    encoding="utf-8")

        res = self.simulate(candidate, run_dir, trace_case)
        finals = res.get("finals") or {}
        if self.backend == "python" and self.keep_all_evals:
            (run_dir / "finals.json").write_text(json.dumps(finals, indent=2),
                                                 encoding="utf-8")

        rows, margins = self.margins(finals)

        detail = {"cases": rows, "run_dir": str(run_dir),
                  "seconds": res.get("seconds"), "notes": res.get("notes") or []}
        if not self.keep_all_evals:
            shutil.rmtree(run_dir, ignore_errors=True)
            detail["run_dir"] = None

        if any(m is None for m in margins):
            missing = [r["case"] for r in rows if r["y"] is None]
            detail["error"] = f"no final value for case(s) {missing} - Layer 1 did not solve"
            # Say WHY, or a systematic tooling failure looks like a bad region of the
            # parameter space. Running several searches at once exhausts the Wolfram Engine
            # licence, and every evaluation then scores fail_score with no other clue.
            err = (run_dir / "crn.stderr.txt")
            stderr = err.read_text(encoding="utf-8", errors="replace").strip() if err.is_file() else ""
            if stderr:
                detail["stderr_excerpt"] = " ".join(stderr.split())[:300]
                if "license" in stderr.lower() or "activate" in stderr.lower():
                    detail["error"] += (" - WOLFRAM LICENCE PROBLEM, not a bad candidate "
                                        "(are several wolframscript jobs running at once?)")
            return Eval(score=self.fail_score, solved=False, detail=detail)

        # Score = sum of per-case margins, each capped at `margin_cap` band-widths, plus a
        # small tie-break on the worst case.
        #
        # Summing (rather than taking the min) means EVERY failing case contributes its own
        # gradient, so a candidate that repairs one of three broken cases is rewarded for
        # it. Capping means a case that is already comfortably right stops earning credit,
        # so the search cannot buy a violation elsewhere by over-driving case 11 - which is
        # exactly what a plain sum or mean would let it do (case 11's raw margin reaches
        # +8 band-widths, dwarfing the +-1 that decides the other three). The tie-break
        # term keeps pushing the worst case outward once everything is satisfied and the
        # capped sum has saturated.
        min_m = min(margins)
        mean_m = sum(margins) / len(margins)
        capped = sum(min(m, self.margin_cap) for m in margins)
        score = capped + self.tie_weight * min_m
        solved = all(r["ok"] for r in rows)
        detail.update({"capped_sum": round(capped, 4),
                       "min_margin": round(min_m, 4), "mean_margin": round(mean_m, 4),
                       "table": "".join(str(r["logical"]) if r["logical"] is not None else "?"
                                        for r in rows),
                       "n_ok": sum(r["ok"] for r in rows)})
        if not math.isfinite(score):
            return Eval(score=self.fail_score, solved=False, detail=detail)
        return Eval(score=score, solved=solved, detail=detail)

    # -- reporting -----------------------------------------------------------

    def describe_problem(self) -> str:
        lines = [f"oracle          : {self.name}",
                 f"circuit dir     : {self.circuit_dir}",
                 f"truth table     : " + ", ".join(
                     f"{c['name']}->{c['expect']}" for c in self.cases),
                 f"bands           : logical 1 if y >= {self.hi} nM, 0 if y <= {self.lo} nM",
                 f"sim end time    : {self.t_end} s (fixed)",
                 f"output species  : {self.output_species}",
                 f"reactions       : {len(self.reactions)}",
                 f"inputs (fixed)  : " + ", ".join(
                     f"{sp}={'/'.join(str(self.case_inputs[c['name']][sp]) for c in self.cases)}"
                     for sp in self.input_species),
                 f"tunable knobs   : {len(self.space)}"]
        for p in self.space.params:
            lines.append(f"   {p.name:18} stock={self.stock[p.name]:<10.6g} "
                         f"range=[{p.low:g}, {p.high:g}]"
                         f"{' log' if p.log else '   '}  {p.unit}")
        return "\n".join(lines)

    def print_case_table(self, ev: Eval, title: str = "") -> None:
        print(f"    {title}")
        print(f"      {'case':5} {'expect':>6} {'y (nM)':>10} {'logical':>7} "
              f"{'margin':>8}  ok")
        for r in ev.detail.get("cases", []):
            print(f"      {r['case']:5} {r['expect']:>6} {str(r['y']):>10} "
                  f"{str(r['logical']):>7} {str(r['margin']):>8}  "
                  f"{'yes' if r['ok'] else 'NO'}")
        if "min_margin" in ev.detail:
            print(f"      score={ev.score:.4f}  min_margin={ev.detail['min_margin']}  "
                  f"solved={ev.solved}")
        if ev.detail.get("error"):
            print(f"      ERROR: {ev.detail['error']}")
