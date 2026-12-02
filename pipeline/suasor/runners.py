"""Layer-1 (CRNSimulator) and Layer-2 (ClassicDSD) runners, trace comparison and
truth-table checking.

Extracted from pipeline/orchestrator.ipynb (sections 3-8) with no behavioural changes, so
that the optimizer can call run_crn() hundreds of times without going through notebook
cells. The notebook now imports from here.
"""
from __future__ import annotations

import csv
import datetime
import re
import shutil
import subprocess
import time
from pathlib import Path

from .config import (CRN_PKG_TOKEN, CRN_SIM_PKG, CRN_TIMEOUT, DSD_TIMEOUT,
                     WOLFRAMSCRIPT, classic_dsd_cmd, classic_dsd_env)


def _ts() -> str:
    return datetime.datetime.now().strftime("%Y%m%d_%H%M%S")


# =============================================================================
# Layer 1 - Wolfram Engine / CRNSimulator
# =============================================================================

def _wlf(s: str) -> float:
    """Wolfram prints sci-notation with '*^': 1.4971e-18 -> 1.4971*^-18, 1e6 -> 1.*^6."""
    return float(s.strip().replace("*^", "e"))


def run_crn(circuit_dir: Path, run_dir: Path) -> dict:
    src = circuit_dir / "crn.wls"
    res = {"layer": "crn", "ran": False, "ok": False, "notes": []}
    if not src.is_file():
        res["notes"].append("no crn.wls - Layer 1 skipped")
        return res

    script = src.read_text(encoding="utf-8")
    if CRN_PKG_TOKEN in script:
        script = script.replace(CRN_PKG_TOKEN, CRN_SIM_PKG.as_posix())
    else:
        res["notes"].append(f"warning: {CRN_PKG_TOKEN} not found in crn.wls; running as-is")
    gen = run_dir / "crn.generated.wls"
    gen.write_text(script, encoding="utf-8")

    t0 = time.time()
    try:
        proc = subprocess.run([WOLFRAMSCRIPT, "-file", str(gen)],
                              capture_output=True, text=True, timeout=CRN_TIMEOUT)
    except subprocess.TimeoutExpired:
        res["notes"].append(f"TIMEOUT after {CRN_TIMEOUT}s")
        return res
    except OSError as e:
        # wolframscript missing or not executable: report it as a layer that did not run,
        # the same way a missing crn.wls is reported, instead of crashing the caller.
        res["notes"].append(f"could not launch wolframscript ({WOLFRAMSCRIPT}): {e}")
        res["tool_missing"] = True
        return res
    res["ran"] = True
    res["seconds"] = round(time.time() - t0, 1)
    res["returncode"] = proc.returncode
    (run_dir / "crn.stdout.txt").write_text(proc.stdout, encoding="utf-8")
    (run_dir / "crn.stderr.txt").write_text(proc.stderr, encoding="utf-8")

    finals, header, trace = {}, None, []
    for line in proc.stdout.splitlines():
        parts = line.rstrip("\n").split("\t")
        if parts[0] == "FINAL" and len(parts) >= 3:
            try:
                finals[parts[1]] = _wlf(parts[2])
            except ValueError:
                pass
        elif parts[0] == "TRACE_HEADER":
            header = parts[1:]
        elif parts[0] == "TRACE" and header:
            try:
                trace.append({header[i]: _wlf(parts[1 + i]) for i in range(len(header))})
            except (ValueError, IndexError):
                pass
    res["finals"] = finals
    res["trace_header"] = header
    res["trace"] = trace

    if header and trace:
        with (run_dir / "crn.trace.tsv").open("w", newline="", encoding="utf-8") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(header)
            for r in trace:
                w.writerow([r[h] for h in header])

    if proc.returncode != 0 and not trace:
        res["notes"].append(f"wolframscript rc={proc.returncode}, no trace parsed "
                            f"- see crn.stderr.txt")
    else:
        res["ok"] = bool(trace) or bool(finals)
    return res


# =============================================================================
# Layer 2 - Visual DSD / ClassicDSD.exe
# =============================================================================

def run_dsd(circuit_dir: Path, run_dir: Path) -> dict:
    src = circuit_dir / "dsd.dna"
    res = {"layer": "dsd", "ran": False, "ok": False, "notes": []}
    if not src.is_file():
        res["notes"].append("no dsd.dna - Layer 2 skipped")
        return res

    # The CLI --simulator flag is INERT in this ClassicDSD build: CliLibrary/program.fs
    # (~line 200) shadows the updated settings with the originals unless --multicore is
    # set, so simulator choice must live in the .dna as `directive simulator
    # deterministic`. We pass --simulator on the CLI anyway (harmless, works if they fix
    # the build) AND inject the directive into the run-dir copy if the source lacks it.
    text = src.read_text(encoding="utf-8")
    if re.search(r"(?im)^\s*directive\s+simulator\b", text):
        injected = False
    else:
        lines = text.splitlines()
        ins = 0
        for i, ln in enumerate(lines):
            if re.match(r"\s*directive\b", ln):
                ins = i + 1
        lines.insert(ins, "directive simulator deterministic")
        text = "\n".join(lines) + "\n"
        injected = True

    local = run_dir / "dsd.dna"
    local.write_text(text, encoding="utf-8")
    if injected:
        res["notes"].append("injected 'directive simulator deterministic' - source dsd.dna "
                            "lacked it (CLI --simulator flag is inert in this build)")
    sim_dir = run_dir / "dsd_simulation"
    if sim_dir.exists():
        shutil.rmtree(sim_dir)

    t0 = time.time()
    try:
        proc = subprocess.run(classic_dsd_cmd() + ["--simulate", "--simulator",
                                                   "deterministic", str(local)],
                              capture_output=True, text=True, timeout=DSD_TIMEOUT,
                              cwd=str(run_dir), env=classic_dsd_env())
    except subprocess.TimeoutExpired:
        res["notes"].append(f"TIMEOUT after {DSD_TIMEOUT}s")
        return res
    except OSError as e:
        res["notes"].append(f"could not launch ClassicDSD ({classic_dsd_cmd()}): {e}")
        res["tool_missing"] = True
        return res
    res["ran"] = True
    res["seconds"] = round(time.time() - t0, 1)
    res["returncode"] = proc.returncode
    (run_dir / "dsd.stdout.txt").write_text(proc.stdout, encoding="utf-8")
    (run_dir / "dsd.stderr.txt").write_text(proc.stderr, encoding="utf-8")

    det = sim_dir / "deterministic.tsv"
    sto = sim_dir / "stochastic.tsv"
    produced = sorted(p.name for p in sim_dir.glob("*.tsv")) if sim_dir.exists() else []
    res["produced_files"] = produced

    if not det.is_file():
        if sto.is_file():
            res["notes"].append("BUG: got stochastic.tsv, not deterministic.tsv - "
                                "--simulator deterministic did not take")
        else:
            res["notes"].append(f"no deterministic.tsv; sim dir has {produced or 'nothing'} "
                                f"(rc={proc.returncode}) - see dsd.stderr.txt")
        return res

    header, trace = _read_table(det)
    shutil.copyfile(det, run_dir / "dsd.trace.tsv")
    res["trace_header"] = header
    res["trace"] = trace
    res["finals"] = {h: trace[-1][h] for h in header if h != "Time"} if trace else {}

    # sanity: deterministic output should be smooth, not integer stochastic jumps
    res["looks_continuous"] = _looks_continuous(trace, header)
    if not res["looks_continuous"]:
        res["notes"].append("WARNING: trace values look integer-quantised - is this really "
                            "deterministic?")
    res["ok"] = bool(trace)
    return res


# =============================================================================
# Table parsing & comparison
# =============================================================================

def _read_table(path: Path):
    """Return (headers, rows) for a .tsv/.csv trace. First column assumed to be Time."""
    raw = [ln for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    if not raw:
        return [], []
    delim = "\t" if "\t" in raw[0] else ","
    rows = list(csv.reader(raw, delimiter=delim))
    header = [h.strip() for h in rows[0]]
    out = []
    for r in rows[1:]:
        if len(r) != len(header):
            continue
        try:
            out.append({header[i]: float(r[i]) for i in range(len(header))})
        except ValueError:
            continue
    return header, out


def _looks_continuous(trace, header, min_distinct=8) -> bool:
    """Heuristic: a deterministic trace has many distinct non-integer values per species."""
    if len(trace) < min_distinct:
        return False
    for h in header:
        if h == "Time":
            continue
        vals = [r[h] for r in trace]
        distinct = len(set(round(v, 9) for v in vals))
        non_integer = any(abs(v - round(v)) > 1e-6 for v in vals)
        if distinct >= min_distinct and non_integer:
            return True
    return False


def _interp(trace, tcol, ycol, t):
    xs = [r[tcol] for r in trace]
    ys = [r[ycol] for r in trace]
    if t <= xs[0]:
        return ys[0]
    if t >= xs[-1]:
        return ys[-1]
    lo, hi = 0, len(xs) - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if xs[mid] <= t:
            lo = mid
        else:
            hi = mid
    span = xs[hi] - xs[lo]
    if span == 0:
        return ys[lo]
    return ys[lo] + (t - xs[lo]) / span * (ys[hi] - ys[lo])


def compare_traces(actual, act_hdr, expected, exp_hdr, colmap, rtol=0.05, atol=0.02, n=40):
    """colmap: {expected_col: actual_col}. Resample both onto n points across the
    overlapping time range, report worst abs/rel error per mapped column."""
    if not actual or not expected:
        return {"ok": False, "reason": "empty trace", "columns": {}}
    a_t = [r["Time"] for r in actual]
    e_t = [r["Time"] for r in expected]
    t0, t1 = max(a_t[0], e_t[0]), min(a_t[-1], e_t[-1])
    if t1 <= t0:
        return {"ok": False,
                "reason": f"no time overlap (a:{a_t[0]}-{a_t[-1]} e:{e_t[0]}-{e_t[-1]})",
                "columns": {}}
    grid = [t0 + (t1 - t0) * i / (n - 1) for i in range(n)]
    cols, all_ok = {}, True
    for ecol, acol in colmap.items():
        if ecol not in exp_hdr or acol not in act_hdr:
            cols[ecol] = {"ok": False, "reason": f"missing col (exp {ecol!r} / act {acol!r})"}
            all_ok = False
            continue
        max_abs = max_rel = 0.0
        for t in grid:
            av = _interp(actual, "Time", acol, t)
            ev = _interp(expected, "Time", ecol, t)
            d = abs(av - ev)
            max_abs = max(max_abs, d)
            max_rel = max(max_rel, d / (abs(ev) + 1e-12))
        ok = (max_abs <= atol) or (max_rel <= rtol)
        cols[ecol] = {"ok": ok, "max_abs": round(max_abs, 5), "max_rel": round(max_rel, 4),
                      "actual_col": acol}
        all_ok = all_ok and ok
    return {"ok": all_ok, "rtol": rtol, "atol": atol, "columns": cols}


def check_truth_table(finals: dict, spec: dict):
    """spec: {"hi": {species: min_val}, "lo": {species: max_val}}. Species not present in
    `finals` are skipped (the spec is a union over both layers' naming). Fails if nothing
    matched."""
    detail, ok, matched = {}, True, 0
    for sp, lo in spec.get("hi", {}).items():
        if sp not in finals:
            continue
        matched += 1
        p = finals[sp] >= lo
        detail[sp] = {"want": f">={lo}", "got": round(finals[sp], 4), "ok": p}
        ok = ok and p
    for sp, hi in spec.get("lo", {}).items():
        if sp not in finals:
            continue
        matched += 1
        p = finals[sp] <= hi
        detail[sp] = {"want": f"<={hi}", "got": round(finals[sp], 4), "ok": p}
        ok = ok and p
    if matched == 0:
        return {"ok": False, "detail": {"_": "no spec species found in finals"}}
    return {"ok": ok, "detail": detail}


# =============================================================================
# Truth-table (multi-case) circuits
# =============================================================================

_WL_SANI: dict[str, str] = {}


def _wl_sym(name: str) -> str:
    """Map a DSD/--text species token to a legal Wolfram symbol (no underscores etc.)."""
    if name not in _WL_SANI:
        s = re.sub(r"[^A-Za-z0-9]", "U", name)
        if not s[:1].isalpha():
            s = "S" + s
        _WL_SANI[name] = s
    return _WL_SANI[name]


def _parse_side(side: str) -> str:
    """'2 sp5 + Output' -> an additive Wolfram term list."""
    terms = []
    for t in side.split("+"):
        t = t.strip()
        if not t:
            continue
        m = re.match(r"(?:(\d+)\s+)?(\S+)$", t)
        coeff, sp = m.group(1), _wl_sym(m.group(2))
        terms.append(sp if not coeff or coeff == "1" else f"{coeff} {sp}")
    return " + ".join(terms) if terms else "0"


_RATE_SAFE = re.compile(r"[-+0-9.eE()* /^]+")
_EXPONENT = re.compile(r"(\d(?:\.\d*)?)[eE]([-+]?)0*(\d+)")


def rate_to_wolfram(s: str) -> str:
    """Normalise a --text rate token to a Wolfram-safe literal.

    ClassicDSD --text emits .NET float formatting: '5E-05', '26', '(0.002 + 5E-05)'.
    BEWARE: 'E' is NOT an exponent marker in Wolfram - it is Euler's number, so Wolfram
    reads '5E-05' as 5*E - 5 = 8.5914 and '(0.002 + 5E-05)' as 8.5934. Lowercase 'e' is
    just as bad. Wolfram's only scientific-notation syntax is '*^'. Every exponent token
    therefore has to be rewritten:

        5E-05           -> 5*^-5
        (0.002 + 5E-05) -> (0.002 + 5*^-5)
        26              -> 26          (unchanged)

    (This was the cause of the Layer-1 / Layer-2 seesaw mismatch originally recorded in
    circuits/seesaw_and/cases.json as an NDSolve-vs-Oslo solver disagreement: the derived
    Layer-1 CRN was running toehold rates of 8.59 /nM/s instead of 5e-5.)
    """
    s = s.strip()
    if not _RATE_SAFE.fullmatch(s):
        return s
    # A '+' exponent sign is dropped: '1E+15' -> '1*^15'. Wolfram's *^ takes a bare or a
    # negative integer, and '1*^+15' is not guaranteed to parse as one number.
    return _EXPONENT.sub(
        lambda m: f"{m.group(1)}*^{'-' if m.group(2) == '-' else ''}{m.group(3)}", s)


def rate_to_float(s: str) -> float:
    """Numeric value of a --text rate token. Python reads '5E-05' and '(0.002 + 5E-05)'
    correctly, so this is an arithmetic eval guarded to numeric characters only."""
    s = s.strip()
    if not _RATE_SAFE.fullmatch(s):
        raise ValueError(f"non-numeric rate token: {s!r}")
    return float(eval(s.replace("*^", "e"), {"__builtins__": {}}, {}))


_rate = rate_to_wolfram  # notebook-compatible alias


def parse_dsd_text(dsd_file: Path) -> dict:
    """Run ClassicDSD --text on dsd_file and return the compiled CRN as structured data:
    {"reactions": [...], "concs": [(species, amount), ...], "t_end": str,
     "output_species": str}.

    Reactions are dicts: {"kind": "rxn"|"revrxn", "lhs": str, "rhs": str, "kf": str,
    "kr": str|None}. This is the structural half of crn_wls_from_dsd_text() split out so
    that callers (e.g. the optimizer's oracle) can rewrite rates and concentrations before
    emitting Wolfram.

    Rate and concentration values are the RAW --text tokens ('5E-05', '(0.002 + 5E-05)').
    Convert with rate_to_wolfram() before emitting Wolfram or rate_to_float() to get a
    number - do not interpolate them into a .wls directly, see rate_to_wolfram's docstring.
    """
    try:
        proc = subprocess.run(classic_dsd_cmd() + ["--text", str(dsd_file)],
                              capture_output=True, text=True, timeout=DSD_TIMEOUT,
                              env=classic_dsd_env())
    except OSError as e:
        raise RuntimeError(f"could not launch ClassicDSD ({classic_dsd_cmd()}): {e}") from e
    return parse_dsd_text_output(proc.stdout, proc.stderr)


def parse_dsd_text_output(txt: str, stderr: str = "") -> dict:
    """Parse the stdout of `ClassicDSD --text` (see parse_dsd_text). Split out so that a
    saved --text dump can be parsed without the tool, e.g. in tests."""
    m = re.search(r"plots\s*=\s*\[([^\];]+)", txt)
    out_sp = _wl_sym(m.group(1).split(";")[0].strip()) if m else None
    m = re.search(r"final\s*=\s*([0-9.eE+-]+)", txt)
    t_end = m.group(1) if m else "100000"

    concs, rxns = [], []
    for ln in txt.splitlines():
        ln = ln.strip()
        if not ln.startswith("|"):
            continue
        body = ln[1:].strip()
        m = re.match(r"([0-9][0-9.eE+-]*)\s+(\S+)$", body)
        if m:
            concs.append((_wl_sym(m.group(2)), m.group(1)))
            continue
        m = re.match(r"(.+?)\s*<->\{(.+?)\}\{(.+?)\}\s*(.+)$", body)
        if m:
            r, kf, kr, p = m.groups()
            rxns.append({"kind": "revrxn", "lhs": _parse_side(r), "rhs": _parse_side(p),
                         "kf": kf.strip(), "kr": kr.strip()})
            continue
        m = re.match(r"(.+?)\s*->\{(.+?)\}\s*(.+)$", body)
        if m:
            r, k, p = m.groups()
            rxns.append({"kind": "rxn", "lhs": _parse_side(r), "rhs": _parse_side(p),
                         "kf": k.strip(), "kr": None})

    if not rxns or not out_sp:
        raise RuntimeError(f"--text gave no usable CRN (rxns={len(rxns)}, out_sp={out_sp}); "
                           f"stderr: {stderr[:300]}")
    return {"reactions": rxns, "concs": concs, "t_end": t_end, "output_species": out_sp,
            "raw": txt}


def crn_wls_from_dsd_text(dsd_file: Path, out_wls: Path):
    """Run ClassicDSD --text on dsd_file, transcribe the compiled CRN to a CRNSimulator
    .wls with the standard FINAL/TRACE output contract. Returns (out_wls, output_species)."""
    crn = parse_dsd_text(dsd_file)
    return write_crn_wls(crn, out_wls, dsd_file.name)


def write_crn_wls(crn: dict, out_wls: Path, source_name: str = "dsd.dna"):
    """Transcribe an already-parsed compiled CRN (parse_dsd_text) to a CRNSimulator .wls.
    Returns (out_wls, output_species)."""
    out_sp, t_end = crn["output_species"], crn["t_end"]
    lines = []
    for r in crn["reactions"]:
        kf = rate_to_wolfram(r["kf"])
        if r["kind"] == "revrxn":
            lines.append(f'  CRNSimulator`revrxn[{r["lhs"]}, {r["rhs"]}, {kf}, '
                         f'{rate_to_wolfram(r["kr"])}]')
        else:
            lines.append(f'  CRNSimulator`rxn[{r["lhs"]}, {r["rhs"]}, {kf}]')
    for sp, amt in crn["concs"]:
        lines.append(f'  CRNSimulator`conc[{sp}, {rate_to_wolfram(amt)}]')

    wls = (
        'Get["' + CRN_PKG_TOKEN + '"];\n'
        f"(* auto-generated from {source_name} via  ClassicDSD.exe --text  *)\n"
        f"tEnd = {t_end};\n"
        "rsys = {\n" + ",\n".join(lines) + "\n};\n"
        "sol = CRNSimulator`SimulateRxnsys[rsys, tEnd];\n"
        f'Print["FINAL\\t{out_sp}\\t", ({out_sp}[tEnd] /. sol)];\n'
        f'Print["TRACE_HEADER\\tTime\\t{out_sp}"];\n'
        f'Do[Print["TRACE\\t", N[tt], "\\t", ({out_sp}[tt] /. sol)], {{tt, 0, tEnd, tEnd/50}}];\n'
    )
    out_wls.write_text(wls, encoding="utf-8")
    return out_wls, out_sp


def classify(v, hi, lo):
    """Logical value of a final concentration: 1 above hi, 0 below lo, None in between."""
    if v is None:
        return None
    if v >= hi:
        return 1
    if v <= lo:
        return 0
    return None  # ambiguous


_classify = classify  # notebook-compatible alias


def _out_value(trace, header, want_col):
    if not trace:
        return None
    col = want_col
    if col is None:
        others = [h for h in header if h != "Time"]
        if len(others) != 1:
            return None
        col = others[0]
    return trace[-1].get(col)
