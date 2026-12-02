"""Circuit-level orchestration: run one circuit (or many) end to end through both layers
and report PASS/FAIL.

Extracted from pipeline/orchestrator.ipynb (sections 5b-8) with no behavioural changes.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

from . import massaction
from .config import CIRCUITS_DIR, OUTPUTS_DIR
from .runners import (_out_value, _read_table, _ts, check_truth_table, classify,
                      compare_traces, parse_dsd_text, rate_to_float, run_crn, run_dsd,
                      write_crn_wls)

CIRCUIT_CONFIG = {
    # ANDCircuit.dna: ClassicDSD emits friendly plot columns Time,Input1,Input2,Output
    # (confirmed empirically) - same names as the bundled ANDCircuit.csv reference.
    # Layer-1 crn.wls emits In1,In2,Yout. Reference ends ~ In=0.065, Out=0.933.
    "and": {
        "dsd_colmap": {"Input1": "Input1", "Input2": "Input2", "Output": "Output"},
        "crn_colmap": {"Input1": "In1", "Input2": "In2", "Output": "Yout"},
        "truth_spec": {"hi": {"Output": 0.5, "Yout": 0.5},
                       "lo": {"Input1": 0.5, "In1": 0.5}},
        "rtol": 0.05, "atol": 0.03,
        # crn.wls is now the exact network ClassicDSD compiles dsd.dna to, so Layer 1 must
        # track the reference too - make it a hard gate.
        "crn_gates_reference": True, "crn_rtol": 0.02, "crn_atol": 0.01,
    },
    # Zhang, Science 2007 - And Gate: model file exists, but there is NO reference CSV
    # in crn-engine/ClassicDSD/Examples/Results/ (verified). Smoke test only.
    "zhang_and_gate": {
        "compare_reference": False,
        "dsd_colmap": None,
    },
}


def run_truth_table(name: str, cdir: Path, cfg: dict, run_dir: Path, verbose: bool,
                    require_layer1: bool | None = None) -> dict:
    if require_layer1 is not None:
        cfg = {**cfg, "require_layer1": require_layer1}
    hi, lo = cfg.get("high", 0.5), cfg.get("low", 0.5)
    out_col = cfg.get("output_col")
    crn_from_dsd = bool(cfg.get("crn_from_dsd"))
    # An auto-derived Layer-1 CRN is a cross-check, not the spec: NDSolve and Oslo can
    # disagree on very stiff seesaw systems. Default it to non-gating; cfg can force it.
    crn_gates = cfg.get("crn_gates", not crn_from_dsd)
    # Cross-layer agreement: the two layers integrate the same compiled network with
    # different solvers, so their final values should coincide, not merely classify
    # alike. Tolerances are per circuit; the defaults are loose against the observed
    # agreement (five decimal places on the seesaw AND gate).
    xl_rtol, xl_atol = cfg.get("cross_layer_rtol", 1e-3), cfg.get("cross_layer_atol", 1e-3)
    dsd_tmpl = (cdir / "dsd.dna").read_text(encoding="utf-8")
    crn_tmpl = None
    if not crn_from_dsd and (cdir / "crn.wls").is_file():
        crn_tmpl = (cdir / "crn.wls").read_text(encoding="utf-8")

    report = {"circuit": name, "run_dir": str(run_dir), "timestamp": _ts(),
              "mode": "truth_table", "cases": [], "verdict": "FAIL",
              "description": cfg.get("description", "")}
    dsd_all_ok = crn_all_ok = True
    dsd_ran = crn_ran = False
    crn_missing: list[str] = []          # why Layer 1 did not run, when it should have
    xl_worst, xl_ok, xl_n = 0.0, True, 0
    py_worst, py_ok, py_n = 0.0, True, 0

    for case in cfg["cases"]:
        cname = case["name"]
        cdir_c = run_dir / cname
        cdir_c.mkdir(parents=True)
        inst = dsd_tmpl
        for k, v in case["subs"].items():
            inst = inst.replace(f"@@{k}@@", str(v))
        leftover = re.findall(r"@@\w+@@", inst)
        (cdir_c / "dsd.dna").write_text(inst, encoding="utf-8")

        row = {"case": cname, "subs": case["subs"], "expect": case["expect"]}
        if leftover:
            row["error"] = f"unsubstituted tokens {leftover}"
            report["cases"].append(row)
            dsd_all_ok = crn_all_ok = False
            continue

        dsd = run_dsd(cdir_c, cdir_c)
        if dsd.get("ran"):
            dsd_ran = True
        dv = _out_value(dsd.get("trace"), dsd.get("trace_header") or [], out_col)
        dl = classify(dv, hi, lo)
        row["dsd_value"] = None if dv is None else round(dv, 5)
        row["dsd_logical"] = dl
        row["dsd_ok"] = (dl == case["expect"])
        dsd_all_ok = dsd_all_ok and row["dsd_ok"]
        if dsd.get("notes"):
            row["dsd_notes"] = dsd["notes"]

        if crn_from_dsd:
            try:
                compiled = parse_dsd_text(cdir_c / "dsd.dna")
                _, osp = write_crn_wls(compiled, cdir_c / "crn.wls")
                row["crn_output_species"] = osp
                # Third path: the same compiled network in the in-process integrator.
                # Informational, and available on a machine without Wolfram.
                mr = massaction.integrate(
                    massaction.reactions_from_crn(compiled["reactions"], rate_to_float),
                    {sp: rate_to_float(a) for sp, a in compiled["concs"]},
                    float(compiled["t_end"]))
                if mr.ok:
                    pv = mr.final.get(osp)
                    row["py_value"] = None if pv is None else round(pv, 5)
                    if pv is not None and dv is not None:
                        diff = abs(pv - dv)
                        py_worst, py_n = max(py_worst, diff), py_n + 1
                        py_ok = py_ok and (diff <= xl_atol
                                           or diff <= xl_rtol * max(abs(pv), abs(dv)))
            except Exception as e:
                row["crn_error"] = f"{type(e).__name__}: {e}"
        elif crn_tmpl is not None:
            ci = crn_tmpl
            for k, v in case["subs"].items():
                ci = ci.replace(f"@@{k}@@", str(v))
            (cdir_c / "crn.wls").write_text(ci, encoding="utf-8")

        if (cdir_c / "crn.wls").is_file():
            crn = run_crn(cdir_c, cdir_c)
            if crn.get("notes"):
                row["crn_notes"] = crn["notes"]
            if crn.get("ran"):
                crn_ran = True
                cv = crn.get("finals", {}).get(row.get("crn_output_species") or "", None)
                if cv is None:
                    cv = _out_value(crn.get("trace"), crn.get("trace_header") or [], None)
                cl = classify(cv, hi, lo)
                row["crn_value"] = None if cv is None else round(cv, 5)
                row["crn_logical"] = cl
                row["crn_ok"] = (cl == case["expect"])
                crn_all_ok = crn_all_ok and row["crn_ok"]
                if cv is not None and dv is not None:
                    diff = abs(cv - dv)
                    row["cross_layer_abs_diff"] = round(diff, 6)
                    agree = diff <= xl_atol or diff <= xl_rtol * max(abs(cv), abs(dv))
                    row["cross_layer_ok"] = agree
                    xl_worst, xl_ok, xl_n = max(xl_worst, diff), xl_ok and agree, xl_n + 1
            else:
                # Layer 1 had an input but did not run (tool missing, timeout). Not the
                # same thing as a wrong answer: record it instead of classifying None.
                crn_missing.append(f"{cname}: {'; '.join(crn.get('notes') or ['did not run'])}")
        elif row.get("crn_error"):
            crn_missing.append(f"{cname}: {row['crn_error']}")

        report["cases"].append(row)

    checks = {}
    if dsd_ran:
        checks["dsd_truth_table"] = {"ok": dsd_all_ok}
    if crn_ran:
        checks["crn_truth_table"] = {"ok": crn_all_ok, "informational": not crn_gates}
    if xl_n:
        checks["cross_layer"] = {"ok": xl_ok, "informational": not crn_gates,
                                 "max_abs_diff": round(xl_worst, 6), "cases": xl_n,
                                 "rtol": xl_rtol, "atol": xl_atol}
    if py_n:
        checks["inprocess_vs_dsd"] = {"ok": py_ok, "informational": True,
                                      "max_abs_diff": round(py_worst, 6), "cases": py_n}
    if crn_missing:
        report["layer1_not_run"] = crn_missing
        if crn_gates and cfg.get("require_layer1", True) and not crn_ran:
            # A gating layer that never ran must not pass silently on Layer 2 alone.
            # Set "require_layer1": false in cases.json (or pass require_layer1=False)
            # on a machine that has no Wolfram Engine.
            checks["layer1_ran"] = {"ok": False, "reason": crn_missing[0]}
    report["checks"] = checks
    report["crn_gates"] = crn_gates
    gating = [c for c in checks.values() if not c.get("informational")]
    report["verdict"] = "PASS" if gating and all(c["ok"] for c in gating) else "FAIL"
    (run_dir / "report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    if verbose:
        print_truth_table(report)
    return report


def print_truth_table(r):
    print(f"\n=== {r['circuit']}  (truth table)  ->  {r['verdict']} ===")
    print(f"    outputs: {r['run_dir']}")
    has_crn = any("crn_logical" in c for c in r["cases"])
    if r.get("layer1_not_run"):
        print(f"    Layer 1 did not run: {r['layer1_not_run'][0]}")
    hdr = f"    {'case':6} {'expect':6} {'dsd':>10} {'d?':3}"
    if has_crn:
        hdr += f" {'crn':>10} {'c?':3}"
    print(hdr)
    for c in r["cases"]:
        if "error" in c:
            print(f"    {c['case']:6} {'?':6}  {c['error']}")
            continue
        line = (f"    {c['case']:6} {str(c['expect']):6} "
                f"{str(c.get('dsd_value')):>10} {str(c.get('dsd_logical')):>3}")
        if has_crn:
            line += f" {str(c.get('crn_value')):>10} {str(c.get('crn_logical')):>3}"
        crn_gated = not r["checks"].get("crn_truth_table", {}).get("informational", False)
        bad = (not c.get("dsd_ok", True)) or (crn_gated and not c.get("crn_ok", True))
        advisory = (not crn_gated) and not c.get("crn_ok", True)
        print(line + ("   <-- MISMATCH" if bad
                      else ("   (crn advisory: differs)" if advisory else "")))
    for cn, cc in r["checks"].items():
        tag = "info" if cc.get("informational") else ("PASS" if cc["ok"] else "FAIL")
        extra = ""
        if cn in ("cross_layer", "inprocess_vs_dsd"):
            tag = tag if cn == "cross_layer" else ("info" + ("" if cc["ok"] else " DISAGREE"))
            extra = (f"  (max abs difference {cc['max_abs_diff']} nM over "
                     f"{cc['cases']} cases{'' if cc['ok'] else ', DISAGREE'})")
        elif cc.get("reason"):
            extra = f"  ({cc['reason']})"
        print(f"    check {cn:18} : {tag}{extra}")


def run_circuit(name: str,
                truth_spec: dict | None = None,
                crn_colmap: dict | None = None,
                dsd_colmap: dict | None = None,
                compare_reference: bool = True,
                crn_gates_reference: bool = False,
                crn_rtol: float | None = None, crn_atol: float | None = None,
                rtol: float = 0.05, atol: float = 0.02,
                verbose: bool = True, require_layer1: bool | None = None) -> dict:
    """require_layer1: for truth-table circuits whose cases.json makes Layer 1 gating,
    whether a Layer 1 that could not run fails the verdict. None = what cases.json says
    (default True). Pass False on a machine without the Wolfram Engine."""
    cdir = CIRCUITS_DIR / name
    assert cdir.is_dir(), f"no such circuit: {cdir}"
    run_dir = OUTPUTS_DIR / f"{name}_{_ts()}"
    run_dir.mkdir(parents=True)

    cases_file = cdir / "cases.json"
    if cases_file.is_file():
        return run_truth_table(name, cdir,
                               json.loads(cases_file.read_text(encoding="utf-8")),
                               run_dir, verbose, require_layer1)

    report = {"circuit": name, "run_dir": str(run_dir), "timestamp": _ts(),
              "layers": {}, "checks": {}, "verdict": "FAIL"}

    crn = run_crn(cdir, run_dir)
    dsd = run_dsd(cdir, run_dir)
    report["layers"]["crn"] = {k: v for k, v in crn.items() if k != "trace"}
    report["layers"]["dsd"] = {k: v for k, v in dsd.items() if k != "trace"}

    exp_hdr, exp_trace = ([], [])
    ref = cdir / "expected.tsv"
    if compare_reference and ref.is_file():
        exp_hdr, exp_trace = _read_table(ref)
        report["reference"] = {"path": str(ref), "rows": len(exp_trace), "columns": exp_hdr}
    elif compare_reference:
        report["reference"] = None
        report.setdefault("warnings", []).append(
            "no expected.tsv - reference comparison skipped")

    checks = report["checks"]

    if dsd.get("trace") and exp_trace and dsd_colmap:
        checks["dsd_vs_reference"] = compare_traces(dsd["trace"], dsd["trace_header"],
                                                   exp_trace, exp_hdr, dsd_colmap, rtol, atol)
    if crn.get("trace") and exp_trace and crn_colmap:
        # By default informational: a hand CRN sketch is not expected to match the DSD
        # reference quantitatively. Set crn_gates_reference=True once the crn.wls is the
        # exact compiled network, to make this gate the verdict.
        _rt = crn_rtol if crn_rtol is not None else (rtol if crn_gates_reference
                                                     else max(rtol, 0.25))
        _at = crn_atol if crn_atol is not None else (atol if crn_gates_reference
                                                     else max(atol, 0.1))
        _c = compare_traces(crn["trace"], crn["trace_header"], exp_trace, exp_hdr,
                            crn_colmap, _rt, _at)
        if not crn_gates_reference:
            _c["informational"] = True
        checks["crn_vs_reference"] = _c
    if truth_spec:
        if dsd.get("finals"):
            checks["dsd_truth_table"] = check_truth_table(dsd["finals"], truth_spec)
        if crn.get("finals"):
            checks["crn_truth_table"] = check_truth_table(crn["finals"], truth_spec)

    if dsd.get("ran") and dsd.get("trace") and not dsd.get("looks_continuous", True):
        checks["dsd_continuous"] = {"ok": False, "note": "trace looks integer-quantised"}
    elif dsd.get("trace"):
        checks["dsd_continuous"] = {"ok": True}

    # verdict: every layer that ran must be ok, and every non-informational check must pass
    layer_ok = all(v.get("ok", False) for v in (crn, dsd) if v.get("ran"))
    any_layer_ran = crn.get("ran") or dsd.get("ran")
    gating = [c for c in checks.values() if not c.get("informational")]
    checks_ok = all(c.get("ok", False) for c in gating) if gating else True
    report["verdict"] = "PASS" if (any_layer_ran and layer_ok and checks_ok) else "FAIL"

    (run_dir / "report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    if verbose:
        print_report(report)
    return report


def print_report(r):
    print(f"\n=== {r['circuit']}  ->  {r['verdict']} ===")
    print(f"    outputs: {r['run_dir']}")
    for layer, d in r["layers"].items():
        if not d.get("ran"):
            print(f"    {layer:4} : skipped ({'; '.join(d.get('notes', [])) or 'no input'})")
            continue
        print(f"    {layer:4} : ran {d.get('seconds','?')}s  rc={d.get('returncode')}  "
              f"ok={d.get('ok')}  {'; '.join(d.get('notes', []))}")
        if d.get("finals"):
            print("           finals: " + ", ".join(f"{k}={v:.4g}" for k, v in d["finals"].items()))
    for cname, c in r["checks"].items():
        tag = "info" if c.get("informational") else ("PASS" if c.get("ok") else "FAIL")
        line = f"    check {cname:20} : {tag}"
        if "columns" in c:
            for col, cc in c["columns"].items():
                line += (f"\n           {col}: abs={cc.get('max_abs')} "
                         f"rel={cc.get('max_rel')} ok={cc.get('ok')}")
        if "detail" in c:
            for sp, dd in c["detail"].items():
                line += f"\n           {sp}: want {dd['want']} got {dd['got']} ok={dd['ok']}"
        print(line)
    for w in r.get("warnings", []):
        print(f"    ! {w}")


def run_all(names, **kw):
    reports = []
    for nm in names:
        cfg = CIRCUIT_CONFIG.get(nm, {})
        reports.append(run_circuit(nm, **{**cfg, **kw}))
    print("\n" + "=" * 52)
    print(f"{'circuit':28} {'verdict':8} run dir")
    print("-" * 52)
    for r in reports:
        print(f"{r['circuit']:28} {r['verdict']:8} {Path(r['run_dir']).name}")
    n_pass = sum(r["verdict"] == "PASS" for r in reports)
    print("-" * 52)
    print(f"{n_pass}/{len(reports)} passed")
    return reports
