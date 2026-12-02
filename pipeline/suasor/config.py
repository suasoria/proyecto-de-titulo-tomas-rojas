"""Paths, tool locations and timeouts for the SUA-27 pipeline.

Extracted verbatim (behaviour-preserving) from pipeline/orchestrator.ipynb section 1 so
that both the notebook and headless scripts share one source of truth.
"""
from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path

# --- project root -------------------------------------------------------------
# This file lives in <root>/pipeline/suasor/ ; the root is two levels up. The
# hard-coded fallback keeps things working if the package is copied elsewhere.
PROJECT_ROOT = Path(__file__).resolve().parents[2]
if not (PROJECT_ROOT / "circuits").is_dir():
    PROJECT_ROOT = Path(r"C:\Users\Tom\Documents\ClaudeAccesible")
# Optional override, so a copy of the package can point at a project elsewhere.
if os.environ.get("SUASOR_PROJECT_ROOT"):
    PROJECT_ROOT = Path(os.environ["SUASOR_PROJECT_ROOT"])

# --- tool locations (confirmed present 2026-09-09) ---------------------------
CRN_SIM_PKG = PROJECT_ROOT / "CRNSimulator" / "src" / "core" / "CRNSimulator.m"
CLASSIC_DSD = (PROJECT_ROOT / "crn-engine" / "ClassicDSD" / "ClassicDSDCLI"
               / "bin" / "Debug" / "netcoreapp3.1" / "ClassicDSD.exe")
WOLFRAMSCRIPT = (os.environ.get("SUASOR_WOLFRAMSCRIPT")
                 or shutil.which("wolframscript")
                 or r"C:\Program Files\Wolfram Research\WolframScript\wolframscript.exe")
if os.environ.get("SUASOR_CLASSIC_DSD"):
    CLASSIC_DSD = Path(os.environ["SUASOR_CLASSIC_DSD"])
# The framework-dependent build ships ClassicDSD.dll next to the Windows apphost. On a
# machine that cannot execute the .exe (Linux, macOS, WSL) the same build runs as
# `dotnet ClassicDSD.dll`; see classic_dsd_cmd().
CLASSIC_DSD_DLL = CLASSIC_DSD.with_suffix(".dll")

CIRCUITS_DIR = PROJECT_ROOT / "circuits"
OUTPUTS_DIR = PROJECT_ROOT / "outputs"

# placeholder token the Layer-1 runner swaps for the real CRNSimulator.m path
CRN_PKG_TOKEN = "@@CRNSIMULATOR_PACKAGE@@"

# timeouts (seconds)
CRN_TIMEOUT = 300
DSD_TIMEOUT = 900


def classic_dsd_cmd() -> list[str]:
    """The argv prefix that launches ClassicDSD on this machine.

    Windows with the built apphost present: [ClassicDSD.exe], exactly as before. Anywhere
    else: [dotnet, ClassicDSD.dll], which needs a `dotnet` on PATH. The build targets
    netcoreapp3.1; classic_dsd_env() lets a newer runtime host it when 3.1 is absent.
    """
    if sys.platform == "win32" and CLASSIC_DSD.is_file():
        return [str(CLASSIC_DSD)]
    dotnet = shutil.which("dotnet")
    if dotnet and CLASSIC_DSD_DLL.is_file():
        return [dotnet, str(CLASSIC_DSD_DLL)]
    return [str(CLASSIC_DSD)]          # will fail loudly in the runner, with this path


def classic_dsd_env() -> dict:
    """Environment for the ClassicDSD subprocess. Only differs from os.environ when the
    dotnet host is used: DOTNET_ROLL_FORWARD=Major lets a newer runtime run the 3.1 build
    if (and only if) no 3.1 runtime is installed. An existing value is respected."""
    env = dict(os.environ)
    if classic_dsd_cmd()[0] != str(CLASSIC_DSD):
        env.setdefault("DOTNET_ROLL_FORWARD", "Major")
    return env


def have_wolfram() -> bool:
    """True if a wolframscript executable is where the config says it is."""
    return Path(WOLFRAMSCRIPT).is_file()


def have_classic_dsd() -> bool:
    cmd = classic_dsd_cmd()
    return Path(cmd[-1]).is_file() and (len(cmd) == 1 or Path(cmd[0]).is_file())


def preflight(verbose: bool = True) -> bool:
    """Verify every tool path exists. Returns True if all present."""
    checks = [("wolframscript", Path(WOLFRAMSCRIPT), "file"),
              ("ClassicDSD", Path(classic_dsd_cmd()[-1]), "file"),
              ("CRNSimulator.m", CRN_SIM_PKG, "file"),
              ("circuits/", CIRCUITS_DIR, "dir")]
    OUTPUTS_DIR.mkdir(exist_ok=True)
    ok = True
    for label, p, kind in checks:
        present = p.is_dir() if kind == "dir" else p.is_file()
        ok = ok and present
        if verbose:
            print(f"  [{'OK ' if present else 'MISS'}] {label:14} {p}")
    return ok
