"""suasor - SUA-27 dual-layer circuit orchestrator + metaheuristic optimizer.

Layout
------
  config      paths to wolframscript / ClassicDSD.exe / CRNSimulator.m, timeouts
  runners     run_crn (Layer 1), run_dsd (Layer 2), trace comparison, truth-table checks
  orchestrate run_circuit / run_all / run_truth_table - one circuit end to end
  search      PROBLEM-AGNOSTIC search core: ParamSpace, Oracle protocol, hill_climb, anneal,
              random_search; real, integer, choice and string knobs
  massaction  in-process stiff ODE integrator for compiled reaction networks (stdlib only)
  thermo      nucleic-acid thermodynamics through NUPACK 4.0.2 (optional dependency)
  kinetics    base-pair-level kinetics through Multistrand 2.2 (optional); the check on
              finalists, never called from a search loop
  oracles.*   problem plugins that adapt a real question to the search core:
              seesaw_and (parameter search), seesaw_leak (leak reduction)

The dependency arrow runs one way: oracles import search, search imports nothing of ours.
"""
from __future__ import annotations

from . import config, massaction, orchestrate, runners, search, thermo
from .orchestrate import CIRCUIT_CONFIG, run_all, run_circuit
from .runners import check_truth_table, compare_traces, run_crn, run_dsd

__all__ = ["config", "runners", "orchestrate", "search", "massaction", "thermo",
           "run_crn", "run_dsd", "compare_traces", "check_truth_table",
           "run_circuit", "run_all", "CIRCUIT_CONFIG"]
