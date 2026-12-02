Get["c:/Users/Tom/Documents/ClaudeAccesible/CRNSimulator/src/core/CRNSimulator.m"];
(* auto-generated from dsd.dna via  ClassicDSD.exe --text  *)
tEnd = 36000;
rsys = {
  CRNSimulator`revrxn[gateL + signalU1, sp22, 5E-05, 26],
  CRNSimulator`revrxn[gateL + signal, sp21, 5E-05, 26],
  CRNSimulator`revrxn[sp22, sp20 + sp19, 26, 5E-05],
  CRNSimulator`rxn[thresholdL + sp19, sp16 + sp15, (0.002 + 5E-05)],
  CRNSimulator`revrxn[sp21, sp18 + sp19, 26, 5E-05],
  CRNSimulator`revrxn[gateLU1 + sp19, sp17, 5E-05, 26],
  CRNSimulator`revrxn[sp17, sp14 + sp13, 26, 5E-05],
  CRNSimulator`rxn[reporter + sp13, sp11 + sp10, 5E-05],
  CRNSimulator`revrxn[sp14 + signalU2, sp12, 5E-05, 26],
  CRNSimulator`revrxn[sp12, sp9 + sp19, 26, 5E-05],
  CRNSimulator`conc[thresholdL, 60],
  CRNSimulator`conc[signal, 45],
  CRNSimulator`conc[signalU1, 45],
  CRNSimulator`conc[signalU2, 100],
  CRNSimulator`conc[reporter, 75],
  CRNSimulator`conc[gateL, 100],
  CRNSimulator`conc[gateLU1, 50]
};
sol = CRNSimulator`SimulateRxnsys[rsys, tEnd];
Print["FINAL\tsp10\t", (sp10[tEnd] /. sol)];
Print["TRACE_HEADER\tTime\tsp10"];
Do[Print["TRACE\t", N[tt], "\t", (sp10[tt] /. sol)], {tt, 0, tEnd, tEnd/50}];
