Get["/home/Prometheus/Documents/ClaudeAccesible/CRNSimulator/src/core/CRNSimulator.m"];
(* suasor optimizer: seesaw AND, four truth-table cases in one session. *)
tEnd = 36000;
(* ---- case 00 (expect 0) ---- *)
rsysc00 = {
  CRNSimulator`revrxn[gateLc00 + signalU1c00, sp22c00, 5.399798971*^-5, 0.6473682571],
  CRNSimulator`revrxn[gateLc00 + signalc00, sp21c00, 5.399798971*^-5, 0.6473682571],
  CRNSimulator`revrxn[sp22c00, sp20c00 + sp19c00, 0.6473682571, 5.399798971*^-5],
  CRNSimulator`rxn[thresholdLc00 + sp19c00, sp16c00 + sp15c00, 0.00205],
  CRNSimulator`revrxn[sp21c00, sp18c00 + sp19c00, 0.6473682571, 5.399798971*^-5],
  CRNSimulator`revrxn[gateLU1c00 + sp19c00, sp17c00, 5.399798971*^-5, 0.6473682571],
  CRNSimulator`revrxn[sp17c00, sp14c00 + sp13c00, 0.6473682571, 5.399798971*^-5],
  CRNSimulator`rxn[reporterc00 + sp13c00, sp11c00 + sp10c00, 5.399798971*^-5],
  CRNSimulator`revrxn[sp14c00 + signalU2c00, sp12c00, 5.399798971*^-5, 0.6473682571],
  CRNSimulator`revrxn[sp12c00, sp9c00 + sp19c00, 0.6473682571, 5.399798971*^-5],
  CRNSimulator`revrxn[gateLU1c00 + signalU2c00, sp9c00 + sp13c00, 2.352890909*^-10, 2.352890909*^-10]   (* added by the oracle *),
  CRNSimulator`conc[gateLc00, 236.2463248],
  CRNSimulator`conc[gateLU1c00, 47.49635611],
  CRNSimulator`conc[reporterc00, 224.1089871],
  CRNSimulator`conc[signalU2c00, 37.81473331],
  CRNSimulator`conc[thresholdLc00, 70.36900157],
  CRNSimulator`conc[signalc00, 5]   (* input, fixed *),
  CRNSimulator`conc[signalU1c00, 5]   (* input, fixed *)
};
solc00 = CRNSimulator`SimulateRxnsys[rsysc00, tEnd];
Print["FINAL\tyout_00\t", (sp10c00[tEnd] /. solc00)];
(* ---- case 01 (expect 0) ---- *)
rsysc01 = {
  CRNSimulator`revrxn[gateLc01 + signalU1c01, sp22c01, 5.399798971*^-5, 0.6473682571],
  CRNSimulator`revrxn[gateLc01 + signalc01, sp21c01, 5.399798971*^-5, 0.6473682571],
  CRNSimulator`revrxn[sp22c01, sp20c01 + sp19c01, 0.6473682571, 5.399798971*^-5],
  CRNSimulator`rxn[thresholdLc01 + sp19c01, sp16c01 + sp15c01, 0.00205],
  CRNSimulator`revrxn[sp21c01, sp18c01 + sp19c01, 0.6473682571, 5.399798971*^-5],
  CRNSimulator`revrxn[gateLU1c01 + sp19c01, sp17c01, 5.399798971*^-5, 0.6473682571],
  CRNSimulator`revrxn[sp17c01, sp14c01 + sp13c01, 0.6473682571, 5.399798971*^-5],
  CRNSimulator`rxn[reporterc01 + sp13c01, sp11c01 + sp10c01, 5.399798971*^-5],
  CRNSimulator`revrxn[sp14c01 + signalU2c01, sp12c01, 5.399798971*^-5, 0.6473682571],
  CRNSimulator`revrxn[sp12c01, sp9c01 + sp19c01, 0.6473682571, 5.399798971*^-5],
  CRNSimulator`revrxn[gateLU1c01 + signalU2c01, sp9c01 + sp13c01, 2.352890909*^-10, 2.352890909*^-10]   (* added by the oracle *),
  CRNSimulator`conc[gateLc01, 236.2463248],
  CRNSimulator`conc[gateLU1c01, 47.49635611],
  CRNSimulator`conc[reporterc01, 224.1089871],
  CRNSimulator`conc[signalU2c01, 37.81473331],
  CRNSimulator`conc[thresholdLc01, 70.36900157],
  CRNSimulator`conc[signalc01, 5]   (* input, fixed *),
  CRNSimulator`conc[signalU1c01, 45]   (* input, fixed *)
};
solc01 = CRNSimulator`SimulateRxnsys[rsysc01, tEnd];
Print["FINAL\tyout_01\t", (sp10c01[tEnd] /. solc01)];
(* ---- case 10 (expect 0) ---- *)
rsysc10 = {
  CRNSimulator`revrxn[gateLc10 + signalU1c10, sp22c10, 5.399798971*^-5, 0.6473682571],
  CRNSimulator`revrxn[gateLc10 + signalc10, sp21c10, 5.399798971*^-5, 0.6473682571],
  CRNSimulator`revrxn[sp22c10, sp20c10 + sp19c10, 0.6473682571, 5.399798971*^-5],
  CRNSimulator`rxn[thresholdLc10 + sp19c10, sp16c10 + sp15c10, 0.00205],
  CRNSimulator`revrxn[sp21c10, sp18c10 + sp19c10, 0.6473682571, 5.399798971*^-5],
  CRNSimulator`revrxn[gateLU1c10 + sp19c10, sp17c10, 5.399798971*^-5, 0.6473682571],
  CRNSimulator`revrxn[sp17c10, sp14c10 + sp13c10, 0.6473682571, 5.399798971*^-5],
  CRNSimulator`rxn[reporterc10 + sp13c10, sp11c10 + sp10c10, 5.399798971*^-5],
  CRNSimulator`revrxn[sp14c10 + signalU2c10, sp12c10, 5.399798971*^-5, 0.6473682571],
  CRNSimulator`revrxn[sp12c10, sp9c10 + sp19c10, 0.6473682571, 5.399798971*^-5],
  CRNSimulator`revrxn[gateLU1c10 + signalU2c10, sp9c10 + sp13c10, 2.352890909*^-10, 2.352890909*^-10]   (* added by the oracle *),
  CRNSimulator`conc[gateLc10, 236.2463248],
  CRNSimulator`conc[gateLU1c10, 47.49635611],
  CRNSimulator`conc[reporterc10, 224.1089871],
  CRNSimulator`conc[signalU2c10, 37.81473331],
  CRNSimulator`conc[thresholdLc10, 70.36900157],
  CRNSimulator`conc[signalc10, 45]   (* input, fixed *),
  CRNSimulator`conc[signalU1c10, 5]   (* input, fixed *)
};
solc10 = CRNSimulator`SimulateRxnsys[rsysc10, tEnd];
Print["FINAL\tyout_10\t", (sp10c10[tEnd] /. solc10)];
(* ---- case 11 (expect 1) ---- *)
rsysc11 = {
  CRNSimulator`revrxn[gateLc11 + signalU1c11, sp22c11, 5.399798971*^-5, 0.6473682571],
  CRNSimulator`revrxn[gateLc11 + signalc11, sp21c11, 5.399798971*^-5, 0.6473682571],
  CRNSimulator`revrxn[sp22c11, sp20c11 + sp19c11, 0.6473682571, 5.399798971*^-5],
  CRNSimulator`rxn[thresholdLc11 + sp19c11, sp16c11 + sp15c11, 0.00205],
  CRNSimulator`revrxn[sp21c11, sp18c11 + sp19c11, 0.6473682571, 5.399798971*^-5],
  CRNSimulator`revrxn[gateLU1c11 + sp19c11, sp17c11, 5.399798971*^-5, 0.6473682571],
  CRNSimulator`revrxn[sp17c11, sp14c11 + sp13c11, 0.6473682571, 5.399798971*^-5],
  CRNSimulator`rxn[reporterc11 + sp13c11, sp11c11 + sp10c11, 5.399798971*^-5],
  CRNSimulator`revrxn[sp14c11 + signalU2c11, sp12c11, 5.399798971*^-5, 0.6473682571],
  CRNSimulator`revrxn[sp12c11, sp9c11 + sp19c11, 0.6473682571, 5.399798971*^-5],
  CRNSimulator`revrxn[gateLU1c11 + signalU2c11, sp9c11 + sp13c11, 2.352890909*^-10, 2.352890909*^-10]   (* added by the oracle *),
  CRNSimulator`conc[gateLc11, 236.2463248],
  CRNSimulator`conc[gateLU1c11, 47.49635611],
  CRNSimulator`conc[reporterc11, 224.1089871],
  CRNSimulator`conc[signalU2c11, 37.81473331],
  CRNSimulator`conc[thresholdLc11, 70.36900157],
  CRNSimulator`conc[signalc11, 45]   (* input, fixed *),
  CRNSimulator`conc[signalU1c11, 45]   (* input, fixed *)
};
solc11 = CRNSimulator`SimulateRxnsys[rsysc11, tEnd];
Print["FINAL\tyout_11\t", (sp10c11[tEnd] /. solc11)];
(* ---- case blank (expect 0) ---- *)
rsyscblank = {
  CRNSimulator`revrxn[gateLcblank + signalU1cblank, sp22cblank, 5.399798971*^-5, 0.6473682571],
  CRNSimulator`revrxn[gateLcblank + signalcblank, sp21cblank, 5.399798971*^-5, 0.6473682571],
  CRNSimulator`revrxn[sp22cblank, sp20cblank + sp19cblank, 0.6473682571, 5.399798971*^-5],
  CRNSimulator`rxn[thresholdLcblank + sp19cblank, sp16cblank + sp15cblank, 0.00205],
  CRNSimulator`revrxn[sp21cblank, sp18cblank + sp19cblank, 0.6473682571, 5.399798971*^-5],
  CRNSimulator`revrxn[gateLU1cblank + sp19cblank, sp17cblank, 5.399798971*^-5, 0.6473682571],
  CRNSimulator`revrxn[sp17cblank, sp14cblank + sp13cblank, 0.6473682571, 5.399798971*^-5],
  CRNSimulator`rxn[reportercblank + sp13cblank, sp11cblank + sp10cblank, 5.399798971*^-5],
  CRNSimulator`revrxn[sp14cblank + signalU2cblank, sp12cblank, 5.399798971*^-5, 0.6473682571],
  CRNSimulator`revrxn[sp12cblank, sp9cblank + sp19cblank, 0.6473682571, 5.399798971*^-5],
  CRNSimulator`revrxn[gateLU1cblank + signalU2cblank, sp9cblank + sp13cblank, 2.352890909*^-10, 2.352890909*^-10]   (* added by the oracle *),
  CRNSimulator`conc[gateLcblank, 236.2463248],
  CRNSimulator`conc[gateLU1cblank, 47.49635611],
  CRNSimulator`conc[reportercblank, 224.1089871],
  CRNSimulator`conc[signalU2cblank, 37.81473331],
  CRNSimulator`conc[thresholdLcblank, 70.36900157],
  CRNSimulator`conc[signalcblank, 0]   (* input, fixed *),
  CRNSimulator`conc[signalU1cblank, 0]   (* input, fixed *)
};
solcblank = CRNSimulator`SimulateRxnsys[rsyscblank, tEnd];
Print["FINAL\tyout_blank\t", (sp10cblank[tEnd] /. solcblank)];
