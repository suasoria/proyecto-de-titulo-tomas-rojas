Get["C:/Users/Tom/Documents/ClaudeAccesible/CRNSimulator/src/core/CRNSimulator.m"];
(* suasor optimizer: seesaw AND, four truth-table cases in one session. *)
tEnd = 36000;
(* ---- case 00 (expect 0) ---- *)
rsysc00 = {
  CRNSimulator`revrxn[gateLc00 + signalU1c00, sp22c00, 2.080945135*^-5, 242.6633373],
  CRNSimulator`revrxn[gateLc00 + signalc00, sp21c00, 2.080945135*^-5, 242.6633373],
  CRNSimulator`revrxn[sp22c00, sp20c00 + sp19c00, 242.6633373, 2.080945135*^-5],
  CRNSimulator`rxn[thresholdLc00 + sp19c00, sp16c00 + sp15c00, 2.168623018*^-5],
  CRNSimulator`revrxn[sp21c00, sp18c00 + sp19c00, 242.6633373, 2.080945135*^-5],
  CRNSimulator`revrxn[gateLU1c00 + sp19c00, sp17c00, 2.080945135*^-5, 242.6633373],
  CRNSimulator`revrxn[sp17c00, sp14c00 + sp13c00, 242.6633373, 2.080945135*^-5],
  CRNSimulator`rxn[reporterc00 + sp13c00, sp11c00 + sp10c00, 2.080945135*^-5],
  CRNSimulator`revrxn[sp14c00 + signalU2c00, sp12c00, 2.080945135*^-5, 242.6633373],
  CRNSimulator`revrxn[sp12c00, sp9c00 + sp19c00, 242.6633373, 2.080945135*^-5],
  CRNSimulator`conc[gateLc00, 75.18534055],
  CRNSimulator`conc[gateLU1c00, 216.6280351],
  CRNSimulator`conc[reporterc00, 81.21742861],
  CRNSimulator`conc[signalU2c00, 90.60755216],
  CRNSimulator`conc[thresholdLc00, 102.7715445],
  CRNSimulator`conc[signalc00, 5]   (* input, fixed *),
  CRNSimulator`conc[signalU1c00, 5]   (* input, fixed *)
};
solc00 = CRNSimulator`SimulateRxnsys[rsysc00, tEnd];
Print["FINAL\tyout_00\t", (sp10c00[tEnd] /. solc00)];
(* ---- case 01 (expect 0) ---- *)
rsysc01 = {
  CRNSimulator`revrxn[gateLc01 + signalU1c01, sp22c01, 2.080945135*^-5, 242.6633373],
  CRNSimulator`revrxn[gateLc01 + signalc01, sp21c01, 2.080945135*^-5, 242.6633373],
  CRNSimulator`revrxn[sp22c01, sp20c01 + sp19c01, 242.6633373, 2.080945135*^-5],
  CRNSimulator`rxn[thresholdLc01 + sp19c01, sp16c01 + sp15c01, 2.168623018*^-5],
  CRNSimulator`revrxn[sp21c01, sp18c01 + sp19c01, 242.6633373, 2.080945135*^-5],
  CRNSimulator`revrxn[gateLU1c01 + sp19c01, sp17c01, 2.080945135*^-5, 242.6633373],
  CRNSimulator`revrxn[sp17c01, sp14c01 + sp13c01, 242.6633373, 2.080945135*^-5],
  CRNSimulator`rxn[reporterc01 + sp13c01, sp11c01 + sp10c01, 2.080945135*^-5],
  CRNSimulator`revrxn[sp14c01 + signalU2c01, sp12c01, 2.080945135*^-5, 242.6633373],
  CRNSimulator`revrxn[sp12c01, sp9c01 + sp19c01, 242.6633373, 2.080945135*^-5],
  CRNSimulator`conc[gateLc01, 75.18534055],
  CRNSimulator`conc[gateLU1c01, 216.6280351],
  CRNSimulator`conc[reporterc01, 81.21742861],
  CRNSimulator`conc[signalU2c01, 90.60755216],
  CRNSimulator`conc[thresholdLc01, 102.7715445],
  CRNSimulator`conc[signalc01, 5]   (* input, fixed *),
  CRNSimulator`conc[signalU1c01, 45]   (* input, fixed *)
};
solc01 = CRNSimulator`SimulateRxnsys[rsysc01, tEnd];
Print["FINAL\tyout_01\t", (sp10c01[tEnd] /. solc01)];
(* ---- case 10 (expect 0) ---- *)
rsysc10 = {
  CRNSimulator`revrxn[gateLc10 + signalU1c10, sp22c10, 2.080945135*^-5, 242.6633373],
  CRNSimulator`revrxn[gateLc10 + signalc10, sp21c10, 2.080945135*^-5, 242.6633373],
  CRNSimulator`revrxn[sp22c10, sp20c10 + sp19c10, 242.6633373, 2.080945135*^-5],
  CRNSimulator`rxn[thresholdLc10 + sp19c10, sp16c10 + sp15c10, 2.168623018*^-5],
  CRNSimulator`revrxn[sp21c10, sp18c10 + sp19c10, 242.6633373, 2.080945135*^-5],
  CRNSimulator`revrxn[gateLU1c10 + sp19c10, sp17c10, 2.080945135*^-5, 242.6633373],
  CRNSimulator`revrxn[sp17c10, sp14c10 + sp13c10, 242.6633373, 2.080945135*^-5],
  CRNSimulator`rxn[reporterc10 + sp13c10, sp11c10 + sp10c10, 2.080945135*^-5],
  CRNSimulator`revrxn[sp14c10 + signalU2c10, sp12c10, 2.080945135*^-5, 242.6633373],
  CRNSimulator`revrxn[sp12c10, sp9c10 + sp19c10, 242.6633373, 2.080945135*^-5],
  CRNSimulator`conc[gateLc10, 75.18534055],
  CRNSimulator`conc[gateLU1c10, 216.6280351],
  CRNSimulator`conc[reporterc10, 81.21742861],
  CRNSimulator`conc[signalU2c10, 90.60755216],
  CRNSimulator`conc[thresholdLc10, 102.7715445],
  CRNSimulator`conc[signalc10, 45]   (* input, fixed *),
  CRNSimulator`conc[signalU1c10, 5]   (* input, fixed *)
};
solc10 = CRNSimulator`SimulateRxnsys[rsysc10, tEnd];
Print["FINAL\tyout_10\t", (sp10c10[tEnd] /. solc10)];
(* ---- case 11 (expect 1) ---- *)
rsysc11 = {
  CRNSimulator`revrxn[gateLc11 + signalU1c11, sp22c11, 2.080945135*^-5, 242.6633373],
  CRNSimulator`revrxn[gateLc11 + signalc11, sp21c11, 2.080945135*^-5, 242.6633373],
  CRNSimulator`revrxn[sp22c11, sp20c11 + sp19c11, 242.6633373, 2.080945135*^-5],
  CRNSimulator`rxn[thresholdLc11 + sp19c11, sp16c11 + sp15c11, 2.168623018*^-5],
  CRNSimulator`revrxn[sp21c11, sp18c11 + sp19c11, 242.6633373, 2.080945135*^-5],
  CRNSimulator`revrxn[gateLU1c11 + sp19c11, sp17c11, 2.080945135*^-5, 242.6633373],
  CRNSimulator`revrxn[sp17c11, sp14c11 + sp13c11, 242.6633373, 2.080945135*^-5],
  CRNSimulator`rxn[reporterc11 + sp13c11, sp11c11 + sp10c11, 2.080945135*^-5],
  CRNSimulator`revrxn[sp14c11 + signalU2c11, sp12c11, 2.080945135*^-5, 242.6633373],
  CRNSimulator`revrxn[sp12c11, sp9c11 + sp19c11, 242.6633373, 2.080945135*^-5],
  CRNSimulator`conc[gateLc11, 75.18534055],
  CRNSimulator`conc[gateLU1c11, 216.6280351],
  CRNSimulator`conc[reporterc11, 81.21742861],
  CRNSimulator`conc[signalU2c11, 90.60755216],
  CRNSimulator`conc[thresholdLc11, 102.7715445],
  CRNSimulator`conc[signalc11, 45]   (* input, fixed *),
  CRNSimulator`conc[signalU1c11, 45]   (* input, fixed *)
};
solc11 = CRNSimulator`SimulateRxnsys[rsysc11, tEnd];
Print["FINAL\tyout_11\t", (sp10c11[tEnd] /. solc11)];
