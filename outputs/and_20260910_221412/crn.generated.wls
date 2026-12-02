(* ============================================================================
   circuits/and/crn.wls  --  Layer 1 (CRNSimulator) spec for the AND circuit
   ----------------------------------------------------------------------------
   This is the EXACT reaction network that Visual DSD compiles dsd.dna down to,
   transcribed 1:1 so Layer 1 and Layer 2 solve the same ODE system. Obtained
   with:  ClassicDSD.exe --text circuits/and/dsd.dna

       | 1 Input2
       | 1 Input1
       | 10 AND
       | AND + Input1 <->{0.0003}{0.1126} sp7
       | sp7 + Input2 ->{0.0003}       sp5 + Output
       | AND + Input2 <->{0.0003}{0.1126} sp6
       | sp6 + Input1 ->{0.0003}       sp5 + Output

   Double-toehold AND gate {1^*}[2 3]{4^*}: either input can bind first
   (reversibly, kf=3e-4 /nM/s, kr=0.1126 /s) to give a singly-triggered
   intermediate (sp7 / sp6); the second input then releases Output <2 3>
   irreversibly. sp5 is the spent gate/waste duplex.

   NOTES (SUA-27 context):
   - Every package symbol is fully qualified with  CRNSimulator`  to dodge the
     context-shadowing bug (bare rxn/revrxn/conc/SimulateRxnsys can resolve to
     empty Global` symbols).
   - Species are Gate / In1 / In2 / Yout / sp5-7 -- NOT AND / Input / Output,
     which are System` symbols in Wolfram and would collide.
   - Loading CRNSimulator.m throws a wall of Notation / FrontEndObject warnings
     with no front end present. Cosmetic; ignore.
   - The orchestrator swaps C:/Users/Tom/Documents/ClaudeAccesible/CRNSimulator/src/core/CRNSimulator.m for the absolute path to
     .../CRNSimulator/src/core/CRNSimulator.m before running.
   ----------------------------------------------------------------------------
   Output contract parsed by pipeline/orchestrator.ipynb:
     FINAL <tab> <species> <tab> <value>
     TRACE_HEADER <tab> Time <tab> s1 <tab> ...
     TRACE <tab> <t> <tab> <v1> <tab> ...
   ============================================================================ *)

Get["C:/Users/Tom/Documents/ClaudeAccesible/CRNSimulator/src/core/CRNSimulator.m"];

tEnd = 1000000;      (* directive simulation { final = 1000000.0 } *)
kf   = 0.0003;       (* /nM/s  toehold bind   *)
kr   = 0.1126;       (* /s     toehold unbind *)

rsys = {
  CRNSimulator`revrxn[Gate + In1, sp7, kf, kr],
  CRNSimulator`rxn[sp7 + In2, sp5 + Yout, kf],
  CRNSimulator`revrxn[Gate + In2, sp6, kf, kr],
  CRNSimulator`rxn[sp6 + In1, sp5 + Yout, kf],

  CRNSimulator`conc[In1,   1],   (* 1 Input1 *)
  CRNSimulator`conc[In2,   1],   (* 1 Input2 *)
  CRNSimulator`conc[Gate, 10],   (* 10 AND   *)
  CRNSimulator`conc[Yout,  0]
};

sol = CRNSimulator`SimulateRxnsys[rsys, tEnd];

Print["FINAL\tYout\t", (Yout[tEnd] /. sol)];
Print["FINAL\tIn1\t",  (In1[tEnd]  /. sol)];
Print["FINAL\tIn2\t",  (In2[tEnd]  /. sol)];

Print["TRACE_HEADER\tTime\tIn1\tIn2\tYout"];
Do[
  Print["TRACE\t", N[tt], "\t",
        (In1[tt]  /. sol), "\t",
        (In2[tt]  /. sol), "\t",
        (Yout[tt] /. sol)],
  {tt, 0, tEnd, tEnd/50}
];
