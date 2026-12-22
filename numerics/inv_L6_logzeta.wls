(* ::Package:: *)

(* Log-zeta through the Lambert swap -- Wolfram Language companion of numerics/inv_L6_logzeta.py
   QL(x) = Sum[ Lambda(n)/Log[n] L(n x)/Sqrt[n], {n,2,N} ],  L(y) = W0(e^{-1-y}) / (1 + W0(e^{-1-y}))
   Integrate[ x^(v-1) QL(x), {x,0,Infinity} ] = Gamma[v]/Sqrt[2 Pi] * etaStar[v+1/2] * Log[Zeta[v+1/2]]   (Re v > 1/2)
   QL(x) ~ cL / (Sqrt[x] Log[1/x])  as x -> 0,   cL = etaStar[1]/Sqrt[2] = Integrate[L[y]/Sqrt[y], {y,0,Infinity}]
   von Mangoldt weights: QM(x) = Sum[ Lambda(n) L(n x)/Sqrt[n] ], Mellin transform with -Zeta'/Zeta, QM(x) ~ cL/Sqrt[x]. *)

Clear["Global`*"];

(* --- arithmetic data --- *)
NN = 200000;
nn = Range[2, NN];
lam = MangoldtLambda[nn];
coefL = lam/(Log[nn] Sqrt[nn]);     (* \[CapitalLambda](n)/(Log[n] Sqrt[n]) = 1/(k Sqrt[n]) at n = p^k *)
coefM = lam/Sqrt[nn];                (* \[CapitalLambda](n)/Sqrt[n] *)

(* --- the Lambert function L and the kernel data w(n), etaStar(s) --- *)
Lfun[y_?NumericQ] := Module[{t = ProductLog[E^(-1 - y)]}, t/(1 + t)];
Lfun[y_List] := Module[{t = ProductLog[E^(-1 - y)]}, t/(1 + t)];
NW = 200000;
nw = Range[NW];
wn = Exp[-(LogGamma[nw] + (1/2 - nw) Log[nw] + nw - Log[2 Pi]/2)];   (* w(n) = 1/GammaStar(n) *)
etaStar[s_?NumericQ] := Total[(-1)^(nw - 1) wn nw^(-s)];
G[v_?NumericQ] := Gamma[v]/Sqrt[2 Pi] etaStar[v + 1/2];

(* --- the two sums --- *)
QL[x_?NumericQ] := Total[coefL Lfun[nn x]];
QM[x_?NumericQ] := Total[coefM Lfun[nn x]];

(* --- constants --- *)
cL = NIntegrate[Lfun[t^2], {t, 0, 1, 3, Infinity}, WorkingPrecision -> 20]*2;
Print["cL = Integrate[L[y]/Sqrt[y], {y,0,Infinity}] = ", cL];
Print["etaStar[1]/Sqrt[2] = ", N[etaStar[1]/Sqrt[2], 10], "   (truncation tail of etaStar[1] ~ 1/(8 NW))"];
Print["sharp-cutoff constant 2 L(0) = ", N[2 Lfun[0.], 10]];

(* --- asymptotics --- *)
Print["x     QL Sqrt[x] Log[1/x]  (-> cL)     QM Sqrt[x]  (-> cL)"];
tbl = Table[{x = 10.^-k, N[QL[x] Sqrt[x] Log[1/x], 8], N[QM[x] Sqrt[x], 8]}, {k, 4}];
Do[Print[tbl[[i]] // InputForm], {i, Length[tbl]}];

(* --- Mellin identities, with x = e^{-u} --- *)
Print["v    Integrate x^(v-1) QL    G Log[Zeta]      rel       Integrate x^(v-1) QM    G (-Zeta'/Zeta)   rel"];
Do[
  {v, NIntegrate[Exp[-u v] QL[Exp[-u]], {u, -8, 60}], N[G[v] Log[Zeta[v + 1/2]], 12]},
  NIntegrate[Exp[-u v] QM[Exp[-u]], {u, -8, 60}], N[G[v] (-Zeta'[v + 1/2]/Zeta[v + 1/2]), 12]} // InputForm // Print,
  {v, {1.5, 2.0, 3.0}}];
