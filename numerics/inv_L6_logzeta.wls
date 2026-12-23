(* ::Package:: *)

(* Log-zeta through the Lambert swap -- Wolfram Language companion of numerics/inv_L6_logzeta.py
   QL(x) = Sum[ Lambda(n)/Log[n] L(n x)/Sqrt[n] ]  over prime powers n = p^k,
   L(y) = W0(e^{-1-y}) / (1 + W0(e^{-1-y}))
   Integrate[ x^(v-1) QL(x), {x,0,Infinity} ] = Gamma[v]/Sqrt[2 Pi] * etaStar[v+1/2] * Log[Zeta[v+1/2]]   (Re v > 1/2)
   QL(x) ~ cL / (Sqrt[x] Log[1/x])  as x -> 0,   cL = etaStar[1]/Sqrt[2] = Integrate[L[y]/Sqrt[y], {y,0,Infinity}]
   von Mangoldt weights: QM(x) = Sum[ Lambda(n) L(n x)/Sqrt[n] ], Mellin transform with -Zeta'/Zeta, QM(x) ~ cL/Sqrt[x].
   Everything is printed explicitly with Print, so the script works in a notebook, a script or Wolfram Cloud. *)

Clear["Global`*"];

(* --- arithmetic data: only prime powers carry Lambda(n) > 0 --- *)
NN = 200000;
alln = Range[2, NN];
lamAll = MangoldtLambda[alln];
nn = Pick[alln, Positive[lamAll]];          (* prime powers p^k <= NN *)
lam = Pick[lamAll, Positive[lamAll]];
coefL = N[lam/(Log[nn] Sqrt[nn])];          (* Lambda(n)/(Log[n] Sqrt[n]) = 1/(k Sqrt[n]) at n = p^k *)
coefM = N[lam/Sqrt[nn]];                    (* Lambda(n)/Sqrt[n] *)
Print["prime powers up to ", NN, ": ", Length[nn]];

(* --- the Lambert function L (works on numbers and on lists) --- *)
Lfun[y_] := Module[{t = ProductLog[E^(-1 - y)]}, t/(1 + t)];
Print["L(0) = ", N[Lfun[0], 12]];

(* --- kernel data w(n), etaStar(s), G(v) ---
   w(n) -> 1, so Sum[(-1)^(n-1) w(n) n^(-s)] converges only conditionally (error ~ 1/(2 N^Re s) after truncation).
   Acceleration: subtract the Stirling part  w(n) ~ c0 + c1/n + c2/n^2 + c3/n^3  (c = {1, -1/12, 1/288, 139/51840})
   and sum that part in closed form via the Dirichlet eta function:  Sum[(-1)^(n-1) n^(-s)] = DirichletEta[s]. *)
NW = 2000;
nw = N[Range[NW], 30];
wn = Exp[-(LogGamma[nw] + (1/2 - nw) Log[nw] + nw - Log[2 Pi]/2)];   (* w(n) = 1/GammaStar(n) *)
sgn = (-1)^(Range[NW] - 1);                                            (* (-1)^(n-1) *)
ck = {1, -1/12, 1/288, 139/51840};
poly = Sum[ck[[k + 1]] nw^(-k), {k, 0, 3}];
etaStar[s_?NumericQ] :=
  Total[sgn (wn - poly) nw^(-s)] + Sum[ck[[k + 1]] DirichletEta[s + k], {k, 0, 3}];
G[v_?NumericQ] := Gamma[v]/Sqrt[2 Pi] etaStar[v + 1/2];
Print["etaStar(1/2) = ", N[etaStar[1/2], 12], "   (closed form Sqrt[2 Pi] L(0) = 0.545972980103...)"];

(* --- the two sums --- *)
QL[x_?NumericQ] := Total[coefL Lfun[nn x]];
QM[x_?NumericQ] := Total[coefM Lfun[nn x]];

(* --- constants --- *)
cL = 2 NIntegrate[Lfun[t^2], {t, 0, 1, 3, Infinity}, WorkingPrecision -> 20, MaxRecursion -> 20];
Print["cL = Integrate[L[y]/Sqrt[y], {y,0,Infinity}] = ", cL];
Print["etaStar[1]/Sqrt[2] = ", N[etaStar[1]/Sqrt[2], 10], "   (expected 0.4452017178...)"];
Print["sharp-cutoff constant 2 L(0) = ", N[2 Lfun[0], 10]];

(* --- asymptotics: first column -> cL (slowly), second column -> cL --- *)
tbl = Table[{x = 10.^-k, N[QL[x] Sqrt[x] Log[1/x], 8], N[QM[x] Sqrt[x], 8]}, {k, 4}];
Print[Grid[Prepend[tbl, {"x", "QL Sqrt[x] Log[1/x]", "QM Sqrt[x]"}], Alignment -> Left]];

(* --- Mellin identities, with x = e^{-u} --- *)
Print["{v, int QL, G Log[Zeta], rel.err, int QM, G (-Zeta'/Zeta), rel.err}"];
Do[
  Module[{iL, iM, rL, rM},
    iL = NIntegrate[Exp[-u v] QL[Exp[-u]], {u, -8, 60}];
    iM = NIntegrate[Exp[-u v] QM[Exp[-u]], {u, -8, 60}];
    rL = G[v] Log[Zeta[v + 1/2]];
    rM = G[v] (-Zeta'[v + 1/2]/Zeta[v + 1/2]);
    Print[{v, iL, N[rL, 12], Abs[iL/rL - 1], iM, N[rM, 12], Abs[iM/rM - 1]} // InputForm]],
  {v, {1.5, 2.0, 3.0}}];
