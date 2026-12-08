(* ::Package:: *)

(* ::Text:: *)
(*In the following code, a subscript 'M' stands for momentum and 'P' for position*)


(* ::Section:: *)
(*Marginal moments*)


\[Beta]R[wp_] = 1/(2 wp^2);
\[Gamma]R[b_] = 1/(16 b^2);
\[Beta]P[wp_] = wp^2/2;
\[Gamma]P[b_] = 2b^2;

m0[\[Beta]_, \[Gamma]_, \[Xi]_, t_] = \[Pi]^(3/2)/(2 Sqrt[\[Beta] \[Gamma] t]) Exp[-\[Xi]^2 4 \[Beta] \[Gamma] t / (\[Gamma] t + I \[Beta])] I/(\[Gamma] t + I \[Beta])^(1/2);
m1[\[Beta]_, \[Gamma]_, \[Xi]_, t_] = \[Pi]^(3/2)/(2 Sqrt[\[Beta] \[Gamma] t]) Exp[-\[Xi]^2 4 \[Beta] \[Gamma] t / (\[Gamma] t + I \[Beta])] (I \[Xi] (\[Gamma] t - I \[Beta]))/(\[Gamma] t + I \[Beta])^(3/2);
m2[\[Beta]_, \[Gamma]_, \[Xi]_, t_] = \[Pi]^(3/2)/(4 Sqrt[\[Beta] \[Gamma] t]) Exp[-\[Xi]^2 4 \[Beta] \[Gamma] t / (\[Gamma] t + I \[Beta])] (-(\[Gamma] t + I \[Beta]) + 2I \[Xi]^2 (\[Gamma] t - I \[Beta])^2)/(\[Gamma] t + I \[Beta])^(5/2);

substitutionMomentum[expr_] := Simplify[2 I u / (4 \[Gamma] \[Xi]^2) (s + 1)^(-2) (1-t) expr /. t->s/(s+1) /. s->I u^2 / (4 \[Gamma] \[Xi]^2)]
m0PSub[\[Beta]_, \[Gamma]_, \[Xi]_, u_] = substitutionMomentum[m0[\[Beta], \[Gamma], \[Xi], t]];
m1PSub[\[Beta]_, \[Gamma]_, \[Xi]_, u_] = substitutionMomentum[m1[\[Beta], \[Gamma], \[Xi], t]];
m2PSub[\[Beta]_, \[Gamma]_, \[Xi]_, u_] = substitutionMomentum[m2[\[Beta], \[Gamma], \[Xi], t]];

substitutionPosition[expr_] := Simplify[
	2 I u / (4 \[Gamma] \[Xi]^2) (
		(Log[t+1]/t expr /. t->I u^2 / (4 \[Gamma] \[Xi]^2)) -
		(Log[t-1]/t expr /. t->s+2 /. s->I u^2 / (4 \[Gamma] \[Xi]^2))
	)
]
m0RSub[\[Beta]_, \[Gamma]_, \[Xi]_, u_] = substitutionPosition[m0[\[Beta], \[Gamma], \[Xi], t]];
m1RSub[\[Beta]_, \[Gamma]_, \[Xi]_, u_] = substitutionPosition[m1[\[Beta], \[Gamma], \[Xi], t]];
m2RSub[\[Beta]_, \[Gamma]_, \[Xi]_, u_] = substitutionPosition[m2[\[Beta], \[Gamma], \[Xi], t]];


integrateFoo[foo_] := NIntegrate[
	foo[u],
	{u, 0, Infinity},
	Method->{Automatic, "SymbolicProcessing"->0},
	AccuracyGoal->20,
	PrecisionGoal->10,
	WorkingPrecision->45
]


M0P[wp_, b_, p_?NumericQ] := (8 b^2 wp^2) / Pi^3 With[{
		foo = m0PSub[\[Beta]P[wp], \[Gamma]P[b], p, #]&
	},
	Re[integrateFoo[foo]]
]
M1P[wp_, b_, p_?NumericQ] := (8 b^2 wp^2) / Pi^3 With[{
		foo = m1PSub[\[Beta]P[wp], \[Gamma]P[b], p, #]&
	},
	Re[integrateFoo[foo]]
]
M2P[wp_, b_, p_?NumericQ] := (8 b^2 wp^2) / Pi^3 With[{
		foo = m2PSub[\[Beta]P[wp], \[Gamma]P[b], p, #]&
	},
	Re[integrateFoo[foo]]
]

M0R[wp_, b_, x_?NumericQ] := 1/(4 Pi^3 b^2 wp^2) With[{
		foo = m0RSub[\[Beta]R[wp], \[Gamma]R[b], x, #]&
	},
	Re[integrateFoo[foo]]
]
M1R[wp_, b_, x_?NumericQ] := 1/(4 Pi^3 b^2 wp^2) With[{
		foo = m1RSub[\[Beta]R[wp], \[Gamma]R[b], x, #]&
	},
	Re[integrateFoo[foo]]
]
M2R[wp_, b_, x_?NumericQ] := 1/(4 Pi^3 b^2 wp^2) With[{
		foo = m2RSub[\[Beta]R[wp], \[Gamma]R[b], x, #]&
	},
	Re[integrateFoo[foo]]
]


(* ::Section:: *)
(*Reid criteria*)


(* ::Subsection:: *)
(*ORC*)


\[CapitalDelta]inf[wp_, b_, m0_, m1_, m2_] := With[{wpPrec = SetPrecision[wp, 50], bPrec = SetPrecision[b, 50]},
	2 NIntegrate[
		m2[wpPrec, bPrec, x] - m1[wpPrec, bPrec, x]^2/m0[wpPrec, bPrec, x],
		{x, 0, 1*^6},
		Method->{Automatic, "SymbolicProcessing"->0},
		AccuracyGoal->15,
		PrecisionGoal->7,
		WorkingPrecision->50,
		MaxRecursion->15
	]
]
\[CapitalDelta]infR[wp_, b_] := \[CapitalDelta]inf[wp, b, M0R, M1R, M2R]
\[CapitalDelta]infP[wp_, b_] := \[CapitalDelta]inf[wp, b, M0P, M1P, M2P]

ORCFull[bwp_] := With[{wp = 1/Sqrt[bwp], b=Sqrt[bwp]},
	2 Sqrt[\[CapitalDelta]infR[wp, b]*\[CapitalDelta]infP[wp, b]]
]
Attributes[ORCFull]={Listable};
ORCDG[bwp_, \[Alpha]_] := With[
	{wp = 1/Sqrt[bwp], b=Sqrt[bwp]},
	{\[Sigma]p = 1/wp, \[Sigma]m = 1/(2 b Sqrt[\[Alpha]])},
	2 * \[Sigma]p \[Sigma]m / (\[Sigma]p^2 + \[Sigma]m^2)
]
Attributes[ORCDG]={Listable};


(* ::Subsection:: *)
(*LRC*)


LRCDG[bwp_, \[Alpha]_] := With[
	{wp = 1/Sqrt[bwp], b=Sqrt[bwp]},
	{\[Sigma]p = 1/wp, \[Sigma]m = 1/(2 b Sqrt[\[Alpha]])},
	2 Min[\[Sigma]m/\[Sigma]p, \[Sigma]p/\[Sigma]m]
]
Attributes[LRCDG]={Listable};


(* ::Section:: *)
(*Entropic criterion (EC)*)


cR = -0.1300749;
cP = 0.5437761;

(* avoid reevaluation of m *)
mLogm[m_, x_] := With[{mAtx = m[x]},
	mAtx Log[mAtx]
]

Fp[y_] = 1/Sqrt[y]^3 (Sqrt[\[Pi]] ((1+2 y) FresnelC[Sqrt[2/\[Pi] y]]+(1-2 y) FresnelS[Sqrt[2/\[Pi] y]])-2 Sqrt[y] Sin[y+\[Pi]/4]);
Fr[y_?NumericQ] := Sqrt[y](NIntegrate[
		Log[u^4/y^2+1]/u^2 Exp[-u^2],
		{u,0,Infinity},
		Method->{Automatic},
		AccuracyGoal->20,
		PrecisionGoal->10,
		MaxRecursion->20,
		WorkingPrecision->50
	]- Re[Exp[I(3/4 \[Pi]+2y)]NIntegrate[
		Log[1+I v/y]/(2y+I v)^(3/2) Exp[-v],
		{v,0,Infinity},
		Method->{Automatic},
		AccuracyGoal->20,
		PrecisionGoal->10,
		MaxRecursion->20,
		WorkingPrecision->50
	]]
)


(*conditional entropies*)
integralI2[m0_] := 2 NIntegrate[
	mLogm[m0, x], {x, 0, Infinity},
	Method->{Automatic, "SymbolicProcessing"->0},
	AccuracyGoal->15,
	PrecisionGoal->7,
	WorkingPrecision->50,
	MaxRecursion->15
]

hR[wp_, b_] := -(-Log[Sqrt[2] \[Pi]^2 wp b] + 2 cR \[Pi]^(-3/2) - 1/2 ) + integralI2[M0R[wp, b, #]&]
hP[wp_, b_] := -(Log[2 wp b / \[Pi]^2] + cP / \[Pi]^(3/2) - 1/2) + integralI2[M0P[wp, b, #]&]

ECFull[bwp_] := With[{wp = 1/Sqrt[bwp], b=Sqrt[bwp]},
	(hR[wp, b] + hP[wp, b]) / (1+Log[\[Pi]])
]
Attributes[ECFull] = {Listable};


(*Parity assisted steering criterion*)
Er[bwp_] := With[{wp = 1/Sqrt[bwp], b=Sqrt[bwp]},
	8/\[Pi]^(3/2) NIntegrate[Fr[u^2]Erfc[2Sqrt[2] b/wp u], {u, 0, Infinity}]-1
]
Attributes[Er] = {Listable};
Ep[bwp_] := With[{wp = 1/Sqrt[bwp], b=Sqrt[bwp]},
	4/\[Pi]^(3/2) NIntegrate[Fp[u^2]Erfc[wp / (2b) u], {u, 0, Infinity}]-1
]
Attributes[Ep] = {Listable};
