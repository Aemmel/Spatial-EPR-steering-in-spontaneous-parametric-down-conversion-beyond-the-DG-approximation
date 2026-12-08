(* ::Package:: *)

(* sinc-based wave function *)
Am[bwp_,m_,p_?NumericQ,q_?NumericQ] := 1/\[Pi] NIntegrate[
	Exp[-((p^2+q^2+2 p q Cos[\[Theta]])/(4 bwp))] Cos[m \[Theta]] Sinc[bwp ( p^2+q^2-2 p q Cos[\[Theta]])],
	{\[Theta],0,\[Pi]},
	AccuracyGoal->12,
	PrecisionGoal->6
]

(*Consistency check for the DG approximation, with \[Alpha]=1*)
(*Am[bwp_,m_,p_?NumericQ,q_?NumericQ] := 1/\[Pi] NIntegrate[
	Exp[-((p^2+q^2+2 p q Cos[\[Theta]])/(4 bwp))] Cos[m \[Theta]] Exp[-bwp ( p^2+q^2-2 p q Cos[\[Theta]])],
	{\[Theta],0,\[Pi]},
	AccuracyGoal->12,
	PrecisionGoal->6
]*)

(*
  General note for my dictionary block stuff
  I use the following nomen-clature: GKGrid = {panel1, panel2, panel3, ...}, with paneli = {{a_i, b_i}, {points}, {weightsGK}, {weightsG}}
  Then, I always reference my blocks using foo[dict,..., panel1, panel2]
  However, the dictionary itself uses dict[{{a_1, b_1}, {a_2, b_2}}] for keys
  Only inside the functions do I then access the key pairs itself!
  A bit confusing... oh well..
  
  Also, I always use the following convention: in dict[panel1, panel2], panel1 gives the row and panel2 the column.
  I only keep the upper diagonal matrix, i.e. row <= column!
*)

(* get the (i, j) block of dict *)
(* transposes automatically when a_j < a_i *)
getBlock[dict_, paneli_, panelj_] := With[
	{a = paneli[[1]], b = panelj[[1]]},
	If[
		a[[1]] <= b[[1]],
		dict[{a, b}],
		Transpose[dict[{b, a}]]
	]
]

(* Add the new panel 'panel' to the dict. *)
(* Assumes that panel does not yet exist, otherwise it overwrites *)
(* Modifies dict in place *)
addPanelTo[dict_, bwp_, m_, panel_, GKGrid_] := Module[
	{
		posDiag = Position[GKGrid, panel][[1, 1]],
		newRows, newCols,
		newBlocks,
		newBlockVals,
		newKeys
	},
	(* Trim rows and coloumns, such that only the upper diagonal form is computed *)
	(* newCols keeps the diagonal element while newRows does not *)
	newRows = If[posDiag > 1,
		GKGrid[[;; posDiag - 1]],
		{ }
	];
	newCols = GKGrid[[posDiag ;;]];
	
	newBlocks = Join[
		Table[{row, panel}, {row, newRows}],
		Table[{panel, col}, {col, newCols}]
	];
	
	(* Delete panels already present in dict. *)
	(* No need to recompute. *)
	newBlocks = DeleteCases[newBlocks, _?( KeyExistsQ[dict, { #[[1, 1]], #[[2, 1]] }] &)];
	
	(* compute whole panel in parallel *)
	(* switch off General::munfl, as Am can get very small, however it's fine
       if Mathematica treats it as zero. However for some reason this warning
       can still slip through. Seems to be an issue with `ParallelTable`, as it
       doesn't happen with `Table` *)
	newBlockVals = ParallelTable[
		Sqrt[pi pj] Quiet[Am[bwp, m, pi, pj],{General::munfl}],
		{b, newBlocks}, {pi, b[[1, 2]]}, {pj, b[[2, 2]]}
	];
	
	newKeys = Table[
		{ b[[1, 1]], b[[2, 1]] },
		{b, newBlocks}
	];
	
	(* add the new values to the dict *)
	Do[
		dict[newKeys[[i]]] = newBlockVals[[i]],
		{i, Length[newKeys]}
	];
]
SetAttributes[addPanelTo, HoldFirst]

(* Deletes panel a from the matrix, i.e. all blocks that contain panel. *)
(* Modifies dict in place. *)
deletePanelFrom[dict_, panel_, GKGrid_] := With[
	{
		keys = Join[
			Table[{panel[[1]], p}, {p, GKGrid[[;;, 1]]}],
			Table[{p, panel[[1]]}, {p, GKGrid[[;;, 1]]}]
		]
	},
	(* not all keys exist, but non-existing keys are ignored by KeyDropFrom *)
	KeyDropFrom[dict, keys]
]
SetAttributes[deletePanelFrom, HoldFirst]

refinePanelOf[dict_, bwp_, m_, panel_, GKGrid_]:=Module[
	{
		panelPos = Position[GKGrid, panel][[1, 1]],
		newGKGrid = GKGrid
	},
	deletePanelFrom[dict, panel, GKGrid];
	
	newGKGrid = refineGKGridPanel[GKGrid, panelPos];
	
	addPanelTo[dict, bwp, m, newGKGrid[[panelPos]], newGKGrid];
	addPanelTo[dict, bwp, m, newGKGrid[[panelPos + 1]], newGKGrid];
	
	newGKGrid
]
SetAttributes[refinePanelOf, HoldFirst]

appendPanelTo[dict_, bwp_, m_, GKGrid_, panelSize_] := Module[
	{
		newGKGrid = GKGrid
	},
	newGKGrid = appendGKGridPanel[newGKGrid, panelSize];
	
	addPanelTo[dict, bwp, m, newGKGrid[[-1]], newGKGrid];
	
	newGKGrid
]
SetAttributes[appendPanelTo, HoldFirst]

(* Approximate size of the first panel *)
(* Resolves the first 'main lobe', which can, however *)
(* span multiple oscillations *)
firstPanelSize[bwp_, m_]:=If[m==0,
	Sqrt[\[Pi]/(2bwp)],
	Sqrt[Max[(2m bwp )/Sqrt[1+16bwp^4],(4m^2-3bwp)/(6(1+16bwp^4))]+\[Pi]/bwp]
]

(* Give a rough estimate for the width, such that p0 + nextNOscillations[...] *)
(* contains roughly n oscillations *)
nextNOscillations[bwp_, m_, n_, p0_]:=With[
	{n0=(2bwp p0^2)/\[Pi]},
	Sqrt[(\[Pi](n0+n))/(2bwp)] - p0
]

(*standard convergence check with precision \[Epsilon]r and accuracy \[Epsilon]a*)
checkConv[true_,approx_,\[Epsilon]r_,\[Epsilon]a_]:=Abs[true-approx]<\[Epsilon]r Abs[true]+\[Epsilon]a;

(*Clear memoized value of function*)
ClearCache[f_]:=DownValues[f]=DeleteCases[DownValues[f],_?(FreeQ[First[#],Pattern]&)];

(*return both minimum value and position of the first occurence of the minimum value*)
minArgMin[list_]:={#,Position[list,#][[1,1]]}&@Min[list]

(*return both maximum value and position of the first occurence of the maximum value*)
maxArgMax[list_]:={#,Position[list,#][[1,1]]}&@Max[list]

(* gives the last element of the Aitken sequence *)
(* give infinity if list is too small, to make convergence checks simple *)
aitkenValue[list_] := If[Length[list] > 2,
	With[
		{n0 = list[[-3]], n1 = list[[-2]], n2 = list[[-1]]},
		n2 - (n2 - n1)^2 / ( (n2 - n1) - (n1 - n0) )
	],
	Infinity
]

(*******************)
GKNumPoints = 5;
GKPrecision = 20;
{pointsGK, weightsGK, errWeightsGK} = NIntegrate`GaussKronrodRuleData[GKNumPoints,GKPrecision];
weightsG = Chop[weightsGK-errWeightsGK];

(*interval, GK points, GK weights, and G weights on Interval (a,b) *)
GKForInterval[a_, b_]:=With[
	{stretch = b-a},
	{
		{a, b},
		a + stretch*pointsGK,
		stretch*weightsGK,
		stretch*weightsG
	}
]

(*split i-th panel into two panels of equal size. Returns points, GK weights, and G weights*)
refineGKGridPanel[GKGrid_,i_]:=Module[
	{
		a=GKGrid[[i,1,1]],
		b,
		c=GKGrid[[i,1,2]],
		gk1,gk2,
		newGK=GKGrid
	},
	b=(a+c)/2;

	gk1=GKForInterval[a,b];
	gk2=GKForInterval[b,c];
	
	(*I need to replace one element with two. This way works, though it feels hacky*)
	newGK[[i]]=gk1;
	Insert[newGK,gk2,i+1]
]

(*add GK Panel to GKGrid*)
(*If GKGrid spanned (a,b) (note open boundary), it now spans (a, b+panelSize)*)
appendGKGridPanel[GKGrid_,panelSize_]:=With[
	{b=GKGrid[[-1,1,2]]},
	Join[GKGrid,{GKForInterval[b,b+panelSize]}]
]

(*Return A_ij kernel in block matrix form*)
computeKernelMatrixBlockForm[dict_, GKGrid_] := Table[
	getBlock[dict, a, b],
	{a, GKGrid}, {b, GKGrid}
]


(*Constructs the weight matrix, i.e., given w=(w_i)_i it constructs the matrix*)
(*W_{ij} = \[Sqrt]w_i w_j*)
(*Retains the block structure, thus it returns a block matrix*)
constructWeightMatrix[weights_]:=Sqrt@Table[
	KroneckerProduct[x,y],
	{x,weights},{y,weights}
]

constructBMatrix[GKGrid_,AMatrix_]:=With[
	{
		weightMatGK=constructWeightMatrix[GKGrid[[;;,3]]],
		weightMatG=constructWeightMatrix[GKGrid[[;;,4]]]
	},
	{
		AMatrix*weightMatGK,
		AMatrix*weightMatG
	}
]

flattenBlockMatrix[mat_]:=ArrayFlatten[mat,2]

(*Compute Subscript[K, Num] while retaining the block form*)
(*Meaning, for a block Matrix B=Subscript[(B^(a,b)), a,b] and B^(a,b)=Subscript[(Subscript[B, ij]), i \[Element] Ia, j \[Element] Ib ]it returns*)
(*the matrix Subscript[K, Num;a,b]=Tr(B^(a,b)^2)*)
(*Values can get very small of the order of 10^(-300). To suppress warnings, we choose a reasonable cutoff of 10^-100*)
KNumBlockForm[blockMat_] := Chop[Total[blockMat^2,{3,4}], 1*^-100]

(*Identify which panel has the largest deviation when comparing GK and G*)
(*For the matrix Subscript[\[CapitalDelta]K, Num]=Subscript[(Subscript[\[CapitalDelta]K, Num;a,b]), a,b] and Subscript[\[CapitalDelta]K, Num]=|Subscript[K, Num]^G - Subscript[K, Num]^GK|, i.e. the difference between Gauss and GK,*)
(*the contribution of panel a is then given by Subscript[\[CapitalDelta]K, Num;a,a]+2 Subscript[\[CapitalSigma], b != a] Subscript[\[CapitalDelta]K, Num;a,b]*)
worstPanelOfKNumBlockForm[KNumMatGK_,KNumMatG_]:=With[
	{KNumDiff=Abs[KNumMatGK-KNumMatG]},
	maxArgMax[
		2Total/@KNumDiff-Diagonal[KNumDiff]
	]
]

(*Check the convergence for Subscript[K, Num] w.r.t. GK-G via the triangle inequality*)
(*|Tr((B^GK)^2) - Tr((B^G)^2)| = |Subscript[\[CapitalSigma], a,b]( Tr((B^(GK,(a,b)))^2) - Tr((B^(G,(a,b)))^2) )| <= Subscript[\[CapitalSigma], a,b]|Tr((B^(GK,(a,b)))^2) - Tr((B^(G,(a,b)))^2)|*)
(*= Subscript[\[CapitalSigma], a,b]|Subscript[(Subscript[K, Num]^GK), ab] - Subscript[(Subscript[K, Num]^G), ab]|< \[Epsilon]r |Subscript[K, Num]^GK| + \[Epsilon]a*)
(*Avoids possible cancellation of the individual blocks*)
convCheckKNumBlockForm[KNumMatGK_,KNumMatG_,\[Epsilon]r_,\[Epsilon]a_]:=With[
	{\[CapitalDelta]=Total[Abs[KNumMatGK-KNumMatG],2]},
	\[CapitalDelta] < \[Epsilon]r Abs[Total[KNumMatGK, 2]] + \[Epsilon]a
]

(*Utilize the fact that Tr[M.M] = Tr[M^2]*)
(*M.M denotes matrix multiplication and M^2 is elementwise squaring*)
KNumDenom[BBlock_]:=With[
	{B=flattenBlockMatrix[BBlock]},
	{
		Total[B^2, 2],
		Total[(B . B)^2, 2]
	}
]

(* converge a given region, specified by the endpoints of startingGKGrid *)
(* i.e. the grid gets refined but not enlarged *)
convergeRegionOf[
	dict_,
	bwp_,
	m_,
	startingGKGrid_,
	OptionsPattern[{
		Precision->1*^-4,
		Accuracy->1*^-10,
		"Debug"->False
	}]
]:=Module[
	{
		GKGrid=startingGKGrid,
		A,
		BGK,BG,KnGKBlock,KnGBlock,
		KnGKOld,KnGKNew,KdGKOld,KdGKNew,
		KnGNew,KdGNew,
		max\[CapitalDelta],panelPos,
		convKnGGK = False, convKdGGK = False, convKn = False, convKd = False, convKnGGKStrict = False,
		\[Epsilon]r=OptionValue[Precision],\[Epsilon]a=OptionValue[Accuracy],
		numRefinements=1
	},
	(*Note: I always keep the block form of the matrices! The flattening is only ever*)
	(*done inside the helper functions!*)
	
	A = computeKernelMatrixBlockForm[dict, GKGrid];
	
	{BGK, BG} = constructBMatrix[GKGrid,A];
	
	(*Initialize with \[Infinity] for first iteration*)
	(*KnGKOld=Infinity;
	KdGKOld=Infinity;*)
	{KnGKOld, KdGKOld} = KNumDenom[BGK];
	
	Until[convKnGGK && convKdGGK && convKn && convKd && convKnGGKStrict,
		(*grid refinement*)
		KnGKBlock = KNumBlockForm[BGK];
		KnGBlock = KNumBlockForm[BG];
		{max\[CapitalDelta], panelPos} = worstPanelOfKNumBlockForm[KnGKBlock,KnGBlock];
		If[OptionValue["Debug"],
			Print["XXX Refinement step ",numRefinements];
			numRefinements++;
			Print["Refining panel (", N[GKGrid[[panelPos, 1, 1]], 4], ", ", N[GKGrid[[panelPos, 1, 2]], 4], ")"," based on max error ",max\[CapitalDelta]];
		];
		
		GKGrid = refinePanelOf[dict, bwp, m, GKGrid[[panelPos]], GKGrid];
		
		(*recompute Kernel*)
		A = computeKernelMatrixBlockForm[dict, GKGrid];
		{BGK, BG} = constructBMatrix[GKGrid, A];
		
		(*recompute all relevant K quantities*)
		{KnGKNew, KdGKNew} = KNumDenom[BGK];
		{KnGNew, KdGNew} = KNumDenom[BG];
		
		(*Gauss--Gaus-Kronrod convergence check*)
		convKnGGK = checkConv[KnGKNew, KnGNew, \[Epsilon]r, \[Epsilon]a];
		convKdGGK = checkConv[KdGKNew, KdGNew, \[Epsilon]r, \[Epsilon]a];
		
		KnGKBlock=KNumBlockForm[BGK];
		KnGBlock=KNumBlockForm[BG];
		convKnGGKStrict=convCheckKNumBlockForm[KnGKBlock, KnGBlock, 2.5 * \[Epsilon]r, \[Epsilon]a];
		(* convKnGGKStrict with \[Epsilon]r would imply convKnGGK as per the triangle inequality *)
		
		(*old--new convergence check. For this, always use GK*)
		convKn=checkConv[KnGKNew,KnGKOld,\[Epsilon]r,\[Epsilon]a];
		convKd=checkConv[KdGKNew,KdGKOld,\[Epsilon]r,\[Epsilon]a];
		
		If[OptionValue["Debug"],
			Print["Convergence of G vs GK? N=",convKnGGK,", D=",convKdGGK,", strict? ",convKnGGKStrict];
			Print["GK: \!\(\*SubscriptBox[\(K\), \(N\)]\)=",KnGKNew,", \!\(\*SubscriptBox[\(K\), \(D\)]\)=",KdGKNew];
			Print["G: \!\(\*SubscriptBox[\(K\), \(N\)]\)=",KnGNew,", \!\(\*SubscriptBox[\(K\), \(D\)]\)=",KdGNew];
			Print["Convergence of Old vs New? N=",convKn,", D=",convKd];
			Print["New: \!\(\*SubscriptBox[\(K\), \(N\)]\)=",KnGKNew,", \!\(\*SubscriptBox[\(K\), \(D\)]\)=",KdGKNew];
			Print["Old: \!\(\*SubscriptBox[\(K\), \(N\)]\)=",KnGKOld,", \!\(\*SubscriptBox[\(K\), \(D\)]\)=",KdGKOld];
			Print["Rel. deviations \!\(\*SubscriptBox[\(\[Delta]K\), \(N\)]\)=",Abs[(KnGKNew-KnGKOld)/KnGKNew],", \!\(\*SubscriptBox[\(\[Delta]K\), \(D\)]\)=",Abs[(KdGKNew-KdGKOld)/KdGKNew]];
			Print["----------------------------"];
		];
		
		KnGKOld = KnGKNew;
		KdGKOld = KdGKNew;
	];
	
	(* for m != 0, we get each contribution twice, once from m and once from -m *)
	If[m==0,
		{GKGrid, KnGKNew, KdGKNew},
		{GKGrid, 2*KnGKNew, 2*KdGKNew}
	]
]
SetAttributes[convergeRegionOf, HoldFirst]

(* converge Subscript[K, Num] and Subscript[K, Denom] for a given m *)
(* to properly check for convergence, it is not sufficient *)
(* to only consider Subscript[(K^m), Num] and Subscript[(K^m), Denom] separately, as in the end *)
(* I am interested in (Subscript[\[CapitalSigma], m] Subscript[(K^m), Num])^2 / Subscript[\[CapitalSigma], m] Subscript[(K^m), Denom] and so I need *)
(* the values up to m-1 (which are already summed) *)
convergeKm[
	bwp_,
	m_,
	KNumMMinusOne_,
	KDenomMMinusOne_,
	OptionsPattern[{
		Precision->1*^-4, 
		Accuracy->1*^-10, 
		"Debug"->False,
		"NumNewOsc" -> 3
	}]
] := Module[
	{
		dict = <||>,
		GKGrid = { GKForInterval[0, firstPanelSize[bwp, m]] },
		KnOld, KnNew,
		KdOld, KdNew,
		KOld, KNew,
		pmax,
		convKn = False, convKd = False, convK = False,
		\[Epsilon]r = OptionValue[Precision], \[Epsilon]a = OptionValue[Accuracy],
		numNewOsc = OptionValue["NumNewOsc"],
		cvR
	},
	(* initialize dict with initial grid *)
	addPanelTo[dict, bwp, m, GKGrid[[1]], GKGrid];
	pmax = GKGrid[[1, 1, 2]];
	
	(* shorthand because I pass options *)
	cvR[grid_]:=convergeRegionOf[
		dict,
		bwp, 
		m,
		grid,
		Precision -> \[Epsilon]r,
		Accuracy -> \[Epsilon]a,
		"Debug" -> OptionValue["Debug"] === "Full"
	];
	
	{ GKGrid, KnNew, KdNew } = cvR[GKGrid];
	 
	(* handles KDenomMMinusOne = 0 correctly*)
	KNew = (KNumMMinusOne + KnNew)^2 / (KDenomMMinusOne + KdNew);
	
	Until[convKn && convKd && convK,
		(* append panels until pmax' = 1.3 pmax *)
		Until[GKGrid[[-1,1,2]] >= 1.3 pmax,
			GKGrid = appendPanelTo[dict, bwp, m, GKGrid, nextNOscillations[bwp, m, numNewOsc, GKGrid[[-1, 1, 2]]]];
		];
		
		(*
		TODO: currently, the tail is still underestimated/the domain is not large enough. This always 
		leads to an underestimation of K, but only slightly.
		Fix this at some point.
		*)
		
		If[OptionValue["Debug"] === "Full",
			Print["Added panels (", N[pmax, 4], ", ", N[GKGrid[[-1,1,2]], 4], ")"];
		];
		pmax = GKGrid[[-1, 1, 2]];
		
		KnOld = KnNew;
		KdOld = KdNew;
		KOld = KNew;
		{ GKGrid, KnNew, KdNew } = cvR[GKGrid]; 
		
		KNew = (KNumMMinusOne + KnNew)^2/(KDenomMMinusOne + KdNew);
		
		convKn = checkConv[KNumMMinusOne + KnNew, KNumMMinusOne + KnOld, \[Epsilon]r, \[Epsilon]a];
		convKd = checkConv[KDenomMMinusOne + KdNew, KDenomMMinusOne + KdOld, \[Epsilon]r, \[Epsilon]a];
		convK = checkConv[KNew, KOld, \[Epsilon]r, \[Epsilon]a];
		
		If[OptionValue["Debug"] === "Full",
			Print["After panel addition and convergence: \!\(\*SubscriptBox[\(K\), \(Num\)]\)=", KnNew, ", \!\(\*SubscriptBox[\(K\), \(Denom\)]\)=", KdNew];
			Print["Num converged? ", convKn, ", Denom converged? ", convKd];
			Print["New total K=", KNew];
			Print["K converged? ", convK];
			Print["..................."]
		];
	];
	
	If[OptionValue["Debug"] =!= False,
		Print["Converged \!\(\*SubscriptBox[\(K\), \(m\)]\) with final grid size (0, ", GKGrid[[-1, 1, 2]], ")"];
	];
	
	(* make sure cache is cleared. Probably not necessary *)
	dict = <||>;
	
	{ KnNew, KdNew }
]

schmidtK[
	bwp_,
	OptionsPattern[{
		Precision -> 1*^-4, 
		Accuracy -> 1*^-10, 
		"Debug" -> False,
		"NumNewOsc" -> 3
	}]
] := Module[
	{
		m = 0,
		KnNew = 0, KdNew = 0, KNew = 0,
		KnOld, KdOld, KOld,
		KVals = {},
		convKn = False, convKd = False, convK = False, convAitken = False,
		\[Epsilon]r = OptionValue[Precision], \[Epsilon]a = OptionValue[Accuracy],
		numNewOsc = OptionValue["NumNewOsc"]
	},
	Until[convKn && convKd && convK && m > 2 (*safety check*),
		KnOld = KnNew;
		KdOld = KdNew;
		
		{ KnNew, KdNew } += convergeKm[
			bwp, 
			m,
			KnOld,
			KdOld,
			Precision -> \[Epsilon]r,
			Accuracy -> \[Epsilon]a,
			"Debug" -> OptionValue["Debug"],
			"NumNewOsc" -> numNewOsc
		];
		
		KOld = KNew;
		KNew = KnNew^2/KdNew;
		AppendTo[KVals, KNew];
		
		convKn = checkConv[KnNew, KnOld, \[Epsilon]r, \[Epsilon]a];
		convKd = checkConv[KdNew, KdOld, \[Epsilon]r, \[Epsilon]a];
		convK = checkConv[KNew, KOld, \[Epsilon]r, \[Epsilon]a];
		convAitken = checkConv[aitkenValue[KVals], KNew, \[Epsilon]r, \[Epsilon]a];
		
		If[OptionValue["Debug"] =!= False,
			Print["Done with m=", m];
			Print["\!\(\*SubscriptBox[\(K\), \(Num\)]\)=", KnNew, ", \!\(\*SubscriptBox[\(K\), \(Denom\)]\)=", KdNew, ", and total K=", KNew];
			Print["Num converged? ", convKn, ", Denom converged? ", convKd, ", K converged? ", convK];
			If[OptionValue["Debug"]==="Full", Print["\n\n"]];
		];
		
		m++;
	];
	
	KNew
]
Attributes[schmidtK] = {Listable};
(***********)


schmidtKDG[bwp_, \[Alpha]_] := 1/4 * (2 Sqrt[\[Alpha]] bwp + 1 / (2 Sqrt[\[Alpha]] bwp))^2
Attributes[schmidtKDG] = {Listable};
