(* ::Package:: *)

(* ::Section:: *)
(*FactorizeMastersSector*)


(*spacetime dimension*)
$DVar=d;
RecursionLimit =100;


(*work within a sector*)
(*tra0/trb0: In -> <|I1->c1,I2->c2,...|>.  a/b denotes different numeric value of kinematic variables*)
(*cra0/crb0: <|Ix -> <|I1->c1,I2->c2,...|>,...|> *)
Options[FactorizeMastersSector]={"PrintDebugInfo"->True};
FactorizeMastersSector[{tra0_,cra0_},{trb0_,crb0_},OptionsPattern[]]:=Catch@Module[{ptq,tra,cra,trb,crb,R,masters,cachemasters,RecursionRound,candidates,info,i,j,tempa,tempb,badfactor,xx,candidate,rule},

(*check that target depends on all masters, and candidates are reduced to the same set of masters*)
(*If[!ContainsAll[Keys[Last[tra0]],Union[Flatten[Keys/@Values[cra0]]]],Print["error: check the target and tables"];Return[$Failed]];*)

ptq = OptionValue["PrintDebugInfo"];

(*Sort or not?*)
{tra,cra} = {tra0,cra0};
{trb,crb} = {trb0,crb0};

cra = KeyDrop[cra,First[tra]];
crb = KeyDrop[crb,First[trb]];
If[ptq, Print["Deal with: ",First[tra]]];

R = FindBadFactorsinRule[tra,trb];

masters = Keys[Last[tra]];
If[R==={} ,If[ptq, Print["No bad denominators."]];Return[masters]];

cra = Join[cra, Association[Rule[#,<|#->1|>]&/@masters]];
crb = Join[crb, Association[Rule[#,<|#->1|>]&/@masters]];

cachemasters[_]:=0;
cachemasters[Sort[masters]]=1;
RecursionRound = 1;

While[RecursionRound <= RecursionLimit,
If[ptq,Print["Round: ",RecursionRound]];
candidates = Complement[Keys[cra],masters];  
candidates = SortBy[candidates, {IntegralPower[#],IntegralDot[#]}&];(*mixed rank ordering?*)
(*the ordering of FIs matters???*)
info={};
For[i = 1, i<=Length[masters], i++, 
	For[j = 1, j <=Length[candidates], j++,
	  (*only invertible replacement*)
	  With[{va=Lookup[cra[candidates[[j]]],masters[[i]],0],vb=Lookup[crb[candidates[[j]]],masters[[i]],0]},
	    If[va===0&&vb===0,
	      Continue[],
	      If[va===0 || vb ===0,
	        Print["error: encounter bad numeric point"];
	        Throw[BADNUMERIC];
	      ];
	    ];
	  ];
	  
	  tempa = ReplaceMasterInRule[tra,cra,Rule[masters[[i]],candidates[[j]]]];
	  tempb = ReplaceMasterInRule[trb,crb,Rule[masters[[i]],candidates[[j]]]];
	  badfactor = FindBadFactorsinRule[tempa,tempb];
	  (*directly help*)
	  If[badfactor === {}, 
	      If[ptq,Print["Try replacement: ",Rule[masters[[i]],candidates[[j]]]]];
	      masters = masters/.Rule[masters[[i]],candidates[[j]]]; 
	      Return[masters]
	  ];
	  (*no extra badfactors, candidates*)
	  If[ContainsAll[R,badfactor], 
	  
	      xx = Min[Map[Max[Exponent[FindFactorsinCoefficient[#],$DVar]]&, Numerator[Values[Last[tempa]]] ]];
	      AppendTo[info,{i,j,xx}];
	  ];
	  (*introduce a new badfactor, skip*)  
	  (*20250702: Sometimes, one must first introduce a new badfactor and then eliminate all badfactors.
	   shift by a large number (distinguished with previous case). prefer simple badfactors*)
	  xx = Length[badfactor]*100 + Max[Exponent[badfactor,$DVar]];
	  AppendTo[info,{i,j,xx}];
	]
];

candidate = SelectFirst[SortBy[info,Last],cachemasters[Sort[masters/.Rule[masters[[#[[1]]]],candidates[[#[[2]]]]]]]=!=1&,{}];
If[candidate==={}, Print["error: no more candidates to avoid dead loop"];Return[$Failed]];

{i,j}=candidate[[{1,2}]];
If[ptq,Print["Try replacement: ",Rule[masters[[i]],candidates[[j]]]]];
tra = ReplaceMasterInRule[tra,cra,Rule[masters[[i]],candidates[[j]]]];
trb = ReplaceMasterInRule[trb,crb,Rule[masters[[i]],candidates[[j]]]];
R = FindBadFactorsinRule[tra,trb];
rule = ReplaceMasterInRule[masters[[i]]-><|masters[[i]]->1|>,cra,Rule[masters[[i]],candidates[[j]]]];
cra = Association[Map[SubstituteRule[#,rule]&,Normal[cra]]];
rule = ReplaceMasterInRule[masters[[i]]-><|masters[[i]]->1|>,crb,Rule[masters[[i]],candidates[[j]]]];
crb = Association[Map[SubstituteRule[#,rule]&,Normal[crb]]];
masters = masters/.Rule[masters[[i]],candidates[[j]]];
cachemasters[Sort[masters]]=1;
(*Self check*)
If[!ContainsExactly[Union[Flatten[Keys/@Values[cra]]],masters],Print["error: unknow error"];Return[$Failed]];

RecursionRound ++;
];

Print["error: reach recursion limit"];
Return[RECURSIONLIMIT];

];


FindFactorsinCoefficient[poly_]:=Select[FactorList[poly],!FreeQ[#,$DVar]&][[All,1]];


(*rule1: In -> <|I1->c1,I2->c2,...|>*)
FindBadFactorsinRule[rule1_,rule2_]:=Module[{r1,r2,den1,den2},
r1 = KeySort[Last[rule1]];
r2 = KeySort[Last[rule2]];
If[Hash[Keys[r1]]=!=Hash[Keys[r2]],Print["error: FindBadFactorsinRule unmatched pattern ",{rule1,rule2}];Throw[$Failed]];
den1=Map[FindFactorsinCoefficient,Denominator[Values@r1]];
den2=Map[FindFactorsinCoefficient,Denominator[Values@r2]];
Union@@MapThread[Complement[#1,#2]& , {den1,den2}]
]


(*rule1: In -> <|I1->c1,I2->c2,...|>*)
(*candidates: <|Ix -> <|I1->c1,I2->c2,...|>,...|>*)
(*return: In -> <|Ix->xx,I2->xx,...|>*)
ReplaceMasterInRule[rule1_,candidates_,Rule[i1_,ix_]]:=Module[{asso,c1},
If[!KeyExistsQ[Last[rule1],i1],Return[rule1]];
If[!KeyExistsQ[candidates,ix],Print["error: missing reduction table for ",ix];Throw[$Failed]];
If[!KeyExistsQ[candidates[ix],i1],Print["error: not a invertible replacement ",Rule[i1,ix]];Throw[$Failed]];

asso = candidates[ix];
c1 = asso[i1];
If[c1===0,Print["error: 1/0 encountered ",Rule[i1,ix],candidates[ix]];Throw[$Failed]];
asso = KeyDrop[asso,i1];
asso = Join[asso,<|ix->-1|>];
asso = asso /(-c1);

Return[SubstituteRule[rule1,Rule[i1,asso]]];
]


(*rule1: In -> <|I1->xx,I2->xx,...|>*)
(*rule2: I2 -> <|I1->xx,Ix->xx,...|>*)
(*return In -> <|I1->xx,Ix->xx,...|>*)
SubstituteRule[rule1_,rule2_]:=Module[{val,coe},
val = Last[rule1];
coe = Lookup[val,First[rule2],0];
val = KeyDrop[val, First[rule2]];
val = Merge[{val,coe * Last[rule2]},Together[Plus@@#]&];
Rule[First[rule1],val]
]


RelationSum2List[key_->0]:=Rule[key,Association[{}]];
RelationSum2List[key_->val_]:=Module[{sss,tmp},tmp=Collect[val,_BL,sss];Rule[key,Association[(If[Head[tmp]=!=Plus,{tmp},List@@tmp])/.sss[a_]*b_:>Rule[b,a]]]]


RelationList2Sum[key_->val_]:=Rule[key,Plus@@(Times@@@Normal[val])];


IntegralRank[BL[a_,b_]]:=-Plus@@(If[#<0,#,0]&/@b);
IntegralDot[BL[a_,b_]]:=Plus@@(If[#>0,#-1,0]&/@b);
IntegralPower[BL[a_,b_]]:=Plus@@(If[#>0,#-1,-#]&/@b);
IntegralsIn[expr_]:=DeleteDuplicates[Cases[{expr},_BL,Infinity]];
IntegralSector[BL[a_,b_]]:=BL[a,If[#>0,1,0]&/@b];


(* ::Section:: *)
(*RemoveSpuriousMastersSector*)


(*rule1: In -> <|I1->c1,I2->c2,...|>
goodfactors: {1+d,2+d}*)
FindSpuriousFactorsinRule[rule1_,goodfactors_]:=Module[{den1},
den1=Map[FindFactorsinCoefficient,Denominator[Values@Last[rule1]]];
Complement[Union@@den1,goodfactors]
];


(*work within a sector*)
(*tra0/trb0: In -> <|I1->c1,I2->c2,...|>.  a/b denotes different numeric value of kinematic variables*)
(*cra0/crb0: <|Ix -> <|I1->c1,I2->c2,...|>,...|> *)
(*goodfactors: a list of good factors, other factors involved in the rules are spurious poles*)
Options[RemoveSpuriousMastersSector]={"PrintDebugInfo"->True};
RemoveSpuriousMastersSector[tra0_,cra0_,goodfactors_,OptionsPattern[]]:=Catch@Module[{ptq,tra,cra,trb,crb,R,masters,cachemasters,RecursionRound,candidates,info,i,j,tempa,tempb,badfactor,xx,candidate,rule},

(*check that target depends on all masters, and candidates are reduced to the same set of masters*)
(*If[!ContainsAll[Keys[Last[tra0]],Union[Flatten[Keys/@Values[cra0]]]],Print["error: check the target and tables"];Return[$Failed]];*)

ptq = OptionValue["PrintDebugInfo"];

(*Sort or not?*)
{tra,cra} = {tra0,cra0};

cra = KeyDrop[cra,First[tra]];
If[ptq, Print["Deal with: ",First[tra]]];

R = FindSpuriousFactorsinRule[tra,goodfactors];

masters = Keys[Last[tra]];
If[R==={},If[ptq, Print["No bad denominators."]];Return[masters]];

cra = Join[cra, Association[Rule[#,<|#->1|>]&/@masters]];

cachemasters[_]:=0;
cachemasters[Sort[masters]]=1;
RecursionRound = 1;

While[RecursionRound <= RecursionLimit,
If[ptq,Print["Round: ",RecursionRound]];
candidates = Complement[Keys[cra],masters];  
candidates = SortBy[candidates, {IntegralPower[#],IntegralDot[#]}&];(*mixed rank ordering*)
(*the ordering of FIs matters???*)
info={};
For[i = 1, i<=Length[masters], i++, 
	For[j = 1, j <=Length[candidates], j++,
	  (*only invertible replacement*)
	  With[{va=Lookup[cra[candidates[[j]]],masters[[i]],0]},
	    If[va===0,
	      Continue[]
	    ];
	  ];
	  
	  tempa = ReplaceMasterInRule[tra,cra,Rule[masters[[i]],candidates[[j]]]];
	  
	  badfactor = FindSpuriousFactorsinRule[tempa,goodfactors];
	  (*directly help*)
	  If[badfactor === {}, 
	      If[ptq,Print["Try replacement: ",Rule[masters[[i]],candidates[[j]]]]];
	      masters = masters/.Rule[masters[[i]],candidates[[j]]]; 
	      Return[masters]
	  ];
	  (*no extra badfactors, candidates*)
	  If[ContainsAll[R,badfactor], 
	  
	      xx = Min[Map[Max[Exponent[FindFactorsinCoefficient[#],$DVar]]&, Numerator[Values[Last[tempa]]] ]];
	      AppendTo[info,{i,j,xx}];
	  ];
	  (*introduce a new badfactor, skip*)  
	  (*20250702: Sometimes, one must first introduce a new badfactor and then eliminate all badfactors.
	   shift by a large number (distinguished with previous case). prefer simple badfactors*)
	  xx = Length[badfactor]*100 + Max[Exponent[badfactor,$DVar]];
	  AppendTo[info,{i,j,xx}];
	]
];

candidate = SelectFirst[SortBy[info,Last],cachemasters[Sort[masters/.Rule[masters[[#[[1]]]],candidates[[#[[2]]]]]]]=!=1&,{}];
If[candidate==={}, Print["error: no more candidates to avoid dead loop"];Return[$Failed]];

{i,j}=candidate[[{1,2}]];
If[ptq,Print["Try replacement: ",Rule[masters[[i]],candidates[[j]]]]];
tra = ReplaceMasterInRule[tra,cra,Rule[masters[[i]],candidates[[j]]]];
R = FindSpuriousFactorsinRule[tra,goodfactors];
rule = ReplaceMasterInRule[masters[[i]]-><|masters[[i]]->1|>,cra,Rule[masters[[i]],candidates[[j]]]];
cra = Association[Map[SubstituteRule[#,rule]&,Normal[cra]]];

masters = masters/.Rule[masters[[i]],candidates[[j]]];
cachemasters[Sort[masters]]=1;
(*Self check*)
If[!ContainsExactly[Union[Flatten[Keys/@Values[cra]]],masters],Print["error: unknow error"];Return[$Failed]];

RecursionRound ++;
];

Print["error: reach recursion limit"];
Return[RECURSIONLIMIT];

];


(* ::Section::Closed:: *)
(*Interface to FiniteFlow*)


(* ::Subsection:: *)
(*FFLinearSolve*)


(*Reconstruct reduction results with $DVar dependence*)
Options[FFLinearSolve]={"IndepVarsOnly"->False};
FFLinearSolve[eqs_,paras_,allvars_,neededvars_,OptionsPattern[]]:=Module[{graph,in,sys},
(*initialize fflow*)
FiniteFlow`Private`FFGraphId = Association[{}];
FiniteFlow`Private`FFAlgId = Association[{}];
FiniteFlow`Private`FFGraphInputs = Association[{}];
FiniteFlow`FFNThreads = Automatic;
(*solve*)
FiniteFlow`FFSparseSolve[eqs,allvars,"Parameters"->paras,"NeededVars"->neededvars,"IndepVarsOnly"->OptionValue["IndepVarsOnly"],"MaxPrimes"->200,"MaxDegree"->500]
];


(* ::Subsection:: *)
(*MMALinearSolve*)


Options[MMALinearSolve]={"IndepVarsOnly"->False};
MMALinearSolve[eqs_,paras_,allvars_,neededvars_,OptionsPattern[]]:=Module[{mat,res,posi,zeroints},

If[Head[eqs]=!=List,Print["error: equations should be a list"];Return[$Failed]];
If[DeleteCases[eqs,0,{1}]==={},Return[Thread[neededvars->neededvars]]];

mat=CoefficientArrays[eqs,allvars][[2]]//Normal;
If[OptionValue["IndepVarsOnly"]&&paras==={},
mat = RowReduce[mat,Modulus->9223372036854766387],
mat = RowReduce[mat]];
mat=Select[mat,AnyTrue[#,#=!=0&]&];

res = Table[
posi = Position[mat[[ii]],Except[0],{1},Heads->False]//Flatten;
If[!MemberQ[neededvars,allvars[[First[posi]]]], Nothing,
Rule[allvars[[First[posi]]], mat[[ii]][[Rest[posi]]] . allvars[[Rest[posi]]]]]
,{ii,Length[mat]}];

If[OptionValue["IndepVarsOnly"],Return[IntegralsIn[Values[res]]]];

zeroints = Complement[neededvars,Keys[res]];
res = Join[res,Thread[zeroints->0]];
res
];


(* ::Section:: *)
(*Interface to BladeIBP*)


(* ::Subsection:: *)
(*IBPReduceSeed*)


(*target: a list of individual FIs*)
(*reduce 'target' to master integrals, given seeds.*)
ClearAll[IBPReduceSeed];
Options[IBPReduceSeed]={"Preferred"->{},"Numeric"->{},"LinearReduce"->MMALinearSolve,"IndepVarsOnly"->False};
IBPReduceSeed[target_,sd_,sr_,OptionsPattern[]]:=Module[{sector,ids,maptrue,unisector,symrels,paras,vars,linearsolvelearn,tmp},

sector=IntegralSector[target[[1]]];

ids = Join[GenCutIds["IBP"][sector,GenSeeds[sector,{0,sd},0,sr]],GenCutIds["LI"][sector,GenSeeds[sector,{0,sd},0,sr]]];
(*20260228: symmetry and factorization don't commute!*)
maptrue=MemberQ[MappedSectors[sector[[1]]],sector];
unisector=sectorMap[sector];
symrels=If[maptrue,
	Join[GenCutIds["SR"][unisector,GenSeeds[unisector,{0,sd},0,sr]],GenCutIds["Map"][sector,GenSeeds[sector,{0,sd},0,sr]]]
	,
	GenCutIds["SR"][sector,GenSeeds[sector,{0,sd},0,sr]]
	];
ids = Join[ids, symrels];
ids = ids/.OptionValue["Numeric"];

paras = DeleteCases[Variables[{ids}],_BL];

vars = ReverseSortBy[Complement[IntegralsIn[{ids,target}],OptionValue["Preferred"]],IntegralPower];
vars = Join[vars,OptionValue["Preferred"]];

linearsolvelearn = OptionValue["LinearReduce"];
tmp = linearsolvelearn[Thread[ids==0],paras, vars,target,"IndepVarsOnly"->OptionValue["IndepVarsOnly"]];

tmp
];


(* ::Subsection::Closed:: *)
(*IBPReduce*)


(*reduce 'target' to OptionValue['Preferred']*)
(*minimalbasis: rawmasters, criterion for IBP seeds*)
Options[IBPReduce]={"MaxIncrement"->2,"Preferred"->{},"Numeric"->{},"LinearReduce"->MMALinearSolve};
IBPReduce[target_,minimalbasis_,OptionsPattern[]]:=Module[{maxincre,opt,prefer,sd,sr,sector,nincre,tmp},

maxincre=OptionValue["MaxIncrement"];
opt=(#->OptionValue[#])&/@Keys[FilterRules[Options[IBPReduceSeed],Except[{"Preferred","IndepVarsOnly"}]]];
prefer = OptionValue["Preferred"];

sd= Max[0,Max[IntDots/@IntegralsIn[{target,prefer,minimalbasis}]]];
sr= Max[0,Max[IntRank/@IntegralsIn[{target,prefer,minimalbasis}]]];
sector = IntegralSector[target[[1]]]; 

nincre=1;
tmp=IBPReduceSeed[Union[target,prefer],sd,sr,"Preferred"->minimalbasis,"IndepVarsOnly"->True, Sequence@@opt];

While[True,
If[ContainsAll[minimalbasis,tmp],Break[]];

If[nincre > maxincre*3, Break[]];
{sr,sd}={sr,sd}+Switch[Mod[nincre-1,3],0,{0,1},1,{1,-1},2,{0,1}];
tmp=IBPReduceSeed[Union[target,prefer],sd,sr,"Preferred"->minimalbasis,"IndepVarsOnly"->True, Sequence@@opt];
nincre++];

If[nincre > maxincre*3,Print["error: IBPLearnSeed for: ",sector," failed"];Throw[$Failed]];

IBPReduceSeed[target,sd,sr,"Preferred"->prefer, "IndepVarsOnly"->False, Sequence@@opt]

];


(* ::Subsection::Closed:: *)
(*BasisTransform*)


(*rule: I1->c2*I2+c3*I3*)
(*basisrules: {I2->.I4,...}*)
(*return: I1->.I4...*)
Options[BasisTransform]={"LinearReduce"->MMALinearSolve};
BasisTransform[rule_,basisrules_,OptionsPattern[]]:=Module[{ids,paras,vars,linearsolve,tmp},

ids = DeleteCases[(#[[1]]-#[[2]]==0)&/@Join[{rule},basisrules],True];
(*Note: Variables[Equal[x,y]]={}*)
paras = DeleteCases[Variables[{Values[rule],Values@basisrules}],_BL];
vars = ReverseSortBy[Complement[IntegralsIn[ids],Keys[basisrules]],IntegralPower];
vars = Join[vars,Keys[basisrules]];

linearsolve = OptionValue["LinearReduce"];
tmp = linearsolve[ids,paras, vars,{rule[[1]]}];
tmp[[1]]
];


(* ::Subsection:: *)
(*ImproveMasters*)


(*TBD: the default masters for FactorizeMasters  IntegralComplexity and More?*)
Options[ImproveMasters]=Join[{"TargetRank"->2,"TargetDot"->2,"TargetNumber"->All,
"CandidateRank"->1,"CandidateDot"->2,"CandidatePower"->2,"Preferred"->{},"RawMasters"->Automatic},FilterRules[Options[IBPReduce],Except[{"Preferred"}]],
{"PrintDebugInfo"->True, "PhysicalFactors"->None}];
ImproveMasters[sect_BL,OptionsPattern[]]:=Catch@Module[
{tr,td,tnum,cr,cd,cp,prefer,raw,ptq,target,Start,candidates,opts,usernumeric,paras,numeric,physicalfactors, goodfactors,
tableA, tableB, trA,trB,crA,crB, checkA, checkB, ii,jj,impmas,runflag},

tr = OptionValue["TargetRank"];
td = OptionValue["TargetDot"];
tnum = OptionValue["TargetNumber"];
cr = OptionValue["CandidateRank"];
cd = OptionValue["CandidateDot"];
cp = OptionValue["CandidatePower"];
prefer = OptionValue["Preferred"];
raw = OptionValue["RawMasters"];
ptq = TrueQ@OptionValue["PrintDebugInfo"];

If[raw===Automatic, If[ptq,Print["Prepare rawmasters..."]]; raw = AutoDetermine[sect][[2]]];

(*generate sample integral and candidates*)
target = GenSeeds[sect,{td,td},tr,tr];
If[tnum===All, tnum=Length[target], tnum = Min[Length[target],tnum]];
target = target[[;;tnum]];

TryRound = 1;
Label[Start];

If[TryRound > 2, Return[$Failed]];
(*Switch[TryRound,
1,{cd,cr,cp}={2,0,2},
2,{cd,cr,cp}={0,Max[0,1],Max[]}]*)


candidates = Select[GenSeeds[sect,{0,cd},0,cr],IntegralPower[#]<=cp&];
candidates =  Complement[candidates,target];

opts = (#->OptionValue[#])&/@Keys[FilterRules[Options[FactorizeMasters],Options[IBPReduce]]];
opts = FilterRules[opts,Except[{"Preferred","Numeric"}]];

(*numeric *)
usernumeric = OptionValue["Numeric"];
paras = Complement[Variables[{FamilyInfo[sect[[1]]]["Propagators"],Values@FamilyInfo[sect[[1]]]["Replacements"],Values@usernumeric,BladeIBP`Private`$ExtraIntDeriv}],Variables[FamilyInfo[sect[[1]]]/@{"Loop","Leg"}],Variables[Keys[usernumeric]]];
physicalfactors = OptionValue["PhysicalFactors"];


(*If PhysicalFactors are provided, use PhysicalMasters logic*)
If[ListQ[physicalfactors],
  (*a line in the kinematic variable*)
  numeric = Thread[paras -> ((RandomSample[Prime /@ Range[5, 15], Length[paras]] * $DVar) + RandomSample[Prime /@ Range[10, 50], Length[paras]])];
  numeric = Join[usernumeric, numeric, {$DVar -> Prime[RandomInteger[{10,50}]]}];
  If[ptq,Print["Prepare numeric reduction rules: ",numeric]];
  tableA = Dispatch@IBPReduce[Join[target,candidates],raw,"Preferred"->prefer,"Numeric"->numeric, Sequence@@opts];

  goodfactors=FindFactorsinCoefficient[Times@@(physicalfactors/.numeric)];
  If[ptq,Print["PhysicalFactors: ",goodfactors]];
  For[ii=1,ii<=Length[target],ii++,
    trA=RelationSum2List[Rule[target[[ii]],Collect[target[[ii]]/.tableA,_BL,Together]]];
    crA=Association[RelationSum2List/@(Thread[candidates->(Collect[candidates/.tableA,_BL,Together])])];
    
    (*skip simple target*)
    If[!ContainsAll[Keys[Last[trA]],IntegralsIn[Keys/@Values[crA]]],Continue[]];
    runflag=True;
    impmas = RemoveSpuriousMastersSector[trA,crA,goodfactors,"PrintDebugInfo"->ptq];
    If[impmas === BADNUMERIC, TryRound++; Goto[Start]];
    If[impmas === RECURSIONLIMIT, Return[$Failed]];
    If[!FreeQ[impmas,$Failed],Continue[]];

    (*check other targets*)
    If[ptq,Print["Check spurious factors for other sample integrals..."]];
    For[jj=1, jj<=Length[target], jj++,
      If[jj===ii,Continue[]];
      checkA = RelationSum2List@BasisTransform[Rule[target[[jj]],Collect[target[[jj]]/.tableA,_BL,Together]],Thread[impmas->(Collect[impmas/.tableA,_BL,Together])],"LinearReduce"->FFLinearSolve];
      If[FindSpuriousFactorsinRule[checkA,goodfactors]=!={},Break[]];
    ];
    If[jj>Length[target], If[ptq, Print["Success."]];If[ptq, Print["Add to preferred masters: ",impmas]]; Return[impmas],If[ptq,Print["Check failed."]]];
  ];
,
  numeric = Join[usernumeric,Thread[paras -> RandomSample[Prime /@ Range[10, 50], Length[paras]]]];
  If[ptq,Print["Prepare numeric reduction rules: ",numeric]];
  tableA = Dispatch@IBPReduce[Join[target,candidates],raw,"Preferred"->prefer,"Numeric"->numeric, Sequence@@opts];
  numeric = Join[usernumeric,Thread[paras -> RandomSample[Complement[Prime /@ Range[10, 50],Values[numeric]], Length[paras]]]];
  If[ptq,Print["Prepare numeric reduction rules: ",numeric]];
  tableB = Dispatch@IBPReduce[Join[target,candidates],raw,"Preferred"->prefer,"Numeric"->numeric, Sequence@@opts];

  For[ii=1,ii<=Length[target],ii++,
    trA=RelationSum2List[Rule[target[[ii]],Collect[target[[ii]]/.tableA,_BL,Together]]];
    trB=RelationSum2List[Rule[target[[ii]],Collect[target[[ii]]/.tableB,_BL,Together]]];
    crA=Association[RelationSum2List/@(Thread[candidates->(Collect[candidates/.tableA,_BL,Together])])];
    crB=Association[RelationSum2List/@(Thread[candidates->(Collect[candidates/.tableB,_BL,Together])])];
    
    (*skip simple target*)
    If[!ContainsAll[Keys[Last[trA]],IntegralsIn[Keys/@Values[crA]]],Continue[]];
    runflag=True;
    impmas = FactorizeMastersSector[{trA,crA},{trB,crB},"PrintDebugInfo"->ptq];
    If[impmas === BADNUMERIC, TryRound++; Goto[Start]];
    If[impmas === RECURSIONLIMIT, Return[$Failed]];
    If[!FreeQ[impmas,$Failed],Continue[]];

    (*check other targets*)
    If[ptq,Print["Check d-factorized for other sample integrals..."]];
    For[jj=1, jj<=Length[target], jj++,
      If[jj===ii,Continue[]];
      checkA = RelationSum2List@BasisTransform[Rule[target[[jj]],Collect[target[[jj]]/.tableA,_BL,Together]],Thread[impmas->(Collect[impmas/.tableA,_BL,Together])],"LinearReduce"->OptionValue["LinearReduce"]];
      checkB = RelationSum2List@BasisTransform[Rule[target[[jj]],Collect[target[[jj]]/.tableB,_BL,Together]],Thread[impmas->(Collect[impmas/.tableB,_BL,Together])],"LinearReduce"->OptionValue["LinearReduce"]];
      If[FindBadFactorsinRule[checkA,checkB]=!={},Break[]];
    ];
    If[jj>Length[target], If[ptq, Print["Success."]];If[ptq, Print["Add to preferred masters: ",impmas]]; Return[impmas],If[ptq,Print["Check failed."]]];
  ];
];

If[Head[impmas]=!=List && !TrueQ[runflag],Print["error: target integrals cannot occupy all master integrals"]];
Print["error: ",sect, " return $Failed"];
Return[$Failed]
];


(* ::Section:: *)
(*Usage*)


FactorizeMasters::usage = "FactorizeMasters[sect_BL, opts : OptionsPattern[]] returns the set of master integrals whose reduction coefficients have singularities that are decoupled in dimensional and kinematic variables.";
Options[FactorizeMasters] = FilterRules[Options[ImproveMasters],Except["PhysicalFactors"]];
FactorizeMasters[sect_BL, opts : OptionsPattern[]] := ImproveMasters[sect,"PhysicalFactors" -> None, Sequence@@FilterRules[DeleteDuplicatesBy[Join[{opts}, Options[FactorizeMasters]],First],Options[ImproveMasters]]];


PhysicalMasters::usage = "PhysicalMasters[sect_BL, physicalfactors_List, opts : OptionsPattern[]] returns the set of master integrals whose reduction coefficients contains only the specified 'physicalfactors' singulartities.";
Options[PhysicalMasters] = Options[ImproveMasters];
PhysicalMasters[sect_BL, physicalfactors_List, opts : OptionsPattern[]] := ImproveMasters[sect,"PhysicalFactors" -> physicalfactors, Sequence@@FilterRules[DeleteDuplicatesBy[Join[{opts}, Options[PhysicalMasters]],First],Options[ImproveMasters]]];


(* ::Section:: *)
(*End*)


Print["FactorizeMasters.m v1.3 loaded."]
Print["Author: Xin Guan (guanxin@slac.stanford.edu)"]
