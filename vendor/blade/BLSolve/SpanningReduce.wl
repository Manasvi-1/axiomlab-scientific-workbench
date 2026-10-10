(* ::Package:: *)

(* ::Section:: *)
(*Begin*)


Begin["`Private`"];
SpanningReduce::usage="SpanningReduce[target,prefer] implements the spanning-sector reduction method.";
End[];


Begin["`SpanningReduce`"];


DetermineSpanningSectors
MergeSpanningResults::usage="MergeSpanningResults[lists]: merge a list of expression(corresponding to different spanning-sectors into one expression.";


CountSeeds::usage="CountSeeds[sector(s),dot,rank,filterlevel0] count #seeds";


(* ::Section:: *)
(*SpanningReduce*)


(* ::Subsection:: *)
(*DetermineSpanningSectors*)


(*1. Select the lowerest level sector, add its super-sectors , denoted as T.
2. Identify those sectors having non-vanishing projections on T but don't delong to T, denoted as Tmag.
If Tmag is empty, then T forms a spanning-sector; go to step 3. Otherwise, incorporate Tmag 
and super-sectors of Tmag into T and refer the resulting set as T. Go to step 2.
3. Exclude T from 'allsectors' and go to step 1.*)
(*Recursively define T in case of: BL[a,{1,0,0}]->BL[a,{0,1,0}], BL[a,{0,2,0}]->BL[a,{0,0,1}]*)
DetermineSpanningSectors[allsectors_,allints_,mis0_,table_]:=Module[
{res,mispos,mis,savemis,superq,T,nzmis,temp,Tmag},
res = {};
mispos = PositionIndex[mis0];
mis = mis0//BLSortIntegrals;
savemis = mis;
superq[int1_,int2_]:=AllTrue[BLSector[int1][[2]]-BLSector[int2][[2]],#>=0&];

While[True,
If[mis==={},Break[]];
(*pick the lowest level sector*)
(*add super sector masters, inspired by spanning-cut *)
T = Select[allsectors,superq[#,mis[[-1]]]&];
While[True,
nzmis = Select[savemis, MemberQ[T,BLSector[#]]&];
(*FIs that have non-vanishing reduction coefficients on T*)
temp=allints[[Flatten[Position[table[[All,mispos[#][[1]]]],Except[0],{1},Heads->False]&/@nzmis]]];
Tmag=Complement[Union[BLSector/@temp],T];
If[Tmag==={},Break[]];
T=Join[T,Tmag];
];
(*tag the lowest level sector*)
T = Join[Complement[T,{mis[[-1]]}],{mis[[-1]]}];
AppendTo[res, T];
mis = Select[mis,!MemberQ[res[[-1]],BLSector[#]]&];
];
res];


(* ::Subsection:: *)
(*reduceTemplate*)


(*TODO: user-defined GenerateScheme*)
reduceTemplate[target_,prefer_,dir_,opts_]:=Module[{template,rule,ToStringInput},
template = StringTemplate@StringJoin@StringRiffle[{
"current = If[$FrontEnd===Null,$InputFileName,NotebookFileName[]]//DirectoryName;
AppendTo[$Path,`btpkgpath`];
<<Blade.wl;",

"family = `fam`;
dimension = `spacetimedim`;
loop = `loop`;
leg = `leg`;
conservation = `momcon`;
replacement = `rep`;
propagator = `prop`;
topsector = `top`;
cut = `cut`;
numeric = `numer`;
prescription = `prescrip`;
BLNthreads = `nthreads`;
BLSSolveNthreads = `ssolventhreads`;
BLFamilyDefine[family,dimension,propagator,loop,leg,conservation,replacement,topsector,numeric,cut,prescription];",

"$BLUSZeroSectorsPath=`zerosectorpath`;
$BLUSZeroIntegralsPath=`zerointpath`;",

"target = Get[FileNameJoin[{current,\"target\"}]];
prefer=Get[FileNameJoin[{current,\"prefer\"}]];",

"BLSetReducerOptions[Sequence@@`BLSetReducerOptions`];
BLSetSchemeOptions[Sequence@@`BLSetSchemeOptions`];
SetOptions[BLReduce,Sequence@@`BLReduce`];",

StringRiffle[Table[
StringTemplate["BLSetSearchOptions[``,Sequence@@``];"][Keys[BLSetSearchOptions[]][[ii]],ToString[Normal[Values[BLSetSearchOptions[]][[ii]]],InputForm]]
,{ii,Length@BLSetSearchOptions[]}],"\n"],

"res=BLReduce[target,prefer];
If[FreeQ[res,$Failed],Put[res,FileNameJoin[{current,\"table\"}]]];"	
},"\n\n"];

ToStringInput[expr_]:=ToString[expr,InputForm];
rule=<|
"btpkgpath"->ToStringInput[$BLBladePath],
"zerosectorpath"->ToStringInput[$BLUSZeroSectorsPath],
"zerointpath"->ToStringInput[$BLUSZeroIntegralsPath],
"fam"->ToStringInput[BLFamily],
"spacetimedim"->toStringInput[BLDimension],
"loop"->ToStringInput[BLLoop],
"leg"->ToStringInput[BLLeg],
"momcon"->ToStringInput[BLMomCons],
"prop"->ToStringInput[BLPropagators],
"rep"->ToStringInput[BLSPToSTU],
"top"->ToStringInput[BLTopSector],
"cut"->ToStringInput[BLCut],
"numer"->ToStringInput[BLRules],
"prescrip"->ToStringInput[BLPrescription],
"nthreads"->ToStringInput[BLNthreads],
"ssolventhreads"->ToStringInput[BLSSolveNthreads],
"BLSetReducerOptions"->ToStringInput[(#[[1]]->Symbol["Blade`Private`$"<>ToString[#[[1]]]])&/@Options[BLSetReducerOptions]],
"BLSetSchemeOptions"->ToStringInput[(#[[1]]->Symbol["Blade`Private`$"<>ToString[#[[1]]]])&/@Options[BLSetSchemeOptions]],
"BLReduce"->ToStringInput[FilterRules[opts,Options[BLReduce]]]
|>;

CreateDir[dir];
Put[target,FileNameJoin[{dir,"target"}]];
Put[prefer,FileNameJoin[{dir,"prefer"}]];
FileTemplateApply[template,rule,FileNameJoin[{dir,"reduce.wl"}]];

];


(* ::Subsection:: *)
(*SpanningReduce*)


Options[SpanningReduce]=FilterRules[Options[BLReduce],Except["SpanningReduce"]];
SpanningReduce[target0_List,prefer_List:{},key_String:"reduce",OptionsPattern[]]:=Block[{
$BLWorkingDirectory,$MaximalCutDirectory,$BLUSZeroSectorsPath,$BLUSZeroIntegralsPath,opt,rep,flat,origin,target, savesymflag,
raw,res,mirules, allsectors,prefer2bl, mastersnosymgroup,spanningsectors,spanresults,manualsuccess,mergeresults,preferred0,
mergemasters,tar,set2zeromasters, actualmis, expectmis},
opt=(#[[1]]->OptionValue[#[[1]]])&/@FilterRules[Options[SpanningReduce],Options[BLReduce]];
opt=Join[{"SpanningReduce"->False},opt];

(*linear combinations across sectors of FIs are prohibited*)
If[AnyTrue[prefer,Length[Union[BLSector/@BLIntegralsIn[#]]]>1&],ErrorPrint["error: linear combinations across sectors of FIs are prohibited"];Return[$Failed]];

MyTiming[
savesymflag=$CloseSymmetry;
WriteMessage["CloseSymmetry forcibly"];
BLSetReducerOptions["CloseSymmetry"->True];

(*1. Numerically reduce rawmastersnomap without symmetry to identify magic relations*)
MyTiming[
$BLWorkingDirectory=CacheDirectory[key<>"_masterreduce"];
$MaximalCutDirectory=CacheDirectory[key<>"_masterreduce_sectormappings"];
If[OptionValue["ReadCacheQ"]&&FileExistsQ[FileNameJoin[{$MaximalCutDirectory,"results/rawmastersnomap"}]]&&Get[FileNameJoin[{$MaximalCutDirectory,"config"}]]===BLFamilyInf[BLFamily]["TopSector"],
		WriteMessage["MaximalCutMasters already exist."];
		BLFamilyInf[BLFamily]["MaximalCutMasters"]=GetFile[FileNameJoin[{$MaximalCutDirectory,"results/rawmastersnomap"}]];
		raw=BLFamilyInf[BLFamily]["MaximalCutMasters"];
		,
		raw=BLMaximalCutMasters[]//MyTiming;	
];
BLRawMasters=raw;
(*don't change top-sector*)(*don't forget general integrand*)
raw=Join[raw,{BL[BLFamily,getTopSector[BLIntegralsIn[{target0,prefer}]]]/.BL[a_,b_]/;Length[BLExtraIntDerivDen]>1:>BL[a,b,1]}]//DeleteDuplicates;
preferred0 = Blade`BlackBoxFunctions`tointernalPrefer[BLEliminateZeroSectors[prefer]];
If[OptionValue["ReadCacheQ"]&&FileExistsQ[FileNameJoin[{$ReductionDirectory,"ibpflag"}]]&&ContainsAll[Get[FileNameJoin[{$ReductionDirectory,"target"}]],raw],
	WriteMessage["IBP system already exists"];
	,
	BlackBoxIBP[OptionValue["GenerateScheme"][raw],preferred0,{},"ExportIndepEqsQ"->False];
];
,"ReduceRawMasters"];

(*2&3. Determine a minimal set of spanning-sectors*)
BLDataInfoInit[];
allsectors=Join[Blade`Job`UniqueS,Blade`Job`MappedS];
(*replace BLInternalEX with the associated sector, for the convenience of DetermineSpanningSectors*)
prefer2bl=(#[[1]]->With[{ss=Union[BLSector/@BLIntegralsIn[#[[2]]]]},If[Length[ss]===0,0,ss[[1]]]])&/@preferred0;
mastersnosymgroup=GroupBy[Blade`Private`MIs,BLSector[#/.prefer2bl]&];
spanningsectors = DetermineSpanningSectors[allsectors,Blade`Private`AllIntegrals/.prefer2bl, Blade`Private`MIs/.prefer2bl, Blade`Job`RedTable]; 
WriteMessage["#Spannings: ",Length[spanningsectors],", #Sectors: ",Length[Union[Flatten[spanningsectors]]],", #Masters(W/O Symmetry): ", Length[Blade`Private`MIs]];

(*4. Perform integral reduction within each spanning-sector (without symmetry) and merge the reduction tables to get the complete reductions.*)
(*Flatten target0, record the original structure*)
Attributes[rep]={Listable};
res=0;
rep[a_]:=(res++;flat[res]);
origin=rep[target0];
target=Flatten[target0];

(*In case target integrals don't need all masters, either due to high top-sector or simple target*)
target=Join[target,raw];

mergeresults=ConstantArray[0,Length@target];
Catch[Table[
(*spanning-sector*)
$BLUSZeroSectorsPath=CacheDirectory[key<>"_zerosector_"<>ToString[ii]<>".txt"];
CreateDir[DirectoryName[$BLUSZeroSectorsPath]];
Put[Complement[allsectors,spanningsectors[[ii]]],$BLUSZeroSectorsPath];
(*identify masters that contribute to this spanning-sector, but have already been solved in the previous spanning-sectors and set them to zero.*)
$BLUSZeroIntegralsPath=CacheDirectory[key<>"_zeromaster_"<>ToString[ii]<>".txt"];
set2zeromasters=If[TrueQ[OptionValue["ZerofySolvedMasters"]],Flatten[Lookup[mastersnosymgroup,Intersection[spanningsectors[[ii]],Union[Flatten[spanningsectors[[1;;ii-1]]]]],{}]],{}];
Put[set2zeromasters,$BLUSZeroIntegralsPath];

WriteMessage[StringTemplate["spanning -> `1`, #denominators -> `2`, #sectors -> `3`, lowest-level sector -> `4`"][ii,BLIntPropagators[spanningsectors[[ii,-1]]],Length[spanningsectors[[ii]]],spanningsectors[[ii,-1]]]];
$MaximalCutDirectory=CacheDirectory[key<>"_spanreduce_"<>ToString[ii]<>"_sectormappings"];
manualsuccess=True;
If[TrueQ[OptionValue["ManualParallelize"]],
	If[(TrueQ[OptionValue["ReadCacheQ"]])&&(FileExistsQ[FileNameJoin[{CacheDirectory[key<>"_spanreduce_"<>ToString[ii]],"table"}]]),
		res=Get[FileNameJoin[{CacheDirectory[key<>"_spanreduce_"<>ToString[ii]],"table"}]];
		WriteMessage["spanning -> ",ii,": done"];
		,
		reduceTemplate[target,prefer,CacheDirectory[key<>"_spanreduce_"<>ToString[ii]],{"DeleteDirectory"->False,Sequence@@FilterRules[opt,Except[{"DeleteDirectory"}]]}];
		manualsuccess=False;
		WriteMessage["spanning -> ",ii,": missing"];
		res=ConstantArray[0,Length@target]; (*temporary*)
	];
	,
	res=BLReduce[target,prefer,key<>"_spanreduce_"<>ToString[ii],"DeleteDirectory"->False,Sequence@@FilterRules[opt,Except[{"DeleteDirectory"}]]];
];

expectmis = Complement[Flatten[Lookup[mastersnosymgroup,spanningsectors[[ii]],{}]],set2zeromasters];
actualmis = Join[BLIntegralsIn[res],DeleteDuplicates[Cases[res,_BLInternalEX,Infinity]]];
If[manualsuccess && (!ContainsExactly[expectmis,actualmis]),
	ErrorPrint["error: reduced to ", Length@actualmis, " masters, expect ",Length@expectmis," masters."];
	ErrorPrint["error: reduced to ", actualmis, ", expect ",expectmis];
	If[Length[actualmis]<Length[expectmis],ErrorPrint["Maybe new magic relations are generated."],ErrorPrint["unknown errors encountered."]];
	manualsuccess=False;
	Throw[$Failed]];

(*merge spanning results*)
mergeresults = Table[MergeSpanningResults[{mergeresults[[kk]],res[[kk]]}],{kk,Length@target}];
If[!FreeQ[mergeresults,$Failed],manualsuccess=False;Throw[$Failed]];

,{ii,1,Length@spanningsectors}]];

(*recover from span to global*)
$BLUSZeroSectorsPath={};
$BLUSZeroIntegralsPath={};
If[!savesymflag,
WriteMessage["RecoverSymmetry"];
BLSetReducerOptions["CloseSymmetry"->False];
];

(*manual parallelize*)
If[!TrueQ[manualsuccess],ErrorPrint["error: some spanning-sectors have not been reduced yet."]; Return[$Failed]];

(*5. Reduce masters (include exints) further, with symmetry. update BLFamilyInf[BLFamily]*)
mergemasters=Join[BLIntegralsIn[mergeresults],Cases[mergeresults,_BLInternalEX,Infinity]//Union];
If[!savesymflag,
tar = Join[mergemasters,raw]//DeleteDuplicates;
MyTiming[
$MaximalCutDirectory=CacheDirectory[key<>"_masterreduce_sectormappings"];
res=BLReduce[tar/.preferred0,prefer,key<>"_masterreduceSym","DivideLevel"->0,"DeleteDirectory"->False,Sequence@@FilterRules[opt,Except[{"DivideLevel","DeleteDirectory"}]]];
mirules=Thread[tar->(res)];,"ReduceRawMasters(With Symmetry)"];
mergeresults=mergeresults/.mirules;
,
(*update BLFamilyInf manually*)
BLFamilyInf[BLFamily]["Masters"]=mergemasters;
BLFamilyInf[BLFamily]["MastersRules"]=preferred0;
];

(*restore the original structure. Do not forget Join[...,raw]*)
mergeresults=origin/.Thread[Join[Flatten[origin],raw]->mergeresults];

(*remove cache directory*)
If[OptionValue["DeleteDirectory"],
	DeleteDir/@FileNames[CacheDirectory[key<>"_spanreduce*"]];
	DeleteDir/@FileNames[CacheDirectory[key<>"_masterreduce*"]];
	DeleteFile/@FileNames[CacheDirectory[key<>"_zerosector*"]];
	DeleteFile/@FileNames[CacheDirectory[key<>"_zeromaster*"]]
	,
	CreateDir@FileNameJoin[{CacheDirectory[key],"results"}];
	Put[mergeresults,FileNameJoin[{CacheDirectory[key],"results","table"}]];
	Put[{BLFamilyInf[BLFamily]["Masters"],BLFamilyInf[BLFamily]["MastersRules"]},FileNameJoin[{CacheDirectory[key],"results/masters"}]];
];

mergeresults,"SpanningReduce"]
];


(* ::Subsection:: *)
(*MergeSpanningResults*)


(*lists: {c1*I1+c2*I2, c2*I2 + c3*I3}
return : c1*I1+c2*I2 + c3*I3*)
MergeSpanningResults[lists_]:=Module[{ints,array,paras,arraynum,ex},
If[AllTrue[lists,#===0&],Return[0]];
ints=Join[BLIntegralsIn[lists],Cases[lists,_BLInternalEX,Infinity]//Union];
array=CoefficientArrays[lists,ints];
If[Length[array]=!=2,ErrorPrint["error: MergeSpanning failed, non-linear terms encountered"];Return[$Failed]];
array=array[[2]]//Normal;
paras=Variables[array];
(*numeric value*)
Quiet[
arraynum=array/.Thread[paras->RandomChoice[Prime /@ Range[100, 200], Length[paras]]];
While[!FreeQ[arraynum, ComplexInfinity],
    arraynum = array/.Thread[paras->RandomChoice[Prime /@ Range[100, 200], Length[paras]]];
],
{Power::infy,Infinity::indet}
];
(*check whether the coefficent *)
(*in case {0,...,0}*)
If[!AllTrue[Transpose[arraynum],Length[Union[DeleteCases[#,0,{1}]]]<=1&],ErrorPrint["error: MergeSpanning failed, unmatched reduction coefficents"];Return[$Failed]];
Table[SelectFirst[array[[All,i]],#=!=0&],{i,Length[ints]}] . ints
]


(* ::Subsection::Closed:: *)
(*CountSeeds*)


countseeds[nden_,nnum_,dot_,rank_]:=Binomial[nnum+rank,rank]*Binomial[nden+dot,dot];
countseeds[sector_,dot_,rank_]:=countseeds[BLIntPropagators[sector],Length[sector[[2]]]-BLIntPropagators[sector],dot,rank];


CountSeeds[sector_BL,dot_,rank_,filterlevel0_]:=CountSeeds[{sector},dot,rank,filterlevel0];
CountSeeds[allsectors_List,dot_,rank_,filterlevel0_]:=Module[{npd,filterlevel,learn},
npd=Max[BLIntPropagators/@allsectors];
filterlevel=Switch[filterlevel0,
Infinity,{0},
{__Integer},filterlevel0,
_Integer,Join[ConstantArray[0,filterlevel0],{-1}],
_, Print["error: unknown FilterLevel encountered."];Return[$Failed]];
learn=Table[If[count<Length[filterlevel],Rule[npd-count+1,rank+filterlevel[[count]]],Rule[_,rank+filterlevel[[count]]]],{count,1,Length[filterlevel]}];
Print[learn];
Total@Table[countseeds[sec,dot,BLIntPropagators[sec]/.learn],{sec,allsectors}]
];


(* ::Section:: *)
(*End*)


End[];
