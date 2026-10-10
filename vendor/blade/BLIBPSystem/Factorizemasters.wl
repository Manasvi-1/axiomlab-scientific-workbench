(* ::Package:: *)

(* ::Section:: *)
(*Begin*)


BLFactorizeMasters::usage = "BLFactorizeMasters[opts : OptionsPattern[]] returns the set of master integrals whose reduction coefficients have singularities that are decoupled in dimensional and kinematic variables.";
BLPhysicalMasters::usage = "BLPhysicalMasters[physicalfactors_List, opts : OptionsPattern[]] returns the set of master integrals whose reduction coefficients contains only the specified 'physicalfactors' singulartities.";


$BLFactorizeMastersPath=FileNameJoin[{$BLBladePath,"BLAddOns/FactorizeMasters"}];


Begin["`Private`"];
End[];


Begin["`FactorizeMasters`"];


(* ::Section:: *)
(*ImproveMastersTemplate*)


Options[ImproveMastersTemplate]=Join[{"TargetSectors"->Automatic, "TargetRank" -> 2, "TargetDot" -> 2, "TargetNumber" -> All, 
"CandidateRank" -> 1, "CandidateDot" -> 2, "CandidatePower" -> 2, "CandidateList" -> {},"RawMasters"->{}, "PhysicalFactors"->None, "RecursionLimit"->100}
(*Options for MaximalCutMasters*)];
ImproveMastersTemplate[dir_,OptionsPattern[]]:=Module[
{template,rule,opt},
template = StringTemplate[StringJoin@Riffle[{
"AppendTo[$Path,\"`bladeibp`\"];
AppendTo[$Path,\"`factorizemasters`\"];
AppendTo[$Path,\"`ff`\"];
AppendTo[$LibraryPath,\"`fflib`\"];
If[$FrontEnd===Null,$InputFileName,NotebookFileName[]]//DirectoryName//SetDirectory;
<<BladeIBP.m;
<<FiniteFlow.m;
<<FactorizeMasters.m;
<<topology.wl;
",
"RecursionLimit = `recurlimit`;",
"IntegralOrdering=`integralordering`;
family=`fam`;",

StringRiffle[{"FFLinearSolveLearn[eqs_,paras_,allvars_,neededvars_]:=Module[{graph,in,sys},
(*initialize fflow*)
`ffgraphid` = Association[{}];
`ffalgid` = Association[{}];
`ffgraphinputs` = Association[{}];
FFNThreads = Automatic;
(*solve*)
FFSparseSolve[eqs,allvars,\"Parameters\"\[Rule]paras,\"NeededVars\"\[Rule]neededvars,\"IndepVarsOnly\"\[Rule]True]
];",

"SetOptions[AutoDetermine,\"LinearReduce\" -> FFLinearSolveLearn];",

"$DVar=`dvar`;",
opt=(#->OptionValue[#])&/@Keys[FilterRules[Options[ImproveMastersTemplate],Except[{"RecursionLimit","TargetSectors","CandidateList","RawMasters"}]]];
opt=FilterRules[opt,Except["PhysicalFactors"]];
"SetOptions[PhysicalMasters,"<>StringReplace[ToString[opt,InputForm],{"{"->"","}"->""}]<>"];
SetOptions[PhysicalMasters,\"LinearReduce\"->FFLinearSolve, \"Numeric\"\[Rule]`ibprule`];",
"SetOptions[FactorizeMasters,"<>StringReplace[ToString[opt,InputForm],{"{"->"","}"->""}]<>"];
SetOptions[FactorizeMasters,\"LinearReduce\"->FFLinearSolve, \"Numeric\"\[Rule]`ibprule`];",
"preferred = `preferred`;
preferred = GroupBy[preferred,IntegralSector];
rawmasters = `rawmasters`;
rawmasters = GroupBy[rawmasters,IntegralSector];
",

"LaunchKernels[`nthreads`];",

If[OptionValue["TargetSectors"]===Automatic,
"targetsectors = UniqueSectors[family];",
"targetsectors = `targetsectors`;"
],

If[ListQ@OptionValue["PhysicalFactors"],
"physicalfactors =`physicalfactors`;
Print[AbsoluteTiming[res=  ParallelTable[
  PhysicalMasters[sect,physicalfactors,\"Preferred\"->Lookup[preferred,sect,{}],\"RawMasters\"->Lookup[rawmasters,sect,Automatic]]\[IndentingNewLine],{sect,targetsectors},DistributedContexts->All,Method->\"FinestGrained\"];]];",
"Print[AbsoluteTiming[res=  ParallelTable[
  FactorizeMasters[sect,\"Preferred\"->Lookup[preferred,sect,{}],\"RawMasters\"->Lookup[rawmasters,sect,Automatic]]\[IndentingNewLine],{sect,targetsectors},DistributedContexts->All,Method->\"FinestGrained\"];]];"],

"If[!DirectoryQ[#],CreateDirectory[#]]&[\"results\"];
If[!FreeQ[res, $Failed|$Aborted], Put[Thread[targetsectors -> res],\"results/improvemasters_partial\"], Put[Join@@res,\"results/improvemasters\"]];
"

},"\n\n\n"],
"CloseKernels[];Pause[0.1];",
"Quit[];"
},"\n\n\n"]];

rule = <|
"bladeibp"->$BLBladeIBPPath,
"factorizemasters"->$BLFactorizeMastersPath,
"ff"->$BLFiniteFlowPath,
"fflib"->$BLFiniteFlowLibraryPath,
"integralordering"->toStringInput[$IntegralOrdering],
"fam"->toStringInput[BLFamily],
"dvar"->toStringInput[BLDimension],
"nthreads"->toStringInput[BLNthreads],
"ibprule"->toStringInput[BLRules],
"physicalfactors"->toStringInput[OptionValue["PhysicalFactors"]],
"preferred"->toStringInput[OptionValue["CandidateList"]],
"rawmasters"->toStringInput[OptionValue["RawMasters"]],
"targetsectors"->toStringInput[OptionValue["TargetSectors"]],
"recurlimit"->toStringInput[OptionValue["RecursionLimit"]],
"ffgraphid"->"FiniteFlow`Private`FFGraphId",
"ffalgid"->"FiniteFlow`Private`FFAlgId",
"ffgraphinputs"->"FiniteFlow`Private`FFGraphInputs"
|>;

FileTemplateApply[template,rule,FileNameJoin[{dir,"improvemasters.wl"}]];
];


(* ::Section:: *)
(*ImproveMasters*)


(*TBD: IntegralOrdering within FactorzeMasters. (option "PreferredMI" for MaximalCutMasters)*)
Options[ImproveMasters]=Join[Options[ImproveMastersTemplate],{"PartialResults"->True}];
ImproveMasters[top0:{a__Integer}:Hold[BLFamilyInf[BLFamily]["TopSector"]],OptionsPattern[]]:=Module[
{top, ordering, r00,d00, opt,dir},

top = ReleaseHold[top0];
(*ordering = Switch[OptionValue["PreferredMI"],
	None, Return[{}],
	Automatic, If[preferred==={},$IntegralOrdering, 
					{r00,d00}={Max[BLIntRank/@BLIntegralsIn[preferred]],Max[BLIntDots/@BLIntegralsIn[preferred]]};
					Which[ d00<=0, 1, r00<=0, 2, d00<=r00, 3, d00>r00, 4]],
	"Rank", 1,
	"Dot", 2,
	"MixedRank", 3,
	"MixedDot", 4,
	_,ErrorPrint["error, unknown option value for PreferredMI."];Abort[]];*)
ordering = 3;


opt=(#->OptionValue[#])&/@Keys[FilterRules[Options[ImproveMasters],Options[ImproveMastersTemplate]]];

dir=$MaximalCutDirectory;
CreateDir[dir];
BLTopSector = top;
Block[{BLDimension = Symbol["$d"]},TopologyTemplate[dir,Sequence@@FilterRules[opt,Options[TopologyTemplate]]]];
Block[{$IntegralOrdering = ordering,BLDimension = Symbol["$d"]},ImproveMastersTemplate[dir,Sequence@@opt]];
BLRunCommand[{$WolframPath,"-noprompt", "-script",FileNameJoin[{dir,"improvemasters.wl"}]}, "log"->FileNameJoin[{dir,"improvemasters.log"}]];

Put[top, FileNameJoin[{dir,"config"}]];
If[FileExistsQ[#],Return@Get[#]]&[FileNameJoin[{dir,"results/improvemasters"}]];
If[OptionValue["PartialResults"]&&FileExistsQ[#],
  WriteMessage["Caution: ImproveMasters failed for some sectors. Partial results have been returned. \ 
Please consider increasing \"RecursionLimit\" or enlarging the set of candidate integrals by adjusting \"CandidateRank\", \"CandidateDot\", and \"CandidatePower\".
You may rerun the failed sectors by specifing the option \"TargetSectors\""];Return[Get[#]]
  ,
  WriteMessage["error: improvemasters(_partial) not found."];
  Return[{}]
]&[FileNameJoin[{dir,"results/improvemasters_partial"}]];
];


(* ::Section:: *)
(*Wrappers*)


Options[BLFactorizeMasters] = FilterRules[Options[ImproveMasters],Except["PhysicalFactors"]];
BLFactorizeMasters[top0:{a__Integer}:Hold[BLFamilyInf[BLFamily]["TopSector"]], opts : OptionsPattern[]] := ImproveMasters[ReleaseHold[top0],"PhysicalFactors" -> None, Sequence@@FilterRules[DeleteDuplicatesBy[Join[{opts}, Options[BLFactorizeMasters]],First],Options[ImproveMasters]]];


Options[BLPhysicalMasters] = FilterRules[Options[ImproveMasters],Except["PhysicalFactors"]];
BLPhysicalMasters[top0:{a__Integer}:Hold[BLFamilyInf[BLFamily]["TopSector"]], physicalfactors_List, opts : OptionsPattern[]] := ImproveMasters[ReleaseHold[top0],"PhysicalFactors" -> physicalfactors, Sequence@@FilterRules[DeleteDuplicatesBy[Join[{opts}, Options[BLPhysicalMasters]],First],Options[ImproveMasters]]];


(* ::Section:: *)
(*End*)


End[];
