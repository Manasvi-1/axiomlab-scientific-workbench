(* ::Package:: *)

(* ::Subsection:: *)
(*Begin*)


BeginPackage["Blade`"];


BLSolveNoBL::usage="BLSolveNoBL[target] solves the traditional IBP systm rather than the block-triangular form and reduces 'target' integrals.";
BLSolveFullBL::usage= "BLSolveFullBL[job_,datanameprefix_, target_,key_:\"reduce\"] solves block-triangular relations of 'job'+'datanameprefix_*' and reduce 'target'.
\"SortParameters\": if set to False, the function will use 'blReconstructParameter' for reconstruction, otherwise, it will sort 'blReconstructParameter' and 
use the optimum parameter ordering for reconstruction. False by default";


(*use shared private functions*)
AppendTo[$ContextPath,"Blade`Private`"];
Begin["`RatRacer`"];


(* ::Input::Initialization:: *)
inputFileName=$InputFileName;


(* ::Subsection:: *)
(*ratracerSolveTemplate*)


initiateTemplate[]:={"Get[`rrpkgdir`<>\"ratracer.m\"];
Get[`rrpkgdir`<>\"install.m\"];\[IndentingNewLine]BladeIBP`backtick`BL=BL;
indir=`indir`;
resdir=\"results\";
GetFile[file_]:=If[!FileExistsQ[file],Print[\"error. file not found: \"<>file];Abort[],Get[file]];
time=AbsoluteTime[];
"};


solveTemplate[]:=Join[{
"time2=AbsoluteTime[];
Print[\"load equations use \",time2-time];
{famname,nden}=With[{int=FirstCase[eqs,_BL,Abort[],Infinity]},{int[[1]],Length[int[[2]]]}];
usdef=GetFile[FileNameJoin[{indir,resdir,\"usints\"}]];
exdef=GetFile[FileNameJoin[{indir,resdir,\"exints\"}]];
target=GetFile[FileNameJoin[{indir,\"target_rec\"}]];
prefer=GetFile[FileNameJoin[{indir,resdir,\"datainfo\"}]][[2]];
encodeUS=With[{ints=Union[Keys[usdef],target]},Table[ints[[i]]->BL[usints,PadLeft[IntegerDigits[i,2],nden]],{i,Length@ints}]];
encodeEX=With[{ints=Union[Keys[exdef],prefer]},Table[ints[[i]]->BL[exints,PadLeft[IntegerDigits[i,2],nden]],{i,Length@ints}]];",
(*The ordering matters, as target usually contains MIs. Apply encodeEX first avoids unexpected master integrals.*)
"eqs2=eqs/.Dispatch[encodeEX]/.Dispatch[encodeUS];
target2=target/.Dispatch[encodeUS];
prefer2=prefer/.Dispatch[encodeEX];
FamilyOrdering[exints]=1;
FamilyOrdering[famname]=2;
FamilyOrdering[usints]=3;
If[!DirectoryQ[#],CreateDirectory[#]]&[FileNameJoin[{indir,\"ratracersave\"}]];
SetDirectory[FileNameJoin[{indir,\"ratracersave\"}]];
SetOptions[ratracerSolve,\"Nthreads\"->`nthreads`];
Print[\"#eqs: \",Length[eqs2],\" #target: \",Length[target2],\" #prefer: \",Length[prefer2]];
time=AbsoluteTime[];
sol = ratracerSolve[eqs2,target2,prefer2];
time2=AbsoluteTime[];
Print[\"ratracerSolve use \",time2-time];",
"sol = sol/.Dispatch[Reverse/@encodeEX]/.Dispatch[Reverse/@encodeUS];
mis = Cases[Values[sol],_BL|_BLInternalEX,Infinity]//DeleteDuplicates;
If[!ContainsAll[prefer,mis],Print[\"error, not fully reduced\"];Abort[]];
rule = Thread[Keys[sol]-> CoefficientArrays[Values[sol],mis][[2]]//Normal];
Put[{mis,rule},FileNameJoin@{indir, resdir,\"table\"}];
"}];


(* ::Subsection:: *)
(*blSolveNoBLTemplate*)


(* ::Input::Initialization:: *)
blSolveNoBLTemplate[dir_,OptionsPattern[]]:=Module[{template,rule},
template = StringTemplate[StringJoin[Riffle[Join[
initiateTemplate[],
(*I can run Blade2RatRacer in parallel, although the code will become much more complicated (distinguish vars==={} balabala);
As ratracer cannot handle files larger than O(1) GB, this step is fast enough.*)
{"files=FileNames@FileNameJoin[{indir,\"ibps/ids_*.mx\"}];
eqs=DeleteCases[Import[#]/.`ibprule`,0]&/@files;
eqs=Join@@eqs;
indep = GetFile@FileNameJoin@{indir,resdir, \"indep\"};
eqs = eqs[[indep]];"},
solveTemplate[]],
"\n\n"]]];

rule = <|
"rrpkgdir"->ToString[DirectoryName@inputFileName,InputForm],
"indir"->ToString[dir,InputForm],
"backtick"->ToString["`"],
"ibprule"->ToString[BLRules,InputForm],
"nthreads" -> ToString[BLNthreads,InputForm]
|>;

FileTemplateApply[template,rule,FileNameJoin[{dir,"reducenobl.wl"}]];

]


(* ::Subsection:: *)
(*BLSolveNoBL*)


(*ibp system must be generated previously*)
ClearAll[BLSolveNoBL];
Options[BLSolveNoBL]=Options[ratracerSolve];
BLSolveNoBL[target_,OptionsPattern[]]:=Module[{dir,opts,eqs,res},
dir=$ReductionDirectory;
Put[target, FileNameJoin[{dir, "target_rec"}]];
opts = (#->OptionValue[#])&/@Keys[Options[BLSolveNoBL]];
blSolveNoBLTemplate[dir,Sequence@@opts];
BLRunCommand[{$WolframPath,"-noprompt", "-script",FileNameJoin[{dir,"reducenobl.wl"}]},"log"->FileNameJoin[{dir,"reducenobl.log"}]];

(*check the output and save the log file*)
If[!FileExistsQ[FileNameJoin[{$ReductionDirectory,"results/table"}]],ErrorPrint["error: BLSolveFullBL failed"];Return[$Failed]];
CopyFile[FileNameJoin[{dir,"ratracersave","firefly.log"}], FileNameJoin[{$BLWorkingDirectory,"../..","firefly.log"}], OverwriteTarget->True];
GetFile[FileNameJoin[{$ReductionDirectory,"results/table"}]]
];


(* ::Subsection:: *)
(*blSolveFullBLTemplate*)


(* ::Input::Initialization:: *)
blSolveFullBLTemplate[dir_,OptionsPattern[]]:=Module[{template,rule},
template = StringTemplate[StringJoin[Riffle[Join[
initiateTemplate[],
{"eqs = Join@@Get[FileNameJoin[{indir,\"btform.txt\"}]];
eqs = (#[[1]]-#[[2]])&/@eqs;"},
solveTemplate[]],
"\n\n"]]];

rule = <|
"rrpkgdir"->ToString[DirectoryName@inputFileName,InputForm],
"indir"->ToString[dir,InputForm],
"backtick"->ToString["`"],
"ibprule"->ToString[BLRules,InputForm],
"nthreads" -> ToString[BLNthreads,InputForm]
|>;

FileTemplateApply[template,rule,FileNameJoin[{dir,"reducenobl.wl"}]];

]


(* ::Subsection:: *)
(*BLSolveFullBL*)


(*target0 could invlove zero integrals*)
Options[BLSolveFullBL]=Options[blSolveNoBLTemplate];
BLSolveFullBL[job_,datanameprefix_,target_,key_String:"reduce",OptionsPattern[]]:=Module[
{dir,rels,opts},

BLReconstructRelations[datanameprefix,job]//MyTiming;

dir = $ReductionDirectory;
(*I can copy this function to template and avoids double I/O. However, the code structrue is more complicated.
As ratracer cannot handle files larger than O(1) GB, this step is fast enough.*)
rels=BLCollectRelationsRational[job]//MyTiming;
Put[rels, FileNameJoin[{dir,"btform.txt"}]];

Put[target, FileNameJoin[{dir, "target_rec"}]];
opts = (#->OptionValue[#])&/@Keys[Options[BLSolveFullBL]];
blSolveFullBLTemplate[dir,Sequence@@opts];
BLRunCommand[{$WolframPath,"-noprompt", "-script",FileNameJoin[{dir,"reducenobl.wl"}]},"log"->FileNameJoin[{dir,"reducenobl.log"}]];

(*check the output and save the log file*)
If[!FileExistsQ[FileNameJoin[{$ReductionDirectory,"results/table"}]],ErrorPrint["error: BLSolveFullBL failed"];Return[$Failed]];
CopyFile[FileNameJoin[{dir,"ratracersave","firefly.log"}], FileNameJoin[{$BLWorkingDirectory,"../..","firefly.log"}], OverwriteTarget->True];
GetFile[FileNameJoin[{$ReductionDirectory,"results/table"}]]
];


(* ::Subsection:: *)
(*End*)


(* ::Input::Initialization:: *)
End[];


EndPackage[];
