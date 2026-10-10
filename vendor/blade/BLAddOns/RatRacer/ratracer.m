(* ::Package:: *)

IntegralsIn[expr_]:=Cases[{expr},_BL,Infinity]//DeleteDuplicates;
IntegralSector[BL[a_,b_,c_:Null]]:=BL[a,If[#>0,1,0]&/@b];
IntegralComplexity[BL[a_,b_,c_:Null]]:=Plus@@(If[#>0,#-1,-#]&/@b);
IntegralLevel[BL[a_,b_,c_:Null]]:=Count[b,_?Positive];
IntegralRank[BL[a_,b_,c_:Null]]:=-Plus@@(Select[b,Negative]);
IntegralDots[BL[a_,b_,c_:Null]]:=Plus@@(If[#>1,#-1,0]&/@b);
(*from complicated to simple*)
BlockSortIntegrals[list_]:=SortBy[list,{-IntegralLevel[#], IntegralSector[#],-IntegralComplexity[#],-IntegralDots[#],-IntegralRank[#]}&];
(*TBD: related with the #MIs within sector*)
LeadingSector[expr_]:=First@BlockSortIntegrals[DeleteDuplicates[IntegralSector/@IntegralsIn[expr]]];
LeadingFamily[expr_]:=Last@SortBy[IntegralsIn[expr][[All,1]]//DeleteDuplicates,FamilyOrdering]
(*default ordering is f1<f2<f3<...*)
FamilyOrdering[nm_]:=ToExpression[StringDelete[ToString[nm],"f"]];
Blade2RatRacerEq[eq_]:=Module[{tmp,sss,paras,numrep,error},
tmp = Collect[eq,_BL,sss];
tmp = (If[Head[tmp]=!=Plus,{tmp},List@@tmp])/.sss[a_]*BL[b_,c__]:>{BL[b,c],a};
tmp = SortBy[tmp,{FamilyOrdering[#[[1,1]]],IntegralLevel[#[[1]]],IntegralComplexity[#[[1]]],IntegralDots[#[[1]]],IntegralRank[#[[1]]]}&];
tmp = Map[StringJoin[ToString[#[[1,1]]@@#[[1,2]]],"*","(",ToString[#[[2]],InputForm],")"]&, tmp];
(*check*)
(*paras = DeleteCases[Variables[eq],_BL];
numrep=If[paras==={},{},Thread[paras\[Rule]RandomInteger[{11,99},Length[paras]]]];
error = Total[ToExpression/@tmp]-(eq/.BL[b_,c__]\[RuleDelayed]Apply[b,c])/.numrep//Collect[#,_BL,Together]&;
If[error =!= 0, Print["error: Blade2RatRacerEq fail: ",eq,"\n",ToExpression/@tmp/.b_[c__]\[RuleDelayed]BL[b,{c}]];Abort[]];*)
tmp = StringRiffle[StringDelete[tmp," "],"\n"];
tmp
];
RatRacerMaster[masters_,file_]:=Module[{stream,eq,tmp,sss},
stream=OpenWrite[file];
Do[
eq=masters[[i]];
tmp = Collect[eq,_BL,sss];
tmp = (If[Head[tmp]=!=Plus,{tmp},List@@tmp])/.sss[a_]*BL[b_,c__]:>{BL[b,c],a};
tmp = Map[StringJoin[ToString[#[[1,1]]@@#[[1,2]]],"*","(",ToString[#[[2]],InputForm],")"]&, tmp];
tmp = Join[{"ratracermaster@"<>ToString[i]<>"*(-1)"},tmp];
tmp = StringRiffle[StringDelete[tmp," "],"\n"];
WriteLine[stream,tmp];
WriteLine[stream,"\n\n"]
,{i,Length@masters}];
Close[stream];
];
RatRacerLoadTable[file_]:=Module[{in,res},
If[!FileExistsQ[file],Print[file," not found"];Return[$Failed]];
in=Import[file,"String"];
in=StringSplit[in,";"];
If[in[[-1]]==="\n",in=Most[in]];
in=Map[ToExpression[StringReplace[#,{"CO":>"List","="->"->"}]]&,in];
in=MapAt[#/.{hh_[b__]/;hh=!=ratracermaster:>BL[hh,{b}]}&,in,{All,1,All}];

res=Association[{}];
(res[#]=0)&/@Union[in[[All,1,1]]];
(res[#[[1,1]]]=res[#[[1,1]]]+ #[[1,2]]*#[[2]])&/@in;
res=Normal[res];
res
];
Blade2RatRacer[equations_,file_]:=Export[file,StringRiffle[Blade2RatRacerEq/@equations,"\n\n"]];


ClearAll[ratracerSolve];
Options[ratracerSolve]={"Nthreads"->Automatic,"Parameters"->Automatic};
ratracerSolve[eqs0_,needed_,preferred_,OptionsPattern[]]:=Module[{nthreads,vars,eqs,random,file,eqsfiles,masterfile,tablefile,command,fam,maxr,maxs,maxd,log,res},

nthreads=OptionValue["Nthreads"];
If[nthreads===Automatic,nthreads=$ProcessorCount];
If[!IntegerQ[nthreads],Print["error: non-integer Nthreads"];Abort[]];

(*sort by families, one family one file. first come, first masters*)
eqs=SortBy[eqs0, LeadingFamily];
eqs=GatherBy[eqs,LeadingFamily];
random="tmp."<>ToString[RandomInteger[{2^30,2^40}]];
eqsfiles=Table[
file=random<>"."<>ToString[i]<>".txt.gz";
Blade2RatRacer[eqs[[i]],file];
file
,{i,Length@eqs}];

(*preferred*)
masterfile=random<>"."<>ToString[0]<>".txt";
RatRacerMaster[preferred,masterfile];

(*preferred integrals: TBD*)
If[needed==={},fam="",
fam=needed[[All,1]]//Union;
If[Length[fam]>1,Print["error: only support one NeededFamily"];Return[$Failed]];
fam = ToString@fam[[1]];
maxr= ToString@Max[(IntegralLevel[#]+IntegralDots[#])&/@needed];
maxs= ToString@Max[IntegralRank/@needed];
maxd= ToString@Max[IntegralDots/@needed];
];

(*output filename*)
tablefile=random<>".txt";

(*run ratracer*)
command={ratracerPath,
"define-family","ratracermaster",
"load-equations",masterfile,
Sequence@@Flatten@Table[{"load-equations",eqsfiles[[i]]},{i,Length@eqsfiles}],
"solve-equations",
"choose-equation-outputs",Sequence@@If[fam==="",Nothing,{"--family="<>fam, "--maxr="<>maxr, "--maxs="<>maxs, "--maxd="<>maxd}],
"drop-equations",
"optimize",
"finalize",
Sequence@@If[(OptionValue["Parameters"]==={})||(OptionValue["Parameters"]===Automatic && DeleteCases[Variables[eqs],_BL]==={}),
{"reconstruct0","--threads="<>ToString[nthreads],"--to="<>tablefile},
{"reconstruct","--threads="<>ToString[nthreads],"--factor-scan", "--shift-scan", "--to="<>tablefile}]
};
log=RunProcess[command];

(*Occasionally, the final results are pure numerics while the input equations contain variables*)
If[StringContainsQ[log["StandardError"],"reconstructions without variables"],
command = DeleteCases[StringReplace[command,{"reconstruct"->"reconstruct0"}],"--inmem"|"--factor-scan"|"--shift-scan"];
log=RunProcess[command];
];
If[log["ExitCode"]=!=0,Print["error: ratracerSolve Failed"];Print[StringRiffle[command]];Print[log];Abort[]];

(*collect results*)
res=RatRacerLoadTable[tablefile];
If[needed=!={}, res=Select[res,MemberQ[needed,#[[1]]]&]];
res=res/.Dispatch[Thread[Array[ratracermaster,Length[preferred]]->preferred]];

DeleteFile[masterfile];
DeleteFile/@eqsfiles;
DeleteFile[tablefile];
res
];
