(* ::Package:: *)

(* ::Section:: *)
(*Begin*)


BLReconstructRelations::usage ="BLReconstructRelations[datanameprefix_, job_]: search for block triangular relations under different prime fields and 
reconstruct rational coefficients. datanameprefix_0 must exist";


Begin["`Private`"];
End[];


Begin["`ReconstructRelation`"];


(* ::Section:: *)
(*chineseRemainderTheorm*)


evaluateM[p_List]:=Table[FiniteFlow`FFRatMod[p[[i]]/Times@@p, p[[i]]] Times@@p/p[[i]],{i,Length@p}];
(*a can be any data structure*)
chineseRemainderTheorm[a_List,p_List]:={Mod[Inner[Times,evaluateM[p],a,Plus],Times@@p],Times@@p};


(* ::Section:: *)
(*BLReconstructRelations*)


(*start from Prime_0*)
(*TODO: further maintainence?   DataNumber*)
BLReconstructRelations[datanameprefix_, job_]:=Block[{dir, null, getprimeid, getprime, dataname, reconstruct, rest, primeset, number, pid, rec, time1, time2},

If[FileExistsQ[FileNameJoin[{$SearchDirectory,job,"ratrecflag"}]], WriteMessage["Rational BT-Form already exists"];Return[]];

dir = FileNameJoin[{$SearchDirectory, job}];
null[name_, workid_, configid_]:=Import[FileNameJoin[{dir, ToString[workid], "fit", name, ToString[configid]}], "Table"];
getprimeid[name_]:=GetFile[FileNameJoin[{$SearchDirectory, "database", name, "red_pid"}]];
getprime[name_]:=Import[FileNameJoin[{$SearchDirectory, "database", name, "red_common"}],"Table"][[1,1]];
dataname[id_] := datanameprefix<>"_"<>ToString[id]; 


(*With FiniteFlow, the full-analytic btform is solved using BLSolveSemiBL, 
which writes to prefix_0_1 (suffix 1 = part ID). For BladeMode->Full, 
I also use prefix_0_1 to save one prime. When switching to RatRacer, 
BLSolveFullBL is called; to keep the search code unchanged, 
it must read from prefix_0_1 instead of prefix_0.*)
With[{mk = Function[n, FileNameJoin[{$SearchDirectory, "database", n, "red_pid"}]]},
  If[!FileExistsQ[mk[dataname[0]]] && !FileExistsQ[mk[dataname[0] = dataname[0] <> "_1"]],
    WriteMessage["caution: file not found", dataname[0]]; Return[$Failed]
  ]
];


reconstruct[workid_, configid_]:=Block[{dir2, file, benchmark, testprime, nulls, primes, fit},
dir2 = FileNameJoin[{dir, ToString[workid], "fitM"}];
CreateDir[dir2];
file = FileNameJoin[{dir2, ToString[configid]}];

benchmark = null[dataname[0], workid, configid];
testprime = getprime[dataname[0]];

nulls = null[dataname[#], workid, configid]&/@primeset;
primes = getprime[dataname[#]]&/@primeset;
fit = chineseRemainderTheorm[nulls,primes];
fit = Table[FiniteFlow`FFRatRec[fit[[1,i]],fit[[2]]],{i,1,Length@fit[[1]]}];
(*fit === {{}}, fastwriteObject gives error*)
If[FiniteFlow`FFRatMod[fit, testprime] =!= benchmark, Return[0],
writeObject[file, fit, OpenWrite]; Return[1]];
];

rest = Join@@Table[{i, j}, {i, 0, workNumber[job]-1}, {j, 0, templateNumber[job,i,dataname[0]]-1}];
primeset = {};
number = GetFile@FileNameJoin[{$SearchDirectory,job,"fitnumber"}];

pid = 1;
If[Kernels[] === {}, LaunchKernels[BLNthreads]];
While[rest =!= {},

WriteMessage["rest works -> ", Length[rest]];
AppendTo[primeset, pid];
If[! jobFitQ[dataname[pid],job],
BLClearDatabase[dataname[pid]];
$Conservative={};
BLDatabase[dataname[pid],number,pid]//MyTiming;
BLFitRelations[dataname[pid], job]//MyTiming];

rec = ParallelTable[reconstruct@@rest[[i]], {i,Length[rest]}, DistributedContexts -> All];
rest = Pick[rest, rec, 0];
pid++;
];
Put[1,FileNameJoin[{$SearchDirectory,job,"ratrecflag"}]];
CloseKernels[];

];


(* ::Section:: *)
(*End*)


End[];
