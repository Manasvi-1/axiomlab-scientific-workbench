(* ::Package:: *)

(*Load the package*)
current = If[$FrontEnd===Null,$InputFileName,NotebookFileName[]]//DirectoryName//SetDirectory;
Get[FileNameJoin[{current,"..","..","Blade.wl"}]];


(*Configuration of massless double-box*)
family = db;
dimension = 4-2eps;
loop = {l1, l2};
leg = {p1,p2,p3,p4};
conservation = {p4->-p1-p2-p3};
replacement = {p1^2 -> 0, p2^2 -> 0, p3^2 -> 0, p1*p2 -> s/2, 
   p1*p3 -> (-s-t)/2, p2*p3 -> t/2};
propagator = {l1^2, (l1-p1)^2, (l1-p1-p2)^2, (l2+p1+p2)^2, (l2-p4)^2, 
(l2)^2, (l1+l2)^2, (l1-p1-p2-p3)^2, (l2+p1)^2};
topsector = {1,1,1,1,1,1,1,0,0};
numeric = {s ->1};


(*The number of threads used in parallel computation*)
BLNthreads = 6;


(*Save configuration*)
BLFamilyDefine[family,dimension,propagator,loop,leg,conservation, replacement,topsector,numeric]


target = {BL[db,{1,1,1,1,1,1,1,0,-3}]+BL[db,{1,1,1,1,1,1,1,-3,0}]
,BL[db,{1,1,1,1,1,1,1,0,-2}],BL[db,{1,1,1,1,1,1,1,-2,0}]};


(*User can define preferred master integrals *)
exints = {BL[db,{1,1,1,1,1,1,2,0,0}],BL[db,{1,1,1,1,1,1,0,0,0}]+BL[db,{1,1,1,1,1,1,-1,0,0}]};


(*Possible choices: "FiniteFlow" (default) and "RatRacer+FireFly";
To use "RatRacer+FireFly", please set the path to "ratracer" in
the file "../../BLAddOns/RatRacer/install.m"*)
BLSetReducerOptions["Reconstructor"->"RatRacer+FireFly"];


(*"RatRacer+FireFly" only supports BladeMode->None|Full. DO NOT USE "BladeMode"->Automatic (default)*)
BLReduce[target,exints];


(*Solve IBP system*)
res=BLReduce[target,exints,"BladeMode"->None];


(*Construct and solve full-analytic block-triangular form*)
(*Remove tag files, otherwise BLReduce will reuse results from disk.*)
DeleteFile[FileNameJoin[{current,"cache",ToString[family]<>"_reduce","results",#}]]&/@{"masters","tableflag"};
res2=BLReduce[target,exints,"BladeMode"->Full];


res-res2


(*The master integrals are stored in BLFamilyInf*)
masters=BLFamilyInf[family]["Masters"]


(*If there are preferred master integrals, the replacement rules are stored in BLFamilyInf*)
mastersRules=BLFamilyInf[family]["MastersRules"]


Put[{masters,mastersRules,Thread[target->res]},FileNameJoin[{current,"blade_table"}]];
