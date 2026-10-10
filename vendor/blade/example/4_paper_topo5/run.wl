(* ::Package:: *)

(*Load the package*)
current = If[$FrontEnd===Null,$InputFileName,NotebookFileName[]]//DirectoryName;
Get[FileNameJoin[{current,"..","..","Blade.wl"}]];

(*Configuration of the 'topo5'*)
family = topo5;
dimension = 4-2*eps;
loop = {l1,l2};
leg = {p1,p2,p3,p4};
conservation = {p3->p1+p2-p4};
replacement = {p1^2 -> 0, p2^2 -> 0, p4^2->0, (p1+p2)^2->s, (p4-p1)^2->t , (p4-p2)^2 -> (-s -t +mt2)};
propagator = {l1^2, l2^2, (p4-l1)^2, (p1-l2)^2, (p3+l1)^2-mt2, (p3+l1-l2)^2-mt2, (-p2+p3+l1-l2)^2-mw2,(l1-p1)^2, (l2-p4-p2)^2};
topsector = {1,1,1,1,1,1,1,0,0};
numeric = {mt2 -> 1, mw2->14/65};


(*The number of threads used in parallel computation*)
BLNthreads = 4;


(*Save configuration*)
BLFamilyDefine[family,dimension, propagator,loop,leg,conservation, replacement,topsector,numeric];


(*Perform the reduction with r=7 and s=4, we pick top-sectors only.*)
target = Select[BLGenerateScheme[{BL[family,{1,1,1,1,1,1,1,0,-4}]}]
,BLIntPropagators[#]==7&];


res=BLReduce[target];


(*Master integrals are stored in BLFamilyInf*)
BLFamilyInf[family]["Masters"]


Put[Thread[target->res],FileNameJoin[{current,"blade_table"}]];

