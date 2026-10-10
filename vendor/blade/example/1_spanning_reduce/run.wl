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


(*Target integrals*)
target={BL[db,{1,1,1,1,1,1,1,0,-2}]};


(*Apply the spanning-sector reduction method*)
span=BLReduce[target,"SpanningReduce"->True,"ReadCacheQ"->False,"BladeMode"->None];


Put[Thread[target-> (span/.BLFamilyInf[db]["MastersRules"])],FileNameJoin[{current,"blade_table"}]];


(*For comparison*)
nospan=BLReduce[target,"check","ReadCacheQ"->False,"BladeMode"->None];


(*Verify: the outcomes are the same.*)
nospan-span//Simplify


(*If both \"SpanningReduce\" and \"ManualParallelize\" are set to True, \
the program will generate the required files for reducing each \
sapnning-sector for the first time. Users should manually execute \
these tasks, such as distributing them to different machines. \
Afterwards, running BLReduce again will enable the program to merge \
the results and return the complete reduction result.*)


(*If both \"SpanningReduce\" and \"ZerofySolvedMasters\" are set to Ture,\
the program will set those master integrals whose reduction coefficients \
have been computed in previous spanning-sectors to zero. By employing this \
strategy, we can reduce redundant computations further. However, it will \
also result in an increased search cost.*)
