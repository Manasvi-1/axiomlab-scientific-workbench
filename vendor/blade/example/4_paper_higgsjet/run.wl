(* ::Package:: *)

(*Load the package*)
current = If[$FrontEnd===Null,$InputFileName,NotebookFileName[]]//DirectoryName;
Get[FileNameJoin[{current,"..","..","Blade.wl"}]];


(*Configuration of a planar diagram that occurs in Higgs plus jet production *)
family = higgsjet;
dimension = 4-2eps;
loop = {l1, l2, l3};
leg = {k1, k2, k3, k4};
conservation = {k4 -> k1+k2-k3};
replacement = {k1*k2 -> s/2, k1*k3 -> (msq-t)/2, k2*k3->(s+t)/2 , k1^2 -> 0, 
k2^2 -> 0, k3^2->msq };
propagator = {l1^2,(k1+l1)^2,(k1+l1+l2)^2,(k1+k2+l1+l2)^2,l3^2,(-l1-l3)^2,l2^2,
(-l1-l2-l3)^2,(k1+k2-l3)^2,(k3-l3)^2,(k2+l2)^2,(l1+l2)^2,(k2+l3)^2,(k3+l1)^2,(k3+l2)^2};
topsector = {1,1,1,1,1,1,1,1,1,1,0,0,0,0,0};
numeric = {s -> 1};


(*The number of threads used in parallel computation*)
BLNthreads = 4;


(*Save configuration*)
BLFamilyDefine[family,dimension,propagator,loop,leg,conservation, replacement,topsector,numeric];

(*Reduce top-sector integrals with rank up to 3*)
target=Select[BLGenerateScheme[{BL[higgsjet,{1,1,1,1,1,1,1,1,1,1,0,0,0,0,-3}]}],
BLIntPropagators[#]>=10&]

res=BLReduce[target];


Put[Thread[target->res],FileNameJoin[{current,"blade_table"}]];

