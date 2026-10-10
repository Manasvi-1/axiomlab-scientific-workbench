(* ::Package:: *)

(*Load the package*)
current = If[$FrontEnd===Null,$InputFileName,NotebookFileName[]]//DirectoryName;
Get[FileNameJoin[{current,"..","..","Blade.wl"}]];

(*Configuration of 'fsf3' that appears in the gammar to gammar forward scattering amplitude.*)
family = fsf3;
dimension = 4-2eps;
loop = {l1, l2, l3, l4};
leg = {p1};
conservation = {};
replacement = {p1^2 -> s};
propagator = {l1^2,l2^2,l3^2,l4^2-mt2,(p1+l4)^2-mt2,(l1+l4)^2-mt2,(p1+l2+l4)^2-mt2,(l1+l2+l4)^2-mt2,(p1+l2+l3+l4)^2-mt2,(l1+l2+l3+l4)^2-mt2,(p1+l1+l2+l3+l4)^2-mt2,(p1+l1)^2,(p1+l2)^2,(l2+l3)^2};
topsector = {1,1,1,1,1,1,1,1,1,1,1,0,0,0};
numeric = {s -> 1};


(*The number of threads used in parallel computation*)
BLNthreads = 4;


(*Save configuration*)
BLFamilyDefine[family,dimension,propagator,loop,leg,conservation, replacement,topsector,numeric];



(*Target integrals*)
target = Select[BLGenerateScheme[{BL[fsf3, {1,1,1,1,1,1,1,1,1,1,1,0,0,-3}]}],
BLIntPropagators[#]==11&];

res=BLReduce[target];

Put[Thread[target->res],FileNameJoin[{current,"table"}]];


(*The current implementation for generating degree information is somewhat 
inefficient because of the low efficiency of numeric IBP and single-threaded
reconstruction. Given that the block-triangular form with two analytic variables 
is usually easy to search, we have a workaround by setting the "BladeMode" to Full. 
In this case, the program aims to construct a full-analytic block-triangular form 
without employing the adaptive-search strategy. Subsequently, the program solves
the more efficient block-triangular form to derive degree information.
Nonetheless, we plan to optimize this process in the near future.*)
(*res=BLReduce[target,"BladeMode"->Full];*)
