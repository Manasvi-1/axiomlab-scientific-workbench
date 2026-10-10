(* ::Package:: *)

(*Load the package*)
current = If[$FrontEnd===Null,$InputFileName,NotebookFileName[]]//DirectoryName//SetDirectory;
Get[FileNameJoin[{current,"..","..","Blade.wl"}]];


family = tb;
dimension = 4-2eps;
loop = {k1,k2};
leg = {p1,p2,p3,p4,p5};
conservation = {p5->-p1-p2-p3-p4};
replacement =  {p1^2 -> 0, p2^2 -> 0, p3^2 -> 0, p4^2 -> 0, p1*p2 -> (s12-0)/2, p1*p3 -> (-s12-s23+s45)/2, p1*p4 -> (s23-s45-s51)/2, p2*p3 -> s23/2, p2*p4 -> (-s23-s34+s51)/2, p3*p4 -> s34/2};
propagator = {k1, k1-p1, k1-p1-p2, k1-p1-p2-p3, k2, k2+p5,k1-k2,k1-k2+p4, k2-p1,k2-p1-p2, k2-p1-p2-p3}^2;
topsector = {1,1,0,1,1,1,1,1,0,0,0};
numeric = {s12->1};


(*The number of threads used in parallel computation*)
BLNthreads = 6;


(*Save configuration*)
BLFamilyDefine[family,dimension,propagator,loop,leg,conservation, replacement,topsector,numeric];


(*Reduce top-sector integrals with rank 3.*)
target = Select[BLGenerateScheme[BL[tb,{1,1,0,1,1,1,1,1,0,0,-3}]],BLIntRank[#]===3&];


(*Improved seeding*)
BLSetReducerOptions["FilterLevel"->{0,-1,-2,-3},"BlackBoxRank"->1];


(*A list of d-factorzied basis. See "../1_improve_masters"*)
exints = {BL[tb, {1, 1, -1, 1, 1, 1, 1, 1, 0, 0, 0}], 
 BL[tb, {1, 1, 0, 1, 1, 1, 1, 1, 0, 0, 0}], 
 BL[tb, {1, 0, 0, 1, 1, 1, 1, 1, 0, 0, 0}], 
 BL[tb, {-1, 1, 0, 1, 1, 1, 1, 1, 0, 0, 0}], 
 BL[tb, {0, 1, 0, 1, 1, 1, 1, 1, 0, 0, 0}], 
 BL[tb, {1, 1, 0, 1, 1, 0, 0, 1, 0, 0, 0}], 
 BL[tb, {1, 1, 0, 1, 0, 1, 1, 0, 0, 0, 0}], 
 BL[tb, {1, 1, 0, 0, 1, 1, 0, 1, 0, 0, 0}], 
 BL[tb, {1, 1, 0, 0, 0, 1, 1, 1, 0, 0, 0}], 
 BL[tb, {-1, 1, 0, 1, 1, 1, 1, 0, 0, 0, 0}], 
 BL[tb, {0, 1, 0, 1, 1, 1, 1, 0, 0, 0, 0}], 
 BL[tb, {-1, 1, 0, 1, 1, 0, 1, 1, 0, 0, 0}], 
 BL[tb, {0, 1, 0, 1, 1, 0, 1, 1, 0, 0, 0}], 
 BL[tb, {0, 1, 0, 0, 1, 1, 1, 1, 0, 0, 0}], 
 BL[tb, {1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0}], 
 BL[tb, {0, 1, 0, 1, 1, 0, 1, 0, 0, 0, 0}], 
 BL[tb, {0, 1, 0, 1, 1, 0, 0, 1, 0, 0, 0}], 
 BL[tb, {0, 1, 0, 1, 0, 1, 1, 0, 0, 0, 0}], 
 BL[tb, {1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0}], 
 BL[tb, {0, 1, 0, 0, 1, 0, 0, 1, 0, 0, 0}], 
 BL[tb, {0, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0}], 
 BL[tb, {0, 1, 0, 0, 0, 1, 0, 1, 0, 0, 0}]};


(*Make use of the Feynman integrals' mass dimension property to help search block-triangular form*)
BLSetSearchOptions[
"NVariables"->5,
"VariableGroup"->{{s23,s34,s45,s51},{eps}},
"VariableWeight"->{"uniform","uniform"},
"IntegralWeight"->{"dimension","uniform"}]


(*Possible choices: "FiniteFlow" (default) and "RatRacer+FireFly";
To use "RatRacer+FireFly", please set the path to "ratracer" in
the file "../../BLAddOns/RatRacer/install.m"*)
BLSetReducerOptions["Reconstructor"->"RatRacer+FireFly"];


(* ::Text:: *)
(*This example takes approximately 5 minutes.*)


res = BLReduce[target,exints,"BladeMode"->Full];


(*The master integrals are stored in BLFamilyInf*)
masters=BLFamilyInf[family]["Masters"]


(*If there are preferred master integrals, the replacement rules are stored in BLFamilyInf*)
mastersRules=BLFamilyInf[family]["MastersRules"]


Put[{masters,mastersRules,Thread[target->res]},FileNameJoin[{current,"blade_table2"}]];
