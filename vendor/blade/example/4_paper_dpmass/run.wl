(* ::Package:: *)

(*Load the package*)
current = If[$FrontEnd===Null,$InputFileName,NotebookFileName[]]//DirectoryName;
Get[FileNameJoin[{current,"..","..","Blade.wl"}]];

(*Configuration of the non-planar diagram 'dpmass'*)
family = dpmass;
dimension = 4-2eps;
loop = {l1,l2};
leg = {p1,p2,p3,p4,p5};
conservation = {p5->-p1-p2-p3-p4};
replacement =  {p1^2 -> msq, p2^2 -> 0, p3^2 -> 0, p4^2 -> 0, p1*p2 -> (s12-msq)/2, p1*p3 -> (-s12-s23+s45)/2, p1*p4 -> (s23-s45-s15)/2, p2*p3 -> s23/2, p2*p4 -> (-s23-s34+s15)/2, p3*p4 -> s34/2};
propagator =  {l1, l1+p1, l1+p1+p2, l2, l2-p1-p2-p3-p4, l2-p1-p2-p3, l1+l2-p3, l1+l2, l1+p4, l2+p2, l2+p1}^2;
topsector = {1,1,1,1,1,1,1,1,0,0,0};
numeric = {eps->10^-3, s12->1};

(*Save configuration*)
BLFamilyDefine[family,dimension,propagator,loop,leg,conservation, replacement,topsector,numeric];

(*The number of threads used in parallel computation*)
BLNthreads = 4;

(*WorkingDirectory*)
$BLWorkingDirectory=FileNameJoin[{current,"cache"}];

(*For simplicity, we reduce target integrals with rank up to 4.
For integrals with rank 5, just replace '-4' with '-5'.*)
target = Select[BLGenerateScheme[{BL[dpmass,{1,1,1,1,1,1,1,1,-4,0,0}]}]
,BLIntPropagators[#]>=8&];


(*Extend integral set*)
full=BLGenerateScheme[target];
Print["length@full" -> Length@full];

(*Generate IBP system with rank\[Rule]4, dots\[Rule]0*)
(*For target integrals with rank 5, replace '4' with '5' here.*)
BLIBPSystem[topsector,4,0];


(*Trim the IBP system according to target integrals 'full'*)
BLDatabaseInfo[full];


(*Learn average time for numerical IBP sampling and the number of 
available threads for numerical IBP*)
BLNthreadsLearning[];


(*Load the masters integrals and other needed information for search*)
BLDataInfoInit[];


(*This ansatz mode significantly reduces the number of unknowns in the search algorithm, 
making it feasible to obtain the block-triangular form.
It takes a few hours to search the block-triangular form for rank 4 target integrals,
while it takes approximately 5 days for rank 5 integrals.*)
BLSearchRelations["job","database",{{s45,s34,s23,s15,msq}},{"uniform"},{"dimension"}];

(*Collect the block-triangular form under the first prime field FiniteFlow`FFPrimeNo[0]
(9223372036854775783). *)
relsmod0=BLCollectRelations["database","job"];
Put[relsmod0,FileNameJoin[{current,"relsmod0"}]];

(*Proceed to the next prime field*)
(*Generate numeric IBP as input: the first argument is the directory name to save data.
The second argument '2000' means generating 2000 numeric IBP. The third argument indicates
the large prime FiniteFlow`FFPrimeNo[1] (9223372036854775643) in the FiniteFlow.*)
BLDatabase["database_1",2000,1];

(*Use numeric IBP as input to fit the block-triangular form.
We leverage the knowledge gained from the search phase, wherein we retain only 
non-vanishing polynomial ansatz that yield independent relations among Feynman integral.*)
BLFitRelations["database_1", "job"];

(*We can call the function BLReconstructRelations to perform the rational reconstruction 
of the block-triangular form, which might be helpful for floating-point number evaluations.
Also see example/2_block_triangular_form.*)
