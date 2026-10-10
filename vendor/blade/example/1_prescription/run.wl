(* ::Package:: *)

(*Load the package*)
current = If[$FrontEnd===Null,$InputFileName,NotebookFileName[]]//DirectoryName//SetDirectory;
Get[FileNameJoin[{current,"..","..","Blade.wl"}]];


(*Topology arise from VV corrections to top-quark pair production total cross section*)
family = LxR;
dimension = 4-2eps;
loop = {l1,l2,k3};
leg = {k1, k2};
conservation = {k2 -> k1 - k3};
replacement = {k1^2 -> s};
propagator = {l1^2,(k3+l1)^2-mt2,(-k1+k3+l1)^2-mt2,l2^2,(k3+l2)^2-mt2,(-k1+k3+l2)^2-mt2,(l1+l2)^2, (k1-k3)^2-mt2, k3^2-mt2};
topSector = {1,1,1,1,1,1,0,1,1};
numeric = {s->1};


(**********Note************)
(*cut: 1 cut-propagators, 0 uncut-propagators.
 Here, {(k1-k3)^2-mt2, k3^2-mt2} arise from reverse-unitarity*)
cut = {0, 0, 0, 0, 0, 0, 0, 1, 1};
(*prescription:
1 \[Rule]  The propagator has +i0 Feynman prescription,
-1 \[Rule] The propagator has -i0 Feynman prescription, 
0 \[Rule]  There is no prescription applied, such as for cut-propagators*)
(*In this example, 'l1' represents loop momenta for the amplitude, 
while 'l2' represents loop momenta for the complex conjugate amplitude.
Hence, we assign 1 to denominators involving 'l1' and -1 to
denominators involving 'l2'. Irreducible scalar products (ISP)
can be assigned any value because they are not used during 
symmetry identification.*)
(*In general, Blade allows users to assign any numerical value to prescriptions. 
Symmetries are identified among denominators sharing the same prescriptions,
while symmetries across different prescriptions are prohibited.*)
prescription = {1, 1, 1, -1, -1, -1, 0, 0, 0};


(*Save configuration*)
BLFamilyDefine[family,dimension,propagator,loop,leg,conservation, replacement,topSector,numeric,cut,prescription]


(*The number of threads used in parallel computation*)
BLNthreads = 6;


(*Target Feynman integrals*)
target={BL[LxR,{1,1,2,1,1,1,-2,1,1}],BL[LxR,{1,2,1,1,1,1,-2,1,1}],
BL[LxR,{1,1,2,1,1,1,-1,1,1}],BL[LxR,{1,2,1,1,1,1,-1,1,1}],
BL[LxR,{1,1,2,1,1,1,0,1,1}],BL[LxR,{1,2,1,1,1,1,0,1,1}],
BL[LxR,{1,1,1,1,1,1,-2,1,1}],BL[LxR,{1,1,1,1,1,1,-1,1,1}],
BL[LxR,{1,1,1,1,1,1,0,1,1}],BL[LxR,{0,1,1,0,1,1,0,1,1}],
BL[LxR,{0,0,1,0,1,1,0,1,1}],BL[LxR,{0,1,0,0,1,1,0,1,1}],
BL[LxR,{0,1,1,0,0,1,0,1,1}],BL[LxR,{0,1,1,0,1,0,0,1,1}],
BL[LxR,{0,0,1,0,0,1,0,1,1}],BL[LxR,{0,0,1,0,1,0,0,1,1}],
BL[LxR,{0,1,0,0,0,1,0,1,1}],BL[LxR,{0,1,0,0,1,0,0,1,1}]};


(*BLReduce return reduction results for the target integrals*)
res=BLReduce[target];


Put[Thread[target->res],FileNameJoin[{current,"blade_table"}]];
