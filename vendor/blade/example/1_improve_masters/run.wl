(* ::Package:: *)

(*Load the package*)
current = If[$FrontEnd===Null,$InputFileName,NotebookFileName[]]//DirectoryName;
Get[FileNameJoin[{current,"..","..","Blade.wl"}]];


(*Configuration of the massive double box*)
family = dbox;
dimension = 4-2*eps;
loop = {l1,l2};
leg = {p1,p2,p3,p4};
conservation = {p4->-p1-p2-p3};
replacement = {p1^2 -> 0, p2^2 -> 0, p3^2 -> msq, p1 p2 -> s/2, p1 p3 -> (t-msq)/2, p2 p3 -> (msq-s-t)/2};
propagator = {(l1)^2,(l1+p1)^2,(l1+p1+p2)^2,l2^2-msq, (l1+l2)^2-msq, (l2-p1-p2)^2-msq, (l2+p3)^2, (l1-p3)^2,(l2+p1)^2};
topsector = {1,1,1,1,1,1,1,0,0};
numeric = {s -> 1};


(*The number of threads used in parallel computation*)
BLNthreads = 6;


(*Save configuration*)
BLFamilyDefine[family,dimension, propagator,loop,leg,conservation, replacement,topsector,numeric]


(*returns the set of master integrals whose reduction coefficients have singularities that are decoupled in dimensional and kinematic variables.
based on algorithms proposed in 2002.08042 and 2002.08173*)
factorizedmasters=BLFactorizeMasters[];


Put[factorizedmasters,FileNameJoin[{current,"factorized_masters"}]];


(*returns the set of master integrals whose reduction coefficients contains only the specified 'physicalfactors' singulartities.
The algorithm would fail if the 'physicalfactors' is not complete*)
physicalfactors ={msq-t,s-4 msq,msq,msq+t,s,t,-msq+s+t};
physicalmasters = BLPhysicalMasters[physicalfactors];


Put[physicalmasters,FileNameJoin[{current,"physical_masters"}]];
