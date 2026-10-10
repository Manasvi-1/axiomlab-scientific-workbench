(* ::Package:: *)

(*Load the package*)
current = If[$FrontEnd===Null,$InputFileName,NotebookFileName[]]//DirectoryName;
Get[FileNameJoin[{current,"..","..","Blade.wl"}]];


family = f36;
dimension = 4-2eps;
loop = {l1, l2, l3};
leg = {k1, k2, k3, k4};
conservation = {k3 -> k1 + k2 - k4};
replacement = {k1*k2 -> (msq - t - u)/2, k1*k4 -> -1/2*u, k2*k4 -> -1/2*t, k1^2 -> 0, k2^2 -> 0, k4^2 -> 0};
propagator = {l1^2, (k1 + l1)^2, l2^2, (k2 + l2)^2, l3^2, (-k4 + l3)^2, (-k2 + l1 + l3)^2, (k1 - k4 + l1 + l3)^2, (l2 + l3)^2, (l1 + l2 + l3)^2, (k1 + l2)^2, (k1 + l3)^2, (k2 + l1)^2, (k2 + l3)^2, (k4 + l2)^2};
topsector = {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0};
numeric = {msq -> 1};


(*The number of threads used in parallel computation*)
BLNthreads = 8;


(*Save configuration*)
BLFamilyDefine[family,dimension, propagator,loop,leg,conservation, replacement,topsector,numeric];


physicalfactors = {-1 + t, t, -t - u, 1 - t - u, 1 - 2*t + t^2 - u, -1 + u, u, -t + t^2 + u, 1 - t - t*u, 1 - u - t*u, 1 - 2*t + t^2 + t*u, t^2 + u + t*u, 1 - t - 2*u + u^2, t - u + u^2, 
 t + t*u + u^2, 1 - 2*u + t*u + u^2, -t + t^2 + 2*t*u + u^2, t^2 - u + 2*t*u + u^2};


(* ::Text:: *)
(*This example takes approximately 1 hour!!!*)


physicalmasters = BLPhysicalMasters[physicalfactors];


Put[physicalmasters,FileNameJoin[{current,"physical_masters2"}]];
