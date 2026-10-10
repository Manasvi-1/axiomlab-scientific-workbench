# Blade Workflow

This is a review of the **Blade framework** and its related options. The workflow of Blade is illustrated below:

```mermaid
graph LR
A[Maximal Cut] --> C
B[Integral Extension] --> C
C[Generate IBP systems] --> D
D[Search block-triangular form] --> E[Solve block-triangular form and <br>Reconstruct reduction coefficients]
```

Each step in this workflow can be fine-tuned or controlled through specific Blade functions and options. Below, we first provide a brief summary of the key functions and their associated options, which provide flexibility in generating IBP systems, constructing block-triangular forms, and performing reductions. For parts discussed in the article, we will reference the corresponding sections. In the next section, we provide a detailed listing of each option and its usage.


1. **BLSetReducerOptions** 
This function controls various settings for generating the IBP system, including:
* IntegralOrdering: Defines the ordering of integrals. (Section II.D.1)
* FilterLevel: Optimize the seeding strategy. (Section II.D.2)
* IBPForMapSector: Generates IBP identities for mapped sectors. (Section II.D.2)
* CheckMastersQ: Uses the maximal-cut technique to verify whether the IBP system is complete and sufficient. (Section II.D.3)
* ...
2. **BLSetSchemeOptions** 
This function determines the settings for integral extension and block construction. (Section III.B)

3.  **BLSetSearchOptions** 
This function specifies how to search for block-triangular forms, focusing primarily on polynomial ansatzes. (Section III.A)
4. **BLReduce** 
This composite function integrates the steps above and performs complete reduction tasks. It also manages the workflow, such as:
-   Divides target integrals into sub-families. (Section II.D.2)
-   Employing the **spanning-sector reduction algorithm** (Section II.E).
-   Using the **adaptive-search strategy** (Section III.C).
5. **BLDifferentialEquation** 
This function first computes the derivatives of master integrals. It then calls **BLReduce** to reduce the derivatives, ultimately constructing differential equations.

# Options summary

## BLSetReducerOptions

- "IBPParameter": a list of parameters involved in the IBP system, such as {eps, s, t}. The ordering has impact on the construction of the block-triangular form. **Automatic** by default.

- "IntegralOrdering": an integer represents integral ordering. We denote the number of propagators of the integral as t, the rank of the integral as r, the dots of the integrals as d, then each integral ordering means: 
	+ 1: t > d > r (default);
	+ 2: t > r > d;
	+ 3: t > r+d > d > r;
	+ 4: t > r+d > r > d;

	where '>' means the importance of the criteria, in descending ordering. An integral is more complex with a larger number. Ordering **1** by default. 

- "CheckMastersQ": whether to check master integrals using the maximal-cut method. **True** by default.

- "FilterLevel": to adjust the rank of seed integrals across sectors. **3** by default.

- "IBPForMapSector": whether to generate IBP and LI identities for mapped sectors. **False** by default.

- "MaxIncrement": an integer that specifies the maximal increment of IBP seeding parameters (rank and dots). If the current IBP system is not able to reduce target integrals, the program will increase seed integrals automatically. **2** by default.

- "CloseSymmetry": whether to close symmetry when generating IBP system, **False** by default.

- "ExternalSymmetry": whether to generate symmetry identities by permutating external momenta, **True** by default.

- "CutNoDot": whether to remove seeds that have dots on cut propagators. **False** by default.

- "BlackBoxRank": an integer that specifies the minimal rank of IBP seeds, **2** by default.

- "BlackBoxDot": an integer that specifies the minimal dots of IBP seeds, **0** by default.

- "MaxPrime": an integer that specifies the maximal number of primes in use to perform rational reconstruction, **200** by default.

- "MaxDegree": an integer that specifies the maximal degree of polynomials that can be reconstructed, **1000** by default.

## BLSetSchemeOptions

- "OperatorExtendGQ": whether to use *operator extension* to extend the integral set, among which the block-triangular form is constructed. **True** by default.

- "MinimalSchemeRank": a parameter (integer) for *global extension*. **1** by default.

- "PartitionDot": whether to partition integrals belonging to the same sector with distinct dots into different blocks when construct blocks. **True** by default.

- "PartitionRankThreshold": when the block size reaches the "PartitionRankThreshold", the program will divide the block into two blocks: one for reducing integrals with the highest rank, the other one for reducing the remaining integrals. **100** by default.

- "UniqueSubsectorQ": whether to discard mapped sub-sector integrals in a block. **True** by default.

## BLSetSearchOptions

The program adopts the search algorithm to construct the block-triangular form. The search algorithm can find out all linear relations among a given integral set under certain degree bound of polynomial coefficients. The polynomial ansatz is determined by "VariableGroup", VariableWeight" and "IntegralWeight". Then, the program needs to increase the degree bound automatically until the obtained relations facilitate reduction. Increasing degree bound is straightforward when dealing with only one group of “VariableGroup”. For multiple variable groups, Blade adopts a strategy where it sets the degree bounds to all except the last one variable group.

- "VariableGroup": a list of variable groups, such as {{z1, z2}, {z3, z4}}. 
- "VariableWeight": a list with the same length as "VariableGroup", where each element can be "uniform", "adaptive" or an integer:
	+ "uniform": All variables in the same group have a weight of 1.
	+ "adaptive": The weights of variables within the same groups are determined by their complexity, which the program learns based on the maximal degree of polynomials appearing in the single-variable-analytic block-triangular system.
	+ Integer: An exact number. The smaller the weight of the variable, the higher the degree it can have in the polynomial ansatzes.

- "IntegralWeight": a list with the same length as "VariableGroup", where each element can be "uniform" or "dimension":
	+ "uniform": All variables in the same group have a weight of 0.
	+ "dimension":  The weights of integrals equal their normalized mass dimension.

- "CutIncrement": a list of integers. For multiple variable groups, the sum of "CutIncrement" and the lower degree bound for each "VariableGroup" serves as the upper degree bound for all except the last one variable group. If "CutIncrement" is an integer, it represents {c,c,...}. 

- "DatanamePrefix": directory name of the numeric IBP dataset.

- "Jobname": directory name of the block-triangular form.

## BLReduce

- "DivideLevel": "BLReduce" partitions target integrals into several sub-families. "DivideLevel" is an integer that determines the extent to which the target integrals are split.
	+ Infinity: complete decomposition.
	+ 0: don't split sub-families;
	+ 'n'(positive integer), sub-sectors with a number of propagators greater than or equal to the number of propagators in the top-sector minus 'n' will be split, while sub-sectors with 'n' fewer propagators than the top-sector will be combined in a single sub-family. 
**Infinity** by default.

- "JoinFamilyQ": if this option is set to True, the program will merge the trimmed IBP systems of all sub-families and then trim it again and solve it. Otherwise, the program will conduct reduction within sub families separately and merge results afterward. **False** by default.

- "GenerateScheme": a function that operates on FIs and return a list of FIs among which the block-triangular form is searched. This function also defines sub-families as demonstrated in "DivideLevel". **BLGenerateScheme** by default.

- "BladeMode": specify the reduction mode:
	+  None: do reduction without block-triangular form.
	+  Full: search the full-analytic block-triangular form and use the block-triangular form to compute probes for functional reconstruction.
	+  Automatic: adopt the adaptive-search strategy to find the optimal linear system for the reduction (IBP system, semi-analytic block-triangular form or full-analytic block-triangular form).	
**Automatic** by default.

- "ReadCacheQ": whether to resume a previous reduction. **True** by default.

- "DeleteDirectory": whether to delete the cache directory after the reduction. **False** by default.

- "SpanningReduce":  whether to apply the spanning-sector reduction method. **False** by default.

- "ManualParallelize": if both "SpanningReduce" and "ManualParallelize" are set to True, the program will generate the required files for reducing each sapnning-sector for the first time. Users should manually execute these tasks, such as distributing them to different machines. Afterwards, running BLReduce again will enable the program to merge the results and return the complete reduction result. **False** by default.

- "ZerofySolvedMasters": if both "SpanningReduce" and "ZerofySolvedMasters" are set to Ture, the program will set those master integrals whose reduction coefficients have been computed in previous spanning-sectors to zero. **False** by default.

## BLDifferentialEquation

This function inherits all options of BLReduce since the derivatives of master integrals are reduced by BLReduce. BLDifferentialEquation has two more options than BLReduce:

- "PreferredMI": Although user can provide preferred master integrals for constructing differential equations, the program will utilize maximal-cut master integrals as candidates for differential equations. Possible choices are:
	+ Automatic: use an "IntegralOrdering" that is more likely to give master integrals that has similar structure with user-preferred master integrals. If no preferred is input, use the current setting of "IntegralOrdering".
	+ "Rank": give maximal-cut masters whose dots equal to zero (set "IntegralOrdering" to 1 locally);
	+ "Dot": give maximal-cut masters whose rank equal to zero(set "IntegralOrdering" to 2 locally);
	+ "MixedRank": similar to "Rank", but "Rank"+"Dot" has higher priority (set "IntegralOrdering" to 3 locally);
	+ "MixedDot": similar to "Dot", but "Rank"+"Dot" has higher priority (set "IntegralOrdering" to 4 locally);
	+ "None": only use the user-preferred master integrals (demand that the user-preferred master integrals constitute a complete set of master integrals.
	**Automatic** by default.

- "RefineSchemeQ": whether to utilize a tailed scheme inspired by Lorentz Covariant identities to generate differential equations. Specifically, the program applies the integral extension to component FIs in derivatives with a rank no greater than the maximum rank of the master integrals, resulting in fewer integrals in the block and speeding up the search. **True** by default.
