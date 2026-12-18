# Declarations for equivariant G-complex simplification.
DeclareInfoClass("InfoWunden");
DeclareGlobalFunction("kStar");
DeclareGlobalFunction("ForgetG");
DeclareGlobalFunction("PreIsGBalanced");
DeclareGlobalFunction("IsGBalanced");
DeclareGlobalFunction("Stabstar");
DeclareGlobalFunction("EntireBoundary");
DeclareGlobalFunction("Cobound");
DeclareGlobalFunction("ShouldRemove");
DeclareGlobalFunction("JoinCells");
DeclareGlobalFunction("SimplifyLattice");
DeclareGlobalFunction("HomeomorphicToDisk");
DeclareGlobalFunction("Replace2");
DeclareGlobalFunction("ReduceGComplex");

# Bruhat--Tits buildings and finite-index restriction.
DeclareAttribute("BTBuildingLatticeBases", IsGroup);
DeclareAttribute("RestrictionCellStabilizerData", IsGroup);
DeclareGlobalFunction("BruhatTitsBuildingSL");
DeclareGlobalFunction("RestrictNonFreeResolution");

DeclareAttribute("NonFreeConjugationData", IsGroup);
DeclareGlobalFunction("ConjugateNonFreeResolution");

# Projective resolutions for SL(n,Z[1/p]).
DeclareAttribute("PerfectDualCoefficientDenominator",IsRing);
DeclareAttribute("PerfectDualSLnLocalizationPrime",IsGroup);
DeclareAttribute("PerfectDualFlagDivisors",IsGroup);
DeclareGlobalFunction("SLnZ1pExecutable");
DeclareGlobalFunction("SLnZ1pWriteChain");
DeclareGlobalFunction("PerfectDualTangentOrientations");
DeclareGlobalFunction("PerfectDualMatrixIndex");
DeclareGlobalFunction("SLnZ1pCycleLift");
DeclareGlobalFunction("PerfectDualPrimeToPart");
DeclareGlobalFunction("PerfectDualSLnStabilizerModels");
DeclareGlobalFunction("SLnZ1pProjectiveResolution");
DeclareGlobalFunction("PerfectDualPrimeToSixPart");
DeclareGlobalFunction("SL3Z1pProjectiveResolution");
