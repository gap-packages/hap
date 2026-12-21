gap> START_TEST("HAP library");
gap> XM:=CrossedModuleByNormalSubgroup(SymmetricGroup(4),AlternatingGroup(4));;
gap> C:=CatOneGroupByCrossedModule(XM);;
gap> f:=Objectify(HapCatOneGroupMorphism,rec(source:=C,target:=C,
>      mapping:=IdentityMapping(Source(C!.sourceMap))));;
gap> m:=CrossedModuleByCatOneGroup(f);;
gap> List([1,2],n->Size(Source(m!.mapping(n))));
[ 12, 24 ]
gap> ForAll([1,2],n->IsOne(m!.mapping(n)));
true
gap> R:=ResolutionFiniteGroup(SymmetricGroup(3),3);;
gap> HomToIntegers(R)!.boundary(-1,1);
[ 0 ]
gap> HomToIntegersModP(R,2)!.boundary(-1,1);
[ 0*Z(2) ]
gap> Y:=RegularCWComplex(ClosedSurface(1));;
gap> HAP_Hurewicz1Cycles(Y);; IsBound(Y!.Hurewicz1Cycles);
true
gap> Characteristic(QuadraticNumberField_NC(-5));
0
gap> STOP_TEST( "tst.tst", 1000 );
