gap> START_TEST("HAP library");
gap> T:=A->List(Basis(A),x->List(Basis(A),y->Coefficients(Basis(A),x*y)));;
gap> for g in [[32,27],[27,3]] do
> R:=ResolutionPrimePowerGroup(SmallGroup(g),6);;
> Print(T(ModPCohomologyRing(R,"low"))=T(ModPCohomologyRing(R,"medium")),"\n");
> od;
true
true
gap> STOP_TEST( "tst.tst", 1000 );


