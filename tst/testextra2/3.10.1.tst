gap> START_TEST("HAP library");
gap> G:=SmallGroup(81,4);;
gap> A:=ModPSteenrodAlgebra(G,8);;
gap> List(ModPRingGenerators(A),x->IsZero(Bockstein(A,x)));
[ true, true, false, true, false ]
gap> STOP_TEST( "tst.tst", 1000 );
