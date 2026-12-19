gap> START_TEST("HAP library");
gap> F:=FreeGroup(2);;
gap> R:=ResolutionAsphericalPresentation(F/[Comm(F.1,F.2)]);;
gap> List([0..2],n->Homology(TensorWithIntegers(R),n));
[ [ 0 ], [ 0, 0 ], [ 0 ] ]
gap> STOP_TEST( "tst.tst", 1000 );
