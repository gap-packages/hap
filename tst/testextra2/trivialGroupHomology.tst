gap> START_TEST("HAP library");

# A resolution of the trivial group stores 1 as homology exponent.
gap> R:=ResolutionFiniteGroup(SymmetricGroup(3),4);;
gap> S:=ResolutionFiniteSubgroup(R,Group(()));;
gap> List([1..3],n->Homology(TensorWithIntegers(S),n));
[ [  ], [  ], [  ] ]
gap> List([1..3],n->Cohomology(HomToIntegers(S),n));
[ [  ], [  ], [  ] ]
gap> STOP_TEST( "tst.tst", 1000 );
