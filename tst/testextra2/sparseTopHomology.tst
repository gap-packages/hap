gap> START_TEST("HAP library");
gap> C:=SparseChainComplex(RegularCWComplex(ComplexProjectiveSpace(2)));;
gap> List([0..4],n->Homology(C,n));
[ [ 0 ], [  ], [ 0 ], [  ], [ 0 ] ]
gap> STOP_TEST( "tst.tst", 1000 );
