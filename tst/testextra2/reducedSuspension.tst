gap> START_TEST("HAP library");

# The reduced suspension of a circle is a 2-sphere.
gap> C:=ChainComplex(SimplicialComplex([[1,2],[2,3],[1,3]]));;
gap> S:=ReducedSuspendedChainComplex(C);;
gap> S!.dimension(0);
1
gap> List([0..2],n->Homology(S,n));
[ [  ], [  ], [ 0 ] ]

# The reduced suspension of two points is a circle.
gap> C:=ChainComplex(SimplicialComplex([[1],[2]]));;
gap> S:=ReducedSuspendedChainComplex(C);;
gap> List([0..1],n->Homology(S,n));
[ [  ], [ 0 ] ]
gap> STOP_TEST( "tst.tst", 1000 );
