gap> START_TEST("HAP library");

# An annulus as a cubical, pure cubical and pure permutahedral complex.
gap> A:=[[1,1,1],[1,0,1],[1,1,1]];;
gap> P:=PureCubicalComplex(A);;
gap> K:=PureCubicalComplexToCubicalComplex(P);;
gap> Q:=PurePermutahedralComplex(A);;
gap> Homology(K,1);
[ 0 ]
gap> Homology(K);
[ [ 0 ], [ 0 ], [  ] ]
gap> Bettinumbers(K,1);
1
gap> Bettinumbers(K);
[ 1, 1, 0 ]
gap> Cohomology(CochainComplex(K),1);
[ 0 ]
gap> Cohomology(K,1);
[ 0 ]
gap> Cohomology(P,1);
[ 0 ]
gap> Cohomology(Q,1);
[ 0 ]

# A circle as a simplicial complex and as a chain complex.
gap> T:=SimplicialComplex([[1,2],[2,3],[1,3]]);;
gap> Bettinumbers(T,1);
1
gap> Bettinumbers(ChainComplex(T));
[ 1, 1 ]
gap> STOP_TEST( "tst.tst", 1000 );
