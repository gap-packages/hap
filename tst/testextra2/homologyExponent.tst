gap> START_TEST("HAP library");

# A 3-manifold with fundamental group SL(2,3) and universal cover S^3.
gap> L:=[[1,4,5],[2,6,3]];; M:=[[3,4,5],[6,1,2]];;
gap> N:=[[2,3,5],[6,4,1]];; P:=[[1,2,5],[6,3,4]];;
gap> Y:=PoincareOctahedronCWComplex(L,M,N,P);;
gap> C:=ChainComplexOfUniversalCover(Y);;
gap> Size(C!.group);
24
gap> D:=TensorWithIntegers(C);;
gap> List([0..3],n->Homology(D,n));
[ [ 0 ], [ 3 ], [  ], [ 0 ] ]
gap> D:=TensorWithIntegersOverSubgroup(C,TrivialSubgroup(C!.group));;
gap> List([0..3],n->Homology(D,n));
[ [ 0 ], [  ], [  ], [ 0 ] ]
gap> U:=UniversalCover(Y);;
gap> Size(U!.group);
24
gap> D:=ChainComplexOfQuotient(U);;
gap> List([0..3],n->Homology(D,n));
[ [ 0 ], [ 3 ], [  ], [ 0 ] ]

# A dual complex is not exact in its top degree.
gap> R:=ResolutionFiniteGroup(SymmetricGroup(3),4);;
gap> K:=DualComplex(R);;
gap> D:=TensorWithIntegers(K);;
gap> List([0..3],n->Homology(D,n));
[ [ 0, 0, 0 ], [ 2 ], [  ], [ 0 ] ]
gap> D:=HomToIntegers(K);;
gap> List([0..3],n->Cohomology(D,n));
[ [ 0, 0, 0 ], [  ], [ 2 ], [ 0 ] ]

# Resolutions of finite groups still use the exponent.
gap> TensorWithIntegers(R)!.homologyExponent;
6
gap> HomToIntegers(R)!.homologyExponent;
6
gap> STOP_TEST( "tst.tst", 1000 );
