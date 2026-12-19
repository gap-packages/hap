gap> START_TEST("HAP library");

# A boundary may list a generator twice.
gap> B:=BarComplexOfMonoid(CyclicGroup(2),4);;
gap> C:=ContractedComplex(B,infinity);;
gap> List([0..3],n->Homology(C,n));
[ [ 0 ], [ 2 ], [  ], [ 2 ] ]

# The argument must stay as it is.
gap> T:=TensorWithIntegersSparse(ResolutionFiniteGroup(SmallGroup(12,3),5));;
gap> bnd:=List([1..4],n->List([1..T!.dimension(n)],k->StructuralCopy(T!.boundary(n,k))));;
gap> H:=List([1..4],n->Homology(T,n));
[ [ 3 ], [ 2 ], [ 6 ], [  ] ]
gap> C:=ContractedComplex(T,8);;
gap> List([1..4],n->Homology(C,n))=H;
true
gap> bnd=List([1..4],n->List([1..T!.dimension(n)],k->T!.boundary(n,k)));
true
gap> STOP_TEST( "tst.tst", 1000 );
