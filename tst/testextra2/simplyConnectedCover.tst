gap> START_TEST("HAP library");
gap> S:=RegularCWComplex(Sphere(2));;
gap> C:=ChainComplexOfUniversalCover(S);;
gap> List([0..2],C!.dimension);
[ 1, 0, 1 ]
gap> U:=UniversalCover(S);;
gap> Y:=EquivariantCWComplexToRegularCWComplex(U,U!.group);;
gap> List([0..2],n->Homology(Y,n));
[ [ 0 ], [  ], [ 0 ] ]

# The inclusion of the boundary of a 2-cell.
gap> edges:=S!.boundaries[3][1]{[2..S!.boundaries[3][1][1]+1]};;
gap> vertices:=Union(List(S!.boundaries[2]{edges},e->e{[2,3]}));;
gap> f:=FundamentalGroup(CWSubcomplexToRegularCWMap([S,[vertices,edges,[]]]));;
gap> AbelianInvariants(Source(f));
[ 0 ]
gap> Size(Image(f));
1
gap> STOP_TEST( "tst.tst", 1000 );
