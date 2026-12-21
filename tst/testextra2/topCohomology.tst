gap> START_TEST("HAP library");

# A finite complex of type resolution has cohomology in its top degree.
gap> L:=[[1,4,5],[2,6,3]];; M:=[[3,4,5],[6,1,2]];;
gap> N:=[[2,3,5],[6,4,1]];; P:=[[1,2,5],[6,3,4]];;
gap> Y:=PoincareOctahedronCWComplex(L,M,N,P);;
gap> R:=EquivariantCWComplexToResolution(UniversalCover(Y));;
gap> D:=HomToIntegers(R);;
gap> List([0..3],n->Cohomology(D,n));
[ [ 0 ], [  ], [ 3 ], [ 0 ] ]
gap> STOP_TEST( "tst.tst", 1000 );
