gap> START_TEST("HAP library");
gap> M:=PureCubicalComplex([[1,1,1],[1,1,1],[1,1,1]]);;

# true: the filtration starts at the highest slice
gap> F:=MorseFiltration(M,1,3,true);;
gap> List(F,Size);
[ 3, 6, 9 ]
gap> F[1]!.binaryArray;
[ [ 0, 0, 1 ], [ 0, 0, 1 ], [ 0, 0, 1 ] ]

# false: the filtration starts at the lowest slice and ends with M
gap> F:=MorseFiltration(M,1,3,false);;
gap> List(F,Size);
[ 3, 6, 9 ]
gap> F[1]!.binaryArray;
[ [ 1, 0, 0 ], [ 1, 0, 0 ], [ 1, 0, 0 ] ]
gap> STOP_TEST( "tst.tst", 1000 );
