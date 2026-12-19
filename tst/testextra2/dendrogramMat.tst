gap> START_TEST("HAP library");
gap> A:=n->List([1..n],i->List([1..n],j->AbsInt(i-j)));;
gap> DendrogramMat(A(7),1,1);
[ [ 1, 1, 1, 1, 1, 1, 1 ], [ 1 ] ]
gap> DendrogramMat(A(3),1,1);
[ [ 1, 1, 1 ], [ 1 ] ]
gap> STOP_TEST( "tst.tst", 1000 );
