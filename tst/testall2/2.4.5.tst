#D
gap> START_TEST("HAP library");
gap> ReadPackage("HAP","tst/testall1/data245.txt");;
gap> G:=SymmetricMatrixToFilteredGraph(A,5,10);;
gap> K:=CliqueComplex(G,2);;
gap> P1:=PersistentBettiNumbers(K,1);
[ [ 0, 0, 0, 0, 0 ], [ 0, 2, 0, 0, 0 ], [ 0, 0, 5, 0, 0 ], [ 0, 0, 0, 13, 6 ],
  [ 0, 0, 0, 0, 16 ] ]
gap> #BarCodeCompactDisplay(P1);
gap> STOP_TEST( "tst.tst", 1000 );


