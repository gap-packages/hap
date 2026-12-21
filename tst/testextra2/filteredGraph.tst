gap> START_TEST("HAP library");

# An edge shorter than m/t belongs to every term, also of the clique complex.
gap> D:=[[0,1,4],[1,0,4],[4,4,0]];;
gap> G:=SymmetricMatrixToFilteredGraph(D,2);;
gap> FiltrationTerm(G,1)!.incidenceMatrix;
[ [ 0, 1, 0 ], [ 1, 0, 0 ], [ 0, 0, 0 ] ]
gap> CliqueComplex(G,1)!.simplicesLst[2];
[ [ 1, 2 ], [ 1, 3 ], [ 2, 3 ] ]

# An edge longer than m belongs to no term.
gap> D:=[[0,1,9],[1,0,9],[9,9,0]];;
gap> G:=SymmetricMatrixToFilteredGraph(D,2,2);;
gap> FiltrationTerm(G,2)!.incidenceMatrix;
[ [ 0, 1, 0 ], [ 1, 0, 0 ], [ 0, 0, 0 ] ]
gap> CliqueComplex(G,1)!.simplicesLst[2];
[ [ 1, 2 ] ]
gap> STOP_TEST( "tst.tst", 1000 );
