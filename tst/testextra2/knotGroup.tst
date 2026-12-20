gap> START_TEST("HAP library");
gap> # a ring in which cubes meet only in an edge
gap> A:=List([-5..5],i->List([-5..5],j->Number([AbsInt(i)+AbsInt(j)],x->x=4)));;
gap> AbelianInvariants(KnotGroup(PureCubicalComplex([0*A,A,0*A])));
[ 0 ]
gap> # a ring in which two cubes meet only in a vertex
gap> A:=List([1..3],i->NullMat(4,2));;
gap> for x in [[2,1,1],[3,2,2],[3,3,2],[3,4,2],[2,4,2],[1,4,2],[1,4,1],[1,3,1],[1,2,1],[1,1,1]] do
> A[x[1]][x[2]][x[3]]:=1; od;
gap> AbelianInvariants(KnotGroup(PureCubicalComplex(A)));
[ 0 ]
gap> # a contractible complex with two gaps that meet only in a vertex
gap> AbelianInvariants(KnotGroup(PureCubicalComplex([[[0,1],[1,1]],[[1,1],[1,0]]])));
[  ]
gap> # a trefoil without the cubes at its corners
gap> A:=PureCubicalKnot(3,1)!.binaryArray;;
gap> K:=PureCubicalComplex([A[1],A[2]-A[3],A[3],A[4]-A[3],A[5]]);;
gap> AlexanderPolynomial(KnotGroup(K));
x_1^2-x_1+1
gap> STOP_TEST( "tst.tst", 1000 );
