gap> START_TEST("HAP library");
gap> K:=PureCubicalKnot(3,1);;
gap> AlexanderPolynomial(K);
x_1^2-x_1+1
gap> AlexanderPolynomial(PureCubicalComplex(K!.binaryArray));
x_1^2-x_1+1
gap> AlexanderPolynomial(PurePermutahedralKnot(3,1));
x_1^2-x_1+1
gap> A:=K!.binaryArray;;  # a trefoil without the cubes at its corners
gap> AlexanderPolynomial(PureCubicalComplex([A[1],A[2]-A[3],A[3],A[4]-A[3],A[5]]));
x_1^2-x_1+1
gap> AlexanderPolynomial(PureCubicalComplex([[[1]]]));
The complex is not a knot.
fail
gap> STOP_TEST( "tst.tst", 1000 );
