gap> START_TEST("HAP library");
gap> K:=PureCubicalKnot(3,1);;
gap> AlexanderPolynomial(K);
x_1^2-x_1+1
gap> AlexanderPolynomial(PureCubicalComplex(K!.binaryArray));
x_1^2-x_1+1
gap> AlexanderPolynomial(PurePermutahedralKnot(3,1));
x_1^2-x_1+1
gap> STOP_TEST( "tst.tst", 1000 );
