# The Bockstein of a chain complex C on H^n(C,Z/p). The order of its image is
# p^k, where k is the number of summands of H_n(C,Z) with p-part Z/p.
gap> START_TEST("HAP library");
gap> K:=SimplifiedComplex(RegularCWComplex(ClosedSurface(-2)));;
gap> C:=ChainComplex(DirectProduct(K,K));;
gap> Homology(C,1);
[ 2, 2, 0, 0 ]
gap> bk:=Bockstein(C,1,2);;
gap> Order(Kernel(bk));
4
gap> Order(Image(bk));
4
gap> C:=TensorWithIntegers(ResolutionFiniteGroup(CyclicGroup(3),4));;
gap> Order(Image(Bockstein(C,1,3)));
3
gap> C:=TensorWithIntegers(ResolutionFiniteGroup(CyclicGroup(9),4));;
gap> Order(Image(Bockstein(C,1,3)));
1
gap> STOP_TEST( "tst.tst", 1000 );
