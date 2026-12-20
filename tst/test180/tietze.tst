gap> START_TEST("HAP library");
gap> G:=AlternatingGroup(5);;
gap> R:=ResolutionFiniteGroup(G,5);;
gap> H:=AlternatingGroup(4);;
gap> S:=ResolutionFiniteSubgroup(R,H);;
gap> T:=ContractedComplex(S);;
gap> f:=GroupHomomorphismByFunction(H,H,x->x);;
gap> F:=EquivariantChainMap(T,S,f);;
gap> n:=1;;Order(Kernel(Homology(TensorWithIntegers(F),n)))=1;
true
gap> n:=2;;Order(Kernel(Homology(TensorWithIntegers(F),n)))=1;
true
gap> n:=3;;Order(Kernel(Homology(TensorWithIntegers(F),n)))=1;
true
gap> n:=4;;Order(Kernel(Homology(TensorWithIntegers(F),n)))=1;
true
gap> F:=EquivariantChainMap(S,T,f);;
gap> n:=1;;Order(Kernel(Homology(TensorWithIntegers(F),n)))=1;
true
gap> n:=2;;Order(Kernel(Homology(TensorWithIntegers(F),n)))=1;
true
gap> n:=3;;Order(Kernel(Homology(TensorWithIntegers(F),n)))=1;
true
gap> n:=4;;Order(Kernel(Homology(TensorWithIntegers(F),n)))=1;
true
gap> STOP_TEST( "tst.tst", 1000 );
