gap> START_TEST("HAP library");
gap> G:=AlternatingGroup(5);;
gap> R:=ResolutionFiniteGroup(G,5);;
gap> H:=AlternatingGroup(4);;
gap> S:=ResolutionFiniteSubgroup(R,H);;
gap> T:=ContractedComplex(S);;
gap> f:=GroupHomomorphismByFunction(H,H,x->x);;
gap> F:=EquivariantChainMap(T,S,f);;
gap> n:=1;Kernel(Homology(TensorWithIntegers(F),n));
1
Group([  ])
gap> n:=2;Kernel(Homology(TensorWithIntegers(F),n));
2
Group([  ])
gap> n:=3;Kernel(Homology(TensorWithIntegers(F),n));
3
Group([  ])
gap> n:=4;Kernel(Homology(TensorWithIntegers(F),n));
4
Group([  ])
gap> F:=EquivariantChainMap(S,T,f);;
gap> n:=1;Kernel(Homology(TensorWithIntegers(F),n));
1
Group([  ])
gap> n:=2;Kernel(Homology(TensorWithIntegers(F),n));
2
Group([  ])
gap> n:=3;Kernel(Homology(TensorWithIntegers(F),n));
3
Group([  ])
gap> n:=4;Kernel(Homology(TensorWithIntegers(F),n));
4
Group([  ])
gap> STOP_TEST( "tst.tst", 1000 );
