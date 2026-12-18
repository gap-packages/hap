gap> START_TEST("HAP library");
gap> G:=Image(IsomorphismPermGroup(SmallGroup(64,130)));;
gap> g:=GeneratorsOfGroup(G)[1];;
gap> f:=GroupHomomorphismByFunction(G,G,x->x^g);;
gap> R:=ResolutionFiniteGroup(G,7);;
gap> F:=EquivariantChainMap(R,R,f);;
gap> T:=TensorWithIntegers(F);;
gap> Homology(T,6);
[ f1, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11, f12, f13, f14, f15 ] -> 
[ f1, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11, f12, f13, f14, f15 ]
gap> T:=TensorWithIntegersModP(F,2);;
gap> Homology(T,6);
[ f1, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11, f12, f13, f14, f15, f16, f17, 
  f18, f19, f20, f21, f22, f23, f24, f25, f26, f27, f28 ] -> 
[ f1, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11, f12, f13, f14, f15, f16, f17, 
  f18, f19, f20, f21, f22, f23, f24, f25, f26, f27, f28 ]
gap> T:=TensorWithIntegersModQ(F,4);;
gap> Homology(T,6);
[ f1, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11, f12, f13, f14, f15, f16, f17, 
  f18, f19, f20, f21, f22, f23, f24, f25, f27, f28, f29 ] -> 
[ f1, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11, f12, f13, f14, f15, f16, f17, 
  f18, f19, f20, f21, f22, f23, f24, f25, f27, f28, f29 ]
gap> STOP_TEST( "tst.tst", 1000 );


