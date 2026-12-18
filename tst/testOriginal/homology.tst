gap> START_TEST("HAP library");
gap> G:=Image(IsomorphismPermGroup(SmallGroup(64,130)));;
gap> g:=GeneratorsOfGroup(G)[1];;
gap> f:=GroupHomomorphismByFunction(G,G,x->x^g);;
gap> R:=ResolutionFiniteGroup(G,4);;
gap> F:=EquivariantChainMap(R,R,f);;
gap> T:=TensorWithIntegers(F);;
gap> Homology(T,3);
[ g1, g2, g3, g4, g5, g6, g7, g8 ] -> [ g1, g2, g3, g4, g5, g6, g7, g8 ]
gap> T:=TensorWithIntegersModP(F,2);;
gap> Homology(T,3);
[ g1, g2, g3, g4, g5, g6, g7, g8, g9, g10 ] -> 
[ g1, g2, g3, g4, g5, g6, g7, g8, g9, g10 ]
gap> STOP_TEST( "tst.tst", 1000 );
