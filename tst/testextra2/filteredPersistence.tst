gap> START_TEST("HAP library");
gap> G:=DihedralGroup(8);;
gap> R:=ResolutionSubnormalSeries([G,Centre(G)],4);;
gap> C:=FilteredTensorWithIntegers(R);;  # spanned by final segments
gap> PersistentBettiNumbers(C,1);
[ [ 0, 0, 0, 0, 0 ], [ 0, 2, 0, 0, 0 ], [ 0, 0, 0, 0, 0 ], [ 0, 0, 0, 0, 0 ], 
  [ 0, 0, 0, 0, 0 ] ]
gap> PersistentBettiNumbers(FilteredTensorWithIntegersModP(R,2),1);
[ [ 1, 1, 0, 0, 0 ], [ 0, 3, 2, 2, 2 ], [ 0, 0, 2, 2, 2 ], [ 0, 0, 0, 2, 2 ], 
  [ 0, 0, 0, 0, 2 ] ]
gap> ForAll([0..3],n->PersistentBettiNumbers(C,n,2)
>                    =PersistentHomologyOfFilteredChainComplex(C,n,2));
true
gap> R:=FreeGResolution(ContractibleGcomplex("SL(3,Z)"),4);;
gap> C:=FilteredTensorWithIntegers(R);;  # spanned by initial segments
gap> PersistentBettiNumbers(C,0);
[ [ 1, 1, 1, 1 ], [ 0, 1, 1, 1 ], [ 0, 0, 1, 1 ], [ 0, 0, 0, 1 ] ]
gap> ForAll([0..3],n->PersistentBettiNumbers(C,n,2)
>                    =PersistentHomologyOfFilteredChainComplex(C,n,2));
true
gap> STOP_TEST( "tst.tst", 1000 );
