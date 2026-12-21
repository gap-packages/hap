gap> START_TEST("HAP library");

# Integral homology (p=0) of the inclusion of a transposition into S_3.
gap> G:=SymmetricGroup(3);; H:=Group((1,2));;
gap> f:=GroupHomomorphismByImages(H,G,[(1,2)],[(1,2)]);;
gap> D:=HomomorphismChainToCommutativeDiagram([f]);;
gap> A:=GroupHomologyOfCommutativeDiagram(D,1,0)!.arrows[1][1];;
gap> [AbelianInvariants(Source(A)), AbelianInvariants(Range(A)), IsBijective(A)];
[ [ 2 ], [ 2 ], true ]
gap> A:=GroupHomologyOfCommutativeDiagram(D,3,0)!.arrows[1][1];;
gap> [AbelianInvariants(Source(A)), AbelianInvariants(Range(A)), IsInjective(A)];
[ [ 2 ], [ 2, 3 ], true ]

# Mod 2 homology still gives linear maps.
gap> A:=GroupHomologyOfCommutativeDiagram(D,3,2,ResolutionFiniteGroup)!.arrows[1][1];;
gap> [Dimension(Source(A)), Dimension(Range(A)), Dimension(Image(A))];
[ 1, 1, 1 ]
gap> STOP_TEST( "tst.tst", 1000 );
