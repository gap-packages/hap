gap> START_TEST("HAP library");
gap> homology:=function(arg)
> local C;
> C:=TensorWithIntegers(CallFuncList(ResolutionNilpotentGroup,arg));
> return List([1..arg[2]-1],n->Homology(C,n));
> end;;

# infinite centre and infinite central quotient
gap> H:=HeisenbergPcpGroup(1);;
gap> homology(H,4,"TestFiniteness");
[ [ 0, 0 ], [ 0, 0 ], [ 0 ] ]

# infinite centre and finite central quotient
gap> G:=DirectProduct(PcGroupToPcpGroup(DihedralGroup(8)),AbelianPcpGroup([0]));;
gap> homology(G,4,"TestFiniteness")=homology(G,4);
true

# finite groups
gap> homology(DihedralGroup(16),4,"TestFiniteness");
[ [ 2, 2 ], [ 2 ], [ 2, 2, 8 ] ]
gap> ForAll(AllSmallGroups(16,IsAbelian,false),
>   G->homology(G,3,"TestFiniteness")=homology(G,3));
true
gap> STOP_TEST( "tst.tst", 1000 );
