gap> START_TEST("HAP library");

# For each arrow of a chain of subgroups: the dimensions of the source, the
# range and the image in mod p homology
gap> dims:=function(L,arg...)
> local maps,D;
> maps:=List([2..Length(L)],i->GroupHomomorphismByFunction(L[i-1],L[i],x->x));
> D:=HomomorphismChainToCommutativeDiagram(maps);
> D:=CallFuncList(GroupHomologyOfCommutativeDiagram,Concatenation([D],arg));
> return List(D!.arrows,x->
>   [Dimension(Source(x[1])),Dimension(Range(x[1])),Dimension(Image(x[1]))]);
> end;;

# Groups that are not p-groups. The Sylow 2-subgroup has order 8, so the last
# map is onto for p=2, and the subgroup of order 3 is a Sylow subgroup.
gap> S4:=SymmetricGroup(4);;
gap> L:=[Group((1,2)),SymmetricGroup(3),S4];;
gap> List([1..3],n->dims(L,n,2));
[ [ [ 1, 1, 1 ], [ 1, 1, 1 ] ], [ [ 1, 1, 1 ], [ 1, 2, 1 ] ], 
  [ [ 1, 1, 1 ], [ 1, 3, 1 ] ] ]
gap> dims([SylowSubgroup(S4,2),S4],3,2);
[ [ 4, 3, 3 ] ]
gap> List([1..4],n->dims([AlternatingGroup(3),SymmetricGroup(3)],n,3));
[ [ [ 1, 0, 0 ] ], [ [ 1, 0, 0 ] ], [ [ 1, 1, 1 ] ], [ [ 1, 1, 1 ] ] ]

# p-groups for another prime have no mod 2 homology
gap> C9:=Group((1,2,3,4,5,6,7,8,9));;
gap> C3:=Subgroup(C9,[C9.1^3]);;
gap> dims([C3,C9],2,2);
[ [ 0, 0, 0 ] ]

# p-groups, with p taken from the diagram if it is not given
gap> dims([C3,C9],2,3)=dims([C3,C9],2);
true
gap> List([1,2],n->dims([TrivialSubgroup(C9),C3,C9],n));
[ [ [ 0, 1, 0 ], [ 1, 1, 0 ] ], [ [ 0, 1, 0 ], [ 1, 1, 1 ] ] ]
gap> STOP_TEST( "tst.tst", 1000 );
