gap> START_TEST("HAP library");
gap> S:=n->RegularCWComplex(Sphere(n));;
gap> spaces:=[RegularCWComplex(ComplexProjectiveSpace(2)),DirectProduct(S(1),S(3)),S(5)];;
gap> HAPRemoveVectorField(spaces[2]);;
gap> all:=Y->List([0..Dimension(Y)],n->Homology(Y,n));;

# These leave a vector field that is complete only in low dimensions.
gap> prepare:=[FundamentalGroup,
> Y->CocriticalCellsOfRegularCWComplex(Y,1),
> Y->CriticalCellsOfRegularCWComplex(Y,1),
> Y->[CocriticalCellsOfRegularCWComplex(Y,3),CocriticalCellsOfRegularCWComplex(Y,4)]];;
gap> for Y in spaces do
>      Print(all(Y),"\n");
>      for f in prepare do
>        HAPRemoveVectorField(Y); f(Y);
>        Print(all(Y)=List([0..Dimension(Y)],n->Homology(ChainComplex(Y),n))," ");
>        HAPRemoveVectorField(Y); f(Y);
>        Print(List([0..Dimension(Y)],n->Homology(ChainComplex(Y),n)),"\n");
>      od;
>    od;
[ [ 0 ], [  ], [ 0 ], [  ], [ 0 ] ]
true [ [ 0 ], [  ], [ 0 ], [  ], [ 0 ] ]
true [ [ 0 ], [  ], [ 0 ], [  ], [ 0 ] ]
true [ [ 0 ], [  ], [ 0 ], [  ], [ 0 ] ]
true [ [ 0 ], [  ], [ 0 ], [  ], [ 0 ] ]
[ [ 0 ], [ 0 ], [  ], [ 0 ], [ 0 ] ]
true [ [ 0 ], [ 0 ], [  ], [ 0 ], [ 0 ] ]
true [ [ 0 ], [ 0 ], [  ], [ 0 ], [ 0 ] ]
true [ [ 0 ], [ 0 ], [  ], [ 0 ], [ 0 ] ]
true [ [ 0 ], [ 0 ], [  ], [ 0 ], [ 0 ] ]
[ [ 0 ], [  ], [  ], [  ], [  ], [ 0 ] ]
true [ [ 0 ], [  ], [  ], [  ], [  ], [ 0 ] ]
true [ [ 0 ], [  ], [  ], [  ], [  ], [ 0 ] ]
true [ [ 0 ], [  ], [  ], [  ], [  ], [ 0 ] ]
true [ [ 0 ], [  ], [  ], [  ], [  ], [ 0 ] ]

# Homology must extend the vector field, since the group still refers to it.
gap> Y:=spaces[2];; HAPRemoveVectorField(Y);;
gap> G:=FundamentalGroupWithPathReps(Y);;
gap> words:=List([1..Y!.nrCells(1)],G!.edgeToWord);;
gap> Homology(Y,4);
[ 0 ]
gap> words=List([1..Y!.nrCells(1)],G!.edgeToWord);
true

# These functions build a complex from the stored vector field themselves.
gap> Y:=DirectProduct(S(1),S(4));;
gap> HAPRemoveVectorField(Y);; FundamentalGroup(Y);;
gap> C:=Target(ChainComplexEquivalenceOfRegularCWComplex(Y)[1]);;
gap> List([0..5],n->Homology(C,n));
[ [ 0 ], [ 0 ], [  ], [  ], [ 0 ], [ 0 ] ]
gap> HAPRemoveVectorField(Y);; FundamentalGroup(Y);;
gap> Set([1..Y!.nrCells(5)],k->Sum(CriticalBoundaryCells(Y,5,k)));
[ 0 ]
gap> STOP_TEST( "tst.tst", 1000 );
