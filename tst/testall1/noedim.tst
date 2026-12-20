# Integral (co)homology must not need the optional package EDIM, nor depend on
# whether it is loaded. The second half hides EDIM, so that this is also tested
# when it is loaded.
gap> START_TEST("HAP library");
gap> G:=AlternatingGroup(5);;
gap> R:=ResolutionFiniteGroup(SymmetricGroup(4),5);;
gap> C:=TensorWithIntegers(R);;
gap> D:=HomToIntegers(R);;
gap> results:=function()
> return [List([1..3],n->GroupHomology(G,n)), List([2..4],n->GroupCohomology(G,n)),
> List([1..4],n->Homology(C,n)), List([1..4],n->Cohomology(D,n))];
> end;;
gap> results();
[ [ [  ], [ 2 ], [ 2, 3, 5 ] ], [ [  ], [ 2 ], [ 2, 3, 5 ] ], 
  [ [ 2 ], [ 2 ], [ 2, 4, 3 ], [ 2 ] ], [ [  ], [ 2 ], [ 2 ], [ 2, 4, 3 ] ] ]
gap> edim:=IsBoundGlobal("HAP_PrimePartsInstalled");;
gap> if edim then
> MakeReadWriteGlobal("HAP_PrimePartsInstalled");
> UnbindGlobal("HAP_PrimePartsInstalled");
> fi;
gap> results();
[ [ [  ], [ 2 ], [ 2, 3, 5 ] ], [ [  ], [ 2 ], [ 2, 3, 5 ] ], 
  [ [ 2 ], [ 2 ], [ 2, 4, 3 ], [ 2 ] ], [ [  ], [ 2 ], [ 2 ], [ 2, 4, 3 ] ] ]
gap> if edim then BindGlobal("HAP_PrimePartsInstalled",true); fi;
gap> STOP_TEST( "tst.tst", 1000 );
