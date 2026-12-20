gap> START_TEST("HAP library");
gap> FG:=FpGModule(One(GF(2))*IdentityMat(8),DihedralGroup(8));;
gap> R:=ResolutionFpGModule(FG,3);;
gap> List([0..3],R!.dimension);
[ 1, 0, 0, 0 ]
gap> ForAll([1..8],g->R!.homotopy(0,[1,g])=[]);
true
gap> STOP_TEST( "tst.tst", 1000 );
