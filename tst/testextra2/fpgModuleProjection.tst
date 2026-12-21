gap> START_TEST("HAP library");
gap> FG:=FpGModule(One(GF(2))*IdentityMat(8),DihedralGroup(8));;
gap> rad:=RadicalOfFpGModule(FG);;
gap> ProjectedFpGModule(FG,1)!.dimension;
8
gap> M:=DirectSumOfFpGModules(FG,rad);;
gap> List([1,2],k->ProjectedFpGModule(M,k)!.dimension);
[ 8, 7 ]
gap> # The diagonal copy of FG in FG+FG meets the second summand in 0.
gap> D:=FpGModule(List(FG!.matrix,v->Concatenation(v,v)),FG!.group);;
gap> List([1,2],k->ProjectedFpGModule(D,k)!.dimension);
[ 8, 0 ]
gap> STOP_TEST( "tst.tst", 1000 );
