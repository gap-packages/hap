gap> START_TEST("HAP library");
gap> one:=One(GF(3));;
gap> M:=FpGModule(one*IdentityMat(3),CyclicGroup(3));;
gap> f:=FpGModuleHomomorphismNC(M,M,one*IdentityMat(3));;
gap> g:=FpGModuleHomomorphismNC(M,M,one*[[0,1,0],[0,0,1],[1,0,0]]);;
gap> (f+g)!.matrix=f!.matrix+g!.matrix;
true
gap> SumOp(f,g)!.matrix=f!.matrix+g!.matrix;
true
gap> STOP_TEST( "tst.tst", 1000 );
