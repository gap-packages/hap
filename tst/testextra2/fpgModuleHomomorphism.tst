gap> START_TEST("HAP library");
gap> FG:=FpGModule(One(GF(2))*IdentityMat(8),DihedralGroup(8));;
gap> M:=RadicalOfFpGModule(FG);;
gap> gens:=GeneratorsOfFpGModule(M);;
gap> IsFpGModuleHomomorphismData(M,M,gens);
true
gap> IsFpGModuleHomomorphismData(M,M,Reversed(gens));
false
gap> FpGModuleHomomorphism(M,M,gens)!.matrix=gens;
true
gap> IsFpGModuleHomomorphismData(FG,M,[gens[1]]);
true
gap> Length(FpGModuleDualBasis(M).basis);  # Hom(M,FG) has the dimension of M
7
gap> ForAll(FpGModuleDualBasis(M).basis,A->IsFpGModuleHomomorphismData(M,FG,A));
true
gap> Length(FpGModuleDualBasis(FG).basis);
8
gap> STOP_TEST( "tst.tst", 1000 );
