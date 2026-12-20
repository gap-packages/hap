gap> START_TEST("HAP library");
gap> known:=G->[HasIsFinite(G),IsFinite(G),HasIsIntegerMatrixGroup(G),IsIntegerMatrixGroup(G)];;
gap> G:=HAPCongruenceSubgroupGamma0_alt(2,6);;
gap> known(G);
[ true, false, true, true ]
gap> IndexNC(SL(2,Integers),G);
12
gap> G:=HAPCongruenceSubgroupGamma0(2,6);;
gap> known(G);
[ true, false, true, true ]
gap> IndexNC(SL(2,Integers),G);
12
gap> [[1,1],[6,7]] in G;
true
gap> [[1,1],[3,4]] in G;
false
gap> H:=HAPCongruenceSubgroupGamma0(3,2);;
gap> known(H);
[ true, false, true, true ]
gap> IndexNC(SL(3,Integers),H);
7
gap> K:=HAPIntersectionConjugatedCongruenceSubgroup(H,[[1,0,0],[0,1,0],[0,0,2]]);;
gap> known(K);
[ true, false, true, true ]
gap> IndexNC(SL(3,Integers),K);
42
gap> STOP_TEST( "tst.tst", 1000 );
