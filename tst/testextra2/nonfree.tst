gap> START_TEST("HAP library");
gap> K:=ContractibleGcomplex("SL(2,Z)");;
gap> C:=TensorWithRationals(K);;
gap> List([0,1],n->Homology(C,n));
[ 1, 0 ]
gap> C:=HomToIntegers(K);;
Warning: returned chain complex omits 2-torsion summands.
gap> List([0,1],C!.dimension);
[ 1, 0 ]
gap> Cohomology(C,0);
[ 0 ]

# rank 2g+c-1 for genus g=3 and c=4 cusps
gap> KK:=NonFreeResolutionFiniteSubgroup(K,HAP_CongruenceSubgroupGamma0(39));;
gap> C:=TensorWithRationals(KK);;
gap> List([0,1],n->Homology(C,n));
[ 1, 9 ]

# two of the four cells have a stabilizer that reverses the orientation
gap> C:=TensorWithRationals(BianchiGcomplex(-2));;
gap> List([0..2],C!.dimension);
[ 1, 1, 0 ]
gap> List([0..2],n->Homology(C,n));
[ 1, 1, 0 ]

# the same group, from a complex that has rotation stabilizers
gap> C:=TensorWithRationals(ContractibleGcomplex("SL(2,O-2)"));;
gap> List([0..2],n->Homology(C,n));
[ 1, 1, 0 ]
gap> STOP_TEST( "tst.tst", 1000 );
