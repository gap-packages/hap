gap> START_TEST("HAP library");
gap> C:=ContractibleGcomplex("SL(2,Z)");;
gap> IsRigid(C);
false
gap> IsRigidOnRight(C);
false
gap> STOP_TEST( "tst.tst", 1000 );
