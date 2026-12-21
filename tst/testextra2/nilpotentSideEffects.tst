gap> START_TEST("HAP library");
gap> old:=[InfoLevel(InfoWarning),HAPconstant];;
gap> ResolutionNilpotentGroup(AbelianGroup([2,4]),3);;
gap> [InfoLevel(InfoWarning),HAPconstant]=old;
true
gap> ResolutionNilpotentGroup(AbelianPcpGroup([0,2]),3);;
gap> [InfoLevel(InfoWarning),HAPconstant]=old;
true
gap> ResolutionAbelianPcpGroup(AbelianPcpGroup([0,2]),3);;
gap> [InfoLevel(InfoWarning),HAPconstant]=old;
true
gap> ResolutionNilpotentGroup(DihedralGroup(16),3);;
gap> [InfoLevel(InfoWarning),HAPconstant]=old;
true
gap> STOP_TEST( "tst.tst", 1000 );
