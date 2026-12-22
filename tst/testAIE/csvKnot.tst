gap> START_TEST("HAP library");
gap> file:=Filename(DirectoryTemporary(),"knot.csv");;
gap> PrintTo(file,"A,B,C\n0,0,0\n1,0,0.5\n1,1,0\n0,1.0,1/2\n");
gap> K:=ReadCSVfileAsPureCubicalKnot(file,[5,5,5]);
Reading chain containing 5 atoms.
Pure cubical complex of dimension 3.

gap> PrintTo(file,"A,B,C\n0.,0.,0.\n1.,0.,0.5\n1.,1.,0.\n0.,1.0,0.5\n");
gap> K!.binaryArray=ReadCSVfileAsPureCubicalKnot(file,[5,5,5])!.binaryArray;
Reading chain containing 5 atoms.
true
gap> STOP_TEST( "tst.tst", 1000 );
