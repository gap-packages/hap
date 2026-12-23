gap> START_TEST("HAP library");
gap> dir:=DirectoryTemporary();;
gap> roundtrip:=function(Y,name)
> local file;
> file:=Filename(dir,name);
> HAPPrintTo(file,Y);
> return HAPRead(file);
> end;;

# A sphere and a circle. Reading the second must not change the first.
gap> A:=List([1..3],i->List([1..3],j->[1,1,1]));; A[2][2][2]:=0;;
gap> T:=RegularCWComplex(PureCubicalComplex(A));;
gap> S:=RegularCWComplex(PureCubicalComplex([[1,1,1],[1,0,1],[1,1,1]]));;
gap> CriticalCells(S);;
gap> T2:=roundtrip(T,"sphere.txt");;
gap> S2:=roundtrip(S,"circle.txt");;
gap> [T2,S2];
[ Regular CW-complex of dimension 3
    , Regular CW-complex of dimension 2
     ]
gap> cells:=Y->List([0..Dimension(Y)+1],Y!.nrCells);;
gap> [cells(T2)=cells(T), cells(S2)=cells(S)];
[ true, true ]
gap> ForAll(["boundaries","coboundaries","orientation","vectorField",
>   "inverseVectorField","criticalCells","properties"],
>   c->T2!.(c)=T!.(c) and S2!.(c)=S!.(c));
true
gap> [List([0..3],n->Homology(T2,n)), List([0..2],n->Homology(S2,n))];
[ [ [ 0 ], [  ], [ 0 ], [  ] ], [ [ 0 ], [ 0 ], [  ] ] ]
gap> STOP_TEST( "tst.tst", 1000 );
