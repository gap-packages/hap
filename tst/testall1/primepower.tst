# Homology with coefficients in Z/qZ for a prime power q. SL(2,5) acts freely
# on the 3-sphere, so H_2(G,Z)=0, H_3(G,Z)=Z/120 and H_3(G,Z/qZ)=Z/gcd(120,q).
# Run this with -A too: autoloaded packages can hide unbound variables.
gap> START_TEST("HAP library");
gap> G:=SL(2,5);;
gap> GroupHomology(G,3,2);
[ 2 ]
gap> GroupHomology(G,3,4);
[ 4 ]
gap> GroupHomology(G,3,9);
[ 3 ]
gap> GroupHomology(G,3,49);
[  ]
gap> STOP_TEST( "tst.tst", 1000 );
