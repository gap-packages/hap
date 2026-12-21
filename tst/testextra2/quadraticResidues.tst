gap> START_TEST("HAP library");
gap> OQ:=RingOfIntegers(QuadraticNumberField(-7));;
gap> gens:=GeneratorsOfGroup(SL2QuadraticIntegers(-7));;

# 3 is inert, so the quotient is SL(2,9)
gap> one:=One(OQ mod QuadraticIdeal(OQ,[3]));;
gap> G:=Group(gens*one);; SetIsFinite(G,true);
gap> Size(Image(IsomorphismPermGroup(G)));
720
gap> gens*one=one*gens;
true

# reduction is a ring homomorphism, and agrees with that of cyclotomics
gap> one:=One(OQ mod QuadraticIdeal(OQ,5+2*Sqrt(-7)));;
gap> w:=QuadraticNumber(1/2,1/2,-7);;
gap> w*one=(1+Sqrt(-7))/2*one;
true
gap> (w*one)^2=w^2*one;
true
gap> STOP_TEST( "tst.tst", 1000 );
