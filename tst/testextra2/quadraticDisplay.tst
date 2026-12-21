gap> START_TEST("HAP library");
gap> OQ:=RingOfIntegers(QuadraticNumberField(-5));;
gap> HAP_CongruenceSubgroupGamma0(QuadraticIdeal(OQ,2));
<group of 2x2 matrices in characteristic 0>
gap> Characteristic(QuadraticNumber(1,1,-5));
0

# class number 2, so there is one orbit of vertices with infinite stabilizer
gap> K:=BianchiGcomplex(-15);;
gap> Number([1..K!.dimension(0)],k->Order(K!.stabilizer(0,k))=infinity);
1

# GL(2,K) has elements of order 12 for K=Q(Sqrt(-3))
gap> w:=QuadraticNumber(1/2,1/2,-3);; z:=Zero(w);;
gap> Order(Group([[[z,w],[One(w),z]]]));
12
gap> Order(Group([[[One(w),w],[z,One(w)]]]));
infinity
gap> STOP_TEST( "tst.tst", 1000 );
