gap> START_TEST("HAP library");

# Above degree 2, the virtual cohomological dimension, the cohomology of the
# reduced p-torsion subcomplex is that of the group. The subcomplex is
# 1-dimensional, so the spectral sequence stops at E_2.
gap> F:=FreeGResolution(ContractibleGcomplex("SL(2,O-7)_a"),6);;
gap> direct:=p->List([3..5],k->Cohomology(HomToIntegersModP(F,p),k));;
gap> E2:=function(p)
> local P;
> P:=EquivariantSpectralSequencePage(ReduceTorsionSubcomplex("SL(2,O-7)_a",p),6);
> return List([3..5],k->P!.page(2,0,k)+P!.page(2,1,k-1));
> end;;
gap> direct(2); E2(2);
[ 2, 2, 2 ]
[ 2, 2, 2 ]
gap> direct(3); E2(3);
[ 2, 1, 0 ]
[ 2, 1, 0 ]

# E_1 and d_1 for a triangle of cells with stabilizers of order 4 and 12
gap> P:=EquivariantSpectralSequencePage(ReduceTorsionSubcomplex("SL(2,O-7)_a",2),3);
Equivariant Spectral Sequence for the group SL(2,O-7)_a
gap> [P!.page(1,0,0),P!.page(1,1,0),RankMat(P!.differential(1,0,0)[3])];
[ 3, 3, 2 ]
gap> P!.cohomology(2);

 Users please self-aware that this attribute only works correctly in those cas\
es whose d2 differentials are trivial 
2

# A name must say which prime the torsion subcomplex belongs to.
gap> EquivariantSpectralSequencePage("SL(2,O-2)",3);
Error, the name <C> must end in _ptorsion for a prime p
gap> EquivariantSpectralSequencePage("SL(2,O-2)_4torsion",3);
Error, the name <C> must end in _ptorsion for a prime p
gap> STOP_TEST( "tst.tst", 1000 );
