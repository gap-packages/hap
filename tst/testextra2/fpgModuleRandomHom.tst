gap> START_TEST("HAP library");
gap> FG:=FpGModule(One(GF(2))*IdentityMat(8),DihedralGroup(8));;
gap> rad:=RadicalOfFpGModule(FG);;
gap> check:=function(M,N)
> local h;
> h:=RandomHomomorphismOfFpGModules(M,N);
> return Source(h)=M and Target(h)=N
> and Length(h!.matrix)=Length(GeneratorsOfFpGModule(M))
> and ForAll(h!.matrix,v->SolutionMat(N!.matrix,v)<>fail)
> and IsFpGModuleHomomorphismData(M,N,h!.matrix);
> end;;
gap> mods:=[FG,rad,MaximalSubmoduleOfFpGModule(FG),DirectSumOfFpGModules(rad,FG)];;
gap> ForAll(Cartesian(mods,mods),p->ForAll([1..5],i->check(p[1],p[2])));
true
gap> # A uniserial module of dimension 2 in (FG)^2, G of order 2: each
gap> # homomorphism from the trivial module has its image in the socle.
gap> one:=One(GF(2));; G:=CyclicGroup(2);;
gap> N:=FpGModule(one*[[1,1,1,0]],G);;
gap> T:=FpGModule(one*[[1,1]],G);;
gap> Set([1..50],i->RandomHomomorphismOfFpGModules(T,N)!.matrix)=one*[[[0,0,0,0]],[[0,0,1,1]]];
true
gap> STOP_TEST( "tst.tst", 1000 );
