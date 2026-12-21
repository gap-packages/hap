gap> START_TEST("HAP library");

# Right multiplications by u and v on F_2[D_8]: g(f(e)) = u*(v*e).
gap> G:=DihedralGroup(8);; M:=GroupAlgebraAsFpGModule(G);;
gap> e:=GeneratorsOfFpGModule(M);;
gap> u:=G.1;; v:=G.2;; u*v=v*u;
false
gap> f:=FpGModuleHomomorphism(M,M,M!.action(u,e));;
gap> g:=FpGModuleHomomorphism(M,M,M!.action(v,e));;
gap> h:=Compose(g,f);;
gap> IsHapFPGModuleHomomorphism(h);
true
gap> [Source(h)=M, Target(h)=M];
[ true, true ]
gap> h!.matrix=M!.action(u,M!.action(v,e));
true
gap> h!.matrix=M!.action(v,M!.action(u,e));
false

# Through the non-free submodule K spanned by the norm element of F_2[C_2].
gap> C:=CyclicGroup(2);; A:=GroupAlgebraAsFpGModule(C);;
gap> e:=GeneratorsOfFpGModule(A);;
gap> n:=e+A!.action(C.1,e);;
gap> K:=FpGModule(n,C);;
gap> p:=FpGModuleHomomorphism(A,K,n);;
gap> i:=FpGModuleHomomorphism(K,A,GeneratorsOfFpGModule(K));;
gap> Compose(i,p)!.matrix=n;
true
gap> IsZero(Compose(p,i)!.matrix);
true
gap> STOP_TEST( "tst.tst", 1000 );
