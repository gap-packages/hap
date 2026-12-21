gap> START_TEST("HAP library");
gap> # Words of R as vectors, d of words, and words of vectors.
gap> vec:=function(R,k,w)
> local n,v,x,t;
> n:=Order(R!.group); v:=ListWithIdenticalEntries(n*R!.dimension(k),0);
> for x in w do t:=(AbsInt(x[1])-1)*n+x[2]; v[t]:=v[t]+SignInt(x[1]); od;
> return v*Z(EvaluateProperty(R,"characteristic"))^0;
> end;;
gap> bnd:=function(R,k,w)
> local MT; MT:=MultiplicationTable(R!.elts);
> return Concatenation(List(w,x->List(R!.boundary(k,AbsInt(x[1])),
> y->[SignInt(x[1])*y[1],MT[x[2]][y[2]]])));
> end;;
gap> word:=function(R,u)
> local n; n:=Order(R!.group);
> return Concatenation(List([1..Length(u)],t->ListWithIdenticalEntries(
> IntFFE(u[t]),[QuoInt(t-1,n)+1,RemInt(t-1,n)+1])));
> end;;
gap> # d h + h d = 1 on R_k, where h_{-1} is the section of M.
gap> IsHomotopy:=function(R,M,k)
> local h,i,g,w,x,u;
> h:=w->Concatenation(List(w,x->R!.homotopy(k-1,x)));
> for i in [1..R!.dimension(k)] do for g in [1..Order(R!.group)] do
> w:=[[i,g]];
> if k=0 then
> u:=M!.action(R!.elts[g],[GeneratorsOfFpGModule(M)[i]])[1];
> u:=FpGModuleSection(M,u);
> else
> u:=h(bnd(R,k,w));
> fi;
> x:=Concatenation(List(w,x->R!.homotopy(k,x)));
> if vec(R,k,bnd(R,k+1,x))+vec(R,k,u)<>vec(R,k,w) then return false; fi;
> od; od;
> return true;
> end;;
gap> # solutionMatBoundaryMatrices(k,w) solves d_k(u)=w.
gap> IsSolution:=function(R,k)
> local i,w,u;
> for i in [1..R!.dimension(k)] do
> w:=vec(R,k-1,bnd(R,k,[[i,2]]));
> u:=R!.solutionMatBoundaryMatrices(k,w);
> if vec(R,k-1,bnd(R,k,word(R,u)))<>w then return false; fi;
> od;
> return true;
> end;;
gap> check:=function(G)
> local p,M,R;
> p:=PrimePGroup(G);
> M:=RadicalOfFpGModule(FpGModule(Z(p)^0*IdentityMat(Order(G)),G));
> R:=ResolutionFpGModule(M,3);
> return [ForAll([0..2],k->IsHomotopy(R,M,k)),ForAll([1..3],k->IsSolution(R,k))];
> end;;
gap> List([QuaternionGroup(8),SmallGroup(9,2)],check);
[ [ true, true ], [ true, true ] ]
gap> STOP_TEST( "tst.tst", 1000 );
