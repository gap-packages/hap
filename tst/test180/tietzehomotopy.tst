gap> START_TEST("HAP library");
gap> #Tests that dh+hd=1 for the contracting homotopy h on a reduced resolution.
gap> #Group elements are compared, not their positions in the list elts.
gap> Pos:=function(R,g) local p;
> p:=Position(R!.elts,g);
> if p=fail then Add(R!.elts,g); p:=Length(R!.elts); fi;
> return p; end;;
gap> Bnd:=function(R,n,w)
> return Concatenation(List(w,x->List(R!.boundary(n,AbsInt(x[1])),
> y->[SignInt(x[1])*y[1],Pos(R,R!.elts[x[2]]*R!.elts[y[2]])]))); end;;
gap> Htpy:=function(R,n,w)
> return Concatenation(List(w,x->R!.homotopy(n,x))); end;;
gap> IsGenerator:=function(R,w,i,g) local v,s;
> v:=List(w,x->[AbsInt(x[1]),R!.elts[x[2]],SignInt(x[1])]);
> s:=function(a,h) return Sum(Filtered(v,x->x[1]=a and x[2]=h),x->x[3]); end;
> return s(i,g)=1 and
> ForAll(v,x->(x[1]=i and x[2]=g) or s(x[1],x[2])=0); end;;
gap> IsContraction:=function(R,L)
> return ForAll([1..Length(R)-2],n->ForAll([1..R!.dimension(n)],i->
> ForAll(L,g->IsGenerator(R,Concatenation(
> Bnd(R,n+1,Htpy(R,n,[[i,Pos(R,g)]])),
> Htpy(R,n-1,Bnd(R,n,[[i,Pos(R,g)]]))),i,g)))); end;;
gap> Check:=function(R) local S,L;
> L:=GeneratorsOfGroup(R!.group);
> L:=Concatenation([One(R!.group)],L,List(L,x->x^2*L[1]));
> S:=TietzeReducedResolution(R);
> return [Sum([0..Length(S)],S!.dimension)<Sum([0..Length(R)],R!.dimension),
> IsContraction(S,L)]; end;;
gap> Check(ResolutionFiniteGroup(AlternatingGroup(4),5));
[ true, true ]
gap> Check(ResolutionNilpotentGroup(HeisenbergPcpGroup(1),4));
[ true, true ]
gap> G:=Image(IsomorphismPcpGroup(SpaceGroup(3,9)));;
gap> Check(ResolutionAlmostCrystalGroup(G,4));
[ true, true ]
gap> STOP_TEST( "tst.tst", 1000 );
