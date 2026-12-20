gap> START_TEST("HAP: subgroups of non-free resolutions");

# S_3 acts on a triangle. The list of its elements is immutable.
gap> G:=SymmetricGroup(3);;
gap> elts:=Elements(G);;
gap> pos:=g->Position(elts,g);;
gap> stab:=[Group((2,3)),Group((1,2)),G];;
gap> bound:=[ [ [-1,pos(())], [1,pos((1,2))] ],
>            [ [1,pos(())], [1,pos((1,2,3))], [1,pos((1,3,2))] ] ];;
gap> R:=Objectify(HapNonFreeResolution,rec(group:=G, elts:=elts,
> dimension:=function(n) if n<=2 then return 1; fi; return 0; end,
> boundary:=function(n,k) return bound[n]; end,
> stabilizer:=function(n,k) return stab[n+1]; end,
> action:=function(n,k,g) if n=0 then return 1; fi;
>   return SignPerm(elts[g]); end,
> homotopy:=fail,
> properties:=[["length",2],["characteristic",0],["type","resolution"]]));;
gap> S:=RestrictNonFreeResolution(R,Group(()));;
gap> List([0..2],S!.dimension);
[ 3, 3, 1 ]
gap> mat:=function(n) return List([1..S!.dimension(n)],k->
> List([1..S!.dimension(n-1)],i->Sum(Filtered(S!.boundary(n,k),
> x->AbsInt(x[1])=i),x->SignInt(x[1])))); end;;
gap> mat(2)*mat(1);
[ [ 0, 0, 0 ] ]
gap> List([1,2],n->RankMat(mat(n)));
[ 2, 1 ]

# The Borel-Serre complex has several orbits of cells in a dimension, and
# edges whose stabilizer reverses them.
gap> R:=ContractibleGcomplex("BorelSerreSL2Z");;
gap> List([0..2],R!.dimension);
[ 2, 3, 1 ]
gap> G:=HAP_CongruenceSubgroupGamma0(5);;
gap> S:=NonFreeResolutionFiniteSubgroup(R,G);;
gap> List([0..2],S!.dimension);
[ 8, 16, 6 ]

# The sum of 1/|stabilizer| over the cells is multiplied by the index.
gap> mass:=function(C,n) return Sum([1..C!.dimension(n)],
> k->1/Order(C!.stabilizer(n,k))); end;;
gap> ForAll([0..2],n->mass(S,n)=6*mass(R,n));
true
gap> ForAll([0..2],n->ForAll([1..S!.dimension(n)],
> k->ForAll(S!.boundary(n,k),x->S!.elts[x[2]] in G)));
true

# Gamma_0(5) modulo -1 is the free product C2*C2*Z.
gap> Homology(TensorWithIntegers(FreeGResolution(S,2)),1);
[ 2, 4, 0 ]
gap> STOP_TEST( "tst.tst", 1000 );
