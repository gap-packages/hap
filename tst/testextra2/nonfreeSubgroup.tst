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
gap> STOP_TEST( "tst.tst", 1000 );
