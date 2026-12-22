#(C) Graham Ellis, 2005-2006

#####################################################################
## December 2026 (libAIE version of lib/Functors/primePartDerivedvsgc.gi).
## Same algorithm and same answers as the lib version. Changes:
##  1. HP is the range of H_n of the identity chain map, so that it is
##     built by the same homology code as the ranges of the other chain
##     maps (under libAIE, HomologyAsFpGroup gave other generators).
##  2. For characteristic 0 (and no twist) each chain complex F(S) gets a
##     chain homotopy equivalence to a smaller complex (C!.equivalence),
##     which the libAIE integral homology uses.
##  3. The ascending chain: plain AscendingChain, without refineIndex:=10
##     (for W(E8) and p=2 or 7, the same chain in 0.1 s instead of 13 s;
##     for p=3 both give the same chain in about 13 s). Chains are cached.
##  4. The resolutions of the intersections are built for subgroups K of
##     P (K = sylQQ^gg) and cached, up to conjugation in P: the resolution
##     of K^h is that of K with its elements conjugated by h. For K = P
##     the resolution R itself is used (no longer changed in place: the
##     lib version reassigns R!.group and R!.elts when sylQQ <> P).
##  5. Conjugation maps are ConjugatorIsomorphisms; the transversals used
##     to move a subgroup down the chain are computed once per level.
#####################################################################

if not IsBound(HAP_VSGC_CHAINS) then
BindGlobal("HAP_VSGC_CHAINS",[]);
fi;

#####################################################################
InstallGlobalFunction(PrimePartDerivedFunctorViaSubgroupChain,
function(GG,R,F,n)
local
	G,C,P,P1, prime, AscChn, HP, HPrels, AddRels,
        DCRS, L, i, Cent, ord, x, charac, useEq, Equiv, Chain,
        RCs, Transversal, Descend, ResCache, ResOfSubgroup, Transport;

####################################
P:=R!.group;
prime:=PrimePGroup(P);
C:=F(R);
charac:=EvaluateProperty(C,"characteristic");
useEq:=charac=0 and not "twist" in NamesOfComponents(C);

#####################################################################
Equiv:=function(D)    # give the complex D a smaller equivalent complex
if useEq and not "equivalence" in NamesOfComponents(D) then
   D!.equivalence:=ChainComplexEquivalence(D);
fi;
end;
#####################################################################

#####################################################################
Chain:=function(G,P1)  # ascending chain from P1 to G, cached
local c, A;
for c in HAP_VSGC_CHAINS do
   if IsIdenticalObj(c[1],G) and c[2]=P1 then return c[3]; fi;
od;
A:=AscendingChain(G,P1);    # the lib version uses refineIndex:=10
Add(HAP_VSGC_CHAINS,[G,P1,A]);
if Length(HAP_VSGC_CHAINS)>20 then Remove(HAP_VSGC_CHAINS,1); fi;
return A;
end;
#####################################################################

if IsGroup(GG) then G:=GG;
P1:=Normalizer(G,P);
AscChn:=Chain(G,P1);
fi;
if IsList(GG) then G:=GG[Length(GG)];
AscChn:=GG;
P1:=Normalizer(G,P);
fi;

if charac=0 then
   Equiv(C);
   if Length(Homology(C,n))=0 then return []; fi;
   HP:=Range(Homology(F(EquivariantChainMap(R,R,
           ConjugatorIsomorphism(P,One(P)))),n));
else
   x:=HAP_ModularHomology("HomologyAsFpGroup",n);       #Modified December 2024
   HP:=x(F(R),n);
   HP:=HP.fpgroup;
fi;
if Length(AbelianInvariants(HP))=0 then return []; fi;
HPrels:=[Identity(HP)];

#####################################################################
## RCs[j]: inverses of a right transversal of N_{A[j+1]}(A[j]) in A[j+1]
RCs:=[];
Transversal:=function(j)
local Q0, Q1;
if not IsBound(RCs[j]) then
   Q0:=AscChn[j+1]; Q1:=AscChn[j];
   RCs[j]:=List(RightTransversal(Q0,Normalizer(Q0,Q1)),x->x^-1);
fi;
return RCs[j];
end;
#####################################################################

#####################################################################
## an element g with T^g in AscChn[1]=P, for T a subgroup of AscChn[k]
Descend:=function(T,k)
local gens, g, j, h, ok, y, found;
gens:=SmallGeneratingSet(T);
g:=One(G);
for j in [k-1,k-2..1] do
   found:=false;
   for h in Transversal(j) do
      ok:=true;
      for y in gens do
         if not (y^g)^h in AscChn[j] then ok:=false; break; fi;
      od;
      if ok then g:=g*h; found:=true; break; fi;
   od;
   if not found then
      Error("PrimePartDerivedFunctorViaSubgroupChain: no conjugate found");
   fi;
od;
return g;
end;
#####################################################################

#####################################################################
## the resolution S of a subgroup K of P transported to K^h
Transport:=function(S,K,h)
local T;
T:=Objectify(HapResolution,
       rec(dimension:=S!.dimension,
           boundary:=S!.boundary,
           homotopy:=S!.homotopy,
           elts:=List(S!.elts,x->x^h),
           group:=K,
           properties:=StructuralCopy(S!.properties)));
T!.tensorWithIntRec:=F(S);   # F(T) has the same boundaries as F(S)
return T;
end;
#####################################################################

#####################################################################
## a resolution of the subgroup K of P (cached up to conjugacy in P)
ResCache:=[];
ResOfSubgroup:=function(K)
local c, h, S;
if Size(K)=Size(P) then return R; fi;
for c in ResCache do
   if Size(c[1])=Size(K) then
      if c[1]=K then return c[2]; fi;
      h:=RepresentativeAction(P,c[1],K);
      if h<>fail then return Transport(c[2],K,h); fi;
   fi;
od;
S:=ResolutionAnick(K,n+1);
S!.group:=K;
Add(ResCache,[K,S]);
return S;
end;
#####################################################################


#########################################
AddRels:=function(chn,L)  #chn=[P = Q1 < <Q2 < ... < Qk=Q] is a chain of
                          #k subgroups in G with P=Syl_p(G)
local Q, QQ, sylQQ, k, gg, K, S, FS, hh, f, fx, imfx, Lhh, xx,
      HK, HPK, HKhomHPK, HPKhomHP, HKhomHP, HKx, HPKx, HKxhomHPKx,
      HPKxhomHP, HKxhomHP, HKhomHKx, HKhomHP2, y;
k:=Length(chn);
Q:=chn[k];
QQ:=Intersection(Q,Q^L);
sylQQ:=SylowSubgroup(QQ,prime);
if not Order(sylQQ)>1 then return; fi;

gg:=Descend(sylQQ,k);          # sylQQ^gg <= P
K:=sylQQ^gg;
S:=ResOfSubgroup(K);
FS:=F(S);
Equiv(FS);

hh:=Homology(FS,n);
if IsInt(hh) then hh:=List([1..hh],i->0); fi;
if not Length(hh)>0 then return; fi;

## the inclusion K --> P
f:=ConjugatorIsomorphism(K,One(G));
xx:=F(EquivariantChainMap(S,R,f));;
HKhomHPK:=Homology(xx,n);
HK:=Source(HKhomHPK);
HPK:=Range(HKhomHPK);
HPKhomHP:=GroupHomomorphismByImagesNC(HPK,HP,GeneratorsOfGroup(HPK),
                                                  GeneratorsOfGroup(HP));
HKhomHP:=GroupHomomorphismByFunction(HK,HP,x->
Image(HPKhomHP, Image(HKhomHPK,x) ) );

## the map K --> P, x -> x^(gg^-1*L^-1*hh), where hh moves
## sylQQ^(L^-1) (a subgroup of Q) into P
imfx:=sylQQ^(L^-1);
hh:=Descend(imfx,k);
Lhh:=gg^-1*L^-1*hh;
fx:=ConjugatorIsomorphism(K,Lhh);

xx:=F(EquivariantChainMap(S,R,fx));
HKxhomHPKx:=Homology(xx,n);
HKx:=Source(HKxhomHPKx);
HPKx:=Parent(Image(HKxhomHPKx));
HPKxhomHP:=GroupHomomorphismByImagesNC(HPKx,HP,GeneratorsOfGroup(HPKx),
                                                  GeneratorsOfGroup(HP));
HKxhomHP:=GroupHomomorphismByFunction(HKx,HP,x->
Image(HPKxhomHP, Image(HKxhomHPKx,x) ) );
HKhomHKx:=GroupHomomorphismByImagesNC(HK,HKx,GeneratorsOfGroup(HK),GeneratorsOfGroup(HKx));
HKhomHP2:=GroupHomomorphismByFunction(HK,HP,a->
Image(HKxhomHP, Image(HKhomHKx,a)));

for y in GeneratorsOfGroup(HK) do
Append(HPrels, [Image(HKhomHP,y)*Image(HKhomHP2,y)^-1]);
od;

end;
#############################################
#############################################

ord:=function(x,y) return Order(x)<Order(y); end;
if Order(P1)>Order(P) then
DCRS:=SmallGeneratingSet(P1);
   for L in DCRS do
   AddRels([P],L);
   od;
fi;
for i in [2..Length(AscChn)] do

DCRS:=List(DoubleCosetRepsAndSizes(AscChn[i],AscChn[i-1],AscChn[i-1]),
x->x[1]);
Cent:=Centralizer(AscChn[i],AscChn[i-1]);

Sort(DCRS,ord);
DCRS:=Filtered(DCRS,a->not a in Cent);

   for L in DCRS do
   AddRels(AscChn{[1..i-1]},L);
   od;
od;
#########################################

return AbelianInvariants(HP/NormalClosure(HP,Group(HPrels)));
end);
#####################################################################
