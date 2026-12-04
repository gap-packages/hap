#(C) Graham Ellis, 2005-2006
#Nov 2026: restructured for speed (same output). Changes:
# (1),(2) each intersection P meet P^x is computed once, and only for the x
#     that pass the (cheap) element-of-order-p sieve;
# (3) no sets of groups (AddSet sorted groups by their element lists);
# (4) ResolutionAnick is used for the subgroups K when available, and
#     R itself is used when K=P;
# (5) homology of F(S) and F(R) is computed once and reused by every
#     induced chain map (except for twisted functors, where the old route
#     is kept);
# (6) Swan: if P is abelian and the coefficients are untwisted, only the
#     generators of N_G(P) are needed (no double cosets).
# (7) Untwisted case: the inclusions H_n(K)->H_n(P) are computed once per
#     subgroup K and cached (SubData). When K'=X*K*X^-1 is already in the
#     cache (e.g. K'=K), the conjugate inclusion K->P, g->g^(X^-1), is
#     factored as K->K' (a chain map between resolutions of small groups)
#     followed by the cached inclusion K'->P. Otherwise the direct map
#     K->P is used, since building a resolution of a new K' costs more.
# (8) C=F(R) and each F(S) get a chain complex equivalence when
#     ChainComplexEquivalence is available (used by HomologyAsFpGroup).

#####################################################################
InstallGlobalFunction(PrimePartDerivedFunctor,
function(G,R,F,n)
local
	C,P, DCRS1, L,Y,GroupL, X, K, gensK, S, FS, f,fx, P1,
	HP, HK, HPK, HKhomHPK, HPKhomHP, HKhomHP,
	HKx,HPKx, HKxhomHPKx, HPKxhomHP, HKxhomHP, HKhomHKx, HKhomHP2,
	HPrels, x, i, prime, core, conjs, classes, inters, CentP,
	G1,epi,HPP,rho, eqmap, twisted, cache, InducedMap, HPhom,
	SubData, SubInfo, Equiv, e, ep, Kp, c, cm, HKhomHKp;

C:=F(R);
twisted:="twist" in NamesOfComponents(C);
cache:=not twisted;   #With a twist the source of F(eqmap) may depend
                      #on the conjugator, so we don't reuse chain complexes.
if twisted then rho:=C!.twist;
else rho:=function(x) return 1; end;
fi;

#####################################################################
#Attach a chain complex equivalence (if available) to an untwisted F(S).
Equiv:=function(D)
if cache and IsBoundGlobal("ChainComplexEquivalence") then
  D!.equivalence:=ValueGlobal("ChainComplexEquivalence")(D);
fi;
end;
#####################################################################
Equiv(C);

#####################################################################
#Homology in degree n of the chain map F(S)-->F(R) induced by phi.
InducedMap:=function(S,FS,phi,conj)
local eq, cm;
eq:=EquivariantChainMap(S,R,phi);
eq!.conjugator:=conj;
cm:=F(eq);
if cache then cm!.source:=FS; cm!.target:=C; fi;
return Homology(cm,n);
end;
#####################################################################

P:=Group(SmallGeneratingSet(R!.group));
HPhom:=InducedMap(R,C,GroupHomomorphismByFunction(P,P,x->x),Identity(P));
HP:=Source(HPhom);
HPrels:=[Identity(HP)];
if Length(AbelianInvariants(HP))=0 then return []; fi;

#####################################################################
#Untwisted case: data for a subgroup K' of P, computed once and cached.
#  rec(K, S, FS, triv, HK, toHP) with S a resolution of K', FS=F(S),
#  triv=true if H_n(K')=0, and toHP(a) the image in HP of a in HK=H_n(K').
SubData:=[];
SubInfo:=function(Kp)
local j, gens, S, FS, f, h, HK, HPK, HPKhomHP, d;
j:=PositionProperty(SubData,d->Size(d.K)=Size(Kp) and d.K=Kp);
if j<>fail then return SubData[j]; fi;
if Size(Kp)=Size(P) then
  S:=R; FS:=C;
else
  gens:=ReduceGenerators(GeneratorsOfGroup(Kp),Kp);
  G1:=Group(gens);
  if false IsBoundGlobal("ResolutionAnick") then
    S:=ValueGlobal("ResolutionAnick")(G1,n+1);
  else
    S:=ResolutionGenericGroup(G1,n+1);
  fi;
  S!.group:=Group(SmallGeneratingSet(S!.group));
  FS:=F(S); Equiv(FS);
fi;
d:=rec(K:=Kp, S:=S, FS:=FS, triv:=true);
if not (FS!.dimension(n)=0 or Homology(FS,n)=[]) then
  f:=GroupHomomorphismByFunction(Kp,P,x->x);
  h:=InducedMap(S,FS,f,Identity(S!.group));
  HK:=Source(h); HPK:=Range(h);
  HPKhomHP:=GroupHomomorphismByImagesNC(HPK,HP,GeneratorsOfGroup(HPK),
                                              GeneratorsOfGroup(HP));
  d.triv:=false; d.HK:=HK;
  d.toHP:=a->Image(HPKhomHP,Image(h,a));
fi;
Add(SubData,d);
return d;
end;
#####################################################################

P1:=Normalizer(G,P);
prime:=Factors(Order(P))[1];

if IsPrimeInt(Order(P)) or (cache and IsAbelian(P)) then
DCRS1:=[];   #Swan: N_G(P) controls fusion when P is abelian
else
DCRS1:=List(DoubleCosetRepsAndSizes(G,P1,P1),x->x[1]);
fi;

if Order(P1)>Order(P) then
Append(DCRS1,Filtered(ReduceGenerators(GeneratorsOfGroup(P1),P1),
x->not x in P));
fi;

#Group the x with |P meet P^x|>1 according to the subgroup P meet P^x.
conjs:=[];     #the distinct subgroups Y=P meet P^x
classes:=[];   #classes[i] = the x giving conjs[i]
inters:=[];    #inters[i][j] = the group P meet P^x for x=classes[i][j]
core:=Set(Filtered(AsList(P),y->Order(y)=prime));   #elements of order p
for x in DCRS1 do
#Cheap sieve: P meet P^x is nontrivial iff it contains an element of order p.
if ForAny(core,y->x*y*x^-1 in core) then
Y:=Intersection(P,P^x);
  i:=PositionProperty(conjs,Z->Size(Z)=Size(Y) and Z=Y);
  if i=fail then
    Add(conjs,Y); Add(classes,[x]); Add(inters,[Y]);
  else
    Add(classes[i],x); Add(inters[i],Y);
  fi;
fi;
od;

for i in [1..Length(classes)] do
L:=classes[i];
GroupL:=Group(L);
L:=ReduceGenerators(L,GroupL);
if Length(L)>0 then

K:=inters[i][Position(classes[i],L[1])];

if cache then
#####################################################################
#Untwisted: relations a = c_X(a) in HP, through K' = X*K*X^-1.
e:=SubInfo(K);
if not e.triv then
  for X in L do
    Kp:=K^(X^-1);                    #= X*K*X^-1, also a subgroup of P
    if PositionProperty(SubData,d->Size(d.K)=Size(Kp) and d.K=Kp)<>fail then
      #K' is already known: go through it (small groups only).
      ep:=SubInfo(Kp);
      c:=GroupHomomorphismByFunction(K,Kp,g->g^(X^-1));
      eqmap:=EquivariantChainMap(e.S,ep.S,c);
      cm:=F(eqmap);
      cm!.source:=e.FS; cm!.target:=ep.FS;
      HKhomHKp:=Homology(cm,n);      #H_n(K)->H_n(K')
      for x in GeneratorsOfGroup(e.HK) do
        Add(HPrels, e.toHP(x)*ep.toHP(Image(HKhomHKp,x))^-1);
      od;
    else
      #K' is new: building its resolution would cost more than the
      #direct map K->P, g->g^(X^-1).
      fx:=GroupHomomorphismByFunction(K,P,g->g^(X^-1));
      HKxhomHPKx:=InducedMap(e.S,e.FS,fx,X^-1);
      HPKx:=Parent(Range(HKxhomHPKx));
      HPKxhomHP:=GroupHomomorphismByImagesNC(HPKx,HP,GeneratorsOfGroup(HPKx),
                                                  GeneratorsOfGroup(HP));
      for x in GeneratorsOfGroup(e.HK) do
        Add(HPrels, e.toHP(x)*Image(HPKxhomHP,Image(HKxhomHPKx,x))^-1);
      od;
    fi;
  od;
fi;
#####################################################################
else

gensK:=ReduceGenerators(GeneratorsOfGroup(K),K);
if not Length(gensK)=0 then

if Size(K)=Size(P) then
  S:=R;           #K=P, so R already resolves K
else
  G1:=Group(gensK);
  if IsBoundGlobal("ResolutionAnick") then
    S:=ValueGlobal("ResolutionAnick")(G1,n+1);
  else
    S:=ResolutionGenericGroup(G1,n+1);
  fi;
  S!.group:=Group(SmallGeneratingSet(S!.group));
fi;

if cache then
  if IsIdenticalObj(S,R) then FS:=C; else FS:=F(S); fi;
  if Homology(FS,n)=[] then HKhomHPK:=fail;   #also avoids an NQ call
  else                                         #on a free group of rank 0
    f:=GroupHomomorphismByFunction(K,P,x->x);
    HKhomHPK:=InducedMap(S,FS,f,Identity(S!.group));
  fi;
else
  FS:=fail;
  if Homology(F(S),n)=[] then HKhomHPK:=fail;
  else
    f:=GroupHomomorphismByFunction(K,P,x->x);
    HKhomHPK:=InducedMap(S,FS,f,Identity(S!.group));
  fi;
fi;

if not HKhomHPK=fail then

HK:=Source(HKhomHPK);
HPK:=Range(HKhomHPK);
HPKhomHP:=GroupHomomorphismByImagesNC(HPK,HP,GeneratorsOfGroup(HPK),
                                                  GeneratorsOfGroup(HP));
HKhomHP:=GroupHomomorphismByFunction(HK,HP,x->
Image(HPKhomHP, Image(HKhomHPK,x) ) );

for X in L do
fx:=GroupHomomorphismByFunction(K,P,g->Image(f,g)^(X^-1));
HKxhomHPKx:=InducedMap(S,FS,fx,X^-1);
HKx:=Source(HKxhomHPKx);
HPKx:=Parent(Range(HKxhomHPKx));
HPKxhomHP:=GroupHomomorphismByImagesNC(HPKx,HP,GeneratorsOfGroup(HPKx),
                                                  GeneratorsOfGroup(HP));
HKxhomHP:=GroupHomomorphismByFunction(HKx,HP,x->
Image(HPKxhomHP, Image(HKxhomHPKx,x) )^rho(X) );
HKhomHKx:=GroupHomomorphismByImagesNC(HK,HKx,GeneratorsOfGroup(HK),GeneratorsOfGroup(HKx));
HKhomHP2:=GroupHomomorphismByFunction(HK,HP,a->
Image(HKxhomHP, Image(HKhomHKx,a)));

for x in GeneratorsOfGroup(HK) do
Add(HPrels, Image(HKhomHP,x)*Image(HKhomHP2,x)^-1);
od;

od;
fi;
fi;
fi;   #cache
fi;
od;

if IsPcpGroup(HP) or IsPcGroup(HP)  then
HPP:=HP/Group(SSortedList(HPrels));
else
epi:=EpimorphismNilpotentQuotient(HP,1);
HPP:=Range(epi)/Group(SSortedList(List(HPrels,x->Image(epi,x))));
fi;

return AbelianInvariants(HPP);
end);
#####################################################################
