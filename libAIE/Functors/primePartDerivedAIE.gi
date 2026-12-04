#(C) Graham Ellis, 2005-2006

#Nov 2026: Claude restructured for speed (same output). The restructure
#didn't seem to give a speedup. But the code is a bit tidier.
# Claude's changes:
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

#Dec 2026: Graham's changes:

#####################################################################
InstallGlobalFunction(PrimePartDerivedFunctor,
#function(G,R,F,n)
function(arg)
local
	G,R,F,n,bool,C,P, DCRS1, L,Y,GroupL, X, K, gensK, S, FS, f,fx, P1,
	HP, HK, HPK, HKhomHPK, HPKhomHP, HKhomHP,
	HKx,HPKx, HKxhomHPKx, HPKxhomHP, HKxhomHP, HKhomHKx, HKhomHP2,
	HPrels, x, i, prime, core, conjs, classes, inters, CentP,
	G1,epi,HPP,rho, eqmap, twisted, cache, InducedMap, HPhom;

G:=arg[1];
R:=arg[2];
F:=arg[3];
n:=arg[4];
if Length(arg)=5 then bool:=arg[5]; else bool:=true; fi;
C:=F(R);
twisted:="twist" in NamesOfComponents(C);
cache:=not twisted;   #With a twist the source of F(eqmap) may depend
                      #on the conjugator, so we don't reuse chain complexes.
if cache then C!.equivalence:=ChainComplexEquivalence(C); fi;
if twisted then rho:=C!.twist;
else rho:=function(x) return 1; end;
fi;

#####################################################################
#Homology in degree n of the chain map F(S)-->F(R) induced by phi.
InducedMap:=function(S,FS,phi,conj)
local eq, cm;
eq:=EquivariantChainMap(S,R,phi);
eq!.conjugator:=conj;
cm:=F(eq);
if cache then cm!.source:=FS; cm!.target:=C; fi;
return Homology(cm,n);  #Homology here takes 95% of the time
end;
#####################################################################

P:=Group(SmallGeneratingSet(R!.group));
HPhom:=InducedMap(R,C,GroupHomomorphismByFunction(P,P,x->x),Identity(P));
HP:=Source(HPhom);
HPrels:=[Identity(HP)];
if Length(AbelianInvariants(HP))=0 then return []; fi;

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
gensK:=ReduceGenerators(GeneratorsOfGroup(K),K);
if not Length(gensK)=0 then

if Size(K)=Size(P) then
  S:=R;           #K=P, so R already resolves K
else
  G1:=Group(gensK);
#G1:=MyPcgs(Group(gensK),6);
  if bool then 
    S:=AnickResolutionOfSylow(G1,prime,n+1);
  else
    S:=ResolutionAnick(G1,n+1);
  fi;
  S!.group:=Group(SmallGeneratingSet(S!.group));
fi;

if cache then
  if IsIdenticalObj(S,R) then FS:=C; 
  else FS:=F(S); FS!.equivalence:=ChainComplexEquivalence(FS);
  fi;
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
