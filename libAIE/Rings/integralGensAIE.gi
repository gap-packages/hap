#(C) Graham Ellis, 2005-2006

#####################################################################
InstallGlobalFunction(IntegralRingGenerators,
function(R,n)
local
		Gens, Cups, CB, CohomologyBasis, InvCol, Cache,
		GensP, SmithRecord, CocyclesQ, uChainMap, M, row,
		i, p, q, u, v, x, ln;

if n<0 then return []; fi;
if n=0 then return [[1]]; fi;

CB:=[];
CB[n]:=CR_CocyclesAndCoboundaries(R,n,true);
if Length(CB[n].torsionCoefficients)=0 then return []; fi;

#Dec 2026: the generators are stored with the record for degree n, and so are
#discarded with it if R changes.
Cache:=R!.cocyclesCache[n];
if IsBound(Cache.generators) then return List(Cache.generators,ShallowCopy); fi;

#####################################################################
CohomologyBasis:=function(Torsion)
local i, v, Basis;
Basis:=[];
for i in [1..Length(Torsion)] do
v:=List([1..Length(Torsion)], j->0);
v[i]:=Torsion[i];
Append(Basis, [v]);
od;
return Basis;
end;
#####################################################################

#Dec 2026: coordinates are those of CB[n]. Cohomology(HomToIntegers(R),n) 
#now lists prime-power coefficients, which is a different basis.
Cups:=CohomologyBasis(CB[n].torsionCoefficients);

for p in [1..n-1] do
CB[p]:=CR_CocyclesAndCoboundaries(R,p,true);
od;

#Dec 2026: every product is a sum of products u.v with u a ring generator of 
#degree p<=n/2 and v a basis element of degree q=n-p. (Products of generators 
#span, and in each one a generator of least degree can be put first.) The 
#chain map R_n-->R_q depends only on u and q, so it is found once and stored 
#as an integer matrix M. The class of u.v is then that of M*(cocycle of v).
for p in [1..Int(n/2)] do
q:=n-p;
ln:=Length(CB[q].torsionCoefficients);
if ln>0 then
GensP:=IntegralRingGenerators(R,p);
CocyclesQ:=List(IdentityMat(ln),v->CB[q].classToCocycle(v));

for u in GensP do
uChainMap:=CR_ChainMapFromCocycle(R,CB[p].classToCocycle(u),p,q);
M:=[];
for i in [1..R!.dimension(n)] do
row:=ListWithIdenticalEntries(R!.dimension(q),0);
for x in uChainMap([[i,1]]) do
row[AbsInt(x[1])]:=row[AbsInt(x[1])]+SignInt(x[1]);
od;
M[i]:=row;
od;

for v in CocyclesQ do
Add(Cups, CB[n].cocycleToClass(M*v));
od;
od;
fi;

od;

SmithRecord:=SmithNormalFormIntegerMatTransforms(Cups);

#If rowtrans*Cups*coltrans=normal then x->x*coltrans maps Z^k/<Cups> to
#Z^k/<normal>, so the i-th generator is row i of coltrans^-1.
InvCol:=Inverse(SmithRecord.coltrans);

Gens:=[];
for i in [1..Length(CB[n].torsionCoefficients)] do
if not SmithRecord.normal[i][i]=1 then 
Add(Gens,ShallowCopy(InvCol[i])); fi;

od;

Cache.generators:=Gens;
return List(Gens,ShallowCopy);
end);
#####################################################################

IntegralCohomologyGenerators:=IntegralRingGenerators;
MakeReadOnlyGlobal("IntegralCohomologyGenerators");

