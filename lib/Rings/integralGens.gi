#(C) Graham Ellis, 2005-2006

#####################################################################
InstallGlobalFunction(IntegralRingGenerators,
function(R,n)
local
		Gens, Cups, cupProd, CB, CohomologyBasis, InvCol,
		BasisP, BasisQ, SmithRecord,
		i, p, q, u, v, ln;

if n<0 then return []; fi;
if n=0 then return [[1]]; fi;

CB:=[];
CB[n]:=CR_CocyclesAndCoboundaries(R,n,true);
if Length(CB[n].torsionCoefficients)=0 then return []; fi;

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

for p in [1..(n-1)] do
q:=n-p;
ln:=Length(CB[p].torsionCoefficients);
BasisP:=CohomologyBasis(List([1..ln],i->1));
ln:=Length(CB[q].torsionCoefficients);
BasisQ:=CohomologyBasis(List([1..ln],i->1));

for u in BasisP do
for v in BasisQ do
Append(Cups,
[ IntegralCupProduct(R,u,v,p,q,CB[p],CB[q],CB[n]) ]);

od;
od;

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

return Gens;
end);
#####################################################################

IntegralCohomologyGenerators:=IntegralRingGenerators;
MakeReadOnlyGlobal("IntegralCohomologyGenerators");

