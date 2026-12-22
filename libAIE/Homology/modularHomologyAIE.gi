#(C) Graham Ellis, 2005-2006

#####################################################################
#####################################################################
#####################################################################
InstallGlobalFunction(HAP_ModularHomology,
function(X,n)
local  
	FasterHomology_Obj,
	Homology_Obj,
	Homology_Arr,
	HomologyAsFpGroup, HomologyAsElementaryAbelian;

#####################################################################
#####################################################################
FasterHomology_Obj:=function(C,n)
local

        M1, M2,
        dim,
        rankM1, rankM2,
        Dimension, Boundary,
        BasisKerd1, BasisImaged2, Rels, Rank, RankM1, RankM2,
        LengthM1,LengthM2,
        prime, field,
        i;

prime:=EvaluateProperty(C,"characteristic");
if IsPrimeInt(prime) then field:=GF(prime); else field:=Rationals; fi;
Dimension:=C!.dimension;
Boundary:=C!.boundary;

if n <0 then return rec( rank:=0); fi;
if Dimension(n)=0 then return rec( rank:=0); fi;

########################
if n=0 then
#BasisKerd1:=IdentityMat(Dimension(n))*One(field);
M1:=[];
fi;

if n>0 then
M1:=[];
 if Dimension(n-1)=0 then BasisKerd1:=Basis(field^Dimension(n));
 else

 for i in [1..Dimension(n)] do
 M1[i]:=Boundary(n,i);
ConvertToVectorRep(M1[i]);
 od;
 M1:=MutableCopyMat(M1);
 ConvertToMatrixRep(M1);
# BasisKerd1:=NullspaceMatDestructive(M1);
 fi;
fi;
#######################


if Length(M1)=0 then RankM1:=0; else
RankM1:=RankMatDestructive(M1);
fi;
LengthM1:=Dimension(n);
M1:=0;

M2:=[];
for i in [1..Dimension(n+1)] do
M2[i]:=Boundary(n+1,i);
ConvertToVectorRep(M2[i]);
od;
if Length(M2)=0 then RankM2:=0; else
M2:=MutableCopyMat(M2);
ConvertToMatrixRep(M2);
RankM2:=RankMatDestructive(M2);fi;
M2:=0;

Rank:= LengthM1-RankM1 -RankM2;;

return rec( rank:=Rank);
end;
#####################################################################
#####################################################################


#####################################################################
#####################################################################
Homology_Obj:=function(C,n)
local

        M1, M2,
        dim,
        rankM1, rankM2,
        Dimension, Boundary,
        BasisKerd1, BasisImaged2, Rels, Rank,
        prime,field,
        i,k,tmp;

prime:=EvaluateProperty(C,"characteristic");
if IsPrimeInt(prime) then field:=GF(prime); else field:=Rationals; fi;
Dimension:=C!.dimension;
Boundary:=C!.boundary;

if n <0 then return false; fi;

########################
if n=0 then
BasisKerd1:=IdentityMat(Dimension(n))*One(field);
fi;

if n>0 then

M1:=[];

if Dimension(n-1)=0 then
  for i in [1..Dimension(n)] do
  M1[i]:=[Zero(field)];
  od;
else
  for i in [1..Dimension(n)] do
  M1[i]:=Boundary(n,i);
  od;
fi;
ConvertToMatrixRep(M1);
#BasisKerd1:=NullspaceMatDestructive(M1);
BasisKerd1:=NullspaceMat(M1);
M1:=0;

fi;
#######################

M2:=[];
tmp:=[];
k:=0;

 while k<Dimension(n+1) do
 M2:=[];
 for i in [k+1..Minimum(Dimension(n+1),k+100)] do
 M2[i-k]:=Boundary(n+1,i);
 od;

 k:=Minimum(Dimension(n+1),k+100);
 Append(tmp,BaseMat(M2));
 od;
 Add(tmp,[1..Dimension(n)]*Zero(field) );

BasisImaged2:=BaseMat(tmp); tmp:=0;
dim:=Length(BasisImaged2);

Rels:=[];
for i in [1..dim] do
        Rels[i]:=SolutionMat(BasisKerd1,BasisImaged2[i]);
od;

Rank:=Length(BasisKerd1) - dim;

return rec(
	   basisKerd1:=BasisKerd1,
	   rank:=Rank,
	   rels:=Rels);
end;
#####################################################################
#####################################################################


#####################################################################
#####################################################################
HomologyAsFpGroup:=function(C,n)
local
        F, H, FHhomH, Rels, Fgens, Frels, IHC, HhomC, ChomH,
        Vector2Word, BasisKerd1, rel, i, j, prime, FieldToInt, one,
        sem, z1,sol1,lngm , Hgens, FH, epim, FHgens;

IHC:=Homology_Obj(C,n);
BasisKerd1:=IHC.basisKerd1;
Rels:=IHC.rels;
prime:=EvaluateProperty(C,"characteristic");

F:=FreeGroup(Length(BasisKerd1));
Fgens:=GeneratorsOfGroup(F);
Frels:=[];

one:=Elements(GaloisField(prime))[2];
#####################################################################
FieldToInt:=function(x)
local
	i;
for i in [0..prime] do
if i*one=x then return i; fi;
od;

end;
#####################################################################

#####################################################################
Vector2Word:=function(rel)
local w,i;

w:=Identity(F);
for i in [1..Length(Fgens)] do
w:=w*Fgens[i]^FieldToInt(rel[i]);
od;

return w;

end;
#####################################################################

for rel in Rels do
Append(Frels,[Vector2Word(rel)]);
od;


for i in [1..Length(Fgens)] do
Append(Frels,[Fgens[i]^prime]);
for j in [i..Length(Fgens)] do
Append(Frels,[Fgens[i]*Fgens[j]*Fgens[i]^-1*Fgens[j]^-1]);
od;
od;

#H:=F/Frels;
#FhomH:=GroupHomomorphismByImagesNC(F,H,Fgens,GeneratorsOfGroup(H));
#Hgens:=GeneratorsOfGroup(H);

FH:=F/Frels;
FHgens:=GeneratorsOfGroup(FH);

FHhomH:=NqEpimorphismNilpotentQuotient(FH,1);

H:=Range(FHhomH);
Hgens:=GeneratorsOfGroup(H);

epim:=EpimorphismFromFreeGroup(FH);


#####################################################################
#HhomC:=function(w)
#return BasisKerd1[w];
#end;
#####################################################################
#####################################################################
HhomC:=function(w)
local ww,v,i,s;
ww:=PreImagesRepresentative(FHhomH,Hgens[w]);
ww:=PreImagesRepresentative(epim,ww);
v:=BasisKerd1[1]*0*one;
for i in [1..Length(BasisKerd1)] do
s:=ExponentSumWord(ww,PreImagesRepresentative(epim,FHgens[i]));
v:=v+s*BasisKerd1[i]*one;
od;
return v ;
end;
#####################################################################



    z1 := Zero(BasisKerd1[1][1]);
    sol1:=ListWithIdenticalEntries(Length(BasisKerd1),z1);
    lngm:=Length(BasisKerd1[1]);
    sem := SemiEchelonMatTransformation(StructuralCopy(BasisKerd1));

#####################################################################
ChomH:=function(v)
local w,i,xx, vno, z,x, row, ncols,sol,vec,solmat;

### w:=SolutionMat(BasisKerd1,v) mod expH;
ncols := Length(BasisKerd1[1]);
vec:=v;
    z := StructuralCopy(z1);
    sol := StructuralCopy(sol1);
    ConvertToVectorRepNC(sol);
    for i in [1..ncols] do
        vno := sem.heads[i];
        if vno <> 0 then
            x := vec[i];
            if x <> z then
                AddRowVector(vec, sem.vectors[vno], -x);
                AddRowVector(sol, sem.coeffs[vno], x);
            fi;
        fi;
    od;

#xx:=One(H);
#for i in [1..Length(sol)] do
#xx:=xx*Hgens[i]^FieldToInt(sol[i]);
#od;

xx:=Identity(H);
for i in [1..Length(FHgens)] do

xx:=xx*Image(FHhomH,FHgens[i])^FieldToInt(sol[i]);

od;


return xx;
end;
#####################################################################


return rec(
            fpgroup:=H,
	    h2c:=HhomC,
	    c2h:=ChomH );
end;
#####################################################################
#####################################################################



#####################################################################
#####################################################################
## HomologyAsElementaryAbelian(C,n)  (December 2026)
## H_n(C) for a chain complex C over GF(p), by linear algebra only (no fp
## groups, no nq), as an abelian pcp group with all relative orders p.
## K = ker d_n and B = im d_{n+1} in semi-echelon form. B lies in K, so the
## heads of B are heads of K; the rows of K whose heads are not heads of B
## are cycles representing a basis of H_n. Together with the rows of B they
## have distinct heads, so any cycle is sifted against them in one pass.
## Cached in C!.abModHom.
HomologyAsElementaryAbelian:=function(C,n)
local FG, Dq, HD, idx, prime, one, Dimension, Boundary, M1, M2, K, Bsem, Ksem,
      isBhead, cycles, H, Hgens, rows, isCycle, headRow, toElm, i, h;

if not "abModHom" in NamesOfComponents(C) then C!.abModHom:=[]; fi;
idx:=n+1;
if IsBound(C!.abModHom[idx]) then return C!.abModHom[idx]; fi;

## If C carries a chain homotopy equivalence [F,G] to a smaller complex D
## (C!.equivalence, e.g. from ChainComplexEquivalenceOfChainComplex), work
## in D: H_n(F) is an isomorphism with inverse H_n(G).
if "equivalence" in NamesOfComponents(C) and n>=0 then
   FG:=C!.equivalence; Dq:=FG[1]!.target;
   HD:=HomologyAsElementaryAbelian(Dq,n);
   C!.abModHom[idx]:=rec(group:=HD.group, cycles:=List(HD.cycles,z->FG[2]!.mapping(z,n)*One(GF(EvaluateProperty(C,"characteristic")))),   # G returns integers mod p
                         element:=z->HD.element(FG[1]!.mapping(z,n)));
   return C!.abModHom[idx];
fi;

prime:=EvaluateProperty(C,"characteristic");
if not IsPrimeInt(prime) then
   Error("HAP_ModularHomology of a chain map needs prime characteristic");
fi;
one:=One(GF(prime));
Dimension:=C!.dimension;
Boundary:=C!.boundary;

if n<0 or Dimension(n)=0 then
   H:=HAP_AbelianGroupForHomology([]);   # December 2026: pc group
   C!.abModHom[idx]:=rec(group:=H, cycles:=[], element:=z->One(H));
   return C!.abModHom[idx];
fi;

## kernel of d_n
if n=0 or Dimension(n-1)=0 then
   K:=IdentityMat(Dimension(n),GF(prime));
else
   M1:=List([1..Dimension(n)],i->ShallowCopy(Boundary(n,i))*one);
   M1:=MutableCopyMat(M1);
   ConvertToMatrixRep(M1,prime);
   K:=NullspaceMatDestructive(M1);
   M1:=0;
fi;
if Length(K)=0 then
   H:=HAP_AbelianGroupForHomology([]);   # December 2026: pc group
   C!.abModHom[idx]:=rec(group:=H, cycles:=[], element:=z->One(H));
   return C!.abModHom[idx];
fi;
K:=MutableCopyMat(K); ConvertToMatrixRep(K,prime);
Ksem:=SemiEchelonMat(K); K:=0;

## image of d_{n+1}
if Dimension(n+1)=0 then
   Bsem:=rec(vectors:=[], heads:=ListWithIdenticalEntries(Dimension(n),0));
else
   M2:=List([1..Dimension(n+1)],i->ShallowCopy(Boundary(n+1,i))*one);
   M2:=MutableCopyMat(M2);
   ConvertToMatrixRep(M2,prime);
   Bsem:=SemiEchelonMat(M2);
   M2:=0;
fi;

isBhead:=List(Bsem.heads,x->x<>0);
cycles:=[];
for i in [1..Length(Ksem.heads)] do
   h:=Ksem.heads[i];
   if h<>0 and not isBhead[i] then Add(cycles,Ksem.vectors[h]); fi;
od;
H:=HAP_AbelianGroupForHomology(ListWithIdenticalEntries(Length(cycles),prime));   # December 2026: pc group
Hgens:=GeneratorsOfGroup(H);

## the rows of B and the cycles, indexed by their head column
rows:=Concatenation(Bsem.vectors,cycles);
isCycle:=Concatenation(ListWithIdenticalEntries(Length(Bsem.vectors),0),
                       [1..Length(cycles)]);
headRow:=ListWithIdenticalEntries(Dimension(n),0);
for i in [1..Length(rows)] do headRow[PositionNonZero(rows[i])]:=i; od;

## the element of H represented by the cycle z
toElm:=function(z)
local vec, j, r, x, g;
vec:=ShallowCopy(z)*one;
ConvertToVectorRep(vec,prime);
g:=One(H);
for j in [1..Length(vec)] do
   x:=vec[j];
   if not IsZero(x) then
      r:=headRow[j];
      if r=0 then Error("HomologyAsElementaryAbelian: input is not a cycle"); fi;
      AddRowVector(vec,rows[r],-x);   # rows[r] has 1 at j, 0 before
      if isCycle[r]>0 then g:=g*Hgens[isCycle[r]]^IntFFE(x); fi;
   fi;
od;
return g;
end;

C!.abModHom[idx]:=rec(group:=H, cycles:=cycles, element:=toElm);
return C!.abModHom[idx];
end;
#####################################################################
#####################################################################

#####################################################################
#####################################################################
## Homology_Arr(f,n)  (December 2026): the map H_n(f), between elementary
## abelian pcp groups, by linear algebra only.
Homology_Arr:=function(f,n)
local AC, AD, imgs;
AC:=HomologyAsElementaryAbelian(f!.source,n);
AD:=HomologyAsElementaryAbelian(f!.target,n);
imgs:=List(AC.cycles, z->AD.element(f!.mapping(ShallowCopy(z),n)));
return GroupHomomorphismByImagesNC(AC.group, AD.group,
          GeneratorsOfGroup(AC.group), imgs);
end;
#####################################################################
#####################################################################

if X="HomologyAsFpGroup" then return HomologyAsFpGroup; fi;
if X="HomologyAsElementaryAbelian" then return HomologyAsElementaryAbelian; fi;

if EvaluateProperty(X,"type")="chainComplex" then
return FasterHomology_Obj(X,n).rank; fi;

if EvaluateProperty(X,"type")="chainMap" then
return Homology_Arr(X,n); fi;

end);
#####################################################################
#####################################################################
#####################################################################
