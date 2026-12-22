#(C) Graham Ellis, 2005-2006

#####################################################################
InstallGlobalFunction(HAP_ModularCohomology,
function(X,n)
local
	Cohomology_Obj,
	Cohomology_Arr,
	CohomologyAsFpGroup, CohomologyAsElementaryAbelian;


#####################################################################
#####################################################################
Cohomology_Obj:=function(C,N)
local  
	M1, M2, 
	dim, 
	BasisKerd2, BasisImaged1, BasisKerd2one, one, prime,
	Rels, Smith, TorsionCoefficients,
	Dimension, Boundary,
	i,row,n,
	RankM1, RankM2,LengthM1,Rank;

#n:=N-1;

if N <0 then return rec(rank:=0); fi;

Dimension:=C!.dimension;
Boundary:=C!.boundary;
M1:=[];
M2:=[];

if N=0 then M2:=[List([1..Dimension(0)],i->0)];
else
for i in [1..Dimension(N-1)] do
M2[i]:=Boundary(N-1,i);
od;
fi;

if Length(M2)=0 then RankM2:=0; dim:=0; else
M2:=MutableCopyMat(M2);
ConvertToMatrixRep(M2);
RankM2:=RankMatDestructive(1*M2);
BasisImaged1:=BaseMat(M2);
dim:=Length(BasisImaged1);
fi;
M2:=0;


for i in [1..Dimension(N)] do
M1[i]:=Boundary(N,i);
od;

if Length(M1)=0 then RankM1:=0; else
M1:=MutableCopyMat(M1);
ConvertToMatrixRep(M1);
RankM1:=RankMatDestructive(1*M1);
fi;
LengthM1:=Length(M1);
if Length(M1)=0 then
BasisKerd2:=[];
Rels:=[];
else
BasisKerd2:=NullspaceMat(M1);
prime:=EvaluateProperty(C,"characteristic");
if prime>0 then
one:=One(GF(prime));
else one:=1;
fi;
BasisKerd2one:=one*BasisKerd2;

M1:=0;

Rels:=[];
for i in [1..dim] do
        Rels[i]:=SolutionMat(BasisKerd2one,BasisImaged1[i]);
#Rels[i]:=SolutionMat(BasisKerd2,BasisImaged1[i]);
od;
fi;

Rank:= LengthM1-RankM1 -RankM2;;

return rec(
           basisKerd2:=BasisKerd2,
           rank:=Rank,
           rels:=Rels
           );


end;
#####################################################################
#####################################################################


#####################################################################
#####################################################################
CohomologyAsFpGroup:=function(C,n)
local  
	F, H, FhomH, Rels, Fgens, Frels, IHC, HhomC, ChomH,
	prime,FieldToInt, Vector2Word, BasisKerd2, BasisKerd2one, one,rel, i, j,
quot, Q, Qgens, iso, Qiso, Hgens;

IHC:=Cohomology_Obj(C,n);
BasisKerd2:=IHC.basisKerd2;
Rels:=IHC.rels;
prime:=EvaluateProperty(C,"characteristic");

F:=FreeGroup(Length(BasisKerd2));
Fgens:=GeneratorsOfGroup(F);
Frels:=[];

one:=One(GaloisField(prime));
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


H:=F/Frels;
Hgens:=GeneratorsOfGroup(H);
FhomH:=GroupHomomorphismByImagesNC(F,H,Fgens,Hgens);

if Length(Hgens)=0 then
quot:=GroupHomomorphismByFunction(H,H,x->x); else
quot:=NqEpimorphismNilpotentQuotient(H,1);
fi;
Q:=Image(quot);
Qgens:=GeneratorsOfGroup(Q);
iso:=IsomorphismFpGroup(Q);
Qiso:=Image(iso);



#####################################################################
#HhomC:=function(w)
#return BasisKerd2[w];
#end;
#####################################################################
######################################################################
HhomC:=function(w)
local ww,v,i,s;

ww:=PreImagesRepresentative(quot,Qgens[w]);
ww:=PreImagesRepresentative(FhomH,ww);
v:=BasisKerd2[1]*0;
for i in [1..Length(BasisKerd2)] do
s:=ExponentSumWord(ww,Fgens[i]);
v:=v+s*BasisKerd2[i];
od;
return v ;
end;
#####################################################################



BasisKerd2one:=BasisKerd2*one;
#####################################################################
ChomH:=function(v)
local w;

w:=SolutionMat(BasisKerd2one,v);
w:=Vector2Word(w);
return Image(iso, Image(quot, Image(FhomH,w) ));
end;
#####################################################################

return rec(
	    fpgroup:=Qiso,    #Changed from H
	    h2c:=HhomC,
	    c2h:=ChomH );
end;
#####################################################################
#####################################################################




#####################################################################
#####################################################################
## CohomologyAsElementaryAbelian(C,n)  (December 2026)
## H^n(C) for a cochain complex C over GF(p), by linear algebra only (no fp
## groups, no nq), as an abelian pcp group with all relative orders p.
## Rows: C!.boundary(n,i) is the coboundary of the i-th basis cochain of
## degree n. Z = cocycles = the left kernel of these rows; B = coboundaries
## = the span of the rows C!.boundary(n-1,i). Both in semi-echelon form. B
## lies in Z, so the heads of B are heads of Z; the rows of Z whose heads
## are not heads of B are cocycles representing a basis of H^n. Together
## with the rows of B they have distinct heads, so any cocycle is sifted
## against them in one pass. Cached in C!.abModCoh.
CohomologyAsElementaryAbelian:=function(C,n)
local idx, prime, one, Dimension, Boundary, M1, M2, K, Bsem, Ksem,
      isBhead, cocycles, H, Hgens, rows, isCocycle, headRow, toElm, i, h;

if not "abModCoh" in NamesOfComponents(C) then C!.abModCoh:=[]; fi;
idx:=n+1;
if IsBound(C!.abModCoh[idx]) then return C!.abModCoh[idx]; fi;

prime:=EvaluateProperty(C,"characteristic");
if not IsPrimeInt(prime) then
   Error("HAP_ModularCohomology of a cochain map needs prime characteristic");
fi;
one:=One(GF(prime));
Dimension:=C!.dimension;
Boundary:=C!.boundary;

if n<0 or Dimension(n)=0 then
   H:=AbelianPcpGroup(0,[]);
   C!.abModCoh[idx]:=rec(group:=H, cocycles:=[], element:=z->One(H));
   return C!.abModCoh[idx];
fi;

## cocycles: the kernel of the coboundary on degree n
if Dimension(n+1)=0 then
   K:=IdentityMat(Dimension(n),GF(prime));
else
   M1:=List([1..Dimension(n)],i->ShallowCopy(Boundary(n,i))*one);
   M1:=MutableCopyMat(M1);
   ConvertToMatrixRep(M1,prime);
   K:=NullspaceMatDestructive(M1);
   M1:=0;
fi;
if Length(K)=0 then
   H:=AbelianPcpGroup(0,[]);
   C!.abModCoh[idx]:=rec(group:=H, cocycles:=[], element:=z->One(H));
   return C!.abModCoh[idx];
fi;
K:=MutableCopyMat(K); ConvertToMatrixRep(K,prime);
Ksem:=SemiEchelonMat(K); K:=0;

## coboundaries: the image of the coboundary on degree n-1
if n=0 or Dimension(n-1)=0 then
   Bsem:=rec(vectors:=[], heads:=ListWithIdenticalEntries(Dimension(n),0));
else
   M2:=List([1..Dimension(n-1)],i->ShallowCopy(Boundary(n-1,i))*one);
   M2:=MutableCopyMat(M2);
   ConvertToMatrixRep(M2,prime);
   Bsem:=SemiEchelonMat(M2);
   M2:=0;
fi;

isBhead:=List(Bsem.heads,x->x<>0);
cocycles:=[];
for i in [1..Length(Ksem.heads)] do
   h:=Ksem.heads[i];
   if h<>0 and not isBhead[i] then Add(cocycles,Ksem.vectors[h]); fi;
od;
H:=AbelianPcpGroup(Length(cocycles),ListWithIdenticalEntries(Length(cocycles),prime));
Hgens:=GeneratorsOfGroup(H);

## the rows of B and the cocycles, indexed by their head column
rows:=Concatenation(Bsem.vectors,cocycles);
isCocycle:=Concatenation(ListWithIdenticalEntries(Length(Bsem.vectors),0),
                         [1..Length(cocycles)]);
headRow:=ListWithIdenticalEntries(Dimension(n),0);
for i in [1..Length(rows)] do headRow[PositionNonZero(rows[i])]:=i; od;

## the element of H represented by the cocycle z
toElm:=function(z)
local vec, j, r, x, g;
vec:=ShallowCopy(z)*one;
ConvertToVectorRep(vec,prime);
g:=One(H);
for j in [1..Length(vec)] do
   x:=vec[j];
   if not IsZero(x) then
      r:=headRow[j];
      if r=0 then Error("CohomologyAsElementaryAbelian: input is not a cocycle"); fi;
      AddRowVector(vec,rows[r],-x);   # rows[r] has 1 at j, 0 before
      if isCocycle[r]>0 then g:=g*Hgens[isCocycle[r]]^IntFFE(x); fi;
   fi;
od;
return g;
end;

C!.abModCoh[idx]:=rec(group:=H, cocycles:=cocycles, element:=toElm);
return C!.abModCoh[idx];
end;
#####################################################################
#####################################################################

#####################################################################
#####################################################################
## Cohomology_Arr(f,n)  (December 2026): the map H^n(f), between
## elementary abelian pcp groups, by linear algebra only.
Cohomology_Arr:=function(f,n)
local AC, AD, imgs;
AC:=CohomologyAsElementaryAbelian(f!.source,n);
AD:=CohomologyAsElementaryAbelian(f!.target,n);
imgs:=List(AC.cocycles, z->AD.element(f!.mapping(ShallowCopy(z),n)));
return GroupHomomorphismByImagesNC(AC.group, AD.group,
          GeneratorsOfGroup(AC.group), imgs);
end;
#####################################################################
#####################################################################

if X="CohomologyAsFpGroup" then return CohomologyAsFpGroup; fi;
if X="CohomologyAsElementaryAbelian" then return CohomologyAsElementaryAbelian; fi;

if EvaluateProperty(X,"type")="cochainComplex" then
return Cohomology_Obj(X,n).rank; fi;

if EvaluateProperty(X,"type")="cochainMap" then
return Cohomology_Arr(X,n); fi;

Print("ERROR: Input should be a cochain complex or cochain map.\n");
end );
