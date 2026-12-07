#(C) Graham Ellis, 2005-2006

#####################################################################
#####################################################################
#####################################################################
InstallGlobalFunction(HomologyVectorSpace,
function(X,n)
local  
	FasterHomology_Obj,
	Homology_Arr,
	HomologyAsVectorSpace,
        prime,Fld,C;

#if IsHapChainMap(X) then C:=X; else C:=Source(X); fi;
if IsHapChainComplex(X) then C:=X; else C:=Source(X); fi;
prime:=EvaluateProperty(C,"characteristic");

if prime=-1/2 then Fld:=Field(1); fi;
if IsPrimeInt(prime) then Fld:=GF(prime); fi;
if not IsPrimeInt(prime) and not prime=-1/2 then
Print("The field should be the rationals or of prime characteristic.\n");
return fail;
fi;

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
        i;

Dimension:=C!.dimension;
Boundary:=C!.boundary;

if n <0 then return 0; fi;
if Dimension(n)=0 then return Fld^0; fi;

########################
if n=0 then
M1:=[];
fi;

if n>0 then
M1:=[];
 if Dimension(n-1)=0 then BasisKerd1:=Basis(Fld^Dimension(n)); 
 else

 for i in [1..Dimension(n)] do
 M1[i]:=Boundary(n,i);
 od;
 M1:=MutableCopyMat(M1);
 ConvertToMatrixRep(M1);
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
od;
if Length(M2)=0 then RankM2:=0; else
M2:=MutableCopyMat(M2);
ConvertToMatrixRep(M2);
RankM2:=RankMatDestructive(M2);fi;
M2:=0;

Rank:= LengthM1-RankM1 -RankM2;;

return Fld^Rank;
end;
#####################################################################
#####################################################################


#####################################################################
#####################################################################
## HomologyAsVectorSpace(C,n)  (December 2026)
## H_n(C) over Fld (GF(p) or the rationals) by linear algebra only.
## K = ker d_n and B = im d_{n+1} in semi-echelon form. B lies in K, so the
## heads of B are heads of K; the rows of K whose heads are not heads of B
## are cycles representing a basis of H_n. Together with the rows of B they
## have distinct heads, so any cycle is sifted against them in one pass.
## Returns rec(space:=Fld^h, cycles, coords), coords(z) = the coordinate
## vector of the class of the cycle z. Cached in C!.HomVecSp.
HomologyAsVectorSpace:=function(C,n)
local FG, Dq, HD, idx, one, Dimension, Boundary, M1, M2, K, Bsem, Ksem, isBhead,
      cycles, h, rows, isCycle, headRow, coords, i, j, H;

if not "HomVecSp" in NamesOfComponents(C) then C!.HomVecSp:=[]; fi;
idx:=n+1;
if IsBound(C!.HomVecSp[idx]) then return C!.HomVecSp[idx]; fi;

## If C carries a chain homotopy equivalence [F,G] to a smaller complex D
## (C!.equivalence, e.g. from ChainComplexEquivalenceOfChainComplex), work
## in D: H_n(F) is an isomorphism with inverse H_n(G).
if "equivalence" in NamesOfComponents(C) and n>=0 then
   FG:=C!.equivalence; Dq:=FG[1]!.target;
   HD:=HomologyAsVectorSpace(Dq,n);
   C!.HomVecSp[idx]:=rec(space:=HD.space, cycles:=List(HD.cycles,z->FG[2]!.mapping(z,n)*One(Fld)),   # G returns integers mod p
                         coords:=z->HD.coords(FG[1]!.mapping(z,n)));
   return C!.HomVecSp[idx];
fi;

one:=One(Fld);
Dimension:=C!.dimension;
Boundary:=C!.boundary;

if n<0 or Dimension(n)=0 then
   C!.HomVecSp[idx]:=rec(space:=Fld^0, cycles:=[], coords:=z->[]);
   return C!.HomVecSp[idx];
fi;

## kernel of d_n
if n=0 or Dimension(n-1)=0 then
   K:=IdentityMat(Dimension(n),Fld);
else
   M1:=MutableCopyMat(List([1..Dimension(n)],i->Boundary(n,i)*one));
   if IsPrimeInt(prime) then ConvertToMatrixRep(M1,prime); fi;
   K:=NullspaceMatDestructive(M1);
   M1:=0;
fi;
if Length(K)=0 then
   C!.HomVecSp[idx]:=rec(space:=Fld^0, cycles:=[], coords:=z->[]);
   return C!.HomVecSp[idx];
fi;
K:=MutableCopyMat(K);
if IsPrimeInt(prime) then ConvertToMatrixRep(K,prime); fi;
Ksem:=SemiEchelonMat(K); K:=0;

## image of d_{n+1}
if Dimension(n+1)=0 then
   Bsem:=rec(vectors:=[], heads:=ListWithIdenticalEntries(Dimension(n),0));
else
   M2:=MutableCopyMat(List([1..Dimension(n+1)],i->Boundary(n+1,i)*one));
   if IsPrimeInt(prime) then ConvertToMatrixRep(M2,prime); fi;
   Bsem:=SemiEchelonMat(M2);
   M2:=0;
fi;

isBhead:=List(Bsem.heads,x->x<>0);
cycles:=[];
for i in [1..Length(Ksem.heads)] do
   j:=Ksem.heads[i];
   if j<>0 and not isBhead[i] then Add(cycles,Ksem.vectors[j]); fi;
od;
h:=Length(cycles);

## the rows of B and the cycles, indexed by their head column
rows:=Concatenation(Bsem.vectors,cycles);
isCycle:=Concatenation(ListWithIdenticalEntries(Length(Bsem.vectors),0),[1..h]);
headRow:=ListWithIdenticalEntries(Dimension(n),0);
for i in [1..Length(rows)] do headRow[PositionNonZero(rows[i])]:=i; od;

## the coordinate vector in Fld^h of the class of the cycle z
coords:=function(z)
local vec, c, j, r, x;
vec:=ShallowCopy(z)*one;
if IsPrimeInt(prime) then ConvertToVectorRep(vec,prime); fi;
c:=ListWithIdenticalEntries(h,Zero(Fld));
for j in [1..Length(vec)] do
   x:=vec[j];
   if not IsZero(x) then
      r:=headRow[j];
      if r=0 then Error("HomologyAsVectorSpace: input is not a cycle"); fi;
      AddRowVector(vec,rows[r],-x);   # rows[r] has 1 at j, 0 before
      if isCycle[r]>0 then c[isCycle[r]]:=x; fi;
   fi;
od;
return c;
end;

C!.HomVecSp[idx]:=rec(space:=Fld^h, cycles:=cycles, coords:=coords);
return C!.HomVecSp[idx];
end;
#####################################################################
#####################################################################


#####################################################################
#####################################################################
## Homology_Arr(f,n)  (December 2026): the linear map H_n(f). The cases
## with a zero-dimensional chain module return what they returned before.
Homology_Arr:=function(f,n)
local C, D, HC, HD, V, W, imgs;

C:=f!.source;
D:=f!.target;

########################################
if C!.dimension(n)=0 and D!.dimension(n)=0 then
V:=Fld^0;
return NaturalHomomorphismBySubspace(V,V);
fi;

if C!.dimension(n)=0 then
W:=HomologyAsVectorSpace(D,n).space;
if Dimension(W)=0 then
V:=Fld^0;
return NaturalHomomorphismBySubspace(V,V);
fi;
V:=Subspace(W,[Zero(W)]);
return LeftModuleHomomorphismByImagesNC(V,W,GeneratorsOfVectorSpace(V),[Zero(W)]);
fi;

if D!.dimension(n)=0 then
V:=HomologyAsVectorSpace(C,n).space;
return NaturalHomomorphismBySubspace(V,V);
fi;
########################################

HC:=HomologyAsVectorSpace(C,n);
HD:=HomologyAsVectorSpace(D,n);
if Dimension(HD.space)=0 then
return NaturalHomomorphismBySubspace(HC.space,HC.space);
fi;
imgs:=List(HC.cycles, z->HD.coords(f!.mapping(ShallowCopy(z),n)));
return LeftModuleHomomorphismByImagesNC(HC.space, HD.space,
          List(CanonicalBasis(HC.space),x->x), imgs);
end;
#####################################################################
#####################################################################

if EvaluateProperty(X,"type")="chainComplex" then
 if IsPrimeInt(EvaluateProperty(X,"characteristic")) or
 EvaluateProperty(X,"characteristic")=-1/2 then
 return FasterHomology_Obj(X,n); 
 else Print("This function can only be applied over the rationals or in prime characteristic.\n");
 return fail; fi;
fi;

if EvaluateProperty(X,"type")="chainMap" then
 if IsPrimeInt(EvaluateProperty(Source(X),"characteristic")) or
 EvaluateProperty(Source(X),"characteristic") =-1/2 then
 return Homology_Arr(X,n); 
 else Print("This function can only be applied over the rationals or in prime characteristic.\n");
 return fail; fi;
fi;

end);
#####################################################################
#####################################################################
#####################################################################
