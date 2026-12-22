#(C) Graham Ellis, 2005-2006

#####################################################################
#####################################################################
## December 2026.
## HAP_SmithColumnTransform(Rels): [d, Q] with Q unimodular (k x k) such that
## Rels*Q is row-equivalent (by unimodular row operations) to the k-column
## matrix with d[j] in position (j,j) and zeros elsewhere (d[j]=0: free).
BindGlobal("HAP_SmithColumnTransform",
function(Rels)
local k, H, piv, unit, other, T, i, Q1, M, S, snf, C, Q, d, j, t, rows;
k:=Length(Rels[1]);
H:=HermiteNormalFormIntegerMat(Rels);
H:=Filtered(H,r->not IsZero(r));
piv:=List(H,r->PositionNonZero(r));
unit:=Filtered([1..Length(H)],i->H[i][piv[i]]=1);
## T: rows piv[i] (i unit) replaced by H[i]; unitriangular, so unimodular
T:=IdentityMat(k);
for i in unit do T[piv[i]]:=ShallowCopy(H[i]); od;
Q1:=Inverse(T);
rows:=Filtered([1..Length(H)],i->not i in unit);
other:=Difference([1..k],piv{unit});
d:=ListWithIdenticalEntries(k,0);
for i in unit do d[piv[i]]:=1; od;
Q:=Q1;
if Length(other)>0 then
  if Length(rows)>0 then
    S:=List(rows,i->(H[i]*Q1){other});
    snf:=SmithNormalFormIntegerMatTransforms(S);
    C:=snf.coltrans;
    for t in [1..Minimum(Length(rows),Length(other))] do
      d[other[t]]:=AbsInt(snf.normal[t][t]);
    od;
    ## apply C to the columns 'other' of Q1
    M:=List(Q1,r->r{other}*C);
    Q:=MutableCopyMat(Q1);
    for j in [1..k] do Q[j]{other}:=M[j]; od;
  fi;
fi;
return [d,Q];
end);
#####################################################################
#####################################################################

#####################################################################
InstallGlobalFunction(HAP_IntegralHomology,
function(X,n)
local
	Homology_Obj,
	Homology_Arr,
	HomologyAsFpGroup, HomologyAsAbelian, xx, H, HH;


#####################################################################
#####################################################################
Homology_Obj:=function(C,n)
local  
	M1, M2, 
	dim, 
	BasisKerd1, BasisImaged2, BasisKerd1cp, BasisImaged2cp, 
	Rels, Smith, TorsionCoefficients,
	Dimension, Boundary,
	i,ln;

if n <0 then return false; fi;

Dimension:=C!.dimension;
Boundary:=C!.boundary;


########################
if n=0  or Dimension(n-1)=0 then    #CHANGED March 2023
BasisKerd1:=IdentityMat(Dimension(n));

else
M1:=[];

for i in [1..Dimension(n)] do
M1[i]:=Boundary(n,i);
od;
ConvertToMatrixRep(M1);
#BasisKerd1:=LLLReducedBasis(M1,"linearcomb").relations;  
#Do we really want LLL? If not, replace previous line by following 3 lines 
ln:=Length(M1);
M1 := HermiteNormalFormIntegerMatTransform(M1);;
BasisKerd1:= M1.rowtrans{[M1.rank+1..ln]};

M1:=0;
fi;
#######################


M2:=[];
for i in [1..Dimension(n+1)] do
M2[i]:=Boundary(n+1,i);
od;

ConvertToMatrixRep(M2);
if M2=[[]] then BasisImaged2:=[]; else
BasisImaged2:=BaseIntMat(M2); fi;   #CHANGED 2023
dim:=Length(BasisImaged2);
M2:=0;


BasisImaged2:=MutableCopyMat(List([1..dim],i->BasisImaged2[i]));
#!!!!!!!!!!!!!!!CHANGE IT

if Length(BasisImaged2)>0 then
Rels:=SolutionsMatDestructive(BasisKerd1, BasisImaged2);
else
Rels:=[];
fi;

Smith:= SmithNormalFormIntegerMat(Rels);

TorsionCoefficients:=[];

for i in [1..Length(BasisKerd1)] do
	if i<=Length(Smith) then
	TorsionCoefficients[i]:=Smith[i][i];
	else 
	TorsionCoefficients[i]:=0;
	fi;
od;

return rec(
	   torsionCoefficients:=Filtered(TorsionCoefficients, i-> not (i=1)),
	   rels:=Rels,
	   basisKerd1:=BasisKerd1);

end;
#####################################################################
#####################################################################


#####################################################################
#####################################################################
HomologyAsFpGroup:=function(C,n)
local  
	F, H, HH, HHhomH, nn, expH,
	Rels, Fgens, FhomFH, FHhomH, FhomH, 
        FH, Frels, Hgens, FHgens, IHC, HhomC, ChomH, 
	Vector2Word, BasisKerd1, rel, i, j, Htmp,HtmphomH,
        sem, z1,sol1,lngm , epim, HhomCrec;

if not "fpIntHom" in NamesOfComponents(C) then
C!.fpIntHom:=[1..1000];       #SLOPPPY! Some one might ask for 
			      #the 1000-dimensional homology
fi;

if n=0 then nn:=1000; else nn:=n; fi;

if IsInt(C!.fpIntHom[nn]) then   

IHC:=Homology_Obj(C,n);

BasisKerd1:=IHC.basisKerd1;
Rels:=IHC.rels;
if Length(IHC.torsionCoefficients)>0 then  #changed August 2017
expH:=Lcm(IHC.torsionCoefficients);
else expH:=0;
fi;

F:=FreeGroup(Length(BasisKerd1));
Fgens:=GeneratorsOfGroup(F);
Frels:=[];

#####################################################################
Vector2Word:=function(rel)
local w,i;

w:=Identity(F);
for i in [1..Length(Fgens)] do
w:=w*Fgens[i]^rel[i];
od;

return w;
end;
#####################################################################

for rel in Rels do
Append(Frels,[Vector2Word(rel)]);
od;

#################################	  #Should make "abelian groups"
for i in [1..Length(Fgens)] do		  #type in GAP
for j in [i..Length(Fgens)] do
Append(Frels,[Fgens[i]*Fgens[j]*Fgens[i]^-1*Fgens[j]^-1]);
od;
od;

FH:=F/Frels;
FHgens:=GeneratorsOfGroup(FH);

#if 0 in AbelianInvariants(FH) then
FHhomH:=NqEpimorphismNilpotentQuotient(FH,1);
#else
#FHhomH:=EpimorphismNilpotentQuotient(FH); #Commented out 20 June 2018
#fi;


H:=Range(FHhomH);
Hgens:=GeneratorsOfGroup(H);
################################

epim:=EpimorphismFromFreeGroup(FH);

HhomCrec:=[];
#####################################################################
HhomC:=function(w)
local ww,v,i,s;

if not IsBound(HhomCrec[w]) then
ww:=PreImagesRepresentative(FHhomH,Hgens[w]);
ww:=PreImagesRepresentative(epim,ww);
v:=BasisKerd1[1]*0;
for i in [1..Length(BasisKerd1)] do
s:=ExponentSumWord(ww,PreImagesRepresentative(epim,FHgens[i]));
v:=v+s*BasisKerd1[i];
od;
HhomCrec[w]:=v;
fi;

return HhomCrec[w] ;
end;
#####################################################################

if Length(BasisKerd1)=0 then
#####################################################################
ChomH:=function(v)  #Am I sure about this fix?
return Identity(H);
end;
#####################################################################
else
    
    z1 := Zero(BasisKerd1[1][1]);
    sol1:=ListWithIdenticalEntries(Length(BasisKerd1),z1);
    lngm:=Length(BasisKerd1[1]);
    sem := SemiEchelonMatTransformationDestructive(1*BasisKerd1);

#####################################################################
ChomH:=function(v)
local w,i,xx, vno, z,x, row, ncols,sol,vec,solmat;

### thenw:=SolutionMat(BasisKerd1,v) mod expH; 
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
if expH>0 then sol:=sol  mod expH; fi;


xx:=Identity(H);
for i in [1..Length(FHgens)] do

xx:=xx*Image(FHhomH,FHgens[i])^sol[i];
od;



return xx;
end;
#####################################################################
fi;

C!.fpIntHom[nn]:=rec(
	    fpgroup:=H,
	    h2c:=HhomC,
	    c2h:=ChomH );
fi;

return C!.fpIntHom[nn];
end;
#####################################################################
#####################################################################




#####################################################################
#####################################################################
## HomologyAsAbelian(C,n)  (December 2026)
## H_n(C) as an abelian pcp group, by linear algebra only (no fp groups,
## no nq). The Smith form of the relations, with its column transform Q,
## gives a basis Q^-1*K of ker d_n adapted to H_n: its rows with Smith
## entry <> 1 are cycles representing the generators of the group, of
## orders the Smith entries (0 for infinite). Cached in C!.abIntHom.
HomologyAsAbelian:=function(C,n)
local FG, Dq, HD, idx, IHC, K, Rels, k, snf, Q, d, keep, orders, Kp, H, Hgens,
      sem, ncols, toElm, i;

if not "abIntHom" in NamesOfComponents(C) then C!.abIntHom:=[]; fi;
idx:=n+1;
if IsBound(C!.abIntHom[idx]) then return C!.abIntHom[idx]; fi;

## If C carries a chain homotopy equivalence [F,G] to a smaller complex D
## (C!.equivalence, e.g. from ChainComplexEquivalenceOfChainComplex), work
## in D: H_n(F) is an isomorphism with inverse H_n(G).
if "equivalence" in NamesOfComponents(C) and n>=0 then
   FG:=C!.equivalence; Dq:=FG[1]!.target;
   HD:=HomologyAsAbelian(Dq,n);
   C!.abIntHom[idx]:=rec(group:=HD.group, cycles:=List(HD.cycles,z->FG[2]!.mapping(z,n)),
                         element:=z->HD.element(FG[1]!.mapping(z,n)));
   return C!.abIntHom[idx];
fi;

if n<0 or C!.dimension(n)=0 then K:=[]; else
IHC:=Homology_Obj(C,n);
K:=IHC.basisKerd1; Rels:=IHC.rels;
fi;
k:=Length(K);

if k=0 then
   H:=HAP_AbelianGroupForHomology([]);   # December 2026: pc group if finite
   C!.abIntHom[idx]:=rec(group:=H, cycles:=[], element:=z->One(H));
   return C!.abIntHom[idx];
fi;

if Length(Rels)=0 then
   Q:=IdentityMat(k); d:=ListWithIdenticalEntries(k,0);
else
   ## December 2026 fix: this used NormalFormIntMat(TransposedMat(Rels),2+4),
   ## which is the Hermite form (the Smith bit is 1), not the Smith form,
   ## and gave e.g. the wrong H_3(W(E8)). A Smith form with transforms of
   ## the whole matrix is very slow, so HAP_SmithColumnTransform takes the
   ## Hermite form, uses its unit pivots, and takes a Smith form of the rest.
   snf:=HAP_SmithColumnTransform(Rels);
   d:=snf[1]; Q:=snf[2];
fi;
Kp:=Inverse(Q)*K;                   # Q is unimodular
keep:=Filtered([1..k],i->d[i]<>1);
orders:=d{keep};
H:=HAP_AbelianGroupForHomology(orders);   # December 2026: pc group if finite
Hgens:=GeneratorsOfGroup(H);

sem:=SemiEchelonMatTransformation(K);
ncols:=Length(K[1]);

## the element of H represented by the cycle z
toElm:=function(z)
local vec, sol, i, j, vno, x, c, g;
vec:=ShallowCopy(z); sol:=ListWithIdenticalEntries(k,0);
for i in [1..ncols] do
   vno:=sem.heads[i];
   if vno<>0 then
      x:=vec[i];
      if x<>0 then
         vec:=vec-x*sem.vectors[vno];
         sol:=sol+x*sem.coeffs[vno];
      fi;
   fi;
od;
if not IsZero(vec) or not ForAll(sol,IsInt) then
   Error("HomologyAsAbelian: input is not an integral cycle");
fi;
c:=(sol*Q){keep};                   # coordinates in the adapted basis
g:=One(H);
for j in [1..Length(keep)] do
   if orders[j]>0 then c[j]:=c[j] mod orders[j]; fi;
   if c[j]<>0 then g:=g*Hgens[j]^c[j]; fi;
od;
return g;
end;

C!.abIntHom[idx]:=rec(group:=H, cycles:=Kp{keep}, element:=toElm);
return C!.abIntHom[idx];
end;
#####################################################################
#####################################################################

#####################################################################
#####################################################################
## Homology_Arr(f,n)  (December 2026): the map H_n(f), between abelian
## pcp groups, by linear algebra only.
Homology_Arr:=function(f,n)
local AC, AD, imgs;
AC:=HomologyAsAbelian(f!.source,n);
AD:=HomologyAsAbelian(f!.target,n);
imgs:=List(AC.cycles, z->AD.element(f!.mapping(ShallowCopy(z),n)));
return GroupHomomorphismByImagesNC(AC.group, AD.group,
          GeneratorsOfGroup(AC.group), imgs);
end;
#####################################################################
#####################################################################

if X="HomologyAsFpGroup" then return HomologyAsFpGroup; fi;
if X="HomologyAsAbelian" then return HomologyAsAbelian; fi;

if not EvaluateProperty(X,"characteristic")=0 then
Print("ERROR: There is an inconsistency with characteristic of Z. \n");
return fail; fi;

if EvaluateProperty(X,"type")="chainComplex" then
xx:=HAP_IntegralHomologyOfChainComplex(X,n);
return xx; fi;

if EvaluateProperty(X,"type")="chainMap" then
return Homology_Arr(X,n);   # handles trivial homology too (December 2026)
fi;

Print("ERROR: Input should be a chain complex or chain map.\n");
end );
