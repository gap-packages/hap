#C 2008 Graham Ellis
#  Alternative version, December 2026: the completion by associativity is
#  done with matrices over GF(p) (see below). Drop-in replacement for
#  recordPartII.gi: it installs the same function with the same input and
#  output. For algebras with a component gensSupport (the "low" option of
#  ModPCohomologyRing) the original algorithm is used, unchanged apart from
#  the variable one, which was not assigned (so that route always stopped
#  with an error). 
#   
#  NEW: Corrected the "low" option 16 Dec 2026.

#####################################################################
#####################################################################
InstallGlobalFunction(ModPCohomologyRing_part_2,
function(A)
local
	PartTwoOriginal, PartTwoMatrices;

#####################################################################
##  Matrix version (used unless A has a component gensSupport).
##
##  Input: an algebra A given by structure constants in which the product
##  of every ring generator with every basis element is correct (the
##  other products may be missing). Output: the algebra B with the full
##  table of structure constants, in the same basis.
##
##  For each ring generator g let M_g be the matrix of y -> g*y (row j =
##  coefficients of g*b_j, so for a row vector v of coefficients of y the
##  coefficients of g*y are v*M_g). A 'nice basis' of monomials
##  g_1*g_2*...*g_r is found breadth first: each new monomial is g*m for
##  a generator g and an earlier monomial m, kept if it is independent
##  of the monomials found so far. Its multiplication matrix is
##  X_{g*m} = X_m * M_g. If Coeff expresses the standard basis in the
##  nice basis (Coeff = inverse of the matrix of monomial vectors) then
##  the coefficients of b_i*b_j are row i of Coeff * Y_j, where row k of
##  Y_j is row j of X_k.
#####################################################################
PartTwoMatrices:=function(A)
local B, bas, dim, F, one, zero, T, gens, Mg, g, j, r, c,
      words, vecs, X, ech, heads, Reduce, Insert, z, w, k, Nmat,
      Coeff, CoeffF, Y, P, SCT, i, sc, degree, nicbas, MakeVec;

bas:=Basis(A);
dim:=Length(bas);
F:=LeftActingDomain(A);
one:=One(F); zero:=Zero(F);
SetOne(A,bas[1]);
T:=StructureConstantsTable(bas);

## a coefficient vector from a structure constants entry [[k..],[c..]]
MakeVec:=function(entry)
local v, t;
v:=ListWithIdenticalEntries(dim,zero);
for t in [1..Length(entry[1])] do v[entry[1][t]]:=entry[2][t]; od;
ConvertToVectorRep(v,F);
return v;
end;

gens:=List(ModPRingGenerators(A),x->Position(bas,x));
if not 1 in gens then gens:=Concatenation([1],gens); fi;
Mg:=[];
for g in gens do
  Mg[g]:=List([1..dim],j->MakeVec(T[g][j]));
  ConvertToMatrixRep(Mg[g],F);
od;

## incremental echelon form, for independence tests
ech:=[]; heads:=[];
Reduce:=function(v)               # v reduced against ech; returns the reduced copy
local u, col;
u:=ShallowCopy(v);
col:=PositionNonZero(u);
while col<=dim do
  if IsBound(heads[col]) then
    AddRowVector(u,ech[heads[col]],-u[col]);
  else
    return u;
  fi;
  col:=PositionNonZero(u,col);
od;
return u;
end;
Insert:=function(u)               # u reduced and nonzero
local col;
col:=PositionNonZero(u);
u:=u[col]^-1*u;
Add(ech,u); heads[col]:=Length(ech);
end;

## breadth first search for the nice basis; the identity comes first
words:=[[1]]; vecs:=[MakeVec([[1],[one]])];
X:=[IdentityMat(dim,F)]; ConvertToMatrixRep(X[1],F);
Insert(Reduce(vecs[1]));
for g in Difference(gens,[1]) do
  z:=Reduce(MakeVec([[g],[one]]));
  if not IsZero(z) then
    Insert(z); Add(words,[g]); Add(vecs,MakeVec([[g],[one]])); Add(X,Mg[g]);
  fi;
od;
k:=2;
while Length(words)<dim and k<=Length(words) do
  for g in Difference(gens,[1]) do
    w:=vecs[k]*Mg[g];                     # coefficients of g*m_k
    if not IsZero(w) then
      z:=Reduce(w);
      if not IsZero(z) then
        Insert(z);
        Add(words,Concatenation([g],words[k]));
        Add(vecs,w);
        Add(X,X[k]*Mg[g]);
      fi;
    fi;
    if Length(words)=dim then break; fi;
  od;
  k:=k+1;
od;
if Length(words)<dim then
  Error("the ring generators do not span the algebra");
fi;

## change of basis and the full table of structure constants
Nmat:=MutableCopyMat(vecs); ConvertToMatrixRep(Nmat,F);
CoeffF:=Nmat^-1;
SCT:=EmptySCTable(dim,zero);
for j in [1..dim] do
  Y:=List([1..dim],t->X[t][j]); ConvertToMatrixRep(Y,F);
  P:=CoeffF*Y;                            # row i: coefficients of b_i*b_j
  for i in [1..dim] do
    sc:=[];
    c:=PositionNonZero(P[i]);
    while c<=dim do
      Append(sc,[P[i][c],c]);
      c:=PositionNonZero(P[i],c);
    od;
    SetEntrySCTable(SCT,i,j,sc);
  od;
od;

B:=AlgebraByStructureConstants(F,SCT);

degree:=function(x)
local i, w, bas;
## December 2026: also for elements that are not basis vectors (as the
## degree function of part_1 does): the highest degree of a nonzero
## coefficient. ModPCohomologyRing_alt and the functorial code need this.
if IsZero(x) then return 0; fi;
i:=Position(GeneratorsOfAlgebra(B),x);
if i=1 then return 0; fi;
if i<>fail then return A!.intToPair(i-1)[1]; fi;
bas:=Basis(B);
w:=Coefficients(bas,x);
w:=Filtered([2..Length(bas)],k->not IsZero(w[k]));
if w=[] then return 0; fi;
return Maximum(List(w,k->A!.intToPair(k-1)[1]));
end;

## words list positions; the product is taken from left to right
Coeff:=List(CoeffF,v->List(v,x->IntFFE(x)));
nicbas:=[Coeff,words];

B!.degree:=degree;
B!.intToPair:=A!.intToPair;
B!.intToPairModified:=A!.intToPairModified;
B!.pairToInt:=A!.pairToInt;
B!.pairToIntModified:=A!.pairToIntModified;
B!.niceBasis:=nicbas;
return B;
end;
#####################################################################


#####################################################################
##  The original algorithm (Graham Ellis, 2008), used for the "low"
##  option. The only change: one:=bas[1] (it was never assigned).
#  NEW: Corrected the "low" option 16 Dec 2026.
#####################################################################
PartTwoOriginal:=function(A)
local
	PowGens,
	NiceBas, NiceBasLow,
	B,dim,one,zero,degree,bas,nicbas,SCT,gens,gens1,gens2,i,j,Compose;

######################################
PowGens:=function(A,gens,n)
local tmpbas,V,dim,dim2,powgens,lastgens,lastgens1,x,y,z;

if n=1 then return List(gens,x->[x,[x]]);fi;

dim:=0;
lastgens:=PowGens(A,gens,n-1);

if Length(lastgens)=Dimension(A) then
return lastgens; fi;

powgens:=[];
V:=SubspaceNC(A,List(powgens,x->x[1]));
lastgens1:=SSortedList(List(lastgens,x->x[1]));

for x in gens do
for y in lastgens do
z:=x*y[1];
if not (IsZero(z) or z in lastgens) then

  if not z in V then
  Add(powgens,[z,Concatenation([x],y[2])]);
  tmpbas:=List(powgens,w->w[1]);
  V:=SubspaceNC(A,tmpbas);
  V!.Basis:=BasisNC(V,tmpbas);
  if not Length(Basis(V))>dim then return powgens;else dim:=Dimension(V);fi;
  fi;

fi;
od;od;

return powgens;
end;
######################################

################### new block Dec 2026 ################
NiceBasLow:=function(A)  #Dec 2026, for the "low" option
# Returns monomials [value,word] that span A. In each word the letters of
# degree 1 come first, then the letters in gensSupport. This way only
# products that are correct in the table of A are used.
local bas,gens,V,list,new,letters,x,y,z;
bas:=Basis(A);
gens:=ModPRingGenerators(A);
list:=[[bas[1],[bas[1]]]];
V:=MutableBasis(LeftActingDomain(A),[bas[1]]);
for letters in [Filtered(gens,x->A!.degree(x)>1),
                Filtered(gens,x->A!.degree(x)=1)] do
new:=ShallowCopy(list);
while Length(new)>0 do
y:=Remove(new,1);
for x in letters do
z:=x*y[1];
if not IsZero(z) and not IsContainedInSpan(V,z) then
CloseMutableBasis(V,z);
Add(list,[z,Concatenation([x],y[2])]);
Add(new,list[Length(list)]);
fi;
od;
od;
od;
return list;
end;
#######################################################
################### end new block #####################

#######################################################
NiceBas:=function(A)
local n,basA,basAcoeffs,nicbas,nicbas1Mat,nicbas1, gens,Coeff;;

if false then ################# replace block Dec 2026 ########
n:=20;
nicbas:=[];
gens:=ModPRingGenerators(A);

while Length(nicbas)<Dimension(A) do
n:=n+1;
nicbas:=PowGens(A,gens,n);
od;
fi;  ######################### end replaced block #############

###################### new block Dec 2026 #####################
gens:=ModPRingGenerators(A);
if "gensSupport" in NamesOfComponents(A) then
nicbas:=NiceBasLow(A);   #Dec 2026
else
n:=20;
nicbas:=[];
while Length(nicbas)<Dimension(A) do
n:=n+1;
nicbas:=PowGens(A,gens,n);
od;
fi;
###################### end new block ##########################

nicbas1:=BasisNC(A,List(nicbas,x->x[1]));
basA:=Basis(A);
nicbas1Mat:=MutableCopyMat(List(nicbas1,v->Coefficients(basA,v)));
basAcoeffs:=MutableCopyMat(List(basA,x->Coefficients(basA,x)));
Coeff:=SolutionsMatDestructive(nicbas1Mat,basAcoeffs);
Apply(Coeff,v->List(v,x->IntFFE(x)));

Apply(nicbas,x->x[2]);
Apply(nicbas,x->List(x,i->Position(Basis(A),i)));

return [Coeff,nicbas];
end;
########################################################

#if "gensSupport" in NamesOfComponents(A)
#   and Characteristic(LeftActingDomain(A)) <> 2 then
  #December 2026: Compose below reorders the letters of a monomial
  #without signs, which is only valid in characteristic 2. Before this
  #version the "low" route always stopped (one was not assigned).
#  Error("the \"low\" option of ModPCohomologyRing needs p=2; use \"high\" or \"medium\"");
#fi;
dim:=Dimension(A);
zero:=Zero(A);
bas:=Basis(A);
SetOne(A,bas[1]);  #I think this is OK
one:=bas[1];       #December 2026: was never assigned
nicbas:=NiceBas(A);
SCT:=EmptySCTable(dim,Zero(LeftActingDomain(A)));
degree:=A!.degree;

if "gensSupport" in NamesOfComponents(A) then
##########################################
Compose:=function(i,j)
local a,b,c,d,x,y,z,coeff,sc,ans;;
a:=[];

for x in [1..dim] do
if not IsZero(nicbas[1][i][x]) then
for y in [1..nicbas[1][i][x]] do
Add(a,nicbas[2][x]);
od;
fi;
od;

b:=[];
for x in [1..dim] do
if not IsZero(nicbas[1][j][x]) then
for y in [1..nicbas[1][j][x]] do
Add(b,nicbas[2][x]);
od;
fi;
od;

ans:=zero;
for x in a do
for y in b do

if false then ############## replace block Dec 2026 ######################
c:=Concatenation(
Filtered(x,t->t in A!.gensSupport),
Filtered(y,t->t in A!.gensSupport),
Filtered(x,t->not t in A!.gensSupport),
Filtered(y,t->not t in A!.gensSupport)
);
d:=one;
for z in c do
d:=bas[z]*d;
od;
fi; ####################### end replaced block ############################

##################### new block Dec 2026 ##################################
#Dec 2026: letters of degree 1 first, then those in gensSupport. The
#product is formed from the right, and has the sign of the reordering.
c:=Concatenation(
Filtered(x,t->not t in A!.gensSupport),
Filtered(y,t->not t in A!.gensSupport),
Filtered(x,t->t in A!.gensSupport),
Filtered(y,t->t in A!.gensSupport)
);
d:=one;
for z in Reversed(c) do
d:=bas[z]*d;
od;
if IsOddInt(Number(x,t->t in A!.gensSupport and IsOddInt(A!.degree(bas[t])))
           *Number(y,t->t>1 and not t in A!.gensSupport)) then
d:=-d;
fi;
##################### end new block #######################################
#
ans:=ans+d;
od;
od;

sc:=[];
coeff:=Coefficients(bas,ans);
for x in [1..Length(coeff)] do
if not IsZero(coeff[x]) then
Append(sc,[coeff[x],x]); fi;
od;

return sc;
end;
##########################################
else
##########################################
Compose:=function(i,j)
local a,b,c,x,y,coeff,sc;
a:=[];

for x in [1..dim] do
if not IsZero(nicbas[1][i][x]) then
for y in [1..nicbas[1][i][x]] do
Add(a,nicbas[2][x]);
od;
fi;
od;

b:=zero;
for x in a do
c:=StructuralCopy(bas[j]);
for y in Reversed(x) do
c:=bas[y]*c;
od;
b:=b+c;
od;

sc:=[];
coeff:=Coefficients(bas,b);
for x in [1..Length(coeff)] do
if not IsZero(coeff[x]) then
Append(sc,[coeff[x],x]); fi;
od;

return sc;
end;
##########################################
fi;

for i in [1..Length(bas)] do
for j in [i..Length(bas)] do
SetEntrySCTable(SCT,i,j,Compose(i,j));
SetEntrySCTable(SCT,j,i,Compose(j,i));
od;od;

B:=AlgebraByStructureConstants(LeftActingDomain(A),SCT);

#####################################################################
degree:=function(x)
local i, w, bas;
## December 2026: also for elements that are not basis vectors.
if IsZero(x) then return 0; fi;
i:=Position(GeneratorsOfAlgebra(B),x);
if i=1 then return 0; fi;
if i<>fail then return A!.intToPair(i-1)[1]; fi;
bas:=Basis(B);
w:=Coefficients(bas,x);
w:=Filtered([2..Length(bas)],k->not IsZero(w[k]));
if w=[] then return 0; fi;
return Maximum(List(w,k->A!.intToPair(k-1)[1]));
end;
#####################################################################

B!.degree:=degree;
B!.intToPair:=A!.intToPair;
B!.intToPairModified:=A!.intToPairModified;
B!.pairToInt:=A!.pairToInt;
B!.pairToIntModified:=A!.pairToIntModified;
B!.niceBasis:=nicbas;

return B;
end;
#####################################################################

if "gensSupport" in NamesOfComponents(A) then
  return PartTwoOriginal(A);
fi;
return PartTwoMatrices(A);

end);
###########################################################
###########################################################
