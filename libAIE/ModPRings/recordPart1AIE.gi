#(C) Graham Ellis, 2005-2006
#############################################################################
##  AIE version (December 2026) of ModPCohomologyRing_part_1.
##
##  For a minimal resolution this is the original function: the same
##  "medium" and "low" branches and, in the "high" branch, the same
##  lifts and the same structure constants.
##
##  The "high" branch also accepts a resolution that is not minimal,
##  provided it has a contracting homotopy R!.homotopy (for example
##  ResolutionAnick(G,n,p) or ResolutionFiniteGroup(G,n,false,p)). Then:
##   * H^n is computed as cocycles modulo coboundaries from F_p(x)d_n and
##     F_p(x)d_{n+1}, for n up to Length(R)-1 (record Coh[n]);
##   * the cocycle of a class is lifted to a chain map through the
##     homotopy, F_pG-linearly on generators (HomotopyLiftAug);
##   * the product of a class x with the k-th class of degree d is the
##     cohomology class of the cocycle (F_p(x)phi_d) * c_k.
##  The algebra returned has the same form as before, so part_2 and
##  ModPRingGenerators are unchanged.
#############################################################################

#####################################################################
#####################################################################
InstallGlobalFunction(ModPCohomologyRing_part_1,
function(arg)
local
	G,R,lngth,A,arg3,Degree,
	GeneratorLIFTS,
	Lift,
	prime,
	GactVec,
	MT,
	eltsG,
	pp,
	one,zero,
	IntPairList,
	IntToPair, IntToPairModified,
	PairToInt, PairToIntModified,
	ComposeGens,
	ComposeGensAugmented,
	SCT,
	dim,
	SolutionMatBoundaryMatrices,
	RngGens,
	NiceBas,
	bastmp,
	gensSupport, done, prd,
	LstWIE,LstWIEWW,
	EltMats,
	M,n,i,j,k,g,mm,
        x,LiftMT,LiftMBs,LiftKs,LiftMB,LiftSolve,
	LiftInv,LiftAs,LiftA,LiftDoneWithA,
	ComposeCache,ComposeOff,ComposeEs,ComposeE,
	minimal,topdeg,Coh,FpBnd,FpBoundary,CohData,Coords,
	HL,HMT,HIDEN,HomotopyLiftAug,AugLift,nDeg1;

if IsHapResolution(arg[1]) then R:=arg[1]; 
G:=R!.group; 
else
G:=arg[1];
R:=ResolutionPrimePowerGroup(G,arg[2]); fi;

pp:=Order(G);

if not 
	(
	IsPrimePowerInt(pp)
	and
	EvaluateProperty(R,"characteristic")>0
	)
	then 
Print("The resolution must be for a prime-power group and over a finite field. \n");
return fail;
fi;

minimal:=EvaluateProperty(R,"isMinimal")=true;
if not minimal and not (IsBound(R!.homotopy) and IsFunction(R!.homotopy)) then
Print("A resolution that is not minimal must have a contracting homotopy. \n");
return fail;
fi;

if (IsHapResolution(arg[1]) and Length(arg)=1)
or (IsGroup(arg[1]) and Length(arg)=2) then
arg3:="medium";
else
arg3:=arg[Length(arg)];
fi;
if not minimal and arg3<>"high" then
Info(InfoWarning,1,"for a resolution that is not minimal only \"high\" is available");
arg3:="high";
fi;

prime:=Factors(pp)[1];
one:=Identity(GF(prime));
zero:=0*one;


eltsG:=Elements(G);
MT:=MultiplicationTable(eltsG);

#####################################################################
## Cohomology in each degree (December 2026). For a minimal resolution
## H^n = Hom(R_n,F_p): one class per generator, nothing to compute. For
## any other resolution, H^n = ker(delta_n)/im(delta_{n-1}), where the
## coboundary of a cochain c (a row vector over the generators of R_n)
## is c*TransposedMat(FpBoundary(n+1)).
##   Coh[n].dim       = dim H^n
##   Coh[n].cocycles  = cocycles representing the basis classes
##   Coords(n,c)      = coordinates in that basis of the class of a cocycle c
#####################################################################
if minimal then topdeg:=Length(R); else topdeg:=Length(R)-1; fi;

FpBnd:=[];
FpBoundary:=function(k)      # F_p(x)d_k, rows = generators of R_k
local M, j, x;
if IsBound(FpBnd[k]) then return FpBnd[k]; fi;
M:=NullMat(R!.dimension(k), R!.dimension(k-1), GF(prime));
for j in [1..R!.dimension(k)] do
  for x in R!.boundary(k,j) do
    M[j][AbsInt(x[1])]:=M[j][AbsInt(x[1])]+SignInt(x[1])*one;
  od;
od;
ConvertToMatrixRep(M, prime);
FpBnd[k]:=M;
return FpBnd[k];
end;

CohData:=function(n)
local Z, B, ech, heads, hcoef, H, h, len, Reduce, Insert, z, r, v, k;
len:=R!.dimension(n);
Z:=NullspaceMat(TransposedMat(FpBoundary(n+1)));     # cocycles
B:=TransposedMat(FpBoundary(n));                     # coboundaries of the dual basis of R_{n-1}
ech:=[]; heads:=ListWithIdenticalEntries(len,0); hcoef:=[];
## Reduce returns [u, a] with u = v - (combination of ech) and a the
## matching combination of the hcoef's (coordinates in H^n).
Reduce:=function(v, a)
local u, col, c, r;
u:=ShallowCopy(v);
col:=PositionNonZero(u);
while col<=len do
  r:=heads[col];
  if r=0 then return [u,a]; fi;
  c:=u[col];
  AddRowVector(u, ech[r], -c);
  if a<>fail then AddRowVector(a, hcoef[r], c); fi;
  col:=PositionNonZero(u,col);
od;
return [u,a];
end;
Insert:=function(u, a)
local col, c;
col:=PositionNonZero(u);
c:=u[col]^-1;
Add(ech, c*u); Add(hcoef, c*a); heads[col]:=Length(ech);
end;
h:=Length(Z)-Rank(B);                                # dim H^n
for v in B do                                        # coboundaries first
  r:=Reduce(v, fail);
  if not IsZero(r[1]) then
    z:=ListWithIdenticalEntries(h, Zero(GF(prime))); ConvertToVectorRep(z, prime);
    Insert(r[1], z);
  fi;
od;
H:=[];
for v in Z do                                        # then cocycles: new ones are classes
  if Length(H)=h then break; fi;
  z:=ListWithIdenticalEntries(h, Zero(GF(prime))); ConvertToVectorRep(z, prime);
  r:=Reduce(v, z);
  if not IsZero(r[1]) then
    Add(H, v);
    z:=-r[2]; z[Length(H)]:=z[Length(H)]+one;        # r[1] = v - (...) has coordinates e_k - r[2]
    Insert(r[1], z);
  fi;
od;
if Length(H)>0 then ConvertToMatrixRep(H, prime); fi;
return rec(dim:=h, cocycles:=H, reduce:=Reduce);
end;

Coords:=function(n, c)       # coordinates of the class of the cocycle c
local z, r;
z:=ListWithIdenticalEntries(Coh[n].dim, Zero(GF(prime))); ConvertToVectorRep(z, prime);
r:=Coh[n].reduce(c, z);
if not IsZero(r[1]) then Error("not a cocycle"); fi;
return r[2];
end;

Coh:=[];
for n in [1..topdeg] do
  if minimal then Coh[n]:=rec(dim:=R!.dimension(n));
  else Coh[n]:=CohData(n); fi;
od;
nDeg1:=Coh[1].dim;

IntPairList:=[];
for n in [1..topdeg] do
for i in [1..Coh[n].dim] do
Append(IntPairList,[[n,i]]);
od;
od;
dim:=Length(IntPairList);


#####################################################################
#GactVec:=function(g,v) 
#local k,q,h,C;

#C:=ListWithIdenticalEntries(Length(v),one);

#k:=0;
#for q in [0..(-1+Length(v)/pp)] do

#for h in [1..pp] do
#C[k+MT[g][h]]:=v[k+h]; 
#od;
#k:=k+pp;
#od;

#ConvertToVectorRepNC(C,prime);

#return C;

#end;
#####################################################################

####################################################################
EltMats:=[];
if minimal then
for g in [1..pp] do
M:=R!.actMat(g,IdentityMat(Size(G))*one);
M:=TransposedMat(M);
ConvertToMatrixRepNC(M);
Add(EltMats,M);
od;
fi;

###################Added Dec 2026
#####################################################################
## Data for the matrix version of Lift (December 2026).
## Tables are built the first time a degree is needed and kept for
## the rest of the computation.
##
## LiftA(d):   the matrix of d_d on F_p-bases, the same matrix as
##             BoundaryMatrix(d) in R: row (j-1)*pp+g is g times the
##             boundary of e_j. Kept only until LiftMB(d) and
##             LiftSolve(d) have both used it.
## LiftMB(d):  the matrix Mbig of d_d used to form all the W's of one
##             lifting step in one product. Rows are indexed by
##             (k,h') with k a generator of R_{d-1}, columns by (j,h)
##             with j a generator of R_d. It is a reindexed transpose
##             of LiftA(d):
##                 Mbig[(k,h')][(j,h)] = A[(j,h^-1)][(k,h'^-1)].
## LiftSolve(m): [hcols, K] with K = Inverse(V_H)*T.coeffs, where T is
##             SemiEchelonMatTransformation of the same matrix that R's
##             own Echelonize uses, so solutions are the same as those
##             of SolutionMatBoundaryMatrices: sol = W{hcols}*K.
#####################################################################
if minimal then LiftMT:=MultiplicationTable(R!.elts); fi;
if minimal then LiftInv:=List(R!.elts, x->Position(R!.elts, x^-1)); fi;
LiftAs:=[];
LiftMBs:=[];
LiftKs:=[];

LiftA:=function(d)
local rq, rd, Bv, B, C, v, x, A, g, jj, idx;
if IsBound(LiftAs[d]) then return LiftAs[d]; fi;
rq:=Dimension(R)(d-1);
rd:=Dimension(R)(d);
Bv:=[];                       # boundary vectors of the generators of R_d
for jj in [1..rd] do
  v:=ListWithIdenticalEntries(pp*rq, zero);
  for x in R!.boundary(d,jj) do
    v[(AbsInt(x[1])-1)*pp+x[2]]:=v[(AbsInt(x[1])-1)*pp+x[2]]+SignInt(x[1])*one;
  od;
  ConvertToVectorRep(v, prime);
  Add(Bv, v);
od;
ConvertToMatrixRep(Bv, prime);
B:=TransposedMat(Bv);         # one row per coordinate (k,h) of R_{d-1}
A:=[];                        # row (j-1)*pp+g is g times the boundary of e_j
for g in [1..pp] do
  idx:=[];                    # (g.v)[MT[g][h]] = v[h], block by block
  for jj in [1..pp] do idx[LiftMT[g][jj]]:=jj; od;
  idx:=Concatenation(List([0..rq-1], x->idx+x*pp));
  C:=B{idx};                  # permute coordinates = permute rows of B
  ConvertToMatrixRep(C, prime);
  C:=TransposedMat(C);
  for jj in [1..rd] do A[(jj-1)*pp+g]:=C[jj]; od;
od;
ConvertToMatrixRep(A, prime);
LiftAs[d]:=A;
return A;
end;

LiftDoneWithA:=function(d)    # frees LiftA(d) once both users have it
if IsBound(LiftMBs[d]) and IsBound(LiftKs[d]) then Unbind(LiftAs[d]); fi;
end;

LiftMB:=function(d)
local A, rowidx, colidx, B, M;
if IsBound(LiftMBs[d]) then return LiftMBs[d]; fi;
A:=LiftA(d);
rowidx:=Concatenation(List([0..Dimension(R)(d-1)-1], k->LiftInv+k*pp));
colidx:=Concatenation(List([0..Dimension(R)(d)-1], j->LiftInv+j*pp));
B:=A{colidx};                 # rows of A reindexed by h -> h^-1
ConvertToMatrixRep(B, prime);
M:=TransposedMat(B){rowidx};  # then columns reindexed by h' -> h'^-1
ConvertToMatrixRep(M, prime);
LiftMBs[d]:=M;
LiftDoneWithA(d);
return M;
end;

LiftSolve:=function(m)
local A, B, T, hc, VH, K, rev;
if IsBound(LiftKs[m]) then return LiftKs[m]; fi;
A:=LiftA(m);
## Eliminating with the rows in reverse order is much cheaper for these
## matrices (as in ZGbasisOfKernel). The coefficients then refer to the
## reversed rows, so the columns of K are reversed back at the end.
rev:=[Length(A),Length(A)-1..1];
B:=Reversed(A);
ConvertToMatrixRep(B, prime);
T:=SemiEchelonMatTransformation(B);
hc:=Filtered([1..Length(T.heads)], x->T.heads[x]<>0);
VH:=List(T.vectors, v->v{hc});
ConvertToMatrixRep(VH, prime);
K:=Inverse(VH)*T.coeffs;
K:=List(K, v->v{rev});
ConvertToMatrixRep(K, prime);
LiftKs[m]:=[hc, K];
LiftDoneWithA(m);
return LiftKs[m];
end;
##########End of addition Dec 2026
####################################################################

#####################################################################
GactVec:=function(g,v)
local q,C;
C:=[];
 
return
Concatenation(List(
[0..-1+Length(v)/pp],q->v{[q*pp+1..(q+1)*pp]}*EltMats[g]));

end;
####################################################################

#####################################################################
IntToPair:=function(k)
return IntPairList[k]; 
end;
#####################################################################

#####################################################################
IntToPairModified:=function(k)
if k = 1 then return [0,1]; 
else           
return IntPairList[k-1]; 
fi;
end;
#####################################################################

#####################################################################
PairToInt:=function(x)
return Position(IntPairList,x);
end;
#####################################################################

#####################################################################
PairToIntModified:=function(x)
if x = [0,1] then  return 1;       
else                      
return Position(IntPairList,x)+1;  
fi;
end;
#####################################################################



#####################################################################
if minimal then SolutionMatBoundaryMatrices:=R!.solutionMatBoundaryMatrices; fi;
#####################################################################

GeneratorLIFTS:=[1..Length(R)];
GeneratorLIFTS:=List(GeneratorLIFTS,n->[1..Dimension(R)(n)]);

	#The cohomology generators are represented by pairs [n,i] where n
	#lies between 1 and Length(R), and i lies between 1 and 
	#Dimension(R)(n).
	
	#GeneratorLifts[n,i] is a list [F[0],F[1],...,F[Length(R)-n]
	#where F[m] represents a ZG-homomorphism R_{n+m}-->R_{m}. Here F[m] is
	#actually a list [w_1,...,w_d] of words in R_m, with w_j the
	#image of the j-th generator of R_{n+m}. The ZG-homomorphism is 
	#induced by the standard cocycle representing the generator [n,i].

LstWIE:=ListWithIdenticalEntries(pp,zero);
LstWIEWW:=[];
for i in [1..Length(R)] do
LstWIEWW[i]:=ListWithIdenticalEntries(pp*Dimension(R)(i-1),zero);
ConvertToVectorRep(LstWIEWW[i],prime);
od;

if false then ###########################################################
Lift:=function(arg) 	#This function calculates ALL GeneratorLifts[n,i]
local			#OR just lifts up to deg=arg[3].
	n,i,
	FM,j,W,m,S,x,deg,t, pr,q;

n:=arg[1];
i:=arg[2];
if Length(arg)>2 then deg:=arg[3]; 
else
deg:=Minimum(Length(R)-n,Int(Length(R)/2),n);
fi;

if  IsInt(GeneratorLIFTS[n][i]) then   #
GeneratorLIFTS[n][i]:=[];
fi;    					    #

if not IsBound(GeneratorLIFTS[n][i][1]) then
FM:=[]; #m=0
for j in [1..Dimension(R)(n)] do
if j=i then 
FM[j]:=StructuralCopy(LstWIE); FM[j][1]:=one;
else 
FM[j]:=StructuralCopy(LstWIE);
fi;
ConvertToVectorRep(FM[j],prime);
od;
GeneratorLIFTS[n][i][1]:=FM;
fi;

for m in [1..deg] do
if not IsBound(GeneratorLIFTS[n][i][m+1]) then

FM:=[];

for j in [1..Dimension(R)(n+m)] do

###########################################
#W:=StructuralCopy(LstWIEWW[m]);

#for x in R!.boundary(n+m,j) do
#if prime=2 then
#S:=GeneratorLIFTS[n][i][m][AbsInt(x[1])];
#else
#t:=SignInt(x[1])*one;
#S:=t*GeneratorLIFTS[n][i][m][AbsInt(x[1])];
#fi;
#W:=W+GactVec(x[2],S);

#od;
###########################################

###########################################Added Dec 2026
W := NullMat(Dimension(R)(m-1), pp, GF(prime));
ConvertToMatrixRep(W, prime);
for pr in BM[n+m][j] do
  S := GeneratorLIFTS[n][i][m][pr[1]];
  S := List([0..Length(S)/pp-1], q->S{[q*pp+1..(q+1)*pp]});
  ConvertToMatrixRep(S, prime);
  W := W + S*pr[2];
od;
W := Concatenation(W);
ConvertToVectorRep(W, prime);
###########################################End of addition Dec2026
FM[j]:=SolutionMatBoundaryMatrices(m,W);

od;
GeneratorLIFTS[n][i][m+1]:=FM;


fi;
od;
end;
fi; #####################################################################

#####################################################################
Lift:=function(arg) 	#This function calculates ALL GeneratorLifts[n,i]
local			#OR just lifts up to deg=arg[3].
	n,i,
	FM,j,m,deg,prev,rq,rj,Y,Wbig,WH,KK,q,w;

n:=arg[1];
i:=arg[2];
if Length(arg)>2 then deg:=arg[3];
else
deg:=Minimum(Length(R)-n,Int(Length(R)/2),n);
fi;

if  IsInt(GeneratorLIFTS[n][i]) then   #
GeneratorLIFTS[n][i]:=[];
fi;    					    #

if not IsBound(GeneratorLIFTS[n][i][1]) then
FM:=[]; #m=0
for j in [1..Dimension(R)(n)] do
if j=i then
FM[j]:=StructuralCopy(LstWIE); FM[j][1]:=one;
else
FM[j]:=StructuralCopy(LstWIE);
fi;
ConvertToVectorRep(FM[j],prime);
od;
GeneratorLIFTS[n][i][1]:=FM;
fi;

for m in [1..deg] do
if not IsBound(GeneratorLIFTS[n][i][m+1]) then

prev:=GeneratorLIFTS[n][i][m];    # images in R_{m-1} of the generators of R_{n+m-1}
rq:=Dimension(R)(m-1);
rj:=Dimension(R)(n+m);

# Y has one row per block q of R_{m-1}: the q-th blocks of all images
Y:=List([1..rq], q->Concatenation(List(prev, v->v{[(q-1)*pp+1..q*pp]})));
ConvertToMatrixRep(Y, prime);

# all the W's at once: W_j = q-th rows of block j of Y*Mbig, concatenated
Wbig:=Y*LiftMB(n+m);

KK:=LiftSolve(m);
WH:=[];
for j in [1..rj] do
  w:=Concatenation(List([1..rq], q->Wbig[q]{[(j-1)*pp+1..j*pp]}));
  w:=w{KK[1]};
  ConvertToVectorRep(w, prime);
  Add(WH, w);
od;
ConvertToMatrixRep(WH, prime);

# all the solves at once
GeneratorLIFTS[n][i][m+1]:=List(WH*KK[2]);

fi;
od;
end;
#####################################################################

if arg3="medium" or arg3="low" then
#####################################################################
ComposeGens:=function(x,y)
local xx,yy,prdct,prod,j,z;


if y>x then prod:=ComposeGens(y,x);
if IsOddInt(IntToPair(x)[1]*IntToPair(y)[1]) then  #graded commutativity!!
for j in [1..Length(prod)/2] do
prod[2*j-1]:=-prod[2*j-1];
od;
fi;
return prod;
fi;

xx:=IntToPair(x);
yy:=IntToPair(y);

if xx[1]+yy[1]>Length(R) then return []; fi;

prdct:=[];
for j in [1..R!.dimension(xx[1]+yy[1])] do
prdct[j]:=Sum(GeneratorLIFTS[xx[1]][xx[2]][yy[1]+1][j]{[(yy[2]-1)*pp+1..yy[2]*pp]});

od;

prdct:= prdct*one ;
prod:=[];

j:=PairToInt([xx[1]+yy[1],1])-1;
for z in [1..Length(prdct)] do
if not prdct[z]=zero then
Append(prod,[prdct[z],j+z]);
fi;
od;

return prod; 
end;
#####################################################################
fi;
if arg3="high" then
#####################################################################
## ComposeGens for the "high" branch (December 2026).
## For a class x and a degree d, the products of x with all the
## degree-d basis classes are the columns of L*E, where L is the
## matrix of the lift of x at degree d and E sums each |G|-block.
## That matrix (transposed, so that row b gives the product with the
## b-th class of degree d) is computed once per (x,d) and cached.
## The output is the same list as before.
#####################################################################
ComposeCache:=[];
ComposeOff:=[];
ComposeEs:=[];

#####################################################################
## Lifting through the contracting homotopy (December 2026), for a
## resolution that is not minimal. HL[x][m+1][j] is the image, as a word
## in R_m, of the j-th generator of R_{n+m} under the chain map lifting
## the cocycle of class x (degree n). Only generators are stored; the map
## is F_pG-linear: g.[k,h] = [k, g*h].
#####################################################################
HL:=[];
if not minimal then
  HMT:=MultiplicationTable(R!.elts);
  HIDEN:=Position(R!.elts, One(G));
fi;

HomotopyLiftAug:=function(x, d)
local xx, n, c, m, j, t, w, img, u, a, M, s, k;
xx:=IntToPair(x); n:=xx[1];
if not IsBound(HL[x]) then
  c:=Coh[n].cocycles[xx[2]];
  HL[x]:=[ List([1..R!.dimension(n)], j->
             List([1..IntFFE(c[j])], t->[1,HIDEN])) ];
fi;
for m in [Length(HL[x])..d] do     # computes HL[x][m+1]
  HL[x][m+1]:=[];
  for j in [1..R!.dimension(n+m)] do
    w:=[];
    for t in R!.boundary(n+m,j) do
      img:=HL[x][m][AbsInt(t[1])];
      if t[1]>0 then Append(w, List(img, s->[s[1], HMT[t[2]][s[2]]]));
      else Append(w, List(img, s->[-s[1], HMT[t[2]][s[2]]])); fi;
    od;
    w:=AlgebraicReduction(w, prime);
    u:=[];
    for a in w do Append(u, R!.homotopy(m-1, a)); od;
    HL[x][m+1][j]:=AlgebraicReduction(u, prime);
  od;
od;
M:=NullMat(R!.dimension(n+d), R!.dimension(d), GF(prime));
for j in [1..R!.dimension(n+d)] do
  for s in HL[x][d+1][j] do
    k:=AbsInt(s[1]);
    M[j][k]:=M[j][k]+SignInt(s[1])*one;
  od;
od;
ConvertToMatrixRep(M, prime);
return M;
end;

AugLift:=function(x, d)          # the matrix of F_p(x)phi_d for class x
local xx, P;
if not minimal then return HomotopyLiftAug(x, d); fi;
xx:=IntToPair(x);
Lift(xx[1], xx[2], d);
P:=ShallowCopy(GeneratorLIFTS[xx[1]][xx[2]][d+1]);
ConvertToMatrixRep(P, prime);
return P*ComposeE(d);
end;

ComposeE:=function(d)        # block-sum matrix, pp*Dimension(R)(d) x Dimension(R)(d)
local E, b, h;
if IsBound(ComposeEs[d]) then return ComposeEs[d]; fi;
E:=NullMat(pp*Dimension(R)(d), Dimension(R)(d), GF(prime));
for b in [1..Dimension(R)(d)] do
  for h in [1..pp] do E[(b-1)*pp+h][b]:=one; od;
od;
ConvertToMatrixRep(E, prime);
ComposeEs[d]:=E;
return E;
end;

ComposeGens:=function(x,y)
local xx,yy,d,n,P,prdct,prod,j0,z;

xx:=IntToPair(x);
yy:=IntToPair(y);
d:=yy[1];
n:=xx[1]+d;

if n>topdeg then return []; fi;

if not IsBound(ComposeCache[x]) then ComposeCache[x]:=[]; fi;
if not IsBound(ComposeCache[x][d]) then
  P:=AugLift(x,d);                 # F_p(x)phi_d, rows = generators of R_n
  if minimal then
    ComposeCache[x][d]:=TransposedMat(P);
  else                             # row k: class of the cocycle P*c_k
    ComposeCache[x][d]:=List(Coh[d].cocycles*TransposedMat(P), v->Coords(n,v));
  fi;
fi;
prdct:=ComposeCache[x][d][yy[2]];

if not IsBound(ComposeOff[n]) then ComposeOff[n]:=PairToInt([n,1])-1; fi;
j0:=ComposeOff[n];

prod:=[];
for z in [1..Length(prdct)] do
if not IsZero(prdct[z]) then
Append(prod,[prdct[z],j0+z]);
fi;
od;

return prod;
end;
#####################################################################
fi;
#####################################################################
ComposeGensAugmented:=function(i,j) #ComposeGens and all other above
				    #functions do not incorporate 
local prod,k,yy;		    #H^0(G,Z_p). ComposeGensAugmented
				    #does so, and thus involves a 
				    #clumsy dimension shift.
if i>1 and j>1 then
prod:=ComposeGens(i-1,j-1);
for k in [1..Length(prod)/2] do
prod[2*k]:=prod[2*k]+1;
od;
return prod;
fi;

if i=1 then return [1,j]; fi;
if j=1 then return [1,i]; fi;
end;
#####################################################################

#####################################################################
Degree:=function(x)
local i, w, bas;
# returns the highest degree of a non-zero coefficient of x

if IsZero(x) then return 0; fi;
i:=Position(GeneratorsOfAlgebra(A),x);

if i=1 then return 0; fi;

if not i=fail then return IntToPair(i-1)[1]; fi;

bas:=Basis(A);
w:=Coefficients(bas,x);
w:=Filtered([2..Length(bas)],i->not IsZero(w[i]));
w:=List(w,i->IntPairList[i-1][1]);
return Maximum(w);
end;
#####################################################################


SCT:=EmptySCTable(dim+1,Zero(GF(prime)));

#################################################
if arg3="high" then


if minimal then
for i in [1..R!.dimension(1)] do
Lift(1,i,Length(R)-1);
od;
fi;

for i in [1..nDeg1+1] do
for j in [1..dim+1] do
SetEntrySCTable(SCT,i,j,ComposeGensAugmented(i,j));
od;
od;

A:=AlgebraByStructureConstants(GF(prime),SCT);
A!.degree:=Degree;
A!.intToPair:=IntToPair;
A!.intToPairModified:=IntToPairModified;
A!.pairToInt:=PairToInt;
A!.pairToIntModified:=PairToIntModified;
RngGens:=ModPRingGenerators(A);
if Length(RngGens)=nDeg1+1 then
return A; fi;

RngGens:=RngGens{[nDeg1+2..Length(RngGens)]};
RngGens:=List(RngGens,x->Position(Basis(A),x));


if minimal then
for k in RngGens do
n:=IntToPair(k-1);
Lift(n[1],n[2],Length(R)-n[1]); ###
od;
fi;

for i in RngGens do
for j in [1..dim+1] do
SetEntrySCTable(SCT,i,j,ComposeGensAugmented(i,j));
od;
od;

A:=AlgebraByStructureConstants(GF(prime),SCT);
A!.degree:=Degree;
A!.intToPair:=IntToPair;
A!.intToPairModified:=IntToPairModified;
A!.pairToInt:=PairToInt;
A!.pairToIntModified:=PairToIntModified;

return A;
fi;
#################################################

#################################################
if arg3="medium" then

for n in [1..Length(R)-1] do
for i in [1..R!.dimension(n)] do
Lift(n,i);
od;
od;

for i in [1..dim+1] do
for j in [1..dim+1] do
SetEntrySCTable(SCT,i,j,ComposeGensAugmented(i,j));
od;
od;

A:=AlgebraByStructureConstants(GF(prime),SCT);

A!.degree:=Degree;
A!.intToPair:=IntToPair;
A!.intToPairModified:=IntToPairModified;
A!.pairToInt:=PairToInt;
A!.pairToIntModified:=PairToIntModified;

return A;

fi;
#################################################

#################################################
if arg3="low" then

for n in [1..Length(R)-1] do
for i in [1..R!.dimension(n)] do
Lift(n,i,1);
od;
od;

for i in [1..Dimension(R)(1)+1] do
for j in [1..dim+1] do
SetEntrySCTable(SCT,i,j,ComposeGensAugmented(i,j));
SetEntrySCTable(SCT,j,i,ComposeGensAugmented(j,i));
od;
od;

A:=AlgebraByStructureConstants(GF(prime),SCT);
A!.degree:=Degree;
A!.intToPair:=IntToPair;
A!.intToPairModified:=IntToPairModified;
A!.pairToInt:=PairToInt;
A!.pairToIntModified:=PairToIntModified;
RngGens:=ModPRingGenerators(A);
if Length(RngGens)=Dimension(R)(1)+1 then
return A; fi;

RngGens:=RngGens{[Dimension(R)(1)+2..Length(RngGens)]};

if false then ########## replace this block ##################
bastmp:=Basis(Subalgebra(A,RngGens));
#bastmp:=Basis(Ideal(A,RngGens)); #There is a mathematical problem here.
				  #The resulting algebra is NOT associative
				  #when "Subalgebra" is used. But using "Ideal"
				  #slows the algorithm (though yields the right
				  #answer!
gensSupport:=[];		
for i in bastmp do
Append(gensSupport,
Filtered([1..Dimension(A)],x->not IsZero(Coefficients(Basis(A),i)[x]))
);
od;
gensSupport:=SSortedList(gensSupport);

mm:=Maximum(List(RngGens,x->Degree(x)));###

RngGens:=List(RngGens,x->Position(Basis(A),x));

#for k in RngGens do
for k in gensSupport do ###
n:=IntToPair(k-1);
#Lift(n[1],n[2]);
Lift(n[1],n[2],Minimum(Length(R)-n[1],Int(Length(R)/2),n[1],mm)); ### 
od;

#for i in RngGens do
#for j in RngGens do
for i in gensSupport do ###
for j in gensSupport do  ###
SetEntrySCTable(SCT,i,j,ComposeGensAugmented(i,j));
SetEntrySCTable(SCT,j,i,ComposeGensAugmented(j,i));
od;
od;
fi;  ################# end of replacedblock ###################

################## new block Dec 2026 #########################
# Corrected Dec 2026. gensSupport is the set of classes of degree >1 needed
# for RngGens, closed under products: if a product involves a class not in
# gensSupport then that class is added and lifted too.
gensSupport:=SSortedList(Concatenation(List(RngGens,v->
Filtered([1..Dimension(A)],x->not IsZero(Coefficients(Basis(A),v)[x])))));
done:=[];
while Length(done)<Length(gensSupport) do
k:=First(gensSupport,x->not x in done);
n:=IntToPair(k-1);
Lift(n[1],n[2],Minimum(Length(R)-n[1],Int(Length(R)/2),n[1]));
AddSet(done,k);
for j in ShallowCopy(done) do
prd:=ComposeGensAugmented(k,j);
SetEntrySCTable(SCT,k,j,prd);
SetEntrySCTable(SCT,j,k,ComposeGensAugmented(j,k));
UniteSet(gensSupport,prd{[2,4..Length(prd)]});
od;
od;
################## end new block ##############################

A:=AlgebraByStructureConstants(GF(prime),SCT);
A!.degree:=Degree;
A!.intToPair:=IntToPair;
A!.intToPairModified:=IntToPairModified;
A!.pairToInt:=PairToInt;
A!.pairToIntModified:=PairToIntModified;
A!.gensSupport:=gensSupport;

return A;
fi;
#################################################


end);
#####################################################################
#####################################################################


#####################################################################
#####################################################################
InstallGlobalFunction(ModPRingGeneratorsAlt,
function(A)
local S, gens, gensA, x, dim, dimgensA;
#I need to think about this. The following procedure is inefficient.


S:=GeneratorsOfAlgebra(A);
dim:=Dimension(A);
gens:=[S[1]];
gensA:=Subalgebra(A,gens,"basis");
dimgensA:= Dimension(gensA);

for x in S do

if not x in gensA then
Append(gens,[x]);
gensA:=SubalgebraNC(A,gens);
dimgensA:=Dimension(gensA);

fi;

if dimgensA=dim then 
return gens; fi;

od;


end);
#####################################################################
#####################################################################

if false then #######################################################
#####################################################################
InstallGlobalFunction(ModPRingGenerators,
function(A)
local S, gradedgens, deg, mingens, i,j,n, vecs,V,x,y;

if "mingens" in NamesOfComponents(A) then return A!.mingens;fi;


S:=GeneratorsOfAlgebra(A);
S:=Filtered(S,a->not IsZero(a));  #Added October 2023
deg:=A!.degree(S[Length(S)]);
gradedgens:=List([1..1+deg],i->[]);

for i in [1..Length(S)] do
Add(gradedgens[1+A!.degree(S[i])],S[i]);
od;

#gradedgens[i+1] contains generators of degree i.

mingens:=Concatenation(gradedgens[1+0],gradedgens[1+1]);

for n in [2..deg] do
vecs:=[];

   for i in [1..Int(n/2)] do
 	for x in gradedgens[1+i] do
	for y in gradedgens[n+1-i] do
	Add(vecs,x*y);
	od;
	od;
   od;
	V:=SubspaceNC(A,vecs);
	for x in gradedgens[n+1] do
	if not x in V then Add(mingens,x); 
	Add(vecs,x);
	V:=SubspaceNC(A,vecs);
	fi;
	od;

od;

A!.mingens:=mingens;

return mingens;
end);
#####################################################################
fi; #################################################################

#####################################################################
#####################################################################
##  ModPRingGenerators, faster version (December 2026).
##
##  Same output as the original: the basis elements of degree 0 and 1,
##  followed, degree by degree, by each basis element that is not in
##  the span of the decomposables and of the generators already chosen.
##
##  Two changes:
##  (1) The decomposables in degree n are spanned by the products g*y
##      with g a generator already found (of degree 1..n-1) and y a
##      basis element of degree n-deg(g). So only generator rows of the
##      table are used, instead of all products x*y.
##  (2) Membership is tested by sifting coefficient vectors against one
##      semi-echelon basis per degree, instead of rebuilding a
##      SubspaceNC after every new generator.
#####################################################################
InstallGlobalFunction(ModPRingGenerators,
function(A)
local S, F, one, Coeffs, degs, maxdeg, gradedgens, mingens, mindegs,
      n, k, g, y, v, vecs, heads, Sift, Insert, x, i;

if "mingens" in NamesOfComponents(A) then return A!.mingens; fi;

S:=GeneratorsOfAlgebra(A);
S:=Filtered(S,a->not IsZero(a));
F:=LeftActingDomain(A);
one:=One(F);

if IsSCAlgebraObjCollection(A) then
  Coeffs:=function(x) local c; c:=ShallowCopy(ExtRepOfObj(x));
          ConvertToVectorRep(c,F); return c; end;
else
  Coeffs:=function(x) local c; c:=ShallowCopy(Coefficients(Basis(A),x));
          ConvertToVectorRep(c,F); return c; end;
fi;

degs:=List(S,x->A!.degree(x));
maxdeg:=Maximum(degs);
gradedgens:=List([1..1+maxdeg],i->[]);
for i in [1..Length(S)] do
  Add(gradedgens[1+degs[i]],S[i]);
od;

mingens:=Concatenation(gradedgens[1+0],gradedgens[1+1]);
mindegs:=Concatenation(List(gradedgens[1+0],x->0),List(gradedgens[1+1],x->1));

#####################################################################
Sift:=function(v)        #reduces v in place against vecs; returns v
local i, c;
for i in [1..Length(v)] do
  c:=v[i];
  if not IsZero(c) and heads[i]<>0 then
    AddRowVector(v,vecs[heads[i]],-c);
  fi;
od;
return v;
end;
#####################################################################
Insert:=function(v)      #v already sifted; adds it if nonzero
local i;
i:=PositionNonZero(v);
if i>Length(v) then return false; fi;
MultVector(v,Inverse(v[i]));
Add(vecs,v);
heads[i]:=Length(vecs);
return true;
end;
#####################################################################

for n in [2..maxdeg] do
  vecs:=[];
  heads:=ListWithIdenticalEntries(Length(Coeffs(S[1])),0);

  for k in [1..Length(mingens)] do
    if mindegs[k]>=1 and mindegs[k]<=n-1 then
      g:=mingens[k];
      for y in gradedgens[1+n-mindegs[k]] do
        Insert(Sift(Coeffs(g*y)));
      od;
    fi;
  od;

  for x in gradedgens[1+n] do
    if Insert(Sift(Coeffs(x))) then
      Add(mingens,x); Add(mindegs,n);
    fi;
  od;
od;

A!.mingens:=mingens;
return mingens;
end);
#####################################################################
#####################################################################
