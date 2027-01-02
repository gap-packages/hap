#(C) Graham Ellis, 2005-2006
#    AIE version, December 2026.
#
#####################################################################
##  EquivariantChainMap(R,S,f [,f_0])
##
##  Same input and output as before: a HapEquivariantChainMap whose
##  !.mapping(w,m) sends a word w of R_m to a word of S_m.
##
##  What changes is the mod-p case (characteristic of R or S a prime p,
##  and S a resolution of a finite group with all its elements listed).
##  There the chain map is no longer built one term at a time through
##  the contracting homotopy of S. Instead, for each degree m, S_m and
##  S_(m-1) are treated as F_p-vector spaces with basis the pairs
##  (generator, group element), the boundary of S in degree m is written
##  as one matrix D_m, and its reduced row echelon form with
##  transformation is computed once (and cached on S, so that every
##  chain map into S shares it). The images of all generators of R_m are
##  then found together: if T is the matrix whose rows are the images
##  phi_(m-1)(d e_j), the lifts are the rows of T{..}{pivots} * coeffs.
##  This needs only S!.boundary; S need not have a homotopy.
##
##  The chain map produced is a different lift from the one the homotopy
##  gives, but any two lifts are chain homotopic, so the induced maps on
##  (co)homology are the same.
##
##  In all other cases (characteristic 0, S of an infinite group, or R
##  and S of different prime characteristics) the original code is used;
##  it is kept below as HAP_EquivariantChainMapByHomotopy.
##
##  Extra component in the mod-p case: !.augmentedMatrix(m), the matrix
##  over GF(p) of F_p (x) phi_m : F_p(x)R_m -> F_p(x)S_m (row j = image of
##  the j-th generator of R_m).
#####################################################################


#####################################################################
##  Data on the target S shared by all chain maps into S over GF(p):
##  element positions, left translations, and per degree the echelon
##  form of the boundary matrix. Kept in S!.AIE_ECM.
#####################################################################
InstallGlobalFunction("HAP_EquivariantChainMapTargetData",
function(S,p)
local D, EltsQ, Q, sorted, idx, i;

if IsBound(S!.AIE_ECM) and S!.AIE_ECM.p=p then return S!.AIE_ECM; fi;

EltsQ:=S!.elts;
Q:=Length(EltsQ);
sorted:=ShallowCopy(EltsQ);
idx:=[1..Q];
SortParallel(sorted,idx);

D:=rec(p:=p, one:=One(GF(p)), Q:=Q, sorted:=sorted, idx:=idx,
       LT:=[], solve:=[]);

D.pos:=function(x)
local k;
k:=PositionSorted(D.sorted,x);
if k>Q or not D.sorted[k]=x then return fail; fi;
return D.idx[k];
end;

D.ID:=D.pos(Identity(S!.group));

## D.LT(q)[h] = position of EltsQ[q]*EltsQ[h]
D.lt:=function(q)
local g;
if not IsBound(D.LT[q]) then
  g:=EltsQ[q];
  D.LT[q]:=List(EltsQ,h->D.pos(g*h));
fi;
return D.LT[q];
end;

## Row vector over GF(p), in S_m coordinates (k-1)*Q+h, of the word w
## translated on the left by element q.
D.wordToVec:=function(w,m,q)
local v, L, t, k;
v:=ListWithIdenticalEntries(Q*S!.dimension(m),0*D.one);
L:=D.lt(q);
for t in w do
  k:=(AbsInt(t[1])-1)*Q+L[t[2]];
  if t[1]>0 then v[k]:=v[k]+D.one; else v[k]:=v[k]-D.one; fi;
od;
ConvertToVectorRep(v,p);
return v;
end;

## Semi-echelon form of the boundary matrix S_m -> S_(m-1), m>=1:
## vectors[k] = coeffs[k]*D_m has a 1 in column pcols[k] and zeros in the
## columns pcols[i], i<k.
D.solver:=function(m)
local M, k, h, b, E, pcols, c;
if not IsBound(D.solve[m]) then
  M:=[];
  for k in [1..S!.dimension(m)] do
    b:=S!.boundary(m,k);
    for h in [1..Q] do
      Add(M,D.wordToVec(b,m-1,h));
    od;
  od;
  if M=[] then
    D.solve[m]:=rec(pcols:=[], vectors:=[], coeffs:=[]);
  else
    ConvertToMatrixRep(M,p);
    E:=SemiEchelonMatTransformation(M);
    pcols:=[];
    for c in [1..Length(E.heads)] do
      if E.heads[c]>0 then pcols[E.heads[c]]:=c; fi;
    od;
    D.solve[m]:=rec(pcols:=pcols, vectors:=E.vectors, coeffs:=E.coeffs);
  fi;
fi;
return D.solve[m];
end;

## Coordinate permutation of S_m for left translation by q: the entry
## at (k,h) of u moves to (k,q*h), i.e. translated u = u{D.perm(q,m)}.
D.perms:=[];
D.perm:=function(q,m)
local L, Linv, k, perm;
if not IsBound(D.perms[m+1]) then D.perms[m+1]:=[]; fi;
if not IsBound(D.perms[m+1][q]) then
  L:=D.lt(q);
  Linv:=[]; Linv{L}:=[1..Q];
  perm:=[];
  for k in [0..S!.dimension(m)-1] do
    Append(perm,k*Q+Linv);
  od;
  D.perms[m+1][q]:=perm;
fi;
return D.perms[m+1][q];
end;

## Homotopy of S on the basis element (k,h) of S_m, as a sparse vector
## [positions, coefficients in [1..p-1]] of S_(m+1); cached.
D.hcache:=[];
D.hom:=function(m,k,h)
local w;
if not IsBound(D.hcache[m+1]) then D.hcache[m+1]:=[]; fi;
if not IsBound(D.hcache[m+1][k]) then D.hcache[m+1][k]:=[]; fi;
if not IsBound(D.hcache[m+1][k][h]) then
  w:=S!.homotopy(m,[k,h]);
  D.hcache[m+1][k][h]:=D.sparse(
       List(w,t->(AbsInt(t[1])-1)*Q+t[2]), List(w,t->SignInt(t[1])));
fi;
return D.hcache[m+1][k][h];
end;

## Sparse vector from positions and integer coefficients (any order,
## repeats allowed): sorted positions, coefficients reduced mod p.
D.sparse:=function(P,C)
local P2, C2, i, n, c;
P:=ShallowCopy(P); C:=ShallowCopy(C);
SortParallel(P,C);
P2:=[]; C2:=[]; n:=Length(P); i:=1;
while i<=n do
  c:=C[i];
  while i<n and P[i+1]=P[i] do i:=i+1; c:=c+C[i]; od;
  c:=c mod p;
  if c<>0 then Add(P2,P[i]); Add(C2,c); fi;
  i:=i+1;
od;
return [P2,C2];
end;

S!.AIE_ECM:=D;
return D;
end);
#####################################################################


#####################################################################
InstallGlobalFunction(EquivariantChainMap,
function(arg)
local R, S, f, f_0, p, cR, cS, N, D, Q, one, EltsG, GhomQ, GhomRec,
      IDR, img, lift, ImagesInDegree, map, augmentedMatrix,
      LinearDegree, HomotopyDegree, DenseOfWord, SparseOfWord,
      ToSparse, ToDense, Translate, hasHomotopy, n;

R:=arg[1];
S:=arg[2];
f:=arg[3];
if Length(arg)=4 then f_0:=arg[4];
else f_0:=function(i) return 1; end;
fi;

cR:=EvaluateProperty(R,"characteristic");
cS:=EvaluateProperty(S,"characteristic");
p:=Maximum(cR,cS);
lift:=ValueOption("lift");
hasHomotopy:=IsBound(S!.homotopy) and not S!.homotopy=fail;

if lift="original"
   or not IsPrimeInt(p)
   or (cR>0 and cS>0 and cR<>cS)
   or not IsFinite(S!.group)
   or Order(S!.group)<>Length(S!.elts)
then
  return CallFuncList(HAP_EquivariantChainMapByHomotopy,arg);
fi;

N:=Minimum(EvaluateProperty(R,"length"),EvaluateProperty(S,"length"));
D:=HAP_EquivariantChainMapTargetData(S,p);
if D.ID=fail then
  return CallFuncList(HAP_EquivariantChainMapByHomotopy,arg);
fi;
Q:=D.Q;
one:=D.one;
EltsG:=R!.elts;

## Lifting strategy: "linear" (echelon form of the boundary of S, good
## when S is small, e.g. minimal) or "homotopy" (the contracting
## homotopy of S on sparse vectors, good when S is large but has a cheap
## homotopy, e.g. Anick or ResolutionFiniteGroup). Default: linear
## unless S has a homotopy and |S!.group| * rank(S_m) exceeds 50000 for
## some m <= N.
if lift=fail then
  if hasHomotopy and
     ForAny([0..N],n->Q*S!.dimension(n)>50000) then lift:="homotopy";
  else lift:="linear"; fi;
fi;
if lift="homotopy" and not hasHomotopy then
  Info(InfoWarning,1,"EquivariantChainMap: target has no homotopy; using lift:=\"linear\"");
  lift:="linear";
fi;
if not lift in ["linear","homotopy"] then
  Error("EquivariantChainMap: option lift must be \"linear\", \"homotopy\" or \"original\"");
fi;

## Position in S!.elts of f(R!.elts[i]).
GhomRec:=[];
GhomQ:=function(i)
if not IsBound(GhomRec[i]) then
  GhomRec[i]:=D.pos(ImageElm(f,EltsG[i]));
fi;
return GhomRec[i];
end;

IDR:=Position(EltsG,Identity(R!.group));
if IDR=fail then Add(EltsG,Identity(R!.group)); IDR:=Length(EltsG); fi;

## img[m+1][i] = phi_m(e_i) in S_m coordinates (k-1)*Q+h: a compressed
## GF(p) vector when lift="linear", a sparse vector [positions,
## coefficients] when lift="homotopy".
img:=[];

ToSparse:=function(v)
local P;
P:=PositionsProperty(v,x->not IsZero(x));
return [P,List(v{P},IntFFE)];
end;

ToDense:=function(sv,m)
local v;
v:=ListWithIdenticalEntries(Q*S!.dimension(m),0*one);
v{sv[1]}:=sv[2]*one;
ConvertToVectorRep(v,p);
return v;
end;

## Translate a sparse vector of S_m by the element q.
Translate:=function(sv,q)
local L;
if q=D.ID then return sv; fi;
L:=D.lt(q);
return [List(sv[1],x->x-((x-1) mod Q)-1+L[((x-1) mod Q)+1]), sv[2]];
end;

## phi_m(w) for a word w of R_m (images in degree m known).
DenseOfWord:=function(w,m)
local v, a, c, q, u;
v:=ListWithIdenticalEntries(Q*S!.dimension(m),0*one);
ConvertToVectorRep(v,p);
for a in Collected(w) do
  c:=(a[2]*SignInt(a[1][1])) mod p;
  if c<>0 then
    q:=GhomQ(a[1][2]);
    u:=img[m+1][AbsInt(a[1][1])];
    if q<>D.ID then u:=u{D.perm(q,m)}; fi;
    AddRowVector(v,u,c*one);
  fi;
od;
return v;
end;

SparseOfWord:=function(w,m)
local P, C, a, c, u;
P:=[]; C:=[];
for a in Collected(w) do
  c:=(a[2]*SignInt(a[1][1])) mod p;
  if c<>0 then
    u:=Translate(img[m+1][AbsInt(a[1][1])],GhomQ(a[1][2]));
    Append(P,u[1]); Append(C,c*u[2]);
  fi;
od;
return D.sparse(P,C);
end;

LinearDegree:=function(n)
local T, sol, X, t, x, k, c;
T:=List([1..R!.dimension(n)],j->DenseOfWord(R!.boundary(n,j),n-1));
sol:=D.solver(n);
X:=[];
for t in T do
  ## t = sum_k w_k vectors[k], found by reducing in the order k=1,2,...;
  ## then phi_n(e_j) = sum_k w_k coeffs[k].
  x:=ListWithIdenticalEntries(Q*S!.dimension(n),0*one);
  ConvertToVectorRep(x,p);
  for k in [1..Length(sol.pcols)] do
    c:=t[sol.pcols[k]];
    if not IsZero(c) then
      AddRowVector(t,sol.vectors[k],-c);
      AddRowVector(x,sol.coeffs[k],c);
    fi;
  od;
  if not IsZero(t) then
    Error("EquivariantChainMap: boundary not in the image; S not exact?");
  fi;
  Add(X,x);
od;
return X;
end;

## phi_n(e_j) = h(phi_(n-1)(d e_j)), with h applied entry by entry.
HomotopyDegree:=function(n)
local X, j, t, P, C, i, k, h, u;
X:=[];
for j in [1..R!.dimension(n)] do
  t:=SparseOfWord(R!.boundary(n,j),n-1);
  P:=[]; C:=[];
  for i in [1..Length(t[1])] do
    k:=QuoInt(t[1][i]-1,Q)+1;
    h:=t[1][i]-(k-1)*Q;
    u:=D.hom(n-1,k,h);
    Append(P,u[1]); Append(C,t[2][i]*u[2]);
  od;
  Add(X,D.sparse(P,C));
od;
return X;
end;

ImagesInDegree:=function(m)
local n;
while Length(img)<m+1 do
  n:=Length(img);
  if n=0 then
    img[1]:=List([1..R!.dimension(0)],i->
              D.sparse([(AbsInt(f_0(i))-1)*Q+D.ID],[SignInt(f_0(i))]));
    if lift="linear" then
      img[1]:=List(img[1],sv->ToDense(sv,0));
    fi;
  elif lift="linear" then
    img[n+1]:=LinearDegree(n);
  else
    img[n+1]:=HomotopyDegree(n);
  fi;
od;
return img[m+1];
end;

map:=function(w,m)
local sv, out, i, k;
ImagesInDegree(m);
if lift="linear" then sv:=ToSparse(DenseOfWord(w,m));
else sv:=SparseOfWord(w,m); fi;
out:=[];
for i in [1..Length(sv[1])] do
  k:=QuoInt(sv[1][i]-1,Q)+1;
  Append(out,ListWithIdenticalEntries(sv[2][i],[k,sv[1][i]-(k-1)*Q]));
od;
return out;
end;

## F_p (x) phi_m as a matrix over GF(p) (row j = image of generator j).
augmentedMatrix:=function(m)
local nS, A, v, row, i;
nS:=S!.dimension(m);
if nS=0 then return List([1..R!.dimension(m)],j->[]); fi;
A:=[];
for v in ImagesInDegree(m) do
  if lift="linear" then
    row:=List([0..nS-1],k->Sum(v{[k*Q+1..k*Q+Q]}));
  else
    row:=ListWithIdenticalEntries(nS,0*one);
    for i in [1..Length(v[1])] do
      row[QuoInt(v[1][i]-1,Q)+1]:=row[QuoInt(v[1][i]-1,Q)+1]+v[2][i]*one;
    od;
  fi;
  Add(A,row);
od;
if A=[] then return A; fi;
ConvertToMatrixRep(A,p);
return A;
end;

return Objectify(HapEquivariantChainMap,
	   rec(
	    source:=R,
	    target:=S,
	    mapping:=map,
            augmentedMatrix:=augmentedMatrix,
            imagesInDegree:=ImagesInDegree,
            lift:=lift,
            originalHom:=f,
	    properties:=
	    [["type","equivariantChainMap"],
	     ["characteristic",p]  ]));
end);
#####################################################################
