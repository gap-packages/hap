#(C) 2007 Graham Ellis

#####################################################################
#####################################################################
InstallGlobalFunction(FpGModuleDualBasis,
		function(M)
		local 	
		R, G, Boundary, SortedBoundary,
		one, zero, gens, EltsG, VecToMat,
		MatRep,b,i, BoundToPmat, B,V;

R:=ResolutionFpGModule(M,1);
#The relations between the generators of M.
Boundary:=List( [1..R!.dimension(1)], i-> R!.boundary(1,i));


G:=M!.group;
EltsG:=Elements(G);
gens:=GeneratorsOfFpGModule(M);
one:=Identity(GF(M!.characteristic));
zero:=0*one;

#################################################
VecToMat:=function(v)
local m,i;


m:=[];
for i in [1..Length(v)/Order(G)] do
m[i]:=v{[(i-1)*Order(G)+1..i*Order(G)]};
od;

return m;
end;
#################################################
#################################################
MatRep:=function(g)
local A;
A:=IdentityMat(Order(G));
return (M!.action(g,A)*one);
end;
#################################################

SortedBoundary:=[];
for b in Boundary do
Append(SortedBoundary,[
List([1..R!.dimension(0)], i->List(Filtered(b,x->x[1]=i),y->y[2]))
]);
od;

Unbind(Boundary);

########################################################
BoundToPmat:=function(b)
local PMat, GMat,w,g;

PMat:=[];

for w in [1..R!.dimension(0)] do
GMat:=NullMat(Order(G),Order(G),GF(M!.characteristic));

for g in b[w] do
GMat:=GMat+MatRep(EltsG[g]);
od;

Append(PMat,GMat);
od;

ConvertToMatrixRep(PMat);

return PMat;
end;
########################################################

B:=IdentityMat(R!.dimension(0)*Order(G),GF(M!.characteristic));

for b in SortedBoundary do

B:=SumIntersectionMat(B,NullspaceMat(BoundToPmat(b)))[2];

od;

B:=List(B,b->VecToMat(b));

return 

rec(
freeModule:=FpGModule(IdentityMat(Order(G),GF(M!.characteristic)),G),

basis:=B);
end);
#####################################################################
#####################################################################


#####################################################################
#####################################################################
InstallGlobalFunction(ProjectedFpGModule,
function(M,k)
local
	SE,Hds,A,s,t,G;

G:=M!.group;
s:=1+(k-1)*Order(G);
t:=k*Order(G);


ConvertToMatrixRep(M!.matrix);
SE:=SemiEchelonMat(M!.matrix);
#The vectors of SE with head in column s or later span M_k.
Hds:=Filtered(SE.heads{[s..Length(SE.heads)]},i->i>0);


A:=List(SE.vectors{Hds}, v -> v{[s..t]});
ConvertToMatrixRep(A);
if not Length(A) =0 then
A:=SemiEchelonMat(A).vectors;
fi;

return Objectify(HapFPGModule,
                rec(
                group:=G,
                matrix:=A,
                action:=M!.action,
                dimension:=Length(A),
                ambientDimension:=Order(G),
		characteristic:=M!.characteristic
	        ));

end);
#####################################################################
#####################################################################

#####################################################################
#####################################################################
InstallGlobalFunction(RandomHomomorphismOfFpGModules,
function(M,N)
local
	R, F, B, n, ngens, RowsOfGenerator, Homs, v, h;

if not (M!.group=N!.group and M!.characteristic=N!.characteristic) then
Print("The modules must be over a common group ring.\n");
return fail;
fi;

R:=ResolutionFpGModule(M,1);
F:=GF(M!.characteristic);
B:=N!.matrix;
n:=Length(B);
ngens:=R!.dimension(0);

#A homomorphism sends the i-th generator of M to c_i*B for some vector c_i of
#length n. Vectors c_1, c_2, ... define a homomorphism if and only if these
#images satisfy the relations of M. So the homomorphisms form the null space
#of a matrix with n rows for each generator and a block of columns for each
#relation.

#################################################
RowsOfGenerator:=function(i)
local blocks, j, x, P;

blocks:=[];
for j in [1..R!.dimension(1)] do
P:=0*B;
for x in R!.boundary(1,j) do
if AbsInt(x[1])=i then
P:=P+SignInt(x[1])*N!.action(R!.elts[x[2]],B);
fi;
od;
Add(blocks,P);
od;

return List([1..n],k->Concatenation(List(blocks,P->P[k])));
end;
#################################################

if R!.dimension(1)=0 then
Homs:=IdentityMat(ngens*n,F);
else
Homs:=NullspaceMat(Concatenation(List([1..ngens],RowsOfGenerator)));
fi;

v:=ListWithIdenticalEntries(ngens*n,Zero(F));
for h in Homs do
v:=v+Random(F)*h;
od;

return FpGModuleHomomorphismNC(M,N,
	List([1..ngens],i->v{[(i-1)*n+1..i*n]}*B));

end);
#####################################################################
#####################################################################


#####################################################################
#####################################################################
InstallGlobalFunction(CompositionOfFpGModuleHomomorphisms,
function(g,f)			#homomorphisms f:L->M, g:M->N
local 
	M, N, gens, Ggens, Gimages, h;

if not Source(g)=Target(f) then
Print("Homomorphisms can't be composed.\n");
return fail; fi;

# Write each f(l) as a combination of the G-translates h*m of the
# generators m of M; g maps h*m to h*g(m).
M:=Source(g);
N:=Target(g);
gens:=GeneratorsOfFpGModule(M);
Ggens:=[];
Gimages:=[];
for h in M!.group do
Append(Ggens,M!.action(h,gens));
Append(Gimages,N!.action(h,g!.matrix));
od;

return FpGModuleHomomorphismNC(Source(f),N,
	List(f!.matrix,v->SolutionMat(Ggens,v)*Gimages));

end);
#####################################################################
#####################################################################
