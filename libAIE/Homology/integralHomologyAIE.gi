#(C) Graham Ellis, 2005-2006

#####################################################################
InstallGlobalFunction(IntegralHomology,
function(X,n)
local
	Homology_Obj,
	Homology_Arr,
	HomologyAsFpGroup, Homology_Obj_Finite, xx, H, HH;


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
Homology_Obj_Finite:=function(C,n)
#For n>0 and H_n(C) finite (which C!.homologyExponent<>0 guarantees):
#H_n(C) is the torsion subgroup of the cokernel of d_{n+1}, because
#C_n/Z_n is free. So a single Smith form D=P*M*Q of the matrix M of d_{n+1}
#(rows = boundaries of the generators of C_{n+1}) gives everything: the
#invariants are the diagonal entries of D other than 0 and 1, the class of
#a cycle v has coordinates v*Q, and row i of Q^-1 is a cycle representing
#the i-th coordinate. No basis of ker d_n is needed.
local M, SNF, dimn, invs, i;

dimn:=C!.dimension(n);
if C!.dimension(n+1)=0 or dimn=0 then
  return rec(invs:=[], Q:=IdentityMat(dimn), tors:=[]);
fi;
M:=List([1..C!.dimension(n+1)],i->ShallowCopy(C!.boundary(n+1,i)));
SNF:=NormalFormIntMat(M,25);    #Smith form, column transform, destructive
invs:=List([1..dimn],i->0);
for i in [1..Minimum(dimn,Length(SNF.normal))] do
  invs[i]:=SNF.normal[i][i];
od;
return rec(invs:=invs,
           Q:=SNF.coltrans,
           tors:=Filtered([1..dimn],i->not invs[i] in [0,1]));
end;
#####################################################################
#####################################################################


HomologyAsFpGroup:=function(C,n)
#Returns rec(fpgroup:=H, h2c:=HhomC, c2h:=ChomH) where H is H_n(C) as an
#abelian pcp group, HhomC(w) is a cycle representing the w-th generator of
#H, and ChomH(v) is the element of H represented by the cycle v.
#(Rewritten Nov 2026: no free groups and no nilpotent quotient. H is
#read off a Smith normal form with transforms.)
local
	IHC, BasisKerd1, Rels, SNF, Q, Qinv, invs, gpos, H, Hgens,
	sem, z1, sol1, HhomC, ChomH, nn, k, i, Qcols,
	EqF, EqG, IHC1, h2cRec;

if not "fpIntHom" in NamesOfComponents(C) then
C!.fpIntHom:=[1..1000];       #SLOPPPY! Some one might ask for 
			      #the 1000-dimensional homology
fi;

if n=0 then nn:=1000; else nn:=n; fi;

if IsInt(C!.fpIntHom[nn]) and IsBound(C!.equivalence) then
#####################################################################
#C!.equivalence = [F,G] is a chain homotopy equivalence F:C->C1, G:C1->C
#(e.g. from ChainComplexEquivalence(C)). Homology is computed on the
#smaller complex C1 and transported along F and G.
EqF:=C!.equivalence[1]!.mapping;
EqG:=C!.equivalence[2]!.mapping;
IHC1:=HomologyAsFpGroup(C!.equivalence[1]!.target,n);
h2cRec:=[];

HhomC:=function(w)      #a cycle of C representing the w-th generator
if not IsBound(h2cRec[w]) then h2cRec[w]:=EqG(IHC1.h2c(w),n); fi;
return h2cRec[w];
end;

ChomH:=function(v)      #the element of H represented by the cycle v of C
return IHC1.c2h(EqF(v,n));
end;

C!.fpIntHom[nn]:=rec(
	    fpgroup:=IHC1.fpgroup,
	    h2c:=HhomC,
	    c2h:=ChomH );
#####################################################################
fi;

if IsInt(C!.fpIntHom[nn]) and n>0 and IsBound(C!.homologyExponent)
   and not C!.homologyExponent=0 then
#####################################################################
#Finite homology: use the cokernel of d_{n+1} (see Homology_Obj_Finite).
IHC:=Homology_Obj_Finite(C,n);
invs:=IHC.invs; Q:=IHC.Q; gpos:=IHC.tors;
H:=AbelianPcpGroup(invs{gpos});
Hgens:=GeneratorsOfGroup(H);
Qcols:=List(gpos,i->List(Q,r->r[i]));   #only the columns that matter
Qinv:=fail;                             #computed when first needed

HhomC:=function(w)      #a cycle representing the w-th generator of H
if Qinv=fail then Qinv:=Q^-1; fi;
return Qinv[gpos[w]];
end;

ChomH:=function(v)      #the element of H represented by the cycle v
local xx, j, x;
xx:=Identity(H);
for j in [1..Length(gpos)] do
  x:=(v*Qcols[j]) mod invs[gpos[j]];
  if x<>0 then xx:=xx*Hgens[j]^x; fi;
od;
return xx;
end;

C!.fpIntHom[nn]:=rec(
	    fpgroup:=H,
	    h2c:=HhomC,
	    c2h:=ChomH );
#####################################################################
fi;

if IsInt(C!.fpIntHom[nn]) then   

IHC:=Homology_Obj(C,n);
BasisKerd1:=IHC.basisKerd1;     #rows: a basis of the cycles Z_n
Rels:=IHC.rels;                 #rows: the boundaries, in that basis
k:=Length(BasisKerd1);

#A cycle v=s*BasisKerd1 has coordinates s. If D=P*Rels*Q is the Smith
#normal form then t=s*Q are coordinates in which the relations are
#t[i]=0 mod invs[i]. Coordinates with invs[i]=1 are dropped.
if Length(Rels)=0 or k=0 then
  Q:=IdentityMat(k); Qinv:=Q;
  invs:=ListWithIdenticalEntries(k,0);
else
  SNF:=SmithNormalFormIntegerMatTransforms(Rels);
  Q:=SNF.coltrans;
  Qinv:=Q^-1;
  invs:=List([1..k],i->0);
  for i in [1..Minimum(k,Length(Rels))] do invs[i]:=SNF.normal[i][i]; od;
fi;
gpos:=Filtered([1..k],i->not invs[i]=1);   #coordinates that survive

H:=AbelianPcpGroup(invs{gpos});
Hgens:=GeneratorsOfGroup(H);

#####################################################################
HhomC:=function(w)      #cycle representing the w-th generator of H
return Qinv[gpos[w]]*BasisKerd1;
end;
#####################################################################

if k=0 then
#####################################################################
ChomH:=function(v)
return Identity(H);
end;
#####################################################################
else
z1:=Zero(BasisKerd1[1][1]);
sol1:=ListWithIdenticalEntries(k,z1);
sem:=SemiEchelonMatTransformationDestructive(1*BasisKerd1);
#####################################################################
ChomH:=function(v)
local vec, sol, t, x, vno, i, j, xx;

vec:=ShallowCopy(v);          #v itself is not altered
sol:=ShallowCopy(sol1);
for i in [1..Length(vec)] do
  vno:=sem.heads[i];
  if vno <> 0 then
    x:=vec[i];
    if x <> z1 then
      AddRowVector(vec, sem.vectors[vno], -x);
      AddRowVector(sol, sem.coeffs[vno], x);
    fi;
  fi;
od;
t:=sol*Q;                     #coordinates adapted to the Smith form
xx:=Identity(H);
for j in [1..Length(gpos)] do
  i:=gpos[j];
  if invs[i]=0 then x:=t[i]; else x:=t[i] mod invs[i]; fi;
  if x<>0 then xx:=xx*Hgens[j]^x; fi;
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
Homology_Arr:=function(f,n)
local
		C,D,ChomD,
		HC, HChomC, ChomHC, IHC,	
		HD, HDhomD, DhomHD, IHD,	
		HChomHD, gensHC, imageGensHC,
		x,a;

C:=f!.source;
D:=f!.target;

#################################### ADDED MARCH 2023
if C!.dimension(n)=0 then
HC:=FreeGroup(0);
fi;
if D!.dimension(n)=0 then
HD:=FreeGroup(0);
fi;
if IsBound(HC) and not IsBound(HD) then
HD:=HomologyAsFpGroup(D);    #NEED TO FIX THIS
fi;
if IsBound(HD) and not IsBound(HC) then
HC:=HomologyAsFpGroup(D);    #AND THIS
fi;
if IsBound(HC) and IsBound(HD) then return
GroupHomomorphismByFunction(HC,HD,x->x);
fi;
####################################

ChomD:=f!.mapping;


IHC:=HomologyAsFpGroup(C,n);

HC:=IHC.fpgroup;

gensHC:=GeneratorsOfGroup(HC);
HChomC:=IHC.h2c;
ChomHC:=IHC.c2h;


IHD:=HomologyAsFpGroup(D,n);

HD:=IHD.fpgroup;
HDhomD:=IHD.h2c;
DhomHD:=IHD.c2h;
imageGensHC:=[];
for x in [1..Length(gensHC)] do
#Append(imageGensHC,[  DhomHD(ChomD(HChomC(x),n))  ]  );
a:=HChomC(x);  #costly
a:=ChomD(a,n); #costly
a:=DhomHD(a);  #not so costly
Append(imageGensHC,[a]);
od;

HChomHD:=GroupHomomorphismByImagesNC(HC,HD,gensHC,imageGensHC);

return HChomHD;
end;
#####################################################################
#####################################################################

if X="HomologyAsFpGroup" then return HomologyAsFpGroup; fi;

if not EvaluateProperty(X,"characteristic")=0 then
Print("ERROR: There is an inconsitency with characteristic of Z. \n");
return fail; fi;

if EvaluateProperty(X,"type")="chainComplex" then
xx:=IntegralHomologyOfChainComplex(X,n);
return xx; fi;

if EvaluateProperty(X,"type")="chainMap" then
H:= IntegralHomologyOfChainComplex(Source(X),n);
if H=[] then HH:=IntegralHomologyOfChainComplex(Source(X),n);
   H:=AbelianGroup(H); HH:=AbelianGroup(HH);
  return GroupHomomorphismByImagesNC(H,HH,[One(H)],[One(HH)]);
fi;
xx:=Homology_Arr(X,n);
return xx; fi;

Print("ERROR: Input should be a chain complex or chain map.\n");
end );
