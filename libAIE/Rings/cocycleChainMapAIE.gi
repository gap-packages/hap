#(C) Graham Ellis, 2005-2006

#####################################################################
#####################################################################
InstallGlobalFunction(CR_ChainMapFromCocycle,
function(R,f,p,n)
local 
	BoundaryR, HomotopyR, EltsG, Mult, MultRec,
	Collect, mapgens, mapgensRec, ChainMap, IDEN;

#Dec 2026: inside this function an element of R_m is a list of triples
#[e,g,c], meaning c times the e-th free generator times EltsG[g], with each
#pair [e,g] occurring once. The old code repeated a term |c| times, and
#these words became very long. The output is still an ordinary word.

BoundaryR:=R!.boundary;
HomotopyR:=R!.homotopy;
EltsG:=R!.elts;
IDEN:=Position(EltsG,Identity(R!.group));  #Added August 2014
if IDEN=fail then                   #
Add(EltsG,Identity(R!.group));      #
IDEN:=Length(EltsG);                #
fi;                                 #

mapgensRec:=List([0..n],m->[]);     #filled on demand
MultRec:=[];                        #

#####################################################################
Mult:=function(i,j)
local pos;
if not IsBound(MultRec[i]) then MultRec[i]:=[]; fi;
if not IsBound(MultRec[i][j]) then
pos:=Position(EltsG,EltsG[i]*EltsG[j]);
if pos=fail then Add(EltsG,EltsG[i]*EltsG[j]); pos:=Length(EltsG); fi;
MultRec[i][j]:=pos;
fi;
return MultRec[i][j];
end;
#####################################################################

#####################################################################
Collect:=function(L)		#Adds coefficients of equal terms.
local A,x,k;
Sort(L);
A:=[]; k:=0;
for x in L do
if k>0 and A[k][1]=x[1] and A[k][2]=x[2] then 
A[k][3]:=A[k][3]+x[3];
else 
k:=k+1; A[k]:=ShallowCopy(x); 
fi;
od;
return Filtered(A,x->not x[3]=0);
end;
#####################################################################

#####################################################################
mapgens:=function(i,m)		#Image in R_m of the i-th generator of R_{p+m}.
local u,v,x,y,s;

if IsBound(mapgensRec[m+1][i]) then return mapgensRec[m+1][i]; fi;

if m=0 then 
u:=Collect([[1,IDEN,f[i]]]);
else
v:=[];
for x in BoundaryR(p+m,i) do
s:=SignInt(x[1]);
for y in mapgens(AbsInt(x[1]),m-1) do
Add(v,[y[1],Mult(x[2],y[2]),s*y[3]]);
od;
od;
v:=Collect(v);

u:=[];
for x in v do
for y in HomotopyR(m-1,[x[1],x[2]]) do
Add(u,[AbsInt(y[1]),y[2],SignInt(y[1])*x[3]]);
od;
od;
u:=Collect(u);
fi;

mapgensRec[m+1][i]:=u;
return u;
end;
#####################################################################

#####################################################################
ChainMap:=function(w)		#R_{p+n}-->R_n
local u,v,x,y,s;
v:=[];
for x in w do
s:=SignInt(x[1]);
for y in mapgens(AbsInt(x[1]),n) do
Add(v,[y[1],Mult(x[2],y[2]),s*y[3]]);
od;
od;

u:=[];
for y in Collect(v) do
for s in [1..AbsInt(y[3])] do
Add(u,[SignInt(y[3])*y[1],y[2]]);
od;
od;
return u;
end;
#####################################################################

return ChainMap;
end);
#####################################################################
#####################################################################
