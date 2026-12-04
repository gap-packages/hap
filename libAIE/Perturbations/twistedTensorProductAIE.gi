#(C) Graham Ellis, 2005-2006

#####################################################################
InstallGlobalFunction(TwistedTensorProduct,
function(R,S,EhomG,GmapE,NhomE,NEhomN,EltsE,Mult,InvE,E)
local   
		DimensionR,BoundaryR,HomotopyR,
		DimensionS,BoundaryS,HomotopyS,
		Dimension,Boundary,Homotopy,
                FilteredLength, FilteredDimension, 
		DimPQ,DimPQrec,
		Int2Pair, Pair2Int,
		Htpy, HtpyRecord, CompHtpy,
		Del, CompDel, DelRecord,
                srtfn,
		NormVec, Word2Vec, Vec2Word, NegVec, MultE, DelVec, HtpyVec,
		PseudoBoundary,
		Charact,
		AddWrds, AddLst,
		i,j,k,l,n,p,q,r,rr,grp,dl, 
				######Remaining variables are concerned
				######with the contracting homotopy.
		Int2Vector,
		Vector2Int,
		HorizontalBoundaryGen,
		HorizontalBoundaryWord,
		HomotopyGradedGen,
		EmapN,
		HomotopyRec,
		Homtpy,
		HomotopyOfWord,
		FinalHomotopy,
		HorizontalPseudoBoundary,
		SMALL,SizeE,BoolE,MT,
#################################
AbsInt,                         #
SignInt;                        #
                                #
AbsInt:=AbsInt_HAP;             #
SignInt:=SignInt_HAP;           #
#################################
		
SMALL:=2^12;
if Order(S!.group) >SMALL  then SizeE:=Order(S!.group); fi;
if Order(R!.group) >SMALL
 then SizeE:=Order(R!.group); fi;
if not IsBound(SizeE) then
SizeE:=Order(R!.group)*Order(S!.group);
fi;

BoolE:=SizeE<=SMALL and Size(R!.group)=Size(R!.elts)
and Size(S!.group)=Size(S!.elts);

#################################
if BoolE then
MT:=[];
#for i in [1..SizeE] do
for i in [1..Length(EltsE)] do
MT[i]:=[];
#for j in [1..SizeE] do
for j in [1..Length(EltsE)] do
MT[i][j]:=Mult(i,j);
od;
od;
fi;
#################################

DimensionR:=R!.dimension;
DimensionS:=S!.dimension;
BoundaryR:=R!.boundary;
BoundaryS:=S!.boundary;
HomotopyR:=R!.homotopy;
HomotopyS:=S!.homotopy;
n:=Minimum(EvaluateProperty(R,"length"),EvaluateProperty(S,"length"));

if EvaluateProperty(R,"characteristic")=0
and EvaluateProperty(S,"characteristic")=0
then Charact:=EvaluateProperty(R,"characteristic");
fi;

if EvaluateProperty(R,"characteristic")=0
and EvaluateProperty(S,"characteristic")>0
then Charact:=EvaluateProperty(S,"characteristic");
fi;

if EvaluateProperty(R,"characteristic")>0
and EvaluateProperty(S,"characteristic")=0
then Charact:=EvaluateProperty(R,"characteristic");
fi;

if EvaluateProperty(R,"characteristic")>0
and EvaluateProperty(S,"characteristic")>0
then Charact:=Product(Intersection([
DivisorsInt(EvaluateProperty(R,"characteristic")),
DivisorsInt(EvaluateProperty(S,"characteristic"))
]));
fi;


if Charact=0 then AddWrds:=AddFreeWords; else
	AddWrds:=function(v,w)
	return AddFreeWordsModP(v,w,Charact);
	end;
fi;

#####################################################################
AddLst:=function(v,SM)
local x,ab;

for x in v do
if not IsBound(SM[x[2]]) then SM[x[2]]:=[]; fi;
ab:=AbsInt(x[1]);
if not IsBound(SM[x[2]][ab]) then
        SM[x[2]][ab]:=[ab,x[2]];
else
Unbind(  SM[x[2]][ab]);
fi;
od;

end;
#####################################################################


#####################################################################
Dimension:=function(i)
local D,j;

if i=0 then return 1; fi;

D:=0;

for j in [0..i] do
D:=D+DimensionR(j)*DimensionS(i-j);
od;

return D; 


end;
#####################################################################

DimPQrec:=List([1..n+1],i->[]);
#####################################################################
DimPQ:=function(p,q)
local D,j;

if (p<0) or (q<0) then return 0; fi;
if not IsBound(DimPQrec[p+1][q+1]) then 
D:=0;
for j in [0..q] do
D:=D+DimensionR(p+q-j)*DimensionS(j);
od;
DimPQrec[p+1][q+1]:=D;
fi;
return DimPQrec[p+1][q+1];
end;
#####################################################################

#####################################################################
Int2Pair:=function(i,p,q)       #Assume that x<=DimR(p)*DimS(q).
local s,r,x;
                           	#The idea is that the generator f_i in F
				#corresponds to a tensor (e_r x e_s)
x:=AbsInt(i)-DimPQ(p+1,q-1);     #with e_r in R_p, e_s in S_q. If we
s:= x mod DimensionS(q);                #input i we get output [r,s].
r:=(x-s)/DimensionS(q);

if s=0 then return [SignInt(i)*r,DimensionS(q)];
else return [SignInt(i)*(r+1),s]; fi;

end;
#####################################################################

#####################################################################
Pair2Int:=function(x,p,q)
local y;                        #Pair2Int is the inverse of Int2Pair.

y:=[AbsInt(x[1]),AbsInt(x[2])];
return
SignInt(x[1])*SignInt(x[2])*((y[1]-1)*DimensionS(q)+y[2]+DimPQ(p+1,q-1));


end;
#####################################################################

#####################################################################
##  Internal representation (November 2026).
##
##  Inside this function an element of a free ZE-module is a "vector":
##  a list of triples [i, g, c] meaning  c * EltsE[g] * e_i  (i > 0),
##  sorted by [i, g], with each [i, g] at most once and c <> 0 (reduced
##  mod Charact when Charact > 0).  Cancellation is arithmetic on c,
##  done once per composite by sorting and merging, instead of a search
##  for each term (AddFreeWords).  HAP words are produced only for the
##  stored boundaries (PseudoBoundary, HorizontalPseudoBoundary), so the
##  returned resolution and the contracting homotopy below are as before.
#####################################################################

#####################################################################
NormVec:=function(acc)      # sort, merge equal [i,g], drop zeros
local out, i, a, g, c, m;
m:=Length(acc);
if m=0 then return []; fi;
Sort(acc);
out:=[]; i:=1;
while i<=m do
   a:=acc[i][1]; g:=acc[i][2]; c:=0;
   while i<=m and acc[i][1]=a and acc[i][2]=g do
      c:=c+acc[i][3]; i:=i+1;
   od;
   if Charact>0 then c:=c mod Charact; fi;
   if c<>0 then Add(out,[a,g,c]); fi;
od;
return out;
end;
#####################################################################

#####################################################################
Word2Vec:=function(w)       # HAP word -> vector
return NormVec(List(w,x->[AbsInt(x[1]),x[2],SignInt(x[1])]));
end;
#####################################################################

#####################################################################
Vec2Word:=function(v)       # vector -> HAP word (coefficient c as |c| copies)
local w, x, c, k;
w:=[];
for x in v do
   c:=x[3];
   if Charact>2 and c>Charact/2 then c:=c-Charact; fi;
   for k in [1..AbsInt(c)] do Add(w,[SignInt(c)*x[1],x[2]]); od;
od;
return w;
end;
#####################################################################

#####################################################################
NegVec:=function(v)
if Charact>0 then
   return List(v,x->[x[1],x[2],(-x[3]) mod Charact]);
fi;
return List(v,x->[x[1],x[2],-x[3]]);
end;
#####################################################################

if BoolE then
   MultE:=function(i,j) return MT[i][j]; end;
else
   MultE:=Mult;
fi;

HtpyRecord:=[];
for p in [0..n] do
HtpyRecord[p+1]:=[];
for q in [0..n-p] do
HtpyRecord[p+1][q+1]:=[];
for j in [1..DimPQ(p,q)] do
HtpyRecord[p+1][q+1][j]:=[];
od;
od;
od;

#####################################################################
##  HtpyVec(p,q,a,g): the vertical homotopy on EltsE[g]*e_a (a>0), as a
##  vector; memoised on (a,g).
#####################################################################
HtpyVec:=function(p,q,a,g)
local tensor, t, gg, r;
if not IsBound(HtpyRecord[p+1][q+1][a][g]) then
   tensor:=Int2Pair(a,p,q);
   t:=GmapE(EhomG(g));
   gg:=NEhomN(MultE(InvE(t),g));
   r:=HomotopyS(q,[tensor[2],gg]);
   r:=List(r,y->[AbsInt(Pair2Int([tensor[1],y[1]],p,q+1)),
                 MultE(t,NhomE(y[2])),
                 SignInt(y[1])]);
   HtpyRecord[p+1][q+1][a][g]:=NormVec(r);
fi;
return HtpyRecord[p+1][q+1][a][g];
end;
#####################################################################

#####################################################################
CompHtpy:=function(p,q,b)   # b a vector; returns a vector
local acc, x, y, c;
acc:=[];
for x in b do
   c:=x[3];
   for y in HtpyVec(p,q,x[1],x[2]) do
      Add(acc,[y[1],y[2],c*y[3]]);
   od;
od;
return NormVec(acc);
end;
#####################################################################

#####################################################################
CompDel:=function(k,p,q,b)  # b a vector; returns a vector
local acc, x, y, c, g;
acc:=[];
for x in b do
   c:=x[3]; g:=x[2];
   for y in DelVec(k,p,q,x[1]) do
      Add(acc,[y[1],MultE(g,y[2]),c*y[3]]);
   od;
od;
return NormVec(acc);
end;
#####################################################################

DelRecord:=[];
for l in [0..n] do
DelRecord[l+1]:=[];
for p in [0..n] do
DelRecord[l+1][p+1]:=[];
for q in [0..n-p] do
DelRecord[l+1][p+1][q+1]:=[];
od;
od;
od;

#####################################################################
##  DelVec(k,p,q,x): the k-th component of the perturbed differential on
##  the generator x>0 of filtration degree (p,q), as a vector; memoised.
#####################################################################
DelVec:=function(k,p,q,x)
local b, i, r, v, tensor;

if IsBound(DelRecord[k+1][p+1][q+1][x]) then
   return DelRecord[k+1][p+1][q+1][x];
fi;

tensor:=Int2Pair(x,p,q);
v:=[];

if k=0 then
   b:=BoundaryS(q,tensor[2]);
   v:=NormVec(List(b,y->[AbsInt(Pair2Int([tensor[1],y[1]],p,q-1)),
                         NhomE(y[2]), SignInt(y[1])]));

elif k=1 then
   if q=0 then
      if p>0 then
         b:=BoundaryR(p,-tensor[1]);
         v:=NormVec(List(b,y->[AbsInt(Pair2Int([y[1],tensor[2]],p-1,q)),
                               GmapE(y[2]), SignInt(y[1])]));
      fi;
   else
      if p>0 then
         v:=CompHtpy(p-1,q-1,CompDel(1,p,q-1,NegVec(DelVec(0,p,q,x))));
      fi;
   fi;

else
   if p>(k-1) then
      r:=[];
      for i in [1..k] do
         Append(r,CompDel(i,p-k+i,q+k-i-1,NegVec(DelVec(k-i,p,q,x))));
      od;
      v:=CompHtpy(p-k,q+k-2,NormVec(r));
   fi;
fi;

DelRecord[k+1][p+1][q+1][x]:=v;
return v;
end;
#####################################################################

#####################################################################
##  Del(k,p,q,x) on a signed generator, as a HAP word (kept for
##  compatibility; not used below).
#####################################################################
Del:=function(k,p,q,x)
if x>0 then return Vec2Word(DelVec(k,p,q,x)); fi;
return Vec2Word(NegVec(DelVec(k,p,q,-x)));
end;
#####################################################################

PseudoBoundary:=[];
HorizontalPseudoBoundary:=[];
for k in [1..n] do
PseudoBoundary[k]:=[];
HorizontalPseudoBoundary[k]:=[];
   for q in [0..k] do
   p:=k-q;
      for j in [DimPQ(p+1,q-1)+1..DimPQ(p,q)] do
      r:=[]; rr:=[];
         for l in [0..p] do
         dl:=DelVec(l,p,q,j);
         Append(r,dl);
         if l>0 then Append(rr,dl); fi;
         od;
         Add(PseudoBoundary[k],[Vec2Word(NormVec(r)),p]);    #I'm pretty sure it's p and not q
         Add(HorizontalPseudoBoundary[k],Vec2Word(NormVec(rr)));
      od;
  od;
od;


#####################################################################
Boundary:=function(k,j)
if k=0 then return [];
else
	if SignInt(j)=1 then return PseudoBoundary[k][j][1];
	else return NegateWord(PseudoBoundary[k][-j][1]);
	fi;
fi;
end;
#####################################################################


#######START WORKING ON THE CONTRACTING HOMOTOPY####################

#####################################################################
EmapN:=function(x)

#return NEhomN(Mult(x,InvE(GmapE(EhomG(x))))); 
return NEhomN(Mult(InvE(GmapE(EhomG(x))),x)); #Added 9th March 2011

end;
#####################################################################



#####################################################################
Int2Vector:=function(k,j)
local tmp,p,q;

p:=k;q:=0;
while j>=DimPQ(p,q)+1 do
p:=p-1;q:=q+1;
od;                             #p,q are now computed from k,j

tmp:=Int2Pair(j,p,q);

return [p,q,tmp[1],tmp[2]];
end;
#####################################################################

#####################################################################
Vector2Int:=function(p,q,r,s)
return Pair2Int([r,s],p,q);
end;
#####################################################################


#####################################################################
HorizontalBoundaryGen:=function(k,y)
local horizontal;

if k=0 then return [];
else
        if SignInt(y[1])=1 then horizontal:=ShallowCopy(
	HorizontalPseudoBoundary[k][y[1]]);
        else horizontal:=NegateWord(ShallowCopy(
	HorizontalPseudoBoundary[k][-y[1]]));
        fi;
fi;

Apply(horizontal,x->[x[1],Mult(y[2],x[2])]);

return horizontal;
end;
#####################################################################

#####################################################################
HorizontalBoundaryWord:=function(n,w)
local x, bnd;

bnd:=[];
for x in w do
Append(bnd,HorizontalBoundaryGen(n,x));
od;
return bnd;

end;
#####################################################################

#####################################################################
HomotopyGradedGen:=function(g,p,q,r,s,bool)    #Assume EltsE[g] exists!
local aa,hty, hty1, Eg, Eg1, Eg2, g1, g2;       #bool=true for vertical homotopy
#This function seems to work! But I should really check the maths again!!

#Eg:=EltsE[g];
#Eg1:=Image(EhomG,Eg);
#Eg2:=Image(EmapN,Eg);
#g2:=Position(S!.elts,Eg2);
#g1:=Position(R!.elts,Eg1);
#Eg1:=Image(GmapE,Eg1);
#Eg2:=Image(NhomE,Eg2);

g1:=EhomG(g);
g2:=EmapN(g);
Eg1:=GmapE(g1);
Eg2:=NhomE(g2);



hty:=HomotopyS(q,[s,g2]);
#Apply(hty,x->[ Vector2Int(p,q+1,r,x[1]), Image(NhomE,S!.elts[x[2]])]);
#Apply(hty,x->[ x[1], Elts2Int(Eg1*x[2])]);
Apply(hty,x->[ Vector2Int(p,q+1,r,x[1]), NhomE(x[2])]);
Apply(hty,x->[ x[1], Mult(Eg1,x[2])]);


if (p=0 and q>0) or bool then return hty; fi;

if p>0 then
hty1:=HomotopyOfWord(p+q,ShallowCopy(HorizontalBoundaryWord(p+q+1,hty)),false);
Append(hty, NegateWord(hty1));
fi;

if q>0 then return hty; fi;


hty1:=HomotopyR(p,[r,g1]);
#Apply(hty1,x->[ Vector2Int(p+1,q,x[1],s), Image(GmapE,R!.elts[x[2]])]);
#Apply(hty1,x->[ x[1], Elts2Int(x[2])]); #Here
Apply(hty1,x->[ Vector2Int(p+1,q,x[1],s), GmapE(x[2])]);


hty1:=NegateWord(hty1); ####added
Append(hty,hty1);


hty1:=HomotopyOfWord(p+q,ShallowCopy(HorizontalBoundaryWord(p+q+1,hty1)),true);

Append(hty,NegateWord(hty1)); #I think this term is always zero and not 
                              #necessary.


hty1:=HomotopyOfWord(p+q,ShallowCopy(HorizontalBoundaryWord(p+q+1,hty1)),false);

Append(hty,hty1);       #I think this perturbation term is always zero and
                        #thus not necessary.
return hty;
end;
#####################################################################

#####################################################################
Homtpy:=function(n,x,bool)
local vec,a;


a:=AbsInt(x[1]);
vec:=Int2Vector(n,a);
if SignInt(x[1])=1 then
return HomotopyGradedGen(x[2],vec[1],vec[2],vec[3],vec[4],bool);
else
return NegateWord(HomotopyGradedGen(x[2],vec[1],vec[2],vec[3],vec[4],bool));
fi;
end;
#####################################################################

#####################################################################
HomotopyOfWord:=function(n,w,bool)
local x, hty;

hty:=[];
for x in w do
Append(hty,Homtpy(n,x,bool));
od;
return hty;

end;
#####################################################################

#HomotopyRec:=[];
#for i in [1..n] do  #n=Length
#HomotopyRec[i]:=[];
#for j in [1..Dimension(i-1)] do
#HomotopyRec[i][j]:=[];
#od;od;


#####################################################################
FinalHomotopy:=function(n,x)
return Homtpy(n,x,false);
end;
#####################################################################

if HomotopyR=fail or HomotopyS=fail then
FinalHomotopy:=fail;
fi;


#########FINISHED WORKING ON THE CONTRACTING HOMOTOPY##############
#grp:=Group(EltsE);
grp:=E;



################spectral sequence requirements##################

FilteredLength:=Length(R);
Add(PseudoBoundary,[]);
##################################################
FilteredDimension:=function(r,i)
return Length(Filtered(List(PseudoBoundary[i],x->x[2]),y->y<=r));
end;
##################################################


return Objectify(HapResolution,
	    rec(
	    dimension:=Dimension, 
            filteredDimension:=FilteredDimension,
	    boundary:=Boundary, 
	    homotopy:=FinalHomotopy, 
	    elts:=EltsE, 
	    group:=grp,
	    vectorToInt:=Vector2Int,
	    intToVector:=Int2Vector,
            pseudoBoundary:=PseudoBoundary,
	    properties:=
	    [["type","resolution"],
	     ["length",n],
             ["filtration_length",FilteredLength],
             ["initial_inclusion",false],
	     ["characteristic",Charact],
	     ["isTwistedTensorProduct",true]
	      ]));
	     
end);
#####################################################################

