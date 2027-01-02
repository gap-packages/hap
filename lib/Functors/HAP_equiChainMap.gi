#(C) Graham Ellis, 2005-2006

#####################################################################
InstallGlobalFunction(HAP_EquivariantChainMapByHomotopy,
#function(R,S,f)
function(arg)
local 
        R,S,f,f_0,
	HomotopyS, EltsQ, 
	DimensionR,BoundaryR, EltsG, Mult,
	GhomQ, 			#Let f:G-->Q
	GhomQlst,
	Charact,
	map, mapgens, ChainMap, mapgensRec, 
	QisFinite,
	Multmat,
        IDEL,IDELS,
	N,m,i,j,g,AlgRed,BalancedMod,
        f0,pg,zz,q,qq,pos,bool;

R:=arg[1];
S:=arg[2];
f:=arg[3];

DimensionR:=R!.dimension;
BoundaryR:=R!.boundary;
EltsG:=R!.elts;

IDEL:=Position(EltsG,Identity(R!.group));   ##8/02/2012
if IDEL=fail then Add(EltsG,Identity(R!.group)); IDEL:=Length(EltsG);fi;

IDELS:=Position(S!.elts,Identity(S!.group));   ##Dec 2026
if IDELS=fail then Add(S!.elts,Identity(S!.group)); IDELS:=Length(S!.elts);fi;

if Length(arg)=4 then f_0:=arg[4];
else f_0:=function(i) return [1,IDELS]; end;  #this is good for resolutions of Z
fi;

#Here f_0(i) returns the vertex [j,g] to which vertex i is sent, 
#where j could be negative but i is assumed positive. At some point
#we might want to allow f(i) to be a word.

N:=Minimum(EvaluateProperty(R,"length"),EvaluateProperty(S,"length"));
HomotopyS:=S!.homotopy;
EltsQ:=S!.elts;
QisFinite:=false;
if IsFinite(S!.group) and Order(S!.group)<10^6 then
	if Order(S!.group)=Length(S!.elts) then QisFinite:=true; fi;
fi;     #Changed and deleted things here   December 2024

mapgensRec:=[];
for m in [0..N] do
mapgensRec[m+1]:=[];
for i in [1..DimensionR(m)] do
mapgensRec[m+1][i]:=[];
od;
od;

#if false then      
if QisFinite then
#####################################################################
GhomQ:=function(i)
#return Position(EltsQ,Image(f,EltsG[i]));
return Position(EltsQ,ImageElm(f,EltsG[i]));   #Added Jan 2012
end;
#####################################################################
if IsFinite(R!.group) then
GhomQlst:=List([1..Order(R!.group)],GhomQ);
#####################################################################
GhomQ:=function(i)
return GhomQlst[i];
end;
#####################################################################
fi;
else
#####################################################################
GhomQ:=function(i)
local p,Eltq;
#Eltq:=Image(f,EltsG[i]);
Eltq:=ImageElm(f,EltsG[i]);   #Added Jan 2012
p:= Position(EltsQ,Eltq);
if p=fail then Add(EltsQ,Eltq); ##Changed!
p:=Length(EltsQ); fi;
return p;
end;
#####################################################################
fi;

if QisFinite then
#####################################################################
Mult:=function(i,j)
return Position(EltsQ,EltsQ[i]*EltsQ[j]);
end;
#####################################################################
if N*Order(S!.group)<400  then
Multmat:=[];
for i in [1..Order(S!.group)] do
Multmat[i]:=[];
for j in [1..Order(S!.group)] do
Multmat[i][j]:=Mult(i,j);
od;
od;
#####################################################################
Mult:=function(i,j)
return Multmat[i][j];
end;
#####################################################################
fi;
else 
#####################################################################
Mult:=function(i,j)
local p,Eltq;
Eltq:=EltsQ[i]*EltsQ[j];
p:= Position(EltsQ,Eltq);
if p=fail then Add(EltsQ,Eltq); ##changed!
p:=Length(EltsQ); fi;
return p;
end;
#####################################################################
fi;

#if IsBound(EltsQ!.mult) then Mult:=EltsQ!.mult; fi;

Charact:=Maximum(EvaluateProperty(R,"characteristic"),
                 EvaluateProperty(S,"characteristic"));

## December 2026: option modulus := q (a prime power) lifts the chain map
## mod q, i.e. a chain map Z/q (x) R --> Z/q (x) S, with coefficients kept
## mod q by AlgebraicReduction(w,q). Allowed when R and S have
## characteristic 0 or a multiple of q. Any two lifts are chain homotopic,
## so the maps induced on homology with Z/q coefficients are the same.
if IsPosInt(ValueOption("modulus")) and ValueOption("modulus")>1 then
  if ForAll([R,S], X->EvaluateProperty(X,"characteristic")=0 or
       EvaluateProperty(X,"characteristic") mod ValueOption("modulus")=0) then
    Charact:=ValueOption("modulus");
  fi;
fi;

## a coefficient c mod Charact, as -Charact/2 < c <= Charact/2, so that
## MultiplyWord makes as few copies as possible (for -1 one copy, not
## Charact-1)
BalancedMod:=function(c)
  c:=c mod Charact;
  if 2*c>Charact then c:=c-Charact; fi;
  return c;
end;

if Charact=0 then AlgRed:=AlgebraicReduction;      # was: not IsPrime(Charact)
else
AlgRed:=function(v) return AlgebraicReduction(v,Charact); end;
fi;

#####################################################################
mapgens:=function(x,m)
local z,u,a,y;

if not IsBound(mapgensRec[m+1][AbsoluteValue(x[1])][x[2]]) then

if not x[2]=IDEL then
############################
y:=ShallowCopy(mapgens([x[1],IDEL],m));

Apply(y,b->[b[1],Mult(GhomQ(x[2]),b[2])]);

if x[2]<10000 then     
	if x[1]>0 then mapgensRec[m+1][AbsoluteValue(x[1])][x[2]]:=y;
	else
	mapgensRec[m+1][AbsoluteValue(x[1])][x[2]]:=NegateWord(y);
	fi;
fi;
#############################

return y;
fi;
   if m=0 then 
   #u:=[[SignInt(x[1]),GhomQ(x[2])]]; 
   f0:=f_0(AbsInt(x[1]));
   if f0[2]<>IDELS then
      g:=S!.elts[GhomQ(x[2])]*S!.elts[f0[2]];
      pg:=Position(S!.elts,g);
         if pg=fail then Add(S!.elts,g); pg:=Length(S!.elts); fi;
      u:=[[SignInt(x[1])*f0[1], pg ]];   #Changed DEC 2026
   else
      u:=[[SignInt(x[1])*f0[1], GhomQ(x[2]) ]];   #Changed August 2026
   fi;
      if x[1]>0 then
      mapgensRec[m+1][x[1]][x[2]]:=u;
      else
      mapgensRec[m+1][AbsoluteValue(x[1])][x[2]]:=NegateWord(u);
      fi;

   return u;
   fi;

   if m>0 then y:=StructuralCopy(BoundaryR(m,x[1]));
   z:=map(y,m-1);

   u:=[];

##########################

zz:=Collected(z);

bool:=false;  #becomes true if One(Q) is a coefficient, then translate
##################################################
if zz<>[] then
   for a in zz do
      if EltsQ[a[1][2]]=One(EltsQ[a[1][2]]) then bool:=true; break; fi;
   od;
  
   if bool then q:=IDELS; qq:=IDELS;
   else 
      q:=zz[1][1][2];
      qq:=EltsQ[q]^-1;
      pos:=Position(EltsQ,qq);
      if pos=fail then Add(EltsQ,qq); qq:=Length(EltsQ); else qq:=pos; fi;
   fi;
fi;
##################################################
      
if Charact=0 then
      if bool then
      ##########################################################
      for a in zz do
         Append(u,MultiplyWord(a[2],
         List(HomotopyS(m-1,a[1]),
               t->[t[1],Mult(GhomQ(x[2]),t[2])]) ));
      od;
      ##########################################################
      else
      ##########################################################
      for a in zz do
         Append(u,MultiplyWord(a[2],
         List(HomotopyS(m-1,[a[1][1],Mult(qq,a[1][2])]), 
               t->[t[1],Mult(q,Mult(GhomQ(x[2]),t[2]))]) ));
      od;
      ##########################################################
      fi;

else

      if bool then
      ##########################################################
      for a in zz do
         Append(u,MultiplyWord(BalancedMod(a[2]),
         List(HomotopyS(m-1,a[1]),
               t->[t[1],Mult(GhomQ(x[2]),t[2])]) ));
      od;
      ##########################################################
      else
      ##########################################################
      for a in zz do
         Append(u,MultiplyWord(BalancedMod(a[2]),
         List(HomotopyS(m-1,[a[1][1],Mult(qq,a[1][2])]),
               t->[t[1],Mult(q,Mult(GhomQ(x[2]),t[2]))]) ));
      od;
      ##########################################################
      fi;

fi;
#########################

u:=AlgRed(u);
      if x[1]>0 then
            mapgensRec[m+1][x[1]][x[2]]:=u;
      else
      mapgensRec[m+1][AbsoluteValue(x[1])][x[2]]:=NegateWord(u);
      fi;

      return  u;
   fi;

else if x[1]>0 then return mapgensRec[m+1][AbsoluteValue(x[1])][x[2]];
else return NegateWord(mapgensRec[m+1][AbsoluteValue(x[1])][x[2]]); fi;
fi;

end;
#####################################################################

#####################################################################
map:=function(w,m)
local a, u,v,x,y,z;

v:=Collected(w);

if Charact=0 then

Apply(v,x->MultiplyWord(x[2],  mapgens(x[1],m)));


else
Apply(v,x->MultiplyWord(BalancedMod(x[2]),  mapgens(x[1],m)));
fi;

v:= Concatenation(v);

return AlgRed(v);
end;
#####################################################################


if EvaluateProperty(R,"characteristic")>0
   and
   EvaluateProperty(S,"characteristic")>0
   and
   not EvaluateProperty(R,"characteristic")=
         EvaluateProperty(S,"characteristic")
then Charact:=1;
fi;

return Objectify(HapEquivariantChainMap,
	   rec(
	    source:=R,
	    target:=S,
	    mapping:=map,
            originalHom:=f,
	    properties:=
	    [["type","equivariantChainMap"],
	     ["characteristic",Charact]  ]));
end);
#####################################################################

