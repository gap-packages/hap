if false then 
#####################################################################
#####################################################################
InstallGlobalFunction(HomologyPrimePart,
function(C,n,p)
local
         M2, Smith, Divs,  Dimension, Boundary,
                i;

if n <0 then return false; fi;

Dimension:=C!.dimension;
Boundary:=C!.boundary;

#######################
M2:=[];
for i in [1..Dimension(n+1)] do
M2[i]:=Boundary(n+1,i);
od;

ConvertToMatrixRep(M2);
Divs:=ElementaryDivisorsPPartRk(M2,p);
M2:=0;
Smith:=[];
for i in [1..Length(Divs)-1] do
Append(Smith,ListWithIdenticalEntries(Divs[i]-Divs[i+1] ,p^i));
od;

#######################

return Smith ;

end);
#####################################################################
#####################################################################
fi;

#####################################################################
##  HomologyPrimePart(C, n, p [, e])
##
## A version of the above function that optionally inputs the exponent e.
## It is assumed that the homology is finite (no infinite summands).

InstallGlobalFunction(HomologyPrimePart,
function(arg)
local C, n, p, e, Dimension, Boundary, rk, k, M2, Divs, Smith, i;

C:=arg[1]; n:=arg[2]; p:=arg[3];
if n<0 then return false; fi;
Dimension:=C!.dimension;
Boundary:=C!.boundary;
if Dimension(n+1)=0 then return []; fi;

#######################
M2:=[];
for i in [1..Dimension(n+1)] do
   M2[i]:=Boundary(n+1,i);
od;

if Length(arg)>3 then
   e:=arg[4];
   if n=0 or e=0 then return []; fi;           # H_0 = Z;  p does not divide |G|
   if n=Length(C) then                         # H_n can't be computed
      Print("Warning: Homology is assumed to be finite.\n");
      return [];
   fi;
   rk:=Dimension(0)-1;                         # rank d_1, since H_0 = Z
   for k in [1..n] do rk:=Dimension(k)-rk; od; # now rk = rank d_{n+1}
   if rk=0 then return []; fi;
   # use EDIM's compiled kernel function when it is available and
   # p^(e+1) is small enough for it (EDIM manual: p^(e+1) < 2^(b-4) and
   # (p^(e+1)-1)(p-1) < 2^b, b = 32 or 64); otherwise the GAP version
   if IsBoundGlobal("ElementaryDivisorsPPartRkExpSmall")
      and p^(e+1) < 2^(GAPInfo.BytesPerVariable*8-4)
      and (p^(e+1)-1)*(p-1) < 2^(GAPInfo.BytesPerVariable*8) then
      Divs:=ValueGlobal("ElementaryDivisorsPPartRkExpSmall")(M2,p,rk,e,0);
   else
      Divs:=ElementaryDivisorsPPartRkExp(M2,p,rk,e);
   fi;
   if Divs=fail then
      Error("EDIM returned fail: the exponent bound e or the rank is wrong");
   fi;
else
   ConvertToMatrixRep(M2);
   Divs:=ElementaryDivisorsPPartRk(M2,p);
fi;
M2:=0;
Divs:=Concatenation(Divs,[0]);              # so the last entry is not lost
Smith:=[];
for i in [1..Length(Divs)-1] do
   Append(Smith,ListWithIdenticalEntries(Divs[i]-Divs[i+1],p^i));
od;

return Smith;
end);
#####################################################################


if false then #####################################################################
InstallGlobalFunction(CohomologyPrimePart,
function(C,N,p)
local
 M2, Divs, Smith, Dimension, Boundary, i,row,n;

n:=N-1;

if N <0 then return [ ]; fi;

Dimension:=C!.dimension;
Boundary:=C!.boundary;

M2:=[];

if n=-1 then M2:=[List([1..Dimension(0)],i->0)];
else
for i in [1..Dimension(n)] do
M2[i]:=Boundary(n,i);
od;
fi;

   Divs:=ElementaryDivisorsPPartRk(M2,p);
   Smith:=[];
      for i in [1..Length(Divs)-1] do
         Append(Smith,ListWithIdenticalEntries(Divs[i]-Divs[i+1] ,p^i));
      od;

return Smith;

end);
#####################################################################
fi; #####################################################################

#####################################################################
##
## It is assumed that the cohomology is finite (no infinite summands)
InstallGlobalFunction(CohomologyPrimePart,
function(arg)
local
 C,N,p,e,rk,k,M2, Divs, Smith, Dimension, Boundary, i,row,n;

C:=arg[1];
N:=arg[2];
p:=arg[3];

n:=N-1;

if N <0 then return [ ]; fi;

Dimension:=C!.dimension;
Boundary:=C!.boundary;

M2:=[];

if n=-1 then M2:=[List([1..Dimension(0)],i->0)];
else
for i in [1..Dimension(n)] do
M2[i]:=Boundary(n,i);
od;
fi;

if Length(arg)>3 then
   e:=arg[4];
   if n=0 or e=0 then return []; fi;           # H^0 = 0;  p does not divide |G|
   if n=Length(C) then                         # H^n can't be computed
      Print("Warning: Cohomology is assumed to be finite.\n");
      return [];
   fi;
   rk:=Dimension(0)-1;                         # rank d_0, since H^0 = Z
   for k in [1..n] do rk:=Dimension(k)-rk; od; # now rk = rank d_{n} (remember n=N-1)
   if rk=0 then return []; fi;               #assuming cohomology is finite
   # use EDIM's compiled kernel function when it is available and
   # p^(e+1) is small enough for it (EDIM manual: p^(e+1) < 2^(b-4) and
   # (p^(e+1)-1)(p-1) < 2^b, b = 32 or 64); otherwise the GAP version
   if IsBoundGlobal("ElementaryDivisorsPPartRkExpSmall")
      and p^(e+1) < 2^(GAPInfo.BytesPerVariable*8-4)
      and (p^(e+1)-1)*(p-1) < 2^(GAPInfo.BytesPerVariable*8) then
      Divs:=ValueGlobal("ElementaryDivisorsPPartRkExpSmall")(M2,p,rk,e,0);
   else
      Divs:=ElementaryDivisorsPPartRkExp(M2,p,rk,e);
   fi;
   if Divs=fail then
      Error("EDIM returned fail: the exponent bound e or the rank is wrong");
   fi;

else
   Divs:=ElementaryDivisorsPPartRk(M2,p);
fi;

Smith:=[];
for i in [1..Length(Divs)-1] do
   Append(Smith,ListWithIdenticalEntries(Divs[i]-Divs[i+1] ,p^i));
od;

return Smith;

end);
#####################################################################

# This file is only read if EDIM is loaded. Callers of HomologyPrimePart and
# CohomologyPrimePart check this flag, since both are declared in any case.
BindGlobal("HAP_PrimePartsInstalled", true);
