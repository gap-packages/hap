#(C) Graham Ellis, 2005-2006

#####################################################################
InstallGlobalFunction(HAP_IntegralHomologyOfChainComplex,
function(C,n)
local  
	M1, M2, DimKerd1,  Smith, TorsionCoefficients, Dimension, Boundary,
	i, exp, sexp, p, H;

if n <0 then return false; fi;

###########for finite homology of known exponent##
if IsBound(C!.homologyExponent) and n>0        # H_0 is not finite
   and IsBoundGlobal("HAP_PrimePartsInstalled") then
exp:=Factors(C!.homologyExponent);
sexp:=PrimeDivisors(C!.homologyExponent);
H:=[];
for p in sexp do
Append(H,HomologyPrimePart(C,n,p,Length(Filtered(exp,x->x=p)) ));
od;
return H;
fi;
##################################################



Dimension:=C!.dimension;
Boundary:=C!.boundary;


########################
if n=0 then 
DimKerd1:=Dimension(n);

else
M1:=[];

for i in [1..Dimension(n)] do
M1[i]:=Boundary(n,i);
od;

if Dimension(n-1)=0 then M1:=List(M1,x->[0]); fi;

ConvertToMatrixRep(M1);
if Length(M1)=0 then 
DimKerd1:=0;
else
DimKerd1:=Length(M1)-Rank(M1);
fi;
M1:=0;

fi;
#######################

#######################
M2:=[];
for i in [1..Dimension(n+1)] do
M2[i]:=Boundary(n+1,i);
od;

if Dimension(n)=0 then M2:=List(M2,x->[0]); fi;

ConvertToMatrixRep(M2);
Smith:= SmithNormalFormIntegerMat(M2);
M2:=0;
#######################

TorsionCoefficients:=[];

for i in [1..DimKerd1] do
	if i<=Length(Smith) then
	TorsionCoefficients[i]:=Smith[i][i];
	else 
	TorsionCoefficients[i]:=0;
	fi;
od;

TorsionCoefficients:=Filtered(TorsionCoefficients, i-> not (i=1));

# Without EDIM, return the same prime powers in the same order as with it.
if IsBound(C!.homologyExponent) and n>0 then
   TorsionCoefficients:=ShallowCopy(AbelianInvariantsOfList(TorsionCoefficients));
   SortBy(TorsionCoefficients, q->[SmallestRootInt(q),q]);
fi;

return TorsionCoefficients;

end);
#####################################################################
#####################################################################



