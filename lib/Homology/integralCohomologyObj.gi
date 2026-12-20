#(C) Graham Ellis, 2005-2006

#####################################################################
InstallGlobalFunction(IntegralCohomologyOfCochainComplex,
function(C,N)
local  
	M1, M2, 
	DimKerd1,  
	 Smith, TorsionCoefficients,
	Dimension, Boundary,
	i,row,n,
        exp,sexp,p,H;


if N <0 then return [ ]; fi;
if C!.dimension(N)=0 then return []; fi; #ADDED FEB 2014

###########for finite cohomology with known exponent bound##
if IsBound(C!.homologyExponent) and N>0        # H^0 is not finite
   and IsBoundGlobal("HAP_PrimePartsInstalled") then
exp:=Factors(C!.homologyExponent);
sexp:=PrimeDivisors(C!.homologyExponent);
H:=[];
for p in sexp do
Append(H,CohomologyPrimePart(C,N,p,Length(Filtered(exp,x->x=p)) ));
od;
return H;
fi;
##################################################

n:=N-1;

Dimension:=C!.dimension;
Boundary:=C!.boundary;
M1:=[];
M2:=[];

if n=-1 then M2:=[List([1..Dimension(0)],i->0)];
else
for i in [1..Dimension(n)] do
M2[i]:=Boundary(n,i);
od;
fi;

for i in [1..Dimension(n+1)] do
M1[i]:=Boundary(n+1,i);
od;

if Length(M1)=0 then
DimKerd1:=0;
else
DimKerd1:=Length(M1)-Rank(M1);
fi;

Smith:= SmithNormalFormIntegerMat(M2);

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
if IsBound(C!.homologyExponent) and N>0 then
   TorsionCoefficients:=ShallowCopy(AbelianInvariantsOfList(TorsionCoefficients));
   SortBy(TorsionCoefficients, q->[SmallestRootInt(q),q]);
fi;

return TorsionCoefficients;

end);
#####################################################################
#####################################################################



