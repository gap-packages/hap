#(C) Graham Ellis, 2005-2006

#####################################################################
#####################################################################
#####################################################################
InstallGlobalFunction(HomToIntegers, 
function(X)
local 	HomToZ_Obj,
	HomToZ_Arr,
        HomNFToZ_Obj;	
#####################################################################
#####################################################################
HomNFToZ_Obj:=function(R);

Print("Warning: returned chain complex omits 2-torsion summands.\n");

return HomToIntegers(TensorWithIntegersMod2Torsion(R));
end;
#####################################################################
#####################################################################


#####################################################################
#####################################################################
HomToZ_Obj:=function(R)
local  
	BoundaryC,
	LengthC,
	M, homToIntRec;

if "homToIntRec" in NamesOfComponents(R) then
return R!.homToIntRec; fi;


LengthC:=EvaluateProperty(R,"length");
M:=[1..LengthC];				

#####################################################################
BoundaryC:=function(N,k)
local
	n,row, Mt, i, j, x;

n:=N+1;
if n <0 then return false; fi;

if n=0 then
return List([1..R!.dimesnion(1)],x->0); fi;		

if M[n]=n then 
   Mt:=[];

   if R!.dimension(n)>0 then

   for i in [1..R!.dimension(n)] do

     row:=ListWithIdenticalEntries(R!.dimension(n-1), 0);
		 for x in R!.boundary(n,i) do
			 j := AbsoluteValue(x[1]);
			 row[j] := row[j] + SignInt(x[1]);
		 od;

   Mt[i]:=row;
   od;

   M[n]:=TransposedMat(Mt);

   else

   row:=List([1..R!.dimension(n-1)],a->0);
   for i in [1..R!.dimension(n-1)] do
   Append(Mt,[row]);
   od;
   M[n]:=Mt;
   fi;

fi;

return M[n][k];
end;
#####################################################################

homToIntRec:= Objectify(HapCochainComplex,
		rec(
		dimension:=R!.dimension,
		boundary:=BoundaryC,
		properties:=
		[["length",LengthC],
		["connected",true],
		["type", "cochainComplex"],
		["characteristic", 
		EvaluateProperty(R,"characteristic")] ]));
# |G| annihilates homology only if R is exact, as a contracting homotopy proves.
if IsBound(R!.homotopy) and R!.homotopy<>fail
   and CanComputeSize(R!.group) and IsFinite(R!.group) then
homToIntRec!.homologyExponent:=Size(R!.group);
fi;
R!.homToIntRec:=homToIntRec;

return R!.homToIntRec;
end;
#####################################################################
#####################################################################





#####################################################################
#####################################################################
HomToZ_Arr:=function(F)
local
		R,S,RhomS,        	#R->S is an equivariant chain
			 		#map. C<-D is the chain map
		C,D,DhomC,		#got by Homing.
		DimensionC,		
		DimensionD,		#Throughout the program we
		x, imgs;		#identify R and S with their
R:=F!.source;				#duals Hom(R,Z).
S:=F!.target;
RhomS:=F!.mapping;
C:=HomToZ_Obj(R);
D:=HomToZ_Obj(S);
DimensionC:=C!.dimension;
DimensionD:=D!.dimension;
imgs:=[];

#####################################################################
#DhomC:=function(v,n)
#local u, i,j,temp,x;
#u:=List([1..DimensionC(n)],x->0);

#for i in [1..DimensionD(n)] do
#	for j in [1..DimensionC(n)] do
#	temp:=0;
#	for x in List(RhomS([[j,1]],n),y->y[1]) do
#	if x=i then temp:=temp+1;fi;
#	if x=-i then temp:=temp-1; fi;
#	od;
#	u[j]:=u[j]+temp*v[i];
#	od;
#od;

#return u;
#end;
DhomC:=function(v,n)
local u, z, j, x, w;
if not IsBound(imgs[n+1]) then
   imgs[n+1]:=List([1..DimensionC(n)],j->List(RhomS([[j,1]],n),y->y[1]));
fi;
u:=[1..DimensionC(n)]*0;
if DimensionD(n)=0 then return u; fi;
z:=0*v[1];
for j in [1..DimensionC(n)] do
   w:=z;
   for x in imgs[n+1][j] do
      if x>0 then w:=w+v[x]; else w:=w-v[-x]; fi;
   od;
   u[j]:=w;
od;
return u;
end;
#####################################################################


return Objectify(HapCochainMap,
	rec(
	   source:=D,
	   target:=C,
	   mapping:=DhomC,
	   properties:=[ ["type","cochainMap"],
	   ["characteristic", Maximum( 
	   EvaluateProperty(X!.source,"characteristic"),
	   EvaluateProperty(X!.target,"characteristic"))]
	   ]));
end;
#####################################################################
#####################################################################

if IsHapNonFreeResolution(X) then
return HomNFToZ_Obj(X); fi;

if EvaluateProperty(X,"type") = "resolution" then
return HomToZ_Obj(X); fi;

if EvaluateProperty(X,"type") = "equivariantChainMap" then
return HomToZ_Arr(X); fi;

if EvaluateProperty(X,"type") = "chainComplex" then
return HomToInt_ChainComplex(X); fi;

if EvaluateProperty(X,"type") = "chainMap" then
return HomToInt_ChainMap(X); fi;

if EvaluateProperty(X,"type") = "cochainComplex" then
return HomToInt_CochainComplex(X); fi;


Print("ERROR: Input should be a resolution or equivariant map between resolutions or  chain complex or cochain complex. \n");

end);
#####################################################################
#####################################################################
#####################################################################

