#####################################################################
#####################################################################
InstallGlobalFunction(TensorWithIntegersMod2Torsion,
function(R)
local
        Dimension,
        BoundaryRec,
        Boundary,
        LengthC,
        TFSummands,
        PreservesOrientation,
        returnvec,
        bound,
        M, n, k, i, x;

LengthC:=EvaluateProperty(R,"length");
M:=[1..LengthC];
TFSummands:=[];
BoundaryRec:=[];

##########################
PreservesOrientation:=function(n,k)
local g,pos;

if IsBound(R!.rotationStabilizer) then
return Order(R!.stabilizer(n,k)) = Order(R!.rotationStabilizer(n,k));
fi;

#The stabilizer acts on the orientation of the cell via a homomorphism to
#{1,-1}, so it suffices to check generators.
for g in GeneratorsOfGroup(R!.stabilizer(n,k)) do
pos:=Position(R!.elts,g);
if pos=fail then Add(R!.elts,g); pos:=Length(R!.elts); fi;
if R!.action(n,k,pos)=-1 then return false; fi;
od;

return true;
end;
##########################

#TFSummands[1]:=[1..R!.dimension(0)];
for n in [0..LengthC] do
if n>0 then
BoundaryRec[n]:=[];
fi;
TFSummands[n+1]:=[];
for k in [1..R!.dimension(n)] do
if PreservesOrientation(n,k) then Add(TFSummands[n+1],k); fi;
od;
od;

##########################
Dimension:=function(n);
return Length(TFSummands[n+1]);
end;
##########################

for n in [1..LengthC] do
for k in TFSummands[n+1] do
#####################################################################

returnvec:=0*[1..R!.dimension(n-1)];
bound:=R!.boundary(n,k);
for x in [1..Size(bound)] do
i:=AbsInt(bound[x][1]);
returnvec[i]:=returnvec[i]+SignInt(bound[x][1]);
od;

returnvec:=returnvec{TFSummands[n]};
Add(BoundaryRec[n],returnvec);

#####################################################################
od;
od;


##########################
Boundary:=function(n,k);
if n<0 then return false; fi;
if n=0 then return [0]; fi;
return BoundaryRec[n][k];
end;
##########################

return Objectify(HapChainComplex,
                rec(
                TFSummands:=TFSummands,
                dimension:=Dimension,
                boundary:=Boundary,
                properties:=
                [["length",LengthC],
                ["connected",true],
                ["type", "chainComplex"],
                ["characteristic",
                EvaluateProperty(R,"characteristic")] ]));
end);
#####################################################################
#####################################################################

