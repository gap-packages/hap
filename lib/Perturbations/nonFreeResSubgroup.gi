#(C) Graham Ellis, 2005-2006

######################################################
#######################################################
InstallGlobalFunction(RelativeRightTransversal,
function(G,H,U)
local T, fn, R, RR, poscan;
T:=RightTransversal(G,H);;

####################
fn:=function(g)
local u,L;
L:=[];;
for u in U do
Add(L,PositionCanonical(T,g*u));
od;
return Minimum(L);
end;;
####################

R:=Classify(T,fn);;
RR:=List(R,x->x[1]);


####################
poscan:=function(g)
local k, x;
x:=T[PositionCanonical(T,g)];
for k in [1..Length(R)] do
if x in R[k] then return k; fi;
od;
end;
####################

return Objectify( NewType( FamilyObj( G ),
                    IsHapRightTransversalSLnZSubgroup and IsList and
                    IsDuplicateFreeList and IsAttributeStoringRep ),
          rec( group := G,
               subgroup := H,
               cosets:=RR,
               poscan:=poscan ));
end);
#######################################################
#######################################################

#####################################################################
InstallGlobalFunction(NonFreeResolutionFiniteSubgroup,
function(R,H)
return RestrictNonFreeResolution(R,H);
end);
#####################################################################


