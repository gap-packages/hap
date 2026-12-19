#(C) Graham Ellis, 2005-2006

if false then #This function is incorrect
######################################################
######################################################
InstallGlobalFunction(HAP_SylowConjugatedHomomorphism,
function(f,p)
local G, H, PG, PH,cl,pos,g,ff,s;
G:=Source(f);
PG:=SylowSubgroup(G,p);
PG:=Image(f,PG);
H:=Target(f);
PH:=SylowSubgroup(H,p);
#if IsSubgroup(PH,PG) then return f; fi;

cl:=PH^H;
cl:=List(cl,s->s);
pos:=PositionProperty(cl,s->IsSubgroup(s,PG));
g:=RepresentativeAction(H,PH,cl[pos]);
ff:=GroupHomomorphismByFunction(G,H,x->Image(f,x)^(g^-1));

return ff;
end);
######################################################
######################################################
fi;

#####################################################################
#####################################################################
InstallGlobalFunction(HAP_SylowConjugatedHomomorphism,
function(f,p)
local G,H,Psrc,Pimg,PH,cl,pos,g,ff;

G := Source(f);
H := Target(f);

Psrc := SylowSubgroup(G,p);
Pimg := Image(f,Psrc);
PH := SylowSubgroup(H,p);

cl := List(PH^H,s->s);
pos := PositionProperty(cl,s->IsSubgroup(s,Pimg));

if pos=fail then
    Error("the image of the source Sylow subgroup was not contained in a conjugate of the target Sylow subgroup");
fi;

g := RepresentativeAction(H,PH,cl[pos]);

ff := GroupHomomorphismByFunction(
    G,
    H,
    x->Image(f,x)^(g^-1)
);

if not IsSubgroup(PH,Image(ff,Psrc)) then
    Error("the corrected homomorphism does not map the source Sylow subgroup into the target Sylow subgroup");
fi;

return ff;
end);
#####################################################################
#####################################################################



#####################################################################
#####################################################################
InstallGlobalFunction(GroupHomology,
function(arg)
local
        GroupCohomologyOriginal, answer;

#####################################################################
GroupCohomologyOriginal:=function()
	local
		G, gensG, N, p, prime, D,
		Functor,Functor2,
		HomologyGraphOfGroups,
		HomologyPrimePowerGroup,
		HomologyGenericGroup,
		HomologySmallGroup,
		HomologyCoxeterGroup,
		HomologyArtinGroup,
		HomologyAbelianGroup,
		HomologyNilpotentPcpGroup,
		HomologySpaceGroup,
                HomologyAlmostCrystallographicGroup,
                HomologyOfGroupHomomorphism;
		


############################### INPUT DATA ##########################
if IsList(arg[1]) then 
#D=arg[1] could be a Coxeter diagram
   if IsString(arg[1][1]) then D:=arg[1][2]; G:=false; 
#or D could represent a graph of groups 
   else D:=arg[1]; G:=false; 
   fi; 
else
#otherwise it should be a group or group homomorphism
   if IsGroup(arg[1]) then G:=arg[1]; 
      if Order(G)<infinity then
         if IsMatrixGroup(G) then G:=Image(IsomorphismPermGroup(G),G); 
         fi;
	 gensG:=ReduceGenerators(GeneratorsOfGroup(G),G); 
      fi; 
      D:=false;
   else
      if IsGroupHomomorphism(arg[1]) then D:=false; G:=false;
      else
      Print("ERROR: first variable must be a group or a Coxeter diagram or a graph of groups or a group homomorphism. \n");
      fi;
   fi;
fi;

if IsInt(arg[2]) then N:=arg[2]; else
Print("ERROR: second variable must be a positive integer.\n");
fi;

#p determines the coefficient ring Z/pZ
if Length(arg)>2 then p:=arg[3]; 
else p:=0; 
fi;
#if not (p=0 or IsPrimeInt(p)) then 
if not (p=0 or IsPrimePowerInt(p)) then
Print("ERROR: third variable should be a prime power integer. \n");
return fail;
fi;
prime:=SmallestRootInt(p);   #p is a power of this prime, or p=prime=0

if N=0 and p=0 and not IsGroupHomomorphism(arg[1]) then return [0]; fi;
if N=0 and p>0 and not IsGroupHomomorphism(arg[1]) then return [p]; fi;

############################## DATA INPUT ###########################

if IsPrime(p) then
   Functor:=function(R) return TensorWithIntegersModP(R,p); end;
else if IsPrimePowerInt(p) then
#For p=0 or prime-power we must ensure that the functor applies only to objects
   Functor:=function(R) return ContractedComplex(TensorWithIntegersModQ(R,p)); 
   end;
else 
   Functor:=function(R) return ContractedComplex(TensorWithIntegers(R)); end;
fi;
fi;

#Functor2 can apply to arrows too
if IsPrime(p) then
   Functor2:=function(R) return TensorWithIntegersModP(R,p); end;
else if IsPrimePowerInt(p) then
   Functor2:=function(R) return TensorWithIntegersModQ(R,p); end;
else
   Functor2:=TensorWithIntegers;
fi;
fi;

#####################################################################
#####################################################################
#This is an inefficient implementation. Should improve its efficiency
HomologyOfGroupHomomorphism:=function()
local ff,f,H,G,RH,RG,PH,PG,ans,hlgy,k,A;
f:=arg[1];
H:=Source(f);
G:=Target(f);

if (not IsFinite(H)) or (not IsFinite(G)) then 
   Print("This function is currently implemented only for homomorphisms of finite groups.\n");
   return fail;
fi;

hlgy:=GroupHomology(H,N,p);
if Length(hlgy)=0 then 
   A:=AbelianGroup(GroupHomology(G,N,p));
   return GroupHomomorphismByFunction(SmallGroup(1,1),A,x->One(A)); 
fi;
hlgy:=Product(hlgy);
hlgy:=Factors(hlgy);
hlgy:=SSortedList(hlgy);
hlgy:=Filtered(hlgy,i->not i=1);
ans:=[];
for k in hlgy do
   PH:=HAPSylowSubgroup(H,k,N);
   PG:=HAPSylowSubgroup(G,k,N);
   RG:=ResolutionGenericGroup(PG,N+1);
   RH:=ResolutionGenericGroup(PH,N+1);
   ff:=HAP_SylowConjugatedHomomorphism(f,k);
   Add(ans, PrimePartDerivedFunctorHomomorphism(ff,RG,RH,Functor2,N) );
   #THIS WILL ONLY WORK IF ff SENDS PG to PH.
od;
if Length(ans)>0 then ans:=DirectProduct(ans); 
fi;
return ans;
end;
#####################################################################
#####################################################################

#####################################################################
#####################################################################
HomologyGraphOfGroups:=function()
local R,C;

R:=ResolutionGraphOfGroups(D,N+1);
C:=Functor(R);
return Homology(C,N);

end;
#####################################################################
#####################################################################


#####################################################################
#####################################################################
HomologySmallGroup:=function()
local R;
#Probably this inner function should never be used.
R:=ResolutionFiniteGroup_alt(gensG,N+1,false,p);
return Homology(Functor(R),N);

end;
#####################################################################
#####################################################################


#####################################################################
#####################################################################
HomologySpaceGroup:=function()
local R, G1, C;

if IsMatrixGroup(G) then
   G1:=Image(IsomorphismPcpGroup(G)); 
fi;

R:=ResolutionAlmostCrystalGroup(G1,N+1);
C:=Functor(R);
return Homology(C,N);

end;
#####################################################################
#####################################################################

#####################################################################
#####################################################################
HomologyAlmostCrystallographicGroup:=function(G,N)
local R , C;

R:=ResolutionAlmostCrystalGroup(G,N+1);
C:=Functor(R);
return Homology(C,N);

end;
#####################################################################
#####################################################################


#####################################################################
#####################################################################
HomologyPrimePowerGroup:=function()
local
		R, C;

R:=ResolutionAnick(G,N+1);   #MyBestPcgs does not help
#R:=ResolutionAnick(HAPSylowSubgroup(G,PrimePGroup(G),6),N+1);
C:=Functor(R);
return Homology(C,N);

end;
#####################################################################
#####################################################################


#####################################################################
#####################################################################
HomologyAbelianGroup:=function()
local R, C;

R:=ResolutionAbelianGroup(G,N+1);
C:=Functor(R);
return Homology(C,N);

end;
#####################################################################
#####################################################################


#####################################################################
#####################################################################
HomologyGenericGroup:=function()
local
	primes, q, S, gens, functor, R, H, TorsionCoeffs, C, t;

##################################
if N=1 and p=0 then 
return AbelianInvariants(G); 
fi;
##################################

##################################
if N=1 and IsPrimeInt(p) then
S:=AbelianInvariants(G);
S:=Filtered(S,k->not Gcd(p,k)=1);
return List(S,k->Gcd(k,p));
fi;
##################################

if IsPrimePowerInt(p) then
if Order(G) mod prime <> 0 then return []; fi;
S:=SylowSubgroup(G,prime);
#S:=HAPBestPcgs(SylowSubgroup(G,prime),N);
if PrimeDivisors(Order(G))=[prime] then
R:=ResolutionAnick(S,N+1,p);   #This line is never reached!!!
C:=Functor(R);
#C:=Target(ChainComplexEquivalenceOfChainComplex(C,p)[1]);
if IsPrime(p) then
return List([1..Homology(C,N)],i->p);
else
return Homology(C,N);
fi;
fi;

#R:=ResolutionPrimePowerGroup(S,N+1);
R:=ResolutionAnick(S,N+1);
#return PrimePartDerivedFunctorViaSubgroupChain(G,R,Functor2,N);
return PrimePartDerivedFunctor(G,R,Functor2,N : modulus:=p);
fi;


TorsionCoeffs:=[];
primes:= SSortedList(Factors(Order(G)));

t:=Runtime();
for q in primes do

#S:=HAPSylowSubgroup(G,q,N);
S:=SylowSubgroup(G,q);

##################Need to experiment to find a reasonable general choice here!!
#R:=ResolutionNormalSeries(LowerCentralSeries(S),N+1);
#R:=ResolutionNormalSeries(BigStepUCS(S,6),N+1);
#R:=ResolutionAnick(S,N+1);
#R:=ResolutionAnick(S,N+1,0,Pcgs(MyBestPcgs(S)));
R:=AnickResolutionOfSylow(G,q,N+1);
##################
#R:=TietzeReducedResolution(R);


H:=Homology(Functor(R),N);
if IsInt(H) then if H=0 then H:=[]; else H:=[H]; fi;fi;
if Order(Centralizer(G,S))=Order(Center(S))*Order(G)/Order(S) or Length(H)=0 then

   #C:=Functor(R);
   #H:=Homology(ChainComplexEquivalence(C)[1]!.target,N);   # small complex
   #if IsInt(H) then
   #        if H=0 then H:=[]; else H:=[H]; fi;
   #fi;
   Append(TorsionCoeffs,H);
else
   if (not IsAbelian(S)) and Index(G,Normalizer(G,S))> 5000  
                                                      #Dec 2026: need to figure 
   then                                               #if 5000 is the optimal 
                                                      #setting 
      Append(TorsionCoeffs,
      PrimePartDerivedFunctorViaSubgroupChain(G,R,Functor2,N));
   else
      Append(TorsionCoeffs,
      PrimePartDerivedFunctor(G,R,Functor2,N)); 
   fi;
fi;
#Print("q=", q, "  |S|=", Size(S), "  ", Runtime()-t, " ms\n");
od;

return TorsionCoeffs;
end;
#####################################################################
#####################################################################

#####################################################################
#####################################################################
HomologyCoxeterGroup:=function()
local R, C;

if N+1>Length(GeneratorsOfGroup(CoxeterDiagramFpArtinGroup(D)[1])) then
   Print("At present this function only works in dimensions < ",Length(GeneratorsOfGroup(CoxeterDiagramFpArtinGroup(D)[1]))," for the given Coxeter group.\n");
   return fail;
fi;

R:=ResolutionCoxeterGroup(D,N+1);;
C:=Functor(R);
return Homology(C,N);

end;
#####################################################################
#####################################################################


#####################################################################
#####################################################################
HomologyArtinGroup:=function()
local R, C;

R:=ResolutionArtinGroup(D,N+1);;
C:=Functor(R);
return Homology(C,N);

end;
#####################################################################
#####################################################################

#####################################################################
#####################################################################
HomologyNilpotentPcpGroup:=function()
local R, C;

if IsFinite(G) then
   #R:=ResolutionAnick(G,N+1);
   #return HomologyGenericGroup();
   return GroupHomology(Image(IsomorphismPcGroup(G)),N,p);
else
   R:=ResolutionNilpotentGroup(G,N+1);;
   C:=Functor(R);
   return Homology(C,N);
fi;
end;
#####################################################################
#####################################################################

#The rest of the code matches the input data to the appropriate 
#homology function defined above
#
if IsGroupHomomorphism(arg[1]) then 
return HomologyOfGroupHomomorphism(); 
fi;

if IsList(D) then
   if GraphOfGroupsTest(D) then
      return HomologyGraphOfGroups();
   fi;
   if IsString(arg[1][1])   then
      if ('c' in arg[1][1]) or ('C' in arg[1][1]) then
         return HomologyCoxeterGroup(); fi;
      fi;
   return HomologyArtinGroup();
fi;

if IsPcpGroup(G) then
        if IsAlmostCrystallographic(G) then 
           return HomologyAlmostCrystallographicGroup(G,N);
        fi;
	if IsNilpotentGroup(G) then
	   return HomologyNilpotentPcpGroup();
	else
	   Print("Only nilpotent pcp groups are handled by this function. \n");
	   return fail;
	fi;
fi;

if "CrystCatRecord" in KnownAttributesOfObject(G) or
   "AlmostCrystallographicInfo" in KnownAttributesOfObject(G)
   then
return HomologySpaceGroup(); fi;

if IsFinite(G) then

   if IsPrimePowerInt(p) and (Order(G) mod prime) <> 0 then return []; fi;

   if IsAbelian(G) then
      return HomologyAbelianGroup(); 
   fi;

   if IsPrime(p) and IsPrimePowerInt(Order(G)) and
      Order(G)<257 then
      if p=PrimePGroup(G) then
         return List([1..RankPrimeHomology(G,N)(N)],i->p);
      else
         return [];
      fi;
   fi;

   if IsPrimePowerInt(Order(G)) then
      return HomologyPrimePowerGroup(); 
   fi;

   if Order(G)<16 then
      return HomologySmallGroup(); 
   fi;

   return HomologyGenericGroup(); 
fi;

end;
#####################################################################

answer:= GroupCohomologyOriginal();

if not IsInt(answer) then return answer; 
fi;

if IsInt(answer) then return
ListWithIdenticalEntries(answer,arg[3]); 
fi;

end);
#####################################################################
#####################################################################

#######################################################
#######################################################
InstallGlobalFunction(RelativeGroupHomology,
function(G,N,kk)
local i, GhomQ, Q, RQ, RN, T, C, D, K,
      newdimension, newboundary, newproperties;

GhomQ:=NaturalHomomorphismByNormalSubgroup(G,N);
Q:=Range(GhomQ);
RQ:=ResolutionFiniteGroup(Q,kk+1);
RN:=ResolutionFiniteGroup(N,kk+1);
T:=ResolutionExtension(GhomQ,RN,RQ);

C:=TensorWithIntegers(T);
D:=TensorWithIntegers(RQ);

######
newdimension:=function(n)
return C!.dimension(n)-D!.dimension(n);
end;
######

######
newboundary:=function(n,k)
return C!.boundary(n,k+D!.dimension(n));
end;
######

######
newproperties:=[["length",kk+1],
                ["connected",true],
                ["type","chainComplex"],
                ["characteristic",0]];
######

K:=rec(dimension:=newdimension,
       boundary:=newboundary,
       properties:=newproperties);
K:=Objectify(HapChainComplex,K);
#K:=ContractedComplex(K);

return Homology(K,kk);
end);
#######################################################
#######################################################

#######################################################
#######################################################
InstallGlobalFunction(DirectProductOfGroupHomomorphisms,
function(f,g)
local S,T;
S:=DirectProduct(Source(f),Source(g));
T:=DirectProduct(Target(f),Target(g));
return GroupHomomorphismByFunction(S,T,x->
Image(Embedding(T,1), Image(f,Image(Projection(S,1),x)))
*
Image(Embedding(T,2),Image(g,Image(Projection(S,2),x))) 
);
end);
#######################################################
#######################################################
