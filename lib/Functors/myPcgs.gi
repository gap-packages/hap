#####################################################################
##  HAPPcgs(P, k) returns a copy of the polycyclic group P (with the same
##  generators and the same parent, so it is still a subgroup of the
##  group P came from) whose Pcgs is one of the following:
##
##   k=1  PcgsPCentralSeriesPGroup   p-central series     (p-groups only)
##   k=2  SpecialPcgs                LG-series, Jacobson radical refined
##   k=3  PcgsElementaryAbelianSeries
##   k=4  PcgsChiefSeries
##   k=5  PcgsCentralSeries          lower central series (nilpotent only)
##   k=6  Pcgs                       GAP's default
##   k=7  Jennings series            dimension subgroups mod p (p-groups only)
##   k=8  upper central series       (nilpotent only)
##   k=9  derived series
##   k=10 random pcgs
##
##  For k=7,8,9 the pcgs runs through the given normal series, refined to
##  steps of prime order within each layer (see HAPPcgsThroughSeries).
##
##  A copy is needed because Pcgs is an attribute: once set on P it can't
##  be changed. The pcgs is computed on a throwaway copy W, so that its
##  computation doesn't set Pcgs on the group we return.
#####################################################################

########################################################
########################################################
InstallGlobalFunction(HAPPcgsThroughSeries,
function(W, ser)
  # ser: a normal series W = N_1 > N_2 > ... > N_r = 1
  local pcs, i;
  pcs := [];
  for i in [1..Length(ser)-1] do
    Append(pcs, AsList(ModuloPcgs(ser[i], ser[i+1])));
  od;
  return PcgsByPcSequence(FamilyObj(One(W)), pcs);
end);
########################################################
########################################################

########################################################
########################################################
InstallGlobalFunction(HAPPcgs,
function(P, k)
  local gens, W, pc, Q;
  gens := GeneratorsOfGroup(P);
  W := Group(gens, One(P));
  if   k = 1 then
    if not IsPGroup(W) then Error("k=1 needs a p-group"); fi;
    pc := PcgsPCentralSeriesPGroup(W);
  elif k = 2 then pc := SpecialPcgs(W);
  elif k = 3 then pc := PcgsElementaryAbelianSeries(W);
  elif k = 4 then pc := PcgsChiefSeries(W);
  elif k = 5 then
    if not IsNilpotentGroup(W) then Error("k=5 needs a nilpotent group"); fi;
    pc := PcgsCentralSeries(W);
  elif k = 6 then pc := Pcgs(W);
  elif k = 7 then
    if not IsPGroup(W) then Error("k=7 needs a p-group"); fi;
    pc := HAPPcgsThroughSeries(W, JenningsSeries(W));
  elif k = 8 then
    if not IsNilpotentGroup(W) then Error("k=8 needs a nilpotent group"); fi;
    pc := HAPPcgsThroughSeries(W, UpperCentralSeriesOfGroup(W));
  elif k = 9 then pc := HAPPcgsThroughSeries(W, DerivedSeriesOfGroup(W));
  elif k=10 then pc := Pcgs(HAPRandomPcgs(W));
  elif k = 11 then          # abelian groups: one generator per cyclic factor
    if not IsAbelian(W) then Error("k=11 needs an abelian group"); fi;
    pc := IndependentGeneratorsOfAbelianGroup(W);
  else Error("k must be in [1..11]");
  fi;
  if HasParent(P) then Q := Subgroup(Parent(P), gens);
  else Q := Group(gens, One(P));
  fi;
  if k<11 then SetPcgs(Q, pc); fi;
  return Q;
end);
#######################################################
#######################################################

########################################################
########################################################
InstallGlobalFunction(HAPRandomPcgs,
function(P)
# a random pcgs of the p-group P, installed on a copy
  local N, pcs, M, g, Q;
  N := P; pcs := [];
  while Size(N) > 1 do
    M := Random(MaximalSubgroups(N));          # normal of index p
    repeat g := Random(N); until not g in M;
    Add(pcs, g); N := M;
  od;
  Q := Group(GeneratorsOfGroup(P), One(P));
  SetPcgs(Q, PcgsByPcSequence(FamilyObj(One(P)), pcs));
  return Q;
end);
########################################################
########################################################

########################################################
########################################################
InstallGlobalFunction(HAPBestPcgs,
function(arg)
local P, Q, deg, R, pcgss, sizes, pos, mn, i, k;
##We'll construct Anick resolutions up to degree deg for 
##a number of pcgs on P and return the pcgs with the 
##smallest sum of boundary sizes. The default value of 
##deg=5 can be changed below.

P:=arg[1];
#return P;
if Length(arg)=2 then deg:=Minimum(5,arg[2]); else deg:=5; fi;
pcgss:=[];
sizes:=[];

#for k in [1,3,6,10,10] do
for k in [1,3,6] do
Q:=HAPPcgs(P,k);
R:=ResolutionAnick(Q, deg);
Add(pcgss,Pcgs(Q));
Add(sizes,Sum(Size(R)));
od;

mn:=Minimum(sizes);
pos:=Position(sizes,mn);
Q:=Group(pcgss[pos]);
SetPcgs(Q,pcgss[pos]);

return Q;
end);
########################################################
########################################################

