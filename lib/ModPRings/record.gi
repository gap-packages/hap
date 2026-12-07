
#####################################################################
InstallGlobalFunction(ModPCohomologyRing,
function(arg)
local A,R;

if Length(arg)=1 then
#A:=ModPCohomologyRing_part_1(arg[1]);fi;   #Made these changes Dec 2026
A:=ModPCohomologyRing_part_1(arg[1],"high");fi;
if Length(arg)=2 then
if IsString(arg[2]) then
   A:=ModPCohomologyRing_part_1(arg[1],arg[2]); 
else  #added following option Dec 2026
   A:=ModPCohomologyRing_part_1(arg[1],arg[2],"high");
fi;
fi;
if Length(arg)=3 then

  if IsString(arg[3]) then
    A:=ModPCohomologyRing_part_1(arg[1],arg[2],arg[3]);
  else

    if IsGroup(arg[1]) then
      R:=ResolutionPrimePowerGroup(SylowSubgroup(arg[1],arg[2]),1+arg[3]);
      A:=ModPCohomologyRing_alt(arg[1],R); 
    else
      if IsInt(arg[3]) then
         A:=HAP_FunctorialModPCohomologyRing(arg[1],arg[2],1+arg[3]);
      else
         A:=HAP_FunctorialModPCohomologyRing(arg[1],arg[2],arg[3]);
      fi;
    fi;

  fi;

fi;
#if arg[Length(arg)]="high" or arg[Length(arg)]="low" then
#A:=ModPCohomologyRing_part_2(A); fi;
#Changed to following Dec 2026
if Length(arg)<=2 or (Length(arg)=3 and IsString(arg[3])) then
  if arg[Length(arg)]<>"medium" then A:=ModPCohomologyRing_part_2(A); fi;
fi;

return A;
end);
#####################################################################

#####################################################################
InstallGlobalFunction(ModPCohomologyGenerators,
function(arg)
local A;

if IsHapResolution(arg[1]) then
#A:=ModPCohomologyRing_part_1(arg[1],"low");fi;
A:=ModPCohomologyRing_part_1(arg[1],"high");fi;  #Dec 2026
if IsGroup(arg[1]) then
#A:=ModPCohomologyRing_part_1(arg[1],arg[2],"low");fi;
A:=ModPCohomologyRing_part_1(arg[1],arg[2],"high");fi; #Dec 2026

return [ModPRingGenerators(A),A!.degree];
end);
#####################################################################

