InstallGlobalFunction("EquivariantChainMap",
function(arg)

if Length(arg)=3 then 
return HAP_EquivariantChainMapByHomotopy(arg[1],arg[2],arg[3]); 
fi;

if Length(arg)=4 then 
return HAP_EquivariantChainMapByHomotopy(arg[1],arg[2],arg[3],arg[4]); 
fi;

end);

