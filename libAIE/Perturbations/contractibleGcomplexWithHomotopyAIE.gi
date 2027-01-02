#############################################################################
##
##  Wrapper for contracting homotopies on non-free resolutions / G-complexes
##
##  Written with the help of Claude Opus 5.6. It has subsequently been
##  modified and commented by Graham Ellis. 
##
##  Graham: The existing 'BuildLocalHomotopy(K,r)' function was provided to 
##  Claude as a template. An algorithm, using the existing 
##  VoronoiReduce(SL(3,Integers),M) function, was given to Claude. Claude 
##  implemented the algorithm and small wrapper function 
##  'ContractibleGcomplexWithHomotopy(K[ ,option])'.
##  The implementation needs optimizing -- the current version can be 
##  much slower and require more memory than the way more general 
##  BuildLocalHomotopy(K,r) function on which the implementation (not the 
##  algorithm) it is to some extent based. But, when properly implemented, 
##  this specialized function should perform the better of the two.
##
##  Conventions. A generator of K in degree n is a pair [k,i] representing
##  the cell  K!.elts[i].e^n_k , with -k denoting the opposite orientation.
##  This is standard convention throughout HAP.
##  A homotopy h must satisfy
##
##      d h(x) = x - b            (n=0, b a fixed base vertex)
##      d h(x) = x - h(d x)       (n>0)
##
##  All stabilizers are assumed to be finite, and K!.rotationStabilizer
##  must be bound.

#############################################################################
##  HAP_CellTools(K)
##
##  Cells are handled here as pairs [k,g] with g a group ELEMENT. This is
##  different to other HAP functions where g would be the position of a
##  group element in K!.elts. The idea of bundling several tool functions under
##  one name is nice and could be invoked more elsewhere in HAP.
##
##  posG(g)             position of g in K!.elts (g is appended if missing)
##  standard(n,[k,g])   the same oriented cell, with g replaced by the
##                      preferred representative of its coset g.Stab(e_k)
##  boundary(n,[k,g])   boundary, as a list of pairs [k',g']
##  collect(n,w)        w in standard form with cancellations performed
##
InstallGlobalFunction("HAP_CellTools",function(K)
local dict, synced, stab, posG, standard, boundary, collect;

stab:=[];

dict:=NewDictionary(K!.elts[1],true);
synced:=0;

    #####################Standard idea in HAP, but is often very slow
    #####################and it might be faster to just add duplicate elements.
    ##################### 'position' is not a great name. Need to change it.
   posG:=function(g)
   local p;
   # other functions may have appended to K!.elts since the last call
   while synced<Length(K!.elts) do
       synced:=synced+1;
       if LookupDictionary(dict,K!.elts[synced])=fail then
           AddDictionary(dict,K!.elts[synced],synced);
       fi;
   od;
   p:=LookupDictionary(dict,g);
   if p=fail then
       Add(K!.elts,g);
       synced:=synced+1;
       p:=synced;
       AddDictionary(dict,g,p);
   fi;
   return p;
   end;
    #####################
    #####################  Let's try multiple copies to avoid dictionaries
#    posG:=function(g)
#    Add(K!.elts,g);
#    return Length(K!.elts);
#    end;
    #####################


    #####################This function is based on a function in 
    #####################bruteforce.gi and should be fairly optimal.
    # The preferred representative of g.Stab(e_k) is the least of the
    # matrices g*u, u in the (finite) stabilizer. If it is g*u then
    # g.e_k = +t.e_k or -t.e_k according as u preserves orientation.
    # As in GComplexToFiniteRegularCWRegion, the least g*u is found one
    # entry at a time, so most products are never computed in full.
    standard:=function(n,x)
    local k,S,g,UT,L,M,m,i,j;
    k:=AbsInt(x[1]);
    if not IsBound(stab[n+1]) then stab[n+1]:=[]; fi;
    if not IsBound(stab[n+1][k]) then
        S:=AsList(K!.stabilizer(n,k));
        stab[n+1][k]:=[S, List(S,TransposedMat),
            List(S,u->u in K!.rotationStabilizer(n,k))];
    fi;
    S:=stab[n+1][k];
    g:=x[2];
    UT:=S[2];
    L:=[1..Length(UT)];
    i:=1;
    while Length(L)>1 do
        j:=1;
        while Length(L)>1 and j<=Length(g) do
            M:=List(L,l->g[i]*UT[l][j]);
            m:=Minimum(M);
            L:=L{Filtered([1..Length(L)],l->M[l]=m)};
            j:=j+1;
        od;
        i:=i+1;
    od;
    if S[3][L[1]] then return [x[1],g*S[1][L[1]]]; fi;
    return [-x[1],g*S[1][L[1]]];
    end;
    #####################

    #####################
    #####################
    boundary:=function(n,x);
    return List(K!.boundary(n,x[1]),y->[y[1],x[2]*K!.elts[y[2]]]);
    end;
    #####################
    #####################

    #####################This combines its own implementation of 
    #####################AlgebraicReduction() (wasteful!?) and standard(). 
    collect:=function(n,w)
    local cells,coeffs,x,p,c,ans,i;
    cells:=[]; coeffs:=[];
    for x in w do
        x:=standard(n,x);
        c:=[AbsInt(x[1]),x[2]];
        p:=PositionSorted(cells,c);
        if p<=Length(cells) and cells[p]=c then
            coeffs[p]:=coeffs[p]+SignInt(x[1]);
        else
            Add(cells,c,p); Add(coeffs,SignInt(x[1]),p);
        fi;
    od;
    ans:=[];
    for i in [1..Length(cells)] do
        for p in [1..AbsInt(coeffs[i])] do
            Add(ans,[SignInt(coeffs[i])*cells[i][1],cells[i][2]]);
        od;
    od;
    return ans;
    end;
    #####################

return rec(posG:=posG, standard:=standard,
           boundary:=boundary, collect:=collect);
end);
#############################################################################


#############################################################################
##  HAP_InstallContractingHomotopy(K,homotopy)
##
##  homotopy(n,w) inputs a degree n cell w=[k,g], where g is a group ELEMENT,
##  and returns a list of degree n+1 cells [k',g'], or fail. It is only ever
##  called with k>0 and with g a preferred coset representative.
##
##  Sets K!.homotopy to the usual HAP function(n,[k,i]) with i a position in
##  K!.elts. Signs, coset representatives, K!.elts and caching are done here.
##  
##  This is very much a copy of how HAP is written in other functions, where
##  'cache' would be called 'HomotopyRec'.
InstallGlobalFunction("HAP_InstallContractingHomotopy",function(K,homotopy)
local tools, cache;

tools:=HAP_CellTools(K);
#cache:=[];
cache:=K!.NewMap();

K!.homotopy:=function(n,w)
    local x,k,ans;
    x:=tools.standard(n,[w[1],K!.elts[w[2]]]);
    k:=AbsInt(x[1]);
    ans:=K!.LookupMap(cache,[n,k,x[2]]);
    if ans=fail then
        ans:=homotopy(n,[k,x[2]]);
        if ans<>fail then
            ans:=List(tools.collect(n+1,ans),y->[y[1],tools.posG(y[2])]);
        fi;
        K!.AddMap(cache,[n,k,x[2]],ans);
    fi;
    if ans=fail then return fail; fi;
    # return a copy, as some functions modify the words they are given
    return List(ans,y->[SignInt(x[1])*y[1],y[2]]);
end;

return K;
end);
#############################################################################


#############################################################################
##  HAP_CheckContractingHomotopy(K,n,w)
##
##  The argument K must be a NonFreeResolution with a contracting homotopy.
##  The function is only needed for development purposes - not really needed.
##
##  Returns true if K!.homotopy satisfies the homotopy identity on the
##  generator w=[k,i] of degree n, false if it does not, and fail if the
##  homotopy is not defined there. In degree 0 it returns true if
##  w-d(h(w)) is a single vertex b, and that b is fixed by h (i.e. h(b)=0).
##
InstallGlobalFunction("HAP_CheckContractingHomotopy",function(K,n,w)
local tools,word,h,rest,dx,y,b;

tools:=HAP_CellTools(K);
word:=ww->List(ww,y->[y[1],K!.elts[y[2]]]);

h:=K!.homotopy(n,w);
if h=fail then return fail; fi;
rest:=word([w]);
for y in word(h) do
    Append(rest,List(tools.boundary(n+1,y),z->[-z[1],z[2]]));
od;

if n=0 then
    rest:=tools.collect(0,rest);
    if Length(rest)<>1 or SignInt(rest[1][1])<>SignInt(w[1]) then
        return false;
    fi;
    b:=rest[1];
    return K!.homotopy(0,[b[1],tools.posG(b[2])])=[];
fi;

for y in tools.boundary(n,word([w])[1]) do
    dx:=K!.homotopy(n-1,[y[1],tools.posG(y[2])]);
    if dx=fail then return fail; fi;
    Append(rest,List(word(dx),z->[-z[1],z[2]]));
od;
return tools.collect(n,rest)=[];
end);
#############################################################################


#############################################################################
##  HAP_HomotopySL3Z(K[,method])
##
##  Returns the function homotopy(n,w) for K=ContractibleGcomplex("SL(3,Z)c").
##
##  This is the workhorse.
##
##  The homotopy comes from a Morse matching on K whose only critical cell
##  is the base vertex e. Vertices are ordered by Voronoi height, with ties
##  broken by the canonical matrix, and each cell lies in the lower star of
##  its highest vertex v. In that lower star, v is matched with the edge e_v
##  to its first Voronoi reduction step. The other cells are matched in one
##  of two ways, chosen by method:
##
##    "cone" (the default): the descending link of v is a cone with apex
##       e_v. A cell x not containing e_v is matched with the cell spanned
##       by x and e_v, one dimension up. 
##       Graham: This is the version I wanted Claude to implement.
##    "greedy": the descending link of v is collapsed onto e_v by removing
##       free faces in a fixed order. 
##       Graham: my initial algorithm specification was not sufficiently 
##       precise and this version, which seems quite good though not as good 
##       as the more geometric "cone" version, was what Claude initially 
##       implemented. It has been retained as an option since it provides an 
##       independent check on the "cone" method. I suspect Claude was 
##       influenced by the brute force approach in my BuildLocalHomotopy(K,r).
##
##  Either way, a cell that cannot be matched raises an error naming v.
##  If x is matched with a coface y, and d(y) = eps*x + R, then
##        h(x) = eps*y - eps*h(R),
##  and h(x)=0 if x is matched with a face, or is the base vertex.
##
##  Graham: If there were an error in the maths then it would result in an
##  infinite recursion, not a wrong answer. At the end of the day, homotopies 
##  are only ever used to lift element in the image of a boundary map. I 
##  suppose, to be sure to be sure, we could always check every lift! 
InstallGlobalFunction("HAP_HomotopySL3Zc",function(arg)
local K,method,G,H,gens,S0,tools,one,dim,n,k,y,t,s,
      vcanon,key,height,vkey,baseVerts,starE0,cellVerts,maxVertex,
      boundaryKeys,lowerStars,LowerStarMatching,homotopy,
      vcanonMap,vkeyMap,cellVertsMap,S0inv;
      #NewMap,AddMap,LookupMap;

K:=arg[1];
if Length(arg)>1 then method:=arg[2]; else method:="cone"; fi;
if not method in ["cone","greedy"] then
    Error("the method must be \"cone\" or \"greedy\"");
fi;

G:=SL(3,Integers);
H:=K!.stabilizer(0,1);
gens:=VoronoiGenerators(G);
S0:=VoronoiBaseMatrix(G);
tools:=HAP_CellTools(K);
one:=One(G);
dim:=0; while K!.dimension(dim+1)>0 do dim:=dim+1; od;

# maps as pairs of sorted lists (hashed dictionaries can miss equal
# matrices that are stored in different representations)
K!.NewMap:=function() return [[],[]]; end;
K!.AddMap:=function(M,x,y) local p;
    x:=Immutable(x);
    p:=PositionSorted(M[1],x);
    Add(M[1],x,p); Add(M[2],y,p);
end;
K!.LookupMap:=function(M,x) local p;
    p:=PositionSorted(M[1],x);
    if p<=Length(M[1]) and M[1][p]=x then return M[2][p]; fi;
    return fail;
end;


# A cell is identified by key(n,[k,g])=[AbsInt(k),t], t the preferred
# representative, and the sign relating [k,g] to that cell.
key:=function(n,x) local z; z:=tools.standard(n,x); return [[AbsInt(z[1]),z[2]],SignInt(z[1])]; end;
## vcanon, vkey and cellVerts remember their values, since the same
## vertices and cells are met many times
vcanonMap:=K!.NewMap();
vcanon:=function(g) local t;
    t:=K!.LookupMap(vcanonMap,g);
    if t=fail then t:=tools.standard(0,[1,g])[2]; K!.AddMap(vcanonMap,g,t); fi;
    return t;
end;
height:=g->Sum(VoronoiCoordinates(G,TransposedMat(g)*S0*g));
S0inv:=S0^-1;
#vkey:=t->[height(t),t];          # strict total order on vertices
## A strict total order on vertices refining the height. For the cone
## method, ties are broken by the entries of Y = t*S0^-1*t^T, which depend
## only on the vertex t.e and determine it; the greedy method breaks ties
## by the representative t, as before. The last entry is the vertex itself.
 vkeyMap:=K!.NewMap();
 if method="cone" then
     vkey:=function(t) local Y,ans;
         ans:=K!.LookupMap(vkeyMap,t);
         if ans=fail then
             Y:=t*S0inv*TransposedMat(t);
             ans:=[height(t),[Y[1][1],Y[2][2],Y[3][3],Y[1][2],Y[1][3],Y[2][3]],t];
             K!.AddMap(vkeyMap,t,ans);
         fi;
         return ans;
     end;
 else
     vkey:=function(t) local ans;
         ans:=K!.LookupMap(vkeyMap,t);
         if ans=fail then ans:=[height(t),t,t]; K!.AddMap(vkeyMap,t,ans); fi;
         return ans;
     end;
 fi;


# vertices of the base cells, as preferred representatives t of t.e
baseVerts:=[[[one]]];
for n in [1..dim] do
    baseVerts[n+1]:=[];
    for k in [1..K!.dimension(n)] do
        baseVerts[n+1][k]:=Set(Concatenation(List(K!.boundary(n,k),
           y->List(baseVerts[n][AbsInt(y[1])],t->vcanon(K!.elts[y[2]]*t)))));
    od;
od;
cellVertsMap:=K!.NewMap();
cellVerts:=function(n,c) local V;
    V:=K!.LookupMap(cellVertsMap,[n,c[1],c[2]]);
    if V=fail then
        V:=Set(baseVerts[n+1][c[1]],t->vcanon(c[2]*t));
        K!.AddMap(cellVertsMap,[n,c[1],c[2]],V);
    fi;
    return V;
end;
maxVertex:=function(n,c) local V; V:=List(cellVerts(n,c),vkey); return Maximum(V)[3]; end;

# the cells containing the base vertex
starE0:=[[[1,vcanon(one)]]];
for n in [1..dim] do
    starE0[n+1]:=[];
    for k in [1..K!.dimension(n)] do for t in baseVerts[n+1][k] do for s in H do
        AddSet(starE0[n+1],key(n,[k,s*t^-1])[1]);
    od; od; od;
od;

# boundary of a cell as a list of [face key, coefficient]
boundaryKeys:=function(n,c) local B,ans,x,z,p;
    B:=tools.collect(n-1,tools.boundary(n,c)); ans:=[];
    for x in B do
        z:=[AbsInt(x[1]),x[2]];
        p:=PositionProperty(ans,u->u[1]=z);
        if p=fail then Add(ans,[z,SignInt(x[1])]); else ans[p][2]:=ans[p][2]+SignInt(x[1]); fi;
    od;
    return Filtered(ans,u->u[2]<>0);
end;

lowerStars:=K!.NewMap();

###########################
LowerStarMatching:=function(v)   # v a preferred representative
local M,cells,alive,cof,edge,j,n,c,b,f,found,sigma,tau,coef,match,
      ends,contains,up;
M:=K!.LookupMap(lowerStars,v);
if M<>fail then return M; fi;

# cells[n+1] = cells of dimension n in the lower star of v
cells:=[[[1,v]]];
for n in [1..dim] do
    cells[n+1]:=Filtered(Set(starE0[n+1],c->key(n,[c[1],v*c[2]])[1]),
                         c->maxVertex(n,c)=v);
od;
match:=K!.NewMap();       # [dimension, k, t] -> [partner, dir, coeff]

if v<>vcanon(one) then
    #j:=VoronoiReduce(G,v)[2][1];
    #edge:=First(cells[2],c->vcanon(v*gens[j]) in cellVerts(1,c));
    edge:=cells[2][PositionMinimum(List(cells[2],c->vkey(First(cellVerts(1,c),x->x<>v))))];
    K!.AddMap(match,[0,1,v],[edge,1,0]);
    K!.AddMap(match,[1,edge[1],edge[2]],[[1,v],-1,0]);
fi;

if method="cone" or v=vcanon(one) then
    ## The descending link is a cone with apex edge: each cell x not
    ## containing edge is matched with the cell spanned by x and edge.
    ## (The base vertex has an empty lower star apart from itself.)
    if v<>vcanon(one) then
        ends:=cellVerts(1,edge);
        contains:=function(n,c) return IsSubset(cellVerts(n,c),ends); end;
        for n in [1..dim-1] do
            for c in cells[n+1] do
                if not contains(n,c) then
                    up:=[];
                    for tau in cells[n+2] do
                        if contains(n+1,tau) then
                            b:=First(boundaryKeys(n+1,tau),u->u[1]=c);
                            if b<>fail then Add(up,[tau,b[2]]); fi;
                        fi;
                    od;
                    if Length(up)<>1 or AbsInt(up[1][2])<>1
                       or K!.LookupMap(match,[n+1,up[1][1][1],up[1][1][2]])<>fail then
                        Error("HAP_HomotopySL3Zc: the descending link of ",v,
                              " is not a cone on its tree edge");
                    fi;
                    K!.AddMap(match,[n,c[1],c[2]],[up[1][1],1,up[1][2]]);
                    K!.AddMap(match,[n+1,up[1][1][1],up[1][1][2]],[c,-1,up[1][2]]);
                fi;
            od;
        od;
        ## every cell of the lower star must now be matched
        for n in [1..dim] do for c in cells[n+1] do
            if K!.LookupMap(match,[n,c[1],c[2]])=fail then
                Error("HAP_HomotopySL3Zc: the descending link of ",v,
                      " is not a cone on its tree edge");
            fi;
        od; od;
    fi;
else
    # collapse the rest of the lower star (the descending link) onto edge
    alive:=List(cells{[2..dim+1]},ShallowCopy);  # alive[n] = cells of dim n
    cof:=List([1..dim],n->List(alive[n],c->[]));
    for n in [2..dim] do for c in alive[n] do
        for b in boundaryKeys(n,c) do
            f:=Position(alive[n-1],b[1]);
            if f<>fail then Add(cof[n-1][f],[c,b[2]]); fi;
        od;
    od; od;
    if v<>vcanon(one) then
        f:=Position(alive[1],edge); Unbind(alive[1][f]);
    fi;
    repeat
        found:=false;
        for n in [1..dim-1] do for f in [1..Length(alive[n])] do
            if IsBound(alive[n][f]) then
                sigma:=alive[n][f];
                tau:=Filtered(cof[n][f],u->u[1] in alive[n+1]);
                if Length(tau)=1 and AbsInt(tau[1][2])=1 then
                    tau:=tau[1];
                    K!.AddMap(match,[n,sigma[1],sigma[2]],[tau[1],1,tau[2]]);
                    K!.AddMap(match,[n+1,tau[1][1],tau[1][2]],[sigma,-1,tau[2]]);
                    Unbind(alive[n][f]);
                    Unbind(alive[n+1][Position(alive[n+1],tau[1])]);
                    found:=true;
                fi;
            fi;
        od; od;
    until not found;
    if ForAny(alive,a->ForAny(a,x->true)) then
        Error("HAP_HomotopySL3Zc: the descending link of ",v," does not collapse");
    fi;
fi;
K!.AddMap(lowerStars,v,match);
return match;
end;
###########################

###########################
homotopy:=function(n,w)
local c,p,tau,eps,ans,r,h;
c:=[w[1],w[2]];
if n=0 and c[2]=vcanon(one) then return []; fi;
p:=K!.LookupMap(LowerStarMatching(maxVertex(n,c)),[n,c[1],c[2]]);
if p[2]=-1 then return []; fi;           # matched with a face
tau:=p[1];
# eps = coefficient of c in the boundary of tau
eps:=First(boundaryKeys(n+1,tau),u->u[1]=c)[2];
ans:=[[eps*tau[1],tau[2]]];
for r in tools.collect(n,tools.boundary(n+1,tau)) do
    if not (AbsInt(r[1])=c[1] and r[2]=c[2]) then
        h:=K!.homotopy(n,[r[1],tools.posG(r[2])]);
        Append(ans,List(h,u->[-eps*u[1],K!.elts[u[2]]]));
    fi;
od;
return ans;
end;
###########################

return homotopy;
end);
#############################################################################


#############################################################################
##  ContractibleGcomplexWithHomotopy(str[,method])
##
##  For str="SL(3,Z)" we choose the complex for "SL3Zc" and the available
##  methods are "cone" (the default) or "greedy": see HAP_HomotopySL3Zc.
##
##  For other strings we use K=ContractibleGcomplex(str) and, at present, we 
##  apply BuildLocalHomotopy(K,r) where the integer r>0 is viewed as the method.
InstallGlobalFunction("ContractibleGcomplexWithHomotopy",function(arg)
local str,K;

str:=arg[1];
if str="SL(3,Z)" then
    K:=ContractibleGcomplex("SL(3,Z)c");
    if Length(arg)>1 then
        return HAP_InstallContractingHomotopy(K,HAP_HomotopySL3Zc(K,arg[2]));
    fi;
    return HAP_InstallContractingHomotopy(K,HAP_HomotopySL3Zc(K));
fi;

Print("Full contracting homotopies are implemented for the following groups only:  SL(3,Z). For other groups a local contracting homotopy is used with integer parameter r>0 supplied as the second argument \n\n");

   K:=ContractibleGcomplex(str);  #This line should be improved since we have 
                                  #BianchiGcomplex, Sebaatian Schoennenbeck's 
                                  #code and Julia code that we can also use.
   BuildLocalHomotopy(K,arg[2]);
return K;
end);
#############################################################################
