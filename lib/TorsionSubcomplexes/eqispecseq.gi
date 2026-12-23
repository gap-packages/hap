############################################################
##                                                        ##
##               equispecseq.gi                      ##
## HAP subpackage for GAP (Groups Algorithms Programming) ##
##         under the GNU GPL license (v. 3),  2012        ##
##      by Alexander D. Rahm & Bui Anh Tuan               ##
############################################################



InstallGlobalFunction("EquivariantSpectralSequencePage", function( C, n)
#########################################################################
## C is a HapTorsionSubcomplex, or the name "group_ptorsion" of a file ##
## written by ExportHapCellcomplexToDisk.                              ##
#########################################################################
local celldata, l, groupname, pos, i, j, face, stab, res, faceMaps,
      Conjugation, CellHomologyDims, FaceMatrix, D1Matrix, d1Matrices,
      E1page, E2page, EnPage, Differential, CohomologyOfGroup;

if IsString(C) then
   groupname:=Filtered(C,x->not(x='(' or x=')' or x=',' or x='[' or x=']'));

   pos:=Positions(groupname,'_');
   l:=fail;
   if Length(pos)>0 and EndsWith(groupname,"torsion") then
      l:=Int(groupname{[pos[Length(pos)]+1..Length(groupname)-7]});
   fi;
   if l=fail or not IsPrimeInt(l) then
      Error("the name <C> must end in _ptorsion for a prime p");
   fi;

   Read(Concatenation( 	DirectoriesPackageLibrary("HAP")[1]![1],
			"Perturbations/Gcomplexes/",groupname));
   celldata := StructuralCopy(HAP_GCOMPLEX_LIST);
else
    celldata:=C!.celldata;
    l:=C!.torsion;
    groupname:=C!.groupname;
fi;

################ RESOLUTIONS OF THE STABILIZERS ###########
stab:=List(celldata,cells->List(cells,c->c!.TheMatrixStab));
res:=List(stab,x->List(x,G->ResolutionFiniteGroup(G,n)));

################ INCLUSIONS INTO THE FACE STABILIZERS #####
## If the face t of a cell with stabilizer P is the translate by g of
## a cell with stabilizer Q, then x -> g^-1*x*g maps P into Q.
Conjugation:=function(P,Q,g)
return GroupHomomorphismByFunction(P,Q,x->g^-1*x*g);
end;

## faceMaps[k][i][t] is the mod l chain map for the face t of the cell i
## of dimension k.
faceMaps:=[];
for i in [2..Length(celldata)] do
   faceMaps[i-1]:=[];
   for j in [1..Length(celldata[i])] do
      face:=celldata[i][j]!.BoundaryImage;
      faceMaps[i-1][j]:=List([1..Length(face!.ListIFace)],t->
         TensorWithIntegersModP(EquivariantChainMap(res[i][j],
            res[i-1][face!.ListIFace[t]],
            Conjugation(stab[i][j],stab[i-1][face!.ListIFace[t]],
                        face!.ListElt[t])),l));
   od;
od;

################ DIMENSIONS OF H^q(STABILIZER,F_l) ########
CellHomologyDims:=function(p,q)
return List(res[p+1],R->
   Dimension(HomologyVectorSpace(TensorWithIntegersModP(R,l),q)));
end;

################ d1 DIFFERENTIAL ##########################
## The matrix of H_q(P,F_l) -> H_q(Q,F_l) acting on row vectors is the
## matrix of the restriction H^q(Q,F_l) -> H^q(P,F_l) acting on column
## vectors, in the dual bases.
FaceMatrix:=function(f,q)
local h;
h:=HomologyVectorSpace(f,q);
return List(Basis(Source(h)),x->Image(h,x));
end;

## The matrix of E_1^{p,q} -> E_1^{p+1,q} over GF(l), or [] if one of
## these spaces is zero.
D1Matrix:=function(p,q)
local dimsA, dimsB, offsA, offsB, M, face, i, s, t;
if p<0 or p>Length(celldata)-2 then return []; fi;
dimsA:=CellHomologyDims(p,q);
dimsB:=CellHomologyDims(p+1,q);
if Sum(dimsA)=0 or Sum(dimsB)=0 then return []; fi;
offsA:=List([1..Length(dimsA)],i->Sum(dimsA{[1..i-1]}));
offsB:=List([1..Length(dimsB)],i->Sum(dimsB{[1..i-1]}));
M:=NullMat(Sum(dimsB),Sum(dimsA),GF(l));

for i in [1..Length(dimsB)] do
   face:=celldata[p+2][i]!.BoundaryImage;
   for t in [1..Length(face!.ListIFace)] do
      s:=face!.ListIFace[t];
      if dimsB[i]=0 or dimsA[s]=0 then continue; fi;
      M{offsB[i]+[1..dimsB[i]]}{offsA[s]+[1..dimsA[s]]}:=
         M{offsB[i]+[1..dimsB[i]]}{offsA[s]+[1..dimsA[s]]}
         +face!.ListSign[t]*FaceMatrix(faceMaps[p+1][i][t],q);
   od;
od;
return M;
end;

d1Matrices:=[];

## [dim E_1^{p,q}, dim E_1^{p+1,q}, matrix of d1]
Differential:=function(k,p,q)
if not k=1 then return fail; fi;
if p<0 or p>Length(celldata)-2 then return []; fi;
if not IsBound(d1Matrices[p+1]) then d1Matrices[p+1]:=[]; fi;
if not IsBound(d1Matrices[p+1][q+1]) then
   d1Matrices[p+1][q+1]:=D1Matrix(p,q);
fi;
return [E1page(p,q),E1page(p+1,q),d1Matrices[p+1][q+1]];
end;

################ PAGES ####################################
E1page:=function(p,q)
if p<0 or q<0 or p>=Length(celldata) then return 0; fi;
return Sum(CellHomologyDims(p,q));
end;

E2page:=function(p,q)
local dim, d, i;
dim:=E1page(p,q);
if dim=0 then return 0; fi;
for i in [p-1,p] do
   d:=Differential(1,i,q);
   if Length(d)>0 and Length(d[3])>0 then dim:=dim-RankMat(d[3]); fi;
od;
return dim;
end;

EnPage:=function(k,p,q)
if k=1 then return E1page(p,q);
elif k=2 then return E2page(p,q);
else return fail;
fi;
end;

################ COHOMOLOGY OF THE GROUP ##################
CohomologyOfGroup:=function(k)
Print("\n Users please self-aware that this attribute only works correctly in those cases whose d2 differentials are trivial \n");
return Sum([0..Minimum(k,Length(celldata)-1)],p->E2page(p,k-p));
end;

    return Objectify(HapEquivariantSpectralSequencePage,
                rec(
                    page:=EnPage,
                    differential:=Differential,
                    groupname:=groupname,
                    torsion:=l,
                    cohomology:=CohomologyOfGroup
                    ));

end);

###########################################################






InstallGlobalFunction("GroupHomomorphismToMatrix", function( phi,p)
local i,x,vectors,fgensA,fgensB,A,B,M,FreeGenerators, ElementToWord;


    ElementToWord:=function( G,L, g)
    local i,x,vectors,a;
        vectors:=CombinationDisjointSets(List([1..Size(L)],w->p));
        for x in vectors do
            a:=One(G);
            for i in [1..Size(x)] do
                a:=a*L[i]^x[i];
            od;
            if g=a then return x;fi;

        od;
    return false;
    end;
    A:=Source(phi);
    B:=Target(phi);

    FreeGenerators:=function(G)
    local gens,i,fgens;
        gens:=GeneratorsOfGroup(G);
        fgens:=[];
        for x in gens do
            if not Order(x)=1 then
                 if ElementToWord(G,fgens,x)=false then
                     Add(fgens,x);
                 fi;
            fi;
        od;
    return fgens;
    end;



    fgensA:=FreeGenerators(A);
    fgensB:=FreeGenerators(B);
    M:=[];
    for i in [1..Size(fgensA)] do
        Add(M,ElementToWord(B,fgensB,Image(phi,fgensA[i])));
    od;
    return TransposedMat(M);
end);

######################################################
DeclareGlobalFunction("MatrixSize");
InstallGlobalFunction(MatrixSize,
function(M)
return [Length(M),Length(M[1])];
end);
