#############################################################################
##
##  ResolutionFiniteGroup_alt
##
##  A rewrite of HAP's ResolutionFiniteGroup (G. Ellis) with the same
##  interface and output conventions.  The mathematics is unchanged: at
##  each level an acyclic matching on the Z-basis {g.e_j} is built by
##  elementary collapses, a new free generator is added whenever the
##  collapsing gets stuck, and the matching defines the contracting
##  homotopy.  What changes is how the matching is chosen, and the cost of
##  building it:
##
##   * Cost-aware collapsing.  Free pairs (x,m), where x is the only
##     unmatched face of m, wait in a priority queue keyed by an estimate
##     of the length of h(x), namely  1 + sum of |h(y)| over the other
##     faces y of m.  The cheapest pair is collapsed first (in degree 1
##     this is Dijkstra's algorithm and gives a shortest-path spanning tree
##     of the Cayley graph).  This keeps the contracting homotopy short,
##     and hence the boundaries of later generators short.
##
##   * Event-driven bookkeeping.  Each translated cell g.e_j keeps a count
##     of its unmatched faces; matching a face updates only the cells that
##     contain it (found through an inverse incidence index).  No rescans.
##
##   * Contractions are reduced (AlgebraicReduction) before being cached,
##     and computed once, when a pair is committed.
##
##   * The next new generator is the unmatched cell whose differential
##     p - h(d p) has the fewest terms, using the cached contraction
##     lengths; all cells are ranked once per degree rather than rescanned.
##
##   * Ties between equally cheap collapses are broken first-in-first-out
##     ("fifo") or in favour of translates of the newest generator
##     ("newest").  Neither is uniformly better (fifo tends to win for
##     symmetric/alternating groups, newest for many p-groups), so by
##     default both resolutions are built and the one with smaller total
##     rank, then fewer boundary terms, is returned.  The second run is
##     abandoned if it takes more than twice as long as the first.
##
##   * Matrix groups are handled through IsomorphismPermGroup, and all
##     optional arguments are passed on.
##
##  Arguments as for ResolutionFiniteGroup:
##     ResolutionFiniteGroup_alt(G or gens, n [, tietze [, p [, saveSpace or "extendible"]]])
##  Optional:  ResolutionFiniteGroup_alt(G, n : strategy := "fifo")   (or "newest")
##  for a single run with one tie-break rule.
##
##  In the top degree the cached contractions are discarded after use
##  (unless "extendible"); as in the original, R!.homotopy is then not
##  available in degree n-1.
##
#############################################################################

InstallGlobalFunction(ResolutionFiniteGroup,
function(arg)
local Worker;

##  All recursive calls go through the local Worker, so the file still
##  works if the global function is installed under another name.
Worker := function(arg)
local
    R, Gens, K, tietze, G, Elts, N, MT, Mult, ElementIndex, InvIdx,
    Charact, saveSpace, Extendible, AlgebraicRed, iso, args, i,
    MaxComplex, PseudoBoundary, ContractionMatrix, ComputedContractions,
    ContractionLength, Spheres,
    Dimension, Boundary, ChangeSign, Contraction, Homotopy, Differential,
    InitComputedContractions, NextResTerm, ExtendRes,
    strategy, newest, R1, R2, Score, t, deadline, aborted,
    AbsInt, SignInt;

AbsInt := AbsInt_HAP;
SignInt := SignInt_HAP;

#############################################################################
##  Arguments
#############################################################################
if IsGroup(arg[1]) then
    Gens := GeneratorsOfGroup(arg[1]);
    if Length(Gens) = 0 then Gens := [Identity(arg[1])]; fi;
else
    Gens := arg[1];
fi;
Gens := SSortedList(StructuralCopy(Gens));
K := arg[2];

tietze := false;
if Length(arg) > 2 then tietze := arg[3]; fi;
Charact := 0;
if Length(arg) > 3 and IsInt(arg[4]) then Charact := arg[4]; fi;
saveSpace := false; Extendible := false;
if Length(arg) > 4 then
    if arg[5] = "extendible" then Extendible := true;
    else saveSpace := arg[5]; fi;
fi;

G := GroupWithGenerators(Gens);
N := Order(G);

#############################################################################
##  Matrix groups: work in an isomorphic permutation group, passing on
##  all optional arguments.
#############################################################################
if IsMatrixGroup(G) then
    iso := IsomorphismPermGroup(G);
    args := ShallowCopy(arg);
    args[1] := Image(iso, G);
    R := CallFuncList(Worker, args);  # options pass through
    R!.elts := List(R!.elts, x -> PreImageElm(iso, x));
    R!.group := G;
    return R;
fi;

#############################################################################
##  Strategy.  Ties between equally cheap collapses are broken either
##  first-in-first-out ("fifo") or in favour of translates of the most
##  recently added generator ("newest").  Neither is uniformly better, so
##  by default ("best") both resolutions are built and the one with the
##  smaller total rank (then fewer boundary terms) is returned.
##  Use  ResolutionFiniteGroup_alt(G, n : strategy := "fifo")  for one run.
#############################################################################
strategy := ValueOption("strategy");
if strategy = fail then strategy := "best"; fi;
if not strategy in ["best", "fifo", "newest"] then
    Error("strategy must be \"best\", \"fifo\" or \"newest\"");
fi;

if strategy = "best" then
    Score := function(R)
    local n;
        n := R!.properties[1][2];
        return [Sum([1..n], k -> R!.dimension(k)),
                Sum([1..n], k -> Sum([1..R!.dimension(k)],
                                     j -> Length(R!.boundary(k, j))))];
    end;
    t := Runtime();
    PushOptions(rec(strategy := "fifo"));
    R1 := CallFuncList(Worker, arg);
    PopOptions();
    t := Runtime() - t;
    ##  The second run is abandoned if it takes more than twice as long.
    PushOptions(rec(strategy := "newest",
                    RFG_deadline := Runtime() + 2 * t + 500));
    R2 := CallFuncList(Worker, arg);
    PopOptions();
    if not IsBound(R2!.incomplete) and Score(R2) < Score(R1) then
        return R2;
    fi;
    return R1;
fi;
newest := (strategy = "newest");
deadline := ValueOption("RFG_deadline");
aborted := false;

#############################################################################
##  Elements (identity first) and multiplication by index.
#############################################################################
Elts := ShallowCopy(Elements(G));
if Elts[1] <> Identity(G) then
    i := Position(Elts, Identity(G));
    Elts[i] := Elts[1];
    Elts[1] := Identity(G);
fi;
RemoveSet(Gens, Identity(G));

ElementIndex := NewDictionary(Elts[1], true, G);
for i in [1..N] do AddDictionary(ElementIndex, Elts[i], i); od;

if N < 5096 then
    MT := MultiplicationTable(Elts);
    Mult := function(g, h) return MT[g][h]; end;
else
    MT := fail;
    Mult := function(g, h)
        return LookupDictionary(ElementIndex, Elts[g] * Elts[h]);
    end;
fi;
InvIdx := List([1..N], g -> LookupDictionary(ElementIndex, Inverse(Elts[g])));

if Charact = 0 then
    AlgebraicRed := AlgebraicReduction;
else
    AlgebraicRed := w -> AlgebraicReduction(w, Charact);
fi;

#############################################################################
##  State.
##  MaxComplex[i][j][g] = 1  : the (i-1)-cell g.e_j is matched downward
##                             (it occurs as the partner m in some h(y)).
##  ContractionMatrix[i][j][g] = 1 for those cells, or [+-k,t] when g.e_j
##     is matched upward with the i-cell t.e_k.
##  ComputedContractions[i][j][g] = reduced h(g.e_j) (Contraction sign
##     convention), 0 if not yet computed.
##  ContractionLength[i][j][g] = its length (0 for downward cells).
#############################################################################
MaxComplex := [[ListWithIdenticalEntries(N, 0)]];
MaxComplex[1][1][1] := 1;
PseudoBoundary := [];
ContractionMatrix := [];
ComputedContractions := [];
ContractionLength := [];

Dimension := function(i)
    if i < 0 then return 0; fi;
    if i = 0 then return 1; fi;
    return Length(PseudoBoundary[i]);
end;

ChangeSign := function(j, b)
    if j > 0 then return b; fi;
    return List(b, x -> [-x[1], x[2]]);
end;

Boundary := function(i, j)
    if i <= 0 then return []; fi;
    return ChangeSign(j, PseudoBoundary[i][AbsInt(j)]);
end;

InitComputedContractions := function(i)
    ComputedContractions[i] :=
        List([1..Dimension(i-1)], x -> ListWithIdenticalEntries(N, 0));
end;

#############################################################################
##  Contraction(i,x): x an (i-1)-cell, output a list of i-cells.
##  Same sign conventions as the original; values are cached reduced.
#############################################################################
Contraction := function(i, x)
local a, h, cached, m, s, c, e, y;
    if i < 1 then return [[-1, 1]]; fi;
    a := AbsInt(x[1]); h := x[2];
    cached := ComputedContractions[i][a][h];
    if cached <> 0 then return ChangeSign(x[1], cached); fi;
    m := ContractionMatrix[i][a][h];
    if m = 1 then return []; fi;
    # contraction of the positive cell [a,h]
    s := SignInt(m[1]);
    c := [[-m[1], m[2]]];
    for e in PseudoBoundary[i][AbsInt(m[1])] do
        y := [-s * e[1], Mult(m[2], e[2])];
        if AbsInt(y[1]) <> a or y[2] <> h then
            Append(c, Contraction(i, y));
        fi;
    od;
    c := AlgebraicRed(c);
    ComputedContractions[i][a][h] := c;
    return ChangeSign(x[1], c);
end;

Homotopy := function(i, p)
    if i < 0 then return fail; fi;
    return ChangeSign(-1, Contraction(i + 1, p));
end;

#############################################################################
##  Differential(i,p) = p - h(d p), p an (i-1)-cell.
#############################################################################
Differential := function(i, p)
local s, k, Diff, e;
    Diff := [p];
    if i = 1 then Add(Diff, [-1, 1]); return Diff; fi;
    s := SignInt(p[1]); k := p[2];
    for e in PseudoBoundary[i-1][AbsInt(p[1])] do
        Append(Diff, Contraction(i-1, [s * e[1], Mult(k, e[2])]));
    od;
    return Diff;
end;

#############################################################################
##  NextResTerm(i): build R_i and d_i.  "Faces" are cells of R_{i-1},
##  "cofaces" translated generators g.e_j of R_i.
#############################################################################
NextResTerm := function(i)
local
    MC, Remaining, Residual, Incidence, keepH, HK, HI, seq, Qhead,
    Push, Pop, NewFree, Closed, Mark, Register, Commit, Process,
    Order, ptr, CL, prevCL,
    a, g, j, e, p, Diff, cost, l, NewGen;

    keepH := true;   # cost-ordered collapsing in every degree (needs h)

    PseudoBoundary[i] := [];
    MaxComplex[i+1] := [];
    ContractionMatrix[i] := List(MaxComplex[i], ShallowCopy);
    MC := List(MaxComplex[i], ShallowCopy);
    InitComputedContractions(i);
    ContractionLength[i] := List(MC, x -> ListWithIdenticalEntries(N, 0));
    CL := ContractionLength[i];
    Spheres := [];

    Remaining := Sum(MC, r -> N - Sum(r));
    Residual := [];
    Incidence := List(MC, x -> []);

    ##  Queue of free pairs.  When the homotopy is needed it is a binary
    ##  min-heap on (estimated |h(x)|, insertion order); otherwise FIFO.
    HK := []; HI := []; seq := 0; Qhead := 1;

    Push := function(key, item)
    local n, k, par;
        seq := seq + 1;
        if not keepH then Add(HI, item); return; fi;
        if newest then
            key := (key * 2^16 + (2^16 - item[1])) * 2^32 + seq;
        else
            key := key * 2^32 + seq;
        fi;
        n := Length(HK) + 1;
        k := n;
        while k > 1 do
            par := QuoInt(k, 2);
            if HK[par] <= key then break; fi;
            HK[k] := HK[par]; HI[k] := HI[par];
            k := par;
        od;
        HK[k] := key; HI[k] := item;
    end;

    Pop := function()
    local top, n, key, item, k, c;
        if not keepH then
            if Qhead > Length(HI) then return fail; fi;
            top := HI[Qhead]; Unbind(HI[Qhead]); Qhead := Qhead + 1;
            return top;
        fi;
        n := Length(HK);
        if n = 0 then return fail; fi;
        top := HI[1];
        key := HK[n]; item := HI[n];
        Unbind(HK[n]); Unbind(HI[n]);
        n := n - 1;
        if n > 0 then
            k := 1;
            while true do
                c := 2 * k;
                if c > n then break; fi;
                if c < n and HK[c+1] < HK[c] then c := c + 1; fi;
                if key <= HK[c] then break; fi;
                HK[k] := HK[c]; HI[k] := HI[c];
                k := c;
            od;
            HK[k] := key; HI[k] := item;
        fi;
        return top;
    end;

    ##  The coface [j,g] has just reached one unmatched face: queue it,
    ##  keyed by 1 + sum of |h(y)| over its other faces.
    NewFree := function(j, g)
    local key, e, b, h;
        key := 1;
        if keepH then
            for e in PseudoBoundary[i][j] do
                h := Mult(g, e[2]);
                b := AbsInt(e[1]);
                if MC[b][h] = 1 then key := key + CL[b][h]; fi;
            od;
        fi;
        Push(key, [j, g]);
    end;

    ##  Record that the coface [j,g] has no unmatched faces.
    Closed := function(j, g)
        if tietze then
            Add(Spheres, List(PseudoBoundary[i][j], e -> [e[1], Mult(g, e[2])]));
        fi;
    end;

    ##  Mark face [a,h] as matched; update the cofaces containing it.
    Mark := function(a, h)
    local inc, gg, r;
        MC[a][h] := 1;
        Remaining := Remaining - 1;
        for inc in Incidence[a] do
            gg := Mult(h, InvIdx[inc[2]]);
            r := Residual[inc[1]][gg] - 1;
            Residual[inc[1]][gg] := r;
            if r = 1 then NewFree(inc[1], gg);
            elif r = 0 then Closed(inc[1], gg); fi;
        od;
    end;

    ##  Register the boundary of the new generator j.
    Register := function(j)
    local e, gg, r, rr;
        for e in PseudoBoundary[i][j] do
            Add(Incidence[AbsInt(e[1])], [j, e[2]]);
        od;
        rr := ListWithIdenticalEntries(N, 0);
        Residual[j] := rr;
        for gg in [1..N] do
            r := 0;
            for e in PseudoBoundary[i][j] do
                if MC[AbsInt(e[1])][Mult(gg, e[2])] = 0 then r := r + 1; fi;
            od;
            rr[gg] := r;
            if r = 1 then NewFree(j, gg);
            elif r = 0 then Closed(j, gg); fi;
        od;
    end;

    ##  Commit the matching of face [a,h] with partner [+-j,g].
    Commit := function(a, h, partner)
        ContractionMatrix[i][a][h] := partner;
        if keepH then
            CL[a][h] := Length(Contraction(i, [a, h]));
        fi;
        Mark(a, h);
    end;

    ##  Collapse free pairs until none is left.
    Process := function()
    local item, j, g, e, hh, b;
        while true do
            item := Pop();
            if item = fail then return; fi;
            if deadline <> fail and Runtime() > deadline then
                aborted := true;
                return;
            fi;
            j := item[1]; g := item[2];
            if Residual[j][g] = 1 then
                for e in PseudoBoundary[i][j] do
                    hh := Mult(g, e[2]);
                    b := AbsInt(e[1]);
                    if MC[b][hh] = 0 then
                        MaxComplex[i+1][j][g] := 1;
                        Commit(b, hh, [SignInt(e[1]) * j, g]);
                        break;
                    fi;
                od;
            fi;
        od;
    end;

    ##  Rank the unmatched faces once by the number of terms of their
    ##  differential p - h(d p), using cached contraction lengths.
    if i = 1 then
        Order := Filtered([1..N], g -> MC[1][g] = 0);
        Order := List(Order, g -> [1, g]);
    else
        prevCL := ContractionLength[i-1];
        Order := [];
        for a in [1..Length(MC)] do
            for g in [1..N] do
                if MC[a][g] = 0 then
                    cost := 1;
                    for e in PseudoBoundary[i-1][a] do
                        cost := cost + prevCL[AbsInt(e[1])][Mult(g, e[2])];
                    od;
                    Add(Order, [cost, a, g]);
                fi;
            od;
        od;
        Sort(Order);
        Order := List(Order, x -> [x[2], x[3]]);
    fi;
    ptr := 1;

    l := ListWithIdenticalEntries(N, 0); l[1] := 1;

    while Remaining > 0 do
        if deadline <> fail and Runtime() > deadline then
            aborted := true;
            return;
        fi;
        while MC[Order[ptr][1]][Order[ptr][2]] = 1 do ptr := ptr + 1; od;
        p := Order[ptr];
        Diff := AlgebraicRed(Differential(i, p));
        if tietze then Diff := TietzeReduction(Spheres, Diff); fi;
        Add(PseudoBoundary[i], Diff);
        Add(MaxComplex[i+1], ShallowCopy(l));
        j := Length(PseudoBoundary[i]);
        Commit(p[1], p[2], [j, 1]);
        Register(j);
        Process();
    od;

    ##  In the top degree the cached contractions were only needed to
    ##  order the collapses; free them unless the resolution may be extended.
    if i = K and not Extendible then
        InitComputedContractions(i);
    fi;
end;

#############################################################################
##  Resolution object.
#############################################################################
R := Objectify(HapResolution,
        rec(
        dimension := Dimension,
        boundary := Boundary,
        homotopy := Homotopy,
        elts := Elts,
        group := G,
        vectorField := ContractionMatrix,
        properties :=
           [["length", 0],
            ["reduced", true],
            ["type", "resolution"],
            ["characteristic", Charact]]));

ExtendRes := function()
local i;
    i := R!.properties[1][2] + 1;
    NextResTerm(i);
    if aborted then return; fi;
    R!.properties[1][2] := i;
    MaxComplex[i] := [];
    if i > 1 and saveSpace then
        InitComputedContractions(i - 1);
    fi;
end;

if Extendible then R!.extend := ExtendRes; fi;

for i in [1..K] do
    ExtendRes();
    if aborted then
        R!.incomplete := true;
        break;
    fi;
od;

return R;
end;

return CallFuncList(Worker, arg);
end);
