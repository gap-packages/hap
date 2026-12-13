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
##  Options as alternatives to the positional arguments (December 2026):
##     : tietze := true        as  ResolutionFiniteGroup(G, n, true)
##     : modulus := p          as  ResolutionFiniteGroup(G, n, false, p)
##     : extendible := true    as  ResolutionFiniteGroup(G, n, false, 0, "extendible")
##     : saveSpace := true     as  ResolutionFiniteGroup(G, n, false, 0, true)
##  An option overrides the corresponding positional argument, and
##  extendible and saveSpace may be used together.
##
##  In the top degree the cached contractions are discarded after use
##  (unless "extendible"); as in the original, R!.homotopy is then not
##  available in degree n-1.
##
#############################################################################
##  Degree-1 change for resFiniteGroupALT2AIE.gi (December 2026).
##  In degree 1, try the generators given (or GeneratorsOfGroup(G)) first,
##  in place of the first elements in element order.  With a minimal
##  generating set, R_1 then has the minimal rank. 
############################################################################
##  Word-length order of the elements for resFiniteGroupALT2AIE.gi introduced
##  (December 2026).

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
    InitComputedContractions, NextResTerm, ExtendRes, GensIdx,
    S, seen, layer, next, x, g, s,
    Elts0, Pi, PiInv, BCache, TranslateVF,
    strategy, newest, R1, R2, Score, t, deadline, aborted,
    AbsInt, SignInt;

AbsInt := AbsInt_HAP;
SignInt := SignInt_HAP;

#############################################################################
##  Arguments
#############################################################################
if IsGroup(arg[1]) then
    ##  December 2026: a small generating set, as the word-length order and
    ##  degree 1 work much better with few generators.
    #if IsSolvableGroup(arg[1]) then
    if IsPolycyclicGroup(arg[1]) then
        Gens := MinimalGeneratingSet(arg[1]);
    else
        Gens := SmallGeneratingSet(arg[1]);
    fi;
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

##  December 2026: options as alternatives to the positional arguments;
##  an option overrides the corresponding positional argument.
if ValueOption("tietze") <> fail then
    tietze := ValueOption("tietze");
    if not tietze in [true, false] then
        Error("the option tietze must be true or false");
    fi;
fi;
if ValueOption("modulus") <> fail then
    Charact := ValueOption("modulus");
    if not (Charact = 0 or IsPosInt(Charact) and IsPrimeInt(Charact)) then
        Error("the option modulus must be 0 or a prime");
    fi;
fi;
if ValueOption("extendible") <> fail then
    Extendible := ValueOption("extendible");
    if not Extendible in [true, false] then
        Error("the option extendible must be true or false");
    fi;
fi;
if ValueOption("saveSpace") <> fail then
    saveSpace := ValueOption("saveSpace");
    if not saveSpace in [true, false] then
        Error("the option saveSpace must be true or false");
    fi;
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
Elts0 := Elts;   # the order presented to the user: R!.elts = Elts0
Pi := fail;      # Pi[k] = position in Elts0 of the k-th element used inside
##  December 2026: order the elements by word length in Gens and their
##  inverses (breadth-first search from the identity; elements at the same
##  distance in GAP's order).  The collapses depend on the order of the
##  elements, and this order usually gives much smaller resolutions
##  than Elements(G), though not always.  Use
##      ResolutionFiniteGroup(G, n : wordOrder := false)
##  to keep the order of Elements(G).
if ValueOption("wordOrder") <> false and Length(Gens) > 0 then
    S := Set(Concatenation(Gens, List(Gens, Inverse)));
    seen := NewDictionary(Elts[1], false, G);
    AddDictionary(seen, Elts[1]);
    layer := [Elts[1]];
    Elts := [Elts[1]];
    while Length(layer) > 0 do
        next := [];
        for g in layer do
            for s in S do
                x := g * s;
                if not KnowsDictionary(seen, x) then
                    AddDictionary(seen, x);
                    Add(next, x);
                fi;
            od;
        od;
        Sort(next);
        Append(Elts, next);
        layer := next;
    od;
    Pi := [];
fi;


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

##  December 2026: the resolution is built with the elements in word-length
##  order, but presented with R!.elts = Elts0 (as Elements(G), so sorted
##  where Elements(G) is).  Boundaries, homotopy and vectorField are
##  translated between the two numberings.
if Pi <> fail then
    PiInv := List(Elts0, x -> LookupDictionary(ElementIndex, x));
    Pi := [];
    for i in [1..N] do Pi[PiInv[i]] := i; od;
fi;
BCache := [];
TranslateVF := function()
local V, i, a, g, m, row, new;
    V := [];
    for i in [1..Length(ContractionMatrix)] do
        V[i] := [];
        for a in [1..Length(ContractionMatrix[i])] do
            row := ContractionMatrix[i][a];
            new := [];
            for g in [1..Length(row)] do
                if IsBound(row[g]) then
                    m := row[g];
                    if IsList(m) then new[Pi[g]] := [m[1], Pi[m[2]]];
                    else new[Pi[g]] := m; fi;
                fi;
            od;
            V[i][a] := new;
        od;
    od;
    return V;
end;
GensIdx := List(Gens, x -> LookupDictionary(ElementIndex, x));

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
local a;
    if i <= 0 then return []; fi;
    a := AbsInt(j);
    if Pi = fail then return ChangeSign(j, PseudoBoundary[i][a]); fi;
    if not IsBound(BCache[i]) then BCache[i] := []; fi;
    if not IsBound(BCache[i][a]) then
        BCache[i][a] := List(PseudoBoundary[i][a], x -> [x[1], Pi[x[2]]]);
    fi;
    return ChangeSign(j, BCache[i][a]);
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
    if Pi = fail then return ChangeSign(-1, Contraction(i + 1, p)); fi;
    return List(ChangeSign(-1, Contraction(i + 1, [p[1], PiInv[p[2]]])),
                x -> [x[1], Pi[x[2]]]);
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
        #Order := Filtered([1..N], g -> MC[1][g] = 0);
        #Order := List(Order, g -> [1, g]);
        Order := Concatenation(GensIdx, Difference([1..N], GensIdx));
        Order := Filtered(Order, g -> MC[1][g] = 0);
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
        elts := Elts0,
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

if Extendible then
    R!.extend := function()
        ExtendRes();
        if Pi <> fail then R!.vectorField := TranslateVF(); fi;
    end;
fi;

for i in [1..K] do
    ExtendRes();
    if aborted then
        R!.incomplete := true;
        break;
    fi;
od;
if Pi <> fail then R!.vectorField := TranslateVF(); fi;

return R;
end;

return CallFuncList(Worker, arg);
end);

#############################################################################
##
##  GeneratorsForResolutionFiniteGroup(G, k, degree)          (December 2026)
##
##  Looks for a generating set of the finite group G for which
##  ResolutionFiniteGroup gives a small resolution.  The resolution built
##  by ResolutionFiniteGroup depends a great deal on the generators: for
##  SmallGroup(128,1000) a good set of 4 generators gives the least possible
##  ranks (the mod-2 Betti numbers) up to degree 11, while
##  MinimalGeneratingSet(G) gives larger ranks and 40 times as many
##  boundary terms.
##
##  The candidates are the default generators (MinimalGeneratingSet(G) if G
##  is solvable, SmallGeneratingSet(G) otherwise) and k random generating
##  sets of the same size, each with strategy "fifo" and "newest".
##   1. Each candidate is tried up to the given degree.  A trial is
##      abandoned if it takes more than three times as long as the fastest
##      trial so far (and at least 1 s).
##   2. Look-ahead: the trials of the default generators and the three best
##      other trials are built two degrees further, to degree+2, because a
##      set that is good in low degrees can blow up later.  Each run is
##      abandoned if it takes more than 25 times as long as its own trial or
##      as the fastest trial, or more than three times as long as the
##      fastest look-ahead run so far (and at least 1 s).
##  The smallest total rank, then fewest boundary terms, at degree+2 wins;
##  on a tie the default generators are kept.  If every look-ahead run is
##  abandoned, nothing is known to be safe beyond the trial degree, and the
##  default generators are returned with strategy "best", the default.
##  Options given to this function (modulus, wordOrder, tietze) are passed
##  on to the trials.
##
##  Returns a record with components
##     generators, strategy        to use as
##        ResolutionFiniteGroup(r.generators, n : strategy := r.strategy)
##     ranks, boundaryTerms        of the winning run, degrees 1..degree+2
##     found                       false if every look-ahead run was
##                                 abandoned (then ranks and boundaryTerms
##                                 are fail).
##
##  A good result up to degree+2 still does not guarantee a good
##  resolution in much higher degrees.  The random sets come from GAP's
##  global random source, so use  Reset(GlobalMersenneTwister, s)  first to
##  repeat a search.
##
#############################################################################
InstallGlobalFunction(GeneratorsForResolutionFiniteGroup,
function(G, k, deg)
local gens, d, Trial, cands, fastest, count, tries, s, r, i, Best, finals,
      order, c, lim, cap;

    if not (IsGroup(G) and IsFinite(G)) then
        Error("G must be a finite group");
    fi;
    if not (IsInt(k) and k >= 0 and IsPosInt(deg)) then
        Error("k must be an integer >= 0 and degree a positive integer");
    fi;
    if Size(G) = 1 then
        return rec(generators := [One(G)], strategy := "fifo",
                   ranks := ListWithIdenticalEntries(deg + 2, 0),
                   boundaryTerms := ListWithIdenticalEntries(deg + 2, 0),
                   found := true);
    fi;

    #if IsSolvableGroup(G) then
    if IsPolycyclicGroup(G) then
        gens := MinimalGeneratingSet(G);
    else
        gens := SmallGeneratingSet(G);
    fi;
    d := Length(gens);

    ##  Build the resolution up to degree deg with the given generators and
    ##  strategy; fail if it is abandoned at the time limit (in ms).
    Trial := function(gens, s, limit, deg)
    local opts, t, R, ranks, terms;
        opts := rec(strategy := s);
        if limit <> fail then opts.RFG_deadline := Runtime() + limit; fi;
        PushOptions(opts);
        t := Runtime();
        R := ResolutionFiniteGroup(gens, deg);
        t := Runtime() - t;
        PopOptions();
        if IsBound(R!.incomplete) then return fail; fi;
        ranks := List([1..deg], R!.dimension);
        terms := Size(R);
        return rec(generators := gens, strategy := s, ranks := ranks,
                   boundaryTerms := terms, time := t,
                   score := [Sum(ranks), Sum(terms)]);
    end;

    ##  position of the best of a list of trials: smallest score, then the
    ##  earlier one (so the default generators before random ones)
    Best := L -> PositionMinimum(List([1..Length(L)], j -> [L[j].score, j]));

    ##  1. trials up to degree deg
    cands := [];
    for s in ["fifo", "newest"] do
        Add(cands, Trial(gens, s, fail, deg));
    od;
    fastest := Minimum(List(cands, c -> c.time));

    count := 0; tries := 0;
    while count < k and tries < 100 * k do
        tries := tries + 1;
        gens := List([1..d], i -> Random(G));
        if Size(Group(gens)) = Size(G) then
            count := count + 1;
            for s in ["fifo", "newest"] do
                r := Trial(gens, s, Maximum(1000, 3 * fastest), deg);
                if r <> fail then
                    Add(cands, r);
                    fastest := Minimum(fastest, r.time);
                fi;
            od;
        fi;
    od;

    ##  2. look-ahead to degree deg+2: the two default trials first, then the
    ##     three best other trials
    order := cands{[1, 2]};
    cands := cands{[3..Length(cands)]};
    while Length(cands) > 0 and Length(order) < 5 do
        i := Best(cands);
        Add(order, cands[i]);
        Remove(cands, i);
    od;
    cap := 25 * Maximum(fastest, 1);
    finals := []; fastest := infinity;
    for c in order do
        lim := Maximum(1000, Minimum(25 * c.time, cap, 3 * fastest));
        r := Trial(c.generators, c.strategy, lim, deg + 2);
        if r <> fail then
            Add(finals, r);
            fastest := Minimum(fastest, r.time);
        fi;
    od;

    if Length(finals) = 0 then
        return rec(generators := order[1].generators, strategy := "best",
                   ranks := fail, boundaryTerms := fail, found := false);
    fi;
    r := finals[Best(finals)];
    return rec(generators := r.generators, strategy := r.strategy,
               ranks := r.ranks, boundaryTerms := r.boundaryTerms,
               found := true);
end);
