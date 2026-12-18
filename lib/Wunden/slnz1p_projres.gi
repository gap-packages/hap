# Projective resolutions for SL(n,Z[1/p]). See SLNZ1P.md.
# Only these computations require the optional external program.
InstallGlobalFunction(SLnZ1pExecutable, function()
    local file;
    file := PathSystemProgram("PERF_DualPerfectComputation");
    if file = fail then
        Error("PERF_DualPerfectComputation was not found on PATH. ",
              "Run bash lib/Wunden/install-dual-perfect.sh from the HAP folder, ",
              "then restart GAP with the installation bin directory on PATH. ",
              "See lib/Wunden/SLNZ1P.md");
    fi;
    return file;
end);

# Native chain format uses zero-based orbits and rational coefficients.
InstallGlobalFunction(SLnZ1pWriteChain, function(stream,chain)
    local t,row;
    AppendTo(stream,Length(chain),"\n");
    for t in chain do
        AppendTo(stream,t.iOrb-1," ",t.value,"\n",Length(t.M)," ",Length(t.M[1]),"\n");
        for row in t.M do
            AppendTo(stream,JoinStringsWithSeparator(List(row,String)," "),"\n");
        od;
    od;
end);

InstallGlobalFunction(PerfectDualTangentOrientations, function(n)
    local pairs, pack, unpack, evaluate, tangent, transport, orientation;
    pairs := Concatenation(List([1..n], i -> List([i..n], j -> [i,j])));
    pack := Q -> List(pairs, p -> Q[p[1]][p[2]]);
    unpack := function(v)
        local Q, k, p;
        Q := NullMat(n,n);
        for k in [1..Length(pairs)] do
            p := pairs[k]; Q[p[1]][p[2]] := v[k]; Q[p[2]][p[1]] := v[k];
        od;
        return Q;
    end;
    evaluate := v -> List(pairs, function(p)
        if p[1]=p[2] then return v[p[1]]^2; fi;
        return 2*v[p[1]]*v[p[2]];
    end);
    tangent := EXT -> NullspaceMat(TransposedMat(List(EXT,evaluate)));
    # Left action g on forms: Q -> g Q g^t; on row vectors: EXT -> EXT/g.
    transport := function(B,g)
        return List(B, v -> pack(g*unpack(v)*TransposedMat(g)));
    end;
    orientation := function(B,C)
        local coordinates, determinant;
        if IsEmpty(B) then return 1; fi;
        coordinates := List(B, v -> SolutionMat(C,v));
        if fail in coordinates then Error("Incompatible tangent spaces"); fi;
        determinant := DeterminantMat(coordinates);
        if determinant=0 then Error("Degenerate cell orientation"); fi;
        return SignInt(determinant);
    end;
    return rec(evaluate := evaluate, tangent := tangent, transport := transport,
        orientation := orientation);
end);

# Maintain an index even when HAP code appends directly to the element list.
InstallGlobalFunction(PerfectDualMatrixIndex, function(elts)
    local positions, indexed;
    positions := NewDictionary(elts[1],true);
    indexed := 0;
    return function(g)
        local pos;
        while indexed<Length(elts) do
            indexed := indexed+1;
            AddDictionary(positions,elts[indexed],indexed);
        od;
        pos := LookupDictionary(positions,g);
        if pos=fail then
            Add(elts,g);
            indexed := indexed+1;
            AddDictionary(positions,g,indexed);
            pos := indexed;
        fi;
        return pos;
    end;
end);

# Share a lazy worker across resolutions and convenience calls of the same
# rank. Each GAP session owns its processes and their in-memory caches.
BindGlobal("SLnZ1pWorkers", []);

InstallGlobalFunction(SLnZ1pCycleLift, function(rank)
    local worker, close, query, lift, complex;
    if not IsInt(rank) or rank<2 then Error("Expected an integer n >= 2"); fi;
    if not IsBound(SLnZ1pWorkers[rank]) then
        SLnZ1pWorkers[rank] := rec(binary := SLnZ1pExecutable(),
            process := fail, busy := false);
    fi;
    worker := SLnZ1pWorkers[rank];
    close := function()
        if worker.process<>fail then
            CloseStream(worker.process);
            worker.process := fail;
        fi;
        worker.busy := false;
        Unbind(worker.cells);
    end;

    query := function(operation,d,chain)
        local data, stream, header, line, reply, result;
        data := "";
        if operation<>"complex" then
            if not IsInt(d) or d<0 then Error("Expected a nonnegative degree"); fi;
            stream := OutputTextString(data,true);
            SetPrintFormattingStatus(stream,false);
            SLnZ1pWriteChain(stream,chain);
            CloseStream(stream);
        fi;

        # Discard any partial reply left over after an interrupted call.
        if worker.busy then close(); fi;
        if worker.process=fail then
            worker.process := InputOutputLocalProcess(DirectoryCurrent(),worker.binary,
                ["--rank",String(rank),"serve"]);
            if worker.process=fail then Error("Cannot start the dual complex worker"); fi;
        fi;
        worker.busy := true;
        header := Concatenation(operation," ",String(d)," ",String(Length(data)),"\n");
        if WriteAll(worker.process,Concatenation(header,data))<>true then
            close();
            Error("Could not send the dual complex request");
        fi;
        reply := "";
        repeat
            line := ReadAll(worker.process);
            if line=fail or IsEmpty(line) then
                close();
                Error("Dual complex worker stopped during ",operation);
            fi;
            Append(reply,line);
        until EndsWith(reply,";\n");
        worker.busy := false;
        if reply="invalid;\n" then
            Error("Invalid dual chain input. Check the degree, orbit numbers, ",
                "rational coefficients, and unimodular ",rank,"-by-",rank," matrices.");
        fi;
        stream := InputTextString(reply);
        result := ReadAsFunction(stream)();
        CloseStream(stream);
        return result;
    end;

    lift := function(d,chain)
        local result;
        result := query("lift",d,chain);
        if result=fail then Error("Expected a cycle in the augmented dual complex"); fi;
        return result;
    end;

    complex := function()
        if not IsBound(worker.cells) then
            worker.cells := query("complex",0,[]);
        fi;
        # Preserve the original interface: callers can edit their own copy.
        return StructuralCopy(worker.cells);
    end;

    return rec(
        boundary := function(d,chain) return query("boundary",d,chain); end,
        lift := lift,
        close := close,
        complex := complex);
end);

# Remove precisely the primes inverted in the coefficient ring.
InstallGlobalFunction(PerfectDualPrimeToPart, function(n,m)
    local divisor;
    if n=0 then return 0; fi;
    repeat
        divisor := Gcd(n,m);
        n := n/divisor;
    until divisor=1;
    return n;
end);

InstallGlobalFunction(PerfectDualPrimeToSixPart, n -> PerfectDualPrimeToPart(n,6));

InstallMethod(\in, "for the localized coefficient ring",
    [IsRat, IsRing and HasPerfectDualCoefficientDenominator],
    function(x,R)
        return PerfectDualPrimeToPart(DenominatorRat(x),
            PerfectDualCoefficientDenominator(R))=1;
    end);

InstallMethod(\in, "for SL(n,Z[1/p])",
    [IsMatrix, IsGroup and HasPerfectDualSLnLocalizationPrime], function(g,G)
        local p, n;
        n := Length(One(G));
        p := PerfectDualSLnLocalizationPrime(G);
        return Length(g)=n and ForAll(g,row -> Length(row)=n)
            and ForAll(Concatenation(g),x -> IsRat(x) and
                PerfectDualPrimeToPart(DenominatorRat(x),p)=1)
            and DeterminantMat(g)=1;
    end);

# RestrictNonFreeResolution tests many cosets for membership in K.
# For diagonal lattice bases these tests reduce to entry divisibilities.
InstallMethod(\in, "for integral stabilizers of diagonal lattice flags",
    [IsMatrix, IsGroup and HasPerfectDualFlagDivisors], function(g,K)
        local divisors, n, t;
        divisors := PerfectDualFlagDivisors(K);
        n := Length(One(K));
        if Length(g)<>n or not ForAll(g,row -> Length(row)=n) or
            not ForAll(Concatenation(g),IsInt) then return false; fi;
        for t in divisors do
            if not IsInt(g[t[1]][t[2]]/t[3]) then return false; fi;
        od;
        return DeterminantMat(g)=1;
    end);

DeclareCategory("IsHapSLnZ1pProjectiveResolution",IsHapComplex);
BindGlobal("HapSLnZ1pProjectiveResolutionType", NewType(FamilyObj(rec()),
    IsHapSLnZ1pProjectiveResolution and IsComponentObjectRep));
InstallOtherMethod(Length, "for the localized SL(n) projective resolution",
    [IsHapSLnZ1pProjectiveResolution], P -> EvaluateProperty(P,"length"));
InstallMethod(GroupOfResolution, "for the localized SL(n) projective resolution",
    [IsHapSLnZ1pProjectiveResolution], P -> P!.group);
InstallOtherMethod(Homology, "for the localized SL(n) resolution",
    [IsHapSLnZ1pProjectiveResolution,IsInt], function(P,d) return P!.homology(d); end);
InstallMethod(ViewObj, "for the localized SL(n) projective resolution",
    [IsHapSLnZ1pProjectiveResolution], 1, function(P)
        Print("Projective resolution over Z[1/",
            PerfectDualCoefficientDenominator(P!.coefficientRing),
            "] for SL(",P!.rank,",Z[1/",P!.prime,"])");
    end);

InstallGlobalFunction(PerfectDualSLnStabilizerModels, function(B,C)
    local data, geometry, one, elts, nativeIndex, stabs, tangents, boundaries,
          characters, reflection, SL, GL, native, base, elementIndex, stabilizerEntries,
          s, r, H, bases, a, inverse, generators, integralGenerators, K,
          restricted, stabilizerResolution, parent, face, toBase, fromBase,
          diagonal, divisors, i, j, divisor, baseSigns, cellSigns;
    data := C.complex();
    one := One(B!.group);
    geometry := PerfectDualTangentOrientations(Length(one));
    elts := [one];
    nativeIndex := PerfectDualMatrixIndex(elts);
    stabs := List(data.cells,row -> List(row,function(c)
        # In odd rank choose -I as the first determinant-minus-one
        # witness. This preserves the original SL(3) representatives.
        if IsOddInt(Length(one)) then
            return Group(Concatenation([-one],c.stabilizerGenerators),one);
        fi;
        return Group(c.stabilizerGenerators,one);
    end));
    for H in Concatenation(stabs) do SetIsFinite(H,true); od;
    tangents := List(data.cells,row -> List(row,c -> geometry.tangent(c.EXT)));
    boundaries := List(data.cells,row -> List(row,c -> List(c.boundary,t ->
        [t.value*t.iOrb,nativeIndex(t.M^-1)])));
    characters := List(data.cells,row -> List(row,c -> NewDictionary(one,true)));

    # Native orbits are GL orbits. In even rank -I lies in SL, and a GL
    # orbit can split into two SL orbits. Keep both coordinate conversions.
    SL := B!.stabilizer(0,1);
    reflection := IdentityMat(Length(one));
    reflection[1][1] := -1;
    GL := Group(Concatenation(GeneratorsOfGroup(SL),[reflection]));
    SetIsFinite(GL,false);
    native := Objectify(HapNonFreeResolution,rec(
        group := GL, elts := elts, homotopy := fail,
        dimension := function(d)
            if d<0 or d>data.cellDimension then return 0; fi;
            return Length(data.cells[d+1]);
        end,
        boundary := function(d,k)
            return List(boundaries[d+1][AbsInt(k)],t -> [SignInt(k)*t[1],t[2]]);
        end,
        stabilizer := function(d,k) return stabs[d+1][AbsInt(k)]; end,
        action := function(d,k,j)
            local dictionary, sign, basis;
            dictionary := characters[d+1][AbsInt(k)];
            sign := LookupDictionary(dictionary,elts[j]);
            if sign=fail then
                basis := tangents[d+1][AbsInt(k)];
                sign := geometry.orientation(geometry.transport(basis,elts[j]),basis);
                AddDictionary(dictionary,elts[j],sign);
            fi;
            return sign;
        end,
        properties := [["length",data.cellDimension],["characteristic",0],
                       ["type","resolution"]]));
    base := RestrictNonFreeResolution(native,SL);
    elementIndex := PerfectDualMatrixIndex(base!.elts);

    stabilizerEntries := List([0..Length(B)],s -> []);
    for s in [0..Length(B)] do
        for r in [1..B!.dimension(s)] do
            H := B!.stabilizer(s,r);
            bases := B!.cellRepresentatives[s+1][r];
            inverse := bases[1];
            a := inverse^-1;
            generators := GeneratorsOfGroup(H);
            integralGenerators := List(generators,g -> a*g*inverse);
            # HAP uses column lattices. The standalone building also has
            # a row-lattice version, whose integral chart is the inverse.
            if not ForAll(integralGenerators,g -> ForAll(Concatenation(g),IsInt)) then
                a := bases[1];
                inverse := a^-1;
                integralGenerators := List(generators,g -> a*g*inverse);
            fi;
            if not ForAll(integralGenerators,g -> ForAll(Concatenation(g),IsInt)) then
                Error("The building stabilizer could not be transported into SL(n,Z)");
            fi;
            K := Group(integralGenerators,one);
            if IsBoundGlobal("HasBTBuildingLatticeBases") and
               HasBTBuildingLatticeBases(H) and ForAll(bases,IsDiagonalMat) then
                # With D=a*b, (D^-1*g*D)[i,j] = g[i,j]*D[j,j]/D[i,i].
                diagonal := List(bases,b -> DiagonalOfMat(a*b));
                divisors := [];
                for i in [1..Length(one)] do
                    for j in [1..Length(one)] do
                        divisor := Lcm(List(diagonal,v -> DenominatorRat(v[j]/v[i])));
                        if divisor>1 then Add(divisors,[i,j,divisor]); fi;
                    od;
                od;
                SetPerfectDualFlagDivisors(K,divisors);
            else
                SetNonFreeConjugationData(K,rec(original := H,conjugator := a));
            fi;
            SetIsFinite(K,false);
            # In rank four a chamber has index 315 already at p=2.
            # Restrict along a flag of faces in the same integral chart.
            parent := fail;
            if Length(one)>=4 and s>=2 then
                face := Position(B!.cellRepresentatives[s],bases{[1..s]});
                if face<>fail and stabilizerEntries[s][face].basis=a then
                    parent := stabilizerEntries[s][face];
                fi;
            fi;
            if parent=fail then
                restricted := RestrictNonFreeResolution(base,K);
            else
                restricted := RestrictNonFreeResolution(parent.restricted,K);
            fi;
            stabilizerResolution := ConjugateNonFreeResolution(restricted,inverse);
            stabilizerEntries[s+1][r] := rec(group := H, basis := a, inverse := inverse,
                parent := parent, restricted := restricted, resolution := stabilizerResolution);
        od;
    od;
    # Compose HAP's restriction maps along the chosen flag.
    toBase := function(entry,d,i)
        local cell, g;
        g := one;
        while entry<>fail do
            cell := entry.restricted!.restrictionCells[d+1][i];
            g := g*cell.translate;
            i := cell.originalCell;
            entry := entry.parent;
        od;
        return rec(originalCell := i, translate := g);
    end;
    fromBase := function(entry,d,word)
        if entry.parent<>fail then word := fromBase(entry.parent,d,word); fi;
        return entry.restricted!.fromOriginal(d,word);
    end;
    # Compute each finite SL stabilizer character once. A restricted cell
    # t*e has stabilizer K intersect t*Stab(e)*t^-1, with the same signs.
    baseSigns := List(data.cells,row -> []);
    cellSigns := function(entry,d,i)
        local cell, k, H, inverse, signs, pair, g;
        cell := toBase(entry,d,i);
        k := cell.originalCell;
        if not IsBound(baseSigns[d+1][k]) then
            H := base!.stabilizer(d,k);
            SetIsFinite(H,true);
            baseSigns[d+1][k] := List(Elements(H),
                h -> [h,base!.action(d,k,elementIndex(h))]);
        fi;
        inverse := cell.translate^-1;
        signs := [];
        for pair in baseSigns[d+1][k] do
            g := cell.translate*pair[1]*inverse;
            if g in entry.restricted!.group then
                Add(signs,[entry.inverse*g*entry.basis,pair[2]]);
            fi;
        od;
        return signs;
    end;
    return rec(stabilizerEntries := stabilizerEntries, base := base, elementIndex := elementIndex,
        nativeIndex := nativeIndex, toBase := toBase, fromBase := fromBase, cellSigns := cellSigns);
end);

InstallGlobalFunction(SLnZ1pProjectiveResolution, function(rank,p)
    local B, C, G, R, m, stabilizerData, stabilizerEntries, one, top, length,
          elts, index, cells, lookup, prepare, degree, basisCell,
          canonical, chainTerm, normal, translate, liftInStabilizer, verticalLift, component,
          faces, faceMap, firstComponent,
          applyComponent, cache, boundaries, boundary, chainBoundary, validate,
          coinvariantCells, coinvariantBoundary, integralRows, integralComplex,
          homology, augmentation;
    if not IsInt(rank) or rank<2 then Error("Expected an integer n >= 2"); fi;
    if not IsInt(p) or not IsPrimeInt(p) then Error("Expected a prime p"); fi;

    C := SLnZ1pCycleLift(rank);
    B := BruhatTitsBuildingSL(rank,p);
    # A matrix of prime order l has a cyclotomic factor of degree l-1.
    # Thus l <= rank+1 for every prime dividing a finite stabilizer order.
    m := Product(Filtered([2..rank+1],IsPrimeInt));
    R := RingWithOne([1/m]);
    SetPerfectDualCoefficientDenominator(R,m);
    G := B!.group;
    SetPerfectDualSLnLocalizationPrime(G,p);
    SetIsFinite(G,false);
    stabilizerData := PerfectDualSLnStabilizerModels(B,C);
    stabilizerEntries := stabilizerData.stabilizerEntries;
    one := One(G);
    top := Length(stabilizerData.base);
    length := Length(B)+top;
    elts := [one];
    index := PerfectDualMatrixIndex(elts);
    cells := [];
    cache := [];
    boundaries := [];
    coinvariantCells := [];
    lookup := List(stabilizerEntries,row -> List(row,entry -> List([0..top],q -> [])));

    # Each entry represents Ind_H^G R_chi for finite H. Its character is
    # the vertical orientation character because the building action preserves types.
    # Avoid constructing the large higher-degree flag orbits for low-degree queries.
    prepare := function(n)
        local s, r, q, i, stabilizerResolution, H, signs, entry;
        if IsBound(cache[n+1]) then return; fi;
        cells[n+1] := [];
        for s in [Maximum(0,n-top)..Minimum(n,Length(B))] do
            q := n-s;
            for r in [1..Length(stabilizerEntries[s+1])] do
                stabilizerResolution := stabilizerEntries[s+1][r].resolution;
                for i in [1..stabilizerResolution!.dimension(q)] do
                    H := stabilizerResolution!.stabilizer(q,i);
                    SetIsFinite(H,true);
                    signs := stabilizerData.cellSigns(stabilizerEntries[s+1][r],q,i);
                    if not 1/Length(signs) in R then
                        Error("Cell stabilizer order is not a unit in Z[1/",m,"]");
                    fi;
                    entry := rec(s := s, r := r, q := q, i := i,
                        stabilizer := H, signs := signs, translates := NewDictionary(1,true),
                        trivialOrientation := ForAll(signs,t -> t[2]=1));
                    Add(cells[n+1],entry);
                    lookup[s+1][r][q+1][i] := Length(cells[n+1]);
                od;
            od;
        od;
        cache[n+1] := List(cells[n+1],c -> []);
        boundaries[n+1] := [];
        coinvariantCells[n+1] := Filtered([1..Length(cells[n+1])],
            j -> cells[n+1][j].trivialOrientation);
    end;
    degree := function(n)
        if not IsInt(n) or n<0 or n>length then return 0; fi;
        prepare(n);
        return Length(cells[n+1]);
    end;
    basisCell := function(n,k)
        if not IsInt(k) or k=0 or AbsInt(k)>degree(n) then
            Error("Cell index out of range");
        fi;
        return cells[n+1][AbsInt(k)];
    end;

    # A signed cell translate is determined up to right multiplication by
    # its finite stabilizer. Use the same representative for every such term.
    canonical := function(c,j)
        local hit, g, t, sign, h, candidate;
        hit := LookupDictionary(c.translates,j);
        if hit<>fail then return hit; fi;
        g := elts[j];
        t := g;
        sign := 1;
        for h in c.signs do
            candidate := g*h[1];
            if candidate<t then t := candidate; sign := h[2]; fi;
        od;
        hit := [index(t),sign];
        AddDictionary(c.translates,j,hit);
        return hit;
    end;
    chainTerm := function(orbit,eltIndex,coefficient)
        return rec(orbit := orbit, eltIndex := eltIndex, coefficient := coefficient);
    end;
    normal := function(n,word)
        local terms, t, pos, result, last;
        terms := [];
        for t in word do
            if not t.coefficient in R then Error("Coefficient outside Z[1/",m,"]"); fi;
            if t.coefficient<>0 then
                pos := canonical(basisCell(n,t.orbit),t.eltIndex);
                Add(terms,chainTerm(AbsInt(t.orbit),pos[1],t.coefficient*SignInt(t.orbit)*pos[2]));
            fi;
        od;
        SortBy(terms,t -> [t.orbit,t.eltIndex]);
        result := [];
        last := fail;
        for t in terms do
            if last<>fail and last.orbit=t.orbit and last.eltIndex=t.eltIndex then
                last.coefficient := last.coefficient+t.coefficient;
            else
                Add(result,t);
                last := t;
            fi;
        od;
        return Filtered(result,t -> t.coefficient<>0);
    end;
    translate := function(word,g,coefficient)
        return List(word,t -> chainTerm(t.orbit,index(g*elts[t.eltIndex]),coefficient*t.coefficient));
    end;

    # Solve separately on each left coset of each building stabilizer.
    # Restriction and conjugation leave the underlying well-rounded space
    # unchanged. Convert its oriented cells to the native filler and back.
    liftInStabilizer := function(s,q,r,bucket)
        local stabilizerEntry, t, c, g, original, input, output, word, cell;
        stabilizerEntry := stabilizerEntries[s+1][r];
        input := [];
        for t in bucket.terms do
            c := basisCell(s+q,t.orbit);
            g := stabilizerEntry.basis*bucket.inverse*elts[t.eltIndex]*stabilizerEntry.inverse;
            original := stabilizerData.toBase(stabilizerEntry,q,c.i);
            cell := stabilizerData.base!.restrictionCells[q+1][original.originalCell];
            Add(input,rec(iOrb := cell.originalCell,
                M := (g*original.translate*cell.translate)^-1, value := t.coefficient));
        od;
        output := C.lift(q,input);
        word := [];
        for t in output do
            original := stabilizerData.base!.fromOriginal(q+1,
                [[t.iOrb,stabilizerData.nativeIndex(t.M^-1)]]);
            cell := stabilizerData.fromBase(stabilizerEntry,q+1,original)[1];
            g := stabilizerEntry.resolution!.elts[cell[2]];
            Add(word,chainTerm(lookup[s+1][r][q+2][AbsInt(cell[1])],
                index(bucket.rep*g),t.value*SignInt(cell[1])));
        od;
        return word;
    end;
    verticalLift := function(s,q,rhs)
        local buckets, word, t, c, g, stabilizerEntry, bucket, r;
        if IsEmpty(rhs) then return []; fi;
        if q>=top then Error("Nonzero obstruction in the top vertical degree"); fi;
        buckets := List(stabilizerEntries[s+1],
            entry -> [rec(rep := one,inverse := one,terms := [])]);
        for t in rhs do
            c := basisCell(s+q,t.orbit);
            g := elts[t.eltIndex];
            stabilizerEntry := stabilizerEntries[s+1][c.r];
            bucket := First(buckets[c.r],b -> b.inverse*g in stabilizerEntry.group);
            if bucket=fail then
                bucket := rec(rep := g,inverse := g^-1,terms := []);
                Add(buckets[c.r],bucket);
            fi;
            Add(bucket.terms,t);
        od;
        word := [];
        for r in [1..Length(buckets)] do
            for bucket in buckets[r] do
                if not IsEmpty(bucket.terms) then Append(word,liftInStabilizer(s,q,r,bucket)); fi;
            od;
        od;
        return word;
    end;

    # When two stabilizer resolutions use the same integral chart, their comparison map
    # is the identity on the underlying well-rounded complex.
    faces := List([1..Length(B)],s -> List([1..B!.dimension(s)],r ->
        List(B!.boundary(s,r),function(t)
            local stabilizerEntry, g;
            stabilizerEntry := stabilizerEntries[s][AbsInt(t[1])];
            g := B!.elts[t[2]];
            return rec(r := AbsInt(t[1]), sign := SignInt(t[1]), matrix := g,
                compatible := stabilizerEntry.basis*g^-1=stabilizerEntries[s+1][r].basis);
        end)));
    faceMap := function(c,f)
        local origin, target, term;
        origin := stabilizerData.toBase(stabilizerEntries[c.s+1][c.r],c.q,c.i);
        target := stabilizerEntries[c.s][f.r];
        term := stabilizerData.fromBase(target,c.q,
            [[origin.originalCell,stabilizerData.elementIndex(origin.translate)]])[1];
        return chainTerm(lookup[c.s][f.r][c.q+1][AbsInt(term[1])],
            index(f.matrix*target.resolution!.elts[term[2]]),
            (-1)^c.q*f.sign*SignInt(term[1]));
    end;

    applyComponent := function(k,n,word)
        local result, t;
        result := [];
        for t in word do
            Append(result,translate(component(k,n,t.orbit),elts[t.eltIndex],t.coefficient));
        od;
        return normal(n-1,result);
    end;
    firstComponent := function(c,n,j)
        local boundaryFaces, direct, pending, word, rhs;
        boundaryFaces := faces[c.s][c.r];
        direct := List(Filtered(boundaryFaces,f -> f.compatible),f -> faceMap(c,f));
        pending := Filtered(boundaryFaces,f -> not f.compatible);
        if IsEmpty(pending) then return [direct,[]]; fi;
        if c.q=0 then
            word := List(pending,f ->
                chainTerm(lookup[c.s][f.r][1][1],index(f.matrix),f.sign));
        else
            rhs := Filtered(applyComponent(1,n-1,component(0,n,j)),
                t -> ForAny(pending,f -> f.r=basisCell(n-2,t.orbit).r));
            word := verticalLift(c.s-1,c.q-1,translate(rhs,one,-1));
        fi;
        return [direct,word];
    end;
    component := function(k,n,j)
        local c, stored, word, stabilizerResolution, t, rhs, i, h, averaged, maps;
        c := basisCell(n,j);
        if n=0 or k>c.s then return []; fi;
        prepare(n-1);
        if j<0 then return translate(component(k,n,-j),one,-1); fi;
        stored := cache[n+1][j];
        if IsBound(stored[k+1]) then return stored[k+1]; fi;

        if k=0 then
            word := [];
            if c.q>0 then
                stabilizerResolution := stabilizerEntries[c.s+1][c.r].resolution;
                for t in stabilizerResolution!.boundary(c.q,c.i) do
                    Add(word,chainTerm(lookup[c.s+1][c.r][c.q][AbsInt(t[1])],
                        index(stabilizerResolution!.elts[t[2]]),SignInt(t[1])));
                od;
            fi;
        else
            averaged := [];
            if k=1 then
                maps := firstComponent(c,n,j);
                averaged := maps[1];
                word := maps[2];
            else
                rhs := [];
                for i in [1..k] do
                    Append(rhs,applyComponent(i,n-1,component(k-i,n,j)));
                od;
                rhs := normal(n-2,translate(rhs,one,-1));
                word := verticalLift(c.s-k,c.q+k-2,rhs);
            fi;
            # Project the chosen lift onto the source stabilizer's character.
            for h in c.signs do
                Append(averaged,translate(word,h[1],h[2]/Length(c.signs)));
            od;
            word := averaged;
        fi;
        stored[k+1] := Immutable(normal(n-1,word));
        return stored[k+1];
    end;
    boundary := function(n,j)
        local c;
        c := basisCell(n,j);
        if n=0 then return []; fi;
        if j<0 then return translate(boundary(n,-j),one,-1); fi;
        if not IsBound(boundaries[n+1][j]) then
            boundaries[n+1][j] := Immutable(normal(n-1,
                Concatenation(List([0..c.s],k -> component(k,n,j)))));
        fi;
        return boundaries[n+1][j];
    end;
    augmentation := word -> Sum(normal(0,word),t -> t.coefficient);
    chainBoundary := function(n,word)
        local result, t;
        if n=0 then return augmentation(word); fi;
        result := [];
        for t in normal(n,word) do
            Append(result,translate(boundary(n,t.orbit),elts[t.eltIndex],t.coefficient));
        od;
        return normal(n-1,result);
    end;
    validate := function()
        local n, j, c, w, h, image, expected;
        for n in [1..length] do
            for j in [1..degree(n)] do
                c := basisCell(n,j);
                w := boundary(n,j);
                if n=1 then expected := 0; else expected := []; fi;
                if chainBoundary(n-1,w)<>expected then
                    Error("Boundary does not square to zero at ",[n,j]);
                fi;
                for h in GeneratorsOfGroup(c.stabilizer) do
                    image := First(c.signs,t -> t[1]=h);
                    if not IsEmpty(normal(n-1,Concatenation(translate(w,h,1),
                        translate(w,one,-image[2])))) then
                        Error("Boundary violates stabilizer equivariance at ",[n,j]);
                    fi;
                od;
            od;
        od;
        return true;
    end;

    # With trivial coefficients, orientation-reversing cells vanish as 2
    # is a unit. Clear denominators degreewise to use HAP's integral Smith
    # computation. This only multiplies the differential by units in R.
    coinvariantBoundary := function(n,k)
        local row, t, at;
        if n=0 then return []; fi;
        prepare(n);
        prepare(n-1);
        row := ListWithIdenticalEntries(Length(coinvariantCells[n]),0);
        for t in boundary(n,coinvariantCells[n+1][k]) do
            at := Position(coinvariantCells[n],t.orbit);
            if at<>fail then row[at] := row[at]+t.coefficient; fi;
        od;
        return row;
    end;
    integralRows := [];
    integralComplex := Objectify(HapChainComplex,rec(
        dimension := function(n)
            if n<0 or n>length then return 0; fi;
            prepare(n);
            return Length(coinvariantCells[n+1]);
        end,
        boundary := function(n,k)
            local rows, denominator;
            if n=0 then return [0]; fi;
            prepare(n);
            if not IsBound(integralRows[n]) then
                rows := List([1..Length(coinvariantCells[n+1])],j -> coinvariantBoundary(n,j));
                denominator := Lcm(Concatenation([1],List(Concatenation(rows),DenominatorRat)));
                integralRows[n] := List(rows,row -> denominator*row);
            fi;
            return ShallowCopy(integralRows[n][k]);
        end,
        properties := [["length",length],["characteristic",0],["type","chainComplex"],
                       ["connected",true]]));
    homology := function(n)
        if n<0 then Error("Expected a nonnegative homology degree"); fi;
        if integralComplex!.dimension(n)=0 then return []; fi;
        return Filtered(List(Homology(integralComplex,n),x -> PerfectDualPrimeToPart(x,m)),x -> x<>1);
    end;

    return Objectify(HapSLnZ1pProjectiveResolutionType,rec(
        rank := rank, prime := p, group := G, coefficientRing := R, elts := elts, homotopy := fail,
        elementIndex := function(g)
            if not g in G then Error("Expected an element of SL(n,Z[1/p])"); fi;
            return index(g);
        end,
        dimension := degree, normalForm := normal,
        boundary := boundary, component := component, chainBoundary := chainBoundary,
        stabilizer := function(n,k) return basisCell(n,k).stabilizer; end,
        action := function(n,k,j)
            local h;
            h := First(basisCell(n,k).signs,t -> t[1]=elts[j]);
            if h=fail then Error("Expected an element of the cell stabilizer"); fi;
            return h[2];
        end,
        bidegree := function(n,k) local c; c := basisCell(n,k); return [c.s,c.q]; end,
        coinvariantDimension := integralComplex!.dimension,
        coinvariantBoundary := coinvariantBoundary, homology := homology, validate := validate,
        building := B, stabilizerModels := List(stabilizerEntries,row -> List(row,t -> t.resolution)),
        properties := [["length",length],["characteristic",0],["coefficientRing",R],
                       ["type","resolution"]]));
end);

# Original one-argument entry point.
InstallGlobalFunction(SL3Z1pProjectiveResolution, p -> SLnZ1pProjectiveResolution(3,p));
