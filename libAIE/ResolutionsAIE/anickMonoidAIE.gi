#############################################################################
##
##  ResolutionAnickOfMonoid( M, n [, p] )
##
##  M : a finitely presented monoid (IsFpMonoid) for which Knuth-Bendix
##      terminates, or a confluent rewriting system for one
##      (KnuthBendixRewritingSystem(M) after MakeConfluent).
##  n : top degree.   p : optional, 0 (default) or a prime.
##
##  Returns the Anick resolution of the trivial left ZM-module Z (GF(p)M
##  for p > 0) as a HAP resolution: R!.dimension, R!.boundary (HAP words
##  [[+-i, g], ...] meaning sum +- R!.elts[g] * e_i, with M acting on the
##  left), R!.boundarySorted (triples [i, g, c]), R!.homotopy (a contracting
##  homotopy of the underlying abelian complex), R!.elts (elements of M,
##  R!.elts[1] = identity; the list grows as new elements are met, so it
##  also works for infinite M), R!.group = M.
##  TensorWithIntegers(R) then computes the homology of M.
##
##  Method.  A complete rewriting system for M gives one for the opposite
##  monoid M^op by reversing all words.  The Anick resolution of Z as a
##  RIGHT Z[M^op]-module (the construction of ResolutionAnick) is a
##  resolution of Z as a LEFT ZM-module, with c (x) g  <->  g . e_c, so no
##  inverses are needed.  Over M^op:
##    * tips = left sides of the (interreduced) rules, reversed;
##    * n-chains = paths of length n-1 from a letter in Ufnarovski's graph,
##      whose vertices are the letters and the proper suffixes of tips, with
##      an edge u -> v when uv contains exactly one tip, as a suffix that
##      starts inside u;  the segments of a chain are its vertices;
##    * d_1(x) = () (x) x - () (x) 1,
##      d_{n+1}(c.t) = c (x) t - h( d_n(c) . t ),
##      h(c (x) g) = (cs) (x) u - h( d(cs).u - c (x) g )  where s is the
##      shortest prefix of nf(g) such that (last segment of c).s ends in a
##      tip, and g = s u;  h(c (x) g) = 0 if there is no such prefix.
##  Letters that are themselves reducible (rules x -> w) are eliminated.
##
##  The ranks depend on the rewriting system and can grow exponentially;
##  for a pc group, ResolutionAnick (collection) is much smaller.
##
#############################################################################

InstallGlobalFunction(ResolutionAnickOfMonoid,
function(arg)
  local M, N, p, rws, FM, famF, famM, rules, red, letters, tips, IsFactor,
        Occurs, NFop, eltWords, eltKey, eltsM, Idx, mtab, Mult,
        verts, vKey, VIdx, edges, u, t, i, v, x, ok, nch, parent, vert, child,
        n, c, nk, Key, Unkey, Norm, RMul, Ext, memo, d, H, HVec, X, Hv, acc,
        ToWord, boundary, boundarySorted, homotopy, wordRec, sortedRec, segElt;

  M := arg[1]; N := arg[2];
  if Length(arg) > 2 then p := arg[3]; else p := 0; fi;
  if p <> 0 and not IsPrimeInt(p) then Error("p must be 0 or a prime"); fi;

  ## ---- the complete rewriting system -------------------------------------
  if IsFpMonoid(M) then
    rws := KnuthBendixRewritingSystem(M);
    MakeConfluent(rws);
  else
    rws := M;
    M := MonoidOfRewritingSystem(rws);
  fi;
  FM := FreeMonoidOfRewritingSystem(rws);
  famF := FamilyObj(One(FM));
  famM := FamilyObj(One(M));
  rules := List(Rules(rws), r -> [LetterRepAssocWord(r[1]), LetterRepAssocWord(r[2])]);
  red := Set(Filtered(rules, r -> Length(r[1]) = 1), r -> r[1][1]);   # reducible letters
  letters := Difference([1..Length(GeneratorsOfMonoid(FM))], red);

  IsFactor := function(a, b)       # is the list a a contiguous factor of b ?
    local i;
    for i in [1..Length(b) - Length(a) + 1] do
      if b{[i..i + Length(a) - 1]} = a then return true; fi;
    od;
    return false;
  end;
  tips := Set(Filtered(rules, r -> Length(r[1]) > 1 and
                       ForAll(r[1], y -> not y in red)), r -> Reversed(r[1]));
  tips := Filtered(tips, t -> not ForAny(tips, s -> s <> t and IsFactor(s, t)));

  ## occurrences of tips in a word, as [start, tip]
  Occurs := function(w)
    local out, t, i;
    out := [];
    for t in tips do
      for i in [1..Length(w) - Length(t) + 1] do
        if w{[i..i + Length(t) - 1]} = t then Add(out, [i, t]); fi;
      od;
    od;
    return out;
  end;

  ## normal forms in M^op
  NFop := w -> Reversed(LetterRepAssocWord(
                 ReducedForm(rws, AssocWordByLetterRep(famF, Reversed(w)))));

  ## ---- elements (indexed by their normal forms in M^op) ------------------
  eltWords := [[]]; eltKey := rec(); eltKey.(String([])) := 1;
  eltsM := [One(M)];
  Idx := function(w)                         # w a normal form in M^op
    local s;
    s := String(w);
    if not IsBound(eltKey.(s)) then
      Add(eltWords, w);
      eltKey.(s) := Length(eltWords);
      Add(eltsM, ElementOfFpMonoid(famM, AssocWordByLetterRep(famF, Reversed(w))));
    fi;
    return eltKey.(s);
  end;
  mtab := [];
  Mult := function(a, b)                     # index of elts[a] *_{op} elts[b]
    if not IsBound(mtab[a]) then mtab[a] := []; fi;
    if not IsBound(mtab[a][b]) then
      mtab[a][b] := Idx(NFop(Concatenation(eltWords[a], eltWords[b])));
    fi;
    return mtab[a][b];
  end;

  ## ---- Ufnarovski's graph -------------------------------------------------
  verts := Set(Concatenation(List(letters, y -> [y]),
             Concatenation(List(tips, t -> List([2..Length(t)], i -> t{[i..Length(t)]})))));
  vKey := rec();
  for i in [1..Length(verts)] do vKey.(String(verts[i])) := i; od;
  VIdx := function(w) local s; s := String(w);
    if IsBound(vKey.(s)) then return vKey.(s); fi; return fail; end;
  edges := List(verts, u -> []);
  for i in [1..Length(verts)] do
    u := verts[i];
    for t in tips do
      for x in [1..Length(u)] do           # the tip t starts at position x of u
        if Length(t) > Length(u) - x + 1 and t{[1..Length(u) - x + 1]} = u{[x..Length(u)]} then
          v := t{[Length(u) - x + 2..Length(t)]};
          ok := Occurs(Concatenation(u, v));
          if Length(ok) = 1 and VIdx(v) <> fail then AddSet(edges[i], VIdx(v)); fi;
        fi;
      od;
    od;
  od;

  ## ---- chains, degrees 0..N+1, as a tree ---------------------------------
  nch := [1]; parent := [[0]]; vert := [[0]]; child := [];
  for n in [0..N] do
    child[n+1] := List([1..nch[n+1]], c -> []);
    parent[n+2] := []; vert[n+2] := [];
    for c in [1..nch[n+1]] do
      if n = 0 then nk := List(letters, y -> VIdx([y]));
      else nk := edges[vert[n+1][c]]; fi;
      for v in nk do
        Add(parent[n+2], c); Add(vert[n+2], v);
        child[n+1][c][v] := Length(parent[n+2]);
      od;
    od;
    nch[n+2] := Length(parent[n+2]);
  od;
  segElt := [];
  for n in [1..N+1] do
    segElt[n+1] := List([1..nch[n+1]], c -> Idx(NFop(verts[vert[n+1][c]])));
  od;

  ## ---- sparse vectors in P_n: sorted lists of [key, coeff] ---------------
  ## key = (g-1)*nch[n+1] + c  for c (x) g  with c an n-chain
  Key := function(n, c, g) return (g - 1) * nch[n+1] + c; end;
  Unkey := function(n, k) return [(k - 1) mod nch[n+1] + 1, QuoInt(k - 1, nch[n+1]) + 1]; end;
  Norm := function(acc)
    local out, i, s, key;
    Sort(acc, function(a, b) return a[1] < b[1]; end);
    out := []; i := 1;
    while i <= Length(acc) do
      key := acc[i][1]; s := 0;
      while i <= Length(acc) and acc[i][1] = key do s := s + acc[i][2]; i := i + 1; od;
      if p > 0 then s := s mod p; fi;
      if s <> 0 then Add(out, [key, s]); fi;
    od;
    return out;
  end;
  RMul := function(n, v, u)       # v in P_n, times u on the right (over M^op)
    return Norm(List(v, y -> [Key(n, Unkey(n, y[1])[1], Mult(Unkey(n, y[1])[2], u)), y[2]]));
  end;

  ## does c (x) g (c an n-chain) extend?  -> [child chain, u] or fail
  Ext := function(n, c, g)
    local w, ul, k, xw;
    if g = 1 then return fail; fi;
    w := eltWords[g];
    if n = 0 then
      return [child[1][1][VIdx([w[1]])], Idx(w{[2..Length(w)]})];
    fi;
    ul := verts[vert[n+1][c]];
    for k in [1..Length(w)] do
      xw := Concatenation(ul, w{[1..k]});
      if ForAny(tips, t -> Length(t) <= Length(xw) and
                xw{[Length(xw) - Length(t) + 1..Length(xw)]} = t) then
        v := VIdx(w{[1..k]});
        if v = fail or not IsBound(child[n+1][c][v]) then
          Error("ResolutionAnickOfMonoid: chain extension not found");
        fi;
        return [child[n+1][c][v], Idx(w{[k+1..Length(w)]})];
      fi;
    od;
    return fail;
  end;

  ## ---- contracting homotopy and differentials ----------------------------
  memo := List([0..N], i -> NewDictionary(1, true));
  d := [];
  H := function(n, key)
    local cg, ex, D, pos, res, y, hy, val;
    val := LookupDictionary(memo[n+1], key);
    if val <> fail then
      if val = "busy" then Error("homotopy does not terminate"); fi;
      return val;
    fi;
    cg := Unkey(n, key);
    ex := Ext(n, cg[1], cg[2]);
    if ex = fail then AddDictionary(memo[n+1], key, []); return []; fi;
    AddDictionary(memo[n+1], key, "busy");
    D := RMul(n, d[n+1][ex[1]], ex[2]);
    pos := PositionProperty(D, y -> y[1] = key);
    if pos = fail or D[pos][2] <> 1 then Error("leading coefficient is not 1"); fi;
    Remove(D, pos);
    res := [[Key(n+1, ex[1], ex[2]), 1]];
    for y in D do
      for hy in H(n, y[1]) do Add(res, [hy[1], -y[2]*hy[2]]); od;
    od;
    res := Norm(res);
    AddDictionary(memo[n+1], key, res);
    return res;
  end;
  HVec := function(n, v)
    local acc, y, hy;
    acc := [];
    for y in v do for hy in H(n, y[1]) do Add(acc, [hy[1], y[2]*hy[2]]); od; od;
    return Norm(acc);
  end;

  for n in [1..N+1] do
    d[n] := [];
    for c in [1..nch[n+1]] do
      t := segElt[n+1][c];
      if n = 1 then
        d[n][c] := Norm([[Key(0, 1, t), 1], [Key(0, 1, 1), -1]]);
      else
        X := RMul(n-2, d[n-1][parent[n+1][c]], t);
        Hv := HVec(n-2, X);
        acc := [[Key(n-1, parent[n+1][c], t), 1]];
        for x in Hv do Add(acc, [x[1], -x[2]]); od;
        d[n][c] := Norm(acc);
      fi;
    od;
  od;

  ## ---- HAP interface: c (x) g  <->  elts[g] . e_c  (left action of M) ----
  ToWord := function(n, v)                  # v in P_n
    local word, y, cg, i;
    word := [];
    for y in v do
      cg := Unkey(n, y[1]);
      for i in [1..AbsInt(y[2])] do Add(word, [SignInt(y[2])*cg[1], cg[2]]); od;
    od;
    return word;
  end;
  wordRec := List([1..N], n -> []);
  boundary := function(n, j)
    if n = 0 then return []; fi;
    if j < 0 then return NegateWord(boundary(n, -j)); fi;
    if not IsBound(wordRec[n][j]) then wordRec[n][j] := ToWord(n-1, d[n][j]); fi;
    return wordRec[n][j];
  end;
  sortedRec := List([1..N], n -> []);
  boundarySorted := function(n, j)
    if n = 0 then return []; fi;
    if j < 0 then return List(boundarySorted(n, -j), y -> [y[1], y[2], -y[3]]); fi;
    if not IsBound(sortedRec[n][j]) then
      sortedRec[n][j] := SortedList(List(d[n][j], y -> Concatenation(Unkey(n-1, y[1]), [y[2]])));
    fi;
    return sortedRec[n][j];
  end;
  homotopy := function(n, y)                 # image of elts[y[2]] . e_{y[1]}
    local h;
    h := ToWord(n+1, H(n, Key(n, AbsInt(y[1]), y[2])));
    if y[1] < 0 then return NegateWord(h); fi;
    return h;
  end;

  return Objectify(HapResolution, rec(
    dimension := function(k) if k < 0 or k > N then return 0; fi; return nch[k+1]; end,
    boundary := boundary,
    boundarySorted := boundarySorted,
    homotopy := homotopy,
    elts := eltsM,
    group := M,
    rewritingSystem := rws,
    properties := [["length", N], ["reduced", true],
                   ["type", "resolution"], ["characteristic", p]]));
end);
