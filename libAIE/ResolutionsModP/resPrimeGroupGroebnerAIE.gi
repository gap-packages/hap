#############################################################################
##
##  HAP_GroebnerBoundaries(G, eltsG, prime, n)
##
##  Used by ResolutionPrimePowerGroup(G, n : engine := "groebner").
##  Builds a minimal resolution of F_p over F_pG up to degree n with David
##  Green and Simon King's C library modular_resolution (GPL v2 or later),
##  through the program hap_resdriver built by "make groebner".
##
##  Returns a list B with B[k], for k = 1..n, the boundaries of the
##  generators of R_k as compressed GF(prime) vectors of length
##  |G|*Dimension(k-1), in blocks of |G| ordered by eltsG (identity first),
##  as left F_pG-modules: entry (j-1)*|G|+h is the coefficient of eltsG[h].e_j.
##  Returns fail if the programs are not available or fail.
##
##  Conventions.  Their modules are right modules, presented on the arrows
##  x_i - 1 for a minimal generating set x_i, with the "nontip" basis of
##  F_pG.  Row k of the matrix in <stem>.bch writes nontip k in the basis of
##  group elements (the order of eltsG, as given in <stem>.reg).  A right
##  boundary d(e_i) = sum_j e_j a_ij becomes the left boundary
##  sum_j iota(a_ij) e_j, with iota(g) = g^-1.
#############################################################################
InstallGlobalFunction(HAP_GroebnerBoundaries,
function(G, eltsG, prime, n)
local bin, prog, setup1, setup2, dir, one, N, gens, invpos, s, x, j,
      Run, ReadMatrix, out, ranks, bw, B, k, r, rows, M, i, v;

  ##  Where the programs are: HAP_GROEBNER_BIN if bound, else gk/install/bin.
  if IsBoundGlobal("HAP_GROEBNER_BIN") then
    bin := [Directory(ValueGlobal("HAP_GROEBNER_BIN"))];
  else
    bin := DirectoriesPackageLibrary("hap", "gk/install/bin");
  fi;
  prog := Filename(bin, "hap_resdriver");
  setup1 := Filename(bin, "makeNontips");
  setup2 := Filename(bin, "makeActionMatrices");
  if fail in [prog, setup1, setup2] then
    Info(InfoWarning, 1, "engine \"groebner\": the C programs are not ",
         "built (run \"make groebner\" in the hap folder)");
    return fail;
  fi;

  dir := DirectoryTemporary();
  one := One(GF(prime));
  N := Length(eltsG);

  Run := function(p, args)
    local str, res;
    str := "";
    res := Process(dir, p, InputTextNone(), OutputTextString(str, true), args);
    if res <> 0 then return fail; fi;
    return str;
  end;

  ##  A MeatAxe matrix as a list of compressed vectors, via "print".
  ReadMatrix := function(file)
    local str, lines, hd, z, res, line, w, t, v;
    str := Run(prog, ["print", file]);
    if str = fail then return fail; fi;
    lines := SplitString(str, "\n");
    hd := List(SplitString(lines[1], " "), Int);
    z := ListWithIdenticalEntries(hd[2], Zero(one));
    ConvertToVectorRep(z, prime);
    res := [];
    for line in lines{[2..hd[1]+1]} do
      w := List(SplitString(line, " "), Int);
      v := ShallowCopy(z);
      for t in [1..w[1]] do v[w[2*t]] := w[2*t+1] * one; od;
      Add(res, v);
    od;
    if Length(res) > 0 then ConvertToMatrixRep(res, prime); fi;
    return res;
  end;

  ##  The group: right-regular permutations of a minimal generating set.
  gens := MinimalGeneratingSet(G);
  s := Concatenation(String(N), " ", String(Length(gens)), "\n");
  for x in gens do
    for j in [1..N] do
      Append(s, String(Position(eltsG, eltsG[j] * x)));
      Append(s, "\n");
    od;
  od;
  PrintTo(Filename(dir, "G.txt"), s);
  if Run(prog, ["reg", "G.txt", "G.reg"]) = fail
     or Run(setup1, ["-L", ".", "-O", "RLL", String(prime), "G"]) = fail
     or Run(setup2, ["-L", ".", "G"]) = fail then
    Info(InfoWarning, 1, "engine \"groebner\": group setup failed");
    return fail;
  fi;

  ##  The resolution.
  out := Run(prog, ["res", "R", "G", String(n)]);
  if out = fail then
    Info(InfoWarning, 1, "engine \"groebner\": the resolution failed");
    return fail;
  fi;
  ranks := List(SplitString(out, "\n"), l -> Int(SplitString(l, " ")[2]));

  ##  Change of basis, and the inversion g -> g^-1 on coordinates.
  bw := ReadMatrix("G.bch"){[1..N]};
  ConvertToMatrixRep(bw, prime);
  invpos := List(eltsG, g -> Position(eltsG, g^-1));

  B := [];
  for k in [1..n] do
    if k = 1 then r := 1; else r := ranks[k-1]; fi;
    M := ReadMatrix(Filename(dir, Concatenation("Rd",
            String(QuoInt(k, 10)), String(k mod 10), ".bin")));
    if M = fail or Length(M) <> r * ranks[k] then return fail; fi;
    M := M * bw;
    rows := List(M, w -> w{invpos});
    B[k] := [];
    for i in [1..ranks[k]] do
      v := Concatenation(rows{[(i-1)*r+1..i*r]});
      ConvertToVectorRep(v, prime);
      Add(B[k], v);
    od;
  od;
  return B;
end);
