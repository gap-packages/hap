#############################################################################
##
##  HAPPRIME - rings.gi
##  Functions, Operations and Methods for dealing with cohomology rings
##  Paul Smith
##
##  Copyright (C)  2007-2008
##  Paul Smith
##  National University of Ireland Galway
##
##  This file is part of HAPprime. 
## 
##  HAPprime is free software; you can redistribute it and/or modify
##  it under the terms of the GNU General Public License as published by
##  the Free Software Foundation; either version 2 of the License, or
##  (at your option) any later version.
## 
##  HAPprime is distributed in the hope that it will be useful,
##  but WITHOUT ANY WARRANTY; without even the implied warranty of
##  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
##  GNU General Public License for more details.
## 
##  You should have received a copy of the GNU General Public License
##  along with this program.  If not, see <https://www.gnu.org/licenses/>.
## 
##
#############################################################################


#####################################################################
##  <#GAPDoc Label="PresentationOfGradedStructureConstantAlgebra_DTmanRings_Other">
##  <ManSection>
##  <Attr Name="PresentationOfGradedStructureConstantAlgebra" Arg="A"/>
##
##  <Returns>
##    <K>GradedAlgebraPresentation</K>
##  </Returns>
##  <Description>
##  Returns a ring presentation for the graded algebra <A>A</A>.
##  The ring <A>A</A> must be a structure constant algebra with embedded
##  degrees, such as is returned by 
##  <Ref Func="ModPCohomologyRing" BookName="HAP"/>.
##  The generators of the <K>GradedAlgebraPresentation</K> (as returned by
##  <Ref Func="IndeterminatesOfGradedAlgebraPresentation"/> are in
##  one-to-one correspondence with the generators of <A>A</A> as returned by
##  <Ref Func="ModPRingGenerators" BookName="HAP"/> (ignoring the first 
##  generator, which is in degree zero).
##  </Description>
##  </ManSection>
##  <#/GAPDoc>
#####################################################################
InstallMethod(PresentationOfGradedStructureConstantAlgebra,
  [IsAlgebra],
  function(A)
    local field, zero, one, basis, dim, 
    degrees, maxdegree, degreesize, degreeindex, degreeindices,
    gens, elm, polyring, indets, i,
    newbasis, order, orderfunc, leading_monomials, relations, 
    d, done_xy, degree_xy, x, y, xy, prod,
    NS, coeffs, rels, r,
    ElmDegree;
  
#################################################
##Added by Graham Ellis
if not "degree" in NamesOfComponents(A)  then
Print("This function only applies to commutative graded algebras\n");
return fail;
fi;

if not IsCommutative(A) then 
Print("This function only applies to commutative graded algebras\n");
return fail;
fi;
##
#################################################
    # What is the field?
    field := LeftActingDomain(A);
    zero := Zero(field);
    one := One(field);
  
    # Get the basis for the vector space
    basis := Basis(A);
    dim := Size(basis);

    # Make a list of the degrees of the elements
    # This is evil - degree should not be accessed as a direct member of A
    # Check that degree can be accessed
    if not IsFunction(A!.degree) then
      Error("the algebra <A> must have an A!.degree() function");
    fi;
    # And create a nicer function to access the degree  
    ElmDegree := function(A, e)
      return A!.degree(e);
    end;
    # What's the largest degree?
    degrees := List([1..dim], i->ElmDegree(A, basis[i]));
    maxdegree := Maximum(degrees);
    # We want to index the basis elements of each degree separately, i.e.
    # the first element of degree n, the second element of degree n and so on
    # Make a list mapping total basis number to number in that degree
    # How many elements of each degree are there in degree n-1? (These are the 
    # Betti numbers)
    degreesize := ListWithIdenticalEntries(maxdegree+1, 0);
    degreeindex := ShallowCopy(degrees);
    for i in [1..dim] do
      d := ElmDegree(A, basis[i]);
      degreesize[d+1] := degreesize[d+1] + 1;
      degreeindex[i] := degreesize[d+1];
    od;
    degreeindices := List([1..maxdegree+1], i->[]);
    for i in [1..dim] do
      Add(degreeindices[ElmDegree(A, basis[i])+1], i);
    od;

    # And get the generators
    gens := ShallowCopy(ModPRingGenerators(A));
    # Remove the first of these, which will be in degree zero
    elm := Remove(gens, 1);
    if ElmDegree(A, elm) <> 0 then
      Error("the degree of the first generator returned by ModPRingGenerators() is not zero");
    fi;
  
    # Create the polynomial ring
    polyring := PolynomialRing(field, Length(gens));
    indets := IndeterminatesOfPolynomialRing(polyring);

    # Convert the generators list into triplets of
    # [degree, indet, algebra element]
    for i in [1..Length(gens)] do
      gens[i] := [ElmDegree(A, gens[i]), indets[i], gens[i]];
    od; 

    # Our new basis is going to be built up solely of our basis elements
    # Start with the basis elements of order 1
    newbasis := [];
    for i in gens do
      if i[1] = 1 then
        Add(newbasis, i);
      fi;
    od;
  
    # We want to make relations in each degree in turn using our basis elements
    order := MonomialLexOrdering();
    orderfunc := MonomialComparisonFunction(order);
    leading_monomials := [];
    relations := [];
    for d in [2..maxdegree] do
      done_xy := [];   # Products that have already been considered
      degree_xy := []; # Products in this degree to do linear algebra on later
      for x in newbasis do   # Step through all of our basis elements
        for y in gens do  # And consider multiplying by each generator
          # We only want multiples which give us the current degree
          if x[1] + y[1] = d then  

            # Multiply the indeterminates
            xy := x[2]*y[2];
            # Have we already considered this one?
            if not xy in done_xy then
              Add(done_xy, xy);
              # Is this one a multiple of something we've already considered?
              if not IsZero(PolynomialReducedRemainder(xy, leading_monomials, order)) then
                # OK - it seems to be original. What is the product according 
                # to the algebra?

                prod := x[3]*y[3];
                if IsZero(prod) then
                  # The product is zero. This is immediately one of our relations
                  Add(relations, xy);
                  Add(leading_monomials, xy);
                else
                  # Otherwise remember this for a little later, as it
                  # might form part of our basis for this degree

                  # What is the product in terms of coefficients of our basis elements?
                  coeffs := Coefficients(basis, prod);
                  # This will only be made up of basis elements of this degree, so
                  # ignore everything else
                  coeffs := coeffs{degreeindices[d+1]};

                  # Remember useful information for later
                  Add(degree_xy, [xy, coeffs, prod]); 
                fi;
              fi;
            fi; 
          fi;
        od; # for y
      od; # for x
    
      if not IsEmpty(degree_xy) then
        # Sort the degree_xy list into decreasing order of leading monomial
        # This will guarantee that when I take my TriangulizedNullspace, each 
        # relation will have a different leading monomial
      Sort(degree_xy, function(u, v) return u[1] > v[1]; end);

      # See whether any combinations of our products in this degree
      # can be combined to make zero
      NS := TriangulizedNullspaceMat(List(degree_xy, x->x[2]));
      # What are these in terms of relations?
      rels := List(NS, ns->Sum([1..Size(degree_xy)], i->ns[i]*degree_xy[i][1]));
      for r in rels do
        Add(relations, r);
        Add(leading_monomials, LeadingMonomialOfPolynomial(r, order));
      od;

      # Any of my entries in degree_xy that have led to a relation are
      # clearly not independent, and can be ignored. The other ones
      # will form a (possibly partial) basis for this degree, so remember 
      # them in my new basis
      for elm in degree_xy do
        if not elm[1] in leading_monomials then
          # newbasis is triplets of
          # [degree, indet, algebra element]
          Add(newbasis, [d, elm[1], elm[3]]);
        fi;
      od;
    fi;

    # The rest of the basis for this degree cannot come from products of 
    # current elements, so must come (by definition) from the generators
    # in this degree. Add these to our basis as well.
    Append(newbasis, Filtered(gens, i->i[1] = d));

  od; # for d

  # Sort the relations to make them pretty
  Sort(relations);
  # And get the degrees of the generators
  degrees := List(gens, i->i[1]);

  return GradedAlgebraPresentation(polyring, relations, degrees);
end
); 
#####################################################################

  
#####################################################################
##  <#GAPDoc Label="Mod2CohomologyRingPresentation_manRings">
##  <ManSection>
##  <Attr Name="Mod2CohomologyRingPresentation" Arg="G" Label="for group"/>
##  <Oper Name="Mod2CohomologyRingPresentation" Arg="G, n" Label="for group and degree"/>
##  <Oper Name="Mod2CohomologyRingPresentation" Arg="R" Label="for resolution"/>
##  <Oper Name="Mod2CohomologyRingPresentation" Arg="A" Label="for algebra"/>
##
##  <Returns>
##    <K>GradedAlgebraPresentation</K>
##  </Returns>
##  <Description>
##  Calculates and returns a cohomology ring presentation for the
##  group <M>G</M>. See 
##  <Ref Chap="Presentations of graded algebras" BookName="HAPprime Datatypes"/>
##  in the datatypes reference manual for details of the 
##  <K>GradedAlgebraPresentation</K> type.
##  <P/>
##  If the only argument is a <M>p</M>-group <A>G</A> then this function 
##  computes and returns the provably-correct cohomology ring presentation. This 
##  version first computes the Lyndon-Hochschild-Serre Spectral Sequence until 
##  convergence to find the additive structure of the cohomology ring, and then 
##  computes the cohomology ring up to and including the maximum necessary 
##  generator or relation, using the <C>(G, n)</C> method described below.
##  For certain groups, the cohomology ring is returned without computation:
##  the known mod-&p; cohomology ring presentation 
##  for cyclic groups is returned without calculation, and for 
##  groups which can be expressed as a direct product, the cohomology ring
##  is computed as a tensor product of its direct factors (thus the 
##  cohomology ring of all Abelian groups are also returned with minimal
##  computation.)
##  <P/> 
##  When given a <M>p</M>-group <A>G</A> and integer <A>n</A>, this function 
##  computes the presentation modulo all elements of degree greater <A>n</A>.
##  Alternatively, a minimal resolution <A>R</A> (with <A>n</A> terms) can be 
##  input, or a structure constant algebra <A>A</A> with embedded degrees
##  (from <Ref Func="ModPCohomologyRing" BookName="HAP"/>).
##  <P/>
##  See Section <Ref Sect="ExPresentation"/> and <Ref Sect="ExPresentationLHS"/>
##  for examples and more description. See also 
##  <Ref Func="LHSSpectralSequence" BookName="HAPprime Datatypes"/> for
##  details of options that can be used to guide the spectral sequence
##  computation.
##  </Description>
##  </ManSection>
##  <#/GAPDoc>
#####################################################################
InstallMethod(Mod2CohomologyRingPresentation,
  "for group",
  [IsGroup],
  function(G)
    local A, P, n;
    
####
#### Added by Graham Ellis (22/12/2008)
    if SSortedList(Factors(Order(G)))<>[2] then 
    Print("This function is currently implemented only for 2-groups.\n");
    return fail;
    fi;
####
####

    # See if there is an easy answer
    A := HAPPRIME_CohomologyRingWithoutResolution(G);
    if A <> fail then
      return A;
    fi;

    A := LHSSpectralSequenceLastSheet(G);
    if A = fail then 
      return fail;
    fi;
    n := MaximumDegreeForPresentation(A);
    P := Mod2CohomologyRingPresentation(G, n);
    
    # Sanity check: make sure that the Poincare series is the same
    if HilbertPoincareSeries(A) <> HilbertPoincareSeries(P) then
      Error("Panic: Poincare series of the last sheet of the LHS is not the same as that of the cohomology ring");
    fi;
    
    return P;
  end
);
#####################################################################
InstallMethod(Mod2CohomologyRingPresentation,
  "for group and degree",
  [IsGroup, IsPosInt],
  function(G, n)

####
#### Added by Graham Ellis (22/12/2008)
    if SSortedList(Factors(Order(G)))<>[2] then
    Print("This function is currently implemented only for 2-groups.\n");
    return fail;
    fi;
####
####

    return PresentationOfGradedStructureConstantAlgebra(ModPCohomologyRing(G, n));
  end
);
#####################################################################
InstallMethod(Mod2CohomologyRingPresentation,
  "for resolution",
  [IsHapResolution],
  function(R)
####
#### Added by Graham Ellis (22/12/2008)
    if SSortedList(Factors(Order(GroupOfResolution(R))))<>[2] then
    Print("This function is currently implemented only for 2-groups.\n");
    return fail;
    fi;
####
####

    return PresentationOfGradedStructureConstantAlgebra(ModPCohomologyRing(R));
  end
);
#####################################################################
InstallMethod(Mod2CohomologyRingPresentation,
  "for algebra",
  [IsAlgebra],
  function(A)
####
#### Added by Graham Ellis (22/12/2008)
    if Characteristic(LeftActingDomain(A))<>2 then
    Print("This function is currently implemented only for 2-groups.\n");
    return fail;
    fi;
####
####

    return PresentationOfGradedStructureConstantAlgebra(A);
  end
);
#####################################################################

#####################################################################
##  <#GAPDoc Label="LHSSpectralSequence_DTmanGradedAlgebra_Func">
##  <ManSection>
##  <Oper Name="LHSSpectralSequence" Arg="G [, N], n"/>
##  <Oper Name="LHSSpectralSequenceLastSheet" Arg="G [, N]"/>
##
##  <Returns>
##    <K>GradedAlgebraPresentation</K> or list
##  </Returns>
##  <Description>
##  Computes the Lyndon-Hochschild-Serre spectral sequence for the group 
##  extension <M>N \to G \to G/N</M>. 
##  If a normal subgroup <A>N</A> is not provided, then the largest central 
##  subgroup of <M>G</M> is used, or (if the order of the centre is larger
##  than <M>\sqrt{|G|}</M>) then the
##  central subgroup that leads to the smallest initial sheet size is chosen.
##  <P/>
##  The function <Ref Oper="LHSSpectralSequence"/> returns the first <A>n</A> 
##  sheets of the spectral sequence, or all of the sequence up to convergence,
##  if that occurs before the <M>(n+1)</M>th sheet. The Lyndon-Hochschild-Serre
##  spectral sequence starts at the <M>E_2</M> sheet, so the first element in
##  returned list will always be empty. If <A>n</A> is set to 
##  <K>infinity</K> then the length of the returned list equals the number of 
##  sheets for convergence, and the last sheet in the list is the limiting 
##  sheet.
##  <P/>
##  The function <Ref Oper="LHSSpectralSequenceLastSheet"/> returns only the 
##  limiting sheet of the spectral sequence. This ring is
##  an associated graded algebra of the mod-<M>p</M> cohomology ring of <M>G</M>,
##  with the same additive structure while not necessarily being isomorphic to 
##  it.
##  <P/>
##  There are four options <Ref Chap="Options Stack" BookName="ref"/> which can 
##  be used to guide this algorithm:
##  <List>
##    <Item><C>InitialLHSBicomplexSize</C> can be used to specify the
##      initial size of the bicomplex (the default is 5). If, in the process of 
##      computing the spectral sequence, this is found to be too small then the 
##      algorithm restarts with a larger value. Specifying a larger initial
##      value in these cases can save time.</Item>
##    <Item><C>LargerLHSBicomplexBreak</C> if set to <K>true</K> will 
##      force the calculation to enter a break loop before restarting with a 
##      larger bicomplex, should the bicomplex be found to be too small. The user
##      user is prompted to type <C>return;</C> before continuing. The default
##      behaviour is <K>false</K>, i.e. no prompt.</Item>
##    <Item><C>LargerLHSBicomplexFail</C> if set to <K>true</K> will 
##      return <K>fail</K> should the bicomplex be found to be too small. The 
##      default behaviour is <K>false</K>, i.e. to either restart or prompt,
##      depending on the setting of the previous option.</Item>
##    <Item><C>NoInductiveProof</C> if set to <K>true</K> will not check that 
##      the cohomology rings for <M>N</M> and <M>G/N</M> are correct. Instead,
##      it will compute the cohomology rings only up to the degree needed for
##      the bicomplex size (5 by default, or specified by the 
##      <C>InitialLHSBicomplexSize</C> option).</Item>
##  </List>
##  </Description>
##  </ManSection>
##  <#/GAPDoc>
#####################################################################
InstallOtherMethod(LHSSpectralSequence,
  "method without subgroup",
  [IsGroup, IsPosInt],
  function(G, n)
    local N;
####
#### Added by Graham Ellis (22/12/2008)
    if SSortedList(Factors(Order(G)))<>[2] then
    Print("This function is currently implemented only for 2-groups.\n");
    return fail;
    fi;
####
####

 N := PCentre(G);
    N:=Filtered(GeneratorsOfGroup(N),x->Order(x)>1);
    N:=Group(N[1]);
    # If the centre is larger than sqrt(order(G)) then we might be able
    # to find a better split
#    if Order(N)*Order(N) > Order(G) then 
    # TODO: Small subgroups of the centre don't seem to work. Work out why
    # For the moment, only do this if N = G (in which case we shouldn't be
    # using the LHS for the cohomology anyway, since the answer is separable
#Graham    if N = G then
#Graham      N := BestCentralSubgroupForResolutionFiniteExtension(G);
#Graham    fi;
    return LHSSpectralSequence(G, N, n);
  end
);
#####################################################################
InstallMethod(LHSSpectralSequence,
  "method for group and normal subgroup",
  [IsGroup, IsGroup, IsPosInt],
  function(G, N, n)

####
#### Added by Graham Ellis (22/12/2008)
    if SSortedList(Factors(Order(G)))<>[2] then
    Print("This function is currently implemented only for 2-groups.\n");
    return fail;
    fi;
####
####

    return HAPPRIME_LHSSpectralSequence(G, N, n);
  end
);
#####################################################################
InstallOtherMethod(LHSSpectralSequence,
  "method without subgroup",
  [IsGroup, IsInfinity],
  function(G, n)
    local N;

####
#### Added by Graham Ellis (22/12/2008)
    if SSortedList(Factors(Order(G)))<>[2] then
    Print("This function is currently implemented only for 2-groups.\n");
    return fail;
    fi;
####
####
    N := PCentre(G);
    N:=Filtered(GeneratorsOfGroup(N),x->Order(x)>1);
    N:=Group(N[1]); 
    # If the centre is larger than sqrt(order(G)) then we might be able
    # to find a better split
#    if Order(N)*Order(N) > Order(G) then 
    # TODO: Small subgroups of the centre don't seem to work. Work out why
    # For the moment, only do this if N = G (in which case we shouldn't be
    # using the LHS for the cohomology anyway, since the answer is separable
#Graham    if N = G then
#Graham      N := BestCentralSubgroupForResolutionFiniteExtension(G);
#Graham    fi;
    return LHSSpectralSequence(G, N, n);
  end
);
#####################################################################
InstallOtherMethod(LHSSpectralSequence,
  "method for group and normal subgroup",
  [IsGroup, IsGroup, IsInfinity],
  function(G, N, n)
####
#### Added by Graham Ellis (22/12/2008)
    if SSortedList(Factors(Order(G)))<>[2] then
    Print("This function is currently implemented only for 2-groups.\n");
    return fail;
    fi;
####
####

    return HAPPRIME_LHSSpectralSequence(G, N, n);
  end
);
#####################################################################
InstallOtherMethod(LHSSpectralSequenceLastSheet,
  "method without subgroup",
  [IsGroup],
  function(G)
    local N;
####
#### Added by Graham Ellis (22/12/2008)
    if SSortedList(Factors(Order(G)))<>[2] then
    Print("This function is currently implemented only for 2-groups.\n");
    return fail;
    fi;
####
####

 N := PCentre(G);
    N:=Filtered(GeneratorsOfGroup(N),x->Order(x)>1);
    N:=Group(N[1]);
    # If the centre is larger than sqrt(order(G)) then we might be able
    # to find a better split
#    if Order(N)*Order(N) > Order(G) then 
    # TODO: Small subgroups of the centre don't seem to work. Work out why
    # For the moment, only do this if N = G (in which case we shouldn't be
    # using the LHS for the cohomology anyway, since the answer is separable
#Graham    if N = G then
#Graham      N := BestCentralSubgroupForResolutionFiniteExtension(G);
#Graham    fi;
    return LHSSpectralSequenceLastSheet(G, N);
  end
);
#####################################################################
InstallMethod(LHSSpectralSequenceLastSheet,
  "method for group and normal subgroup",
  [IsGroup, IsGroup],
  function(G, N)
####
#### Added by Graham Ellis (22/12/2008)
    if SSortedList(Factors(Order(G)))<>[2] then
    Print("This function is currently implemented only for 2-groups.\n");
    return fail;
    fi;
####
####

    return HAPPRIME_LHSSpectralSequence(G, N, "Einf");
  end
);
#####################################################################



#####################################################################
##  <#GAPDoc Label="ModPRingGeneratorDegrees_DTmanRings_Dat">
##  <ManSection>
##  <Attr Name="ModPRingGeneratorDegrees" Arg="A"/>
##
##  <Returns>
##    List
##  </Returns>
##  <Description>
##  Returns a list containing the degree of each generator in a minimal 
##  generating set for the mod-&p; cohomology ring <A>A</A>.
##  The <M>i</M>th degree in the list corresponds to the <M>i</M>th 
##  generator returned by <Ref Func="ModPRingGenerators" BookName="HAP"/>
##  </Description>
##  </ManSection>
##  <#/GAPDoc>
#####################################################################
 InstallMethod(ModPRingGeneratorDegrees,
   [IsAlgebra],
   function(A)
     return List(ModPRingGenerators(A), i->A!.degree(i));
   end
 );
#####################################################################

#####################################################################
##  <#GAPDoc Label="ModPRingNiceBasis_DTmanRings_Dat">
##  <ManSection>
##  <Attr Name="ModPRingNiceBasis" Arg="A"/>
##
##  <Returns>
##    List
##  </Returns>
##  <Description>
##  Returns the information needed to convert the basis for <A>A</A>
##  (see <Ref Func="Basis" BookName="ref"/>)
##  into a nicer basis consisting of only products of ring generators.
##  The function returns a pair of lists <C>[Coeff, Bas]</C>. The list <C>Coeff</C> is
##  a change-of-basis matrix, where the <M>i</M>th row gives the standard
##  basis element <M>i</M> in terms of the nice basis. The list 
##  <C>Bas</C> can be used to form the new basis and is a list of integers
##  where the <M>i</M>th 'nice basis' element is given by
##  <C>Product(List(Bas[i], x->Basis(A)[x]))</C>. 
##  <P/>
##  This attribute returns exactly the same list as is provided by 
##  component <C>A!.niceBasis</C> (see <Ref Func="ModPCohomologyRing" BookName="HAP"/>,
##  but automatically constructs this list if it is not available.
##  </Description>
##  </ManSection>
##  <#/GAPDoc>
#####################################################################
InstallMethod(ModPRingNiceBasis,
  [IsAlgebra],
  function(A)

  if IsBound(A!.niceBasis) then
    return A!.niceBasis;
  else
    return ModPCohomologyRing_part_2(A)!.niceBasis;
  fi;
end);
#####################################################################


#####################################################################
##  <#GAPDoc Label="ModPRingNiceBasisAsPolynomials_DTmanRings_Dat">
##  <ManSection>
##  <Attr Name="ModPRingNiceBasisAsPolynomials" Arg="A"/>
##
##  <Returns>
##    List
##  </Returns>
##  <Description>
##  A list which gives the 'nice basis' of the algebra <A>A</A> 
##  (as returned by the second element of <Ref Attr="ModPRingNiceBasis"/>)
##  in terms of products of the indeterminates in the ring presentation 
##  (as given by 
##  <Ref Attr="PresentationOfGradedStructureConstantAlgebra"/>). The
##  <M>i</M>th entry in the list corresponds to the <M>i</M>th basis element
##  returned by <Ref Attr="ModPRingNiceBasis"/>.
##  </Description>
##  </ManSection>
##  <#/GAPDoc>
#####################################################################
InstallMethod(ModPRingNiceBasisAsPolynomials,
  [IsAlgebra],
  function(A)

    local gens, ring, polygens, polybasis, Coeff, Bas, i;
    # Which elements are the ring generators?
    gens := ModPRingGenerators(A);
    # Which elements from the basis are these?
    gens := List(gens, i->Position(Basis(A), i));
  
    # What are the generators in terms of polynomial ring elements?
    ring := BaseRing(PresentationOfGradedStructureConstantAlgebra(A));
    polygens := Concatenation([One(ring)], IndeterminatesOfPolynomialRing(ring));
  
    # Put the polynomial ring generators in the correct positions in a list
    polybasis := [];
    for i in [1..Length(polygens)] do
      polybasis[gens[i]] := polygens[i];
    od;
  
    # what is the 'nice basis'?
    Bas := ModPRingNiceBasis(A)[2];
    
    return List(Bas, b->Product(List(b, i->polybasis[i])));
  end
);
#####################################################################


#####################################################################
##  <#GAPDoc Label="ModPRingBasisAsPolynomials_DTmanRings_Dat">
##  <ManSection>
##  <Attr Name="ModPRingBasisAsPolynomials" Arg="A"/>
##
##  <Returns>
##    List
##  </Returns>
##  <Description>
##  A list which gives the basis of the algebra <A>A</A>
##  (as returned by <C>Basis(A)</C>) in terms of sums of products of the 
##  indeterminates in the ring presentation (as given by 
##  <Ref Attr="PresentationOfGradedStructureConstantAlgebra"/>). The
##  <M>i</M>th entry in the list corresponds to the <M>i</M>th basis element
##  returned by <Ref Attr="Basis" BookName="ref"/>.
##  </Description>
##  </ManSection>
##  <#/GAPDoc>
#####################################################################
InstallMethod(ModPRingBasisAsPolynomials,
  [IsAlgebra],
  function(A)

    local nicebasis, Coeff;
    
    nicebasis := ModPRingNiceBasisAsPolynomials(A);
    # And what is the standard basis in terms of these?
    Coeff := ModPRingNiceBasis(A)[1];
    
    return List(Coeff, c->c*nicebasis);
  end
);
#####################################################################


#####################################################################
##  <#GAPDoc Label="HAPPRIME_LastLHSBicomplexSize_DTmanGradedAlgebraInt">
##  <ManSection>
##  <Var Name="HAPPRIME_LastLHSBicomplexSize"/>
##  <Description>
##  Stores the last bicomplex size last used by 
##  <Ref Func="LHSSpectralSequenceLastSheet"/>. Used for testing and generating
##  results for paper.
##  </Description>
##  </ManSection>
##  <#/GAPDoc>
#####################################################################
HAPPRIME_LastLHSBicomplexSize := 0;

#####################################################################
##  <#GAPDoc Label="HAPPRIME_LHSSpectralSequence_DTmanGradedAlgebraInt">
##  <ManSection>
##  <Oper Name="HAPPRIME_LHSSpectralSequence" Arg="G, N, n"/>
##
##  <Returns>
##    <K>GradedAlgebraPresentation</K> or list
##  </Returns>
##  <Description>
##  This function is called by both <Ref Func="LHSSpectralSequence"/> and
##  <Ref Func="LHSSpectralSequenceLastSheet"/> and does the actual work 
##  of computing the Lyndon-Hochschild-Serre spectral sequence for the group 
##  extension <M>N \to G \to G/N</M>. See the documentation for those functions 
##  for the main details, including options that are passed through to this
##  function.
##  <P/>
##  If <A>n</A> is the string <C>"Einf"</C> then only the limiting sheet is 
##  returned (and the other sheets are discarded during computation, which can 
##  save time and memory). Otherwise, <A>n</A> sheets are returned, or
##  enough until convergence is proved, if that is smaller.
##  </Description>
##  </ManSection>
##  <#/GAPDoc>
#####################################################################
##  HAPPRIME_LHSSpectralSequence(G, N, n)          (rewritten, December 2026)
##
##  THE COMPLEX.  Let Q=G/N with N central, let RQ, RN be minimal
##  resolutions, and let RG be Wall's perturbed resolution (twisted tensor
##  product).  The cochain complex C = Hom_G(RG,F) is bigraded by
##  C^{p,q} = Hom_Q(RQ_p,F) (x) Hom_N(RN_q,F) and its coboundary is a sum
##  delta = delta_2 + delta_3 + ...  where delta_k maps C^{p,q} to
##  C^{p+k,q-k+1}.  (delta_0 and delta_1 vanish, so C^{p,q} = E_2^{p,q}.  This
##  is checked.)  C is filtered by F^p = sum of the C^{p',*} with p' >= p.
##
##  THE DIFFERENTIALS.  delta_k is NOT the differential d_k.  A class in
##  E_k^{p,q} represented by x in C^{p,q} has
##       d_k[x] = [ component in C^{p+k,*} of delta(x+y) ]
##  where y in F^{p+1} is chosen so that delta(x+y) lies in F^{p+k}.  We find y
##  implicitly.  Order the basis of C^{m+1} by increasing filtration. Reduce the
##  rows delta(w), for w in the basis of C^m taken in order of decreasing
##  filtration, to echelon form, recording the filtration of w. The rows coming
##  from filtration > p are then an echelon basis of delta(F^{p+1}), and
##  reducing delta(x) by them gives a vector delta(x+y) of the highest
##  possible filtration, say p+r.  Hence
##       d_k[x]=0 for k<r,  d_r[x] is the leading component and is non-zero,
##  and x is a permanent cycle if and only if delta(x) reduces to zero.
##
##  REPRESENTATIVES.  Each generator of the ring E_k is stored as an element of
##  E_2 (a vector in C^{p,q}).  Products are formed in E_2.  Representatives are
##  never reduced modulo the images of earlier differentials: im(d_k) is an
##  ideal of ker(d_k) but it is not an ideal of E_2.
##
##  THE RINGS.  The value of d_k on a generator is written as a polynomial in
##  the generators of E_k by linear algebra, modulo
##       B_k^{p,q} = leading components in C^{p,q} of delta(F^{p-k+1}).
##  Singular is then used to find E_{k+1} = ker(d_k)/im(d_k).
##
##  CONVERGENCE.  E_k = E_infinity once every generator of E_k is a permanent
##  cycle, and this is what is tested.
#####################################################################
InstallGlobalFunction(HAPPRIME_LHSSpectralSequence,
  function(G, N, nsheets)
    local field, zero, one, n, GhomQ, Q, gensG, gensQ, boundQ, boundN,
    GroupDescription, DegreeBound, ResolutionAlgebraAndRing,
    RQ, AQ, ringQ, RN, AN, ringN, RG, polysN,
    dimQ, dimN, Dim, offsets, Offset, Component,
    rowsC, echelon, CochainRows, ExtendEchelon, Differential,
    E2Generator, MultiplicationMatrix, EvaluateInE2, E2Polynomial,
    StandardMonomials, ExpressInGenerators, MakePage, NextPage,
    RingPresentation,
    page, changed, differentials, needed, r, images, sheets, sheetstodo,
    storeallsheets, k, i, converged;

    if not IsPGroup(G) or not IsFinite(G) then
      Error("<G> must be a p-group");
    fi;
    if not IsFinite(N) or not IsPGroup(N) then
      Error("<N> must be a p-group");
    fi;
    if not IsSubgroup(G, N) then
      Error("<N> must be a subgroup of <G>");
    fi;
    if N = G or Order(N) = 1 or not IsCentral(G, N) then
      Error("<N> must be a non-trivial proper central subgroup of <G>");
    fi;

    field := GF(2);
    zero := Zero(field);
    one := One(field);

    # See if the size of the bicomplex is specified. If not, pick a
    # sensible initial value
    n := ValueOption("InitialLHSBicomplexSize");
    if n = fail then
      n := 5;
    elif not IsPosInt(n) then
      Error("option <InitialLHSBicomplexSize> must be a positive integer");
    fi;

    ################################
    GroupDescription := function(G)
      if Order(G) < 512 then
        return Concatenation("SmallGroup(", String(IdSmallGroup(G)[1]), ",",
            String(IdSmallGroup(G)[2]), "): ", StructureDescription(G));
      fi;
      return Concatenation("a group of order ", String(Order(G)));
    end;
    ################################

    GhomQ := NaturalHomomorphismByNormalSubgroup(G, N);
    Q := Image(GhomQ);
    gensG := GeneratorsOfGroup(G);
    gensQ := List(gensG, x -> Image(GhomQ, x));
    Info(InfoHAPprime, 2, "G = ", GroupDescription(G));
    Info(InfoHAPprime, 2, "Using extension N >--> G -->> Q");
    Info(InfoHAPprime, 2, "N is ", GroupDescription(N));
    Info(InfoHAPprime, 2, "Q is ", GroupDescription(Q));

    #########################################
    # Returns [d, P] where d is a degree in which all the generators and
    # relations of the cohomology ring of K can be found, and P is the
    # Poincare series of K. Returns [0, fail] if the user has asked for no
    # proof, and fail if the bound can't be computed.
    DegreeBound := function(K)
      local ring;
      if ValueOption("NoInductiveProof") = true then
        return [0, fail];
      fi;
      ring := HAPPRIME_CohomologyRingWithoutResolution(K);
      if ring = fail then
        ring := LHSSpectralSequenceLastSheet(K);
      fi;
      if ring = fail then
        return fail;
      fi;
      return [MaximumDegreeForPresentation(ring), HilbertPoincareSeries(ring)];
    end;
    #########################################

    #########################################
    # Resolution, cohomology algebra and ring presentation of K up to degree n
    ResolutionAlgebraAndRing := function(K, n, bound)
      local R, A, ring;
      R := ResolutionPrimePowerGroup(K, n);
      A := ModPCohomologyRing(R);
      # Make sure that One(A) is set
      ModPRingBasisAsPolynomials(A);
      ring := Mod2CohomologyRingPresentation(A);
      if bound[2] <> fail and HilbertPoincareSeries(ring) <> bound[2] then
        Error("the presentation found for the cohomology ring of a factor is not correct");
      fi;
      return [R, A, ring];
    end;
    #########################################

    boundQ := DegreeBound(Q);
    boundN := DegreeBound(N);
    if boundQ = fail or boundN = fail then
      return fail;
    fi;
    n := Maximum(n, boundQ[1], boundN[1] + 1);

    #########################################
    # Betti numbers of the factors, and the bigrading of the cochain complex.
    # The basis of C^m is ordered by increasing filtration p. The block C^{p,q}
    # has basis e_i (x) f_j ordered as (i-1)*dimN(q) + j.
    dimQ := p -> RQ!.dimension(p);
    dimN := q -> RN!.dimension(q);

    Dim := function(m)
      return RG!.dimension(m);
    end;

    Offset := function(p, m)
      local l, i;
      if not IsBound(offsets[m+1]) then
        l := [0];
        for i in [0..m] do
          Add(l, l[i+1] + dimQ(i)*dimN(m-i));
        od;
        offsets[m+1] := l;
      fi;
      return offsets[m+1][p+1];
    end;

    Component := function(v, p, q)
      return v{[Offset(p, p+q)+1 .. Offset(p+1, p+q)]};
    end;
    #########################################

    #########################################
    # The coboundary C^m -> C^{m+1}, as a list of rows in the above bases
    CochainRows := function(m)
      local rows, z, pos, filt, i, j, w, vec, t;
      if not IsBound(rowsC[m+1]) then
        # positions and filtrations of the generators of RG
        pos := [];
        filt := [];
        for j in [m, m+1] do
          t := [[], []];
          for i in [1..Dim(j)] do
            vec := RG!.intToVector(j, i);
            Add(t[1], Offset(vec[1], j) + (vec[3]-1)*dimN(vec[2]) + vec[4]);
            Add(t[2], vec[1]);
          od;
          Add(pos, t[1]);
          Add(filt, t[2]);
        od;
        z := ListWithIdenticalEntries(Dim(m+1), zero);
        ConvertToVectorRep(z, 2);
        rows := List([1..Dim(m)], i -> ShallowCopy(z));
        for i in [1..Dim(m+1)] do
          t := pos[2][i];
          for w in RG!.boundary(m+1, i) do
            j := AbsInt(w[1]);
            rows[pos[1][j]][t] := rows[pos[1][j]][t] + one;
          od;
          # delta_0 and delta_1 must be zero if E_2 is the tensor product
          for j in Set(RG!.boundary(m+1, i), w -> AbsInt(w[1])) do
            if filt[2][i] < filt[1][j] + 2 and not IsZero(rows[pos[1][j]][t]) then
              Error("the E_2 sheet is not the tensor product of the cohomology rings of <N> and <G>/<N>");
            fi;
          od;
        od;
        rowsC[m+1] := rows;
      fi;
      return rowsC[m+1];
    end;
    #########################################

    #########################################
    # Make sure that echelon[m+1] contains the reduced coboundaries of all basis
    # elements of C^m of filtration at least p. The entry in position c is
    # [v, s] where v has its first non-zero entry in position c, and v is the
    # coboundary of an element of F^s.
    ExtendEchelon := function(m, p)
      local E, rows, s, i, v, c;
      if not IsBound(echelon[m+1]) then
        echelon[m+1] := rec(pivots := [], done := m+1);
      fi;
      E := echelon[m+1];
      rows := CochainRows(m);
      p := Maximum(p, 0);
      for s in [E.done-1, E.done-2 .. p] do
        for i in [Offset(s, m)+1 .. Offset(s+1, m)] do
          v := ShallowCopy(rows[i]);
          c := PositionNonZero(v);
          while c <= Length(v) and IsBound(E.pivots[c]) do
            AddRowVector(v, E.pivots[c][1]);
            c := PositionNonZero(v);
          od;
          if c <= Length(v) then
            E.pivots[c] := [v, s];
          fi;
        od;
        E.done := s;
      od;
      return E.pivots;
    end;
    #########################################

    #########################################
    # For the class of x in C^{p,q} returns [r, v] where d_r is the first 
    # non-zero differential on the class, and v in C^{p+r,q-r+1} represents its 
    # value. Returns [infinity] if the class is a permanent cycle.
    Differential := function(x, p, q)
      local m, pivots, v, c, r;
      if q = 0 then
        return [infinity];
      fi;
      m := p + q;
      pivots := ExtendEchelon(m, p+1);
      v := x * CochainRows(m){[Offset(p, m)+1 .. Offset(p+1, m)]};
      c := PositionNonZero(v);
      while c <= Length(v) do
        if IsBound(pivots[c]) and pivots[c][2] > p then
          AddRowVector(v, pivots[c][1]);
          c := PositionNonZero(v);
        else
          # This is the leading term
          r := First([0..m+1], i -> c <= Offset(i+1, m+1)) - p;
          return [r, Component(v, p+r, q-r+1)];
        fi;
      od;
      return [infinity];
    end;
    #########################################

    #########################################
    # The i-th generator of the cohomology ring of a factor, which has degree d,
    # as a vector. (The first of the ModPRingGenerators is in degree zero.)
    E2Generator := function(A, dim, i, d)
      local c;
      c := Coefficients(Basis(A), ModPRingGenerators(A)[i+1]);
      c := List([1..dim(d)], j -> c[A!.pairToIntModified([d, j])]);
      ConvertToVectorRep(c, 2);
      return c;
    end;
    #########################################

    #########################################
    # The matrix of multiplication by the generator <gen> of the current page,
    # from E_2^{p,q}. Elements act on the right.
    MultiplicationMatrix := function(gen, p, q)
      local M, pg, qg, nq, parts, BQ, BN, degQ, degN, i, j, jg,
      row, cQ, cN, a, b, nqq, key;

      key := Position(gen.keys, [p, q]);
      if key <> fail then
        return gen.matrices[key];
      fi;
      pg := gen.bidegree[1];
      qg := gen.bidegree[2];
      nq := dimN(q);
      nqq := dimN(q+qg);
      BQ := Basis(AQ);
      BN := Basis(AN);
      degQ := List([1..dimQ(p+pg)], i -> AQ!.pairToIntModified([p+pg, i]));
      degN := List([1..nqq], i -> AN!.pairToIntModified([q+qg, i]));
      # gen is the sum of the parts[j] (x) f_j
      parts := List([1..dimN(qg)], j ->
        Sum([1..dimQ(pg)], i -> gen.vector[(i-1)*dimN(qg)+j] *
          BQ[AQ!.pairToIntModified([pg, i])]));
      # products by the parts, as coefficient vectors
      cQ := List([1..dimQ(p)], i -> List(parts, u ->
        Coefficients(BQ, BQ[AQ!.pairToIntModified([p, i])]*u){degQ}));
      cN := List([1..nq], j -> List([1..dimN(qg)], jg ->
        Coefficients(BN, BN[AN!.pairToIntModified([q, j])] *
          BN[AN!.pairToIntModified([qg, jg])]){degN}));
      M := [];
      for i in [1..dimQ(p)] do
        for j in [1..nq] do
          row := ListWithIdenticalEntries(dimQ(p+pg)*nqq, zero);
          for jg in [1..dimN(qg)] do
            for b in [1..nqq] do
              if not IsZero(cN[j][jg][b]) then
                for a in [1..dimQ(p+pg)] do
                  row[(a-1)*nqq+b] := row[(a-1)*nqq+b] + cQ[i][jg][a];
                od;
              fi;
            od;
          od;
          ConvertToVectorRep(row, 2);
          Add(M, row);
        od;
      od;
      Add(gen.keys, [p, q]);
      Add(gen.matrices, M);
      return M;
    end;
    #########################################

    #########################################
    # The element of E_2 given by the monomial with exponents <exps> in the
    # generators of <page>. Returns a vector
    EvaluateInE2 := function(page, exps)
      local i, e, v, pos, deg;
      pos := PositionSorted(page.monexps, exps);
      if IsBound(page.monexps[pos]) and page.monexps[pos] = exps then
        return page.monvalues[pos];
      fi;
      i := PositionProperty(exps, e -> e > 0);
      if i = fail then
        v := [one];
        ConvertToVectorRep(v, 2);
      else
        e := ShallowCopy(exps);
        e[i] := e[i] - 1;
        deg := e * List(page.gens, g -> g.bidegree);
        v := EvaluateInE2(page, e);
        v := v * MultiplicationMatrix(page.gens[i], deg[1], deg[2]);
      fi;
      pos := PositionSorted(page.monexps, exps);
      Add(page.monexps, exps, pos);
      Add(page.monvalues, v, pos);
      return v;
    end;
    #########################################

    #########################################
    # An element of E_2 as a polynomial in the generators of E_2 (for printing)
    E2Polynomial := function(v, bidegree)
      local poly, p, q, i, j;
      if v = fail then
        return "(not computed)";
      fi;
      p := bidegree[1];
      q := bidegree[2];
      poly := Zero(BaseRing(ringQ));
      for i in [1..dimQ(p)] do
        for j in [1..dimN(q)] do
          if not IsZero(v[(i-1)*dimN(q)+j]) then
            poly := poly + polysN[AN!.pairToIntModified([q, j])] *
              ModPRingBasisAsPolynomials(AQ)[AQ!.pairToIntModified([p, i])];
          fi;
        od;
      od;
      return poly;
    end;
    #########################################

    #########################################
    # Exponents of the monomials of bidegree [p,q] in the generators of <page>
    # that are not in the leading ideal. These are a basis for E_k^{p,q}.
    StandardMonomials := function(page, p, q)
      local ngens, leads, degs, result, exps, Extend;
      ngens := Length(page.gens);
      leads := page.leads;
      degs := List(page.gens, g -> g.bidegree);
      result := [];
      exps := ListWithIdenticalEntries(ngens, 0);
      Extend := function(i, p, q)
        local e;
        if p = 0 and q = 0 then
          Add(result, ShallowCopy(exps));
          return;
        fi;
        if i > ngens then
          return;
        fi;
        e := 0;
        while p >= e*degs[i][1] and q >= e*degs[i][2] do
          exps[i] := e;
          if ForAny(leads, l -> ForAll([1..ngens], j -> l[j] <= exps[j])) then
            break;
          fi;
          Extend(i+1, p-e*degs[i][1], q-e*degs[i][2]);
          e := e+1;
        od;
        exps[i] := 0;
      end;
      Extend(1, p, q);
      return result;
    end;
    #########################################

    #########################################
    # Write the element v of E_2^{p,q}, which represents a class in E_k, as a 
    # polynomial in the generators of <page>
    ExpressInGenerators := function(page, k, v, p, q)
      local mons, rows, pivots, c, sol, indets;
      mons := StandardMonomials(page, p, q);
      rows := List(mons, e -> EvaluateInE2(page, e));
      # Now a basis for B_k
      pivots := ExtendEchelon(p+q-1, p-k+1);
      for c in [Offset(p, p+q)+1 .. Offset(p+1, p+q)] do
        if IsBound(pivots[c]) and pivots[c][2] >= p-k+1 then
          Add(rows, Component(pivots[c][1], p, q));
        fi;
      od;
      sol := fail;
      if not IsEmpty(rows) then
        sol := SolutionMat(rows, v);
      fi;
      if sol = fail then
        Error("the image of d_", k, " is not in the ring E_", k);
      fi;
      indets := IndeterminatesOfPolynomialRing(page.ring);
      return Sum(Filtered([1..Length(mons)], i -> not IsZero(sol[i])),
        i -> Product([1..Length(indets)], j -> indets[j]^mons[i][j]),
        Zero(page.ring));
    end;
    #########################################

    #########################################
    # Complete the record for a page: Groebner basis and its leading monomials
    MakePage := function(ring, rels, gens)
      local indets, order, Exponents;
      indets := IndeterminatesOfPolynomialRing(ring);
      SetTermOrdering(ring, "dp");
      order := MonomialGrevlexOrdering(indets);
      if not IsEmpty(rels) then
        rels := SingularReducedGroebnerBasis(Ideal(ring, rels));
      fi;
      Exponents := m -> List(indets, x ->
        DegreeIndeterminate(m, IndeterminateNumberOfUnivariateRationalFunction(x)));
      return rec(ring := ring, rels := rels, gens := gens,
        leads := List(rels, r -> Exponents(LeadingMonomialOfPolynomial(r, order))),
        Exponents := Exponents, monexps := [], monvalues := []);
    end;
    #########################################

    #########################################
    # The homology of <page> with respect to the derivation taking the given
    # <images> on the generators
    NextPage := function(page, images)
      local d, ker, exps, im, rels, reduction, polys, gens, f, terms, g, i;
      d := HAPDerivation(page.ring, page.rels, images);
      ker := KernelOfDerivation(d);
      # The squares of the generators are in the kernel, so the image is
      # generated as an ideal of the kernel by the following
      exps := List(images, function(i) if IsZero(i) then return 1; fi; return 2; end);
      im := Set(HAPPRIME_SModule(page.ring, exps).generators,
        g -> ImageOfDerivation(d, g));
      im := Filtered(im, g -> not IsZero(g));
      im := ImageOfRingHomomorphism(ker[3], im);
      rels := SingularGroebnerBasis(Ideal(ker[1], Concatenation(im, ker[2])));
      reduction := HAPRingReductionHomomorphism(ker[1], rels,
        IndeterminatesOfPolynomialRing(page.ring));
      # The new generators as polynomials in the old ones
      polys := List(IndeterminatesOfPolynomialRing(ImagePolynomialRing(reduction)),
        i -> PreimageOfRingHomomorphism(ker[3],
          PreimageOfRingHomomorphism(reduction, i)));
      # and as elements of E_2
      gens := [];
      for f in polys do
        terms := List(TermsOfPolynomial(f), t -> page.Exponents(t[1]));
        g := Set(terms, e -> e * List(page.gens, g -> g.bidegree));
        if IsZero(f) or Length(g) <> 1 then
          Error("a generator is zero or is not homogeneous");
        fi;
        g := rec(bidegree := g[1], vector := fail, keys := [], matrices := []);
        # If the resolutions are too short for this generator then we shall
        # be starting again with longer ones
        if g.bidegree[2] = 0 or Sum(g.bidegree) < n then
          g.vector := Sum(terms, e -> EvaluateInE2(page, e));
        fi;
        Add(gens, g);
      od;
      return MakePage(ImagePolynomialRing(reduction),
        ImageRelations(reduction), gens);
    end;
    #########################################

    #########################################
    # The presentation of a page with indeterminates x_1, x_2, ... sorted into
    # increasing degree. The E_2 page is returned as it is.
    RingPresentation := function(page, changed)
      local degrees, indets, newindets, perm, rels, ring;
      degrees := List(page.gens, g -> Sum(g.bidegree));
      indets := IndeterminatesOfPolynomialRing(page.ring);
      if not changed then
        rels := ShallowCopy(page.rels);
        Sort(rels);
        return GradedAlgebraPresentation(page.ring, rels, degrees);
      fi;
      ring := PolynomialRing(field, Length(indets));
      newindets := IndeterminatesOfPolynomialRing(ring);
      perm := [1..Length(indets)];
      StableSortParallel(ShallowCopy(degrees), perm);
      rels := List(page.rels, r -> Value(r, indets{perm}, newindets));
      Sort(rels);
      return GradedAlgebraPresentation(ring, rels, degrees{perm});
    end;
    #########################################

    if nsheets = "Einf" then
      sheetstodo := infinity;
      storeallsheets := false;
    else
      sheetstodo := nsheets;
      storeallsheets := true;
    fi;

    # Each time round this loop we try with resolutions of length n
    while true do
      HAPPRIME_LastLHSBicomplexSize := n;
      Info(InfoHAPprime, 2, "Using resolutions of length ", n);
      RQ := ResolutionAlgebraAndRing(Q, n, boundQ);
      RN := ResolutionAlgebraAndRing(N, n, boundN);
      AQ := RQ[2];
      ringQ := RQ[3];
      RQ := RQ[1];
      AN := RN[2];
      # Convert the ring for N to avoid the indeterminates in Q
      ringN := HAPPRIME_GradedAlgebraPresentationAvoidingIndeterminates(
        RN[3], IndeterminatesOfGradedAlgebraPresentation(ringQ));
      polysN := List(ModPRingBasisAsPolynomials(AN), f -> Value(f,
        IndeterminatesOfGradedAlgebraPresentation(RN[3]),
        IndeterminatesOfGradedAlgebraPresentation(ringN),
        One(BaseRing(ringN))));
      RN := RN[1];
      RG := ResolutionFiniteExtension(gensG, gensQ, RQ, n, false, RN);
      offsets := [];
      rowsC := [];
      echelon := [];

      # The E_2 page
      page := MakePage(
        PolynomialRing(field, Concatenation(
          IndeterminatesOfGradedAlgebraPresentation(ringQ),
          IndeterminatesOfGradedAlgebraPresentation(ringN))),
        Concatenation(GeneratorsOfPresentationIdeal(ringQ),
          GeneratorsOfPresentationIdeal(ringN)),
        Concatenation(
          # The first of the ModPRingGenerators is in degree zero
          List([1..Length(IndeterminateDegrees(ringQ))], i ->
            rec(bidegree := [IndeterminateDegrees(ringQ)[i], 0],
              vector := E2Generator(AQ, dimQ, i, IndeterminateDegrees(ringQ)[i]),
              keys := [], matrices := [])),
          List([1..Length(IndeterminateDegrees(ringN))], i ->
            rec(bidegree := [0, IndeterminateDegrees(ringN)[i]],
              vector := E2Generator(AN, dimN, i, IndeterminateDegrees(ringN)[i]),
              keys := [], matrices := []))));
      changed := false;
      Info(InfoHAPprime, 1, "E_2 = ", page.ring, "/", page.rels,
        " with bidegrees ", List(page.gens, g -> g.bidegree));

      k := 2;
      sheets := [];
      if storeallsheets then
        sheets[2] := RingPresentation(page, changed);
      fi;
      converged := false;
      needed := 0;

      while k < sheetstodo and not converged do
        # Are the resolutions long enough?
        needed := Maximum(List(page.gens, function(g)
          if g.bidegree[2] = 0 then return 0; fi;
          return Sum(g.bidegree) + 1; end));
        if needed > n then
          break;
        fi;

        # Find the first non-zero differential on each generator
        differentials := List(page.gens, g ->
          Differential(g.vector, g.bidegree[1], g.bidegree[2]));
        r := Minimum(List(differentials, d -> d[1]));
        if r < k then
          Error("a generator of E_", k, " does not survive to E_", k);
        fi;

        # The pages up to E_r are all the same
        if r = infinity then
          converged := true;
        else
          if storeallsheets then
            for i in [k+1..Minimum(r, sheetstodo)] do
              sheets[i] := sheets[k];
            od;
          fi;
          k := r;
        fi;

        if not converged and k < sheetstodo then
          images := [];
          for i in [1..Length(page.gens)] do
            if differentials[i][1] = k then
              Add(images, ExpressInGenerators(page, k, differentials[i][2],
                page.gens[i].bidegree[1]+k, page.gens[i].bidegree[2]-k+1));
              Info(InfoHAPprime, 1, "  d_", k, "(",
                E2Polynomial(page.gens[i].vector, page.gens[i].bidegree), ") = ",
                E2Polynomial(differentials[i][2],
                  page.gens[i].bidegree + [k, 1-k]));
            else
              Add(images, Zero(page.ring));
            fi;
          od;
          page := NextPage(page, images);
          changed := true;
          k := k+1;
          Info(InfoHAPprime, 1, "E_", k, " has generators ",
            List(page.gens, g -> E2Polynomial(g.vector, g.bidegree)),
            " in bidegrees ", List(page.gens, g -> g.bidegree));
          Info(InfoHAPprime, 2, "E_", k, " = ", page.ring, "/", page.rels);
          if storeallsheets then
            sheets[k] := RingPresentation(page, changed);
          fi;
        fi;
      od;

      if needed <= n then
        if converged then
          Info(InfoHAPprime, 1, "E_", k,
            " = E_infinity: all generators are permanent cycles");
        fi;
        if storeallsheets then
          return sheets;
        fi;
        return RingPresentation(page, changed);
      fi;

      # We need longer resolutions
      if ValueOption("LargerLHSBicomplexBreak") = true then
        Error("the bicomplex is too small for convergence: you will need at least ",
          needed, " terms. Type return; to continue with a bicomplex of this size.\n");
      fi;
      Info(InfoHAPprime, 1, " **** Not enough terms in the resolution");
      if ValueOption("LargerLHSBicomplexFail") = true then
        Info(InfoHAPprime, 1, " **** Needs a resolution of length ", needed);
        return fail;
      fi;
      Info(InfoHAPprime, 1, " **** Repeating with resolutions of length ", needed);
      n := needed;
    od;
  end
);
#####################################################################


#####################################################################
##  <#GAPDoc Label="HAPPRIME_CohomologyRingWithoutResolution_DTmanGradedAlgebraInt">
##  <ManSection>
##  <Func Name="HAPPRIME_CohomologyRingWithoutResolution" Arg="G"/>
##
##  <Returns>
##    <K>GradedAlgebraPresentation</K> or <K>fail</K>
##  </Returns>
##  <Description>
##  If the mod-&p; cohomology ring for <A>G</A> can be computed without 
##  building a resolution for <A>G</A> then this ring is returned, otherwise
##  this function returns <K>fail</K>.
##  <P/>
##  Current cases where the resolution for <A>G</A> is not needed are 
##  <List>
##    <Item>if <A>G</A> is the group of order two then 
##      <M>H^*(G, \mathbb{F}) = \mathbb{F}[x]</M> where <M>x</M> has degree 
##      one</Item>
##    <Item>if <A>G</A> is cyclic of order greater than two then 
##      <M>H^*(G, \mathbb{F}) = \mathbb{F}[x,y]/x^2</M> where <M>x</M> has 
##      degree one and <M>y</M> has degree two</Item>
##    <Item>if <A>G</A> can be expressed as the direct sum of other groups
##      then the cohomology rings for those groups are found (by recursive
##      calls to <Ref Func="Mod2CohomologyRingPresentation" BookName="HAPprime"/>)
##      and combined using 
##      <Ref Func="TensorProductOp" Label="for collection of algebra presentations"/></Item>
##  </List>
##  </Description>
##  </ManSection>
##  <#/GAPDoc>
#####################################################################
InstallGlobalFunction(HAPPRIME_CohomologyRingWithoutResolution,
  function(G)
    local R, z, DF, C;
    
    if IsCyclic(G) then
      if Order(G) = 2 then
        # The cohomology ring for C2 is k[x] with x having degree 1
        R := PolynomialRing(GF(2), 1);
       return GradedAlgebraPresentation(R, [], [1]);
      else
        # The cohomology ring for Cn (for n <> 2) is
        # k[zy]/z^2 with z having degree 1 and y degree 2
        R := PolynomialRing(GF(2), 2);
        z := IndeterminatesOfPolynomialRing(R)[1];
        return GradedAlgebraPresentation(R, [z^2], [1, 2]);
      fi;
    fi;
#return fail;   ################    
    DF := DirectFactorsOfGroup(G);
    if Length(DF) > 1 then
      Info(InfoHAPprime, 2, "Calculating mod-p cohomology ring presentation for");
      Info(InfoHAPprime, 2, "G = SmallGroup(", IdSmallGroup(G)[1], ",", 
        IdSmallGroup(G)[2], "): ", StructureDescription(G));
      Info(InfoHAPprime, 2, "by splitting group into ", Length(DF), " direct factors");
      C := List(DF, Mod2CohomologyRingPresentation);
      # if LargerLHSBicomplexFail is set, we may have some fails in the list
      if not IsHomogeneousList(C) then
        return fail;
      else
        return TensorProductOp(C);
      fi;
    fi;
    
    return fail;
  end);
#####################################################################

#####################################################################
##  <#GAPDoc Label="HAPPRIME_Polynomial2Algebra_DTmanGradedAlgebraInt">
##  <ManSection>
##  <Func Name="HAPPRIME_Polynomial2Algebra" Arg="A[, ringA], poly"/>
##
##  <Returns>
##    Algebra element
##  </Returns>
##  <Description>
##  Converts a polynomial <A>poly</A> in <A>ringA</A> (the mod-&p; cohomology 
##  ring presentation for the cohomology algebra <A>A</A>)
##  into the equivalent element in <A>A</A>.
##  If <A>ringA</A> is not provided, it is recovered using the attribute
##  <Ref Attr="PresentationOfGradedStructureConstantAlgebra"/>. The 
##  <A>ringA</A> argument is provided to allow cases where the ring and 
##  polynomial use different (but isomorphic) indeterminates from those
##  provided by <Ref Attr="PresentationOfGradedStructureConstantAlgebra"/> 
##  (as is the case in <Ref Func="HAPPRIME_LHSSpectralSequence"/>).
##  </Description>
##  </ManSection>
##  <#/GAPDoc>
#####################################################################
InstallGlobalFunction(HAPPRIME_Polynomial2Algebra,
  function(arg)

    local A, ringA, poly, gens, ring, indets, terms, sum, term, prod, mons, 
      umon, m;
    
    if Length(arg) = 2 then
      A := arg[1];
      ringA := Mod2CohomologyRingPresentation(A);;
      poly := arg[2];
    elif Length(arg) = 3 then
      A := arg[1];
      ringA := arg[2];
      poly := arg[3];
    else
      Error("there must be either two or three argments");
    fi;

    # Which elements are the ring generators?
    gens := ModPRingGenerators(A);

    # The first one of these corresponds to "1", and the rest to the ring
    # indeterminates in order. So, get these
    ring := BaseRing(ringA);
    if not poly in ring then
      Error("<poly> must be a polynomial in the ring presentation of <A>");
    fi;
    indets := IndeterminatesOfPolynomialRing(ring);

    # Now decompose our polynomial
    terms := TermsOfPolynomial(poly);
    sum := Zero(A);
    for term in terms do
      # Each term is a list of pairs [mon, coeff]. Take each of these in turn
      prod := One(A);
      mons := UnivariateMonomialsOfMonomial(term[1]);
      # mon is a list of univariate monomials that make up the total monomial
      for umon in mons do
        m := IndeterminateAndExponentOfUnivariateMonomial(umon);
        if m[2] <> 0 then
          # Each m is a pair [indet, exponent].
          # What is this indet in terms of ring generators?
          prod := prod * gens[Position(indets, m[1]) + 1]^m[2];
        else
          # except if m could be [coeff, 0], which indicates a constant
          prod := m[1] * gens[1];
        fi;
      od;
      sum := sum + term[2]*prod;
    od;

    return sum;
  end
);
#####################################################################


#####################################################################
##  <#GAPDoc Label="HAPPRIME_Algebra2Polynomial_DTmanGradedAlgebraInt">
##  <ManSection>
##  <Func Name="HAPPRIME_Algebra2Polynomial" Arg="A, alg"/>
##
##  <Returns>
##    Polynomial
##  </Returns>
##  <Description>
##  Converts an algebra element <A>alg</A> in the mod-&p; cohomology algebra
##  <A>A</A> (given by <Ref Attr="ModPCohomologyRing" BookName="HAP"/>)
##  into the equivalent polynomial from the corresponding ring presentation
##  (given by <Ref Attr="PresentationOfGradedStructureConstantAlgebra"/>).
##  </Description>
##  </ManSection>
##  <#/GAPDoc>
#####################################################################
InstallGlobalFunction(HAPPRIME_Algebra2Polynomial,
  function(A, alg)

    return Coefficients(Basis(A), alg) * ModPRingBasisAsPolynomials(A);
  end
);
#####################################################################


