# AI Policy Document (This file is a work in progress) 

HAP's algorithms and design are human work. In version 1.80, AI (Claude opus 5.5) helped to make existing code faster, to extend it, and to correct some errors. The one piece designed by Claude is the code for the Anick resolution. All original human-written files are still included, and can be loaded instead.

This document covers all files in the **hap-1.80/** directory except for those in the subdirectories **hap-1.80/lib/Orru/** and **hap-1.80/lib/Wunden/** which are maintained independently.

With the exception of the one file **/lib/CongruenceGroups/sl3voronoi.gi** introduced in HAP version 1.79, no files before version 1.80 and covered by this document were written with any AI assistance. The algorithm design and implementation of the one file is the result of an interaction with ChatGPT (free version) in August 2026; it provides a method for expressing an arbitrary element in SL(3,Z) as a word in a 6-generator generating set.

Claude Opus 5.5 has assisted in some updates to version 1.80 since 24 November 2026. With one exception, every Claude contribution to core code is a revision or extension of an existing GAP implementation
of an algorithm. The one exception is the Anick resolution implemented in **libAIE/ResolutionsAIE/anickAIE.gi** and accompanying C code where only a precise specification of the form of the input and output and a request to implement Anick's resolution were given to Claude. Claude's initial implementation was modified several times in response to further human requests based on Claude and human profiling.
 
Claude has also been used in version 1.80 to help a little with the documentation, test suite, and tooling scripts.  
Any file containing at least one AI suggested change, no matter how small, is listed in the table below. This includes test files, tooling scripts and documentation. Many of these files also contain changes not suggested by AI. 

In two core code files the motivation was to remove known bugs, one mathematical and one implementational; the nature and approximate location of the bugs was supplied to Claude. Claude's analysis of the mathematical bug threw up a related mathematical slip in a third file which was compounding the known bug. (These bugs impacted a "test for completion" for 2-groups -- how many terms of a resolution are needed to make sure a ring presentation is complete -- but not the ring presentation returned from finitely many terms.)  A further two sign bugs were identified by Claude's extensive testing of odd characteristic cohomology of regular CW-complexes -- one corresponding to an existing comment "NEED TO THINK ABOUT THIS" and the other being a sign typo in a standard formula. The remaining AI assisted changes to core code were all aimed at improving the speed/memory performance of existing code. One speed test threw up an implementation bug in old and rarely used code for generators of integral group cohomology. In total, 13 files contain corrections of one form or another thanks to Claude's assistance. With the exception of the Anick resolution code, no AI contributions involve new mathematical techniques or concepts additional to the original version 1.79 of the code. More details are given in the table below. 

Smaller AI assisted revisions to core code were done manually by updating an existing GAP file. For larger AI assisted changes Claude supplied the changed file which has been placed in the directory libAIE/. The directory libAIE/ has the same subdirectory structure as lib/, and its files have names of the form originalAIE.gi where original.gi is the original file left in place in the lib/ directory. After typing the line command

 - cp hap-1.80/readOriginal.g hap-1.80/read.g

HAP will load the original.gi files (some of which contain smaller AI suggested improvements) instead of the originalAIE.gi files. By typing the line command

 - cp hap-1.80/readAIE.g hap-1.80/read.g

HAP will revert to loading the default AIE files. 


The changes in the AI enhanced files in the table below are described using the following descriptors.

• **AIE**: AI enhanced, meaning that the file contains at least one AI suggested change no matter how small.

• **New**: Implemented from scratch, meaning that it is not based on previous HAP code.

• **Extended**: Reworked to handle one or more additional cases while preserving existing behavior. (For example, mod-p cohomology previously available only for prime p could now be available for p equal to a prime power. Or a minimal resolution whose default construction uses GAP's linear algebra routines could now have the added option of calling external C code involving Groebner bases.)

• **Corrected-M**: Modified to fix a math bug or erroneous output.

• **Corrected-C**: Modified to fix a code bug or erroneous output.

• **Improved**: Updated, with basic algorithm unchanged but with possible changes to its implementation, aimed at  producing faster execution or 
reduced memory consumption. The code has to produce mathematically equivalent, but not necessarily identical, output. (For example, a homology group previously returned as a pcp group could now be returned as a pc group. A minimal resolution could now be returned with boundary matrices given with respect to different bases. A non-minimal resolution, whose construction depends on a choice of group generators and the order in which group elements are listed, could now be returned with a different number of free generators. Changes to an implementation could include increased memoization, or replacement of calls to the Nq package for handling abelian groups by calls to GAP's NormalFormIntMat for more direct handling of abelian groups. )

• **Revised**: Minor modification to accommodate changes in other files. (For instance, if an old test file or old method installation has been adjusted to agree with changes elsewhere.)

## Details of AI enhanced file changes to version 1.80


| File                                               | Classification       | Comment |
| :----                                              | :-----               | :----- |
| lib/hap.gd                                         | Extended             | Added some new function declarations. |
| lib/ArtinCoxeter/noncrossing.gi                    | Corrected-C          | Claude suggested replacing Image(IsomorphismPermGroup(G)) by Image(IsomorphismPermGroup(G),G). This is a change that was made in many other places in HAP years back, but this occurrence had gone unnoticed. |
| lib/CohomologyOperations/steenrod.gi               | Corrected-M          | Claude spotted a sign typo in the Bockstein formula which would cause errors in odd characteristic. |
| lib/Congruence/hecke.gi                            | Revised              | Revised to take account of the AIE code now returning finite homology groups as pc groups rather than pcp groups. |
| lib/FreeGmodules/wordOperations.gi                 | Improved             | Claude spotted that some words, such as [ x , -x ] were not getting fully reduced. This won't cause errors but it might cost speed. Applied an easy fix. |
| lib/Functors/homToZ.gi                             | Improved             | Improved the efficiency of chain maps using code suggested by Claude. |
| lib/Functors/homToZmodP.gi                         | Improved             | Improved the efficiency of chain maps using code suggested by Claude. |
| lib/Functors/myPcgs.gi                             | New                  | Added a human written function HAPBestPcgs for a finite polycyclic group. Claude supplied the relevant GAP commands. |
| lib/Functors/tensorWithZ.gi                        | Revised              | Revised for consistency with other changes. |
| lib/Functors/various.gi                            | Extended             | Added Pcgs functions such as HAPSylowSubgroup based on Claude's profiling results. |
| libAIE/Functors/alexanderAIE.gi                    | Improved             | After profiling with Claude it was decided to ask Claude to compute stable elements in a less clumsy fashion than is done in the original code. |
| libAIE/Functors/equiChainMapAIE.gi                 | Improved             | Claude was asked to improve the internal handling of words. The default representation of a word uses repeated list elements rather than coefficients. So a word with large coefficients is represented as a large list. Externally the representation of words is unchanged. |
| libAIE/Functors/primePartDerivedAIE.gi             | Revised              | Claude restructured for speed (same output). The restructure didn't seem to give a speedup. But the code is a bit tidier than the original. |
| libAIE/Functors/primePartDerivedvsgcAIE.gi         | Revised              | Asked Claude to update primePartDerivedvsgc in the same way that primePartDerived had been updated. |
| lib/HapCocyclic/gap/ccgroup.gi                     | Revised              | Claude suggested replacing Image(IsomorphismPermGroup(G)) by Image(IsomorphismPermGroup(G),G). This is a change that was made in many other places in HAP years back, but this occurrence had gone unnoticed. |
| lib/HapPrime/gradedalgebra.gi                      | Corrected-C          | Generator degrees were wrong for some direct products |
| libAIE/HapPrime/derivationAIE.gi                   | Corrected-M          | This code is part of the next item in this list. The computation of the homology ker(d)/im(d) of a derivation d:R --> R implicitly (and wrongly) assumed that im(d) is  an ideal in R rather than just being an ideal in ker(d). This impacted a test for completion on finite 2-groups.  |
| libAIE/HapPrime/ringsAIE.gi                        | Corrected-M          | Explained the nature and approximate location of known mathematical error. During coding the boundary components d=d1+d2+d3+... had been wrongly identified as the differentials in the LHS spectral sequence, rather than the maps that induce the differentials. Consequently the status of the code -- used only in a test for completion of 2-groups -- has been advertised as alpha code needing further work. In fixing the problem, Claude identified a second mathematical error which needed to be fixed in the derivation code. The original code is left in place as alpha code, but the AIE code can now be used with more confidence since it has been tested on all nonabelian groups of order at most 64. |
| lib/Homology/edim.gi                               | Improved             | Made small changes assisted by Claude. |
| lib/Homology/groupHomology.gi                      | Improved             | Made small changes, some assisted by Claude. |
| lib/Homology/homology.gi                           | Revised              | Revised the code in keeping with other changes. |
| lib/Homology/integralCohomologyObj.gi              | Improved             | Made small improvements before asking Claude for an AIE file. |
| lib/Homology/integralHomology.gi                   | Improved             | Made small improvements before asking Claude for an AIE file. |
| lib/Homology/integralHomologyObj.gi                | Improved             | Optimized use of GAP NormalFormIntMat function at Claude's suggestion. |
| lib/Homology/persistent.gi                         | Corrected-C          | Claude spotted that LN-j has to be replaced by j in one line. |
| libAIE/Homology/groupCohomologyAIE.gi              | Improved             | Having manually optimized the groupHomology.gi code, asked Claude to produce an analogous Cohomology file change. |
| libAIE/Homology/homologyModQAIE.gi                 | Extended             | Asked Claude for a mod-p^r version of mod-p homology code. |
| libAIE/Homology/integralHomologyAIE.gi             | Improved             | GAP's NormalFormIntMat was used to handle abelian groups in place of calling the Nq package. |
| libAIE/Homology/modularCohomologyAIE.gi            | Improved             | GAP's NormalFormIntMat was used to handle abelian groups in place of calling the Nq package. |
| libAIE/Homology/modularHomologyAIE.gi              | Improved             | GAP's NormalFormIntMat was used to handle abelian groups in place of calling the Nq package. |
| libAIE/Homology/modularHomologyVectSpaceAIE.gi     | Improved             | GAP's NormalFormIntMat was used to handle abelian groups in place of calling the Nq package. |
| lib/ModPRings/record.gi                            | Improved             | Made small changes assisted by Claude. |
| lib/ModPRings/recordPart1.gi                       | Improved             | Made small changes before asking Claude for an AIE file. |
| lib/ModPRings/recordPartII.gi                      | Improved             | Made small changes before asking Claude for an AIE file. |
| libAIE/ModPRings/recordPart1AIE.gi                 | Improved             | Profiling by a human and Claude identified the bottlenecks and how to remove them. |
| libAIE/ModPRings/recordPartIIAIE.gi                | Improved             | Profiling by a human and Claude identified the bottlenecks and how to remove them. |
| libAIE/Perturbations/twistedTensorProductAIE.gi    | Improved             | Claude made a few alterations that gave rather modest performance improvements. |
| lib/RegularCWComplexes/cocycle.gi                  | Corrected-M          | Claude spotted a sign error in odd characteristic at the existing comment "NEED TO THINK ABOUT THIS". |
| lib/RegularCWComplexes/directproduct.gi            | Corrected-C          | Claude spotted a sign error in odd characteristic caused by list entries changing during computation. |
| lib/RegularCWComplexes/modpcocycle.gi              | Corrected-M          | Claude spotted a sign typo in a standard formula. |
| lib/Resolutions/tietzered.gi                       | Corrected-C          | The nature and approximate location of a known 'sporadic' bug was given to Claude. Claude identified the implementation problem. |
| libAIE/ResolutionsAIE/anickAIE.gi                  | New                  | Claude's version of the general monoid case for finite polycyclic groups. |
| libAIE/ResolutionsAIE/anickMonoidAIE.gi            | New                  | Claude was asked to implement the Anick resolution with input and output conforming to HAP requirements. |
| libAIE/ResolutionsAIE/resFiniteGroupALT2AIE.gi     | Improved             | Claude re-implemented the algorithm. However, the main performance improvement came from spotting that the original code accidentally evaluated the cost of a word before simplifying the word! The results are equally valid, but the performance is vastly improved when the cost of the reduced word is used. |
| lib/ResolutionsModP/resPrimeGroup.gi               | Improved             | Claude suggested a more efficient use of GAP's linear algebra routines and provided code for a Groebner basis option. |
| libAIE/ResolutionsModP/resPrimeGroupGroebnerAIE.gi | Extended             | Claude wrote a wrapper so that ResolutionPrimePowerGroup has the option of calling C code of Green-King for Groebner bases. |
| lib/Rings/cocycleChainMap.gi                       | see AIE version      | Same comment as integralGens.gi |
| lib/Rings/intCoh.gi                                | see AIE version      | Same comment as integralGens.gi |
| lib/Rings/integralGens.gi                          | see AIE version      | Fixed bugs identified by Claude and then asked Claude to improve efficiency as an AIE file. |
| libAIE/Rings/cocycleChainMapAIE.gi                 | Improved Corrected-C | Same comment as integralGensAIE.gi . |
| libAIE/Rings/intCohAIE.gi                          | Improved Corrected-C | Same comment as integralGensAIE.gi . |
| libAIE/Rings/integralGensAIE.gi                    | Improved Corrected-C | The rarely used function was improved by increased memoization. A number of bugs -- caused mainly by mismatch of two distinct cohomology bases and by use of a transformation matrix Q rather than Q^-1 -- were fixed. |
| libAIE/Sparse/chainComplexEquivalenceAIE.gi        | Extended             | This file was produced by Claude AI in response to asking it to translate the existing function ChainComplexEquivalenceOfRegularCWComplex(Y) to a function ChainComplexEquivalenceOfChainComplex( C ) that applies to an arbitrary chain complex C of f.g. free abelian groups. The difference is that coefficients in a boundary map can now be any integer rather than just -1, 0, 1. So when choosing a pair to eliminate we need to check additionally that a boundary cell occurs with coefficient -1 or +1 and not -n or +n. Otherwise everything should be similar.  Claude extended the algorithm and design of ChainComplexEquivalenceOfRegularCWComplex(Y) to arbitrary chain complexes of free abelian groups. The code is new; the discrete vector field, free-face and lazy-evaluation strategy is that of the original.  Extended (again by Claude) to mod q coefficients for a prime power q in response to a human request for that feature. |
| tst/test180/lowmodp.tst                            | New                  | Claude-written test for the rarely used "low" route to mod-p cohomology rings. |
| tst/test180/tietzehomotopy.tst                     | New                  | Claude-written test, analogous to, but computationally more demanding than, a human written test. |
| tst/testAIE/homologyAIE.tst                        | New                  | Human-written test file written to test new AIE functions. It is analogous to a previous, less computationally demanding, test. |
| tst/testall.g                                      | Revised              | Short test file modified to accommodate changes elsewhere. |
| tst/testall1/0hap.tst                              | Revised              | Short test file modified to accommodate changes elsewhere. |
| tst/testextra/3.8.1.tst                            | Revised              | Short test file modified to accommodate changes elsewhere. |
| tst/testextra2/3.10.1.tst                          | Revised              | Short test file modified to accommodate changes elsewhere. |
| src/anick.c                                        | New                  | Claude designed and implemented this optional C code for replacing a section of GAP code in ResolutionAnick(). |
| gk/README                                          | New                  | Human designed with download instructions provided by Claude. |
| gk/resdriver.c                                     | New                  | Claude designed and implemented. |
| www/SideLinks/About/anick_resolution.html          | New                  | Written by Claude in response to a request for a short account of the Anick resolution suitable for the HAP manual. Improvement of the account involved many Human-Claude iterates. |
| configure                                          | New                  | Human designed. Claude implemented. |
| Makefile.in                                        | New                  | Human designed. Claude implemented. |
| AI_POLICY_README.md                                | New                  | Human written with typos corrected and file list compiled by Claude. |
| README.md                                          | Revised              | Human written with download instructions for Green and King's C code provided by Claude. |
|tutorial/ and doc/ | Revised | Generative AI (not necessarily Claude) has been used on github to correct typos, spelling mistakes, outdated output printouts and the like in the manual pages and tutorial pages.|
