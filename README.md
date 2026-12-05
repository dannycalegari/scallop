# scallop

Copyright 2012, 2013, 2014 by Alden Walker and Danny Calegari

Released under the GPL, version 3 (see `LICENSE`). 

See INSTALL for installation instructions.


## Background

scallop computes with surfaces in free groups and free products of
cyclic groups.  The appropriate background material is contained 
in [1] (for the -nonrigorous and -local modes), [2] (for -train and -tripod), and [3] (for -cyclic and -ball) 

The original version of scallop was written by Danny Calegari, implementing 
the algorithm described in [1], Chapter 4 to compute scl in free groups.  
The current version is a conglomeration of packages written by Alden Walker 
implementing pieces of [1], [2], and [3], all using the basic principle that 
surface maps into free groups factor through fatgraph maps, and we can 
usually produce these via linear programming.  The `-tripod` mode, added 
in 2026, computes the same bound as `-train -sup` much faster, using the 
tripod lemma of [2]; it was written by Claude, an AI model made by 
Anthropic, working with Danny Calegari.

Several modes compute with counting quasimorphisms.  For a reduced word w 
in a free group and a cyclically reduced element g, let C^w(g) be the 
number of positions in one period of the periodic word ...ggg... at which 
a copy of w begins (copies may overlap).  A *counting quasimorphism* is a 
linear combination of the functions C^w - C^{w^-1}; it is a homogeneous 
quasimorphism, and it extends to every element, and to chains, by 
conjugation invariance and linearity.  For each n, Q_n is the space of 
counting quasimorphisms of length at most n, that is, the span of the 
C^w - C^{w^-1} with w of length at most n.  It is finite dimensional, and 
contains the homomorphisms to R, which form the subspace H^1 (for 
instance C^a - C^A).  The defect D(phi) = sup |phi(gh) - phi(g) - phi(h)| 
is a norm on Q_n/H^1.  Homomorphisms vanish on a homologically trivial 
chain C, so phi(C)/2D(phi) is defined for phi in Q_n/H^1, and by Bavard 
duality its supremum over Q_n is a lower bound for scl(C).  This supremum 
is what `-train -sup` and `-tripod` compute.



## Installation

See the INSTALL file



## Executing scallop

scallop is run by choosing one of its main modes, and then 
providing more mode-specific arguments:

```
./scallop [-cyclic, -nonrigorous, -ball, -local, -train, -tripod, -hyp] <mode-specific arguments>
```

It is not necessary to explicitly give a mode, in which case 
scallop runs the rigorous `-cyclic` algorithm: `./scallop <arguments>` 
is the same as `./scallop -cyclic <arguments>`.  The original scallop 
algorithm for free groups, which is nonrigorous in general, is available 
as `-nonrigorous` (equivalently `-local` with no further options).

We discuss the modes separately.  In all cases, giving no 
option-specific arguments will cause scallop to output a list of 
possible options and descriptions.  In an effort 
to produce a timeless document, we'll only discuss the options that 
are non-obvious or particularly important.  

In all modes, the option -v[n] is available, which gives verbose debug 
information.  The optional integer n says how much: default output (1), 
verbose output (2), really verbose (3), and so verbose you probably don't 
want it (4).

The modes that solve linear programs accept -m<solver> to choose the solver: 
GLPK, GIPT (GLPK's interior point method), HIGHS and HIGHSIPT (the dual simplex 
and the interior point method of HiGHS, if scallop was built with it; see 
INSTALL.md), GUROBI (if scallop was built with it), and EXLP (exact rational 
arithmetic, which is slow).  The default is GLPK, except that `-cyclic` uses 
HIGHSIPT when scallop was built with HiGHS.  For example, 
`./scallop -cyclic -mGLPK <chain>`.

  ### A note on speed
  
  The modes solve linear programs of very different sizes.  For a chain 
  of total length n in a free group of rank k, the original algorithm 
  (`-nonrigorous`) has a variable for each polygon with at most 2k sides, 
  so its linear program has O(n^{2k}) variables.  The rigorous `-cyclic` 
  needs only the O(n^2) rectangles and O(n^3) triangles, so its linear 
  program has O(n^3) variables in every rank.  Asymptotically, -cyclic is 
  polynomial time in the length, rank, and orders of the finite factors.

  The solver matters as much as the size.  These linear programs are very 
  degenerate, which slows the simplex method down, and the interior point 
  method of HiGHS is much faster on them; it is the default for -cyclic when 
  scallop is built with HiGHS.  In tests on random words, -cyclic with HiGHS 
  took about 5 seconds at length 64 and 80 seconds at length 128 in rank 2, 
  and 2 to 3 seconds at length 64 in ranks 3 and 4.  With GLPK, -cyclic 
  already took more than a minute at length 48 in rank 2.  The nonrigorous 
  algorithm is fast for short chains in small rank (4 seconds at length 64 
  in rank 2), but it took 22 seconds at length 64 in rank 3, and more than 
  five minutes at length 96 in rank 2 and at length 64 in rank 4.

  Except with EXLP, the linear program is solved in floating point, and 
  scallop reports a nearby fraction; see the caveat about exactness under 
  the default mode below.

  For sup phi(C)/2D(phi), `-tripod` is much faster than the original 
  linear program of `-train -sup`.  Its variables are the coordinates of 
  Q_l/H^1, where l is the length given to `-tripod` (there are 35, 107 and 
  323 of them for l = 4, 5, 6 in rank 2), however long the chain is, and 
  the tripod inequalities are added only as they are needed.
  
  Gurobi is significantly faster than GLPK, so if possible, it's 
  worthwhile getting the free academic license; HiGHS is a free and open 
  source alternative.  (`-tripod` always uses GLPK, together with exact 
  arithmetic.)


  ### default (no mode specified) 
  
  ```
  ./scallop [options] [group] chain 
  ```

  With no mode specified, scallop runs `-cyclic` (see below), which is rigorous.

  **A caveat about exactness.**  "Rigorous" means that the linear program 
  scallop sets up has exactly scl as its optimal value.  But by default this 
  linear program is solved *numerically*, in floating point (by HiGHS or GLPK), 
  and scallop reports a fraction close to the floating point answer.  This 
  fraction is usually the exact value, but it is not certified, and when the 
  answer has a large denominator (in the tens of thousands, say) it may be 
  wrong.  For an exact answer, use the option `-mEXLP`, which solves the same 
  linear program in exact rational arithmetic (with GMP).  It is much slower, 
  but its answer is the exact optimum:
  ```
  $ ./scallop -cyclic -mEXLP abAAABBB aa bb
  scl_{a*b}( 1abAAABBB 1aa 1bb ) = 3/4 = 0.75
  ```
  (The `-tripod` mode is different: it certifies its answer in exact arithmetic.)
  If the group is omitted, it is the free group on the letters in the chain.
  Examples:
  
  ```
  $ ./scallop abAB
  scl_{a*b}( 1abAB ) = 1/2 = 0.5
  
  $ ./scallop abAAABBB aa bb
  scl_{a*b}( 1abAAABBB 1aa 1bb ) = 3/4 = 0.75
  ```

  ### `-nonrigorous`
  
  ```
  ./scallop -nonrigorous chain 
  ```

  Examples:
  
  ```
  $ ./scallop -nonrigorous abAB
  scl( abAB ) = 1/2 = 0.5
  
  $ ./scallop -nonrigorous AbaaBAAABabAAbAAABBBBaaababbabaBaabbABBA
  scl( AbaaBAAABabAAbAAABBBBaaababbabaBaabbABBA ) = 245/146 = 1.67808
  ```

  This is the original scallop algorithm, the same as `-local` with no further 
  options: it computes in a free group with the maximum fatgraph 
  valence set to 2*rank.  This is nonrigorous (but generically correct, and 
  experimentally accurate with probability more than 0.95 for words of 
  length up through 100ish ).  In some cases, this mode can fail:
  
  ```
  $ ./scallop -nonrigorous abAAABBB aa bb
  No feasible solution found
  ```

  This is because a fatgraph bounding this chain must have valence at least 5.  
  The default (rigorous) mode gives the answer:
  ```
  $ ./scallop abAAABBB aa bb
  scl_{a*b}( 1abAAABBB 1aa 1bb ) = 3/4 = 0.75 
  ```

  ### `-cyclic`
  
  ```
  ./scallop -cyclic [options] [group] chain
  ```

  Examples: 
  
  ```
  $ ./scallop -cyclic a0b0 abAB
  scl_{a*b}( 1abAB ) = 1/2 = 0.5
  
  $ ./scallop -cyclic a0b0 abAAABBB aa bb
  scl_{a*b}( 1abAAABBB 1aa 1bb ) = 3/4 = 0.75
  
  $ ./scallop -cyclic a3b2 ab
  scl_{(a/3a)*(b/2b)}( 1ab ) = 1/12 = 0.0833333
  
  $ ./scallop -cyclic -mGUROBI a10b7 ab
  scl_{(a/10a)*(b/7b)}( 1ab ) = 53/140 = 0.378571
  
  $ ./scallop -cyclic -C a0b0 abAABB ab
  cl_{a*b}(1abAABB 1ab ) = 1 = 1
  
  $ ./scallop -cyclic -C a0b0c0 abcAABBCC abc
  cl_{a*b*c}(1abcAABBCC 1abc ) = 2 = 2

  $ ./scallop -cyclic -r 1,2,-1,-2 3,4,-3,-4 5,6,-5,-6 7,8,-7,-8 9,10,-9,-10 11,12,-11,-12 13,14,-13,-14 15,16,-15,-16 17,18,-17,-18 19,20,-19,-20 21,22,-21,-22 23,24,-23,-24 25,26,-25,-26 w2,27,28,-27,-28
  ```

  The 'raw' mode `-r` lets you compute in groups with more than 26 factors.

  The `-cyclic` mode computes scl and cl in free products of cyclic groups.  
  The group string lists the generators and their orders (0 means infinite).  
  The option -C causes scallop to compute commutator length.  This involves 
  an integer programming problem, which is far harder than the linear programming 
  problem used to compute scl.  
  The option -m[solver] chooses the solver: the default is the interior point 
  method of HiGHS (HIGHSIPT) if scallop was built with HiGHS, and GLPK otherwise; 
  GUROBI needs to be compiled in.  EXLP uses GMP for exact solutions; it is 
  slow, but its answers are exact, in free products with finite factors as well.  
  The other solvers work in floating point: see the caveat about exactness under 
  the default mode above.   
  
  ### `-ball`
  
  ```
  ./scallop -ball [options] filename [group] chain1 , chain2
  ```

  Examples:
  
  ```
  $ ./scallop -ball test.eps abAB , abAABB ab
  Drew ball to file
  
  $ ./scallop -ball -mGUROBI test.eps a5b3 abAB , abAABB ab
  Drew ball to file
  ```

  The `-ball`` mode computes the scl norm ball in the subspace of B_1^H spanned 
  by the given chains.  It defaults to using `-mEXLP` as the solver to avoid 
  rounding errors.  However, to compute a ball in a group with finite cyclic 
  factors, the user must specify `-mGLPK` or `-mGUROBI`.  scallop will 
  write an eps file to whatever filename is specified.
  
  Theoretically, the algorithm can produce the ball in any dimension and 
  output the result as a polyhedron in CDD format (see http://www.inf.ethz.ch/personal/fukudak/cdd_home/).
  However, CDD output is not currently implemented, so the only 
  possibility is a 2d ball output to an eps file.
  
  Make sure to include the output file name!  Omitting it will 
  almost certainly cause scallop to crash (it will assume the first word in 
  the chain is the output file name, which will probably render the rest 
  not homologically trivial).  Also, the commas are necessary!
  
  
  
  ### `-local`
  
  ```
  ./scallop -local [options] chain
  ```

  Examples:
  
  ```
  $ ./scallop -local abAAABBB aa bb
  scl = 3/4 = 0.75
  
  $ ./scallop -local -f abAAABBB aa bb
  No feasible solution found
  
  $ ./scallop -local -p4 abAB
  scl = 1/2 = 0.5
  
  $ ./scallop -local -p4 -e abAB
  Feasible solution found
  
  $ ./scallop -local -p4 abcdABCD
  No feasible solution found
  
  $ ./scallop -local -p8 abcdABCD
  scl = 3/2 = 1.5
  
  $ ./scallop -local -ff1 abAB baBA a.ab.bAABB
  scl = 1/2 = 0.5
  
  $ ./scallop -local -ff1 abAB a.ab.bAABB
  No feasible solution found
  ```

  The -local option searchs for fatgraphs in a free group bounding the chain 
  which have the desired local properties.  The typical options are:
  -f requires that the result be Stallings folded
  -e only checks whether the surface exists, but does not find it (this is faster)
     (this is accomplished by optimizing the function 0 rather than -chi)
  -pn only searches for fatgraphs whose valence is at most n
  -ffn only searches for surfaces whose f-vertices are isolated (see [2]) and 
       partial^- doesn't touch itself, where n is the number of words in 
       partial^-, and the f-vertices in the rest are marked with periods, 
       as indicated above.
  -v[n]: verbose output (level n)
	-y: check if the chain is polygonal (overrides -f,-ff,-p)
       

  
  
  ### -train
  
  ```
  ./scallop -train [-sup, -scl] length chain
  ```

  Examples:
  
  ```
  $ ./scallop -train 3 abAABB ab
  scl( abA bAA AAB ABB BBa Bab aba bab ) = 1/2 = 0.5
  
  $ ./scallop -train -sup 3 abAABB ab
  Note: -train -sup now runs the tripod algorithm (./scallop -tripod)
  sup_{Q_3} phi(C)/2D(phi) = 1/2 = 0.5

  $ ./scallop -train 4 abAABB ab
  scl( abAA bAAB AABB ABBa BBab BabA abab baba ) = 2/3 = 0.666667  
  
  $ ./scallop -train  -mGUROBI 4 abAAABBB aa bb
  scl( abAA bAAA AAAB AABB ABBB BBBa BBab BabA 2aaaa 2bbbb ) = 3/4 = 0.75
  
  $ ./scallop -train -sup 4 abAAABBB aa bb
  Note: -train -sup now runs the tripod algorithm (./scallop -tripod)
  sup_{Q_4} phi(C)/2D(phi) = 2/3 = 0.666667
  ```

  The `-train` mode computes with traintracks (see [2]).  If the length 
  specified is n, then it finds a minimal surface bounding the set 
  of length n words contained in the given chain.  It can also find 
  the supremum of phi(C)/2D(phi) over all counting quasimorphisms phi, 
  by giving the -sup option.  This is now computed by the much faster 
  algorithm of the `-tripod` mode below, which gives the same value exactly 
  (except with -w, -L or -mat, which still use the original linear program).  
  Note that this can certify an extremal quasimorphism.
  
  The -train mode has several other technical options for finding surfaces 
  that bound w - phi(w) for a collection of words w and counting quasi phi.  
  These ideas are discussed in [2].


  ### -tripod

  ```
  ./scallop -tripod [-v[n]] [-f] length chain
  ```

  Examples:

  ```
  $ ./scallop -tripod 3 abAABB ab
  sup_{Q_3} phi(C)/2D(phi) = 1/2 = 0.5

  $ ./scallop -tripod 4 abAAABBB aa bb
  sup_{Q_4} phi(C)/2D(phi) = 2/3 = 0.666667

  $ ./scallop -tripod 5 abABaBBBAbbb
  sup_{Q_5} phi(C)/2D(phi) = 2/3 = 0.666667
  ```

  The `-tripod` mode computes the same number as `-train -sup`: the supremum 
  of phi(C)/2D(phi) over the homogeneous counting quasimorphisms phi of 
  length at most `length`, for a homologically trivial chain C in a free 
  group.  By Bavard duality this is a lower bound for scl(C).  It uses the 
  tripod lemma of [2]: for phi in Q_n, the defect D(phi) is twice the 
  maximum of phi on the boundaries of the tripods of length n-1.  So the 
  supremum is half the maximum of phi(C) over Q_n/H^1, subject to one 
  linear inequality for each tripod.  The inequalities are generated as 
  they are needed, by a search for the most violated one, and the linear 
  program is solved in floating point with GLPK.

  The answer is then certified in exact arithmetic.  The final basis is 
  solved exactly (by p-adic lifting), and scallop checks that the 
  resulting point satisfies every tripod inequality and that the dual 
  multipliers are nonnegative, so that they bound the optimum.  If a check 
  fails, it repairs the basis, or falls back to an exact linear program.  
  The answer is printed only when an exact lower bound and an exact upper 
  bound agree.  The option -f skips the certification, and -v3 also prints 
  an extremal quasimorphism, normalized to have defect 1.

  For the chain abABaBBBAbbb, `-tripod` takes a fraction of a second up 
  to length 5, about ten seconds at length 6 and a few minutes at length 7; 
  the original `-train -sup` had not finished at length 5 after two hours.  
  The number of tripods grows quickly with the length and with the rank of 
  the free group.

  The `-tripod` mode was written in 2026 by Claude, an AI model made by 
  Anthropic, working with Danny Calegari.

  

## TODO / Troubleshooting

There are several pieces of scallop that aren't implemented.  A user 
encountering these issues *should* find that scallop explains itself and 
then exits, but it is possible that scallop will simply crash.

Make sure the options are correctly specified!  Often, a missing option 
will cause scallop to misinterpret what the chain is, which usually 
causes it to crash.

Missing pieces:
 - -cyclic should have the capability to output a fatgraph file 
 - -ball should be able to output an arbitrary dimensional ball
 - -ball should be able to write an eps or povray file for a 3d ball



## References

[1] D. Calegari. scl. MSJ Memoirs, 20. Mathematical Society of Japan, Tokyo, 2009.

[2] D. Calegari and A. Walker. Surface subgroups from linear programming. Duke Math. J. 164 (2015), no. 5, 933-972. arXiv:1212.2618

[3] A. Walker, Stable commutator length in free products of cyclic groups, Experimental Math 22 (2013), no. 3, 282-298.
