# scallop

scallop computes stable commutator length (scl) in free groups and in free 
products of cyclic groups, by linear programming.  It also computes lower 
bounds for scl from counting quasimorphisms, commutator length, and unit 
balls of the scl norm.

Copyright 2012, 2013, 2014, 2026 by Alden Walker and Danny Calegari.  The 
changes and additions of 2026 were written by Claude, an AI model made by 
Anthropic, under Danny Calegari's supervision.

Released under the GPL, version 3 (see `LICENSE`).  To cite scallop, see 
`CITATION.cff`.


## Background

The *stable commutator length* of an element g of the commutator subgroup 
of a group G is scl(g) = lim cl(g^n)/n, where cl is commutator length.  It 
extends to *chains*, finite formal sums of elements, that are 
null-homologous.  By Bavard duality, scl(C) is the supremum of 
phi(C)/2D(phi) over the homogeneous quasimorphisms phi on G, where D(phi) 
is the defect.  For background on scl, see [1].

scallop computes with surfaces in free groups and in free products of 
cyclic groups.  It uses the principle that maps of surfaces to such groups 
factor through fatgraph maps, which can usually be found by linear 
programming.

Maximizing phi(C)/2D(phi) over certain classes of quasimorphisms phi gives 
interesting lower bounds on scl.  One important family of quasimorphisms 
are the *counting quasimorphisms*, defined as follows.  For a reduced word w 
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
duality its supremum over Q_n is a lower bound for scl(C).



## Installation

scallop needs a C++ compiler, CMake (version 3.23 or later), and the 
libraries GMP and GLPK.  HiGHS, a free linear programming solver, is optional 
but recommended: with it, the default mode is much faster (see the note on 
speed below).  On a Mac with Homebrew, for example:
```
brew install cmake gmp glpk highs
cmake -B build -S . -DCMAKE_PREFIX_PATH=$(brew --prefix)
cmake --build build
```
The executable is `build/scallop`; the examples below run it as `./scallop`. 
See `INSTALL.md` for other ways to install the dependencies (conda/mamba), for 
Macs with Apple silicon, for building with Gurobi, and for the older makefiles.



## Quick start

Words are written in the generators a, b, c, ..., with capital letters for 
their inverses, so that `abAB` is the commutator of a and b.  A chain is a 
list of words, each with an optional integer weight.  With no mode, scallop 
computes scl in the free group on the letters that appear:
```
$ ./scallop abAB
scl_{a*b}( 1abAB ) = 1/2 = 0.5

$ ./scallop 2abAB
scl_{a*b}( 2abAB ) = 1 = 1

$ ./scallop abAAABBB aa bb
scl_{a*b}( 1abAAABBB 1aa 1bb ) = 3/4 = 0.75
```
These answers are exact (see "Rigour and exactness" below).  To compute in a 
free product of cyclic groups, give the group first, as the generators and 
their orders, with 0 for infinite order:
```
$ ./scallop a3b2 ab
scl_{(a/3a)*(b/2b)}( 1ab ) = 1/12 = 0.0833333
```
To compute commutator length instead, use `-C`; this solves an integer 
program, which is much harder:
```
$ ./scallop -C abAB
cl_{a*b}(1abAB ) = 1 = 1
```
To compute the supremum of phi(C)/2D(phi) over all phi a sum of counting 
quasimorphisms of length at most n, use `-tripod n`.  Hence (for example) 
taking n=4:
```
$ ./scallop -tripod 4 abAABB ab
sup_{Q_4} phi(C)/2D(phi) = 2/3 = 0.666667
```
Run `./scallop` with no arguments for the list of modes, and 
`./scallop <mode> -h` for the options of each.


## Rigour and exactness

Two separate questions matter for each mode: whether the linear program it 
sets up has the right optimal value, and whether that linear program is 
solved exactly.

- **`-cyclic`, the default.**  The linear program has exactly scl as its 
  optimal value [3], so the method is rigorous.  It is solved numerically, in 
  floating point (by HiGHS or GLPK), and then scallop *certifies* the answer.  
  It recomputes the final basis of the solution in exact rational 
  arithmetic, and checks exactly that the solution is feasible, which gives 
  an admissible surface and so an upper bound, and that it is optimal, which 
  gives a matching lower bound.  So the fraction printed is the exact value 
  of scl.  If the certification fails, which has not happened in our tests, 
  scallop prints a warning, and the fraction may then be wrong.  The option 
  `-mEXLP` instead solves the linear program in exact rational arithmetic 
  from the start, which is much slower; the option `-f` skips the 
  certification.  Certification needs the final basis, so it is not 
  available with the solvers GIPT (GLPK's interior point method) and GUROBI.
- **`-tripod`.**  The answer is certified in exact arithmetic in the same way.  
  With `-f`, it is computed in floating point only.
- **`-C`** (commutator length, in `-cyclic`) solves an integer program in 
  floating point, and is not certified.
- **`-nonrigorous` and `-local`.**  The linear program uses only polygons with 
  a bounded number of sides, so its optimal value is in general only an upper 
  bound for scl, though it is usually equal to it.  It is solved in floating 
  point and not certified, unless `-mEXLP` is given.
- **`-ball`.**  Each linear program is certified in exact arithmetic in the 
  same way, so the ball is exact.  With `-f`, it is computed in floating 
  point only; `-mEXLP` solves exactly from the start.


## The modes

scallop is run by choosing a mode and then giving that mode's arguments:
```
./scallop [-cyclic, -nonrigorous, -local, -tripod, -ball] <mode-specific arguments>
```
With no mode, scallop runs `-cyclic`: `./scallop <arguments>` is the same as 
`./scallop -cyclic <arguments>`.  Running a mode with `-h` lists all its 
options; here we discuss only those that are non-obvious or particularly 
important.  In all modes, the option `-v[n]` gives verbose output, and the 
integer n says how much: quiet (0), default output (1), verbose output (2), 
really verbose (3), and so verbose you probably don't want it (4).

### `-cyclic`
```
./scallop -cyclic [options] [group] chain
```
Examples:
```
$ ./scallop -cyclic abAB
scl_{a*b}( 1abAB ) = 1/2 = 0.5

$ ./scallop -cyclic a3b2 ab
scl_{(a/3a)*(b/2b)}( 1ab ) = 1/12 = 0.0833333

$ ./scallop -cyclic a10b7 ab
scl_{(a/10a)*(b/7b)}( 1ab ) = 53/140 = 0.378571

$ ./scallop -cyclic -C abABabAB
cl_{a*b}(1abABabAB ) = 2 = 2

$ ./scallop -cyclic -r 1,2,-1,-2 3,4,-3,-4 w2,5,6,-5,-6
scl_{a*b*c*d*e*f}( 1[1,2,-1,-2] + 1[3,4,-3,-4] + 2[5,6,-5,-6]) = 2 = 2
```
The `-cyclic` mode computes scl and commutator length in free products of 
cyclic groups [3].  The group string lists the generators and their orders, 
with 0 for infinite order; if it is omitted, the group is the free group on 
the letters of the chain.  The chain must be null-homologous (in a free 
product of finite cyclic groups every chain is); otherwise scallop says so.  
Words of finite order (powers of a generator of finite order) are 0 in 
B_1^H, so scallop drops them from the chain.

- `-C`: commutator length instead of scl.  This solves an integer program, 
  which is far harder than the linear program for scl, and it works only for 
  a single word.
- `-m<solver>`: the linear programming solver (see "Solvers and speed" 
  below).  The default is the interior point method of HiGHS if scallop was 
  built with it, and GLPK otherwise; `-mEXLP` solves exactly.
- `-f`: floating point only, skipping the exact certification (see "Rigour 
  and exactness").
- `-L <filename>`: write the linear program to the files `<filename>.A`, `.b` 
  and `.c`, as described when it runs.
- `-l`: use fewer triangles.  This is faster, but then the answer is in 
  general only an upper bound for scl, as with `-nonrigorous`.
- `-r`: "raw" input, for groups with more than 26 factors.  The group string 
  has the form `G0,1,2,2` (four factors, of orders infinity, 1, 2 and 2), and a 
  word has the form `w2,1,2,-1,-2` (2abAB; the weight is optional).  
  Generators are numbered from 1, and there are no spaces.


### `-nonrigorous` and `-local`
```
./scallop -nonrigorous chain
./scallop -local [options] chain
```
Examples:
```
$ ./scallop -nonrigorous abAB
scl( abAB ) = 1/2 = 0.5

$ ./scallop -nonrigorous AbaaBAAABabAAbAAABBBBaaababbabaBaabbABBA
scl( AbaaBAAABabAAbAAABBBBaaababbabaBaabbABBA ) = 245/146 = 1.67808

$ ./scallop -nonrigorous abAAABBB aa bb
No feasible solution found
```
The `-nonrigorous` mode is the original scallop algorithm for free groups 
[1, Chapter 4], and `-local` with no options is the same.  It looks for 
fatgraphs bounding the chain whose vertices have valence at most 2*rank.  In 
general this gives only an upper bound for scl (see "Rigour and exactness"), 
but it is generically correct, and experimentally correct with probability 
more than 0.95 for words of length up to about 100.  It can fail: a fatgraph 
bounding abAAABBB + aa + bb must have a vertex of valence at least 5, so it 
finds no solution in rank 2, while the default mode gives scl = 3/4.

The `-local` mode searches for fatgraphs in a free group, bounding the chain, 
with prescribed local properties:
```
$ ./scallop -local -p4 abAB
scl( abAB ) = 1/2 = 0.5

$ ./scallop -local -p4 -e abAB
Feasible solution found

$ ./scallop -local -p4 abcdABCD
No feasible solution found

$ ./scallop -local -p8 abcdABCD
scl( abcdABCD ) = 3/2 = 1.5

$ ./scallop -local -ff1 abAB baBA a.ab.bAABB
scl( abAB baBA aabbAABB ) = 1/2 = 0.5

$ ./scallop -local -ff1 abAB a.ab.bAABB
No feasible solution found
```
- `-pn`: only fatgraphs whose vertices have valence at most n.
- `-f`: only Stallings folded fatgraphs.
- `-ffn`: only surfaces whose f-vertices are isolated (see [2]) and whose 
  partial^- doesn't touch itself, where n is the number of words in 
  partial^-, which must come first; the f-vertices in the rest are marked 
  with periods, as above.
- `-e`: only decide whether a surface exists, without finding an optimal one.  
  This is faster: it optimizes 0 instead of -chi.
- `-y`: check whether the chain is polygonal (`-Y`: without the folded 
  restriction).
- `-o <filename>`: write the fatgraph found to the file.


### `-tripod`
```
./scallop -tripod [options] n chain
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
The `-tripod` mode computes the supremum of phi(C)/2D(phi) over Q_n, the 
counting quasimorphisms of length at most n (see "Background"), for a 
homologically trivial chain C in a free group; this is a lower bound for 
scl(C).  It uses the tripod lemma of [2].  A *tripod* of length n-1 is a 
triple of reduced words x, y, z of length n-1 with distinct first letters, 
and its boundary is the chain of (non-cyclic) words Xy + Yz + Zx, where X is 
the inverse of x.  For phi in Q_n, the defect D(phi) is twice the maximum of 
phi on the boundaries of the tripods of length n-1.  So the supremum is half 
the maximum of phi(C) over Q_n/H^1, subject to one linear inequality for each 
tripod.  scallop generates these inequalities as they are needed, by 
searching for the most violated one, and solves the linear programs in 
floating point with GLPK.  It then certifies the answer in exact arithmetic 
(see "Rigour and exactness").

- `-f`: floating point only, skipping the certification.
- `-v3`: also print an extremal quasimorphism, normalized to have defect 1, as 
  a sum of terms t_w (C^w - C^{w^-1}).

For the chain abABaBBBAbbb, `-tripod` takes a fraction of a second up to 
n = 5, about 8 seconds at n = 6 and a few minutes at n = 7.  The number of 
tripods grows quickly with n and with the rank of the free group.


### `-ball`
```
./scallop -ball [options] filename [group] chain1 , chain2
```
Examples:
```
$ ./scallop -ball ball.eps abAB , abAABB ab
Drew ball to file

$ ./scallop -ball ball.eps a5b3 abAB , abAABB ab
Drew ball to file
```
The `-ball` mode computes the unit ball of the scl norm in the plane spanned 
by two homologically trivial chains, and draws it to an eps file.  The 
picture shows the boundary of the ball, with its vertices and the points 
where it crosses the axes labelled by their coordinates in the basis chain1, 
chain2.  In the first example the ball is a hexagon with vertices 
±(2/3, 4/3), ±(3, -1) and ±(2, -2), and it crosses the axes at ±(2, 0) and 
±(0, 3/2), since scl(abAB) = 1/2 and scl(abAABB + ab) = 2/3.  In the second 
example, in Z/5 * Z/3, it is a hexagon with vertices ±(6, 0), ±(2, 2) and 
±(2, -2).

A word of weight n is entered as n copies of the word, so large weights make the 
linear programs large.

scallop computes the ball one quadrant at a time, with the same kind of 
linear program as `-cyclic`.  It starts from the points where the ball 
crosses the axes.  For each segment between two known points of the 
boundary, it minimizes scl on the line through them; if the minimum is less 
than 1, the minimizing point is a new vertex and the segment is split there.

The linear programs are solved in floating point with HiGHS (GLPK if 
scallop was built without HiGHS), and each one is then certified in exact 
arithmetic, as in `-cyclic` (see "Rigour and exactness"): its optimal 
value, and the optimal point from which a new vertex is read, are computed 
exactly from the final basis and checked.  So the ball is exact.  If a 
linear program cannot be certified, or its coefficients become too large 
for the solver (this can happen when the vertices have very complicated 
coordinates), scallop stops and says so.

- `-mEXLP`: solve every linear program in exact rational arithmetic, which 
  is much slower.
- `-f`: floating point only, skipping the certification; the vertices are 
  then fractions guessed from the floating point solutions.

Both examples take about a tenth of a second.  For the chains 
AbaabAB + baBa + bA and abABBBa + aBAbbAb + Baa in Z/5 * Z/3, `-ball` 
takes about 14 seconds.

There must be exactly two chains, separated by a comma, and each must be 
homologically trivial.  Words of finite order are ignored, since they are 
0 in B_1^H.  If scl vanishes somewhere in the plane of the two chains (for 
instance if one chain is a word plus a conjugate of its inverse), the ball 
is not bounded, and scallop says so.


## Solvers and speed

The modes that solve linear programs accept `-m<solver>`:

- `GLPK`: the simplex method of GLPK.
- `GIPT`: the interior point method of GLPK.
- `HIGHS` and `HIGHSIPT`: the dual simplex method and the interior point 
  method (with crossover) of HiGHS, if scallop was built with it (see 
  INSTALL.md).
- `GUROBI`: Gurobi, if scallop was built with it; it needs a licence.
- `EXLP`: exact rational arithmetic, which is slow.

The default is HIGHSIPT for `-cyclic` and `-ball` (GLPK if scallop was built 
without HiGHS), and GLPK for `-nonrigorous` and `-local`; `-tripod` always 
uses GLPK.  The exact certification (see "Rigour and exactness") needs the 
final basis, so it works with GLPK, HIGHS and HIGHSIPT, but not with GIPT or 
GUROBI.

The modes solve linear programs of very different sizes.  For a chain of 
total length n in a free group of rank k, `-nonrigorous` has a variable for 
each polygon with at most 2k sides, so its linear program has O(n^{2k}) 
variables.  `-cyclic` needs only the O(n^2) rectangles and O(n^3) 
triangles, so its linear program has O(n^3) variables in every rank, and it 
runs in time polynomial in the length, the rank and the orders of the 
finite factors.  The variables of the linear program of `-tripod` are the 
coordinates of Q_n/H^1, where n is the length given to `-tripod` (there are 
35, 107 and 323 of them for n = 4, 5, 6 in rank 2), however long the chain 
is, and the tripod inequalities are added only as they are needed.

The solver matters as much as the size.  These linear programs are very 
degenerate, which slows the simplex method down, and the interior point 
method of HiGHS is much faster on them.  Times for random words, on a 
laptop (Apple silicon, native build):

| rank | length | `-cyclic` (HiGHS) | `-nonrigorous` |
|------|--------|-------------------|----------------|
| 2    | 64     | 5 s               | 4 s            |
| 2    | 96     | 36 s              | more than 5 min |
| 2    | 128    | 83 s              | more than 5 min |
| 3    | 64     | 3 s               | 22 s           |
| 3    | 96     | 22 s              | more than 5 min |
| 4    | 64     | 2 s               | more than 5 min |

With GLPK, `-cyclic` already takes more than a minute at length 48 in rank 
2.  The exact certification adds at most a tenth of a second, even at 
length 128, and it matters: for five of the six words in the table, the 
fraction guessed from the floating point answer was wrong (for the word of 
length 64 in rank 2, 6397/3135 instead of 137057/67168).


## Troubleshooting and missing pieces

The options come first, then (for `-ball`) the file name, then the group 
string if there is one, and then the chain.  A missing or misplaced 
argument is usually read as part of the chain, which can give confusing 
results.  `-cyclic`, `-tripod` and `-ball` say so when a chain is not 
homologically trivial; `-nonrigorous` and `-local` just report that no 
feasible solution was found.

Missing pieces:
- `-cyclic -o`, which should write a minimal surface as a fatgraph, is not 
  implemented: the option is accepted, but nothing is written.  (`-o` in 
  `-nonrigorous` and `-local` does write the fatgraph found.)
- `-ball` draws only two-dimensional balls, as eps files; `-P`, which should 
  write the ball in CDD format, is not implemented.


## References

[1] D. Calegari. scl. MSJ Memoirs, 20. Mathematical Society of Japan, Tokyo, 2009.

[2] D. Calegari and A. Walker. Surface subgroups from linear programming. Duke Math. J. 164 (2015), no. 5, 933-972. arXiv:1212.2618

[3] A. Walker, Stable commutator length in free products of cyclic groups, Experimental Math 22 (2013), no. 3, 282-298.
