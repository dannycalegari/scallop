## cmake

Something like the following should work, assuming that you have GMP and GLPK locatable.

```
cmake -B build -S .
cmake --build build
cmake --install --prefix=install
```

You should get an `install` subdirectory with a library and a `scallop` executable under `bin`.

One way to satisfy the dependencies is to install conda/mamba, say from https://github.com/conda-forge/miniforge, and then
```
mamba create -n scallop-build cmake gmp glpk highs
```
(`highs` is optional; see below.)

To run `scallop`, you may find that you need to `export LD_LIBRARY_PATH=${LD_LIBRARY_PATH}:${CONDA_PREFIX}/lib` so that the executable can find the glpk shared libary.  On MacOS, the environment variable is `DYLD_LIBRARY_PATH`.  Hopefully, the cmake now prefers the static libraries.

### macOS with Homebrew

On a Mac, Homebrew (https://brew.sh) provides all the dependencies:
```
brew install cmake gmp glpk highs
cmake -B build -S . -DCMAKE_PREFIX_PATH=$(brew --prefix)
cmake --build build
```
The executable is `build/scallop`.  On a Mac with Apple silicon, use the native Homebrew in 
`/opt/homebrew`, so that scallop and its libraries are native arm64 programs.  Programs and 
libraries built for Intel Macs (for example by an Intel Homebrew in `/usr/local`) run on 
Apple silicon only through Rosetta 2, which is slower and may not be available in future 
versions of macOS.  If both are installed, add `-DCMAKE_IGNORE_PREFIX_PATH=/usr/local` to 
the configure line, so that cmake does not pick up Intel libraries.

### The HiGHS solver

HiGHS (https://highs.dev) is a fast, free and open source linear programming solver.  If 
cmake finds it (it is called `highs` in Homebrew and in conda-forge), scallop is built with 
it, and every mode accepts `-mHIGHS` (the dual simplex method) and `-mHIGHSIPT` (the 
interior point method, followed by crossover to a basic solution).  To build without it, add 
`-DUSE_HIGHS=OFF` to the configure line.  The makefiles below do not build with HiGHS.

### Using gurobi with cmake

Maybe the following will work?  Edit the configure line:
```
cmake -B build -S . -DUSE_GUROBI=1
```


## With makefiles

To install, you should be able to simply type:

make

Note that scallop requires the development libraries for GLPK and GMP.  
On linux or OSX, these should be available through any package manager 
(say, fink, on OSX).  

Gurobi (http://www.gurobi.com/) is a state-of-the-art proprietary 
linear/integer programming solver.  It is often far faster than GLPK or 
EXLP, and they offer a free academic license.  Scallop supports using 
Gurobi as a solver: to use Gurobi, edit the GURDIR path in the makefile 
to point to your Gurobi directory.  You may also need to edit the 
GURLIB line to make it the appropriate version.  Then to compile, run 

make scallop_with_gurobi

To test, you can run ./scallop -mGUROBI abAB, which should give you 0.5.
