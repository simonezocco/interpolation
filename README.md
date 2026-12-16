## How to build and run

The build folder is not in the repository. From the main folder of the repo:

    cmake -S . -B build        # creates the build if not present, reads the CMakeLists.txt and runs it preparing everything to compile (run it if I add a new library file or program)

    cmake --build build        # compiles the library, the tests and all the programs in run/src

    ctest --test-dir build     # runs all the tests (add -V to see the outputs)

After compiling:
- the tests are in build/tests/ (e.g. ./build/tests/test_grid_1d)
- my programs are in build/run/: every .cc file in run/src/myprogram.cc becomes ./build/run/myprogram

Remember:
- if I only change the code just cmake --build build
- if I add a new program in run/src/ or a library file, run cmake -S . -B build
- if something breaks, delete build/ and start again



## GaussKronrod vs Grid1D

**GaussKronrod**: integrates f directly. Best when f is cheap to evaluate and only a few
integrals are needed (PRO = I have no interpolation error).

**Grid1D** :piecewise Chebyshev–Lobatto grid with maps (identity, log, atanh, rescaled).
Evaluates f only at the grid nodes and computes the weights once, e.g.:
-   integrate: ∫ K f ≈ Σ_c V_c f_c
-   integrate_kernel: g(x_i) ≈ Σ_c M_ic f_c

Best when f is expensive, many integrals share the same kernel, or f is known only on the nodes

## Notes

- [Ogata quadrature for Hankel transforms](notes/ogata.md)