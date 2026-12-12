# Finding the same lattice in two different coordinate systems

**Alexander Kolpakov — Advent 2026**

A Gram matrix records the lengths and angles of a lattice basis. Change the basis and every entry of the matrix can change, even though the underlying lattice is the same. A new working paper gives a quantum algorithm for recovering an exact change of basis when the lattice comes from a random linear code. It always returns a correct match, and its expected running time is quasipolynomial in the dimension, up to the cost of handling the input numbers. [*Code Lattices Without Coordinates*](../../../../references/manuscript-editions/2026-12-12-layout/hidden-code-lattices/announcement-package/manuscript.pdf)

The random experiment has one draw. Choose a code uniformly among all codes of a fixed length and dimension over a prime field. Keep the integer vectors whose remainders belong to that code, then describe the resulting lattice in two different bases. The algorithm receives the two Gram matrices. Even the prime can be hidden. Its answer is a matrix the reader can verify by multiplication.

The difficulty is that a single Gram matrix can admit several plausible choices for the original coordinate grid. A classical test in dimension 16 made this visible. Each presentation had two candidate grids at the original scale. The first pairing failed. The second produced the change of basis exactly. The quantum algorithm uses the geometry of the code to bound how many choices it must search, including the costs of unusual codes. [Example and checks](../../../../references/manuscript-editions/2026-12-12-layout/hidden-code-lattices/announcement-package/manuscript.pdf#page=9)

The paper also gives a deterministic classical method with single-exponential average running time, settling a question posed by Biasse, Hostetler and Jaindungarwal. The quantum running time is a theorem. All reported numerical checks used classical computation. [Earlier question, §7](https://sacworkshop.org/SAC26/preproceedings/SAC2026_1-final42.pdf#page=20)
