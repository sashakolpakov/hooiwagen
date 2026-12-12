# The fresh degree-32 graph has squared minimum six

This calculation settles the minimum of the fixed degree-32 graph from the LLL selector experiment. All three successful basis columns are shortest vectors. The first shell also contains a vector outside the recovered binary sublattice. [Frozen selector](odd-graph-lll-control.md) · [Standalone C++20 replay](../../code/experiments/fresh_odd_graph_parity.cpp)

Write \(X^{32}=-1\), \(Z=X^2\), and \(a(Z)=1+Z+Z^2+Z^3+Z^4+Z^6+Z^9\). The numerator pair \((x,y)\) obeys \(y=a(Z)x\pmod2\) and \(Dy=Nx\pmod3\), where

\[
 w=1+X+X^3,\qquad D=\bar w,\qquad N=X^5(1+X^{16})w .
\]

Squared length is the sum of squared coefficients divided by six. The binary graph is doubly even and has distance eight on each of its two length-32 parity blocks. The replay checks all 65,536 binary words of one block. Also \(N\bar N+D\bar D=3w\bar w\), and the replay checks an inverse of \(D\) modulo three. Thus numerator energy is divisible by twelve. A single coefficient six gives energy 36, so it suffices to exclude energies 12 and 24.

Multiplication of both tracks by \(X\) allows the cheaper parity block \(u=(x_1,y_1)\) to occupy odd positions. The even block is \(v=(x_0,y_0)\), where \(x=x_0(Z)+Xx_1(Z)\) and likewise for \(y\). Over \(\mathbb F_3\), the 32 equations \(Dy=Nx\) determine \(v=Tu\). The replay computes the matrix on basis monomials, finds all 32 pivots, and verifies the product against the original equations.

At numerator cap 12, \(u\) costs at most six, so its binary residue vanishes. If \(u=0\), every entry of \(v\) is divisible by three. A nonzero binary residue then costs at least \(8\cdot9\), and a nonzero word with zero binary residue costs at least 36. The only other possibility for \(u\) is a single \(\pm2\). On either track the required opposite ternary residue has support 26, which exceeds the remaining budget eight.

At cap 24, \(u\) costs at most twelve. An all-even block has at most three entries \(\pm2\). A nonzero binary residue has weight eight or twelve. Its odd coordinates are \(\pm1\); weight eight permits one additional even coordinate \(\pm2\). The enumeration removes global negation and, for nonzero binary supports, uses one representative per simultaneous rotation by \(Z\). It enumerates all sign choices relative to the first odd coordinate.

Let \(S\) be the nonzero support of \(Tu\), and let \(C\) be a binary support for the opposite block. The exact cheapest squared coefficient length for these residues is

\[
 |S|+3|S\setminus C|+9|C\setminus S|.
\]

At a nonzero ternary site an even lift costs four and an odd lift one. At a zero site they cost zero and nine. After the lower bound \(|S|\) is applied, all 65,536 choices of \(C\) can be tested directly. At cap 24 the replay visits 20,864 nonzero all-even blocks, 250,880 signed weight-eight cases and 1,785,856 signed weight-twelve cases. Exactly 4,588 meet the ternary support bound. None meet the full budget. This proves squared minimum six.

The explicit word \((2D,2N)\) also attains six, since its numerator energy is \(4(3+6)=36\). Its first track is a unit modulo three, so it projects nontrivially to both odd factors of \(L/3A\). Neither component selects the native line \(3A/3L\). Thus this fixture has successful and unsuccessful shortest words for the native-line selection.
