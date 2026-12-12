# Selecting a shortest line from four nonminimum anchors

At \(n=64,p=70657,\omega=315\), all 129 single-anchor lines and all 16,510 regular lines in the earlier ordered-pair construction missed the 21 shortest rotation orbits. Pairing two independently constructed sublines recovers three of these orbits, each at squared length five. The broader rule was developed after inspecting the failed input and its incidence pattern. The replay constructs its entire menu from \(p,\omega\), and uses no supplied minimum or successful indices. [Six-input higher-energy test](TWO_ANCHOR_GRADE_FIVE.md)

As before, \(K=F+XF\), \(Y=X^2\), \(E=\mathbb Q(Y^2)\), and \(\tau Y=-Y\). Each pair \(v,w\) of \(F\)-independent anchors gives the projective \(E\)-subline of \(Ev+Ew\). Its defining equation is the binary Hermitian equation in the [conductor line readout](HERMITIAN_WALK_LINES.md). Two distinct sublines have at most two common \(F\)-lines. Indeed eliminate the norm term between their two independent \(E\)-valued equations on a slope \(z\); the remaining affine equation and quadratic give all points, including the separate infinity chart. Coincident sublines supply no distinguished line and are skipped. Thus an input pool of \(N\) anchors supplies \(O(N^4)\) exact candidate lines by bounded-degree field arithmetic before the original child searches. Their price can be quasipolynomial, for example with the sparse-component condition in the [earlier construction](TWO_ANCHOR_SUBLINE_RENEWAL.md). A uniform bound on the cost of constructing covering anchor pools and pricing their descendants is open.

## Complete degree-64 replay

The fixed anchor pool is the set \(A(Y)+X(1-Y^d)\) with even-component energy four, \(1\le d\le16\), and zero native residue. All anchors have squared energy six. This replay pairs all sublines formed by **four distinct anchor indices**, using each pairing once. Of the 8,256 anchor pairs, 8,255 define sublines. There are \(3\binom{129}{4}=33,028,128\) four-index pairings. Removing those containing an undefined subline leaves 33,020,127 trials.

For a faster exact finite test, write each subline equation \(Azw+Bz+Cw+D=0\) on the chart \(z=x_1/x_0,\ w=\tau z\). At an odd split prime evaluate its coefficients at a primitive 64th root \(\eta\), using \(-\eta\) for the conjugated inputs. Eliminating the projective \(w\) from a pair gives a homogeneous binary quadratic in the projective \(z\). A common characteristic-zero point must specialize to a projective zero of this quadratic. Each of its two local integral coordinate pairs may be normalized before reduction because the equations are bihomogeneous. In odd characteristic this requires the discriminant to be a square or zero, also for a root at infinity. An identically zero reduction passes the filter. The sixteen conjugate root pairs at 257 leave 1,836,231 trials; repeating at 641 and 1153 leaves 1,835,605. These are necessary tests on all proposed pairings. [Vectorized split-prime sieve](../code/experiments/conductor_subline_sieve.py)

At the auxiliary prime 2,013,265,921 the replay obtains the possible projective roots of the remaining quadratics. If the quadratic vanishes identically there, exact elimination in \(F\) checks whether the sublines coincide; a further split reading is available for a nonzero quadratic with bad reduction. Four pairs were truly coincident. No further auxiliary projection was required on this input. A mixed physical word of energy five has one component with energy one or two. A common signed \(Y\)-rotation normalizes it to one of 33 shapes. An input-independent dictionary of the complementary energy-three or energy-four words permits 5,551,928 auxiliary slope tests. The 3,634 resulting physical trials are checked against the native row and **both exact subline equations**. The axis case is priced separately. The original 64-coordinate check certifies all lower grades empty and counts the full grade-five shell.

Fifteen pairings succeeded. Examples from the three distinct signed rotation orbits are

\[
\begin{aligned}
&-1-X+X^{11}-X^{15}-X^{25},\\
&-1-X^2-X^{17}-X^{23}-X^{45},\\
&-1-X^5-X^{11}-X^{53}+X^{57}.
\end{aligned}
\]

Their first contributing anchor pairs in the fixed zero-based stream are respectively \((17,117)/(22,88)\), \((37,40)/(55,72)\), and \((6,111)/(46,55)\). The full run prices every trial, including all unsuccessful ones. Fixed-energy exhaustive enumeration is also available at this small grade. The improvement measured here is the acquisition of a new minimizing field line from the existing nonminimum sources.

Run \(\texttt{python3 experiments/paired_subline_grade_five.py}\) from the repository root with NumPy and python-flint. It runs the sieve and finalist together and checks all three orbit counts against an independent original shell calculation. [Integrated replay](../code/experiments/paired_subline_grade_five.py)

Two predeclared follow-up tests reached the earlier stages on fresh degree-64 primes. Neither produced a new input for the four-anchor stage. [Prospective validation and complete gate log](CONDUCTOR_PROSPECTIVE_VALIDATION.md)
