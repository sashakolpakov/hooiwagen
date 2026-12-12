# Preparing a shortest word from one native residue projection

At each tested energy, one univariate polynomial can encode the original prime check and every bit of a candidate word. An input-chosen random lift isolates a shortest word with probability at least one half on every native input. The output polynomial has polynomially many carry positions. Its calculation is the remaining cost. A binary verifier gives the same reduction at arbitrary metric bit height.

## Keeping the original prime check

Let \(q(x)=\sum_i x_i^2\), let \(w_i\) be integer representatives of \(\omega^i\bmod p\) of magnitude at most \(p\), and let \(B\) be an upper bound for the least nonzero native energy \(\mu\). If \(p<2^n\), two distinct binary words agree modulo \(p\), giving \(B=n\). Set \(d=\lfloor\sqrt B\rfloor\). Independently draw integers \(t_i\) uniformly from \(1,\ldots,W\) with \(W\) a power of two in \([4nd,8nd]\). Put

\[
 h_i=w_i+p t_i,\qquad c(x)=h\cdot x/p\quad\text{when }w\cdot x=0\bmod p .
\]

For \(q(x)\le B\) the integer \(c(x)\) lies in \([-C,C]\) with \(C=B(W+1)\), since \(\|x\|_1\le q(x)\). Fix any nonempty native shell in this range. Condition on all tags except \(t_i\). The least carry as a function of \(t_i\) is the lower envelope of lines of slopes in \([-d,d]\). The intercept includes the original integer carry \(w\cdot x/p\). Among lines of the same slope retain the least intercept. There are at most \(2d\) breakpoints where two different slopes attain the minimum. A tie between distinct words differs at some coordinate. A union bound gives failure probability at most \(2nd/W\). This applies to the unknown first shell independently of its cardinality. [Earlier signed isolation argument](ISOLATED_SHELL_READOUT.md)

## One polynomial for all output bits

Use the offset binary encoding of the physical digits in \([-d,d]\), with \(L=n\lceil\log_2(2d+1)\rceil\) total bits \(b_j(x)\) numbered from one. Choose \(M=2C+1\). For each positive energy \(e\le B\) build the following Laurent polynomial over \(\mathbb F_p\).

\[
 F_e(X)=\sum_{q(x)=e} X^{h\cdot x}
      \left(1+\sum_{j=1}^L b_j(x)X^{pMj}\right).
\]

An ordinary digit and energy transfer evaluates this polynomial at any nonzero field point in polynomial time in \(n,B,\log p\). A partial word carries an unmarked polynomial and one polynomial for the sum of its bit marks. At a join, multiply the unmarked polynomials and propagate the two ways to obtain one mark. Thus no completed physical word or child residue is needed to write the circuit. Each mark adds a multiple of \(p\) to the exponent. Let \(P_0\) retain the monomials with exponent divisible by \(p\), and write \((P_0 F_e)(X)=Q_e(X^p)\). At positions \(c\) and \(c+Mj\) the coefficients of \(Q_e\) are the unmarked and bit-marked counts at carry \(c\), reduced modulo \(p\). The \(L+1\) blocks are disjoint. Clearing the initial negative exponent leaves degree at most \(2C+ML\).

Try each unmarked position with coefficient one and read its bits at the matching positions in all marked blocks. Verify the decoded word against the input, energy and carry. The singleton at the isolated carry always passes. Crowded positions, including ones whose counts are one modulo \(p\), cannot cause a false verified output. Empty shells have identically zero projection. A single failure to read a word can occur on an occupied shell. With a correct affordable projector at every trial, repeated independent seeds give bounded-error recovery of the least energy, or the tests at the first shell alone suffice if all lower grades have been separately certified. Grades and seeds can be tried with prescribed work caps. If \(E\) denotes an affordable successful projection and \(I\) denotes isolation, the success bound is \(\Pr(E\cap I)\). A bound \(\Pr(E)\ge1/2+\epsilon\) suffices for \(\Pr(E\cap I)\ge\epsilon\) without assuming independence. A timeout supplies no occupancy information.

For a state supported on shortest words, prepare the random-bit seed register, compute the verified output reversibly and retain its success flag. At the true energy the squared mass on successful words is at least the joint probability just derived, up to the projection error. With a uniform superposition of energies \(1,\ldots,B\), the first shell contributes at least that fraction divided by \(B\). This is a lower bound for obtaining a minimum. Its distribution among different minima depends on the isolating weights. Preparing an equal-amplitude state on the entire shell has the additional condition given below.

## Arbitrary metric height

For the full integral input in a rational positive definite metric, clear its common denominator. A basis vector gives an incumbent of polynomial bit length. For a tested threshold use the canonical binary verifier for its bounded nonzero physical words. Gates, wires and one-hot truth-table choices provide \(m\) independent trial bits. The signed mixed-radix sum \(A\) of the local equality errors vanishes exactly at valid transcripts, one per accepted word. A bound \(H\) on \(|A|\) has polynomial bit length. Choose an auxiliary prime \(P>\max(2^m,2H)\) with polynomial bit length, charging randomized prime search and primality testing. [Canonical full-input compiler](FULL_INPUT_ROOT_READOUT.md)

On the \(L\) physical bits choose weights \(t_i\in[1,2L]\) independently and uniformly. The new affine exponent is \(A+P\sum t_i b_i\). Projection to class zero selects exactly valid transcripts. Their carry lies in \([0,2L^2]\). Pack the bit marks in blocks of stride \(2L^2+1\) as above. All output coefficients lift to exact integers because there are at most \(2^m<P\) trials. Bisection with the unmarked count takes a number of threshold queries logarithmic in the scaled incumbent. At the minimum threshold the same isolation argument for binary slopes gives a unique minimum tag with probability at least one half. Only physical bits enter that union bound since the verifier has a unique completion for each physical word. This applies regardless of the numerical coefficient bound or the energy of the minimum.

For uniform preparation at the identified threshold, keep the same validator. Replace the random tag by the number of disagreements with a given prefix of the physical bits. This is an affine integer tag of range at most \(L\). Carry zero counts all completions of that prefix, and the next literal bit mark at carry zero counts its one-branch. Starting with the empty prefix, conditional rotations with the square roots of these exact ratios prepare the uniform state on physical minima. Reversible work and rotation accuracy must be charged. A coherent price bound on these prefix-tagged projections suffices. The one-half isolation statement by itself gives the weaker guarantee of a verified minimum.

## What determines the projection cost

Writing the transfer circuit or bounding the degree of \(Q_e\) does not compute \(P_0 F_e\). The direct projector in characteristic \(p\) is \(1-(X\partial_X)^{p-1}\). Its derivative order can be exponential in the native input length. A small measured differential span gives an alternative. At native first-shell energies and sufficiently large degree in the hard prime interval, the existing per-residue bound puts every unweighted physical residue count below \(p\). The unmarked block then gives a nonzero polynomial for each attained residue under every tag choice. Lifting and inserting the disjoint bit blocks preserves exactly the set of occupied derivative eigenvalues in that regime. This controls any increase in their number from tagging. It gives no upper bound of quasipolynomial size on that number. [Joint projection and interpolation](JOINT_EULER_WINDOWS.md) · [Native per-residue bound](NATIVE_TARGET_SELECTION.md)

A [rational expression for the unmarked transfer](RATIONAL_CARRY_PROJECTION.md) gives another test independent of the number of occupied residues. On an independent-bit validator, one such expression suffices for all literal bit observations required to decode an isolated carry. Two child expressions also price arbitrary intervals on their shared residue, even in different child coordinates. The least affordable degrees and coordinates remain input dependent.

## Physical replay

For \(n=4,p=17,\omega=2,B=8\) a fixed pseudorandom seed gave weights \(25,27,3,17\) and representatives \(426,461,55,297\). The separate child transfers found empty grades one through four. At grade five the packed polynomial had thirteen blocks of stride 183. Interpolation from 2,880 samples over \(\mathbb F_{17^4}\) recovered all eight signed minima. The least carry was \(-60\), giving \((-1,0,0,-2)\). Its energy is five and its original integer reading is \(-17\). The replay used 23,040 complementary residue-bin products for the packed evaluations. Twelve independent bit queries and the entire 625-word physical box were checked afterward. This small-prime implementation explicitly prices residue bins. The all-input quasipolynomial price for the projection remains open. [Executable carry replay](../code/experiments/native_carry_isolation.py)
