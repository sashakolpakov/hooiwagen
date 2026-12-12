# Recovering native minima from separate even and odd readings

At \(n=64,p=70657,\omega=315\), the 129 previously tested native anchors of squared length six supplied a shortest word of squared length five through the two absolute lower-field components. Six common sites gave one full signed rotation orbit. With the sharper split-energy decoding radius, five common sites gave three. The executed finite search built the anchors and priced all its physical branches before reading the unrestricted first shell. The choice to test this instance and these particular source pools was motivated by the earlier conductor-line miss. [Standalone replay](../code/experiments/native_separate_half_readings.py)

## Reading and decoding rule

Write \(f=a(Y)+Xb(Y)\), \(Y=X^2\), so \(q(f)=q(a)+q(b)\). For each odd \(1\le e<64\), use the antipodal upper roots \(r=\omega^e,-r\), and put \(t=r^2\). The two absolute values \(a(t),b(t)\) give both upper evaluations \(a(t)\pm r b(t)\). Every lower root \(t\) has order 64. Independent signed rotations of one donor half at that site give all multipliers in \(\langle t\rangle\). Hence two nonzero possible values are equivalent precisely when their 64th powers agree; zero is a separate class. The donor and the rotation may change from site to site and from one component to the other.

If absolute values are selected at \(h\) distinct lower sites, the correction lattice for each half has index \(p^h\) in \(\mathbb Z[Y]\), of degree 32. Its minimum normalized determinant is \(p^{h/32}\): the first canonical filtration subspace is invariant under isometric multiplication by \(Y\), irreducible over \(\mathbb Q\). CRT produces the affine target. The released Theorem B(a) at \(\gamma=3\) covers the entire energy-\(E\) ball if \(p^{2h}> (9E)^{32}\). In particular \(h=6\) suffices at \(E=5\), and \(h=5\) suffices at \(E=3\). Both thresholds are checked as integer inequalities. Verify a pair of returned halves on the original native condition \(a(\omega^2)+\omega b(\omega^2)=0\) and on the original energy. Selecting tuples from a large written list can be expensive; the finite calculation below prices the entire covered small-grade language without enumerating those tuples. [Theorem B(a)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L414)

## Blind finite calculation with only the 129 anchors

Generate each \(a\) of energy four that consists of four signed unit digits on distinct lower sites, or of one signed double digit. Look up whether \(a(\omega^2)=-\omega(1-(\omega^2)^d)\) for one of \(1\le d\le16\). Exactly 129 of the 575,424 trials qualify. For each take \(b=1-Y^d\); the full physical source \(a+Xb\) has energy six. Denote the first components by \(A\) and the second by \(C\). At an individual site \(A\) occupies between 16 and 124 nonzero rotation classes, hence 1,024 to 7,936 literal values. \(C\) occupies exactly 16 classes and 1,024 literal values. The mixed literal pair set has from 1,048,576 to 8,126,464 elements per site. The implementation stores classes.

Enumerate every lower word of energy at most three, including zero. There are
\[
             \sum_{j=0}^3 2^j\binom{32}{j}=41{,}729 .
\]
For each word compute its exact 32-site incidence mask for both banks and its native-site value. For a threshold \(h\), retain a word in its assigned lane only if the mask has at least \(h\) bits. Hash right-lane records by native syndrome and energy. Try every left-lane record against every matching bucket through total energy five, and require at least \(h\) bits in the intersection of the two masks. Run both assignments \(A,C\) and \(C,A\). These membership tests are equivalent to trying all \(h\)-subsets of sites and all corresponding choices of donor and rotation on the priced language. Included are every split \(0\le e_a,e_b\le3\), \(1\le e_a+e_b\le5\). The finite solver does not price a split with a half of energy four or five by this enumeration.

| Common-site threshold | Retained records in \(A,C\) | Native-compatible pairs checked per assignment | Verified physical words over both assignments | Signed orbits |
|---|---:|---:|---:|---:|
| 6, using the original cap 5 | 2,624 and 1,024 | 64 | 128 | 1 |
| 5, using the per-half cap 3 | 6,080 and 1,024 | 192 | 384 | 3 |

Both tests reused the same 41,729 words and 83,458 word-bank mask calculations. All the checked native-compatible pairs in this run passed the final common-mask test. Every returned word has total energy five. The \(A,C\) assignment returned splits \(3+2\); the exchanged assignment returned \(2+3\). The six-site test recovered the orbit of
\[
                    -1-X^9+X^{26}+X^{37}-X^{61}.
\]
Its appropriate orientation matches the seven upper exponents \(1,3,7,13,37,39,45\), where each exponent represents an antipodal pair. Only the lighter component has a literal rotated global donor match. The other component uses local matches. Direct comparison of signed rotations also distinguishes this orbit from the three earlier four-anchor example words. At growing \(B\), literal half-word enumeration of this kind has no uniform quasipolynomial bound.

## Retrospective coverage and independent verification

Only after completing the anchor-only join does the replay enumerate the original first shell independently. It normalizes a nonzero signed unit at index zero, excludes every cheaper unit pattern, checks the possible double-digit words, and joins sorted pairs for the five-unit shell. The 105 normalized five-unit words give exactly 21 signed rotation orbits of size 128; the original minimum is five. The following larger-bank measurements compare against those 21 known orbits and use the conservative six-site threshold. The table describes coverage; the script did not run all their enormous raw site-tuple choices.

For the LLL banks, use the last-coordinate-pivot systematic native basis and exact LLL with \(\delta=.75,\eta=.51\). The least full-row energy on this input is already five. Retain only full rows of strictly larger energy, giving 61. The restricted bases use site sets \(\{i:i=0\pmod{s}\text{ or }i=g\pmod{s}\}\), \(s=64/d,\ d=4,8,16\), for each odd \(1\le g\le s/2\); exclude every row of energy at most that same input threshold. This gives 96 restricted rows. A row contributes each of its two physical halfwords. For asymmetric bank assignments both parity orientations of each tested orbit are considered.

| Bank assignments | Literal pair width per site, min to max | Highest common-site count | Orbits meeting six sites |
|---|---:|---:|---:|
| Original \(A,C\) | 1,048,576 to 8,126,464 | 7 | 1 of 21 |
| Longer full LLL and longer restricted LLL | 33,593,600 to 41,294,400 | 7 | 3 of 21 |
| Both LLL banks united in each slot | 126,900,225 to 154,181,889 | 10 | 12 of 21 |
| All anchor and longer LLL halves in each slot | 147,889,921 to 371,140,225 | 14 | 18 of 21 |

In the final row every one of the 18 qualifying orbits had exactly one literal global halfword in the source pool, up to signed rotation. The canonical lexicographic maximizer among all original minima (compare coefficients from degree 63 down) is \(X^9-X^{13}-X^{23}+X^{62}+X^{63}\). Its actual even component meets the longer restricted bank and its odd component the longer full bank at exponents \(1,15,17,39,47,49,61\). The original \(A,C\) bank misses that lexicographically selected orbit in both orientations; it acquires a different physical minimum. Thus the measured winning orbit depends on which bank and which physical isolation rule are used. The degree-64 fixture supplies no general rate of such agreement.

Using only heavier components and their short signed sums in both lanes gives four minimizing orbits with no literal donor half. [Heavier-source search](NONLITERAL_HALF_READINGS.md)
