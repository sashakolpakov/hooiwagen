# Two input lattices separate the first ternary residues of a minimum

Let \(L\) have positive rational squared norm \(q\), and let an input isometry act on \(L\) as a primitive dyadic root of unity of order divisible by eight. In its ring choose a primitive eighth root \(t\). Set
\[
 i=t^2,\qquad s=t+t^3,\qquad \pi=1+s,\qquad \delta=1-t.
\]
Here \(s^2=-2\), \(s^*=-s\), and multiplication by \(\pi\) scales \(q\) by three. At least one of the two input lattices
\[
                         L,\qquad \delta L
\]
has the original minimum and separates **all its minimizing words** upon reduction modulo \(\pi\) times that lattice. The metric is the original physical metric on each lattice. Both bases are computed before choosing any residue or winning word.

More precisely, writing \(\mu=\mu(L)\), two distinct minima agree in \(L/\pi L\) if and only if \(\mu(\delta L)=\mu\). In that case \(\delta L\) has index \(2^{D/4}\) in physical dimension \(D\), so its squared normalized determinant increases by \(\sqrt2\). The reduction applies to any module rank. The earlier first-shell argument gives one or three minima in each occupied first class. [First ternary classes](TERNARY_MINIMUM_ISOLATION.md)

## A binary characterization

Distinct first-shell sign pairs have distinct classes modulo \(2L\). Indeed \(x-y\in2L\) for two different minima forces \(q(x-y)=4\mu\) and \(y=-x\). The linear map \(T=\pi\bmod 2L\) is an involution. A minimum \(x\) shares its first ternary class with another minimum exactly when \(T[x]\) is an occupied binary class.

To prove the forward implication, take \(y\ne x\) in the same first ternary class. They cannot be antipodes since \(2\) is invertible modulo \(\pi\) and a minimum is primitive there. The inequalities \(q(x+y)\ge\mu\) and \(q(y-x)\ge3\mu\) are both equalities by the parallelogram identity. Write \(z=(y-x)/\pi\). Then \(q(z)=\mu\) and
\[
    \langle x,z\rangle+\langle x,sz\rangle=-3\mu/2 .
\]
The lengths of \(x\pm z\) and \(x\pm sz\) separately bound the magnitudes of these inner products by \(\mu/2\) and \(\mu\). All four differences and sums are nonzero. For \(z=\pm x\), the proposed \(y=(1\pm\pi)x\) has energy \(2\mu\) or \(6\mu\). The vectors \(x\) and \(sz\) have different lengths. Both lower bounds on the inner products are therefore attained. In particular
\[
    v=2z+\bar\pi x,\qquad q(v)=\mu,\qquad
    \langle x,v\rangle=\langle sx,v\rangle=0,\qquad
    v\equiv\pi x\pmod{2L}.
\]

Conversely, let \(v\) be a minimum with \(v\equiv\pi x\pmod{2L}\). The two vectors \((v\pm\pi x)/2\) belong to \(L\) and are nonzero because \(q(\pi x)=3\mu\). Their average energy is \(\mu\), so both are minima. The same holds with \(\bar\pi\) in place of \(\pi\), giving \(\langle v,x\rangle=\langle v,sx\rangle=0\). To see a collision **in the class of \(x\)**, put \(z=(v-\bar\pi x)/2\). Then \(z\in L\) and \(x+\pi z=(\pi v-x)/2\) is another minimum in that class. Its norm follows from the two orthogonalities and \(q(\pi v)=3\mu\).

## The preserving ideal

In \(\mathbb Z[t]\), \((2)=(\delta)^4\) and \((1+i)=(\delta)^2\). These identities follow by factoring \(2=\prod_{a=1,3,5,7}(1-t^a)\) and observing that every \(1-t^a\) is associated to \(\delta\). Also \(\pi\pm i\equiv(1+t)^3\bmod 2\), so their valuations at \(\delta\) are exactly three.

Given the partner \(v\) above, both \(v\pm ix\) belong to \(\delta^3 L\). Dividing by \(1+i\) gives \(w_\pm\in\delta L\) and
\[
                         q(w_+)+q(w_-)=2\mu .
\]
When both are nonzero, both attain the minimum. If one is zero then \(v=\pm ix\), and \((\pi\mp i)x\in 2L\) implies \(x\in\delta L\). Indeed \((\pi\mp i)/\delta^3\) is invertible modulo \(\delta\). This proves the preserving cut in both cases.

Conversely, a minimum \(x\in\delta L\) satisfies \(\pi x\equiv ix\bmod 2L\). Taking \(v=ix\) gives an occupied partner and a ternary collision. Finally \(\delta^2L=(1+i)L\) has minimum exactly \(2\mu\). Thus the first cut, whenever it keeps \(\mu\), removes every collision on its own first shell. Multiplication by \(\delta\) has absolute norm two in the quartic field, giving the stated index.

## Geometry inside a colliding class

The four vectors \(x,z,sx,sz\) generate a saturated copy of the \(D_4\) root lattice at squared minimum \(\mu\). To verify this, scale squared lengths by \(2/\mu\). The computed Gram is that of the four integer rows
\[
         (1,-1,0,0),\quad (0,1,-1,0),\quad (0,0,-2,0),\quad (-1,1,1,1).
\]
They have determinant of magnitude two and span the even-coordinate-sum lattice. It has 24 roots \(\pm e_j\pm e_k\) and squared covering radius at most one. For the latter, round all coordinates. If the parity requires changing one coordinate, change the one of greatest absolute rounding error \(a\). The total squared error is at most \(4a^2+1-2a\le1\) for \(0\le a\le1/2\). An additional point in the same real span would therefore give a nonzero original vector of squared norm at most \(\mu/2\). This proves saturation.

The block is free of rank two over \(\mathbb Z[s]\) with basis \(x,z\). Its first residue is consequently a ternary plane, injected in the ambient first residue by saturation. Its 24 roots occupy all eight nonzero vectors, with exactly three in each. A pair in any one of these classes reconstructs an equal-covolume \(D_4\) in this same span by the preceding calculation. Thus distinct blocks have disjoint nonzero first residues. Modulo \(\pi^2\), the twelve antipodal directions in a block occupy every projective line over \(\mathbb Z/9\). Two distinct roots with the same nonzero first residue could give the same projective line modulo \(\pi^2\) only if their primitive difference divided by \(\pi\) were a scalar multiple of that first residue. The basis \(x,(y-x)/\pi\) of the reconstructed block rules this out for every distinct pair in that class. There are three lifts per projective direction modulo three. In particular the zero kernel of any one \(\mathbb Z[s]\)-linear scalar reading modulo \(\pi^2\) contains a root of every block. A row on a free rank-two block has a primitive kernel vector even when its coefficients share a factor of three.

## What a first-place readout buys

Choose either input with probability one half. On the separating input at the original minimum, every occupied full first residue corresponds to exactly one physical word. If a procedure prices its occupation and its first physical moments, the moments give the signed word. A family of first residues can be processed simultaneously when its joint moments are available. One may also isolate a first residue with blind additive ternary hashes and read the physical bits by parity of the occupied grade with one additional bit pin. Pairwise independent rows with width near the logarithm of the number of occupied residues have constant isolation probability at that width. Guessing the width costs \(O(D)\). The separating choice eliminates the extra mod-nine row for the true minimum.

A named full first residue \(c\) of a lattice \(K\) admits a direct geometric test when \(B\le3\operatorname{nd}_{\min}(K)^2/\gamma^2\) for a fixed \(\gamma>1\). Apply fixed-module-rank list decoding in the affine class of \(\pi K\), whose normalized determinants scale in length by \(\sqrt3\). Verify the list in the original physical metric. In rank one the full first residue is one element of \(\mathbb F_{3^{n/2}}\). A scalar trace in \(\mathbb F_3\) leaves other residue coordinates free. For an explicit affine family of dimension \(h\) over \(\mathbb F_3\), the same test costs \(3^h\) calls. Higher-ratio inputs still require an occupied first residue and an affordable physical readout or a different certificate. [Fixed-rank list radius](PUBLISHED_BOUNDARY.md) · [Higher-precision family cut](HIGH_PRECISION_AFFINE_TOWER_CUT.md)

On a separating first shell, the signed-rotation power tag also separates **distinct minimizing orbits already at precision one**. Indeed its local equality implies that the two full residues differ by one common signed rotation. Injectivity on minimizing words gives equality after that rotation in the original lattice. Distinct first digits give a unit Vandermonde determinant for distinct orbit tags in rank one. The cost of acquiring the power sums and the number of orbits survive this argument. [Orbit tags and moments](TERNARY_ORBIT_POWER_PREPARATION.md)

## A separated source at every integral cap

For every two distinct words \(x,y\) in the same first class of an input lattice \(K\), the following inequality holds at arbitrary energies:
\[
                         q(x)+q(y)\ \ge\ \mu(K)+\mu(\delta K).
\]
Indeed \(z=(y-x)/\pi\ne0\), \(v=(x+2y)/\pi=2z+\bar\pi x\), and
\[
     q(x)+q(y)=q(z)+\frac{q(x)+q(v)}2 .
\]
The vectors \(w_\pm=(v\pm ix)/(1+i)\in\delta K\) have total energy \(q(x)+q(v)\). If one vanishes then \(x\ne0\), \(x\in\delta K\), and \(q(v)=q(x)\), by the same ideal calculation. In either case the second term is at least \(\mu(\delta K)\). This also proves the sharper bound \(q(z)\le q(x)+q(y)-\mu(\delta K)\).

Scale the rational Gram by a shared denominator to make energies integral. Fix any integer cap \(B\ge1\). Before querying a single target, use the input lattices \(K_j=\delta^jL\), with \(0\le j\le 2\lfloor\log_2 B\rfloor+1\). The next even index is empty since \(K_{2a}=(1+i)^aL\) has minimum \(2^a\mu(L)\). Within each candidate lattice split the nonzero affordable words into bands
\[
                  2^k\le D_B(x)<2^{k+1},
                  \qquad D_B(x)=B+1-q(x),\quad 0\le k\le\lfloor\log_2 B\rfloor .
\]
If the original ball is occupied, its last occupied \(K_j\) satisfies \(\mu(K_{j+1})\ge B+1\). A first-residue collision of two words in band \(k\) of \(K_j\) gives a nonzero \(z\in K_j\) with \(D_B(z)\ge D_B(x)+D_B(y)\ge2^{k+1}\). Thus the deepest occupied band in that lattice has pairwise distinct first residues. The depth choices have polynomial bit length and both the lattice and its scaled metric can be constructed from the original input.

Choose \(j,k\) uniformly from the displayed ranges. Draw a uniform width \(b\) from \(0,\ldots,D/2+1\), a uniform ternary \(b\)-row linear map on the first residue and an independent uniform target. In the separated band, let \(M\) be its number of words. A permitted width gives \(\lambda=M/3^b\in[1/4,3/4]\). If \(Y\) is the hash-bucket count, pairwise independence yields \(\Pr(Y=1)\ge \mathbb EY-\mathbb E[Y(Y-1)]\ge\lambda(1-\lambda)\ge3/16\). Hence one blind choice at a nonempty cap isolates an actual word with probability at least
\[
 \frac{3}{16(2\lfloor\log_2 B\rfloor+2)(\lfloor\log_2 B\rfloor+1)(D/2+2)} .
\]
When the cap is the true minimum the two original choices \(j=0,1\) and the minimum grade suffice. At any cap the surviving singleton can be read with parity of its physical bit pins or its coordinate sums. A candidate from another trial is tested in the original lattice against the original cap. Repetition with a union bound over the integer bisection queries recovers the minimum with prescribed error probability when these joint prices are available. The oracle must retain the physical energy band, the original membership check, and the single affine hash on the intrinsic first residue of \(K_j\).

## Starting inside an affine chart

Suppose an input affine chart \(A=a+C\) is already available, with \(a\in L\), \(C\subseteq L\) invariant under \(\mathbb Z[t]\). The objective here is an affordable nonzero word of the original \(L\). If the chart has such a word, the following polynomial-size collection has a separated, occupied branch of the chart's own dimension. For a prescribed family of inputs this construction can be applied to each supplied chart.

Put \(h_\pm=(\bar\pi\pm i)/(1+i)\). Direct multiplication gives \(h_+=1-t\) and \(h_-=-t(1+t)\), integral associates of \(\delta\) in the quartic ring. Thus for each allowed depth \(j\) use
\[
             C_j=\delta^j C,\qquad A_{j,k}=h_+^k h_-^{j-k}a+C_j,
             \qquad 0\le k\le j .
\]
Commutativity makes \(j+1\) affine choices sufficient. Their centers have polynomial bit height through the stated depth. All returned points belong to \(\delta^j L\subseteq L\) in their original physical coordinates. If \(a\in C\) the homogeneous construction applies directly.

For \(a\notin C\), take the last \(j\) with a nonzero affordable point in any of the displayed charts or \(C_j\). If \(C_j\) is occupied, its next homogeneous direction is empty, so its deepest band has distinct labels. Otherwise choose an occupied \(A_{j,k}\). Suppose two distinct affordable points \(x,y\) there have the same first residue relative to \(C_j\). The difference \(z=(y-x)/\pi\) is a nonzero point of \(C_j\), of energy greater than \(B\). With \(v=2z+\bar\pi x\), the two \(w_\pm=(v\pm ix)/(1+i)\) have the form \((1-i)z+h_\pm x\) and belong to the appropriate successor charts \(h_\pm A_{j,k}\). Neither can vanish since \(0\notin h_\pm A_{j,k}\). Both successors are empty through the cap by maximality. The identity \(q(x)+q(y)=q(z)+(q(w_+)+q(w_-))/2\) now contradicts \(q(x)+q(y)\le2B\). Hence this whole affine chart has distinct first labels through the cap. Hash relative coordinates after subtracting its known center.

This yields \(O(\log^2(B+1))\) chart choices before the band and width selections. It preserves the original SVP decision witness and its physical energy. A new witness in a successor may lie outside the starting affine coset. Pricing the band-restricted affine hash on that lower-dimensional direction remains necessary.

## A native prior without a supplied residue

There is also a direct readout when a sampled family has a sufficiently narrow physical second-moment bound. A net on its large eigenspaces and decoding in the original lattice can recover a word before its full residue is known. The spectral criterion and its measurement cost are separate from the isolation guarantee above. [Upper moments and physical lookup](AFFINE_FIRST_PLACE_READOUT.md)

For coefficient norm and \(n\ge4\), group the physical coordinates into \(d=n/4\) quartets with exponents equal modulo \(d\). Each has basis \(1,t,t^2,t^3\) times a fixed root. On either branch \(j=0,1\), a full intrinsic first symbol amounts to \(d\) separate symbols in \(\mathbb F_9\). In each quartet compute the cost enumerators \(\Theta_{j,0}(z)\) for intrinsic residue zero and \(\Theta_{j,1}(z)\) for any particular nonzero intrinsic residue. Here the physical digit vector is in \(\delta^j\mathbb Z[t]\), and costs are the original sums of four squares. All eight nonzero values have the same series by rotation. A nonzero value costs at least one on the original branch and at least two on the cut. In the cut quartet \((1-t)\mathbb Z[t]\) is the even-coordinate-sum lattice in four dimensions. Its 24 roots of squared norm two give three representatives of each nonzero first symbol.

At a trial energy \(e\), a symbol with \(h\) nonzero quartets has exactly
\[
                 R_j(e,h)=[z^e]\,\Theta_{j,0}(z)^{d-h}\Theta_{j,1}(z)^h
\]
ordinary lifts before applying the native prime congruence. The local tables through \(e\) take \(O((1+\sqrt e)^4)\) quartet records per branch. Truncated polynomial arithmetic computes every price independently of the target. A chosen cap on \(R_j(e,h)\) determines which weights the source will serve. Uniform ranking on their \(\binom dh 8^h\) labels uses an unranked support and one octal digit per active quartet. At a supplied label, use the suffix versions of the same products to rank all \(R_j(e,h)\) completions and verify the original native congruence. An empty or multiple native fiber can be flagged. On a separating branch every priced minimizing key gives its physical word by this procedure. Its exact source mass on a set of eligible weights is the number of occupied minimizing keys divided by the number of eligible labels, conditional on the branch. This gives an entirely input-based prior, with a quantitative condition on the number of completions and the occupied-label fraction.

The implementation omits weight zero for the minimum-grade search. It omits a single active quartet if the unused budget forces every zero-symbol quartet to vanish physically and \(e^2<p\). A nonzero word in just one quartet is a rotated quartic integer whose nonzero norm would then be divisible by \(p\) and bounded by \(e^2\) by AM–GM. The exact local enumeration checks the remaining cases.

## Native preparation check

The executable fixes the two branches before querying any grade. Beginning at grade one, it groups original even and odd half-words by their native syndrome and intrinsic first-place reading. Division by \(\delta\) acts inside each half. At matching syndromes it accumulates the count and physical coordinate sums for each combined first residue, using products of aggregate half bins. At the first occupied grade, each branch uses uniform indices of its sorted occupied classes. Empty and multiple-class outcomes are flagged. On a singleton the coordinate sums produce a verified original word, whose recomputed intrinsic reading inverts the index. This is a normalized preparation with a charged occupied-class table.

| \((n,p,\omega)\) | First grade | Original classes | Classes after the fixed cut | Output mass | Half records | Compatible bin products |
|---|---:|---|---|---:|---:|---:|
| \((16,577,400)\) | 4 | 32 triples | 32 singletons | \(1/2\) | 6,852 | 128 |
| \((8,881,767)\) | 7 | 16 singletons | empty | \(1/2\) | 1,188 | 16 |

The first trial uses the previously studied triple fixture. The second tests the other outcome on a previously studied odd minimum. The corresponding numbers of occupied half bins and opposite-syndrome lookups are 4,772 and 1,992, then 884 and 1,302. Independent enumeration of 34,144 and 12,368 original physical records checked all lower grades, both first-place tables, the absence of an original first-shell point in the second cut, and the binary partner test. The half tables determine the runtime on these fixtures and can grow exponentially. [Executable replay](../code/experiments/dyadic_ternary_singletons.py)

The independent quartet prior tests every input-eligible first symbol. At degree 16 and energy four the cut has exactly 384 labels, each with nine physical completions. Thirty-two labels emit a minimum, giving conditional mass \(1/12\) and mass \(1/24\) before choosing the branch. At degree eight and energy seven the original branch has 80 labels, with 56 or 72 completions according to their weight. Sixteen emit a minimum, giving blind two-branch mass \(1/10\). Auditing all labels through the first occupied grade used 37,344 and 13,856 native checks, respectively. The individual state trial pays its sampled label's completion cost. The replay enumerates the completions directly and reports the traversal node totals.

The all-energy pair check verified 672 pairs through grade six at degree 16, including 576 above the first shell. At degree eight, all 16 pairs through grade eleven contain a word above the first shell. The lower bounds \(\mu+\mu(\delta L)=8,17\) were both attained. A separate degree-four check at \((p,\omega,B)=(17,2,17)\) prices every declared depth, band, ternary hash and target against a 1,424-record physical reference table. Of 1,022,000 named buckets, 16,128 are occupied by exactly one word. Weighting the different widths by the stated sampling law gives physical output probability \(128/10935\), above the guaranteed \(3/3200\). Inspection after preparation finds the separated band at depth three and band index two. The reference table verifies the distribution and charges the scalar oracle explicitly for this small input.

On the same quartic input the affine-chart check starts at \(17e_0+2L\), whose displayed center has energy 289. The reference enumerator tested all 65 homogeneous and affine charts on 88 native points through cap 17. The starting chart admitted six. At the final occupied depth three, the two affine channels \(k=1,3\) each contained two points with distinct first labels. The homogeneous direction was empty there.
