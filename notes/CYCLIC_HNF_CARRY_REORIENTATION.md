# Selecting an equivalent generator for a large cyclic carry

Let \(V\) be a nonsingular integral \(n\times n\) matrix, \(U\in\mathbb Z^n\), and \(L=V\mathbb Z^n+\mathbb Z U\). Use the original squared coefficient norm and a cap \(B\). Compute the order \(m\) of \(U\) modulo \(V\mathbb Z^n\) as the least common denominator of \(V^{-1}U\). In the application to a split prime the supplied matrices must generate the actual native lattice. Membership of their columns and equality of the lattice indices certify this. A general presentation with cyclic quotient can first be put in this form by Smith arithmetic. The locality and width bounds below refer to the matrices *after* this choice.

## Blind cyclic selection

Set \(a=mV^{-1}U\bmod m\). For any \(q\in(\mathbb Z/m)^\times\), let \(b_i=\operatorname{center}_m(qa_i)\), using one fixed convention at an even-modulus tie. The vector \(U'=Vb/m\) is integral and \(U'\equiv qU\bmod V\mathbb Z^n\). It generates the same cyclic quotient. Fix an integer height \(H\ge1\). The following list is constructed without a target word or a proposed \(q\).

1. Include the identity. For each nonzero row \(a_i\), compute \(d_i=\gcd(a_i,m)\).
2. For every nonzero multiple \(b\) of \(d_i\) in \([-H,H]\), solve \(a_iq=b\bmod m\), listing all \(d_i\) lifts using the inverse modulo \(m/d_i\). Retain units and remove duplicates.
3. Compute the actual centered residues and the rows exceeding \(H\) for each retained unit.

Each row supplies at most \(2\lfloor H/d_i\rfloor d_i\le2H\) scalar candidates before unit testing. Thus the list has size at most \(1+2nH\), with polynomial work per entry in the integer bit lengths. This bound holds for composite \(m\). If a hidden unit has even one nonzero small centered reading, that unit is listed. If all its small rows are zero, their input rows were already zero. Also try the identity with all nonzero input rows designated exceptional. This recovers the same good-row set in the latter case. When \(m\le2H\), listing the entire unit group by gcd tests has the same resource bound.

## Pricing the rest without enumerating the carrier

Write \(G=\{i:|b_i|\le H\}\), \(S=G^c\), and \(R_i=\sqrt{B\|\operatorname{row}_i(V^{-1})\|_2^2}\). Every \(f\in L\) through the cap has a representation

\[
 f=U't+Vz,\qquad |t|\le m/2,\qquad
 |z_i|\le R_i+|b_i|/2\quad(i\in G).
\]

Indeed \(V^{-1}f=(b/m)t+z\). The bounds are valid simultaneously for the unknown word. Compute \(C\), the union of the physical supports of \(U'\) and the columns \(V_i\) for \(i\in S\). There is also a sufficient locality test directly from the row sums of \(V\). For a physical row \(j\) outside the supports of the exceptional columns, \(H\sum_{i\in G}|V_{ji}|<m\) implies \(|U'_j|<1\). Integrality then gives \(U'_j=0\). In particular, if only zero rows of \(a\) are small for the hidden unit, the support of its changed generator and that of the identity generator are both contained in the union of exceptional column supports. All small-row bounds in that case are \(R_i\), independent of the unit.

Pin the good variables whose columns meet \(C\), using the bounds above. One may also pin additional good variables to reduce the remaining interaction width. For each pinned assignment, the coordinates on \(C\) range over a known affine translate of

\[
 \Gamma=\operatorname{im}_{\mathbb Z}[\,U',\,V_i:i\in S\,]\big|_C .
\]

The unpinned good columns vanish on \(C\). All large variables together can be priced by one closest-vector call in rank at most \(1+|S|\), after taking an integral basis of \(\Gamma\). If a nonzero inside word is needed, first test whether zero belongs to the translate. When it does, use shortest nonzero vector in \(\Gamma\). A zero-dimensional translate is checked directly. Outside \(C\) the large variables disappear identically. Each outside physical row is an affine reading of the remaining bounded good variables. Its square is a local energy factor. A finite-domain dynamic program on these factors keeps minimum energies and predecessors, with a bit for a nonzero outside coordinate. Combining the two nonzero flags handles the original nonzero condition.

This operation drops the canonical bound on \(t\) **after** deriving the good-row bounds. Every recovered word remains in \(L\) since its synthesis uses original lattice vectors. Conversely, the bounded representations above include all original words through \(B\). The minimum and a physical witness are therefore exact through the cap. Representation multiplicities after this enlargement can vary. Producing one minimizing word gives a pure state on an original minimum.

For a measured cost bound, let \(W\) be the maximum bounded good alphabet size, \(a\) the number of pinned good variables, \(w\) the width of a supplied factor-graph elimination order on the other variables, and \(k=\operatorname{rank}\Gamma\). A qualifying cyclic chart costs

\[
 W^a\left(n^{O(1)}W^{w+1}+2^{O(k^2)}\operatorname{poly}(\text{input bits})\right)
\]

up to polynomial bit-arithmetic factors and the written decomposition size. Fixed-dimensional rational-metric affine pricing supplies the second term. Candidate formation, support calculation, and testing the price bounds on the entire list carry the \(1+2nH\) list factor. A proposed collection of layouts must also be charged. The dependence on the numerical orders of the large carriers is through their bit lengths. Quasipolynomial price requires the *measured* parameters in this expression to give that bound. [Exact low-dimensional affine pricing](MULTIPLICATIVE_TOWER_CUTS.md) · [Local native filters](NATIVE_CARRY_STENCILS.md)

An alternative at a fixed affine search node uses one narrow observed interval. For a known integral row \(w\), \(e=mw^\mathsf{T}V^{-1}\) is integral-valued on \(L\) and \(ef=(w^\mathsf{T}a)t\bmod m\) for the original generator. Let \(d=\gcd(w^\mathsf{T}a,m)\). If a physical relaxation gives an interval of width \(2E\) for \(ef\), there are at most \(2E+d\) possible \(t\bmod m\) when \(d\le2E\). If \(d>2E\) the interval contains at most one multiple of \(d\). This either excludes the node or fixes an exact affine equation for every affordable word. A rank drop requires that the equation vary on the current affine span. The existence of a narrow input-derived reading is an additional hypothesis.

## Several elementary carriers

Let the quotient be \((\mathbb F_\ell)^r\) with independent generating columns of \(U\), and \(A=\ell V^{-1}U\bmod\ell\). A change \(Q\in{\rm GL}_r(\mathbb F_\ell)\) gives \(U'=V\,\operatorname{center}_\ell(AQ)/\ell\). Suppose some such change has each entry of its good rows bounded by \(H\). The good rows need not span the whole coefficient space.

Enumerate \(s\le r\) independent input rows and all integral assignments in \([-H,H]^{s\times r}\) whose reductions have row rank \(s\). Complete the source rows to a basis of \(\mathbb F_\ell^r\) and the assigned image rows to another basis, each by deterministic Gaussian elimination. The resulting invertible linear map acts on row vectors on the right. For the choice of a basis of the hidden good-row span and its actual images, the computed map agrees on *every* good row. Its behavior on the complementary span may differ from the hidden map. Rank zero needs only the identity. The total number of tested assignments is bounded by

\[
 \sum_{s=0}^r {n\choose s}(2H+1)^{sr}.
\]

For each assignment let \(E\) be the span of its selected input rows. Mark all \(A_i\notin E\) exceptional, even if their completed image happens to be small. Inside \(E\), classify rows by their actual centered readings. On the winning assignment all good rows were in \(E\) and every row of \(E\) has exactly its hidden image. This recovers the same exceptional set \(S\) when the hidden good rows are defined by the height test. One can include a written test on \(R_i\) in the definition if desired. The new and hidden changed generators differ by \(V_S X/\ell\) for an integral matrix \(X\), since their centered coefficient arrays agree off \(S\). The union of physical supports of the large generators and \(V_S\) is therefore identical. The good-row widths and the pinned neighbors also agree. Thus the test preserves a hidden qualifying layout even when locality uses exact cancellations. For a specified more conservative mask one can additionally enumerate at most \(s\) discretionary exceptions at a cost of at most \(n^{O(s)}\).

For centered \(t_j\) the good alphabets obey \(|z_i|\le R_i+rH/2\). Put all \(r\) changed generators and all exceptional columns in the same bag. It has rank at most \(r+|S|\), and the same outside elimination and physical nonzero test apply. The statement here concerns one elementary prime-field quotient; it does not assert the same basis-completion rule over arbitrary finite rings.

## A limitation of the cyclic test in geometric coordinates

Suppose \(m=\ell\) is prime and \(a_i=c\beta^i\ne0\) in consecutive coordinates with \(\beta\ne\pm1\). If \(\ell>2H^2\), every run of small readings for any unit has length at most \(1+\lfloor\log_2 H\rfloor\). Two consecutive small readings have nonzero denominator and ratio \(\beta\bmod\ell\). The cross determinant of any two such pairs has absolute value at most \(2H^2\), so their rational ratios are equal. In a run of length \(L\ge2\) with reduced ratio \(u/v\), \(v>0\), the first integer is divisible by \(v^{L-1}\) and the last has magnitude at least \(|u|^{L-1}\). One of \(|u|\) and \(v\) is at least two. This proves the bound and gives an input guard for a proposed small-exception budget in this particular frame.

## Executable replay

Run `python3 experiments/cyclic_hnf_carry_reorientation.py`. The fixture uses the actual native lattice at \(n=4,p=41,\omega=3\). Its initial basis is \(X-3,\ X^2-3X,\ X^3-3X^2,\ 41\). The fixture constructor takes a sublattice of cyclic index \(m=3^{45}5^{20}\), scrambles its quotient generator by a seeded unit, and adds an integral combination of sublattice columns to give a primitive supplied vector. The solver receives only \(p,\omega,V,U\). It computes \(m\) from inverse denominators, checks native membership and \(|\det V|=pm\), and derives cap ten from the least squared length of the written columns. The known small native example and the deliberately constructed presentation test acquisition; they do not estimate success on typical inputs. [Portable replay](../code/experiments/cyclic_hnf_carry_reorientation.py)

With \(H=3\), all four identity readings exceeded the height. Fourteen small scalar congruences yielded eleven distinct unit candidates. Two qualified, both with exceptional row 3, physical bag \(\{0,1\}\), and good magnitude bounds \(2,12,6\). The 118-bit carrier was left unbounded in the bag. The replay enumerated the bounded two-site *physical* possibilities there and used exact rational inverse membership for its rank-two integer lattice. Both charts together cost 250 pinned-boundary calls, 9,250 two-site membership tests, and 3,250 outside assignments. They recovered all sixteen nonzero native words through ten, including all eight minima at seven. A separate scan of 2,401 original physical tuples checked the full set.

A second control uses \((\mathbb F_{101})^2\) and a good-row space of rank one. The input-driven list had 2,249 maps, of which 41 attained the three held-back good readings exactly. This checks the basis-completion step where a full-rank good pivot set does not exist.
