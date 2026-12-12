# An index-two neighbor with spanning roots for a rootless quaternary graph

For each dyadic degree \(n\ge16\), there is an ordinarily indecomposable,
even unimodular quaternary graph \(L(f)\) of ring rank two and squared minimum
four with the following property. In the same metric there is a scalar-stable
even unimodular lattice \(A\) whose roots span the ambient space, with
\[
 [L(f):L(f)\cap A]=[A:L(f)\cap A]=2.
\]
When \(n\ge32\), **every** shortest vector of \(L(f)\) belongs to \(A\),
above its first shell of squared length two. This separates arbitrary
two-sided neighbors from the one-sided lower bound
\((3/2)^{n/2}\) for acquiring even one reflection in a rootless unimodular
parent. Two is the smallest possible index on either side for incomparable
lattices. The roots acquired here lie outside the original lattice.
The statement imposes no reflectivity condition on its minimum directions.
[One-sided theorem](REFLECTION_NEIGHBOR_INDEX.md)

## A binary seed and a two-neighbor

Let \(S=\mathbf F_2[X]/(X^n+1)\), let \(k=n/16\), and write
\[
 a_0=1+X+X^2+X^3+X^4+X^6+X^9.
\]
Set \(a=a_0\) when \(k=1\) and \(a=Xa_0(X^k)\) otherwise. In both cases
\(a(1)=a'(1)=1\). The binary double-circulant code
\(C=\{(u,au):u\in S\}\) is doubly even self-dual of minimum eight. Indeed,
in degree 16 the weights of \(a_0+X^j a_0\), for \(1\le j<16\), are six
for \(j=1,2,3,13,14,15\), and ten otherwise. Thus distinct generator rows
have even intersection and each row has weight eight. The rows give a
self-orthogonal space of half dimension, implying \(a_0\bar a_0=1\).
Binary words of weight four are impossible. If either track has weight
one its partner has weight seven, also for the inverse multiplier
\(\bar a_0\). A weight-two first track produces a partner of weight six or
ten. Both projections are injective. For \(k>1\), removing the output
rotation \(X\) and collecting positions modulo \(k\) exhibits \(k\)
disjoint copies of the seed.

In the ordinary orthonormal coordinates on \(\mathbf R^{2n}\), put
\[
 A=\{z/\sqrt2:z\in\mathbf Z^{2n},\ z\bmod2\in C\},\quad
 U=\{z/\sqrt2\in A:\textstyle\sum_i z_i=0\bmod4\},\quad
 h=\frac{\mathbf1}{2\sqrt2},\qquad L=U+\mathbf Zh.
\]
The self-duality and double evenness give an even unimodular \(A\).
Its only roots are \(\pm\sqrt2 e_i\), since a different root requires
a binary word of weight four. The sum vanishes modulo two throughout \(A\),
and \(z=2e_1\) changes the sum by two, so \(U\) has index two.
Also \(2h\in U\) since the all-ones word belongs to \(C\),
\(\langle h,z/\sqrt2\rangle=\sum z_i/4\in\mathbf Z\) on \(U\),
and \(\|h\|^2=n/4\) is even. As \(h\notin A\), the claimed indices and
even unimodularity of \(L\) follow.

The roots of \(A\) all lie outside \(U\). Every word in \(h+U\) has squared
length at least \(2n/8=n/4\). For any two distinct coordinates \(i,j\),
\(\sqrt2(e_i\pm e_j)\in U\). Thus \(\mu(L)=4\), and when \(n\ge32\)
all its minima lie in \(U\). The displayed norm-four words span the space.
Their nonorthogonality graph is connected since vectors sharing exactly
one support coordinate have nonzero pairing and any two vectors on the
same support can be joined via a third coordinate. Every shortest vector
in an orthogonal decomposition lies in a single summand. Connectedness
and spanning therefore force just one ordinary summand.

## A compatible marked action and a systematic quaternary chart

Number both tracks by \(j\in\mathbf Z/n\). Let \(J\) simultaneously
cycle the tracks forward one position, then negate coordinates in the
binary word \(s=(1,a)\). The two cycles each acquire odd sign parity,
since the two weights of \(s\) are one and seven. Thus \(J^n=-I\).
It preserves \(A\). For \(z/\sqrt2\in U\), the change in coordinate
sum is \(-2\langle s,Xz\rangle\), a multiple of four by binary
self-duality. Further \(Jh-h=-s/\sqrt2\in U\), since \(s\) is a binary
word of total weight eight. This gives the marked dyadic action on both
neighbors, of ring rank two.

Set \(f_j^\pm=(e_{1,j}\pm e_{2,j})/\sqrt2\). The orthogonal four-frame
\(2f_j^\pm\) lies in \(U\). The quaternary code of \(L\) in these axes
consists of the residues of \(2\langle x,f_j^\pm\rangle\) modulo four.
They are integral by the four-frame and integrality of \(L\). Its size
is \(2^{2n}=4^n\), the index of the four-frame lattice in \(L\).
The scalar \(J\) permutes the axes up to sign in two cycles of length
\(n\). Orient the axes by the powers of \(J\), starting at \(f_0^+\)
and \(f_0^-\), so each cycle acts as a negacyclic shift. In one cycle
write \(\delta_j=1\) if the line above \(j\) is of minus type. Then
\[
 (1+X)\delta=1+a\quad\text{in }S .
\]
Indeed, at each step the relative sign changes exactly when the two
sign bits in \(s\) at the destination differ. The other cycle uses the
complement of \(\delta\). Formal differentiation at one, well-defined
modulo \(X^n+1\) in characteristic two, gives \(\delta(1)=a'(1)=1\).
Both cycles use an odd number of axes of each type.

For \(z/\sqrt2\in U\) with binary word \((u,au)\), the mod-two
numerators in either cycle are \((1+a)u\). Every \(u\) occurs since
adding two to a single lifted coordinate enforces the sum modulo four.
The condition \(a(1)=a'(1)=1\) gives
\((1+a)S=(1+X)S\), the entire even-parity subspace. On \(h\) the
numerators in the original \(f_j^+,f_j^-\) are respectively one and
zero. Thus \(h\) contributes odd parity on both cycles. Each projection
of the quaternary code surjects modulo two, hence surjects modulo four
by lifting the missing even part with twice a codeword. Equal group
orders make each projection bijective.

The residue map from one cycle to the other is additive and commutes
with the negacyclic shift. It is multiplication by a unit \(f\) in
\(R_n/4R_n\), \(R_n=\mathbf Z[X]/(X^n+1)\). In the oriented axes,
\[
 L=L(f)=\tfrac12\{(u,v)\in R_n^2:v=fu\bmod4R_n\}.
\]
Integrality and evenness give \(f\bar f=-1\bmod4\) and
\(\|f\|^2=7\bmod8\) by pairing the rotations of \((1,f)/2\).
This is the systematic two-track model, including its prescribed marked
action. [Model and congruences](FOUR_FRAME_GRAPH_CLASSES.md)

## What this rules out

The obstruction for a scalar-stable sublattice or overlattice remains
valid. For a sublattice with primitive reflector \(kv\) and \(v\)
primitive in the parent, set \(E=\|v\|^2\) and \(m=E/\gcd(E,2)\).
The scalar orbit of the reflection integrality tests forces the index
to be at least \(m^n/N(H(L,v))\). Unimodularity identifies the latter
ideal with conjugate coordinate content and gives \(N(H(L,v))\le
E^{n/2}\). Odd \(E\ge3\) and even \(E\ge6\) give the uniform bound.
At \(E=4\), divisibility of \(v\) by \(1+i\) would give a parent word of
length squared two, so the dyadic index factor is at least \(2^{n/2+1}\).
Duality applies the same proof to an overlattice. For the two-sided
example the new norm-two words lie outside \(L\).
[Full index proof](REFLECTION_NEIGHBOR_INDEX.md)

The binary seed gives \(A\) an ordinary orthogonal decomposition with
blocks of dimension at most 32. The existing hidden commensurability
theorem therefore already solves exact SVP and CVP here from the marked
Gram input, with \(r=2,\ H=2,\ m=32\). This example demonstrates the
sharp limitation of the one-sided obstruction within systematic rank
two. It supplies one family and asserts no prevalence among quaternary
slopes. [Recognition theorem](COMMENSURABLE_ORTHOGONAL_SVP.md#recognition-at-fixed-ring-rank)

There is also a fixed-rank-24 illustration using \(n\) copies of a
doubly even self-dual length-24 binary code of minimum eight (the
extended Golay code). Make the same \(A,U,h,L\) on \(24n\) coordinates.
For dyadic \(n\ge2\), \(\|h\|^2=3n\) is even and the half coset has
minimum at least \(3n>4\). Rotate the copies with a minus sign at wrap.
The wrap sign set is a whole length-24 block, hence is a codeword with
weight divisible by four. The same calculation preserves \(U\) and
\(L\); the same connected family of norm-four words forces ordinary
indecomposability. The full first shell is shared with \(A\) above
its norm-two shell. The rank-two construction additionally requires the
two-cycle projection proof above.

The exact replay checks the binary seed exhaustively, constructs a
quaternary slope directly from \(h\), and checks the graph congruences
on a generating set of \(L\). [Replay](../code/experiments/two_sided_reflection_neighbor.py)
