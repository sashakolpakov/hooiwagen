# Exact SVP from coupled coordinate signs

Alexander Kolpakov

Let \(L=B\mathbb Z^{rn}\subset\mathbb Q^{rn}\) have full rank and a positive rational Gram matrix \(G\) in the written coordinates. On each of the \(r\) tracks the same signed shift \(J\) has \(J^n=-1\), with \(n\) dyadic. Assume \(JL=L\) and \(J^tGJ=G\). For an abstract marked module one can choose a rational field basis by linear algebra and use its power-basis tracks. The parameters below refer to the resulting chart.

Compute the full group \(V\) of diagonal coordinate signs preserving both \(L\) and \(G\). Write \(d_t\) for the number of distinct characters of \(V\) appearing in track \(t\). At fixed \(r\), one exact shortest word and its squared grade can be found deterministically in
\[
 n^{O_r(1)}2^{O_r(\sum_t n/d_t)}\operatorname{poly}(\beta)
\]
bit operations, where \(\beta\) is the written input size. The same bound with constants depending also on \(C\) lists the whole ball through \(C\mu(L)\) for fixed \(C\ge1\). In particular this gives strict quasipolynomial time when every \(n/d_t=O(\log^2(2+n))\). Signs on different tracks may be coupled by arbitrary binary linear relations.

## Acquiring the signs

In the split rational algebra with coordinatewise multiplication form the order
\[
 A=\{a\in\mathbb Z^{rn}: B^{-1}\operatorname{diag}(a)B
       \text{ is integral},\quad a_i=a_j\text{ when }G_{ij}\ne0\}.
\]
A common denominator of all the matrices \(B^{-1}E_{ii}B\) times every integer vector constant on the connected components of the nonzero Gram entries lies in \(A\). Thus \(A\) is a full order in that product of copies of \(\mathbb Q\). Clearing denominators and taking integer normal forms gives a basis, and coordinatewise products in the basis give its structure constants. All these data have polynomial bit length. A finite-order element is exactly a vector of signs in \(A\). It is its own inverse, so lattice inclusion is equality, and the Gram equalities are precisely the sign isometry condition. Lenstra and Silverberg compute generators of the roots of unity of a written order deterministically in polynomial time. Convert signs to bits and take a binary basis. This acquires the whole group without enumerating its elements. [Lenstra–Silverberg, *Roots of unity in orders*](https://arxiv.org/abs/1509.02612)

## Bounded integral multiples of the joint projections

Let \(c_{t,i}\in V^*\) read the sign bit at site \(i\) of track \(t\). Conjugation by \(J\) preserves \(V\) and cyclically permutes these column characters, including at the signed seam. Each is nonzero since \(-I\in V\). On the cyclic span of one track's columns, the shift \(T\) has minimal polynomial \((T+1)^l\) for some \(1\le l\le n\), since \(T^n=1\) in characteristic two. The first \(l\) consecutive powers of a generating column are independent, as are any \(l\) consecutive ones. Its orbit length is \(d_t=2^{\lceil\log_2 l\rceil}\le2l\). Cut the distinct orbit in two consecutive pieces of length at most \(l\). Over all tracks the distinct columns are therefore covered by at most \(2r\) independent sets.

Fix a target column \(c\) and one independent set \(U\). If \(c\in U\), a linear bit takes value one only at \(c\) on \(U\). If \(c\notin\operatorname{span}U\), a bit separates it from all of \(U\). If \(c\) is an even sum from \(U\), the bit equal to one on every member of \(U\) separates it. In the remaining case \(c\) is an odd sum of at least three members. Assign three summands the two-bit values \(01,10,11\), and assign all other members \(01\). The sum giving \(c\) has value \(00\), whereas every member has a nonzero value. Extend each bit linearly to \(V^*\). Keeping the value at \(c\) in all these tests isolates \(c\) among all appearing columns with at most \(4r\) bits. All extensions are ordinary binary linear solves.

Each test is evaluation at a sign isometry \(D\in V\). Its retained-space projection is \((I+D)/2\) or \((I-D)/2\). Their product is the coordinate projection \(P_c\) onto precisely the positions with character \(c\). The distinct character spaces are mutually \(G\)-orthogonal. Therefore \(2^{4r}P_cL\subset L\). In fact the least positive integer \(h_c\) with \(h_cP_cL\subset L\) is the common denominator of \(B^{-1}P_cB\), which can be computed directly and divides \(2^{4r}\).

## Searching the physical sections

For any word \(w\), each occupied character contributes at least \(\mu(L)/h_c^2\) to its energy, by applying \(h_cP_c\). A first word has support \(U\) with \(\sum_{c\in U}h_c^{-2}\le1\). In case of equality each nonzero \(h_cP_cw\) is itself a pure winner. Thus one may search pure sections and supports with strict inequality. The number of occupied characters is at most \(2^{8r}\), and each character occurs at most \(\sum_t n/d_t\) times. Impose zeros away from a trial support on the **original** lattice by integer normal form, and use exact ordinary SVP on the resulting section. This charges unsuccessful supports and all constraints across tracks. The largest actual section rank can replace the displayed rank bound.

For the full list keep supports with \(\sum h_c^{-2}\le C\), including equality, after obtaining \(\mu(L)\). In a section \(S\) of rank \(s\), take \(k=1+\lfloor2\sqrt C\rfloor\). At most one point of the ball belongs to any class of \(S/kS\), by the triangle inequality and \(\mu(S)\ge\mu(L)\). Exact affine CVP per class costs \(2^{O_C(s)}\operatorname{poly}(\beta)\) in total. Keep only exact supports to avoid duplicates. This computes ordinary counts and thus also counts divided by \(2n\) on positive marked shells, at any desired integer precision. [Ordinary rational-Gram costs and the glue-exponent support bound](PHYSICAL_GLUE_TREE_COST.md) · [Component support at a dyadic precision](DYADIC_PHASE_SYNDROME_SELECTION.md)

For a single track of sign rank \(s\), one can use an especially simple scale. Let \(d=2^{\lfloor\log_2 s\rfloor}\). The sign code is a cyclic binary ideal, necessarily \(((1+X)^{n-s})\). It contains \((1+X)^{n-d}=\sum_{j<n/d}X^{jd}\) and its shifts, giving independent flips of the \(d\) residue classes. The projections onto these coarser blocks have \(h\le2\). Three occupied blocks suffice for one optimizer by the equality argument, at cost \(n^{O(1)}2^{O(n/s)}\operatorname{poly}(\beta)\). At the other extreme a unary odd split-prime evaluation kernel with row \((1,\omega,\ldots,\omega^{n-1})\) admits only the two constant coordinate signs: preservation of its reduction forces the signed row to be a scalar multiple of the original row. The acquisition and cost above apply there with \(d_1=1\).
