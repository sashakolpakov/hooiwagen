# Recovering conductor lines from finite Hermitian relations on walks

A signed walk graph can have full Hermitian feature span over the number field and still give a useful congruence. Each such congruence supplies a linear constraint on the same pair of physical quadratic expressions. Their joint lattice index is computable before any local slope or native word is chosen. In the example below it identifies two conductor lines from 38,912 walks.

Let \(n=2m\ge8\) be dyadic, \(X=\zeta_{2n}\), \(Y=X^2\), \(Z=Y^2\), \(F=\mathbb Q(Y)\), and \(E=\mathbb Q(Z)\). Write \(S=O_F\) and \(\tau Y=-Y\). For a physical word \(a+Xb\), multiplication by \(X\) acts on its two integral \(F\)-coordinates by \(J(a,b)=(Yb,a)\). Use the coefficient metric \(q\) and a bound \(q(a)+q(b)\le B\). Assume that the graph data used for each relation cover this word and its rotation, or that coverage of the same relation on the two words has been certified separately. A sufficient input condition is coverage of all signed rotations of every original minimum at the trial bound. [Path graphs and the characteristic-zero test](HERMITIAN_WALK_LINES.md)

## The determinant row

For one ideal \(\mathfrak a\subseteq O_E\), let a verified congruence on both words be
\[
 H(a,b)=A a\tau a+B_0 a\tau b+\tau(B_0)b\tau a+D b\tau b
       \equiv0\pmod{\mathfrak a},
 \qquad A,D\in O_E,\quad B_0\in S .
\]
Set \(I=\mathfrak a S\). The two evaluations \(H(a,b),H(J(a,b))\) give a matrix whose product with \((\tau a,\tau b)^{\mathsf T}\) belongs to \(I\oplus I\). The rows of the matrix are
\[
 (Aa+\tau(B_0)b,\ B_0a+Db),\qquad
 (Da+YB_0 b,\ -Y\tau(B_0)a-Y^2A b).
\]
Its determinant is \(U(a^2+Yb^2)+Vab\), with the written coefficients
\[
 U=-YA\tau(B_0)-B_0D,\qquad
 V=-Y^2A^2-Y\{\tau(B_0)^2+B_0^2\}-D^2 .
\]
The adjugate identity places this determinant times each of \(\tau a,\tau b\) in \(I\), at every residue characteristic and every local splitting type.

Collect every available row, allowing different forms, ideals, powers and overlapping moduli. Compute by integer normal form the single \(S\)-module
\[
 \mathcal L=\{(x,y)\in S^2:U_i x+V_i y\in I_i\ \text{for every }i\}.
\]
For a genuine nonzero word take \(\lambda=\tau a\) if \(a\ne0\), and \(\lambda=\tau b\) otherwise. The *same* \(\lambda\) works for all rows. Thus the nonzero pair
\[
     w=\lambda(a^2+Yb^2,\ ab)
\]
belongs to \(\mathcal L\). The algorithm uses \(\mathcal L\) directly. It does not need to find \(\lambda\). The coefficient multiplication inequality \(\|uv\|_2\le\sqrt m\|u\|_2\|v\|_2\) follows from the negacyclic convolution and Cauchy–Schwarz. It bounds \(q(a^2+Yb^2)+q(ab)\le2mB^2\) and \(q(w)\le C=2m^2B^3\), with \(q\) on a pair denoting the sum of the two costs.

If the measured index \([S^2:\mathcal L]>C^m\), take the canonical lattice filtration prefix at length \(\sqrt C\). It contains every vector of squared cost at most \(C\). The prefix is stable under the scalar isometry \(Y\), so its rational span is an \(F\)-subspace. It cannot have \(F\)-rank two because the full coefficient covolume exceeds \(C^m\). Hence either the cap is empty or one \(F\)-line contains \(w\). For a generator \((r,s)\) of that line, factor
\[
                    s(a^2+Y b^2)-r ab=0
\]
over \(F\). It is a nonzero binary quadratic and gives at most two \(F\)-lines, including possible axes. Intersect the returned lines with the original lattice and retain the original metric for subsequent calls. The index test charges all selected congruences simultaneously and detects common factors of their coefficients automatically. A smaller measured index supplies no rank conclusion by this argument. [Filtration and rank bounds](RATIONAL_CONTROL_LINE_CUTS.md)

At an odd inert prime \(\mathfrak P=\mathfrak q S\) one can omit \(\lambda\). To see this in the DVR, write \(s_0=\min(v_\mathfrak P(a),v_\mathfrak P(b))\) and use a uniformizer from \(E\). If \(2s_0<T\), divide the arguments of both congruences by its \(s_0\)-th power and work at precision \(T-2s_0\). At least one of the two conjugate arguments is now a unit. The adjugate identity yields the determinant congruence at this precision. Restoring its homogeneous degree two restores the full \(T\). If \(2s_0\ge T\), both quadratic coordinates already vanish modulo \(\mathfrak P^T\). With only these inert rows, \(C=2mB^2\) suffices.

For an odd inert residue field \(k\) of \(E\), the element \(Z\) is nonsquare in \(k\), and \(-1\) is a square because \(i\in E\). Hence the map \(H\mapsto H(J\,\cdot)\), whose square is multiplication by \(-Z\), takes a primitive Hermitian form to a second form independent modulo \(\mathfrak q\). Independence here also holds over the quadratic residue extension \(k'\): two proportional nonzero Hermitian matrices have scalar of proportionality fixed by the involution. If the determinant polynomial vanished identically in two variables, the two associated linear maps over \(k'\) would have pointwise proportional images. When one map is invertible their composite with its inverse fixes every line, hence is scalar. For rank-one maps the images must be the same line, as is seen from their product of linear factors; Hermitian symmetry then gives the same kernel and proportional matrices. Thus at least one of \(U,V\) is a unit locally and this row contributes the full index \(N\mathfrak P^T\). The measured-index procedure also works when this criterion does not apply.

## Computing sound relations at finite precision

Write \(a=a_0+Ya_1,\ b=b_0+Yb_1\) and \(a\tau b=c_0+Yc_1\). Propagate the nine coordinates \(1,a_0,a_1,b_0,b_1,a\tau a,c_0,c_1,b\tau b\). Translation by a written integral edge is linear on this enlarged row. For instance translating \(a\) by \(u\) adds \(\operatorname{Tr}_{F/E}(a\tau u)+u\tau u\) to its norm. Start at the lift of zero and, at each state, take the sum of the translated predecessor modules over \(O_E/\mathfrak a\). By induction this gives the full module generated by all actual path rows. The same run can serve arbitrarily many paths. Its integer implementation uses the \(O_E\)-multiples of generators in an integral basis and includes the modulus lattice in every HNF reduction. Torsion rows must be retained even when they vanish over the residue field at the first digit. Project the terminal module to its last four coordinates and compute its modular annihilator.

If graph inverses have rational denominators, clear a known common denominator \(d\) on **all** physical labels before propagation. On a native input the computed evaluation is then \(d^2 H(f)\). To infer \(H(f)\), pass from the computed ideal \(\mathfrak a\) to \((\mathfrak a:(d^2))\cap O_E\); at a prime of depth \(T\) this loses \(\min(T,2v_{\mathfrak q}(d))\) digits. A unit denominator loses none. Converting a row on the two cross-coefficients to a Hermitian trace also requires its scale to be accounted for: the cross term is \(2u c_0+2Zv c_1\) for \(B_0=u+Yv\). At odd primes \(2,Z\) are units. At other places one may multiply the whole reading by two and use the resulting integral Hermitian form. Compute its actual index after this conversion. The graph must certify the same congruence at both needed rotations; one arbitrary eigenvalue reading on a single orientation supplies only one row of the matrix.

There is also an input search for the moduli and forms when the integral terminal module \(W\subset O_E^4\) of the four coefficient readings has full field rank. Compute \(W\) by the same transfer over the integers after clearing common denominators. The bit heights are polynomial in the written graph and field data: a path sum has at most the depth times the largest integral edge coefficient, and the lifted entries are quadratic; integer minors bound the HNF sizes. Let \(I_0=[O_E^4:W]\). A primitive coefficient-row annihilator modulo \(\mathfrak q^j\) requires \(\mathfrak q\) above a prime dividing \(I_0\), with \((N\mathfrak q)^j\le I_0\): its image on \(O_E^4\) is the whole residue ring and vanishes on \(W\). Factor the written integer \(I_0\) and decompose those primes in \(E\). This takes polynomial quantum time for the integer factoring, with ordinary polynomial-time field and ideal arithmetic using bounded-error residue-field factoring. Test all depths through the displayed bound. The result covers primitive modular **coefficient** relations on this domain, with the subsequent denominator and trace conversions described above.

At each depth compute generators \(h_i\) of the modular annihilator and use integral Hermitian representatives of them. Include all \(h_i\) and \(h_i+h_j\) in the determinant computation. Since \((U,V)\) depends homogeneously and quadratically on the form, the determinant constraint for every linear combination of the generators is implied by these rows. Expanding the square gives the pair polarizations by subtraction, also in residue characteristic two. Thus one need not scan the residue field for a beneficial choice of coefficients. A primitive row at a useful prime may also be supplied separately.

Field arithmetic, congruence module sums, index checks and the final quadratic factorization have polynomial bit cost in the written DAG, field degree and modulus bit lengths. The subsequent filtration and child searches have the costs of the underlying tower algorithm. No bound forcing a sufficient modular defect on every input is known.

## A graph whose rational span is full

Take \(n=8,\ p=257,\ \omega=2,\ P=(2-X)R\). Its squared minimum is five and all minima are signed rotations of \(2-X\). Set \(M=5^{12}\) and \(D_0=1+2mM\). The integral reading on \(P\) is \(h=2D_0 f/[(1-Y)(2-X)]\). Indeed \(2/(1-Y)=1+Y+\cdots+Y^{m-1}\). Every minimum reads as alternating zeros and entries of magnitude \(D_0\). Use either parity for the active sites, allowing active entries \(\pm D_0,\pm(D_0-M)\) and inactive entries \(0,\pm M\). This signed overlap window includes every minimum at reading cap \(mD_0^2\). A reduced active magnitude saves \(2D_0M-M^2\), which exceeds the maximum extra cost \(mM^2\). The graph therefore needs only two flags: whether an active magnitude was reduced and whether any inactive entry was nonzero. The cap accepts exactly the paths with a reduction or with all inactive entries zero. Their physical inverses can be fractional.

The replay propagates exact modules at the prime of \(\mathbb Z[i]\) with \(i\equiv2\bmod5\); \(i\) is lifted at the actual precision. Here \(2D_0\) is a unit. At the auxiliary reduction \(i=5\bmod13\) the terminal feature module has rank four, proving its characteristic-zero rank four. At precision \(5^{13}\) the measured integer Smith invariants are \(1,1,5^{12},5^{12}\). At \(5^{12}\) the 38,912 accepted paths use 555 edge-generator transfers. One primitive learned row gives a linear kernel of index \(59{,}604{,}644{,}775{,}390{,}625>4000^4\), where \(4000=2m^2B^3\). In this rank-eight integer calculation exact Gram–Schmidt tail bounds leave four integral directions on one verified \(F\)-line, so a stronger filtration oracle is unnecessary. Factoring the invariant quadratic returns precisely the physical slopes \(-2\) and \(-Y/2\). Each has an original integral word of energy five. The graph and its perturbation were chosen to exercise recovery at finite precision. They do not establish coverage for unrelated native instances. [Standalone finite-precision replay](../code/experiments/hermitian_walk_congruences.py) · [Growing-base minimum certificate](GROWING_BASE_AFFINE_FOLDS.md)
