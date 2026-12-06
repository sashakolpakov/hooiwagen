# When a cheap chart can force an anti-square equation

Let \(n=2m\) be dyadic, \(J^n=-I\) the signed rotation, and \(A(x)=xx^{\mathsf T}-J^m x(J^m x)^{\mathsf T}\) the anti-square in the original coordinates. The action on symmetric matrices is \(\mathcal T(M)=JMJ^{\mathsf T}\). One can force exact anti-square equations through low-energy integral dual readings. The physical magnitude chart alone has a separate obstruction.

## A whole-input pair test

Work with the original lattice and metric \(q\), and let \(\ell\) be a written integral dual covector. For a physical lattice word define the integer cyclic readings \(r_j=\ell(J^j x)\), with the signed convention \(r_{j+n}=-r_j\). Fix a lag \(1\le d\le m\). The dual Gram of the two rows \(\ell,\ell J^d\) is
\[
                       G_d=\begin{pmatrix}a&b_d\\ b_d&a\end{pmatrix}.
\]
The real minimum energy of a word with these two readings is the quadratic form on the pair with Gram \(G_d^{-1}\), since the directions perpendicular to their two primal duals cost nonnegative additional energy. If both integral readings are nonzero, their squared coordinate norm is at least two. Thus any such word has energy at least \(2/(a+|b_d|)\). This minimum over unrestricted integer readings is exact for the two-dimensional relaxation, attained by \((1,1)\) or \((1,-1)\) with the appropriate sign.

Consequently the strict input test
\[
                              B(a+|b_d|)<2                             \tag{1}
\]
proves \(r_j r_{j+d}=0\) for **every** \(j\) and every original lattice word through cap \(B\). The Gram is the same at every \(j\) by rotation invariance. Evaluating the fixed symmetric row \(\operatorname{sym}(\ell\otimes\ell J^d)\) on the rotated anti-square gives
\[
                    r_j r_{j+d}-r_{j+m}r_{j+d+m}=0.
\]
This is a genuine proper anti-space equation. At \(d=m\) the two dual rows are orthogonal, so the test reduces to \(B a<2\).

For the rank-one native coefficient case the map \(x\mapsto(r_j)_j\) is invertible over \(\mathbb Q\), since every nonzero dual row is cyclic under \(J\). It intertwines rotation with its inverse. The missing lag therefore removes a whole \(m\)-dimensional anti component after changing to the integral reading coordinates. For the full physical support before the change, every lag can have been present. A p-dependent integral dual can be found cheaply by reducing a written basis of \(pP^\vee\) and dividing the output rows by \(p\). Its integrality on \(P\) and each inequality (1) are independently checked.

## Sharpen with separately priced additive intervals

Fix one original orientation chart containing a desired \(f\). For each \(j,d\), any exact supersets of the two readings \(r_j,r_{j+d}\) obtained from its additive score constraints can replace the unrestricted nonzero integers. For example keep exact integer interval or arithmetic-progression unions for the separate readings. Minimize the exact Schur quadratic on pairs in these sets with both coordinates nonzero. A positive energy gap above \(B\) certifies that this pair never occurs. Work in the actual affine section if given. At its closest real point \(x_0\), use the dual Gram computed in the direction space and center the readings at \((\ell J^j x_0,\ell J^{j+d}x_0)\). The perpendicular energy \(q(x_0)\) is added back. Degenerate projections are tested on their actual affine line or singleton.

One can additionally intersect with the exact HNF image of the branch's affine lattice in the same two-coordinate space. Each remaining call is in fixed dimension, with the written number of interval pieces and their bit costs charged. Numerical enumeration of short readings is another valid backend at polynomial grade. If all \(j\) tests exclude a nonzero pair at a given lag \(d\), the original orbit obeys the anti-square annihilator, even when the orientation chart broke scalar symmetry. The same physical \(f\) was used in all tests by applying the rows \(\ell J^j\) to that chart. No single joint counter for all rotations is required.

A separate sufficient test needs only an upper bound on \(\sum_j r_j^2\). If this gives support size at most \(s\) with \(\binom{s}{2}<m\), some undirected lag is absent. Try the \(m\) candidate anti-square rows to cover the unknown lag. The same rule applies after passing to a dyadic quotient of positions. If only \(s\) quotient classes can be occupied and \(\binom{s}{2}<\lfloor h/2\rfloor\) for quotient length \(h\), there is a missing nonzero undirected quotient class. It removes every actual lag projecting to that class. This is a degree-two support bound. It can use any written cyclic integral sensor, including an input nonzero finite difference of a dense initial reading. The exact smallest missing class can also be computed once the support is known.

There is a useful finite-place version. If \(B a<4\), all \(r_j\) are ternary. Their parity then gives their exact support. A verified finite list of physical parity representatives supplies the corresponding list of support profiles in the cyclic integral reading coordinates. Exact fourth data modulo two can supply a finite list of parity candidates by dyadic quadratic-module reconstruction. Any missing lag in each candidate profile then gives that candidate's true rational anti-square cut. More generally if the allowed absolute readings are below \(q\), a residue zero at a site modulo \(q\) forces a literal zero there. The cost of verifying the finite-place parity data or the additive interval envelope remains part of the test.

## Combine compatible modular defects without a product counter

For one common covered orbit, suppose separate input calculations price superspaces for its integral anti-square coordinates modulo pairwise coprime auxiliary primes \(q_i\). Include all rotations of each constraint. Pull back the congruences by HNF to a full-rank lattice \(\Lambda\) in the actual integral anti-coordinate lattice. Its index is the product of the local indices, by CRT. The calculation can be useful even when the individual rational quadratic spans before reduction have full rank.

Use the Frobenius metric on the anti matrices, with the original physical metric on each leg. Orthogonality under the quarter turn gives
\[
                              \|A(f)\|_{\mathrm F}^2=2q(f)^2.
\]
If a nonzero written dual row in \(\Lambda^\vee\) has dual norm below \(1/(\sqrt2 B)\), its pairing with each covered anti-square is an integer of absolute value below one. Hence it is zero. Clearing denominators gives an exact rational anti-square annihilator valid across the orbit. LLL on the actual inverse lattice yields an input-checkable test for such a row. For example a sufficient determinant bound in dimension \(D\) is
\[
     \operatorname{covol}(\Lambda)^{1/D}
                 > \sqrt D\,2^{(D-1)/2}\sqrt2 B
\]
by the Euclidean first-vector bound and the LLL approximation. The actual row test can succeed at smaller index. This route charges all modular span and coverage computations. It does not assume that enough moduli give a defect, and the displayed determinant condition may be too large on dense inputs.

## A sign and density obstruction in the ordinary coordinates

Fix the true nonzero magnitudes \(d_i\) on a physical support \(S\), and temporarily allow all signs \(x_i=d_i\varepsilon_i\). Walsh isolation on the sign cube separates the fixed squared diagonal from every symmetric pair \(E_{ij}=e_ie_j^{\mathsf T}+e_je_i^{\mathsf T}\) with \(i,j\in S\). Apply \(I-\mathcal T^m\) and close the resulting span under rotations. Each attained undirected cyclic separation \(1\le d\le m\) contributes exactly one \(m\)-dimensional anti component. For \(d<m\), the \(n\) ordinary pairs of that separation are paired by the quarter turn, leaving \(m\) anti directions. For \(d=m\), the \(m\) antipodal pairs are already anti. The diagonal contributes one more \(m\)-dimensional component whenever the squared magnitudes are not \(m\)-periodic, since the diagonal anti action has irreducible polynomial \(X^m+1\).

For an original native minimum this diagonal is nonzero. A periodic squared profile gives \(f\equiv J^m f\bmod2R\), and thus \((f-J^m f)/2\) is original native of energy \(q(f)/2\). Hence the exact anti multiplicity of the known-magnitude sign envelope is
\[
                          1+\#\{\text{attained undirected separations}\}.
\]
It is full if every lag occurs. A sign-invariant auxiliary partition cannot shrink this envelope.

This conclusion also holds on an affine binary sign slice if its dual code has no word of weight two or four. The characters \(\varepsilon_i\varepsilon_j\) then stay distinct and nonconstant on the slice, so the same Walsh isolation applies. The condition includes pinning one sign. For uniform random linear masks it holds with failure probability at most \(2^{k-s}\sum_{r=1}^4\binom{s}{r}\) for \(k\) rows on \(s\) active signs. A finite deterministic test for an arbitrary affine slice groups the diagonal and pair characters modulo the dual code and sums their signed coefficient matrices inside each class before taking the rotated span.

Finally, any subset retaining more than three quarters of the sign cube has the same anti-span, even for nonlinear tests. A nonzero real Boolean polynomial of degree at most two is nonzero on at least one quarter of the cube, by induction splitting a highest-degree variable. If a test row is nonzero on the original rotated span, some one of its rotated quadratic readings is such a polynomial. It cannot vanish on the retained set. For an integral row and retained record weights at least \(w_0\), its rotated sum of squares is at least \(w_0(|E|-3\cdot2^{|S|}/4)\) on a retained set \(E\). Thus a high-coverage window of this kind cannot generically supply a small positive quartic loss certificate.

## Exact finite controls

Run the companion replay with Python 3, python-flint and SymPy.

~~~text
python3 experiments/anti_mask_forcing.py
~~~

The code derives both the primal cap and the dual sensor from the input by ordinary LLL. It proves (1) with exact integers and bounds \(\sum_j r_j^2\) by exact positive definiteness of a rational matrix. The finite replay also exhausts the resulting small integer reading ball, inverts the sensor, and independently compares all outputs against the original coefficient ball.

| Input | LLL cap | Lags excluded directly by (1) | Proved reading energy cap | Reading vectors checked | Missing lags after exact reading-ball price |
|---|---:|---|---:|---:|---|
| \(n=8,p=881,\omega=767\) | 7 | 3 and 4 | 3 | 577 | 1, 2, 3 and 4 |
| \(n=8,p=337,\omega=191\) | 6 | 4 | 2 | 129 | 2, 3 and 4 |
| \(n=8,p=113,\omega=35\) | 5 | none | 4 | 1,713 | 1 and 4 |

The original supports at \(p=881\) have size seven and every lag occurs. The exact rank of their rotated magnitude envelope is 20, the full anti dimension. Pinning the true total sign parity leaves that rank 20. The actual input dual row proves two lag exclusions before any physical word or sign branch is examined. The small transformed reading ball finishes these finite examples. On typical dense hard primes the whole-input test (1) cannot be assumed: the norm lower bound for every nonzero dual row is already \(p^{-2/n}\), while the native minimum grows linearly. The separately priced chart or modular refinements are additional measurable conditions.
