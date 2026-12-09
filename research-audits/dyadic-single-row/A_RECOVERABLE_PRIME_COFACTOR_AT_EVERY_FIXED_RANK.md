# A recoverable prime cofactor for every fixed-rank input

Fix module rank \(r\) over \(R=\mathbb Z[\zeta_{2n}]\) with dyadic \(n\ge4\). Every positive rational marked input for exact SVP reduces to a Euclidean single-check instance
\[
    H_P=\{z\in R^r:\textstyle\sum_i c_i z_i(a)=0\bmod p\},\qquad
    P=(p,\zeta-a),\quad c_r=1.
\]
One can **force** the indexing prime \(P\) to have an integral multiplier \(g\) with \((g)=P D\) for a degree-one prime \(D\) of distinct rational norm \(q<p\). From \(n,p,a\) alone a deterministic polynomial-bit search produces a list containing \(D\) and a root-of-unity multiple of \(g\). The list has \(O(1+\log p)\) entries up to associates. The reduction can require \(\log q\ge n^2\) or any other prescribed polynomial lower bound on \(\log q\). In particular this generator can have exponentially large normalized squared length even in the invariant metric most favorable to it.

The reduction takes expected classical polynomial bit time at fixed \(r\). It composes two same-rank prime compilations, with ordinary duality between them. The second determinant metric is exactly constant. This allows one to use the fixed reference shape \(1\) in the cofactor search on every input. The first compilation and the inverse-transpose map are the existing prime-check and prime-label constructions. [Single Euclidean check at the original rank](SAME_RANK_EUCLIDEAN_SPLIT_PRIME_REDUCTION.md) · [Inverse-transpose prime labels](SAME_RANK_PRIME_LABELS_FOR_AFFINE_BALLS.md) · [Real-line cofactor recovery](RECOVERING_A_PRIME_COFACTOR_WITHOUT_ITS_SCALE.md)

## Compiling the dual, then the primal

Write the input in its integral basis with positive Gram \(G\) and integral root mark \(J\). Clear a rational grade denominator and obtain a written integer grade \(B\ge1\) from any nonzero column. All tolerances below may be tightened. Take \(e=1/(100(B+1))\). The dual in its dual basis has Gram \(G^{-1}\) and mark \(J^{-\mathsf T}\).

Apply the same-rank compiler to this dual, requiring relative squared error at most \(e\) and imposing the desired lower cutoff on its prime \(q\). It produces a rational coordinate map \(A:\mathbb Z^{nr}\to H_Q\) onto an integral one-check lattice at \(Q\mid q\), with ordinary coefficient metric. For some \(Y_1>0\),
\[
     (1-e)Y_1^2G^{-1}\preceq A^\mathsf T A\preceq(1+e)Y_1^2 G^{-1}.
\]
Consequently \(A^{-\mathsf T}\) maps the original source onto \(H_Q^\#\); in its pullback metric the squared comparison factors relative to \(G\) are \(Y_1^{-2}/(1+e)\) and \(Y_1^{-2}/(1-e)\). The dual map again intertwines the original mark with the ordinary signed shift, because that shift is orthogonal.

Use integer lifts of the first check's coefficients in a triangular shear. Adding the other rows with these coefficients to the row whose coefficient is one gives an integral coordinate constrained to \(Q\). A permutation puts that row first. Inverting this change gives
\[
       H_Q=U(Q\oplus R^{r-1}),\qquad U\in\mathrm{GL}_r(R),\quad\det U=\pm1 .
\]
In the coefficient metric the adjoint is conjugate transpose, \(R^\#=R\) and \(Q^\#=\bar Q^{-1}\). Indeed a vector pairs integrally with every element of \(Q\) exactly when its conjugate times \(Q\) lies in the normalized trace dual of \(R\), which is \(R\). Hence \(H_Q^\#=U^{-*}(\bar Q^{-1}\oplus R^{r-1})\). Its Hermitian matrix in these latter coordinates is \(U^{-1}U^{-*}\), with determinant one as an identity in the field. To use the integral first ideal in the published compiler, use \(J_2=q\bar Q^{-1}\) and divide its first coordinate by \(q\) in the map. The Hermitian determinant becomes exactly \(q^{-2}\) at every place. This step works even when individual entries of the transported Gram are large.

Apply the second same-rank compiler in this specified Steinitz presentation, bypassing redundant coordinate conversion. Put \(d=n/2\) and choose \(j\) least nonnegative with \(q\le2^{jd}\). Require its determinant sampler to have relative spread at most \(\eta_j/2\), where \(\eta_j=2^{-3d-14-2j}\), as well as meeting the compiler's own metric tolerance. Choose \(p>q\) and large enough for all its rounding tests. It gives \(x'\in J_2^{-1}\) with \(P=(x')J_2\). Since the target determinant is rational, the ratio of the largest to the smallest conjugate of \(x'\bar x'\) is at most \(1+\eta_j/2\). Thus
\[
       g=qx',\qquad (g)=P\bar Q,\qquad
       \max_\sigma\left|\frac{|\sigma g|^2}{\operatorname{GM}(g\bar g)}-1\right|\le\eta_j .
\]
The second precision depends on the already known \(q\). The first precision uses only the original grade gap. There are exactly two stages, each of polynomial written cost in its own input at fixed \(r\). The sample does not have to satisfy a precision defined by its own output prime.

Choose the second squared metric error at most \(e\) as well. For some positive scalar the composed lower and upper metric factors are \(D_e^{-1}\) and \(D_e\), where \(D_e=(1+e)/(1-e)\). Since \(D_e^4 B<B+1\), any shortest output pulls back to an original shortest word. If \(\mu_0\) is the final minimum, all original ties are obtained from the final through-ball list at grade \(D_e^2\mu_0\) by inverse transport and exact grade filtering. The reduction recovers one minimum from one shortest word. Listing all ties requires the indicated through-ball service.

## Blind recovery on the output

Run the real-line algorithm with \(I=P\), \(\alpha=\Phi=1\), and \(M_*=2^{hd}\) for every \(0\le h\le\lceil(\log_2 p)/d\rceil\). Use HNF, ordinary weighted LLL, prime-index tests and prescribed generation as there. Keep only prime cofactors smaller than \(p\). The iteration \(h=j\) has the right bound and tolerance for \((g)=P\bar Q\). Since \(q\) is prime and \(d\ge2\), it is \(d\)-th-power-free at every height. At most two ideals pass per iteration, and a norm-prescribed generator is unique up to the \(2n\) roots of unity on each ideal. Every returned ideal and element is verified exactly. The index \(q\) and its split place are absent from the decoding input. Degrees one and two can instead be solved in bounded ordinary dimension for fixed \(r\).

This normal form separates two costs. The determinant prime has an acquired subideal generator with a known relative ideal index. Optimizing the entire row \(c\) remains a separate problem. For example, lift the coefficients to shear the last check into one coordinate. Substituting \(P=gD^{-1}\) in that coordinate yields a smaller-norm inverse prime and free lanes, with the exact Gram from the shear and multiplier. Its minimum in that Gram is still needed. In rank one, repeating the constant-shape test on the unweighted ideal \(D^{-1}\) at its prime-index scale can simply return \(1\): its subideal is \(R\), with the same cofactor \(D\). This supplies no strictly decreasing measure for that recursion. The forced and recoverable prime cofactor is an all-input promise for the output. A quasipolynomial optimizer for all outputs with this promise remains open.
