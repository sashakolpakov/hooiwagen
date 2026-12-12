# An exact half-degree cut from corrected native carriers

Let \(n\) be an even power of two, let \(p\) be an odd prime, and let \(\omega\in\mathbf F_p\) have order \(2n\). In \(R=\mathbf Z[X]/(X^n+1)\) use squared coefficient norm \(q\) and the native ideal \(P=\{f:f(\omega)=0\}\). Write \(Jf=Xf\). A nonzero residue \(g\) gives the integer row \(h_i=[g\omega^i]_p\), using representatives in \((-p/2,p/2)\).

A corrected carrier is \(h'=D h+pz\), with \(D>0\), \(p\nmid D\), and \(z\in\mathbf Z^n\). Put \(m=n/2\). Impose the \(m\) homogeneous equations

\[
                 \langle h',J^{2r}x\rangle=0,\qquad 0\le r<m.       \tag{1}
\]

The integral kernel is saturated, lies in \(P\), and has rank one over the degree-\(m\) ring \(S=\mathbf Z[Y]/(Y^m+1)\), \(Y=X^2\). In particular, pricing it means solving an ordinary shortest-vector problem in half the field degree. The metric is the restriction of the original coefficient norm. The question is which carrier retains a minimum. Every mixed minimum admits one, and a sparse correction of unknown height can be acquired at bounded cost.

## Local proof and orientation

The following calculation also applies to any divisor \(m\mid n\), with \(d=n/m\), \(Y=X^d\), and rotations \(J^{dr}\). Write \(f=\sum_{j<d}X^j f_j(Y)\), \(H=\sum_{i<n}h_iX^i=\sum_{j<d}X^jH_j(Y)\). The bar denotes complex conjugation. Projection onto the coefficient of \(X^0\) in the basis \(1,X,\ldots,X^{d-1}\) gives

\[
         \operatorname{pr}(H\bar f)=\sum_{j<d}H_j\bar f_j.
\]

Its \(Y^r\) coefficient is \(\langle h,J^{dr}f\rangle\). Indeed the coefficient of \(X^{dr}\) in \(H\bar f\) is the constant coefficient of \(H\overline{X^{dr}f}\). This fixes both the sign of the cyclic wrap and the choice of prime below. With \(H'\) in place of \(H\), vanishing of the projection is a single conjugate-linear equation over \(\mathbf Q(Y)\). The coefficient row is nonzero, as its constant digit is nonzero modulo \(p\). Its kernel is a field subspace of dimension \(d-1\), stable under \(Y\), and the full integral intersection is saturated. Its first equation reduces to \(Dg\,x(\omega)=0\) modulo \(p\).

Fix \(f\in P\). Then every \(J^{dr}f\in P\) and \(U=\operatorname{pr}(H\bar f)/p\) belongs to \(S\). Put \(A=\sum_j S\bar f_j\). At primes away from \(p\), all \(H_j/p\) are integral. Modulo \(p\),

\[
           H_j(Y)=g\omega^j\sum_{r=0}^{m-1}(\omega^dY)^r .
\]

This vanishes at every child root except \(Y=\omega^{-d}\), where its value is \(gm\omega^j\ne0\). Since \(p\) splits without ramification, \(H_j/p\) is locally integral at every prime above \(p\) except \(\mathfrak p_-=(p,Y-\omega^{-d})\). Hence \(U\in A\) locally everywhere except possibly there. If some \(f_j(\omega^d)\ne0\), then \(\bar f_j(\omega^{-d})\ne0\) and \(A_{\mathfrak p_-}=S_{\mathfrak p_-}\). Integrality of \(U\) finishes the local check. Fractional ideal membership at all primes gives \(U\in A\). Consequently there are integral \(z_j\in S\) such that \(\sum z_j\bar f_j=-U\). Assembling them gives a correction with \(D=1\) that annihilates all \(m\) rotations.

In the exceptional case every block vanishes at \(\omega^d\). Each nonzero \(X^j f_j(Y)\) is then itself a native word. If there is more than one, each has strictly lower energy because the coefficient supports are disjoint. Thus an actual minimum is either covered by the preceding construction or has a single nonzero block. At a half-degree split the latter case is priced by the pure child \(\{a\in S:a(\omega^2)=0\}\) with its coefficient metric. The two placements have equal cost. These statements require no comparison between \(B^{m/2}\) and \(p\).

## Acquiring a sparse correction

Suppose \(0<q(f)\le B\) with integral \(B\ge1\). Let \(M\) have rows \(J^{dr}f\), and let \(u=-Mh/p\). Each entry of \(u\) has magnitude at most \(B/2\), since \(\|f\|_1\le q(f)\). Each row of \(M\) has norm at most \(\sqrt B\). Its integer image is the coefficient lattice of \(A\) in the local proof. The carrier equations for \(f\) ask for \(Mz=Du\).

Suppose first that some integral correction with \(D=1\) uses a support \(J_0\) of size at most \(s\ge1\). Put \(t=\operatorname{rank}M_{J_0}\). If \(t=0\) then \(u=0\). Otherwise choose \(t\) independent rows and \(t\) pivot columns with minor of absolute determinant \(\Delta>0\). Hadamard gives \(\Delta\le B^{t/2}\) and bounds each pivot cofactor by \(B^{(t-1)/2}\). In any solution reduce the nonpivot coefficients modulo \(\Delta\) into \([0,\Delta-1]\). The pivots still have an integral solution by the adjugate formula. Solving these independent rows suffices, since the other rows of the consistent augmented system are dependent. Each new pivot magnitude is at most

\[
          tB^{(t-1)/2}\big(B/(2\Delta)+s\sqrt B\big).
\]

Thus the same support admits an integer solution of magnitude bounded by \(H_s=(s+1)^2(B+1)^{\lceil(s+1)/2\rceil}\).

There is a common bound for rational corrections with denominators prime to \(p\). Suppose \(u\) belongs to the image on \(J_0\) over \(\mathbf Z_{(p)}\). Select \(t\) independent rows. Among their full minors choose pivot columns attaining minimum \(p\)-adic determinant valuation. By the greatest-common-divisor formula for the index of the column lattice, those columns generate the same image over \(\mathbf Z_{(p)}\). Cramer's rule on these columns gives one common denominator of size at most \(B^{t/2}\) and numerator magnitudes at most \(tB^{(t-1)/2}B/2\). After canceling common factors the denominator is prime to \(p\). In particular both it and the numerators are at most \(H_s\). Applied to the full image in the mixed case this also proves that \(m\) physical positions always suffice with rational corrections. Here the full row rank is \(m\): any nonzero block \(f_j\) already gives an invertible multiplication map over the child field.

No knowledge of \(M\), \(u\), or \(f\) is needed to *search* for a sparse correction. For each input-selected \(g\) enumerate at most \(s\) sites, numerators of magnitude at most \(H_s\), and a common denominator up to \(H_s\) prime to \(p\). Including all smaller supports costs at most

\[
       H_s\sum_{j=0}^{\min(s,n)}\binom nj(2H_s)^j
       = n^{O(s)}(sB+2)^{O((s+1)^2)}                            \tag{2}
\]

candidate tests for \(1\le s\le n\). Taking \(D=1\) covers the integral case. Clear denominators and form the rational carrier kernel explicitly for each trial. At a half-degree split, exact integer kernel computation supplies a basis of the full saturated field line, and multiplying basis vectors by \(X^2\) supplies its integral scalar action in that basis. Its Gram matrix is the basis Gram in physical coordinates. The sizes and construction costs of these data are polynomial in the written row and input sizes by integer normal forms. Price the pure child and these lines, then choose the least verified price. If the menu covers a mixed minimum or a pure minimum exists, this equals the native minimum. On an unpromised input a completed restricted menu supplies a native upper bound. The cost in (2) counts child calls; their costs and the number of scales must be included in total time. The mixed child typically has a new metric and ideal, so the native prime argument alone does not establish recursive coverage. In particular \(m=n/2\) is a universal support bound, while (2) is quasipolynomial for polylogarithmic \(s\) and polynomial \(B\).

## Replays

Run `python3 experiments/half_degree_carrier_cut.py` with `python-flint` installed. For arbitrary native input the CLI accepts `n p omega`, a scale limit and explicit bounds on support, numerator and denominator. It also caps the number of charts and the sphere enumeration nodes in each child. Each completed price uses a transformation HNF for the saturated kernel, a checked unimodular LLL transformation, and complete rational Gram enumeration under an upper bound obtained from its reduced basis. An exhausted sphere budget returns `unknown`. [Search and replay](../code/experiments/half_degree_carrier_cut.py) and [exact sphere enumeration](../code/experiments/exact_svp.py)

* On \((8,337,191)\) the search used only the native input. It priced the pure child and the 32 uncorrected scales \(1\le g\le4n\). In 939 sphere nodes it found \((1,0,0,0,2,-1,0,0)\) at scale 27, of squared norm six. The pure child cost 25. Afterwards an independent residue DP verified the native minimum with 9,286 transitions. [Independent native table](../code/experiments/native_target_selection.py)
* On \((64,67073,1266)\) the replay uses a **supplied** carrier, \(g=122\), \(z_{13}=1\), \(z_{17}=z_{55}=-1\), \(D=1\). The complete rank-32 search priced this line at four and counted 64 minimizers in 1,089 sphere nodes. No minimum or word was supplied to the price computation. Independently, for the published native minimum \(-1-X^{18}-X^{41}+X^{44}\), the raw even-rotation carries are supported at \(r=7,18,20\) with values \(-1,-1,1\). The three corrections give zero at every even rotation. Thus the input-defined menu \(1\le g\le2n\) with up to three signed unit corrections contains a successful line. The degree-64 replay priced this selected line; it did not execute that entire menu. The independent original shell computation certifies the native minimum. [Native degree-64 certificate](../code/experiments/native_cofactor.py)

## Input-only search with a signed monomial block

Suppose the odd block is a signed monomial. Multiplication of the whole word by an appropriate power of \(Y\) preserves energy, native membership, and the carrier line, and makes that odd block one. Write the normalized word \(f=x(Y)+X\). For each scale \(g\), take \(a=H_0\), \(b=H_1\) from the centered carrier. Correct only its odd block, giving \(H'=a+X(b+pz)\). Equation (1) becomes

\[
       a\bar x+b+pz=0,\qquad \bar x=r-tz,\qquad r=-b/a,\quad t=p/a.
\]

Here \(a\ne0\), since its value at \(\omega^{-2}\) is \(gm\) modulo \(p\). The displayed expression determines the entire physical word from \(z\). A general algebraic unit in the odd block need not act isometrically when used to normalize the word.

The additive image of \(z\mapsto tz+S\) in \(\mathbf Q(Y)/S\) has order

\[
             I_g=\frac{|N_{\mathbf Q(Y)/\mathbf Q}(a)|}{p^{m-1}}.
\]

Indeed its kernel is the integral ideal \((a)((a)+(p))^{-1}\) by prime valuations. The common ideal \((a)+(p)\) is the product of exactly the \(m-1\) primes above \(p\) other than \(\mathfrak p_-\). Also \(b\in(a)+(p)\), so \(r+S\) belongs to the same image. Multiplication by \(I_g\) annihilates this finite group. Thus the common reduced coefficient denominator \(D\) of \(r,t\) divides \(I_g\). Multiplication by \(a\) is a signed circulant with row norm at most \(p\sqrt m/2\). Its determinant and the minors for the two rational solves have \(O(m\log(2mp))\) bits by Hadamard. One can compute all scale rankings and fraction keys with polynomial bit cost per scale.

Use the input menu \(1\le g\le\min(2n,p-1)\), sorted by increasing \((I_g,g)\). For a support cap \(s\), look for \(z\) with entries in \(\{-1,0,1\}\). Integrality is precisely the coordinatewise test \((Dt)z\equiv Dr\pmod D\) in the power basis of \(S\). For weight \(k\le s\) split an increasing list of occupied sites after its first \(l=\lfloor k/2\rfloor\) entries. Store each signed weight-\(l\) list by its residue vector and last site, using \(-1\) for an empty list. For each signed weight-\((k-l)\) list, two binary searches extract exactly the complementary residue bucket up to last site strictly below its first site (or \(m\) when empty). Each matching correction occurs once. For every match reconstruct \(\bar x\), conjugate to obtain \(x\), and verify the convolution and native evaluation exactly. This procedure directly returns physical words and needs no exact line-SVP subcall on this branch.

Write \(N_j=2^j\binom mj\) and \(M_k\) for the number of matching corrections at weight \(k\). A completed weight search at one scale takes

\[
 \big[(N_l+N_{k-l})\log(2+N_l)+M_k\big]\operatorname{poly}(m,\log p,s)
\]

bit operations using the ordered dictionary, with space \((1+N_l)\operatorname{poly}(m,\log p,s)\) when retaining only the best match. Scale order is a search choice. A small image can have many matching corrections. The bound charges all of them. The coverage assumption is existence of a minimizing signed-monomial-block word in one of the tested charts with a permitted odd-block correction. Without coverage the search may return only an upper bound or no word.

For the degree-64 input, a separate lower bound permits early certification. At squared energy at most three every nonzero coefficient is a signed unit. The \(2n\) signed single-site residues are distinct and nonzero. After ruling out widths one and two, test each signed pair of distinct sites for a complementary single-site residue on a third distinct site. All 8,064 lookups missed, certifying a lower bound of four. Starting solely with \((64,67073,1266)\) and the fixed support cap three, the selector ranked 128 scales, visited two, built 260 left records, queried 3,195 right records, and reconstructed 11 matches before attaining the lower bound. Scale 122 had \(I_g=2308\) and \(D=1154\). The search found \(z=Y^6-Y^8-Y^{27}\) and \(f=X-X^4-X^{24}-X^{42}\). The returned word has original squared energy four and vanishes at \(\omega\). Forty independent comparisons with full signed-cube enumeration check the correction join on small inputs. Run `python3 experiments/unit_block_correction.py` for this input-only replay. [Unit-block selector](../code/experiments/unit_block_correction.py)
