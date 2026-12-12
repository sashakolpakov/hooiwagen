# Recovering lower-field lines at an additive target

Let the current conductor step be \(K/F\), with \(F=\mathbb Q(\eta)\), \(\eta=\zeta^2\), and \(m=[F:\mathbb Q]\). In a rank-one chart write \(x=a+\zeta b\). The problem is to find a short original lattice point. The involution taking \(\zeta\) to \(-\zeta\) can fail to preserve the lattice or its metric.

Two input tests reduce a covered additive target to at most \(d\) ordinary lower-field lines. The first computes a homogeneous polynomial equation for \(a,b\). The second can find an equation when the rational span has full field rank. Both tests intersect every returned line with the original lattice.

## Relative powers at the target

In the native coefficient problem the left child supplies \((y,a)\) and the right child supplies \((z,b)\), with integer scores and field-valued physical components. Fix a raw integer target \(T\), paid child grades or states, and \(d\ge1\). Put \(h_{ij}=a^i b^j\) for \(i+j\le d\) and \(u=(b^d,ab^{d-1},\ldots,a^d)\). Compute the rational row span \(V\) of
\[
             \big((y+z-T)(h_{ij})_{i+j\le d},\ u\big).                 \tag{1}
\]
Expand every field element in the power basis. Find \(V_0=\{v:(0,v)\in V\}\) by linear algebra. Every attained target contributes its payload to \(V_0\). Cancellations between formal combinations of nonmatching pairs can enlarge this space.

Store the span of \((a^i,ya^i)_{0\le i\le d}\) on the left and the corresponding rows on the right. Every entry of (1) is bilinear in the two stored rows using their constant entries. Products of basis rows therefore span (1). Appending a physical digit and its score within a child acts linearly by the binomial formula. Joining disjoint groups acts bilinearly. The rational calculation can retain a basis of attained representatives. The replay uses one-digit extensions and \(O(md^2)\) rational columns at the join.

Solve \(\sum_{j=0}^d c_j v_j=0\) for \(c_j\in F\) for every basis row of \(V_0\). Each row imposes \(m\) rational equations. Any nonzero solution gives
\[
                 P(A,B')=\sum_{j=0}^d c_j A^j (B')^{d-j}.             \tag{2}
\]
When \(b\ne0\), \(a/b\) is a root of \(P(Z,1)\) in \(F\). Include the axis \(b=0\) precisely when \(c_d=0\). Polynomial factorization over the written number field returns at most \(d\) projective roots. The zero pair is handled separately when relevant. Full \(F\)-span leaves this test unresolved. [Polynomial factorization over algebraic number fields](https://doi.org/10.1137/0214015)

## An integral cut at full field rank

Compute the integer row span in (1) using row Hermite forms, bilinear images of basis pairs, and the integral kernel of the residual projection. Independent rational representatives can lose the index. Project the kernel to the payload and take its \(O_F\)-span \(M\), generated integrally by the \(m\) root rotations of each generator. All matrices have polynomial width. The marginal attained feature generators have bounded height. Full-rank minors bound the index in pivot coordinates and the coefficients of the rational relations on the remaining coordinates, hence the HNF bit lengths. One final kernel, projection and field closure preserve polynomial bit cost.

Suppose \(a,b\in O_F\) have coefficient squared norms \(e,f>0\). The pure cases give axes. Set \(D=d+1\) and weight coordinate \(j\) by \(w_j=\binom dj s^j t^{d-j}\) for positive rationals \(s,t\). Use the normalized trace on \(F\), so the power basis has Gram identity. For any attained nonzero \(u\), the lattice \(O_Fu\subseteq M\) has rational dimension \(m\). Its squared normalized determinant is
\[
 \operatorname{nd}_w(O_Fu)^2
 =\left(\prod_\sigma\sum_{j=0}^d w_j|\sigma a|^{2j}|\sigma b|^{2(d-j)}\right)^{1/m}
 =\left(\prod_\sigma(s|\sigma a|^2+t|\sigma b|^2)\right)^{d/m}
 \le(se+tf)^d.                                                        \tag{3}
\]
Indeed the given scalar orbit pulls the metric back to one weight per embedding. Fourier diagonalization of the normalized trace gives the determinant product with both conjugate embeddings counted. The inequality uses the arithmetic and geometric means.

Compute the canonical filtration of \(M\). Take the longest prefix whose successive normalized determinants are at most \(\theta=(se+tf)^{d/2}\). Its rational span \(H\) is \(F\)-linear by invariance under root rotation. Every attained payload lies in \(H\). Otherwise the projection of \(O_Fu\) into the residual quotient has full dimension \(m\) by \(F\)-linearity. Orthogonal projection contracts its volume, giving normalized determinant at most \(\theta\), contrary to the least normalized determinant of that quotient. Any proper \(H\subsetneq F^D\) thus gives an equation (2). This combines all prime-power index information without enumerating local roots. The quantum filtration call has quasipolynomial cost for \(D\) polylogarithmic in the input length. [Pinned canonical filtration theorem, Corollary 9.9](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L390)

In the full-rank native case let \(I=[O_F^D:M]\), \(A_d=(\prod_j\binom dj)^{1/D}\). The weighted squared normalized determinant of \(M\) is \(I^{2/(mD)}A_d(st)^{d/2}\). If this exceeds \(\theta^2\), the prefix is proper. Taking \(s=f,t=e\) gives the sufficient gate
\[
                   I^{2/(mD)} A_d > (2\sqrt{ef})^d.                   \tag{4}
\]
With just a joint energy cap \(B\), taking \(s=t=1\) gives the sufficient right side \(B^d\). A failed gate can still have a proper filtration prefix. If the whole module survives, this test supplies no equation. These covolume formulas use the native coefficient metric. In any other metric one must establish the corresponding orbit bound and use the actual module covolume.

### Conditioning on the child correlation

In the same coefficient problem one may take a dyadic subfield \(E\subseteq F\) of degree \(k\). For \(z=(a,b)^{\mathsf T}\) guess the Hermitian matrix \(C=\operatorname{Tr}_{F/E}(zz^\dagger)/[F:E]\). The normalized relative trace keeps the coefficients at the sites of \(E\) in the dyadic power basis. Each input correlation coefficient has absolute value at most \(B\) by Cauchy–Schwarz. There are at most \((2B+1)^{O(k)}\) profiles. Check positive semidefiniteness at every embedding of \(E\). When \(b\ne0\) and \(\det C=0\), equality in Cauchy–Schwarz among the extensions of one embedding gives \(a/b=C_{12}/C_{22}\in E\).

For a positive definite profile use \(H_0=\operatorname{adj}(C)\) at each embedding, extended to \(F\), and its induced symmetric-power metric on the raw monomials. The squared monomial length is \((z^\dagger H_0 z)^d\). By the arithmetic and geometric means over extensions of each embedding \(\tau\) of \(E\), (3) has right side \([2|N_{E/\mathbb Q}\det C|^{1/k}]^d\), since \(\operatorname{tr}(\operatorname{adj}(C_\tau)C_\tau)=2\det C_\tau\). The determinant of the monomial Gram at \(\tau\) is \((\prod_j\binom dj)(\det H_{0,\tau})^{dD/2}\) by diagonalization, or the determinant of a symmetric power. The sufficient right side in (4) therefore improves to
\[
                   [\,2|N_{E/\mathbb Q}\det C|^{1/(2k)}\,]^d.
\]
Over \(E=\mathbb Q\) this replaces \(2\sqrt{ef}\) by \(2\sqrt{ef-\langle a,b\rangle^2}\). Every tried profile is charged. A singular or successfully cut profile preserves the actual pair if its profile was guessed correctly. An unresolved admissible profile remains relevant to an emptiness proof.

## Repeating the cut

For fixed parent ring rank \(r\), write \(2r\) coordinates over \(F\). In each possible nonzero pivot chart \(x_j\ne0\), seek an equation for each pair \((x_i,x_j)\), \(i\ne j\), at the same original target. Only finite roots are needed in this chart. Their tuples give at most \(d^{2r-1}\) lines. A missing equation leaves that pivot unresolved unless another test covers it. A witness search can succeed on one covered path. Excluding a threshold requires coverage of all feasible cases.

When both coordinates receive contributions from both children, store all joint monomials of degree at most \(d\) in the two contributions at each child and their score-marked copies. Binomial expansion and score addition make the parent map bilinear, still at rational width \(O(md^2)\) per coordinate pair. For a general Gram threshold one can use its binary additive compiler, assigning each primary bit its physical contribution, the fixed offset to one constant leaf and zero physical contribution to the auxiliary choices. The chosen target then enforces the original threshold. All grade states, raw targets and menus are charged. The native replay is polynomial in the numerical grade cap. The one-target compiler avoids iterating to a high binary cap. For an ordinary nonzero search with a compiler admitting zero, include branches pinning one original physical coordinate to a nonzero signed range, or test that axis condition by its finite digit encoding. The zero payload alone gives no projective line. [Additive Gram compiler](../code/experiments/gram_target_compile.py)

Intersect each listed line \(W\) with the original lattice by integer kernel and restrict the original metric to \(C=L\cap W\). All integral gluing is retained. For ordinary bounded SVP, any affordable nonzero child vector is a valid parent answer. When a particular coset or score is required, carry that predicate into the child. Failure of an unconstrained child minimizer to meet the predicate does not certify its emptiness.

Heights can be reset on every completed line child. If \(C\) contains a nonzero \(x\) of energy at most \(B\), its \(k=[F:\mathbb Q]\) scalar root rotations are independent of the same energy. Except for a zero child, reduce a basis by exact size-reduced \(3/4\)-LLL in the inherited metric. For each \(i\) at least one of the \(k\) short independent points has a last nonzero basis coefficient at some \(j\ge i\). Its squared length bounds the \(j\)-th squared Gram–Schmidt length by \(B\). The LLL inequalities bound the \(i\)-th by \(2^{k-i}B\), using indices starting at one. Size reduction bounds every full basis vector's squared length by \(k2^kB\). Exceeding this bound in the reduced basis excludes the child. All retained bases have polynomial bit height in original integral coordinates by the diagonal entries of the original inverse Gram. Choose one retained nonzero basis vector and its rotations as a rational field basis. Recover all integral basis rows in that chart by minors, keeping the entire integral basis. The original scalar action and its powers have polynomial bit height. This avoids compounding coordinate heights on spurious children.

With at most \(A\) tested states per node, including guesses, and degree at most \(d\), one completely covered edge makes at most \(2r A d^{2r-1}\) line calls. Lower children have ring rank one, the field degree halves, and the terminal bounded-dimensional problem is directly solvable. If all node work and branch bounds are uniformly quasipolynomial in the original written input size, multiplying over \(O(\log n)\) levels still gives quasipolynomial total cost. One can certify a minimum either by comparing all covered child minima or by fully decided bounded searches and an exact threshold search. We have no proof that a suitable affordable collection of target states always supplies these cuts.

## Exact native replay

Take \(n=8,p=17,\omega=3\) and \(F=\mathbb Q(\eta)\), \(\eta^4=-1\). The rational replay scans every positive grade through three, every split, raw carry and residue modulo three. At left grade two, right grade one, left score one modulo three and total integer target zero, the linear-form test leaves full field span. The quadratic test returns
\[
       (1+\eta+\eta^2-\eta^3)b^2+(\eta^2+\eta^3)ab-a^2=0.
\]
Its two field slopes are \(1+\eta^2\) and \(-1+\eta^3\). Searching the two four-dimensional line lattices yields \(-1-X^2+X^3\) and \(-1+X^4+X^5\), both of original squared energy three. Their signed rotations give 32 distinct shortest words. The form search excludes all branches at energies one and two. Before rotating it returns six words at energy three and leaves nine branches at that grade unresolved. This certifies the minimum. Independent original enumeration verifies that the rotations exhaust this particular shell. [Rational section and field-root replay](../code/experiments/relative_target_forms.py)

On the same input the integral computation resolves **all nine** remaining branches. One example has left grade one, right grade two, raw target \(-17\) and left residue one modulo three. The residual-zero integral image has \(\mathbb Z\)-rank eight. Its \(O_F\)-span has full rational rank twelve, with index
\[
                 2^7 17^3=628864>3^{12}=531441.
\]
Even the unweighted determinant threshold suffices on this branch. The replay also extracts a form with a direct, classically checkable certificate. For any coefficient vector \(c\) with \(\sum_j c_jv_j\in O_F\) on the full module \(M\), weighted Cauchy–Schwarz at each embedding and (3) imply
\[
 \left|N_{F/\mathbb Q}\sum_j c_j a^j b^{d-j}\right|^2
 \le (e+f)^{md}\,N_{F/\mathbb Q}\left(\sum_j
                       c_j\overline{c_j}/\binom dj\right).
\]
The first reduced dual basis row gives a right side of exactly \(14493249/21381376<1\). The norm on the left is integral, so the form vanishes. Clearing its coefficient denominators for factorization gives two field lines. Searching them with the branch predicates returns the word \(-X+X^2+X^7\).

Across **all** target states at grades one through three the integral method returns counts \(0,0,32\), with no unresolved branch. The score transfer and dual search use only the input. The independent audit constructs a full pair table for one branch and enumerates the original small shell to check the answers. The replay uses PARI/GP and python-flint. Searching a bounded selection of dual LLL rows is a finite implementation strategy. The sufficient general determinant test above uses the certified filtration. [Integral section, dual certificate and exhaustive audit](../code/experiments/relative_integral_section.py)

## Small index and preparation in an ungraded ball

One proposed fallback is to sample the ordinary ball whenever the filtration leaves full rank. Both operations can fail together at the true minimum. This calculation concerns the single raw row and its polynomial features (1). Exact grades and residue windows can change the integral span.

Take \(h_i=\operatorname{center}_p(\omega^i)\), \(h_0=1\), \(n=2m\ge4\). Use the joint coefficient ball of squared radius \(B\ge(d+1)^2\), without child grade or residue pins. Every entry in (1) has total degree at most \(d+1\) in the \(n\) digits. The nonnegative simplex \(\sum x_i\le d+1\) lies in the ball. The multivariate Newton formula expresses the feature row at **every** integral \(x\) as an integer combination of rows on this simplex: its coefficients \(\prod_i\binom{x_i}{j_i}\) are integral even for negative digits, and the difference of multi-index \(j\) at zero uses only subindices of \(j\). Thus at every integer \(T\) the section contains \(u(x)\) for every integral \(x\) of raw score \(T\), irrespective of its energy.

Put \(V=\ker_{\mathbb Z}h\), \(M_1=O_F V\subseteq O_F^2\) and \(c=h(J^2e_0)\). The index \(I_1=[O_F^2:M_1]\) equals \(\gcd_i |h(J^2e_i)-c h_i|\). Indeed \(h_0=1\) identifies the quotient by \(V\) with \(\mathbb Z\), the listed integers belong to \(h(M_1)\), and the kernel of \(h\) modulo their gcd is \(J^2\)-stable. The gcd is positive, since vanishing of all its entries would give the nonzero rational row \(h\) a rational eigenvalue of \(J^2\), whose minimal polynomial is \(Y^m+1\). The annihilator ideal \(\mathfrak a\) of the cyclic quotient \(O_F^2/M_1\) has norm \(I_1\). Its ring acts through the endomorphisms of \(\mathbb Z/I_1\), and multiplication by ordinary integers supplies them all. Hence \(\mathfrak a O_F^2\subseteq M_1\).

Take the \(d\)-fold mixed difference of the homogeneous payload at \(x_0=T e_0\) along \(d\) directions in \(V\). All vertices have raw score \(T\). The polarized vector is in \(M\). The resulting map is \(F\)-multilinear and \(M\) is closed under \(O_F\), so the same statement applies to directions in \(M_1\). Choosing \(j\) directions in the first axis times \(\mathfrak a\) and \(d-j\) in the second leaves only coordinate \(j\) with factor \(j!(d-j)!\). Products of \(d\) ideal elements generate \(\mathfrak a^d\), giving the inclusion
\[
              \bigoplus_{j=0}^d j!(d-j)!\,\mathfrak a^d e_j\ \subseteq M.       \tag{5}
\]
In the metric \(w_j=\binom dj\), the \(j\)-th coordinate ideal has normalized determinant \(d! I_1^{d/m}/\sqrt{\binom dj}\).

For the native split primes \(Q=2^{n/4}\le p<2Q\), let \(H=(p-1)/2\le Q-1\). The gcd formula gives \(I_1\le H(H+1)<2^m\). Consequently every coordinate ideal in (5) has normalized determinant below \(d!2^d\le(d+1)^d\le B^{d/2}\), by AM–GM applied to \(1,\ldots,d\). The full module therefore survives the joint-cap filtration at **every** such \(d\) and every raw target \(T\): projecting any coordinate ideal outside the prefix would contradict its quotient cutoff. Enlarging to two independent child balls of cap \(B\) keeps the same inclusion.

Almost all primes in this progression have \(n/64<\mu\le n\). For a uniform nonzero ambient word from any fixed ball of cap \(1\le B\le n\), the probability of satisfying the native equation, averaged over the primes, is exponentially small. Each such word has nonzero field norm of magnitude at most \(B^{n/2}\), with only \(O(\log n)\) prime factors from the interval. There are \(\gg Q/n^2\) primes to average over. Markov's inequality and a union bound over the \(n\) caps bound the hit probability by \(2^{-n/8}\) outside an exponentially small exceptional fraction, simultaneously for all caps. This includes \(B=\mu\), where the field-cut failure above covers every polylogarithmic degree for large \(n\). The conclusion is specific to the ungraded polynomial section, joint-cap metric and ordinary ball source. A state prepared from exact grades or other input-dependent constraints is a different preparation problem. [Native family and prime count](RAMIFIED_BLOCK_TRANSFER.md)

The filtration obstruction also permits a small raw residue filter in each half. Suppose the two classes modulo \(k\) are occupied, sum to \(T\bmod k\), and the two ungraded caps are each at least \(k^2(d+2)^2\). Each class has a representative of \(\ell_1\)-norm at most \(k-1\) by a shortest path in its generated subgroup of \(\mathbb Z/k\). From their joint representative the grid with step \(k\) and nonnegative digit sum at most \(d+1\) stays inside both caps. Newton extrapolation now covers the entire translated grid. Adjust the zeroth coordinate by \(T-h(x_0)\), a multiple of \(k\), to find a base on the extrapolated grid of raw score \(T\). Mixed differences along \(kV\) multiply (5)'s coordinate ideals by \(k^d\). Even under diagonal weights \(\binom dj s^jt^{d-j}\), their normalized determinants are at most \(k^d d! I_1^{d/m}\max(s,t)^{d/2}\), within \((sE_L+tE_R)^{d/2}\) for the two stated caps \(E_L,E_R\). Exact energy grades are a stronger restriction and are essential to distinguish from this ball argument.
