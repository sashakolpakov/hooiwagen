# Every affordable word generates the cyclic cube quotient

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), \(n\ge2\) dyadic, and \(D=rn\). Give a full fractional \(R\)-submodule \(C\subset K^r\) by an ordinary basis. Use its coefficient Euclidean length and prescribe a binary rational cap \(B>0\). Fix a rational \(0<\epsilon<1\) and an integer \(Y_0\ge2\).

**Theorem.** At fixed \(r\), an expected polynomial-bit-time quantum algorithm constructs an integer \(q>0\), an \(R\)-linear matrix \(W\in\operatorname{Mat}_r(K)\) with columns in \(C\), and an arbitrarily large integer \(t>0\), for which
\[
 F=W+qt\,\mathrm{Id},\qquad
 \left\|\frac F{qt}-\mathrm{Id}\right\|_{\rm op}\le\epsilon .
\]
The operator norm is in the full coefficient Euclidean space. The finite group \(C/F R^r\) is cyclic, every rational prime dividing its order \(Q\) exceeds \(Y_0\) and is \(1\bmod 2n\), and **every** \(0\ne w\in C\) with \(\|w\|^2\le B\) generates this group additively. The same \(F\) serves all such words, regardless of their \(K\)-linear dependencies. Construction time is polynomial in the written data, including \(\log(1/\epsilon)\) and the bit length of a supplied lower bound on \(t\).

The [coefficient-metric reduction](../../COEFFICIENT_REDUCTION.md) supplies a same-rank \(C\) for any polarized input. An integral coefficient model has integer squared grades. For instance \(\epsilon\le1/(16(B+1))\) guarantees that every shortest word of the cube lattice \(F^{-1}C\), multiplied back by \(F\), has the least coefficient grade of \(C\), provided \(B\) is an incumbent squared bound. Indeed the pullback through \(F^{-1}\), scaled by \((qt)^2\), lies between the original squared energies divided by \((1+\epsilon)^2\) and by \((1-\epsilon)^2\). The integral grade gap separates the first level from every higher one. Clear a rational denominator before applying this observation to a fractional coefficient model. The earlier [scalar rough pencil](ADDITIVELY_CYCLIC_ROUGH_PENCIL.md) already gives additive generation in rank one. The extra endomorphism below ensures the property in higher rank even for a word vanishing on several native tracks.

## One endomorphism with a field of degree \(D\)

Choose \(q\in\mathbb Z_{>0}\) with \(qR^r\subset C\) by clearing the coordinates of the standard columns in the given basis. Set \(H_0=[C:qR^r]\) and
\[
          E_0=H_0\prod_{p\le 2D,\ p\ \mathrm{prime}}p .
\]
Choose \(W_0:R^r\to C\) whose columns give a basis of \(C\) locally at all prime ideals over divisors of \(E_0\). For this optional randomized algorithm one may factor \(E_0\), factor \(X^n+1\bmod p\) into its distinct irreducible factors, and separately choose an ordered basis of each \(r\)-dimensional vector space \(C/\mathfrak p C\) over \(R/\mathfrak p\). Chinese remaindering in \(C\) combines the columns. Nakayama's lemma gives the asserted local bases, also at 2. Integer normal forms and finite-field linear algebra give polynomial bit size. Alternatively apply the factor-free local-generator scan of the scalar pencil separately in the ideals of a projective pseudo-basis.

Choose a small odd prime \(p_0\nmid E_0\). Scanning \(O(1+\log(2E_0))\) successive primes suffices. Since \(H_0 C/q\subset R^r\), reduction of \(W_0/q\) modulo \(p_0^2\) is defined. Add \(qE_0\) times an integral \(R\)-matrix to \(W_0\), making \(W_0/q\) equal modulo \(p_0^2\) to the companion matrix of \(T^r-p_0\). This preserves all the local bases fixed above. Write
\[
 W=W_0+a q E_0 p_0^2\,\operatorname{diag}(\zeta,2\zeta,\ldots,r\zeta),
 \qquad T=W/q,\quad \zeta=\zeta_{2n}.
\]
At each prime above \(p_0\) the characteristic polynomial of \(T\) over \(K\) is Eisenstein, because \(p_0\) is unramified and its constant term is \(-p_0\bmod p_0^2\). Thus \(K[T]\) is a field of degree \(r\) over \(K\). In the ordinary \(D\)-dimensional rational representation, the displayed diagonal perturbation has \(D\) different conjugate eigenvalues. The ordinary characteristic discriminant as a polynomial in \(a\) has degree \(D(D-1)\) and nonzero leading term. Testing at most \(D(D-1)+1\) consecutive integers therefore makes it nonzero. Now \(\mathbb Q[T]\subset K[T]\) has dimension \(D\), so the two fields are equal.

The scaled operator \(X=H_0^2T\) preserves **both** \(R^r\) and \(C\). Indeed \(R^r\subset C/q\subset H_0^{-1}R^r\) and every entry of \(T\) belongs to \(H_0^{-1}R\). Consequently \(X(C/q)\subset R^r\). Since \(K^r\) is a one-dimensional vector space over \(\mathbb Q[X]\), the ordinary vectors \(w,Xw,\ldots,X^{D-1}w\) are independent for every \(0\ne w\). They generate \(\mathbb Z[X]w\), by the integral characteristic polynomial. Hadamard's bound gives the following single upper bound for all the relevant indices:
\[
       [C:\mathbb Z[X]w]\le
       \frac{B^{D/2}\max(1,\|X\|_{\rm op})^{D(D-1)/2}}
            {\operatorname{covol}(C)}.                                  \tag{1}
\]
Use an integer \(Y\) above this bound, \(Y_0\), and 2. The Frobenius norm and ordinary basis determinant give a rationally computable upper bound with polynomial bit length. This choice precedes \(t\).

## A rough specialization that retains the shape

Let \(P(t)\in\mathbb Z[t]\) be the ordinary determinant of the basis columns of \(F R^r\) in \(C\) with consistent orientation, choosing its leading coefficient \(H_0>0\). It has degree \(D\), and \(Q=|P(t)|\) for nonsingular \(F\). Form the nonzero integer
\[
        E_1=E_0\cdot\left|\operatorname{disc}
                   (\operatorname{char}_{\mathbb Q}(H_0T))\right|.
\]
Find \(t_0\bmod E_1\) with \(\gcd(P(t_0),E_1)=1\). For \(p\mid E_0\), the value at zero is a unit by the local basis choice. Other divisors \(p\mid E_1\) satisfy \(p>2D\) and \(P\) is a nonzero degree-\(D\) polynomial modulo \(p\). One may implement the choice without factoring by the coprime-partition scan through \(t=0,\ldots,D\) in the scalar pencil proof. Outside \(E_1\), \(C/q\) is locally \(R^r\), and \(T\) has simple ordinary characteristic roots modulo \(p\). Hence \(T+t\,\mathrm{Id}\) has mod-\(p\) corank at most one for every \(t\); its finite \(p\)-primary cokernel is cyclic. At \(p\mid E_1\) the quotient is trivial whenever \(t=t_0\bmod E_1\). Its product over all primes is therefore additively cyclic. Any prime dividing \(Q\) has degree one over \(p\), since \(R\) acts unitally on the nonzero quotient modulo \(p\), which is a one-dimensional \(\mathbb F_p\)-space. The quotient is odd, so the image of \(\zeta\) in \(\mathbb F_p\) has exact order \(2n\).

Take \(t=t_0+E_1 z\). For \(p\le Y\) outside \(E_1\), the fraction \(\lambda_p\) of excluded \(z\bmod p\) is zero unless \(p=1\bmod 2n\), and otherwise at most \(D/p<1/2\). For \(D=rn\), partial summation of Brun–Titchmarsh gives
\[
     \sum_{p\le Y}\lambda_p=O\bigl(r(1+\log(1+\log Y))\bigr).
\]
Use the explicit integer majorant \(S_0=16r(1+\lceil\log_2(1+\lceil\log_2(2Y)\rceil)\rceil)\). The proof in the scalar pencil bounds \(\sum_{p\le Y,\ p\equiv1\bmod 2n} n/p\) by its majorant at \(r=1\). [Montgomery–Vaughan, Theorem 2](https://doi.org/10.1112/S0025579300004708)

For completeness, the independent-residue model accepts with probability at least \(\exp(-2S_0)\). Odd Bonferroni truncation at \(l=16S_0+1\) costs at most \(S_0^{l+1}/(l+1)!<\frac14\exp(-2S_0)\). In an arbitrary interval of \(V=(2Y)^{2l+8}2^{4S_0+8}\) integers each intersection of at most \(l\) prime exclusions has probability within \(Y^l/V\) of the uniform CRT probability. There are at most \((1+Y)^l\) such terms. The combined loss is less than \(\frac12\exp(-2S_0)\). Start the interval high enough to meet the prescribed lower bound on \(t\) and to have \(t>\max(1,\|T\|_{\rm op}/\epsilon)\). Every sampled matrix has the asserted shape and is nonsingular. Verified quantum factorization of \(P(t)\) tests roughness, and the expected number of trials is \((1+\log(2Y))^{O(r)}\). Every interval endpoint, determinant and factorization input has polynomial written length at fixed rank. [Shor's factoring algorithm](https://arxiv.org/abs/quant-ph/9508027)

Finally \(X\) commutes with \(F=q(T+t\,\mathrm{Id})\) and preserves \(R^r\), so it induces an additive endomorphism of \(C/F R^r\). Every such endomorphism of a cyclic group is ordinary integer multiplication. By (1) and roughness the subgroup \(\mathbb Z[X]w+FR^r\) has index one in \(C\). The image of \(\mathbb Z[X]w\) is generated additively by \(w+FR^r\), proving the assertion even for \(w\) on a single original track.

In a chosen cyclic coordinate for \(F^{-1}C/R^r\), the admissible nonzero words through the cap thus have unit addresses modulo \(Q\). The construction produces and verifies this restriction without any affordable word as input. Identification of a winning unit address from the Gram still requires a separate operation.

## Exact Cayley trace moments on the primitive frequencies

Choose an additive generator \(u/Q+\mathbb Z^D\) of \(F^{-1}C/R^r\) in native coefficient coordinates, with \(u\in\mathbb Z^D\). Assume \(Q>1\), which can be ensured by increasing the lower bound for \(t\). The symmetric coordinate steps \(u_j,-u_j\) define a normalized Cayley eigenvalue on \(\mathbb Z/Q\):
\[
       \lambda(a)=\frac1D\sum_{j=1}^D\cos(2\pi a u_j/Q).
\]
Fix an integer \(k\ge1\). Before specializing \(t\), take the roughness bound \(Y\) also larger than \(k^D\max(1,\|X\|_{\rm op})^{D(D-1)/2}\). This costs polynomially many additional bits in \(D,\log(2k)\) and the written matrix \(X\).

For every \(0\ne g\in\mathbb Z^D\) of \(\|g\|_1\le k\), the columns \(g,X^\top g,\ldots,(X^\top)^{D-1}g\) have nonzero integer determinant. Indeed \(X^\top\) has the same irreducible degree-\(D\) minimal polynomial as \(X\). Hadamard bounds this determinant in absolute value by the new cutoff. The action of \(X\) on the cyclic superlattice quotient gives \(Xu\equiv su\bmod Q\) for some integer \(s\). At each \(p\mid Q\), \(u\not\equiv0\bmod p\) because its class has order \(Q\). If \(g^\top u=0\bmod p\), the entire Krylov matrix would pair to zero with \(u\bmod p\), contradicting its invertibility. Hence
\[
         \gcd(g^\top u,Q)=1\quad (0<\|g\|_1\le k).                      \tag{3}
\]

Let \(P_j\) be the return probability at step \(j\) of simple symmetric nearest-neighbor random walk on \(\mathbb Z^D\). For every \(0\le j\le k\),
\[
 \frac1{\varphi(Q)}\sum_{a\in(\mathbb Z/Q)^\times}\lambda(a)^j
             =P_j+(1-P_j)\frac{\mu_{\rm Mob}(Q)}{\varphi(Q)}.           \tag{4}
\]
Expand the \(j\)-th power using signed coordinate steps and let \(g\) be their ordinary displacement. The zero displacements contribute one each. Every other displacement gives a primitive additive character by (3). Its sum over unit frequencies is \(\mu_{\rm Mob}(Q)\), by inserting \({\bf1}_{(a,Q)=1}=\sum_{d\mid(a,Q)}\mu_{\rm Mob}(d)\) and summing each geometric progression. The same calculation evaluates the unit average of every trigonometric polynomial whose Fourier support has one-norm at most \(k\). Starting the Galois trace at any particular unit multiplies the indices by a permutation of the units. Fixed-rank running time for setting the extra cutoff remains polynomial in the written data and \(\log(2k)\).

### Same modulus and different first minima

Fix a prime \(p=1\bmod4\), choose \(\omega^2=-1\bmod p\), and set \(m=\lfloor p^{1/4}/8\rfloor\ge2\). Take \(D=4\), \(K=\mathbb Q(i)\), and two Gaussian tracks. For \(M=m\) or \(M=4m\) set
\[
 u_M=(1,\omega,M,M\omega),\qquad
 \Lambda_M=\{z\in\mathbb Z^4:z\bmod p\in\mathbb F_p u_M\}.
\]
Multiplication of both tracks by \(i\) takes \(u_M\) to \(-\omega u_M\bmod p\), giving a marked rank-two lattice in each case. For any \(0<\|g\|_1\le m\), vanishing of \(g^\top u_M\bmod p\) would imply that \(p\) divides
\[
               (g_1+Mg_3)^2+(g_2+Mg_4)^2\le(Mm)^2<p.
\]
The two integer sums would both vanish, which requires one-norm at least \(M+1\) for nonzero \(g\). Formula (4) therefore gives exactly the same primitive-frequency moments for both inputs through order \(m\), which grows exponentially in the bit length of the shared modulus.

Writing a word as Gaussian integers \(x,y\), its conditions are \(x\in\mathfrak p\) and \(y-Mx\in p\mathbb Z[i]\), where \(\mathfrak p\) consists of the first-track lifts of \((1,\omega)\mathbb F_p\). This is an index-\(p\) ideal in the Gaussian PID, with squared minimum \(p\). If \(y=Mx\), the least nonzero squared energy is \(p(1+M^2)\). Otherwise Cauchy–Schwarz gives energy at least \(p^2/(1+M^2)\), strictly larger since \((1+M^2)^2<p\). Hence
\[
                        \mu(\Lambda_M)=p(1+M^2).
\]
Each minimum occurs at a unit address, since the zero residue has least nonzero energy \(p^2\). For \(\lambda_*=\max_{a\ne0}\lambda(a)\), the elementary bounds \(8t^2\le1-\cos(2\pi t)\le2\pi^2t^2\) on \(|t|\le\tfrac12\) give
\[
       \frac{8\,\mu(\Lambda_M)}{4p^2}\le 1-\lambda_*
                    \le\frac{2\pi^2\,\mu(\Lambda_M)}{4p^2}.
\]
The two intervals are disjoint since \((1+16m^2)/(1+m^2)>\pi^2/4\). Thus even the first nonconstant eigenvalue and the physical shortest value differ at the same modulus despite the identical primitive-frequency moments. The supplied steps reveal \(M\) directly. The conclusion is specific to algorithms using the shared moment data.
