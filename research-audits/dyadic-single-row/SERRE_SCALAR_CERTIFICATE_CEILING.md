# A Serre trace bound for scalar certificates of shortestness

Alexander Kolpakov

A univariate polynomial can certify shortestness by showing that its absolute field norm on the affordable region is smaller than a known fixed divisor. For degree \(k\) with \(\log^2(2k)=o(n)\), if the divisor is valid on every lattice word and the affordable region is relaxed to the entire real trace simplex, a successful certificate requires \(B/g<1.898304+o(1)\). The polynomial may depend on the full input. The potential estimate and the constant are due to Serre, in the explicit form of Smith's Example 5.16. The argument below transfers that estimate to the candidate-relative model using all-coefficient interpolation and a coupling of the real places. [Candidate-relative certificate](PHYSICAL_MULTIPLIER_MINIMUM_TEST.md) · [Smith, pp. 42–43](https://arxiv.org/pdf/2111.12660#page=42) · [Aguirre and Peral, with Serre's appendix](https://www.cambridge.org/core/books/abs/number-theory-and-polynomials/trace-problem-for-totally-positive-algebraic-integers/507E51B645D1ECB439E0E865A86F3B8C)

## Finite bound

Let \(n\ge4\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), \(F=K^+\), and \(d=[F:\mathbb Q]=n/2\). Represent a unary lattice with a positive invariant metric by a fractional \(O_K\)-ideal \(I\). For a supplied \(0\ne x\in I\), put \(A=(x)I^{-1}\), \(D=N_K A=[I:O_Kx]\), and \(\mathfrak a=N_{K/F}A\). Let \(h_i>0\) be the Hermitian squared lengths of \(x\) at the real embeddings \(\sigma_i\). The squared determinant root is \(g=(\prod_i h_i/D)^{1/d}\). A competitor \(y\in I\) has multiplier \(z=y/x\in A^{-1}\), giving \(q(y)=d^{-1}\sum_i h_i\sigma_i(z\bar z)\).

Take \(P(T)=\sum_{j=0}^k c_jT^j\in F[T]\) of degree \(k\ge1\). Suppose \(M>0\) is rational and \(N_{F/\mathbb Q}P(z\bar z)\in M\mathbb Z\) for every \(z\in A^{-1}\). The scalar test requires a strict upper bound below \(M\) on
\[
 \mathcal S(B)=\sup_{u_i>0,\ \sum_i h_i u_i\le dB}
                      \left|\prod_iP^{\sigma_i}(u_i)\right|.
\]
For each finite prime \(\mathfrak p\) of \(F\), let \(q_{\mathfrak p}=N_F\mathfrak p\) and set
\[
 L_{\mathfrak p}(k)=
 \begin{cases}
 \displaystyle\sum_{e\ge1}\left\lfloor{k\over(q_{\mathfrak p}-1)q_{\mathfrak p}^{\,e-1}}\right\rfloor,
       &\mathfrak p\nmid 2,\\[3pt]
 3k,&\mathfrak p\mid 2 ,
 \end{cases}
 \qquad
 \Delta_k=\exp\!\left({1\over kd}\sum_{\mathfrak p}L_{\mathfrak p}(k)\log q_{\mathfrak p}\right).
\]
This explicit factor uses an upper bound \(3k\) at the ramified place. The sum has finite support. Take \(a=0.087353,\ b=4.411076,\ \gamma=0.215485\), and put
\[
 m_\nu=\gamma\sqrt{ab}+(1-\gamma)(a+b)/2,\qquad S_k=\Delta_k^{1/(1-\gamma)}.
\]

**Theorem.** If \(B/g\ge S_k(m_\nu+(b-a)/d)\), then \(\mathcal S(B)\ge M\). Along any sequence with \(n\to\infty\) and \(\log^2(2k)=o(n)\), this finite cutoff equals \(m_\nu+o(1)\), where \(m_\nu<1.898304\). In particular it applies to degree quasipolynomial in \(n\).

## Local interpolation for all coefficients

Normalize the valuations by \(v_{\mathfrak p}(\mathfrak p)=1\). Let \(\eta\) be the norm of a local generator of \(A^{-1}\) in the quadratic algebra over \(F_{\mathfrak p}\), so \(v_{\mathfrak p}(\eta)=-v_{\mathfrak p}(\mathfrak a)\). Write \(b_{\mathfrak p}\) for the minimum valuation of \(P\) on norms of this localized ideal, assigning valuation \(+\infty\) at a zero. Compactness and the existence of infinitely many distinct norm inputs give a finite, attained minimum. For every rational prime \(p\),
\[
 \sum_{\mathfrak p\mid p} f_{\mathfrak p} b_{\mathfrak p}\ \ge\ v_p(M),
 \qquad q_{\mathfrak p}=p^{f_{\mathfrak p}}.
\]
Indeed the Chinese remainder theorem in \(A^{-1}\) approximates minimizing local elements at all places above \(p\) simultaneously. Each finite evaluation valuation stays constant under sufficiently close approximation, so the inequality follows from the norm divisibility of this one global evaluation. Only finitely many \(b_{\mathfrak p}\) are nonzero, by integrality away from the coefficient and ideal denominators and by comparison with a fixed nonzero global evaluation.

At an odd place with residue size \(q\), the norms include \(\eta O_{F_{\mathfrak p}}^\times\). This is immediate in the split algebra. In the unramified quadratic case, lift a unit giving the desired finite-field norm and correct the principal-unit discrepancy by a square from the base field, using Hensel's lemma. Choose \(k+1\) units \(v_j\), \(0\le j\le k\). Index their nonzero first digits by \(j\bmod(q-1)\) and their successive digits by the base-\(q\) expansion of \(\lfloor j/(q-1)\rfloor\), using fixed residue representatives. Two nodes then agree modulo \(\mathfrak p^e\) exactly when their indices agree modulo \((q-1)q^{e-1}\). At each depth the number of *other* indices agreeing with a given one is at most the corresponding floor in \(L_{\mathfrak p}(k)\). Summing over depths bounds the valuation of \(\prod_{j'\ne j}(v_j-v_{j'})\).

At the unique dyadic prime the residue size is two and \(\varpi=2-\zeta_{2n}-\zeta_{2n}^{-1}\) is a uniformizer of \(F_{\mathfrak p}\). The identity
\[
 N_{K/F}(1+(1-\zeta_{2n})t)=1+\varpi(t+t^2)
\]
and Hensel lifting of \(t+t^2=\varpi w\) at \(t=0\bmod\varpi\) give all of \(1+\varpi^2 O_{F_{\mathfrak p}}\) as norms of units. Choose \(v_j=1+\varpi^2w_j\), with \(w_j\) formed from the binary digits of \(j\) as residue digits in powers of \(\varpi\). This permits zero and nonunit \(w_j\). The valuation of the difference product is at most \(2k+\sum_{e\ge1}\lfloor k/2^e\rfloor\le3k\). The actual norm inputs \(\eta v_j\) may be nonunits or fractional. Interpolating \(P(\eta T)\) at the integral \(v_j\) keeps the valuation of \(\eta\) separate.

At every place, \(v_{\mathfrak p}(P(\eta v_j))\ge b_{\mathfrak p}\). Every coefficient of the Lagrange numerator \(\prod_{j'\ne j}(T-v_{j'})\) is integral. Applying the denominator bound to the coefficient at each degree \(j\) gives \(v_{\mathfrak p}(c_j)\ge b_{\mathfrak p}+jv_{\mathfrak p}(\mathfrak a)-L_{\mathfrak p}(k)\). Multiplication over the finite places, using \(N_F\mathfrak a=D\), proves
\[
                  |N_Fc_j|D^{-j}\ge M\Delta_k^{-kd}
                         \qquad(c_j\ne0).                       \tag{1}
\]
Equal-residue interpolation for fixed divisors is classical. [Bhargava on fixed divisors](https://www.sciencedirect.com/science/article/pii/S0022314X9892220X)

For an odd place \(L_{\mathfrak p}(k)\) vanishes unless \(q\le k+1\), and it is at most \(kq/(q-1)^2\). Frobenius in the real cyclotomic field gives \(q\equiv\pm1\bmod 2n\), with at most \(d\) primes of a given numerical norm. Summing \(\log(q)\,q/(q-1)^2\) along \(2nj\pm1,\ j\ge1,\ q\le k+1\), costs \(O(\log^2(2k)/n)\) by the harmonic sum. The dyadic contribution is \(3\log(2)/d\). Thus \(\log\Delta_k=O((1+\log^2(2k))/n)\) with an absolute constant.

## A coupling on the full trace simplex

Let \(\nu\) be the measure in Smith's Example 5.16, adapted there from Serre. It is supported on \([a,b]\), has mean \(m_\nu\), and, for \(X\sim\nu\), satisfies
\[
 \mathbb E\log X\ge0,\qquad
 \mathbb E\log|X-r|\ge\gamma\log|r|\quad (r\in\mathbb C\setminus\{0\}).
\]
The second inequality follows from the example's bound on \(U^\nu(r)+\gamma\log|r|\), with \(U^\nu(r)=-\mathbb E\log|X-r|\) and a negative upper bound. The logarithmic singularities on the support are integrable. The parameters, potential estimate and numerical mean bound used here are those in the primary source. [Smith, Example 5.16](https://arxiv.org/pdf/2111.12660#page=42)

Let \(\ell\) be the lowest degree with \(c_\ell\ne0\). Set \(Q_i(T)=P^{\sigma_i}((g/h_i)T)\), and let \(C_i,E_i\) be the absolute values of its leading coefficient and its coefficient at degree \(\ell\), respectively. Since \(\prod_i(g/h_i)=1/D\), (1) implies that both \(\prod_i C_i\) and \(\prod_i E_i\) are at least \(M\Delta_k^{-kd}\).

For any \(S\ge1\), each nonzero root \(r\) of \(Q_i\), counted with multiplicity, contributes
\[
 \mathbb E\log|SX-r|=\log S+\mathbb E\log|X-r/S|
       \ge (1-\gamma)\log S+\gamma\log|r|.
\]
Each of the \(\ell\) roots at zero contributes \(\log S+\mathbb E\log X\ge\log S\). The absolute product of the nonzero roots is \(E_i/C_i\), including the empty product when \(\ell=k\). Summing over roots and places gives
\[
 \sum_i\mathbb E\log|Q_i(SX)|
 \ge (1-\gamma)\log\prod_i C_i+\gamma\log\prod_i E_i
                    +kd(1-\gamma)\log S
 \ge \log M-kd\log\Delta_k+kd(1-\gamma)\log S .                 \tag{2}
\]
In particular the expectation is at least \(\log M\) for \(S\ge S_k\).

Write \(Q_\nu\) for the quantile function, with endpoint values \(Q_\nu(0)=a,\ Q_\nu(1)=b\). For one uniform \(V\in[0,1)\) set \(X_i=Q_\nu((V+i/d)\bmod1)\), \(0\le i<d\). Each marginal has law \(\nu\). For every \(V\), one argument falls in each interval \([j/d,(j+1)/d)\). By monotonicity their average quantile is bounded by the right Riemann sum. The left and right sums differ by \((b-a)/d\) and enclose the integral \(m_\nu\). Consequently the tuple
\[
                         u_i=gS X_i/h_i
\]
is strictly positive and has \(\sum_i h_i u_i/d\le gS(m_\nu+(b-a)/d)\) for every draw. Since (2) uses only the marginals, the logarithm of the supremum on this simplex is at least \(\log M\) at \(S=S_k\). This proves the theorem.

## Positive-weight sums of logarithms

Fix finitely many nonzero polynomials \(P_j\) with degrees \(1\le k_j\le k\), fixed norm divisors \(M_j>0\) as above, and positive real weights \(w_j\). Use a common \(\widehat\Delta=\max_j\Delta_{k_j}\) and \(S=\widehat\Delta^{1/(1-\gamma)}\). The estimate for \(\log\widehat\Delta\) is still \(O((1+\log^2(2k))/n)\). The same coupled law on the same simplex gives, term by term in (2),
\[
 \mathbb E\sum_j w_j\log\!\left(
       \left|\prod_i P_j^{\sigma_i}(u_i)\right|/M_j\right)\ \ge\ 0 .
\]
Thus a uniform strictly negative upper bound on this sum, or equivalently a uniform upper bound strictly below one on the corresponding weighted product, fails when \(B/g\ge S(m_\nu+(b-a)/d)\). The assertion concerns the chosen sum. Its proof gives no tuple at which every individual logarithm is nonnegative simultaneously.

The obstruction applies to this relaxation over positive real tuples. Certification using actual Galois relations, different polynomials on constrained subregions, or divisibility proved only for affordable words can use information absent from the simplex. The proof uses the published numerical parameters without a new numerical calculation and yields no complexity lower bound for unrestricted exact SVP. A related use of archimedean capacity and finite-place integer-valuedness to bound univariate auxiliary polynomials appears in work on Coppersmith's method. [Chinburg, Hemenway, Heninger and Scherr](https://arxiv.org/abs/1605.08065)
