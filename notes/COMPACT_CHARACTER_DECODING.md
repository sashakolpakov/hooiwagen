# Recovering a field line from multiplicative character readings

Let \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), with \(n\ge8\) dyadic. Fix \(\sigma(\zeta)=\zeta^5\), of order \(D=n/2\). For \(Q=\sum q_jX^j\) define
\[
                  Q[f]=\prod_j(\sigma^j f)^{q_j}.
\]
The input to the physical problem is \(P=(p,\zeta-\omega)\) and a coefficient energy cap \(B\). The following two operations can be composed. The first starts from small character images in input-generated residue windows. The second uses explicit field readings and costs polynomially in the bit lengths of the exponents that occur in its inversion.

## From residue characters to an explicit field reading

At a split place \(\rho\) where every participating \(f(\rho^{5^j})\) is nonzero, the residue \(Q[f](\rho)\) is a character of the joint multiplicative evaluation vector. Projective readings suffice when the coefficients sum to zero in every independently rescaled block. More generally, include the unknown scales in the group before computing the character image. A character maps an explicitly presented finite torus coset to a single coset in \(\mathbb F_p^\times\). Its generator images give its order, and a short list can be enumerated exactly. Even if every input coordinate has large order, this character can be constant. [Joint window construction](JOINT_TORUS_WINDOWS.md)

Write \(Q[f]=r/s\) with \(r,s\) the products of conjugates of \(f\) at positive and negative exponents. If \(q(f)\le B\), then for \(k=\sum|q_j|\),
\[
          \sqrt{q(r)+q(s)}\le H=\sqrt{2}\,\max(1,nB)^{k/2}.
\]
Indeed every embedding of \(f\) has absolute value at most \(\sqrt{nB}\). Suppose \(t\) distinct sites yield candidate ratios \(u_\rho\) and let \(\Delta=p^t\). Form the rank-two \(R\)-module of pairs \((a,b)\in R^2\) satisfying \(a(\rho)u_\rho+b(\rho)=0\) at the selected sites. Its coefficient covolume is \(\Delta\) by the Chinese remainder theorem. In this invariant metric the first-vector part of Theorem B(b) yields a nonzero pair of Euclidean length at most \(32n\Delta^{1/(2n)}\), at fixed module rank and quasipolynomial degree cost. [Subroutine and scope](BINARY_FORM_DESCENT.md)

For the branch of correct readings, \(\Delta\) divides \(N(ar+bs)\) if the latter is nonzero. Embedding-wise Cauchy–Schwarz followed by AM–GM on the two factors gives
\[
            |N(ar+bs)|\le
            \bigl(\sqrt{q(a)+q(b)}\sqrt{q(r)+q(s)}\bigr)^n.
\]
Thus \(\Delta>(32nH)^{2n}\) forces \(ar+bs=0\). Since \(s\ne0\), one has \(a\ne0\) and obtains the exact field element \(-b/a\). On an incorrect branch discard a zero denominator or a zero result and price any other resulting candidate downstream.

On \(p\ge2^{n/4}\), \(O((k+1)\log(nB))\) correct small lists at distinct usable sites suffice, provided that many sites are available. Guess sites and list entries within the charged budget. In particular, if \(k\) is polylogarithmic, the number of sites is polylogarithmic, and quasipolynomial lists can be combined in quasipolynomial time. Candidate filters with that weight have at most \((2D+1)^k\) signed descriptions. This bound includes search over different supports. Distinct filters used together must be correct for the same word; their joint branch count also has to fit the budget.

## Inverting several readings with large Bézout coefficients

Suppose actual field elements \(h_i=Q_i[f]\) have been obtained for some nonzero \(f\in P\), \(q(f)\le B\). Let \(d\mid D\). Assume
\[
            \gcd(X^D-1,Q_1,\ldots,Q_s)\mid X^d-1
            \qquad\text{in }\mathbb Q[X].
\]
One can construct a list of rational spaces, one of which is exactly \(f\,\mathrm{Fix}(\sigma^d)\). Its rational dimension is \(2d\). The construction takes classical polynomial bit time in the explicit data, \(n,\log(B+1)\). Then intersect each nonzero candidate space with the **original** \(P\) by integer linear algebra and solve exact SVP in its inherited metric. The latter adds \(\exp(O(d^2))\operatorname{poly}(\text{input bits})\) by fixed-dimensional lattice methods. Extra spaces produced on an incorrect branch can be subjected to the same dimension bound and physical verification.

1. Solve for \(A_i\) of degrees below \(D\) in the cyclic polynomial algebra over \(\mathbb Q\), and clear denominators to obtain
   \[
              L(X^d-1)=\sum_i A_i(X)Q_i(X)\pmod{X^D-1},\quad L>0 .
   \]
   Divisibility in the hypothesis is exactly the solvability condition. Gaussian elimination gives polynomial bit lengths for \(L\) and the integral coefficients of the \(A_i\). For \(y=\sigma^d f/f\) this gives \(y^L=\prod_i A_i[h_i]\). Retain that right side as a product of the given bases with signed binary exponents.

2. Choose a small auxiliary prime \(\ell\equiv1\bmod 2n\) prime to \(L\) and to the integer denominators and numerator norms of the given \(h_i\). All excluded integers have polynomial bit length and can be computed without expanding the product. To bound the numerical size of \(\ell\), let \(v\) bound the number of excluded rational primes by their total bit length. Choose \(M\) a power of two greater than \(v\). The \(M\) classes \(1+2nj\bmod 2nM\), \(0\le j<M\), are reduced. Linnik's theorem gives a prime at most \((2nM)^{O(1)}\) in each, up to an absolute constant. At least one is eligible. Scanning split primes until the first eligible one therefore costs polynomial bit time. [Xylouris, *On Linnik's constant*](https://arxiv.org/abs/0906.2749)

3. Put \(R_0^2=2^{2n}B\) and choose \(N\) with \(\ell^N>(2nBR_0^2)^{n/2}\). Choose any primitive \(2n\)-th root modulo \(\ell\) and Hensel lift it to \(\ell^N\). At that place evaluate the compact product by signed binary powering. It is a unit. Enumerate at most \(\ell-1\) possible nonzero residues whose \(L\)-th power equals it modulo \(\ell\); each simple root lifts uniquely to \(\ell^N\) since \(\ell\nmid L\). The number of branches is polynomial even when the integer \(L\) is exponentially large.

4. For each lift \(u\), run LLL in the rank-\(2n\) integer lattice of pairs satisfying \(a(\zeta_\ell)+u b(\zeta_\ell)=0\bmod \ell^N\). On the correct branch \((-\sigma^d f,f)\) belongs to this lattice and has squared length at most \(2B\). Standard LLL therefore gives a nonzero pair of squared length at most \(R_0^2\). Discard longer outputs on other branches. For the true lift, \(c=af+b\sigma^df=(a+by)f\) is integral and has local valuation at least \(N\). This also holds if \(f\) itself vanishes at the chosen place, since \(y^L\) and hence \(y\) are units there. Cauchy–Schwarz gives \(q(c)\le2nBR_0^2\), so \(|Nc|\le(2nBR_0^2)^{n/2}<\ell^N\). It follows that \(c=0\). [Lenstra, Lenstra and Lovász, LLL reduction](https://doi.org/10.1007/BF01457454)

5. Solve \(ax+b\sigma^d x=0\) over \(\mathbb Q\). Discard zero kernels. A nonzero kernel has dimension \(2d\), since the ratio of any two nonzero solutions is fixed by \(\sigma^d\). On the correct branch this is the asserted space. No verification involving an expanded \(L\)-th power is needed for shortest-word optimization. The original norm and congruence verify every returned word.

A small collection of filters suffices whenever the gcd test succeeds for a larger collection. Indeed \(X^D-1\) has \(1+\log_2 D\) distinct rational irreducible factors. For each factor absent from \(X^d-1\), select one filter in the collection not divisible by it. Thus for polylogarithmic filter weights, one may enumerate the filter subsets as well as the local readings at quasipolynomial total cost on the specified coverage class.

## Exact inversion replay

Take \(Q=(X-1)(X+64)\). Modulo \(X^D-1\), multiplying \(X+64\) by \(\sum_{j<D}(-1)^j64^{D-1-j}X^j\) gives \(L=64^D-1\) for even \(D\). The replay passes the expanded rational coefficients of \(h=Q[f]\), the cap, and the native ideal into the decoder. The harness constructs \(h\) from an LLL word, so this experiment tests inversion of a supplied reading. In degrees eight and sixteen it recovers a Gaussian line containing a native minimum of energy three and checks it independently. At degree sixteen \(L=281474976710655\). The computation lifts all three candidate roots at \(\ell=193\) to \(\ell^{43}\). Two give zero rational kernels; the third yields the verified line. At degree eight it lifts three roots at \(\ell=97\) to \(\ell^{15}\), again finding one nonzero kernel. The harness checks equality with the supplied field reading after the original optimization. [Exact replay](../code/experiments/torus_filter_inversion.py)

The remaining arithmetic question is whether input-chosen windows on every native instance supply sufficiently many affordable, simultaneous character readings for one minimum, or some other cut after those readings fail. The Bézout denominator and the absence of an explicit unit-group presentation no longer obstruct inversion under the stated hypotheses.
