# Reading a dense relative norm together with a quartic tag

Alexander Kolpakov

Let \(K=\mathbf Q(\zeta_{2n})\), \(n\ge4\) dyadic, \(\tau(\zeta)=\zeta^{-3}\), and let \(\sigma\) generate \(H=\operatorname{Gal}(K/\mathbf Q(i))\). On a fractional ideal \(I\) use its original metric \(q(x)=\operatorname{av}_K(\alpha x\bar x)\), \(\alpha\) totally positive, with squared scale \(g=(NI)^{2/n}\operatorname{GM}(\alpha)\). For a subfield \(E\subseteq K\) put
\[
          Z=N_{K/E}(x),\qquad Y=x^3\tau x,qquad h=[K:E].
\]

For \(E=\mathbf Q(i)\), a supplied relation supported on any collection of monomials \(Z^{b_i}Y^{a_i}\) with **pairwise distinct** \(a_i\) has complete readout at the universal minimum cap in expected bounded-error quantum time \(2^{O(\log^2(2n))}\operatorname{poly}(n,d,\beta)\), where \(d\) is its numerical total degree in \((Z,Y)\) and \(\beta\) is the written input size. Every affordable zero of the relation is returned, including all ties. This uses the actual dense norm with \(n/2\) conjugate factors. The relation must be acquired separately. [Frobenius readout on the quartic value ideal](FROBENIUS_READOUT_ON_THE_QUARTIC_VALUE_IDEAL.md) · [Earlier norm-pencil readout](../global-unconditional-audit-2026-12-06/SPARSE_NORM_PENCIL_FAMILY_READOUT.md)

## Eliminate the norm variable before taking residues

For a nonzero \(F(Z,T)\in K[Z,T]\), take the monic gcd \(c(Z)\) of its nonzero coefficients as a polynomial in \(T\), giving \(F=cP\), where the coefficients of \(P\) have gcd one in \(K[Z]\). First handle \(x=0\) directly. On the primitive component \(P(Z,Y)=0\), a constant has no zeros, and a form independent of \(Z\) is already a univariate tag relation.

Otherwise let \(r\) be the order of \(\sigma|_E\) and put
\[
       R(T_0,T_1)=\operatorname{Res}_{Z}
          \big(P(Z,T_0),(\sigma^r P)(Z,T_1)\big) .                     \tag{1}
\]
Here \(\sigma^r\) acts on coefficients. This resultant is nonzero. A common root of the polynomials over \(K(T_0,T_1)\) would be algebraic over \(K(T_0)\). The fresh variable \(T_1\) remains transcendental over that algebraic extension. Hence all the coefficients of \(\sigma^r P\), viewed as a polynomial in \(T_1\), would vanish at the root, contradicting their gcd one. Its total degree in the two displayed variables is at most \(2d^2\). The Sylvester determinant, coefficient conjugation and gcd have polynomial bit complexity in numerical \(d\) and the written data.

Since \(\sigma^r Z=Z\), a true zero satisfies \(R(Y,\sigma^rY)=0\). Use the consecutive-slot quartic theorem with \(r+1\) slots, leaving unused slots absent. Its cost at \(\mu(I)\le B\le2ng\) is at most \(2^{O(\log^2(2n)+(r+1)\log(2+n+d))}\operatorname{poly}(\beta)\). An outward dyadic \(ng\le B\le2ng\) is always computable. For Gaussian \(E\), \(r=1\), giving the rate stated above. The larger zero set from the resultant is harmless: invert all returned tags and check the original norm, original relation, lattice membership and cost. For \(E=K\), instead substitute directly to get \(F(T_0,T_0^3T_1)\) in the two consecutive \(\tau\)-slots of \(x\); distinct monomials have distinct exponent vectors. Apply the same one-prime consecutive readout on \(I\) itself, at normalized cap \(B/g\). [Consecutive affine-ideal readout](MULTIPRIME_AFFINE_BALLS_AND_FROBENIUS_READOUT.md)

More generally for \(P(Z,T_0,\ldots,T_{k-1})\) primitive in this coefficient sense, use the first \(k\) slots and a disjoint block starting at \(t=r\lceil k/r\rceil\). Distinct fresh variables give the same nonzero resultant proof. The output has at most \(t+k\) consecutive slots. Charge the written or expanded resultant size and the numerical degree bound \(2d^2\), including dense-polynomial arithmetic when \(k\) grows. Actual feasible words obey the equation even when physical conjugates repeat; a large slot count can make this estimate expensive.

## Pure norm factors

For unrestricted \(F\), factor its content \(c(Z)\) over \(K\), retain its roots in \(E\), and handle the corresponding norm fibers. Zero has its unique preimage. Other roots may have infinitely many rational preimages. One unconditional complete fallback is a single enumeration of the actual capped ball for all surviving nonzero roots. Recurse on the residue classes of \(I/2^jI\), using exact ordinary CVP to reject empty cosets. Stop once \(4^jg>4B\), when AM–GM makes each occupied coset a singleton in the ball. Each occupied node has \(2^n\) children and each level has at most \((1+2\sqrt{B/g})^n\) occupied nodes by packing and \(\mu(I)\ge g\). The cost including all norm and physical tests is \(2^{O(n)}(1+2\sqrt{B/g})^n(1+\log_+(B/g))\operatorname{poly}(\beta,d)\). A separately priced norm solver can replace this fallback. [Micciancio–Voulgaris exact CVP](https://doi.org/10.1137/100811970)

For the stated bank with distinct \(Y\)-exponents every nonzero coefficient at a fixed power of \(Y\) is a single monomial in \(Z\). Their gcd is therefore a scalar times \(Z^b\), even after coefficients disappear in the chosen relation. The fallback has no nonzero root to process. A pure norm monomial on its own vanishes only at zero. For a system known to vanish simultaneously one may use all primitive-part readouts and restrict residual pure fibers to the common roots of the individual contents. Exact filtering checks the whole system.

When a supplied relation covers one globally minimizing word, least cost among the valid returned words is the unrestricted minimum. Coverage of every tied minimum or a global empty-ball assertion requires the corresponding coverage hypothesis.

## Continuous-metric limitation

Let \(p\) be the number of physical monomials occurring on a first semistable term and \(m=\max(hb_i+4a_i)\) their physical total degree. The vectors \(\sum_{g\in\operatorname{Gal}(K/E)}g\) and \(3+\tau\) are rationally independent. If \(\tau\) belongs to the subgroup, the identity and \(\tau\) have equal coefficients in the first vector and unequal coefficients in the second; otherwise the \(\tau\)-coordinate alone distinguishes them. Distinct pairs \((a_i,b_i)\) therefore give distinct physical monomials. A constant first term cannot pass the strict test at zero, so assume \(m>0\).

Suppose the coefficient forms take integral values on the entire source ideal and use any compatible Hermitian metrics with uniform evaluation bounds on the continuous source ball. For an exposed vertex of the active degree-\(m\) slice, let \(L\) be the normalized log norm of a proven denominator for its coefficient times its physical column ideal. The continuous-metric test requires
\[
                              B/g<4\exp(2L/m).                            \tag{2}
\]
Indeed one can take normalized phase values \((A_i e^{iv}+B_i e^{-iv})/2\) at one representative per complex place and their conjugates at its partner. Only degree \(m\) contributes to the top \(v\)-frequency. Its independent phases are \(A_i\) and \(\bar B_i\), with amplitude factor \(2^{-m}\). Jensen at that frequency and then at an exposed vertex on the phase torus costs \(4^{-m}\) in the squared kernel. The exact semistable coefficient quotient yields (2). If at most one representative from each conjugate pair occurs, use independent flat phases directly and replace 4 by 1. [Physical-coordinate metric bound](PHYSICAL_TAPS_AND_CONTINUOUS_COEFFICIENT_METRICS.md) · [Coefficient quotient](CONTINUOUS_METRICS_FOR_BINARY_QUARTIC_BANKS.md)

For a proper \(E\), choose any nonidentity \(\rho\in\operatorname{Gal}(K/E)\). At each prime use a semilocal unit \(u=v/\rho v\) in the independent-pair separation operator. Then \(N_{K/E}(u)=1\). For a pair with different quartic exponents the difference character on \(v\) is
\[
                         (a_i-a_j)(1-\rho)(3+\tau).
\]
It is nonzero by invertibility of \(3+\tau\) over the rational group algebra. It has at most four nonzero taps and coefficient \(\ell_1\)-norm at most \(8|a_i-a_j|\le2m\). The odd and dyadic pair bounds of the sparse local theorem therefore apply, with four taps even when the original norm uses all \(n\) embeddings. Each competitor may choose its own unit at the target place. For equal quartic exponents but different norm exponents use a rational local unit; the nonzero exponent difference is \(l=h|b_i-b_j|\le m\). Only odd primes \(\ell-1\mid l\) can cost, with exponent at most \(1+v_\ell(l)\); the unit 5 at two costs \(2+v_2(l)\). By divisor counting this is \(O(\sqrt m\log(2m))\) per pair. For \(E=K\) there are already at most two physical taps. Altogether one has
\[
            L=O((p-1)(1+\sqrt m+m/n)\log(2m+2)).
\]
The same bound follows directly from the position-independent version of the local theorem. For small \(m\), its finite-difference and inverse-Vandermonde estimate gives \(L\le\log(m!)+m\log t\), where \(t\le\min(n,pm)\) counts the union of the automorphisms actually occurring. Split at \(m=(p+2)^4\). Below the split, \(2L/m=O(\log(p+2))\); above it, the pair bound gives \(2L/m=O(\log(p+2)+p\log(2m+2)/n)\). In particular \(B/g\le(p+2)^{O(1)}\) for polylogarithmic \(p\) and quasipolynomial numerical \(m\). The extra \(p\log(2m+2)/n\) term is part of the general estimate. [Sparse local denominator estimates and small-degree interpolation](SPARSE_GALOIS_MONOMIAL_LOCAL_DENOMINATORS.md)

There is a stronger estimate for the designed distinct-exponent bank when \(E=\mathbf Q(i)\) or \(\mathbf Q\). Take \(\rho=\sigma\), so \(W(v/\sigma v)=W(v)/\sigma W(v)\). At every prime the homogeneous binary interpolation units give exactly this ratio. For \(a_* = \max_i a_i\), use the same progression in those units on \(v/\sigma v\); all norm factors disappear from the progression and their values at the semilocal generator of \(I\) stay in the column ideal. All \(a_i\) are distinct, so the complete homogeneous denominator estimate applies with degree \(a_*\), independently of the \(b_i\). When \(a_*=0\) only one monomial can occur, with zero loss. Otherwise \(a_*\le m/4\) and
\[
       L/a_*=O((\log n+\log^2(a_*+2))/n)
\]
under the homogeneous theorem's hypothesis \(n\ge16\), \(a_*<3^{n/4-2}/8\). Thus for \(\log(m+2)=o(\sqrt n)\), the Gaussian norm bank requires \(B/g<1+o(1)\), with arbitrary support size: all its taps lie in \(H\) and are unpaired. For the rational norm the disk bound gives \(B/g<4+o(1)\). Dense norm columns therefore give a complete conditional readout, while this global integer-valued, continuous-ball criterion still has limited coverage. Acquisition using additional constraints on actual affordable words requires a separate argument. [Homogeneous ratio units and normalized denominator](BINARY_QUARTIC_LOCAL_INTERPOLATION_CEILING.md)
