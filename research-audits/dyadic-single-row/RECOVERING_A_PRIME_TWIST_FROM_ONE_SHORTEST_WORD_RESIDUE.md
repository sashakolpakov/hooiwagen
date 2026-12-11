# A shortest-word residue recovers the hidden prime twist and its whole shell

Alexander Kolpakov

For every sufficiently large dyadic degree \(n\), there are \(2^{\Omega(n^{1/2+\delta})}\) distinct ordinary ideal classes, for an absolute \(\delta>0\), with the following property. Each has single split-prime presentations at binary-large primes in which a deterministic polynomial-time algorithm recovers the hidden ideal, an exact marked isometry, and the entire physical shortest shell. The input consists of the new prime and its residue root. A dyadic phase chosen during generation makes one shortest-word residue common to all the hidden choices. Recognition checks the recovered ideal on every input. Generation has expected classical polynomial bit cost. The normalized squared minimum in these classes grows as \(\Theta(n^{1/2+\delta})\).

At prescribed phase one modulo \(4R\), a zero-error expected quantum quasipolynomial algorithm recovers the same family from two marked coordinates. Its criterion uses the norm of the source ideal's intersection with \(R\), so it also recognizes source ideals whose shortest words are unknown.

## Decoding one residue at binary precision

Write \(R=\mathbf Z[\zeta_{2n}]\), \(q(x)=\operatorname{Tr}(x\bar x)/n\), and use the coefficient basis, in which \(q\) is ordinary squared length. Given a prime \(p\equiv1\pmod{2n}\) and an element \(r\) of order \(2n\bmod p\), put \(P=(p,\zeta_{2n}-r)\) and \(U=P/\bar P\). These input conditions can be checked deterministically. Since \(U\bar U=R\), every nonzero element of \(U\) has integral grade at least one. Also \(L=pU\subset R\) has index \(p^n\), since \(N(U)=1\). Its basis matrix is invertible modulo every dyadic integer \(Q\).

Let \(B\ge1\) be an integer cap and let \(Q\) be a power of two satisfying

\[
                             Q>2^{(n+1)/2}\sqrt B.                 \tag{1}
\]

Given \(a\in R/QR\), one can find the unique \(y\in U\) with \(q(y)\le B\) and \(y\equiv a\bmod Q\) at the dyadic place, or certify that the residue has no such word. Indeed \(p y\equiv p a\bmod QR\) is the same congruence in integral coordinates. With \(M\) an integer basis of \(pU\), solve \(M t_0\equiv pa\bmod Q\). The entire fiber in \(U\) is \(y_0+QU\), with \(y_0=Mt_0/p\).

Apply nearest-plane rounding to \(-y_0\) on a \(3/4\)-LLL basis of \(QU\). For Gram–Schmidt lengths \(g_j\), size reduction and the Lovász condition give \(g_j\ge2^{-(j-1)/2}g_1\), and \(g_1\ge\lambda_1(QU)\ge Q\). A candidate at distance at most \(\sqrt B<\min_j g_j/2\) is recovered at every rounding step by orthogonal projection from the last index down. Check the rounded word's exact grade and residue. If either fails, the inequalities prove emptiness. Both the rational LLL computation and rounding have polynomial bit cost in \(n,\log p,\log Q,\log B\). [Lenstra, Lenstra and Lovász, *Factoring polynomials with rational coefficients*](https://doi.org/10.1007/BF01457454) · [Babai, *On Lovász’ lattice reduction and the nearest lattice point problem*](https://doi.org/10.1007/BF02579403)

## Recovering a mask with a common first word

Use the calibrated two-window construction over a fixed dyadic lower degree \(m\), with \(e=n/m\), small model prime \(p_0=n^{O_m(1)}\), and a chosen order-\(2n\) element modulo \(p_0\). The lower ideal \(D\subset R_m\), its minimum \(E\), and all of \(\mathrm{Min}(D)\) are computable in deterministic polynomial time. Fix any one \(0\ne w\in\mathrm{Min}(D)\subset R\) by a deterministic rule. For every allowed mask \(T\) of optional pairs of split places, its ideal \(I_T=S_T/\bar S_T\) has

\[
          \mathrm{Min}(I_T)=\{\zeta_{2n}^{j}z:0\le j<e,\ z\in\mathrm{Min}(D)\},
          \qquad \mu(I_T)=E=\Theta_m(n^{1/2+1/(m+2)}).
\]

The \(2^{\lfloor E/2\rfloor}\) masks have mutually distinct ordinary classes. All masks in a fixed prime/root trial share this exact set of field elements. The calibration and the guard for the longest optional window are part of the model checks. [Two split-prime windows and the optional masks](SUPER_SQUARE_ROOT_MINIMA_ON_SPLIT_PRIME_WINDOWS.md#an-exponential-family-with-a-common-shortest-shell)

Take \(Q=2^{\lceil(n+1)/2\rceil+\lceil(\log_2 n)/2\rceil+1}\), so (1) holds for every \(B\le n\). The bound \(E\le n\) also follows from Minkowski's cube bound on the covolume-one ideal \(I_T\). For **each** mask, apply the prescribed-class sampler to \(S_T\) with \(x/\bar x\equiv1\bmod QR\) at the dyadic place. It returns \(P=xS_T\), hence the norm-one multiplier \(t=x/\bar x\) sends \(I_T\) to \(U\). Here \((1-\zeta_{2n})^{n\log_2 Q}R=QR\) uses local exponent \(s=n\log_2 Q=O(n^2)\). On each resulting input \(tw\equiv w\bmod Q\) and \(q(tw)=E\). The new prime may be much larger than \(Q\). The decoding bound uses the minimum of the *fractional* lattice \(U\), so its validity is independent of the numerical prime. [Split prime with prescribed dyadic phase](DYADIC_PHASE_CONTROL_ON_A_PRESCRIBED_SPLIT_PRIME.md)

On a supplied \(p,r\) the following is a verified recognition and shortest-word algorithm.

1. Enumerate the calibrated \(p_0\) and residue roots in the finite model range. In each trial compute \(D,E,w\) and check the model guards. Decode the single residue \(a=w\bmod Q\) at cap \(E\) by (1). Skip a trial with an empty fiber or a zero output.
2. For a decoded \(y\), form \(t=y/w\) in \(K\). Test \(t\bar t=1\) and \(t\equiv1\bmod Q\) at the dyadic place for exact phase-one recognition. Compute \(J=t^{-1}U\).
3. Test \(p_0^2 R\subseteq p_0J\subseteq R\). At every known split place \(V\mid p_0\), the two ideal-containment tests \(p_0J\subseteq V\) and \(p_0J\subseteq V^2\) now determine \(v_V(p_0J)\in\{0,1,2\}\). Subtract one to obtain the orders of \(J\). Read the required core signs, reciprocal signs, and paired optional choices. Rebuild the corresponding \(I_T\) and verify literal equality \(I_T=J\) by integer normal form.
4. On success, return the mask and \(t\), and multiply the displayed common shell by \(t\). Every output is an actual shortest word of \(U\), and every tied shortest word occurs. In a source-generated trial the genuine word \(tw\) is uniquely determined by its residue and cap, so all these checks pass. More generally the test recognizes **every** supplied prime admitting the indicated phase-one marked isometry from a member of the calibrated family. Exhaustion certifies absence of such a presentation in this bank.

The model scan is \(n^{O_m(1)}\) and every field, ideal, and nearest-plane computation is polynomial in the written heights. There are at most \(e\,3^m\) returned words since distinct lower shortest words have distinct residues modulo \(3D\). The verification never enumerates masks. A supplied feasible residue \(\rho\in(R/QR)^\times\) for the multiplier has the same algorithm, with \(a=\rho w\) and the check \(t\equiv\rho\bmod Q\). The latter check is needed when cancellation of \(w\) in the local ring is unavailable. A known bank of several possible first-word residues costs one decoding call per residue.

The recovered source is a literal coefficient ideal. Indeed, in two successful model trials with primes \(p_0,p_1\) and multipliers \(t_0,t_1\) of the same phase, both \(p_0t_0,p_1t_1\) belong to \(U\) since each model ideal contains its model prime as an integer. Then \(p_0p_1(t_0-t_1)\in QU\) has length at most \(2p_0p_1<Q\) for sufficiently large \(n\). It vanishes. Multiple names for the same model ideal give the same transport.

The new prime label can be computed from the recovered physical word. The operation \(x\mapsto tx\) preserves every Hermitian product \(x\bar z\) and hence the full autocorrelation of each word. Its ordinary coefficient vector can change. The shared absolute dyadic residue is the additional datum that makes these otherwise unrelated ideal classes decodable. For a prime outside the recognized bank the procedure supplies no global shortest-vector conclusion.

## Recovering an entire source ideal from a height bound

There is a separate recovery theorem that requires no source word. Supply a positive integer \(D_0\) in binary, a dyadic integer \(Q\), and a unit residue \(\rho\in R/QR\) given by its coefficients. Assume

\[
                            Q>2^{n/2+1}D_0^2.                       \tag{2}
\]

From \(P\) alone, with these parameters, one can decide in deterministic polynomial bit time whether there is a field element \(t\) with \(t\bar t=1,\ t\equiv\rho\bmod Q\) such that \(I=t^{-1}U\) contains a positive rational integer \(d\le D_0\). If such a presentation exists, both \(t\) and \(I\) are unique and the algorithm returns them. The height condition can equivalently be written \(dR\subset I\). The integer \(d\) itself is unknown.

In the product of coefficient Euclidean space and the ordinary real line form the rank-\((n+1)\) lattice

\[
                 \Lambda=\{(z,k)\in U\oplus\mathbf Z:z\equiv \rho k\bmod Q\}.
\]

Any integral representative of the supplied residue works. With \(M\) as above the defining congruence is \(M u\equiv p\rho k\bmod QR\) for \(z=Mu/p\), so integer normal form computes its basis. If a desired presentation exists, \((dt,d)\) belongs to \(\Lambda\) and has length \(\sqrt2\,d\). The first vector \((z,k)\) of a \(3/4\)-LLL basis has length at most \(2^{n/2}\sqrt2\,d\). The field element \(d z-k(dt)\) belongs to \(U\) and vanishes modulo \(Q\) at two, hence belongs to \(QU\). Since \(\|t\|=1\), Cauchy–Schwarz gives

\[
          \|d z-k(dt)\|\le \sqrt2\,d\,\|(z,k)\|
                              \le 2^{n/2+1}d^2<Q.
\]

Every nonzero word of \(QU\) has length at least \(Q\). Thus \(z=kt\), and \(k\ne0\) because the LLL vector is nonzero. This conclusion holds simultaneously for every feasible presentation using the same computed LLL vector.

If \(k=0\), reject. Otherwise set \(t=z/k\), check the field norm and the dyadic residue exactly, and form \(I=t^{-1}U\). Integer normal form on \(I\cap\mathbf Z\) gives its positive generator. Accept exactly if that generator is at most \(D_0\). This final test also certifies existence on arbitrary supplied primes. Coefficients after rational LLL, division and ideal transport have bit length polynomial in \(n,\log p,\log Q,\log D_0\). The test concerns the specified precision, phase and height bound.

For generation from a written canonical \(I=A/\bar A\), a suitable binary height bound is obtained directly from any rational coefficient basis \(C/H\), with \(C\) integral nonsingular and \(H\) a positive integer. The adjugate identity gives \(|\det C|R\subset I\), so one may use \(D_0=|\det C|\), or a common public upper bound. A precision satisfying (2) costs \(\log_2 Q=O(n+\log(2D_0))\) bits if chosen minimally. The prescribed-phase prime sampler now makes the original coefficient ideal recoverable from the bare prime and those parameters, even across source families with different first shells. Once \(I\) is recovered, any exact algorithm for its recognized source presentation transfers its answer by \(t\). Arbitrary recovered ideals still require their own shortest-vector computation.

## Recovering the masked family at modulus four

There is an alternative quantum algorithm at small numerical modulus. Supply a dyadic integer \(Q\ge2\) and \(\rho\in(R/QR)^\times\). Given the bare prime, it finds **all** norm-one \(t\equiv\rho\bmod Q\) such that \(I=t^{-1}U\) satisfies

\[
                        2\,N(I\cap R)^{2/n}\le Q.                  \tag{3}
\]

It takes zero-error expected quantum \(2^{O(\log^2(2n))}\operatorname{poly}(\beta)\) bit time, where \(\beta\) includes the written prime, modulus, and residue. The operation used is the existing algorithm for all marked subspaces of minimum normalized determinant. Its rank-two volume comparison is the one used for complementary pairs in graph lattices. [All equal-slope subspaces](ALL_EQUAL_SLOPE_SUBSPACES.md) · [Rank-two graph filtration](COMPLEMENTARY_PAIRS_AND_GRAPH_FIBERS.md#computing-the-line-and-its-metric)

Construct the rank-two marked lattice

\[
    L=\{(z,v)\in U\oplus R : z\equiv\rho v\bmod Q\}
\]

with the sum of the two canonical coefficient metrics. Simultaneous multiplication by \(\zeta_{2n}\) gives its marking. Reduction on \(U\) is onto, so \(L\) has index \(Q^n\) in the covolume-one product. Its squared determinant scale \(\operatorname{covol}(L)^{1/n}\) is \(Q\). For a phase-compatible candidate \(t\), the entire saturated field line is

\[
               L\cap K(t,1)=(t,1)(I\cap R).
\]

Multiplication by \(t\) is an isometry at every embedding. Consequently the squared determinant scale on this line, using exponent \(2/n\), is exactly the left side of (3).

For two distinct \(K\)-lines the direct sum of their saturated lattices has finite index in \(L\). Its covolume is at most the product of their covolumes, with equality only for orthogonal subspaces. Thus the two squared line scales have product at least \(Q^2\). Every line satisfying (3) attains the minimum normalized determinant among nonzero marked subspaces, including when its scale is exactly \(Q\). Enumerate the at most three minimizing spaces using the cited theorem. On each line with a nonzero second coordinate read \(t=z/v\), and check \(t\bar t=1\), the supplied local congruence, and (3) by the integer comparison \(2^n N(t^{-1}U\cap R)^2\le Q^n\). All arithmetic, including construction of the original rational Gram and saturated bases, has polynomial input bit cost outside that filtration call.

Two distinct passing lines force equality of both scales with \(Q\) and orthogonality. For the graph lines of norm-one \(t,t'\) this gives \(\bar t t'+1=0\), since one can pair against every field multiple in the other line and the trace form is nondegenerate. Thus \(t'=-t\). The common unit residue excludes this possibility for \(Q>2\). For \(Q=2\) the two possible signs yield the same source ideal.

For any written integral \(A\) and \(I=A/\bar A\), the ideal \(I\cap R\) divides \(A\) by comparing valuations. Thus a modulus \(Q>2(NA)^{2/n}\) suffices to recover this particular source when generating a phase-pinned prime, independently of its metric minimum. Clearing a rational integer denominator of a fractional \(A\) leaves \(A/\bar A\) unchanged.

For the calibrated masks above, \(I_T\cap R=S_T\). It is a product of \(O(E)\) places of model norm \(p_0=n^{O_m(1)}\). Hence \(\log N(I_T\cap R)=O_m(E\log n)=o(n)\). Every mask satisfies (3) strictly at \(Q=4\) for all sufficiently large \(n\). Generate the large prime with transport congruent to one modulo \(4R\), run this single rank-two filtration, and check the recovered source against the model by the same paired-site and HNF tests as above. These checks identify the hidden switch choices and provide its whole physical shortest shell. They use no common first-word residue at this precision. The number of ordinary classes and the growing minimum are the same as in the deterministic deep-precision result.

For example the sampler can enforce \(p>n^{n/2}\) by enlarging its norm range with a polynomial number of extra bits. Then \(U\cap R=P\), and any nonzero integral \(u\in U\) has \(q(u)\ge |N(u)|^{2/n}\ge p^{2/n}>n\). Every physical shortest word on the large-prime input is fractional. The constant-modulus procedure recovers it by the certified isometry to the solved source.

## Density of phases for the index test

Fix any canonical unitary coefficient ideal \(U\) in dyadic degree \(n\ge2\) and any \(Q=2^h\ge2\). Choose \(\rho\) uniformly from \(\{b/\bar b:b\in(R/QR)^\times\}\). The probability that some norm-one multiplier \(t\equiv\rho\bmod Q\) passes the index test (3) is at most
\[
               n^{O(1)}(1+\log X)\,2^{-n/2},
               \qquad X=(Q/2)^{n/2}.
\]
In particular this probability is exponentially small in \(n\) at polynomial bit precision in \(n\), uniformly over the input ideal. The successful constructions above choose the phase first and generate the output prime in that class.

Indeed the fixed ring of conjugation in \(R/QR\) has \(2Q^{n/2}\) elements. There is one free constant coordinate, \(n/2-1\) free signed coefficient pairs and two choices in the order-four monomial coordinate fixed under negation. Exactly half are units by toggling the constant parity. The full ring has \(Q^n/2\) units, so the image in the sampling rule has cardinality \(Q^{n/2}/2\). If a lift \(t\) passes, then \(I=t^{-1}U\) satisfies \(I\bar I=R\), and \(S=I\cap R\) has \(NS\le X\). Its prime orders determine \(I=S/\bar S\) exactly. For a fixed \(S\), any two qualifying \(t\)'s differ by a global norm-one unit, hence a root of unity. There are at most \(2n\) different phases from that \(S\).

Put \(\sigma=1+1/\log(eX)\). The Euler-product estimate for the class sampler gives \(\zeta_K(\sigma)\le n^{O(1)}\zeta(\sigma)\) uniformly here. Its partial-summation bound uses only \(1<\sigma\le2\), and the low prime-power estimate is uniform on that interval. Therefore the number of integral ideals with norm at most \(X\) is at most \(X^\sigma\zeta_K(\sigma)\le n^{O(1)}X(1+\log X)\). Multiplying by \(2n\) and dividing by the number of possible phases proves the bound. This estimates fresh uniform probes after \(U,Q\) have been fixed. A rule that selects a phase from the full input can have a different success probability. [Uniform Euler-product estimate](CLASS_PRESCRIBED_SPLIT_PRIME_TWISTS.md#prime-density-and-the-regulator-cancellation)

The factor \(1+\log X\) can also be removed. For each ordinary class choose an integral representative \(A\) with norm at most \(2^{n(n-1)/4}\), by the LLL ideal reduction. Then \(R\subset A^{-1}\subset (NA)^{-1}R\), so an HNF basis and its inverse have polynomially many bits uniformly in \(n\). For \(Y\ge Y_0=\exp(n^C)\) with a fixed sufficiently large \(C\), the class sampler's geometric cell margin holds simultaneously for all these representatives. For every integral ideal of class \([A]\) with norm in \([Y,2Y)\), its \(w_K i_0\) generators in the half-open logarithmic core of \(A^{-1}\) have disjoint ordinary basis cells, each contained in the padded region. Equation (1) of that sampler and the cell volume hence bound the number of these ideals by an absolute constant times
\[
        \frac{(2\pi)^{n/2}R_KY}{w_K\sqrt{\Delta_K}}
                  =\frac{\kappa_KY}{h_K}.
\]
The equality is the analytic class-number formula. Summing over classes and dyadic shells bounds the contribution above \(2Y_0\) by \(O(\kappa_K X)\). For \(X\le 2Y_0\) the preceding Rankin estimate is \(n^{O(1)}X\); use the same estimate at \(2Y_0\) for the small ideals when \(X>2Y_0\). Thus the success probability is at most \(n^{O(1)}2^{-n/2}\) at every dyadic modulus.

For comparison, at \(Q>2^{(n+1)/2}\) one can construct a passing phase for every bare split prime. An LLL vector \(z\ne0\) in \(P^{-1}\) makes \(A=(z)P\) integral with \(NA\le 2^{n(n-1)/4}\). Remove any power of the ramified uniformizer from \(z\) until it is a dyadic unit; this keeps \(A\) integral and only decreases its norm. The computable phase \(\rho=\bar z/z\bmod Q\) passes with \(I=A/\bar A\), because \(N(I\cap R)\le NA\). Choosing this phase recovers an already constructed representative. Its own shortest-word problem still has to be solved.
