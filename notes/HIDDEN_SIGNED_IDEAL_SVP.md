# Finding the coefficient coordinates before finding a shortest vector

The half-rate theorem below allows independent changes at \(\Theta(n/\log n)\) Fourier check positions. From a Gram matrix and the cyclotomic action it finds every shortest vector in bounded-error quantum \(n^{O(\log n)}\) time. From the checks themselves the algorithm is deterministic and classical. A reference ideal imposing both possible checks gives one prescribed Hermitian value whose solutions include the missing coordinate system. In a fixed-lower-degree family this step also leads to hidden search at polynomially growing normalized minimum. [High-minimum theorem](VANDERMONDE_SWITCH_SHELLS.md#hidden-shortest-vector-search-at-polynomially-growing-normalized-minimum)

Once the coordinates are known, a shortest vector occupies few lower-field coefficient blocks.

Throughout \(n\) is a power of two, \(R=R_n=\mathbb Z[\zeta_{2n}]\), \(K=\mathbb Q R\), and \(q_0(x)=\operatorname{Tr}_{K/\mathbb Q}(x\bar x)/n\). This is the sum of the squares of the power-basis coefficients. Norms of ideals are absolute. The bit length \(S\) includes all supplied matrices, templates and numerical parameters.

## One reference ideal recovers a hidden chart

**Lemma.** Let \(F\) be any specified fractional ideal in coefficient coordinates. Suppose the hidden rank-one input is similar, respecting multiplication by \(\zeta_{2n}\), to \(U=F B^{-1}\) with an unknown integral ideal \(B\). Fix \(c_*<2\) and suppose \((NB)^{2/n}\le c_*\). In bounded-error quantum \(n^{O_{c_*}(\log n)}\operatorname{poly}(S)\) time one can produce a list of verified coefficient charts that includes the promised \(U\). The positive rational squared similarity scale can be unknown. Any additional polynomial-time check on \(U\) can be applied to the list.

Use the orbit of any nonzero rational vector to identify the rational input with \(K\). The written lattice becomes an ideal \(I\); its metric is \(q(x)=\operatorname{Tr}(\alpha x\bar x)/n\) for a computable totally positive \(\alpha\in K^+\). This uses cyclicity of the rational action and the nondegenerate trace pairing. A marked identification with the promised ideal is division by some \(z\in K^\times\), so \(I=zU\) and \(\alpha z\bar z=c\) for a positive rational \(c\). Any squared scale between rational quadratic forms related by a rational matrix is rational by evaluation on a nonzero vector. Form
\[
 M=F^{-1}I,\qquad \nu=\alpha N_{K/K^+}(M),\qquad
 g=N_{K^+/\mathbb Q}(\nu)^{2/n}.
\]
The relative norm satisfies \(\nu R=\alpha M\bar M\). In the true chart \(M=zB^{-1}\), so \(c\in\nu\) and \(c/g=(NB)^{2/n}\). Compute the positive generator \(c_0\) of \(\nu\cap\mathbb Q\) by rational lattice intersection. Then \(c/c_0\) is a positive integer and \(c_0\ge g\) by \((c_0)\subseteq\nu\). Thus \(1\le c/c_0\le c/g<2\), so \(c=c_0\).

Call the repository's prescribed-norm algorithm on \(M,\ c_0/\alpha\). Its cofactor ideal is \((c_0)/\nu\) and its absolute real-field norm is \(NB\) in the promised chart. Test integrality and the numerical bound before the call, so false template guesses cost at most the same time. The algorithm lists all \(x\in M\) with \(\alpha x\bar x=c_0\), including \(z\). For every such word compute \(I/x\), verify the norm equation, and check the desired ideal conditions in coefficient coordinates. Division by \(x\) is an explicit isometry after scaling. Different solutions can give different coefficient ideals; checking the whole list keeps the promised one. On the promise, success on one true template suffices. A different chart passing exact verification also solves the original metric problem. [Rank-one model](TRACE_BOUND_EXACT_SVP.md) · [Prescribed Hermitian norm, proof and bit bound](DYADIC_NORM_COMPLETION.md)

The lemma works with any quasipolynomially enumerable list of reference ideals. It avoids enumerating \(B\), even when \(NB\) is exponential. It also applies when \(F\) and \(B\) share primes.

## Listing a coefficient ball by its occupied blocks

Let \(h\mid n\) be dyadic, and let \(C,D\) be integral ideals of \(R_h\). Suppose a supplied coefficient ideal \(U\) satisfies
\[
                  C R\subseteq U\subseteq D^{-1}R,\qquad
        \log NC,\ \log ND\le K_0 h
\]
with fixed \(K_0\). There is a deterministic classical algorithm listing every shortest vector in \(\exp(O_{K_0}(h^2+h\log n))\operatorname{poly}(S)\) time. For any fixed \(K_1\), the same bound lists the whole ball through squared length \(K_1 h\).

In \(R_h/C\), two coefficient words over \(\{0,\ldots,T\}\) agree when \((T+1)^h>NC\). Choose \(T\) constant in terms of \(K_0\). Their difference proves \(\mu(U)\le T^2h\). Computing the collision is optional. Write \(x=\sum_{j<n/h}\zeta^j x_j\) with \(x_j\in D^{-1}\). Orthogonality gives \(q_0(x)=\sum_j q_h(x_j)\). For each nonzero block, \(D x_j\) is a nonzero integral ideal, so AM–GM gives
\[
                       q_h(x_j)\ge (ND)^{-2/h}\ge e^{-2K_0}.
\]
Thus every word through \(E=O(h)\) has \(O_{K_0,E/h}(h)\) nonzero blocks.

Individual allowed blocks through \(E\) can be listed in \(\exp(O(h))\) time. Enumerate the \(ND\) cosets of \(R_h\) in \(D^{-1}\) by Smith form and center each representative in \([-1/2,1/2]^h\). For a word in the desired ball the integral offset has \(\ell_1\) norm at most \(\sqrt{hE}+h/2=O(h)\). Enumerate its signs and unsigned entries by stars and bars. Try the possible sets of active blocks and their entries, and check membership and exact cost. This proves the bound, including every tie and the cost of unsuccessful trials. For \(h=O(\log n)\) it is \(n^{O(\log n)}\operatorname{poly}(S)\). The same proof works for an intermediate integer lattice between these extended ideals. It uses only its coefficient membership test and the two inclusions.

## Nearly linear many independently switched checks

Fix a split prime \(p\equiv1\bmod 2n\) with \(p\le n^L\), and a primitive \(2n\)-th root \(\omega\) modulo \(p\). The consecutive half-set checks evaluation at \(\omega^u\) for odd \(1\le u<n\). Its coefficient ideal is \((a)\) with \(a\bar a=p\), by the classical Jacobi sum identity. Fix a dyadic \(m\mid n\), put \(e=n/m\), and choose at most \(b_0\) distinct inverse pairs of primitive \(2m\)-th roots. Above each pair are \(e\) inverse pairs of top roots. In each of these pairs independently keep the consecutive check or replace it by its inverse. All other checks stay in place. Every resulting ideal \(J\) is the integer lift of a Euclidean self-dual negacyclic code of rate one half. [Jacobi identity, normalization and check convention](JACOBI_HALF_SYNDROME_SVP.md) · [Fourier proof of self-duality](HALF_RATE_CONJUGATE_SWITCHES.md)

**Theorem.** Fix \(L,b_0\) and \(\eta>0\). For \(m\ge(2+\eta)b_0\log_2 p\), the Gram and scalar action suffice to find the squared minimum in the input metric and every vector attaining it, in bounded-error quantum \(n^{O_{L,b_0,\eta}(\log n)}\operatorname{poly}(S)\) time. The input can have an unknown positive rational scale and an arbitrary integral basis. For explicitly supplied checks, deterministic classical \(n^{O(\log n)}\operatorname{poly}(S)\) time suffices for **every** \(m\ge c\log n\) with fixed \(c>0\). In either case the same time bound lists all codewords through any fixed multiple of \(p\log n\) in the unscaled coefficient metric. For \(m\ge n^\epsilon\) with fixed \(\epsilon>0\), explicit checks already give deterministic polynomial time to find the whole shortest shell. The previous hidden-input result required \(\epsilon>1/3\). [Polynomial public algorithm](HALF_RATE_CONJUGATE_SWITCHES.md)

For hidden checks construct \(F\) by imposing both checks at every ambiguous inverse pair and the designated check everywhere else. Then \(F\subseteq J\) and \(F^{-1}J=B^{-1}\), where \(B\) consists of the omitted primes at the ambiguous pairs. Consequently \(NB=p^s\), with \(s\le b_0 n/m\). In the stated range,
\[
                  (NB)^{2/n}\le 2^{2/(2+\eta)}<2.
\]
The reference-ideal lemma now recovers the chart. Test each candidate by computing which roots annihilate its coefficient ideal, enforcing the designated checks and allowed choices, and comparing the product of the resulting primes to the actual ideal by Hermite form. If unspecified, try the degree, prime, primitive root and at most \(b_0\) lower pairs. Their numerical search costs \(n^{O_{L,b_0}(1)}\). Every accepted chart gives a correct answer in the written basis.

In a recovered or public chart put \(U=J/(a)\). All its valuations have absolute value at most one and occur above the selected lower pairs. Choose a dyadic \(h\le m\) with \(h=\Theta(\log n)\), for example the largest dyadic integer up to \(\min(m,\lceil\log_2 n\rceil)\). Contract the lower roots to degree \(h\) by raising them to the \(m/h\)-th power. Let \(D\) be the product of the distinct primes at the contracted roots and their inverses. There are at most \(2b_0\), so \(ND\le p^{2b_0}=\exp(O_{L,b_0,c}(h))\). Splitting is unramified and \(D R\subseteq U\subseteq D^{-1} R\). Apply the occupied-block enumeration with \(C=D\), then multiply by \(a\) and reverse the chart isometry. This also proves the ball-listing assertion. In the explicit case, if the affected lower pairs were not supplied, compare checks to the designated half and group their changes under each trial contraction.

For one lower pair take \(m\) to be the least power of two at least \(8\log_2 p\). For all large \(n\) this divides \(n\), and \(e=n/m=\Theta_L(n/\log n)\). There are \(2^e\) choices. Distinct choices give nonidentical unitary ideal quotients of denominator norm at most \(p^e\). If such a quotient were principal, Weber's positive-unit theorem permits a generator \(z\) with \(z\bar z=1\). The odd-denominator bound forces \(z\) to be a root of unity since \(p^e\le2^{n/8}<1.23^n\). Thus the choices have distinct marked ideal classes. Moreover every nonempty choice gives an indecomposable ordinary Euclidean lattice. The top involution takes the allowed switch sign to its opposite at the paired index, so it changes every nonempty pattern. A decomposition would supply a semilinear isometry and hence a unitary generator for the quotient by its involute. Its denominator norm is at most \(p^{2e}\le2^{n/4}<1.23^n\), again a contradiction. The empty choice is a scaled cube. This proves \(2^{\Theta(n/\log n)}\) distinguishable cases at each such split prime; the statement about ordinary isometry is indecomposability. [Semilinear argument and class distinction](HALF_RATE_CONJUGATE_SWITCHES.md) · [Odd-denominator bound](DENOMINATOR_SHELL_REFINEMENT.md)

The minimum returned for an input Gram matrix is in **its own metric**, with vectors in its written basis. In the half-rate family \(g_{\rm in}=(\det G)^{1/n}\) is the squared scale times \(p\). Thus the normalized squared minimum is \(\mu_{\rm in}/g_{\rm in}\), and the cutoff \(Dp\log n\) in coefficient units corresponds to \(Dg_{\rm in}\log n\) in the input. If both \(p\) and the scale are unspecified, the raw coefficient minimum need not be identifiable.

## Arbitrary locations for positive and negative factors

Suppose the hidden input is similar to \(A B^{-1}\) with \(A,B\) integral and coprime. Fix \(D_0\) and \(k\ge1\) satisfying
\[
        NA\le D_0<\binom nk,\qquad 8k\log_2 NB<n .
\]
A bounded-error quantum algorithm costing \(D_0^{O(1)}n^{O(\log n+k)}\operatorname{poly}(S)\) finds every shortest vector, with unknown scale allowed. In particular \(D_0=\exp(O(\log^2 n))\), \(k=O(\log n)\) allow \(\log NB\) of order \(n/\log n\), with arbitrary prime locations. This strengthens the allowable denominator size compared with enumerating both small indices. [Earlier two-index result and ideal count](manuscript/src/dyadic-decoding/hidden-window.tex) · [Sharp denominator bound](SHARP_DENOMINATOR_ENERGY_GAP.md)

Enumerate ideals \(A_0\) of norm at most \(D_0\) and use each as \(F\) in the chart lemma. There are \(O(D_0^2)\) possibilities. The Euler factor at two in \(\zeta_K(2)\) is bounded, every odd prime ideal has norm at least \(2n+1\) since its residue field contains a primitive \(2n\)-th root, and at most \(n\) prime ideals have any given norm. Thus \(\log\zeta_K(2)=O(1+n\sum_{j\ge2n+1}j^{-2})=O(1)\). Sieve rational primes up to the budget, factor the defining polynomial modulo each in time polynomial in its characteristic and in \(n\), and multiply prime ideals in sorted order up to the norm budget. This costs \(\operatorname{poly}(n,D_0)\). For the true guess \((NB)^{2/n}<2^{1/(4k)}<6/5\). In each chart compute its reduced numerator \(U\cap R\) and denominator \(U^{-1}\cap R\), and check the two inequalities by integer arithmetic.

Two distinct weight-\(k\) binary words agree modulo the numerator, giving a nonzero integral word through squared length \(2k\) in coefficient units. The denominator theorem implies every word in the input through this cap is integral, hence belongs to the numerator. Enumerate the integral ball through \(2k\), test membership and transport the minimum shell back. The proof accounts for every candidate and requires no prime factorization of the denominator.

## Exact checks on hidden inputs

The finite replay takes a scrambled Gram matrix, scalar action and reference ideal. It recovers the scale and candidate charts. It uses exact rational ellipsoid enumeration for the prescribed-norm step; a separate enumeration in the original basis checks the minimum and number of ties.

| Degree | Prime | Ambiguous pairs | Recovered scale | Compatible check sets | Squared minimum in hidden metric | Shortest vectors |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 97 | 1 | \(7/5\) | 2 | \(679/5\) | 32 |
| 32 | 193 | 2 | \(11/7\) | 1 | \(6369/7\) | 1,024 |

The planted model occurs in both lists. In degree 16 the second model gives the same intrinsic answer. At degree 4,096, \(p=40961\) and \(m=128\), the counting theorem covers \(2^{32}\) distinct marked classes. That figure is a theorem count. The earlier public numerical replay at the same degree used \(m=512\) and checked all \(2^8\) models there. [Hidden-input replay](../code/experiments/hidden_envelope_chart.gp) · [Public calculation](HALF_RATE_CONJUGATE_SWITCHES.md) · [Independent audit](HIDDEN_FIBER_ACQUISITION_AUDIT.md)
