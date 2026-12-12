# When the two conjugation eigenspaces contain a shortest vector

Let \(n\ge2\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), \(F=K^+\), \(R=O_K\), \(S=O_F\), and let \(c\) denote complex conjugation. Take a conjugation-stable fractional \(R\)-ideal \(I\) with squared norm \(q(x)=\operatorname{Tr}_{K/\mathbb Q}(\alpha x\bar x)/n\), \(\alpha\in F\) totally positive. In particular \(I=R\) accepts every invariant scalar metric on the free coefficient module. A scalar orbit means the \(2n\) root-of-unity multiples of a nonzero word. It is conjugation-stable exactly when \(x/\bar x\) is a root of unity.

Let \(C_0,C_1\) be the squared minima of \(I\cap\operatorname{Fix}(c)\) and \(I\cap\operatorname{Fix}(\zeta c)\), and put \(C=\min(C_0,C_1)\). All \(\zeta^j c\) with the same parity of \(j\) are conjugate by an integral root rotation, so \(C\) is the minimum over **all** root-twisted real eigenspaces. The spaces have ordinary dimension \(n/2\) and their integral bases are exact integer kernels. For the free ideal, any \(K\)-antilinear involutive isometry preserving \(R\) has form \(u c\) where \(u\) is an integral unit with \(u\bar u=1\), hence is a root by Kronecker. Changing the free generator by any unit also changes the transported conjugation by just such a root.

**Sharp degree threshold.** For every scalar metric in degrees \(2,4,8\), every shortest orbit is conjugation-stable and \(\mu(I)=C\). In every dyadic degree \(n\ge16\), some integral scalar metric on \(R\) has \(\mu=97\) and \(C=98\).

### The norm bound and equality at 97

The squared determinant root is \(g=N_{K/\mathbb Q}(\alpha)^{1/n}N(I)^{2/n}\) in the coefficient presentation. For a shortest \(x\), put \(D=(x)I^{-1}\), an integral ideal. AM–GM and the ordinary Hermite bound give
\[
           g(ND)^{2/n}\le\mu(I)\le\gamma_n g,\qquad
           ND\le\gamma_n^{\,n/2}.
\]
If \(D=\bar D\) then \((x)=(\bar x)\), so \(x/\bar x\) is an integral unit of modulus one at every place, hence a root. Every odd prime ideal of \(R\) has absolute norm \(1\bmod 2n\), because the reduction of \(\zeta\) retains its full order (in particular its \(n\)-th power is \(-1\)). The unique dyadic prime is fixed by conjugation. Thus when \(n=8\), \(\gamma_8=2\) gives \(ND\le16\), strictly below even the first possible odd norm. The bounds \(\gamma_4=\sqrt2,\ \gamma_2=2/\sqrt3\) give the same conclusion in the smaller degrees. The earlier phase-isolation result uses the same Hermite index estimate. [Intrinsic index and degree-eight isolation](research-audits/original-target-2026-12-05/continuation/PHASE_DESCENT_AND_INTRINSIC_INDEX.md) · [Exact Hermite constants](https://www.kurims.kyoto-u.ac.jp/~kyodo/kokyuroku/contents/pdf/1200-7.pdf#page=1)

More generally let \(P_*(n)\) be the least norm of a prime ideal moved by conjugation. Any feasible upper bound \(U\) with \((U/g)^{n/2}<P_*(n)\) certifies that every minimizer has real phase up to a root. For certifying the **value** \(C\) it suffices to exclude all attainable positive grades below \(C\) that satisfy \(gP_*(n)^{2/n}\le q<C\). Spacing of grades is available from a rational Gram. The inexpensive lower bound \(P_*(n)\ge2n+1\) also suffices whenever it passes. Pricing this reduction takes two ordinary dimension-\(n/2\) exact real-ideal SVPs plus polynomial bit work. This is quasipolynomial only when the child algorithms have that bound, or when the child dimensions are suitably bounded. Testing whether a unit attains the minimum is a different question. Cyclotomic unit reducibility already fails for conductors divisible by 16. [Porter, Ling, Sarti and Leibak, Theorem 1.4](https://jtnb.centre-mersenne.org/articles/10.5802/jtnb.1327/)

For the equality control take \(n=16,\ f=1-\zeta+\zeta^6\) and the integral totally positive scalar
\[
                               \alpha=\frac{97}{f\bar f}.
\]
The elements \(f,\bar f\) generate distinct primes of norm 97. The exact 97-coset certificate for \(\bar f^{-1}R\) in the coefficient norm gives squared minimum one, attained precisely by root multiples of \(1\) and \(f/\bar f\). Indeed each of the 96 nonintegral cosets has a unique coefficient-centered representative; 32 of these have squared length one and all others exceed it. The integral coset contributes exactly the 32 roots. Multiplication by \(\bar f\) gives \(\mu=97\) with precisely the two root orbits of \(f,\bar f\), exchanged by conjugation. Moreover \(q(1-\zeta^5)=98\) and \((1-\zeta^5)/\overline{(1-\zeta^5)}=-\zeta^5\). Integrality therefore gives \(C=98\). Direct exact enumeration finds \(C_0=116,C_1=98\). Here \(g=97^{7/8}\) and \((\mu/g)^8=97=P_*(16)\): the smaller integers \(>1\) congruent to one modulo 32 are 33 and 65, neither a prime power. The strict determinant threshold is attained by a counterexample at equality. [97-coset certificate](../code/research-audits/original-target-2026-12-05/continuation/phase_twins_free.gp) · [Exact full and two-child checks](../code/experiments/real_orbit_threshold.gp)

For \(n=16e\) embed this scalar by the standard degree-16 subfield. In the decomposition \(R=\bigoplus_{j<e}\zeta^j R_{16}\), the summands are orthogonal isometric copies because relative trace kills the cross powers. Every minimum occupies one block and is a root multiple of \(f\) or \(\bar f\). Its phase cannot become a root in the extension: an element of the base field which is a root of unity upstairs was already one in the base field. The displayed twisted-real word of cost 98 still exists; integrality again gives \(C=98\). A separate bounded-width example even makes the phase generate the full field up to every root, whereas the present example is chosen to identify the first failing conductor and the exact prime-bound equality. [Full-degree phases](FULL_DEGREE_PHASE_PAIR.md)

### What averaging and orthogonal splitting guarantee

In all degrees \(n\ge4\), the two real minima satisfy
\[
                         \mu\ \le C\le 2(1-1/\sqrt n)\mu .
\]
If any minimum has conjugation-stable orbit, \(C=\mu\) immediately. Otherwise, for each \(0\le j<n\), the two words \(x\pm\zeta^j\bar x\) are nonzero and integral in \(I\); they are fixed by \(\pm\zeta^jc\), respectively. Let \(r_j\) denote the coefficient of \(\zeta^j\) in \(\alpha x^2\). Their two energies are \(2\mu\pm2r_j\) since \(r_j=\operatorname{Tr}(\alpha x^2\zeta^{-j})/n\) is the scalar product of \(x\) and \(\zeta^j\bar x\). Parseval and the mean-square inequality give
\[
          \sum_{j=0}^{n-1}r_j^2=
          \frac1n\sum_\sigma(\sigma\alpha\,|\sigma x|^2)^2
          \ge\mu^2 .
\]
One sign and twist therefore achieve the bound. Together with the attainable grades this gives a second exact-value certificate whenever the resulting interval from \(C/[2(1-1/\sqrt n)]\) to \(C\) contains just one grade. In general the two-child values only give bounds.

Allowing arbitrary rational phases does not make the orthogonal glue small. Put \(d=n/2\), choose \(v\in K^\times\) and write \(A=I\cap vF=vJ\) for a fractional \(S\)-ideal \(J\). All orthogonal pairs of \(F\)-lines in the scalar metric have form \(vF,ivF\), where \(i=\zeta^{n/2}\): their orthogonality is equivalent by trace nondegeneracy over \(F\) to the ratio being purely imaginary. Thus the second integral line is \(iA\), and exactly
\[
             [I:A\oplus iA]=[I:AR]\,[AR:A\oplus iA]
                      =2^{\,d-1}[I:AR]\ \ge 2^{\,d-1}.              \tag{1}
\]
For the second factor cancel \(v\) and localize the invertible \(S\)-ideal \(J\) to see it equals \([R:S+iS]\). In the integral relative basis \(1,\zeta\), the coefficient of \(\zeta\) in \(i\) is \(2i/(\zeta-\bar\zeta)\in S\). Its absolute \(F\)-norm is \(2^{d-1}\) because \(|N_K(\zeta-\bar\zeta)|=4\) for \(n\ge4\). For \(n=2\) the index is one directly. Hence exhaustive pricing of all gluing classes incurs the displayed factor even for the optimally chosen phase of a free module. Algorithms that price only short projected legs have a different cost; the index alone provides no lower bound on their number. [Base change and the real-order index](PROJECTIVE_DYADIC_WINDOWS.md) · [Exact pricing using short projected legs](RAMIFIED_FLAG_CERTIFICATES.md)
