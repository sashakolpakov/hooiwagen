# A real square constraint on a named Hermitian profile ray

Alexander Kolpakov

The exact scalar calculation recovered every shortest word in a scrambled degree-eight unit-deformed cube from either of two named seeds. On the same Gram and the same constant profile guide, two other seeds gave a restricted optimum of 25 and an empty result. The actual squared minimum is one throughout. [PARI/GP replay](../../../../code/research-audits/dyadic-single-row/real-square-profile-ray/check.gp) · [Exact output, including the public matrices](../../../../code/research-audits/dyadic-single-row/real-square-profile-ray/verified.out)

## Calculation

Let \(K=\mathbb Q(\zeta_{2n})\), \(F=K^+\), and take a nonzero seed \(v\) in the marked lattice. In its \(K\)-span, the physical norm has the form \(q(tv)=\operatorname{av}(h_v t\bar t)\); the coefficient of \(\zeta^j\) in \(h_v\) is the written inner product \(\langle v,J^jv\rangle\), for \(0\le j<n\). Fix a totally positive guide \(k\). We search the words whose relative phase \(t/\bar t\) is a root of unity and whose physical profile is in \(\mathbb Q_{>0}k\).

Up to rotations it suffices to put \(t=u s\), \(s\in F\), for \(u=1\) or \(1+\zeta\). Indeed these two choices realize phases 1 and \(\zeta\), and rotating multiplies the phase by \(\zeta^{2j}\). Put \(a=h_vu\bar u/k\). A generator \(\sigma\) of \(\mathrm{Gal}(F/\mathbb Q)\) acts by \(\zeta\mapsto\zeta^5\) on the full field. A nonzero \(s\) qualifies precisely if \(\sigma(s)/s\) is one of the field square roots of \(a/\sigma(a)\). For each root \(y\) compute the kernel of \(\sigma-y\) **on \(F\)** by rational linear algebra. The ratio of any two nonzero solutions for the same root is rational, so each kernel is a rational line or zero. Positivity of \(a\) ensures every qualifying rational scale is positive. When \(n=2\), use the identity automorphism on \(F=\mathbb Q\).

In original lattice basis coordinates, the rational line is obtained from the orbit matrix of \(v\). Divide a nonzero rational direction by its rational content to get its primitive lattice word. This describes **every** integral solution as a nonzero integer multiple of one of the primitive directions, allowing all rotations. Thus re-evaluating finitely many primitive words suffices for the restricted minimum; the search does not enumerate unknown scalar sizes or signs at the real embeddings. Factoring a quadratic over a specified number field admits deterministic polynomial bit cost. The finite implementation uses PARI's field root finder. [A. K. Lenstra, *Factoring polynomials over algebraic number fields*](https://ir.cwi.nl/pub/2541)

For \(n\ge4\), the two phase types cannot both occur. If they did, \(2+\zeta+\bar\zeta\) would be rational times a square in \(F\). This element has valuation one at the unique dyadic prime of \(F\), whereas a rational times a square has even valuation there. In a successful type, the two rational directions differ by \(\sqrt2\) because \(F/\mathbb Q\) is cyclic of even degree, with unique quadratic subfield \(\mathbb Q(\sqrt2)\). If \(x\) and \(z\) are the two corresponding primitive lattice words, choose signs so that \(\sqrt2 x=h z\). Both \(\sqrt2 x\) and \(\sqrt2 z=(2/h)x\) belong to the module, so \(h=1\) or 2. Their squared costs differ by a factor of two. In degree two there is one direction per phase, and \(1+i\) relates the two lines up to a unit rotation on the return step. Every nonempty search therefore has one winning signed rotation orbit.

## Checked inputs

In the degree-eight fixture the physical cost is the coefficient norm of \(U^{-1}x\) with \(U=(1+\sqrt2)^5\), in a fixed unimodular scramble. Its true shortest words are the 16 unit rotations of \(U\). Fixture preparation supplies the written \(G,J,v,k\); the branch solver reads only these data. The scramble and \(U\) are used separately to verify every winning output. The table names the seeds in the preparation chart so the tests can be reproduced.

| Seed | Guide \(k\) | Primitive costs before rotations | Restricted result |
|---|---|---|---|
| \(1\) | \(1\) | 1, 2 | All 16 true minima |
| \(1\) | \(7/9\) | 1, 2 | Same full physical shell |
| \(1+\zeta\) | \(1\) | 1, 2 | All 16 true minima, via odd phase |
| \(3+4i\) | \(1\) | 25, 50 | 16 words at cost 25 |
| \(2+\zeta\) | \(1\) | No directions | Empty |
| \(1\) | \((3+\zeta+\bar\zeta)^2\) | 11, 22 | 16 words at cost 11 |

Four separate scalar inputs exercise all distinct field-root and kernel outcomes here. For \(a=1\) and \(a=5/U^2\), both roots give one-dimensional rational kernels. For \(a=2+\zeta+\bar\zeta\) both roots exist but both kernels are zero. For \(a=5+2(\zeta+\bar\zeta)\) the square-root stage is already empty. In a Gaussian control \(n=2\), both phases occur, with primitive costs one and two.

Run the linked script with PARI/GP and the flags \(-fq\). In the output, optimum 0 denotes the empty set of nonzero solutions. A broader profile-ray method allows arbitrary phases and charges the resulting ideal allocations. [Earlier profile-ray search](../GLOBAL_PROFILE_RAY_SEARCH.md)

## Allowing all scalar factors from an imaginary quadratic subfield

Take \(E=\mathbb Q(i)\), or \(E=\mathbb Q(\sqrt{-2})\) when \(n\ge4\). For the entire subgroup \(E^\times F^\times\), every multiplier has the form \(e s\) with \(N_{E/\mathbb Q}(e)>0\) rational. Therefore \(h_v |e s|^2/k\) is rational exactly when \(h_v s^2/k\) is rational. Compute the at most two real rational directions above using \(a=h_v/k\). For each representative \(s\), saturate the two-dimensional rational space \(E s v\) in the original lattice and run binary quadratic reduction. All its nonzero lattice points have the named profile ray. This computes the exact optimum over this whole subgroup, even when the imaginary quadratic factors have arbitrarily large coordinates.

For a separate check, take the first cost-25 word returned by the frozen script for its \(3+4i\) seed. The inputs to the repair are the original \(G,J\) and this written column
\[
 w=(-4235753542019,\ 1058938385454,\ -211787677172,\ 35297946371,\
 -5042563165,\ 630317757,\ -70049379,\ 7093608)^t .
\]
The two columns \(w,J^4w\) span the required Gaussian plane in degree eight. Saturating it, by an integer kernel of its rational annihilator, gives the restricted Gram
\[
 \begin{pmatrix}48008243513&120239884746\\120239884746&301148903309\end{pmatrix}.
\]
It has determinant one. Exact repricing gives four signed points at cost one in this plane, whose original \(J\)-rotations give all 16 physical minima. This calculation uses no preparation chart when selecting the plane or finding its words. Its result is explained in the preparation chart by \((3+4i)^{-1}=(3-4i)/25\). To repeat the calculation in GP with the published \(G,J,w\), execute the following.

    E = matconcat([w,J^4*w]);
    H0 = matker(E~)~;
    S = matkerint(denominator(H0)*H0);
    H = S~*G*S;
    qfminim(H,,10)

Without a supplied guide, the pure real sector is ordinary exact SVP for the totally real coefficient ideal \(I\cap F\), with the original trace metric; here \(I=\{z\in K:zv\in L\}\). When \(n\ge4\) and \(I=\bar I\), the same equality of minima holds for the larger \(E^\times F^\times\) sector. To see this, absorb a nonzero rational factor into \(s\) and write \(e=a+b\theta\) with \(a,b\) coprime integers and \(\theta=i\) or \(\sqrt{-2}\). Both \(es\) and \(\bar e s\) belong to \(I\). In the Euclidean ring \(\mathbb Z[\theta]\), the gcd of \(e,\bar e\) is a unit or a single dyadic prime element. Indeed an odd common prime would divide both \(2a\) and \(2b\theta\), forcing its rational prime to divide both \(a,b\). The square of the dyadic prime is associated to 2, which does not divide the primitive \(e\). Bézout gives \(s\in I\) in the unit case. In the other case the dyadic prime element is associated in \(R\) to \(\sqrt2\), so \(\sqrt2 s\in I\); also \(N(e)\ge2\). In either case the real line supplies a word of cost at most \(q(esv)\).

This equality can realize any real ideal SVP with a positive trace metric by extending a real ideal \(A\) to \(AR\) and using \(AR\cap F=A\). A seed in \(A\setminus\{0\}\) names the same physical real space. Knowing the guide reduces the search to at most two lattices of dimension two. Without conjugation stability the larger subgroup can strictly improve on the real sector, as the cost-25 repair shows.
