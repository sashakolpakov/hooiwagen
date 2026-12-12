# A prescribed conductor response can encode exact closest vector

Put \(S=\mathbb Z[\eta]\), \(R=S\oplus\zeta S\), \(\zeta^2=\eta\), with \(m=[\mathbb Q(\eta):\mathbb Q]\ge2\) a power of two. Use Euclidean length in the dyadic power bases. On a principal rank-one parent \(L=(u+\zeta)R\), let \(E=u^2-\eta\) and \(H(s)=\operatorname{dist}(s,ES)^2\). Given \(u,s\in S\) and an integer squared threshold, deciding whether

\[
                         H(s)+H(us)
\]

is at most that threshold is NP-complete. This holds on a family where the displayed generator \(u+\zeta\) is already a shortest vector of \(L\). Thus the task of finding a useful direction at the parent minimum can require substantially less information than an algorithm for every prescribed response.

## The actual fiber

Multiplication by \(u+\zeta\) sends \(c+\zeta d\) to \((a,b)=(uc+\eta d,c+ud)\). Therefore

\[
 (a,b)\in L\quad\Longleftrightarrow\quad ub-a\in ES.
\]

Indeed \(ub-a=Ed\), and one recovers \(c=b-ud\). The child projection is \(S\), its shortening is \(ES\), and its scalar action on the boundary is multiplication by \(u\), whose square is the unit \(\eta\) modulo \(E\). Prescribing \([b]=[s]\) leaves two independent coordinates \(b\in s+ES\) and \(a\in us+ES\). The coefficient split is orthogonal, so its squared optimum is exactly the displayed sum. A YES certificate consists of two coefficient vectors of combined energy below or equal to the threshold. Their bit lengths are polynomial, and the two ideal memberships are exact linear systems.

## Reduction with an integral decision gap

Take an instance \((gS,T,\Delta)\) of coefficient principal-ideal CVP with \(0\ne g\in S\) and \(T\in S\). Liu, Feng and Pan give a polynomial-time reduction for which the squared distance is \(\Delta\) on YES and at least \(\Delta+4\) on NO. [Liu–Feng–Pan, Theorems 3.5–3.6](https://arxiv.org/html/2608.23828v2#S3.SS2)

Use \(\|\cdot\|_c\) for coefficient length and \(\|v\|_{\rm op}\) for the norm of multiplication by \(v\). The normalized negacyclic Fourier transform gives \(\|v\|_{\rm op}=\max_\sigma|\sigma v|\le\|v\|_1\). Take an integer

\[
 K=\left\lceil 2+m+\|g\|_1+\|g^{-1}\|_1+\|T\|_1\right\rceil,\qquad M=1024K^6.
\]

Compute \(g^{-1}\) in the rational power basis. In the real algebra \(S\otimes\mathbb R\), take a square root \(b\) of \(g\) by choosing roots on one embedding in each conjugate pair and conjugating on its partner. Invert the Fourier transform and round the real coefficients of \(Mb\) to obtain \(u\in S\) with \(\|u-Mb\|_{\rm op}\le2m\). It suffices to approximate each real coefficient before rounding to absolute error \(1/4\). Roots, transforms and error bounds use polynomial bit precision. In particular \(|\sigma g|\ge1/K\); the complex roots can be approximated as an unordered pair with separation at least \(2/\sqrt K\), and either choice on the first embedding works. All subsequent calculations use exact rational arithmetic.

Define

\[
 h=\operatorname{round}_{\rm coeff}(M^2u^{-1}T),\qquad s=uh,\qquad E=u^2-\eta.
\]

We show that

\[
 \left|\frac{H(s)+H(us)}{M^4}-\operatorname{dist}(T,gS)^2\right|<\frac14. \tag{1}
\]

Indeed \(1/\sqrt K\le |\sigma b|\le\sqrt K\), so \(\|u\|_{\rm op}\le2MK\), \(\|u^{-1}\|_{\rm op}\le2K/M\). For the multiplication map \(A=(E/M^2)g^{-1}\), expanding \(u=Mb+(u-Mb)\) gives

\[
 \delta=\|A-1\|_{\rm op}\le 10K^3/M<1/2,\qquad
 \|s/M^2-T\|_c\le2K^2/M.
\]

The second inequality uses coefficient rounding error at most \(\sqrt m/2\le K\). Write \(d=\operatorname{dist}(T,gS)\le K\) and \(d'=\operatorname{dist}(s/M^2,(E/M^2)S)\). The distance from \(AT\) to \(A(gS)\) lies between \((1-\delta)d\) and \((1+\delta)d\). The distance function is 1-Lipschitz in its target, whence

\[
 |d'-d|\le 2K\delta+2K^2/M\le22K^4/M,\qquad
 |(d')^2-d^2|\le66K^5/M .
\]

The first term of the normalized response is \((d')^2\). For the second, \(us=Eh+\eta h\), so

\[
 0\le H(us)/M^4\le \|h\|_c^2/M^4\le9K^4/M^2.
\]

The two error bounds give (1). The integral threshold \(M^4(\Delta+2)\) separates YES from NO. Inverting rational multiplication matrices, specifying \(u,h,s\), and constructing the parent multiplication basis all have polynomial bit cost. The numerical value of \(M\) enters the construction through its bit length.

## Where the hard labels occur

In the cited hard family, \(g=2h_0(\eta^2)+2P_0\eta\), with \(\|h_0\|_1=W\) and \(P_0>9W\). Thus the largest embedding magnitude of \(g\) divided by the smallest is at most \(5/4\). Put \(l=\min_\sigma|\sigma b|\). Across all embeddings of the parent, the magnitudes of \(u+\zeta\) lie in

\[
 [\,Ml-(2m+1),\quad Ml\sqrt{5/4}+(2m+1)\,].
\]

Since \(l\ge1/\sqrt K\), the choice of \(M\) makes \((2m+1)/(Ml)\le1/100\). The square of the ratio of the interval endpoints (larger over smaller) is strictly less than two. Every signed monomial multiplier preserves the generator length. Every other nonzero integral coefficient multiplier has squared length at least two, hence produces a strictly longer vector by the singular-value bounds. The shortest vectors are precisely the \(4m\) signed monomial multiples of \(u+\zeta\). [Hard-family parameters, §3.2](https://arxiv.org/html/2608.23828v2#S3.SS2)

The parent has squared minimum at most \(1+\|u\|_c^2\le1+4M^2K^2\). The encoded squared threshold is at least \(2M^4\). A solver may discard that high-energy region when searching for the parent minimum. In particular the reduction establishes no hardness under the primitive promise that the kernel minimum exceed the search threshold.

**A useful range for prescribed labels.** For a given coefficient edge with shortening \(C\), choose a constant \(\gamma>1\). If \(\sqrt B\le\operatorname{nd}_{\min}(C)/\gamma\), run the released module list decoder at both residue representatives and verify the squared distances exactly. Each list covers every representative that could occur in a pair of energy at most \(B\). Combining the two least verified component costs decides the prescribed pair at this threshold, with squared energy zero allowed for the zero label. For nonzero SVP on the zero label use the least nonzero component separately. At fixed rank the two calls take quasipolynomial time with polynomial dependence on input bit length. What remains is to find a globally useful label or direction in the regimes where their number is large. [Released list-decoding theorem](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L414) · [Direction search](CONDUCTOR_DIRECTIONS.md)

The Lean file checks the conductor congruence, prescribed fiber parametrization and the shortest-orbit criterion. The polynomial-time hardness reduction and its approximation estimates are proved above. [Lean statements](../formalization/ConductorResponse.lean)
