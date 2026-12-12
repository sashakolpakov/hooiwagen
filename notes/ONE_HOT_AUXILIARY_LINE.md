# Exact search on an auxiliary line at an arbitrarily high Fourier peak

A two-track lattice can have a short line different from the kernel of its large Fourier penalty. One small-degree shortest-vector call finds such a line when the determinant of its quotient separates it from competitors. The physical Gram suffices for the test. In the family below the winning residuals in the original row are nonzero, and the original projected ball already contains exponentially many distinct integral values at the winning residual's own cost. [One-place reduction](ONE_HOT_FOURIER_PLACE.md) · [Exact replay](../code/experiments/one_hot_auxiliary_line.gp)

## Recovering and pricing the line

Let \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), and let a full marked module \(L\subseteq R^2\) be supplied in coefficient coordinates. The positive invariant rational metric \(q\) dominates the squared coefficient norm \(q_0\). This includes \(H=1+w a^*a\). Fix a standard subfield \(E\) of degree \(d\), write \(O=R\cap E\) and \(t=n/d\). The \(t\) summands of \(R=\bigoplus_{j<t}\zeta^j O\) are coefficient-orthogonal.

1. Find a shortest nonzero \(v\) in \(L\cap E^2\) for the restricted physical metric. Put \(U=q(v)\), \(C=Kv\), \(M=C\cap L\), and \(M_0=(Ev)\cap O^2\). Compute \(B=\min_{0\ne x\in M_0}q_0(x)\). The two shortest-vector calls have ordinary dimensions \(2d\) and \(d\).
2. With Grams taken in integral bases of \(L\) and \(M\), test
   \[
                       U^n\det G_M<\det G_L.                         \tag{1}
   \]
   On success every original word through \(U\) lies in \(M\). The squared determinant root of the metric quotient \(L/M\) is \((\det G_L/\det G_M)^{1/n}\), by primitivity and orthogonal projection. Each nonzero quotient word has \(n\) independent scalar rotations of the same length. Hadamard's inequality on their integer span bounds its squared length below by this determinant root.
3. Put \(k=\min(t,\lfloor U/B\rfloor)\). For a word in \(M\), every occupied coefficient block lies in \(M_0\), because the equation of \(C\) is over \(E\). It contributes at least \(B\) to the squared coefficient norm. For each set of at most \(k\) occupied blocks intersect its coordinate space with \(M\) and solve exact physical SVP there. Retain the smallest grade and its complete signed shell across the nonzero restrictions. Every restriction has ordinary dimension at most \(kd\).

This costs \(2^{O(d+kd)}(1+t)^{O(k)}\operatorname{poly}(\beta)\) bits of work, with \(\beta\) the input length. With \(k=1\), scalar rotations identify the single-block restrictions and one lower-field shell suffices. Exact SVP and CVP in dimension \(j\) cost \(2^{O(j)}\operatorname{poly}(\beta)\). For a complete first shell one may also price all residues modulo twice the restriction lattice. Each residue containing a shortest word contains only its two orientations on that shell, by the parallelogram identity. All intersections and determinants use exact rational linear algebra. The Voronoi algorithms work with the Gram, or a rational rectangular realization obtained by LDL and the binary expansions of the positive rational pivots. [Micciancio–Voulgaris](https://cseweb.ucsd.edu/~daniele/papers/Voronoi.pdf)

The success condition is input-generated. If some \(E\)-defined line contains a pure \(E\)-word of cost \(U_*\) below its own quotient bound, the step-one optimizer has cost at most \(U_*\) and lies on that same line. Polynomially many relative signed track rotations and all small standard subfields can also be tried. For a failed test the algorithm makes no assertion about the winning line. The general [exact subfield row algorithm](ONE_PLACE_SUBFIELD_SVP.md) concerns a finite modular check. Here the auxiliary equation can differ from the specified archimedean row, and the block test prices the resulting original metric even when its restriction mixes the blocks.

There is an exact boundary on the deterministic two-track reduction of an arbitrary rank-one input. There the entire first shell lies on the graph \(y=(A+e)x\). If a trial satisfies (1), its line contains that shell, so it must be the same graph. A nonzero pure \(E\)-pair can lie on the graph only if \(A+e\in E\), with the corresponding rotated slope in a rotated trial. A full-degree membership multiplier can therefore keep every small-subfield trial from passing. [Two-track reduction](ONE_HOT_FOURIER_PLACE.md#deterministic-reduction-on-two-tracks-per-source-lane-for-exact-search)

This occurs for **every** degree-one split prime \(P=(p,\zeta-\omega)\) used as the coefficient source. For any valid scalar membership multiplier \(e\), one has \(pe\in R\) since \(p\in P\). In the split algebra \(R/pR\), multiplication by \(pe\) has kernel precisely \(P/pR\). Its only nonzero component is therefore at \(\omega\), so its coefficients are a nonzero scalar times \((1,\omega^{-1},\ldots,\omega^{-(n-1)})\bmod p\). Every coefficient of \(A+e\) remains nonzero after centering \(e\), and signed cyclic shifts retain this full support. Every proper standard subfield has power coefficients only at multiples of \(n/d>1\). Inverting the slope after interchanging tracks gives the same exclusion, since a nonzero subfield element has its inverse in that subfield. Thus all proper standard subfield trials fail (1) on this normal form, even though the auxiliary-line method succeeds on the high-peak families below.

## A nonzero residual with exponentially many cheaper image values

Take \(n\ge4\), \(m\ge2\), precision \(b\ge0\), and put \(S=1+m^2\), \(l=16/n^2\),
\[
 A=b+5+n\lceil\log_2(S+1)\rceil,\quad
 \delta=2-\zeta-\zeta^{-1},\quad \epsilon=\delta^A,\quad
 c=2^{-b-4}l^{2A}/S,\quad v=(4+\zeta+\zeta^{-1})/4.
\]
Use the integral row \(a=(m+\epsilon,-1)\) and the totally positive weight \(w=cv/\epsilon^2\). The spectrum outside the pair \(\zeta\mapsto e^{\pm\pi i/n}\) lies in \([1,1+2^{-b}]\). Indeed \(1/2\le v_\sigma\le3/2\). At the hot pair \(4/n^2\le\delta_0<10/n^2\); at every cold place \(\delta_\sigma\ge36/n^2\ge l\), using the sine bounds at the first and third harmonics. Write \(D_\sigma=1+(m+\epsilon_\sigma)^2\). On cold places \(w_\sigma D_\sigma\le3c(1+S/\epsilon_\sigma^2)<2^{-b}\). On the hot pair \(D_0\ge S\), hence \(w_0 D_0\ge 2^{-b-5}(8/5)^{2A}>(S+1)^n\).

On \(C=K(1,m)\), the physical scalar weight is exactly \(S+cv\). Its minimum is \(U=S+c\), attained by the \(2n\) signed rotations of \((1,m)\), since all other coefficient multipliers have squared norm at least two. Let \(\Delta=\mathrm{gm}_\sigma(1+w_\sigma D_\sigma)\), the ordinary Gram determinant to the power \(1/n\). The hot-pair lower bound gives \(\Delta>(S+1)^2\). On \(C\) the squared determinant root is \(\mathrm{gm}(S+cv)<S+1\), so (1) holds strictly. The algorithm therefore recovers \((1,m)\) by exact two-dimensional Gauss reduction on the constant pairs, and proves that the displayed shell is complete. No coefficient search to the numerical cap \(S\) is required.

For the **original** row, write \(z=(m+\epsilon)x-y\). Its image is all of \(R\), with quotient weight \(h=w+1/D\), by minimizing over the real fiber at each embedding. The winning residuals are the signed rotations of \(\epsilon\). Their relative ideal index in the image is \(4^A\) since \(N_K(1-\zeta)=2\) and \(\delta=(1-\zeta)(1-\bar\zeta)\). Their quotient cost satisfies \(q_h(\epsilon)\ge1/6\): at least half the embeddings have \(\delta\ge2\), where \(\epsilon\ge2^A\ge2m\) and \(\epsilon^2/D\ge1/3\).

The same half of the embeddings gives \(\mathrm{gm}(D)\ge2^A\). The hot upper bound \(1+w_0D_0\le2^{4A}\) follows from \(l/\delta_0\le4\), \(\epsilon_0<1\) and \(D_0\le3S\). Consequently \(\Delta\le2^{1+8A/n}\). For \(n\ge16\) the squared determinant root of the genuine image is
\[
                 g_h=\Delta/\mathrm{gm}(D)\le2^{1-A/2}.
\]
Minkowski's cube bound gives a nonzero image word of squared cost at most \(n g_h\). At least \(\lfloor\sqrt{q_h(\epsilon)/(n g_h)}\rfloor\) distinct positive multiples fit the optimal residual's projected cost. With \(m=2^n\) this is \(2^{\Omega(n^2)}\), while input height and running time stay polynomial in \(n\). This lower bound applies to enumerating the whole original image ellipsoid. Every value counted really is an integral row image, though its cheapest **integral physical lift** can cost more than the winning cap.

## Lower-field ideals with large primal and dual minima

The same separation permits a difficult ideal on the recovered line. Let \(I\subset O\) be any supplied integral ideal, \(d\le n/2\), and compute a membership multiplier \(e\in E\) with \(I=\{x\in O:ex\in O\}\). Center its power-basis coefficients modulo integers; then \(|\sigma e|\le d/2\). Choose \(m\ge16(d+1)\), any integral basis energy \(V\ge\mu_0(I)\), and use \(F=m+e\), \(S=1+m^2\),
\[
 A=b+10+n\lceil\log_2(32SV)\rceil,\qquad c=2^{-b-6}l^{2A}/S.
\]
With \(\epsilon,v\) as above take the row \((F+\epsilon,-1)\) and the weight \(cv/\epsilon^2\). Clear the row by a rational integer denominator and divide the weight by its square to obtain the same physical Gram with integral row. The auxiliary line \(y=Fx\) contains exactly the coefficients \(x\in IR\); on it the weight is \(s_C=1+F\bar F+cv\). [Membership multiplier](DYADIC_GRAPH_LIFT.md)

Here are bounds for the certificate. Set \(b_-=1+(m-d/2)^2\) and \(b_+=1+(m+d/2)^2+2c\). The coefficient block minimum \(B\) is at least \(b_-\mu_0(I)\), and a pure winning-block candidate costs at most \(b_+\mu_0(I)<2B\). The squared determinant root on the line is \(\mathrm{gm}(s_C)N_E(I)^{2/d}\le b_+V\), by the algebraic norm lower bound for nonzero elements of \(I\). At the hot place \(1+|F+\epsilon|^2\ge S/4\), and \(v\ge1/2\), so the update exceeds \(2^{A-b-9}>(32SV)^n\). The resulting \(\Delta>(32SV)^2\) dominates the product of these two line bounds. At cold embeddings \(1+|F+\epsilon|^2\le5S+2\epsilon^2\) preserves the claimed \(2^{-b}\) limit. Therefore (1) and \(k=1\) hold; the entire search costs \(2^{O(d)}\operatorname{poly}(\beta)\).

Before denominator clearing the true row image is \(I^{-1}R\), since \((1,e)^{-1}=I\). A winner on the line \((x,Fx)\) has residual \(\epsilon x\) of relative ideal index at least \(4^A N_K(IR)^2\). Its quotient cost is at least \(1/6\): \(x\) occupies one \(E\)-block, so the embeddings with \(\delta\ge2\) carry exactly half the squared coefficient norm of \(x\), as paired by \(\zeta\mapsto-\zeta\). On that half \(\epsilon^2/(1+|F+\epsilon|^2)\ge1/3\). The true image determinant root has the additional factor \(N_E(I)^{-2/d}\le1\) compared to \(\Delta/\mathrm{gm}(1+|F+\epsilon|^2)\). The same estimates as above give \(2^{O(1)-A/2}\) for \(n\ge16\), using \(|F|\le m+d/2\) and \(\epsilon\ge2^A\) on half the embeddings. All powers and rational comparisons take polynomial bit length in the data and \(b\).

As \(m/d\) increases, the line metric is uniformly within a factor \(1+O(d/m)\) of \(m^2\) times the coefficient metric on \(IR\). The extension is an orthogonal sum of \(n/d\) base copies before this bounded distortion. Thus its determinant-normalized primal and dual minima remain within that same asymptotic factor of those of \(I\). The line gives the first canonical filtration term: its squared normalized covolume is at most \(U\) by an orbit of the seed, strictly below that of the quotient by (1). Both rank-one pieces are semistable by scalar irreducibility. For the degree-64 ideal \((257,\eta-9)\) the primal ratio tends to \(3/257^{1/32}>2.52\); its known short dual orbit provides another pricing method after a line has been identified. More generally take \(I\) to be an integral rational multiple of a canonical norm-one ideal of squared minimum \(\Omega(d)\). Its physical dual has the same normalized minimum. Such classes exist in growing degrees. With \(d=O(\log n)\), both ratios can grow without bound while this certified search remains polynomial. This distinguishes the criterion from tests requiring a small normalized minimum on either side. [Degree-64 ideal and its dual](DUAL_ORBIT_TRACE_SVP.md) · [Norm-one class minimum](IDEAL_CLASS_MINIMUM.md)

## Exact checks

The solver receives the full physical Gram in two native tracks and the subfield degree to try. It finds a shortest pair in that subfield, computes the integral relation kernel and verifies the quotient determinant and the single-block bound. Both unrestricted full-Gram `qfminim` and a separate exact rational enumeration agree. In the rational-direction fixtures below, each residual count is witnessed by distinct positive multiples of an integral vector whose squared quotient cost the replay recomputes.

| Degree | Recovered pair | Squared minimum | Signed minimizers | Certified positive multiples in the genuine image ball |
|---:|---|---|---:|---:|
| 4 | \((1,8)\) | \(65+1/(65\cdot2^{12})\) | 8 | 19,053,685 |
| 16 | \((1,4)\) | \(17+1/(17\cdot2^{756})\) | 32 | 697,878,686,577,263,316,286,331 |

At degree eight a third fixture uses the degree-four ideal \((1-\eta)O\). The solver recovered the nonrational slope \((193+\eta+\eta^2-\eta^3)/2\) from its restricted physical Gram. The coefficient line minimum is 18,435 and the full physical minimum is \(18435+2/(9217\cdot2^{726})\), attained by 16 signed words with nonzero original residual. The exact full-dimensional ball contains these words and zero.

```sh
gp -q -f -s 512M experiments/one_hot_auxiliary_line.gp
```
