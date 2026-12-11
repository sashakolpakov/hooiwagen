# Chapter 34. Primitive Cubic Sections and a Single Cyclotomic Equation

**Alexander Kolpakov — Advent 2026**

Working chapter, 10 December 2026. The compact construction develops the frozen source *Every marked input as a section of a cubic cyclotomic tensor*, SHA256 720f2739aff2dfd7930501b24f42b134b94cd5125ec4928e8dd0af6f4de02996, linked at its exact research checkpoint in the source record below. The elementary exact construction develops *Exact primitive cubic padding directly from rational LDL*, SHA256 d4c7c284219e55b29b6b6dd968def535f59488e0aed8063ee5d8123aad9692d6. That elementary proof is reproduced in Section 7. The earlier exact six-track-per-source-track theorem is credited separately below.

## 1. The representation and its algorithmic scope

Let \(n\ge2\) be a power of two, and put
\[
 K=\mathbb Q(\zeta),\qquad \zeta^n=-1,\qquad
 R=\mathbb Z[\zeta],\qquad
 q_0(a)=\frac1n\operatorname{Tr}_{K/\mathbb Q}(a\bar a).
 \tag{34.1}
\]
The power basis \(1,\zeta,\ldots,\zeta^{n-1}\) is orthonormal for \(q_0\). Thus \(R^m\), with the sum metric, is an ordinary cubic lattice in dimension \(nm\), or equivalently
\[
                  \mathbb Z^m\otimes
                     (\mathbb Z^2)^{\otimes\log_2 n}.
\]
Multiplication by \(\zeta\) is a signed cyclic shift on each of its \(m\) tracks. A *section* means the full intersection
\[
                   V\cap R^m,\qquad V\subseteq K^m
                   \text{ a written }K\text{-linear space},
 \tag{34.2}
\]
with the inherited metric. A finite-index submodule of this intersection would be a different lattice.

The source is an ordinary lattice \(L\cong\mathbb Z^{nr}\), a positive rational Gram \(G\), and an integral mark \(J\) satisfying
\[
                          J^n=-I,\qquad J^tGJ=G.
 \tag{34.3}
\]
The native rank \(r\) is fixed in the principal cost statement. Let \(\beta\) be the total binary length of the source. The action \(\zeta\mapsto J\) makes \(L\) a torsion-free \(R\)-module of rank \(r\), possibly nonfree.

**Theorem 34.1.** A deterministic classical algorithm, polynomial in the original written input at fixed \(r\), constructs a nonzero row \(h=(h_0,\ldots,h_r)\in R^{r+1}\), an explicit \(R\)-module isomorphism
\[
 F:L\longrightarrow
       \{z\in R^{r+1}:h_0z_0+\cdots+h_rz_r=0\},
 \tag{34.4}
\]
and its original-coordinate inverse. Every shortest nonzero word of the section in (34.4) returns an original shortest word. All fields retain degree \(n\), and all written coefficients and maps have polynomial bit length in the original input.

The compact construction may split ties between original minima. Section 7 gives a deterministic exact scaled isometry, preserving all grades and ties, with polynomially many tracks. The earlier exact \(6r\)-track theorem has the stronger fixed-rank conclusion, using its separate expected-polynomial field-square algorithm.

These representation theorems do not find a shortest word in an arbitrary section. The final sections prove complete algorithms under additional structural or measured conditions on the defining equations. The compact construction itself does not promise those conditions.

## 2. Actual ideals and pseudobases without factoring

We first develop the arithmetic needed to preserve the entire nonfree module. All maps will be retained in the original ordinary coordinates.

### 2.1 A field chart from the mark

Since \(X^n+1\) is irreducible over \(\mathbb Q\), a nonzero vector in a quotient \(K\)-space generates an \(n\)-dimensional rational orbit. Greedily choose original basis vectors whose \(J\)-orbits increase the preceding rational span. After \(r\) choices,
\[
             u_j,Ju_j,\ldots,J^{n-1}u_j,\qquad 1\le j\le r,
 \tag{34.5}
\]
is a rational basis. Inverting this matrix identifies \(L\otimes\mathbb Q\) with \(K^r\), and the original integer lattice becomes a written full fractional \(R\)-submodule \(\Lambda\subset K^r\).

The field chart is not an ideal principalization or a metric normalization. Its inverse is explicit. Powers of \(J\), rank tests, and rational inversion have polynomial bit cost. For example the entry height of \(J^a\) is
\[
              O\bigl(a(\log(nr)+\log(1+\max |J_{ij}|))\bigr).
\]

### 2.2 A deterministic two-generator construction

The ring \(R\) is the full ring of integers of \(K\), hence a Dedekind domain. A fractional ideal is represented by its ordinary rational basis. Its inverse is obtained from
\[
                  \mathfrak a^{-1}
                  =\{x\in K:x\mathfrak a\subseteq R\}.
 \tag{34.6}
\]
In the explicit multiplication representation, these are rational linear conditions with integer-value constraints. Integer normal forms compute the inverse. Ideal sums, products, intersections, equality, norms, and CRT also reduce to written lattice operations.

Here is a factor-free local generator procedure. Given an integral ideal \(C\subseteq R\) and an invertible fractional ideal \(\mathfrak a\), find \(b\in\mathfrak a\) which generates \(\mathfrak a\) locally at every prime dividing \(C\). If \(C=R\), there is no condition. Otherwise let
\[
                           \ell=\lceil\log_2 NC\rceil
\]
and take an ordinary basis \(b_1,\ldots,b_n\) of \(\mathfrak a\). Start with \(\mathfrak h=C\). For each \(i\) form
\[
 D_i=(b_i)\mathfrak a^{-1},\qquad
 \mathfrak h_{\rm bad}=\mathfrak h+D_i^\ell,\qquad
 C_i=\mathfrak h\,\mathfrak h_{\rm bad}^{-1},
 \tag{34.7}
\]
set aside a nontrivial \(C_i\), and continue with \(\mathfrak h_{\rm bad}\).

To verify this separation, fix a prime in the current \(\mathfrak h\), of exponent \(e\). Since its norm is at least two, \(e\le\ell\). If \(b_i\) generates locally, then \(v_{\mathfrak p}(D_i)=0\), and that prime disappears from \(\mathfrak h_{\rm bad}\). Otherwise
\[
                  \min(e,\ell v_{\mathfrak p}(D_i))=e.
\]
Thus its complete primary factor goes to exactly one of \(C_i\) and \(\mathfrak h_{\rm bad}\). These two ideals are coprime. At each prime some \(b_i\) generates, since the ordinary basis also spans \(\mathfrak a\) as an \(R\)-ideal. The procedure ends with \(\mathfrak h=R\).

The nontrivial \(C_i\) are pairwise coprime with product \(C\). Use ideal CRT to obtain \(e_i\in R\) which is one modulo \(C_i\) and zero modulo every other factor, and put
\[
                              b=\sum_i e_i b_i.
 \tag{34.8}
\]
At a prime assigned to \(C_i\), this has the same nonzero class in \(\mathfrak a/\mathfrak p\mathfrak a\) as \(b_i\). It is the desired generator on the specified support.

No prime factorization is used. There are at most \(n\) basis trials, and the exponent in (34.7) is numerical \(O(\log NC)\). The powers and all normal forms have polynomial bit size. Large numerical norms are not enumeration bounds.

Now take a nonzero \(\alpha\in I\) for any invertible fractional ideal \(I\), and set \(C=(\alpha)I^{-1}\). If \(C=R\), take \(\beta=0\). Otherwise use the preceding procedure on \(\mathfrak a=I\). Outside \(C\), \(\alpha\) generates; on its support, \(\beta\) does. Therefore
\[
                              I=\alpha R+\beta R.
 \tag{34.9}
\]

### 2.3 Splitting the original coordinate flag

Keep the field chart (34.5) fixed, and form directly from the original lattice
\[
           L_j=\Lambda\cap\{x_1=\cdots=x_j=0\},
           \qquad 0\le j\le r.
 \tag{34.10}
\]
For \(j<r\), its image in coordinate \(j+1\) is a full fractional ideal \(I_j\). Ordinary image and preimage normal forms give a basis of \(I_j\) with lifts in \(L_j\). Apply (34.9) to obtain generators \(\alpha,\beta\), and acquire their lifts \(u_\alpha,u_\beta\).

Because \(\alpha I_j^{-1}+\beta I_j^{-1}=R\), solve
\[
                    p\alpha+s\beta=1,\qquad p,s\in I_j^{-1}.
 \tag{34.11}
\]
Expanding \(p,s\) in the written inverse-ideal basis makes this an ordinary integer linear solve. Define
\[
                    \iota_j(x)=(px)u_\alpha+(sx)u_\beta
                    \qquad(x\in I_j).
 \tag{34.12}
\]
Its coefficients lie in \(R\); hence it belongs to \(L_j\), and its coordinate \(j+1\) is exactly \(x\). Subtraction gives
\[
                L_j=\iota_j(I_j)\oplus L_{j+1},\qquad
                \Lambda=\bigoplus_{j=0}^{r-1}I_jv_j,
 \tag{34.13}
\]
where \(v_j=p u_\alpha+s u_\beta\). This supplies the actual pseudobasis and its inverse.

The use of the original flag in (34.10) is also the height reset. The kernels, images, lifted generators, and inverse-ideal constraints are computed from the original chart, so their normal-form minors have polynomial original-bit bounds. Equations (34.7)–(34.12) use those bounded inputs. There are \(r\) stages, with a fixed exponent on \(\beta\), rather than an iteration whose height exponent grows with the conductor.

## 3. Recovering the Hermitian metric

Let \(\langle\ ,\ \rangle\) be the rational symmetric pairing from \(G\). Mark invariance implies
\[
                 \langle au,v\rangle=\langle u,\bar a v\rangle
                 \qquad(a\in K).
 \tag{34.14}
\]
It holds first for \(a=\zeta\), by moving the isometry to the other side, and then by rational linearity.

The trace pairing on \(K\) is nondegenerate. Define \(h(u,v)\in K\) by
\[
        \langle u,av\rangle
        =\frac1n\operatorname{Tr}_{K/\mathbb Q}(a\,h(u,v))
        \quad\text{for every }a\in K.
 \tag{34.15}
\]
Solving on the power basis computes it rationally. It is conjugate-linear in \(u\), linear in \(v\), and satisfies \(h(v,u)=\overline{h(u,v)}\), by (34.14) and symmetry. In the acquired ideal coordinates,
\[
                     q(x)=\frac1n\operatorname{Tr}(x^*Hx)
 \tag{34.16}
\]
for a computed Hermitian \(H\in M_r(K)\).

Every matrix \(H_v\) at a complex embedding is positive definite. The real scalar extension \(K\otimes\mathbb R\) is the product of its conjugate-paired complex places; the real extension of (34.16) is their orthogonal sum. A nonpositive direction in one factor would contradict the original positive Gram.

The coefficient one-norm bounds the house of a field element. Applying it to the entries of \(H\) and \(H^{-1}\) gives computable rational bounds
\[
       0<h_{\min}\le\lambda_{\min}(H_v),\qquad
       \|H_v\|_{\rm op}\le h_{\max}
       \quad\text{at every }v,
 \tag{34.17}
\]
with polynomial logarithmic size. One may take \(h_{\max}\) to be \(r\) times the largest coefficient one-norm of an entry of \(H\), and \(h_{\min}^{-1}\) to be the corresponding bound for \(H^{-1}\). These bounds price the simultaneous archimedean approximation below.

## 4. Consolidating the nonfree coordinates

We give the explicit Steinitz isomorphism, rather than assuming a free basis. For fractional ideals \(P,Q\), choose nonzero \(f\in P^{-1}\). Use the local generator construction on the support of the integral ideal \(fP\) to choose \(g\in Q^{-1}\) with
\[
                              fP+gQ=R.
\]
If \(fP=R\), choose \(g=0\). Solve \(fu+gv=1\), \(u\in P,v\in Q\). The maps
\[
 \begin{aligned}
  P\oplus Q&\longrightarrow R\oplus PQ,
        &(x,y)&\longmapsto(fx+gy,\;vx-uy),\\
  R\oplus PQ&\longrightarrow P\oplus Q,
        &(s,z)&\longmapsto(us+gz,\;vs-fz)
 \end{aligned}
 \tag{34.18}
\]
are integral in their stated ideals and mutually inverse. For example \(gPQ\subset P\), \(fPQ\subset Q\); both compositions simplify using \(fu+gv=1\).

After \(r-1\) steps, the actual source has coordinates
\[
                              R^{r-1}\oplus I
 \tag{34.19}
\]
with transformed Hermitian Gram and inverse to the original basis. Normal-form and field-inversion heights are bounded by dimension factors times the preceding entry heights. At fixed \(r\), this finite sequence has polynomial original-bit cost.

Choose \(a,b\) generating \(I^{-1}\), with \(a\ne0\), and solve
\[
                         pa+sb=1,\qquad p,s\in I.
 \tag{34.20}
\]
The initial embedding is
\[
 F_0(x_1,\ldots,x_r)
              =(b x_r,\;x_1,\ldots,x_{r-1},\;a x_r)
              \in R^{r+1}.
 \tag{34.21}
\]
It has an integral retraction: recover the middle coordinates and take \(x_r=s z_1+p z_{r+1}\). Therefore every integral point in its field image is an image of a source word.

For comparison, without consolidation one obtains a primitive embedding into \(R^{2r}\) by mapping each ideal coordinate to \((a_jx_j,b_jx_j)\). The same Bezout retraction proves primitivity. The compact construction uses (34.21) to save tracks.

## 5. Triangular shears and metric approximation

At each place choose the upper-triangular Cholesky factor
\[
                              H_v=S_v^*S_v,
 \tag{34.22}
\]
with positive real diagonal. Conjugate embeddings have conjugate factors. Only certified numerical approximations of these tuples will be used; no compositum of square roots is constructed.

At an integer scale \(D\ge1\), number the \(r+1\) rows of (34.21) from one. In increasing order \(i=1,\ldots,r\), perform
\[
       \text{row }i\ \longleftarrow\
       \text{row }i+T_{ij}\text{ row }(j+1),
       \qquad i\le j\le r,\quad T_{ij}\in R.
 \tag{34.23}
\]
There are at most \(r(r+1)/2\) elementary integral shears. At stage \(i\), every source row \(j+1\) has a larger index and is still its original row. It is \(x_j\) for \(j<r\), and \(a x_r\) for \(j=r\).

For \(j<r\), choose \(T_{ij}\) to approximate the conjugate-paired tuple \(D(S_v)_{ij}\). For the last column approximate
\[
                     \frac{D(S_v)_{ir}-\mathbf1_{i=1}b_v}{a_v}.
 \tag{34.24}
\]
Each \(a_v\) is nonzero. Take the inverse power-basis Fourier transform of this tuple, approximate its real coefficients within \(1/4\), and round each to a nearest integer. Each embedding error is less than \(n\), by the sum of the \(n\) coefficient errors.

The target row initially contributes \(b\) only to the first row's last column, explaining the subtraction in (34.24). For \(i>1\), the original \(x_{i-1}\) remains as one subdiagonal entry, of size one rather than the target zero. If \(C_D\) denotes the first \(r\) final rows and \(a_*=\max_v|a_v|\), then
\[
           \|(C_D)_v-D S_v\|_{\rm op}
              \le E:=r\bigl(1+n\max(1,a_*)\bigr),
 \tag{34.25}
\]
independently of \(D\). The final row remains \(a x_r\).

Expanding the Gram gives
\[
 \left\|
 \frac{(C_D)_v^*(C_D)_v+|a_v|^2e_re_r^*}{D^2}-H_v
 \right\|_{\rm op}
 \le\frac{2\sqrt{h_{\max}}E}{D}+\frac{E^2+a_*^2}{D^2}.
 \tag{34.26}
\]
For any specified \(0<\epsilon<1\), this is less than \(\epsilon h_{\min}\) at a sufficiently large scale.

Start at \(D=1\), rebuild the shears after each doubling, and compute their Gram \(G_D\) on the original ordinary basis. Accept when both exact rational tests
\[
           (1-\epsilon)D^2G\prec G_D
                         \prec(1+\epsilon)D^2G
 \tag{34.27}
\]
pass. Strict positivity can be checked by rational elimination. It is stronger than the non-strict inequalities subsequently needed. Equations (34.17) and (34.26) prove termination with polynomial \(\log D\), hence polynomially many trials.

All approximation precision is also polynomial. Fixed-rank Cholesky uses arithmetic and separate scalar positive square roots, with pivots bounded away from zero by (34.17). The written coefficients of \(a^{-1},b,H,H^{-1}\) have polynomial bit length. Computing (34.24), its inverse Fourier transform, and the required rounding therefore needs polynomial precision in the original bits, \(\log D\), and \(\log(1/\epsilon)\). Root-of-unity values can be enclosed by certified rational intervals. Large condition numbers enter logarithmically. Every failed doubling trial is charged.

The inverse shears transport the retraction (34.20)–(34.21). Thus the final image remains the full intersection of its field space with the cubic module throughout this approximation.

## 6. The grade gap and the single defining equation

First clear a common positive denominator in \(G\), so that all original word grades are integers. This scaling changes no minima. Let \(B_0\) be an integer feasible bound, for example the smallest diagonal entry of the scaled Gram, and let \(\mu\le B_0\) be the unknown least nonzero grade. Choose
\[
                            \epsilon=\frac1{4(B_0+1)}.
 \tag{34.28}
\]
This costs \(O(\log(B_0+1))\) precision bits, even at large numerical grade.

Every original first maps to section cost at most \((1+\epsilon)D^2\mu\). Every nonfirst has grade at least \(\mu+1\) and section cost at least \((1-\epsilon)D^2(\mu+1)\). The strict separation follows from
\[
                (1-\epsilon)(\mu+1)-(1+\epsilon)\mu
                        =1-\epsilon(2\mu+1)>0.
 \tag{34.29}
\]
Primitivity excludes foreign integral section words, and injectivity excludes a nonzero image of zero. Every section minimizer therefore decodes to an original first.

The final field image has dimension \(r\) in \(K^{r+1}\). Compute a nonzero row in its left kernel and clear its coefficient denominators to obtain \(h\in R^{r+1}\). Equality of dimensions identifies its field kernel with the image; primitivity identifies its full integral kernel with the source. This proves Theorem 34.1.

The ambient native rank \(r+1\) is independent of original height. It is also the smallest uniform rank for nonfree inputs: a saturated full-rank submodule of \(R^r\) is all of \(R^r\), hence free.

Conversely, from any nonzero row in \(r+1\) tracks, integer kernels compute its section, inherited Gram, and induced mark in polynomial bit time. Its native rank is \(r\). Thus optimizing the one homogeneous cyclotomic equation is an exact target for the original problem, not a solved replacement.

The compact image can split ties: every section first is an original first, but some original firsts may map to a slightly larger section grade. The exact construction next preserves the whole shell.

## 7. Exact primitive padding from rational LDL

This construction begins with any positive rational Gram \(G\) of ordinary dimension \(N\), with or without a mark. Choose a positive integer \(s_0\) with
\[
                         s_0^2>\operatorname{tr}(G^{-1}).
 \tag{34.30}
\]
Since \(\lambda_{\min}(G)\ge1/\operatorname{tr}(G^{-1})\), the matrix \(s_0^2G-I_N\) is positive. Its rational LDL decomposition is
\[
 s_0^2G-I_N=L\operatorname{diag}(a_i/b_i)_{i=1}^N L^t,
 \qquad a_i,b_i\in\mathbb Z_{>0}.
 \tag{34.31}
\]
Let \(\ell_i\) be column \(i\) of \(L\), transposed into a row. Expand
\[
               a_i b_i=\sum_j\varepsilon_{ij}4^j,
               \qquad \varepsilon_{ij}\in\{0,1,2,3\}.
\]
For each digit use \(\varepsilon_{ij}\) copies of the rational row \((2^j/b_i)\ell_i\). The resulting rational matrix \(P\) has
\[
                            P^tP=s_0^2G-I_N.
 \tag{34.32}
\]
There are polynomially many rows and bits. This exact construction needs no square-root approximation, factorization, or four-square oracle.

Let \(d\ge1\) clear the denominators of \(P\). Keep the literal identity rows \(I_N\), append \(dP\), and append rows with squared Gram \((d^2-1)I_N\), obtained by the same base-four expansion separately on each coordinate. Omit the last block if \(d=1\). The integral matrix \(B=[I_N;B_*]\) satisfies
\[
 B^tB=I_N+d^2(s_0^2G-I_N)+(d^2-1)I_N=(ds_0)^2G.
 \tag{34.33}
\]
The lcm has bit length at most the sum of its input denominator lengths. Hence the numerical row count \(M\), all row bit lengths, and the construction time are polynomial in the original input. The numerical value of \(d\) need not be polynomial.

The identity block proves
\[
 \operatorname{im}_{\mathbb Q}(B)\cap\mathbb Z^M
   =B\mathbb Z^N
   =\ker[-B_*\ I_{M-N}]\cap\mathbb Z^M.
 \tag{34.34}
\]
Indeed the first \(N\) coordinates of an integral image point \(Bx\) are \(x\). They give an integral inverse, and (34.33) preserves every original grade and tie up to one integer-square scale.

For a marked source turn each row \(\ell\) of \(B\) into the track
\[
                 W_\ell(x)=
                   \sum_{a=0}^{n-1}\ell(J^{-a}x)\zeta^a.
 \tag{34.35}
\]
The relation \(J^n=-I\) gives \(W_\ell(Jx)=\zeta W_\ell(x)\), including the wrap sign. Orthogonality of the coefficient basis gives
\[
                \sum_\ell q_0(W_\ell(x))
                       =n(ds_0)^2q(x).
 \tag{34.36}
\]
The constant coefficients in the \(N\) coordinate tracks \(W_{e_i}\) recover the original integer vector \(x\).

The defining equations can also be written directly. Put \(U=(W_{e_i})_i\in R^N\). Then
\[
                           JU=\zeta U,\qquad
                           W_\ell=\ell U.
 \tag{34.37}
\]
Writing \(U=\sum_a u_a\zeta^a\), the first equation is exactly \(u_a=J^{-a}u_0\), including the final relation. Thus its integral solutions are precisely the coordinate tracks of integral \(u_0\); the second equations supply all remaining tracks. The image is therefore a primitive same-conductor section in \(R^M\), preserving all ties.

Here \(M\) can depend polynomially on \(\beta\), and the ordinary ambient dimension is \(nM\). A quasipolynomial algorithm in that new dimension would not automatically have a fixed polynomial exponent in the original \(\beta\). This limitation does not occur in the compact \(r+1\)-track representation, whose metric is approximate.

## 8. The exact fixed-rank predecessor

For \(n\ge2\), the existing [exact saturated coefficient-embedding theorem](https://github.com/sashakolpakov/hooiwagen/blob/c4d7531f9bcbd2c0a105e0daba95a0d7730a5494/SATURATED_COEFFICIENT_EMBEDDING.md) already gives a classical Las Vegas primitive embedding
\[
                                  L\longrightarrow R^{6r}
\]
with exact positive-integer metric scale, full integral-intersection equations, and an original inverse, in expected polynomial original-bit time at fixed \(r\). It uses a separate constructive four-square theorem in the real dyadic tower, with height normalization. That deep field-square argument is imported, not reproved here. Section 7 is an elementary deterministic alternative with more tracks, not a novelty claim over this predecessor.

The relationship between cubic geometry and lattice approximation has an ordinary antecedent in [Sloane, Vaishampayan, and Costa, *A Note on Projecting the Cubic Lattice*](https://arxiv.org/abs/1004.3072v4). The compact proof above keeps the conductor, nonfree membership, exact inverse, and binary-height gap explicit.

The degree-one case \(n=1\), \(R=\mathbb Z\), is handled by the same compact real triangular construction and elementary exact padding. The cited predecessor states \(9r\), rather than \(6r\), in that case. At fixed \(r\) its ordinary shortest-vector problem is also fixed-dimensional.

## 9. An acquired subfield gauge and an exact solver

Consider a nonzero written row \(h\in K^{r+1}\). Choose a nonzero entry \(h_0\). For a standard subfield \(E=\mathbb Q(\zeta^{n/e})\) of dyadic degree \(e\mid n\), test independently for each nonzero coefficient whether
\[
                     h_j/h_0\in\zeta^{k_j}E
                     \quad\text{for some }0\le k_j<2n.
 \tag{34.38}
\]
Each test uses at most \(2n\) exponent trials and an exact rational subspace test. A zero coefficient needs no rotation. Any passing choices work together; there is no Cartesian search over exponent tuples.

Write \(h_j/h_0=\zeta^{k_j}c_j\), \(c_j\in E\), and set \(z_j=\zeta^{-k_j}y_j\). These track rotations preserve the integral cubic metric, and the equation becomes
\[
                                 \sum_j c_jy_j=0.
\]
The power basis gives the integral orthogonal splitting
\[
                          R=\bigoplus_{a=0}^{n/e-1}\zeta^a O_E.
 \tag{34.39}
\]
The exponents \(a+b(n/e)\) enumerate the original coefficient basis. Consequently the section is an orthogonal sum of \(n/e\) identical kernels of one equation in \(O_E^{r+1}\).

Compute one such integer kernel, of ordinary rank \(re\), and solve exact ordinary SVP there. The deterministic single-exponential algorithm of [Micciancio and Voulgaris](https://epubs.siam.org/doi/10.1137/100811970) gives cost
\[
                         2^{O(re)}\operatorname{poly}(n,\beta_h),
 \tag{34.40}
\]
where \(\beta_h\) is the written row size. Put its minimizer in one packet, zero the others, and undo the rotations. Any nonzero section word pays at least one packet minimum, while two occupied packets pay at least twice that grade. Hence this is an actual section minimum.

For fixed \(r\), a passing \(e=O(\log^2n)\) gives strict quasipolynomial exact search with a fixed original-bit exponent after the compiler. Arbitrary binary coefficient heights are allowed.

The criterion has a precise limitation. Let \(g(L)=\det(G)^{1/(nr)}\). A sum of identical rank-\(re\) blocks has the same normalized minimum as one block, at most \(re\) by Minkowski's cube bound. Relative metric approximation on the same source gives
\[
                     \frac{1-\epsilon}{1+\epsilon}
                     \frac{\mu(L)}{g(L)}\le re.
 \tag{34.41}
\]
Thus on unary sources with linear normalized minimum, this particular subfield gauge must have linear degree. This does not constrain a solver that keeps distinct packets coupled.

### A two-tap line at arbitrary binary height

There is also a small coupled example which does not require splitting the equation into low-degree packets. For integers \(a,b\), consider the unary line
\[
                             v=(a+b\zeta)u,\qquad u\in R.
\]
All its shortest words have \(u=\pm\zeta^j\), and their grade is \(c=1+a^2+b^2\). To prove this when \(ab\ne0\), put
\[
 d=|ab|,\qquad \varepsilon=-\operatorname{sign}(ab),\qquad
 \delta=1+(|a|-|b|)^2>0.
\]
Then its squared norm is exactly
\[
              \delta q_0(u)+d\,q_0((1-\varepsilon\zeta)u).
 \tag{34.42}
\]
For nonzero integral \(u\), the second word is nonzero, and its coefficient sum is even modulo two. Its coefficient norm is therefore at least two. Also \(q_0(u)\ge1\). Equation (34.42) is at least \(\delta+2d=c\), with equality forcing \(q_0(u)=1\). The signed power monomials attain equality. If \(ab=0\), the norm is simply \(c q_0(u)\). This provides an explicit exact solver at arbitrary binary coefficient height; no novelty or general-row claim is attached to it.

## 10. A measured frontier algorithm

Expand written section equations into ordinary integer coefficient equations, clearing denominators. A nonzero feasible word supplies an integer squared cap \(B\). Every candidate through the cap has coordinates in
\[
                    [-\lfloor\sqrt B\rfloor,\lfloor\sqrt B\rfloor].
\]
Fix a coordinate ordering. At each prefix retain the past coordinate values that still occur in an unfinished equation, together with a bit recording whether any nonzero coordinate has occurred. Store the least partial sum of squares for each state and a predecessor.

Assign the next coordinate, add its square once, check completed equations, and discard invalid or over-cap states. Histories with the same state have exactly the same future constraints and possible continuations; hence the smaller partial cost dominates. The final nonzero flag excludes the origin, and traceback returns a genuine minimum.

If at most \(w\) past coordinates are retained, the cost is polynomial in the written system and its bit length times
\[
                           (2\lfloor\sqrt B\rfloor+1)^{w+1}.
 \tag{34.43}
\]
This charges the numerical alphabet. With a fixed number of convolution tracks whose tap supports can be rotated into intervals of width \(b\), cyclic processing retains \(O_r(b)\) recent and initial wraparound values. Thus the measured bound
\[
                         (w+1)\log(2+B)=O_r(\log^2n)
\]
suffices. A single field equation or a bounded number of tracks alone does not imply it.

## 11. Totally unimodular circuit sections

A different solver has no frontier-width hypothesis. Let \(A\in\mathbb Z^{s\times m}\) be a known totally unimodular matrix, meaning every square minor is \(0,1\), or \(-1\). Let \(J_*\) be a lattice with an already solved shortest-word problem, and let \(v_*\) have its minimum grade \(\mu_*\). Give the section
\[
 \mathcal S=\{z\in J_*^m:Az=0\},\qquad
 q(z)=\sum_i w_iq_{J_*}(z_i),\qquad w_i\in\mathbb Q_{>0}
 \tag{34.44}
\]
the indicated track weights. Assume the kernel is nonzero.

A circuit is an inclusion-minimal dependent set of columns of \(A\). Then
\[
                   \mu(\mathcal S)=
                   \mu_*\min_{\text{circuits }C}\sum_{i\in C}w_i.
 \tag{34.45}
\]
For a lower bound, apply a nonzero ordinary coordinate reading to a nonzero section word. Its support is dependent and contains a circuit. Every occupied track costs at least \(w_i\mu_*\).

Conversely, a circuit of \(\ell\) columns has rank \(\ell-1\). Choose \(\ell-1\) independent rows on these columns. Its cofactor dependence has entries in \(\{0,1,-1\}\) by total unimodularity, and minimality makes every entry nonzero. This includes a single zero column, with its one-coordinate relation. Multiplying this signed relation by \(v_*\) attains the circuit cost.

There is a polynomial algorithm for the cheapest circuit. For each column \(i\), solve
\[
                  \min\sum_j w_j|t_j|,
                  \qquad At=0,\quad t_i=1,
 \tag{34.46}
\]
discarding infeasible pins. Split \(t=t^+-t^-\) into nonnegative variables. Appending the coordinate unit row preserves total unimodularity, as does duplicating columns with their negatives. The right-hand side is integral, so an optimal vertex is integral. Positive weights give bounded sublevel sets and exclude simultaneous positive parts at an optimum.

An integral optimum has objective at least the weight of a circuit in its support, since every nonzero integer coordinate has magnitude at least one. A cheapest signed circuit, oriented at any of its columns, is feasible for one pin and attains its weight. The minimum over pins is therefore exactly the cheapest circuit weight.

Delete columns from the winning support while dependence remains, compute the resulting signed circuit relation, and multiply by \(v_*\). This gives an actual shortest section word. All work beyond solving \(J_*\) is polynomial in the matrix size and rational bit lengths, including large binary weights.

Total unimodularity is the structural hypothesis, not an inferred property of arbitrary compiler rows. For a concrete class, an oriented graph-incidence matrix certifies it immediately. Taking \(J_*=R\), whose coefficient roots are known shortest words, solves these graph-cycle sections directly. This is one precise composability theorem, not a theorem for arbitrary cyclotomic convolution constraints.

## 12. Original costs and the remaining search

The compact compiler acquires every ideal, generator, retraction, Gram, shear coefficient, one defining row, and inverse before a minimum is known. Its number of tracks is \(r+1\), and its scale search and grade-gap precision have polynomial original-bit cost. Every returned section minimizer is therefore a certified original minimum.

The elementary exact padding preserves all grades and ties but may use polynomially many height-dependent tracks. The previously proved exact \(6r\) construction is available when its separate field-square machinery is invoked. Neither route turns ambient coordinate minimization into section minimization.

The subfield, frontier, and TU-circuit solvers each require an explicit structural or measured condition. No theorem here makes arbitrary compiler outputs satisfy those conditions. A uniform forward optimizer for the single homogeneous cyclotomic equation in (34.4), within the original conductor and original-bit budget, remains the missing operation.

[Chapter 47, Section 19J](FINITE_CAP_ARITHMETIC_CERTIFICATES_AND_ORIGINAL_WORD_RECOVERY.md#19j-tensor-search-with-a-checkable-original-metric-certificate) adds an original-coordinate search for dense score tensors of rank at most two across every split, and a separately proved extension for genuine fixed CP rank. Its joint Gram certificate can verify that completed searches cover every cheaper original word, including by combining charts that each miss a shortest word. These are measured search and certification results; they do not assert that every compiler output has a passing chart.

[Chapter 47, Sections 19K–19M](FINITE_CAP_ARITHMETIC_CERTIFICATES_AND_ORIGINAL_WORD_RECOVERY.md#19k-connected-supports-acquired-banks-and-an-original-grade-cutoff) also prices connected-support searches, physical split compatibility and complete logarithmic-radius balls from hidden integral embeddings. The last theorem requires a fixed determinant-scale ratio to the embedding's lower metric bound; the universal section construction alone does not provide that ratio.

### Source and dependency record

The full compact source is [UNIVERSAL_CYCLOTOMIC_CUBE_SECTIONS_AND_THE_COST_OF_SHORTEST_WORD_SEARCH.md](https://github.com/sashakolpakov/hooiwagen/blob/9039bae4f30846b963c3b53c574e8389e795246a/research-audits/dyadic-single-row/UNIVERSAL_CYCLOTOMIC_CUBE_SECTIONS_AND_THE_COST_OF_SHORTEST_WORD_SEARCH.md), SHA256 720f2739aff2dfd7930501b24f42b134b94cd5125ec4928e8dd0af6f4de02996. The linked research checkpoint contains the exact frozen source used in the review. The elementary exact padding source has SHA256 d4c7c284219e55b29b6b6dd968def535f59488e0aed8063ee5d8123aad9692d6. Both were fully read.

The original-coordinate flag antecedent is *MARKED_PSEUDOBASES_AND_FIXED_RANK_PRIMITIVE_CHARACTER_BANKS.md*, SHA256 7402fdf7d864b58f8753904be881a1a28f43c4d6c31f4480ae7e09db5856b68f; its operative pseudobasis and height proof were read. The two-generator section is supplied explicitly in (34.11)–(34.13).

The exact fixed-rank predecessor is *SATURATED_COEFFICIENT_EMBEDDING.md*, SHA256 33d66684898452e6f2c811f11fd81452b3cb80a957f9bc74df74ddbedb090900, available at the linked public revision. Its full source was read for attribution; its deeper field-square normalization remains an imported result. The circuit antecedent is *REGULAR_KERNEL_WINDOW_PRICE.md*, SHA256 6ac06600bd6412a8ec76451ba1253702d179cba83e3f4dd177e176247283a2d9; the circuit proof needed here is reproduced in Section 11.

Ordinary integer normal forms, rational linear programming, and the cited single-exponential ordinary SVP theorem are the standard algorithmic primitives used by the section solvers. No mathematical programs, numerical experiments, tests, or builds were executed in preparing this working chapter.
