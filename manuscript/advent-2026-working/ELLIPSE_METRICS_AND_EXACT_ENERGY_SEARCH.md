# From an original cap to an equation: ellipse metrics and exact energy search

Alexander Kolpakov — Advent 2026

Working Chapter 44, 11 December 2026.

A small continuous region can make a polynomial inexpensive without revealing any of its lattice points. The purpose of this chapter is to turn that observation into an exact algorithmic test. We enclose the complex projections of an original energy cap by ellipses, build one compatible number-field metric on polynomials, and compute its determinant on the actual integer-valued coefficient lattice. A strict determinant inequality forces an equation. Classical factorization then recovers every original word protected by that equation.

The energy of an original minimum need not be supplied. A conservative implementation of the ellipse test is monotone in the original energy. Binary search on the exact rational grade lattice finds the largest passing cap with polynomially many bit operations and at most one final canonical-filtration call per chamber. Independently chosen local orientations are assembled into one field element; their determinant pays a product of radii rather than their largest radius.

The passing inequality is a measured condition on the acquired cap. The chapter proves its construction, exact search and complete recovery algorithm, including every failed branch. It does not show that a first-bearing chamber passes on every input. The singleton chambers of Chapter 43 supply a possible family of original regions; geometric isolation alone supplies no determinant estimate.

## 1. The source, its original energy, and the theorem

We begin with a unary source, so that the arithmetic determinant has a particularly explicit form. Let
\[
 K=\mathbb Q(\zeta_{2n}),\quad R=\mathbb Z[\zeta_{2n}],
 \quad n\ge2\text{ dyadic},\qquad
 q_0(x)=\operatorname{Tr}_{K/\mathbb Q}(x\bar x)/n.
 \tag{44.1}
\]
The coefficient power basis of \(R\) is orthonormal for \(q_0\). Let \(V\) be an actual fractional \(R\)-ideal, supplied by an ordinary rational basis. Its squared normalized determinant is
\[
             g(V)=\operatorname{covol}(V)^{2/n}
                  =\mathrm N(V)^{2/n}.                  \tag{44.2}
\]
The fractional ideal norm \(\mathrm N(V)>0\) is an exact rational number.

Keep the original positive rational objective \(q(x)=x^{\mathsf T}Gx\) in these coordinates. If \(V=F^{-1}I\) is a frame chart, this means exactly \(q(x)=q_I(Fx)\), with its retained word inverse. The coefficient norm in (44.1) is used to normalize determinants; it does not replace \(q\).

Supply a positive-sided rational box \(B\). Let \(p\) be the exact minimizer of \(q\) on \(B\), acquired by rational convex quadratic programming, and put
\[
                 C_U=B\cap\{x:q(x)\le U\}.              \tag{44.3}
\]
At \(U<q(p)\) the body is empty. At equality it is the singleton \(\{p\}\), which is tested directly for actual source membership and all original conditions; zero is discarded for SVP. At \(U>q(p)\) it has interior. Half-open chamber conditions remain exact final filters; using a closed reference box safely includes boundary words.

**Cap-to-equation theorem.** Fix a numerical degree \(T\ge1\) and write \(u=T+1\). From the source, box, original metric and written approximation parameters, one can acquire a full native-rank-\(u\) coefficient module and a compatible ellipse metric. An exact rational determinant test forces a nonzero canonical prefix whose polynomials vanish on every original word in the tested cap. A finite classical root algorithm recovers every nonzero such word satisfying the final filters. The conservative local-product version of the test is monotone in \(U\); from any genuine nonzero incumbent it finds its largest passing original grade in polynomial bit time. If one member of a paid chamber bank passes at an original first, processing the bank returns an original first.

For a general ordinary rational lattice the same statement holds after injective scalar packing, proved in Section 8. The physical dimension, field degree and coefficient native rank are then different parameters. No mark on that original source is required.

## 2. The actual integer-valued coefficient lattice

The polynomial module is
\[
 \Lambda_T=\{P\in K[X]:\deg P\le T,\ P(V)\subseteq R\}.
 \tag{44.4}
\]
It is integral on the whole source, not merely on an unknown finite shell. It contains the raw direct sum
\[
 \Lambda_{\rm raw}=\bigoplus_{j=0}^T V^{-j}X^j.
 \tag{44.5}
\]
The complete module and its index over (44.5) are acquired by the developed native-variable q-ordering algorithm. The following specialization explains both the arithmetic gain and its cost.

In a discrete valuation ring with uniformizer \(\varpi\) and residue size \(q\), choose \(q\) residue lifts. Construct \(a_j\) from the base-\(q\) digits of \(j\), replacing powers of \(q\) by powers of \(\varpi\). Among the first \(j\) nodes every residue class modulo \(\varpi^h\) occurs at least \(\lfloor j/q^h\rfloor\) times, and the class of \(a_j\) occurs exactly that often. Therefore
\[
 w_q(j)=\sum_{h\ge1}\lfloor j/q^h\rfloor,
 \qquad
 v_\varpi\!\left(\prod_{i<j}(a_j-a_i)\right)=w_q(j).
 \tag{44.6}
\]
The Newton polynomial with numerator \(\prod_{i<j}(X-a_i)\) divided by that denominator is integer-valued. Successive evaluation at the nodes makes its basis triangular with unit diagonal and proves that these polynomials give the full local module. Rescaling by a local generator of \(V\) introduces the factors \(V^{-j}\) already present in (44.5), without changing the extra index.

Consequently the exact additive index is
\[
 J=[\Lambda_T:\Lambda_{\rm raw}]
   =\prod_{\mathfrak p}\mathrm N(\mathfrak p)^{
                 \sum_{j=0}^T w_{\mathrm N(\mathfrak p)}(j)}.
 \tag{44.7}
\]
It depends on the field and degree, not on the source ideal. Only residue norms at most \(T\) contribute. This arithmetic factor is useful, but it is not additional information about the unknown first shell.

For \(T\le2n\), every odd residue norm is at least \(2n+1\), since it is congruent to one modulo \(2n\). The unique dyadic prime \(\pi=1-\zeta_{2n}\) has norm two. In this range
\[
                    J=2^{\sum_{j=0}^T w_2(j)}.           \tag{44.8}
\]
Choose an actual ideal-basis word \(v_0\in V\) attaining the least dyadic valuation of \(V\); exact valuation checks on the basis suffice. Let \(a_j\) use binary digits and powers of \(\pi\), and put \(N_j(X)=\prod_{i<j}(X-v_0a_i)\). Then the full global module is the ideal-weighted triangular sum
\[
          \Lambda_T=\bigoplus_{j=0}^T
                       \pi^{-w_2(j)}V^{-j}N_j(X).        \tag{44.9}
\]
At \(\pi\) this is the local Newton basis. At every odd prime the triangular change from monomials has the appropriate powers of \(V\) and unit diagonal; no factorial denominator contributes there. These local equalities prove (44.9) globally, including nonprincipal \(V\).

For general numerical \(T\), enumerate rational primes at most \(T\), factor the known cyclotomic polynomial over their finite fields, and retain the necessary residue primes and local Newton conditions. Actual source words attaining local valuations provide the nodes. Integer HNF combines the conditions at depth at most \(T+1\). The published [q-ordering acquisition](../../research-audits/global-unconditional-audit-2026-12-06/Q_ORDERING_JOINT_E_VALUE_MODULES.md) and [divided-power implementation](../../research-audits/global-unconditional-audit-2026-12-06/DIVIDED_POWER_Q_ORDERING_VALUE_ACQUISITION.md) prove polynomial cost in \(n,T\) and original written height. No large input ideal norm or evaluation determinant is factored.

## 3. Chebyshev polynomials give one compatible metric

For rational \(\rho>1\), let \(E_\rho\) be the filled ellipse with semiaxes
\[
                L_\rho=\rho+\rho^{-1},\qquad
                S_\rho=\rho-\rho^{-1}.                  \tag{44.10}
\]
Suppose the original cap has a certified enclosure
\[
        \sigma(C_U)\subseteq\sigma(z)+\sigma(b)E_\rho
        \quad\text{at every complex place},\quad b\ne0.
 \tag{44.11}
\]
The center and scale are field elements. Sections 5 and 6 acquire them from the written source; they do not name an occupied point.

Define \(T_0(t)=1\), \(T_1(t)=t\), and \(T_{j+1}(t)=2tT_j(t)-T_{j-1}(t)\). The recurrence proves
\[
 T_j((w+w^{-1})/2)=(w^j+w^{-j})/2.
 \tag{44.12}
\]
On the boundary \(w=\rho e^{i\theta}\), and then throughout the filled ellipse by maximum modulus,
\[
 |T_j(v/2)|\le d_j:=(\rho^j+\rho^{-j})/2,
 \qquad d_0=1.                                         \tag{44.13}
\]
Set \(P_j(X)=T_j((X-z)/(2b))\). These are a field basis of degree-at-most-\(T\) polynomials. For \(P=\sum_j a_jP_j\), give the coefficient vector the metric
\[
                  \|P\|_H^2=\sum_{j=0}^T d_j^2|a_j|^2.
 \tag{44.14}
\]
The weights are rational; the change of basis has entries in \(K\). Thus (44.14) is one exactly written positive \(K\)-Hermitian matrix in monomial coordinates. It is not a collection of unrelated local forms. Cauchy–Schwarz and (44.11)–(44.13) give
\[
       |\sigma(P(x))|^2\le u\|\sigma(P)\|_H^2
            \quad(x\in C_U),\qquad u=T+1.               \tag{44.15}
\]
The point factor is independent of the ordinary source dimension.

For \(j\ge1\), the leading coefficient of \(P_j\) is \(1/(2b^j)\). The determinant of the triangular basis change is therefore \(2^{-T}b^{-T(T+1)/2}\). At each embedding the monomial metric satisfies
\[
 \det H_\sigma=\prod_{j=1}^T
       |\sigma(b)|^{2j}(\rho^j+\rho^{-j})^2.             \tag{44.16}
\]
Write \(\operatorname{GM}\) for geometric mean over all embeddings, including conjugates, and define
\[
 D=\frac{\rho^2\operatorname{GM}|b|^2}{g(V)},\qquad
 K_T(\rho)=\prod_{j=1}^T(1+\rho^{-2j})^{2/u}<4.
 \tag{44.17}
\]
The raw ideal powers, (44.16), and the index (44.7) give exactly
\[
       g(\Lambda_T,H)=K_T(\rho)D^{T/2}J^{-2/(nu)}.
 \tag{44.18}
\]
Translation by \(z\) has not changed the determinant. The formula includes fractional and nonprincipal ideals and makes no Gram-content assumption.

## 4. The strict test and complete original recovery

The sufficient inequality is
\[
       uK_T(\rho)D^{T/2}J^{-2/(nu)}<1.                  \tag{44.19}
\]
In an actual ordinary basis of \(\Lambda_T\), let \(G_{\Lambda,H}\) be its rational normalized-trace Gram. The same test is the exact rational comparison
\[
                    u^{nu}\det G_{\Lambda,H}<1.         \tag{44.20}
\]
Thus no approximate determinant sign is used.

The first squared canonical slope is at most the full squared normalized determinant. A passing test therefore supplies a nonzero canonical prefix with all constituent squared slopes strictly below \(1/u\). For any actual word \(x\in V\cap C_U\), evaluation is an \(R\)-linear map from \(\Lambda_T\) into \(R\). If it is nonzero on the first semistable term of squared scale \(\lambda<1/u\), quotient by its saturated kernel. Semistability bounds the rank-one quotient scale above by \(\lambda\); (44.15) bounds the nonzero integral image scale by \(u\lambda<1\). A nonzero integral ideal in \(R\) has scale at least one, a contradiction. Evaluation vanishes, descends to the orthogonal quotient without increasing its norm, and the same argument applies to every selected constituent.

Choose one nonzero lifted polynomial from the prefix. A nonzero constant gives no candidates. Otherwise classical number-field factorization lists all its linear \(K\)-roots, at most \(T\). Test each against the actual source, original energy and half-open chamber; discard zero, transport through the actual frame if present, and compare the unchanged original costs. This is complete root recovery, with no root-hit probability. Every genuine nonzero word satisfying the protected conditions is returned on the stated correctness events.

A passing degree-\(T\) polynomial can protect at most \(T\) distinct source words, counting zero if present. That is consistent with an isolated chamber, but isolation does not imply (44.19). An explicit geometric sufficient margin is \(D\le1-\eta\): any fixed degree with
\[
                     4(T+1)(1-\eta)^{T/2}<1             \tag{44.21}
\]
passes even after ignoring \(J\). One may find such a numerical degree by rational comparisons. Its size is \(O(\eta^{-1}\log(2/\eta))\); a tiny encoded margin does not make the resulting degree or native rank free.

## 5. Finite support queries with exact endpoint handling

Use the fixed center \(z=p\) from (44.3). At each complex place, real and imaginary parts of \(\sigma(x-p)\) are real linear functionals on the physical coefficients. Their coefficients are algebraic but can be approximated by rationals with certified uniform error on the written bounded box. Approximate them once, so the rational forms vanish at \(p\) exactly, and reuse them at every energy.

For a local accuracy \(\tau>0\), make the uniform coefficient error at most \(\tau/8\), fix support grid \(h_s=\tau/4\), and choose an integer \(J_s\) with \(|\widetilde\ell|<J_sh_s\) on the box for each signed rational functional. For a signed rational functional \(\widetilde\ell\), decide
\[
 \exists x\in B:\quad\widetilde\ell(x)\ge jh_s,
                         \quad q(x)\le U               \tag{44.22}
\]
by linear feasibility followed by exact rational convex QP. Lower-dimensional halfspace intersections and equality are included. Integer bisection finds the largest feasible \(j\); use \((j+1)h_s+\tau/8\) as an upper bound. The extra grid step at exact equality is deliberate. Maximizing the two signs gives safe absolute supports \(A_\sigma(U),B_\sigma(U)\), each nondecreasing in \(U\), with excess at most \(\tau/2\).

The simplest factory tries orientations \(e=1,i\) globally. For one orientation a common rational radius bounds
\[
       \max_\sigma\left(
             A_\sigma(U)^2/L_\rho^2+
             B_\sigma(U)^2/S_\rho^2\right).
 \tag{44.23}
\]
Round its square root upward on a fixed positive rational grid. The resulting radius is positive and nondecreasing. All support and radius bisections use polynomially many steps in the written bits, not a numerical scan through a narrow width or a large denominator. The next construction improves the maximum in (44.23) to a product and allows different local orientations.

## 6. Independent local choices, one field element

At each representative complex place fix support accuracy \(\tau_\sigma\) and radius grid \(h_\sigma>0\) before the energy search. Use equal radii and conjugate orientations at conjugate places. Define
\[
 R_{\sigma,0}=A_\sigma^2/L_\rho^2+B_\sigma^2/S_\rho^2,
 \qquad
 R_{\sigma,1}=B_\sigma^2/L_\rho^2+A_\sigma^2/S_\rho^2.
 \tag{44.24}
\]
Choose orientation \(e_\sigma=1\) or \(i\) by their minimum, with a fixed tie rule, and set
\[
 r_\sigma(U)=h_\sigma\left[
       1+\left\lfloor\sqrt{\min(R_{\sigma,0},R_{\sigma,1})}/h_\sigma
                    \right\rfloor\right].              \tag{44.25}
\]
The square-root floor is computed by integer squared comparisons. Both entries of the minimum are nondecreasing, so \(r_\sigma\) is nondecreasing even when the selected orientation changes. Each local ellipse \(e_\sigma r_\sigma E_\rho\) contains the entire local cap projection. We are not selecting different unknown words at different places.

If \(r_\sigma^*\) is the same rectangle radius from exact supports, elementary Lipschitz control gives
\[
 r_\sigma\le r_\sigma^*+\tau_\sigma/S_\rho+h_\sigma.
 \tag{44.26}
\]
Thus local grids may be chosen relative to highly unequal known scales, paying their logarithmic bit lengths.

The independently chosen ellipses must now be represented by one field parameter. Fix rational \(0<\theta\le1/4\), put \(\kappa=L_\rho/S_\rho\), and set
\[
 \epsilon=\theta/(4\kappa),\qquad
 b_\sigma^*=(1+\theta)e_\sigma r_\sigma.
 \tag{44.27}
\]
The conjugate-symmetric target array is an element of \(K\otimes_\mathbb Q\mathbb R\). For embeddings \(\sigma_k(\zeta)=\zeta^{2k+1}\), its inverse Fourier coefficients are real:
\[
 t_j=\frac1n\sum_{k=0}^{n-1}
                  b_k^*\zeta^{-(2k+1)j},\quad0\le j<n.
 \tag{44.28}
\]
Approximate each \(t_j\) by a rational coefficient with error at most \(\epsilon(1+\theta)r_{\min}/(2n)\). Their field sum \(b\in K\) then satisfies
\[
              |\sigma(b)-b_\sigma^*|
                       \le\epsilon|b_\sigma^*|.         \tag{44.29}
\]
This uses independent certified trigonometric intervals and rational rounding, not a field containing all local radicals. The precision depends polynomially on the input heights and \(\log(r_{\max}/r_{\min})\); fixed \(h_\sigma\) supply a positive lower bound and the box supplies an upper bound. Only \(O(n)\) orientation decisions and \(O(n^2)\) Fourier terms are used, not an exponential orientation bank.

Containment survives the interpolation. In the ellipse norm with diagonal matrix \(\operatorname{diag}(L_\rho,S_\rho)\), multiplication by a complex scalar \(a\) has operator norm at most \(\kappa|a|\). Write \(\sigma(b)=(1+\theta)e_\sigma r_\sigma(1+\delta_\sigma)\), \(|\delta_\sigma|\le\epsilon\). The inverse normalization has ellipse-norm bound
\[
 \frac{1+\kappa\epsilon/(1-\epsilon)}{1+\theta}
      \le\frac{1+\theta/2}{1+\theta}<1.
 \tag{44.30}
\]
Hence (44.11) holds for this one field element. Also
\[
             |\sigma(b)|\le c r_\sigma,
             \qquad c=1+2\theta.                       \tag{44.31}
\]
All embeddings are nonzero. The parameter need not be integral or a unit; it belongs to the coefficient metric, not to a claimed lattice automorphism.

## 7. Product determinants and the exact energy search

Let \(K_\Lambda>0\) be the rational determinant of the actual trace Gram on \(\Lambda_T\) at the fixed center and scale \(b=1\). Formula (44.16) implies
\[
 \det G_{\Lambda,H_b}
     =K_\Lambda|\mathrm N_{K/\mathbb Q}(b)|^{T(T+1)}.
 \tag{44.32}
\]
Define the rational product \(\Pi(U)=\prod_\sigma r_\sigma(U)\), counting both conjugates. The conservative test is
\[
       u^{nu}K_\Lambda[c^n\Pi(U)]^{T(T+1)}<1.
 \tag{44.33}
\]
It implies the actual test (44.20). Every quantity in it is rational. Its left side is nondecreasing in \(U\), since every \(r_\sigma\) is nondecreasing. The interpolated field element and its exact norm need not be monotone; the search uses (44.33), and constructs \(b\) only at the final energy.

Acquire a positive integer \(D_q\) clearing the denominators of the original Gram in an actual ordinary \(\mathbb Z\)-basis of \(V\). Thus if that basis matrix is \(B_V\) in the ambient power coordinates, clear \(B_V^{\mathsf T}GB_V\), not merely \(G\). Then
\[
 q(V)\subseteq D_q^{-1}\mathbb Z.
 \tag{44.34}
\]
Choose a genuine nonzero incumbent of original norm \(M\); an original basis word suffices. The integer \(K_{\max}=D_qM\) has polynomial binary length. Declare empty and tangent bodies passing, handling the tangent point directly at the terminal. This preserves the initial-interval property of the passing predicate on \(0\le k\le K_{\max}\).

The entire search can be stated as follows.

```text
Acquire the actual coefficient module and its determinant K_Lambda.
Fix p, degree, ellipse shape, support grids, radius grids and padding.
Compute D_q and the original incumbent bound K_max.
Define Pass(k):
    U := k/D_q.
    If U <= q(p), return true.
    Acquire monotone local supports and rounded local radii at U.
    Return the exact rational comparison (44.33).
If Pass(K_max), set k_* := K_max.
Otherwise binary-search the last true integer between 0 and K_max.
At U_* := k_*/D_q:
    discard an empty body;
    test a tangent singleton directly, discarding zero;
    otherwise interpolate b, form its actual metric,
        acquire the strict canonical prefix and factor one equation.
Test every root in the actual original source and all original filters.
```

There are \(O(\log(K_{\max}+1))\) predicate calls, regardless of the numerical grade range. There is at most one final metric/prefix call per chamber. If the rounded conservative predicate passes at an original first's grade \(\mu\), then \(D_q\mu\) is a searched integer and \(U_*\ge\mu\). The complete root list therefore contains that first. Processing a paid chamber bank and comparing genuine original costs gives exact minimum recovery under this same first-bearing passing premise. Within any chamber that returns a candidate, the least returned norm is its true chamber minimum: a smaller word would lie in the same final cap and would also be returned.

This search concerns a fixed-center conservative ellipse determinant. It is not a claim that normalized continuous-volume Grams are monotone, or that an arbitrary adaptively chosen field metric can be searched in the same way.

## 8. Arbitrary ordinary sources by scalar packing

Let now \(L=B_L\mathbb Z^d\subseteq\mathbb Q^d\), \(d\ge2\), be any ordinary rational lattice, with its original positive rational form. The ordinary rank-one case is handled directly by its two signed basis vectors. Choose a dyadic field \(K'=\mathbb Q(\eta)\) of degree \(d\le N<2d\), and define
\[
             Y(x)=\sum_{i=0}^{d-1}\eta^i x_i.
 \tag{44.35}
\]
It is injective over \(\mathbb Q\), with an exact rational inverse on its image. For a marked rank-\(r\) source over the degree-\(n\) field, choose the least power of two \(m\ge r\), set \(N=mn\), \(\eta^m=\zeta_{2n}\), and pack \(Y(x_0,\ldots,x_{r-1})=\sum_{j<r}\eta^jx_j\). Its occupied coefficient positions \(j+mi\) are distinct. The original objective is unchanged in either case.

The image \(Y(L)\) need not be an \(R'=\mathbb Z[\eta]\)-ideal. Do not enlarge it to one. Instead acquire
\[
 \Lambda=\{P\in K'[X]:\deg P\le T,
                         P(Y(L))\subseteq R'\}.          \tag{44.36}
\]
This is an \(R'\)-module because multiplication of the coefficients preserves output integrality. Denominator clearing gives a full sublattice and a Vandermonde evaluation gives discreteness. The scalar powers are formally independent: restricting the physical variables to a rational line with nonzero \(Y\) proves independence at every embedding.

For an actual ordinary source basis \(b_1,\ldots,b_d\), multivariate Newton differences show that integrality is equivalent to the \(\binom{d+T}{T}\) conditions at \(Y(\sum_i\alpha_i b_i)\), \(\alpha_i\ge0\), \(|\alpha|\le T\). Rational congruences and HNF acquire the whole module and its integral \(\eta\)-action. The unary ideal formula (44.7) is not asserted for this additive source; its actual determinant is computed from the acquired basis.

All support QPs still take place in physical dimension \(d\). They now use the \(N\) embedded functionals \(\sigma(Y(x)-Y(p))\). Sections 5–7 apply with \(N\) replacing \(n\) in field products and trace normalization. In particular
\[
 \det G_{\Lambda,H_b}=K_\Lambda
                      |\mathrm N_{K'/\mathbb Q}(b)|^{T(T+1)},
 \qquad
 u^{Nu}K_\Lambda[c^N\Pi(U)]^{T(T+1)}<1.                \tag{44.37}
\]
Evaluation at any fixed original word is \(R'\)-linear on coefficients, even though its source is not \(R'\)-stable. The canonical marked-lattice input is legitimate because multiplication by \(\eta\) is integral and isometric on \(\Lambda\). If the real-field adapter is used, its native rank is \(2u\); canonical uniqueness recovers \(K'\)-linear terms. This constant factor is retained in the generic rank bound.

Factor the resulting univariate polynomial over \(K'\). For each field root solve \(Y(x)=z\), reject roots outside the rational image, test \(x\in L\), apply all original energy and chamber filters, and discard zero. The inverse is injective, so there are at most \(T\) candidates. The energy grade denominator is taken from the actual original Gram \(B_L^{\mathsf T}GB_L\); the same integer bisection is valid. Thus no cyclotomic mark is required on an arbitrary ordinary source. Its coefficient module carries the newly constructed mark.

## 9. What the product radius gains

For a unary weighted source \(q_\alpha(x)=\operatorname{Tr}(\alpha x\bar x)/n\), \(\alpha\gg0\), let \(g_\alpha(V)=\operatorname{GM}(\alpha)g(V)\). Suppose the acquired local radii satisfy the measured bounds
\[
                   \alpha_\sigma r_\sigma^2\le R_0^2.
 \tag{44.38}
\]
Then a sufficient test is
\[
 uK_T(\rho)
   \left[\frac{\rho^2c^2R_0^2}{g_\alpha(V)}\right]^{T/2}
                       J^{-2/(nu)}<1.                 \tag{44.39}
\]
The relevant source scale is the geometric mean of the weights, not their minimum. With \(\rho=6/5\), \(\theta=1/100\) and \(R_0^2/g_\alpha(V)\le3/5\), the bracket is at most \(280908/312500<9/10\). The fixed degree \(T=256\) passes even with \(J=1\), since \((9/10)^8<1/2\) gives \(4(T+1)(9/10)^{T/2}<1028/65536<1\).

For comparison, the same unpadded local ellipse has weighted enclosing-disk expression \(3721/1500>2\) at equality in that ratio. This compares two sufficient tests on that same enclosure. It is not a lower bound against other affine centers or existing recovery algorithms.

Compared with the factory that takes the maximum of these same rounded local radii, the measurable improvement is
\[
          \Xi=\frac{\max_\sigma r_\sigma^2}
                         {\operatorname{GM}r_\sigma^2}.
 \tag{44.40}
\]
It can be binary-large under nonuniform weights. For example the totally positive units \((3+2\sqrt2)^m\) in dyadic degree at least four have geometric mean one and exponentially small minimum conjugate, at linear written height in \(m\). The product construction pays only that height. This comparison is with the specified common-radius factory, not with every possible common enclosure.

Nor does the elementary full-energy ellipsoid alone supply a new high-minimum class. First-order optimality at \(p\) gives \(q(x)-q(p)\ge q(x-p)\) on the box. With \(\Delta=U-q(p)\), the trivial local supports are bounded in square by \(n\Delta/(2\alpha_\sigma)\). Ignoring the separate arithmetic degree factor, the sufficient geometric inequality from these trivial bounds is \(\rho^2c^2n\Delta(L_\rho^{-2}+S_\rho^{-2})/2<g_\alpha(V)\). Since \(\rho^2(L_\rho^{-2}+S_\rho^{-2})/2\ge1\), it requires \(\Delta<g_\alpha(V)/n\), and can be narrower for a fixed thin ellipse. This particular sufficient range is already inside the developed affine-center reader. A better geometric regime must use the actual cap supports or additional arithmetic gain, rather than this trivial bound. No all-input upper bound on those improved supports is asserted here.

## 10. Costs, quantum boundary and dependencies

Let \(\beta\) include the original source and metric, exact chart and inverse if any, box, incumbent, all local accuracy grids and supplied parameters. Numerical \(T\), physical dimension \(d\), field degree \(N\), and coefficient native rank \(u=T+1\) are charged separately.

For an actual unary ideal, all geometry, native q-ordering, exact metric formation, determinant tests, energy search and field-root filtering cost \(\operatorname{poly}(n,T,\beta)\), with a fixed exponent on original height. For an arbitrary packed additive source the bound is \((d+N+T+1)^{O(T+1)}\operatorname{poly}(\beta)\), retaining the simplex size. The support bisections depend on the written accuracy bits; the Fourier interpolation depends on logarithmic local scale ratios. There is no numerical scan through an ideal norm, denominator, original grade interval or orientation-product set.

The final coefficient-filtration call has the separate developed clock
\[
 \exp\!\left(O(u^4\log^2(2N)+u^8)\right)
       \operatorname{poly}(\text{acquired height},
                          \text{confidence bits}).      \tag{44.41}
\]
At fixed \(T\), \(N=O(d)\), and a polynomial-size bank, this gives the stated strict quasipolynomial algorithm times a fixed polynomial in original bits. A larger bank multiplies the displayed per-branch cost by its charged size. A growing degree retains (44.41). Frame preparation, if used, and every final filtration invocation have bounded, separately allocated failure budgets. Deterministic support acquisition, interpolation, exact grade search and root testing add no sampling failures. The final canonical-filtration algorithm is invoked separately on each processed chamber, with any earlier preparation calls paid in addition. The complete computation is not identified with one quantum invocation.

The complete proofs are the [Chebyshev ellipse metric](../../research-audits/global-unconditional-audit-2026-12-06/CHEBYSHEV_ELLIPSE_METRICS_ON_SOURCE_ACQUIRED_CAPS.md), [monotone energy search](../../research-audits/global-unconditional-audit-2026-12-06/MONOTONE_ENERGY_SEARCH_FOR_CERTIFIED_ELLIPSE_CAPS.md), [scalar-packed adapter](../../research-audits/global-unconditional-audit-2026-12-06/SCALAR_PACKED_ELLIPSE_GATES_AND_MONOTONE_ORIGINAL_CAP_READOUT.md), and [local-orientation product-radius construction](../../research-audits/global-unconditional-audit-2026-12-06/LOCAL_ELLIPSE_ORIENTATIONS_AND_PRODUCT_RADIUS_ORIGINAL_READOUT.md). The classical Chebyshev/capacity principle, Bhargava q-ordering, exact rational convex QP and number-field factorization retain the attributions in those proofs. The inverse-Fourier compatibility method also has the published [common-field whitener predecessor](../../research-audits/global-unconditional-audit-2026-12-06/COMMON_FIELD_WHITENERS_AND_JOINT_PROJECTIVE_CELLS.md). [Chapter 31](EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md) supplies the fully developed canonical algorithm; [Chapter 43](ORIGINAL_CARRY_CHAMBERS_AND_COMPATIBLE_POLYNOMIAL_METRICS.md) supplies the original-cap and packing context.
