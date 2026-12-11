# A single real Fermat defect recovers an integral word

Let \(F=\mathbb Q(\xi)^+\), where \(\xi\) has order \(4m\) and \(m\ge2\) is a power of two. Write \(K=\mathbb Q(\xi)\), and let \(p=3\) or \(5\). For \(x\in O_F\) define its divided Frobenius value
\[
             D_p(x)=(x^p-\sigma_p x)/p,\qquad \sigma_p(\xi)=\xi^p.
\]
This belongs to \(O_F\), since the substitution is the \(p\)-power map modulo \(p\) on integral polynomials in \(\xi\). From any written \(d\in F\) one can list **all** \(x\in O_F\) with \(D_p(x)=d\) in deterministic time polynomial in \(m\) and the bit length of \(d\). A nonzero \(d\) has at most one such \(x\). For \(d=0\) the list is \(0,1,-1\). In particular the value need not arrive with a residue of \(x\), a height cutoff, a second Frobenius value, or a trace label.

The original question of finding a scalar value belonging to a shortest word remains. Below, the integral value ideal on an attained ordinary source and a sufficient affine ball test can both be computed. An exact example at the end determines which words the unweighted, uncentered test can find on the full coordinate source. The positive one-defect comparison and the paired inhomogeneous Frobenius equation motivated the real construction. [Related two-value arithmetic](THE_JOINT_MODULE_AND_LOCAL_DIGITS_OF_TWO_FERMAT_DEFECTS.md)

## Uniqueness away from zero

The fiber count holds in any totally real number field, for any automorphism \(\sigma\) and odd integer \(p\ge3\), on integral inputs to \(x^p-\sigma x\). Suppose distinct nonzero \(x,y\) have equal values. The totally positive element
\[
                 S=\frac{x^p-y^p}{x-y}
                   =\frac{\sigma(x-y)}{x-y}
\]
has norm one. At each embedding, \(S\ge |xy|^{(p-1)/2}\), with equality only at opposite real numbers of equal modulus. For equal signs the sum of the \(p\) terms gives the stronger factor \(p\) by AM–GM. For opposite signs let \(u=|x|,\ v=|y|,\ k=(p-1)/2\). The inequality follows from
\[
       u^p+v^p-(u+v)(uv)^k=(u^k-v^k)(u^{k+1}-v^{k+1})\ge0 .
\]
Since \(|N(x)N(y)|\ge1\), multiplication forces equality at every site. Thus \(y=-x\) and their common value vanishes. In the zero fiber iterate \(\sigma(x)=x^p\) through the order of \(\sigma\). Every nonzero solution is a real root of unity, giving exactly the stated three solutions after including zero.

## Computing the inverse at binary heights

The inverse uses only that the automorphism permutes the real embeddings. Index them by \(i\) and denote this known permutation by \(i\mapsto s(i)\). An actual preimage satisfies
\[
                    x_i^p=x_{s(i)}+p d_i .
\]
Choose a binary integer \(M\ge2+p\max_i|d_i|\), for example from the cyclotomic coefficient one-norm. Applying the equation at a site with maximal absolute value shows that \(|x_i|\le M\) everywhere.

Start with real intervals \([-M,M]\). Simultaneously replace the interval for \(x_i\) by the odd real \(p\)-th root of the interval for \(x_{s(i)}+p d_i\), rounding outwards and intersecting with the previous interval. An empty interval rejects this value. Use rational enclosures for \(p d_i\) of width at most \(\varepsilon=1/1000\) and round each root endpoint outward by at most \(\varepsilon\). An actual solution stays in every box. For \(v\ge u\), \(v^p-u^p\ge(v-u)^p/2^{p-1}\), since at fixed gap the minimum occurs at \(u=-v\). Hence a common old width \(W\) gives new width at most
\[
   2^{1-1/p}(W+\varepsilon)^{1/p}+2\varepsilon
    \ \le\ 2+(W-2)/p+(2+1/p)\varepsilon .
\]
The last inequality is the tangent bound at 2 for the concave root function on nonnegative widths. Starting at \(2M\), after \(O(1+\log M)\) rounds the width is at most \(2.05\). Integer comparisons of fixed powers against rational endpoints suffice for outward rounding, including endpoints near zero. The rational iterates have polynomial bit length.

An integral real element has integral coefficients in \(1,e_1,\ldots,e_{m-1}\), where \(e_j=\xi^j+\xi^{-j}\). This follows by taking conjugation-fixed elements of the cyclotomic power basis. These vectors are orthogonal for normalized trace, with squared lengths \(1,2,\ldots,2\). Midpoints of the site intervals give a real vector at normalized Euclidean distance at most \(1.025\) from every preimage. Fourier inversion gives rational approximate coordinates of this midpoint with error less than \(0.02\) in the same norm. Indeed the coefficients are the mean and the means of the products with \(e_j/2\). Computing all coefficients to absolute precision \(1/(100m)\) suffices, and polynomially many bits in \(m,\log(M+2)\) suffice for all trigonometric evaluations by range reduction and Taylor series.

Round each midpoint coordinate to the nearest integer. Against a point at distance below \(1.05\), each coordinate that differs from the rounded one contributes at least one quarter of its squared basis length. Three changes cost at least \(1/4+1/2+1/2>1.05^2\), and a change by two already costs at least \((3/2)^2\). Try all changes of at most two coordinates by one, in both signs. Verify the original field equation exactly. This prices every proposed value including an empty fiber with \(O(m^2)\) candidates and deterministic polynomial bit work. It does not expand the polynomial obtained by iterating along a Galois cycle.

## Inverting a coarse approximation to the value

An exact value ideal is optional in the following version. Let \(t_i\) be an acquired rational approximation at each embedding. Fix a written upper bound \(S\) such that every protected word satisfies
\[
               \frac1m\sum_i |D_p(x)_i-t_i|^{2/p}\le S .
\]
This allows unequal errors at the embeddings. Start with all \(y_i=0\). Simultaneously set \(y_i\) to a rational approximation within \(1/100\) of the signed real root \((y_{s(i)}+p t_i)^{1/p}\). Write \(r^2=m^{-1}\sum_i|y_i-x_i|^2\) for a protected word. Before rounding, the new squared error is at most
\[
        2^{2-2/p}\big(r^{2/p}+p^{2/p}S\big).
\]
This follows from the scalar root bound, subadditivity at exponent \(2/p\), and the normalized power-mean inequality. Choose \(R^2=64(1+p^{2/p}S)\), or round it upwards by at most a constant factor. At \(r\ge R\), \(r^{2/p}\le r^2/16\) and \(p^{2/p}S\le r^2/64\), so the step, including rounding, contracts the norm by at least a factor \(2/3\) (new norm at most \(2r/3\)). Monotonicity of the upper bound makes \(r\le R\) invariant. For every protected word, \(\max_i |D_p(x)_i|\le\max_i|t_i|+(m S)^{p/2}\). The preceding house bound thus gives a common number of rounds polynomial in the written bits even if no word satisfies the promise. The iterates themselves also stay within a binary bound depending only on \(\max |t_i|\), by the root recurrence.

Convert the final center to real-basis coordinates as above, allowing norm error \(1/10\). Round coordinatewise. Every protected word differs from the rounded center in at most \(4(R+1)^2\) positions, each difference having magnitude at most \(R+2\). Direct enumeration costs
\[
             [m(3+R)]^{O(1+R^2)}\operatorname{poly}(\text{written bits},m).
\]
Filter the candidates by original membership and compare the original objective. This returns an original minimum if a template covers one minimum. A quasipolynomial menu of centers with \(S=O(\log m)\) has strict quasipolynomial total search cost when its formation and bit heights have that cost. A sufficient RMS error bound is \(O((\log m)^{p/2})\). There is no requirement that the center be an attained value or even the embeddings of a single field element. For the exact inverse the narrower interval proof above gives a smaller candidate list.

## A quasipolynomial search with an unknown approximate subfield value

There is a case in which **no approximate value or center is supplied**. Use an injective ordinary integral encoding \(x\) of original lattice words into \(O_F\), such as the one below. Write \(\tau\in\operatorname{Gal}(F/\mathbb Q)\), choose a sign \(e=\pm1\), and let \(b=[F^{\langle\tau\rangle}:\mathbb Q]\). Suppose some original shortest word has encoded value \(x\) satisfying
\[
     S_\tau(x)=\operatorname{av}_F
       |D_p(x)-e\tau D_p(x)|^{2/p}\ \le S_* .
\]
Every such automorphism and sign is available from the conductor, and all \(2m\) trials can be made. The value \(D_p(x)\) and any individual embedding of it may be unknown. For instance an unknown \(t\) with \(t=e\tau t\) and \(\operatorname{av}|D_p(x)-t|^{2/p}\le S_*/2\) suffices by subadditivity and invariance of the mean.

Let \(u=x-e\tau x\) and \(r^2=\operatorname{av}_F u^2\). The automorphisms commute and the power is odd. Apply the scalar root inequality to \(x\) and \(e\tau x\). Since
\[
       x^p-(e\tau x)^p=\sigma_p u+p(D_p(x)-e\tau D_p(x)),
\]
the same power means give \(r^2\le2^{2-2/p}(r^{2/p}+p^{2/p}S_*)\). Consequently \(r^2\le64(1+p^{2/p}S_*)\), by the contraction estimate above. Enumerate all integral \(u\in O_F\) through that explicit squared radius in the orthogonal real basis. For \(S_*=O(\log m)\) the full enumeration, including false values, is strict quasipolynomial.

For each \(u\), solve the ordinary integral linear equations \(x-e\tau x=u\) on the actual original lattice by Smith or Hermite form. An attained fiber is an affine coset in a lattice of ordinary rank at most \(b\). For \(e=1\) the ambient kernel is the fixed field. For \(e=-1\), the ratio of any two nonzero elements satisfying \(\tau v=-v\) is fixed, which proves the same dimension bound, also allowing an empty nonzero eigenspace. Injectivity of the packing transfers the bound to the original lattice. Minimize the original positive Gram exactly on the coset using ordinary rank-\(b\) CVP, with projection of its rational center. In an origin coset use SVP for the shortest nonzero candidate; a zero-dimensional singleton is checked directly. Thus the overall search costs \(2^{O_r(\log^2(2n))}\operatorname{poly}(\beta)\) for \(m=O_r(n)\), \(S_*=O(\log(2n))\) and \(b=O(\log^2(2n))\). Fixed upper bounds for these parameters define a timed portfolio. Every returned word is tested in the original positive form. The proof only needs the existence of one covered first. For a lattice additionally constrained by unrelated inequalities, minimizing in an unconstrained affine coset would require a separate justification. [Single-exponential exact CVP and SVP](https://doi.org/10.1137/100811970)

This gives an original-word search with an automatically available set of moves \(1-e\tau\) under a condition on an unknown nonlinear reading. Its proof reduces it to ordinary sparse differences in the chosen packing; direct search of such differences may also succeed when the displayed nonlinear condition fails. At \(S_\tau=0\), uniqueness away from zero already forces \(x=e\tau x\) for a nonzero defect. There is no assertion that every marked input has a first with a small difference in this encoding.

## Packing and searching on the original lattice

Given any \(N\) ordinary integral coordinates \(z_j\), take the smallest dyadic \(m>N\) with \(m\ge2\). The map
\[
                  x=\sum_{j=1}^{N}z_j e_j
\]
is integral, injective and trace zero, and \(\operatorname{av}_F x^2=2\sum z_j^2\). Thus a proposed single divided value has at most one preimage in these coordinates, including the value zero. Testing and recovering it is polynomial in the written bit lengths. An original marked input of fixed rank \(r\) and field degree \(n\) has \(N=rn\); the new field degree is \(2m=O_r(n)\). All words are finally checked in the original Gram. A written integral change of coordinates, or an already acquired injective integer reading with a bounded inverse on its image, may precede the packing with its costs charged.

For an attained ordinary affine lattice \(a+A\) of such real integers, use its actual integer basis \(b_1,\ldots,b_s\) and put \(d_0=D_p(a)\). Compute the \(O_K\)-ideal
\[
                J=\sum_{x\in a+A}O_K\big(D_p(x)-d_0\big).
\]
Evaluate at \(a+\sum t_i b_i\), \(t_i\ge0,\ \sum t_i\le p\), and take the ideal of the differences. Multivariate integer Newton interpolation on the physical coordinates proves equality with \(J\), since the feature has total degree \(p\); the integer binomial polynomials also give integer multipliers at negative coordinates. This is polynomial work for fixed \(p\), including field arithmetic and HNF. If \(s>0\) the leading power on any nonzero source direction gives \(J\ne0\); a zero-dimensional source is inspected directly.

For a written totally positive scalar metric \(q_\alpha\) on \(K\), center \(c\) and squared radius \(B\), list in \(d_0+J\) at \(c\) whenever \(B\le2g_\alpha(J)\); at \(c=d_0\) the origin bound on \(J\) gives \(B\le(14/5)g_\alpha(J)\). Here \(g_\alpha(J)=(N_K J)^{1/m}\operatorname{GM}(\alpha)\). Apply the inverse to real labels and test attained membership and original objective. The bounded-error quantum scalar ball algorithm and all deterministic inversions cost \(2^{O_r(\log^2(2n))}\operatorname{poly}(\beta)\) including the written center, metric and cap in the bit length \(\beta\). This recovers a shortest word whenever its actual label lies in one of the searched balls. Trying a quasipolynomial number of acquired balls has the corresponding summed cost, with error amplification. A bound on feature degree or an efficient inverse alone gives no such coverage. [Complete affine unary ball algorithm](AFFINE_AND_PROJECTIVE_BALLS_FROM_SKIPPED_FROBENIUS_STEPS.md)

The smallest unweighted example also gives an exact scope test. On the full coordinate source \(\mathbb Z^N\), take \(p=3\), \(m\ge4\), and \(c=0\). The ideal is exactly \(e_1 O_K\). All \(e_j\) are in the unique dyadic prime squared, since \(\xi^j+\xi^{-j}=\xi^{-j}(1+\xi^{2j})\) vanishes to order at least two there. The divided value is integral and preserves this divisibility. Conversely \(D_3(e_1)=e_1\) and \(|N_K(e_1)|=4\), since \(1+\xi^2\) has norm two in the degree-\(m\) subfield. Thus \(g(J)=4^{1/m}\). Writing \(\|x\|_2^2=\operatorname{av}_F x^2\), the triangle inequality gives
\[
                     \|D_3(x)\|_2\ge(\|x\|_2^3-\|x\|_2)/3 .
\]
Indeed \(\|x^3\|_2=\|x\|_6^3\ge\|x\|_2^3\). Every packed word with \(\sum z_j^2\ge2\) consequently has squared defect norm at least \(4>(14/5)4^{1/m}\). Each signed coordinate word has \(D_3(\pm e_j)=\pm e_j\) and squared norm two. The preimage of the entire unweighted origin ball at this cutoff consists exactly of zero and the signed coordinate words. A different attained source, center or metric requires its own calculation. This example explains why the original Gram still has to supply information to a successful search.

## Two presentations of the same marked cube

The unknown-subfield search can succeed on a minimum whose distance from the zero template grows beyond the coarse budget. It can also fail for every allowed automorphism, even on an isometric presentation of the cube. Both assertions concern the displayed ordinary coordinate packing.

Let \(N=n\) be a sufficiently large power of two, \(m=2n\), and let \(f_j\) be the ordinary coordinate basis. Choose two distinct indices \(a,l\). Form the unimodular matrix \(U\) with columns
\[
    M f_a+f_l,\quad (M+1)f_a+f_l,\quad
    M f_a+f_l+f_j\quad(j\notin\{a,l\}).
\]
Subtracting the first column from the others exhibits a basis. Take the marked Gram \(U^{-\mathsf T}U^{-1}\) and mark \(U J_0 U^{-1}\), where \(J_0\) is the usual signed cyclic shift. Its shortest coordinate vectors are exactly the signed columns of \(U\).

First set \(a=n,\ l=1,\ M=\lfloor(\log_2 n)^{3/4}\rfloor\). Each packed first, up to sign, is \(x=A e_n+v\), \(A\in\{M,M+1\}\), with \(|v_i|\le4\) everywhere. The element \(e_n\) has conjugates \(\pm\sqrt2\). The automorphism \(\tau=\sigma_5^2\) fixes it and has fixed field of degree two, since \(5\) generates the real Galois group. Thus \(|x-\tau x|\le8\) at all sites, and the difference of cubes gives \(|D_3(x)-\tau D_3(x)|=O((M+1)^2)\) there. Consequently \(S_\tau(x)=O(\log n)\). In contrast every site has \(|D_3(x)|\gg M^3\) for large \(n\), so its moment about the zero template is \(\gg M^2\). The first \(M e_n+e_1\) is not itself fixed by \(\tau\). The algorithm uses just the original Gram and the full automorphism menu.

Now set \(a=1,\ l=2,\ M=n\). If \(\tau e_1=\pm e_1\), then \(\tau^2=1\) because \(e_1\) generates \(F\). Thus every \(\tau\) of fixed-field degree \(O(\log^2 n)\) sends \(e_1\) to \(\pm e_k\) with \(k\ne1\) at sufficiently large \(n\). These automorphisms permute the nonconstant real basis up to sign. For either sign \(e\), each packed first has an \(e_1\)-coefficient of absolute value at least \(M-2\) in \(x-e\tau x\). Its squared norm is at least \(2(M-2)^2\). The necessary norm bound above forces \(S_\tau(x)\gg n^2\) here, so this presentation misses the entire signed menu at any \(O(\log n)\) budget. The original lattice in both cases has a separate elementary solution. The example leaves open the possibility of choosing a more useful packing from the Gram on every input.
