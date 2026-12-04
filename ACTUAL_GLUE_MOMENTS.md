# Joint physical moments at the original shared residue

Consider an integral lattice $L$ in physical coordinates, with rational positive definite metric $G$, and complementary pure child lattices of positive ranks $d_L,d_R$. Suppose the input gives the exact sequence

    0 → K_L ⊕ K_R → L → Z/p → 0.

The last map is the actual shared residue. For example, native membership at a split prime ties the evaluation of the left half to the scaled evaluation of the right half. A representative of residue one is computable by integer normal form. Put $D=d_L+d_R$, use coordinates on the rational span of $L$, and let $q(x)=x^tGx$. The physical metric may couple the two blocks.

For any nonnegative rational budget $B$, the following construction indexes a finite set of **distinct original lattice words** by three bounded integers. Its first integer is the shared residue. Every original word through $B$ occurs exactly once. On any box of these three indices, including a modular interval in the first, it gives exact aggregate physical moments of degree $k$ in quasipolynomial time for polylogarithmic $k$. Energy moments of order $k$ use physical degree $2k$. The pricing uses the whole residue window in one calculation.

## Choosing the two auxiliary periods

Let $U=[U_L\ U_R]$ concatenate the supplied child bases as columns. In each child's *basis coordinates* take the signed shift $J e_j=e_{j+1}$, with the last vector sent to $-e_1$. Put $T_i=M_i I-J_i$ and $K'_i=U_iT_i\mathbb Z^{d_i}$. The shift is an artificial integer automorphism of the coordinate group. The proof uses Euclidean norm **in those coordinates** only to bound $T_i^{-1}$. Every physical energy below uses $G$.

Let $C=U^{-1}G^{-1}U^{-t}$. For $q(x)\le B$, the squared Euclidean norm of block $i$ of $U^{-1}x$ is at most $B\operatorname{tr}(C_{ii})$, by the dual Cauchy–Schwarz inequality on each row. Choose an integer $M_i>1+2\sqrt{B\operatorname{tr}(C_{ii})}$ satisfying $\gcd(p,M_i^{d_i}+1)=1$. A sufficiently large multiple of $p$ works. The bound $\|T_i^{-1}\|_2\le1/(M_i-1)$ puts every affordable $x$ strictly inside the centered fundamental parallelepiped of

    U′ = U diag(T_L,T_R).

One may use smaller $M_i\ge2$ satisfying the same coprimality condition by testing the exact row inequalities $4B\, (U'^{-1}G^{-1}U'^{-t})_{jj}<1$. Rational inversion and integer square bounds give polynomial bit heights, including the periods $N_i=M_i^{d_i}+1$.

In the quotient by $T_i$, one has $e_j=M_i^{j-1}e_1$ and $N_i e_1=0$. The determinant is $N_i$, so $K_i/K'_i$ is cyclic of order $N_i$ with generator $v_i=U_i e_1$. Let $l=\operatorname{lcm}(N_L,N_R)$ and $w\in L$ have residue one. Take $v_0=l(l^{-1}\bmod p)w$. Its original residue is one, and $pv_0\in K'_L\oplus K'_R$ because $pw\in K_L\oplus K_R$ and $l$ kills both auxiliary quotients. Thus $v_0,v_L,v_R$ give the direct-product coordinates of orders $p,N_L,N_R$, respectively. The auxiliary orders may coincide.

Write $V=[v_0\ v_L\ v_R]$, $A=U'^{-1}V$, and let $t=(g,s_L,s_R)$ run over the respective integer intervals starting at zero and ending one before their orders. Center componentwise in $[-1/2,1/2)$. The representative

    x(t) = U′ center(A t) = V t − U′ floor(A t + 1/2)

belongs to $L$ with original residue $g$. Distinct triples give distinct words by the quotient calculation. Each affordable word lies inside the chosen cell and therefore equals its representative. In a given rational affine translate $x_0+L$ in the same span use $U'\operatorname{center}(U'^{-1}x_0+At)$. This retains the translated congruences, with $g$ the label relative to $x_0$. A fixed perpendicular component can be carried as a constant in the energy.

## Pricing a box of original targets

Expand a physical monomial of degree $k$ using the linear forms in the $D$ centered coordinates in $x(t)$. This costs at most $D^k$ terms before combining like terms. A term uses at most $k$ distinct rows of $A$. For each used row put $b_j(t)=(At)_j$, including the affine constant if needed, and introduce its unique integer wrap $w_j$ by

    −1/2 ≤ b_j(t) − w_j < 1/2.

An affine modular interval on the original shared residue, $a\le(ug+v\bmod p)\le b$, requires one further wrap in the inequalities $a\le ug+v-pw\le b$ with $0\le a\le b<p$. A crossing interval splits in two. A congruence, a progression or an ordinary prefix interval similarly costs at most one extra variable per condition. The three register bounds and wrap inequalities define a bounded rational polytope. After clearing denominators all half-open inequalities become integer weak inequalities. All coefficients and bounds have polynomial bit length.

Here is an explicit reduction of its signed weight to ordinary point counts. Clear a common positive denominator $H$ of the selected affine readings. Each occurrence of a centered factor is an integer $c=H(b_j-w_j)$ divided by $H$, with $-H/2\le c < H/2$. Expand $c=(c+H)-H$ for every occurrence. A product of $a$ nonnegative integer factors $c+H$ is the number of independent integers $1\le z_i\le c_i+H$. This accounts for multiplicities and signs. Divide the final sum by the appropriate power of $H$. Each term now costs at most $2^k$ ordinary counts in dimension at most $3+2k+h$ with $O(1+k+h)$ inequalities, for $h$ additional interval or congruence conditions.

Let $S$ be the total written input bit size, counting the chart and query. With $u=1+k+h$ the ordinary counting cost per term is bounded by $2^{\operatorname{poly}(u)}(2+S)^{\operatorname{poly}(u)}$. Indeed the number of possible constraint bases is $2^{O(u)}$. This bounds the number of required normal cones after an integer-equivalent simple perturbation. Hadamard bounds the log of the largest subdeterminant by $O(u(S+\log(2u)))$. The dimension-explicit signed-decomposition estimate has exponent $O(u\log(2u))$ on this log and works with polynomial-bit integer arithmetic. Thus polylogarithmic $k,h$ and a quasipolynomial list of written monomials give quasipolynomial total cost in the original input when the chart and the monomials have the stated bit bounds. The register cardinalities enter through their bit lengths. [Gribanov, Shumilov and Malyshev, §1.4, Remark 3 and equation (1)](https://arxiv.org/pdf/2110.01732)

## Extracting a witness from signed prefix moments

Clear the denominators of the physical energy on the integral lattice coordinates, including any affine offset, so that the scaled energy $E(x)$ is integral, and try a named positive integer energy $e$ in those units. For a priced polynomial column $v(x)$, compute the rational symmetric matrix

    F_e = Σ_t [1 − (E(x(t)) − e)²] v(x(t)) v(x(t))ᵗ.

The domain may include any of the original-label windows above. One may delete $x=0$ by subtracting its single known term in the homogeneous lattice. If $F_e$ has a positive direction, rational congruence elimination supplies a rational vector $c$ of positive signed price. Fix $c$. Bisect the three register intervals successively and retain a half on which the same signed sum is positive. Additivity guarantees one such half. After $O(\log p+\log N_L+\log N_R)$ prices the surviving triple gives an original word of energy $e$, since every other integral energy has a nonpositive guard. This uses prefix moments at the shared targets themselves and needs no sampling or pointwise completion oracle. Failure of the matrix test gives no emptiness certificate. A uniform degree bound for a detecting feature at the first shell, or a separate sufficient exclusion of cheaper energies, remains open.

## Sampling an absolute reading at an affine child

One can also price a label with substantial mass under an unknown polynomial reweighting, even if individual words have very small mass. Let $v(x)$ be a written polynomial feature column and compute $G_0=\sum_t v(x(t))v(x(t))^t$ on the chosen register domain. Remove dependent features so $G_0$ is invertible of rank $s>0$. The rational, nonnegative weights
$$
 w(t)=v(x(t))^tG_0^{-1}v(x(t))/s
$$
sum to one. Moment sums on register prefixes give their exact masses. After clearing common denominators, integer rank sampling and binary subdivision draw from these weights with polynomial bit cost per prefix in addition to its moment price. For any set $A$ of labels of any computable physical reading, its probability under $w$ is at least $1/s$ times its greatest probability under the squared weight of a nonzero linear combination of the features. Indeed the trace of the normalized positive bin Gram majorizes its top eigenvalue. This holds simultaneously for every $A$. Sample the original point and then evaluate the reading to its full precision. Neither the sampler nor this comparison enumerates labels.

At a fixed affine descendant $x_0+L_1$, one register suffices if the original shared residue no longer needs to be an explicit register. Take a basis $U$ of $L_1$, choose the signed cycle in its integer coordinates, and center representatives modulo $U(MI-J)\mathbb Z^{\operatorname{rank}L_1}$. Its quotient in $L_1$ is cyclic of order $M^{\operatorname{rank}L_1}+1$. Split off the fixed perpendicular component and apply the row bounds above to the remaining physical ball so that every affordable point is retained. Earlier affine equalities hold for every sampled point. If a search has $h$ successive cuts, each on a correctly reached prefix admitting some preserving label of reweighted mass at least $\rho$, a single trajectory preserves a solution with probability at least $(\rho/s)^h$, provided the same hypothesis holds along the covered continuation. All failed calls count. Quasipolynomial local costs, $s$ and $1/\rho$, and polylogarithmic $h$ give a quasipolynomial witness search under this mass hypothesis. Certifying emptiness or proving the hypothesis at an arbitrary first shell remains a separate task.

## Finite check

The replay uses the degree-four native lattice with $p=17,\omega=2$. Each child's basis has columns $(4,-1),(5,3)$ with inner product 17. The exact row test permits $M_i=2$ on both sides, giving equal auxiliary orders five. All 425 triples produced distinct original words with the stated shared labels. The 60 comparisons of windowed joint moments with direct physical sums agreed. At energy five the first positive polynomial in the energy had degree 11. Binary prefix descent returned key $(15,0,0)$ and physical half-block coordinates $(-2,0,1,0)$, representing $X-2$. Independent enumeration of the physical ball through five found eight minimizers and certified all smaller positive energies empty.

The finite counter sums the two small conditional child distributions for each residue and combines their moments by the binomial formula. The dimension-explicit polytope algorithm above supplies the large-register complexity bound. [Run the exact replay](experiments/actual_glue_moments.py)
