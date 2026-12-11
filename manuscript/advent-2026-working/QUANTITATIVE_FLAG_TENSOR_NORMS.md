# Quantitative flag-tensor norms and finite orbit bounds

**Alexander Kolpakov — Advent 2026**

**WORKING CHAPTER 22 — 10 December 2026.** The preceding chapter constructed the integral comparison maps and the rational decomposition of a tensor square of flag representations. This chapter proves the estimates that make that decomposition useful for controlling bilinear forms: the ranks and singular-value norms of its highest-weight tensors, finite sets of orbit points that control an entire component, and uniform bounds for the small-degree components and for a weighted family of all components.

The constructions remain attached to the actual lattices and metrics. The finite sets of orbit points below are existence statements used in estimates; no algorithm enumerating those sets is asserted or needed here. We acquire the rational component maps and explicit numerical bounds using the preceding chapter. We do not yet round a form, produce a small integral-form certificate, or prove the square-root step or the full canonical-filtration algorithm.

## 1. The objects and the estimates to be proved

Let E be the totally real field, O its ring of integers, and U an actual O-lattice of native rank delta with its positive E-valued metric, as in the preceding chapters. Fix 0<g<delta and m>=1. Put

    delta_0=floor(delta/2),  r_0=min(g,delta-g),  t=g(delta-g),
    V_m=V_(m omega_g),  Sigma_m=L_(m omega_g)(U),
    b_e=binom(t+e,t) for e>=0.                                      (1)

The native dimension of V_m will be denoted d_m. At a real place we first choose an orthonormal basis of U, then complexify. All tensor inner products are Hermitian and linear in the first argument. Equivariance transports the ensuing estimates to the original written metric at every place.

Here are the precise algebraic results already proved. The labels alpha are partitions with at most r_0 parts and alpha_1<=m. If c_1>=c_2>=... are their column lengths, padded by zeros to length m, then

    nu(alpha)=sum_(i=1)^m (omega_(g-c_i)+omega_(g+c_i)).

There are elementary integral comparison maps pi_alpha and rational equivariant maps R_alpha:V_m tensor V_m -> V_(nu(alpha)). The maps R_alpha form a weak Weyl filtration, have zero common kernel, and satisfy

    R_alpha R_beta^*=0  (alpha!=beta),
    R_alpha R_alpha^*=Pi_alpha I,  Pi_alpha>0.

For the standard unit highest flag vector p_(nu(alpha)), write sigma_alpha=R_alpha^*p_(nu(alpha)). Thus Pi_alpha=||sigma_alpha||_F^2. A bilinear form F has the unique components

    F=sum_alpha [F]_alpha R_alpha,
    [F]_alpha=F R_alpha^*/Pi_alpha.

The component indexed by alpha changes by (-1)^|alpha| when the two arguments are exchanged. The empty component is the orthogonal projection onto V_(2m omega_g).

We shall use one explicit identity from that construction. For a (delta-g)-by-g matrix u, let xi(u) be the exterior product of the columns of the delta-by-g block matrix with I_g above u. Let D_c(u) be the minor of u on its first c rows and last c columns, D_0=1, and D_alpha=product_i D_(c_i). Then

    <xi(u)^m tensor xi(u')^m,sigma_alpha>=D_alpha(u'-u).              (2)

The tensors xi(u)^m span V_m. Superscripts here mean tensor powers. The matrices u are proof coordinates, not lattice vectors being supplied to an algorithm.

For a tensor sigma in X tensor X, choose a singular value decomposition sigma=sum_i s_i a_i tensor b_i, with s_i>0 and orthonormal families (a_i),(b_i). Its rank is the number of terms. The nuclear, operator and Frobenius norms are respectively sum_i s_i, max_i s_i and (sum_i s_i^2)^(1/2). In particular,

    ||sigma||_1^2<=rk(sigma)||sigma||_F^2,
    ||sigma||_F^2<=rk(sigma)||sigma||_infinity^2.                     (3)

Our main tensor estimate is

    rk(sigma_alpha)<=b_e,
    ||sigma_alpha||_F^2<=b_e min(1,(delta_0 e/m)^e),
    ||sigma_alpha||_1<=b_e min(1,(delta_0 e/m)^(e/2)),  e=|alpha|.   (4)

For e=0 we use 0^0=1. The polynomial dependence on e in b_e, together with the decay in m, is what permits a useful bound on a whole family of components.

## 2. A kernel identity, including its hook-content coefficient

We make explicit the classical character input used in this section. In addition to the highest-weight, semistandard-character and Weyl-dimension facts already stated, we use the alternant expression for the same Schur character:

    s_lambda(x_1,...,x_d)
      =det(x_i^(lambda_j+d-j)) / det(x_i^(d-j)).                     (5)

This is a character identity over characteristic zero. It does not return integral bases, small forms or algorithmic certificates. We now derive the dual Cauchy identity and its coefficient from (5) and the Weyl dimension formula, rather than treating a decomposition with unspecified normalizations as an algorithmic input.

Let lambda have at most d parts. If lambda' is its conjugate partition, put

    N_lambda(m)=dim V_(lambda')(C^m).

This is positive exactly when lambda_1<=m. We claim that, for a square matrix A of order d,

    det(I+A)^m=sum_lambda N_lambda(m) Tr V_lambda(A),
    N_lambda(m)=product_((i,j) in lambda)
                     (m+i-j)/hook_lambda(i,j).                     (6)

The sum has lambda_1<=m and at most d parts. Polynomial representations extend to singular matrices, so both sides are polynomial functions of A.

Here is a determinant proof with the coefficient retained. Multiply product_i(1+x_i)^m by det(x_i^(d-j)), expand each column in powers of x_i, and use Cauchy–Binet. The coefficient of the alternant det(x_i^(lambda_j+d-j)) is

    det_(1<=i,j<=d) binom(m,lambda_i-i+j).                           (7)

The binomial coefficient is zero outside 0,...,m. Write k_i=lambda_i+d-i. For lambda_1<=m these are distinct decreasing integers between 0 and m+d-1. Factoring m!/[k_i!(m+d-1-k_i)!] from row i of (7) leaves the degree-(d-1) polynomials

    (k_i)_(falling d-j) (m+d-1-k_i)_(falling j-1).

Their determinant is a constant times product_(i<j)(k_i-k_j). Indeed, expand those polynomials in 1,k,...,k^(d-1); only distinct powers survive in a determinant, so its degree is at most d(d-1)/2, and it is alternating. At k_i=d-i the original binomial determinant is upper triangular with diagonal one. This determines the constant and gives

    (7)= product_(i<j)(k_i-k_j)
          product_(i=1)^d (m+i-1)!
          / product_(i=1)^d [k_i!(m+d-1-k_i)!].                    (8)

The hook product used to rewrite (8) is

    product_((i,j) in lambda) hook_lambda(i,j)
      =product_i (lambda_i+d-i)!
          / product_(i<j)(lambda_i-lambda_j+j-i).

To see it row by row, the hook lengths in row i are the integers from 1 to lambda_i+d-i with the numbers lambda_i-lambda_j+j-i, j>i, omitted. Moving left along the row increases the hook length by one and by the number of lower rows ending at that column; these are precisely the omitted integers. Also product_(j=1)^lambda_i(m+i-j)=(m+i-1)!/(m+i-1-lambda_i)!. Thus (8) is the hook-content product in (6). Applying this same hook-product identity to the Weyl dimension formula for lambda' in dimension m identifies that product with N_lambda(m). If lambda_1>m, the first row of (7) is zero. Dividing the alternant expansion by its denominator proves (6) on diagonal matrices with distinct eigenvalues, hence on all matrices by polynomial identity.

For a partition lambda with at most r_0 parts let

    X_lambda=Hom(V_lambda(C^g),V_lambda(C^(delta-g))),
    <Z,Z'>=Tr(Z'^*Z).

A rectangular matrix u:C^g -> C^(delta-g) induces an element V_lambda(u) in X_lambda. Use the inherited exterior-tensor model: its natural tensor map takes each pure flag to a pure flag or zero, so it restricts to the flag spans. Composition and adjoints respect these restrictions, giving Tr V_lambda(w^*u)=Tr(V_lambda(w)^*V_lambda(u)). Since <xi(u),xi(w)>=det(I+w^*u), equation (6) gives the exact kernel identity

    <xi(u)^m,xi(w)^m>
      =sum_(lambda_1<=m) N_lambda(m)
                           <V_lambda(u),V_lambda(w)>.              (9)

Terms with more than r_0 parts vanish because the map factors through a space of dimension r_0.

Consequently there is a linear isometric embedding

    Psi:V_m -> direct_sum_(lambda_1<=m) X_lambda,
    Psi(xi(w)^m)=(N_lambda(m)^(1/2)V_lambda(w))_lambda.              (10)

Indeed (9) preserves every Gram matrix of spanning chart vectors, so it preserves every linear relation and defines the claimed isometry. In particular

    <xi(u)^m,y>
       =sum_lambda N_lambda(m)^(1/2)<V_lambda(u),Psi_lambda y>.

We also need uniqueness of the polynomial expansion. For every finite family of Z_lambda,

    sum_lambda <V_lambda(u),Z_lambda>=0 for every u
        implies Z_lambda=0 for every lambda.                       (11)

The spaces X_lambda are pairwise nonisomorphic irreducible representations of U(g) times U(delta-g): they are the tensor products of the dual of V_lambda(C^g) with V_lambda(C^(delta-g)). Their maps to polynomials are conjugate-linear, equivariant and nonzero. Nonzero follows, for example, by evaluating on a rank-r_0 coordinate inclusion/projection and its highest flag. Kernels and intersections of the images are invariant; irreducibility and Schur's lemma therefore prove (11). Applying the argument to conjugate representations removes the harmless conjugate-linearity. This is an algebraic injectivity statement, not a proposed computation over a unitary group.

The same observation gives a dimension estimate. If e=|alpha|, the image of X_alpha is a space of homogeneous degree-e polynomials in t variables, so

    dim X_alpha<=binom(t+e-1,e)<=b_e,
    dim V_(nu(alpha))<=2^t dim X_alpha d_m.                          (12)

For the second inequality apply the Weyl dimension product to the explicit coordinates of nu(alpha). Pairs within the first g or the last delta-g indices contribute dim V_alpha(C^g) dim V_alpha(C^(delta-g))=dim X_alpha. Each remaining pair, written (g+1-i,g+i'), contributes

    (2m-alpha_i-alpha_i'+i+i'-1)/(i+i'-1)
       <=2(m+i+i'-1)/(i+i'-1).

There are t such pairs, and the product of the factors on the right after removing their twos is d_m. This proves (12).

## 3. Rank and operator norm of the highest-weight tensor

Let Y^(i) consist of the vectors y in V_m for which <xi(u)^m,y> is homogeneous of degree i. These are the eigenspaces for the unitary matrices diag(I_g,z I_(delta-g)), |z|=1, and they form an orthogonal direct sum. The chart spans V_m, so its polynomial map is injective. Hence

    dim Y^(i)<=binom(t+i-1,i).

Equation (2) is homogeneous of total degree e in u,u'. It follows that sigma_alpha belongs to Y tensor Y for Y=direct_sum_(i<=e)Y^(i). Since dim Y<=sum_(i<=e)binom(t+i-1,i)=b_e, its tensor rank is at most b_e.

There is also a uniform operator-norm bound. Expand a determinant of a difference by complementary minors. It gives

    D_c(u'-u)=sum ±D(u)D'(u'),

where D ranges over the minors on subsets of the c selected rows and columns and D' is the complementary minor. Distinct minors of u are, up to their exterior signs, distinct coordinates of xi(u). The complementary assignment is one-to-one. Thus this polynomial is <xi(u) tensor xi(u'),tau_c>, where tau_c is a signed sum of tensors e_S tensor e_S' with two orthonormal families. Consequently ||tau_c||_infinity=1, including c=0.

After regrouping factors, product_i tau_(c_i) has operator norm one. By (2) its orthogonal projection onto V_m tensor V_m is sigma_alpha. A tensor product of two orthogonal projections cannot increase the operator norm of the associated matrix, and tensor products multiply operator norms. Therefore

    ||sigma_alpha||_infinity<=1,
    ||sigma_alpha||_F^2<=b_e.                                       (13)

The exterior signs affect the entries of these partial permutation matrices, but not their operator norms. This is why no sum over all determinant terms is needed in (13).

## 4. How increasing the number of columns decreases the norm

Assume e>=1 and put a=alpha_1. Let sigma' be the tensor for the same alpha with a columns instead of m. Its chart polynomial is again D_alpha(u'-u). Apply (10) and (11) in both variables. There is a unique polynomial expansion

    D_alpha(u'-u)
       =sum_(lambda,mu)
          <V_lambda(u) tensor V_mu(u'),Z_(lambda,mu)>.

Only |lambda|+|mu|=e and lambda_1,mu_1<=a occur. The isometries in (10) and uniqueness in (11) give

    ||sigma_alpha||_F^2
       =sum ||Z_(lambda,mu)||_F^2/[N_lambda(m)N_mu(m)],
    ||sigma'||_F^2
       =sum ||Z_(lambda,mu)||_F^2/[N_lambda(a)N_mu(a)].               (14)

No surjectivity of a convenient lattice map is involved: these equalities are ordinary Hilbert-space equalities for the isometric embeddings.

Put q=(a+r_0-1)/(m+r_0-1). For lambda_1<=a the hook factors cancel to give

    N_lambda(m)/N_lambda(a)
        =product_((i,j) in lambda) (m+i-j)/(a+i-j)
        >=q^(-|lambda|).                                           (15)

Indeed 1-a<=i-j<=r_0-1 and the function (m+x)/(a+x) is decreasing on this range, where its denominators are positive. Moreover q<=r_0 a/m<=delta_0 e/m. Equations (14), (15) and the bound (13) for sigma' yield

    ||sigma_alpha||_F^2<=q^e||sigma'||_F^2
                         <=(delta_0 e/m)^e b_e.

Together with (13) this proves the Frobenius bound in (4). The nuclear bound follows from (3) and the rank bound. For the empty partition the tensor is p_(m omega_g) tensor p_(m omega_g), of rank and all three norms equal to one, giving the e=0 case directly.

## 5. One finite orbit set controls all functionals and arguments

The following lemma is the step from a highest-weight tensor to bounds for arbitrary forms. Its finite set is common to all functionals and all pairs of arguments.

**Finite orbit lemma.** Let a compact group G act irreducibly and unitarily on complex spaces X,X' of dimensions d,d'. Let A:X tensor X -> X' be equivariant, let p in X' be a unit vector and put sigma=A^*p. There is a set N in G with

    |N|<=d'^2+2d^2+1

such that every functional u on X' and every y,y' in X satisfy

    |u(A(y tensor y'))|
      <=(d'/d)||sigma||_1 max_(gamma in N)|u(gamma p)|
                                     ||y|| ||y'||.                  (16)

To prove it, take sigma=sum_i s_i a_i tensor b_i as in (3). Haar averages of the following three Hermitian operators are scalars by Schur's lemma:

    <.,gamma p>gamma p,
    sum_i s_i <.,gamma a_i>gamma a_i,
    sum_i s_i <.,gamma b_i>gamma b_i.

Their traces determine the averages as I_(X')/d', ||sigma||_1 I_X/d and ||sigma||_1 I_X/d. These triples lie in a real vector space of dimension d'^2+2d^2. Their compact orbit has its average in its convex hull. Caratheodory's theorem gives nonnegative numbers x_gamma, summing to one, on a set N of the stated size, for which all three averages are exactly those finite convex combinations. Recall why the cardinality depends only on dimension: an affine dependence among more than D+1 points permits a change of coefficients that preserves their convex combination and makes at least one coefficient zero; repetition reduces to D+1 points. Compactness ensures that the convex hull contains the average.

The first identity gives

    u(A(y tensor y'))=
       d' sum_gamma x_gamma u(gamma p)
                               <A(y tensor y'),gamma p>.

Equivariance and the singular value decomposition express the last pairing as sum_i s_i<y,gamma a_i><y',gamma b_i>. Weighted Cauchy–Schwarz and the other two averaging identities bound its averaged absolute value by ||sigma||_1||y||||y'||/d. This proves (16).

The elements of N and their weights may be real or complex quantities of no asserted effective height. The lemma is not a finite search prescription. Later algorithms use exact inequalities of written forms; the existence and size of N permit a simultaneous probabilistic estimate without computing N.

## 6. The integral filtered space of forms

We record exactly how (16) interacts with the actual lattice. Let nu!=0 be any shape for which the preceding chapter gives a weak Weyl filtration of V_nu tensor V_nu. Put Sigma=L_nu(U), B=Sigma tensor Sigma, and let B_(<=alpha) be the actual saturated filtered section. Write varpi_alpha for a weight-preserving O-linear projection of B onto that section; these are acquired by the predecessor's integral HNF construction. They are not assumed orthogonal.

Let Sigma_alpha=L_(lambda(alpha))(U), with its induced metric and its complex unit flag vectors P_(alpha,v). Define

    iota_alpha(u)=u R_alpha,
    epsilon_alpha>=||sigma_alpha||_1 dim V_(lambda(alpha))/dim V_nu.

For all bilinear forms set theta_alpha(u)=2u R_alpha varpi_alpha. If each R_alpha has a definite sign under exchanging factors, restrict to the positive signs to obtain symmetric forms and instead set

    theta_alpha(u)(x,y)
       =(u R_alpha varpi_alpha)(x tensor y+y tensor x).              (17)

These data have the following three properties, which are the definition of a filtered space of forms needed later.

1. Every form in the chosen space has a unique sum sum_alpha iota_alpha([F]_alpha).
2. If chi is O-valued on Sigma_alpha, then theta_alpha(chi) is O-valued on Sigma. Its alpha-component is 2chi, and every earlier component is zero. More generally theta_alpha(u)-2iota_alpha(u) has only components later than alpha.
3. At every place v there is a finite Z_(alpha,v) in P_(alpha,v), of at most 4 max(dim V_nu,dim V_(lambda(alpha)))^2 points, such that

       ||iota_alpha(u)||_v
          <=epsilon_alpha max_(z in Z_(alpha,v))|u(z)|.             (18)

Here the norm of a real bilinear form is its operator norm in the induced metric, equivalently its largest singular value. For a symmetric form it is the least c with -cT_v<=F<=cT_v.

The first property is the already proved rational decomposition. For the second, the elementary integral comparison map agrees with R_alpha on B_(<=alpha). Thus chi R_alpha varpi_alpha is O-valued on B. Since varpi_alpha is the identity on its filtered section, the claimed difference vanishes on that section and hence has only later components. In the symmetric case exchanging factors preserves every constituent; symmetrization gives exactly the same conclusion and the factor two in (17). In particular theta_alpha is injective. This is an assertion about actual integral forms; it does not assert that iota_alpha itself preserves integrality.

For the third property apply (16) to U(delta), V_nu, V_(lambda(alpha)), R_alpha and its unit highest flag. The orbit points are unit flags. The cardinality bound follows from d'^2+2d^2+1<=4 max(d,d')^2. Equivariant metric transport proves the same assertion for the written metric at every place.

## 7. Explicit weights for rectangular squares

Return to Sigma_m and its labels. Put e_*=4t+8. For each alpha of size e choose a power of two epsilon_alpha in

    [B_alpha,4B_alpha],
    B_alpha=2^t b_e^2 min(1,(delta_0 e/m)^(e/2)).                    (19)

For e=0 the final factor is one. Equations (4) and (12) show that (19) satisfies the lower bound for epsilon_alpha in Section 6. Thus its even-size labels give the symmetric filtered space with literal integral correction maps (17).

When m=2j, define

    w_alpha=epsilon_alpha                 if |alpha|<e_*,
    w_alpha=(3j)^t epsilon_alpha          if |alpha|>=e_*.

Let P_j consist of the nonempty even-size labels with alpha_1<=2j. The following estimates hold with the exponential threshold

    m=2j>=2^(delta^2):

    sum_(alpha in P_j, |alpha|=e) w_alpha
         <=exp(delta^2 e)m^(-e/8)       for 2<=e<=m^(1/4),
    sum_(alpha in P_j, |alpha|=e) w_alpha
         <=m^(2delta^2)                 for e>=2.                   (20)

The exponent delta^2 in the lower bound on m is essential to the stated proof. A hypothesis m>=2 delta^2 would not supply the estimates used here.

Here is a proof with elementary bounds. Since r_0<=t, a partition of e with at most r_0 parts is determined by its last t-1 parts, so there are at most (1+e)^(t-1) possibilities. Also b_e<= (1+e)^t. Therefore

    sum_(|alpha|=e) epsilon_alpha
       <=x_e min(1,(delta_0 e/m)^(e/2)),
    x_e=2^(t+2)(1+e)^(3t-1).                                      (21)

For e>=2, log 2<=e/2 and log(1+e)<=2e/3. The latter follows because log(1+x)/x decreases for x>0 and log 3<4/3. Consequently

    log x_e+(e/2)log delta_0
       <=e[(5/2)t+1/3+(1/2)log delta_0]
       <=delta^2 e.                                                (22)

For the final inequality use t<=delta^2/4, delta_0<=delta/2 and log delta_0<=delta_0-1; the resulting difference is positive already for delta>=2. If e<=m^(1/4), the small factor in (21) is at most delta_0^(e/2)m^(-3e/8). Equations (21) and (22) bound the epsilon sum by exp(delta^2 e)m^(-3e/8).

Now m>=2^(delta^2)>=2^(4t), so (3/2)^t<=m. For e>=e_*, one has

    (3j)^t=(3/2)^t m^t<=m^(t+1)<=m^(e/4).

For e<e_* no extra factor occurs. In either case this proves the first inequality of (20).

For the coarse bound, every label has e<=delta_0 m and 1+delta_0 m<=m^2. Thus (21), without its minimum factor, gives

    sum_(|alpha|=e) w_alpha
      <=(3j)^t x_e
      <=4·3^t m^(7t-2)
      <=m^(7t-1)
      <=m^(2delta^2).

Here 4·3^t<=2^(4t)<=m for t>=1. This proves the second inequality. All these bounds also hold when the relevant set is empty, including odd e.

## 8. A finite bound for the low-component projection

Let S be the real space of symmetric forms on Sigma_m at a place v. Its rational form is the corresponding E-space. Define

    S_e={F:[F]_alpha=0 for every |alpha|<e},
    pr_* X=sum_(|alpha|<e_*) [X]_alpha R_alpha.                      (23)

Only even-size labels occur. The empty label is the only one with size below two. Thus S_2 consists precisely of forms vanishing on every flag power, and the kernel of pr_* is S_(e_*). Indeed the empty constituent is V_(2m omega_g), spanned by the squares of flag powers, over E and over the complexification at every place. Vanishing on it is exactly the vanishing of the empty component.

The corresponding vector statement also remains exact: if 0!=y in V_m(E) satisfies R_alpha(y tensor y)=0 for every nonempty even-size label, the odd components vanish automatically by antisymmetry. Thus y tensor y lies in the Cartan constituent. The predecessor's contraction proof then gives y=z xi^m over E with xi decomposable, and identifies its actual saturated line with (wedge^g(U intersect supp(xi)))^(tensor m). This is a recognition theorem for an already supplied y.

There is a finite set Z_v^(2) of pairs of complex unit vectors in Sigma_(m,v) with

    ||pr_* X||_v
       <=2^(3t+3e_*) max_((z,z') in Z_v^(2)) |X(z,z')|.             (24)

In particular its constant is 2^O(delta^2), independent of m. The set works for every X, not just for squares or positive forms.

For each alpha with |alpha|<e_*, take the common finite set N_alpha from Section 5 and a singular value decomposition sigma_alpha=sum_i s_i a_i tensor b_i. Include all pairs (gamma a_i,gamma b_i) for gamma in N_alpha in Z_v^(2). Write B_0 for the maximum on the right of (24). Orthogonality of the constituent maps implies

    R_beta((gamma tensor gamma)sigma_alpha)
       =0                              if beta!=alpha,
       =Pi_alpha gamma p_(nu(alpha))   if beta=alpha.

Hence

    Pi_alpha |[X]_alpha(gamma p_(nu(alpha)))|
       =|X((gamma tensor gamma)sigma_alpha)|
       <=||sigma_alpha||_1 B_0.

Apply (16), then (12), and finally (3) and the rank bound in (4). For e=|alpha| the result is

    ||[X]_alpha R_alpha||_v
       <=2^t b_e ||sigma_alpha||_1^2 Pi_alpha^(-1) B_0
       <=2^t b_e^2 B_0.                                            (25)

There are at most 2^(e_*) partitions with size below e_*, and b_e<=2^(t+e_*) in this range. Summing (25) proves (24). Thus the norm of the projection is controlled without paying the possibly small Pi_alpha separately: its inverse cancels against the squared nuclear norm.

A useful consequence concerns genuine squares. Let X=sum_l a_l u_l^2 with a_l>=0 and real linear functionals u_l. Let Z_v^(1) be the union of the two entries of the pairs in Z_v^(2). Cauchy–Schwarz gives

    |X(z,z')|
       <=[sum_l a_l|u_l(z)|^2]^(1/2)
          [sum_l a_l|u_l(z')|^2]^(1/2).

Consequently

    ||pr_*(sum_l a_l u_l^2)||_v
       <=2^(3t+3e_*) max_(z in Z_v^(1))
                                     sum_l a_l |u_l(z)|^2.         (26)

These unit test vectors need not be flags. Equation (26) is a norm estimate for a supplied sum of squares. It does not produce square roots, find small functionals, or establish a randomized improvement step.

## 9. Even columns and the norm of the Cartan square

Assume m=2j. Write Sigma'=Sigma_j, with metric T' and complex unit flag set P'_v; let P_v be that for Sigma_m. The predecessor's actual saturation result gives

    Sigma_m subset Sigma' tensor Sigma'

as a saturated submodule consisting of symmetric tensors. In particular an integral form on the tensor product restricts to the actual Sigma_m.

Let R'_empty be the orthogonal projection V_j tensor V_j -> V_m, with its literal Cartan normalization. For a functional u on V_m put iota_0(u)=u R'_empty. Then iota_0 is injective, and

    P_v={p' tensor p':p' in P'_v},
    iota_0(u)(p',p')=u(p' tensor p').                               (27)

The equality of the flag sets includes phases: every complex number of modulus one has a square root. It is a statement about norming sets, not an extraction of a field square root in E.

There is a finite Z_v in P_v, common to all real functionals u at v, for which

    ||u||_(P_v)<=||iota_0(u)||'_v
                    <=2^t max_(z in Z_v)|u(z)|,                    (28)

where ||u||_(P_v)=sup_(p in P_v)|u(p)|. For the first inequality, a real symmetric form F satisfies |F(z,z)|<=||F||'_v T'_v(z,bar z) on complex vectors, by diagonalizing its real symmetric matrix. Apply this to (27). For the second, apply Section 5 to the map R'_empty. Its highest tensor is p_(j omega_g) tensor p_(j omega_g), of nuclear norm one. Equation (12), with j in place of m and empty alpha, gives d_(2j)/d_j<=2^t. This proves (28).

Equations (24), (26) and (28) provide the low-part and square-related estimates needed later. They keep the distinction between the norm on all vectors and the smaller set of flag evaluations.

## 10. One cardinality budget and the exact arithmetic cost

For the rectangular-square application, all finite sets above may be given a common cardinality bound n_Z with

    log n_Z=O(delta^2 log(2delta m)).

For example put D_max=(1+2m)^(delta(delta-1)/2), which bounds every representation dimension used in the rectangular-square discussion. The orbit sets in Section 6 and Section 9 have at most 4D_max^2 points. For (24), there are at most 2^(e_*) labels, at most D_max singular vectors per label, and at most 4D_max^2 group elements per label. Including both entries for (26), one may take

    n_Z=2^(e_*+3) D_max^3.                                         (29)

The stated logarithmic estimate follows from e_*=4t+8=O(delta^2). This n_Z is an explicit integer bound; the underlying points are not claimed to have rational or bounded-height coordinates.

Let beta be the complete original encoding length of U and its metric. With l=2m and B=(1+l)^(C_0 delta^2), the predecessor acquires the actual compact lattices, Grams, maps R_alpha, component maps, and weight-preserving integral projections in time and output size (B beta)^C for absolute constants. Equations (17), (23) and the Cartan map in Section 9 use only compositions, sums and restrictions of those acquired matrices. Their denominators are retained. Integral forms are tested on the actual coefficient ideals.

The numerical constants in (19)–(29) are equally effective within this budget. Enumerate the at most (m+1)^r_0 labels, compute b_e by integer arithmetic, and form the rational square B_alpha^2. Comparing it with squared powers of two selects epsilon_alpha exactly, with a factor at most two if desired and therefore within the permitted factor four. This avoids decisions based on numerical logarithms or square-root approximations. The logarithms of the sizes and denominators of these rational expressions are polynomial in delta,m and their encoding lengths, hence in B. The same is true of w_alpha and n_Z.

The hook-content spaces, singular value decompositions, Haar averages and Caratheodory points were used to prove inequalities. None is an unpriced algorithmic output. In particular there is no claim that numerical quadrature, sampling a unitary orbit, or expanding an ambient tensor of exponential size is part of the construction. No bit bound for a future sampled or improved form is inferred from these bounds; that must be supplied by the algorithm producing it.

## 11. What has been completed, and what remains

The exact chart kernel now has its hook-content coefficients. It yields the tensor rank and nuclear estimates (4), which yield finite common norming sets for each component. The elementary integral comparison maps turn those estimates into a filtered space of forms with genuine O-valued correction maps. The explicit weights satisfy (20) under m>=2^(delta^2), and the low-component and even-column maps satisfy (24), (26) and (28).

This proves the quantitative flag-tensor part of the construction. The finite sets are used only through their uniform cardinality and norm bounds. The next unit must still prove the relevant rounding procedure, use these estimates to construct and improve small integral forms, and charge its success probabilities and original-height costs. The general square-root step of the primary Section 21.6 and the full Approx/Find development are not asserted here.

## 12. Provenance

This chapter develops the complete operative arguments of Sections 21.2–21.5 of the primary Quasi-polynomial quantum algorithms for lattices. It also states the exact filtered-space interface from Definition 19.4, the weighted-sum target (16.5), and the power-of-two convention used in (19). The kernel calculation adds an explicit derivation of the source's dual Cauchy and hook-content identity; the predecessor supplies the actual flag lattices, normalized maps, tensor-square decomposition and flag-power converse.

The [primary paper](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf) is pinned at formal-math commit 487d55985d80f85f6b749248c513ec43eae38336. The readable extraction used for this development has SHA-256 bf9ab4e627ab14acbbdc19a1b67fed12251549a4df33df71af1dbc09a6f23729. The immediate predecessor is [Integral Pieri maps and equations for flag powers](INTEGRAL_PIERI_MAPS_AND_FLAG_POWER_EQUATIONS.md); its independently reviewed source has SHA-256 85510dbe157793089cc266037f3b7f04ebd79dcb9df602def4ab49251d1344c4.

This is a working proof chapter. Its development and review used analytical arguments and static source checks; no mathematical program, numerical experiment, test or build was run.
