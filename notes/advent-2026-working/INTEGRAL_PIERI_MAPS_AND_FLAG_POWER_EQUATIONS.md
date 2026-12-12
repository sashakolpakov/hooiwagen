# Integral Pieri maps, weak Weyl filtrations and equations for flag powers

**Alexander Kolpakov — Advent 2026**

**WORKING CHAPTER 21 — 10 December 2026.** This chapter supplies the next algebraic part of the canonical-filtration construction. It constructs integral comparison maps, proves their exact norm bounds, acquires their rational matrices in compact coordinates, and proves the quadratic equations that recognize powers of exterior products. It does not yet construct the small integral forms needed by the canonical-filtration algorithm. In particular, the quantitative tensor-square error estimates, randomized form improvement and the `Find` algorithm remain subsequent work.

The two preceding chapters prove determinant geometry and the sampling interface, and then construct actual flag lattices and integral-certificate verification. Here “actual” continues to mean the written arithmetic module with its induced metric. A rational representation decomposition will not be substituted for an integral lattice decomposition. The quantum sampling subroutine is not called in this chapter: the constructions proved here are deterministic exact arithmetic that later sampling and rounding algorithms will use.

## 1. Conventions and the representation foundations

Let E be the totally real coefficient field, O its ring of integers, and U=direct_sum_a a_a e_a an actual O-lattice of native rank delta, with positive definite E-valued form h. Fractional ideals, field elements and maps use the encodings of the preceding chapter. All universal representation maps below are first defined over Q in the displayed basis e_1,...,e_delta, and then extended to E. At a real place they carry the exterior and tensor metrics induced by h.

A shape mu=(mu_1>=...>=mu_delta>=0) has l=mu_1 columns. Their heights are listed from right to left, increasingly. Write omega_g=(1,...,1,0,...,0), with g ones, and epsilon_S=sum_(a in S) epsilon_a. The space T_mu is the tensor product of the exterior powers corresponding to the columns. Its highest flag tensor is p_mu=tensor_i e_[c_i], of norm one in the standard metric. Let V_mu be the span of its GL_delta orbit, and let pr_mu be the orthogonal projection of T_mu onto V_mu. The actual lattice is L_mu(U)=T_mu(U) intersect V_mu(E).

For weights of the same total size, sigma<=mu means sum_(a<=j) sigma_a<=sum_(a<=j) mu_a for every j. Every weight of T_mu is at most mu, and its weight-mu space is the single line Q p_mu: in each exterior factor the first c_i indices maximize every initial partial sum. In particular V_mu is the unique constituent of T_mu with highest weight mu.

We use the following precise classical representation foundations. The irreducible flag representation, its semistandard character and its Weyl dimension formula were stated in the preceding chapter. We also use complete reducibility of polynomial GL representations in characteristic zero, the existence of a highest-weight vector in every nonzero constituent, and Schur's lemma. Complete reducibility can here be obtained by taking invariant orthogonal complements for the unitary group and using its Zariski density. Finally, we use the Littlewood–Richardson multiplicity rule in the following form: the multiplicity of V_lambda in V_nu tensor V_nu' is the number of semistandard tableaux P of shape nu' and weight lambda-nu for which every right-to-left column prefix nu+sum_(j<=i) epsilon_(P_j) is a shape. The one-column case is Pieri's rule: V_(mu+epsilon_S) occurs once in V_mu tensor wedge^c when |S|=c and mu+epsilon_S is a shape. These are representation-theoretic foundations, not algorithms returning integral bases or small forms. All integral comparisons, normalizations, operator bounds and matrix algorithms used below are proved here.

For reference, put

    d_ab(mu)=mu_a-mu_b+b-a,
    n_mu=dim V_mu=product_(a<b) d_ab(mu)/(b-a),
    D(mu)=product_(a<b) d_ab(mu)=n_mu product_(j=1)^(delta-1) j!.       (1)

There is no assumption that the rational projection pr_mu preserves L_mu or the ambient lattice. Its adjoint is nevertheless equivariant. Indeed tensor representations satisfy rho(g)^*=rho(g^t); taking adjoints in an intertwining identity and replacing g by g^t proves that the adjoint intertwines too. Thus AA'^* is a scalar whenever A,A' have the same irreducible target and the same source. Orthogonality and operator norms of universal equivariant maps are independent of the real place and of h. An invertible change from an orthonormal basis to the written basis carries the standard induced metrics to those of h and commutes with every equivariant map. This observation is a proof of metric transport, not a replacement of the written Gram matrix by a different one.

## 2. What a weak Weyl filtration asserts integrally

Exterior multiplication, exterior comultiplication and permutations of tensor factors are defined over Z. Comultiplication sends e_S to the signed sum over disjoint partitions of S of the specified sizes. Tensor products and compositions of these operations, with an overall sign, will be called elementary natural maps. They carry the corresponding actual O-modules into one another, including their fractional coefficient ideals.

Let X=V_nu tensor V_nu' inside T=T_nu tensor T_nu'. Suppose a finite ordered set A indexes shapes lambda_alpha, nonzero equivariant maps R_alpha:X->V_(lambda_alpha), and elementary natural maps pi_alpha:T->T_(lambda_alpha). A weak Weyl filtration means that x->(R_alpha x)_alpha is a rational isomorphism and that

    pi_alpha=R_alpha on X_(<=alpha),
    X_(<=alpha)=intersection_(beta>alpha) ker R_beta.                  (2)

Let B=T(U) intersect X(E), B_(<=alpha)=B intersect X_(<=alpha)(E), and B_(<alpha)=B_(<=alpha) intersect ker R_alpha. These are actual saturated submodules, and (2) gives an injection

    B_(<=alpha)/B_(<alpha) -> L_(lambda_alpha)(U).                     (3)

Its image has full rank and finite index. It need not be the entire target lattice. All index information remains in the acquired image of the actual map. The tensor product of the two actual Weyl lattices equals B: each Weyl lattice is a saturated direct summand of its ambient O-module, so adapted splittings in the two factors prove the assertion by distributing their tensor product.

Here is a useful criterion, with its integral conclusion included. Assume that R_alpha R_beta^*=0 for alpha!=beta and that the common kernel of the R_alpha is zero. Assume also that lambda_beta<lambda_alpha in strict dominance implies alpha<beta. Finally assume that pr_(lambda_alpha) pi_alpha-R_alpha is a linear combination of R_gamma with gamma>alpha and lambda_gamma=lambda_alpha. Then (2) holds.

To prove this, Schur's lemma gives R_alpha R_alpha^*=Pi_alpha I with Pi_alpha>0. The spaces I_alpha=im R_alpha^* are mutually orthogonal, span X by the common-kernel hypothesis, and R_alpha maps I_alpha onto its target, multiplying norms by sqrt(Pi_alpha). It vanishes on all the other I_beta. Consequently X_(<=alpha)=direct_sum_(beta<=alpha) I_beta and the decomposition in (2) is an isomorphism.

For integrality fix beta<=alpha. The last hypothesis gives pr_(lambda_alpha) pi_alpha=R_alpha on I_beta. If pi_alpha(I_beta) is nonzero, it is an irreducible representation with highest weight lambda_beta inside T_(lambda_alpha), so lambda_beta<=lambda_alpha. A strict inequality would force alpha<beta, contrary to the choice of beta. Equality therefore holds. There is only one copy of V_(lambda_alpha) in T_(lambda_alpha), by the highest-weight-line observation in Section 1. Thus pi_alpha(I_beta) is already in that copy and pi_alpha=R_alpha on I_beta. Summing proves (2) and then (3). The same orthogonal decomposition and the same numbers Pi_alpha work at every place.

This is weaker than an integral direct-sum decomposition into Weyl modules, and precisely strong enough for later successive rounding. It has not rounded any form or acquired any certificate.

## 3. An explicit integral Pieri map

Fix a shape mu and a c-element subset S of {1,...,delta} such that mu'=mu+epsilon_S is a shape. For 1<=i<=mu_1+1 put h_i=#{a:mu_a>=i}, s_i=#{a in S:mu_a=i-1}, and h_0=delta. The indices in S with mu_a=i-1 must be the first s_i indices in the interval h_i+1,...,h_(i-1), because mu' is decreasing. The column heights of mu' are therefore h_i+s_i, with zero exterior factors interpreted as the coefficient field.

Comultiply wedge^c into tensor_i wedge^(s_i), and wedge its i-th output into the wedge^(h_i) factor of T_mu. Permute factors to the right-to-left column convention. This constructs an elementary natural map pi_(mu,S):T_mu tensor wedge^c -> T_mu'. Choose its overall sign so that

    pi_(mu,S)(p_mu tensor e_S)=p_mu',
    W_(mu,S)=pr_mu' pi_(mu,S)|_(V_mu tensor wedge^c).                 (4)

The normalization is possible with coefficient exactly one. In the comultiplication of e_S, a nonzero resulting tensor has weight mu'. The only ambient tensor of that weight is p_mu', up to sign, and it occurs only for S_i={h_i+1,...,h_i+s_i}. Thus exactly one term contributes. The integral map pi, rather than an arbitrary rescaled intertwiner, fixes the normalization in (4).

We now prove the exact operator norm:

    W_(mu,S) W_(mu,S)^*=Pi_S(mu) I,
    Pi_S(mu)=product_(a<b, a notin S, b in S) d_ab(mu)/(d_ab(mu)-1).  (5)

Every denominator in (5) is positive. If a<b, a notin S and b in S, the shape condition implies mu_a>mu_b, hence d_ab(mu)>=b-a+1.

By the multiplicity-one part of Pieri's rule, choose an isometric equivariant embedding Phi:V_mu'->V_mu tensor wedge^c and write W=x Phi^*. If w=Phi(p_mu'), normalization (4) gives 1=x<p_mu tensor e_S,w>. Set kappa(mu,S)=|<p_mu tensor e_S,w>|^2. We must prove kappa=1/Pi_S. The proof is induction on max S, simultaneously in mu and delta; the empty set gives both quantities one.

First reduce to delta=max S=i_0. Let V^- be the span of p_mu under GL_(i_0) acting on the first i_0 coordinates. Wedging the fixed remaining indices into exterior factors of height greater than i_0 identifies it isometrically with the flag representation of shape (mu_1,...,mu_(i_0)). A highest-weight vector for this smaller Pieri summand is also highest weight for GL_delta. Indeed the raising matrix E_ab with b>i_0 annihilates wedge^c of the first i_0 coordinates. For a weight sigma of V^- and j>=i_0, the first j coordinates of sigma and mu have the same sum. With j=max(a,i_0)<b, the weight sigma+epsilon_a-epsilon_b would violate dominance by mu, so E_ab annihilates V^- as well. The smaller and larger normalized highest vectors agree up to sign. Both kappa and the product Pi have consequently reduced to the smaller dimension.

We may now assume delta in S. Let S^c be its complement and write Phi(y)=sum_A Phi_A(y) tensor e_A. Compose Phi tensor 1 with exterior multiplication to obtain

    Psi:V_mu' tensor wedge^(delta-c) -> V_mu tensor wedge^delta.

Its target is irreducible of shape mu+omega_delta. Its scalar Psi Psi^* has trace sum_A Tr(Phi_A Phi_A^*)=Tr(Phi^*Phi)=n_mu'. Therefore Psi Psi^*=(n_mu'/n_mu)I. The vector Psi^*(p_mu tensor e_[delta]) is highest weight of shape mu+omega_delta=mu'+epsilon_(S^c), has norm squared n_mu'/n_mu, and its coefficient at p_mu' tensor e_(S^c) equals, up to sign, the coefficient defining kappa(mu,S). Hence

    kappa(mu,S)=kappa(mu',S^c) n_mu'/n_mu.                            (6)

The complement has maximum less than delta, so induction applies. If a in S,b notin S then d_ab(mu')=d_ab(mu)+1; in the opposite membership case it is d_ab(mu)-1. Formula (1) gives

    n_mu'/n_mu=product_(a<b,a in S,b notin S)(d_ab+1)/d_ab
                 *product_(a<b,a notin S,b in S)(d_ab-1)/d_ab.

The first product cancels the induction formula for kappa(mu',S^c). Equation (6) leaves the reciprocal of (5), completing the proof. No isometric embedding Phi has to be computed: it was used only in the proof of the rational scalar (5).

## 4. Why compositions do not accumulate an uncontrolled norm

A semistandard tableau P of shape nu' has right-to-left columns P_1,...,P_l of heights c_1<=...<=c_l. It is nu-dominant if nu^(i)=nu+sum_(j<=i) epsilon_(P_j) is a shape for every i. Put Pi(P)=product_i Pi_(P_i)(nu^(i-1)). Then

    Pi(P)<=D(nu),
    log Pi(P)<=(1+log delta) sum_i min(c_i,delta-c_i).                 (7)

Here is the telescoping argument, including the comparison that makes it work. Put d_a(mu)=product_(b>a) d_ab(mu) and Psi_S(mu)=product_(a notin S) d_a(mu). The numbers d_a decrease with a and are at least one. Direct cancellation shows Pi_S(mu)=Psi_S(mu)/Psi_S(mu+epsilon_S). If S' is a column to the left of S in a semistandard tableau, its entries are componentwise no larger, and its length is no smaller. Thus the complement of S' has fewer elements and its j-th element is at least the j-th element of the complement of S. It follows that Psi_S'(mu)<=Psi_S(mu).

Insert these inequalities between consecutive terms of the product defining Pi(P). Everything telescopes to at most Psi_(P_1)(nu), which is at most D(nu). For the second bound use log(d/(d-1))<=1/(d-1)<=1/(b-a) in (5). Summing for a fixed a or for a fixed b is at most 1+log delta. Summing by the smaller of the two membership classes gives the stated min(c_i,delta-c_i) bound. Formula (7) is uniform over all real metrics on U and does not involve the condition number of its written Gram.

## 5. A complete weak Weyl filtration of a tensor product

Let A(nu,nu') be the nu-dominant semistandard tableaux of shape nu', and lambda(P)=nu+weight(P). Order these labels by decreasing lexicographic lambda; for equal lambda, use decreasing right-to-left column lexicographic order on tableaux. Within tableaux of a fixed weight write Q<P if, at the first differing column, epsilon_(Q_i) is lexicographically smaller than epsilon_(P_i). This latter order refines the prefix-dominance order.

For P compose the elementary maps pi_(nu^(i-1),P_i), leaving the remaining columns untouched, to get pi_P:T_nu tensor T_nu'->T_lambda. Put tilde R_P=pr_lambda pi_P on X=V_nu tensor V_nu'. Let M_lambda=Hom_GL(X,V_lambda). Its positive inner product is defined by AA'^*=<A,A'>I, equivalently <A,A'>=Tr(AA'^*)/dim V_lambda. Define tau_A(x)=<A(p_nu tensor x),p_lambda>.

The preceding chapter constructed actual semistandard vectors b_Q with leading ambient term e_Q and only higher prefix-dominance terms thereafter. For fixed P let M_(<P) consist of the A in M_lambda such that tau_A(b_Q)=0 for all semistandard Q>=P of weight lambda-nu. Define R_P to be the component of tilde R_P orthogonal to M_(<P). This is rational orthogonal projection in a written finite-dimensional Hom space, not an assumption that an integral orthogonal projection exists.

We prove the triangular assertions that identify this map and its norm. Let W be the restriction to X of the composition of the normalized Pieri maps W_(nu^(i-1),P_i), acting first on V_nu tensor T_nu'. For A equal either to W or to tilde R_P,

    tau_A(b_P)=1, and tau_A(b_Q)=0 unless Q<=P.                       (8)

To see this first use an ambient column tensor e_Q. After i steps its processed part has weight nu+sum_(j<=i) epsilon_(Q_j), inside T_(nu^(i)). It is zero unless that weight is at most nu^(i). At Q=P every processed leading flag maps to the next leading flag with coefficient one by (4). The triangular expansion of b_Q, and the fact that column lexicographic order refines prefix dominance, then prove (8).

For the nu-dominant tableaux of weight lambda-nu, the matrix tau_(tilde R_P)(b_Q) is unitriangular. These maps are independent. The stated Littlewood–Richardson multiplicity formula says that their number is dim M_lambda, so they form its entire basis. Moreover those with P'<P span M_(<P): for the reverse inclusion, in a nonzero sum of tilde R_P' take the largest label with nonzero coefficient and evaluate at its b_P'; equation (8) detects exactly that coefficient. It follows that R_P is the unique map satisfying

    R_P perpendicular to M_(<P),
    tau_(R_P)(b_P)=1, and tau_(R_P)(b_Q)=0 for Q>P.                  (9)

Both W and tilde R_P have the evaluations in (8), so their difference belongs to M_(<P). Thus R_P is also the orthogonal component of W. Before restricting its domain, the composition of the Pieri maps has operator scalar Pi(P): multiply (5) backwards through the composition. Restricting to V_nu tensor V_nu' inserts an orthogonal projection in the domain and cannot increase that scalar. Therefore

    R_P R_P^*=Pi_P I,     0<Pi_P<=Pi(P)<=D(nu).                     (10)

Gram–Schmidt in the Hom basis makes the R_P nonzero and mutually orthogonal for equal lambda; distinct irreducible targets are automatically orthogonal. Their common kernel is zero, since a nonzero constituent of that kernel would admit a map to its irreducible target, whereas the constructed maps form every Hom space. The required dominance ordering in Section 2 follows from decreasing lexicographic lambda. Finally tilde R_P-R_P is a combination of the earlier tableaux P'<P for the same lambda, which are later in the ordered label set A. The criterion of Section 2 now proves the weak Weyl filtration, including its actual integral quotient maps (3).

There are at most dim V_nu' labels, because they are semistandard tableaux of that shape. Each lambda<=nu+nu', so lambda_1<=nu_1+nu'_1. Equations (7) and (10) are the promised uniform bounds. They do not assert that dim V_nu alone bounds every Pi_P: the factor product_(j<delta) j! in D(nu) has been retained.

## 6. Rectangular tensor squares: explicit labels and maps

Fix 0<g<delta and m>=1. Put V_m=V_(m omega_g), and r_0=min(g,delta-g). The labels are partitions alpha with at most r_0 parts and alpha_1<=m. If c_1>=c_2>=... are their column lengths, pad this sequence with zeros to length m. Set

    nu(alpha)=sum_(i=1)^m (omega_(g-c_i)+omega_(g+c_i)).              (11)

In coordinates this is (2m-alpha_g,...,2m-alpha_1,alpha_1,...,alpha_(delta-g)), with missing parts zero. These shapes are distinct. Order the labels by increasing |alpha|=sum_j alpha_j, and within equal size by decreasing lexicographic nu(alpha).

For 0<=c<=r_0 define an elementary natural map

    pi_c:wedge^g tensor wedge^g -> wedge^(g-c) tensor wedge^(g+c),
    pi_c(xi tensor xi')=(-1)^(c(g-c)) sum xi_(1) tensor (xi_(2) wedge xi'),

where xi->sum xi_(1) tensor xi_(2) is comultiplication into degrees g-c and c. Apply pi_(c_i) to the i-th factors of the two copies of T_(m omega_g), regroup the output factors, and call the result pi_alpha. Put R_alpha=pr_(nu(alpha)) pi_alpha on V_m tensor V_m. This definition is not multiplied by an unknown representation-theoretic scalar.

We will prove that these maps have orthogonal images of their adjoints, zero common kernel, the integral weak-filtration property, and

    R_alpha(y tensor x)=(-1)^|alpha| R_alpha(x tensor y).

The empty partition is the Cartan component: its image is V_(2m omega_g), embedded in V_m tensor V_m, and R_empty is orthogonal projection onto it. These assertions will follow from an explicit polynomial calculation rather than an imported rectangular tensor-square decomposition.

## 7. A chart calculation with its exact coefficient

For a matrix u with rows g+1,...,delta and columns 1,...,g, put gamma_u=I+sum u_ba E_ba and xi(u)=gamma_u e_[g]. Then gamma_u gamma_w=gamma_(u+w). The xi(u)^m span V_m: their span contains a Zariski-open part of the flag orbit, hence the whole orbit span. Write D_c(u) for the minor in rows g+1,...,g+c and columns g-c+1,...,g, with D_0=1, and

    D_alpha(u)=product_i D_(c_i)(u)
              =product_(c=1)^(r_0) D_c(u)^(alpha_c-alpha_(c+1)).

With sigma_alpha=R_alpha^* p_(nu(alpha)), the exact identity is

    <xi(u)^m tensor xi(u')^m,sigma_alpha>=D_alpha(u'-u).              (12)

Work first over the reals; polynomial identities then extend to any characteristic-zero field. The left side factors into the pairings of pi_c(xi(u) tensor xi(u')) with e_[g-c] tensor e_[g+c]. Equivariance and gamma_u^t p=p remove the common gamma_u and reduce to pi_c(e_[g] tensor xi(w)), w=u'-u. In comultiplying e_[g], only the term e_[g-c] tensor e_{g-c+1,...,g} contributes to this coordinate. The wedge with xi(w) contributes (-1)^(c(g-c)) D_c(w), canceling the sign in pi_c. Each factor is exactly D_c(w); their product proves (12), including all repeated column lengths. In particular sigma_alpha is nonzero.

We next prove that every highest-weight vector of V_m tensor V_m is a scalar multiple of one of these sigma_alpha. Complexify the standard real bilinear pairing for the following polynomial argument. A highest-weight vector sigma determines

    Q(u,u')=<xi(u)^m tensor xi(u')^m,sigma>,

a polynomial of degree at most m in each individual matrix entry. It is nonzero because the chart tensors span. The transpose of a lower unitriangular matrix fixes sigma. The matrices gamma_w therefore give Q(u+w,u'+w)=Q(u,u'), so Q=Q_0(u'-u).

For a block diagonal matrix gamma=diag(gamma_1,gamma_2), of block sizes g and delta-g, one has gamma xi(u)=det(gamma_1) xi(gamma_2 u gamma_1^(-1)). Lower unitriangular blocks show that Q_0 is unchanged by adding a multiple of a row to a later row or a multiple of a column to an earlier column. Diagonal blocks multiply Q_0 by a character. The minors D_c are unchanged by those row and column operations.

On the open set where every D_c(w) is nonzero, elimination with successive pivots in positions (g+i,g+1-i) reduces w to a matrix with nonzero entries d_i in precisely those positions and zeros elsewhere. To justify the restriction on operations, the first pivot is in the first row and last column; later-row additions kill entries below it, and earlier-column additions kill entries to its left. Remove that row and column and repeat. The nonvanishing of D_i ensures every pivot is available; rectangular remaining rows or columns are eliminated by the same allowed operations. On the resulting matrices D_c=sign_c product_(i<=c) d_i. They form one diagonal-torus orbit, so the character property gives Q_0=x product_i d_i^(a_i), with integer exponents. Here x is not presumed to be one.

Consequently, on a dense open set,

    Q_0=sign*x product_c D_c^(a_c-a_(c+1)),    a_(r_0+1)=0.

Each D_c is irreducible, and distinct D_c are nonassociate. For completeness, a generic c by c determinant is irreducible by induction: view it as a linear polynomial in its last row over the fraction field of the other rows. Its coefficient minors have greatest common divisor one, since by induction they are irreducible and no two are associates; the case c=2 has distinct single-variable coefficients. Gauss's lemma then makes this nonzero primitive linear polynomial irreducible over the polynomial ring. Adding unused variables preserves irreducibility. Thus no exponent above can be negative, since Q_0 is a polynomial. We obtain a partition alpha=(a_1,...,a_(r_0)). Each D_c has degree one in w_(g+1,g); the product has degree alpha_1 in this entry because its product of leading coefficients is nonzero. Hence alpha_1<=m. By (12), Q and sigma are scalar multiples of D_alpha and sigma_alpha. This classification uses the exact normalization (12) separately from the character argument that identifies a line.

## 8. The tensor-square decomposition and actual lattice filtration

The shapes (11) are distinct, so Schur's lemma gives R_alpha R_beta^*=0 for alpha!=beta. Formula (12) gives R_alpha!=0. The common kernel is a representation. If it were nonzero, it would contain a highest-weight vector, hence some sigma_alpha by Section 7. But <R_alpha sigma_alpha,p_(nu(alpha))>=||sigma_alpha||^2>0. The common kernel is therefore zero.

If nu(beta)<nu(alpha) in dominance, its first g coordinates have sum 2gm-|beta|<=2gm-|alpha|. Thus |beta|>=|alpha|, and if equality holds the lexicographic ordering also puts alpha before beta. The final condition of the weak-filtration criterion is immediate from R_alpha=pr_(nu(alpha)) pi_alpha. Section 2 proves the claimed weak Weyl filtration on the actual lattice L_(m omega_g)(U) tensor L_(m omega_g)(U).

Write Pi_alpha=R_alpha R_alpha^*, a positive rational scalar. Every bilinear form F on V_m has the unique decomposition

    F=sum_alpha [F]_alpha R_alpha,
    [F]_alpha=F R_alpha^*/Pi_alpha.                                  (13)

Indeed R_alpha^*R_alpha/Pi_alpha is the orthogonal projection onto I_alpha, and these projections sum to the identity. Swapping the two factors is equivariant. The multiplicity-one decomposition just proved says it multiplies R_alpha by a scalar. Formula (12) evaluates that scalar as (-1)^|alpha| because D_alpha(-w)=(-1)^|alpha| D_alpha(w). Hence F is symmetric exactly when its odd-|alpha| components vanish.

For the empty partition, pi_empty merely permutes tensor factors. It is orthogonal and fixes every pure flag power xi^(2m); these span V_(2m omega_g), which consists of symmetric tensors. Its composition with projection onto that space is therefore ordinary projection. This proves the Cartan assertion without changing its normalization.

These statements supply exact component maps and integral comparison maps. They deliberately do not yet supply the sharper trace-norm and weighted-error constants needed when a bilinear form is rounded along this filtration. A positive scalar Pi_alpha alone is not a substitute for those estimates.

## 9. Quadratic equations for a flag power, with a proof of the converse

Let 0!=y in V_m(E). Then

    y tensor y in V_(2m omega_g)(E)
    if and only if y=z xi^m for z in E^*,
    where xi is a nonzero decomposable g-vector over E.             (14)

The reverse implication is the definition of the Cartan flag span. For the forward implication write y=sum_i eta_i tensor z_i, where eta_i in wedge^g U_E are nonzero and the z_i in (wedge^g U_E)^(tensor(m-1)) are independent. For m=1 there is one z_i=1. Apply pi_1 to the first exterior factor of each copy of y. This map vanishes on xi tensor xi when xi is decomposable, hence on every xi^(2m) and on their span V_(2m omega_g). Independence of the z_i tensor z_j gives pi_1(eta_i tensor eta_j)=0 for every pair i,j.

Let W_E be the smallest subspace that supports all the eta_i. It is the span of their contractions into degree one: if eta->sum eta_(1) tensor eta_(2) is comultiplication into degrees g-1 and 1, take all vectors sum f(eta_(1)) eta_(2) as f varies. To prove this, let W_0 be that span. Every linear functional ell annihilating W_0 has contraction i_ell eta_i=0, since all its pairings with degree-(g-1) functionals vanish. Expand in a basis adapted to W_0: contraction by each dual coordinate outside W_0 then says that every coefficient involving that outside coordinate is zero. Thus eta_i belongs to wedge^g W_0. Conversely every supporting subspace contains all the displayed degree-one contractions, proving minimality. Contracting the first factor of pi_1(eta_i tensor eta_j)=0 now gives x wedge eta_j=0 for every x in W_E.

Choose a basis of W_E and extend it to U_E. The equation x wedge eta_j=0 for each basis vector x says that every nonzero coordinate wedge of eta_j contains that vector. Thus eta_j is divisible by the exterior product of a basis of W_E, so dim W_E<=g. Since eta_j!=0 lies in wedge^g W_E, the opposite inequality also holds. All eta_j therefore lie in the same one-dimensional line wedge^g W_E. The tensor y is symmetric in its m exterior factors, as every element of V_m is. It lies in this line in the first factor, hence in every factor; therefore y belongs to (wedge^g W_E)^(tensor m), proving (14).

The arithmetic statement is exact. For W=U intersect W_E, saturation and an adapted pseudo-basis give

    L_(m omega_g)(U) intersect E y=(wedge^g W)^(tensor m).             (15)

This follows by distributing an O-module complement of W through exterior and tensor powers: the pure W line is a direct summand, so intersection with its field span returns its actual coefficient ideal. No saturation of a larger convenient lattice is being substituted.

Together with Section 8, (14) says that all the equations R_alpha(y tensor y)=0 for nonempty alpha recognize the nonzero flag-power cone. Odd components vanish automatically on a square. A quadratic form vanishes on every flag power precisely when its Cartan component is zero: the squares of flag powers span V_(2m omega_g), so this is both necessary and sufficient. Thus (13) also identifies the entire degree-two ideal of this cone. It makes no assertion that a prescribed system has a nonzero solution.

A promised solution can be read without extracting an m-th root in E. Choose a nonzero Pluecker coordinate xi_(S_0). The ambient coordinates of y at (S_0,...,S_0) and at (S_0,...,S_0,S) have ratio xi_S/xi_(S_0). They determine xi projectively. Then W_E={x:x wedge xi=0}, and W=U intersect W_E is acquired by exact linear algebra and saturation. The compact-coordinate method of the preceding chapter evaluates these ambient coordinates without expanding the full tensor. One can verify the resulting flag power and all quadratic equations exactly. This is a reader and a verifier for an already obtained y, not an algorithm producing y.

## 10. Compact acquisition of the maps, metrics and lattice sections

We now justify an original-bit bound for the constructions above. Let beta encode the entire field, ideals, basis and Gram of U. Let l>=1 bound the total number of columns of the input shapes; for a rectangular square one may take l=2m. Set B=(1+l)^(C_0 delta^2) for a fixed absolute C_0. All relevant dimensions, their fixed powers and 2^delta are bounded by B after increasing C_0. The algorithms below have time and output bit size (B beta)^C for an absolute C. This is polynomial in the original input height, with an exponent independent of delta and l. The dependence on the numerical shape size is displayed in B; it has not been replaced by a polynomial in log l.

The preceding chapter constructs a rational flag-grid basis w_k=gamma_k p_mu, its semistandard coordinate matrix Y and its exact Gram. Every coordinate of gamma p_mu is a product of minors of gamma. Hence the action of a rational matrix gamma on V_mu is computed by evaluating (gamma gamma_k)p_mu and changing coordinates by Y. The number of minors, their sizes and their coefficient heights are bounded polynomially in B and the written input. Exterior metrics are likewise products of determinants, and compact Grams are obtained by conjugating with Y^(-1). This method never writes all delta^(sum column heights) ambient tensor entries.

The tableau labels are enumerated column by column. Every nu-dominant prefix extends to a full tableau by adjoining the initial columns [c_(i+1)],...: these are semistandard and preserve the shape condition. Thus the number of prefixes at each length is at most the number of full semistandard tableaux, bounded by dim V_nu'. Each prefix has at most 2^delta next columns to test. This gives a polynomial-in-B enumeration, including all multiplicities rather than guessing a single constituent.

To acquire the Hom space M_lambda, compute the compact representation matrices of I+E_ab for all a!=b. Solve the rational linear equations A rho_X(I+E_ab)=rho_lambda(I+E_ab) A. These integer transvections generate a Zariski-dense subgroup of SL_delta: their integer powers are dense in each algebraic one-parameter root subgroup, and those subgroups generate SL_delta. Scalars act with the same total degree on source and target. Thus the solution space is exactly the GL-equivariant Hom space. The Hom inner product is the rational formula Tr(AA'^*)/dim V_lambda using the acquired Grams.

There is no need to expand the elementary maps pi_P into exponentially many signed terms. In the actual coordinate basis y_Q of the preceding chapter, b_Q-y_Q is a combination of y_Q' with Q'>Q. Consequently vanishing of tau_A on all b_Q for Q>=P is equivalent to vanishing on the corresponding y_Q; after the higher vanishings, the normalization at P also agrees. The uniquely defining equations (9), including orthogonality to the acquired M_(<P), are therefore a rational linear system in compact matrices. They acquire the precise normalized R_P, with every denominator retained. Formula (13), or inversion of the stacked decomposition map, acquires the form-component maps.

For a rectangular square the Hom space to V_(nu(alpha)) is one-dimensional by Sections 7–8. Take u to have ones in the positions (g+i,g+1-i), i<=r_0, and zeros elsewhere. Its D_alpha(u) is a known sign. The coefficient at p_(nu(alpha)) of A(p_(m omega_g) tensor xi(u)^m) must equal that sign, by (12). This single normalization determines R_alpha from its Hom line. It handles repeated parts and does not leave an undetermined scalar. There are at most (m+1)^r_0 labels.

The saturated lattice sections and their projections are equally explicit. In the universal Z-lattice L_nu(Z^delta) tensor L_nu'(Z^delta), use the y_Q tensor y_Q' basis and split by total weight sigma. The maps above preserve weights. Exact rational kernels and HNF give the nested saturated sublattices in each weight space; an adapted integer basis gives projections onto each section along its complement. For the actual pseudo-basis of U, the entire weight space is multiplied by the single ideal a^sigma=product_a a_a^(sigma_a). The same weight-preserving integer projections therefore extend to O-linear projections of the actual B onto its B_(<=alpha). This is why an arbitrary rational orthogonal projection would not suffice. Images in (3), their HNF bases and their actual indices can then be computed from the written map and ideal bases.

Finally, the systems just described have dimensions polynomial in B and coefficients of polynomial bit length in B and beta. Clearing denominators and applying determinant bounds to minors proves polynomial bit bounds for their rational solutions and Gram inverses; exact rational elimination and HNF have polynomial bit complexity. Ideal products use exponents at most delta l and written generators, so their bit lengths have the same bound. These observations charge Hom Gram–Schmidt denominators, original metric coefficients and actual lattice changes. No bound on the number of bits of a later sampled or improved form has been assumed here; such a bound must be proved by the later algorithm that produces it.

## 11. A small example and the remaining construction

Take delta=2, g=1 and m=1. The square U_E tensor U_E has two labels. The empty label is the symmetric square; alpha=(1) has nu(alpha)=(1,1), and pi_1(x tensor y)=x wedge y. The latter has squared operator norm two in the standard metric, since its adjoint sends e_1 wedge e_2 to e_1 tensor e_2-e_2 tensor e_1. On the intersection with the antisymmetric constituent its image is 2 wedge^2 U, whereas on the full tensor lattice its image is wedge^2 U. The rational orthogonal decomposition therefore does not decompose the actual tensor lattice into the two constituent intersections. This illustrates why (3) uses filtered intersections, rather than inferring lattice images from orthogonal constituents. For g=1,m=2, condition (14) instead says that a nonzero symmetric quadratic tensor whose square lies in the fourth symmetric power is a scalar times a square of a vector; the ratio reader recovers the line without taking a square root in the coefficient field.

The completed constructions are integral comparison maps, weak Weyl filtrations, their exact Pieri norm control, compact rational component matrices, and the equations and reader for the flag-power cone. They are useful inputs to the canonical-filtration algorithm, but they do not yet produce its small integral-form certificates. The following distinct obligations remain: the tensor-square trace-norm estimates and weighted error bounds of the primary Sections 21.2–21.6, including the quantitative square-root step; randomized rounding along the actual filtration; form improvement and its sampling analysis; the initial shape and precision bootstrap; and the real-field tower, exactification and history-dependent complexity estimates used by `Find` and the final canonical-filtration theorem. The already proved quantum Gaussian/advice construction supplies sampling when those algorithms request it. Neither a conditional certificate verifier nor the flag equations in this chapter is being treated as an acquisition oracle.

## 12. Provenance and exact scope

This is an original exposition of the operative arguments in Sections 20.4–20.5 and 21.1 of the primary *Quasi-polynomial quantum algorithms for lattices*, together with the compact-map portion of Appendix D.1. Section 2 reproves the integral weak-filtration criterion of Section 20.2. The predecessor constructions of actual Weyl lattices, compact flag-grid coordinates and saturation are those already proved in Chapter 20 of this working manuscript. The classical highest-weight and Littlewood–Richardson facts in Section 1 are expressly named foundations; no canonical-filtration or quantum algorithm is imported as a foundation.

The primary is pinned at [the audited source PDF](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf). The full local readable source used for the proof audit has SHA-256 `bf9ab4e627ab14acbbdc19a1b67fed12251549a4df33df71af1dbc09a6f23729`. The published predecessor is [Actual flag lattices and integral certificates](https://github.com/sashakolpakov/hooiwagen/blob/05ec3a79475ecc9af5f45c294a538b2261968019/manuscript/advent-2026-working/ACTUAL_FLAG_LATTICES_AND_INTEGRAL_CERTIFICATES.md). This chapter is not a claim that the remaining `Find` development, or a general exact shortest-vector algorithm, has been completed.
