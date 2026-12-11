# Projecting exact energy and scalar word readings onto a few conjugate slots

Let \(K=\mathbb Q(\zeta_{2n})\) with dyadic degree \(n\), \(I\bar I=R=\mathbb Z[\zeta_{2n}]\), and \(q_0(x)=[1](x\bar x)\). Give \(k\) rationally independent integral scalar readings \(x\mapsto [1](x\bar f_j)\) on \(I\), so \(f_j\in I\) by unimodularity. An original nonzero anchor \(x^0\in I\) fixes the readings and the exact grade. The result below concerns the **formal** equations in \(n\) independent embedding variables. In particular it applies to polynomial consequences that persist under unramified scalar extension. A finite residue field can have further polynomial identities, and a finite original shell can have further arithmetic restrictions.

At a finite place \(\mathfrak p\) of \(K\) work over its complete DVR \(O\) with uniformizer \(\pi\), choosing local generators \(\lambda_s\) of \(s(I)O\), for \(s\in\operatorname{Gal}(K/\mathbb Q)\), with \(\lambda_s\lambda_{\bar s}=1\). Write \(Y_s=s(x)/\lambda_s\) at the anchor. The linear rows are \(C_{js}=s(\bar f_j)\lambda_s\in O\), with each named reading multiplied by \(n\). The exact quadratic equation is

$$
 Q(Y)=\sum_{\{s,\bar s\}}Y_sY_{\bar s}=nq_0(x^0)/2 .
$$

Its polar form \(B_Q\) is integral and unimodular, also at two. Write \(V=\ker C\subset O^n\) and \(Y^0_s=s(x^0)/\lambda_s\). Fix \(r\) slots \(S\) with \(\operatorname{pr}_S V\) of full rank, and let \(b=b_{\mathfrak p}\) be its largest Smith exponent. These objects are unchanged up to diagonal units if different local generators are used.

## The nonlinear equation has no extra precision cost

Suppose \(n-2(k+2r+1)\ge2\). Choose \(g_i\in V\) lifting \(\pi^b e_i\) on \(S\), for \(1\le i\le r\). Inside \(O^n\) take the joint integral kernel \(W\) of the \(k\) rows, the \(r\) coordinate restrictions on \(S\), and the \(r+1\) polar pairings against \(Y^0,g_1,\ldots,g_r\). It is saturated of codimension at most \(c=k+2r+1\). Thus its reduction in the residue \(n\)-space has dimension at least \(n-c\), and the restricted polar form has rank at least \(n-2c\) by unimodularity.

Over a finite residue extension the reduced quadratic form on \(W\) has a smooth isotropic vector. Indeed a nondegenerate polar summand of dimension at least two has a nonzero isotropic vector over the algebraic closure, and the derivative there is nonzero. This includes characteristic two. A simple Hensel lift in a coordinate of a basis of \(W\) gives \(e\in W\) over the corresponding unramified extension with \(Q(e)=0\) and a unit polar pairing. Pick \(f_0\in W\) with \(B_Q(e,f_0)=1\); then \(f=f_0-Q(f_0)e\) is isotropic and \(B_Q(e,f)=1\).

For any integral parameters \(t=(t_i)\) and any unit \(u\), put \(g=\sum_i t_i g_i\) and \(\theta=B_Q(Y^0,g)+Q(g)\). The word

$$
 Y=Y^0+g+ue-\theta f/u
$$

has exactly the anchor readings and grade, and \(Y_S=Y^0_S+\pi^b t\). Thus the entire projected affine neighborhood allowed by this Smith bound occurs over the unramified extension.

Let \(F\) be a primitive integral polynomial of degree \(d\) in these \(r\) normalized slots. A putative uniform congruence \(Y^\gamma F(Y_S)=0\bmod\pi^a\) on this extension-stable formal fiber obeys

$$
 a\le v_{\mathfrak p}((Y^0)^\gamma)+d b_{\mathfrak p}.
$$

Translation by \(Y^0_S\) preserves primitivity; substitution of \(\pi^bt\) leaves some coefficient of valuation at most \(db\). In the Laurent polynomials \(Y_i(t,u)\), the coefficient of \(t^0u^0\) is exactly \(Y_i^0\), since \(\theta(0)=0\). Each has a coefficient of valuation at most \(v(Y_i^0)\). Divide each by its minimum coefficient valuation. Over a sufficiently large finite residue extension one can simultaneously make all resulting nonzero reduced polynomials, the reduced lowest-valuation part of \(F(Y^0_S+\pi^b t)\), and \(u\) nonzero. Substitution in the displayed solution proves the inequality. For a homogeneous binary polynomial in two distinct monomials of degree at most \(\ell\), use \(d\le\ell h\) for its substituted degree when the substitution in the normalized variables is primitive and the binary degree is \(h\).

## Summing the loss across primes

The pivot argument for profile probes applies on the full group of \(n\) raw slots. Write \(J\) for any \(k\) pivot columns of the unscaled embedding matrix \(C^0_{js}=s(\bar f_j)\), and \(\Delta=\det C^0_J\). Assume \(kr<n\). Projection of \(V\) to \(S\) has full rank over \(K_{\mathfrak p}\): a deficient projection would give a nonzero row of \(C^0\)'s global row space supported on \(S\), by removing the diagonal scaling and using field descent for linear equations. Each of its \(n\) Galois translates would meet \(J\) since \(J\) is a pivot set. At most \(kr\) translated supports can meet \(J\), a contradiction. Write \(H_j=\max(1,\max_s|s(f_j)|)\). Then

$$
 (n-|JS^{-1}|)\sum_{\mathfrak p} b_{\mathfrak p}\log N\mathfrak p
 \ \le\ r\log |N\Delta|
 \ \le\ rn\sum_j\log(\sqrt k H_j).
$$

Here \(JS^{-1}\) consists of the group elements translating \(S\) to meet \(J\). For clarity, the saturated row lattice restricted to \(J\) has Smith exponents \(\nu_i\). At depth \(t\ge1\), a translate missing \(J\) with projected exponent at least \(t\) gives a nonzero reduced row supported in that translate and lying in the reduction of rows vanishing modulo \(\pi^t\) on \(J\). The correspondence follows by extending a primitive functional annihilating the projected kernel modulo \(\pi^t\), then subtracting \(\pi^t\) times an integral lift of its divided restriction to the saturated kernel. The indicated reduction has dimension \(\#\{i:\nu_i\ge t\}\). A pivot set for the span of the witnesses meets each support; each pivot belongs to \(r\) translates. Sum the resulting count over \(t\), giving the local bound \(r\sum\nu_i\le r v_{\mathfrak p}(\Delta\prod_{s\in J}\lambda_s)\). Under Galois transport the \(\lambda_s\) change only by the corresponding ideal generators and local units, so each fixed translate contributes the same aggregate on summing all places. Each fractional ideal \(s(I)\) has absolute norm one. Therefore the \(\lambda_s\) terms in that sum contribute zero, proving the claimed inequality including at ramified places. [Profile version of the pivot and Smith arguments](FORMAL_CHARACTER_EQUATIONS_FROM_INITIAL_PROFILE_MOMENTS.md)

The bound controls precision supplied by these linear and quadratic formal equations across primes. Requiring actual conjugacy of all local coordinates of a single local word, restricting to original bounded words, or selecting a minimum by inequalities uses additional information.
