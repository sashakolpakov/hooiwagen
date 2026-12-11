# Powering, rounded square roots, and initial integral forms

**Alexander Kolpakov — Advent 2026**

**WORKING CHAPTER 24 — 10 December 2026.** This chapter composes the preceding integral rounding algorithm with the acquired tensor maps. It gives an unconditional construction of a small integral form on every rank-one real cyclotomic lattice, and the general square-root operation on actual flag lattices. These are building blocks of the canonical-filtration algorithm; the improvement iteration and exact section acquisition remain to be developed.

Throughout, E is the totally real dyadic field of degree N, O its ring of integers, and metrics use the normalized trace tr=Tr_(E/Q)/N. All lattices and fractional ideals are written. A shape nu has at most delta rows, l columns and flag lattice L_nu(U), with natural tensor metric T_nu. The actual lattices, their compact bases, and the normalized maps R_alpha and integral comparison maps were constructed in the preceding algebraic chapter.

## 1. A rank-one integral form at its determinant scale

For a rank-one O-lattice (L,h), recall that

    deg L=-(1/N)ln Norm(a)-(1/(2N))sum_v ln h_v(e,e)

when L=a e. Its ordinary Euclidean covolume is 2^((N-1)/2) exp(-N deg L). The O-dual with its dual metric has degree -deg L and therefore covolume 2^((N-1)/2) exp(N deg L). The discriminant factor appears with the same sign in both ordinary covolumes; the O-dual is not the ordinary Z-dual.

Put Theta_0(N)=17N sqrt(ln(2N^2)), and c_phi=2ln Theta_0(N)+12.

**Theorem 1.** Given any positive rank-one lattice (L,h) whose metric is defined over E, an algorithm constructs a positive O-valued symmetric form phi and a positive rational s satisfying

    phi<=s h,          ln s<=2deg L+c_phi.              (1)

It uses at most 2log_2 N Gaussian sampling calls in expectation, plus expected polynomial classical work in N and the original written input. Including the previously proved sampling circuit gives expected cost 2^{O(log^2(2N))}poly(beta), with an absolute exponent on the original height. In native rank one, (phi,s h,s) is majorized on every set of h-unit vectors.

**Proof.** Write N=2^J. Form

    L^(i)=L tensor^(2^(J-i)),    h_i=h tensor^(2^(J-i)),
                0<=i<=J.                              (2)

These are unary lattices, of ordinary rank N, and deg L^(i)=2^(J-i)deg L. In particular L^(J)=L, while L^(i+1) tensor L^(i+1)=L^(i) as actual modules with metric. The largest tensor exponent is the numerical field degree N, not an uncharged binary parameter.

First apply the ordinary LLL basis algorithm to the written O-dual of L^(0), viewed as an ordinary rank-N Euclidean lattice. The standard first-vector LLL bound, obtained by multiplying the successive Gram–Schmidt inequalities, gives a nonzero psi with

    ||psi||^2<=2^(N+1) exp(2deg L^(0)).                 (3)

The loose constant in (3) includes the factor 2^((N-1)/2) in the covolume above. This use of LLL is its usual deterministic polynomial-bit reduction algorithm, not an exact shortest-vector call.

The map psi:L^(0)->O is E-linear and nonzero, so its value is nonzero at every embedding on a field basis vector. Thus phi_0=psi squared is integral and positive at every place. Since the largest local squared norm is at most N times its mean, one can compute a rational upper bound s_0 with

    phi_0<=s_0 h_0,
    s_0<=N 2^(N+3) exp(2deg L^(0)).                    (4)

For example, compute certified intervals for the local ratios phi_0,v/h_0,v and choose a dyadic upper bound within factor four of their maximum. These are positive algebraic numbers with polynomial bit height; no exact transcendental exponentiation in (4) is needed by the algorithm.

Suppose phi_i<=s_i h_i has been acquired. The space of forms on L^(i+1) has a single component Sigma_alpha=L^(i). Multiplication identifies its dual with forms on L^(i+1); take iota to be this map and vartheta=2iota. There is only one norming vector per real place, epsilon_alpha=1, and (phi_i,s_i h_i,s_i) is majorized because the relative trace is one-dimensional.

Apply the integral square-root step with a dyadic rational upper approximant rho_i between Theta_0(N)sqrt(s_i) and 4Theta_0(N)sqrt(s_i), and X_i=16rho_i. A power of two in this interval can be found by interval arithmetic, so the chosen rational encoding has polynomial bit length in the logarithmic magnitude, rather than an arbitrary denominator. The use of Theta_0(N) is valid because it is at least Theta_0(N,1). It returns phi_(i+1) with

    phi_(i+1)<=s_(i+1) h_(i+1),
    s_(i+1)=20rho_i<=80Theta_0(N)sqrt(s_i).             (5)

There is one accepted rounding at each of the J stages. Its expected number of proposals is at most two, conditionally on all previous stages.

Iterating the logarithmic inequality in (5) gives

    ln s_J<=2^(-J)ln s_0+2ln(80Theta_0(N)).             (6)

Since 2^J=N and deg L^(0)=N deg L, (4) implies

    2^(-J)ln s_0<=2deg L+ln(N2^(N+3))/N
                         <=2deg L+2.8.

The elementary bound 2ln 80<8.8 makes the total additive constant in (6) less than 12+2ln Theta_0(N), proving (1). This includes N=1: then J=0 and (4) already suffices.

For completeness, all data in (2) have polynomial bit length in N and beta. Ideal powering uses exact multiplication and HNF; the numerical exponents are at most N. Integrality gives the lower bound ln s_i>=2deg L^(i): if L^(i)=a e, then a^2 phi_i(e,e) is a nonzero integral ideal and has norm at least one, and multiplying phi_i<=s_i h_i over all places proves the claim. Together with (4)–(6), this bounds |ln s_i| by a polynomial in N and beta. Every accepted integral phi_i has bounded local norm relative to the original written h_i. Integrality puts its coefficient in a fixed fractional ideal, so the common-denominator and archimedean-coordinate argument from the rounding chapter bounds its bit length polynomially in the same original parameters. This direct bound, applied to each phi_i, prevents any iteration of polynomial height exponents. Each sampling instance has ordinary rank N and polynomial original height. The sampling theorem and J stages give the stated cost. □

The construction takes no algebraic square root of psi or phi_i. It rounds an approximate half-sized form in the tensor-square component. This is why an arbitrary ideal class causes no root-extraction or principalization condition in Theorem 1.

## 2. The component data for a general shape

Let U have native rank delta, and let nu have l>=1 columns. The acquired weak Weyl filtration of L_nu tensor L_nu has labels alpha in A(nu,nu) and shapes lambda(alpha). Its properties proved in the algebraic chapter are

    lambda(alpha)<=2nu,    lambda(alpha)_1<=2l;
    R_alpha R_alpha^*=Pi_alpha Id,
    Pi_alpha<=Pi(alpha);                               (7)

the integral comparison maps, with their actual finite-index images, define a filtered space of forms as in the rounding chapter. Multiplicities are included in the label set.

Write d_nu=dim_E V_nu and d_alpha=dim_E V_lambda(alpha). For a unit highest vector p_lambda, put sigma_alpha=R_alpha^*p_lambda, viewed as a matrix on V_nu tensor V_nu. Its squared Frobenius norm is Pi_alpha. Rank is at most d_nu, so its nuclear norm, the sum of its singular values, satisfies

    ||sigma_alpha||_1<=sqrt(d_nu Pi(alpha)).             (8)

The common finite-orbit lemma of the quantitative tensor chapter turns (8) into the norming bound needed for the filtered space, with

    epsilon_alpha=d_alpha d_nu^(-1/2) Pi(alpha)^(1/2).   (9)

There are norming sets of size at most 4 times the largest squared representation dimension. The dimension formula therefore permits the common choice

    m_Z=4(1+2l)^(delta^2).                              (10)

These finite sets prove the bound; they are not part of the algorithm's output or enumeration. The integral maps and compact matrices are computed by the earlier basis and filtration constructions. In particular (9) does not assert that an orthogonal rational projection preserves an integral lattice.

## 3. A uniform bound for the Pieri products

We record the estimate that prevents the constants in (9) from growing exponentially in the number of ambient tensor coordinates:

    ln Pi(alpha)<=delta^2 ln(1+l).                      (11)

If l>delta, the first Pieri product bound gives Pi(alpha)<=D(nu), where D(nu)=dim V_nu times product_(j=1)^(delta-1) j!, equivalently product_(a<b)(nu_a-nu_b+b-a). The dimension estimate from the algebraic chapter yields D(nu)<=(2l)^(delta^2/2)<=(1+l)^(delta^2).

If l<=delta, the logarithmic Pieri bound and min(c_i,delta-c_i)<=delta/2 give

    ln Pi(alpha)<=(1/2)(1+ln delta)delta l.

The function l/ln(1+l) increases for l>0, while 1+ln delta<=2ln(1+delta). Combining them proves (11) also in this case. Columns of full height contribute zero to the displayed minimum and cause no exception. When delta=1 all the products in question are empty, so (11) holds directly.

Every tensor constituent has positive dimension. Thus

    |A(nu,nu)|<=d_nu^2<=(1+l)^(delta^2),
    d_nu<=(1+l)^(delta^2/2).                            (12)

This deliberately loose first bound follows just by summing the constituent dimensions of V_nu tensor V_nu; it needs no sharper multiplicity estimate. Equations (9), (11), and the dimension bound for at most 2l columns also give

    epsilon_alpha<=(1+l)^(2delta^2).                    (13)

All exponents here concern numerical l. They are not polynomial-in-log(l) bounds.

## 4. A square-root operation on an actual flag lattice

**Theorem 2.** Suppose one majorized form on each L_lambda(alpha)(U) is supplied, each with bound s_alpha<=exp(Omega). Then an algorithm constructs a majorized form (F,sT_nu,s) on L_nu(U) such that

    (3/5)sT_nu<=d_nu F<=sT_nu,
    ln s<=(1/2)Omega+ln Theta_0(N)+C_z delta^2 ln(1+l)  (14)

for an absolute constant C_z. All component shapes are acquired, satisfy (7), and have at most 2l columns. The classical work and written sampling data have polynomial complexity in the actual compact dimensions and the input height. Only the rounding sampler is quantum.

**Proof.** Choose dyadic rational upper approximants rho_alpha within a fixed factor, say four, of

    Theta_0(N,m_Z) epsilon_alpha sqrt(s_alpha),

and a dyadic rational X within a fixed factor of 16sum_alpha rho_alpha. Powers of two obtained by certified interval arithmetic give such choices with bit length controlled by their logarithmic magnitudes and the written input. The rounding theorem constructs an integral F satisfying (3/4)XT_nu<=F<=(5/4)XT_nu. Set s=(5/4)X d_nu. This is majorized and gives the first line of (14).

A fixed-factor upper bound gives

    s<=C |A(nu,nu)| d_nu Theta_0(N,m_Z)
                         max_alpha epsilon_alpha exp(Omega/2). (15)

The logarithms of the first three algebraic factors in (15) are O(delta^2 ln(1+l)) by (12)–(13). Finally,

    Theta_0(N,m_Z)^2/Theta_0(N)^2
       =ln(2Nm_Z)/ln(2N^2)<=1+2ln m_Z.

Equation (10) shows that the logarithm of this ratio is also absorbed by C_z delta^2 ln(1+l). This proves (14).

For the cost, the maps and the actual component modules are the compact constructions of the algebraic chapter, with dimensions (1+2l)^{O(delta^2)}. Rounding uses one accepted sample per component and at most twice that many proposals in expectation. Its simultaneous height theorem applies to the entire component family, so the exponent on the original input bit length is absolute. A recognized-failure hard cutoff may be imposed as in that chapter. The theorem does not require expanding the full tensor powers into delta^(2|nu|) coordinates. □

The stronger lower constant 3/5 in (14) is valid for the exact construction here; replacing it by 3/10 leaves room for later rational slack conventions. Neither constant affects the logarithmic bound.

## 5. How these two constructions enter the next stage

The rank-one theorem handles powers of the determinant line: applying it to (wedge^delta U) tensor^k gives a majorized form with logarithmic bound at most 2k deg U+c_phi. The general square-root theorem transports available majorants from shapes at most 2nu back to nu while approximately halving their logarithmic size. Both operations have an actual algorithm and an original-height bound.

What remains is to coordinate these operations with the rectangular tensor equations. The later improvement step must either lower a majorant further or return a saturated original section with a proved degree. It must also choose initial shapes, bound the total number of calls, and reconstruct the exact canonical polygon. Those are additional proofs, not consequences of the square-root recurrence alone. No claim about a minimum-bearing equation bank for unrestricted exact SVP is made here.

## Sources and scope

This unit develops Proposition 19.7 and Proposition 21.14 of the [primary paper](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf). The earlier manuscript units prove the actual flag lattices, normalized Pieri maps, finite-orbit norming lemma and integral rounding theorem used here. The ordinary LLL algorithm and its standard first-vector bound are an explicitly named classical algorithmic foundation; they are used only for the coarse initial form on a unary module, not for an exact shortest vector. The primary source's sharper label-count estimate is unnecessary for (14); the elementary tensor-dimension bound (12) already gives the same asymptotic result.
