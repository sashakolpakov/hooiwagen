# Relative-denominator chain coverage at every fixed ring rank

The rank-one chain bound extends to every fixed positive ring rank r. The
correction is the determinant ideal of the finite quotient, not its annihilator.
The factor r between their logarithmic norms cancels the factor 1/r in the gate.
All complete passing chains ending at degree m therefore cover fewer than

    4 h_m 2^(n/m)

Steinitz classes, even after arbitrary field-linear chart changes at every step.
This extends the [rank-one chain count](RELATIVE_DESCENT_CHAIN_COVERAGE.md), using
the same determinant correction as equation (4) in the source theorem's
[chart-optimization section](../dyadic-single-row/RELATIVE_DENOMINATOR_DESCENT.md#optimizing-the-choice-of-chart).
It does not introduce a new minimum-index identity or bound unrestricted SVP.

## One step and its finite quotient

Over the Dedekind ring R_d, let L be a full projective module of rank r in
K_d^r, in any chosen chart. Put U=L intersect K_e^r and V=R_d U, where e<d.
The intersection U has full rank r over R_e: some nonzero rational integer c
satisfies c R_d^r contained in L, and then c R_e^r is contained in U. Thus V has
full rank in L and T=L/V is finite. No rank loss is hidden in this construction.

Identify top exterior powers with fractional ideals in the chosen coordinates:

    A = Ann_Rd(T),
    B = det(V) det(L)^(-1).

The ideal B is integral and equals the zeroth Fitting ideal of T. At every prime
P, a local basis of L_P puts V_P in the form

    pi^(a_1) e_1, ..., pi^(a_r) e_r,   a_j>=0.

Consequently

    v_P(A)=max_j a_j,   v_P(B)=sum_j a_j,
    |T|=N_d(B),         N_d(B)<=N_d(A)^r.

These formulas include T=0 and do not require a free global module or cyclic
quotient. Write s(L)=[det(L)] for the Steinitz class. Since exterior powers
commute with scalar extension,

    s(L) = ext_(e to d)(s(U)) [B]^(-1).

A chart change T_0 in GL_r(K_d) multiplies the determinant ideal by the
principal fractional ideal (det(T_0)), leaving the ordinary Steinitz class
unchanged. Adaptive choices of chart therefore add no class factor.

This also independently verifies the determinant mechanism of source equation
(4). Conversely, in a Steinitz presentation L=R_d^(r-1) direct-sum I, replacing
I by DI for an integral ideal D produces an index-N(D) submodule whose class
is [D]s(L). If that class extends from R_e, Steinitz classification identifies
the submodule with an extended rank-r module. The identification extends to
GL_r(K_d), and contraction followed by extension in that chart contains the
chosen submodule. These two directions give the source's minimum-index identity.
Computing a minimizing D remains a separate optimization problem.

## Composing a complete chain

Let n=d_0>d_1>...>d_k=m be strictly decreasing dyadic degrees, with field rank r
preserved. Passing the denominator gate implies

    log_2 N_(d_i)(A_i) <= delta_i d_i/(4 r d_(i+1)),   delta_i<=1.

The local inequality then gives

    log_2 N_(d_i)(B_i) <= d_i/(4 d_(i+1)).

Extend all B_i to R_n and put B=product_i B_i R_n. Ideal extension multiplies
logarithmic norm by n/d_i, so

    log_2 N_n(B)
      <= (n/4) sum_i 1/d_(i+1)
      <= n/(2m).

The last bound is the geometric sum for strict dyadic descent. Composing class
identities gives

    s(L_0) = ext_(m to n)(s(L_k)) [B]^(-1).

The terminal rank-r module contributes at most h_m Steinitz classes, regardless
of its metric. Different charts and chains already lie in this same set of
small integral corrections of extended terminal classes.

## Counting corrections and uncovered classes

The previously audited uniform estimate zeta_(K_n)(2)<4 gives

    #{integral B : N_n(B)<=X} <= X^2 zeta_(K_n)(2) <4X^2.

Set X=2^(n/(2m)) to obtain the claimed bound, independent of r. If terminal
degrees m<=m_0 are permitted, sum 4 h_m 2^(n/m) over the dyadic choices of m.
The same audited estimates used in the rank-one result,

    h_m <= exp(O(m log(2m))),
    |{[J/bar(J)]}| >= n^(n/4) exp(-O(n)),

show that at most a proportion

    exp(-n log(n)/4 + O(n) + O(m_0 log(2m_0)))

of unitary Steinitz classes admit a chain ending at m<=m_0. This tends to zero
faster than exponentially for polylogarithmic m_0. Ignoring the metric test and
generator-count condition only enlarges coverage, so the class bound holds
without invoking either of them.

## Explicit padding to every fixed rank

Given a unitary ideal I=J/bar(J), take

    L_I = I direct-sum R_n^(r-1),
    q(x,z_2,...,z_r) = q_0(x)+(n+1) sum_(j=2)^r q_0(z_j),

where q_0 is the normalized coefficient metric. The canonical metric on I is
integral unimodular, and Minkowski's cube bound gives mu(I,q_0)<=n. Every word
with a nonzero padded coordinate costs at least n+1. Thus

    mu(L_I,q)=mu(I,q_0),
    Min(L_I,q)=Min(I,q_0) times {0}^{r-1},
    s(L_I)=[I].

This construction takes a supplied ideal basis and needs no shortest witness.
The polynomial-bit representatives from
[the ideal-class minimum theorem](../../IDEAL_CLASS_MINIMUM.md) give
polynomial-bit integral Gram inputs at every fixed r. Scaling by n+1 adds only
O(log n) bits. Counting proves many such inputs are uncovered; it does not itself
efficiently select an uncovered ideal class. The unary summand is visible, so
the construction does not claim that higher rank is harder than rank one.

## Rank and metric limits of this conclusion

Each contraction here retains the full field rank r. Projecting to a different
rank, discarding a summand, introducing an unrelated lattice, or solving a
large-degree residual problem is an additional operation outside this count.
The result excludes universal coverage by complete chains of these passing
denominator gates, including arbitrary GL_r(K) chart changes; it does not exclude
every one-step descent or unrestricted exact SVP algorithms.

The source also proves normalized squared minimum O(sqrt(rn)) for a passing
step with A nontrivial. That bound is consistent: c>=1 forces
rm<=sqrt(delta*r*n/2), while the determinant comparison gives
mu/g_full<=delta^(-1) rm 2^(2W/n), and delta is 1/2 or 1. At rank one it excludes
such steps for canonical classes of linear minimum. The A=R case still needs
a class argument or separate treatment. This normalized-minimum shortcut must
not be transferred unchanged to the padded family: its full determinant scale
is (n+1)^((r-1)/r), so linear unary minimum becomes normalized order n^(1/r).
The determinant-chain count above does not depend on that shortcut.

The extension was independently checked using local elementary divisors,
exterior-power identities, rank preservation and the existing audited counting
inputs. No numerical experiment or additional unproved counting estimate is
required.
