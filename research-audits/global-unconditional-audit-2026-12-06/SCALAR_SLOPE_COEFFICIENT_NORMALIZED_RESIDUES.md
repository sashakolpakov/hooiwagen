# Scalar-slope linear norms retain sparse first residues

**Superseded scope.** The subsequent [all-precision theorem](SCALAR_SLOPE_ALL_PRECISION_VALUE_MODULES.md) proves V=C for this entire scalar-slope span and supplies at most 2e explicit value rows. The first-layer argument below remains valid, but its outstanding-depth caution has been resolved within these same free-source/scalar-slope hypotheses.

This positive coefficient-normalization lemma composes the existing [trace-normalized jet theorem](TRACE_NORMALIZED_NORM_JET_RESIDUES.md) with a bidegree argument. It applies to the complete scalar-slope family on a free two-coordinate source. It is not an all-precision theorem and does not cover arbitrary E-valued slopes or nonfree source images.

Use A=Z_2[i], rho=1-i, B=A[zeta], zeta^e=i, with e dyadic. Independent coordinates x,y range over B. Write

    N(x+Ty) = sum_(j=0)^e A_j(x,y) T^j,
    d_j = e/gcd(e,j),     d_0=d_e=1,
    G_j = A_j/d_j.

The prior trace calculation proves coefficient integrality of G_j. The exact dyadic coefficient content of A_j is d_j: restricting x,y to Gaussian scalar coordinates gives the coefficient binomial(e,j), and for 0<j<e,

    v_2(binomial(e,j)) = log_2(e)-v_2(j) = v_2(d_j).

Each G_j therefore has a physical coefficient invertible modulo rho. It has bidegree (e-j,j) in the physical x and y coefficients, so different indices have disjoint monomial supports. Consequently

    sum_j c_j G_j is coefficient-integral iff every c_j belongs to A.  (1)

For a written bank of P columns N(x+t_i y), with scalar t_i in Q(i), its expansion in this basis has rows

    r_j = d_j*(t_1^j,...,t_P^j),   0<=j<=e.                         (2)

By (1), the full physical coefficient module is the row module of (2). Exact dependency quotienting and local HNF acquire its coefficient normalization without expanding physical monomials. Every normalized column is an A-linear combination of the G_j. This holds for arbitrarily close, high-height, or nonintegral scalar slopes.

For actual physical residues, the prior jet identity is

    G_j(x,y) mod rho = tau(x^(e-j)*y^j) mod rho,   0<j<e,          (3)

with tau=Tr/e. Endpoint residues are the augmentation bits. On the 2e binary physical coefficient inputs, Frobenius powers are F_2-linear. The Boolean degree in (3) is at most

    popcount(e-j)+popcount(j) <= log_2(e)+1.                       (4)

Every normalized bank column and every F_2-linear test of its value row obeys the same bound. Complete coefficient normalization thus introduces no dependence on original slope height into the first-residue degree.

Let h be the bank's physical rank and d=log_2(e)+1. Values at all binary inputs of Hamming weight at most d generate the entire first-residue value space. Boolean finite differences recover each ANF coefficient from these values, and every other value is their linear combination. The deterministic query count is

    sum_(r=0)^min(d,2e) binomial(2e,r) = exp(O(log^2(e+1))).      (5)

Alternatively, any nonzero scalar Boolean test has density at least 2^(-d). A union bound over at most 2^h tests gives full spanning with failure at most epsilon from

    O(2^d*(h+log(1/epsilon)))                                   (6)

independent uniform binary inputs. Deterministic (5) needs no failure budget. Norm-polynomial interpolation or multiplication-matrix arithmetic computes the values with polynomial dependence on field degree, written bank size, and original coefficient height. No exact-SVP or minimum-value oracle is used.

The exact first-residue annihilator gives all new linear divisions by rho at this stage. After division, columns may cease to be coefficient-integral, so (1) no longer supplies an integral G_j expansion. The degree bound must not be iterated automatically. Additional depth and later residue functions remain separate tasks.

For arbitrary E-valued slopes, their coefficients cannot leave the embeddings as scalar t_i^j, so (2) fails. Nonfree or coupled source images can also introduce coefficient cancellations absent from (1). The [four-column example](FOUR_LINEAR_NORMS_AFTER_COEFFICIENT_NORMALIZATION.md) uses E-valued clustered slopes and has its own complete one-layer repair. Neither statement gives a uniform geometric margin or unary readout.
