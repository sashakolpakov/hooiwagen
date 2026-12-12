# Boolean tensor pencils covering the coefficient-metric root shell

Analytical corollary, 9 December 2026. The root proposed the multiplicative binary parameterization; the Socratic peer checked its exact coverage and acquisition cost. This is a particular input-derived family, not an unrestricted minimum-coverage theorem. All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS. No mathematical execution.

## 1. Original input and the polynomial family

Let n>=8 be a power of two, K=Q(zeta_(2n)), R=Z[zeta], E=Q(i), sigma(zeta)=zeta^5, and f=[K:E]=n/2. The input supplies this mark and the original coefficient metric

    q0(sum_(j=0)^(n-1) x_j zeta^j)=sum_j x_j^2.

The source is R. Its nonzero minimum is one, with entire first shell {zeta^t:0<=t<2n}. Put k=log_2 f and define the integral R-valued polynomial

    a(T)=product_(j=0)^(k-1) [1+T_j(zeta^(-4*2^j)-1)],
    M(T)x=a(T)sigma(x)-x,        T_j^2-T_j=0.               (1)

Here M(T) is also an explicitly written ordinary n-by-n integer polynomial matrix in the supplied power basis. Its numerical degree is at most k, and the Boolean equations have degree two. Neither a minimum nor a local parameter is supplied to construct (1).

## 2. Exact first-shell coverage and the rank gate

For a Boolean tuple T let h=sum_j 2^j T_j. Each factor in (1) is either 1 or its displayed root of unity, so

    a(T)=zeta^(-4h),                0<=h<f.                 (2)

For every minimum w=zeta^t, choose the bits of h=t mod f. Then w/sigma(w)=zeta^(-4t)=zeta^(-4h), and M(T)w=0 as an EXACT original-source equality. Consequently the same tuple works at every prime and every depth; no phase distribution or modular coincidence is needed.

For this tuple write w=zeta^h. Multiplication by the integral unit w conjugates M(T) to sigma-1: M(T)(wy)=w(sigma(y)-y). Thus its characteristic-zero kernel is wE and its ordinary rank is n-2. At every odd rational prime p and every v>=1, the same conjugation holds modulo p^v. Since f is a power of two, the averaging idempotent f^(-1)sum_(j=0)^(f-1)sigma^j is defined over Z_p. Its image is O_E tensor Z_p. Therefore

    ker(M(T):R/p^vR -> R/p^vR)=w(O_E/p^vO_E),
    #ker M(T)=p^(2v).                                       (3)

In particular the ordinary rank modulo p is exactly n-2, including at every eligible inert Gaussian place used by the semilinear readers. This argument neither requires p to be large nor assumes the source is free over any unknown order. The displayed global power basis is part of this input.

## 3. Complete acquisition and failed-branch cost

The factored expression (1) has k factors. Its expansion has at most 2^k=f distinct parameter monomials. A coefficient is a product of at most k differences of roots; after reduction modulo zeta^n+1, its coefficient l1 norm is at most 2^k=f. Thus every ordinary integer matrix coefficient has O(log n) bits, and expanding the entire matrix and the Boolean equations uses polynomially many bit operations in the original input length and n. This is a charged numerical-degree and written-size bound, not merely a compact arithmetic-circuit assertion.

There are only f Boolean tuples. Enumerating every tuple, constructing its exact integral map, and retaining every failed or empty branch therefore has polynomial cost. The complete bank covers every minimum by (2), with the uniform local kernel gate (3). It may instead be passed as a logarithmic-parameter polynomial model to a reader satisfying that model's own prime-product and completion hypotheses. No fast-elimination theorem is needed to establish the present explicit-bank coverage: even the parameter enumeration is affordable here. On this particularly easy input a minimum is already known from the supplied basis; no new exact-SVP algorithm is claimed.

## 4. Relation to chosen-basis sparsity

The companion [root-closed short-Hom example](ROOT_CLOSED_SHORT_HOM_BASIS_COUNTEREXAMPLE.md), reviewed private-source SHA256 `adc9c94847a72716856a2a14f94b09783c5fc6502c6f1951a0f6f96e0ce1f46e`, uses the SAME source and metric. In its basis {(1-zeta+zeta^2)zeta^j sigma}, every first-word multiplier requires all f Gaussian directions at every eligible odd place. That result is not an obstruction to (1): multiplicative Boolean parameterization is not a small linear support in that basis, and its expansion is allowed f terms.

This corollary gives a concrete tensor-product family whose first-shell coverage is proved from the original marked input. Its proof uses the special coefficient metric and its known root shell. It does not extend coverage to an arbitrary invariant metric, ideal class, original-Gram short Hom basis, high-minimum source, or unnamed phase family. It does not turn a supplied good index into an acquisition claim: every index in the actual finite bank is constructed and counted.

Full analytical coverage through (3), Sections 1--4. All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS.
