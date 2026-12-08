# The degree-32 class orbit and an actually priced theta aggregate

The proposed Galois collapse is correct. It gives a concrete neighbor aggregate, evaluable without listing short vectors or Hermitian profiles. The available evaluation cost is polynomial in the **numerical prime**, so it does not settle the unrestricted acquisition question.

## All sixteen nontrivial classes have the same theta series

The certified unitary subgroup `H_32` has order `h_minus(32)=17`, and `H_16` is trivial. No assertion about the full class number or real class number is needed. Let `sigma(zeta)=zeta^5` and `tau=sigma^8`. Norm followed by extension is `1+tau`; thus `tau` acts by inversion on `H_32`. If `sigma` acts by multiplier `a mod 17`, then `a^8=-1`. Hence `a` has order 16, and the Galois orbit of any generator is all sixteen nonzero classes.

The conclusion also holds for the canonical polarized classes. The supplied class has polarized order 17. The difference between the claimed orbit classes lies both in the odd-order subgroup and in the 2-primary forgetful kernel, so it is trivial. Equivalently one may use the repository's positive-unit norm correction. Galois automorphisms preserve normalized coefficient length; a polarized class isometry preserves it as well. Therefore, writing `T=Theta_U` for the certified `U=P/bar(P)` at `P=(193,zeta_64-94)`,

    Theta_(U^b)=T for every b=1,...,16,
    sum_{b=0}^{16} Theta_(U^b)=Theta_R+16 T.

This does not contradict the earlier failure of class translations on the five-dimensional theta space: the distinguished trivial class changes under translation, whereas Galois automorphisms fix it.

## A literal marked-neighbor sum

For any completely split odd prime `p`, the ideal `U_P=P/bar(P)` is an ordinary `p`-neighbor of `R`: their intersection is `P`, with index `p` in both lattices. For the present prime, the sixteen ideals `sigma^j(P)/bar(sigma^j(P))`, `0<=j<16`, occupy all sixteen nontrivial polarized classes. Their literal neighbor aggregate is therefore `16 T`. Taking all 32 primes above 193 gives `32 T`.

This is an explicitly selected **R-stable neighbor aggregate**, not the full ordinary-lattice Hecke operator. The marking determines the selected neighbors. The relation alone does not evaluate `T`, but the following formula supplies an evaluation with all channels charged.

## Exact finite Fourier contraction for one neighbor

The formula works for any dyadic `n`, split prime `p`, and primitive `2n`th root `r mod p`. Let `P=(p,zeta-r)`. Lift `r` to `rho mod p²` with `rho^n=-1`. Choose integer residues

    v_j = n^(-1) r^j mod p,   0<=j<n,
    c = v(rho)/p mod p.

The reduction of `v` is the idempotent supported at the reciprocal root `r^(-1)`. In particular `v(r)=0 mod p`, so `c` is defined. The ideal `p U_P` has valuations two at `P`, zero at `bar(P)`, and one at every other prime over `p`. Consequently its elements are exactly

    z=t v+p w,   0<=t<p,   w(r)+t c=0 mod p.

Write `e_p(u)=exp(2 pi i u/p)`. For real `0<q<1`, character orthogonality gives the exact identity

    Theta_(U_P)(q)
      = (1/p) sum_{t,k=0}^{p-1} e_p(k t c)
          product_{j=0}^{n-1}
             [sum_{w in Z} q^((w+t v_j/p)^2) e_p(k r^j w)].

The formula simultaneously sums every physical word and every cofactor allocation; it does not enumerate either set. Integer translation reduces every shift `t v_j/p` to `[0,1)`, with its explicit phase absorbed into the outside factor. Root lifting and all shifts have polynomial bit cost.

There are exactly `p²` outer channels, each with `n` one-dimensional theta factors. At a cold point `q=2^(-P0)` each factor can be evaluated to `b` absolute bits by summing only `O(1+sqrt(b/P0))` integers around its center, with a rigorous Gaussian tail bound. Product and summation error require only `O(n+log p)` extra guard bits. Exponentials and roots of unity at rational arguments have polynomial bit cost in their precision and argument lengths. Thus evaluation costs

    p² n * poly(n, log p, b, P0),

including cancellation precision. This is a classical deterministic high-precision computation, not a quantum state-preparation claim.

For exact coefficient recovery, integrality of `U_P` gives minimum distance at least one and the packing bound `r(k)<=(1+2 sqrt(k))^n`. Taking `P0=ceil(16 n log_2(2n+2))` and evaluating through `b=n P0+O(n+log p)` bits permits successive integer rounding of every coefficient through energy `n`; the remaining tail is less than a quarter of one unit at each rounded digit. The first positive coefficient gives the exact minimum. Universal theta-basis elimination then recovers the modular coordinates. The complete bit cost remains polynomial in `n` and numerical `p`. This is an alternative aggregate calculation, not a new asymptotic improvement over numerical-modulus methods.

This specific supplied-neighbor operation also supports witness extraction. Restrict the outer `t` sum to a half interval, read the coefficient at the known minimum, and retain an occupied half until `t` is fixed. After reducing the shifts to `[0,1)`, every remaining physical integer coordinate of a minimum lies in an interval of `O(sqrt(n))` integers. Restrict one theta factor at a time to half of that interval and again retain a positive minimum coefficient. There are `O(log p+n log(n+2))` such restricted evaluations. All words remain in the original neighbor, so their total energies are integral and the same rounding and tail bounds apply. This recovers one physical vector without materializing the ball. Its cost is still polynomial in numerical `p`; it does not extend the bit-polynomial scope.

At `n=32,p=193` the operation prices `T` and hence the actual neighbor aggregate `16 T`, with 37,249 channels rather than a list of short vectors. No new numerical theta replay is claimed here; the formula and cost follow directly from the displayed ideal congruences.

A subsequent [exact integer implementation](unitary-neighbor-dp/README.md) removes the Fourier character coordinate on every nonzero residue fiber: integral total energy already enforces membership in the neighbor. After scalar-rotation reduction it needs only three nonzero fiber transfers and the ordinary zero-fiber syndrome transfer. It computes all coefficients through energy 32 in approximately 0.93 seconds, obtains modular coordinates `[1,-64,576,0,0]`, and reconstructs checked integral and fractional witnesses. This is a completed aggregate replay with the same numerical-prime limitation, rather than a claim that the Fourier evaluation above was run.

The later [norm-integrality audit](EXACT_UNITARY_NEIGHBOR_THETA_AUDIT.md)
replaces the high-precision Fourier calculation with integer cost transfers.
The [frozen implementation](unitary-neighbor-theta/README.md) and
[independent longer computation](unitary-neighbor-dp/README.md) execute this
operation and recover witnesses. They retain the numerical-prime dependence
and supplied-chart limitation.

## Exactly what remains missing

An arbitrary missing unitary input is not supplied as a marked isometric copy of a single `P/bar(P)` with polynomially bounded `p`. Finding such a representation is a separate acquisition problem, and a polynomial-size prime pool cannot cover the enormous class family. For products of prime twists, the analogous Fourier interface grows with their full residue index. Class labels and the short modular-coordinate vector do not contract those channels automatically.

The remaining aggregate-evaluation target is precise: from the **actual input class and metric**, construct and evaluate an equivalent theta contraction in quasipolynomial degree cost and polynomial written-bit cost, without paying a polynomial in an exponentially large prime or total residue index. The degree-32 Galois relation provides a correct, priced finite example. It supplies neither that uniform contraction nor witness extraction on unrestricted inputs.
