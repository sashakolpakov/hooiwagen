# Exact global-ball moment and power control

The single sealed run passed all four controls and independent verification.
For the fixed odd-energy polynomial, powers 2 and 4 give strict vanishing
certificates although the base bound and its inherited powers fail.

This is an exact control of the
[global-ball acquisition formulas](../GLOBAL_BALL_NONHOLOMORPHIC_POWER_ACQUISITION.md),
not a general solver benchmark. See the [fixed protocol](PROTOCOL.md),
[seal](../../../../code/research-audits/global-unconditional-audit-2026-12-06/ball-moment-kernel-control/freeze.json), [results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/ball-moment-kernel-control/run/results.json),
[independent integration checks](../../../../code/research-audits/global-unconditional-audit-2026-12-06/ball-moment-kernel-control/run/independent_results.json), and
[read-only postreview](INDEPENDENT_REVIEW.md). The
[process record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/ball-moment-kernel-control/run/process.json) retains the full run status. No earlier
panel was rerun or modified.

## All outcomes

For E=Q(zeta8), scalar H=1 and cap 1, explicit local Wick contractions give:

| Local polynomial | Local Gaussian moment A(t) | Global ball squared mean | Independent reference |
|---|---|---:|---|
| 1+z*bar(z) | 1+2t+2t² | 341/45 | Literal squared-radius simplex integral |
| z+bar(z) | 2t | 4/3 | Real four-dimensional ball moment |

The producer separately expands the two embedding factors and checks that
their Gaussian contraction equals A(t)². The ball transfer uses the exact
factor 2^l*2!/(2+l)!, including the constant term.

For the Gaussian rank 2 ball q<=3, use the odd integer-energy coset and

    P=(q-1)(q-3)/8,
    F_d=M_(4d)*E_ball[P^(2d)].

Here M_T=binomial(6+T,T)-binomial(4+T,T-2). The independent checker computes
the same dimension by summing harmonic dimensions, and computes the moment
by integrating against radial density 2q/9 on [0,3].

| d | M_(4d) | Exact mean | F_d | Strict test F_d<1 | Inherited base bound^d |
|---:|---:|---:|---:|---|---:|
| 1 | 182 | 3/320 | 273/160 | Fails | 273/160 |
| 2 | 2079 | 27/143360 | 8019/20480 | Passes | 74529/25600 |
| 4 | 35853 | 25515/40785412096 | 53811135/2399141888 | Passes | 5554571841/655360000 |

The divisor 8 is exact on the declared coset. Substituting q=2k+1 gives
P=k(k-1)/2, always integral; (2,1,0,0) has odd coordinate sum, energy 5,
and P=1. Thus a strict bound on P^(2d) forces P=0 on the physical through-cap
words. This is a real improvement over inheriting the base certificate.
The relation itself is deliberately supplied for this algebra control:
the odd energy levels already imply its vanishing through cap 3. It is not
evidence that a useful polynomial bank can always be acquired from G,J,
nor a new difficult lattice-minimum result.

For P=1-|z|² on the Gaussian unit disk, the sphere squared mean is 0 but
the ball squared mean is 1/3. This checks that sphere identities cannot be
treated as physical polynomial identities on the ball. The local moment
coefficient matrix A1 for (1,|z|²) is [[0,1],[1,0]]: its determinant is -1
and vector (1,-1) gives -2. Consequently the separate coefficient matrices
do not support a naive positive-leaf JL interpretation. No approximate
sketch is used or tested here.

## Work and verification

The wrapper measured 0.186241 seconds, including producer/checker process
startup. Producer process time was 0.070313 seconds, with 0.015018 internal
arithmetic/record time. Checker process time was 0.058226 seconds, with
0.004976 internal checking time. The top-level wrapper's own interpreter
startup is not separately timed. The 30-second cap was not approached.

The producer charged 3392 operations: 2641 monomial-product attempts,
240 Wick terms, 453 factorial multiplications, 8 tensor-product terms,
40 ball-transfer terms and 10 zero Wick contractions. The largest observed
rational numerator/denominator height was 43 bits. Expanded powers have
15, 45 and 153 complex monomials. These counts describe the actual small
control, including the failed base bound; they are not a general runtime
claim for growing support or degree.

The independent checker imports no producer. It uses literal integrations
and real-ball moments, verifies every stored power coefficient and the
sharp integer-value witness, and rejects three fixed corruptions: a mean,
a Wick coefficient and the primitive divisor. There were no process errors,
timeouts or retuned inputs. All 8 sealed hashes remain unchanged.

Bindings:

- Freeze SHA256: `322ff3c12f1ad56dd46612ef685c83cbf70eb0450c3e383a4ebe262d4dd92cd0`
- Results SHA256: `06a8e2f9c80d61740f577fe418ac44db8cc0d99139ae4f3645792bce3761f16f`
- Independent SHA256: `0edfc0a372f2904633b8da25f56680d23aed661a0977e391088d1f2c35215b13`
