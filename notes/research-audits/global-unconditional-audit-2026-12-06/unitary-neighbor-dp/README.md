# Exact implementation of the norm-integrality theta gate

Run from the repository root:

    python3 -B research-audits/global-unconditional-audit-2026-12-06/unitary-neighbor-dp/check.py

This standard-library implementation computes the theta coefficients of the supplied neighbor `U=P/bar(P)`, with `n=32`, `p=193`, and `r=94`, through squared energy **32**. It does not list physical vectors or Hermitian profiles. All arithmetic in the computation, reconstruction, and checks is integral.

## Independently checked identity

For `v_j=n^(-1)r^j mod p` and a Hensel lift `rho` of `r`, put `c=v(rho)/p mod p`. The normalized trace formula modulo `p²` gives

    n ||v||² = sum_s v(s)v(s^(-1)) = 2pc mod p²,

since only the two reciprocal sites survive. Thus `||v||²/p=2c/n mod p`. For `x=tv/p+w`,

    p ||x||² = (2t/n)(w(r)+tc) mod p.

When `t!=0`, integral energy is therefore equivalent to the actual ideal membership condition. When `t=0`, the ordinary ideal-P syndrome must still be retained. This proof was derived independently before reading the parallel [norm-gate audit](../EXACT_UNITARY_NEIGHBOR_THETA_AUDIT.md), which gives the same result.

The closest prior repository result is the [two isotropic lines in the native modular orbit](../../../NATIVE_MODULAR_ORBIT.md): its integral-norm part of `Theta_(P#)` is `Theta_R+Theta_U-Theta_P`. That already implies the gate geometrically. The present contribution is its explicit centered one-cost transfer and executable, all-integer evaluation; it is not a new local-global theorem.

## Transfer and full work accounting

For each nonzero residue representative, center `a=tv mod p`, set `s0=sum a_j²/p`, and multiply the truncated one-variable polynomials with exponents

    d_j(u)=p u²+2a_j u.

Centering makes every exponent nonnegative, and every nonzero `u` has positive cost. Truncate at `pB-s0`; at the end read coefficients of `p*k-s0` for integer energies `k<=B`. Scalar rotations send `t` to `r^(-1)t`, giving exactly `(p-1)/(2n)` residue orbits. The replay finds representatives **1, 2, 4**, counts one fiber from each, and multiplies those counts by 64. The separate energy/syndrome transfer at `t=0` is already complete and gets no extra multiplier.

At general cap `B`, one nonzero representative costs `O(n p B sqrt(B))` integer arithmetic operations. All representatives cost `O(p² B sqrt(B))`; the zero fiber costs `O(n p B sqrt(B))`. Coefficient bit lengths and tracebacks are polynomial in the written parameters and cap. Taking `B=n` suffices for this integral unimodular supplied chart. The cost remains polynomial in **numerical p**, not its bit length.

The JSON records both scanned transitions, including zero-count entries, and positive count updates. First-witness backtracking is separately checked for the zero fiber and for every nonzero representative. It verifies exact numerator energy, the root condition modulo `p²`, and the required residue-line membership. There is no probabilistic proposal or discarded failed run.

## Exact outcome

The first coefficients of the integral fiber are `1,0,0,192,2944`. The three nonzero representative fibers contribute respectively **9, 0, 4** words at energy three. Thus the complete first shell is

    192 + 64*(9+0+4) = 1024

signed vectors, with squared minimum **3**. The construction returns an actual witness and fractional witnesses in the two nonzero minimum-bearing representatives.

Eliminating the five universal modular basis columns gives coordinates

    [1, -64, 576, 0, 0].

The resulting theta expression reproduces **every computed coefficient through energy 32**, not just the first shell. The complete run took approximately **0.93 seconds** locally. This is a measured exact implementation, not a quantum computation or a growing-degree complexity benchmark.

Artifacts: [source](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unitary-neighbor-dp/check.py) and [integer output](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unitary-neighbor-dp/results.json). The known 1,024-vector first-shell result supplies an external consistency check; the DP neither reads that vector list nor uses it to count or reconstruct.

The original gap remains unchanged: arbitrary unitary inputs need not come with this single-prime chart, and a large numerical prime or product residue index can make the transfer too expensive. The algorithm prices the proposed finite aggregate concretely while leaving uniform acquisition and contraction open.
