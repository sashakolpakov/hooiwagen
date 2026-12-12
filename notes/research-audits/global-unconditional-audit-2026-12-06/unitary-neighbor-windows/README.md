# Large-prime centered windows: succinct events, expensive literal expansion

The frozen public input is degree 128, prime 4,294,968,833, primitive root
3,579,871,529 from [native_modular_orbit.py](../../../../code/experiments/native_modular_orbit.py).
The new exact check constructs a succinct event representation without scanning
the prime or enumerating physical vectors. It does **not** compute the theta
coefficients or remove the numerical-prime dependence of the earlier theta DP.

The [protocol](PROTOCOL.md) was saved before the implementation and all sources
were hashed in [freeze.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unitary-neighbor-windows/freeze.json) before execution. The whole-process
limit was 30 seconds. The check passed in 0.057 seconds including Python startup;
its measured core took 0.0057 seconds. All original results remain unchanged.
There is a wording correction to the frozen protocol: B=16 is the maximum grade,
so grades 0 through 16 supply **17** coefficients, not 16 coefficients.

## Exact event descriptors

Put h=(p−1)/2 and let s be the signed centered representative of a nonzero
coordinate slope. For integer t in [0,p−1],

    a(t) = s t − p floor((s t+h)/p).

The signed slope minimizes its magnitude among all integer lifts. Its floor
changes exactly |s| times: the initial floor is zero, the final floor is s,
and consecutive floors differ by at most one. Every event can be selected
without expanding the preceding events. For the kth event,

    s>0:  select(k) = ceil((k p−h)/s),
    s<0:  select(k) = floor((h+(k−1)p)/(−s))+1.

The rank through t is sign(s) floor((s t+h)/p). These formulas give O(n log p)
bits of descriptors and polynomial-bit rank/select queries. They already
describe every coordinate exactly; an explicit list of events is unnecessary.

| Parameterization | Sum of coordinate event counts | Maximum single-coordinate count | Minimum contiguous fixed-floor intervals |
|---|---:|---:|---:|
| Original slopes n⁻¹rʲ | 126,291,913,046 | 2,146,503,341 | 2,146,503,342 |
| Bijective reparameterization, slopes rʲ | 141,918,752,000 | 2,137,831,224 | 2,137,831,225 |

The sum counts coordinate events with multiplicity; it is not a count of
distinct event times. The interval bound follows from the largest single
coordinate count. It applies to a representation that explicitly holds **all
coordinate floors fixed** on every contiguous t interval. It is not a lower
bound for all representations of the total energy, for arbitrary
reparameterizations, for unions of arithmetic progressions, or for symbolic
aggregation. The compact rank/select descriptors themselves are a counterexample
to any claim that storing the centered coordinate functions requires billions
of entries.

Four small controls scanned their complete residue sets and checked 468
coordinate/rank identities. The frozen protocol listed an additional (n,p)=(4,17)
control, but the frozen implementation and results omit it; it is not counted
as executed. For the large input, 1,786 fixed rank/select checks
and 32,767 trial divisions established the recorded arithmetic. The large run
expanded zero event lists, scanned zero residue/orbit lists, and computed zero
theta coefficients. The primality check costs O(sqrt(p)) trial divisions; this
bounded validation is **not** presented as polynomial-bit primality testing.
The descriptor construction itself uses only n slopes and fixed sample ranks.

## Why identical raw cost-response caching does not merge these orbits

For a nonzero residue t write a_j=center(t n⁻¹rʲ),
k₀(t)=sum_j a_j²/p, and define the normalized raw cost product

    F_t(z) = product_j sum_{u in Z} z^(p u²+2a_j u).

The integer k₀ is well defined because sum_j r^(2j)=0 modulo p. Each nonzero
signed scalar orbit has 2n labels, and there are M=(p−1)/(2n)=16,777,222 orbits.
The n absolute residues in any orbit are distinct. Two different orbits have
disjoint absolute-residue sets: an equality up to sign puts their labels in
the same orbit. These sets partition 1,...,(p−1)/2.

The first positive exponent of F_t is

    δ_t = p − 2 max_j |a_j|,

and its coefficient is one. Distinct orbits therefore have distinct first
positive exponents. This proves that their untruncated normalized raw products
are different, without constructing those products.

The exact first moment over orbit representatives is

    sum_orbits k₀ = (p²−1)/24 = 768,614,886,518,390,912.

It follows by summing the squares of the partitioned absolute residues. At
most floor(sum k₀/(15p+1))=11,930,468 orbits can have k₀>15p. Thus at least
**4,846,754** orbits have baseline energy at most 15. At cap B=16 each has
remaining scaled budget at least p, so its distinct first positive exponent
is visible even after common truncation below p.

Consequently a cache keyed by equality of these truncated raw cost responses
still needs millions of different keys on this fixed input. This says nothing
about the complexity of summing their **integer-energy-filtered** coefficients:
the final gate keeps exponents k₀+cost divisible by p and may erase the raw
distinctions. No lower bound on scalar theta aggregation follows.

The peer's subsequent [weighted moment implementation](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unitary-neighbor-moments/check.py)
computes the exact second moment using Euclidean floor sums without a p scan.
It is a constructive example of useful aggregation beyond the literal event
expansion assessed here. Its reported degree-128 variance is approximately
0.71111108439 and its Cantelli bound puts at least 16,368,022 orbits below
baseline energy 16. That uses a different cutoff from the baseline-15 bound
above; it does not imply that all those orbits have a full extra energy unit
for our first-cost argument. Its results are separate exploratory evidence,
not part of this frozen protocol.

## Existing operations and the remaining gap

The repository already supplies several useful compressed operations:

* [cold_window_state.py](../../../../code/experiments/cold_window_state.py) computes
  affine modular interval counts and first hits by Euclidean floor sums. Its
  `ColdWindow` constructor still acquires physical children first.
* [native_interval_progressions.py](../../../../code/experiments/native_interval_progressions.py)
  handles calibrated affine runs and exact quadratic sublevels. A generally
  cheap construction of all affordable degree-128 runs is not supplied.
* [permutation_phase_sweep.py](../../../../code/experiments/permutation_phase_sweep.py)
  prices supplied profile/order intervals by floor sums, but `wrap_starts`
  explicitly traverses floor levels. Its literal use for the coordinates above
  incurs the displayed event counts.
* [geometric_fourier_contraction.py](../../../../code/experiments/geometric_fourier_contraction.py)
  and [tilted_stride_energy.py](../../../../code/experiments/tilted_stride_energy.py)
  aggregate particular affine phases or engineered arithmetic-progression
  sublevels. They do not extract the integer-grade coefficients of the joint
  product of 128 centered coordinate factors at this prime.

The missing operation is exact joint coefficient extraction after imposing
the grade-dependent congruence, with all residue/orbit acquisition priced in
the written bit size. Rank/select compresses the input functions; moment
aggregation computes useful summaries; neither presently supplies that
operation. No general practical quasipolynomial solver has been obtained.

See [check.py](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unitary-neighbor-windows/check.py), [results.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unitary-neighbor-windows/results.json), and [run.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unitary-neighbor-windows/run.json)
for the complete reproducible evidence. Rerunning `python3 check.py` verifies
the frozen source hashes before checking the formulas.
