# Cyclotomic descent and sparse sublattices at prime conductors

**Alexander Kolpakov — 23 December 2026**

Question (from the operator): use the cyclotomic tower to get sparse
sublattices, exclude whole chunks, and descend to a reasonably small
ball even in higher dimensions. This is the subfield-descent idea
(Pan–Xu–Wadleigh–Cheng; Porter–Mendelsohn–Ling). Tested on
442-443-0 (conductor 443 prime, `n=442`, `q0` 4420 bits). Verdict:
the mechanism is real, but at a prime conductor it is blocked by the
multiplier norm. Details below; all numbers measured.

## 1. Sparse (block-supported) sublattices: minima go up, not down

For a subfield `E` of index `e=[K:E]`, a block-supported sublattice is
`Λ ∩ (coordinates ≡ u mod e)`: dimension `d=n/e`, one congruence mod
`q0`, covolume `q0`. Gaussian-heuristic minima (`q0^(1/d)` growth):

| e | block dim d | GH q of block sublattice | vs full GH q (2.7e7) |
|---:|---:|---:|---:|
| 2 | 221 | 1.42e13 | 5.25e5× |
| 13 | 34 | 3.69e78 | 1.36e71× |
| 17 | 26 | 3.41e102 | — |
| 26 | 17 | 3.42e156 | — |
| 34 | 13 | 3.82e204 | — |

Our vector (`q=1.82e11`) is dense: even/odd split 8.55e10 / 9.64e10.
Excluding block-supported words therefore certifies nothing about
short vectors — they must mix blocks, and mixing is the full search.
Sparser sublattices have *larger* minima because the same modulus
`q0` is spread over fewer coordinates. This kills the naive
"exclude chunks" reading at prime conductors.

## 2. Trace descent: the multiplier obstruction

Let `E` be the degree-221 subfield, `Gal(K/E)={1,σ}`, `σ(ζ)=ζ⁻¹`,
`Q = P ∩ E` (prime ideal of `E`, norm `q0`). Descent would map
`x ∈ P` to `Tr_{K/E}(γx) ∈ Q` for a multiplier `γ`, then enumerate
the `Q`-ball of radius `≈‖γ‖·‖x‖·√2` in dimension 221 (covolume
`q0`, GH norm 3.77e6) and lift.

Membership condition, derived: `Tr(γx)` evaluated at `r²` equals
`γ(r⁻¹)·x(r⁻¹)` (the `x(r)` term vanishes since `x∈P`). Vanishing
for all `x∈P` forces `γ(r⁻¹)=0`, i.e. **`γ ∈ σ(P)`**. The shortest
such `γ` is a shortest-vector problem in the conjugate prime ideal —
GH norm ≈5,209. Descent ball radius is then ≥ `5209 · 426407 ≈ 2.2e9`
in a lattice whose GH norm is 3.77e6: the ball contains roughly
`(2.2e9/3.77e6)^221` points. Enumeration is hopeless by ~500 orders
of magnitude.

Empirical confirmation (`Basis.verify` vector, all arithmetic mod
`Φ₄₄₃`): for `γ ∈ {1, ζ, 1+ζ, 1−ζ, 1+ζ²¹}`, `‖Tr(γx)‖²` is
3.4e11–3.4e12 and `Tr(γx) ∉ P` in every case (evaluation ≠ 0), as the
derivation predicts. No short multiplier exists to test further.

**Why the dyadic tower works and this doesn't:** in the dyadic case
the ramified prime `π=1−ζ` supplies short multipliers, and stripping
`π^a` aligns packets whose valuations differ by medians. At a prime
conductor there is no ramified prime to strip and no short
multiplier — `σ(P)` is just another prime ideal of norm `q0` with GH
minimiser norm ~5,209. The tower regrouping survives only as search
order (§8.5 of the manual), already measured.

## 3. What would resurrect descent

- A multiplier `γ` in a *fractional* ideal with `‖γ‖` small and
  `Tr(γP) ⊆ Q` via a different pairing (e.g. Hermitian trace form
  with `γ ∈ P·σ(P)⁻¹`): norm of the shortest such `γ` is itself a
  lattice problem in a `q0²`-covolume lattice — worse.
- Composite conductors where `P` factors over a subfield with
  smaller residue degree — not our single-prime-ideal instances
  (`q0` prime, residue degree 1).

Until one of those exists, descent at prime conductors is a
diagnosed dead end, and the practical lever for ranks >100 remains
reduction quality (`notes/LARGE_RANK_THEORY.md`): completed BKZ
tours / progressive strategies on terminal frames, measured against
tour checkpoints, with the GH gap (δ 1.0148 → 1.0037) as the target
metric.
