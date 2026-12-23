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

## Addendum (23 Dec 2026): normalized descent and the packet mechanism

Correction to the framing above, from the operator: along a tower
descent the *normalized* minima `μ/g` do decrease slowly
(`μ/g ≈ √(d/2πe)` at GH: 5.09 at d=442 → 3.60 at d=221), and in the
manuscript's packet-shell theorem exclusion is a real mechanism:
mixed packets cost ≥ `2k−1` (signed-unit evaluations occupy distinct
cosets), so when the child minimum `η < 2k−1` the whole shell is
pure packets over the child shell. That is how dyadic descent prunes.

Why it still does not transfer to a single prime ideal, dyadic or
not: the packet theorem's lattice is defined by imposing `k−1` of
`k` fiber checks. A challenge lattice imposes **one** check. The
child then is a single-congruence lattice in dimension `d` with the
same modulus `q0`; its absolute GH minimum grows like `q0^(1/d)`
(table in §1), so `η ≫ 2k−1` and the exclusion direction reverses —
pure packets are the expensive ones, and they are already excluded
by any radius below `1.4e13`. The measured statement behind this is
S06: on the three listed dyadic lattices (256/512, 512/1024,
1024/2048) every interior cut width equals `q0` — the DP state count
that packet exclusion would have to shrink is the full modulus.

## Dyadic entries in the organizer catalogue (checked 23 Dec 2026)

Dyadic dimensions in the download menu are 256, 512, 1024
(conductors 512, 1024, 2048). Registry status:

| Rank | Approx leader | Hooiwagen local best | Notes |
|---:|---:|---:|---|
| 256 | 284,528,569 (Kolpakov) | 284,528,569 (equal) | we lead; seed-1 512-conductor input |
| 512 | 93,125,418,507 (Smith) | 227,078,884,453 | gap 2.44× in q; cold chain relaunched 23 Dec (512-1024-1, Approx cutoff 274,583,112,094) |
| 1024 | vacant (no postings) | none in band (known words ≈3.3e19) | Approx cutoff (2048-0) 1,098,602,858,018; vacancy fill is a long-horizon BKZ-chain project |

So the dyadic line is worth pursuing — 512 is within one good chain
of the leader and 1024 is an unfilled vacancy — but via reduction
quality (BKZ/escalation, this note's §3 conclusion), not via packet
descent: S06's width measurement already covers those three lattices.

## Addendum 2 (23 Dec 2026): the two mechanisms, separated

The operator's distinction is the right one; both mechanisms exist
and both fail on challenge lattices for *different* quantitative
reasons. Stating them cleanly:

**Mechanism A — packet-shell (dyadic).** Lattice defined by `k−1` of
`k` fiber checks over a subfield. Mixed packets cost ≥`2k−1` by the
signed-unit coset argument; pure packets cost `η` (child minimum).
If `η < 2k−1`, the shell is pure packets over the child shell —
exclusion of all mixed words. Hypotheses: many checks, small `η`.
Challenge dyadic lattices (512/1024/2048 conductors) have **one**
check and child `η` at GH scale `≈2^320` (dim-16 child, covolume
`q0≈2^5120`) vs threshold `2k−1 ≤ 63`. The inequality fails by
~90 orders of magnitude. Even dyadic-listed instances are the
`η ≫ 2k` regime, where mixed words win and no exclusion is available.
(Consistent with S06: width `=q0` there.)

**Mechanism B — descent exclusion/pruning (general conductor).**
Descend along the tower; at each level the child ball is enumerated
and candidate lifts inconsistent with parent radius are pruned.
This needs no short multiplier *for the exclusion direction*:
ruling out parent words whose descended image would have to lie in
an enumerated-empty child ball is valid whenever the descent map
sends parent words into the child lattice. The catch is which maps
do that. Coordinate-block projections do not land in a child ideal
(they are unconstrained), so their balls are full-dimensional
integer balls — enumeration count astronomical. Trace maps land in
the child ideal only with `γ∈σ(P)` (§2), whose norm ≥ GH(σP)≈5,209
inflates the child radius past feasibility. The one multiplier-free
exclusion that *is* rigorous: Hermite/GH-type lower bounds on
block-supported sublattices exclude pure-block words below their
minima — vacuous here, since those minima (≥1.42e13) sit far above
our search radius (1.8e11). In BKZ enumeration this same pruning is
already built in (projected-block radius bounds); it prunes the
search tree, it does not shrink the lattice.

**Conclusion.** Both mechanisms are real; both are quantitatively
blocked on single-check prime ideals at every conductor, dyadic
included. The dyadic catalogue entries (512 gap 2.44×, 1024 vacant)
remain worth attacking — by reduction quality, which is conductor-
agnostic — and the 512 cold chain was relaunched 23 Dec on that basis.
