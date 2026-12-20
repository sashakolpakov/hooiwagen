# Hooiwagen carry on rank 990, index 991, seed zero

The experiment uses 604 coefficient sites of the organizer HNF. The saved
9,139-bit frame has the determinant of its truncated modulus and every
row satisfies that auxiliary HNF. A one-bit lift keeps the same integral
HNF addresses. All 604 lifted rows satisfy the 9,140-bit auxiliary HNF,
and the largest input magnitude needs 83 bits.

The signed-128 worker still stopped after a 160-bit projection refresh.
On its recorded Gram prefix, exact rational projection gave the rounded
size-reduction multiplier `73660826984293846413124`. Each product fits
in the signed-128 range. Subtraction changes physical coordinate zero to
`-211112615120618074321537910102966546721`, which needs 129 signed bits.
This bound applies to that update and row order. The [exact guard
receipt](../../../evidence/61a95eadad2972e5680cea0e539c0eee9b909de630ed31a41ed12fd529dd3c45.gz)
includes the snapshot checksum. The [independent Schur complement
check](../../../evidence/61d14d5a1bbbb3d4e8e071d1196c9fc241114ce0a032ab2445e70fa6d166800a.gz)
verifies all 89 stored rows and the exact update.

The GMP row worker completed the same step using 90.46 native CPU seconds
and 151.71 CPU seconds including the determinant and membership checks.
The largest intermediate magnitude needed 171 bits. The resulting frame
is a basis of the **604-dimensional auxiliary lattice at 9,140 modulus
bits**. The original modulus has 9,900 bits. This run completed a preparation
step and produced zero original-HNF hall vectors.
[GMP timing and frame hash](../../../evidence/8872da06de044cdca89c97cb69378c5d73f58c3c17915a673502ec6edf0578af.gz)

A continuation with the same GMP row worker accepted 9,141, 9,142 and
9,143 bits before reaching its 512-bit row guard at 9,144. The accepted
frame has maximum coefficient magnitude 380 bits. The four attempts and
checkpoint verification cost 273.93 CPU seconds. The 9,143-bit frame
remains available for a continuation with higher projection precision.
[Continuation and timings](../../../evidence/631a5b06316cecd57c5098d90fd0060ee3994a0576c9a15bf85ccee89d140568.gz) ·
[Checked 9,143-bit frame](../../../evidence/69499c0316bd755d8e88cbca4001afcff6aa457f5da944ee29a6ae5555009d1a.gz)

A second 9,144-bit attempt recomputed 511-bit projections every 512
swaps. All 17 refreshes reported a maximum row magnitude of 383 bits.
The 720-second wall guard stopped it before it returned a new checked
frame. [Higher-precision timing](../../../evidence/86a94b3ec93f6428f0cf94397774b64fccefdd43062225ba50adbe776ab1d22a.gz)

A trial with a finite limit of 8,192 swaps and a refresh every 2,048
swaps returned a determinant-certified 9,144-bit auxiliary frame.
It charged 234.64 native CPU seconds and 308.83 total CPU seconds.
The checkpoint is valid for continuation with reduction still in progress.
[Bounded checkpoint timing](../../../evidence/2ed25c1aad8a4b482231ed453bfdb1898a239df83d9e578ca875bfd5c9216e9a.gz) ·
[Checked 9,144-bit frame](../../../evidence/0088a4929dd63bf91a82e31a05660e86d330b3faf7db9b4529b7fa7529d9a994.gz)

## Replay

Use the original index-991 seed-zero text from the [organizer's rank-990
archive](https://www.latticechallenge.org/ideallattice-challenge/download/ideallatticedim990.zip).
Its decompressed SHA-256 is
`1abecf4091c669869bb73e37723d78adb7d439f644324a92223166d161b467a0`.
The replay uses Python with `python-flint`, a GMP C++ development library,
and GCC. Run these commands from the submissions directory with the literal
organizer input at `ideal-991-0.txt`.

```sh
registry_dir=$(pwd)
runner_dir="$registry_dir/benchmark-runs/2026-12-17/stock-free-hall"
work_dir=$(mktemp -d)
mkdir "$work_dir/parent"
archive="$registry_dir/evidence"
gzip -dc "$archive/a0a73a4cc62f89e11b80f31fb3e4f347a889cb9775b498dbd240d8639262439e.gz" >"$work_dir/parent/result.json"
gzip -dc "$archive/9cc81bf0547d3ede9dd66abe761bce86a188239fcf9d9c0fa8177d0b39ea4a08.gz" >"$work_dir/parent/precision-checkpoint.basis"
gzip -dc "$archive/75806f2e97078c3807bf07345c81a9e04bfb2c7c8ce263f8cae160882c27a783.gz" >"$work_dir/prepare.cpp"
gzip -dc "$archive/5fb0c326ccc530afc4e7d3d7cc64aa7b3b3d9f7c44ff4deb6864e867da1cc685.gz" >"$work_dir/step.py"
g++ -O3 -std=c++20 "$work_dir/prepare.cpp" -lgmpxx -lgmp -o "$work_dir/prepare"
python3 "$work_dir/step.py" ideal-991-0.txt "$work_dir/parent/result.json" \
    "$runner_dir/benchmark.py" "$work_dir/prepare" "$work_dir/prepare.cpp" "$work_dir/step"
```

The expected result is a checked 9,140-bit auxiliary checkpoint. Row order
and elapsed time can vary with floating-point precision and processor.
The [archived resulting frame](../../../evidence/972b091d523cadc0ea12f3562bf13ad7c0e6aa5f57a9fd1654eddd50eda91cdd.gz)
has the exact hash recorded in the timing receipt.

## Updating an exact Gram factorization

An HNF carry replaces the first physical column $x$ by $x'$ with the
row order and the other columns fixed. Its Gram matrix changes from
$G$ to $G+x'x'^T-xx^T$. Adding the new column first gives a positive
definite intermediate. The verified full row rank of the final frame
ensures that the downdate is also positive definite.

Let $\Delta_i$ be the old leading Gram determinants and let
$B_{ji}=\Delta_i L_{ji}$ for the unit-lower factor $L$. For a signed
rank-one update with sign $\alpha\in\{-1,1\}$, let $R_j$ denote the
forward-substitution residual after eliminating the preceding columns,
scaled by $\Delta_{i-1}$. In column $i$, with new leading determinants
$E_i$ and $E_0=\Delta_0=1$, the recurrences are

$$
E_i=\frac{E_{i-1}\Delta_i+\alpha R_i^2}{\Delta_{i-1}},\qquad
R'_j=\frac{\Delta_iR_j-B_{ji}R_i}{\Delta_{i-1}},\qquad
B'_{ji}=\frac{E_iB_{ji}+\alpha R_iR'_j}{\Delta_i}.
$$

The Schur complement of each leading block gives the new pivot
$E_i/E_{i-1}$. Its update coefficient is $\alpha R_i/E_i$. This gives
the last recurrence after substituting $R'_j/\Delta_i$ for the remaining
old residual. The residual numerators are bordered minors, and the new
scaled entries and leading determinants are minors of the new integer
Gram matrix, so the divisions are exact. Two sweeps use quadratic
integer operation counts once the old factors have been retained.

The rank-990 9,143-to-9,144 one-bit lift gave entry-for-entry agreement
between a fresh fraction-free factorization and these two cached
updates on three prefixes of the verified frame.

| Rows | Recompute Gram and factors, CPU seconds | Update cached factors, CPU seconds |
|---:|---:|---:|
| 64 | 0.16134 | 0.04081 |
| 128 | 3.40333 | 0.34476 |
| 256 | 71.40335 | 3.25185 |

The table measures fixed-row Gram work. The updates require the cached
factorization in the same row order and do not include lattice reduction.
[Exact comparisons](../../../evidence/e8df8a7daf28f08d083a8822549cba0c369276ce21cf8adfc9f365d7831804cb.gz) ·
[Replay source](../../../evidence/85c9a9c3551614c189e4dea49ecf273aab4efb2fbaf9858b4c43eed9921cc78e.gz)

## Carrying the metric on one original lattice

The alternate route lifts the verified integer HNF addresses directly to
the original 9,900-bit modulus and attenuates the first coordinate during
projection. The terminal frame has 604 rows. Independent Horner evaluation
checked every row, and the determinant of its integer HNF-address transform
was $-1$. The frame spans the original 604-coordinate section.

For a frame with first column $x$ and remaining columns $C$, define the
weighted row Gram as $G_s=CC^T+2^{-2s}xx^T$. Decreasing $s$ by one gives

$$
G_{s-1}=G_s+3\cdot 2^{-2s}xx^T,
\qquad G_s\preceq G_{s-1}\preceq4G_s.
$$

The update is positive and has rank one. Each Gram–Schmidt squared pivot
changes by a factor in $[1,4]$ for a fixed row order, by minimizing each
row's distance to its preceding span under the two metric bounds. The
integer rows and original HNF remain fixed while the metric changes.

At weight exponent 760 the bounded preparation used 131.80 native CPU
seconds and 233.22 process CPU seconds including the exact checks. The
best weighted row score fell from about $4.7761\times10^{30}$ to
$1.8367\times10^{30}$. The smallest ordinary squared norm remained
about $7.3543\times10^{482}$, compared with the organizer Approx-SVP
cap 1,026,511,650,564. Exact rotation of the individual rows left the
ratio unchanged at the reported precision.
[Weighted worker receipt](../../../evidence/8cbae19576b11ac68229d6377dba458831f2b364d3b29b6a708995d5eef73c16.gz) ·
[Independent original membership and determinant](../../../evidence/1409413545ab0d693b76e317a96d6071ee1f05d239ae1a40ce741318fce4f705.gz)

## Exact factors along the weighted metric

For fixed integer rows, write $G(z)=CC^T+zxx^T$. Every square minor
is affine in $z$. Multilinear determinant expansion eliminates any term
that takes two columns from the rank-one part. This applies to both the
leading determinants $\Delta_i$ and the mixed minors $B_{ji}$ from the
fraction-free Gram factors. Two positive weights determine those affine
coefficients. A third independent factorization at $z=4$ reproduced the
predicted factors entry for entry on the 64- and 128-row prefixes.

At a dyadic weight $z=2^{-2s}$, all these minors have a common
numerator scale $2^{2s}$. Size reduction and adjacent swaps can use the
scaled minors directly. For instance, the Lovász inequality at parameter
$3/4$ is
$4(\Delta_{i-2}\Delta_i+B_{i,i-1}^2)\ge3\Delta_{i-1}^2$, and the common
scale cancels. Every integer unimodular change of the basis preserves the
rank-one Gram form. The scaled minors therefore remain integers at each
step. The exact worker checks the divisions in the swap recurrence.

On the 128-row prefix, moving from exponent 760 to 744 introduced 238
size inequalities and three Lovász inequalities that needed repair.
A GMP pass using the cached scaled factors eliminated all 241 violations
in 5,281 swaps and 128,025 size reductions. The native pass took 17.44
elapsed seconds, with 11.42 CPU seconds to build the two anchor factors.
An independent reconstruction checked the resulting unimodular row
transformation and original HNF membership. The test covers the 128-row
prefix of the weighted 604-coordinate section.
[Affine prediction checks](../../../evidence/3b3ba98319d55a1c63d6bce1f175f2633b203a260d0ac8c13a940276f3f93abe.gz) ·
[Exact inequality counts](../../../evidence/fd0f86b99ee6e91da06011545560e5d1103cdc8eaea24e85b54f557d16f157de.gz) ·
[Exact reduction receipt](../../../evidence/34b41f2138f9ccb27badfe99f373401508adcad8d179bb0a04ea1ead24ec7cd6.gz) ·
[Integer worker](../../../evidence/65250321953a6bb4fe5f126148a824e702e7364e88ed2a8fa2b08c47116a5dee.gz) ·
[Readback](../../../evidence/1f182922f2cfbb349a6e1854a9c191eef2d9363cfa69804c0e7599f7a9ab7224.gz)

Carrying both integer anchor factors through the same row operations
also allowed an exact second pass at exponent 728 without refactoring.
It used 500 swaps and 8,119 size reductions. Both passes together used
36.12 native CPU seconds after 11.48 CPU seconds for the initial factors.
Independent direct factorization checked both returned anchors and the
unimodular transform.
[Two-pass receipt](../../../evidence/a4c497a322fbb9e7b1c3222c22ea55817b02b5ae09c891661494a0072fc5c5ac.gz) ·
[Two-anchor worker](../../../evidence/202e898c05c8f9df9c23f3adc96a627ef30b5cfeb53d654cbb36f8aba3dfba0b.gz) ·
[Independent anchor readback](../../../evidence/eb5171e7714cd63f1d2cc00d9e031038dd22d69cf3f6c7792ce0b262401c32c7.gz)

On the original HNF rows $P e_0$ and $a_i e_0+e_i$, the factors have a
closed form. Orthogonal projection off the first row leaves the unit
vectors $e_i$, so every nonempty leading determinant is $zP^2$. The
off-diagonal mixed minors are $zP a_i$ in column zero and vanish in
every other column. This initializes the two integer anchor arrays
directly from the published entries.

On the first 128 original HNF rows of the rank-990 input, constructing
and serializing both anchors used 0.31 CPU seconds. The subsequent exact
passes at exponents 9,875 and 9,859 used 32.72 native CPU seconds. The
replay verified both returned anchors, the absolute determinant $P$,
all row memberships and every final size and Lovász inequality. These
measurements cover weighted preparation on the original 128-coordinate
section.
[Original-HNF test](../../../evidence/9b646d3bdacd5f28d65811aa7e6184bfd30eb179cfc0c43744d5537eed07d6c4.gz) ·
[Receipt and replay source](../../../evidence/e7e3da41bd3bd16df2352f7557a6ecbcfd154803dc9e8e1ce30d944351a9f3b4.gz) ·
[Bounded exact worker](../../../evidence/02108dd6ad8a35680fa02c041d35836ee0dd248b4349a1f0a49ae172c43810ae.gz)

The exact weights for which an ordered frame remains reduced form an
interval. The half-open size rule is the intersection of
$\Delta_j+2B_{ij}\geq0$ and $\Delta_j-2B_{ij}>0$ for every $j<i$.
Let $\Delta'_{i-1}$ be the leading determinant after swapping rows
$i-1$ and $i$. Since the original leading determinant is positive,
the displayed Lovász inequality is equivalent to
$4\Delta'_{i-1}-3\Delta_{i-1}\geq0$. The swapped determinant is also
affine in $z$. The same two anchors therefore determine every bound,
including whether its endpoint is admitted.

In units of $z_{760}=4^{-760}$, the exact intervals for the original
retained 64- and 128-row prefixes have rounded endpoints
$(0.9244612, 1.0322099]$ and $(0.9862752, 1.0234334]$, respectively.
Exponent 760 is the sole integer exponent in each interval. The first
decrease to 759 produces 30 size and two Lovász violations on 64 rows,
and 59 size and two Lovász violations on 128 rows. Independent direct
weighted factorizations checked both exact endpoints and four dyadic
weights on each prefix. The fixed-frame audit used 70.70 CPU seconds.
[Exact rational endpoints and checks](../../../evidence/f708984215d3afa084d841e7f3507b7e8a64e91dbde579953f4dc60a799bec50.gz) ·
[Interval verifier](../../../evidence/29851bf641cad21cda4048dd0fc16bb491b57083bb5a9e5c05db88e954ffd1de.gz)

Ten bounded continuation passes reduced the weight exponent of the
604-coordinate frame from 760 to 600 in steps of 16. The best ordinary
row score dropped from 1,605 to 1,292 bits, reaching about
$8.419\times10^{388}$. The organizer cutoff is 1,026,511,650,564.
The passes used 1,041.77 native CPU seconds and 1,991.08 process CPU
seconds including repeated exact frame checks. Independent readback at
the final exponent used 138.90 CPU seconds for Horner membership and
the determinant of the HNF-address transform, which was $-1$.
[Ten-pass receipt](../../../evidence/af1ec7f5125b63982e050d5baea285b8d9835e3faee199cb25f4589b6dee8a66.gz) ·
[Independent readback](../../../evidence/757bff45f0c68d5498b6ee1fef799e8f5a03a2fe1b2a4cd1bb0d6135e7b9f8cd.gz) ·
[Readback source](../../../evidence/9a021c0096c8fbd923cfeb024cb9688fab5c686c5ed505634f05e1206acc399c.gz)

A separate attempt from the verified exponent-600 frame tried exponents
568, 584, 592, 596, 598 and 599 in that order. Each hit the worker's
512-bit coefficient guard. Even the one-bit step to 599 stopped at a
size reduction of row 45 after 3,728 adjacent swaps and a 574-bit
projection refresh. The six attempts used 1,071.41 process CPU seconds
and retained the exact exponent-600 frame.
[Guard sequence and clocks](../../../evidence/0aabb1b53ecfe7650facff315ed1df89d5e8a0b8f78ffdd62c253539052dec1c.gz)

Allowing 768-bit weighted coordinates at exponent 568 preserved an
original-HNF checkpoint after 4,039 swaps. The native pass used 183.95
CPU seconds, and the process including exact checks used 723.42 CPU
seconds. The next proposed subtraction was a genuine overflow: exact
fraction-free factors show that it would grow row 39 from 432 to 800
weighted bits. Computing all 39 earlier coefficients together and
applying their net integer row change left a 384-bit row. This operation
has determinant one, and the returned row satisfies the original HNF
membership equation. A guard on the intermediate row therefore stopped
a reduction whose final row fits within the original storage limit.
[Verified guard checkpoint](../../../evidence/c9a9562ccbd1c5c721c77ef4bfeeed1c411b7625dde6f4adcfd105efccdbbce0.gz) ·
[Exact size-reduction calculation](../../../evidence/39ee3fecf82b948fc8cdc6e5fc4301e55c32567d258581d3bcd4ee4f221800b2.gz) ·
[Elementary row-change check](../../../evidence/7e16a5440cceffb6915aa54f1e02504eaad2dd9810d3547474161c0188bcb0ad.gz)

Restarting at exponent 568 after the single-row repair hit the
same coefficient limit at row 16 after 1,865 swaps. The native
restart used 157.14 CPU seconds. A separate exact repair on the first
48 rows eliminated all 803 size and 17 Lovász violations for this
weight. The largest weighted coefficient fell from 757 to 191 bits.
The kernel used 36.66 CPU seconds and made 34,692 swaps and 172,801
size reductions. The full repair with exact readback took 39.38 CPU
seconds on the paid source frame. The integral head transform has
determinant one and reconstructs every repaired physical coefficient.
The last 556 rows remain byte-identical. This verifies reduction on
the repaired head and preserves the full 604-coordinate lattice.
[Single-row restart](../../../evidence/41d52f7cc24b370517c3192511e59eaa4600a30b277782558d3ebea0f88094bb.gz) ·
[Exact head repair](../../../evidence/b8b32068b59bdb159884ce7570b625acdca2f2106b8943506e291f5715f2089a.gz) ·
[Integer transform](../../../evidence/c35fd54bcd4d7cd993770afe4ef07bb52148c970c7ab0df68edc50dd43004df7.gz) ·
[Repaired rows](../../../evidence/c2281dff2d10d0a6c3670d606e56b8d8f5038cf81a1b9b4e2ba2365f0ad048dc.gz) ·
[Repair driver](../../../evidence/d18a8fa9813a7d6eda730cde0ef1e2a8cb50d2f094b4e874a62c6ae6b98bec28.gz)

The checked restart from that repair reached a fresh coefficient
guard at zero-based row 76, column 69 after 2,048 swaps. The
native step used 193.32 CPU seconds. The exact nearest multiplier
was 237 bits. Its single subtraction needed 778 weighted bits, and
the composed 71-coefficient row update needed 250. The exact repair
of the first 77 rows eliminated all 2,128 size and 26 Lovász
violations on that prefix. It lowered the maximum weighted width
from 650 to 323 bits in 13.05 native CPU seconds. The integral
transform has determinant one, and all 527 tail rows remain
byte-identical. Full repair and readback used 22.72 CPU seconds.
[Checked restart](../../../evidence/1e53d4cb496b31c8b3e6799c2ce5431e0486d97d08aa470ff12925631fa3334e.gz) ·
[Exact 77-row repair](../../../evidence/83ac998be02f9189b8f295eef1dcd9628dd400867d70d0c71d9cab3b57ddf186.gz) ·
[Integer transform](../../../evidence/a8a7f3ecbe17d505840f571a664af4b44e32d472e1b146661843ca2dc8b346ec.gz)

The native fallback builds the exact weighted prefix Gram flag
when a proposed subtraction exceeds the row limit. It computes
the full descending size reduction and applies the limit to the
completed integer row. That elementary row change has determinant
one. The worker refreshes its prefix pivots and multipliers from
the exact flag and resumes numerical proposals. Independent
two-anchor readback agreed with the native signed result for the
recorded 250-bit row and for all 24 small controls. This checks
the row update on the guarded frame. The outcome of a full restart
using the fallback is measured separately.
[Native fallback](../../../evidence/60cf961c8c970125e0694fc5576b1c3c845491e3cb32d7f03584f4ce37ca47a7.gz) ·
[Independent row checks](../../../evidence/ad7f78fe4e35c85384a094bb229f1b97bd18b5322f1a9218f7f73abbd564a93b.gz)

Starting from the same exact head-48 frame and the same weight,
the coupled worker passed the prior 2,048-swap guard. It accepted
31 exact coupled row updates and completed the 4,096-swap budget.
The native worker used 528.72 CPU seconds, with 1,061.70 process
CPU seconds including the exact frame checks. The returned frame
still spans the original 604-coordinate lattice. Its smallest
ordinary basis-row grade increased from 1,221 to 1,357 bits.
The squared grade in the weighted metric also increased, with
base-two logarithm 104.79 versus 220.37. The earlier frame remains
the shorter-word source. The new checkpoint demonstrates recovery
for the arithmetic guard on this trajectory.
[Matched restart receipt](../../../evidence/dcab0a7fd739a14e45340422abb602d2aeb7432ca9bacc968c3fd7b1411abbd7.gz) ·
[Exact recovery trace](../../../evidence/e97cc1a7d5aa9dbdcd6e0e324207ab059496da4a6e43e81d2222f58691d27bdc.gz)

The exponent-552 probe started from the same exact head-48 frame
and retained intermediate row improvements under the physical
metric, a common exponent-568 metric and its running metric.
The best physical row appeared at swap 381, lowering the log₂
squared grade from 1,220.229 to 1,183.130. The best terminal row
had log₂ grade 1,197.800, about 26,074 times longer in squared
norm than the retained word. The worker completed 4,096 swaps
in 389.37 CPU seconds. Independent readback checked original
membership and squared grades for all 48 retained rows and
determinant one for the complete 604-row supported frame.
[Independent checks and clocks](../../../evidence/839c7b22d53013036c2343d18d8b5eb84531b5177f202e9b09a08a9418ccc020.gz) ·
[Transient and terminal grades](../../../evidence/adf3327364306b2376528005cd6eecbf7736f483c20fe38ea3a3d3fb3cdccb30.gz)

The exact coordinate charts of the two retained winners allow
simultaneous replacement of terminal rows 55 and 57. The
corresponding 2-by-2 minor has determinant −1, so the resulting
frame preserves the original supported lattice. This restores
all three best observed grades, leaves the first 54 terminal
rows intact, and keeps the peak exponent-552 coefficient
width at 689 bits. The retained physical grade stays above
the organizer cutoff.
[Two-row unimodular reinsertion](../../../evidence/5f9e47b5c6c7013aa6136afa65586b01d88a1772879627317ec229f91316b6b8.gz)

An exponent-536 continuation on the reinserted frame performed 4,096
swaps and 85 exact coupled repairs in 251.00 native CPU seconds.
All eight recorded incumbents were already present in the input.
The 555 identical suffix rows retained the two reinserted words.
The best physical grade in the 49 changed rows worsened from
log₂ squared norm 1,197.800 to 2,044.496. Independent readback
verified all 604 terminal rows against the original HNF and checked
the coefficient determinant of −1 in 106.37 CPU seconds. This
probe supports evaluating the changed prefix separately when the
whole frame still carries earlier short rows.
[Exponent-536 timing and checks](../../../evidence/77aa7b571c3130ed809335cbc6c2f5b50e6e4060d8f0202032b638c30804151e.gz)
