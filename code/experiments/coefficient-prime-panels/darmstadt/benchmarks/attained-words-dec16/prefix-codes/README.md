# Signed-ray packing bounds for two rank-512 Darmstadt ideals

The signed equal-ray test gives squared minimum upper bounds **378,596,398,191** and **431,378,032,295** in the actual rank-160 sections at seeds 0 and 1. On the seed-one boundary-first basis it guarantees a word beating the incoming 575,923,014,045 record by rank **147**, with squared norm at most **574,503,020,125**. The ordinary finite spherical-code comparison first crosses at rank 148 and Blichfeldt at 150. These are existence guarantees for the original ideals. The separately included signed search witnesses have larger measured grades.

| Seed | Row order | Blichfeldt first rank | Ordinary code first rank | Signed-ray first rank | Signed squared bound there |
|---|---|---:|---:|---:|---:|
| 0 | Unchanged | 149 | 147 | 147 | 483,198,366,138 |
| 0 | Ascending | 150 | 148 | 148 | 481,669,587,223 |
| 0 | Boundary-first | 151 | 149 | 149 | 482,802,141,877 |
| 1 | Unchanged | 148 | 145 | 145 | 571,371,890,072 |
| 1 | Ascending | 150 | 148 | 148 | 566,387,598,065 |
| 1 | Boundary-first | 150 | 148 | 147 | 574,503,020,125 |

## Signed integral replay

Use regular Python with python-flint 0.9.0. These commands verify both the ordinary code arithmetic and the additional signed integrations.

```sh
python3 -I -B signed_rays.py
python3 -I -B signed_rays.py --determinants-only
```

The first command uses eight runtime files (826,579 bytes) and establishes all bounds for the actual original HNF sections. The second uses five (248,612 bytes) and accepts the supplied positive Gram determinants and fixture labels. The three additional files beyond the ordinary replay are signed_rays.py, rays.json.gz and ray-checked.json.gz, totalling 27,956 bytes. Both commands reconstruct all 98 exact polynomial ratios and independently integrate at **both adjacent grid endpoints in all 98 cases** using 384-bit complex-ball quadrature. They verify 588 signed prices over 294 actual prefixes, check all six first crossings and both whole-section endpoints, and cross-check all interval enclosures and prices from the separate earlier endpoint audit. The archive supplies the trial grid points and code angles. The verifier uses no optimizer. A positive integral at the adjacent tick shows where this fixed polynomial stops certifying the sufficient inequality.

For the signed argument, scale the lattice so its minimum separation is d₀ = √(2(1−h)), where h is the certified extended cosine. In the intersection of two translated unit balls with centers distance d ≥ d₀, write v=log(r₁/r₂), a=cosh(v), where r₁,r₂ are the radii from an integration point to the two centers. At fixed v the angle cosine t runs from −1 to at most h. This follows from r₁r₂ ≤ exp(−|v|) and d₀>1. The density in t is proportional to (1−t²)^((n−3)/2) (a−t)^(−n). Compared with the equal-radius case a=1, the multiplier ((1−t)/(a−t))^n is decreasing. As f has sign t−s away from zeros, a nonpositive equal-radius integral through h implies a nonpositive cross term on every ray.

The harmonic bound gives a lower bound f₀ times the square of the number of lattice points in a translated unit ball. Averaging over the translation, all unequal-point terms above integrate nonpositively. The diagonal gives f(1) times the expected count. Jensen's inequality then bounds that expected count by the **unrounded** ratio f(1)/f₀. Rescaling gives the ceiling from the ordinary density formula with h and this ratio. The certificate integrates the signed quantity, so substituting h into a cardinality-only bound would lack this justification. See [Sardari and Zargar](https://doi.org/10.1007/s00208-023-02738-z) for the spherical averaging framework.

For the numerical proof set x=√((1+t)/(1−t)), then u=x/x(s). The density at a=1 is a positive constant times u^(n−2)(1+x(s)²u²)du. The code writes g in the variable n(t−s), normalizes by g(s), and evaluates the factored signed polynomial without a branch cut in the complex integration variable. Rebuilding the polynomial from exact monomial moments verifies the ratio. The certified integral enclosures are strictly negative at the selected tick and strictly positive at the next tick. The same rational substitution works for odd and even dimensions. The integer bound is rounded independently with two rational endpoints for π, including the half-integer gamma square for odd dimensions.

## Ordinary spherical-code comparison

Run `python3 -I -B verify.py` for the ordinary bounds alone. It reconstructs both official HNFs and 160-row frames, checks the four unimodular transformations and all 294 Gram determinants, and recovers the two incoming records and six signed search witnesses. With `--determinants-only` it accepts the archived Gram determinants as input. For comparison with the historical full bases, `--basis0 PATH --basis1 PATH` additionally verifies their hashes and first 160 rows using NumPy.

## Arithmetic and data

The code evaluates exact spherical moments against monomials, solves for a polynomial g, and expands (x−s)g² or (1+x)(x−s)g² in the normalized Gegenbauer basis. All 98 witnesses have positive constant term and nonnegative coefficients, with the factored sign valid throughout [−1,s]. The resulting finite code bound is floor(f(1)/f₀). The Cohn–Zhao density inequality at these angles prices a squared minimum using the covolume √det G. The odd-dimensional half-integer gamma square cancels one power of π. Machin's formula and alternating rational series bound π for the exact integer rounding. The canonical rank-256 finite-code reader in code/experiments/coefficient-prime-panels/darmstadt/benchmarks/packing_bound.py is an earlier application. This bundle extends dimensions and independently verifies the harmonic coefficients in monomial coordinates. [Cohn and Zhao, Proposition 2.1](https://arxiv.org/pdf/1212.5966#page=3)

After decompression each frame file starts with 160 × 512 little-endian signed int32 entries, in ordinary physical row-major order. Next come the ascending and boundary-first 160 × 160 transformations in little-endian signed int16 row-major order. Left multiplication maps ordinary rows to the corresponding transformed frame. fixtures.json contains original HNF identities, signed incumbent coordinates and exact row recipes for each attained word. An attained word's digest uses its 512 signed coordinates in little-endian int64 order. tables.json.gz records ranks, exact determinants in hexadecimal, selected code degrees and rational cosines, and all corresponding rounded bounds. SHA256SUMS covers the distributed files.
