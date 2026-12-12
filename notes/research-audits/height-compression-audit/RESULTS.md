# Stable-span preprocessing and the rounding control

The input-only preprocessing recovered the eight-dimensional invariant sublattice that carries all 505 vectors of squared norm at most 3B. On this input, nearest-grid rounding then changed the shortest shell from 16 words to 24 even though it preserved the marking. No Frank–Tardos algorithm was run. [Exact checked output](../../../code/research-audits/height-compression-audit/verified.json) · [Frozen protocol](PROTOCOL.md)

Take H=2²⁵⁶ and three four-coefficient lanes. The physical form is H(‖a‖²+⟨a,b⟩+‖b‖²)+‖a‖²+‖b‖²+H³‖c‖². The public coordinates use the shear I+H²e₁₂e₁ᵀ. The largest Gram and action entries have 1,793 and 513 bits, respectively. One original minimizer in those public coordinates is e₁−2⁵¹²e₁₂. The Gram LLL convention, HNF saturation and second reduction are prescribed by the frozen source. [Input constructor and preprocessing](../../../code/research-audits/height-compression-audit/replay.py)

The first reduced vector gave B=H+1. Eight of twelve reduced columns passed the squared-energy cutoff 2²⁴B. Their 32 marked rotations generated a rational space of rank eight. After taking its integral saturation and reducing again, the largest Gram and marking entries had 257 and one bits. The original and active complete balls both gave the following signed counts. A third calculation enumerated the physical (aᵢ,bᵢ) pairs using the exact two-variable form and agreed word-for-word in public coordinates.

| Squared energy | Words |
|---|---:|
| 0 | 1 |
| H+1 | 16 |
| H+2 | 8 |
| 2H+2 | 96 |
| 2H+3 | 96 |
| 2H+4 | 24 |
| 3H+2 | 8 |
| 3H+3 | 256 |

Ambient and active enumeration visited 1,509 and 1,505 nodes, respectively. The independent physical enumeration considered 25 possible pairs at one site, retained nine, and visited 765 recursive nodes over four sites. In the negative control, round each entry of 32G_active/B to the nearest integer. Its minimum was 32 in the scaled integer matrix, with 24 signed minimizers. All 16 original minimizers survived. The eight false positives had original energy H+2. The rounded marking isometry was checked exactly. The rounded-shell enumeration visited 101 nodes.

The original frozen invocation stopped before enumeration because python-flint does not implement integer matrix division with the floor-division operator. That error and the frozen source are retained. A separate, hashed retry replaced only this operation by entrywise exact integer division, checking every remainder and the original basis identity. The complete retry took 0.084 seconds locally, including both LLL calls (0.011 and 0.0024 seconds) and the independent enumeration. No cutoff, input or expected shell was changed. [Original failure](../../../code/research-audits/height-compression-audit/results.json) · [Retry manifest](../../../code/research-audits/height-compression-audit/retry-manifest.json) · [Repair](../../../code/research-audits/height-compression-audit/replay_fixed.py)

The original freeze SHA-256 is `810f06a1cc8acc87329ad39c47d82b744ecb2bd6dfe36b20c76e9b40bbff301f`. The pre-evaluation retry SHA-256 is `a06ea472305428eab431082f5a6ee09801a9329d9925397fb5399e02a369e828`. To reproduce without touching the record, copy the folder to a new repository-relative audit directory, omit `verified.json` from the copy, and run `python3 -B replay_fixed.py --run` there with python-flint. The retry checks both manifests and all original source hashes.
