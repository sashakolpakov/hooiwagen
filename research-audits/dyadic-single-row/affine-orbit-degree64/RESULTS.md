# Blind affine-orbit result at degree 64

The frozen selector returned a word of squared energy **47**. The certified minimum is **4**. No proposal reached any of the 256 signed minimizers. The single worker completed all eight anchors in 46.8755 seconds, within its 60-second wall-clock limit. [Freeze](frozen.json) · [Public input receipt](public-receipt.json) · [Locked selector output](results.json)

| Proposals | Number scored | Best nonzero squared energy |
|---|---:|---:|
| Gram-LLL columns | 64 | 47 |
| Signed column pairs | 4,032 | 72 |
| Nearest-plane residuals | 32,768 | 47 |

There were eight zero residuals. A further 17,488 residuals had positive energy strictly below that of their own target. The eight best nonzero corrected energies in anchor order were \(66,47,47,47,47,47,47,47\). Every scored energy, including failures and repetitions, is retained in proposal order. [Run log](progress.jsonl) · [Frozen selection rule](protocol.md)

After the selector output was locked, the comparison checked the 256 distinct archived words in the public Gram and repriced every recorded winner. The exact lower bound comes from the earlier exhaustive fractional-coset enumeration. This experiment used one scrambled presentation and did not repeat that enumeration. [Post-selection comparison](comparison.json) · [Independent enumeration output](../half-class-coupling-replay/check.out)
