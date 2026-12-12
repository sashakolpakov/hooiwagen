# The paired-column extension certifies the previously declined presentation

The unchanged extension independently recovered and certified squared minimum **six and all 2,048 signed shortest vectors** on presentation …401. The difference of rounded columns 847 and 912 had squared energy 18 and was the only positive representation through the cap of 36. The run completed in 27.06 seconds under an independent 120-second cap. The recovered archived frame matched byte for byte, and all non-timing fields matched. [Replay and artifact hashes](../../../../code/research-audits/cm-packet-audit/public-solver-replay/401-extension-audit.json) · [Full solver output](../../../../code/research-audits/cm-packet-audit/public-solver-replay/401-extension-audit.stdout.json)

The earlier Gram-only holdout missed the native target on every rounded column of this presentation. The earlier integrated solver also declined because its cheapest individual proposal had energy 512. This paired-column extension was specified after that failure; its archived protocol records that it was fixed before paired costs were inspected. It is a successful follow-up on the same input. The unchanged integrated solver's result remains three successes in four presentations. [Original four-case replay](RESULTS.md) · [Pair extension's archived protocol](../../odd-graph-block-distance/holdout-401-pairs/PROTOCOL.md)

## Count and the unique affordable pair

The 2,048 labels comprise 1,024 input units and 1,024 rounded columns. Each unordered label pair with repetition contributes its sum and its difference. The total is $2\binom{2049}{2}=4,196,352$ representations. The diagonal contributes 2,048 differences equal to zero and 2,048 doubled columns. Across the raw/rounded families there were also 140 zero differences. The total was 2,188 zero and 4,194,164 positive representations. Overall sign is redundant and different representations can describe the same vector.

| Families | Representations per sign | Minimum positive difference | Minimum positive sum | Count through 36, both signs |
|---|---:|---:|---:|---:|
| Raw/raw | 524,800 | 1,010 | 606 | 0 |
| Raw/rounded | 1,048,576 | 602 | 598 | 0 |
| Rounded/rounded | 524,800 | **18** | 592 | 1 |

A separate 6.13-second calculation reconstructed the rounded columns from the public Gram and priced all 4,196,352 representations independently using the public output frame. With $F^tGF=6I$, squared Euclidean length of the frame pairing vector $F^tGv$ is six times $v^tGv$. The direct row-by-row scan reproduced every group's positive minimum, multiplicity, bounded count and zero count. [Independent price calculation](../../../../code/research-audits/cm-packet-audit/public-solver-replay/401-extension-audit-prices.py) · [Exact counts](../../../../code/research-audits/cm-packet-audit/public-solver-replay/401-extension-audit.prices.json)

## Axis recovery and certification

Dividing the selected energy-18 word by the sparse factor $1-X^{33}-X^{350}$ produced an integral energy-six axis. Two exact autocorrelation matches were checked; the other division was nonintegral. To fill the complementary orbit, the solver priced 1,024 projected unit columns and 523,776 projected differences. The best projected integer cost was three, with four ties and least unit cost seven. The first tried difference, $e_{116}-e_{872}$, gave an energy-18 lift. Division by $1-X^7-X^{30}$ succeeded on the first candidate and yielded the second orthogonal axis. The public verifier checked the complete frame Gram, all 1,024 original Gram columns modulo both primes, binary distance eight, and 52,700 square minors. [Archived frame](../../../../code/research-audits/odd-graph-block-distance/holdout-401-pairs/full-frame.npy.gz)

The run used an isolated temporary directory with the manifest, protocol, source and the two public input files. The archived result and frame were absent. A Python audit hook blocked repository reads; no blocked request occurred. The frame and result named in the local file log were newly written outputs. Every manifest source and input hash matched before and after the run. The SHA-256 of the reproduced decompressed NumPy frame is aa5ee462e5cada8d6523f7a410edb9b71a334ee11d14302912d42f9d81b03d18. [Isolation wrapper](../../../../code/research-audits/cm-packet-audit/public-solver-replay/401-extension-audit.py) · [File access log](../../../../code/research-audits/cm-packet-audit/public-solver-replay/401-extension-audit.stderr.txt)
