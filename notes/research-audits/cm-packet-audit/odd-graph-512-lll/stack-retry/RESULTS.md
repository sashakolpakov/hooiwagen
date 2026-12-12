# A larger PARI stack reached the 120-second wall cap

The unchanged public Gram-LLL call loaded the degree-512 fixture and grew its PARI stack from 768,000,000 to 1,536,000,000 bytes. With the ceiling set to 4,000,000,000 bytes it reached the original 120-second time limit and returned **zero columns**. The native membership test remains uncomputed. This distinguishes the first run's immediate stack overflow from the bounded computation after permitting stack growth. Neither run determines how often LLL finds a qualifying word. [Original failure](../RESULTS.md) · [Frozen retry protocol](PROTOCOL.md)

| Measured quantity | Retry |
|---|---:|
| GP child wall time including termination | 120.035 s |
| GP user / system CPU time | 111.149 / 0.545 s |
| GP peak resident memory, child-specific wait4 | 1,704,116,224 bytes |
| Minimum available host memory sampled | 11,194,597,376 bytes |
| System swap-out / page-out counter increments | 0 / 0 |
| Complete columns returned / expected | 0 / 1,024 |

The parent sent SIGKILL at the wall cap. The interpreter had printed the public-Gram-loaded marker and a stack-growth warning; it never printed the LLL-completed marker. The 468 memory samples stayed above the frozen pressure cutoff. System swap-ins increased by 445 during this run and cannot be attributed to the GP child. The public input SHA-256 was 5ef8545b25bd92d095bccb8d8dfc7eadd2de4b8d940ebdc0620ac7ed20ee8a69. The pre-execution retry manifest SHA-256 was da5f8277016f3d3e0ba2544bf4d2d8113783f360dcad9509a75f921de2367085. [Manifest](../../../../../code/research-audits/cm-packet-audit/odd-graph-512-lll/stack-retry/manifest.json) · [Full measured result](../../../../../code/research-audits/cm-packet-audit/odd-graph-512-lll/stack-retry/results.json)
