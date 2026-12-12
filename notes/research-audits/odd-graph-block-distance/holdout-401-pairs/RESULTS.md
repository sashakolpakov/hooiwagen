# Public pair search on holdout 401

The written Gram matrix and the integral marking for presentation 20261206512401 yielded a complete frame in 27.232 seconds. Its 1,024 columns and their negatives are exactly the 2,048 shortest vectors of this lattice. Each has squared norm six. The original single-column experiment declined on this presentation. This follow-up used a pair menu fixed after that decline and before computing pair costs. The running time and success rate on other presentations remain unmeasured for this menu.

Of the 4,196,352 signed pair representations tested, exactly one had positive squared norm at most 36. It was the difference of rounded columns 847 and 912, with squared norm 18. The least positive squared norms in the menus were as follows.

| Column families | Difference | Sum |
| --- | ---: | ---: |
| Raw and raw | 1,010 | 606 |
| Raw and rounded | 602 | 598 |
| Rounded and rounded | 18 | 592 |

Two factors had the required autocorrelation. The first gave a nonintegral quotient. The second, the polynomial $1-X^{33}-X^{350}$, produced the first axis. In its orthogonal complement the algorithm tested 1,024 projected columns and 523,776 projected differences. The least positive projected column cost was seven. Four differences attained the minimum cost of three. The first in the prescribed order, columns 116 minus 872, yielded the second axis. Each axis produced 512 marked rotations.

The standalone verifier read only the public Gram and the saved frame. It checked the entire frame Gram, recovered binary distance eight and checked 52,700 finite-field minors. Its output reproduced the full-shell conclusion. The decompressed NumPy frame has SHA-256 `aa5ee462e5cada8d6523f7a410edb9b71a334ee11d14302912d42f9d81b03d18`. The numerical scope is one presentation of one lattice.

The protocol, signed-pair counts and candidate decisions are in [PROTOCOL.md](PROTOCOL.md), [manifest.json](../../../../code/research-audits/odd-graph-block-distance/holdout-401-pairs/manifest.json) and [result.json](../../../../code/research-audits/odd-graph-block-distance/holdout-401-pairs/result.json). To independently verify the saved output from the repository root, run

```sh
python3 -B research-audits/odd-graph-block-distance/verify_frame.py \
  research-audits/cm-packet-audit/rounded-gs-scramble-holdout/data/20261206512401.public.npy.gz \
  research-audits/odd-graph-block-distance/holdout-401-pairs/full-frame.npy.gz
```
