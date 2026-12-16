# Two full-ideal lower bounds from the public cofactor certificate

Every nonzero vector in the official seed-zero rank-512 ideal has squared coefficient length at least **1,120,604**. At rank 1,024 the bound is **1,082,809**. The public cofactor certificate gives starting bounds of 1,118,619 and 1,082,344. One dual scalar per input already raises these to 1,118,809 and 1,082,398. The two degree-64 child bases strengthen them further.

| Official rank | Public class floor | One scalar | Full replay | Nodes | Leaves |
|---:|---:|---:|---:|---:|---:|
| 512 | 1,118,619 | 1,118,809 | 1,120,604 | 5,112 | 0 |
| 1,024 | 1,082,344 | 1,082,398 | 1,082,809 | 3,927 | 0 |

## Replay

Use Python 3.11 or later with python-flint (tested with 0.9.0). Extract the two official text files. Set `PUBLIC` to the published repository at revision `d042663f` and `INPUTS` to their directory. Run the following from the directory containing this verifier.

```sh
BENCH="$PUBLIC/code/experiments/coefficient-prime-panels/darmstadt/benchmarks"
python3 "$BENCH/rank_scaling_transfer.py" "$INPUTS" > class-replay.json
python3 verify.py class-replay.json \
  "$INPUTS/ideallatticedim512index1024seed0.txt" \
  "$INPUTS/ideallatticedim1024index2048seed0.txt"
```

The first command repeats the published inventory and orientation tests with its checked class rows. Its `--recompute` flag reruns the final shared-orientation calculation in PARI/GP. Instructions for generating the earlier class rows are in the public benchmark. The second command authenticates the published cofactor receipt and both HNFs. It verifies every HNF row, child basis membership, determinant and every closed enumeration branch. Add `--only-scalar` to run the basis-free calculation with just `params.json`. [Public upstream verifier](https://github.com/sashakolpakov/hooiwagen/blob/d042663f/code/experiments/coefficient-prime-panels/darmstadt/benchmarks/rank_scaling_transfer.py) · [Official instances](https://www.latticechallenge.org/ideallattice-challenge/index.php)

## Proof

Let $P$ be the index of the official evaluation ideal in the dyadic cyclotomic field of degree $n$. The published cofactor theorem gives $|N(x)|\ge 17{,}049{,}090P$ for each nonzero original word $x$. Its full real profile $x\bar x$ has positive conjugates of mean $q(x)$ and product $|N(x)|$. Set $d=n/2$. In a real subfield of degree $m$ let $H$ be its relative norm. It lies in the child evaluation ideal since the defining product includes $x\bar x$ and the other factors are integral.

Put $g=d/m$, $B$ the tested cap, and $y_i=H_i^{1/g}/B$. If $q(x)\le B$, the arithmetic–geometric mean inequality within each fiber gives $\sum y_i\le m$. Their product is at least $(a/B)^m$ for any rational $a\le(17{,}049{,}090P)^{1/d}$. A second application of the same inequality shows $y_i((m-y_i)/(m-1))^{m-1}\ge (a/B)^m$. The verifier finds an upper bound $U$ on $\max y_i$ by integer bisection. The elementary inequality $t-1-\log t\ge(t-1)^2/(2\max(1,t))$ and the product bound now give

$$
\frac1m\sum_i(H_i-B^g)^2\le B^{2g}\,2U(B/a-1)(1+U+\cdots+U^{g-1})^2 .
$$

In the integral real cosine basis this squared distance is the integer form with diagonal $1,2,\ldots,2$. In degree 32 a dual reading separates the entire closed ball from the evaluation kernel. In degree 64 both supplied bases have determinant $P$, and the constant basis element maps to 1, so membership proves fullness. Fraction-free elimination followed by complete integer enumeration gives zero leaves. Thus no nonzero original word can meet either tested cap. The proof works for full-degree words and does not require a primality claim about $P$.
