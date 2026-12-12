# Post hoc profile-ray test on the degree-64 unitary ideal

The written basis and the archived Gram–LLL basis with parameter 3/4 both miss every shortest-profile ray, even when one can fit arbitrary nonnegative real weights to the guides. The archived Gram–LLL basis with parameter 99/100 reaches the first of two shortest profiles through five individual columns and misses the second with its entire cone.

The example uses the canonical coefficient metric on the nonprincipal unitary ideal $I=(P_9/P_{200})^2$ of $R=ℤ[X]/(X^{64}+1)$, where $P_s=(257,X-s)$. Its certified minimum is four. Its 256 signed shortest vectors form two rotation orbits, each giving the Hermitian profile of one representative. The original experiment established completeness. This retrospective calculation uses the full reference shell to evaluate the proposed guide rule. [Original fixture and completeness record](../no-descent-64/README.md)

## Guide family and exact certificate

Let $τ(X)=-X$. A positive guide $v$ hits the relative ray of $h$ precisely when $v/h$ is fixed by $τ$. Failure at this half-turn excludes ratios in all proper subfields of the maximal real subfield, whose Galois group is cyclic of 2-power order. For each basis, the 129 generators consist of its 64 column profiles $v_j$, the 64 half-turn sums $v_j+τ(v_j)$, and the constant 1. They include the rays of all full Galois averages, which are positive rational constants. Normalizing any generator by a positive constant leaves the cone unchanged.

For each reference profile $h$, map a guide to $d_h(v)=vτ(h)-hτ(v)$. This real element is anti-invariant under $τ$. Its 16 power-basis coefficients at odd indices from 1 to 31 determine it. The checker uses numerator profiles from the common-denominator physical basis. In each failed case the saved integer functional is strictly positive on the 16-coordinate image of every one of the 129 generators. Linearity excludes a zero image for every nonzero nonnegative combination. Each positive case is verified by exhibiting a column with zero image. This test permits a separate fitted set of weights for each reference profile.

| Basis | First orbit, raw column hits | Second orbit, raw column hits | Orbits hit by the arithmetic mean | Orbits hit by the 129-guide cone |
|---|---:|---:|---|---|
| Written | 0 | 0 | Neither | Neither |
| Gram–LLL (3/4) | 0 | 0 | Neither | Neither |
| Gram–LLL (99/100) | 5 | 0 | Neither | First |

The calculation evaluates this guide family on one presentation. Other basis preprocessing, signed combinations, and guide construction that uses additional global information have different coverage questions.

## Reproduction

From the repository root, run the following with Python and python-flint.

```sh
python3 -B research-audits/dyadic-single-row/profile-ray-cone-replay/check.py
```

The script verifies the input hashes, the canonical Gram and action under the coordinate transport, the 256 signed reference vectors, and the exact integer certificates. It reads the saved basis transformations from the two earlier experiments. The default replay performs no reduction, shortest-vector search, or numerical optimization. [Public Gram and mark](../../../../code/research-audits/dyadic-single-row/no-descent-64/input.json) · [Sealed reference](../../../../code/research-audits/dyadic-single-row/no-descent-64/verification-only.json) · [Gram–LLL (3/4) columns](../../../../code/research-audits/dyadic-single-row/affine-orbit-diagnostic/all-columns64/results.json) · [Gram–LLL (99/100) transformation](../../../../code/research-audits/dyadic-single-row/no-descent-64/lll99-baseline/worker-result.json) · [Certificates](../../../../code/research-audits/dyadic-single-row/profile-ray-cone-replay/certificates.json) · [Replay output](../../../../code/research-audits/dyadic-single-row/profile-ray-cone-replay/check.out)

To reproduce certificate discovery, pass `--discover`. This path uses SciPy’s linear programming solver to propose a row, clears its scale, and verifies all signs in integer arithmetic before printing a certificate bundle. Different valid separating rows give the same verdict.
