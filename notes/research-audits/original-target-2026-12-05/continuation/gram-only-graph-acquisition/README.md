# Recovering the coefficient Gram from a distorted Construction A metric

All four frozen degree-four, rank-two inputs yielded their exact hidden coefficient Gram $G_0=B^TB$. The decoder received only the integral $8\times8$ Gram $G=B^THB$, its marked action $J$, and the common parameters $p=2$, $s=60$, $\rho=49/50$. Exact enumeration in dimension 16 returned 3,740 pairs over the four cases. Every pair satisfied $2z=G_0u$ and its recorded price passed an independent native-coordinate check after selection. Each public call finished within 0.19 local wall seconds; the budget was 30 seconds per case.

This is a classical test with a supplied distortion interval. It recovers the ordinary coefficient Gram in each hidden basis. Recovering a native basis, extracting the canonical filtration, timing a quantum algorithm and estimating coverage on unspecified metrics are separate questions. [Protocol](../../../../../code/research-audits/original-target-2026-12-05/continuation/gram-only-graph-acquisition/protocol.json) · [Public matrices](../../../../../code/research-audits/original-target-2026-12-05/continuation/gram-only-graph-acquisition/public.json) · [Full results](../../../../../code/research-audits/original-target-2026-12-05/continuation/gram-only-graph-acquisition/results.json) · [Every priced pair](../../../../../code/research-audits/original-target-2026-12-05/continuation/gram-only-graph-acquisition/points.jsonl)

| Input | Residue code | $[\mathbb Z^8:I]$ | Native eigenvalue enclosure | Search nodes | Empty integer intervals | Pairs incl. zero | Columns tried to reach rank 8 | Public time (s) |
|---|---|---:|---|---:|---:|---:|---:|---:|
| 1 | Graph, odd-weight slope | 16 | [53,66] | 5,425 | 0 | 2,401 | 8 | 0.185 |
| 2 | Graph, even-weight slope | 16 | [53,70] | 379 | 0 | 121 | 8 | 0.039 |
| 3 | Direct sum of two chain ideals | 8 | [53,67] | 2,131 | 64 | 905 | 10 | 0.084 |
| 4 | Two coupled chain generators | 32 | [51,69] | 1,387 | 256 | 313 | 8 | 0.058 |

The two chain codes have binary dimensions 5 and 3, respectively. Both are nonfree over the four-dimensional residue ring $\mathbb F_2[X]/((X+1)^4)$. This statement concerns their reduction mod 2. The four inputs use two full degree-four tracks over the characteristic-zero ring. Each metric uses a nonscalar invariant symmetric integer matrix $H$, and the listed eigenvalue bounds are exact Gershgorin enclosures. Each hidden basis incorporates 24 predetermined unimodular column operations.

## Why this cap separates the graph

For a public integer pair $(u,z)$, write $b=Bu$ and $y=B^{-T}z$. Then $b\in I\subseteq\mathbb Z^8$ and $py\in\mathbb Z^8$ because $p\mathbb Z^8\subseteq I$. Put $d=py-b$. In an orthonormal eigenbasis of $H/s$, the pair price is the sum of
$$
p^{-1}\big[a(t)b_i^2+2(t^{-1}-\rho)b_id_i+t^{-1}d_i^2\big],
\qquad a(t)=t+t^{-1}-2\rho .
$$
The bound $5/6\le t\le7/6$ gives $a(t)\le11/150$. If $d\ne0$, minimizing separately over real $b_i$ gives a price at least $(1-\rho^2)\|d\|^2/(p\max a)\ge27/100$. If $b=pe_i$ and $y=e_i$, the pair is integral in public coordinates and has price at most $p\max a=11/75$. Thus the ball of cap $9/50$ excludes every off-graph pair and contains eight independent axes, with both signs. The relation $d=0$ is equivalent to $2z=B^TBu$. The full rational span therefore determines $G_0$ uniquely.

The decoder checked the marked action on $G$, listed the full closed pair ball by exact rational ellipsoid enumeration, and selected the first eight independent projected columns $U$ in sorted order with partners $Z$. It formed $2ZU^{-1}$ and checked the relation on every returned pair, along with full pair-span rank, integrality, symmetry, positive definiteness, and invariance under $J$. Only after all four public GP calls did the verifier compare those matrices with the held-out $B^TB$ and reconstruct the native doubled axes. All 64 signed axis checks passed. The search visited 9,322 nodes and encountered 320 internal nodes with an empty integer interval. No case timed out or required a retry. [Selector](../../../../../code/research-audits/original-target-2026-12-05/continuation/gram-only-graph-acquisition/selector.gp) · [Driver and verifier](../../../../../code/research-audits/original-target-2026-12-05/continuation/gram-only-graph-acquisition/run.py) · [Held-out reference](../../../../../code/research-audits/original-target-2026-12-05/continuation/gram-only-graph-acquisition/verification-only.json)

## Reproduction and freeze

The frozen manifest SHA-256 is `9e73610682e119e699ac4a95b3cf25f246f269fe6aca502c65c3e7133c2b4507`. It includes the generators, both public programs, complete inputs and held-out records, protocol, and GP binary digest. A pre-freeze syntax check caught a reserved GP name and the setup was pointed to the installed SymPy environment before the manifest was created. No candidate enumeration was run during preflight.

For an exact replay with the recorded GP installation, copy this folder while omitting `results.json` and `points.jsonl`. In that copy run `/Users/sasha/.venvs/global/bin/python -B run.py` with SymPy 1.14.0. The driver verifies hashes and refuses to overwrite an existing ledger. The complete corpus can also be regenerated by copying the three source files to an empty directory and running `fixture.py`. [Generator](../../../../../code/research-audits/original-target-2026-12-05/continuation/gram-only-graph-acquisition/fixture.py) · [Manifest](../../../../../code/research-audits/original-target-2026-12-05/continuation/gram-only-graph-acquisition/manifest.json)
