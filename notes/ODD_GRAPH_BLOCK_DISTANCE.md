# The complete shortest shell of the frozen 1,024-dimensional graph

From the public Gram matrix and scalar action alone, the solver returns **all 2,048 signed shortest vectors at squared norm six** on this degree-512, rank-two input. The columns of its integral output matrix and their negatives give the shell in the written basis. An independent verifier proves completeness from the Gram and this matrix. [Public solver](../code/research-audits/odd-graph-block-distance/solve_public.py) · [Verifier](../code/research-audits/odd-graph-block-distance/verify_frame.py)

## Reproduce the public computation

Run from the repository root with NumPy, SciPy and python-flint installed. The certificate uses Python assertions. The command below keeps them active even if the environment sets PYTHONOPTIMIZE. Append `--write-frame shortest.npy.gz` with a new output path to save the vectors.

```sh
python3 -E -B research-audits/odd-graph-block-distance/solve_public.py research-audits/cm-packet-audit/odd-graph-512-lll/public.gp.gz research-audits/cm-packet-audit/klein-basis-overhead/original-public-action.npy.gz
```

The solver prices all 1,024 rounded Gram–Schmidt columns exactly. On the original input, column 615 was the first of 26 at squared norm six. Its scalar rotations gave 512 orthogonal vectors. Projecting column 72 perpendicular to their span and clearing the denominator supplied the other 512 by rotation. The verifier checks the full frame Gram, derives the binary and ternary graph relations from its pairings and checks every written basis vector against both. On the original frame this gave relative shift 20 and the small-field proof below.

| Presentation of the same lattice | Least proposed squared norm | Unified result | Seconds |
|---|---:|---|---:|
| Original | 6 | Complete shortest shell | 18.44 |
| Fresh 401 | 512 | Declined at cap 36 | 2.74 |
| Fresh 402 | 24 | Complete shortest shell | 24.37 |
| Fresh 403 | 36 | Complete shortest shell | 26.50 |

The initial column selector was frozen before the three fresh presentations were tested. The cyclotomic division and projection steps were developed afterward. The combined replay used the same rules on all four inputs. On 402 and 403 the verifier recovered relative shifts 2 and 7 and checked 52,700 minors in each chart. Timings come from four concurrent local processes. [Commands, hashes, counts and outcomes](../code/research-audits/odd-graph-block-distance/unified-public-run.json) · [Exact division](research-audits/odd-graph-block-distance/SPARSE_PHASE_DIVISION.md) · [Fresh frame recovery](research-audits/odd-graph-block-distance/fresh-frame-results/RESULTS.md)

After the 401 miss, a separate protocol fixed a larger search before inspecting pair costs. It tested 4,196,352 signed pairs of raw and rounded columns. Exactly one had positive squared norm through 36. The difference of rounded columns 847 and 912 had squared norm 18 and supplied the first axis. Projected columns 116 minus 872 supplied the other axis after division. This run took 27.232 seconds. A standalone replay recovered relative shift 8 and certified all 2,048 shortest vectors from its frame and the public Gram. All four presentations now have exact solutions. [Pair-search protocol, results and reproducible verification](research-audits/odd-graph-block-distance/holdout-401-pairs/RESULTS.md)

## Energy and track support

The verified graph consists of \((u,v)\in R^2\) with \(v=Fu\bmod 6\), \(R=\mathbb Z[X]/(X^{512}+1)\), and squared energy \((\|u\|_0^2+\|v\|_0^2)/6\). Write each track in 16 blocks indexed by coefficient position modulo 16. The binary slope \(a(X^{32})\) preserves these residues, and its length-32 binary seed code has Hamming distance eight by exhaustive enumeration of the 65,535 nonzero messages. A block with nonzero binary residue therefore costs at least eight units of numerator energy. A binary-zero block costs at least four per occupied track, since its entries are even. Consequently any pair of numerator energy at most 36 uses at most nine of the 32 track blocks. Projection to either odd field component can only reduce these supports.

Put \(Z=X^{16}\). Over \(\mathbb F_3\), \(Z^{32}+1\) has factors \(g_\pm=Z^{16}\pm Z^8+2\), and \(g_\pm(X^{16})\) are irreducible as well. Each upper component has the basis \(1,X,\ldots,X^{15}\) over the smaller field \(E_\pm=\mathbb F_3[Z]/g_\pm\). There the odd condition is \(v=M_tu\), a \(16\times16\) multiplication matrix for an invertible scalar. A nonzero component with total support at most nine would have one lane of weight \(b\le4\). Use \(M_t\) or its inverse, and rotate both lanes by a power of \(X\) so the input support contains index zero.

For \(b=1\) all 16 output entries are nonzero. For the other cases the verifier fixes the input columns, partitions the output rows, and checks every square minor on \(b\) rows in any one group. A nonzero minor excludes vanishing on those rows.

| Input support \(b\) | Row group sizes | Supports checked | Minors per sign and direction | Maximum zero output rows |
|---|---|---:|---:|---:|
| 2 | Eight pairs | 15 | 120 | 8 |
| 3 | Four groups of four | 105 | 1,680 | 8 |
| 4 | 5, 5, 6 | 455 | 11,375 | 9 |

In each case the input weight plus the resulting output weight exceeds nine. All 52,700 minors passed over the two fields and two directions. Thus an odd-nonzero word costs at least 40 in numerator energy. Any word through 36 is \(3w\) with \(w\) in the binary lattice and \(\|w\|_0^2\le4\). Distance eight leaves only zero and the signed double axes for \(w\). This proves the entire shell without computing the minimum ternary Hamming distance.

## Independent checks

The smaller partition verifier reads the slope from the recovered Gram and uses 18,384 determinants. Another verifier covers all 28,048,800 nine-subsets by rotation representatives of larger column sets and checks 6,440 ranks. A third proof uses eight blocks and both degree-32 field factors. Finally, transporting the \(1,024\) unsigned axes back to written coordinates gives \(W^{\mathsf T}G W=6I_{1024}\) exactly. The maximum absolute written coefficient is 40. The signed shell in the specified order has SHA-256 d00ac481fa4c3406574b45e2e93ed07f6974968680a128137dd977b76b8299a0. The uncompressed public Gram has SHA-256 5ef8545b25bd92d095bccb8d8dfc7eadd2de4b8d940ebdc0620ac7ed20ee8a69. [Second partition proof](research-audits/odd-graph-block-distance/PARTITION_CHECK.md) · [Cover verifier](../code/research-audits/odd-graph-block-distance/check_cover.py) · [Eight-block verifier](../code/research-audits/odd-graph-block-distance/small_cap/full_shell.py) · [Written-coordinate recovery](../code/research-audits/odd-graph-block-distance/public_minimizers.py)

## Scaling in a supplied chart

More generally fix an odd modulus \(p\), an interleaving into \(m\) blocks, and a binary code of distance at least eight respecting those blocks as a direct sum. Assume each odd field component has degree \(m\) over the corresponding lower field \(E\), and verify invertibility of the odd slope. At numerator cutoff \(4p^2\), at most \(s=p^2\) track blocks occur. Checking all supports of at most \(s\) columns of \([M_t\mid-I]\) in both components costs \(O_{m,p}(1)\) field rank tests, polynomial bit complexity at fixed \(m,p\). For \(m\ge s\) the sufficient condition holds for almost every uniform unit slope in the upper field as \(|E|\) grows. There are \(O_{m,s}(|E|^{s-1})\) possible nonzero pairs of aggregate support at most \(s\) modulo a common scalar in \(E^\times\). Each pair with nonzero first lane determines at most one of \(|E|^m-1\) slopes. A union bound handles the two components even when their slopes are correlated with uniform marginals. Whenever the rank tests pass, division by \(p\) and the binary distance leave only the signed \(2p\)-axes through squared energy \(2p\). This improves the practical cost of verifying the chart at fixed cutoff. Sparse coefficient enumeration in a supplied chart already gives polynomial asymptotic complexity at fixed \(p\).

The archived change of coordinates gives an independent certificate for the original presentation. It maps the shell to the signed numerator vectors six times the coordinate axes. [Archive-based verifier](../code/research-audits/odd-graph-block-distance/certify.py) · [Exact output](../code/research-audits/odd-graph-block-distance/certificate.stdout) · [Frozen fresh-presentation protocol and outcomes](research-audits/cm-packet-audit/rounded-gs-scramble-holdout/RESULTS.md)
