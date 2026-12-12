# A frozen coherence selector on Gaussian convolution Grams

On 480 supplied-chart Gaussian inputs, **316 met the floating-point sufficient conditions** for the signed axes to be the complete shortest shell. At degree 1,024 the counts were **0, 17, 20, 20** out of 20 for one, two, three and four filters. Four filters passed on every draw in this panel. One filter passed only three times across all six degrees. These finite counts describe the specified independent Gaussian ensemble. The numerical tests on the large inputs do not certify their true shells.

| Degree | 1 filter | 2 filters | 3 filters | 4 filters |
|---:|---:|---:|---:|---:|
| 32 | 2/20 | 12/20 | 18/20 | 20/20 |
| 64 | 1/20 | 10/20 | 18/20 | 20/20 |
| 128 | 0/20 | 10/20 | 20/20 | 20/20 |
| 256 | 0/20 | 12/20 | 20/20 | 20/20 |
| 512 | 0/20 | 16/20 | 20/20 | 20/20 |
| 1,024 | 0/20 | 17/20 | 20/20 | 20/20 |
| **Total** | **3/120** | **77/120** | **116/120** | **120/120** |

Of 316 passes, 247 used $B<2$ and 69 used the two-coordinate comparison. All 164 other inputs are accounted for: 122 had $Tc\ge1$ and 42 had $Tc<1$ with $B\ge3$. None failed the forward two-coordinate comparison after reaching it. Each outcome and every measured quantity is recorded by degree, filter count, and independent seed. [Complete results](../../../../../code/research-audits/original-target-2026-12-05/continuation/random-convolution-selector/results.json) · [Frozen inputs and array hashes](../../../../../code/research-audits/original-target-2026-12-05/continuation/random-convolution-selector/cases.json)

## Selector and ensemble

For filter coefficients independently distributed as $N(0,1/n)$, let $H=\sum_{j=1}^k M_{f_j}^T M_{f_j}$, where $M_f$ is negacyclic convolution in the standard power basis. Set $T=H_{00}$, $d=(H^{-1})_{00}$ and $c=\max_{i\ne0}|(H^{-1})_{0i}|$. Negacyclic invariance makes these bounds common to all rows. For any nonzero integer $z$ through axis cost $T$, compress $H^{-1}$ to the support of $z$. The coordinate projection has squared operator norm at most $d+(|\mathrm{supp}(z)|-1)c$ in metric $H$. Hence
$$
 \|z\|_2^2\le T\big[d+(\|z\|_2^2-1)c\big].
$$
When $Tc<1$, rearrangement yields $\|z\|_2^2\le B=T(d-c)/(1-Tc)$. If $B<2$, only the axes survive. If $B<3$, every extra candidate is a signed pair of distinct coordinates. Its energy is at least $2(T-f)$ for $f=\max_{i\ne0}|H_{0i}|$. The test $2(T-f)>T$ then excludes all ties as well.

The signed FFT uses the odd frequency grid; conjugate frequencies are paired. For the ideal real Gaussian model, at the $n/2$ distinct pairs the eigenvalues are independently Gamma with shape $k$ and unit scale. This explains why inverse moments depend strongly on the number of filters. At degree 1,024 the observed median $Td$ was 7.849, 1.991, 1.484 and 1.333 for one to four filters. The median $Tc$ was 3.229, 0.283, 0.129 and 0.093, respectively.

## Exact degree-eight controls

Sixteen additional cases used different seeds. The Gaussian draws were rounded to coefficients in $2^{-20}\mathbb Z$. For each one an independent program formed the integral scaled Gram directly, evaluated the selector by exact rational arithmetic, and enumerated the complete closed physical ball through $T$ using exact LDL bounds. It compared the entire signed first shell with the sixteen coordinate axes. **The exact sufficient condition passed 9/16; those nine had exactly the axis shell.** Of the seven inconclusive controls, two also had exactly the axis shell and five had a cheaper shell. The floating and rational selector decisions agreed on all sixteen rounded arrays. Every measured shortest shell had sixteen words, so cardinality alone would have missed the five different shells. [Exact reference program](../../../../../code/research-audits/original-target-2026-12-05/continuation/random-convolution-selector/exact.gp) · [Shared complete ellipsoid routine](../../../../../code/experiments/exact_gram_ball.gp)

## Freeze and cost

The manifest SHA-256 is `7480cf603155c0f42054592e96c0dd2f005231c71f35b4e6d00253cd8e615118`. The rule, code, all 496 independent seeds, and a hash of every generated coefficient array were fixed before the first metric evaluation. The large runs used binary64 FFTs; their largest relative imaginary coefficient was $4.45\times10^{-14}$ and the largest relative discrepancy between the FFT diagonal and direct coefficient norm was $4.26\times10^{-16}$. These are arithmetic diagnostics. Only the rounded controls were certified exactly. There were no arithmetic failures or timeouts. The large FFT evaluations took 0.0454 local seconds in aggregate, excluding draw generation and ledger I/O. The sixteen GP references took 0.422 local seconds including startup.

To replay with the recorded NumPy and GP, copy this folder along with the hashed ellipsoid routine at its relative path. Omit `results.json` from the copy and run `python3 -B run.py run`. The driver checks every input hash and refuses to overwrite a ledger. [Protocol](../../../../../code/research-audits/original-target-2026-12-05/continuation/random-convolution-selector/protocol.json) · [Manifest](../../../../../code/research-audits/original-target-2026-12-05/continuation/random-convolution-selector/manifest.json) · [Generator and selector](../../../../../code/research-audits/original-target-2026-12-05/continuation/random-convolution-selector/run.py)
