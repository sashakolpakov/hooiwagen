# Selecting a shortest word by Fourier weighting

In dyadic degree \(n\) let \(P=\{x\in\mathbb Z^n:s(x)=0\bmod p\}\), where \(s(x)=\sum_{i<n}x_i\omega^i\) and \(\omega\) has order \(2n\) modulo the odd prime \(p\). Write \(S_e\) for the ordinary integer shell of squared norm \(e\), \(A_e=|S_e|\), \(M_e=|S_e\cap P|\), and \(\mu\) for the first positive occupied energy. A word in \(S_\mu\cap P\) gives a Gaussian target of minimum fiber price by the [terminal projection](NATIVE_TARGET_SELECTION.md).

## Selecting a word

Choose frequencies \(t_0,\ldots,t_{l-1}\) and coefficients of sum one. With \(\xi=\exp(2\pi i/p)\), define
\[
 K(s)=\sum_j w_j\xi^{t_js},\qquad
 U(v)=\sum_{x\in S_e\text{ extending prefix }v}|K(s(x))|^2,\qquad
 Z_e=U(\varnothing).
\]
Every native word contributes one. The child masses sum to the parent mass. Sampling each next digit in proportion to its child mass therefore returns a native word with probability exactly \(M_e/Z_e\) whenever \(Z_e>0\). Verify the completed word in the original congruence and metric.

To compute these masses, for each difference \(d=t_j-t_k\) tabulate the sum of \(\xi^{d\sum_{h\ge i}x_h\omega^h}\) over suffixes starting at position \(i\) of remaining energy \(b\). At the end of the word the table is one at zero energy and zero otherwise. At each step sum the next table over digits \(a^2\le b\), multiplying by \(\xi^{da\omega^i}\) and subtracting \(a^2\) from the remaining energy. Multiply a suffix value by the known prefix phase and sum with the filter autocorrelations. Through energy \(B\), the tables use \(O(nB^{3/2}l^2)\) operations, or \(O(nB^{3/2}l)\) on an arithmetic progression. No table is indexed by the numerical prime.

Given a computable menu and cap \(R\ge1\), try \(\lceil R\log(2/\delta)\rceil\) samples per filter at every positive energy through \(B\). Keep the least verified word. If one filter satisfies \(Z_\mu/M_\mu\le R\), failure probability is at most \(\delta\), including numerical error. For \(p<2^n\), the bound \(B=n\) follows by subtracting two distinct binary words with equal residue. Thus quasipolynomial menu construction, size, filter cost and \(R\) suffice on the native family. Only the true minimum needs a success estimate.

For finite precision put \(D=2\lfloor\sqrt B\rfloor+1\). An absolute error \(\eta\) in each child mass changes its conditional sampling distribution by total variation at most \(\min(1,2D\eta/U(v))\) after clipping to zero and normalizing. A zero approximate denominator can terminate the trial. The exact probability of visiting \(v\) is \(U(v)/Z_e\). On an occupied shell \(Z_e\ge1\), so total error per trial is at most \(2D(D+1)^{n+1}\eta\) by summing over the tree. Choose \(\eta\) to spend at most \(\delta/2\) across trials. The table entries have magnitudes at most \(D^n\). Guard bits for their additive recurrence, the filter one-norm and the elementary root evaluations are polynomial in \(n,\log p,\log(D+1),\log(l+1),\log(1+\|w\|_1)\) and \(\log(1/\eta)\).

For a sampler using fair bits, inverse cumulative sampling from a grid of \(2^b\) points adds at most \(D\,2^{-b}\) total variation per digit. Choosing \(b\) logarithmic in \(nD\) times the trial budget divided by the allowed error covers this implementation cost.

The deterministic variant discards prefixes with certified upper mass below one. With interval radii below \(1/8\), each retained prefix has true mass at least \(3/4\). At each depth there are at most \(4Z_e/3\) such prefixes since they partition a subset of the shell. At the root an upper mass below \(2n\) certifies emptiness because every nonzero word has \(2n\) distinct signed rotations. This search lists every native word on each examined shell and uses at most \(B+(4/3)nD\sum_{e\le\mu}Z_e\) prefix-mass evaluations through the minimum.

## Fitting a progression

For \(t_j=jg,\ g\ne0,\ l\le p\), let \(G_{jk}=\sum_{x\in S_e}\xi^{(k-j)g s(x)}\). Then \(Z_e=w^*Gw\). If at least \(l\) residues occur, the matrix dominates the Gram matrix of one \(l\)-row Vandermonde matrix. Its nodes have separation at least \(4/p\), and its norm is at most \(l\). Hence
\[
 \lambda_{\min}(G)\ge(4/p)^{l(l-1)} l^{-2(l-1)}.
\]
The optimum has cost at most \(A_e\) by comparison with \(K=1\). If fewer than \(l\) residues occur, the polynomial \(\prod_{s\ne0\ {\rm occupied}}(z-\xi^{gs})/(1-\xi^{gs})\) attains \(M_e\) and has coefficient one-norm at most \((p/2)^{l-1}\). These two estimates give an explicit common bound \(H\ge1\) on the Euclidean norm of an optimum with \(\log H=O(l^2\log(2p)+\log(1+A_e))\). Occupied nodes are only used to bound \(H\) in the proof.

Choose dyadic \(\lambda\) between \(\epsilon/(4H^2)\) and \(\epsilon/(2H^2)\), for \(0<\epsilon<1\). The sum-one solution for \(G+\lambda I\) is \((G+\lambda I)^{-1}{\bf1}/({\bf1}^*(G+\lambda I)^{-1}{\bf1})\). Its original cost is within \(\epsilon/2\) of optimal. Its condition number for the linear solve is at most \(1+lA_e/\lambda\) and the normalizing denominator is at least \(l/(lA_e+\lambda)\). Rational rounding with the sum restored to one can spend another \(\epsilon/2\) using \(\|G\|\le lA_e\). This bounds the bit cost of optimizing the weights once a step is chosen. The finite replay uses a larger fixed ridge and certifies its achieved mass directly.

## Random steps on the true minimum shell

Let \(s_0\) be the least support size of any actual minimum. For a uniformly random nonzero progression step \(g\), except with probability at most \(32l^4 2^{-s_0}\), **every** sum-one filter on that progression has true-minimum hit probability at most \(8l\,2^{-s_0}\). The weights may be chosen after seeing the step.

Partition the minima by their coordinatewise magnitudes. For a minimum \(f\) with support \(s\), its \(2^s\) sign choices belong to \(S_\mu\). Exactly \(f,-f\) are native. Any other native sign choice \(h\) would give a shorter nonzero native word \((f-h)/2\), since \(p\) is odd. Likewise a collision between two sign choices differing on a proper subset of the support would give a shorter native half-difference. A collision between opposite words must have residue zero. The sign cube therefore has one double residue and every other residue has multiplicity one.

Write \(D(t)\) for the normalized Fourier sum of the cube. Character orthogonality gives \(\mathbb E_{t\in\mathbb F_p}|D(t)|^2=(2^s+2)/4^s\). Each nonzero progression difference is uniform on the nonzero field elements. By Markov's inequality and a union bound, the chance that some off-diagonal entry of the cube's normalized frequency Gram matrix exceeds \(1/(2l)\) in magnitude is at most \(16l^4 2^{-s_0}\). Another application of Markov shows that at least half of the minimum cubes obey the bound except with the stated probability. Each such matrix dominates \(I/2\) by diagonal dominance. There are \(M_\mu/2\) disjoint minimum cubes, so
\[
 Z_\mu\ge M_\mu\,2^{s_0}\|w\|_2^2/8.
\]
The hit bound follows from \(\|w\|_2^2\ge1/l\).

For almost all split primes in \([2^{n/4},2^{1+n/4})\), \(s_0>n/128\). Indeed \(\mu\le n\), and the coefficient one-norm of an integer word is at most its squared norm. There are at most \(2^s\binom ns^2\) words with support \(s\) and coefficient one-norm at most \(n\). Summing for \(1\le s\le n/128\) gives \(2^{(1/128+2H_2(1/128)+o(1))n}\), with exponent below \(1/4\), where \(H_2\) is binary entropy. The nonzero cyclotomic norm of each word has \(O(\log n)\) prime divisors in the interval. It must be divisible by \(p\) for the word to be native at any primitive root. The number of eligible primes is \(2^{n/4-o(n)}\). Thus even a quasipolynomial number of uniformly drawn steps, each optimized after drawing it, has exponentially small first-shell hitting probability on these instances. [Prime count and norm bound](RAMIFIED_BLOCK_TRANSFER.md)

## Replay

Run the [certified selector](../code/experiments/fourier_shell_selection.py) with Python and python-flint. The deterministic search certifies every smaller positive shell empty and lists every word at the minimum. Post-search signed-support enumeration checks every word and separately sums the squared filter to check each mass enclosure. The Gaussian fiber routine independently prices the selected target.

| Degree | Prime | Root | Step | Minimum | Minima found | First-shell mass | Mass checks across shells |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 337 | 191 | 248 | 6 | 16 | 104.46974 | 976 |
| 16 | 257 | 136 | 3 | 3 | 32 | 145.51649 | 1,185 |

## Selecting from the native input alone

The implementation also builds a menu from \(1\), the nonzero values \(1\pm\omega^{2^j}\) for \(0\le j\le\log_2n\), and their inverses. It keeps the least positive representative of each signed-rotation class. Rotation preserves the unmarked shell and permutes the words, so every representative in such a class gives the same root Gram matrix. The progression length is \(\min(p,4\lfloor\log_2p\rfloor)\). At each energy the search scores each filter, compares its certified upper mass, and tries the least upper bound, breaking ties by step. Energy caps double from one. These choices define a finite computable menu with no supplied target, energy bound, or frequency step.

| Degree | Prime | Root | Selected step at minimum | Minimum | Gram fits over all energies | Root and child mass evaluations |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 337 | 191 | 15 | 6 | 54 | 773 |
| 16 | 257 | 136 | 3 | 3 | 21 | 1,203 |
| 64 | 65,537 | 13,987 | 1,627 | 3 | 57 | 2,145 |
| 64 | 67,073 | 1,266 | 1,145 | 4 | 92 | 132,361 |

The first two rows list every minimum. The degree-64 rows stop at the first verified witness after exhausting the lower shells. Their respective words are \(-1+X^{32}-X^{38}\) and \(-1-X^{18}-X^{41}+X^{44}\). Independent Gaussian pricing returned three and four. The two degree-64 searches also used 778,240 and 942,080 suffix-frequency updates, including zero-digit copies. Run the small replays using the input-only mode, or pass a native triple directly.

~~~sh
python3 experiments/fourier_shell_selection.py --mode input-only
python3 experiments/fourier_shell_selection.py --instance 64 65537 13987 --first-witness
python3 experiments/fourier_shell_selection.py --instance 64 67073 1266 --first-witness
~~~

A larger input-dependent search can find every substantially better progression in subexponential time in the native interval. Uniform quasipolynomial selection still requires an existence and acquisition bound or another route to a minimum. [Searching for exceptional steps](NATIVE_FREQUENCY_SEARCH.md)
