# Preparing a shell by counting representatives of its rotation orbits

**Degree-uniform result.** Partial measurements suffice for exact shell preparation once their bounds force every shortest-vector orbit to have a certified representative. A certified, rankable subset then prepares the uniform state on the whole shell, even if many physical words have never been read. For the native coefficient lattice of dyadic degree \(n\), there is an input algorithm with polynomial cost in \(n\) and \(\log p\) at every fixed minimum squared norm \(\mu\), and quasipolynomial cost when \(\mu\) is polylogarithmic in \(n\). The explicit catalogue used by this algorithm costs exponentially much on almost all split primes in the project's hard range.

## What a partial measurement certifies at any degree

Let the finite set \(T\) be an exact energy shell of nonzero physical words. Suppose a cyclic group acts freely on it, with common orbit size \(g\). Partition the orbits into known types. A type has a chart predicate satisfied by exactly \(s>0\) words per orbit of that type. Several types with the same \(s\) can be treated separately. Call the words satisfying this predicate *pinned*. At a measurement prefix suppose the input supplies

- a set \(C_s\) of distinct certified pinned words, of known size \(c_s\), with reversible rank and unrank;
- an integer upper bound \(u_s\) on the number of all true pinned words of that type, including the certified ones.

Let \(h_s\) count orbits meeting \(C_s\), and \(k_s\) count all true orbits of that type. Then

\[
 \boxed{\qquad \left\lceil c_s/s\right\rceil\ \le h_s\le k_s\le
                 \left\lfloor u_s/s\right\rfloor .\qquad}                 \tag{1}
\]

Each hit orbit supplies at most \(s\) certified words. All true orbits together supply exactly \(s k_s\) pins. In particular, when the outer integers agree, the input knows the orbit count and has hit every orbit of that type. Zero at both ends certifies emptiness. This test is sharp from these counts alone. If the upper integer exceeds the lower one, an abstract completion can put all \(c_s\) certificates on \(\lceil c_s/s\rceil\) orbits and fit one further untouched orbit under the same upper bound.

Write \(c=\sum_s c_s\), \(H=\sum_s h_s\), \(K=\sum_s k_s\), and suppose \(c>0\). Prepare a uniform certified pin and a uniform rotation index. Keep a pin precisely when it has the least certified rank among the pinned orientations of its word. Membership and the rank of the rotated word can be computed from the input. There is one retained pin per hit orbit. Apply the rotation, recompute the retained pin and the unique rotation index from the physical output, and erase the preparation registers. The flag succeeds with probability \(H/c\ge 1/\max s\). The accepted state is uniform on the \(gH\) physical words of the hit orbits. Its **squared fidelity with the uniform state on all of \(T\)** is

\[
       \frac{H}{K}\ \ge\
       \frac{\sum_s\lceil c_s/s\rceil}{\sum_s\lfloor u_s/s\rfloor}.
                                                               \tag{2}
\]

For example, trace distance at most \(\varepsilon\) suffices as a stopping criterion when the ratio on the right of (2) is at least \(1-\varepsilon^2\), even if many candidates remain unresolved. Equality in (1) for every type prepares the exact full-shell state. If the objective is any shortest vector, one certified pin already suffices once the lower grades have been excluded. The flag probabilities assume an ideal uniform pin rank. Rejection from the next power of two introduces at most a further factor of two in trial cost. Coherent arithmetic and rotations can be synthesized to the chosen accuracy.

This argument applies to the original integral \((G,J)\) setting. For dyadic \(n\), \(J^n=-I\) makes every nonzero orbit free of size \(g=2n\), since every nontrivial subgroup contains the half turn. For any integral linear functional \(\ell\), exactly \(s=\#\{0\le j<n:\ell(J^j x)\ne0\}\) orientations have \(\ell(x)>0\). The opposite orientations negate the reading. With coordinate functionals, assign the orbit to the first functional with \(s>0\) and stratify by \(s\). Every nonzero word is covered and the type is rotation invariant. This gives the chart and (1) for arbitrary invariant metrics and nonfree modules. The cost of obtaining \(C_s,u_s\) and their ranks must still be supplied. [Scalar orbit action](STATE_PREPARATION.md#preparing-on-the-tower)

## Buying the readings on the native coefficient lattice

Take \(P=\{f\in\mathbb Z[X]/(X^n+1):f(\omega)=0\bmod p\}\), where \(\omega\) has order \(2n\), and \(q(f)=\sum_i f_i^2\). Pin the constant coefficient to be positive. A word on \(s\) sites has exactly \(s\) such rotations, one per nonzero site after choosing the sign. Use this \(s\) in (1).

At positive trial energy \(E\), write the pinned coefficient as \(a>0\). Take the first \(\lfloor(s-1)/2\rfloor\) other occupied sites, in increasing order, as the left arm. Negate the digits on the remaining sites to form the right arm. Try all feasible \(s,a\) and left energies, with \(e_L+e_R+a^2=E\). These choices partition the true pinned words. Build a sorted catalogue of the physical arm words at each requested support size and energy. Retain repetitions of a key on different words. If \(x,y\) are the two arm evaluations, the original prime check is \(x=y-a\bmod p\). Split once at the modular wrap so both key tapes are in a common ordinary order.

On a cell, choose the median physical record of the smaller tape and read the two thresholds immediately before and after its key on both tapes. Four endpoint bisections give the smaller keys, equal keys and greater keys. At the equal key require the last left site to precede the first right site, with sentinel sites for empty arms. This guard makes the decomposition unique. Sort the right records at this key by their first site. A single suffix length per left record gives the **exact count and a reversible rank** of all legal pairs. The replay stores these lengths and reads one word when the first positive count appears. Acquisition does not expand the Cartesian product of equal-key records.

Only the smaller/smaller and greater/greater cells can contain further equal keys. Discard disjoint key ranges. In every remaining cell the product of the two record counts bounds its undiscovered pins, including any pairs that later fail the site-order guard. Add these products to the certified counts to obtain \(u_s\). Once (1) closes for a support size, all its remaining probes may be skipped. Rank lookup on \(C_s\) reconstructs the energy split and key from the physical word. For an arbitrary orientation, testing its \(s\) positive-at-zero rotations recovers the unique accepted preimage in the state circuit. This extends the earlier interval construction, where the two unpinned lanes covered all \(2n\) orientations. [Unpinned comparison and state](COMPLEMENTARY_INTERVAL_PREPARATION.md)

## Total cost through a trial cap

For \(B\ge1\) put \(k=\lfloor\min(n,B)/2\rfloor\). The number of physical arm records built over all grades through \(B\) is bounded by

\[
       A_B=\sum_{j=0}^k \binom{n-1}{j}
                 (2\lfloor\sqrt B\rfloor)^j .                          \tag{3}
\]

The largest arm has at most \(k\) sites, and each digit has at most \(2\lfloor\sqrt B\rfloor\) signed nonzero choices. Each physical arm has one support size and one energy, so the same sorted table serves every chart that requests it. All pivots, energy splits and grades together give \(O((B+1)^4)\) chart choices.

If a cell starts with tape lengths \(L,R\), let \(m=\min(L,R)\). The sum of the smaller-side lengths of its two continuing cells is at most \(m-1\), since the measured key consumes at least one record of the shorter tape. Each child has smaller-side length at most \(\lfloor m/2\rfloor\). Thus the whole cell costs at most \(m\) median probes, in either measurement order, independently of the numerical prime. Within one chart, each arm record enters at most one equal-key block. Consequently all such blocks together take \(O((L+R)\log(2+L+R))\) comparisons and linear storage for their rank tables, even if they represent many more physical pairs.

Including table generation, sorting, the priority queue, failed charts and every lower grade, construction takes

\[
        (n+A_B)\operatorname{poly}(B,\log n,\log p)
\]

bit operations and at most that much written storage. The same bound, with a polynomial factor in the accuracy and confidence **bit lengths**, suffices for bounded-error coherent preparation. Each rank and inverse uses polynomially many arithmetic operations and table lookups in \(B,\log n,\log p\). A coherent lookup can scan the written tables at linear gate cost. The flag on an occupied complete shell succeeds with probability at least \(1/\min(B,n)\) after preparing the uniform rank. No coherent unit-cost indexed memory or supplied minimizing energy is needed. The analysis uses \(B=\mu\) for the first occupied grade of the increasing-grade search. The executable also accepts a finite cap and certifies emptiness through that cap when appropriate.

For fixed \(B\) there are \(O_B(n^{\lfloor B/2\rfloor})\) arm records. For \(B=(\log n)^{O(1)}\), (3) gives quasipolynomial cost in the input length. Two consequences give genuine growing-degree families.

- If \(p\le n^d\) for fixed positive integer \(d\), then for all sufficiently large \(n\), \(\binom{n}{d+1}>p\). Two binary words of weight \(d+1\) share a residue. Their nonzero difference has energy at most \(2(d+1)\), giving polynomial preparation on **every** such native input.
- At every dyadic degree, any prime divisor \(p\mid 2^n+1\) gives an input with \(\omega=2\bmod p\) of order \(2n\). The word \(X-2\) has energy five, so at most \(O(n^2)\) arm records suffice. This counts preparation with the prime supplied. The prime divisor need not lie in the project's hard range.

**Dense-input limitation.** On a \(1-O(n^2\log n\,2^{-n/16})\) fraction of split primes in \([2^{n/4},2^{n/4+1})\), every primitive root gives \(\mu>n/64\). Indeed, the number of nonzero coefficient words through \(n/64\) is at most \(2^{3n/16}\). The nonzero cyclotomic norm of each has only \(O(\log n)\) prime factors in the band. Siegel–Walfisz gives \(\gg 2^{n/4}/n^2\) eligible primes. On these inputs this algorithm builds the signed-unit catalogue of size \(2^{n/128}\binom{n-1}{n/128}\) at the empty grade \(E=n/64\), for sufficiently large dyadic \(n\). This cost arises before the choice of mask order. A worst-case quasipolynomial preparation would need cheaper ways of obtaining the bounds or a different algorithm. [Native norm count](RAMIFIED_BLOCK_TRANSFER.md) · [Koukoulopoulos, *The Distribution of Prime Numbers*, Chapter 12](https://dms.umontreal.ca/~koukoulo/documents/publications/primes.pdf#page=129)

## Halving the degree during preparation

Consider the native coefficient metric and one split prime. At degree \(d=2m\), let \(w\) have order \(2d\) and put \(\theta=w^2\). Writing \(f(X)=a(X^2)+Xb(X^2)\) gives two degree-\(m\) words at the same root \(\theta\). Their energies add, and the parent congruence is \(a(\theta)=-w b(\theta)\).

A shortest word supported on one parity of coefficient positions lifts a shortest child kernel word. Each such child orbit gives one parent orbit if its energy attains the parent minimum. A shortest word using both parities has two nonzero child residues. If both vanished, either half alone would be a strictly shorter kernel word. Each half attains the least energy in its residue class, since replacing it with a cheaper representative would lower the parent energy.

For a nonzero child residue \(r\), use the label \(k=r^{2m}\bmod p\). Its fiber is \(r\langle\theta\rangle\). Rotating a child word visits each of these \(2m\) residues exactly once. Let \(e_m(k)\) be the least energy in this fiber and \(h_m(k)\) the number of child rotation orbits attaining it. The compatible label is \(-k\), since \(w^{2m}=-1\). The minimum satisfies

\[
 \mu_{2m}=\min\!\left(\mu_m,\ 
       \min_{\{k,-k\}} [e_m(k)+e_m(-k)]\right).
\]

The inner minimum uses unordered pairs of attained nonzero labels. Each winning pair contributes exactly \(h_m(k)h_m(-k)\) parent orbits. Fix which label goes on the even positions and choose one canonical child word from each side. For residues \(r,s\), rotate the odd half by the unique \(j\bmod 2m\) with \(\theta^j=-r/(ws)\). Rotating the joined word by \(X^2\) runs through all common child rotations, and rotating by \(X\) exchanges the parities. This gives all \(4m\) physical words in one parent orbit. Splitting any member recovers the chosen unordered pair of child orbits. At a tie, both inherited and mixed orbits contribute. Degree one starts with the orbit of \(p\) at energy \(p^2\). [Relative rotation at a split prime](LOWER_FIELD_UNIT_ARM_JOIN.md)

**Cost at a cap.** There are \((p-1)/(2d)\) possible label pairs at this rung. At cap \(B\), one half of every mixed solution costs at most \(b=\lfloor B/2\rfloor\), and the other costs at most \(B-1\). Generate labels through \(b\). Retain a heavier word only if its opposite label occurred on the light side.

**Through energy three the entire search takes \(n\operatorname{poly}(\log(2n),\log p)\) bit operations.** At every degree the signed monomials have distinct nonzero residues. This certifies energies one and two empty from the order of the root. At cap three the only light label comes from a signed monomial, and each rung uses one pair test. The child candidates pinned positive at zero are \(1\) and \(1\pm X^j\) for \(1\le j<m\), exactly \(2m-1\) candidates. Over a degree-\(n\) tower this gives exactly \(2(n-1)-\log_2 n\) pinned candidates and \(\log_2 n\) pair probes for \(n\ge2\). The counts apply even when energy three is empty.

To obtain the readings, enumerate the child words through \(B-1\) with a positive coefficient at site zero. Keep the lexicographically least such rotation per orbit, group by label, and retain all orbits of minimum energy within each needed label. For \(E\ge0\) put

\[
 P(m,E)=\sum_{j=1}^{\min(m,E)}
       \binom{m-1}{j-1}(2\lfloor\sqrt E\rfloor)^j,\qquad
 D_B=\sum_{m=1,2,4,\ldots,n/2}P(m,B-1).
\]

The fixed site leaves \(j-1\) free positions, so \(P(m,E)\) bounds the candidates through energy \(E\). The number of pair probes, including failed mates, is at most \(\min((p-1)/(2d),P(m,b))\). Computing a label, checking the at most \(B-1\) eligible rotations, and comparing two records each cost polynomially many bit operations in \(B,\log(2n),\log p\). Sorting implements the grouping and inverse lookups. The rotation powers and their inverse indices have \(O(n)\) entries across a tower. Including every smaller integer cap in the search, construction and storage are bounded by

\[
                 (n+D_B)\operatorname{poly}(B,\log(2n),\log p).
\]

Prefix sums of the winning orbit counts unrank a parent orbit. An inherited rank descends to the child. A mixed rank selects two stored child words by quotient and remainder. Inverting this map uses the parities to identify the two halves, their labels to identify the block, and their canonical rotations to recover their child ranks. Each physical rank consists of an orbit rank and a rotation index. This bijection erases both registers after preparing the word. Reversible scans have linear gate cost per lookup, with polynomially many lookups in the same parameters. Accepting a uniform binary rank below the exact population succeeds with probability at least one half. Repetition to failure probability at most \(\delta\) takes \(O(1+\log(1/\delta))\) attempts. Conditioned on success the ideal state is uniform on the full shortest shell.

If every minimum is inherited for \(j\) consecutive rungs, the state has a direct lift. Prepare the degree-\(n/2^j\) child and \(j\) uniform bits naming \(t\in\{0,\ldots,2^j-1\}\). Send the child word \(g\) to \(X^t g(X^{2^j})\). The support is nonempty and all its indices are congruent to \(t\bmod 2^j\), so the output recovers and erases \(t\). There is no rejection in these lifting steps. The mixed-pair tests above certify when the lift covers the whole shell.

For fixed \(B\ge3\), \(D_B=O_B(n^{B-2})\). Both constructions give quasipolynomial time when \(B\) is polylogarithmic in \(n\). The bounds \(A_E\) and \(D_E\) are computable before acquisition at each cap \(E\). Choosing the smaller bound at each successive cap gives total cost \((n+\min(A_\mu,D_\mu))\operatorname{poly}(\mu,\log(2n),\log p)\), with polynomial dependence on the confidence and synthesis bit lengths for a circuit. The algorithm discovers \(\mu\) at its first occupied cap. On the dense family above, \(B=n/64\) is still empty. At this cap the degree-halving catalogue visits \(2^{B-2}\binom{n/2-1}{B-2}\) top-level candidates with \(B-1\) unit coefficients and a positive coefficient at zero. Their acquisition already costs exponentially much.

The replay certifies the first two grades from the root order, then searches successive caps from three. The candidate and probe columns charge every attempted cap at every degree. The last two columns count physical words on the shortest shell.

| Degree and input | Minimum | Pinned child candidates | Pair probes | Inherited words | Mixed words |
|---|---:|---:|---:|---:|---:|
| 64, \(p=67073\) | 4 | 2,616 | 69 | 0 | 128 |
| 128, \(p=65537,\ w=282\) | 3 | 247 | 7 | 256 | 0 |
| 128, \(p=257,\ w=3\) | 3 | 247 | 7 | 2,560 | 8,192 |
| 128, \(p=6394600193\) | 5 | 378,700 | 261 | 0 | 256 |
| 256, sparse relation in the hard range | 4 | 43,196 | 260 | 512 | 0 |
| 512, sparse relation in the hard range | 4 | 173,758 | 514 | 2,048 | 0 |

The \(p=65537\) input extends the existing degree-64 example since \(282^2=13987\bmod 65537\). All minima descend twice. At degree 32 the shell is the 64 rotations of \(g(Y)=1-Y^3+Y^{16}\). The two-bit lift prepares all 256 degree-128 words. The \(p=257\) example has the same degree and minimum energy and includes 8,192 mixed words at the top. On the degree-256 and degree-512 sparse examples it took 125 and 251 top-level pair probes respectively to certify that every minimum was inherited. An independent antipodal join checked each entire shell, and the replay inverted every physical rank. These are classical checks of the data used by the state construction. [Degree-halving replay](../code/experiments/dyadic_residue_preparation.py) · [Independent antipodal join](../code/experiments/pinned_interval_preparation.py)

## Checks at higher degrees

Each entry with a slash reports breadth-first order followed by the order that measures the largest unresolved pair count. A probe uses four threshold bisections. Each initial chart has two further bisections for modular wrap. The first-pin and completion columns count probes on the occupied grade. The lower-grade column gives the additional probes from energy one.

| Degree and prime | \(\mu\) | Physical arm records | Lower-grade probes | First pin | Complete shell | Physical shortest words |
|---|---:|---:|---:|---:|---:|---:|
| 64, \(67073\) | 4 | 7,939 | 125 / 125 | 3 / 3 | 126 / 126 | 128 |
| 128, \(6394600193\) | 5 | 32,513 | 505 / 505 | 707 / 928 | 31,985 / 31,985 | 256 |
| 128, \(4294968833\) | 6 | 2,699,513 | 32,507 / 32,507 | 1,463 / 1,005 | 32,129 / 32,127 | 256 |
| 256, \(16777729\) | 5 | 130,561 | 1,019 / 1,019 | 912 / 656 | 129,012 / 129,010 | 18,432 |
| 512, \(134224897\) | 5 | 523,265 | 2,041 / 2,041 | 4,210 / 4,625 | 520,286 / 520,282 | 61,440 |
| 256, sparse relation in the hard range | 4 | 130,051 | 509 / 509 | 90 / 91 | 510 / 510 | 512 |
| 512, sparse relation in the hard range | 4 | 522,243 | 1,021 / 1,021 | 193 / 163 | 1,022 / 1,022 | 2,048 |

The two cubic-height moduli are the first split primes above \(n^3\), using the first base whose projection gives a primitive root. At degree 512 the mass order certified 298 support-five pins with an upper bound of 304. Thus \(\lceil298/5\rceil=\lfloor304/5\rfloor=60\). The accepted state has \(60\cdot1024=61{,}440\) distinct physical words, with ideal flag probability \(60/298\) from the normalized pin state. Across all grades this run used 2,089,308 key bisections and 1,812 site bisections. An independent direct join on the fixed antipodal-pivot chart used 130,051 arm records and 524,298 point lookups. These counts price different operations. Mask ordering gives no uniform speed advantage in this comparison. [Antipodal coverage proof](FIXED_GAUSSIAN_PIVOT.md)

The first three primes in the table are existing hard-range inputs. The second degree-128 modulus is the first split prime above \(2^{32}\). The last two moduli were selected for sparse relations. The degree-256 prime divides the resultant of \(Y^{128}+1\) with \(1+Y-Y^4-Y^8\). The degree-512 prime divides the resultant of \(Y^{256}+1\) with \(1+Y+Y^8+Y^{16}\). Both are split primes in the respective hard ranges. The solver receives only \(n,p,\omega\) and a search cap. As a separate control, the first split prime above \(2^{64}\) at degree 256 produced no shortest word through energy five. Both methods certified these five grades empty. The interval method built 130,561 arm records and used 130,557 probes. Its minimum at higher energy was not measured.

The original unpinned algorithm also completed unchanged on \((64,65537,13987)\). The mass order took 24 lower-grade splits and 246 on energy three, versus 44 and 295 in breadth-first order. The mass order used 2,763,152 quarter-range lookups through the full-shell certificate. Its split and quarter-range units differ from the median probes on pinned records.

The pinned replay audits both orders with the separate antipodal-pivot algorithm. It checks every lower grade, every certified pin rank and the unique accepted preimage of **every physical shortest word** in each completed case. Enumerating these words belongs to the classical audit. The preparation uses the stored block counts, sample ranks and inverse maps. [Pinned replay and input triples](../code/experiments/pinned_interval_preparation.py) · [Unpinned replay](../code/experiments/complementary_interval_preparation.py)

~~~sh
python3 experiments/pinned_interval_preparation.py
python3 experiments/dyadic_residue_preparation.py --instance 128 257 3 --audit
python3 experiments/pinned_interval_preparation.py --instance 256 18446744073709562881 3019077149756274567 --cap 5
python3 experiments/complementary_interval_preparation.py --instance 64 65537 13987 --cap 3 --splits 64
~~~
