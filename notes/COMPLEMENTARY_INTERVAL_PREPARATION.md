# Preparing a shortest shell from partial residue measurements

For every dyadic degree, the number of signed rotations in a measured chart turns partial counts into an orbit-count and fidelity certificate. A support-based implementation uses polynomial work at fixed squared minimum, and its explicit lists are exponentially large on almost all split primes in the hard range. [Degree-uniform theorem, cost bounds and higher-degree tests](PINNED_ORBIT_STATE_PREPARATION.md)

On the degree-16 input \((p,\omega)=(257,136)\), separate measurements of the even and odd coefficient lanes find \(X^5+X^{12}+X^{13}\) at the fifteenth interval split of energy three. Its 32 signed rotations can be prepared immediately. At split 43, the same measurements prove that these are **all** the shortest words. The procedure starts at energy one. It takes ten additional splits to exclude energies one and two.

The imaging idea used here is to choose which part of a partial measurement to refine. The two complementary masks in a cell are its lower and upper intervals. The readings come from the original lattice input. The comparison order uses ordinary interval bisection and works at any odd native prime. [Single-pixel mask ordering](https://www.nature.com/articles/s41598-017-03725-6) · [Existing shared-key comparison identity](HADAMARD_SHARED_KEY_WINDOWS.md)

## What is measured before a word is known

Consider the coefficient lattice \(\{f\in\mathbb Z[X]/(X^n+1):f(\omega)=0\bmod p\}\), with dyadic \(n\ge4\) and \(\omega\) of order \(2n\). At a positive trial squared norm \(E\), write \(f=u(X^2)+Xv(X^2)\). If the even lane has squared norm \(e\), the odd lane has squared norm \(E-e\). Their keys are \(a=u(\omega^2)\) and \(b=-\omega v(\omega^2)\), both represented in \([0,p)\). Every physical word has exactly one such representation. The original prime check accepts exactly when \(a=b\).

For each lane, energy and interval \(I\), compute three integers over the **lane's own** records with key \(r\in I\),

\[
             N=\sum 1,\qquad S=\sum r,\qquad Q=\sum r^2 .
\]

At \(N>0\), \(NQ=S^2\) certifies that every key equals \(S/N\). This follows from the sum of squared deviations. If both lanes are constant in a cell at complementary energies, equal constants certify every pair there and different constants exclude every pair. A cell with an empty side contributes zero. All other pairs stay in the candidate set.

The input supplies these readings by dividing each lane into two quarters, on coordinate classes modulo four. Enumerate quarter words through the input energy cap. Bin the second list by exact energy and sort each bin by key \(y\). Store sorted copies of \(y-p\) and \(y\) with prefix sums of orders zero through two. For each first-quarter key \(x\) and cell \(I=[\ell,h)\), two bisections locate the slice \([\ell-x,h-x)\). Every matching record occurs exactly once in that slice. Translating its moments by \(x\) gives the moments of the ordinary representative \(r\). Summing over the quarter energies supplies all three readings at every lane energy. Construction only lists quarter words. [Sorted modular range counts](QUANTILE_JOIN.md#exact-interval-counting)

On splitting \(I\), read one half on each lane and subtract its three totals from the parent to obtain the complement. For one energy split let \(L_0,L_1\) and \(R_0,R_1\) be the counts on the two halves. The split eliminates \(L_0R_1+L_1R_0\) cross-interval pairs. In terms of signed mask readings this is

\[
  \frac{(L_0+L_1)(R_0+R_1)-(L_0-L_1)(R_0-R_1)}2 .
\]

The constant-key test can eliminate further pairs inside either half. After each split let \(C\) be the set of certified words, \(T\) the true native shell and \(U\) the surviving candidates. Then \(C\subseteq T\subseteq U\). The two outer sizes \(c=|C|\) and \(u=|U|\) are known exactly. The adaptive order bisects the cell with the largest number of unresolved pairs, summed over the energy splits. The control visits the shallowest unresolved cell. Both break ties at the smaller left endpoint and skip resolved cells. Their priorities depend only on readings already acquired.

## Turning the readings into a state

Each surviving combination of cell and energy split has an explicit size \(L R\). A uniform integer rank below \(u\) selects a combination with that weight. Integer division by \(R\) supplies two independent ranks in the appropriate lane intervals. On each lane, subtract the lengths of the sorted quarter slices until the rank lands in one slice, then read the two quarter words. The physical output determines its cell, energy split and quarter records. Their inverse ranks erase the input rank reversibly. The same operation restricted to certified combinations prepares the uniform state on \(C\) whenever \(c>0\).

Thus a uniform proposal on \(U\) followed by the original verifier gives the uniform pure state on \(T\) on success, with probability exactly \(|T|/u\). At the first positive occupied grade, preparing a word from \(C\) already returns a shortest word with certainty in the ideal arithmetic model. Lower grades must have been excluded. Uniform finite ranks can be prepared by rejection from the next power of two with success greater than one half, or by conditional rotations to a chosen accuracy.

Signed rotation \(J\) gives a stronger stopping rule. Every nonzero orbit has exactly \(g=2n\) words. Since \(g\) is a power of two, every nontrivial subgroup of the rotation group contains \(J^n=-1\), which fixes only zero. Consequently

- \(u<g\) certifies an empty positive grade.
- If \(c>0\) and \(u<2g\), the orbit of any certified word is the whole shell. Rotate the word in a uniform superposition of the \(g\) indices. The output word recovers its unique rotation index, allowing that register to be erased.
- If \(c>0\) and \(u-c<g\), every native orbit meets \(C\). An orbit missing \(C\) would contribute \(g\) candidates outside it. To prepare the whole shell, start uniform on \(C\) and the \(g\) rotation indices. Retain a seed precisely when it is the lexicographically first certified member of its orbit. Membership in \(C\) uses the recorded cells and the word's own lane keys. Exactly one seed per orbit passes. Each native output then has one preimage, recoverable from the output by testing its rotations. The success probability is \(|T|/(gc)\ge 1/g\). Alternatively, the direct verifier on \(U\) has success greater than one half under this stopping rule because \(u<c+g\le2|T|\). [Scalar orbit circuits](STATE_PREPARATION.md#preparing-on-the-tower)

There is also a target-state guarantee at intermediate budgets with \(c>0\). Write \(|C\rangle,|T\rangle,|U\rangle\) for the uniform states and \(r=\sqrt{c/u}\). Prepare the normalized sum of \(|C\rangle\) and \(|U\rangle\) by controlling their preparations on a uniform bit and retaining the plus outcome. Its flag probability is \((1+r)/2\). Its squared fidelity with the full native shell is

\[
 \frac{(\sqrt{c/|T|}+\sqrt{|T|/u})^2}{2(1+r)}
 \ \ge\ \frac{2r}{1+r}.
\]

The inequality follows from the arithmetic and geometric mean inequality. Both the flag probability and the fidelity floor are available before \(|T|\) is known. The two disjoint rankers on \(C\) and \(U\setminus C\) also prepare this state directly with branch probabilities \((1+r)/2\) and \((1-r)/2\). The word's certified status erases the branch bit. At \(c=u\) the certified ranker suffices.

## Finite comparison

The replay checks increasing positive energies. In each pair of entries below the coarse-to-fine order comes first and the order by unresolved pair count comes second. The first-word and whole-shell columns give splits **on the first occupied grade**. Add the lower-grade column to obtain total splits from the input. Every grade also uses one initial reading per lane.

| \((n,p,\omega)\) | Minimum squared norm | Lower-grade splits | First certified word | Whole shell certified | Candidates after 64 splits |
|---|---:|---:|---:|---:|---:|
| \((8,337,191)\) | 6 | 97 / 96 | 23 / 19 | 60 / 53 | 23 / 21 |
| \((16,257,136)\) | 3 | 14 / 10 | 28 / 15 | 49 / 43 | 37 / 36 |
| \((32,5953,2840)\) | 4 | 180 / 167 | 177 / 274 | 731 / 716 | 8,506 / 8,282 |

At degree 16 the adaptive order certifies one word at split 15 with 214 candidates left. At split 43 it has 61 candidates, too few to hold two orbits of 32. At 64 splits, one quarter of the 256 internal splits of the full residue tree, 28 of 36 surviving words have been certified directly by their interval moments. The native verifier succeeds on \(32/36=8/9\) of the uniform proposal. The coarse-to-fine fraction is \(32/37\). Before any interval refinement the ambient grade contains 4,480 words.

The default cap of six builds four lists of 233 quarter records on the degree-16 input. Each split at energy three costs 216 quarter range lookups in total. Including the lower grades and root readings, the whole-shell certificate took 10,404 lookups in the adaptive order and 12,044 in the control. Reading the first physical word took another 32 lookups in either order. The degree-32 test illustrates the cost of aiming for fewer surviving pairs when the desired outcome is an early witness. The adaptive order leaves fewer candidates at split 64 but takes 97 extra splits on that grade to find its first certified word.

The two-orbit input \((8,17,3)\) exercises the coverage rule. At energy three and split 13 the adaptive order has \(c=24\), \(u=36\) and \(g=16\). The twelve unresolved candidates cannot contain a missing orbit. Rotating the certified set recovers all 32 minima.

Run the comparison with **Python 3.10 or newer**.

~~~sh
python3 experiments/complementary_interval_preparation.py
python3 experiments/complementary_interval_preparation.py --instance 8 17 3 --cap 3 --splits 4
~~~

After both orders finish, an independent enumeration of the two half-word histograms checks the lower shells, the native count and the candidate counts. The replay also checks the inverse physical ranks, the claimed rotation coverage and the resulting words in the original prime and metric. Its probability figures use exact integer counts. The gate construction above is analytic.

For \(N_b\) quarter words at energy \(b\), a split at grade \(E\) makes \(2\sum_{b=0}^E(E-b+1)N_b\) range lookups. The cost also includes quarter enumeration and sorting, maintaining the cell queue, and reversible lookup and erasure when preparing quantum registers. A circuit can scan written tables with the corresponding gate cost. The split counts measure acquisition order. Both the quarter inventories and the number of unresolved cells can grow exponentially. The orbit and nested-set arguments apply whenever the required bounds and memberships can be computed. An affordable supplier of them for general invariant metrics and nonfree modules remains open. [Executable replay](../code/experiments/complementary_interval_preparation.py)
