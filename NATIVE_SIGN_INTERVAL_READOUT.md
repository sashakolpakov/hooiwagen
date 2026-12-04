# Quantum interval search with supplied first-shell magnitudes

Let the distinct physical sites and positive magnitudes of one shortest word in a native split-prime ideal be given. Let their number be $s$ and let $L$ be the bit length of the input including the sites. The signed word can be recovered, with success probability at least $2/3$, using at most

$$
  2^{(1.5H_2(1/8)-1/2)s}\operatorname{poly}(L)
  \quad\text{gates},\qquad
  2^{(H_2(1/8)-1/4)s}\operatorname{poly}(L)
  \quad\text{bits and qubits}.
$$

The exponents are $0.315347$ and $0.293565$ when rounded upwards. This is a specialization of the two-level interval search and its quantile join to a known-magnitude sign cube. It uses ordinary sorting circuits. Its input promise leaves the acquisition of the magnitudes open. [Two-level interval search](NESTED_INTERVAL_JOIN.md) · [Quantile circuit](QUANTILE_JOIN.md)

## Physical splits and translated intervals

Write $w_i=d_i\omega^{j_i}\bmod p$, $\sigma(S)=\sum_{i\in S}w_i$, and $T=\tfrac12\sum_iw_i\bmod p$. The set of positive signs must have residue $T$. If two distinct subsets have equal residues, their symmetric difference yields a nonzero native word of squared norm $\sum_{i\in U\triangle V}d_i^2$. Shortestness forces $U\triangle V=[s]$. Such a collision therefore occurs only at $T$, on one complementary pair. In particular $p\ge 2^s-1$ and all proper subword choices internal to a planted subset have distinct labels. Enumerate directly for $s<8$.

Either orientation suffices. Test the two constant signings directly. For the remaining signings, try all positive cardinalities $k\le s/2$ and all cyclic intervals of $\lfloor s/2\rfloor$ sites as a first physical lane. One interval contains $\lfloor k/2\rfloor$ positives of a fixed solution and its complement contains the rest, by averaging and unit changes between adjacent intervals. Assign these two counts to the lanes. Split the prospective positive set into $U,V$ by taking floor/ceiling halves of the positive count in each lane. Split each of $U,V$ in the same manner as $U=a\sqcup b$, $V=c\sqcup d$. For a parent with prescribed counts $i,j$, the number of planted first-child choices is $N(i,j)=\binom i{\lfloor i/2\rfloor}\binom j{\lfloor j/2\rfloor}$. Write $N_1,N_U,N_V$ for these three counts. Their logarithms are respectively $k,k/2,k/2$, up to $O(\log(s+1))$. [Classical representation splits](NATIVE_BOOLEAN_CRT_SPLIT.md)

Set $M=\max(1,\lfloor N_1/256\rfloor)$ and $H=\min(M,\max(1,\lfloor\min(N_U,N_V)/2^{16}\rfloor))$. Choose $A$ uniformly from $\mathbb F_p^*$ and $u,v,w$ independently uniform in $\mathbb F_p$. Use intervals $J_0,J_1,J_2$ of sizes $\lfloor p/M\rfloor,\lfloor p/H\rfloor,\lfloor p/H\rfloor$. At a root match the two quantities $A\sigma(U)+u$ and $A(T-\sigma(V))+u$ must coincide in $J_0$. The first quarters require $A\sigma(a)+v\in J_1$ and $-A\sigma(c)+w\in J_2$. Thus retained second quarters must satisfy

$$
 A\sigma(b)+u-v\in J_0-J_1,\qquad
 -A\sigma(d)+u+AT-w\in J_0-J_2.
$$

Each difference interval occupies at most $2p/H$ sites. If $M>1$, select $16M$ planted root splits for analysis. Their distinct $U$ keys pass the root window with mean at least eight and variance at most the mean by two-transitivity. The probability of an empty root is at most $1/8$. For each split, if $H>1$ there are at least $2^{16}H$ distinct planted keys at each first-quarter test, giving probability at most $2^{-15}$ of an empty test. Conditional on the multiplier and leaf shifts, the root shift still makes this split pass with probability at most $1/M$. The expected number of passing representatives with either leaf test empty is therefore at most $32\cdot2^{-15}$. A denominator one passes everything in that window. In particular $M=1$ also gives $H=1$.

## Charging the quantum search

Let $V_0$ be the square of the largest physical one-lane list among the four quarters, and put $x=k/s$. The cardinalities prescribed above give $\log_2 V_0\le sH_2(x/4)+O(\log(s+1))$. Each quarter has at most $V_0$ candidate lane pairs. Sort both lane lists, then sweep to report exactly the pairs in the required interval. Their expected number is at most $2V_0/H$. Abort if any quarter exceeds $l=\lceil512 V_0/H\rceil$, so that the four abort tests together cost probability at most $1/64$. List work is $O(\sqrt{V_0}+l)\operatorname{poly}(L)$.

For either half, a raw ordered pair of quarters, including overlapping pairs, passes its half-window and first-quarter test with probability at most $1/(MH)$ by the two independent translations, conditional on $A$. Cap each half at $256\lceil V_0^2/(MH)\rceil$ raw pairs. Their capped counts can be computed from the sorted tables without listing all records. Every quarter syndrome is unique within its table since two quarters have combined cardinality less than $s$. A fixed half key therefore has at most $l$ raw pairs on either side. Once overlaps within a pair are discarded, all valid unions on one side with that same key are identical since their combined cardinality is less than $s$.

Split the combined sorted raw half-key ranks into chunks of length $l$. To test a chunk, find its endpoint keys by binary search using raw prefix counts. Report the full endpoint groups along with the interior, in $O(l)\operatorname{poly}(L)$ gates and space by sorted range scans. Check disjointness within each half and deduplicate by side and physical union. At most one union on each side remains per key. Verify disjointness across the two halves and the original native equation on every candidate pair. These tests keep the binary choice at every site in all three joins.

There are $O(1+V_0/M)$ capped chunks. Bounded quantum search gives the gate bound

$$
 O\!\left(\max\{\sqrt{V_0},\ V_0/H,\ V_0^{3/2}/(H\sqrt M)\}\right)\operatorname{poly}(L),
$$

and space $O(\max\{\sqrt{V_0},V_0/H\})\operatorname{poly}(L)$. Rounding the denominator or the list sizes in this estimate causes only a polynomial factor: $H\le N_U,N_V\le V_0$ since every first quarter of a planted half belongs to its candidate table. All random exposure and cap losses leave constant joint success probability on the correct arm. Repeat a constant number of times and try all arms. Every returned candidate is verified at the original prime.

The three gate exponents per site are bounded by $H_2(x/4)/2$, $H_2(x/4)-x/2$, and $1.5H_2(x/4)-x$, up to polynomial factors. Each is increasing on $0\le x\le1/2$, as follows from $H_2'(x/4)=\log_2((4-x)/x)\ge\log_2 7$. At the upper endpoint the third exponent dominates for gates and the second for space. The bound remains exponential at growing linear support.
