# Tensor contraction with the native prime check

For dyadic degree \(n\), let \(p\) be prime, \(\omega\) of order \(2n\bmod p\), \(P=\{x\in\mathbb Z^n:\sum_i x_i\omega^i=0\bmod p\}\), \(q(x)=\sum_i x_i^2\), and \(\mu=\min_{0\ne x\in P}q(x)\). We seek the least positive energy through a supplied integer cap \(B\), with a witness or a certificate that the ball is empty.

## An input-selected contraction

Choose a unit \(g\bmod p\) and radix \(d\ge2\). Expand the least nonnegative lifts \(r_i=[g\omega^i]_p\) and \(p\) into \(m\) digits \(r_{ji},p_j\), padding to the digit length of \(p\). Put \(C=\min(B,\lfloor\sqrt{nB}\rfloor)\). Keep the physical unary costs \(x_i^2\). Add a zero-cost integer quotient \(|k|\le C\) and zero-cost integer carries \(|u_j|\le2C\), with \(u_0=u_m=0\). The rows are

$$
 \sum_i r_{ji}x_i-p_jk+u_j-du_{j+1}=0.
$$

For \(q(x)\le B\), integrality and Cauchy–Schwarz give \(\|x\|_1\le C\). Native membership gives an integer \(k=\sum r_ix_i/p\) of magnitude at most \(C\). Successive exact low-digit divisions give the carries, and induction gives \(|u_j|\le2C\). Conversely each integer row residual is bounded by \(2(d-1)C+2(d+1)C=4dC\). Take a prime \(\ell>4dC\), using \(\ell=2\) at \(B=0\). A zero row over \(\mathbb F_\ell\) is an integer equality. Multiplying row \(j\) by \(d^j\) and summing cancels the carries. The resulting small-field code with its unary domains solves the original bounded problem exactly.

The \(N=n+m\) columns of this matrix \(M\) are the leaves of a binary tree. Let \(V_S\) be the column span on a subtree and \(W_S=V_S\cap V_{S^c}\). A partial assignment of a global solution has partial syndrome in \(W_S\). Store the least cost for each such syndrome and a bit recording whether a physical digit is nonzero. Merge by adding syndromes and costs and taking Boolean OR. Drop costs above \(B\), keep minimizing predecessors, and read the root at syndrome zero with the nonzero bit set. Replacing a witness by a cheaper one with the same key preserves every continuation. Each auxiliary bound is enforced at its leaf.

For width \(h=\max_S\dim W_S\), the contraction costs \(\ell^{O(h)}\operatorname{poly}(N,B,d,\log p)\), including witness recovery. The tree itself can be acquired. The symmetric submodular function \(\dim W_S=\operatorname{rank} M_S+\operatorname{rank} M_{S^c}-\operatorname{rank} M\) has a polynomial-time value oracle. Testing width \(h\) and constructing a tree within that width costs \(N^{O(h+1)}\) oracle time. Thus a polynomial-size menu of gauges and radices can be tried with a width budget, including all failed tests. A polylogarithmic-width member gives a quasipolynomial total bound for polynomial \(B,d\). The replay measures six elementary layouts. [Oum and Seymour, *Testing Branch-width*, introduction and §6](https://web.math.princeton.edu/~pds/papers/testingbw/paper.pdf)

A complementary energy bound can be computed for all states. Choose a linear map \(L\) on syndrome vectors with output dimension \(r\). A bottom-up, then top-down min-plus pass on \(LM\) gives the exact minimum complementary energy for each projected syndrome at every node. Use the same unary domains, zero auxiliary costs, and allow a zero completion. There are at most \(\ell^r\) keys per table and \(\ell^{2r}\) pairs per merge. Discard an inside state of cost \(e\) and syndrome \(s\) when the outside price at \(-Ls\) exceeds \(B-e\).

## A lower bound on actual table entries

Suppose \(\mu>n/64\), \(2^{n/4}\le p<2^{1+n/4}\), and \(n\) is sufficiently large. These hypotheses hold on the [dense native family](PROFILE_REALIZABILITY.md). Take \(B\ge\lfloor n/64\rfloor\). Even at \(B=\mu\), every radix, multiplier and binary column tree has an edge with exponentially many distinct locally affordable partial syndromes which survive outside-span filtering.

**Choose a common-syndrome family.** Draw a uniform binary word \(y\). Consider the \(m\) linear statistics

$$
  \sum_i(r_i/p)y_i,\qquad
  \sum_i ((r_i\bmod d^j)/d^j)y_i\quad(1\le j<m).
$$

Their weights lie in \([0,1]\). Except on a set of measure at most \(2m\exp(-C^2/(32n))\), all are within \(C/8\) of their means by Hoeffding's inequality. This measure tends to zero since \(C\ge\lfloor n/64\rfloor\) and \(m=O(n)\). We may discard a further collection of measure at most \(1/4\). At least \(2^{n-1}/p\) surviving words then share a residue \(\sum r_i y_i\bmod p\). Call the family \(\mathcal F\).

For any pair \(y,y'\) in it, \(x=y-y'\) belongs to \(P\), and its integer quotient has magnitude at most \(C/4\). The prefix identity

$$
 u_j=\sum_i\frac{r_i\bmod d^j}{d^j}x_i
       -\frac{p\bmod d^j}{d^j}k
$$

gives \(|u_j|\le C/2\). The auxiliary differences meet their domains for every pair. The global physical energies of the differences may exceed \(B\).

**Find a small component with many patterns.** Choose \(2\le t<\mu\) with \(t\le B,C\). Give physical leaves weight one and other leaves weight zero. Partition in postorder, cutting a subtree off the remaining tree when its remaining weight reaches \(\lfloor t/2\rfloor+1\). Each new component has at most \(2\lfloor t/2\rfloor\le t\) physical leaves, since the two child remainders were smaller than the cutoff. Include the final root component. There are at most \(K=1+n/(\lfloor t/2\rfloor+1)\) components. A component can have holes from earlier cuts.

In this order group the current family by its physical bits on the component and retain a largest group. The ratios of successive family sizes multiply to \(|\mathcal F|\), since the final group specifies all bits. At some component at least \(|\mathcal F|^{1/K}\) different patterns extend a common earlier physical prefix. Keep one word for each and take one as base. In the **full rooted subtree** \(S\) at the top of this component, every difference from the base has physical cost at most \(t\). The physical entries in the holes agree. Keep all auxiliary entries of the global difference in \(S\), including those in the holes. Its partial syndrome passes the original outside-span test at every descendant since the global difference is a codeword.

Distinct patterns give distinct partial syndromes on \(S\). Otherwise subtract their full-subtree assignments and set all outside entries to zero. This is a zero field syndrome with bounded auxiliary entries: the auxiliary differences on \(S\) are those for the original pair of binary words. Its nonzero physical part has energy and \(\ell_1\)-norm at most \(t\). The integer digit-row bounds and telescoping now give a nonzero member of \(P\) of energy at most \(t<\mu\), a contradiction. This also shows that a component with more than one such pattern cannot be the final root.

Every required merge within \(S\) has a witness through cap \(t\), and minimum-cost replacement can only lower its cost. Taking \(t=\lfloor n/64\rfloor\) forces an actual sparse table of at least \(2^{(3/512-o(1))n}\) states: asymptotically the number of pieces is at most 128 (for dyadic \(n\ge128\), the number of cuts is at most \(\lfloor n/(n/128+1)\rfloor\)). Thus \(h\log_2\ell=\Omega(n)\). In particular \(h=\Omega(n/\log n)\) for polynomial radix and cap and the first eligible prime. All choices of gauge and tree in this statement can depend on the input.

**Jointly imposing redundant prime checks.** One may stack different gauges, each with its own quotient and carries, sharing all physical digits and choosing the field large enough for every row. The proof still applies to every tree on this larger collection of columns. Concentrate all the prefix statistics together. If their total number is \(\exp(o(n))\), the excluded mass still tends to zero. Choose the large binary family by the *original* native residue: equality of that residue implies integrality of every gauge's quotient. Keep all corresponding auxiliary differences. Colliding full-subtree syndromes would give an integer native relation by telescoping any one complete check. The component count charges only physical leaves. The same proof allows different radices \(d_j\ge2\) by replacing \(d^j\) in each prefix formula with \(\prod_{i<j}d_i\) and using the local radix in each carry row. These extensions also apply to the separately priced projections and the allowed-support result below.

## Exact complementary prices with a small range

Allow a menu of \(J\) node/map pairs. The projected outside physical checksum on binary inputs has at most \(R\) possible labels per test. For scalar row rank at most \(r\) over \(\mathbb F_\ell\) one may take \(R=\ell^r\). The menu may be chosen after inspecting the input and tree, and different states may use different members. If \(\log(JR)=o(n)\), an exponentially populated table survives even when each test computes the exact complementary minimum under its projection.

For a fixed test on the outside binary cube, call a label bin nonrare if its mass is at least \(a=(8JR)^{-1}\). A random point's own label is rare with probability at most \(Ra\). For a nonrare bin \(A\), its Hamming distance function has coordinate differences at most one and is zero on mass at least \(a\). The lower-tail bounded-differences inequality gives \(\mathbb E\,\mathrm{dist}(y,A)\le\sqrt{n\log(1/a)/2}\). The upper tail gives

$$
 \Pr[\mathrm{dist}(y,A)>D]\le a,\qquad
 D=\left\lceil\sqrt{2n\log(8JR)}\right\rceil.
$$

By a union bound over all tests and all their nonrare bins, with probability at least \(3/4\) a word has its own label nonrare and is within distance \(D\) of every nonrare bin for every test. Use the discarded mass as the extra exclusion when constructing \(\mathcal F\), before selecting its common native residue.

Set \(t=\lfloor n/64\rfloor-D\), which is eventually positive and linear in \(n\). At any descendant test inside the branching subtree, the outside label of a pattern representative \(y\) is nonrare. There is an outside binary word \(\widetilde y\) within distance \(D\) of the common base \(y'\) with the same label as \(y\). Use \(\widetilde y-y'\) as the outside physical digits, and keep the original auxiliary differences. Linearity preserves the projected outside checksum. The outside cost is at most \(D\) and the inside cost is at most \(t\). Each test admits an integer completion within \(B\), satisfying the auxiliary domains. The full outside-span test separately has the original global difference as a witness.

The postorder counting argument therefore still gives \(2^{\Omega(n)}\) actual states. The completions in different tests can differ. A combined projection priced in one call counts as one map with its full joint range. Exact outside energy grades, restrictions on outside digits beyond the domains treated here, or a test with exponential effective range require a separate analysis. A short description of a state-dependent rule alone does not bound the number of different maps that rule may apply.

## Supplying allowed support positions

The obstruction persists when an arbitrary set of positions is pinned to zero, provided the remaining set \(U\) has size \(s\ge\gamma n\) for a fixed \(\gamma>0\). The set can depend on the prime, the tree or a shortest word. Free positions have the original signed integer domains. In particular this applies to the relaxation in which the true support is supplied as an allowed set.

Choose a fixed integer \(A\ge2\) with \(\gamma\log_2 A>1/4\). In the counting proof take independent uniform digits \(y_i\in\{0,\ldots,A-1\}\) on \(U\), all other digits zero. Carry concentration loses a factor \((A-1)^2\) in its tail exponent, which still grows linearly in \(n\). The good common-syndrome family has size at least \(A^s/(2p)=2^{\Omega_\gamma(n)}\). The distance-to-bin proof uses Hamming distance on this product alphabet. Changing one coordinate still changes that distance by at most one. The replacement outside has energy at most \((A-1)^2D\). Assign physical weight one only to the free positions in the postorder partition. With

$$
                t=\left\lfloor\frac{\lfloor n/64\rfloor}{(A-1)^2}\right\rfloor-D ,
$$

each branching-subtree witness costs at most \((A-1)^2t\). Subtree collisions would yield a native difference of energy at most this value, strictly less than \(\mu\). The cost plus that of each projected completion is within \(B\). The auxiliary differences obey the same bounds by the rescaled concentration argument. There are \(O_\gamma(1)\) components and some table still has \(2^{\Omega_\gamma(n)}\) distinct keys. Auxiliary binary words of larger digit range are only counting devices. Their locally used integer differences meet the original energy and digit caps.

For almost all split primes in the dense interval, every minimizer in fact needs a positive fraction of the coordinates. There exists a word through energy \(n\) by binary collision. Among all ambient words with \(q\le n\), those of support \(j\) number at most \(2^j\binom nj^2\): choose the positions, signs and positive magnitudes summing to at most \(n\). For \(j\le n/128\) this totals at most \(2^{(2H_2(1/128)+1/128+o(1))n}\), of exponent below \(1/4\). Each nonzero word can meet only \(O(\log n)\) primes in this interval since its nonzero cyclotomic norm is at most \(n^{n/2}\). The [split-prime count](RAMIFIED_BLOCK_TRANSFER.md) absorbs the resulting exceptions. On this common dense family, every window obtained solely by pinning coordinates to zero that contains any minimum has the exponential-table obstruction. Requiring exact magnitudes or enforcing that every permitted site be occupied changes the local language.

## Arbitrary tree tensors representing membership through the whole ball

Here the coefficient field and tensor entries are arbitrary. Take \(B=n\). Among binary words choose a full common-syndrome fiber \(\mathcal F\) of size at least \(2^n/p\) and a base \(y_0\) in it. Restrict digit \(i\) to \(\{-y_{0i},1-y_{0i}\}\). All words in this cube have energy at most \(n\), and the feasible words are exactly \(\mathcal F-y_0\).

Suppose a tree tensor on the physical leaves has nonzero value on each feasible word and zero on every other word in this cube. For a component with at most \(t<\mu\) leaves, distinct local patterns have different syndromes, since their difference has energy at most \(t\). Nonempty rows of the tensor flattened across that component have disjoint supports. Its rank is at least the number of local patterns attained by \(\mathcal F\), over any field. Its rank is also at most the product of the bond dimensions on the component's cut edges. For the postorder partition above, the product of the numbers of local patterns is at least \(|\mathcal F|\). Each cut edge occurs twice, so the maximum bond dimension \(\chi\) satisfies

$$
                         \chi^{2(K-1)}\ge 2^n/p .
$$

Full native membership through this cap has exponential tree bond dimension on the dense family. This statement concerns tensors representing the predicate on physical digits. A circuit asked only for the minimum or one scalar coefficient need not represent that predicate.

## Checks

The [executable replay](../code/experiments/carry_code_windows.py) accepts \(n,p,\omega,B,g,d\). On \(n=8,p=337,\omega=30,g=7,d=8\) it certifies the ball through energy five empty and returns \(1+X^3-2X^4\) at energy six. Checking the first projected row reduces the main table peak from 2,025 to 944 states and matched pairs from 15,469 to 8,211. Complementary-price preparation costs another 39,434 pairs. Independent direct enumeration verifies the minimum.

On \(n=32,p=30^{32}+1,\omega=d=30,g=1\), a width-two tree returns \(-1-30X^{31}\) at \(B=901\), with a peak of 20,679 states and 708,683 pair checks. An independent check uses \(P=(30-X)R\) by its index, and \(\|(30-X)z\|\ge29\|z\|\). An integer \(z\) of squared length at least two gives energy strictly above 901, and coordinate units attain 901. This 158-bit example lies outside the dense interval. For the family \(p=d^n+1\), when prime, the physical columns are single digits and the carries couple adjacent rows. With the quotient column first and the physical and carry columns swept in digit order, at most one active digit row and the quotient column contribute to a cut, giving width at most two.
