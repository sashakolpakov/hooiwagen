# Joint zero checks and sparse errors around a native rotation orbit

Let \(n\) be a power of two, \(R=\mathbb Z[X]/(X^n+1)\), and \(P\) the kernel of evaluation at an element of order \(2n\) modulo an odd prime \(p\). Write \(q(f)=\sum f_i^2\). This note gives two ways of using a check repeatedly on the **same** word. The first has unconditional coverage. The second pays for complete physical word recovery under a stronger hypothesis about the check.

## Selecting several proper zero classes at once

Use the [angular tag](NATIVE_ANGULAR_FILTERS.md) with \(d=n/4\), \(e=d/2\), even digit bases \(t,T\), and \(D\) a power of two. Its physical readout is \(y=J(Uf-\overline{Uf})\), where \(U=\sum_{j=0}^3(-t)^jX^{-1-j}\) and \(J\) reads the first signed odd cycle. Consider the one scalar check
\[
                    L(f)=T y_e(f)-y_0(f)\pmod D .
\]
In the operator ring, \(I=Z^e\) has \(I^2=-1\) and the \(I\)-coefficient of a real element is zero. Thus \(L/(T^2+1)\) is the \(I\)-coefficient of \(y/(T+I)\) in the quotient by the real subring. A tag parameterization that specifies this quotient can impose the check directly. The finite branching below can equally use \(L\) on physical words. The single-coordinate observation came from the parallel discussion of the [subfield supplier](NATIVE_SOURCE_LIFTING.md).

For \(n\ge32\), the support \(S\) of \(L\) is contained in \(\{0,\ldots,5\}\) and its translate by \(n/2\). Indeed the two signed odd exponents read by \(J\) here are \(1\) and \(1+n/2\) modulo \(n\), the latter by the order of 5 and repeated squaring. For the first, the contributing input sites are \(2,\ldots,5\) and \(0,\ldots,3\). The second gives their half-turn translates. The coefficient at position zero in \(y_0\) is odd. In particular \(L:R\to\mathbb Z/D\) is surjective. All its signed translates \(L_j(f)=L(X^j f)\) have the same properties.

**Joint selection.** Put \(m=\lfloor n/12\rfloor\) and use just the shifts \(0,6,\ldots,6(m-1)\). Their check supports are pairwise disjoint, including across the half turn. For any \(q(f)\le B<m\), at most \(B\) of these supports meet a nonzero coefficient. Thus at least a fraction \(\delta=1-B/m\) of the checks have known value zero. In the cyclic ordering of the \(m\) checks, some interval of \(l=\lceil h/\delta\rceil\le m\) consecutive checks has at least \(h\) zeros, by averaging its starting index.

Enumerate the \(m\) intervals and all their \(h\)-subsets. For each impose \(L_j(f)=0\) at its chosen shifts. This constructs at most \(m\binom l h\) windows and covers **every** word through \(B\), with all \(h\) constraints holding on its original orientation. Each window has exact index \(D^h\) in \(P\). The disjoint supports give independent unit pivots over \(\mathbb Z/D\), and \(P\) surjects onto \(R/DR\) since its index is odd. The construction costs \(n\,2^{O_\delta(h)}\operatorname{poly}(n,\log D)\) for fixed positive \(\delta\). For sufficiently large \(n\) on the hard native interval the bound \(B=\lfloor .067310 n\rfloor\) gives \(\delta>.19\). Thus polylogarithmically many simultaneous zero checks have a quasipolynomial acquisition cost. [Uniform energy cap](SIGNED_JOHNSON_JOIN.md)

For coverage of all *ordinary* affordable words the exponential dependence on \(h\) is necessary for this type of menu. Independently make each digit a random sign with probability \(\rho=B/(2n)\) and zero otherwise. The energy is at most \(B\) with probability at least one half. For a unit-pivot check, condition on the other digits in its support. The probability of any prescribed value is at most \(1-\rho\) for \(\rho\le1/2\), including for a check modulo two. A window of \(h\) checks with disjoint supports has probability at most \((1-\rho)^h\). A union covering the physical ball therefore needs at least \(\tfrac12(1-\rho)^{-h}\) windows. They can depend arbitrarily on the input prime. This lower bound uses coverage of the ordinary ball; it does not impose that cost for coverage of a single native minimum.

**Price of explicit enumeration.** For any one such window, fix zero physical coefficients on the union of its chosen supports. If \(h=o(n)\), there are \(N=n-o(n)\) available positions. On these positions take signed words of weight \(\lceil .03604N\rceil\) and divide them into \(p\) buckets by their original syndrome. Because \(\log_2 p=N/4+o(n)\), the largest bucket still has at least \(2^{(.009871-o(1))n}\) words. In its graph put an edge when the normalized inner product exceeds \(.06618\). The signed constant-weight bound in the cited proof, applied in dimension \(N\), bounds its independence number by \(2^{(.009844+o(1))n}\). The greedy independent-set bound yields a vertex of degree at least \(2^{(.000027-o(1))n}-1\). The differences from that vertex to its neighbors are distinct nonzero members of \(P\), supported entirely in the available positions. They have energy \(<2\lceil .03604N\rceil(1-.06618)\le .067310 n\) for large \(n\). All lie in the specified window, regardless of how the shifts were chosen from \(p\). This conclusion applies even at \(h\asymp n/\log n\), where the index can be exponential. It concerns explicit listing through the universal cap. It gives no count at the exact minimum or lower bound for an implicit minimum computation.

The same proof allows an additional arbitrary homogeneous check of image size \(2^{o(n)}\). Extend a check on \(P\) to \(R\) when the image has order coprime to \(p\), or first partition into the \(p\) cosets of \(P\) and refine each coset by the check on differences. The largest refined bucket loses only \(o(n)\) bits. For an affine check with nonzero target, these differences land in its homogeneous kernel. The proof does not place them in that affine class.

The finite cover check forms the scalar row directly from \(U\), conjugation and the signed powers of 5. It verifies the disjoint supports and tests every minimal set of unspoiled checks at the chosen caps. At \(n=128,B=7\), 45 two-check windows cover all 120 minimal masks. At \(n=256,B=17\), 1,330 three-check windows cover all 5,985 minimal masks. This checks the combinatorial cover independently of a shortest word. [Run the cover checks](../code/experiments/joint_zero_checks.py)

## Recovering a word from sparse errors in a rotation check

Let \(M=2^b\) and let an input check \(\lambda:P\longrightarrow\mathbb Z/M\) be surjective. It extends to \(R\) by \(\lambda'(v)=p^{-1}\lambda(pv)\bmod M\). Put \(a=\sum_i\lambda'(X^i)X^{-i}\). The \(j\)-th coefficient of \(af\bmod M\) equals \(\lambda(X^{-j}f)\). Some coefficient of \(a\) is odd. In \(R_2=R\otimes\mathbb Z_2\) the uniformizer \(\pi=1-X\) satisfies \((\pi^n)=(2)\), so \(v_\pi(a)<n\) and \(2/a\) is integral.

Suppose \(af\bmod M\) differs from a known word \(w\) at at most \(s\) sites. Guess those sites, forming a set \(E\). If \(b\ge2\), then \(2f\bmod M\) belongs to the known affine group
\[
              (2/a)w+\operatorname{span}_{\mathbb Z/M}
                      \{(2/a)X^j:j\in E\}.
\]
Use an integral dyadic lift of \(a\) to form \(2/a\). There are at most \(s\) coordinate pivots injective on the group of differences. Indeed choose coordinates injective on its two-torsion by binary elimination. A nonzero kernel on the group itself would contain an element of order two. Enumerate the pivot digits of \(2f\) in their physical bounds, reconstruct the group element by Smith form, and obtain \(f\bmod 2^{b-1}\). At most \(\lfloor4B/2^{2(b-1)}\rfloor\) coordinates of an affordable lift can differ from its centered representative, counting ties as possible exceptions. Guess the exceptions and bounded digits, then recheck the original conditions. This costs \(n^{O(1+s+B/2^{2(b-1)})}\operatorname{poly}(\text{input bits})\) for \(B=\operatorname{poly}(n)\). In particular the magnitudes of the \(s\) reading errors are never enumerated.

For a nontrivial signed lag, use the multiplier \(a(1\pm X^j)\) with \(0<j<n\). Since \(v_\pi(1\pm X^j)=2^{v_2(j)}\le n/2\), four times its inverse is integral. The same solver loses at most two bits. Constant levels can be included as one additional free group column for the all-ones word. One may search all signed lags without a supplied template. This tests sparsity of a *linear* reading of \(f\). Nonzero lags of the autocorrelation \(f\bar f\) do not determine this reading.

## Unknown recurrence and an unknown sensor in a written family

More generally, let \(a(\beta)\) be a known rational map in \(r\) scalar parameters with values in \(K=\mathbb Q[X]/(X^n+1)\). Allow specializations in the dyadic completion with \(a(\beta)\in R_2\setminus2R_2\). Take a monic \(C_\theta(X)\) of unknown coefficients in \(\mathbb Z_2\) and degree \(h<n\). A cyclic prediction with at most \(s\) errors can be written
\[
       C_\theta(X)a(\beta)f
            \equiv w+\sum_{j\in E} t_jX^j \pmod{2^bR_2},
                       \qquad |E|\le s .
\]
Here \(w\) is known, or a written integral rational function of the same parameters. For example \(w=C_\theta w_0\) applies the recurrence to the difference from a known template. A recurrence that permits a free initial prefix has up to \(h\) extra exceptional sites. There are no bounds on the missing coefficients or the \(t_j\).

Modulo two, \(X^n+1=(X+1)^n\). Monicity and \(h<n\) give \(v_\pi(C_\theta)\le h\). Hence \(4/(C_\theta a)\) is integral. For each guessed \(E\), form the rational map
\[
        Y(\theta,\beta,t)=(C_\theta a(\beta))^{-1}
                             \left(w+\sum_{j\in E}t_jX^j\right).
\]
The inverse uses the adjugate of the multiplication matrix in the physical basis and has a common denominator. At a genuine solution \(Y-f\in 2^{b-2}R_2\), so every coordinate of \(Y\) is integral, including when the displayed denominator has a large dyadic valuation.

For \(b\ge3\) set \(j=\min(b-2,\lceil\log_2(2\lfloor\sqrt B\rfloor+1)\rceil)\). Apply the [dyadic rational prefix lemma](NATIVE_PHASE_PENCILS.md) to list a containing set of \(Y\bmod2^j\). Its private-prefix argument uses the integral evaluations of binomial polynomials, so nonunit denominators at a genuine solution cause no loss. Complete centered physical lifts by the preceding exception bound. If \(2^j>2\lfloor\sqrt B\rfloor\), the bounded lift is unique. With degree \(\Delta\) of the written rational functions polynomially bounded, the time including support guesses is
\[
      (n(B+1)(1+\Delta))^{O(1+r+h+s+B/2^{2j})}
                         \operatorname{poly}(\text{written bits})
\]
for polynomial \(B\). Here the matrix inverse increases degrees by at most a polynomial factor in \(n,\Delta,h\), and the prefix calculation uses only \(2^j=O(1+\sqrt B)\) symbols' worth of precision. The list can include spurious words. Original native and energy verification suffices to optimize under the promise that one covered word is a global minimum. The list alone does not certify existence of a parameter realizing a particular candidate.

## A uniform limit for randomly chosen sensors

Take \(a\) uniform in \(R/2^bR\), conditioned on \(a\notin2R\). For every shortest \(f\) in \(P\) we have \(v_\pi(f)<n/2\). Otherwise \(f/(1-i)\in R\), since the ideal of \(1-i\) is the \(n/2\)-th power of the unique dyadic prime. The quotient is in \(P\) because \(1-i\) is a unit at the odd native prime. Its energy is \(q(f)/2\), a contradiction. There are at most \(2(2^n-1)\) shortest words. Each nonzero class of \(P/2P\) contains at most one antipodal pair, by the parallelogram identity for the half sum and half difference of two distinct non-antipodes.

For fixed \(f,C_\theta\), before conditioning the product \(a C_\theta f\) is uniform on an ideal of cardinality at least \(2^{bn-n/2-h}\). Conditioning costs at most \(1/(1-2^{-n})\). Allow \(H\) templates specified independently of the random sensor, even if they depend on \(p,f,C_\theta\). The probability of a sparse fit for **any** shortest word, template and monic recurrence of degree \(h\) is bounded by
\[
  \frac{2^{n+1+n/2+h-bn}}{1-2^{-n}}\,
  H\,2^{bh}\sum_{v=0}^{s}\binom nv(2^b-1)^v .
\]
In particular for \(b\ge2\), \(r=0\), \(H\) quasipolynomial and \(h,s=\operatorname{polylog}n\), a quasipolynomial number of independent random sensors misses every minimum with probability tending to one exponentially. The union bound also works with dependent sensors having the same marginal law. Selecting the best tested template or recurrence after seeing the sensor is already included. A sensor deliberately computed from the full native input can behave differently.

## What joint polynomial checks can see on a true mixed half

Write a genuine mixed minimum as \(f=a(X^2)+Xb(X^2)\), with both halves nonzero, \(m=n/2\) and \(\theta=\omega^2\). Fix the coefficient magnitudes of \(b\) and allow arbitrary signs. All \(2^s\) evaluations at \(\theta\) are distinct, where \(s\) is the number of nonzero sites. If two agree, their half-difference is a nonzero integral subword, of energy at most \(q(b)<q(f)\), whose evaluation is zero. Its embedding into the parent contradicts minimality. This uses the minimum only in the proof. No signs or sites are presumed available to a selector.

Take a dyadic divisor \(t\) of \(m\) and a primitive \(t\)-th root \(\eta\) in the residue field. The \(t\) roots \(\rho_j=\theta\eta^j\) form one fiber over the lower site \(\theta^t\). Partition the nonzero physical sites into classes modulo \(t\) of sizes \(s_l\). Let \(S_l\) be the possible signed sums of the terms \(|b_i|\theta^i\) within class \(l\). Then \(|S_l|=2^{s_l}\) by the same subword argument, including \(|S_l|=1\) for empty classes. As the signs vary, their *joint* evaluation vector at the \(\rho_j\) is precisely the discrete Fourier transform of
\[
                         S_0\times\cdots\times S_{t-1}.
\]
The formula follows by separating exponents modulo \(t\), with independent signs in different slots. The transform is invertible in the split field.

In the inverse-transform coordinates \(Y_l\), the vanishing ideal of these points is generated by the univariate polynomials \(\prod_{u\in S_l}(Y_l-u)\). Indeed divide successively by these monic polynomials. The remainder has individual degrees below the cardinalities. Fixing all but one variable and inducting with the univariate root bound shows that a remainder vanishing on the grid is zero. Consequently any polynomial annihilating all affordable child targets is identically zero on the **whole** \(l\)-line through fixed choices of the other slots whenever its degree along that line is less than \(2^{s_l}\). In particular some slot has \(s_l\ge s/t\). All the low-degree tests can hold identically on this line even when most points on it are infeasible. This applies to norm and trace tests when their composition with the evaluation coordinates has the asserted degree.

The guard concerns annihilators required to include the child's unmarked energy shell. Pinning digits or imposing joint conditions on the other half can shrink the grid. An arithmetic circuit can also represent a high-degree polynomial succinctly. To price such a test one still needs the cost to construct and evaluate it on the coupled target and recover a compatible physical lift.

As a retrospective check, substitute the published two-step degree-32 minimum of energy 190. Both halves have energy 95 and eleven occupied sites. At the native child site each half gave 2,048 distinct residues on its sign cube. For a four-root fiber the four inverse-transform alphabet sizes were \(8,8,8,4\) for one half and \(2,4,16,16\) for the other. The explicit minimum used in this check comes from the [affine renewal replay](AFFINE_CHART_RENEWAL.md#a-strict-comparison-at-degree-32).

## Degree-eight replay

On \((n,p,\omega)=(8,337,191)\), cap six and modulus 32, the first eligible systematic row and the reciprocal of the first eligible strictly-above-cap reduced row furnish two sensors. The search uses all 16 raw or signed lag modes in its menu and all 32 constant levels. With at most two exceptions the combined search finds all 16 shortest words. The identity sensor with the same modes and levels first succeeds at three exceptions. For example the systematic sensor at lag six attains level 31 in six positions for the word \((-1,0,0,-1,0,0,0,-2)\). The two-sensor search charges 1,184 support choices, 102,688 pivot-digit trials and 4,776 original prime tests. Independent full enumeration after selection verifies the hit sets and minimum six. The fixture and cap were previously known and informed the choice of sensors during development. The executable takes no reference word in its search, and ordinary LLL also attains six. This replay exercises the fixed-sensor pivot method. [Run the replay](../code/experiments/rotation_sensor_successor.py)
