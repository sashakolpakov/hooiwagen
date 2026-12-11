# An exact Euclidean price for a high bit

Alexander Kolpakov

Let \(C\) be a finite dyadic residue module of exponent \(M=2^e\), \(e\ge1\), shared by the two arms. Write \(O=\mathbb Z[\eta]\), where \(\eta^m=-1\) and \(m\) is a power of two. The most significant bit of a translated additive character gives fractional covering weight two on every input. A positive definite affine construction implements one such bit with \(e\) extra ring coordinates. This rank is optimal for a single exact affine distance price on the full scalar label module when \(m\ge2\).

## Separating every unequal pair

Take a uniformly random homomorphism \(\chi:C\to\mathbb Z/M\), and an independent uniform \(s\in\mathbb Z/M\). Read the high bit of \(\chi(c)+s\), using representatives in \([0,M-1]\). Smith arithmetic samples both in polynomial bit time. For \(d=u-v\ne0\), the evaluation \(\chi(d)\) is uniform on the subgroup of order \(\operatorname{ord}(d)\). In additive Smith coordinates its image is a sum of cyclic subgroups whose orders have least common multiple \(\operatorname{ord}(d)\). This subgroup contains \(M/2\). The translation makes \(\chi(v)+s\) uniform independently of \(\chi(d)\). Pairing subgroup elements differing by \(M/2\) shows that the two bits disagree with probability exactly \(1/2\). Twice the uniform law on tests therefore covers every unequal pair to weight one, including every incompatible affordable pair.

The cost of pricing the common cells requires separate accounting. On \(\mathbb Z/M\), the characters \(x\mapsto 2^{e-1-j}x\) give the individual bits. Any \(k\le e\) distinct such tests give all \(2^k\) truth patterns.

## Pricing one bit and reusing its digits

Promote the character to the \(O\)-linear reading
\[
 D(c)=\sum_{i=0}^{m-1}\chi(\eta^{-i}c)\eta^i\pmod {MO}.
\]
The signed wrap gives \(D(\eta c)=\eta D(c)\). Introduce \(e\) ring coordinates \(y_j\) with \(\sum_{j<e}2^j y_j=D(c)+s\bmod MO\), where the translation is at the constant coefficient. Center every digit coefficient at \(1/2\), except the constant coefficient of \(y_{e-1}\), centered at the required bit \(\sigma\in\{0,1\}\). The exact minimum auxiliary squared distance is
\[
 C_0+{\bf1}\{\operatorname{highbit}(\chi(c)+s)\ne\sigma\},
 \qquad C_0=(me-1)/4.
\]
The ordinary binary expansion of each coefficient attains this value. Every half-integer coordinate contributes at least \(1/4\), with equality only at 0 or 1. Attaining the baseline forces the binary expansion and the prescribed bit. All excess above the baseline is integral. Both orientations and the endpoints of both half intervals are included.

For a physical cap \(B\), weight the auxiliary distance by \(W>B\) and test through \(B+WC_0\). This gives the cheapest accepted word through \(B\) or certifies absence. If the physical word must be nonzero and its affine domain contains zero, try its first nonzero \((1-\eta)\)-adic digit in the direction lattice. The inverse Gram gives a polynomial depth bound and there are \(2^r\) children at each step at physical rank \(r\). The extra coordinates cannot supply a false witness with zero physical word. The affine child calls have rank \(r+e\). [Character promotion](ADAPTIVE_GLUE_ORBIT_PRICES.md) · [Physical nonzero guard](ARBITRARY_MODULUS_CHEAP_ARM_EXCLUSION.md)

All signed bit prices of the **same translated reading** can share the digit coordinates. For rational prices \(a_\ell\) at its \(me\) digit positions, choose \(W>\sum_\ell|a_\ell|\) and center the \(\ell\)-th coordinate at \(1/2-a_\ell/(2W)\) with weight \(W\). The two binary prices differ by \(a_\ell\). Every other integer costs at least \(2W-|a_\ell|\) above the smaller binary cost. This exceeds the whole spread of binary scores, so the genuine binary expansion minimizes. Subtract the known constant to obtain the exact signed score in polynomial written length.

## A matching rank and branch bound

Now \(C=O/MO\), and the test reads the high bit of its constant coefficient. Let a branch have domain an affine \(O\)-coset \(c+H\). Its auxiliary price is a constant plus squared distance to a lattice \(\Lambda\) with a shift depending \(O\)-linearly on \(h\in H\) modulo \(\Lambda\). Allow arbitrary positive definite metrics and centers. Suppose the minimum over \(J\) branch prices has one common global minimum on the accepted half, and is strictly higher throughout the rejected half. An unavailable branch has cost \(+\infty\). If each auxiliary lattice has ordinary dimension at most \(mp\) in its span, with its shifts taking values in the same span modulo that lattice, then
\[
                          J\,2^{mp}\ \ge\ 2^{me-1}.
\]

Consider any branch attaining the common floor. Its labels at the floor attain its own global minimum. The kernel of its shift map \(H\to V/\Lambda\) preserves this set. Any nonzero \(O\)-stable kernel contains an element with nonzero constant coefficient after rotating by a power of \(\eta\). Its integer multiples then include an element of constant coefficient \(M/2\) modulo \(M\). Adding that element flips the bit of every label. Hence the kernel is zero. The distinct labels attaining the common floor correspond to distinct closest points to a single target in the union of the branch fibers. This union is an affine lattice because the image subgroup is finite. In dimension \(D\) there are at most \(2^D\) closest points: two equal modulo twice the lattice have a lattice midpoint strictly closer by the parallelogram identity. Each active branch thus contributes at most \(2^{mp}\) cheap labels. There are \(2^{me-1}\) to cover.

In particular a single branch needs \(e\) ring coordinates when \(m\ge2\). For \(1\le p\le e\) an explicit upper bound is within a factor two of the branch lower bound. Branch on the value of \(D(c)+s\bmod 2^{e-p}O\), with at most \(2^{m(e-p)}\) possibilities. On each affine branch subtract its low-digit representative whose coefficients lie in \(0,\ldots,2^{e-p}-1\), then divide by \(2^{e-p}\). This gives an affine \(O\)-reading modulo \(2^pO\), and the desired high bit is the high bit of its constant coefficient. Use \(p\) digit coordinates for this remaining modulus. At \(p=0\), the \(2^{me-1}\) accepted singleton labels suffice for testing membership on the full scalar module.

This counts exact affine distance prices with a common floor on every accepted residue. Inequalities, adaptive feasibility algorithms, and methods that use the physical costs to visit only selected residues can have different costs. [Learning affine residue tests](ACQUIRING_ARBITRARY_GLUE_TESTS.md) · [Lower bound for pure coset separation](HIGH_FRACTIONAL_GLUE_COVER.md)

## Finite checks

An independent min-plus calculation minimized over signed integer digits. For each lane \(j\) it computed the least cost for every possible increment \(2^j y_j\bmod M\) by checking the two nearest integer translations, then convolved the lane tables. All 2,044 scalar checks at \(e=1,\ldots,9\), across every residue and both polarities, gave the exact stated score. A further 2,384 checks with a selected coefficient and all remaining targets at half integers agreed for \((e,m)=(1,2),(2,2),(3,2),(2,4)\). These checks exercise the digit prices. The rank and branch inequalities follow from the closest-point argument above.

## A binary-written modulus of arbitrary parity

For \(M\ge2\) consider a balanced cyclic window of length \(h=\lfloor M/2\rfloor\) or \(\lceil M/2\rceil\). Translate the prescribed accepted interval to \(0,\ldots,h-1\) in the selected coefficient. For a pair whose difference has additive order \(d>1\), its character value is uniform on the order-\(d\) subgroup. Averaging over the independent translation and over that subgroup gives separation probability
\[
  \frac{2}{d^2}\sum_{j=0}^{d-1}\min(j,d-j)
  =
  \begin{cases}
      1/2,&d\ \text{even},\\
      (1-d^{-2})/2,&d\ \text{odd}.
  \end{cases}
\]
Indeed a cyclic shift by \(jM/d\) changes \(2(M/d)\min(j,d-j)\) membership bits in a balanced window. The probability is at least \(4/9\), so a fractional cover of weight \(9/4\) suffices for all moduli.

There is a direct positive quadratic price with at most \(\lceil\log_2 h\rceil+2\) ring coordinates. For \(h>1\) let \(a=\lceil\log_2 h\rceil\). Take digit weights \(1,2,\ldots,2^{a-2}\) followed by \(h-2^{a-1}\), omitting the initial list if \(a=1\). Their subset sums cover precisely \(0,\ldots,h-1\), since the first list covers \(0,\ldots,2^{a-1}-1\) and the last weight is between 1 and \(2^{a-1}\). For \(h=1\) the list is empty. Add a selector digit of weight \(h\). If \(2h=M-1\), add a second selector of weight \(2h\). Use one ring congruence equating the weighted digit sum to the translated promoted reading modulo \(M\).

Write \(p\) for the number of ring digits and \(k\) for the number of selectors. Center each selector's constant coefficient at zero and the other \(mp-k\) coefficients at \(1/2\). For an accepted label choose all selector digits zero at the selected site. Every rejected residue has a binary representation using exactly one selector there: weight \(h\) covers the next interval, and \(2h\) covers the last residue when necessary. At every other site all residues are attainable with binary digits. Conversely achieving baseline forces a subset sum of the original weights at the selected site. The minimum is therefore exactly \((mp-k)/4\) plus the mismatch bit, including every signed nonbinary lift. This construction allows the ordinary binary digits to overlap as subset sums, and only tests interval membership. It makes no assumption on the rational-prime factorization of \(M\).

The branch lower bound on \(O/MO\) becomes \(J2^{mp}\ge hM^{m-1}\). A nonzero projected kernel of order \(d>1\) cannot keep any coset inside a contiguous window of length at most \(\lceil M/2\rceil\): the shortest interval containing that entire order-\(d\) coset has length \(M-M/d+1\). Rotate a nonzero ring-kernel element to see a nonzero constant coefficient as before, then apply the same closest-point argument. Thus the binary precision enters the auxiliary dimension even for some single tests at fixed field degree. This conclusion applies to the common-floor representation specified above.

Exact minimization over signed digits for every modulus from 2 through 128 verified 16,510 selected-site costs across both orientations and another 16,510 neutral-site baselines. Exhaustive character and translation tests on \(\mathbb Z/3\times\mathbb Z/9\), \(\mathbb Z/2\times\mathbb Z/3\times\mathbb Z/6\), and \(\mathbb Z/4\times\mathbb Z/6\) gave the stated probability on all 1,257 unordered pairs.

## Same-rank pricing on a homogeneous arm

Suppose the physical domain and objective are invariant under \(\pm\eta^j\), and use an unshifted high bit modulo \(M=2^e\). The possible scalar readings on an orbit are exactly the signed coefficients of \(D(c)\). A high bit occurs iff \(D(c)\ne0\). A low bit occurs iff \(D(c)\ne (M/2)(1+\eta+\cdots+\eta^{m-1})\). Indeed every residue outside \(\{0,M/2\}\) has opposite bits under its two signs. Each orientation excludes one whole ring readout. Its complement in \(\operatorname{im}D\) is a union of at most \(\log_2|\operatorname{im}D|\) affine module cosets, the siblings on a binary composition-series path. An unattained forbidden value leaves the full image. Price the pullbacks at the original ring rank, with physical SVP in a zero-containing pullback when zero is forbidden. Rotate the cheapest returned word to attain the prescribed bit. This operation preserves the value of this one homogeneous-arm optimization.

### Sharp unshifted separation

A uniform additive character alone separates every distinct dyadic pair with probability at least \(1/4\). If \(v\notin\langle u\rangle\), characters vanishing on \(u\) take a nonzero subgroup of values on \(v\) by character separation on \(C/\langle u\rangle\). This subgroup contains \(M/2\), so the bit at \(v\) is fair conditional on the value at \(u\). Interchange the labels if needed.

It remains to consider \(v=au\) for a unit \(a\ne1\) modulo the order \(N=2^t\) of \(u\). Write \(f\) for the high-half indicator on \(\mathbb Z/N\), and \(p\) for the disagreement probability of \(f(x)\) and \(f(ax)\) at uniform \(x\). If \(a=-1\), \(p=1-2/N\) with \(N\ge4\). Otherwise \(N\ge8\) and \(A=\min(a,N-a)\) in standard representatives is odd and at least 3. Translation by \(j\) changes \(f\) on a fraction \(2|j|_N/N\), using cyclic length, and changes \(f(a\,\cdot)\) on a fraction \(2|aj|_N/N\). Their difference is at most \(2p\) by the triangle inequality for normalized Hamming distance.

If \(A\ge N/4+1\) take \(j=1\). Else \(N\ge4(A+1)\) and the interval \([N/(4(A-1)),3N/(4(A+1))]\) has length \(N(A-2)/(2(A^2-1))\ge2(A-2)/(A-1)\ge1\). At any integer \(j\) therein, \(j+N/4\le Aj\le3N/4-j\), giving \(|aj|_N\ge j+N/4\). Hence \(p\ge1/4\) in both cases. At \(N=8,a=3\) the only mismatches are \(x=2,6\), proving sharpness. Exhaustion of all pairs in \(\mathbb Z/4\times\mathbb Z/8\), \(\mathbb Z/2\times\mathbb Z/4\times\mathbb Z/8\), and \(\mathbb Z/64\) gave minimum \(1/4\) for each group.

### The common orientation and the number of signatures

On \(\mathbb Z[i]\) the high bits of both coefficients modulo \(M\) can each be attained on the orbit of 1. Requiring both high on the same word has squared minimum 2, attained at \(-1-i\). Orbit averaging the unshifted high bit counts \(2h_1+h_*\) high values among \(2m\) signed coefficients, where \(h_1\) counts coefficients equal to \(M/2\) and \(h_*\) counts coefficients outside \(\{0,M/2\}\). This count and the set of attainable individual bit values agree for \(c\) and \(ac\) for every odd scalar \(a\) and every character. In the systematic example the actual unequal affordable labels have precisely this form. Independent rotations in successive bits lose the joint condition. [Physical systematic example](HIGH_FRACTIONAL_GLUE_COVER.md)

Even translated high-bit tests can require an exponentially large set of globally attained signatures on this example. Use its canonical source \(I=O\), \(b=8m\), \(S=b+1\), \(M=4b^2\). Restrict any bank of additive characters separating all the affordable unequal pairs to the line \(O/MO\) containing the labels \(z,S^{-1}z\). Let \(P=\{0,\ldots,\lfloor b/(4\sqrt m)\rfloor\}^m\). The joint character map reduced modulo \(M/b\) is injective on \(P\). Otherwise a nonzero difference \(z\) has all its readings divisible by \(M/b\). The two labels then have identical full readings since \(1-S^{-1}=bS^{-1}\bmod M\). They are distinct because \(z\notin bO\); their total physical cost \(6q_0(z)\le6m\lfloor b/(4\sqrt m)\rfloor^2\) is below the actual first minimum. This contradicts separation, whatever the translations.

Write \(H\) for the full joint additive image on that line and \(d'\) for its binary generator rank. Its reduction modulo \(M/b\) has order at most \((M/b)^{d'}\), so \(d'\ge\log_{M/b}|P|=\Omega(m)\). Each element of \(H[2]\) has coordinates in \(\{0,M/2\}\). Translating one label by preimages of these \(2^{d'}\) different vectors flips distinct subsets of bits, also with shifted windows. Therefore a separating bank has at least \(2^{\Omega(m)}\) attained signatures on the full group. This counts the cost of materializing all attained signatures. It leaves open how many must be visited after physical pruning and how to optimize over them implicitly.

When the accepted auxiliary price varies, a positive rejection gap still forces rank growth. The proof uses a cheap boundary representative, integer points on the line in a rotated direction, and packing within parity classes. General binary constraints on a homogeneous arm also admit a constructive common-word estimate and exact pricing for certain families of readings. [Robust auxiliary rank bound](ROBUST_HIGH_BIT_PRICE_RANK.md) · [Joint binary syndrome selection](JOINT_BINARY_SYNDROME_SELECTION.md) · [Translated orbits of readings](JOINT_BINARY_ORBIT_PRICES.md)
