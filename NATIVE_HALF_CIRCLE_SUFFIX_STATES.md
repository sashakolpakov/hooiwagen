# Physical suffix states for the fixed native semicircle

Let \(P=\ker \sigma\) in the original coefficient metric, where \(\sigma(x)=\sum_{i=0}^{n-1}x_i\omega^i\bmod p\), \(p=2m+1\) is a split odd prime, and \(\mu\) is the least positive integral square grade in \(P\). Fix \(I=\{1,\ldots,m\}\). There are native inputs with \(\mu>n/64\), \(\log_2 p=O(n)\), and \(p\) exponential in \(n\). One may use the existing norm-divisor and prime-count bound for almost all the indicated split primes. [Dense native inputs](PROFILE_REALIZABILITY.md#how-many-integral-profiles-survive)

## Canonical multiplier on an empty physical shell

On any such input take \(k=\lfloor n/1024\rfloor\) for sufficiently large \(n\); more generally the argument uses \(k\) distinct nonconstant sites, \(s=\lceil\sqrt k\rceil\), and \(C=2s+1\) with \(C^2+4k<\mu\) and \(C<p/8\). Let \(\mathcal U\) be the \(2^k\) vectors taking values \(\pm1\) on those sites and zero elsewhere. All \(\sigma(u)\) are distinct. An equality for two different such words would give the nonzero native word \((u-v)/2\) of grade at most \(k\), since 2 is invertible modulo \(p\).

Take an arc of the integer residue circle of diameter at most \(p/4\) containing at least \(2^k/5\) of these labels, by partition into at most five arcs. Greedily retain a subset at spacing at least \(C+1\) inside the arc, losing a factor at most \(C+1\). One may also ensure all ordered differences of distinct retained labels are distinct in \(\mathbb F_p\). Indeed, if a current set of size \(b\) has this property, at most \(O((b+1)^3)\) choices for the next label violate it or repeat a label. The forbidden equalities involve a new difference coinciding with an old difference, two new opposing differences coinciding (\(2z=a+b'\)), or equality with a previously used label. Thus a maximal such set has size \(\Omega((2^k/(C+1))^{1/3})\). This optional step ensures pointwise physical injectivity below. Denote the retained words, ordered by increasing unwrapped label, by \(u_1,\ldots,u_D\).

The two actual half records on a joined chart are
\[
        a_i=(s+1)e_0+u_i,\qquad b_j=-s e_0+u_j .
\]
Their physical output is \(f_{ij}=a_i-b_j=C e_0+u_i-u_j\). For \(i\ne j\), putting \(h\) equal to the Hamming distance of the signs gives
\[
    q(f_{ij})=C^2+4h<\mu,\qquad
    \max(q(a_i),q(b_j))=k+(s+1)^2
                 \le \lfloor (C^2+4h)/2\rfloor .
\]
The latter follows from \(k\le s^2\) and \(h\ge1\). These are integer half caps for *each actual exact original grade*. Every word is nonzero, every coefficient parity is the same fixed vector \(e_0\bmod2\), and with the difference-unique choice every off-diagonal physical word has a different native residue, hence is a distinct physical word. The two halves occupy overlapping coefficient slots. The chart concerns the cut reading \(a\) before \(b\).

Since \(C+\sigma(u_i)-\sigma(u_j)\) stays strictly between \(-p/2\) and \(p/2\) in this unwrapped chart, its membership in \(I\) has a simple matrix. After excluding the diagonals, which have the smaller grade \(C^2\), the matrix is one below its diagonal and zero above and on it. This is true in the original canonical gauge, with the original fixed \(I\) and no random multiplier. Its rank is \(D-1\) over every field, by the unit triangular minor on the last \(D-1\) rows and the first \(D-1\) columns. Replacing ones by *arbitrary nonzero weights*, including point-dependent phases, leaves the same rank lower bound.

Decompose this matrix as the sum of its \(k\) exact original grade matrices; the diagonals belong to none of them. Rank subadditivity yields an actual empty native grade whose tested semicircle has rank at least \((D-1)/k\). More generally decompose further using any predetermined bank of physical predicates with at most \(U\) joint replies. At least one actual grade and one inhabited reply class have rank at least \((D-1)/(kU)\), even for joint bit tests that do not factor across the chart. The full vector of literal coefficient parities was already fixed before this argument. For \(U=2^{o(k)}\) the remaining rank is exponential. Every exact linear transfer across this half-record cut needs at least that many states in the indicated slice; so does a deterministic continuation automaton whose state determines the suffix acceptance vector. The sets are actual legal records and the highs and lows of the gate represent its actual values. There is no assumption of freely variable history weights. A formula for just the unweighted total, a transfer interleaving the records, or a mandated allocation excluding these pairs need not realize this matrix. The argument establishes an existential high-width reply and does not say which reply an adaptive search must retain.

## Disjoint original-coordinate cuts for a typical supplied multiplier

There is a different statement when the two records must occupy disjoint original coefficient slots. Take two disjoint fixed supports of \(k\) sites and all signs on each. The original grade of their sum is \(2k<\mu\), and both half grades are exactly \(k\). Each side has \(2^k\) distinct residues by the same sign-difference proof. The full parent coefficient parity is fixed. One may further impose a common feasible class of at most \(r<k\) binary linear sign equations: fix compatible partial replies on each side and retain the two resulting affine sign cubes. Each has size at least \(2^{k-r}\). Fix this chart before drawing a uniform \(t\in\mathbb F_p^*\). Test the same \(I\) at the scaled native row \(t\sigma\). No populated word in this chart is native, for any \(t\).

For any fixed set \(S\subset\mathbb F_p\) of \(M\) distinct residues and empirical uniform measure on \(tS\), its expected maximum discrepancy over *all* cyclic intervals satisfies
\[
   \mathbb E_t\sup_J \left|
       |tS\cap J|/M-|J|/p
                       \right|=O(\log(p)/\sqrt M).
\]
For every nonzero frequency, scaling permutes the nonzero frequencies, and Parseval bounds the expected square of the normalized empirical Fourier coefficient by \(p/((p-1)M)\). In Fourier inversion the absolute value of a cyclic interval's normalized coefficient at \(h\ne0\) is at most \(1/(2\min(h,p-h))\), by the finite geometric series. These bounds are simultaneous upper envelopes for all interval endpoints and imply the display by Cauchy–Schwarz and summation.

Apply the discrepancy statement to the left labels and the *negatives* of the right labels. With probability \(1-o(1)\) both dilated measures have interval discrepancy at most \(M_0^{-1/4}\), where \(M_0=2^{k-r}\), whenever \(\log p=o(M_0^{1/4})\). In a fixed quarter-circle one can then lay out \(\Omega(M_0^{1/4})\) consecutive disjoint integer intervals, each of length at least \(2pM_0^{-1/4}\), up to endpoint rounding. Each interval contains a dilated label from both clouds. Choose alternating left and negative-right labels from different consecutive intervals. On the selected labels the gate is the ordinary strict comparison of the two unwrapped positions; the ordered evaluation matrix has a triangular minor of size \(\Omega(M_0^{1/4})\). Distinct selected pairs here are automatically distinct original words by the disjoint supports. This proves a disjoint-coordinate lower bound on the actual empty shell at a typical predetermined scale. It does not imply the same bound on this disjoint-coordinate layout at \(t=1\) or on a specially selected exceptional scale.

## Which physical parity totals are forced

On any sign-closed nonzero grade \(E\) with a sign-invariant physical pin \(D\),
\[
       2\,|E\cap D\cap \{\sigma\in I\}|
         =|E\cap D|-|E\cap D\cap P|.
\]
Every foreign opposite pair contributes one member to \(I\); neither member of a native pair contributes. In particular the unweighted marked answer on a genuinely empty shell is simply half its ambient count. A suffix-state lower bound is compatible with this easy aggregate identity; using the identity to decide an unknown shell would require the missing native count. When \(D\) is also invariant under the signed quarter-turn \(J^{n/2}\) on the cyclotomic lattice, every nonzero native word in \(D\) has four distinct words in its quarter-turn orbit. Their contribution to \(|E\cap D\cap P|\) is divisible by four. Therefore *even on occupied native shells*, the parity of the fixed-semicircle count is just the parity of \(|E\cap D|/2\) on all such pins. An isolated antipodal pair on a non-quarter-turn-invariant pin can instead change that bit. Literal coefficient parity is sign-invariant; quarter-turn invariance must be checked for the particular pin.

## Canonical disjoint-coordinate inverse with an acquired short dual reading

Fix the canonical \(\sigma\) and disjoint sets of \(m_L,m_R\) coefficient sites. For an integer \(1\le k\le\min(m_L,m_R)\) let each half run through *all* words of exactly \(k\) nonzero digits, independently signed \(\pm1\), on its sites. Every resulting root has exact grade \(2k\); every half has grade \(k\). In particular this is a chart on the actual empty root shell on any input with \(2k<\mu\). Neither a chosen support nor a minimum is an input. For a price parameter \(R\ge1\) there is the following deterministic alternative:
* The actual half-circle matrix on this disjoint-coordinate cut has rank greater than \(R\) over every field.
* One can find a half \(S\), of size \(m_S\), and an integer \(1\le h\le O((R+1)^2)\) for which \(2h\not\equiv0\bmod p\) and
\[
      \sum_{i\in S}\operatorname{dist}(2h\omega^i/p,\mathbb Z)^2
            \ \le\ O\!\left(\frac{m_S}{k}\log(2+R)\right) .
\]
* The prime has numerical size \(O((R+1)^2)\), allowing direct native-residue transfer with this state overhead.

These alternatives can overlap. If \(p\) exceeds the last bound, scan all the specified integers \(h\) and both halves and test their rational squared norms. When no qualifying row exists, the first conclusion is certified. The scan uses \(O((R+1)^2(m_L+m_R))\) modular entries and polynomial bit arithmetic. It uses no sampled gauge.

For the proof put \(r=\lfloor R\rfloor+1\). Divide the arc \([0,1/4)\) on the normalized circle into \(2r\) half-open slots of equal width \(1/(8r)\). If every slot contains a left label and also a *negative* right label, select right labels from odd slots and left labels from even slots. Strict comparison between their ordered positions gives a unit triangular matrix of order \(r\) on the original half-circle. Otherwise some slot is empty under the uniform distribution of one color. For its midpoint \(c\) every supported \(u\) is at distance at least \(\delta=1/(16r)\), in the periodic distance, from \(c\). Take \(H=\lceil 1/\delta^2\rceil\), and handle \(p\le2H\) directly. The nonnegative Fejér kernel
\[
  K_H(u-c)=\frac{1}{H}\left| \sum_{j=0}^{H-1}e^{2\pi i j(u-c)}\right|^2
\]
is at most \(1/(4H\delta^2)\le1/4\) on the whole color, by the geometric series and \(|\sin(\pi x)|\ge2\operatorname{dist}(x,\mathbb Z)\). Its frequency-zero coefficient is one, and its Fourier coefficients have sum of absolute values \(H\). Consequently the color distribution has at least one nonzero frequency \(1\le h<H\) with characteristic function of modulus at least \(3/(4H)\). Negating the right labels does not change that modulus.

Write \(d_i=\operatorname{dist}(2h\omega^i/p,\mathbb Z)\). The characteristic function of uniform signed \(k\)-site words is the average, over the \(\binom{m_S}{k}\) supports, of \(\prod_{i\text{ in support}}\cos(2\pi h\omega^i/p)\). Taking absolute values termwise and using the elementary symmetric-mean inequality bounds its modulus by
\[
   \left(m_S^{-1}\sum_{i\in S}|\cos(2\pi h\omega^i/p)|\right)^k
       \le \exp\!\left(-\frac{2k}{m_S}\sum_{i\in S}d_i^2\right).
\]
For the symmetric-mean inequality, averaging any two of a nonnegative population at fixed sum only increases its degree-\(k\) elementary symmetric function (the change is a nonnegative multiple of the increase in their product). Iteratively equalizing proves the stated bound. The last inequality follows from \(1-\cos(\pi d_i)=2\sin^2(\pi d_i/2)\ge 2d_i^2\). Comparison with \(3/(4H)\) gives the explicit scan threshold \(m_S\log(4H/3)/(2k)\). It can be rounded up using an integral bit-length bound. On dense native instances one may take \(k\) proportional to both \(n\) and each half size, so the required squared norm is only \(O(\log(2+R))\).

If every slice of a predetermined reply partition of size \(U\) has rank at most \(R\), the unmarked rank is at most \(UR\) by summation. Apply the same alternative with \(UR\). A failed scan certifies a large inhabited continuation slice without naming that slice. For the special case of a single fixed sign support, omit the support average; its bound uses only the coordinates on that support. Under a specified compatible sign-parity pin of rank \(b\), expand its indicator into its \(2^b\) Walsh characters and divide by the pin probability. Some modulus-\(3/(4H2^b)\) product of cosines and sines must survive when that pinned characteristic function exceeds \(3/(4H)\). A sine means a half-integer shift in \(2h\omega^i/p\). Doubling the argument removes all such shifts at once. This yields an acquired dual with multiplier \(4h\) and square norm \(O(b+\log(2+R))\) on the chosen support, or a high-rank pinned cut. For \(p>2H\) a nonzero \(h<H\) also has \(4h\not\equiv0\bmod p\).

The acquired vector \(v_i=\operatorname{center}_p(2h\omega^i)/p\) has a direct arithmetic use. On the named opposite-label problem \(\sigma(y)=z\) for \(y\) supported on its half and \(q(y)\le E\), the exact integer carry
\[
                 v\cdot y-\operatorname{center}_p(2hz)/p
\]
has absolute value at most \(\sqrt{E\,q(v)}+1/2\). Hence all integer right-hand sides on the true lifted equation can be named at that cost. The integral kernel of this equation is native on this block. On even-index or odd-index conductor blocks the vector is, after the monomial reindexing, a nonintegral dual of the actual lower split-prime ideal. Pricing the nontrivial affine integer fibers, or finding the still unnamed shared label in a general two-sided join, requires more information. The inverse does not establish an all-input upper bound on the cycle search.

Absence of the short row can also produce the actual large continuation witness at a priced cost. In the scan use the slightly larger norm cutoff \(m_S\log(4H)/(2k)\), or its rounded-up version. If no row qualifies, both color characteristic functions then have modulus at most \(1/(4H)\) on \(1\le h<H\). At *each* predeclared slot its centered Fejér kernel has expectation at least \(3/4\) on each color, by its Fourier expansion. Its value outside the slot is at most \(1/4\) and everywhere at most \(H\), so the actual uniform signed-word mass in that slot is at least \(1/(2H)\). Sample \(O(H\log((R+1)/\xi))\) independent physical words from each side to fill all slots with probability at least \(1-\xi\), using the same samples for every slot. Sampling is a uniform support and \(k\) independent signs. The displayed staircase can be checked from the acquired words and exact residues. For a prescribed linear sign pin on a fixed support, the same argument uses the strengthened pinned cutoff and uniform signs in the affine solution space. To locate an individual high-rank reply among \(U\) decidable replies, first acquire the staircase at parameter \(UR\), evaluate the grades and replies of all its \(O((UR+1)^2)\) displayed pairs, and compute the slice ranks over the required field. At least one slice has rank greater than \(R\) by the rank sum inequality. These are explicit foreign records on an empty native shell, not named minimum data.

## A canonical polynomial lower bound on disjoint conductor coordinates

Take \(m=n/2\) and the disjoint original even and odd coefficient positions. On almost all the dense split primes above, every nonintegral vector of the coefficient dual of the degree-\(m\) native ideal \(P_0\) at \(\omega^2\) has squared norm greater than \(c_0\log m\) for an absolute \(c_0>0\). This version of the dual estimate uses a different coefficient distribution to account for the smaller conductor.

Indeed, draw independent degree-\(m\) integer coefficients with probabilities \(2/3,1/6,1/6\) at \(0,1,-1\). Averaged over the specified split primes, \(p\,\Pr(f\in P_0)\) is at most polynomial in \(n\). For a nonzero \(f\) only \(O(\log n)\) primes in the interval can divide its norm, by \( |N(f)|\le m^{m/2}\); the prime count is \(\gg 2^{n/4}/\mathrm{poly}(n)\). The contribution of \(f=0\) is at most \(2^{m/2+1}(2/3)^m=o(1)\). Conjugate choices of \(\omega^2\) have the same coefficient-law probability. Restrict also to the \(1-o(1)\) portion with \(\mu>n/64\). The lower ideal, embedded on the even sites, and its isometric conjugate have minimum at least \(\mu\).

Write \(y\) for a nonintegral representative of a dual character. Multiplying by a ring word \(z\) gives another character with kernel in the variable \(z\) equal to the conjugate degree-\(m\) native prime: the coefficient dual is the inverse conjugate ideal, and its quotient by the integer ring is a simple module of order \(p\). For \(u=\lfloor\sqrt m\rfloor\), all \(2^u\binom m u\) signed weight-\(u\) choices of \(z\) give distinct characters, since differences have grade at most \(4u<\mu\). Their average physical square norm \(q(zy)=u q(y)\) after averaging in the signs, by orthogonality and the isometry of coefficient rotations. At least half have \(q(zy)\le2u q(y)\). For the specified ternary law the Fourier coefficient at a representative \(v\) is the product of \((2+\cos(2\pi v_i))/3\). These terms are positive and their product is at least \(\exp(-2\pi^2 q(v))\), using \(\log(1-x)\ge-3x\) for \(0\le x\le 2/3\). Character orthogonality therefore gives
\[
 p\,\Pr(f\in P_0)\ \ge\
         2^{u-1}\binom m u \exp(-4\pi^2 u q(y)).
\]
For \(q(y)\le c_0\log m\) with \(c_0=1/(32\pi^2)\), the lower bound is \(\exp(\Omega(\sqrt m\,\log m))\). Markov's inequality against the preceding polynomial upper mean proves the assertion. [Full-degree dual argument and prime count](PROFILE_REALIZABILITY.md#how-many-integral-profiles-survive)

Now choose \(k=\lfloor m/128\rfloor\). The original exact shell \(2k\) is empty for these inputs, and each side uses its own exact half grade. The vectors with entries \(\operatorname{center}_p(2h\omega^i)/p\) on either whole half represent nontrivial characters of \(P_0\) whenever \(p\nmid 2h\); on the odd half the multiplier has the additional nonzero factor \(\omega\). For \(R=\lfloor n^{c}\rfloor\) with a sufficiently small absolute \(c>0\), the strengthened Fejér scan bound \(m\log(4H)/(2k)\) is below \(c_0\log m\). No scanned short dual can exist. The canonical disjoint-half comparator consequently has rank greater than \(R\) on almost every such input, with explicit staircase sampling as above. This elementary canonical lower bound grows polynomially. The exponential bounds established above apply on the overlapping layout with the canonical row, or to the disjoint layout with typical supplied multipliers.
