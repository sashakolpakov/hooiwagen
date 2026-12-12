# Four canonical split-prime ideals with full-conductor shortest profiles

For each row let \(K=\mathbf Q(\zeta_{2n})\), \(P=(p,\zeta_{2n}-a)\), and \(U=P/\bar P\) with the ordinary coefficient norm. The complete first shell is one orbit of \(2n\) root multiples. Every shortest word \(x\) satisfies \(\mathbf Q(x\bar x)=K^+\). The last column gives one \(x=\sum_{j\in S}\zeta_{2n}^j\).

| \(n\) | \(p\) | \(a\) | Squared minimum | \(S\) |
|---:|---:|---:|---:|---|
| 512 | 285697 | 12151 | 3 | \(0,8,689\) |
| 512 | 134275073 | 119534847 | 4 | \(0,34,71,262\) |
| 1024 | 1054721 | 93996 | 3 | \(0,17,192\) |
| 1024 | 1073750017 | 180790047 | 4 | \(0,3,1400,1468\) |

Primality and \(a^n=-1\bmod p\) are verified by exact integer arithmetic. Thus \(a\) has order \(2n\), \(P\ne\bar P\), \(U\bar U=R\), and \(U\cap R=P\). For the displayed grade \(B\), \(p^{4B}<2^n\). A nonintegral element of \(U\) has reduced denominator \(\bar P\). The denominator-energy theorem then forces \(q(x)>B\). It remains to enumerate the integer words only. This use of the denominator bound and of a single split-prime sparse enumeration is inherited. [Denominator-energy bound](../../SHARP_DENOMINATOR_ENERGY_GAP.md) · [Single-prime minimum algorithm](GROWING_MINIMA_ON_SINGLE_UNITARY_PRIME_TWISTS.md)

No word of energy one or two vanishes at \(a\), by distinctness of the signed roots and the requirement of distinct underlying sites. A word consisting of a single coefficient \(\pm2\) cannot vanish either. Every remaining word through grade four is a sum of three or four signed roots with distinct underlying sites. Rotate one term to \(1\), sort the remaining exponents in \([1,2n-1]\), choose all but the last exponent, then look up the negative partial sum in the table of signed roots modulo \(p\). Check order and distinct underlying sites. Each orbit of a nonzero word of weight \(k\) has exactly \(k\) normalized representatives, because each term can be chosen and no nonidentity field scalar fixes a nonzero word. In each row the only first orbit is the one displayed.

For each retained word, form \(\sum_{j,k\in S}\zeta^{j-k}\) with the sign change at \(n\). An odd-index coefficient is nonzero. The involution \(\zeta\mapsto-\zeta\) therefore changes \(x\bar x\). Its restriction to \(K^+\) fixes the unique maximal proper subfield of this cyclic dyadic real field, proving the claimed degree. The exact replay uses only the Python standard library. [Complete-shell replay](../../../code/research-audits/dyadic-single-row/check_full_conductor_prime_shells.py)

A norm-one isometry between two canonical presentations preserves these profiles. Thus a search restricted to models having any shortest word equal to a root multiple of a lower CM-field element misses the four examples, even though their complete optima are affordable. The class count gives an asymptotic prevalence result at a different minimum scale. The computations here establish four finite instances. They leave open a source-only method that covers arbitrary high-minimum classes. [Class count](../../IDEAL_CLASS_MINIMUM.md#distance-from-every-proper-cm-subfield) · [Class-based model search](DECODING_GALOIS_SWITCHES_FROM_THE_INPUT_CLASS.md)
