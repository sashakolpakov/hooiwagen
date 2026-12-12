# Recovering two conductor components at different sites

In degree 64 at \(p=70657\), an input-derived bank and the original native equation sufficed to recover all 2,688 shortest vectors in 21 signed rotation orbits. The two components can use disjoint evaluation sites, including when the bank supplies neither of the complete physical components. The finite search priced each mixed split through squared length five before consulting an independent enumeration of the original lattice. [Replay](../code/experiments/independent_native_half_sites.py)

## Recovering one bounded component

Let \(S=\mathbb Z[Y]/(Y^m+1)\) have dyadic degree \(m\), and let \(q\) be squared coefficient length. Suppose \(z\in S\) has \(q(z)\le E\), for a positive integral \(E\). Select one proposed value \(v_j\) at each of \(h\) distinct split sites \(t_j\) of the same odd prime \(p\). Form the rank-two \(S\)-module
\[
 \Lambda=\{(s,w)\in S^2:w(t_j)=v_j s(t_j)\pmod p\text{ for each }j\}
\]
with positive integral metric \(E q(s)+q(w)\). Its covolume is \(E^{m/2}p^h\) by the Chinese remainder theorem. Use the least \(h\) such that
\[
                         p^{2h}>(4E)^m .
\]
When all the proposed values are correct, the \(m\) rotations of \((1,z)\) have squared lengths at most \(2E\). Their span is an \(F=\mathbb Q(Y)\)-line, and its integral sublattice has covolume at most \((2E)^{m/2}\) by Hadamard. The least normalized determinant of \(\Lambda\) is at most \(\sqrt{2E}\). Its first canonical filtration term is proper since the full covolume exceeds \((2E)^m\). It is stable under the isometry \(Y\); its rational span is therefore an \(F\)-line. Were it independent of \((1,z)\), its sum with the signal rotation lattice would be full-rank, of covolume at most \((2E)^m\), contradicting the same strict inequality. Read \(z\) by setting the first coordinate to one. Discard failed branches and verify integrality, the selected residues and the cap. Amplification pays for all tested branches of the bounded-error fixed-rank filtration algorithm. Energy zero gives the single word zero. [Canonical filtration](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L390)

One can also use the affine list decoder with any fixed rational \(\gamma>1\). The scalar correction ideal for these \(h\) readings has minimum normalized determinant \(p^{h/m}\) because the scalar rotation acts irreducibly. When \(p^{h/m}>\gamma\sqrt E\), the list contains every admissible word at that cap. Its length is bounded solely in terms of \(\gamma\). Smaller \(\gamma\) may trade fewer sites for more output and a higher algorithmic constant. The replay uses the displayed rank-two cutoffs throughout. [Published list guarantee](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L414)

## Transferring the original reading

Write \(f=a(Y)+Xb(Y)\), \(Y=X^2\), and suppose \(f(\omega)=c\bmod p\), where \(c\) is known. Write \(t_0=\omega^2\). If one trial recovers \(a\), it supplies the exact value \(b(t_0)=(c-a(t_0))/\omega\) needed by that candidate. If it recovers \(b\) first, use \(a(t_0)=c-\omega b(t_0)\). For proposed caps \(E_1,E_2>0\), the first component needs \(h_1\) successful readings at arbitrary sites, and the second needs \(h_2-1\) at sites other than \(t_0\). Both orders can be tried. A correct first word supplies the missing reading of its actual partner. Every candidate pair is tested in the original lattice with its original energy.

For site-list sizes bounded by \(L\), the first step uses at most \(\binom m{h_1}L^{h_1}\) branches, each followed by at most \(\binom{m-1}{h_2-1}L^{h_2-1}\) second-step branches. This charges wrong sites, donors and returned words. No common site, common rotation or common donor is required. Constant lists from affine decoding multiply this bound by constants. If a component is zero, test it directly and transfer its reading. One can try all energy splits through any polynomial cap. At \(p\ge2^{\kappa n}\), \(m=n/2\), each \(h_i=O_\kappa(\log(2E_i))\), so the conditional total is quasipolynomial for polynomial energy, quasipolynomial list size and quasipolynomial supplier cost.

The same transfer works across several levels at once. For \(d\mid n\) dyadic, put \(Y=X^d\), \(m=n/d\), and \(f=\sum_{i<d}X^i a_i(Y)\). If \(p^{1/m}>2\sqrt B\), a single correct value at any one lower site determines a component through energy \(B\) by the preceding rank-two procedure. Recover any \(d-1\) components separately, and use the native equation to price the last one at \(\omega^d\). Try every choice of last component and all \((mL)^{d-1}\) combinations for the other components. The first \(d-1\) correct values may come from different places and different suppliers. For large native \(p\) and polynomial \(B\), taking the smallest power of two \(d>n\log(2\sqrt B)/\log p\) works and gives \(d=O_\kappa(\log(2B))\). For any remaining bounded cases the explicit divisor and inequality determine whether the rule applies. This reduces coverage to one successful value per component except one. No argument here guarantees these successes on a general input.

Several known parent readings can pay for several missing components. Suppose $f$ has named values at $r, r\eta,\ldots,r\eta^{s-1}$, with $r^d=t$ and $\eta$ of order $d$. Once all but $k\le s$ components are known, subtract their contributions and use the first $k$ readings. The coefficient matrix on the remaining indices $i$ has columns $r^i(1,\eta^i,\ldots,(\eta^i)^{k-1})$. Its Vandermonde determinant is nonzero for every set of $k$ distinct indices, including for composite $d$. This supplies the value of each remaining component at $t$. Under the same single-site radius, all $k$ words are then determined. One must pay for any additional parent readings beyond the original native equation.

## Degree-64 search and verification

Use the previously specified energy-six native sources. Each contributes an even component of squared length four. The first bank contains the 129 such components. The second adds both signed sums of two components among the first 16, retaining sums of energy at least four. It has 369 templates. Prefix 16 was fixed by the earlier common-site search. The particular prime and the donor construction were explored on this instance. [Donor construction](NONLITERAL_HALF_READINGS.md)

The cutoffs \(h(E)\) for \(E=1,2,3,4,5\) are \(2,3,4,4,5\). For each bank the replay generates the 617,152 nonzero halfwords through energy four, computes a bit mask of successful sites independently on each halfword, and joins them in both orders using the original prime equation. The counts by half energy are 64, 1,984, 39,680 and 575,424. This executes the full covered mixed search through grade five, including all unsuccessful lower energy splits. The finite code uses the physical catalog to evaluate the union of the branches exactly. Its catalog size at growing energy can exceed quasipolynomial.

| Templates | Actual native joins across both orders | Distinct verified words | Signed orbits | Orbits with completely disjoint site choices |
|---:|---:|---:|---:|---:|
| 129 | 2,816 | 1,536 | 12 | 11 |
| 369 | 5,376 | 2,688 | 21 | 21 |

Every output has squared length five. On the 369-template bank all 2,688 distinct words pass the stronger disjoint-site test. It excludes \(t_0\) from the first lane and checks the union size of the two nonnative masks in addition to their individual sizes, which is sufficient to assign the requested numbers of disjoint sites. An unrestricted shell enumeration after both searches covers the pure splits as well and verifies that there are exactly 21 orbits, all found. The earlier five-common-site rule on the same bank recovered four orbits. Ordinary full-basis LLL also attains a minimum on this particular input. The new result identifies how the two halves can supply targets for one another and measures its coverage on the complete shell.

## A fixed rule on three additional primes

Before running the transfer test, fix the first three primes greater than 71,000 congruent to one modulo 128. Use their least positive root of order 128, the same energy-six anchor construction, the same signed sums on prefix 16, and the same mixed cap of five. The number of source rows follows from each input. Each run charges 575,424 anchor candidates and 617,152 nonzero halfwords, then compares its verified words with an independent count in the original lattice.

| Prime | Root | Anchors | Templates | Native joins | Minimum squared length | Shortest words recovered | Signed orbits recovered |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 71,809 | 357 | 125 | 365 | 5,376 | 4 | 128 / 128 | 1 / 1 |
| 72,577 | 53 | 139 | 379 | 5,632 | 5 | 2,816 / 3,200 | 22 / 25 |
| 75,521 | 1,158 | 111 | 350 | 6,400 | 4 | 128 / 128 | 1 / 1 |

The stricter disjoint-site check gave the same recovered counts on all three. The middle input verifies that this fixed selector can miss shortest-vector orbits. It still found a shortest word on each tested prime. The experiments give no asymptotic lower bound on the number of correct component readings. [Three-prime replay](../code/experiments/independent_half_prime_transfer.py)

Several extensions use relations between components. One recovers a short field-valued row from local projective data. Another obtains affine right-hand sides from determinants of longer native vectors. A third uses integral multipliers and the energy of a shortest vector to force a zero reading on a fixed original section. [Projective row recovery](COUPLED_NATIVE_ROW_LIFTS.md) · [Determinant targets](NATIVE_EXTERIOR_DONORS.md) · [Multiplier cut](NATIVE_ANNIHILATOR_FOLD.md) · [Limits of fixed reading catalogues](NATIVE_CROSS_ROW_TARGETS.md)
