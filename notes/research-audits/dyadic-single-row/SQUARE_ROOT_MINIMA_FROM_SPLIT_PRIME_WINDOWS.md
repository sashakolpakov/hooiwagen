# Exact shortest vectors at the square-root scale on canonical unitary ideals

For every sufficiently large dyadic \(n\) one can deterministically construct a fractional ideal \(I\) of \(R_n=\mathbb Z[\zeta_{2n}]\) with \(I\bar I=R_n\), trivial ordinary ideal-class stabilizer, and squared coefficient minimum \(\Theta(\sqrt n)\). A deterministic polynomial-time algorithm returns its entire shortest shell. A bottom field of degree \(b=O(\log^2 n)\) gives a deterministic \(2^{O(\log^2 n)}\operatorname{poly}(\beta)\) solver. Sampling a nearly uniform unitary bottom class gives \(\mu(I)=\Theta(\sqrt n\log n)\) with high probability at \(b=\Theta(\log^2 n)\). Here \(\beta\) is the written bit size; the squared determinant scale of each canonical unitary lattice is one.

The two consecutive-window tests below come from the earlier Vandermonde theorem for switched checks. Selecting a prime in a specified interval fixes the grade scale. An odd number of positive checks and a bound on their total support exclude every proper subfield class, including after insertion of a nontrivial bottom ideal. The recognition step transports the physical answer back to the original marked Gram. [Earlier consecutive-window theorem](../../VANDERMONDE_SWITCH_SHELLS.md) · [Recognition of orthogonal packets](UNITARY_PRIME_TWISTS_OF_ORTHOGONAL_PACKETS.md)

## Prime and ideal

Fix a sufficiently large dyadic constant \(m\). Choose dyadic \(m\le b\le C\log^2 n\), write \(h=n/b\), and use the standard tower of degrees \(m\mid b\mid n\). Find a prime \(p\equiv1\bmod 2n\) in
\[
             X/2<p\le X,\qquad X=(h/(64m^4))^{m/8}.
\]
There is an absolute \(A\) such that for sufficiently large dyadic \(n\) every such dyadic interval with \(X\ge(2n)^A\) contains a split prime. Apply Thorner–Zaman's Theorem 1.4 to the cyclotomic extension of \(\mathbb Q\) using the full abelian Galois group. The fixed field has discriminant and degree one and maximum conductor at most \(2n\). All primitive real characters involved have conductor dividing eight; their finitely many \(L\)-functions have no zeros in an interval just below one. Thus there is no varying exceptional zero. Choose \(A\) so both relative errors at \(X/2,X\) are below \(1/10\) and subtract the counts. Choose \(m/8>A+1\). Scanning the interval, testing primality and finding a root \(\omega\) of order \(2n\) have deterministic polynomial cost in \(n\), with absolute exponents that may be large. [Thorner–Zaman, Theorem 1.4 and equation (1-11)](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-p.pdf#page=6)

Take a fractional ideal \(M\) in degree \(b\). In degree \(m\) let \(D\) be the product of the primes at the reciprocal roots \(\omega^{n/m},\omega^{-n/m}\). At higher degrees write \(D\) for its extension. Set \(\nu=\mu(M)\), \(E=\mu(DM)\), measured in degree \(b\). The ideals \(D,D^{-1}\) in degree \(m\) contain nonzero elements of respective houses at most \(m p^{2/m},m p^{-2/m}\). Indeed their squared determinant scales are \(p^{4/m},p^{-4/m}\); Minkowski bounds the squared minimum by \(m\) times this scale and house is at most \(\sqrt m\) times coefficient length. Multiplication then gives
\[
      m^{-2}p^{4/m}\nu\le E\le m^2p^{4/m}\nu,\qquad
      \mu(D^{-1}M)\ge m^{-2}p^{-4/m}\nu .                         \tag{1}
\]
These bounds hold for every positive invariant weight on \(M\). In particular \(E=\Theta_m(\nu\sqrt h)\).

Pair the \(2b/m\) degree-\(b\) sites over \(D\) with their reciprocals. Write each pair as \(\omega^{h u},\omega^{-h u}\) using a fixed representative convention modulo \(2b\). Use the actual integers \(u,-u\) to label the two fibers of upper roots \(\omega^{\pm u}\theta^i\), where \(\theta=\omega^{2b}\) has order \(h\). Inversion switches the fiber and changes \(i\) to \(-i\).

Put \(l=\lceil m^2p^{4/m}\rceil\). In every fiber take all the upper prime ideals at indices \(1,\ldots,l\); in one designated fiber also take the one at \(l+1\). Let \(S\) be their product. Then \(l+1<h/4\) for large \(n\); \(S,\bar S\) are coprime and the number \(t=(2b/m)l+1\) of sites is odd. Set
\[
                        I=(S/\bar S)\,M R_n .
\]
This preserves canonical unitarity whenever \(M\bar M=R_b\).

## The physical first shell

We have \((DM)R_n\subset I\subset(D^{-1}M)R_n\). In the relative power basis write \(x=\sum_{j<h}\zeta_{2n}^j x_j\). Its grade is the sum of the bottom grades. By (1), a word through \(E\) has at most \(m^4p^{8/m}\le h/64\) nonzero blocks.

Put \(y=px\in M R_n\). Modulo \(p M R_n\) it can be nonzero only at upper pole sites. Fix any bottom prime \(\mathfrak q\mid p\); choose a basis of the one-dimensional residue space \(M/\mathfrak q M\). Along its fiber the evaluations in this common basis are
\[
              \sum_{j<h} (\omega^{u})^j\,y_j(\mathfrak q)\,(\theta^j)^i .
\]
Use the corresponding negative representative on reciprocal fibers. The \(\theta^j\) are distinct. On each pole-bearing fiber there are at least \(h/2\) consecutive nonpole positions. A geometric sum with \(k\) nonzero coefficients cannot vanish at \(k\) consecutive positions: the square Vandermonde system is invertible. Thus \(y\) vanishes on every fiber modulo \(p M R_n\), including fibers without poles. This gives \(x\in M R_n\). The residue-space argument permits \(M\) to have a denominator at \(p\).

Every remaining nonzero block costs at least \(\nu\); there are at most \(E/\nu\le l\). On every fiber above \(D\), \(x\) vanishes relative to \(M\) on the \(l\) consecutive positive checks. The same calculation gives \(x_j\in\mathfrak q M\) at all bottom primes \(\mathfrak q\mid D\). Thus every \(x_j\in DM\). The reverse inclusion follows from the ideal containment. In particular
\[
           \mu(I)=E,\qquad
           \operatorname{Min}(I)=
               \bigcup_{j=0}^{h-1}\zeta_{2n}^j\,\operatorname{Min}(DM).   \tag{2}
\]
One ordinary bottom SVP and closest representatives in the \(3^b\) classes modulo \(3DM\) give the whole bottom shell. Distinct shortest words cannot occupy the same class. Deterministic single-exponential SVP and CVP give total cost \(2^{O(b)}\operatorname{poly}(n,\beta)\), including all empty or unhelpful classes and reconstruction of the original vectors. [Micciancio–Voulgaris](https://doi.org/10.1137/100811970)

## Ordinary class stabilizer

Let \(v=\operatorname{div}(S/\bar S)\). The split primes above \(p\) carry the regular action of the abelian Galois 2-group \(G\). Every nonidentity \(\sigma\) moves \(v\), since its positive support has odd cardinality and every orbit of \(\sigma\) on those primes has even length.

Choose a generator \(\gamma\) of the relative Galois group of order \(h\). If \(\sigma\ne1\) fixed the class of \(I\), the divisor \((1-\gamma)(1-\sigma)v\) would be principal, as the \(\gamma\) difference removes the extended \(M R_n\). This divisor is nonzero: \((1-\sigma)v\ne0\) has support at most \(4t<h\), whereas a nonzero \(\gamma\)-invariant divisor at this split prime has support at least \(h\). Here \(t=O_m(b\sqrt h)\) and \(b=O(\log^2 n)\).

The resulting ideal is unitary and its reduced denominator has norm at most \(p^{4t}\). If principal it has a generator of absolute square one by the dyadic real-unit square theorem. Its coefficient grade is one. Since \(4t\log_2 p=o(n)\), the sharp denominator-energy inequality forces that generator integral, hence a unit. This contradicts the nonzero divisor. Thus even the ordinary class cannot come from any proper subfield. [Normalization by a real unit](../../DYADIC_WITTPIC_CLASS_STATES.md) · [Sharp denominator-energy bound](../../SHARP_DENOMINATOR_ENERGY_GAP.md)

## Recognizing the data and obtaining growing minima

In a unary marked Gram use the orbit of any nonzero rational vector as a rational field chart and solve for the transported trace weight \(\alpha\). Generate \(S\) from the degree choices, prime, root and designated site. These can be fixed by the construction, or scanned in polynomial work under the bounds above, with one deterministic convention for the lower pair labels. For each trial form \(B=(\bar S/S)I\). For \(\sigma(\zeta)=\zeta^{1+2b}\), test prescribed generation of \(B/\sigma B\) with target \(\sigma\alpha/\alpha\). For each root multiple \(\lambda\) of a returned generator check
\[
 V=\ker(\lambda\sigma-1),\quad M'=B\cap V,\quad
 \dim_{\mathbb Q}V=b,\quad B=\mathop{\perp}_{j<h}\zeta^j M'.
\]
All tests, including checking the physical Gram, are polynomial. An actual extension in transported coordinates \(B=cMR_n\) supplies \(\lambda=c/\sigma c\) and therefore passes. On every passing branch \(V=cK_b\) with invariant bottom metric. Form \(DM'\) in that subspace. The ideal and metric calculations proving (1) and (2) apply with \(M'\) in the aligned chart. Thus every passing branch solves the original input. Exhausting this bank on another input leaves its minimum undecided. [Generator and packet tests](UNITARY_PRIME_TWISTS_OF_ORTHOGONAL_PACKETS.md#direct-recognition-and-complete-readout)

At \(b=m,\ M=R_m\) we get the deterministically constructed polynomial-time family with \(\mu(I)=\Theta(\sqrt n)\). For dyadic \(b=\Theta(\log^2 n)\) a nearly uniform canonical unitary \(M\) satisfies \(\nu=\Theta(b)\) with probability \(1-e^{-\Omega(b)}\) by the unitary class minimum estimate and Minkowski. The exact solver works on every draw. At \(b=\Theta(\log^2 n/\log\log n)\), deterministic enumeration of the bottom classes within the same strict quasipolynomial budget gives \(\Omega(\sqrt n\log n/\sqrt{\log\log n})\). Full-input acquisition of such a verified system of checks remains open. [Unitary class minima](../../IDEAL_CLASS_MINIMUM.md) · [Bottom class sampler](SPLIT_PRIME_UNITARY_CLASS_SAMPLER.md) · [Deterministic generation](UNITARY_PRIME_TWISTS_OF_ORTHOGONAL_PACKETS.md)

## An exact check in degree 4096

For one finite instance take \(n=4096,\ b=m=64,\ p=114689,\ \omega=80720,\ \omega^{64}=13298\bmod p,\ M=R_m\). Use the measured window \(l=E\) in place of the asymptotic upper bound. The existing bottom meet-in-the-middle enumeration, rerun through grade six, gives \(E=6\) and 384 shortest words. One is \(f(Y)=1+Y-Y^7-Y^{19}+Y^{25}+Y^{26}\). For \(u=\pm1\) select indices \(1,\ldots,6\), then select index seven on the \(+1\) side. These 13 sites are disjoint from their reciprocals, and \(f(\zeta^{64})\) vanishes at all 13. The integer inequality \(6^{64}p^4<32^{64}\) proves fewer than 32 fractional blocks can be occupied, by the \(p^{-4/m}\) bound for a nonzero element of \(D^{-1}\). Each fiber has 32 consecutive nonpoles. This verifies both window tests and gives exactly \(64\cdot384=24576\) shortest words of physical grade six. As \(M=R_m\), a class-fixing \(\sigma\ne1\) would directly yield a nontrivial unitary principal quotient of denominator norm at most \(p^{26}\). The exact comparison \(p^{104}<2^{4096}\) excludes its norm-one generator. [Bottom shell enumerator](../../../code/experiments/vandermonde_switch_shell.py) · [Further improvement using preimages on pole sites](SUPER_SQUARE_ROOT_MINIMA_ON_SPLIT_PRIME_WINDOWS.md)
