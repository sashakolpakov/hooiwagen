# A single conjugate quotient recovers both sides of a hidden tower defect

Alexander Kolpakov

Let \(n\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), \(R=O_K\), and \(d=2-\zeta_{2n}\). Suppose a written unary marked lattice admits a hidden tower \(L\) with \(dL\subset I\subset\bar d^{-1}L\). The theorem below finds the actual correction needed for the tower solver, even when each prime of \(2^n+1\) occurs on both sides of the defect. The algorithm uses the Gram and mark, with no supplied phase, bottom ideal, or prime allocation. Its cost is bounded-error quantum \(2^{O(\log^2(2n))}\operatorname{poly}(\beta)\) for input bit length \(\beta\). It returns the exact original minimum and all its ties on this family. The interpolation addresses the unresolved common factor in the signed Gram calculation. [Visible signed defects and the tower promise](VISIBLE_SIGNED_DEFECTS_IN_A_HIDDEN_TOWER.md) · [Earlier two-Frobenius interpolation](FROBENIUS_INTERPOLATION_FOR_NORM_ONE_PHASES.md) · [Laurent interpolation for odd allocation intervals](LAURENT_DECODING_OF_TWO_ARM_PROFILES.md)

## Input and the one quotient

Construct a field chart \((I,\alpha)\) from the mark as in the preceding work. The physical form is \(q(x)=\operatorname{Tr}_{K/\mathbb Q}(\alpha x\bar x)/n\). Try each standard proper bottom field \(E=\mathbb Q(\zeta^{n/b})\) of degree \(b\le C\log^2(2n)\), for fixed \(C\), and its known multiplier \(F=\prod_{j=2b,4b,\ldots,n}(3+\zeta^{n/j})\), where \(\zeta=\zeta_{2n}\). The promise for a correct trial is
\[
 D=F^{-1}I=(c)J\,A_1/\bar C_1,\qquad J=J_0R,\qquad
 \alpha c\bar c\in E^+,\qquad A_1\mid(d),\quad C_1\mid(d),             \tag{1}
\]
with \(c\ne0\), a fractional \(O_E\)-ideal \(J_0\), and integral \(A_1,C_1\). This is precisely the two-sided inclusion above with \(L=cFJ\) and the inherited positive base weight. Write \(\tau(\zeta)=-\zeta\), \(\sigma(\zeta)=\zeta^3\), and
\[
       A=D/\tau D,\qquad h=\tau(\alpha)/\alpha,\qquad a=c/\tau c.
\]
Only \(a\) is unknown. We have \(NA=1\), \(a\bar a=h\), \(a\,\tau a=1\), and \(\operatorname{GM}h=1\), with \(\operatorname{GM}\) the geometric mean over all embeddings. Since \(\tau\) fixes \(E\),
\[
                    (a)/A=\frac{\bar C_1\,\tau A_1}{A_1\,\tau\bar C_1}.       \tag{2}
\]

Put \(M=(2^n+1)^{1/n}\). For each \(p\mid 2^n+1\) let \(P=(p,d)\) and \(e=v_p(2^n+1)\). Reduction gives \(R/(d)=\mathbb Z/(2^n+1)\) and \(\operatorname{ord}_p(2)=2n\), so \(p\) splits completely. The four places \(P,\tau P,\bar P,\tau\bar P\) are distinct. Their root images are \(2,-2,1/2,-1/2\) in some order, and a collision would force \(p=2,3,\) or \(5\), excluded at \(n\ge4\). In this order the excess valuations \(v((a)/A)\) are
\[
                       -u,\ +u,\ +v,\ -v,\qquad 0\le u,v\le e.          \tag{3}
\]
There are no excess valuations elsewhere. The two signs have equal and opposite values within each of the two pairs, even when \(A_1\) and \(C_1\) share primes.

Work at \(n\ge8\); smaller degrees allow ordinary exact enumeration. At \(\pi=1-\zeta\), the two possible residues of \(a\bmod 2R_\pi\) are \(1\) and \(\pi/\tau\pi\). Indeed \(\tau\) is the identity modulo 2 on local units; removing \(\pi^{v_\pi(c)}\) from \(c\) gives the claim because \((\pi/\tau\pi)^2\equiv1\bmod2\). For the latter congruence, the difference \((1-\zeta)^2-(1+\zeta)^2=-4\zeta\) has valuation \(2n\), and the squared denominator has valuation 2. The two lifts \(r\) used below are global units since \(\pi,\tau\pi\) generate the same prime ideal. At every prime over 3, \(\sigma\) is Frobenius and \(\tau\) fixes the prime. In fact \(\sigma\) has order \(n/2\) and \(\sigma^{n/4}=\tau\) modulo \(2n\), by \(v_2(3^{n/4}-1)=\log_2 n\). Thus \(a,A\) are units there and \(\sigma a\equiv a^3\) at each of those primes. [Dyadic residue, odd Frobenius, and extracting a field root](FROBENIUS_INTERPOLATION_FOR_NORM_ONE_PHASES.md)

## The odd coefficient ideals and evaluation bound

Take even \(k=60\), \(s_i=\min(i,k-i)\) for \(0\le i\le k\), and form
\[
 B_+=(\tau d)(\bar d),\quad B_-=(d)(\tau\bar d),\qquad
 J_i=A^{-i} B_+^{-(i+s_i)/2}B_-^{(i-s_i)/2}.                         \tag{4}
\]
The powers are integers. In two variables \(X,Y\) of separate degree at most \(k\), start with the diagonal coefficient module
\[
                       \mathcal L_0=\bigoplus_{i,j} J_i\,\sigma(J_j)X^iY^j.
\]
Neither (4) nor its construction requires factoring \(2^n+1\).

At a site in (3) of sign \(\varepsilon=\pm1\), write \(v_P(a)=v_P(A)+\varepsilon z\), where \(0\le z\le e\). The coefficient order imposed on \(X^i\) is
\[
               c_i=-i\big(v_P(A)+\varepsilon e/2\big)-(e/2)s_i .
\]
Then \(c_i+i v_P(a)=i\varepsilon(z-e/2)-(e/2)s_i\). The slope in \(i\) on the first half of the interval is nonpositive, and on the second half nonnegative. Its minimum at \(i=k/2\) equals \((k/2)(z-e)\) on a positive site and \(-(k/2)z\) on a negative site. Consequently, the four minimum orders for evaluating one variable sum to \(-ke\). Their weighted sum over all \(p\) is \(-k\log(2^n+1)\). At other odd places outside 3, the terms \(A^{-i}\) cancel the prescribed valuation of \(a^i\). For the second variable, apply the same argument to the conjugated ideals and \(\sigma a\). If supports from the two variables overlap, add their local lower orders at that place. All monomials satisfy the sum of the two lower bounds, and so does every polynomial value.

For the determinant, \(\sum_{i=0}^k s_i=k^2/4\). After removing \(A^{-i}\), the mean order over \(i\), summed over the four places, is \(-e k^2/[2(k+1)]\). Both variables give the same contribution; \(NA=1\). These are averages of the coefficients' prescribed orders. The evaluation calculation uses the minima, and will be applied separately.

## The two small primes

Write \(N=(k+1)^2\). At 2 and 3 the initial module is the free monomial lattice. At 2 replace it by the span of
\[
                      2^{-i-j}(X-r)^i(Y-\sigma r)^j ,
                           \qquad 0\le i,j\le k .
\]
On the matching trial every such element evaluates integrally at \((a,\sigma a)\). The change of basis is triangular with index \(2^{nNk}\). At every place over 3 replace the monomial basis by
\[
         3^{-t_{ij}}X^{i-3t_{ij}}Y^j(X^3-Y)^{t_{ij}},
      \qquad t_{ij}=\min(\lfloor i/3\rfloor,k-j).
\]
Every evaluation is integral there by the Frobenius congruence. Before the powers of 3 in the denominator, the basis is triangular with diagonal 1 under ordering by \(X\)-degree. Its terms lie in the bidegree square, and the changed lattice contains the old one. The combined index at 3 is \(3^{n S}\), where \(S=\sum_{i,j}t_{ij}=31790\). These prescriptions are local at the indicated primes. At the marked odd places the unshifted basis and the orders (4) continue to apply. Globally, assemble \(\mathcal L\) by HNF/CRT between \(\mathcal L_0\) and \(2^{-2k}3^{-k}\mathcal L_0\). Its 2-primary and 3-primary enlargements can be constructed independently.

On monomial coefficients use the squared norm
\[
             q_{\mathcal L}(\mathcal F)
                =\operatorname{av}_{K}\!
                 \left(N\sum_{i,j}f_{ij}\bar f_{ij}\, h^i(\sigma h)^j\right).
\]
This is an explicit rational Gram. At a qualifying \(a\), evaluation contracts to the ordinary normalized coefficient metric. This follows at each embedding by Cauchy–Schwarz and \(a\bar a=h\); the squared norm of the evaluation row in these weights is one. The base ring has squared normalized determinant one, and the place weights \(h,\sigma h\) have geometric mean one. From the determinant calculation and the two enlargements, the squared normalized determinant of \(\mathcal L\) is
\[
                     N\,2^{-2k}3^{-2S/N}M^{-2k^2/(k+1)}.               \tag{5}
\]
For a fixed candidate \(a\), the minimum-order calculation at (3), applied separately to both variables, gives a fractional evaluation ideal of norm \((2^n+1)^{-2k}\) containing all evaluations. At every other prime the values are integral. Every nonzero evaluated subideal therefore has squared normalized determinant at least \(M^{-4k}\) in the coefficient metric.

The ratio of (5) to this lower bound is strictly below one:
\[
           N\,2^{-2k}3^{-2S/N}M^{2k(k+2)/(k+1)}
           =N\,3^{-2S/N}(M/2)^{2k} M^{2k/(k+1)} <1 .                 \tag{6}
\]
Indeed \(M<33/16\), \(S/N>8\), \((33/32)^{120}<81\), \((33/16)^2<5\), and \(3721\cdot81\cdot5<3^{16}\). Apply the first canonical filtration term to \(\mathcal L\). It is semistable with squared normalized determinant at most (5). A nonzero evaluation on that term would have a rank-one image. The quotient metric is at least the image's coefficient metric, yet semistability bounds its scale above by that of the term. The lower bound \(M^{-4k}\) contradicts (6). Hence any nonzero polynomial in this term vanishes at every qualifying \((a,\sigma a)\) in this residue trial. The canonical-filtration call has the fixed \(K\)-rank 3721. [Canonical filtration evaluation lemma](../../TRACE_BOUND_EXACT_SVP.md#an-evaluation-lemma-for-the-canonical-filtration)

## A single split into modular residues

Choose an auxiliary prime \(\ell>4096\) with \(\ell\equiv3\bmod 2n\). For example take the least power of two \(T\ge\max(2n,4096)\) and search \(\ell\equiv T+3\bmod 2T\). Linnik's theorem bounds the numerical search by a polynomial in \(n\). Choose one prime \(\mathfrak l\mid\ell\) by factoring the cyclotomic polynomial modulo \(\ell\). Its residue degree is \(n/2\), Frobenius is \(\sigma\), and \(\tau\) fixes it. In particular \(a\) and \(A\) are units there, and this site lies outside the odd defect supports. Normalize the nonzero \(\mathcal F\) by a coefficient of least \(\mathfrak l\)-valuation and reduce. The polynomial \(\overline{\mathcal F}(X,X^\ell)\) is nonzero since the exponents \(i+\ell j\) are distinct. Its degree is at most \(k(1+\ell)\). Factor over the residue field and list its linear roots; every actual \(a\bmod\mathfrak l\) is among them. The algorithm scans polynomially many roots in the degree bound, including failed candidates. [Auxiliary Frobenius prime and root recovery](FROBENIUS_INTERPOLATION_FOR_NORM_ONE_PHASES.md) · [Effective least prime in a progression](https://www.impan.pl/shop/en/publication/transaction/download/product/83078#page=1)

For each residue, combine it with the dyadic residue using ideal CRT to get \(r'\in A\) at \(2,\mathfrak l\). Consider \(R+(2\mathfrak l A)^{-1}(X-r')\) with squared coefficient weights \(2,2h\) in the unshifted monomial basis. Translation is triangular. Since \(N\mathfrak l=\ell^{n/2}\), its squared normalized determinant is \(1/\sqrt\ell\). The denominator ideal of \((a)/A\) has norm at most \((2^n+1)^2\) from (3). Every evaluation lies in its inverse: at \(2,\mathfrak l\) use the two matching residues, and elsewhere use \(r'\in A\). Thus a nonzero evaluated image has scale at least \(M^{-4}>1/\sqrt\ell\). The first filtration term again vanishes. A nonzero constant rejects the trial, and a linear polynomial gives a unique field root. Test \(a\bar a=h\), \(a\tau a=1\), and both local residues directly.

With \(G_a=(a)/A\), the two actual allocating ideals are now fixed:
\[
                A_1=(d)+(G_a^{-1}\cap R),\qquad
                C_1=\overline{\,(\bar d)+(G_a\cap R)\,}.              \tag{7}
\]
This follows at \(P\) and \(\bar P\) respectively from (3). The ideal sums discard all other primes. Verify divisibility and (2), and test the corrected lattice \(L'=I\bar C_1/A_1\) and the two original inclusions. This arithmetic also requires no factorization of \(2^n+1\). An actual \(a=c/\tau c\) reproduces \(A_1,C_1\), including all their common factors. The calculation never needs to find \(c\) from its quotient.

Flatten by \(F\bar F\), acquire and verify the integral cyclic blocks on \(L'\), and check each restored Gram identity. List \(L'\) through \(81\mu(L')\), divide by \(\bar d\) and filter in \(I\). The verified tower certificate proves that all minimum words on the input occur and are returned. This last check also makes any accepted trial sound on arbitrary inputs. A branch that fails recognition can decline. [Restoring the Gram and full first-shell readout](VISIBLE_SIGNED_DEFECTS_IN_A_HIDDEN_TOWER.md#the-physical-certificate-and-its-cost) · [Complete tower list including misses](ALL_DEPTH_SMALL_INDEX_TOWER_LISTS.md)

The degree, coefficient powers and denominators in the two coefficient modules are fixed constants. The operations on \(I,\alpha,F,A,h\), the two local enlargements, the filtration output, and the terminal CRT lift and linear root have polynomial binary height in \(n,\beta\) on each branch. One can choose the annihilator as a vector of polynomial bit size from a reduced integral basis of the computed saturated term. Reduction at \(\mathfrak l\) needs only ratios to one of those coefficients; ratios and finite-field factorizations have polynomial bit cost. The logarithm of the residue field size is \(O(n\log\ell)\). All bottom fields, two dyadic trials, numerical reading primes, modular roots and failed tower reconstructions together add only polynomially many fixed-rank calls. The original base costs \(19^b\) single-exponential CVPs of dimension \(b\), and the constant-radius complete tower list has the previously stated bound. Amplification is over this finite set of trials. This accounts for the strict quasipolynomial bound, including on empty branches. It is a bound for the stated hidden tower family; the unrestricted first minimum remains a separate problem.

The degree-8 and degree-32 changed-chart check also computes the actual quotient from the hidden test fixture solely for validation. It verifies (7) in five cases and verifies the archimedean weight by the field equality \(a\bar a=\tau\alpha/\alpha\). In the balanced degree-32 case the prior observable Gram quotient is one while (7) returns both nontrivial factors. This test checks the recovered quotient's arithmetic, leaving the filtration calls to the proof above. [PARI/GP check](../../../code/research-audits/dyadic-single-row/check_visible_signed_tower_defects.gp)
