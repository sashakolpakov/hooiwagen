# Reading an oriented native check and physical masks in one Gaussian norm

Let \(n\ge4\) be a power of two, \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), \(b=n/2\), and \(i=\zeta_{2n}^b\). Write \(q(f)=\sum_{j<n} f_j^2\). The input includes a prime \(p\), an element \(\omega\in\mathbb F_p\) of order \(2n\), and an integral cap \(B\ge1\). A word is native if \(f(\omega)=0\). All distances below are ordinary Euclidean distances in the Gaussian plane.

One can prescribe a physical linear mask before searching for a word. At the bottom of a degree-halving norm tower, one Gaussian evaluation gives the **oriented** native residue of that same word. A block of low dyadic digits gives the prescribed mask. The distance to an input center orders the energies of all attained values. A proposed full Gaussian point can be inverted and verified in polynomial bit time. These three statements use the same encoding.

## An affine tag with two prescribed local behaviors

Fix an integer row \(v=(v_0,\ldots,v_{n-1})\) and a requested precision \(w\ge1\). Set \(k=w+\log_2 b\), \(m_2=2^{2k}\), and choose
\[
 a=v_0-\sum_{j=1}^{n-1} v_j\zeta^{n-j}.
\]
The constant coefficient of \(af\) is \(v\cdot f\). The trace to \(\mathbb Q(i)\) equals \(b((af)_0+i(af)_b)\), since the conjugates of \(\zeta\) over this field are all \(b\)-th roots of \(i\).

Modulo \(pR\), use the idempotent
\[
 \epsilon=\frac1n\sum_{j=0}^{n-1}\omega^{-j}\zeta^j .
\]
At a root \(\rho\) of \(X^n+1\) this has value one for \(\rho=\omega\) and zero elsewhere, by summing a geometric progression. Coefficientwise CRT constructs \(d,c\in R\) with
\[
 (d,c)\equiv(1-\epsilon,\epsilon)\pmod {pR},\qquad
 (d,c)\equiv(0,2^ka)\pmod {m_2R}.
\]
Use \(A(f)=d+cf\). In particular \(c\ne0\) in \(K\). Choose integers \(H,M\) of the sizes given below, with
\[
 H\equiv0\pmod p,\quad H\equiv1\pmod {m_2},\qquad
 M\equiv0\pmod {pm_2}.
\]
For \(1\le e=q(f)\le B\) let \(T_e=H+Me\), and set
\[
 Z_j=N_{K/\mathbb Q(\zeta^j)}(T_e-A(f)),\quad j=1,2,4,\ldots,b,\qquad Z=Z_b .
\]
Each edge is exactly one relative quadratic norm. In the Gaussian output, evaluate \(i\) at \(\omega^b\). The factors in this evaluation use every root \(\rho\) with \(\rho^b=\omega^b\). At \(\omega\) the factor is \(-f(\omega)\), and at the other \(b-1\) roots each factor is \(-1\). Consequently
\[
                  Z(\omega^b)=(-1)^b f(\omega)=f(\omega)\quad\text{in }\mathbb F_p .
\]
This identity holds even when another Galois conjugate of a foreign word is native.

In the dyadic ring, all factors have constant term one modulo \(2^k\). Keeping their terms through first order gives
\[
 Z\equiv 1-2^k\operatorname{Tr}_{K/\mathbb Q(i)}(af)\pmod{2^{2k}\mathbb Z[i]}.
\]
Indeed all terms containing two increments are divisible by \(2^{2k}\), and \(2^{2k}R\cap\mathbb Z[i]=2^{2k}\mathbb Z[i]\) in the power bases. In particular
\[
       \frac{1-\operatorname{Re} Z}{2^kb}\equiv v\cdot f \pmod{2^w}.
\]
The fraction is an integer. To read its first \(u\le w\) bits requires only \(\operatorname{Re}Z\bmod 2^{k+\log_2 b+u}\). The imaginary coordinate carries the companion coefficient \((af)_b\).

The same information has a consistent interpretation at every edge. At level \(j\), evaluation gives \(Z_j(\omega^j)=(-1)^j f(\omega)\). With \(Y=\zeta^j\), the relative trace sums a geometric progression and gives
\[
 Z_j\equiv1-2^k j\sum_{r=0}^{n/j-1}(af)_{jr}Y^r\pmod{2^{2k}\mathbb Z[Y]}.
\]
Thus doubling \(j\) keeps the even-indexed readings at the next scale, with the exact native row available throughout. On this affine construction a specified low prefix at an intermediate level yields simultaneous explicit linear constraints on the original coefficients.

## Finite-field masks and several readings

For one \(\mathbb F_q\) mask at a prime \(q\), lift its coefficients to integers. On the coefficient model, \(|v\cdot f|\le\|v\|_\infty\sqrt{nB}\). Choose \(2^{w-1}\) strictly above this bound. Centering the readout then gives the **integer** score. Reducing it modulo \(q\) gives the requested symbol for any prime \(q\). Simply reducing a residue modulo \(2^w\) directly modulo odd \(q\) could give a wrong answer. If an extension field is used, handle its prime-field coordinates as separate rows.

Given rows \(v^{(j)}\) with bounded integer readings, choose radix \(D=2^u\) with \(D/2\) strictly above every absolute reading. Use the row \(v=\sum_{j=0}^{s-1}D^jv^{(j)}\) and \(w=us\). Center the first base-\(D\) digit, subtract it, divide by \(D\), and continue. The first \(ju\) bits of the payload recover the first \(j\) readings including their signs. An input modulus condition on the real Gaussian coordinate can therefore express a named sequence of exact bounded readings. For a field symbol with multiple possible integer lifts, reduce the recovered readings modulo \(q\). Its full inverse image can comprise several such windows.

A linear mask on the bits of a canonical encoding of \(f\) can be nonlinear in the coefficients \(f_j\). For this case use an extra odd modulus \(m>2\sqrt B\) coprime to \(p\), for instance \(m=2p(\lceil\sqrt B\rceil+1)+1\). Let \(U(f)\) be the lifted bit score, or its packed sequence of bounded integer scores. Define the coefficients of \(A(f)\) by the three simultaneous congruences
\[
 A(f)\equiv f\pmod {mR},\qquad
 A(f)\equiv 1-\epsilon+\epsilon f\pmod {pR},\qquad
 A(f)\equiv2^kU(f)\pmod {m_2R}.
\]
Take fixed coefficient representatives in \([0,mpm_2)\) at every use. Now the same proof gives native residue \(f(\omega)\) and real payload \(U(f)\bmod 2^w\). For bit scores one can first compute the field symbol on the word and encode its canonical representative in \([0,q)\). This gives a single residue window per symbol for \(2^w\ge q\). The affine tag above retains lower algebraic degree on coefficient-linear readings. The three-modulus tag requires evaluating the canonical encoding on a physical word. Centering any candidate root modulo \(mR\) recovers at most one bounded word.

### Affine masks on digit variables

For a fixed signed binary encoding one can also retain an affine tag on all physical **bits** before the norm tower. Write \(f=\sum_\ell t_\ell b_\ell\), where each digit plane \(b_\ell\in R\) has coefficients in \(\{0,1\}\). For two's complement, take the usual powers of two and a negative top weight at a width representing the capped coefficient range. Suppose the lifted bit score is \(\sum_\ell v_\ell\cdot b_\ell\), using the coefficient vectors in each plane. For each row let \(a_\ell\) be its constant-coefficient dual as in the first section. Take
\[
 d\equiv(1-\epsilon,0,0),\qquad
 c_\ell\equiv(\epsilon t_\ell,2^ka_\ell,t_\ell)
 \pmod{(pR,m_2R,mR)}
\]
and \(A=d+\sum_\ell c_\ell b_\ell\). This gives the same oriented residue and recovers the signed integer bit score modulo \(2^w\). Also \(A\equiv f\bmod mR\), so centered reduction of a named field root recovers the original word. The inverse checks its canonical digit planes. For energy separation one may take \(L=\|d\|_1+n\sum_\ell\|c_\ell\|_1\). A mask on any polynomial number of such digit planes thus uses one affine map of polynomial bit size followed by the degree-halving norms. A finite-field score uses integer lifting and sufficient precision as above.

## Energy order and inversion at a supplied point

For the affine construction take any integer \(L\ge \|d\|_1+\|c\|_1\lceil\sqrt{nB}\rceil\). For the three-modulus construction take \(L=nmpm_2\). These bound \(\|A(f)\|_1\) and hence all of its Archimedean absolute values on the capped input. Set \(C=(1+L)^b\). In the two indicated CRT classes choose
\[
 M>4L,\qquad H>\max\{2C,2n(MB+L)\}.
\]
The least lifts above these thresholds have polynomial bit length in \(n,\log p,\log B,w\) and the input row heights. The cost also includes evaluation of the prescribed sensors.

Write \(P_j(T)=\prod_{\gamma\in\mathrm{Gal}(K/\mathbb Q(\zeta^j))}(T-\gamma A(f))\). Every coefficient of this monic polynomial in the lower power basis has sup norm at most \(C\), by multiplying coefficient one-norms. At the Gaussian level,
\[
 |Z-T_e^b|\le (T_e+L)^b-T_e^b\le bL(T_e+L)^{b-1}<2bL H^{b-1}.
\]
The last inequality uses \(T_e+L<H(1+1/(2n))\). Successive real centers \(T_e^b-H^b\) differ by at least \(bMH^{b-1}>4bLH^{b-1}\). Thus within the cap, distances \(|Z-H^b|\) from the known center belong to disjoint intervals ordered by energy. A nearest **attained** point satisfying the native Gaussian row decodes to a shortest native word if the cap contains one. The same holds with a prescribed mask at the minimum of the restricted set.

For a written point infer its only possible \(e\) by binary search using \(\operatorname{Re}Z\) and the intervals centered at \(T_e^b\). Recover the coefficients of \(P_b\) by centered radix \(T_e>2C\) in the two Gaussian coordinates after removing the leading term. Reject invalid digits or a nonzero trailing remainder. Factor this degree-\(b\) polynomial over \(K\) and try every integral field root \(u\), at most \(b\) of them. For the affine tag test \(f=(u-d)/c\) for integral bounded coefficients. For the three-modulus tag take the centered coefficient residues of \(u\bmod mR\). Recompute the tag, energy, Gaussian point, native row and requested masks. Every true preimage occurs, since its own tag is a root. Polynomial-time number-field factorization and polynomial-size integer arithmetic give polynomial bit cost for each supplied point. [Gaussian norm packing and polynomial factorization reference](ROTATION_INVARIANT_QUARTIC_TAG.md)

Each fold assigns the same relative norm to the two conjugates of the **tagged field element**. The asymmetric idempotent records the initial orientation. The transformations of the tags need not correspond to isometries of the physical lattice. The exact native residue and the recovery checks justify keeping the physical problem across the folds. A partial Gaussian window gives the stated necessary reading on every physical preimage. Locating an attained point in that window still requires a search. No rejection-density estimate for random masks follows from these identities.

## Exact replay

The replay uses \((n,p,\omega)=(8,97,8)\). It checks every one of the 1,712 positive-energy words through four, including the single-coordinate digits \(\pm2\). The oriented signed evaluation and prescribed low-digit identities hold on every word. The four native shell counts are \(0,0,0,16\). The input contains a word that fails the native row although a Galois conjugate passes. The test compares exact squared Gaussian distances between adjacent shells and inverts a supplied winning Gaussian point from its digits and polynomial factors. A separate affine bit-plane chart checks every signed four-bit word in the same capped ball and decodes the winning reading. Additional checks pack two readings mod seven and eleven in one affine tag and read a mod-seven score on magnitude and sign bits with the third recovery modulus. [Oriented Gaussian mask replay](../code/experiments/gaussian_oriented_masks.py)
