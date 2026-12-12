# Recovering one common completion from Gaussian residue classes

Let \(R=\mathbb Z[X]/(X^n+1)\) with dyadic \(n\ge4\), \(i=X^{n/2}\), \(m=n/2\) and \(\lambda=1+i\). Write \(P=\ker(x\mapsto x(\omega)\bmod p)\) for an odd split prime. In the first \(m\) powers of \(X\), the physical coordinates form \(\mathbb Z[i]^m\), with the usual Hermitian norm \(q\). Denote the nonzero squared minimum by \(B\). A residue class in this note is taken modulo \(\lambda R\), one binary bit per Gaussian coordinate. For native words, division of an integral difference by \(\lambda\) stays in \(P\) because \(\lambda(\omega)\ne0\bmod p\).

## What nearly shortest words determine together

Group input-generated native words by their class modulo \(\lambda R\), and discard duplicate Gaussian-unit orbits within each group. Suppose one group contains a minimizer \(f\) in its residue class and supplies \(K\le m\) distinct anchor orbits represented by \(g_j\), with

$$
                   B<q(g_j)\le B+\Delta .
$$

There is an exact search through that group without knowing the support, magnitudes, or any phases of \(f\). The bounds below apply to every minimum in the class. For a threshold being tried before \(B\) is known, the search can return and verify candidates at that threshold. Using the minimum identities as an emptiness certificate at an arbitrary threshold would additionally require the corresponding lower bound.

For two nonassociate words in the class, all four Gaussian-unit differences divided by \(\lambda\) are nonzero native words. Consequently

$$
 \max(|\Re\langle f,g_j\rangle|,|\Im\langle f,g_j\rangle|)\le\Delta/2,\qquad
 \max(|\Re\langle g_l,g_j\rangle|,|\Im\langle g_l,g_j\rangle|)\le\Delta
 \quad(l\ne j).
$$

Let \(A\) have rows \(g_j^*\). Then \(\|Af\|^2\le K\Delta^2/2\), while
\(\|AA^*-BI_K\|_F^2\le (2K^2-K)\Delta^2\). The latter inequality counts diagonal errors once and off-diagonal entries in both orientations. At most \(8K^2\Delta^2/B^2\) of the \(K\) eigenvalues of \(AA^*\) can be below \(B/2\). This gives an input-computable flat even if the rows are linearly dependent.

In real coefficient coordinates form the rational positive definite matrix \(W=(I+A^*A)^{-1}\) by realifying the Hermitian operator. Put \(\delta=(1+B/2)^{-1}\). Rational symmetric elimination gives \(W-\delta I=Q_+-Q_-\) with rational positive semidefinite parts whose ranks are its positive and negative inertia. The flat \(V=\operatorname{range}Q_+\) has real dimension at most

$$
              d=2\big(m-K+8K^2\Delta^2/B^2\big).
$$

For \(v\perp V\), \(v^\top Wv\le\delta\|v\|^2\). Since \(f^\top W^{-1}f\le B+K\Delta^2/2\), duality bounds the squared distance from \(f\) to \(V\) by

$$
                  E=\delta(B+K\Delta^2/2).
$$

The orthogonal projection of \(f\) lies within the Euclidean radius \(\sqrt B\). Enumerate the coordinate rounding cells on the rational flat within these coordinate ranges, including all tie faces. If \(a\) is the projection and \(z\) its coordinatewise nearest integer with fixed ties, then \(\|f-z\|\le2\|f-a\|\). Enumerate integer corrections of energy at most \(4E\), and verify the native equality and the cost. There are \((n(1+\sqrt B))^{O(1+d)}\) cells and at most \((2n+1)^{\lfloor4E\rfloor}\) corrections per cell since their integer \(\ell_1\) norm is bounded by their energy. All coefficient sizes in the elimination and arrangement are polynomial in the input bit size. The [rational flat enumeration](GAUSSIAN_TARGET_ELLIPSOID.md) gives details of handling degeneracies. For \(B=\Theta(n)\), \(m-K\) and \(\Delta^2\) polylogarithmic, this is a quasipolynomial common-completion search. The cost of generating the anchor pool must be included.

At \(\Delta=0\), any two nonassociate minima in one class are Gaussian orthogonal. For \(B\) odd the class has at most one Gaussian-unit orbit of minima: the sum of the real and imaginary parts of their pairing is \(B\bmod 2\) by their common binary class. At \(\Delta=2\) and odd \(B\), each pairing of \(f\) with a strict anchor is a Gaussian unit. In fact \(q(g)=B+2\), by parity. Orient the anchor by the unique unit \(u\) giving \(\Re\langle f,ug\rangle=1\). Then

$$
                      f=ug+\lambda f',\qquad f'\in P,\quad q(f')=B .
$$

This equality gives a digit of the original word and passes the *same* problem to another minimum. Existence of an anchor elsewhere in the shell does not suffice. For instance, at \(n=8,p=241,\omega=111\), the sixteen energy-seven words miss all the classes of the energy-five minima.

At \(n=8,p=17,\omega=3\) the first observed class from the energy-five anchors contains three Gaussian-independent rows. Trying their four allowed Gaussian-unit pairings and the remaining two integer coordinates gives 576 systems and recovers all four energy-three minima in the class. The acquisition enumerated 2,016 ordinary energy-five words. At \(p=241\) the corresponding near-shell scan enumerated 5,504 ordinary words. The small replay uses exact enumeration of the measurements; the flat bound above applies when enumerating phases individually would be expensive. [Independent checks](../code/experiments/gaussian_near_measurements.py)

## Decoding a succession of residue choices

Let \(G\) be a finite pool of native digits. For an even number \(k=2a\), enumerate sums

$$
                 s=\sum_{j=0}^{k-1}\lambda^j u_j g_j
                 \pmod{2^a R},\qquad
                 u_j\in\{1,-1,i,-i\},\quad g_j\in G\cup\{0\}.
$$

Since \(\lambda^{2a}=i^a 2^a\), this covers every initial \(f\) that follows a path \(f_j=u_jg_j+\lambda f_{j+1}\) of length \(k\). No terminal word, edge labels or recurrence cycle are required. If \(2^a>2\sqrt B\), center the physical coefficients of each residue and check for a nonzero native word of energy through \(B\). For ternary words four digits suffice regardless of their support size. At shorter depth a lift can differ from its centered representative in at most \(\lfloor4B/2^{2a}\rfloor\) coordinates. These exceptions can be enumerated exactly.

The general costs are \((4|G|+1)^k\operatorname{poly}(n,\log p,\log B,\operatorname{bits}G)\) before exceptions. With \(B=\operatorname{poly}(n)\) and quasipolynomially many explicitly generated digits, a full path search takes quasipolynomial total time even when the states or their Gaussian classes are unknown. In particular, if a subset of minimum orbits is closed under the preceding near-anchor transition and each such orbit has an available transition, searching \(O(\log B)\) digits suffices. The weaker hypothesis of just one such path also suffices.

A path that closes up to rotation, \(f_k=X^j f_0\), gives an exact test at any positive length, including odd lengths. With the integral path sum \(s=\sum_{l<k}\lambda^l u_lg_l\), the only possible initial word is

$$
                   f_0=\frac{s}{1-\lambda^k X^j}.
$$

The denominator is nonzero because \(|\lambda^k X^j|=2^{k/2}>1\) in the standard complex embedding. For an unknown closing rotation try its \(2n\) values. Each trial is an exact field division with polynomial cost in the written path and input sizes. Check integral coefficients, nonzero energy through the cap, and the original prime congruence. If the path specifies further constraints on intermediate words, recover them by successive subtraction and division and check those constraints too. At \(n=8,p=17,\omega=3\), all 112 energy-five guides and 16 possible closing rotations give 1,792 one-step divisions. Eighty pass the physical tests, yielding all 32 minima of energy three. [Closed-path replay](../code/experiments/gaussian_contact_bound.py)

One digit can itself be a sum of at most \(b\) pool words. Once their binary classes sum to that of \(x\), dividing \(x-\sum_l u_lg_l\) by \(\lambda\) is integral for all choices of the phases. Independent uniform phases give expected quotient cost \((q(x)+\sum_l q(g_l))/2\). Thus some continuation stays through cap \(H\) whenever \(q(x),\sum_l q(g_l)\le H\). Enumerating the sparse choices and the phases costs \((4|G|+1)^{bk}\). This permits bounded, nonminimal intermediate states; coverage of their successive binary classes is an additional hypothesis.

An infinite affine digit pool of the form \(g_{j,0}+\sum_{l\le r_j}\mathbb Z[i]h_{jl}\) also has a finite price. For a fixed phase path compute its residue coset by adding the images of the weighted Gaussian generators modulo \(2^aR\). Integer Smith form enumerates the coset in time polynomial in the input times its cardinality. Its order is at most \(2^{\sum_j r_j(k-j)}\), since only coefficients modulo \(\lambda^{k-j}\) affect the answer. With the same \(r\) Gaussian parameters shared across levels, sum their weighted columns first: the bound is \(2^{kr}\) per phase path. Every tested centered word is verified against \(P\). No bound on the integer parameter values or on the written norm of an intermediate point is needed.

At \(n=16,p=673,\omega=107\), seven strictly nonminimal LLL rows produce four of the 64 minima. No returned word is a root rotation of an ordinary signed sum of at most two of those rows. Two \(\lambda\)-weighted digits already recover those four, and unfiltered LLL also finds a minimum. The four-digit replay makes 60 final physical checks. At \(n=16,p=99713,\omega=43978\), all 32 minima miss the first digit from the raw LLL pool even when all root rotations are allowed; the LLL incumbent is ten and the minimum is eight. Later digits cannot fix a first-class miss. [Exact native replay](../code/experiments/gaussian_digit_windows.py)

A separate search at this same input takes the entire real residue line of each LLL row modulo 32,768. Three such windows yield an energy-eight word by LLL. [Projective dyadic windows](PROJECTIVE_DYADIC_WINDOWS.md) · [Classical replay](../code/experiments/projective_dyadic_window.py)

## Which rotations can supply a nearby guide on dense inputs?

There is a restriction on all possible input pools in the one-orbit case. For almost all split primes \(2^{n/4}\le p<2^{1+n/4}\), every nonzero native word with \(q(f)\le .067310 n\) satisfies

$$
     q((1-\lambda X^j)f)>q(f)+n/192
     \quad\text{whenever}\quad L=m/\gcd(m,j)\ge4 .
$$

The quantifiers include all admissible native roots and all exponents, including arbitrary Gaussian units times rotations. Here are the count and its numerical certificate.

In Gaussian physical coordinates \(X^j\) acts on \(m/L\) cycles of length \(L\). On each cycle a change of unit at each position leaves one closing twist of \(i\) or \(-i\). The filtered energy equals \(\|(X^{-j}-\lambda)f\|^2\). Sum over all integral Gaussian digits on each cycle, putting weight \((4/5)^{2q(f)}(1/5)^{q((1-\lambda X^j)f)}\) on a full word. Its cycle sum is a twisted trace of \(T^L\), where the matrix on Gaussian integers is

$$
       T_{z,w}=(4/5)^{|z|^2+|w|^2}(1/5)^{|w-(1+i)z|^2}.
$$

At \(L=4\) both twisted traces are below \(1.22611\). For \(L\ge8\), the Schatten Hölder inequality bounds the absolute twisted trace by \(\|T^4\|_{L/4}^{L/4}\le\|T^4\|_{\rm HS}^{L/4}<1.22611^{L/4}\). Thus the full generating sum is at most \(1.22611^{n/8}\).

The [interval arithmetic certificate](../code/experiments/gaussian_contact_bound.py) truncates both Gaussian coordinates to \([-9,9]\). Write \(Z=\sum_z(4/5)^{2|z|^2}<10\), and \(Z_{\rm out}\) for its omitted mass, bounded by geometric tails. Then \(\|T-T_0\|_{\rm HS}\le\sqrt{2Z Z_{\rm out}}\), and the trace norm and Hilbert–Schmidt norm errors at the fourth power are at most \(4Z^3\sqrt{2Z Z_{\rm out}}<.000003475\), by telescoping. Including these errors gives \(\|T^4\|_{\rm HS}<1.22611\) and both length-four twisted traces below \(1.13786\).

Count candidate words with both stated energy bounds (the second reversed to seek exceptions). For fixed \(j\) their binary exponential rate is at most

$$
      .067310\log_2(125/16)+\tfrac18\log_2(1.22611)
          +\tfrac1{192}\log_2 5 < .24849 < 1/4 .
$$

For each nonzero word the integer field norm is nonzero and at most \(q(f)^{n/2}\) in absolute value. Hence only \(O(\log n)\) primes of the specified size can make it native. Summing over \(2n\) exponents still gives \(o(2^{n/4}/n^2)\) exceptional primes. The [native prime count](RAMIFIED_BLOCK_TRANSFER.md) proves the assertion. The [signed Johnson cap](SIGNED_JOHNSON_JOIN.md) puts every minimum in the stated energy range asymptotically.

In particular, suppose \(B>1\) is odd and all minima are signed rotations of \(f\). Any native \(g\) of energy \(B+2\) in its Gaussian class has \(u g=(1-\lambda X^j)f\) by the minimum-preserving transition. On the primes just considered, only \(L=1,2\) remain for sufficiently large \(n\). At \(L=1\) the multiplier is a Gaussian integer, whose squared magnitude cannot be \(1+2/B\). At \(L=2\), \(\lambda X^j\) is one of \(\pm\sqrt2,\pm i\sqrt2\). The latter two give energy \(3B\). Thus **every such guide is a Gaussian-unit multiple of \((1+\sqrt2)f\) or \((1-\sqrt2)f\)**. Given a pool, these two divisions and an exact physical check suffice to recover a minimum whenever any guide of this type exists. Their Gaussian span has dimension at most two, so an abundance of independent same-class guides in the earlier flat criterion cannot arise this way on a single minimum orbit. This identifies a limitation on input acquisition and a fixed-price test for its remaining cases.

The length-two exception to the counting argument is substantive. For \(j=n/4\), the real coordinates split into \(n/4\) signed four-cycles. The replay verifies eight ternary patterns of each type \((q,r_j)=(1,0),(2,1),(3,2)\) per cycle, where \(r_j=\langle f,X^jf\rangle_{\mathbb R}\) and \(r_{j+m}=-r_j\). Choose \(K_0\) cycles of each type, one extra single unit, and zeros elsewhere, with \(K_0/n\to1/96\). The total has \(q=6K_0+1\), \(r_j=3K_0\); a choice of Gaussian phase gives filtered energy \(q+2\). The multinomial count has binary rate \((27+\log_2 3-7\log_2 7)/32>.279\). This counts ambient words, with no assertion that these words are native minima.
