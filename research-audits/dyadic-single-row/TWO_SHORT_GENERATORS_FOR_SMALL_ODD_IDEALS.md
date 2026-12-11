# Two short generators for small odd ideals and a strict affine prime flag

Let \(R=\mathbf Z[\zeta]\), where \(\zeta\) has order \(2n\) and \(n\ge2\) is a power of two. Write \(q_0\) for squared Euclidean length in the integral power basis, \(\|\cdot\|_1\) for its coefficient one-norm, and \(\pi=1-\zeta\). Fix \(c>0\). Every nonzero odd integral ideal \(C\) with \(NC\le n^c\) has two nonzero generators satisfying
\[
       C=(s_1,s_2),\qquad \|s_1\|_1=O_c(1),\qquad q_0(s_2)=O_c(\log(2n)).
       \tag{1}
\]
They can be found deterministically in polynomial time in \(n\) and the written ideal basis for each fixed \(c\). The algorithm uses integer normal forms and a breadth-first search in \(R/C\). Both operations use the given additive presentation.

The affine application constructs two large integral multipliers from a bare split prime. Both have nonzero residues at the presentation prime. On a calibrated family their combinations with coefficient pairs of total squared length \(O_c(\log n)\) contain every closest pole word. This holds for nonprincipal prime classes, indecomposable input lattices, and polynomially growing normalized minima. The calibration supplies a short-vector certificate independently of the two-generator theorem. The latter supplies the required two multipliers and bounds **both** coefficients. The question about cancellation at a tall prime arose in dialogue round 299.

## Short relations in a finite quotient

Let \(D\) be an integral ideal. Suppose every \(x\in Q=R/D\) has a representative \(r_x\) with \(\|r_x\|_1\le k\). Form the following distribution of elements of \(D\), using equally likely types and uniform independent \(x,y\in Q\).
\[
       r_x+r_y-r_{x+y},\qquad
       r_{x+1}-r_x-1,\qquad
       r_{\zeta x}-\zeta r_x .                                    \tag{2}
\]
Their one-norms are at most \(L=3k+2\). For any ideal \(J\) with \(D\nsubseteq J\), at least \(1/100\) of this distribution is nonzero modulo \(J\).

To see this, suppose the probability is smaller and let \(g(x)=r_x\bmod J\). Its additive test has error \(\epsilon<3/100\). For each fixed \(x\), two independent values of \(g(x+y)-g(y)\) agree with probability at least \(1-2\epsilon\). Indeed compare \(y\) and \(y+z\) for independent uniform \(y,z\), using the additive tests at \((x+y,z)\) and \((y,z)\). The most frequent value \(\phi(x)\) therefore occurs with probability at least \(1-2\epsilon\). Telescoping the differences for \(x,x'\) and \(x+x'\) with a common random offset shows \(\phi(x)+\phi(x')=\phi(x+x')\), since the three prescribed differences hold simultaneously with positive probability. The fraction of \(x\) where \(g(x)\ne\phi(x)\) is at most \(\epsilon/(1-2\epsilon)\). The shift test then gives \(\phi(1)=1\). The dilation test gives \(\phi(\zeta x)=\zeta\phi(x)\) on more than half of \(Q\), hence on all of \(Q\) by additivity. Thus \(\phi\) is an \(R\)-linear map carrying \(1\) to \(1\). It forces \(D\subseteq J\). This majority argument is the finite-group homomorphism test applied before the two additional relations. [Homomorphism testing and its majority analysis](https://people.csail.mit.edu/ronitt/papers/lin-encyc.pdf)

## Uniform diameter of an odd quotient of polynomial norm

At a completely split degree-one prime \(\mathfrak p\) of rational norm \(p\le n^c\), the \(2n\) signed roots form a multiplicative subgroup of \(\mathbf F_p^\times\). Glibichuk and Konyagin's additive basis theorem gives constant diameter in signed roots. The same diameter was used to construct two comaximal subideals and a bounded Bézout decomposition. Here the two elements must generate a single ideal with individual coefficient bounds. [Glibichuk and Konyagin, Corollary 1.3](https://arxiv.org/pdf/math/0702729#page=2) · [Bounded Bézout pair selection](BOUNDED_BEZOUT_PAIR_SELECTION.md) · [Earlier two-generator constructions](PAIRWISE_IDEAL_BASIS.md)

For an arbitrary odd \(\mathfrak p\mid C\), let \(p\) be the underlying prime and \(f=\operatorname{ord}_{2n}(p)\) its residue degree. The primitive root stays primitive after reduction, so \(2n+1\le p^f\le n^c\). For \(f\ge4\), minimality of \(f\) and the dyadic lifting formula imply
\[
           \max\{\gcd(2n,p-1),\gcd(2n,p+1)\}=2n/f .
\]
For \(f=2\) the maximum is at least \(n\), and for \(f=1\) the first gcd equals \(2n\). In particular \(f=O_c(\log n)\) first, and \(p\ge 2n/f-1\) for \(f\ge4\) then gives \(f=O_c(1)\). In the multiplicative group \(H=\langle\zeta\bmod\mathfrak p\rangle\), either \(H\cap\mathbf F_p^\times\) has size at least \(n/f\) or there are at least \(n/f\) members \(u\) satisfying \(u^{p+1}=1\). The latter give at least \(n/(2f)\) distinct scalars \(u+u^{-1}\in\mathbf F_p\), since each trace has at most two preimages. In both cases there is a set \(A\subset\mathbf F_p\) of size \(>p^{1/(2(c+1))}\) for all sufficiently large \(n\), whose members are sums of at most two signed roots. By Glibichuk and Konyagin, every scalar is a bounded sum of bounded products of elements of \(A\), with both bounds depending only on \(c\). Expanding these products gives bounded signed-root representatives for all scalars. The basis \(1,\zeta,\ldots,\zeta^{f-1}\) over \(\mathbf F_p\) gives the same conclusion for \(R/\mathfrak p\). [Glibichuk and Konyagin, Theorem 1.2](https://arxiv.org/pdf/math/0702729#page=2)

Write \(C=\prod_i\mathfrak p_i^{e_i}\). The exponent sum is at most \(c\), since every \(N\mathfrak p_i>n\). Apply (2) with \(D=\mathfrak p_i\). There are bounded-one-norm elements \(u_i\in\mathfrak p_i\setminus\mathfrak p_i^2\), and \(v_{ij}\in\mathfrak p_i\setminus\mathfrak p_j\) for \(i\ne j\). Every residue modulo \(\mathfrak p_i^{e_i}\) has a representative \(\sum_{j<e_i}u_i^j r_j\) with \(r_j\) among the bounded representatives modulo \(\mathfrak p_i\). Subtract a representative, divide by \(u_i\) in the local discrete valuation ring, and repeat. The multiplier \(b_i=\prod_{j\ne i}v_{ji}^{e_j}\) is a unit at \(\mathfrak p_i\) and vanishes to the required orders elsewhere. Summing \(b_i\) times a representative of the prescribed local residue divided by \(b_i\) gives the required global residue. Submultiplicativity of the coefficient one-norm bounds all lengths by a constant \(k(c)\).

To compute representatives, perform breadth-first search on the additive Cayley graph of the given finite group \(R/C\), using all signed roots as edges. It has \(NC\le n^c\) vertices. The proof above bounds its actual diameter and does not require its prime decomposition as input. The finitely many smaller degrees for each fixed \(c\) have a constant upper bound as well. The unit ideal is handled by taking \(s_1=s_2=1\).

## Deterministic compression to two elements

For proper \(C\) apply (2) with \(D=C\) and choose a relation \(s_1\) nonzero modulo \(\pi\), possible since \(C\) is odd. Start with \(S=0\), \(D'=(s_1,S)\subseteq C\), and \(U=\log(ND'/NC)\). At every prime \(\mathfrak q\) with \(v_\mathfrak q(D')>v_\mathfrak q(C)\), use the test with \(J=\mathfrak q^{v_\mathfrak q(C)+1}\). With probability at least \(1/100\) the new relation \(r\) has valuation exactly \(v_\mathfrak q(C)\), erasing the entire excess at that prime. The other exponents can only decrease. Hence the expected new logarithmic index for \((s_1,S,r)\) is at most \(99U/100\). Inspect all relations and keep one minimizing its actual ideal norm. Norms are integer determinants and only \(O((NC)^2)\) relations are inspected per stage.

Choose a signed root \(\omega\) so that
\[
       (s_1,S+\omega r)=(s_1,S,r),\qquad
       \langle S,\omega r\rangle_{q_0}\le0.                       \tag{3}
\]
Only the prime divisors of \(s_1\) need consideration, all odd. If \(v_\mathfrak q(S)\) and \(v_\mathfrak q(r)\) coincide below \(v_\mathfrak q(s_1)\), cancellation of the leading residues excludes at most one of the \(2n\) choices. Distinct roots are distinct in every odd residue field since their ratios have dyadic order. At all other valuations the ideal equality is automatic. There are at most \(n\log L/\log(2n+1)\) distinct prime divisors, because \(|N s_1|\le L^n\). For sufficiently large \(n\) fewer than \(n\) choices are excluded. At least \(n\) roots meet the inner-product requirement by pairing the two signs. Try all roots, checking (3) by HNF, and put \(S\leftarrow S+\omega r\). Then \(q_0(S)\) grows by at most \(L^2\) in one stage.

Initially \(U\le n\log L\), and \(0<U<\log 2\) is impossible. Therefore \(O_c(\log(2n))\) stages suffice, and the final \(S\) gives (1). If \(S=0\) already gives \(D'=C\), use \(s_2=s_1\). The finite exceptional small degrees may use exhaustive increasing-length search for two generators. In those degrees \(NC\le n^c\) leaves only a finite set of ideals, and any nonzero first generator extends to a pair by applying CRT at its finitely many excess primes. A fallback when no root passes (3) thus has a constant cost depending only on \(c\), after reducing the written ideal basis to HNF. All intermediate arithmetic in the uniform algorithm has polynomial bit length, and the element one-norms are \(O_c(\log(2n))\). Checking an ideal generated by several elements means taking the integer span of their power-basis rotations.

A small exact example has \(n=32\), \(p_0=193\), \(a_0=11\). Both \(1+\zeta^2+\zeta^{23}\) and \(1-\zeta^5+\zeta^{11}\) vanish at \(a_0\). Their field norms, computed as resultants against \(X^{32}+1\), are \(49601\) and \(123713\), with gcd \(193\). Their common ideal therefore has norm \(193\) and equals \((193,\zeta-11)\). Both squared lengths are three.

## Two multipliers at a tall prime

Let \(P=(p,\zeta-a)\) be degree one over an odd split prime \(p\). The fixed affine problem minimizes \(q_0(z)\) subject to \(z\in R\) and \(\pi(a)z(a)=1\bmod p\). Suppose an algorithm has obtained and verified a nonzero \(B\) with \((B)=PC\), for some odd \(C\) with generators (1). Require \(s_1(a),s_2(a)\ne0\), which holds automatically for \(p>\max_i q_0(s_i)^{n/2}\) by AM–GM. HNF gives \(s_1F_1+s_2F_2=B\). Replace \((F_1,F_2)\) by \((F_1+h s_2,F_2-h s_1)\). At most one value of \(h\bmod p\) is excluded by either nonzero-residue test, since \(B(a)=0\) and both \(s_i(a)\) are units. Trying \(h=0,1\) suffices. An additional shift by a multiple of \(p\) can make both multipliers of norm at least \(p\) with polynomial bit length if large multipliers are required.

There is an exact parametrization, including the condition at two:
\[
  z=\frac{1+B\lambda}{\pi},\qquad
  \lambda\in C^{-1},\qquad B\lambda\equiv-1\bmod\pi R .
  \tag{4}
\]
Because \((B)C^{-1}=P\), \(B\lambda\) is integral and has residue zero at the presentation prime. Every such numerator has the representation \(F_1t_1+F_2t_2\) with \(t_i=s_i\lambda\in R\). An inexpensive sufficient test for a budget \(k\) and a known physical squared cap \(b\) is
\[
    \max_{\sigma}\frac{|\sigma s_1|^2+|\sigma s_2|^2}
                            {|\sigma(B/\pi)|^2}
             (\sqrt b+\sqrt n/2)^2\ \le\ k .                     \tag{5}
\]
It follows by applying Parseval to \((B/\pi)\lambda=z-1/\pi\), since \(1/\pi=(1+\zeta+\cdots+\zeta^{n-1})/2\). Algebraic sign tests or certified upper bounds suffice. If (5) holds at an attained cap \(b\), enumerate all integral pairs with \(q_0(t_1)+q_0(t_2)\le k\), test the original congruence and integrality of \(z=(1+F_1t_1+F_2t_2)/\pi\), and reprice. This returns every minimizer. The enumeration costs \((4n+1)^{O(k)}\operatorname{poly}(\beta)\), where \(\beta\) includes all written operands, because coefficient one-norm is at most squared length for integral words. The separate first-shell proof below gives a stronger certificate for that family.

There is a restriction on any choice of the two large multipliers. If \(p>k^n\) and \(F_i(a)\ne0\), all nonzero admissible pairs of cost at most \(k\) lie on one \(K\)-line, where \(K=\mathbf Q(\zeta)\). For pairs \(s,t\) on the residue kernel, \(p\mid N(s_1t_2-s_2t_1)\). At each embedding apply the two-row Hadamard inequality, then AM–GM to each row's squared norm over all embeddings. The absolute norm of the determinant is at most \(k^n\), so the determinant vanishes in \(K\). This restriction permits arbitrary binary-height multipliers chosen from the whole input. The native two-term obstruction used a random two-track graph at \(Q=n^2\) and a bound on the product of multiplier norms. Those hypotheses do not apply to (4). [Native two-term multiplier search](ADAPTIVE_TWO_TERM_MULTIPLIER_SEARCH.md)

## A certified first shell with no supplied small cofactor

Here \(C\) may be any odd ideal with \(NC\le n^c\). Let \(d=\log_2 n\),
\[
  f_n=\prod_{j=0}^{d-1}(4+\zeta^{\,2^j}),\qquad
  m=17^d,\qquad Y=\left(\frac{p\,NC}{|N(\pi f_n)|}\right)^{1/n}.
\]
The known tower has \(\mu(f_nR)=m\), attained exactly by \(f_n\) times the signed roots. For completeness, at each quadratic step the two lower input packets \(u,v\) have output packets \(4u+\zeta^2v,u+4v\). If both are occupied the output squared length is at least \(9(q_0(u)+q_0(v))\ge18\mu_{\rm lower}\), whereas a single shortest occupied packet attains \(17\mu_{\rm lower}\). The induction starts in degree one. Moreover \(\min_\sigma|\sigma f_n|^2\ge9^d\), and
\[
  |N f_n|^{2/n}=16^d\prod_{j=1}^d(1+4^{-2^j})^{2/2^j}
                  \asymp16^d .                                    \tag{6}
\]
[Reference tower and earlier direct pole solvers](POLYNOMIAL_NORMALIZED_MINIMA_AT_THE_AFFINE_POLE.md#the-reference-ideal-and-its-complete-balls)

Let \(U=PC/(\pi f_n)\) as a fractional ideal and take \(\eta=\min(2^{-n-10},1/(16(m+1)))\). The recognition tests are
\[
   (\theta)=U,\qquad
   (1-\eta)Y^2\le |\sigma\theta|^2\le(1+\eta)Y^2\quad(\text{all }\sigma),
   \qquad Y>4\sqrt{n(m+1)} .                                     \tag{7}
\]
Every good presentation can be recovered from the bare \(p,a\). Enumerate the odd ideals \(C\) of norm at most \(n^c\). Factor the defining polynomial over the finite fields for odd primes through \(n^c\) and try prime ideal products of length at most \(\lceil c\rceil\), checking their norms. At fixed \(c\), deterministic finite-field factorization polynomial in the numerical characteristic gives a polynomial total time bound. For each trial use \(V=U\bar U\), \(y=(NU)^{2/n}=Y^2\). Its minimum length is at least \(y\) by the ideal norm and AM–GM. When (7) holds, \(\theta\bar\theta\in V\) has coefficient distance at most \(\eta y\) from \(y\). Approximate \(y\) by a rational within \(2^{-n-8}y\), then use LLL and nearest-plane rounding in \(V\). Every Gram–Schmidt length of a \(3/4\)-reduced basis is at least \(2^{-(n-1)/2}\lambda_1(V)\). Hence the returned candidate is exactly \(\theta\bar\theta\) on a good trial. Check positivity and its ideal. Use deterministic prescribed generation for \(U\) with this Hermitian value, clearing a common rational denominator, and check (7) exactly. All resulting generators differ by signed roots. Take \(B=\pi f_n\theta\). On failed trials as well, integer normal forms, real-root comparisons and dyadic rational approximations have polynomial written bit cost in the original \(n,\log p\). [Hermitian generator recovery by nearest plane](POLYNOMIAL_NORMALIZED_MINIMA_AT_THE_AFFINE_POLE.md#recovering-and-checking-the-scalar-from-the-prime) · [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/html/1706.07373v3#S1.Thm3)

For large enough \(n\) the following inequality holds, and the algorithm can test it on the trial:
\[
        (m+1)/9^d < n/(4\log_2 NC) \qquad (NC>1).                 \tag{8}
\]
Indeed \(\log_2(17/9)<1\) and \(NC\le n^c\). If \(\lambda\in C^{-1}\) has \(q_0(f_n\lambda)\le m+1\), then \(q_0(\lambda)\le(m+1)/9^d\). The denominator ideal of \(\lambda\) has norm at most \(NC\). The sharp denominator inequality and (8) force \(\lambda\in R\). The unit-ideal case follows directly from membership. Consequently every nonzero \(\lambda\in C^{-1}\) outside the signed roots has \(q_0(f_n\lambda)\ge m+1\). Every signed root satisfies (4) since \(B\) is a dyadic unit and \(R/\pi R=\mathbf F_2\). The zero parameter fails (4). [Sharp denominator energy gap](../../SHARP_DENOMINATOR_ENERGY_GAP.md)

For root parameters the pole length is at most \(Y\sqrt{(1+\eta)m}+\sqrt n/2\). For any other admissible parameter it is at least \(Y\sqrt{(1-\eta)(m+1)}-\sqrt n/2\). The two square roots before multiplication by \(Y\) differ by more than \(1/(4\sqrt{m+1})\) by the choice of \(\eta\). Thus (7) strictly separates the two cases. A homogeneous competitor in \(P\) has the form \(\theta f_n\lambda'\), with \(0\ne\lambda'\in\pi C^{-1}\). The integral part \(\pi C^{-1}\cap R=\pi R\) contains no root. Its length is at least \(Y\sqrt{(1-\eta)(m+1)}\). This proves strict victory of the affine problem, including the unscaled linear term from \(1/\pi\). Compute all \(2n\) candidate words, reprice in the original metric, and retain all ties. With (1), every winning pair \(t_i=s_i\lambda\) has total squared grade \(q_0(s_1)+q_0(s_2)=O_c(\log(2n))\). Equation (6) gives the normalized affine minimum \(\Theta_c(n^{\log_2(17/16)})\) after division by \(p^{2/n}\).

The existing narrow split-prime sampler gives presentations satisfying (7) in zero-error expected polynomial time. Apply it with the prescribed ideal class \(C^{-1}\), seeking \(P=(B)C^{-1}\), and the log-square shape \(|\pi f_n|^2\) for \(B\). Request relative tolerance \(\eta/8\), whose bit precision is \(O(n+\log m)\). Raise the prime height to meet (7) and the nonzero-residue tests. All relevant logarithms have polynomial bit length, and the arguments of \(B\) can be unrestricted. On any supplied presentation a passing trial proves optimality. If no trial passes, the recognition procedure reports that outcome within the same polynomial bound. [Narrow prime sampler](NARROW_ARCHIMEDEAN_SPLIT_PRIME_SAMPLING.md)

For \(n\ge4\) these bare prime lattices are ordinarily indecomposable. A proper orthogonal decomposition of a marked unary ideal in the dyadic tower supplies an isometry \(b\tau\), with \(\tau(\zeta)=-\zeta\) and \(|\sigma b|=1\) in the canonical metric. This forces \(P\bar P=\tau(P\bar P)\), contrary to complete splitting and \(\tau\notin\{1,\mathrm{bar}\}\). Nonprincipal examples arise by taking \(C=P_0\), a degree-one prime of polynomial norm. Such primes can be found at a fixed polynomial bound by a least-prime theorem. If \(P_0\) were principal, a generator divided by its conjugate would have grade one and denominator \(\bar P_0\), contradicting the denominator bound when \(\log_2 NP_0<n/4\). The sampled \(P\) has the inverse class and is likewise nonprincipal. [Dyadic orthogonal decomposition](DYADIC_SYMMETRIES_AND_ORTHOGONAL_IDEAL_DESCENT.md) · [Least-prime bound](https://arxiv.org/abs/0906.2749)

The two short generators are computed from a candidate cofactor before acquiring \(B\). The large multipliers are computed after verifying \(B\) and before identifying any pole minimizer. The calibrated scalar and gap also permit direct optimization by pricing the signed-root parameters, as in the earlier tower method. For a general strict-winning prime, acquisition of a small \(C\) and a suitable generator \(B\), or of another pair of multipliers guaranteed to hit a winner, remains open. The split-prime flag reduction explains why a guarantee on every winning source flag would have broader implications. [Fixed affine flag transfer](FIXED_AFFINE_SYNDROME_ON_ONE_SPLIT_PRIME.md)
