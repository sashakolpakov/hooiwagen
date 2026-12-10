# A mixed dyadic ratio on nonprincipal canonical prime twists

For an absolute \(\delta>0\), every sufficiently large dyadic degree \(n\) has \(2^{\Omega(n^{1/2+\delta})}\) distinct nonprincipal ideal classes with the following property. In each class one can produce a bare split prime whose canonical unitary lattice has squared minimum \(\Theta(n^{1/2+\delta})\). A single explicitly computed dyadic residue recovers its complete original shortest shell. Every such word fails the raw-coordinate test for membership in any proper standard subfield, even after a root rotation, at every ordinary dyadic modulus \(Q\ge4\sqrt n\) for sufficiently large \(n\). Each exact mixed difference has denominator norm at least the fourth power of the bare prime. The small field fraction used by the decoder gives a finite-place congruence.

The ideal classes, underlying shell and available reference-model recognition come from the existing split-window construction. The contribution here is a different transport and an observable mixed second difference on the resulting bare input. The optimizer receives only the degree, rational prime and signed residue root. It needs no model ideal, bottom word, mask, prime generator or transport. [Window minima and optional masks](SUPER_SQUARE_ROOT_MINIMA_ON_SPLIT_PRIME_WINDOWS.md) · [Earlier raw-coordinate selector](A_MODULAR_ONLY_EIGENSPACE_ON_NONPRINCIPAL_PRIME_TWISTS.md) · [Local mixed-difference reader](MODULAR_SECOND_DIFFERENCES_ON_THE_ORIGINAL_UNARY_IDEAL.md)

## The source and its dyadic phase

Write \(K=K_n=\mathbb Q(\zeta_{2n})\), \(R=O_K\), \(\zeta=\zeta_{2n}\), \(\pi=1-\zeta\), \(\gamma\zeta=\zeta^5\), \(h=n/2\), and \(\tau=\gamma^{h/2}\), so \(\tau\zeta=-\zeta\). Let \(q_j(z)=\operatorname{Tr}_{K_j/\mathbb Q}(z\bar z)/j\). For nonzero \(v\) write \(\Delta_\lambda v=\lambda(v)/v\). Take the fixed dyadic lower degree \(m\) of the calibrated window theorem, \(\ell=m/2\), and \(\sigma=\gamma^\ell\), so \(K^\sigma=K_m\).

At its polynomial-size completely split model prime \(p_0\), that theorem supplies a reciprocal lower pair \(D\subset O_{K_m}\) of norm \(p_0^2\), \(E=\mu(D)\), and optional masks \(S_T\) in \(R\) with
\[
   p_0^{4/m}\le E\le4m p_0^{4/m},\qquad
   E=\Theta_m\big(n^{1/2+1/(m+2)}\big),\qquad
   \operatorname{Min}(S_T/\bar S_T)=
   \{\zeta^j z:0\le j<n/m,\ z\in\operatorname{Min}(D)\}.
\]
The masks give exactly \(2^{\lfloor E/2\rfloor}\) pairwise distinct classes in that construction, each with trivial Galois stabilizer. In particular none is principal. Each mask can be generated in polynomial time at fixed \(m\).

Define a common phase by
\[
  e_j=\min(j,h-j),\qquad w=\prod_{j=0}^{h-1}(2-\zeta^{5^j})^{e_j},
       \qquad u=w/\bar w .
\]
Every factor of \(w\) has odd norm \(2^n+1\), so \(w\) is a dyadic unit and \(u\) is an admissible phase at every precision. Its absolute value is one at every complex embedding. The exponent sum is \(h^2/4\) and the factor house is at most three, so the phase and its residues can be computed in polynomially many bits. [Exact second-difference calculation](GALOIS_RATIO_MENUS_ON_A_SAMPLED_INVERSE_PRIME.md#a-bounded-second-difference-that-recovers-the-entire-first-shell)

For the deterministic optimizer take the least dyadic \(M>2^{(2n-1)/2}2n^3\). For the fixed-rank quantum filtration optimizer one can instead use the least dyadic \(M>2n^3\). In either case \(\log M=O(n)\) and \(16\mid M\). Apply the dyadic phase sampler to \(S_T\), prescribing the residue \(u\bmod M\). It returns a split prime \(\mathfrak P=(a)S_T\) of rational prime norm \(q\), with \(v=a/\bar a\equiv u\bmod M\). Use a lower cutoff \(q>(n33^{\lceil\log_2 n\rceil})^n\). This costs polynomially many bits and can be strengthened before sampling. The generator works in classical Las Vegas expected polynomial bit time per specified mask. Supply only \(q\) and an order-\(2n\) residue specifying \(\mathfrak P\) at the output. Then
\[
     I=\mathfrak P/\bar{\mathfrak P}=v S_T/\bar S_T,\qquad I\bar I=R.
\]
Multiplication by \(v\) is an exact isometry. Thus all class and shell assertions transfer without changing the normalized minimum. This family gives new local presentations of the inherited classes. [Sampler at every prescribed dyadic precision](DYADIC_PHASE_CONTROL_ON_A_PRESCRIBED_SPLIT_PRIME.md)

## Acquiring every first word

The bare prime gives \(I\) by normal form and \(I_{(\pi)}=R_{(\pi)}\), so use the fixed ambient local generator \(1\). The integer coefficient lattice of \(I\) is integral unimodular in \(q_n\) and has squared determinant scale one. For every \(z\in\operatorname{Min}(D)\), the unrotated shortest representative \(x=vz\) satisfies
\[
      \Delta_\gamma\Delta_\sigma x=\Delta_\gamma\Delta_\sigma v
                       \equiv\Delta_\gamma\Delta_\sigma u\pmod M .
\]
Indeed \(\sigma z=z\) exactly; the factors involving \(z\) cancel in the field before reduction. All remaining quotients are dyadic units. This argument allows \(v_\pi(z)>0\).

For the given phase one can compute the single trial \(c=\Delta_\gamma\Delta_\sigma u\bmod M\) without solving for \(v\) or \(z\). There is also a supplier that requires no specified phase template. The exact centered second difference \((\gamma u)(\gamma^{-1}u)/u^2\) is \(A/\bar A\), where
\[
       A=1+12(\zeta^{-1}-\zeta)+4(\zeta^{-2}+\zeta^2),
                      \qquad \|A\|_1=33 .
\]
The mixed difference is the product of \(\ell\) translates \(\gamma^i(A/\bar A)\), \(1\le i\le\ell\). Power-basis automorphisms preserve coefficient \(\ell_1\)-norm, and negacyclic convolution makes this norm submultiplicative. Hence the numerator and denominator have \(\ell_1\)-norm at most \(33^\ell\) and squared coefficient grade at most \(33^m\), independently of \(n\). Enumerate the dyadically unit numerators and denominators with this \(\ell_1\) bound and submit their quotients modulo \(M\); each has at most \(33^\ell\) occupied positions with bounded integer values. Including all failed trials, this costs \(n^{O(33^\ell)}\) times the price of one readout. This broader supplier covers any attainable transport phase whose mixed difference has such a representative. The rotated values can also be tried by multiplying by \(\Delta_\gamma\Delta_\sigma(\zeta^j)\).

For each residue the two-product lattice of the local reader has squared determinant scale \(M\); a shortest product pair costs at most \(2n^3\). Its short field line yields the *exact* mixed difference on a hit. Two cyclic field equations and at most four Gaussian rational root choices give actual \(K_m\)-lines to intersect with \(I\). Minimize in each original section and list ties by exact CVP modulo three in ordinary dimension \(m\). One of the returned sections is \(vK_m\): it corresponds to the true \(\sigma(v)/v\), independently of which unrotated lower minimum was used. Thus all \(v\operatorname{Min}(D)\) are recovered at the least actual grade. Close the winning outputs under all \(2n\) roots and deduplicate. The shell formula above proves completeness; every output starts from an actual ideal word and has its actual grade checked. On arbitrary input, a successful trial supplies genuine competitors and a hit on a global minimum suffices for one optimizer. The full-shell guarantee needs coverage of all winning sections up to the verified rotations.

Each classical trial costs \(2^{O(m)}\operatorname{poly}(n,\log q,\log M)\), including false cases. The shallower implementation costs bounded-error expected \(2^{O(\log^2 n)+O(m)}\) times a fixed polynomial in the input bits. If the literal phase \(u\) is used, the optimizer can dispense even with the fixed calibration degree. Use the largest dyadic \(b\le\log_2 n\) and the single trial \(\Delta_\gamma\Delta_{\gamma^{b/2}}u\bmod M\). For every fixed \(m\), eventually \(m\mid b\). All unrotated winners lie on the recovered \(vK_b\), and the final \(2^{O(b)}\) work is polynomial. These prices do not scan either the numerical bare prime or any masks.

## Why the earlier raw test misses

The earlier raw test checks, for some rotation, \(x\bmod QI\) in a standard coordinate subfield modulo a dyadic \(Q\). Because \(\mathfrak P\) is odd this is exactly the ambient local test in \(R/QR\), with the bare-prime membership retained. Every proper standard dyadic subfield lies in \(K^\tau\). Write \(t_j=\zeta^{5^j}\). Pairing \(j\) with \(j+h/2\) in \(w\), for \(n\ge16\), gives
\[
 \frac{\tau u}{u}=\prod_{0\le j<h/2}
   \left[\frac{(2+t_j)/(2-t_j)}{(2+t_j^{-1})/(2-t_j^{-1})}\right]^{2j-h/2}.
\]
Indeed the exponent difference is \(e_j-e_{j+h/2}=2j-h/2\). The bracket is \(1+4(t_j^{-1}-t_j)\bmod8\). Since \(4\mid h/2\), any even exponent \(2j-h/2\) contributes \(1+8(j\bmod2)(t_j^{-1}-t_j)\bmod16\), also for negative exponents. Consequently
\[
      \frac{\tau u}{u}\equiv
          1+8\!\sum_{\substack{0\le j<h/2\\j\text{ odd}}}
                         (t_j^{-1}-t_j)\pmod{16}.
\]
The signed exponents \(5^j,-5^j\bmod n\) for \(0\le j<h/2\) are distinct: \(5\) has order \(n/4=h/2\) modulo \(n\), and its subgroup omits \(-1\). The sum is therefore nonzero modulo \(2R\). With \(v_\pi(2)=n\), it follows that
\[
       3n\le v_\pi(\tau v/v-1)<4n,\qquad
                 v_\pi(\tau v/v+1)=n,
\]
since \(v\equiv u\bmod16\).

For a lower first word, the integral ideal \((z)D^{-1}\) has norm at most \(E^{m/2}/p_0^2\le(4m)^{m/2}\). The lower dyadic prime has norm two and \(D\) is odd. The relative ramification index to \(K\) is \(n/m\), whence \(v_\pi(z)\le(n/2)\log_2(4m)\). If \(\epsilon v z\) reduced modulo \(Q\) into a proper standard subfield, applying \(\tau\) and subtracting would force
\[
    v_\pi(\tau v/v\mp1)\ \ge\ n\log_2 Q-v_\pi(z),
\]
because \(\tau z=z\) and \(\tau\epsilon/\epsilon=\pm1\). This is impossible for \(Q>16\sqrt{4m}\), in particular throughout the earlier raw selector's range \(Q\ge4\sqrt n\) for large \(n\). The argument concerns the raw coordinate and its root rotations in this ambient chart. A known local rechart by the calibrated phase, or the prior reference-model isometry algorithm, can still recover the underlying window shell.

## Why equality to a small global mixed difference is impossible

For every \(0\ne y\in I\) through grade \(n\), the integral cofactor \((y)I^{-1}\) has norm \(|N_K y|\le n^{n/2}<q\). Its divisor over \(q\) is therefore zero. The divisor of \(y\) at these sites is exactly \(\mathfrak P-\bar{\mathfrak P}\). No nonidentity Galois automorphism preserves this signed divisor because \(q\) splits completely. In particular every first word and every root rotation generates the full field. Their Hermitian norms still descend to \(K_m^+\) by the original shell formula.

For \(\sigma=\gamma^{m/2}\), the four group elements \(1,\gamma,\sigma,\gamma\sigma\) are distinct at all sufficiently large \(n\). They lie in the subgroup generated by five, whose conjugation coset is disjoint. Applying \((\gamma-1)(\sigma-1)\) to the signed divisor produces four negative \(q\)-sites. Thus the denominator ideal of the exact mixed difference has norm at least \(q^4\). Any field fraction with denominator of coefficient \(\ell_1\)-norm at most \(33^{m/2}\) has denominator-ideal norm at most \(33^{mn/2}\) by the house bound. The chosen tall-prime cutoff separates these quantities, also for the literal \(b\le\log_2 n\) trial. Every hit furnished by the small bank is a congruence at the required dyadic precision. Its global readout can have a much larger denominator. Obtaining a winning local residue on an arbitrary canonical unitary ideal remains open.
