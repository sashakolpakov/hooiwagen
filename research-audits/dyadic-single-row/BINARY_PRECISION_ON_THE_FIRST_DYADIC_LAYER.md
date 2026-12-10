# Binary precision on the first dyadic layer of a canonical ideal

Alexander Kolpakov

Let \(I\bar I=R=\mathbb Z[\zeta_{2n}]\) have the canonical squared coefficient norm \(q_0\), for dyadic \(n\ge16\). Set \(\pi=1-\zeta_{2n}\). Fix a **nonzero** actual residue \(c\bmod M\), where \(M=\pi^b I\) and \(1\le b\le n\). Let \(C=c+M\), using any lift \(c\in I\). Write \(e\) for its orbit size under multiplication by \(\zeta_{2n}\), and \(t=2n/e\) for its stabilizer order. For \(g>0\) define
\[
 a_C(g)=\#\{x\in C:q_0(x)=g\}/t .
\]
This integer counts physical rotation orbits meeting the named address. If \(v=v_\pi(c)<b\), then \(e=2^{\lceil\log_2(b-v)\rceil}\), since \(v_\pi(1-\zeta_{2n}^j)=2^{v_2(j)}\) for \(0<j<2n\). All stabilizer actions on positive-grade words are free. The canonical dyadic localization is \(I_2=R_2\).

For all \(1\le b\le n\), the first \(n\) ordinary coefficients \(a_C(g)\bmod2\) determine the series as a polynomial of degree at most \(n\) in \(\delta(q)=\sum_{j>0,\ j\ {\rm odd}}q^{j^2}\). In particular \(2^h\mid a_C(g)\) whenever \(v_2(g)\ge h\lceil\log_2(n+1)\rceil\). At the prescribed grades \((n/8)m\), \(m\) odd, at most four bits at explicitly given grades at most \(7n/8\) suffice to compute the parity at every factored binary \(m\). For \(b<n/2\) this takes at most **one** input bit. For \(b<n/4\) the parity at these grades is zero for **every** nonzero address. At \(b=n/4\) the zero rule covers every non-fixed address. These divisibility and zero tests use only the stated numerical parameters. Determination from a short initial segment still requires an algorithm to acquire that segment on the written ideal. [Physical acquisition on measured ideals](EXACT_THETA_COUNTS_IN_A_NAMED_DYADIC_COSET.md) · [Prescribed shell before imposing a nonzero residue](A_PRESCRIBED_DYADIC_SHELL_ON_EVERY_CANONICAL_UNITARY_IDEAL.md)

## The level-sixteen calculation at every binary address

One has \(2I\subseteq M\), so the lattice \(S=M+\mathbb Zc\) is the disjoint union of \(M\) and \(C\). Both have power-of-two index in the integral unimodular \(I\), and the stabilizer preserves both. Give each the doubled pairing \(2\langle\ ,\ \rangle\), with theta exponent \(q_0(x)\). The lattices are even. Their duals for the doubled pairing lie in \(I/4\), so their levels divide 16. The Gram determinants are squares, since each is \(2^n\) times a square index. Thus their theta series have weight \(w=n/2\) and trivial character on \(\Gamma_0(16)\). The scalar form
\[
              f_C=(\Theta_S-\Theta_M)/t=\sum_{g\ge1}a_C(g)q^g
\]
is holomorphic and has integral Fourier coefficients and zero constant at infinity. This argument also works for an ordinary subgroup \(2L\subseteq M\subseteq L\) of an integral unimodular \(L\) of dimension divisible by four, with \(n\) in the level-sixteen degree bound replaced by its ordinary dimension. Any group used for normalization must preserve the two lattices and act freely on the positive words of the coset. [Modularity of positive lattice theta series](https://link.springer.com/chapter/10.1007/978-3-030-56694-4_40)

Use \(q=\exp(2\pi i z)\) and the two integral series
\[
        D(z)=\sum_{j\in\mathbb Z}q^{j^2},\qquad
        H(z)=(D(z)-D(4z))/2=\sum_{j>0,\ j\ {\rm odd}}q^{j^2}.
\]
On \(\Gamma_0(16)\) these are holomorphic weight-half forms with the same theta multiplier. Indeed the change \(z\mapsto4z\) takes a matrix with entries \((a,b';c',d')\) to the matrix \((a,4b';c'/4,d')\) acting on \(4z\). This lies in \(\Gamma_0(4)\), and the Jacobi factors \((c'/d')\) and \(((c'/4)/d')\) agree because \(4\) is square and \(d'\) is odd. Thus \(D^{2w-j}H^j\), \(0\le j\le2w=n\), have weight \(w\) and trivial character since \(4\mid n\). They start with \(q^j\) with coefficient one. The valence bound at infinity is \(w[\mathrm{SL}_2(\mathbb Z):\Gamma_0(16)]/12=2w\). Successive subtraction therefore expresses every such weight-\(w\) form integral at infinity in this basis with integral coefficients. Modulo two the basis reduces to \(\delta^j\), and the zero constant removes \(j=0\). [Theta transformation law, Neukirch, Chapter VII](https://web.math.ucsb.edu/~agboola/teaching/2021/fall/225A/neukirch.pdf#page=453) · [Finite-index valence formula](https://www.sas.rochester.edu/mth/sites/doug-ravenel/otherpapers/fritz2.pdf#page=142)

The operator \(U_2(\sum b_jq^j)=\sum b_{2j}q^j\) preserves this space, integrality at infinity, and the zero constant. Every exponent of \(\delta^j\), \(j>0\), has exact valuation \(v_2(j)\) by Frobenius. Consequently \(U_2^{K}f_C/2\), \(K=\lceil\log_2(n+1)\rceil\), is again a form in the same integral zero-constant space. Iterating proves the asserted \(2^h\) divisibility. No coefficients need to be computed to use it. [The Hecke operator at a prime dividing the level](https://wstein.org/edu/2011/581g/ribet-stein/main.pdf#page=77)

At \(g=(n/8)m\) only the powers \(j=(n/8)\ell\) with \(\ell=1,3,5,7\) can contribute. Equivalently, \(a_C((n/8)m)\bmod2=[q^m]\sum_{\ell=1,3,5,7}d_\ell\delta(q)^\ell\), with \(d_\ell=a_C((n/8)\ell)\bmod2\). Indeed \(\delta(q)^\ell=q^\ell+O(q^{\ell+8})\). For a factored odd \(m\), Nicolas and Serre give the complete odd-prime matrix on \((\delta,\delta^3,\delta^5,\delta^7)\) from the prime modulo 16. Prime powers follow by the recurrence \(P_0=1,P_1=X,P_{v+1}=XP_v+P_{v-1}\) in characteristic two and binary powering. Since \([q]T_m f=[q^m]f\), the resulting evaluation costs deterministic \(\operatorname{poly}(\log(2m))\) bit operations after acquiring the four bits. The factorization of \(m\) is an input to this runtime. [Nicolas–Serre, §2.3, examples (i)–(iv)](https://www.numdam.org/item/10.1016/j.crma.2012.03.013.pdf#page=2) · [Explicit matrices and individual-grade algorithm](HECKE_ARITHMETIC_OF_UNIMODULAR_ODD_ORBIT_BITS.md#a-split-prime-class-whose-entire-initial-segment-comes-from-two-square-tests)

## The sharper cutoff before half-depth

Suppose \(b<n/2\). If \(v=0\) the entire coset has odd physical grade, because coefficient parity reduces to the residue at \(\pi\). In particular every even-grade answer is zero. If \(v\ge1\), then \(S,M\subseteq\pi I\) are even with their **original** pairing. The scaled duals \((1+i)S^\#\subseteq(1+i)M^\#=\pi^{n/2-b}I\) are also even, where \(i=\zeta_{2n}^{n/2}\). Thus \(S,M\) have level dividing two in the variable recording **half** the physical grade. They have covolumes \(2^{b-1}\) and \(2^b\). Their scaled duals are integral lattices, as follows from the displayed inclusion and integrality of \(I\).

In this paragraph write \(z\) for the variable of the half-grade series. With \(a=n/8\), a weight-\(n/2\) integral basis on \(\Gamma_0(2)\) is \(F^{a-j}B^j,\ 0\le j\le a\), where
\[
    F=(16E_4(z^2)-E_4(z))/15,\qquad B=(E_4(z)-E_4(z^2))/240 .
\]
These have leading terms \(1,z\) and reductions \(1,\delta(z)\). The level-two valence bound is \(a\). The weight-normalized Fricke involution interchanges \(F\) and \(64B\). Moreover \(F^a-1\in2n\mathbb Z[[z]]\), since \(F=1-16\sum\sigma_3(j)z^j+256\sum\sigma_3(j)z^{2j}\). The Poisson transform of the theta of either lattice \(T=M,S\) is \(2^{n/4}\Theta_{(1+i)T^\#}/\operatorname{covol}(T)\). Write \(A_j(T)\) for its basis coefficients. The scaled dual of \(S\) carries the same free order-\(t\) action, and the scaled dual of \(M\) carries the full order-\(2n\) action. Triangularity after subtracting \(F^a\) gives the respective divisibilities by \(t\) and \(2n\) for all nonconstant coefficients. [Level-two basis and Poisson normalizations](A_PRESCRIBED_DYADIC_SHELL_ON_EVERY_CANONICAL_UNITARY_IDEAL.md#a-known-residue-for-some-words-of-the-prescribed-grade)

Put \(\gamma_j=(A_j(S)-A_j(M))/t\). For \(0<j<a\), Fricke and the dual divisibilities give
\[
 v_2(\gamma_j)\ \ge\
 \max\{0,\;12j-n/2-b+\min(1,\log_2 e)\}.
\]
Indeed the Fricke factors on the two original basis coefficients are both \(64^{a-2j}\); the powers multiplying their dual coefficients are respectively \(2^{n/4-b+1}\) and \(2^{n/4-b}\). At the endpoint \(j=a\) the dual constants are both one, and subtraction gives \(\gamma_a=2^{n-b}/t\), even in the stated range. There is no constant term in \(f_C\). Its mod-two degree in the half-grade variable is consequently at most \(\lfloor(n/2+b-\min(1,\log_2 e))/12\rfloor\). Independently the level-two \(U_2\) argument works at every precision: \(2^h\mid a_C(g)\) for even \(g\) with \(v_2(g)\ge1+h\lceil\log_2(n/8+1)\rceil\).

At physical grade \(g=(n/8)m\), \(m\) odd, the half-grade is \((n/16)m\), and only \(j=n/16\) can contribute. It follows that
\[
  a_C((n/8)m)\equiv a_C(n/8)\boldsymbol1_{\{m\text{ square}\}}\pmod2 .
\]
The displayed Fricke bound makes the base bit zero for \(b<n/4\), and also for \(b=n/4\) when \(e>1\). The fixed nonzero address at \(b=n/4\) is precisely \(v=b-1\). These conclusions concern the number normalized by its *actual* stabilizer. An even normalized count can include physical words.

As a finite check, exact binary Hamming-weight enumeration of ten translated repeated-root residues on the coefficient cube in degree 16, at depths \(2,3,4,7,10,12,16\), followed by the products of the two one-coordinate square series, gave all 3,840 coefficients through grade 384. They satisfied the level-sixteen polynomial predictions, every applicable level-two higher-divisibility test, and the non-fixed critical-depth zero rule. The statements for unrestricted input follow from modularity; the directly priced physical scalar algorithms currently require separate hypotheses on the input or its measured lattice sections.
