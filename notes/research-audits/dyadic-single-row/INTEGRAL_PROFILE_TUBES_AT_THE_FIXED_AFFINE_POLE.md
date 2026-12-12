# Integral profile tubes at the fixed affine pole

Alexander Kolpakov

Fix dyadic \(n\ge4\), \(K=\mathbf Q(\zeta_{2n})\), \(F=K^+\), \(R=\mathcal O_K\), and \(\pi=1-\zeta_{2n}\). The input is \(P=(p,\zeta_{2n}-a)\) for an odd split prime \(p\). Write \(D=P/\pi\), \(J=D\bar D\), \(q(y)=\operatorname{Tr}_{K/\mathbf Q}(y\bar y)/n\), and \(\mu=\min_{y\in P\setminus\{0\}}q(y)\). A pole word is an integral \(z\) with \(\pi z-1\in P\). Its centered word \(x=z-\pi^{-1}\) lies in \(D\setminus P\). Conversely every \(x\in D\setminus P\) gives a pole word because \(D/P\to\pi^{-1}R/R\) is an isomorphism of groups of order two.

From \(p,a\) alone one can list every possible real ideal profile in a tube about the rational scalar axis through the entire strict-winning search cap. The length of the tube in units of its width is \(O(n)\), independent of \(\log p\). Finite norm allocations and a test using any certified homogeneous lower bound then give the exact nearest pole words under the conditions below. The question of optimizing a positive profile before restoring its phase arose in headless dialogue round 290. [Fixed-pole reduction](FIXED_AFFINE_SYNDROME_ON_ONE_SPLIT_PRIME.md) · [Prior tests on profile spans and realizability](../../PROFILE_REALIZABILITY.md)

## The continuous scalar optimum and the dyadic restrictions

For an actual \(x\) let \(h=x\bar x\), \(t=q(x)\). In the real power basis put
\[
    h=t+\sum_{j=1}^{n/2-1}c_j(\zeta^j+\zeta^{-j}),\qquad
    \operatorname{sd}(h)=\sqrt{q(h-t)}
                        =\left(2\sum_j c_j^2\right)^{1/2}.
\]
Here \(c_j=\langle x,\zeta^j x\rangle\). For every nonzero \(f\in\pi R\), the word \(fx\) is nonzero in \(P\), so \(\operatorname{av}_K(h f\bar f)\ge\mu\). Taking \(f=1+i\) gives \(t\ge\mu/2\). Taking the pairs \(1\pm\zeta^j\) yields
\[
       |c_j|\le t-\mu/2,\qquad
       \operatorname{sd}(h)\le\sqrt{n-2}\,(t-\mu/2).                 \tag{1}
\]
In the purely continuous problem minimize \(t=\operatorname{av}_K h\) over positive real profiles and all the multiplier inequalities. The unique minimum is \(h=\mu/2\). Indeed \(\pi R\) is the even coefficient-sum lattice, whose positive squared minimum is two, so the scalar profile satisfies all inequalities. Equality in (1) forces every other coefficient to vanish. A determinant lower constraint \(\operatorname{GM}(h)\ge s>0\) simply changes the unique minimizing scalar to \(\max(s,\mu/2)\), by AM–GM and its equality case. This last statement concerns a lower constraint, with no integrality or exact norm equation imposed.

In every feasible word the exponent of \(\pi\) in \(x\) is \(-1\), since \(x\in D\setminus P\) and the two ideals differ only at \(\pi\). Thus \(v_\pi(h)=-2\), or \(v_{\pi_F}(h)=-1\) at the normalized dyadic prime of \(F\). Every intermediate field is totally ramified there. Hence **every actual \(h\) generates the full real field**. At a proper \(E\subset F\), the \(F\)-valuations of \(E^\times\) are multiples of \([F:E]>1\).

There are elementary coefficient tests as well. The identity \(\pi^{-1}=(1+\zeta+\cdots+\zeta^{n-1})/2\) makes every coefficient of \(x\) a half-odd integer. Expanding its squared grade gives \(t\in n/4+2\mathbf Z\). In a signed shift by \(j\) exactly \(j\) products have the negative sign. Modulo one, the two linear terms in each product together count each integral coefficient twice with signs, hence have integral sum. Therefore \(c_j\equiv(n-2j)/4\bmod\mathbf Z\). In particular the \(n/4\) odd lags have absolute value at least \(1/2\), giving \(\operatorname{sd}(h)^2\ge n/8\). The continuous optimum has no physical lift.

## Acquiring the complete tube

Let \(L=(p/2)^{2/n}\). Here \(ND=p/2\), \(NJ=(p/2)^2\), and the squared determinant scale of the full degree-\(n\) ideal \(J\) is \(g(J)=L^2\). Set \(B_*=\lceil n p^{2/n}\rceil\), which bounds \(\mu\) by Minkowski. If \(q(z)\le B_*\), then
\[
             0<t\le T(B_*),\qquad
             T(B)=(\sqrt B+\sqrt n/2)^2\le 2B+n/2 .
\]
Compute \(b=2^{\lfloor\log_2 L\rfloor}\) by integer-power comparisons, so \(b\le L<2b\). For every integer \(k\) from zero through \(\lceil(2B_*+n/2)/b\rceil\), call the arbitrary-target unary list on \(J\) at rational target \(kb\cdot1\) and squared radius \(3g(J)/2\). There are \(O(n)\) targets since \(p^{2/n}=2^{2/n}L\). All endpoints have polynomial bit length. For any real \(h\) with \(0<t\le T(B_*)\), some target satisfies \(|t-kb|\le b/2\). By orthogonality to the scalar,
\[
     \operatorname{sd}(h)\le L
     \ \Longrightarrow\
     q(h-kb)=\operatorname{sd}(h)^2+(t-kb)^2
          \le \tfrac54 L^2 < \tfrac32 g(J).                         \tag{2}
\]
Thus the union contains every eligible profile in the tube, including the boundary. Deduplicate, filter \(h=\bar h\), strict total positivity, \(0<t\le T(B_*)\), \(\operatorname{sd}(h)\le L\), \(v_\pi(h)=-2\), and the coefficient congruences above. All are exact. For example a rational norm or squared spread can be compared to \(L^2\) by raising positive quantities to the \(n\)th power. The cost is bounded-error expected quantum \(2^{O(\log^2(2n))}\operatorname{poly}(\beta)\), including the full output and amplification over the centers. Here \(\beta\) includes the binary prime input. This step requires no supplied trace, objective value, or candidate profile. [Arbitrary-target unary ball through \(3g/2\)](MULTIPRIME_AFFINE_BALLS_AND_FROBENIUS_READOUT.md)

## Lifting words and certifying a physical optimum

For each surviving \(h\), form the integral ideal \(C_h=(h)/J\). To realize \(h\) by \(x\in D\), write \((x)=D A\) with \(A\) integral. Then \(A\bar A=C_h\). Factor \(C_h\) using integer factorization and prime-ideal decomposition on the polynomial-height input. At a conjugation-fixed prime, an odd exponent rules out the profile. An even exponent there forces its half. In each pair \(Q,\bar Q\) the common exponent \(e\) permits the \(e+1\) partitions \(j,e-j\). If the product of these counts exceeds a chosen budget \(K_0\), record this profile as unresolved. Otherwise try every allocation using the deterministic prescribed-generator algorithm on \(DA,h\). For a successful generator \(\xi\), the full list for that allocation consists of the \(2n\) root multiples of \(\xi\), since any other generator of the same squared modulus differs by a unit of house one. In each case verify \(z=\pi^{-1}+x\in R,\ \pi z-1\in P,\ x\bar x=h\), and compute \(q(z)\) in the original metric. The dyadic valuation test guarantees that a genuine realization is in \(D\setminus P\). The integral check also enforces the actual affine offset. The allocation budget \(K_0\le 2^{C\log^2(2n)}\), for fixed \(C\), preserves the acquisition bound, including failed profiles. Integer factorization may use verified quantum factoring and finite-field factorizations can be checked. [Prescribed generators, Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/abs/1706.07373) · [Related allocation boxes](../../STICKELBERGER_ALLOCATION_BOXES.md) · [Previously priced phase optimization on a named profile](PHASE_PROFILE_SELECTION.md)

Under a promise that some true optimum has grade at most \(B_*\), as on a strict-winning call, has spread \(\le L\) and stays within the allocation budget, minimizing over the recovered words gives the true optimum. To guarantee every tie by this promise requires the conditions for every optimal profile. The following test instead certifies coverage using input data, a recovered feasible grade \(B\le B_*\), and any valid lower bound \(m\le\mu\).

* Test \(\sqrt{n-2}\,[T(B)-m/2]\le L\). By (1) every competitor of grade at most \(B\) then lies in the enumerated tube. One unconditional choice is \(m=p^{2/n}\) by the ideal norm and AM–GM. A larger certified lower bound improves this test.
* For every unresolved profile with trace \(t\le T(B)\), verify \((\sqrt t-\sqrt n/2)^2>B\), or supply a separate exclusion or complete lifting of all its words through \(B\). The inequality is valid by the reverse triangle inequality and is strict to preserve ties. The radical comparisons here involve a fixed number of radicals and can be made by exact powering with sign checks.
* On success the recovered words through \(B\) are the complete original affine ball. Return its smallest grade and all its ties. Testing \(B<m\) additionally certifies a strict win. If a coverage test fails, the individually verified candidate words remain available. The certificate inherits the completeness probability of the affine lists.

One recovered phase can improve the homogeneous lower bound at small cost. For its cofactor \(A=(x)/D\), compute \(P=x\pi A^{-1}\). If \(l>0\) is certified below every real embedding value of \(h\), then \(m=l\,m_0\) is valid for every certified lower bound \(m_0\le\mu(\pi A^{-1})\) in the coefficient metric. When \(A=R\), take \(m_0=2\) exactly. The same choice works when all vectors of \(A^{-1}\) of squared grade below two are certified integral. Indeed \(A\) is integral and prime to \(\pi\), so \((\pi A^{-1})\cap R=\pi R\), with first squared grade two. This test on the inverse cofactor can hold at growing cofactor norm on split-window examples. [Complementary ideal gap from reciprocal split windows](RECONSTRUCTING_NATIVE_GRAPH_BALLS_FROM_SPLIT_WINDOWS.md#complementary-ideals-with-a-priced-cap)

Each \(h\) fixes \(q(x)\). Distinct allocations and rotations can give different values of \(q(\pi^{-1}+x)\), so a single realized phase generally supplies only one physical candidate for this task. The separate bounded-rank allocation procedure prices the first feasible allocation under additional information about the class constraints. [Exact allocation hulls for centered profiles](EXACT_ALLOCATION_HULLS_FOR_CENTERED_PROFILES.md) The earlier profile-span obstruction also admits many unrealizable integral profiles even after all scalar comparisons. The selector above acquires a specified tube and verifies its coverage at a particular cap. Unrestricted strict pole optimization still needs a way to handle the complementary profiles or to exclude them at the first grade.

For a finite input using only the norm lower bound take \(n=4,p=881,a=662\), for which the word \(-4\) has grade \(B=16\). Here \(T(B)=25\), \(m=\sqrt{881}\), and \(L=\sqrt{881/2}\). The tube coverage inequality holds with strict slack. Writing \(h=t+c(\zeta+\zeta^{-1})\) and \(s=a+a^{-1}=839\bmod881\), membership in \(J\) requires
\[
                    2t-2c+(2c-t)s=0\bmod881 .
\]
This comes from multiplying by \(\pi\bar\pi=2-\zeta-\zeta^{-1}\). Checking odd \(t=1,3,\ldots,25\) and half-odd \(c\) with \(2c^2\le L^2\) and \(2c^2<t^2\) leaves exactly \((t,c)=(21,1/2)\). For this profile \(N C_h=1\). Its generator may be taken as \(-4-\pi^{-1}\), and its eight root multiples give only the word \(-4\) through grade 16. Direct enumeration of integral words through 16 agreed. This proves the strict comparison \(16<\sqrt{881}\le\mu(P)\) from the input. [Earlier packet computation on this prime](RECOVERING_STRICT_POLE_WORDS_FROM_SUBFIELD_PACKETS.md#the-physical-cap-and-the-integral-affine-class)
