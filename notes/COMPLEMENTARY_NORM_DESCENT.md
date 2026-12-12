# A complementary norm selects lines over the half-conductor field

Let \(n\ge4\) be a power of two, \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), and \(\sigma(\zeta)=-\zeta\). Write \(\rho=\sigma\circ\overline{\phantom{x}}\), \(F=K^\sigma=\mathbb Q(\zeta^2)\), \(E=K^\rho\), \(M=K^+\) and \(G=F^+=E^+\). The degrees of \(F,E,M\) are \(n/2\), and \(d=[G:\mathbb Q]=n/4\). Use \(A\) for the mean absolute value over the embeddings of the field in question.

Consider any fractional ideal \(I\) with integral invariant metric \(q(v)=n^{-1}\operatorname{Tr}_{K/\mathbb Q}(\alpha v\bar v)\), where \(\alpha\in M\) is totally positive. A list of complementary norms can select ordinary rank-one \(F\)-SVP instances even when \(I\) has no conductor involution. One listed norm of one shortest word suffices if its archimedean gap meets the search bound.

## One norm and its reconstruction cost

Let \(B\) be a squared-energy incumbent. For a proposed nonzero \(t\in E\) form
\[
  D_t=\alpha\rho(\alpha)t\bar t\in G,\qquad
  g_{t,i}=\sqrt{\tau_i D_t}\quad(1\le i\le d).
\]
The vector \(g_t\) is computable from \(t\) and the metric. Suppose \(t=v\rho(v)\) for a word \(v\in I\) through \(B\). Its Hermitian value \(h=\alpha v\bar v\) belongs to \(R\cap M\) because its power-basis coefficients are integral scalar-orbit pairings. The involutions \(\rho,\sigma\) agree on \(M\), and
\[
  h\rho h=D_t,\qquad H=(h+\rho h)/2=P_Fh\in O_G.
\]
Here \(P_F\) retains the even power-basis coefficients, which proves integrality even at the ramified prime. At each embedding of \(G\), the two positive values of \(h\) have arithmetic mean \(H_i\) and geometric mean \(g_{t,i}\). Consequently
\[
                  H_i\ge g_{t,i},\qquad A(H-g_t)=q(v)-A(g_t).
\]

For a fixed absolute search radius \(\Delta\), list the integral \(H\in G\) within mean distance \(\Delta\) of this supplied embedding center. The centered Fourier prefix procedure gives a superset in \(W_\Delta=2^{O((1+\Delta)^2\log^2(2n))}\operatorname{poly}(S)\) time, where \(S\) includes the written norm. One can run it in \(F\) and retain real elements. Certified constant absolute accuracy for the center's Fourier coefficients suffices with a constant enlargement of the radius. In particular, the search covers the desired \(H\) whenever \(q(v)-A(g_t)\le\Delta\). The computable sufficient bound \(B-A(g_t)\) can be rounded upwards using intervals. [Centered Fourier listing](FOURIER_SQUARE_RECOVERY.md#recovering-a-square-near-an-unknown-subfield-element)

For each \(H\), take the roots \(h\in M\) of \(X^2-2HX+D_t\). For every nonzero root compute
\[
                  k=\frac{\rho(\alpha)t}{\rho h}.
\]
For the true root, \(k=v/\sigma(v)\). Check \(k\sigma(k)=1\), then set \(b=1+k\) when \(k\ne-1\) and \(b=\zeta\) when \(k=-1\). Now \(b/\sigma(b)=k\), and the solutions of \(x=k\sigma(x)\) are exactly \(bF\). Integer kernel computations give the full lattice \(I\cap bF\). Over \(F\) this is the fractional ideal \((b^{-1}I)\cap F\) with induced metric \(y\mapsto q(by)\) and scalar action \(\zeta^2\).

Run rank-one exact \(F\)-SVP on each resulting line, compare the returned words in the original metric, and retain the least. A line containing a global minimum attains exactly the parent minimum. For \(L\) supplied norms, generation and the number of half-degree calls are bounded by \(L W_\Delta\), in addition to acquiring the norms and executing those calls. Constant \(\Delta\) gives the requested \(n^{O(\log n)}\) pricing for this single selection step. A recursive bound must also pay for branching on subsequent levels. If \(s=v\sigma(v)\) is supplied as well, the same \(h\) gives \(v^2=(h/\alpha)s/\bar t\). Testing the two field square roots then replaces the lower-field SVP call.

## Acquiring candidates from the given ideal

Every \(t=v\rho(v)\) belongs to the explicit ideal \(J=N_{K/E}(I)=(I\rho I)\cap E\). On \(J\) use the positive rational form
\[
             Q_J(t)=\frac1d\sum_i g_{t,i}^2
               =\frac1{[E:\mathbb Q]}\operatorname{Tr}_{E/\mathbb Q}
                         \bigl(\alpha\rho(\alpha)t\bar t\bigr).
\]
Every word through \(B\) gives \(Q_J(t)\le dB^2\), since \(\sum_i g_{t,i}\le dB\). Enumerating \(J\) to this cutoff is a complete source if every resulting gap is also searched. A smaller cutoff gives a checkable list of candidates whose coverage needs a separate argument. Negating a norm amounts to multiplying its supplier by \(\zeta\), which preserves \(I\) and \(q\), so a single sign representative suffices for minimum search.

The source has its own cost. For a basis Gram \(A_J\) and cutoff \(U\), a direct exact enumeration takes at most \(\operatorname{poly}(S,\log(2+U))\prod_j(1+2\lfloor\sqrt{U(A_J^{-1})_{jj}}\rfloor)\) operations by bounding each integer coordinate. Integral basis reduction and triangular pruning can improve it. The field \(E\) generally lacks the scalar \(\zeta^2\) required by the lower-field oracle. Indeed, with \(u=\zeta-\zeta^{-1}\) one has \(R=O_E\oplus\zeta O_E\) from \(\zeta^2=u\zeta+1\) and \(\mathbb Z[u]=O_E\). The coefficient of \(\zeta\) in \(i\) is \(2i/(\zeta+\zeta^{-1})\), of \(E\)-valuation \(n/2-1\) at the unique dyadic prime and zero elsewhere. Hence \([R:O_E[i]]=2^{n/2-1}\).

## Recovering the second norm from the first

Put \(A=N_{K/F}(I)\). Each complementary norm \(t\) supplies the exact value \(u=t\bar t\in G\) required of a standard norm \(s=v\sigma(v)\), namely \(s\bar s=u\). One way to obtain **all** such \(s\in A\) uses the ideal \(L=(u)/(A\bar A)\) of \(O_F\). Discard nonintegral \(L\). Factor \(L\) and list the integral \(B\) satisfying \(B\bar B=L\). A conjugation-fixed prime must have even valuation and gives one choice. At a conjugate pair of common valuation \(a\), distribute the exponents as \(b,a-b\) for \(0\le b\le a\). For each \(B\) test \(AB\) for a generator \(s\) of absolute square \(u\), then include all its root-of-unity multiples. Completeness follows by taking \(B=(s)/A\). This costs one factorization, \(\prod(a+1)\) polynomial-time generator tests, and at most \(n\prod(a+1)\) outputs per distinct \(u\), with the product over conjugate pairs. The allocation count is an input-dependent cost. [Prescribed-generator theorem](https://arxiv.org/pdf/1706.07373)

Alternatively, for complementary norms generated through a common source cutoff, enumerate \(A\) once through that cutoff using \(Q_A(s)=[F:\mathbb Q]^{-1}\operatorname{Tr}_{F/\mathbb Q}(\alpha\rho(\alpha)s\bar s)\). Equality \(s\bar s=t\bar t\) implies \(Q_A(s)=Q_J(t)\). Indexing the two lists by their exact absolute squares finds all partners. For each recovered Hermitian value \(h\), solve \(v^2=(h/\alpha)s/\bar t\) in \(K\), then check original membership, energy and both norms. This gives explicit words with no call to half-field SVP. A single sign of \(t\) suffices to recover complete scalar orbits by rotation. The enumeration pays for both shells, all linked pairs and their field-root trials.

## The same norm source can require different answers

There are polynomial-bit canonical unimodular inputs of arbitrarily large degree \(n\) with \(J=O_E\), \(\min Q_J=1\), and **zero reconstruction gap for every minimizing norm**, on which every such norm has \(Q_J(t)\ge c n^2\) for an absolute \(c>0\). Even if arbitrary candidate lists may depend on the whole source ideal and source Gram, their size must be at least \(e^{-O(n)}n^{n/8}\) to cover this family.

Take a canonical fractional ideal \(B\) of \(O_F\) with \(B\bar B=O_F\), extend \(I=BR\), and use \(\alpha=1\). Since \(\rho\) restricts to ordinary conjugation on \(F\), one gets \(I\rho I=R\). All these inputs have the identical norm source \(O_E\) in the coefficient metric. Its minimum is one since \(O_E\subset R\) and \(1\in O_E\). The even and odd powers are orthogonal, giving \(I=B\oplus\zeta B\) as Euclidean lattices. Every minimizing word is therefore \(y\) or \(\zeta y\) for some shortest \(y\in B\). Its norm \(t\) is \(y\bar y\) or \(-y\bar y\), respectively. Consequently \(A(t)=\mu(B)=q(v)\), the gap is exactly zero, and \(Q_J(t)\ge\mu(B)^2\) by Jensen's inequality. At \(m=[F:\mathbb Q]=n/2\) the class-counting theorem gives \(\mu(B)\ge c_0 m\) outside a fraction \(e^{-\Omega(m)}\) of the canonical unimodular classes. Representatives can be chosen with polynomial input length. Thus even a cutoff \(o(n^2)\min Q_J\) misses every minimizing norm on this subfamily. [Metric-uniform class bound](IDEAL_CLASS_MINIMUM.md)

For the list-size claim every such \(B\) has \(\mu(B)\le m\). A fixed minimizing \(t\), up to sign, has absolute norm in \(F\) at most \(m^m\) by AM–GM. The integral cofactor \(A=(y)B^{-1}\) satisfies \(A\bar A=(t)\). Each divisor \(A\) determines the class of \(B\). The number of divisors is at most \(e^{O(m)}\), since every odd prime ideal has norm at least \(2m+1\) and there is one prime over two. There are \(h^-(F)=m^{m/4}e^{O(m)}\) canonical classes by oddness of the class numbers and the relative class number formula. Dividing proves the lower bound, even after restricting to the classes of large minimum above. More generally, if \(b\) bits from the original input select among lists of size \(L\) for this source, coverage requires \(b+\log_2 L\ge(n/8)\log_2 n-O(n)\). On this family direct restriction to the standard even block solves the parent. The obstruction concerns norm selection after retaining only the source data. [Class formula and divisor bound](SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor)

Keeping both lower norm ideals retains more information. For every canonical \(I\) with \(I\bar I=R\), extend \(N_{K/F}I\) and \(N_{K/E}I\) back to \(K\). Their product is
\[
       (I\sigma I)(I\rho I)=I^2 \,\sigma(I\bar I)=I^2.
\]
The two lower ideals therefore determine \(I\) exactly by the unique ideal square root. The same decomposition holds at class level. On the odd group \(\mathcal H=(1-j)\mathrm{Cl}(K)\), where \(j\) is complex conjugation, \(\rho\) acts as minus \(\sigma\) in additive notation. The \(\sigma\)-fixed part is the extension of the minus classes of \(F\), and the \(\rho\)-fixed part is the extension of the minus classes of \(E\), by norm and odd-order squaring. These are complementary subgroups. The pair of norm maps gives an isomorphism from \(\mathcal H\) to their two lower minus class groups. The preceding one-source list-size bound allows such a joint reconstruction. [Class-group calculation](SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor)

## Exact finite replay

Both inputs use \(I=CR\) with \(C=I\cap E\), so \(J=C^2\). The replay generates all norm sign pairs through \(2\min Q_J\) from an integral basis of \(J\). It obtains its parent incumbent from the fixed child \(C\). For these metrics \(\alpha\in G\) and \(I\bar I\subseteq R\), so \(H\in\alpha O_G\). Exact field Newton iteration gives an embeddingwise lower bound for \(g_t\). Conservative rational rounding in the real cosine basis gives a center \(c\le g_t\). Every eligible trace then lies in the ball of squared radius \(d(B-A_{\rm tr}(c))^2\) about \(c\), where \(A_{\rm tr}(c)=d^{-1}\operatorname{Tr}(c)\). This follows by squaring the nonnegative embedding differences and using their sum. The replay enumerates this ball by rational triangular decomposition and integer square roots. It checks a necessary split-prime square condition, solves the remaining quadratic in \(G\), constructs the \(F\)-lines and compares their exact minima. An independent enumeration of the entire parent minimum shell verifies the results. [Executable PARI/GP replay](../code/experiments/complementary_norm_lift.gp)

| Parent degree | \(\min Q_J\) | Source cutoff | Generated norm sign pairs | \(F\)-lines | Fixed child minimum | Selected and verified parent minimum | Parent minimizers |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 19 | 38 | 4 | 3 | 5 | 5 | 16 |
| 32 | 3527 | 7054 | 256 | 40 | 107 | 105 | 128 |

The independent square-root branch generates the standard norms at the same cutoff and retains the pairs whose absolute squares agree. The pair count uses one sign for \(t\) and every signed \(s\). For root trials the replay groups \(s\) under multiplication by \(\zeta^4\), induced by parent rotations preserving \(t\). After checking the roots it restores their full parent scalar orbits. The recovered sets of original vectors agree exactly with the independently enumerated parent minimum shells.

| Degree | Generated standard norms \(s\) | Complementary sign pairs with a partner | Linked \((t,s)\) pairs | Minimum from field roots | Minimizers from field roots |
|---:|---:|---:|---:|---:|---:|
| 8 | 32 | 4 | 32 | 5 | 16 |
| 32 | 96,832 | 83 | 5,344 | 105 | 128 |

In degree eight, take \(P_a=(17,\zeta-a)\), \(I=P_3P_{11}\) and \(\alpha=1\). The unique winning norm up to sign has source energy 33. In degree 32, take \(P_a=(193,\zeta-a)\) and \(I=P_{94}P_{39}/(P_{154}P_{99})\). For \(c_j=\zeta^{2j}+\zeta^{-2j}\), set
\[
 \beta=-6+c_1-2c_2-2c_3+c_4+2c_6+c_7,\qquad \alpha=1+\beta^2 .
\]
All 128 minimizing words again give one norm up to sign, of source energy 6559. Thus every shortest norm of \(J\) misses every minimizing word, and all root rotates of the fixed child have energy at least 107. Enumerating the displayed larger source shell and reconstructing its standard half-field lines reaches 105. The factor-two source cutoff is verified on these two inputs. A uniform way to acquire a covered norm in the requested time remains open.
