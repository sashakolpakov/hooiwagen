# Recovering split-prime orientations from a factor-two gap on neighboring ideals

A family of canonical unitary ideals has the same entire first shell in its displayed coordinates and distinct ordinary classes. From a transported input, one numerical comparison per variable prime recovers its class in the family and then every shortest word. Each comparison is between squared minima \(E\) and at least \(2E\), on an index-\(p\) subideal of the **actual input**. The reduction is classical and polynomial, conditional on those comparisons. There is no assumed algorithm for making them at unrestricted normalized minimum.

The two protected evaluation windows and the common-shell rigidity argument come from the earlier switch-shell papers. Here the windows protect the ball through \(2E\). The orientation becomes visible upon taking the first shell of a neighboring **source** ideal. The exact-shortness test in a candidate cofactor ideal has a different outcome on the same examples. [Vandermonde switch shells](../../VANDERMONDE_SWITCH_SHELLS.md) · [Canonical first-profile allocations](CANONICAL_SHORTEST_PROFILE_WITH_MANY_ALLOCATIONS.md) · [Earlier candidate-twist test](SHORTEST_PROFILE_ALLOCATION_AUDIT.md)

## The two source minima

Write \(K= \mathbf Q(\zeta_{2n})\), \(F=\mathbf Q(\zeta_{2d})\), \(R=O_K\), \(e=n/d\), for dyadic \(d\mid n\), and put \(q_0(x)=\operatorname{Tr}_{K/\mathbf Q}(x\bar x)/n\). Use the same normalized trace over \(F\). Take a prime \(p\equiv1\bmod 2n\) and one prime \(Q\mid p\) in \(F\), distinct from \(\bar Q\). Number the primes \(P_j\) of \(K\) over \(Q\) by the evaluation roots \(r_0\delta^j\), where \(\delta\) has order \(e\). The conjugate sites have evaluation roots \(r_0^{-1}\delta^{-j}\). Put
\[
 I_S=\prod_{j\in S} P_j/\bar P_j,\qquad E=\mu(Q,q_0).
\]
Require \(S\) to contain one known run of \(W\) consecutive indices and to avoid a disjoint run of the same length. All other bits are free. The numerical conditions are
\[
 2W\le e,\qquad W\ge 2E p^{2/d},\qquad p^{4/d}>2E.                 \tag{1}
\]

The inclusions \(QR\subset I_S\subset\bar Q^{-1}R\) imply that each coefficient \(x_k\) in \(x=\sum_{k<e}\zeta_{2n}^k x_k\in I_S\) belongs to \(\bar Q^{-1}\). The relative power basis is orthogonal, so \(q_0(x)=\sum_k q_0(x_k)\). Every nonzero \(x_k\) costs at least \(p^{-2/d}\) by AM–GM and integrality of \((x_k)\bar Q\). Thus \(q_0(x)\le2E\) permits at most \(W\) nonzero coefficients. At \(Q\), the reductions of the \(x_k\) give a Fourier sum vanishing on the contained run. At \(\bar Q\), use the reductions of \(p x_k\), whose Fourier sum vanishes on the avoided run because \(x\) is integral at those upper sites. A Fourier sum with at most \(W\) terms which vanishes on \(W\) consecutive sites is zero in every coefficient by the Vandermonde determinant. The two conclusions give \(x_k\in Q\) at all sites. Consequently the original and lower extended ideals have identical closed balls through \(2E\).

Every nonzero \(x\) of grade strictly below \(2E\) therefore has precisely one packet, \(x=\zeta_{2n}^k z\) with \(0\ne z\in Q\). It has \(v_Q(z)=1\) and \(v_{\bar Q}(z)=0\), since either an extra \(Q\) or a \(\bar Q\) factor would give \(q_0(z)\ge p^{4/d}>2E\). In particular the complete first shell is the union of the \(e\) rotations of \(\operatorname{Min}(Q)\) in these packets. For each \(j\),
\[
    \mu(P_j I_S,q_0)=E\quad (j\notin S),\qquad
    \mu(P_j I_S,q_0)\ge 2E\quad (j\in S).                         \tag{2}
\]
In the first case a lower first word has the one extra \(P_j\) valuation. In the second case membership would require valuation at least two, which all words below \(2E\) fail.

For a promised transported input \(I=v I_S\) with invariant weight \(\alpha\) and \(\alpha v\bar v=s\in\mathbf Q_{>0}\), compare \(\mu(P_j I,q_\alpha)\) with \(sE\) and \(2sE\). Here \(s=g(I,q_\alpha)\) is determined by the input Gram because \(I_S\bar I_S=R\). This includes canonical presentations with \(v\bar v=1\). If only a Gram and its mark are supplied, rational linear algebra with a marked orbit and the trace pairing gives a field chart and \(\alpha\). Each product \(P_j I\) and its restricted original Gram is computed by HNF. All \(e-2W\) variable queries can be made at once. A value in \([\mu,\lambda\mu]\) for a fixed \(\lambda<2\) suffices on squared grades. An exact decision oracle distinguishing the two promised cases also suffices. A correctly returned orientation tuple gives \(I_S\). Prescribed generation on \(I/I_S\) with absolute square \(s/\alpha\) computes \(v\) up to a root of unity. Verify both identities and return \(v\bigcup_{k<e}\zeta_{2n}^k\operatorname{Min}(Q)\), which includes all ties. These arithmetic operations have polynomial cost in the written input for fixed \(d\) and polynomial \(p\). The oracle is used solely on the displayed source neighbors, and its cost is additional. None of the arithmetic requires a transported shortest word as input.

For every sufficiently large dyadic \(n\), choose a completely split \(p\le n^L\) with the fixed effective Linnik exponent \(L\), and a fixed dyadic \(d>4L\). The minimum \(p^{2/d}\le E\le d p^{2/d}\) is computable by ordinary fixed-dimensional SVP. Taking \(W=\lceil2E p^{2/d}\rceil=o(e)\) satisfies (1) eventually. The root and prime ideals may be constructed by a polynomial scan; the exact comparisons in (1) are rational-power comparisons. Thus there are \(2^{e-2W}=2^{\Theta_d(n)}\) inputs in these coordinates, at determinant-normalized first grade \(E\ge(2n+1)^{2/d}\). If the fixed field and prime are unreported, one may try the bounded degrees, all such primes and roots and verify the resulting model when the numerical oracle has bounded running time on off-promise trials. The stated nonadaptive promise reduction by itself takes the field, prime and guards as given. [Prime supply](../../SPLIT_FIBER_CLASS_DECODING.md#many-distinct-indecomposable-classes-at-bounded-energy) · [Prescribed generator algorithm](https://arxiv.org/abs/1706.07373)

## What the candidate spectra and class amplitudes see

Fix a common lower first word \(z\) and its profile \(h=z\bar z\). For every allowed mask \(S\), \(C_S=(z)/I_S\) is integral and \(C_S\bar C_S=(h)\). Its valuations on the \(p\)-sites are \((1,0)\) when \(j\notin S\) and \((0,1)\) otherwise. No other rational-prime choices change with \(S\). All the lattices \((C_S^{-1},q_h)\) have the same literal first shell and the same ball through \(2E\), because multiplication by the fixed \(z\) identifies them with the \(I_S\). Any test which asks whether an element of \(C_S^{-1}\) improves on \(1\) accepts all these orientations. The classes of the \(I_S\) are nevertheless distinct. A principal quotient of two unitary ideals has a norm-one generator, using that totally positive units of \(F_K=K^+\) are squares. This generator would permute the common finite nonzero first shell. A power would fix a nonzero element, so the generator is a root of unity and the two ideals coincide. Each class is nonprincipal when \(E>1\). [Unit signatures and class test](../../ALLOCATION_BRANCH_WIDTH.md#the-finite-group-on-the-supplied-support)

There is a quantitative limitation for class-group transforms that seek the target by a translated amplitude. Put \(k=e-2W\) and let \(\mathcal T\) be the \(2^k\) distinct target classes obtained by varying the mask. If the admissible normalized class-amplitude vectors before translation belong to one complex subspace \(V\), then
\[
 \sum_{t\in\mathcal T}\ \sup_{\substack{f\in V\\\|f\|_2=1}}
               |f(t)|^2
 \ \le\ \sum_{t\in\mathcal T}\|\operatorname{pr}_V{\bf e}_t\|^2
 \ \le\ \dim V .
\]
This includes arbitrary target-selected linear combinations within \(V\) and Fourier-side translations by the target character. A quasipolynomial-dimensional family of such kernels can assign only exponentially small target mass on some of these attained first profiles. The estimate concerns this particular use of amplitudes. The numerical neighbors in (2) use the actual input lattice and give a different observation.

## A degree-4096 example

Take \(d=16,\ n=4096,\ e=256,\ p=65537\), \(Y=\zeta_{32}\), and \(Q=(p,Y-2)=(2-Y)\). Indeed \(2^{16}+1=p\), so \(2\bmod p\) has order \(32\) and \(2-Y\) has norm \(p\). Here \(E=5\). Every nonzero integral coefficient word of grade at most four is either a single signed double digit or a signed sum of distinct powers of \(Y\). Its evaluation at \(2\) is nonzero modulo \(p\); for distinct signed digits the highest power dominates and the absolute value is at most \(65535\). The word \(2-Y\) attains five and its profile is \(5-2(Y+Y^{-1})\). In fact the entire lower shell consists of its 32 rotations. Five distinct signed digits also give a nonzero value; a double and a single digit must occupy adjacent powers to cancel, including the wrap \(2Y^{15}+1\).

There is ample room for two runs of \(W=41\), since \(10p^{1/8}<41\) and \(p^{1/4}>16\). All \(2^{174}\) masks therefore have exactly 8192 first words at grade five. On each of the 174 variable primes, (2) gives grade five or at least ten, with the same two alternatives on every unitary transport.
