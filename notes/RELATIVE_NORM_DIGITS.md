# Recovering a mixed word from three dyadic digits of its relative norm

Let \(n=2m\ge4\) be a power of two, \(K=\mathbf Q(X)\) with \(X\) of order \(2n\), \(F=\mathbf Q(Y)\) with \(Y=X^2\), \(R=\mathbf Z[X]\) and \(S=\mathbf Z[Y]\). Write \(\tau X=-X\), \(\pi=1-X\), \(\lambda=1-Y\), \(i=X^m\). Let \(P\) be the kernel of evaluation at a primitive root \(\omega\bmod p\) for an odd split prime \(p\). The energy is \(q(f)=\sum_jf_j^2\). A reading is a coefficient vector in \(S/8S\) for the relative norm
\[
 N(f)=f\tau f=u^2-Yv^2,\qquad f=u+Xv.
\]
A correct reading can recover a mixed minimum even when the source word has a different exact relative norm.

## The norm on the dyadic residue tree

The **original reading modulo four** determines all possible coefficient parities \(f\bmod2R\) in polynomial time. This needs no valuation or global-minimum promise. Write \(v_\pi,v_\lambda\) for the dyadic valuations normalized in their respective fields. Then \(v_\pi(2)=n\), \(v_\lambda(2)=m\), \(v_\pi|_F=2v_\lambda\), \(N(\pi)=\lambda\), and \(v_\lambda(Nx)=v_\pi(x)\). For \(1\le j<n\) the map
\[
        R/\pi^j R\longrightarrow S/\lambda^j S,\qquad f\longmapsto N(f)
\]
is a bijection. At \(j=n\) it is still injective on nonunits. Unit fibers have either zero or two elements, the latter being complementary \(n\)-bit coefficient words.

To prove it, let \(\epsilon=\pi^l u\), \(l>0\), with \(u\) a dyadic unit. We have \(\tau u/u\equiv1\bmod\pi^n\) because \(\tau X=-X\). Also \(\tau\pi/\pi-1=2X/(1-X)\) has valuation \(n-1\). Hence \(v_\pi(\tau\epsilon-\epsilon)\ge l+n-1\); equality holds for odd \(l\) by the binomial expansion and the stricter bound for \(u\). Replacing the difference by the trace gives the same statement since \(v_\pi(2\epsilon)=l+n\). Therefore \(N(1+\epsilon)-1=\mathrm{Tr}(\epsilon)+N(\epsilon)\) has \(\lambda\)-valuation exactly \(l\) if \(l<n-1\), and at least \(\min(l,\lceil(n+l-1)/2\rceil)\) always.

Set \(k=v_\pi(f-g)\). If \(v_\pi(f)\ne v_\pi(g)\), the two norms have different valuations and \(v_\lambda(Nf-Ng)=k\). Otherwise put \(a=v_\pi(g)=v_\pi(f)\). Distinct nonzero residues at the same valuation differ at a deeper position since the residue field is binary, so \(k>a\). Apply the preceding estimate to \(f/g=1+\epsilon\), \(l=k-a\), and add \(a\) to the result. Thus \(v_\lambda(Nf-Ng)=k\) for \(k<n-1\), also for \(k=n-1\) with nonunits, and it is at least \(n\) whenever \(k\ge n\). For units with \(k=n-1\), \(l=n-1\) is odd. The trace and norm terms both have \(\pi\)-valuation \(2n-2\) and their leading residues cancel in characteristic two. Their sum lies in \(F\), so its \(\lambda\)-valuation is at least \(n\). The case of a zero input follows directly from \(v_\lambda(Nx)=v_\pi(x)\).

The two rings at depth \(j\) have the same cardinality \(2^j\), proving the bijection and the final branching rule. The last digit increment \(\pi^{n-1}\bmod 2R\) has all physical coefficients one by the binomial formula modulo two. Through energy \(B<n/2\), at most one of the two complementary parities is affordable.

Start at zero; at level \(j=0,\ldots,n-2\) choose the unique prefix \(f_j\) or \(f_j+\pi^j\) with the required norm modulo \(\lambda^{j+1}\). Test both children at \(j=n-1\). Thus at most \(n+1\) norm evaluations suffice with one check at each bijective level. For a difference \(h=z-N(f_j)\) known to be divisible by \(\lambda^j\), its next digit is the parity of the sum of the coefficients of \(h/\lambda^j\). The latter can be tested by precomputing the coefficient-sum row for multiplication by \((2/\lambda)^j=(1+Y+\cdots+Y^{m-1})^j\) modulo \(Y^m+1\), dividing its scalar product with \(h\) by \(2^j\). Row entries need only be stored modulo \(2^{j+1}\).

Consequently a list of candidate low readings mod four for a minimum is polynomial-time interchangeable with a list of physical parity words for that minimum, with at most a factor of two in list size. In the reverse direction, evaluate the norm of any binary representative of each listed parity. When \(B<n/2\) there is at most one affordable parity per reading. The third digit supplies independent sign equations.

## Linear sign recovery and affine readings

Let \(e\) be a recovered parity, \(w\) its binary Hamming weight and \(B\) the original energy cap. Discard \(w>B\). Apart from at most \(D=\lfloor(B-w)/4\rfloor\) exceptional sites, all odd digits are signed ones and all even digits are zero. Enumerate exceptional sites, their magnitudes through \(\sqrt B\), and the signs of the nonzero even digits. A nonzero even digit costs at least four extra and an odd digit of magnitude at least three costs at least eight. This takes at most \((2n(1+\sqrt B))^{O(1+D)}\) operations.

For a resulting base \(a=u+Xv\), with positive odd magnitudes, flip signs on a subset of its odd sites by writing \(a+2t\), with \(t_j=-a_j\) on that subset and zero elsewhere. For \(t=c+Xd\),
\[
 (N(a+2t)-N(a))/4=uc-Yvd+c^2-Yd^2
       \equiv uc+Yvd+c^2+Yd^2\pmod{2S}.
\]
The last map is binary linear. Reject a mismatch mod four. Solve this binary system for all physical signs. When the allowed high reading belongs to an affine binary space, first reduce the output columns and target modulo the direction of that space. Enumerate only the \(2^k\) physical sign vectors left by the system, where \(k\) is its computed nullity. Verify actual native membership and energy. All readings sharing \(z\bmod 4S\) yield exactly the same at most two parities. Each supplied binary affine family of high bits can therefore be processed jointly from its basis. A finite list may be grouped by its residue mod four and replaced by the high-bit affine hull in each group. This covers all supplied readings and may return additional verified words.

At polylogarithmic \(D,k,\log B\) the work per written reading or group is quasipolynomial, including the exceptional-site branches. More generally the displayed enumeration bound is multiplied by \(2^k\) and polynomial arithmetic costs. Neither a universal high-bit nullity bound nor a universal source of useful readings is known.

## What the lower prime determines

Every true label \(z=N(f)\) belongs to \(\mathfrak q=P\cap S\) and satisfies \(m^{-1}\sum_\sigma|\sigma z|\le q(f)\) by Cauchy–Schwarz. On the dense native family \(p\asymp2^{n/4}\), **every** class mod \(8S\) has an integral representative in \(\mathfrak q\) satisfying that bound through the true minimum \(\mu(P)\ge cn\) for all sufficiently large \(n\). Coprimality gives surjectivity onto \(S/8S\). The coefficient dual of \(8\mathfrak q\) is semistable by its irreducible scalar action, with normalized determinant \(p^{-1/m}/8\) bounded below. Reverse Minkowski and the discrete Gaussian tail give covering radius \(O(\sqrt m\log m)\). Thus each class contains a word of this Euclidean length, which bounds the mean absolute embedding value by Parseval. The lower-prime and Archimedean tests alone leave the selection cost unpaid. [Regev and Stephens-Davidowitz, reverse Minkowski and the covering radius](https://annals.math.princeton.edu/2024/199-1/p01)

## Replays

The blind degree-16 replay takes \(p=673,\omega=118\). Its six native LLL rows strictly longer than the least row have energy five. With two distinct such rows \(a,b\), form \(a+cX^jb\) for \(1\le c\le3\); retain only sources whose energy exceeds the LLL incumbent. The 1,418 distinct retained sources give 620 distinct readings. After parity and energy filtering there are 32 groups and 51 sign tests. One energy-32 source gives a minimum of four from four sign tests on its single reading. Its exact relative norm differs from that of the answer. The original LLL basis already contains a minimum, and the fixture and source menu were selected after trials. Independent exact enumeration excludes energies through three.

The supplied-reading controls take the norm mod eight of a known minimum. On the degree-128 mixed control the candidate parity weights are five and 123. The weight-five system retains four sign words and two native antipodes. On \((64,67073,1266)\) the unique parity has weight four, again giving four sign words and two native antipodes. These controls measure decoding conditional on the supplied reading. [Exact replay](../code/experiments/relative_norm_digits.py)

A lower-prime anchor and circular units also supply readings without a native source word. On a degree-16 input they improve the native reduced basis from ten to eight. [Lower-prime unit orbit](LOWER_PRIME_NORM_ORBIT.md)
