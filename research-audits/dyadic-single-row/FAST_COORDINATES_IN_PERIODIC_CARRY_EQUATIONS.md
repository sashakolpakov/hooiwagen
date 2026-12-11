# Exact cyclic residue minimization using the largest coefficients of a periodic recurrence

Let \(N=rn\), where \(n\ge2\) is dyadic. Consider the cyclic cube
\[
       V=\mathbb Z^N+\mathbb Z u/q,\qquad
       u_{j,i}=a_j t^i\pmod q,\qquad t^n=-1\pmod q ,
\]
with odd \(q>1\) and unit \(a_j,t\) modulo \(q\). We minimize the ordinary squared coefficient norm on nonzero residue classes, equivalently the squared norm of the centered lift from a nonzero label. For ordinary SVP also compare an integer axis. The existing reduction makes every minimum occur in a nonzero class and gives its original-word inverse. [Cyclic cube](SAME_RANK_CYCLIC_CUBE.md) · [Unit amplitudes](POLYNOMIAL_BIT_PATH_CHARTS.md)

Order the sites by period, interleaving the \(r\) tracks. The last site wraps to the negative of the first. A change of track order, independent cyclic rotations of tracks, and a common odd Galois stride are signed permutations of ordinary coordinates. One can try all of these with \((2n)^{O(r)}r!\) trials. They preserve the score. Write \(S\) for the signed successor in a chosen ordering.

## A verifiable sparse search

Suppose the written taps admit the periodic equations
\[
             (Tx)_i=b_i x_i-c_i(Sx)_i,\qquad Tu=0\pmod q,
             \qquad b_i>|c_i|\ge1,
\]
where the integers \(b_i,c_i\) repeat every \(r\) sites. Then \(TV\subseteq\mathbb Z^N\). Set \(M=\max b_i\), \(\rho=\max |c_i|/b_i<1\), and let \(F\) consist of the \(n\) positions of any track with \(b_i=M\). The determinant is \(D=\prod_i b_i+\prod_i c_i>0\), since the seam has a minus and the period repeats an even number of times. The index of \(TV\) in \(\mathbb Z^N\) is \(D/q\). Write \(P_F\) for the coordinate inclusion on \(F\). Directly from \(T=\operatorname{diag}(b_i)(I-\operatorname{diag}(c_i/b_i)S)\) we have
\[
       \|T\|\le (1+\rho)M,\qquad
       \|T^{-1}P_F\|\le \frac{1}{(1-\rho)M}.
\]
The latter estimate only uses the inverse on the selected coordinates. These two estimates can stay useful when the full condition number tends to infinity.

For \(1\le s\le n\), assume
\[
    \binom ns > |\operatorname{im}(\mathbb Z^F\longrightarrow\mathbb Z^N/TV)|.
\]
The order on the right is computed by HNF and is at most \(D/q\). Two weight-\(s\) binary words on \(F\) then give a nonzero difference \(z\in TV\), with squared norm at most \(2s\). This difference lies outside \(T\mathbb Z^N\). Indeed if \(z=Tw\) with \(w\) integral and \(\|Tw\|_\infty\le1\), choose a largest \(|w_i|=K>0\). The inequality \(1\ge(b_i-|c_i|)K\) forces \(K=1\), forces the next coordinate to have magnitude one, and forces the two signed terms to align before subtraction. Propagating at every site would require positive product of the relative signs around the cycle. This product is negative because of the seam and the even number of repetitions. Hence no such nonzero integral \(w\) exists.

Consequently a physical nonzero-label word costs at most \(2s/[(1-\rho)M]^2\). For **every** shortest nonzero-label word \(x\), its integer vector \(Tx\) satisfies
\[
            \|Tx\|^2\le d_0=2s\left(\frac{1+\rho}{1-\rho}\right)^2.
\]
Enumerate integral vectors through \(\lfloor d_0\rfloor\), check \(TV\setminus T\mathbb Z^N\) by HNF, invert \(T\), and compare the physical costs exactly. Every minimum is included. The list costs \((2N+1)^{O(1+d_0)}\operatorname{poly}(\text{written bits})\), since an integer vector of squared norm at most \(d\) is a sum of at most \(d\) signed units. The algorithm needs no collision witness. This extends the single-track complement calculation to a joint map whose estimates can depend on just one input track. [Unary complement and verified carry balls](PATH_RADIX_COMPLEMENT.md)

An independent test works at any index. Enumerate to a chosen integer budget \(d\). If a verified nonzero-label word of squared cost \(U\) satisfies \(\|T\|^2 U<d+1\), all minima are in the list. An exact rational positive-semidefinite test, or the upper bound above, suffices. A non-strict inequality suffices to recover one winner. The test can use an incumbent produced directly from an input label.

There is a uniform limitation on this certificate, even if the recurrence is found adaptively. For **any** nonsingular square integer map \(T\) with \(TV\subseteq\mathbb Z^N\), put \(h=[\mathbb Z^N:TV]\). The squared determinant scale of \(V\) is \(g=q^{-2/N}\) and \(\|T\|^2\ge|\det T|^{2/N}=(qh)^{2/N}\). If the physical ordinary squared minimum is \(\mu\), then \(\|T\|^2 U\ge h^{2/N}\mu/g\) for every nonzero incumbent. Consequently this uniform upper-norm test at a logarithmic carry budget cannot certify a lattice with \(\mu/g\) linear in \(N\). Such unary inputs occur, and the near-isometric coefficient and cyclic reductions preserve their order of growth. An optimizer exploiting the direction of each carry may use a different certificate. [Canonical classes with large minimum](../../IDEAL_CLASS_MINIMUM.md) · [Acquired graph sections and exact full-modulus winners](CYCLIC_RESIDUE_MINIMA_FROM_TWO_SITE_RELATIONS_AND_MIXED_RADICES.md)

## Finding the equations from the taps

Set a prospective complement bound \(H\), for example \(H=\binom ns\) with \(s=O(\log n)\). In each ordering compute a shortest nonzero Euclidean vector in the two-dimensional congruence lattice \(b u_i=c (Su)_i\bmod q\) for each of the \(r\) transitions, including the transition to the next period. Its index is \(q\) because the taps are units. For a promised passing system with \(D/q\le H\), every \(b_i\le(qH)^{1/n}\) by periodicity and positivity of the two determinant terms. The squared length of its pair is at most \(2(qH)^{2/n}\). When this is less than \(q\), its determinant against the computed shortest pair has magnitude less than \(q\) and is divisible by \(q\). The two are collinear. The shortest vector generates the intersection of its line with the congruence lattice, even for composite \(q\). Orient it to make \(b_i>0\). Replacing all pairs in this way preserves their ratios, weakly reduces the complement, and still gives a maximal track repeated at \(n\) sites. Thus a promise \(D/q<\binom ns\) with the displayed budget passes after acquisition. A promise on only the projected image size can instead be checked on any acquired system; the collinearity proof has used the full complement.

If \(2(qH)^{2/n}\ge q\) and \(n\ge4\), then \(q^{n-2}\le2^nH^2\); scanning \(q\) is affordable at the stated \(H\). For bounded \(n,r\), fixed-dimensional SVP handles the ordinary problem. A shortest nonzero label is also found in fixed dimension by exact CVP in all cosets of \(2V\) in \(V\): if a least nonintegral \(x\) had a cheaper representative \(y\) in its coset, both \((x\pm y)/2\in V\) would be shorter and at least one would be nonintegral. The same argument excludes equal lengths unless \(y=\pm x\). For the large-complement incumbent test, candidate maps can also be proposed by the same planar Gauss calls and verified directly. At every stage a failed candidate incurs only its assigned budget.

## A growing family with exponential complement and unbounded condition number

Here the large-complement test succeeds using the marked taps themselves. Let \(n=2^{4j+1}\), so \(n=2\bmod5\), and take an even integer \(v\ge4\) in binary. Set \(M=v^2/2\) and use five periodic radices
\[
       (m_1,m_2,m_3,m_4,m_5)=(2,v,M,2,M).
\]
Their product is \(t=v^5\). Put \(h=v^n+1\), \(D=t^n+1\), and \(q=D/h\). The integer \(q\) is odd. The five track starts are the partial products before each radix, beginning with one. Thus in period order each tap is the preceding tap times its radix, including the signed seam, and \(t^n=-1\bmod q\). The equations with \(b_i=m_i,c_i=1\) can be recovered by modular division at each successive pair of taps: every \(m_i\) is its positive least residue, since \(M<q\). No winning word needs to be supplied. The full complement is \(h\). As \(v\) increases the condition number tends to infinity, since \(\|T\|\ge M\) while \(\|T e_i\|=\sqrt{5}\) for a column at a radix two.

Number the edges from \(1\) to \(N=5n\). Choose as a comparison integer vector \(z\) the two unit entries at edges \(N-n\) and \(N\). Both are at a largest radix. Solving the recurrence \(x_{i+1}=m_i x_i-z_i\), \(x_{N+1}=-x_1\), gives
\[
      x_1=\frac{1+\prod_{i=N-n+1}^N m_i}{D}
          =\frac{1+v^n}{D}=\frac1q .
\]
The last \(n\) radices consist of full periods and the two radices \((2,M)\) of product \(v^2\). Every coordinate therefore has the required residue for label one, and \(T^{-1}z\in V\setminus\mathbb Z^N\). As \(\rho=1/2\), its squared norm is at most \(8/M^2\). Here \(\|T\|\le M+1\), so every winner has integral carry of squared norm at most \(8(1+1/M)^2\le 81/8<11\). Enumeration through ten gives the exact complete first shell in deterministic polynomial time. One can run the test simply by centering label one to obtain \(U\); centering can only reduce the squared norm of the comparison word. The lower bound \(q\ge v^{4n}/2\) follows from \((w^5+1)/(w+1)\ge w^4/2\) for \(w=v^n\ge1\). Thus neither a label scan nor a scan of the full complement has this complexity. These are structured residue inputs; the universal reduction has no proved bound on the carry norm of its outputs.
