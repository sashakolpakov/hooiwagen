# Choosing a residue family from the digits of a dyadic multiplier

Alexander Kolpakov

For an ordinary binary parity check \(A\) with at least one column, write \(C=\ker_{\mathbb F_2}A\) and \(L=\{z\in\mathbb Z^N:Az=0\bmod2\}\). In the coefficient Euclidean norm the squared minimum is \(\min(4,d_H(C))\), with \(d_H(0)=+\infty\). A nonzero binary residue costs at least its Hamming weight and its \(0/1\) lift attains that weight. The cheapest nonzero even word has cost four. Thus checking dependencies of one, two or three columns suffices. For instance the three columns \(10,01,11\) give minimum three, so row reduction cannot guarantee norm one or \(\sqrt2\). The negacyclic graph with \(H=1\bmod2R\) is a particular binary code with minimum two.

## A penultimate minimum can lose every lift

Work in \(R=\mathbb Z[X]/(X^n+1)\). Take any dyadic \(n\ge2\), any \(Q=2^e\ge4\), and \(P=1+X+\cdots+X^{n-1}\). The multipliers \(1\) and \(H=1+(Q/2)P\) agree at every proper level of the tower. For \(H\), the penultimate graph \(y=x\bmod (Q/2)R\) has squared minimum two. Each minimizing residue puts one odd entry at the same site in both arms. At modulus \(Q\) a word of grade two would have to be a signed unit at this site in each arm, since \(H=1\bmod2R\). Multiplication by \(H\) gives a nonzero entry \(Q/2\bmod Q\) at every other site, ruling this out. Every grade is even, and \(P(1+X)=2(X+\cdots+X^{n-1})\) shows that \((1+X,1+X)\) attains grade four. Every lift of a penultimate minimizing residue has exactly one odd entry in each arm. Its grade is \(2\bmod4\), so none of these residues lifts to any fine minimum. The identity multiplier retains grade two. For \(n=2,Q=4\) the example is \(H=3+2i\).

## The random multiplier

Let \(R=\mathbb Z[X]/(X^n+1)\) with \(n\) a power of two, \(Q=n^2\), and choose \(H\) uniformly above \(H_0=1+2X\bmod4R\). Write \(L_H=\{(x,y):y=Hx\bmod QR\}\), with squared coefficient norm. Set \(B=c nQ\), \(c=1.8/(\pi e)\). All statements below are for sufficiently large \(n\). For every \(H\) we have \(\mu(L_H)\le B\). Indeed \(L_H\) has covolume \(Q^n\), so sphere packing gives \(\mu\le 4Q(\Delta_{2n}/V_{2n})^{1/n}\), where \(V_{2n}=\pi^n/n!\) and \(\Delta_{2n}\le 2^{-0.598(2n)}\). Here \(4\cdot 2^{-1.196}<1.8\). [Packing bound](https://arxiv.org/pdf/1212.5966#page=2) · [Native graph](NATIVE_GRAPH_HALF_PROJECTIONS.md)

## Valuations at a cap containing every minimum

With probability \(1-\exp(-\Omega(n))\), every nonzero pair of cost through \(B\) has \(x,y\notin 2R\) and their common \(\varpi=1-X\) valuation is \(j<0.9n\). To verify this, apply the level count of the native graph proof with the present \(c\). If \(x\in QR\), then the cap \(B<Q^2\) forces the pair to vanish. Otherwise remove the largest rational power of two \(d\) dividing \(x\), put \(b=Q/d\), and write \(u=x/d,\ v=y/d\). Their reduced cost is at most \(U_b=cnb^2/Q\). For a fixed compatible pair with \(j=v_\varpi(u)<n\), the probability is \((4/b)^n2^j\). At a nonempty level \(b\ge \sqrt{Q/(cn)}\). For \(b\le Q/64\) the Gaussian count is at most \([16e/b+16\pi ec\,b/Q]^n\) in expectation, with base at most \(0.45+o(1)\). At \(b>Q/64\) the lattice \(u\in\varpi^jR,\ v-H_0u\in4\varpi^jR\) has covolume \(4^n2^{2j}\) and covers to radius \(4\sqrt{2n}\). Enlarging the reduced ball by that radius increases its volume by an absolute constant factor. The expectation at this \(b,j\) is at most
\[
        O(n^{-1/2})(1.8\, b/Q)^n 2^{-j}.
\]
When \(b<Q\), the base is at most \(0.9\). When \(b=Q\), summing over \(j\ge0.9n\) gives exponential decay since \(1.8<2^{0.9}\). Markov's inequality proves the assertion simultaneously for the whole ball. Multiplication by the unit \(H\) modulo \(QR\) preserves the valuation of each nonzero reduced input in this range. [Level probabilities and lattice volumes](NATIVE_GRAPH_HALF_PROJECTIONS.md#the-minimum-of-the-native-graph)

## Withholding one bit plane

Choose any dyadic \(q\) with \(2\sqrt B<q\le Q/2\). Reveal all input bits except the \(n\) coefficient bits at place \(q\), which form a uniform mask \(Z\in R/2R\). Fix one possible physical input arm, or its residue modulo \(q\). Any affordable lift is unique coordinatewise modulo \(q\). The output arm is also unique in the cap, since \(H\bmod q\) is known. Starting with the output arm works as well because \(H\bmod q\) is a unit. Write \(H=H_*+qZ\) modulo \(2qR\) with \(H_*\) known. At the resulting candidate the next check is
\[
                Zx=(y-H_*x)/q\bmod 2R.
\]
The quotient is defined after checking divisibility. In \(R/2R=\mathbb F_2[\varpi]/(\varpi^n)\), this equation has rank \(n-j\) in \(Z\) for \(j=v_\varpi(x)<n\). Thus at a good input a fixed proposed arm can succeed for a fraction at most \(2^{-0.1n}\) of the possible masks, even if all other bit planes were read. More precisely, this bounds the **unconditional fraction of masks giving both a successful proposal and the good valuation event**, for every fixing of the other bits. Goodness itself need not hold for every such fixing.

A list of \(L\) proposed arms selected from the revealed bits succeeds with probability at most \(\exp(-\Omega(n))+L2^{-0.1n}\) over the whole input. This includes randomized lists using independent coins. A list of \(2^{O(\log^2 n)}\) affine residue families with \(O(\log n)\) ordinary generators has at most \(2^{O(\log^2 n)}\) attained residues here. A rational affine plane of dimension \(k\) contributes at most \((1+2\lfloor\sqrt B\rfloor)^k\) physical integer candidates since projection onto some \(k\) coordinates is injective. It suffices that the proposed reductions **modulo \(q\)** come from such a list. Later stages may use the whole multiplier to lift them. This also bounds algorithms using \(a\) advice bits about the omitted plane, after multiplying the list size by \(2^a\). Taking \(q=Q/2\) tests the last step of the tower directly. [Pricing a supplied family](SMALL_RESIDUE_FAMILIES_AT_PARENT_CAP.md)

There is an exact batch operation once coarse words are supplied. At \(q=Q/2\), the displayed equation for each word gives either an empty set or one prefix of \(Z\) in the basis \(1,\varpi,\ldots,\varpi^{n-1}\). Indeed division by \(\varpi^j\) and inversion of the remaining unit specify the mask modulo \(\varpi^{n-j}\). A zero coefficient vector \(x\bmod2R\) permits all masks or none. Store the cheapest supplied nonzero word ending at each such prefix in a binary trie. A path for the actual mask reports its least affordable word among the supplied candidates, with \(O(n)\) comparisons after polynomial bit work per supplied word. It takes the entire coarse ball as input to obtain a guarantee about its entire lift.

## Quantum queries to the written digits

Even with unlimited computation between queries, producing a shortest arm on this ensemble with probability \(2/3\) requires \(\Omega(n\log n)\) coefficient **bit queries**. The same conclusion holds if an output describes a list of \(\exp(o(n))\) actual arms fixed by the output, one of which must win. There are \(\tfrac12\log_2 n-O(1)\) eligible bit planes. Write the final purified state of a \(T\)-query algorithm as \(\sum_S\chi_S\widehat\psi_S\) on the full uniform array of free bits. Its Walsh degree is at most \(T\) by induction, since each bit query multiplies matrix entries by affine functions of the selected bit. Parseval gives \(\sum_S\|\widehat\psi_S\|^2=1\). [Quantum query polynomial method](https://arxiv.org/abs/quant-ph/9802049)

Fix a plane \(i\), choose \(t=\lfloor0.01n\rfloor\), and let \(p_i\) be the squared Fourier mass on sets with \(|S\cap i|>t\). Then \(\sum_i p_i\le T/(t+1)\). After fixing every other plane, the truncated state is a sum of at most \(D_t=\sum_{j\le t}\binom nj\) Walsh terms in this mask, with vector coefficients. Apply a measurement operator for one output to each coefficient. Cauchy–Schwarz bounds the squared norm of their signed sum at each mask by \(D_t\) times the sum of their squared norms. For this output the fraction of masks at which it succeeds on the good event is at most \(L2^{-0.1n}\). Sum over outputs and average over the other bits. Measurement completeness and Parseval show that the good-success mass from the truncated state is at most \(D_t L2^{-0.1n}\). The full success probability is thus at most
\[
        \Pr[\text{bad}]+2D_t L2^{-0.1n}+2p_i .
\]
Since the binary entropy at \(0.01\) is less than \(0.081\), bounded error forces \(p_i=\Omega(1)\) for each eligible plane. Summing proves the query bound. Reading the entire written multiplier attains this order of query complexity. The time needed to combine the digits into a minimum-bearing family remains open.

## How much of the upper half a winning arm identifies

The public prefix \(H\bmod nR\) leaves \(m=n\log_2 n\) independent high bits. Even if this prefix and unlimited preprocessing are free, choosing a list of \(L\) actual arms that contains an affordable nonzero arm with constant probability requires at least \(m-\log_2 L-O(n)\) bits of classical advice about the remaining multiplier. Here we may use the elementary cap \(B'=2nQ\), which includes a minimum for every graph by Minkowski. At \(n>8\), an affordable \(Q\)-residue has only one possible physical representative in each arm.

First discard full inputs having any nonzero capped word at a level \(b<c_0Q\), with \(c_0=1/1024\). The small-level Gaussian estimate above with \(c=2\) has base \(16e/b+32\pi e b/Q<0.3+o(1)\) at such nonempty levels. This loses probability \(\exp(-\Omega(n))\) only once. Now fix the prefix \(H\bmod MR\), taking any dyadic \(4\le M\le n\). For a fixed input arm with reduced word \(u\), \(b\ge c_0Q\) and \(j<n\), each possible value of \(Hu\bmod bR\) has conditional probability at most \((2M/b)^n\). Indeed \(bR\subseteq M\varpi^jR\) for sufficiently large \(n\), and the image of the unknown part has size \((b/M)^n2^{-j}\).

Possible reduced outputs \(v\) lie in one fixed translate of \(M\mathbb Z^n\) through \(U_b=2nb^2/Q\). The Gaussian majorant with exponent \(n/(2U_b)\) counts at most \([\sqrt e(1+2\sqrt\pi b/(Mn))]^n\) such vectors. The one-dimensional translated theta sum is maximized at zero by Poisson summation, where the integral bound for the decreasing Gaussian applies. Multiplication by the atom bound gives at most
\[
        \big[2\sqrt e\,M/b+4\sqrt{\pi e}/n\big]^n
         \ \le\ (C/n)^n
\]
for success with a fixed arm on the retained levels, uniformly over every prefix and every \(M\le n\). For a fixed output arm apply the same argument to \(H^{-1}\), since inversion permutes the lifts of a fixed unit prefix. Taking the union over \(L\) proposals and \(2^\ell\) advice strings proves the advice bound. At \(M=n\) it determines the required information up to \(O(n+\log L)\) bits. Equivalently, given the low half and one fixed arm, at most \(2^{O(n)}\) upper-half strings can make that arm affordable on the retained levels. Revealing the entire upper half always suffices with free computation.

At \(M=n\) this also gives a leading constant in the quantum bit-query model. Conditional on the public prefix, a \(T\)-query output state has at most \(D_T=\sum_{j\le T}\binom mj\) Walsh monomials. Apply the measurement Cauchy–Schwarz argument to the entire state on the unknown upper half. There is no discarded Fourier part. Success is at most \(\exp(-\Omega(n))+D_T L(C/n)^n\). For \(T\le m/2\) the binomial tail gives \(D_T\le2^m\exp[-2(m/2-T)^2/m]\). Hence constant success requires
\[
          T\ge m/2-O\big(\sqrt{m(n+\log L)}\big).
\]
For quasipolynomial lists this is \((1/2-o(1))m\). An unrestricted quantum query algorithm can read the unknown string with bounded error in \(m/2+O(\sqrt m)\) queries and then optimize with unlimited computation. These statements concern bit access. A polynomial-time procedure already has enough time to read the entire input. [Van Dam, quantum oracle interrogation](https://arxiv.org/abs/quant-ph/9805006)
