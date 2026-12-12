# Orbit parity just above the squared minimum

Let \(R=\mathbb Z[X]/(X^n+1)\), for dyadic \(n\ge2\). Write \(\mu(C)\) for the least positive **squared** length of a marked lattice or an integer cycle. Write \(D(C,T)\) for the parity of the number of nonzero signed-shift orbits through squared length \(T\). Each orbit has \(2n\) elements.

**Theorem.** Fix the input ring rank \(r\) and choose an integer \(s\ge4\). Give an oracle the following guarantee. Whenever \(T\le(1+4/s)\mu(C)\), it returns \(D(C,T)\). Else it may return either bit. Exact dyadic SVP for an integral positive Gram matrix with its scalar action reduces to this oracle. Its inputs can all be ordinary coefficient modules given by one split-prime check, or all homogeneous integer cycles. Both choices use \(4r+2\) tracks for a rank-\(r\) decision input. The randomized decision reduction uses at most \((2n+1)^{O(s)}\operatorname{poly}_r(\beta,s)\) calls and that much expected bit work outside the calls, for written input length \(\beta\). With exact promised answers the decision error is one-sided. Fixed-field search from values then gives a shortest vector with bounded quantum error. This includes nonfree modules. [Search from values](INVARIANT_SEARCH_TO_VALUE.md) · [Cycle formulation](HOMOGENEOUS_INTEGER_CYCLE.md)

At \(s=\max(4,\lceil4\log_2 n\rceil)\), the oracle need only work through \((1+1/\log_2 n)\mu(C)\), with \(n^{O(\log n)}\operatorname{poly}_r(\beta)\) overhead. The theorem supplies the reduction. The cost of evaluating the promised bit remains open.

## An anchor with a small squared weight

Begin with \(L\subset R^r\) in the usual sum-of-squares norm \(q\) and an integer requested cutoff \(B\ge1\). Use the existing metric conversion for arbitrary marked input, preserving the requested integral ball. Write \(\mu=\mu(L)\). Take trial cutoffs \(G\) starting at one and growing by \(1+1/(2s)\), stopping at \(B\) and including \(B\). There are \(O(s\log(2B))\) rational trials of polynomial bit length. If \(B\ge\mu\), the first \(G\ge\mu\) satisfies \(G\le(1+1/(2s))\mu\). Call any trial satisfying this upper bound controlled. Every trial on a negative instance is controlled. [Metric conversion](COEFFICIENT_REDUCTION.md)

Choose a split evaluation place \((p,\omega)\) whose kernel \(P\subset R\) contains no nonzero vector of squared norm through \(s+1\). Its cost is proved below. Take a uniform row \(h\in\mathbb F_p^r\) and independent uniform \(b\in\mathbb F_p\). When \(b=0\) record zero and skip the call. For other right sides form
\[
 \phi(x)=\sum h_i x_i(\omega),\quad H_0=L\cap\ker\phi,\quad
 \Lambda_b=\{(x,u)\in L\oplus R:\phi(x)=b\,u(\omega)\}.
\]
Use \(a=G/s\), the squared norm \(q(x)+a q(u)\) on \(\Lambda_b\), and \(T=G+a\). Put \(C_b=\Lambda_b\perp H_0\) and clear the Gram and cutoff denominators together. If \(x=0\) and \(u\ne0\), then \(u\in P\) and \(aq(u)\ge a(s+2)>T\). At a controlled trial, \(x\ne0\) and \(q(u)\ge2\) would cost at least \(\mu+2a>T\), since \(G-\mu<a\).

Thus \(u=0\) gives precisely \(H_0\) through \(T\). Each of the \(2n\) signed monomials \(u\) gives, after rotation, one copy of the bucket \(\{x\in L:0<q(x)\le G,\ \phi(x)=b\}\). Denote its size by \(Z_b\). In \(C_b\) the two homogeneous terms cancel after orbit division modulo two. Terms involving both orthogonal factors occur in groups of \((2n)^2\) by independent rotations. Hence \(D(C_b,T)=Z_b\bmod2\). Every nonzero word through \(T\) in \(C_b\) costs at least \(\mu\), because every affordable nonzero component has a nonzero payload. An empty ball already has minimum greater than \(T\). In both cases,
\[
                T/\mu(C_b)\le (1+1/s)(1+1/(2s))<1+2/s .
\]
The guarantee concerns the actual query lattice. No estimate of the source minimum is an input. [Hashing and cancellation in the original reduction](ONE_PLACE_ORBIT_PARITY.md)

## The cost of protecting the anchor

Write \(m=2n\), \(E=\{x\in L:0<q(x)\le G\}\) and \(W=|E|\). Try powers of two \(K\) through the next power above \((2\lfloor\sqrt G\rfloor+1)^{rn}\). When \(W>0\) one guess has \(W\le K<2W\). Draw \(p=1\bmod m\) uniformly in \([X,2X]\), \(X=KM_0\), with \(M_0\) chosen below. Draw a uniform primitive root of order \(m\). Reject the pair if any nonzero coefficient word through \(s+1\) evaluates to zero.

There are at most \(U=(2n+1)^{s+1}\) words to check, since \(\|f\|_1\le q(f)\) for integral coordinates. They can be generated as sequences of at most \(s+1\) signed units, ignoring zero and allowing duplicates. Every bad prime divides the nonzero field norm of such a word. Parseval and arithmetic–geometric mean give \(\log |N(f)|\le(n/2)\log(s+1)\). At most \(Un\log(s+1)/(2\log X)\) primes in the interval can be bad at even one root. The number of progression primes is \(\gg X/(m\log X)\) for \(X\ge m^{C_0}\), with an absolute \(C_0\). Taking \(M_0\gg mUn\log(s+1)\) and \(M_0\ge m^{C_0}\) leaves at least half the pairs. Conditioning on acceptance increases any original bad-pair probability by at most two. Sampling and an explicit test cost \(U\operatorname{poly}(n,s,\log p)\) in expectation. [Dyadic progression count and sampler](ONE_PLACE_ORBIT_PARITY.md) · [Sachpazis, Theorem 1.1](https://arxiv.org/pdf/2209.14538#page=2)

For distinct \(x,y\in E\), some nonzero coordinate of \(x-y\) has log absolute norm \(O(n\log(2+G))\). The same count of norm-dividing primes, followed by a random linear row at the other primes, bounds the conditional collision probability by \(A/X\), for \(A=O(1+mn\log(2+G))\). Increase \(M_0\) to at least \(4A\). Before deciding to skip \(b=0\), uniformity of \(b\) gives
\[
 \mathbb E Z_b\ge W/(2X),\qquad
 \mathbb E[Z_b(Z_b-1)]\le W(W-1)A/X^2 .
\]
Consequently a good population guess yields \(\Pr(Z_b=1)\ge W/(4X)>1/(8M_0)\). A singleton cannot lie in bucket zero since that bucket is a union of entire scalar orbits. All cutoff and population guesses and \(O(M_0)\) repetitions per guess fit the stated cost, also charging the prime filter on each attempt. Input coefficient heights enter only through their bit lengths.

Accept if any call returns one. On a negative input every trial is controlled and all calls return zero. On a positive input the first \(G\ge\mu\) is controlled and supplies the success probability just proved. Later trials may be outside the promise. Their answers cannot undo an acceptance. The reduction does not assert that all its positive-instance calls satisfy the promise. Amplify the reduction for binary search. For a bounded-error oracle amplify each promised answer and time-bound every call, including calls outside the promise.

## The cutoff after metric conversion

Ball equality alone does not guarantee that the compiled cutoff stays close to the compiled minimum. Here there are explicit length inequalities. After clearing all denominators denote the integral cap and minimum by \(T_0,\mu_0\). Multiply the Gram and cap by \(L_*=100s\). In the coefficient conversion take relative squared-norm error at most \(1/[16(L_*T_0+1)]\) and denominator scale \(d\). Its integer cap is \(B_c=\lfloor d^2(L_*T_0+1/2)\rfloor\). This separates consecutive integral grades, preserves the ball, and gives
\[
 \frac{B_c}{\mu_c}\le
 \frac{L_*T_0+1/2}{(1-1/[16(L_*T_0+1)])L_*\mu_0}.
\]
For the single-check packing use a master cap at least \(\max(B_c,100s)\) and query through \(\lfloor k(B_c+1/2)\rfloor\), where \(k\) is its graph scale. Every occupied packed ball consists of lifts of length at least \((k-\Delta)\mu_c\), with \(\Delta/k<1/[4(\max(B_c,100s)+2)]\). The two half-unit allowances and distortion factors increase the ratio by at most \(1+1/(20s)\), using \(L_*T_0,B_c\ge100s\). The result is below \(1+4/s\) at a controlled trial. Empty balls stay empty. For the cycle version use separated track weights at the master cap. Each affordable state has a unique physical lift in the ball and its cycle energy equals the energy of that lift. All maps preserve the signed shift. [Metric bounds](COEFFICIENT_REDUCTION.md) · [Split-prime inequalities](SINGLE_SPLIT_SYNDROME_REDUCTION.md) · [Cycle bijection](HOMOGENEOUS_INTEGER_CYCLE.md)

If an oracle requires an occupied ball with \(\mu(C)\le T\) as well, append one known orthogonal copy of \(R\) at squared scale exactly \(T\) **before** compilation. It contributes precisely one orbit through that cap, whose bit is removed by XOR. Its lifted vector is a known incumbent, costs at most the compiled cap, and preserves the upper ratio at controlled trials. This variant uses two extra physical tracks.

## A cost of tightening the promise

Set \(k=\min(n,\lfloor(s+1)/2\rfloor)\). Distinct indicator vectors of subsets of at most \(k\) positions have distinct residues modulo \(P\). Otherwise their difference would have positive squared length at most \(2k\le s+1\). It follows that \(p\ge\sum_{j=0}^k\binom nj\). On the cubic lattice at \(G=1\), only \(2n\) payloads are available, so a uniform right side hits any payload with probability at most \(2n/p\). For \(s=\Theta(\log n)\), this particular protected-anchor sampling rule can require \(n^{\Omega(\log n)}\) trials even on the cube.

The unrestricted orbit-prefix problem encodes parity of three-dimensional matchings on an explicit family whose squared minimum is at most 20 and whose query cutoff can grow linearly with degree. That reduction establishes no hardness result for the narrow oracle here. [Unrestricted parity reduction](research-audits/original-target-2026-12-05/continuation/ORBIT_PREFIX_HARDNESS.md) · [Parsimonious matching reduction, Bosboom et al.](https://erikdemaine.org/papers/PathPuzzles_GC/paper.pdf#page=3)

In an exact Gaussian replay, all 112 nonzero-right-side comparisons at a protected prime matched affine parity, including the empty source cutoff. An unprotected prime flipped all 48 tested bits. Keeping the protected prime and extending the cutoff past the controlled window produced four mismatches in 28 tests. This tests the arithmetic of the query construction. [Exact finite replay](../code/experiments/short_anchor_orbit_parity.py)
