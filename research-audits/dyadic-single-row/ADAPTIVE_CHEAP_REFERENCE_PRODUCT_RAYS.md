# Adaptive product rays from every cheap reference arm

This extends the [fixed local-ray estimate](FIXED_LOCAL_PRODUCT_RAY_BANKS.md) to references chosen from the full multiplier.

## Statement

Let \(n>32\) be dyadic, \(R=\mathbb Z[\zeta_{2n}]\), \(K=\mathbb QR\), \(\pi=1-\zeta_{2n}\), \(Q=n^2\), and \(e=v_\pi(Q)=n\log_2Q\). Choose \(H\) uniformly above a fixed dyadic-unit prefix modulo \(4R\). Put
\[
 L_H=\{(x,y)\in R^2:y-Hx\in QR\},\qquad B=2nQ.
\]
Grades are ordinary power-coefficient squares. Fix \(C\ge1\). Consider simultaneously every nonzero \(a\in R\) with \(q_0(a)\le Cn\), every integral lift \(b\equiv Ha\pmod Q\), and every subfield \(E\subset K\) with degree at most \(d_*\). There is no height bound on \(b\).

For sufficiently large \(n\), the probability that any nonzero graph word through \(B\) satisfies
\[
 xy-abf\in\pi^{e+s}\widehat R,\qquad
 f\in E_2,\quad s=v_\pi(x),                              \tag{1}
\]
for any of these choices is at most
\[
                 e n^2 K_C^n n^{-n/2+2d_*},             \tag{2}
\]
truncated at one. Here \(K_C\) depends only on \(C\), and \(E_2\) is the dyadic completion. For \(d_*=O(\log n)\), the bound is \(n^{-n/2+o(n)}\). The choices of \(a,b,E\) may depend arbitrarily on the full \(H\).

The ball always contains a nonzero graph word: its index \(Q^n=n^{2n}\) is smaller than \(|[0,n]^{2n}\cap\mathbb Z^{2n}|\); subtract two points in one graph coset. Thus (2) covers actual minima without assuming a high-minimum event.

## Eliminate every unspecified output lift

Fix \(a,E\), and put \(r=v_\pi(a)<e\). Every lift \(b\) has valuation \(r\). A nonzero word through \(B<Q^2\) has \(v_\pi(x)=v_\pi(y)=s<e\). Hence (1) forces \(f\ne0\) and \(v_\pi(f)=2s-2r\). Since
\[
 ab-Ha^2\in\pi^{e+r}\widehat R,\qquad
 xy-H^{-1}y^2\in\pi^{e+s}\widehat R,
\]
a hit implies
\[
 H^{-1}y^2-Ha^2f\in\pi^{e+2s-\max(r,s)}\widehat R.
\]
Divide by \(Hy^2\). With \(N=e-\max(r,s)>0\),
\[
                     H^{-2}\equiv(a^2/y^2)f\pmod{\pi^N}. \tag{3}
\]
The lift \(b\) has disappeared.

Write \(d=[E:\mathbb Q]\), and choose \(\lambda\in E_2\) with \(v_\pi(\lambda)=n/d\). A hit is impossible unless \(j=(2s-2r)/(n/d)\) is integral. Otherwise \(\kappa=(a^2/y^2)\lambda^j\) is a unit fixed by \(a,y,E\), and (3) confines \(H^{-2}\) to \(\kappa V_N\), where
\[
 V_N=\operatorname{im}(\widehat O_E^\times
             \longrightarrow(\widehat R/\pi^N)^\times),
 \qquad |V_N|\le2^{\lceil Nd/n\rceil}.
\]

## Incidence and counting

For distinct units \(U,V\) in the prescribed prefix,
\[
 v_\pi(U^{-2}-V^{-2})=v_\pi(U-V)+n,
\]
because \(v_\pi(U+V)=n\). Each value modulo \(\pi^N\) has at most \(2^n\) inverse-square preimages among multiplier residues modulo \(\pi^N\) in the prefix. Each multiplier residue has probability at most \(4^n2^{-N}\). Thus, for fixed \(a,y,E\),
\[
 \Pr_H[\text{some }b\text{ permits a hit}]
          \le2\,8^n\,2^{-N(1-d/n)}.                     \tag{4}
\]
Bounds exceeding one remain valid.

If \(s\ge r\), then \(N=e-s\). For \(D=2^{\lfloor s/n\rfloor}\), the largest rational two-power dividing the coefficients of \(y\), the ball-volume estimate gives
\[
 \#\{y:v_\pi(y)=s,\ q_0(y)\le B\}
       \le[K(1+\sqrt Q/D)]^n.
\]
Multiply by (4), split at \(D=\sqrt Q\), use \(D\le\sqrt{2nQ}\), and sum the at most \(e\) valuations. As in the fixed-ray proof, the result is at most
\[
 2eK^n[Q^{-n/2+d}+(2n/Q)^{(n-d)/2}].                    \tag{5}
\]

If \(s<r\), use all \((Kn)^n\) possible \(y\) through \(B\). The incidence bound is at most \(2\,8^nQ^{-n+d}2^r\), and
\[
 2^r\le|N_{K/\mathbb Q}(a)|
       \le q_0(a)^{n/2}\le(Cn)^{n/2}.                   \tag{6}
\]
The first inequality uses integrality at the unique prime over two; the second is AM--GM over embeddings. This entire range therefore costs at most \(K_C^n n^{-n/2+2d}\). Distinct reference and winner valuations are explicitly included.

There are at most \(K_C^n\) integral reference arms through \(Cn\), by the same ball-volume estimate. There are at most \(n^2\) subfields, since every subgroup of \(C_2\times C_{n/2}\) has at most two generators. Union these choices with (5)--(6), enlarging \(K_C\), to obtain (2). There is no union over output lifts.

## Larger adaptive reference balls

The argument also permits every reference arm through grade \(A\), for \(n\le A\le n^2\). With an absolute \(K\), the probability of any local hit is at most
\[
                e n^2 K^n n^{2d_*}(\sqrt A/n)^n.         \tag{7}
\]
For \(A=n^{2-\delta}\), fixed \(0<\delta\le1\), and \(d_*=O(\log n)\), this is \(n^{-\delta n/2+o(n)}\).

For \(s\ge r\), count at most \([K(1+\sqrt{A/n})]^n\) reference arms and multiply by (5). Since \(A\ge n\), this gives (7) after the subfield union.

For \(s<r\), group references by \(D=2^{\lfloor r/n\rfloor}\). At fixed \(r\) there are at most \([K(1+\sqrt{A/n}/D)]^n\) arms, with \(D\le\sqrt A\). Their individual incidence is at most \(K^n(D/Q)^{n-d}\); all possible \(y\) number at most \((Kn)^n\). The product is
\[
 K^n n^{-n+2d}D^{-d}(D+\sqrt{A/n})^n
          \le K^n n^{-n+2d}A^{n/2},
\]
after enlarging \(K\). Sum at most \(e\) reference valuations and \(n^2\) subfields. This proves (7), counting every combination of previous proposals whose resulting reference arm has grade at most \(A\), with no separate combination count.

## What this rules out

Suppose a syndrome menu supplies any number of cheapest input predecessors, including all ties, each of grade at most \(Cn\). Complete each to any \(b\equiv Ha\pmod Q\). Feeding every product \(ab\) and every eligible subfield to the [exact local product-ray decoder](HOLOMORPHIC_PRODUCT_RAYS_IN_A_DYADIC_GRAPH.md) still cannot recover a capped word on the event above. The decoder may return different original graph words; this is stronger than repricing the predecessors.

The enlarged additive square-root families modulo \(Q/2\) are covered too: the fixed-ray note's error calculation is pointwise in the center, so every affordable word in such a family satisfies (1) at its actual valuation. Its shallow pure-\(Q/4\) sector is empty at this cap for \(n>32\).

Reference arms beyond the stated radius, large transformed readings \(Ax\) not meeting that bound, general cross-site products, and optimization over a complete surviving input fiber remain outside the theorem. Combinations are covered when their resulting reference arm meets the grade bound. No unrestricted SVP lower bound follows. The proof received an independent algebraic audit; no experiments, index changes, or published-release edits were used.

