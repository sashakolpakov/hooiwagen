# A fixed-temperature theta test for the norm-six and norm-22 graphs

Write \(Z_L(t)=\sum_{x\in L}e^{-tq(x)}\), with natural logarithms. On the high-distance graph families, an estimate of \(n^{-1}\log Z_L(t)\) at **one fixed temperature and constant additive accuracy** distinguishes the two cases for sufficiently large field degree \(n\). The accuracy constants below are small. This establishes a decision reduction; the individual-lattice evaluation from a hidden Gram has no known price here. [Construction and distance](ODD_GRAPH_WEAK_WORD.md) · [Previous fixed-cap theta reduction](research-audits/sparse-prime-charts/THETA_DECISION_EVALUATION_AUDIT.md)

Take \(t=220\log 2\) and require odd-code distance \(d_p\ge n/10\), for \(p=3,11\). Write \(A\) for the binary graph, \(N=pA\), and \(q_0\) for squared coefficient length. Every numerator outside \(N\) has \(q_0(x)\ge d_p\), and \(q=q_0/(2p)\). Splitting the weight in half gives
\[
 0\le Z_L(t)-Z_N(t)
 \le e^{-td_p/(4p)}
 \left(\sum_{j\in\mathbb Z}e^{-t j^2/(4p)}\right)^{2n}
 \le [2^{-1/2}(33/31)^2]^n <0.81^n .
\]
Here \(t/(4p)\ge5\log2\) and \(j^2\ge|j|\). For \(v=e^{-tp/2}\), let \(e,o\) be the even and odd scalar sums of \(v^{j^2}\). If \(g(c)\) is the product of the appropriate \(e,o\) over the bits of \(c\), then \(Z_N(t)=\sum_c g(c)g(fc)\). The binary unit multiplier permutes the tracks' binary vectors. Cauchy–Schwarz gives \(Z_N(t)\le(e^2+o^2)^n\). Conversely \(N\) contains the independent double coefficient axes in units of \(p\), so \(Z_N(t)\ge(1+2v^4)^{2n}\). For \(v<1/16\), geometric summation gives \(e\le1+3v^4,\ o\le3v,\ e^2+o^2\le1+16v^2\).

For \(p=3\) this proves \(n^{-1}\log Z_L(t)\ge2\cdot2^{-1320}\). For \(p=11\) the upper bound is \(16\cdot2^{-2420}+0.81^n/n\). Thus additive error \(2^{-1322}\) on the intensive logarithm suffices for all sufficiently large \(n\). The native chart enters the proof of separation only.

## A larger gap for almost all slopes

Take \(t=16\log2\). The same lower bound gives \(n^{-1}\log Z_L(t)\ge2\cdot2^{-96}\) for every positive model. On the negative side, \(p=11\), any fixed native numerator outside \(pR^2\) fits at most one odd slope. Equip \(A\) with its unimodular metric \(q_A=q_0/2\). Averaging over the \(p^{n/2}-1\) literal slopes gives
\[
 \mathbb E[Z_L(t)-Z_N(t)]
 \le Z_A(t/p)/(p^{n/2}-1)
 \le 2\left[\frac{\pi\sqrt p}{t}
       \left(\sum_{j\in\mathbb Z}e^{-\pi^2p j^2/(2t)}\right)^2\right]^n .
\]
The second inequality uses Poisson summation on \(A\) and drops the binary constraint in the transformed sum. The bracket is less than \(0.99\). Indeed \(11.04<t<11.2,\ 3.14<\pi<22/7,\ \sqrt{11}<10/3\) imply \(\pi\sqrt{11}/t<0.95\) and \(e^{-\pi^2p/(2t)}<1/125\). Markov's inequality bounds the contribution outside \(N\) by \(0.995^n\) except on a fraction at most \(2(0.99/0.995)^n\). The binary upper bound gives \(n^{-1}\log Z_L(t)\le16\cdot2^{-176}+0.995^n/n\) there. Thus an additive error \(2^{-98}\) suffices on these models at large degree. This observable identifies the decision bit. Recovering a shortest vector requires further information.
