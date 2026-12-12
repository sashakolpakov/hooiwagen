# The shortest shell of the degree-32, prime-three graph

The lattice in the frozen selector has **2,611,200 signed shortest vectors** in ordinary dimension 64. Exactly **128** lie in the distinguished sublattice \(3A\). For a uniformly sampled signed shortest vector \(z\), this gives \(\Pr[z\in3A]=1/20{,}400\).

## Graph and minimum

Write \(R=\mathbb Z[X]/(X^{32}+1)\), and identify a pair of tracks in \(R^2\) with 64 integer coefficients. Let \(A\subset R^2\) be the preimage of the binary graph. The parent \(L\) adds the ternary condition \(Dy=Nx\bmod 3\), with \(D=\overline{1+X+X^3}\) invertible modulo three, and has squared norm \(Q(z)=\|z\|_2^2/6\). Each code is a graph with 32 free coordinates. CRT independently imposes the two graph conditions, so \([\mathbb Z^{64}:L]=2^{32}3^{32}=6^{32}\). The determinant after the metric scaling is \((6^{32})^2/6^{64}=1\).

The binary graph is doubly even, so \(\|z\|_2^2\) is divisible by four. For the ternary slope \(f=N/D\), the identity \(N\bar N+D\bar D=3D\bar D\) gives \(f\bar f=-1\bmod 3\). For \(y=fx\bmod 3\), taking the constant term of \(x\bar x+y\bar y\) gives \(\|z\|_2^2=0\bmod 3\). Thus all \(Q(z)\) are even integers. Polarization then gives an integral pairing, proving even unimodularity. A fresh compilation and execution of the parity replay confirmed binary distance eight and no nonzero words at numerator caps 12 and 24. At cap 24 it tested all 4,588 cheaper blocks that passed the ternary support bound. A signed coordinate \(6e_i\) attains numerator energy 36, so \(\min Q=6\). [Exact parity proof](../../fresh-odd-graph-parity.md) · [Replay source](../../../../code/experiments/fresh_odd_graph_parity.cpp)

## The theta coefficient

Use \(q=e^{2\pi i\tau}\) and \(\Theta_L=\sum_{z\in L}q^{Q(z)/2}\). Evenness gives invariance under \(\tau\mapsto\tau+1\); Poisson summation and self-duality give the weight-32 transformation under \(\tau\mapsto-1/\tau\). Thus \(\Theta_L\) is in \(M_{32}(\mathrm{SL}_2(\mathbb Z))\). The level-one structure theorem and \(E_6^2=E_4^3-1728\Delta\) give the three-element basis below. Its elements are independent because their leading powers of \(q\) differ. Using \(E_4=1+240q+2160q^2+6720q^3+\cdots\) and \(\Delta=q-24q^2+252q^3+\cdots\) gives the following exact coefficient array. [Stein, Modular Forms of Level 1](https://wstein.org/books/modform/modform/level_one.html)

| Form | \(1\) | \(q\) | \(q^2\) | \(q^3\) |
|---|---:|---:|---:|---:|
| \(E_4^8\) | 1 | 1,920 | 1,630,080 | 803,228,160 |
| \(E_4^5\Delta\) | 0 | 1 | 1,176 | 558,252 |
| \(E_4^2\Delta^2\) | 0 | 0 | 1 | 432 |

The constant term is one, and minimum six forces the \(q,q^2\) coefficients to vanish. Triangular elimination gives
\[
 \Theta_L=E_4^8-1920E_4^5\Delta+627840E_4^2\Delta^2.
\]
The coefficient at \(q^3\) is \(803{,}228{,}160-1920\cdot558{,}252+627840\cdot432=2{,}611{,}200\). Each signed word occurs once. This classical coefficient holds for every extremal even unimodular lattice of rank 64. [Shimada, A note on Quebbemann’s extremal lattices of rank 64](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.1229.pdf#page=11)

## Counting the distinguished words

A word in \(3A\) has the form \(3a\) with \(a\) satisfying the binary graph. Now \(Q(3a)=6\) exactly when \(\|a\|_2^2=4\). The binary graph has distance eight, so the odd support of such an \(a\) is empty. There are exactly 128 possibilities, \(a=\pm2e_i\) on the 64 individual coordinates. They all lie in \(A\), and \(3a=\pm6e_i\) always lies in \(L\). Since a shortest word cannot lie in \(3L\), true-prime normalization leaves each shortest word unchanged. The fraction \(128/2{,}611{,}200=1/20{,}400\) therefore measures satisfaction of the native-membership promise under uniform shortest-shell sampling.

The frozen experiment tested columns selected by one LLL run. Its full-Gram minimum search reached its three-second timeout. The later parity proof and this modular-form certificate establish the minimum and shell count independently of that timed search. The fraction above is specific to the uniform shell distribution; it does not estimate the probability that an LLL column selects a useful line. [Frozen selector results and protocol](../../odd-graph-lll-control.md)
