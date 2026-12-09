# A dyadic congruence tower whose minimum changes at every bit

Alexander Kolpakov

Let \(n\ge4\) be dyadic and \(R=\mathbb Z[X]/(X^n+1)\), with coefficient squared norm \(q_0\). For every \(N=2^k\ge16\) we construct
\[
 L_N=\{(x,e)\in R^2:e\equiv H_Nx\bmod N\},\qquad
 H_N\equiv1\bmod2,\quad H_{2N}\equiv H_N\bmod N .
\]
Its squared minimum satisfies \(N\le\mu_N\le3N/2\). Every shortest word at modulus \(2N\) reduces to a residue whose cheapest representative at modulus \(N\) costs more than \(\mu_N\). This holds at arbitrarily large binary precision. All these graphs satisfy \(\mu_N/s_1\le3/\sqrt2\), where \(s_1\) is the squared least normalized subdeterminant.

## A compatible sequence of multipliers

Set \(Q=N/2,\ Y=X^{n/4},\ i=Y^2\). Choose an odd \(a_Q\) such that \(3a_Q^2+13\equiv0\bmod 2Q\). Start at \(a_8=1\). Exactly one of \(a_Q,a_Q+Q\) works at \(2Q\), since the expressions differ by \(2Q\) modulo \(4Q\). This takes polynomial work in the bit length. Put
\[
 h_Q=a_Q+(2-a_Q)Y+2Y^2-(a_Q+2)Y^3 .
\]
Expanding with \(Y^4=-1\) gives \(h_Q\bar h_Q=3(a_Q^2+4)\), so \(1+h_Q\bar h_Q\) is divisible by \(2Q\). Set \(J_Q=(1+i)h_Q\) and \(H_N=(1+J_Q)/(1-J_Q)\bmod N\). The denominator is a unit since \(1+i\) is nilpotent modulo two. The identity \(H_N-1=2J_Q/(1-J_Q)\) gives the required parity. At the next level \(J_{2Q}\) and \(J_Q\) agree modulo \(Q\), so their transforms agree modulo \(2Q=N\).

## The source of the shortest words

Use the auxiliary graph \(P_Q=\{(w,u)\in R^2:u\equiv h_Qw\bmod mR\}\) for \(m=Q/(1+i)=(1-i)Q/2\). Writing \(u=h_Qw+mz\) shows \(q_0(w)+q_0(u)\in Q\mathbb Z\). The three terms after expansion have factors \(1+h_Q\bar h_Q,\ Q,\ Q^2/2\), respectively. Both multipliers belong to the degree-four subfield, so the graph splits orthogonally into \(n/4\) copies of its ordinary eight-dimensional graph. One block has covolume \((Q/\sqrt2)^4\). After dividing lengths by \(\sqrt Q\), the covolume is \(1/4\) and squared norms are integral. The eight-dimensional ball of radius \(\sqrt2\) has volume \(16\pi^4/24>2^8/4\). Minkowski's theorem at a slightly smaller radius gives a nonzero word with normalized squared norm less than two. The minimum in \(P_Q\) is therefore exactly \(Q\).

The isometry \(S(w,u)=(-\bar u,\bar w)\) preserves \(P_Q\), as \(\bar m R=mR\) and \(h_Q\bar h_Q\equiv-1\bmod mR\). Its square is minus the identity. No line over \(K=\mathbb Q(\zeta_{2n})\) is stable under \(S\), since \(S v=cv\) would imply \(c\bar c=-1\). The first canonical filtration subspace is stable under both \(S\) and multiplication by \(X\). It must be the full \(K\)-plane. Thus \(P_Q\) is semistable with squared determinant scale \(Q/\sqrt2\). [Invariance of the canonical filtration](ALL_EQUAL_SLOPE_SUBSPACES.md)

## The exact Hadamard change of coordinates

The map from \(P_Q\) onto \(L_N\) is
\[
       (x,e)=\big(w-(1+i)u,\;w+(1+i)u\big),\qquad
       q_0(x)+q_0(e)=2\big(q_0(w)+2q_0(u)\big).
\]
Indeed \(e\equiv H_Nx\bmod 2Q\) gives \(x\equiv e\bmod 2\). Put \(w=(x+e)/2,\ z=(e-x)/2\). The congruence is exactly \(z\equiv J_Qw\bmod Q\). Consequently \(z\in(1+i)R\), and division by \(1+i\) gives precisely the defining modulus \(m\) for \(u\). These operations also prove the converse.

Every parent word costs at least twice its source grade. For one source minimum, choose between it and \(S\) applied to it so that \(q_0(u)\le Q/2\). Its parent word costs at most \(3Q\). Any source word above the minimum has grade at least \(2Q\) and parent cost at least \(4Q\). In fact
\[
  \mu_N=2\left(Q+\min_{\substack{(w,u)\in P_Q\\q_0(w)+q_0(u)=Q}}q_0(u)\right).
\]
This minimization runs over copies of an eight-dimensional first shell. Equivalently the physical graph splits into eight-dimensional blocks directly. Fixed-dimensional exact lattice algorithms give an independent polynomial-bit optimizer on this family.

The change multiplies the squared metric by at least two on every subspace. It follows that \(s_1(L_N)\ge\sqrt2 Q=N/\sqrt2\) and \(\mu_N/s_1(L_N)\le3/\sqrt2<9/4\). Finally \(\mu_{2N}\ge2N>3N/2\ge\mu_N\). Each coordinate of a fine minimum has magnitude at most \(\sqrt{3N}<N/2\) for \(N\ge16\). It is already the unique cheapest representative of its residue modulo \(N\). Compatibility of the graph means that even fixing only its input residue fixes its output residue. Thus lifting the complete preceding first shell misses the new minimum at every bit of this tower. [Rank-two algorithm in the original metric](FROBENIUS_TRACE_AND_PROJECTIVE_SHORTEST_WORDS.md)

For an ordinary degree-four block, direct enumeration agrees with the uniform proof. The following are squared minima in the original graph, obtained by reducing its integral Gram with PARI/GP and checking the returned word against that Gram.

| Modulus | 16 | 32 | 64 | 128 | 256 | 512 | 1024 | 2048 | 4096 | 8192 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Squared minimum | 20 | 38 | 74 | 158 | 316 | 614 | 1300 | 2530 | 4702 | 10042 |
