# Rank and distance in a marked encoding of affine residuals

Alexander Kolpakov

The bounded-distance transfer places an ordinary source in a single coefficient block and obtains an orbit with zero correlations at growing ring rank. Three calculations distinguish the requirements on a proposed rank compression. [Bounded-distance transfer](STRICT_GAP_RAMIFIED_BDD_TRANSFER.md)

## Flat spectra cost ring rank

Let a real affine injective map encode a \(D\)-dimensional space in a marked space over \(R_N=\mathbb Z[X]/(X^N+1)\) of rank \(r'\), with an isometric mark \(S\) and dyadic \(N\). If every residual image satisfies \(\langle y,S^h y\rangle=0\) for \(1\le h<N\), then \(D\le2r'\). Taking the leading quadratic coefficient on each affine line gives the same hypothesis for the derivative. The real spectral projections \(P_j\) correspond to the \(m=N/2\) conjugate pairs. Cosine inversion gives \(\|P_jy\|^2=\|y\|^2/m\) on the derivative image. Each projection therefore injects the source into dimension \(2r'\). For an already Gaussian-marked source equality is attained by extension from the Gaussian ring using \(N/2\) orthogonal copies and a quarter-turn on wrap. In the first copy only the quarter-turn stays in that copy, with zero inner product.

Use the pullback metric to make the derivative \(U\) an isometry. Write \(M_h=U^{\mathsf T}(S^h+S^{-h})U/2\) and suppose \(\|M_h\|\le\epsilon_h\) for \(1\le h<m\). Set \(B_j=mU^{\mathsf T}P_jU\) in orthonormal coordinates. Their mean is \(I\). The cosine transform at angles \((2j+1)\pi/N\), \(0\le j<m\), gives
\[
 \frac1m\sum_j\operatorname{tr}\big((B_j-I)^2\big)
       =2\sum_{h=1}^{m-1}\operatorname{tr}(M_h^2).
\]
Each positive semidefinite \(B_j\) has rank at most \(2r'\). The mean trace of \(B_j^2\) is at least \(D^2/(2r')\) by Cauchy–Schwarz. Therefore \(2r'\ge D/(1+2\sum_{1\le h<m}\epsilon_h^2)\). This bound concerns an entire residual space.

## Binary readings retained by scalar closure

Fix an additive map \(F:\mathbb Z^D\to R_N^{r'}\), let \(G=R_N F(\mathbb Z^D)\), \(h=\operatorname{rank}_{R_N}G\), and \(\pi=1-X\). Its columns induce a surjection \(\bar F:\mathbb F_2^D\to G/\pi G\simeq\mathbb F_2^h\). The dimension follows by local freeness. For a nonzero binary row \(\lambda\), let \(H_\lambda\) be its integral kernel modulo two. Then
\[
      R_N F(H_\lambda)\ne G
             \quad\Longleftrightarrow\quad \lambda\in\operatorname{row}(\bar F).
\]
Indeed \(2G\subset R_N F(H_\lambda)\). If the hyperplane spans \(G/\pi G\), iteration of \(G=R_N F(H_\lambda)+\pi G\) gives equality since \(\pi^N G=2G\). Otherwise its image is a hyperplane and scalar closure stays proper. In the latter case the ordinary preimage is exactly \(H_\lambda\), by index two. A single fixed encoding retains \(2^h-1\) hyperplanes, found by binary elimination. For a uniform nonzero source row, \(M\) preassigned encodings of rank at most \(r'\) retain it with probability at most \(M(2^{r'}-1)/(2^D-1)\).

If the additive image of \(F\) is already \(G\), an exact statement holds for higher precision. For \(H\) given by at most \(b\) ordinary cyclic dyadic readings, \(G/R_N F(H)\) is an ordinary quotient of \(\mathbb Z^D/H\). Express its dyadic module invariants as \(R_N/\pi^{t_j}\). Its minimum number of additive generators is \(\sum_j\min(t_j,N)\), by reducing modulo two. This sum is at most \(b\). Conversely, a named dyadic submodule with at most \(b\) such generators is recovered by pulling back ordinary Smith readings. In particular a single ordinary cyclic reading on an equivariant image retains at most its first ramified bit at every precision.

## An exact similarity and exact membership with a shortened target distance

Embed \(\mathcal O=\mathbb Z[i]\) in \(R_N\) by \(i=X^{N/2}\). For dyadic \(k\ge4\), choose \(P\) with four coefficients \(+1\) and \((k/2)^2-1\) coefficients \(+2\). Put these \(s\) taps at distinct positive sites and reserve site zero. Use sites below \(N/4\) with distinct nonzero ordered differences modulo \(N/2\), exactly one unit site odd. For example start from \(4(j+2s j^2)\), \(0\le j\le s\), increment one unit site by one, and choose dyadic \(N\) exceeding four times the largest site. Positive base differences determine \(j-i\) modulo \(2s\) and then \(j+i\). Distinct differences are spaced by at least four before perturbation. The degree is polynomial in \(k\).

Define \(F(u,v)=ku+Pv\). The coefficient squared norm is exactly \(k^2(|u|^2+|v|^2)\), since all taps occupy disjoint Gaussian planes. For \(h\not\equiv0\bmod N/2\), at most one ordered pair of planes overlaps after translation. Its inner product has absolute value at most \(\max(2k|u||v|,4|v|^2)\). Every lag is therefore at most \(1/k\) times the image squared norm, including the quarter-turn whose correlation is zero.

For the source \(\Lambda=\mathcal O\oplus2\mathcal O\), the scalar closure is \(R_NF(\Lambda)=(k,2P)=2\pi R_N\). The binary polynomial \(P\) has a simple root at \(1\) by the parity of its four unit sites, so \(v_\pi(P)=1\). The other generator is a power of two. For Gaussian integral coordinates, \(F(u,v)\in2\pi R_N\) holds precisely when \(v\in2\mathcal O\), by \(v_\pi(Pv)\ge N+1\) and \(2R_N\cap\mathcal O=2\mathcal O\).

The target \(T=(0,1)\) has order two and distance one from \(\Lambda\). Its image has distance exactly two from \(2\pi R_N\). The four odd entries force squared distance at least four. A residual consisting of four signs at the unit positions attains four: one sign flip if needed makes its difference from \(P\), divided by two, have even coefficient sum. After normalization by \(k\) the image distance is \(2/k\). For a target fixed by the Gaussian mark, take \(T=(0,1+i)\). Its squared distance is two; the image squared distance is eight by the same sign adjustment at eight odd coordinates. The shortening factor remains \(2/k\). Both statements concern additive order two. These target classes need not be fixed by the full higher-degree shift. Thus the scalar closure of an exact Euclidean similarity can shorten an affine distance by an unbounded factor even with the correct additive preimage and arbitrarily small individual lag errors. This test applies to the proposed linear compression of ordinary BDD.
