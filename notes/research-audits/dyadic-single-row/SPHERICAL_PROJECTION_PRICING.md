# Exact sphere moments in losing graph cosets

A proposed test of an affine lattice coset keeps the equation \(\|x\|^2=R^2\), projects the lattice onto rational subspaces and requires the resulting discrete laws to agree on polynomial moments. Even at the actual first minimum, every translate can pass all these tests simultaneously. Here one global moment vector restricts correctly on every tested plane. Each plane has its own positive discrete law. Requiring the full laws to be marginals of a single lattice-supported probability measure would be a stronger condition.

## Positive quadrature on an arbitrary projected coset

Let \(\Lambda\) be any full lattice in dimension \(D=2n\), let \(R>0\), and let \(m\) be a positive integer. Write \(\lambda^\#=\lambda_1(\Lambda^\#)\) for a length and set
\[
 T=2\pi R\lambda^\#/m,\qquad u=\min(1/2,T/n),\qquad
 N_j=\binom{2n+j}{j}.
\]
For all sufficiently large \(n\), take positive integers \(k\le(n-1)/2,\ L\le n/8\) satisfying
\[
 k\log(1+5/u)+\log N_L+\tfrac12\log N_{2L}+4
       \ \le\ nu^2/10. \tag{1}
\]
Logs are natural. For **every** subspace \(W\) of dimension at most \(k\) with discrete \(P_W\Lambda\), and every translate \(a+m\Lambda\), the projection of uniform surface probability on the sphere of radius \(R\) has positive cubature of degree \(L\) on
\[
    P_W(a+m\Lambda)\ \cap\ \{z:\|z\|<R\}.
\]
The discreteness condition says \(W\) is spanned by \(W\cap\Lambda^\#\). In the integral graph application every rational coordinate plane, including the rational span of arbitrary rational directions, qualifies. The projected moments through degree \(L\) agree exactly with those of a positive distribution on a finite set of allowed projected points. The result holds for an adaptive choice of the plane. The projection uses the whole affine lattice. Imposing the radius cutoff **before** projection would already require pricing full-dimensional lifts.

**Sphere Fourier estimate.** Write \(\nu=n-1\). With normalized surface probability on the unit sphere, a spherical harmonic \(Y_j\) of degree \(j\) satisfies
\[
 \int Y_j(v)e^{-it\omega\cdot v}\,dv
 =c_j(t)Y_j(\omega),\qquad
 c_j(t)=(-i)^j\Gamma(\nu+1)(2/t)^\nu J_{\nu+j}(t).
\]
To see the normalization, take a standard Gaussian vector \(G\) and use \(\mathbb E[Y_j(G)e^{s\omega\cdot G}]=s^jY_j(\omega)e^{s^2/2}\) for the homogeneous harmonic extension and unit \(\omega\). Gaussian translation proves the identity since the Gaussian average of a harmonic polynomial at any center equals its value there. On writing \(G=|G|v\), equate coefficients and use \(\mathbb E|G|^{2(j+h)}=2^{j+h}\Gamma(n+j+h)/\Gamma(n)\). Substituting in the exponential series on the sphere gives the displayed Bessel series. This is the plane-wave form of the Funk–Hecke formula. [General Funk–Hecke formula](https://www.cis.upenn.edu/~cis6100/sharmonics.pdf#page=51)

For \(\alpha=\nu+j\), let \(b_\alpha(t)=\Gamma(\alpha+1)(2/t)^\alpha J_\alpha(t)\). On \(0<t\le0.9\nu\) it is positive. Indeed \(\sqrt t J_\alpha(t)\) starts positive and increasing and satisfies \(v''=((\alpha^2-1/4)/t^2-1)v\) there. The normalized equation gives
\[
 b_\alpha'(t)=-t^{-(2\alpha+1)}\int_0^t s^{2\alpha+1}b_\alpha(s)\,ds
             \le -t b_\alpha(t)/(2\alpha+2),
\]
using first that the derivative is negative. Hence \(b_\alpha(t)\le\exp[-t^2/(4\alpha+4)]\). The remaining prefactor \((t/2)^j\Gamma(\nu+1)/\Gamma(\nu+j+1)\le1\). For \(j\le2L\), \(T\le t\le0.9\nu\), this gives \(|c_j(t)|\le e^{-nu^2/5}\). For \(t\ge0.9\nu\) the integral formula for integer orders gives \(|J_{\nu+j}(t)|\le1\), and Stirling gives \(|c_j(t)|\le C\sqrt{\nu}(2\nu/(et))^\nu\). [Bessel integral formulas](https://dlmf.nist.gov/10.9)

Put \(A=P_W(m\Lambda)\). This is a lattice and \(A^\#=W\cap m^{-1}\Lambda^\#\), so the scaled frequencies \(2\pi Rb,\ b\in A^\#\), have separation at least \(T\). Packing disjoint balls of radius \(T/2\) bounds their number in a ball of radius \(h\) by \((1+2h/T)^k\). The nonzero frequencies through \(0.9\nu\) contribute at most \((1+5/u)^k e^{-nu^2/5}\). In the annuli \(0.9\nu 2^d\le t<0.9\nu 2^{d+1}\), the total contribution is at most
\[
 C\sqrt{\nu}\,(2/(0.9e))^\nu (1+5/u)^k\sum_{d\ge0}2^{-d(\nu-k)} .
\]
For large \(n\), the multiplier of \((1+5/u)^k\) in this expression is at most \(e^{-n/10}\). Thus the sum of \(\max_{0\le j\le2L}|c_j|\) over nonzero frequencies is bounded by
\[
                 E=2(1+5/u)^k e^{-nu^2/5}. \tag{2}
\]

**Exact positive weights.** Uniform sphere probability projects onto \(W\) with density \(f(z)\) proportional to \((1-\|z\|^2/R^2)_+^{(D-\dim W-2)/2}\). At \(z\in P_Wa+A\) start with weights \(w_z=\det(A)f(z)\). Take an orthonormal polynomial basis \(\Psi=(1,\psi_1,\ldots)\) through degree \(L\) for the continuous projected law. Every polynomial \(p\) on \(W\) lifts by \(v\mapsto p(RP_Wv)\) to the sphere with unchanged \(L^2\) norm. The squared norm of evaluation on spherical polynomials of degree at most \(L\) is their dimension, by rotation invariance and integration of the diagonal reproducing kernel. This dimension is at most \(N_L\). Thus \(\|\Psi(z)\|\le\sqrt{N_L}\) on the closed ball and \(\|p^2\|_2\le\sqrt{N_L}\|p\|_2^2\).

Expand the lift of \(p^2\) into mutually orthogonal harmonic degrees \(j\le2L\). For each frequency, Cauchy–Schwarz over these degrees and the same evaluation bound give a Fourier magnitude at most \(\sqrt{N_{2L}N_L}\max_{j\le2L}|c_j(t)|\|p\|_2^2\). Apply Poisson summation to \(fp^2\) on \(A\), including the phases of the translate. To justify it, periodize the continuous compactly supported function. Estimate (2) gives an absolutely convergent Fourier series with these coefficients, hence pointwise equality. For \(G=\sum_z w_z\Psi(z)\Psi(z)^t\) this proves \(\|G-I\|_{\rm op}\le\delta=\sqrt{N_{2L}N_L}\,E\).

Let \(e_0\) be the constant basis vector. Condition (1) gives \(2\sqrt{N_L}\delta<1/2\). The exact weights
\[
            w'_z=w_z\,\langle G^{-1}e_0,\Psi(z)\rangle
\]
are positive wherever \(w_z>0\), since \(\|G^{-1}e_0-e_0\|\le2\delta\). Multiplication by \(G\) gives \(\sum_z w'_z\Psi(z)=e_0\), including normalization and every claimed moment. The support is finite. Each projected law can also be lifted to the exact **real** sphere by using the uniform complementary sphere conditional on \(z\). Conditional expectations of ambient degree-\(L\) polynomials are polynomials in \(z\) of degree at most \(L\), since complementary odd moments vanish and each even degree \(2j\) contributes a constant multiple of \((R^2-\|z\|^2)^j\). Thus even \((\|x\|^2-R^2)^2=0\) holds pointwise in each lifted real law. These laws certify no integral fine lift.

## At the true graph minimum

Take the coefficient graph \(\Gamma_H(Q)\) over \(\mathbb Z[X]/(X^n+1)\), \(H=1\bmod 2\), \(Q=2q\). Folding gives a similarity of squared scale two from \(\Gamma_S(q)\) onto this graph, where any nonunit \(S\bmod q\) can occur. Also \(Q\Gamma_H(Q)^\#\) is isometric to \(\Gamma_H(Q)\). With \(R_0=\lambda_1(\Gamma_H(Q))\) these identities give \(R_0\lambda^\#=\mu(\Gamma_S(q))/q\), where \(\mu\) denotes squared minimum. [Exact folding and scaled dual](HALVING_AND_BINARY_TRELLIS.md)

* For \(q=n/16\) and large dyadic \(n\), one can take \(S\) nonunit with \(\mu(\Gamma_S(q))=q^2\) and exactly \(4n\) shortest words. The random-graph theorem below holds with overwhelming probability before conditioning, and nonunits have probability \(1/2\). At \(m=2\), (1) holds for \(k,L\le c n\) for some absolute \(c>0\). At most \(4n\) of the \(2^{2n}\) fine labels contain a shortest word.
* There are examples with \(q=n\) and every shortest word mixed in the child. Take \(S\) of exact valuation one at \(1-X\), an event of probability \(1/4\). The uniform mixed-word bound gives no mixed word of squared norm through \(3nq/(4\pi e)\) with overwhelming probability. A pure word lies in \(qR_n\) or \(q(1-X)^{-1}R_n\) with \(R_n=\mathbb Z[X]/(X^n+1)\). The latter has coefficient minimum \(q^2\) for \(n>4\), since the sole nonintegral coset of \(R_n\) in \((1-X)^{-1}R_n\) has every coefficient half-integral. The Blichfeldt upper bound in the same source gives \(\mu(\Gamma_S(q))<q^2\). Hence \(R_0\lambda^\#\ge c_1n\) for a fixed \(c_1>0\) at the actual, generally unknown, first minimum. For \(m=4\) at least \(4^{2n}-3^{2n}\) fine labels lose, since open radius-\(R_0/2\) balls about minimum vectors are disjoint in the radius-\(3R_0/2\) ball. [Uniform graph bounds and the mixed-word proposition](../../../manuscripts/dyadic-decoding/uniform-graph.tex)

If \(R_0\lambda^\#\ge c_1 n\), (1) at \(R=R_0\) holds for \(k,L\le c_2 n/[m^2\log(m+2)]\) with sufficiently small \(c_2=c_2(c_1)>0\) as long as this limit tends to infinity. Use \(\log N_j\le j\log(e(2n+j)/j)\) and \(u\ge\min(1/2,2\pi c_1/m)\).

**A gap on empty spheres.** At fixed \(m\) put \(s=k+L=o(n)\). One may take a squared radius as small as
\[
            R^2=C\,R_0^2\,s\log(en/s)/n
\]
with sufficiently large constant \(C=C(c_1,m)\). Indeed \(nu^2\) is at least a constant times \(C s\log(en/s)\) for large \(n\), and \(k\log(1+5/u)+\log N_L+\frac12\log N_{2L}=O(s\log(en/s))\). Every nonzero fine class passes, yet the whole lattice has no nonzero word through this radius. The ratio in **squared objective** is at least \(n/[C s\log(en/s)]\). This gives a limitation even on approximate lower bounds computed only from the stated moment consistency.

## Finite check

At \(D=64,\ H=63,\ Q=4096\) one has \(\mu=3970\) by Cauchy–Schwarz applied to \(y-63x\). The coefficient graph separates by site. The projected parity of two first-track coordinates gives shell counts \(60,2,2,0\). On the empty label \((1,1)\), 3,096 interior points with positive rational weights reproduce all 28 projected sphere moments through degree six. All four labels were checked exactly. This tests one physical projection in a finite graph. The uniform assertion over planes above is analytic. [Exact replay](../../../code/research-audits/dyadic-single-row/check_spherical_projection.py) · [Recorded output](../../../code/research-audits/dyadic-single-row/check_spherical_projection.txt)

The weight proof grants the relaxation exact pricing of every projected node. It claims no efficient construction of the large cubature tables. Global graph characters, nonpolynomial messages and algorithms that use the written multiplier in other ways are outside this limitation. The cost of finding an occupied fine class on unrestricted inputs remains open.
