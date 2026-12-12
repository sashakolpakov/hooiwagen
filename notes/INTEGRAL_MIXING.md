The primitive-coset sampler cannot obtain a small collision index merely
by replacing the ordinary Hadamard block with integral cyclotomic scalars.
This is a theorem about a particular Gaussian mixing construction. It is
not a refutation of the quantum exact-SVP target.

Let \(K\) be a CM field of degree \(n\), let \(R\) be its ring of integers,
and let \(L\) be a projective \(R\)-module of rank \(r\), with any integral
positive invariant metric \(q\). Freeness is unnecessary. For nonzero
\(a,b\in R\), put

\[
c=a\bar a+b\bar b,\qquad
A=\begin{pmatrix}a&b\\-\bar b&\bar a\end{pmatrix},\qquad
q_c(x)=\langle x,cx\rangle_q.
\]

The scalar adjoint is conjugation. Therefore

\[
A^*A=cI_2,\qquad \det_K A=c,
\]

\[
q(au+bv)+q(-\bar b u+\bar a v)=q_c(u)+q_c(v).
\tag{1}
\]

The multiplier \(c\) is totally positive, \(q_c\) is positive and integral,
and \(A(L\oplus L)\subseteq L\oplus L\) has finite index

\[
\boxed{\ [L^2:A L^2]=N_{K/\mathbb Q}(c)^r\ge2^{nr}.\ }
\tag{2}
\]

This bound includes all the integral input metrics and nonfree modules
allowed by our target.

For each embedding \(\tau:K\hookrightarrow\mathbb C\), arithmetic-geometric
mean gives

\[
\tau(c)=|\tau(a)|^2+|\tau(b)|^2
       \ge2|\tau(a)\tau(b)|.
\]

Multiplying over all \(n\) embeddings proves the stronger inequality

\[
N(c)\ge2^n\,|N(a)N(b)|\ge2^n.
\tag{3}
\]

Nonzero integral field norms are nonzero integers. The determinant
calculation in (2) follows by extending scalars to \(K\): the determinant
on \(K^{2r}\) is \(c^r\), so the determinant on the underlying rational
vector space is \(N(c)^r\). This is also the index in any integral basis
of \(L^2\), independent of whether \(L\) has an \(R\)-basis.

The minimum in (2) is attained by \(a=b=1\), the ordinary Hadamard block.
Thus integral scalar mixing has no smaller-index replacement of this
form. More generally, if \(B\in M_2(R)\) satisfies
\(B^*B=cI_2\) and one column has two nonzero entries, its column norm
gives (3), and taking determinants again gives \(N(\det B)=N(c)\).
The same lower bound holds for every such conformal two-copy block.

In the power-of-two cyclotomic case, \(\pi=1-\zeta_{2n}\) has norm two.
For \(n\ge4\), there cannot be two nonzero \(a,b\in R\) satisfying

\[
a\bar a+b\bar b=\pi\bar\pi:
\]

the right side has norm four, whereas (3) forces norm at least \(2^n\).
The small index of \(\pi L\) therefore does not supply a two-output
Gaussian factorization with this multiplier.

**Exact sampling implication and its scope.** Let \(D=nr\). For any
positive integer \(M\) with \(M L^2\subseteq A L^2\), a uniform pair
modulo \(M L^2\) lies in \(A L^2\) with probability

\[
p_{\rm image}=[L^2:A L^2]^{-1}\le2^{-D}.
\tag{4}
\]

Ordinary amplitude amplification of this uniform image test has scale
\(\sqrt{[L^2:A L^2]}\ge2^{D/2}\).
There is a corresponding high-temperature limit: for independent
discrete Gaussians \(X_s,Y_s\) on \((L,q)\),

\[
\lim_{s\to\infty}\Pr[(X_s,Y_s)\in A L^2]
       =[L^2:A L^2]^{-1}.
\tag{5}
\]

This follows from equidistribution on the finite quotient, or the
Riemann-sum asymptotics of the coset theta series. Equation (5) is a
limit statement, not an acceptance bound at every temperature.
These statements address image conditioning and its ordinary
amplification, not arbitrary coherent algorithms.

On that image, writing \((X,Y)=A(U,V)\) in (1) does give two independent
Gaussians for the transported metric \(q_c\). The exponential index is
the cost of obtaining precisely that independent-output construction
from a uniform or sufficiently wide proposal. Discarding the integral
compatibility condition would remove the very index in (2).

**Verification.** The finite-product inequality behind (3) is proved in
[IntegralMixing.lean](../formalization/IntegralMixing.lean). It proves

\[
\prod_i(p_i+q_i)\ge2^{|S|}
\quad\text{if }p_i,q_i\ge0,\quad \prod_i p_i\ge1,\quad\prod_iq_i\ge1.
\]

Its hypotheses are supplied by the squared embedding absolute values
and the integral norms in the number-field application. The construction
of CM-field embeddings, the determinant-to-index formula, and the
Gaussian statements are mathematical proofs here; they are not claimed
as formal Lean constructions.

[integral_mixing.py](../code/experiments/integral_mixing.py) independently checks
the full integer block determinant and energy transport in 27 cases.
They include the standard metric in degrees 2, 4, 8 and 16, the norm-97
metric, a rank-two form with cross terms, and the nonfree degree-32
order-seventeen input. For the multiplier two it also verifies the
exact finite uniform probability modulo two by matrix rank over
\(\mathbb F_2\).

The critical path consequently remains a construction which uses
correlations or other quantum structure beyond this independent-output
integral Gaussian combiner. The checked
[phase-state tower](PHASE_TOWER.md) retains such coherence, but its initial
short-secret sample factory remains unconstructed.
