# An artificial symmetry that selects a mixed shortest vector

Let \(K=\mathbb Q(\zeta_{2n})\), \(F=\mathbb Q(\eta)\), \(\eta=\zeta^2\),
with \(n=2m\) dyadic and \(m\ge2\). Write \(R,S\) for the integer rings,
\(\sigma(\zeta)=-\zeta\), \(\pi=1-\zeta\), and \(\varpi=1-\eta\).
The input is a rank-one fractional ideal \(I\) with positive invariant
metric \(q\). Choose an explicit nonzero \(a\in I\). The involution
\(Tx=a\sigma(x/a)\) preserves \(E=I+T(I)\) and the averaged metric
\(H(x)=(q(x)+q(Tx))/2\).

In coordinates \(x=a(v+\zeta w)\), sign averaging gives
\(H(x)=Q(v)+Q(w)\) for the same lower-field metric \(Q\) on both
components. Consider the ramified case \(E/a=\pi AR\), with \(A\)
a fractional \(S\)-ideal. It is identified by projection and can be
checked by HNF. Equivalently \(v,w\in A\) and \(v+w\in N=\varpi A\).
Indeed multiplying \(b+\zeta c\) by \(1-\zeta\) gives components
\(b-\eta c,c-b\). The residue space \(A/N\) has order two.
These checks are the lower-field arithmetic of the [conductor fold](CONDUCTOR_FOLD.md).

## A relative gap from a candidate in the lower field

Supply a known \(u\in A\) of energy \(d=Q(u)>0\) and a certified lower
bound \(h>d\) for the nonzero minimum of \(N\). An exact half-degree
minimum call on \(N\) is one way to get \(h\). Put \(\rho=h/d\). We
have \(\rho\le2\) since \((1+\eta^{m/2})u\in N\) has energy \(2d\).
The \(m\) roots \(u_j=\eta^j u\), \(0\le j<m\), are a rational basis.
Choose a rational \(\ell>0\) such that
\((\langle u_i,u_j\rangle_Q/d)_{ij}\succeq\ell I_m\). This is an
exact test on the Gram matrix. Suppose a rational \(L\) satisfies
\[
 1<L\le\rho,\qquad m(L+1-\rho)^2 < 4\ell L.                 \tag{1}
\]
Then **every vector of \(A\) outside zero and the signed root orbit
of \(u\) has energy at least \(Ld\)**. In particular \(d\) is now a
certified minimum of \(A\).

For the proof, vectors in \(N\) already satisfy the bound. If
\(v\notin N\) is outside the orbit, then \(v+u_j,v-u_j\) are both
nonzero in \(N\): all the \(u_j\) represent its unique nonzero residue.
Writing \(t=Q(v)/d\) gives
\[
  |\langle v,u_j\rangle_Q|/d\le(t+1-\rho)/2,\qquad
  \ell t\le\sum_{j<m}(\langle v,u_j\rangle_Q/d)^2 .
\]
The second inequality is the least singular value bound for the
normalized basis matrix. Thus \(t\ge\rho-1>0\) and
\((t+1-\rho)^2/t\ge4\ell/m\). The left side is increasing for
\(t\ge\rho-1\). Condition (1) rules out \(t\le L\) for these vectors.

At \(h=2d\) the parallelogram identity makes the root basis orthogonal:
for \(i\ne j\), the sum and difference both have cost at least \(2d\)
and their costs sum to \(4d\). Thus \(\ell=1\) works and a positive
relative gap follows without using the bit height of \(Q\). Condition
(1) also covers strict \(h<2d\).

## Testing the original lattice

Up to root rotation, each mixed pair from the two shortest component
orbits is \(a u(1+\zeta^{2j+1})\), \(0\le j<2m\). Test each candidate
in the **original** ideal and metric. Every remaining mixed word has
\(H(x)\ge(1+L)d\). A rational PSD comparison \(q\succeq\gamma H\)
therefore prices all these remaining words from below. A pure original
word has \(q=H\ge h\), since its single component lies in \(N\).

Let \(U\) be the least original energy among the admissible mixed
candidates tested, or \(+\infty\) if none are admissible. If
\[
                U\le\min\{h,\ \gamma(1+L)d\},                 \tag{2}
\]
then a candidate attaining \(U\) is a global minimum. If the pure bound is insufficient, solve the
one lower-field ideal \(I\cap aF\) with its original metric. Rotation
by \(\zeta\) covers the other pure axis. Take \(U\) to be the best
of the pure and admissible mixed candidates; \(U\le\gamma(1+L)d\)
then suffices. In both variants the calls used for \(h\), for obtaining
the anchor and \(u\), and for the optional pure comparison must be
charged. When (2) succeeds with known \(a,u\), only the certificate for
\(h\) is needed from the smaller field.

## A failed input symmetry and a strict lower-field gap

Take \(n=512,m=256,p=12289\), and the evaluation prime
\(P=(p,\zeta-49)\). Write \(\mathfrak q=P\cap S\), \(I=\pi P^{-1}\),
\(a=1-i\in I\), and \(M=256\). Use \(q(x)=\operatorname{Tr}(\alpha x\bar
x)/n\), where
\[
        \alpha=M+\eta+\eta^{-1}+2(\zeta+\zeta^{-1}).
\]
Multiplying the metric and all energies by \(p^2\) gives an integral
Gram matrix if needed. Here \(T=\sigma\) and
\(E=\pi\mathfrak q^{-1}R\), with \([E:I]=p\): \(P,\sigma P\) are the
two distinct primes over \(\mathfrak q\), and taking an ideal sum takes
the smaller valuation at each prime. The polarized ideal
\(\alpha I\bar I\) would be \(\sigma\)-stable under any original
semilinear isometry \(c\sigma\). Its valuation at \(P\) is \(-1\),
whereas its valuation at \(\sigma P\) is zero. The replay checks that
\(\alpha\) is a unit at every prime over \(p\) by evaluating at all
512 roots. Thus the original isometry test fails.

In physical component coordinates \(aA=\mathfrak q^{-1}\) the averaged
trace weight is \(M+\eta+\eta^{-1}\). Any nonintegral \(y\) in this
ideal has squared coefficient norm at least \(m/(4\log_2 p)>4\).
Apply the [orbit projection bound](ORBIT_PROJECTION_BOUND.md) to
\(py\bmod pS\), whose shifts generate a nonzero subgroup of order
\(p\). Integral points of \(\varpi\mathfrak q^{-1}\) form \(\varpi S\).
Their coefficient squared norms are even, since their digit sums are
even. At norm two they are signed pairs of units, of least averaged
energy \(2M-2\) attained by \(1-\eta\). Norms at least four cost at
least \(4(M-2)\). The fractional words cost more than \(4(M-2)\)
as well. Consequently \(u=1/a\) has \(d=256\), and \(h=510<2d\)
is a certified bound on \(N\).

Take \(\ell=254/256,\ L=17/16,\ \gamma=1-4/254\). The first and last
constants follow from the embedding bounds \(|\eta+\eta^{-1}|\le2\)
and \(|2(\zeta+\zeta^{-1})|\le4\). They pass (1). The mixed word
\(1-\zeta\) belongs to \(\pi R\subset I\) and costs **508**. Every
pure word costs at least 510 and every mixed word outside the tested
orbit list costs at least \(528\gamma>508\).

The [exact replay](../code/experiments/anchored_mixed_shell.py) checks the split
roots, the integral two-unit shell, both rational inequalities and
the original candidate list. Independently of the orbit bound, it
checks all \(p-1\) nonintegral residue classes for the inverse
evaluation primes. Direct enumeration of the remaining integral
two-unit shell finds exactly 1,024 shortest words in the original
lattice. The cost of this independent check depends on the numerical
prime.
It establishes an artificial fold selecting a mixed optimum despite a
proper overideal and a failed original symmetry test. Uniform discovery
of a successful anchor or an affordable fallback still needs a proof.
