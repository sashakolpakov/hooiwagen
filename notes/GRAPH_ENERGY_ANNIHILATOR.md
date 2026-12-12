# Cutting a large normalization with filled graph energies

Start with the clean free-word state of a systematic graph at a feasible
incumbent \(T\), retaining all its orthant charts. Let \(W(x)\) be the
unnormalized squared weight of the free word \(x\ne0\). Its actual
physical energy after filling is
\[
 E(x)=\|x\|^2+\sum_{i=1}^m \operatorname{center}_Q((Hx)_i)^2.
\]
The graph modulus satisfies \(Q>2\sqrt T\). Every physical word through
\(T\) has a representation of squared weight one in the input charts.
Its signed scalar orbit gives \(2n\) distinct free words of the same
energy. Thus for every integer \(e\le T\), the mass
\(w_e=\sum_{E(x)=e}W(x)\) either vanishes or satisfies \(w_e\ge2n\).
The trial normalization \(Z=\sum W(x)\) may be much larger. [Clean graph construction](JOINT_ORTHANT_PREPARATION.md)

## Pricing the observable before choosing a chart

Use the moments \(m_j(I)=\sum_{x\in I}W(x)E(x)^j\) at the root and at
prefixes \(I\) of the physical free coordinates. Expand a power into
products of the free squared norm and powers of squared filled
coordinates. Each term involves at most \(j\) distinct rows of \(H\).
Track their additive readings modulo \(Q\), so a term of order \(j\)
requires at most \(Q^{\min(j,m)}\) register states. Final evaluation
uses the centered, wrapped integer at each of these rows. Keep the
binomial moments through degree \(j\) of the ordinary additive free
energy. The remaining local weights are the chart Gram entries on the
two child envelopes.

In a large-height digit interval the two-arm transitions already sum a
geometric sequence with affine multiplicity in the signed digit sum
\(s\). Partition its interval further by \(s\bmod Q\) to determine the
selected row increments. The free-energy moment contributes an
additional polynomial in \(s\) of degree at most \(2j\). Binary
doubling of the sums of powers times a character evaluates each
arithmetic progression in polynomial bit work in \(j\) and the
endpoint lengths in bits. The same binomial expansion works with separate
characters on the two arms by doing the inner geometric sum first.
The number of summands of an energy moment through order \(2k\) is at
most \((m+1)^{2k}\). Including the written chart and feature Grams, all
the moments cost \((mQ)^{O(k)}\operatorname{poly}(S,J,k)\) at the
requested arithmetic precision, with a constant adjustment for \(mQ=1\).
The native hard-prime reduction supplies polynomial numerical \(Q\).
Other reductions must charge this dependence; a small bit length of an
arbitrarily large \(Q\) does not suffice for this contraction. [Graph modulus bound](DYADIC_GRAPH_LIFT.md)

## An input certificate for a high-weight trial

Let \(C\) be a nonzero integer polynomial of degree at most \(k\). Its
squared residual is an input measurement
\[
 R=\sum_x W(x)C(E(x))^2=\sum_{i,j}c_i c_j m_{i+j}.
\]
If \(R<2n\), every occupied energy through the incumbent is an integer
root of \(C\). A nonroot contributes at least one per unit of its
physical mass, and each occupied affordable energy has mass at least
\(2n\).

Use an input upper bound \(E_{\max}\) for all trial output energies, for
example the free-coordinate envelope box bound plus \(m(Q/2)^2\).
Factor \(C\) and take \(D\) to be the monic product of its distinct
integer roots in \([0,E_{\max}]\). On every physical integer energy,
\(|D(E)|\le|C(E)|\). At each retained root both vanish, and at every
other physical integer the integer quotient \(C(E)/D(E)\) is nonzero.
For each root \(e\in[1,T]\) use the polynomial
\[
 P_e(z)=\frac{D(z)}{(z-e)D'(e)}.
\]
It takes value one at \(e\), vanishes at other roots, and satisfies
\(|P_e(t)|\le|D(t)|\) at every nonroot integer since the two denominator
factors at \(t\) are nonzero integers. Therefore its root price obeys
\[
 w_e\ \le\ Z_e=\sum_xW(x)P_e(E(x))^2\ \le\ w_e+R .
\]
An empty energy has \(Z_e\le R\). An occupied affordable energy has
\(Z_e\ge2n\). Compare to the midpoint between a certified upper bound
on \(R\) and \(2n\), and refine its precision until the two cases are
separated. The least occupied root is the true graph minimum. Its
prefix prices use the same polynomial and the same moment transfers.
Normalizing their conditional probabilities prepares a clean physical
state with ground probability at least \(2n/(2n+R)>1/2\). For zero
residual the ground probability is one, whatever the initial \(Z\).

A single energy can also be excluded earlier. Minimize
\(\sum_xW(x)P(E(x))^2\) subject to degree at most \(s\) and \(P(e)=1\).
Any value below \(2n\) rules out \(e\). For a nonsingular Hankel
matrix \(M_s=(m_{i+j})_{0\le i,j\le s}\), the optimal price equals
\((v(e)^T M_s^{-1}v(e))^{-1}\), where
\(v(e)=(1,e,\ldots,e^s)\). Completing the square in the quadratic
objective gives the formula. A written rational trial polynomial with
certified price below the threshold suffices. This certificate evaluates
the filled energy over the whole trial law before sampling a completion.
The reward-kernel method also handles empirical costs from randomized
child solvers. [Reward-kernel method](PIVOT_REWARD_KERNEL.md)

## Acquiring the polynomial

With exact rational moments the first singular Hankel matrix directly
gives an annihilator. In particular, if the positive-weight physical
outputs occupy at most \(k\) distinct integer energies, the degree-\(k\)
matrix has a rational null vector. The monic product of these energies'
linear factors has coefficient absolute values at most
\(A=(1+E_{\max})^k\).

A strict residual bound can be acquired at certified precision even
with irrational input weights. Fix a coefficient cap \(A\) and gap
\(\gamma>0\). If some nonzero integral \(c\) has
\(\|c\|_\infty\le A\) and \(c^TM_k c\le2n-\gamma\), approximate the
Hankel matrix entrywise by a symmetric rational matrix within
\(\eta<\gamma/[6(k+1)^2 A^2]\). Add \(2(k+1)\eta I\) to get a
rational matrix \(G\) satisfying
\[
 M_k+(k+1)\eta I\ \preceq\ G\ \preceq\ M_k+3(k+1)\eta I .
\]
Exact SVP for this positive definite rational form on
\(\mathbb Z^{k+1}\) yields a nonzero integral vector of \(G\)-price at
most \(2n-\gamma/2\). Its true residual is no larger. This takes
\(2^{O(k^2)}\operatorname{poly}(S,k,\log A,\log(1/\gamma))\) bit work
in addition to the moment contraction and its precision. For the
sparse-spectrum case above one may use the displayed cap and
\(\gamma=n\), without estimating an unknown algebraic eigenvalue. The
certificate allows additional occupied high energies provided the
measured total residual pays for them. No low-degree, small-residual
polynomial has been proved to exist on every high-normalization input.

## Independent replay

The two-dimensional negacyclic graph has \(Q=16\), \(H=1+2X\) and a
feasible word with free coordinates \((1,1)\) at energy 12. Across all
charts the input normalization was 4,292, giving the original orbit
guarantee \(1/1073\). Scalar moments of the filled energy required
55,732 local state transitions. The replay uses integer transfer
weights from the written order-four features. It keeps an exact free
energy counter at this small numerical cap and retains only filled-row
residues used by each term.

The early quadratic prices excluded energies 1 through 5 at degrees at
most 10. The first exact Hankel relation occurred at degree 11, using
moments through 22. Its integer roots were
6, 12, 24, 30, 48, 54, 60, 70, 78, 96 and 102. The two affordable
occupied energies were 6 and 12. Projection to 6 had weight 1,192 and
certified ground probability one. The independent word enumeration
verified every moment, the physical minimum and the filtered prefix
weight \(292/1192\) for \(-4\le x_0\le-1\). The source chooses its
polynomial, affordable roots, and minimum before this enumeration.
[Replay](../code/experiments/graph_energy_annihilator.py)
