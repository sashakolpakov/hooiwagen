# What an acquired neighbor root gives in the source metric

Alexander Kolpakov

The [source-shell construction](SOURCE_SHELL_ROOT_NEIGHBOR.md) samples
\(z\notin pL\) with \(q(z)=2p^2\) on every marked even unimodular input,
then constructs an ordinary \(p\)-neighbor containing the root \(z/p\).
Its shell lower bound and wide-Gaussian sampling give an actual expected
quasipolynomial operation. This audit concerns the bridge to source SVP;
no numerical experiments are repeated.

Write \(D=rn\), let the irreducible dyadic field \(K\) have degree \(n\),
and use \(Q(x)=q(x)/2\) and \(p\ge(100D)^{32}\) as in the construction.

## The acquired ordinary line

The word \(z\) is primitive in \(L\). If \(z=dv\) for an integer \(d>1\),
evenness gives \(d^2Q(v)=p^2\), so \(d=p\), contrary to \(z\notin pL\).
Consequently
\[
                    L\cap\mathbb Q(z/p)=\mathbb Zz.           \tag{1}
\]
The least source energy on this rational line is exactly \(2p^2\).
Unimodularity also gives \(\langle z,L\rangle=\mathbb Z\).

The neighbor root reflection is
\[
             s_{z/p}(x)=x-\frac{\langle x,z\rangle}{p^2}z.
\]
For \(x\in L\), primitivity makes its output lie in \(L\) exactly when
\(p^2\mid\langle x,z\rangle\). When this check passes, source energy is
unchanged. This concerns applying the reflection directly, not other
arithmetic computations that use its matrix.

The existing [reflective-neighbor solver](../../REFLECTIVE_NEIGHBOR_SVP.md)
needs a compatible mark and spanning reflectors. One root supplies
neither. The primary note also proves that, on a source of linear minimum,
all polylogarithmic-energy words in one polynomial-index neighbor span
only bounded dimension. Thus a growing marked short orbit is absent.

## A polynomial menu with unpriced completions

A source cap \(B\le D\) suffices for minimum search, by the unimodular
bound \(\mu(L)\le D\). Every affordable word has an integer reading
\[
             k=\langle x,z\rangle,\qquad |k|\le p\sqrt{2B}.
\]
There are polynomially many readings, all obtainable before a minimum
is named. Compute \(a\in L\) with \(\langle a,z\rangle=1\), put
\(M=L\cap z^\perp\), and let \(\pi\) be orthogonal projection onto
\(z^\perp\). The exact fiber is \(ka+M\), and
\[
          q(ka+m)=q(m+k\pi a)+\frac{k^2}{2p^2}.               \tag{2}
\]
For \(k\ne0\), completion is CVP on \(M\) with target \(-k\pi a\)
and squared cutoff \(B-k^2/(2p^2)\). At \(k=0\), a nonzero
shortest-vector search is needed; returning zero does not complete it.

All fiber descriptions have polynomial bit cost. An integral basis for
\(M\), followed by \(a\), is a basis for \(L\); the normal component
of \(a\) has length \(1/\|z\|\). Therefore
\[
                   \dim M=D-1,\qquad \det G_M=2p^2.          \tag{3}
\]
For \(n>1\), this hyperplane cannot preserve the original irreducible
mark: stable rational subspaces have dimension divisible by \(n\), but
\(n\nmid rn-1\). Equations (2)--(3) give a bounded menu of essentially
full-dimensional ordinary completions, not priced lower-field children.
On a high-minimum source, \(\mu(M)\ge\mu(L)\), while the squared
determinant scale is only \((2p^2)^{1/(D-1)}\).

The source word is much longer than the independent vectors already
prepared. On the selfdual source, using its rotations as dual probes
invokes [pairing search](../../PAIRING_SEARCH.md) with squared probe bound
\(2p^2\). That sufficient enumeration price does not improve the
available \(O(D^2)\)-energy frame. This compares that certificate, not
all possible uses of the sampled word.

## The literal marked line usually misses every minimum

At rank one, \(Kz\) is the original rational space. For every fixed
\(r\ge2\), a uniformly sampled eligible shell word instead obeys
\[
 \Pr\{Kz\text{ contains any source minimum}\}
 \le 3^{D+n}D^{D/2}p^{\,n-D+2}
 =\exp[-\Omega(D\log D)].                                    \tag{4}
\]
No high-minimum assumption is needed.

Disjoint-ball packing bounds the number of minimizing words by \(3^D\).
For each minimizer \(w\), the lattice \(L\cap Kw\) has rank \(n\) and
minimum length at least \(\sqrt2\). Its ball of radius \(\sqrt2p\)
has at most \((1+2p)^n\le(3p)^n\) words. A sampled line \(Kz\)
contains a minimizer precisely when \(z\) lies in one of these lines.
The source-shell main term gives
\[
 \#\{z\in L:q(z)=2p^2,\ z\notin pL\}
                       \ge p^{D-2}D^{-D/2}.
\]
Union over the minimizing lines and divide to obtain (4).
Since \(n=D/r\le D/2\), the stated lower bound on \(p\) gives its
exponential order. Quasipolynomially many literal sampled-line trials
still miss every minimum with probability tending to one.

**Sampling accuracy matters.** An exact centered discrete Gaussian,
at any width, is uniform after conditioning on this shell and excluding
\(pL\). The implemented error \(p^{-4}\) in the primary note suffices
for its expected-cost theorem but alone does not imply the exponential
probability (4) for its actual output. For that claim implement per-draw
total variation \(\delta=e^{-D^2}\). The intrinsic shifted-normalizer
error of the wide basis sampler is already
\(\exp[-\Omega(p^2/D^3)]\), smaller than this target. Scalar numerical
sampling needs only polynomially many extra precision bits.
Acceptance is \(\Theta(\sqrt D/p^2)\); conditional total variation is
at most \(2\delta/\Pr(\mathrm{accept})\), negligible compared with
(4). Expected post-preprocessing sampling work remains polynomial.

This tests the literal sampled marked line and unions of those trials.
It does not bound arbitrary input-dependent combinations, rebasings,
relations, or other processing of \(G,J,z\).

## Scope

The ordinary root-bearing neighbor is genuinely acquired. Its sampling
law deliberately favors neighbors with roots, so it does not contradict
the [uniform-neighbor bound](LEVEL_ONE_NEIGHBOR_FIRST_SHELL.md).
It supplies an exact norm and an explicit neighbor, without yet supplying
a minimum-bearing source line or a priced source completion.

The primitive-line, affine-fiber and literal marked-line calculations
were independently checked. No numerical runs or publication changes were
made. Selecting a useful source output from the full input and this word,
with completion and probability costs charged, remains open.

