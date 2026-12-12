The certified minimum-19 metric disproves a broad coordinate-line
constructor, even allowing **every ring unit**, in the fixed ideal
identification of the nonfree degree-32 input. It does not refute
arbitrary lower-field covers, rational commensurators, or the full
quasipolynomial exact-SVP goal.

Let \(K=\mathbb Q(\zeta_{64})\), \(K'=\mathbb Q(\zeta_{32})\),
\(\eta=\zeta_{64}^2\), and \(\sigma(\zeta)=-\zeta\). On the
existing nonfree module \(I=\mathfrak p_{94}/\mathfrak p_{154}\),
with base metric \(q\), define

\[
H(x)=q(x)+q((1+J^4)x)+q((1-J^8)x)
     +q((1+J^{10})x)+q((1+J^{12})x).
\]

The complete base minimum-three set proves that \(H\) has exactly 64
minimum vectors of energy 19. They form one full \(J\)-orbit.
Its primitive kernel has minimum at least 20: each of the five
injective scalar terms has base energy at least four on the kernel.
Each of the four two-term filters sends the primitive coset into the
kernel. A coset point outside the base minimum set therefore has
\(H\)-energy at least \(5+4\cdot4=21\). Thus the finite base-set
calculation identifies **all** original minimum vectors, not only a
subset. The exact replay is
[unit_line_obstruction.py](../code/experiments/unit_line_obstruction.py).

For the first minimum vector \(v\) in the recorded orbit, exact field
division gives

\[
c=\frac{v}{\sigma v}\notin R,\qquad
c_0=\frac{167}{5983},\qquad5983=31\cdot193,
\]

where \(c_0\) is its constant coefficient in the integral power basis.
The numerator and denominator are coprime. Every other minimum is
\(J^kv\), with

\[
\frac{\zeta^kv}{\sigma(\zeta^kv)}=(-1)^k c,
\]

so all minimum-vector ratios are nonintegral. But membership in any
unit-preconditioned coordinate line would give

\[
w\in uK',\quad u\in R^\times
\quad\Longrightarrow\quad
\frac{w}{\sigma w}=\frac{u}{\sigma u}\in R^\times.
\]

Consequently

\[
\boxed{\operatorname{Min}(I,H)\cap
       \bigcup_{u\in R^\times}uK'=\varnothing.}
\]

This already includes the lines \(\zeta uK'\), since \(\zeta\)
is a ring unit. Searching longer words in cyclotomic units cannot
repair this particular coordinate-line constructor. This statement is
distinct from the finite nearest-plane sampler: its LLL basis changes
also include nonscalar integer mixing. The obstruction depends on the
fixed ideal/field identification and does not preclude rational changes
of that identification.

There is nevertheless a concrete rational descent for the same
minimum. Set \(\tau_v=c\sigma\). Exact checks give
\(\tau_v^2=1\), \(\tau_vJ=-J\tau_v\), and
\(H\circ\tau_v=H\). In the original integral basis its denominator
is only 31. The numerator has rank two modulo 31, giving

\[
[I:I\cap\tau_vI]=31^2=961.
\]

Two integer rank-16 eigenbases have concatenated determinant 961;
they split the overlap exactly. The fixed module contains \(v\), and
the anti-fixed module contains \(Jv\), so each has minimum 19. This
is a genuine rational commensurator outside the all-unit coordinate
family. It remains a witness-derived verification: no selector for an
unknown shortest vector is provided.

For comparison, there is an input-known positive pilot requiring no
unknown minimum to choose the involution. The standard \(\sigma\)
has fixed module

\[
I\cap K'=(193,\eta-151).
\]

Indeed the valuations at the two roots over \(151=94^2\bmod193\)
must both be at least one, while the denominator prime at
\(154^2=170\bmod193\) is canceled by its conjugate constraint.
The explicit \(x=-1+\eta-\eta^4\) lies in this module because
\(-1+151-151^4=0\bmod193\), and has energies

\[
q(x)=3,\qquad (8q+q\circ(1+J+J^3))(x)=31,
\qquad H(x)=25.
\]

Thus the input-known \(\sigma\)-line solves the base pilot and the
minimum-31 pilot, but misses every minimum in the adversarial metric
above. The [exact data](../code/experiments/unit_line_obstruction_data.json)
and [report](../code/experiments/unit_line_obstruction.json) distinguish these
positive instances from the all-unit obstruction. None is a new Lean
theorem or a uniform complexity bound.
