# A state prepared from two integer moment registers

Given the full fixed-rank input, form its systematic graph
\(e=Hx\pmod Q\). Take \(T\) to be the energy of its lifted feasible
incumbent and choose \(Q>2\sqrt{T_0}\) in the reduction, where
\(T<T_0\). The reduction sends a graph minimizer back to an original
minimizer. Write \(d\) for the number of free coordinates and \(m\)
for the number of error coordinates. Every graph word through \(T\)
has nonzero free part and unique centered error coordinates. Its signed
scalar orbit has \(2n\) distinct free parts. [Systematic graph reduction](DYADIC_GRAPH_LIFT.md)

## Encoding graph membership and energy

Put \(D=\lfloor\sqrt T\rfloor\). Start with independent integer
coordinates \(x_i,e_j\in[-D,D]\), and remove the slice \(x=0\).
For each row, let \([l_j,h_j]\) enclose the exact range of
\(e_j-(Hx)_j\) on these intervals, obtained by signed endpoint sums.
Add one independent integer coordinate
\[
 w_j\in[\lceil l_j/Q\rceil,\lfloor h_j/Q\rfloor].
\]
The following definitions also work on any prescribed rectangular
subintervals, keeping the original radix, coefficients and wrap ranges
fixed throughout all descendant prefixes. Choose an input bound \(U\)
on every \(|r_j|\), where \(r=e-Hx-Qw\), using interval endpoints.
Choose \(M>2U+1\), and set
\[
 A=\sum_{j=0}^{m-1} M^j r_j,\qquad V=\|x\|^2+\|e\|^2,
 \qquad S=V+(T+1)A^2 .
\]
All quantities are integers. If \(A=0\), reduction modulo \(M\) gives
\(r_0=0\) from its size bound. Division by \(M\) gives the same
conclusion successively at every row. Consequently \(S\le T\) holds
exactly for trials with \(r=0\) and \(V\le T\). Each physical graph
word through \(T\) has exactly one such representation: its unique
error is centered, and \(w=(e-Hx)/Q\) is forced. Each occupied integer
score through the incumbent therefore occurs at least \(2n\) times.
Every trial with \(x\ne0\), including a failed trial, has the
well-defined physical output \((x,\operatorname{center}_Q(Hx))\).

## Exact moments at arbitrary numerical height

On any rectangular prefix compute
\[
 D_{a,b}=\sum_{\text{trials}}V^aA^b,\qquad
 2a+b\le2k .
\]
There are exactly \((k+1)^2\) entries. Start with \(D_{0,0}=1\) and
all other entries zero. Each next signed digit \(z\in[l,h]\) adds
\(c z^2\) to \(V\) and \(\lambda z\) to \(A\). The coefficient
\(c\) is one on free and error coordinates, zero on wrap coordinates,
and \(\lambda\) is its coefficient in the written linear form \(A\).
With \(P_t=\sum_{z=l}^h z^t\), the exact update is
\[
 D'_{a,b}=\sum_{i=0}^{a}\sum_{j=0}^{b}
 \binom ai\binom bj\,c^{a-i}\lambda^{b-j}
 P_{2(a-i)+b-j}D_{i,j}.
\]
The term with exponent zero has coefficient one, including when
\(c=0\). The powers through \(2k\) require only interval endpoints.
Telescoping \((z+1)^{t+1}-z^{t+1}\) gives
\[
 (t+1)P_t=(h+1)^{t+1}-l^{t+1}
          -\sum_{j<t}\binom{t+1}{j}P_j .
\]
Finally, for \(0\le t\le k\),
\[
 m_t=\sum S^t=\sum_{a=0}^t
       \binom ta(T+1)^{t-a}D_{a,2(t-a)} .
\]
Subtract the same transfer with all free coordinates pinned to zero
if the prefix contains that slice. It is essential to use the original
wrap domains in the subtracted term. Binary prefix intervals of any
free digit can be imposed by endpoint intersection.

An entire prefix calculation uses \(O((d+2m)(k+1)^4)\) integer
arithmetic operations and \(O((k+1)^2)\) moment entries, apart from
the input arrays. This includes a second transfer for \(x=0\).
The packed coefficients have bit length
\(O(m\log(2M)+\log(2Q)+\log(2+\max|H_{ji}|)+\log(d+m+1))\).
Interval products bound the logarithm of the number of trials.
Absolute values of all signed mixed sums are bounded by that number
times the corresponding products of interval bounds. The binomial
coefficients and partial sums add polynomially many bits in \(k\) and
the input length. The bit cost is therefore polynomial in the requested
order and the full input length, even when a single physical interval
and a single wrap interval each contain exponentially many integers.

## Keeping the wrap intervals short

Fix signed place widths that cover the complete free box. Let \(L\)
be the total number of free bits, and write \(x=\sum_{s=1}^L v_s b_s\)
in two's complement, with \(b_s\in\{0,1\}\); each \(v_s\) is a
signed power of two on one free coordinate. Reduce **each preweighted
column** separately:
\[
 c_{js}=\operatorname{center}_Q((Hv_s)_j),\qquad
 h_j(b)=\sum_s c_{js} b_s .
\]
Then \(h_j(b)\equiv(Hx)_j\bmod Q\) and \(|h_j(b)|\le LQ/2\).
For a true trial \(|e_j|\le D<Q/2\); its unique local wrap
\(w'_j=(e_j-h_j(b))/Q\) satisfies \(|w'_j|<(L+1)/2\).
Use \([-\lfloor L/2\rfloor,\lfloor L/2\rfloor]\) independently on
each row. The packed residual is now \(e_j-h_j(b)-Qw'_j\).
For example \(U=D+LQ/2+Q\lfloor L/2\rfloor\) suffices. All original
low-energy words survive with one wrap tuple. Higher trial scores and
their normalization may change under this representation. Its
coefficients and signed widths must stay fixed throughout prefix
calculations. [Related bit-column energy lift](BITLIFT_SPECTRAL_WINDOWS.md)

Bit processing preserves polynomial order cost. Within one current free
coordinate store its partial signed value \(t\) and retain moments
\(\sum V^a A^b t^c\) for \(2a+b+c\le2k\), with \(V\) containing
completed coordinates only. Each bit translates \(t\) by its signed
place and \(A\) by its packed coefficient. The two binomial expansions
take \(O((k+1)^5)\) arithmetic operations per bit and
\(O((k+1)^3)\) entries per comparison state. Compare the ordered
unsigned encoding \(x_i+2^{w_i-1}\) against its fixed interval using
two tightness flags and flip its top bit to obtain the sign-place bit.
At the end of this coordinate substitute \(V+t^2\) for \(V\), sum over
the comparison flags and discard the local \(t\) index. Binary prefix
constraints use the same flags. Error and wrap coordinates then use
the ordinary signed-interval recurrence above. The total work per
prefix is \(O(L(k+1)^5+m(k+1)^4)\) integer operations, including
the zero-slice subtraction. In particular neither large wraps nor the
number of possible residual vectors are an array dimension.

## Selecting or preparing the physical state

For any written rational polynomial \(P\), choose the moment order to
cover \(P^2\). The root and prefix contractions give the exact sums of
\(P(S)^2\). If the root sum is positive, the prepared state is
\[
 \sum_{x\ne0}\sqrt{\frac{W(x)}{Z}}\,
  |x,\operatorname{center}_Q(Hx)\rangle ,\qquad
 W(x)=\sum_{e,w}P(S(x,e,w))^2,\qquad Z=\sum_{x\ne0}W(x).
\]
Choose free-coordinate bits by their two nonnegative conditional
masses, reversibly clear their calculation and compute the centered
error from the final free word. The error and wrap trial registers
were marginalized in every prefix. The output has one amplitude per
graph word. Rational mass ratios and the logarithm of the number of
prefixes give polynomial-bit precision for approximate rotations: for
example, use absolute mass error smaller than the requested squared
state error times \(Z\) divided by twice the number of binary prefixes.
With exact integer moment arithmetic the mass sums require no
approximation. Division and rotation synthesis can then use the
requested precision.

At an integer candidate \(a\in[1,T]\) put
\[
 J_a=\sum_{x\ne0,e,w}\bigl(1-(S-a)^2\bigr)P(S)^2.
\]
When \(J_a>0\), any prefix with positive signed sum has a positive
child since the two child sums add exactly. Follow a positive child
until the free word is fixed. At least one of its completions must
have integer score \(a\); every other completion contributes a
nonpositive summand. Compute \(\operatorname{center}_Q(Hx)\) and verify
its energy directly. The error and wrap digits need not be recovered
by search. The normalized state above puts probability at least
\(J_a/Z\) on physical energy \(a\), since trials of score \(a\)
have that physical output. Trying a polynomial and candidate costs
polynomial bit work; acquiring a passing polynomial and establishing
that every lower energy is empty are additional requirements. The
moment-based spectral tests address all candidate integers through a
large written incumbent. [Acquisition and exclusion tests](BITLIFT_SPECTRAL_WINDOWS.md)

## Checked transfer costs

The ordinary-coordinate replay used the mixed two-dimensional graph
\(Q=8\), \(H=5+2X\), \(T=15\). It matched moments through order four
against 115,248 explicit nonzero-free-part trials, including signed
prefixes. Its 20 low trials all had an active wrap. Their minimum
was six. A second mixed graph used a 181-bit modulus and a 141-bit
threshold. Each physical interval had \(2^{71}+1\) values; each wrap
interval contained more than \(2^{70}\). Order five used 36 mixed
moments, 12 coordinate passes and 3,332 binomial summands at the
root, including the zero-slice subtraction. Independent closed-form
zeroth and first moments and signed-prefix additivity agreed.

The bitwise packed transfer also matched direct enumeration through
order three on the small graph, retaining exactly the same 20 low
words. On the dense 181-bit graph, two free coordinates of width
\(2^{71}\) used 142 fixed bits. Each wrap interval shrank to 143
integers. The root order-two calculation used 22 local moment triples,
at most three simultaneous bound-comparison states, 36,120 bit
binomial summands and 208 ordinary binomial summands. The independent
calculation used the mean and variance of a linear form in 142 fair
bits. It matched both initial moments after subtracting the zero
slice, and the two signed-prefix contractions summed to the root
through order two. [Packed integer transfer replay](../code/experiments/packed_graph_moments.py)

The transfer bounds hold for every full input. A quasipolynomial moment
order would still have quasipolynomial transfer cost. A uniform bound of
that size for a successful minimum certificate is still open.
