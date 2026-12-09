# Acquiring boundary potentials for the guarded monic cycle

Alexander Kolpakov

On the all-input guarded monic compiler, a boundary potential on scalar heights can certify the original signed minimum and recover a winning word. Fix \(k\) binary tests of a height. Allow an independent slope and intercept for each of their \(2^k\) joint outcomes. One can compute the best certified mean in this family, decide whether it equals the actual mean, and recover a winner whenever equality holds. For \(D\) physical integer coordinates per site, the cost is
\[
        2^{O((D+k)\log(2+D+k))}\operatorname{poly}(n,\beta),
\]
where \(\beta\) includes the written bit lengths of the compiler data and the tests. An explicit unary family requires at least \(n-2\) literal bit positions. There is also an optimal potential computable everywhere from the compiler data whose remaining edge minimization has exactly the original optimum value divided by \(n\). [Guarded monic compiler](UNIT_LAG_INTEGER_KERNEL_FIRST_MINIMUM.md) · [Free-period minimum](MONIC_FREE_PERIOD_MINIMUM.md)

## The finite graph and its certificate

Let \(m>1\) be the odd numerator modulus, \(\alpha\) the integer energy scale and \(L=\alpha m^2\). A physical record \(y=(v,z)\in\mathbb Z^D\) gives an edge \(u\to v\) with \(u=-\gamma v-c\cdot z\) and \(q(y)=v^2+\|z\|^2\). Retain \(1\le |u|,|v|\le\lfloor\sqrt L\rfloor\) and \(q(y)\le L\). Write \(\mu\) for the squared signed first minimum at dyadic length \(n\). The infinite nonzero-height graph has minimum ordinary cycle mean \(\mu/n\). A signed winner followed by its negative attains it in the finite graph since \(\mu<L/4\) and each of its heights and records is individually charged. Conversely every finite cycle is also an infinite-graph cycle. Every simple cycle attaining this mean has length \(2n\) and either half yields a signed winner. [Free-period theorem and recovery](MONIC_FREE_PERIOD_MINIMUM.md#minimum-mean-cost-with-the-zero-vertex-removed)

Each named test checks whether \(a_i s+b_i\bmod q_i\) lies in a specified cyclic interval of integer residues, with \(q_i\ge1\). Write \(\sigma(s)\in\{0,1\}^k\) for the full address. Maximize \(\eta\) over rational coefficients of \(p(s)=A_{\sigma(s)}s+B_{\sigma(s)}\) subject to
\[
                   \eta \le q(y)+p(u)-p(v)                 \tag{1}
\]
on every retained record. Summing (1) around a cycle bounds \(\eta\) by its mean. The zero potential with \(\eta=0\) is feasible. The finite rational LP attains its optimum.

For separation, try all \(4^k\) address pairs and both endpoint signs independently. In a fixed pair, each asserted test or its complement is one cyclic interval, represented by
\[
             l_i\le a_i s+b_i-q_i t_i\le h_i,\qquad t_i\in\mathbb Z,
             \qquad h_i-l_i<q_i .
\]
An empty interval rejects the pair. A full interval may use \([0,q_i-1]\). Each represented residue has a unique carry for the selected interval. Impose the two height bounds, the physical ball, and a strict violation of (1). Clearing the proposed coefficient denominators turns strictness into an integer gap of one. These are linear or convex quadratic integer inequalities in at most \(D+2k\) variables. The ball bounds \(y\), and the interval bounds give binary bounds for every carry. An integer witness supplies the actual separating LP row. [Hildebrand and Köppe, bounded quasiconvex polynomial integer optimization](https://arxiv.org/abs/1006.4661)

There are \(2^{k+1}+1\) LP variables. Each physical LP row has integer entries of magnitude at most \(L+1\). Splitting variables into positive and negative parts gives a pointed formulation with a basic optimum, so Cramer's rule gives an optimal representative of polynomial bit length in \(2^k,\log(2+L)\). Add this enclosing box and use rational LP optimization by strong separation, including on lower-dimensional faces. Its polynomial overhead in \(2^k\) and the row encoding lengths, and the \(4^k\) bounded integer programs per separation call, fit the stated time.

At an optimal potential enumerate every tight record. In each address pair and sign choice, try every parity of the \(D+2k\) integers and ask the same convex feasibility question with nonpositive slack. Two distinct physical records of the same parity would have a feasible integer midpoint for all linear conditions and the physical ball. Strict convexity of \(q\) would make (1) false there. The unique carries rule out multiple realizations of the same record in a fixed pair. Thus one answer per parity suffices. Search the resulting explicit directed graph for a simple cycle, retaining its physical records. Such a cycle has mean \(\eta\). Conversely if \(\eta=\mu/n\), all edges of every minimum-mean cycle are tight by summation of nonnegative slacks. This gives an exact success test and the signed witness with the same bit bound, including an unsuccessful search.

## How many addresses can meet a winning sweep?

Use the unary numerator \(m(S-X)^{-1}R\) with \(S=2^n,\ m=S^n+1\) and dyadic \(n\ge4\). A minimum-mean cycle contains a positive sweep through the \(n\) distinct powers \(S^{n-1},\ldots,1\). For each regular edge \(S^{j+1}\to S^j\), its attaining physical record is \(S^j\) times one fixed nonzero record, hence costs \(C S^{2j}\) with \(C>0\). This follows directly by inserting the predecessor \(S v\) in the compiler's local rails. [Explicit winning numerator](UNIT_LAG_INTEGER_KERNEL_FIRST_MINIMUM.md#a-limitation-that-persists-when-the-packing-weights-can-change) · [Regular-site records](REVERSIBLE_PORT_CYCLES.md#two-alternating-locally-symmetric-edges-can-encode-the-original-minimum)

If (1) attains the true mean, every regular edge is tight. Summing its equality gives, at these \(n\) positive powers,
\[
         p(s)=p(1)+\eta\log_S s-C\,\frac{s^2-1}{S^2-1}.
\]
The right side is strictly concave on \(s>0\) since \(C>0\) and \(\eta=\mu/n>0\). Any affine piece therefore agrees at at most two sweep heights. Every exact bank needs at least \(\lceil n/2\rceil\) distinct addresses on this sweep, including banks with shifted or multiplied modular tests. For literal binary digits of the integer height, \(S^j=2^{nj}\) has just one set bit. Selecting \(k\) arbitrary bit positions leaves at least \(n-k\) of the sweep heights in the same all-zero address. Hence \(k\ge n-2\). This last bound uses the literal digits on positive heights.

## An optimal potential evaluated on one named height

Use the numerator ratios \(c'_1=1,c'_2,\ldots,c'_r\) relative to the first rail and the unit \(\xi\) with \(\xi^n=-1\bmod m\). Let \([\,\cdot\,]_m\) be the centered integer representative and set
\[
 E(s)=\sum_{j=1}^r[c'_j s]_m^2,\qquad
 \overline E(s)=\frac1n\sum_{h=0}^{n-1}E(\xi^{-h}s).
\]
On each retained physical edge, both the current record and the preceding scalar meet the guard. Every individual packed residual vanishes, so \(v\equiv\xi u\bmod m\) and the source coordinates \(x_j\equiv c'_j v\bmod m\) are defined on this site. The compiler's two-square identity gives the local equality
\[
                  q(y)=\alpha\sum_j x_j^2+K(u^2-v^2),
\]
where \(K=(1+t^2)/m^2\) for the integer rotation parameter \(t\). Indeed the delayed rail contributes \(K u^2\) in place of \(K v^2\), with all instantaneous equalizing rails unchanged. [Local rotation and energy scale](UNIT_LAG_INTEGER_KERNEL_FIRST_MINIMUM.md#a-rotation-preserving-every-numerator-grade)

Take
\[
          p(s)=-K s^2+\frac{\alpha}{n}
                  \sum_{h=0}^{n-1}(n-1-h)\,E(\xi^{-h}s).
\]
The residue sum in \(p(v)-p(u)\) is \(\alpha(E(v)-\overline E(v))\) because \(E\) is even and \(\xi^n=-1\bmod m\). Substitution into (1) gives the corrected cost exactly as
\[
          q(y)+p(u)-p(v)
                =\alpha\left(\sum_j x_j^2-E(v)\right)+\alpha\overline E(v).
\]
The parenthesis is nonnegative. For a nonzero residue label, the \(n\) centered sites give a feasible signed numerator word, so \(\alpha\overline E(v)\ge\mu/n\). For residue zero, the actual nonzero height \(v\) is a multiple of \(m\), giving corrected cost at least \(L\). A signed winner has centered source sites, and its doubled cycle attains \(\mu/n\) on every edge. Thus the minimum corrected cost over the retained edges equals \(\mu/n\). At any attaining edge the centered orbit of its nonzero residue recovers a signed winner.

The potential costs \(O(rn)\) binary arithmetic operations on polynomial-bit integers per named height, using the supplied compiler data. Any oracle minimizing this corrected edge cost would therefore select the original minimum. The bounded integer separation proof above uses the affine formula inside each named address. Its cost does not apply to separation of this orbit sum.
