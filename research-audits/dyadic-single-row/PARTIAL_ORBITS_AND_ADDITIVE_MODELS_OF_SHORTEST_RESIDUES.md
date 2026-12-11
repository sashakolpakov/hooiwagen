# How many sites of a cyclic residue word can fit a short additive model?

Let \(q>1\) be odd, \(n\ge2\) dyadic and \(\xi^n=-1\bmod q\). On one track of the cyclic cube the normalized coefficients of a centered label \(k\ne0\bmod q\) are \([k a\xi^i]_q/q\), with a unit amplitude \(a\). Brackets denote centered integer representatives. Put \(m=q/\gcd(k,q)\). After canceling the common denominator these coefficients are \(v_i/m\), where \(v_i=[w\xi^i]_m\) and \(w\) is a unit modulo \(m\). All error bounds below are in these **integer numerator units**. The result allows composite effective orders, real parameters, modular wraparound and an unknown subset of good sites. [Minimum-preserving cyclic presentation](SAME_RANK_CYCLIC_CUBE.md)

## Growth of every partial orbit

Take \(C=\lceil n^{3/2}m^{1/n}\rceil\). For a set \(S\) of \(g\) positions let
\[
    A_S=\left\{\sum_{i\in S} z_i v_i\bmod m:\ z_i\in\mathbb Z,\ |z_i|\le C\right\}.
\]
Then \(|A_S|\ge m^{g/n}\) for **every** \(S\).

First the full set of positions gives all residues. In the power basis of \(R=\mathbb Z[\zeta_{2n}]\), evaluation at \(\xi\bmod m\) has kernel an ideal of index \(m\). The integer coefficient cube \([0,\lfloor m^{1/n}\rfloor]^n\) has more than \(m\) points, so a nonzero difference \(b\) in the kernel has Euclidean length at most \(\sqrt n\,m^{1/n}\). Its \(n\) signed rotations are independent because multiplication by \(b\) in the field is invertible. They all vanish at \(\xi\), and have equal length. For any residue take an integer coefficient lift, express it in the real basis of these rotations and round its basis coordinates to nearest integers. Subtracting that lattice word gives a lift of length at most \(n^{3/2}m^{1/n}/2\), hence with each coefficient in the required box. Multiplication by the unit \(w\) permutes the outputs. [Full-orbit rounding and frequency charts](PIVOT_PHASE_ARRANGEMENTS_FOR_THE_COUPLED_CYCLIC_RESIDUE_COST.md)

For each of the \(m\) totals choose its lexicographically least tuple in that box, and let \(Z\) be the tuple for a uniformly chosen total. Its entropy is \(\log m\). For every subset \(T\), the coordinates \(Z_T\) form the lexicographically least subtuple for their own partial sum. Otherwise a replacement holding the other coordinates fixed improves the original tuple at its first change. Hence \(H(Z_T)\le\log |A_T|\). The subsets \(S+j\) modulo \(n\), with multiplicities for \(0\le j<n\), cover each coordinate \(g\) times. By the chain rule and monotonicity under conditioning, the sum of their subtuple entropies is at least \(g H(Z)\): for each subtuple condition each coordinate on its earlier coordinates in the subtuple, then on all earlier coordinates to obtain a lower bound. Also \(|A_{S+j}|=|A_S|\), since rotation multiplies the sumset by a unit and the symmetric boxes absorb the signs at the seam. This proves the bound. The entropy step is the classical uniform-cover inequality for sumsets, specialized here to the rotated coefficient boxes. [Gyarmati, Matolcsi and Ruzsa](https://arxiv.org/abs/0707.2707) · [Madiman, Marcus and Tetali](https://arxiv.org/abs/0901.0055)

## Unknown generators, offset and errors

Suppose on \(g\) sites each \(v_i\) is within circular distance \(E\ge0\) in \(\mathbb R/m\mathbb Z\) of
\[
            \theta_0+\sum_{j=1}^d c_{ij}\theta_j,\qquad
            c_{ij}\in\mathbb Z,\quad |c_{ij}|\le H,\quad H\ge1.
\]
Neither the sites nor the coefficients nor the real parameters need to be known. Put \(E_1=\max(1,\lceil E+(1+dH)/2\rceil)\). Rounding the parameters to integers leaves, at each site, one integral error of magnitude at most \(E_1\) after a multiple of \(m\) is removed. The entire partial sumset therefore has cardinality at most
\[
          (1+2gC)(1+2gCH)^d(1+2gCE_1).
\]
Each factor counts the possible summed coefficients of one generator, including the offset and the integer error unit. Since \(C\le2 n^{3/2}m^{1/n}\), comparison with the lower bound gives
\[
       m^{(g-d-2)/n}\le (5n^{5/2})^{d+2} H^d E_1.                 \tag{1}
\]
For integral exact models the error factor can be dropped, and without an offset its factor can be dropped. A bounded set of monomials in shared unknown parameters is also covered by taking the distinct monomial values as independent generators whenever the evaluated values are real and the written integer coefficients obey the same height bound.

At a nonzero shortest label of the strict cube reduction, \(m>2^n\). In fact \(x=\sum_i (v_i/m)\zeta^i\) is a nonzero element of the inverse of \(P=(m,\zeta-\xi^{-1})\): multiplication by \(m\) or \(\zeta-\xi^{-1}\) makes every coefficient integral, including at the signed seam. The norm of \(P\) is \(m\). Hence \(m|N(x)|=[R:xP]\ge1\), and Parseval with AM–GM gives \(\|x\|_2^2\ge m^{-2/n}\). The full cube minimum has squared norm strictly less than \(1/4\); this applies to each track, even when the minimizing label is a nonunit. Thus (1) implies
\[
     g\le d+2+(d+2)\log_2(5n^{5/2})+d\log_2 H+\log_2 E_1 .
\]
In particular at polynomial coefficient and error bounds only \(O((d+1)\log n)\) sites of one winning track can fit this model (for \(d\le n\)). This bound already optimizes over all choices of the sites and parameters. It applies to approximation of the **actual centered numerators** at the stated physical scale. Polynomial accuracy for normalized phases, local recurrences, and the sparse *carries* obtained by applying a large integer matrix impose different conditions. [Sparse carry example with all positions occupied](FAST_COORDINATES_IN_PERIODIC_CARRY_EQUATIONS.md)

For a general cyclic presentation outside the strict construction, (1) has a direct algorithmic consequence. For stated parameters with \(g>d+2\), take the explicit integer upper bound for \(m\) obtained by raising its right hand side to \(n/(g-d-2)\) and rounding up. One can instead round to the next power of two using integer comparisons. Test the divisors of \(q\) up to this bound, by scanning integers, and test every class of each such additive order. This costs a quadratic polynomial in the numerical order bound and a polynomial in the written input size, with no factoring. Exact score comparison finds a true minimum whenever the class promise covers one. The inequality also explains why this particular route to small order cannot cover minima in the strict universal presentation.
