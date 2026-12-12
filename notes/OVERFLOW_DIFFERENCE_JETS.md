# Physical affine cuts from a Gram of key differences

Finish the first overflowing pass of the rounded singleton search at exact physical grade \(B\). Take any paid bridge/terminal/carry chart. Its actual partial paths are independent sets \(X,Y\), with padded physical words \(x,y\) and scalar keys \(s(x),t(y)\) that have incorporated the terminal target. A genuine native path in this chart is precisely a pair with \(s=t\). Put
\[
                 z=(x+y,1),\qquad \Delta=s(x)-t(y).
\]
The fact that all pairs have the correct physical grade holds because the bridge and terminal states already specify the corresponding child grades. This note prices a whole family of exact or violated affine constraints without naming the exact keys. [Overflow charts](OVERFLOW_COMMON_KEY_REGRESSION.md)

## Acquire every affine row encoded by a polynomial difference identity

For an order \(r\), form the unnormalized block Gram
\[
        G_{ij}=\sum_{x,y} z z^{\mathsf T}\Delta^{i+j},
              \qquad 0\le i,j\le r.
\]
This is the positive semidefinite Gram of the physical feature rows \((z,\Delta z,\ldots,\Delta^r z)\). It is assembled before imposing any exact key match. Its kernel is the vector polynomials \(v(T)=\sum_{i=0}^r v_iT^i\) such that \(v(\Delta)\cdot z=0\) on every Cartesian pair. Thus the constant projection \(v(0)\) gives exact affine rows on **all genuine pairs**. A row supported just at the last coordinate certifies the chart empty. Otherwise compute the integral affine section in the original coordinates, intersect with the original prime and use the original cap and actual chart checks. No Fourier approximation or sign-key listing enters the cut.

The price uses only marginal moments. On each side keep powers of the scalar key through \(2r\), together with the first and second physical moments times these powers. Give the left augmented height coordinate one and the right height zero. For each \(k\), expand \((s-t)^k\) by the binomial formula. The contribution at exponents \(a+b=k\) is, up to its signed binomial coefficient,
\[
   M^{(2)}_{L,a}M^{(0)}_{R,b}+M^{(0)}_{L,a}M^{(2)}_{R,b}
       +M^{(1)}_{L,a}(M^{(1)}_{R,b})^{\mathsf T}
       +M^{(1)}_{R,b}(M^{(1)}_{L,a})^{\mathsf T}.
\]
Every child moment is computed by a binomial translation in the additive raw key and an additive update of its physical digit. The reverse pass for a terminal includes the sign of the right raw error and a final known shift. Pay one forward pass and one backward pass per terminal. The number of block rows is \((r+1)(n+1)\). The moment and linear-algebra costs are polynomial in the paid graph size, \(r,n\), and the bit lengths of the raw keys and counts. The physical continuation still needs a paid affine solver, for example pivot enumeration at polylogarithmic residual dimension and polynomial numerical cap. These costs include all bridge charts and all empty sections.

## Few violating differences are sufficient, with a restriction for wide children

Suppose an unknown affine row \(a\cdot z=0\) holds on all exact joins and has at most \(r\) distinct violating values of \(\Delta\) on the whole Cartesian chart. They are nonzero. The vector polynomial
\[
          v(T)=a\prod_{\delta:\ \text{some pair at }\delta
                                  \text{ violates the row}}(T-\delta)
\]
is in the block Gram kernel and \(v(0)\) is a nonzero multiple of \(a\). Thus the algorithm simultaneously recovers every such unknown affine row, including rows with arbitrarily many violating pairs. The numerical range of a difference contributes only by its bit length. This differs from finding a modulus that avoids all the violating differences. The vector kernel also contains identities with coefficient directions that change with the exponent.

For any **written** proposed affine row \(a\), the same acquisition gives the scalar moments \(\sum (a\cdot z)^2\Delta^j\). If there are at most \(r\) attained violating differences, the least monic Hankel kernel polynomial is their support polynomial. This follows from positivity of the nonzero weights and Vandermonde independence. A missing zero root certifies that \(a\) is a valid cut. If zero is a root, \(P(T)/(TP'(0))\) is a selector equal to one at zero and zero at the other violating differences. Pricing the nonnegative guard \((a\cdot z)^2[P(\Delta)/(\Delta P'(0))]^2\), where the quotient is evaluated as a polynomial, yields a positive sum. Retain a positive prefix sum on each side to recover a true native pair that violates the proposed cut. No scale or prime scan is needed in this branch.

There is a simple limitation to the scalar sparsity hypothesis. If the left reading is nonconstant, choose two left partials with unequal readings. For each distinct right key \(t\), at least one of the two pairs using that key violates the affine constraint. For a fixed left anchor, the mapping from a right key to its raw difference is injective. Thus there are at least half as many distinct bad differences as distinct right keys. Symmetrically a nonconstant right reading gives at least half as many bad differences as distinct left keys. If both key sets have size greater than \(2r\), every affine row with at most \(r\) bad differences already holds throughout the Cartesian chart. The argument also applies to integer congruences and to an error tolerance when the two chosen readings differ by more than twice that tolerance.

This limitation leaves room for vector identities. For instance take left and right payloads carrying \(s,s^2\) and \(t,t^2\), respectively. The row \(s^2-t^2=0\) at the match can violate many distinct nonzero differences, yet \((s^2-t^2)-\Delta(s+t)=0\) is a degree-one vector identity. The replay verifies this example with 21 keys on each side and 38 distinct violating differences. It also checks the acquired mixed Gram against direct pair summation on an actual rounded chart.

## Native first-overflow replays

The bridge is the widest internal layer of the first overflowing graph. The solver handles all its charts and obtains exact affine constraints from the moment kernel. It then checks the original affine balls, with no prescribed native words. Independent native matching verifies every complete output and all lower empty grades.

| Native input | Jet degree | Parent charts | Empty affine charts | Largest remaining native dimension | Physical visits | Minimum words |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| \(n=8,p=337,B=6\) | 1 | 101 | 80 | 3 | 20 | 16 |
| Same | 2 | 101 | 84 | 1 | 18 | 16 |
| \(n=16,p=641,B=4\) | 1 | 229 | 167 | 6 | 162 | 96 |
| Same | 2 | 229 | 169 | 2 | 146 | 96 |

The source prices 380 and 1,474 child moment-arc updates, respectively, with the higher jet degree increasing each arc's work. Every chart additionally pays exact block elimination and any resulting HNF. On the degree-16 input the earlier degree-two common scalar-key regression left native affine charts of dimension nine. Already the degree-one difference jet adds up to seven equations on one chart. The counts measure genuine changes in the candidate sections and geometric visits. They leave total elapsed-time gains and uniform growth bounds separate. [Replay](../code/experiments/overflow_difference_jets.py) · [Earlier common scalar-key fit](OVERFLOW_COMMON_KEY_REGRESSION.md)
