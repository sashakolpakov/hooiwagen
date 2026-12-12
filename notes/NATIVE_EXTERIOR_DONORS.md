# Reusing a native determinant as an affine conductor reading

On the degree-64 input \((p,\omega)=(70657,315)\), determinants of pairs of longer native words yield five candidate lower-field readings. Applying the same five readings to other longer rows gives four shortest signed rotation orbits. The homogeneous lines through all 129 source rows give none. Three of the four successful readings can only be obtained from source pairs omitting the receiving row, among the pairs and orientations tested. [Exact replay](../code/experiments/native_exterior_donors.py)

## The affine price

Let \(X=\zeta_{2n}\), \(Y=X^2\), \(S=\mathbb Z[Y]\), \(F=\mathbb Q(Y)\), \(P=(p,X-\omega)\), and \(Q=(p,Y-\omega^2)\subset S\). Use the original coefficient squared norm. Write an unknown native word as \(x=a+Xb\) and a written nonzero native row as \(g=c+Xd\). Its determinant with \(x\) is
\[
                       D_g(x)=cb-da\in S .
\]
At \(Y=\omega^2\), both slot pairs satisfy the same native linear equation. Consequently \(D_g(x)\in Q\). More precisely, for any integral lift \(s\) of \(\omega\bmod Q\),
\[
                  D_g(P)=(c+sd)S+dQ.
\]
Indeed write \(a=t-sb\) with \(t\in Q\); independently varying \(b\in S,t\in Q\) gives the formula. It equals \(Q(c,d)\) if \(d\) is a unit at \(Q\), by comparing valuations there and at every other prime. The first formula applies without this assumption.

A named \(\delta\in S\) gives one affine exact equation on the **actual physical word**. Its rational kernel is \(Fg\). If an integral native lift exists, the complete fiber is one translate of \(P\cap Fg\). Integer normal form applied to the determinant map on a basis of \(P\) obtains the lift and kernel, or certifies emptiness. Orthogonal projection of the origin onto the affine space gives a lower-field CVP with the induced original metric; add the fixed squared orthogonal distance to its objective. With zero forbidden and \(\delta=0\), the problem on the line is nonzero SVP. This general reduction charges a separate rank-one lower-field price for each named affine line. It gives no uniform upper bound for that price.

Generate candidate \(\delta\)'s **before** choosing \(x\), for example by applying the determinant to two written native rows and retaining small nonzero values. A different receiving row \(g\) can then convert that area to a new affine line. Another source is the actual first shell of the ordinary lower ideal \(Q\). In either case the input need only supply one representative from each signed \(Y\)-rotation orbit: if \(D_g(x)=\pm Y^j\delta\), then \(D_g(\pm Y^{-j}x)=\delta\), preserving the original energy and prime. This normalization applies to the native homogeneous objective used here.

There is an exact small-grade implementation whenever \(cd\ne0\). In every physical pair of energy at most \(B\), some half has energy at most \(\lfloor B/2\rfloor\). Enumerate the possible values of that half in each of the two slots. The other half is forced, by \(b=(\delta+da)/c\) or \(a=(cb-\delta)/d\). Check integrality, energy and native membership. One may use an auxiliary split prime larger than \(2\sqrt B\) at which the divisor is invertible. Center the modular quotient's physical coefficients, then check the exact determinant over \(S\). An affordable integral quotient is recovered exactly because every coefficient has absolute value at most \(\sqrt B\). The number of halfwords grows with \(B\).

## Blind test at cap five

The replay requires NumPy and python-flint. Run it from the repository root with `python3 experiments/native_exterior_donors.py` in an environment containing both packages.

The input pool contains 129 native donors of energy six. In the inherited deterministic order these are \(g_i=c_i+Xd_i\), with \(q(c_i)=4\) and \(d_i=1-Y^{j_i}\), \(1\le j_i\le16\). Generating them costs 575,424 lower-word trials, including all signed four-unit and single-double possibilities for \(c_i\). [Anchor construction and earlier half-reading search](NATIVE_SEPARATE_HALF_READINGS.md)

Try all \(\binom{129}2=8256\) values \(D_{g_i}(g_j)\) for \(i<j\). Also try the 8,385 values \(D_{g_i}(Xg_j)=c_i c_j-Yd_i d_j\) for \(i\le j\), using symmetry in the two indices. These cover all independent signed rotations of the two source rows up to a signed lower rotation and sign: rotating once exchanges the two slots, and rotating twice multiplies a row by \(Y\). Rotating both rows once multiplies the determinant by \(-Y\). This also lets the receiving row stay in its written orientation when pricing signed upper rotation orbits. Retain every nonzero candidate of energy at most six. The nine surviving records yield five signed lower orbits, all at energy six.

For each of these five values, and zero as a control, price all 129 receiving rows. At cap five the cheaper-half catalog contains \(1+64+4\binom{32}2=2049\) words through energy two. The 774 affine lines including the controls require 3,171,852 halfword trials over both assignments. The auxiliary primes used for exact physical reconstruction were 193, 257 and 449. The test prices every original word through five on each line, including a possible zero slot. It excludes the all-zero word.

| Supplying row indices, starting at zero | Receiving row attaining the cap | Physical orbits |
| --- | ---: | ---: |
| \((3,63),(3,64),(63,64)\) | 75 | 1 |
| \((59,X\cdot110)\) | 119 | 1 |
| \((22,115)\) | 45 | 1 |
| \((10,104)\) | none | 0 |
| \((35,80),(63,91),(91,97)\) | 91 | 1 |

Here \(X\cdot110\) means \(Xg_{110}\); all other inputs in the table have their original orientation. Every successful receiving row admits just one physical word for the canonical determinant chosen by the replay. All four have energy five. For example, the first bank row in the table gives the signed orbit of
\[
                 -1-X^5-X^{20}+X^{46}-X^{60}.
\]
The unrotated pair pool accounts for three of the four orbits. In the last row of the table, two supplying pairs include the receiver, while the alternative \((35,80)\) uses three distinct donors. Even a single nonzero determinant can thus transfer between rows that were absent from its construction.

With the same 129 anchors the independent absolute-half reading rule previously recovered 12 of 21 native ground orbits. In the same lexicographically sorted orbit indexing, the determinant pool recovers indices \(5,7,8,12\), including two missed by that 12-orbit result. The 369-template version of the independent-half search had already recovered all 21. [Independent half-site comparison](INDEPENDENT_NATIVE_HALF_SITES.md)

## Using the full lower first shell

On the same input the replay also acquires all lower first-shell representatives without an upper word. Build the 41,729 lower records of energy at most three and compare the 16,320 pairs of different records with equal native residue. This covers every possible nonzero lower word through six as a difference: split up to six distinct signed-unit sites between the two records, or realize a double digit with opposite units at one common site and distribute its at most two other units. Two double digits would cost at least eight. The resulting lower minimum is six, with 23 signed orbits. Ten of those lower orbits have a lift through five on at least one of the 129 receiving rows. The 18 additional classes and one repeated zero control cost 2,451 further affine lines. With the five previously priced classes they recover nine upper ground orbits.

Only after the affine prices does the replay enumerate the original first shell independently. It certifies minimum five and 21 signed rotation orbits, verifying both sets of outputs. This is an input-generated source on a previously studied fixture; it does not establish a general link between the minimum of \(Q\) and a determinant of an upper minimum with a supplied longer row. [Run the finite experiment](../code/experiments/native_exterior_donors.py)
