# Selecting a native word by parity under reflection

For a power-of-two degree \(n\), an odd prime \(p\), and \(\omega\) of order
\(2n\) modulo \(p\), the native problem minimizes \(q(x)=\sum_i x_i^2\) over
nonzero integer words satisfying \(s(x)=\sum_i\omega^i x_i=0\bmod p\).
Reflection of an integer evaluation supplies equations for the bits of an
isolated shortest word. The following procedure finds the equations from
the input and checks answers in the original lattice.

## Isolating a word

Use a numerical cap \(B\ge\mu\) on the squared minimum. For \(p<2^n\)
one may take \(B=n\) by colliding two binary words modulo \(p\).
Write \(d=\lfloor\sqrt B\rfloor\). Draw independent uniform integer weights
\(w_i\in[1,4nd]\) and use the score \(t=\sum_iw_ix_i\). With probability
at least one half, the least score among the minima belongs to a single word
\(f\). After fixing the other weights, the least score is a lower envelope
of lines in \(w_i\) with at most \(2d+1\) different slopes. A tie between
distinct slopes occurs at at most \(2d\) weights. Any tied words differ
in some coordinate, so the union bound proves the claim. Scan \(1\le e\le B\)
and \(|t|\le4ndB\). A slice consists of the ordinary words at that energy
and score, with their native membership still to be determined.

Encode each \(x_i+d\) in \(\lceil\log_2(2d+1)\rceil\) bits, giving
\(z(x)\in\mathbb F_2^D\). Choose \(r\) features \(\phi(x)\), for example
the constant, the digit bits and squarefree monomials in those bits.
Write \(A=\bigoplus_x\phi(x)\) over the slice. With centered representatives
\(h_i\) of \(\omega^i\), put \(V(x)=\sum_i h_ix_i\). Every native word has
\(V(x)=pj\) with \(|j|\le B/2\), since \(\sum_i|x_i|\le q(x)\).

## Learning the equations

For any integer carry \(j\), set \(d_x=V(x)-pj\) and \(H\ge\max_x|d_x|\).
For \(y>0\) define \(v_y=\bigoplus_{|d_x|=y}\phi(x)\). In characteristic two

\[
 D_j(X)=\sum_x\phi(x)(X^{d_x}+X^{-d_x})
       =\sum_{y>0}v_y(X^y+X^{-y}).
\]

A binary mask \(a\) annihilates this vector polynomial exactly when
\(a\cdot v_y=0\) for every \(y>0\). Then the central bin has feature XOR
with dot product \(a\cdot A\). If the bin consists of \(f\), the equation
is \(a\cdot\phi(f)=a\cdot A\).

Draw \(\xi\) uniformly among the nonzero elements of \(\mathbb F_{2^m}\).
Write the \(r\) entries of \(D_j(\xi)\) as binary columns. Except with
probability at most \(2^r(2H)/(2^m-1)\), the matrix kernel is the entire
polynomial kernel. Indeed, for a false mask, multiplying the defect by
\(X^H\) leaves a nonzero polynomial of degree at most \(2H\). Take the union
of its root bound over all masks. The row space is consequently the exact
span of the \(v_y\). This works for masks chosen after seeing the matrix.
Use \(m=O(r+\log(2+H)+\log(1/\delta))\) and budget the error over the scan.
A binary field of this degree can be constructed by sampling and testing
monic polynomials for irreducibility in expected polynomial time.

For a specified monomial the required digit bits give local restrictions.
A transfer indexed by coordinate, energy and score accumulates two field
weights, multiplying at digit \(k\) by \(\xi^{h_ik}\) and \(\xi^{-h_ik}\).
Finally multiply by \(\xi^{-pj}\) and \(\xi^{pj}\), respectively, and add.
An unweighted transfer gives the augmentation. Binary powering charges
logarithmically in the exponents. Total work is polynomial in the numerical
energy and score ranges, dimension, feature count, field degree and \(\log p\).

## Using all carries together

Even when the native word lies at another carry, an annihilating mask gives
the same equation on the globally isolated slice. For \(p\nmid y\), neither of
the paired bins is native. For \(p\mid y\), both are native. Thus nonnative
terms cancel and the total native XOR has dot product \(a\cdot A\).
This identity for the XOR holds for arbitrary slice populations.

To learn masks requiring cancellation only at nonnative bins, adjoin the
columns \(\xi^{pk}+\xi^{-pk}\) for \(1\le k\le\lfloor H/p\rfloor\).
Project the resulting binary kernel onto the mask coordinates. The same
root argument uses \(r+\lfloor H/p\rfloor\) columns. Only native distances
can now have a nonzero unmatched coefficient. The centered lifts use
\(O(B)\) extra columns. Equations from different carries and from different
nonzero scalar multiples of the original congruence hold simultaneously.

## Combining masks before elimination

For each gauge \(g\), allow its own mask \(a_g\), and learn combinations
for which the **sum** of the reflected defects has support only on multiples
of \(p\). Include each gauge and carry as a separate group of columns, using
the symmetric polynomial in \(d_x=V_g(x)-pj\) for each group. Sum the
positive coefficients of the combined defect at distances \(y\) with
\(p\nmid y\). Each nonnative word occurs exactly once per group in this sum,
and no native word occurs. Consequently every learned combination gives

\[
 \left(\sum_g a_g\right)\cdot Z
       =\left(\sum_g a_g\right)\cdot A,\qquad
 Z=\bigoplus_{s(x)=0}\phi(x).
\]

Concatenate all evaluation columns, include the common native-distance
templates once, solve the binary system and add the source masks in each
solution. The field degree in the identity estimate charges the **total**
number of columns. Thus the procedure acquires equations even when individual
masks have no reciprocal symmetry. For digit bits, \(D-1\) independent
affine equations leave only two candidate words.

An exact comparison is possible in the modular calculation with every
multiplier. Let \(G=\mathbb F_p^\times/\{\pm1\}\) and let \(F_i\) be the
histogram of feature \(i\) on the nonnative classes in \(\mathbb F_2[G]\).
Its augmentation is \(T_i=A_i+Z_i\). Gauge combination is convolution.
For features \(i,j\), choose multiplier histograms \(F_j,F_i\),
respectively. Their combined defect vanishes because \(F_jF_i+F_iF_j=0\).
The source row is \(T_j e_i+T_i e_j\). For \(T\ne0\) these rows span
\(T^\perp\), by fixing \(j\) with \(T_j=1\). For \(T=0\), \(Z=A\) already.
Obtaining the modular histograms can cost \(\Theta(p)\), and their
augmentations depend on the unknown \(Z\). The integer-lift procedure
above pays for the acquisition of each of its equations.

## Solving for the digit bits

On a singleton slice substitute the Boolean monomials of the unknown word
in the learned equations. Multiply consequences by bits up to a specified
degree \(b\), reduce \(z_i^2=z_i\), and eliminate. Order columns by degree
so the lower-degree consequences can be read off and multiplied in turn.
There are at most \(N_b=\sum_{j=0}^b\binom Dj\) independent rows, and the
closure costs \(\operatorname{poly}(D,N_b)\) binary operations. With \(h\)
affine degrees of freedom left, test the at most \(2^h\) encodings directly.

A second sufficient test searches for a polynomial \(g\) such that \(g\)
and each \(gz_i\) are annihilating masks, and \(\bigoplus_xg(x)=1\).
This is one linear system on the coefficients of \(g\), given transfers
through one higher degree. At a singleton it gives \(g(f)=1\) and
\(z_i(f)=\bigoplus_xg(x)z_i(x)\).

Verify digit ranges, positive squared norm, score and native membership.
Return the least energy of verified outputs across the search. For polynomial
\(B\), a quasipolynomial schedule of affordable charts, polylogarithmic
\(b,h\), and inverse-quasipolynomial probability that a scanned minimum
slice meets this rank condition, repetition gives quasipolynomial total time.
This charges acquisition of the charts. A uniform bound on the degree and
remaining free bits at a winning slice is open even on native split primes.
A failed decode supplies no emptiness certificate.

There is a bounded-error emptiness test when every score fits the budgets.
At a fixed energy use independently randomized isolating scores. In each
trial scan every score value, and distinguish an over-budget slice from
one whose affine candidates were all checked. Report empty only if all
\(k\) preassigned trials fit and none yields a word. On a nonempty shell
a trial with isolation and faithful field evaluations must either find a
word or leave a slice over budget. Thus a false emptiness report has
probability at most \(2^{-k}\) plus the total identity-testing error.
Discarding over-budget trials before counting \(k\) would lose this bound.

## Replay

Run the [selector and independent checks](../code/experiments/reciprocal_feature_selection.py)
with Python and python-flint. The fixtures use score \(\sum_i(i+1)x_i\) and
a reproducible point in \(\mathbb F_{2^{521}}\). Independent integer binning
checks the learned spaces on the designated slices.

* On \(n=4,p=73,\omega=10\), the search starts with the triple. A box
  collision gives \(B=16\). It scans all 501 score-and-carry pairs through
  energy nine and recovers all eight shortest vectors. Independent
  enumeration covers all 424 ordinary nonzero words through nine.
* On \(n=8,p=337,\omega=191\), the designated energy-six slice at score
  \(-7\), carry one contains 93 ordinary words. Every word passes the linear
  constraints. From 301 features of degree at most two, multiplying the
  equations by bits and eliminating gives all 24 bits of
  \((0,-1,0,0,0,-2,1,0)\). The resulting rank is 2,268 in 2,325 columns.
  A second designated slice at score \(-21\), carry zero, yields
  \((-1,0,0,-1,0,0,0,-2)\). Independent enumeration through six checks
  6,864 ordinary words and finds 16 minima. These are slice-specific tests.
* The [mixed linear replay](../code/experiments/mixed_reciprocal_feature_selection.py)
  uses the prefix of scalar multipliers \(1,2,\ldots,14\) with their
  affordable carries on the same two degree-eight slices. It combines masks
  before elimination. At score \(-7\) the 14th multiplier brings the rank to
  23 of 24. At score \(-21\) the 13th suffices. Physical verification selects
  one word from the two assignments in each case. The two runs use a total
  of 484,667 digit transitions in addition to field arithmetic and binary
  elimination. No shortest word or winning carry is supplied to this search.
* The same script with \(\texttt{--input-only}\) starts with \((8,337,191)\).
  It derives \(B=32\), scans increasing energies and nonpositive scores,
  and sets caps of \(2n\) gauges and 32 bit assignments per slice.
  It discovers energy six, score \(-21\), and the word above on gauge 13.
  Through that first hit it tries 136 scores, 718 gauges, 2,274 carries
  and 934 bit assignments, with 1,101,593 weighted digit updates.
  One energy-five score exceeded the cap. An independent exhaustive
  check through energy six certifies minimality on this input.

The [conductor fold](CONDUCTOR_FOLD.md) uses an isometry of the input
lattice to select a lower-field child. Reflection here acts on integer
evaluations and gives equations on the original word.
