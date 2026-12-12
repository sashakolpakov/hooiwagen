# Acquire all native parity masks in one contraction

Let a finite physical path source have a literal encoding \(u(f)\in\mathbb F_2^b\) and an additive integer raw reading \(a(f)\), with original native targets in a written finite set \(J\). In the native prime application \(J\) is the affordable set of multiples of \(p\), or one named raw carry. The source may be the duplicate-free canonical midpoint projection or the original paired paths. On a paired source the following XOR counts representations. An isolated word means one active record, or one physical word represented an odd number of times if its encoding is the same on every representation.

The native XOR
\[
                 x_*=\bigoplus_{a(f)\in J}u(f)
\]
is unknown. The procedure acquires the entire linear space of masks that can read \(x_*\) by the specified nuisance bank. It requires no restriction on foreign bin multiplicities or distinct values. A rank condition then either lists the possible physical keys on an isolated chart or supplies a cheap preserving parity window.

## One binary histogram bank for all masks

For each encoding bit form the formal Laurent column
\[
             F_i(Z)=\sum_f u_i(f)Z^{a(f)}
                  \quad\text{over }\mathbb F_2.
\]
If using a small fixed raw residue \(r=a(f)\bmod M\), the exponent can instead be \((a(f)-r)/M\); use the same transformation for every target. Let \(N_j\) be written nuisance columns known to have zero coefficients at every target. Exact raw extrema, a certified empty cell, or a previously proven zero-native symbol bin supply such a column. For \(a\in\mathbb F_2^b\) the parity-marked histogram is \(\sum_i a_iF_i\). Solve the single linear problem
\[
          \sum_i a_i F_i
               = \sum_j c_j N_j + \sum_{r\in J} t_r Z^r .
\]
Taking the \(J\)-coefficients gives \(a\cdot x_*=\sum_r t_r\). This sum is uniquely determined by \(a\), since the nuisance coefficients at \(J\) are zero. Projecting a relation basis to \((a,\sum_r t_r)\) therefore gives a basis of all readable mask equations, with no per-mask trials. A failed rank bound is a measured limitation of this atom bank.

Evaluate the Laurent columns at one nonzero random point in a finite extension of \(\mathbb F_2\). If \(d\) is the total column count and \(D\) bounds the ordinary degree after clearing the Laurent denominator, field size greater than \(1+2^d D/\eta\) detects all nonzero base-field linear combinations with probability at least \(1-\eta\). Expand in a common extension basis and perform elimination over \(\mathbb F_2\). The bit price depends on \(d,\log D,\log(1/\eta)\), plus the original priced transfer. It contains no register indexed by the original prime residues. When the extension degree exceeds \(D\), an irreducible generator gives deterministic separation.

When each bit is local to a physical digit, all \(F_i\) can be evaluated with one forward and one backward transfer. Each compatible digit edge contributes the product of its prefix evaluation, local phase, and suffix evaluation to the local bits it sets. Accumulating the unmarked terminal atoms supplies the earlier nuisance columns in the same forward pass. Nonlocal bits require their written marker automata. Multiple raw gates or path budgets use the same original graph costs; their compilation is not free.

## Use the learned rank before choosing a mask

On a true isolated-word chart, the parity equations hold for the encoding of that actual word. If their rank is \(r\), enumerate at most \(2^{b-r}\) affine code hypotheses and recheck the original chart. An additive isolation score can create a chart with one minimum without a supplied word, after trying the polynomial score range at the prescribed grade. Without singleton or odd equal-word multiplicity, the result reads the XOR of the whole occupied set. An XOR need not be an attained code.

Even when code enumeration is too large, any learned row \(a\) gives one cheap admissible parity counter \(a\cdot u=\langle a,x_*\rangle\) on the isolated chart. For local literal bits, a prefix transfer can count either value at the cost of one binary state. Intersect the learned mask space with masks supported on a written coordinate block by linear algebra, so local readout needs no search through the masks. More generally let \(F\) be the affine code section defined by the learned equations. Under the current ambient word law, a uniform learned row passes every code in \(F\), and passes each code outside \(F\) with probability \(1/2\). Thus the mean retained ambient mass is \((1+\Pr_{\rm amb}[F])/2\). When this yields a strict reduction, a short random menu evaluated by the actual p-free counts acquires a useful parity before naming a physical key. Iterating requires paying the resulting physical guards and reacquiring a valid isolated chart as needed.

## Exact signs modulo four

If a signed bucket itself is preferred, the Walsh sign has the exact low-precision expansion
\[
           (-1)^{a\cdot u(f)}
                    \equiv 1-2\sum_i a_i u_i(f) \pmod4 .
\]
Compile the unmarked column \(F_0\) and bit columns over \(\mathbb Z/4\), and solve the affine system
\[
          F_0-2\sum_i a_i F_i
                =\sum_j c_jN_j+\sum_{r\in J}t_r Z^r
                      \pmod 4.
\]
Here \(a_i\) matters only modulo 2. Linear Smith arithmetic gives all qualifying masks and their signed native readings modulo four. On a singleton, \(+1\) and \(-1\) are distinguished. It is possible that the unmarked affine system has no solution even though the binary XOR problem gives nontrivial readings.

For a Laurent evaluation test over this ring, lift an irreducible binary polynomial to a monic polynomial over \(\mathbb Z/4\) and evaluate at a unit in the resulting free extension. For each nonzero polynomial combination, divide out its common coefficient power of two up to its first nonzero bit. Modulo two the resulting polynomial is nonzero. Avoiding its roots at the residual evaluation point preserves the original nonzero valuation. A residue field of size greater than \(1+4^d D/\eta\) gives a simultaneous certificate with the same polynomial-bit overhead. This signed modulo-four extension is a separate algebraic variant, not exercised in the replay below.

## Exact midpoint replay

The degree-eight \(p=97,\omega=8\) input uses the canonical midpoint projection at grade 4 with both caps 2 and the raw target \(+97\) in its modulo-five arm. The earlier signed aggregate selector determines the score-zero cell from the input. Its first pass uses 17,320 arc tests and certifies 28 nuisance atoms by raw extrema. The binary prefix/suffix pass pays a further 34,640 arc tests, peak width 1,253, and finite extension degree 78. The finite Laurent exponent span is at most 77, so the irreducible generator certifies the identities outright. [Prior score and window selection](AGGREGATE_SYMBOL_WINDOWS.md)

The source has 24 literal difference bits. It gives 20 independent native parity equations with the certified nuisance, compared with 16 without it. Four free bits leave 16 affine code hypotheses instead of 256 for the direct code enumeration. Verifying these at the original raw target, energy and midpoint caps returns \((-1,0,-1,0,0,-1,-1,0)\). Direct physical enumeration checks that this score/target chart has one true word. The test measures read rank rather than an end-to-end timing advantage. The already selected physical score cell itself has only 14 ambient words, so direct chart enumeration is another cheap option on this small case. The availability of comparable ranks on general input-selected charts remains open. [Replay](../code/experiments/all_mask_midpoint_parities.py)
