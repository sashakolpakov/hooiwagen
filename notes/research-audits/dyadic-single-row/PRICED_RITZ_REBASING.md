# Repeating Ritz extraction after an improvement

Alexander Kolpakov

Let \(G\) be a positive definite integral Gram matrix of dimension \(D\ge2\), let \(q(x)=x^{\mathsf T}Gx\), and let \(\mu\) be its minimum squared length on nonzero integer words. The following use of ordinary LLL and unimodular completion bounds the total cost of re-running the polynomial Ritz extractor in new bases. With rational \(0<\varepsilon<1\), it makes at most
\[
  1+\left\lfloor\frac{(D-1)\log 2}{-\log(1-\varepsilon)}\right\rfloor
\]
extractor calls. At trial degree \(k=O(\log D)\) and \(1/\varepsilon\) polynomial in the input length, the total deterministic bit cost is \(D^{O(\log D)}\operatorname{poly}(\beta)\), where \(\beta\) includes the written input and \(\varepsilon\). This bound prices a rule for improving an incumbent. Termination supplies no certificate of shortestness. [Ritz operation](PHYSICAL_POLYNOMIAL_RITZ_SEARCH.md) · [Existing single-call implementation](../../../code/research-audits/dyadic-single-row/polynomial_ritz_word.py) · [Lenstra, Lenstra and Lovász, §1, Proposition 1.11](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf#page=4)

## The update and the number of calls

1. Run exact, size-reduced Gram-LLL with Lovász parameter \(3/4\). Keep the unimodular basis matrix in the original coordinates. Take the cheapest column of the reduced basis as incumbent, with squared energy \(B\).
2. Apply the Ritz extractor in this basis, using that incumbent. Read its gcd-normalized nonzero word \(v\) and compute its exact energy. If \(q(v)>\lfloor(1-\varepsilon)B\rfloor\), return the cheaper of \(v\) and the incumbent.
3. Otherwise complete \(v\), in current coordinates, to the **first column** of a unimodular integer matrix. Extended gcd operations reducing \(v\) to \(e_1\), followed by inversion, give such a completion. Gcd normalization ensures this works even for a module that is nonfree over its cyclotomic ring. Apply Gram-LLL to the completed basis. Choose its cheapest column as the next incumbent and repeat step 2. For a marked input, a basis change \(W\) sends the marking to \(W^{-1}JW\).

During ordinary LLL, the first column changes only at a swap involving the first two columns. At such a swap the size-reduced second column has squared length strictly below \(3/4\) times that of the old first column, by the failed Lovász condition. Thus the next cheapest-column energy is at most \(q(v)\), and each accepted update multiplies \(B\) by at most \(1-\varepsilon\).

Write \(d_i=\|b_i^*\|^2\) for the squared Gram–Schmidt lengths of an LLL-reduced basis. Size reduction and the Lovász inequalities imply \(d_{i+1}\ge d_i/2\). Every nonzero lattice word has energy at least \(d_j\) for its last occupied basis index \(j\). The initial incumbent therefore satisfies \(B_0\le q(b_1)=d_1\le 2^{D-1}\mu\). After \(m\) accepted updates, \(\mu\le(1-\varepsilon)^m B_0\), giving the stated bound with one final extractor call. A smaller final improvement is returned even when it fails the test for starting another round.

## Uniform bit sizes

Let \(\Delta=\det G\). In every reduced basis the determinant of the leading Gram block of size \(i-1\) is a positive integer, with the empty determinant equal to one. Consequently
\[
 \Delta=\prod_{j=1}^D d_j
 \ \ge\prod_{j=i}^D d_j
 \ \ge\ 2^{-(D-i)(D-i+1)/2}\,d_i^{\,D-i+1}.
\]
In particular \(d_i\le 2^{(D-i)/2}\Delta^{1/(D-i+1)}\). Size reduction gives \(q(b_i)\le d_i+\tfrac14\sum_{j<i}d_j\le D\,2^{D/2}\Delta\). This bounds every entry of every reduced Gram by Cauchy–Schwarz. In original coordinates, \(|(b_i)_j|^2\le q(b_i)(G^{-1})_{jj}\), so the total change-of-basis matrix and its unimodular inverse have polynomial bit length in the original input, regardless of the number of rounds. This also bounds the conjugated marking.

The Ritz word's coordinates lie in its binary-specified cube and have polynomially many bits. An extended-gcd completion uses \(O(D)\) two-coordinate operations with polynomial-bit matrices. The completed Gram can therefore serve as input to a polynomial-time exact LLL call. The preceding bounds apply anew to its output, giving the claimed per-round cost uniformly.

## What a threshold can certify

For the Ritz moment matrices \(C,A\), put \(K=\lfloor(1-\varepsilon)B\rfloor\). A negative direction of \(C-(K+1)A\) suffices to extract a nonzero word of integer energy at most \(K\) by keeping negative conditional loss. This test asks whether the least Ritz mean is strictly below \(K+1\).

In degree one and dimension \(D\ge6\), the all-bases incumbent bound gives \(C-BA\succ0\). Since \(B\) is integral, \(K+1\le B\), so the direct threshold test always fails there. The update in step 2 uses the **actual word** from the full extractor. A high mean can still give an improving word through deterministic extraction. [An incumbent barrier for degree-one Ritz expectations](DEGREE_ONE_RITZ_INCUMBENT_BOUND.md)

If one repeats on every strict improvement instead, integrality gives at most \(B_0-\mu\) updates. An alternative height-independent bound follows by packing disjoint open balls of radius \(\sqrt\mu/2\) about all lattice points of energy at most \(B_0\). There are at most \((1+2\sqrt{B_0/\mu})^D=2^{O(D^2)}\) such points, and the successive incumbents have distinct energies. These bounds do not give polynomially many rounds. The LLL potential decreases during swaps within each reduction, but the intervening unimodular completion can change every proper prefix determinant. A strict decrease in the first column's energy alone gives no corresponding multiplicative decrease of that potential across completions. The complexity of accepting all strict improvements remains open here.
