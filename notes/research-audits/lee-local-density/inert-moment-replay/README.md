# Decoding odd moments over finite extension fields

[check.py](../../../../code/research-audits/lee-local-density/inert-moment-replay/check.py) receives the raw moments of a signed floor word. Such a word has one signed coefficient in each of the \(d\) residue classes modulo \(d\). A signed exponent \(i+n\) denotes a negative coefficient at position \(i\). A returned tuple lists exponents in increasing order of their block residue.

For the primitive \(2n\)-th root \(\alpha\), put \(\beta=\alpha^m\) and \(w=d/m\). The decoder forms and inverts the ordinary \(\mathbb F_p\) coordinate matrix with columns \(\alpha^{(2j+1)v}\beta^i\) separately for each supplied odd moment. It checks the reconstruction of each raw field coordinate used. This linear algebra splits the input into \(m\) lanes of \(w\) signed symbols each. It does not use the list of physical words.

When \(p>2w\) and \(k\ge w\), the lane solver computes the length-\((2w+1)\) jet of \(D(-T)/D(T)\), reconstructs the denominator \(D\) by linear equations, and finds its signed roots among the possible locations. For \(k\ge2w\) in small characteristic, it solves the Prony Hankel system for the squared locations, followed by a Vandermonde system for the signed amplitudes. Both branches check block membership and all supplied moments. The fourth fixture falls outside these sufficient conditions. Its separate two-symbol list solver guesses the first symbol and reads the second from the residual first moment. In characteristic three the second raw moment here is the cube of the first, so the two moments need not identify a word.

The independent check enumerates *all* signed floor words directly in the original field and computes their raw moments. For three fixtures it also tests every possible raw syndrome tuple, including inconsistent tuples. At \(n=16,p=3,k=4\), the raw input space has \(3^{32}\) elements. There it tests every occupied syndrome and a fixed additional panel consisting of the zero syndrome, the syndromes of all single signed symbols and pairs of distinct signed symbols, and individual ambient field coordinate directions. After deduplication the additional panel supplies 545 empty inputs.

| \(n,p\) | \(f,m,d,k\) | Decoder | Raw tuples tested | Empty | Nonempty |
|---|---|---|---:|---:|---:|
| 8, 5 | 4, 4, 4, 1 | Padé | 625 | 369 | 256 singletons |
| 16, 17 | 2, 2, 4, 2 | Padé | 83,521 | 79,425 | 4,096 singletons |
| 16, 3 | 8, 4, 8, 4 | Prony | 66,081 | 545 | 65,536 singletons |
| 8, 3 | 4, 2, 4, 2 | Two-symbol list | 6,561 | 6,497 | 64 lists of size four |

Run from the repository root with Python 3 and python-flint 0.9.

~~~sh
python3 -B research-audits/lee-local-density/inert-moment-replay/check.py
~~~

[Recorded output](../../../../code/research-audits/lee-local-density/inert-moment-replay/results.txt) includes an explicit colliding syndrome. A packed field element is the integer obtained by using its polynomial-basis coefficients as base-\(p\) digits, with the constant coefficient first. The field representations are those constructed by python-flint.
