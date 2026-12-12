# Research announcement on exact closest vectors for power gadgets

**Alexander Kolpakov — Advent 2026**

For the binary parity-check power gadget at its usual digit length, the decoder finds an exact closest vector and counts all ties in \(O(n^{3/2})\) arithmetic operations for every modulus, rational target and residue. The announcement states the general bound for arbitrary bases and digit lengths, explains the six possible carries, and gives the corresponding theorem for digits in a supplied rank-\(m\) lattice. [Research announcement](../../../manuscripts/power-gadgets/main.pdf) · [Announcement source](../../../manuscripts/power-gadgets/main.tex)

The main article gives the full scalar and tensor proofs in “The congruence as a family of hyperplanes” and “When the coefficients belong to another lattice.” The reference volume also includes these proofs and develops the connection to binomial cyclotomic ideals. [Main article](../../../manuscripts/small-carries/main.pdf) · [Main article source](../../../manuscripts/small-carries/main.tex) · [Reference volume](../../../manuscripts/decoding-theory/main.pdf) · [Reference volume source](../../../manuscripts/decoding-theory/main.tex)

## Use the scalar decoder

Python 3.9 or later suffices. From `code/manuscript/power-gadget/`, the following finds a closest vector to a rational target in a specified syndrome, followed by a nonzero shortest vector in the homogeneous lattice.

~~~python
from fractions import Fraction
from decode import decode

q = 3329
n = (q - 1).bit_length()
target = [Fraction((7*i*i + 5*i + 8) % 19 - 9, 11) for i in range(n)]
closest = decode(n, 2, q, target=target, syndrome=14)
assert closest.squared_distance == Fraction(28, 11)
assert closest.ties == 1
shortest = decode(n, 2, q)
~~~

The result includes one witness, its squared distance, the number of ties, and the number of layers and transitions priced. Omitting the target requests SVP. An explicit zero target requests ordinary CVP.

## Reproduce the results

~~~sh
python3 code/run.py manuscript/power-gadget/verify.py
python3 code/run.py manuscript/power-gadget/tensor_check.py
python3 code/build_manuscripts.py --title power-gadgets --build
~~~

The scalar verifier uses an independent table over all residues at small moduli, then checks two larger cases by enumerating every physical point in a certified ball. The 256-bit and 512-bit runs verify the witness and distance by direct substitution. The tensor program verifies three instances with a skew rank-two factor using independent physical-coordinate enumeration. [Scalar verifier](../../../code/manuscript/power-gadget/verify.py) · [Tensor checks](../../../code/manuscript/power-gadget/tensor_check.py) · [Full numerical results](../src/power-gadget/checks.tex)
