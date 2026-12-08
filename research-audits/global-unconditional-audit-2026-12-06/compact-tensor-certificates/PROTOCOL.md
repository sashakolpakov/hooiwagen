# Compact exact tensor-certificate verification

Freeze this protocol, implementation, exact fixtures and independent checker
before one bounded execution. This is a verifier for supplied certificates,
not a certificate-finding or global SVP algorithm. Preserve every declined
certificate, resource stop and mismatch. The complete run, including the
independent small expansions, has a 30-second process-group cap.

For a positive integral Gram G and factored homogeneous polynomials
P_i=product_a (ell_ia x)^m_ia of common degree k>=1, compute their dual Gram
without constructing Sym^k. Pairings use G^-1 exactly. The repeated-factor
coefficient formula supplied by the peer is evaluated with bounded-exponent
dynamic programming after clearing rational pairing denominators. Choose the
orientation with smaller product_b(m_jb+1). Charge all states, attempted
transitions, zero/capacity rejections, coefficient updates and exact bit sizes.
Pure-power targets have a direct product-of-powers formula. Exact rational
Schur elimination checks diag(1/a_i)-K positive semidefinite, including zero
pivots; zero weights are removed and negative weights rejected. Check every
active covector is even on the supplied lattice-kernel columns and odd at
the coset representative. Strict mass > B^k is required for exclusion.

Fixed controls:

* Ordered-tensor expansion for D<=3 and k<=4, using explicitly constructed
  invariant tensor basis sums, independently checks all dual-kernel entries.
  Include the normalization G=I, P=xy, whose squared dual norm is 1/2.
* Gaussian primitive-coset certificates for G=2I and odd forms x+y,x-y;
  include exact PSD-boundary, overweight, threshold-equality and parity-error
  controls. These are verifier controls, not new certificate acquisition.
* Repeated nonorthogonal two-factor self-kernels at degrees 128,512,1024,
  checked independently against a one-dimensional binomial sum. Both factors
  have multiplicity k/2. Fix G=2I and forms (1,1),(3,1).
* Degree-1024 repeated-factor certificates at D=64, G=64I, kernel I-J for
  the negacyclic action, coset e_1, and forms all-ones and alternating signs.
  Use the two pure powers and their half/half product, with weights
  1,1,binom(1024,512). Also retain an overweight rejection. No symmetric
  tensor matrix is allocated in these high-degree cases.
* A distinct explicit quartic correction on the coordinate-odd coset for
  q=(x+y+z)^2+x²+y²+z². Independently expand the supplied 6-by-6 PSD Gram
  proving q²-(10/3)(x²y²+x²z²+y²z²)>=0 and verify its Veronese-null difference
  from the inherited tensor Gram. The same coordinate-product weights must
  fail the fixed-H_2 dual-kernel test. This demonstrates a strict unrounded
  cone improvement and the additional Gram freedom. However q is 4 modulo 8
  on this coset, so the quadratic bound 3 already rounds to 4: this example
  gives no improvement over quadratic bounds plus affine energy rounding.
* Preserve that control and add the distinct perturbed metric q8=8q+x².
  Its coordinate-only quadratic optimum is 25 and its final affine energies
  are 1 modulo 8, so rounding that bound on q8 leaves 25. The quartic bound
  q²>=10 excludes q8<=25; the next attainable energy is 33, achieved at
  (1,1,-1). This is a strict fixed-portfolio composition relative to rounding
  only the final q8 bound. Rounding the auxiliary q via q=4 modulo 8 also
  proves 33 without quartics. Allowing the additional odd form x+y+z proves
  33 at degree one. Thus this is not a separation from arbitrary derived
  arithmetic reasoning, all odd covectors, or general lattice algorithms.
* Independently expand the Boolean identity from the proof auditor and check
  its degree-two pseudo-moment matrix. This is a Boolean-domain control,
  not a claimed lattice relaxation lower bound.

Use exact integers/rationals throughout. A fixed arithmetic-work ceiling and
stored-integer bit ceiling return incomplete with no certificate claim.
Measured bit counters exclude hidden temporaries inside native arithmetic.
The runtime depends on the repeated-factor state count and numerical degree;
there is no assertion that generic permanent evaluation or certificate
discovery costs polynomial time in the compressed input length.
