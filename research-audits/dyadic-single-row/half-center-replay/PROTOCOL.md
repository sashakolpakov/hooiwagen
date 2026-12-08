# Fixed half-center search replay

Use the Gaussian search construction in [HALF_CENTER_GLOBAL_BIT.md](../HALF_CENTER_GLOBAL_BIT.md) with base degree two, two input tracks, modulus 64, cutoff two and output degree four. Test the three slopes \(1\), \(63\) and \(1+2X\). The middle case has shortest parameters supported on both free lanes. Use the same 48-bit rounding grid for all three. These are constructed branch controls.

Compile the actual twenty-dimensional integer matrix. Check the public modulus row, the translation to the designated center and a relative operator error bound on the whole real span. Enumerate all unrounded candidates through the reference energy, including ties in the two auxiliary coordinates. Price each of them in the written output graph and decode every physical closest point. Establish the infinite Gaussian probability bound by the analytic grade tail and the measured operator error. Record any failure. No Gaussian sampler is assumed in the verification.
