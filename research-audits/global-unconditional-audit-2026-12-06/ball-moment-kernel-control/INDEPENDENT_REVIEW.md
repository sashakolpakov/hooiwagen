# Independent source and artifact review

Pre-freeze review checked all four fixed controls, the independent integration
methods, exact value divisor, ball/sphere distinction, atomic checkpoints and
whole-process deadline. The timeout kill race was corrected before sealing.
No producer or checker was executed during that review.

The sole run passed in 0.18624 seconds. Read-only postreview verified all eight
frozen hashes unchanged, the producer's panel hash and the checker's result
hash. The independent integrations reproduce 341/45, 4/3, and the disk mean
1/3 versus sphere mean zero. The odd-energy polynomial has exact powered
certificate values

    F1=273/160,
    F2=8019/20480,
    F4=53811135/2399141888.

The base test fails and both higher tests pass. Three fixed corruptions were
rejected. Producer calculation took 0.01502 seconds and independent checking
0.00498 seconds internally; startup and serialization remain in the total.

These are exact algebra controls. The odd-energy polynomial is supplied, and
its zero levels already follow from that example's energy grid. This is not
evidence that useful banks are acquired on arbitrary inputs. The indefinite
local coefficient matrix also confirms that integrated positivity does not
automatically supply positive tensor-sketch leaves.

Results hash:
`06a8e2f9c80d61740f577fe418ac44db8cc0d99139ae4f3645792bce3761f16f`.
No frozen source changed and no calculation was rerun for postreview.
