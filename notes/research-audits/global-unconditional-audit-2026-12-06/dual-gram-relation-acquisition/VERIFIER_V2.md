# Saved-artifact verifier correction

The original frozen run completed all four optimizer workers, then failed its
independent check at `r == rank(full) == 9`. All original source hashes,
optimizer records, stderr and FAIL status are preserved.

The checker passed Python integer columns to an inherited Gaussian-elimination
utility whose contract expects `Fraction` entries. Its first `int/int`
division therefore produced floating-point numbers. This refutes that checker
execution, not the saved exact image rank. Both implementation and independent
proof reviewers identified the type boundary statically.

`check_independent_v2.py` changes only

```
full = u.transpose(cols)
```

to

```
full = u.matrix(u.transpose(cols))
```

and writes the distinct `run/independent_results_v2.json` output. Its source
SHA256 is `1e4bae6a68cf4fcb14b813ef87cc959b2253d1092e86c778bbd3a51be7e2545f`.
The independent reviewer checked the other elimination entry paths for the
same issue. They already carry exact fractions.

One saved-artifact validation is allowed under the same **35-second** checker
cap, with distinct process/stdout/stderr records. This does not execute the
constructor, optimizer, or original benchmark runner. It does not overwrite
the original failed execution or turn that execution into a PASS. The extra
verification time is reported separately. No optimizer rerun is authorized by
this correction.
