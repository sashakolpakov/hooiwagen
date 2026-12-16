# Rank 64, cyclotomic index 128, seed two

Run `python3 verify.py` with Python 3, python-flint and a C++17 compiler. The verifier reads the compressed original HNF, checks that the supplied reduced basis generates the full ideal, proves two integer form inequalities and enumerates their intersection up to the closed squared radius 4,832,793. It expands the surviving representatives into the full signed shell and compares all 128 words with the recorded SHA-256 hash. It uses no network, prebuilt executable or fitted weights outside this directory. The compiler may be selected with CXX.

The optional `--geometry-only` checks the original membership, basis determinant and both form inequalities. The normal run charges one full traversal. The older experimental run used sixteen shards, some at a larger radius. Its 240.76 CPU seconds apply to that run. The supplied single representative exhibits the cap.
