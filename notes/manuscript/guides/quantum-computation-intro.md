# What can you read from a quantum computation?

**Alexander Kolpakov — Advent 2026**

Alexander Kolpakov's introductory manuscript assumes elementary probability and linear algebra. It follows one finite table of candidate vectors and asks how to extract its minimum. Worked calculations cover nondeterministic acceptance, measurement and uncomputation, Grover amplification, Dürr–Høyer minimum finding and Shor order finding. A Gram-matrix example gives an explicit finite search box and its bit cost.

The expanded examples track amplitudes, success probabilities, confidence repetitions and gate counts. They include an NFA trace, copying versus cloning, the cost of postselection, Grover overshoot, a nondividing Shor period, small lattice searches, and a phase-estimation example that separates energy resolution from the probability of observing a minimum.

The opening distinguishes a candidate vector, its numerical squared length, the bit strings encoding its index and value, and the amplitudes on those records before introducing the first state equation. Later examples state their tie rules and padding conventions explicitly, and distinguish measuring an energy from reading out its minimizing index.

- [Read the PDF](../../../manuscripts/quantum-readout/main.pdf)
- [Read the standalone LaTeX source](../../../manuscripts/quantum-readout/main.tex)

From the repository root, build with a current TeX Live installation and latexmk.

```sh
python3 code/build_manuscripts.py --title quantum-readout --build
```

The references are embedded in the source and link directly to the papers or authors' teaching materials. No external figures or bibliography files are needed.
