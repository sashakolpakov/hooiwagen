# Code and saved evidence

Implementations, replay entry points and saved experimental artifacts are grouped here. A file or saved run is evidence only for its stated model and parameters; it is not a practical implementation of the general quantum algorithms.

The original relative topology of `experiments/`, `research-audits/`, and manuscript helper programs is retained beneath this directory. Most historical commands therefore run from **this directory**, for example:

```sh
cd code
python3 -B experiments/uniform_ring_graph.py
```

From the repository root, [run.py](run.py) supplies that working directory:

```sh
python3 code/run.py experiments/uniform_ring_graph.py
```

The wrapper only dispatches a program when explicitly invoked. No mathematical replay was run during the directory migration. Some archived programs name machine-specific dependencies or original paths; consult their local documentation and the [path manifest](../notes/REPOSITORY_LAYOUT.json) before using them. Frozen programs and data were retained byte-for-byte rather than silently changing their recorded hashes.

Current document tools:

- [Manuscript builder](build_manuscripts.py): isolated builds of all ten standalone publication editions, selected with `--title` or built together.
- [Four-paper compatibility command](manuscript/package.py): builds the gadget/ideal editions through the same builder, without regenerating historical archives.
- [Repository link checker](check_repository.py): static checks of current entry-point links and migration preservation.

Proof and audit prose is under [notes](../notes/README.md); TeX/PDF outputs are under [manuscripts](../manuscripts/README.md).
