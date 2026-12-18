# Build the Hooiwagen documentation

Run from the repository root with Sphinx installed in your Python environment.

```sh
python -m pip install Sphinx
output=$(mktemp -d)
python -m sphinx -n -W --keep-going -b html docs "$output"
```

Open `index.html` in the output directory. The HTML uses MathJax for formulas and links to the published manuscripts.
