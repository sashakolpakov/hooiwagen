"""Post hoc exact parity certificates; does not change the frozen selector."""
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import time

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]
BASE = REPO / "experiments/fresh_odd_graph_parity.cpp"
text = BASE.read_text()
start = text.index("Block denominator() {")
end = text.index("Block binary_slope() {", start)
text = text[:start] + """Block input_u{};
Block denominator() { return conjugate(input_u); }
Block numerator() {
    Block factor{}; factor[0]=factor[16]=1;
    return multiply(factor,input_u);
}
""" + text[end:]
start = text.index("    for(int i=0;i<16;++i) {", text.index("void verify_graph_and_upper_bounds()"))
end = text.index("\n}\n\nstruct Search", start)
text = text[:start] + text[end:]
text = text.replace("int main() {\n", "int main() {\n    for(int& c:input_u) require(bool(std::cin>>c),\"32 coefficients required\");\n", 1)
cpp = HERE / "general_parity.cpp"
cpp.write_text(text)
record = {"base_source_sha256": hashlib.sha256(BASE.read_bytes()).hexdigest(),
          "derived_source_sha256": hashlib.sha256(cpp.read_bytes()).hexdigest(),
          "purpose": "post hoc verification after all frozen selection outcomes", "cases": []}
with tempfile.TemporaryDirectory(prefix="odd-phase-parent-min-") as tmp:
    exe = Path(tmp) / "parity"
    cmd = ["c++", "-O3", "-std=c++20", str(cpp), "-o", str(exe)]
    before = time.monotonic()
    build = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
    record["compile"] = {"command": cmd, "seconds": time.monotonic()-before,
                         "returncode": build.returncode, "stdout": build.stdout, "stderr": build.stderr}
    build.check_returncode()
    for seed in (202612063201, 202612063202, 202612063203):
        name = f"fresh-32-{seed}"
        sealed = HERE.parent / "data" / f"{name}.sealed.json.gz"
        fixture = json.loads(gzip.decompress(sealed.read_bytes()))
        coeff = fixture["sampler"]["accepted"]
        before = time.monotonic()
        entry = {"id": name, "u": coeff, "sealed_sha256": hashlib.sha256(sealed.read_bytes()).hexdigest()}
        try:
            run = subprocess.run([str(exe)], input=" ".join(map(str,coeff))+"\n",
                                 capture_output=True, text=True, timeout=30)
            entry.update(returncode=run.returncode, stdout=run.stdout, stderr=run.stderr)
        except subprocess.TimeoutExpired:
            entry["status"] = "timeout_30s"
        entry["seconds"] = time.monotonic()-before
        record["cases"].append(entry)
        print(json.dumps(entry), flush=True)
(HERE / "minimum_certificates.json").write_text(json.dumps(record, indent=2)+"\n")
