"""Run the single predeclared control, preserving stdout/stderr on timeout."""
import pathlib, subprocess, sys
folder = pathlib.Path(__file__).resolve().parent
try:
    p = subprocess.run([sys.executable,'-u',str(folder/'check.py')], capture_output=True, timeout=30)
    output=p.stdout + p.stderr
    status=p.returncode
except subprocess.TimeoutExpired as exc:
    output=(exc.stdout or b'')+(exc.stderr or b'')+b'\nTIMEOUT at 30 s\n'
    status=124
(folder/'result.txt').write_bytes(output)
sys.stdout.buffer.write(output)
raise SystemExit(status)
