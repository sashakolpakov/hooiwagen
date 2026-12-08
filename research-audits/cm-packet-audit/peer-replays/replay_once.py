"""Audit the three existing classical scripts without feeding them additional fixtures."""
import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SCRIPTS = {
    'brandt': ['python3', '-B', 'experiments/dyadic_brandt_paths.py'],
    'unary': ['gp', '-fq', '-s', '64000000', 'experiments/norm_three_residue_lift.gp'],
    'quaternion': ['gp', '-fq', '-s', '256000000', 'experiments/quaternion_similitude_glue.gp'],
}
EXPECTED_LINES = {'brandt':3, 'unary':3, 'quaternion':5}

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def limit_files():
    resource.setrlimit(resource.RLIMIT_FSIZE,(65536,65536))

def main():
    name=sys.argv[1]
    args=SCRIPTS[name];source=ROOT/args[-1]
    metadata=dict(command=args,cwd=str(ROOT),source_sha256=sha(source),timeout_seconds=60,
                  bytes_per_output_stream=65536,expected_result_lines=EXPECTED_LINES[name])
    # Opening exclusively keeps all original run outputs, including failures.
    stdout=HERE/(name+'.stdout.txt');stderr=HERE/(name+'.stderr.txt')
    start=time.monotonic()
    with stdout.open('xb') as a, stderr.open('xb') as b:
        try:
            result=subprocess.run(args,cwd=ROOT,stdout=a,stderr=b,timeout=60,
                                  preexec_fn=limit_files,env={**os.environ,'PYTHONDONTWRITEBYTECODE':'1'})
            metadata['exit_code']=result.returncode
            metadata['timeout']=False
        except subprocess.TimeoutExpired:
            metadata['timeout']=True;metadata['exit_code']=None
    metadata.update(elapsed_seconds=round(time.monotonic()-start,6),stdout_bytes=stdout.stat().st_size,
                    stderr_bytes=stderr.stat().st_size,stdout_sha256=sha(stdout),stderr_sha256=sha(stderr),
                    stdout_rows=stdout.read_text().count('\n'),source_sha256_after=sha(source))
    metadata['all_rows_emitted_no_error']=(not metadata['timeout'] and metadata['exit_code']==0 and
             metadata['stderr_bytes']==0 and metadata['stdout_rows']==EXPECTED_LINES[name] and
             metadata['source_sha256']==metadata['source_sha256_after'])
    with (HERE/(name+'.json')).open('x') as f: json.dump(metadata,f,indent=2);f.write('\n')
    print(name,metadata['all_rows_emitted_no_error'],metadata['elapsed_seconds'],metadata['stdout_rows'])

if __name__=='__main__':main()
