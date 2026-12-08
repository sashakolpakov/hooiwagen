"""Copy only the original input and its previously acquired unimodular basis."""
import hashlib,json
from pathlib import Path
HERE=Path(__file__).resolve().parent; OLD=HERE.parent/'arithmetic-rounded-products'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def build():
    original=json.loads((OLD/'panel.json').read_text())['cases'][3]
    path=OLD/'run/case_3.json';record=json.loads(path.read_text());assert record['process_status']=='PASS'
    prep=record['result']['preparation'];process=json.loads((OLD/'run/case_3_process.json').read_text())
    return dict(input=original,U=prep['U'],source=dict(input_sha256=sha(OLD/'panel.json'),case_sha256=sha(path),
        old_metric_preparation_seconds=prep['seconds'],old_full_worker_seconds=process['seconds'],
        old_fixture_and_seal_seconds=json.loads((OLD/'freeze_process.json').read_text())['seconds']))
