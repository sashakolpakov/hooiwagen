"""Read-only reuse of the original case and its input-derived metric basis."""
import json,hashlib
from pathlib import Path
HERE=Path(__file__).resolve().parent;OLD=HERE.parent/'arithmetic-rounded-products'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def build():
    original=json.loads((OLD/'panel.json').read_text())['cases'][2];path=OLD/'run/case_2.json';record=json.loads(path.read_text());assert record['process_status']=='PASS'
    preparation=record['result']['preparation'];process=json.loads((OLD/'run/case_2_process.json').read_text())
    return dict(id=original['id'],input=original,U=preparation['U'],source=dict(input_sha256=sha(OLD/'panel.json'),case_sha256=sha(path),
        old_metric_preparation_seconds=preparation['seconds'],old_full_worker_seconds=process['seconds'],old_fixture_and_seal_seconds=json.loads((OLD/'freeze_process.json').read_text())['seconds']))
