"""Join archived organizer generator checks to the exact run's original bytes."""
from hashlib import sha256
import json
from pathlib import Path

from prepare import FIXTURE, HERE
from verification import Basis, wire_bytes

reference = HERE.parent / "fresh-small-seeds-32-63"
fixture = "-".join(map(str,FIXTURE))
case = HERE / fixture
independent_raw = (reference/"generator-independent.json").read_bytes()
trial_raw = (reference/"generator-check.json").read_bytes()
manifest_raw = (reference/"manifest.json").read_bytes()
previous_verify = json.loads(independent_raw)
assert sha256(trial_raw).hexdigest()==previous_verify["producer_receipt_sha256"]
assert sha256(manifest_raw).hexdigest()==previous_verify["manifest_sha256"]
all_archived = json.loads(manifest_raw)["cases"]
assert len(all_archived)==previous_verify["verified_distinct_inputs"]
wire = (case/"literal.hnf").read_bytes()
assert wire_bytes(reference/"inputs"/(fixture+".hnf.gz"))==wire
original = Basis.read(wire)
assert [original.rank,original.index,original.seed]==FIXTURE
matches=[row for row in all_archived if row["name"]==fixture]
assert len(matches)==1 and matches[0]["hnf_sha"]==original.sha
producer=[row for row in json.loads(trial_raw)["fixtures"] if row["name"]==fixture]
assert len(producer)==1 and producer[0]["sha256"]==original.sha
out=dict(fixture=FIXTURE,original_sha256=original.sha,archived_generator_case=producer[0],
         benchmark_roster_sha256=sha256(manifest_raw).hexdigest(),
         independent_generator_receipt_sha256=sha256(independent_raw).hexdigest(),
         generator_check_sha256=sha256(trial_raw).hexdigest(),
         independent_generator_url=previous_verify["official_generator_url"],
         exact_wire_agrees_with_prior_archive=True)
(case/"organizer-identity.json").write_text(json.dumps(out,indent=2)+"\n")
