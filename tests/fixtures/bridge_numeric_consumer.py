#!/usr/bin/env python3
"""CP-only extraction of the reviewed real-decoder fixture; never computes a fit."""
import argparse
import importlib.util
import json
import os
from pathlib import Path
import sys

parser = argparse.ArgumentParser()
parser.add_argument("--phase", default="features")
parser.add_argument("--request", required=True)
parser.add_argument("--response", required=True)
a = parser.parse_args()
assert a.phase == "features", "This isolated fixture supports changepoint only"
request = json.loads(Path(a.request).read_text())
expected = Path(os.environ["SCWB_TEST_EXPECTED_F64"]).read_bytes()
spec = importlib.util.spec_from_file_location("cp_numeric", os.environ["SCWB_TEST_CP_SCRIPT"])
core = importlib.util.module_from_spec(spec)
spec.loader.exec_module(core)
assert request["schema"] == core.SCHEMA
values, missing = core._to_vector(request["features"][0]["values"], "edge")
actual = values.tobytes()
assert not missing
for bad in (True, "1", {}):
    try:
        core._to_vector([bad], "invalid")
    except core.CoreError:
        pass
    else:
        raise AssertionError("invalid feature value was coerced")
assert type(request["params"]["smooth_window"]) is int
old_path = Path(a.request).with_name("old_request.json")
old_response = Path(a.request).with_name("old_response.json")
old_request = dict(request, schema="scwbtrajectory.changepoint_core.v1")
old_path.write_text(json.dumps(old_request))
status = core.main(["--phase", "features", "--request", str(old_path),
                    "--response", str(old_response)])
assert status == core.EXIT_REQUEST
assert json.loads(old_response.read_text())["ok"] is False
response = dict(schema=core.SCHEMA, phase=a.phase, ok=True, validated=True)
assert actual == expected, "numeric decoder changed binary64 bits: " + repr([i // 8 for i in range(0, len(expected), 8) if actual[i:i+8] != expected[i:i+8]])
Path(a.response).write_text(json.dumps(response))
