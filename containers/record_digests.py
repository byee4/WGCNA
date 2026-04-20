#!/usr/bin/env python3
import json
import subprocess

r_digest = subprocess.check_output(
    ["docker", "inspect", "--format={{index .RepoDigests 0}}", "wgcnax/r:0.1"]
).decode().strip()
py_digest = subprocess.check_output(
    ["docker", "inspect", "--format={{index .RepoDigests 0}}", "wgcnax/py:0.1"]
).decode().strip()
with open("containers/digests.lock", "w") as f:
    json.dump({"r": r_digest, "py": py_digest}, f, indent=2)
print("Digests recorded")
