#!/usr/bin/env python3
import json
import jsonschema

schema = json.load(open("schemas/samplesheet.schema.json"))

valid = [{"sample": "S1", "condition": "tumor", "quant_path": "/data/S1/quant.sf"}]
jsonschema.validate(valid, schema)

try:
    jsonschema.validate([{"sample": "S2", "quant_path": "/data/S2/quant.sf"}], schema)
    print("ERROR: should have failed")
    raise SystemExit(1)
except jsonschema.ValidationError:
    pass

print("Schema tests passed")
