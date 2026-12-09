#!/usr/bin/env python3
"""Turn a flexible-water config.json into a rigid-water one.

usage: make_config.py <flexible config.json> <rigid config.json>

Every angle (type, H1, O, H2) of the input becomes one "Rigid waters" record
(template 1, O, H1, H2). The "Bonds" and "Angles" lists are dropped, so this is
for inputs in which water is the only bonded species. The geometry is left as it
is: MD-MTK places each molecule on its template when it starts.
"""
import json
import sys

src, dst = sys.argv[1:3]
config = json.load(open(src))
angles = config["Angles"]
rigid = []
for k in range(0, len(angles), 4):
    _, h1, o, h2 = angles[k:k + 4]
    rigid += [1, o, h1, h2]
config["Rigid waters"] = rigid
config.pop("Bonds", None)
config.pop("Angles", None)

# One record per line, in the layout of the other example configs.
RECORD = {"Positions": 4, "Bonds": 3, "Angles": 4, "Dihedrals": 5, "Impropers": 5, "Rigid waters": 4}


def record(key, values):
    if key == "Positions":
        return f"{int(values[0]):5d}," + ",".join(f"{x:14.6f}" for x in values[1:])
    return ",".join(f"{int(x):7d}" for x in values)


entries = []
for key, value in config.items():
    if key in RECORD:
        n = RECORD[key]
        rows = [record(key, value[k:k + n]) for k in range(0, len(value), n)]
        entries.append(f'  "{key}"  : [\n' + ",\n".join(rows) + "]")
    else:
        entries.append(f'  "{key}" : {json.dumps(value)}')
with open(dst, "w") as out:
    out.write(" {\n" + ",\n".join(entries) + "\n }\n")
print(f"{len(rigid) // 4} rigid waters written to {dst}")
