"""out_cpp.txt -> JSON in the C# runner's encoding; left-out null cases become NotExposed."""
import json, math, sys
def num(s):
    x = float(s)
    if math.isnan(x): return "NaN"
    if math.isinf(x): return "inf" if x > 0 else "-inf"
    return x
res = {}
for line in open(sys.argv[1]):
    if not line.strip(): continue
    cid, st, v = line.rstrip("\n").split("\t", 2)
    if st == "ERR": res[cid] = {"error": v.split(" ", 1)[0] if v.split(" ", 1)[0] in ("OutOfRange", "Invalid") else "Other", "message": v}; continue
    tag, body = v.split(":", 1)
    if tag == "L": val = [num(x) for x in body.split(",")] if body else []
    elif tag == "LI": val = [int(x) for x in body.split(",")] if body else []
    elif tag == "I": val = int(body)
    elif tag == "D": val = num(body)
    elif tag == "Q": a, k, f = body.split(","); val = {"Value": num(a), "Kind": k, "Floor": num(f)}
    res[cid] = {"ok": val}
for cid in json.load(open(sys.argv[2])): res[cid] = {"error": "NotExposed", "message": "null input does not exist in C++"}
json.dump(res, open(sys.argv[3], "w")); print(len(res), "results")
