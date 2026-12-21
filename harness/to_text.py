"""cases.json -> cases.txt for the C++ driver. Cases with a null input are left out (C++ has no null vector)."""
import json, sys
ORDER = {"Smooth": ["trace"], "SavitzkyGolay9": ["trace"], "BestFragment": ["traces", "from", "to"],
         "CorrelationsTo": ["traces", "reference", "from", "to"], "Score": ["traces", "from", "to"],
         "FindApex": ["traces", "libraryIntensities", "halfWidth"], "FindApexes": ["traces", "libraryIntensities", "halfWidth", "maxCount"],
         "FindApexesFromScores": ["apexScores", "halfWidth", "maxCount"], "ApexScores": ["traces", "libraryIntensities", "halfWidth"],
         "PeakBounds": ["trace", "apex"], "TopIndices": ["values", "count"], "Area": ["trace", "start", "end"],
         "InterferenceCorrectedAreas": ["traces", "start", "end", "apexHalfWidth"], "SelectAcrossRuns": ["correlationsByRun", "count"],
         "QuantifyAreas": ["areas", "selected", "floor"], "QuantifyArea": ["area", "floor"]}
def num(v): return {"NaN": "nan", "inf": "inf", "-inf": "-inf"}[v] if isinstance(v, str) else repr(float(v)) if isinstance(v, float) else str(v)
def enc(v):
    if isinstance(v, list):
        if v and all(isinstance(r, list) for r in v): return f"M{len(v)}:" + "|".join(",".join(num(x) for x in r) for r in v)
        return "L:" + ",".join(num(x) for x in v)
    return num(v)
def has_null(v): return v is None or (isinstance(v, list) and any(has_null(x) for x in v))
out, skipped = [], []
for c in json.load(open(sys.argv[1])):
    args = [c["args"][k] for k in ORDER[c["fn"]]]
    if any(has_null(a) for a in args): skipped.append(c["id"]); continue
    assert all("\t" not in x for x in [c["id"]]), c["id"]
    out.append("\t".join([c["id"], c["fn"]] + [enc(a) for a in args]))
open(sys.argv[2], "w").write("\n".join(out) + "\n"); json.dump(skipped, open(sys.argv[3], "w"))
print(len(out), "cases written,", len(skipped), "with a null left out")
