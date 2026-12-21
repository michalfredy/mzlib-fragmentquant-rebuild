"""Compare a rebuild's outputs with the original's, case by case.

Value cases and refusals are counted apart. A value is the same when every number agrees within 2e-6 (relative);
a refusal is the same when the rebuild refuses with the same kind of exception
(ArgumentOutOfRangeException = std::out_of_range, ArgumentException = std::invalid_argument).

    python3 compare.py cases.json out_original.json out_rebuilt.json diffs.json
"""
import collections, gzip, json, math, sys

KIND = {"ArgumentOutOfRangeException": "OutOfRange", "ArgumentException": "Invalid"}


def load(path):
    with (gzip.open(path, "rt") if path.endswith(".gz") else open(path)) as f:
        return json.load(f)


def num(x):
    if isinstance(x, str):
        return float("nan") if x == "NaN" else (math.inf if x == "inf" else -math.inf)
    return float(x)


def close(a, b, tol):
    if isinstance(a, dict) and isinstance(b, dict):
        return set(a) == set(b) and all(close(a[k], b[k], tol) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(close(x, y, tol) for x, y in zip(a, b))
    if isinstance(a, (int, float, str)) and isinstance(b, (int, float, str)) and not (isinstance(a, str) and a not in ("NaN", "inf", "-inf")):
        try:
            x, y = num(a), num(b)
        except ValueError:
            return a == b
        if math.isnan(x) or math.isnan(y):
            return math.isnan(x) and math.isnan(y)
        if math.isinf(x) or math.isinf(y):
            return x == y
        return abs(x - y) <= tol * max(1.0, abs(x), abs(y))
    return a == b


def grade(a, b):
    if b.get("error") == "NotExposed":
        return "not run: a null input (C++ has no null)"
    if "error" in a and "error" in b:
        return "refuses: same kind" if KIND.get(a["error"].split(":")[0]) == b["error"] else "refuses: other kind"
    if "error" in a:
        return "DIFF: original refuses, rebuild answers"
    if "error" in b:
        return "DIFF: rebuild refuses, original answers"
    if close(a["ok"], b["ok"], 2e-6):
        return "value: same"
    if close(a["ok"], b["ok"], 1e-3):
        return "value: within 0.1 %"
    return "DIFF: other value"


def compare(cases_path, original_path, rebuilt_path, diffs_path=None):
    cases = {c["id"]: c for c in load(cases_path)}
    o, r = load(original_path), load(rebuilt_path)
    g = {k: grade(o[k], r[k]) for k in o}
    run = [k for k in o if not g[k].startswith("not run")]
    vals = [k for k in run if "error" not in o[k]]
    refs = [k for k in run if "error" in o[k]]
    summary = {
        "cases": len(o), "run": len(run),
        "values": len(vals), "values_same": sum(g[k] == "value: same" for k in vals),
        "refusals": len(refs), "refused_too": sum(g[k].startswith("refuses") for k in refs),
        "refusals_same_kind": sum(g[k] == "refuses: same kind" for k in refs),
        "grades": dict(collections.Counter(g.values())),
    }
    if diffs_path:
        with open(diffs_path, "w") as f:
            json.dump([{"id": k, "fn": cases[k]["fn"], "grade": g[k], "original": o[k], "rebuilt": r[k]}
                       for k in run if g[k] not in ("value: same", "refuses: same kind")], f, indent=0)
    return summary


if __name__ == "__main__":
    s = compare(*sys.argv[1:5])
    print(json.dumps(s, indent=1))
