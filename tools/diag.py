"""Confirm the causes of the full-spec rebuild's differences: patch a copy of cpp/full_spec/rebuilt.cpp with each cause
alone, then all together, run all four sets and count the results that stay different (values; refusals apart).

    python3 tools/diag.py        (from the repository root; needs python3 and clang++)
"""
import collections, json, os, subprocess, sys, tempfile
sys.path.insert(0, "harness")
from compare import compare

CAUSES = {'walk': 'the peak-boundary walk starts at the time point next to the apex, so the apex is never the valley', 'replace': "an interfered fragment's local ratio replaces its weighted ratio", 'gate': 'near the apex, only scans where the best fragment is above 0 count', 'float': 'peak intensities are held as 32-bit floats', 'pearson': 'Pearson in two passes: the differences from the mean, not sums of squares minus the squared mean'}
P = {'walk': [('int valley = apex;', 'int valley = -1;'), ('if (intensity[static_cast<std::size_t>(i)] < intensity[static_cast<std::size_t>(valley)]) {', 'if (valley < 0 || intensity[static_cast<std::size_t>(i)] < intensity[static_cast<std::size_t>(valley)]) {')], 'replace': [('const long long lo = std::max<long long>(start,', 'ratio = std::numeric_limits<double>::infinity();\n            const long long lo = std::max<long long>(start,')], 'gate': [('if (reference[static_cast<std::size_t>(s)] > 0.0) {\n                    ratio = CsMin', 'if (bestTrace[static_cast<std::size_t>(s)] > 0.0) {\n                    ratio = CsMin')], 'float': [('    std::vector<double> intensity(trace.begin(), trace.end());\n', '    std::vector<double> intensity(trace.begin(), trace.end());\n    for (auto& v : intensity) v = static_cast<double>(static_cast<float>(v));\n')], 'pearson': [('    double sumA = 0.0, sumB = 0.0;\n    double sumAA = 0.0, sumBB = 0.0, sumAB = 0.0;\n    for (int i = 0; i < points; ++i) {\n        const double va = a[i];\n        const double vb = b[i];\n        sumA += va;\n        sumB += vb;\n        sumAA += va * va;\n        sumBB += vb * vb;\n        sumAB += va * vb;\n    }\n    const double n = static_cast<double>(points);\n    const double meanA = sumA / n;\n    const double meanB = sumB / n;\n    const double varA = sumAA / n - meanA * meanA;\n    const double varB = sumBB / n - meanB * meanB;\n    if (!(varA > kFlatFraction * sumAA) || !(varB > kFlatFraction * sumBB)) return NotANumber();\n    const double cov = sumAB / n - meanA * meanB;\n    const double denom = std::sqrt(varA * varB);\n    if (!(denom > 0.0)) return NotANumber();\n    return cov / denom;\n', '    double meanA = 0, meanB = 0, squaresA = 0, squaresB = 0;\n    for (int i = 0; i < points; ++i) { meanA += a[i]; meanB += b[i]; squaresA += a[i] * a[i]; squaresB += b[i] * b[i]; }\n    meanA /= points; meanB /= points;\n    double cov = 0, varA = 0, varB = 0;\n    for (int i = 0; i < points; ++i) { double da = a[i] - meanA, db = b[i] - meanB; cov += da * db; varA += da * da; varB += db * db; }\n    return varA > 1e-20 * squaresA && varB > 1e-20 * squaresB ? cov / std::sqrt(varA * varB) : NotANumber();\n')]}
base = open("cpp/full_spec/rebuilt.cpp").read()
SETS = ["standard", "hard_a", "hard_b", "background"]
def prepare(tmp):
    for s in SETS:
        os.makedirs(f"{tmp}/{s}", exist_ok=True)
        src_c = f"harness/{s}/cases.json" + ("" if os.path.exists(f"harness/{s}/cases.json") else ".gz")
        subprocess.run(f"{'gunzip -c' if src_c.endswith('.gz') else 'cat'} {src_c} > {tmp}/{s}/cases.json", shell=True, check=True)
        subprocess.run([sys.executable, "-I", os.path.abspath("harness/to_text.py"), "cases.json", "cases.txt", "null_cases.json"], cwd=f"{tmp}/{s}", check=True, capture_output=True)
def run(names, tmp):
    code = base
    for n in names:
        for a, b in P[n]:
            assert code.count(a) == 1, (n, a[:50]); code = code.replace(a, b)
    d = f"{tmp}/v_{'_'.join(names) or 'none'}"; os.makedirs(d, exist_ok=True)
    open(f"{d}/rebuilt.hpp", "w").write(open("cpp/full_spec/rebuilt.hpp").read()); open(f"{d}/rebuilt.cpp", "w").write("#include <limits>\n" + code)
    subprocess.run(["clang++", "-std=c++20", "-O2", f"-I{d}", f"{d}/rebuilt.cpp", "harness/driver.cpp", "-o", f"{d}/drv"], check=True)
    out = {}
    for s in SETS:
        w = f"{tmp}/{s}"
        subprocess.run([f"{d}/drv", "cases.txt", f"{d}/{s}.txt"], cwd=w, check=True)
        subprocess.run([sys.executable, "-I", os.path.abspath("harness/from_text.py"), f"{d}/{s}.txt", "null_cases.json", f"{d}/{s}.json"], cwd=w, check=True, capture_output=True)
        orig = f"harness/{s}/out_original.json" + ("" if os.path.exists(f"harness/{s}/out_original.json") else ".gz")
        r = compare(f"{w}/cases.json", orig, f"{d}/{s}.json", f"{d}/{s}_diffs.json")
        out[s] = {k: x for k, x in ((x["id"], x) for x in json.load(open(f"{d}/{s}_diffs.json"))) if not x["grade"].startswith("refuses")}
    return out
with tempfile.TemporaryDirectory() as tmp:
    prepare(tmp)
    none = run([], tmp)
    print("different results as rebuilt:", {s: len(none[s]) for s in SETS}, "total", sum(len(v) for v in none.values()))
    for names in [[n] for n in CAUSES] + [list(CAUSES)]:
        v = run(names, tmp)
        fixed = sum(len(set(none[s]) - set(v[s])) for s in SETS); added = sum(len(set(v[s]) - set(none[s])) for s in SETS)
        label = CAUSES[names[0]] if len(names) == 1 else "all five together"
        print(f"- {label}: fixes {fixed}, new {added}, left {sum(len(v[s]) for s in SETS)}", {s: len(v[s]) for s in SETS})
    left = [x for s in SETS for x in v[s].values()]
    print("left after all five, by function:", dict(collections.Counter(x["fn"] for x in left)))
