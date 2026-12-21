"""Test inputs for the mzLib fragment co-elution / quantity piece. Numbers as JSON; NaN / inf as strings."""
import json, math, random
R = random.Random(20261220)
def enc(x):
    if isinstance(x, float):
        if math.isnan(x): return "NaN"
        if math.isinf(x): return "inf" if x > 0 else "-inf"
        return x
    if isinstance(x, list): return [enc(v) for v in x]
    return x
def gauss(n, apex, width, height, noise=0.0, floor0=True):
    out = []
    for i in range(n):
        v = height * math.exp(-0.5 * ((i - apex) / width) ** 2) + (R.gauss(0, noise) if noise else 0.0)
        if floor0: v = max(0.0, v)
        out.append(round(v, 6))
    return out
def traces_set():
    """(name, traces, library) — library = the fragments' expected relative intensities."""
    sets = []
    for n in (9, 15, 30):
        for k in (1, 2, 3, 6):
            lib = [round(R.uniform(0.1, 1.0), 4) for _ in range(k)]
            apex = R.uniform(2, n - 3); w = R.uniform(1.0, 3.0)
            tr = [gauss(n, apex, w, 1000 * l, noise=5) for l in lib]
            sets.append((f"coelute n{n} k{k}", tr, lib))
            if k >= 3:
                bad = [t[:] for t in tr]
                bad[1] = [a + b for a, b in zip(bad[1], gauss(n, (apex + n / 2) % n, 1.5, 1500))]
                sets.append((f"interfered n{n} k{k}", bad, lib))
                spike = [t[:] for t in tr]; i = int(round(apex)); spike[2][i] *= 4
                sets.append((f"spike-at-apex n{n} k{k}", spike, lib))
    sets += [("zeros", [[0.0] * 12 for _ in range(3)], [1, 0.5, 0.2]),
             ("one point each", [[5.0], [3.0], [1.0]], [1, 0.6, 0.2]),
             ("empty traces", [[], [], []], [1, 1, 1]),
             ("no traces", [], []),
             ("flat", [[7.0] * 10, [7.0] * 10, [3.0] * 10], [1, 1, 0.4]),
             ("edge apex", [gauss(12, 0, 1.2, 900), gauss(12, 0, 1.2, 500), gauss(12, 0, 1.2, 200)], [1, 0.55, 0.22]),
             ("edge apex end", [gauss(12, 11, 1.2, 900), gauss(12, 11, 1.2, 500), gauss(12, 11, 1.2, 200)], [1, 0.55, 0.22]),
             ("negatives", [[-1.0, 2.0, 5.0, 2.0, -1.0, 0.0, 0.0], [0.0, 1.0, 3.0, 1.0, 0.0, -2.0, 0.0], [0.0, 0.5, 1.0, 0.5, 0.0, 0.0, 0.0]], [1, 0.6, 0.2]),
             ("with NaN", [[0.0, 1.0, float("nan"), 3.0, 1.0, 0.0], [0.0, 2.0, 4.0, 2.0, 0.0, 0.0], [0.0, 1.0, 2.0, 1.0, 0.0, 0.0]], [1, 1, 0.5]),
             ("ragged", [[0.0, 1.0, 4.0, 1.0, 0.0, 0.0, 0.0], [0.0, 2.0, 4.0, 2.0], [0.0, 1.0, 2.0, 1.0, 0.0]], [1, 1, 0.5]),
             ("two peaks", [[a + b for a, b in zip(gauss(25, 6, 1.5, 800), gauss(25, 18, 1.5, 600))],
                            [a + b for a, b in zip(gauss(25, 6, 1.5, 400), gauss(25, 18, 1.5, 300))],
                            [a + b for a, b in zip(gauss(25, 6, 1.5, 160), gauss(25, 18, 1.5, 120))]], [1, 0.5, 0.2]),
             ("plateau", [[0, 1, 5, 5, 5, 1, 0, 0, 0, 0.0], [0, 1, 3, 3, 3, 1, 0, 0, 0, 0.0], [0, 0.5, 1, 1, 1, 0.5, 0, 0, 0, 0.0]], [1, 0.6, 0.2])]
    return sets
def single_traces():
    out = [("gauss15", gauss(15, 7, 2, 1000, noise=10)), ("gauss9 edge", gauss(9, 0, 1.5, 500)),
           ("gauss30 two", [a + b for a, b in zip(gauss(30, 8, 2, 900), gauss(30, 20, 2.5, 700))]),
           ("spike", [0.0] * 6 + [1000.0] + [0.0] * 6), ("zeros", [0.0] * 10), ("empty", []), ("one", [4.0]),
           ("two", [4.0, 2.0]), ("three", [1.0, 5.0, 2.0]), ("eight", [1, 3, 6, 9, 7, 4, 2, 1.0]), ("nine", [1, 3, 6, 9, 10, 7, 4, 2, 1.0]),
           ("ten", [0, 1, 3, 6, 9, 10, 7, 4, 2, 1.0]), ("negatives", [-5.0, -1.0, 3.0, 8.0, 3.0, -1.0, -5.0, 0.0, 2.0, 0.0]),
           ("with NaN", [0.0, 1.0, 2.0, float("nan"), 2.0, 1.0, 0.0, 0.0, 0.0, 0.0]),
           ("flat", [3.0] * 12), ("plateau", [0, 1, 5, 5, 5, 5, 1, 0, 0, 0, 0.0]), ("noisy", [round(abs(R.gauss(50, 30)), 3) for _ in range(20)])]
    return out
cases = []
def add(fn, name, **a): cases.append({"id": f"{fn} | {name} | {len(cases)}", "fn": fn, "args": {k: enc(v) for k, v in a.items()}})
for name, t in single_traces() + [("null", None)]:
    add("Smooth", name, trace=t); add("SavitzkyGolay9", name, trace=t)
    n = len(t) if t else 0
    for apex in sorted({0, n // 2, max(n - 1, 0), n, -1}):
        add("PeakBounds", f"{name} apex {apex}", trace=t, apex=apex)
    for s, e in [(0, n - 1), (1, n - 2), (n // 2, n // 2), (n - 1, 0), (-1, 3), (0, n), (2, 1)]:
        add("Area", f"{name} {s}..{e}", trace=t, start=s, end=e)
    for c in (0, 1, 3, n, n + 2, -1):
        add("TopIndices", f"{name} top {c}", values=t, count=c)
    for hw in (0, 1, 2):
        for mc in (0, 1, 3):
            add("FindApexesFromScores", f"{name} hw{hw} max{mc}", apexScores=t, halfWidth=hw, maxCount=mc)
for name, tr, lib in traces_set():
    n = max((len(t) for t in tr), default=0)
    ranges = [(0, n - 1), (1, n - 2), (n // 3, 2 * n // 3), (n - 1, 0), (0, n), (-1, n - 1), (3, 3)]
    for f, t in ranges:
        add("BestFragment", f"{name} {f}..{t}", traces=tr, **{"from": f, "to": t})
        add("Score", f"{name} {f}..{t}", traces=tr, **{"from": f, "to": t})
        ref = tr[0] if tr else []
        add("CorrelationsTo", f"{name} {f}..{t}", traces=tr, reference=ref, **{"from": f, "to": t})
    for hw in (0, 1, 2, 3):
        add("ApexScores", f"{name} hw{hw}", traces=tr, libraryIntensities=lib, halfWidth=hw)
        add("FindApex", f"{name} hw{hw}", traces=tr, libraryIntensities=lib, halfWidth=hw)
        for mc in (1, 2, 4):
            add("FindApexes", f"{name} hw{hw} max{mc}", traces=tr, libraryIntensities=lib, halfWidth=hw, maxCount=mc)
    add("ApexScores", f"{name} short library", traces=tr, libraryIntensities=lib[:-1] if lib else [], halfWidth=1)
    for s, e in [(0, n - 1), (1, n - 2), (n // 3, 2 * n // 3), (n - 1, 0), (0, n)]:
        for ahw in (0, 1, 2):
            add("InterferenceCorrectedAreas", f"{name} {s}..{e} ahw{ahw}", traces=tr, start=s, end=e, apexHalfWidth=ahw)
def corr_runs(runs, frags, nan_rate=0.0):
    return [[(float("nan") if R.random() < nan_rate else round(R.uniform(-0.2, 1.0), 4)) for _ in range(frags)] for _ in range(runs)]
for runs, frags in [(1, 6), (3, 6), (4, 10), (2, 3), (3, 2), (0, 0), (2, 0)]:
    for nan_rate in (0.0, 0.3):
        c = corr_runs(runs, frags, nan_rate)
        for count in (0, 1, 3, 6, 12, -1):
            add("SelectAcrossRuns", f"{runs}x{frags} nan{nan_rate} count {count}", correlationsByRun=c, count=count)
add("SelectAcrossRuns", "ties", correlationsByRun=[[0.9, 0.9, 0.5, 0.9], [0.9, 0.9, 0.5, 0.9]], count=2)
add("SelectAcrossRuns", "ragged runs", correlationsByRun=[[0.9, 0.8, 0.5], [0.7, 0.6]], count=2)
add("SelectAcrossRuns", "null", correlationsByRun=None, count=2)
area_lists = [("plain", [1200.5, 800.25, 300.0, 50.0, 0.0, 10.0]), ("NaN some", [1200.0, float("nan"), 300.0, 80.0]),
              ("zeros", [0.0, 0.0, 0.0, 0.0]), ("negative", [-5.0, 100.0, 200.0, 50.0]), ("small", [0.5, 0.2, 0.1, 3.0]),
              ("empty", []), ("all NaN", [float("nan")] * 4), ("tiny floor", [1e-9, 2e-9, 3e-9])]
for name, areas in area_lists:
    m = len(areas)
    for sel in ([], [0], [0, 1, 2], list(range(m)), [0, 1, m], [2, 2, 1], [-1, 0, 1]):
        for floor in (0.0, 1.0, 100.0, float("nan")):
            add("QuantifyAreas", f"{name} sel {sel} floor {floor}", areas=areas, selected=sel, floor=floor)
for a in (0.0, 1e-12, 0.5, 1.0, 99.9, 100.0, 1e6, -3.0, float("nan"), float("inf")):
    for floor in (0.0, 1.0, 100.0, float("nan"), -1.0):
        add("QuantifyArea", f"{a} floor {floor}", area=a, floor=floor)
json.dump(cases, open("cases.json", "w"))
import collections; print(len(cases), "cases", dict(collections.Counter(c["fn"] for c in cases)))
