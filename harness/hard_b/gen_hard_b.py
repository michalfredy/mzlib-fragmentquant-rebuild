"""Hard input set B (the same generator as A, another seed): realistic sizes and dynamic range, missing scans, tailing peaks,
interference, exact ties, extreme magnitudes, NaN/inf, and random (often invalid) arguments."""
import json, math, random, collections
R = random.Random(271828)
def enc(x):
    if isinstance(x, float):
        if math.isnan(x): return "NaN"
        if math.isinf(x): return "inf" if x > 0 else "-inf"
        return x
    if isinstance(x, list): return [enc(v) for v in x]
    return x
def peak(n, apex, width, height, tail=0.0):
    out = []
    for i in range(n):
        d = (i - apex) / width
        v = height * math.exp(-0.5 * d * d)
        if tail and i > apex: v = max(v, height * math.exp(-(i - apex) / (tail * width)) * 0.6)
        out.append(v)
    return out
def realistic(n, k):
    lib = [10 ** R.uniform(-1.3, 0) for _ in range(k)]
    apex = R.choice([R.uniform(0, n - 1), R.uniform(0, 2), R.uniform(n - 3, n - 1)])
    w = R.uniform(0.7, max(1.0, n / 12)); tail = R.choice([0.0, 0.0, R.uniform(0.5, 3)])
    top = 10 ** R.uniform(2, 9); base = R.choice([0.0, top * R.uniform(0, 0.05)])
    lib2 = [l * R.uniform(0.7, 1.3) for l in lib]          # measured ratios drift from the library
    tr = []
    for l in lib2:
        t = [base + v for v in peak(n, apex, w, top * l, tail)]
        t = [max(0.0, v + R.gauss(0, 0.02 * top * l + 1)) for v in t]
        tr.append(t)
    for f in R.sample(range(k), min(k, R.choice([0, 0, 1, 2, 3]))):   # interference
        o = R.uniform(0, n - 1); tr[f] = [a + b for a, b in zip(tr[f], peak(n, o, R.uniform(0.7, 3), top * R.uniform(0.2, 3)))]
    if R.random() < 0.5:                                   # missing scans
        miss = R.sample(range(n), max(1, int(n * R.uniform(0.03, 0.15))))
        for t in tr:
            for i in miss: t[i] = 0.0
    return [[round(v, 4) for v in t] for t in tr], [round(l, 4) for l in lib]
def quantized(n, k):
    lib = [R.choice([1.0, 0.5, 0.5, 0.25]) for _ in range(k)]
    return [[float(R.choice([0, 0, 1, 2, 2, 3, 3, 3, 4])) for _ in range(n)] for _ in range(k)], lib
def extreme(n, k):
    kind = R.choice(["huge", "tiny", "mixed", "naninf", "negative"])
    if kind == "huge": tr = [[v * 1e300 for v in peak(n, n / 2, 2, R.uniform(1, 100))] for _ in range(k)]
    elif kind == "tiny": tr = [[v * 1e-310 for v in peak(n, n / 2, 2, R.uniform(1, 100))] for _ in range(k)]
    elif kind == "mixed": tr = [[v * 10 ** R.choice([-200, 0, 200]) for v in peak(n, R.uniform(0, n - 1), 1.5, 50)] for _ in range(k)]
    elif kind == "naninf":
        tr = [peak(n, n / 2, 2, 100) for _ in range(k)]
        for _ in range(max(1, n // 6)): tr[R.randrange(k)][R.randrange(n)] = R.choice([float("nan"), float("inf"), -float("inf")])
    else: tr = [[v - R.uniform(0, 60) for v in peak(n, n / 2, 2, 100)] for _ in range(k)]
    return tr, [round(R.uniform(-0.2, 1.0), 3) for _ in range(k)]
def rint(lo, hi): return R.randint(lo, hi)
cases = []
def add(fn, name, **a): cases.append({"id": f"{fn} | {name} | {len(cases)}", "fn": fn, "args": {k: enc(v) for k, v in a.items()}})
sets = []
for rep in range(6):
    for n in (25, 60, 150, 400):
        for k in (4, 8, 12, 24): sets.append((f"real n{n} k{k} r{rep}",) + realistic(n, k))
for rep in range(25): n, k = rint(5, 40), rint(2, 8); sets.append((f"ties n{n} k{k} r{rep}",) + quantized(n, k))
for rep in range(25): n, k = rint(5, 40), rint(2, 6); sets.append((f"extreme n{n} k{k} r{rep}",) + extreme(n, k))
for name, tr, lib in sets:
    n = len(tr[0]); k = len(tr)
    for _ in range(5):
        f, t = rint(-3, n + 2), rint(-3, n + 2)
        if R.random() < 0.6: f, t = min(f, t), max(f, t)
        add("BestFragment", f"{name} {f}..{t}", traces=tr, **{"from": f, "to": t})
        add("Score", f"{name} {f}..{t}", traces=tr, **{"from": f, "to": t})
        ref = R.choice([tr[0], tr[R.randrange(k)], [v * 2 for v in tr[0]], tr[0][:-1]])
        add("CorrelationsTo", f"{name} {f}..{t}", traces=tr, reference=ref, **{"from": f, "to": t})
    for _ in range(3):
        hw = R.choice([0, 1, 2, 3, 5, rint(-2, n + 2)])
        libx = R.choice([lib, lib, lib[:-1], lib + [0.3], [0.0] * k])
        add("ApexScores", f"{name} hw{hw}", traces=tr, libraryIntensities=libx, halfWidth=hw)
        add("FindApex", f"{name} hw{hw}", traces=tr, libraryIntensities=libx, halfWidth=hw)
        mc = R.choice([1, 2, 3, 5, rint(-1, n + 2)])
        add("FindApexes", f"{name} hw{hw} max{mc}", traces=tr, libraryIntensities=libx, halfWidth=hw, maxCount=mc)
    for _ in range(4):
        s, e = rint(-2, n + 1), rint(-2, n + 1)
        if R.random() < 0.7: s, e = min(s, e), max(s, e)
        add("InterferenceCorrectedAreas", f"{name} {s}..{e}", traces=tr, start=s, end=e, apexHalfWidth=R.choice([0, 1, 2, 3, rint(-1, 6)]))
    for i in range(min(k, 3)):
        t = tr[i]
        add("Smooth", f"{name} f{i}", trace=t); add("SavitzkyGolay9", f"{name} f{i}", trace=t)
        for apex in {R.randrange(n), max(range(n), key=lambda j: t[j] if t[j] == t[j] else -1e308), rint(-1, n)}:
            add("PeakBounds", f"{name} f{i} apex {apex}", trace=t, apex=apex)
        s, e = rint(-1, n), rint(-1, n); add("Area", f"{name} f{i} {s}..{e}", trace=t, start=s, end=e)
        add("TopIndices", f"{name} f{i}", values=t, count=R.choice([1, 3, 5, n, rint(-1, n + 3)]))
        add("FindApexesFromScores", f"{name} f{i}", apexScores=t, halfWidth=R.choice([0, 1, 2, 4, rint(-1, n)]), maxCount=R.choice([1, 2, 4, rint(-1, n)]))
for rep in range(250):
    runs, frags = R.choice([1, 2, 3, 5, 8, 12]), R.choice([1, 2, 4, 6, 10, 20, 30])
    q = R.choice([None, 0.1, 0.25]); nan = R.choice([0.0, 0.0, 0.2, 0.5])
    c = [[(float("nan") if R.random() < nan else (round(R.uniform(-0.3, 1.0) / q) * q if q else round(R.uniform(-0.3, 1.0), 5))) for _ in range(frags)] for _ in range(runs)]
    if R.random() < 0.08 and runs > 1: c[-1] = c[-1][:-1]
    add("SelectAcrossRuns", f"r{rep} {runs}x{frags}", correlationsByRun=c, count=R.choice([1, 3, 6, frags, rint(-2, frags + 3)]))
for rep in range(800):
    m = R.choice([1, 2, 3, 6, 12, 30])
    areas = [R.choice([10 ** R.uniform(-3, 9), 0.0, -R.uniform(0, 100), float("nan"), float("inf"), 1e-40, 3e38]) for _ in range(m)]
    sel = R.choice([list(range(m)), R.sample(range(m), R.randint(0, m)), [R.randint(-1, m) for _ in range(R.randint(1, 4))], [0, 0]])
    floor = R.choice([0.0, 1.0, 100.0, 1e6, float("nan"), float("inf"), -1.0, 1e-40])
    add("QuantifyAreas", f"r{rep}", areas=areas, selected=sel, floor=floor)
for rep in range(400):
    a = R.choice([10 ** R.uniform(-15, 15), 0.0, -1.0, float("nan"), float("inf"), -float("inf"), 5e-324, 1.7976931348623157e308])
    fl = R.choice([0.0, 1.0, a, 10 ** R.uniform(-5, 6), float("nan"), float("inf"), -1.0, 5e-324])
    add("QuantifyArea", f"r{rep}", area=a, floor=fl)
json.dump(cases, open("cases.json", "w"))
print(len(cases), "cases", dict(collections.Counter(c["fn"] for c in cases)))
