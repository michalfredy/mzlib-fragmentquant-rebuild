"""Background input set: small peaks on a large, constant background (peak 1e-6 to 1e-2 of the background)."""
import json, math, random
R = random.Random(5150); cases = []
def add(fn, name, **a): cases.append({"id": f"{fn} | {name} | {len(cases)}", "fn": fn, "args": a})
for rep in range(120):
    n, k = R.choice([12, 25, 60]), R.choice([3, 6, 10])
    base = 10 ** R.choice([4, 6, 8]); h = base * 10 ** R.choice([-2, -4, -6])   # small peak on a big background
    apex = R.uniform(2, n - 3); w = R.uniform(1, 3)
    tr = [[round(base + h * l * math.exp(-0.5 * ((i - apex) / w) ** 2) + R.gauss(0, h * 0.01), 6) for i in range(n)] for l in [R.uniform(0.2, 1) for _ in range(k)]]
    lib = [round(R.uniform(0.1, 1), 3) for _ in range(k)]
    nm = f"base{int(math.log10(base))} peak{int(math.log10(h))} n{n} k{k} r{rep}"
    add("Score", nm, traces=tr, **{"from": 0, "to": n - 1}); add("BestFragment", nm, traces=tr, **{"from": 0, "to": n - 1})
    add("CorrelationsTo", nm, traces=tr, reference=tr[0], **{"from": 0, "to": n - 1})
    add("InterferenceCorrectedAreas", nm, traces=tr, start=0, end=n - 1, apexHalfWidth=1)
    add("FindApexes", nm, traces=tr, libraryIntensities=lib, halfWidth=2, maxCount=3)
json.dump(cases, open("cases.json", "w")); print(len(cases), "cases")
