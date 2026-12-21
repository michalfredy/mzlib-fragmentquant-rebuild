# Details

## All numbers

The original and each rebuild ran on the same four input sets: 21,378 inputs. Every number of every output was
compared, and each refusal was checked for the same kind of error (`ArgumentOutOfRangeException` = `std::out_of_range`,
`ArgumentException` = `std::invalid_argument`).

| Rebuild from | Original returns a value: same result | Original refuses: rebuild refuses too | … with the same kind of error |
|---|---|---|---|
| **The whole specification (97 artifacts)** | **14,004 of 15,006 (93.3 %)** | **6,372 of 6,372** | **6,365 of 6,372** |
| The business layer only (81 artifacts: no sequence diagrams, component diagram or domain model) | 13,919 of 15,006 (92.8 %) | 6,013 of 6,372 | 1,523 of 6,372 |

Per input set, for the whole specification:

| Set | Value results the same | Refusals the same |
|---|---|---|
| Standard: every function, typical inputs, edge cases and refused inputs | 1,855 of 1,894 (97.9 %) | 998 of 1,005 |
| Hard A: realistic peaks (25–400 scans, 4–24 fragments), ties, extreme values, random and invalid arguments | 5,893 of 6,278 (93.9 %) | 2,654 of 2,654 |
| Hard B: the same generator with a seed chosen after the rebuild was finished | 5,818 of 6,234 (93.3 %) | 2,713 of 2,713 |
| Background: small peaks on a large constant background | 438 of 600 (73.0 %) | none to refuse |

38 more results are within 0.1 % (32 of them in the background set). The standard set has 2,926 cases; 27 of them
pass `null`, which C++ cannot take, so they are not run.

Cost of each rebuild: about $0.07 (9–13 model turns). The extraction cost about $11 on Qwen.

## The five details behind the differences

The full-spec rebuild differs from the original in 1,002 calculated results. Each detail below was confirmed by changing
only that detail in a copy of the rebuild and running all four sets again (`tools/diag.py`). Details overlap, so the
counts add up to more than 1,002.

| Results it settles alone | Detail | In the specification |
|---|---|---|
| 436 | Peak boundaries: the walk from the apex starts at the next time point, so the apex itself is never the lowest point | BL-005 does not say whether the apex counts. The model listed it as unsure (A-01 in `cpp/full_spec/assumptions.md`) |
| 181 | Correlation precision: Pearson computed from each value's difference to the mean. The rebuild used a shortcut that loses digits when a small peak sits on a large background (all 162 differences of the background set) | BL-014 gives the steps, not this formula detail |
| 171 | Interference correction: the local ratio replaces the weighted ratio | BL-022 says so. The model read it as "the smaller of the two" and listed it as unsure (A-11) |
| 120 | Near the apex, only scans where the best fragment is above 0 count | The business process BP-001 names the reference instead of the best fragment |
| 37 | Peak intensities are stored as 32-bit floats | Stated in the domain model, not in the rule |

With all five changed, 18 results still differ. 16 are exact ties: two candidates score the same, and the last binary
digit of floating-point rounding decides which wins (a plateau in the apex score 8, best fragments whose summed
correlations agree to 12 digits 5, interference-corrected areas built on such a tie 3). The other 2 are the peak-boundary
walk on a trace whose given apex is its last point.

The 7 refusals with another error type: with no fragment traces, `BestFragment` reports that there are no traces; the
rebuild checks the scan range first. The specification does not say which check comes first.

The business-layer-only rebuild differs mostly in which inputs a function refuses and with which error, and in the
co-elution window of the apex score. The sequence diagrams and entry points spell those out step by step.

## Is the specification correct?

One Opus agent read every artifact and link against the code; each statement and link it judged wrong was then checked
by hand.

| | Total | Right | Wrong | Unclear | Incomplete (true, misses an edge case) | Not checkable (purpose) |
|---|---|---|---|---|---|---|
| Statements | 728 | 642 | 2 | 22 | 36 | 26 |
| Links | 282 | 274 | 6 | 2 | | |

- Wrong: both in the business process BP-001: "every door is a public method returning a value" (CutPeak returns nothing) and "the local
  ratio is taken where the reference is positive" (the code tests the best fragment).
- Wrong links: BL-003 on UC-010/API-010 (that method finds its own apex), BL-024 on UC-013/API-013 (single-area
  quantify is BL-025), BR-007 from BL-033 (Area never refuses), BR-008 from BL-010 (the 9-point smoother is never called).
- Rules: 148 statements, 0 wrong, 6 unclear, 10 incomplete (ties, a zero, a half-width of 0, the cut point itself).
- 17 public methods have no entry point (helpers such as Smooth, BestFragment and TopIndices, and the peak type's members).

## Layout

| Folder | What |
|---|---|
| `cpp/full_spec/`, `cpp/business_only/` | The C++ rebuilds: `rebuilt.cpp`, the fixed interface `rebuilt.hpp`, the model's own `sanity_check.cpp`, and `assumptions.md` (every point the model found unclear and what it chose) |
| `original/` | The original C# code (mzLib, LGPL-3.0) |
| `harness/` | The four input sets (`standard/`, `hard_a/`, `hard_b/`, `background/`), each with its generator, `cases.json` and the original's outputs `out_original.json` (large files gzipped); `runner_original/` runs the original; `driver.cpp`, `to_text.py` and `from_text.py` run a C++ rebuild; `compare.py`; `run.py` does it all |
| `results/` | Per rebuild and set: the rebuild's outputs, every difference (`*_diffs.json`) and `summary.json` |
| `docs/` | This page |
| `tools/` | The DeepSeek loop (`agent_loop_cpp.py`, which reads an OpenRouter key from `OPENROUTER_API_KEY`), the start of its brief (`brief_head.md`; the specification followed it) and the cause check (`diag.py`) |

## Reproduce

Run a rebuild on all four sets and compare it with the original (needs python3 and a C++20 compiler):

```bash
python3 harness/run.py cpp/full_spec
```

Confirm the causes (needs clang++):

```bash
python3 tools/diag.py
```

Make the original's outputs yourself (needs .NET 10; unzip a `.gz` set first):

```bash
dotnet run --project harness/runner_original -c Release -- harness/standard/cases.json out_original.json
```

Each `gen_*.py` writes its set's `cases.json` to the current folder, the same file each time.
