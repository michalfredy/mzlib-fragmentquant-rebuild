# From code to specification to new code

**Can a specification that POLYREQ extracts from code carry an algorithm well enough to rebuild it in another language?
Here, a model that never saw the code rebuilt 955 lines of C# scientific code in C++ from the specification alone.**

## What was done

1. **The code:** 955 lines of C# from [mzLib](https://github.com/smith-chem-wisc/mzLib), an open-source mass-spectrometry
   library: fragment co-elution, interference correction and quantification (`FragmentCoElution`, `FragmentQuantity`
   and what they call). It was written after July 2026, so it is newer than the models' training data. A copy is in `original/`.
2. **The specification:** POLYREQ extracted it from the code automatically, with nothing edited by hand: 97 artifacts,
   including 38 business rules, 13 use cases, 13 entry points, 14 sequence diagrams, a domain model and a business
   process. It cost about $11 on Qwen and is kept in POLYREQ.
3. **The rebuild:** DeepSeek V4.1 Flash, a small low-cost model, wrote C++20 from the specification alone. It had only
   the original's function names and types (`cpp/full_spec/rebuilt.hpp`), never the code. 13 turns, $0.07.
4. **The test:** the original and the rebuild ran side by side on 21,378 inputs (realistic measurements, edge cases,
   extreme values and invalid arguments), and every number of every output was compared.

## Result

- **Every invalid input is caught.** All 6,372 inputs the original refuses, the rebuild refuses too, 6,365 of them
  with the same error type.
- **93.3 % of calculated results are identical:** 14,004 of 15,006, of which 11,458 match to the last bit and the rest
  within 2 parts per million. On the standard test set (typical inputs and edge cases) the share is 97.9 %.
- **The other results come from five numerical details.** Each one traces to one place in the specification, and each
  was confirmed by changing only that detail in a copy of the rebuild. With all five changed, 18 results still differ.
  16 of those 18 are ties decided in the 16th digit, which no specification can settle.

## What it shows for a migration

- **The specification carries the algorithm.** A model with no access to the code rebuilt it in another language,
  including its input checks.
- **The gaps show up in the test.** Running the rebuild against the original shows which sentence of the
  specification to sharpen. The rebuilding model had already flagged two of the five details as unsure in its own list of
  assumptions (`cpp/full_spec/assumptions.md`).
- **The rules hold up.** The specification was read against the code statement by statement, and none of its 148
  business-rule statements was wrong.
- **The cost is low:** about $11 to extract the specification and $0.07 per rebuild.

## Try it

```bash
python3 harness/run.py cpp/full_spec
```

This needs python3 and a C++20 compiler. Per-set results, the five details, a rebuild from the business layer alone,
the specification check and the folder layout are in [docs/details.md](docs/details.md).

## Licence

This repository is under the GNU LGPL-3.0 (`LICENSE`, with the GPL-3.0 text it builds on in `COPYING`).
`original/` is mzLib's code under its own LGPL-3.0; `original/NOTICE.md` lists what was changed.
