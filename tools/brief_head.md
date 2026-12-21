You are rebuilding a C# library in C++ from its specification alone. You cannot see the original code and must not try to: everything you know about the library comes from the specification below.

Goal: a C++ library that behaves exactly like the original. Given the same inputs it must return the same numbers, refuse the same inputs, and handle the same edge cases. Someone will run your library and the original side by side on thousands of inputs and compare every number.

The interface is fixed: `rebuilt.hpp` (below, also readable with `read_file`) declares every function with the original's parameter and return types. Do not change it. Write three files with the tools you have:

1. `rebuilt.cpp`: `#include "rebuilt.hpp"` and implement every declaration. C++20, standard library only. Any helpers you need go in this file.
2. `assumptions.md`: every point where the specification is unclear, incomplete or could be read two ways, and what you chose. One line each: `- A-nn · artifact(s) · what was unclear · what you chose · confidence (high/medium/low)`.
3. `sanity_check.cpp`: a `main` that exercises every function at least once, plus a few refusals, and prints any failures. Run it with `build_and_run` and fix what fails.

A refusal is a thrown exception derived from std::exception. `FragmentQuantity::Quantify(areas, selected, floor)` is EP-12 and `Quantify(area, floor)` is EP-13; `FragmentCoElution::FindApexes(apexScores, halfWidth, maxCount)` is EP-06. `Smooth`, `SavitzkyGolay9`, `BestFragment` and `TopIndices` are the smoothing, Savitzky-Golay smoothing, best-fragment choice and top-values choice the rules describe.

When all three files are written and the sanity check compiles and passes, call `finish` with a short summary.

The interface:

```cpp
// The interface of the C# library, as C++. Implement every declaration in rebuilt.cpp. Do not change this file.
#pragma once
#include <string>
#include <utility>
#include <vector>

namespace MassSpectrometry {

using Trace = std::vector<double>;
using Traces = std::vector<std::vector<double>>;

struct PrecursorQuantity {
    double Value;
    std::string Kind;   // the kind's name as the specification gives it
    double Floor;
};

struct FragmentCoElution {
    static std::vector<double> Smooth(const Trace& trace);
    static std::vector<double> SavitzkyGolay9(const Trace& trace);
    static int BestFragment(const Traces& traces, int from, int to);
    static std::vector<double> CorrelationsTo(const Traces& traces, const Trace& reference, int from, int to);
    static double Score(const Traces& traces, int from, int to);
    static int FindApex(const Traces& traces, const std::vector<double>& libraryIntensities, int halfWidth);
    static std::vector<int> FindApexes(const Traces& traces, const std::vector<double>& libraryIntensities, int halfWidth, int maxCount);
    static std::vector<int> FindApexes(const std::vector<double>& apexScores, int halfWidth, int maxCount);
    static std::vector<double> ApexScores(const Traces& traces, const std::vector<double>& libraryIntensities, int halfWidth);
    static std::pair<int, int> PeakBounds(const Trace& trace, int apex);   // (start, end)
    static std::vector<int> TopIndices(const std::vector<double>& values, int count);
};

struct FragmentQuantity {
    static double Area(const Trace& trace, int start, int end);
    static std::vector<double> InterferenceCorrectedAreas(const Traces& traces, int start, int end, int apexHalfWidth = 1);
    static std::vector<int> SelectAcrossRuns(const std::vector<std::vector<float>>& correlationsByRun, int count);
    static PrecursorQuantity Quantify(const std::vector<float>& areas, const std::vector<int>& selected, double floor);
    static PrecursorQuantity Quantify(double area, double floor);
};

}  // namespace MassSpectrometry
```

The specification follows.

