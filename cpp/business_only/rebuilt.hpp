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
