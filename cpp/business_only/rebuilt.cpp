#include "rebuilt.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace MassSpectrometry {
namespace {

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kFlatTolerance = 1e-20;
constexpr double kInterferenceCorrelation = 0.8;
constexpr double kInterferenceMargin = 1.5;
constexpr int kMinimumFragments = 3;
constexpr double kDefaultCutThreshold = 0.6;

[[noreturn]] void Refuse(const char* message) { throw std::invalid_argument(message); }

// Math.Min / Math.Max of .NET: a NaN operand wins.
double MinDotNet(double a, double b) {
    if (std::isnan(a)) return a;
    if (std::isnan(b)) return b;
    return a < b ? a : b;
}

double MaxDotNet(double a, double b) {
    if (std::isnan(a)) return a;
    if (std::isnan(b)) return b;
    return a > b ? a : b;
}

// Double.CompareTo of .NET: NaN is lower than every number, -0.0 equals 0.0.
int CompareDotNet(double x, double y) {
    const bool nanX = std::isnan(x);
    const bool nanY = std::isnan(y);
    if (nanX && nanY) return 0;
    if (nanX) return -1;
    if (nanY) return 1;
    if (x < y) return -1;
    if (x > y) return 1;
    return 0;
}

std::size_t ScanCount(const Traces& traces) {
    if (traces.empty()) Refuse("the fragment traces are empty");
    const std::size_t scans = traces.front().size();
    for (const Trace& trace : traces) {
        if (trace.size() != scans) Refuse("the fragment traces differ in length");
    }
    return scans;
}

void CheckScanRange(std::size_t scans, int start, int end) {
    if (start < 0 || end < 0 || static_cast<std::size_t>(end) >= scans || start > end) {
        Refuse("the scan range does not lie within the traces");
    }
}

void CheckFloor(double floor) {
    if (!std::isfinite(floor) || floor < 0.0) Refuse("the floor is not a valid area");
}

// Pearson correlation, NaN when the range is too short or either trace is flat.
double PearsonCorrelation(const Trace& a, const Trace& b, int from, int to) {
    const int points = to - from + 1;
    if (points < 2) return kNaN;
    if (from < 0 || to < 0 || static_cast<std::size_t>(to) >= a.size() ||
        static_cast<std::size_t>(to) >= b.size()) {
        Refuse("the scan range does not lie within the traces");
    }
    double sumA = 0.0;
    double sumB = 0.0;
    for (int i = from; i <= to; ++i) {
        sumA += a[i];
        sumB += b[i];
    }
    const double meanA = sumA / points;
    const double meanB = sumB / points;
    double covariance = 0.0;
    double varianceA = 0.0;
    double varianceB = 0.0;
    double squaresA = 0.0;
    double squaresB = 0.0;
    for (int i = from; i <= to; ++i) {
        const double da = a[i] - meanA;
        const double db = b[i] - meanB;
        covariance += da * db;
        varianceA += da * da;
        varianceB += db * db;
        squaresA += a[i] * a[i];
        squaresB += b[i] * b[i];
    }
    if (!(varianceA > kFlatTolerance * squaresA) || !(varianceB > kFlatTolerance * squaresB)) return kNaN;
    return covariance / std::sqrt(varianceA * varianceB);
}

// Pearson correlation clipped to 0 when it is negative, flat or not finite.
double PositiveCorrelation(const Trace& a, const Trace& b, int from, int to) {
    const double correlation = PearsonCorrelation(a, b, from, to);
    if (!(correlation > 0.0) || !std::isfinite(correlation)) return 0.0;
    return correlation;
}

double CosineSimilarity(const std::vector<double>& a, const std::vector<double>& b) {
    if (a.size() != b.size() || a.empty()) return 0.0;
    double dot = 0.0;
    double normA = 0.0;
    double normB = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        dot += a[i] * b[i];
        normA += a[i] * a[i];
        normB += b[i] * b[i];
    }
    normA = std::sqrt(normA);
    normB = std::sqrt(normB);
    if (normA == 0.0 || normB == 0.0) return 0.0;
    return dot / (normA * normB);
}

double AreaWithin(const Trace& trace, int start, int end) {
    if (start == end) return kNaN;
    const double baseline = trace[start] < trace[end] ? trace[start] : trace[end];
    double area = 0.0;
    for (int i = start; i < end; ++i) area += 0.5 * (trace[i] + trace[i + 1]) - baseline;
    return area < 0.0 ? kNaN : area;
}

double WeightedAgainst(const Trace& trace, const Trace& reference, int start, int end) {
    double sum = 0.0;
    for (int i = start; i <= end; ++i) sum += trace[i] * reference[i] * reference[i];
    return sum;
}

bool IsLocalMaximum(const std::vector<double>& values, int index, int halfWidth) {
    const std::int64_t centre = index;
    std::int64_t lower = centre - static_cast<std::int64_t>(halfWidth);
    std::int64_t upper = centre + static_cast<std::int64_t>(halfWidth);
    if (lower < 0) lower = 0;
    const std::int64_t last = static_cast<std::int64_t>(values.size()) - 1;
    if (upper > last) upper = last;
    const double own = values[static_cast<std::size_t>(centre)];
    for (std::int64_t i = lower; i <= upper; ++i) {
        if (i == centre) continue;
        const double other = values[static_cast<std::size_t>(i)];
        if (other > own) return false;
        if (i < centre && other == own) return false;
    }
    return true;
}

// Positive local maxima, best first, more than halfWidth apart, at most maxCount.
std::vector<int> CandidatesFromScores(const std::vector<double>& scores, int halfWidth, int maxCount) {
    std::vector<int> candidates;
    const int scans = static_cast<int>(scores.size());
    for (int s = 0; s < scans; ++s) {
        if (scores[static_cast<std::size_t>(s)] > 0.0 && IsLocalMaximum(scores, s, halfWidth)) {
            candidates.push_back(s);
        }
    }
    std::stable_sort(candidates.begin(), candidates.end(), [&scores](int lhs, int rhs) {
        const int order = CompareDotNet(scores[static_cast<std::size_t>(rhs)], scores[static_cast<std::size_t>(lhs)]);
        if (order != 0) return order < 0;
        return lhs < rhs;
    });
    std::vector<int> kept;
    for (int candidate : candidates) {
        bool tooClose = false;
        for (int other : kept) {
            const std::int64_t gap = static_cast<std::int64_t>(candidate) - static_cast<std::int64_t>(other);
            if (gap <= halfWidth && gap >= -static_cast<std::int64_t>(halfWidth)) {
                tooClose = true;
                break;
            }
        }
        if (tooClose) continue;
        kept.push_back(candidate);
        if (static_cast<int>(kept.size()) >= maxCount) break;
    }
    return kept;
}

}  // namespace

std::vector<double> FragmentCoElution::Smooth(const Trace& trace) {
    const std::size_t count = trace.size();
    if (count == 0) return Trace();
    if (count == 1) return trace;
    Trace smoothed(count, 0.0);
    smoothed[0] = (0.5 * trace[0] + 0.25 * trace[1]) / 0.75;
    for (std::size_t i = 1; i + 1 < count; ++i) {
        smoothed[i] = 0.25 * trace[i - 1] + 0.5 * trace[i] + 0.25 * trace[i + 1];
    }
    smoothed[count - 1] = (0.5 * trace[count - 1] + 0.25 * trace[count - 2]) / 0.75;
    return smoothed;
}

std::vector<double> FragmentCoElution::SavitzkyGolay9(const Trace& trace) {
    static const double weights[9] = {-21.0, 14.0, 39.0, 54.0, 59.0, 54.0, 39.0, 14.0, -21.0};
    const std::size_t count = trace.size();
    Trace smoothed(trace);
    if (count < 9) return smoothed;
    for (std::size_t i = 4; i + 4 < count; ++i) {
        double sum = 0.0;
        for (int k = -4; k <= 4; ++k) sum += weights[k + 4] * trace[static_cast<std::ptrdiff_t>(i) + k];
        sum /= 231.0;
        smoothed[i] = sum < 0.0 ? 0.0 : sum;
    }
    return smoothed;
}

int FragmentCoElution::BestFragment(const Traces& traces, int from, int to) {
    int best = -1;
    double bestSum = -std::numeric_limits<double>::infinity();
    const int count = static_cast<int>(traces.size());
    for (int f = 0; f < count; ++f) {
        double sum = 0.0;
        for (int g = 0; g < count; ++g) {
            if (g == f) continue;
            sum += PositiveCorrelation(traces[static_cast<std::size_t>(f)], traces[static_cast<std::size_t>(g)], from, to);
        }
        if (sum > bestSum) {
            bestSum = sum;
            best = f;
        }
    }
    return best;
}

std::vector<double> FragmentCoElution::CorrelationsTo(const Traces& traces, const Trace& reference, int from, int to) {
    const std::size_t scans = ScanCount(traces);
    if (reference.size() != scans) Refuse("the reference does not cover the same scans as the traces");
    CheckScanRange(scans, from, to);
    std::vector<double> correlations;
    correlations.reserve(traces.size());
    for (const Trace& trace : traces) correlations.push_back(PositiveCorrelation(trace, reference, from, to));
    return correlations;
}

double FragmentCoElution::Score(const Traces& traces, int from, int to) {
    const std::size_t scans = ScanCount(traces);
    CheckScanRange(scans, from, to);
    const int points = to - from + 1;
    if (traces.size() < 2 || points < 3) return 0.0;
    const std::size_t count = traces.size();
    std::vector<double> runningSum(static_cast<std::size_t>(points), 0.0);
    std::vector<Trace> scaled(count, Trace(static_cast<std::size_t>(points), 0.0));
    for (std::size_t f = 0; f < count; ++f) {
        double maximum = traces[f][static_cast<std::size_t>(from)];
        for (int i = from + 1; i <= to; ++i) maximum = MaxDotNet(maximum, traces[f][static_cast<std::size_t>(i)]);
        for (int i = from; i <= to; ++i) {
            const double value = traces[f][static_cast<std::size_t>(i)] / maximum;
            scaled[f][static_cast<std::size_t>(i - from)] = value;
            runningSum[static_cast<std::size_t>(i - from)] += value;
        }
    }
    double total = 0.0;
    Trace others(static_cast<std::size_t>(points), 0.0);
    for (std::size_t f = 0; f < count; ++f) {
        for (int i = 0; i < points; ++i) {
            others[static_cast<std::size_t>(i)] =
                runningSum[static_cast<std::size_t>(i)] - scaled[f][static_cast<std::size_t>(i)];
        }
        total += PositiveCorrelation(scaled[f], others, 0, points - 1);
    }
    return total / static_cast<double>(count);
}

int FragmentCoElution::FindApex(const Traces& traces, const std::vector<double>& libraryIntensities, int halfWidth) {
    const std::vector<double> scores = ApexScores(traces, libraryIntensities, halfWidth);
    int apex = -1;
    double best = 0.0;
    for (std::size_t s = 0; s < scores.size(); ++s) {
        if (scores[s] > best) {
            best = scores[s];
            apex = static_cast<int>(s);
        }
    }
    return apex;
}

std::vector<int> FragmentCoElution::FindApexes(const Traces& traces, const std::vector<double>& libraryIntensities,
                                               int halfWidth, int maxCount) {
    const std::size_t scans = ScanCount(traces);
    (void)scans;
    if (libraryIntensities.size() != traces.size()) Refuse("one expected intensity per fragment is required");
    if (halfWidth < 0) Refuse("the half-width must not be negative");
    if (maxCount < 1) Refuse("at least one candidate apex is required");
    const std::vector<double> scores = ApexScores(traces, libraryIntensities, halfWidth);
    return CandidatesFromScores(scores, halfWidth, maxCount);
}

std::vector<int> FragmentCoElution::FindApexes(const std::vector<double>& apexScores, int halfWidth, int maxCount) {
    if (halfWidth < 0) Refuse("the half-width must not be negative");
    if (maxCount < 1) Refuse("at least one candidate apex is required");
    return CandidatesFromScores(apexScores, halfWidth, maxCount);
}

std::vector<double> FragmentCoElution::ApexScores(const Traces& traces, const std::vector<double>& libraryIntensities,
                                                  int halfWidth) {
    const std::size_t scans = ScanCount(traces);
    if (libraryIntensities.size() != traces.size()) Refuse("one expected intensity per fragment is required");
    if (halfWidth < 0) Refuse("the half-width must not be negative");
    std::vector<double> scores(scans, 0.0);
    std::vector<double> observed(traces.size(), 0.0);
    for (std::size_t s = 0; s < scans; ++s) {
        double signal = 0.0;
        for (std::size_t f = 0; f < traces.size(); ++f) {
            observed[f] = traces[f][s];
            signal += observed[f];
        }
        if (signal <= 0.0) continue;
        const double cosine = CosineSimilarity(observed, libraryIntensities);
        const std::int64_t rawLower = static_cast<std::int64_t>(s) - static_cast<std::int64_t>(halfWidth);
        const std::int64_t rawUpper = static_cast<std::int64_t>(s) + static_cast<std::int64_t>(halfWidth);
        const std::int64_t last = static_cast<std::int64_t>(scans) - 1;
        const int lower = rawLower < 0 ? 0 : static_cast<int>(rawLower);
        const int upper = rawUpper > last ? static_cast<int>(last) : static_cast<int>(rawUpper);
        const double coelution = Score(traces, lower, upper);
        scores[s] = cosine * coelution * std::log(1.0 + signal);
    }
    return scores;
}

std::pair<int, int> FragmentCoElution::PeakBounds(const Trace& trace, int apex) {
    const int scans = static_cast<int>(trace.size());
    if (apex < 0 || apex >= scans) Refuse("the apex is not a scan of the trace");
    int start = 0;
    int end = scans - 1;

    // Toward the start of the trace.
    bool foundStart = false;
    int valley = apex;
    for (int i = apex - 1; i >= 0 && !foundStart; --i) {
        if (trace[static_cast<std::size_t>(i)] < trace[static_cast<std::size_t>(valley)]) valley = i;
        const double discrimination =
            (trace[static_cast<std::size_t>(i)] - trace[static_cast<std::size_t>(valley)]) /
            trace[static_cast<std::size_t>(i)];
        if (discrimination > kDefaultCutThreshold) {
            const int beyond = valley - 1;
            if (beyond < 0) {
                foundStart = true;
            } else {
                const double beyondDiscrimination =
                    (trace[static_cast<std::size_t>(i)] - trace[static_cast<std::size_t>(beyond)]) /
                    trace[static_cast<std::size_t>(i)];
                if (beyondDiscrimination > kDefaultCutThreshold) foundStart = true;
            }
            if (foundStart) start = valley + 1;
        }
    }

    // Toward the end of the trace.
    bool foundEnd = false;
    valley = apex;
    for (int i = apex + 1; i < scans && !foundEnd; ++i) {
        if (trace[static_cast<std::size_t>(i)] < trace[static_cast<std::size_t>(valley)]) valley = i;
        const double discrimination =
            (trace[static_cast<std::size_t>(i)] - trace[static_cast<std::size_t>(valley)]) /
            trace[static_cast<std::size_t>(i)];
        if (discrimination > kDefaultCutThreshold) {
            const int beyond = valley + 1;
            if (beyond >= scans) {
                foundEnd = true;
            } else {
                const double beyondDiscrimination =
                    (trace[static_cast<std::size_t>(i)] - trace[static_cast<std::size_t>(beyond)]) /
                    trace[static_cast<std::size_t>(i)];
                if (beyondDiscrimination > kDefaultCutThreshold) foundEnd = true;
            }
            if (foundEnd) end = valley - 1;
        }
    }

    return std::make_pair(start, end);
}

std::vector<int> FragmentCoElution::TopIndices(const std::vector<double>& values, int count) {
    if (count < 0) Refuse("the count of fragments must not be negative");
    std::vector<int> indices(values.size());
    std::iota(indices.begin(), indices.end(), 0);
    std::stable_sort(indices.begin(), indices.end(), [&values](int lhs, int rhs) {
        const int order = CompareDotNet(values[static_cast<std::size_t>(rhs)], values[static_cast<std::size_t>(lhs)]);
        if (order != 0) return order < 0;
        return lhs < rhs;
    });
    if (static_cast<std::size_t>(count) < indices.size()) indices.resize(static_cast<std::size_t>(count));
    std::sort(indices.begin(), indices.end());
    return indices;
}

double FragmentQuantity::Area(const Trace& trace, int start, int end) {
    CheckScanRange(trace.size(), start, end);
    return AreaWithin(trace, start, end);
}

std::vector<double> FragmentQuantity::InterferenceCorrectedAreas(const Traces& traces, int start, int end,
                                                                 int apexHalfWidth) {
    const std::size_t scans = ScanCount(traces);
    if (apexHalfWidth < 0) Refuse("the half-width must not be negative");
    CheckScanRange(scans, start, end);

    std::vector<double> areas(traces.size(), kNaN);
    if (start == end) return areas;

    const int bestFragment = FragmentCoElution::BestFragment(traces, start, end);
    if (bestFragment < 0) return areas;
    const Trace& bestTrace = traces[static_cast<std::size_t>(bestFragment)];
    const Trace reference = FragmentCoElution::Smooth(bestTrace);
    const double bestWeight = WeightedAgainst(bestTrace, reference, start, end);
    if (bestWeight <= 0.0) {
        for (std::size_t f = 0; f < traces.size(); ++f) {
            areas[f] = AreaWithin(traces[f], start, end);
        }
        return areas;
    }

    const std::vector<double> correlations = FragmentCoElution::CorrelationsTo(traces, reference, start, end);

    int apex = start;
    for (int s = start + 1; s <= end; ++s) {
        if (bestTrace[static_cast<std::size_t>(s)] > bestTrace[static_cast<std::size_t>(apex)]) apex = s;
    }

    const std::int64_t rawLower = static_cast<std::int64_t>(apex) - static_cast<std::int64_t>(apexHalfWidth);
    const std::int64_t rawUpper = static_cast<std::int64_t>(apex) + static_cast<std::int64_t>(apexHalfWidth);
    const int lower = rawLower < start ? start : static_cast<int>(rawLower);
    const int upper = rawUpper > end ? end : static_cast<int>(rawUpper);

    Trace clipped(scans, 0.0);
    for (std::size_t f = 0; f < traces.size(); ++f) {
        const Trace& trace = traces[f];
        double ratio = WeightedAgainst(trace, reference, start, end) / bestWeight;
        if (correlations[f] < kInterferenceCorrelation) {
            for (int s = lower; s <= upper; ++s) {
                if (reference[static_cast<std::size_t>(s)] > 0.0) {
                    ratio = MinDotNet(ratio, trace[static_cast<std::size_t>(s)] /
                                                 bestTrace[static_cast<std::size_t>(s)]);
                }
            }
        }
        for (std::size_t s = 0; s < scans; ++s) {
            clipped[s] = MinDotNet(trace[s], kInterferenceMargin * ratio * reference[s]);
        }
        areas[f] = AreaWithin(clipped, start, end);
    }
    return areas;
}

std::vector<int> FragmentQuantity::SelectAcrossRuns(const std::vector<std::vector<float>>& correlationsByRun,
                                                    int count) {
    if (correlationsByRun.empty()) Refuse("at least one run is required");
    const std::size_t fragments = correlationsByRun.front().size();
    for (const std::vector<float>& run : correlationsByRun) {
        if (run.size() != fragments) Refuse("every run must name the same fragments");
    }
    if (count < 0) Refuse("the count of fragments must not be negative");
    std::vector<double> sums(fragments, 0.0);
    for (const std::vector<float>& run : correlationsByRun) {
        for (std::size_t f = 0; f < fragments; ++f) {
            const float correlation = run[f];
            if (std::isnan(correlation)) continue;
            sums[f] += static_cast<double>(correlation);
        }
    }
    return FragmentCoElution::TopIndices(sums, count);
}

PrecursorQuantity FragmentQuantity::Quantify(const std::vector<float>& areas, const std::vector<int>& selected,
                                             double floor) {
    CheckFloor(floor);
    double sum = 0.0;
    int measured = 0;
    bool aboveFloor = false;
    for (int index : selected) {
        if (index < 0 || static_cast<std::size_t>(index) >= areas.size()) {
            Refuse("a chosen fragment has no area");
        }
        const double area = static_cast<double>(areas[static_cast<std::size_t>(index)]);
        if (std::isnan(area)) continue;
        if (area < 0.0) Refuse("the area is negative");
        ++measured;
        sum += area;
        if (area > floor) aboveFloor = true;
    }
    if (measured < kMinimumFragments) return PrecursorQuantity{kNaN, "NotLooked", floor};
    if (aboveFloor) return PrecursorQuantity{sum, "Value", floor};
    return PrecursorQuantity{kNaN, "BelowFloor", floor};
}

PrecursorQuantity FragmentQuantity::Quantify(double area, double floor) {
    CheckFloor(floor);
    if (std::isnan(area)) return PrecursorQuantity{kNaN, "NotLooked", floor};
    if (area < 0.0) Refuse("the area is negative");
    if (area > floor) return PrecursorQuantity{area, "Value", floor};
    return PrecursorQuantity{kNaN, "BelowFloor", floor};
}

}  // namespace MassSpectrometry
