#include "rebuilt.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <unordered_set>
#include <vector>

namespace MassSpectrometry {

namespace {

constexpr double kFlatFraction = 1e-20;
constexpr double kInterferenceCorrelation = 0.8;
constexpr double kInterferenceMargin = 1.5;
constexpr double kDefaultCutThreshold = 0.6;

inline double NotANumber() { return std::numeric_limits<double>::quiet_NaN(); }

// C# Math.Min semantics: NaN propagates.
inline double CsMin(double a, double b) {
    if (std::isnan(a) || std::isnan(b)) return NotANumber();
    return (a < b) ? a : b;
}

inline long long AbsLL(long long value) { return value < 0 ? -value : value; }

// ---------------------------------------------------------------------------
// Shared validation helpers
// ---------------------------------------------------------------------------

int ValidateTraces(const Traces& traces) {
    if (traces.empty()) return 0;
    const std::size_t length = traces.front().size();
    for (const Trace& trace : traces) {
        if (trace.size() != length) {
            throw std::invalid_argument("Every fragment trace must cover the same scans.");
        }
    }
    return static_cast<int>(length);
}

void CheckRange(int from, int to, int length) {
    if (from < 0 || to >= length || from > to) {
        throw std::out_of_range("The scan range is not within the traces.");
    }
}

void CheckFloor(double floor) {
    if (!std::isfinite(floor) || floor < 0.0) {
        throw std::out_of_range("The floor must be a finite area of at least 0.");
    }
}

void CheckArea(double area) {
    if (area < 0.0) {
        throw std::out_of_range("An area is never negative.");
    }
}

// ---------------------------------------------------------------------------
// Numeric kernels
// ---------------------------------------------------------------------------

// Pearson correlation over `points` aligned values. Returns NaN when either
// side is flat (spread not more than 1e-20 of its sum of squares).
double PearsonOf(const double* a, const double* b, int points) {
    double sumA = 0.0, sumB = 0.0;
    double sumAA = 0.0, sumBB = 0.0, sumAB = 0.0;
    for (int i = 0; i < points; ++i) {
        const double va = a[i];
        const double vb = b[i];
        sumA += va;
        sumB += vb;
        sumAA += va * va;
        sumBB += vb * vb;
        sumAB += va * vb;
    }
    const double n = static_cast<double>(points);
    const double meanA = sumA / n;
    const double meanB = sumB / n;
    const double varA = sumAA / n - meanA * meanA;
    const double varB = sumBB / n - meanB * meanB;
    if (!(varA > kFlatFraction * sumAA) || !(varB > kFlatFraction * sumBB)) return NotANumber();
    const double cov = sumAB / n - meanA * meanB;
    const double denom = std::sqrt(varA * varB);
    if (!(denom > 0.0)) return NotANumber();
    return cov / denom;
}

// Pearson correlation clipped to 0 when not strictly positive (or undefined).
double ClippedPearson(const Trace& a, const Trace& b, int from, int to) {
    const int points = to - from + 1;
    if (points < 2) return 0.0;
    const double r = PearsonOf(a.data() + from, b.data() + from, points);
    return (std::isfinite(r) && r > 0.0) ? r : 0.0;
}

double CosineOfAlignedVectors(const double* a, const double* b, int n) {
    if (n <= 0) return 0.0;
    double dot = 0.0, normA = 0.0, normB = 0.0;
    for (int i = 0; i < n; ++i) {
        dot += a[i] * b[i];
        normA += a[i] * a[i];
        normB += b[i] * b[i];
    }
    if (!(normA > 0.0) || !(normB > 0.0)) return 0.0;
    return dot / (std::sqrt(normA) * std::sqrt(normB));
}

// Group co-elution score over an already validated range.
double CoElutionScore(const Traces& traces, int from, int to) {
    const int points = to - from + 1;
    const std::size_t count = traces.size();
    if (count < 2 || points < 3) return 0.0;

    std::vector<double> total(static_cast<std::size_t>(points), 0.0);
    std::vector<double> scaled(count * static_cast<std::size_t>(points), 0.0);

    for (std::size_t f = 0; f < count; ++f) {
        const Trace& trace = traces[f];
        double maximum = 0.0;
        for (int s = from; s <= to; ++s) {
            if (trace[static_cast<std::size_t>(s)] > maximum) maximum = trace[static_cast<std::size_t>(s)];
        }
        if (maximum <= 0.0) continue;  // no signal in the range
        for (int s = 0; s < points; ++s) {
            const double value = trace[static_cast<std::size_t>(from + s)] / maximum;
            scaled[f * static_cast<std::size_t>(points) + static_cast<std::size_t>(s)] = value;
            total[static_cast<std::size_t>(s)] += value;
        }
    }

    std::vector<double> others(static_cast<std::size_t>(points), 0.0);
    double sum = 0.0;
    for (std::size_t f = 0; f < count; ++f) {
        for (int s = 0; s < points; ++s) {
            others[static_cast<std::size_t>(s)] =
                total[static_cast<std::size_t>(s)] -
                scaled[f * static_cast<std::size_t>(points) + static_cast<std::size_t>(s)];
        }
        const double r = PearsonOf(&scaled[f * static_cast<std::size_t>(points)], others.data(), points);
        if (std::isfinite(r) && r > 0.0) sum += r;
    }
    return sum / static_cast<double>(count);
}

// Apex score of every scan; assumes the inputs have already been validated.
std::vector<double> ApexScoresImpl(const Traces& traces,
                                   const std::vector<double>& libraryIntensities,
                                   int halfWidth,
                                   int length) {
    std::vector<double> values(static_cast<std::size_t>(length > 0 ? length : 0), 0.0);
    if (traces.empty() || length <= 0) return values;

    std::vector<double> observed(traces.size(), 0.0);
    for (int s = 0; s < length; ++s) {
        double signal = 0.0;
        for (std::size_t f = 0; f < traces.size(); ++f) {
            observed[f] = traces[f][static_cast<std::size_t>(s)];
            signal += observed[f];
        }
        if (signal <= 0.0) continue;  // no signal: score stays 0

        const long long from = std::max<long long>(0, static_cast<long long>(s) - halfWidth);
        const long long to = std::min<long long>(static_cast<long long>(length) - 1,
                                                 static_cast<long long>(s) + halfWidth);
        const double cosine = CosineOfAlignedVectors(observed.data(), libraryIntensities.data(),
                                                     static_cast<int>(traces.size()));
        const double coelution = CoElutionScore(traces, static_cast<int>(from), static_cast<int>(to));
        values[static_cast<std::size_t>(s)] = cosine * coelution * std::log(1.0 + signal);
    }
    return values;
}

bool IsLocalMaximum(const std::vector<double>& values, int s, int halfWidth) {
    const int n = static_cast<int>(values.size());
    const long long lo = std::max<long long>(0, static_cast<long long>(s) - halfWidth);
    const long long hi = std::min<long long>(static_cast<long long>(n) - 1,
                                             static_cast<long long>(s) + halfWidth);
    for (long long t = lo; t <= hi; ++t) {
        if (values[static_cast<std::size_t>(t)] > values[static_cast<std::size_t>(s)]) return false;
        if (t < s && values[static_cast<std::size_t>(t)] == values[static_cast<std::size_t>(s)]) return false;
    }
    return true;
}

// Walks each side of the apex keeping the weakest point seen as the valley and
// records the valley that bounds the peak (at most one per side). The values
// returned are indices into the supplied arrays.
std::vector<int> FindValleyIndices(const std::vector<double>& intensity,
                                   const std::vector<int>& scans,
                                   int apex,
                                   double threshold) {
    std::vector<int> boundaries;
    const int n = static_cast<int>(intensity.size());
    const std::unordered_set<int> present(scans.begin(), scans.end());

    for (int direction : {-1, 1}) {
        int valley = apex;
        int i = apex + direction;
        while (i >= 0 && i < n) {
            if (intensity[static_cast<std::size_t>(i)] < intensity[static_cast<std::size_t>(valley)]) {
                valley = i;
            }
            double discrimination = (intensity[static_cast<std::size_t>(i)] -
                                     intensity[static_cast<std::size_t>(valley)]) /
                                    intensity[static_cast<std::size_t>(i)];
            const int second = valley + direction;
            if (discrimination > threshold && second >= 0 && second < n) {
                discrimination = (intensity[static_cast<std::size_t>(i)] -
                                  intensity[static_cast<std::size_t>(second)]) /
                                 intensity[static_cast<std::size_t>(i)];
                const int scanBeyond = scans[static_cast<std::size_t>(valley)] + direction;
                if (discrimination > threshold || present.find(scanBeyond) == present.end()) {
                    boundaries.push_back(valley);
                    break;
                }
            }
            i += direction;
        }
    }
    return boundaries;
}

double AreaWithin(const Trace& trace, int start, int end) {
    if (start == end) return NotANumber();
    const double baseline = std::min(trace[static_cast<std::size_t>(start)],
                                     trace[static_cast<std::size_t>(end)]);
    double area = 0.0;
    for (int s = start; s < end; ++s) {
        area += 0.5 * (trace[static_cast<std::size_t>(s)] + trace[static_cast<std::size_t>(s + 1)]) - baseline;
    }
    return area < 0.0 ? NotANumber() : area;
}

double Weighted(const Trace& trace, const Trace& reference, int start, int end) {
    double sum = 0.0;
    for (int s = start; s <= end; ++s) {
        const double r = reference[static_cast<std::size_t>(s)];
        sum += trace[static_cast<std::size_t>(s)] * r * r;
    }
    return sum;
}

}  // namespace

// ---------------------------------------------------------------------------
// FragmentCoElution
// ---------------------------------------------------------------------------

std::vector<double> FragmentCoElution::Smooth(const Trace& trace) {
    const std::size_t n = trace.size();
    std::vector<double> result(n, 0.0);
    if (n == 0) return result;
    if (n == 1) {
        result[0] = trace[0];
        return result;
    }
    result[0] = (0.5 * trace[0] + 0.25 * trace[1]) / 0.75;
    for (std::size_t i = 1; i + 1 < n; ++i) {
        result[i] = 0.25 * trace[i - 1] + 0.5 * trace[i] + 0.25 * trace[i + 1];
    }
    result[n - 1] = (0.5 * trace[n - 1] + 0.25 * trace[n - 2]) / 0.75;
    return result;
}

std::vector<double> FragmentCoElution::SavitzkyGolay9(const Trace& trace) {
    static const double weights[9] = {-21, 14, 39, 54, 59, 54, 39, 14, -21};
    std::vector<double> result = trace;
    const std::size_t n = trace.size();
    for (std::size_t i = 4; i + 4 < n; ++i) {
        double sum = 0.0;
        for (std::size_t j = 0; j < 9; ++j) {
            sum += weights[j] * trace[i - 4 + j];
        }
        double value = sum / 231.0;
        if (value < 0.0) value = 0.0;
        result[i] = value;
    }
    return result;
}

int FragmentCoElution::BestFragment(const Traces& traces, int from, int to) {
    const int length = ValidateTraces(traces);
    CheckRange(from, to, length);

    int best = traces.empty() ? -1 : 0;
    double bestScore = 0.0;
    bool first = true;
    for (std::size_t f = 0; f < traces.size(); ++f) {
        double sum = 0.0;
        for (std::size_t g = 0; g < traces.size(); ++g) {
            if (g == f) continue;
            sum += ClippedPearson(traces[f], traces[g], from, to);
        }
        if (first || sum > bestScore) {
            first = false;
            bestScore = sum;
            best = static_cast<int>(f);
        }
    }
    return best;
}

std::vector<double> FragmentCoElution::CorrelationsTo(const Traces& traces,
                                                      const Trace& reference,
                                                      int from,
                                                      int to) {
    const int length = ValidateTraces(traces);
    if (!traces.empty() && static_cast<int>(reference.size()) != length) {
        throw std::invalid_argument("The reference does not cover the same scans as the traces.");
    }
    CheckRange(from, to, static_cast<int>(reference.size()));

    std::vector<double> correlations;
    correlations.reserve(traces.size());
    for (const Trace& trace : traces) {
        correlations.push_back(ClippedPearson(trace, reference, from, to));
    }
    return correlations;
}

double FragmentCoElution::Score(const Traces& traces, int from, int to) {
    const int length = ValidateTraces(traces);
    CheckRange(from, to, length);
    return CoElutionScore(traces, from, to);
}

int FragmentCoElution::FindApex(const Traces& traces,
                                const std::vector<double>& libraryIntensities,
                                int halfWidth) {
    const int length = ValidateTraces(traces);
    if (libraryIntensities.size() != traces.size()) {
        throw std::invalid_argument("One expected intensity is required per fragment trace.");
    }
    if (halfWidth < 0) {
        throw std::out_of_range("The half-width must not be negative.");
    }

    const std::vector<double> values = ApexScoresImpl(traces, libraryIntensities, halfWidth, length);
    int apex = -1;
    double best = 0.0;
    for (int s = 0; s < length; ++s) {
        if (values[static_cast<std::size_t>(s)] > best) {
            best = values[static_cast<std::size_t>(s)];
            apex = s;
        }
    }
    return apex;
}

std::vector<int> FragmentCoElution::FindApexes(const Traces& traces,
                                               const std::vector<double>& libraryIntensities,
                                               int halfWidth,
                                               int maxCount) {
    const int length = ValidateTraces(traces);
    if (libraryIntensities.size() != traces.size()) {
        throw std::invalid_argument("One expected intensity is required per fragment trace.");
    }
    if (halfWidth < 0) {
        throw std::out_of_range("The half-width must not be negative.");
    }
    if (maxCount < 1) {
        throw std::out_of_range("At least one candidate apex is required.");
    }

    const std::vector<double> values = ApexScoresImpl(traces, libraryIntensities, halfWidth, length);
    return FindApexes(values, halfWidth, maxCount);
}

std::vector<int> FragmentCoElution::FindApexes(const std::vector<double>& apexScores,
                                               int halfWidth,
                                               int maxCount) {
    if (halfWidth < 0) {
        throw std::out_of_range("The half-width must not be negative.");
    }
    if (maxCount < 1) {
        throw std::out_of_range("At least one candidate apex is required.");
    }

    const int n = static_cast<int>(apexScores.size());
    std::vector<int> candidates;
    for (int s = 0; s < n; ++s) {
        const double value = apexScores[static_cast<std::size_t>(s)];
        if (!(value > 0.0)) continue;
        if (IsLocalMaximum(apexScores, s, halfWidth)) candidates.push_back(s);
    }

    std::sort(candidates.begin(), candidates.end(), [&apexScores](int a, int b) {
        const double va = apexScores[static_cast<std::size_t>(a)];
        const double vb = apexScores[static_cast<std::size_t>(b)];
        if (va != vb) return va > vb;
        return a < b;
    });

    std::vector<int> chosen;
    for (int s : candidates) {
        bool farEnough = true;
        for (int c : chosen) {
            if (AbsLL(static_cast<long long>(c) - static_cast<long long>(s)) <= halfWidth) {
                farEnough = false;
                break;
            }
        }
        if (farEnough) chosen.push_back(s);
        if (static_cast<int>(chosen.size()) == maxCount) break;
    }
    return chosen;
}

std::vector<double> FragmentCoElution::ApexScores(const Traces& traces,
                                                  const std::vector<double>& libraryIntensities,
                                                  int halfWidth) {
    const int length = ValidateTraces(traces);
    if (libraryIntensities.size() != traces.size()) {
        throw std::invalid_argument("One expected intensity is required per fragment trace.");
    }
    if (halfWidth < 0) {
        throw std::out_of_range("The half-width must not be negative.");
    }
    return ApexScoresImpl(traces, libraryIntensities, halfWidth, length);
}

std::pair<int, int> FragmentCoElution::PeakBounds(const Trace& trace, int apex) {
    const int n = static_cast<int>(trace.size());
    if (apex < 0 || apex >= n) {
        throw std::out_of_range("The apex is not a scan of the trace.");
    }

    std::vector<double> intensity(trace.begin(), trace.end());
    std::vector<int> scans(static_cast<std::size_t>(n), 0);
    for (int s = 0; s < n; ++s) scans[static_cast<std::size_t>(s)] = s;

    const std::vector<int> valleys = FindValleyIndices(intensity, scans, apex, kDefaultCutThreshold);

    int start = 0;
    int end = n - 1;
    for (int valley : valleys) {
        if (valley < apex) {
            start = std::max(start, valley + 1);
        } else if (valley > apex) {
            end = std::min(end, valley - 1);
        }
    }
    return std::make_pair(start, end);
}

std::vector<int> FragmentCoElution::TopIndices(const std::vector<double>& values, int count) {
    if (count < 0) {
        throw std::out_of_range("The count of fragments to keep must not be negative.");
    }
    const int n = static_cast<int>(values.size());
    std::vector<int> order(static_cast<std::size_t>(n), 0);
    std::iota(order.begin(), order.end(), 0);

    std::sort(order.begin(), order.end(), [&values](int a, int b) {
        const double va = values[static_cast<std::size_t>(a)];
        const double vb = values[static_cast<std::size_t>(b)];
        const bool na = std::isnan(va);
        const bool nb = std::isnan(vb);
        if (na != nb) return nb;              // NaN ranks lowest
        if (!na && va != vb) return va > vb;  // largest first
        return a < b;                         // ties to the lower index
    });

    const int keep = std::min(count, n);
    std::vector<int> chosen(order.begin(), order.begin() + keep);
    std::sort(chosen.begin(), chosen.end());
    return chosen;
}

// ---------------------------------------------------------------------------
// FragmentQuantity
// ---------------------------------------------------------------------------

double FragmentQuantity::Area(const Trace& trace, int start, int end) {
    const int n = static_cast<int>(trace.size());
    if (start < 0 || end >= n || start > end) {
        throw std::out_of_range("The scan range is not within the trace.");
    }
    return AreaWithin(trace, start, end);
}

std::vector<double> FragmentQuantity::InterferenceCorrectedAreas(const Traces& traces,
                                                                 int start,
                                                                 int end,
                                                                 int apexHalfWidth) {
    if (traces.empty()) {
        throw std::invalid_argument("There are no fragment traces.");
    }
    const int length = ValidateTraces(traces);
    if (apexHalfWidth < 0) {
        throw std::out_of_range("The half-width must not be negative.");
    }
    if (start < 0 || end >= length || start > end) {
        throw std::out_of_range("The scan range is not within the traces.");
    }

    const std::size_t count = traces.size();
    std::vector<double> areas(count, NotANumber());
    if (start == end) return areas;  // one scan has no width

    const int best = FragmentCoElution::BestFragment(traces, start, end);
    const std::vector<double> reference = FragmentCoElution::Smooth(traces[static_cast<std::size_t>(best)]);
    const double bestWeight = Weighted(traces[static_cast<std::size_t>(best)], reference, start, end);

    if (bestWeight <= 0.0) {
        for (std::size_t f = 0; f < count; ++f) {
            areas[f] = AreaWithin(traces[f], start, end);
        }
        return areas;
    }

    const std::vector<double> correlations =
        FragmentCoElution::CorrelationsTo(traces, reference, start, end);

    const Trace& bestTrace = traces[static_cast<std::size_t>(best)];
    int apex = start;
    double apexIntensity = bestTrace[static_cast<std::size_t>(start)];
    for (int s = start + 1; s <= end; ++s) {
        if (bestTrace[static_cast<std::size_t>(s)] > apexIntensity) {
            apexIntensity = bestTrace[static_cast<std::size_t>(s)];
            apex = s;
        }
    }

    std::vector<double> clipped(static_cast<std::size_t>(length), 0.0);
    for (std::size_t f = 0; f < count; ++f) {
        const Trace& trace = traces[f];
        double ratio = Weighted(trace, reference, start, end) / bestWeight;
        if (correlations[f] < kInterferenceCorrelation) {
            const long long lo = std::max<long long>(start, static_cast<long long>(apex) - apexHalfWidth);
            const long long hi = std::min<long long>(end, static_cast<long long>(apex) + apexHalfWidth);
            for (long long s = lo; s <= hi; ++s) {
                if (reference[static_cast<std::size_t>(s)] > 0.0) {
                    ratio = CsMin(ratio, trace[static_cast<std::size_t>(s)] /
                                             bestTrace[static_cast<std::size_t>(s)]);
                }
            }
        }
        for (int s = 0; s < length; ++s) {
            clipped[static_cast<std::size_t>(s)] =
                CsMin(trace[static_cast<std::size_t>(s)],
                      kInterferenceMargin * ratio * reference[static_cast<std::size_t>(s)]);
        }
        areas[f] = AreaWithin(clipped, start, end);
    }
    return areas;
}

std::vector<int> FragmentQuantity::SelectAcrossRuns(
    const std::vector<std::vector<float>>& correlationsByRun, int count) {
    if (correlationsByRun.empty()) {
        throw std::invalid_argument("There is no run to choose fragments from.");
    }
    const std::size_t fragmentCount = correlationsByRun.front().size();
    for (const std::vector<float>& run : correlationsByRun) {
        if (run.size() != fragmentCount) {
            throw std::invalid_argument("Every run must name the same fragments.");
        }
    }

    std::vector<double> sums(fragmentCount, 0.0);
    for (const std::vector<float>& run : correlationsByRun) {
        for (std::size_t f = 0; f < fragmentCount; ++f) {
            const float value = run[f];
            if (!std::isnan(value)) sums[f] += static_cast<double>(value);
        }
    }
    return FragmentCoElution::TopIndices(sums, count);
}

PrecursorQuantity FragmentQuantity::Quantify(const std::vector<float>& areas,
                                             const std::vector<int>& selected,
                                             double floor) {
    CheckFloor(floor);

    int measured = 0;
    double sum = 0.0;
    bool aboveFloor = false;
    for (int index : selected) {
        if (index < 0 || index >= static_cast<int>(areas.size())) {
            throw std::out_of_range("A chosen fragment has no area.");
        }
        const float area = areas[static_cast<std::size_t>(index)];
        if (std::isnan(area)) continue;  // no measured area
        CheckArea(static_cast<double>(area));
        ++measured;
        sum += static_cast<double>(area);
        if (static_cast<double>(area) > floor) aboveFloor = true;
    }

    PrecursorQuantity quantity;
    quantity.Floor = floor;
    if (measured < 3) {
        quantity.Value = NotANumber();
        quantity.Kind = "NotLooked";
    } else if (aboveFloor) {
        quantity.Value = sum;
        quantity.Kind = "Value";
    } else {
        quantity.Value = NotANumber();
        quantity.Kind = "BelowFloor";
    }
    return quantity;
}

PrecursorQuantity FragmentQuantity::Quantify(double area, double floor) {
    CheckFloor(floor);

    PrecursorQuantity quantity;
    quantity.Floor = floor;
    if (std::isnan(area)) {
        quantity.Value = NotANumber();
        quantity.Kind = "NotLooked";
        return quantity;
    }
    CheckArea(area);
    if (area > floor) {
        quantity.Value = area;
        quantity.Kind = "Value";
    } else {
        quantity.Value = NotANumber();
        quantity.Kind = "BelowFloor";
    }
    return quantity;
}

}  // namespace MassSpectrometry
