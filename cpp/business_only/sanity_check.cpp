#include "rebuilt.hpp"

#include <cmath>
#include <cstdio>
#include <functional>
#include <limits>
#include <vector>

using namespace MassSpectrometry;

namespace {

int g_failures = 0;

void Check(bool condition, const char* what) {
    if (!condition) {
        std::printf("FAIL: %s\n", what);
        ++g_failures;
    }
}

void CheckNear(double got, double want, const char* what, double tolerance = 1e-9) {
    const bool ok = (std::isnan(got) && std::isnan(want)) ||
                    std::fabs(got - want) <= tolerance * (1.0 + std::fabs(want));
    if (!ok) {
        std::printf("FAIL: %s (got %.17g, want %.17g)\n", what, got, want);
        ++g_failures;
    }
}

void CheckInt(int got, int want, const char* what) {
    if (got != want) {
        std::printf("FAIL: %s (got %d, want %d)\n", what, got, want);
        ++g_failures;
    }
}

void CheckIndices(const std::vector<int>& got, const std::vector<int>& want, const char* what) {
    if (got != want) {
        std::printf("FAIL: %s (got", what);
        for (int v : got) std::printf(" %d", v);
        std::printf(", want");
        for (int v : want) std::printf(" %d", v);
        std::printf(")\n");
        ++g_failures;
    }
}

bool Refuses(const std::function<void()>& call) {
    try {
        call();
    } catch (const std::exception&) {
        return true;
    } catch (...) {
        return false;
    }
    return false;
}

void CheckRefuses(const std::function<void()>& call, const char* what) {
    if (!Refuses(call)) {
        std::printf("FAIL: %s did not refuse\n", what);
        ++g_failures;
    }
}

void TestSmooth() {
    const std::vector<double> smoothed = FragmentCoElution::Smooth({1.0, 2.0, 3.0});
    Check(smoothed.size() == 3, "Smooth keeps the length");
    CheckNear(smoothed[0], 4.0 / 3.0, "Smooth first point");
    CheckNear(smoothed[1], 2.0, "Smooth interior point");
    CheckNear(smoothed[2], 8.0 / 3.0, "Smooth last point");

    const std::vector<double> single = FragmentCoElution::Smooth({5.0});
    Check(single.size() == 1 && single[0] == 5.0, "Smooth of one point is that point");

    Check(FragmentCoElution::Smooth({}).empty(), "Smooth of an empty trace is empty");

    const std::vector<double> pair = FragmentCoElution::Smooth({1.0, 2.0});
    Check(pair.size() == 2, "Smooth of two points keeps the length");
    CheckNear(pair[0], (0.5 * 1.0 + 0.25 * 2.0) / 0.75, "Smooth two-point first");
    CheckNear(pair[1], (0.5 * 2.0 + 0.25 * 1.0) / 0.75, "Smooth two-point last");
}

void TestSavitzkyGolay9() {
    const std::vector<double> flat = FragmentCoElution::SavitzkyGolay9(
        {2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0});
    bool allTwo = true;
    for (double v : flat) allTwo = allTwo && std::fabs(v - 2.0) < 1e-12;
    Check(allTwo, "SavitzkyGolay9 keeps a flat trace");

    const std::vector<double> shortTrace = FragmentCoElution::SavitzkyGolay9({1.0, 2.0, 3.0});
    Check(shortTrace == std::vector<double>({1.0, 2.0, 3.0}), "SavitzkyGolay9 of a short trace is unchanged");

    const std::vector<double> clamped = FragmentCoElution::SavitzkyGolay9(
        {10.0, -10.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0});
    Check(clamped[0] == 10.0 && clamped[1] == -10.0, "SavitzkyGolay9 leaves the first four points unchanged");
    CheckNear(clamped[4], 0.0, "SavitzkyGolay9 clamps a negative result to 0");

    // Weights sum to 231, so a constant trace survives the interior filter.
    const std::vector<double> onePeak = FragmentCoElution::SavitzkyGolay9(
        {0.0, 0.0, 0.0, 0.0, 231.0, 0.0, 0.0, 0.0, 0.0});
    CheckNear(onePeak[4], 59.0, "SavitzkyGolay9 centre weight");
}

void TestBestFragment() {
    const Traces traces = {{1.0, 2.0, 3.0}, {1.0, 2.0, 3.5}, {3.0, 2.0, 1.0}};
    CheckInt(FragmentCoElution::BestFragment(traces, 0, 2), 0, "BestFragment tie goes to the lower index");

    const Traces single = {{1.0, 5.0, 2.0}};
    CheckInt(FragmentCoElution::BestFragment(single, 0, 2), 0, "BestFragment of one fragment");

    const Traces unrelated = {{1.0, 5.0, 2.0, 9.0}, {9.0, 2.0, 5.0, 1.0}};
    CheckInt(FragmentCoElution::BestFragment(unrelated, 0, 3), 0, "BestFragment all-negative correlations clip to 0");

    CheckRefuses([] {
        FragmentCoElution::BestFragment({{1.0, 2.0}, {1.0}}, 0, 1);
    }, "BestFragment with a range beyond a trace");
}

void TestCorrelationsTo() {
    const Trace reference = {1.0, 2.0, 3.0};
    const Traces traces = {{1.0, 2.0, 3.0}, {3.0, 2.0, 1.0}, {2.0, 2.0, 2.0}};
    const std::vector<double> correlations = FragmentCoElution::CorrelationsTo(traces, reference, 0, 2);
    Check(correlations.size() == 3, "CorrelationsTo returns one correlation per fragment");
    CheckNear(correlations[0], 1.0, "CorrelationsTo identical trace");
    CheckNear(correlations[1], 0.0, "CorrelationsTo negative correlation clips to 0");
    CheckNear(correlations[2], 0.0, "CorrelationsTo flat trace clips to 0");

    CheckRefuses([&] { FragmentCoElution::CorrelationsTo({{1.0, 2.0}, {1.0, 2.0, 3.0}}, reference, 0, 2); },
                 "CorrelationsTo with unequal trace lengths");
    CheckRefuses([&] { FragmentCoElution::CorrelationsTo(traces, {1.0, 2.0}, 0, 2); },
                 "CorrelationsTo with a short reference");
    CheckRefuses([&] { FragmentCoElution::CorrelationsTo(traces, reference, -1, 2); },
                 "CorrelationsTo with a range before the traces");
    CheckRefuses([&] { FragmentCoElution::CorrelationsTo(traces, reference, 0, 3); },
                 "CorrelationsTo with a range beyond the traces");
    CheckRefuses([&] { FragmentCoElution::CorrelationsTo(traces, reference, 2, 1); },
                 "CorrelationsTo with a reversed range");
    CheckRefuses([&] { FragmentCoElution::CorrelationsTo({}, reference, 0, 2); },
                 "CorrelationsTo with no traces");
}

void TestScore() {
    const Traces identical = {{1.0, 2.0, 3.0, 2.0, 1.0}, {1.0, 2.0, 3.0, 2.0, 1.0}};
    CheckNear(FragmentCoElution::Score(identical, 0, 4), 1.0, "Score of two identical traces");

    const Traces scaled = {{1.0, 2.0, 3.0, 2.0, 1.0}, {2.0, 4.0, 6.0, 4.0, 2.0}, {1.0, 2.0, 3.0, 2.0, 1.0}};
    CheckNear(FragmentCoElution::Score(scaled, 0, 4), 1.0, "Score of three proportional traces");

    const Traces one = {{1.0, 2.0, 3.0}};
    CheckNear(FragmentCoElution::Score(one, 0, 2), 0.0, "Score of one fragment is 0");

    const Traces two = {{1.0, 2.0}, {2.0, 1.0}};
    CheckNear(FragmentCoElution::Score(two, 0, 1), 0.0, "Score of two scans is 0");

    const Traces crossed = {{1.0, 2.0, 3.0, 4.0}, {4.0, 3.0, 2.0, 1.0}};
    CheckNear(FragmentCoElution::Score(crossed, 0, 3), 0.0, "Score of anti-correlated traces is 0");

    CheckRefuses([&] { FragmentCoElution::Score({{1.0, 2.0}, {1.0}}, 0, 1); },
                 "Score with unequal trace lengths");
    CheckRefuses([&] { FragmentCoElution::Score(identical, 0, 5); }, "Score with a range beyond the traces");
}

void TestApexScoring() {
    // Three fragments rising to a common apex at scan 5 in the library's proportions.
    const Traces traces = {
        {0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0},
        {0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0},
        {0.0, 0.0, 0.0, 0.0, 0.0, 0.25, 0.0, 0.0, 0.0},
    };
    const std::vector<double> library = {1.0, 0.5, 0.25};

    const std::vector<double> scores = FragmentCoElution::ApexScores(traces, library, 1);
    Check(scores.size() == 9, "ApexScores returns one score per scan");
    for (int s = 0; s < 9; ++s) {
        if (s == 5) {
            Check(scores[s] > 0.0, "ApexScores scores the apex scan positively");
        } else {
            CheckNear(scores[s], 0.0, "ApexScores leaves a silent scan at 0");
        }
    }
    CheckNear(scores[5], 1.0 * 1.0 * std::log(1.0 + 1.75), "ApexScores apex value");

    CheckInt(FragmentCoElution::FindApex(traces, library, 1), 5, "FindApex finds the apex scan");
    // With a half-width of 0 the co-elution window holds one scan, so it scores 0 and no apex is found.
    CheckInt(FragmentCoElution::FindApex(traces, library, 0), -1,
             "FindApex with a half-width of 0 has no co-elution to score");

    const std::vector<int> candidates = FragmentCoElution::FindApexes(traces, library, 1, 3);
    Check(!candidates.empty() && candidates[0] == 5, "FindApexes puts the best apex first");

    const std::vector<int> moreCandidates = FragmentCoElution::FindApexes(scores, 1, 5);
    Check(!moreCandidates.empty() && moreCandidates[0] == 5, "FindApexes on precomputed scores picks the apex");

    // No signal at all: no apex.
    const Traces silent = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
    CheckInt(FragmentCoElution::FindApex(silent, {1.0, 1.0}, 1), -1, "FindApex returns -1 without signal");
    Check(FragmentCoElution::FindApexes(silent, {1.0, 1.0}, 1, 3).empty(), "FindApexes returns nothing without signal");
    Check(FragmentCoElution::FindApexes(std::vector<double>(4, 0.0), 1, 2).empty(),
          "FindApexes on flat scores returns nothing");

    CheckRefuses([&] { FragmentCoElution::ApexScores(traces, {1.0, 0.5}, 1); },
                 "ApexScores without one expected intensity per fragment");
    CheckRefuses([&] { FragmentCoElution::ApexScores(traces, library, -1); },
                 "ApexScores with a negative half-width");
    CheckRefuses([&] { FragmentCoElution::FindApex(traces, library, -1); },
                 "FindApex with a negative half-width");
    CheckRefuses([&] { FragmentCoElution::FindApexes(traces, library, 1, 0); },
                 "FindApexes with no candidate asked for");
    CheckRefuses([&] { FragmentCoElution::FindApexes(traces, library, -1, 2); },
                 "FindApexes with a negative half-width");
    CheckRefuses([&] { FragmentCoElution::FindApexes(std::vector<double>{1.0, 2.0}, 1, 0); },
                 "FindApexes on scores with no candidate asked for");
    CheckRefuses([&] { FragmentCoElution::FindApexes(std::vector<double>{1.0, 2.0}, -2, 1); },
                 "FindApexes on scores with a negative half-width");
}

void TestPeakBounds() {
    const Trace trace = {0.0, 1.0, 5.0, 10.0, 30.0, 100.0, 30.0, 10.0, 5.0, 1.0, 0.0, 0.0, 60.0, 90.0, 60.0, 0.0};
    const std::pair<int, int> bounds = FragmentCoElution::PeakBounds(trace, 5);
    CheckInt(bounds.first, 0, "PeakBounds starts at the first scan when there is no earlier valley");
    CheckInt(bounds.second, 9, "PeakBounds ends just before the later valley");

    const std::pair<int, int> whole = FragmentCoElution::PeakBounds(trace, 13);
    Check(whole.first >= 0, "PeakBounds start is never negative");
    CheckInt(whole.second, 15, "PeakBounds ends at the last scan when there is no later valley");

    CheckRefuses([&] { FragmentCoElution::PeakBounds(trace, -1); }, "PeakBounds with an apex before the trace");
    CheckRefuses([&] { FragmentCoElution::PeakBounds(trace, 16); }, "PeakBounds with an apex beyond the trace");
    CheckRefuses([&] { FragmentCoElution::PeakBounds({}, 0); }, "PeakBounds of an empty trace");
}

void TestTopIndices() {
    const std::vector<double> values = {1.0, 3.0, 3.0, 2.0};
    CheckIndices(FragmentCoElution::TopIndices(values, 2), {1, 2}, "TopIndices keeps the largest, ties to the lower index");
    CheckIndices(FragmentCoElution::TopIndices(values, 0), {}, "TopIndices with a count of 0");
    CheckIndices(FragmentCoElution::TopIndices(values, 9), {0, 1, 2, 3}, "TopIndices returns everything when asked for more");
    CheckIndices(FragmentCoElution::TopIndices({}, 2), {}, "TopIndices of no values");
    CheckRefuses([] { FragmentCoElution::TopIndices({1.0, 2.0}, -1); }, "TopIndices with a negative count");
}

void TestArea() {
    CheckNear(FragmentQuantity::Area({0.0, 1.0, 2.0, 1.0, 0.0}, 0, 4), 4.0, "Area of a simple peak");
    CheckNear(FragmentQuantity::Area({1.0, 1.0, 1.0}, 0, 2), 0.0, "Area of a flat trace is 0");
    Check(std::isnan(FragmentQuantity::Area({1.0, 2.0, 3.0}, 1, 1)), "Area of one scan is no measurement");
    Check(std::isnan(FragmentQuantity::Area({5.0, 1.0, 5.0}, 0, 2)),
          "Area of a trace below its baseline is no measurement");
    CheckRefuses([] { FragmentQuantity::Area({1.0, 2.0, 3.0}, -1, 2); }, "Area with a start before the trace");
    CheckRefuses([] { FragmentQuantity::Area({1.0, 2.0, 3.0}, 0, 3); }, "Area with an end beyond the trace");
    CheckRefuses([] { FragmentQuantity::Area({1.0, 2.0, 3.0}, 2, 1); }, "Area with a reversed range");
    CheckRefuses([] { FragmentQuantity::Area({}, 0, 0); }, "Area of an empty trace");
}

void TestInterferenceCorrectedAreas() {
    const Trace a = {0.0, 1.0, 5.0, 10.0, 5.0, 1.0, 0.0};
    const Trace b = {0.0, 2.0, 10.0, 20.0, 10.0, 2.0, 0.0};
    const Traces traces = {a, b};
    const std::vector<double> areas = FragmentQuantity::InterferenceCorrectedAreas(traces, 0, 6);
    Check(areas.size() == 2, "InterferenceCorrectedAreas returns one area per fragment");
    CheckNear(areas[0], 22.0, "InterferenceCorrectedAreas leaves an agreeing fragment uncorrected");
    CheckNear(areas[1], 44.0, "InterferenceCorrectedAreas keeps a proportional fragment uncorrected");

    const std::vector<double> explicitHalfWidth = FragmentQuantity::InterferenceCorrectedAreas(traces, 0, 6, 2);
    Check(explicitHalfWidth.size() == 2, "InterferenceCorrectedAreas with an explicit half-width");

    const std::vector<double> oneScan = FragmentQuantity::InterferenceCorrectedAreas(traces, 3, 3);
    Check(oneScan.size() == 2 && std::isnan(oneScan[0]) && std::isnan(oneScan[1]),
          "InterferenceCorrectedAreas over one scan is no measurement");

    const Traces silent = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
    const std::vector<double> silentAreas = FragmentQuantity::InterferenceCorrectedAreas(silent, 0, 2);
    Check(silentAreas.size() == 2 && std::isnan(silentAreas[0]) == false,
          "InterferenceCorrectedAreas handles a silent reference without throwing");

    // One fragment swamped by a spike of interference.
    const Traces interfered = {
        {0.0, 10.0, 20.0, 10.0, 0.0},
        {0.0, 10.0, 20.0, 10.0, 0.0},
        {0.0, 5.0, 100.0, 5.0, 0.0},
    };
    const std::vector<double> corrected = FragmentQuantity::InterferenceCorrectedAreas(interfered, 0, 4, 1);
    Check(corrected.size() == 3, "InterferenceCorrectedAreas returns one area per interfered fragment");
    Check(std::isfinite(corrected[2]), "InterferenceCorrectedAreas gives a finite area to an interfered fragment");

    CheckRefuses([] { FragmentQuantity::InterferenceCorrectedAreas({}, 0, 2); },
                 "InterferenceCorrectedAreas without fragment traces");
    CheckRefuses([] { FragmentQuantity::InterferenceCorrectedAreas({{1.0, 2.0}, {1.0}}, 0, 1); },
                 "InterferenceCorrectedAreas with unequal traces");
    CheckRefuses([&] { FragmentQuantity::InterferenceCorrectedAreas(traces, 0, 6, -1); },
                 "InterferenceCorrectedAreas with a negative half-width");
    CheckRefuses([&] { FragmentQuantity::InterferenceCorrectedAreas(traces, 0, 7); },
                 "InterferenceCorrectedAreas with a range beyond the traces");
}

void TestSelectAcrossRuns() {
    const float nan = std::numeric_limits<float>::quiet_NaN();
    const std::vector<std::vector<float>> runs = {{0.5f, 0.9f, 0.1f}, {0.6f, nan, 0.2f}};
    CheckIndices(FragmentQuantity::SelectAcrossRuns(runs, 2), {0, 1}, "SelectAcrossRuns keeps the highest sums");
    CheckIndices(FragmentQuantity::SelectAcrossRuns(runs, 3), {0, 1, 2}, "SelectAcrossRuns with a larger count");
    CheckIndices(FragmentQuantity::SelectAcrossRuns(runs, 0), {}, "SelectAcrossRuns with a count of 0");

    CheckRefuses([] { FragmentQuantity::SelectAcrossRuns({}, 1); }, "SelectAcrossRuns without runs");
    CheckRefuses([] { FragmentQuantity::SelectAcrossRuns({{0.1f, 0.2f}, {0.1f}}, 1); },
                 "SelectAcrossRuns with runs naming different fragments");
    CheckRefuses([&] { FragmentQuantity::SelectAcrossRuns(runs, -1); },
                 "SelectAcrossRuns with a negative count");
}

void TestQuantify() {
    const float nan = std::numeric_limits<float>::quiet_NaN();
    const std::vector<float> areas = {10.0f, 20.0f, nan, 40.0f};

    PrecursorQuantity value = FragmentQuantity::Quantify(areas, {0, 1, 2, 3}, 5.0);
    CheckNear(value.Value, 70.0, "Quantify sums the measured areas");
    Check(value.Kind == "Value", "Quantify reports a value");
    CheckNear(value.Floor, 5.0, "Quantify reports the floor");

    PrecursorQuantity below = FragmentQuantity::Quantify(areas, {0, 1, 2, 3}, 100.0);
    Check(std::isnan(below.Value), "Quantify below the floor has no value");
    Check(below.Kind == "BelowFloor", "Quantify reports below the floor");

    PrecursorQuantity notLooked = FragmentQuantity::Quantify(areas, {0, 1, 2}, 5.0);
    Check(std::isnan(notLooked.Value), "Quantify not looked at has no value");
    Check(notLooked.Kind == "NotLooked", "Quantify with fewer than three measured fragments is not looked at");

    CheckRefuses([&] { FragmentQuantity::Quantify(areas, {0, 1, 2, 3}, -1.0); },
                 "Quantify with a negative floor");
    CheckRefuses([&] { FragmentQuantity::Quantify(areas, {0, 1, 2, 3}, std::nan("")); },
                 "Quantify with a NaN floor");
    CheckRefuses([&] { FragmentQuantity::Quantify(areas, {0, 1, 2, 3}, std::numeric_limits<double>::infinity()); },
                 "Quantify with an infinite floor");
    CheckRefuses([&] { FragmentQuantity::Quantify(areas, {0, 1, 4}, 5.0); },
                 "Quantify with a chosen fragment that has no area");
    CheckRefuses([&] { FragmentQuantity::Quantify(areas, {-1}, 5.0); },
                 "Quantify with a negative fragment index");
    CheckRefuses([] { FragmentQuantity::Quantify(std::vector<float>{1.0f, -2.0f}, {0, 1}, 0.0); },
                 "Quantify with a negative area");

    PrecursorQuantity single = FragmentQuantity::Quantify(2.0, 1.0);
    CheckNear(single.Value, 2.0, "Quantify of a single area above the floor");
    Check(single.Kind == "Value", "Quantify of a single area reports a value");

    PrecursorQuantity singleBelow = FragmentQuantity::Quantify(0.5, 1.0);
    Check(std::isnan(singleBelow.Value), "Quantify of a single area below the floor has no value");
    Check(singleBelow.Kind == "BelowFloor", "Quantify of a single area reports below the floor");

    PrecursorQuantity singleNaN = FragmentQuantity::Quantify(std::nan(""), 1.0);
    Check(std::isnan(singleNaN.Value), "Quantify of no measurement has no value");
    Check(singleNaN.Kind == "NotLooked", "Quantify of no measurement is not looked at");

    PrecursorQuantity singleAtFloor = FragmentQuantity::Quantify(1.0, 1.0);
    Check(singleAtFloor.Kind == "BelowFloor", "Quantify at the floor is below the floor");

    CheckRefuses([] { FragmentQuantity::Quantify(-1.0, 1.0); }, "Quantify of a negative area");
    CheckRefuses([] { FragmentQuantity::Quantify(1.0, -0.5); }, "Quantify of a single area with a negative floor");
}

}  // namespace

int main() {
    TestSmooth();
    TestSavitzkyGolay9();
    TestBestFragment();
    TestCorrelationsTo();
    TestScore();
    TestApexScoring();
    TestPeakBounds();
    TestTopIndices();
    TestArea();
    TestInterferenceCorrectedAreas();
    TestSelectAcrossRuns();
    TestQuantify();

    if (g_failures == 0) {
        std::printf("all checks passed\n");
        return 0;
    }
    std::printf("%d check(s) failed\n", g_failures);
    return 1;
}
