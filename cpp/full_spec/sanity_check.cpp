#include "rebuilt.hpp"

#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using namespace MassSpectrometry;

namespace {

int g_failures = 0;

void Check(bool condition, const std::string& name) {
    if (!condition) {
        std::printf("FAIL: %s\n", name.c_str());
        ++g_failures;
    }
}

void CheckClose(double actual, double expected, double tolerance, const std::string& name) {
    if (!(std::fabs(actual - expected) <= tolerance)) {
        std::printf("FAIL: %s (expected %.17g, got %.17g)\n", name.c_str(), expected, actual);
        ++g_failures;
    }
}

void CheckNaN(double value, const std::string& name) {
    if (!std::isnan(value)) {
        std::printf("FAIL: %s (expected NaN, got %.17g)\n", name.c_str(), value);
        ++g_failures;
    }
}

template <typename Fn>
void CheckThrows(Fn&& fn, const std::string& name) {
    try {
        fn();
        std::printf("FAIL: %s (no exception thrown)\n", name.c_str());
        ++g_failures;
    } catch (const std::exception&) {
        // expected
    }
}

void TestSmooth() {
    const std::vector<double> smoothed = FragmentCoElution::Smooth({1, 2, 3, 4, 5});
    Check(smoothed.size() == 5, "Smooth size");
    CheckClose(smoothed[0], 1.0 / 0.75, 1e-12, "Smooth first");
    CheckClose(smoothed[1], 2.0, 1e-12, "Smooth second");
    CheckClose(smoothed[2], 3.0, 1e-12, "Smooth middle");
    CheckClose(smoothed[3], 4.0, 1e-12, "Smooth fourth");
    CheckClose(smoothed[4], 3.5 / 0.75, 1e-12, "Smooth last");

    const std::vector<double> single = FragmentCoElution::Smooth({7.5});
    Check(single.size() == 1 && single[0] == 7.5, "Smooth single point");

    Check(FragmentCoElution::Smooth({}).empty(), "Smooth empty");

    const std::vector<double> two = FragmentCoElution::Smooth({1.0, 3.0});
    CheckClose(two[0], (0.5 * 1.0 + 0.25 * 3.0) / 0.75, 1e-12, "Smooth two first");
    CheckClose(two[1], (0.5 * 3.0 + 0.25 * 1.0) / 0.75, 1e-12, "Smooth two last");
}

void TestSavitzkyGolay9() {
    const std::vector<double> flat(9, 1.0);
    const std::vector<double> smoothed = FragmentCoElution::SavitzkyGolay9(flat);
    Check(smoothed.size() == 9, "SavitzkyGolay9 size");
    for (std::size_t i = 0; i < smoothed.size(); ++i) {
        CheckClose(smoothed[i], 1.0, 1e-12, "SavitzkyGolay9 flat");
    }

    const std::vector<double> spike = {0, 0, 0, 0, 10, 0, 0, 0, 0};
    const std::vector<double> spikeOut = FragmentCoElution::SavitzkyGolay9(spike);
    CheckClose(spikeOut[4], 59.0 * 10.0 / 231.0, 1e-12, "SavitzkyGolay9 centre");
    CheckClose(spikeOut[0], 0.0, 0.0, "SavitzkyGolay9 first untouched");
    CheckClose(spikeOut[8], 0.0, 0.0, "SavitzkyGolay9 last untouched");
    CheckClose(spikeOut[3], 0.0, 0.0, "SavitzkyGolay9 index 3 untouched");

    // Ends stay exactly as given, even when negative.
    const std::vector<double> negativeEnds = {-5, -5, -5, -5, 0, 0, 0, 0, -5, -5, -5, -5};
    const std::vector<double> neOut = FragmentCoElution::SavitzkyGolay9(negativeEnds);
    CheckClose(neOut[0], -5.0, 0.0, "SavitzkyGolay9 negative head untouched");
    CheckClose(neOut[11], -5.0, 0.0, "SavitzkyGolay9 negative tail untouched");
    for (std::size_t i = 4; i + 4 < neOut.size(); ++i) {
        Check(neOut[i] >= 0.0, "SavitzkyGolay9 clamps interior negatives");
    }

    const std::vector<double> shortTrace = {1, 2, 3};
    const std::vector<double> shortOut = FragmentCoElution::SavitzkyGolay9(shortTrace);
    Check(shortOut == shortTrace, "SavitzkyGolay9 short trace unchanged");
}

void TestCorrelationsTo() {
    const Traces traces = {{1, 2, 3, 4, 5}, {5, 4, 3, 2, 1}};
    const Trace reference = {2, 4, 6, 8, 10};
    const std::vector<double> correlations = FragmentCoElution::CorrelationsTo(traces, reference, 0, 4);
    Check(correlations.size() == 2, "CorrelationsTo size");
    CheckClose(correlations[0], 1.0, 1e-12, "CorrelationsTo identical");
    CheckClose(correlations[1], 0.0, 1e-12, "CorrelationsTo reversed clipped to 0");

    // Flat trace clips to 0.
    const Traces flatTraces = {{3, 3, 3, 3, 3}};
    const std::vector<double> flatCorr = FragmentCoElution::CorrelationsTo(flatTraces, reference, 0, 4);
    CheckClose(flatCorr[0], 0.0, 1e-12, "CorrelationsTo flat is 0");

    // Range shorter than two points scores 0.
    const std::vector<double> onePoint = FragmentCoElution::CorrelationsTo(traces, reference, 2, 2);
    CheckClose(onePoint[0], 0.0, 1e-12, "CorrelationsTo single scan is 0");

    CheckThrows([&] { FragmentCoElution::CorrelationsTo({{1, 2}, {1, 2, 3}}, reference, 0, 2); },
                "CorrelationsTo unequal traces");
    CheckThrows([&] { FragmentCoElution::CorrelationsTo(traces, {1, 2, 3, 4}, 0, 3); },
                "CorrelationsTo reference length");
    CheckThrows([&] { FragmentCoElution::CorrelationsTo(traces, reference, 0, 5); },
                "CorrelationsTo range beyond traces");
    CheckThrows([&] { FragmentCoElution::CorrelationsTo(traces, reference, -1, 3); },
                "CorrelationsTo negative start");
    CheckThrows([&] { FragmentCoElution::CorrelationsTo(traces, reference, 3, 2); },
                "CorrelationsTo start after end");
}

void TestScore() {
    const Traces traces = {{1, 2, 3, 4, 5}, {2, 4, 6, 8, 10}};
    CheckClose(FragmentCoElution::Score(traces, 0, 4), 1.0, 1e-12, "Score identical shape");
    CheckClose(FragmentCoElution::Score({{1, 2, 3, 4, 5}}, 0, 4), 0.0, 1e-12, "Score single fragment");
    CheckClose(FragmentCoElution::Score(traces, 0, 1), 0.0, 1e-12, "Score range under three scans");

    const Traces anti = {{1, 2, 3, 4, 5}, {5, 4, 3, 2, 1}};
    CheckClose(FragmentCoElution::Score(anti, 0, 4), 0.0, 1e-12, "Score anticorrelated");

    CheckThrows([&] { FragmentCoElution::Score({{1, 2}, {1, 2, 3}}, 0, 1); },
                "Score unequal traces");
    CheckThrows([&] { FragmentCoElution::Score(traces, 0, 5); }, "Score range beyond traces");
}

void TestApexScoresAndFindApex() {
    const Traces traces = {{0, 1, 2, 3, 2, 1, 0}, {0, 2, 4, 6, 4, 2, 0}};
    const std::vector<double> library = {1, 2};

    const std::vector<double> scores = FragmentCoElution::ApexScores(traces, library, 1);
    Check(scores.size() == 7, "ApexScores size");
    CheckClose(scores[0], 0.0, 0.0, "ApexScores zero signal scan");
    CheckClose(scores[6], 0.0, 0.0, "ApexScores zero signal last scan");
    CheckClose(scores[3], std::log(10.0), 1e-9, "ApexScores apex");
    Check(scores[3] > scores[2] && scores[3] > scores[4], "ApexScores apex dominates");

    Check(FragmentCoElution::FindApex(traces, library, 1) == 3, "FindApex returns 3");
    // halfWidth 0 makes the co-elution window a single scan, so every score is 0.
    Check(FragmentCoElution::FindApex(traces, library, 0) == -1, "FindApex no positive score");
    Check(FragmentCoElution::FindApex({{0, 0, 0}, {0, 0, 0}}, {1, 1}, 1) == -1, "FindApex silent traces");

    CheckThrows([&] { FragmentCoElution::FindApex(traces, {1}, 1); }, "FindApex library count");
    CheckThrows([&] { FragmentCoElution::FindApex(traces, library, -1); }, "FindApex negative half-width");
    CheckThrows([&] { FragmentCoElution::ApexScores(traces, library, -1); }, "ApexScores negative half-width");
    CheckThrows([&] { FragmentCoElution::ApexScores({{1, 2}, {1}}, library, 1); },
                "ApexScores unequal traces");
    CheckThrows([&] { FragmentCoElution::ApexScores(traces, {1, 2, 3}, 1); },
                "ApexScores library count");
}

void TestFindApexes() {
    const std::vector<double> scores = {0, 5, 0, 3, 0, 0, 8, 0};
    const std::vector<int> all = FragmentCoElution::FindApexes(scores, 1, 3);
    Check(all == std::vector<int>({6, 1, 3}), "FindApexes best first");

    const std::vector<int> one = FragmentCoElution::FindApexes(scores, 1, 1);
    Check(one == std::vector<int>({6}), "FindApexes maxCount 1");

    const std::vector<int> exclusive = FragmentCoElution::FindApexes(scores, 5, 5);
    Check(exclusive == std::vector<int>({6}), "FindApexes exclusion distance");

    const std::vector<int> none = FragmentCoElution::FindApexes(std::vector<double>(5, 0.0), 1, 2);
    Check(none.empty(), "FindApexes no candidates");

    // Equal neighbours: only the earlier scan is a local maximum.
    const std::vector<int> plateau = FragmentCoElution::FindApexes({0, 4, 4, 0}, 1, 4);
    Check(plateau == std::vector<int>({1}), "FindApexes earlier scan wins ties");

    CheckThrows([&] { FragmentCoElution::FindApexes(scores, 1, 0); }, "FindApexes maxCount 0");
    CheckThrows([&] { FragmentCoElution::FindApexes(scores, -1, 2); }, "FindApexes negative half-width");

    const Traces traces = {{0, 1, 2, 3, 2, 1, 0}, {0, 2, 4, 6, 4, 2, 0}};
    const std::vector<int> fromTraces = FragmentCoElution::FindApexes(traces, {1, 2}, 1, 3);
    Check(fromTraces.size() == 1 && fromTraces[0] == 3, "FindApexes from traces");
    CheckThrows([&] { FragmentCoElution::FindApexes(traces, {1, 2}, 1, 0); },
                "FindApexes traces maxCount 0");
    CheckThrows([&] { FragmentCoElution::FindApexes(traces, {1}, 1, 2); },
                "FindApexes traces library count");
}

void TestPeakBounds() {
    const Trace trace = {0, 0, 1, 4, 10, 4, 1, 0, 0, 5, 10, 5, 0, 0};
    const std::pair<int, int> bounds = FragmentCoElution::PeakBounds(trace, 4);
    Check(bounds.first == 0, "PeakBounds start");
    Check(bounds.second == 6, "PeakBounds end");

    // A dip before the apex, with a rise beyond it, names a valley on the left side.
    const Trace twoSided = {10, 0.3, 0.2, 1, 4, 10, 4, 1, 0};
    const std::pair<int, int> twoSidedBounds = FragmentCoElution::PeakBounds(twoSided, 5);
    Check(twoSidedBounds.first == 3, "PeakBounds left valley start");
    Check(twoSidedBounds.second == 8, "PeakBounds no right valley keeps last scan");

    const std::pair<int, int> single = FragmentCoElution::PeakBounds({5}, 0);
    Check(single.first == 0 && single.second == 0, "PeakBounds single scan trace");

    CheckThrows([&] { FragmentCoElution::PeakBounds(trace, -1); }, "PeakBounds apex below range");
    CheckThrows([&] { FragmentCoElution::PeakBounds(trace, 14); }, "PeakBounds apex above range");
    CheckThrows([&] { FragmentCoElution::PeakBounds({}, 0); }, "PeakBounds empty trace");
}

void TestArea() {
    const Trace trace = {0, 2, 4, 2, 0};
    CheckClose(FragmentQuantity::Area(trace, 0, 4), 8.0, 1e-12, "Area full");
    CheckClose(FragmentQuantity::Area(trace, 1, 3), 2.0, 1e-12, "Area with baseline");
    CheckNaN(FragmentQuantity::Area(trace, 2, 2), "Area single scan");
    CheckNaN(FragmentQuantity::Area({5, 1, 5}, 0, 2), "Area below baseline");

    const Trace flat(5, 3.0);
    CheckClose(FragmentQuantity::Area(flat, 0, 4), 0.0, 1e-12, "Area flat trace");

    CheckThrows([&] { FragmentQuantity::Area(trace, -1, 3); }, "Area negative start");
    CheckThrows([&] { FragmentQuantity::Area(trace, 0, 5); }, "Area end beyond trace");
    CheckThrows([&] { FragmentQuantity::Area(trace, 3, 1); }, "Area start after end");
}

void TestInterferenceCorrectedAreas() {
    const Traces traces = {{0, 1, 2, 4, 2, 1, 0}, {0, 1, 2, 6, 2, 1, 0}};
    const std::vector<double> areas = FragmentQuantity::InterferenceCorrectedAreas(traces, 0, 6);
    Check(areas.size() == 2, "InterferenceCorrectedAreas size");
    Check(std::isfinite(areas[0]) && std::isfinite(areas[1]), "InterferenceCorrectedAreas finite");
    Check(areas[1] <= FragmentQuantity::Area(traces[1], 0, 6) + 1e-12,
          "InterferenceCorrectedAreas lowers the interfered area");
    Check(areas[0] > 0.0, "InterferenceCorrectedAreas positive");

    const std::vector<double> oneScan = FragmentQuantity::InterferenceCorrectedAreas(traces, 3, 3);
    Check(oneScan.size() == 2, "InterferenceCorrectedAreas single scan size");
    CheckNaN(oneScan[0], "InterferenceCorrectedAreas single scan first NaN");
    CheckNaN(oneScan[1], "InterferenceCorrectedAreas single scan second NaN");

    // A silent reference returns the uncorrected areas.
    const Traces silent = {{0, 0, 0, 0, 0}, {1, 2, 3, 2, 1}};
    const std::vector<double> uncorrected = FragmentQuantity::InterferenceCorrectedAreas(silent, 0, 4);
    CheckClose(uncorrected[0], 0.0, 1e-12, "InterferenceCorrectedAreas silent reference first");
    CheckClose(uncorrected[1], FragmentQuantity::Area(silent[1], 0, 4), 1e-12,
               "InterferenceCorrectedAreas silent reference uncorrected");

    CheckThrows([&] { FragmentQuantity::InterferenceCorrectedAreas({}, 0, 1); },
                "InterferenceCorrectedAreas empty set");
    CheckThrows([&] { FragmentQuantity::InterferenceCorrectedAreas({{1, 2}, {1, 2, 3}}, 0, 1); },
                "InterferenceCorrectedAreas unequal traces");
    CheckThrows([&] { FragmentQuantity::InterferenceCorrectedAreas(traces, 0, 6, -1); },
                "InterferenceCorrectedAreas negative half-width");
    CheckThrows([&] { FragmentQuantity::InterferenceCorrectedAreas(traces, 0, 7); },
                "InterferenceCorrectedAreas range");
}

void TestBestFragmentAndTopIndices() {
    const Traces traces = {
        {0, 1, 2, 3, 2, 1, 0},
        {0, 2, 4, 6, 4, 2, 0},
        {0, 3, 1, 3, 1, 3, 0},
    };
    const int best = FragmentCoElution::BestFragment(traces, 0, 6);
    Check(best == 0 || best == 1, "BestFragment picks a clean fragment");

    CheckThrows([&] { FragmentCoElution::BestFragment({{1, 2}, {1}}, 0, 1); },
                "BestFragment unequal traces");
    CheckThrows([&] { FragmentCoElution::BestFragment(traces, 0, 7); }, "BestFragment range");

    const std::vector<int> top = FragmentCoElution::TopIndices({1.0, 5.0, 5.0, 2.0}, 2);
    Check(top == std::vector<int>({1, 2}), "TopIndices ties to the lower index");
    const std::vector<int> sorted = FragmentCoElution::TopIndices({3.0, 1.0, 2.0}, 3);
    Check(sorted == std::vector<int>({0, 1, 2}), "TopIndices ascending order");
    Check(FragmentCoElution::TopIndices({1.0, 2.0}, 9) == std::vector<int>({0, 1}),
          "TopIndices count above size");
    CheckThrows([&] { FragmentCoElution::TopIndices({1.0}, -1); }, "TopIndices negative count");
}

void TestSelectAcrossRuns() {
    const float nan = std::numeric_limits<float>::quiet_NaN();
    const std::vector<std::vector<float>> runs = {
        {1.0f, nan, 0.5f},
        {0.5f, 0.2f, 0.8f},
    };
    const std::vector<int> chosen = FragmentQuantity::SelectAcrossRuns(runs, 2);
    Check(chosen == std::vector<int>({0, 2}), "SelectAcrossRuns sums with NaN skipped");
    const std::vector<int> all = FragmentQuantity::SelectAcrossRuns(runs, 3);
    Check(all == std::vector<int>({0, 1, 2}), "SelectAcrossRuns all fragments");

    CheckThrows([&] { FragmentQuantity::SelectAcrossRuns({}, 1); }, "SelectAcrossRuns no runs");
    CheckThrows([&] { FragmentQuantity::SelectAcrossRuns({{1.0f, 2.0f}, {1.0f}}, 1); },
                "SelectAcrossRuns run length mismatch");
    CheckThrows([&] { FragmentQuantity::SelectAcrossRuns(runs, -1); },
                "SelectAcrossRuns negative count");
}

void TestQuantify() {
    const float nan = std::numeric_limits<float>::quiet_NaN();
    const std::vector<float> areas = {1.0f, 2.0f, 3.0f, nan};

    const PrecursorQuantity value = FragmentQuantity::Quantify(areas, {0, 1, 2}, 0.5);
    Check(value.Kind == "Value", "Quantify kind Value");
    CheckClose(value.Value, 6.0, 1e-12, "Quantify value sum");
    CheckClose(value.Floor, 0.5, 0.0, "Quantify floor carried");

    const PrecursorQuantity notLooked = FragmentQuantity::Quantify(areas, {0, 1, 3}, 0.5);
    Check(notLooked.Kind == "NotLooked", "Quantify kind NotLooked");
    CheckNaN(notLooked.Value, "Quantify not looked value NaN");

    const std::vector<float> small = {0.1f, 0.2f, 0.3f};
    const PrecursorQuantity below = FragmentQuantity::Quantify(small, {0, 1, 2}, 1.0);
    Check(below.Kind == "BelowFloor", "Quantify kind BelowFloor");
    CheckNaN(below.Value, "Quantify below floor value NaN");

    CheckThrows([&] { FragmentQuantity::Quantify(areas, {0, 1, 9}, 0.5); },
                "Quantify chosen fragment missing");
    CheckThrows([&] { FragmentQuantity::Quantify(areas, {-1}, 0.5); },
                "Quantify negative index");
    CheckThrows([&] { FragmentQuantity::Quantify({-1.0f, 1.0f}, {0}, 0.5); },
                "Quantify negative area");
    CheckThrows([&] { FragmentQuantity::Quantify(areas, {0}, -0.1); }, "Quantify negative floor");
    CheckThrows([&] { FragmentQuantity::Quantify(areas, {0}, std::numeric_limits<double>::infinity()); },
                "Quantify infinite floor");
    CheckThrows([&] { FragmentQuantity::Quantify(areas, {0}, std::nan("")); }, "Quantify NaN floor");

    const PrecursorQuantity single = FragmentQuantity::Quantify(5.0, 1.0);
    Check(single.Kind == "Value" && single.Value == 5.0, "Quantify single value");
    const PrecursorQuantity singleNotLooked = FragmentQuantity::Quantify(std::nan(""), 1.0);
    Check(singleNotLooked.Kind == "NotLooked", "Quantify single not looked");
    CheckNaN(singleNotLooked.Value, "Quantify single not looked NaN");
    const PrecursorQuantity singleBelow = FragmentQuantity::Quantify(1.0, 1.0);
    Check(singleBelow.Kind == "BelowFloor", "Quantify single below floor");
    CheckNaN(singleBelow.Value, "Quantify single below floor NaN");
    CheckThrows([&] { FragmentQuantity::Quantify(-2.0, 1.0); }, "Quantify single negative area");
    CheckThrows([&] { FragmentQuantity::Quantify(2.0, -1.0); }, "Quantify single negative floor");
}

}  // namespace

int main() {
    TestSmooth();
    TestSavitzkyGolay9();
    TestCorrelationsTo();
    TestScore();
    TestApexScoresAndFindApex();
    TestFindApexes();
    TestPeakBounds();
    TestArea();
    TestInterferenceCorrectedAreas();
    TestBestFragmentAndTopIndices();
    TestSelectAcrossRuns();
    TestQuantify();

    if (g_failures == 0) {
        std::printf("All sanity checks passed.\n");
        return 0;
    }
    std::printf("%d sanity check(s) failed.\n", g_failures);
    return 1;
}
