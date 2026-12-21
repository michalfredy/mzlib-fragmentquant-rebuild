// Test driver (not shown to the rebuilder): reads cases.txt, calls the rebuild, writes one result line per case.
#include "rebuilt.hpp"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
using namespace MassSpectrometry;
static std::vector<std::string> split(const std::string& s, char d) {
    std::vector<std::string> r; std::string cur; std::istringstream is(s);
    while (std::getline(is, cur, d)) r.push_back(cur);
    if (!s.empty() && s.back() == d) r.push_back("");
    return r;
}
static double D(const std::string& s) { return std::strtod(s.c_str(), nullptr); }
static std::vector<double> L(const std::string& s) {
    std::vector<double> v; std::string b = s.substr(2); if (b.empty()) return v;
    for (auto& x : split(b, ',')) v.push_back(D(x)); return v;
}
static std::vector<float> LF(const std::string& s) { std::vector<float> f; for (double x : L(s)) f.push_back((float)x); return f; }
static std::vector<int> LI(const std::string& s) { std::vector<int> v; for (double x : L(s)) v.push_back((int)x); return v; }
static Traces M(const std::string& s) {
    Traces m; if (s.rfind("L:", 0) == 0) return m;          // an empty list of traces
    size_t c = s.find(':'); int n = std::atoi(s.substr(1, c - 1).c_str()); std::string b = s.substr(c + 1);
    auto rows = n == 1 ? std::vector<std::string>{b} : split(b, '|');
    for (auto& r : rows) m.push_back(L("L:" + r)); return m;
}
static std::vector<std::vector<float>> MF(const std::string& s) {
    std::vector<std::vector<float>> m; for (auto& r : M(s)) { std::vector<float> f; for (double x : r) f.push_back((float)x); m.push_back(f); } return m;
}
static std::string num(double x) {
    if (std::isnan(x)) return "nan"; if (std::isinf(x)) return x > 0 ? "inf" : "-inf";
    char b[64]; std::snprintf(b, sizeof b, "%.17g", x); return b;
}
static std::string V(const std::vector<double>& v) { std::string s = "L:"; for (size_t i = 0; i < v.size(); i++) s += (i ? "," : "") + num(v[i]); return s; }
static std::string VI(const std::vector<int>& v) { std::string s = "LI:"; for (size_t i = 0; i < v.size(); i++) s += (i ? "," : "") + std::to_string(v[i]); return s; }
static std::string Q(const PrecursorQuantity& q) { return "Q:" + num(q.Value) + "," + q.Kind + "," + num(q.Floor); }
int main(int argc, char** argv) {
    std::ifstream in(argv[1]); std::ofstream out(argv[2]); std::string line;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        auto a = split(line, '\t'); const std::string& id = a[0]; const std::string& fn = a[1]; std::string r;
        try {
            if (fn == "Smooth") r = V(FragmentCoElution::Smooth(L(a[2])));
            else if (fn == "SavitzkyGolay9") r = V(FragmentCoElution::SavitzkyGolay9(L(a[2])));
            else if (fn == "BestFragment") r = "I:" + std::to_string(FragmentCoElution::BestFragment(M(a[2]), std::atoi(a[3].c_str()), std::atoi(a[4].c_str())));
            else if (fn == "CorrelationsTo") r = V(FragmentCoElution::CorrelationsTo(M(a[2]), L(a[3]), std::atoi(a[4].c_str()), std::atoi(a[5].c_str())));
            else if (fn == "Score") r = "D:" + num(FragmentCoElution::Score(M(a[2]), std::atoi(a[3].c_str()), std::atoi(a[4].c_str())));
            else if (fn == "FindApex") r = "I:" + std::to_string(FragmentCoElution::FindApex(M(a[2]), L(a[3]), std::atoi(a[4].c_str())));
            else if (fn == "FindApexes") r = VI(FragmentCoElution::FindApexes(M(a[2]), L(a[3]), std::atoi(a[4].c_str()), std::atoi(a[5].c_str())));
            else if (fn == "FindApexesFromScores") r = VI(FragmentCoElution::FindApexes(L(a[2]), std::atoi(a[3].c_str()), std::atoi(a[4].c_str())));
            else if (fn == "ApexScores") r = V(FragmentCoElution::ApexScores(M(a[2]), L(a[3]), std::atoi(a[4].c_str())));
            else if (fn == "PeakBounds") { auto p = FragmentCoElution::PeakBounds(L(a[2]), std::atoi(a[3].c_str())); r = VI({p.first, p.second}); }
            else if (fn == "TopIndices") r = VI(FragmentCoElution::TopIndices(L(a[2]), std::atoi(a[3].c_str())));
            else if (fn == "Area") r = "D:" + num(FragmentQuantity::Area(L(a[2]), std::atoi(a[3].c_str()), std::atoi(a[4].c_str())));
            else if (fn == "InterferenceCorrectedAreas") r = V(FragmentQuantity::InterferenceCorrectedAreas(M(a[2]), std::atoi(a[3].c_str()), std::atoi(a[4].c_str()), std::atoi(a[5].c_str())));
            else if (fn == "SelectAcrossRuns") r = VI(FragmentQuantity::SelectAcrossRuns(MF(a[2]), std::atoi(a[3].c_str())));
            else if (fn == "QuantifyAreas") r = Q(FragmentQuantity::Quantify(LF(a[2]), LI(a[3]), D(a[4])));
            else if (fn == "QuantifyArea") r = Q(FragmentQuantity::Quantify(D(a[2]), D(a[3])));
            else r = "ERR:unknown function";
            out << id << "\tOK\t" << r << "\n";
        } catch (const std::out_of_range& e) {
            std::string m = e.what(); for (auto& ch : m) if (ch == '\t' || ch == '\n') ch = ' ';
            out << id << "\tERR\tOutOfRange " << m.substr(0, 150) << "\n";
        } catch (const std::invalid_argument& e) {
            std::string m = e.what(); for (auto& ch : m) if (ch == '\t' || ch == '\n') ch = ' ';
            out << id << "\tERR\tInvalid " << m.substr(0, 150) << "\n";
        } catch (const std::exception& e) {
            std::string m = e.what(); for (auto& ch : m) if (ch == '\t' || ch == '\n') ch = ' ';
            out << id << "\tERR\t" << m.substr(0, 150) << "\n";
        } catch (...) { out << id << "\tERR\tnon-standard exception\n"; }
        out.flush();
    }
}
