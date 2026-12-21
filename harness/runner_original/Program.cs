using System.Globalization;
using System.Text;
using System.Text.Json.Nodes;
using MassSpectrometry;

static double D(JsonNode n)
{
    if (n is null) return double.NaN;
    var v = n.AsValue();
    if (v.TryGetValue<string>(out var s)) return s == "NaN" ? double.NaN : s == "inf" ? double.PositiveInfinity : double.NegativeInfinity;
    return v.GetValue<double>();
}
static double[] DA(JsonNode n) => n is null ? null : n.AsArray().Select(D).ToArray();
static float[] FA(JsonNode n) => n is null ? null : n.AsArray().Select(x => (float)D(x)).ToArray();
static int[] IA(JsonNode n) => n is null ? null : n.AsArray().Select(x => x.GetValue<int>()).ToArray();
static List<double[]> TR(JsonNode n) => n is null ? null : n.AsArray().Select(DA).ToList();
static List<float[]> FR(JsonNode n) => n is null ? null : n.AsArray().Select(FA).ToList();
static string Num(double x) => double.IsNaN(x) ? "\"NaN\"" : double.IsPositiveInfinity(x) ? "\"inf\"" : double.IsNegativeInfinity(x) ? "\"-inf\"" : x.ToString("R", CultureInfo.InvariantCulture);
static string Arr(IEnumerable<double> xs) => "[" + string.Join(",", xs.Select(Num)) + "]";
static string IArr(IEnumerable<int> xs) => "[" + string.Join(",", xs) + "]";
static string Q(PrecursorQuantity q) => $"{{\"Value\":{Num(q.Value)},\"Kind\":\"{q.Kind}\",\"Floor\":{Num(q.Floor)}}}";

var cases = JsonNode.Parse(File.ReadAllText(args[0])).AsArray();
var sb = new StringBuilder("{");
bool first = true;
foreach (var c in cases)
{
    var id = c["id"].GetValue<string>(); var fn = c["fn"].GetValue<string>(); var a = c["args"];
    string res;
    try
    {
        string ok = fn switch
        {
            "Smooth" => Arr(FragmentCoElution.Smooth(DA(a["trace"]))),
            "SavitzkyGolay9" => Arr(FragmentCoElution.SavitzkyGolay9(DA(a["trace"]))),
            "BestFragment" => FragmentCoElution.BestFragment(TR(a["traces"]), a["from"].GetValue<int>(), a["to"].GetValue<int>()).ToString(),
            "CorrelationsTo" => Arr(FragmentCoElution.CorrelationsTo(TR(a["traces"]), DA(a["reference"]), a["from"].GetValue<int>(), a["to"].GetValue<int>())),
            "Score" => Num(FragmentCoElution.Score(TR(a["traces"]), a["from"].GetValue<int>(), a["to"].GetValue<int>())),
            "FindApex" => FragmentCoElution.FindApex(TR(a["traces"]), DA(a["libraryIntensities"]), a["halfWidth"].GetValue<int>()).ToString(),
            "FindApexes" => IArr(FragmentCoElution.FindApexes(TR(a["traces"]), DA(a["libraryIntensities"]), a["halfWidth"].GetValue<int>(), a["maxCount"].GetValue<int>())),
            "FindApexesFromScores" => IArr(FragmentCoElution.FindApexes(DA(a["apexScores"]), a["halfWidth"].GetValue<int>(), a["maxCount"].GetValue<int>())),
            "ApexScores" => Arr(FragmentCoElution.ApexScores(TR(a["traces"]), DA(a["libraryIntensities"]), a["halfWidth"].GetValue<int>())),
            "PeakBounds" => ((Func<string>)(() => { var (s, e) = FragmentCoElution.PeakBounds(DA(a["trace"]), a["apex"].GetValue<int>()); return $"[{s},{e}]"; }))(),
            "TopIndices" => IArr(FragmentCoElution.TopIndices(DA(a["values"]), a["count"].GetValue<int>())),
            "Area" => Num(FragmentQuantity.Area(DA(a["trace"]), a["start"].GetValue<int>(), a["end"].GetValue<int>())),
            "InterferenceCorrectedAreas" => Arr(FragmentQuantity.InterferenceCorrectedAreas(TR(a["traces"]), a["start"].GetValue<int>(), a["end"].GetValue<int>(), a["apexHalfWidth"].GetValue<int>())),
            "SelectAcrossRuns" => IArr(FragmentQuantity.SelectAcrossRuns(FR(a["correlationsByRun"]), a["count"].GetValue<int>())),
            "QuantifyAreas" => Q(FragmentQuantity.Quantify(FA(a["areas"]), IA(a["selected"]), D(a["floor"]))),
            "QuantifyArea" => Q(FragmentQuantity.Quantify(D(a["area"]), D(a["floor"]))),
            _ => throw new InvalidOperationException("unknown fn " + fn)
        };
        res = "{\"ok\":" + ok + "}";
    }
    catch (Exception e)
    {
        res = "{\"error\":\"" + e.GetType().Name + "\",\"message\":" + JsonValue.Create(e.Message.Length > 160 ? e.Message[..160] : e.Message).ToJsonString() + "}";
    }
    sb.Append(first ? "" : ",").Append(JsonValue.Create(id).ToJsonString()).Append(':').Append(res); first = false;
}
sb.Append('}');
File.WriteAllText(args[1], sb.ToString());
Console.WriteLine($"{cases.Count} results");
