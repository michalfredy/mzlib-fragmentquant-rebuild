# Notice: changes to the mzLib code in this folder

The files in `FragmentQuant/` come from [mzLib](https://github.com/smith-chem-wisc/mzLib) by the Smith Group,
University of Wisconsin–Madison, at commit `2ea3d147`, folder `mzLib/MassSpectrometry/`. They are under mzLib's
licence, the GNU LGPL-3.0 (`LICENSE`, with the GPL-3.0 text it builds on in `COPYING`).

| File | Status |
|---|---|
| `PeakIndexing/FragmentCoElution.cs` | Unchanged |
| `PeakIndexing/FragmentQuantity.cs` | Unchanged |
| `PeakIndexing/PrecursorQuantity.cs` | Unchanged |
| `PeakIndexing/ExtractedIonChromatogram.cs` | Unchanged |
| `PeakIndexing/IndexedMassSpectralPeak.cs` | Unchanged |
| `PeakIndexing/Interfaces/IIndexedPeak.cs` | Unchanged |
| `MzSpectra/SpectralSimilarity.cs` | Modified 2026-12-20: cut down to the one method this piece calls, `CosineOfAlignedVectors`, with its `using` lines and namespace |
| `FragmentQuant.csproj` | Added: a .NET 10 project file so the piece builds on its own |
