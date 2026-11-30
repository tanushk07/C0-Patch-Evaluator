#pragma once
// Error against a dense reference mesh (Phase B prep): for every control triangle, the largest distance from its flat
// triangle and from its C0 Nagata patch to the reference mesh, at the same (eta, zeta) sample pattern MeasureError uses.

#include <string>
#include <vector>
#include "Mesh.h"
#include "BVH.h"

// One sample point and its distance to the reference mesh (written by --export-samples, 48 bytes, little endian).
struct SampleRecord
{
    double x, y, z;      // the evaluated point
    double distance;     // distance to the reference mesh
    long long triangle;  // control triangle index (0-based, file order)
    int method;          // 0 flat, 1 Nagata
    int index;           // sample index inside the triangle, in MeasureError's loop order
};
static_assert(sizeof(SampleRecord) == 48, "SampleRecord layout");

struct TriangleMax
{
    bool degenerate = false;      // skipped, as MeasureError skips it
    double flat = 0, nagata = 0;  // largest sampled distance
    float flatEta = 0, flatZeta = 0, nagataEta = 0, nagataZeta = 0;
    double chordM = 0;            // max |second derivative| of the patch along the tessellation edge directions
};

struct MeshDistanceResult
{
    std::vector<TriangleMax> perTriangle;
    long long degenerate = 0;
    long long samplesPerMethod = 0;
    double maxFlat = 0, maxNagata = 0, meanFlat = 0, meanNagata = 0;
    long long argFlat = -1, argNagata = -1;
    float argFlatEta = 0, argFlatZeta = 0, argNagataEta = 0, argNagataZeta = 0;
};

class MeshDistance
{
public:
    // Distances at the samples-N grid. samples (optional) receives every point, triangle by triangle, flat then
    // Nagata; degenerate triangles get records with triangle = -1. threads = 0 uses every hardware thread.
    static MeshDistanceResult Measure(const Mesh& control, const BVH& reference, int N,
                                      std::vector<SampleRecord>* samples = nullptr, unsigned threads = 0);

    // Tessellation of every non-degenerate control triangle into L*L triangles on the (eta, zeta) grid i/L, as a raw
    // binary file: "TESS1\0\0\0", int64 vertex count, int64 triangle count, doubles x y z, int32 triangle corners.
    // method 0 = flat, 1 = Nagata. levels[t] is triangle t's L (every L a multiple of N keeps the samples as vertices).
    static bool WriteTessellation(const std::string& path, const Mesh& control, int method, const std::vector<int>& levels,
                                  long long* vertexCount = nullptr, long long* triangleCount = nullptr);
};
