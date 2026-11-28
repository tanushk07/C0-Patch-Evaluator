#pragma once

#include <functional>
#include <vector>
#include "Vector3.h"

inline constexpr float TOL = 1e-5f;
inline constexpr double pi = 3.14159265358979323846f;
using ErrorMetric = std::function<float(Vector3)>;
struct ErrorStats;
struct Mesh;

enum class CurvatureStatus { Ok, Parallel, Antiparallel };
struct coefficients
{
    Vector3 c00,c11,c10,c01,c20,c02;
    CurvatureStatus status[3]= {CurvatureStatus::Ok, CurvatureStatus::Ok, CurvatureStatus::Ok};
};

// Location and value of a refined maximum (zoom search, see RefineMax).
struct RefinedMax
{
    double value = 0;
    long long triangle = -1;
    float eta = 0, zeta = 0;
};

// One row of the convergence sweep, kept for machine-readable output (--out).
struct SweepRow
{
    const char* surface;
    int resolution;
    size_t triangles;
    double maxFlat;
    double maxNagata;
    bool refined = false;
    RefinedMax refFlat, refNagata;
};

// Settings for the convergence sweep. The defaults reproduce the original sweep exactly.
struct SweepOptions
{
    int samples = 20;        // grid density N passed to MeasureError
    double jitter = 0.0;     // vertex angle perturbation, in units of the grid spacing
    unsigned seed = 1;       // mt19937 seed, re-seeded for every mesh
    bool refine = false;     // also compute refined maxima with RefineMax
};

class Evaluator
{
    public:
    static Vector3 Curvature(Vector3 d, Vector3 nStart, Vector3 nEnd, CurvatureStatus *status = nullptr);
    static coefficients MakeCoefficients( const std::vector<Vector3>& vertices, const std::vector<Vector3>& normals);
    static Vector3 EvalPatch(const coefficients& c, float eta, float zeta);
    static Vector3 EvalNormal(const coefficients& c, float eta, float zeta);
    static Vector3 EvalFlat(const std::vector<Vector3>& verts, float eta, float zeta);
    static ErrorStats MeasureError(const Mesh& Mesh, const ErrorMetric &Error, int N);
    static bool RunSimplificationExperiment(std::vector<SweepRow>* rows = nullptr, const SweepOptions& options = SweepOptions());
    static void RefineMax(const Mesh& mesh, const ErrorMetric& Error, int N, RefinedMax& flat, RefinedMax& nagata);
    static bool IsDegenerate(const Mesh& mesh, const struct Tri& t);
    static void WriteFlatErrorObj(const Mesh& Mesh, const char* filename, int N,const ErrorMetric& error, float maxError);
    static void WriteNagataErrorObj( const Mesh& Mesh, const char * filename, int N, const ErrorMetric& error, float maxError);
};

