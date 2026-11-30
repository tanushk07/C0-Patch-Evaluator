#include "Evaluator.h"
#include "Tests.h"
#include "MakeSphereMesh.h"
#include "MakeTorusMesh.h"
#include "MeshMode.h"
#include "Vector3.h"
#include <iostream>
#include <fstream>
#include <iomanip>
#include <filesystem>
#include <limits>
#include <string>
#include <utility>
#include <cmath>

using namespace std;

namespace {
    // Machine-readable results for --out. Doubles use max_digits10 so they round-trip exactly.
    bool WriteResultsJson(const string& path, const vector<pair<string, bool>>& tests, const vector<SweepRow>& rows,
                          const SweepOptions& options)
    {
        ofstream f(path);
        if (!f) return false;
        f << setprecision(numeric_limits<double>::max_digits10);
        f << "{\n  \"samples\": " << options.samples << ",\n  \"jitter\": " << options.jitter
          << ",\n  \"seed\": " << options.seed << ",\n  \"refine\": " << (options.refine ? "true" : "false") << ",\n";
        f << "  \"tests\": [\n";
        for (size_t i = 0; i < tests.size(); i++)
            f << "    {\"name\": \"" << tests[i].first << "\", \"passed\": " << (tests[i].second ? "true" : "false") << "}"
              << (i + 1 < tests.size() ? "," : "") << "\n";
        f << "  ],\n  \"convergence\": [\n";
        for (size_t i = 0; i < rows.size(); i++)
        {
            const SweepRow& r = rows[i];
            for (int m = 0; m < 2; m++)
            {
                f << "    {\"surface\": \"" << r.surface << "\", \"resolution\": " << r.resolution
                  << ", \"triangles\": " << r.triangles << ", \"method\": \"" << (m == 0 ? "flat" : "nagata")
                  << "\", \"max_error\": " << (m == 0 ? r.maxFlat : r.maxNagata);
                if (r.refined)
                {
                    const RefinedMax& x = (m == 0 ? r.refFlat : r.refNagata);
                    f << ", \"max_error_refined\": " << x.value << ", \"argmax_triangle\": " << x.triangle
                      << ", \"argmax_eta\": " << static_cast<double>(x.eta) << ", \"argmax_zeta\": " << static_cast<double>(x.zeta);
                }
                f << "}" << (i + 1 < rows.size() || m == 0 ? "," : "") << "\n";
            }
        }
        f << "  ]\n}\n";
        return static_cast<bool>(f);
    }
}

int main(int argc, char** argv)
{
    // Optional: --out <dir> writes results.json and the OBJ files into <dir>.
    // --samples, --jitter, --seed and --refine change the convergence sweep only (see SweepOptions).
    string outDir;
    SweepOptions sweep;
    auto usage = [&]() {
        cerr << "Usage: " << argv[0] << " [--out <dir>] [--samples N>=1] [--jitter S>=0] [--seed K] [--refine]\n";
        return 2;
    };
    MeshModeOptions mesh;
    bool sweepOnlyFlag = false;   // --jitter, --seed or --refine (not allowed in mesh mode)
    auto meshUsage = [&]() {
        cerr << "Mesh mode: " << argv[0] << " --control C.obj --reference R.obj [--samples N] [--out <dir>] [--export-samples F]"
             << " [--analytic sphere|torus] [--tess-plan] [--tessellate PREFIX] [--chord-rel R] [--threads K]\n"
             << "           " << argv[0] << " --mesh-tests | --write-mesh sphere|torus RES FILE.obj\n";
        return 2;
    };
    for (int i = 1; i < argc; i++)
    {
        string a = argv[i];
        bool hasValue = i + 1 < argc;
        try
        {
            size_t used = 0;
            if (a == "--out" && hasValue) outDir = argv[++i];
            else if (a == "--samples" && hasValue)
            {
                string v = argv[++i];
                sweep.samples = stoi(v, &used);
                if (used != v.size() || sweep.samples < 1) return usage();
            }
            else if (a == "--jitter" && hasValue)
            {
                sweepOnlyFlag = true;
                string v = argv[++i];
                sweep.jitter = stod(v, &used);
                if (used != v.size() || !std::isfinite(sweep.jitter) || sweep.jitter < 0.0) return usage();
            }
            else if (a == "--seed" && hasValue)
            {
                sweepOnlyFlag = true;
                string v = argv[++i];
                unsigned long k = stoul(v, &used);
                if (used != v.size() || v[0] == '-' || k > numeric_limits<unsigned>::max()) return usage();
                sweep.seed = static_cast<unsigned>(k);
            }
            else if (a == "--refine") { sweep.refine = true; sweepOnlyFlag = true; }
            // Mesh-distance mode (Phase B prep): any of these flags switches to RunMeshMode; see Core/MeshMode.h.
            else if (a == "--control" && hasValue) { mesh.control = argv[++i]; mesh.active = true; }
            else if (a == "--reference" && hasValue) { mesh.reference = argv[++i]; mesh.active = true; }
            else if (a == "--export-samples" && hasValue) { mesh.exportSamples = argv[++i]; mesh.active = true; }
            else if (a == "--analytic" && hasValue) { mesh.analytic = argv[++i]; mesh.active = true; }
            else if (a == "--tessellate" && hasValue) { mesh.tessellate = argv[++i]; mesh.active = true; }
            else if (a == "--tess-plan") { mesh.tessPlan = true; mesh.active = true; }
            else if (a == "--mesh-tests") { mesh.testsOnly = true; mesh.active = true; }
            else if (a == "--chord-rel" && hasValue)
            {
                string v = argv[++i];
                mesh.chordRel = stod(v, &used);
                if (used != v.size() || !(mesh.chordRel > 0.0)) return meshUsage();
                mesh.active = true;
            }
            else if (a == "--threads" && hasValue)
            {
                string v = argv[++i];
                unsigned long k = stoul(v, &used);
                if (used != v.size() || v[0] == '-' || k > 4096) return meshUsage();
                mesh.threads = static_cast<unsigned>(k);
                mesh.active = true;
            }
            else if (a == "--write-mesh" && i + 3 < argc)
            {
                mesh.writeSurface = argv[++i];
                string v = argv[++i];
                mesh.writeRes = stoi(v, &used);
                if (used != v.size() || mesh.writeRes < 3) return meshUsage();
                mesh.writePath = argv[++i];
                mesh.active = true;
            }
            else return usage();
        }
        catch (const std::exception&) { return usage(); }
    }
    if (mesh.active)
    {
        mesh.outDir = outDir;
        mesh.samples = sweep.samples;
        bool writing = !mesh.writeSurface.empty();
        if (sweepOnlyFlag) return meshUsage();
        if (writing && mesh.writeSurface != "sphere" && mesh.writeSurface != "torus") return meshUsage();
        if (!writing && !mesh.testsOnly && (mesh.control.empty() || mesh.reference.empty())) return meshUsage();
        if (!mesh.analytic.empty() && mesh.analytic != "sphere" && mesh.analytic != "torus") return meshUsage();
        return RunMeshMode(mesh);
    }
    if (!outDir.empty()) filesystem::create_directories(outDir);
    auto outPath = [&](const string& name) { return outDir.empty() ? name : (filesystem::path(outDir) / name).string(); };

    // Correctness tests on a single C0 Nagata patch. A small symmetric triangle on a sphere of radius R is enough to check the curvature parameter, vertex recovery, and normals.
    const float R = 1.0f;

    vector<Vector3> verts = { Vector3(1,0,0), Vector3(0,1,0), Vector3(0,0,1) };
    vector<Vector3> norms = verts;                
    coefficients c = Evaluator::MakeCoefficients(verts, norms);

    ErrorMetric sphereError = [R](Vector3 p) {
        return std::abs(p.length() - R);
    };

    Mesh sphere;
    MakeSphereMesh(R, 32, 32, sphere);

    vector<pair<string, bool>> testResults;
    auto record = [&](const char* name, bool ok) { testResults.emplace_back(name, ok); return ok; };

    int passed = 0, total = 4;
    if (record("Test1_CheckOrthogonality", Tests::Test1_CheckOrthogonality(verts, norms))) passed++;
    if (record("Test2_VertexRecovery",     Tests::Test2_VertexRecovery(c, verts)))         passed++;
    if (record("Test3_NormalRecovery",     Tests::Test3_NormalRecovery(c, norms)))         passed++;
    if (record("Test4_Accuracy",           Tests::Test4_Accuracy(sphere, sphereError)))    passed++;

    Mesh torusCheck;
    MakeTorusMesh(5.0f, 3.0f, 20, 10, torusCheck);
    total += 4;
    if (record("Test5_ResidualSweep sphere 32x32", Tests::Test5_ResidualSweep("sphere 32x32", sphere)))      passed++;
    if (record("Test5_ResidualSweep torus 20x10",  Tests::Test5_ResidualSweep("torus 20x10",  torusCheck)))  passed++;
    if (record("Test6_Topology sphere 32x32",      Tests::Test6_Topology("sphere 32x32", sphere,     2)))    passed++;
    if (record("Test6_Topology torus 20x10",       Tests::Test6_Topology("torus 20x10",  torusCheck, 0)))    passed++;

    cout << "\nResults: " << passed << "/" << total << " tests passed\n";

    // Prints, for sphere and torus, how flat-triangle error and Nagata-patch error shrink as the control mesh is refined.
    if (argc > 1)
        cout << "\nSweep settings: samples " << sweep.samples << ", jitter " << sweep.jitter << ", seed " << sweep.seed
             << (sweep.jitter > 0.0 ? "" : " (unused, jitter 0)") << ", refine " << (sweep.refine ? "on" : "off") << "\n";
    vector<SweepRow> sweepRows;
    if (!Evaluator::RunSimplificationExperiment(&sweepRows, sweep)) return 3;

    if (sweep.refine)
    {
        cout << "\nRefined maxima (zoom search started from the samples-" << sweep.samples << " grid):\n";
        for (const SweepRow& r : sweepRows)
            cout << "  " << r.surface << " " << r.resolution << ": flat " << scientific << setprecision(6)
                 << r.maxFlat << " -> " << r.refFlat.value << ", nagata " << r.maxNagata << " -> " << r.refNagata.value
                 << defaultfloat << "\n";
    }

    // OBJ with per-vertex error color.
    // Flat and Nagata share ONE error scale so the colors are directly comparable: green = on the surface, red = far off.
    const int displayN = 6;                      

    // Sphere maps, scaled by the flat mesh's worst error
    ErrorStats sphereStats = Evaluator::MeasureError(sphere, sphereError, 20);
    Evaluator::WriteFlatErrorObj  (sphere, outPath("sphere_flat_error.obj").c_str(),   displayN, sphereError, sphereStats.maxFlat);
    Evaluator::WriteNagataErrorObj(sphere, outPath("sphere_nagata_error.obj").c_str(), displayN, sphereError, sphereStats.maxFlat);

    // Torus maps, same idea with the torus metric
    const float Rc = 5.0f, Rt = 3.0f;
    ErrorMetric torusError = [Rc, Rt](Vector3 p) {
        double q = std::sqrt(p.x*p.x + p.y*p.y) - Rc;  // distance from centerline ring (in xy-plane)
        double d = std::sqrt(q*q + p.z*p.z);           // distance from the tube's center circle
        return std::abs(d - Rt);                       // how far off the tube surface
    };

    Mesh torus;
    MakeTorusMesh(Rc, Rt, 20, 10, torus);
    ErrorStats torusStats = Evaluator::MeasureError(torus, torusError, 20);
    Evaluator::WriteFlatErrorObj  (torus, outPath("torus_flat_error.obj").c_str(),   displayN, torusError, torusStats.maxFlat);
    Evaluator::WriteNagataErrorObj(torus, outPath("torus_nagata_error.obj").c_str(), displayN, torusError, torusStats.maxFlat);

    cout << "\nWrote 4 error-mapped OBJ files (sphere + torus, flat + Nagata).\n";

    if (!outDir.empty())
    {
        string jsonPath = outPath("results.json");
        if (!WriteResultsJson(jsonPath, testResults, sweepRows, sweep)) { cerr << "Failed to write " << jsonPath << "\n"; return 1; }
        cout << "Wrote " << jsonPath << "\n";
    }

    return (passed == total) ? 0 : 1;
}