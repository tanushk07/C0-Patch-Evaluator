#include "MeshMode.h"
#include "MeshDistance.h"
#include "MeshIO.h"
#include "MeshTests.h"
#include "Evaluator.h"
#include "ErrorStats.h"
#include "MakeSphereMesh.h"
#include "MakeTorusMesh.h"
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <utility>
#include <vector>

using namespace std;

namespace
{
    double Seconds(chrono::steady_clock::time_point t0)
    {
        return chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    }

    vector<pair<string, bool>> RunMeshTests()
    {
        vector<pair<string, bool>> r;
        r.emplace_back("M1_ClosestPointRegions", MeshTests::M1_ClosestPointRegions());
        r.emplace_back("M2_BvhMatchesBruteForce", MeshTests::M2_BvhMatchesBruteForce());
        r.emplace_back("M3_ObjRoundTrip", MeshTests::M3_ObjRoundTrip());
        r.emplace_back("M4_SelfDistanceFlatZero", MeshTests::M4_SelfDistanceFlatZero());
        r.emplace_back("M5_PlaneKnownAnswer", MeshTests::M5_PlaneKnownAnswer());
        r.emplace_back("M6_SphereAgainstDenseMesh", MeshTests::M6_SphereAgainstDenseMesh());
        int passed = 0;
        for (auto& t : r) passed += t.second;
        cout << "\nMesh tests: " << passed << "/" << r.size() << " passed\n";
        return r;
    }

    string Esc(const string& s)
    {
        string o;
        for (char c : s) { if (c == '"' || c == '\\') o += '\\'; o += c; }
        return o;
    }

    ErrorMetric AnalyticMetric(const string& surface)
    {
        if (surface == "sphere")
            return [](Vector3 p) { return std::abs(p.length() - 1.0); };
        const double Rc = 5.0, Rt = 3.0;   // same torus and metric as the sweep
        return [Rc, Rt](Vector3 p) {
            double q = std::sqrt(p.x * p.x + p.y * p.y) - Rc;
            double d = std::sqrt(q * q + p.z * p.z);
            return std::abs(d - Rt);
        };
    }
}

int RunMeshMode(const MeshModeOptions& o)
{
    const auto t0 = chrono::steady_clock::now();
    if (!o.writeSurface.empty())
    {
        Mesh m;
        if (o.writeSurface == "sphere") MakeSphereMesh(1.0, o.writeRes, o.writeRes, m);
        else MakeTorusMesh(5.0, 3.0, o.writeRes, o.writeRes, m);
        if (!MeshIO::WriteObj(o.writePath, m)) { cerr << "Failed to write " << o.writePath << "\n"; return 1; }
        cout << "Wrote " << o.writeSurface << " " << o.writeRes << " (" << m.vertices.size() << " vertices, "
             << m.triangles.size() << " triangles) to " << o.writePath << "\n";
        return 0;
    }

    vector<pair<string, bool>> tests = RunMeshTests();
    bool testsOk = true;
    for (auto& t : tests) testsOk &= t.second;
    if (o.testsOnly) return testsOk ? 0 : 1;
    if (!testsOk) { cerr << "Mesh tests failed; not measuring.\n"; return 1; }

    Mesh control, reference;
    string err;
    if (!MeshIO::LoadObj(o.control, control, err, true)) { cerr << "Control mesh: " << err << "\n"; return 2; }
    if (!MeshIO::LoadObj(o.reference, reference, err, false)) { cerr << "Reference mesh: " << err << "\n"; return 2; }
    cout << "\nControl " << o.control << ": " << control.vertices.size() << " vertices, " << control.triangles.size() << " triangles\n"
         << "Reference " << o.reference << ": " << reference.vertices.size() << " vertices, " << reference.triangles.size() << " triangles\n";

    auto tb = chrono::steady_clock::now();
    BVH bvh(reference);
    double buildS = Seconds(tb);
    auto tm = chrono::steady_clock::now();
    vector<SampleRecord> samples;
    MeshDistanceResult r = MeshDistance::Measure(control, bvh, o.samples, o.exportSamples.empty() ? nullptr : &samples, o.threads);
    double measureS = Seconds(tm);

    cout << setprecision(numeric_limits<double>::max_digits10);
    cout << "\nDistance to the reference mesh, samples " << o.samples << " (" << r.samplesPerMethod << " points per method, "
         << r.degenerate << " degenerate triangles skipped):\n"
         << "  flat:   max " << r.maxFlat << " at triangle " << r.argFlat << " (eta " << r.argFlatEta << ", zeta " << r.argFlatZeta
         << "), mean " << r.meanFlat << "\n"
         << "  nagata: max " << r.maxNagata << " at triangle " << r.argNagata << " (eta " << r.argNagataEta << ", zeta "
         << r.argNagataZeta << "), mean " << r.meanNagata << "\n"
         << "  BVH " << bvh.NodeCount() << " nodes, built in " << buildS << " s; measured in " << measureS << " s\n";

    // Optional: analytic error at the same samples, and the reference mesh's own deviation from the surface.
    bool haveAnalytic = !o.analytic.empty();
    ErrorStats analytic;
    RefinedMax devF, devN;
    ErrorStats devSampled;
    if (haveAnalytic)
    {
        if (reference.normals.size() != reference.vertices.size()) { cerr << "--analytic needs reference normals\n"; return 2; }
        ErrorMetric metric = AnalyticMetric(o.analytic);
        analytic = Evaluator::MeasureError(control, metric, o.samples);
        Evaluator::RefineMax(reference, metric, o.samples, devF, devN);
        devSampled = Evaluator::MeasureError(reference, metric, o.samples);
        cout << "Analytic " << o.analytic << " error at the same samples: flat " << analytic.maxFlat << ", nagata " << analytic.maxNagata << "\n"
             << "Reference's own flat deviation from the " << o.analytic << ": refined " << devF.value << " (sampled " << devSampled.maxFlat << ")\n";
    }

    // Optional: tessellation levels (multiples of N) so that every patch's chord bound is <= chordRel * max Nagata.
    vector<int> levels(control.triangles.size(), o.samples);
    map<int, long long> histogram;
    long long tessTris = 0;
    double worstChord = 0;
    bool haveTess = o.tessPlan || !o.tessellate.empty();
    if (haveTess)
    {
        const double limit = o.chordRel * r.maxNagata;
        for (size_t t = 0; t < control.triangles.size(); ++t)
        {
            const TriangleMax& m = r.perTriangle[t];
            if (m.degenerate) continue;
            long long k = 1;
            while (m.chordM / (6.0 * double(o.samples * k) * double(o.samples * k)) > limit) k++;
            levels[t] = static_cast<int>(o.samples * k);
            histogram[levels[t]]++;
            tessTris += static_cast<long long>(levels[t]) * levels[t];
            worstChord = max(worstChord, m.chordM / (6.0 * double(levels[t]) * double(levels[t])));
        }
        cout << "Tessellation (chord bound <= " << o.chordRel << " x max Nagata = " << limit << "): " << tessTris
             << " Nagata triangles, worst chord bound " << worstChord << "; levels:";
        for (auto& h : histogram) cout << " " << h.first << "x" << h.second;
        cout << "\n";
    }
    long long vF = 0, fF = 0, vN = 0, fN = 0;
    if (!o.tessellate.empty())
    {
        vector<int> flatLevels(control.triangles.size(), o.samples);
        if (!MeshDistance::WriteTessellation(o.tessellate + "_flat.tess", control, 0, flatLevels, &vF, &fF) ||
            !MeshDistance::WriteTessellation(o.tessellate + "_nagata.tess", control, 1, levels, &vN, &fN))
        { cerr << "Failed to write the tessellation\n"; return 1; }
        cout << "Wrote " << o.tessellate << "_flat.tess (" << fF << " triangles) and " << o.tessellate << "_nagata.tess (" << fN << " triangles)\n";
    }

    if (!o.exportSamples.empty())
    {
        ofstream f(o.exportSamples, ios::binary);
        long long written = 0;
        for (const SampleRecord& s : samples)
            if (s.triangle >= 0) { f.write(reinterpret_cast<const char*>(&s), sizeof(s)); written++; }
        if (!f) { cerr << "Failed to write " << o.exportSamples << "\n"; return 1; }
        cout << "Wrote " << written << " sample records to " << o.exportSamples << "\n";
    }

    if (!o.outDir.empty())
    {
        filesystem::create_directories(o.outDir);
        ofstream csv(filesystem::path(o.outDir) / "per_triangle.csv");
        csv << setprecision(numeric_limits<double>::max_digits10);
        csv << "triangle,degenerate,flat_max,flat_eta,flat_zeta,nagata_max,nagata_eta,nagata_zeta,chord_m\n";
        for (size_t t = 0; t < r.perTriangle.size(); ++t)
        {
            const TriangleMax& m = r.perTriangle[t];
            csv << t << "," << (m.degenerate ? 1 : 0) << "," << m.flat << "," << double(m.flatEta) << "," << double(m.flatZeta) << ","
                << m.nagata << "," << double(m.nagataEta) << "," << double(m.nagataZeta) << "," << m.chordM << "\n";
        }
        ofstream j(filesystem::path(o.outDir) / "results.json");
        j << setprecision(numeric_limits<double>::max_digits10);
        j << "{\n  \"mode\": \"mesh\",\n  \"samples\": " << o.samples << ",\n  \"refine\": false,\n"
          << "  \"control\": \"" << Esc(o.control) << "\",\n  \"reference\": \"" << Esc(o.reference) << "\",\n"
          << "  \"control_vertices\": " << control.vertices.size() << ",\n  \"control_triangles\": " << control.triangles.size() << ",\n"
          << "  \"reference_vertices\": " << reference.vertices.size() << ",\n  \"reference_triangles\": " << reference.triangles.size() << ",\n"
          << "  \"bvh_nodes\": " << bvh.NodeCount() << ",\n  \"seconds_build\": " << buildS << ",\n  \"seconds_measure\": " << measureS << ",\n";
        j << "  \"tests\": [\n";
        for (size_t i = 0; i < tests.size(); i++)
            j << "    {\"name\": \"" << tests[i].first << "\", \"passed\": " << (tests[i].second ? "true" : "false") << "}"
              << (i + 1 < tests.size() ? "," : "") << "\n";
        j << "  ],\n  \"convergence\": [],\n";
        j << "  \"mesh_distance\": {\"degenerate\": " << r.degenerate << ", \"samples_per_method\": " << r.samplesPerMethod
          << ", \"max_flat\": " << r.maxFlat << ", \"max_nagata\": " << r.maxNagata << ", \"mean_flat\": " << r.meanFlat
          << ", \"mean_nagata\": " << r.meanNagata
          << ", \"argmax_flat\": {\"triangle\": " << r.argFlat << ", \"eta\": " << double(r.argFlatEta) << ", \"zeta\": " << double(r.argFlatZeta) << "}"
          << ", \"argmax_nagata\": {\"triangle\": " << r.argNagata << ", \"eta\": " << double(r.argNagataEta) << ", \"zeta\": " << double(r.argNagataZeta) << "}}";
        if (haveAnalytic)
            j << ",\n  \"analytic\": {\"surface\": \"" << o.analytic << "\", \"max_flat\": " << analytic.maxFlat << ", \"max_nagata\": "
              << analytic.maxNagata << ", \"reference_deviation_refined\": " << devF.value << ", \"reference_deviation_sampled\": "
              << devSampled.maxFlat << ", \"reference_deviation_argmax_triangle\": " << devF.triangle << "}";
        if (haveTess)
        {
            j << ",\n  \"tessellation\": {\"chord_rel\": " << o.chordRel << ", \"chord_limit\": " << o.chordRel * r.maxNagata
              << ", \"worst_chord_bound\": " << worstChord << ", \"nagata_triangles\": " << tessTris << ", \"flat_level\": " << o.samples
              << ", \"levels\": {";
            bool first = true;
            for (auto& h : histogram) { j << (first ? "" : ", ") << "\"" << h.first << "\": " << h.second; first = false; }
            j << "}";
            if (!o.tessellate.empty())
                j << ", \"flat_file\": \"" << Esc(o.tessellate) << "_flat.tess\", \"flat_vertices\": " << vF << ", \"flat_triangles\": " << fF
                  << ", \"nagata_file\": \"" << Esc(o.tessellate) << "_nagata.tess\", \"nagata_vertices\": " << vN << ", \"nagata_triangles_written\": " << fN;
            j << "}";
        }
        if (!o.exportSamples.empty())
            j << ",\n  \"export_samples\": \"" << Esc(o.exportSamples) << "\"";
        j << ",\n  \"per_triangle_file\": \"per_triangle.csv\"\n}\n";
        if (!j || !csv) { cerr << "Failed to write results in " << o.outDir << "\n"; return 1; }
        cout << "Wrote " << (filesystem::path(o.outDir) / "results.json").string() << "\n";
    }
    cout << "Total " << Seconds(t0) << " s\n";
    return 0;
}
