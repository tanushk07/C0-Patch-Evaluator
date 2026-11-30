#pragma once
// Tests for the mesh-distance mode (Phase B prep). Each prints one line per check and returns pass/fail.
// Run with --mesh-tests, and before every --control measurement.

#include "Evaluator.h"
#include "MeshDistance.h"
#include "MeshIO.h"
#include "BVH.h"
#include "ErrorStats.h"
#include "MakeSphereMesh.h"
#include "MakeTorusMesh.h"
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <vector>

class MeshTests
{
public:
    // M1: closest point on a triangle, one query point in each of the 7 Voronoi regions, against closed forms.
    static bool M1_ClosestPointRegions()
    {
        std::cout << "\nTest M1: closest point on a triangle (7 regions)\n";
        Vector3 a(0, 0, 0), b(1, 0, 0), c(0, 1, 0);
        struct Case { const char* region; Vector3 p; double expect; };
        const Case cases[] = {
            {"face",    Vector3(0.2, 0.3, 0.7),   0.7},
            {"vertex a", Vector3(-1, -1, 0.5),    std::sqrt(2.25)},
            {"vertex b", Vector3(2, -1, 0),       std::sqrt(2.0)},
            {"vertex c", Vector3(-1, 2, 0.3),     std::sqrt(2.09)},
            {"edge ab", Vector3(0.5, -1, 0.5),    std::sqrt(1.25)},
            {"edge ac", Vector3(-1, 0.5, -0.3),   std::sqrt(1.09)},
            {"edge bc", Vector3(1, 1, 0.4),       std::sqrt(0.5 + 0.16)},
        };
        bool ok = true;
        for (const Case& k : cases)
        {
            Vector3 q = ClosestPointOnTriangle(k.p, a, b, c);
            double d = (k.p - q).length();
            bool pass = std::abs(d - k.expect) <= 1e-14;
            ok &= pass;
            std::cout << "  " << k.region << ": distance " << d << ", expected " << k.expect << "  " << (pass ? "PASS" : "FAIL") << "\n";
        }
        return ok;
    }

    // M2: BVH nearest distance equals a brute-force search over every triangle, bit for bit, at 3000 random points.
    static bool M2_BvhMatchesBruteForce()
    {
        std::cout << "\nTest M2: BVH against brute force\n";
        Mesh torus;
        MakeTorusMesh(5.0, 3.0, 24, 12, torus);
        BVH bvh(torus);
        std::mt19937 gen(7);
        auto u = [&gen]() { return gen() / 4294967296.0; };
        int mismatches = 0;
        const int n = 3000;
        for (int k = 0; k < n; k++)
        {
            Vector3 p(-10 + 20 * u(), -10 + 20 * u(), -5 + 10 * u());
            double brute = std::numeric_limits<double>::infinity();
            for (const Tri& t : torus.triangles)
            {
                Vector3 q = ClosestPointOnTriangle(p, torus.vertices[t.a], torus.vertices[t.b], torus.vertices[t.c]);
                brute = std::min(brute, (p - q).dot(p - q));
            }
            if (bvh.Nearest(p).dist2 != brute) mismatches++;
        }
        bool ok = mismatches == 0;
        std::cout << "  " << n << " points, " << torus.triangles.size() << " triangles, " << bvh.NodeCount()
                  << " nodes: " << mismatches << " mismatches  " << (ok ? "PASS" : "FAIL") << "\n";
        return ok;
    }

    // M3: OBJ write then read gives the same vertices, normals and triangles bit for bit; bad files are refused.
    static bool M3_ObjRoundTrip()
    {
        std::cout << "\nTest M3: OBJ round trip and refusals\n";
        namespace fs = std::filesystem;
        fs::path dir = fs::temp_directory_path() / ("c0eval-m3-" + std::to_string(std::random_device{}()));
        fs::create_directories(dir);
        Mesh torus, back;
        MakeTorusMesh(5.0, 3.0, 8, 6, torus);
        std::string err;
        bool wrote = MeshIO::WriteObj((dir / "t.obj").string(), torus);
        bool read = MeshIO::LoadObj((dir / "t.obj").string(), back, err, true);
        bool same = wrote && read && back.vertices.size() == torus.vertices.size() && back.normals.size() == torus.normals.size()
                    && back.triangles.size() == torus.triangles.size();
        for (size_t i = 0; same && i < torus.vertices.size(); i++)
        {
            const Vector3 &p = torus.vertices[i], &q = back.vertices[i], &n = torus.normals[i], &m = back.normals[i];
            same = p.x == q.x && p.y == q.y && p.z == q.z && n.x == m.x && n.y == m.y && n.z == m.z;
        }
        for (size_t i = 0; same && i < torus.triangles.size(); i++)
            same = torus.triangles[i].a == back.triangles[i].a && torus.triangles[i].b == back.triangles[i].b
                   && torus.triangles[i].c == back.triangles[i].c;
        std::cout << "  round trip: " << (same ? "identical" : "DIFFERENT") << (err.empty() ? "" : " (" + err + ")") << "\n";

        auto refuses = [&](const char* name, const char* text) {
            std::ofstream((dir / name).string()) << text;
            Mesh m;
            std::string e;
            bool r = !MeshIO::LoadObj((dir / name).string(), m, e, true);
            std::cout << "  " << name << ": " << (r ? "refused (" + e + ")" : "ACCEPTED") << "\n";
            return r;
        };
        bool r1 = refuses("two-normals.obj", "v 0 0 0\nv 1 0 0\nv 0 1 0\nv 1 1 0\nvn 0 0 1\nvn 0 1 0\n"
                                             "f 1//1 2//1 3//1\nf 2//2 4//1 3//1\n");
        bool r2 = refuses("out-of-range.obj", "v 0 0 0\nv 1 0 0\nv 0 1 0\nvn 0 0 1\nf 1//1 2//1 4//1\n");
        bool r3 = refuses("no-normals.obj", "v 0 0 0\nv 1 0 0\nv 0 1 0\nf 1 2 3\n");
        bool r4 = refuses("quad.obj", "v 0 0 0\nv 1 0 0\nv 0 1 0\nv 1 1 0\nvn 0 0 1\nf 1//1 2//1 4//1 3//1\n");
        fs::remove_all(dir);
        bool ok = same && r1 && r2 && r3 && r4;
        std::cout << "  " << (ok ? "PASS" : "FAIL") << "\n";
        return ok;
    }

    // M4: a mesh measured against itself: every flat sample lies on a reference triangle, so its distance is ~0.
    static bool M4_SelfDistanceFlatZero()
    {
        std::cout << "\nTest M4: flat distance of a mesh to itself\n";
        Mesh torus;
        MakeTorusMesh(5.0, 3.0, 12, 8, torus);
        BVH bvh(torus);
        MeshDistanceResult r = MeshDistance::Measure(torus, bvh, 20);
        const double diag = std::sqrt(16.0 * 16.0 * 2 + 6.0 * 6.0);
        bool ok = r.maxFlat <= 1e-12 * diag && r.maxNagata > 1e-3;
        std::cout << "  max flat " << r.maxFlat << " (limit " << 1e-12 * diag << "), max Nagata " << r.maxNagata
                  << " (must be > 1e-3)  " << (ok ? "PASS" : "FAIL") << "\n";
        return ok;
    }

    // M5: reference = the plane z = 0 (two big triangles); every sample's distance must be |z| of its own point.
    static bool M5_PlaneKnownAnswer()
    {
        std::cout << "\nTest M5: distance to a plane equals |z| at every sample\n";
        Mesh plane;
        plane.vertices = {Vector3(-10, -10, 0), Vector3(10, -10, 0), Vector3(10, 10, 0), Vector3(-10, 10, 0)};
        plane.triangles = {{0, 1, 2}, {0, 2, 3}};
        Mesh control;
        control.vertices = {Vector3(0, 0, 0.25), Vector3(1, 0, 0.5), Vector3(0.2, 1, 0.75)};
        control.normals = {Vector3(0, 0, 1), Vector3(0.3, 0, 1).normalize(), Vector3(0, -0.4, 1).normalize()};
        control.triangles = {{0, 1, 2}};
        BVH bvh(plane);
        std::vector<SampleRecord> s;
        MeshDistanceResult r = MeshDistance::Measure(control, bvh, 20, &s);
        double worst = 0;
        for (const SampleRecord& x : s) worst = std::max(worst, std::abs(x.distance - std::abs(x.z)));
        bool ok = s.size() == 2 * 231 && worst <= 1e-15 && r.maxFlat == 0.75;
        std::cout << "  " << s.size() << " samples, worst |distance - |z|| " << worst << ", max flat " << r.maxFlat
                  << " (expected 0.75)  " << (ok ? "PASS" : "FAIL") << "\n";
        return ok;
    }

    // M6: coarse sphere against a dense sphere mesh: the mesh-distance maximum is within the dense mesh's own deviation
    // from the true sphere of the analytic maximum (both flat and Nagata).
    static bool M6_SphereAgainstDenseMesh()
    {
        std::cout << "\nTest M6: sphere 8 against a sphere-64 reference mesh\n";
        Mesh coarse, dense;
        MakeSphereMesh(1.0, 8, 8, coarse);
        MakeSphereMesh(1.0, 64, 64, dense);
        ErrorMetric sphereError = [](Vector3 p) { return std::abs(p.length() - 1.0); };
        BVH bvh(dense);
        MeshDistanceResult r = MeshDistance::Measure(coarse, bvh, 20);
        ErrorStats a = Evaluator::MeasureError(coarse, sphereError, 20);
        RefinedMax devF, devN;
        Evaluator::RefineMax(dense, sphereError, 20, devF, devN);
        double dF = std::abs(r.maxFlat - a.maxFlat), dN = std::abs(r.maxNagata - a.maxNagata);
        bool ok = dF <= devF.value && dN <= devF.value && devF.value > 0;
        std::cout << "  flat: mesh " << r.maxFlat << ", analytic " << a.maxFlat << ", |diff| " << dF << "\n"
                  << "  nagata: mesh " << r.maxNagata << ", analytic " << a.maxNagata << ", |diff| " << dN << "\n"
                  << "  reference deviation " << devF.value << "  " << (ok ? "PASS" : "FAIL") << "\n";
        return ok;
    }
};
