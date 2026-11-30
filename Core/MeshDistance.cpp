#include "MeshDistance.h"
#include "Evaluator.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <thread>

using namespace std;

namespace
{
    // Largest |d^2 x / ds^2| of the patch along the three edge directions of the (eta, zeta) tessellation grid:
    // (1, 0) -> 2 c20, (0, 1) -> 2 c02, (1, -1) -> 2 (c20 - c11 + c02). A grid triangle of size 1/L then lies within
    // M / (6 L^2) of the patch (quadratic interpolation error, sum of lambda_i lambda_j <= 1/3).
    double ChordM(const coefficients& c)
    {
        double a = (c.c20 * 2.0).length(), b = (c.c02 * 2.0).length(), d = ((c.c20 - c.c11 + c.c02) * 2.0).length();
        return max(a, max(b, d));
    }

    void MeasureRange(const Mesh& control, const BVH& reference, int N, size_t begin, size_t end,
                      vector<TriangleMax>& out, vector<double>& sumF, vector<double>& sumN, vector<SampleRecord>* samples)
    {
        const long long S = static_cast<long long>(N + 1) * (N + 2) / 2;
        for (size_t t = begin; t < end; ++t)
        {
            const Tri& T = control.triangles[t];
            TriangleMax& m = out[t];
            if (Evaluator::IsDegenerate(control, T))
            {
                m.degenerate = true;
                if (samples)
                    for (long long k = 0; k < 2 * S; k++) (*samples)[t * 2 * S + k] = SampleRecord{0, 0, 0, 0, -1, 0, 0};
                continue;
            }
            vector<Vector3> verts = {control.vertices[T.a], control.vertices[T.b], control.vertices[T.c]};
            vector<Vector3> norms = {control.normals[T.a], control.normals[T.b], control.normals[T.c]};
            coefficients c = Evaluator::MakeCoefficients(verts, norms);
            m.chordM = ChordM(c);
            double bestF = -1, bestN = -1, sf = 0, sn = 0;
            int k = 0;
            for (int j = 0; j <= N; j++)                       // same loops, order and float parameters as MeasureError
            {
                float zeta = static_cast<float>(j) / N;
                for (int i = 0; i <= j; i++, k++)
                {
                    float eta = static_cast<float>(i) / N;
                    Vector3 pF = Evaluator::EvalFlat(verts, eta, zeta);
                    Vector3 pN = Evaluator::EvalPatch(c, eta, zeta);
                    double dF = reference.Nearest(pF).Distance();
                    double dN = reference.Nearest(pN).Distance();
                    sf += dF;
                    sn += dN;
                    if (dF > bestF) { bestF = dF; m.flatEta = eta; m.flatZeta = zeta; }
                    if (dN > bestN) { bestN = dN; m.nagataEta = eta; m.nagataZeta = zeta; }
                    if (samples)
                    {
                        (*samples)[t * 2 * S + k] = SampleRecord{pF.x, pF.y, pF.z, dF, static_cast<long long>(t), 0, k};
                        (*samples)[t * 2 * S + S + k] = SampleRecord{pN.x, pN.y, pN.z, dN, static_cast<long long>(t), 1, k};
                    }
                }
            }
            m.flat = bestF;
            m.nagata = bestN;
            sumF[t] = sf;
            sumN[t] = sn;
        }
    }
}

MeshDistanceResult MeshDistance::Measure(const Mesh& control, const BVH& reference, int N, vector<SampleRecord>* samples,
                                         unsigned threads)
{
    const size_t nT = control.triangles.size();
    const long long S = static_cast<long long>(N + 1) * (N + 2) / 2;
    MeshDistanceResult r;
    r.perTriangle.assign(nT, TriangleMax());
    vector<double> sumF(nT, 0.0), sumN(nT, 0.0);
    if (samples) samples->assign(nT * 2 * S, SampleRecord{});

    if (threads == 0) threads = max(1u, thread::hardware_concurrency());
    threads = static_cast<unsigned>(min<size_t>(threads, max<size_t>(1, nT)));
    vector<thread> pool;
    for (unsigned w = 0; w < threads; w++)
    {
        size_t b = nT * w / threads, e = nT * (w + 1) / threads;
        pool.emplace_back(MeasureRange, cref(control), cref(reference), N, b, e, ref(r.perTriangle), ref(sumF), ref(sumN), samples);
    }
    for (thread& th : pool) th.join();

    // Reduce in triangle order, so the result does not depend on the thread count (first maximum wins ties).
    double totalF = 0, totalN = 0;
    long long used = 0;
    for (size_t t = 0; t < nT; ++t)
    {
        const TriangleMax& m = r.perTriangle[t];
        if (m.degenerate) { r.degenerate++; continue; }
        used++;
        totalF += sumF[t];
        totalN += sumN[t];
        if (m.flat > r.maxFlat || r.argFlat < 0) { r.maxFlat = m.flat; r.argFlat = static_cast<long long>(t); r.argFlatEta = m.flatEta; r.argFlatZeta = m.flatZeta; }
        if (m.nagata > r.maxNagata || r.argNagata < 0) { r.maxNagata = m.nagata; r.argNagata = static_cast<long long>(t); r.argNagataEta = m.nagataEta; r.argNagataZeta = m.nagataZeta; }
    }
    r.samplesPerMethod = used * S;
    r.meanFlat = used ? totalF / static_cast<double>(used * S) : 0;
    r.meanNagata = used ? totalN / static_cast<double>(used * S) : 0;
    return r;
}

bool MeshDistance::WriteTessellation(const string& path, const Mesh& control, int method, const vector<int>& levels,
                                     long long* vertexCount, long long* triangleCount)
{
    long long nV = 0, nF = 0;
    for (size_t t = 0; t < control.triangles.size(); ++t)
    {
        if (Evaluator::IsDegenerate(control, control.triangles[t])) continue;
        long long L = levels[t];
        nV += (L + 1) * (L + 2) / 2;
        nF += L * L;
    }
    if (nV > INT32_MAX) return false;                  // corners are int32
    ofstream f(path, ios::binary);
    if (!f) return false;
    const char magic[8] = {'T', 'E', 'S', 'S', '1', 0, 0, 0};
    f.write(magic, 8);
    f.write(reinterpret_cast<const char*>(&nV), 8);
    f.write(reinterpret_cast<const char*>(&nF), 8);
    // vertices
    for (size_t t = 0; t < control.triangles.size(); ++t)
    {
        const Tri& T = control.triangles[t];
        if (Evaluator::IsDegenerate(control, T)) continue;
        vector<Vector3> verts = {control.vertices[T.a], control.vertices[T.b], control.vertices[T.c]};
        coefficients c;
        if (method == 1)
        {
            vector<Vector3> norms = {control.normals[T.a], control.normals[T.b], control.normals[T.c]};
            c = Evaluator::MakeCoefficients(verts, norms);
        }
        const int L = levels[t];
        vector<double> buf;
        buf.reserve(static_cast<size_t>(L + 1) * (L + 2) / 2 * 3);
        for (int j = 0; j <= L; j++)
        {
            float zeta = static_cast<float>(j) / L;
            for (int i = 0; i <= j; i++)
            {
                float eta = static_cast<float>(i) / L;
                Vector3 p = method == 1 ? Evaluator::EvalPatch(c, eta, zeta) : Evaluator::EvalFlat(verts, eta, zeta);
                buf.push_back(p.x); buf.push_back(p.y); buf.push_back(p.z);
            }
        }
        f.write(reinterpret_cast<const char*>(buf.data()), static_cast<streamsize>(buf.size() * sizeof(double)));
    }
    // triangles: grid row j holds j + 1 vertices; same two triangles per cell as WriteNagataErrorObj
    long long base = 0;
    for (size_t t = 0; t < control.triangles.size(); ++t)
    {
        if (Evaluator::IsDegenerate(control, control.triangles[t])) continue;
        const int L = levels[t];
        auto id = [&](int j, int i) { return static_cast<int32_t>(base + static_cast<long long>(j) * (j + 1) / 2 + i); };
        vector<int32_t> buf;
        buf.reserve(static_cast<size_t>(L) * L * 3);
        for (int j = 1; j <= L; j++)
            for (int i = 0; i < j; i++)
            {
                int32_t A = id(j, i), B = id(j - 1, i), C = id(j, i + 1);
                buf.push_back(A); buf.push_back(C); buf.push_back(B);
                if (i < j - 1)
                {
                    int32_t D = id(j - 1, i + 1);
                    buf.push_back(B); buf.push_back(C); buf.push_back(D);
                }
            }
        f.write(reinterpret_cast<const char*>(buf.data()), static_cast<streamsize>(buf.size() * sizeof(int32_t)));
        base += static_cast<long long>(L + 1) * (L + 2) / 2;
    }
    if (vertexCount) *vertexCount = nV;
    if (triangleCount) *triangleCount = nF;
    return static_cast<bool>(f);
}
