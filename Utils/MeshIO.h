#pragma once
// Triangle mesh files for the mesh-distance mode (Phase B prep).
// LoadObj reads "v", "vn" and triangular "f" lines (a, a/t, a//n, a/t/n; 1-based, positive indices). Other lines are
// ignored. A vertex takes the normal its faces name; two different normals for one vertex is an error, so per-vertex
// normals are exactly what the file says. WriteObj writes 17 significant digits, so doubles round-trip exactly.

#include "Mesh.h"
#include <array>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

namespace MeshIO
{
    namespace detail
    {
        inline bool ParseDoubles(const char* s, int n, double* out)
        {
            for (int k = 0; k < n; k++)
            {
                char* end = nullptr;
                out[k] = std::strtod(s, &end);
                if (end == s) return false;
                s = end;
            }
            return true;
        }

        // "a", "a/t", "a//n" or "a/t/n" -> vertex index and normal index (0 when absent), both 1-based.
        inline bool ParseCorner(const std::string& tok, long long& v, long long& n)
        {
            size_t s1 = tok.find('/');
            n = 0;
            try
            {
                size_t used = 0;
                v = std::stoll(tok.substr(0, s1), &used);
                if (used != (s1 == std::string::npos ? tok.size() : s1)) return false;
                if (s1 == std::string::npos) return true;
                size_t s2 = tok.find('/', s1 + 1);
                if (s2 == std::string::npos) return true;            // a/t
                std::string ns = tok.substr(s2 + 1);
                if (ns.empty()) return false;
                n = std::stoll(ns, &used);
                return used == ns.size();
            }
            catch (const std::exception&) { return false; }
        }
    }

    inline bool LoadObj(const std::string& path, Mesh& mesh, std::string& err, bool requireNormals)
    {
        std::ifstream f(path);
        if (!f) { err = "cannot open " + path; return false; }
        mesh = Mesh();
        std::vector<Vector3> vn;
        std::vector<std::array<long long, 6>> faces;   // v0 n0 v1 n1 v2 n2, 1-based, n = 0 when absent
        std::string line;
        long long lineNo = 0;
        while (std::getline(f, line))
        {
            lineNo++;
            if (line.size() < 2) continue;
            const char* s = line.c_str();
            double d[3];
            if (s[0] == 'v' && s[1] == ' ')
            {
                if (!detail::ParseDoubles(s + 2, 3, d)) { err = "bad vertex on line " + std::to_string(lineNo); return false; }
                mesh.vertices.emplace_back(d[0], d[1], d[2]);
            }
            else if (s[0] == 'v' && s[1] == 'n' && line.size() > 2 && s[2] == ' ')
            {
                if (!detail::ParseDoubles(s + 3, 3, d)) { err = "bad normal on line " + std::to_string(lineNo); return false; }
                vn.emplace_back(d[0], d[1], d[2]);
            }
            else if (s[0] == 'f' && s[1] == ' ')
            {
                std::istringstream is(line.substr(2));
                std::vector<std::string> toks;
                std::string t;
                while (is >> t) toks.push_back(t);
                if (toks.size() != 3) { err = "face on line " + std::to_string(lineNo) + " is not a triangle"; return false; }
                std::array<long long, 6> fc{};
                for (int k = 0; k < 3; k++)
                    if (!detail::ParseCorner(toks[k], fc[2 * k], fc[2 * k + 1]))
                    { err = "bad face corner on line " + std::to_string(lineNo); return false; }
                faces.push_back(fc);
            }
        }
        const long long nV = static_cast<long long>(mesh.vertices.size());
        const long long nN = static_cast<long long>(vn.size());
        std::vector<long long> normalOf(mesh.vertices.size(), 0);
        bool anyNormal = false;
        for (const auto& fc : faces)
        {
            Tri tri{};
            int* idx[3] = {&tri.a, &tri.b, &tri.c};
            for (int k = 0; k < 3; k++)
            {
                long long v = fc[2 * k], n = fc[2 * k + 1];
                if (v < 1 || v > nV) { err = "face vertex index out of range"; return false; }
                if (n != 0)
                {
                    if (n < 1 || n > nN) { err = "face normal index out of range"; return false; }
                    long long& have = normalOf[v - 1];
                    if (have != 0 && have != n)
                    {
                        const Vector3 &p = vn[have - 1], &q = vn[n - 1];
                        if (p.x != q.x || p.y != q.y || p.z != q.z) { err = "vertex " + std::to_string(v) + " has two different normals"; return false; }
                    }
                    have = n;
                    anyNormal = true;
                }
                *idx[k] = static_cast<int>(v - 1);
            }
            mesh.triangles.push_back(tri);
        }
        if (requireNormals || anyNormal)
        {
            mesh.normals.assign(mesh.vertices.size(), Vector3());
            for (const Tri& t : mesh.triangles)
                for (int v : {t.a, t.b, t.c})
                {
                    if (normalOf[v] == 0) { err = "vertex " + std::to_string(v + 1) + " has no normal"; return false; }
                    mesh.normals[v] = vn[normalOf[v] - 1];
                }
        }
        if (mesh.triangles.empty()) { err = "no triangles in " + path; return false; }
        return true;
    }

    inline bool WriteObj(const std::string& path, const Mesh& mesh)
    {
        std::ofstream f(path);
        if (!f) return false;
        const bool normals = mesh.normals.size() == mesh.vertices.size();
        f << std::setprecision(std::numeric_limits<double>::max_digits10);
        f << "# " << mesh.vertices.size() << " vertices, " << mesh.triangles.size() << " triangles\n";
        for (const Vector3& v : mesh.vertices) f << "v " << v.x << " " << v.y << " " << v.z << "\n";
        if (normals)
            for (const Vector3& n : mesh.normals) f << "vn " << n.x << " " << n.y << " " << n.z << "\n";
        for (const Tri& t : mesh.triangles)
        {
            if (normals) f << "f " << t.a + 1 << "//" << t.a + 1 << " " << t.b + 1 << "//" << t.b + 1 << " " << t.c + 1 << "//" << t.c + 1 << "\n";
            else f << "f " << t.a + 1 << " " << t.b + 1 << " " << t.c + 1 << "\n";
        }
        return static_cast<bool>(f);
    }
}
