#pragma once
// Point-to-triangle-mesh distance in double (Phase B prep).
// ClosestPointOnTriangle: Ericson, Real-Time Collision Detection (2005), section 5.1.5 (Voronoi regions of the triangle).
// BVH: a binary tree of axis-aligned bounding boxes over the triangles (median split of centroids along the longest
// axis, at most 4 triangles per leaf). Nearest() visits the nearer child first and skips any box farther than the best
// distance found so far, so a query checks only triangles near the point. Ties go to the lower triangle index.

#include "Mesh.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>

inline Vector3 ClosestPointOnSegment(const Vector3& p, const Vector3& a, const Vector3& b)
{
    Vector3 ab = b - a;
    double len2 = ab.dot(ab);
    if (len2 <= 0.0) return a;
    double t = std::max(0.0, std::min(1.0, (p - a).dot(ab) / len2));
    return a + ab * t;
}

inline Vector3 ClosestPointOnTriangle(const Vector3& p, const Vector3& a, const Vector3& b, const Vector3& c)
{
    Vector3 ab = b - a, ac = c - a, ap = p - a;
    double d1 = ab.dot(ap), d2 = ac.dot(ap);
    if (d1 <= 0.0 && d2 <= 0.0) return a;                                   // vertex region a

    Vector3 bp = p - b;
    double d3 = ab.dot(bp), d4 = ac.dot(bp);
    if (d3 >= 0.0 && d4 <= d3) return b;                                    // vertex region b

    double vc = d1 * d4 - d3 * d2;
    if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0)                                // edge region ab
        return a + ab * (d1 / (d1 - d3));

    Vector3 cp = p - c;
    double d5 = ab.dot(cp), d6 = ac.dot(cp);
    if (d6 >= 0.0 && d5 <= d6) return c;                                    // vertex region c

    double vb = d5 * d2 - d1 * d6;
    if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0)                                // edge region ac
        return a + ac * (d2 / (d2 - d6));

    double va = d3 * d6 - d5 * d4;
    if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0)                  // edge region bc
        return b + (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6)));

    double sum = va + vb + vc;                                              // face region
    if (!(sum > 0.0) || !std::isfinite(sum))
    {
        // Degenerate (collinear) triangle: the nearest of the three edges.
        Vector3 q[3] = {ClosestPointOnSegment(p, a, b), ClosestPointOnSegment(p, b, c), ClosestPointOnSegment(p, a, c)};
        int k = 0;
        for (int i = 1; i < 3; i++) if ((p - q[i]).dot(p - q[i]) < (p - q[k]).dot(p - q[k])) k = i;
        return q[k];
    }
    double v = vb / sum, w = vc / sum;
    return a + ab * v + ac * w;
}

struct ClosestHit
{
    double dist2 = std::numeric_limits<double>::infinity();
    long long triangle = -1;
    Vector3 point;
    double Distance() const { return std::sqrt(dist2); }
};

class BVH
{
public:
    explicit BVH(const Mesh& m) : mesh(m)
    {
        const size_t n = mesh.triangles.size();
        order.resize(n);
        std::iota(order.begin(), order.end(), 0);
        centroid.resize(n);
        for (size_t i = 0; i < n; i++)
        {
            const Tri& t = mesh.triangles[i];
            centroid[i] = (mesh.vertices[t.a] + mesh.vertices[t.b] + mesh.vertices[t.c]) / 3.0;
        }
        nodes.reserve(n > 0 ? 2 * n / kLeaf + 2 : 1);
        if (n > 0) Build(0, static_cast<int>(n));
    }

    size_t NodeCount() const { return nodes.size(); }

    ClosestHit Nearest(const Vector3& p) const
    {
        ClosestHit best;
        if (nodes.empty()) return best;
        int stack[128];
        int top = 0;
        stack[top++] = 0;
        while (top > 0)
        {
            const Node& node = nodes[stack[--top]];
            if (BoxDist2(node, p) > best.dist2) continue;
            if (node.left < 0)
            {
                for (int k = node.start; k < node.start + node.count; k++)
                {
                    const Tri& t = mesh.triangles[order[k]];
                    Vector3 q = ClosestPointOnTriangle(p, mesh.vertices[t.a], mesh.vertices[t.b], mesh.vertices[t.c]);
                    Vector3 d = p - q;
                    double d2 = d.dot(d);
                    if (d2 < best.dist2 || (d2 == best.dist2 && order[k] < best.triangle))
                    {
                        best.dist2 = d2;
                        best.triangle = order[k];
                        best.point = q;
                    }
                }
                continue;
            }
            double dl = BoxDist2(nodes[node.left], p), dr = BoxDist2(nodes[node.right], p);
            int nearChild = dl <= dr ? node.left : node.right;
            int farChild = dl <= dr ? node.right : node.left;
            double dFar = dl <= dr ? dr : dl;
            if (dFar <= best.dist2) stack[top++] = farChild;
            stack[top++] = nearChild;
        }
        return best;
    }

private:
    static constexpr int kLeaf = 4;
    struct Node
    {
        double lo[3], hi[3];
        int left = -1, right = -1;
        int start = 0, count = 0;
    };
    const Mesh& mesh;
    std::vector<Node> nodes;
    std::vector<int> order;
    std::vector<Vector3> centroid;

    static double Axis(const Vector3& v, int a) { return a == 0 ? v.x : (a == 1 ? v.y : v.z); }

    static double BoxDist2(const Node& n, const Vector3& p)
    {
        double d2 = 0;
        for (int a = 0; a < 3; a++)
        {
            double x = Axis(p, a);
            double d = x < n.lo[a] ? n.lo[a] - x : (x > n.hi[a] ? x - n.hi[a] : 0.0);
            d2 += d * d;
        }
        return d2;
    }

    int Build(int start, int count)
    {
        int id = static_cast<int>(nodes.size());
        nodes.emplace_back();
        double lo[3] = {std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity()};
        double hi[3] = {-lo[0], -lo[1], -lo[2]};
        double clo[3] = {lo[0], lo[1], lo[2]}, chi[3] = {hi[0], hi[1], hi[2]};
        for (int k = start; k < start + count; k++)
        {
            const Tri& t = mesh.triangles[order[k]];
            for (int v : {t.a, t.b, t.c})
                for (int a = 0; a < 3; a++)
                {
                    lo[a] = std::min(lo[a], Axis(mesh.vertices[v], a));
                    hi[a] = std::max(hi[a], Axis(mesh.vertices[v], a));
                }
            for (int a = 0; a < 3; a++)
            {
                clo[a] = std::min(clo[a], Axis(centroid[order[k]], a));
                chi[a] = std::max(chi[a], Axis(centroid[order[k]], a));
            }
        }
        for (int a = 0; a < 3; a++) { nodes[id].lo[a] = lo[a]; nodes[id].hi[a] = hi[a]; }
        if (count <= kLeaf)
        {
            nodes[id].start = start;
            nodes[id].count = count;
            return id;
        }
        int axis = 0;
        for (int a = 1; a < 3; a++) if (chi[a] - clo[a] > chi[axis] - clo[axis]) axis = a;
        int mid = start + count / 2;
        std::nth_element(order.begin() + start, order.begin() + mid, order.begin() + start + count,
                         [&](int x, int y) {
                             double cx = Axis(centroid[x], axis), cy = Axis(centroid[y], axis);
                             return cx < cy || (cx == cy && x < y);
                         });
        int l = Build(start, mid - start);
        int r = Build(mid, start + count - mid);
        nodes[id].left = l;
        nodes[id].right = r;
        return id;
    }
};
