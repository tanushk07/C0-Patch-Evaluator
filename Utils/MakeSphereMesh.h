#pragma once

#include "Vector3.h"
#include "Mesh.h"
#include "Evaluator.h"
#include <random>
using namespace std;

class MakeSphereMesh
{
public:
    
    // jitter > 0 perturbs each ring vertex's angles by up to jitter * spacing (poles stay fixed).
    // jitter == 0 runs exactly the unperturbed code.
    MakeSphereMesh(float radius, int rings, int sectors,Mesh &sphereMesh, double jitter = 0.0, unsigned seed = 1)
    {
        std::mt19937 gen(seed);
        auto uniform = [&gen]() { return gen() / 4294967296.0; };
        if (rings < 2 || sectors < 3) return;
        
        auto idx = [sectors](int r, int j) {
            return 1 + (r - 1) * sectors + ((j % sectors) + sectors) % sectors;
        };
        const int northPole = 0;
        const int southPole = 1 + (rings - 1) * sectors;
        sphereMesh.vertices.push_back({0.0f, 0.0f, radius});
        sphereMesh.normals.push_back({0.0f, 0.0f, 1.0f});
        
        for (int r = 1; r <= rings-1; ++r)
        {
            double theta = pi * static_cast<float>(r) / rings;
            float st = std::sin(theta), ct = std::cos(theta);
            for (int j = 0; j < sectors; ++j)
            {
                float phi = 2.0f * pi * j / sectors;
                if (jitter > 0.0)
                {
                    double u1 = uniform(), u2 = uniform();
                    double thetaJ = pi * static_cast<float>(r) / rings + (2.0 * u1 - 1.0) * jitter * (pi / rings);
                    st = std::sin(thetaJ);
                    ct = std::cos(thetaJ);
                    phi = 2.0f * pi * j / sectors + (2.0 * u2 - 1.0) * jitter * (2.0 * pi / sectors);
                }
                float x = radius * st * std::cos(phi);
                float y = radius * st * std::sin(phi);
                float z = radius * ct;

                Vector3 p = {x, y, z};
                sphereMesh.vertices.push_back(p);
                sphereMesh.normals.push_back(p.normalize());
            }
        }
        sphereMesh.vertices.push_back({0.0f, 0.0f, -radius});
        sphereMesh.normals.push_back({0.0f, 0.0f, -1.0f});
        
        for (int j = 0; j < sectors; ++j)
            sphereMesh.triangles.push_back({northPole, idx(1, j), idx(1, j + 1)});
        
        for (int r = 1; r <= rings - 2; ++r)
        {
            for (int j = 0; j < sectors; ++j)
            {
                int a = idx(r,     j);
                int b = idx(r,     j + 1);
                int c = idx(r + 1, j);
                int d = idx(r + 1, j + 1);
                sphereMesh.triangles.push_back({a, c, b});
                sphereMesh.triangles.push_back({b, c, d});
            }
        }
        
        for (int j = 0; j < sectors; ++j)
            sphereMesh.triangles.push_back({southPole, idx(rings - 1, j + 1), idx(rings - 1, j)});
    }

};
