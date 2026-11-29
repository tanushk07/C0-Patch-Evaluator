#pragma once
#include "Evaluator.h"
#include "Mesh.h"
#include <random>

class MakeTorusMesh
{
public:
    static int id(int i, int j,int Nu,int Nv) {
        return ((i + Nu) % Nu) * Nv + ((j + Nv) % Nv);
    }
    // jitter > 0 perturbs each vertex's angles by up to jitter * spacing; jitter == 0 runs exactly the unperturbed code.
    MakeTorusMesh(double CenterLineRadius, double TubeRadius, int majorSegments, int minorSegments, Mesh &TorusMesh, double jitter = 0.0, unsigned seed = 1)
    {
        std::mt19937 gen(seed);
        auto uniform = [&gen]() { return gen() / 4294967296.0; };
		if (majorSegments < 3 || minorSegments < 3) return;
        
        const long long n = majorSegments * minorSegments;
        TorusMesh.vertices.resize(n);
        TorusMesh.normals.resize(n);
        for (int i = 0; i < majorSegments; ++i)
        {
            double theta = 2.0 * pi * static_cast<double>(i) / majorSegments;
            
            double ct = std::cos (theta);
            double st = std::sin (theta);
            for (int j = 0; j < minorSegments; ++j)
            {
                double phi = 2.0 * pi * static_cast<double>(j) / minorSegments;
                if (jitter > 0.0)
                {
                    double u1 = uniform(), u2 = uniform();
                    theta = 2.0 * pi * static_cast<double>(i) / majorSegments + (2.0 * u1 - 1.0) * jitter * (2.0 * pi / majorSegments);
                    ct = std::cos (theta);
                    st = std::sin (theta);
                    phi = 2.0 * pi * static_cast<double>(j) / minorSegments + (2.0 * u2 - 1.0) * jitter * (2.0 * pi / minorSegments);
                }
                double cp = std::cos (phi);
                double sp = std::sin (phi);
                double rho = CenterLineRadius + TubeRadius*cp;
                Vector3 p = {rho* ct,rho*st,TubeRadius*sp};
                Vector3 n = {cp*ct,cp*st,sp};
                int ids = id(i,j,majorSegments,minorSegments);
                TorusMesh.vertices[ids] = p;
                TorusMesh.normals[ids] = n;
            }
        }
        
        for (int j = 0; j < majorSegments; ++j)
        {
            for (int i = 0; i < minorSegments; ++i)
            {                
                int i0 = id(j,i,majorSegments,minorSegments);
                int i1 = id(j+1,i,majorSegments,minorSegments);
                int i2 = id(j,i+1,majorSegments,minorSegments);
                int i3 = id(j+1,i+1,majorSegments,minorSegments);
                
                TorusMesh.triangles.push_back({i0,i1,i2});
                TorusMesh.triangles.push_back({i1,i3,i2});
            }
        }
    }
};
