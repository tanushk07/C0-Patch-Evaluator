#pragma once
// Command-line mode for error against a dense reference mesh (Phase B prep). Used only when a mesh flag is given;
// without one, C0Eval runs the original tests and sweep unchanged.

#include <string>

struct MeshModeOptions
{
    bool active = false;          // any mesh flag seen
    std::string control;          // --control FILE.obj (vertex normals required)
    std::string reference;        // --reference FILE.obj
    std::string outDir;           // --out DIR: results.json and per_triangle.csv
    int samples = 20;             // --samples N
    std::string exportSamples;    // --export-samples FILE: every sample point and distance (SampleRecord, binary)
    std::string analytic;         // --analytic sphere|torus: also the analytic error and the reference's own deviation
    std::string tessellate;       // --tessellate PREFIX: PREFIX_flat.tess and PREFIX_nagata.tess
    bool tessPlan = false;        // --tess-plan: compute tessellation levels and sizes only
    double chordRel = 1e-4;       // --chord-rel R: tessellation chord bound <= R * (Nagata maximum)
    unsigned threads = 0;         // --threads K (0 = all)
    std::string writeSurface;     // --write-mesh sphere|torus RES FILE
    int writeRes = 0;
    std::string writePath;
    bool testsOnly = false;       // --mesh-tests
};

int RunMeshMode(const MeshModeOptions& options);
