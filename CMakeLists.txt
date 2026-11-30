cmake_minimum_required(VERSION 3.20)

project(c0Evaluator)

set(C0EVAL_SOURCES
        Core/Main.cpp
        Core/Evaluator.cpp
        Core/Evaluator.h
        Core/MeshDistance.cpp
        Core/MeshDistance.h
        Core/MeshMode.cpp
        Core/MeshMode.h
        Tests/MeshTests.h
        Utils/BVH.h
        Utils/MeshIO.h
        Tests/Tests.h
        Utils/Vector3.h
        Utils/MakeSphereMesh.h
        Utils/MakeTorusMesh.h
        Utils/Mesh.h
        Utils/ErrorStats.h
)

set(C0EVAL_DOCS
        README.md
        Docs/comparison.png
        Docs/Notes.md
        Docs/Verification.md
        Docs/edge_curve.svg
        Docs/param_triangle.svg
        Docs/torus_metric.svg
        Docs/validation_closure.svg
        Docs/validation_scale.svg
        Docs/validation_singular.svg
)

add_executable(C0Eval ${C0EVAL_SOURCES})

add_custom_target(C0EvalDocs SOURCES ${C0EVAL_DOCS})

source_group(TREE ${CMAKE_CURRENT_SOURCE_DIR} FILES
        ${C0EVAL_SOURCES}
        ${C0EVAL_DOCS}
)

target_compile_features(C0Eval PRIVATE cxx_std_17)

find_package(Threads REQUIRED)
target_link_libraries(C0Eval PRIVATE Threads::Threads)

target_include_directories(C0Eval PRIVATE
        Core
        Utils
        Docs
        Tests
)
