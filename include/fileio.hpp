#pragma once

#include "mfem.hpp"

#include "spatiovelmesh.hpp"
#include "yaml-cpp/yaml.h"

using namespace mfem;

/*

*/
class FileIO
{
public:
    FileIO(YAML::Node &config);
    ~FileIO();

    void Initialize(Mesh *mesh, FiniteElementSpace *fes);
    void RegisterField(const std::string &field_name, GridFunction *gf);
    void SaveStep(int step, real_t time);

private:
    ParaViewDataCollection *pd;
};