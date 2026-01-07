#pragma once

#include "mfem.hpp"

using namespace mfem;
void Maxwellian(real_t vr, real_t vz, real_t &fM);

void sp(real_t vr, real_t vz, real_t &value);

void sa(real_t vr, real_t vz, real_t &value);

real_t boundary_condition(const Vector &x);
