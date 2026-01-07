#include "functions.hpp"

using namespace mfem;
void Maxwellian(real_t vr, real_t vz, real_t &fM)
{
    fM = 1.0 / std::pow(M_PI, 1.5) * std::exp(-(vr * vr + vz * vz));
}

void sp(real_t vr, real_t vz, real_t &value)
{
    Maxwellian(vr, vz, value);
    value *= vz;
}

void sa(real_t vr, real_t vz, real_t &value)
{
    Maxwellian(vr, vz, value);
    value *= (vz * (vz * vz + vr * vr - 2.5));
}

real_t boundary_condition(const Vector &x)
{
    return 0.0;
}