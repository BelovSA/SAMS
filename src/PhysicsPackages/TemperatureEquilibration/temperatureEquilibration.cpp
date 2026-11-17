/*
 *    Copyright 2025 SAMS Team
   Licensed under the Apache License, Version 2.0 (the "License");
   you may not use this file except in compliance with the License.
   You may obtain a copy of the License at

       http://www.apache.org/licenses/LICENSE-2.0

   Unless required by applicable law or agreed to in writing, software
   distributed under the License is distributed on an "AS IS" BASIS,
   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
   See the License for the specific language governing permissions and
   limitations under the License.
*/
#include "TemperatureEquilibration/temperatureEquilibration.h"

namespace LARE
{

    template <typename T_EOS>
    void TemperatureEquilibration<T_EOS>::getVariables(SAMS::harness &harness, simulationData &data, equilibrationData &eq)
    {
        if (eq.enabled && !isSI(data.mu0))
            harness.MPIManager.abort("TemperatureEquilibration needs LARE3D in SI units (mu0 = mu0_si); this problem sets mu0 = "
                                     + std::to_string(data.mu0));
    }

    template <typename T_EOS>
    void TemperatureEquilibration<T_EOS>::endOfTimestep(SAMS::harness &harness, simulationData &data, equilibrationData &eq)
    {
        if (!eq.enabled)
            return;
        equilibrate(harness, data, eq, data.dt);
    }

    template <typename T_EOS>
    void TemperatureEquilibration<T_EOS>::equilibrate(SAMS::harness &harness, simulationData &data, const equilibrationData &eq, T_dataType dt)
    {
        const T_dataType tfac = temperaturePerEnergy(data.gas_gamma, data.mf); // T [K] = tfac * e [J/kg]
        const T_dataType Z = eq.chargeState;
        const T_dataType mi = data.mf * mh_si; // ion mass [kg]
        const T_dataType tFloor = eq.minTemperatureK;
        const T_dataType tiny = std::numeric_limits<T_dataType>::min();

        const T_dataType pi = M_PI;
        // 3 m_e m_i eps0^2 sqrt(2 pi^3 k_B^3) / q_e^4
        const T_dataType tauConst = 3.0 * me_si * mi * ep0_si * ep0_si
            * std::sqrt(2.0 * pi * pi * pi * kb_si * kb_si * kb_si) / (qe_si * qe_si * qe_si * qe_si);
        const T_dataType lnL = eq.coulomb_log;
        const T_dataType me = me_si;
        const bool instant = eq.instantaneous;

        volumeArray rho = data.rho;
        volumeArray ee = data.energy_electron;
        volumeArray ei = data.energy_ion;

        pw::applyKernel(
            LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz) {
                T_dataType te = pw::max(tfac * ee(ix, iy, iz), 0.0); // K
                T_dataType ti = pw::max(tfac * ei(ix, iy, iz), 0.0); // K
                T_dataType n_i = pw::max(rho(ix, iy, iz) / mi, tiny);
                T_dataType vt = te / me + ti / mi;
                T_dataType taue = tauConst * vt * std::sqrt(vt) / pw::max(Z * Z * n_i * lnL, tiny);
                T_dataType taui = taue / pw::max(Z, tiny);
                T_dataType dti = dt / pw::max(taui, tiny);
                T_dataType dte = dt / pw::max(taue, tiny);
                T_dataType faci = 1.0 + dti;
                T_dataType delta = faci + dte;
                T_dataType te1 = (faci * te + dte * ti) / delta;
                T_dataType ti1 = (ti + dti * te1) / faci;
                if (instant)
                {
                    te1 = (Z * te + ti) / (Z + 1.0);
                    ti1 = te1;
                }
                te1 = pw::max(te1, tFloor);
                ti1 = pw::max(ti1, tFloor);
                ee(ix, iy, iz) = te1 / tfac;
                ei(ix, iy, iz) = ti1 / tfac;
            },
            data.xcLocalDomainRange, data.ycLocalDomainRange, data.zcLocalDomainRange);
        pw::fence();

        harness.variableRegistry.applyBoundaryConditions("energy_electron");
        harness.variableRegistry.applyBoundaryConditions("energy_ion");
        pw::fence();
    }

#define EOS_DEF(value) template class TemperatureEquilibration<value>;
    EOS_DENSITY_ENERGY
#undef EOS_DEF
}
