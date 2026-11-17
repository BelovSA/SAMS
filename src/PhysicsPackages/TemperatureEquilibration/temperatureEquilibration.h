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
#ifndef LARE_TEMPERATURE_EQUILIBRATION_H
#define LARE_TEMPERATURE_EQUILIBRATION_H

#include "shared_data.h"

namespace LARE
{
    namespace pw = portableWrapper;

    /**
     * Control parameters for electron-ion temperature equilibration
     */
    struct equilibrationData
    {
        bool enabled = true;        // Allows a problem to switch the package off without deactivating it
        T_dataType chargeState = 1.0; // Ion charge state Z (only Z = 1 is consistent with LARE's EOS)
        T_dataType minTemperatureK = 0.0; // Floor on T_e and T_i after the update [K]
        T_dataType coulomb_log = 20.0;   // Coulomb logarithm
        // Infinitely fast coupling: set T_e = T_i = (Z T_e + T_i)/(Z + 1) every step
        // (energy conserving). Gives single-temperature (Lare2D-like) MHD.
        bool instantaneous = false;
    };

    /**
     * Collisional electron-ion temperature equilibration for two-temperature LARE.
     * Requires LARE to run in SI units (mu0 = mu0_si, the LARE3D default);
     * T_s [K] = (gamma-1) mf m_H e_s / k_B.
     *
     * Operator split; called in endOfTimestep after the LARE remap (and after
     * ThermalConduction if both are active, since packages run in the order
     * they appear in the runner). Uses the implicit, exactly energy-conserving
     * update
     *
     *   dte = dt / tau_e,  dti = dt / tau_i,  tau_i = tau_e / Z
     *   T_e^{n+1} = ((1 + dti) T_e + dte T_i) / (1 + dti + dte)
     *   T_i^{n+1} = (T_i + dti T_e^{n+1}) / (1 + dti)
     *
     * with the exchange time
     *
     *   tau_e = 3 m_e m_i eps0^2 sqrt(2 pi^3) (k_B T_e/m_e + k_B T_i/m_i)^{3/2}
     *           / (q_e^4 Z^2 n_i lnLambda)
     *
     * (same scheme as the reference Fortran equilibrate_temperatures). The
     * update is unconditionally stable, so it never constrains the timestep.
     */
    template <typename T_EOS = idealGas>
    class TemperatureEquilibration
    {
        inline static constexpr auto nameType = SAMS::constexprName("TemperatureEquilibration") + T_EOS::name;

    public:
        using simulationData = typename LARE3D<T_EOS>::simulationData;

        constexpr static std::string_view name = nameType;
        constexpr static bool timeSimulation = true;

        using dataPack = equilibrationData;

        /**
         * Operator-split equilibration step
         */
        void getVariables(SAMS::harness &harness, simulationData &data, equilibrationData &eq);
        void endOfTimestep(SAMS::harness &harness, simulationData &data, equilibrationData &eq);

        /**
         * Apply the equilibration over a time interval dt [s]. Public
         * so that other packages and tests can call it directly.
         */
        void equilibrate(SAMS::harness &harness, simulationData &data, const equilibrationData &eq, T_dataType dt);
    };

#define EOS_DEF(value) extern template class TemperatureEquilibration<value>;
    EOS_DENSITY_ENERGY
#undef EOS_DEF
}

#endif
