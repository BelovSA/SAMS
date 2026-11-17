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
#ifndef EQUILIBRATION_2D_H
#define EQUILIBRATION_2D_H

#include "harness.h"
#include "runner.h"
#include "shared_data.h"
#include "builtInBoundaryConditions.h"
#include "TemperatureEquilibration/temperatureEquilibration.h"

namespace examples
{
    namespace pw = portableWrapper;

    /**
     * Parameters of the Equilibration2D problem (SI units).
     * Edit the defaults here and rebuild.
     */
    struct equilibration2DData
    {
        bool mhd = false;          // false: frozen MHD; true: LARE3D also advances the (uniform, static) plasma
        double te = 2.0e6;         // initial electron temperature [K]
        double ti = 1.0e6;         // initial ion temperature [K]
        double rho0 = 1.67e-12;    // density [kg/m^3] (n_i = 1e15 m^-3; tau_e = 36 s initially)
        double coulombLog = 20.0;  // TemperatureEquilibration::coulomb_log
        bool singleFluid = false;  // TemperatureEquilibration::instantaneous (T_e = T_i every step)
        double B0 = 0.0;           // uniform field in the x-y plane [T] (only matters with MHD)
        double bAngle = 0.0;       // [degrees]

        double L = 1.0e6;          // domain [-L, L]^2 [m]; with MHD the CFL step is ~0.8 dx / c_fast
        int nx = 16, ny = 16;      // z: thin layer of 2 cubic cells
        double dt = 0.3625;        // timestep [s] with frozen MHD; maximum timestep with MHD
        double t_end = 145.0;      // [s]
        int nOut = 20;             // snapshots after the initial one, at t = k t_end / nOut

        double nextOutput = 0.0;   // internal
    };

    /**
     * Collisional relaxation of two uniform but different electron and ion
     * temperatures in 2D, for testing TemperatureEquilibration on its own
     * (frozen MHD) or inside the full MHD step (the plasma must then stay
     * uniform and at rest). Run with
     *   sams LARE3D TemperatureEquilibration Equilibration2D
     *
     * python/samspy (check_equilibration) compares the result with the
     * exact solution of the ODE and, for frozen MHD, with a step-by-step
     * replay of the package's implicit update (agreement to round-off).
     * Boundaries: zero gradient. The timestep lands exactly on the output
     * times, and diagnostics_0000k is at t = k t_end / nOut.
     */
    template <typename T_EOS = LARE::idealGas>
    class Equilibration2D
    {
        inline static constexpr auto nameType = SAMS::constexprName("Equilibration2D") + T_EOS::name;

    public:
        using simulationData = typename LARE::LARE3D<T_EOS>::simulationData;
        using dataPack = equilibration2DData;
        constexpr static std::string_view name = nameType;
        constexpr static bool timeSimulation = false;

        void controlVariables(simulationData &data, LARE::equilibrationData &eq, equilibration2DData &ed,
                              SAMS::controlFunctions &ctrl, SAMS::harness &harness);
        void setDomain(SAMS::harness &harness, simulationData &data);
        void setBoundaryConditions(SAMS::harness &harness);
        void initialConditions(simulationData &data, equilibration2DData &ed);
        void calculateTimestep(SAMS::timeState &tData, simulationData &data, equilibration2DData &ed);
        void queryTerminate(bool &terminate, simulationData &data, SAMS::timeState &tData);
        void queryOutput(bool &shouldOutput, simulationData &data, SAMS::timeState &tData, equilibration2DData &ed);
    };

#define EOS_DEF(value) extern template class Equilibration2D<value>;
    EOS_DENSITY_ENERGY
#undef EOS_DEF
}

#endif
