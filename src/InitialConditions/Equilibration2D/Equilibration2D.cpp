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
#include <cmath>
#include "Equilibration2D.h"

namespace examples
{
    using SAMS::T_dataType;

    template <typename T_EOS>
    void Equilibration2D<T_EOS>::controlVariables(simulationData &data, LARE::equilibrationData &eq, equilibration2DData &ed,
                                                  SAMS::controlFunctions &ctrl, SAMS::harness &harness)
    {
        if (!ctrl.isPackageActive(std::string(LARE::TemperatureEquilibration<T_EOS>::name)))
            harness.MPIManager.abort("Equilibration2D tests the TemperatureEquilibration package: run\n"
                                     "  sams LARE3D TemperatureEquilibration Equilibration2D");

        data.gas_gamma = 5.0 / 3.0;
        data.mf = 1.0;
        data.mu0 = LARE::mu0_si; // SI units
        data.visc1 = 0.1;
        data.visc2 = 0.1;
        data.resistiveMHD = false;
        data.rke = false;
        data.dt_multiplier = 0.8;
        data.frozenMHD = !ed.mhd;
        data.frozen_dt = ed.dt;

        data.nx = ed.nx;
        data.ny = ed.ny;
        data.nz = 2;
        data.x_min = -ed.L;
        data.x_max = ed.L;
        data.y_min = -ed.L;
        data.y_max = ed.L;
        data.z_min = -ed.L * data.nz / data.nx; // cubic cells
        data.z_max = ed.L * data.nz / data.nx;
        data.t_end = ed.t_end;
        data.dt_snapshots = ed.t_end / ed.nOut;

        eq.coulomb_log = ed.coulombLog;
        eq.instantaneous = ed.singleFluid;

        SAMS::cout << "Equilibration2D: " << (ed.mhd ? "MHD" : "frozen MHD") << ", Te = " << ed.te << " K, Ti = " << ed.ti
                   << " K, rho = " << ed.rho0 << " kg/m^3, lnLambda = " << ed.coulombLog << (ed.singleFluid ? ", single fluid" : "")
                   << ", dt = " << ed.dt << " s, t_end = " << ed.t_end << " s" << std::endl;
    }

    template <typename T_EOS>
    void Equilibration2D<T_EOS>::setDomain(SAMS::harness &harness, simulationData &data)
    {
        auto &axisReg = harness.axisRegistry;
        axisReg.setDomain("X", data.nx, data.x_min, data.x_max);
        axisReg.setDomain("Y", data.ny, data.y_min, data.y_max);
        axisReg.setDomain("Z", data.nz, data.z_min, data.z_max);
    }

    template <typename T_EOS>
    void Equilibration2D<T_EOS>::setBoundaryConditions(SAMS::harness &harness)
    {
        for (const char *v : {"bx", "by", "bz", "energy_ion", "energy_electron", "rho", "vx", "vy", "vz",
                              "LARE/vx1", "LARE/vy1", "LARE/vz1", "LARE/dm"})
        {
            SAMS::variableDef &varDef = harness.variableRegistry.getVariable(v);
            auto bc = std::make_shared<SAMS::simpleZeroGradientBC<SAMS::T_dataType, 3>>(varDef);
            for (int d = 0; d < 3; ++d)
                varDef.addBoundaryCondition(d, bc);
        }
    }

    template <typename T_EOS>
    void Equilibration2D<T_EOS>::initialConditions(simulationData &data, equilibration2DData &ed)
    {
        const double tfac = LARE::temperaturePerEnergy(data.gas_gamma, data.mf); // T [K] = tfac * e [J/kg]
        const double th = ed.bAngle * M_PI / 180.0;
        pw::assign(data.rho, ed.rho0);
        pw::assign(data.energy_electron, ed.te / tfac);
        pw::assign(data.energy_ion, ed.ti / tfac);
        pw::assign(data.vx, 0.0);
        pw::assign(data.vy, 0.0);
        pw::assign(data.vz, 0.0);
        pw::assign(data.bx, ed.B0 * std::cos(th));
        pw::assign(data.by, ed.B0 * std::sin(th));
        pw::assign(data.bz, 0.0);
        pw::fence();
        ed.nextOutput = data.dt_snapshots;
    }

    template <typename T_EOS>
    void Equilibration2D<T_EOS>::calculateTimestep(SAMS::timeState &tData, simulationData &data, equilibration2DData &ed)
    {
        if (ed.dt > 0.0 && tData.dt > ed.dt)
            tData.dt = ed.dt;
        // Land exactly on the next output time (and t_end); split a remainder
        // of between one and two steps in two, to avoid a tiny last step
        const double remaining = std::min(ed.nextOutput, data.t_end) - tData.time;
        if (remaining > 0.0 && remaining <= tData.dt * (1.0 + 1.0e-6))
            tData.dt = remaining;
        else if (remaining > 0.0 && remaining < 2.0 * tData.dt)
            tData.dt = 0.5 * remaining;
    }

    template <typename T_EOS>
    void Equilibration2D<T_EOS>::queryTerminate(bool &terminate, simulationData &data, SAMS::timeState &tData)
    {
        if (tData.time >= data.t_end * (1.0 - 1.0e-12))
            terminate |= true;
    }

    template <typename T_EOS>
    void Equilibration2D<T_EOS>::queryOutput(bool &shouldOutput, simulationData &data, SAMS::timeState &tData, equilibration2DData &ed)
    {
        // The snapshot at t_end is the runner's final output
        if (tData.time < data.t_end * (1.0 - 1.0e-12) && tData.time >= ed.nextOutput * (1.0 - 1.0e-12))
        {
            shouldOutput |= true;
            ed.nextOutput += data.dt_snapshots;
        }
    }

#define EOS_DEF(value) template class Equilibration2D<value>;
    EOS_DENSITY_ENERGY
#undef EOS_DEF
}
