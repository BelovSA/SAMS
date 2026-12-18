#include "TemperatureEquilibration/temperatureEquilibration.h"
#include <cmath>

namespace LARE
{

    template <typename T_EOS>
    T_dataType temperatureEquilibration<T_EOS>::siCoefficient(T_dataType coulombLog, T_dataType mf)
    {
        const T_dataType ionMass = mf * mh_si;
        const T_dataType qe2 = qe_si * qe_si;
        return qe2 * qe2 * coulombLog * std::sqrt(me_si)
            / (3.0 * std::sqrt(2.0 * M_PI * M_PI * M_PI) * ep0_si * ep0_si * ionMass * ionMass * kb_si * std::sqrt(kb_si));
    }

    template <typename T_EOS>
    void temperatureEquilibration<T_EOS>::defaultValues(SAMS::harness &harness, SAMS::KVS &kvs, equilibrationData &eq)
    {
        eq.coulombLog = kvs.getReal("/TemperatureEquilibration/coulomb_log", 20.0);
        eq.instantaneous = kvs.getBool("/TemperatureEquilibration/instantaneous", false);
        eq.nu0Set = !kvs.getPath("/TemperatureEquilibration/nu0", SAMS::KVS::Element()).isType(SAMS::KVS::Type::None);
        if (eq.nu0Set)
        {
            eq.nu0 = kvs.getReal("/TemperatureEquilibration/nu0");
        }
        else if (!eq.instantaneous && kvs.getString("/LARE/units", "SI") != "SI")
        {
            harness.abort("/TemperatureEquilibration/nu0 must be set when /LARE/units is not SI", false);
        }
    }

    template <typename T_EOS>
    void temperatureEquilibration<T_EOS>::repopulateDeck(SAMS::KVS &kvs, const equilibrationData &eq)
    {
        kvs.setContentPath("/TemperatureEquilibration/coulomb_log", eq.coulombLog);
        kvs.setContentPath("/TemperatureEquilibration/instantaneous", eq.instantaneous);
        if (eq.nu0Set) kvs.setContentPath("/TemperatureEquilibration/nu0", eq.nu0);
    }

    template <typename T_EOS>
    void temperatureEquilibration<T_EOS>::endOfTimestep(const SAMS::timeState &ts, SAMS::harness &harness, simulationData &data, const equilibrationData &eq)
    {
        const volumeArray rho = data.rho, energyElectron = data.energy_electron, energyIon = data.energy_ion;
        if (eq.instantaneous)
        {
            auto kernel = LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz)
            {
                const T_dataType mean = 0.5 * (energyElectron(ix, iy, iz) + energyIon(ix, iy, iz));
                energyElectron(ix, iy, iz) = mean;
                energyIon(ix, iy, iz) = mean;
            };
            pw::applyKernel(kernel, data.xcLocalDomainRange, data.ycLocalDomainRange, data.zcLocalDomainRange);
        }
        else
        {
            const auto eos = data.eos;
            const T_dataType mass = data.mf * data.mh / data.kb;
            const T_dataType massRatio = me_si / (data.mf * mh_si);
            const T_dataType nu0 = eq.nu0Set ? eq.nu0 : siCoefficient(eq.coulombLog, data.mf);
            const T_dataType dt = ts.dt;
            // Backward Euler for both species, with d = nu dt
            auto kernel = LAMBDA(T_indexType ix, T_indexType iy, T_indexType iz)
            {
                const T_dataType density = rho(ix, iy, iz);
                const T_dataType te = eos.getTemperature(eosDensity(density), eosEnergy(energyElectron(ix, iy, iz)), eosMass(mass));
                const T_dataType ti = eos.getTemperature(eosDensity(density), eosEnergy(energyIon(ix, iy, iz)), eosMass(mass));
                const T_dataType thermal = te + massRatio * ti;
                const T_dataType d = dt * nu0 * density / (thermal * std::sqrt(thermal));
                const T_dataType denominator = 1.0 + 2.0 * d;
                energyElectron(ix, iy, iz) = eos.getEnergy(eosDensity(density), eosTemperature(((1.0 + d) * te + d * ti) / denominator), eosMass(mass));
                energyIon(ix, iy, iz) = eos.getEnergy(eosDensity(density), eosTemperature(((1.0 + d) * ti + d * te) / denominator), eosMass(mass));
            };
            pw::applyKernel(kernel, data.xcLocalDomainRange, data.ycLocalDomainRange, data.zcLocalDomainRange);
        }
        pw::fence();
        // LARE3D uses the guard cells of the energies at the start of the next step
        harness.variableRegistry.applyBoundaryConditions("energy_electron");
        harness.variableRegistry.applyBoundaryConditions("energy_ion");
    }

#define EOS_DEF(value) template class temperatureEquilibration<value>;
    EOS_DENSITY_ENERGY
#undef EOS_DEF
}
