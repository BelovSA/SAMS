#ifndef LARE_TEMPERATUREEQUILIBRATION_H
#define LARE_TEMPERATUREEQUILIBRATION_H

#include "harness.h"
#include "runner.h"
#include "shared_data.h"

namespace LARE
{

    /**
     * @brief The parameters of the electron-ion temperature equilibration, from the TemperatureEquilibration block of the deck
     */
    struct equilibrationData
    {
        /** @brief The Coulomb logarithm of the default rate */
        T_dataType coulombLog = 20.0;
        /** @brief The coefficient nu0 of the rate nu = nu0 rho / (T_e + (m_e / m_i) T_i)^(3/2), used if nu0Set */
        T_dataType nu0 = 0.0;
        /** @brief Whether the deck sets nu0. If it does not, the SI value from coulombLog and mf is used */
        bool nu0Set = false;
        /** @brief Whether the electron and ion temperatures are made equal in every step */
        bool instantaneous = false;
    };

    /**
     * @brief Collisional exchange of energy between the electrons and the ions of LARE3D
     * @details Solves dT_e/dt = -nu (T_e - T_i) and dT_i/dt = nu (T_e - T_i), operator split at the end of each step, with
     * backward Euler and nu from the temperatures at the start of the update. The species have the same heat capacity, so the
     * update conserves the sum of their energies. The rate is
     * nu = e^4 n_i lnL / (3 sqrt(2 pi^3) eps0^2 m_e m_i (k_B T_e / m_e + k_B T_i / m_i)^(3/2)), from Braginskii, Rev. Plasma Phys. 1, 205 (1965),
     * with n_i = rho / m_i and m_i = mf m_H, written as nu = nu0 rho / (T_e + (m_e / m_i) T_i)^(3/2)
     */
    template <typename T_EOS = idealGas>
    class temperatureEquilibration
    {
        inline static constexpr auto nameType = SAMS::makeName("TemperatureEquilibration") + T_EOS::name;

    public:
        using simulationData = typename LARE3D<T_EOS>::simulationData;

        /**
         * Name of the package
         */
        constexpr static std::string_view name = nameType;

        /**
         * The equilibration should be timed
         */
        constexpr static bool timeSimulation = true;

        using dataPack = equilibrationData;

        /**
         * @brief The SI value of nu0 for a Coulomb logarithm and an ion mass of mf proton masses
         */
        static T_dataType siCoefficient(T_dataType coulombLog, T_dataType mf);

        /**
         * @brief Read the parameters from the TemperatureEquilibration block of the deck
         */
        void defaultValues(SAMS::harness &harness, SAMS::KVS &kvs, equilibrationData &eq);

        /**
         * @brief Put the parameters back into the deck
         */
        void repopulateDeck(SAMS::KVS &kvs, const equilibrationData &eq);

        /**
         * @brief Exchange energy between the electrons and the ions over the step that has just been taken
         */
        void endOfTimestep(const SAMS::timeState &ts, SAMS::harness &harness, simulationData &data, const equilibrationData &eq);
    };

#define EOS_DEF(value) extern template class temperatureEquilibration<value>;
    EOS_DENSITY_ENERGY
#undef EOS_DEF
}

#endif
