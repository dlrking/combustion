#pragma once
// ============================================================================
// gasifier_0d.hpp — Gasificador de lecho fijo downdraft, modelo 0D de
// equilibrio reducido (sin cinetica).
//
// Idea central: el lecho se divide en 4 zonas secuenciales. Cada zona es un
// balance algebraico materia+energia. El ER (equivalence ratio) y la humedad
// del combustible son los dos knobs que dominan la temperatura de salida.
//
//   [1] SECADO      : T_gas entra ~T_comburente, sale a T_dry (~150 C);
//                     consume sensible heat para evaporar agua.
//   [2] PIROLISIS   : solidos -> volatiles + char; endotermico (Q_pyro).
//                     Los volatiles "crudos" entran al gas a T_pyro_out.
//   [3] COMBUSTION  : parte del char + O2 del aire -> CO2,H2O,N2 a T_ad.
//                     ER controla cuanta energia quimica se libera aqui.
//   [4] REDUCCION   : char restante + CO2/H2O (Boudouard + water-gas) hasta
//                     alcanzar K_eq a T_red. Zona limitante de T de salida.
//
// Salidas: composicion molar del producer gas, T_salida, LHV del gas,
// cold gas efficiency, carbon conversion, perdida por ceniza/carbon limpio.
// ============================================================================

#include "core/simulator.hpp"
#include "fuel/fuel_db.hpp"
#include <array>

namespace combustion {

struct GasifierInputs {
    // Combustible (ya pretratado si aplica)
    SolidFuel fuel;
    double m_fuel_kg_s = 1.0 / 3600.0;   // kg/s as-received

    // Agente gasificante
    double er = 0.28;                    // equivalence ratio (0..1)
    bool   use_oxygen = false;           // air-blown vs O2-blown
    double preheat_air_c = 25.0;         // temperatura del aire/gasificante
    double excess_moisture_air = 0.0;    // humedad absoluta adicional [kg/kg aire]

    // Geometria/operacion simplificada
    double t_dry_out_c   = 150.0;        // salida de zona de secado
    double t_pyro_out_c  = 500.0;        // liberacion de volatiles
    double pyro_heat_mj_kg = 2.0;        // Q_piro endotermico (kJ/g daf ~2)
    double char_react_frac = 0.85;       // fraccion de fixed-C que reacciona
    double heat_loss_frac  = 0.05;       // perdida termica global del lecho
    double ash_carbon_loss = 0.03;       // fraccion de C que escapa con ceniza
};

struct Species {
    // Orden fijo: CO, H2, CO2, H2O, CH4, N2, Ar, tar(as C7H8 equiv), O2
    static constexpr int N = 9;
    enum Idx { CO=0, H2, CO2, H2O, CH4, N2, AR, TAR, O2 };
};

struct GasifierOutputs {
    std::array<double, Species::N> n_out_mol{};  // mol/s
    double t_out_c = 0.0;
    double t_ad_combustion_c = 0.0;               // T pico en zona 3
    double mw_gas = 0.0;                          // g/mol
    double flow_nm3_h = 0.0;                      // caudal normalizado
    double lhv_gas_mj_nm3 = 0.0;                  // LHV del producer gas
    double cge = 0.0;                             // cold gas efficiency
    double carbon_conversion = 0.0;
    double ygtar = 0.0;                           // g tar / Nm3
    double energy_in_kw = 0.0;
    double energy_out_gas_kw = 0.0;
    double energy_to_char_unburnt_kw = 0.0;
    bool   slagging_risk = false;                 // T > ceniza softening?
    std::string notes;
};

class Gasifier0D {
public:
    explicit Gasifier0D(GasifierInputs in) : in_(std::move(in)) {}

    GasifierOutputs run(std::string& error);

    // Exuesto para tests/unit
    static double cp_gas_avg(double t_c);   // kJ/mol-K aprox mezcla diluida

private:
    GasifierInputs in_;

    // Resuelve Boudouard + water-gas shift acoplados por Newton-Raphson
    // sobre x = extent Boudouard, y = extent WGS dados (CO2i, H2Oi, Cchar, T).
    void reduction_zone(double t_red_k,
                        double n_co2_in, double n_h2o_in, double n_co_in,
                        double n_h2_in, double n_ch4_in, double n_n2_in,
                        double n_char, double cp_flow,
                        std::array<double, Species::N>& out,
                        double& t_out_k);
};

// ---------------- Módulo registrado en el framework ----------------

class GasifierSimulator : public Simulator {
public:
    std::string name() const override { return "gasifier"; }
    std::string description() const override {
        return "Gasificador downdraft 0D: balance materia/energia/ceniza "
               "con pretratamiento configurable del solido.";
    }
    json default_parameters() const override;
    bool validate(const json& config, std::string& error) const override;
    SimulationResult run(const SimulationConfig& config) override;
};

} // namespace combustion
