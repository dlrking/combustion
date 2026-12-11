#pragma once
// ============================================================================
// fuel_db.hpp — Base de datos de combustibles solidos (biomasa) y biogas.
//
// Convenciones:
//   * Humedad, volatiles, carbono fijo y ceniza: fraccion masica AS-RECEIVED
//     (proximate), suman 1.0.
//   * C,H,O,N,S: fraccion masica de la materia SECA Y LIBRE DE CENIZA (daf).
//   * HHV en MJ/kg as-received; si hhv_mj_kg <= 0 se estima por Dulong.
// ============================================================================

#include <string>
#include <map>
#include <cmath>

namespace combustion {

struct SolidFuel {
    std::string name;

    // ---- Proximate (as-received, fracciones massicas) ----
    double moisture   = 0.0;   // w
    double volatiles  = 0.0;   // vf
    double fixed_carb = 0.0;   // fc
    double ash        = 0.0;   // a

    // ---- Ultimate (dry ash-free, fracciones massicas) ----
    double C = 0.0, H = 0.0, O = 0.0, N = 0.0, S = 0.0;

    // ---- Energia ----
    double hhv_mj_kg = 0.0;    // HHV as-received (si <=0 se estima)

    double dry_fraction() const { return 1.0 - moisture; }

    // Fraccion massica elemental en base as-received
    double elem_mass(char e) const {
        double f = dry_fraction();
        switch (e) {
            case 'C': return C * f;
            case 'H': return H * f;
            case 'O': return O * f;
            case 'N': return N * f;
            case 'S': return S * f;
        }
        return 0.0;
    }

    // HHV estimado por Dulong modificado (MJ/kg as-received) si no se da.
    double hhv() const {
        if (hhv_mj_kg > 0.0) return hhv_mj_kg;
        double c = elem_mass('C'), h = elem_mass('H'),
               o = elem_mass('O'), s = elem_mass('S');
        return 33.83*c + 144.5*(h - o/8.0) + 9.42*s;
    }

    // LHV: resta calor latente del vapor de agua formada (2.4422 MJ/kg H2O).
    double lhv() const {
        double water_from_h = 9.0 * elem_mass('H');
        return hhv() - 2.4422 * (water_from_h + moisture);
    }

    // Masas atomicas [g/mol]
    static constexpr double AC = 12.011, AH = 1.008, AO = 15.999,
                           AN = 14.007, AS = 32.06;

    // Moles de elementos por kg as-received
    double mol_C() const { return elem_mass('C') * 1000.0 / AC; }
    double mol_H() const { return elem_mass('H') * 1000.0 / AH; }
    double mol_O() const { return elem_mass('O') * 1000.0 / AO; }
    double mol_N() const { return elem_mass('N') * 1000.0 / AN; }
    double mol_S() const { return elem_mass('S') * 1000.0 / AS; }

    // Necesidad teorica de O2 [mol/kg as-received] para combustion completa
    double stoich_O2_mol() const {
        return mol_C() + mol_H()/4.0 + mol_S() - mol_O()/2.0;
    }

    bool valid(std::string& err) const {
        double prox_sum = moisture + volatiles + fixed_carb + ash;
        if (std::abs(prox_sum - 1.0) > 0.02) {
            err = name + ": proximate suma " + std::to_string(prox_sum) +
                  " (debe ser ~1.0)";
            return false;
        }
        double ult_sum = C + H + O + N + S;
        if (ult_sum > 0.0 && std::abs(ult_sum - 1.0) > 0.05) {
            err = name + ": ultimate daf suma " + std::to_string(ult_sum) +
                  " (debe ser ~1.0)";
            return false;
        }
        return true;
    }
};

// Composicion molar del biogas (CH4, CO2, N2) + trazas
struct Biogas {
    std::string name;
    double y_ch4 = 0.60, y_co2 = 0.38, y_n2 = 0.01,
           y_h2s_ppm = 200.0, y_h2o = 0.0;

    double hhv_mj_nm3() const {
        return y_ch4 * 39.8 + (y_h2s_ppm * 1e-6) * 25.4;
    }
    double mw() const {
        return y_ch4*16.043 + y_co2*44.01 + y_n2*28.014 +
               y_h2o*18.015 + 1e-6*y_h2s_ppm*34.08;
    }
};

class FuelDatabase {
public:
    static FuelDatabase& instance() {
        static FuelDatabase db;
        return db;
    }

    const SolidFuel* solid(const std::string& name) const {
        auto it = solids_.find(name);
        return it == solids_.end() ? nullptr : &it->second;
    }

    void register_solid(const SolidFuel& f) { solids_[f.name] = f; }

    const Biogas* gas(const std::string& name) const {
        auto it = gases_.find(name);
        return it == gases_.end() ? nullptr : &it->second;
    }

    void register_gas(const Biogas& g) { gases_[g.name] = g; }

private:
    FuelDatabase() { load_defaults(); }
    void load_defaults();

    std::map<std::string, SolidFuel> solids_;
    std::map<std::string, Biogas> gases_;
};

} // namespace combustion
