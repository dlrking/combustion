// ============================================================================
// fuel_db.cpp — Valores por defecto tomados de literatura (proximate/ultimate
// tpicos de cada sustrato). El usuario puede sobreescribir todo desde YAML.
// Fuentes: Varma & Lal (2015), McKendry (2002), NREL biomass feedstock data,
//          FAO biogas factsheets.
// ============================================================================

#include "fuel/fuel_db.hpp"

namespace combustion {

static SolidFuel mk(std::string n, double w, double vf, double fc, double a,
                    double C, double H, double O, double N, double S,
                    double hhv = 0.0) {
    SolidFuel f;
    f.name = std::move(n);
    f.moisture = w; f.volatiles = vf; f.fixed_carb = fc; f.ash = a;
    f.C = C; f.H = H; f.O = O; f.N = N; f.S = S;
    f.hhv_mj_kg = hhv;
    return f;
}

void FuelDatabase::load_defaults() {
    //              nombre        w     vf    fc    ash   C     H     O     N     S    HHV
    register_solid(mk("bagasse",        0.48, 0.27, 0.22, 0.03, 0.475, 0.060, 0.440, 0.001, 0.0001));
    register_solid(mk("bagasse_seca",   0.10, 0.75, 0.17, 0.08, 0.475, 0.060, 0.440, 0.001, 0.0001));
    register_solid(mk("wood_hardwood",  0.20, 0.75, 0.21, 0.04, 0.500, 0.060, 0.425, 0.001, 0.0002));
    register_solid(mk("wood_softwood",  0.25, 0.79, 0.19, 0.02, 0.510, 0.061, 0.420, 0.001, 0.0002));
    register_solid(mk("grass_panicum",  0.15, 0.72, 0.21, 0.07, 0.460, 0.058, 0.445, 0.008, 0.001));
    register_solid(mk("rice_husk",      0.10, 0.70, 0.24, 0.17, 0.440, 0.055, 0.475, 0.005, 0.001));
    register_solid(mk("olive_pomace",   0.30, 0.60, 0.34, 0.06, 0.510, 0.060, 0.395, 0.007, 0.002));
    register_solid(mk("charcoal",       0.07, 0.12, 0.78, 0.03, 0.850, 0.020, 0.100, 0.005, 0.005, 29.0));
    register_solid(mk("pellet_wood",    0.08, 0.78, 0.19, 0.03, 0.495, 0.060, 0.425, 0.001, 0.0002, 18.5));

    Biogas bg;
    bg.name = "biogas_standard"; bg.y_ch4 = 0.60; bg.y_co2 = 0.38; bg.y_n2 = 0.02;
    register_gas(bg);
    bg.name = "biogas_upgraded"; bg.y_ch4 = 0.97; bg.y_co2 = 0.02; bg.y_n2 = 0.01;
    bg.y_h2s_ppm = 5.0;
    register_gas(bg);
}

} // namespace combustion
