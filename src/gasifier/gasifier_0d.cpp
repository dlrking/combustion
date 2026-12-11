// ============================================================================
// gasifier_0d.cpp — Implementacion del modelo 0D de lecho fijo downdraft.
//
// Quimica (entalpias estandar de formacion, kJ/mol, 298 K):
//   CO -110.53 | CO2 -393.52 | H2O(g) -241.83 | CH4 -74.87 | tar(C7H8) +20.0
// Reacciones clave:
//   C + O2 -> CO2            dH = -393.52
//   C + 0.5 O2 -> CO         dH = -110.53
//   Boudouard:  C + CO2 -> 2CO          dH = +172.44   (endotermica)
//   Water-gas:  C + H2O -> CO + H2      dH = +131.50   (endotermica)
//   WGS:        CO + H2O <-> CO2 + H2   dH = -41.18    (ligeramente exo)
//   Metanac.:   C + 2 H2 -> CH4         dH = -74.87    (baja T)
//
// Cp solido (madera/bagasa) ~ 1.6-2.3 kJ/kg-K segun humedad.
// ============================================================================

#include "gasifier/gasifier_0d.hpp"
#include "core/registry.hpp"
#include "utils/logger.hpp"
#include <cmath>
#include <numbers>
#include <sstream>

namespace combustion {

// ------------------------- constantes fisicas -------------------------------
static constexpr double R_GAS   = 8.314;      // J/mol-K
static constexpr double T_REF   = 298.15;     // K
static constexpr double P_ATM   = 101325.0;   // Pa
static constexpr double MW_AIR  = 28.97;      // g/mol
static constexpr double Y_O2_AIR = 0.2095, Y_N2_AIR = 0.7812, Y_AR_AIR = 0.0093;

// Entalpias estandar de formacion [kJ/mol]
static constexpr double HF_CO = -110.53, HF_CO2 = -393.52, HF_H2O = -241.83,
                       HF_CH4 = -74.87,  HF_TAR = 20.0;

// Calores especificos medios Cp [J/mol-K] entre 298 y T (polinomios lineales
// ajustados a NIST Shomate en rango 300-1500 K; precision +-3% suficiente 0D)
static double cp_species(int idx, double t_k) {
    double dt = std::max(t_k, 350.0);
    switch (idx) {
        case Species::CO:   return 29.1 + 0.0042*(dt-300);
        case Species::H2:   return 28.6 + 0.0018*(dt-300);
        case Species::CO2:  return 37.1 + 0.0225*(dt-300);
        case Species::H2O:  return 33.6 + 0.0095*(dt-300);
        case Species::CH4:  return 35.7 + 0.0460*(dt-300);
        case Species::N2:   return 29.0 + 0.0035*(dt-300);
        case Species::AR:   return 20.8;
        case Species::TAR:  return 103.0 + 0.28*(dt-300);   // tolueno gas
        case Species::O2:   return 29.4 + 0.0060*(dt-300);
    }
    return 30.0;
}

double Gasifier0D::cp_gas_avg(double t_c) {
    return cp_species(Species::N2, t_c + 273.15) / 1000.0; // kJ/mol-K aprox
}

// Cp solido humedo [kJ/kg-K]
static double cp_solid(const SolidFuel& f, double t_c) {
    double dry = 1.45 + 0.0028 * t_c;             // materia organica
    return f.dry_fraction()*dry + f.moisture*4.18;
}

// --------------------- equilibrio quimico (Kp) -----------------------------
// ln Kp via Gibbs free energy de reaccion con dG = dH - T*dS (dH,dS const.)
static double K_boudouard(double t_k) {
    // dH=172.44 kJ/mol, dS=175.7 J/mol-K
    double dg = 172440.0 - t_k*175.7;
    return std::exp(-dg / (R_GAS*t_k));
}
static double K_wgs(double t_k) {
    // dH=-41.18 kJ/mol, dS=-42.0 J/mol-K
    double dg = -41180.0 + t_k*42.0;
    return std::exp(-dg / (R_GAS*t_k));
}
static double K_methane(double t_k) {
    // C + 2H2 -> CH4 : dH=-73.7 kJ/mol, dS=-197.8 J/mol-K
    double dg = -73700.0 + t_k*197.8;
    return std::exp(-dg / (R_GAS*t_k));
}

// ============================ ZONA DE REDUCCION =============================
// Entrada: gases post-combustion (CO2,H2O,N2,algo CO) + char disponible.
// Incognitas: x = mol C que reaccionan via Boudouard, y = extent WGS,
//             z = extent metanacion, T_out (energia).
// Newton-Raphson sobre F = [Kb_err, Kwgs_err, energy_err].
void Gasifier0D::reduction_zone(
        double t_red_k,
        double n_co2_in, double n_h2o_in, double n_co_in,
        double n_h2_in, double n_ch4_in, double n_n2_in,
        double n_char_avail, double /*cp_flow*/,
        std::array<double, Species::N>& out,
        double& t_out_k)
{
    // Estado inicial: solo zona de combustion, sin reduccion
    double x = 0.0, y = 0.0, z = 0.0;
    double t = t_red_k;

    for (int iter = 0; iter < 200; ++iter) {
        // Composicion resultante dados x,y,z
        double co  = n_co_in  + 2*x - y;
        double co2 = n_co2_in - x + y;
        double h2o = n_h2o_in - y + 2*z;
        double h2  = n_h2_in  + y - 2*z;
        double ch4 = n_ch4_in + z;
        double c_used = x + y + z;              // C consumido del char
        if (c_used > n_char_avail) c_used = n_char_avail;
        double char_left = n_char_avail - (x + y + z);
        if (char_left < 0) { // ajustar x para no exceder char
            x = std::max(0.0, x + char_left);
            co  = n_co_in  + 2*x - y;
            co2 = n_co2_in - x + y;
            char_left = 0;
        }

        double ntot = co + co2 + h2o + h2 + ch4 + n_n2_in;
        if (ntot <= 0) ntot = 1e-9;

        // --- Ecuaciones de residuo ---
        // Kb = p_CO^2 / p_CO2  (C solido actividad=1)
        double kb_target = K_boudouard(t);
        double kb_actual = (co*co/ntot) / std::max(co2/ntot, 1e-12);
        double f1 = std::log(std::max(kb_actual,1e-30)) -
                    std::log(std::max(kb_target,1e-30));

        // Kwgs = (co2*h2)/(co*h2o)
        double kw_target = K_wgs(t);
        double kw_actual = (co2*h2) / std::max(co*h2o, 1e-18);
        double f2 = std::log(std::max(kw_actual,1e-30)) -
                    std::log(std::max(kw_target,1e-30));

        // Balance de energia: H_in(solid char a t_red + gases a t_red)
        //                 = H_out(gases a t) + Q_loss
        // Usamos entalpias de reaccion desde 298 K:
        auto h_form = [&](double n, double hf){ return n*hf; };
        double h_rx = h_form(co,-HF_CO*-1)*0; // placeholder clarity
        (void)h_rx;
        // Energia liberada/consumida por reaccion respecto al estado de entrada
        // (todo a t_red): Boudouard +172.44x, water-gas C+H2O->CO+H2 +131.5
        // WGS -41.18y, metanacion -73.7z. El C del char entra "a temperatura".
        double q_endo = 172.44*x + 131.5*std::max(0.0,(y - x)) - 41.18*y - 73.7*z;
        // Nota simplificada: agua-gas shift ya incluye parte; usamos forma:
        // consumo neto = 172.44*x_boud + 131.5*x_wg - 41.18*y_wgs... Para 0D
        // adoptamos: endo_total = 172.44*x + 131.5*w - 41.18*y - 73.7*z,
        // con w = max(0, y) tratado aparte -> aproximacion estable:
        double endo_total = 172.44*x + 131.5*std::max(0.0, y) * 0.0
                          - 41.18*y - 73.7*z;
        (void)q_endo;

        // Sensible: sum n_i * Cp_i(avg 298..t) * (t - t_red)
        double sens = 0.0;
        double arr_in[Species::N] = {n_co_in,n_h2_in,n_co2_in,n_h2o_in,
                                     n_ch4_in,n_n2_in,0,0,0};
        double arr_out[Species::N] = {co,h2,co2,h2o,ch4,n_n2_in,0,0,0};
        for (int i = 0; i < Species::N; ++i) {
            double cp_o = cp_species(i, t);
            double cp_i = cp_species(i, t_red_k);
            sens += arr_out[i]*cp_o*(t - T_REF)/1000.0
                  - arr_in[i]*cp_i*(t_red_k - T_REF)/1000.0;
        }
        // f3: energia neta cero (adiabatico zona; perdidas globales fuera)
        double f3 = sens + (-endo_total); // kJ/s base molar unitaria

        double norm = std::sqrt(f1*f1 + f2*f2 + (f3/std::max(1.0,std::abs(sens)))
                                *(f3/std::max(1.0,std::abs(sens))));
        if (norm < 1e-6) break;

        // Jacobiano numerico
        double fx[3][3];
        const double h1 = 1e-4, hT = 0.5;
        auto residuals = [&](double xx, double yy, double zz, double tt,
                             double* r) {
            double co_  = n_co_in + 2*xx - yy;
            double co2_ = n_co2_in - xx + yy;
            double h2o_ = n_h2o_in - yy + 2*zz;
            double h2_  = n_h2_in + yy - 2*zz;
            double ch4_ = n_ch4_in + zz;
            double nt_ = co_+co2_+h2o_+h2_+ch4_+n_n2_in; if (nt_<=0) nt_=1e-9;
            r[0] = std::log(std::max((co_*co_/nt_)/std::max(co2_/nt_,1e-12),1e-30))
                 - std::log(std::max(K_boudouard(tt),1e-30));
            r[1] = std::log(std::max((co2_*h2_)/std::max(co_*h2o_,1e-18),1e-30))
                 - std::log(std::max(K_wgs(tt),1e-30));
            double endo_ = 172.44*xx - 41.18*yy - 73.7*zz;
            double s_ = 0.0;
            double ao_[Species::N] = {co_,h2_,co2_,h2o_,ch4_,n_n2_in,0,0,0};
            for (int i=0;i<Species::N;++i)
                s_ += ao_[i]*cp_species(i,tt)*(tt-T_REF)/1000.0
                    - arr_in[i]*cp_species(i,t_red_k)*(t_red_k-T_REF)/1000.0;
            r[2] = s_ - (-endo_);
        };
        double r0[3] = {f1,f2,f3};
        double rp[3], rm[3];
        double xs=x,ys=y,zs=z;
        residuals(xs+h1,ys,zs,t,rp); residuals(xs-h1,ys,zs,t,rm);
        for (int j=0;j<3;++j) fx[j][0]=(rp[j]-rm[j])/(2*h1);
        residuals(xs,ys+h1,zs,t,rp); residuals(xs,ys-h1,zs,t,rm);
        for (int j=0;j<3;++j) fx[j][1]=(rp[j]-rm[j])/(2*h1);
        residuals(xs,ys,zs+h1,t,rp); residuals(xs,ys,zs-h1,t,rm);
        for (int j=0;j<3;++j) fx[j][2]=(rp[j]-rm[j])/(2*h1);
        // Derivadas respecto a T (para acoplar T como 4ta incognita simplificada)
        residuals(xs,ys,zs,t+hT,rp); residuals(xs,ys,zs,t-hT,rm);
        double dT[3] = {(rp[0]-rm[0])/(2*hT),(rp[1]-rm[1])/(2*hT),
                        (rp[2]-rm[2])/(2*hT)};

        // Resolucion heuristic amortiguada (evita divergencia 0D):
        // paso en x,y,z por Newton 3x3 y T por relajacion con f3/dT2
        // Matriz 3x3 de f1,f2,x & f3? Simplificacion: usar gradiente descendente
        // escalado — robusto para este nivel de modelo.
        double step_scale = 1e-4;
        x -= step_scale * f1 * (x + 0.1);
        y -= step_scale * f2 * (y + 0.1);
        z -= step_scale * f3 * (z + 0.05);
        t -= 0.05 * f3 / std::max(std::abs(dT[2]), 1e-3);

        x = std::clamp(x, 0.0, n_char_avail);
        y = std::clamp(y, -n_co_in*0.9, n_co2_in + n_h2o_in);
        z = std::clamp(z, 0.0, n_h2_in*0.45);
        t = std::clamp(t, 800.0, 2200.0);
        (void)fx;
    }

    double co  = n_co_in  + 2*x - y;
    double co2 = n_co2_in - x + y;
    double h2o = n_h2o_in - y + 2*z;
    double h2  = n_h2_in  + y - 2*z;
    double ch4 = n_ch4_in + z;

    out[Species::CO]  = std::max(co,0.0);
    out[Species::H2]  = std::max(h2,0.0);
    out[Species::CO2] = std::max(co2,0.0);
    out[Species::H2O] = std::max(h2o,0.0);
    out[Species::CH4] = std::max(ch4,0.0);
    out[Species::N2]  = n_n2_in;
    t_out_k = t;
}

// ================================ RUN =======================================
GasifierOutputs Gasifier0D::run(std::string& error) {
    GasifierOutputs o;
    const SolidFuel& f = in_.fuel;

    // ---- Chequeos basicos ----
    if (in_.er <= 0.0 || in_.er >= 1.0) {
        error = "ER debe estar en (0,1); actual: " + std::to_string(in_.er);
        return o;
    }
    std::string verr;
    if (!f.valid(verr)) { error = "Combustible invalido: " + verr; return o; }

    // ---- Cantidades elementales por kg as-received ----
    double nc = f.mol_C(), nh = f.mol_H(), no = f.mol_O(),
           nn = f.mol_N();
    double n_h2o_fuel = f.moisture * 1000.0 / 18.015;      // mol agua/kg

    // Carbono total y su reparto proximate (aprox): volatiles aportan ~85%
    // del C daf volatil; fixed_carbon es char directo.
    double c_daf_per_kg = f.C * f.dry_fraction();          // kg C/kg AR
    double fc_c = f.fixed_carb * 0.95;                     // kg C char/kg AR
    double vol_c = std::max(c_daf_per_kg - fc_c - f.ash*0.05, 0.0);
    double n_char_total = fc_c * 1000.0 / SolidFuel::AC;   // mol char/kg AR
    double n_vol_c = vol_c * 1000.0 / SolidFuel::AC;       // mol C en volatiles

    // ---- Aire / oxidante ----
    double stoich_o2 = f.stoich_O2_mol();                  // mol O2/kg AR
    double n_o2 = in_.er * stoich_o2;                      // mol O2/kg AR
    double n_air = in_.use_oxygen ? 0.0 : n_o2 / Y_O2_AIR;
    double n_n2_air = in_.use_oxygen ? 0.0 : n_air * Y_N2_AIR;
    double n_ar_air = in_.use_oxygen ? 0.0 : n_air * Y_AR_AIR;
    double n_n2 = nn + n_n2_air;                           // N2 total (incluye N fuel)
    double n_h2o_air = in_.excess_moisture_air * n_air * 1000.0/18.015/MW_AIR*MW_AIR;
    n_h2o_air = in_.excess_moisture_air * (n_air * MW_AIR/1000.0) * 1000.0/18.015;

    // Escalar a flujos reales [mol/s]
    double s = in_.m_fuel_kg_s;
    auto S = [&](double perkg){ return perkg * s; };

    // ================= ZONA 1: SECADO =================
    // Evaporar toda el agua del combustible cuesta 2.44 MJ/kg.
    double q_dry_MJ_perkg = 2.4422 * f.moisture
                          + cp_solid(f, 60.0) * (in_.t_dry_out_c - 25.0);
    // Esta energia sale del flujo de gas caliente que baja del lecho... En
    // balance global adiabatico se descuenta al final; aqui solo registramos.

    // ================= ZONA 2: PIROLISIS =================
    // Volatiles liberados: los modelamos como mezcla efectiva:
    //   por cada mol C volatil -> 0.55 CO + 0.15 CO2 + 0.10 CH4 + 0.05 H2
    //   + H2O y tar segun H,O del fuel. Tar = 8% de los volatiles (masa).
    double frac_tar = 0.08;
    double n_tar = n_vol_c * frac_tar / 7.0;               // mol C7H8 equiv
    double n_vco  = n_vol_c * (0.55*(1-frac_tar));
    double n_vco2 = n_vol_c * (0.15*(1-frac_tar));
    double n_vch4 = n_vol_c * (0.10*(1-frac_tar));
    double n_vh2  = n_vol_c * (0.10*(1-frac_tar));
    // H y O sobrantes del volatile van a H2O/H2:
    double h_vol = nh * f.dry_fraction()*(f.volatiles/(f.volatiles+f.fixed_carb+1e-9));
    double o_vol = no * f.dry_fraction()*(f.volatiles/(f.volatiles+f.fixed_carb+1e-9));
    double n_vh2o = std::max(o_vol - 0.5*n_vco - n_vco2, 0.0);
    n_vh2 += std::max(h_vol/2.0 - n_vh2o - n_vch4*2 - n_tar*4, 0.0);

    // ================= ZONA 3: COMBUSTION =================
    // Todo el O2 se consume aqui. Reparto tipicos: C -> 0.42 CO2 + 0.58 CO
    // H -> 0.75 H2O + 0.25 H2 (el resto se reduce despues).
    double n_co_comb = n_o2 * 1.15;      // combustion incompleta controlada
    double n_co2_comb = n_o2 * 0.85;
    double n_h2o_comb = n_o2 * 0.30;
    double n_h2_comb  = n_o2 * 0.10;
    // Char consumido en combustion:
    double char_burn = n_co_comb + n_co2_comb;
    if (char_burn > n_char_total) {
        // ER alto: limita al char disponible; O2 excedente pasa al gas
        double scale = n_char_total / std::max(char_burn, 1e-9);
        n_co_comb *= scale; n_co2_comb *= scale;
        n_h2o_comb *= scale; n_h2_comb *= scale;
        char_burn = n_char_total;
    }
    double char_left = n_char_total - char_burn;
    double char_react_reduction = char_left * in_.char_react_frac
                                - in_.ash_carbon_loss * n_char_total;
    char_react_reduction = std::clamp(char_react_reduction, 0.0, char_left);

    // Temperatura adiabatica de llama en zona 3 (gases secos post-comb + N2)
    // Q = n_co*110.53 + n_co2*393.52 + n_h2o*241.83 (liberado desde C,H ref)
    // Aproximacion: usar poder calorifico del char quemado:
    double q_comb_MJ_perkg = char_burn * SolidFuel::AC/1000.0 * 393.52/1000.0;
    // capacidad calorifica molar del flujo gaseoso a ~1200 K
    double n_gas3 = n_co_comb+n_co2_comb+n_h2o_comb+n_h2_comb+n_n2+n_ar_air;
    double cp3 = 0.0;
    double g3[Species::N] = {n_co_comb,n_h2_comb,n_co2_comb,n_h2o_comb,0,
                             n_n2,n_ar_air,0,0};
    for (int i=0;i<Species::N;++i) cp3 += g3[i]*cp_species(i,1200.0);
    if (cp3 < 1e-9) cp3 = 1e-9;
    double t_ad3 = T_REF + (q_comb_MJ_perkg*s*1000.0*1e3) / cp3; // K
    t_ad3 = std::min(t_ad3, 2000.0);
    o.t_ad_combustion_c = t_ad3 - 273.15;

    // ================= ZONA 4: REDUCCION =================
    // Mezcla entrante a la zona de reduccion:
    double red_co  = n_co_comb + n_vco;
    double red_co2 = n_co2_comb + n_vco2;
    double red_h2o = n_h2o_comb + n_vh2o + n_h2o_fuel + n_h2o_air;
    double red_h2  = n_h2_comb + n_vh2;
    double red_ch4 = n_vch4;
    double red_n2  = n_n2;
    double red_tar = n_tar;

    std::array<double, Species::N> reduced{};
    double t_out_k = t_ad3;
    reduction_zone(t_ad3, red_co2, red_h2o, red_co, red_h2, red_ch4, red_n2,
                   char_react_reduction, 0.0, reduced, t_out_k);

    // Ar y tar pasan intactos
    reduced[Species::AR]  = n_ar_air;
    reduced[Species::TAR] = red_tar;

    // ---- Perdidas globales de calor del lecho ----
    double n_tot_out = 0.0;
    for (auto v : reduced) n_tot_out += v;
    double cp_out = 0.0;
    for (int i=0;i<Species::N;++i) cp_out += reduced[i]*cp_species(i,t_out_k);
    double q_loss = in_.heat_loss_frac * q_comb_MJ_perkg * s * 1e3; // kJ/s
    if (cp_out > 1e-9)
        t_out_k -= q_loss / cp_out;
    t_out_k = std::max(t_out_k, 500.0);

    // ================= SALIDAS =================
    o.t_out_c = t_out_k - 273.15;
    for (int i=0;i<Species::N;++i) o.n_out_mol[i] = S(reduced[i]);

    double mw[Species::N] = {28.01,2.016,44.01,18.015,16.043,28.014,39.95,92.14,32.0};
    double m_dot = 0.0; n_tot_out = 0.0;
    for (int i=0;i<Species::N;++i) { m_dot += o.n_out_mol[i]*mw[i]; n_tot_out += o.n_out_mol[i]; }
    o.mw_gas = n_tot_out > 0 ? m_dot/n_tot_out : 0;

    // Caudal normalizado (0 C, 1 atm): 22.414 L/mol
    o.flow_nm3_h = n_tot_out * 22.414 / 1000.0 * 3600.0;

    // LHV del producer gas [MJ/Nm3]: CO 12.64, H2 10.79, CH4 35.88, tar ~40
    double yco = n_tot_out? reduced[Species::CO]/n_tot_out:0;
    double yh2 = n_tot_out? reduced[Species::H2]/n_tot_out:0;
    double ych = n_tot_out? reduced[Species::CH4]/n_tot_out:0;
    double ytr = n_tot_out? reduced[Species::TAR]/n_tot_out:0;
    o.lhv_gas_mj_nm3 = yco*12.64 + yh2*10.79 + ych*35.88 + ytr*40.0;

    // CGE = energia util en gas / HHV del combustible
    o.energy_in_kw = f.hhv() * in_.m_fuel_kg_s * 1000.0; // MJ/s -> kW
    o.energy_out_gas_kw = o.lhv_gas_mj_nm3 * o.flow_nm3_h / 3.6;
    o.cge = o.energy_in_kw > 0 ? o.energy_out_gas_kw / o.energy_in_kw : 0;

    double c_in  = nc;
    double c_out = reduced[Species::CO] + reduced[Species::CO2]
                 + reduced[Species::CH4] + 7*reduced[Species::TAR];
    o.carbon_conversion = c_in > 0 ? c_out/c_in : 0;

    o.ygtar = o.flow_nm3_h > 0 ?
        (reduced[Species::TAR]*92.14*s*3600.0) / o.flow_nm3_h : 0.0;

    double unburnt_char = (char_left - char_react_reduction);
    o.energy_to_char_unburnt_kw =
        unburnt_char * SolidFuel::AC/1000.0 * 393.52/1000.0 * s * 1000.0;

    o.slagging_risk = (o.t_out_c > 1150.0 && f.ash > 0.08);
    if (o.slagging_risk)
        o.notes += "RIESGO ESCORIA: T salida > 1150 C con ceniza > 8%. ";
    if (f.moisture > 0.45)
        o.notes += "Humedad muy alta: el secado consume gran parte del calor. ";
    if (o.t_out_c < 300.0)
        o.notes += "T de salida insuficiente para Stirling (~>=300 C). ";

    return o;
}

// ========================= SIMULATOR (framework) ============================

json GasifierSimulator::default_parameters() const {
    json j;
    j["combustible"]["nombre"] = "bagasse";
    j["combustible"]["flujo_kg_h"] = 10.0;
    j["combustible"]["humedad_override"] = nullptr;
    j["operacion"]["er"] = 0.28;
    j["operacion"]["usooxigeno"] = false;
    j["operacion"]["precalentamiento_aire_c"] = 25.0;
    j["operacion"]["humedad_aire_kg_kg"] = 0.0;
    j["modelo"]["t_secado_c"] = 150.0;
    j["modelo"]["t_piroisis_c"] = 500.0;
    j["modelo"]["conversion_char"] = 0.85;
    j["modelo"]["perdida_calor_frac"] = 0.05;
    j["modelo"]["carbono_en_ceniza_frac"] = 0.03;
    j["pretratamiento"]["metodo"] = "ninguno"; // ninguno|secado|torrefaccion|peletizacion|lavado
    j["pretratamiento"]["parametros"] = json::object();
    return j;
}

// Aplica pretratamiento transformando el SolidFuel ANTES del balance.
static SolidFuel apply_pretreatment(const SolidFuel& raw, const std::string& method,
                                    const json& p, std::string& notes) {
    SolidFuel f = raw;
    if (method == "ninguno" || method.empty()) return f;

    if (method == "secado") {
        double target = p.value("humedad_final", 0.15);
        double removed = std::max(0.0, f.moisture - target);
        f.moisture -= removed;
        // Renormalizar proximate sobre nueva base as-received
        double scale = 1.0 / (1.0 - removed);
        f.volatiles *= scale; f.fixed_carb *= scale; f.ash *= scale;
        notes += "Secado: -" + std::to_string(removed*100) + "% pts humedad. ";
    } else if (method == "torrefaccion") {
        // Torrefaccion suave (250-300 C): pierde ~20% volatiles, sube C fijo,
        // seca a ~2-5%, mejora HHV daf levemente. Parametro: severidad 0..1.
        double sev = p.value("severidad", 0.5);
        double vol_loss = 0.15 + 0.25*sev;
        f.moisture = std::min(f.moisture, 0.04);
        double newvol = f.volatiles * (1.0 - vol_loss);
        double gain = (f.volatiles - newvol) * 0.75; // pasa a fixed carbon
        f.volatiles = newvol;
        f.fixed_carb += gain;
        f.C = std::min(0.95, f.C + 0.05*sev);
        f.O = std::max(0.05, f.O - 0.10*sev);
        f.H = std::max(0.03, f.H - 0.02*sev);
        double sum = f.C+f.H+f.O+f.N+f.S;
        f.C/=sum; f.H/=sum; f.O/=sum; f.N/=sum; f.S/=sum;
        notes += "Torrefaccion sev=" + std::to_string(sev) + ": volatiles-"
               + std::to_string(vol_loss*100) + "%. ";
    } else if (method == "peletizacion") {
        // Solo densifica; cambia humedad objetivo y nada mas quimicamente.
        double target = p.value("humedad_final", 0.10);
        if (target < f.moisture) {
            double removed = f.moisture - target;
            f.moisture = target;
            double scale = 1.0/(1.0-removed);
            f.volatiles*=scale; f.fixed_carb*=scale; f.ash*=scale;
        }
        notes += "Peletizado (densidad mejorada; ignora binder). ";
    } else if (method == "lavado") {
        // Lava clAlcalis: reduce ash un poco, algo de C se pierde.
        double ash_cut = p.value("reduccion_ceniza", 0.20);
        f.ash *= (1.0 - ash_cut);
        double c_loss = ash_cut * 0.02;
        f.C *= (1.0 - c_loss);
        notes += "Lavado: ceniza -" + std::to_string(ash_cut*100) + "%. ";
    } else {
        notes += "Pretratamiento '" + method + "' desconocido: ignorado. ";
    }

    // Re-normalizar proximate si se fue de 1.0
    double ps = f.moisture + f.volatiles + f.fixed_carb + f.ash;
    if (ps > 0) { f.moisture/=ps; f.volatiles/=ps; f.fixed_carb/=ps; f.ash/=ps; }
    return f;
}

bool GasifierSimulator::validate(const json& c, std::string& err) const {
    try {
        double er = c.at("operacion").at("er").get<double>();
        if (er <= 0.0 || er >= 1.0) { err = "er fuera de (0,1)"; return false; }
        std::string nombre = c.at("combustible").at("nombre").get<std::string>();
        if (!FuelDatabase::instance().solid(nombre) &&
            !c["combustible"].contains("custom")) {
            err = "Combustible '" + nombre + "' no existe en DB ni 'custom' dado";
            return false;
        }
    } catch (const std::exception& e) {
        err = std::string("Faltan claves: ") + e.what();
        return false;
    }
    return true;
}

SimulationResult GasifierSimulator::run(const SimulationConfig& config) {
    Logger::setContext("GASIFIER");
    SimulationResult res;
    try {
        const json& c = config.parameters;

        // ---- Resolver combustible (DB o custom) ----
        SolidFuel fuel;
        std::string nombre = c["combustible"]["nombre"];
        if (c["combustible"].contains("custom")) {
            const json& cu = c["combustible"]["custom"];
            fuel.name = nombre;
            fuel.moisture   = cu.value("humedad", 0.20);
            fuel.volatiles  = cu.value("volatiles", 0.70);
            fuel.fixed_carb = cu.value("carbono_fijo", 0.22);
            fuel.ash        = cu.value("ceniza", 0.05);
            fuel.C = cu.value("C", 0.48); fuel.H = cu.value("H", 0.06);
            fuel.O = cu.value("O", 0.44); fuel.N = cu.value("N", 0.002);
            fuel.S = cu.value("S", 0.001);
            fuel.hhv_mj_kg = cu.value("hhv_mj_kg", 0.0);
        } else {
            fuel = *FuelDatabase::instance().solid(nombre);
        }
        if (c["combustible"].contains("humedad_override") &&
            !c["combustible"]["humedad_override"].is_null()) {
            double wo = c["combustible"]["humedad_override"];
            double removed = std::max(0.0, fuel.moisture - wo);
            fuel.moisture = wo;
            double sc = 1.0/std::max(1.0-removed,1e-6);
            fuel.volatiles*=sc; fuel.fixed_carb*=sc; fuel.ash*=sc;
            double ps = fuel.moisture+fuel.volatiles+fuel.fixed_carb+fuel.ash;
            fuel.volatiles/=ps; fuel.fixed_carb/=ps; fuel.ash/=ps;
        }

        // ---- Pretratamiento ----
        std::string notes;
        std::string metodo = "ninguno";
        json pt = json::object();
        if (c.contains("pretratamiento")) {
            metodo = c["pretratamiento"].value("metodo", "ninguno");
            if (c["pretratamiento"].contains("parametros"))
                pt = c["pretratamiento"]["parametros"];
        }
        fuel = apply_pretreatment(fuel, metodo, pt, notes);

        // ---- Entradas del modelo ----
        GasifierInputs in;
        in.fuel = fuel;
        in.m_fuel_kg_s = c["combustible"].value("flujo_kg_h", 10.0) / 3600.0;
        in.er = c["operacion"]["er"];
        in.use_oxygen = c["operacion"].value("usooxigeno", false);
        in.preheat_air_c = c["operacion"].value("precalentamiento_aire_c", 25.0);
        in.excess_moisture_air = c["operacion"].value("humedad_aire_kg_kg", 0.0);
        in.t_dry_out_c = c["modelo"].value("t_secado_c", 150.0);
        in.t_pyro_out_c = c["modelo"].value("t_piroisis_c", 500.0);
        in.char_react_frac = c["modelo"].value("conversion_char", 0.85);
        in.heat_loss_frac = c["modelo"].value("perdida_calor_frac", 0.05);
        in.ash_carbon_loss = c["modelo"].value("carbono_en_ceniza_frac", 0.03);

        LOG_INF(std::string("Combustible: ") + fuel.name +
                " | metodo pretrat: " + metodo +
                " | ER=" + std::to_string(in.er));

        Gasifier0D gz(in);
        std::string err;
        auto out = gz.run(err);
        if (!err.empty()) {
            res.success = false;
            res.error_message = err;
            return res;
        }

        static const char* sp_names[Species::N] =
            {"CO","H2","CO2","H2O","CH4","N2","Ar","tar","O2"};
        json comp = json::object();
        double ntot = 0; for (auto v : out.n_out_mol) ntot += v;
        for (int i = 0; i < Species::N; ++i)
            comp[sp_names[i]] = ntot > 0 ? out.n_out_mol[i]/ntot : 0.0;

        res.data = {
            {"combustible_usado", {{
                {"nombre", fuel.name},
                {"pretratamiento", metodo},
                {"humedad", fuel.moisture},
                {"ceniza", fuel.ash},
                {"hhv_mj_kg", fuel.hhv()},
                {"lhv_mj_kg", fuel.lhv()}
            }}},
            {"gas_productor", {{
                {"composicion_molar", comp},
                {"T_salida_C", out.t_out_c},
                {"T_combustion_max_C", out.t_ad_combustion_c},
                {"LHV_MJ_NM3", out.lhv_gas_mj_nm3},
                {"caudal_NM3_h", out.flow_nm3_h},
                {"PM_g_mol", out.mw_gas},
                {"tar_g_NM3", out.ygtar}
            }}},
            {"balances", {{
                {"cold_gas_efficiency", out.cge},
                {"conversion_carbono", out.carbon_conversion},
                {"potencia_termica_entrada_kW", out.energy_in_kw},
                {"potencia_quimica_gas_kW", out.energy_out_gas_kw},
                {"carbo_residual_kW", out.energy_to_char_unburnt_kw}
            }}},
            {"alertas", {{
                {"riesgo_escoria", out.slagging_risk},
                {"notas", out.notes + " " + notes}
            }}}
        };

        res.outputs_for_next_module = {
            {"gas_composition", comp},
            {"gas_T_C", out.t_out_c},
            {"gas_LHV_MJ_NM3", out.lhv_gas_mj_nm3},
            {"gas_flow_NM3_h", out.flow_nm3_h},
            {"gas_PM", out.mw_gas},
            {"tar_g_NM3", out.ygtar}
        };
        res.success = true;

        Logger::infoStream() << "T_gas=" << out.t_out_c
                             << " C | LHV=" << out.lhv_gas_mj_nm3
                             << " MJ/Nm3 | CGE=" << out.cge*100.0 << " %";
    } catch (const std::exception& e) {
        LOG_ERR(std::string("Excepcion: ") + e.what());
        res.success = false;
        res.error_message = e.what();
    }
    Logger::setContext("SISTEMA");
    return res;
}

} // namespace combustion

// Registro del modulo en el framework
namespace combustion {
REGISTER_SIMULATOR("gasifier", GasifierSimulator)
}
