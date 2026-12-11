# Arquitectura física y matemática del simulador

Proyecto: Stirling 1 kWₑ (≥10 % eficiencia de conversión térmica) alimentado por
biomasa (bagazo, caña, pastos, madera, residuos sólidos procesados) o biogás
(digestión anaerobia). C++20 / GCC 16 / conda `combustion_cpp`.

## Cadena completa de módulos (pipeline)

```
[biochem]      digestión anaerobia  -> composición de biogás (CH4, CO2, H2S, H2O, NH3)
[prettreat]    desulfuración/secado -> biogás limpio; o secado/peletizado de biomasa
[gasifier]     gasificación         -> syngas (CO, H2, CH4, CO2, N2 si aireado)
[combustor]    combustión + llama   -> T_llama, perfil de calor en intercambiador caliente
[direct-fire]  QUEMA DIRECTA vs GASIFICACIÓN (módulo comparativo / decisión clave)
[heatpipe]     conducción/radiación -> gradiente T en el cabezal caliente del Stirling
[stirling]     termodinámica        -> Pₑ, Q_in, η global; verifica 1 kW con ΔT disponible
[optimize]     optimización         -> geometría ERG para maximizar T del gas de salida
```

Cada módulo es un `Simulator` registrado en el `Registry` existente y comunica
resultados vía `outputs_for_next_module` (ya soportado por la arquitectura).

---

## 1. Digestión anaerobia (`biochem`) — modelo ADM1 simplificado

Sistema de ODEs rígidas → **SUNDIALS CVODE** (disponible en el env: `sundials 7.5.0`).

Balance de sustrato particulado S_C (kg DQO/m³):

    dS_C/dt = -k_dis · S_C + Q_in/V · (S_C,in - S_C)     (hidrólisis de primer orden)

Producción de metano (Monod con inhibición por amonio y pH):

    μ_CH4 = μ_max · S_Ace/(K_S + S_Ace) · I_NH3 · I_pH
    I_NH3 = 1/(1 + (S_NH4/K_I,NH4)^n)                     (inhibición ~1500-3000 mg/L)
    r_CH4 = μ_CH4 · X_B                                  (kmol CH4/m³·d)

Composición resultante típica (entrada de `prettreat`/`combustor`):
CH₄ 50-65 %, CO₂ 30-45 %, H₂S 0-3 %, H₂O saturada a T_reactor (~35-55 °C).

Salida JSON esperada: `{y_CH4, y_CO2, y_H2S, y_H2O, flow_m3_h, T_K}`.

## 2. Tratamiento/filtrado (`prettreat`)

- H₂S: filtro de óxido de hierro o biofiltro. η_removal configurable (90-99 %).
- Humedad: condensación (psicrometría simple, Antoine para agua).
- Efecto energético: ΔP y consumo de bomba; penaliza LHV útil.

## 3. Gasificador (`gasifier`) — corazón del proyecto

### 3.1 Modelo de equilibrio (0D)
Para un ER (equivalence ratio) dado, minimizar G(T,P) (Cantera o Newton propio
sobre constantes de equilibrio). Especies base {C,H,O,N} + cenizas. Reacciones:

    Oxidación:      C + O₂ → CO₂            ΔH = -393,5 kJ/mol
    Parcial:        C + ½O₂ → CO             ΔH = -110,5 kJ/mol
    Boudouard:      C + CO₂ ⇌ 2CO            ΔH = +172,5 kJ/mol   (T > ~800 °C favorece CO)
    Agua-gas:       C + H₂O ⇌ CO + H₂        ΔH = +131,3 kJ/mol
    Shift:          CO + H₂O ⇌ CO₂ + H₂      ΔH = -41,2 kJ/mol
    Metanación:     C + 2H₂ ⇌ CH₄            ΔH = -74,8 kJ/mol    (T < ~700 °C)

Balance adiabático: Σ n_i·(ΔHf° + ∫cp dT)|_ent = misma suma|_salida → T_gasifica.
Con aire, el máximo de poder calorífico del syngas ocurre en **ER ≈ 0,25-0,35**,
con T de salida **700-1000 °C** (downdraft bien diseñado). El umbral de 300 °C
se supera holgadamente; los límites reales son: alquitrán si T < ~600 °C y
sinterizado de cenizas de bagazo (eutécticos K/Cl/Si) si T > ~950 °C.

### 3.2 Modelo dinámico 1D (lecho fijo downdraft)
Malla axial (Eigen; implícito con banded solve tipo cholmod/umfpack):

    Gas:    ρ_g u ∂T_g/∂z = h·a_p·(T_s - T_g) + Σ R_j·(-ΔH_j)
    Sólido: (1-ε)ρ_s c_ps ∂T_s/∂t = -h·a_p·(T_s - T_g) + r_sec·ΔH_sec

Zonas: Secado <150 °C | Pirólisis 250-500 °C | Oxidación 800-1200 °C | Reducción 400-900 °C.
Cinética de pirólisis (bagazo, McMillin): k = A·exp(-Ea/RT), A≈3,55e4 s⁻¹, Ea≈122,5 kJ/mol.
Transferencia convectiva gas-partícula: Ranz-Marshall Nu = 2 + 0,6·Re^0,5·Pr^(1/3).

### 3.3 Decisión: ¿quema directa en el hot-end?
- **Directo**: llama difusa 1100-1400 °C, pero ceniza alcalina abrasiva + hollín
  sobre tubos del intercambiador, ΔT irregular, sin control de localización de llama.
- **Gasificador + postcombustión**: gas limpio 700-1000 °C + quemador de syngas
  → llama estable, sin cenizas en el heat-exchanger, control fino de T_hot-end.
Hipótesis del modelo: directo NO recomendado para sólidos; SÍ para biogás limpio.
Se cuantificará vía arrastre de partículas (u* vs v_terminal) y deposition rate.

## 4. Combustión y transferencia de calor (`combustor`, `heatpipe`)

- Llama: Cantera PSR/frontera libre para T_ad mixes (biogás-aire φ=1: 1500-1800 °C).
- Radiación: Stefan-Boltzmann con ε_hollín 0,8-0,9; CO₂/H₂O emisores volumétricos
  → WSGGM simplificado de 2 bandas.
- Conducción al cabezal: q = k·A·ΔT/L (Inconel 625 k≈20 W/m·K a 800 °C).

## 5. Stirling (`stirling`) — Schmidt analítico primero

η_Carnot = 1 - T_cold/T_hot; T_hot=700 °C, T_cold=30 °C → η_C≈0,69;
η_real ≈ 0,3-0,5·η_C. Para 1 kWₑ con η_global ≥ 10 % → Q_in ≤ 10 kW en hot-end.
Dimensionado del gasificador: m_comb ≈ Q_in/LHV_eff.
LHV: bagazo seco ≈ 18,5 MJ/kg (45 % humedad ≈ 8 MJ/kg); biogás ≈ 20-24 MJ/m³.
La humedad del combustible es parámetro de primera clase.

## 6. Optimización (`optimize`)

Maximizar T_salida_syngas sujeto a:
    g₁: ER ∈ [0,15, 0,45]     g₂: T_lecho < 950 °C     g₃: PCV_salida > umbral Stirling
Variables: D/H lecho, tasa de alimentación, humedad, %O₂ (enriquecimiento sube T
sin dilución N₂ — caso frontera). Algoritmo: Nelder-Mead / PSO ligero con Eigen.

---

## Mapeo de dependencias (verificado contra `conda list`)

| Necesidad              | Paquete del env              | Uso                                     |
|------------------------|------------------------------|-----------------------------------------|
| Química/equilibrio     | libcantera(-devel) 3.2.0     | Gibbs min., mecanismos cinéticos (C++)  |
| ODEs rígidas           | sundials 7.5.0               | CVODE: ADM1 y transitorio 1D            |
| Álgebra                | eigen 5.0.1, suitesparse     | malla 1D, solves lineales               |
| Config                 | yaml-cpp, nlohmann_json      | ya en core/config.cpp                   |
| Formato/logs           | fmt, spdlog                  | opcionales sobre logger actual          |
| Testing                | catch2 3.16.1                | tests unitarios por módulo              |
| Plots                  | gnuplot (binario)            | perfiles T(z)                           |
| CFD 3D (no disponible) | falta MPI, gmsh, paraview    | documentado; fuera de alcance actual    |

## Orden de implementación propuesto

1. `fuel_db` (header-only): análisis ultimate (C,H,O,N,S,ash,mc) + LHV/HHV
   (Dulong modificada) para bagazo, madera, pastos, residuos, biogás.
2. `gasifier` 0D de equilibrio propio (sin depender aún de Cantera) → curva
   T_syngas vs ER; responde "¿necesito gasificador?".
3. `direct-fire`: comparación cuantitativa directo vs gasificador.
4. `biochem` + `prettreat` (ADM1 reducido con SUNDIALS) → vector de biogás.
5. `combustor` (T_ad + radiación 2-banda) y `heatpipe`.
6. `stirling` (Schmidt) → verificación 1 kWₑ / η ≥ 10 %.
7. `optimize` (NM/PSO sobre el modelo de gasificador).
