within;
package OrbitalTwoPhaseGPU
  // Self-contained; no dependency on Modelica.SIunits/Constants.

  package Units
    type Temperature = Real(final unit="K");
    type TemperatureDifference = Real(final unit="K");
    type Pressure = Real(final unit="Pa");
    type Density = Real(final unit="kg/m3");
    type DynamicViscosity = Real(final unit="Pa.s");
    type SpecificHeatCapacity = Real(final unit="J/(kg.K)");
    type SpecificEnthalpy = Real(final unit="J/kg");
    type ThermalConductivity = Real(final unit="W/(m.K)");
    type SurfaceTension = Real(final unit="N/m");
    type ThermalConductance = Real(final unit="W/K");
    type HeatFlux = Real(final unit="W/m2");
    type HeatFlowRate = Real(final unit="W");
    type Mass = Real(final unit="kg");
    type MassFlowRate = Real(final unit="kg/s");
    type Length = Real(final unit="m");
    type Diameter = Real(final unit="m");
    type Area = Real(final unit="m2");
    type Velocity = Real(final unit="m/s");
    type Power = Real(final unit="W");
    type RealUnitless = Real;
  end Units;

  // constants
  constant Real g_n = 9.80665 "Gravity [m/s2]";
  constant Real PI = 3.141592653589793;

  package Types
    import U = OrbitalTwoPhaseGPU.Units;

    record RohsenowInputs
      U.RealUnitless Csf "Surface-fluid constant C_sf (dimensionless)";
      U.RealUnitless n "Rohsenow exponent n";
      U.SpecificEnthalpy h_fg "Latent heat [J/kg]";
      U.Density rho_l "Liquid density [kg/m3]";
      U.Density rho_v "Vapor density [kg/m3]";
      U.DynamicViscosity mu_l "Liquid viscosity [Pa·s]";
      U.SpecificHeatCapacity cp_l "Liquid cp [J/(kg·K)]";
      U.ThermalConductivity k_l "Liquid k [W/(m·K)]";
      U.SurfaceTension sigma "Surface tension [N/m]";
    end RohsenowInputs;

    function Pr_l
      input RohsenowInputs p;
      output Real Pr;
    algorithm
      Pr := p.cp_l*p.mu_l/p.k_l;
    end Pr_l;

    // -------- Surface-effects extension --------
    record SurfaceParams
      U.Length Ra "Arithmetic surface roughness [m]";
      U.RealUnitless cosTheta "cos(contact angle) [-]";
      U.RealUnitless phi_mat "Material factor (0..1..)";
    end SurfaceParams;

    function surfaceFactor
      input SurfaceParams s;
      // Tunable coefficients/exponents (mild defaults)
      input Real a_Ra  = 1.0 "Roughness multiplier prefactor";
      input Real b_Ra  = 0.35 "Roughness exponent on (Ra/Ra_ref)";
      input Real a_cos = 1.0 "Wettability prefactor";
      input Real b_cos = 1.5 "Wettability exponent on cos(theta)";
      input Real a_mat = 1.0 "Material prefactor";
      input Real b_mat = 0.5 "Material exponent";
      input U.Length Ra_ref = 0.2e-6 "Reference roughness (e.g., 0.2 μm)";
      output Real F "Dimensionless surface enhancement factor";
    protected
      Real eps = 1e-9;
      Real cos_pos, phi_pos, Ra_norm;
      Real F_Ra, F_cos, F_mat;
    algorithm
      // Smoothed nonnegative clamps (avoid kinks and negatives)
      cos_pos := 0.5*(s.cosTheta + sqrt(s.cosTheta*s.cosTheta + eps*eps));
      phi_pos := 0.5*(s.phi_mat  + sqrt(s.phi_mat *s.phi_mat  + eps*eps));
      Ra_norm := s.Ra / max(Ra_ref, 1e-12);

      F_Ra  := a_Ra  * (1 + max(Ra_norm,0)^b_Ra);
      F_cos := a_cos * (cos_pos^b_cos);
      F_mat := a_mat * (phi_pos^b_mat);

      F := F_Ra * F_cos * F_mat;
    end surfaceFactor;

    function rohsenowHeatFluxSurf
      import U = OrbitalTwoPhaseGPU.Units;
      input U.Temperature Tw "Wall temperature";
      input U.Temperature Ts "Saturation temperature";
      input RohsenowInputs props;
      input SurfaceParams surf "Surface characteristics";
      input Real Csf_eff = props.Csf;
      input Real n_eff   = props.n;
      input U.TemperatureDifference eps_smooth = 0.2 "ΔT smoothing (K)";
      // Pass-through surface-factor parameters (same defaults as surfaceFactor)
      input Real a_Ra  = 1.0; input Real b_Ra  = 0.35;
      input Real a_cos = 1.0; input Real b_cos = 1.5;
      input Real a_mat = 1.0; input Real b_mat = 0.5;
      input U.Length Ra_ref = 0.2e-6;
      output U.HeatFlux qpp;
    protected
      Real F;
      U.HeatFlux q_base;
    algorithm
      // Base Rohsenow (with smoothing & effective Csf/n)
      q_base := rohsenowHeatFlux(
                  Tw, Ts, props,
                  Csf_eff=Csf_eff, n_eff=n_eff,
                  eps_smooth=eps_smooth);
      // Surface enhancement factor
      F := surfaceFactor(surf, a_Ra, b_Ra, a_cos, b_cos, a_mat, b_mat, Ra_ref);
      qpp := q_base * F;
    end rohsenowHeatFluxSurf;
    // -------------------------------------------
  end Types;

  package Defaults
    // Default fluid so every 'props' parameter has a value
    constant Types.RohsenowInputs AIFluid =
      Types.RohsenowInputs(
        Csf=0.011,
        n=1.7,
        h_fg=2.1e5,
        rho_l=1200,
        rho_v=8.0,
        mu_l=3.0e-4,
        cp_l=2000,
        k_l=0.12,
        sigma=0.012);

    // Surface defaults (benign so F≈1 when disabled)
    // Plain copper, lightly polished: Ra ~0.2 μm, θ ~20° → cosθ ≈ 0.94
    constant Types.SurfaceParams PlainCopper =
      Types.SurfaceParams(Ra=0.2e-6, cosTheta=0.94, phi_mat=1.0);

    // Example hydrophobic (θ ~100° → cosθ ≈ -0.17), slightly less than copper
    constant Types.SurfaceParams HydrophobicDemo =
      Types.SurfaceParams(Ra=0.2e-6, cosTheta=-0.17, phi_mat=0.9);
  end Defaults;

  // --------- Correlations ----------
  function rohsenowHeatFlux "Rohsenow pool-boiling heat flux q'' [W/m2]"
    import U = OrbitalTwoPhaseGPU.Units;
    input U.Temperature Tw "Wall temperature";
    input U.Temperature Ts "Saturation temperature";
    input Types.RohsenowInputs props;
    input Real Csf_eff = props.Csf;
    input Real n_eff = props.n;
    input U.TemperatureDifference eps_smooth = 0.2
      "Smoothing (K) for max(Tw - Ts, 0)";
    output U.HeatFlux qpp;
  protected
    Real Pr = Types.Pr_l(props);
    U.TemperatureDifference dT, dT_smooth;
    Real Kgrav;
  algorithm
    dT := Tw - Ts;
    // smooth max(dT,0): 0.5*(dT + sqrt(dT^2 + eps^2))
    dT_smooth := 0.5*(dT + sqrt(dT*dT + eps_smooth*eps_smooth));
    if dT_smooth <= 0 then
      qpp := 0;
    else
      Kgrav := sqrt(g_n*(props.rho_l - props.rho_v)/props.sigma);
      qpp := props.mu_l*props.h_fg*Kgrav *
             ((props.cp_l*dT_smooth)/(Csf_eff*props.h_fg*(Pr^n_eff)))^3;
    end if;
  end rohsenowHeatFlux;

  function zuberCHF "Zuber CHF [W/m2]"
    input Types.RohsenowInputs p;
    output Units.HeatFlux qpp_CHF;
  algorithm
    qpp_CHF := 0.131 * p.h_fg * p.rho_v * (p.sigma*g_n*(p.rho_l - p.rho_v))^0.25;
  end zuberCHF;

  // --------- Boiling boundary element ----------
  model BoilingRohsenow
    import U = OrbitalTwoPhaseGPU.Units;

    parameter U.Area A = 8e-4 "Wetted boiling area [m2] (default 8 cm^2)";
    parameter Types.RohsenowInputs props = Defaults.AIFluid
      "Rohsenow inputs (defaults provided)";
    parameter Real microstructureFactor = 0.6 "Multiplier on C_sf (<1 ⇒ more nucleation)";
    parameter Real n_corr = props.n;
    parameter Boolean enableCHF = true "Clip at CHF guard?";
    parameter Real chfMargin = 0.8 "Fraction of Zuber CHF";
    parameter Real chfBoost = 2.5 "CHF boost due to microstructure/distribution (≥1)";
    parameter U.HeatFlux qpp_max_default = chfMargin*chfBoost*zuberCHF(props);

    // >>> surface effects <<<
    parameter Types.SurfaceParams surf = Defaults.PlainCopper
      "Surface characteristics (Ra, cosθ, material factor)";
    parameter Boolean enableSurfaceEffects = false
      "Multiply base Rohsenow by F_surf?";
    parameter Real Fsurf_gain = 1.0 "Extra gain on F_surf (1=nominal)";
    // Expose exponents for tuning if desired
    parameter Real a_Ra  = 1.0;
    parameter Real b_Ra  = 0.35;
    parameter Real a_cos = 1.0;
    parameter Real b_cos = 1.5;
    parameter Real a_mat = 1.0;
    parameter Real b_mat = 0.5;
    parameter U.Length Ra_ref = 0.2e-6 "Ref roughness";

    // >>> runtime gain (exposed up to FMU) <<<
    Modelica.Blocks.Interfaces.RealInput microGain "Runtime gain on microstructureFactor (1=nominal)";
    parameter Real micro_eps = 1e-6 "Smoothing for microGain";

    Modelica.Thermal.HeatTransfer.Interfaces.HeatPort_a wall;
    Modelica.Thermal.HeatTransfer.Interfaces.HeatPort_b fluid;

    U.HeatFlux qpp_raw;
    U.HeatFlux qpp;
    U.HeatFlowRate Q;
    Real microEff "Effective (microstructureFactor * smoothed microGain)";
  equation
    // Positive, smooth gain: 0.5*(g + sqrt(g^2 + eps^2)) >= eps/2
    microEff = microstructureFactor * (0.5*(microGain + sqrt(microGain*microGain + micro_eps*micro_eps)));

    // Base or surface-augmented Rohsenow
    if enableSurfaceEffects then
      qpp_raw = Types.rohsenowHeatFluxSurf(
                  wall.T, fluid.T, props,
                  surf,
                  Csf_eff=props.Csf*microEff, n_eff=n_corr,
                  a_Ra=a_Ra, b_Ra=b_Ra, a_cos=a_cos, b_cos=b_cos,
                  a_mat=a_mat, b_mat=b_mat, Ra_ref=Ra_ref) * Fsurf_gain;
    else
      qpp_raw = rohsenowHeatFlux(
                  wall.T, fluid.T, props,
                  Csf_eff=props.Csf*microEff, n_eff=n_corr);
    end if;

    // CHF guard
    qpp = if enableCHF then noEvent(min(qpp_raw, qpp_max_default)) else qpp_raw;

    Q = A*qpp;
    // Heat enters wall, leaves fluid
    wall.Q_flow = Q;
    fluid.Q_flow = -Q;
  end BoilingRohsenow;

  // --------- Passive loop (thermosiphon ODE) ----------
  model ThermosiphonHydraulics
    import U = OrbitalTwoPhaseGPU.Units;

    // Geometry / properties
    parameter U.Length H = 0.5 "Vertical lift [m]";
    parameter U.Length L_riser = 0.7 "Riser length [m]";
    parameter U.Length L_down = 0.7 "Downcomer length [m]";
    parameter U.Diameter D = 0.006 "Hydraulic diameter [m]";
    parameter U.Area A = PI*D^2/4 "Flow area [m2]";
    parameter U.Density rho_l = 1200 "Liquid density [kg/m3]";
    parameter U.Density rho_v = 20 "Vapor density [kg/m3]";
    parameter U.DynamicViscosity mu_l = 3e-4 "Liquid viscosity [Pa·s]";

    // Friction model
    parameter Real fFric = 0.02 "Darcy friction factor";
    parameter Real K_minor = 2.0 "Minor-loss coefficient";
    parameter Real gamma = 0.5 "Avg quality factor along riser";
    parameter U.MassFlowRate mEvap_min = 1e-6 "Floor for division (kg/s)";

    // Robustness knobs
    parameter Real phi_max = 900.0 "Cap on two-phase friction multiplier";
    parameter U.Velocity v_max = 20.0 "Velocity cap for dynamic head [m/s]";
    parameter U.MassFlowRate der_m_max = 5.0 "Max |dm/dt| for stability [kg/s2]";
    parameter Real rho_floor = 0.1 "Min density to avoid 1/0 [kg/m3]";
    parameter Real mu_floor = 1e-9 "Min viscosity to avoid 1/0 [Pa·s]";

    // Inputs
    input U.HeatFlowRate Q_evap "Evaporation heat [W]";
    input U.SpecificEnthalpy h_fg "Latent heat [J/kg]";

    // States & outputs
    U.MassFlowRate m_flow(start=0.02, min=-1e6, max=1e6) "Loop mass flow [kg/s]";
    Real x_riserAvg(min=0, max=0.99) "Avg quality";
    U.Pressure dp_buoy "Buoyancy head [Pa]";
    U.Pressure dp_fric "Friction losses [Pa]";

  protected
    U.MassFlowRate m_evap;
    U.Velocity v;
    U.Density rho_mix;
    Real phi;
    U.Pressure dp_riser;
    U.Pressure dp_down;
    U.Pressure dp_minor;
    Real Re;
    parameter U.Length L_tot = L_riser + L_down;
    Real q_dyn;
    Real q_dyn_eff;
    Real rho_l_eff;
    Real rho_v_eff;
    Real mu_l_eff;
    Real der_unclamped;

  equation
    rho_l_eff = max(rho_l, rho_floor);
    rho_v_eff = max(rho_v, rho_floor);
    mu_l_eff = max(mu_l, mu_floor);

    m_evap = max(Q_evap/h_fg, 0);
    x_riserAvg = min(gamma * m_evap / max(abs(m_flow), mEvap_min), 0.99);

    rho_mix = 1.0 / ( x_riserAvg/rho_v_eff + (1 - x_riserAvg)/rho_l_eff );

    dp_buoy = g_n * H * (rho_l_eff - rho_mix);

    // Velocity based on liquid density (robust and simple)
    v = m_flow / (rho_l_eff*A + 1e-12);

    q_dyn = v*abs(v);
    q_dyn_eff = q_dyn / (1 + abs(q_dyn)/(v_max*v_max));

    Re = rho_l_eff*abs(v)*D/mu_l_eff + 1e-6;

    phi = min((1 + 20*x_riserAvg)^2, phi_max);

    dp_riser = fFric*phi*(L_riser/D) * 0.5*rho_l_eff*q_dyn_eff;
    dp_down  = fFric*(L_down /D) * 0.5*rho_l_eff*q_dyn_eff;
    dp_minor = K_minor * 0.5*rho_l_eff*q_dyn_eff;

    dp_fric = dp_riser + dp_down + dp_minor;

    der_unclamped = (A/L_tot) * (dp_buoy - dp_fric);

    der(m_flow) = noEvent(
      if der_unclamped >  der_m_max then  der_m_max else
      if der_unclamped < -der_m_max then -der_m_max else der_unclamped);
  end ThermosiphonHydraulics;

  // --------- Condenser (hardened UA; runtime gains) ----------
  model CondenserUA
    import U = OrbitalTwoPhaseGPU.Units;

    parameter U.ThermalConductance UA0 = 25.0 "Base UA [W/K]";
    parameter U.ThermalConductance UA_flowGain = 80.0 "Added UA * sqrt(m_eff)";
    parameter U.Temperature T_amb = 298.15 "Ambient [K]";
    parameter Real m_eps = 1e-10 "Smoothing for abs(m_flow) [kg/s]";
    parameter Real m_min = 1e-6 "Strictly positive floor for mass flow in UA [kg/s]";

    // >>> runtime gains (exposed up to FMU) <<<
    Modelica.Blocks.Interfaces.RealInput UA0Gain "Gain on UA0 (1=nominal)";
    Modelica.Blocks.Interfaces.RealInput UAflowGain "Gain on UA_flowGain (1=nominal)";
    parameter Real gain_eps = 1e-12 "Smoothing for gains";

    input U.MassFlowRate m_flow;

    Modelica.Thermal.HeatTransfer.Interfaces.HeatPort_a fluid;
    Modelica.Thermal.HeatTransfer.Sources.FixedTemperature ambient(T=T_amb);

    U.HeatFlowRate Q_rejected; // Public so the top-level can echo it
    U.ThermalConductance UA "Effective UA used [W/K]";

  protected
    Real m_abs;
    Real m_eff;
    Real g0_pos, gf_pos;

  equation
    m_abs = sqrt(m_flow*m_flow + m_eps*m_eps);
    m_eff = m_min + m_abs;

    g0_pos = 0.5*(UA0Gain + sqrt(UA0Gain*UA0Gain + gain_eps*gain_eps));
    gf_pos = 0.5*(UAflowGain + sqrt(UAflowGain*UAflowGain + gain_eps*gain_eps));

    UA = UA0*g0_pos + UA_flowGain*gf_pos*sqrt(m_eff);

    // Condenser receives heat from node
    fluid.Q_flow = UA*(fluid.T - ambient.port.T);
    Q_rejected   = UA*(fluid.T - ambient.port.T);
  end CondenserUA;

  // --------- Cold plate ----------
  model ColdPlate
    import U = OrbitalTwoPhaseGPU.Units;

    parameter U.Mass C_chip = 0.02 "Chip+lid mass [kg]";
    parameter U.SpecificHeatCapacity cp_chip = 385 "Chip+lid cp [J/kgK]";
    parameter U.ThermalConductance G_cu = 100.0 "Chip→surface conductance [W/K]";
    parameter Types.RohsenowInputs props = Defaults.AIFluid "Rohsenow inputs (defaults provided)";
    parameter U.Area A = 8e-4 "Boiling area [m2]";
    parameter Real microstructureFactor = 0.6;
    parameter U.Temperature T_start = 353.15 "Initial chip temp [K]";

    // pass-through runtime gain
    Modelica.Blocks.Interfaces.RealInput microGain "Runtime gain on microstructureFactor";

    Modelica.Thermal.HeatTransfer.Interfaces.HeatPort_a chip;
    Modelica.Thermal.HeatTransfer.Interfaces.HeatPort_b fluid;

    Modelica.Thermal.HeatTransfer.Components.HeatCapacitor C(
      C=C_chip*cp_chip, T(start=T_start));
    Modelica.Thermal.HeatTransfer.Components.ThermalConductor Cu(G=G_cu);

    OrbitalTwoPhaseGPU.BoilingRohsenow boil(
      A=A, props=props, microstructureFactor=microstructureFactor);

    U.Temperature T_chip;
    U.Temperature T_wall;
    U.HeatFlowRate Q_boiling;

  equation
    connect(microGain, boil.microGain);

    connect(chip, C.port);
    connect(C.port, Cu.port_a);
    connect(Cu.port_b, boil.wall);
    connect(boil.fluid, fluid);

    T_chip   = C.port.T;
    T_wall   = boil.wall.T;
    Q_boiling = A*boil.qpp;
  end ColdPlate;

  // --------- Top-level system (FMU-ready) ----------
  model GPU_Thermosiphon_System
    import U = OrbitalTwoPhaseGPU.Units;

    parameter Types.RohsenowInputs props = Defaults.AIFluid "Rohsenow at design Tsat";
    parameter U.Temperature Tsat0 = 343.15 "Initial Tsat [K]";
    parameter U.Area A_boil = 8e-4 "Boiling area [m2]";
    parameter U.Length H = 0.5 "Lift [m]";
    parameter U.Length L_riser=0.7, L_down=0.7 "Leg lengths [m]";
    parameter U.Diameter D = 0.006 "Leg diameter [m]";
    parameter Real microstructureFactor = 0.6;
    parameter U.ThermalConductance UA0 = 25;
    parameter U.ThermalConductance UA_flowGain = 80;
    parameter U.Temperature T_amb = 298.15;
    parameter U.Power P_fans = 0;

    // Inputs
    Modelica.Blocks.Interfaces.RealInput Q_chip "Applied chip heat [W]";

    // >>> new runtime inputs (all 1.0 for nominal) <<<
    Modelica.Blocks.Interfaces.RealInput u_micro  "Gain on microstructureFactor (1=nominal)";
    Modelica.Blocks.Interfaces.RealInput u_UA0    "Gain on UA0 (1=nominal)";
    Modelica.Blocks.Interfaces.RealInput u_UAflow "Gain on UA_flowGain (1=nominal)";

    // Outputs
    Modelica.Blocks.Interfaces.RealOutput T_chip      "Chip temperature [K]";
    Modelica.Blocks.Interfaces.RealOutput T_wall      "Boiling wall temperature [K]";
    Modelica.Blocks.Interfaces.RealOutput T_fluid     "Fluid node temperature [K]";
    Modelica.Blocks.Interfaces.RealOutput m_flow      "Mass flow [kg/s]";
    Modelica.Blocks.Interfaces.RealOutput x_riserAvg  "Avg riser quality [-]";
    Modelica.Blocks.Interfaces.RealOutput Q_rej       "Heat rejected [W]";
    Modelica.Blocks.Interfaces.RealOutput Q_boil      "Boiling heat [W]";
    Modelica.Blocks.Interfaces.RealOutput pPUE        "Partial PUE [-]";

    // Echo effective settings
    Modelica.Blocks.Interfaces.RealOutput microEff "Effective microstructure multiplier [-]";
    Modelica.Blocks.Interfaces.RealOutput UA_eff    "Effective condenser UA [W/K]";

    // Thermal network
    Modelica.Thermal.HeatTransfer.Sources.PrescribedHeatFlow GPU;
    Modelica.Blocks.Sources.RealExpression Qsig(y=Q_chip);

    Modelica.Thermal.HeatTransfer.Components.HeatCapacitor fluidNode(
      C=50, T(start=Tsat0));

    OrbitalTwoPhaseGPU.ColdPlate coldPlate(
      props=props, A=A_boil, microstructureFactor=microstructureFactor,
      G_cu=100, T_start=Tsat0 + 10);

    OrbitalTwoPhaseGPU.ThermosiphonHydraulics th(
      H=H, L_riser=L_riser, L_down=L_down, D=D,
      rho_l=props.rho_l, rho_v=props.rho_v, mu_l=props.mu_l);

    OrbitalTwoPhaseGPU.CondenserUA HX(
      UA0=UA0, UA_flowGain=UA_flowGain, T_amb=T_amb);

  equation
    // Apply external heat
    connect(Qsig.y, GPU.Q_flow);
    connect(GPU.port, coldPlate.chip);

    // Runtime gains wiring
    connect(u_micro,  coldPlate.microGain);
    connect(u_UA0,    HX.UA0Gain);
    connect(u_UAflow, HX.UAflowGain);

    // Fluid/condensing node
    connect(coldPlate.fluid, fluidNode.port);
    connect(HX.fluid,        fluidNode.port);

    // Hydraulics driven by latent heat
    th.Q_evap = coldPlate.Q_boiling;
    th.h_fg   = props.h_fg;

    HX.m_flow = th.m_flow;

    // Outputs
    T_chip     = coldPlate.T_chip;
    T_wall     = coldPlate.T_wall;
    T_fluid    = fluidNode.port.T;
    m_flow     = th.m_flow;
    x_riserAvg = th.x_riserAvg;
    Q_rej      = HX.Q_rejected;
    Q_boil     = coldPlate.Q_boiling;
    pPUE       = (Q_chip + P_fans)/max(Q_chip, 1e-6);

    // Echo effective settings
    microEff = coldPlate.boil.microEff;
    UA_eff   = HX.UA;
  end GPU_Thermosiphon_System;

  // --------- Examples (unchanged load profiles) ----------
  package Examples
    model StepLoad_Isobaric
      OrbitalTwoPhaseGPU.GPU_Thermosiphon_System sys(
        Tsat0=343.15, A_boil=8e-4, H=0.5, L_riser=0.7, L_down=0.7, D=0.006,
        microstructureFactor=0.55, UA0=25, UA_flowGain=80, T_amb=298.15, P_fans=0);

      // 200 W → 450 W → 300 W
      Modelica.Blocks.Sources.TimeTable powerProfile(
        table=[0,200; 20,200; 20.1,450; 120,450; 120.1,300; 300,300]);

      Modelica.Blocks.Sources.Constant one(k=1);
    equation
      connect(powerProfile.y, sys.Q_chip);
      // feed unity gains for standalone example
      connect(one.y, sys.u_micro);
      connect(one.y, sys.u_UA0);
      connect(one.y, sys.u_UAflow);

      annotation (experiment(StopTime=400, Interval=0.1, Tolerance=1e-6));
    end StepLoad_Isobaric;

    model Constant_20W
      OrbitalTwoPhaseGPU.GPU_Thermosiphon_System sys(
        Tsat0=343.15, A_boil=8e-4, microstructureFactor=0.55, UA0=25, UA_flowGain=80, T_amb=298.15);

      Modelica.Blocks.Sources.Constant P(k=20);
      Modelica.Blocks.Sources.Constant one(k=1);
    equation
      connect(P.y,   sys.Q_chip);
      connect(one.y, sys.u_micro);
      connect(one.y, sys.u_UA0);
      connect(one.y, sys.u_UAflow);

      annotation (experiment(StopTime=200, Interval=0.05, Tolerance=1e-6));
    end Constant_20W;
        model SurfaceCompare_StepLoad
        // Compare baseline vs. rough/wetting surface under identical load
  
        // === Common step-load profile: 200 W → 450 W → 300 W ===
        Modelica.Blocks.Sources.TimeTable powerProfile(
          table=[0,200; 20,200; 20.1,450; 120,450; 120.1,300; 300,300]);
  
        // Unity gains for runtime knobs
        Modelica.Blocks.Sources.Constant one(k=1);
  
        // ---------- System A: Smooth / baseline (surface effects OFF) ----------
        OrbitalTwoPhaseGPU.GPU_Thermosiphon_System sysSmooth(
          Tsat0=343.15, A_boil=8e-4, H=0.5, L_riser=0.7, L_down=0.7, D=0.006,
          microstructureFactor=0.55, UA0=25, UA_flowGain=80, T_amb=298.15, P_fans=0,
          // Turn OFF surface effects in the boiling element
          coldPlate(boil(
            enableSurfaceEffects=false
          ))
        );
  
        // ---------- System B: Rough + highly wetting (surface effects ON) ----------
        OrbitalTwoPhaseGPU.GPU_Thermosiphon_System sysRough(
          Tsat0=343.15, A_boil=8e-4, H=0.5, L_riser=0.7, L_down=0.7, D=0.006,
          microstructureFactor=0.55, UA0=25, UA_flowGain=80, T_amb=298.15, P_fans=0,
          // Enable and configure surface effects in the boiling element
          coldPlate(boil(
            enableSurfaceEffects=true,
            // Rougher copper: Ra = 3 µm; very wetting: cosθ ≈ 0.99; slight material boost
            surf(Ra=3e-6, cosTheta=0.99, phi_mat=1.05),
            // Optional tuning of exponents (a_* = 1 keeps scale; b_Ra a bit stronger)
            a_Ra=1.0, b_Ra=0.50,
            a_cos=1.0, b_cos=1.5,
            a_mat=1.0, b_mat=0.5,
            Ra_ref=0.2e-6,
            Fsurf_gain=1.0
          ))
        );
  
      equation
        // Feed identical chip power to both systems
        connect(powerProfile.y, sysSmooth.Q_chip);
        connect(powerProfile.y, sysRough.Q_chip);
  
        // Unity runtime gains
        connect(one.y, sysSmooth.u_micro);
        connect(one.y, sysSmooth.u_UA0);
        connect(one.y, sysSmooth.u_UAflow);
  
        connect(one.y, sysRough.u_micro);
        connect(one.y, sysRough.u_UA0);
        connect(one.y, sysRough.u_UAflow);
  
        annotation (experiment(StopTime=400, Interval=0.1, Tolerance=1e-6));
      end SurfaceCompare_StepLoad;
  end Examples;

end OrbitalTwoPhaseGPU;
