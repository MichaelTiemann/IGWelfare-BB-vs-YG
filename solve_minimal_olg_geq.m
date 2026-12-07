function Out = solve_minimal_olg_geq(Params, Grids, Names_i, PolicyMode, TargetFiscalCost, Opts)
% SOLVE_MINIMAL_OLG_GEQ — Pure Stock VFIToolkit-matlab GEQ wrapper.

if nargin < 6, Opts = struct(); end
max_ge_iter = 25; if isfield(Opts, 'MaxGEIter'), max_ge_iter = Opts.MaxGEIter; end
tol_ge      = 2e-4; if isfield(Opts, 'TolGE'),   tol_ge      = Opts.TolGE;     end

n_d = Grids.n_d; d_grid = Grids.d_grid; n_a = Grids.n_a; a_grid = Grids.a_grid;
n_z = Grids.n_z; z_grid = Grids.z_grid; pi_z = Grids.pi_z; N_j = Params.J;

has_gpu = false;
try has_gpu = (gpuDeviceCount > 0); catch, has_gpu = false; end

vfoptions = struct('verbose', 0, 'parallel', 1 + double(has_gpu), 'lowmemory', double(has_gpu), ...
    'n_semiz', Grids.n_semiz, 'semiz_grid', Grids.semiz_grid, 'l_dsemiz', 2, ...
    'pi_semiz', build_semiz_transitions_ptype(Params, Grids, Names_i));
simoptions = struct('verbose', 0, 'parallel', 1 + double(has_gpu), ...
    'n_semiz', vfoptions.n_semiz, 'semiz_grid', vfoptions.semiz_grid, ...
    'l_dsemiz', vfoptions.l_dsemiz, 'pi_semiz', vfoptions.pi_semiz);

ReturnFn = @(l, d_bid, d_fert, aprime, a, ten_state, fert_state, z, ...
    agej, Jr, dt, r_ann, w_base, w_prem, theta_h, kappa_j, Q_reg, ...
    tau_l, tau_c, tau_k, p_super, c_floor, wff_base, ...
    Delta_T_KKG, YouthGrant, ...
    sigma, phi_nd, chi_labor, nu_frisch, vartheta_f, psi_early, child_cost, care_time, ...
    sj, b1_beq, b2_beq) ...
    ReturnFn_MinimalFertility(l, d_bid, d_fert, aprime, a, ten_state, fert_state, z, ...
    agej, Jr, dt, r_ann, w_base, w_prem, theta_h, kappa_j, Q_reg, ...
    tau_l, tau_c, tau_k, p_super, c_floor, wff_base, ...
    Delta_T_KKG, YouthGrant, ...
    sigma, phi_nd, chi_labor, nu_frisch, vartheta_f, psi_early, child_cost, care_time, ...
    sj, b1_beq, b2_beq);

DiscountFactorParamNames = {'beta', 'sj'};
AgeWeightParamNames      = {'mewj'};
PTypeDistParamNames      = {'ptype_weights'};

FnsToEvaluate = struct();
FnsToEvaluate.Assets    = @(l, d_bid, d_fert, aprime, a, ten_s, fert_s, z) a;
FnsToEvaluate.EffLabor  = @(l, d_bid, d_fert, aprime, a, ten_s, fert_s, z, w_prem, theta_h, kappa_j) w_prem * theta_h * kappa_j * z * l;
FnsToEvaluate.Owner     = @(l, d_bid, d_fert, aprime, a, ten_s, fert_s, z) double(ten_s > 1.5);
FnsToEvaluate.Parous44  = @(l, d_bid, d_fert, aprime, a, ten_s, fert_s, z, agej) double(agej == 7) * double(fert_s >= 0.5);
FnsToEvaluate.Age7Mass  = @(l, d_bid, d_fert, aprime, a, ten_s, fert_s, z, agej) double(agej == 7);
FnsToEvaluate.EntryMass = @(l, d_bid, d_fert, aprime, a, ten_s, fert_s, z, agej) double(agej == 1);
FnsToEvaluate.RetMass   = @(l, d_bid, d_fert, aprime, a, ten_s, fert_s, z, agej, Jr) double(agej >= Jr);
FnsToEvaluate.KKG_Recip = @(l, d_bid, d_fert, aprime, a, ten_s, fert_s, z) double(fert_s >= 0.5 && fert_s < 1.5) * double(l > 0) * double(z > 0.25);
FnsToEvaluate.WFF_Flow  = @(l, d_bid, d_fert, aprime, a, ten_s, fert_s, z, w_base, w_prem, theta_h, kappa_j, wff_base) ...
    double(fert_s >= 0.5 && fert_s < 1.5) * wff_base * exp(-2.2 * w_base * w_prem * theta_h * kappa_j * z * l);

has_h_anchor = isfield(Opts, 'RegDemandAnchor');
if has_h_anchor, RegDemand0 = Opts.RegDemandAnchor; else, RegDemand0 = struct(); end

t_start = tic;
for ge_it = 1:max_ge_iter
    Params.w_base = (1.0 - Params.alpha_k) * ((Params.alpha_k / (Params.r_ann + Params.delta_k_ann)) ^ (Params.alpha_k / (1.0 - Params.alpha_k)));

    [V, Policy] = ValueFnIter_Case1_FHorz_PType(n_d, n_a, n_z, N_j, Names_i, ...
        d_grid, a_grid, z_grid, pi_z, ReturnFn, Params, DiscountFactorParamNames, vfoptions);

    StationaryDist = StationaryDist_Case1_FHorz_PType(Grids.jequaloneDist, AgeWeightParamNames, PTypeDistParamNames, ...
        Policy, n_d, n_a, n_z, N_j, Names_i, pi_z, Params, simoptions);

    AggVars = EvalFnOnAgentDist_AggVars_FHorz_Case1_PType(StationaryDist, Policy, FnsToEvaluate, ...
        Params, n_d, n_a, n_z, N_j, Names_i, d_grid, a_grid, z_grid, simoptions);

    A_supply   = AggVars.Assets.Mean;
    L_supply   = max(1e-4, AggVars.EffLabor.Mean);
    entry_rate = AggVars.EntryMass.Mean / Params.dt;
    ret_share  = AggVars.RetMass.Mean;
    parous_sh  = AggVars.Parous44.Mean / max(1e-8, AggVars.Age7Mass.Mean);
    kkg_elig   = AggVars.KKG_Recip.Mean;
    wff_spend  = AggVars.WFF_Flow.Mean;

    if strcmp(PolicyMode, 'SS1_YouthGrant')
        Params.YouthGrant = TargetFiscalCost / max(1e-8, entry_rate);
    end
    policy_cost  = kkg_elig * Params.Delta_T_KKG + entry_rate * Params.YouthGrant;
    K_demand_cur = L_supply * ((Params.alpha_k / (Params.r_ann + Params.delta_k_ann)) ^ (1.0 / (1.0 - Params.alpha_k)));
    MPK_implied  = Params.alpha_k * ((max(0.20, A_supply) / L_supply) ^ (Params.alpha_k - 1.0)) - Params.delta_k_ann;
    r_new        = max(0.015, min(0.085, MPK_implied));

    Y_labor     = Params.w_base * L_supply;
    cap_tax_rev = Params.tau_k * Params.r_ann * A_supply;
    gst_approx  = (Params.tau_c / (1.0 + Params.tau_c)) * max(0.20, Y_labor * (1.0 - Params.tau_l) + Params.p_super * ret_share);
    tau_l_new   = max(0.10, min(0.45, (Params.p_super * ret_share + wff_spend + Params.g_exo + policy_cost - cap_tax_rev - gst_approx) / max(1e-4, Y_labor)));
    n_pop_new   = 0.008 + 0.025 * (parous_sh - 0.785);

    RegDemandCur = compute_regional_housing_demand_local(AggVars, Params, Grids.Regions, Names_i);
    if ~has_h_anchor && strcmp(PolicyMode, 'Baseline'), RegDemand0 = RegDemandCur; end
    max_q_diff = 0.0;
    if ~isempty(fieldnames(RegDemand0))
        for r_i = 1:numel(Grids.Regions)
            rg = Grids.Regions{r_i};
            d_ratio = RegDemandCur.(rg) / max(1e-8, RegDemand0.(rg));
            for s_i = {'LoSkill', 'HiSkill'}
                nm = [rg, '_', s_i{1}];
                q_target = Params.Q_reg0.(nm) * (d_ratio ^ (1.0 / (2.5 * Params.eps_H.(nm))));
                max_q_diff = max(max_q_diff, abs(q_target - Params.Q_reg.(nm)));
                Params.Q_reg.(nm) = 0.65 * Params.Q_reg.(nm) + 0.35 * q_target;
            end
        end
    end

    ge_err = max([abs(r_new - Params.r_ann), abs(tau_l_new - Params.tau_l), abs(n_pop_new - Params.n_pop_ann), max_q_diff]);
    if isfield(Opts, 'Verbose') && Opts.Verbose >= 1
        fprintf('  [%s | GE it %2d] r=%.4f | tau_l=%.4f | parous=%.1f%% | n_pop=%+.3f%% | pol_cost=%.5f | err=%.2e\n', ...
            PolicyMode, ge_it, Params.r_ann, Params.tau_l, 100 * parous_sh, 100 * n_pop_new, policy_cost, ge_err);
    end
    if ge_err < tol_ge && ge_it >= 3, break; end

    Params.r_ann     = 0.70 * Params.r_ann     + 0.30 * r_new;
    Params.tau_l     = 0.60 * Params.tau_l     + 0.40 * tau_l_new;
    Params.n_pop_ann = 0.65 * Params.n_pop_ann + 0.35 * n_pop_new;
    Params.mewj      = recompute_mewj_local(Params.sj, Params.n_pop_ann, Params.dt);
end
solve_sec = toc(t_start);

Summary = summarize_equilibrium_metrics_local(PolicyMode, Params, Grids, Names_i, V, AggVars, policy_cost, K_demand_cur, solve_sec, ge_it, ge_err);
Out = struct('PolicyMode', PolicyMode, 'Params', Params, 'V', V, 'Policy', Policy, ...
    'StationaryDist', StationaryDist, 'AggVars', AggVars, 'RegDemand0', RegDemandCur, 'Summary', Summary);
end

function RegD = compute_regional_housing_demand_local(AggVars, Params, Regions, Names_i)
RegD = struct(); pw = Params.ptype_weights;
for r_i = 1:numel(Regions)
    rg = Regions{r_i}; acc = 0.0; w_s = 0.0;
    for k = 1:numel(Names_i)
        nm = Names_i{k};
        if strncmp(nm, [rg, '_'], numel(rg) + 1)
            acc = acc + pw(k) * (1.0 + 0.38 * AggVars.Owner.(nm).Mean + 0.04 * AggVars.Assets.(nm).Mean);
            w_s = w_s + pw(k);
        end
    end
    RegD.(rg) = acc / max(1e-8, w_s);
end
end

function mewj = recompute_mewj_local(sj, n_pop_ann, dt)
J = numel(sj); mewj = ones(1, J);
for jj = 2:J
    mewj(jj) = mewj(jj - 1) * sj(jj - 1) / ((1.0 + n_pop_ann) ^ dt);
end
mewj = mewj / sum(mewj);
end

function S = summarize_equilibrium_metrics_local(PolicyMode, Params, Grids, Names_i, V, AggVars, policy_cost, K_dem, solve_sec, ge_it, ge_err)
pw = Params.ptype_weights;
parous_sh = AggVars.Parous44.Mean / max(1e-8, AggVars.Age7Mass.Mean);
hi_kkg = 0.0; tot_kkg = 0.0; hi_yg = 0.0; tot_yg = 0.0;
ev_j1_all = 0.0; ev_j1_ak_lo = 0.0;

for k = 1:numel(Names_i)
    nm = Names_i{k}; wk = pw(k);
    V_k  = double(gather(V.(nm)));
    j1_k = double(gather(Grids.jequaloneDist.(nm)));
    ev_k = sum(reshape(V_k(:, :, :, 1), [], 1) .* j1_k(:));
    ev_j1_all = ev_j1_all + wk * ev_k;
    if strcmp(nm, 'Auckland_LoSkill'), ev_j1_ak_lo = ev_k; end

    kkg_k = AggVars.KKG_Recip.(nm).Mean;
    ent_k = AggVars.EntryMass.(nm).Mean;
    tot_kkg = tot_kkg + wk * kkg_k;
    tot_yg  = tot_yg  + wk * ent_k;
    if ~isempty(strfind(nm, 'HiSkill'))
        hi_kkg = hi_kkg + wk * kkg_k;
        hi_yg  = hi_yg  + wk * ent_k;
    end
end
if Params.Delta_T_KKG > 0
    hi_capture_sh = hi_kkg / max(1e-12, tot_kkg);
elseif Params.YouthGrant > 0
    hi_capture_sh = hi_yg / max(1e-12, tot_yg);
else
    hi_capture_sh = 0.0;
end

S = struct('PolicyMode', PolicyMode, 'SolveSec', solve_sec, 'GEIters', ge_it, 'GEErr', ge_err, ...
    'r_ann', Params.r_ann, 'w_base', Params.w_base, 'tau_l', Params.tau_l, 'n_pop_ann', Params.n_pop_ann, ...
    'FiscalCost', policy_cost, 'Delta_T_KKG_NZD', 95000 * Params.Delta_T_KKG, 'YouthGrant_NZD', 95000 * Params.YouthGrant, ...
    'AssetsMean', AggVars.Assets.Mean, 'KDemand', K_dem, 'EffLabor', AggVars.EffLabor.Mean, ...
    'ParousShare44', parous_sh, 'ChildlessShare44', 1.0 - parous_sh, 'OwnerShareAll', AggVars.Owner.Mean, ...
    'OwnerShare_AKL_Lo', AggVars.Owner.Auckland_LoSkill.Mean, 'OwnerShare_WLG_Lo', AggVars.Owner.Wellington_LoSkill.Mean, ...
    'Q_Auckland', Params.Q_reg.Auckland_LoSkill, 'Q_Canterbury', Params.Q_reg.Canterbury_LoSkill, ...
    'HiSkillCaptureSh', hi_capture_sh, 'EV_j1_All', ev_j1_all, 'EV_j1_AKL_Lo', ev_j1_ak_lo, ...
    'CEV_All_Pct', 0.0, 'CEV_AKL_Lo_Pct', 0.0);
end
