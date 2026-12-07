function [Params, Grids, Names_i] = setup_regional_parameters(Opts)
% SETUP_REGIONAL_PARAMETERS
% Calibrates 8 Permanent Types (4 NZ Regions x 2 Skill Tiers) for the minimal
% Stock VFIToolkit-matlab GEQ replication (NZ First Baby Bonus vs. SS1 YouthGrant).
% Model unit = NZD 95,000/yr.

if nargin < 1, Opts = struct(); end

Regions = {'Auckland', 'Wellington', 'Canterbury', 'RestNZ'};
Skills  = {'LoSkill', 'HiSkill'};

RegSpec = struct( ...
    'Auckland',   struct('Q0', 2.15, 'eps_H', 0.35, 'w_prem', 1.06, 'u_prob', 0.065, 'pop_sh', 0.34), ...
    'Wellington', struct('Q0', 1.72, 'eps_H', 0.42, 'w_prem', 1.05, 'u_prob', 0.055, 'pop_sh', 0.11), ...
    'Canterbury', struct('Q0', 1.35, 'eps_H', 0.90, 'w_prem', 0.99, 'u_prob', 0.048, 'pop_sh', 0.13), ...
    'RestNZ',     struct('Q0', 1.18, 'eps_H', 0.95, 'w_prem', 0.93, 'u_prob', 0.068, 'pop_sh', 0.42));

SkillSpec = struct( ...
    'LoSkill', struct('theta_h', 0.72, 'pop_wt', 0.55, 'p_unplan_rent', 0.24, 'p_unplan_own', 0.09, 'init_own', 0.03), ...
    'HiSkill', struct('theta_h', 1.34, 'pop_wt', 0.45, 'p_unplan_rent', 0.10, 'p_unplan_own', 0.04, 'init_own', 0.12));

Names_i = {};
ptype_weights = zeros(8, 1);
idx = 0;
for r_i = 1:numel(Regions)
    for s_i = 1:numel(Skills)
        idx = idx + 1;
        Names_i{end + 1} = [Regions{r_i}, '_', Skills{s_i}]; %#ok<AGROW>
        ptype_weights(idx) = RegSpec.(Regions{r_i}).pop_sh * SkillSpec.(Skills{s_i}).pop_wt;
    end
end
ptype_weights = ptype_weights / sum(ptype_weights);

Params = struct();
Params.dt        = 4.0;
Params.J         = 20;
Params.Jr        = 13; % Age 68+ full retirement
Params.j_fec_max = 6;  % Ages 20..43 fertile window
Params.agej      = 1:Params.J;

age_yrs = 20 + (Params.agej - 1) * Params.dt;
Params.sj = ones(1, Params.J);
Params.sj(age_yrs >= 64) = 0.94;
Params.sj(age_yrs >= 76) = 0.82;
Params.sj(age_yrs >= 88) = 0.62;
Params.sj(end)           = 0.0;

Params.kappa_j = exp(0.048 * (age_yrs - 20) - 0.00085 * ((age_yrs - 20) .^ 2));
Params.kappa_j(Params.Jr : end) = 0.0;

Params.beta_ann    = 0.982;
Params.beta        = Params.beta_ann ^ Params.dt;
Params.sigma       = 2.0;
Params.phi_nd      = 0.74;
Params.chi_labor   = 0.82;
Params.nu_frisch   = 1.60;
Params.vartheta_f  = 0.16;
Params.psi_early   = 0.14;
Params.child_cost  = 0.085;
Params.care_time   = 0.22;
Params.b1_beq      = 1.80;
Params.b2_beq      = 0.45;

Params.alpha_k     = 0.33;
Params.delta_k_ann = 0.055;
Params.r_ann       = 0.042;
Params.w_base      = (1 - Params.alpha_k) * ((Params.alpha_k / (Params.r_ann + Params.delta_k_ann)) ^ (Params.alpha_k / (1 - Params.alpha_k)));
Params.tau_c       = 0.15;
Params.tau_k       = 0.28;
Params.tau_l       = 0.215;
Params.p_super     = 0.34;
Params.c_floor     = 0.14;
Params.wff_base    = 0.042;
Params.g_exo       = 0.115;

Params.Delta_T_KKG   = 0.0;
Params.YouthGrant    = 0.0;
Params.n_pop_ann     = 0.008;
Params.ptype_weights = ptype_weights;
Params.mewj          = compute_cohort_weights_local(Params.sj, Params.n_pop_ann, Params.dt);

n_d    = [3, 2, 2];
d_grid = [0.0; 0.5; 1.0; 0.0; 1.0; 0.0; 1.0];

n_a = 51;
if isfield(Opts, 'n_a'), n_a = Opts.n_a; end
a_grid = (linspace(0, 1, n_a)' .^ 2.35) * 18.0;

n_z_ar = 4;
[z_ar_log, pi_ar] = discretizeAR1_Rouwenhorst(0.0, 0.86, 0.22, n_z_ar);
z_ar = exp(z_ar_log(:));
z_ar = z_ar / sum(z_ar .* (ones(n_z_ar, 1) / n_z_ar));
n_z  = 1 + n_z_ar;

z_grid = struct(); pi_z = struct(); jequaloneDist = struct();
idx = 0;
for r_i = 1:numel(Regions)
    RS = RegSpec.(Regions{r_i});
    for s_i = 1:numel(Skills)
        SS  = SkillSpec.(Skills{s_i});
        idx = idx + 1;
        nm  = Names_i{idx};

        Params.Q_reg0.(nm)        = RS.Q0;
        Params.Q_reg.(nm)         = RS.Q0;
        Params.eps_H.(nm)         = RS.eps_H;
        Params.w_prem.(nm)        = RS.w_prem;
        Params.theta_h.(nm)       = SS.theta_h;
        Params.p_unplan_rent.(nm) = SS.p_unplan_rent;
        Params.p_unplan_own.(nm)  = SS.p_unplan_own;

        pz_i = zeros(n_z, n_z);
        pz_i(1, 1)         = 0.28;
        pz_i(1, 2:end)     = 0.72 * [0.45, 0.35, 0.15, 0.05];
        pz_i(2:end, 1)     = RS.u_prob;
        pz_i(2:end, 2:end) = (1.0 - RS.u_prob) * pi_ar;

        z_grid.(nm) = [0.16; z_ar];
        pi_z.(nm)   = pz_i;

        pz_stat = ones(1, n_z) / n_z;
        for it = 1:200, pz_stat = pz_stat * pz_i; end

        j1_i = zeros(n_a, 6, n_z);
        a_w  = [0.78; 0.17; 0.05];
        for ia = 1:3
            j1_i(ia, 1, :) = a_w(ia) * (1.0 - SS.init_own) * reshape(pz_stat, [1, 1, n_z]);
            j1_i(ia, 2, :) = a_w(ia) * SS.init_own         * reshape(pz_stat, [1, 1, n_z]);
        end
        jequaloneDist.(nm) = j1_i / sum(j1_i(:));
    end
end

Grids = struct('n_d', n_d, 'd_grid', d_grid, 'n_a', n_a, 'a_grid', a_grid, ...
    'n_z', n_z, 'z_grid', z_grid, 'pi_z', pi_z, 'n_semiz', [2, 3], ...
    'semiz_grid', [1; 2; 0; 1; 2], 'jequaloneDist', jequaloneDist, ...
    'Regions', {Regions}, 'RegSpec', RegSpec);
end

function mewj = compute_cohort_weights_local(sj, n_pop_ann, dt)
J = numel(sj); mewj = ones(1, J);
for jj = 2:J
    mewj(jj) = mewj(jj - 1) * sj(jj - 1) / ((1.0 + n_pop_ann) ^ dt);
end
mewj = mewj / sum(mewj);
end
