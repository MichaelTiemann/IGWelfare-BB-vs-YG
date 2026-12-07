%% RUN_MAIN_REPLICATION
% Minimal Stock `VFIToolkit-matlab` GEQ Horse-Race: NZ First Baby Bonus vs. SS1 YouthGrant.

clear; clc;
here_dir = fileparts(mfilename('fullpath'));
addpath(here_dir);

cand_vfi = { ...
    fullfile(here_dir, '..', '..', '..', 'VFIToolkit-matlab'), ...
    fullfile(here_dir, '..', '..', 'VFIToolkit-matlab'), ...
    fullfile(here_dir, '..', 'VFIToolkit-matlab')};
if exist('ValueFnIter_Case1_FHorz_PType', 'file') == 0
    mounted = false;
    for k = 1:numel(cand_vfi)
        if exist(cand_vfi{k}, 'dir') == 7
            addpath(genpath(cand_vfi{k}));
            mounted = true;
            fprintf('[Setup] Mounted upstream VFIToolkit-matlab from: %s\n', cand_vfi{k});
            break;
        end
    end
    assert(mounted, 'Could not locate VFIToolkit-matlab on disk or MATLAB path.');
end

[P0, Grids, Names_i] = setup_regional_parameters();
RunOpts = struct('Verbose', 1, 'MaxGEIter', 25, 'TolGE', 2e-4);

fprintf('\n--- [1/3] Solving Status Quo Baseline General Equilibrium ---\n');
Out_Base = solve_minimal_olg_geq(P0, Grids, Names_i, 'Baseline', 0.0, RunOpts);
RunOpts.RegDemandAnchor = Out_Base.RegDemand0;

fprintf('\n--- [2/3] Solving NZ First Baby Bonus (Work-Tested Ex-Post Grant, l > 0) in GEQ ---\n');
P_KKG = Out_Base.Params;
P_KKG.Delta_T_KKG = (4.0 / 12.0) * (5000.0 / 95000.0);
P_KKG.YouthGrant  = 0.0;
Out_KKG = solve_minimal_olg_geq(P_KKG, Grids, Names_i, 'NZFirst_KKG', 0.0, RunOpts);
target_cost = Out_KKG.Summary.FiscalCost;

fprintf('\n--- [3/3] Solving Iso-Budget SS1 Age-20 YouthGrant (Matched Outlay = %.6f) in GEQ ---\n', target_cost);
P_YG = Out_Base.Params;
P_YG.Delta_T_KKG = 0.0;
P_YG.YouthGrant  = target_cost / max(1e-8, Out_Base.AggVars.EntryMass.Mean / P0.dt);
Out_YG = solve_minimal_olg_geq(P_YG, Grids, Names_i, 'SS1_YouthGrant', target_cost, RunOpts);

Regimes = {Out_Base, Out_KKG, Out_YG};
expo    = P0.phi_nd * (1.0 - P0.sigma);
for m = 1:numel(Regimes)
    S_m = Regimes{m}.Summary; S_b = Out_Base.Summary;
    S_m.CEV_All_Pct    = 100.0 * (((S_m.EV_j1_All    / S_b.EV_j1_All)    ^ (1.0 / expo)) - 1.0);
    S_m.CEV_AKL_Lo_Pct = 100.0 * (((S_m.EV_j1_AKL_Lo / S_b.EV_j1_AKL_Lo) ^ (1.0 / expo)) - 1.0);
    Regimes{m}.Summary = S_m;
end

fprintf('\n========================================================================================================================\n');
fprintf('  REPLICATION RESULTS: ISO-BUDGET BABY BONUS vs. AGE-20 YOUTH GRANT (STOCK VFITOOLKIT GEQ)\n');
fprintf('========================================================================================================================\n');
fprintf('  %-16s | %7s | %6s | %6s | %7s | %7s | %7s | %7s | %7s | %8s | %8s\n', ...
    'Regime', 'Cost/Y', 'r (%)', 'tau_l', 'Parous%', 'OwnAll%', 'AKL_Lo%', 'Q_AKL', 'HiCapt%', 'All CEV', 'AKL_LoCEV');
fprintf('  %s\n', repmat('-', 1, 114));

csv_path = fullfile(here_dir, 'Replication_Table_KKG_vs_YouthGrant.csv');
fid = fopen(csv_path, 'w');
fprintf(fid, 'Regime,SolveSec,GEIters,FiscalCost,KKG_NZD_yr,YouthGrant_NZD,r_pct,tau_l_pct,n_pop_pct,Parous44_pct,OwnerAll_pct,Owner_AKL_Lo_pct,Owner_WLG_Lo_pct,Q_Auckland,Q_Canterbury,HiSkillCapture_pct,CEV_All_pct,CEV_AKL_Lo_pct\n');
for m = 1:numel(Regimes)
    S = Regimes{m}.Summary;
    fprintf('  %-16s | %7.5f | %5.2f%% | %5.2f%% | %6.1f%% | %6.1f%% | %6.1f%% | %7.3f | %6.1f%% | %+7.2f%% | %+8.2f%%\n', ...
        S.PolicyMode, S.FiscalCost, 100*S.r_ann, 100*S.tau_l, 100*S.ParousShare44, ...
        100*S.OwnerShareAll, 100*S.OwnerShare_AKL_Lo, S.Q_Auckland, 100*S.HiSkillCaptureSh, ...
        S.CEV_All_Pct, S.CEV_AKL_Lo_Pct);
    fprintf(fid, '%s,%.3f,%d,%.6f,%.1f,%.1f,%.4f,%.4f,%.4f,%.2f,%.2f,%.2f,%.2f,%.4f,%.4f,%.2f,%.4f,%.4f\n', ...
        S.PolicyMode, S.SolveSec, S.GEIters, S.FiscalCost, S.Delta_T_KKG_NZD * 3.0, S.YouthGrant_NZD, ...
        100*S.r_ann, 100*S.tau_l, 100*S.n_pop_ann, 100*S.ParousShare44, 100*S.OwnerShareAll, ...
        100*S.OwnerShare_AKL_Lo, 100*S.OwnerShare_WLG_Lo, S.Q_Auckland, S.Q_Canterbury, ...
        100*S.HiSkillCaptureSh, S.CEV_All_Pct, S.CEV_AKL_Lo_Pct);
end
fclose(fid);
fprintf('========================================================================================================================\n');
