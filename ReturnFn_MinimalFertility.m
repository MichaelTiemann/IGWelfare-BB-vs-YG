function F = ReturnFn_MinimalFertility(l, d_bid, d_fert, aprime, a, ten_state, fert_state, z, ...
    agej, Jr, dt, r_ann, w_base, w_prem, theta_h, kappa_j, Q_reg, ...
    tau_l, tau_c, tau_k, p_super, c_floor, wff_base, ...
    Delta_T_KKG, YouthGrant, ...
    sigma, phi_nd, chi_labor, nu_frisch, vartheta_f, psi_early, child_cost, care_time, ...
    sj, b1_beq, b2_beq)
% RETURNFN_MINIMALFERTILITY — Pure Stock VFIToolkit Case-1 ReturnFn.

F = -Inf;

is_ret   = (agej >= Jr);
is_owner = (ten_state > 1.5);
is_f0    = (fert_state < 0.5);
is_f1    = (fert_state >= 0.5) & (fert_state < 1.5);
is_par   = (fert_state >= 0.5);
is_bid   = (d_bid > 0.5);
is_plan  = (d_fert > 0.5);

if is_ret && (l > 0 || is_bid || is_plan), return; end
if (~is_f0 || agej > 6) && is_plan,        return; end

yg_endow = double(agej == 1) * YouthGrant;
can_lvr  = (~is_owner) && ((a + yg_endow) >= 0.20 * Q_reg) && (~is_ret);
if is_bid && (~can_lvr), return; end

rent_uc  = 0.058 * Q_reg * (1.0 + 0.12 * double(is_f1));
own_uc   = 0.031 * Q_reg;
p_H      = double(is_owner) * own_uc + double(~is_owner) * rent_uc;
bid_cost = double(is_bid) * (0.06 * Q_reg);

gross_earn = w_base * w_prem * theta_h * kappa_j * z * l;
net_earn   = (1.0 - tau_l) * gross_earn;
pension    = double(is_ret) * p_super;
T_wff      = double(is_f1) * wff_base * exp(-2.2 * gross_earn);
T_kkg      = double(is_f1) * double(l > 0) * double(z > 0.25) * Delta_T_KKG;
kid_exp    = double(is_f1) * child_cost;

r_step   = ((1.0 + r_ann) ^ dt) - 1.0;
a_gross  = (1.0 + (1.0 - tau_k) * r_step) * a + yg_endow;
c_budget = a_gross + dt * (net_earn + pension + T_wff + T_kkg - kid_exp) - aprime - bid_cost;

if (c_budget <= 0) && (aprime > 0), return; end
c_ann  = max(c_floor, (c_budget / dt) / (1.0 + tau_c));

cobb_k = (phi_nd ^ phi_nd) * ((1.0 - phi_nd) ^ (1.0 - phi_nd)) * (p_H ^ (phi_nd - 1.0));
c_comp = max(1e-5, c_ann * cobb_k);
if sigma == 1.0
    u_c = log(c_comp);
else
    u_c = (c_comp ^ (1.0 - sigma)) / (1.0 - sigma);
end

eff_hours = l + double(is_f1) * double(l > 0) * care_time;
u_labor   = -chi_labor * (eff_hours ^ (1.0 + 1.0 / nu_frisch)) / (1.0 + 1.0 / nu_frisch);
u_fam     = vartheta_f * double(is_par) ...
          - psi_early * double(is_f0 && is_plan && (~is_owner) && ((a + yg_endow) < 0.20 * Q_reg));

u_beq = 0.0;
if sj < 0.999
    u_beq = ((1.0 - sj) / dt) * b1_beq * (((b2_beq + max(0.0, aprime)) ^ (1.0 - sigma)) / (1.0 - sigma));
end

F = dt * (u_c + u_labor + u_fam + u_beq) - 1e-11 * double(is_bid) - 1e-11 * double(is_plan);
end
