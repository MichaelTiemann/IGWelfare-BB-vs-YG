function pi_semiz_struct = build_semiz_transitions_ptype(Params, Grids, Names_i)
% BUILD_SEMIZ_TRANSITIONS_PTYPE
% Stock VFIToolkit `pi_semiz.(ptype)` of shape [6, 6, 4, J] for semiz = [ten, fert].

J         = Params.J;
j_fec_max = Params.j_fec_max;
age_yrs   = 20 + ((1:J) - 1) * Params.dt;

p_fec_vec = zeros(J, 1);
for jj = 1:j_fec_max
    p_fec_vec(jj) = max(0.18, min(0.82, 0.82 - 0.024 * max(0, age_yrs(jj) - 26)));
end

p_launch_vec = (Params.dt / 12.0) * ones(J, 1);
p_launch_vec(min(J, j_fec_max + 4) : J) = 1.0;

pi_semiz_struct = struct();
for i_p = 1:numel(Names_i)
    nm     = Names_i{i_p};
    p_u_r  = Params.p_unplan_rent.(nm);
    p_u_o  = Params.p_unplan_own.(nm);
    pi_mat = zeros(6, 6, 4, J);

    for jj = 1:J
        P_ten_b0 = [0.99, 0.01; 0.015, 0.985];
        P_ten_b1 = [0.08, 0.92; 0.015, 0.985];
        p_lnch   = p_launch_vec(jj);

        for d_f = 0:1
            for d_b = 0:1
                ds_idx = (d_b + 1) + 2 * d_f;
                if d_b == 0, P_ten = P_ten_b0; else, P_ten = P_ten_b1; end
                for ten_cur = 1:2
                    if jj > j_fec_max
                        p_01 = 0.0;
                    elseif d_f == 1
                        p_01 = p_fec_vec(jj);
                    elseif ten_cur == 1
                        p_01 = p_u_r * (p_fec_vec(jj) / 0.82);
                    else
                        p_01 = p_u_o * (p_fec_vec(jj) / 0.82);
                    end
                    pi_mat(ten_cur,     1:2, ds_idx, jj) = (1.0 - p_01)   * P_ten(ten_cur, :);
                    pi_mat(ten_cur,     3:4, ds_idx, jj) = p_01           * P_ten(ten_cur, :);
                    pi_mat(2 + ten_cur, 3:4, ds_idx, jj) = (1.0 - p_lnch) * P_ten(ten_cur, :);
                    pi_mat(2 + ten_cur, 5:6, ds_idx, jj) = p_lnch         * P_ten(ten_cur, :);
                    pi_mat(4 + ten_cur, 5:6, ds_idx, jj) = P_ten(ten_cur, :);
                end
            end
        end
    end
    pi_semiz_struct.(nm) = pi_mat;
end
end
