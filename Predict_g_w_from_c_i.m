function [g_w] = Predict_g_w_from_c_i(c_i, c_a, Vcmax, Gamma_star, K_m, Rd)

c_i_close = (Vcmax*Gamma_star + Rd*K_m)/(Vcmax - Rd);
if (abs(c_i - c_i_close)/c_a) < 1e-3
    A_n = 0;
    g_c = 0;
    g_w = 0;
else
    A_n = Vcmax*(c_i - Gamma_star)/(c_i + K_m) - Rd;
    g_c = A_n/(c_a - c_i);
    g_w = 1.6*g_c;
end

end

