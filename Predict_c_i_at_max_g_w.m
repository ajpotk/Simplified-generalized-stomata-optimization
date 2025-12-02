function [c_i_max] = Predict_c_i_at_max_g_w(g_w_max, c_a, Vcmax, Gamma_star, K_m, Rd)

g_c_max = g_w_max/1.6;
A = g_c_max;
B = Vcmax - Rd - g_c_max*(c_a-K_m);
C = -(Gamma_star*Vcmax + K_m*Rd + g_c_max*c_a*K_m);
c_i_max = -(B/2/A) + ((B/2/A)^2 - C/A)^0.5;

if isnan(c_i_max)
   error('ERROR: ''c_i_max'' should not be nan!!!') 
end

end

