function [alpha_hat_L, gamma_L, K_ox_max, a_L_0, RWC_T_L_TLP, sigma_L] = X_to_parameters(X)

alpha_hat_L = 10^X(1); %log10-scaled
gamma_L = X(2);
K_ox_max = 10^X(3); %log10-scaled
a_L_0 = X(4);
RWC_T_L_TLP = X(5);
sigma_L = (a_L_0 + gamma_L)/(1 - a_L_0);

end

