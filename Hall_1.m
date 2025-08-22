

%% Data A: Varying B
% B (range=*10)	V_H (m_V)	Thermo emf	V(B) (volts)	I (mA)
a = [
0	-86	    0	0	18.96
10	-92	    0	1.8	18.96
35	-109	0	4	18.96
56	-121	0	6	18.96
75	-133	0	8	18.96
97	-145	0	10	18.96
120	-157	0	12	18.96
140	-167	0	14	18.96
164	-178	0	16	18.96
185	-187	0	18	18.96
205	-196	0	20	18.96    
];

%% Data B: Varying I
%I (mA)	V_H (m_V)	Thermo emf	V(B) (volts)	B (range=*10)
b = [
0.02	0	0	10	107
1.2	-8.5	0	10	107
2.2	-15.7	0	10	107
3.2	-23	    0	10	107
4.1	-29.6	0	10	107
5.1	-37	    0	10	107
6.1	-44.1	0	10	107
7.1	-51.5	0	10	107
8.2	-59.2	0	10	107
9.2	-66.3	0	10	107
10.2	-73.2	0	10	107
];

%% Analysis part 1 - V_H vs B analysis ( V_H / I = R_H/s B - R)

% Assume 'a' is your data matrix with columns as described
B = a(:,1) / 10; % [Gauss]
V_H = a(:,2) * 1e-3; % [Volts]
I = mean(a(:,5)) * 1e-3; % [A] (const)

% Linear fit for V_H/I vs B
[coeffs_a, Struct_a] = polyfit(B, V_H ./ I, 1);
fit_a = polyval(coeffs_a, B);
slope_a = coeffs_a(1); % R_H/s
R_a = coeffs_a(2); % R

% Compute standard errors of coefficients
cov_matrix = Struct_a.normr^2 * Struct_a.R \ (Struct_a.R' * Struct_a.R) / Struct_a.df; % Covariance matrix
se_coeff = sqrt(diag(cov_matrix)); % Standard errors
se_RH_s_a = se_coeff(1); % Standard error of slope
se_R_a = se_coeff(2); % Standard error of intercept

% 95% confidence intervals (using t-distribution)
alpha = 0.05; % 95% confidence
t_val = tinv(1 - alpha/2, Struct_a.df); % Critical value from t-distribution
RH_s_a_error = [slope_a - t_val * se_RH_s_a, slope_a + t_val * se_RH_s_a];
R_a_error = [R_a - t_val * se_R_a, R_a + t_val * se_R_a];

% Error estimation (corrected residuals)
residuals_a = (V_H ./ I) - fit_a; % Residuals in ohms
sigma_VH = std(residuals_a); % Standard deviation of residuals

% Plot
figure;
errorbar(B, V_H ./ I, sigma_VH * ones(size(V_H)), '.', 'DisplayName', 'Data');
hold on;
plot(B, fit_a, '-', 'DisplayName', sprintf('Linear Fit'));
xlabel('$B$ (G)', 'Interpreter', 'latex');
ylabel('$V_{H} / I \, (\Omega)$', 'Interpreter', 'latex');
title('(a)', 'Interpreter', 'latex');
legend('Location', 'best');
grid on;
set(gca, 'FontSize', 20);

% Display results
fprintf('\nResults from data 1:\n');
fprintf('Estimated R_H/s: %.6f \Omega/G\n', slope_a);
fprintf('95%% Confidence Interval for R_H/s: [%.6f, %.6f]\n', RH_s_a_error(1), RH_s_a_error(2));
fprintf('Estimated R: %.6f \Omega\n', R_a); % Fixed typo and units
fprintf('95%% Confidence Interval for R: [%.6f, %.6f]\n', R_a_error(1), R_a_error(2));

%% analysis - part 2 - V_H vs I analysis ( V_H = (R_H/s B - R)I )

I = b(:,1) *1e-3; % Current (A)
V_H = b(:,2)*1e-3; % Hall voltage (V)
B = mean(b(:,5))/10; % G (const)

% Linear fit
[coeffs_b_lin, Struct_b] = polyfit(I, V_H, 1);
fit_b_lin = polyval(coeffs_b_lin, I);

% Plot both fits
figure;
errorbar(I*1e3, V_H*1e3, std(V_H - fit_b_lin)*ones(size(V_H)), '.', 'DisplayName', 'Data');
hold on;
plot(I*1e3, fit_b_lin*1e3, '-', 'DisplayName', 'Linear Fit');
xlabel('I (mA)', 'Interpreter', 'latex');
ylabel('$V_{H}\, (mV)$', 'Interpreter', 'latex');
title('(b)', 'Interpreter', 'latex');
legend('Location', 'best');
grid on;
set(gca,'FontSize',20, 'Interpreter', 'latex')