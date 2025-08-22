% Haynes-Shockley Experiment Analysis
% Parameters: tau, mu, D
% D = (d * dt)^2 / (t^3 * 16 * ln(2))
% tau = -t / ln(A)
% mu = d * L / (t * V_s)

%% Data: num, sweep voltage (V_s, Volt), distance (mm), light voltage
dataVs = [
    1 50 2.9 27.7
    2 48.3 2.9 27.7
    3 43.9 2.9 27.7
    4 39.9 2.9 27.7
    5 36 2.9 27.7
    6 37.8 2.9 27.7
    7 42 2.9 27.7
    8 46 2.9 27.7
    9 39 2.9 27.7
    10 45 2.9 27.7
];
% dataVs = sortrows(dataVs, 2);
% use1 = 1:10;
use1 = [ 4 5 7 9 10]; %6,8 are bad. also 1,2
% use1 = [5 6 7 10];
dataVs = dataVs(use1,:);
u1 = numel(use1);

%data 2 - changing distance
dataD = [
1 42 2.9 27.7
2 42 3.3 27.7
3 42 3.6 27.7
4 42 3.9 27.7
5 42 3.5 27.7
6 42 3.7 27.7
7 42 4 27.7
8 42 4.8 27.7
9 42 4.5 27.7
10 42 2 27.7
];

% use2 = 1:10;
% use2 = [1 2 3 4 5 6 7 10];
use2 = [2 3 4 6 7]; % 0.29, 0.48, 0.45, 2, 0.35 are bad
dataD = dataD(use2,:);
u2 = numel(use2);


%% data1 analysis

% Experiment parameters
distance =0.29; % cm
L = 2; % cm
d_err = 0.01; % cm, assumed
L_err = 0.03; % cm, assumed
Vs_err = 0.1; % V

% Initialize arrays
peaks = zeros(u1+u2, 1);
ts = zeros(u1+u2, 1);
dts = zeros(u1+u2, 1);
As = zeros(u1+u2, 1);
taus = zeros(u1+u2, 1);
Ds = zeros(u1+u2, 1);
mus = zeros(u1+u2, 1);

% Error arrays (assuming symmetric errors, store as single column)
dataVs_peaks_err = 0.02 * ones(u1+u2, 1); % V
ts_err = 0.05e-6 * ones(u1+u2, 1); % s
dts_err = 0.05e-6 * ones(u1+u2, 1); % s
As_err = zeros(u1+u2, 1);
taus_err = zeros(u1+u2, 1);
Ds_err = zeros(u1+u2, 1);
mus_err = zeros(u1+u2, 1);

% Visualization: Pulse data
figure(1);
subplot(1,2,1)
hold on;
title('$V_L = 27.7$ V, $ d = 0.29$ cm', 'FontSize', 25, 'Interpreter', 'latex')
set(gca, 'FontSize', 25);
xlabel('Time ($\mu$s)', 'FontSize', 25, 'Interpreter', 'latex');
ylabel('$V_C$ (V)', 'FontSize', 25, 'Interpreter', 'latex');
legend_entries_voltage = cell(numel(use1), 1);
xticks([-2e-6 0 2e-6])
xticklabels([-2 0 2])
yticks([-0.1 -0.05 0])
yticklabels([-100 -50 0])

j = 0;
for i = 1:u1
    PK = dataVs(i, 1);
    file_path = fullfile('voltage change', [num2str(PK) '.csv']);
    
    if exist(file_path, 'file')
        % Read CSV
        data = readmatrix(file_path);
        time = data(:, 2);
        V_C = data(:, 4) - mean(data(:, 4));
        V_s = dataVs(i, 2); %V

        % Filter time window
        idx = (time >= 0.000190103) & (time <= 0.000198);
%         idx = (time >= 0.000150103);
        time = time(idx);
        V_C = V_C(idx);

        % Find peak and time
        [peak, peak_idx] = min(V_C);
        peak_time = time(peak_idx);
        if i == 8
            peak_time = mean(time); % Special case
        end

        % Find dt at half height (FWHM)
        half_height = peak / 2;
        dt = NaN;
        time_before = time(1:peak_idx);
        time_after = time(peak_idx:end);
        V_C_before = V_C(1:peak_idx);
        V_C_after = V_C(peak_idx:end);
        
        idx_before = find(V_C_before >= half_height, 1, 'last');
        if ~isempty(idx_before) && idx_before < length(time_before)
            x1 = time_before(idx_before);
            x2 = time_before(idx_before + 1);
            y1 = V_C_before(idx_before);
            y2 = V_C_before(idx_before + 1);
            t1 = x1 + (half_height - y1) * (x2 - x1) / (y2 - y1);
        else
            t1 = NaN;
        end
        
        idx_after = find(V_C_after >= half_height, 1, 'first');
        if ~isempty(idx_after) && idx_after > 1
            x1 = time_after(idx_after - 1);
            x2 = time_after(idx_after);
            y1 = V_C_after(idx_after - 1);
            y2 = V_C_after(idx_after);
            t2 = x1 + (half_height - y1) * (x2 - x1) / (y2 - y1);
        else
            t2 = NaN;
        end
        
        if ~isnan(t1) && ~isnan(t2)
            dt = t2 - t1;
        end

        % Gaussian fit for pulse area
        % Validate input data before fitting
        if isempty(time) || isempty(V_C) || any(isnan(time)) || any(isnan(V_C)) || length(time) < 5
            warning('Invalid data for file %d: time or V_C is empty, NaN, or too short', PK);
            A = NaN;
            As(i) = NaN;
            As_err(i) = NaN;
            taus(i) = NaN;
            taus_err(i) = NaN;
            Ds(i) = NaN;
            Ds_err(i) = NaN;
            mus(i) = NaN;
            mus_err(i) = NaN;
            continue;
        end
        
        % Gaussian fit for pulse area
        gaussianFcn = @(p, t) p(1) * exp(-((t - p(2)).^2) / (2 * p(3)^2)) + p(4);
        baseline_guess = mean(V_C([1:10 end-9:end]));
        amplitude_guess = peak - baseline_guess;
        sigma_guess = dt / (2 * sqrt(2 * log(2)));
        initial_guess = [amplitude_guess, peak_time, sigma_guess, baseline_guess];
        
        % Define fittype with explicit independent variable 't'
        ft = fittype(@(a, b, c, d, t) a * exp(-((t - b).^2) / (2 * c^2)) + d, ...
                     'independent', 't', 'coefficients', {'a', 'b', 'c', 'd'});
        
        fit_options = fitoptions('Method', 'NonlinearLeastSquares', ...
                                'Lower', [-Inf, min(time), 0, -Inf], ...
                                'Upper', [0, max(time), Inf, Inf], ...
                                'StartPoint', initial_guess);
        
        try
            [fit_result, gof] = fit(time, V_C, ft, fit_options);
            a = fit_result.a;
            b = fit_result.b;
            c = fit_result.c;
            d = fit_result.d;
            
            % Calculate pulse area: A = |a| * c * sqrt(2*pi)
            A = abs(a) * c * sqrt(2 * pi);
            
            % Validate area and fit quality
            if ~isnan(A) && A > 0 && A < 1e-3 && gof.rsquare > 0.8
                As(i) = A;
                ci = confint(fit_result, 0.95);
                a_err = (ci(2, 1) - ci(1, 1)) / 2;
                c_err = (ci(2, 3) - ci(1, 3)) / 2;
                As_err(i) = A * sqrt((a_err / abs(a))^2 + (c_err / c)^2);
            else
                warning('Invalid pulse area for file %d: A = %.2e, R^2 = %.2f', PK, A, gof.rsquare);
                A = NaN;
                As(i) = NaN;
                As_err(i) = NaN;
            end
        
            % Plot data and fit
            if ismember(PK, use1)
                j = j + 1;
                % Plot data points and capture the plot handle
                h_data = plot(time - peak_time, V_C, '-', 'DisplayName', ['$V_s$ = ' num2str(V_s) ' V']);
                % Get the color of the data plot
                data_color = h_data.Color;
                % Plot Gaussian fit with the same color
                t_fit = linspace(min(time), max(time), 1000);
                V_fit = gaussianFcn([a, b, c, d], t_fit);
                plot(t_fit - peak_time, V_fit, '--', 'Color', data_color, 'HandleVisibility', 'off');
                legend_entries_voltage{j} = ['$V_s$ = ' num2str(V_s) ' V'];
                axis([-3.59369e-6 3.854e-6 -0.13 0.001]);
            end
        catch e
            warning('Fit failed for file %d: %s', PK, e.message);
            A = NaN;
            As(i) = NaN;
            As_err(i) = NaN;
        end
        t = peak_time;

        % Store data
        peaks(i) = peak;
        ts(i) = t;
        dts(i) = dt;
    else
        fprintf('File not found: %s\n', file_path);
        As(i) = NaN;
        taus(i) = NaN;
        Ds(i) = NaN;
        mus(i) = NaN;
        As_err(i) = NaN;
        taus_err(i) = NaN;
        Ds_err(i) = NaN;
        mus_err(i) = NaN;
    end
end

legend(legend_entries_voltage(1:j), 'Interpreter', 'latex', 'FontSize', 18, 'Location', 'best');
hold off;





%% other data - changing d
subplot(1,2,2)
title('$V_L = 27.7$ V, $ V_S = 42$ V', 'FontSize', 22, 'Interpreter', 'latex')
hold on;
set(gca,'FontSize', 20)
xlabel('Time ($\mu$ s)', 'FontSize', 24, 'Interpreter', 'latex');
ylabel('$V_C$ (V)', 'FontSize', 24, 'Interpreter', 'latex');
xticks([-2e-6 0 2e-6])
xticklabels([-2 0 2])
yticks([-0.1 -0.05 0])
yticklabels([-100 -50 0])
legend_entries_distance = cell(numel(use2), 1);

j = 0;
for ii = 1:u2
    i = ii+u1;
    PK = dataD(ii,1);
    % Construct file path
    file_path = fullfile('distance change', [num2str(PK) '.csv']);

    if exist(file_path, 'file')
        % Read CSV
        data = readmatrix(file_path);
        time = data(:, 2);
        V_C = data(:, 4);
        V_s = dataD(ii, 2);
        distance = dataD(ii, 3)/10; %cm

        % Filter time window
        idx = (time >= 0.000190103) & (time <= 0.000198);
        time = time(idx);
        V_C = V_C(idx);
        V_C = V_C - V_C(1); % Subtract baseline

        % Find peak and time
        [peak, peak_idx] = min(V_C);
        peak_time = time(peak_idx);

        % Find dt at half height (FWHM)
        half_height = peak / 2;
        dt = NaN;
        time_before = time(1:peak_idx);
        time_after = time(peak_idx:end);
        V_C_before = V_C(1:peak_idx);
        V_C_after = V_C(peak_idx:end);
        
        idx_before = find(V_C_before >= half_height, 1, 'last');
        if ~isempty(idx_before) && idx_before < length(time_before)
            x1 = time_before(idx_before);
            x2 = time_before(idx_before + 1);
            y1 = V_C_before(idx_before);
            y2 = V_C_before(idx_before + 1);
            t1 = x1 + (half_height - y1) * (x2 - x1) / (y2 - y1);
        else
            t1 = NaN;
        end
        
        idx_after = find(V_C_after >= half_height, 1, 'first');
        if ~isempty(idx_after) && idx_after > 1
            x1 = time_after(idx_after - 1);
            x2 = time_after(idx_after);
            y1 = V_C_after(idx_after - 1);
            y2 = V_C_after(idx_after);
            t2 = x1 + (half_height - y1) * (x2 - x1) / (y2 - y1);
        else
            t2 = NaN;
        end
        
        if ~isnan(t1) && ~isnan(t2)
            dt = t2 - t1;
        end

        % Gaussian fit for pulse area
        % Validate input data before fitting
        if isempty(time) || isempty(V_C) || any(isnan(time)) || any(isnan(V_C)) || length(time) < 5
            warning('Invalid data for file %d: time or V_C is empty, NaN, or too short', PK);
            A = NaN;
            As(i) = NaN;
            As_err(i) = NaN;
            taus(i) = NaN;
            taus_err(i) = NaN;
            Ds(i) = NaN;
            Ds_err(i) = NaN;
            mus(i) = NaN;
            mus_err(i) = NaN;
            continue;
        end
        
        % Gaussian fit for pulse area
        gaussianFcn = @(p, t) p(1) * exp(-((t - p(2)).^2) / (2 * p(3)^2)) + p(4);
        baseline_guess = mean(V_C([1:10 end-9:end]));
        amplitude_guess = peak - baseline_guess;
        sigma_guess = dt / (2 * sqrt(2 * log(2)));
        initial_guess = [amplitude_guess, peak_time, sigma_guess, baseline_guess];
        
        % Define fittype with explicit independent variable 't'
        ft = fittype(@(a, b, c, d, t) a * exp(-((t - b).^2) / (2 * c^2)) + d, ...
                     'independent', 't', 'coefficients', {'a', 'b', 'c', 'd'});
        
        fit_options = fitoptions('Method', 'NonlinearLeastSquares', ...
                                'Lower', [-Inf, min(time), 0, -Inf], ...
                                'Upper', [0, max(time), Inf, Inf], ...
                                'StartPoint', initial_guess);
        
        try
            [fit_result, gof] = fit(time, V_C, ft, fit_options);
            a = fit_result.a;
            b = fit_result.b;
            c = fit_result.c;
            d = fit_result.d;
            
            % Calculate pulse area: A = |a| * c * sqrt(2*pi)
            A = abs(a) * c * sqrt(2 * pi);
            
            % Validate area and fit quality
            if ~isnan(A) && A > 0 && A < 1e-3 && gof.rsquare > 0.8
                As(i) = A;
                ci = confint(fit_result, 0.95);
                a_err = (ci(2, 1) - ci(1, 1)) / 2;
                c_err = (ci(2, 3) - ci(1, 3)) / 2;
                As_err(i) = A * sqrt((a_err / abs(a))^2 + (c_err / c)^2);
            else
                warning('Invalid pulse area for file %d: A = %.2e, R^2 = %.2f', PK, A, gof.rsquare);
                A = NaN;
                As(i) = NaN;
                As_err(i) = NaN;
            end
        
            % Plot data and fit
            if ismember(PK, use2)
                j = j + 1;
                % Plot data points and capture the plot handle
                h_data = plot((time - peak_time), V_C, '-', 'DisplayName', ['$d$ = ' num2str(distance) ' cm']);
                % Get the color of the data plot
                data_color = h_data.Color;
                % Plot Gaussian fit with the same color
                t_fit = linspace(min(time), max(time), 1000);
                V_fit = gaussianFcn([a, b, c, d], t_fit);
                plot((t_fit - peak_time), V_fit, '--', 'Color', data_color, 'HandleVisibility', 'off');
                legend_entries_voltage{j} = ['$d$ = ' num2str(distance) ' cm'];
                axis([-3.59369e-6 3.854e-6 -0.13 0.001]);
            end
        catch e
            warning('Fit failed for file %d: %s', PK, e.message);
            A = NaN;
            As(i) = NaN;
            As_err(i) = NaN;
        end
        t = peak_time;

        % Store data
        peaks(i) = peak;
        ts(i) = t;
        dts(i) = dt;
    else
        fprintf('File not found: %s\n', file_path);
        As(i) = NaN;
        taus(i) = NaN;
        Ds(i) = NaN;
        mus(i) = NaN;
        As_err(i) = NaN;
        taus_err(i) = NaN;
        Ds_err(i) = NaN;
        mus_err(i) = NaN;
    end
end

legend(legend_entries_voltage(1:j), 'Interpreter', 'latex', 'FontSize', 18, 'Location', 'best');
hold off;

%% Plot t vs. Vs, d

Vs = [dataVs(:,2) ; dataD(:,2)];
distances = [dataVs(:,3) ; dataD(:,3)];


figure(3);

subplot(1,2,1)
% t vs Vs (dataVs, blue)
x = Vs(1:u1);
y = ts(1:u1);
x_err = Vs_err*ones(size(ts(1:u1)));
y_err = ts_err(1:u1);

valid = ~isnan(x) & ~isnan(y);

errorbar(x(valid), y(valid)*1e6, y_err(valid)*1e6, y_err(valid)*1e6, x_err(valid),x_err(valid), ...
         '.', 'Color', 'b', 'LineWidth', 1.5);
ylabel('t ($\mu s$)', 'Interpreter', 'latex', 'FontSize', 25);
xlabel('$V_S$ (V)', 'Interpreter', 'latex', 'FontSize', 25);
grid on;
set(gca, 'FontSize', 25);

hold on

%fit
ft = fittype('a/x + b');
fit_options = fitoptions('Method', 'NonlinearLeastSquares', 'Weights', 1./y_err.^2);
fit_result = fit(x(valid), y(valid), ft, fit_options);
a_fit = fit_result.a;
b_fit = fit_result.b;
ci = confint(fit_result, 0.95);
a_fit_err = (ci(2,1) - ci(1,1)) / 2;
b_fit_err = (ci(2,2) - ci(1,2)) / 2;
fprintf('t by Vs: (%.2e ± %.2e)/Vs + %.2e ± %.2e\n', a_fit, a_fit_err, b_fit, b_fit_err);

x_fit = linspace(min(x), max(x), 100);
y_fit = fit_result(x_fit);
plot(x_fit, y_fit*1e6, '--', 'HandleVisibility', 'off');

%% t vs d (dataD, red)
subplot(1,2,2)
x = dataD(:,3)*10;
y = ts(u1+1:end)*1e6;
x_err = d_err*ones(size(dataD(:,3)))*10;
y_err = ts_err(u1+1:end)*1e6;

valid = ~isnan(x) & ~isnan(y); 

errorbar(x(valid),y(valid) ,y_err(valid) , y_err(valid),x_err(valid),x_err(valid), ...
         '.', 'Color', 'r', 'LineWidth', 1.5);
hold on

%fit
ft = fittype('a*x + b');
fit_options = fitoptions('Method', 'NonlinearLeastSquares', 'Weights', 1./y_err.^2);
fit_result = fit(x(valid), y(valid), ft, fit_options);
v_drift = 1./fit_result.a;
y0 = fit_result.b;
ci = confint(fit_result, 0.95);
v_drift_err = (ci(2,1) - ci(1,1)) / 2;
fprintf('Drift velocity v_drift: %.2e ± %.2e cm/s\n', v_drift * 1e-6 * L / 0.29, v_drift_err * 1e-6 * L / 0.29);

x_fit = linspace(min(x), max(x), 100);
y_fit = fit_result(x_fit);
plot(x_fit, y_fit, '--', 'HandleVisibility', 'off');

ylabel('t ($\mu s$)', 'Interpreter', 'latex', 'FontSize', 25);
xlabel('d (mm)', 'Interpreter', 'latex', 'FontSize', 25);
grid on;
set(gca, 'FontSize', 25);

%% parameters graphs
figure(4);

%% Tau (dataVs blue, dataD red)
figure; %(a)
subplot(2,2,1)
x = -log(As);   x = x(1:u1);
x_err = 4*As_err ./ As;    x_err = x_err(1:u1);
y = ts(1:u1);
y_err = ts_err(1:u1);

valid = ~isnan(x) & ~isnan(y);

errorbar(x(valid), y(valid)*1e3,y_err(valid)*1e3, y_err(valid)*1e3 , ...
         x_err(valid), x_err(valid), '.', 'Color', 'b', 'LineWidth', 1.5, ...
         'DisplayName', 'Varying $V_s$');

title('(a)', 'Interpreter', 'latex', 'FontSize', 20)
hold on;

x = -log(As(u1+1:end));
y = ts(u1+1:end);
x_err = As_err(u1+1:end) ./ As(u1+1:end);
y_err = ts_err(u1+1:end);

valid = ~isnan(x) & ~isnan(y);

%fit
ft = fittype('a*x + b');
fit_options = fitoptions('Method', 'NonlinearLeastSquares', 'Weights', 1./y_err(valid).^2);
fit_result = fit(x(valid), y(valid), ft, fit_options);
tau = fit_result.a;
y0 = fit_result.b;
ci = confint(fit_result, 0.95);
tau_err = (ci(2,1) - ci(1,1)) / 2;
fprintf('tau: %.2e ± %.2e s\n', tau, tau_err);

% x_fit = linspace(min(x), max(x), 100);
x_fit = linspace(14.2, 16.2, 100);
y_fit = fit_result(x_fit);

errorbar(x(valid),y(valid)*1e3,y_err(valid)*1e3,y_err(valid)*1e3,x_err(valid),x_err(valid), '.', 'Color', 'r', 'LineWidth', 1.5);
%          'DisplayName', 'Varying $d$');
plot(x_fit, y_fit*1e3, '--', 'HandleVisibility', 'off');

xlabel('$\ln A$ (V$\cdot$s)', 'Interpreter', 'latex', 'FontSize', 25);
ylabel('t (ms)', 'Interpreter', 'latex', 'FontSize', 25);
grid on;
set(gca, 'FontSize', 25);
% legend('show', 'Interpreter', 'latex', 'FontSize', 12);
hold off;

%% D (dataVs blue, dataD red)
figure;
ts3 = ts.^3; % Compute t^3
ts3_err = 3 * ts.^2 .* ts_err; % Error propagation: δ(t^3) = 3t^2 δt

x = ts3(1:u1);
x_err = ts3_err(1:u1);
y = (distances.*dts).^2./11.090354889;
y_err = y .* 2 .* sqrt((d_err ./ distances).^2 + (dts_err ./ dts).^2);
y = y(1:u1);
y_err = y_err(1:u1);

valid = ~isnan(x) & ~isnan(y);

errorbar(x(valid), y(valid),y_err(valid) , y_err(valid), ...
         x_err(valid), x_err(valid), '.', 'Color', 'b', 'LineWidth', 1.5, ...
         'DisplayName', 'Varying $V_s$');

x = ts3(u1+1:end);
y = (distances.*dts).^2./11.090354889;
y_err = y .* 2 .* sqrt((d_err ./ distances).^2 + (dts_err ./ dts).^2);
y= y(u1+1:end);
x_err = ts3_err(u1+1:end);

valid = ~isnan(x) & ~isnan(y);

title('(b)', 'Interpreter', 'latex', 'FontSize', 25)
hold on;
errorbar(x(valid),y(valid),y_err(valid),y_err(valid),x_err(valid),x_err(valid), '.', 'Color', 'r', 'LineWidth', 1.5);
%          'DisplayName', 'Varying $d$');

%fit
ft = fittype('a*x + b');
fit_options = fitoptions('Method', 'NonlinearLeastSquares', 'Weights', 1./y_err(valid).^2);
fit_result = fit(x(valid), y(valid), ft, fit_options);
D = fit_result.a;
y0 = fit_result.b;
ci = confint(fit_result, 0.95);
D_err = (ci(2,1) - ci(1,1)) / 2;
fprintf('D: %.2e ± %.2e cm^2/s\n', D, D_err);

x_fit = linspace(min(x), max(x), 100);
y_fit = fit_result(x_fit);
plot(x_fit, y_fit, '--', 'HandleVisibility', 'off');

xlabel('$t^3$ (s$^3$)', 'Interpreter', 'latex', 'FontSize', 25);
ylabel('$(d\Delta t)^2/16ln2$ (cm$^2$s$^2$)', 'Interpreter', 'latex', 'FontSize', 25);
grid on;
set(gca, 'FontSize', 25);
% legend('show', 'Interpreter', 'latex', 'FontSize', 12);
hold off;

%% Mu (dataVs blue, dataD red)
figure;

x = ts(u1+1:end);
x_err = ts_err(u1+1:end);
y = distances ./ (Vs);
y_err = y .* sqrt((d_err ./ distances).^2 + (ts_err ./ ts).^2 + (Vs_err ./ Vs).^2)/100;

errorbar(ts(1:u1)*1e3, y(1:u1), y_err(1:u1), y_err(1:u1), ...
         ts_err(1:u1)*1e3, ts_err(1:u1)*1e3, '.', 'Color', 'b', 'LineWidth', 1.5, ...
         'DisplayName', 'Varying $V_s$');


y = distances ./ (Vs);
y_err = y_err(u1+1:end);
y =y(u1+1:end);

valid = ~isnan(x) & ~isnan(y);

title('(c)', 'Interpreter', 'latex', 'FontSize', 25)
hold on;

%fit
ft = fittype('a*x + b');
fit_options = fitoptions('Method', 'NonlinearLeastSquares', 'Weights', 1./y_err(valid).^2);
fit_result = fit(x(valid), y(valid), ft, fit_options);
mu = fit_result.a;
y0 = fit_result.b;
ci = confint(fit_result, 0.95);
mu_err = (ci(2,1) - ci(1,1)) / 2;
fprintf('mu: %.2e ± %.2e cm^2/(V·s)\n', mu, mu_err);

x_fit = linspace(min(x), max(x), 100);
y_fit = fit_result(x_fit);

errorbar(x(valid)*1e3,y(valid),y_err(valid),y_err(valid),x_err(valid)*1e3,x_err(valid)*1e3, '.', 'Color', 'r', 'LineWidth', 1.5);
%          'DisplayName', 'Varying $d$');
plot(x_fit*1e3, y_fit, '--', 'HandleVisibility', 'off');


xlabel('t (ms)', 'Interpreter', 'latex', 'FontSize', 25);
ylabel('$dL/V_{s}$ (cm$^2$/V)', 'Interpreter', 'latex', 'FontSize', 25);
grid on;
set(gca, 'FontSize', 25);
% legend('show', 'Interpreter', 'latex', 'FontSize', 12);
hold off;

figure;
text(0.5, 0.5, '$V_s = 42 \, \mathrm{V}, \quad V_L = 27.7 \, \mathrm{V}$', ...
     'Interpreter', 'latex', 'FontSize', 25, ...
     'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
axis off;