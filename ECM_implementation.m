%% ===============================================
%  2RC ECM validation against WLTP measured voltage
%  - Uses WLTP meas.Time / meas.Current / meas.Voltage
%  - No synthetic noise
%  ===============================================

clear; clc; close all;

%% ---------------- User settings ----------------
cap_Ah      = 2.446;               % Ah
soc0        = 0.90;                % initial SOC at t=0 (fraction)
interp_kind = 'pchip';             % 'linear' or 'pchip'
clip_SOC    = true;

lut_path  = 'ecm_param_LuT_10pct.csv';   % expects columns: SOC,OCV,R0,R1,R2,C1,C2
data_path = fullfile('C:\Users\prateek_pc\Desktop\Case study\Prateek\final', ...
                     '10-17-19_22.42 951_WLTP_90a.mat');

%% ---------------- Load LuT ---------------------
assert(isfile(lut_path), 'LuT not found: %s', lut_path);
T = readtable(lut_path, 'PreserveVariableNames', true);

SOC_tab = T.SOC(:);
OCV_tab = T.OCV(:);
R0_tab  = T.R0(:);
R1_tab  = T.R1(:);
R2_tab  = T.R2(:);
C1_tab  = T.C1(:);
C2_tab  = T.C2(:);

if max(SOC_tab) > 1.01, SOC_tab = SOC_tab/100; end

m = isfinite(SOC_tab)&isfinite(OCV_tab)&isfinite(R0_tab)&isfinite(R1_tab)& ...
    isfinite(R2_tab)&isfinite(C1_tab)&isfinite(C2_tab);
SOC_tab = SOC_tab(m);
[ SOC_tab, idx ] = sort(SOC_tab);
OCV_tab = OCV_tab(idx); R0_tab = R0_tab(idx); R1_tab = R1_tab(idx);
R2_tab  = R2_tab(idx);  C1_tab = C1_tab(idx); C2_tab = C2_tab(idx);

assert(SOC_tab(1)>=0 && SOC_tab(end)<=1, 'SOC must be in [0,1]');

%% ---------------- Load WLTP --------------------
S = load(data_path);
assert(isfield(S,'meas') && isstruct(S.meas), 'Expected meas.* in WLTP file');

t = S.meas.Time(:);
I = S.meas.Current(:);
V_meas = S.meas.Voltage(:);

% Clean + align
m = isfinite(t)&isfinite(I)&isfinite(V_meas);
t = t(m); I = I(m); V_meas = V_meas(m);
[t, ia] = sort(t); I = I(ia); V_meas = V_meas(ia);

% Discharge positive
if mean(I) < 0, I = -I; end

dt_med = median(diff(t));
fprintf('Loaded WLTP: median dt = %.3f s, N = %d\n', dt_med, numel(t));

%% ---------------- Simulate ECM -----------------
N   = numel(t);
Q_as = cap_Ah * 3600;

SOC = zeros(N,1);
V1  = zeros(N,1);
V2  = zeros(N,1);
Vsim= zeros(N,1);

SOC(1) = min(1, max(0, soc0));

for k = 1:N
    s = SOC(k);

    % interpolate params at current SOC
    OCV = interp1(SOC_tab, OCV_tab, s, interp_kind, 'extrap');
    R0  = interp1(SOC_tab, R0_tab,  s, interp_kind, 'extrap');
    R1  = interp1(SOC_tab, R1_tab,  s, interp_kind, 'extrap');
    R2  = interp1(SOC_tab, R2_tab,  s, interp_kind, 'extrap');
    C1  = interp1(SOC_tab, C1_tab,  s, interp_kind, 'extrap');
    C2  = interp1(SOC_tab, C2_tab,  s, interp_kind, 'extrap');

    % terminal voltage (discharge-positive convention)
    Vsim(k) = OCV - V1(k) - V2(k) - I(k)*R0;

    % state updates
    if k < N
        dt_k = t(k+1) - t(k);
        if ~isfinite(dt_k) || dt_k <= 0, dt_k = dt_med; end

        a1 = exp(-dt_k/(R1*C1)); b1 = (1 - a1)*R1;
        a2 = exp(-dt_k/(R2*C2)); b2 = (1 - a2)*R2;

        V1(k+1) = a1*V1(k) + b1*I(k);
        V2(k+1) = a2*V2(k) + b2*I(k);

        SOC(k+1) = SOC(k) - (I(k)*dt_k)/Q_as;   % coulomb counting
        if clip_SOC, SOC(k+1) = min(1, max(0, SOC(k+1))); end
    end
end

%% ---------------- Score vs measured -------------
Nmin   = min([numel(t), numel(I), numel(V_meas), numel(Vsim)]);
t      = t(1:Nmin);
I      = I(1:Nmin);
V_meas = V_meas(1:Nmin);
Vsim   = Vsim(1:Nmin);
SOC    = SOC(1:Nmin);

[rmse_V, mae_V] = metrics(Vsim, V_meas);
fprintf('Voltage RMSE  %.4f V\n', rmse_V);
fprintf('Voltage MAE   %.4f V\n', mae_V);

%% ---------------- Plots -------------------------
figure('Color','w');

subplot(3,1,1);
plot(t, I, 'LineWidth', 1.2); grid on;
xlabel('Time s'); ylabel('Current A'); title('WLTP current');

% subplot(3,1,2);
% plot(t, SOC, 'LineWidth', 1.2); grid on;
% xlabel('Time s'); ylabel('SOC frac'); title('State of charge');

subplot(3,1,2);
plot(t, V_meas, '.', 'MarkerSize', 5); hold on;
plot(t, Vsim, 'LineWidth', 1.2); grid on;
xlabel('Time s'); ylabel('Voltage V');
legend('Measured','ECM simulated','Location','best');
title(sprintf('Terminal voltage  RMSE %.4f V   MAE %.4f V', rmse_V, mae_V));

subplot(3,1,3);
plot(t, V_meas-Vsim, '.', 'MarkerSize', 5); hold on;
xlabel('Time s'); ylabel('Voltage V');
legend('Error','Location','best');
title(sprintf('Terminal voltage  RMSE %.4f V   MAE %.4f V', rmse_V, mae_V));
%% ---------------- Helpers -----------------------
function [rmse_v, mae_v] = metrics(yhat, y)
    e = yhat - y;
    rmse_v = sqrt(mean(e.^2,'omitnan'));
    mae_v  = mean(abs(e),'omitnan');
end
