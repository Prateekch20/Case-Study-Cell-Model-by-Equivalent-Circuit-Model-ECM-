
%  ECM Parameter Extraction from HPPC 
%  - Extracts R0, R1, C1, R2, C2 vs SOC using HPPC pulses
%  - Generates base LuTs: SOC -> [R0,R1,C1,R2,C2] and OCV(SOC)
%  - Validates by simulating ECM on selected profile and comparing V
%  - Assumptions: 25 °C, discharge current > 0, SOC in [0,1]

clear; clc; close all;

%% SETTINGS 
cap_Ah        = 2.446;        % nominal capacity for 98km
Q_as          = cap_Ah * 3600; % total charge in A·s (Coulombs)
soc_grid      = (0:0.1:1).';  % target SOC grid for parameter LuT
interp_kind   = 'pchip';       % 'linear' or 'pchip'



% Extraction settings
detect_dIdt_thr     = 0.1;            % Step threshold to detect pulse edges
I_rest_thr          = 0.02*cap_Ah;    % A threshold to consider "rest" (≈0.02C)
min_rest_s          = 15;             % minimum rest length used for OCV 
pre_step_avg_s      = 0.2;            % window before pulse start to average V for R0
post_step_avg_s     = 0.1;            % window right after step for R0
fit_rest_window_s   = 30;             % seconds of post-pulse rest to fit double-exponential

% Validation settings 
VALIDATE_ON = 'hppc';                 % 'cyclic' or 'hppc'

%%  LOAD HPPC DATA 
S = load('C:\Users\prateek_pc\Desktop\Case study\Prateek\final\10-16-19_20.31 951_HPPC.mat');
t = S.meas.Time(:);
I = S.meas.Current(:);
V = S.meas.Voltage(:);

% Clean 
m = isfinite(t) & isfinite(I) & isfinite(V);
t = t(m); I = I(m); V = V(m);
[t, idx] = sort(t); I = I(idx); V = V(idx);
[t, ia] = unique(t, 'stable'); I = I(ia); V = V(ia);

% Discharge positive (matches ECM sign convention)
if mean(I) < 0, I = -I; end

dt = median(diff(t));
fprintf('Loaded HPPC: N=%d, median dt=%.3fs\n', numel(t), dt);

% Map to the variable names 
hp_t       = t;
hp_I       = I;
hp_V       = V;
hp_SOC_opt = [];   

%%  PULSE DETECTIO 
pulses = detect_hppc_pulses(hp_t, hp_I, detect_dIdt_thr);
pulse_SOCs = linspace(1, 0, numel(pulses)).';


%% EXTRACT R0, R1, C1, R2, C2 
ex.R0 = nan(numel(pulses),1);
ex.R1 = nan(numel(pulses),1);
ex.R2 = nan(numel(pulses),1);
ex.C1 = nan(numel(pulses),1);
ex.C2 = nan(numel(pulses),1);
ex.OCV_pre = nan(numel(pulses),1);  % pre-pulse rest voltage

for k = 1:numel(pulses)
    pk = pulses(k);
    % R0 from instantaneous drop at pulse start
    [R0_k, Vpre, ~] = estimate_R0(hp_t, hp_I, hp_V, pk.k_step, pre_step_avg_s, post_step_avg_s);
    ex.R0(k) = R0_k;
    ex.OCV_pre(k) = Vpre;

    % Fit rest relaxation after pulse to double exponential
    [R1_k, C1_k, R2_k, C2_k] = fit_RC_relax(hp_t, hp_I, hp_V, pk, fit_rest_window_s);
    ex.R1(k) = R1_k;  ex.C1(k) = C1_k;
    ex.R2(k) = R2_k;  ex.C2(k) = C2_k;
end

% Clean and sort by SOC
[ pulse_SOCs, order ] = sort(pulse_SOCs, 'ascend');
R0_pts = ex.R0(order); R1_pts = ex.R1(order); R2_pts = ex.R2(order);
C1_pts = ex.C1(order); C2_pts = ex.C2(order); OCV_from_hppc = ex.OCV_pre(order); 

%% OCV(SOC) from external data
ocv_csv = 'C:\Users\prateek_pc\Desktop\Case study\Prateek\final\OCV_sheet.csv';
T = readtable(ocv_csv, 'PreserveVariableNames', true);

SOC_pts = str2double(erase(string(T.("SOC (%)")), "%"))/100;  % '95%' -> 0.95
OCV_pts = T.("OCV (V)");

% Clean, sort, unique
mask = isfinite(SOC_pts) & isfinite(OCV_pts);
SOC_pts = SOC_pts(mask); OCV_pts = OCV_pts(mask);
[SOC_pts, ia] = unique(SOC_pts, 'sorted'); 
OCV_pts = OCV_pts(ia);

% Build smooth OCV LuT on [0..1]; extrapolate outside [min,max]
OCV_SOC = (0:0.01:1).';                           % dense grid for OCV
OCV_tab = interp1(SOC_pts, OCV_pts, OCV_SOC, 'pchip', 'extrap');

%% BUILD PARAMETER LuT (R/C) 
R0_LuT = interp1(pulse_SOCs, R0_pts, soc_grid, interp_kind, 'extrap');
R1_LuT = interp1(pulse_SOCs, R1_pts, soc_grid, interp_kind, 'extrap');
R2_LuT = interp1(pulse_SOCs, R2_pts, soc_grid, interp_kind, 'extrap');
C1_LuT = interp1(pulse_SOCs, C1_pts, soc_grid, interp_kind, 'extrap');
C2_LuT = interp1(pulse_SOCs, C2_pts, soc_grid, interp_kind, 'extrap');

% Optional light smoothing 
R0_LuT = smoothdata(R0_LuT,'movmean',3);
R1_LuT = smoothdata(R1_LuT,'movmean',3);
R2_LuT = smoothdata(R2_LuT,'movmean',3);
C1_LuT = smoothdata(C1_LuT,'movmean',3);
C2_LuT = smoothdata(C2_LuT,'movmean',3);

% Save Tablees 
SOC_LuT = table(soc_grid, R0_LuT, R1_LuT, C1_LuT, R2_LuT, C2_LuT, ...
    'VariableNames', {'SOC','R0','R1','C1','R2','C2'});

OCV_LuT = table(OCV_SOC, OCV_tab, 'VariableNames', {'SOC','OCV'});

% Save LuTs in current folder
save('ecm_param_LuT.mat', 'SOC_LuT', 'OCV_LuT');
writetable(SOC_LuT, 'ecm_param_LuT.csv');
writetable(OCV_LuT, 'ocv_soc_LuT.csv');
fprintf('Saved base LuTs: ecm_param_LuT.(mat/csv), ocv_soc_LuT.csv\n');

%%  VALIDATION: SIMULATE ECM 
switch lower(VALIDATE_ON)
    case 'hppc'
        val_t = hp_t; val_I = hp_I; val_V_meas = hp_V;
    case 'cyclic'
        error('Set up cyclic data block if you want to validate on it.');
end

% Interp 
lut_interp = @(soc) deal( ...
    interp1(SOC_LuT.SOC, R0_LuT, clamp01(soc), interp_kind, 'extrap'), ...
    interp1(SOC_LuT.SOC, R1_LuT, clamp01(soc), interp_kind, 'extrap'), ...
    interp1(SOC_LuT.SOC, R2_LuT, clamp01(soc), interp_kind, 'extrap'), ...
    interp1(SOC_LuT.SOC, C1_LuT, clamp01(soc), interp_kind, 'extrap'), ...
    interp1(SOC_LuT.SOC, C2_LuT, clamp01(soc), interp_kind, 'extrap') );

ocv_interp = @(soc) interp1(OCV_LuT.SOC, OCV_LuT.OCV, clamp01(soc), 'pchip', 'extrap');

% Simulate ECM with exact RC discretization; SOC from CC on validation I
SOC_val = 1 - cumtrapz(val_t, val_I)/Q_as; SOC_val = clamp01(SOC_val);
V1 = zeros(size(val_t)); V2 = zeros(size(val_t)); V_sim = zeros(size(val_t));

for k = 1:numel(val_t)-1
    dtk = val_t(k+1)-val_t(k);
    s  = SOC_val(k);
    [r0,r1,r2,c1,c2] = lut_interp(s);
    OCVk = ocv_interp(s);
    V_sim(k) = OCVk - V1(k) - V2(k) - val_I(k)*r0;

    a1 = exp(-dtk/(r1*c1)); b1 = (1-a1)*r1;
    a2 = exp(-dtk/(r2*c2)); b2 = (1-a2)*r2;
    V1(k+1) = a1*V1(k) + b1*val_I(k);
    V2(k+1) = a2*V2(k) + b2*val_I(k);
end
[r0,r1,r2,c1,c2] = lut_interp(SOC_val(end));
V_sim(end) = ocv_interp(SOC_val(end)) - V1(end) - V2(end) - val_I(end)*r0;


eV = V_sim - val_V_meas;
rmse_V = sqrt(mean(eV.^2));
mae_V  = mean(abs(eV));
fprintf('Validation on %s: RMSE = %.4f V,  MAE = %.4f V\n', upper(VALIDATE_ON), rmse_V, mae_V);

%%  PLOTS 
figure('Color','w');
tiledlayout(2,3,'TileSpacing','compact');
nexttile; plot(SOC_LuT.SOC, SOC_LuT.R0,'-o'); grid on; xlabel('SOC'); ylabel('R0 [\Omega]'); title('R0 vs SOC');
nexttile; plot(SOC_LuT.SOC, SOC_LuT.R1,'-o'); grid on; xlabel('SOC'); ylabel('R1 [\Omega]'); title('R1 vs SOC');
nexttile; plot(SOC_LuT.SOC, SOC_LuT.R2,'-o'); grid on; xlabel('SOC'); ylabel('R2 [\Omega]'); title('R2 vs SOC');
nexttile; plot(SOC_LuT.SOC, SOC_LuT.C1,'-o'); grid on; xlabel('SOC'); ylabel('C1 [F]');   title('C1 vs SOC');
nexttile; plot(SOC_LuT.SOC, SOC_LuT.C2,'-o'); grid on; xlabel('SOC'); ylabel('C2 [F]');   title('C2 vs SOC');
nexttile; plot(OCV_LuT.SOC, OCV_LuT.OCV,'-'); grid on; xlabel('SOC'); ylabel('OCV [V]'); title('OCV vs SOC');

figure('Color','w');
plot(val_t, val_V_meas, 'k-', 'DisplayName','Measured'); hold on;
plot(val_t, V_sim, 'b-', 'DisplayName','Simulated ECM');
grid on; xlabel('Time [s]'); ylabel('Voltage [V]');
legend('Location','best'); title(sprintf('Validation: RMSE %.4f V, MAE %.4f V', rmse_V, mae_V));

%%  Functions
function y = clamp01(x), y = min(1,max(0,x)); end

function pulses = detect_hppc_pulses(t, I, dI_thr)
    dI = [0; diff(I)];
    k_steps = find(abs(dI) >= dI_thr);
    pulses = struct('k_step',{},'k_pulse_end',{},'k_rest_start',{},'k_rest_end',{});
    for ks = k_steps(:).'
        if ks >= numel(I), continue; end
        if abs(I(ks+1)) < 1e-9, continue; end
        if abs(I(ks+1)) <= abs(I(ks)), continue; end
        k_end = ks + find(abs(I(ks+1:end)) < 1e-9, 1, 'first');
        if isempty(k_end), continue; end
        k_rest_end = k_end - 1 + find(abs(diff(I(k_end:end))) >= dI_thr, 1, 'first');
        if isempty(k_rest_end), k_rest_end = numel(I); end
        s.k_step = ks+1;
        s.k_pulse_end = k_end;
        s.k_rest_start = k_end;
        s.k_rest_end   = k_rest_end;
        pulses(end+1) = s; %#ok<AGROW>
    end
    if isempty(pulses), return; end
    keep = true(1,numel(pulses));
    for i = 2:numel(pulses)
        if pulses(i).k_step - pulses(i-1).k_step < 5
            keep(i) = false;
        end
    end
    pulses = pulses(keep);
end

function [R0, Vpre, Vpost] = estimate_R0(t, I, V, k_step, pre_win_s, post_win_s)
    dt = median(diff(t));
    preN  = max(1, round(pre_win_s/dt));
    postN = max(1, round(post_win_s/dt));
    i1 = max(1, k_step-preN);
    i2 = k_step-1;
    j1 = k_step;
    j2 = min(k_step+postN-1, numel(V));
    Vpre  = mean(V(i1:i2));  Vpost = mean(V(j1:j2));
    Ipre  = mean(I(i1:i2));  Ipost = mean(I(j1:j2));
    dV = Vpre - Vpost;  dI = Ipost - Ipre;
    if abs(dI) < 1e-9, R0 = NaN; else, R0 = dV / dI; end
    R0 = abs(R0);
end

function [R1, C1, R2, C2] = fit_RC_relax(t, I, V, p, fit_window_s)
    k0 = p.k_rest_start;
    k1 = min(numel(t), k0 + max(5, round(fit_window_s/median(diff(t)))));
    tr = t(k0:k1) - t(k0);
    Vr = V(k0:k1);
    Ipre  = mean(I(p.k_step-2 : p.k_step-1));
    Ipost = mean(I(p.k_step : p.k_pulse_end-1));
    Istep = Ipost - Ipre;
    if abs(Istep) < 1e-9, R1=NaN; C1=NaN; R2=NaN; C2=NaN; return; end
    V_inf = mean(V(max(k1-2,1):k1));
    dV = Vr - V_inf;
    A1_0 = 0.5*max(dV);  A2_0 = 0.5*max(dV);
    tau1_0 = 2; tau2_0 = 20;
    x0 = [A1_0, A2_0, tau1_0, tau2_0];
    lb = [0, 0, 0.2,  2];
    ub = [5*max(dV), 5*max(dV), 200, 400];
    f = @(x,tq) x(1)*exp(-tq./x(3)) + x(2)*exp(-tq./x(4));
    have_lsq = exist('lsqcurvefit','file')==2;
    try
        if have_lsq
            opts = optimoptions('lsqcurvefit','Display','off');
            x = lsqcurvefit(f, x0, tr, dV, lb, ub, opts);
        else
            sse = @(x) sum((dV - f(x,tr)).^2);
            x = fminsearch(sse, x0);
            x = max(x, lb); x = min(x, ub);
        end
    catch
        x = x0;
    end
    A1 = max(x(1), 0);  A2 = max(x(2), 0);
    tau1 = max(x(3), 1e-3); tau2 = max(x(4), 1e-3);
    R1 = abs(A1 / Istep);  R2 = abs(A2 / Istep);
    C1 = tau1 / max(R1, 1e-9);  C2 = tau2 / max(R2, 1e-9);
end
