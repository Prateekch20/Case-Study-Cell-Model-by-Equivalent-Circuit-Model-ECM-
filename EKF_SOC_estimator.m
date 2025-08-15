
%  SoC Reference and EKF Validation on a 2RC ECM
%  States: x = [SOC; V1; V2]
%  Meas:   y = Vt = OCV(SOC) - V1 - V2 - I*R0
%  Convention: Discharge current > 0 reduces SOC
%  Temperature: 25 C (fixed)
%  

clear; clc; close all;

%% settings 
cap_Ah        = 2.446;        % nominal capacity [Ah]
soc0_cc       = 1.00;       % initial SOC for Coulomb counting reference
soc0_ekf      = 0.80;       % initial SOC guess for EKF
meas_noise_sd = 0.010;      % voltage noise sigma [V] for synthetic "measured" V
interp_kind   = 'pchip';    % 'linear' or 'pchip'
clip_SOC      = true;
rng(7);

% EKF tuning
%Qk = diag([1e-6, 1e-3, 1e-3]);   % process noise cov for [SOC, V1, V2]
%Qk = diag([1e-5, 5e-3, 5e-3]);   % was [1e-6, 1e-3, 1e-3]
 %Qk = diag([1e-9, 5e-3, 5e-3]);   % perfect for previous lut
% Qk = diag([1e-10, 5e-3, 5e-3]);
 Qk = diag([1e-10, 6e-3, 6e-3]);
Rk = 1e-4;                        % measurement noise variance (V^2)

%%  OCV–SOC LuT 
%%  LuT load 
lut_file = 'ecm_param_LuT_10pct.csv';
T = readtable(lut_file,'PreserveVariableNames',true);

% If SOC as fraction [0..1]
SOC_tab = T.SOC(:);

% (If 'SOC_pct' 
% SOC_tab = T.SOC_pct(:)/100;

OCV_tab = T.OCV(:);
R0_tab  = T.R0(:);
R1_tab  = T.R1(:);
R2_tab  = T.R2(:);
C1_tab  = T.C1(:);
C2_tab  = T.C2(:);


[SOC_tab, idx] = sort(SOC_tab);
OCV_tab = OCV_tab(idx);  R0_tab = R0_tab(idx);  R1_tab = R1_tab(idx);
R2_tab  = R2_tab(idx);   C1_tab = C1_tab(idx);  C2_tab = C2_tab(idx);

% EKF linearization slope
dOCV_dSOC_tab = gradient(OCV_tab, SOC_tab);

% to check
assert(SOC_tab(1)>=0 && SOC_tab(end)<=1, 'SOC must be in [0,1]');


%% Load UDDS profile (meas.Time, meas.Current)
udds_file = 'C:\Users\prateek_pc\Desktop\Case study\Prateek\final\UDDS_25degC.mat';
S = load(udds_file);
assert(isfield(S,'meas') && isstruct(S.meas), 'Expected struct "meas" in UDDS file');

% Pull time and current
assert(isfield(S.meas,'Time') && isfield(S.meas,'Current'), ...
    'Expected meas.Time and meas.Current in UDDS file');
t = S.meas.Time(:);
I = S.meas.Current(:);
V_meas  = S.meas.Voltage(:);

% aligne
mask = isfinite(t) & isfinite(I) & isfinite(V_meas);
t = t(mask); I = I(mask); V_meas = V_meas(mask);
[t, idx] = sort(t); I = I(idx); V_meas = V_meas(idx);

% Compute dt and flip sign so discharge is positive
dt = median(diff(t));
if mean(I) < 0
    I = -I;
end

fprintf('Loaded UDDS: N = %d, dt = %.6f s, duration = %.1f s (%.2f h)\n', ...
    numel(t), dt, t(end)-t(1), (t(end)-t(1))/3600);



%%  Coulomb counting reference 
Q_as = cap_Ah * 3600;
SOC_ref = soc0_cc - cumtrapz(t, I) / Q_as;   % discharge positive lowers SOC
if clip_SOC, SOC_ref = min(1, max(0, SOC_ref)); end

%%  ECM simulation (truth V) 

V1 = zeros(size(t));
V2 = zeros(size(t));
Vt_true = zeros(size(t));
SOC_sim = SOC_ref;  % use the reference SOC to set parameters while simulating truth

for k = 1:numel(t)
    socq = clip01(SOC_sim(k));

    % Interpolate parameters 
    OCV = interp1(SOC_tab, OCV_tab, socq, interp_kind, 'extrap');
    r0  = interp1(SOC_tab, R0_tab,  socq, interp_kind, 'extrap');
    r1  = interp1(SOC_tab, R1_tab,  socq, interp_kind, 'extrap');
    r2  = interp1(SOC_tab, R2_tab,  socq, interp_kind, 'extrap');
    c1  = interp1(SOC_tab, C1_tab,  socq, interp_kind, 'extrap');
    c2  = interp1(SOC_tab, C2_tab,  socq, interp_kind, 'extrap');


    % Terminal voltage
    Vt_true(k) = OCV - V1(k) - V2(k) - I(k)*r0;

    %  RC branch updates
    if k < numel(t)
        a1 = exp(-dt/(r1*c1)); b1 = (1 - a1)*r1;
        a2 = exp(-dt/(r2*c2)); b2 = (1 - a2)*r2;
        V1(k+1) = a1*V1(k) + b1*I(k);
        V2(k+1) = a2*V2(k) + b2*I(k);
    end
end

% Add measurement noise to create y_k
V_meas = V_meas(:);
    N = min([numel(t), numel(I), numel(V_meas), numel(Vt_true)]);
    t       = t(1:N);
    I       = I(1:N);
    V_meas  = V_meas(1:N);
    Vt_true = Vt_true(1:N);

    y_meas = V_meas;

    % Score ECM vs measured
    [rmse_V, mae_V] = metrics(Vt_true, V_meas);



%% SOC₀ grid search against the first voltage sample to remove initial bias, it improved the initial value problem.
soc_grid = linspace(0.5, 1.0, 101);
best = inf; soc0_best = soc0_ekf;
i0 = I(1);
for s = soc_grid
    OCVg = interp1(SOC_tab, OCV_tab, min(1,max(0,s)), 'pchip', 'extrap');
    r0g  = interp1(SOC_tab, R0_tab,  min(1,max(0,s)), 'pchip', 'extrap');  % use your R0_tab
    Vpred = OCVg - i0*r0g;   % assuming V1=V2=0 at start
    err = abs(y_meas(1) - Vpred);
    if err < best, best = err; soc0_best = s; end
end
soc0_ekf = soc0_best;  xk = [soc0_ekf; 0; 0];


%% - EKF 
xk = [soc0_ekf; 0; 0];           % initial state [SOC; V1; V2]
Pk = diag([1e-3, 1e-2, 1e-2]);   % initial covariance
x_hist = zeros(numel(t),3); x_hist(1,:) = xk.';
resid  = zeros(numel(t),1);

for k = 1:numel(t)
    socq = clip01(xk(1));
    [OCV, r0, r1, r2, c1, c2] = lut_interp_all(socq);

    % Exact discrete dynamics with parameters frozen at socq
    a1 = exp(-dt/(r1*c1)); b1 = (1 - a1)*r1;
    a2 = exp(-dt/(r2*c2)); b2 = (1 - a2)*r2;

    % Prediction step
    x_pred = [ xk(1) - (I(k)*dt)/Q_as;
               a1*xk(2) + b1*I(k);
               a2*xk(3) + b2*I(k) ];

    Fk = [ 1,   0,   0;       %jacobian Fk
           0,  a1,   0;
           0,   0,  a2 ];      
    P_pred = Fk*Pk*Fk.' + Qk;

  % Measure step
s_pred    = min(max(x_pred(1), SOC_tab(1)), SOC_tab(end));
dOCV_dSOC = interp1(SOC_tab, dOCV_dSOC_tab, s_pred, interp_kind, 'extrap');
Hk        = [ dOCV_dSOC,  -1,  -1 ];
y_pred    = interp1(SOC_tab, OCV_tab, s_pred, interp_kind, 'extrap') ...
            - x_pred(2) - x_pred(3) ...
            - I(k) * interp1(SOC_tab, R0_tab, s_pred, interp_kind, 'extrap');

% Adaptive measurement noise
Rk_base = 1e-4;     % base variance [V^2]
alpha   = 1e-3;     % tune 1e-3..1e-2
slope   = max(1e-6, abs(dOCV_dSOC));
Rk_eff  = Rk_base + alpha/(slope^2);

% Update
Sk = Hk*P_pred*Hk.' + Rk_eff;
Kk = (P_pred*Hk.')/Sk;
rk = y_meas(k) - y_pred;

xk = x_pred + Kk*rk;
Pk = (eye(3) - Kk*Hk)*P_pred;
xk(1) = min(max(xk(1), SOC_tab(1)), SOC_tab(end));   % clamp to LuT domain


    x_hist(k,:) = xk.';
    resid(k)    = rk;
end

SOC_ekf = x_hist(:,1);

%% - Validation metrics 
[rmse_soc, mae_soc] = metrics(SOC_ekf, SOC_ref);
fprintf('SOC RMSE = %.4f\n', rmse_soc);
fprintf('SOC MAE  = %.4f\n', mae_soc);



%% Ground truth via Coulomb counting
Q_as   = cap_Ah * 3600;                 % capacity in A·s
SOC_ref = soc0_cc - cumtrapz(t,I)/Q_as; % discharge positive lowers SOC
SOC_ref = min(1, max(0, SOC_ref));      % clip



%% 
e = SOC_ekf - SOC_ref;
rmse_soc = sqrt(mean(e.^2));
mae_soc  = mean(abs(e));
fprintf('SOC RMSE = %.6f\n', rmse_soc);
fprintf('SOC MAE  = %.6f\n', mae_soc);

%%  ground truth vs EKF SOC

subplot(2,1,1);
plot(t, SOC_ref, 'LineWidth', 1.3); hold on;
plot(t, SOC_ekf, 'LineWidth', 1.2);
grid on; xlabel('Time s'); ylabel('SOC frac');
legend('Coulomb counting ref','EKF estimate','Location','best');
title(sprintf('SOC trajectories  RMSE %.4f  MAE %.4f', rmse_soc, mae_soc));

subplot(2,1,2);
plot(t, SOC_ekf - SOC_ref, 'LineWidth', 1.2); grid on;
xlabel('Time s'); ylabel('SOC error'); title('EKF minus reference');
% 
%%  functions 
function y = clip01(x), y = min(1,max(0,x)); end

function [soc_col, ocv_col] = pick_cols(T, soc_names, ocv_names)
    vnames = lower(T.Properties.VariableNames);
    soc_col = pick_one(T, vnames, soc_names);
    ocv_col = pick_one(T, vnames, ocv_names);
end

function col = pick_one(T, vnames, opts)
    idx = [];
    for k = 1:numel(opts)
        j = find(strcmpi(vnames, lower(opts(k))), 1, 'first');
        if ~isempty(j), idx = j; break; end
    end
    assert(~isempty(idx), 'Required column not found in LuT CSV');
    col = T.(T.Properties.VariableNames{idx});
end

function I = tile_pattern(pattern, dt, T_total)
    % pattern: [duration_s, current_A] rows
    reps = ceil(T_total / sum(pattern(:,1)));
    one = build_block(pattern, dt);
    I = repmat(one, reps, 1);
    I = I(1:floor(T_total/dt)+1);
end

function I = build_block(pattern, dt)
    N = floor(sum(pattern(:,1))/dt);
    I = zeros(N,1);
    idx = 1;
    for k = 1:size(pattern,1)
        segN = floor(pattern(k,1)/dt);
        I(idx:idx+segN-1) = pattern(k,2);
        idx = idx + segN;
    end
    if idx <= N, I(idx:end) = pattern(end,2); end
end

function [rmse_v, mae_v] = metrics(yhat, y)
    e = yhat - y;
    rmse_v = sqrt(mean(e.^2));
    mae_v  = mean(abs(e));
end

%%  function to interpolate from LuT arrays 
function [OCV, R0, R1, R2, C1, C2] = lut_interp_all(soc)
    persistent SOC_tab_p OCV_tab_p R0_tab_p R1_tab_p R2_tab_p C1_tab_p C2_tab_p kind_p
    if isempty(SOC_tab_p)
        SOC_tab_p = evalin('base','SOC_tab');  OCV_tab_p = evalin('base','OCV_tab');
        R0_tab_p  = evalin('base','R0_tab');   R1_tab_p  = evalin('base','R1_tab');
        R2_tab_p  = evalin('base','R2_tab');   C1_tab_p  = evalin('base','C1_tab');
        C2_tab_p  = evalin('base','C2_tab');   kind_p    = evalin('base','interp_kind');
    end
    s = min(1, max(0, soc));
    OCV = interp1(SOC_tab_p, OCV_tab_p, s, kind_p, 'extrap');
    R0  = interp1(SOC_tab_p, R0_tab_p,  s, kind_p, 'extrap');
    R1  = interp1(SOC_tab_p, R1_tab_p,  s, kind_p, 'extrap');
    R2  = interp1(SOC_tab_p, R2_tab_p,  s, kind_p, 'extrap');
    C1  = interp1(SOC_tab_p, C1_tab_p,  s, kind_p, 'extrap');
    C2  = interp1(SOC_tab_p, C2_tab_p,  s, kind_p, 'extrap');
end

