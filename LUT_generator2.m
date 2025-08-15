
%  LuT Generator (resample to 0:10:100 grid and merge OCV)
%  - Loads base LuTs saved by parameter_extraction.m:
%       ecm_param_LuT.csv  (SOC,R0,R1,C1,R2,C2)   
%       ocv_soc_LuT.csv    (SOC,OCV)              
%  - Resamples both to SOC = 0:10:100 (%) and saves combined LuT:
%       ecm_param_LuT_10pct.(csv|mat) with SOC_pct,SOC,OCV,R0,R1,C1,R2,C2


clear; clc; close all;

% Load tables
P = readtable('ecm_param_LuT.csv');   % columns: SOC,R0,R1,C1,R2,C2
O = readtable('ocv_soc_LuT.csv');     % columns: SOC,OCV

% Ensure SOC is fractional [0..1] for interpolation
pSOC = P.SOC(:); if max(pSOC) > 1.5, pSOC = pSOC/100; end
oSOC = O.SOC(:); if max(oSOC) > 1.5, oSOC = oSOC/100; end

% Target grid: 0,10,20,...,100 (%)  -> fractional [0..1]
SOC_pct  = (0:10:100)';   % includes 0 and 100
SOC_grid = SOC_pct/100;

% Interpolate parameters to target grid
kind = 'pchip';
R0 = interp1(pSOC, P.R0, SOC_grid, kind, 'extrap');
R1 = interp1(pSOC, P.R1, SOC_grid, kind, 'extrap');
R2 = interp1(pSOC, P.R2, SOC_grid, kind, 'extrap');
C1 = interp1(pSOC, P.C1, SOC_grid, kind, 'extrap');
C2 = interp1(pSOC, P.C2, SOC_grid, kind, 'extrap');

% Interpolate OCV to the same grid
OCV = interp1(oSOC, O.OCV, SOC_grid, kind, 'extrap');

% Build combined LuT (includes OCV)
ECM_LuT10 = table(SOC_pct, SOC_grid, OCV, R0, R1, C1, R2, C2, ...
    'VariableNames', {'SOC_pct','SOC','OCV','R0','R1','C1','R2','C2'});

% Save in current folder
writetable(ECM_LuT10, 'ecm_param_LuT_10pct.csv');
save('ecm_param_LuT_10pct.mat', 'ECM_LuT10');

fprintf('Saved combined LuT to:\n  %s\n  %s\n', ...
    fullfile(pwd,'ecm_param_LuT_10pct.csv'), fullfile(pwd,'ecm_param_LuT_10pct.mat'));

%  plots
figure('Color','w'); 
subplot(2,3,1); plot(SOC_pct, R0,'-o'); grid on; xlabel('SOC (%)'); ylabel('R0 [\Omega]');
subplot(2,3,2); plot(SOC_pct, R1,'-o'); grid on; xlabel('SOC (%)'); ylabel('R1 [\Omega]');
subplot(2,3,3); plot(SOC_pct, R2,'-o'); grid on; xlabel('SOC (%)'); ylabel('R2 [\Omega]');
subplot(2,3,4); plot(SOC_pct, C1,'-o'); grid on; xlabel('SOC (%)'); ylabel('C1 [F]');
subplot(2,3,5); plot(SOC_pct, C2,'-o'); grid on; xlabel('SOC (%)'); ylabel('C2 [F]');
subplot(2,3,6); plot(SOC_pct, OCV,'-');  grid on; xlabel('SOC (%)'); ylabel('OCV [V]');
sgtitle('ECM Parameters + OCV @ 10% grid');
