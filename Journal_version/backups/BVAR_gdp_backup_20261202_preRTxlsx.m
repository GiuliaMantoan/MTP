%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%  GDP AT-RISK  —  Recursive OOS BVAR  (Quarterly, Minnesota Prior)
%%
%%  Authors : Aikman, Bidder, Lloyd, Mantoan, Maso S., Mori, Tong
%%  Updated : April 2026
%%
%%  PIPELINE
%%    1. Load raw VAR variables for the baseline specification
%%    2. Estimate prior scale factors (sigma) from AR(1) residuals
%%    3. Recursive OOS: for each origin, estimate on expanding window,
%%       build Minnesota prior via dummy observations, compute Normal-IW
%%       posterior, draw from posterior, simulate h-step paths
%%    4. Collect predictive quantiles  →  pred_q  (same format as QR)
%%    5. Compute average WIS for comparison against QR specifications
%%    6. Save .mat output; produce rolling and forward fan charts
%%
%%  COVID TREATMENT
%%    Quarters Q1 2020 – Q1 2023 are excluded from the estimation sample
%%    entirely (both Y and X rows are dropped).  No dummy variable is used.
%%    Set cfg.covidStart / cfg.covidEnd to adjust the exclusion window.
%%
%%  BVAR SETTINGS  (cfg.bvar.*)
%%    p       : VAR lag order
%%    lambda1 : overall tightness  (smaller = tighter; 0.1–0.3 typical)
%%    lambda3 : lag decay exponent (1 = harmonic; 2 = faster decay)
%%    lambda4 : diffuseness of constant prior (large = very diffuse)
%%    delta   : N×1 prior mean for own first lag (1 = RW; 0 = stationary)
%%    nDraws  : posterior Monte Carlo draws per origin
%%
%%  OUTPUT FORMAT
%%    pred_q  : nOrigins × Qn × horizons  — same as QR scripts
%%    Variable 1 in the VAR (cfg.var.dep) is the forecast target.
%%    h=1 = nowcast; h=2..13 = 1..12 quarters ahead.
%%
%%  REQUIRES: Statistics and Machine Learning Toolbox (wishrnd)
%%            dataloading_quarterly.m  (intermediate_codes folder)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

close all; clc;
% Data set: set gdp_vintage before calling this script ('FR', 'LV' or 'RT');
% run_BVAR_gdp_both.m runs all three. Default = first release.
%   RT: GDP and monthly GDP as published at each origin (Data/GaRDataRT_gdp.mat),
%       origins from 2018Q2 only; reads MAIN_gdp outputs *_RT, saves BVAR_gdp_pred_q_RT.mat
%   FR: g4rgdp_first + mgdp_fe,  reads MAIN_gdp outputs *_OOS, saves BVAR_gdp_pred_q.mat
%   LV: g4rgdp       + mgdp_yoy, reads MAIN_gdp outputs *_LV,  saves BVAR_gdp_pred_q_LV.mat
if ~exist('gdp_vintage','var'), gdp_vintage = 'FR'; end
clearvars -except gdp_vintage
switch gdp_vintage
    case 'FR', bv_dep = 'g4rgdp_first'; bv_act = 'mgdp_fe';  qr_sfx = 'OOS'; bv_sfx = '';    is_rt = false;
    case 'LV', bv_dep = 'g4rgdp';       bv_act = 'mgdp_yoy'; qr_sfx = 'LV';  bv_sfx = '_LV'; is_rt = false;
    case 'RT', bv_dep = 'g4rgdp';       bv_act = 'mgdp_yoy'; qr_sfx = 'RT';  bv_sfx = '_RT'; is_rt = true;
    otherwise, error('Unknown gdp_vintage: %s', gdp_vintage);
end
fprintf('BVAR GDP — data set %s (%s, %s)\n', gdp_vintage, bv_dep, bv_act);

%% ── PATHS ────────────────────────────────────────────────────────────────
scriptDir = fileparts(mfilename('fullpath'));

dataFile = fullfile(scriptDir, 'GaRDataRaw_quarterly_BIS_march.xlsx');
outDir   = fullfile(scriptDir, 'Outputs', 'BVAR');
figDir   = fullfile(outDir, 'figures_gdp');

mkdirs({outDir, figDir});

addpath(fullfile(scriptDir, 'intermediate_codes'));
addpath(fullfile(scriptDir, 'functions'));

%% ── CONFIGURATION ────────────────────────────────────────────────────────

% Sample
cfg.startT   = datenum(1980, 6, 30);
cfg.endT     = datenum(2025, 12, 31);   % same sample end as MAIN_gdp (2026Q1 data is a placeholder)
cfg.startEst = datenum(2004, 3, 31);   % first forecast origin

% VAR variables — variable 1 is the forecast target (dep var).
% Swap in commented alternatives to change the specification.
cfg.var.dep = bv_dep;                         % same as MAIN_gdp for this data set

cfg.var.current_act = bv_act;                    % current economic activity (same as MAIN_gdp)
%                      'pmi_out_long'
%                      'pmi_out_fut_long'

cfg.var.leverage    =  'global_credit_level'; %'global_credit';            % leverage / credit-to-GDP
%                      'delta_3y_credit_to_gdp_all'

cfg.var.fci         = 'ciss_uk_scaled';           % financial conditions (same as MAIN_gdp)
%                      'market_vol_uk'
%                      'yield_curve_slope'

cfg.var.macro_cond  = 'g4_import_deflator_fuel';  % nominal / external indicator
%                      'g4infl'
%                      'inflation_expectations'

cfg.var.labour      = 'labour';                   % labour-market indicator

% Collect in VAR order (dep var first, then predictors)
cfg.varnames = {cfg.var.dep, cfg.var.current_act, cfg.var.leverage, ...
                cfg.var.fci, cfg.var.macro_cond};

% Covid sample exclusion  — rows in [covidStart, covidEnd] are dropped from
% both Y and X before estimation at every recursive origin.
cfg.covidStart = datenum(2020, 3, 31);   % Q1 2020 (first excluded quarter)
cfg.covidEnd   = datenum(2023, 3, 31);   % Q1 2023 = MAIN_gdp window (Q1 2022 + 4-quarter lag buffer)

% Minnesota prior hyperparameters
cfg.bvar.p       = 1;     % VAR lag order  (1 recommended for quarterly data)
cfg.bvar.lambda1 = 0.2;   % overall tightness
cfg.bvar.lambda3 = 1;     % lag decay exponent
cfg.bvar.lambda4 = 1e3;   % constant prior scale (large = diffuse)
cfg.bvar.delta   = ones(numel(cfg.varnames), 1);  % own-lag prior mean
%   Set delta(n) = 0 for growth-rate / stationary variables.

% Posterior Monte Carlo
cfg.bvar.nDraws = 5000;   % draws per origin  *** SET >= 5000 FOR PRODUCTION ***

% Forecast settings
cfg.horizons  = 14;             % h=1 nowcast; h=2..13 → 1..12 quarters ahead
cfg.quantiles = 0.05:0.05:0.95;

% Plotting
cfg.hPlot = [2, 5, 9];   % horizons shown in rolling fan and forward fan (1Q, 4Q, 8Q)

%% ── GLOBAL PLOT DEFAULTS ─────────────────────────────────────────────────
set(0, 'defaultAxesFontName',      'Times');
set(0, 'defaultAxesLineStyleOrder', '-|--|:');
set(0, 'defaultLineLineWidth',       1);
rng('default');

%% ════════════════════════════════════════════════════════════════════════
%%  1.  LOAD DATA  (no extra lag columns — VAR handles its own lags)
%% ════════════════════════════════════════════════════════════════════════

N = numel(cfg.varnames);

varnames     = cfg.varnames;
lagctryvar   = zeros(1, N);    % no extra lag columns in the table
lagglobalvar = [];
lags         = lagctryvar;
startT       = cfg.startT;    endT         = cfg.endT;
ctrynames    = {'UK'};         onlyuk       = 1;
fullFileName = dataFile;       covid        = 0;   % suppress covid in dataloading
dummyvarname = {'covid'};

dataloading_quarterly;   % produces countryData and dateNumeric

% Full-sample data matrix  (T_full × N)
T_full = height(countryData.UK);
Y_all  = nan(T_full, N);
for n = 1:N
    Y_all(:, n) = countryData.UK.(cfg.varnames{n});
end

% -- Credit: use the same transformed series as the QR (MAIN_gdp.m) --------
%  i.e. whatever transformation MAIN_gdp applies to global_credit_level.
%  MAIN_gdp saves explvar with one-quarter-lagged predictors in the order
%  {current_act, leverage, fci, macro_cond}, so credit is column 2 and row t
%  holds credit at t-1. The VAR does its own lags, so shift it back one quarter.
xv  = load(fullfile(scriptDir, 'Outputs', sprintf('explanatoryvar_gdp_%s.mat', qr_sfx)), 'explvar');
av  = load(fullfile(scriptDir, 'Outputs', sprintf('actual_gdp_yoy_%s.mat', qr_sfx)), 'dateNumeric_full');
assert(strcmp(cfg.varnames{3}, 'global_credit_level'), 'Credit must be VAR variable 3.');
[~, ia, ib] = intersect(dateNumeric(:), av.dateNumeric_full(:));
cred_l1 = NaN(T_full, 1);
cred_l1(ia) = xv.explvar(ib, 2);
Y_all(:, 3) = [cred_l1(2:end); NaN];
clear xv av ia ib cred_l1

% -- Real-time vintages (RT only): GDP (VAR variable 1) and monthly GDP (variable 2)
%  as published at each origin, aligned to dateNumeric rows.
if is_rt
    assert(strcmp(cfg.varnames{1}, cfg.var.dep) && strcmp(cfg.varnames{2}, cfg.var.current_act), ...
        'RT: GDP and monthly GDP must be VAR variables 1 and 2.');
    rt = load(fullfile(scriptDir, 'Data', 'GaRDataRT_gdp.mat'), 'ref_dn', 'origin_dn', 'g4rgdp_rt', 'mgdp_rt');
    [tf_rt, loc_rt] = ismember(dateNumeric(:), rt.ref_dn(:));
    rt_dep = NaN(numel(dateNumeric), numel(rt.origin_dn));   rt_act = rt_dep;
    rt_dep(tf_rt, :) = rt.g4rgdp_rt(loc_rt(tf_rt), :);
    rt_act(tf_rt, :) = rt.mgdp_rt(loc_rt(tf_rt), :);
end

%% ── Estimation start and origin count ───────────────────────────────────
idx_est     = find(dateNumeric == cfg.startEst, 1);
last_origin = T_full;
assert(~isempty(idx_est), 'cfg.startEst not found in dateNumeric.');

nOrigins = last_origin - idx_est + 1;

%% ── Actual dep-var matrix for WIS  (nOrigins × horizons) ────────────────
act_filt = Y_all(idx_est:end, 1);
n_act    = numel(act_filt);
interm   = NaN(n_act, n_act);
for ii = 1:n_act
    interm(1:(n_act-ii+1), ii) = act_filt(ii:end);
end
actualvar = interm(1:cfg.horizons, :)';   % nOrigins × horizons

%% ════════════════════════════════════════════════════════════════════════
%%  2.  PRIOR SCALE FACTORS  (sigma from AR(1) residual SDs)
%% ════════════════════════════════════════════════════════════════════════

sigma_ar = nan(N, 1);
for n = 1:N
    y_n = Y_all(1 : idx_est-1, n);   % pre-estimation data only — no look-ahead
    y_n = y_n(~isnan(y_n));
    if numel(y_n) < 4
        sigma_ar(n) = std(y_n, 'omitnan');
        continue
    end
    Z_ar        = [ones(numel(y_n)-1, 1), y_n(1:end-1)];
    b_ar        = Z_ar \ y_n(2:end);
    sigma_ar(n) = std(y_n(2:end) - Z_ar * b_ar);
end

%% ════════════════════════════════════════════════════════════════════════
%%  3.  PRE-ALLOCATE OUTPUT
%% ════════════════════════════════════════════════════════════════════════

Qn = numel(cfg.quantiles);
p  = cfg.bvar.p;
K  = 1 + N * p;            % regressors: const + N*p lags  (fixed, no Covid col)

pred_q     = NaN(nOrigins, Qn, cfg.horizons);
pred_mu    = NaN(nOrigins, cfg.horizons);   % posterior predictive mean
pred_sigma = NaN(nOrigins, cfg.horizons);   % posterior predictive std dev

%% ════════════════════════════════════════════════════════════════════════
%%  4.  RECURSIVE OOS LOOP
%% ════════════════════════════════════════════════════════════════════════
%
%  At origin o  (absolute row = idx_est + o - 1):
%    Information set : Y_all(1 : origin_abs - 1, :)  [data through t-1]
%    Covid exclusion : rows with date in [covidStart, covidEnd] are dropped
%                      from both Y and X before estimation
%    Forecast target : column 1 of Y_all              [dep var = cfg.var.dep: g4rgdp_first (FR) or g4rgdp (LV)]
%    h=1             : nowcast (period t = origin_abs)
%    h=2..H          : 1..H-1 quarters ahead
%
%  Steps per origin:
%    (a) Slice Y_raw; remove NaN rows and Covid rows → Y_est
%    (b) Build X_rhs from Y_est lags
%    (c) Construct Minnesota dummy observations
%    (d) OLS on augmented system → B_hat, S_post, nu_post
%    (e) Draw (Sigma, B) from Normal-IW posterior
%    (f) Simulate H-step path → pred_q(o, :, h)

% Pre-compute Covid exclusion mask for the full date vector
covid_mask_full = dateNumeric(:) >= cfg.covidStart & ...
                  dateNumeric(:) <= cfg.covidEnd;   % T_full × 1 logical

fprintf('BVAR GDP: running %d origins...\n', nOrigins);
tic;

for o = 1:nOrigins

    origin_abs = idx_est + o - 1;
    T_full_est = origin_abs - 1;

    %% ── Build clean estimation sample (drop NaN and Covid rows) ─────────
    Y_raw  = Y_all(1:T_full_est, :);
    if is_rt   % replace GDP and monthly GDP with the vintage published at this origin
        j_rt = find(abs(rt.origin_dn - dateNumeric(origin_abs)) < 0.5, 1);
        if isempty(j_rt), continue; end
        Y_raw(:, 1) = rt_dep(1:T_full_est, j_rt);
        Y_raw(:, 2) = rt_act(1:T_full_est, j_rt);
    end
    cov_ex = covid_mask_full(1:T_full_est);          % Covid rows to exclude
    ok     = all(~isnan(Y_raw), 2) & ~cov_ex;        % keep: non-NaN, non-Covid
    Y_est  = Y_raw(ok, :);
    T_est  = size(Y_est, 1);

    if T_est <= p + K + 2, continue; end

    %% ── Construct LHS and RHS matrices ──────────────────────────────────
    T_reg = T_est - p;
    Y_lhs = Y_est(p+1:end, :);          % T_reg × N
    X_rhs = zeros(T_reg, K);
    X_rhs(:, 1) = 1;
    for lag = 1:p
        cols = 1 + (lag-1)*N + (1:N);
        X_rhs(:, cols) = Y_est(p+1-lag : T_est-lag, :);
    end

    %% ── Minnesota dummy observations ─────────────────────────────────────
    lam1 = cfg.bvar.lambda1;
    lam3 = cfg.bvar.lambda3;
    lam4 = cfg.bvar.lambda4;
    delt = cfg.bvar.delta;
    sig  = sigma_ar;

    % Dummy 1  (N*p rows) — lag coefficients
    Yd1 = zeros(N*p, N);
    Xd1 = zeros(N*p, K);
    for l = 1:p
        for j = 1:N
            row   = (l-1)*N + j;
            scale = sig(j) / (l^lam3 * lam1);
            Yd1(row, j)                = scale * delt(j);
            Xd1(row, 1 + (l-1)*N + j) = scale;
        end
    end

    % Dummy 2  (N rows) — error covariance
    Yd2 = diag(sig);
    Xd2 = zeros(N, K);

    % Dummy 3  (1 row) — diffuse constant
    Yd3    = zeros(1, N);
    Xd3    = zeros(1, K);
    Xd3(1) = 1 / lam4;

    % Augmented system
    Ystar = [Yd1; Yd2; Yd3; Y_lhs];
    Xstar = [Xd1; Xd2; Xd3; X_rhs];

    %% ── Normal-IW posterior (OLS on augmented data) ──────────────────────
    XXi     = (Xstar' * Xstar) \ eye(K);
    B_hat   = XXi * (Xstar' * Ystar);   % K×N
    E_aug   = Ystar - Xstar * B_hat;
    S_post  = E_aug' * E_aug;           % N×N
    nu_post = size(Ystar, 1) - K;

    if nu_post <= N + 1, continue; end

    %% ── Pre-compute Cholesky factors ─────────────────────────────────────
    [L_Omega, flag_Om] = chol(XXi, 'lower');   % K×K
    if flag_Om > 0, continue; end              % XXi not PD — skip
    S_inv = S_post \ eye(N);                   % for wishrnd

    %% ── Last p rows of Y_est for forecast initialisation ────────────────
    Y_init = Y_est(end-p+1:end, :);            % p×N

    %% ── Monte Carlo predictive draws ─────────────────────────────────────
    %
    %  Numerically stable IW draw:
    %    W ~ Wishart(S_inv, nu_post),  W = L_W * L_W'
    %    U = inv(L_W')  (upper triangular),  U*U' = Sigma = inv(W)
    %    N(0,Sigma) draws: U * randn(N,1)

    H      = cfg.horizons;
    nD     = cfg.bvar.nDraws;
    fc_dep = NaN(nD, H);

    for d = 1:nD

        W_draw        = wishrnd(S_inv, nu_post);
        [L_W, flag_W] = chol(W_draw, 'lower');
        if flag_W > 0, continue; end       % non-PD draw — discard

        U   = L_W' \ eye(N);              % upper triangular factor of Sigma
        B_d = B_hat + L_Omega * randn(K, N) * U';

        Y_path = [Y_init; NaN(H, N)];     % (p+H) × N
        for h = 1:H
            z_h    = zeros(1, K);
            z_h(1) = 1;
            for l = 1:p
                cols_l = 1 + (l-1)*N + (1:N);
                z_h(cols_l) = Y_path(p + h - l, :);
            end
            Y_path(p+h, :) = z_h * B_d + (U * randn(N, 1))';
        end

        fc_dep(d, :) = Y_path(p+1 : p+H, 1)';
    end

    %% ── Store predictive moments and quantiles ───────────────────────────
    for h = 1:H
        fc_h = fc_dep(:, h);
        fc_h = fc_h(~isnan(fc_h));
        if numel(fc_h) < 10, continue; end
        pred_q(o, :, h)  = quantile(fc_h, cfg.quantiles);
        pred_mu(o, h)    = mean(fc_h);
        pred_sigma(o, h) = std(fc_h);
    end

    if mod(o, 10) == 0
        fprintf('  Origin %3d / %d  (%.0f s)\n', o, nOrigins, toc);
    end

end

fprintf('Done. Total time: %.1f min\n', toc / 60);

%% ════════════════════════════════════════════════════════════════════════
%%  5.  WEIGHTED INTERVAL SCORE
%% ════════════════════════════════════════════════════════════════════════
ql3      = reshape(cfg.quantiles, 1, Qn, 1);
av3      = repmat(reshape(actualvar, nOrigins, 1, cfg.horizons), [1, Qn, 1]);
u3       = av3 - pred_q;
check    = max(ql3 .* u3, (ql3 - 1) .* u3);
bvar_wis = mean(check(~isnan(av3(:))), 'omitnan');
fprintf('BVAR average WIS: %.4f\n', bvar_wis);

%% ════════════════════════════════════════════════════════════════════════
%%  6.  SAVE
%% ════════════════════════════════════════════════════════════════════════
dateNumeric_est = dateNumeric(idx_est : idx_est + nOrigins - 1);

save(fullfile(outDir, ['BVAR_gdp_pred_q' bv_sfx '.mat']), ...
    'pred_q', 'pred_mu', 'pred_sigma', ...
    'actualvar', 'dateNumeric_est', 'cfg', 'bvar_wis', 'sigma_ar');

fprintf('Saved: %s\n', fullfile(outDir, ['BVAR_gdp_pred_q' bv_sfx '.mat']));

%% ════════════════════════════════════════════════════════════════════════
%%  7.  FIGURES
%% ════════════════════════════════════════════════════════════════════════

qt_idx      = arrayfun(@(q) find(abs(cfg.quantiles-q)<1e-8,1), ...
                       [0.05 0.10 0.25 0.50 0.75 0.90 0.95]);

quarters_est = datetime(dateNumeric_est, 'ConvertFrom','datenum');
actualDT     = datetime(dateNumeric,     'ConvertFrom','datenum');
actual_var   = Y_all(:, 1);   % full dep-var series

% Covid window as datetime (for grey shading on rolling fan)
covid_start_dt = datetime(cfg.covidStart, 'ConvertFrom','datenum');
covid_end_dt   = datetime(cfg.covidEnd,   'ConvertFrom','datenum');

%% ── (a) Rolling fan charts  (x-axis = target date) ──────────────────────
for ih = 1:numel(cfg.hPlot)
    h = cfg.hPlot(ih);
    Q = squeeze(pred_q(:, qt_idx, h));   % nOrigins × 7

    tgt_dates = quarters_est + calquarters(h - 1);

    valid  = ~all(isnan(Q), 2);
    Q_v    = Q(valid, :);
    tgt_v  = tgt_dates(valid);

    oos_mask = actualDT >= tgt_dates(1);

    fig = figure('Units','normalized','Position',[0.2 0.15 0.6 0.7],'Color','w');
    ax  = gca; hold(ax,'on');
    plotFanBands(ax, tgt_v, Q_v);
    plot(ax, tgt_v, Q_v(:,4), '--', 'Color',[0 0 0.7], 'LineWidth',1.2, ...
         'DisplayName','50^{th}');
    plot(ax, actualDT(oos_mask), actual_var(oos_mask), 'k', 'LineWidth',1.25, ...
         'DisplayName','Outturn');
    styleAxis(ax, tgt_dates, 2);

    % Grey Covid rectangle (pushed behind data)
    yl = ylim(ax);
    covid_rect = fill(ax, ...
        [covid_start_dt, covid_end_dt, covid_end_dt, covid_start_dt], ...
        [yl(1), yl(1), yl(2), yl(2)], ...
        [0.75 0.75 0.75], 'EdgeColor','none', 'FaceAlpha',0.4, ...
        'DisplayName','Covid exclusion window');
    uistack(covid_rect, 'bottom');
    ylim(ax, yl);

    legend(ax,'show','Location','northoutside','Orientation','horizontal'); legend boxoff;
    set(ax,'FontSize',14);
    title(ax, sprintf('GDP (YoY) — BVAR rolling fan  |  h = %d quarters ahead', h-1));
    saveFig(fig, figDir, sprintf('BVAR_gdp_rolling_h%02d%s.png', h, bv_sfx));
end

%% ── (b) Forward predictive density  (last origin) ────────────────────────
lastOrigDT = quarters_est(end);
n_fwd      = min(12, cfg.horizons - 1);
fcst_fwd   = lastOrigDT + calquarters(1:n_fwd);
Q_fwd      = squeeze(pred_q(nOrigins, qt_idx, 2:n_fwd+1))';   % n_fwd × 7

fig = figure('Units','normalized','Position',[0.18 0.12 0.64 0.72],'Color','w');
ax  = gca; hold(ax,'on');
plot(ax, actualDT, actual_var, 'k','LineWidth',1.25,'DisplayName','Outturn (GDP YoY)');
xline(ax, lastOrigDT, 'k--','LineWidth',0.9,'DisplayName','Last origin');
plotFanBands(ax, fcst_fwd, Q_fwd);
plot(ax, fcst_fwd, Q_fwd(:,4), '--','Color',[0 0 0.7],'LineWidth',1.2, ...
     'DisplayName','Median (50^{th})');
yline(ax, 0,'k-','LineWidth',0.75,'HandleVisibility','off');
xlim(ax, [datetime(2015,1,1), fcst_fwd(end)+calquarters(1)]);
styleAxis(ax, fcst_fwd, 2);
legend(ax,'show','Location','northoutside','Orientation','horizontal'); legend boxoff;
set(ax,'FontSize',13);
title(ax, sprintf('GDP (YoY) — BVAR forward fan  |  1–%d quarters ahead', n_fwd));
saveFig(fig, figDir, ['BVAR_gdp_forward_fan' bv_sfx '.png']);

%% ── (c) Median predictive heatmap ───────────────────────────────────────
fig = figure('Visible','off','Position',[100 100 1000 300]);
ax  = axes(fig);
imagesc(ax, dateNumeric_est, 1:cfg.horizons, squeeze(pred_q(:, qt_idx(4), :))');
colorbar(ax); colormap(ax,'parula');
datetick(ax, 'x', 'yyyy', 'keepticks');
title(ax, 'BVAR GDP — Median (p50) by origin & horizon');
xlabel(ax, 'Forecast origin'); ylabel(ax, 'Horizon h (quarters)');
saveFig(fig, figDir, ['BVAR_gdp_median_heatmap' bv_sfx '.png']);

fprintf('\nAll done. Results in: %s\n', outDir);

%% ════════════════════════════════════════════════════════════════════════
%%  LOCAL HELPER
%% ════════════════════════════════════════════════════════════════════════

function plotFanBands(ax, dates, Q)
%PLOTFANBANDS  Draw shaded quantile fan bands.
%   dates : 1×T or T×1 datetime vector
%   Q     : T×7 matrix  [Q05 Q10 Q25 Q50 Q75 Q90 Q95]
    d = dates(:)';
    bands = { [1,7], [0.85 0.9 1],  '5^{th}–95^{th}'; ...
              [2,6], [0.65 0.8 1],  '10^{th}–90^{th}'; ...
              [3,5], [0.4  0.6 1],  '25^{th}–75^{th}' };
    for b = 1:3
        lo = Q(:, bands{b,1}(1))';  hi = Q(:, bands{b,1}(2))';
        xpoly = [d, fliplr(d)];  ypoly = [lo, fliplr(hi)];
        if all(isnan(ypoly)), continue; end
        fill(ax, xpoly, ypoly, bands{b,2}, ...
             'EdgeColor','none','FaceAlpha',1,'DisplayName',bands{b,3});
    end
end

function styleAxis(ax, dates, step_yrs)
%STYLEAXIS  Zero line, grid, annual tick labels.
    yline(ax, 0,'k-','LineWidth',0.75,'HandleVisibility','off');
    grid(ax,'on');
    ticks = datetime(year(dates(1)),1,1):calyears(step_yrs):dates(end);
    ax.XTick = ticks;
    ax.XAxis.TickLabelFormat = 'yyyy';
end

function saveFig(fig, folder, filename, dpi)
%SAVEFIG  Save figure as PNG and close it.  Default dpi = 200.
    if nargin < 4, dpi = 200; end
    print(fig, fullfile(folder, filename), '-dpng', sprintf('-r%d',dpi));
    close(fig);
end

function mkdirs(dirs)
%MKDIRS  Create directories silently if they do not exist.
    for k = 1:numel(dirs)
        if ~exist(dirs{k}, 'dir')
            mkdir(dirs{k});
        end
    end
end
