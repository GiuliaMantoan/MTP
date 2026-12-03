%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%  GDP AT-RISK  —  Recursive OOS Quantile LP + Model/Spec Selection
%%  (Quarterly, Multi-Specification, Covid sample exclusion)
%
%  Authors : Aikman, Bidder, Lloyd, Mantoan, S. Maso, Mori, Tong
%  Updated : April 2026
%
%  PIPELINE
%    Runs for EACH data set in the 'datasets' table (section below):
%      first release  (g4rgdp_first + mgdp_fe)        → outputs saved with suffix _OOS
%      latest vintage (g4rgdp + mgdp_yoy)             → outputs saved with suffix _LV
%      real time      (Data/GaRDataRT_gdp.xlsx)       → outputs saved with suffix _RT
%
%    For each dep var:
%    1. Generate all variable-category combinations  (combo_specifications)
%    2. For each spec: load data, estimate QR (excluding Covid quarters), build pred. quantiles
%    3. Select best spec via Weighted Interval Score (WIS)
%    4. For selected spec only: fit distribution (skew-t / semi-param / TPN)
%    5. Save .mat outputs
%    6. Figures: rolling fan / forward fans / HD / López-Salido (1Q,1Y,2Y)
%    7. Export last-origin skew-t parameters for sharing
%
%  MODEL SELECTION   (cfg.model_selection)
%    2 = QR + Skew-t (Azzalini-Capitanio)      [fitted at last origin only]
%    3 = QR + Semi-parametric (Mitchell-Poon-Zhu)
%    4 = QR + Two-piece Normal
%
%  SPEC SELECTION    (cfg.use_best_spec)
%    1 = auto: pick spec with lowest average WIS across all horizons
%    0 = manual: use cfg.specplot
%
%  COVID TREATMENT
%    Quarters Q1 2020 – Q1 2022 are excluded from both Y_LP and X at every
%    recursive origin.  Origins whose conditioning date falls in this window
%    are also skipped (pred_q left as NaN).
%    Adjust cfg.covidStart / cfg.covidEnd to change the exclusion window.
%
%  NOTE: Set cfg.bst.nboot = 5000 for production runs.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

close all; clear; clc;

%% ── PATHS ────────────────────────────────────────────────────────────────
scriptDir = fileparts(mfilename('fullpath'));

dataFile = fullfile(scriptDir, 'GaRDataRaw_quarterly_BIS_march.xlsx');
outDir   = fullfile(scriptDir, 'Outputs');
figDir   = fullfile(outDir, 'econ_interpretation_charts');
fanDir   = fullfile(outDir, 'predictive_densities');
sktDir   = fullfile(outDir, 'sktparam');
wisDir   = fullfile(outDir, 'wis');

for d = {outDir, figDir, fanDir, sktDir, wisDir}
    if ~exist(d{1}, 'dir'), mkdir(d{1}); end
end
scriptDir = 'C:\Users\336770\Documents\Claude\Projects\MTP paper\MTP\Journal_version\';  % change the working directory here;

addpath(fullfile(scriptDir, 'intermediate_codes'));
addpath(fullfile(scriptDir, 'functions'));
addpath(fullfile(scriptDir, 'functions', 'azzalini'));
addpath(fullfile(scriptDir, 'functions', 'CRPS'));
addpath(fullfile(scriptDir, 'functions', 'Simon_qreg'));
addpath(fullfile(scriptDir, 'functions', 'two_piece_normal'));

%% ── CONFIGURATION ────────────────────────────────────────────────────────

% Sample
cfg.startT   = datenum(1980, 6, 30);
cfg.endT     = datenum(2025, 12, 31);
cfg.startEst = datenum(2004, 3, 31);    % first forecast origin

% Variable categories — list alternatives in each cell to search over specs.
% The ndgrid below generates every combination automatically.
cfg.var.current_act = {'mgdp_fe'};               % current economic activity (overwritten per data set in the loop below)
%                  'g4rgdp'                       % Current year-on-year GDP growth)
%                  'pmi_out_long'                 % PMI for UK Output
%                  'pmi_out_fut_long'             % PMI for UK future Output 

cfg.var.leverage    = {'global_credit_level'};    % leverage / credit-to-GDP growth
%                  'delta_3y_credit_to_gdp_all'   % 3-year change in the United Kingdom’s credit-to-GDP ratio

cfg.var.fci         = {'ciss_uk_scaled'};                % financial conditions
%                   'yield_curve_slope'           % 10-year minus 1-year zero-coupon nominal spot rates
%                   'market_vol_uk'               % Quarterly realized return volatility of the MSCI UK Index

cfg.var.macro_cond  = {'g4_import_deflator_fuel'}; % nominal / external indicator
%                   'g4infl'                      % year-on-year CPI inflatio
%                   'inflation_expectations'      % ean annual CPI inflation expectations for next calendar year

% Distribution model
%   2 = Skew-t  |  3 = Semi-parametric  |  4 = Two-piece Normal
cfg.model_selection = 2;
cfg.modellist       = {'ols', 'skewt', 'semi-param', 'two-piece-normal'};

% Spec selection
cfg.use_best_spec = 1;       % 1 = auto (lowest avg WIS);  0 = manual
cfg.specplot      = 1;       % used when use_best_spec = 0
cfg.horizons_wis  = [1 5 9]; % horizons for per-horizon WIS table

% Covid sample exclusion — both Y_LP and X rows in this window are dropped.
cfg.covidStart     = datenum(2020, 3, 31);   % Q1 2020 (first excluded quarter)
cfg.covidEnd       = datenum(2022, 3, 31);   % Q1 2022 (last  excluded quarter)
%
% Lag-contamination buffer: predictor variables are 1-quarter lags, and many
% are year-on-year (YoY) measures.  At origins just after covidEnd, the lagged
% predictor values still reference Covid-affected quarters (e.g. mgdp_yoy at
% Q2-2022 compares to Q2-2021 rebound → extreme positive).  Setting
% cfg.covidLagBuffer = 4 extends the exclusion mask by 4 additional quarters
% (one full year), covering the entire YoY base-effects window.
% Both training rows AND prediction origins inside this extended window are
% excluded, preventing extreme Covid-adjacent predictor values from biasing
% the upper tail of the forecast distribution.
cfg.covidLagBuffer = 4;                      % extra quarters beyond covidEnd

% Dependent-variable form
cfg.h_step_gdp = 0;  % 0 = year-on-year growth  |  1 = h-step annualised growth

% Model
cfg.horizons  = 14;            % h=1 current; h=2..13 → 1..12 quarters ahead
cfg.quantiles = 0.05:0.05:0.95;

% Bootstrap  *** SET nboot = 5000 FOR PRODUCTION RUNS ***
cfg.bst.nboot     = 5000;
cfg.bst.blocksize = 8;
cfg.bst.ci        = 68;

% Plotting
cfg.hPlot   = [2, 5, 9];                         % horizons for rolling fan + HD
cfg.qDecomp = [0.05, 0.25, 0.50, 0.75, 0.90];   % quantiles for HD charts
cfg.hor_ls  = [2, 5, 9];                          % López-Salido (1Q, 1Y, 2Y)

%% ── GLOBAL PLOT DEFAULTS ─────────────────────────────────────────────────
set(0, 'defaultAxesFontName',      'Times');
set(0, 'defaultAxesLineStyleOrder', '-|--|:');
set(0, 'defaultLineLineWidth',       1);
rng('default');

%% ════════════════════════════════════════════════════════════════════════
%%  DEPENDENT-VARIABLE LOOP
%%    datasets row 1 → suffix 'OOS' (first-release data)
%%    datasets row 2 → suffix 'LV'  (latest-vintage data)
%%    datasets row 3 → suffix 'RT'  (real-time data, Data/GaRDataRT_gdp.xlsx)
%% ════════════════════════════════════════════════════════════════════════

% Data sets, estimated one after the other. One row each:
%   1: GDP growth sheet       (GaRDataRaw_quarterly_BIS_march.xlsx)
%   2: monthly GDP sheet      (same workbook)
%   3: output suffix
%   4: real-time file         ('' = none)
% FR and LV use the workbook sheets as they are. RT takes GDP and monthly GDP
% from the real-time file instead: one vintage per forecast origin (sheets
% g4rgdp_rt and mgdp_rt), read by functions/load_realtime_gdp.m. The workbook
% sheets in the RT row only set up the sample dates and the other predictors.
datasets = { ...
    'g4rgdp_first', 'mgdp_fe',  'OOS', '';                                              ... % first release (main results)
    'g4rgdp',       'mgdp_yoy', 'LV',  '';                                              ... % latest vintage
    'g4rgdp',       'mgdp_yoy', 'RT',  fullfile(scriptDir, 'Data', 'GaRDataRT_gdp.xlsx')};   % real time (origins 2004Q1-2025Q4)
run_idx = 3;%1:size(datasets, 1);   % data sets to run, e.g. run_idx = 3 for RT only

for dv_loop = run_idx

cfg.var.dep         = datasets(dv_loop, 1);
cfg.var.current_act = datasets(dv_loop, 2);   % monthly GDP from the same vintage
dep_sfx             = datasets{dv_loop, 3};
rtFile              = datasets{dv_loop, 4};
is_rt               = ~isempty(rtFile);

fprintf('\n════════════════════════════════════════════════════════════\n');
fprintf('  Dep var: %-14s  activity: %-10s  suffix: %s\n', cfg.var.dep{1}, cfg.var.current_act{1}, dep_sfx);
fprintf('════════════════════════════════════════════════════════════\n');

%% ── Quick data sanity check ──────────────────────────────────────────────
% Load the dep var directly to verify units before running the full pipeline.
% g4rgdp (revised) typically ranges from about -25% to +25% (quarterly YoY).
% If g4rgdp_first is in levels, index form, or different units, the range
% below will look wrong — fix the Excel sheet before proceeding.
try
    tmp_tbl = readtable(dataFile, 'Sheet', cfg.var.dep{1});
    tmp_uk  = tmp_tbl.UK;
    tmp_uk  = tmp_uk(tmp_uk < 1e8 & ~isnan(tmp_uk));   % strip 123456789 sentinels
    fprintf('  Data check — %s (UK column):\n', cfg.var.dep{1});
    fprintf('    N obs  = %d\n',   numel(tmp_uk));
    fprintf('    Min    = %.3f\n', min(tmp_uk));
    fprintf('    Max    = %.3f\n', max(tmp_uk));
    fprintf('    Mean   = %.3f\n', mean(tmp_uk));
    if max(abs(tmp_uk)) > 50
        warning('*** %s values exceed ±50 — check units (should be YoY %% pts). ***', ...
                cfg.var.dep{1});
    end
    if max(abs(tmp_uk)) < 5 && numel(tmp_uk) > 10
        warning('*** %s values all within ±5 — may be decimal fractions not pct pts. ***', ...
                cfg.var.dep{1});
    end
    clear tmp_tbl tmp_uk
catch ME
    warning('Could not pre-load %s for sanity check: %s', cfg.var.dep{1}, ME.message);
end

%% ════════════════════════════════════════════════════════════════════════
%%  1.  GENERATE SPEC COMBINATIONS
%% ════════════════════════════════════════════════════════════════════════

[i0,i1,i2,i3,i4] = ndgrid( ...
    1:numel(cfg.var.dep),         1:numel(cfg.var.current_act), ...
    1:numel(cfg.var.leverage),    1:numel(cfg.var.fci),         ...
    1:numel(cfg.var.macro_cond));

vars = { cfg.var.dep(i0(:)),         cfg.var.current_act(i1(:)), ...
         cfg.var.leverage(i2(:)),    cfg.var.fci(i3(:)),         ...
         cfg.var.macro_cond(i4(:)) };
for k = 1:numel(vars)
    if size(vars{k}, 2) > 1, vars{k} = vars{k}.'; end
end

combo_specifications = [vars{:}];           % nSpec × (1 dep + 5 predictors)
nSpec = size(combo_specifications, 1);
nPred = size(combo_specifications, 2) - 1;  % predictors (excl. dep var)

% V: const + predictors  (no Covid dummy column)
V = nPred + 1;

spec_names = arrayfun(@(s) strjoin(combo_specifications(s,:), ' | '), ...
             (1:nSpec)', 'uni', false);
fprintf('Total specifications: %d\n', nSpec);

%% ════════════════════════════════════════════════════════════════════════
%%  2.  PRE-ALLOCATE ARRAYS
%% ════════════════════════════════════════════════════════════════════════

Qn   = numel(cfg.quantiles);
dv1  = datevec(cfg.startEst); dv2 = datevec(cfg.endT);
nOrigins = (dv2(1)-dv1(1))*4 + ceil(dv2(2)/3) - ceil(dv1(2)/3) + 1;

pred_q      = NaN(nOrigins, Qn, cfg.horizons, nSpec);
coeffqr     = NaN(V, Qn, cfg.horizons, nOrigins, nSpec);
bootstrapqr = NaN(V, Qn, cfg.horizons, cfg.bst.nboot, nSpec);
avg_wis     = NaN(nSpec, 1);

% Shared across specs (set once during first iteration)
idx_est          = [];
last_origin      = [];
covid_mask_full  = [];   % logical mask: true for quarters in exclusion window
dateNumeric_full = [];
actualvar        = [];

%% ════════════════════════════════════════════════════════════════════════
%%  3.  SPEC LOOP  —  QR ESTIMATION + WIS
%% ════════════════════════════════════════════════════════════════════════

% Cache transformed global-credit series. It is computed the first time
% global_credit_level appears in a spec  and reused thereafter.
global_credit_filt_cache = [];

tic;
for spec = 1:nSpec

    fprintf('\n── Spec %d/%d: %s\n', spec, nSpec, spec_names{spec});

    %% ── Load data ────────────────────────────────────────────────────────
    varnames     = combo_specifications(spec,:);
    lagctryvar   = ones(1, numel(varnames));
    lagglobalvar = [];
    lags         = lagctryvar;
    startT       = cfg.startT;      endT         = cfg.endT;
    ctrynames    = {'UK'};          onlyuk       = 1;
    fullFileName = dataFile;        covid        = 0;   % no Covid sheet loaded
    dummyvarname = {'covid'};       quantilelevels = cfg.quantiles;
    horizons     = cfg.horizons;    bstOptions   = cfg.bst;

    dataloading_quarterly;

    %% ── First-iteration setup (spec-independent quantities) ─────────────
    if spec == 1
        idx_est          = find(dateNumeric == cfg.startEst, 1);
        last_origin      = numel(dateNumeric);
        dateNumeric_full = dateNumeric;

        % Primary mask: skip prediction ORIGINS inside the core Covid window.
        covid_mask_full  = dateNumeric(:) >= cfg.covidStart & ...
                           dateNumeric(:) <= cfg.covidEnd;

        % Extended mask: also exclude training rows whose lagged predictor
        % values reference Covid-affected dates.  For 1-quarter lags and
        % YoY predictors (4-quarter look-back), a buffer of cfg.covidLagBuffer
        % quarters beyond covidEnd covers the full base-effects window.
        covidEnd_ext = datenum(datetime(cfg.covidEnd, 'ConvertFrom', 'datenum') ...
                               + calquarters(cfg.covidLagBuffer));
        covid_excl_mask = dateNumeric(:) >= cfg.covidStart & ...
                          dateNumeric(:) <= covidEnd_ext;

        assert(~isempty(idx_est), 'cfg.startEst not found in data.');

        % actualvar(t,h) = dep-var value at h-step-ahead target of origin t
        act_long = countryData.UK.(cfg.var.dep{1});
        act_filt = act_long(idx_est:end);
        n_act    = numel(act_filt);
        interm   = NaN(n_act, n_act);
        for ii = 1:n_act
            interm(1:(n_act-ii+1), ii) = act_filt(ii:end);
        end
        actualvar = interm(1:cfg.horizons, :)';   % nOrigins × horizons
    end

    %% ── Extract predictors ───────────────────────────────────────────────
    vlag    = strcat('l1', varnames);
    depvar  = countryData.UK.(vlag{1});
    explvar = table2array(countryData.UK(:, vlag(2:end)));

    %% ── Global credit transformation ────────────────────────────────────────
    % Apply this block only if the CURRENT specification contains global_credit_level

    cred_col = find(strcmp(vlag(2:end), 'l1global_credit_level'), 1);

    if ~isempty(cred_col)

        % Compute the transformation only the first time we encounter
        % global_credit_level.
        if isempty(global_credit_filt_cache)
    
            cred = explvar(:, cred_col);
    
            fprintf('  Computing global-credit transformation...\n');
        
            % Global-credit counterfactual AR specification
            cfg.creditARlags       = [4 8 12];
            cfg.creditLagCriterion = 'AIC';    % 'AIC' or 'BIC'
                        
            % Regime split on the Covid start date.
            postCov = dateNumeric(:) >= cfg.covidStart;
            lastPre = find(~postCov, 1, 'last');
            assert(~isempty(lastPre), 'No pre-Covid observations found.');
            
            % ── STEP 1A: select AR lag length using pre-Covid data ────────────────
            candidateLags = cfg.creditARlags;
            maxLag        = max(candidateLags);

            IC = NaN(numel(candidateLags),1);

            % Use the SAME dependent-variable observations for all candidate models. 
            % This makes AIC/BIC directly comparable across lag lengths.
            commonRows = (maxLag+1:lastPre)';

            for j = 1:numel(candidateLags)
            
                p = candidateLags(j);
            
                Xp = ones(numel(commonRows), 1+p);
            
                for k = 1:p
                    Xp(:,1+k) = cred(commonRows-k);
                end
            
                yp = cred(commonRows);
            
                % Remove any rows containing missing values
                ok = all(~isnan(Xp),2) & ~isnan(yp);
                Xp = Xp(ok,:);
                yp = yp(ok);
            
                % Estimate AR(p)
                bp    = Xp \ yp;
                resid = yp - Xp*bp;
            
                n = numel(yp);
                K = size(Xp,2);          % intercept + p AR coefficients
                SSE = sum(resid.^2);
            
                switch upper(cfg.creditLagCriterion)
            
                    case 'AIC'
                        IC(j) = n*log(SSE/n) + 2*K;
            
                    case 'BIC'
                        IC(j) = n*log(SSE/n) + K*log(n);
            
                    otherwise
                        error('cfg.creditLagCriterion must be either AIC or BIC.');
            
                end
            end

            % Select lag with lowest information criterion
            [~, bestIdx] = min(IC);
            nLag = candidateLags(bestIdx);

            fprintf('  Global-credit AR lag selected by %s: %d quarters\n', cfg.creditLagCriterion, nLag);

            % ── STEP 1B: estimate selected AR model on pre-Covid data ─────────────
            Xar = ones(numel(cred), 1+nLag);
            
            for k = 1:nLag
                Xar(k+1:end,1+k) = cred(1:end-k);
            end
            
            fitRows = (nLag+1:lastPre)';
            fitRows = fitRows(all(~isnan(Xar(fitRows,:)),2) & ~isnan(cred(fitRows)));
            
            bAR = Xar(fitRows,:) \ cred(fitRows);

            cred_cf = cred;

            for t = lastPre+1 : numel(cred)
                lags = cred_cf(t-1:-1:t-nLag);
                cred_cf(t) = bAR(1) + bAR(2:end)' * lags;
            end
            
            % ── STEP 2: 3-year change — actual & counterfactual ─
            horizon = 12;                            % 3 years × 4 quarters
            cred_g3y    = NaN(numel(cred), 1);       % actual
            cred_cf_g3y = NaN(numel(cred_cf), 1);    % counterfactual
            cred_g3y(horizon+1:end)    = cred(horizon+1:end)    - cred(1:end-horizon);
            cred_cf_g3y(horizon+1:end) = cred_cf(horizon+1:end) - cred_cf(1:end-horizon);
            
            % ── STEP 3: regress 3y growth on (growth negative AND pre-Covid) dummy ─
            negPreG = double((cred_cf_g3y < 0) & ~postCov);
            ook  = ~isnan(cred_cf_g3y);
            Xreg = [ones(sum(ook),1), negPreG(ook)];
            bhat = Xreg \ cred_cf_g3y(ook);           % bhat(1)=intercept, bhat(2)=betahat (dummy)
            
            % ── STEP 4: filtered growth = 3y growth − betahat*dummy ─────────────
            cred_cf_g3y_filt = cred_cf_g3y - bhat(2) * negPreG;
            
            % ── STEP 5: chart ───────────────────────────────────────────────────
            %figure;
            %plot(dateNumeric, cred_g3y,         '-b', ...
            %     dateNumeric, cred_cf_g3y,      '-r', ...
            %     dateNumeric, cred_cf_g3y_filt, '-k', 'LineWidth', 1.2);
            %datetick('x','yyyy');
            %legend('actual 3y growth', ...
            %       'counterfactual 3y growth', ...
            %       'filtered (growth − \beta\cdotdummy)', ...
            %       'Location','best');
            %title('Global credit: 3y growth — actual, counterfactual, filtered');
            %grid on;
            
            % ── Seed the first xxx (NaN) values of the filtered 3y growth ─────────
            % A note: this need to be automated (important if u change
            % horizon = 12 this will also need to be changed)
            seed = [1.634735264; 1.751523917; 1.501247401; 1.921876285; ...
                   2.888871897; 3.480097204; 4.006020539; 3.321334864; ...
                   1.724143428; 1.467491082; 2.283385429; 2.590708225]; 

            % Number of missing observations at the beginning of the series
            firstValid = find(~isnan(cred_cf_g3y_filt), 1, 'first');
            nSeed = firstValid - 1;
            
            % Check that enough manually-computed values are available
            assert(nSeed <= numel(seed), ...
                'Not enough seed values: %d required but only %d supplied.', ...
                nSeed, numel(seed));
            
            % Fill only the required initial observations
            cred_cf_g3y_filt(1:nSeed) = seed(1:nSeed);  

            % Store final transformed series for all subsequent specifications.
            global_credit_filt_cache = cred_cf_g3y_filt;
        
        else
    
            fprintf('  Reusing cached global-credit transformation...\n');
    
        end

        % Put transformed credit variable into the current specification.
        explvar(:, cred_col) = global_credit_filt_cache;

    end

    %% ── Real-time vintages (RT data set only) ───────────────────────────
    %  rt_dep / rt_act: one column per RT origin, aligned to dateNumeric rows;
    %  values as published at that origin (NaN where not yet published).
    if is_rt
        assert(strcmp(vlag{2}, ['l1' cfg.var.current_act{1}]), ...
            'RT data set: explvar column 1 must be the monthly GDP regressor.');
        rt = load_realtime_gdp(rtFile);   % GaRDataRT_gdp.xlsx
        [tf_rt, loc_rt] = ismember(dateNumeric(:), rt.ref_dn(:));
        rt_dep = NaN(numel(dateNumeric), numel(rt.origin_dn));
        rt_act = rt_dep;
        rt_dep(tf_rt, :) = rt.g4rgdp_rt(loc_rt(tf_rt), :);
        rt_act(tf_rt, :) = rt.mgdp_rt(loc_rt(tf_rt), :);
    end

    %% ── Recursive QR loop ───────────────────────────────────────────────
    %
    %  Covid exclusion: quarters in [covidStart, covidEnd] are dropped from
    %  both X (regressors) and Y_LP (LP targets) at every origin.
    %  Origins whose own date falls in the exclusion window are skipped.

    for endtime = idx_est : last_origin

        t = endtime - idx_est + 1;

        % Skip PREDICTION at origins in the core Covid window
        % (covid_mask_full = Q1-2020 to Q1-2022)
        if covid_mask_full(endtime)
            continue
        end

        % Skip PREDICTION at origins in the lag-buffer window too
        % (covid_excl_mask = Q1-2020 to Q1-2022+buffer)
        % This prevents extreme Covid-adjacent predictor values from
        % entering either the training data or the prediction step.
        if covid_excl_mask(endtime)
            continue
        end

        % Data used at this origin. RT: replace GDP and monthly GDP with the
        % vintage published at this origin (both enter lagged one quarter,
        % as l1 in depvar / explvar); origins without a vintage are skipped.
        dv_o = depvar;  ex_o = explvar;
        if is_rt
            j_rt = find(abs(rt.origin_dn - dateNumeric(endtime)) < 0.5, 1);
            if isempty(j_rt), continue; end
            dv_o       = [NaN; rt_dep(1:end-1, j_rt)];
            ex_o(:, 1) = [NaN; rt_act(1:end-1, j_rt)];
        end

        % Training rows: exclude all dates in the extended Covid window
        % (handles both direct Covid observations and lag-contaminated rows)
        keep_x = find(~covid_excl_mask(1:endtime));
        X_filt = ex_o(keep_x, :);
        T_filt = size(X_filt, 1);

        % Build LP targets on filtered rows.
        % Y_LP targets are also filtered with covid_excl_mask so that
        % lag-contaminated dependent-variable values (e.g. l1g4rgdp at
        % t references g4rgdp at t-1 which may be Covid-affected) are
        % excluded together with the extended window.
        Y_LP = NaN(T_filt, 1, cfg.horizons);
        if cfg.h_step_gdp == 0   % year-on-year growth
            for h = 1:cfg.horizons
                tgt = keep_x + h;
                ok  = tgt <= endtime;
                ok(ok) = ok(ok) & ~covid_excl_mask(tgt(ok));
                Y_LP(ok, 1, h) = dv_o(tgt(ok));
            end
        else                     % h-step annualised growth
            for h = 1:cfg.horizons
                tgt = keep_x + h;
                ok  = tgt <= endtime;
                ok(ok) = ok(ok) & ~covid_excl_mask(tgt(ok));
                Y_LP(ok, 1, h) = 100 * ...
                    (log(dv_o(tgt(ok))) - log(dv_o(keep_x(ok)))) * (4/h);
            end
        end

        Xmat        = [ones(T_filt, 1), X_filt];
        doBootstrap = (endtime == last_origin);

        [bQR, bQRbst] = qfe_qr_local_projection_SL_final( ...
            Y_LP, Xmat, cfg.quantiles, (1:cfg.horizons)', ...
            doBootstrap, cfg.bst, 0, 0);

        nCoeff = size(bQR, 1);
        coeffqr(1:nCoeff, :, :, t, spec) = bQR;
        if doBootstrap, bootstrapqr(1:nCoeff,:,:,:,spec) = bQRbst; end

        % Predicted quantiles at origin endtime
        x_now    = [1, ex_o(endtime, :)];      % 1 × V
        x_padded = zeros(1, V);
        x_padded(1:nCoeff) = x_now(1:nCoeff);

        for h = 1:cfg.horizons
            pred_q(t, :, h, spec) = x_padded(1:nCoeff) * bQR(:,:,h);
        end
    end

    pred_q(:,:,:,spec) = sort(pred_q(:,:,:,spec), 2);   % enforce monotonicity

    %% ── WIS (vectorised over quantiles) ─────────────────────────────────
    ql3   = reshape(cfg.quantiles, 1, Qn, 1);
    av3   = repmat(reshape(actualvar, nOrigins, 1, cfg.horizons), [1, Qn, 1]);
    u3    = av3 - squeeze(pred_q(:,:,:,spec));
    check = max(ql3 .* u3, (ql3-1) .* u3);
    avg_wis(spec) = mean(check(~isnan(av3(:))), 'omitnan');
    fprintf('  WIS = %.4f\n', avg_wis(spec));

end

fprintf('\nEstimation wall-clock: %.1f s\n', toc);

%% ════════════════════════════════════════════════════════════════════════
%%  4.  SPEC SELECTION
%% ════════════════════════════════════════════════════════════════════════

[~, idx_min] = min(avg_wis);
fprintf('\nBest spec (avg WIS = %.4f): %s\n', avg_wis(idx_min), spec_names{idx_min});

% Per-horizon WIS table
wis_by_hor = NaN(nSpec, cfg.horizons);
for s = 1:nSpec
    for h = 1:cfg.horizons
        pq_h = squeeze(pred_q(:,:,h,s));
        av_h = actualvar(:,h);
        mask = ~isnan(av_h);
        if any(mask)
            u_h = repmat(av_h(mask), [1,Qn]) - pq_h(mask,:);
            ql_ = repmat(cfg.quantiles, [sum(mask),1]);
            wis_by_hor(s,h) = mean(max(ql_.*u_h, (ql_-1).*u_h), 'all');
        end
    end
end
[~, idx_min_hor] = min(wis_by_hor(:, cfg.horizons_wis), [], 1);

% Save WIS tables to Excel
xlsWIS = fullfile(wisDir, sprintf('wis_%s_gdp_%s.xlsx', cfg.modellist{cfg.model_selection}, dep_sfx));
writetable(table(spec_names, avg_wis, 'VariableNames',{'Specification','AvgWIS'}), ...
    xlsWIS, 'Sheet','avg_wis', 'WriteMode','overwrite');
writetable(table(cfg.horizons_wis(:), spec_names(idx_min_hor(:)), ...
    'VariableNames',{'Horizon','BestSpec'}), ...
    xlsWIS, 'Sheet','best_by_horizon', 'WriteMode','append');

% Determine which spec to use for all downstream analysis
if cfg.use_best_spec
    spec_to_use = idx_min;
else
    spec_to_use = cfg.specplot;
end
fprintf('Using spec %d: %s\n', spec_to_use, spec_names{spec_to_use});

%% ── Reduce arrays to spec_to_use ────────────────────────────────────────
pred_q      = squeeze(pred_q(:,:,:,spec_to_use));         % nO × Qn × H
coeffqr     = squeeze(coeffqr(:,:,:,:,spec_to_use));      % V  × Qn × H × nO
bootstrapqr = squeeze(bootstrapqr(:,:,:,:,spec_to_use));  % V  × Qn × H × nboot

%% ── Re-load data for spec_to_use ────────────────────────────────────────
varnames     = combo_specifications(spec_to_use,:);
lagctryvar   = ones(1, numel(varnames));
lagglobalvar = [];   lags = lagctryvar;
startT       = cfg.startT;      endT         = cfg.endT;
ctrynames    = {'UK'};          onlyuk       = 1;
fullFileName = dataFile;        covid        = 0;
dummyvarname = {'covid'};       quantilelevels = cfg.quantiles;
horizons     = cfg.horizons;    bstOptions   = cfg.bst;
dataloading_quarterly;

vlag       = strcat('l1', varnames);
depvar     = countryData.UK.(vlag{1});
% explvar    = table2array(countryData.UK(:, vlag(2:end)));
actual_var = countryData.UK.(cfg.var.dep{1});

StartEstDT      = datetime(cfg.startEst,                 'ConvertFrom','datenum');
lastOriDT       = datetime(dateNumeric_full(last_origin), 'ConvertFrom','datenum');
quarters_origin = StartEstDT : calquarters(1) : lastOriDT;  % 1 × nOrigins

Xorig   = explvar(idx_est:last_origin, :);
Xfull   = [ones(nOrigins,1), Xorig];          % nOrigins × V
vLabels = [{'Constant'}, ...
    cellfun(@(s) strrep(s,'_',' '), combo_specifications(spec_to_use,2:end), 'uni',0)];

save(fullfile(outDir, sprintf('explanatoryvar_gdp_%s.mat', dep_sfx)), 'explvar');

%% ════════════════════════════════════════════════════════════════════════
%%  5.  DISTRIBUTION FITTING
%% ════════════════════════════════════════════════════════════════════════

t_last = nOrigins;

switch cfg.model_selection

    case 2  %────────────────── Skew-t (last origin only, for speed) ──────
        PQ = reshape(pred_q(t_last,:,:), 1, 1, Qn, cfg.horizons, 1);
        [aa, ~, ~, ~, bb] = fit_skewt_to_quantiles_all( ...
            PQ, cfg.quantiles, [0.05 0.25 0.5 0.75 0.95], 1, 1:cfg.horizons);
        param_skt = squeeze(aa);               % 4 × H  [lc; sc; sh; df]
        fcstmean  = squeeze(bb(:,1,:,:))';     % H × 1
        fcststdev = sqrt(squeeze(bb(:,2,:,:))');
        fcstskew  = squeeze(bb(:,3,:,:))';

        % what if we do not want only last origin?
        %{
        case 2  %────────────────── Skew-t  ──────

        nTt = size(pred_q, 1);   % number of forecast origins

        param_skt = nan(4, cfg.horizons, nTt);
        fcstmean  = nan(nTt, cfg.horizons);
        fcststdev = nan(nTt, cfg.horizons);
        fcstskew  = nan(nTt, cfg.horizons);
        
        for t = 78:nTt

            disp("ciao")

            PQ = reshape(pred_q(t,:,:), 1, 1, Qn, cfg.horizons, 1);
            [aa, ~, ~, ~, bb] = fit_skewt_to_quantiles_all( ...
            PQ, cfg.quantiles, [0.05 0.25 0.5 0.75 0.95], 1, 1:cfg.horizons);
        
            param_skt(:,:,t) = squeeze(aa);              % 4 × H for this origin
            fcstmean(t,:)    = squeeze(bb(:,1,:,:))';
            fcststdev(t,:)   = sqrt(squeeze(bb(:,2,:,:))');
            fcstskew(t,:)    = squeeze(bb(:,3,:,:))';
        end
        %}


    case 3  %────────────────── Semi-parametric ───────────────────────────

        semi_param_distr = NaN(nOrigins, 20000, cfg.horizons);
        empirical_cdf    = NaN(20001, 2, nOrigins, cfg.horizons);
        fcstmean  = NaN(nOrigins, cfg.horizons);
        fcststdev = NaN(nOrigins, cfg.horizons);
        fcstskew  = NaN(nOrigins, cfg.horizons);

        for h = 1:cfg.horizons
            semi_param_distr(:,:,h) = QR_sm(pred_q(:,:,h), cfg.quantiles);
            fcstmean(:,h)  = mean(semi_param_distr(:,:,h), 2);
            fcststdev(:,h) = std( semi_param_distr(:,:,h), 0, 2);
            fcstskew(:,h)  = skewness(semi_param_distr(:,:,h), 0, 2);
            for t = 1:nOrigins
                draws = semi_param_distr(t,:,h);
                draws = draws(~isnan(draws));   % strip NaNs (Covid-excluded origins)
                if isempty(draws), continue; end
                [f,x] = ecdf(draws);
                blk = nan(20001,2);  blk(1:numel(x),:) = [x, f];
                empirical_cdf(:,:,t,h) = blk;
            end
        end

        crps_results = NaN(nOrigins, cfg.horizons);
        for h = 1:cfg.horizons
            for t = 1:nOrigins
                draws = semi_param_distr(t,:,h);
                draws = draws(~isnan(draws));          % strip NaNs (Covid-excluded origins)
                act_th = actualvar(t,h);
                if isempty(draws) || isnan(act_th), continue; end
                crps_results(t,h) = crps(draws, act_th, 2);
            end
        end
        fprintf('Avg CRPS (spec_to_use): %.4f\n', mean(crps_results(:),'omitnan'));

    case 4  %────────────────── Two-piece Normal ──────────────────────────
        param_tpn = NaN(nOrigins, 3, cfg.horizons);
        fcstmean  = NaN(nOrigins, cfg.horizons);
        fcststdev = NaN(nOrigins, cfg.horizons);
        fcstskew  = NaN(nOrigins, cfg.horizons);

        for t = 1:nOrigins
            fprintf('TPN fit: origin %d/%d\n', t, nOrigins);
            for h = 1:cfg.horizons
                param_tpn(t,:,h) = fit_tpn_to_quantiles_SM(pred_q(t,:,h), cfg.quantiles);
                fcstmean(t,h)    = two_part_normal_mean(    param_tpn(t,:,h));
                fcststdev(t,h)   = sqrt(two_part_normal_variance(param_tpn(t,:,h)));
                fcstskew(t,h)    = two_part_normal_skewness(param_tpn(t,:,h));
            end
        end

end

%% ════════════════════════════════════════════════════════════════════════
%%  6.  SAVE CORE OUTPUTS
%% ════════════════════════════════════════════════════════════════════════

save(fullfile(outDir, sprintf('actual_gdp_yoy_%s.mat',          dep_sfx)), ...
    'actual_var','dateNumeric_full','idx_est','last_origin','startT','endT');
save(fullfile(outDir, sprintf('qreg_results_gdp_%s.mat',        dep_sfx)), 'coeffqr');
save(fullfile(outDir, sprintf('predicted_quantiles_gdp_%s.mat', dep_sfx)), 'pred_q');
save(fullfile(outDir, sprintf('bootstrap_results_gdp_%s.mat',   dep_sfx)), 'bootstrapqr');

switch cfg.model_selection
    case 2
        save(fullfile(sktDir, sprintf('sktparam_gdp_%s.mat', dep_sfx)), 'param_skt');
    case 3
        save(fullfile(outDir,'semi_param', sprintf('moments_gdp_%s.mat', dep_sfx)), ...
            'fcstmean','fcststdev','fcstskew');
        save(fullfile(outDir,'crps', sprintf('crps_results_gdp_%s.mat', dep_sfx)), 'crps_results');
    case 4
        save(fullfile(outDir,'two_piece_normal', sprintf('tpn_params_gdp_%s.mat', dep_sfx)), 'param_tpn');
end

% Export moments to Excel
% fcstmean/fcststdev/fcstskew have different shapes depending on model:
%   case 2 (skew-t)   : H×1  (last origin only — one value per horizon)
%   case 3,4 (others) : nOrigins×H (take last-origin row)
% Normalise to 1×H before building the table.
xlsFile  = fullfile(outDir, sprintf('%s_best_spec_gdp_%s.xlsx', ...
    cfg.modellist{cfg.model_selection}, dep_sfx));
colNames = cellstr(strcat('h_', string(0:cfg.horizons-1)));

if isvector(fcstmean) && numel(fcstmean) == cfg.horizons
    % case 2: H×1 → row vector
    mom_xls = {fcstmean(:)', fcststdev(:)', fcstskew(:)'};
else
    % cases 3,4: nOrigins×H → last-origin row
    mom_xls = {fcstmean(t_last,:), fcststdev(t_last,:), fcstskew(t_last,:)};
end

momentVars = {'fcstmean','fcststdev','fcstskew'};
for i = 1:3
    tbl = [table(quarters_origin(t_last), 'VariableNames',{'Dates'}), ...
           array2table(mom_xls{i}, 'VariableNames', colNames)];
    writetable(tbl, xlsFile, 'Sheet', momentVars{i});
end

% Full actual series as datetime (used in sections 7 and 8)
actualDT = datetime(dateNumeric_full, 'ConvertFrom','datenum');

%{ 

% Export moments to Excel
% fcstmean/fcststdev/fcstskew are now nOrigins × H for every model.
assert(exist('fcstmean','var') && isequal(size(fcstmean), size(fcststdev)) && isequal(size(fcstmean), size(fcstskew)), ...
    'fcstmean/fcststdev/fcstskew not defined or mismatched for model_selection=%d', cfg.model_selection);

xlsFile  = fullfile(outDir, sprintf('%s_best_spec_gdp_%s_extended.xlsx', ...
    cfg.modellist{cfg.model_selection}, dep_sfx));
colNames = cellstr(strcat('h_', string(0:cfg.horizons-1)));

nTt        = size(fcstmean, 1);
dates_xls = quarters_origin(1:nTt);   % use (end-nT+1:end) instead if quarters_origin
                                      % is the full sample rather than one entry per origin

mom_xls    = {fcstmean, fcststdev, fcstskew};
momentVars = {'fcstmean','fcststdev','fcstskew'};

if isfile(xlsFile), delete(xlsFile); end   % avoid stale columns/sheets from earlier runs

for i = 1:3
    tbl = [table(dates_xls(:), 'VariableNames',{'Dates'}), ...
           array2table(mom_xls{i}, 'VariableNames', colNames)];
    writetable(tbl, xlsFile, 'Sheet', momentVars{i});
end

% Full actual series as datetime (used in sections 7 and 8)
actualDT = datetime(dateNumeric_full, 'ConvertFrom','datenum');

%}

%% ── Outturns for plots: first estimate and latest ──────────────────────
% Both GDP outturns are plotted, whichever series is the dependent variable.
% Each sheet is read directly and aligned to actualDT on its quarter label.
out_sheets = {'g4rgdp_first',             'g4rgdp'};
out_names  = {'Outturn (first estimate)', 'Outturn (latest)'};
out_colors = {[0 0 0],                    [0.85 0.33 0.10]};
outturn    = cell(1, numel(out_sheets));
for io = 1:numel(out_sheets)
    T_out  = readtable(dataFile, 'Sheet', out_sheets{io});
    q_lab  = string(T_out{:,1});
    v_out  = T_out.UK;
    v_out(v_out >= 1e8) = NaN;                                   % 123456789 sentinels
    yr_out = str2double(extractBefore(q_lab, 'q'));
    qn_out = str2double(extractAfter(q_lab, 'q'));
    dt_out = dateshift(datetime(yr_out, 3*qn_out, 1), 'end', 'month');   % quarter-end
    [tf, loc] = ismember(actualDT, dt_out);
    outturn{io}     = NaN(size(actualDT));
    outturn{io}(tf) = v_out(loc(tf));
end
clear T_out q_lab v_out yr_out qn_out dt_out tf loc

%% ════════════════════════════════════════════════════════════════════════
%%  7.  ROLLING FAN CHARTS  (one per horizon; x-axis = TARGET date)
%% ════════════════════════════════════════════════════════════════════════

qt_idx = arrayfun(@(q) find(abs(cfg.quantiles-q)<1e-8,1), ...
                  [0.05 0.10 0.25 0.50 0.75 0.90 0.95]);

covid_start_dt = datetime(cfg.covidStart, 'ConvertFrom','datenum');
covid_end_dt   = datetime(cfg.covidEnd,   'ConvertFrom','datenum');

% Extend Covid exclusion through the lag/base-effect buffer
covid_end_ext_dt = covid_end_dt + calquarters(cfg.covidLagBuffer);

for h_plot = cfg.hPlot

    tgt_dates = quarters_origin + calquarters(h_plot - 1);

    Q = squeeze(pred_q(:, qt_idx, h_plot));

    covid_plot_start = covid_start_dt   + calquarters(h_plot-1);
    covid_plot_end   = covid_end_ext_dt + calquarters(h_plot-1);

    valid  = ~all(isnan(Q), 2);
    %Q_v    = Q(valid, :);
    %tgt_v  = tgt_dates(valid);

    fig = figure('Units','normalized','Position',[0.2 0.15 0.6 0.7],'Color','w');
    ax  = gca; hold(ax,'on');

    % Identify the two valid forecast blocks
    pre_mask  = tgt_dates < covid_plot_start;
    post_mask = tgt_dates > covid_plot_end;

    % Pre-Covid fan bands: keep legend entries
    plotFanBands(ax, tgt_dates(pre_mask), Q(pre_mask,:));
    
    % Post-Covid fan bands: hide duplicate legend entries
    old_children = ax.Children;
    plotFanBands(ax, tgt_dates(post_mask), Q(post_mask,:));
    
    new_children = setdiff(ax.Children, old_children);
    set(new_children, 'HandleVisibility', 'off');

    % Median: NaNs naturally break the line over the excluded period
    plot(ax, tgt_dates, Q(:,4), '--', ...
         'Color',[0 0 0.7], 'LineWidth',1.2, ...
         'DisplayName','50^{th}');

    first_valid = find(valid,1,'first');
    last_valid  = find(valid,1,'last');
    
    oos_mask = actualDT >= tgt_dates(first_valid);

    for io = 1:numel(outturn)
        plot(ax, actualDT(oos_mask), outturn{io}(oos_mask), ...
             'Color', out_colors{io}, 'LineWidth',1.25, ...
             'DisplayName', out_names{io});
    end

    % Set xlim explicitly to the valid data range before computing ticks,
    % so tick labels are always in chronological order.
    xl_lo = tgt_dates(first_valid);
    xl_hi = max(tgt_dates(last_valid), ...
                actualDT(end) + calquarters(h_plot - 1));
    xlim(ax, [xl_lo, xl_hi]);

    % Generate ticks inside the visible range only (avoids out-of-order labels)
    tick_start = datetime(year(xl_lo), 1, 1);
    ticks = tick_start : calyears(2) : xl_hi;
    ticks = ticks(ticks >= xl_lo & ticks <= xl_hi);
    ax.XTick = ticks;
    ax.XAxis.TickLabelFormat = 'yyyy';
    yline(ax, 0, 'k-', 'LineWidth', 0.75, 'HandleVisibility', 'off');
    grid(ax, 'on');

    yl = [-10, 8];

    covid_rect = fill(ax, ...
        [covid_plot_start, covid_plot_end, ...
         covid_plot_end,   covid_plot_start], ...
        [yl(1), yl(1), yl(2), yl(2)], ...
        [0.75 0.75 0.75], ...
        'EdgeColor','none', ...
        'FaceAlpha',0.4, ...
        'DisplayName','Covid period');
    uistack(covid_rect,'bottom');    
    ylim(ax, yl);

    legend(ax,'show','Location','northoutside','Orientation','horizontal');
    legend boxoff;
    set(ax,'FontSize',12);
    saveFig(fig, fanDir, sprintf('gdp_fanchart_%s_h%d.png', dep_sfx, h_plot));
end

%% ════════════════════════════════════════════════════════════════════════
%%  8.  LAST-ORIGIN FORWARD FANS  (1-year and 3-year)
%% ════════════════════════════════════════════════════════════════════════
lastOrigDT = quarters_origin(t_last);

for n_fwd = [4, 12]

    fcst_fwd = [lastOrigDT lastOrigDT + calquarters(1:n_fwd)];
    Q_fwd    = [repmat(actual_var(end), size(qt_idx)); squeeze(pred_q(t_last, qt_idx, 2:n_fwd+1))'];

    fig = figure('Units','normalized','Position',[0.18 0.12 0.64 0.72],'Color','w');
    ax  = gca; hold(ax,'on');
    for io = 1:numel(outturn)
        plot(ax, actualDT, outturn{io}, 'Color', out_colors{io}, ...
             'LineWidth',1.25, 'DisplayName', out_names{io});
    end
    xline(ax, lastOrigDT, 'k--','LineWidth',0.9,'DisplayName','Last origin');
    plotFanBands(ax, fcst_fwd, Q_fwd);
    plot(ax, fcst_fwd, Q_fwd(:,4), '--','Color',[0 0 0.7],'LineWidth',1.2,'DisplayName','Median (50^{th})');
    yline(ax, 0,'k-','LineWidth',0.75,'HandleVisibility','off');
    xlim(ax, [datetime(2015,1,1), fcst_fwd(end)+calquarters(1)]);
    styleAxis(ax, fcst_fwd, 2);
    legend(ax,'show','Location','northoutside','Orientation','horizontal'); legend boxoff;
    set(ax,'FontSize',13);
    title(ax, sprintf('GDP (YoY) — last-origin fan  |  1–%d quarters ahead  [%s]', n_fwd, dep_sfx));
    saveFig(fig, fanDir, sprintf('gdp_fanchart_%s_lastOrigin_%dQ.png', dep_sfx, n_fwd));
end

%% ════════════════════════════════════════════════════════════════════════
%%  9.  HISTORICAL DECOMPOSITION
%% ════════════════════════════════════════════════════════════════════════

contrib    = NaN(nOrigins, Qn, numel(cfg.hPlot), V);
pred_check = NaN(nOrigins, Qn, numel(cfg.hPlot));

for t = 1:nOrigins
    for ih = 1:numel(cfg.hPlot)
        B = coeffqr(:,:, cfg.hPlot(ih), t);
        pred_check(t,:,ih) = Xfull(t,:) * B;
        for v = 1:V
            contrib(t,:,ih,v) = Xfull(t,v) * B(v,:);
        end
    end
end

q_idx_d = arrayfun(@(q) find(abs(cfg.quantiles-q)<1e-8,1), cfg.qDecomp);
cmap    = lines(V);

for qi = 1:numel(cfg.qDecomp)
    for ih = 1:numel(cfg.hPlot)
        h_plot = cfg.hPlot(ih);
        C      = squeeze(contrib(:, q_idx_d(qi), ih, :));
        qline  = squeeze(pred_check(:, q_idx_d(qi), ih));

        fig = figure('Units','centimeters','Position',[2 2 24 14],'Color','w');
        % Reserve bottom margin for legend, shrink axes to top 80%
        ax  = axes('Parent',fig,'Position',[0.08 0.22 0.90 0.68]);
        hold(ax,'on');
        b   = bar(ax, quarters_origin, C, 'stacked','BarWidth',0.7);
        for j = 1:V, b(j).FaceColor = cmap(j,:); end
        hl  = plot(ax, quarters_origin, qline, 'k-','LineWidth',1.3, ...
                   'DisplayName',sprintf('q=%.0f^{th}', cfg.qDecomp(qi)*100));
        yline(ax,0,'k-','LineWidth',0.75,'HandleVisibility','off');
        grid(ax,'on');
        ax.XTick = quarters_origin(1):calyears(2):quarters_origin(end);
        ax.XAxis.TickLabelFormat = 'yyyy';
        set(ax,'FontSize',10);
        title(ax, sprintf('Historical decomposition — GDP [%s]  |  h=%d, q=%.0f^{th}', ...
              dep_sfx, h_plot-1, cfg.qDecomp(qi)*100), 'FontSize',10);
        hold(ax,'off');
        % Legend below axes with small font so all labels fit
        lgd = legend(ax, [b(:)', hl], ...
               [vLabels, {sprintf('q=%.0f^{th}', cfg.qDecomp(qi)*100)}], ...
               'Orientation','horizontal','Box','off','FontSize',7.5, ...
               'NumColumns', V+1);
        lgd.Position = [0.05, 0.01, 0.90, 0.10];
        saveFig(fig, figDir, sprintf('gdp_decomp_%s_h%d_q%d.png', ...
                dep_sfx, h_plot, round(cfg.qDecomp(qi)*100)));
    end
end

%% ════════════════════════════════════════════════════════════════════════
%%  10.  LÓPEZ-SALIDO CHART
%% ════════════════════════════════════════════════════════════════════════

B_last  = squeeze(coeffqr(:,:,:,end));         % V × Qn × H
std_bst = squeeze(std(bootstrapqr, 0, 4));     % V × Qn × H

q_plot  = [0.05 0.10 0.25 0.50 0.75 0.90 0.95];
qt_ls   = arrayfun(@(q) find(abs(cfg.quantiles-q)<1e-8,1), q_plot);
qlabels = arrayfun(@(q) sprintf('%.0f^{th}',q*100), q_plot,'UniformOutput',false);
colors  = lines(numel(qt_ls));

var_order  = 1 : nPred;          % 4 predictors (no labour)
var_labels = { sprintf('ECONOMIC\nACTIVITY'),   sprintf('CREDIT\nGROWTH'),   ...
               sprintf('FINANCIAL\nCONDITIONS'), sprintf('NOMINAL\nINDICATOR')};
var_ylims  = { [-1, 1]; [-0.6, 0.205]; [-2.5, 2.0]; [-0.1, 0.1]};
var_yexp = [0; 0; 0; -1];   % last row displayed as ×10^{-1}

horLabels = {};
for iH = 1:numel(cfg.hor_ls)
    h = cfg.hor_ls(iH);
    if h == 2, horLabels{end+1} = '1-QUARTER';
    else,      horLabels{end+1} = sprintf('%g-YEAR', (h-1)/4);
    end
end

fig = figure('Units','centimeters','Position',[1 1 22 28],'Color','w');
tiledlayout(numel(var_order), numel(cfg.hor_ls), ...
    'TileSpacing','Compact','Padding','Compact');

for k = 1:numel(var_order)
    v_idx = 1 + var_order(k);
    for iH = 1:numel(cfg.hor_ls)
        hor = cfg.hor_ls(iH);
        ax  = nexttile; hold(ax,'on'); yline(ax,0,'k');
        for dd = 1:numel(qt_ls)
            eb = errorbar(ax, dd, B_last(v_idx, qt_ls(dd), hor), ...
                          std_bst(v_idx, qt_ls(dd), hor), ...
                          's','LineWidth',1.5,'CapSize',0);
            eb.MarkerFaceColor = colors(dd,:);
            eb.MarkerEdgeColor = 'none';
        end
        ax.XLim       = [0.5, numel(qt_ls)+0.5];
        ax.XTick      = 1:numel(qt_ls);
        ax.XTickLabel = qlabels;
        if k <= numel(var_ylims) && ~isempty(var_ylims{k}), ylim(ax, var_ylims{k}); end

        if var_yexp(k) ~= 0
        ax.YAxis.Exponent = var_yexp(k);
        end
        
        ax.YAxis.TickLabelFormat = '%.1f';
        if iH == 1, ylabel(ax, var_labels{k}, 'Interpreter','none'); end
        if k  == 1
            title(ax, horLabels{iH}, 'Units','normalized','Position',[0.5,1.10,0]);
        end
        ax.FontSize = 10;  ax.Title.FontSize = 12;
        box(ax,'on');  hold(ax,'off');
    end
end
set(fig,'PaperUnits','centimeters','PaperPosition',[0 0 22 28]);
saveFig(fig, figDir, sprintf('econ_interpr_gdp_%s_1q_1y_2y.png', dep_sfx), 300);

%% ════════════════════════════════════════════════════════════════════════
%%  11.  EXPORT LAST-ORIGIN SKEW-T PARAMETERS  (model == 2 only)
%% ════════════════════════════════════════════════════════════════════════

if cfg.model_selection == 2
    h_fwd_idx  = 2 : cfg.horizons;
    lc_qtr = param_skt(1, h_fwd_idx)';   sc_qtr = param_skt(2, h_fwd_idx)';
    sh_qtr = param_skt(3, h_fwd_idx)';   df_qtr = param_skt(4, h_fwd_idx)';
    fcst_dates_qtr = (lastOrigDT + calquarters(1:numel(h_fwd_idx)))';

    save(fullfile(sktDir, sprintf('last_origin_skewt_params_12Q_%s.mat', dep_sfx)), ...
        'lc_qtr','sc_qtr','sh_qtr','df_qtr', ...
        'fcstmean','fcststdev','fcstskew','fcst_dates_qtr','lastOrigDT');
    save(fullfile(sktDir, sprintf('quarterly_skewt_params_forSharing_gdp_%s.mat', dep_sfx)), ...
        'lc_qtr','sc_qtr','sh_qtr','df_qtr','fcst_dates_qtr','lastOrigDT','-v7.3');
end

fprintf('\n── DONE: GDP OOS pipeline complete [%s]. ──\n', dep_sfx);

end  % ── end dv_loop ──────────────────────────────────────────────────────

fprintf('\n════════════════════════════════════════════════════════════\n');
fprintf('  All dep-var variants complete.\n');
fprintf('════════════════════════════════════════════════════════════\n');

%% ════════════════════════════════════════════════════════════════════════
%%  LOCAL FUNCTIONS
%% ════════════════════════════════════════════════════════════════════════

function mkdirs(paths)
%MKDIRS  Create directories if they do not already exist.
    for i = 1:numel(paths)
        if ~exist(paths{i},'dir'), mkdir(paths{i}); end
    end
end

function plotFanBands(ax, dates, Q)
%PLOTFANBANDS  Draw shaded quantile fan bands.
    d = dates(:)';
    bands = { [1,7], [0.85 0.9 1],  '5^{th}–95^{th}'; ...
              [2,6], [0.65 0.8 1],  '10^{th}–90^{th}'; ...
              [3,5], [0.4  0.6 1],  '25^{th}–75^{th}' };
    for b = 1:3
        lo = Q(:, bands{b,1}(1))';
        hi = Q(:, bands{b,1}(2))';
        xpoly = [d,        fliplr(d)];
        ypoly = [lo,       fliplr(hi)];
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
%SAVEFIG  Save figure as PNG (figures stay open for inspection).
%   Uses exportgraphics (R2020a+) with print as fallback.
    if nargin < 4, dpi = 200; end
    fpath = fullfile(folder, filename);
    try
        exportgraphics(fig, fpath, 'Resolution', dpi);
    catch
        print(fig, fpath, '-dpng', sprintf('-r%d', dpi));
    end
    % NOTE: figure is intentionally NOT closed so you can inspect plots
    %       while the script runs. Close manually or call close all when done.
end
