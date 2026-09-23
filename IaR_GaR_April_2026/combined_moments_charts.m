%% moment_charts_combined.m
% Combined moment charts (mean, standard deviation, skewness) for growth
% and inflation, comparing the BoE fan chart, the semiparametric model
% and the skew-t model.
%
% Unlike moment_charts.m (which saves one PNG per metric/horizon
% combination, to be laid out in LaTeX with \includegraphics +
% minipage), this version arranges each variable's nine panels
% (3 metrics x 3 horizons) into a SINGLE tiled figure per variable:
%
%              One-Quarter Ahead   One-Year Ahead   Two-Years Ahead
%   Mean            [ ]               [ ]               [ ]
%   Std. Dev.        [ ]               [ ]               [ ]
%   Skew              [ ]               [ ]               [ ]
%
% - No legend on any panel (model/line mapping goes in the LaTeX caption).
% - Column headers ("One-Quarter Ahead" etc.) sit above the top row only.
% - Row labels ("Mean" / "Std. Dev." / "Skew") sit on the leftmost
%   column only, as the y-axis label.
% - The "Date" x-axis label is not shown; only the numeric date tick
%   labels appear on every row (all three rows share the same Date
%   x-axis).
% - The x-axis is padded on both sides (5% of the date range), and the
%   y-axis is padded on both sides (5% of each panel's range) so the
%   plotted lines don't sit flush against the axes box -- this opens up
%   visible space in the bottom-left corner where the x- and y-axes
%   meet.
% - Rows (Mean / Std. Dev. / Skew) are built as an outer 3x1
%   tiledlayout of nested 1x3 tiledlayouts, one per row, so a bit of
%   extra vertical padding can be added between rows without changing
%   the (tighter) spacing between the three horizon columns.
% - Axis (tick label) font size is enlarged so it stays legible once the
%   combined PNG is placed in the LaTeX document.
% - Growth and inflation figures share the same x-axis (Date) range, so
%   the two combined figures are directly comparable.
%
% Horizons, frequency handling, Covid blanking and axis clamping follow
% the same conventions as moment_charts.m.

close all; clear; clc;

%% ---- Paths -------------------------------------------------------
basePath   = fileparts(mfilename('fullpath'));   % folder this script lives in
outputsDir = fullfile(basePath, 'Outputs');
outputFolder = fullfile(basePath, 'Moment Charts');
if ~exist(outputFolder, 'dir')
    mkdir(outputFolder);
end

%% ---- Style ---------------------------------------------------------
colors      = {'b', 'r', 'k'};              % blue, red, black
linestyles  = {'-', '--', ':'};

% Font sizes. Bumped up considerably from MATLAB defaults (~10pt) so the
% axis numbers stay legible once the combined 3x3 PNG is placed at
% \linewidth (or similar) in the LaTeX document.
axisFontSize      = 16;   % tick label font size
axisLabelFontSize = 18;   % xlabel/ylabel font size
colTitleFontSize  = 18;   % column header font size ("One-Quarter Ahead", ...)

% Covid exclusion window (origin-date basis).
shadeStart  = datetime(2020,4,1);
shadeEnd    = datetime(2022,6,30);

metricSheets = {'fcstmean', 'fcststdev', 'fcstskew'};
metricLabels = {'Mean', 'Std. Dev.', 'Skew'};

% Only three horizons are shown in the combined figure (matching the
% target layout: 1-Quarter / One-Year / Two-Years ahead).
targetMonths  = [3, 12, 24];
horizonTitles = {'One-Quarter Ahead', 'One-Year Ahead', 'Two-Years Ahead'};

%% ---- Variable configuration ---------------------------------------
cfg = struct([]);

cfg(1).name         = 'Growth';
cfg(1).fileTag       = 'growth';
cfg(1).boeFile       = fullfile(basePath, 'boe_growth_moments.xlsx');
cfg(1).smpFile       = fullfile(outputsDir, 'semi-param_best_spec_gdp_OOS_extended.xlsx');
cfg(1).sktFile       = fullfile(outputsDir, 'skewt_best_spec_gdp_OOS_extended.xlsx');
cfg(1).boeStepMonths = 3;   % BoE growth horizons step in quarters
cfg(1).smpStepMonths = 3;   % growth semi-param horizons step in quarters
cfg(1).sktStepMonths = 3;   % growth skew-t horizons step in quarters
% Growth series can occasionally blow up to implausible extremes, which
% stretches the y-axis so much the rest of the series looks flat. Clamp
% the axis for growth only, one row per metric (mean/std/skew).
cfg(1).yClamp = [-10 10; -8 8; -4 4];
cfg(1).covidBlank   = true;   % blank moments during Covid, as in the fan charts

cfg(2).name         = 'Inflation';
cfg(2).fileTag       = 'inflation';
cfg(2).boeFile       = fullfile(basePath, 'boe_inflation_moments.xlsx');
cfg(2).smpFile       = fullfile(outputsDir, 'semi-param_best_spec_inflation.xlsx');
cfg(2).sktFile       = fullfile(outputsDir, 'skewt_best_spec_inflation.xlsx');
cfg(2).boeStepMonths = 3;   % BoE inflation horizons step in quarters
cfg(2).smpStepMonths = 1;   % inflation semi-param horizons step in MONTHS
cfg(2).sktStepMonths = 1;   % inflation skew-t horizons step in MONTHS
cfg(2).yClamp = [];         % no axis clamping for inflation
cfg(2).covidBlank   = false;  % leave inflation series intact through Covid (shading only)

%% ---- Pre-compute a shared x-axis (Date) range ------------------------
% Growth and inflation combined figures use the SAME x-axis limits, so
% they are directly comparable. Based on each variable's common
% forecast-origin dates (same alignment logic as below), using the
% 'fcstmean' sheet as representative.
allCommonDates = datetime.empty(0,1);
for v = 1:numel(cfg)
    vcfg = cfg(v);

    boeTbl0 = readtable(vcfg.boeFile, 'Sheet', metricSheets{1});
    smpTbl0 = readtable(vcfg.smpFile, 'Sheet', metricSheets{1});
    sktTbl0 = readtable(vcfg.sktFile, 'Sheet', metricSheets{1});

    boeDates0 = boeTbl0{:,1};
    smpDates0 = smpTbl0{:,1};
    sktDates0 = sktTbl0{:,1};
    if ~isdatetime(boeDates0), boeDates0 = datetime(boeDates0, 'ConvertFrom', 'excel'); end
    if ~isdatetime(smpDates0), smpDates0 = datetime(smpDates0, 'ConvertFrom', 'excel'); end
    if ~isdatetime(sktDates0), sktDates0 = datetime(sktDates0, 'ConvertFrom', 'excel'); end

    boeKey0 = dateshift(boeDates0, 'start', 'month');
    smpKey0 = dateshift(smpDates0, 'start', 'month');
    sktKey0 = dateshift(sktDates0, 'start', 'month');

    commonDates0 = intersect(intersect(boeKey0, smpKey0), sktKey0);
    allCommonDates = [allCommonDates; commonDates0(:)]; %#ok<AGROW>
end
sharedXLim = [min(allCommonDates), max(allCommonDates)];

% Add a little padding on both sides of the shared x-axis so the plotted
% lines don't sit flush against the axes box -- in particular, so there
% is a visible gap between the y-axis and the first ("2005") x-tick /
% the start of the data, at the bottom-left origin of each panel.
xPadFrac = 0.05;   % 5% of the date range, padded on each side
xRange   = sharedXLim(2) - sharedXLim(1);   % a duration
sharedXLim = [sharedXLim(1) - xPadFrac*xRange, sharedXLim(2) + xPadFrac*xRange];

%% ---- Main loop over variables: one combined figure each --------------
for v = 1:numel(cfg)

    vcfg = cfg(v);
    fprintf('Processing %s...\n', vcfg.name);

    fig = figure('Visible', 'off', 'Position', [100 100 1400 1100]);

    % Outer layout: one tile per row (metric). 'TileSpacing' here is what
    % puts a bit of extra vertical padding between the Mean / Std. Dev. /
    % Skew rows. Each row's own 1x3 inner layout keeps the columns
    % (horizons) spaced as before.
    tOuter = tiledlayout(fig, numel(metricSheets), 1, ...
        'TileSpacing', 'loose', 'Padding', 'compact');

    for m = 1:numel(metricSheets)

        % Inner layout for this row: 1x3, one tile per horizon column.
        tInner = tiledlayout(tOuter, 1, numel(targetMonths), ...
            'TileSpacing', 'compact', 'Padding', 'compact');
        tInner.Layout.Tile = m;

        sheetName = metricSheets{m};

        boeTbl = readtable(vcfg.boeFile, 'Sheet', sheetName);
        smpTbl = readtable(vcfg.smpFile, 'Sheet', sheetName);
        sktTbl = readtable(vcfg.sktFile, 'Sheet', sheetName);

        boeDates = boeTbl{:,1};
        smpDates = smpTbl{:,1};
        sktDates = sktTbl{:,1};
        if ~isdatetime(boeDates), boeDates = datetime(boeDates, 'ConvertFrom', 'excel'); end
        if ~isdatetime(smpDates), smpDates = datetime(smpDates, 'ConvertFrom', 'excel'); end
        if ~isdatetime(sktDates), sktDates = datetime(sktDates, 'ConvertFrom', 'excel'); end

        % Align the three sources on their common forecast-origin month.
        boeKey = dateshift(boeDates, 'start', 'month');
        smpKey = dateshift(smpDates, 'start', 'month');
        sktKey = dateshift(sktDates, 'start', 'month');

        commonDates = intersect(intersect(boeKey, smpKey), sktKey);
        commonDates = sort(commonDates);

        [~, boeRows] = ismember(commonDates, boeKey);
        [~, smpRows] = ismember(commonDates, smpKey);
        [~, sktRows] = ismember(commonDates, sktKey);

        if vcfg.covidBlank
            covidMask = commonDates >= shadeStart & commonDates <= shadeEnd;
        else
            covidMask = false(size(commonDates));
        end

        for c = 1:numel(targetMonths)

            tMonths = targetMonths(c);

            boeCol = colIndexForHorizon(tMonths, vcfg.boeStepMonths);
            smpCol = colIndexForHorizon(tMonths, vcfg.smpStepMonths);
            sktCol = colIndexForHorizon(tMonths, vcfg.sktStepMonths);

            boeSeries = boeTbl{boeRows, boeCol};
            smpSeries = smpTbl{smpRows, smpCol};
            sktSeries = sktTbl{sktRows, sktCol};

            boeSeries(covidMask) = NaN;
            smpSeries(covidMask) = NaN;
            sktSeries(covidMask) = NaN;

            ax = nexttile(tInner, c);
            hold(ax, 'on');
            plot(ax, commonDates, boeSeries, linestyles{1}, 'LineWidth', 1.5, 'Color', colors{1});
            plot(ax, commonDates, smpSeries, linestyles{2}, 'LineWidth', 1.5, 'Color', colors{2});
            plot(ax, commonDates, sktSeries, linestyles{3}, 'LineWidth', 1.5, 'Color', colors{3});
            hold(ax, 'off');
            % No legend on any panel.

            grid(ax, 'on');
            set(ax, 'FontSize', axisFontSize);
            xlim(ax, sharedXLim);

            % Clamp the y-axis for growth (only), then pad the y-axis a
            % little on both sides (5% of the range) so the plotted
            % lines don't sit flush against the top/bottom of the axes
            % box either -- this is what opens up visible space in the
            % bottom-left corner where the x- and y-axes meet.
            yl = ylim(ax);
            if ~isempty(vcfg.yClamp)
                yl(1) = max(yl(1), vcfg.yClamp(m,1));
                yl(2) = min(yl(2), vcfg.yClamp(m,2));
            end
            yPadFrac = 0.05;
            yRange = yl(2) - yl(1);
            yl = [yl(1) - yPadFrac*yRange, yl(2) + yPadFrac*yRange];
            ylim(ax, yl);

            hPatch = patch(ax, ...
                [shadeStart shadeStart shadeEnd shadeEnd], ...
                [yl(1) yl(2) yl(2) yl(1)], ...
                [0.6 0.6 0.6], ...
                'EdgeColor', 'none', ...
                'FaceAlpha', 0.3);
            uistack(hPatch, 'bottom');
            hPatch.HandleVisibility = 'off';
            yline(ax, 0, 'k-', 'LineWidth', 0.75, 'HandleVisibility', 'off');

            % Row label (y-axis label) only on the leftmost column.
            if c == 1
                ylabel(ax, metricLabels{m}, 'FontSize', axisLabelFontSize);
            end

            % Column header only on the top row.
            if m == 1
                title(ax, horizonTitles{c}, 'FontSize', colTitleFontSize, 'FontWeight', 'normal');
            end

            % No x-axis label -- only the numeric date tick labels are
            % shown on every row.
        end
    end

    fname = sprintf('%s_moments_combined.png', vcfg.fileTag);
    exportgraphics(fig, fullfile(outputFolder, fname), 'Resolution', 300);
    close(fig);
end

fprintf('Done. Combined charts saved to: %s\n', outputFolder);

%% ---- Local functions -------------------------------------------------
function colIdx = colIndexForHorizon(targetMonths, stepMonths)
% Maps a target horizon (in months) to the column index within a moments
% table (column 1 is Dates, column 2 is h_0, column 3 is h_1, ...), given
% that particular source's horizon step size (in months).
    nSteps = targetMonths / stepMonths;
    if mod(nSteps, 1) ~= 0
        error('Target horizon of %d months is not reachable with a step size of %d months.', ...
            targetMonths, stepMonths);
    end
    colIdx = nSteps + 2; % +1 for h_0 offset, +1 for the Dates column
end