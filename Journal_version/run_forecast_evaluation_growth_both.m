%% GDP forecast evaluation, all six combinations:
%%   QR/BVAR estimated on first-release (FR), latest-vintage (LV) or real-time (RT) data,
%%   each scored against first-release and latest-vintage GDP outturns.
%% Output suffixes: _FR, _latest, _LVmodels_FR, _LVmodels_latest, _RTmodels_FR, _RTmodels_latest.
for ir = 1:6
    % redefined every pass because the evaluation script clears the workspace
    runs = {'FR', 'g4rgdp_first'; 'FR', 'g4rgdp'; 'LV', 'g4rgdp_first'; 'LV', 'g4rgdp'; ...
            'RT', 'g4rgdp_first'; 'RT', 'g4rgdp'};
    model_vintage = runs{ir, 1};
    outturn_var   = runs{ir, 2};
    forecast_evaluation_growth;
end
