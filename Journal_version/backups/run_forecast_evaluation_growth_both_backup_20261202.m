%% Run the GDP forecast evaluation twice: against first-release and
%% latest-vintage GDP outturns. Outputs get the suffix _FR / _latest.
for outturn_var = {'g4rgdp_first', 'g4rgdp'}
    outturn_var = outturn_var{1}; %#ok<FXSET>
    forecast_evaluation_growth;
end
