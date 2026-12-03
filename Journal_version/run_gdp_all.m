%% Full GDP pipeline: QR on all three data sets (FR, LV, RT), BVAR on all three,
%% then the evaluation (6 runs: FR/LV/RT models x first-release/latest outturns).
MAIN_gdp;                              % QR: suffixes _OOS (first release), _LV (latest), _RT (real time)
run_BVAR_gdp_both;                     % BVAR: BVAR_gdp_pred_q.mat, _LV.mat, _RT.mat
run_forecast_evaluation_growth_both;   % evaluation outputs in Outputs/forecast_evaluation
