function rt = load_realtime_gdp(file)
%LOAD_REALTIME_GDP  Read the real-time GDP dataset (Data/GaRDataRT_gdp.xlsx).
%   Sheets g4rgdp_rt and mgdp_rt: rows = reference quarters (1970q1, ...),
%   columns = forecast origins (2018q2, ...); each column holds the series as
%   published at that origin (NaN = not yet published). Built by
%   intermediate_codes/build_realtime_gdp.py.
%
%   rt.ref_dn    : reference quarters, quarter-end datenums (rows)
%   rt.origin_dn : forecast origins, quarter-end datenums (columns)
%   rt.g4rgdp_rt : y-o-y GDP growth, % (simple)
%   rt.mgdp_rt   : y-o-y monthly GDP growth, %, in mgdp_yoy dating

G = readtable(file, 'Sheet', 'g4rgdp_rt', 'VariableNamingRule', 'preserve');
M = readtable(file, 'Sheet', 'mgdp_rt',   'VariableNamingRule', 'preserve');
assert(isequal(G.Properties.VariableNames, M.Properties.VariableNames) && ...
       isequal(string(G{:,1}), string(M{:,1})), ...
       'g4rgdp_rt and mgdp_rt must have the same rows and columns.');

% '2018q2' -> datenum of the quarter end (30-Jun-2018)
q2dn = @(s) datenum(str2double(extractBefore(string(s), 'q')), ...
                    3*str2double(extractAfter(string(s), 'q')) + 1, 1) - 1;

rt.ref_label    = string(G{:, 1});
rt.origin_label = string(G.Properties.VariableNames(2:end))';
rt.ref_dn       = q2dn(rt.ref_label);
rt.origin_dn    = q2dn(rt.origin_label);
rt.g4rgdp_rt    = G{:, 2:end};
rt.mgdp_rt      = M{:, 2:end};
end
