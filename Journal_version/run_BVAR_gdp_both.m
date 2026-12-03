%% Run the GDP BVAR on all three data sets (needs MAIN_gdp outputs *_OOS, *_LV, *_RT):
%% FR = first release, LV = latest vintage, RT = real-time vintages.
for gdp_vintage = {'FR', 'LV', 'RT'}
    gdp_vintage = gdp_vintage{1}; %#ok<FXSET>
    BVAR_gdp;
end
