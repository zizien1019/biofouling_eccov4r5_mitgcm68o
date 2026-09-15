% correlation_analysis.m
% Calculate correlations between observations and models
% WITH ocean basin classification and threshold filtering
%
% Correlations computed:
% 1. Surface: Isobe Lev1 vs Model Surface
% 2. Column: Isobe Lev2 vs Model Column
% 3. Column: Isobe Lev2 vs CYGNSS
%
% Requires: loaded_data.mat

 set(groot, 'DefaultAxesFontSize', 16);
    set(groot, 'DefaultTextFontSize', 16);
    set(groot, 'DefaultAxesTitleFontSize', 16);

clear
clc

%% Load data
fprintf('Loading data...\n');
load('loaded_data.mat');

%% ==================== OCEAN BASIN CLASSIFICATION ====================
fprintf('\n=== Classifying Ocean Basins ===\n');

lat = isobe.lat;
lon = isobe.lon;

% Initialize basin classification
basin = strings(size(lat));

% 1) Polar basins first
basin(lat >= 37) = "NorthCYGNSS";
basin(lat <= -37) = "SouthCYGNSS";

% 2) Remaining: assign by longitude sectors
mid = (basin == "");

% Indian Ocean: ~20E to 120E
isIndian = mid & lat < 20 & lon >= 20 & lon < 120;

% Atlantic
isNorthAtlantic = mid & lat >= 0 & lon >= -70 & lon < 20;
isSouthAtlantic = mid & lat < 0 & lon >= -70 & lon < 20;

% Pacific (the rest)
isNorthPacific = mid & lat >= 0 & (lon < -70 | lon >= 120) & ~(isIndian | isNorthAtlantic | isSouthAtlantic);
isSouthPacific = mid & lat < 0 & (lon < -70 | lon >= 120) & ~(isIndian | isNorthAtlantic | isSouthAtlantic);

% Assign
basin(isIndian) = "Indian";
basin(isNorthAtlantic) = "NorthAtlantic";
basin(isSouthAtlantic) = "SouthAtlantic";
basin(isNorthPacific) = "NorthPacific";
basin(isSouthPacific) = "SouthPacific";

% Summary
basin_names = ["NorthCYGNSS", "SouthCYGNSS", "Indian", "NorthAtlantic", "SouthAtlantic", "NorthPacific", "SouthPacific"];
fprintf('Basin classification:\n');
for i = 1:length(basin_names)
    fprintf('  %s: %d points\n', basin_names(i), sum(basin == basin_names(i)));
end

%% ==================== CALCULATE THRESHOLDS FOR LEV1 AND LEV2 ====================
fprintf('\n=== Calculating Thresholds (Lev1 and Lev2 separately) ===\n');

% Initialize threshold arrays
threshold_lev1 = zeros(size(lat));
threshold_lev2 = zeros(size(lat));
local_max_lev1 = zeros(size(lat));
local_max_lev2 = zeros(size(lat));

threshold_prct = 50;

fprintf('\nLev1 (Surface) Thresholds:\n');
for i = 1:length(basin_names)
    bn = basin_names(i);
    in_basin = basin == bn;
    
    if sum(in_basin) == 0
        continue
    end
    
    % Lev1 threshold
    conc_lev1 = isobe.lev1(in_basin & isobe.valid_lev1);
    if ~isempty(conc_lev1)
        max_lev1 = max(conc_lev1);
        % thr_lev1 = prctile(conc_lev1, threshold_prct);
        thr_lev1 = 0;
        
        local_max_lev1(in_basin) = max_lev1;
        threshold_lev1(in_basin) = thr_lev1;
        
        fprintf('  %s: max=%.3e, threshold=%.3e\n', bn, max_lev1, thr_lev1);
    end
end

fprintf('\nLev2 (Column) Thresholds:\n');
for i = 1:length(basin_names)
    bn = basin_names(i);
    in_basin = basin == bn;
    
    if sum(in_basin) == 0
        continue
    end
    
    % Lev2 threshold
    conc_lev2 = isobe.lev2(in_basin & isobe.valid_lev2);
    if ~isempty(conc_lev2)
        max_lev2 = max(conc_lev2);
        % thr_lev2 = prctile(conc_lev2, threshold_prct);
        thr_lev2 = 0;
        
        local_max_lev2(in_basin) = max_lev2;
        threshold_lev2(in_basin) = thr_lev2;
        
        fprintf('  %s: max=%.3e, threshold=%.3e\n', bn, max_lev2, thr_lev2);
    end
end

%% ==================== CORRELATION 1: Surface (Lev1 vs Model) ====================
fprintf('\n=== Surface Correlation (Isobe Lev1 vs Model) ===\n');

% EXCLUDE points outside CYGNSS coverage (NorthCYGNSS and SouthCYGNSS)
within_cygnss = basin ~= "NorthCYGNSS" & basin ~= "SouthCYGNSS";

valid_clean_surf = isobe.valid_lev1 & isfinite(models(1).surface_at_obs) & models(1).surface_at_obs > 0 & within_cygnss;
valid_bio_surf = isobe.valid_lev1 & isfinite(models(2).surface_at_obs) & models(2).surface_at_obs > 0 & within_cygnss;

fprintf('Valid points (within CYGNSS coverage):\n');
fprintf('  Clean: %d\n', sum(valid_clean_surf));
fprintf('  Biofouling: %d\n', sum(valid_bio_surf));

if sum(valid_clean_surf) > 2
    x_clean = log10(isobe.lev1(valid_clean_surf));
    y_clean = log10(models(1).surface_at_obs(valid_clean_surf));
    R_clean_surf = corr(x_clean, y_clean, 'Type', 'Pearson');
    P_clean_surf = polyfit(x_clean, y_clean, 1);
    fprintf('\nClean (surface):\n');
    fprintf('  R = %.4f\n', R_clean_surf);
    fprintf('  Slope = %.4f\n', P_clean_surf(1));
    fprintf('  Intercept = %.4f\n', P_clean_surf(2));
else
    R_clean_surf = NaN;
    P_clean_surf = [NaN, NaN];
    fprintf('\nClean (surface): insufficient data\n');
end

if sum(valid_bio_surf) > 2
    x_bio = log10(isobe.lev1(valid_bio_surf));
    y_bio = log10(models(2).surface_at_obs(valid_bio_surf));
    R_bio_surf = corr(x_bio, y_bio, 'Type', 'Pearson');
    P_bio_surf = polyfit(x_bio, y_bio, 1);
    fprintf('\nBiofouling (surface):\n');
    fprintf('  R = %.4f\n', R_bio_surf);
    fprintf('  Slope = %.4f\n', P_bio_surf(1));
    fprintf('  Intercept = %.4f\n', P_bio_surf(2));
else
    R_bio_surf = NaN;
    P_bio_surf = [NaN, NaN];
    fprintf('\nBiofouling (surface): insufficient data\n');
end

%% ==================== CORRELATION 2: Column (Lev2 vs Model) ====================
fprintf('\n=== Column Correlation (Isobe Lev2 vs Model) ===\n');

% EXCLUDE points outside CYGNSS coverage
within_cygnss = basin ~= "NorthCYGNSS" & basin ~= "SouthCYGNSS";

valid_clean_col = isobe.valid_lev2 & isfinite(models(1).column_at_obs) & models(1).column_at_obs > 0 & within_cygnss;
valid_bio_col = isobe.valid_lev2 & isfinite(models(2).column_at_obs) & models(2).column_at_obs > 0 & within_cygnss;

fprintf('Valid points (within CYGNSS coverage):\n');
fprintf('  Clean: %d\n', sum(valid_clean_col));
fprintf('  Biofouling: %d\n', sum(valid_bio_col));

if sum(valid_clean_col) > 2
    x_clean = log10(isobe.lev2(valid_clean_col));
    y_clean = log10(models(1).column_at_obs(valid_clean_col));
    R_clean_col = corr(x_clean, y_clean, 'Type', 'Pearson');
    P_clean_col = polyfit(x_clean, y_clean, 1);
    fprintf('\nClean (column):\n');
    fprintf('  R = %.4f\n', R_clean_col);
    fprintf('  Slope = %.4f\n', P_clean_col(1));
    fprintf('  Intercept = %.4f\n', P_clean_col(2));
else
    R_clean_col = NaN;
    P_clean_col = [NaN, NaN];
    fprintf('\nClean (column): insufficient data\n');
end

if sum(valid_bio_col) > 2
    x_bio = log10(isobe.lev2(valid_bio_col));
    y_bio = log10(models(2).column_at_obs(valid_bio_col));
    R_bio_col = corr(x_bio, y_bio, 'Type', 'Pearson');
    P_bio_col = polyfit(x_bio, y_bio, 1);
    fprintf('\nBiofouling (column):\n');
    fprintf('  R = %.4f\n', R_bio_col);
    fprintf('  Slope = %.4f\n', P_bio_col(1));
    fprintf('  Intercept = %.4f\n', P_bio_col(2));
else
    R_bio_col = NaN;
    P_bio_col = [NaN, NaN];
    fprintf('\nBiofouling (column): insufficient data\n');
end

%% ==================== CORRELATION 3: Column (Lev2 vs CYGNSS) ====================
fprintf('\n=== Column Correlation (Isobe Lev2 vs CYGNSS) ===\n');

% EXCLUDE points outside CYGNSS coverage
within_cygnss = basin ~= "NorthCYGNSS" & basin ~= "SouthCYGNSS";

valid_cygnss = isobe.valid_lev2 & isfinite(cygnss.at_obs) & cygnss.at_obs > 0 & within_cygnss;

fprintf('Valid points (within CYGNSS coverage): %d\n', sum(valid_cygnss));

if sum(valid_cygnss) > 2
    x_cygnss = log10(isobe.lev2(valid_cygnss));
    y_cygnss = log10(cygnss.at_obs(valid_cygnss));
    R_cygnss = corr(x_cygnss, y_cygnss, 'Type', 'Pearson');
    P_cygnss = polyfit(x_cygnss, y_cygnss, 1);
    fprintf('\nCYGNSS:\n');
    fprintf('  R = %.4f\n', R_cygnss);
    fprintf('  Slope = %.4f\n', P_cygnss(1));
    fprintf('  Intercept = %.4f\n', P_cygnss(2));
else
    R_cygnss = NaN;
    P_cygnss = [NaN, NaN];
    fprintf('\nCYGNSS: insufficient data\n');
end

%% ==================== BASIN COLORS ====================
basin_colors = containers.Map();
basin_colors('NorthCYGNSS') = [0.3 0.7 1.0];
basin_colors('SouthCYGNSS') = [0.5 0.3 0.8];
basin_colors('Indian') = [1.0 0.5 0.0];
basin_colors('NorthAtlantic') = [0.0 0.6 0.3];
basin_colors('SouthAtlantic') = [0.0 0.8 0.6];
basin_colors('NorthPacific') = [1.0 0.2 0.2];
basin_colors('SouthPacific') = [0.8 0.0 0.5];

grey_color = [0.7 0.7 0.7];

%% ==================== FIGURE 1: SURFACE SCATTER PLOTS ====================
fprintf('\n=== Creating Figure 1: Surface Comparisons ===\n');

figure('Position', [100, 100, 1200, 500]);

subplot(1,2,1);
if sum(valid_clean_surf) > 0
    above_thr = isobe.lev1 >= threshold_lev1 & models(1).surface_at_obs >= threshold_lev1;
    create_scatter_plot(isobe.lev1, models(1).surface_at_obs, valid_clean_surf, above_thr, basin, ...
        basin_names, basin_colors, grey_color, ...
        sprintf('Surface: Clean (R=%.3f, slope=%.2f)', R_clean_surf, P_clean_surf(1)), ...
        'Isobe Lev1 (# m^{-3})', 'Model Clean Surface (# m^{-3})');
end

subplot(1,2,2);
if sum(valid_bio_surf) > 0
    above_thr = isobe.lev1 >= threshold_lev1 & models(2).surface_at_obs >= threshold_lev1;
    create_scatter_plot(isobe.lev1, models(2).surface_at_obs, valid_bio_surf, above_thr, basin, ...
        basin_names, basin_colors, grey_color, ...
        sprintf('Surface: Biofouling (R=%.3f, slope=%.2f)', R_bio_surf, P_bio_surf(1)), ...
        'Isobe Lev1 (# m^{-3})', 'Model Biofouling Surface (# m^{-3})');
end

saveas(gcf, 'scatter_surface_basins.png');
savefig('scatter_surface_basins.fig');

%% ==================== FIGURE 2: COLUMN SCATTER PLOTS ====================
fprintf('\n=== Creating Figure 2: Column Comparisons ===\n');

figure('Position', [100, 100, 1500, 500]);

subplot(1,3,1);
if sum(valid_clean_col) > 0
    above_thr = isobe.lev2 >= threshold_lev2 & models(1).column_at_obs >= threshold_lev2;
    create_scatter_plot(isobe.lev2, models(1).column_at_obs, valid_clean_col, above_thr, basin, ...
        basin_names, basin_colors, grey_color, ...
        sprintf('Column: Clean (R=%.3f, slope=%.2f)', R_clean_col, P_clean_col(1)), ...
        'Isobe Lev2 (# km^{-2})', 'Model Clean Column (# km^{-2})');
end

subplot(1,3,2);
if sum(valid_bio_col) > 0
    above_thr = isobe.lev2 >= threshold_lev2 & models(2).column_at_obs >= threshold_lev2;
    create_scatter_plot(isobe.lev2, models(2).column_at_obs, valid_bio_col, above_thr, basin, ...
        basin_names, basin_colors, grey_color, ...
        sprintf('Column: Biofouling (R=%.3f, slope=%.2f)', R_bio_col, P_bio_col(1)), ...
        'Isobe Lev2 (# km^{-2})', 'Model Biofouling Column (# km^{-2})');
end

subplot(1,3,3);
if sum(valid_cygnss) > 0
    above_thr = isobe.lev2 >= threshold_lev2;
    create_scatter_plot(isobe.lev2, cygnss.at_obs, valid_cygnss, above_thr, basin, ...
        basin_names, basin_colors, grey_color, ...
        sprintf('Column: CYGNSS (R=%.3f, slope=%.2f)', R_cygnss, P_cygnss(1)), ...
        'Isobe Lev2 (# km^{-2})', 'CYGNSS (# km^{-2})');
end

saveas(gcf, 'scatter_column_basins.png');
savefig('scatter_column_basins.fig');

%% ==================== CALCULATE GLOBAL MEANS (GEOMETRIC) ====================
fprintf('\n=== Calculating Global Means for Normalization (Geometric Mean) ===\n');

% Surface (Lev1) geometric means (mean of log10, then convert back)
mean_lev1_obs = 10^(mean(log10(isobe.lev1(isobe.valid_lev1)), 'omitnan'));
mean_lev1_clean = 10^(mean(log10(models(1).surface_at_obs(valid_clean_surf)), 'omitnan'));
mean_lev1_bio = 10^(mean(log10(models(2).surface_at_obs(valid_bio_surf)), 'omitnan'));

fprintf('Surface (Lev1) geometric means:\n');
fprintf('  Isobe Lev1: %.3e\n', mean_lev1_obs);
fprintf('  Model Clean: %.3e\n', mean_lev1_clean);
fprintf('  Model Biofouling: %.3e\n', mean_lev1_bio);

% Column (Lev2) geometric means (mean of log10, then convert back)
mean_lev2_obs = 10^(mean(log10(isobe.lev2(isobe.valid_lev2)), 'omitnan'));
mean_lev2_clean = 10^(mean(log10(models(1).column_at_obs(valid_clean_col)), 'omitnan'));
mean_lev2_bio = 10^(mean(log10(models(2).column_at_obs(valid_bio_col)), 'omitnan'));
mean_lev2_cygnss = 10^(mean(log10(cygnss.at_obs(valid_cygnss)), 'omitnan'));

fprintf('\nColumn (Lev2) geometric means:\n');
fprintf('  Isobe Lev2: %.3e\n', mean_lev2_obs);
fprintf('  Model Clean: %.3e\n', mean_lev2_clean);
fprintf('  Model Biofouling: %.3e\n', mean_lev2_bio);
fprintf('  CYGNSS: %.3e\n', mean_lev2_cygnss);

%% ==================== FIGURE 3: NORMALIZED SURFACE COMPARISONS ====================
fprintf('\n=== Creating Figure 3: Normalized Surface Comparisons ===\n');

figure('Position', [100, 100, 1200, 500]);

subplot(1,2,1);
if sum(valid_clean_surf) > 0
    % Normalize by global mean
    x_norm = isobe.lev1 / mean_lev1_obs;
    y_norm = models(1).surface_at_obs / mean_lev1_clean;
    
    above_thr = isobe.lev1 >= threshold_lev1;
    create_scatter_plot(x_norm, y_norm, valid_clean_surf, above_thr, basin, ...
        basin_names, basin_colors, grey_color, ...
        sprintf('Surface (Normalized): Clean (R=%.3f, slope=%.2f)', R_clean_surf, P_clean_surf(1)), ...
        'Isobe Lev1 / mean', 'Model Clean / mean');
end

% figure()
% valid = x_norm>0 & y_norm>0 & ~isnan(x_norm) & ~isnan(y_norm);
% ratio = log10(x_norm(valid)./y_norm(valid));
% Rclean = sum(ratio>=-2 & ratio<=2) / length(ratio);

subplot(1,2,2);
if sum(valid_bio_surf) > 0
    % Normalize by global mean
    x_norm = isobe.lev1 / mean_lev1_obs;
    y_norm = models(2).surface_at_obs / mean_lev1_bio;
    
    above_thr = isobe.lev1 >= threshold_lev1;
    create_scatter_plot(x_norm, y_norm, valid_bio_surf, above_thr, basin, ...
        basin_names, basin_colors, grey_color, ...
        sprintf('Surface (Normalized): Biofouling (R=%.3f, slope=%.2f)', R_bio_surf, P_bio_surf(1)), ...
        'Isobe Lev1 / mean', 'Model Biofouling / mean');
end

% figure()
% valid = x_norm>0 & y_norm>0 & ~isnan(x_norm) & ~isnan(y_norm);
% ratio = log10(x_norm(valid)./y_norm(valid));
% Rbio = sum(ratio>=-2 & ratio<=2) / length(ratio);

saveas(gcf, 'scatter_surface_basins_normalized.png');
savefig('scatter_surface_basins_normalized.fig');


%% ==================== FIGURE 4: NORMALIZED COLUMN COMPARISONS ====================
fprintf('\n=== Creating Figure 4: Normalized Column Comparisons ===\n');

figure('Position', [100, 100, 1500, 500]);

subplot(1,3,1);
if sum(valid_clean_col) > 0
    % Normalize by global mean
    x_norm = isobe.lev2 / mean_lev2_obs;
    y_norm = models(1).column_at_obs / mean_lev2_clean;
    
    above_thr = isobe.lev2 >= threshold_lev2;
    create_scatter_plot(x_norm, y_norm, valid_clean_col, above_thr, basin, ...
        basin_names, basin_colors, grey_color, ...
        sprintf('Column (Normalized): Clean (R=%.3f, slope=%.2f)', R_clean_col, P_clean_col(1)), ...
        'Isobe Lev2 / mean', 'Model Clean / mean');
end

subplot(1,3,2);
if sum(valid_bio_col) > 0
    % Normalize by global mean
    x_norm = isobe.lev2 / mean_lev2_obs;
    y_norm = models(2).column_at_obs / mean_lev2_bio;
    
    above_thr = isobe.lev2 >= threshold_lev2;
    create_scatter_plot(x_norm, y_norm, valid_bio_col, above_thr, basin, ...
        basin_names, basin_colors, grey_color, ...
        sprintf('Column (Normalized): Biofouling (R=%.3f, slope=%.2f)', R_bio_col, P_bio_col(1)), ...
        'Isobe Lev2 / mean', 'Model Biofouling / mean');
end

subplot(1,3,3);
if sum(valid_cygnss) > 0
    % Normalize by global mean
    x_norm = isobe.lev2 / mean_lev2_obs;
    y_norm = cygnss.at_obs / mean_lev2_cygnss;
    
    above_thr = isobe.lev2 >= threshold_lev2;
    create_scatter_plot(x_norm, y_norm, valid_cygnss, above_thr, basin, ...
        basin_names, basin_colors, grey_color, ...
        sprintf('Column (Normalized): CYGNSS (R=%.3f, slope=%.2f)', R_cygnss, P_cygnss(1)), ...
        'Isobe Lev2 / mean', 'CYGNSS / mean');
end

saveas(gcf, 'scatter_column_basins_normalized.png');
savefig('scatter_column_basins_normalized.fig');

%% ==================== SAVE RESULTS ====================
results = struct();
results.surface.clean.R = R_clean_surf;
results.surface.clean.slope = P_clean_surf(1);
results.surface.clean.intercept = P_clean_surf(2);
results.surface.clean.N = sum(valid_clean_surf);

results.surface.biofouling.R = R_bio_surf;
results.surface.biofouling.slope = P_bio_surf(1);
results.surface.biofouling.intercept = P_bio_surf(2);
results.surface.biofouling.N = sum(valid_bio_surf);

results.column.clean.R = R_clean_col;
results.column.clean.slope = P_clean_col(1);
results.column.clean.intercept = P_clean_col(2);
results.column.clean.N = sum(valid_clean_col);

results.column.biofouling.R = R_bio_col;
results.column.biofouling.slope = P_bio_col(1);
results.column.biofouling.intercept = P_bio_col(2);
results.column.biofouling.N = sum(valid_bio_col);

results.column.cygnss.R = R_cygnss;
results.column.cygnss.slope = P_cygnss(1);
results.column.cygnss.intercept = P_cygnss(2);
results.column.cygnss.N = sum(valid_cygnss);

results.basin = basin;
results.basin_names = basin_names;
results.threshold_lev1 = threshold_lev1;
results.threshold_lev2 = threshold_lev2;
results.local_max_lev1 = local_max_lev1;
results.local_max_lev2 = local_max_lev2;

% Save means too
results.means.lev1_obs = mean_lev1_obs;
results.means.lev1_clean = mean_lev1_clean;
results.means.lev1_bio = mean_lev1_bio;
results.means.lev2_obs = mean_lev2_obs;
results.means.lev2_clean = mean_lev2_clean;
results.means.lev2_bio = mean_lev2_bio;
results.means.lev2_cygnss = mean_lev2_cygnss;

save('correlation_results.mat', 'results');

fprintf('\n=== Results saved ===\n');
fprintf('Correlation results saved to correlation_results.mat\n');
fprintf('Scatter plots saved:\n');
fprintf('  - scatter_surface_basins.png/fig\n');
fprintf('  - scatter_column_basins.png/fig\n');
fprintf('  - scatter_surface_basins_normalized.png/fig\n');
fprintf('  - scatter_column_basins_normalized.png/fig\n');

%% ==================== SUMMARY TABLE ====================
fprintf('\n=== CORRELATION SUMMARY ===\n\n');

fprintf('%-25s | %8s | %8s | %8s | %6s\n', 'Comparison', 'R', 'Slope', 'Intercept', 'N');
fprintf('%s\n', repmat('-', 70, 1));
fprintf('%-25s | %8.4f | %8.4f | %8.4f | %6d\n', 'Surface: Clean', R_clean_surf, P_clean_surf(1), P_clean_surf(2), sum(valid_clean_surf));
fprintf('%-25s | %8.4f | %8.4f | %8.4f | %6d\n', 'Surface: Biofouling', R_bio_surf, P_bio_surf(1), P_bio_surf(2), sum(valid_bio_surf));
fprintf('%-25s | %8.4f | %8.4f | %8.4f | %6d\n', 'Column: Clean', R_clean_col, P_clean_col(1), P_clean_col(2), sum(valid_clean_col));
fprintf('%-25s | %8.4f | %8.4f | %8.4f | %6d\n', 'Column: Biofouling', R_bio_col, P_bio_col(1), P_bio_col(2), sum(valid_bio_col));
fprintf('%-25s | %8.4f | %8.4f | %8.4f | %6d\n', 'Column: CYGNSS', R_cygnss, P_cygnss(1), P_cygnss(2), sum(valid_cygnss));
fprintf('\n');

%% ==================== HELPER FUNCTION ====================
function create_scatter_plot(x_data, y_data, valid_mask, above_thr, basin_idx, basin_names, basin_colors, grey_color, title_str, xlabel_str, ylabel_str)
    % Extract valid data
    x_valid = x_data(valid_mask);
    y_valid = y_data(valid_mask);
    above_valid = above_thr(valid_mask);
    basin_valid = basin_idx(valid_mask);
    
    % Separate below/above threshold
    below = ~above_valid;
    above = above_valid;
    
    % 3D scatter with z-ordering (grey below, colored above)
    hold on
    
    % Layer 1: Below threshold points (grey, z=0)
    if any(below)
        scatter3(x_valid(below), y_valid(below), zeros(sum(below),1), ...
            15, grey_color, 'filled', 'MarkerFaceAlpha', 0.3, 'HandleVisibility', 'off');
    end
    
    % Layer 2: Above threshold points (colored by basin, z=1)
    for i = [6,7,4,5,3]
        bn = basin_names(i);
        in_basin = above & basin_valid == bn;
        
        if any(in_basin)
            color = basin_colors(char(bn));
            scatter3(x_valid(in_basin), y_valid(in_basin), ones(sum(in_basin),1), ...
                25, color, 'filled', 'MarkerFaceAlpha', 0.7, 'DisplayName', char(bn));
        end
    end
    
    % Add 1:1 line
    xymin = 1e-10;
    xymax = 1e5;
    common_lim = [ xymin , xymax ];
    % plot3([common_lim(1), common_lim(2)], [common_lim(1), common_lim(2)], [2, 2], ...
    %     'k--', 'LineWidth', 2, 'HandleVisibility', 'off');
    plot3([[common_lim(1),common_lim(2)], nan, [common_lim(1),common_lim(2)], nan, [common_lim(1),common_lim(2)]], ...
        [[common_lim(1),common_lim(2)], nan, 100*[common_lim(1),common_lim(2)], nan, 0.01*[common_lim(1),common_lim(2)]], ...
        [[2, 2], nan, [2, 2], nan, [2, 2]], ...
        'k--', 'LineWidth', 2, 'HandleVisibility', 'off');
    
    % Set properties
    set(gca, 'XScale', 'log', 'YScale', 'log');
    xlabel(xlabel_str);
    ylabel(ylabel_str);
    % title(title_str);
    grid on;
    view(2);  % 2D view from top
    legend('Location', 'best', 'FontSize', 8);
    axis([xymin,xymax,xymin,xymax]);
    hold off;
end


%% ==================== BASIN-WISE STANDARD DEVIATION PLOT ====================
fprintf('\n=== Creating Basin-wise Standard Deviation Plot ===\n');

% Define basins to analyze (exclude NorthCYGNSS and SouthCYGNSS)
analysis_basins = ["Indian", "NorthAtlantic", "NorthPacific", "SouthAtlantic", "SouthPacific"];

% Initialize storage for std dev values
std_lev1 = zeros(length(analysis_basins), 1);
std_lev2 = zeros(length(analysis_basins), 1);
std_clean = zeros(length(analysis_basins), 1);
std_bio = zeros(length(analysis_basins), 1);

% Calculate std dev for each basin (in log10 space)
for i = 1:length(analysis_basins)
    bn = analysis_basins(i);
    in_basin = basin == bn;
    
    % Lev1 (observation)
    data_lev1 = isobe.lev1(in_basin & isobe.valid_lev1);
    if ~isempty(data_lev1)
        std_lev1(i) = std(log10(data_lev1), 'omitnan');
    else
        std_lev1(i) = NaN;
    end
    
    % Lev2 (observation) 
    data_lev2 = isobe.lev2(in_basin & isobe.valid_lev2);
    if ~isempty(data_lev2)
        std_lev2(i) = std(log10(data_lev2), 'omitnan');
    else
        std_lev2(i) = NaN;
    end
    
    % Clean model (column-integrated to match Lev2)
    data_clean = models(1).column_at_obs(in_basin & valid_clean_col);
    if ~isempty(data_clean)
        std_clean(i) = std(log10(data_clean), 'omitnan');
    else
        std_clean(i) = NaN;
    end
    
    % Biofouling model (column-integrated to match Lev2)
    data_bio = models(2).column_at_obs(in_basin & valid_bio_col);
    if ~isempty(data_bio)
        std_bio(i) = std(log10(data_bio), 'omitnan');
    else
        std_bio(i) = NaN;
    end
    
    fprintf('  %s: Lev1=%.3f, Lev2=%.3f, Clean=%.3f, Bio=%.3f\n', ...
        bn, std_lev1(i), std_lev2(i), std_clean(i), std_bio(i));
end

% Create grouped bar chart
figure('Position', [100, 100, 900, 600]);

% Prepare data matrix (each row is a basin, columns are different datasets)
% You can choose which comparison to show:
% Option 1: Compare Lev1, Clean, Bio (surface-like)
% Option 2: Compare Lev2, Clean, Bio (column-integrated)

% Let's use Option 2 (column-integrated) as it's more comparable
% std_data = [std_lev2, std_clean, std_bio];

std_data = [std_lev1, std_clean, std_bio];

% Create grouped bar plot
x_pos = 1:length(analysis_basins);
bar_width = 0.25;

b = bar(x_pos, std_data);

% Set colors to match your image
b(1).FaceColor = [0.0 0.4 0.7];  % Blue for Lev2 (AOMI in your plot)
b(2).FaceColor = [0.8 0.3 0.1];  % Orange for Clean (non-Biofouling)
b(3).FaceColor = [0.9 0.7 0.1];  % Yellow for Biofouling

% Labels and formatting
set(gca, 'XTickLabel', analysis_basins, 'XTickLabelRotation', 45);
xlabel('Basin', 'FontSize', 16);
ylabel('\sigma', 'FontSize', 16);
ylim([0, 2]);
grid on;

% Legend
legend({'AOMI Lev1', '3D-CL-50', '3D-BF-50'}, 'Location', 'northwest', 'FontSize', 14);

% Save figure
saveas(gcf, 'basin_std_dev_comparison.png');
savefig('basin_std_dev_comparison.fig');

fprintf('Basin-wise std dev plot saved to basin_std_dev_comparison.png/fig\n');



