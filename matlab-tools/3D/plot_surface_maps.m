% plot_surface_maps.m
% Generate surface plots for all datasets
%
% Requires: loaded_data.mat (from load_all_data.m)

clear
clc

%% Load data
fprintf('Loading data...\n');
load('loaded_data.mat');

% Setup
land = readgeotable("landareas.shp");

% Common color limits (log scale)
clim_surface_m3 = [1e-4, 1e2];     % # per m^3
clim_column_km2 = [1e-4, 1e2];       % # per km^2

fig_width = 800;
fig_height = 500;

%% ==================== SUMMARY FIGURE: All Surface Values ====================
fprintf('Creating summary figure (all surface values)...\n');

figure('Position', [100, 100, 1200, 800]);

valid_clean_surf = isobe.valid_lev1 & isfinite(models(1).surface_at_obs) & models(1).surface_at_obs > 0;
valid_bio_surf = isobe.valid_lev1 & isfinite(models(2).surface_at_obs) & models(2).surface_at_obs > 0;


mean_lev1_obs = 10^(mean(log10(isobe.lev1(isobe.valid_lev1)), 'omitnan'));
mean_clean = 10^(mean(log10(models(1).surface_at_obs(valid_clean_surf)), 'omitnan'));
mean_bio = 10^(mean(log10(models(2).surface_at_obs(valid_bio_surf)), 'omitnan'));


% Isobe Lev1
subplot(2,4,[2,3]);
newmap
geoplot(land, 'FaceColor', [0.9 0.9 0.9], 'EdgeColor', [0.7 0.7 0.7]);
hold on
valid = isobe.valid_lev1;
geoscatter(isobe.lat(valid), isobe.lon(valid), 20, isobe.lev1(valid) / mean_lev1_obs, 'filled', 'MarkerFaceAlpha', 0.4);
colormap(gca, load('imola.mat').imola);
cb = colorbar; title(cb, '# m^{-3}');
set(gca, 'ColorScale', 'log');
clim(clim_surface_m3);
% title('Isobe Lev1', 'FontSize', 12);

% Model Clean surface
subplot(2,4,[5,6]);
newmap
geoplot(land, 'FaceColor', [0.9 0.9 0.9], 'EdgeColor', [0.7 0.7 0.7]);
hold on
data = models(1).surface_at_obs;
valid = isobe.valid_lev1 & isfinite(data) & data > 0;
geoscatter(isobe.lat(valid), isobe.lon(valid), 20, data(valid) / mean_clean, 'filled', 'MarkerFaceAlpha', 0.4);
colormap(gca, load('imola.mat').imola);
cb = colorbar; title(cb, '# m^{-3}')
set(gca, 'ColorScale', 'log');
clim(clim_surface_m3);
% title('Model Clean (surface)', 'FontSize', 12);

% Model Biofouling surface
subplot(2,4,[7,8]);
newmap
geoplot(land, 'FaceColor', [0.9 0.9 0.9], 'EdgeColor', [0.7 0.7 0.7]);
hold on
data = models(2).surface_at_obs;
valid = isobe.valid_lev1 & isfinite(data) & data > 0;
geoscatter(isobe.lat(valid), isobe.lon(valid), 20, data(valid) / mean_bio, 'filled', 'MarkerFaceAlpha', 0.4);
colormap(gca, load('imola.mat').imola);
cb = colorbar; title(cb, '# m^{-3}')
set(gca, 'ColorScale', 'log');
clim(clim_surface_m3);
% title('Model Biofouling (surface)', 'FontSize', 12);

% sgtitle('Surface Concentration (# m^{-3})', 'FontSize', 14, 'FontWeight', 'bold');

saveas(gcf, 'summary_surface.png');
savefig('summary_surface.fig');

fprintf('Summary:\n');
fprintf('  - summary_surface.png/fig\n');
