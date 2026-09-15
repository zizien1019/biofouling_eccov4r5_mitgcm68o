% load_all_data.m
% Complete data loading script for Isobe validation analysis
%
% Data sources:
% 1. Isobe observations (Level 1 & 2)
% 2. CYGNSS satellite data
% 3. Model results (Clean + Biofouling)
%
% Units:
% - Isobe Lev1: # per m^3 (surface)
% - Isobe Lev2: # per km^2 (vertically integrated, wind-wave corrected)
% - CYGNSS: # per km^2 (surface)
% - Model surface: # per m^3
% - Model column: # per km^2 (vertically integrated)

clear
clc

%% ==================== PATHS ====================
isobe_file = 'isobe_Level012R1.mat';
cygnss_dir = '/Users/zengzien/Downloads/ECCO_V4r4_PODAAC/CYGNSS_L3_MICROPLASTIC_V3.2/';
model_dir = '/Users/zengzien/UMResearch/zien_paper_2_bio/data_and_code/bflg_eccov4r5_meta+grazing/bio';
grid_file = '/Users/zengzien/UMResearch/zien_paper_2_bio/data_and_code/bflg_eccov4r5_meta+grazing/GEO_ecco.mat';

%% ==================== OPTIONS ====================
opts = struct();
opts.cygnss_mode = 'yearly';  % 'yearly' or 'date'
opts.cygnss_target_date = datetime('2019-06-01');  % only used if mode='date'
opts.cygnss_time_window = 30;  % days, only used if mode='date'

% Model timesteps (monthly average, 12 months for yearly average)
opts.model_timesteps = 236880 : 720 : 244800;  % 12 monthly snapshots

%% ==================== LOAD ISOBE DATA ====================
fprintf('\n=== Loading Isobe Observations ===\n');

load(isobe_file);

isobe = struct();
isobe.lat = Level012R1.latitudedegreeNS;
isobe.lon = Level012R1.longitudedegreeEW;
isobe.lev1 = Level012R1.Level1piecesm3;      % # per m^3 (surface)
isobe.lev2 = Level012R1.Level2ppieceskm2;    % # per km^2 (vertically integrated)

% Filter: only positive concentrations
valid_lev1 = isfinite(isobe.lev1) & isobe.lev1 > 0;
valid_lev2 = isfinite(isobe.lev2) & isobe.lev2 > 0;

isobe.valid_lev1 = valid_lev1;
isobe.valid_lev2 = valid_lev2;

fprintf('Isobe data loaded:\n');
fprintf('  Total points: %d\n', length(isobe.lat));
fprintf('  Lev1 (surface) valid: %d\n', sum(valid_lev1));
fprintf('  Lev2 (column) valid: %d\n', sum(valid_lev2));
fprintf('  Lat range: [%.2f, %.2f]\n', min(isobe.lat), max(isobe.lat));
fprintf('  Lon range: [%.2f, %.2f]\n', min(isobe.lon), max(isobe.lon));

%% ==================== LOAD CYGNSS DATA ====================
fprintf('\n=== Loading CYGNSS Data ===\n');

if strcmp(opts.cygnss_mode, 'yearly')
    fprintf('Mode: Yearly average (all available data)\n');
    
    % Load all CYGNSS files
    cygnss_files = dir(fullfile(cygnss_dir, '*.nc'));
    
    if isempty(cygnss_files)
        error('No CYGNSS files found in %s', cygnss_dir);
    end
    
    fprintf('Found %d CYGNSS files\n', length(cygnss_files));
    
    % Initialize accumulators
    cygnss_sum = [];
    cygnss_count = [];
    cygnss_lat = [];
    cygnss_lon = [];
    
    for i = 1:length(cygnss_files)
        if mod(i, 50) == 0
            fprintf('  Processing file %d/%d\n', i, length(cygnss_files));
        end
        
        try
            filepath = fullfile(cygnss_dir, cygnss_files(i).name);
            
            % Read data
            if isempty(cygnss_lat)
                cygnss_lat = ncread(filepath, 'lat');
                cygnss_lon = ncread(filepath, 'lon');
                cygnss_lon(cygnss_lon>180) = cygnss_lon(cygnss_lon>180) - 360;
                [LON, LAT] = meshgrid(cygnss_lon, cygnss_lat);
            end
            
            conc = ncread(filepath, 'mp_concentration');  % # per km^2
            num_samples = ncread(filepath, 'num_mp_samples');
            
            % Only use valid data
            valid = isfinite(conc) & conc > 0 & num_samples >= 5;
            
            % Accumulate
            if isempty(cygnss_sum)
                cygnss_sum = zeros(size(conc));
                cygnss_count = zeros(size(conc));
            end
            
            cygnss_sum(valid) = cygnss_sum(valid) + conc(valid);
            cygnss_count(valid) = cygnss_count(valid) + 1;
            
        catch ME
            warning('Failed to read file %s: %s', cygnss_files(i).name, ME.message);
        end
    end
    
    % Calculate yearly average
    cygnss_avg = cygnss_sum ./ cygnss_count;
    cygnss_avg(cygnss_count == 0) = NaN;
    
    fprintf('CYGNSS yearly average computed\n');
    fprintf('  Valid cells: %d\n', sum(cygnss_count(:) > 0));
    
elseif strcmp(opts.cygnss_mode, 'date')
    fprintf('Mode: Specific date window\n');
    fprintf('  Target date: %s\n', datestr(opts.cygnss_target_date));
    fprintf('  Window: ±%d days\n', opts.cygnss_time_window);
    
    % Load CYGNSS data near target date
    date_min = opts.cygnss_target_date - days(opts.cygnss_time_window);
    date_max = opts.cygnss_target_date + days(opts.cygnss_time_window);
    
    cygnss_files = dir(fullfile(cygnss_dir, '*.nc'));
    
    % Initialize
    cygnss_sum = [];
    cygnss_count = [];
    cygnss_lat = [];
    cygnss_lon = [];
    
    for i = 1:length(cygnss_files)
        % Extract date from filename (format: cyg.ddmi.sYYYYMMDD-*.nc)
        fname = cygnss_files(i).name;
        date_str = regexp(fname, 's(\d{8})', 'tokens');
        
        if isempty(date_str)
            continue
        end
        
        file_date = datetime(date_str{1}{1}, 'InputFormat', 'yyyyMMdd');
        
        if file_date < date_min || file_date > date_max
            continue
        end
        
        try
            filepath = fullfile(cygnss_dir, cygnss_files(i).name);
            
            if isempty(cygnss_lat)
                cygnss_lat = ncread(filepath, 'lat');
                cygnss_lon = ncread(filepath, 'lon');
                cygnss_lon(cygnss_lon>180) = cygnss_lon(cygnss_lon>180) - 360;
            end
            
            conc = ncread(filepath, 'mp_concentration');
            num_samples = ncread(filepath, 'num_mp_samples');
            
            valid = isfinite(conc) & conc > 0 & num_samples >= 5;
            
            if isempty(cygnss_sum)
                cygnss_sum = zeros(size(conc));
                cygnss_count = zeros(size(conc));
            end
            
            cygnss_sum(valid) = cygnss_sum(valid) + conc(valid);
            cygnss_count(valid) = cygnss_count(valid) + 1;
            
        catch ME
            warning('Failed to read file %s: %s', cygnss_files(i).name, ME.message);
        end
    end
    
    cygnss_avg = cygnss_sum ./ cygnss_count;
    cygnss_avg(cygnss_count == 0) = NaN;
    
    fprintf('CYGNSS date-averaged computed\n');
    fprintf('  Valid cells: %d\n', sum(cygnss_count(:) > 0));
end

% Interpolate CYGNSS to observation points
fprintf('Interpolating CYGNSS to observation points...\n');
[LON_cyg, LAT_cyg] = meshgrid(cygnss_lon, cygnss_lat);

F_cygnss = scatteredInterpolant(LAT_cyg(:), LON_cyg(:), cygnss_avg(:), 'nearest', 'none');
cygnss_at_obs = F_cygnss(isobe.lat, isobe.lon);

cygnss = struct();
cygnss.lat_grid = cygnss_lat;
cygnss.lon_grid = cygnss_lon;
cygnss.concentration_grid = cygnss_avg;  % # per km^2
cygnss.at_obs = cygnss_at_obs;

fprintf('CYGNSS interpolation complete\n');
fprintf('  Valid at obs points: %d\n', sum(isfinite(cygnss_at_obs) & cygnss_at_obs > 0));

%% ==================== LOAD MODEL GRID ====================
fprintf('\n=== Loading Model Grid ===\n');

load(grid_file);

fprintf('Grid loaded: %d x %d x %d\n', size(XC, 1), size(XC, 2), length(RC));

% Calculate cell volumes (for vertical integration)
% Assuming uniform area per horizontal cell and using layer thicknesses
dz = DRF;  % layer thickness (negative, going down)
dz = abs(dz);

fprintf('Depth layers: %d\n', length(dz));
fprintf('Depth range: %.1f to %.1f m\n', RC(1), RC(end));

%% ==================== LOAD MODEL DATA ====================
fprintf('\n=== Loading Model Data ===\n');

% Model configuration
models = struct();
models(1).prefix = 'PTRtave01';
models(1).label = 'Clean';
models(1).tracers = 1;

models(2).prefix = arrayfun(@(n) sprintf('PTRtave%02d', n), 2:40, 'UniformOutput', false);
models(2).label = 'Biofouling';
models(2).tracers = 2:40;

n_timesteps = length(opts.model_timesteps);

for m = 1:length(models)
    fprintf('\n--- Model: %s ---\n', models(m).label);
    
    % Initialize accumulator
    model_sum_3d = [];
    
    % Loop over timesteps for yearly average
    for ts_idx = 1:n_timesteps
        timestep = opts.model_timesteps(ts_idx);
        fprintf('  Loading timestep %d/%d: %d\n', ts_idx, n_timesteps, timestep);
        
        % Initialize for this timestep
        model_conc_3d = [];
        
        % Load all tracers for this model
        if ischar(models(m).prefix)
            % Single tracer
            prefix_list = {models(m).prefix};
        else
            % Multiple tracers
            prefix_list = models(m).prefix;
        end
        
        for t = 1:length(prefix_list)
            try
                filepath = fullfile(model_dir, prefix_list{t});
                data_3d = rdmds(filepath, timestep);
                
                if isempty(model_conc_3d)
                    model_conc_3d = data_3d;
                else
                    model_conc_3d = model_conc_3d + data_3d;
                end
                
            catch ME
                warning('Failed to load %s at timestep %d: %s', ...
                    prefix_list{t}, timestep, ME.message);
            end
        end
        
        % Accumulate for yearly average
        if isempty(model_sum_3d)
            model_sum_3d = model_conc_3d;
        else
            model_sum_3d = model_sum_3d + model_conc_3d;
        end
    end
    
    % Calculate yearly average
    model_avg_3d = model_sum_3d / n_timesteps;
    
    fprintf('Yearly average computed: %d x %d x %d\n', size(model_avg_3d));
    
    % Extract surface (k=1)
    model_surface = squeeze(model_avg_3d(:,:,1));  % # per m^3
    
    % Calculate vertically integrated concentration
    % Sum over depth: conc(x,y,z) * dz(z) → # per m^2, then convert to # per km^2
    model_column = zeros(size(model_surface));
    
    for k = 1:length(dz)
        model_column = model_column + squeeze(model_avg_3d(:,:,k)) * dz(k);
    end
    
    model_column = model_column / 1e6;  % m^-2 to km^-2
    
    fprintf('Vertical integration complete\n');
    fprintf('  Surface range: [%.3e, %.3e] # per m^3\n', ...
        min(model_surface(:)), max(model_surface(:)));
    fprintf('  Column range: [%.3e, %.3e] # per km^2\n', ...
        min(model_column(:)), max(model_column(:)));
    
    % Interpolate to observation points
    fprintf('Interpolating to observation points...\n');
    
    F_surface = scatteredInterpolant(YC(:), XC(:), model_surface(:), 'natural', 'none');
    F_column = scatteredInterpolant(YC(:), XC(:), model_column(:), 'natural', 'none');
    
    surface_at_obs = F_surface(isobe.lat, isobe.lon);
    column_at_obs = F_column(isobe.lat, isobe.lon);
    
    fprintf('  Surface at obs: %d valid\n', sum(isfinite(surface_at_obs)));
    fprintf('  Column at obs: %d valid\n', sum(isfinite(column_at_obs)));
    
    % Store results
    models(m).surface_grid = model_surface;
    models(m).column_grid = model_column;
    models(m).surface_at_obs = surface_at_obs;
    models(m).column_at_obs = column_at_obs;
end

%% ==================== SAVE ALL DATA ====================
fprintf('\n=== Saving Results ===\n');

save('loaded_data.mat', 'isobe', 'cygnss', 'models', 'XC', 'YC', 'RC', 'opts', '-v7.3');

fprintf('All data saved to loaded_data.mat\n');

%% ==================== SUMMARY ====================
fprintf('\n=== Data Loading Summary ===\n');
fprintf('Isobe observations:\n');
fprintf('  Lev1 (surface): %d points\n', sum(isobe.valid_lev1));
fprintf('  Lev2 (column): %d points\n', sum(isobe.valid_lev2));
fprintf('\nCYGNSS:\n');
fprintf('  Mode: %s\n', opts.cygnss_mode);
fprintf('  At obs points: %d valid\n', sum(isfinite(cygnss.at_obs)));
fprintf('\nModel - Clean:\n');
fprintf('  Surface at obs: %d valid\n', sum(isfinite(models(1).surface_at_obs)));
fprintf('  Column at obs: %d valid\n', sum(isfinite(models(1).column_at_obs)));
fprintf('\nModel - Biofouling:\n');
fprintf('  Surface at obs: %d valid\n', sum(isfinite(models(2).surface_at_obs)));
fprintf('  Column at obs: %d valid\n', sum(isfinite(models(2).column_at_obs)));

fprintf('\n=== DONE ===\n');
