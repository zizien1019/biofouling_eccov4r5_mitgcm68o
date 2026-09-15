clear
clc

%%
datadir   = './bio/';
figuredir = './plots/';
label_var = 'PTRtave';
iterptr = 244800;       % ***
iteruvw = 244692;

%%

load('GEO_ecco.mat');
    XC(XC<0) = XC(XC<0) + 360;
load('XYZ_ecco.mat');
    xc_ecco(xc_ecco<0) = xc_ecco(xc_ecco<0) + 360;
Voc = RAC .* DRF .* hFacC;

tri_z = delaunay(XC,YC);

xq = tensorprod(XC, ones(50,1) );
yq = tensorprod(YC, ones(50,1) );
zq = tensorprod( ones(90,1170), RC(:) );

x_to_plot = 330;
px = (abs(x_to_plot-xq)<=0.5);
yt = yq(px);
zt = zq(px);
tri_x = delaunay(yt,zt);

streamdensity = 0.8;

%%

rho_0 = 900;
dA = 2.e9;
nA = 40;
A = [0, 0 : dA : dA*(nA-2)];
d_0_in_mum = 50;
r_0 = d_0_in_mum * 1e-6/2;
[A,r_0] = ndgrid(A,r_0);

Vbf = 2e-16 .* A * 4*pi .* r_0.^2 ;
g_per_part = (4*pi/3*r_0.^3*rho_0 + Vbf*0) * 1e3;

scale_color = 'log';

% ===== lat_scale =====
% stretch the latitude coordinate [0, 60] to [0, 60*lat_scale]。
% within function prep_stream.m, normalize, and then divide V_n by lat_scale,
% exaggerating the W-component.
% lat_scale = 1 gives zero exaggeration.
% lat_scale = 5 gives 5-times exaggeration of the w-component.
lat_scale  = 5;
lat_max    = 60 * lat_scale;
lat_reg_sc = linspace(0, lat_max, 150);
dep_reg    = linspace(-300, 0, 150);
[LAT_reg_sc, DEP_reg] = meshgrid(lat_reg_sc, dep_reg);

% set ticks of x-axis so they show the original latitude
% that they correspond to
lat_ticks_deg  = [0, 30, 60];
lat_ticks_sc   = lat_ticks_deg * lat_scale;
lat_ticklabels = {['0' char(176)], ['30' char(176) 'N'], ['60' char(176) 'N']};

%% tr_label = 1 : 120

for itime = 1 : length(iterptr)

    uvel = rdmds([datadir, 'uVeltave'], iteruvw(itime));
    vvel = rdmds([datadir, 'vVeltave'], iteruvw(itime));
    wvel = rdmds([datadir, 'wVeltave'], iteruvw(itime));

    for isize = 1 : length(d_0_in_mum)

        label_cln = num2ioLb((isize-1)*nA + 1);
        tr_cln  = rdmds([datadir, label_var, label_cln], iterptr(itime));
        tr_cln(tr_cln<0) = 0;
        tr_cln = tr_cln * g_per_part(1, isize);

        tr_tot = 0 * tr_cln;
        tr_inA = 0 * A(:,1);

        for iA = 2 : nA
            itr = (isize-1)*nA + iA;
            label_bio = num2ioLb(itr);
            tr_bio = rdmds([datadir, label_var, label_bio], iterptr(itime));
            tr_bio(tr_bio<0) = 0;
            tr_tot = tr_tot + tr_bio * g_per_part(iA, isize);
            tr_inA(iA) = sum(tr_bio.*Voc, 'all');
        end

        tr_cln(~maskc) = nan;
        tr_tot(~maskc) = nan;

        xflux_cln = uvel.*tr_cln.*hFacW;
        yflux_cln = vvel.*tr_cln.*hFacS;
        zflux_cln = wvel.*tr_cln;

        xflux_bio = uvel.*tr_tot.*hFacW;
        yflux_bio = vvel.*tr_tot.*hFacS;
        zflux_bio = wvel.*tr_tot;

        %% plot settings
        zmin      = -300;
        cmin_y    = 1e-8;
        cmax_y    = 1e+0;
        cmin_flux = 1e-10;
        cmax_flux = 1e-2;

        yt_vec_sc = yt(:) * lat_scale;
        zt_vec    = zt(:);

        %% ===================================================
        %  Interpolate + prepare normalised fields for streamslice
        %% ===================================================

        [V_cln_n, W_cln_n, ~] = prep_stream(yt_vec_sc, zt_vec, ...
            vvel(px), wvel(px), LAT_reg_sc, DEP_reg, lat_scale);
        [~, ~, MAG_cln] = prep_stream(yt_vec_sc, zt_vec, ...
            yflux_cln(px), zflux_cln(px), LAT_reg_sc, DEP_reg, lat_scale);

        [V_bio_n, W_bio_n, ~] = prep_stream(yt_vec_sc, zt_vec, ...
            vvel(px), wvel(px), LAT_reg_sc, DEP_reg, lat_scale);
        [~, ~, MAG_bio] = prep_stream(yt_vec_sc, zt_vec, ...
            yflux_bio(px), zflux_bio(px), LAT_reg_sc, DEP_reg, lat_scale);

        %% ===================================================
        %  Figure
        %% ===================================================
        figure(200 * itime + 10 * isize + 1)
        tiledlayout(2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');

        % ------------------------------------------------
        % Tile (a): clean concentration
        % ------------------------------------------------
        varp = tr_cln;
        varp(~maskc) = nan;

        nexttile
            trisurf(tri_x, yt, zt, varp(px), 'EdgeColor','none','FaceColor','flat');
            colorbar EastOutside
            title(colorbar, 'g m^{-3}')
            colormap(gca, crameri('batlow'));
            clim([cmin_y cmax_y])
            axis([0 60 zmin 0])
            box on
            xlabel(['Latitude (' char(176) ')' newline newline '(a)'])
            set(gca, 'xtick', lat_ticks_deg, 'xticklabel', lat_ticklabels)
            ylabel('Depth (m)')
            view(2)
            set(gca, 'ColorScale', 'log')

        % ------------------------------------------------
        % Tile (b): clean 2-D flux
        % ------------------------------------------------
        nexttile
            pcolor(LAT_reg_sc, DEP_reg, MAG_cln);
            shading flat
            hold on
            h_s = streamslice(LAT_reg_sc, DEP_reg, V_cln_n, W_cln_n, streamdensity);
            set(h_s, 'Color', 'w', 'LineWidth', 0.6)
            hold off
            cb = colorbar('eastoutside');
            title(cb, 'g m^{-2} s^{-1}')
            colormap(gca, crameri('batlow'));
            clim([cmin_flux cmax_flux])
            axis([0 lat_max zmin 0])
            box on
            xlabel(['Latitude (' char(176) ')' newline newline '(b)'])
            set(gca, 'xtick', lat_ticks_sc, 'xticklabel', lat_ticklabels)
            set(gca, 'ColorScale', 'log')
            ylabel('Depth (m)')

        % ------------------------------------------------
        % Tile (c): biofouled concentration
        % ------------------------------------------------
        varp = tr_tot;
        varp(~maskc) = nan;

        nexttile
            trisurf(tri_x, yt, zt, varp(px), 'EdgeColor','none','FaceColor','flat');
            colorbar EastOutside
            title(colorbar, 'g m^{-3}')
            colormap(gca, crameri('batlow'));
            clim([cmin_y cmax_y])
            axis([0 60 zmin 0])
            box on
            xlabel(['Latitude (' char(176) ')' newline newline '(c)'])
            set(gca, 'xtick', lat_ticks_deg, 'xticklabel', lat_ticklabels)
            ylabel('Depth (m)')
            view(2)
            set(gca, 'ColorScale', 'log')

        % ------------------------------------------------
        % Tile (d): biofouled 2-D flux
        % ------------------------------------------------
        nexttile
            pcolor(LAT_reg_sc, DEP_reg, MAG_bio);
            shading flat
            hold on
            h_s = streamslice(LAT_reg_sc, DEP_reg, V_bio_n, W_bio_n, streamdensity);
            set(h_s, 'Color', 'w', 'LineWidth', 0.6)
            hold off
            cb = colorbar('eastoutside');
            title(cb, 'g m^{-2} s^{-1}')
            colormap(gca, crameri('batlow'));
            clim([cmin_flux cmax_flux])
            axis([0 lat_max zmin 0])
            box on
            xlabel(['Latitude (' char(176) ')' newline newline '(d)'])
            set(gca, 'xtick', lat_ticks_sc, 'xticklabel', lat_ticklabels)
            set(gca, 'ColorScale', 'log')
            ylabel('Depth (m)')

        % ------------------------------------------------
        % Save
        % ------------------------------------------------
        set(gcf, 'position', [10 10 1000 500])

        size_label   = num2str(d_0_in_mum(isize));
        iter_label   = num2str(iterptr(itime));
        label_string = '000_000000';
        label_string(3-length(size_label)+1 : 3)       = size_label;
        label_string(end-length(iter_label)+1 : end)   = iter_label;
        saveas(gcf, [figuredir 'check_30W_fluxes_streamslice_' label_string '.png'])
        savefig([figuredir    'check_30W_fluxes_streamslice_' label_string '.fig'])

    end
end


%% =========================================================
%  Local functions
%% =========================================================

function [V_n, W_n, MAG] = prep_stream(yt_v, zt_v, Vraw, Wraw, LAT, DEP, lat_scale)
% Interpolate onto regular grid, fill NaNs, normalise, then exaggerate W.
% Step 1: normalise V and W together (preserves true direction).
% Step 2: divide V_n by lat_scale → shrinks horizontal component,
%         exaggerates vertical so streamlines show more vertical structure.
    V = griddata(yt_v, zt_v, Vraw(:), LAT, DEP, 'linear');
    W = griddata(yt_v, zt_v, Wraw(:), LAT, DEP, 'linear');
    V = fillmissing(fillmissing(V, 'linear', 1), 'linear', 2);
    W = fillmissing(fillmissing(W, 'linear', 1), 'linear', 2);
    MAG   = sqrt(V.^2 + W.^2);
    denom = MAG + eps;
    V_n   = (V ./ denom) / lat_scale;   % shrink V after normalising
    W_n   =  W ./ denom * 200;          % W untouched → relatively exaggerated
end
