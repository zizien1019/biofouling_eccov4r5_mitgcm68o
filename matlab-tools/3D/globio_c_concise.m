 set(groot, 'DefaultAxesFontSize', 12);
    set(groot, 'DefaultTextFontSize', 12);
    set(groot, 'DefaultAxesTitleFontSize', 12);

clear
clc

%%
datadir   = './bio/';
figuredir = './plots/';
label_var = 'PTRtave';
iter=[236880
      237600
      238320
      239040
      239760
      240480
      241200
      241920
      242640
      243360
      244080
      244800];       % ***

%%

load('GEO_ecco.mat');
    XC(XC<0) = XC(XC<0) + 360;
load('XYZ_ecco.mat');
    xc_ecco(xc_ecco<0) = xc_ecco(xc_ecco<0) + 360;
Voc = zeros(90,1170,50);
for x = 1 : 90
  for y = 1 : 1170
    for z = 1 : 50
      Voc(x,y,z) = RAC(x,y) * DRF(1,1,z);
    end 
  end
end

rho_0 = 900;
dA = 2.e9;
nA = 40;
A = [0, 0 : dA : dA*(nA-2)];
d_0_in_mum = [50];
r_0 = d_0_in_mum * 1e-6/2;
[A,r_0] = ndgrid(A,r_0);

Vbf = 2e-16 .* A * 4*pi .* r_0.^2 ;
g_per_part = (4*pi/3*r_0.^3*rho_0 + Vbf*0) * 1e3;
r_tot = ( (4*pi/3*r_0.^3 + Vbf) / (4*pi/3) ).^(1/3);
rho_tot = (4*pi/3*r_0.^3*rho_0 + Vbf*1388) ./ (4*pi/3*r_0.^3 + Vbf);

scale_color = 'log';

    for isize = 1 : length(d_0_in_mum)
        label_cln = num2ioLb((isize-1)*nA + 1);
        tr_cln  = rdmds([datadir, label_var, label_cln], iter);
        tr_cln  = mean(tr_cln, 4);
        tr_cln(tr_cln<0) = 0;
        tr_cln = tr_cln * g_per_part(1, isize);

        tr_tot = 0 * tr_cln;
        tr_inA = 0 * A(:,1);

        for iA = 2 : nA
            itr = (isize-1)*nA + iA;
            label_bio = num2ioLb(itr);
            tr_bio = rdmds([datadir, label_var, label_bio], iter);
            tr_bio  = mean(tr_bio, 4);
            tr_bio(tr_bio<0) = 0;
            tr_tot = tr_tot + tr_bio * g_per_part(iA, isize);
            tr_inA(iA) = sum(tr_bio.*Voc, 'all');
    
        end

        cln_10 = sum( tr_cln(:,:,1) .* Voc(:,:,1) , 'all');
        cln_100 = sum( tr_cln(:,:,1:10) .* Voc(:,:,1:10) , 'all');
        cln_inf = sum( tr_cln .* Voc , 'all');

        bio_10 = sum( tr_tot(:,:,1) .* Voc(:,:,1) , 'all');
        bio_100 = sum( tr_tot(:,:,1:10) .* Voc(:,:,1:10) , 'all');
        bio_inf = sum( tr_tot .* Voc , 'all');

        R1 = cln_10 / cln_inf - bio_10 / bio_inf;
        R2 = cln_100 / cln_inf - bio_100 / bio_inf;
        R3 = (bio_10 / bio_inf) / (cln_10 / cln_inf);
        R4 = (bio_100 / bio_inf) / (cln_100 / cln_inf);



        zmin = -1000;
        cmax_z = 1e0;
        cmin_z = 1e-6;
        cmin_x = 1e-6;
        cmax_x = 1e0;
        
        x_to_plot = 210.5;
        y_to_plot = 35.2;
        
        figure(100 + 10 * isize + 1)
        tiledlayout(2, 2, 'Padding', 'compact', 'TileSpacing', 'compact'); % Minimal margins

        varp = tr_cln;
        % subplot(2,2,1)
        nexttile
            tri = delaunay(XC,YC);
            varp(~maskc) = nan;
            h = trisurf(tri,XC,YC, varp(:,:,1), 'EdgeColor','none','FaceColor','flat');
            hold on
            xline(x_to_plot, 'w--')
            colorbar EastOutside
            title(colorbar, 'g m^{-3}')
            
            colormap(gca, crameri('batlow'));
            clim([cmin_z cmax_z])
            axis([0 360 -90 90])
            box on
            set(gca,'xtick',[0 90 180 270 360],...
                'xticklabel',{['0' char(176)], ['90' char(176) 'E'], ['180' char(176)], ['90' char(176) 'W'], ['0' char(176)]})
            set(gca,'ytick',[-90 -38 0 38 90],...
                'yticklabel',{['90' char(176) 'S'], ['38' char(176) 'S'], ['0' char(176)], ['38' char(176) 'N'], ['90' char(176) 'N']})
            xlabel(['Longitude (' char(176) ')' newline newline '(a)'])
            ylabel(['Latitude (' char(176) ')'])
            view(2)
            set(gca,'ColorScale', scale_color)

        nexttile
            xq = zeros(90,1170,50);
            for k = 1 : 50
                xq(:,:,k) = xc_ecco;
            end
            yq = zeros(90,1170,50);
            for k = 1 : 50
                yq(:,:,k) = yc_ecco;
            end
            zq = zeros(90,1170,50);
            for k = 1 : 90
                zq(k,1,:) = zc_ecco(1:50);
            end
            for k = 2 : 1170
                zq(:,k,:) = zq(:,1,:);
            end
            pplease = (abs(x_to_plot-xq)<=0.2);
            yt = yq(pplease);
            zt = zq(pplease);
            tri = delaunay(yt,zt);
            hp = trisurf(tri,yt,zt,varp(pplease), 'EdgeColor','none','FaceColor','flat');
            axis([-90 90 zmin 0])
            xlabel(['Latitude (' char(176) ')' newline newline '(b)'])
            set(gca,'xtick',[-90 -45 0 45 90],...
                'xticklabel',{['90' char(176) 'S'], ['45' char(176) 'S'], ['0' char(176)], ['45' char(176) 'N'], ['90' char(176) 'N']})
            ylabel('Depth (m)')
            colorbar EastOutside
            title(colorbar, 'g m^{-3}')
            
            colormap(gca, crameri('batlow'));
            clim([cmin_x cmax_x])
            view(2)
            set(gca,'ColorScale', scale_color)

        varp = tr_tot;
        nexttile
            tri = delaunay(XC,YC);
            varp(~maskc) = nan;
            h = trisurf(tri,XC,YC, varp(:,:,1), 'EdgeColor','none','FaceColor','flat');
            hold on
            xline(x_to_plot, 'w--')
            colorbar EastOutside
            title(colorbar, 'g m^{-3}')
            
            colormap(gca, crameri('batlow'));
            clim([cmin_z cmax_z])
            axis([0 360 -90 90])
            box on
            set(gca,'xtick',[0 90 180 270 360],...
                'xticklabel',{['0' char(176)], ['90' char(176) 'E'], ['180' char(176)], ['90' char(176) 'W'], ['0' char(176)]})
            set(gca,'ytick',[-90 -38 0 38 90],...
                'yticklabel',{['90' char(176) 'S'], ['38' char(176) 'S'], ['0' char(176)], ['38' char(176) 'N'], ['90' char(176) 'N']})
            xlabel(['Longitude (' char(176) ')' newline newline '(c)'])
            ylabel(['Latitude (' char(176) ')'])
            view(2)
            set(gca,'ColorScale', scale_color)

        nexttile
            xq = zeros(90,1170,50);
            for k = 1 : 50
                xq(:,:,k) = xc_ecco;
            end
            yq = zeros(90,1170,50);
            for k = 1 : 50
                yq(:,:,k) = yc_ecco;
            end
            zq = zeros(90,1170,50);
            for k = 1 : 90
                zq(k,1,:) = zc_ecco(1:50);
            end
            for k = 2 : 1170
                zq(:,k,:) = zq(:,1,:);
            end
            pplease = (abs(x_to_plot-xq)<=0.2);
            yt = yq(pplease);
            zt = zq(pplease);
            tri = delaunay(yt,zt);
            hp = trisurf(tri,yt,zt,varp(pplease), 'EdgeColor','none','FaceColor','flat');
            axis([-90 90 zmin 0])
            xlabel(['Latitude (' char(176) ')' newline newline '(d)'])
            set(gca,'xtick',[-90 -45 0 45 90],...
                'xticklabel',{['90' char(176) 'S'], ['45' char(176) 'S'], ['0' char(176)], ['45' char(176) 'N'], ['90' char(176) 'N']})
            ylabel('Depth (m)')
            colorbar EastOutside
            title(colorbar, 'g m^{-3}')
            
            colormap(gca, crameri('batlow'));
            clim([cmin_x cmax_x])
            view(2)
            set(gca,'ColorScale', scale_color)

            x0=10;
            y0=10;
            width=1200;
            height=700;
            set(gcf,'position',[x0,y0,width,height])
            size_label = num2str(d_0_in_mum(isize));
            iter_label = num2str(iter(end));
            label_string = '000_000000';
            label_string(3-length(size_label)+1: 3) = size_label;
            label_string(end-length(iter_label)+1:end) = iter_label;
            saveas(gcf, [figuredir 'check_tot_' label_string '.png'])
            savefig([figuredir 'check_tot_' label_string '.fig'])





        figure()
            subplot(1,3,1)
            h = bar(A(2:end,1), tr_inA(2:end)*100./sum(tr_inA), 1);
            hold on
            grid on
            xlabel(['Attachment density (# m^{-2})' newline newline '(a)'])
            ylabel('Particles fraction (%)')

            subplot(1,3,2)
            x = rho_tot(2:end,1);
            y = tr_inA(2:end)*100./sum(tr_inA);
            
            % compute bin width
            edges = [ x(1:end); ...
                     x(end) + (x(end)-x(end-1))];
            dx_orig = diff(edges);
            
            % compute density in bins
            density = y ./ dx_orig;
            
            % evenly resample
            N = 40;
            x_uniform = linspace(min(x), max(x), N)';
            density_uniform = interp1(x, density, x_uniform, 'linear');
            
            % switch back to percentage & normalize
            dx_new = x_uniform(2) - x_uniform(1);
            y_uniform = density_uniform * dx_new;
            y_uniform = y_uniform / sum(y_uniform) * 100;
            
            h = bar(x_uniform, y_uniform, 1);
            hold on
            grid on
            xlabel(['Particle effective density (kg m^{-3})' newline newline '(b)'])
            ylabel('Particles fraction (%)')

            subplot(1,3,3)
            prof_cln = tensorprod(tr_cln, RAC, [1,2]);
            prof_bio = tensorprod(tr_tot, RAC, [1,2]);
            h = plot(prof_cln,zc_ecco, prof_bio,zc_ecco, 'LineWidth',2);
            legend('Clean', 'Biofouling', 'location','best')
            xlabel(['Horizontally integrated concentration (g m^{-1})' newline newline '(c)'])
            xscale('log')
            ylabel('Depth (m)')
            grid on
            axis([1e-5 1e15 -1000 0])
            x0=10;
            y0=10;
            width=1500;
            height=300;
            set(gcf,'position',[x0,y0,width,height])
            size_label = num2str(d_0_in_mum(isize));
            iter_label = num2str(iter(end));
            label_string = '000_000000';
            label_string(3-length(size_label)+1: 3) = size_label;
            label_string(end-length(iter_label)+1:end) = iter_label;
            saveas(gcf, [figuredir 'check_Az_' label_string '.png'])
            savefig([figuredir 'check_Az_' label_string '.fig'])


    end

