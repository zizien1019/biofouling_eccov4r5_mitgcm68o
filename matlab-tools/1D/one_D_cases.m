clear
clc

rho_0_list = 900;
Ndays_list = 50;
dA_list = 2e9;
d_0_in_mum_list = [1 3 10 30 50];

bias = zeros( length(d_0_in_mum_list), length(rho_0_list) );

%%


for indrho = 1
    for indd_0 = 5


rho_0 = rho_0_list(indrho);
d_0_in_mum = d_0_in_mum_list(indd_0);

r_0_in_mum = d_0_in_mum/2;
Nz = 40;
dz = 10;    dz = -abs(dz);
NA = 25;
dA = dA_list(indrho);
Source = 1;
Advect = 1;
Diffuse = 1;
React = 1;
Ndays = Ndays_list(indrho);

Lz = Nz * dz;
z_c = dz/2 : dz : Lz-dz/2;   z_c = z_c(:);

A = linspace(0, NA*dA-dA, NA);
A_b = linspace(-dA/2, NA*dA-dA/2, NA+1);


% parameter space
r_0 = r_0_in_mum * 1e-6;
Vbf = 2e-16 * A * 4*pi * r_0^2 ;
r_tot = ( (r_0^3) + Vbf*3/4/pi ).^(1/3);
rho_tot = (r_0^3*rho_0 + Vbf*3/4/pi*1388) ./ ((r_0^3) + Vbf*3/4/pi);
g_per_part = rho_0 * 4/3*pi*r_0.^3;

% initial conditions

% Baseline: unity of all clean particles at surface
IC_clean = zeros(Nz, 2);

% unity of all clean particles at surface
IC_bio = zeros(Nz, NA);

tspan = 0: 3600: Ndays*86400;

Region = 1;

[T,S,rho_w_c,K,Chla,A_A,mu] = diagnose(rho_0,r_0_in_mum, dz,Nz,dA,NA,Region);

[~,tr_kpp] = ode23(@(t,tr) biofouling(t,tr, rho_0,r_0_in_mum, dz,Nz,0,2, ...
    Source,Advect,Diffuse,~React,Region), tspan, IC_clean(:));

[~,tr_kpp_bio] = ode23(@(t,tr) biofouling(t,tr, rho_0,r_0_in_mum, dz,Nz,dA,NA, ...
    Source,Advect,Diffuse,React,Region), tspan, IC_bio(:));






%%

figure(101)

% v - video writer object
% v = VideoWriter('./levy_summer.mp4','MPEG-4');
% v.FrameRate = 20;
% 
del_i = 1;

video_index = 1 : 6 : length(tspan);
video_Length = length(video_index);

clear M
M(video_Length) = struct('cdata',[],'colormap',[]);
% for i = 1 : video_Length
for i = video_Length

    figure(101)
    clf
    
    trpl = tr_kpp(video_index(i), :);
    trpl_kpp = reshape(trpl, [Nz,2]);
    trpl_kpp = sum(trpl_kpp, 2);
    trpl = tr_kpp_bio(video_index(i), :);
    trpl_kpp_bio = reshape(trpl, [Nz,NA]);
    trpl_kpp_bio = sum(trpl_kpp_bio, 2);

    ax1 = subplot(2,3,1);
    plot(ax1, trpl_kpp * g_per_part, z_c, 'LineWidth', 2)
    hold on
    grid on
    plot(ax1, trpl_kpp_bio * g_per_part, z_c, '-.','LineWidth', 2)
    yline(-80,'--','LineWidth', 2)

    % choose one between two:
    
    % for Calbet: q=0 at 20 m
    yline(-20,'-.','LineWidth', 2)

    % for Levy: q=0 at 30 m
    % yline(-30,'-.','LineWidth', 2)

    legend(ax1, 'Biofouling OFF', 'Biofouling ON', 'MLD', 'q=0', 'Location', 'southeast')
    set(ax1, 'XScale', 'log')
    xlim(ax1, [5e-6 1])
    ylim(ax1, [Lz 0])
    xlabel(ax1, ['Total concentration (g m^{-3})' newline newline '(a)'])
    ylabel(ax1, 'z (m)')

    trpl = tr_kpp(video_index(i), :);
    trpl_kpp = reshape(trpl, [Nz,2]);
    trpl_kpp = sum(trpl_kpp, 2);
    trpl = tr_kpp_bio(video_index(i), :);
    trpl_kpp_bio = reshape(trpl, [Nz,NA]);

    ax3 = subplot(2,3,[2 3]);
    pcolor(ax3, A, z_c, trpl_kpp_bio * g_per_part);
    shading interp
    set(ax3, 'ColorScale', 'log')
    clim(ax3, [5e-6 1])
    colormap(gca, crameri('batlow'));
    cb = colorbar(ax3);
    title(cb, 'g m^{-3}')
    xlabel(ax3, ['Attachment density (# m^{-2})' newline newline '(b)'])
    set(ax3, 'YDir', 'normal')
    xlim(ax3, [0 A(end)])
    ylim(ax3, [Lz 0])
    
    set(gcf, 'Position', [10 10 900 1400])
    set(findall(gcf,'-property','FontSize'),'FontSize',12)
    set(findall(gcf,'-property','FontWeight'),'FontWeight','normal')
    
    M(i) = getframe(gcf);
end

% save video
% open(v)
% writeVideo(v,M(2:end))
% close(v)
drawnow
pos1 = get(ax1, 'Position');
pos3 = get(ax3, 'Position');
set(ax3, 'Position', [pos3(1), pos1(2), pos3(3), pos1(4)])


% choose one between two:

saveas(gcf, './calbet_winter.png')
savefig('./calbet_winter.fig')

% saveas(gcf, './levy_winter.png')
% savefig('./levy_winter.fig')

%%

    end
end




%% %% %% %% tendency function accounting for biofouling 

function [g] = biofouling(t,tr, rho_0,r_0_in_mum, dz,Nz,dA,NA, Source,Advect,Diffuse,React,Region)
    tr = reshape(tr, [Nz,NA]);

    % Temperature
        p = 2;
        zc = -300;
        % Tsurf = 32;
        Tsurf = 25;
        Tbot = 1.5;
    % salinity
        [c1, c2, c3, c4, c5, c6, Sfix] = deal(9.9979979767E-17, ...
        1.0536246487E-12, ...
        3.9968286066E-09, ...
        6.5411526250E-06, ...
        4.1954014008E-03, ...
        3.5172984035E+01, 34.6);
        zfix = -1000;
    % Chla
        Chla_surf = 0.05;
        Chla_base = 0.151;
        C_b = 0.533;
        s = 1.72E-3;
        Cmax = 1.194;
        zmax = 92.01;
        delz = 43.46;
        % 'Hi1'

    % 
    r_0 = r_0_in_mum * 1e-6;
    
    dz = - abs(dz);
    Lz = Nz * dz;

    A = linspace(0, NA*dA-dA, NA);
    A_b = linspace(-dA/2, NA*dA-dA/2, NA+1);
    
    % variables allocated at cell centers
    z_c = dz/2 : dz : Lz-dz/2;   z_c = z_c(:);
    
% profiles
% temperature
    T = Tsurf + (Tbot-Tsurf)*z_c.^p./(z_c.^p+(zc)^p);
% salinity
    S = c1*z_c.^5 + c2*z_c.^4 + c3*z_c.^3 + c4*z_c.^2 + c5*z_c + c6;
    S(z_c<zfix) = Sfix;
% water density
    [a1,a2,a3,a4,a5, b1,b2,b3,b4,b5] = deal( ...
        9.999E2, 2.034E-2, -6.162E-3, 2.261E-5, -4.657E-8, ...
        8.020E2, -2.001, 1.677E-2, -3.060E-5, -1.613E-5);
    rho_w_c = a1 + a2*T + a3*T.^2 + a4*T.^3 + a5*T.^4 ...
        + b1*(S/1000) + b2*(S/1000).*T + b3*(S/1000).*T.^2 + b4*(S/1000).*T.^3 + b5.*(S/1000).^2.*T.^2;
    rho_w_b = ([rho_w_c; rho_w_c(end)] + [rho_w_c(1); rho_w_c]) / 2;

% water dynamic viscosity
    mu_c = 4.2844e-5 + 1./(0.156*(T+64.993).^2-91.296);
    multiplier = 1 + (1.541+1.998e-2*T-9.52e-5*T.^2).*(S/1000) ...
        + (7.974-7.561e-2*T+4.724e-4*T.^2).*(S/1000).^2;
    mu_c = mu_c .* multiplier;
    mu_b = ([mu_c; mu_c(end)] + [mu_c(1); mu_c]) / 2;
% Chl-a
    Chla = Chla_base * ( ...
        C_b - s*abs(z_c) + Cmax*exp(-((z_c+zmax)/delz).^2) ...
        );
    Chla(abs(z_c)>99.9)=0;
% magnitude of radiation
    I_mag = 1.2E8 * exp(-(0.2+0.02*Chla).*abs(z_c));

% species specific

    Vbf = 2e-16 * A * 4*pi * r_0^2 ;
    r_tot = ( (r_0^3) + Vbf*3/4/pi ).^(1/3);
    rho_tot = (r_0^3*rho_0 + Vbf*3/4/pi*1388) ./ ((r_0^3) + Vbf*3/4/pi);
    

% variables allocated at z-boundaries

    z_b = 0 : dz : Lz;   z_b = z_b(:);
    w_r_b = (rho_w_b-rho_tot) * 9.81 .* (2*r_tot).^2 / 18 ./ mu_b;

    % diffusivity: KPP
        % Seasonal MLD
        h = -80;
        sigma = z_b / h;
        u_star = sqrt( 0.2 / rho_w_b(1) );
        L = u_star^3 / 0.4 / (6.3e-8);
        phi = 1 - 5 * z_b / L;
        K = -h * 0.4 * u_star ./ phi .* sigma .* (1-sigma).^2;
        % K(z_b<=h) = min( K((z_b>h)&(z_b<dz)) ) / 2;
        K(z_b<=h) = 0.0002;

    flux_z = zeros(Nz+1, NA);
    tr_proj = zeros(Nz+1, NA);
    dtr_dz = zeros(Nz+1, NA);

% variables allocated at A-boundaries

    flux_A = zeros(Nz, NA+1);
    tr_projA = zeros(Nz, NA+1);

    % initiatialize tendency
    g_n = zeros(Nz, NA);

    if Source % release clean particles at surface
        g_n(1,1) = g_n(1,1) + 1e4;
    end
    

    % advection-diffusion flux in each species
    if (Advect||Diffuse)
        for sA = 1 : NA
            for i = 1 : Nz-1
                if (w_r_b(i+1,sA) < 0)
                    tr_proj(i+1,sA) = 1/2 * (tr(i,sA) + tr(i,sA));
                else
                    tr_proj(i+1,sA) = 1/2 * (tr(i+1,sA) + tr(i+1,sA));
                end
                dtr_dz(i+1,sA) = 1/abs(dz) * (tr(i,sA) - tr(i+1,sA));

                % advective flux
                if Advect
                    flux_z(i+1,sA) =  flux_z(i+1,sA) ...
                        + tr_proj(i+1,sA) * (w_r_b(i+1,sA));
                end
                % diffusive flux
                if Diffuse
                    flux_z(i+1,sA) =  flux_z(i+1,sA) ...
                        - K(i+1) * dtr_dz(i+1,sA);
                end
            end
            for i = 1 : Nz
                g_n(i,sA) = g_n(i,sA) - (flux_z(i,sA) - flux_z(i+1,sA)) / abs(dz);
            end
        end
    end


    % reaction step
    if React
        A_b = linspace(-dA/2, NA*dA-dA/2, NA+1);
        dAdt_b = zeros(Nz,NA+1);
        % species specific
        Vbf_b = 2e-16 * A_b * 4*pi * r_0^2 ;
        r_tot_b = ( (r_0^3) + Vbf_b*3/4/pi ).^(1/3);
        rho_tot_b = (r_0^3*rho_0 + Vbf_b*3/4/pi*1388) ./ ((r_0^3) + Vbf_b*3/4/pi);

        for sA = 2 : NA
        % encounter kernel rate
            k = 1.3806e-23;
            r_A = 3.6e-6;
            Dpl = k * (T+273.16) ./ (6 * pi * mu_c * r_tot(sA));
            D_A = k * (T+273.16) ./ (6 * pi * mu_c * r_A);
            w_r_c = abs(rho_tot(sA)-rho_w_c) * 9.81 .* (2*r_tot(sA))^2 / 18 ./ mu_c;
            beta = 4*pi*(Dpl+D_A)*(r_tot(sA)+r_A) ...
                 + 1/2*pi*r_tot(sA).^2*w_r_c ...
                 + 1.3*(1.7e5/86400)*(r_tot(sA)+r_A).^3;
        % ambient algae concentration
            I = I_mag * cos(2*pi*t/86400);
            I(I<0) = 0;
            Chla_by_C = 0.003 + 0.0154*exp(0.05*T-0.059*I/1e6); %(1/1)
            A_A = Chla ./ Chla_by_C / (2726e-9);  % (mg/m^3)/(mg/#cell) = (#cell/m^3)
        % optimal growth rate in (1/day)
            mu_opt = 1.85 * I/86400 ./ (I/86400 + 1.85/0.12);
        % temperature influence
            Tmax = 33.3;
            Topt = 26.7;
            Tmin = -0.2;
            phi = (T-Tmax).*(T-Tmin).^2 ./ ( ...
                (Topt-Tmin) * ( ...
                    (Topt-Tmin) * (T - Topt) ...
                   -(Topt-Tmax)*(Topt+Tmin - 2*T) ...
                    ) ...
                );
            mu = mu_opt .* phi;
            mu(T>Tmax)=0;   mu(T<Tmin)=0;
            
            % choose one between two:

            % levy
            % dAdt_b(:,sA) = beta.*A_A/(4*pi*r_0^2) ...
            %      + mu/86400 * A(sA) - 0.05/86400 * A(sA) ...
            %      - 1.88.^(T/10-2) * 0.06/86400 * A(sA);
            % % calbet
            dAdt_b(:,sA) = beta.*A_A/(4*pi*r_0^2) ...
                 + mu/86400 * A(sA) - 0.39/86400 * A(sA) ...
                 - 2.^(T/10-2) * 0.1/86400 * A(sA);
        end
    
        for sA = 1 : NA-1
            for i = 1 : Nz
                if (dAdt_b(i,sA+1) > 0)
                    tr_projA(i,sA+1) = 1/2 * (tr(i,sA) + tr(i,sA));
                else
                    tr_projA(i,sA+1) = 1/2 * (tr(i,sA+1) + tr(i,sA+1));
                end
    
                % reactive flux
                flux_A(i,sA+1) =  tr_projA(i,sA+1) * (dAdt_b(i,sA+1));
            end
        end
        for sA = 1 : NA
            for i = 1 : Nz
                g_n(i,sA) = g_n(i,sA) - (flux_A(i,sA+1) - flux_A(i,sA)) / abs(dA);
            end
        end
    end
    g = g_n(:);
end

function [T,S,rho_w_c,K,Chla,A_A,mu] = diagnose(rho_0,r_0_in_mum, dz,Nz,dA,NA,Region)

    % Temperature
        p = 2;
        zc = -300;
        Tsurf = 32;
        Tbot = 1.5;
    % salinity
        [c1, c2, c3, c4, c5, c6, Sfix] = deal(9.9979979767E-17, ...
        1.0536246487E-12, ...
        3.9968286066E-09, ...
        6.5411526250E-06, ...
        4.1954014008E-03, ...
        3.5172984035E+01, 34.6);
        zfix = -1000;
    % Chla
        Chla_surf = 0.05;
        Chla_base = 0.151;
        C_b = 0.533;
        s = 1.72E-3;
        Cmax = 1.194;
        zmax = 92.01;
        delz = 43.46;
        % 'Hi1'

    r_0 = r_0_in_mum * 1e-6;
    
    dz = - abs(dz);
    Lz = Nz * dz;

    A = linspace(0, NA*dA-dA, NA);
    A_b = linspace(-dA/2, NA*dA-dA/2, NA+1);
    
    % variables allocated at cell centers
    z_c = dz/2 : dz : Lz-dz/2;   z_c = z_c(:);
    
% profiles
% temperature
    T = Tsurf + (Tbot-Tsurf)*z_c.^p./(z_c.^p+(zc)^p);
% salinity
    S = c1*z_c.^5 + c2*z_c.^4 + c3*z_c.^3 + c4*z_c.^2 + c5*z_c + c6;
    S(z_c<zfix) = Sfix;
% water density
    [a1,a2,a3,a4,a5, b1,b2,b3,b4,b5] = deal( ...
        9.999E2, 2.034E-2, -6.162E-3, 2.261E-5, -4.657E-8, ...
        8.020E2, -2.001, 1.677E-2, -3.060E-5, -1.613E-5);
    rho_w_c = a1 + a2*T + a3*T.^2 + a4*T.^3 + a5*T.^4 ...
        + b1*(S/1000) + b2*(S/1000).*T + b3*(S/1000).*T.^2 + b4*(S/1000).*T.^3 + b5.*(S/1000).^2.*T.^2;
    rho_w_b = ([rho_w_c; rho_w_c(end)] + [rho_w_c(1); rho_w_c]) / 2;

% water dynamic viscosity
    mu_c = 4.2844e-5 + 1./(0.156*(T+64.993).^2-91.296);
    multiplier = 1 + (1.541+1.998e-2*T-9.52e-5*T.^2).*(S/1000) ...
        + (7.974-7.561e-2*T+4.724e-4*T.^2).*(S/1000).^2;
    mu_c = mu_c .* multiplier;
    mu_b = ([mu_c; mu_c(end)] + [mu_c(1); mu_c]) / 2;
% Chl-a
    Chla = Chla_base * ( ...
        C_b - s*abs(z_c) + Cmax*exp(-((z_c+zmax)/delz).^2) ...
        );
    Chla(abs(z_c)>99.9)=0;
% magnitude of radiation
    I_mag = 1.2E8 * exp((0.2+0.02*Chla).*z_c);

% species specific

    Vbf = 2e-16 * A * 4*pi * r_0^2 ;
    r_tot = ( (r_0^3) + Vbf*3/4/pi ).^(1/3);
    rho_tot = (r_0^3*rho_0 + Vbf*3/4/pi*1388) ./ ((r_0^3) + Vbf*3/4/pi);
    
% variables allocated at z-boundaries

    z_b = 0 : dz : Lz;   z_b = z_b(:);
    w_r_b = (rho_w_b-rho_tot) * 9.81 .* (2*r_tot).^2 / 18 ./ mu_b;

    % diffusivity: KPP
        % Seasonal MLD
        h = -80;
        sigma = z_b / h;
        u_star = sqrt( 0.2 / rho_w_b(1) );
        L = u_star^3 / 0.4 / (6.3e-8);
        phi = 1 - 5 * z_b / L;
        K = -h * 0.4 * u_star ./ phi .* sigma .* (1-sigma).^2;
        K(z_b<=h) = 0.0002;

        % ambient algae concentration
            I = I_mag;
            I(I<0) = 0;
            Chla_by_C = 0.003 + 0.0154*exp(0.05*T-0.059*I/1e6); %(1/1)
            A_A = Chla ./ Chla_by_C / (2726e-9);  % (mg/m^3)/(mg/#cell) = (#cell/m^3)
        % optimal growth rate in (1/day)
            mu_opt = 1.85 * I/86400 ./ (I/86400 + 1.85/0.12);
        % temperature influence
            Tmax = 33.3;
            Topt = 26.7;
            Tmin = -0.2;
            phi = (T-Tmax).*(T-Tmin).^2 ./ ( ...
                (Topt-Tmin) * ( ...
                    (Topt-Tmin) * (T - Topt) ...
                   -(Topt-Tmax)*(Topt+Tmin - 2*T) ...
                    ) ...
                );
            mu = mu_opt .* phi;
            mu(T>Tmax)=0;   mu(T<Tmin)=0;
 
end
        
        

