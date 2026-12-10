% Script to compare the ADV and ADCP velocities used for Reynolds
% averaging. The goal is to determine the relative magnitude and angle
% between the two measurements as a function of y-dist, flow direction, and
% flow strength.
%
% KJW
% 8 Dec 2026
clear

% save figures switch
save_figs = 0;

raw_dir = 'F:meltstake/data/raw';
proc_dir = 'F:meltstake/data/proc';
fig_dir = 'F:meltstake/figures/adv_adcp_burst_stats';

dep_num = 28;

ms_tbl = loadMSInfo(dep_num);
dep_name = ms_tbl.Folder{1};

% load
load(fullfile(raw_dir,dep_name,'adv/adv.mat'),'adv')
load(fullfile(raw_dir,dep_name,'adcp/adcp.mat'))
load(fullfile(proc_dir,dep_name,'adv/pck_edges.mat'))
load(fullfile(proc_dir,dep_name,'adv/svol_in_ocean.mat'))
vel_lp = load(fullfile(proc_dir,dep_name,'velocity_lowpass.mat'));
vel_lp.vel = vel_lp.vel_lowpass;
vel_lp = rmfield(vel_lp,'vel_lowpass');

% transform
adv = msADVTransform(adv,adcp.attitude,0,0);
adv.time = adv.time + seconds(1.6);

% burst average
adv = burstAverageADV(adv);
nburst = size(adv.time_avg,1);

% add boundary location
adv.boundary_location = interp1(edges.time+seconds(5),edges.boundary_location,adv.time_avg,'nearest');

% check if any measurements in ice
adv.idx_ocean = idx_ocean;
adv = burstAverageADV(adv,'idx_ocean');
adv.burst_in_ice = adv.idx_ocean_avg < 1;
adv = rmfield(adv,{'idx_ocean_n_avg','idx_ocean_avg','idx_ocean_std'});

% get rid of adv bursts outside of deployment window
idxt = adv.time_avg >= ms_tbl.Start & adv.time_avg <= ms_tbl.End;
adv.vel_ice_avg(~idxt,:) = nan;

%% mean velocity
% adv
U = adv.vel_ice_avg(:,1) + 1i*adv.vel_ice_avg(:,3);
U(adv.burst_in_ice) = nan;
Umag = abs(U);

% adcp, tau = 30(7)
tq = adv.time_avg+seconds(adv.burst_interval-5)/2; % aim for middle of ADV burst
U_adcp1 = interp1(vel_lp.time,vel_lp.vel(:,1,7),tq) + 1i*interp1(vel_lp.time,vel_lp.vel(:,3,7),tq);
U_adcp2 = nan*U;
for i = 1:nburst
    idxt = vel_lp.time >= adv.time_avg(i) & vel_lp.time <= adv.time_avg(i)+seconds(adv.burst_interval-5);
    U_adcp2(i) = mean(vel_lp.vel(idxt,1,1),'omitnan') + 1i*mean(vel_lp.vel(idxt,3,1),'omitnan');
end

% histogram
figure(1); clf
hold on
box on
bins = 0:.025:max(abs(U_adcp1));
histogram(abs(U),bins)
histogram(abs(U_adcp1),bins)
histogram(abs(U_adcp2),bins)
legend({'adv','adcp hanning','adcp boxcar'})
xlabel('U [m/s]')
title(strrep(dep_name,'_','\_'),'fontsize',11)

% scatter plot
pad = [.08 .08 .08 .15];
shift = [0 0];
fig = figure(2); clf
clear ax
for i = 3:-1:1
   ax(i) = axes(fig,'position',axgridpos(1,3,i,pad,shift));
   hold on
   box on
   plot(ax(i),1.5*[0 max(abs(U_adcp1))],1.5*[0 max(abs(U_adcp1))],'k-')
   xlim(ax(i),1.05*[0 max(abs(U_adcp1))])
   ylim(ax(i),1.05*[0 max(abs(U_adcp1))])
end
scatter(ax(1),abs(U_adcp1),Umag,6,'k','filled','o')
xlabel(ax(1),'|U_{adcp\_hann}| [m/s]'); ylabel(ax(1),'|U_{adv}| [m/s]')
scatter(ax(2),abs(U_adcp2),Umag,6,'k','filled','o')
xlabel(ax(2),'|U_{adcp\_boxcar}| [m/s]'); ylabel(ax(2),'|U_{adv}| [m/s]')
scatter(ax(3),abs(U_adcp1),abs(U_adcp2),6,'k','filled','o')
xlabel(ax(3),'|U_{adcp\_hann}| [m/s]'); ylabel(ax(3),'|U_{adcp\_boxcar}| [m/s]')
% super title
text(ax(2),0.5,1.1,strrep(dep_name,'_','\_'),'units','normalized',...
    'horizontalalignment','center','fontsize',11,'fontweight','bold')

%% relative angle
rel_angle = [angle(U./U_adcp1) angle(U./U_adcp2) angle(U_adcp2./U_adcp1)];
rel_angle_mean = mean(rel_angle,'omitnan');
rel_angle_med = median(rel_angle,'omitnan');

lbls = {'adv/adcp\_hann','adv/adcp\_boxcar','hann/boxcar'};
bins = -90:5:90;

pad = [.05 .08 .05 .18];
shift = [0 -.03];
fig = figure(3); clf
clear ax
for i = 3:-1:1
   ax(i) = axes(fig,'position',axgridpos(1,3,i,pad,shift));
   box on
   histogram(ax(i),rel_angle(:,i)*180/pi,bins)
   title(sprintf('angle(%s)',lbls{i}))
   text(ax(i),0.05,0.9,...
       {sprintf('mean: %.1f',round(rel_angle_mean(i)*180/pi,1)),sprintf('median: %.1f',round(rel_angle_med(i)*180/pi,1))},...
       'units','normalized')
   xlabel(ax(i),'\Delta \phi [deg]')
end
% super title
text(ax(2),0.5,1.2,strrep(dep_name,'_','\_'),'units','normalized',...
    'horizontalalignment','center','fontsize',11,'fontweight','bold')

%% analysis quantities
U_adcp = U_adcp2; % adcp velocity
phi = angle(U_adcp)*180/pi; % flow angle
dphi = angle(U./U_adcp)*180/pi; % angle difference
gamma = abs(U./U_adcp); % speed ratio
y = (adv.boundary_location - 157)/10; % location of ADV measurements

%% plots
fig = figure(4); clf
clear ax
pad = [.08 .08 .08 .12];
shift = [0 0];
for i = 6:-1:1
    ax(i) = axes(fig,'position',axgridpos(2,3,i,pad,shift));
    box on
end

% plot
ms = 6;
mkr = 'o';
x_vars = [abs(U_adcp) phi y];
y_vars = [gamma dphi];
x_lbls = {'U_{adcp} [m/s]','\phi_{adcp} [deg]','y [cm]'};
y_lbls = {'|U_{adv}/U_{adcp}|','\Delta \phi [deg]'};%'\phi_{adv} - \phi_{adcp}'};
for i = 1:6
    iy = ceil(i/3);
    ix = mod(i-1,3)+1;
    if iy == 2 % plot median offset angle
        hold(ax(i),'on')
        plot(ax(i),extrema(x_vars(~isnan(y_vars(:,iy)),ix)),rel_angle_med(2)*180/pi*[1 1],'r-')
    end
    scatter(ax(i),x_vars(:,ix),y_vars(:,iy),ms,0.2*[1 1 1],mkr,'filled');
    xlabel(ax(i),x_lbls{ix})
    ylabel(ax(i),y_lbls{iy})

    if i < 4
        ylim(ax(i),[0 prctile(gamma,99)])
    else
        ylim(ax(i),prctile(abs(dphi),99)*[-1 1])
    end
    box(ax(i),'on')
end
    
% super title
text(ax(2),0.5,1.1,strrep(dep_name,'_','\_'),'units','normalized',...
    'horizontalalignment','center','fontsize',11,'fontweight','bold')

%% save figs
if save_figs
    Csplt = strsplit(dep_name,'_');
    dep_date = [Csplt{2} '_' Csplt{3} '_'];
    print(figure(1),fullfile(fig_dir,[dep_date 'speed_histogram.png']),'-dpng','-r300')
    print(figure(2),fullfile(fig_dir,[dep_date 'speed_compare.png']),'-dpng','-r300')
    print(figure(3),fullfile(fig_dir,[dep_date 'angle_histograms.png']),'-dpng','-r300')
    print(figure(4),fullfile(fig_dir,[dep_date 'summary_compare.png']),'-dpng','-r300')
end