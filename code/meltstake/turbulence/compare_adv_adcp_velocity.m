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

dep_num = 27;

ms_tbl = loadMSInfo(dep_num);
dep_name = ms_tbl.Folder{1};

% load
load(fullfile(raw_dir,dep_name,'adv/adv.mat'),'adv')
load(fullfile(raw_dir,dep_name,'adcp/adcp.mat'))
load(fullfile(proc_dir,dep_name,'adv/pck_edges.mat'))
load(fullfile(proc_dir,dep_name,'adv/svol_in_ocean.mat'))

% transform
offset_angle = ms_tbl.adv_offset_angle;
offset_dt = ms_tbl.adv_time_offset;
attitude = adcp.attitude;
attitude.offset_angle = offset_angle;
adv.time = adv.time + seconds(offset_dt);
adv = msADVTransform(adv,attitude);

% burst average
adv = burstAverageADV(adv);
nburst = size(adv.time_avg,1);

% add boundary location
adv.boundary_location = interp1(edges.time+seconds(5),edges.boundary_location,adv.time_avg,'nearest');
y = (adv.boundary_location - 157)/10; % location of ADV measurements

% check if any measurements in ice
adv.idx_ocean = idx_ocean;
adv = burstAverageADV(adv,'idx_ocean');
adv.burst_in_ice = adv.idx_ocean_avg < 1;
adv = rmfield(adv,{'idx_ocean_n_avg','idx_ocean_avg','idx_ocean_std'});

% get rid of adv bursts outside of deployment window
idxt = adv.time_avg >= ms_tbl.Start & adv.time_avg <= ms_tbl.End;
adv.vel_ice_avg(~idxt,:) = nan;

% get rid of bursts in ice
idx_ice = y < 0;
adv.vel_ice_avg(idx_ice,:) = nan;

% get rid of adcp data outside deployment window
idxt = adcp.burst.time >= ms_tbl.Start & adcp.burst.time <= ms_tbl.End;
adcp.burst.vel_ice(~idxt,:) = nan;

%% mean velocity
% adv
vel_adv = adv.vel_ice_avg;
U_adv = vel_adv(:,1) + 1i*vel_adv(:,3);
U_adv(adv.burst_in_ice) = nan;

% adcp (averaged onto adv bursts)
rlim = [0.1 0.24];
idxr = adcp.burst.range >= rlim(1) & adcp.burst.range <= rlim(2);
vel_adcp = nan*vel_adv;
for i = 1:nburst
    idxt = adcp.burst.time >= adv.time_avg(i) & adcp.burst.time <= adv.time_avg(i)+seconds(adv.burst_interval-5);
    vel_adcp(i,:) = mean(mean(adcp.burst.vel_ice(idxt,idxr,[1 3 2]),1,'omitnan'),2);
end
U_adcp = vel_adcp(:,1) + 1i*vel_adcp(:,3);

% relative angle
rel_angle = angle(U_adv./U_adcp);
rel_angle_mean = mean(rel_angle,'omitnan');
rel_angle_med = median(rel_angle,'omitnan');

% plot
pad = [.08 .08 .07 .15];
shift = [0 0];
fig = figure(1); clf
setFigureSize(fig,[22 8]);
clear ax
for i = 3:-1:1
   ax(i) = axes(fig,'position',axgridpos(1,3,i,pad,shift));
   box on
   hold on
end
% histogram
bins = 0:.025:max(abs(U_adcp));
histogram(ax(1),abs(U_adv),bins)
histogram(ax(1),abs(U_adcp),bins)
legend({'adv','adcp'})
xlabel(ax(1),'|U| [m/s]')
ylabel(ax(1),'bursts')

% scatter plot
plot(ax(2),1.2*[0 max(abs(U_adcp))],1.2*[0 max(abs(U_adcp))],'k-')
scatter(ax(2),abs(U_adcp),abs(U_adv),6,'k','filled','o')
xlabel(ax(2),'|U_{adcp}| [m/s]'); ylabel(ax(2),'|U_{adv}| [m/s]')
title(ax(2),strrep(dep_name,'_','\_'),'fontsize',11)
xlim(ax(2),1.2*[0 max(abs(U_adcp(~isnan(U_adv))))])
ylim(ax(2),1.2*[0 max(abs(U_adcp(~isnan(U_adv))))])

% relative angle
bins = -90:5:90;
histogram(ax(3),rel_angle(:,i)*180/pi,bins)
text(ax(3),0.05,0.88,...
       {sprintf('mean: %.1f',round(rel_angle_mean(i)*180/pi,1)),...
        sprintf('median: %.1f',round(rel_angle_med(i)*180/pi,1)),...
        sprintf('offset: %.1f',offset_angle)},...
       'units','normalized')
xlabel(ax(3),'\Delta \phi [deg]')
ylabel(ax(3),'bursts')

%% analysis quantities
phi = angle(U_adcp)*180/pi; % flow angle
dphi = angle(U_adv./U_adcp)*180/pi; % angle difference
gamma = abs(U_adv./U_adcp); % speed ratio

%% plots
fig = figure(2); clf
setFigureSize(fig,[20 11]);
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
        plot(ax(i),extrema(x_vars(~isnan(y_vars(:,iy)),ix)),rel_angle_med*180/pi*[1 1],'r-')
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

%% velocity component comparison
pad = [.08 .08 .1 .15];
shift = [-0.02 0];
fig = figure(3); clf
setFigureSize(fig,[19 6]);
clear ax

comp_lbls = {'u','v','w'};
for i = 3:-1:1
   ax(i) = axes(fig,'position',axgridpos(1,3,i,pad,shift));
   box on
   hold on
   plot(ax(i),[-1 1],[-1 1],'k-')
   scatter(ax(i),vel_adcp(:,i),vel_adv(:,i),10,y,'filled','o','markeredgecolor','k')
   xlabel(ax(i),[comp_lbls{i} '_{adcp} [m/s]'])
   ylabel(ax(i),[comp_lbls{i} '_{adv} [m/s]'])
   clim(ax(i),[0 max(y)])
   nan_idx = isnan(vel_adv(:,i).*vel_adcp(:,i));
   vel_lim = max(abs([vel_adv(~nan_idx,i); vel_adcp(~nan_idx,i)]));
   xlim(ax(i),1.1*vel_lim*[-1 1])
   ylim(ax(i),1.1*vel_lim*[-1 1])
end
cbar = colorbar(ax(3),'position',cbarpos(ax(3),.005,.025));
cbar.Label.String = 'y [cm]';
title(ax(2),strrep(dep_name,'_','\_'),'fontsize',11)


%% save figs
if save_figs
    Csplt = strsplit(dep_name,'_');
    dep_date = [Csplt{2} '_' Csplt{3} '_'];
    print(figure(1),fullfile(fig_dir,[dep_date 'compare_overview.png']),'-dpng','-r300')
    print(figure(2),fullfile(fig_dir,[dep_date 'compare_vs_vars.png']),'-dpng','-r300')
    print(figure(3),fullfile(fig_dir,[dep_date 'compare_vel_components.png']),'-dpng','-r300')
end