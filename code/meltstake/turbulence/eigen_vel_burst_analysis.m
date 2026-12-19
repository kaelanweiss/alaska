% Script to compare ADCP and ADV directional variance statistics using 
% eigenvalues and vectors calculated over burst/segment durations.
%
% KJW
% 11 Dec 2026
clear

% save figures switch
save_figs = 0;

raw_dir = 'F:meltstake/data/raw';
proc_dir = 'F:meltstake/data/proc';
fig_dir = 'F:meltstake/figures/adv_adcp_burst_stats';

dep_num = 28;

dep_tbl = loadMSInfo(dep_num);
seg_tbl = loadMSInfo(dep_num,'segments');
dep_name = dep_tbl.Folder{1};

% load
load(fullfile(raw_dir,dep_name,'adv/adv.mat'),'adv')
load(fullfile(raw_dir,dep_name,'adcp/adcp.mat'))
load(fullfile(proc_dir,dep_name,'adv/pck_edges.mat'))
load(fullfile(proc_dir,dep_name,'adv/svol_in_ocean.mat'))
load(fullfile(proc_dir,dep_name,'adcp_drill_times.mat'))


% transform
offset_angle = dep_tbl.adv_offset_angle;
offset_dt = dep_tbl.adv_time_offset;
attitude = adcp.attitude;
attitude.offset_angle = offset_angle;
adv.time = adv.time + seconds(offset_dt);
adv = msADVTransform(adv,attitude);

% burst average
adv = burstAverageADV(adv);

% add boundary location
adv.boundary_location = interp1(edges.time+seconds(5),edges.boundary_location,adv.time_avg,'nearest');
y = (adv.boundary_location - 157)/10; % location of ADV measurements

% check if any measurements in ice
adv.idx_ocean = idx_ocean;
adv = burstAverageADV(adv,'idx_ocean');
adv.burst_in_ice = adv.idx_ocean_avg < 1;
adv = rmfield(adv,{'idx_ocean_n_avg','idx_ocean_avg','idx_ocean_std'});

% volume-average adcp
rlim = [0.1 0.24];
idxr = adcp.burst.range >= rlim(1) & adcp.burst.range <= rlim(2);
adcp.burst.vel_ice_mean = squeeze(mean(adcp.burst.vel_ice(:,idxr,[1 3 2]),2,'omitnan'));

% nan out measurements outside of the deployment window and during drilling
idxt = ~(adcp.burst.time >= seg_tbl.Start(1) & adcp.burst.time <= seg_tbl.End(end)) | logical(interp1(drill.time,1.0*drill.idx_drill,adcp.burst.time,'nearest',false));
adcp.burst.vel_ice(idxt,:,:) = nan;
idxt = ~(adv.time >= seg_tbl.Start(1) & adv.time <= seg_tbl.End(end)) | logical(interp1(drill.time,1.0*drill.idx_drill,adv.time,'nearest',false));
adv.vel_ice(idxt,:) = nan;

% nan out adv bursts in ice
burst_num = unique(adv.burst_num);
nburst = length(burst_num);
for i = 1:nburst
    if adv.burst_in_ice(i)
        bi = burst_num(i);
        idxt = adv.burst_num == bi;
        adv.vel_ice(idxt,:) = nan;
    end
end

%% calculate mean flow vectors, eigenvectors/values for each burst
% preallocate
burst = struct();
burst.burst_num = burst_num;
burst.time = NaT(nburst,1);
burst.vel_adv = nan(nburst,3);
burst.vel_adcp = nan(nburst,3);
burst.eigvec_adv = nan(nburst,3,3);
burst.eigvec_adcp = nan(nburst,3,3);
burst.eigval_adv = nan(nburst,3);
burst.eigval_adcp = nan(nburst,3);

% loop through bursts
for i = 1:nburst
    % index by burst number
    bi = burst.burst_num(i);
    idx_adv = adv.burst_num == bi;
    tlim = extrema(adv.time(idx_adv));
    burst.time(i) = tlim(1);
    idx_adcp = adcp.burst.time >= tlim(1) & adcp.burst.time <= tlim(2);
    
    % velocity subsets
    vel_adv = adv.vel_ice(idx_adv,:);
    vel_adcp = adcp.burst.vel_ice_mean(idx_adcp,:);
    
    % mean vectors
    burst.vel_adv(i,:) = mean(vel_adv,'omitnan');
    burst.vel_adcp(i,:) = mean(vel_adcp,'omitnan');

    % covariance matrices
    C_adv = cov(vel_adv,'omitrows');
    C_adcp = cov(vel_adcp,'omitrows');

    % eigenthings
    [V_adv,D_adv] = eig(C_adv);
    [V_adcp,D_adcp] = eig(C_adcp);
    % flip eigenvectors so x-comp is positive in first vector, y-comp is
    % positive in third vector
    V_adv = V_adv.*repmat([sign(V_adv(2,1)) 1 sign(V_adv(1,3))],[3 1]);
    V_adcp = V_adcp.*repmat([sign(V_adcp(2,1)) 1 sign(V_adcp(1,3))],[3 1]);
    % reorder greatest to least
    burst.eigvec_adv(i,:,:) = fliplr(V_adv);
    burst.eigvec_adcp(i,:,:) = fliplr(V_adcp);
    burst.eigval_adv(i,:) = flip(diag(D_adv)');
    burst.eigval_adcp(i,:) = flip(diag(D_adcp)');
    
end

% calculate angles
% elevation of mean flow vector
burst.elev_mean_adv = atan2d(burst.vel_adv(:,3),burst.vel_adv(:,1));
burst.elev_mean_adcp = atan2d(burst.vel_adcp(:,3),burst.vel_adcp(:,1));
% angle of mean flow from y axis
burst.y_angle_mean_adv = acosd(burst.vel_adv(:,2)./vecnorm(burst.vel_adv,2,2));
burst.y_angle_mean_adcp = acosd(burst.vel_adcp(:,2)./vecnorm(burst.vel_adcp,2,2));

% elevation angle of eigenvectors
burst.elev_eig_adv = squeeze(atan2d(burst.eigvec_adv(:,3,:),burst.eigvec_adv(:,1,:)));
burst.elev_eig_adcp = squeeze(atan2d(burst.eigvec_adcp(:,3,:),burst.eigvec_adcp(:,1,:)));
% angle of eigenvector toward y axis
burst.y_angle_eig_adv = squeeze(acosd(burst.eigvec_adv(:,2,:)));
burst.y_angle_eig_adcp = squeeze(acosd(burst.eigvec_adcp(:,2,:)));

% angle between eigenvectors and mean flow
burst.delta_angle_adv = acosd(squeeze(dot(repmat(burst.vel_adv,[1 1 3]),burst.eigvec_adv,2))./repmat(vecnorm(burst.vel_adv,2,2),[1 3]));
burst.delta_angle_adcp = acosd(squeeze(dot(repmat(burst.vel_adcp,[1 1 3]),burst.eigvec_adcp,2))./repmat(vecnorm(burst.vel_adcp,2,2),[1 3]));


%% repeat for each segment
% preallocate
segment = struct();
segment.seg_num = seg_tbl.Number;
nseg = length(segment.seg_num);
segment.time = NaT(nseg,1);
segment.vel_adv = nan(nseg,3);
segment.vel_adcp = nan(nseg,3);
segment.eigvec_adv = nan(nseg,3,3);
segment.eigvec_adcp = nan(nseg,3,3);
segment.eigval_adv = nan(nseg,3);
segment.eigval_adcp = nan(nseg,3);

% loop through bursts
for i = 1:nseg
    % index
    tlim = [seg_tbl.Start(i) seg_tbl.End(i)];
    segment.time(i) = tlim(1);
    idx_adv = adv.time >= tlim(1) & adv.time <= tlim(2);
    idx_adcp = adcp.burst.time >= tlim(1) & adcp.burst.time <= tlim(2);
    
    % velocity subsets
    vel_adv = adv.vel_ice(idx_adv,:);
    vel_adcp = adcp.burst.vel_ice_mean(idx_adcp,:);

    % mean vectors
    segment.vel_adv(i,:) = mean(vel_adv,'omitnan');
    segment.vel_adcp(i,:) = mean(vel_adcp,'omitnan');

    % covariance matrices
    C_adv = cov(vel_adv,'omitrows');
    C_adcp = cov(vel_adcp,'omitrows');

    % eigenthings
    [V_adv,D_adv] = eig(C_adv);
    [V_adcp,D_adcp] = eig(C_adcp);
    % flip eigenvectors so x-comp is positive
    V_adv = V_adv.*repmat([sign(V_adv(2,1)) 1 sign(V_adv(1,3))],[3 1]);
    V_adcp = V_adcp.*repmat([sign(V_adcp(2,1)) 1 sign(V_adcp(1,3))],[3 1]);
    % reorder greatest to least
    segment.eigvec_adv(i,:,:) = fliplr(V_adv);
    segment.eigvec_adcp(i,:,:) = fliplr(V_adcp);
    segment.eigval_adv(i,:) = flip(diag(D_adv)');
    segment.eigval_adcp(i,:) = flip(diag(D_adcp)');
    
end

% calculate angles
% elevation of mean flow vector
segment.elev_mean_adv = atan2d(segment.vel_adv(:,3),segment.vel_adv(:,1));
segment.elev_mean_adcp = atan2d(segment.vel_adcp(:,3),segment.vel_adcp(:,1));
% angle of mean flow from y axis
segment.y_angle_mean_adv = acosd(segment.vel_adv(:,2)./vecnorm(segment.vel_adv,2,2));
segment.y_angle_mean_adcp = acosd(segment.vel_adcp(:,2)./vecnorm(segment.vel_adcp,2,2));

% elevation angle of eigenvectors
segment.elev_eig_adv = squeeze(atan2d(segment.eigvec_adv(:,3,:),segment.eigvec_adv(:,1,:)));
segment.elev_eig_adcp = squeeze(atan2d(segment.eigvec_adcp(:,3,:),segment.eigvec_adcp(:,1,:)));
% angle of eigenvector toward y axis
segment.y_angle_eig_adv = squeeze(acosd(segment.eigvec_adv(:,2,:)));
segment.y_angle_eig_adcp = squeeze(acosd(segment.eigvec_adcp(:,2,:)));

% angle between eigenvectors and mean flow
segment.delta_angle_adv = acosd(squeeze(dot(repmat(segment.vel_adv,[1 1 3]),segment.eigvec_adv,2))./repmat(vecnorm(segment.vel_adv,2,2),[1 3]));
segment.delta_angle_adcp = acosd(squeeze(dot(repmat(segment.vel_adcp,[1 1 3]),segment.eigvec_adcp,2))./repmat(vecnorm(segment.vel_adcp,2,2),[1 3]));

%% a million plots

% elevation angle and y angle
fig = figure(1); clf
% elevation
ax1(1) = subplot(2,1,1);
hold on; box on
h1(1) = plot(burst.time,burst.elev_mean_adv,'-','color',colors(1));
h1(2) = plot(burst.time,burst.elev_mean_adcp,'-','color',colors(2));
h1(3) = plot(burst.time,burst.elev_eig_adv(:,1),'--','color',colors(1));
h1(4) = plot(burst.time,burst.elev_eig_adcp(:,1),'--','color',colors(2));
plot(segment.time,segment.elev_mean_adv,'ko','markerfacecolor',colors(1))
plot(segment.time,segment.elev_mean_adcp,'ko','markerfacecolor',colors(2))
plot(segment.time,segment.elev_eig_adv(:,1),'k^','markerfacecolor',colors(1))
plot(segment.time,segment.elev_eig_adcp(:,1),'k^','markerfacecolor',colors(2))
ylabel('elevation angle [deg]')
% y_angle
ax1(2) = subplot(2,1,2);
hold on; box on
plot(burst.time,90-burst.y_angle_mean_adv,'-','color',colors(1))
plot(burst.time,90-burst.y_angle_mean_adcp,'-','color',colors(2))
plot(burst.time,burst.y_angle_eig_adv(:,3),'--','color',colors(1));
plot(burst.time,burst.y_angle_eig_adcp(:,3),'--','color',colors(2));
plot(segment.time,90-segment.y_angle_mean_adv,'ko','markerfacecolor',colors(1))
plot(segment.time,90-segment.y_angle_mean_adcp,'ko','markerfacecolor',colors(2))
plot(segment.time,segment.y_angle_eig_adv(:,3),'k^','markerfacecolor',colors(1))
plot(segment.time,segment.y_angle_eig_adcp(:,3),'k^','markerfacecolor',colors(2))
ylabel('90 - y angle [deg]')

legend(ax1(1),h1,{'ADV mean','ADCP mean','ADV eig','ADCP eig'},'location','eastoutside')
ax1(2).Position(3:4) = ax1(1).Position(3:4);

%% coordinates
lw = 2;

for i = 1:nseg
    fig = figure(100+i); clf
    axi = axes(fig);
    hold on
    box on

    xlabel(axi,'x')
    ylabel(axi,'y')
    zlabel(axi,'z')

    % plot axes
    ax_limit = max([vecnorm(segment.vel_adv(i,:)) vecnorm(segment.vel_adcp(i,:))]);
    for j = 1:3
        plot3(axi,ax_limit*[0 j==1],ax_limit*[0 j==2],ax_limit*[0 j==3],'k-','linewidth',lw/2)
        text(1.03*ax_limit*(j==1),1.03*ax_limit*(j==2),1.03*ax_limit*(j==3),char(87+j),'fontweight','bold')
    end

    % plot mean vectors
    plot3(axi,[0 segment.vel_adv(i,1)],[0 segment.vel_adv(i,2)],[0 segment.vel_adv(i,3)],'color',0*colors(1),'linewidth',lw)
    plot3(axi,[segment.vel_adv(i,1)],[segment.vel_adv(i,2)],[segment.vel_adv(i,3)],'o','markerfacecolor',colors(1),'markeredgecolor','k','linewidth',lw)
    plot3(axi,[0 segment.vel_adcp(i,1)],[0 segment.vel_adcp(i,2)],[0 segment.vel_adcp(i,3)],'color',0*colors(2),'linewidth',lw)
    plot3(axi,[segment.vel_adcp(i,1)],[segment.vel_adcp(i,2)],[segment.vel_adcp(i,3)],'o','markerfacecolor',colors(2),'markeredgecolor','k','linewidth',lw)
    
    % plot eigenvectors
    for j = 1:3
        v1 = segment.eigvec_adv(i,:,j);
        v2 = segment.eigvec_adcp(i,:,j);
        sigma1 = sqrt(segment.eigval_adv(i,j));
        sigma2 = sqrt(segment.eigval_adcp(i,j));
        if j == 2
            ls = '--';
        else
            ls = '-';
        end
        plot3(axi,sigma1*[-1 1]*v1(1),sigma1*[-1 1]*v1(2),sigma1*[-1 1]*v1(3),'.','color',colors(1),'linestyle',ls)
        plot3(axi,sigma2*[-1 1]*v2(1),sigma2*[-1 1]*v2(2),sigma2*[-1 1]*v2(3),'.','color',colors(2),'linestyle',ls)
    end

    axis equal
end