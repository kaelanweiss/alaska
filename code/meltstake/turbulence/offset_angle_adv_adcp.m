% Script to try and determine the offset angle between ADV and ADCP
% instrument coordinate systems based on the respective flow observations.
%
% KJW
% 8 Dec 2026
clear

raw_dir = 'F:meltstake/data/raw';
proc_dir = 'F:meltstake/data/proc';
fig_dir = 'F:meltstake/figures/offset_angle_adv_adcp';

dep_num = 27;

ms_tbl = loadMSInfo(dep_num);
dep_name = ms_tbl.Folder{1};

% load
load(fullfile(raw_dir,dep_name,'adv/adv.mat'),'adv')
load(fullfile(raw_dir,dep_name,'adcp/adcp.mat'))
load(fullfile(proc_dir,dep_name,'adv/pck_edges.mat'))
load(fullfile(proc_dir,dep_name,'adv/svol_in_ocean.mat'))

% transform
offset_angle = 0;
switch dep_num
    case 27
        offset_angle = 16;
    case 28
        offset_angle = -18;
end
attitude = adcp.attitude;
attitude.offset_angle = offset_angle;
adv = msADVTransform(adv,attitude);
adcp = msADCPTransform(adcp,adcp.burst.processing.cor_min,adcp.burst.processing.amp_min);

%% time lag
% downsample adv pressure onto adcp time axis
idx_burst_ends = adv.ens_num == 1 | adv.ens_num == adv.samples_per_burst;
p_adv = adv.pressure;
p_adv(idx_burst_ends,:) = nan;
p_adv = interp1(adv.time,p_adv,adcp.attitude.time);

% choose time window over which to calculate the time lag based on pressure
switch dep_num
    case 27
        t1 = datetime(2024,7,15,20,30,0);
        t2 = datetime(2024,7,15,23,0,0);
    case 28
        t1 = datetime(2024,7,17,2,0,0);
        t2 = datetime(2024,7,17,3,20,0);
end
idx_lag = adcp.attitude.time >= t1 & adcp.attitude.time <= t2;

dt = 1/adcp.burst.samplerate;
T = 10; % s
kmax = T/dt;
tau_lag = (-kmax:kmax)*dt;
[rho, Nrho] = laggedCrossCorr(adcp.attitude.pressure(idx_lag),p_adv(idx_lag),kmax);
[~,imax] = max(rho);
lag = tau_lag(imax);
fprintf('ADV leads by %.3f s\n',round(lag,3))

% time offset to add to ADV record
switch dep_num
    case 27
        delta_t = 1.75;
    case 28
        delta_t = 1.625;
end

% dp
dp = mean(adcp.attitude.pressure(idx_lag)-p_adv(idx_lag),'omitmissing');

% plot
figure(1); clf
hold on
plot(adcp.attitude.time,adcp.attitude.pressure,'-')
plot(adcp.attitude.time(idx_lag),p_adv(idx_lag)+dp,'-')
plot(adcp.attitude.time(idx_lag)+seconds(delta_t),hannFilter(p_adv(idx_lag),8)+dp,'-')
ylabel('pressure [dbar]')
title('time sync with pressure')

%% compute vel_adv synced to ADCP
vel_fld = 'vel_ice';

time = adcp.burst.time;
vel_adv_full = adv.(vel_fld);
vel_adv_full(idx_burst_ends,:) = nan;
vel_adv = nan(length(time),3);
for i = 1:3
    vel_adv(:,i) = interp1(adv.time+seconds(delta_t),hannFilter(vel_adv_full(:,i),10*round(2*adv.sample_rate/adcp.burst.samplerate)),time);
end

% transform to match adcp instrument coordinates
if strcmp(vel_fld,'vel_xyz')
    vel_adv = [-vel_adv(:,2) vel_adv(:,1) vel_adv(:,3)];
end

% volume average adcp
rlim = [0.1 0.24];
idxr = adcp.burst.range >= rlim(1) & adcp.burst.range <= rlim(2);
if strcmp(vel_fld,'vel_xyz')
    vel_adcp = squeeze(mean(adcp.burst.(vel_fld)(:,idxr,[1 2 5]),2,'omitmissing'));
elseif strcmp(vel_fld,'vel_ice')
    vel_adcp = squeeze(mean(adcp.burst.(vel_fld)(:,idxr,[1 3 2]),2,'omitmissing'));
end

%% velocity compare
% calculate adv y position, trim values that are too close
y_adv = interp1(edges.time,(edges.boundary_location-157)/10,time,'previous');
vel_adv(y_adv < 6,:) = nan;

% restrict values to time when meltstake is in ice
idx_mounted = time >= ms_tbl.Start & time <= ms_tbl.End;

% toss values without pairs
idx_both = ~any(isnan(vel_adv),2) & ~any(isnan(vel_adcp),2);

vel_adv(~idx_mounted | ~idx_both,:) = nan;
vel_adcp(~idx_mounted | ~idx_both,:) = nan;

% plot vel components
fig = figure(2); clf
clear ax
for i = 3:-1:1
    ax(i) = subplot(3,1,i);
    hold on
    plot(time,vel_adcp(:,i),'color',0.3*[1 1 1])
    plot(time,vel_adv(:,i),'color',colors(1))
end
linkaxes(ax,'x')

% define complex variable
if strcmp(vel_fld,'vel_ice')
    v1 = vel_adv(idx_both,1) + 1i*vel_adv(idx_both,3);
    v2 = vel_adcp(idx_both,1) + 1i*vel_adcp(idx_both,3);
elseif strcmp(vel_fld,'vel_xyz')
    v1 = vel_adv(idx_both,1) + 1i*vel_adv(idx_both,2);
    v2 = vel_adcp(idx_both,1) + 1i*vel_adcp(idx_both,2);
end

% require relatively strong flow
% idx_fast = abs(v1)>0.03 & abs(v2)>0.03;
idx_fast = abs(v2) > prctile(abs(v2),75);
dphi = angle(v2(idx_fast)./v1(idx_fast));

figure(3); clf
histogram(dphi*180/pi)

% covariance analysis
C1 = cov(vel_adv,'omitrows');
C2 = cov(vel_adcp,'omitrows');
[V1,D1] = eig(C1);
[V2,D2] = eig(C2);
R = V2*V1';

% print results
fprintf('offset angle (%s)\n',vel_fld)
fprintf('    median: %.2f deg\n',round(median(dphi*180/pi),2))
fprintf('    mean: %.2f deg\n',round(mean(dphi*180/pi),2))

%% can we recover the offsets from burst-average analysis?
% check for angle between the ADCP velocities here and those stored in the
% low-pass file
vel_lowpass = load(fullfile(proc_dir,dep_name,'velocity_lowpass.mat'));
vel_lp = vel_lowpass.vel_lowpass(:,:,7);
v3 = vel_lp(:,1) + 1i*vel_lp(:,3);

dphi_23 = angle(v2./v3(idx_both,:));
figure(6); clf
histogram(dphi_23*180/pi)

%% compute angle between full velocity vectors
vel_diff_xyz = vel_adcp-vel_adv;
vel_dot = dot(vel_adv,vel_adcp,2);
vel_cross = cross(vel_adv,vel_adcp,2);
dphi_full_ice = acos(vel_dot./(vecnorm(vel_adv,2,2).*vecnorm(vel_adcp,2,2)));

figure(9); clf
hold on
plot(time,dphi_full_ice*180/pi)
plot(time,medianFilter(dphi_full_ice,121)*180/pi)

% figure(8); clf
% hold on
% plot(time,vel_cross)
% plot(time,hannFilter(dphi_full,120)*180/pi)