% Script to compare ADCP and ADV directional variance statistics using 
% eigenvalues and vectors calculated over burst durations.
%
% KJW
% 11 Dec 2026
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

%% loop through bursts, calculate covariance, eigenvalues, eigenvectors