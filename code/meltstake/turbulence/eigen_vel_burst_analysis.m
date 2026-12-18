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

%% calculate mean flow vectors, eigenvectors/values for each burst
% preallocate
burst = struct();
burst.burst_num = unique(adv.burst_num);
nburst = length(burst.burst_num);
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

    burst.eigvec_adv(i,:,:) = fliplr(V_adv);
    burst.eigvec_adcp(i,:,:) = fliplr(V_adcp);

    burst.eigval_adv(i,:) = diag(fliplr(D_adv));
    burst.eigval_adcp(i,:) = diag(fliplr(D_adcp));
    
end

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

    segment.eigvec_adv(i,:,:) = fliplr(V_adv);
    segment.eigvec_adcp(i,:,:) = fliplr(V_adcp);

    segment.eigval_adv(i,:) = diag(fliplr(D_adv));
    segment.eigval_adcp(i,:) = diag(fliplr(D_adcp));
    
end


