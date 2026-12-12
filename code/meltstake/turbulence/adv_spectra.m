% Script to calculate ADV spectra
%
% KJW
% 2 Dec 2026
clear

raw_dir = 'F:meltstake/data/raw';
proc_dir = 'F:meltstake/data/proc';

dep_num = 28;

dep_tbl = loadMSInfo(dep_num);
seg_tbl = loadMSInfo(dep_num,'segments');

% load
load(fullfile(raw_dir,seg_tbl.Folder{1},'adv/adv.mat'),'adv')
load(fullfile(raw_dir,seg_tbl.Folder{1},'adcp/adcp.mat'))
load(fullfile(proc_dir,seg_tbl.Folder{1},'adv/pck_edges.mat'))
load(fullfile(proc_dir,seg_tbl.Folder{1},'adv/svol_in_ocean.mat'))
vel_lp = load(fullfile(proc_dir,seg_tbl.Folder{1},'velocity_lowpass.mat'));
vel_lp.vel = vel_lp.vel_lowpass;
vel_lp = rmfield(vel_lp,'vel_lowpass');

% transform
offset_angle = dep_tbl.adv_offset_angle;
adcp.attitude.offset_angle = offset_angle;
adv = msADVTransform(adv,adcp.attitude,0,0);

% burst average
adv = burstAverageADV(adv,'vel_ice');
nburst = size(adv.time_avg,1);

%% rotate adv velocities
adv.vel_ds = adv.vel_ice;


%% frozen-field statistics
fluc_ratio = adv.vel_ice_std./repmat(Umag,[1 3]);
fluc_ratio(Umag<.025) = nan;

% histogram
figure(5); clf
hold on
lvls = 0:0.1:2;
for i = 1:3
    histogram(fluc_ratio(:,i),lvls)
end

%% psds
% preallocate PSDs
ns = adv.samples_per_burst;
fs = adv.sample_rate;
nf = ceil(ns/2)+1;
adv.f_psd = nan(nf,1);
adv.psd = nan(nburst,nf,3);

% loop through bursts
burst_nums = unique(adv.burst_num);
for i = 1:nburst
    bi = burst_nums(i);
    idxi = adv.burst_num == bi;
    
    if any(~idx_ocean(idxi))
        continue
    end

    veli = adv.vel_ice(idxi,:);
    
    % pad zeros if necessary
    nmiss = ns-size(veli,1);
    if nmiss > 0
        veli = [veli; zeros(nmiss,3)];
    end

    veli(isnan(veli)) = 0;
    
    % psd
    [psdi,fi] = psd_matlab(veli,fs);
    adv.psd(i,:,:) = psdi;
end
adv.f_psd = fi;

%% bin the psds
nf_bin = [4 8 16 32];
nf_stops = [0.4 2 5 10];
adv.f_bin = [];
adv.psd_bin = [];
for i = 1:3
    [Pbin,fbin] = progressiveBin(adv.f_psd,adv.psd(:,:,i),nf_bin,nf_stops);
    adv.f_bin = fbin;
    adv.psd_bin = cat(3,adv.psd_bin,Pbin');
end

%% plot
for i = 1:3
    figure(i); clf
    loglog(adv.f_psd,adv.psd(:,:,i))
end

for i = 1:3
    figure(i+3); clf
    loglog(adv.f_bin,adv.psd_bin(:,:,i).*repmat(adv.f_bin'.^(0/3),[nburst 1]))
    xlim(adv.f_bin([1 end]).*[0.5 2]')
end