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

% apply adv offsets
offset_angle = dep_tbl.adv_offset_angle;
adcp.attitude.offset_angle = offset_angle;
time_offset = dep_tbl.adv_time_offset;
adv.time = adv.time + seconds(time_offset);
edges.time = edges.time + seconds(time_offset + 5);
% trim data outside of segments
idxt = adv.time >= seg_tbl.Start(1) & adv.time <= seg_tbl.End(end);
adv.vel(~idxt,:) = nan;

% qc
qc = adv.cor < 85;
adv.vel_raw = adv.vel;
adv.vel(qc) = nan;
adv.vel = fillADVNans(adv.burst_num,adv.vel);

% transform
adv = msADVTransform(adv,adcp.attitude,0,0);

% burst average
adv = burstAverageADV(adv,'vel_ice');
nburst = size(adv.time_avg,1);

% y location
adv.y = interp1(edges.time,(edges.boundary_location-157)/10,adv.time_avg,'nearest');

%% calculate outer U from adcp
burst_nums = unique(adv.burst_num);
Uadcp = nan(nburst,1);
rlim = [0.1 0.24];
idxr = adcp.burst.range >= rlim(1) & adcp.burst.range <= rlim(2);
% loop through adv bursts
for i = 1:nburst
    % find burst limit
    bi = burst_nums(i);
    t1 = adv.time(find(adv.burst_num==bi,1));
    t2 = adv.time(find(adv.burst_num==bi,1,'last'));
    idxt = adcp.burst.time >= t1 & adcp.burst.time <= t2;
    % calculate velocity magnitude
    Uadcp(i) = vecnorm(mean(mean(adcp.burst.vel_ice(idxt,idxr,[1 2]),1,'omitnan'),2));
end

%% rotate adv velocities
vel_uw_avg = adv.vel_ice_avg(:,1) + 1i*adv.vel_ice_avg(:,3);
rotator = exp(-1i*angle(vel_uw_avg));
vel_rot_avg = vel_uw_avg.*rotator;

% loop through bursts, rotate by mean velocity
adv.vel_rot = nan*adv.vel_ice;
adv.vel_rot(:,2) = adv.vel_ice(:,2); % v component doesn't change
for i = 1:nburst
    bi = burst_nums(i);
    idxi = adv.burst_num == bi;
    veli = adv.vel_ice(idxi,1) + 1i*adv.vel_ice(idxi,3);

    rot = exp(-1i*angle(mean(veli,'omitmissing')));
    veli = rot*veli;
    adv.vel_rot(idxi,[1 3]) = [real(veli) imag(veli)];
end
adv = burstAverageADV(adv,'vel_rot');

% trim data in ice
idx_ice = adv.y < 0 | isnan(adv.y);
adv.vel_ice_avg(idx_ice,:) = nan;
adv.vel_rot_avg(idx_ice,:) = nan;

%% frozen-field statistics
Umag = vecnorm(adv.vel_ice_avg,2,2);
fluc_ratio_ice = adv.vel_ice_std./repmat(Umag,[1 3]);
fluc_ratio_ice(Umag<.025) = nan;

fluc_ratio_rot = adv.vel_rot_std./repmat(Umag,[1 3]);
fluc_ratio_rot(Umag<.025) = nan;

fluc_ratio = cat(3,fluc_ratio_ice,fluc_ratio_rot);
lbls = {{'u','v','w'},{'u_{stream}','v','u_{cross}'}};
% histogram
figure(1); clf
for j = 1:2
    subplot(1,2,j)
    box on
    hold on
    lvls = 0:0.1:2;
    for i = 1:3
        histogram(fluc_ratio(:,i,j),lvls)
    end
    xlabel('u_{rms}/|u|')
    legend(lbls{j})
end

%% psds
% preallocate PSDs
ns = adv.samples_per_burst;
fs = adv.sample_rate;
nf = ceil(ns/2)+1;
adv.f_psd = nan(nf,1);
adv.psd_beam = nan(nburst,nf,3);
adv.psd_ice = nan(nburst,nf,3);
adv.psd_rot = nan(nburst,nf,3);

n_segments = 5;
n_window = ceil(2*ns/(n_segments+1));
n_overlap = ceil(n_window/2);
% loop through bursts
for i = 1:nburst
    bi = burst_nums(i);
    idxi = adv.burst_num == bi;
    
    if any(~idx_ocean(idxi))
        continue
    end

    veli = [adv.vel(idxi,:) adv.vel_ice(idxi,:) adv.vel_rot(idxi,:)];
    if any(isnan(veli),'all')
        continue
    end

    % pad zeros if necessary
    nmiss = ns-size(veli,1);
    if nmiss > 0
        veli = [veli; zeros(nmiss,size(veli,2))];
    end

    % veli(isnan(veli)) = 0; % FIX FOR LINEAR INTERP HIGHER UP
    
    % psd
    % changed to pwelch
    [psdi,fi] = pwelch(detrend(veli,1,'omitnan'),n_window,n_overlap,[],fs);
    nf_welch = length(fi);
    % [psdi,fi] = psd_matlab(veli,fs);
    adv.psd_beam(i,1:nf_welch,:) = psdi(:,1:3);
    adv.psd_ice(i,1:nf_welch,:) = psdi(:,4:6);
    adv.psd_rot(i,1:nf_welch,:) = psdi(:,7:9);
    if i == 100
        a=5;
    end
end
adv.psd_beam(:,nf_welch+1:end,:) = [];
adv.psd_ice(:,nf_welch+1:end,:) = [];
adv.psd_rot(:,nf_welch+1:end,:) = [];
adv.f_psd = fi;


%% calculate wavenumber axes
adv.k_psd = nan(size(adv.psd_beam,[1 2]));
for i = 1:nburst
    adv.k_psd(i,:) = adv.f_psd./Umag(i);
end

%% normalized spectra
adv.k_psd_norm = nan*adv.k_psd;
adv.psd_norm = nan*adv.psd_rot;
for i = 1:nburst
    yi = max([0 adv.y(i)])/100;
    adv.k_psd_norm(i,:) = adv.k_psd(i,:)*yi;
    adv.psd_norm(i,:,:) = adv.psd_rot(i,:,:)*yi^(2/3)/Uadcp(i)^2;
end

%% calculate noise floor
f_noise = 20; % hz
adv.noise_level = squeeze(median(adv.psd_rot(:,adv.f_psd >= f_noise,:),2));

%% bin PSDs by mean velocity
Uadcp(isnan(Umag)) = nan;
[Usort,sidx] = sort(Uadcp);
dU = .02; % U bin width (m/s)
Ubin = 0:dU:max(Uadcp)+2*dU;
nbin = length(Ubin)-1;
idx_bin = false(nburst,nbin);

% preallocate
adv.n_bin = nan(nbin,1);
adv.k_bin = nan(nbin,length(adv.f_psd));
adv.psd_bin = nan(nbin,length(adv.f_psd),3);
% bin
for i = 1:nbin
    u1 = Ubin(i);
    u2 = Ubin(i+1);
    ui = u1+dU/2;
    idxi = Uadcp >= u1 & Uadcp < u2;
    idx_bin(:,i) = idxi;
    
    adv.n_bin(i) = sum(idxi);
    adv.k_bin(i,:) = adv.f_psd/ui;
    adv.psd_bin(i,:,:) = ui*median(adv.psd_rot(idxi,:,:),1,'omitmissing');
end

%% plot
% cmap = cmocean('mat');
cmap = colormap('jet');
% cmap = cmocean('phase');

comp_lbls = {'down-stream','wall-normal','cross-stream'};

% color field
c_num = 0;
switch c_num
    case 0
        c_fld_lbl = 'U_{adv} [m/s]';
        c_fld = Umag;
        cmin = 0;
        cmax = prctile(c_fld,95);
    case 1
        c_fld_lbl = 'U_{adcp} [m/s]';
        c_fld = Uadcp;
        cmin = 0;
        cmax = prctile(c_fld,95);
    case 2
        c_fld_lbl = 'burst index';
        c_fld = 1:321;
        cmin = 1;
        cmax = max(c_fld);
    case 3
        c_fld_lbl = 'time [hr]';
        c_fld = hours(adv.time_avg-adv.time_avg(1));
        cmin = 0;
        cmax = max(c_fld);
    case 4
        c_fld_lbl = 'u_{rms}/|u|';
        c_fld = fluc_ratio(:,1,2);
        cmin = 0;
        cmax = prctile(c_fld,95);
    case 5
        c_fld_lbl = 'y [cm]';
        c_fld = adv.y;
        cmin = min(c_fld);
        cmax = max(c_fld);
end

% plot
pad = [.08 .05 .1 .15];
shift = [0 0];

% frequency
fig = figure(12); clf
clear ax2
for i = 3:-1:1
    ax2(i) = axes(fig,'position',axgridpos(1,3,i,pad,shift));
    hold on
    box on
    for j = 1:nburst
        if fluc_ratio(j,1,2) > 1.5
            continue
        end
        idxc = cmap_int(c_fld(j),cmin,cmax,size(cmap,1));
        clr = cmap(idxc,:);
        plot(ax2(i),adv.f_psd,adv.psd_rot(j,:,i)/Umag(j)^0,'color',clr)
    end
    xlim(ax2(i),adv.f_psd([1 end]).*[0.5 2]')
    xlabel(ax2(i),'f [Hz]')
    ylabel(ax2(i),sprintf('S_{%s} [m^2/s^2 Hz^{-1}]',char((i+116)*[1 1])))
    set(ax2(i),'xscale','log','yscale','log')
    colormap(ax2(i),cmap)
    clim(ax2(i),[cmin cmax])
    set(ax2(i),'xtick',10.^[-2:1])
    title(ax2(i),comp_lbls{i})
end

cbar = colorbar(ax2(3),'position',cbarpos(ax2(3),.005,.02));
cbar.Label.String = c_fld_lbl;

linkaxes(ax2)
ylim(ax2(1),10.^[-8 -1])

%% wavenumber
fig = figure(13); clf
clear ax3
for i = 3:-1:1
    ax3(i) = axes(fig,'position',axgridpos(1,3,i,pad,shift));
    hold on
    box on
    for j = 1:nburst
        if fluc_ratio(j,1,2) > 1.5
            continue
        end
        idxc = cmap_int(c_fld(j),cmin,cmax,size(cmap,1));
        clr = cmap(idxc,:);
        plot(ax3(i),adv.k_psd(j,:),adv.psd_rot(j,:,i)*Umag(j),'color',clr)
        % plot(ax3(i),adv.k_psd_norm(j,:),adv.psd_norm(j,:,i)*Umag(j),'color',clr)
    end
    % xlim(ax(i),adv.k_psd([1 end]).*[0.5 2]')
    xlabel(ax3(i),'k [cpm]')
    ylabel(ax3(i),sprintf('S_{%s} [m^2/s^2 cpm^{-1}]',char((i+116)*[1 1])))
    set(ax3(i),'xscale','log','yscale','log')
    colormap(ax3(i),cmap)
    clim(ax3(i),[cmin cmax])
    set(ax3(i),'xtick',10.^[-2:5])
    title(ax3(i),comp_lbls{i})
end

cbar = colorbar(ax3(3),'position',cbarpos(ax3(3),.005,.02));
cbar.Label.String = c_fld_lbl;

linkaxes(ax3)
ylim(ax3(1),10.^[-10 -1])

%% plot binned psds
% colormap
% cmap = colormap('jet');
cmap = cmocean('thermal');

% expected slope
A0 = 3e-5;
k_slope = 10.^[0 2];

% plot
pad = [.08 .05 .1 .15];
shift = [0 0];
fig = figure(24); clf
clear ax4
for i = 3:-1:1
    ax4(i) = axes(fig,'position',axgridpos(1,3,i,pad,shift));
    hold on
    box on
    for j = 1:nbin
        idxc = cmap_int(Ubin(j),Ubin(1),Ubin(end),size(cmap,1));
        clr = cmap(idxc,:);
        plot(ax4(i),adv.k_bin(j,:),adv.psd_bin(j,:,i)*10^(0*(j-1)/5).*adv.k_bin(j,:).^(0/3),'color',clr,'linewidth',1.2)
    end
    % expected slope
    plot(ax4(i),k_slope,A0*k_slope.^(-5/3),'k','linewidth',1.5)

    % xlim(ax(i),adv.k_psd([1 end]).*[0.5 2]')
    xlabel(ax4(i),'k [cpm]')
    ylabel(ax4(i),sprintf('S_{%s} [m^2/s^2 cpm^{-1}]',char((i+116)*[1 1])))
    set(ax4(i),'xscale','log','yscale','log')
    colormap(ax4(i),cmap)
    clim(ax4(i),extrema(Ubin))
    set(ax4(i),'xtick',10.^[-2:5])
    title(ax4(i),comp_lbls{i})
end

cbar = colorbar(ax4(3),'position',cbarpos(ax4(3),.005,.02));
cbar.Label.String = c_fld_lbl;

linkaxes(ax4)
% ylim(ax4(1),10.^[-10 -1])


function cval = cmap_int(val,cmin,cmax,n)
    % Function to map c_fld data onto the colormap
    crange = cmax-cmin;
    cval = ceil(n*(val-cmin)/crange);

    % clamp
    cval = max([1 cval]);
    cval = min([n cval]);

end