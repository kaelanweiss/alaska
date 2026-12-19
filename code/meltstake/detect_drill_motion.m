% Script to detect when drilling is contaminating velocities. Works pretty
% good.
%
% KJW
% 18 Dec 2026
clear

% save output
save_output = 1;

raw_dir = 'F:meltstake/data/raw';
proc_dir = 'F:meltstake/data/proc';

dep_num = 28;
seg_tbl = loadMSInfo(dep_num,'segments');

% load data
load(fullfile(raw_dir,seg_tbl.Folder{1},'adcp/adcp.mat'))

% in-ice b5 velocity
idxr = adcp.burst.range>max(seg_tbl.rmax)+3*adcp.burst.cellsize;
idxt = adcp.burst.time >= seg_tbl.Start(1) & adcp.burst.time <= seg_tbl.End(end);
v5_ice = adcp.burst.vel(idxt,idxr,5);

%%
f = mean(v5_ice,2,'omitmissing')./sqrt(var(v5_ice,1,2,'omitmissing'));
fh = hilbert(f);
sigma_f = std(f);
cutoff = 4*sigma_f;
hann_width = 2*ceil(adcp.burst.samplerate/2)+1;

fh_smth = hannFilter(abs(fh),hann_width);

figure(10); clf
hold on
plot(adcp.burst.time(idxt),fh_smth,'.-')
plot(extrema(adcp.burst.time(idxt)),cutoff*[1 1],'k--')

figure(11); clf
histogram(f,-5:.05:5)

%% detect
idx_drill = fh_smth > cutoff;

% join nearby blocks
[blocks,widths] = findBlocks(idx_drill);
for i = 1:size(blocks,1)-1
    dt = (blocks(i+1,2) - blocks(i,1))/adcp.burst.samplerate;
    if dt < 10
        idx_drill(blocks(i,1):blocks(i+1,2)) = true;
    end
end

% extend to cover ring-down
switch dep_num
    case 27
        dt_rd = 5;
    case 28
        dt_rd = 2;
end
for i = 1:size(blocks,1)
    idxi = blocks(i,2):min([blocks(i,2)+dt_rd*adcp.burst.samplerate length(idx_drill)]);
    idx_drill(idxi) = true;
end

%%

figure(12); clf
ax1 = subplot(3,1,1);
plot(adcp.burst.time(idxt),idx_drill,'.-')

ax2 = subplot(3,1,2:3);
pcolor(adcp.burst.time,adcp.burst.range,adcp.burst.vel(:,:,5)')
shading flat
cmocean('bal')
clim(0.02*[-1 1])

linkaxes([ax1 ax2],'x')

%% save
if save_output
    drill = struct('time',adcp.burst.time(idxt),'idx_drill',idx_drill);
    save(fullfile(proc_dir,seg_tbl.Folder{1},'adcp_drill_times.mat'),'drill')
end