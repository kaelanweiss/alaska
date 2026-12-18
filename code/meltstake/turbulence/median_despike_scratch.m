% Script to figure out the median filter despiking algorithm

load F:meltstake/data/raw/ms01_20240717_0050/adv/adv.mat adv

burst_num = unique(adv.burst_num);
nb = length(burst_num);

%%
median_width = 2*ceil((1/12)*adv.sample_rate)+1;
% median_width = 7;

for i = 620-512
    idxi = adv.burst_num == burst_num(i);
    veli = adv.vel(idxi,:);
    vel_med = nan*veli;
    for j = 1:3
        vel_med(:,j) = medianFilter(veli(:,j),median_width);
    end
    resi = veli-vel_med;
end

% histogram
bin_width = .001;
bins = bin_width/2:bin_width:(max(abs(resi),[],'all','omitmissing')+2*bin_width);
bins = [-flip(bins) bins];
nbins = length(bins)-1;
idx_b0 = (nbins+1)/2;
Nhist = nan(nbins,3);
idx_threshold = nan(2,3);
threshold = idx_threshold;
spike_idx = false(size(resi));
for i = 1:3
    [Nhist(:,i),hist_edges] = histcounts(resi(:,i),bins);
    idx_threshold(1,i) = find(Nhist(1:idx_b0,i)==0,1,'last');
    idx_threshold(2,i) = find(Nhist(idx_b0:end,i)==0,1) + idx_b0 - 1;
    if isempty(idx_threshold(1,i))
        idx_threshold(2,i) = 1;
    end
    if isempty(idx_threshold(2,i))
        idx_threshold(2,i) = nbins;
    end
    threshold(:,i) = bins(idx_threshold(:,i))+bin_width/2;
    spike_idx(:,i) = resi(:,i) < threshold(1,i) | resi(:,i) > threshold(2,i);
end

% original with low-pass
fig = figure(1); clf
clear ax1
for i = 3:-1:1
    ax1(i) = subplot(3,1,i);
    hold on
    plot(veli(:,i),'.-')
    plot(vel_med(:,i),'k-')
    plot(find(spike_idx(:,i)),veli(spike_idx(:,i),i),'ro')
end

% residuals
fig = figure(2); clf
ax2 = gca;
hold on
for i = 1:3
    plot([0 adv.samples_per_burst],repmat(threshold(:,i),[1 2])','--','color',colors(i))
    plot(resi(:,i),'.-','color',colors(i))
end

% histograms
fig = figure(3); clf
clear ax3
for i = 3:-1:1
    idxi = idx_threshold(1,i):idx_threshold(2,i);
    ax3(i) = subplot(1,3,i);
    hold on
    bar(bins(1:end-1)+bin_width/2,Nhist(:,i).^0.5,'barwidth',1,'facecolor','r')
    bar(bins(idxi)+bin_width/2,Nhist(idxi,i).^0.5,'barwidth',1,'facecolor',colors(1))
    if i == 2
        title(sprintf('median width: %d',median_width))
    end
end
