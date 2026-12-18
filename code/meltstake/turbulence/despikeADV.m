function adv = despikeADV(adv,median_width)
% Function to despike ADV data using a median filter and threshold based on
% distribution of anomalies.
%
% 
% KJW
% 15 Dec 2026

burst_num = unique(adv.burst_num);
nb = length(burst_num);