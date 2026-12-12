function adv = burstAverageADV(adv,varargin)
% Function to calculate burst-averaged velocities in ADV data. 
%
% adv = burstAverageADV(adv)
% adv = burstAverageADV(adv,fld)
%
% Input
%   adv: ADV structure
%   fld: (optional) field to burst average (default is vel_ice)
%
% Output
%   adv: ADV structure with burst-averaged fields added
% 
% KJW
% 31 Jul 2025

% % parse inputs
% chk_data_dir = @(x) ischar(x) || isstring(x);
% p = inputParser;
% addOptional(p,'t1',datetime(0,1,1),@isdatetime);
% addOptional(p,'t2',datetime('now'),@isdatetime);
% addParameter(p,'data_folder',char(1),chk_data_dir);
% parse(p,varargin{:});
% t1 = p.Results.t1; t2 = p.Results.t2;
% data_folder = p.Results.data_folder;

% parse
chk_fld = @(x) ischar(x) && isfield(adv,x);
p = inputParser;
addOptional(p,'fld','vel_ice',chk_fld);
parse(p,varargin{:});
fld = p.Results.fld;

% fld = 'vel_ice';
% if nargin > 1
%     fld = varargin{1};
% end

% get list of unique bursts
bursts = unique(adv.burst_num);
n_bursts = length(bursts);

% preallocate
nc = size(adv.(fld),2);
fld_avg = nan(n_bursts,nc);
fld_std = nan(n_bursts,nc);
n_avg = nan(n_bursts,1);
time_avg = NaT(n_bursts,1);

% loop through bursts
for i = 1:n_bursts
    % slice according to burst number
    bnum = bursts(i);
    idx = adv.burst_num == bnum;
    
    % get/calculate values
    time_avg(i) = adv.time(find(idx,1));
    n_avg(i) = sum(~isnan(adv.(fld)(idx,1)));
    fld_avg(i,:) = mean(adv.(fld)(idx,:),'omitnan');
    fld_std(i,:) = std(adv.(fld)(idx,:),'omitnan');
end

% add to ADV structure
adv.time_avg = time_avg;
adv.([fld '_n_avg']) = n_avg;
adv.([fld '_avg']) = fld_avg;
adv.([fld '_std']) = fld_std;
