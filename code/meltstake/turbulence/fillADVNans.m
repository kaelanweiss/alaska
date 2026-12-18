function vel = fillADVNans(burst_num,vel_raw)
% Function to fill in missing velocity data before performing higher-order
% calculations. Gaps are linearly interpolated. If data is missing on the
% end of each burst uses nearest neighbor interpolation instead of
% interpolating over burst gaps.
%
% vel = fillADVNans(burst_num,vel_raw)
%
% Input
%   burst_num: adv.burst_num
%   vel_raw: adv.vel_(fld) with missing values
%
% Output
%   vel: velocity field with values filled in
%
% KJW
% 16 Dec 2026

% get unique list of bursts
burst_num_list = unique(burst_num);
nburst = length(burst_num_list);

% preallocate
vel = vel_raw;

% loop through bursts
[~,nbeam] = size(vel);
for i = 1:nburst
    % isolate burst
    idxi = burst_num == burst_num_list(i);
    nt = sum(idxi);
    ti = 1:nt;
    % loop through beams
    for j = 1:nbeam
        vij = vel_raw(idxi,j);
        % find nans
        idx_nan = isnan(vij);
        if all(~idx_nan) || all(idx_nan) % if no nans, do nothing, if all nans, do nothing
            continue
        end

        % otherwise...
        % linearly interpolate internal gaps
        vij(idx_nan) = interp1(ti(~idx_nan),vij(~idx_nan),ti(idx_nan),'linear');

        % nearest neighbor interpolate the edges
        idx_first_good = find(~idx_nan,1);
        idx_last_good = find(~idx_nan,1,'last');
        if idx_first_good > 1
            vij(1:idx_first_good-1) = vij(idx_first_good);
        end
        if idx_last_good < nt
            vij(idx_last_good+1:end) = vij(idx_last_good);
        end
        
        % output
        vel(idxi,j) = vij;
    end
end
        
