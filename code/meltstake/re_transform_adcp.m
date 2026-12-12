% Script to reapply the transform to ADCP data files in the raw meltstake
% data folder.
%
% KJW
% 11 Dec 2026
clear

raw_dir = 'F:meltstake/data/raw';

dep_tbl = loadMSInfo(1:28);
n = size(dep_tbl,1);

for i = 1:n
    % load
    fprintf('deployment %d...',dep_tbl.Number(i))
    seg_tbl = loadMSInfo(dep_tbl.Number(i),'segments');
    dep_name = dep_tbl.Folder{i};
    load(fullfile(raw_dir,dep_name,'adcp/adcp.mat'))

    % convert range to double
    adcp.burst.range = double(adcp.burst.range);
    if isfield(adcp,'echo')
        adcp.echo.range = double(adcp.echo.range);
    end

    % convert time to datetime if needed
    if ~isdatetime(adcp.attitude.time(1))
        adcp.attitude.time = datetime(adcp.attitude.time,'convertfrom','datenum');
    end
    if ~isdatetime(adcp.burst.time(1))
        adcp.burst.time = datetime(adcp.burst.time,'convertfrom','datenum');
    end
    if isfield(adcp,'echo') && ~isdatetime(adcp.echo.time(1))
        adcp.echo.time = datetime(adcp.echo.time,'convertfrom','datenum');
    end
    if isfield(adcp,'bt') && ~isdatetime(adcp.bt.time(1))
        adcp.bt.time = datetime(adcp.bt.time,'convertfrom','datenum');
    end
    
    % transform velocity
    if isfield(adcp.burst,'processing')
        cor_min = adcp.burst.processing.cor_min;
        amp_min = adcp.burst.processing.amp_min;
    elseif ~isempty(seg_tbl.cor_min)
        cor_min = min(seg_tbl.cor_min);
        amp_min = 0;
    else
        cor_min = 50;
        amp_min = 0;
    end
    adcp = msADCPTransform(adcp,cor_min,amp_min);
    
    % save
    save(fullfile(raw_dir,dep_name,'adcp/adcp.mat'),'adcp','-v7.3')
    fprintf('done\n')
    
end