% Script to make sure my homemade transform algorithm matches Nortek's.
%
% KJW
% 9 Dec 2026
clear

dep_num = 28;

switch dep_num
    case 26
        load F:meltstake/data/raw/ms02_20240712_2020/adcp/adcp.mat
        sigdep = load('C:\Users\kjweiss\Documents\Nortek\Deployment\Converted\20240712_ms02.mat');
    case 27
        load F:meltstake/data/raw/ms02_20240715_2001/adcp/adcp.mat
        sigdep = load('C:\Users\kjweiss\Documents\Nortek\Deployment\Converted\20240715_ms02_1.mat');
    case 28
        load F:meltstake/data/raw/ms01_20240717_0050/adcp/adcp.mat
        sigdep = load('C:\Users\kjweiss\Documents\Nortek\Deployment\Converted\20240716_ms01_1.mat');
end

% get rid of wrapped data since it's not accounted for, then transform
idx_wrap = abs(adcp.burst.vel - adcp.burst.vel_unw) > .01;
adcp.burst.vel_unw(idx_wrap) = nan;
adcp = msADCPTransform(adcp);


% parse out relevant data
adcp_sd = struct();
% time
adcp_sd.time = datetime(sigdep.Data.BurstHR_Time,'convertfrom','datenum');
tlim = [max([adcp.burst.time(1) adcp_sd.time(1)]) min([adcp.burst.time(end) adcp_sd.time(end)])];
idxt = adcp_sd.time >= tlim(1) & adcp_sd.time <= tlim(2);
if dep_num == 27
    idxt = 119081:207880;
end
adcp_sd.time = adcp_sd.time(idxt);
% other fields
adcp_sd.samplerate = double(sigdep.Config.Burst_SamplingRate);
adcp_sd.cellsize = double(sigdep.Config.BurstHR_CellSize);
adcp_sd.pressure = double(sigdep.Data.BurstHR_Pressure(idxt));
adcp_sd.pitch = double(sigdep.Data.BurstHR_Pitch(idxt));
adcp_sd.roll = double(sigdep.Data.BurstHR_Roll(idxt))+360;
adcp_sd.heading = double(sigdep.Data.BurstHR_Heading(idxt));
adcp_sd.range = double(cumsum(sigdep.Config.BurstHR_CellSize*ones(1,sigdep.Config.BurstHR_NCells)) + sigdep.Config.BurstHR_BlankingDistance);
adcp_sd.vel = double(cat(3,permute(sigdep.Data.BurstHR_Velocity_Beam(idxt,:,:),[1 3 2]),sigdep.Data.IBurstHR_Velocity_Beam(idxt,:)));
adcp_sd.vel_xyz = double(permute(sigdep.Data.BurstHR_Velocity_XYZ(idxt,:,:),[1 3 2]));
adcp_sd.vel_enu = double(permute(sigdep.Data.BurstHR_Velocity_ENU(idxt,:,:),[1 3 2]));
adcp_sd.vel_sdu = double(permute(sigdep.Data.BurstHR_Velocity_SDU(idxt,:,:),[1 3 2]));

% just for plotting
adcp_sd.burst = struct();
adcp_sd.burst.samplerate = adcp_sd.samplerate;
adcp_sd.burst.cellsize = adcp_sd.cellsize;
adcp_sd.burst.time = adcp_sd.time;
adcp_sd.burst.range = adcp_sd.range;

%% plots to make sure we're loading the same data
% attitude
fig = figure(1); clf
clear ax
y_vars = {'pressure','heading','pitch','roll'};
for i = 4:-1:1
    ax(i) = subplot(4,1,i);
    hold on
    plot(ax(i),adcp.attitude.time,adcp.attitude.(y_vars{i}),'k')
    plot(ax(i),adcp_sd.time,adcp_sd.(y_vars{i}),'color',colors(1))
    ylabel(ax(i),y_vars{i})
end

% beam vel
fig = figure(2); clf
clear ax
for i = 5:-1:1
    ax(i) = subplot(5,1,i);
    hold on
    plot(ax(i),adcp.burst.time,adcp.burst.vel(:,8,i),'k')
    plot(ax(i),adcp_sd.time,adcp_sd.vel(:,8,i),'color',colors(1))
    plot(ax(i),adcp.burst.time,adcp.burst.vel(:,8,i)-adcp_sd.vel(:,8,i),'color',0.2*[1 1 1])
end

%% undo ENU heading correction
rotator = exp(-1i*(270-adcp.attitude.heading)*pi/180);
EN_sd = adcp_sd.vel_enu(:,:,1) + 1i*adcp_sd.vel_enu(:,:,2);
UV_sd = EN_sd.*rotator;
adcp_sd.burst.vel_ice = cat(3,real(UV_sd),imag(UV_sd),adcp_sd.vel_enu(:,:,3));

adcp.burst.vel_ice3 = adcp.burst.vel_ice(:,:,[1 4 2]);
adcp.burst.vel_diff = adcp_sd.burst.vel_ice - adcp.burst.vel_ice3;

%% w should be the same
adcpQuickPlot(figure(3),adcp,'vel_ice3',0.2,NaT,[0 1],8);
adcpQuickPlot(figure(4),adcp_sd,'vel_ice',0.2,NaT,[0 1],8);
adcpQuickPlot(figure(5),adcp,'vel_diff',0.005,NaT,[0 1],8);

%%% I think this is all working now and consistent between the two %%%