% Script to calculate the resolvable turbulent scales given the ADV
% sampling rate, interval, and volume.
%
% KJW
% 2 Dec 2026
clear

% sample frequency
fs = 64; % s^-1
% burst length
Ts = 25; % s

% setup length scales
L_svol = .0157; % m
L_wall = 0.1; % m

% frequency limits
f = [fs/2 1/Ts];

% range of background flow speeds
U = logspace(-2,0,10);

% calculate wavenumber limits (k = f/U in cpm)
k = (f'*U.^-1)';

% convert to wavelength
L = 1./k;

%% plots
fig = figure(1); clf
setFigureSize(fig,[17 8]);
clear ax h
pad = [.08 .05 .12 .13];
shift = [-.03 0];
for i = 2:-1:1
    ax(i) = axes(fig,'position',axgridpos(1,2,i,pad,shift));
    hold on
    box on
end

% wavenumber
patch(ax(1),[k(:,1); flipud(k(:,2))], [U'; flipud(U')],0.5*[1 1 1],'edgecolor','none','facealpha',0.5)
plot(ax(1),k(:,1),U,'k--')
plot(ax(1),k(:,2),U,'k--')
patch(ax(1),[(1/L_wall)*[1 1] (1/L_svol)*[1 1]],[U([1 end]) U([end 1])],'r','edgecolor','none','facealpha',0.5)

% lengthscale
h(1) = patch(ax(2),[L(:,1); flipud(L(:,2))], [U'; flipud(U')],0.5*[1 1 1],'edgecolor','none','facealpha',0.5);
plot(ax(2),L(:,1),U,'k--')
plot(ax(2),L(:,2),U,'k--')
h(2) = patch(ax(2),[(L_wall)*[1 1] (L_svol)*[1 1]],[U([1 end]) U([end 1])],'r','edgecolor','none','facealpha',0.5);

% labels and things
xlabel(ax(1),'$k$ [cpm]','interpreter','latex')
xlabel(ax(2),'$\lambda$ [m]','interpreter','latex')
title(ax(1),'ADV resolved scales (wavenumber)')
title(ax(2),'ADV resolved scales (wavelength)')

for i = 1:2
    set(ax(i),'xscale','log','yscale','log')
    ylabel(ax(i),'$\overline{U}$ [m/s]','interpreter','latex')
    grid(ax(i),'on')
end

% legend
lgd = legend(ax(2),h,{'freq limits: [f_N, 1/T_{burst}]','spatial limits: [dy_{svol}, y_{wall}]'});
lgd.Position(1:2) = [0.71 0.75];