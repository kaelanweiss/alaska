function adv = msADVTransform(adv,varargin)
% Function to perform ADV transform for meltstake Vector. QC is performed,
% and velocities are transformed into instrument and ice coordinates. Tilt 
% is taken into account through the adcp structure output from the 
% "parseNortekDeployment" function. The coordinate system is consistent
% with those reported in the 2024 and 2025 GRL papers (i.e. v points away
% from the ice).
%
% adv = msADVTransform(adv)
% adv = msADVTransform(adv,attitude)
% adv = msADVTransform(adv,cor_min,snr_min)
% adv = msADVTransform(adv,attitude,cor_min,snr_min)
%
% Input
%   adv: adv structure as output by "parseADVDeployment" function
%   attitude: (optional) structure with fields time, pitch, and roll in 
%       degrees; pitch and roll need to actually correspond to those 
%       measurements, this means R = -pitch and P = roll-270 if using ADCP 
%       output, an optional offset_angle between ADCP and ADV instrument
%       coordinate systems can be added (defined as positive rotation
%       relative to the ADCP around the shared instrument z-axes, degrees)
%   cor_min: (optional) correlation minimum for QC, default 90
%   snr_min: (optional) amplitude minimum for QC, default 0
%
% Output
%   adv: adv structure with new fields adv.vel_xyz (instrument
%       coordinates), adv.vel_ice (attitude corrected), adv.processing
%
% version control:
% 31 Jul 2025 - made script aware of "corrected" ADCP tilt
% 21 May 2026 - fixed radian/degree bug associated with the change above
% 10 Dec 2026 - added option to correct rotation between ADCP and ADV
%
% KJW
% 6 Mar 2024

% parse inputs
chk_mins = @(x) isscalar(x) && isnumeric(x);
p = inputParser;
att_default = struct('time',datetime([0 Inf],'convertfrom','datenum'),'pitch',[0 0],'roll',[0 0]);
addOptional(p,'attitude',att_default)
addOptional(p,'cor_min',90,chk_mins)
addOptional(p,'snr_min',0,chk_mins)
p.StructExpand = false;
parse(p,varargin{:});
attitude = p.Results.attitude;
cor_min = p.Results.cor_min;
snr_min = p.Results.snr_min;

tilt_corrected = ~any(strcmp(p.UsingDefaults,'attitude'));

if isfield(attitude,'offset_angle')
    offset_angle_corrected = 1;
else
    offset_angle_corrected = 0;
end

% QA
qa_vel = adv.snr<snr_min | adv.cor<cor_min;
vel = adv.vel;
vel(qa_vel) = nan;

% beam 2 instrument (consistent with positive velocity toward receivers and
% coordinate system on pg 39/40 of the comprehensive manual NOT PG 21!!)
adv.vel_xyz = (adv.beam2xyz*vel')';

% xyz to ice (pre-attitude correction)
xyz2ice = [ 0  1  0;...
            0  0 -1;...
           -1  0  0];
adv.vel_ice = (xyz2ice*adv.vel_xyz')';
ice_lbls = {'u (left)','v (away from ice)','w (up)'};

% offset angle correction
if offset_angle_corrected
    if isscalar(attitude.offset_angle)
        phi_offset = attitude.offset_angle*ones(size(adv.time))*pi/180;
    else
        phi_offset = interp1angle(attitude.time,attitude.offset_angle*pi/180,adv.time);
    end
    
    % rotate at each time step
    for i = 1:length(adv.time)
        veli = adv.vel_ice(i,:)';
        
        % matrix elements
        co = cos(phi_offset(i));
        so = sin(phi_offset(i));

        % matrix
        R_off = [ co   0 -so;...
                   0   1   0;...
                  so   0  co];

        % apply rotation
        veli = R_off*veli;
        adv.vel_ice(i,:) = veli';
    end
end

% attitude correction
if tilt_corrected
    % get pitch and roll, correct if necessary, interpolate
    if isfield(attitude,'pitch_corrected') % old label
        roll = interp1angle(attitude.time,attitude.roll_corrected*pi/180,adv.time);
        pitch = interp1angle(attitude.time,attitude.pitch_corrected*pi/180,adv.time);
    elseif isfield(attitude,'pitch_meltstake') % updated label
        roll = interp1angle(attitude.time,attitude.roll_meltstake*pi/180,adv.time);
        pitch = interp1angle(attitude.time,attitude.pitch_meltstake*pi/180,adv.time);
    else
        roll = -interp1angle(attitude.time,attitude.pitch*pi/180,adv.time); % when +y_inst points down, "pitch" is zero and increases with negative rotation about the +z_inst axis
        pitch = interp1angle(attitude.time,(attitude.roll-270)*pi/180,adv.time); % "roll" is positive rotation about +x_inst, at 270 when +y_inst points down
    end

    % recreate attitude struct for output
    attitude = struct('time',adv.time,'pitch',pitch,'roll',roll);
    if offset_angle_corrected
        attitude.offset_angle = phi_offset;
    end
    
    % rotate at each time step
    for i = 1:length(adv.time)
        veli = adv.vel_ice(i,:)';
        
        % matrix elements
        cr = cos(roll(i));
        sr = sin(roll(i));
        cp = cos(pitch(i));
        sp = sin(pitch(i));
    
        % rotation matrices
        % roll is negative rotation about +y_ice
        R = [ cr   0 -sr;...
               0   1   0;...
              sr   0  cr];
    
        % pitch is negative rotation about +x_ice
        P = [  1   0   0;...
               0  cp  sp;...
               0 -sp  cp];
        
        % apply rotation (THESE ARE NOT COMMUTATIVE)
        veli = R*P*veli;
        adv.vel_ice(i,:) = veli';
    end
end

% add processing information
adv.processing = struct('cor_min',cor_min,'snr_min',snr_min,...
    'xyz2ice',xyz2ice,'ice_lbls',{ice_lbls},'tilt_corrected',tilt_corrected,...
    'offset_angle_corrected',offset_angle_corrected);
adv.processing.attitude = attitude;





