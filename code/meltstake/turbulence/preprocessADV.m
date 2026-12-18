function adv = preprocessADV(adv,varargin)
% Function to perform preprocessing on ADV data in preparation for
% higher-order turbulence statistics. Processing steps include:
%   1. correlation and snr QC
%   2. despiking
%   3. stationarity test
%   4. frozen field test
%
% adv = preprocessADV(adv)
% adv = preprocessADV(adv,cor_min,snr_min)
% adv = preprocessADV(_,'median_width',med_width)
%
% Input
%   adv: adv data structure
%
% Output
%   adv: adv with preprocessed velocity fields and values used for
%       higher-order thresholds
%
% KJW
% 15 Dec 2026

% parse input
p = inputParser;
addOptional(p,'cor_min',50)
addOptional(p,'snr_min',15)
addParameter(p,'median_width',2*adv.sample_rate+1)
parse(p,varargin{:})
cor_min = p.Results.cor_min;
snr_min = p.Results.snr_min;
median_width = p.Results.median_width;

% correlation and snr
adv.vel_raw = adv.vel;
qa_vel = adv.cor < cor_min | adv.snr < snr_min;
adv.vel(qa_vel) = nan;

% despiking


% once we're done filtering, despiking, interpolating gaps, do the
% transform