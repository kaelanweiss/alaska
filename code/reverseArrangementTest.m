function [A, CI, pass] = reverseArrangementTest(x,alpha)
% Function to calculate the sum of reverse arrangements A of a vector x and
% the interval on A given a confidence level alpha. This is a test of
% stationarity described in section 4.5 of Bendat and Piersol (2000).
%
% [A, CI] = reverseArrangementTest(x,alpha)
%
% Input
%   x: input vector
%   alpha: confidence level expressed as a decimal (i.e. 0.05 = 5% significance)
%
% Output
%   A: sum of reverse arrangements
%   CI: expected interval of A at the given significance level for which x
%       is a random variable with no background trend
%   pass: (logical) true if passed test, false otherwise 
%
% KJW
% 7 Dec 2026

% get rid of nans
x(isnan(x)) = [];

% dimensions
N = length(x);

% calculation
A = 0;
for i = 1:N-1
    Ai = sum(x(i) > x(i+1:end));
    A = A + Ai;
end

% expected distribution stats
mu = N*(N-1)/4;
sigma = sqrt(N*(2*N+5)*(N-1)/72);
norm_coeff = norminv(1-alpha/2);
CI = mu + norm_coeff*sigma*[-1 1];

% check if test passed
if A >= CI(1) && A <= CI(2)
    pass = true;
else
    pass = false;
end
