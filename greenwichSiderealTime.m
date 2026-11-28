function thetaG0 = greenwichSiderealTime(epoch)
%GREENWICHSIDEREALTIME computes the Greenwich Mean Sidereal Time (GMST)
%
%   Syntax:
%       thetaG0 = greenwichSiderealTime(epoch)
%
%   Input arguments:
%       - epoch (datetime) - Date and time of the epoch (UTC is assumed)
%
%   Output arguments:
%       - thetaG0 (double) - Greenwich Mean Sidereal Time (GMST) at the specified epoch [rad]

arguments (Input)
    epoch datetime
end

arguments (Output)
    thetaG0 (1,1) double
end

% Ensure the datetime object is in UTC
epoch.TimeZone = 'UTC'; % Automatically converts from another timezone to UTC

% Julian date
jd0 = juliandate(epoch);

T0 = (jd0 - 2451545.0) / 36525;

% Greenwich sidereal angle
thetaG0_deg = wrapTo360(280.46061837 + 360.98564736629*(jd0 - 2451545.0) ...
    + 0.000387933*T0.^2 - T0.^3/38710000);

thetaG0 = deg2rad(thetaG0_deg);
end
