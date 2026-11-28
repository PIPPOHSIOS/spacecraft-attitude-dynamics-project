%% select_Pnm_precision.m
% This script finds the largest colatitude grid spacing (Pnm_precision) that
% meets a given interpolation error tolerance. It evaluates the exact 13th-degree
% associated Legendre polynomials and their colatitude derivatives (the
% fastest-oscillating, worst-case degree) on a fine reference grid and selects
% the coarsest lookup step size for which the linear interpolation errors stay
% below a prescribed tolerance. Keeping this discretization error orders of
% magnitude smaller than the magnetic degree truncation tolerance ensures that
% subsequent degree-selection results are not contaminated by lookup table
% interpolation errors.

clear;
clc;
close all;

% Candidate lookup spacings to test, from coarse to fine
Pnm_precision_values = [0.05, 0.02, 0.01, 0.005, 0.002, 0.001, 0.0005, 0.0001]; % [rad]

% Error tolerance for the interpolation, the value should be 100x smaller
% than the error tolerance for the magnetic degree selection so that any
% error from the truncation of the Legendre's polynomials should prevail
% over the error of interpolation
interp_tol = 1e-4;

% Fine grid of values to compute the exact polynomials and derivatives
colatitude_fine = linspace(0, pi, 100000);
[Pnm_exact, dPnm_exact] = eval_schmidt_P_and_dP(13, colatitude_fine);
dPnm_scale = max(abs(dPnm_exact(:)));

fprintf('Target interpolation tolerance: %.2e\n\n', interp_tol);

% Test each lookup spacing until interpolation error meets tolerance
Pnm_precision = NaN;
for k = 1:length(Pnm_precision_values)
    step = Pnm_precision_values(k);
    colatitude_lookup = linspace(0, pi, ceil(pi / Pnm_precision) + 1);

    % n = 13 is guaranteed to have the highest spatial frequency (worst
    % case)
    [Pnm_lookup, dPnm_lookup] = eval_schmidt_P_and_dP(13, colatitude_lookup);
    Pnm_interp  = interp1(colatitude_lookup, Pnm_lookup',  colatitude_fine, 'linear')';
    dPnm_interp = interp1(colatitude_lookup, dPnm_lookup', colatitude_fine, 'linear')';

    % Compute worst-case interpolation errors across all orders m = 0..13
    max_err_P  = max(abs(Pnm_exact(:) - Pnm_interp(:)));
    max_err_dP = max(abs(dPnm_exact(:) - dPnm_interp(:))) / dPnm_scale;
    max_err    = max(max_err_P, max_err_dP);

    fprintf('Step: %.5f rad (%5d pts) | Err P: %.3e | Err dP: %.3e\n', ...
        step, length(colatitude_lookup), max_err_P, max_err_dP);
    if max_err <= interp_tol
        Pnm_precision = step;
        break;
    end
end

fprintf('\n-------------------------------------------------------------------\n');
if isnan(Pnm_precision)
    error('No candidate Pnm_precision satisfied interp_tol = %.2e. Add smaller step sizes.', interp_tol);
else
    fprintf('SELECTED Pnm_precision = %.6f rad (Max interpolation error: %.2e)\n', ...
        Pnm_precision, max_err);
end

%% Local function: exact Schmidt semi-normalized P_n^m and dP_n^m/dtheta
function [P, dP] = eval_schmidt_P_and_dP(n, theta)
P  = legendre(n, cos(theta), 'sch');
dP = zeros(size(P));

% m = 0 derivative
dP(1, :) = -sqrt(n * (n + 1) / 2) * P(2, :);

% m = 1..n derivatives via recurrence (singularity-free at theta = 0, pi)
for m = 1:n
    c_minus = sqrt((n + m) * (n - m + 1));
    if m == 1
        c_minus = c_minus * sqrt(2);
    end
    term_minus = 0.5 * c_minus * P(m, :);

    if m < n
        c_plus = sqrt((n - m) * (n + m + 1));
        term_plus = 0.5 * c_plus * P(m + 2, :);
    else
        term_plus = 0;
    end

    dP(m + 1, :) = term_minus - term_plus;
end
end