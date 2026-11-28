%% select_magnetic_degree.m
% This script finds the smallest spherical-harmonic magnetic degree that
% meets a given error tolerances. It runs the simulation at the 13th degree
% and selects the degree for which the error between the nth and 13th 
% degree is less than a prescribed tolerance.

%% 1. Initialize data and run model with 13th degree

% Run the original model using the 13th degree
run('dyn_kin_env.m');

% Verify that the degree is correctly set
if magnetic_degree ~= 13
    error('Set magnetic_degree = 13 in dyn_kin_env.m before running this script.');
end

% Save the original full-degree Gauss coefficients and simulation result.
out_13 = out;
% get spherical field of n degree (in this case 13th, can found the
% function at the end of script)
B_13 = out_13.B_B.Data';
B_13_norm = vecnorm(B_13, 2, 1);
t = out_13.B_B.Time;

%% 2. Select degrees to test and tolerances

% Start with a few degrees because each additional degree requires
% a full Simulink run. Set degrees_to_test = 1:12 for an exhaustive test.
test_degrees = 5;

mean_tolerance = 0.02;
max_tolerance  = 0.05;

mean_relative_error = zeros(length(test_degrees), 1);
max_relative_error  = zeros(length(test_degrees), 1);

% Keep only a small sample of points for plotting the selected degree.
sample_size = 10000;
samples = unique(round(linspace(1, length(t), min(sample_size, length(t)))));
t_plot = t(samples);
B_plot = cell(length(test_degrees), 1);
clear out; % Delete unused data

%% 3. Run simulink models

% Check runtime
test_time = tic;

for k = 1:length(test_degrees)
    magnetic_degree_test = test_degrees(k);
    fprintf('\nTesting spherical harmonic degree N = %d ...\n', magnetic_degree_test);

    % Extract the complete 13th degree matrices
    gnm = gnm_raw * 1e-9;
    hnm = hnm_raw * 1e-9;
    % Use only the degree needed and set to zero the other values
    gnm(magnetic_degree_test+2:end, :) = 0;
    hnm(magnetic_degree_test+2:end, :) = 0;

    % Run simulation with smaller degree and get the data
    out_test = sim('dyn_kin_env_model.slx', sim_options);
    B = out_test.B_B.Data';
    clear out_test; % Delete unused data

    % Compare the field at nth degree to 13th degree field
    relative_error = vecnorm(B - B_13, 2, 1) ./ B_13_norm;
    mean_relative_error(k) = mean(relative_error);
    max_relative_error(k)  = max(relative_error);

    fprintf('Mean vector error: %.4f %%\n', mean_relative_error(k)*100);
    fprintf('Max  vector error: %.4f %%\n', max_relative_error(k)*100);

    % Store only a certain amount of points for the 3-component comparison.
    B_plot{k} = B(:, samples);
end

% Compute elapsed time
test_elapsed_time = toc(test_time);
fprintf('The entire test took %.4f seconds\n', test_elapsed_time);

%% 4. Table of results and minimum acceptable tested degree

results = table(test_degrees(:), mean_relative_error, ...
    max_relative_error, ...
    'VariableNames', {'Degree','MeanError','MaxError'});

results.Acceptable = results.MeanError <= mean_tolerance & ...
                     results.MaxError <= max_tolerance;
disp(' ');
disp('CUSTOM SPHERICAL-HARMONIC MODEL: CONVERGENCE TO DEGREE 13');
disp(results);

idx_acceptable = find(results.Acceptable, 1, 'first');
if isempty(idx_acceptable)
    optimal_degree = NaN;
    fprintf('\nNo tested degree satisfies both tolerances.\n');
else
    optimal_degree = results.Degree(idx_acceptable);
    fprintf('\nMinimum acceptable TESTED degree: N = %d\n', optimal_degree);
end

%% 5. PLOT: VECTOR ERROR AND THRESHOLDS

figure;
p_mean = plot(results.Degree, results.MeanError*100, '-o', ...
    'LineWidth', 1.5); hold on;
p_max = plot(results.Degree, results.MaxError*100, '--s', ...
    'LineWidth', 1.5);
p_tol_mean = yline(mean_tolerance*100, ':r', 'Mean tolerance');
p_tol_max  = yline(max_tolerance*100, ':r', 'Max tolerance');

if isfinite(optimal_degree)
    xline(optimal_degree, '-.', ...
        sprintf('Minimum tested N = %d', optimal_degree), ...
        'LineWidth', 1.5, 'HandleVisibility', 'off');
end

grid on;
xticks(results.Degree);
xlabel('Maximum spherical harmonic degree N');
ylabel('Relative magnetic field vector error [%]');
title('Convergence of the custom magnetic field to degree 13');
legend([p_mean p_max p_tol_mean p_tol_max], ...
    {'Mean error','Maximum error','Mean tolerance','Max tolerance'}, ...
    'Location','best');

%% 6. Selected degree vs 13th degree magnetic field plot

if isfinite(optimal_degree)
    idx = find(results.Degree == optimal_degree, 1);
    B_selection = B_plot{idx};
    B_reference = B_13(:, samples);

    component_names = {'B_r', 'B_\theta', 'B_\phi'};
    figure;
    for i = 1:3
        subplot(3,1,i);
        plot(t_plot, B_selection(i, :)*1e6, '-', 'LineWidth', 1.2);
        hold on;
        plot(t_plot, B_reference(i, :)*1e6, '--', 'LineWidth', 1.2);
        grid on;
        ylabel([component_names{i} ' [\muT]']);
        legend(sprintf('Custom N = %d', optimal_degree), 'Custom N = 13');
    end
    xlabel('Time [s]');
    sgtitle(sprintf('Spherical field components: degree %d vs 13', ...
        optimal_degree));
end
