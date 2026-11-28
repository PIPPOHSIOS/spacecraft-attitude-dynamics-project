function plotOrbit(state, alphaG0, orbitColor, orbitDisplayName)
%PLOTORBIT plots a 3D orbital trajectory
%   Displays a 3D orbital trajectory given the position or state vectors
%   of the spacecraft. If the 3D Earth surface has not been generated yet
%   on the active axis, it automatically builds the textured planet sphere.
%   No new figure is created, only the most relevant plot options are set.
%
%   Syntax:
%       plotOrbit(state)
%       plotOrbit(state, orbitColor)
%       plotOrbit(state, orbitColor, orbitDisplayName)
%
%   Input arguments:
%       state            (double 3xN or 6xN) - Cartesian positions (or full states) [km]
%       alphaG0          (double)            - Right ascension of Greenwich meridian [rad]
%       orbitColor       (string)            - Color of the trajectory line
%       orbitDisplayName (string)            - Legend identification label for the orbit

arguments (Input)
    state (:, :) double
    alphaG0 (1,1) double = 0
    orbitColor (1,1) string = "#0072BD"
    orbitDisplayName (1,1) string = ""
end

% Extract position vectors (handles both 3xN and 6xN matrices)
if size(state, 1) == 6
    r = state(1:3, :);
elseif size(state, 1) == 3
    r = state;
else
    error('plotOrbit:InvalidInput', 'State matrix must have either 3 or 6 rows.');
end

% Plot Earth's 3D textured sphere if it doesn't already exist on this axis
if isempty(findobj(gca, 'Type', 'surface'))
    earthRadius = astroConstants(23); % Earth's mean radius [km]
    [earthX, earthY, earthZ] = sphere(50);

    % Rotation matrix around Z-axis by alphaG0 [rad]
    Rz = [cos(alphaG0), -sin(alphaG0), 0;
        sin(alphaG0),  cos(alphaG0), 0;
        0,             0,            1];

    try
        earthTexture = imread('EarthTexture.jpg');
        % Align texture prime meridian with +X, then rotate by alphaG0
        X0 = -earthRadius * earthX;
        Y0 = -earthRadius * earthY;
        Z0 = -earthRadius * earthZ;

        X = Rz(1,1)*X0 + Rz(1,2)*Y0;
        Y = Rz(2,1)*X0 + Rz(2,2)*Y0;
        Z = Z0;

        % HandleVisibility is turned off so Earth does not pollute the plot legend
        surf(X, Y, Z, ...
            'FaceColor', 'texturemap', 'CData', earthTexture, 'EdgeColor', 'none', ...
            'HandleVisibility', 'off');
    catch
        % Fallback wireframe/colored sphere if EarthTexture.jpg isn't found
        surf(earthRadius*earthX, earthRadius*earthY, earthRadius*earthZ, ...
            'FaceColor', [0 0.447 0.741], 'FaceAlpha', 0.2, 'EdgeColor', 'none', ...
            'HandleVisibility', 'off');
    end
end

hold on;

% Plot the orbital path
if orbitDisplayName == ""
    plot3(r(1, :), r(2, :), r(3, :), 'Color', orbitColor, 'LineWidth', 1.5, ...
        'HandleVisibility', 'off');
else
    plot3(r(1, :), r(2, :), r(3, :), 'Color', orbitColor, 'LineWidth', 1.5, ...
        'DisplayName', orbitDisplayName);
end

% % Plot the starting point (circle) and ending point (square)
% plot3(r(1, 1), r(2, 1), r(3, 1), 'o', 'Color', orbitColor, 'LineWidth', 2.5, ...
%     'MarkerSize', 8, 'HandleVisibility', 'off');
% plot3(r(1, end), r(2, end), r(3, end), 's', 'Color', orbitColor, 'LineWidth', 2.5, ...
%     'MarkerSize', 8, 'HandleVisibility', 'off');

% Core Axis Plot Options
grid on;
axis equal;
xlabel('x [km]'); ylabel('y [km]'); zlabel('z [km]');
view(3);

end