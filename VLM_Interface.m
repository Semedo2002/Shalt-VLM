% =============================================================
%    VLM  INTERFACE
% =============================================================
clear; clc; close all;

fprintf('======================================================\n');
fprintf('        Shalt VLM SOLVER (CLI MODE)            \n');
fprintf('======================================================\n');

% ---  GEOMETRY  ---
fprintf('\n--- WING GEOMETRY ---\n');
Wing.span = input('  > Wing Span (m) [Default 10]: ');
if isempty(Wing.span), Wing.span = 10; end

Wing.root_chord = input('  > Root Chord (m) [Default 2.0]: ');
if isempty(Wing.root_chord), Wing.root_chord = 2.0; end

Wing.tip_chord = input('  > Tip Chord (m) [Default 1.0]: ');
if isempty(Wing.tip_chord), Wing.tip_chord = 1.0; end

Wing.sweep = input('  > Sweep Angle (deg) [Default 10]: ');
if isempty(Wing.sweep), Wing.sweep = 10; end

Wing.dihedral = input('  > Dihedral Angle (deg) [Default 0]: ');
if isempty(Wing.dihedral), Wing.dihedral = 0; end

Wing.NACA = input('  > Airfoil (NACA 4-digit) [Default ''2412'']: ', 's');
if isempty(Wing.NACA), Wing.NACA = '2412'; end

% --- MESH ---
fprintf('\n--- MESH SETTINGS ---\n');
nx = input('  > Chordwise Panels (X) [Rec: 5-10]: ');
if isempty(nx), nx = 5; end
ny = input('  > Semi-Span Panels (Y) [Rec: 10-20]: ');
if isempty(ny), ny = 15; end

% --- CONDITIONS  ---
fprintf('\n--- FLIGHT CONDITIONS ---\n');
altitude = input('  > Altitude (m) [Default 0]: ');
if isempty(altitude), altitude = 0; end

[rho, temp, pressure] = StdAtmosphere(altitude);
fprintf('    [Computed Density: %.3f kg/m^3]\n', rho);
Condition.Rho = rho;

fprintf('  > Define Velocity Vector:\n');
v_mag = input('    Velocity Magnitude (m/s) [Default 50]: ');
if isempty(v_mag), v_mag = 50; end

aoa = input('    Angle of Attack (deg) [Default 5]: ');
if isempty(aoa), aoa = 5; end

alpha = deg2rad(aoa);
Condition.Vx = v_mag * cos(alpha);
Condition.Vy = 0;
Condition.Vz = v_mag * sin(alpha);
Condition.V_mag = v_mag;

Wing.area = (Wing.root_chord + Wing.tip_chord) * Wing.span / 2;

% --- EXEC ---
fprintf('\n--- RUNNING SIMULATION ---\n');
[Mesh, Panels] = VLM_Geometry(Wing, nx, ny);
[Gamma, Results] = VLM_Solver_Core(Panels, Condition, Mesh);
VLM_Visualizer(Mesh, Panels, Results, Wing);

% Reuslts
S = Wing.area;
CL = Results.Lift / (0.5 * rho * v_mag^2 * S);
CD = Results.Drag / (0.5 * rho * v_mag^2 * S);

fprintf('\n==================================\n');
fprintf(' FINAL RESULTS (NACA %s)\n', Wing.NACA);
fprintf('==================================\n');
fprintf(' Lift Force:     %.2f N\n', Results.Lift);
fprintf(' Induced Drag:   %.2f N\n', Results.Drag);
fprintf(' CL:             %.4f\n', CL);
fprintf(' CD (Induced):   %.4f\n', CD);
fprintf(' L/D Ratio:      %.2f\n', CL/CD);
fprintf('==================================\n');


% --- HELPER STANDARD ATM ---
function [rho, T, P] = StdAtmosphere(h)

    g = 9.80665;
    R = 287.05;
    
    % Sea Level
    P0 = 101325; 
    T0 = 288.15; 
    rho0 = 1.225; 
    L = 0.0065; % Temp lapse rate 
    
    if h > 11000
        fprintf('Warning: Simple atmosphere model valid only < 11km.\n');
        h = 11000;
    end
    
    T = T0 - L * h;
    P = P0 * (1 - L*h/T0)^(g/(R*L));
    rho = P / (R * T);
end