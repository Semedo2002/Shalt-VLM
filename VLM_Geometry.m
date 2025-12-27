function [Mesh, Panels] = VLM_Geometry(Wing, N_chord, N_span)
% VLM_GEOMETRY Generates Full Wing VLM Lattice

    span = Wing.span;
    root_c = Wing.root_chord;
    tip_c = Wing.tip_chord;
    sweep = deg2rad(Wing.sweep);
    dihedral = deg2rad(Wing.dihedral);
    
    % Full Span Points (-Span/2 to +Span/2)
    % We want N_span panels on the left and N_span on the right.
    % Total spanwise points = 2*N_span + 1
    
    y_pts = linspace(-span/2, span/2, 2*N_span + 1);
    
    % Geometry based on Y distance from centerline
    x_le = abs(y_pts) * tan(sweep);
    z_le = abs(y_pts) * tan(dihedral);
    
    % Local chord 
    local_chord = root_c - (root_c - tip_c) * (2 * abs(y_pts) / span);
    
    x_te = x_le + local_chord;
    z_te = z_le;
    
    % Grid
    Grid = zeros(N_chord+1, 2*N_span+1, 3);
    for j = 1:(2*N_span + 1)
        Grid(:, j, 1) = linspace(x_le(j), x_te(j), N_chord+1)'; % X
        Grid(:, j, 2) = y_pts(j);                               % Y
        Grid(:, j, 3) = linspace(z_le(j), z_te(j), N_chord+1)'; % Z
    end
    
    % Panels
    num_panels = N_chord * (2*N_span);
    Panels = repmat(struct('V1',[],'V2',[],'CP',[],'Normal',[], 'Area', [], 'Chord', []), num_panels, 1);
    
    count = 0;
    for i = 1:N_chord
        for j = 1:(2*N_span)
            count = count + 1;
            
            p1 = squeeze(Grid(i, j, :));     
            p2 = squeeze(Grid(i, j+1, :));   
            p3 = squeeze(Grid(i+1, j+1, :)); 
            p4 = squeeze(Grid(i+1, j, :));   
            
            % Vortex
            v1 = p1 + 0.25 * (p4 - p1);
            v2 = p2 + 0.25 * (p3 - p2);
            
            % Collocation
            c1 = p1 + 0.75 * (p4 - p1);
            c2 = p2 + 0.75 * (p3 - p2);
            cp = (c1 + c2) / 2;
            
            % Normal Vector
            diag1 = p3 - p1;
            diag2 = p2 - p4;
            n_vec = cross(diag1, diag2);
            area = 0.5 * norm(n_vec);
            n_vec = n_vec / norm(n_vec);
            
            %  Camber 
            if isfield(Wing, 'NACA')
                 n_vec = ApplyNACA(Wing.NACA, n_vec, i, N_chord);
            end
            
            Panels(count).V1 = v1;
            Panels(count).V2 = v2;
            Panels(count).CP = cp;
            Panels(count).Normal = n_vec;
            Panels(count).Area = area;
            Panels(count).Chord = norm(p4-p1);
            Panels(count).ChordIdx = i;
            Panels(count).SpanIdx = j;
        end
    end
    
    Mesh.Grid = Grid;
    Mesh.N_chord = N_chord;
    Mesh.N_span = 2*N_span; 
end

function n_new = ApplyNACA(naca_str, n_old, idx_chord, total_chord_panels)
    if length(naca_str) ~= 4, n_new = n_old; return; end
    m = str2double(naca_str(1))/100;
    p = str2double(naca_str(2))/10;
    xc = (idx_chord - 0.25) / total_chord_panels; 
    
    if m == 0
        dz_dx = 0;
    elseif xc <= p
        dz_dx = (2*m/p^2) * (p - xc);
    else
        dz_dx = (2*m/((1-p)^2)) * (p - xc);
    end
    
    theta = -atan(dz_dx);
    R = [cos(theta), 0, sin(theta); 0, 1, 0; -sin(theta), 0, cos(theta)];
    n_new = (R * n_old); 
end