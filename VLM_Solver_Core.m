function [Gamma, Results] = VLM_Solver_Core(Panels, Condition, Mesh)
% Solves Gamma and Aerodynamic Forces

    N = length(Panels);
    AIC = zeros(N, N);
    RHS = zeros(N, 1);
    
    % Velocity Vector 
    % User inputs V_x, V_y, V_z in Body Axes directly, or Magnitude/Alpha
    if isfield(Condition, 'Vx')
        U_inf = [Condition.Vx; Condition.Vy; Condition.Vz];
        V_mag = norm(U_inf);
    else
        % Fallback to Alpha/Beta
        alpha = deg2rad(Condition.Alpha);
        V_mag = Condition.V_mag;
        U_inf = V_mag * [cos(alpha); 0; sin(alpha)];
    end

    fprintf('  > Matrix Size: %d x %d\n', N, N);
    fprintf('  > Building Influence Matrix (AIC)...\n');
    
    % --- AIC MATRIX ---
    for i = 1:N
        CP = Panels(i).CP(:);
        Normal = Panels(i).Normal(:);
        
        for j = 1:N
            V1 = Panels(j).V1(:);
            V2 = Panels(j).V2(:);
            
            % Unit Circulation Influence
            V_ind = Get_Horseshoe_Vel(CP, V1, V2, 1.0);
            AIC(i, j) = dot(V_ind, Normal);
        end
        RHS(i) = -dot(U_inf, Normal);
    end
    
    % --- SOLVE ---
    Gamma = AIC \ RHS;
    
    % --- POST ---
    rho = Condition.Rho;
    Delta_Cp = zeros(N, 1);
    Lift_dist = zeros(N, 1);
    
    Total_Force = [0;0;0];
    
    for i = 1:N
        % Kutta: F = rho * Gamma x V_local * span_segment
        % Approximate: F_lift = rho * V_inf * Gamma * dy
        
        dy = abs(Panels(i).V2(2) - Panels(i).V1(2));
        dx = abs(Panels(i).V2(1) - Panels(i).V1(1)); % Projected chord
        
        % Force Normal to flow approx (mag)
        dF = rho * V_mag * Gamma(i) * dy;
        % Delta P = Force / Area
        % Cp = Delta P / q
        area = Panels(i).Area;
        q = 0.5 * rho * V_mag^2;
        
        if area > 1e-6
            Delta_Cp(i) = (dF / area) / q;
        else
            Delta_Cp(i) = 0;
        end
        
        Lift_dist(i) = dF;
        Total_Force(3) = Total_Force(3) + dF;
    end
    
    % Induced Drag 
    Ind_Drag = 0;
    for i = 1:N
         %Downwash at CP
         w_ind = 0;
         CP = Panels(i).CP(:);
         for j = 1:N
             vel = Get_Horseshoe_Vel(CP, Panels(j).V1(:), Panels(j).V2(:), Gamma(j));
             w_ind = w_ind + vel(3);
         end
         alpha_i = atan(-w_ind / V_mag);
         Ind_Drag = Ind_Drag + Lift_dist(i) * sin(alpha_i);
    end

    Results.Lift = Total_Force(3);
    Results.Drag = Ind_Drag;
    Results.Gamma = Gamma;
    Results.Cp = Delta_Cp;
    Results.V_mag = V_mag;
end

function V = Get_Horseshoe_Vel(P, A, B, Gamma)
    V_bound = BiotSavart(P, A, B, Gamma);
    
    % Trailing Vortices ->Inf 
    A_inf = A + [10000; 0; 0];
    V_trail1 = BiotSavart(P, A_inf, A, Gamma);
    
    B_inf = B + [10000; 0; 0];
    V_trail2 = BiotSavart(P, B, B_inf, Gamma);
    
    V = V_bound + V_trail1 + V_trail2;
end

function V = BiotSavart(P, A, B, Gamma)
    P=P(:); A=A(:); B=B(:);
    r0 = B - A; r1 = P - A; r2 = P - B;
    
    cross_r = cross(r1, r2);
    mag_cross = norm(cross_r);
    
    if mag_cross < 1e-4, V=[0;0;0]; return; end % Singularity
    
    term1 = Gamma / (4 * pi);
    term2 = dot(r0, (r1/norm(r1) - r2/norm(r2)));
    V = term1 * (cross_r / mag_cross^2) * term2;
end