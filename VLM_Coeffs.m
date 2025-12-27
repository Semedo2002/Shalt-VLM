function Coeffs = VLM_Coeffs(Results, Condition, Wing) 
    S = Wing.area; % Reference one
    q = 0.5 * Condition.Rho * Condition.V_mag^2;
    
    CL = Results.Lift / (q * S);
    CD_ind = Results.Drag / (q * S);
    
    fprintf('\n--- SIMULATION RESULTS ---\n');
    fprintf('Lift (N):       %.2f\n', Results.Lift);
    fprintf('Induced Drag(N):%.2f\n', Results.Drag);
    fprintf('CL:             %.4f\n', CL);
    fprintf('CD (Induced):   %.4f\n', CD_ind);
    fprintf('Efficiency (L/D): %.2f\n', CL/CD_ind);
    
    Coeffs.CL = CL;
    Coeffs.CD = CD_ind;
end