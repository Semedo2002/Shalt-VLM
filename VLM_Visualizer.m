function VLM_Visualizer(Mesh, Panels, Results, Wing)
    figure('Name', 'Pressure Distribution (Delta Cp)', 'Color', 'w');
    subplot(1,2,1);
    hold on; axis equal; grid on; view(3);
    
    [Nc, Ns_total, ~] = size(Mesh.Grid);
    Cp_Data = Results.Cp;
    c_max = max(abs(Cp_Data)); 
    if c_max == 0, c_max = 1; end
    
    for k = 1:length(Panels)
    end
    count = 0;
    for i = 1:Nc-1
        for j = 1:Ns_total-1
            count = count + 1;
            p1 = squeeze(Mesh.Grid(i, j, :));
            p2 = squeeze(Mesh.Grid(i, j+1, :));
            p3 = squeeze(Mesh.Grid(i+1, j+1, :));
            p4 = squeeze(Mesh.Grid(i+1, j, :));
            
            X = [p1(1) p2(1) p3(1) p4(1)];
            Y = [p1(2) p2(2) p3(2) p4(2)];
            Z = [p1(3) p2(3) p3(3) p4(3)];
            
            c_val = Cp_Data(count);
            patch(X, Y, Z, c_val, 'FaceAlpha', 1.0, 'EdgeColor', 'k');
        end
    end
    
    title(['\Delta C_p Distribution: ' Wing.NACA]);
    xlabel('X'); ylabel('Y'); zlabel('Z');
    colorbar; colormap(jet);
    subplot(1,2,2);
    hold on; axis equal; grid on; view(30, 30);
    title('Wake Structure & Downwash');
    mesh(Mesh.Grid(:,:,1), Mesh.Grid(:,:,2), Mesh.Grid(:,:,3), 'FaceColor', 'none', 'EdgeColor', 'b');
    
    %Wake
    for k = 1:length(Panels)
        %Trailing Edge Panels
        if Panels(k).ChordIdx == Mesh.N_chord
            V1 = Panels(k).V1;
            V2 = Panels(k).V2;
            plot3([V1(1), V1(1)+10], [V1(2), V1(2)], [V1(3), V1(3)], 'r--');
            plot3([V2(1), V2(1)+10], [V2(2), V2(2)], [V2(3), V2(3)], 'r--');
        end
    end
    
    xlim([-2, Wing.span*1.5]); ylim([-Wing.span, Wing.span]);
end