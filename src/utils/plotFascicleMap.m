function fig = plotFascicleMap(patient, fileName) % Anatomy of the section outside the cuff + table of fascicle dimensions.
% Purpose: figure of the virtual patient of the main 3D model: nerve outline, irregular fascicles with their labels and a
%          table with centroid, area, roundness and maximum Feret diameter of every fascicle (no function / muscle labels).
% Inputs:  patient (struct of buildPatient / gmshAnatomy: nerveSemiAxes_m, nerveRotation_deg, fascicles, outlines [m]),
%          fileName (optional PNG to write).
% Output:  fig (figure handle, invisible).
%% 1. Anatomical map
fig = figure(Name="Fascicle map and dimensions", Color="w", Visible="off", Position=[60 60 1300 600]); % Map and table side by side.
layout = tiledlayout(fig, 1, 2); % Two panels.
ax = nexttile(layout); hold(ax, 'on'); % Anatomical panel.
nb = nerveOutline(patient.nerveSemiAxes_m, patient.nerveRotation_deg, 361); % Nerve boundary [m].
fill(ax, 1e3*nb(:,1), 1e3*nb(:,2), [0.97 0.91 0.77], EdgeColor=[0.3 0.3 0.3]); % Epineurium.
n = numel(patient.outlines); % Number of fascicles.
for k = 1:n % Draw each fascicle with its own label.
    P = patient.outlines{k}; fill(ax, 1e3*P(:,1), 1e3*P(:,2), [0.96 0.75 0.68], EdgeColor=[0.35 0.2 0.2]); % Endoneurium outline.
    text(ax, 1e3*mean(P(:,1)), 1e3*mean(P(:,2)), "F"+k, HorizontalAlignment="center", FontWeight="bold", FontSize=8); % Label at the centroid.
end % Finish the fascicles.
axis(ax, 'equal'); xlabel(ax, 'x (mm)'); ylabel(ax, 'y (mm)'); % True scale.
title(ax, sprintf('Patient %s: %d fascicles, nerve %.2f x %.2f mm (semi-axes)', patient.id, n, 1e3*patient.nerveSemiAxes_m)); % Identify the case.
%% 2. Table of dimensions (from the same outlines as the map)
ax = nexttile(layout); axis(ax, 'off'); % Right panel.
headers = ["ID","x (mm)","y (mm)","Area (mm²)","Round.","Feret (mm)"]; % Shape descriptors valid for irregular outlines.
stats = zeros(n,5); % Centroid x,y, area, roundness, Feret.
for k = 1:n % Compute descriptors per fascicle.
    P = patient.outlines{k}; D = sqrt((P(:,1)-P(:,1)').^2 + (P(:,2)-P(:,2)').^2); feret = max(D(:)); % Maximum Feret diameter.
    A = polyarea(P(:,1), P(:,2)); stats(k,:) = [1e3*mean(P,1), 1e6*A, 4*A/(pi*feret^2), 1e3*feret]; % Roundness = 4A/(pi*Feret^2).
end % Finish the descriptors.
data = ["F"+(1:n)', compose("%.3f",stats(:,1:2)), compose("%.3f",stats(:,3)), compose("%.2f",stats(:,4)), compose("%.2f",stats(:,5))]; % Text cells.
cols = [0.08 0.24 0.40 0.57 0.74 0.90]; % Six centred columns.
axis(ax, [0 1 0 n+1]); hold(ax, 'on'); % One row per fascicle.
for row = 0:n % Header + data rows.
    y = n-row; colour = [0.96 0.97 0.98]; txt = [0.12 0.17 0.23]; values = headers; % Header defaults.
    if row == 0, colour = [0.15 0.24 0.32]; txt = [1 1 1]; else, values = data(row,:); if mod(row,2)==0, colour = [1 1 1]; end, end % Zebra shading.
    patch(ax, [0 1 1 0], [y y y+1 y+1], colour, EdgeColor='none'); % Row background.
    for c = 1:numel(cols), text(ax, cols(c), y+0.5, values(c), Color=txt, HorizontalAlignment="center", FontSize=8.5, Interpreter="none"); end % Cells.
end % Finish the table.
title(ax, 'Fascicle dimensions'); % Panel title.
if nargin > 1, exportgraphics(fig, fileName, Resolution=150); end % Save the PNG for the gallery.
end
