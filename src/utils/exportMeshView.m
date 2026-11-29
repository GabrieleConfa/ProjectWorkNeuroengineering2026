function exportMeshView(out, folder) % Export the exterior faces of selected tetrahedra for the interactive mesh page (viewer/mesh.html).
% Purpose: the browser page shows the REAL tetrahedral mesh of the solved model (no remeshing, no decimation): for the whole
%          nerve and for a 1.7 mm window around each of the 8 stations, the free boundary of the elements of each material.
% Inputs:  out (struct saved by main_pipeline_3d: mesh, cells, sites, params, patient), folder (results/main3d).
% Outputs: <folder>/<id>_mesh.js (window.nerveMesh, base64 float32 / uint32 buffers) and <folder>/<id>_mesh_3d.png (preview).
%% 1. Elements, materials and stations of the solved model
X = out.mesh.nodes_m'*1000; % Node positions [mm].
T = double(out.mesh.tets'); % One tetrahedron per row.
cellOf = double(out.mesh.elemCell(:)); % Region of every tetrahedron.
material = out.cells.tissue(cellOf); material = material(:); % 1 endoneurium, 3 epineurium, 4 muscle, 5 contact, 6 PDMS lead, 7 PDMS sleeve.
siteIds = out.cells.site(cellOf); siteIds = siteIds(:); % Contact id of every element (0 = none).
z = mean(reshape(X(T,3), size(T)), 2); y = mean(reshape(X(T,2), size(T)), 2); % Element centroids [mm].
station = out.sites(out.sites.type == "cuff", :); % The physical cuff stations.
[sections, idx] = unique(station.section); centres = station.z_m(idx)*1000; % One entry per axial location [mm].
data = struct('id', char(out.patient.id), 'count', size(T,1), 'length_mm', 1000*out.params.domain.nerveLength_m, ...
              'sections', sections', 'centres', centres', 'views', {{}}); % Header of the page data.
%% 2. Faces shared by a cuff pad and the epineurium (hidden under the pad: drawn on the tissue side only)
epi = find(material == 3); pad = find(material == 5 & ismember(siteIds, station.id));
fE = sort(tetraFaces(T(epi,:)), 2); fP = sort(tetraFaces(T(pad,:)), 2); contactFaces = intersect(fE, fP, 'rows'); clear fE fP
external = ismember(siteIds, station.id); % Cuff metal (to remove on the opened side).
%% 3. Whole nerve (k = 0) and one window per station
for k = 0:numel(sections)
    selected = true(size(z)); if k > 0, selected = abs(z - centres(k)) <= 0.85; end % 1.7 mm window about the station.
    surfaces = struct();
    for kind = [1 3 5 6 7] % Endoneurium, epineurium, contacts, PDMS lead bodies, PDMS sleeve.
        inside = selected & material == kind; if ~any(inside), continue, end
        name = "t" + kind; omit = zeros(0,3); if kind == 5, omit = contactFaces; end
        surfaces.(name) = surfaceData(X, T(inside,:), omit); % Exposed faces of this material.
        if kind == 5, surfaces.cutMetal = surfaceData(X, T(inside & (~external | y <= 0),:), omit); end % Remove external pads on the opened side.
        if kind == 3, surfaces.cut = surfaceData(X, T(inside & y <= 0,:)); end % Half of the epineurium removed: reveals the fascicles.
        if kind == 7, surfaces.cut7 = surfaceData(X, T(inside & y <= 0,:)); end % Half of the PDMS sleeve removed.
    end
    data.views{end+1} = surfaces; % Whole nerve first, then the stations in axial order.
end
%% 4. Write the offline JavaScript data file
path = fullfile(folder, out.patient.id + "_mesh.js");
fid = fopen(path + ".tmp", 'w'); assert(fid >= 0, 'Cannot write the mesh view.'); guard = onCleanup(@() fclose(fid)); % Stage the output.
fprintf(fid, 'window.nerveMesh=%s;', jsonencode(data)); clear guard; movefile(path + ".tmp", path, 'f'); % Publish in one operation.
%% 5. Static preview of the first station (same cutaway and colours as the page)
fig = figure(Visible="off", Color="w", Position=[50 50 880 570]); ax = axes(fig); hold(ax, 'on');
keys = ["cut","t1","cutMetal","t6","cut7"]; colours = [0.92 0.78 0.58; 0.88 0.50 0.42; 0.55 0.22 0.74; 0.48 0.65 0.92; 0.75 0.85 0.95];
for j = 1:numel(keys)
    if ~isfield(data.views{2}, keys(j)), continue, end
    part = data.views{2}.(keys(j));
    V = reshape(typecast(matlab.net.base64decode(part.xyz), 'single'), 3, [])'; F = double(reshape(typecast(matlab.net.base64decode(part.tri), 'uint32'), 3, [])') + 1;
    patch(ax, 'Vertices', V, 'Faces', F, 'FaceColor', colours(j,:), 'FaceAlpha', 1 - 0.6*(keys(j)=="cut7"), 'EdgeColor', [0.25 0.23 0.21], 'EdgeAlpha', 0.3, 'LineWidth', 0.3);
end
axis(ax, 'equal', 'tight'); view(ax, [1 1.2 1.5]); xlabel(ax, 'x (mm)'); ylabel(ax, 'y (mm)'); zlabel(ax, 'Along nerve (mm)');
title(ax, sprintf('3D mesh at station %+d · epineurium cut away', sections(1)));
exportgraphics(fig, fullfile(folder, out.patient.id + "_mesh_3d.png"), Resolution=150); close(fig);
end

function f = tetraFaces(T) % The four faces of every tetrahedron (rows of node indices).
f = [T(:,[1 2 3]); T(:,[1 2 4]); T(:,[1 3 4]); T(:,[2 3 4])];
end

function patchData = surfaceData(X, T, omit) % Free boundary of a set of tetrahedra, as base64 buffers.
[used, ~, compact] = unique(T(:));
tri = used(freeBoundary(triangulation(reshape(compact, size(T)), X(used,:)))); % Faces owned by one selected tetrahedron.
if nargin > 2 && ~isempty(omit), tri = tri(~ismember(sort(tri,2), omit, 'rows'),:); end
[nodes, ~, idx] = unique(tri(:));
patchData.xyz = matlab.net.base64encode(typecast(reshape(single(X(nodes,:)'), [], 1), 'uint8'));
patchData.tri = matlab.net.base64encode(typecast(reshape(uint32(reshape(idx, size(tri))' - 1), [], 1), 'uint8'));
end
