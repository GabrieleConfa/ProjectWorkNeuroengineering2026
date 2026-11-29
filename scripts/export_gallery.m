%% EXPORT_GALLERY  Figures and mesh data for the pages viewer/figure.html and viewer/mesh.html.
%
% Purpose: from the solved model results/main3d/<id>_3d.mat writes
%   results/main3d/<id>_fascicle_map.png   anatomy of the section + table of fascicle dimensions (plotFascicleMap)
%   results/main3d/<id>_mesh.js            exterior faces of the real tetrahedra, read by viewer/mesh.html (exportMeshView)
%   results/main3d/<id>_mesh_3d.png        static preview of the same mesh
% Inputs:  results/main3d/<id>_3d.mat (written by main_pipeline_3d). Usage: export_gallery  or  export_gallery("UA01").
function export_gallery(patientId)
%% 1. Locate the solved model
if nargin == 0, patientId = "UA01"; end
root = fileparts(fileparts(mfilename('fullpath'))); addpath(root); setup_paths; % Project root and paths.
folder = fullfile(root, 'results', 'main3d'); file = fullfile(folder, patientId + "_3d.mat");
assert(isfile(file), 'export_gallery:missing', '%s not found: run main_pipeline_3d first.', file);
s = load(file, 'out'); out = s.out;
%% 2. Fascicle map and dimensions
fig = plotFascicleMap(out.patient, fullfile(folder, patientId + "_fascicle_map.png")); close(fig);
%% 3. Tetrahedral mesh for the browser page and its preview
exportMeshView(out, folder);
fprintf('Gallery data written in %s\n', folder);
end
