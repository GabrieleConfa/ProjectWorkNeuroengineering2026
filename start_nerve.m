function start_nerve(action)
%START_NERVE  Single entry point of the project: press Run (or type start_nerve) and everything is regenerated.
%   start_nerve            run the whole chain below, then open the 3D viewer in Chrome
%   start_nerve("open")    only reopen the viewer in Chrome (no calculation)
%   start_nerve("study")   run the whole chain AND the numerical studies (convergence, PDMS, insertion): slow
%
% Steps (each one is a script of this project; their headers explain them):
%   1. tests            runtests('tests')                      all tests must pass before anything else is trusted
%   2. model + solve    main_pipeline_3d                       patient, random lead insertions, Gmsh mesh, 48 FEM solves
%   3. viewer data      export_viewer_data                     fields of the 48 contacts for viewer/index.html
%   4. studies (opt.)   run_convergence_3d, run_pdms_sensitivity_3d, run_insertion_3d
%   5. open             viewer/index.html in Google Chrome
% Time: the first run meshes (minutes) and solves 48 contacts (about 25 min); the mesh is reused afterwards.
arguments
    action (1,1) string {mustBeMember(action,["run","open","study"])} = "run" % What to do.
end
root = fileparts(mfilename('fullpath')); cd(root); % Work from the project folder.
setup_paths; % Add src/, config/ and scripts/ to the path.
viewer = fullfile(root,'viewer','index.html'); % The interactive 3D viewer (opens from disk).
if action == "open", openInChrome(viewer); return, end
t0 = tic; % Total time.
%% 1. Tests
fprintf('\n=== 1/5 Tests ===\n'); res = runtests('tests'); % Analytical FEM checks, geometry, patients, insertion, safety.
assert(all([res.Passed]),'start_nerve:tests','%d test(s) failed: fix them before running the model.',nnz(~[res.Passed]));
%% 2. Patient, insertions, mesh and FEM solutions
fprintf('\n=== 2/5 Model and 48 solves (main_pipeline_3d) ===\n'); main_pipeline_3d; % Writes results/main3d/*.mat and figures.
%% 3. Viewer data
fprintf('\n=== 3/5 Viewer data (export_viewer_data) ===\n'); export_viewer_data; % Writes results/viewer/<patient>/.
%% 4. Numerical studies (slow, optional)
if action == "study"
    fprintf('\n=== 4/5 Studies ===\n');
    run_convergence_3d; run_pdms_sensitivity_3d; run_insertion_3d; % Mesh convergence, PDMS/sleeve sensitivity, insertion Monte Carlo.
else
    fprintf('\n=== 4/5 Studies skipped (use start_nerve("study")) ===\n');
end
%% 5. Open the viewer
fprintf('\n=== 5/5 Opening the viewer ===\n'); openInChrome(viewer);
fprintf('\nDone in %.1f min.\n',toc(t0)/60);
end

function openInChrome(file) % Open a local page in Google Chrome (macOS), falling back to the default browser.
if ~isfile(file), warning('start_nerve:noPage','%s does not exist: run start_nerve first.',file); return, end
if ismac, status = system(sprintf('open -a "Google Chrome" "%s"',file)); else, status = 1; end % Chrome on macOS.
if status ~= 0, web(file,'-browser'); end % Default browser otherwise.
end
