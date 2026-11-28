%% RUN_PDMS_SENSITIVITY_3D  How much do the PDMS, the sleeve length and the end planes change the results?
%
% Why
%   Three modelling choices of the Gmsh model (D-14, D-17) have no data behind them:
%     - the PDMS of the lead bodies and of the sleeve is an insulator (1e-7 S/m stand-in). Unfilled PDMS is
%       ~1e-12 S/m, but filled (conductive) PDMS exists: which one the device uses is not known;
%     - the oval PDMS sleeve is as long as the cuff assumed by the group (50 mm);
%     - the end planes of the model (z = +/- 35 mm) are insulated (D-17); they were grounded before.
%   This study changes one of them at a time on the production patient and reports the access resistance
%   of three test contacts and where the injected current leaves the model (end planes or the lateral
%   surface of the muscle). Ported on 2026-11-28 from Marco's scripts/run_pdms_sensitivity.m (branch
%   cuff-oval-viewer-convergence, 274b485), rewritten on build3DModel / solve3DContacts so that it runs
%   on our model (UA01, 70 mm, insulated ends). His results on his model are in docs/numerical_accuracy.md.
%
% Cases (one change from the production parameters config/pw6_3d_params.m per case)
%   baseline            PDMS 1e-7 S/m, sleeve 50 mm, end planes insulated (= production)
%   PDMS 1e-3, 1e-1     conductive PDMS (lead bodies and sleeve)
%   sleeve 36, 22 mm    shorter sleeve (must still cover the contacts, |z| <= 10.4 mm): NEW MESHES
%   ends grounded       the D-04 boundary condition used until 2026-11-27
%   The PDMS cases reuse the production mesh (results/mesh/: the conductivity does not enter the mesh).
%   The sleeve cases and the grounded-ends case are meshed once each (the sleeve length and the grounded
%   nodes are part of the mesh data, so of its key) and saved there under their own key: these cases also
%   carry the Gmsh remeshing noise, about 1 % on R (docs/numerical_accuracy.md §2). The production mesh is
%   never touched, and nothing is written to results/main3d.
%
% Outputs (results/sensitivity3d/): pdms_sensitivity.csv, pdms_sensitivity.png
% Run: setup_paths; run_pdms_sensitivity_3d
% Time: the two sleeve meshes take minutes each; every case then solves 3 contacts (pcg, ~30 s each).

clear;  close all;
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);  setup_paths;
outDir = fullfile(root, 'results', 'sensitivity3d');   if ~isfolder(outDir), mkdir(outDir); end
testIds = [1 2 5];                       % AS1, AS2 (shank, intraneural) and AS5 (cuff pad), as in run_convergence_3d
mm = 1e-3;

cases = { 'baseline (production)',   struct();
          'PDMS 1e-3 S/m',           struct('pdms', 1e-3);
          'PDMS 1e-1 S/m',           struct('pdms', 1e-1);
          'sleeve 36 mm',            struct('sleeve', 36e-3);
          'sleeve 22 mm',            struct('sleeve', 22e-3);
          'end planes grounded',     struct('ends', "ground") };
rows = {};
for c = 1:size(cases, 1)
    name = cases{c, 1};   ch = cases{c, 2};
    p = pw6_3d_params();   p.solve3d.solver = "pcg";   p.solve3d.saveSingle = false;
    if isfield(ch, 'pdms'),   p.electrode.pdmsSigma_Spm = ch.pdms; end
    if isfield(ch, 'sleeve'), p.cuff.length_m = ch.sleeve; end
    if isfield(ch, 'ends'),   p.domain.endBC = ch.ends; end
    fprintf('\n=== %s ===\n', name);
    M = build3DModel(p, struct('savePatient', false, 'verbose', false));
    [V, res] = solve3DContacts(M, testIds, struct('verbose', false));
    % where the current leaves: the current through each grounded node, split into the lateral surface
    % of the muscle (the outer cylinder, same test as build3DModel; its rim at z = +/- L/2 included) and
    % the end planes (every other grounded node; they exist only in the "ends grounded" case)
    Rout = max(M.patient.nerveSemiAxes_m) * p.domain.outerRadiusFactor;
    xg = M.tl.nodes_m(1:2, M.gnd);
    isEnd = ~(abs(hypot(xg(1, :), xg(2, :)) - Rout) < 1e-9 * max(1, Rout / 1e-3));
    for j = 1:numel(testIds)
        es = find(M.elemSite == testIds(j));
        K = M.K0 + assembleConductionP1(M.tl.nodes_m, M.tl.tets(:, es), (p.electrode.contactSigma_Spm - M.sIdle) * [1; 1; 1]);
        Te = M.tl.tets(:, es);   I0 = p.stim.unitCurrent_A;
        F = accumarray(Te(:), reshape(repmat(I0 / sum(M.vol(es)) * M.vol(es) / 4, 4, 1), [], 1), [M.nAll 1]);
        Ig = -(K(M.gnd, :) * double(V(:, j)) - F(M.gnd));
        rows{end+1, 1} = table(string(name), testIds(j), res.R_kOhm(j), 100 * sum(Ig(isEnd)) / I0, ...
            100 * sum(Ig(~isEnd)) / I0, res.conservErr_pct(j), p.electrode.pdmsSigma_Spm, p.cuff.length_m / mm, ...
            string(p.domain.endBC), 'VariableNames', {'case', 'contact', 'R_kOhm', 'current_endPlanes_pct', ...
            'current_lateral_pct', 'current_balance_err_pct', 'pdmsSigma_Spm', 'sleeve_mm', 'endBC'}); %#ok<SAGROW>
        fprintf('   AS %d: R = %.2f kOhm, current to the end planes %.1f %%, to the lateral surface %.1f %%\n', ...
                testIds(j), res.R_kOhm(j), rows{end}.current_endPlanes_pct, rows{end}.current_lateral_pct);
    end
    clear M V
end
T = vertcat(rows{:});
base = T(T.case == cases{1, 1}, :);
T.R_change_pct = 100 * (T.R_kOhm ./ base.R_kOhm(match(T.contact, base.contact)) - 1);
writetable(T, fullfile(outDir, 'pdms_sensitivity.csv'));   disp(T);

% figure: R change per case and contact (left), share of the current through the end planes (right)
fig = figure(Visible = "off", Color = "w", Position = [60 60 1300 520]);
tl = tiledlayout(fig, 1, 2, TileSpacing = "compact");
names = string(cases(:, 1));   cat = categorical(names, names);
ax = nexttile(tl);
Rc = reshape(T.R_change_pct, numel(testIds), [])';
bar(ax, cat, Rc);   grid(ax, 'on');   ylabel(ax, 'Change of the access resistance vs baseline (%)');
legend(ax, compose('AS%d', testIds), Location = 'southwest');   title(ax, 'Access resistance');
set(ax, FontSize = 12);
ax = nexttile(tl);
Ce = reshape(T.current_endPlanes_pct, numel(testIds), [])';
bar(ax, cat, Ce);   grid(ax, 'on');   ylabel(ax, 'Current leaving through the end planes (%)');
legend(ax, compose('AS%d', testIds), Location = 'northwest');   title(ax, 'Where the current leaves the model');
set(ax, FontSize = 12);
exportgraphics(fig, fullfile(outDir, 'pdms_sensitivity.png'), Resolution = 170);   close(fig);
fprintf('Wrote %s\n', outDir);

function idx = match(a, b)
%MATCH Index into b of every element of a (b has unique values).
[~, idx] = ismember(a, b);
end
