%% STATS_PART1_FEM_EXTRACT  Statistical study, part 1: every electrical quantity of the solved 3D model.
%
% What it does
%   Reads the solved model of the reference patient (results/main3d/<id>_3d.mat, all 48 contacts,
%   written by main_pipeline_3d) and extracts, for every contact (nothing is solved again):
%     - position: type (shank = intraneural, cuff), station, z, radius, polar angle, tissue it sits in;
%     - access resistance R = V_contact / I [kOhm] (the model is purely resistive, quasi-static: the
%       "impedance" of a contact at the stimulation frequencies is this resistance, D-04 / Horn 2023
%       caveat in docs/parameters.md), the spread of the potential over the contact and the current
%       balance error (checks of the solution);
%     - mutual (transfer) resistance R_ij = mean potential of contact j / current injected by contact
%       i [kOhm]: the full 48 x 48 matrix. R_ii is the access resistance. It says how much one
%       contact "sees" another (cross-talk when several contacts are driven, recording of one contact
%       by another);
%     - field exposure for safety: |E| reached in the most exposed 1e-3 mm^3 of endoneurium,
%       epineurium and muscle, and the largest field across the perineurium, per uA
%       (src/safety/fieldExposure.m), and from it the current at which each field level of
%       p.safety.fieldLevels_Vpm is reached in that volume (linear model: E scales with I).
%   The activating function along the fibres (which fascicle each contact drives) is computed from
%   the fibre profiles in Python: scripts/stats/stats_part1_analyse.py, which also builds the Excel
%   workbook and the figures from the CSV files written here.
%
% Outputs (results/stats/part1/, git-ignored)
%   contacts_fem.csv          one row per contact: position, R, checks, field exposure
%   mutual_resistance_kOhm.csv  48 x 48 matrix (row = injecting contact, column = observed contact)
%
% Run: matlab -batch "setup_paths; run('scripts/stats/stats_part1_fem_extract.m')"
% Time: ~1 min to load + about 30 s per contact for the field exposure (48 contacts).

clear;
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root);   setup_paths;
patientId = "UA01";
outDir = fullfile(root, 'results', 'stats', 'part1');   if ~isfolder(outDir), mkdir(outDir); end
mm = 1e-3;   uA = 1e-6;

S = load(fullfile(root, 'results', 'main3d', patientId + "_3d.mat"), 'out');   out = S.out;
p = out.params;   sites = out.sites;   res = out.results;
ids = out.solvedIds(:)';   nC = numel(ids);
fprintf('Loaded %s: %d contacts solved, %d nodes\n', patientId, nC, size(out.V_per_A, 1));

%% 1. Contact table: position, access resistance, checks ---------------------------------------------
T = table();
for j = 1:nC
    s = sites(sites.id == ids(j), :);   r = res(res.id == ids(j), :);
    row = table(ids(j), string(s.type), s.section, s.z_m / mm, s.r_m / mm, s.theta_deg, string(r.location), ...
                r.R_kOhm, r.spread_pct, r.conservErr_pct, ...
                'VariableNames', {'contact', 'type', 'station', 'z_mm', 'radius_mm', 'theta_deg', 'location', ...
                                  'R_access_kOhm', 'V_spread_pct', 'current_balance_err_pct'});
    T = [T; row]; %#ok<AGROW>
end
T.type(T.type == "intraneural") = "shank";

%% 2. Mutual resistance matrix ------------------------------------------------------------------------
% nodes of each contact in the thin-layer mesh (out.mesh = mesh after the perineurium node duplication,
% the rows of V_per_A); the potential of a contact is the mean over its nodes (an idle contact is
% insulating, D-07, so its potential is that of the tissue it touches, averaged over its volume)
elemSite = out.cells.site(out.mesh.elemCell);   elemSite = elemSite(:)';
nodesOf = cell(1, nC);
for j = 1:nC, nodesOf{j} = unique(out.mesh.tets(:, elemSite == ids(j))); end
Rm = zeros(nC);
for i = 1:nC
    u = double(out.V_per_A(:, i));                     % potential [V] for 1 A on contact i
    for j = 1:nC, Rm(i, j) = mean(u(nodesOf{j})) / 1e3; end   % [kOhm]
end
fprintf('Mutual resistance: diagonal vs stored R, max difference %.2e kOhm; asymmetry max %.2f %%\n', ...
        max(abs(diag(Rm) - T.R_access_kOhm)), 100 * max(abs(Rm - Rm') ./ max(abs(Rm), 1e-12), [], 'all'));
writetable(array2table(Rm, 'VariableNames', compose('AS%d', ids), 'RowNames', compose('AS%d', ids)), ...
           fullfile(outDir, 'mutual_resistance_kOhm.csv'), 'WriteRowNames', true);

%% 3. Field exposure per contact (safety) -------------------------------------------------------------
levels = [1e4 3e4 1e5 3e5];                            % [V/m] = 100, 300, 1000, 3000 V/cm (p.safety, assumed)
vol0 = 1e-12;                                          % [m^3] = 1e-3 mm^3, the "critical volume" (assumed)
tis = ["endoneurium" "epineurium" "muscle"];
Ecrit = nan(nC, 3);   Eperi = nan(nC, 1);
for j = 1:nC
    tic;
    fx = fieldExposure(out, ids(j), 1);
    for t = 1:3
        cv = fx.cumVol_m3{t};   E = fx.E_perA{t};
        k = find(cv >= vol0, 1);                       % |E| exceeded in the most exposed vol0 of this tissue
        if ~isempty(k), Ecrit(j, t) = E(k) * uA; end   % [V/m per uA]
    end
    if ~isempty(fx.periField_perA), Eperi(j) = fx.periField_perA(1) * uA; end
    fprintf('   AS %2d: E(1e-3 mm^3) endo %.0f, epi %.0f V/m per uA, perineurium peak %.0f V/m per uA  [%.0f s]\n', ...
            ids(j), Ecrit(j, 1), Ecrit(j, 2), Eperi(j), toc);
end
for t = 1:3, T.("E_" + tis(t) + "_Vpm_per_uA") = Ecrit(:, t); end
T.E_perineurium_peak_Vpm_per_uA = Eperi;
% current at which the most exposed 1e-3 mm^3 of endoneurium reaches each field level [uA]
for L = levels
    T.("I_endo_" + string(L / 100) + "Vpcm_uA") = L ./ T.E_endoneurium_Vpm_per_uA;
end
writetable(T, fullfile(outDir, 'contacts_fem.csv'));
fprintf('Wrote %s\n', outDir);
