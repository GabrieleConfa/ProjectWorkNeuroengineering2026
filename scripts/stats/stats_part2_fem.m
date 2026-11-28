function stats_part2_fem(which)
%STATS_PART2_FEM  Statistical study, part 2b: full FEM of other patients and other pierce probabilities.
%   stats_part2_fem()          all configurations not yet on disk
%   stats_part2_fem(["S2"])    only these
%
% What it answers
%   Part 2a (stats_part2_insertion_mc.m) shows how the geometry changes (where the pads end up). This part
%   shows what that does to the ELECTRICAL results: for each configuration the whole 3D model is built
%   (build3DModel: anatomy, lead insertions, Gmsh mesh, FE system) and the 32 shank (intraneural) contacts
%   are solved; the cuff pads are left out (they sit on the nerve surface: the insertion does not move them).
%   For each contact: access resistance, tissue it sits in, and the activating function (AF) along the fibre
%   lines of every fascicle (same definition as part 1: cathodic, over one 1.15 mm internode, max along z,
%   AF10 = value reached by 10 % of the fascicle's fibres).
%
% Configurations (the reference UA01 = seed 1 with the default pierce setting is the production solution and
% is not recomputed; its numbers come from part 1)
%   S2, S3, S4        other generated patients (seed 2, 3, 4), default pierce setting (r50 = 0.38 mm)
%   S1_lowpierce      UA01's anatomy, r50 = 0.60 mm (only the largest fascicles are pierced)
%   S1_highpierce     UA01's anatomy, r50 = 0.25 mm (most fascicles are pierced head-on)
%   Everything else as in production (config/pw6_3d_params.m). The meshes are saved in results/mesh/ under
%   their own keys (the production mesh is not touched); nothing is written to results/main3d or data/.
%
% Outputs (results/stats/part2/fem/, git-ignored): <config>_contacts.csv (one row per shank contact),
%   <config>_af.mat (AF max per fibre line and contact, fibre fascicles and positions)
% Time: per configuration ~5 min of geometry and mesh + 32 pcg solves (~30 s each) + fibre sampling.

arguments
    which (1,:) string = strings(1, 0)
end
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root);   setup_paths;
outDir = fullfile(root, 'results', 'stats', 'part2', 'fem');   if ~isfolder(outDir), mkdir(outDir); end
cfg = struct('name', {"S2", "S3", "S4", "S1_lowpierce", "S1_highpierce"}, ...
             'seed', {2, 3, 4, 1, 1}, 'r50_m', {NaN, NaN, NaN, 0.60e-3, 0.25e-3});
if ~isempty(which), cfg = cfg(ismember([cfg.name], which)); end
internode_m = 1.15e-3;                                   % 10 um MRG fibre
b = block_params();   b.useMirror = false;               % fibre lines as in the block study, no mirroring

for c = cfg
    if isfile(fullfile(outDir, c.name + "_contacts.csv")), fprintf('%s already done\n', c.name); continue; end
    t0 = tic;
    p = pw6_3d_params();
    p.patient.id = "TOY_" + c.name;   p.patient.seed = c.seed;
    p.solve3d.solver = "pcg";
    if ~isnan(c.r50_m), p.insertion = struct('pierceR50_m', c.r50_m); end
    fprintf('\n===== %s (seed %d, r50 %s) =====\n', c.name, c.seed, num2str(c.r50_m * 1e3));
    try
        M = build3DModel(p, struct('savePatient', false, 'verbose', false));
    catch err
        fprintf('%s: model could not be built: %s\n', c.name, err.message);
        writelines("FAILED: " + err.message, fullfile(outDir, c.name + "_FAILED.txt"));
        continue
    end
    ids = M.sites.id(string(M.sites.type) == "intraneural");
    [V, res] = solve3DContacts(M, ids, struct('verbose', false));
    fprintf('   %d contacts solved  [%.0f s]\n', numel(ids), toc(t0));
    % the out struct that sampleFibreProfiles expects (same fields as main_pipeline_3d writes)
    out = struct('params', M.p, 'patient', M.patient, 'sites', M.sites, 'solvedIds', ids, 'results', res, ...
        'mesh', struct('nodes_m', M.tl.nodes_m, 'tets', uint32(M.tl.tets), 'elemCell', uint32(M.elemCell), ...
                       'nOriginalNodes', M.nN, 'dupOf', uint32(M.tl.dupOf)), ...
        'cells', struct('tissue', M.geom.cellTissue, 'fascicle', M.geom.cellFascicle, 'site', M.geom.cellSite, ...
                        'zone', M.geom.cellZone), ...
        'V_per_A', V, 'current_A', p.stim.unitCurrent_A, 'created', string(datetime("now")));
    b.patientId = p.patient.id;
    prof = sampleFibreProfiles(out, b);
    % activating function, cathodic, over one internode, maximum along every fibre line [V/m^2 per uA]
    m = round(internode_m / b.profileStepZ_m);   d = m * b.profileStepZ_m;
    Vp = double(prof.V_perA);                            % nL x nZ x nC
    af = -(Vp(:, 1:end-2*m, :) - 2 * Vp(:, 1+m:end-m, :) + Vp(:, 1+2*m:end, :)) / d^2;
    afmax = squeeze(max(af, [], 2)) * 1e-6;              % nL x nC
    contact = prof.contactId(:);   fascicle = prof.fascicle(:);   x_mm = prof.x_m(:) * 1e3;   y_mm = prof.y_m(:) * 1e3;
    fasArea_mm2 = pi * M.patient.fascicles.rEndo_m.^2 * 1e6;
    save(fullfile(outDir, c.name + "_af.mat"), 'afmax', 'contact', 'fascicle', 'x_mm', 'y_mm', 'fasArea_mm2');
    T = res(:, {'id', 'location', 'R_kOhm'});
    T.station = M.sites.section(ismember(M.sites.id, ids));
    T.config = repmat(c.name, height(T), 1);   T.seed = repmat(c.seed, height(T), 1);
    T.r50_mm = repmat(c.r50_m * 1e3, height(T), 1);
    writetable(T, fullfile(outDir, c.name + "_contacts.csv"));
    fprintf('   done %s: %d fibre lines, R %.1f-%.1f kOhm  [%.0f s]\n', c.name, numel(fascicle), min(T.R_kOhm), ...
            max(T.R_kOhm), toc(t0));
    clear M V out prof Vp af
end
end
