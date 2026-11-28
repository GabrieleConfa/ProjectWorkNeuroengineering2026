function stats_part4_exact()
%STATS_PART4_EXACT  Statistical study, part 4b: exact FEM solve of the final multi-contact patterns.
%   stats_part4_exact()
%
% Why
%   The patterns of part 4 were designed and checked on SUPERPOSED potentials, V = sum_c w_c V_c, with V_c the
%   production single-contact solutions. In production the idle contacts are insulating (D-07): in the solve
%   of contact c every other pad is an insulator, while in a pattern all its pads are conductors. The system
%   matrix differs, so superposition is only approximate (docs/design.md section 4; the reciprocity error of
%   the mutual resistances, up to 15 %, measures it). Here every final pattern is solved as it would really
%   be driven: all its contacts are conductors at once, each with its own source w_c, the idle contacts stay
%   insulating. The potential is then sampled on the same 402 fibre lines, and the Python side re-runs NEURON
%   on it (stats_part4_analyse.py) to see whether the selectivity survives.
%
% Input   results/stats/part4/patterns_final.csv (target, contact, w: weight normalised to the strongest
%         contact = +-1, written by stats_part4_analyse.py)
% Output  results/stats/part4/pattern_profiles_exact.h5 (same layout as results/block/UA01_fibre_profiles.h5;
%         "contact" 100 + T = pattern of fascicle T, per 1 A on its strongest contact), and
%         results/stats/part4/patterns_exact_contacts.csv (potential of every pattern contact).
% Run: matlab -batch "setup_paths; addpath('scripts/stats'); stats_part4_exact"   (~1 min per pattern)

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root);   setup_paths;
outDir = fullfile(root, 'results', 'stats', 'part4');
P = readtable(fullfile(outDir, 'patterns_final.csv'));
P = P(P.w ~= 0, :);
targets = unique(P.target)';
p = pw6_3d_params();   p.solve3d.solver = "pcg";
M = build3DModel(p, struct('savePatient', false, 'verbose', false));
S = load(fullfile(root, 'results', 'main3d', p.patient.id + "_3d.mat"), 'out');   out = S.out;
assert(size(M.tl.nodes_m, 2) == size(out.mesh.nodes_m, 2) && size(M.tl.tets, 2) == size(out.mesh.tets, 2), ...
       'The model built now does not have the production mesh: the comparison would not be fair.');
I0 = p.stim.unitCurrent_A;   tl = M.tl;   nAll = M.nAll;
Vp = zeros(nAll, numel(targets));
rows = {};
for k = 1:numel(targets)
    T = targets(k);   R = P(P.target == T, :);   t0 = tic;
    K = M.K0;   F = zeros(nAll, 1);
    for r = 1:height(R)
        es = find(M.elemSite == R.contact(r));
        if M.p.electrode.idleContacts == "insulating"           % this pad becomes a conductor
            K = K + assembleConductionP1(tl.nodes_m, tl.tets(:, es), (p.electrode.contactSigma_Spm - M.sIdle) * [1; 1; 1]);
        end
        Te = tl.tets(:, es);                                     % its own source, w_c * I0 over its volume
        F = F + accumarray(Te(:), reshape(repmat(R.w(r) * I0 / sum(M.vol(es)) * M.vol(es) / 4, 4, 1), [], 1), [nAll 1]);
    end
    u = zeros(nAll, 1);
    Kf = K(M.free, M.free);
    Lc = ichol(Kf, struct('type', 'ict', 'droptol', 1e-4, 'diagcomp', 1e-3));
    [u(M.free), flag, relres] = pcg(Kf, F(M.free), p.solve3d.pcgTol, 5000, Lc, Lc');
    if ~(flag == 0 || relres < 1e-8), u(M.free) = Kf \ F(M.free); end
    Ignd = -sum(K(M.gnd, :) * u - F(M.gnd));
    Vp(:, k) = u / I0;                                           % per 1 A on the strongest contact
    for r = 1:height(R)
        cn = unique(tl.tets(:, M.elemSite == R.contact(r)));
        rows{end+1, 1} = table(T, R.contact(r), R.w(r), mean(u(cn)) / I0, ...
            'VariableNames', {'target', 'contact', 'w', 'V_per_A'}); %#ok<AGROW>
    end
    fprintf('pattern F%d: %d contacts solved together, net current %.3f A per A, balance error %.1e %%  [%.0f s]\n', ...
            T, height(R), sum(R.w), 100 * abs(Ignd - sum(R.w) * I0) / max(abs(sum(R.w) * I0), I0), toc(t0));
end
writetable(vertcat(rows{:}), fullfile(outDir, 'patterns_exact_contacts.csv'));
% sample on the same fibre lines as results/block/UA01_fibre_profiles.h5 (same mesh, same block_params)
out.V_per_A = Vp;   out.solvedIds = 100 + targets(:);
b = block_params();   b.useMirror = false;
prof = sampleFibreProfiles(out, b);
[nL, nZ, nC] = size(prof.V_perA);
ref = fullfile(root, 'results', 'block', p.patient.id + "_fibre_profiles.h5");
xr = h5read(ref, '/x_m');   yr = h5read(ref, '/y_m');
assert(numel(xr) == nL && max(abs(xr(:) - prof.x_m(:))) < 1e-12 && max(abs(yr(:) - prof.y_m(:))) < 1e-12, ...
       'The fibre lines differ from the reference profile file.');
h5 = fullfile(outDir, 'pattern_profiles_exact.h5');
if isfile(h5), delete(h5); end
z0 = arrayfun(@(T) P.z0_mm(find(P.target == T, 1)) * 1e-3, targets);
put = @(name, val) h5put(h5, name, val);
put('/z_m', prof.z_m(:));   put('/x_m', prof.x_m(:));   put('/y_m', prof.y_m(:));
put('/fascicle', double(prof.fascicle(:)));   put('/contact_id', double(100 + targets(:)));
put('/mirrored_from', zeros(nC, 1));   put('/contact_z_m', z0(:));
h5create(h5, '/V_perA', [nZ nL nC], 'Datatype', 'single');
h5write(h5, '/V_perA', permute(prof.V_perA, [2 1 3]));
h5writeatt(h5, '/', 'source', 'exact multi-contact solves of the part-4 patterns (stats_part4_exact.m)');
fprintf('Wrote %s (%d patterns x %d fibres x %d samples)\n', h5, nC, nL, nZ);
end

function h5put(file, name, val)
h5create(file, name, size(val));   h5write(file, name, val);
end
