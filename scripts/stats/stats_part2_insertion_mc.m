function stats_part2_insertion_mc(seeds, tag, only)
%STATS_PART2_INSERTION_MC  Statistical study, part 2a: lead insertion on many generated patients x pierce settings.
%   stats_part2_insertion_mc(seeds, tag)   e.g. stats_part2_insertion_mc(1:5, "a")
%
% What it answers
%   (1) How different are the patients our generator produces (same literature totals, different seeds)?
%   (2) What does the pierce probability change in where the electrode ends up?
%   Geometry only (no FEM): for every patient and every pierce setting, the production insertion scenario
%   is drawn several times with different random streams, exactly as the 3D model draws it
%   (src/mesh/gmshAnatomy.m -> src/insertion/insertionScenario.m: one accepted lead per station, the first
%   random insertion that crosses the nerve wall to wall with its four pads inside the nerve).
%
% Settings (pierce law P = 1/(1 + (r50/r)^6) * cos(gamma)^2, src/insertion/pierceProbability.m; only r50 varies)
%   never    r50 = 1 m      no fascicle is ever pierced (the lead always bends around)
%   low      r50 = 0.60 mm  only the largest fascicles are pierced
%   default  r50 = 0.38 mm  production value (config/insertionParams.m)
%   high     r50 = 0.25 mm  most fascicles are pierced head-on
%   always   r50 = 1 nm     the size is no barrier (only the contact angle, cos^2, still matters)
%   Every setting x patient is drawn nReps times (insertion seed = 20261124 + 100 * rep). Numerical speed-up
%   for the study: ip.maxSteps = 2000 (20 mm of lead path instead of 80 mm): a lead that has not reached a
%   wall by then is caught in a loop between two fascicles and is rejected anyway.
%
% Outputs (results/stats/part2/mc/, git-ignored), one set of CSV files per patient, suffix <tag>_s<seed>, written as
% soon as that patient is done (done_<tag>_s<seed>.txt marks it; done patients are skipped on a re-run). The Python
% analysis merges all files.
%   patients_<tag>.csv   one row per patient and fascicle: area, centre, distance from the nerve centre
%   stations_<tag>.csv   one row per (patient, setting, rep, station): attempts, fascicles pierced / slid
%                        around, pads inside a fascicle and which fascicle, lateral deviation of the lead
%   reach_<tag>.csv      one row per (patient, setting, rep, fascicle): pads inside it, distance from the
%                        fascicle to the nearest pad (0 = a pad is inside)
%   failed_<tag>.csv     scenarios that could not be built (no valid insertion in 3000 draws)
% Run: matlab -batch "setup_paths; addpath('scripts/stats'); stats_part2_insertion_mc(1:5, 'a')"
%      a third argument restricts the settings, e.g. stats_part2_insertion_mc(4, 'c', "never") (files <tag>_s4_never)

arguments
    seeds (1,:) double
    tag (1,1) string
    only (1,:) string = strings(1, 0)                    % optional subset of settings, e.g. "never" (to run the
end                                                      % settings of one crowded patient in parallel processes)
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root);   setup_paths;
outDir = fullfile(root, 'results', 'stats', 'part2', 'mc');   if ~isfolder(outDir), mkdir(outDir); end
settings = struct('name', {"never", "low", "default", "high", "always"}, ...
                  'r50_m', {1, 0.60e-3, 0.38e-3, 0.25e-3, 1e-9});
if ~isempty(only), settings = settings(ismember([settings.name], only)); end
nReps = 3;
mm = 1e-3;
for s = seeds                                            % one set of files per patient, written as soon as that
    ftag = tag + "_s" + s;                               % patient is done (a stopped run loses one patient at most;
    if ~isempty(only), ftag = ftag + "_" + strjoin(only, "_"); end
    if isfile(fullfile(outDir, "done_" + ftag + ".txt"))  % patients already on disk are skipped)
        fprintf('seed %d already done\n', s);   continue
    end
    P = {};  S = {};  R = {};  Fl = {};
    for k = 1:numel(settings)
        for rep = 1:nReps
            p = pw6_3d_params();
            p.patient.id = sprintf("MC%02d", s);   p.patient.seed = s;
            p.insertion = struct('pierceR50_m', settings(k).r50_m, 'seed', 20261124 + 100 * rep, 'maxSteps', 2000);
            t0 = tic;
            try
                [q, patient] = gmshAnatomy(p);
            catch err
                Fl{end+1, 1} = table(s, string(settings(k).name), rep, string(err.message), ...
                    'VariableNames', {'patient_seed', 'setting', 'rep', 'reason'}); %#ok<AGROW>
                fprintf('seed %d %s rep %d: FAILED (%s)\n', s, settings(k).name, rep, err.message);
                continue
            end
            sc = q.geometry.scenario;   polys0 = sc.polys0;   nF = numel(polys0);
            if ~any(cellfun(@(t) t.patient_seed(1) == s, P))    % patient anatomy, once per patient (from the
                                                                 % first draw that succeeds: polys0 does not
                                                                 % depend on the insertion)
                c = cell2mat(cellfun(@(o) mean(o, 1), polys0(:), 'UniformOutput', false));
                area = cellfun(@(o) polyarea(o(:,1), o(:,2)), polys0(:));
                P{end+1, 1} = table(repmat(s, nF, 1), (1:nF)', area / mm^2, c(:,1) / mm, c(:,2) / mm, ...
                    vecnorm(c, 2, 2) / mm, repmat(q.geometry.tPeri_m * 1e6, nF, 1), ...
                    'VariableNames', {'patient_seed', 'fascicle', 'area_mm2', 'x_mm', 'y_mm', 'r_centre_mm', 'tPeri_um'}); %#ok<AGROW>
            end
            nearest = inf(1, nF);   nPadsIn = zeros(1, nF);
            for st = sc.stations
                pads = st.padXY;   tis = st.padTissue(:)';
                v = [-st.u(2) st.u(1)];   lat = (st.path - st.path(1, :)) * v';
                S{end+1, 1} = table(s, string(settings(k).name), settings(k).r50_m / mm, rep, st.section, st.attempts, ...
                    nnz(st.pierce), nnz(st.deflect), nnz(st.displace), nnz(tis > 0), ...
                    string(strjoin(compose('%d', tis), ' ')), max(abs(lat)) / mm, ...
                    'VariableNames', {'patient_seed', 'setting', 'r50_mm', 'rep', 'station', 'attempts', ...
                    'fascicles_pierced', 'fascicles_slid_around', 'fascicles_displaced', 'pads_in_fascicle', ...
                    'pad_tissue', 'max_lateral_deviation_mm'}); %#ok<AGROW>
                for f = 1:nF                                     % distance from each fascicle (displaced
                    o = st.polys{f};                             % outline at this station) to the nearest pad
                    for j = 1:size(pads, 1)
                        if tis(j) == f, d = 0; nPadsIn(f) = nPadsIn(f) + 1;
                        else, d = min(vecnorm(o - pads(j, :), 2, 2)); end
                        nearest(f) = min(nearest(f), d);
                    end
                end
            end
            R{end+1, 1} = table(repmat(s, nF, 1), repmat(string(settings(k).name), nF, 1), repmat(rep, nF, 1), ...
                (1:nF)', nPadsIn(:), nearest(:) / mm, 'VariableNames', ...
                {'patient_seed', 'setting', 'rep', 'fascicle', 'pads_inside', 'distance_to_nearest_pad_mm'}); %#ok<AGROW>
            fprintf('seed %d %-7s rep %d: %d pads in fascicles, %d fascicles pierced  [%.0f s]\n', s, settings(k).name, ...
                    rep, sum(nPadsIn), sum(cellfun(@(t) t.fascicles_pierced, S(end-7:end))), toc(t0));
        end
    end
    if ~isempty(P), writetable(vertcat(P{:}), fullfile(outDir, "patients_" + ftag + ".csv")); end
    if ~isempty(S), writetable(vertcat(S{:}), fullfile(outDir, "stations_" + ftag + ".csv")); end
    if ~isempty(R), writetable(vertcat(R{:}), fullfile(outDir, "reach_" + ftag + ".csv")); end
    if ~isempty(Fl), writetable(vertcat(Fl{:}), fullfile(outDir, "failed_" + ftag + ".csv")); end
    writelines(string(datetime("now")), fullfile(outDir, "done_" + ftag + ".txt"));
    fprintf('Wrote seed %d (%s)\n', s, ftag);
end
end
