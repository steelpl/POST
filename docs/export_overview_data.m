%EXPORT_OVERVIEW_DATA Data for docs/post_overview.png (README figure).
% Runs the synthetic example of example_POST.m (fallback solver) and writes
% four csv files to docs/overview_data/, read by make_overview_figure.py.
% The README figure was made with GNU Octave 8.4, whose random numbers
% differ from MATLAB's, so a MATLAB run gives a similar but not identical
% picture. Run from the repository root.

cfg = config_POST(); cfg.parallelMode = 'none'; cfg.rngSeed = 1;
cfg.Thr = 0.05; cfg.maxLag = 8; cfg.solver = 'fallback';
[topo, row, col] = post_synthetic_catchment(20, 20, 1, 50);
C = prep_catchment(topo, row, col); nCell = numel(C.uIdx);
nCal = 365; nVal = 365; nT = nCal + nVal;
[SM, Rain] = post_synthetic_forcing(nCell, nT, 2);
Mdl = post_build_model(C, SM, Rain, cfg.maxLag);
truePars = [0.40, 8.0, min(4, Mdl.maxDays)];
Qtrue = post_simulate(truePars, Mdl, cfg.areaScaling);
if exist('OCTAVE_VERSION', 'builtin'); rand('state', 3); randn('state', 3); else; rng(3, 'twister'); end %#ok<RAND>
Qobs = Qtrue .* exp(0.3 * randn(nT, 1)) + 0.02 * mean(Qtrue) * rand(nT, 1);
MdlCal = post_build_model(C, SM(:, 1:nCal), Rain(:, 1:nCal), cfg.maxLag);
[optPars, Rcal] = fun_opt_para(MdlCal, Qobs(1:nCal), cfg);
Qsim = post_simulate(optPars, Mdl, cfg.areaScaling);
iv = nCal+1:nT; Rval = post_corr(Qobs(iv), Qsim(iv));
thrO = post_ecdf_threshold(Qobs(iv), 0.95); thrS = post_ecdf_threshold(Qsim(iv), 0.95);

% travel time to the outlet (hours) with the period-mean storage room,
% using the transfer formula of post_simulate
S2 = Mdl.S2; dos = Mdl.DOS; v = ~isnan(dos); dos(~v) = 0;
V0 = (sum(dos, 1) ./ sum(v, 1)) .* S2; Sa = optPars(1) * S2; Room = S2 + Sa - V0;
Savg = 0.5 * (Room(Mdl.giver) + Room(Mdl.recv));
TL = (Mdl.Kfl .* Savg.^0.7) ./ (optPars(2) * Mdl.KY);
Tt = zeros(1, nCell);
for d = 1:numel(Mdl.levels); e = Mdl.levels{d}; Tt(Mdl.giver(e)) = TL(e) + Tt(Mdl.recv(e)); end

out = fullfile('docs', 'overview_data'); if ~exist(out, 'dir'); mkdir(out); end
[r, c] = ind2sub(topo.siz, C.uIdx);
dlmwrite(fullfile(out, 'hero_cells.csv'), [r c Tt(:)/24], 'precision', 8);
[rg, cg] = ind2sub(topo.siz, C.uIdx(C.giver)); [rr, cr] = ind2sub(topo.siz, C.uIdx(C.recv));
dlmwrite(fullfile(out, 'hero_edges.csv'), [rg cg rr cr], 'precision', 8);
s = SM; s(isnan(s)) = 0; smm = sum(s, 1) ./ sum(~isnan(SM), 1);
dlmwrite(fullfile(out, 'hero_ts.csv'), [(1:nT)' mean(Rain, 1)' smm' Qobs Qsim], 'precision', 10);
dlmwrite(fullfile(out, 'hero_meta.csv'), [row col nCal thrO thrS Rcal Rval optPars truePars], 'precision', 10);
fprintf('R calibration %.3f, validation %.3f\n', Rcal, Rval);
