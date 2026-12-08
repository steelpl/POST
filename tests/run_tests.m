function run_tests()
%RUN_TESTS Regression tests: refactored POST functions vs the original v1.0 code.
%
%   Runs in MATLAB (R2016b or later) or GNU Octave (>= 7). In Octave the
%   folder tests/octave_shims supplies digraph/rmnode/distances and the
%   other MATLAB-only functions used by the legacy reference code.
%
%   Compares, on random synthetic D8 catchments:
%     1) upstream edge detection          (exact)
%     2) simulated flow series and -R     (relative tolerance 1e-9); with
%        missing soil moisture, MATLAB's distances() stops v1.0 with
%        'Graph edge weights contain NaN', which is recorded instead
%     3) maximum lag days from NRCS lag   (exact)
%     4) daily averaging of HRS records   (exact, incl. 09:00 records)
%     5) contingency table                (exact)
%   and checks single-cell catchments, p = 1 and genDateList.

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'functions'));
addpath(fullfile(here, 'legacy'));
if exist('OCTAVE_VERSION', 'builtin')
    addpath(fullfile(here, 'octave_shims'));
end

nFail = 0;
tol = 1e-9;

%% 1-3) Catchments, kernel and lag bound
cases = {
%   nr  nc  seed  minCells  nT   withNaN
    12  12   1     15       200   false
    15  10   2     30       300   false
    20  20   3     60       250   true
    10  14   4      8       150   true
    };
parsList = [0.42 6.66 5; 1.5 3.0 8; 0.0 20 3; 0.9 12 1; 2.0 30 12];

for ic = 1:size(cases, 1)
    [nr, nc, seed, minCells, nT, withNaN] = cases{ic, :};
    [topo, row, col] = post_synthetic_catchment(nr, nc, seed, minCells);
    C = prep_catchment(topo, row, col);

    % 1) upstream edges
    Eleg = legacy_upSlopeIdx_core(struct('ix', topo.ix, 'ixc', topo.ixc), ...
        zeros(topo.siz), row, col);
    nFail = nFail + check(isequal(Eleg, C.edgesGlobal), ...
        sprintf('case %d: upstream edges (%d cells)', ic, numel(C.uIdx)));

    % inputs
    nCell = numel(C.uIdx);
    SM = 0.05 + 0.4 * rand(nCell, nT);
    Rain = rand(nCell, nT) .* (rand(nCell, nT) > 0.6) * 60;
    if withNaN
        SM(rand(nCell, nT) < 0.05) = NaN;
        Rain(rand(nCell, nT) < 0.02) = NaN;
    end
    Q = rand(nT, 1) * 1e6;
    Mdl = post_build_model(C, SM, Rain);

    % 2) simulation kernel
    for ip = 1:size(parsList, 1)
        pars = parsList(ip, :);
        qNew = post_simulate(pars, Mdl, 'legacy');
        p = pars(3);
        fNew = -post_corr(Q(p+1:end), qNew(p+1:end));
        try
            [fLeg, qLeg] = legacy_fun_cost(pars, row, col, Q, C.flowDist, C.slope, ...
                zeros(topo.siz), C.edgesGlobal, C.uIdx, C.CN, SM, Rain, C.meanSlope);
        catch err
            % MATLAB's distances() refuses NaN edge weights, which v1.0 produces
            % when soil moisture is missing over a whole averaging window.
            ok = withNaN && ~isempty(strfind(err.message, 'NaN')) && all(isfinite(qNew));
            nFail = nFail + check(ok, sprintf( ...
                'case %d, pars [%g %g %g]: v1.0 stops (NaN edge weights), new code finite', ic, pars));
            continue
        end
        if p == 1
            % original returns NaN for p = 1 (0/0 weight); new code is finite
            ok = all(isnan(qLeg)) && all(isfinite(qNew));
            nFail = nFail + check(ok, sprintf('case %d, p = 1: legacy NaN, new finite', ic));
        else
            sameNaN = isequal(isnan(qNew), isnan(qLeg));
            relErr = max(abs(qNew - qLeg)) / max(max(abs(qLeg)), eps);
            sameR = abs(fNew - fLeg) < tol || (isnan(fNew) && isnan(fLeg));
            ok = sameNaN && relErr < tol && sameR;
            nFail = nFail + check(ok, sprintf( ...
                'case %d, pars [%g %g %g]: flow series (max rel. err %.1e), R %.6f vs %.6f', ...
                ic, pars, relErr, -fNew, -fLeg));
        end
    end

    % 3) lag bound
    mLeg = legacy_max_days(C.edgesGlobal, C.flowDist, C.uIdx, C.S2, C.slope, ...
        C.meanSlope, zeros(topo.siz), row, col);
    mNew = post_max_travel_days(C);
    nFail = nFail + check(mNew == max(mLeg, 1), ...
        sprintf('case %d: maxDays %d (legacy %d)', ic, mNew, mLeg));
end

%% Single-cell catchment
topo1.siz = [3 3]; topo1.cellDeg = 0.05;
topo1.ix = [1; 2]; topo1.ixc = [2; 3];      % cell 5 receives nothing
topo1.flowDist = rand(9, 1); topo1.slope = rand(9, 1) * 0.01;
topo1.elev = rand(9, 1) * 100; topo1.CN = 70 * ones(9, 1);
C1 = prep_catchment(topo1, 2, 2);
M1 = post_build_model(C1, 0.1 + 0.3 * rand(1, 50), 20 * rand(1, 50));
q1 = post_simulate([0.5 5 3], M1);
nFail = nFail + check(numel(C1.uIdx) == 1 && all(isfinite(q1)), 'single-cell catchment');

%% 4) HRS daily averaging
dn0 = datenum(1991, 1, 1, 9, 0, 0);
dateNum = (dn0:dn0 + 59)';
t = [datenum(1990, 12, 30, 0, 0, 0):1/24:datenum(1991, 3, 5, 0, 0, 0)]';
t = t(rand(size(t)) > 0.1);                      % gaps
val = 10 * rand(size(t)); val(rand(size(t)) < 0.03) = NaN;
fn = [tempname, '.csv'];
fid = fopen(fn, 'w');
for k = 1:10; fprintf(fid, '# header %d\n', k); end
for k = 1:numel(t)
    fprintf(fid, '%s,%.6f,%u,%u\n', datestr(t(k), 'yyyy-mm-ddTHH:MM:SS'), val(k), 10, 1);
end
fclose(fid);
qNew = read_hrs_daily(fn, dateNum);
fid = fopen(fn, 'r');
raw = textscan(fid, '%s %f %u %u', 'HeaderLines', 10, 'Delimiter', ',');
fclose(fid); delete(fn);
ts = char(raw{1}); ts = [ts(:, 1:10), ts(:, 12:19)];
fdLeg = legacy_daily_flow(dateNum, datenum(ts, 'yyyy-mm-ddHH:MM:SS'), raw{2});
same = isequal(isnan(qNew), isnan(fdLeg(:, 2))) && ...
    max(abs(qNew(~isnan(qNew)) - fdLeg(~isnan(qNew), 2))) < 1e-12;
nFail = nFail + check(same, 'HRS daily averaging');

%% 5) Contingency table (legacy step3 logic)
for k = 1:5
    obs = rand(500, 1).^3; sim = obs + 0.2 * rand(500, 1);
    obs(rand(500, 1) < 0.1) = NaN;
    abNew = post_contingency(obs, sim, 0.01, 'legacy');
    abLeg = legacy_contingency(obs, sim, 0.01);
    nFail = nFail + check(isequal(abNew, abLeg), sprintf('contingency table %d', k));
end

%% genDateList
dl = genDateList(1991, 2015);
ok = size(dl, 1) == 9131 && sum(dl(:, 3) == 2000) == 366 && sum(dl(:, 3) == 1900 + 100) == 366 ...
    && isequal(dl(1, :), [19910101 1 1991 101 1 1 199101]) ...
    && isequal(dl(end, :), [20151231 365 2015 1231 12 31 201512]);
nFail = nFail + check(ok, 'genDateList');

%% Summary
if nFail == 0
    fprintf('\nAll tests passed.\n');
else
    error('run_tests:failed', '%d test(s) failed.', nFail);
end
end

function f = check(ok, msg)
if ok
    fprintf('PASS  %s\n', msg); f = 0;
else
    fprintf('FAIL  %s\n', msg); f = 1;
end
end

function abcd = legacy_contingency(obs, sim, Thr)
% contingency block of the original step3_calScores.m
try
    [fo, xo] = ecdf(obs);
    [~, tempIdx] = min(abs((1-Thr) - fo));
    thrObs = xo(tempIdx,1);
    [fs, xs] = ecdf(sim);
    [~, tempIdx] = min(abs((1-Thr) - fs));
    thrSim = xs(tempIdx,1);
    sim_bin = zeros(size(sim,1),1); sim_bin(sim > thrSim) = 1;
    obs_bin = zeros(size(obs,1),1); obs_bin(obs > thrObs) = 1;
    a = find(sim_bin == 1 & obs_bin == 1); a = size(a,1);
    b = find(sim_bin == 1 & obs_bin == 0); b = size(b,1);
    c = find(sim_bin == 0 & obs_bin == 1); c = size(c,1);
    d = find(sim_bin == 0 & obs_bin == 0); d = size(d,1);
catch
    a = NaN; b = NaN; c = NaN; d = NaN;
end
abcd = [a, b, c, d];
end
