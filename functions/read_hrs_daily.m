function Q = read_hrs_daily(fileName, dateNum)
%READ_HRS_DAILY Daily mean discharge from a BoM HRS csv file.
%
%   Q = read_hrs_daily(fileName, dateNum)
%
%   fileName  HRS csv (10 header lines; timestamp, value, ...), as
%             downloaded from http://www.bom.gov.au/waterdata/
%   dateNum   nT x 1 datenums at 09:00 of each day (AWAP day ends 09:00)
%
%   Q(i) is the NaN-ignoring mean of all records with
%   dateNum(i) - 1 <= t <= dateNum(i), i.e. the original window, including
%   records at exactly 09:00 in both adjacent days. Units as in the file
%   (m^3/s). Vectorised; the original looped over days and records.

fID = fopen(fileName, 'r');
if fID < 0; error('read_hrs_daily:open', 'Cannot open %s', fileName); end
c = onCleanup(@() fclose(fID));
raw = textscan(fID, '%s %f %u %u', 'HeaderLines', 10, 'Delimiter', ',');

ts = char(raw{1});
ts = [ts(:, 1:10), ts(:, 12:19)];
t = datenum(ts, 'yyyy-mm-ddHH:MM:SS');
val = double(raw{2});

dateNum = dateNum(:);
nT = numel(dateNum);
u = t - dateNum(1);

% candidate days: floor(u)+1 and floor(u)+2; keep those inside the window
j = [floor(u) + 1; floor(u) + 2];
tt = [t; t];
vv = [val; val];
in = j >= 1 & j <= nT;
j = j(in); tt = tt(in); vv = vv(in);
dd = dateNum(j) - tt;
ok = dd >= 0 & dd <= 1 & ~isnan(vv);
j = j(ok); vv = vv(ok);

s = accumarray(j, vv, [nT, 1]);
n = accumarray(j, 1, [nT, 1]);
Q = s ./ n;     % 0/0 = NaN for days without data
end
