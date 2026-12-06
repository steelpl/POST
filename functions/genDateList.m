function date_list = genDateList(from_year, to_year)
%GENDATELIST Daily calendar table between two years (inclusive).
%
%   date_list = genDateList(from_year, to_year)
%
%   Columns: (1) yyyymmdd, (2) day of year, (3) yyyy, (4) mmdd, (5) mm,
%   (6) dd, (7) yyyymm. Same output as the original, without the
%   dateyear365/366.mat lookup files.

dn = (datenum(from_year, 1, 1):datenum(to_year, 12, 31)).';
v = datevec(dn);
y = v(:, 1); m = v(:, 2); d = v(:, 3);
doy = dn - datenum(y, 1, 1) + 1;
date_list = [y*10000 + m*100 + d, doy, y, m*100 + d, m, d, y*100 + m];
end
