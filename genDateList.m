%% ========================================================================
%%   This Matlab script generate a list of;
%%   (1) yyyymmdd, (2) day of year, (3) yyyy, (4) mdd, (5) dd and (6) yyyymm
%%
%%   It calls the following datasets:
%%   Input\dateyear365.mat
%%   Input\dateyear366.mat
%%
%%   Copyright 2017 Seokhyeon Kim, The University of New South Wales
%%   Version 1.0
%% ========================================================================

function date_list = genDateList(from_year, to_year) % from-year, to-year

date_list = [];
for year = from_year:to_year    
    
    if mod(year,4) ~= 0
        load('Input\dateyear365.mat')
        
        yearmmdd = year*10000+dateyear365;
        dateidx = 1:length(yearmmdd);
        dateidx = dateidx';
        dates = dateyear365;
        yearmm = num2str(yearmmdd);
        yearmm = yearmm(:,1:6);
        yearmm = str2num(yearmm);
        monthday = num2str(dates);
        month = str2num(monthday(:,1:2));
        day = str2num(monthday(:,3:4));
        years = year*ones(length(yearmmdd),1);
        
    elseif mod(year,100) == 0 && mod(year,400) ~= 0
        load('Input\dateyear365.mat')
        
        yearmmdd = year*10000+dateyear365;
        dateidx = 1:length(yearmmdd);
        dateidx = dateidx';
        dates  =  dateyear365;
        yearmm = num2str(yearmmdd);
        yearmm = yearmm(:,1:6);
        yearmm = str2num(yearmm);
        monthday = num2str(dates);
        month = str2num(monthday(:,1:2));
        day = str2num(monthday(:,3:4));
        years = year*ones(length(yearmmdd),1);
        
    else
        load('Input\dateyear366.mat')
        
        yearmmdd  =  year*10000+dateyear366;
        dateidx  =  1:length(yearmmdd);
        dateidx  =  dateidx';
        dates  =  dateyear366;
        yearmm = num2str(yearmmdd);
        yearmm = yearmm(:,1:6);
        yearmm = str2num(yearmm);
        monthday = num2str(dates);
        month = str2num(monthday(:,1:2));
        day = str2num(monthday(:,3:4));
        years  =  year*ones(length(yearmmdd),1);
        
    end
    date_list = [date_list;yearmmdd,dateidx, years, dates,month,day,yearmm];
    
end

end