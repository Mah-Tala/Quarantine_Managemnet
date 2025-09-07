% generation_economic_MA.m
% Build MA county GDP vector (2021) aligned to FIPS county order -> economics_county.mat
clc; clear; close all;


% ---- Inputs (adjust filename if yours differs) ---------------------------
xlsxFile = '../../Datasets/Real_GDP_by_County_2018_2021.xlsx';

% ---- Read the messy Excel as raw cells (handles merged headers) ----------
C = readcell(xlsxFile, 'DatetimeType','text');

% Find the row that contains the year headers "... 2018 2019 2020 2021 ..."
hdrRow = NaN; col2021 = NaN;
for r = 1:size(C,1)
    row = string(C(r,:));
    if any(row == "2018") && any(row == "2019") && any(row == "2020") && any(row == "2021")
        % first "2018" under the "Thousands of chained (2012) dollars" block
        cStart = find(row == "2018", 1, 'first');
        hdrRow = r;
        col2021 = cStart + 3;         % 2018,2019,2020,2021 -> pick 2021
        break
    end
end

% Pull the names column and the 2021 GDP column from rows after the header
names_raw = string(C(hdrRow+1:end, 1));
gdp_raw   = C(hdrRow+1:end, col2021);

% Clean GDP strings to double (remove commas / non-numeric)
gdp_str = string(gdp_raw);
gdp_num = str2double(replace(gdp_str, ",", ""));

% ---- Get canonical MA county order from FIPS -----------------------------
fipsFile  = '../../Datasets/cbg_fips_codes.csv';
fipsTable = readtable(fipsFile, 'VariableNamingRule','preserve');

isMA            = (fipsTable.state_fips == 25);
countyIdsMA     = fipsTable.county_fips(isMA);
countyNamesFips = string(fipsTable.county(isMA));

% keep unique counties while preserving FIPS order (cbg file may repeat counties)
[countyIdsMA, ia] = unique(countyIdsMA, 'stable');
countyNamesFips    = countyNamesFips(ia);


% 3) Restrict to rows AFTER the "Massachusetts" line
iMA = find(lower(names_raw) == "massachusetts", 1, 'first');
names_sub = names_raw(iMA+1:end);
gdp_sub   = gdp_num(iMA+1:end);

% ---- Match names and build vector in FIPS order --------------------------
cnGDPClean  = lower(strtrim(names_sub));
cnGDPClean  = replace(cnGDPClean, " county", "");
cnFipsClean = lower(strtrim(countyNamesFips));
cnFipsClean = replace(cnFipsClean, " county", "");


economics_county = zeros(numel(cnFipsClean),1);
for i = 1:numel(cnFipsClean)
    j = find(cnGDPClean == cnFipsClean(i), 1);
    economics_county(i) = gdp_sub(j);
end


% 4) Save
outDir = '../../Datasets/Massachusetts_county/April';
if ~exist(outDir, 'dir'), mkdir(outDir); end
save(fullfile(outDir, 'economics_county.mat'), 'economics_county');
