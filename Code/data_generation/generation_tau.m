% generation_tau.m  (Quarantine repo)
% Builds MA county travel matrix tau from a single daily flows CSV.
% Assumes you run this script from: Code/data_generation/

clc; clear; close all;

% ---------- Inputs (relative paths from Code/data_generation) -------------
fipsFile   = '../../Datasets/cbg_fips_codes.csv';
flowsFile  = '../../Datasets/2020_flows/daily_county2county_2020_08_01.csv';
popMatFile = '../../Datasets/Massachusetts_county/April/population.mat';  % not used here, loaded for compatibility

% ---------- Get MA county list/order (state_fips == 25) -------------------
T_cbg = readtable(fipsFile);
county_id = double(T_cbg.county_fips);
state_id  = double(T_cbg.state_fips);
MA_county_id = county_id(state_id == 25);
county_num   = numel(MA_county_id);

% (Optional/compatibility): load population (not used in this tau definition)
if exist(popMatFile, 'file')
    load(popMatFile, 'population'); 
end

% ---------- Read flows for the chosen date --------------------------------
flows = readtable(flowsFile);
origin_id_all      = double(flows.geoid_o);
destination_id_all = double(flows.geoid_d);
popflows_all       = double(flows.pop_flows);
visits_all         = double(flows.visitor_flows); %#ok<NASGU> % kept if you ever need it

% Keep rows with MA origins (FIPS 25xxx)
MA_rows        = floor(origin_id_all / 1e3) == 25;
MA_origins     = origin_id_all(MA_rows);
MA_destinations= destination_id_all(MA_rows);
MA_popflows    = popflows_all(MA_rows);

% ---------- Build origin→destination matrix over MA counties --------------
pop_flows = zeros(county_num, county_num);

for i = 1:county_num
    idx_o = find(MA_origins == (25e3 + MA_county_id(i)));
    if ~isempty(idx_o)
        flows_p = MA_popflows(idx_o);
        for j = 1:county_num
            idx_d = find(MA_destinations(idx_o) == (25e3 + MA_county_id(j)));
            if ~isempty(idx_d)
                pop_flows(i, j) = flows_p(idx_d);
            end
        end
    end
end


% in_county_trip   = 1;  % time weight for trips within the same county
% out_county_trip  = 3;  % time weight for trips to other counties
% 
% diag_inds    = logical(eye(size(pop_flows)));  % diagonal (i==j)
% offdiag_inds = ~diag_inds;                     % off-diagonal (i~=j)
% 
% time_outside = pop_flows;
% time_outside(diag_inds)    = pop_flows(diag_inds)    * in_county_trip;
% time_outside(offdiag_inds) = pop_flows(offdiag_inds) * out_county_trip;
% 
% % --- Tau: time outside per capita ----------------------------------------
% tau = time_outside ./ population; 


% ---------- Tau (quarantine version): 8 hours outside / 24, row-normalized
row_sums = sum(pop_flows, 2);
row_sums(row_sums == 0) = 1;              % avoid divide-by-zero for empty rows
tau = (8/24) * (pop_flows ./ row_sums);   % size: n×n

% ---------- Save (same names/locations you used) --------------------------
outFile = '../../Datasets/Massachusetts_county/April/travel.mat';
save(outFile, 'MA_county_id', 'tau');
