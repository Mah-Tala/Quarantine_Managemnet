#  COVID-19 Quarantine Optimization (MATLAB)

MATLAB code to:
1) build Massachusetts (MA) county inputs (population, initial rates, travel, GDP),
2) compute **optimal quarantine rates** (closed-form matrix balancing from the paper) and two baselines (random with matched cost, uniformly bounded decline),
3) simulate **cumulative** and **active** cases under each policy.

## Citation
This code accompanies our paper:
Talaei, M., Rikos, A. I., Olshevsky, A., White, L. F., & Paschalidis, I. Ch. (2025). *Network-Based Epidemic Control Through Optimal Travel and Quarantine Management*. *IEEE Transactions on Control of Network Systems*. https://doi.org/10.1109/TCNS.2025.3590383

## Folder layout
```text
Quarantine_Management/
├─ Code/
│  ├─ data_generation/
│  │  ├─ generation_population_MA.m
│  │  ├─ generation_initial_rate_MA.m
│  │  ├─ generation_tau.m                # quarantine τ (8/24 * row-normalized flows)
│  │  └─ generation_economic_MA.m        # 2021 GDP per county (MA block)
│  ├─ q_optimizer/
│  │  ├─ optimal_q_MA.m                  # matrix balancing solution (saves optimal_values.mat)
│  │  ├─ cost.m                          # nonlinear cost constraint (used by uniform_decline)
│  │  ├─ random_q_generation.m           # random q with same economic cost
│  │  └─ uniform_decline.m               # uniformly bounded decline q
│  ├─ Covid19_MA_q_cumulative.m
│  ├─ Covid19_MA_q_active.m
│  └─ derivative_Covid19_q.m
└─ Datasets/
   ├─ Population_MA.xlsx
   ├─ cbg_fips_codes.csv
   ├─ Real_GDP_by_County_2018_2021.xlsx
   ├─ us-counties-2020.csv
   ├─ 2020_flows/                         # large; local only (gitignored)
   └─ Massachusetts_county/April/         # outputs (.mat) created by scripts
```
> All scripts use relative paths. Run each from its own folder as shown below.

### Requirements
- MATLAB R2020+ 
- Toolboxes: Optimization (quadprog/fmincon), Symbolic Math (if you later reuse symbolic parts)
- Place these inputs under Datasets/:
   - Population_MA.xlsx — columns Geographic Area, 2020 Census
   - cbg_fips_codes.csv — columns include state_fips, county_fips, county
   - us-counties-2020.csv — NYT cases
   - Real_GDP_by_County_2018_2021.xlsx — BEA GDP
   - Flows (local only): from [COVID19USFlows-DailyFlows]([https://github.com/ryansmcgee/COVID19USFlows-DailyFlows](https://github.com/Mah-Tala/COVID19USFlows-DailyFlows). Place daily CSVs under `Datasets/2020_flows/`, e.g.:
  `Datasets/2020_flows/daily_county2county_2020_08_01.csv`

## How to run (exact order)

### 1) Data generation
In MATLAB:
```matlab
% A) population vector
cd Code/data_generation
run generation_population_MA.m   % writes: Datasets/Massachusetts_county/April/population.mat

% B) initial rates (Apr 1, 2020)
run generation_initial_rate_MA.m % writes: .../initial_rate_04_01.mat

% C) travel τ (quarantine definition: 8/24 * row-normalized)
run generation_tau.m             % writes: .../travel.mat

% D) county GDP (2021) aligned to MA FIPS order
run generation_economic_MA.m     % writes: .../economics_county.mat
```

### 2) Quarantine policies
```matlab
cd ../q_optimizer

% Optimal (matrix balancing)
run optimal_q_MA.m               % writes: .../optimal_values.mat (q_opt, optimal_economic_cost, z_a, z_s)

% Random with exactly matched economic cost
run random_q_generation.m        % writes: .../rand_ab_values.mat (q_rand_ab, ...)

% Uniformly bounded decline
run uniform_decline.m            % writes: .../uni_decline_values.mat (q_uni_decline, alpha_uni_decline, ...)
```

### 3) Simulations
```matlab
cd ..
run Covid19_MA_q_cumulative.m    % plots cumulative cases under each policy
run Covid19_MA_q_active.m        % plots active cases under each policy
```

## Notes
If you see “file not found”, ensure your MATLAB current folder matches the script’s folder.
Datasets/2020_flows/ and all .mat outputs are excluded from git by .gitignore.

## Contact
Mahtab Talaei - mtalaei@bu.edu 
