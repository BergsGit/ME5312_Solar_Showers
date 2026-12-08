%% SOLAR SHOWER TRANSIENT THERMAL MODEL - 10-SIDED PRISM
% Yellowstone, Wyoming | NSRDB Typical Meteorological Year (TMY) data
%
% PURPOSE
% Predict transient water temperature in a horizontal, black PVC solar
% shower using a two-node thermal model:
%   1. PVC pipe wall
%   2. Water contained inside the pipe
%
% SOLAR MODEL
% Solar energy is calculated over ten flat longitudinal facets. At every
% timestep, the model sums absorbed direct-beam, isotropic diffuse-sky,
% and isotropic ground-reflected irradiance over all facets.
%
% EXPERIMENTAL COMPARISON
% A separate November 14, 2026 Minneapolis test-day simulation uses
% historical ERA5 radiation estimates and measured ambient temperature
% and wind. These data are kept separate from the annual Yellowstone TMY
% simulation.

close all;
clear;
clc;

%% 1. USER SETTINGS

filename = 'Yellowstone_Data_tmy.csv';

% Yellowstone location and local standard time.
latitude_deg = 44.53;
longitude_deg = -110.82;
utc_offset_hours = -7;                 % Mountain Standard Time, UTC-7

% Pipe-axis azimuth, measured clockwise from north:
%   0 deg = north-south
%  90 deg = east-west
pipe_axis_azimuth_deg = 0;

% Ten-sided prism orientation and geometry.
n_sides = 10;
facet_phase_offset_deg = 0;            % 0 deg places a facet at the top
preserve_total_area = false;           % false: inscribed decagon geometry

ground_reflectance = 0.20;             % Assumed ground albedo [-]

% Transient simulation settings.
dt = 10;                               % Timestep [s]
initial_temperature_C = 10;            % Initial PVC and water temperature [deg C]
target_temperature_C = 38;             % Desired water temperature [deg C]
minimum_usable_duration_hr = 1.0;      % Required continuous time above target [hr]

%% 2. PIPE GEOMETRY

L = 1.8288;                            % Pipe length [m]
Do = 0.1016;                           % Outer diameter [m]
t_wall = 0.003;                        % PVC wall thickness [m]

Di = Do - 2*t_wall;
ro = Do/2;
ri = Di/2;

if Di <= 0
    error('Pipe wall thickness must be less than half the outer diameter.');
end

% Pipe-wall cross-sectional area and contained water volume.
A_pipe_cross = pi*(ro^2 - ri^2);
V_water = pi*Di^2*L/4;

% Reference cylindrical areas.
A_cyl_outer = pi*Do*L;
A_inner = pi*Di*L;

% End-cap areas. The internal face uses ri; the external face and
% axial PVC conduction use ro.
A_caps_inside = 2*pi*ri^2;
A_caps_outside = 2*pi*ro^2;
A_caps_cond = 2*pi*ro^2;

% Longitudinal facet area for the ten-sided prism.
if preserve_total_area
    A_side = A_cyl_outer/n_sides;
    side_length = A_side/L;
else
    side_length = 2*ro*sin(pi/n_sides);
    A_side = side_length*L;
end

A_outer = n_sides*A_side;              % Total prism exterior area [m^2]

%% 3. MATERIAL PROPERTIES AND THERMAL CAPACITANCE

rho_pipe = 1400;                       % PVC density [kg/m^3]
Cp_pipe = 900;                         % PVC specific heat [J/(kg*K)]
k_pipe = 0.19;                         % PVC thermal conductivity [W/(m*K)]

rho_water = 1000;                      % Water density [kg/m^3]
Cp_water = 4186;                       % Water specific heat [J/(kg*K)]

m_pipe = rho_pipe*A_pipe_cross*L;
m_water = rho_water*V_water;

C_pipe = m_pipe*Cp_pipe;               % PVC thermal capacitance [J/K]
C_water = m_water*Cp_water;            % Water thermal capacitance [J/K]

%% 4. HEAT-TRANSFER PARAMETERS

absorptivity = 0.94;
emissivity = 0.92;
h_inside = 325;                        % Assumed internal convection [W/(m^2*K)]
sigma = 5.670374419e-8;                % Stefan-Boltzmann constant [W/(m^2*K^4)]

% Empirical external wind-convection approximation.
% Wind speed input is in m/s. This correlation is an engineering assumption.
h_wind = @(V) max(5.0,5.7 + 3.8*max(V,0));

%% 5. INITIAL CONDITIONS

Ti_K = initial_temperature_C + 273.15;

%% 6. IMPORT AND VALIDATE NSRDB WEATHER DATA

if ~isfile(filename)
    error('Cannot find %s. Put it in the MATLAB Current Folder.',filename);
end

% The NSRDB file contains metadata before the hourly data.
opts = delimitedTextImportOptions('NumVariables',10);
opts.DataLines = [4 Inf];
opts.VariableNamesLine = 3;
opts.Delimiter = ',';
opts.VariableNamingRule = 'preserve';

weather = readtable(filename,opts);

requiredNames = {'Year','Month','Day','Hour','Minute', ...
    'Temperature','DHI','DNI','GHI','Wind Speed'};

if ~all(ismember(requiredNames,weather.Properties.VariableNames))
    disp(weather.Properties.VariableNames');
    error('CSV headers do not match the expected NSRDB column names.');
end

% Convert imported columns to numeric vectors.
for c = 1:numel(requiredNames)
    colName = requiredNames{c};
    weather.(colName) = toNumericColumn(weather.(colName));
end

nWeather = height(weather);
if nWeather ~= 8760
    warning('Expected 8760 records, but imported %d.',nWeather);
end

hourData = weather.Hour;
minuteData = weather.Minute;

% Extract weather variables and prevent negative irradiance or wind values.
Ta_hourly_C = weather.Temperature;
DHI_hourly = max(weather.DHI,0);
DNI_hourly = max(weather.DNI,0);
GHI_hourly = max(weather.GHI,0);
wind_hourly = max(weather.("Wind Speed"),0);

% Fill missing values using the same treatment throughout the annual data.
Ta_hourly_C = fillmissing(Ta_hourly_C,'linear','EndValues','nearest');
DHI_hourly = fillmissing(DHI_hourly,'constant',0);
DNI_hourly = fillmissing(DNI_hourly,'constant',0);
GHI_hourly = fillmissing(GHI_hourly,'constant',0);
wind_hourly = fillmissing(wind_hourly,'constant',0);

% Confirm the expected hourly timestamp sequence.
expectedHours = (0:8759)' - 24*floor((0:8759)'/24);
if any(hourData ~= expectedHours) || any(minuteData ~= 30)
    warning(['Weather timestamps are not the expected sequence of ', ...
        'hourly records at HH:30. Check the imported time columns.']);
end

%% 7. SIMULATION TIME VECTOR AND WEATHER INTERPOLATION

simulationTime = nWeather*3600;        % Total simulation duration [s]
time = 0:dt:simulationTime;
timeHours = time/3600;
N = numel(time);

% NSRDB values represent hourly records centered at HH:30. Extend the
% weather series by one point at either end to support interpolation.
weatherHours = ((0:nWeather-1) + 0.5).';
weatherHoursExtended = [-0.5; weatherHours; nWeather+0.5];

Ta_extended = [Ta_hourly_C(end); Ta_hourly_C; Ta_hourly_C(1)];
DHI_extended = [DHI_hourly(end); DHI_hourly; DHI_hourly(1)];
DNI_extended = [DNI_hourly(end); DNI_hourly; DNI_hourly(1)];
GHI_extended = [GHI_hourly(end); GHI_hourly; GHI_hourly(1)];
wind_extended = [wind_hourly(end); wind_hourly; wind_hourly(1)];

Ta_C = interp1(weatherHoursExtended,Ta_extended,timeHours,'linear');
DHI = interp1(weatherHoursExtended,DHI_extended,timeHours,'linear');
DNI = interp1(weatherHoursExtended,DNI_extended,timeHours,'linear');
GHI = interp1(weatherHoursExtended,GHI_extended,timeHours,'linear');
wind = interp1(weatherHoursExtended,wind_extended,timeHours,'linear');

Ta_K = Ta_C + 273.15;

%% 8. SOLAR POSITION AND TEN-FACET SOLAR IRRADIANCE

[solarElevation_deg,solarAzimuth_deg] = solarPositionTMY( ...
    timeHours,latitude_deg,longitude_deg,utc_offset_hours);

sunElevation = deg2rad(solarElevation_deg);
sunAzimuth = deg2rad(solarAzimuth_deg);
pipeAxisAzimuth = deg2rad(pipe_axis_azimuth_deg);

% Sun unit vector in east-north-up coordinates.
% Solar azimuth is clockwise from north:
%   0 deg = north, 90 deg = east, 180 deg = south, 270 deg = west.
sun_x = cos(sunElevation).*sin(sunAzimuth);  % East component
sun_y = cos(sunElevation).*cos(sunAzimuth);  % North component
sun_z = sin(sunElevation);                   % Up component

% Horizontal unit vector along the pipe axis.
axis_x = sin(pipeAxisAzimuth);
axis_y = cos(pipeAxisAzimuth);

% Horizontal transverse unit vector perpendicular to the pipe axis.
% For a north-south pipe, this direction is east-west.
trans_x = axis_y;
trans_y = -axis_x;

% Outward unit normals for the ten longitudinal facets.
psi_k = deg2rad(facet_phase_offset_deg) + ...
    (2*pi/n_sides)*(0:n_sides-1);

n_hat = zeros(n_sides,3);
for k = 1:n_sides
    n_hat(k,1) = sin(psi_k(k))*trans_x;
    n_hat(k,2) = sin(psi_k(k))*trans_y;
    n_hat(k,3) = cos(psi_k(k));
end

sunAboveHorizon = solarElevation_deg > 0;

% DIRECT BEAM
% Project the direct-normal irradiance onto each facet. Only facets facing
% the sun receive direct beam radiation.
cosIncidence = n_hat(:,1).*sun_x + ...
    n_hat(:,2).*sun_y + n_hat(:,3).*sun_z;

facetDirectFactor = max(0,cosIncidence).*sunAboveHorizon;
Q_solar_direct_facets = absorptivity.*DNI.*A_side.*facetDirectFactor;
Q_solar_direct = sum(Q_solar_direct_facets,1);

% DIFFUSE SKY AND GROUND-REFLECTED RADIATION
% Isotropic view factors are calculated from each facet's tilt.
cosTilt_k = n_hat(:,3);
F_sky_k = 0.5*(1 + cosTilt_k);
F_ground_k = 0.5*(1 - cosTilt_k);

Q_solar_diffuse = absorptivity*A_side*sum(F_sky_k,1).*DHI;
Q_solar_ground = absorptivity*A_side*sum(F_ground_k,1).* ...
    ground_reflectance.*GHI;

% Total absorbed solar power over all ten facets.
Q_solar_input = Q_solar_direct + Q_solar_diffuse + Q_solar_ground;

%% 9. THERMAL RESISTANCE NETWORK

% Radial conduction through the cylindrical PVC wall and convection from
% the inner wall to the water.
R_pipe_cond = log(ro/ri)/(2*pi*k_pipe*L);
R_pipe_inside = 1/(h_inside*A_inner);
R_pipe_water = R_pipe_cond + R_pipe_inside;

% End-cap heat transfer: internal convection, PVC conduction, and
% combined external convection/radiation are treated in series.
R_cap_inside = 1/(h_inside*A_caps_inside);
R_cap_cond = t_wall/(k_pipe*A_caps_cond);

%% 10. INITIALIZE THERMAL AND HEAT-TRANSFER ARRAYS

T_pipe = zeros(1,N);
T_water = zeros(1,N);

Q_solar = zeros(1,N);
Q_conv = zeros(1,N);
Q_rad = zeros(1,N);
Q_pipe_water = zeros(1,N);
Q_cap = zeros(1,N);

T_pipe(1) = Ti_K;
T_water(1) = Ti_K;

%% 11. ANNUAL TRANSIENT THERMAL SIMULATION

% Explicit Euler time integration of the two thermal capacitance nodes.
% Positive heat-transfer rates represent heat leaving the pipe or water
% for the corresponding loss/transfer terms.
for i = 1:N-1

    Tp = T_pipe(i);
    Tw = T_water(i);
    Ta = Ta_K(i);

    % Simplified sky-temperature estimate.
    Tsky = max(Ta - 6,1);
    h_conv = h_wind(wind(i));

    % Store absorbed solar components for reporting and plotting.
    Q_solar(i) = Q_solar_input(i);

    % Heat loss from the external pipe surface by convection and radiation.
    Q_conv(i) = h_conv*A_outer*(Tp-Ta);

    h_rad_pipe = emissivity*sigma*(Tp+Tsky)*(Tp^2+Tsky^2);
    Q_rad(i) = h_rad_pipe*A_outer*(Tp-Tsky);

    % Heat transfer from the PVC wall to the water.
    Q_pipe_water(i) = (Tp-Tw)/R_pipe_water;

    % End-cap loss. External convection and radiation are combined into
    % an equivalent external temperature and resistance.
    h_rad_cap = emissivity*sigma*(Tw+Tsky)*(Tw^2+Tsky^2);
    h_external_cap = h_conv + h_rad_cap;
    T_external_equiv = ...
        (h_conv*Ta + h_rad_cap*Tsky)/h_external_cap;

    R_cap_external = 1/(h_external_cap*A_caps_outside);
    R_cap_total = R_cap_inside + R_cap_cond + R_cap_external;
    Q_cap(i) = (Tw-T_external_equiv)/R_cap_total;

    % Net energy rates for the pipe and water thermal capacitances.
    Q_net_pipe = Q_solar(i)-Q_conv(i)-Q_rad(i)-Q_pipe_water(i);
    Q_net_water = Q_pipe_water(i)-Q_cap(i);

    % Explicit Euler temperature updates.
    T_pipe(i+1) = Tp + Q_net_pipe*dt/C_pipe;
    T_water(i+1) = Tw + Q_net_water*dt/C_water;
end

% Populate the final sample for plotting and time-series completeness.
Q_solar(end) = Q_solar_input(end);
Q_conv(end) = Q_conv(end-1);
Q_rad(end) = Q_rad(end-1);
Q_pipe_water(end) = Q_pipe_water(end-1);
Q_cap(end) = Q_cap(end-1);

%% 12. TEMPERATURE CONVERSION AND CALENDAR ARRAYS

T_water_C = T_water-273.15;

daysInMonth = [31 28 31 30 31 30 31 31 30 31 30 31];
monthNames = {'January','February','March','April','May','June', ...
    'July','August','September','October','November','December'};

monthStartDay = [1 cumsum(daysInMonth(1:end-1))+1];
monthEndDay = cumsum(daysInMonth);

dayOfYear = min(floor(timeHours/24)+1,365);

%% 13. ANNUAL MODEL SUMMARY AND ENERGY TOTALS

[maxWaterTemp_C,maxIndex] = max(T_water_C);

fprintf('\n====================================================\n');
fprintf(' SOLAR SHOWER RESULTS (10-SIDED PRISM) - YELLOWSTONE\n');
fprintf('====================================================\n');
fprintf('Weather records: %d\n',nWeather);
fprintf('Facet side length: %.4f m | Facet area: %.5f m^2\n', ...
    side_length,A_side);
fprintf('Total 10-sided outer area: %.4f m^2 (cyl: %.4f m^2)\n', ...
    A_outer,A_cyl_outer);
fprintf('Maximum water temperature: %.2f deg C\n',maxWaterTemp_C);
fprintf('Time of maximum: Day %.1f, hour %.2f\n', ...
    timeHours(maxIndex)/24+1,mod(timeHours(maxIndex),24));
fprintf('Water mass: %.2f kg\n',m_water);
fprintf('PVC mass: %.2f kg\n',m_pipe);
fprintf('Water volume: %.2f L\n',V_water*1000);
fprintf('Pipe thermal capacitance: %.1f J/K\n',C_pipe);
fprintf('Water thermal capacitance: %.1f J/K\n',C_water);

% Integrate each heat-transfer rate over the year to obtain energy [kWh].
E_solar_kWh = sum(Q_solar(1:end-1))*dt/3.6e6;
E_conv_kWh = sum(Q_conv(1:end-1))*dt/3.6e6;
E_rad_kWh = sum(Q_rad(1:end-1))*dt/3.6e6;
E_pipeWater_kWh = sum(Q_pipe_water(1:end-1))*dt/3.6e6;
E_cap_kWh = sum(Q_cap(1:end-1))*dt/3.6e6;

fprintf('\nAnnual integrated energy terms (kWh):\n');
fprintf('Absorbed solar energy: %.2f\n',E_solar_kWh);
fprintf('Net external convection from pipe: %.2f\n',E_conv_kWh);
fprintf('Net radiation from pipe: %.2f\n',E_rad_kWh);
fprintf('Net pipe-to-water transfer: %.2f\n',E_pipeWater_kWh);
fprintf('Net end-cap heat loss: %.2f\n',E_cap_kWh);

%% 14. DAILY AND MONTHLY PERFORMANCE METRICS

% A target-reaching day reaches the target at least once.
% A usable day remains continuously at or above the target for at least
% minimum_usable_duration_hr.
%
% The simulation begins at midnight. Reshaping the first 365 days into
% daily columns avoids floating-point day-boundary issues.

secondsPerDay = 86400;
samplesPerDay = secondsPerDay/dt;

if abs(samplesPerDay-round(samplesPerDay)) > 1e-10
    error('dt must divide evenly into 86400 seconds for daily grouping.');
end

samplesPerDay = round(samplesPerDay);
nDaysToAnalyze = 365;
nRequiredSamples = samplesPerDay*nDaysToAnalyze;

if numel(T_water_C) < nRequiredSamples
    error('Not enough temperature samples for 365 complete days.');
end

% Each column contains one day's water-temperature samples.
Tdaily_C = reshape(T_water_C(1:nRequiredSamples), ...
    samplesPerDay,nDaysToAnalyze);

dailyMaxTemp_C = max(Tdaily_C,[],1).';
aboveDaily = Tdaily_C >= target_temperature_C;

dailyTargetReached = any(aboveDaily,1).';
dailyTotalAboveTarget_hr = sum(aboveDaily,1).'*dt/3600;
dailyHeatingTime_hr = nan(nDaysToAnalyze,1);
dailyLongestWindow_hr = zeros(nDaysToAnalyze,1);
dailyUsableDay = false(nDaysToAnalyze,1);

for d = 1:nDaysToAnalyze
    above = aboveDaily(:,d);
    firstIdx = find(above,1,'first');

    if ~isempty(firstIdx)
        % Time from midnight to the first sample at or above the target.
        dailyHeatingTime_hr(d) = (firstIdx-1)*dt/3600;

        % Find continuous runs of samples at or above the target.
        transitions = diff([false; above; false]);
        runStarts = find(transitions == 1);
        runEnds = find(transitions == -1)-1;
        runDurations_hr = (runEnds-runStarts+1)*dt/3600;

        dailyLongestWindow_hr(d) = max(runDurations_hr);
        dailyUsableDay(d) = ...
            dailyLongestWindow_hr(d) >= minimum_usable_duration_hr;
    end
end

% Monthly summary table.
fprintf('\n===============================================================================================================\n');
fprintf('%-11s | %-10s | %-12s | %-15s | %-16s | %-15s\n', ...
    'Month','Target days','Usable days','Avg first hit', ...
    'Avg longest window','Total above target');
fprintf('===============================================================================================================\n');

monthlySuccessfulDays = zeros(12,1);
monthlyUsableDays = zeros(12,1);

for m = 1:12
    monthDays = monthStartDay(m):monthEndDay(m);
    targetDays = dailyTargetReached(monthDays);
    usableDays = dailyUsableDay(monthDays);

    nTarget = sum(targetDays);
    nUsable = sum(usableDays);

    monthlySuccessfulDays(m) = nTarget;
    monthlyUsableDays(m) = nUsable;

    if nTarget > 0
        avgHeatingText = sprintf('%.2f hr', ...
            mean(dailyHeatingTime_hr(monthDays(targetDays)),'omitnan'));
    else
        avgHeatingText = 'N/A';
    end

    if nUsable > 0
        avgLongestText = sprintf('%.2f hr', ...
            mean(dailyLongestWindow_hr(monthDays(usableDays)),'omitnan'));
    else
        avgLongestText = 'N/A';
    end

    totalAbove = sum(dailyTotalAboveTarget_hr(monthDays));

    fprintf('%-11s | %-10d | %-12d | %-15s | %-16s | %-15.2f\n', ...
        monthNames{m},nTarget,nUsable,avgHeatingText, ...
        avgLongestText,totalAbove);
end

fprintf('===============================================================================================================\n');
fprintf('Annual days reaching %.1f deg C: %d of 365 (%.1f%%)\n', ...
    target_temperature_C,sum(dailyTargetReached),100*mean(dailyTargetReached));
fprintf(['Annual usable days (at least %.1f continuous hr above target): ', ...
    '%d of 365 (%.1f%%)\n'], ...
    minimum_usable_duration_hr,sum(dailyUsableDay),100*mean(dailyUsableDay));
fprintf('Highest daily maximum: %.2f deg C\n',max(dailyMaxTemp_C));
fprintf('Longest continuous period above target on any day: %.2f hr\n', ...
    max(dailyLongestWindow_hr));

% Print the calendar days meeting each performance definition.
for m = 1:12
    monthDays = monthStartDay(m):monthEndDay(m);
    targetHitDays = monthDays(dailyTargetReached(monthDays));
    usableHitDays = monthDays(dailyUsableDay(monthDays));

    if ~isempty(targetHitDays)
        fprintf('%s target-reaching day(s): %s\n',monthNames{m}, ...
            mat2str(targetHitDays-monthStartDay(m)+1));
    end

    if ~isempty(usableHitDays)
        fprintf('%s usable day(s) (>= %.1f hr): %s\n',monthNames{m}, ...
            minimum_usable_duration_hr, ...
            mat2str(usableHitDays-monthStartDay(m)+1));
    end
end

if ~any(dailyTargetReached)
    warning(['No daily samples reached the target. Compare the printed ', ...
        'highest daily maximum with the plotted temperatures and confirm ', ...
        'that this revised file is the script being executed.']);
end

%% 15. ANNUAL PERFORMANCE PLOTS

% Figure 1: daily maximum water temperature and 7-day moving average.
figure('Name','Daily Maximum Water Temperature','NumberTitle','off', ...
    'Color','w');
plot(1:365,dailyMaxTemp_C,'Color',[0.15 0.40 0.75], ...
    'LineWidth',1.0);
hold on;
plot(1:365,movmean(dailyMaxTemp_C,7,'omitnan'), ...
    'Color',[0.85 0.33 0.10],'LineWidth',2.0);
yline(target_temperature_C,'k--','38 deg C target', ...
    'LineWidth',1.5,'LabelHorizontalAlignment','left');
xline(monthStartDay(6),'k:');
xline(monthStartDay(7),'k:');
xline(monthStartDay(8),'k:');
xline(monthStartDay(9),'k:');
grid on;
xlim([1 365]);
xticks(monthStartDay);
xticklabels(monthNames);
xtickangle(35);
ylabel('Daily maximum water temperature [deg C]');
xlabel('Month');
title('Daily Maximum Solar Shower Water Temperature');
legend('Daily maximum','7-day moving average','Target','Location','best');
set(gca,'FontSize',10,'LineWidth',1);

% Figure 2: number of days per month that reach the target at least once.
figure('Name','Monthly Successful Days','NumberTitle','off','Color','w');
bar(1:12,monthlySuccessfulDays,0.72);
hold on;
yline(0,'k-');
grid on;
xlim([0.4 12.6]);
xticks(1:12);
xticklabels(monthNames);
xtickangle(35);
ylabel('Successful days per month');
xlabel('Month');
title(sprintf('Days Reaching %.1f deg C by Month',target_temperature_C));
ylim([0 max(31,max(monthlySuccessfulDays)+2)]);
set(gca,'FontSize',10,'LineWidth',1);

% Figure 3: monthly water-temperature profiles in a 3-by-4 grid.
figure('Name','Monthly Water Temperature Profiles','NumberTitle','off', ...
    'Color','w');
tiledlayout(3,4,'TileSpacing','compact','Padding','compact');

for m = 1:12
    monthMask = dayOfYear >= monthStartDay(m) & dayOfYear <= monthEndDay(m);
    monthDay = timeHours(monthMask)/24-monthStartDay(m)+1;

    nexttile;
    plot(monthDay,T_water_C(monthMask), ...
        'Color',[0.10 0.38 0.72],'LineWidth',1.0);
    hold on;
    yline(target_temperature_C,'r--','LineWidth',1.1);
    grid on;
    xlim([1 daysInMonth(m)]);

    if m > 8
        xlabel('Day of month');
    else
        xlabel('');
    end

    if ismember(m,[1 5 9])
        ylabel('Water temp [deg C]');
    else
        ylabel('');
    end

    title(monthNames{m});
    set(gca,'FontSize',8);
end

sgtitle('Predicted Solar Shower Water Temperature by Month');

%% 16. USABLE SHOWER DURATION PLOTS

% Figure 4: longest continuous daily period at or above the target.
figure('Name','Daily Usable Shower Duration','NumberTitle','off', ...
    'Color','w');
bar(1:365,dailyLongestWindow_hr,0.85,'FaceColor',[0.20 0.55 0.45], ...
    'EdgeColor','none');
hold on;
yline(minimum_usable_duration_hr,'r--', ...
    sprintf('Minimum usable duration = %.1f hr', ...
    minimum_usable_duration_hr), ...
    'LineWidth',1.5,'LabelHorizontalAlignment','left');
grid on;
xlim([0 366]);
xticks(monthStartDay);
xticklabels(monthNames);
xtickangle(35);
xlabel('Month');
ylabel('Longest continuous time above target [hr]');
title(sprintf('Daily Continuous Time at or Above %.1f deg C', ...
    target_temperature_C));
set(gca,'FontSize',10,'LineWidth',1);

% Figure 5: monthly count of days meeting the usable-duration criterion.
figure('Name','Monthly Usable Shower Days','NumberTitle','off','Color','w');
bar(1:12,monthlyUsableDays,0.72,'FaceColor',[0.20 0.55 0.45], ...
    'EdgeColor','none');
grid on;
xlim([0.4 12.6]);
xticks(1:12);
xticklabels(monthNames);
xtickangle(35);
ylabel(sprintf('Days with >= %.1f continuous hr', ...
    minimum_usable_duration_hr));
xlabel('Month');
title('Monthly Days Providing a Minimum Usable Hot-Water Window');
ylim([0 max(31,max(monthlyUsableDays)+2)]);
set(gca,'FontSize',10,'LineWidth',1);

% Figure 6: compare target-reaching days with usable days.
figure('Name','Target Achievement vs Usable Days','NumberTitle','off', ...
    'Color','w');
bar([monthlySuccessfulDays monthlyUsableDays],'grouped');
grid on;
xlim([0.4 12.6]);
ylim([0 max(31,max(monthlySuccessfulDays)+2)]);
xticks(1:12);
xticklabels(monthNames);
xtickangle(35);
ylabel('Days per month');
xlabel('Month');
title('Target Achievement Compared with Usable Shower Duration');
legend('Reached target at least once', ...
    'Stayed above target for minimum duration','Location','northwest');
set(gca,'FontSize',10,'LineWidth',1);

%% 17. ANNUAL HEAT-TRANSFER RATE PLOT

% Average each heat-transfer rate over each day to show annual trends
% without plotting all individual ten-second samples.
samplesPerDay = round(24*3600/dt);

Qsolar_daily = mean(reshape(Q_solar(1:samplesPerDay*365), ...
    samplesPerDay,365),1);
Qconv_daily = mean(reshape(Q_conv(1:samplesPerDay*365), ...
    samplesPerDay,365),1);
Qrad_daily = mean(reshape(Q_rad(1:samplesPerDay*365), ...
    samplesPerDay,365),1);
QpipeWater_daily = mean(reshape(Q_pipe_water(1:samplesPerDay*365), ...
    samplesPerDay,365),1);
Qcap_daily = mean(reshape(Q_cap(1:samplesPerDay*365), ...
    samplesPerDay,365),1);

figure('Name','Daily Average Heat Transfer Rates','NumberTitle','off', ...
    'Color','w');
plot(1:365,Qsolar_daily,'LineWidth',1.5);
hold on;
plot(1:365,Qconv_daily,'LineWidth',1.2);
plot(1:365,Qrad_daily,'LineWidth',1.2);
plot(1:365,QpipeWater_daily,'LineWidth',1.2);
plot(1:365,Qcap_daily,'LineWidth',1.2);
grid on;
xlim([1 365]);
xticks(monthStartDay);
xticklabels(monthNames);
xtickangle(35);
xlabel('Month');
ylabel('Daily average heat transfer rate [W]');
title('Daily Average Solar Shower Heat Transfer Rates');
legend('Absorbed solar','Pipe convection','Pipe radiation', ...
    'Pipe to water','End-cap loss','Location','best');
set(gca,'FontSize',10,'LineWidth',1);

%% 18. NOVEMBER 14, 2026 EXPERIMENTAL DATA - MINNEAPOLIS

% Measurements supplied by the project team.
% The 10:30 AM readings are treated as the initial measurements
% (elapsed time = 0 hr), based on the team's confirmation that testing
% began then.
%
% The spreadsheet labels 4:30 PM as sunset, but also labels the 4:30 PM
% and 5:30 PM cooling readings as one and two hours after sunset. These
% entries conflict. Clock times and spreadsheet elapsed-time labels are
% therefore kept conceptually separate; no exact sunset time is inferred.

% Heating-period local clock times [decimal hours].
exp_time_heating_hr = [10.5 11.5 12.5 13.5 14.5 15.5];
exp_elapsed_heating_hr = exp_time_heating_hr-exp_time_heating_hr(1);

% Measured water temperatures [deg C].
exp_water_PVC_C = [14.6 15.8 14.6 16.2 17.3 16.8];
exp_water_bag_C = [13.9 15.1 16.0 19.0 18.3 15.0];

% Measured ambient air temperatures [deg C].
exp_ambient_heating_C = [2.5 3.0 5.0 6.5 6.5 6.5];

% Measured external surface temperatures [deg C].
exp_surface_PVC_C = [19.0 18.0 22.0 25.0 24.5 11.0];
exp_surface_bag_C = [18.0 15.3 18.0 22.5 18.0 15.0];

% Measured wind speeds [m/s].
exp_wind_heating_ms = [0.10 0.10 0.11 0.08 0.07 0.10];

% Cooling-period measurements at the recorded local clock times.
exp_time_cooling_hr = [16.5 17.5];
exp_water_PVC_cooling_C = [13.9 10.9];
exp_water_bag_cooling_C = [13.8 11.1];
exp_ambient_cooling_C = [5.5 3.3];
exp_wind_cooling_ms = [0.10 0.10];

%% 19. ONLINE HISTORICAL RADIATION AND TEST-DAY PVC MODEL

% Open-Meteo Historical Weather API provides hourly ERA5 reanalysis
% estimates for global horizontal, direct horizontal, diffuse horizontal,
% and direct-normal solar radiation.
%
% These are gridded reanalysis estimates, NOT pyranometer measurements.
% API documentation:
% https://open-meteo.com/en/docs/historical-weather-api
%
% If the API request or test-day simulation fails, the annual Yellowstone
% simulation and experimental measurement plots still run.

run_online_testday_model = true;

if run_online_testday_model
    try
        test_latitude_deg = 44.9778;       % Minneapolis city-center latitude
        test_longitude_deg = -93.2650;     % Minneapolis city-center longitude
        test_utc_offset_hours = -6;        % Central Standard Time, UTC-6

        test_date = datetime(2026,11,14,'TimeZone','America/Chicago');
        test_start = test_date + hours(10.5);
        test_end = test_date + hours(17.5);

        % Construct a valid API URL. Do not include Markdown link syntax.
        api_url = ['https://archive-api.open-meteo.com/v1/archive?', ...
            'latitude=',num2str(test_latitude_deg), ...
            '&longitude=',num2str(test_longitude_deg), ...
            '&start_date=2026-11-14&end_date=2026-11-14', ...
            '&hourly=shortwave_radiation,direct_radiation,', ...
            'diffuse_radiation,direct_normal_irradiance', ...
            '&timezone=America%2FChicago'];

        api_options = weboptions('Timeout',45);
        api_weather = webread(api_url,api_options);

        % Convert API timestamps to the local time zone and extract
        % the hourly radiation estimates.
        api_time = datetime(string(api_weather.hourly.time), ...
            'InputFormat',"yyyy-MM-dd'T'HH:mm", ...
            'TimeZone','America/Chicago');

        api_hour_from_start = hours(api_time-test_start);
        api_GHI = double(api_weather.hourly.shortwave_radiation(:));
        api_DNI = double(api_weather.hourly.direct_normal_irradiance(:));
        api_DHI = double(api_weather.hourly.diffuse_radiation(:));

        % Create the test-day model time vector from 10:30 AM to 5:30 PM.
        test_time = (test_start:seconds(dt):test_end).';
        test_hour = hours(test_time-test_start);

        % Interpolate hourly radiation estimates to the model timestep.
        GHI_test = max(interp1(api_hour_from_start,api_GHI, ...
            test_hour,'linear','extrap'),0);
        DNI_test = max(interp1(api_hour_from_start,api_DNI, ...
            test_hour,'linear','extrap'),0);
        DHI_test = max(interp1(api_hour_from_start,api_DHI, ...
            test_hour,'linear','extrap'),0);

        % Interpolate measured ambient temperature and wind speed to the
        % test-day model timestep.
        all_exp_time_hr = [exp_time_heating_hr exp_time_cooling_hr];
        all_exp_ambient_C = ...
            [exp_ambient_heating_C exp_ambient_cooling_C];
        all_exp_wind_ms = [exp_wind_heating_ms exp_wind_cooling_ms];

        Ta_test_C = interp1(all_exp_time_hr-10.5, ...
            all_exp_ambient_C,test_hour,'linear','extrap');
        wind_test = max(interp1(all_exp_time_hr-10.5, ...
            all_exp_wind_ms,test_hour,'linear','extrap'),0);

        % Calculate solar position for November 14 at Minneapolis.
        % The pipe axis remains north-south, as in the annual model.
        day_of_year_test = day(test_date,'dayofyear');
        absolute_hour_test = (day_of_year_test-1)*24 + 10.5 + test_hour;

        [sun_el_test_deg,sun_az_test_deg] = solarPositionTMY( ...
            absolute_hour_test.',test_latitude_deg, ...
            test_longitude_deg,test_utc_offset_hours);

        sun_el_test = deg2rad(sun_el_test_deg(:).');
        sun_az_test = deg2rad(sun_az_test_deg(:).');

        sx = cos(sun_el_test).*sin(sun_az_test);
        sy = cos(sun_el_test).*cos(sun_az_test);
        sz = sin(sun_el_test);

        % North-south pipe axis: facet normals are distributed in the
        % east-west/up transverse plane.
        psi_test = deg2rad(facet_phase_offset_deg) + ...
            (2*pi/n_sides)*(0:n_sides-1);
        n_test = [sin(psi_test(:)),zeros(n_sides,1),cos(psi_test(:))];

        % Direct, diffuse, and ground-reflected absorbed solar power.
        cos_inc_test = n_test(:,1).*sx + ...
            n_test(:,2).*sy + n_test(:,3).*sz;

        direct_factor_test = max(0,cos_inc_test).* ...
            (sun_el_test_deg(:).' > 0);

        Qdir_test = absorptivity*A_side* ...
            sum(direct_factor_test.*DNI_test.',1);

        Fsky_test = 0.5*(1+n_test(:,3));
        Fground_test = 0.5*(1-n_test(:,3));

        Qdiff_test = absorptivity*A_side*sum(Fsky_test)*DHI_test.';
        Qground_test = absorptivity*A_side*sum(Fground_test)* ...
            ground_reflectance*GHI_test.';

        Qsolar_test = Qdir_test+Qdiff_test+Qground_test;

        % Initialize the separate test-day two-node thermal model.
        % The measured initial PVC surface temperature is used as the
        % initial pipe-node temperature; this is a lumped-node assumption.
        Ntest = numel(test_time);
        Tpipe_test_K = zeros(1,Ntest);
        Twater_test_K = zeros(1,Ntest);

        Tpipe_test_K(1) = exp_surface_PVC_C(1)+273.15;
        Twater_test_K(1) = exp_water_PVC_C(1)+273.15;

        % Apply the same thermal network and end-cap treatment used in
        % the annual model.
        for it = 1:Ntest-1
            Tp = Tpipe_test_K(it);
            Tw = Twater_test_K(it);
            Ta = Ta_test_C(it)+273.15;

            Tsky = max(Ta-6,1);
            hconv = h_wind(wind_test(it));

            Qconv_test = hconv*A_outer*(Tp-Ta);

            hrad_pipe = emissivity*sigma*(Tp+Tsky)*(Tp^2+Tsky^2);
            Qrad_test = hrad_pipe*A_outer*(Tp-Tsky);

            Qpipewater_test = (Tp-Tw)/R_pipe_water;

            hrad_cap = emissivity*sigma*(Tw+Tsky)*(Tw^2+Tsky^2);
            hext_cap = hconv+hrad_cap;
            Text_equiv = (hconv*Ta+hrad_cap*Tsky)/hext_cap;

            Rcap_external = 1/(hext_cap*A_caps_outside);
            Rcap_total = R_cap_inside+R_cap_cond+Rcap_external;
            Qcap_test = (Tw-Text_equiv)/Rcap_total;

            Tpipe_test_K(it+1) = Tp + ...
                (Qsolar_test(it)-Qconv_test-Qrad_test-Qpipewater_test)* ...
                dt/C_pipe;

            Twater_test_K(it+1) = Tw + ...
                (Qpipewater_test-Qcap_test)*dt/C_water;
        end

        Twater_test_C = Twater_test_K-273.15;

        fprintf('\nOpen-Meteo historical radiation loaded for Minneapolis, Nov. 14, 2026.\n');
        fprintf('Source: Open-Meteo Historical Weather API (ERA5 reanalysis).\n');
        fprintf('Note: modeled grid data, not pyranometer observations.\n');

    catch ME
        warning('Could not retrieve/run online test-day weather model: %s', ...
            ME.message);
        run_online_testday_model = false;
    end
end

%% 20. EXPERIMENTAL COMPARISON PLOTS

% Use local clock times on all experimental plots.
exp_heating_datetime = datetime(2026,11,14,10,30,0, ...
    'TimeZone','America/Chicago') + hours(0:5);

exp_cooling_datetime = datetime(2026,11,14,[16 17],[30 30],[0 0], ...
    'TimeZone','America/Chicago');

% Figure 7: measured water temperatures, with the modeled PVC result
% included when the online test-day model runs successfully.
figure('Name','Experimental Water Temperature - PVC vs Solar Bag', ...
    'NumberTitle','off','Color','w');
plot(exp_heating_datetime,exp_water_PVC_C,'o-', ...
    'LineWidth',1.8,'MarkerSize',7);
hold on;
plot(exp_heating_datetime,exp_water_bag_C,'s-', ...
    'LineWidth',1.8,'MarkerSize',7);

if run_online_testday_model
    model_sample_times = [0 1 2 3 4 5 6 7];
    model_sample_idx = round(model_sample_times*3600/dt)+1;
    model_sample_idx = min(model_sample_idx,numel(Twater_test_C));

    plot(test_time(model_sample_idx(1:6)), ...
        Twater_test_C(model_sample_idx(1:6)), ...
        'k--','LineWidth',1.6);
end

grid on;
xlabel('Local time on November 14, 2026');
ylabel('Measured / modeled water temperature [deg C]');
title('November 14 Experiment: Water Temperature');

if run_online_testday_model
    legend('Black PVC tube - measured','Solar bag - measured', ...
        'PVC model - online historical radiation','Location','best');
else
    legend('Black PVC tube','Solar bag','Location','best');
end

xlim([exp_heating_datetime(1)-minutes(15), ...
    exp_heating_datetime(end)+minutes(15)]);
xticks(exp_heating_datetime);
xtickformat('h:mm a');
set(gca,'FontSize',10,'LineWidth',1);

% Figure 8: measured surface temperatures and ambient air temperature.
figure('Name','Experimental Surface Temperature', ...
    'NumberTitle','off','Color','w');
plot(exp_heating_datetime,exp_surface_PVC_C,'o-', ...
    'LineWidth',1.8,'MarkerSize',7);
hold on;
plot(exp_heating_datetime,exp_surface_bag_C,'s-', ...
    'LineWidth',1.8,'MarkerSize',7);
plot(exp_heating_datetime,exp_ambient_heating_C,'k--', ...
    'LineWidth',1.4);

grid on;
xlabel('Local time on November 14, 2026');
ylabel('Measured temperature [deg C]');
title('November 14 Experiment: Surface and Ambient Temperatures');
legend('PVC surface','Solar-bag surface','Ambient air','Location','best');
xlim([exp_heating_datetime(1)-minutes(15), ...
    exp_heating_datetime(end)+minutes(15)]);
xticks(exp_heating_datetime);
xtickformat('h:mm a');
set(gca,'FontSize',10,'LineWidth',1);

% Figure 9: measured water temperatures during the cooling period.
figure('Name','Experimental Cooling - PVC vs Solar Bag', ...
    'NumberTitle','off','Color','w');
plot(exp_cooling_datetime,exp_water_PVC_cooling_C,'o-', ...
    'LineWidth',1.8,'MarkerSize',7);
hold on;
plot(exp_cooling_datetime,exp_water_bag_cooling_C,'s-', ...
    'LineWidth',1.8,'MarkerSize',7);

grid on;
xlabel('Local time on November 14, 2026');
ylabel('Measured water temperature [deg C]');
title('November 14 Experiment: Post-Sunset Cooling');
legend('Black PVC tube','Solar bag','Location','best');
xlim([exp_cooling_datetime(1)-minutes(15), ...
    exp_cooling_datetime(end)+minutes(15)]);
xticks(exp_cooling_datetime);
xtickformat('h:mm a');
set(gca,'FontSize',10,'LineWidth',1);

%% 21. EXPERIMENTAL PERFORMANCE SUMMARY

% Calculate each device's maximum measured water-temperature rise
% relative to its own initial 10:30 AM water temperature.
PVC_initial_C = exp_water_PVC_C(1);
bag_initial_C = exp_water_bag_C(1);

[PVC_peak_C, PVC_peak_idx] = max(exp_water_PVC_C);
[bag_peak_C, bag_peak_idx] = max(exp_water_bag_C);

PVC_peak_rise_C = PVC_peak_C-PVC_initial_C;
bag_peak_rise_C = bag_peak_C-bag_initial_C;

% Compare the 3:30 PM heating measurement with the 5:30 PM cooling
% measurement. This is a two-hour clock-time difference.
PVC_cooling_change_2hr_C = ...
    exp_water_PVC_cooling_C(end)-exp_water_PVC_C(end);
bag_cooling_change_2hr_C = ...
    exp_water_bag_cooling_C(end)-exp_water_bag_C(end);

fprintf('\n====================================================\n');
fprintf(' NOVEMBER 14, 2026 EXPERIMENTAL COMPARISON\n');
fprintf(' Minneapolis, Minnesota | Outdoor, unshaded\n');
fprintf('====================================================\n');

fprintf('PVC initial water temperature: %.1f deg C\n',PVC_initial_C);
fprintf('PVC peak water temperature: %.1f deg C at %.1f hr elapsed\n', ...
    PVC_peak_C,exp_elapsed_heating_hr(PVC_peak_idx));
fprintf('PVC maximum measured rise: %.1f deg C\n',PVC_peak_rise_C);

fprintf('Solar-bag initial water temperature: %.1f deg C\n',bag_initial_C);
fprintf('Solar-bag peak water temperature: %.1f deg C at %.1f hr elapsed\n', ...
    bag_peak_C,exp_elapsed_heating_hr(bag_peak_idx));
fprintf('Solar-bag maximum measured rise: %.1f deg C\n',bag_peak_rise_C);

fprintf(['PVC water-temperature change from 3:30 to 5:30 PM ', ...
    '(2 clock hours): %.1f deg C\n'],PVC_cooling_change_2hr_C);
fprintf(['Solar-bag water-temperature change from 3:30 to 5:30 PM ', ...
    '(2 clock hours): %.1f deg C\n'],bag_cooling_change_2hr_C);

% Compare model predictions with all eight measured PVC water-temperature
% samples when the online test-day model is available.
if run_online_testday_model
    exp_pvc_all_C = [exp_water_PVC_C exp_water_PVC_cooling_C];

    model_pvc_all_C = interp1(hours(test_time-test_start), ...
        Twater_test_C,[0 1 2 3 4 5 6 7],'linear');

    pvc_error_C = model_pvc_all_C-exp_pvc_all_C;

    fprintf('PVC test-day model MAE (8 clock-time samples): %.2f deg C\n', ...
        mean(abs(pvc_error_C)));
    fprintf('PVC test-day model RMSE (8 clock-time samples): %.2f deg C\n', ...
        sqrt(mean(pvc_error_C.^2)));
else
    fprintf(['PVC test-day model comparison skipped because online ', ...
        'data were unavailable.\n']);
end

fprintf(['NOTE: The spreadsheet sunset annotation conflicts with its ', ...
    'cooling clock-time/elapsed-time labels. Cooling plots use the ', ...
    'recorded clock times; the clock-time temperature change uses ', ...
    'the 3:30 PM and 5:30 PM measurements.\n']);

fprintf(['NOTE: The annual Yellowstone TMY simulation remains separate. ', ...
    'The optional Minneapolis test-day comparison uses online ERA5 ', ...
    'radiation estimates plus measured ambient temperature and wind.\n']);

%% LOCAL HELPER FUNCTION: CONVERT TABLE COLUMNS TO NUMERIC VECTORS

function out = toNumericColumn(colData)
    if iscell(colData) || isstring(colData) || ischar(colData)
        out = str2double(string(colData));
    else
        out = double(colData);
    end

    out = out(:);
end

%% LOCAL FUNCTION: APPROXIMATE SOLAR POSITION FOR A TMY YEAR

function [elevationDeg,azimuthDeg] = ...
    solarPositionTMY(timeHours,latitudeDeg,longitudeDeg,utcOffsetHours)

    % Convert location and time inputs to the forms used by the
    % approximate solar-position equations.
    lat = deg2rad(latitudeDeg);
    dayNumber = min(floor(timeHours/24)+1,365);
    localHour = mod(timeHours,24);

    % Fractional year angle [rad].
    gamma = 2*pi/365.*(dayNumber-1+(localHour-12)/24);

    % Equation of time [minutes].
    equationTime = 229.18.*(0.000075 + 0.001868.*cos(gamma) ...
        - 0.032077.*sin(gamma) - 0.014615.*cos(2*gamma) ...
        - 0.040849.*sin(2*gamma));

    % Solar declination [rad].
    declination = 0.006918 - 0.399912.*cos(gamma) ...
        + 0.070257.*sin(gamma) - 0.006758.*cos(2*gamma) ...
        + 0.000907.*sin(2*gamma) - 0.002697.*cos(3*gamma) ...
        + 0.00148.*sin(3*gamma);

    % Convert local standard time to apparent solar time.
    standardMeridian = 15*utcOffsetHours;
    timeCorrection_min = equationTime + ...
        4*(longitudeDeg-standardMeridian);

    solarTime = localHour + timeCorrection_min/60;
    hourAngle = deg2rad(15*(solarTime-12));

    % Solar elevation angle.
    sinElevation = sin(lat).*sin(declination) + ...
        cos(lat).*cos(declination).*cos(hourAngle);
    sinElevation = min(max(sinElevation,-1),1);
    elevation = asin(sinElevation);

    % Solar azimuth, clockwise from north.
    azimuth = atan2(sin(hourAngle), ...
        cos(hourAngle).*sin(lat)-tan(declination).*cos(lat)) + pi;
    azimuth = mod(azimuth,2*pi);

    elevationDeg = rad2deg(elevation);
    azimuthDeg = rad2deg(azimuth);
end
