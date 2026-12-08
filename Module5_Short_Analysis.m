%% Import and process specimens
clear;
clc;
close all;
%% Import files
folder = fullfile(getenv('HOME'), 'Desktop', 'instron data');
measurements = readcell(fullfile(folder, ...
    'Data Pooling(Measurement Data) (1).csv'));
files = dir(fullfile(folder, '**', 'team*.csv'));
fprintf('Total Instron files found: %d\n', length(files));
%% Initialize variables
count = 0;
results = table();
samples = struct([]);
%% Analyze each specimen
for i = 1:length(files)
    % Identify specimen from filename
    filename = files(i).name;
    % Exclude the confirmed incorrect duplicate before processing.
    if strcmpi(filename, 'team17_collagenase_1_20261112_164125_1_1.csv')
        fprintf('Excluded incorrect duplicate: %s\n', filename);
        continue
    end
    info = regexp(lower(filename), ...
        '^team(\d+)_(control|collagenase|elastase)_(\d+)_', ...
        'tokens', 'once');
    if isempty(info)
        fprintf('Unrecognized filename: %s\n', filename);
        continue
    end
    team = str2double(info{1});
    treatment = string(info{2});
    specimen = str2double(info{3});
    % Match specimen to measurement spreadsheet
    sample_name = treatment + " " + string(specimen);
    row = find(strcmpi(strtrim(string(measurements(:,1))), ...
        sample_name), 1);
    col = find(strcmpi(strtrim(string(measurements(1,:))), ...
        "Team " + string(team)), 1);
    if isempty(row) || isempty(col)
        fprintf('No matching measurements: %s\n', filename);
        continue
    end
    % Check whether specimen worked
    status = lower(strtrim(string(measurements{row,col})));
    if ismissing(status) || status ~= "worked"
        continue
    end
    % Extract initial dimensions (mm)
    width = str2double(string(measurements{row+1,col}));
    thickness = str2double(string(measurements{row+2,col}));
    L0 = str2double(string(measurements{row+3,col}));
    % Correct Team 4 Control 2
    if team == 4 && treatment == "control" && specimen == 2
        L0 = 8.3;
    end
    % Check for invalid dimensions
    if any(~isfinite([width thickness L0])) || ...
            any([width thickness L0] <= 0)
        fprintf('Invalid dimensions: %s\n', filename);
        continue
    end
    % Initial cross-sectional area
    A0 = width * thickness;
    data = readmatrix(fullfile(files(i).folder, filename), ...
        'NumHeaderLines', 2);
    displacement = data(:,2);
    force = data(:,3);
    % Remove invalid data points
    valid = isfinite(displacement) & isfinite(force);
    displacement = displacement(valid);
    force = force(valid);
    if length(force) < 30
        fprintf('Insufficient data: %s\n', filename);
        continue
    end
    displacement = decimate(displacement,10);
    force = decimate(force,10);
    % Engineering stress (MPa)
    stress = force / A0;
    % Green-Lagrange strain
    lambda = (L0 + displacement) / L0;
    strain = 0.5 * (lambda.^2 - 1);
    % Convert strain to percentage for plotting
    UTS = max(stress);
    count = count + 1;
    samples(count).team = team;
    samples(count).treatment = treatment;
    samples(count).specimen = specimen;
    samples(count).strain = strain;
    samples(count).stress = stress;
    samples(count).UTS = UTS;
    new_row = table(team, treatment, specimen, ...
        width, thickness, L0, A0, UTS, ...
        string(filename), ...
        'VariableNames', {'Team','Treatment','Specimen', ...
        'Width_mm','Thickness_mm','Length_mm', ...
        'Area_mm2','UTS_MPa','Filename'});
    results = [results; new_row];
end
assert(count > 0, "No eligible specimens found.");
%% Fit mechanical properties
manual = table([3;5;5;7;7;12;16;20], ...
    ["elastase";"collagenase";"control";"elastase";"elastase"; ...
     "collagenase";"elastase";"collagenase"], ...
    [3;1;2;1;2;3;3;1], [13;39;31;0;55;10;12;4.5], ...
    [17.5;50;37;25;75;14.5;18;8], ...
    'VariableNames',{'Team','Treatment','Specimen','Low','High'});
n = length(samples);
modulus_all = NaN(n,1);
toe_length_all = NaN(n,1);
R_squared_all = NaN(n,1);
adjusted = false(n,1);
fit_start = NaN(n,1);
fit_end = NaN(n,1);
toe_endpoint = NaN(n,1);
toe_recovered = false(n,1);
%% Analyze each specimen
for i = 1:n
    strain = samples(i).strain;
    stress = samples(i).stress;
    team = results.Team(i);
    treatment = lower(strtrim(string(results.Treatment(i))));
    specimen = results.Specimen(i);
    [UTS, peak_idx] = max(stress);
    if UTS <= 0
        continue
    end
    % Only use data before UTS
    x = strain(1:peak_idx);
    y = stress(1:peak_idx);
    lower_idx = find(y >= 0.4*UTS, 1, 'first');
    upper_idx = find(y >= 0.8*UTS, 1, 'first');
    k = find(manual.Team == team & manual.Treatment == treatment & ...
        manual.Specimen == specimen, 1);
    manual_range = [];
    if ~isempty(k)
        manual_range = [manual.Low(k), manual.High(k)];
    end
    if ~isempty(manual_range)
        lower_idx = find(x*100 >= manual_range(1), ...
            1, 'first');
        upper_idx = find(x*100 <= manual_range(2), ...
            1, 'last');
        adjusted(i) = true;
        fprintf('Manual adjustment: Team %d, %s %d, %.1f-%.1f%%\n', ...
            team, char(treatment), specimen, ...
            manual_range(1), manual_range(2));
    end
    if isempty(lower_idx) || isempty(upper_idx)
        continue
    end
    if upper_idx - lower_idx < 3
        continue
    end
    x_linear = x(lower_idx:upper_idx);
    y_linear = y(lower_idx:upper_idx);
    if max(x_linear) == min(x_linear)
        continue
    end
    p = polyfit(x_linear, y_linear, 1);
    modulus = p(1);
    y_fit = polyval(p, x_linear);
    SS_res = sum((y_linear - y_fit).^2);
    SS_tot = sum((y_linear - mean(y_linear)).^2);
    R_squared = 1 - SS_res/SS_tot;
y_extended = polyval(p, x);
difference = abs(y - y_extended);
tolerance = 0.02 * UTS;
% Find a valid starting point within the linear region
fit_indices = lower_idx:upper_idx;
valid_points = fit_indices( ...
    difference(fit_indices) <= tolerance);
toe_length = NaN;
toe_idx = lower_idx;
if ~isempty(valid_points)
    % Start at the first point that agrees with the fit
    toe_idx = valid_points(1);
    % Work backward to identify the toe region endpoint
    while toe_idx > 1 && ...
            difference(toe_idx-1) <= tolerance
        toe_idx = toe_idx - 1;
    end
    toe_length = (x(toe_idx) - x(1))*100;
end
    fit_start(i) = x(lower_idx)*100;
    fit_end(i) = x(upper_idx)*100;
    toe_recovered(i) = difference(lower_idx) > tolerance && isfinite(toe_length);
    if isfinite(toe_length)
        toe_endpoint(i) = x(toe_idx)*100;
    end
    modulus_all(i) = modulus;
    toe_length_all(i) = toe_length;
    R_squared_all(i) = R_squared;
end
%% Add new parameters to results table
results.Modulus_MPa = modulus_all;
results.Toe_Length_Percent = toe_length_all;
results.R_Squared = R_squared_all;
results.Manual_Adjustment = adjusted;
results.Fit_Start_Percent = fit_start;
results.Fit_End_Percent = fit_end;
results.Toe_Endpoint_Percent = toe_endpoint;
results.Toe_Recovered = toe_recovered;
%% Export complete results
writetable(results, fullfile(folder, ...
    'Complete_Tensile_Results.csv'));
save(fullfile(folder, 'Complete_Tensile_Data.mat'), ...
    'samples', 'results');
writetable(results(adjusted | toe_recovered,:),fullfile(folder,'Fit_Review.csv'));
assert(all(isfinite(modulus_all) & isfinite(toe_length_all) & ...
    isfinite(R_squared_all) & R_squared_all >= .95 & modulus_all > 0 & toe_length_all >= 0), ...
    'Some fits require review.');
%% Treatment statistics and sensitivity analysis
Treatment = ["control";"collagenase";"elastase"];
properties = {'UTS_MPa','Modulus_MPa','Toe_Length_Percent'};
short = results.Length_mm < 11;
thin = results.Thickness_mm <= .11;
keep = [~thin, ~short & ~thin, ~short];
N = zeros(3,3); M = N; SD = N; Ns = N; Ms = N; Ss = N;
Full_P_Value = zeros(3,1); Sensitivity_P_Value = Full_P_Value;
for j = 1:3
    v = results.(properties{j});
    Full_P_Value(j) = kruskalwallis(v,categorical(results.Treatment),'off');
    Sensitivity_P_Value(j) = kruskalwallis(v(keep(:,j)), ...
        categorical(results.Treatment(keep(:,j))),'off');
    for i = 1:3
        g = results.Treatment == Treatment(i);
        a = v(g); b = v(g & keep(:,j));
        N(i,j) = numel(a); M(i,j) = mean(a); SD(i,j) = std(a);
        Ns(i,j) = numel(b); Ms(i,j) = mean(b); Ss(i,j) = std(b);
    end
end
Summary = table(Treatment,N(:,1),M(:,1),SD(:,1),M(:,2),SD(:,2),M(:,3),SD(:,3), ...
    'VariableNames',{'Treatment','N','UTS_mean','UTS_std','Modulus_mean','Modulus_std','Toe_mean','Toe_std'});
Sensitivity = table(Treatment,Ns(:,1),Ms(:,1),Ss(:,1),Ns(:,2),Ms(:,2),Ss(:,2),Ns(:,3),Ms(:,3),Ss(:,3), ...
    'VariableNames',{'Treatment','N_UTS','UTS_mean','UTS_std','N_Modulus','Modulus_mean','Modulus_std','N_Toe','Toe_mean','Toe_std'});
Property = ["Ultimate Tensile Strength";"Elastic Modulus";"Toe Region Length"];
Comparison = table(Property,Full_P_Value,Sensitivity_P_Value);
disp(Summary); disp(Sensitivity); disp(Comparison);
writetable(Summary,fullfile(folder,'Treatment_Group_Summary.csv'));
writetable(Sensitivity,fullfile(folder,'Sensitivity_Analysis.csv'));
writetable(Comparison,fullfile(folder,'Statistical_Results.csv'));
assert(isequal(N(:,1),[45;50;56]),'Unexpected specimen counts.');
%% PART 7: Representative curves
%% Identify specimens eligible for representative curves
eligible = results.Length_mm >= 11 & ...
    results.Thickness_mm > 0.11;
%% Treatment groups
Treatment = ["control";
             "collagenase";
             "elastase"];
Colors = [0.15 0.15 0.15;
          0.20 0.45 0.80;
          0.85 0.30 0.20];
representative_idx = zeros(3,1);
%% Create figure
figure;
hold on;
%% Select representative specimen from each group
for i = 1:3
    idx = find(results.Treatment == Treatment(i) ...
        & eligible);
    group = results(idx,:);
    % Mechanical properties
    UTS = group.UTS_MPa;
    Modulus = group.Modulus_MPa;
    Toe = group.Toe_Length_Percent;
    % Calculate distance from treatment medians
    UTS_distance = (UTS - median(UTS)) / std(UTS);
    Modulus_distance = ...
        (Modulus - median(Modulus)) / std(Modulus);
    Toe_distance = ...
        (Toe - median(Toe)) / std(Toe);
    % Combined distance
    distance = sqrt(UTS_distance.^2 + ...
        Modulus_distance.^2 + Toe_distance.^2);
    % Find specimen closest to group medians
    [~, closest] = min(distance);
    representative_idx(i) = idx(closest);
    k = representative_idx(i);
    strain = samples(k).strain;
    stress = samples(k).stress;
    plot(strain*100, stress, ...
        'Color', Colors(i,:), ...
        'LineWidth', 2);
end
%% Format graph
xlabel('Lagrangian Strain (%)');
ylabel('Engineering Stress (MPa)');
title('Representative Stress-Strain Curves');
legend('Control', 'Collagenase', 'Elastase', ...
    'Location', 'best');
set(gca, 'FontSize', 12);
grid on;
box on;
%% Save figure
xlim([0 55]);
ylim([0 2.7]);
exportgraphics(gcf, fullfile(folder, ...
    'Representative_Stress_Strain_Curves.png'), ...
    'Resolution', 300);
%% Display selected specimens
disp('Selected representative specimens:');
disp(results(representative_idx, ...
    {'Team','Treatment','Specimen', ...
    'UTS_MPa','Modulus_MPa', ...
    'Toe_Length_Percent','R_Squared'}));
writetable(results(representative_idx,:),fullfile(folder,'Representative_Specimens.csv'));
%% Mechanical property figures (individual and combined)
labels = {'Control','Collagenase','Elastase'};
ylabels = {'Ultimate Tensile Strength (MPa)','Elastic Modulus (MPa)','Toe Region Strain Range (%)'};
output = {'UTS_Comparison.png','Modulus_Comparison.png','Toe_Length_Comparison.png'};
for combined = [false true]
    rng(1);
    if combined
        figure('Color','w','Position',[100 100 1200 420]);
        tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
    end
    for j = 1:3
        if combined, nexttile; else, figure; end
        hold on;
        b = bar(1:3,M(:,j));
        b.FaceColor = 'flat'; b.CData = Colors; b.FaceAlpha = .35;
        v = results.(properties{j});
        for i = 1:3
            a = v(results.Treatment == Treatment(i));
            x = i + .25*(rand(numel(a),1)-.5);
            scatter(x,a,25,Colors(i,:),'filled','MarkerFaceAlpha',.6);
        end
        errorbar(1:3,M(:,j),SD(:,j),'k','LineStyle','none','LineWidth',1.5,'CapSize',12);
        xticks(1:3); xticklabels(labels); ylabel(ylabels{j}); box on;
        if combined
            letters = 'ABC';
            title(sprintf('%c. %s',letters(j),char(Property(j))));
            xtickangle(20); set(gca,'FontSize',10);
        else
            title(Property(j) + " by Treatment"); set(gca,'FontSize',12);
            exportgraphics(gcf,fullfile(folder,output{j}),'Resolution',300);
        end
    end
    if combined
        exportgraphics(gcf,fullfile(folder,'Combined_Mechanical_Properties.png'),'Resolution',300);
    end
end
