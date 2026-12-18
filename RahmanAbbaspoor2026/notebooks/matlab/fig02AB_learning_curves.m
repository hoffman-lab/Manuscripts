function fig02AB_learning_curves(varargin)
% FIG02AB_LEARNING_CURVES  Figure 2A and 2B, rendered in MATLAB.
%

p = inputParser;
addParameter(p, 'PatchSet1Screen4', true, @islogical);
addParameter(p, 'OutputName', 'fig02AB_learning_curves', @ischar);
parse(p, varargin{:});
patchSet1 = p.Results.PatchSet1Screen4;
outName   = p.Results.OutputName;


here    = fileparts(mfilename('fullpath'));
repo    = fullfile(here, '..', '..');
dataDir = fullfile(repo, 'data', 'behavior');
figDir  = fullfile(repo, 'outputs', 'figures');
statDir = fullfile(repo, 'outputs', 'stats');
if ~isfolder(figDir),  mkdir(figDir);  end
if ~isfolder(statDir), mkdir(statDir); end

fprintf('data   : %s\n', dataDir);
fprintf('figures: %s\n', figDir);
fprintf('patch set-1 screen-4 curve: %d\n\n', patchSet1);

animals   = {'WI', 'FN'};      % monkey W, monkey F
animalLbl = {'W',  'F'};
% Rows dropped from PerformanceTable, as in the original script.
dropRows  = {[4 5 13], 1:6};

fh = figure('Position', [0 0 1700 900], 'Renderer', 'painters', ...
            'Color', 'w', 'Visible', 'off');

ax1_0 = axes('Position', [0.05 0.10 0.30 0.50]);   % W learning curves
ax1_2 = axes('Position', [0.05 0.62 0.30 0.20]);   % W learning points
ax2_0 = axes('Position', [0.37 0.10 0.30 0.50]);   % F learning curves
ax2_2 = axes('Position', [0.37 0.62 0.30 0.20]);   % F learning points

RecentColor = [ 60 204 253; 60 152 253; 0 81 186; 3 4 94] / 255;

curveAx = {ax1_0, ax2_0};
pointAx = {ax1_2, ax2_2};

curveRows = {};
pointRows = {};

% ============================ 2A / 2B: curves and learning points =========
for s = 1:numel(animals)
    animal = animals{s};
    S = load(fullfile(dataDir, sprintf('PerformanceTable_%s.mat', animal)));
    PerformanceTable = S.PerformanceTable;

    if strcmp(animal, 'WI') && patchSet1
        n = size(PerformanceTable.Performance{1,1}{1,4}, 1);
        PerformanceTable.Performance{1,1}{1,4}(:,2) = ones(n, 1);
        fprintf('  [patch] %s set 1 screen 4 curve overwritten with ones(%d,1)\n', ...
                animal, n);
    end
    PerformanceTable(dropRows{s}, :) = [];

    nSets = size(PerformanceTable, 1);
    fprintf('  Animal %s: N = %d sets after exclusions\n', animalLbl{s}, nSets);

    A = curveAx{s};
    hold(A, 'on')
    for SCR = 1:4
        tmp = cellfun(@(X) X{1, SCR}, PerformanceTable.Performance, ...
                      'UniformOutput', false);
        Trs = cellfun(@(X) size(X, 1), tmp);
        ScreenPerformance = NaN(numel(Trs), max(Trs));
        for k = 1:numel(Trs)
            ScreenPerformance(k, 1:Trs(k)) = tmp{k}(:, 2);
        end
        mSCR = mean(ScreenPerformance, 1, 'omitnan');
        nSCR = sum(~isnan(ScreenPerformance), 1);

        plot(A, mSCR(2:end), 'LineWidth', 3, 'Color', RecentColor(SCR, :))

        for t = 2:min(numel(mSCR), 101)
            curveRows(end+1, :) = {animal, animalLbl{s}, SCR, t-1, ...
                                   mSCR(t), nSCR(t)}; %#ok<AGROW>
        end
    end
    plot(A, [0 100], [.25 .25], 'LineWidth', 3, 'LineStyle', '--', ...
         'Color', [0.5 0.5 0.5])
    ylim(A, [0 1.05]); xlim(A, [0 100])
    set(A, 'Box', 'off', 'TickDir', 'out', 'FontSize', 15, 'YTick', 0:.2:1)
    xlabel(A, 'Trial'); ylabel(A, 'Probability Correct')
    title(A, sprintf('Animal %s  (N = %d sets)', animalLbl{s}, nSets), ...
          'FontWeight', 'normal')

    % --- learning points -------------------------------------------------
    LearningTrial = cell2mat(PerformanceTable.LearningTrial);
    med = median(LearningTrial, 1, 'omitnan');

    B = pointAx{s};
    boxchart(B, LearningTrial, 'Orientation', 'horizontal', 'LineWidth', 2);
    text(B, med + 0.5, [1 2 3 4]', num2str(med'), 'FontSize', 13)
    xlim(B, [0 100])
    set(B, 'Box', 'off', 'TickDir', 'out', 'FontSize', 15, 'YDir', 'reverse')
    if s == 2
        set(B, 'YTick', [], 'YColor', [1 1 1])
    else
        ylabel(B, 'Screen #')
    end

    fprintf('      median learning point by screen = [%s]\n', ...
            strjoin(compose('%.1f', med), ', '));

    for SCR = 1:4
        v = LearningTrial(:, SCR);
        pointRows(end+1, :) = {animal, animalLbl{s}, SCR, nSets, ...
                               median(v, 'omitnan'), mean(v, 'omitnan'), ...
                               prctile(v, 25), prctile(v, 75), ...
                               min(v), max(v)}; %#ok<AGROW>
    end
end

% ==================================================================== out ==
base = fullfile(figDir, outName);
set(fh, 'PaperPositionMode', 'auto', 'PaperUnits', 'points', ...
        'PaperSize', fh.Position(3:4));
print(fh, base, '-dsvg', '-r300')
print(fh, base, '-dpdf', '-r300', '-bestfit')
print(fh, base, '-dtiff', '-r300')
savefig(fh, base)
close(fh)
fprintf('\n  wrote %s.{svg,pdf,tif,fig}\n', base);

T1 = cell2table(curveRows, 'VariableNames', ...
    {'animal','animal_label','screen','trial','mean_p_correct','n_sets'});
T2 = cell2table(pointRows, 'VariableNames', ...
    {'animal','animal_label','screen','n_sets','median_learning_point', ...
     'mean_learning_point','q25','q75','min','max'});
T1.patch_set1_screen4 = repmat(patchSet1, height(T1), 1);
T2.patch_set1_screen4 = repmat(patchSet1, height(T2), 1);

% Suffix the CSVs with the run name so variant runs do not overwrite the
% canonical ones.
if strcmp(outName, 'fig02AB_learning_curves')
    sfx = '';
else
    sfx = ['_' erase(outName, 'fig02AB_learning_curves')];
    sfx = strrep(sfx, '__', '_');
end
writetable(T1, fullfile(statDir, ['fig02AB_learning_curves_matlab' sfx '.csv']));
writetable(T2, fullfile(statDir, ['fig02AB_learning_points_matlab' sfx '.csv']));
fprintf('  wrote 2 source-data CSVs to outputs/stats/ (suffix "%s")\n', sfx);
end
