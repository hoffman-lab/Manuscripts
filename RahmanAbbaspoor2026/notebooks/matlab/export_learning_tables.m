function export_learning_tables(dataDir)
% EXPORT_LEARNING_TABLES  Flatten PerformanceTable_*.mat into plain CSV.
%
% PerformanceTable is a MATLAB `table` holding cell arrays, which no Python
% MAT reader can parse. This writes two language-neutral CSVs per animal so
% the Figure 2 statistics can be reproduced (and audited) outside MATLAB:
%
%   learning_points_<animal>.csv   one row per set x screen
%       set_index, set_name, domain, screen, learning_trial, n_trials
%
%   learning_curves_<animal>.csv   one row per set x screen x trial
%       set_index, screen, trial, p05, pmode, p95
%
% Usage (from this folder):
%   export_learning_tables            % defaults to ../../outputs/original/behavior
%   matlab -batch "export_learning_tables"

if nargin < 1
    here = fileparts(mfilename('fullpath'));
    dataDir = fullfile(here, '..', '..', 'data', 'behavior');
end

animals = {'FN', 'WI'};

for a = 1:numel(animals)
    animal = animals{a};
    matPath = fullfile(dataDir, sprintf('PerformanceTable_%s.mat', animal));
    if ~isfile(matPath)
        fprintf('  [MISS] %s\n', matPath);
        continue
    end
    S = load(matPath);
    PerformanceTable = S.PerformanceTable;
    nSets = size(PerformanceTable, 1);

    pointRows = {};
    curveRows = {};

    for s = 1:nSets
        lt = PerformanceTable.LearningTrial{s};      % 1 x 4
        perf = PerformanceTable.Performance{s};      % 1 x 4 cell of [n x 3]
        setName = asText(PerformanceTable.Set(s));
        domain  = asText(PerformanceTable.Domain(s));

        for scr = 1:numel(lt)
            P = perf{scr};                            % [p05 pmode p95]
            pointRows(end+1, :) = {s, setName, domain, scr, lt(scr), size(P, 1)}; %#ok<AGROW>
            for tr = 1:size(P, 1)
                curveRows(end+1, :) = {s, scr, tr, P(tr,1), P(tr,2), P(tr,3)}; %#ok<AGROW>
            end
        end
    end

    T1 = cell2table(pointRows, 'VariableNames', ...
        {'set_index','set_name','domain','screen','learning_trial','n_trials'});
    T2 = cell2table(curveRows, 'VariableNames', ...
        {'set_index','screen','trial','p05','pmode','p95'});

    % Written into the re-run tree, never back over the published CSVs that
    % figure_generator/outputs/original/behavior/ ships and that every figure
    % reads. Running this copy cannot disturb the published bundle.
    outDir = fullfile(here, '..', '..', 'outputs', 'stats');
    if ~isfolder(outDir), mkdir(outDir); end
    out1 = fullfile(outDir, sprintf('learning_points_%s.csv', animal));
    out2 = fullfile(outDir, sprintf('learning_curves_%s.csv', animal));
    writetable(T1, out1);
    writetable(T2, out2);
    fprintf('  [ok] %s: %d sets -> %s (%d rows), %s (%d rows)\n', ...
        animal, nSets, out1, height(T1), out2, height(T2));
end
end


function s = asText(v)
% Coerce a table cell/char/string element to a plain char row vector.
while iscell(v) && ~isempty(v)
    v = v{1};
end
if isstring(v)
    v = char(v);
elseif isnumeric(v)
    v = num2str(v);
end
if isempty(v)
    v = '';
end
s = string(v);
end
