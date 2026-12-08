%SETUP_PATHS  Add the project folders to the MATLAB path and create
%   the output folders. Run once per MATLAB session from the repo root.
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'functions'));
addpath(fullfile(root, 'src'));
cd(root);
for d = {'data', 'results', fullfile('results','figures'), fullfile('results','tables')}
    if ~exist(d{1}, 'dir'), mkdir(d{1}); end
end
try  % LaTeX labels in MATLAB (not all are supported by Octave)
    set(groot, 'defaultTextInterpreter', 'latex');
    set(groot, 'defaultAxesTickLabelInterpreter', 'latex');
    set(groot, 'defaultLegendInterpreter', 'latex');
catch
end
fprintf('Paths set. Root: %s\n', root);
