%% A tutorial for the complex-valued improved Loewner Framework for modal analysis
% Modal identification of a noise-free six-degree-of-freedom system, from its
% frequency response functions to the selected modes, with the complex-valued
% improved Loewner Framework.
%
% The improved Loewner Framework (iLF) identifies modal parameters by tangential
% interpolation of measured frequency response functions (FRFs) [2-4]. In its
% standard form, every frequency sample is paired with its complex conjugate and
% the Loewner pencil is mapped to real entries, which doubles its size. The
% complex-valued iLF (C-iLF) interpolates the measured samples as they are, so
% the pencil keeps the size of the data [1].
%
% This tutorial applies the complete C-iLF procedure to the noise-free
% six-degree-of-freedom (6-DoF) system of the numerical case study of [1].
% The procedure comprises the identification over a sweep of model orders, the
% stabilisation diagram with *manual pole selection*, and the comparison of the
% selected modes with the analytical ones. The tutorial closes by comparing the
% size of the Loewner matrix and the run time with those of the standard iLF.
%
% *USAGE:* Open |tutorial.mlx| in the Live Editor, or run |tutorial_plain.m|,
% from the repository folder. The script clears the workspace, closes all
% figures and sets the default text interpreters to LaTeX for the MATLAB
% session; Section 4 waits until the poles are selected on the stabilisation
% diagram. The settings are in the Setup section: |pickManually| (|true| to
% click the poles, |false| to reproduce the selection in |presetPicks|, which
% is also used when no display is available) and |presetPicks| (one row
% [order, frequency in Hz] per mode).
%
% *OUTPUT:* No files are written. Figures: the 6-DoF schematic, the FRF
% magnitudes, the stabilisation diagram with the _Mode Selection Panel_, the
% mode shapes and the FRF fit. Tables in the Command Window: the analytical
% modal parameters, the selected modes against the analytical ones (errors in
% frequency and damping ratio, MAC), and the Loewner matrix size and sweep
% time of the C-iLF and the standard iLF.
%
% *DEPENDENCIES:* |iLF.m| and, in |Utilities|, |build_6dof_system.m|,
% |plot_6dof_system.m|, |stabilisation_diagram.m| and |compute_mac.m|. MATLAB
% only, no toolbox. Developed on MATLAB R2025b; R2021b or later is recommended.
%
% *LICENCE:* GNU General Public License v3.0 (GPL 3.0) (see |LICENSE|).
%
% *AUTHOR(S):* G. Dessena, Department of Aerospace Engineering, Universidad
% Carlos III de Madrid, gdessena@ing.uc3m.es
%
% *REFERENCES:* When using this tutorial, or part of it, please cite [1] and
% [2]. The full list is given in the References section at the end.
%
% [1] G. Dessena, M. Civera, and A. Marcos, "Complex-valued data partitioning
% for experimental modal analysis with the Loewner Framework,"
% arXiv:2612.02349, 2026. Preprint.
%
% [2] G. Dessena, "A tutorial for the complex-valued partitioning version of
% the improved Loewner Framework for modal analysis," Software, Universidad
% Carlos III de Madrid, 2026. doi: <https://doi.org/10.5281/zenodo.24756623
% 10.5281/zenodo.24756623>.
%% Setup
% The repository folder and its |Utilities| subfolder are added to the path;
% run the tutorial from the repository folder. Set |pickManually = false| to
% skip the clicking and reproduce the selection listed in |presetPicks|, which
% is also what happens when no display is available (for example when the
% tutorial is exported to PDF in batch mode).
%
% At the highest orders the noise-free data leave some of the linear systems
% solved inside |iLF| close to singular. The corresponding MATLAB warning is
% switched off while the tutorial runs and restored at the end of Section 8.

close all; clear; clc;
repoDir = fileparts(mfilename('fullpath'));
if isempty(repoDir) || ~isfile(fullfile(repoDir, 'iLF.m'))
    repoDir = pwd;                          % Live Editor: the current folder
end
assert(isfile(fullfile(repoDir, 'iLF.m')), ...
    'Run the tutorial from the repository folder (the one containing iLF.m).');
addpath(genpath(repoDir));
set(groot, 'defaulttextinterpreter', 'latex');
set(groot, 'defaultAxesTickLabelInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter', 'latex');
warnState = warning('off', 'MATLAB:nearlySingularMatrix');

pickManually = true;            % click the poles on the stabilisation diagram
presetPicks  = [80 10.70; 80 31.47; 80 45.94; ...   % [order, f (Hz)]
                80 75.52; 80 82.38; 80 90.00];
if batchStartupOptionUsed || ~usejava('desktop')
    pickManually = false;       % no display: use presetPicks
end
%% 1. The six-degree-of-freedom system
% The system, drawn below as in Figure 2 of [1], is a chain of six masses
% connected by springs and dampers, the first spring-damper pair joining mass 1
% to the mount through which the force $F_0(t)$ enters. The masses are
% $m_j = \{10, 12, 9, 14, 8, 11\}$ kg, and the stiffnesses are scaled so that the
% sixth natural frequency is exactly 90 Hz. The damping is proportional,
% $\mathbf{C} = \alpha_R \mathbf{M} + \beta_R \mathbf{K}$, with modal damping
% ratios between 0.8 % and 1.3 %. The last three modes lie within 15 Hz of one
% another.

sys = build_6dof_system();
plot_6dof_system(sys);
%%
% The analytical modal parameters are:

disp(table((1:6)', sys.fn, 100 * sys.zeta, ...
    'VariableNames', {'Mode', 'f_n [Hz]', 'zeta_n [%]'}))
%% 2. Noise-free frequency response functions
% The outputs are the absolute accelerations of the six masses and the input is
% the force at mass 1, so the FRF is a 6 x 1 accelerance. For the noise-free
% case it is computed in closed form,
%
% $$\mathbf{H}(\omega) = -\omega^2 \left(\mathbf{K} - \omega^2 \mathbf{M} +
% \mathrm{i}\omega \mathbf{C}\right)^{-1} \mathbf{e}_1,$$
%
% on the 541 frequency lines between 1 and 100 Hz used for the impulse case
% of [1]. The array is stored as outputs x inputs x frequency lines.

freq = (60 + 11 * (0:540)) / 60;            % [Hz], 541 lines, 1-100 Hz
nOut = 6; nIn = 1;
FRF = zeros(nOut, nIn, numel(freq));
e1 = [1; zeros(5, 1)];
for j = 1:numel(freq)
    w = 2 * pi * freq(j);
    FRF(:, 1, j) = -w^2 * ((sys.K - w^2 * sys.M + 1i * w * sys.C) \ e1);
end

figure('Name', 'FRF');
semilogy(freq, squeeze(abs(FRF(:, 1, :))), 'LineWidth', 1);
xlabel('Frequency [Hz]'); ylabel('$|H|$ [m s$^{-2}$ N$^{-1}$]');
legend(compose('Mass %d', 1:6), 'Location', 'southeast', 'NumColumns', 2);
grid on;
%% 3. Identification with the complex-valued iLF
% |iLF(FRF, freq, options)| is the only call needed. The options select the
% formulation (|partition|: |'complex'| for the C-iLF, the default, or |'real'|
% for the standard iLF), the model orders (|order|), the seed of the random
% tangential directions (|seed|) and the optional outputs. A vector of orders
% returns one identification per order; here the orders run from 12, the
% minimum for six modes, to 80 in steps of two, as in [1].
%
% Each element of |id| holds |.order| and |.ident|, the identified natural
% frequencies (first row), damping ratios (second row) and real-valued mode
% shapes (remaining rows). The complex mode shapes, the poles and the
% participation factors are optional outputs, switched on by the options
% |complexShapes|, |poles| and |participation|.

opts = struct('order', 12:2:80, 'partition', 'complex', 'seed', 42);
id = iLF(FRF, freq, opts);
fprintf('C-iLF: %d model orders identified, from %d to %d.\n', ...
    numel(id), id(1).order, id(end).order);
%% 4. Stabilisation diagram and manual pole selection
% A pole is stable when, relative to its closest pole at the previous order,
% its frequency changes by less than 1 %, its damping ratio by less than 5 % and
% the MAC between their mode shapes exceeds 0.98. Poles must also have a damping
% ratio between 0.6 % and 2 % and recur, within 0.5 Hz, at no fewer than two
% other orders. These are the criteria of [1].
%
% *How to select the modes.* Running this section opens the stabilisation
% diagram and the _Mode Selection Panel_ in separate windows. Stable poles are
% the filled dots, coloured by damping ratio; the mean FRF magnitude is drawn
% on the right axis.
%
% * Click one stable pole per vertical alignment, that is, per physical mode,
% preferably at the highest order where the alignment is stable. A green circle
% marks every selected pole and the panel lists it.
% * To undo a selection, highlight it in the panel and press _Delete Selected_.
% * Press _Done_ when the six modes are selected; the tutorial then continues.
%
% Isolated poles off the alignments are computational and are not selected.

stabParams = struct('dfr', 0.01, 'dz', 0.05, 'dMAC', 0.98, ...
    'd_min', 0.006, 'd_max', 0.02, 'epsilon', 0.5, 'NumMAC', 2, ...
    'f_min', 0, 'f_max', 100, 'cbar_min', 0, 'cbar_max', 0.02);
psdData = struct('fr_axis', freq(:), ...
    'data', squeeze(mean(abs(FRF(:, 1, :)), 1)), 'chan', {{'Mean FRF (6 ch.)'}});

if pickManually
    picksIn = [];               % start from an empty selection
else
    picksIn = presetPicks;      % reproduce the listed selection
end
[sysIDReduced, ~, ~, selected] = stabilisation_diagram(id, '', 'stab', ...
    stabParams, psdData, '', 'C-iLF, noise-free 6-DoF system', false, 14, ...
    'latex', pickManually, picksIn);
fprintf('%d mode(s) selected.\n', numel(selected.order));
%% 5. Selected modes against the analytical modes
% Each analytical mode is paired with the selected pole closest in frequency,
% and the relative errors in natural frequency and damping ratio are computed
% together with the MAC between the identified and analytical mode shapes.

fnId  = selected.id(1, :)';
zetId = selected.id(2, :)';
phiId = selected.id(3:end, :);
MAC   = compute_mac(sys.Phi, phiId);

nMode = numel(sys.fn);
pair = nan(nMode, 1);
for i = 1:nMode
    [dmin, j] = min(abs(fnId - sys.fn(i)));
    if ~isempty(j) && dmin < 0.05 * sys.fn(i)
        pair(i) = j;
    end
end
ok = ~isnan(pair);
results = table((1:nMode)', sys.fn, nan(nMode, 1), nan(nMode, 1), nan(nMode, 1), ...
    nan(nMode, 1), nan(nMode, 1), 'VariableNames', ...
    {'Mode', 'f_n [Hz]', 'f_C-iLF [Hz]', 'Error f [%]', ...
     'zeta_C-iLF [%]', 'Error zeta [%]', 'MAC'});
results{ok, 3} = fnId(pair(ok));
results{ok, 4} = 100 * (fnId(pair(ok)) - sys.fn(ok)) ./ sys.fn(ok);
results{ok, 5} = 100 * zetId(pair(ok));
results{ok, 6} = 100 * (zetId(pair(ok)) - sys.zeta(ok)) ./ sys.zeta(ok);
results{ok, 7} = MAC(sub2ind(size(MAC), find(ok), pair(ok)));
disp(results)
if any(~ok)
    fprintf(['Analytical mode(s) %s have no selected pole ' ...
        'within 5 %% in frequency.\n'], ...
        mat2str(find(~ok)'));
end
%% 6. Mode shapes
% The identified mode shapes overlay the analytical ones; both are normalised
% to unit maximum amplitude, with the sign referred to mass 1.

figure('Name', 'Mode shapes');
tl = tiledlayout(1, nMode, 'TileSpacing', 'compact');
for i = 1:nMode
    nexttile; hold on; grid on; box on;
    hA = plot(sys.Phi(:, i), 1:6, 'k-o', 'LineWidth', 1.2);
    hI = plot(NaN, NaN, '--s', 'Color', [0.85 0.33 0.10], 'LineWidth', 1.2);
    if ok(i)
        set(hI, 'XData', phiId(:, pair(i)), 'YData', 1:6);
    end
    xlim([-1.1 1.1]); ylim([0.5 6.5]); yticks(1:6);
    title(sprintf('Mode %d', i));
    if i == 1, ylabel('Mass'); end
end
xlabel(tl, 'Normalised amplitude [$-$]', 'Interpreter', 'latex');
lg = legend([hA, hI], {'Analytical', 'C-iLF'}, 'Orientation', 'horizontal');
lg.Layout.Tile = 'north';
%% 7. FRF fit
% The third output of |iLF| is the FRF of the identified model, computed only
% when requested. It is compared here with the data for masses 1, 3 and 6, at the
% highest order among the selected poles.

kFit = max(selected.order);
optsFit = struct('order', kFit, 'partition', 'complex', 'seed', 42);
[~, ~, fit] = iLF(FRF, freq, optsFit);
figure('Name', 'FRF fit');
tl = tiledlayout(3, 1, 'TileSpacing', 'compact');
for ch = [1 3 6]
    nexttile;
    semilogy(freq, squeeze(abs(FRF(ch, 1, :))), 'k-', 'LineWidth', 1.2); hold on;
    semilogy(freq, squeeze(abs(fit.FRF_fit(ch, 1, :))), '--', ...
        'Color', [0.85 0.33 0.10], 'LineWidth', 1.2);
    semilogy(freq, squeeze(abs(FRF(ch, 1, :) - fit.FRF_fit(ch, 1, :))), ':', ...
        'Color', [0 0.45 0.74]);
    grid on; ylabel(sprintf('Mass %d', ch));
end
xlabel(tl, 'Frequency [Hz]', 'Interpreter', 'latex');
lg = legend({'Data', sprintf('C-iLF, order %d', kFit), 'Deviation'}, ...
    'Orientation', 'horizontal');
lg.Layout.Tile = 'north';
%% 8. Complex-valued against standard iLF
% Setting |partition = 'real'| runs the standard iLF with the same tangential
% directions. The complex partition interpolates every measured sample once,
% so its Loewner matrix is half the size in each dimension. The table gives the
% size of the two Loewner matrices and the time of the sweep of Section 3 over
% orders 12 to 80, as the median of three runs after a first call that
% excludes MATLAB start-up effects. In each run, the standard iLF is timed
% before the C-iLF.

nL = ceil(numel(freq) / 2); nR = floor(numel(freq) / 2);
iLF(FRF, freq, struct('order', 12, 'partition', 'real', 'seed', 42));
optC = struct('order', 12:2:80, 'partition', 'complex', 'seed', 42);
optR = struct('order', 12:2:80, 'partition', 'real',    'seed', 42);
tSweep = zeros(3, 2);
for r = 1:3
    tic; iLF(FRF, freq, optR); tSweep(r, 2) = toc;
    tic; iLF(FRF, freq, optC); tSweep(r, 1) = toc;
end
disp(table({'C-iLF'; 'Standard iLF'}, [nL; 2 * nL], [nR; 2 * nR], ...
    median(tSweep)', 'VariableNames', ...
    {'Formulation', 'Loewner rows', 'Loewner columns', 'Sweep time [s]'}))
warning(warnState);
%%
% The two formulations take a similar time on a system of this size. The gain
% of the complex partition grows with the number of frequency lines and
% channels, since the cost of the SVD grows with the cube of the matrix size.
%% Conclusions
% With the poles selected at the highest orders of the stabilisation diagram,
% the C-iLF recovers the six modes of the noise-free 6-DoF system, including the
% closely spaced upper three. The natural frequencies and damping ratios match
% the analytical values to numerical precision, and the MAC values are 1. The
% Loewner matrix of the C-iLF is half the size of that of the standard iLF in
% each dimension. For the other excitations, the noise study
% and the experimental benchmark, see [1] and its data repository.
%% References
% [1] G. Dessena, M. Civera, and A. Marcos, "Complex-valued data partitioning
% for experimental modal analysis with the Loewner Framework,"
% arXiv:2612.02349, 2026. Preprint. doi: <https://doi.org/10.48550/arXiv.2612.02349
% 10.48550/arXiv.2612.02349>.
%
% [2] G. Dessena, "A tutorial for the complex-valued partitioning version of
% the improved Loewner Framework for modal analysis," Software, Universidad
% Carlos III de Madrid, 2026. doi: <https://doi.org/10.5281/zenodo.24756623
% 10.5281/zenodo.24756623>.
%
% [3] G. Dessena and M. Civera, "Improved tangential interpolation-based
% multi-input multi-output modal analysis of a full aircraft," European Journal
% of Mechanics - A/Solids, vol. 110, p. 105495, 2025. doi: <https://doi.org/10.1016/j.euromechsol.2024.105495
% 10.1016/j.euromechsol.2024.105495>.
%
% [4] G. Dessena, M. Civera, L. Zanotti Fragonara, D. I. Ignatyev, and J. F.
% Whidborne, "A Loewner-based system identification and structural health
% monitoring approach for mechanical systems," Structural Control and Health
% Monitoring, vol. 2023, 2023. doi: <https://doi.org/10.1155/2023/1891062 10.1155/2023/1891062>.
%
% [5] G. Dessena, "A tutorial for the improved Loewner Framework for modal
% analysis," Software, Universidad Carlos III de Madrid, 2024. doi: <https://doi.org/10.5281/zenodo.13863292
% 10.5281/zenodo.13863292>.
