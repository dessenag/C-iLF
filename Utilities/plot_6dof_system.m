function fig = plot_6dof_system(sys)
% PLOT_6DOF_SYSTEM  Schematic of the six-DoF benchmark system.
%
%   fig = plot_6dof_system(sys)
%
%   Draws the chain built by build_6dof_system.m, as in Figure 2 of [1]:
%   the force F_0(t) enters through the mount on the left, a spring k_j
%   and a dashpot c_j connect each mass to the previous body, and the
%   masses, with their values in kg, rest on rollers. The arrows above
%   the masses give the displacements u_j(t). The labels are LaTeX
%   strings and render as maths when the default text interpreter is
%   'latex', as set by tutorial_plain.m. Called by tutorial_plain.m.
%
%   INPUT
%   -----
%   sys : structure returned by build_6dof_system.m; uses .M, real
%         diagonal matrix [n x n], masses in kg, and .n, integer scalar,
%         number of masses
%
%   OUTPUT
%   ------
%   fig : figure handle of the new figure "6-DoF system"
%
%   DEPENDENCIES: none (base MATLAB only)
%
%   LICENCE: GNU General Public License v3.0 (GPL 3.0) (see LICENSE)
%
%   AUTHOR(S): G. Dessena
%              Department of Aerospace Engineering, Universidad Carlos III de Madrid
%              gdessena@ing.uc3m.es
%
%   REFERENCES:
%     [1] G. Dessena, M. Civera, and A. Marcos, "Complex-valued data
%         partitioning for experimental modal analysis with the Loewner
%         Framework," arXiv:2612.02349, 2026. Preprint.
% =========================================================================

n     = sys.n;
mass  = diag(sys.M);
massW = 1.3;  massH = 1.0;                 % mass block width and height
gapW  = 1.3;                               % spring-dashpot span between bodies
ySpr  = 0.72 * massH;                      % spring height
yDsh  = 0.28 * massH;                      % dashpot height
rW    = 0.11;                              % roller radius
lw    = 1.2;
fs    = 12;

fig = figure('Name', '6-DoF system', 'Color', 'w', ...
    'Units', 'centimeters', 'Position', [2 2 28 6.5]);
ax = axes(fig, 'Position', [0.01 0.02 0.98 0.96]);
hold(ax, 'on'); axis(ax, 'equal', 'off');

% Mount (moving plate) and input force
rectangle(ax, 'Position', [-0.16, -0.3, 0.16, massH + 0.6], ...
    'FaceColor', [0.8 0.8 0.8], 'EdgeColor', 'k', 'LineWidth', lw);
arrow(ax, [-0.96, massH / 2], [-0.16, massH / 2], lw);
text(ax, -1.0, massH / 2, '$F_0(t)$', 'HorizontalAlignment', 'right', ...
    'FontSize', fs);

xPrev = 0;                                 % right edge of the previous body
for j = 1:n
    xL = xPrev + gapW;                     % left edge of mass j
    xR = xL + massW;
    xC = xL + massW / 2;
    xMid = (xPrev + xL) / 2;

    spring(ax, xPrev, xL, ySpr, lw);
    text(ax, xMid, ySpr + 0.3, sprintf('$k_%d$', j), ...
        'HorizontalAlignment', 'center', 'FontSize', fs);
    dashpot(ax, xPrev, xL, yDsh, lw);
    text(ax, xMid, yDsh - 0.33, sprintf('$c_%d$', j), ...
        'HorizontalAlignment', 'center', 'FontSize', fs);

    rectangle(ax, 'Position', [xL, 0, massW, massH], ...
        'EdgeColor', 'k', 'LineWidth', 1.5);
    text(ax, xC, 0.62, sprintf('$m_%d$', j), ...
        'HorizontalAlignment', 'center', 'FontSize', fs);
    text(ax, xC, 0.3, sprintf('%g kg', mass(j)), ...
        'HorizontalAlignment', 'center', 'FontSize', 9);
    for xw = [xL + 0.28, xR - 0.28]
        rectangle(ax, 'Position', [xw - rW, -2 * rW, 2 * rW, 2 * rW], ...
            'Curvature', [1 1], 'EdgeColor', 'k');
    end

    arrow(ax, [xC - 0.35, massH + 0.45], [xC + 0.35, massH + 0.45], 1);
    text(ax, xC, massH + 0.72, sprintf('$u_%d(t)$', j), ...
        'HorizontalAlignment', 'center', 'FontSize', fs);
    xPrev = xR;
end

xlim(ax, [-1.9, xPrev + 0.1]); ylim(ax, [-0.4, massH + 1.0]);
end

function spring(ax, xa, xb, y, lw)
% Zigzag spring from xa to xb at height y, with straight end leads.
lead = 0.12; nZig = 5; amp = 0.08;
xz = linspace(xa + lead, xb - lead, 2 * nZig + 1);
yz = y + amp * [0, repmat([1 -1], 1, nZig - 1), 1, 0];
plot(ax, [xa, xz, xb], [y, yz, y], 'k-', 'LineWidth', lw);
end

function dashpot(ax, xa, xb, y, lw)
% Dashpot from xa to xb at height y: open cylinder on the left, piston rod
% on the right.
da = xa + 0.32; db = da + 0.34; dp = da + 0.17;
plot(ax, [xa, da], [y, y], 'k-', 'LineWidth', lw);
plot(ax, [db, da, da, db], [y + 0.2, y + 0.2, y - 0.2, y - 0.2], ...
    'k-', 'LineWidth', lw);
plot(ax, [dp, dp], [y - 0.15, y + 0.15], 'k-', 'LineWidth', lw);
plot(ax, [dp, xb], [y, y], 'k-', 'LineWidth', lw);
end

function arrow(ax, p0, p1, lw)
% Straight arrow from p0 to p1 with a filled triangular head.
d = (p1 - p0) / norm(p1 - p0); nrm = [-d(2), d(1)];
base = p1 - 0.14 * d;
plot(ax, [p0(1), base(1)], [p0(2), base(2)], 'k-', 'LineWidth', lw);
tri = [p1; base + 0.06 * nrm; base - 0.06 * nrm];
patch(ax, tri(:, 1), tri(:, 2), 'k', 'EdgeColor', 'k');
end
