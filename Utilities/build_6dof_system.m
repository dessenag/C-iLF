function sys = build_6dof_system()
% BUILD_6DOF_SYSTEM  Six-DoF benchmark system of the numerical case study.
%
%   sys = build_6dof_system()
%
%   Builds the fixed-free mass-spring-damper chain
%       mount --k1-- m1 --k2-- m2 -- ... --k6-- m6
%   of the numerical case study of [1] (Section 3), excited by a point
%   force at DoF 1 through the compliant mount spring k1; the outputs are
%   the six absolute accelerations. The masses are 10, 12, 9, 14, 8 and
%   11 kg; the nominal stiffnesses are scaled uniformly so that the sixth
%   natural frequency is 90 Hz. The Rayleigh damping is calibrated on
%   modes 1 and 6 and scaled so that the interior minimum of the damping
%   ratio is 0.8 %. Called by tutorial_plain.m; the output is the input of
%   plot_6dof_system.m.
%
%   INPUT
%   -----
%   (none)
%
%   OUTPUT
%   ------
%   sys : structure, fields:
%       .M        - real diagonal matrix [6 x 6], mass matrix in kg
%       .K        - real matrix [6 x 6], tridiagonal stiffness matrix in N/m
%       .C        - real matrix [6 x 6], Rayleigh damping matrix in N s/m,
%                   C = alphaR*M + betaR*K
%       .alphaR   - scalar, mass-proportional Rayleigh coefficient in 1/s
%       .betaR    - scalar, stiffness-proportional Rayleigh coefficient in s
%       .fn       - real vector [6 x 1], analytical natural frequencies in
%                   Hz, ascending
%       .zeta     - real vector [6 x 1], analytical damping ratios [-]
%       .Phi      - real matrix [6 x 6], analytical mode shapes (columns),
%                   mass-normalised then scaled to unit maximum amplitude,
%                   sign referred to DoF 1 (the convention of iLF.m, so
%                   MAC values are directly comparable)
%       .n        - integer scalar, number of DoFs (6)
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

n = 6;
m_nom = [10 12 9 14 8 11];                 % masses [kg]
M = diag(m_nom);

% Nominal tridiagonal stiffness (spring i precedes mass i), uniformly
% rescaled so that the highest natural frequency is exactly 90 Hz.
k_nom = [100 135 82 155 93 120];           % [N/m]
K0 = zeros(n);
for i = 1:n
    K0(i, i) = K0(i, i) + k_nom(i);
    if i < n
        K0(i, i)         = K0(i, i) + k_nom(i + 1);
        K0(i, i + 1)     = -k_nom(i + 1);
        K0(i + 1, i)     = -k_nom(i + 1);
    end
end
f0 = sqrt(sort(real(eig(K0, M)))) / (2 * pi);
K = (90 / f0(end))^2 * K0;                 % scale factor 7630.6278

% Undamped modes
[Phi0, D0] = eig(K, M);
wn = sqrt(real(diag(D0)));
[wn, idx] = sort(wn);
Phi0 = Phi0(:, idx);

% Rayleigh damping: two-point calibration on modes 1 and 6, scaled so
% that the interior minimum of zeta(w) is 0.8 %.
w1 = wn(1); w6 = wn(end);
betaRef  = 2 / (w1 + w6);
alphaRef = 2 * w1 * w6 / (w1 + w6);
zetaShape = 0.5 * (alphaRef ./ wn + betaRef .* wn);
z0 = 0.008 / min(zetaShape);
alphaR = z0 * alphaRef;
betaR  = z0 * betaRef;
C = alphaR * M + betaR * K;
zeta = 0.5 * (alphaR ./ wn + betaR .* wn);

% Mode shapes: mass-normalised, unit maximum, sign referred to DoF 1
Phi = zeros(n);
for i = 1:n
    Phi(:, i) = Phi0(:, i) / sqrt(Phi0(:, i)' * M * Phi0(:, i));
end
Phi = (abs(Phi) ./ max(abs(Phi), [], 1)) .* sign(cos(angle(Phi) - angle(Phi(1, :))));

sys = struct('M', M, 'K', K, 'C', C, 'alphaR', alphaR, 'betaR', betaR, ...
    'fn', wn / (2 * pi), 'zeta', zeta, 'Phi', Phi, 'n', n);
end
