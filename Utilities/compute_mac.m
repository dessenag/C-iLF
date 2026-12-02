function MAC = compute_mac(phi_ref, phi_test)
% COMPUTE_MAC  Modal Assurance Criterion between two sets of mode shapes.
%
%   MAC = compute_mac(phi_ref, phi_test)
%
%   Computes the MAC between every mode shape of phi_ref and every mode
%   shape of phi_test,
%       MAC(i,j) = |phi_ref_i' * phi_test_j|^2 /
%                  ((phi_ref_i' * phi_ref_i) * (phi_test_j' * phi_test_j)),
%   where ' is the conjugate transpose, so real and complex shapes are
%   both accepted. A pair with a zero-norm shape gives MAC = 0. Called by
%   tutorial_plain.m to compare identified and analytical mode shapes.
%
%   INPUT
%   -----
%   phi_ref  : real or complex matrix [Ndof x Nref], reference mode shapes
%              (columns), any consistent unit
%   phi_test : real or complex matrix [Ndof x Ntest], mode shapes to
%              compare (columns), same number of rows as phi_ref
%
%   OUTPUT
%   ------
%   MAC      : real matrix [Nref x Ntest], dimensionless MAC values in
%              [0, 1]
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

Nref  = size(phi_ref, 2);
Ntest = size(phi_test, 2);
MAC = zeros(Nref, Ntest);
for i = 1:Nref
    for j = 1:Ntest
        num = abs(phi_ref(:, i)' * phi_test(:, j))^2;
        den = real(phi_ref(:, i)' * phi_ref(:, i)) * real(phi_test(:, j)' * phi_test(:, j));
        if den > 0
            MAC(i, j) = num / den;
        end
    end
end
end
