function fig = plot_eigenvalues(visibility)
% Plot the spectrum of a rotation and a scaled rotation in a new figure.
if nargin == 0, visibility = get(groot,'defaultFigureVisible'); end
previous = get_default_prec();
restore = onCleanup(@() set_default_prec(previous));
bits = 128;
set_default_prec(bits);
A = multi(blkdiag([0 -1; 1 0],[2 -2; 2 2]));
z = double(eig(A));
expected = [1i; -1i; 2+2i; 2-2i];
assert(numel(z) == 4 && all(min(abs(z(:)-expected.'),[],1) < 1e-10));
fig = figure('Name','libis eigenvalues','Visible',visibility);
plot(real(z),imag(z),'o','MarkerSize',9)
axis equal
grid on
xlabel('Real part')
ylabel('Imaginary part')
title('Eigenvalues of a real matrix')
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT
