% Plot the change in orbital elements over time, from build/elements.csv
% Run ./build/elements_csv from the project root first.
clear; close all;

root = fileparts(fileparts(mfilename('fullpath')));
T = readtable(fullfile(root, 'build','elements.csv'));

hours = T.t_s/3600;

da = T.a_km - T.a_km(1);
de = T.ecc - T.ecc(1);
di = rad2deg(T.inc_rad - T.inc_rad(1));
argp = unwrap(T.arg_per_rad);
node = unwrap(T.lonAN_rad);
dargp = rad2deg(argp-argp(1));
dnode = rad2deg(node - node(1));

% first-order J2 drift of the node, from the starting elements
mu = 398600.4415;  Re = 6378.1363;  J2 = 1.0826263e-3;   % earthEGM96 in constants.h, used by elements_csv.cpp
% The formula expects mean elements; these are osculating (instantaneous), so expect a small difference
a0 = T.a_km(1);  e0 = T.ecc(1);  i0 = T.inc_rad(1);
n0 = sqrt(mu/a0^3);
p0 = a0*(1 - e0^2);
nodeRate = -1.5*J2*n0*(Re/p0)^2*cos(i0);              % rad/s

fig = figure('Position', [100 100 800 900]);
tl = tiledlayout(5, 1, 'TileSpacing', 'compact');

nexttile; plot(hours, da);    grid on; ylabel('\Delta a (km)');
nexttile; plot(hours, de);    grid on; ylabel('\Delta e');
nexttile; plot(hours, di);    grid on; ylabel('\Delta i (deg)');
nexttile; plot(hours, dargp); grid on; ylabel('\Delta\omega (deg)');
nexttile; plot(hours, dnode); hold on;
plot(hours, rad2deg(nodeRate*T.t_s), '--');
ax = findall(fig, 'Type', 'axes');
set(ax, 'XLim', [0 hours(end)]);
grid on; ylabel('\Delta\Omega (deg)');
legend('RKF7(8)', 'first-order J2', 'Location', 'southwest');

xlabel(tl, 'Time (hours)');
title(tl, 'Change in orbital elements with J2');

exportgraphics(fig, fullfile(root, 'build', 'elements.png'), 'Resolution', 200);
fprintf('Node change: %.3f deg, first-order J2: %.3f deg\n', ...
    dnode(end), rad2deg(nodeRate*T.t_s(end)));