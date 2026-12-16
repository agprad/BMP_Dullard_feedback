wt = load(fullfile(fileparts(mfilename('fullpath')),'data','WTData.mat'),'data');

figure;
plot(wt.data.x, wt.data.y, 'k-', 'LineWidth', 1.5);
xlabel('Normalized position relative to dorsal midline');
ylabel('Relative pMad fluorescence');
title('Experimental WT BMP signaling profile');
grid on;

d = wt.data;

y_on_xh = interp1(d.x, d.y, d.xh, 'pchip', NaN);

figure;
plot(d.xh, y_on_xh, 'LineWidth', 1.5);
xlabel('Position');
ylabel('Relative pMad fluorescence');
title('only the positive-coordinate side.')

x_half = linspace(min(d.x), 0, 400);
y_half = interp1(d.x, d.y, x_half, 'pchip');

figure;
plot(x_half, y_half, 'LineWidth', 1.5);
xlabel('Normalized position relative to dorsal midline');
ylabel('Relative pMad fluorescence');
title('Interpolated ')
