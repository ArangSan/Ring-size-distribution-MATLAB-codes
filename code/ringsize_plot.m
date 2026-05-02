function ringsize_plot(filename, ringstat)

y=ringstat;
y=y/sum(y);

subplot(1,2,2);
hold on; grid on
title(['Ring size distribution from ', filename]);
xlabel('Ring size number');   ylabel('Number of normalized ring size');
xlim([0, length(y)/2]); ylim([0,inf]);
nidx = 1:length(y);
b = bar(y, 'EdgeColor', 'None', 'FaceAlpha', 0.5, 'HandleVisibility', 'off');

% Normalize y-values to [0, 1] for colormap scaling
r_norm = (y-min(y))/(max(y)-min(y));
COLOR = colormap(cool(256)); % Using 'cool' colormap as in your code
n_colors = size(COLOR,1);
color_indices = round(r_norm*(n_colors-1))+1;
for i = 1:length(color_indices)
    b.FaceColor = 'flat';
    b.CData(i,:) = COLOR(color_indices(i),:);
end
colormap(COLOR);

c = colorbar;
min_y = floor(min(y));
max_y = ceil(max(y));
num_ticks = 9;
c.Ticks = linspace(0, 1, num_ticks); % Normalized ticks for colormap
c.TickLabels = num2str(linspace(min_y, max_y, num_ticks)'); % Integer labels

plot(nidx, y, 'b-', 'Linewidth', 1.5, 'HandleVisibility', 'off')
plot(nidx(y~=0), y(y~=0), 'b^', 'MarkerFaceColor', 'b', 'Linewidth', 2, 'DisplayName', 'Ring Size')

% options = fitoptions('Method','SmoothingSpline', 'SmoothingParam',0.9);
% [f,gof,out] = fit(nidx', y','smoothingspline', options);
% y_fit = feval(f,nidx);
% plot(nidx', y_fit, 'r-.', 'LineWidth', 1.5, 'DisplayName', 'Smoothing Spline')

legend('Location', 'Northeast')
drawnow

end
